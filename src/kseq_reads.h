/* kseq_reads.h: kseq_read for mem's reads, with the one rule both read paths
 * add on top of kseq.
 *
 * Once a stream has given a record with a '+' line, an '@' record that reaches
 * end of input before its own '+' line was cut off inside its header or
 * sequence, so it is malformed (-2), where kseq returns it as a record with no
 * quality (or, for a lone '@' as the input's last byte, -1). The default reader
 * applies the same rule in fr_fastq.c; kseq_read itself keeps kseq's parse
 * because `index` reads references through it.
 *
 * kseq_t is a different type in each translation unit (KSEQ_INIT or
 * KSEQ_DECLARE instantiates it over that unit's stream type), so, as in kseq.h,
 * the function is a macro: KSEQ_READS_INIT(SCOPE) defines
 *   SCOPE int64_t kseq_read_reads(kseq_t *ks);
 * after kseq.h has been instantiated. SCOPE should be `static`: each
 * instantiation is compiled against its own unit's kseq_t, so two non-static
 * ones in one program would clash as one external symbol with different
 * types. (A non-static SCOPE is safe only in a single unit per program.) --legacy-reader (bwa.cpp) and the oracle
 * of the differential test (test/fr_fastq_diff_test.c) both use it, so the
 * test sweeps the code --legacy-reader runs.
 *
 * kseq's own state says all of it:
 *   - qual.m becomes nonzero the first time a read reaches a '+' line (kseq
 *     allocates qual there and nowhere else), so it is the stream's "seen a '+'
 *     line" flag; it is read before the call, so it describes earlier records;
 *   - last_char holds a header char only after a record with no '+' line: that
 *     record's own when its sequence ran to end of input, else the next
 *     record's. kseq consumes a byte without setting is_eof, so ks_eof() is
 *     true only once a read has hit end of input.
 * So after a record (r >= 0), '@' in last_char with the stream at its end means
 * that '@' record ran to end of input. After -1 with '@' in last_char, the name
 * read found no byte after the '@', which it reports only at end of input, so
 * ks_eof() is true there too: the one test covers both. (A -1 from the skip to
 * the next header leaves last_char 0, and -2 stays -2.)
 *
 * n_rec counts the records returned. kseq_read has counted a cut record it
 * returned (r >= 0), so the count is taken back: n_rec is then the 0-based
 * number of the cut record, as after kseq_read's own -2.
 */
#ifndef KSEQ_READS_H
#define KSEQ_READS_H

#define KSEQ_READS_INIT(SCOPE)                                          \
    SCOPE int64_t kseq_read_reads(kseq_t *ks)                           \
    {                                                                   \
        const int seen_plus = ks->qual.m > 0;                           \
        const int64_t r = kseq_read(ks);                                \
        if (seen_plus && ks->last_char == '@' && ks_eof(ks->f)) {       \
            if (r >= 0) --ks->n_rec;                                    \
            return -2;                                                  \
        }                                                               \
        return r;                                                       \
    }

#endif /* KSEQ_READS_H */
