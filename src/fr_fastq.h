/* fr_fastq: a single-copy FASTQ/FASTA parser over a fast_reader byte source.
 *
 * Replaces the kseq layer on the read hot path. kseq copies every field twice
 * (codec buffer -> kstring_t, then kstring_t -> bseq1_t); this parser slices
 * records directly out of its own refillable buffer so the caller copies each
 * field exactly once (or, for #2, defers the copy to a worker thread).
 *
 * The grammar matches kseq's exactly so output is byte-identical:
 *   - record starts at '>' (FASTA) or '@' (FASTQ); leading junk before the
 *     first header is skipped, as are blank lines between records;
 *   - a '>' or '@' that is the last byte of the input starts no record; with
 *     any byte after it, even '\n', it starts a record, empty name included
 *     (after a record with a '+' line, an '@' there is a cut record instead:
 *     see fr_fastq_next's -2);
 *   - name = bytes up to the first whitespace; comment = the rest of that line
 *     (empty if the name ran to end-of-line), with a single trailing '\r'
 *     dropped when the line has more than one byte;
 *   - seq = the sequence line(s), newlines removed, up to the next header or
 *     the '+' separator; CRLF endings are normalised the same way kseq does;
 *   - qual (FASTQ only) = quality line(s) accumulated until they match the
 *     sequence length.
 *
 * Slice pointers returned by fr_fastq_next() reference parser-internal storage
 * and are valid only until the next fr_fastq_next() / fr_fastq_unget() /
 * fr_fastq_destroy() call.
 */
#ifndef FR_FASTQ_H
#define FR_FASTQ_H

#include <stddef.h>
#include <stdint.h>

#include "fast_reader.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct fr_fastq fr_fastq_t;

/* One parsed record. Lengths are exact; pointers are NOT guaranteed to be
 * NUL-terminated. comment_l == 0 means "no comment" (mirrors kseq's
 * comment.l == 0). qual_l == 0 means no quality (FASTA, or an empty record);
 * downstream should treat comment/qual as absent when their length is 0, which
 * reproduces fr_kseq2bseq1's `comment.l ? ... : 0` / `qual.l ? ... : 0`. */
typedef struct {
    const char *name;    size_t name_l;
    const char *comment; size_t comment_l;
    const char *seq;     size_t seq_l;
    const char *qual;    size_t qual_l;
} fr_fastq_rec_t;

/* Bind a parser to an already-open fast_reader. `fr` is borrowed: it must
 * outlive the parser and is NOT closed by fr_fastq_destroy. Aborts on OOM. */
fr_fastq_t *fr_fastq_init(fast_reader_t *fr);

/* The start of the input, before any record has been parsed: fill the buffer as
 * the first fr_fastq_next would (which then parses these same bytes), point *buf
 * at it and return the byte count. *at_end is 1 if the input ends there. Returns
 * -1 on a decode error, which the first fr_fastq_next reports too. */
int64_t fr_fastq_peek(fr_fastq_t *p, const unsigned char **buf, int *at_end);

/* Free the parser's buffers. `p` may be NULL. Does not close the fast_reader. */
void fr_fastq_destroy(fr_fastq_t *p);

/* Parse the next record into *rec.
 *   returns 1  -> a record was parsed; slices in *rec are valid until the next call
 *   returns 0  -> clean end of input
 *   returns -2 -> either a malformed record (matches kseq_read's -2: a '+' line
 *                 with no quality, or a quality string whose length never reaches
 *                 the sequence length; and, once a record with a '+' line has
 *                 been returned, an '@' record that reaches end of input before
 *                 its own '+' line, which --legacy-reader rejects too) OR an
 *                 upstream decode/read failure from the
 *                 underlying fast_reader. The caller cannot distinguish the two and
 *                 stops the batch in both cases, as the kseq path did via
 *                 `kseq_read(...) >= 0`. */
int fr_fastq_next(fr_fastq_t *p, fr_fastq_rec_t *rec);

/* Give back the record the last fr_fastq_next() call returned, so that the
 * next call returns it again (parsed again from the same bytes: the caller
 * sees the same record, at new slice pointers). For a caller that must look at
 * one record to decide where a batch ends, and leave that record to the next
 * batch.
 *
 * One level only: it applies to the latest fr_fastq_next() call on `p`, which
 * must have returned 1, and a record can be given back once. Returns 1 when
 * the record was given back, 0 when there is none to give back (no call yet,
 * the last call did not return a record, or it was already given back); the
 * parser is then unchanged. The slices of the record given back are no longer
 * valid. */
int fr_fastq_unget(fr_fastq_t *p);

/* The number of records fr_fastq_next has returned (1) so far, less any given
 * back by fr_fastq_unget: the 0-based number of the record it parses next,
 * which input errors report. After a decode error (-2 from a failed refill)
 * it counts only the records whose bytes reached the parser, so it can be
 * short of the record the cut falls in. */
int64_t fr_fastq_nrec(const fr_fastq_t *p);

#ifdef __cplusplus
}
#endif

#endif /* FR_FASTQ_H */
