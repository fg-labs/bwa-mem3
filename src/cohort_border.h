/* cohort_border: find the batch ("cohort") borders of a read input without
 * building reads.
 *
 * `bwa-mem3 mem` reads its input in batches of at least task_size bases,
 * each cut at the first even-count record boundary at or past that size
 * (bseq_read_fast in fast_reader_bseq.c). The batch borders decide what
 * mem_pestat sees, so a layer that hands whole batches to separate aligner
 * processes must cut the input exactly where a single process would.
 * cohort_scan_next does that by running the production parser (fr_fastq) and
 * the batch loop of bseq_read_fast, without copying any read. A batch it
 * describes is the batch bseq_read_fast returns at the same position, read
 * for read; test/cohort_border_test.c checks this differentially.
 *
 * C, and it links only the reader objects (fr_fastq.c, fast_reader.c), like
 * the standalone reader tests.
 */
#ifndef COHORT_BORDER_H
#define COHORT_BORDER_H

#include <stddef.h>
#include <stdint.h>

#include "fr_fastq.h"

#ifdef __cplusplus
extern "C" {
#endif

/* One batch of the input. */
typedef struct {
    int64_t  index;         /* batch number, from 0, in input order */
    int64_t  first_read;    /* global index of the batch's first read: the reads of every
                             * earlier batch (both mates counted), as aux->n_processed */
    int32_t  n_reads;       /* reads in the batch (both mates counted) */
    int64_t  n_bases;       /* bases in the batch: the size bseq_read_fast reports */
    /* Decompressed byte range [ubeg, uend) of the batch in each input; [1] is 0 with one
     * input. ubeg is the previous batch's uend (for the first batch, fr_fastq_tell when the
     * scan started: 0 for a fresh parser). uend is
     * fr_fastq_tell after the last record the reader consumed for this batch, which is a
     * record end. It includes any record the reader consumed and dropped while making the
     * batch (the 1st input's record read when the 2nd input ran out, or the 2nd input's
     * record read when the 1st ran out), and, when the 1st input ended in this batch, the
     * 1st input's bytes after its last record. So the ranges of all batches tile what a
     * single reader consumes for its batches, and the text in a range, parsed alone,
     * yields the batch's records (plus the dropped one, if any), when the scanned
     * parsers read their input with no FR_SRC_BREAK inside the range: a file, or a
     * byte source that never returns one there. A break the scanned source returns
     * inside a batch is not recorded in the range, and the range's bytes parsed without
     * it can differ (a break ends the line in hand, so a record whose last quality
     * line it ends parses only with the break). The call that ends the
     * scan (returning 0 or -2) can consume more, which no range covers: the 1st input's
     * bytes after its last record (blank lines, or bytes the reader skips) when the last
     * batch ended at a size-and-parity cut; the 2nd input's bytes after the last batch,
     * including a record it drops when the 1st input ran out first; or a 1st-input
     * record it drops when the 2nd ran out first.
     * A range can be served to a parser as one segment of a byte source (fr_fastq.h:
     * FR_SRC_BREAK before it, when ubeg is past 0, and after it), and it passes the
     * parser's check that a segment starts at a record, except in input with bytes other
     * than blank lines between records, which the reader skips: a range that starts with
     * them is rejected (-2), as the check cannot tell them from a cut inside a record. */
    uint64_t ubeg[2], uend[2];
    /* cohort_name_hash of the name of the batch's first and last read, as the reader
     * stores it and its users read it: a trailing "/<digit>" removed
     * (fr_trim_readno_len), then up to its first NUL byte, as the stored name is a C
     * string (bseq1_t keeps no name length), so the hash equals
     * cohort_name_hash(seqs[i].name, strlen(seqs[i].name)). Paired: the last read is
     * the 2nd input's record of the last pair. */
    uint64_t first_name_hash, last_name_hash;
    /* 1 when the scan reached the end of the input (or the 2nd input ran out first)
     * while reading this batch: the next cohort_scan_next then returns no batch, 0 (with
     * a warning when one input has records left), or -2 when the record it reads there
     * to drop is malformed, as bseq_read_fast would abort. 0 when the batch ended at a
     * size-and-parity cut; the input may still end right there, and the next call then
     * returns 0 (or -2, as above). */
    int      last;
} cohort_desc_t;

typedef struct cohort_scan cohort_scan_t;

/* Start a scan of one input (p2 NULL; single-end or interleaved) or of two
 * (paired: p1 is read 1, p2 read 2). The parsers are borrowed: they must
 * outlive the scan, are not destroyed by cohort_scan_free, and must not be read
 * by anything else while the scan uses them. The first batch starts where the
 * parsers are now. p1 must not be NULL (aborts with a message). Aborts on OOM. */
cohort_scan_t *cohort_scan_new(fr_fastq_t *p1, fr_fastq_t *p2);

/* The next batch of at least task_size (> 0) bases, cut exactly as bseq_read_fast
 * cuts it when called with chunk_size = task_size on parsers at the same position.
 * Keep the loop in step with bseq_read_fast's (fast_reader_bseq.c): an edit to
 * one must be made to the other.
 *
 * Returns 1 with *d filled; 0 at the end of the input (bseq_read_fast would return
 * no reads); -2 on a malformed record or a read/decode error, or a record too long
 * for the reader, where bseq_read_fast would abort, and on a batch that would hold
 * more than INT_MAX reads, which bseq_read_fast cannot return (its count is an
 * int) and the scan rejects although the reader has no such check. On -2, *err is set to the
 * text bseq_read_fast passes to err_fatal (for the batch-size limit, the scan's own
 * text); otherwise *err is NULL. *warn is set to the
 * text of the warning bseq_read_fast would print in the same call ("the 2nd file has
 * fewer sequences." or "the 1st file has fewer sequences.", without its "[W::...] "
 * prefix), or NULL; it can accompany a return of 1 or 0. err and warn may be NULL.
 * The strings are valid until the next call or cohort_scan_free. After 0 or -2 the
 * scan should not be called again. */
int cohort_scan_next(cohort_scan_t *s, int64_t task_size, cohort_desc_t *d,
                     const char **err, const char **warn);

/* Free the scan. `s` may be NULL. The parsers are left to the caller. */
void cohort_scan_free(cohort_scan_t *s);

/* 64-bit FNV-1a of `len` bytes. For a read name as stored in a bseq1_t (the
 * reader has already removed a trailing "/<digit>"), pass strlen(name) as `len`:
 * that is the hash in cohort_desc_t's first_name_hash and last_name_hash. */
uint64_t cohort_name_hash(const char *name, size_t len);

/* The same hash continued from `h`, for a text held in pieces: start from
 * COHORT_FNV_OFFSET and pass each piece's result on to the next.
 * cohort_name_hash(name, len) is cohort_fnv1a(COHORT_FNV_OFFSET, name, len). */
#define COHORT_FNV_OFFSET 0xcbf29ce484222325ULL
uint64_t cohort_fnv1a(uint64_t h, const void *data, size_t len);

#ifdef __cplusplus
}
#endif

#endif /* COHORT_BORDER_H */
