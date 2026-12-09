/* fr_fastq: a single-copy FASTQ/FASTA parser over a fast_reader byte source,
 * or over a caller-supplied byte source (fr_fastq_init_src).
 *
 * Replaces the kseq layer on the read hot path. kseq copies every field twice
 * (codec buffer -> kstring_t, then kstring_t -> bseq1_t); this parser slices
 * records directly out of its own refillable buffer so the caller copies each
 * field exactly once (or, for #2, defers the copy to a worker thread).
 *
 * The grammar matches kseq's exactly so output is byte-identical:
 *   - record starts at '>' (FASTA) or '@' (FASTQ); leading junk before the
 *     first header is skipped, as are blank lines between records;
 *   - name = bytes up to the first whitespace; comment = the rest of that line
 *     (empty if the name ran to end-of-line), with a single trailing '\r'
 *     dropped when the line has more than one byte;
 *   - seq = the sequence line(s), newlines removed, up to the next header or
 *     the '+' separator; CRLF endings are normalised the same way kseq does;
 *   - qual (FASTQ only) = quality line(s) accumulated until they match the
 *     sequence length.
 *
 * Slice pointers returned by fr_fastq_next() reference parser-internal storage
 * and are valid only until the next fr_fastq_next() / fr_fastq_destroy() call.
 */
#ifndef FR_FASTQ_H
#define FR_FASTQ_H

#include <ctype.h>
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

/* Return value of an fr_src_read_f: the bytes returned so far end at a record
 * boundary that closes a segment, and more input may follow. */
#define FR_SRC_BREAK (-3)

/* A caller-supplied byte source, read like gzread: fill buf with up to len
 * bytes (len > 0) of decompressed text. Returns
 *   > 0           the number of bytes written to buf (at most len);
 *   0             the end of all input (the parser does not call the source
 *                 again);
 *   -1            an error (fr_fastq_next then returns -2), as is any other
 *                 negative value or a count greater than len (the latter is
 *                 also reported on stderr, as a bug in the source); after an
 *                 error the parser does not call the source again;
 *   FR_SRC_BREAK  the bytes returned so far end a segment. The parser treats
 *                 this as end of input for the record in hand: it returns every
 *                 record left in its buffer, finishing the last one as it
 *                 would at end of input, before it calls the source again. So
 *                 a record at the end of a segment is never held back waiting
 *                 for bytes of the next segment, and every record a segment
 *                 holds is returned before the source is asked for more.
 * The parser calls the source again, before it parses, until the space it
 * asked for is full or the source returns anything but a byte count (as a
 * file is read), so a source that returns a few bytes a call is not rescanned
 * after each. A source that blocks for its next bytes therefore holds back
 * the records it has already served until it returns; where they must come
 * back first, end the segment there (a record end) with FR_SRC_BREAK.
 * The source must eventually return 0 or an error: a source that returns
 * FR_SRC_BREAK forever keeps fr_fastq_next calling it. Breaks may come in a
 * row (empty segments), and one may come before the first byte.
 *
 * Segments must be cut at record ends (fr_fastq_tell offsets), so that each
 * one parses alone to the records it holds in the whole input. The parser
 * checks the start of every segment that follows a break: its bytes before the
 * first header may only be blank lines ('\n', '\r'), and anything else makes
 * fr_fastq_next return -2. That catches a break inside a record: the bytes
 * after it would otherwise be skipped as junk before a header (dropping the
 * rest of the record, or turning a quality line holding '@' into a record),
 * while the record before it is returned cut short (a FASTQ record cut before
 * its '+' line comes back with no quality; one cut after it gives -2). Two
 * consequences:
 *   - input with other bytes between records (which kseq skips) cannot be
 *     cut just before them: such a segment fails the check;
 *   - the first segment is checked only if a break comes before it, so a
 *     source whose first segment is not the start of the input should return
 *     FR_SRC_BREAK before its first byte (the start of the input may hold
 *     junk before the first header, and must not follow a break).
 * A break inside a header line just before a '@' or '>' byte of the name or
 * comment is not caught: the bytes after it start with what looks like a
 * header. Called on the thread that calls fr_fastq_next. */
typedef int (*fr_src_read_f)(void *ctx, void *buf, int len);

/* The segment-start rule above, one byte at a time: 0 for a blank-line byte
 * ('\n', '\r'), which may come before the first header of a segment that
 * follows a break; 1 for a byte that starts a header ('@', '>'); -1 for any
 * other byte, which means the segment does not start at a record. The parser
 * checks a segment's start with it, and so does a source that checks it
 * itself to name the cause (read_source.c), so the two cannot drift apart. */
static inline int fr_segment_head_byte(unsigned char c)
{
    if (c == '\n' || c == '\r') return 0;
    return (c == '@' || c == '>') ? 1 : -1;
}

/* Bind a parser to a caller-supplied byte source instead of a fast_reader.
 * `read_fn` must be non-NULL (aborts with a message otherwise); `ctx` is passed to every call
 * of `read_fn` and is borrowed. Parsing is the same as for fr_fastq_init: the
 * parser does not see where its bytes come from, except at an FR_SRC_BREAK.
 * Aborts on OOM. */
fr_fastq_t *fr_fastq_init_src(fr_src_read_f read_fn, void *ctx);

/* Decompressed bytes of input consumed by the records returned so far: right
 * after a call of fr_fastq_next that returned 1, the offset of the byte that
 * follows that record in the input (for a FASTQ record, the byte after its last
 * quality line's newline; for a FASTA record, the first byte of the next
 * header). 0 before the first record. After a call that returned 0 it is the
 * length of the input. For a source with breaks, offsets count the bytes of
 * every segment in the order they were served. */
uint64_t fr_fastq_tell(const fr_fastq_t *p);

/* Free the parser's buffers. `p` may be NULL. Does not close the fast_reader,
 * or release the source context, it was bound to. */
void fr_fastq_destroy(fr_fastq_t *p);

/* Parse the next record into *rec.
 *   returns 1  -> a record was parsed; slices in *rec are valid until the next call
 *   returns 0  -> clean end of input
 *   returns -2 -> either a malformed record (matches kseq_read's -2: a '+' line
 *                 with no quality, or a quality string whose length never reaches
 *                 the sequence length) OR an upstream read failure: a decode/read
 *                 error of the underlying fast_reader, or, for a caller-supplied
 *                 source, an error or out-of-contract count from the source or a
 *                 segment that does not start at a record (see fr_src_read_f).
 *                 The caller cannot distinguish them and stops the batch in every
 *                 case, as the kseq path did via `kseq_read(...) >= 0`. The handle
 *                 must not be read again after a -2 (one bound to a source
 *                 returns -2 again without calling the source). */
int fr_fastq_next(fr_fastq_t *p, fr_fastq_rec_t *rec);

#ifdef FR_TEST_SCAN_COUNTS
/* Compiled only into standalone tests (-DFR_TEST_SCAN_COUNTS); the aligner's
 * build has none of these. The number of buffer refills so far: each is
 * followed by a rescan of the record in hand. */
size_t fr_fastq_test_refills(const fr_fastq_t *p);
#endif

/* The length of a record name with a trailing "/<digit>" removed, matching
 * bwa's trim_readno: the name bseq_read_fast stores (fast_reader_bseq.c), and
 * the one cohort_scan_next hashes (cohort_border.c). The parser itself does
 * not trim. A name of two bytes or fewer is kept whole. */
static inline size_t fr_trim_readno_len(const char *name, size_t l)
{
    if (l > 2 && name[l - 2] == '/' && isdigit((unsigned char)name[l - 1])) return l - 2;
    return l;
}

#ifdef __cplusplus
}
#endif

#endif /* FR_FASTQ_H */
