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
 * at it and return the byte count. *at_end is 1 if the input ends there. For a
 * caller-supplied source it is the start of the first segment served, and *at_end
 * is 0 when a FR_SRC_BREAK ends it. Returns
 * -1 on a decode error, which the first fr_fastq_next reports too. */
int64_t fr_fastq_peek(fr_fastq_t *p, const unsigned char **buf, int *at_end);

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
 * its '+' line comes back with no quality; one cut after it, or right after
 * its header byte, gives -2). Three
 * consequences:
 *   - input with other bytes between records (which kseq skips) cannot be
 *     cut just before them: such a segment fails the check;
 *   - the first segment is checked only if a break comes before it, so a
 *     source whose first segment is not the start of the input should return
 *     FR_SRC_BREAK before its first byte (the start of the input may hold
 *     junk before the first header, and must not follow a break);
 *   - an '@' record with no '+' line is not rejected at the end of a segment as
 *     it is at the end of the input (fr_fastq_next): a header may follow it in
 *     the whole input. Whoever cuts the segments has parsed the whole input,
 *     and stops there on one that ends the input.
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
 * length of the input, less a lone header byte that ends it (not a record, and
 * not consumed). For a source with breaks, offsets count the bytes of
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
 *                 the sequence length; and, once a record with a '+' line has
 *                 been returned, an '@' record that reaches end of input before
 *                 its own '+' line, which --legacy-reader rejects too) OR an
 *                 upstream read failure: a decode/read
 *                 error of the underlying fast_reader, or, for a caller-supplied
 *                 source, an error or out-of-contract count from the source or a
 *                 segment that does not start at a record (see fr_src_read_f).
 *                 The caller cannot distinguish them and stops the batch in every
 *                 case, as the kseq path did via `kseq_read(...) >= 0`. The handle
 *                 must not be read again after a -2 (one bound to a source
 *                 returns -2 again without calling the source). */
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
 * parser is then unchanged. fr_fastq_tell goes back too, to where the search
 * for that record began or to its header (blank lines may lie between). The slices of the record given back are no longer
 * valid. */
int fr_fastq_unget(fr_fastq_t *p);

/* Whether a caller-supplied source's current segment is used up: the source
 * returned FR_SRC_BREAK and only blank lines are left before it. Reads the
 * source up to that break if need be, never past it, so a caller that wants to
 * look at the next record only while it is in the same segment can ask first
 * without waiting for the next segment. 0 when another record (or other text)
 * is left, at the end of all input, after an error, and for a parser over a
 * fast_reader. The last record can't be given back (fr_fastq_unget) after a
 * call on a source. */
int fr_fastq_segment_ended(fr_fastq_t *p);

/* The number of records fr_fastq_next has returned (1) so far, less any given
 * back by fr_fastq_unget: the 0-based number of the record it parses next,
 * which input errors report. After a decode error (-2 from a failed refill)
 * it counts only the records whose bytes reached the parser, so it can be
 * short of the record the cut falls in. */
int64_t fr_fastq_nrec(const fr_fastq_t *p);

#ifdef FR_TEST_SCAN_COUNTS
/* Compiled only into standalone tests (-DFR_TEST_SCAN_COUNTS); the aligner's
 * build has none of these. The number of buffer refills so far: each is
 * followed by a rescan of the record in hand. */
size_t fr_fastq_test_refills(const fr_fastq_t *p);
#endif

#ifdef __cplusplus
}
#endif

#endif /* FR_FASTQ_H */
