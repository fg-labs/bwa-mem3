/* read_source: a byte source for fr_fastq (an fr_src_read_f) that serves a
 * queue of segments, each a block of memory, a byte range of a plain file, or a
 * range of the decompressed stream of a BGZF file entered at a block start,
 * or an ordinary gzip file entered at a reusable indexed checkpoint.
 *
 * A layer that hands whole batches of a read input to separate aligner
 * processes gives each process the byte ranges of its batches (the
 * [ubeg, uend) ranges cohort_scan_next reports), in the order it should read
 * them. One read_source per input file feeds the parser of that file
 * (fr_fastq_init_src, or fast_kseq_init_src for bseq_read_fast), and asks the
 * caller for each segment only when the parser has used up the one before.
 *
 * Between segments the source returns FR_SRC_BREAK, so the parser finishes the
 * last record of a segment without waiting for the next one (the callback that
 * supplies it may block), and the records of each segment are the ones the
 * range held in the whole input. A segment must therefore be cut at record ends
 * (the batch ranges are). The first segment is preceded by a break as well
 * unless it is marked as the start of the input (input_start), which is the one
 * segment the parser may skip junk at the start of (see fr_src_read_f in
 * fr_fastq.h).
 *
 * A segment that follows a break may start with blank lines, but its first
 * other byte must start a header ('@' or '>'); the source rejects anything
 * else (an error, reported on stderr), by the parser's own rule
 * (fr_segment_head_byte) and as the parser would (-2), but with a message that
 * names the cause and the segment. Such a segment was either cut inside a record
 * or starts with lines between records that are not records, which a single
 * reader skips as junk. The source cannot tell the two apart, and skipping the
 * bytes would hide a wrong border, so input with such lines cannot be split at
 * a border just before them: the caller must not cut there (or must not split
 * that input).
 *
 * A break ends records, not a batch: bseq_read_fast reading a batch's segment
 * stops at the batch's size-and-parity cut, as it did in the whole input, but a
 * batch that ended because an input ran out (cohort_desc_t.last) does not end at
 * that cut, so it must be the last segment served before RS_SEG_END (mark it
 * input_end, and the source checks that). The reader then ends that batch as at
 * the end of the whole input, for the records in the served ranges: when the
 * 2nd input runs out inside the batch, it drops the 1st input's extra record
 * there with the same warning. What the whole input gives only after its last
 * batch is not reproduced: the reader call after the last served batch returns
 * no reads, no warning and no error, since the bytes it would read (the 2nd
 * input's records after the 1st input ran out) are in no range. That warning
 * ("the 1st file has fewer sequences") or error (a malformed record there) is
 * reported by cohort_scan_next's ending call (0 with *warn, or -2 with *err),
 * and it is the caller's to report.
 *
 * C, linking the reader and gzip_index objects, so the standalone reader
 * tests can exercise every segment kind without the aligner or MPI.
 */
#ifndef READ_SOURCE_H
#define READ_SOURCE_H

#include <stddef.h>
#include <stdint.h>

#include "fr_fastq.h"
#include "gzip_index.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Numbered from 1: a callback that returns 0 without setting the kind leaves
 * it 0, which is rejected as an unknown kind rather than read as an empty
 * memory segment (which would return FR_SRC_BREAK and call it again, forever). */
typedef enum {
    RS_SEG_MEM = 1,     /* a block of memory */
    RS_SEG_FILE_PLAIN,  /* a byte range of an uncompressed file */
    RS_SEG_FILE_BGZF,   /* a range of a BGZF file's decompressed stream */
    RS_SEG_FILE_GZIP,   /* a decompressed range entered at an indexed checkpoint */
    RS_SEG_END          /* no more input */
} rs_seg_kind_t;

/* A kind that holds input (not RS_SEG_END, nor the unset 0). */
static inline int rs_seg_is_input(rs_seg_kind_t k)
{
    return k == RS_SEG_MEM || k == RS_SEG_FILE_PLAIN || k == RS_SEG_FILE_BGZF || k == RS_SEG_FILE_GZIP;
}

/* One segment of input, filled in by an rs_next_f. */
typedef struct {
    rs_seg_kind_t kind;
    /* RS_SEG_MEM: the `len` bytes at `buf` (buf may be NULL when len is 0), which
     * must stay valid until free_buf is called. For every kind: when the source
     * is done with a segment (it is used up, rejected, or the source is freed
     * before that), it calls free_buf(buf_ctx) once if free_buf is not NULL.
     * A driver that holds a segment it never hands to a source (cohort_engine's
     * queued or rejected segments) releases it the same way. */
    const unsigned char *buf;
    size_t len;
    void (*free_buf)(void *);
    void *buf_ctx;
    /* RS_SEG_FILE_PLAIN: the `len` bytes at `offset` of the file open as `fd`, read
     * with pread. The descriptor is borrowed: the source never closes it, and it
     * must stay open until the segment is used up. offset + len must fit in an
     * off_t (at most 2^63 - 1). A file that ends inside the range is an error,
     * not the end of the input. A zero-length range reads nothing, so its
     * descriptor (if not negative) and offset are not checked against the file. */
    int fd;
    uint64_t offset;
    /* RS_SEG_FILE_BGZF: the `len` decompressed bytes that follow the first
     * `skip` bytes of the stream read from compressed offset `offset` (a BGZF
     * block start, such as bgzf_walk_locate gives) of the file open as `fd`.
     * The source opens a reader of its own there (fast_reader_dopen on a
     * duplicate of fd, positioned with lseek) and closes it when the segment
     * is used up. The duplicate shares fd's file offset, which the source
     * moves: nothing else may read fd through its offset (pread is fine). The
     * descriptor is borrowed, as for RS_SEG_FILE_PLAIN, and `offset` must fit in
     * an off_t. A reader that does not take the bytes at `offset` for BGZF, a
     * decode error, and a stream that ends before skip + len bytes are errors.
     * A zero-length segment opens nothing. */
    uint64_t skip;
    /* 1 when the segment is the start of the input (its first batch): the source
     * then does not put a break before it, so the parser reads it as the start of
     * a stream and skips any junk before its first header. Such a segment must be
     * the first one served; marking a later one is an error. */
    int input_start;
    /* 1 when the segment is the end of the input (its batch has
     * cohort_desc_t.last set): it must be the last one served, so the next call
     * of `next` must give RS_SEG_END, and another segment is an error rather
     * than read into the same batch. Optional: unmarked, the order is not
     * checked. */
    int input_end;
    /* 1 to check the segment's bytes against `crc`, the CRC-32 (zlib's, as
     * libdeflate_crc32 computes it) of all `len` of them, as the caller found
     * them: the source hashes the bytes as it reads them and, at the read that
     * reaches the segment's end, fails (an error, its last bytes not returned)
     * when the hash differs. So the parser never gets the end of a segment
     * whose bytes are not the ones the caller hashed (for a file: another file
     * at the same path, or one that changed), and cannot finish its last
     * record. Every input kind; for BGZF and indexed gzip, only the served
     * decompressed bytes count, not the skipped prefix or compressed bytes.
     * 0: no check. Partial gzip ranges need this check even when a later
     * member trailer is outside the range. */
    int check_crc;
    uint32_t crc;
    /* RS_SEG_FILE_GZIP: `len` decompressed bytes at global `offset`, read with
     * pread through this checkpoint. fd stays borrowed and its offset is never
     * moved. The checkpoint stays valid until the segment is released
     * (free_buf, above, typically owns it). Source sizes come from the
     * validated index. Even a
     * zero-length gzip range validates its checkpoint/descriptor metadata. */
    const gzip_checkpoint_t *gzip_checkpoint;
    uint64_t gzip_compressed_size;
    uint64_t gzip_uncompressed_size;
} rs_segment_t;

/* Supplies the next segment. Called on the thread that reads (the one calling
 * fr_fastq_next) when the current segment is used up, and may block. Fills *seg
 * (which the source has zeroed) and returns 0; kind RS_SEG_END means no more
 * input, and the source does not call it again. Returns -1 on error: the read
 * then fails (fr_fastq_next returns -2), *seg is ignored, and the source does
 * not call it again. */
typedef int (*rs_next_f)(void *ctx, rs_segment_t *seg);

typedef struct read_source read_source_t;

/* A source that takes its segments from `next` (non-NULL), passing it `ctx`
 * (borrowed). Nothing is read until the first read_source_read. Aborts on OOM
 * or a NULL `next`. */
read_source_t *read_source_new(rs_next_f next, void *ctx);

/* An fr_src_read_f over a read_source_t (pass the source as the context):
 * returns up to `len` bytes of the current segment, FR_SRC_BREAK at the end of
 * each segment (and before the first one, unless it is marked input_start), 0
 * once `next` gave RS_SEG_END, and -1 on an error, which is reported on stderr:
 * `next` failed; a segment was malformed (an unknown kind, 0 included, a NULL
 * buffer with a length, a negative descriptor, a file range that does not fit
 * in an off_t, a BGZF segment whose reader cannot be opened where it says or
 * does not read BGZF there, an invalid indexed-gzip checkpoint/range, input_start on a segment that is not the first, or any segment
 * after one marked input_end); a file read
 * failed or met the end of the file inside the segment (for BGZF/gzip: a decode
 * error, or the end of the stream inside the skip or the segment); a checked segment's
 * bytes do not match its crc; a segment that follows
 * a break does not start at a record (see the top of this file); or `len` is
 * not positive (checked first, so also after the end). After an error every
 * call returns -1 without calling `next` again. Each message names the segment
 * by its number (from 1, in the order served) and its kind and range. */
int read_source_read(void *src, void *buf, int len);

/* For the end of a run: when the current segment is checked (check_crc) and
 * the parser stopped before its end, read its remaining bytes (they are not
 * served) and compare the CRC-32 of the whole segment with its crc, so a
 * segment whose last bytes never reached the parser is checked too. Returns 0
 * when there is no such segment or its bytes match, else -1 after reporting it
 * on stderr as read_source_read does (also for a source that failed before). */
int read_source_finish(read_source_t *s);

/* Free the source, releasing the current segment's buffer/checkpoint owner
 * (free_buf) and BGZF/gzip reader if it has one it has not finished. Does not call `next`, close a
 * borrowed descriptor, or free `ctx`. `s` may be NULL. */
void read_source_free(read_source_t *s);

#ifdef __cplusplus
}
#endif

#endif /* READ_SOURCE_H */
