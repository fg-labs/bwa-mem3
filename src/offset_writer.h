/* src/offset_writer.h -- write a batch's output text at an assigned file offset,
 * split so that no file block is written by two processes.
 *
 * When several processes write the batches of one output file, each batch at
 * the offset given by the lengths of all the batches before it, a block of the
 * file that holds the end of one batch and the start of the next would be
 * written by two processes. On a network file system (NFS) each client caches
 * whole blocks, so the second writer's cached copy of the block can write the
 * first one's bytes back over with stale data. out_plan splits a batch so that
 * this cannot happen: the batch's owner writes only whole aligned blocks (the
 * body), and the partial block at each end (the head and the tail) goes to one
 * process (the root), which writes the fragments of every batch.
 *
 * out_write_range writes a byte range of a batch's text, held as a
 * text_chunks_t (src/text_chunks.h), at a file offset with pwrite.
 */
#ifndef BWA_OFFSET_WRITER_H
#define BWA_OFFSET_WRITER_H

#include <cerrno>
#include <cstdint>

#include "text_chunks.h"
#include "utils.h"

/* How a batch of `len` bytes at file offset `off` is split, for a block size
 * B. The three parts tile [off, off + len) in order:
 *
 *   head [off, off + head_len)                       written by the root
 *   body [body_off, body_off + body_len)             written by the batch's owner
 *   tail [body_off + body_len, off + len)            written by the root
 *
 * with body_off = off + head_len always. The body is whole aligned blocks
 * (body_off and body_len are multiples of B), and head_len and tail_len are each
 * less than B. A batch that holds no whole aligned block has no body, and holds
 * at most one block boundary in the closed range [off, off + len]: with none,
 * all of it is head; with one, the bytes before it are head and the bytes after
 * it tail, so a batch with no body can still have both a head and a tail, and
 * either can be empty. A caller writes (or sends) the head and the tail
 * whenever each is non-empty, whatever body_len is. So every block that holds
 * body bytes of a batch holds no byte of any other batch, as long as the
 * batches do not overlap. */
struct out_plan_t {
    uint64_t head_len;
    uint64_t body_off, body_len;
    uint64_t tail_len;
};

/* The split above. `block` must be a power of two (1 is allowed: everything is
 * body) and off + len must not overflow; both are checked (fatal), as either is
 * a caller bug. */
static inline out_plan_t out_plan(uint64_t off, uint64_t len, uint64_t block)
{
    xassert(block != 0 && (block & (block - 1)) == 0, "out_plan: block size is not a power of two");
    xassert(len <= UINT64_MAX - off, "out_plan: batch end overflows");
    const uint64_t end = off + len;
    /* The first boundary at or after off and the last at or before end, as
     * block indices, which cannot overflow (2^64 itself is not a boundary). */
    const uint64_t first = off / block + (off % block != 0);
    const uint64_t last = end / block;
    if (first > last) {
        /* No boundary in [off, end]: inside one block, not reaching its end. */
        return out_plan_t{len, end, 0, 0};
    }
    const uint64_t a = first * block, b = last * block;
    return out_plan_t{a - off, a, b - a, end - b};
}

/* pwrite bytes [from, from + n) of `t` at file offset `file_off` of `fd`,
 * retrying EINTR and short writes (pwrite_all_status, src/io_utils.h). Returns 0
 * on success, or an errno value: the write's, EIO for a pwrite that wrote
 * nothing, EINVAL if the range does not lie inside the text, EOVERFLOW if
 * file_off + n does not fit in an off_t. n == 0 writes nothing and returns 0
 * when the range is valid. The range and offset checks come before any write;
 * a write error can leave the bytes before the failing one in the file. */
int out_write_range(int fd, const text_chunks_t &t, uint64_t from, uint64_t n, uint64_t file_off);

/* The errno value out_write_range returns for a pwrite_all_status result `rc`
 * (0 on success, -1 for a pwrite that wrote nothing, else an errno value). */
static inline int out_write_status(int rc) { return rc < 0 ? EIO : rc; }

#endif
