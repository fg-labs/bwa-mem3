/* src/text_chunks.h -- a text held as a list of malloc'd buffers, in order.
 *
 * text_chunks_t carries one batch's output text from where it is made to where
 * it is written (out_write_range, src/offset_writer.h) without joining the
 * buffers into one.
 */
#ifndef BWA_TEXT_CHUNKS_H
#define BWA_TEXT_CHUNKS_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

/* One text as a list of buffers, in order. It owns the buffers, which must come
 * from malloc, and frees them when destroyed. Move-only. Its own methods never
 * throw: an allocation failure is returned as false. for_each_piece copies and
 * calls the caller's callback, so it is no-throw only when the callback's copy
 * and its calls are; callers must pass one that does not throw (copy_range's
 * and out_write_range's do not). */
class text_chunks_t {
  public:
    struct chunk_t {
        char *data;
        size_t len;
        uint64_t start;   /* text offset of the buffer's first byte */
    };

    text_chunks_t() = default;
    ~text_chunks_t() { clear(); }
    text_chunks_t(text_chunks_t &&o) noexcept;
    text_chunks_t &operator=(text_chunks_t &&o) noexcept;
    text_chunks_t(const text_chunks_t &) = delete;
    text_chunks_t &operator=(const text_chunks_t &) = delete;

    /* Take ownership of `len` bytes at `data` (from malloc) and append them. A
     * zero-length buffer is freed and nothing is appended. False, with the
     * buffer still the caller's and nothing changed, when there is no memory
     * for the list, `data` is NULL with `len` > 0, or the total would pass
     * 2^64 - 1. */
    bool append_owned(char *data, size_t len);
    /* Append a copy of `len` bytes at `data`. False, with nothing changed, when
     * there is no memory, `data` is NULL with `len` > 0, or the total would pass
     * 2^64 - 1. */
    bool append_copy(const void *data, size_t len);

    /* Total length in bytes, and the buffers in order (none is empty). */
    uint64_t size() const { return total_; }
    size_t n_chunks() const { return chunks_.size(); }
    const chunk_t &chunk(size_t i) const { return chunks_[i]; }

    /* Whether bytes [from, from + n) lie inside the text. */
    bool has_range(uint64_t from, uint64_t n) const { return from <= total_ && n <= total_ - from; }

    /* Call f(const char *p, size_t len) on the pieces of bytes [from, from + n)
     * in order, one per buffer the range touches, and stop at the first call
     * that returns non-zero, returning that value. Returns 0 when every call
     * returned 0 or n is 0, and -1, calling f on nothing, when the range does
     * not lie inside the text. */
    template <class F> int for_each_piece(uint64_t from, uint64_t n, F f) const
    {
        if (!has_range(from, n)) return -1;
        if (n == 0) return 0;
        /* The last buffer that starts at or before `from`: one exists, as the
         * first starts at 0 and from < size(). */
        size_t i = (size_t)(std::upper_bound(chunks_.begin(), chunks_.end(), from,
                                             [](uint64_t pos, const chunk_t &c) { return pos < c.start; }) -
                            chunks_.begin()) - 1;
        for (; n > 0; ++i) {
            const chunk_t &c = chunks_[i];
            const uint64_t in = from - c.start;
            const uint64_t take = std::min<uint64_t>(n, c.len - in);
            const int rc = f(c.data + in, (size_t)take);
            if (rc != 0) return rc;
            from += take;
            n -= take;
        }
        return 0;
    }

    /* Copy bytes [from, from + n) of the text to `dst`. False, with nothing
     * copied, if the range does not lie inside the text or `dst` is NULL with
     * `n` > 0. */
    bool copy_range(uint64_t from, uint64_t n, void *dst) const;

    /* Free every buffer and leave the list empty. */
    void clear();

  private:
    std::vector<chunk_t> chunks_;
    uint64_t total_ = 0;
};

#endif
