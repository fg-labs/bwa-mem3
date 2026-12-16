/* src/text_chunks.cpp -- text_chunks_t (see text_chunks.h). */
#include "text_chunks.h"

#include <cstdlib>
#include <cstring>
#include <utility>

text_chunks_t::text_chunks_t(text_chunks_t &&o) noexcept
    : chunks_(std::move(o.chunks_)), total_(std::exchange(o.total_, 0))
{
    /* A moved-from vector is empty after move construction. */
}

text_chunks_t &text_chunks_t::operator=(text_chunks_t &&o) noexcept
{
    if (this != &o) {
        clear();
        chunks_ = std::move(o.chunks_);
        total_ = std::exchange(o.total_, 0);
        /* Move assignment leaves the source in a valid but unspecified state. */
        o.chunks_.clear();
    }
    return *this;
}

void text_chunks_t::clear()
{
    for (const chunk_t &c : chunks_) free(c.data);
    chunks_.clear();
    total_ = 0;
}

bool text_chunks_t::append_owned(char *data, size_t len)
{
    if (len == 0) {
        free(data);
        return true;
    }
    if (data == NULL || len > UINT64_MAX - total_) return false;
    /* push_back leaves the list as it was when it throws (bad_alloc, or
     * length_error past max_size()). */
    try {
        chunks_.push_back(chunk_t{data, len, total_});
    } catch (...) {
        return false;
    }
    total_ += len;
    return true;
}

bool text_chunks_t::append_copy(const void *data, size_t len)
{
    if (len == 0) return true;
    /* The checks append_owned makes on the total, before allocating the copy. */
    if (data == NULL || len > UINT64_MAX - total_) return false;
    char *p = static_cast<char *>(malloc(len));
    if (p == NULL) return false;
    memcpy(p, data, len);
    if (!append_owned(p, len)) {
        free(p);
        return false;
    }
    return true;
}

bool text_chunks_t::copy_range(uint64_t from, uint64_t n, void *dst) const
{
    if (!has_range(from, n) || (dst == NULL && n > 0)) return false;
    char *out = static_cast<char *>(dst);
    for_each_piece(from, n, [&out](const char *p, size_t len) {
        memcpy(out, p, len);
        out += len;
        return 0;
    });
    return true;
}
