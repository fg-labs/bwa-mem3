/* src/offset_writer.cpp -- out_write_range (see offset_writer.h). */
#include "offset_writer.h"

#include <cerrno>
#include <limits>
#include <sys/types.h>

#include "io_utils.h"

int out_write_range(int fd, const text_chunks_t &t, uint64_t from, uint64_t n, uint64_t file_off)
{
    /* EINVAL before EOVERFLOW, and both before any write. */
    if (!t.has_range(from, n)) return EINVAL;
    const uint64_t off_max = (uint64_t)std::numeric_limits<off_t>::max();
    if (file_off > off_max || n > off_max - file_off) return EOVERFLOW;
    return t.for_each_piece(from, n, [fd, &file_off](const char *p, size_t len) {
        const int rc = out_write_status(pwrite_all_status(fd, p, len, (off_t)file_off));
        file_off += len;
        return rc;
    });
}
