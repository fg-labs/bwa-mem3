/* Reusable restart points for a regular gzip file. The index and all readers
 * borrow their input descriptor and use pread; they never change its offset.
 * Source checksums (CRC-32 and Adler-32 of the compressed bytes) and the
 * sidecar CRC-32 detect accidental changes, not hostile replacement.
 */
#ifndef GZIP_INDEX_H
#define GZIP_INDEX_H

#include <stddef.h>
#include <stdint.h>
#include <sys/stat.h>

#ifdef __cplusplus
extern "C" {
#endif

#define GZIP_INDEX_WINDOW 32768u
#define GZIP_INDEX_DEFAULT_SPACING (UINT64_C(16) << 20)
/* The default sidecar of INPUT is INPUT followed by this suffix. */
#define GZIP_INDEX_SUFFIX ".bwa-mem3.gzi"

/* An independently usable restart point, suitable for a bounded wire payload.
 * compressed_offset is just AFTER the byte whose high `bits` unused bits must
 * be primed; when bits is zero it is the next compressed byte. Dictionary bytes
 * are chronological, oldest first. Member prefix count/CRC permit checking the
 * trailer if a range crosses the end of the partially decoded member. */
typedef struct {
    uint64_t compressed_offset;
    uint64_t uncompressed_offset;
    uint64_t member_bytes;
    uint32_t member_crc32;
    uint32_t dictionary_length;
    uint32_t bits;
    unsigned char dictionary[GZIP_INDEX_WINDOW];
} gzip_checkpoint_t;

typedef struct {
    uint64_t offset;
    char message[256];
} gzip_index_error_t;

typedef struct gzip_index gzip_index_t;
typedef struct gzip_range_reader gzip_range_reader_t;

/* Whether two stats name the same, unchanged source: device, inode, size and
 * modification time (to the nanosecond where the platform keeps it). The
 * change time is not compared, so chmod, chown, a new hard link or an extended
 * attribute is not a change of content. */
int gzip_index_same_source(const struct stat *a, const struct stat *b);

/* Fully decode fd, validating all gzip members, then atomically replace path
 * with a portable sidecar. The sidecar name must fit the file system's
 * NAME_MAX (checked before decoding); the temporary file is "<path>.tmp.XXXXXX"
 * or, when that name would not fit, a short name in the same directory, made
 * and renamed relative to that directory. The sidecar is flushed before the
 * rename and gets, after its last write, the mode of the regular file it
 * replaces, else 0666 & ~umask (reading the umask briefly sets it, so do
 * not call this while another thread creates files). spacing is a positive target distance between block
 * checkpoints (a single deflate block may exceed it). Every member also gets a
 * start checkpoint. Reject a non-regular input, an output alias of fd, malformed
 * input, and checked-arithmetic/allocation/I/O failures. Return 0 or -1, filling
 * error on failure when non-NULL. Leave an existing sidecar intact on failure.
 * A write past RLIMIT_FSIZE returns -1 (EFBIG) only when SIGXFSZ is ignored or
 * handled: with its default disposition the signal ends the process before
 * the temporary file is removed. The caller sets that up; the gzip-index
 * command ignores SIGXFSZ around this call. */
int gzip_index_build(int fd, const char *path, uint64_t spacing, gzip_index_error_t *error);

/* Load and validate a sidecar, including its bounds/checksum and full CRC-32
 * and Adler-32 checksums of the compressed input (no inflate). A present stale/corrupt index is an
 * error, not equivalent to an absent one. Return owned index, or NULL and error.
 * The input need only stay open during this call; readers borrow their own fd. */
gzip_index_t *gzip_index_load(int fd, const char *path, gzip_index_error_t *error);
void gzip_index_free(gzip_index_t *index);
uint64_t gzip_index_compressed_size(const gzip_index_t *index);
uint64_t gzip_index_uncompressed_size(const gzip_index_t *index);
size_t gzip_index_checkpoint_count(const gzip_index_t *index);
#ifdef GZIP_INDEX_TESTING
/* Test-only: nonzero makes the next publish fail after its temporary file is
 * written, before the rename. */
extern int gzip_index_test_fail_publish;
/* Test-only: called with the sidecar path after the temporary file is
 * written and before its mode is checked against the sidecar's again. */
extern void (*gzip_index_test_before_publish)(const char *path);
/* Test-only retained index/table/dictionary allocation bytes, not allocator
 * overhead, decoder/build temporaries, RSS or peak memory. */
size_t gzip_index_test_memory_bytes(const gzip_index_t *index);
#endif

/* Return a checkpoint by number, or the last one not after offset (offset may
 * equal the decompressed EOF). Copy into out, return 0; return -1 for a bad
 * index/offset/number/out pointer. Empty members can share an uncompressed
 * offset: find chooses the last such member, preventing empty-member loops. */
int gzip_index_get_checkpoint(const gzip_index_t *index, size_t number, gzip_checkpoint_t *out);
int gzip_index_find(const gzip_index_t *index, uint64_t offset, gzip_checkpoint_t *out);

/* Decode [offset, offset+length) from checkpoint, whose metadata is validated
 * before allocation/read. Compressed and uncompressed sizes are the index's.
 * Return owned reader or NULL with error. offset must not precede checkpoint.
 * This validates trailers reached while decoding, NOT the remainder of a member
 * after the requested range: callers still need an expected-byte CRC for each
 * assigned range and a whole-input validation path. A later file change may
 * therefore first be detected by that caller's expected-byte CRC. checkpoint
 * is borrowed only during this call; its dictionary is copied into the inflater.
 * fd must stay open until gzip_range_free. */
gzip_range_reader_t *gzip_range_open(int fd, uint64_t compressed_size, uint64_t uncompressed_size,
                                    const gzip_checkpoint_t *checkpoint, uint64_t offset, uint64_t length,
                                    gzip_index_error_t *error);

/* Return up to length bytes, 0 exactly when the requested range is exhausted,
 * or -1 on malformed/truncated input or an invalid request (length <= 0, or a
 * NULL buffer). Errors are sticky and available through gzip_range_error. */
int gzip_range_read(gzip_range_reader_t *reader, void *buffer, int length);
const gzip_index_error_t *gzip_range_error(const gzip_range_reader_t *reader);
void gzip_range_free(gzip_range_reader_t *reader);

#ifdef __cplusplus
}
#endif
#endif /* GZIP_INDEX_H */
