#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE
#endif
#ifdef __APPLE__
#define _DARWIN_C_SOURCE
#endif
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include "gzip_index.h"

#include <zlib-ng.h>

#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#define GI_INPUT_SIZE 65536u
#define GI_HEADER_SIZE 80u
#define GI_RECORD_SIZE 48u
#define GI_RECORD_CAP (GI_RECORD_SIZE + GZIP_INDEX_WINDOW)

/* Version 1: 80-byte LE header, followed by variable-size records. Header:
 * magic[8], version/header_size/record_header_size/flags:u32, compressed/
 * uncompressed size/count/spacing:u64, source_crc/index_crc/source_adler:u32,
 * reserved[12]. index_crc covers the whole sidecar with that field zero. The
 * source is identified by both CRC-32 and Adler-32 of its compressed bytes:
 * CRC-32 alone cannot see a same-size edit of a stored member whose trailer
 * was rewritten to match (data followed by its own CRC is a CRC codeword).
 * Each record has compressed/uncompressed offsets/member_bytes:u64,
 * member_crc/dictionary_length/bits:u32, reserved[12], then exactly
 * dictionary_length bytes (no padding).
 * No native struct is written to disk. */
static const unsigned char gi_magic[8] = {'B', 'W', 'A', 'M', '3', 'G', 'Z', 'I'};

typedef struct {
    uint64_t compressed_offset, uncompressed_offset, member_bytes;
    uint32_t member_crc32, dictionary_length, bits;
    unsigned char *dictionary;
} gi_point_t;

struct gzip_index {
    uint64_t compressed_size, uncompressed_size, spacing;
    uint32_t source_crc, source_adler;
    size_t count, capacity, dictionary_bytes;
    gi_point_t *points;
};

typedef struct {
    int fd;
    uint64_t size, loaded;
    size_t pos, length;
    int hash;           /* build and load: identify the whole source */
    uint32_t crc, adler;
    unsigned char bytes[GI_INPUT_SIZE];
} gi_input_t;

typedef struct {
    gi_input_t input;
    zng_stream z;
    int active;
    uint64_t uncompressed, member_bytes;
    uint32_t member_crc;
    gzip_index_error_t error;
} gi_decoder_t;

struct gzip_range_reader {
    gi_decoder_t decoder;
    struct stat before;
    uint64_t skip, remaining;
    int failed;
};

static void gi_clear(gzip_index_error_t *error)
{
    if (error != NULL) memset(error, 0, sizeof(*error));
}

static int gi_error(gzip_index_error_t *error, uint64_t offset, const char *format, ...)
{
    if (error != NULL) {
        va_list args;
        error->offset = offset;
        va_start(args, format);
        vsnprintf(error->message, sizeof(error->message), format, args);
        va_end(args);
    }
    return -1;
}

static void gi_copy_error(gzip_index_error_t *out, const gzip_index_error_t *in)
{
    if (out != NULL) *out = *in;
}

static uint32_t gi_get32(const unsigned char *p)
{
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}

static uint64_t gi_get64(const unsigned char *p)
{
    return (uint64_t)gi_get32(p) | (uint64_t)gi_get32(p + 4) << 32;
}

static void gi_put32(unsigned char *p, uint32_t value)
{
    for (int i = 0; i < 4; ++i) p[i] = (unsigned char)(value >> (8 * i));
}

static void gi_put64(unsigned char *p, uint64_t value)
{
    for (int i = 0; i < 8; ++i) p[i] = (unsigned char)(value >> (8 * i));
}

static int gi_zero(const unsigned char *p, size_t length)
{
    for (size_t i = 0; i < length; ++i) if (p[i] != 0) return 0;
    return 1;
}

static int gi_regular(int fd, struct stat *st, gzip_index_error_t *error)
{
    if (fd < 0 || fstat(fd, st) != 0)
        return gi_error(error, 0, "cannot stat gzip input: %s", fd < 0 ? "invalid descriptor" : strerror(errno));
    if (!S_ISREG(st->st_mode) || st->st_size < 0 || (uint64_t)st->st_size > INT64_MAX)
        return gi_error(error, 0, "gzip input must be a regular file with representable offsets");
    return 0;
}

int gzip_index_same_source(const struct stat *a, const struct stat *b)
{
#ifdef __APPLE__
    return a->st_dev == b->st_dev && a->st_ino == b->st_ino && a->st_size == b->st_size &&
           a->st_mtimespec.tv_sec == b->st_mtimespec.tv_sec && a->st_mtimespec.tv_nsec == b->st_mtimespec.tv_nsec;
#else
    return a->st_dev == b->st_dev && a->st_ino == b->st_ino && a->st_size == b->st_size &&
           a->st_mtim.tv_sec == b->st_mtim.tv_sec && a->st_mtim.tv_nsec == b->st_mtim.tv_nsec;
#endif
}

static int gi_unchanged(int fd, const struct stat *before, gzip_index_error_t *error)
{
    struct stat after;
    if (fstat(fd, &after) != 0) return gi_error(error, 0, "cannot restat gzip input: %s", strerror(errno));
    if (!gzip_index_same_source(before, &after)) return gi_error(error, 0, "gzip input changed while it was being read");
    return 0;
}

static int gi_pread(int fd, void *buffer, size_t length, uint64_t offset, gzip_index_error_t *error)
{
    if (offset > INT64_MAX || length > (uint64_t)INT64_MAX - offset)
        return gi_error(error, offset, "gzip read offset is not representable");
    unsigned char *out = (unsigned char *)buffer;
    while (length != 0) {
        ssize_t n = pread(fd, out, length, (off_t)offset);
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) return gi_error(error, offset, "gzip read failed: %s", n < 0 ? strerror(errno) : "unexpected EOF");
        out += n;
        offset += (uint64_t)n;
        length -= (size_t)n;
    }
    return 0;
}

static uint64_t gi_tell(const gi_input_t *input)
{
    return input->loaded - input->length + input->pos;
}

static int gi_fill(gi_input_t *input, gzip_index_error_t *error)
{
    if (input->pos != input->length) return 1;
    input->pos = input->length = 0;
    if (input->loaded == input->size) return 0;
    size_t length = (size_t)(input->size - input->loaded > GI_INPUT_SIZE ? GI_INPUT_SIZE : input->size - input->loaded);
    if (gi_pread(input->fd, input->bytes, length, input->loaded, error) != 0) return -1;
    input->loaded += length;
    input->length = length;
    if (input->hash) {
        input->crc = zng_crc32(input->crc, input->bytes, (uint32_t)length);
        input->adler = zng_adler32(input->adler, input->bytes, (uint32_t)length);
    }
    return 1;
}

static int gi_byte(gi_input_t *input, unsigned char *out, gzip_index_error_t *error)
{
    const int got = gi_fill(input, error);
    if (got <= 0) return got;
    *out = input->bytes[input->pos++];
    return 1;
}

static int gi_take(gi_input_t *input, unsigned char *out, size_t length, gzip_index_error_t *error)
{
    while (length != 0) {
        const int got = gi_fill(input, error);
        if (got < 0) return -1;
        if (got == 0) return gi_error(error, gi_tell(input), "truncated gzip header or trailer");
        size_t take = input->length - input->pos;
        if (take > length) take = length;
        memcpy(out, input->bytes + input->pos, take);
        input->pos += take;
        out += take;
        length -= take;
    }
    return 0;
}

/* One parser is used at build time and when a restarted range crosses members.
 * Even optional fields are streamed, so a long FNAME/FCOMMENT is not allocated. */
static int gi_start_member(gi_decoder_t *decoder)
{
    gi_input_t *input = &decoder->input;
    unsigned char header[10];
    const int first = gi_byte(input, header, &decoder->error);
    if (first <= 0) return first;
    if (gi_take(input, header + 1, 9, &decoder->error) != 0) return -1;
    if (header[0] != 0x1f || header[1] != 0x8b || header[2] != 8 || (header[3] & 0xe0) != 0)
        return gi_error(&decoder->error, gi_tell(input) - 10, "invalid gzip member header or reserved flags");
    uint32_t crc = zng_crc32(0, header, sizeof(header));
    if (header[3] & 4) {
        unsigned char xlen[2];
        if (gi_take(input, xlen, sizeof(xlen), &decoder->error) != 0) return -1;
        crc = zng_crc32(crc, xlen, sizeof(xlen));
        unsigned remaining = (unsigned)xlen[0] | (unsigned)xlen[1] << 8;
        unsigned char bytes[256];
        while (remaining != 0) {
            unsigned take = remaining > sizeof(bytes) ? (unsigned)sizeof(bytes) : remaining;
            if (gi_take(input, bytes, take, &decoder->error) != 0) return -1;
            crc = zng_crc32(crc, bytes, take);
            remaining -= take;
        }
    }
    for (unsigned flag = 8; flag <= 16; flag <<= 1) {
        if (!(header[3] & flag)) continue;
        unsigned char byte;
        do {
            const int got = gi_byte(input, &byte, &decoder->error);
            if (got < 0) return -1;
            if (got == 0) return gi_error(&decoder->error, gi_tell(input), "truncated gzip name or comment");
            crc = zng_crc32(crc, &byte, 1);
        } while (byte != 0);
    }
    if (header[3] & 2) {
        unsigned char hcrc[2];
        if (gi_take(input, hcrc, sizeof(hcrc), &decoder->error) != 0) return -1;
        if (((unsigned)hcrc[0] | (unsigned)hcrc[1] << 8) != (crc & 0xffff))
            return gi_error(&decoder->error, gi_tell(input) - 2, "gzip header CRC mismatch");
    }
    memset(&decoder->z, 0, sizeof(decoder->z));
    if (zng_inflateInit2(&decoder->z, -15) != Z_OK)
        return gi_error(&decoder->error, gi_tell(input), "cannot allocate gzip inflater");
    decoder->active = 1;
    decoder->member_bytes = 0;
    decoder->member_crc = 0;
    return 1;
}

static int gi_finish_member(gi_decoder_t *decoder)
{
    zng_inflateEnd(&decoder->z);
    decoder->active = 0;
    unsigned char trailer[8];
    if (gi_take(&decoder->input, trailer, sizeof(trailer), &decoder->error) != 0) return -1;
    if (gi_get32(trailer) != decoder->member_crc || gi_get32(trailer + 4) != (uint32_t)decoder->member_bytes)
        return gi_error(&decoder->error, gi_tell(&decoder->input) - 8, "gzip trailer CRC or size mismatch");
    return 0;
}

static int gi_decode(gi_decoder_t *decoder, unsigned char *output, uint32_t length, int flush, uint32_t *produced)
{
    *produced = 0;
    if (!decoder->active) return gi_error(&decoder->error, gi_tell(&decoder->input), "gzip decoder has no member");
    gi_input_t *input = &decoder->input;
    if (gi_fill(input, &decoder->error) < 0) return -1;
    decoder->z.next_in = input->bytes + input->pos;
    decoder->z.avail_in = (uint32_t)(input->length - input->pos);
    const uint32_t available = decoder->z.avail_in;
    decoder->z.next_out = output;
    decoder->z.avail_out = length;
    const int result = zng_inflate(&decoder->z, flush);
    const uint32_t used = available - decoder->z.avail_in;
    input->pos += used;
    *produced = length - decoder->z.avail_out;
    if (UINT64_MAX - decoder->uncompressed < *produced || UINT64_MAX - decoder->member_bytes < *produced)
        return gi_error(&decoder->error, gi_tell(input), "gzip decompressed byte count overflow");
    decoder->uncompressed += *produced;
    decoder->member_bytes += *produced;
    decoder->member_crc = zng_crc32(decoder->member_crc, output, *produced);
    if (result == Z_STREAM_END) return gi_finish_member(decoder);
    if (result != Z_OK && result != Z_BUF_ERROR)
        return gi_error(&decoder->error, gi_tell(input), "invalid deflate stream (%d)", result);
    if (used == 0 && *produced == 0)
        return gi_error(&decoder->error, gi_tell(input), "truncated or non-progressing deflate stream");
    return 0;
}

static void gi_decoder_free(gi_decoder_t *decoder)
{
    if (decoder->active) zng_inflateEnd(&decoder->z);
    decoder->active = 0;
}

static int gi_append(gzip_index_t *index, gi_decoder_t *decoder)
{
    if (index->count == index->capacity) {
        size_t capacity = index->capacity == 0 ? 16 : index->capacity * 2;
        if (capacity < index->capacity || capacity > (SIZE_MAX - sizeof(*index)) / sizeof(*index->points) ||
            index->dictionary_bytes > SIZE_MAX - sizeof(*index) - capacity * sizeof(*index->points))
            return gi_error(&decoder->error, gi_tell(&decoder->input), "too many gzip checkpoints");
        gi_point_t *points = (gi_point_t *)realloc(index->points, capacity * sizeof(*points));
        if (points == NULL) return gi_error(&decoder->error, gi_tell(&decoder->input), "cannot allocate gzip checkpoints");
        index->points = points;
        index->capacity = capacity;
    }
    gi_point_t *point = &index->points[index->count];
    memset(point, 0, sizeof(*point));
    point->compressed_offset = gi_tell(&decoder->input);
    point->uncompressed_offset = decoder->uncompressed;
    point->member_bytes = decoder->member_bytes;
    point->member_crc32 = decoder->member_crc;
    point->bits = (uint32_t)decoder->z.data_type & 7;
    const uint32_t expected = point->member_bytes < GZIP_INDEX_WINDOW ? (uint32_t)point->member_bytes : GZIP_INDEX_WINDOW;
    if (zng_inflateGetDictionary(&decoder->z, NULL, &point->dictionary_length) != Z_OK ||
        point->dictionary_length != expected)
        return gi_error(&decoder->error, point->compressed_offset, "cannot obtain gzip checkpoint dictionary length");
    if (point->dictionary_length != 0) {
        const size_t used = sizeof(*index) + index->capacity * sizeof(*index->points) + index->dictionary_bytes;
        if (point->dictionary_length > SIZE_MAX - used)
            return gi_error(&decoder->error, point->compressed_offset, "gzip checkpoint dictionary storage overflows");
        point->dictionary = (unsigned char *)malloc(point->dictionary_length);
        if (point->dictionary == NULL)
            return gi_error(&decoder->error, point->compressed_offset, "cannot allocate gzip checkpoint dictionary");
        uint32_t obtained = 0;
        if (zng_inflateGetDictionary(&decoder->z, point->dictionary, &obtained) != Z_OK || obtained != point->dictionary_length) {
            free(point->dictionary);
            point->dictionary = NULL;
            return gi_error(&decoder->error, point->compressed_offset, "cannot obtain gzip checkpoint dictionary");
        }
        index->dictionary_bytes += point->dictionary_length;
    }
    ++index->count;
    return 0;
}

static int gi_alias(int source_fd, const char *path, gzip_index_error_t *error)
{
    struct stat source, destination;
    if (fstat(source_fd, &source) != 0) return gi_error(error, 0, "cannot stat gzip input: %s", strerror(errno));
    if (stat(path, &destination) != 0) {
        if (errno == ENOENT) return 0;
        return gi_error(error, 0, "cannot stat index destination: %s", strerror(errno));
    }
    if (source.st_dev == destination.st_dev && source.st_ino == destination.st_ino)
        return gi_error(error, 0, "gzip index destination aliases its input");
    if (!S_ISREG(destination.st_mode)) return gi_error(error, 0, "gzip index destination is not a regular file");
    return 0;
}

static void gi_record(unsigned char record[GI_RECORD_SIZE], const gi_point_t *point)
{
    memset(record, 0, GI_RECORD_SIZE);
    gi_put64(record, point->compressed_offset);
    gi_put64(record + 8, point->uncompressed_offset);
    gi_put64(record + 16, point->member_bytes);
    gi_put32(record + 24, point->member_crc32);
    gi_put32(record + 28, point->dictionary_length);
    gi_put32(record + 32, point->bits);
}

static int gi_write_all(int fd, const void *data, size_t length, gzip_index_error_t *error)
{
    const unsigned char *bytes = (const unsigned char *)data;
    while (length != 0) {
        ssize_t n = write(fd, bytes, length);
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) return gi_error(error, 0, "cannot write gzip index: %s", n < 0 ? strerror(errno) : "short write");
        bytes += n;
        length -= (size_t)n;
    }
    return 0;
}

/* The mode a plain create of `path` would give (0666 & ~umask), or, when it
 * replaces a regular file, that file's mode. Reading the umask sets and
 * restores it, which a caller running other threads that create files must
 * not race; the gzip-index command is single-threaded. */
static mode_t gi_publish_mode(const char *path)
{
    struct stat existing;
    if (stat(path, &existing) == 0 && S_ISREG(existing.st_mode)) return existing.st_mode & 07777;
    const mode_t mask = umask(0);
    umask(mask);
    return 0666 & ~mask;
}

/* The temporary file's name within the sidecar's directory (rename needs the
 * same file system): "<name>.tmp.XXXXXX" when that fits the directory's
 * NAME_MAX, else a short "bwa-mem3.gzi.tmp.XXXXXX". It is created and renamed
 * relative to the open directory (gi_publish), so a sidecar path near the
 * system's path limit does not overflow it by the suffix. Fails, before any
 * decoding, when the sidecar name itself does not fit. Returns an owned
 * template, or NULL with error. */
static char *gi_temporary_template(const char *path, gzip_index_error_t *error)
{
    static const char suffix[] = ".tmp.XXXXXX", compact[] = "bwa-mem3.gzi.tmp.XXXXXX";
    const char *slash = strrchr(path, '/');
    const size_t dir_length = slash == NULL ? 0 : (size_t)(slash - path) + 1;  /* with the '/' */
    const char *base = path + dir_length;
    char *dir = (char *)malloc(dir_length + 2);
    if (dir == NULL) {
        gi_error(error, 0, "cannot allocate gzip index temporary path");
        return NULL;
    }
    if (dir_length == 0) strcpy(dir, ".");
    else {
        memcpy(dir, path, dir_length);
        dir[dir_length] = '\0';
    }
    errno = 0;
    const long limit = pathconf(dir, _PC_NAME_MAX);
    if (limit < 0 && errno != 0) {
        gi_error(error, 0, "cannot use the gzip index directory '%s': %s", dir, strerror(errno));
        free(dir);
        return NULL;
    }
    free(dir);
    const size_t name_max = limit > 0 ? (size_t)limit : (size_t)255;
    const size_t base_length = strlen(base);
    if (base_length == 0 || base_length > name_max) {
        gi_error(error, 0, "gzip index name is longer than the file system allows (%zu bytes, at most %zu)",
                 base_length, name_max);
        return NULL;
    }
    const int fits = base_length + sizeof(suffix) - 1 <= name_max;
    const size_t length = fits ? base_length + sizeof(suffix) : sizeof(compact);
    char *template = (char *)malloc(length);
    if (template == NULL) {
        gi_error(error, 0, "cannot allocate gzip index temporary path");
        return NULL;
    }
    if (fits) snprintf(template, length, "%s%s", base, suffix);
    else memcpy(template, compact, sizeof(compact));
    return template;
}

/* The sidecar's directory, opened for the *at calls; *base is the sidecar's
 * name within it. Creating and renaming need write+search, not read access. */
static int gi_open_directory(const char *path, const char **base, gzip_index_error_t *error)
{
#if defined(__linux__) && defined(O_PATH)
    const int flags = O_PATH | O_DIRECTORY | O_CLOEXEC;
#elif defined(O_SEARCH)
    const int flags = O_SEARCH | O_DIRECTORY | O_CLOEXEC;
#else
    const int flags = O_RDONLY | O_DIRECTORY | O_CLOEXEC;
#endif
    const char *slash = strrchr(path, '/');
    *base = slash == NULL ? path : slash + 1;
    int fd;
    if (slash == NULL) fd = open(".", flags);
    else if (slash == path) fd = open("/", flags);
    else {
        char *dir = strndup(path, (size_t)(slash - path));
        if (dir == NULL) return gi_error(error, 0, "cannot allocate gzip index temporary path");
        fd = open(dir, flags);
        free(dir);
    }
    if (fd < 0) return gi_error(error, 0, "cannot open the gzip index directory: %s", strerror(errno));
    return fd;
}

/* mkstemp within an open directory: replaces the template's trailing XXXXXX
 * and creates the name exclusively (mode 0600), retrying on a collision. */
static int gi_mkstemp_at(int dir_fd, char *template)
{
    static const char letters[] = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789";
    char *x = template + strlen(template) - 6;
    struct timespec now;
    clock_gettime(CLOCK_REALTIME, &now);
    uint64_t state = (uint64_t)now.tv_nsec ^ ((uint64_t)now.tv_sec << 20) ^ ((uint64_t)getpid() << 40) ^
                     (uint64_t)(uintptr_t)template;
    for (int attempt = 0; attempt < 1000; ++attempt) {
        state += 0x9e3779b97f4a7c15ULL; /* splitmix64 */
        uint64_t z = state;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        z ^= z >> 31;
        for (int i = 0; i < 6; ++i, z /= 62) x[i] = letters[z % 62];
        const int fd = openat(dir_fd, template, O_RDWR | O_CREAT | O_EXCL | O_NOFOLLOW | O_CLOEXEC, 0600);
        if (fd >= 0 || errno != EEXIST) return fd;
    }
    errno = EEXIST;
    return -1;
}

static int gi_publish(int source_fd, const struct stat *before, const gzip_index_t *index,
                      const char *path, char *temporary, gzip_index_error_t *error)
{
    unsigned char header[GI_HEADER_SIZE] = {0}, record[GI_RECORD_SIZE];
    if (index->count > ((uint64_t)INT64_MAX - GI_HEADER_SIZE) / GI_RECORD_SIZE ||
        index->dictionary_bytes > (uint64_t)INT64_MAX - GI_HEADER_SIZE - (uint64_t)index->count * GI_RECORD_SIZE)
        return gi_error(error, 0, "gzip index serialized size is not representable");
    memcpy(header, gi_magic, sizeof(gi_magic));
    gi_put32(header + 8, 1);
    gi_put32(header + 12, GI_HEADER_SIZE);
    gi_put32(header + 16, GI_RECORD_SIZE);
    gi_put64(header + 24, index->compressed_size);
    gi_put64(header + 32, index->uncompressed_size);
    gi_put64(header + 40, index->count);
    gi_put64(header + 48, index->spacing);
    gi_put32(header + 56, index->source_crc);
    gi_put32(header + 64, index->source_adler);
    uint32_t crc = zng_crc32(0, header, sizeof(header));
    for (size_t i = 0; i < index->count; ++i) {
        const gi_point_t *point = &index->points[i];
        gi_record(record, point);
        crc = zng_crc32(crc, record, sizeof(record));
        if (point->dictionary_length != 0) crc = zng_crc32(crc, point->dictionary, point->dictionary_length);
    }
    gi_put32(header + 60, crc);
    const mode_t mode = gi_publish_mode(path);
    const char *base;
    const int dir_fd = gi_open_directory(path, &base, error);
    if (dir_fd < 0) return -1;
    int fd = gi_mkstemp_at(dir_fd, temporary);
    if (fd < 0) {
        gi_error(error, 0, "cannot create gzip index temporary file: %s", strerror(errno));
        close(dir_fd);
        return -1;
    }
    int result = -1;
    struct stat written;
    if (gi_write_all(fd, header, sizeof(header), error) != 0) goto done;
    for (size_t i = 0; i < index->count; ++i) {
        const gi_point_t *point = &index->points[i];
        gi_record(record, point);
        if (gi_write_all(fd, record, sizeof(record), error) != 0 ||
            gi_write_all(fd, point->dictionary, point->dictionary_length, error) != 0) goto done;
    }
    /* The temporary file is 0600 while it is written; then it takes the mode a
     * plain create (or the file it replaces) would have, so other readers of
     * the input can use it. After the last write: a write by an unprivileged
     * process clears set-user-ID and set-group-ID bits. */
    if (fchmod(fd, mode) != 0) {
        gi_error(error, 0, "cannot set gzip index mode: %s", strerror(errno));
        goto done;
    }
    /* The permission bits must hold; a set-group-ID bit may be dropped by the
     * system when the new file's group is not one of the user's. */
    if (fstat(fd, &written) != 0 || (written.st_mode & 0777) != (mode & 0777)) {
        gi_error(error, 0, "cannot set gzip index mode %04o", (unsigned)mode);
        goto done;
    }
    if (fsync(fd) != 0) {
        gi_error(error, 0, "cannot flush gzip index temporary file: %s", strerror(errno));
        goto done;
    }
    if (close(fd) != 0) {
        fd = -1;
        gi_error(error, 0, "cannot close gzip index temporary file: %s", strerror(errno));
        goto done;
    }
    fd = -1;
#ifdef GZIP_INDEX_TESTING
    if (gzip_index_test_fail_publish) {
        gi_error(error, 0, "test: publish failure after the temporary file was written");
        goto done;
    }
#endif
    if (gi_unchanged(source_fd, before, error) != 0 || gi_alias(source_fd, path, error) != 0) goto done;
#ifdef GZIP_INDEX_TESTING
    if (gzip_index_test_before_publish != NULL) gzip_index_test_before_publish(path);
#endif
    /* The sidecar's mode was read before the build; its owner may have
     * changed it since. The file replaced is the one there now, so its mode
     * now is the one to keep (a change between this check and the rename
     * still goes unseen). The umask is not read again here: a sidecar that
     * appeared meanwhile is replaced with the mode a new one gets. */
    {
        struct stat now;
        if (fstatat(dir_fd, base, &now, 0) == 0 && S_ISREG(now.st_mode) && (now.st_mode & 07777) != mode) {
            const mode_t again = now.st_mode & 07777;
            struct stat set;
            if (fchmodat(dir_fd, temporary, again, 0) != 0 || fstatat(dir_fd, temporary, &set, 0) != 0 ||
                (set.st_mode & 0777) != (again & 0777)) {
                gi_error(error, 0, "cannot set gzip index mode %04o", (unsigned)again);
                goto done;
            }
        }
    }
    if (renameat(dir_fd, temporary, dir_fd, base) != 0) {
        gi_error(error, 0, "cannot publish gzip index: %s", strerror(errno));
        goto done;
    }
    /* O_PATH cannot be fsynced. Sync a readable handle to the same directory
     * when permitted/supported; after rename, failure cannot preserve the old
     * sidecar, so directory durability is best-effort, not a build failure. */
    const int sync_fd = openat(dir_fd, ".", O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (sync_fd >= 0) {
        (void)fsync(sync_fd);
        close(sync_fd);
    }
    result = 0;
done:
    if (fd >= 0) close(fd);
    if (result != 0) unlinkat(dir_fd, temporary, 0);
    close(dir_fd);
    return result;
}

int gzip_index_build(int fd, const char *path, uint64_t spacing, gzip_index_error_t *error)
{
    gi_clear(error);
    struct stat before;
    if (path == NULL || path[0] == '\0' || spacing == 0) return gi_error(error, 0, "gzip index needs a path and positive spacing");
    if (gi_regular(fd, &before, error) != 0) return -1;
    char *temporary = gi_temporary_template(path, error);
    if (temporary == NULL) return -1;
    if (gi_alias(fd, path, error) != 0) {
        free(temporary);
        return -1;
    }
    gzip_index_t *index = (gzip_index_t *)calloc(1, sizeof(*index));
    gi_decoder_t *decoder = (gi_decoder_t *)calloc(1, sizeof(*decoder));
    if (index == NULL || decoder == NULL) {
        free(index);
        free(decoder);
        free(temporary);
        return gi_error(error, 0, "cannot allocate gzip index builder");
    }
    index->compressed_size = (uint64_t)before.st_size;
    index->spacing = spacing;
    decoder->input.fd = fd;
    decoder->input.size = index->compressed_size;
    decoder->input.hash = 1;
    decoder->input.adler = 1;
    int result = -1;
    unsigned char output[GI_INPUT_SIZE];
    for (;;) {
        const int next = gi_start_member(decoder);
        if (next < 0) goto decode_failed;
        if (next == 0) break;
        if (gi_append(index, decoder) != 0) goto decode_failed;
        while (decoder->active) {
            uint32_t produced;
            if (gi_decode(decoder, output, sizeof(output), Z_BLOCK, &produced) != 0) goto decode_failed;
            if (decoder->active && (decoder->z.data_type & 128) && !(decoder->z.data_type & 64) &&
                decoder->uncompressed - index->points[index->count - 1].uncompressed_offset >= spacing)
                if (gi_append(index, decoder) != 0) goto decode_failed;
        }
    }
    if (index->count == 0) {
        gi_error(error, 0, "gzip input has no member");
        goto done;
    }
    if (gi_unchanged(fd, &before, error) != 0) goto done;
    index->uncompressed_size = decoder->uncompressed;
    index->source_crc = decoder->input.crc;
    index->source_adler = decoder->input.adler;
    result = gi_publish(fd, &before, index, path, temporary, error);
    goto done;
decode_failed:
    gi_copy_error(error, &decoder->error);
done:
    gi_decoder_free(decoder);
    free(decoder);
    gzip_index_free(index);
    free(temporary);
    return result;
}

static int gi_point_valid(const gi_point_t *point, uint64_t compressed, uint64_t uncompressed,
                           gzip_index_error_t *error)
{
    const uint32_t dictionary = point->member_bytes < GZIP_INDEX_WINDOW ? (uint32_t)point->member_bytes : GZIP_INDEX_WINDOW;
    if (point->compressed_offset == 0 || point->compressed_offset >= compressed || compressed > INT64_MAX ||
        point->uncompressed_offset > uncompressed || point->member_bytes > point->uncompressed_offset ||
        point->bits > 7 || point->dictionary_length != dictionary ||
        (point->member_bytes == 0 && (point->bits != 0 || point->member_crc32 != 0)))
        return gi_error(error, point->compressed_offset, "invalid gzip checkpoint offsets, bits or dictionary length");
    return 0;
}

gzip_index_t *gzip_index_load(int source_fd, const char *path, gzip_index_error_t *error)
{
    gi_clear(error);
    struct stat source_before, side_before, side_after;
    if (path == NULL || gi_regular(source_fd, &source_before, error) != 0) {
        if (path == NULL) gi_error(error, 0, "gzip index path is NULL");
        return NULL;
    }
    int fd = open(path, O_RDONLY | O_NONBLOCK | O_CLOEXEC);
    if (fd < 0) {
        gi_error(error, 0, "cannot open gzip index: %s", strerror(errno));
        return NULL;
    }
    gzip_index_t *index = NULL;
    unsigned char header[GI_HEADER_SIZE], record[GI_RECORD_CAP];
    if (fstat(fd, &side_before) != 0 || !S_ISREG(side_before.st_mode) || side_before.st_size < GI_HEADER_SIZE) {
        gi_error(error, 0, "gzip index is not a regular sidecar with a complete header");
        goto failed;
    }
    if (gi_pread(fd, header, sizeof(header), 0, error) != 0) goto failed;
    if (memcmp(header, gi_magic, sizeof(gi_magic)) != 0 || gi_get32(header + 8) != 1 ||
        gi_get32(header + 12) != GI_HEADER_SIZE || gi_get32(header + 16) != GI_RECORD_SIZE ||
        gi_get32(header + 20) != 0 || !gi_zero(header + 68, 12)) {
        gi_error(error, 0, "unsupported or malformed gzip index header");
        goto failed;
    }
    const uint64_t count = gi_get64(header + 40);
    const uint64_t compressed = gi_get64(header + 24);
    const uint64_t uncompressed = gi_get64(header + 32);
    const uint64_t spacing = gi_get64(header + 48);
    const uint64_t side_length = (uint64_t)side_before.st_size;
    if (compressed != (uint64_t)source_before.st_size || compressed == 0 || spacing == 0 || count == 0 ||
        side_length > INT64_MAX || count > compressed || count > (SIZE_MAX - sizeof(*index)) / sizeof(gi_point_t) ||
        count > (side_length - GI_HEADER_SIZE) / GI_RECORD_SIZE) {
        gi_error(error, 0, "gzip index sizes or checkpoint count are invalid or stale");
        goto failed;
    }
    index = (gzip_index_t *)calloc(1, sizeof(*index));
    if (index == NULL) {
        gi_error(error, 0, "cannot allocate gzip index");
        goto failed;
    }
    index->points = (gi_point_t *)calloc((size_t)count, sizeof(*index->points));
    if (index->points == NULL) {
        gi_error(error, 0, "cannot allocate gzip index checkpoints");
        goto failed;
    }
    index->count = index->capacity = (size_t)count;
    index->compressed_size = compressed;
    index->uncompressed_size = uncompressed;
    index->spacing = spacing;
    index->source_crc = gi_get32(header + 56);
    index->source_adler = gi_get32(header + 64);
    const uint32_t expected_crc = gi_get32(header + 60);
    gi_put32(header + 60, 0);
    uint32_t crc = zng_crc32(0, header, sizeof(header));
    uint64_t position = GI_HEADER_SIZE;
    for (size_t i = 0; i < index->count; ++i) {
        if (side_length - position < GI_RECORD_SIZE) {
            gi_error(error, position, "truncated gzip index record header");
            goto failed;
        }
        if (gi_pread(fd, record, GI_RECORD_SIZE, position, error) != 0) goto failed;
        position += GI_RECORD_SIZE;
        gi_point_t *point = &index->points[i];
        point->compressed_offset = gi_get64(record);
        point->uncompressed_offset = gi_get64(record + 8);
        point->member_bytes = gi_get64(record + 16);
        point->member_crc32 = gi_get32(record + 24);
        point->dictionary_length = gi_get32(record + 28);
        point->bits = gi_get32(record + 32);
        if (gi_point_valid(point, compressed, uncompressed, error) != 0) goto failed;
        if (!gi_zero(record + 36, 12)) {
            gi_error(error, position - GI_RECORD_SIZE, "gzip checkpoint reserved bytes are nonzero");
            goto failed;
        }
        if ((i == 0 && (point->uncompressed_offset != 0 || point->member_bytes != 0)) ||
            (i != 0 && (point->compressed_offset <= index->points[i - 1].compressed_offset ||
                        point->uncompressed_offset < index->points[i - 1].uncompressed_offset ||
                        (point->member_bytes != 0 && point->uncompressed_offset - point->member_bytes !=
                         index->points[i - 1].uncompressed_offset - index->points[i - 1].member_bytes)))) {
            gi_error(error, point->compressed_offset, "gzip checkpoint ordering or member prefix is invalid");
            goto failed;
        }
        /* Reserve the minimum header bytes of all later records before trusting
         * this dictionary length or allocating it. Count was bounded by the
         * actual sidecar's minimum-record capacity before allocating the table. */
        const uint64_t tail = (count - i - 1) * GI_RECORD_SIZE;
        if (tail > side_length - position || point->dictionary_length > side_length - position - tail) {
            gi_error(error, position, "gzip checkpoint dictionary extends beyond its sidecar");
            goto failed;
        }
        if (gi_pread(fd, record + GI_RECORD_SIZE, point->dictionary_length, position, error) != 0) goto failed;
        crc = zng_crc32(crc, record, GI_RECORD_SIZE + point->dictionary_length);
        if (point->dictionary_length != 0) {
            const size_t used = sizeof(*index) + index->capacity * sizeof(*index->points) + index->dictionary_bytes;
            if (point->dictionary_length > SIZE_MAX - used) {
                gi_error(error, position, "gzip checkpoint dictionary storage overflows");
                goto failed;
            }
            point->dictionary = (unsigned char *)malloc(point->dictionary_length);
            if (point->dictionary == NULL) {
                gi_error(error, position, "cannot allocate gzip checkpoint dictionary");
                goto failed;
            }
            memcpy(point->dictionary, record + 48, point->dictionary_length);
            index->dictionary_bytes += point->dictionary_length;
        }
        position += point->dictionary_length;
    }
    if (position != side_length) {
        gi_error(error, position, "trailing bytes after gzip index records");
        goto failed;
    }
    if (crc != expected_crc) {
        gi_error(error, 0, "gzip index checksum mismatch");
        goto failed;
    }
    if (fstat(fd, &side_after) != 0 || !gzip_index_same_source(&side_before, &side_after)) {
        gi_error(error, 0, "gzip index changed while loading");
        goto failed;
    }
    /* Cheap endpoint checks tie the table's origin and total length to the
     * actual first header and final trailer without repeating the inflate. */
    gi_decoder_t *origin = (gi_decoder_t *)calloc(1, sizeof(*origin));
    if (origin == NULL) {
        gi_error(error, 0, "cannot allocate gzip header validation buffer");
        goto failed;
    }
    origin->input.fd = source_fd;
    origin->input.size = compressed;
    const int origin_ok = gi_start_member(origin);
    const uint64_t first_offset = gi_tell(&origin->input);
    if (origin_ok < 0) gi_copy_error(error, &origin->error);
    gi_decoder_free(origin);
    free(origin);
    if (origin_ok != 1 || first_offset != index->points[0].compressed_offset) {
        if (origin_ok >= 0) gi_error(error, 0, "gzip index first checkpoint does not follow the first header");
        goto failed;
    }
    unsigned char trailer[8];
    if (compressed < sizeof(trailer) || gi_pread(source_fd, trailer, sizeof(trailer), compressed - sizeof(trailer), error) != 0)
        goto failed;
    const gi_point_t *last = &index->points[index->count - 1];
    const uint64_t last_member_length = uncompressed - (last->uncompressed_offset - last->member_bytes);
    if ((uint32_t)last_member_length != gi_get32(trailer + 4) ||
        (last_member_length == last->member_bytes && gi_get32(trailer) != last->member_crc32)) {
        gi_error(error, compressed - sizeof(trailer), "gzip index total does not match the final member trailer");
        goto failed;
    }
    gi_input_t *input = (gi_input_t *)calloc(1, sizeof(*input));
    if (input == NULL) {
        gi_error(error, 0, "cannot allocate gzip source checksum buffer");
        goto failed;
    }
    input->fd = source_fd;
    input->size = compressed;
    input->hash = 1;
    input->adler = 1;
    int hash_result;
    while ((hash_result = gi_fill(input, error)) > 0) input->pos = input->length;
    const uint32_t source_crc = input->crc, source_adler = input->adler;
    free(input);
    if (hash_result < 0 || gi_unchanged(source_fd, &source_before, error) != 0) goto failed;
    if (source_crc != index->source_crc || source_adler != index->source_adler) {
        gi_error(error, 0, "gzip input content differs from its index; rebuild the index");
        goto failed;
    }
    if (close(fd) != 0) {
        gi_error(error, 0, "cannot close gzip index: %s", strerror(errno));
        gzip_index_free(index);
        return NULL;
    }
    return index;
failed:
    close(fd);
    gzip_index_free(index);
    return NULL;
}

void gzip_index_free(gzip_index_t *index)
{
    if (index != NULL) {
        for (size_t i = 0; i < index->count; ++i) free(index->points[i].dictionary);
        free(index->points);
        free(index);
    }
}

uint64_t gzip_index_compressed_size(const gzip_index_t *index)
{
    return index == NULL ? 0 : index->compressed_size;
}

uint64_t gzip_index_uncompressed_size(const gzip_index_t *index)
{
    return index == NULL ? 0 : index->uncompressed_size;
}

size_t gzip_index_checkpoint_count(const gzip_index_t *index)
{
    return index == NULL ? 0 : index->count;
}

#ifdef GZIP_INDEX_TESTING
int gzip_index_test_fail_publish = 0;
void (*gzip_index_test_before_publish)(const char *path) = NULL;

size_t gzip_index_test_memory_bytes(const gzip_index_t *index)
{
    if (index == NULL) return 0;
    if (index->capacity > (SIZE_MAX - sizeof(*index)) / sizeof(*index->points)) return SIZE_MAX;
    const size_t table = sizeof(*index) + index->capacity * sizeof(*index->points);
    if (index->dictionary_bytes > SIZE_MAX - table) return SIZE_MAX;
    return table + index->dictionary_bytes;
}
#endif

int gzip_index_get_checkpoint(const gzip_index_t *index, size_t number, gzip_checkpoint_t *out)
{
    if (index == NULL || out == NULL || number >= index->count) return -1;
    const gi_point_t *point = &index->points[number];
    memset(out, 0, sizeof(*out));
    out->compressed_offset = point->compressed_offset;
    out->uncompressed_offset = point->uncompressed_offset;
    out->member_bytes = point->member_bytes;
    out->member_crc32 = point->member_crc32;
    out->dictionary_length = point->dictionary_length;
    out->bits = point->bits;
    if (point->dictionary_length != 0) memcpy(out->dictionary, point->dictionary, point->dictionary_length);
    return 0;
}

int gzip_index_find(const gzip_index_t *index, uint64_t offset, gzip_checkpoint_t *out)
{
    if (index == NULL || out == NULL || index->count == 0 || offset > index->uncompressed_size) return -1;
    size_t lo = 0, hi = index->count;
    while (lo < hi) {
        const size_t mid = lo + (hi - lo) / 2;
        if (index->points[mid].uncompressed_offset <= offset) lo = mid + 1;
        else hi = mid;
    }
    if (lo == 0) return -1;
    return gzip_index_get_checkpoint(index, lo - 1, out);
}

gzip_range_reader_t *gzip_range_open(int fd, uint64_t compressed_size, uint64_t uncompressed_size,
                                    const gzip_checkpoint_t *checkpoint, uint64_t offset, uint64_t length,
                                    gzip_index_error_t *error)
{
    gi_clear(error);
    struct stat before;
    if (checkpoint == NULL || offset > uncompressed_size || length > uncompressed_size - offset ||
        (checkpoint != NULL && offset < checkpoint->uncompressed_offset)) {
        gi_error(error, offset, "gzip range lies outside its checkpoint or decompressed input");
        return NULL;
    }
    const gi_point_t point = {
        .compressed_offset = checkpoint->compressed_offset,
        .uncompressed_offset = checkpoint->uncompressed_offset,
        .member_bytes = checkpoint->member_bytes,
        .member_crc32 = checkpoint->member_crc32,
        .dictionary_length = checkpoint->dictionary_length,
        .bits = checkpoint->bits,
        .dictionary = NULL
    };
    if (gi_point_valid(&point, compressed_size, uncompressed_size, error) != 0 || gi_regular(fd, &before, error) != 0)
        return NULL;
    if ((uint64_t)before.st_size != compressed_size) {
        gi_error(error, 0, "gzip input size differs from the indexed compressed size");
        return NULL;
    }
    gzip_range_reader_t *reader = (gzip_range_reader_t *)calloc(1, sizeof(*reader));
    if (reader == NULL) {
        gi_error(error, offset, "cannot allocate gzip range reader");
        return NULL;
    }
    reader->before = before;
    reader->skip = offset - checkpoint->uncompressed_offset;
    reader->remaining = length;
    gi_decoder_t *decoder = &reader->decoder;
    decoder->input.fd = fd;
    decoder->input.size = compressed_size;
    decoder->input.loaded = checkpoint->compressed_offset;
    decoder->uncompressed = checkpoint->uncompressed_offset;
    decoder->member_bytes = checkpoint->member_bytes;
    decoder->member_crc = checkpoint->member_crc32;
    if (zng_inflateInit2(&decoder->z, -15) != Z_OK) {
        gi_error(error, offset, "cannot allocate restarted gzip inflater");
        free(reader);
        return NULL;
    }
    decoder->active = 1;
    if (checkpoint->bits != 0) {
        unsigned char byte;
        if (gi_pread(fd, &byte, 1, checkpoint->compressed_offset - 1, error) != 0) goto failed;
        if (zng_inflatePrime(&decoder->z, (int)checkpoint->bits, byte >> (8 - checkpoint->bits)) != Z_OK) {
            gi_error(error, offset, "cannot prime gzip checkpoint residual bits");
            goto failed;
        }
    }
    if (checkpoint->dictionary_length != 0 &&
        zng_inflateSetDictionary(&decoder->z, checkpoint->dictionary, checkpoint->dictionary_length) != Z_OK) {
        gi_error(error, offset, "cannot restore gzip checkpoint dictionary");
        goto failed;
    }
    return reader;
failed:
    gzip_range_free(reader);
    return NULL;
}

int gzip_range_read(gzip_range_reader_t *reader, void *buffer, int length)
{
    if (reader == NULL) return -1;
    if (reader->failed) return -1;
    gi_decoder_t *decoder = &reader->decoder;
    if (buffer == NULL || length <= 0) {
        reader->failed = 1;
        return gi_error(&decoder->error, decoder->uncompressed, "gzip range read needs a buffer and positive length");
    }
    if (reader->remaining == 0) return 0;
    unsigned char discarded[GI_INPUT_SIZE];
    for (;;) {
        if (!decoder->active) {
            const int next = gi_start_member(decoder);
            if (next != 1) {
                if (next == 0) gi_error(&decoder->error, gi_tell(&decoder->input), "gzip stream ends inside the requested range");
                reader->failed = 1;
                return -1;
            }
        }
        const int skipping = reader->skip != 0;
        uint64_t take = skipping ? reader->skip : reader->remaining;
        if (take > (skipping ? GI_INPUT_SIZE : (uint32_t)length)) take = skipping ? GI_INPUT_SIZE : (uint32_t)length;
        uint32_t produced;
        if (gi_decode(decoder, skipping ? discarded : (unsigned char *)buffer, (uint32_t)take, Z_NO_FLUSH, &produced) != 0) {
            reader->failed = 1;
            return -1;
        }
        if (skipping) {
            reader->skip -= produced;
            continue;
        }
        reader->remaining -= produced;
        if (reader->remaining == 0 && gi_unchanged(decoder->input.fd, &reader->before, &decoder->error) != 0) {
            reader->failed = 1;
            return -1;
        }
        if (produced != 0) return (int)produced;
    }
}

const gzip_index_error_t *gzip_range_error(const gzip_range_reader_t *reader)
{
    return reader == NULL ? NULL : &reader->decoder.error;
}

void gzip_range_free(gzip_range_reader_t *reader)
{
    if (reader != NULL) {
        gi_decoder_free(&reader->decoder);
        free(reader);
    }
}
