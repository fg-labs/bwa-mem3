/* Shared helpers for the gzip checkpoint tests (gzip_index_test,
 * gzip_index_cli_test, read_source_gzip_test): gzip members written through
 * zlib-ng's native API (Z_BLOCK chunking, optional header fields, single-block
 * stored members as bgzip -l 0 writes them), whole-file reads and writes, and
 * the production reader as an independent oracle. test/gz_test_util.h serves
 * the stock-zlib tests; zlib-ng's native zng_* names and zlib's z_stream API
 * are kept in separate headers. Header-only static inline: each standalone
 * test is its own binary. */
#ifndef GZIP_TEST_UTIL_H
#define GZIP_TEST_UTIL_H

#include <zlib-ng.h>

#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "fast_reader.h"
#include "framework/temp_path.h"

#define GZT_CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL: %s:%d: %s\n", __FILE__, __LINE__, #c); exit(1); } } while (0)

static inline void gzt_put32(unsigned char *p, uint32_t v)
{
    for (int i = 0; i < 4; ++i) p[i] = (unsigned char)(v >> (8 * i));
}

/* Use raw deflate so optional gzip fields and member boundaries are under test
 * control. Z_BLOCK forces many non-byte-aligned, dictionary-dependent entries. */
static inline void gzt_write_member_blocks(int fd, const unsigned char *payload, size_t size, int optional, int level, size_t block_size)
{
    unsigned char header[128] = {0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3};
    size_t hlen = 10;
    if (optional) {
        header[3] = 1 | 2 | 4 | 8 | 16;
        static const unsigned char fields[] = {8, 0, 'X', 'Y', 4, 0, 't', 'e', 's', 't',
                                               'r', 'e', 'a', 'd', 's', 0, 'n', 'o', 't', 'e', 0};
        memcpy(header + hlen, fields, sizeof(fields));
        hlen += sizeof(fields);
        uint32_t crc = zng_crc32(0, header, (uint32_t)hlen);
        header[hlen++] = (unsigned char)crc;
        header[hlen++] = (unsigned char)(crc >> 8);
    }
    GZT_CHECK(bwa_test_write_all(fd, header, hlen) == 0);
    const size_t cap = size * 2 + 65536;
    unsigned char *compressed = (unsigned char *)malloc(cap);
    GZT_CHECK(compressed != NULL);
    zng_stream z;
    memset(&z, 0, sizeof(z));
    GZT_CHECK(zng_deflateInit2(&z, level, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY) == Z_OK);
    z.next_out = compressed;
    z.avail_out = (uint32_t)cap;
    size_t done = 0;
    while (done < size) {
        size_t take = size - done;
        if (take > block_size) take = block_size;
        z.next_in = payload + done;
        z.avail_in = (uint32_t)take;
        GZT_CHECK(zng_deflate(&z, Z_BLOCK) == Z_OK);
        GZT_CHECK(z.avail_in == 0 && z.avail_out > 0);
        done += take;
    }
    GZT_CHECK(zng_deflate(&z, Z_FINISH) == Z_STREAM_END);
    const size_t clen = cap - z.avail_out;
    GZT_CHECK(zng_deflateEnd(&z) == Z_OK);
    GZT_CHECK(bwa_test_write_all(fd, compressed, clen) == 0);
    free(compressed);
    unsigned char trailer[8];
    gzt_put32(trailer, zng_crc32(0, payload, (uint32_t)size));
    gzt_put32(trailer + 4, (uint32_t)size);
    GZT_CHECK(bwa_test_write_all(fd, trailer, sizeof(trailer)) == 0);
}

/* One gzip member holding one final stored block, as bgzip -l 0 writes it:
 * the payload is followed directly by its CRC-32 and size. */
static inline void gzt_write_stored_member(int fd, const unsigned char *payload, size_t size)
{
    GZT_CHECK(size <= 65535);
    unsigned char head[15] = {0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff, 1};
    head[11] = (unsigned char)size;
    head[12] = (unsigned char)(size >> 8);
    head[13] = (unsigned char)~size;
    head[14] = (unsigned char)(~size >> 8);
    GZT_CHECK(bwa_test_write_all(fd, head, sizeof(head)) == 0);
    GZT_CHECK(bwa_test_write_all(fd, payload, size) == 0);
    unsigned char trailer[8];
    gzt_put32(trailer, zng_crc32(0, payload, (uint32_t)size));
    gzt_put32(trailer + 4, (uint32_t)size);
    GZT_CHECK(bwa_test_write_all(fd, trailer, sizeof(trailer)) == 0);
}

static inline unsigned char *gzt_read_file(const char *path, size_t *length)
{
    int fd = open(path, O_RDONLY);
    struct stat st;
    GZT_CHECK(fd >= 0 && fstat(fd, &st) == 0 && st.st_size >= 0);
    *length = (size_t)st.st_size;
    unsigned char *data = (unsigned char *)malloc(*length + 1);
    GZT_CHECK(data != NULL);
    size_t pos = 0;
    while (pos < *length) {
        ssize_t n = read(fd, data + pos, *length - pos);
        GZT_CHECK(n > 0);
        pos += (size_t)n;
    }
    GZT_CHECK(close(fd) == 0);
    return data;
}

static inline void gzt_write_file(const char *path, const void *data, size_t length)
{
    int fd = open(path, O_WRONLY | O_CREAT | O_TRUNC, 0600);
    GZT_CHECK(fd >= 0);
    GZT_CHECK(bwa_test_write_all(fd, data, length) == 0);
    GZT_CHECK(close(fd) == 0);
}

static inline void gzt_ordinary_oracle(const char *path, const unsigned char *expected, size_t length)
{
    const char *error = NULL;
    fast_reader_t *r = fast_reader_dopen(open(path, O_RDONLY), &error);
    GZT_CHECK(r != NULL);
    unsigned char data[997];
    size_t pos = 0;
    for (;;) {
        int n = fast_reader_read(r, data, (int)sizeof(data));
        GZT_CHECK(n >= 0);
        if (n == 0) break;
        GZT_CHECK((size_t)n <= length - pos);
        GZT_CHECK(memcmp(expected + pos, data, (size_t)n) == 0);
        pos += (size_t)n;
    }
    GZT_CHECK(pos == length);
    fast_reader_close(r);
}

/* One whole gzip file of `data`, deflated in `block`-byte Z_BLOCK chunks. */
static inline void gzt_write_gzip_file(const char *path, const unsigned char *data, size_t length, size_t block)
{
    int fd = open(path, O_WRONLY | O_CREAT | O_TRUNC, 0600);
    GZT_CHECK(fd >= 0);
    gzt_write_member_blocks(fd, data, length, 0, 6, block);
    GZT_CHECK(close(fd) == 0);
}

#endif /* GZIP_TEST_UTIL_H */
