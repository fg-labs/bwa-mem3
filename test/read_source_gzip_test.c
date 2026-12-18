/* Indexed gzip segments, including member-crossing batches and the common
 * expected-byte CRC gate. Fixtures are generated; no aligner or MPI build. */
#include "read_source.h"
#include "gzip_index.h"
#include "framework/temp_path.h"
#include "gzip_test_util.h"

#include <libdeflate.h>
#include <zlib-ng.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL: %s:%d: %s\n", __FILE__, __LINE__, #c); exit(1); } } while (0)
#define RECORDS 200

typedef struct {
    gzip_checkpoint_t point;
    int *released;
} owner_t;

typedef struct {
    int fd, next, zero_done, bad_crc, bad_range, null_point, empty_crc, zero_range, bad_fd;
    int allocated, released;
    const unsigned char *bytes;
    const uint64_t *bounds;
    gzip_index_t *index;
} fixture_t;

static void release_point(void *context)
{
    owner_t *owner = (owner_t *)context;
    ++*owner->released;
    free(owner);
}

static int next_segment(void *context, rs_segment_t *seg)
{
    fixture_t *f = (fixture_t *)context;
    if (f->next == RECORDS) {
        seg->kind = RS_SEG_END;
        return 0;
    }
    const int first = f->next;
    int end = first + 7;
    if (end > RECORDS) end = RECORDS;
    if (!f->zero_done && (first == 28 || f->empty_crc || f->zero_range)) {
        end = first;
        f->zero_done = 1;
    } else f->next = end;
    owner_t *owner = (owner_t *)calloc(1, sizeof(*owner));
    CHECK(owner != NULL);
    CHECK(gzip_index_find(f->index, f->bounds[first], &owner->point) == 0);
    owner->released = &f->released;
    ++f->allocated;
    seg->kind = RS_SEG_FILE_GZIP;
    seg->fd = f->bad_fd ? -1 : f->fd;
    seg->offset = f->bad_range ? UINT64_MAX : f->bounds[first];
    seg->len = (size_t)(f->bounds[end] - f->bounds[first]);
    seg->gzip_checkpoint = f->null_point ? NULL : &owner->point;
    seg->gzip_compressed_size = gzip_index_compressed_size(f->index);
    seg->gzip_uncompressed_size = gzip_index_uncompressed_size(f->index);
    seg->free_buf = release_point;
    seg->buf_ctx = owner;
    seg->input_start = first == 0;
    seg->input_end = end == RECORDS;
    seg->check_crc = 1;
    seg->crc = libdeflate_crc32(0, f->bytes + f->bounds[first], seg->len);
    if (f->bad_crc || f->empty_crc) seg->crc ^= 1;
    return 0;
}

int main(void)
{
    char dir[BWA_TEST_PATH_MAX], path[BWA_TEST_PATH_MAX], sidecar[BWA_TEST_PATH_MAX];
    CHECK(bwa_test_mkdtemp(dir, sizeof(dir), "read-source-gzip") == 0);
    CHECK(snprintf(path, sizeof(path), "%s/reads.gz", dir) < (int)sizeof(path));
    CHECK(snprintf(sidecar, sizeof(sidecar), "%s/index.gzi", dir) < (int)sizeof(sidecar));
    unsigned char payload[65536];
    uint64_t bounds[RECORDS + 1];
    size_t length = 0;
    for (int n = 0; n < RECORDS; ++n) {
        bounds[n] = length;
        int got = snprintf((char *)payload + length, sizeof(payload) - length,
                           "@read%d\nACGTACGTTGCAACGT\n+\nIIIIIIIIIIIIIIII\n", n);
        CHECK(got > 0 && (size_t)got < sizeof(payload) - length);
        length += (size_t)got;
    }
    bounds[RECORDS] = length;
    int fd = open(path, O_RDWR | O_CREAT | O_TRUNC, 0600);
    CHECK(fd >= 0);
    const size_t split = length / 2 + 3; /* Deliberately inside a record. */
    gzt_write_member_blocks(fd, payload, split, 0, 6, 256);
    gzt_write_member_blocks(fd, payload, 0, 0, 6, 256);
    gzt_write_member_blocks(fd, payload + split, length - split, 0, 6, 256);
    gzip_index_error_t error;
    CHECK(gzip_index_build(fd, sidecar, 128, &error) == 0);
    gzip_index_t *index = gzip_index_load(fd, sidecar, &error);
    CHECK(index != NULL && lseek(fd, 5, SEEK_SET) == 5);
    fixture_t f = {0};
    f.fd = fd;
    f.bytes = payload;
    f.bounds = bounds;
    f.index = index;
    read_source_t *source = read_source_new(next_segment, &f);
    unsigned char bytes[29];
    size_t total = 0;
    int got, breaks = 0;
    while ((got = read_source_read(source, bytes, sizeof(bytes))) != 0) {
        if (got == FR_SRC_BREAK) { ++breaks; continue; }
        CHECK(got > 0 && (size_t)got <= length - total);
        CHECK(memcmp(bytes, payload + total, (size_t)got) == 0);
        total += (size_t)got;
    }
    CHECK(total == length && breaks > 20 && f.zero_done);
    read_source_free(source);
    CHECK(f.allocated == f.released && lseek(fd, 0, SEEK_CUR) == 5);
    for (int fault = 0; fault < 7; ++fault) {
        f.next = f.zero_done = f.allocated = f.released = 0;
        f.bad_crc = fault == 0;
        f.bad_range = fault == 1 || fault == 4;
        f.null_point = fault == 2 || fault == 5;
        f.empty_crc = fault == 3;
        f.zero_range = fault >= 4;
        f.bad_fd = fault == 6;
        source = read_source_new(next_segment, &f);
        do { got = read_source_read(source, bytes, sizeof(bytes)); } while (got > 0 || got == FR_SRC_BREAK);
        CHECK(got == -1 && f.allocated == 1);
        CHECK(read_source_read(source, bytes, sizeof(bytes)) == -1);
        read_source_free(source);
        CHECK(f.released == f.allocated && fcntl(fd, F_GETFD) >= 0);
    }
    memset(&f, 0, sizeof(f));
    f.fd = fd; f.bytes = payload; f.bounds = bounds; f.index = index;
    source = read_source_new(next_segment, &f);
    CHECK(read_source_read(source, bytes, 1) == 1);
    read_source_free(source);
    CHECK(f.allocated == 1 && f.released == 1 && lseek(fd, 0, SEEK_CUR) == 5);
    gzip_index_free(index);
    CHECK(close(fd) == 0 && bwa_test_remove_flat_dir(dir) == 0);
    fprintf(stderr, "PASS: indexed gzip segments, member/zero/last ranges, CRC failure and ownership\n");
    return 0;
}
