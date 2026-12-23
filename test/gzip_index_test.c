/* Generated gzip corpus, restart extraction against the ordinary reader, and
 * portable-sidecar validation. No data fixtures and no aligner/index build. */
#include "gzip_index.h"
#include "fast_reader.h"
#include "framework/temp_path.h"
#include "gzip_test_util.h"

#include <zlib-ng.h>

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL: %s:%d: %s\n", __FILE__, __LINE__, #c); exit(1); } } while (0)
#define INDEX_HEADER_SIZE 80u
#define INDEX_RECORD_SIZE 48u

static uint32_t rng = 0x64d28a19u;
static uint32_t random32(void)
{
    rng ^= rng << 13;
    rng ^= rng >> 17;
    rng ^= rng << 5;
    return rng;
}

static void put32(unsigned char *p, uint32_t v)
{
    for (int i = 0; i < 4; ++i) p[i] = (unsigned char)(v >> (8 * i));
}

static void put64(unsigned char *p, uint64_t v)
{
    for (int i = 0; i < 8; ++i) p[i] = (unsigned char)(v >> (8 * i));
}

static uint32_t get32(const unsigned char *p)
{
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}

static void write_member(int fd, const unsigned char *payload, size_t size, int optional, int level)
{
    gzt_write_member_blocks(fd, payload, size, optional, level, 1379);
}

static void checksum_sidecar(unsigned char *data, size_t length)
{
    CHECK(length >= INDEX_HEADER_SIZE && length <= UINT32_MAX);
    put32(data + 60, 0);
    put32(data + 60, zng_crc32(0, data, (uint32_t)length));
}

static void check_range(int fd, const gzip_index_t *index, const unsigned char *expected,
                        uint64_t offset, uint64_t length)
{
    gzip_checkpoint_t checkpoint;
    gzip_index_error_t error;
    CHECK(gzip_index_find(index, offset, &checkpoint) == 0);
    const off_t old = lseek(fd, 0, SEEK_CUR);
    gzip_range_reader_t *r = gzip_range_open(fd, gzip_index_compressed_size(index),
                                            gzip_index_uncompressed_size(index), &checkpoint,
                                            offset, length, &error);
    if (r == NULL) fprintf(stderr, "range open at %llu: %s\n", (unsigned long long)offset, error.message);
    CHECK(r != NULL);
    unsigned char output[701];
    uint64_t pos = 0;
    while (pos < length) {
        int request = 1 + (int)(random32() % sizeof(output));
        int got = gzip_range_read(r, output, request);
        if (got < 0) fprintf(stderr, "range at %llu+%llu: %s\n", (unsigned long long)offset,
                             (unsigned long long)pos, gzip_range_error(r)->message);
        CHECK(got > 0 && (uint64_t)got <= length - pos);
        CHECK(memcmp(output, expected + (size_t)(offset + pos), (size_t)got) == 0);
        pos += (uint64_t)got;
    }
    CHECK(gzip_range_read(r, output, (int)sizeof(output)) == 0);
    CHECK(gzip_range_read(r, output, (int)sizeof(output)) == 0);
    CHECK(lseek(fd, 0, SEEK_CUR) == old);
    gzip_range_free(r);
}

/* The checkpoint gzip_index_find must return for `offset`: the last one whose
 * decompressed offset is not after it (a linear oracle for the bisection). */
static void expect_find(const gzip_index_t *index, uint64_t offset)
{
    size_t want = SIZE_MAX;
    gzip_checkpoint_t point, found;
    for (size_t k = 0; k < gzip_index_checkpoint_count(index); ++k) {
        CHECK(gzip_index_get_checkpoint(index, k, &point) == 0);
        if (point.uncompressed_offset <= offset) want = k;
    }
    CHECK(want != SIZE_MAX);
    CHECK(gzip_index_get_checkpoint(index, want, &point) == 0);
    CHECK(gzip_index_find(index, offset, &found) == 0);
    CHECK(found.compressed_offset == point.compressed_offset && found.uncompressed_offset == point.uncompressed_offset &&
          found.member_bytes == point.member_bytes && found.bits == point.bits);
}

/* A checkpoint inside a member with a full dictionary, preferring residual
 * bits, so each validation probe is the only rule that can reject it. */
static size_t mid_member_checkpoint(const gzip_index_t *index)
{
    size_t chosen = SIZE_MAX;
    gzip_checkpoint_t point;
    for (size_t k = 1; k < gzip_index_checkpoint_count(index); ++k) {
        CHECK(gzip_index_get_checkpoint(index, k, &point) == 0);
        if (point.member_bytes < GZIP_INDEX_WINDOW) continue;
        if (chosen == SIZE_MAX || point.bits != 0) chosen = k;
        if (point.bits != 0) break;
    }
    CHECK(chosen != SIZE_MAX);
    return chosen;
}

/* Whether `dir` still holds a temporary name of the index publisher. */
static int has_temporary(const char *dir)
{
    DIR *d = opendir(dir);
    CHECK(d != NULL);
    int found = 0;
    for (struct dirent *e; (e = readdir(d)) != NULL;)
        if (strstr(e->d_name, ".tmp.") != NULL) found = 1;
    CHECK(closedir(d) == 0);
    return found;
}

static size_t record_position(const unsigned char *data, size_t length, size_t number)
{
    size_t position = INDEX_HEADER_SIZE;
    for (size_t i = 0; i <= number; ++i) {
        CHECK(position <= length && length - position >= INDEX_RECORD_SIZE);
        const uint32_t dictionary = get32(data + position + 28);
        CHECK(dictionary <= GZIP_INDEX_WINDOW && dictionary <= length - position - INDEX_RECORD_SIZE);
        if (i == number) return position;
        position += INDEX_RECORD_SIZE + dictionary;
    }
    CHECK(0);
    return 0;
}

static void sidecar_errors(int source_fd, const char *valid_path, const char *bad_path)
{
    size_t length;
    unsigned char *valid = gzt_read_file(valid_path, &length);
    unsigned char *bad = (unsigned char *)malloc(length + 1);
    CHECK(bad != NULL && length >= INDEX_HEADER_SIZE + INDEX_RECORD_SIZE);
    CHECK(get32(valid + 8) == 1);
    gzip_index_error_t error;
    static const unsigned fields[] = {0, 8, 12, 16, 20, 24, 32, 40, 48, 56, 64, 68,
                                      INDEX_HEADER_SIZE, INDEX_HEADER_SIZE + 8,
                                      INDEX_HEADER_SIZE + 16, INDEX_HEADER_SIZE + 28,
                                      INDEX_HEADER_SIZE + 32, INDEX_HEADER_SIZE + 36};
    for (size_t i = 0; i < sizeof(fields) / sizeof(fields[0]); ++i) {
        memcpy(bad, valid, length);
        if (fields[i] == 40) put64(bad + fields[i], UINT64_MAX);
        else if (fields[i] == 48) put64(bad + fields[i], 0);
        else if (fields[i] == INDEX_HEADER_SIZE + 28) put32(bad + fields[i], GZIP_INDEX_WINDOW + 1);
        else if (fields[i] == INDEX_HEADER_SIZE + 32) put32(bad + fields[i], 8);
        else bad[fields[i]] ^= 0x80;
        checksum_sidecar(bad, length);
        gzt_write_file(bad_path, bad, length);
        gzip_index_t *index = gzip_index_load(source_fd, bad_path, &error);
        CHECK(index == NULL && error.message[0] != '\0');
    }
    /* The same record mutations on a mid-member record, where no ordering or
     * origin rule applies, so each field's own bound must reject it. */
    gzip_index_t *table = gzip_index_load(source_fd, valid_path, &error);
    CHECK(table != NULL);
    const size_t middle = record_position(valid, length, mid_member_checkpoint(table));
    gzip_index_free(table);
    for (int field = 0; field < 3; ++field) {
        memcpy(bad, valid, length);
        if (field == 0) put64(bad + middle + 16, (uint64_t)get32(bad + middle + 8) + 1 + ((uint64_t)get32(bad + middle + 12) << 32));
        if (field == 1) put32(bad + middle + 28, GZIP_INDEX_WINDOW - 1);
        if (field == 2) put32(bad + middle + 32, 8);
        checksum_sidecar(bad, length);
        gzt_write_file(bad_path, bad, length);
        CHECK(gzip_index_load(source_fd, bad_path, &error) == NULL);
        CHECK(strstr(error.message, "invalid gzip checkpoint") != NULL || strstr(error.message, "dictionary") != NULL);
    }
    /* Only the origin check ties checkpoint 0 to the end of the first header. */
    memcpy(bad, valid, length);
    put64(bad + INDEX_HEADER_SIZE, (uint64_t)get32(bad + INDEX_HEADER_SIZE) + 1);
    checksum_sidecar(bad, length);
    gzt_write_file(bad_path, bad, length);
    CHECK(gzip_index_load(source_fd, bad_path, &error) == NULL);
    CHECK(strstr(error.message, "first checkpoint") != NULL);
    /* Integrity checks cover both the header and the complete record payload:
     * a flipped dictionary byte, which no structural check reads, is caught
     * by the sidecar CRC alone. */
    const uint32_t middle_dictionary = get32(valid + middle + 28);
    CHECK(middle_dictionary > 0);
    memcpy(bad, valid, length);
    bad[middle + INDEX_RECORD_SIZE + middle_dictionary / 2] ^= 1;
    gzt_write_file(bad_path, bad, length);
    CHECK(gzip_index_load(source_fd, bad_path, &error) == NULL);
    CHECK(strstr(error.message, "gzip index checksum mismatch") != NULL);
    memcpy(bad, valid, length);
    bad[length - 1] ^= 1;
    gzt_write_file(bad_path, bad, length);
    CHECK(gzip_index_load(source_fd, bad_path, &error) == NULL);
    for (size_t n = 0; n < INDEX_HEADER_SIZE + 3; n += 7) {
        gzt_write_file(bad_path, valid, n);
        CHECK(gzip_index_load(source_fd, bad_path, &error) == NULL);
    }
    gzt_write_file(bad_path, valid, length - 1);
    CHECK(gzip_index_load(source_fd, bad_path, &error) == NULL);
    /* A duplicate offset late in the table fails after earlier dictionaries
     * have been allocated, exercising partial-load cleanup. */
    const uint64_t count = (uint64_t)get32(valid + 40) | (uint64_t)get32(valid + 44) << 32;
    CHECK(count > 2 && count <= SIZE_MAX);
    const size_t last = record_position(valid, length, (size_t)count - 1);
    memcpy(bad, valid, length);
    memcpy(bad + last, bad + INDEX_HEADER_SIZE, 8);
    checksum_sidecar(bad, length);
    gzt_write_file(bad_path, bad, length);
    CHECK(gzip_index_load(source_fd, bad_path, &error) == NULL);
    CHECK(strstr(error.message, "ordering") != NULL);
    /* The count fits the file's minimum-record capacity, but leaves no room
     * for a real dictionary: reject before allocating that dictionary. */
    memcpy(bad, valid, length);
    put64(bad + 40, (length - INDEX_HEADER_SIZE) / INDEX_RECORD_SIZE);
    checksum_sidecar(bad, length);
    gzt_write_file(bad_path, bad, length);
    CHECK(gzip_index_load(source_fd, bad_path, &error) == NULL);
    CHECK(strstr(error.message, "dictionary") != NULL);
    const size_t dictionary_record = record_position(valid, length, 2);
    const uint32_t dictionary_length = get32(valid + dictionary_record + 28);
    CHECK(dictionary_length > 0);
    gzt_write_file(bad_path, valid, dictionary_record + INDEX_RECORD_SIZE + dictionary_length - 1);
    CHECK(gzip_index_load(source_fd, bad_path, &error) == NULL);
    CHECK(strstr(error.message, "dictionary") != NULL);
    /* Even a checksum covering appended bytes cannot excuse a non-exact EOF. */
    memcpy(bad, valid, length);
    bad[length] = 0;
    checksum_sidecar(bad, length + 1);
    gzt_write_file(bad_path, bad, length + 1);
    CHECK(gzip_index_load(source_fd, bad_path, &error) == NULL);
    CHECK(strstr(error.message, "trailing") != NULL);
    free(bad);
    free(valid);
}

/* The sidecar's owner makes it owner-only while a rebuild runs. */
static void tighten_destination(const char *path) { CHECK(chmod(path, 0600) == 0); }

static void build_failures(const char *source, const char *destination, const char *bad_source, int fd)
{
    size_t size;
    unsigned char *gzip = gzt_read_file(source, &size);
    static const unsigned char sentinel[] = "previous sidecar remains intact";
    gzip_index_error_t error;
    CHECK(gzip_index_build(fd, source, 4096, &error) == -1);
    CHECK(gzip_index_build(fd, destination, 0, &error) == -1);
    gzt_write_file(destination, sentinel, sizeof(sentinel));
    for (int which = 0; which < 7; ++which) {
        unsigned char saved = gzip[3];
        size_t length = size;
        if (which == 0) length -= 1;
        if (which == 1) length = 13;
        if (which == 2) gzip[size - 8] ^= 1;
        if (which == 3) gzip[size - 4] ^= 1;
        if (which == 4) gzip[3] |= 0x20;
        if (which == 5) gzip[31] ^= 1; /* first optional member's FHCRC */
        gzt_write_file(bad_source, gzip, length);
        if (which == 6) {
            int append = open(bad_source, O_WRONLY | O_APPEND);
            CHECK(append >= 0 && bwa_test_write_all(append, "junk", 4) == 0 && close(append) == 0);
        }
        int bad_fd = open(bad_source, O_RDONLY);
        CHECK(bad_fd >= 0);
        CHECK(gzip_index_build(bad_fd, destination, 4096, &error) == -1);
        CHECK(error.message[0] != '\0');
        CHECK(close(bad_fd) == 0);
        size_t kept_size;
        unsigned char *kept = gzt_read_file(destination, &kept_size);
        CHECK(kept_size == sizeof(sentinel) && memcmp(kept, sentinel, sizeof(sentinel)) == 0);
        free(kept);
        if (which == 2) gzip[size - 8] ^= 1;
        if (which == 3) gzip[size - 4] ^= 1;
        if (which == 5) gzip[31] ^= 1;
        gzip[3] = saved;
    }
    free(gzip);
    /* A failure after the temporary file is written leaves no temporary file
     * and the previous sidecar as it was. */
    char dir[BWA_TEST_PATH_MAX];
    CHECK(snprintf(dir, sizeof(dir), "%s", destination) < (int)sizeof(dir));
    *strrchr(dir, '/') = '\0';
    gzip_index_test_fail_publish = 1;
    CHECK(gzip_index_build(fd, destination, 4096, &error) == -1);
    gzip_index_test_fail_publish = 0;
    size_t kept_size;
    unsigned char *kept = gzt_read_file(destination, &kept_size);
    CHECK(kept_size == sizeof(sentinel) && memcmp(kept, sentinel, sizeof(sentinel)) == 0);
    free(kept);
    CHECK(!has_temporary(dir));
    /* A sidecar made owner-only after the build read its mode keeps that mode:
     * the mode kept is the one of the file actually replaced. */
    CHECK(chmod(destination, 0644) == 0);
    gzip_index_test_before_publish = tighten_destination;
    CHECK(gzip_index_build(fd, destination, 4096, &error) == 0);
    gzip_index_test_before_publish = NULL;
    struct stat replaced;
    CHECK(stat(destination, &replaced) == 0 && (replaced.st_mode & 0777) == 0600);
    CHECK(!has_temporary(dir));
}

static void range_errors(int source_fd, const gzip_index_t *index)
{
    gzip_checkpoint_t checkpoint;
    gzip_index_error_t error;
    CHECK(gzip_index_find(index, 0, &checkpoint) == 0);
    const uint64_t compressed = gzip_index_compressed_size(index);
    const uint64_t total = gzip_index_uncompressed_size(index);
    CHECK(gzip_range_open(source_fd, compressed, total, &checkpoint, total, 1, &error) == NULL);
    CHECK(gzip_range_open(source_fd, compressed, total, &checkpoint, UINT64_MAX, 2, &error) == NULL);
    CHECK(gzip_index_find(index, total + 1, &checkpoint) == -1);
    CHECK(gzip_index_find(index, 0, &checkpoint) == 0);
    checkpoint.bits = 8;
    CHECK(gzip_range_open(source_fd, compressed, total, &checkpoint, 0, 1, &error) == NULL);
    checkpoint.bits = 0;
    checkpoint.dictionary_length = GZIP_INDEX_WINDOW + 1;
    CHECK(gzip_range_open(source_fd, compressed, total, &checkpoint, 0, 1, &error) == NULL);
    CHECK(gzip_index_find(index, 0, &checkpoint) == 0);
    gzip_range_reader_t *r = gzip_range_open(source_fd, compressed, total, &checkpoint, 0, 1, &error);
    CHECK(r != NULL);
    unsigned char b;
    CHECK(gzip_range_read(r, &b, 0) == -1);
    CHECK(gzip_range_read(r, &b, 1) == -1);
    CHECK(gzip_range_error(r)->message[0] != '\0');
    gzip_range_free(r);
    CHECK(gzip_range_open(-1, compressed, total, &checkpoint, 0, 1, &error) == NULL);
    CHECK(gzip_index_get_checkpoint(index, gzip_index_checkpoint_count(index), &checkpoint) == -1);
    /* Each restart-state bound on its own, on a checkpoint that is otherwise
     * valid and not the first. */
    const size_t middle = mid_member_checkpoint(index);
    for (int probe = 0; probe < 4; ++probe) {
        CHECK(gzip_index_get_checkpoint(index, middle, &checkpoint) == 0);
        const uint64_t at = checkpoint.uncompressed_offset;
        if (probe == 1) checkpoint.bits = 8;
        if (probe == 2) checkpoint.dictionary_length = GZIP_INDEX_WINDOW - 1;
        if (probe == 3) checkpoint.member_bytes = checkpoint.uncompressed_offset + 1;
        r = gzip_range_open(source_fd, compressed, total, &checkpoint, at, 1, &error);
        CHECK((r != NULL) == (probe == 0));
        gzip_range_free(r);
    }
    /* The index's compressed size must be the file's. */
    CHECK(gzip_index_find(index, 0, &checkpoint) == 0);
    CHECK(gzip_range_open(source_fd, compressed + 1, total, &checkpoint, 0, 1, &error) == NULL);
    CHECK(strstr(error.message, "differs") != NULL);
    /* A metadata-only change (chmod moves ctime, not the content) is not a
     * change of source: a reader open across it still reads. */
    struct stat mode;
    CHECK(fstat(source_fd, &mode) == 0);
    r = gzip_range_open(source_fd, compressed, total, &checkpoint, 0, 1, &error);
    CHECK(r != NULL);
    CHECK(fchmod(source_fd, (mode.st_mode & 07777) ^ 040) == 0);
    const int after_chmod = gzip_range_read(r, &b, 1);
    if (after_chmod != 1) fprintf(stderr, "after chmod: %s\n", gzip_range_error(r)->message);
    CHECK(after_chmod == 1);
    gzip_range_free(r);
    CHECK(fchmod(source_fd, mode.st_mode & 07777) == 0);
    CHECK(gzip_index_find(index, 0, &checkpoint) == 0);
    r = gzip_range_open(source_fd, compressed, total, &checkpoint, 0, 1, &error);
    CHECK(r != NULL);
    unsigned char original, changed;
    CHECK(pread(source_fd, &original, 1, 4) == 1);
    changed = original ^ 1; /* Valid gzip MTIME edit, outside the decoded range. */
    struct stat unchanged, rewritten;
    CHECK(fstat(source_fd, &unchanged) == 0);
    CHECK(pwrite(source_fd, &changed, 1, 4) == 1);
    /* Both writes may land in one timestamp tick: move the mtime explicitly,
     * so the rewrite is a change of source whatever the clock's resolution. */
    struct timespec moved[2];
    moved[0].tv_sec = 0;
    moved[0].tv_nsec = UTIME_OMIT;
    moved[1].tv_sec = unchanged.st_mtime + 2;
    moved[1].tv_nsec = 0;
    CHECK(futimens(source_fd, moved) == 0);
    CHECK(fstat(source_fd, &rewritten) == 0 && rewritten.st_mtime != unchanged.st_mtime);
    CHECK(gzip_range_read(r, &b, 1) == -1);
    CHECK(gzip_range_read(r, &b, 1) == -1);
    CHECK(strstr(gzip_range_error(r)->message, "changed") != NULL);
    gzip_range_free(r);
    CHECK(pwrite(source_fd, &original, 1, 4) == 1);
    /* Damage the trailer before an empty middle member, then decode across it.
     * This must be a sticky data error, not a clean end of the requested range. */
    uint64_t trailer_offset = 0;
    for (size_t n = 0; n < gzip_index_checkpoint_count(index); ++n) {
        CHECK(gzip_index_get_checkpoint(index, n, &checkpoint) == 0);
        if (checkpoint.member_bytes == 0 && checkpoint.uncompressed_offset == 110123) {
            trailer_offset = checkpoint.compressed_offset - 18;
            break;
        }
    }
    CHECK(trailer_offset != 0);
    CHECK(pread(source_fd, &original, 1, (off_t)trailer_offset) == 1);
    changed = original ^ 1;
    CHECK(pwrite(source_fd, &changed, 1, (off_t)trailer_offset) == 1);
    CHECK(gzip_index_find(index, 0, &checkpoint) == 0);
    r = gzip_range_open(source_fd, compressed, total, &checkpoint, 0, 110124, &error);
    CHECK(r != NULL);
    unsigned char data[1009];
    int got;
    do { got = gzip_range_read(r, data, (int)sizeof(data)); } while (got > 0);
    CHECK(got == -1 && strstr(gzip_range_error(r)->message, "trailer") != NULL);
    CHECK(gzip_range_read(r, data, (int)sizeof(data)) == -1);
    gzip_range_free(r);
    CHECK(pwrite(source_fd, &original, 1, (off_t)trailer_offset) == 1);
}

static void compact_member_table(const char *dir)
{
    enum { MEMBERS = 192 };
    const uint32_t saved_rng = rng;
    char source[BWA_TEST_PATH_MAX], sidecar[BWA_TEST_PATH_MAX];
    CHECK(snprintf(source, sizeof(source), "%s/tiny-members.gz", dir) < (int)sizeof(source));
    CHECK(snprintf(sidecar, sizeof(sidecar), "%s/tiny-members.gzi", dir) < (int)sizeof(sidecar));
    int fd = open(source, O_RDWR | O_CREAT | O_TRUNC, 0600);
    CHECK(fd >= 0);
    unsigned char expected[MEMBERS];
    size_t length = 0;
    for (unsigned i = 0; i < MEMBERS; ++i) {
        unsigned char byte = (unsigned char)i;
        const size_t take = i % 3 == 0 ? 0 : 1;
        write_member(fd, &byte, take, 0, 6);
        if (take != 0) expected[length++] = byte;
    }
    gzt_ordinary_oracle(source, expected, length);
    gzip_index_error_t error;
    CHECK(gzip_index_build(fd, sidecar, GZIP_INDEX_DEFAULT_SPACING, &error) == 0);
    gzip_index_t *index = gzip_index_load(fd, sidecar, &error);
    CHECK(index != NULL && gzip_index_checkpoint_count(index) == MEMBERS);
    struct stat st;
    CHECK(stat(sidecar, &st) == 0);
    fprintf(stderr, "tiny-members: members=%d sidecar=%llu owned_memory=%zu\n", MEMBERS,
            (unsigned long long)st.st_size, gzip_index_test_memory_bytes(index));
    CHECK((uint64_t)st.st_size == INDEX_HEADER_SIZE + (uint64_t)MEMBERS * INDEX_RECORD_SIZE);
    CHECK(gzip_index_test_memory_bytes(index) <= 256u + (size_t)MEMBERS * 64);
    check_range(fd, index, expected, 0, length);
    for (size_t n = 0; n < MEMBERS; ++n) {
        gzip_checkpoint_t checkpoint;
        CHECK(gzip_index_get_checkpoint(index, n, &checkpoint) == 0);
        CHECK(checkpoint.member_bytes == 0 && checkpoint.dictionary_length == 0);
        CHECK(checkpoint.member_crc32 == 0 && checkpoint.bits == 0);
        for (size_t j = 0; j < GZIP_INDEX_WINDOW; ++j) CHECK(checkpoint.dictionary[j] == 0);
    }
    gzip_index_free(index);
    CHECK(close(fd) == 0);
    rng = saved_rng;
}

/* Stored members carry their payload verbatim, and each member's trailer
 * holds that payload's CRC-32. A same-size edit that keeps every trailer valid
 * therefore leaves the CRC-32 of the whole compressed file unchanged (the CRC
 * of data followed by its own CRC is a constant residue), so source identity
 * must not rest on that CRC alone. */
static void stored_member_identity(const char *dir)
{
    char source[BWA_TEST_PATH_MAX], sidecar[BWA_TEST_PATH_MAX];
    CHECK(snprintf(source, sizeof(source), "%s/stored.gz", dir) < (int)sizeof(source));
    CHECK(snprintf(sidecar, sizeof(sidecar), "%s/stored.gzi", dir) < (int)sizeof(sidecar));
    enum { LENGTH = 20000 };
    unsigned char original[LENGTH], edited[LENGTH];
    for (size_t i = 0; i < LENGTH; ++i) original[i] = (unsigned char)("ACGT"[i & 3]);
    memcpy(edited, original, LENGTH);
    for (size_t i = 0; i < LENGTH; ++i) edited[i] = original[i] == 'A' ? 'C' : original[i] == 'C' ? 'A' : original[i];
    int fd = open(source, O_RDWR | O_CREAT | O_TRUNC, 0600);
    CHECK(fd >= 0);
    gzt_write_stored_member(fd, original, LENGTH / 2);
    gzt_write_stored_member(fd, original + LENGTH / 2, LENGTH / 2);
    gzip_index_error_t error;
    CHECK(gzip_index_build(fd, sidecar, 4096, &error) == 0);
    struct stat before, after;
    CHECK(fstat(fd, &before) == 0 && ftruncate(fd, 0) == 0 && lseek(fd, 0, SEEK_SET) == 0);
    gzt_write_stored_member(fd, edited, LENGTH / 2);
    gzt_write_stored_member(fd, edited + LENGTH / 2, LENGTH / 2);
    CHECK(fstat(fd, &after) == 0 && after.st_size == before.st_size);
    gzt_ordinary_oracle(source, edited, LENGTH);
    gzip_index_t *stale = gzip_index_load(fd, sidecar, &error);
    if (stale != NULL) fprintf(stderr, "stored same-size edit with valid trailers was accepted\n");
    CHECK(stale == NULL && strstr(error.message, "differs") != NULL);
    CHECK(close(fd) == 0);
}

/* Creating/renaming a known name needs write+search, not directory listing.
 * Exercise both explicit directories and the publisher's current-directory case. */
static void write_search_directory(const char *dir)
{
    if (geteuid() == 0) {
        fprintf(stderr, "SKIP: write/search-only directory requires a non-root user\n");
        return;
    }
    char source[BWA_TEST_PATH_MAX], restricted[BWA_TEST_PATH_MAX];
    char sidecar[BWA_TEST_PATH_MAX], probe[BWA_TEST_PATH_MAX];
    CHECK(snprintf(source, sizeof(source), "%s/permissions.gz", dir) < (int)sizeof(source));
    CHECK(snprintf(restricted, sizeof(restricted), "%s/write-search", dir) < (int)sizeof(restricted));
    CHECK(snprintf(sidecar, sizeof(sidecar), "%s/reads.gzi", restricted) < (int)sizeof(sidecar));
    CHECK(snprintf(probe, sizeof(probe), "%s/probe", restricted) < (int)sizeof(probe));
    CHECK(mkdir(restricted, 0700) == 0);
    const unsigned char payload[] = "read history in a write-and-search-only directory";
    int fd = open(source, O_RDWR | O_CREAT | O_EXCL, 0600);
    CHECK(fd >= 0);
    write_member(fd, payload, sizeof(payload), 0, 6);
    const int cwd = open(".", O_RDONLY);
    CHECK(cwd >= 0);
    CHECK(chmod(restricted, 0300) == 0);
    DIR *listing = opendir(restricted);
    if (listing != NULL) closedir(listing);
    CHECK(listing == NULL && errno == EACCES);
    /* An independent filesystem oracle: ordinary create and rename work. */
    int created = open(probe, O_WRONLY | O_CREAT | O_EXCL, 0600);
    CHECK(created >= 0 && close(created) == 0);
    CHECK(rename(probe, sidecar) == 0 && unlink(sidecar) == 0);
    for (int relative = 0; relative < 2; ++relative) {
        if (relative) CHECK(chdir(restricted) == 0);
        const char *path = relative ? "reads.gzi" : sidecar;
        gzip_index_error_t error;
        int result = 0;
        static const unsigned char sentinel[] = "previous sidecar remains intact";
        for (int rebuild = 0; rebuild < 2 && result == 0; ++rebuild) {
            if (rebuild) gzt_write_file(path, sentinel, sizeof(sentinel));
            result = gzip_index_build(fd, path, 4096, &error);
            if (result != 0) fprintf(stderr, "write/search-only publication: %s\n", error.message);
            else {
                gzip_index_t *index = gzip_index_load(fd, path, &error);
                CHECK(index != NULL);
                check_range(fd, index, payload, 0, sizeof(payload));
                gzip_index_free(index);
            }
        }
        if (relative) CHECK(fchdir(cwd) == 0);
        /* Restore listing permission even when the regression fails. */
        CHECK(chmod(restricted, 0700) == 0);
        CHECK(result == 0);
        gzt_write_file(sidecar, sentinel, sizeof(sentinel));
        CHECK(chmod(restricted, 0300) == 0);
        if (relative) CHECK(chdir(restricted) == 0);
        gzip_index_test_fail_publish = 1;
        result = gzip_index_build(fd, path, 4096, &error);
        gzip_index_test_fail_publish = 0;
        if (relative) CHECK(fchdir(cwd) == 0);
        CHECK(chmod(restricted, 0700) == 0);
        CHECK(result == -1 && strstr(error.message, "test: publish failure") != NULL);
        size_t kept_size;
        unsigned char *kept = gzt_read_file(sidecar, &kept_size);
        CHECK(kept_size == sizeof(sentinel) && memcmp(kept, sentinel, sizeof(sentinel)) == 0);
        free(kept);
        CHECK(!has_temporary(restricted));
        CHECK(unlink(sidecar) == 0);
        CHECK(chmod(restricted, 0300) == 0);
    }
    CHECK(chmod(restricted, 0700) == 0);
    CHECK(close(cwd) == 0 && close(fd) == 0 && rmdir(restricted) == 0);
    fprintf(stderr, "PASS: write/search-only directory publication and replacement (non-root)\n");
}

int main(void)
{
    char dir[BWA_TEST_PATH_MAX], source[BWA_TEST_PATH_MAX], sidecar[BWA_TEST_PATH_MAX];
    char second[BWA_TEST_PATH_MAX], bad[BWA_TEST_PATH_MAX], bad_gzip[BWA_TEST_PATH_MAX], alias[BWA_TEST_PATH_MAX];
    CHECK(bwa_test_mkdtemp(dir, sizeof(dir), "gzip-index-test") == 0);
    write_search_directory(dir);
    compact_member_table(dir);
    stored_member_identity(dir);
    CHECK(snprintf(source, sizeof(source), "%s/reads.gz", dir) < (int)sizeof(source));
    CHECK(snprintf(sidecar, sizeof(sidecar), "%s/reads.gzi", dir) < (int)sizeof(sidecar));
    CHECK(snprintf(second, sizeof(second), "%s/second.gzi", dir) < (int)sizeof(second));
    CHECK(snprintf(bad, sizeof(bad), "%s/bad.gzi", dir) < (int)sizeof(bad));
    CHECK(snprintf(bad_gzip, sizeof(bad_gzip), "%s/bad.gz", dir) < (int)sizeof(bad_gzip));
    CHECK(snprintf(alias, sizeof(alias), "%s/alias.gz", dir) < (int)sizeof(alias));
    const size_t length = 225321;
    unsigned char *payload = (unsigned char *)malloc(length);
    CHECK(payload != NULL);
    for (size_t i = 0; i < length; ++i)
        payload[i] = i > 40000 && (i % 11) != 0 ? payload[i - 29013] : (unsigned char)random32();
    int fd = open(source, O_RDWR | O_CREAT | O_TRUNC, 0600);
    CHECK(fd >= 0);
    write_member(fd, payload, 0, 1, 6);
    write_member(fd, payload, 110123, 1, 6);
    write_member(fd, payload, 0, 0, 6);
    write_member(fd, payload + 110123, length - 110123, 0, 6);
    write_member(fd, payload, 0, 0, 6);
    gzt_ordinary_oracle(source, payload, length);
    CHECK(lseek(fd, 7, SEEK_SET) == 7);
    gzip_index_error_t error;
    if (gzip_index_build(fd, sidecar, 4096, &error) != 0) {
        fprintf(stderr, "build: %s at %llu\n", error.message, (unsigned long long)error.offset);
        CHECK(0);
    }
    CHECK(lseek(fd, 0, SEEK_CUR) == 7);
    gzip_index_t *index = gzip_index_load(fd, sidecar, &error);
    if (index == NULL) fprintf(stderr, "load: %s\n", error.message);
    CHECK(index != NULL);
    CHECK(gzip_index_uncompressed_size(index) == length);
    CHECK(gzip_index_checkpoint_count(index) > 20);
    fprintf(stderr, "corpus: decompressed=%zu compressed=%llu checkpoints=%zu checkpoint_payload=%zu\n",
            length, (unsigned long long)gzip_index_compressed_size(index),
            gzip_index_checkpoint_count(index), sizeof(gzip_checkpoint_t));
    CHECK(lseek(fd, 0, SEEK_CUR) == 7);
    int residual = 0, dictionary = 0, duplicate_uoff = 0;
    size_t dictionary_bytes = 0;
    uint64_t previous = UINT64_MAX;
    for (size_t n = 0; n < gzip_index_checkpoint_count(index); ++n) {
        gzip_checkpoint_t checkpoint;
        CHECK(gzip_index_get_checkpoint(index, n, &checkpoint) == 0);
        residual += checkpoint.bits != 0;
        dictionary += checkpoint.dictionary_length == GZIP_INDEX_WINDOW;
        CHECK(checkpoint.dictionary_length <= SIZE_MAX - dictionary_bytes);
        dictionary_bytes += checkpoint.dictionary_length;
        duplicate_uoff += checkpoint.uncompressed_offset == previous;
        previous = checkpoint.uncompressed_offset;
        uint64_t start = checkpoint.uncompressed_offset;
        expect_find(index, start);
        if (start < length) expect_find(index, start + 1);
        if (start > 0) expect_find(index, start - 1);
        uint64_t count = length - start;
        if (count > 5003) count = 5003;
        check_range(fd, index, payload, start, count);
        if (start > 0) check_range(fd, index, payload, start - 1, count + 1);
    }
    CHECK(residual > 0 && dictionary > 0 && duplicate_uoff > 0);
    const size_t owned = gzip_index_test_memory_bytes(index);
    CHECK(owned >= dictionary_bytes);
    CHECK(owned - dictionary_bytes <= 256u + gzip_index_checkpoint_count(index) * 64);
    CHECK(owned - dictionary_bytes >= gzip_index_checkpoint_count(index) *
          (3 * sizeof(uint64_t) + 3 * sizeof(uint32_t) + sizeof(void *)));
    check_range(fd, index, payload, 0, length);
    check_range(fd, index, payload, length, 0);
    for (int n = 0; n < 250; ++n) {
        uint64_t start = random32() % (length + 1);
        uint64_t count = random32() % 5000;
        if (count > length - start) count = length - start;
        check_range(fd, index, payload, start, count);
    }
    CHECK(gzip_index_build(fd, second, 4096, &error) == 0);
    size_t n1, n2;
    unsigned char *p1 = gzt_read_file(sidecar, &n1), *p2 = gzt_read_file(second, &n2);
    CHECK(n1 == n2 && memcmp(p1, p2, n1) == 0);
    free(p1);
    free(p2);
    range_errors(fd, index);
    CHECK(link(source, alias) == 0);
    CHECK(gzip_index_build(fd, alias, 4096, &error) == -1);
    /* The link's target is resolved from the link's directory, which holds
     * both: a path relative to the working directory (a relative TMPDIR)
     * would dangle. */
    CHECK(unlink(alias) == 0 && symlink("reads.gz", alias) == 0);
    CHECK(gzip_index_build(fd, alias, 4096, &error) == -1);
    CHECK(unlink(alias) == 0);
    /* A same-size edit is stale even after restoring the original timestamps. */
    struct stat before;
    CHECK(fstat(fd, &before) == 0);
    unsigned char old, changed;
    CHECK(pread(fd, &old, 1, 80) == 1);
    changed = old ^ 1;
    CHECK(pwrite(fd, &changed, 1, 80) == 1);
    struct timespec times[2];
#ifdef __APPLE__
    times[0] = before.st_atimespec;
    times[1] = before.st_mtimespec;
#else
    times[0] = before.st_atim;
    times[1] = before.st_mtim;
#endif
    CHECK(futimens(fd, times) == 0);
    CHECK(gzip_index_load(fd, sidecar, &error) == NULL);
    CHECK(pwrite(fd, &old, 1, 80) == 1);
    sidecar_errors(fd, sidecar, bad);
    build_failures(source, second, bad_gzip, fd);
    gzip_index_free(index);
    CHECK(close(fd) == 0);
    /* Exercise stored and differently encoded blocks as well as the default
     * dictionary-heavy corpus; none of these cases depends on a block codec. */
    static const int levels[] = {0, 1, 9};
    for (size_t level = 0; level < sizeof(levels) / sizeof(levels[0]); ++level) {
        fd = open(source, O_RDWR | O_TRUNC);
        CHECK(fd >= 0);
        write_member(fd, payload, 70001, (int)(level & 1), levels[level]);
        gzt_ordinary_oracle(source, payload, 70001);
        CHECK(gzip_index_build(fd, sidecar, 2048, &error) == 0);
        index = gzip_index_load(fd, sidecar, &error);
        CHECK(index != NULL);
        check_range(fd, index, payload, 0, 70001);
        for (int n = 0; n < 40; ++n) {
            uint64_t start = random32() % 70002;
            uint64_t count = 70001 - start;
            if (count > 3001) count = 3001;
            check_range(fd, index, payload, start, count);
        }
        gzip_index_free(index);
        CHECK(close(fd) == 0);
    }
    /* An all-empty concatenation still has usable EOF lookup and no loop. */
    fd = open(source, O_RDWR | O_TRUNC);
    CHECK(fd >= 0);
    write_member(fd, payload, 0, 1, 0);
    write_member(fd, payload, 0, 0, 0);
    CHECK(gzip_index_build(fd, sidecar, 1, &error) == 0);
    index = gzip_index_load(fd, sidecar, &error);
    CHECK(index != NULL && gzip_index_uncompressed_size(index) == 0);
    check_range(fd, index, payload, 0, 0);
    gzip_index_free(index);
    CHECK(close(fd) == 0);
    free(payload);
    CHECK(bwa_test_remove_flat_dir(dir) == 0);
    fprintf(stderr, "PASS: gzip checkpoints, random ranges, concatenated/optional members, sidecar bounds and source identity\n");
    return 0;
}
