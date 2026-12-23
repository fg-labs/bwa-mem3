/* Exercise the actual MPI-free command entrypoint with generated gzip data.
 * Production main.cpp dispatch and full-build registration are separate gates. */
#include "gzip_index_cli.h"
#include "gzip_index.h"
#include "fast_reader.h"
#include "framework/temp_path.h"
#include "gzip_test_util.h"

#include <zlib-ng.h>

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL: %s:%d: %s\n", __FILE__, __LINE__, #c); exit(1); } } while (0)

static void assert_file(const char *path, const void *expected, size_t length)
{
    size_t got;
    unsigned char *data = gzt_read_file(path, &got);
    CHECK(got == length && memcmp(data, expected, length) == 0);
    free(data);
}

/* Same-process calls intentionally expose getopt-state leaks between commands.
 * Both streams are captured; the utility must leave stdout empty. */
static int invoke(int argc, const char *const args[], char *message, size_t capacity)
{
    char **argv = (char **)calloc((size_t)argc + 1, sizeof(*argv));
    CHECK(argv != NULL);
    for (int i = 0; i < argc; ++i) argv[i] = (char *)args[i];
    char err_path[BWA_TEST_PATH_MAX], out_path[BWA_TEST_PATH_MAX];
    int err = bwa_test_mkstemp(err_path, sizeof(err_path), "gzip-index-cli-stderr");
    int out = bwa_test_mkstemp(out_path, sizeof(out_path), "gzip-index-cli-stdout");
    CHECK(err >= 0 && out >= 0);
    CHECK(unlink(err_path) == 0 && unlink(out_path) == 0);
    CHECK(fflush(NULL) == 0);
    int save_err = dup(STDERR_FILENO), save_out = dup(STDOUT_FILENO);
    CHECK(save_err >= 0 && save_out >= 0);
    CHECK(dup2(err, STDERR_FILENO) >= 0 && dup2(out, STDOUT_FILENO) >= 0);
    int result = main_gzip_index(argc, argv);
    CHECK(fflush(NULL) == 0);
    CHECK(dup2(save_err, STDERR_FILENO) >= 0 && dup2(save_out, STDOUT_FILENO) >= 0);
    CHECK(close(save_err) == 0 && close(save_out) == 0);
    CHECK(lseek(out, 0, SEEK_END) == 0);
    CHECK(lseek(err, 0, SEEK_SET) == 0);
    ssize_t got = read(err, message, capacity - 1);
    CHECK(got >= 0 && (size_t)got < capacity - 1);
    message[got] = 0;
    CHECK(close(err) == 0 && close(out) == 0);
    free(argv);
    return result;
}

static void validate_index(const char *source, const char *sidecar, const unsigned char *expected,
                            size_t length, uint64_t spacing, int many)
{
    int fd = open(source, O_RDONLY);
    CHECK(fd >= 0);
    gzip_index_error_t error;
    gzip_index_t *index = gzip_index_load(fd, sidecar, &error);
    if (index == NULL) fprintf(stderr, "index load failed: %s\n", error.message);
    CHECK(index != NULL && gzip_index_uncompressed_size(index) == length);
    CHECK(many ? gzip_index_checkpoint_count(index) > 1 : gzip_index_checkpoint_count(index) == 1);
    /* The portable header records the actual requested target spacing. */
    int table = open(sidecar, O_RDONLY);
    unsigned char recorded[8];
    CHECK(table >= 0 && pread(table, recorded, sizeof(recorded), 48) == (ssize_t)sizeof(recorded));
    uint64_t value = 0;
    for (unsigned i = 0; i < 8; ++i) value |= (uint64_t)recorded[i] << (i * 8);
    CHECK(value == spacing && close(table) == 0);
    for (size_t n = 0; n < 5; ++n) {
        uint64_t start = n == 0 ? 0 : n == 1 ? length : (length * n) / 5;
        uint64_t take = length - start;
        if (n > 1 && take > 1523) take = 1523;
        gzip_checkpoint_t point;
        CHECK(gzip_index_find(index, start, &point) == 0);
        gzip_range_reader_t *reader = gzip_range_open(fd, gzip_index_compressed_size(index), length,
                                                     &point, start, take, &error);
        CHECK(reader != NULL);
        unsigned char bytes[211];
        uint64_t total = 0;
        while (total < take) {
            int got = gzip_range_read(reader, bytes, (int)sizeof(bytes));
            CHECK(got > 0 && (uint64_t)got <= take - total);
            CHECK(memcmp(bytes, expected + start + total, (size_t)got) == 0);
            total += (uint64_t)got;
        }
        CHECK(gzip_range_read(reader, bytes, (int)sizeof(bytes)) == 0);
        gzip_range_free(reader);
    }
    gzip_index_free(index);
    CHECK(close(fd) == 0);
}

int main(void)
{
    char dir[BWA_TEST_PATH_MAX], source[BWA_TEST_PATH_MAX], sidecar[BWA_TEST_PATH_MAX];
    char custom[BWA_TEST_PATH_MAX], large[BWA_TEST_PATH_MAX], bad[BWA_TEST_PATH_MAX];
    char missing[BWA_TEST_PATH_MAX], fifo[BWA_TEST_PATH_MAX], hard[BWA_TEST_PATH_MAX], sym[BWA_TEST_PATH_MAX];
    char attached[BWA_TEST_PATH_MAX + 2];
    CHECK(bwa_test_mkdtemp(dir, sizeof(dir), "gzip-index-cli-test") == 0);
    CHECK(snprintf(source, sizeof(source), "%s/reads.gz", dir) < (int)sizeof(source));
    CHECK(snprintf(sidecar, sizeof(sidecar), "%s.bwa-mem3.gzi", source) < (int)sizeof(sidecar));
    CHECK(snprintf(custom, sizeof(custom), "%s/custom sidecar.gzi", dir) < (int)sizeof(custom));
    CHECK(snprintf(large, sizeof(large), "%s/max-spacing.gzi", dir) < (int)sizeof(large));
    CHECK(snprintf(bad, sizeof(bad), "%s/bad.gz", dir) < (int)sizeof(bad));
    CHECK(snprintf(missing, sizeof(missing), "%s/no-such-file.gz", dir) < (int)sizeof(missing));
    CHECK(snprintf(fifo, sizeof(fifo), "%s/input.pipe", dir) < (int)sizeof(fifo));
    CHECK(snprintf(hard, sizeof(hard), "%s/hard.gz", dir) < (int)sizeof(hard));
    CHECK(snprintf(sym, sizeof(sym), "%s/symlink.gz", dir) < (int)sizeof(sym));
    unsigned char payload[40003];
    for (size_t i = 0; i < sizeof(payload); ++i) payload[i] = (unsigned char)(i ^ (i >> 8));
    gzt_write_gzip_file(source, payload, sizeof(payload), 1024);
    gzt_ordinary_oracle(source, payload, sizeof(payload));
    char message[8192];
    const char *defaults[] = {"gzip-index", source};
    int result = invoke(2, defaults, message, sizeof(message));
    if (result != 0) fprintf(stderr, "%s", message);
    CHECK(result == 0);
    CHECK(strstr(message, sidecar) != NULL);
    validate_index(source, sidecar, payload, sizeof(payload), GZIP_INDEX_DEFAULT_SPACING, 0);
    const char *explicit_args[] = {"gzip-index", "-s", "1024", "-o", custom, source};
    CHECK(invoke(6, explicit_args, message, sizeof(message)) == 0);
    validate_index(source, custom, payload, sizeof(payload), 1024, 1);
    CHECK(snprintf(attached, sizeof(attached), "-o%s", custom) < (int)sizeof(attached));
    const char *attached_args[] = {"gzip-index", "-s2048", attached, source};
    CHECK(invoke(4, attached_args, message, sizeof(message)) == 0);
    validate_index(source, custom, payload, sizeof(payload), 2048, 1);
    const char *max_args[] = {"gzip-index", "-s", "18446744073709551615", "-o", large, source};
    CHECK(invoke(6, max_args, message, sizeof(message)) == 0);
    validate_index(source, large, payload, sizeof(payload), UINT64_MAX, 0);
    const char *separator[] = {"gzip-index", "-o", custom, "--", source};
    CHECK(invoke(5, separator, message, sizeof(message)) == 0);
    validate_index(source, custom, payload, sizeof(payload), GZIP_INDEX_DEFAULT_SPACING, 0);

    struct stat before, after;
    CHECK(stat(custom, &before) == 0);
    const char *help[] = {"gzip-index", "-o", custom, "--help", missing};
    CHECK(invoke(5, help, message, sizeof(message)) == 0);
    CHECK(strstr(message, "Usage:") != NULL && strstr(message, ".bwa-mem3.gzi") != NULL);
    CHECK(strstr(message, "16777216") != NULL && strstr(message, "cannot open") == NULL);
    CHECK(stat(custom, &after) == 0 && before.st_ino == after.st_ino);
    const char *short_help[] = {"gzip-index", "-h"};
    CHECK(invoke(2, short_help, message, sizeof(message)) == 0);
    const char *empty[] = {"gzip-index"};
    CHECK(invoke(1, empty, message, sizeof(message)) == 1 && strstr(message, "Usage:") != NULL);
    const char *unknown[] = {"gzip-index", "--nonsense", source};
    CHECK(invoke(3, unknown, message, sizeof(message)) == 1 && strstr(message, "--nonsense") != NULL);
    const char *extra[] = {"gzip-index", source, source};
    CHECK(invoke(3, extra, message, sizeof(message)) == 1);
    const char *no_spacing[] = {"gzip-index", "-s"};
    CHECK(invoke(2, no_spacing, message, sizeof(message)) == 1 && strstr(message, "option -s requires a value") != NULL);
    const char *no_output[] = {"gzip-index", "-o"};
    CHECK(invoke(2, no_output, message, sizeof(message)) == 1 && strstr(message, "option -o requires a value") != NULL);
    const char *empty_output[] = {"gzip-index", "-o", "", source};
    CHECK(invoke(4, empty_output, message, sizeof(message)) == 1);
    static const char *const bad_outputs[] = {"-", "/dev/stdout", "/dev/stderr", "/dev/fd/1", "https://invalid.example/index.gzi"};
    for (size_t n = 0; n < sizeof(bad_outputs) / sizeof(bad_outputs[0]); ++n) {
        const char *args[] = {"gzip-index", "-o", bad_outputs[n], source};
        CHECK(invoke(4, args, message, sizeof(message)) == 1);
        CHECK(strstr(message, "output must be a named local sidecar file") != NULL && strstr(message, bad_outputs[n]) != NULL);
    }
    static const char *const invalid[] = {"", "0", "000", "+1", "-1", " 1", "1 ", "1x", "0x10", "1e3",
                                        "4K", "18446744073709551616", "99999999999999999999999999999999999999", "--help"};
    CHECK(stat(sidecar, &before) == 0);
    for (size_t n = 0; n < sizeof(invalid) / sizeof(invalid[0]); ++n) {
        const char *args[] = {"gzip-index", "-s", invalid[n], source};
        CHECK(invoke(4, args, message, sizeof(message)) == 1);
        char needle[160];
        CHECK(snprintf(needle, sizeof(needle), "-s expects a positive decimal byte count in [1,18446744073709551615]; got '%s'",
                       invalid[n]) < (int)sizeof(needle));
        CHECK(strstr(message, needle) != NULL && strstr(message, "Usage:") == NULL);
        CHECK(stat(sidecar, &after) == 0 && before.st_ino == after.st_ino);
    }
    const char *output_help_value[] = {"gzip-index", "-o", "--help", missing};
    CHECK(invoke(4, output_help_value, message, sizeof(message)) == 1);
    CHECK(strstr(message, missing) != NULL && strstr(message, "Usage:") == NULL);
    static const char *const forbidden[] = {"-", "/dev/stdin", "/dev/fd/0", "/proc/self/fd/0",
                                          "https://invalid.example/reads.gz", "file:///reads.gz", "<cat reads.gz"};
    for (size_t n = 0; n < sizeof(forbidden) / sizeof(forbidden[0]); ++n) {
        const char *args[] = {"gzip-index", "-o", custom, "--", forbidden[n]};
        CHECK(invoke(5, args, message, sizeof(message)) == 1 && strstr(message, forbidden[n]) != NULL);
    }
    CHECK(mkfifo(fifo, 0600) == 0);
    const char *fifo_args[] = {"gzip-index", fifo};
    CHECK(invoke(2, fifo_args, message, sizeof(message)) == 1 && strstr(message, "regular") != NULL);
    const char *directory[] = {"gzip-index", dir};
    CHECK(invoke(2, directory, message, sizeof(message)) == 1 && strstr(message, "regular") != NULL);
    const char *missing_args[] = {"gzip-index", missing};
    CHECK(invoke(2, missing_args, message, sizeof(message)) == 1 && strstr(message, missing) != NULL);

    size_t compressed_length;
    unsigned char *compressed = gzt_read_file(source, &compressed_length);
    /* Relative to the link's directory, which holds both (see gzip_index_test). */
    CHECK(link(source, hard) == 0 && symlink("reads.gz", sym) == 0);
    const char *aliases[] = {source, hard, sym};
    for (size_t n = 0; n < sizeof(aliases) / sizeof(aliases[0]); ++n) {
        const char *args[] = {"gzip-index", "-o", aliases[n], source};
        CHECK(invoke(4, args, message, sizeof(message)) == 1);
        CHECK(strstr(message, "alias") != NULL && strstr(message, source) != NULL && strstr(message, aliases[n]) != NULL);
        CHECK(strstr(message, "INPUT and -o must name different files") != NULL);
        assert_file(source, compressed, compressed_length);
    }
    static const unsigned char sentinel[] = "previous sidecar must survive decode failure";
    gzt_write_file(custom, sentinel, sizeof(sentinel));
    CHECK(compressed_length > 8);
    gzt_write_file(bad, compressed, compressed_length - 1);
    const char *decode_failure[] = {"gzip-index", "-o", custom, bad};
    CHECK(invoke(4, decode_failure, message, sizeof(message)) == 1);
    CHECK(strstr(message, custom) != NULL && strstr(message, bad) != NULL && strstr(message, "truncated") != NULL);
    assert_file(custom, sentinel, sizeof(sentinel));
    gzt_write_file(bad, "not gzip", 8);
    CHECK(invoke(4, decode_failure, message, sizeof(message)) == 1);
    assert_file(custom, sentinel, sizeof(sentinel));
    free(compressed);
    gzt_write_gzip_file(bad, payload, 0, 1024);
    const char *empty_gzip[] = {"gzip-index", "-o", custom, bad};
    CHECK(invoke(4, empty_gzip, message, sizeof(message)) == 0);
    validate_index(bad, custom, payload, 0, GZIP_INDEX_DEFAULT_SPACING, 0);
    /* Published sidecars take the mode a plain create would (0666 & ~umask), and a
     * rebuild keeps the mode of the sidecar it replaces. */
    const mode_t saved_mask = umask(022);
    CHECK(unlink(sidecar) == 0);
    CHECK(invoke(2, defaults, message, sizeof(message)) == 0);
    CHECK(stat(sidecar, &after) == 0 && (after.st_mode & 07777) == 0644);
    CHECK(chmod(sidecar, 0640) == 0);
    CHECK(invoke(2, defaults, message, sizeof(message)) == 0);
    CHECK(stat(sidecar, &after) == 0 && (after.st_mode & 07777) == 0640);
    umask(077);
    CHECK(unlink(sidecar) == 0);
    CHECK(invoke(2, defaults, message, sizeof(message)) == 0);
    CHECK(stat(sidecar, &after) == 0 && (after.st_mode & 07777) == 0600);
    umask(saved_mask);
    /* All four mode digits of a replaced sidecar are kept: a write by an
     * unprivileged process clears set-user-ID, so the mode is applied after
     * the last write. */
    CHECK(chmod(sidecar, 04750) == 0);
    CHECK(stat(sidecar, &after) == 0 && (after.st_mode & 07777) == 04750);
    result = invoke(2, defaults, message, sizeof(message));
    if (result != 0) fprintf(stderr, "%s", message);
    CHECK(result == 0);
    CHECK(stat(sidecar, &after) == 0);
    if ((after.st_mode & 07777) != 04750) fprintf(stderr, "rebuilt sidecar mode %04o, not 04750\n", (unsigned)(after.st_mode & 07777));
    CHECK((after.st_mode & 07777) == 04750);
    CHECK(chmod(sidecar, 0644) == 0);
    /* A write past RLIMIT_FSIZE fails the build (exit 1) instead of killing
     * it with SIGXFSZ, removes the temporary file, and leaves the existing
     * sidecar as it was. A child process holds the limit; its stderr goes to
     * /dev/null, which the limit does not apply to. */
    static const unsigned char fsize_sentinel[] = "previous sidecar must survive a file-size limit";
    gzt_write_file(custom, fsize_sentinel, sizeof(fsize_sentinel));
    CHECK(fflush(NULL) == 0);
    const pid_t child = fork();
    CHECK(child >= 0);
    if (child == 0) {
        const int null_fd = open("/dev/null", O_WRONLY);
        if (null_fd < 0 || dup2(null_fd, STDERR_FILENO) < 0) _exit(90);
        const struct rlimit limit = {64, 64};
        if (setrlimit(RLIMIT_FSIZE, &limit) != 0) _exit(91);
        char *fsize_args[] = {(char *)"gzip-index", (char *)"-o", custom, source, NULL};
        _exit(main_gzip_index(4, fsize_args));
    }
    int status = 0;
    while (waitpid(child, &status, 0) < 0) CHECK(errno == EINTR);
    if (!WIFEXITED(status))
        fprintf(stderr, "file-size limit: the build ended by signal %d\n", WIFSIGNALED(status) ? WTERMSIG(status) : -1);
    CHECK(WIFEXITED(status) && WEXITSTATUS(status) == 1);
    assert_file(custom, fsize_sentinel, sizeof(fsize_sentinel));
    /* A sidecar path whose length is just under PATH_MAX, with a short name:
     * "<path>.tmp.XXXXXX" would pass the limit, so the temporary file is made
     * and renamed relative to the sidecar's directory. */
    {
        char deep[PATH_MAX + 1], deep_side[PATH_MAX + 1];
        const long deep_name_max = pathconf(dir, _PC_NAME_MAX);
        CHECK(deep_name_max >= 64);
        const size_t segment = deep_name_max > 200 ? 200 : (size_t)deep_name_max - 1;
        /* From the resolved directory: a symbolic link in it (macOS's /var)
         * would lengthen the path the kernel walks past the one built here. */
        CHECK(realpath(dir, deep) != NULL);
        size_t used = strlen(deep);
        int depth = 0;
        /* The directory ends at `target`, so "<dir>/s" is PATH_MAX - 5 bytes
         * long: it fits, and with ".tmp.XXXXXX" it would not. */
        const size_t target = (size_t)PATH_MAX - 7;
        while (used + 1 + segment <= target) {
            deep[used++] = '/';
            memset(deep + used, 'd', segment);
            used += segment;
            deep[used] = '\0';
            CHECK(mkdir(deep, 0700) == 0);
            ++depth;
        }
        if (target - used >= 2) {
            const size_t pad = target - used - 1;
            deep[used++] = '/';
            memset(deep + used, 'e', pad);
            used += pad;
            deep[used] = '\0';
            CHECK(mkdir(deep, 0700) == 0);
            ++depth;
        }
        CHECK(snprintf(deep_side, sizeof(deep_side), "%s/s", deep) < (int)sizeof(deep_side));
        CHECK(strlen(deep_side) + strlen(".tmp.XXXXXX") > (size_t)PATH_MAX - 1 && strlen(deep_side) < (size_t)PATH_MAX);
        const char *deep_args[] = {"gzip-index", "-o", deep_side, source};
        result = invoke(4, deep_args, message, sizeof(message));
        if (result != 0) fprintf(stderr, "%s", message);
        CHECK(result == 0);
        validate_index(source, deep_side, payload, sizeof(payload), GZIP_INDEX_DEFAULT_SPACING, 0);
        CHECK(unlink(deep_side) == 0);
        for (; depth > 0; --depth) {
            CHECK(rmdir(deep) == 0);
            *strrchr(deep, '/') = '\0';
        }
    }
    /* A basename whose sidecar name fits but whose "<name>.tmp.XXXXXX" would
     * not: the publisher falls back to a short temporary name. */
    const long name_max = pathconf(dir, _PC_NAME_MAX);
    CHECK(name_max >= 64 && name_max < 4096);
    const size_t suffix = strlen(".gz" GZIP_INDEX_SUFFIX);
    char base[4096], longsrc[BWA_TEST_PATH_MAX + 4096], longside[BWA_TEST_PATH_MAX + 4096];
    size_t stem = (size_t)name_max - suffix - 2;  /* sidecar fits; + ".tmp.XXXXXX" does not */
    memset(base, 'b', stem);
    base[stem] = '\0';
    CHECK(snprintf(longsrc, sizeof(longsrc), "%s/%s.gz", dir, base) < (int)sizeof(longsrc));
    CHECK(snprintf(longside, sizeof(longside), "%s%s", longsrc, GZIP_INDEX_SUFFIX) < (int)sizeof(longside));
    gzt_write_gzip_file(longsrc, payload, sizeof(payload), 1024);
    const char *long_args[] = {"gzip-index", longsrc};
    result = invoke(2, long_args, message, sizeof(message));
    if (result != 0) fprintf(stderr, "%s", message);
    CHECK(result == 0);
    validate_index(longsrc, longside, payload, sizeof(payload), GZIP_INDEX_DEFAULT_SPACING, 0);
    CHECK(unlink(longside) == 0 && unlink(longsrc) == 0);
    /* A sidecar name the file system cannot hold fails before the input is
     * decoded: a corrupt input still reports the name, not a decode error. */
    stem = (size_t)name_max - suffix + 1;
    memset(base, 'c', stem);
    base[stem] = '\0';
    CHECK(snprintf(longsrc, sizeof(longsrc), "%s/%s.gz", dir, base) < (int)sizeof(longsrc));
    gzt_write_file(longsrc, "not gzip", 8);
    const char *toolong_args[] = {"gzip-index", longsrc};
    CHECK(invoke(2, toolong_args, message, sizeof(message)) == 1);
    CHECK(strstr(message, "longer than the file system allows") != NULL && strstr(message, "invalid gzip") == NULL);
    /* A missing destination directory also fails before decoding. */
    char nodir[BWA_TEST_PATH_MAX + 32];
    CHECK(snprintf(nodir, sizeof(nodir), "%s/no-such-dir/x.gzi", dir) < (int)sizeof(nodir));
    const char *nodir_args[] = {"gzip-index", "-o", nodir, longsrc};
    CHECK(invoke(4, nodir_args, message, sizeof(message)) == 1);
    CHECK(strstr(message, "cannot use the gzip index directory") != NULL && strstr(message, "invalid gzip") == NULL);
    CHECK(unlink(longsrc) == 0);
    DIR *listing = opendir(dir);
    CHECK(listing != NULL);
    for (struct dirent *e; (e = readdir(listing)) != NULL;) CHECK(strstr(e->d_name, ".tmp.") == NULL);
    CHECK(closedir(listing) == 0);
    CHECK(unlink(fifo) == 0 && unlink(sym) == 0); /* Leave only regular files for the flat helper. */
    CHECK(bwa_test_remove_flat_dir(dir) == 0);
    fprintf(stderr, "PASS: gzip-index entrypoint, validated extraction, options, help, path refusals and atomic failure\n");
    return 0;
}
