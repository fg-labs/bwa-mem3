#ifdef __APPLE__
#define _DARWIN_C_SOURCE
#endif
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include "gzip_index_cli.h"
#include "gzip_index.h"

#include <errno.h>
#include <fcntl.h>
#include <getopt.h>
#include <inttypes.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

static void gzip_index_usage(void)
{
    fprintf(stderr,
            "Usage: bwa-mem3 gzip-index [-s BYTES] [-o PATH] INPUT\n\n"
            "Build a reusable checkpoint index for a named regular gzip file.\n"
            "  -s BYTES      positive decimal target checkpoint spacing [%" PRIu64 "]\n"
            "  -o PATH       sidecar destination, not INPUT itself [INPUT" GZIP_INDEX_SUFFIX "]\n"
            "  -h, --help    print this help and exit\n\n"
            "Input must be a local regular file, not stdin, a command, FIFO or URL.\n"
            "Building validates and inflates the complete input. Existing sidecars\n"
            "are replaced atomically only after validation succeeds. Deflate blocks\n"
            "may exceed the target spacing. Alignment never builds this index implicitly.\n",
            GZIP_INDEX_DEFAULT_SPACING);
}

/* strtoull accepts signs and leading whitespace; spacing accepts digits only. */
static int gzip_index_spacing(const char *text, uint64_t *out)
{
    uint64_t value = 0;
    if (text == NULL || *text == '\0') return -1;
    for (const unsigned char *p = (const unsigned char *)text; *p != '\0'; ++p) {
        if (*p < '0' || *p > '9') return -1;
        const unsigned digit = *p - '0';
        if (value > (UINT64_MAX - digit) / 10) return -1;
        value = value * 10 + digit;
    }
    if (value == 0) return -1;
    *out = value;
    return 0;
}

static int gzip_index_named_path(const char *path)
{
    return path != NULL && *path != '\0' && strcmp(path, "-") != 0 && path[0] != '<' &&
           strstr(path, "://") == NULL && strcmp(path, "/dev/stdin") != 0 &&
           strcmp(path, "/dev/stdout") != 0 && strcmp(path, "/dev/stderr") != 0 &&
           strncmp(path, "/dev/fd/", 8) != 0 && strncmp(path, "/proc/self/fd/", 14) != 0;
}

int main_gzip_index(int argc, char *argv[])
{
    if (argc < 1 || argv == NULL) {
        gzip_index_usage();
        return 1;
    }
    uint64_t spacing = GZIP_INDEX_DEFAULT_SPACING;
    const char *output = NULL;
    optind = 1;
    opterr = 0;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    extern int optreset;
    optreset = 1;
#endif
    static const struct option options[] = {{"help", no_argument, NULL, 'h'}, {NULL, 0, NULL, 0}};
    int option;
    while ((option = getopt_long(argc, argv, ":s:o:h", options, NULL)) != -1) {
        if (option == 'h') {
            gzip_index_usage();
            return 0;
        }
        if (option == 's') {
            if (gzip_index_spacing(optarg, &spacing) != 0) {
                fprintf(stderr, "[E::gzip-index] -s expects a positive decimal byte count in [1,%" PRIu64 "]; got '%s'\n",
                        UINT64_MAX, optarg);
                return 1;
            }
        } else if (option == 'o') {
            output = optarg;
        } else {
            if (option == ':') fprintf(stderr, "[E::gzip-index] option -%c requires a value\n", optopt);
            else if (optopt != 0) fprintf(stderr, "[E::gzip-index] unknown option '-%c'\n", optopt);
            else fprintf(stderr, "[E::gzip-index] unknown option '%s'\n", optind > 0 ? argv[optind - 1] : "");
            gzip_index_usage();
            return 1;
        }
    }
    if (optind != argc - 1) {
        fprintf(stderr, "[E::gzip-index] exactly one INPUT is required\n");
        gzip_index_usage();
        return 1;
    }
    const char *input = argv[optind];
    if (!gzip_index_named_path(input)) {
        fprintf(stderr, "[E::gzip-index] input must be a named local regular file, not stdin, a command or URL: '%s'\n", input);
        return 1;
    }
    if (output != NULL && !gzip_index_named_path(output)) {
        fprintf(stderr, "[E::gzip-index] output must be a named local sidecar file: '%s'\n", output);
        return 1;
    }
    char *owned_output = NULL;
    if (output == NULL) {
        static const char suffix[] = GZIP_INDEX_SUFFIX;
        const size_t length = strlen(input);
        if (length > SIZE_MAX - sizeof(suffix) || (owned_output = (char *)malloc(length + sizeof(suffix))) == NULL) {
            fprintf(stderr, "[E::gzip-index] cannot allocate the sidecar path for input '%s'\n", input);
            return 1;
        }
        memcpy(owned_output, input, length);
        memcpy(owned_output + length, suffix, sizeof(suffix));
        output = owned_output;
    }
    /* Nonblocking open lets the regular-file check refuse a FIFO immediately. */
    int fd = open(input, O_RDONLY | O_NONBLOCK | O_CLOEXEC);
    if (fd < 0) {
        fprintf(stderr, "[E::gzip-index] cannot open input '%s': %s\n", input, strerror(errno));
        free(owned_output);
        return 1;
    }
    struct stat st;
    if (fstat(fd, &st) != 0) {
        fprintf(stderr, "[E::gzip-index] cannot stat input '%s': %s\n", input, strerror(errno));
        close(fd);
        free(owned_output);
        return 1;
    }
    if (!S_ISREG(st.st_mode)) {
        fprintf(stderr, "[E::gzip-index] input '%s' is not a regular file\n", input);
        close(fd);
        free(owned_output);
        return 1;
    }
    gzip_index_error_t error;
    /* A write past RLIMIT_FSIZE fails with EFBIG instead of killing the
     * command (SIGXFSZ), so the build removes its temporary file and reports
     * the error; the existing sidecar is left as it was. */
    struct sigaction ignore_fsize, saved_fsize;
    memset(&ignore_fsize, 0, sizeof(ignore_fsize));
    ignore_fsize.sa_handler = SIG_IGN;
    sigemptyset(&ignore_fsize.sa_mask);
    const int fsize_ignored = sigaction(SIGXFSZ, &ignore_fsize, &saved_fsize) == 0;
    const int built = gzip_index_build(fd, output, spacing, &error);
    if (fsize_ignored) sigaction(SIGXFSZ, &saved_fsize, NULL);
    if (built != 0) {
        fprintf(stderr, "[E::gzip-index] cannot build index '%s' from input '%s': %s", output, input, error.message);
        if (error.offset != 0) fprintf(stderr, " (at compressed byte %" PRIu64 ")", error.offset);
        if (strstr(error.message, "aliases its input") != NULL) fputs("; INPUT and -o must name different files", stderr);
        fputc('\n', stderr);
        close(fd);
        free(owned_output);
        return 1;
    }
    /* The sidecar is already published: a failed close of the read-only
     * input changes nothing it holds, so it is a warning, not a failed build. */
    if (close(fd) != 0)
        fprintf(stderr, "[W::gzip-index] wrote '%s'; closing input '%s' failed: %s\n", output, input, strerror(errno));
    fprintf(stderr, "[M::gzip-index] wrote '%s' (target spacing %" PRIu64 " bytes)\n", output, spacing);
    free(owned_output);
    return 0;
}
