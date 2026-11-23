/* Test-only LD_PRELOAD library for test/regression/bam_writer_fault_injection.sh.
 * Never linked into bwa-mem3; Linux only (it finds the output through /proc).
 *
 * It wraps fdatasync() and fsync(). Calls on any descriptor other than the
 * output under test pass straight through. On the output (an open file whose
 * name is BWA_FI_TARGET) each call is logged and can be made to fail:
 *
 *   BWA_FI_TARGET    basename of the output file to act on (required to act)
 *   BWA_FI_LOG       file each call on the output is appended to, one line
 *                    each: "sync <rc> <errno>"
 *   BWA_FI_SYNC_FAIL "<ERRNO>" fails every fdatasync()/fsync() on the output
 *
 * <ERRNO> is EIO or ENOSPC. A failed call does nothing else; a passed-through
 * call runs the real function.
 *
 * It also logs setvbuf() on a stream whose descriptor is the output, as
 * "setvbuf <mode> <size> <rc>", and never fails it: the SAM output buffer
 * (BWA_MEM3_OUT_BUFFER) is checked by the size given, since stdio's own writes
 * go through libc-internal calls that LD_PRELOAD cannot see. */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <dlfcn.h>
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static int errno_named(const char *name)
{
    static const struct {
        const char *name;
        int value;
    } table[] = {{"EIO", EIO}, {"ENOSPC", ENOSPC}};
    for (size_t i = 0; i < sizeof table / sizeof table[0]; ++i)
        if (strcmp(name, table[i].name) == 0) return table[i].value;
    fprintf(stderr, "bam_writer_fault_shim: unknown errno name '%s'\n", name);
    abort();
}

/* Is `fd` the output under test? */
static int is_target(int fd)
{
    const char *target = getenv("BWA_FI_TARGET");
    char link[64], path[PATH_MAX];
    if (target == NULL || *target == '\0') return 0;
    snprintf(link, sizeof link, "/proc/self/fd/%d", fd);
    const ssize_t n = readlink(link, path, sizeof path - 1);
    if (n <= 0) return 0;
    path[n] = '\0';
    const char *base = strrchr(path, '/');
    return strcmp(base ? base + 1 : path, target) == 0;
}

static void log_call(const char *what, int rc, int err)
{
    const char *log = getenv("BWA_FI_LOG");
    if (log == NULL || *log == '\0') return;
    FILE *f = fopen(log, "a");
    if (f == NULL) return;
    fprintf(f, "%s %d %d\n", what, rc, err);
    fclose(f);
}

static int sync_common(int fd, const char *name)
{
    int (*real)(int) = (int (*)(int))dlsym(RTLD_NEXT, name);
    if (!is_target(fd)) return real(fd);
    const char *spec = getenv("BWA_FI_SYNC_FAIL");
    int rc;
    if (spec != NULL && *spec != '\0') {
        errno = errno_named(spec);
        rc = -1;
    } else {
        rc = real(fd);
    }
    const int err = rc < 0 ? errno : 0;
    log_call("sync", rc, err);
    errno = err;
    return rc;
}

int fdatasync(int fd) { return sync_common(fd, "fdatasync"); }
int fsync(int fd) { return sync_common(fd, "fsync"); }

int setvbuf(FILE *stream, char *buf, int mode, size_t size)
{
    static int (*real)(FILE *, char *, int, size_t);
    if (real == NULL) real = (int (*)(FILE *, char *, int, size_t))dlsym(RTLD_NEXT, "setvbuf");
    const int rc = real(stream, buf, mode, size);
    const int err = errno;
    if (is_target(fileno(stream))) {
        const char *log = getenv("BWA_FI_LOG");
        FILE *f = (log != NULL && *log != '\0') ? fopen(log, "a") : NULL;
        if (f != NULL) {
            fprintf(f, "setvbuf %d %zu %d\n", mode, size, rc);
            fclose(f);
        }
    }
    errno = err;
    return rc;
}
