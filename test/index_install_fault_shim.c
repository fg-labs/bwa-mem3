/* Test-only LD_PRELOAD library for test/regression/index_overwrite.sh.
 * Never linked into bwa-mem3; Linux only.
 *
 * It wraps unlink() and rename() so the index install's two failure paths
 * (bwa_idx_build removing the old FM index, and moving a staged file into
 * place) can be reached without a real filesystem fault. Calls on any other
 * path pass straight through:
 *
 *   BWA_IF_UNLINK  fail unlink() of a path ending in this string
 *   BWA_IF_RENAME  fail rename() whose destination ends in this string
 *   BWA_IF_LOG     file each failed call is appended to, one line each:
 *                  "unlink <path>" or "rename <destination>"
 *
 * A failed call sets errno to EIO and does nothing else. */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <dlfcn.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int ends_with(const char *path, const char *env)
{
    const char *suffix = getenv(env);
    if (path == NULL || suffix == NULL || *suffix == '\0') return 0;
    const size_t n = strlen(path), m = strlen(suffix);
    return n >= m && strcmp(path + n - m, suffix) == 0;
}

static int inject(const char *what, const char *path)
{
    const char *log = getenv("BWA_IF_LOG");
    if (log != NULL && *log != '\0') {
        FILE *fp = fopen(log, "a");
        if (fp != NULL) {
            fprintf(fp, "%s %s\n", what, path);
            fclose(fp);
        }
    }
    errno = EIO;
    return -1;
}

int unlink(const char *path)
{
    static int (*real)(const char *);
    if (ends_with(path, "BWA_IF_UNLINK")) return inject("unlink", path);
    if (real == NULL) real = (int (*)(const char *))dlsym(RTLD_NEXT, "unlink");
    return real(path);
}

int rename(const char *from, const char *to)
{
    static int (*real)(const char *, const char *);
    if (ends_with(to, "BWA_IF_RENAME")) return inject("rename", to);
    if (real == NULL) real = (int (*)(const char *, const char *))dlsym(RTLD_NEXT, "rename");
    return real(from, to);
}
