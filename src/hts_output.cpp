/* SPDX-License-Identifier: MIT */

/* htslib headers before any bwa-mem3 header that pulls in kstring.h
 * (they share the KSTRING_H include guard). */
#include "htslib/hts.h"
#include "htslib/bgzf.h"
#include "htslib/hfile.h"

#include "hts_output.h"
#include "hts_output_errno.h"
#include "hfile_internal.h" /* struct hFILE_backend */

#include <atomic>
#include <cerrno>
#include <cstring>
#include <unistd.h>

/* htslib's descriptor backend, as hdopen() gives it: a throwaway hFILE on
 * stderr, opened shared ('S') so closing it leaves the descriptor open. */
static const struct hFILE_backend *htslib_fd_backend(void)
{
    static const struct hFILE_backend *const be = [] {
        hFILE *p = hdopen(STDERR_FILENO, "wS");
        const struct hFILE_backend *b = p != NULL ? p->backend : NULL;
        if (p != NULL) hclose_abruptly(p);
        return b;
    }();
    return be;
}

/* htslib's descriptor backend recording the errno of a failed write, sync or
 * close, with its flush hook (fdatasync) kept or dropped. */
static std::atomic<int> g_output_errno{0};

static ssize_t checked_write(hFILE *fp, const void *buf, size_t n)
{
    const ssize_t r = htslib_fd_backend()->write(fp, buf, n);
    if (r < 0) g_output_errno.store(errno, std::memory_order_relaxed);
    return r;
}

static int checked_flush(hFILE *fp)
{
    const int r = htslib_fd_backend()->flush(fp);
    if (r < 0) g_output_errno.store(errno, std::memory_order_relaxed);
    return r;
}

static int checked_close(hFILE *fp)
{
    const int r = htslib_fd_backend()->close(fp);
    if (r < 0) g_output_errno.store(errno, std::memory_order_relaxed);
    return r;
}

static struct hFILE_backend checked_backend(const struct hFILE_backend *fd, int sync)
{
    struct hFILE_backend b = *fd;
    b.write = checked_write;
    b.flush = sync && fd->flush != NULL ? checked_flush : NULL;
    b.close = checked_close;
    return b;
}

htsFile *hts_open_output(const char *path, const char *mode, int sync)
{
    htsFile *fp = hts_open(path, mode);
    if (fp == NULL) return NULL;
    hFILE *hf = fp->is_bgzf ? (fp->fp.bgzf != NULL ? fp->fp.bgzf->fp : NULL) : fp->fp.hfile;
    const struct hFILE_backend *fd = htslib_fd_backend();
    /* Only a local file or stream (htslib's one static descriptor backend) is
     * changed; any other backend's flush may be what sends the data. */
    if (hf == NULL || fd == NULL || hf->backend != fd) return fp;
    static const struct hFILE_backend no_sync = checked_backend(fd, 0);
    static const struct hFILE_backend synced = checked_backend(fd, 1);
    hf->backend = sync ? &synced : &no_sync;
    return fp;
}

int bwa_output_errno(void)
{
    const int e = g_output_errno.load(std::memory_order_relaxed);
    return e != 0 ? e : errno;
}

const char *bwa_output_strerror(const char *fallback)
{
    const int e = bwa_output_errno();
    return e != 0 ? strerror(e) : fallback;
}
