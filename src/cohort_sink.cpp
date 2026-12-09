/* src/cohort_sink.cpp -- the cohort sink's stream and cuts (see cohort_sink.h). */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE   /* fopencookie on glibc and musl */
#endif
#include "cohort_sink.h"

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <new>
#include <sys/types.h>
#include <utility>

struct cohort_sink_t {
    FILE *fp = NULL;               /* the stream; NULL once the close callback has run */
    size_t chunk_bytes = 0;
    char *cur = NULL;              /* the buffer being filled (chunk_bytes long), not yet in `text` */
    size_t cur_len = 0;            /* bytes in `cur`; > 0 whenever cur is not NULL */
    text_chunks_t text;            /* the full buffers since the last cut */
    int err = 0;                   /* sticky: ENOMEM once a write lost bytes */
};

/* Test-only fault injection (cohort_sink_test_fail_after). g_budget[site] is 0
 * when every attempt succeeds, else 1 + the attempts still allowed to. Read
 * once per sink, buffer or cut, never per byte. */
static std::atomic<int> g_budget[COHORT_SINK_N_SITES];
static std::atomic<int> g_attempts[COHORT_SINK_N_SITES];
static std::atomic<int> g_open_streams(0);

/* Whether the attempt at `site` is to fail. */
static bool fault(cohort_sink_site_t site)
{
    g_attempts[site].fetch_add(1, std::memory_order_relaxed);
    const int b = g_budget[site].load(std::memory_order_relaxed);
    if (b == 0) return false;
    if (b == 1) return true;
    g_budget[site].store(b - 1, std::memory_order_relaxed);
    return false;
}

void cohort_sink_test_fail_after(cohort_sink_site_t site, int n_ok)
{
    g_budget[site].store(n_ok < 0 ? 0 : n_ok + 1, std::memory_order_relaxed);
    g_attempts[site].store(0, std::memory_order_relaxed);
}

int cohort_sink_test_attempts(cohort_sink_site_t site)
{
    return g_attempts[site].load(std::memory_order_relaxed);
}

int cohort_sink_test_open_streams(void)
{
    return g_open_streams.load(std::memory_order_relaxed);
}

/* Move the buffer being filled into the list; false, with it still `cur`, when
 * the list has no room. */
static bool sink_list_cur(cohort_sink_t *s)
{
    if (fault(COHORT_SINK_SITE_LIST) || !s->text.append_owned(s->cur, s->cur_len)) return false;
    s->cur = NULL;
    return true;
}

/* Append n bytes; returns how many were taken (n unless an allocation failed). */
static size_t sink_append(cohort_sink_t *s, const char *buf, size_t n)
{
    if (s->err != 0) {
        errno = s->err;
        return 0;
    }
    size_t done = 0;
    while (done < n) {
        /* On failure the full buffer stays ours as `cur` and is freed by the next cut or the free. */
        if (s->cur != NULL && s->cur_len == s->chunk_bytes && !sink_list_cur(s)) break;
        if (s->cur == NULL) {
            s->cur = fault(COHORT_SINK_SITE_CHUNK) ? NULL : static_cast<char *>(malloc(s->chunk_bytes));
            if (s->cur == NULL) break;
            s->cur_len = 0;
        }
        const size_t take = std::min(n - done, s->chunk_bytes - s->cur_len);
        memcpy(s->cur + s->cur_len, buf + done, take);
        s->cur_len += take;
        done += take;
    }
    if (done < n) {
        s->err = ENOMEM;
        errno = ENOMEM;
    }
    return done;
}

static int sink_close(void *cookie)
{
    cohort_sink_t *s = static_cast<cohort_sink_t *>(cookie);
    s->fp = NULL;   /* libc frees the FILE once this returns */
    g_open_streams.fetch_sub(1, std::memory_order_relaxed);
    if (s->err != 0) {
        errno = s->err;
        return -1;
    }
    return 0;
}

#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__NetBSD__) || defined(__OpenBSD__) || defined(__DragonFly__)
/* funopen: a short count makes stdio call again with the rest; -1 is the error. */
static int sink_write_fn(void *cookie, const char *buf, int n)
{
    if (n <= 0) return 0;
    const size_t done = sink_append(static_cast<cohort_sink_t *>(cookie), buf, (size_t)n);
    return done == 0 ? -1 : (int)done;
}

static FILE *sink_open_stream(cohort_sink_t *s)
{
    return funopen(s, NULL, sink_write_fn, NULL, sink_close);
}
#else
/* fopencookie: the callback returns the count taken, short of `n` (0 included)
 * on failure, and never a negative value, which glibc's fopencookie(3) forbids.
 * glibc sets the stream's error flag on a short count. musl sets it only on a
 * negative count, so there a short count fails no stdio call but fclose (the
 * close callback returns -1), and the cut reports it. */
static ssize_t sink_write_fn(void *cookie, const char *buf, size_t n)
{
    return (ssize_t)sink_append(static_cast<cohort_sink_t *>(cookie), buf, n);
}

static FILE *sink_open_stream(cohort_sink_t *s)
{
    cookie_io_functions_t io;
    memset(&io, 0, sizeof(io));
    io.write = sink_write_fn;
    io.close = sink_close;
    return fopencookie(s, "w", io);
}
#endif

cohort_sink_t *cohort_sink_new(size_t chunk_bytes)
{
    if (chunk_bytes == 0) {
        errno = EINVAL;
        return NULL;
    }
    cohort_sink_t *s = fault(COHORT_SINK_SITE_SINK) ? NULL : new (std::nothrow) cohort_sink_t();
    if (s == NULL) {
        errno = ENOMEM;
        return NULL;
    }
    s->chunk_bytes = chunk_bytes;
    errno = 0;   /* so a failed open that sets no errno is not blamed on an earlier call */
    s->fp = fault(COHORT_SINK_SITE_STREAM) ? NULL : sink_open_stream(s);
    if (s->fp == NULL) {
        const int e = errno;
        delete s;
        errno = e != 0 ? e : ENOMEM;
        return NULL;
    }
    g_open_streams.fetch_add(1, std::memory_order_relaxed);
    return s;
}

FILE *cohort_sink_stream(cohort_sink_t *s)
{
    return s->fp;
}

int cohort_sink_cut(cohort_sink_t *s, text_chunks_t *out)
{
    /* Hold the stream's lock so no write lands between the flush and the
     * handover. stdio's lock is recursive, so fflush can take it again. */
    FILE *const fp = s->fp;
    if (fp != NULL) {
        flockfile(fp);
        if (fflush(fp) != 0 && s->err == 0) s->err = errno != 0 ? errno : EIO;
    }
    if (s->err == 0 && s->cur != NULL) {
        if (s->cur_len < s->chunk_bytes) {
            /* Give back the unused end; keep the buffer as it is if that fails. */
            char *p = fault(COHORT_SINK_SITE_SHRINK) ? NULL : static_cast<char *>(realloc(s->cur, s->cur_len));
            if (p != NULL) s->cur = p;
        }
        if (!sink_list_cur(s)) s->err = ENOMEM;
    }
    int rc = 0;
    if (s->err != 0) {
        /* Sticky: no write touches the buffers again, so release them now. */
        s->text.clear();
        free(s->cur);
        s->cur = NULL;
        out->clear();
        rc = s->err;
    } else {
        *out = std::move(s->text);
    }
    if (fp != NULL) funlockfile(fp);
    return rc;
}

void cohort_sink_free(cohort_sink_t *s)
{
    if (s == NULL) return;
    if (s->fp != NULL) fclose(s->fp);
    free(s->cur);
    delete s;
}
