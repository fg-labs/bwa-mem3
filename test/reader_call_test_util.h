/* The harness shared by the batch-reader tests (cohort_border_test.c and
 * read_source_test.c): a CHECK macro, stderr sent to a capture file for the
 * whole run (so what the reader prints in a call can be read back without a
 * dup2 per call), and bseq_read_fast called with its err_fatal_reader caught.
 *
 * It defines err_fatal_reader (it keeps the message and jumps back to the test,
 * so the test must not link src/fatal_exit.c) and
 * the reader's other link stubs (reader_link_stubs.h): include it in exactly
 * one TU per binary, and not reader_link_stubs.h as well. */
#ifndef READER_CALL_TEST_UTIL_H
#define READER_CALL_TEST_UTIL_H

#include "bwa.h"
#include "fast_reader_bseq.h"
#include "framework/temp_path.h"
#include "read_arena.h"

#include <setjmp.h>
#include <signal.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "reader_link_stubs.h"

static jmp_buf g_fatal_jmp;
static char    g_fatal_msg[512];

void err_fatal_reader(const char *header, const char *fmt, ...)
{
    (void)header;
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(g_fatal_msg, sizeof g_fatal_msg, fmt, ap);
    va_end(ap);
    longjmp(g_fatal_jmp, 1);
}

/* ---- checks ----------------------------------------------------------------------- */

static int g_fail = 0;
static long g_checks = 0;
/* The test's own messages go to the real stderr (unbuffered); fd 2 points at the
 * capture file while the test runs (capture_begin). */
static FILE *g_out = NULL;

#define CHECK(cond, ...) do {                                         \
        g_checks++;                                                   \
        if (!(cond)) {                                                \
            g_fail = 1;                                               \
            fprintf(g_out, "FAIL %s:%d: ", __FILE__, __LINE__);       \
            fprintf(g_out, __VA_ARGS__);                              \
            fprintf(g_out, "\n");                                     \
        }                                                             \
    } while (0)

/* ---- stderr capture --------------------------------------------------------------- */

static int  g_cap_fd = -1;   /* the capture file; fd 2 points at it too, sharing its offset */
static int  g_out_fd = -1;   /* the real stderr */
static char g_cap_path[BWA_TEST_PATH_MAX];

/* The capture file's length now: what is written to stderr from here on is
 * appended after it. */
static off_t capture_mark(void)
{
    fflush(stderr);
    const off_t at = lseek(g_cap_fd, 0, SEEK_END);
    if (at < 0) abort();
    return at;
}

/* What was written to stderr since the capture file's length was `from`, cut
 * to fit `out` (cap bytes, NUL included). */
static void captured_since(off_t from, char *out, size_t cap)
{
    fflush(stderr);
    const off_t sz = lseek(g_cap_fd, 0, SEEK_END);
    size_t want = sz < from ? 0 : (size_t)(sz - from);
    if (want >= cap) want = cap - 1;
    const ssize_t got = want ? pread(g_cap_fd, out, want, from) : 0;
    out[got > 0 ? got : 0] = '\0';
}

/* On an abort (an assert, OOM), the message went to the capture file: copy its
 * tail to the real stderr. Only async-signal-safe calls. */
static void capture_on_abort(int sig)
{
    (void)sig;
    static char tail[4096];
    const off_t sz = lseek(g_cap_fd, 0, SEEK_END);
    const off_t from = sz > (off_t)sizeof tail ? sz - (off_t)sizeof tail : 0;
    const ssize_t got = sz > 0 ? pread(g_cap_fd, tail, (size_t)(sz - from), from) : 0;
    if (got > 0 && write(g_out_fd, tail, (size_t)got) < 0) { /* nothing more to do */ }
    signal(SIGABRT, SIG_DFL);
}

/* Point fd 2 at a fresh capture file (named after `tag`) for the run, and
 * g_out at the real stderr. Returns 0, or -1 if a step failed. */
static int capture_begin(const char *tag)
{
    g_cap_fd = bwa_test_mkstemp(g_cap_path, sizeof g_cap_path, tag);
    if (g_cap_fd < 0) return -1;
    g_out_fd = dup(2);
    g_out = g_out_fd < 0 ? NULL : fdopen(g_out_fd, "w");
    if (g_out == NULL) return -1;
    setvbuf(g_out, NULL, _IONBF, 0);
    signal(SIGABRT, capture_on_abort);
    fflush(stderr);
    return dup2(g_cap_fd, 2) < 0 ? -1 : 0;
}

/* Point fd 2 back at the real stderr and remove the capture file. */
static void capture_end(void)
{
    fflush(stderr);
    dup2(g_out_fd, 2);
    signal(SIGABRT, SIG_DFL);
    close(g_cap_fd);
    unlink(g_cap_path);
}

/* ---- the reader ------------------------------------------------------------------- */

typedef struct {
    bseq1_t *seqs; int n; int64_t size; read_arena_t *arena;
    int fatal;           /* err_fatal_reader was called; its message is in fatal_msg */
    char fatal_msg[512];
    char warn[512];      /* what the call printed to stderr */
} reader_call_t;

/* One bseq_read_fast_ex call (with `copy_comment`, and `smart` for -p), its
 * err_fatal_reader caught and what it printed captured. */
static void reader_call_ex(int64_t chunk, void *k1, void *k2, int copy_comment, int smart, reader_call_t *c)
{
    memset(c, 0, sizeof(*c));
    /* The capture file only grows: this call's output is what it appends. */
    const off_t from = capture_mark();
    g_fatal_msg[0] = '\0';
    if (setjmp(g_fatal_jmp) == 0) {
        c->seqs = bseq_read_fast_ex(chunk, &c->n, k1, k2, &c->size, &c->arena, copy_comment, 0, smart);
    } else {
        /* The reader's partial batch is abandoned, as at a real abort: the
         * longjmp skips its cleanup, so its record array and arena leak until
         * the test exits (one partial batch per call that aborts). Accepted
         * rather than install a bseq_diag_t sink, which would route BSEQ_FATAL
         * away from err_fatal_reader and stop this from testing the abort path. */
        c->fatal = 1;
        snprintf(c->fatal_msg, sizeof c->fatal_msg, "%s", g_fatal_msg);
        c->seqs = NULL; c->n = 0; c->arena = NULL;
    }
    captured_since(from, c->warn, sizeof c->warn);
}

/* Free a reader_call's batch (a read's comment is NULL unless copy_comment). */
static void reader_free(reader_call_t *c)
{
    for (int i = 0; i < c->n; i++) free(c->seqs[i].comment);
    free(c->seqs);
    if (c->arena) read_arena_destroy(c->arena);
    memset(c, 0, sizeof(*c));
}

#endif /* READER_CALL_TEST_UTIL_H */
