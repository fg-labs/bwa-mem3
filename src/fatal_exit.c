/* err_fatal_quick: the fatal-error exit for code that can run while other
 * threads still work (see utils.h).
 *
 * exit() is not safe there. It runs the atexit handlers and then the static
 * destructors while the other threads keep running, and they use what those
 * destructors tear down: a worker in one of the dedup controllers locked a
 * std::mutex that was already destroyed, and libc++ aborted the run (`mutex
 * lock failed: Invalid argument`, exit 134) instead of letting it exit 1.
 * Two threads reaching exit() at once is undefined behaviour too.
 * So this flushes the C streams as exit() would, prints the message and calls
 * _exit(EXIT_FAILURE), which runs neither. err_fatal_quick_stderr does the same
 * without the flush of the other streams, for the index load.
 *
 * A plain C file with no dependency beyond libc and pthreads, so the reader
 * tests that link only the reader TUs link it too (Makefile BSEQ_TEST_SRCS). */
#include <pthread.h>
#include <signal.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "utils.h"

#if defined(__SANITIZE_ADDRESS__)
#define BWA_FATAL_EXIT_LSAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(leak_sanitizer)
#define BWA_FATAL_EXIT_LSAN 1
#endif
#endif
#ifdef BWA_FATAL_EXIT_LSAN
#include <sanitizer/lsan_interface.h>
#endif

#ifdef BWA_GCOV_DUMP
/* COVERAGE=1 builds: libgcov writes its counters from a destructor, which
 * _exit skips, so write them here or the run that takes this exit (the very
 * one that covers it) records nothing. */
void __gcov_dump(void);
#endif

/* Set by the first thread to take the exit. */
static int g_exit_claimed;
/* Set on the thread taking the exit, so a call from inside its own flush or
 * print (none exists today) ends the process rather than waiting on itself. */
static __thread int tl_exiting;
/* The SAM text stream (err_fatal_quick_output). Atomic: main_mem registers it
 * while the first-slice read-ahead thread may already be running. */
static FILE *g_output;
/* Run before the _exit, the last registered first (err_fatal_quick_cleanup).
 * Atomic: kopen registers its own when it opens the first `<cmd` input. */
#define N_CLEANUP 4
static void (*g_cleanup[N_CLEANUP])(void);
/* A NULL header's message, formatted here so its last byte can be checked.
 * Only the thread that claimed the exit writes it. */
static char g_msg[16384];
/* One too long for g_msg, formatted again on the heap; a static, so the
 * LeakSanitizer check below still finds it reachable. */
static char *g_big_msg;

/* Not declared in utils.h: only death tests set it, the doctest ones through
 * the weak declaration in test/framework/run_in_child.h, and the standalone
 * test/read_arena_overflow_test.cpp through its own extern "C" declaration.
 * Nonzero: skip the LeakSanitizer check below. */
int err_fatal_quick_skip_leak_check;

void err_fatal_quick_output(FILE *fp)
{
    __atomic_store_n(&g_output, fp, __ATOMIC_RELEASE);
}

void err_fatal_quick_cleanup(void (*fn)(void))
{
    for (int i = 0; i < N_CLEANUP; ++i) {
        void (*none)(void) = NULL;
        if (__atomic_compare_exchange_n(&g_cleanup[i], &none, fn, 0, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) return;
    }
    abort();   /* more callers than slots: a bug */
}

/* flush_all: flush every C stream under the SAM text stream's lock first
 * (err_fatal_quick); zero: touch no stream but stderr (err_fatal_quick_stderr).
 * source: printed between a non-NULL header and the message. */
static void fatal_quick_v(int flush_all, const char *header, const char *source, const char *fmt, va_list ap)
    ATTRIBUTE((noreturn));

void err_fatal_quick(const char *header, const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    fatal_quick_v(1, header, "", fmt, ap);
}

void err_fatal_quick_stderr(const char *header, const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    fatal_quick_v(0, header, "", fmt, ap);
}

/* Set on mem's pipeline threads (err_fatal_reader_quick). Per thread, so the
 * choice follows the caller, not what the rest of the process is doing. */
static __thread int tl_reader_quick;

void err_fatal_reader_quick(int on)
{
    tl_reader_quick = on;
}

/* What this thread's err_fatal_reader messages start with, after the header. */
static __thread const char *tl_reader_source = "";

void err_fatal_reader_source(const char *source)
{
    tl_reader_source = source != NULL ? source : "";
}

void err_fatal_reader(const char *header, const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    if (tl_reader_quick) fatal_quick_v(1, header, tl_reader_source, fmt, ap);
    /* err_fatal, written out: the reader tests do not link utils.cpp. */
    fprintf(stderr, "[%s] %s", header, tl_reader_source);
    vfprintf(stderr, fmt, ap);
    fputc('\n', stderr);
    va_end(ap);
    exit(EXIT_FAILURE);
}

static void fatal_quick_v(int flush_all, const char *header, const char *source, const char *fmt, va_list ap)
{
    if (tl_exiting) _exit(EXIT_FAILURE);
    tl_exiting = 1;
    /* One message, one exit: a second thread that fails meanwhile (a write
     * error on several streamed items, mates with different names in several
     * work items, or the index-load pread workers, which a truncated file
     * fails all at once) waits for the first to end the process, rather than
     * flush and print beside it. It holds no stdio lock here (callers release
     * theirs first), so it cannot stall the first's flush. */
    if (__atomic_exchange_n(&g_exit_claimed, 1, __ATOMIC_ACQ_REL))
        for (;;) pause();
    /* A stdout whose reader has gone would raise SIGPIPE in the flush below
     * and end the process before the message is printed. The process ends
     * here either way; ignored, the flush just fails with EPIPE. Process-wide
     * on purpose: blocking it on this thread alone does not stop the kernel
     * from delivering it to another. */
    signal(SIGPIPE, SIG_IGN);
    /* The SAM text stream's lock, held to the end, before the flush: the
     * write step writes a range of whole records under that lock
     * (write_sam_text_range), so it is not inside a range now, and no record
     * can start after the flush and be cut short by the _exit. A writer
     * blocked on a full pipe holds the lock until the reader drains it, as
     * exit()'s flush also waited. A caller must not hold this lock: one
     * that lost the claim above would wait in pause() with it held while the
     * winner waited here for it. write_sam_text_range releases it before it
     * reports a failed write.
     *
     * Flush first, so what the other threads wrote, the SAM text on stdout or
     * the -o file among it, is out: the output of earlier batches stays
     * written, as with exit(). Output written through htslib (--bam, --meth)
     * keeps its own buffers, which neither this nor exit() writes. A slow
     * reader of stdout delays the exit, and the message with it, as it
     * delayed exit()'s own flush (err_fatal printed its message before that
     * flush; this prints it after, so it comes last); a failed stream (the
     * write error being reported) fails again at once. fflush(NULL) locks
     * each stream, input streams too, so it can also wait for a thread
     * inside a stdio read, where glibc's exit() flushes without the locks;
     * mem's pipeline reads its inputs through file descriptors, not stdio.
     * err_fatal_quick_stderr skips the lock and the flush: a caller with no
     * output of its own to keep (the index load, which library callers of the
     * seeding facade reach too) must not wait on a stream it does not own,
     * such as a host's buffered output to a pipe nobody drains. */
    if (flush_all) {
        FILE *out = __atomic_load_n(&g_output, __ATOMIC_ACQUIRE);
        if (out != NULL) flockfile(out);
        fflush(NULL);
    }
    /* Held to the end: the message is printed whole, though stderr is
     * unbuffered and the other threads keep printing their progress lines, and
     * nothing printed through stdio can follow it. */
    flockfile(stderr);
    if (header != NULL) {
        fprintf(stderr, "[%s] %s", header, source);
        vfprintf(stderr, fmt, ap);
        fputc('\n', stderr);
    } else {
        /* As given, and ended with a newline if it lacks one, so the message
         * stays a whole last line. */
        va_list aq;
        va_copy(aq, ap);
        const int n = vsnprintf(g_msg, sizeof g_msg, fmt, aq);
        va_end(aq);
        if (n >= 0 && (size_t)n < sizeof g_msg) {
            fputs(g_msg, stderr);
            if (n == 0 || g_msg[n - 1] != '\n') fputc('\n', stderr);
        } else {
            /* Too long for g_msg: formatted again into a buffer of its size
             * (never freed; the process is ending), so the newline check
             * reads the message's own last byte. Without the memory, it is
             * printed as given and the check falls back to the format's last
             * byte, which misses a newline an argument carries. */
            g_big_msg = n > 0 ? (char *)malloc((size_t)n + 1) : NULL;
            if (g_big_msg != NULL) {
                va_copy(aq, ap);
                vsnprintf(g_big_msg, (size_t)n + 1, fmt, aq);
                va_end(aq);
                fputs(g_big_msg, stderr);
                if (g_big_msg[n - 1] != '\n') fputc('\n', stderr);
            } else {
                vfprintf(stderr, fmt, ap);
                const size_t lf = strlen(fmt);
                if (lf == 0 || fmt[lf - 1] != '\n') fputc('\n', stderr);
            }
        }
    }
    /* No va_end: the callers' va_start is ended by the _exit below. */
    fflush(stderr);
    /* What they print follows the message; this thread holds stderr's lock,
     * which is recursive. */
    for (int i = N_CLEANUP - 1; i >= 0; --i) {
        void (*const cleanup)(void) = __atomic_load_n(&g_cleanup[i], __ATOMIC_ACQUIRE);
        if (cleanup != NULL) cleanup();
    }
#ifdef BWA_FATAL_EXIT_LSAN
    /* _exit skips LeakSanitizer's exit check, which exit() ran: run it here,
     * so a leak is still reported as it was. Its report comes after the
     * message, and the process then ends with the sanitizer's exit code, not
     * 1, so a test that requires the message last or status 1 fails on it.
     * A death test that ends the process on purpose sets
     * err_fatal_quick_skip_leak_check. */
    if (!err_fatal_quick_skip_leak_check) __lsan_do_leak_check();
#endif
#ifdef BWA_GCOV_DUMP
    __gcov_dump();
#endif
    _exit(EXIT_FAILURE);
}
