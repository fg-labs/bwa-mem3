/* Test-only interposition for input_error_reporting.sh. Stall a local input's
 * sniff or read without FUSE; optionally stall its later stat or skew only this
 * process's realtime clock; or (INPUT_ERR_FAULT=fstat) stall instead the
 * first fstat of the input's open file, the one the BGZF decode workers'
 * set-up makes. Every read of a gate file waits until that stall
 * has begun, so the BED is validated during it. Never linked into the
 * aligner. */
#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE
#endif
#include <errno.h>
#include <fcntl.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>
#ifndef __APPLE__
#include <sys/syscall.h>
#endif

static const char *input, *marker, *fault;
static char gate_marker[4096], hooked_marker[4096];
static struct stat identity, gate_identity;
static int ready, gate_ready;
static atomic_int armed, stalled, gated, clock_calls, fstat_armed, hooked;

/* How each replacement reaches the real call. On Darwin, a call from this
 * image to the original symbol is not interposed (__DATA,__interpose). On
 * Linux the wrappers never look the real symbol up (no dlsym): a lookup can
 * allocate, the allocator can call clock_gettime (ASan's MonotonicNanoTime
 * does, from its allocator refill), and that call lands in skewed_clock, so a
 * lazy dlsym there re-enters dlsym, which glibc does not allow (ASan reports a
 * double free in dlsym). Instead each wrapper passes through by a route that
 * calls none of the three interposed symbols and allocates nothing:
 *   read          -> syscall(SYS_read)
 *   clock_gettime -> syscall(SYS_clock_gettime)
 *   stat          -> fstatat(AT_FDCWD, path, st, 0), another libc symbol,
 *                    which this file does not replace (glibc's fstatat and
 *                    stat share one kernel call; fstatat sidesteps SYS_stat,
 *                    which aarch64 lacks, and the kernel/libc struct stat
 *                    layouts);
 *   fstat         -> fstatat(fd, "", st, AT_EMPTY_PATH), likewise. This
 *                    file's own fstat calls use it too, so they are never
 *                    stalled. (glibc before 2.33 has no fstat symbol for a
 *                    program to call, so there the fstat fault cannot engage.)
 * The fault-injection logic above each pass-through is unchanged. */
static int original_stat(const char *path, struct stat *st)
{
#ifdef __APPLE__
    return stat(path, st);
#else
    return fstatat(AT_FDCWD, path, st, 0);
#endif
}

static ssize_t original_read(int fd, void *buf, size_t n)
{
#ifdef __APPLE__
    return read(fd, buf, n);
#else
    return (ssize_t)syscall(SYS_read, fd, buf, n);
#endif
}

static int original_fstat(int fd, struct stat *st)
{
#ifdef __APPLE__
    return fstat(fd, st);
#else
    return fstatat(fd, "", st, AT_EMPTY_PATH);
#endif
}

static int original_clock_gettime(clockid_t clock, struct timespec *ts)
{
#ifdef __APPLE__
    return clock_gettime(clock, ts);
#else
    return (int)syscall(SYS_clock_gettime, clock, ts);
#endif
}

__attribute__((constructor)) static void setup_fault(void)
{
    input = getenv("INPUT_ERR_FAULT_INPUT");
    marker = getenv("INPUT_ERR_FAULT_MARKER");
    fault = getenv("INPUT_ERR_FAULT");
    ready = input && marker && fault && original_stat(input, &identity) == 0;
    /* A regular file (the BED) whose reads wait until the input's read has
     * entered its stall, which orders BED validation after the stall. The
     * first read let through writes <marker>.gated, the evidence that the
     * gate engaged. */
    /* <marker>.hooked: the fault's own wrapper (stat for "stat", fstat for
     * "fstat") was called at all, so the script can tell a libc whose
     * programs call no such symbol (glibc before 2.33) from a failure. */
    if (ready && snprintf(hooked_marker, sizeof hooked_marker, "%s.hooked", marker) >= (int)sizeof hooked_marker)
        ready = 0;
    const char *gate = getenv("INPUT_ERR_FAULT_GATE");
    gate_ready = ready && gate && original_stat(gate, &gate_identity) == 0
        && snprintf(gate_marker, sizeof gate_marker, "%s.gated", marker) < (int)sizeof gate_marker;
}

/* Bounded at 10 s. A stall that never comes fails the run with exit 88 rather
 * than letting the gated read go on, so a missing stall cannot pass for an
 * ordered one. */
static void wait_for_stall(void)
{
    struct timespec now, deadline;
    clock_gettime(CLOCK_MONOTONIC, &deadline);
    deadline.tv_sec += 10;
    while (!atomic_load(&stalled)) {
        clock_gettime(CLOCK_MONOTONIC, &now);
        if (now.tv_sec > deadline.tv_sec
            || (now.tv_sec == deadline.tv_sec && now.tv_nsec >= deadline.tv_nsec))
            _exit(88);
        struct timespec ms = {0, 1000000};
        nanosleep(&ms, NULL);
    }
}

/* Write a marker file the script checks: `marker` records that the input's
 * read reached the injected stall, `gate_marker` that a gated read waited for
 * it. A failed write exits 87. */
static void write_marker(const char *path, const char *text)
{
    const size_t n = strlen(text);
    int fd = open(path, O_WRONLY | O_CREAT | O_TRUNC, 0600);
    if (fd < 0 || write(fd, text, n) != (ssize_t)n || close(fd) != 0) _exit(87);
}

/* Record, once, that the wrapper for the configured fault was entered. */
static void note_hooked(const char *which)
{
    if (ready && strcmp(fault, which) == 0 && !atomic_exchange(&hooked, 1))
        write_marker(hooked_marker, "hooked\n");
}

static void stall(void)
{
    struct timespec left = {8, 0};
    while (nanosleep(&left, &left) != 0 && errno == EINTR) {}
}

static ssize_t stalled_read(int fd, void *buf, size_t n)
{
    struct stat st;
    if (ready && strcmp(fault, "fstat") != 0 && original_fstat(fd, &st) == 0) {   /* gate_ready implies ready */
        if (gate_ready && st.st_dev == gate_identity.st_dev && st.st_ino == gate_identity.st_ino) {
            wait_for_stall();
            if (!atomic_exchange(&gated, 1)) write_marker(gate_marker, "gated\n");
        } else if (st.st_dev == identity.st_dev && st.st_ino == identity.st_ino
                   && (strcmp(fault, "done") != 0 || n > 18) && !atomic_exchange(&armed, 1)) {
            write_marker(marker, "stalled\n");
            atomic_store(&stalled, 1);
            stall();
        }
    }
    return original_read(fd, buf, n);
}

static int stalled_stat(const char *path, struct stat *st)
{
    note_hooked("stat");
    if (ready && strcmp(fault, "stat") == 0 && atomic_load(&armed) && strcmp(path, input) == 0)
        stall();
    return original_stat(path, st);
}

/* The fstat fault: the first fstat of the input's open file (by device and
 * inode) writes the marker and stalls. */
static int stalled_fstat(int fd, struct stat *st)
{
    note_hooked("fstat");
    const int rc = original_fstat(fd, st);
    if (rc == 0 && ready && strcmp(fault, "fstat") == 0 && st->st_dev == identity.st_dev
        && st->st_ino == identity.st_ino && !atomic_exchange(&fstat_armed, 1)) {
        write_marker(marker, "stalled\n");
        stall();
    }
    return rc;
}

/* A fake backwards wall-clock step is private to this process, not the host.
 * The old realtime condvar deadline sees +60 s; a realtime polling mutation
 * then sees -60 s. A monotonic cleanup deadline is unaffected by either. */
static int skewed_clock(clockid_t clock, struct timespec *ts)
{
    int rc = original_clock_gettime(clock, ts);
    if (rc == 0 && ready && strcmp(fault, "clock") == 0 && clock == CLOCK_REALTIME)
        ts->tv_sec += atomic_fetch_add(&clock_calls, 1) == 0 ? 60 : -60;
    return rc;
}

#ifdef __APPLE__
#define INTERPOSE(replacement, original) \
    static const struct { __typeof__(&original) new_fn, old_fn; } replacement##_entry \
    __attribute__((used, section("__DATA,__interpose"))) = {replacement, original}
INTERPOSE(stalled_read, read);
INTERPOSE(stalled_stat, stat);
INTERPOSE(stalled_fstat, fstat);
INTERPOSE(skewed_clock, clock_gettime);
#else
ssize_t read(int fd, void *buf, size_t n) { return stalled_read(fd, buf, n); }
int stat(const char *path, struct stat *st) { return stalled_stat(path, st); }
int fstat(int fd, struct stat *st) { return stalled_fstat(fd, st); }
int clock_gettime(clockid_t clock, struct timespec *ts) { return skewed_clock(clock, ts); }
#endif
