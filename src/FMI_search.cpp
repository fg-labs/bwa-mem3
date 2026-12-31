/*************************************************************************************
                           The MIT License

   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
   Copyright (C) 2019  Intel Corporation, Heng Li.

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.

Authors: Sanchit Misra <sanchit.misra@intel.com>; Vasimuddin Md <vasimuddin.md@intel.com>;
*****************************************************************************************/

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>
#include <climits>
#include <cstring>
#include <vector>
#include <atomic>         /* BWA3_KS_DEDUP stats counters + auto-controller state */
#include <algorithm>      /* std::fill for the ks-dedup slot table */
#include <chrono>         /* ks-dedup auto controller: per-chunk net timing */
#include <mutex>          /* ks-dedup auto controller: pooled Welford + once_flag */
#include <cmath>          /* sqrt/fabs/isfinite for the net-cycles z-test + parse */
#include <pthread.h>
#include <thread>         /* the text-sampled SA's build and verify workers */
#include <system_error>   /* parallel_chunks: a thread that cannot be spawned */
#include <string>
#include <memory>         /* unique_ptr: tsa_pac_hash's per-piece buffer */
#include <new>            /* std::nothrow */
#include <unistd.h>       /* pread */
#include <sys/mman.h>     /* munmap */
#include <sys/stat.h>     /* fstat */
#include <fcntl.h>        /* open (per-worker index fds), posix_fadvise */
#include "bwa_madvise.h"
#include "bwa_shm.h"
#include "utils.h"        /* ATTRIBUTE, err_fread_noeof */
#include "io_utils.h"     /* io_request_size, IO_MAX_ONCE */
#include "simd_dispatch.h" /* bwa3_host_cpu_identity, bwa3_cpu_is_zen3: load-thread cap */
#include "FMI_search.h"
#include "fm_index_writer.h"   /* FMI_BWT2BIT_HDR_BYTES */
#include "ksort.h"        /* smem_sort_rid_mn: per-rid introsort on (key, idx) pairs */
#include "smem_parked.h"
#include "seed_jump_pack.h"   /* seed_jump_pack, seed_run_non_acgt */
#include "profiling.h"
#include "libsais_build.h"

/*
 * Parallel index load.
 *
 * The bwa-mem3 FM-index (cp_occ + compressed SA samples, ~10 GB on hg38) is
 * otherwise slurped by a single-threaded fread whose warm-cache cost is one
 * core's page-fault + memcpy bandwidth out of the page cache (~0.8 s on hg38).
 * Splitting each big array across a few workers is memory-bandwidth bound and
 * cuts that ~4x. pread (not read) means no worker touches a shared file
 * offset, so no locking is needed; each worker also reads through its own
 * descriptor (see open_worker_fd).
 *
 * The destination stays the _mm_malloc'd + MADV_HUGEPAGE buffer, so the
 * transparent-hugepage coverage the hot Occ-lookup loop relies on is preserved
 * -- unlike an mmap alias of the file, which lands on non-THP pages and slows
 * alignment enough to erase the load saving. (An shm segment is advised the
 * same way, but gets huge pages only if /dev/shm is mounted huge=advise or
 * huge=within_size; see idx_segment_map in bwa_shm.cpp.)
 */

namespace {
/* Run fn(chunk) for chunk in [0, n_chunks) on up to nthreads threads, chunks handed
 * out in order by an atomic counter. A thread that cannot be spawned (a thread
 * limit, or no memory for it or its slot in the list) is not retried: the threads
 * that did start, and this one, take its chunks. fn must not throw: an exception
 * escaping a worker terminates the process; one on this thread can leave joinable
 * workers whose destructors terminate it. Report recoverable failure through
 * captured state instead, as the tsa_* callers do.
 * Used by the text-sampled SA's build, load and verify, and the seed jump table's
 * copy out of a shm segment. Returns the number of threads that ran, this one included. */
template <class F>
int parallel_chunks(int nthreads, int64_t n_chunks, const F &fn)
{
    std::atomic<int64_t> next{0};
    auto work = [&]() {
        for (int64_t c; (c = next.fetch_add(1, std::memory_order_relaxed)) < n_chunks; ) fn(c);
    };
    const int T = (int)std::max<int64_t>(1, std::min<int64_t>(nthreads, n_chunks));
    std::vector<std::thread> th;
    for (int t = 1; t < T; t++) {
        try {
            th.emplace_back(work);
        } catch (const std::system_error &) {
            break;
        } catch (const std::bad_alloc &) {
            break;
        }
    }
    work();
    for (std::thread &t : th) t.join();
    return (int)th.size() + 1;
}
}  // namespace

/* Declared in FMI_search.h; see there for the contract. Uses a floor division
 * so the chunk size never dips below FMI_PREAD_MIN_CHUNK: at `nbytes` a whole
 * multiple of the floor, `nbytes / min_chunk + 1` would hand out one chunk more
 * than the array can cover at that size (8 MB read across 2 workers = 4 MB
 * chunks). Only reachable for small arrays -- a caller asking for more workers
 * than a test-sized reference can feed, or a large BWA3_LOAD_THREADS. */
int fmi_pread_worker_count(size_t nbytes, int nthreads)
{
    if (nthreads < 1) nthreads = 1;
    size_t max_threads = nbytes / FMI_PREAD_MIN_CHUNK;
    if (max_threads < 1) max_threads = 1;
    if ((size_t)nthreads > max_threads) nthreads = (int)max_threads;
    return nthreads;
}

size_t fmi_pread_request_size(size_t remaining)
{
    // Delegate to the one shared clamp so read and write agree on the cap; see
    // io_utils.h. pread() has the same macOS >INT_MAX EINVAL cap as pwrite().
    return io_request_size(remaining, IO_MAX_ONCE);
}

namespace {

struct PreadChunk { int fd; char *dst; size_t nbytes; off_t off; };

/* Open a private read descriptor on `path` for one pread worker, or return
 * `shared_fd` if that fails or `path` no longer names the file behind
 * `shared_fd` (replaced since it was opened -- reading it would splice two
 * files' bytes into one array). On filesystems or object-store mounts that
 * track sequential read-ahead per open handle, a private descriptor keeps each
 * worker's cursor sequential. Sharing a descriptor can reset read-ahead on
 * jumps between workers' chunks and stall at random-read throughput. */
int open_worker_fd(const char *path, int shared_fd)
{
    int fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0) return shared_fd;
    struct stat mine, shared;
    if (fstat(fd, &mine) != 0 || fstat(shared_fd, &shared) != 0
        || mine.st_dev != shared.st_dev || mine.st_ino != shared.st_ino) {
        close(fd);
        return shared_fd;
    }
    return fd;
}

/* Read chunk `c` in full. False on an I/O error or a short file, with the
 * diagnostic (newline-terminated) in why; pread_chunk_worker exits with it, and
 * the compact checkpoint conversion and the SA high-part pack return it to their
 * callers instead. */
bool pread_chunk_read(const PreadChunk *c, char *why, size_t why_len)
{
    size_t done = 0;
    /* macOS pread() rejects any count > INT_MAX with EINVAL, so a chunk larger
     * than 2GiB fails outright -- with the 8-worker cap that is every index over
     * ~17.2GB (the hg38 --meth FM-index is 20.9GB). Request a bounded slice per
     * call; the loop already accumulates partial reads. Linux has no such limit,
     * which is why this only ever bit local macOS runs. */
    while (done < c->nbytes) {
        ssize_t r = pread(c->fd, c->dst + done,
                          fmi_pread_request_size(c->nbytes - done),
                          c->off + (off_t)done);
        if (r < 0) {
            if (errno == EINTR) continue;
            snprintf(why, why_len, "ERROR: pread failed during index load: %s\n", strerror(errno));
            return false;
        }
        if (r == 0) {  // index file shorter than the header says it should be
            // Counts are for THIS worker's chunk, not the whole array: a
            // truncated index trips every chunk past the real EOF, so several
            // of these can interleave, each describing a different slice.
            snprintf(why, why_len, "ERROR: unexpected EOF during index load "
                     "(chunk at offset %lld: %zu of %zu bytes)\n",
                     (long long)c->off, done, c->nbytes);
            return false;
        }
        done += (size_t)r;
    }
    return true;
}

/* A failed chunk read exits with err_fatal_quick_stderr (utils.h), not
 * err_fatal: this runs on a worker thread while its siblings are still inside
 * pread(), and exit() would run atexit handlers and static destructors
 * (mimalloc teardown, htslib) against live threads. Two workers failing at
 * once -- what a truncated index produces, since every chunk past the real EOF
 * fails together -- print one message: the second waits for the first's exit.
 * Only stderr is flushed, so a library caller's own buffered streams cannot
 * hold up the message. The messages carry their own "ERROR: " and newline,
 * hence the NULL header at each call (and the other load-time read failures). */
void *pread_chunk_worker(void *arg)
{
    char why[256];
    if (!pread_chunk_read(static_cast<PreadChunk *>(arg), why, sizeof why))
        err_fatal_quick_stderr(NULL, "%s", why);
    return NULL;
}

/* The fork-join scaffold of a parallel index read, for any job type with an `int fd` member:
 * job 0 reads through `shared_fd` (already open on `path`) and every other job through its own
 * descriptor from open_worker_fd. Workers that had to fall back to the shared descriptor are
 * reported (still a correct load, but sharing can stall per-handle sequential read-ahead),
 * with `func` naming the caller. The main thread runs job 0; a job whose thread cannot be
 * spawned (e.g. a thread limit) runs inline, so the load still completes, just less parallel.
 * Joins every thread and closes every private descriptor. */
template <class Job>
void run_fd_workers(const char *func, int shared_fd, const char *path, std::vector<Job> &jobs,
                    void *(*worker)(void *))
{
    const int n = (int)jobs.size();
    std::vector<pthread_t> tids((size_t)n);
    std::vector<bool>      spawned((size_t)n, false);
    int n_sharing = 0;
    for (int i = 0; i < n; i++) {
        jobs[i].fd = i == 0 ? shared_fd : open_worker_fd(path, shared_fd);
        if (i > 0 && jobs[i].fd == shared_fd) n_sharing++;
    }
    if (n_sharing > 0)
        fprintf(stderr, "[W::%s] could not reopen %s for %d of %d index-load workers; "
                "they share one descriptor, which can slow loads on filesystems or "
                "object-store mounts with per-handle sequential read-ahead\n",
                func, path, n_sharing, n - 1);
    for (int i = 1; i < n; i++) {
        if (pthread_create(&tids[i], NULL, worker, &jobs[i]) == 0)
            spawned[i] = true;
        else
            worker(&jobs[i]);
    }
    worker(&jobs[0]);
    for (int i = 1; i < n; i++)
        if (spawned[i]) pthread_join(tids[i], NULL);
    for (int i = 1; i < n; i++)
        if (jobs[i].fd != shared_fd) close(jobs[i].fd);
}

// Read `nbytes` at file offset `off` of `path` into `dst` using up to
// `nthreads` workers (run_fd_workers: chunk 0 through `shared_fd`, every other
// chunk through its own descriptor). Out of line, as it was with two callers, so
// the index load (fmi_pread_from_stream, now its one caller) keeps its code.
ATTRIBUTE((noinline)) void parallel_pread(int shared_fd, const char *path, void *dst, size_t nbytes,
                    off_t off, int nthreads)
{
    if (nbytes == 0) return;
    nthreads = fmi_pread_worker_count(nbytes, nthreads);

    std::vector<PreadChunk> chunks((size_t)nthreads);
    size_t base = nbytes / (size_t)nthreads, rem = nbytes % (size_t)nthreads, cum = 0;
    for (int i = 0; i < nthreads; i++) {
        size_t len = base + ((size_t)i < rem ? 1 : 0);
        chunks[i] = PreadChunk{ -1, (char *)dst + cum, len, off + (off_t)cum };
        cum += len;
    }
    run_fd_workers(__func__, shared_fd, path, chunks, pread_chunk_worker);
}

/* parallel_pread's job for a caller that recovers from a failed read: the worker
 * records the failure (and its diagnostic) instead of exiting. */
struct PreadStatusChunk {
    int fd;
    PreadChunk c;
    bool ok;
    char why[256];
};

void *pread_status_chunk_worker(void *arg)
{
    PreadStatusChunk *j = static_cast<PreadStatusChunk *>(arg);
    j->c.fd = j->fd;
    j->ok = pread_chunk_read(&j->c, j->why, sizeof j->why);
    return NULL;
}

// parallel_pread, but false (with the first failed chunk's diagnostic printed) on an
// I/O error or a short file instead of exiting.
bool parallel_pread_status(int shared_fd, const char *path, void *dst, size_t nbytes, off_t off, int nthreads)
{
    if (nbytes == 0) return true;
    nthreads = fmi_pread_worker_count(nbytes, nthreads);

    std::vector<PreadStatusChunk> chunks((size_t)nthreads);
    size_t base = nbytes / (size_t)nthreads, rem = nbytes % (size_t)nthreads, cum = 0;
    for (int i = 0; i < nthreads; i++) {
        size_t len = base + ((size_t)i < rem ? 1 : 0);
        chunks[i].fd = -1;
        chunks[i].c = PreadChunk{ -1, (char *)dst + cum, len, off + (off_t)cum };
        chunks[i].ok = false;
        chunks[i].why[0] = '\0';
        cum += len;
    }
    run_fd_workers(__func__, shared_fd, path, chunks, pread_status_chunk_worker);
    for (const PreadStatusChunk &j : chunks)
        if (!j.ok) {
            fputs(j.why, stderr);
            return false;
        }
    return true;
}

}  // namespace

/* Wall time of each phase of the index load, printed once at -v 4 as
 * `[M::load_index] phases (s): name=seconds ...`. mark() charges the time since
 * the previous mark to `name`; at the default verbosity it does nothing. The
 * names are string literals. */
namespace {
struct LoadPhases {
    enum { MAX = 12 };
    const char *name[MAX];
    double      dur[MAX];
    int         n;
    double      t0, last;
    bool        on;
    LoadPhases() : n(0), t0(0), last(0), on(bwa_verbose >= 4) { if (on) t0 = last = realtime(); }
    void mark(const char *what)
    {
        if (!on || n == MAX) return;
        const double t = realtime();
        name[n] = what; dur[n] = t - last; n++;
        last = t;
    }
    void report(const char *source, int ordinary, int occurrence, int jump) const
    {
        if (!on) return;
        fprintf(stderr, "[M::load_index] phases (s):");
        for (int i = 0; i < n; i++) fprintf(stderr, " %s=%.3f", name[i], dur[i]);
        fprintf(stderr, " total=%.3f source=%s", last - t0, source);
        if (ordinary > 0)
            fprintf(stderr, " ordinary_threads=%d occurrence_threads=%d", ordinary, occurrence);
        fprintf(stderr, " jump_threads=%d\n", jump);
    }
};
}  // namespace

// Default cap for ordinary index-load workers: 4 on AMD Zen 3,
// 8 otherwise. CPU identity is classified by bwa3_cpu_is_zen3,
// independently of the selected SIMD tier.
// The caller's thread request and BWA3_LOAD_THREADS are handled by
// index_load_threads_capped; the huge-page occurrence-load policy
// is handled separately when the occurrence table is allocated.
int index_load_threads_default_cap(int is_amd, uint32_t family, uint32_t model)
{
    return bwa3_cpu_is_zen3(is_amd, family, model) ? 4 : 8;
}

int index_load_threads_host_cap(void)
{
    static const int cap = [] {
        int is_amd = 0;
        uint32_t family = 0, model = 0;
        bwa3_host_cpu_identity(&is_amd, &family, &model);
        return index_load_threads_default_cap(is_amd, family, model);
    }();
    return cap;
}

// Worker count for the index load: the caller's -t, capped at `cap`, with an
// explicit BWA3_LOAD_THREADS override for tuning. Exposed (declared in
// io_utils.h) so the env-parse validation is unit-testable without loading a
// real index or depending on the host's cap.
int index_load_threads_capped(int n_threads, int cap, bool *override_applied)
{
    if (override_applied != nullptr) *override_applied = false;
    int t = n_threads > 0 ? n_threads : 1;
    if (cap < 1) cap = 1;
    if (t > cap) t = cap;
    const char *e = getenv("BWA3_LOAD_THREADS");
    if (e != NULL && *e != '\0') {
        // Strict parse: atoi silently accepts garbage (abc -> 0, 0x8 -> 0) and
        // any huge value (100000 -> ~1280 pthread_creates). On malformed input
        // warn and keep the computed default -- ignore-and-continue like
        // BWA3_SMEM_LOCKSTEP_N (bwa3_lockstep_width_parse_env), NOT the hard
        // exit(1) that BWA_INDEX_THREADS's parse_ll takes. Clamp to a 64-thread
        // ceiling (the load is bandwidth-bound past ~8).
        char *end = NULL;
        errno = 0;
        long v = strtol(e, &end, 10);
        if (errno != 0 || end == e || *end != '\0' || v <= 0) {
            fprintf(stderr, "ERROR: BWA3_LOAD_THREADS=\"%s\" is not a positive integer; ignoring it\n", e);
        } else {
            if (v > 64) v = 64;   // ceiling; the load is bandwidth-bound past ~8
            t = (int)v;
            if (override_applied != nullptr) *override_applied = true;
        }
    }
    return t;
}

int index_load_threads(int n_threads, bool *override_applied)
{
    return index_load_threads_capped(n_threads, index_load_threads_host_cap(), override_applied);
}

/* At -v 3, report per-phase limits, not actual worker counts: a small read can
 * use fewer workers. An attached index has no ordinary or occurrence reads. */
static void report_load_threads(int ordinary, int occurrence, int jump, bool overridden)
{
    if (bwa_verbose < 3) return;
    fprintf(stderr, "[M::load_index] index load worker limits:");
    if (ordinary > 0) fprintf(stderr, " ordinary=%d occurrence=%d", ordinary, occurrence);
    fprintf(stderr, " jump=%d", jump);
    const int cap = index_load_threads_host_cap();
    if (overridden)
        fprintf(stderr, " (source: BWA3_LOAD_THREADS)\n");
    else
        fprintf(stderr, " (source: %s, cap %d)\n",
                cap == 8 ? "default" : "host default (AMD Zen 3)", cap);
}

/* Declared in FMI_search.h; see there for the contract. ftello reports the
 * stream's logical position (buffered bytes included), so it is the right
 * offset to hand pread; the fseeko afterwards drops the now-stale buffer and
 * re-anchors the stream past the array we just read behind its back. */
void fmi_pread_from_stream(FILE *fp, const char *path, void *dst, size_t nbytes, int nthreads)
{
    off_t off = ftello(fp);
    if (off < 0) {
        fprintf(stderr, "ERROR: ftello failed during index load: %s\n", strerror(errno));
        exit(EXIT_FAILURE);
    }
    parallel_pread(fileno(fp), path, dst, nbytes, off, nthreads);
    if (fseeko(fp, off + (off_t)nbytes, SEEK_SET) != 0) {
        fprintf(stderr, "ERROR: fseeko failed during index load: %s\n", strerror(errno));
        exit(EXIT_FAILURE);
    }
}

/* These are structural sanity checks, not a proof that files share provenance.
 * Equal-length sequence substitutions are deliberately outside their scope. */
bool fmi_bwt_size_ok(const char *func, const char *cp_path, int64_t file_size, int64_t ref_seq_len,
                     int64_t sa_compx, int fd)
{
    if (ref_seq_len > 0 && ref_seq_len <= 0x7fffffffffLL && sa_compx >= 0 && sa_compx <= CP_SHIFT) {
        const Bwt2bitLayout layout = fmi_bwt2bit_layout(ref_seq_len, (int)sa_compx);
        if (sa_compx == SA_COMPX && file_size == layout.off_sa_compx_tag) return true;
        if (file_size == layout.total_bytes) {
            int64_t tag = -1;
            ssize_t n;
            do { n = pread(fd, &tag, sizeof tag, (off_t)layout.off_sa_compx_tag); }
            while (n < 0 && errno == EINTR);
            if (n == (ssize_t)sizeof tag && tag == sa_compx) return true;
        }
    }
    fprintf(stderr, "[E::%s] %s has an invalid size, header or SA-rate tag (%lld bytes): "
            "it may be incomplete, malformed or inconsistent with its metadata. Copy the complete "
            "index again or rebuild from the original FASTA with `bwa-mem3 index --force` "
            "(add --meth for a methylation index).\n", func, cp_path, (long long)file_size);
    return false;
}

bool fmi_suggest_convert_index(const char *prefix)
{
    const std::string base(prefix);
    struct stat st;   // lstat: convert-index refuses a dangling link
    if (lstat((base + CP_FILENAME_SUFFIX).c_str(), &st) == 0 || errno != ENOENT ||
        access((base + ".bwt").c_str(), R_OK) != 0 || access((base + ".sa").c_str(), R_OK) != 0)
        return false;
    fprintf(stderr, "This looks like an index built by the original `bwa index`: convert it "
                    "with `bwa-mem3 convert-index '%s'`.\n", prefix);
    return true;
}

bool fmi_bwt_matches_ann(const char *func, const char *prefix, int64_t ref_seq_len, int64_t l_pac,
                         bool from_shm)
{
    if (l_pac > 0 && l_pac <= (0x7fffffffffLL - 1) / 2 &&
        ref_seq_len == 2 * l_pac + 1) return true;
    if (from_shm) {
        /* Defense against a corrupted segment or one staged by an earlier build
         * with this same segment version. (Another index of the same basename
         * is declined earlier, by bwa_shm_attach's check against the disk.) */
        fprintf(stderr, "[E::%s] the index staged in shared memory for %s is inconsistent: "
                "FM-index rows %lld, .ann reference bases %lld. Drop it with `bwa-mem3 shm -d`, "
                "check the index files, and stage it again.\n", func, prefix,
                (long long)ref_seq_len, (long long)l_pac);
        return false;
    }
    fprintf(stderr, "[E::%s] the index files at %s do not belong together: %s%s has %lld rows "
            "but %s.ann describes %lld reference bases. Rebuild the index from the original "
            "FASTA with `bwa-mem3 index --force` (add --meth for a methylation index), or "
            "copy the complete index again.\n", func, prefix, prefix, CP_FILENAME_SUFFIX,
            (long long)ref_seq_len, prefix, (long long)l_pac);
    return false;
}

/* Declared in FMI_search.h; see there for the contract.
 *
 * The on-disk layout is: header(48B: reference_seq_len + count[5], i.e.
 * 6*sizeof(int64_t)) + cp_occ + SA-sample arrays (sized by sa_compx) +
 * sentinel_index(8B) [+ sa_compx tag(8B), new format only]. Since the
 * SA-sample-array size depends on sa_compx, the tag's own file offset can't
 * be computed without already knowing sa_compx -- so instead we read the
 * file's last 8 bytes as a `candidate` sa_compx and verify it reproduces the
 * file's actual size when plugged back into the layout-size formula
 * (`off_sent_for`). If it doesn't -- including on a legacy, pre-this-feature
 * index, which carries no tag at all -- we fall back to `default_compx`.
 *
 * Why this is safe without a version field: a legacy index (no tag, always
 * built at the fixed compile-time SA_COMPX rate) has file size
 *
 *   legacy_size = off_sent_for(SA_COMPX) + 8            (sentinel only)
 *
 * while a false-positive match against some candidate `c` would require
 *
 *   legacy_size == off_sent_for(c) + 16                  (sentinel + tag)
 *
 * Each unit of SA-sample count changes off_sent_for by exactly 5 bytes
 * (1-byte int8_t + 4-byte uint32_t per sample), so equating the two reduces
 * to 5*Delta == 8 for some integer Delta = sa_sample_cnt(SA_COMPX) -
 * sa_sample_cnt(c). Since 5 does not divide 8, no integer Delta -- and hence
 * no candidate `c`, including c == SA_COMPX itself (Delta == 0, 0 != 8) --
 * can satisfy it. A legacy index can therefore never be misdetected as
 * carrying a valid tail. This is a property of the byte accounting, not of
 * a chosen constant, so it must not be "shored up" with a magic-number or
 * version field: doing so would change the on-disk format and break this
 * branch's byte-identity guarantee against stock indexes for no benefit. */
int64_t try_detect_sa_compx(int fd, int64_t file_size, int64_t ref_seq_len, int64_t default_compx)
{
    int64_t candidate = -1;
    if (file_size >= (int64_t)(2 * sizeof(int64_t))) {
        /* Read the trailing 8-byte candidate tag in full, retrying EINTR. A read
         * error or a short/EOF read is reported to the caller, never read as
         * default_compx: a genuinely non-default index would then be mis-sized
         * (wrong SA-sample offsets, no diagnostic). Only a fully-read candidate
         * that fails the layout test below legitimately falls back to
         * default_compx. */
        char   *dst  = (char *)&candidate;
        off_t   off  = (off_t)(file_size - (int64_t)sizeof(int64_t));
        size_t  done = 0;
        while (done < sizeof(int64_t)) {
            ssize_t r = pread(fd, dst + done, sizeof(int64_t) - done,
                              off + (off_t)done);
            if (r < 0) {
                if (errno == EINTR) continue;
                return -1;
            }
            if (r == 0) return -2;
            done += (size_t)r;
        }
    }

    auto off_sent_for = [ref_seq_len](int64_t compx) -> int64_t {
        return fmi_bwt2bit_layout(ref_seq_len, (int)compx).off_sentinel;
    };

    if (candidate >= 0 && candidate <= CP_SHIFT &&
        off_sent_for(candidate) + 2 * (int64_t)sizeof(int64_t) == file_size) {
        return candidate;
    }
    return default_compx;
}

int64_t detect_sa_compx(int fd, int64_t file_size, int64_t ref_seq_len, int64_t default_compx)
{
    /* A failed read of the tag is a fatal load error, as in pread_chunk_worker()
     * above and the fstat() guards at both call sites: see try_detect_sa_compx. */
    const int64_t compx = try_detect_sa_compx(fd, file_size, ref_seq_len, default_compx);
    if (compx == -1) {
        fprintf(stderr, "ERROR: pread failed reading SA-rate tag "
                        "during index load: %s\n", strerror(errno));
        exit(EXIT_FAILURE);
    }
    if (compx == -2) {
        fprintf(stderr, "ERROR: unexpected EOF reading SA-rate tag "
                        "during index load\n");
        exit(EXIT_FAILURE);
    }
    return compx;
}

/* Build "<prefix><suffix>" into `out` (sized `outsz`); aborts on overflow.
 * Replaces the prior strcpy_s/strcat_s pattern for assembling FMI sidecar
 * paths from a user-supplied prefix. */
static void fmi_build_path(char *out, size_t outsz, const char *prefix, const char *suffix)
{
    int n = snprintf(out, outsz, "%s%s", prefix, suffix);
    if (n < 0 || (size_t)n >= outsz) {
        fprintf(stderr, "ERROR: FMI path too long for prefix '%s' (suffix '%s')\n",
                prefix, suffix);
        exit(EXIT_FAILURE);
    }
}

/* --huge-pages: map the occurrence table on 1 GB pages, then fault its pages in
 * over `nthreads` threads before the index readers fill it (see
 * bwamem_hugetlb_prefault for why). Only the occurrence table: its Occ lookups
 * are where seeding's page walks are, and on a host whose 1 GB guest pages do
 * reach the TLB they remove nearly all of them. The suffix-array samples stay on
 * the default (THP-advised) allocation: mapping them too removed no measurable
 * walks on such a host. On a host whose hypervisor backs guest memory with 2 MB
 * pages, 1 GB guest pages give no TLB reach, so there the flag costs only the
 * zeroing of the reserved pages at load.
 * A table that is too small (BWAMEM_HUGETLB_MIN_BYTES), or cannot be mapped or
 * faulted in, is left unmapped, and the caller allocates it as usual: its
 * contents, and so the output, are the same either way. One [M::load_index]
 * line reports the outcome; the tag is fixed, not __func__, since the docs quote
 * it. `mode` is ON, or one of the test seams in bwamem_hugetlb_mode_t. */
static void fmi_map_occ_table_huge(bwamem_hugetlb_mode_t mode, size_t cp_occ_bytes,
                                   int nthreads, bwamem_hugetlb_buf_t *cp)
{
    /* err: 0 mapped (or prefault failed), -1 too small, else the map errno. */
    int err = 0;
    bwamem_hugetlb_buf_t buf = {NULL, 0};
    if (mode == BWAMEM_HUGETLB_FORCE_FAIL) {
        err = ECANCELED;
    } else if (mode == BWAMEM_HUGETLB_TEST_PLAIN) {
        err = bwamem_hugetlb_map_plain_for_test(cp_occ_bytes, &buf);
    } else if (mode == BWAMEM_HUGETLB_TEST_PREFAULT_FAIL) {
        err = bwamem_hugetlb_map_protected_for_test(cp_occ_bytes, &buf);
    } else if (mode != BWAMEM_HUGETLB_ON_ANY_SIZE && cp_occ_bytes <= BWAMEM_HUGETLB_MIN_BYTES) {
        err = -1;
    } else {
        err = bwamem_hugetlb_map(cp_occ_bytes, &buf);
    }
    /* Mapping reserves the pages; faulting them in is what costs time. The
     * plain test mapping is not pre-faulted: that would commit and zero every
     * page of it on normal pages. */
    if (mode != BWAMEM_HUGETLB_TEST_PLAIN) bwamem_hugetlb_prefault(&buf, nthreads);
    *cp = buf;
    const double gib = (double)cp_occ_bytes / (1024.0 * 1024.0 * 1024.0);
    const size_t pages = bwamem_hugetlb_round_up(cp_occ_bytes) >> 30;
    if (err == ENOSYS) {
        fprintf(stderr, "[M::load_index] --huge-pages: 1 GB pages are supported only on "
                "Linux; using default pages for the index\n");
    } else if (buf.base != NULL) {
        fprintf(stderr, "[M::load_index] --huge-pages: occurrence table (%.2f GiB) on "
                "%zu x 1 GB pages\n", gib, buf.map_bytes >> 30);
    } else if (err == -1) {
        fprintf(stderr, "[M::load_index] --huge-pages: occurrence table (%.2f GiB) is too "
                "small for 1 GB pages (%zu MiB or less); using default pages for it\n",
                gib, BWAMEM_HUGETLB_MIN_BYTES >> 20);
    } else if (err == ENOMEM) {
        fprintf(stderr, "[M::load_index] --huge-pages: could not map the occurrence table "
                "(%.2f GiB) on %zu x 1 GB pages (%s: the host's 1 GB pool is missing or "
                "too small, see /sys/kernel/mm/hugepages/hugepages-1048576kB; or a hugetlb "
                "cgroup reservation limit, or a process limit such as RLIMIT_AS or "
                "vm.max_map_count, was reached); using default pages for it\n",
                gib, pages, strerror(err));
    } else if (err == EINVAL) {
        fprintf(stderr, "[M::load_index] --huge-pages: could not map the occurrence table "
                "(%.2f GiB) on 1 GB pages (%s: this kernel or CPU has no 1 GB huge page "
                "size, see /sys/kernel/mm/hugepages/hugepages-1048576kB); using default "
                "pages for it\n", gib, strerror(err));
    } else if (err != 0) {
        fprintf(stderr, "[M::load_index] --huge-pages: could not map the occurrence table "
                "(%.2f GiB) on 1 GB pages (%s); using default pages for it\n",
                gib, strerror(err));
    } else {
        fprintf(stderr, "[M::load_index] --huge-pages: could not fault in the 1 GB pages "
                "for the occurrence table (%.2f GiB; needs Linux 5.14+ for "
                "MADV_POPULATE_WRITE, or a hugetlb cgroup usage limit was reached); "
                "using default pages for it\n", gib);
    }
}

FMI_search::FMI_search(const char *fname, bool quiet)
{
    if (!quiet) fprintf(stderr, "* Entering FMI_search\n");
    fmi_build_path(file_name, sizeof(file_name), fname, "");
    reference_seq_len = 0;
    sentinel_index = 0;
    sa_compx = SA_COMPX;
    sa_compx_mask = SA_COMPX_MASK;
    sa_ls_word = NULL;
    sa_hi = NULL;
    sa_hi_log2 = 0;
    sa_hi_mask = 1;
    cp_compact = false;   /* the caller picks the layout (set_compact_occ, set_low_memory) */
    cp_pair = false;
    cp_occ = NULL;
    cp_planes = NULL;
    tsa_want = false;
    tsa_on = false;
    tsa_shm = false;
    tsa_vmin = 0;
    for (int c = 0; c < 7; c++) tsa_vmin_all[c] = 0;
    sa_tag_floor_cache = -1;
    tsa_rank_dir = NULL;
    tsa_val = NULL;
    tsa_n = 0;
    tsa_n_pairs = 0;
    cp_wide = false;
    cp_span_shift = 32;
    cp_n_spans = 0;
    cp_base = NULL;
    cp_empty_row = -1;
    cp_sent_after = 0;
    cp_sent_len = 0;
    shm_base = NULL;
    shm_len = 0;
    cp_occ_huge = bwamem_hugetlb_buf_t{NULL, 0};
    seed_jump = NULL;
    seed_jump_shm = false;
    seed_jump_staged = false;
    seed_jump_pmd = -1;
    seed_jump_copy_workers = 0;
    seed_jump_depth = 0;
    cp_prefer_staged = false;
    cp_layout_requested = false;

    /* one_hot_mask_array is now a file-scope compile-time constant table (see
     * FMI_search.h); nothing to allocate or initialize here. */
}

FMI_search::~FMI_search()
{
    /* When attached from shm, cp_occ/sa_hi/sa_ls_word alias mmap'd pages
     * owned by the shm segment, so we don't _mm_free them. We do unmap the
     * mapping itself — leaving it would leak VA in long-lived processes that
     * construct and destroy FMI_search repeatedly. */
    if (shm_base != NULL) {
        bwa_shm_detach(shm_base, shm_len);
        shm_base = NULL;
        shm_len  = 0;
    } else {
        if (sa_hi) _mm_free(sa_hi);
        if (sa_ls_word) _mm_free(sa_ls_word);
        if (cp_occ_huge.base != NULL) bwamem_hugetlb_unmap(&cp_occ_huge);
        else if (cp_occ)              _mm_free(cp_occ);
        else if (cp_planes)           _mm_free(cp_planes);
    }
    if (!tsa_shm) {
        if (tsa_rank_dir) _mm_free(tsa_rank_dir);
        if (tsa_val) _mm_free(tsa_val);
    }
    free(cp_base);   /* compact layout only; process-private on both paths (copied out of an attached segment) */
    /* Process-private unless it aliases the (now unmapped) segment. */
    if (seed_jump && !seed_jump_shm) _mm_free(seed_jump);
}

/* Drop every pointer load_index_from_shm aliased into the segment, and the
 * mapping itself, without unmapping or freeing any of it: the destructor then
 * releases only process-private memory (cp_base). Keep it in step with the
 * destructor and load_index_from_shm. */
void FMI_search::release_shm_view()
{
    seed_jump = NULL;
    seed_jump_shm = false;
    seed_jump_staged = false;
    seed_jump_pmd = -1;
    seed_jump_copy_workers = 0;
    seed_jump_depth = 0;
    cp_occ = NULL;
    cp_planes = NULL;
    sa_hi = NULL;
    sa_ls_word = NULL;
    tsa_rank_dir = NULL;
    tsa_val = NULL;
    shm_base = NULL;
    shm_len = 0;
}

int64_t FMI_search::cp_occ_bytes_for(int64_t ref_seq_len) {
    return ((ref_seq_len >> CP_SHIFT) + 1) * (int64_t)sizeof(CP_OCC);
}

int64_t FMI_search::sa_count_for(int64_t ref_seq_len, int64_t sa_compx) {
    return (ref_seq_len >> sa_compx) + 1;
}

int64_t FMI_search::cp_planes_bytes_for(int64_t ref_seq_len) {
    return ((ref_seq_len >> CP_SHIFT) + 1) * (int64_t)sizeof(CP_OCC_PLANES);
}

int64_t FMI_search::cp_occ_size_bytes() const {
    if (!cp_compact) return cp_occ_bytes_for(reference_seq_len);
    /* The paired layout holds whole 128-row pairs (load_index): an odd number of the
     * file's records gets one more, zeroed, record. */
    const int64_t n_rec = cp_pair ? 2 * tsa_pairs_for(reference_seq_len) : (reference_seq_len >> CP_SHIFT) + 1;
    return n_rec * (int64_t)sizeof(CP_OCC_PLANES);
}

/* An opt-in layout switch read from `var`: on only for a value starting with '1'. A
 * value that starts with neither '0' nor '1' ("yes", "false") is reported, once per
 * variable (`warned`), as `[W::<func>]`, and ignored, so a typo cannot silently pick a
 * layout. *set: the value starts with '0' or '1', so it chose a layout. */
static bool layout_opt_in_env(const char *func, const char *var, bool *set, std::atomic<bool> &warned)
{
    const char *e = getenv(var);
    if (set != NULL) *set = e != NULL && (e[0] == '0' || e[0] == '1');
    if (e != NULL && e[0] != '\0' && e[0] != '0' && e[0] != '1') {
        if (!warned.exchange(true))
            fprintf(stderr, "[W::%s] ignoring %s=\"%s\" (not 0 or 1)\n", func, var, e);
        return false;
    }
    return e != NULL && e[0] == '1';
}

bool FMI_search::low_memory_env(bool *set)
{
    static std::atomic<bool> warned{false};
    return layout_opt_in_env(__func__, "BWA3_LOW_MEMORY", set, warned);
}

bool FMI_search::compact_occ_env(bool *set)
{
    static std::atomic<bool> warned{false};
    return layout_opt_in_env(__func__, "BWA3_COMPACT_OCC", set, warned);
}

void FMI_search::set_compact_occ(bool on)
{
    /* Every driver picks its layout's table from cp_compact on each call, so
     * flipping it on a loaded index would read the other layout's NULL table. */
    xassert(cp_occ == NULL && cp_planes == NULL && shm_base == NULL,
            "set_compact_occ called after load_index");
    /* The layout flags form one state (load_index checks it): the paired counts and the
     * text-sampled SA exist only on the compact layout, so turning it off clears them. */
    cp_compact = on;
    if (!on) { cp_pair = false; tsa_want = false; }
}

void FMI_search::set_low_memory(bool on)
{
    /* set_compact_occ's rule: the drivers pick the paired form and the
     * text-sampled resolver from cp_pair and tsa_on on each call. */
    xassert(cp_occ == NULL && cp_planes == NULL && shm_base == NULL,
            "set_low_memory called after load_index");
    cp_compact = on || cp_compact;
    cp_pair = on;
    tsa_want = on;
}

void FMI_search::set_paired_counts(bool on)
{
    xassert(cp_occ == NULL && cp_planes == NULL && shm_base == NULL,
            "set_paired_counts called after load_index");
    /* the paired counts are a form of the compact layout; the text-sampled SA needs them */
    if (on) cp_compact = true;
    else    tsa_want = false;
    cp_pair = on;
}

void FMI_search::set_staged_layout(unsigned cp_layout)
{
    /* nothing is loaded yet: the setters' checks hold */
    set_low_memory(cp_layout == BWA_SHM_CP_LAYOUT_LOWMEM);
    set_compact_occ(cp_layout != BWA_SHM_CP_LAYOUT_DEFAULT);
}

unsigned FMI_search::cp_layout_wanted() const
{
    return tsa_want ? BWA_SHM_CP_LAYOUT_LOWMEM
         : cp_compact ? BWA_SHM_CP_LAYOUT_COMPACT : BWA_SHM_CP_LAYOUT_DEFAULT;
}

void FMI_search::prefer_staged_layout(bool requested)
{
    cp_prefer_staged = true;
    cp_layout_requested = requested;
}

/* ---- the compact layout's file-to-memory checkpoint transform -------------- */
static int  g_cp_span_shift_test = 0;      /* 0: the default (32) */
static bool g_cp_force_wide_test = false;

void FMI_search::set_cp_layout_for_test(int span_shift, bool force_wide)
{
    /* below CP_SHIFT the span-to-block shift goes negative; above 32 a span's
     * counts no longer fit 32 bits */
    xassert(span_shift == 0 || cp_span_shift_ok(span_shift),
            "set_cp_layout_for_test: span_shift out of range");
    g_cp_span_shift_test = span_shift;
    g_cp_force_wide_test = force_wide;
}

static int cp_span_shift_default() { return g_cp_span_shift_test > 0 ? g_cp_span_shift_test : 32; }

bool FMI_search::cp_is_wide(const int64_t raw_count[5])
{
    if (g_cp_force_wide_test) return true;
    for (int b = 0; b < 4; b++)
        if (raw_count[b + 1] - raw_count[b] >= ((int64_t)1 << 32)) return true;
    return false;
}

FMI_search::CpCompactForm FMI_search::cp_compact_form(const int64_t raw_count[5])
{
    return CpCompactForm{ cp_span_shift_default(), cp_is_wide(raw_count), false };
}

bool FMI_search::cp_layout_pair_mid(unsigned cp_layout)
{
    return cp_layout == BWA_SHM_CP_LAYOUT_LOWMEM;
}

/* The conversion of the n file records of src (block first + i at src[i]) into dst, serially;
 * cp_load_worker runs it on each slice it reads. Nonzero if a record is not one-hot, a count
 * does not fit, or a record's counts are not the running totals: a record's count of base c is
 * the c's in the rows before its block, so it must equal the previous record's count plus the
 * popcount of that record's one-hot word for c. run[] carries that expected count from record
 * to record (and from slice to slice); with *run_set false the first record only sets it, and
 * the caller checks that record against the one before it. Rows below ref_seq_len with no base
 * (in a valid index only the sentinel's) are counted into *n_empty, the last one seen kept in
 * *empty_row: the planes read such a row as A, so a corrupt record that clears a row's bit
 * would otherwise load as a silent A. */
static int cp_convert_range(const CP_OCC *src, int64_t first, int64_t n, CP_OCC_PLANES *dst,
                            const int64_t (*base)[4], int blk_shift, bool wide, int64_t ref_seq_len,
                            int64_t *n_empty, int64_t *empty_row, uint64_t run[4], bool *run_set,
                            bool pair_mid)
{
    int bad = 0;
    for (int64_t i = 0; i < n; ++i) {
        const CP_OCC &r = src[i];
        const uint64_t *oh = r.one_hot_bwt_str;
        /* the running totals, in uint64_t so a corrupt count cannot overflow them */
        if (*run_set)
            for (int c = 0; c < 4; c++) bad |= (uint64_t)r.cp_count[c] != run[c];
        for (int c = 0; c < 4; c++) run[c] = (uint64_t)r.cp_count[c] + (uint64_t)__builtin_popcountll(oh[c]);
        *run_set = true;
        /* one base per row: no two planes share a bit */
        bad |= ((oh[0] & (oh[1] | oh[2] | oh[3])) | (oh[1] & (oh[2] | oh[3])) | (oh[2] & oh[3])) != 0;
        /* rows with no base, among the block's rows below ref_seq_len (bit 63 - j is row j) */
        const int64_t row0 = (first + i) << CP_SHIFT;
        const int64_t live = ref_seq_len - row0 >= CP_BLOCK_SIZE ? CP_BLOCK_SIZE : ref_seq_len - row0;
        const uint64_t live_mask = live >= CP_BLOCK_SIZE ? ~0ULL : live <= 0 ? 0 : ~0ULL << (CP_BLOCK_SIZE - live);
        const uint64_t none = ~(oh[0] | oh[1] | oh[2] | oh[3]) & live_mask;
        if (__builtin_expect(none != 0, 0)) {
            *n_empty += __builtin_popcountll(none);
            *empty_row = row0 + __builtin_clzll(none);
        }
        CP_OCC_PLANES &d = dst[i];
        d.hi = oh[2] | oh[3];
        d.lo = oh[1] | oh[3];
        const int64_t *bs = wide ? base[(first + i) >> blk_shift] : NULL;
        for (int c = 0; c < 4; c++) {
            /* Range-check the file's values before subtracting: a corrupt record could make the
             * difference overflow. With both in [0, INT64_MAX] and cnt >= b it cannot. */
            const int64_t cnt = r.cp_count[c], b = wide ? bs[c] : 0;
            const bool ok = cnt >= 0 && b >= 0 && cnt >= b && cnt - b <= (int64_t)UINT32_MAX;
            bad |= !ok;
            d.cp_count[c] = ok ? (uint32_t)(cnt - b) : 0;
        }
        /* The paired layout's middle counts (FMI_search::cp_mid_mask): a pair's first
         * record (an even block) holds the counts at row 64, its start counts plus its
         * own rows as the planes read them (the sentinel and the padding as A). Narrow
         * only: mod 2^32, as the paired counts are read. */
        if (pair_mid && ((first + i) & 1) == 0) {
            int64_t t, g, cc;
            FMI_search::cp_plane_counts(d, ~0ULL, t, g, cc);
            d.cp_count[0] += (uint32_t)(CP_BLOCK_SIZE - t - g - cc);
            d.cp_count[1] += (uint32_t)cc;
            d.cp_count[2] += (uint32_t)g;
            d.cp_count[3] += (uint32_t)t;
        }
    }
    return bad;
}

namespace {
/* One worker of cp_load_from_file: records [lo, hi), read through its own
 * descriptor in 1 MiB slices into a private buffer and converted in place. A
 * worker that cannot allocate its buffer or read a slice stops there and
 * leaves the diagnostic in io_err (empty otherwise) for cp_load_from_file to
 * return: a stager must survive it to roll its stage back. */
struct CpLoadJob {
    int fd; off_t rec0_off; int64_t lo, hi, ref_seq_len;
    CP_OCC_PLANES *dst; const int64_t (*base)[4]; int span_shift; bool wide; bool pair_mid; int bad;
    int64_t n_empty, empty_row;
    /* first: the counts of record lo; run: the counts record hi must have
     * (record hi - 1's plus its popcounts). cp_load_from_file checks each
     * worker's first against the previous worker's run. */
    uint64_t first[4], run[4];
    char io_err[256];
};
void *cp_load_worker(void *arg)
{
    CpLoadJob *j = static_cast<CpLoadJob *>(arg);
    const int64_t slice = 16384;   /* records: 1 MiB of the file */
    CP_OCC *buf = (CP_OCC *)malloc((size_t)slice * sizeof(CP_OCC));
    if (buf == NULL) {
        snprintf(j->io_err, sizeof j->io_err, "ERROR: out of memory: checkpoint read buffer\n");
        return NULL;
    }
    bool run_set = false;
    for (int64_t lo = j->lo; lo < j->hi; lo += slice) {
        const int64_t n = (j->hi - lo < slice) ? j->hi - lo : slice;
        PreadChunk c{ j->fd, (char *)buf, (size_t)n * sizeof(CP_OCC),
                      j->rec0_off + (off_t)lo * (off_t)sizeof(CP_OCC) };
        if (!pread_chunk_read(&c, j->io_err, sizeof j->io_err)) break;
        /* buf holds the records of blocks lo .. lo + n */
        if (lo == j->lo)
            for (int b = 0; b < 4; b++) j->first[b] = (uint64_t)buf[0].cp_count[b];
        j->bad |= cp_convert_range(buf, lo, n, j->dst + lo, j->base, j->span_shift - CP_SHIFT, j->wide,
                                   j->ref_seq_len, &j->n_empty, &j->empty_row, j->run, &run_set,
                                   j->pair_mid);
    }
    free(buf);
    return NULL;
}
}  // namespace

bool FMI_search::cp_load_from_file(int shared_fd, const char *path, off_t rec0_off, int64_t n,
                                   int64_t ref_seq_len, const int64_t raw_count[5], CP_OCC_PLANES *dst,
                                   const int64_t (*base)[4], int span_shift, bool wide,
                                   int nthreads, int64_t *empty_row, char *io_err, size_t io_err_len,
                                   bool pair_mid)
{
    *empty_row = -1;
    if (io_err != NULL && io_err_len > 0) io_err[0] = '\0';
    if (n <= 0) return true;
    const int T = fmi_pread_worker_count((size_t)n * sizeof(CP_OCC), nthreads);
    std::vector<CpLoadJob> jobs((size_t)T);
    const int64_t per = n / T, rem = n % T;
    int64_t at = 0;
    for (int i = 0; i < T; i++) {
        const int64_t len = per + (i < rem ? 1 : 0);
        jobs[i] = CpLoadJob{ -1, rec0_off, at, at + len, ref_seq_len, dst, base, span_shift, wide,
                             pair_mid, 0, 0, -1,
                             {0, 0, 0, 0}, {0, 0, 0, 0}, {0} };
        at += len;
    }
    run_fd_workers(__func__, shared_fd, path, jobs, cp_load_worker);
    /* A worker that failed to allocate or read left part of dst unconverted:
     * report the first such failure, before any check reads that part. */
    for (const CpLoadJob &j : jobs) {
        if (j.io_err[0] == '\0') continue;
        if (io_err == NULL || io_err_len == 0) err_fatal_quick_stderr(NULL, "%s", j.io_err);
        snprintf(io_err, io_err_len, "%s", j.io_err);
        return false;
    }
    int bad = 0;
    int64_t n_empty = 0;
    for (size_t i = 0; i < jobs.size(); i++) {
        const CpLoadJob &j = jobs[i];
        bad |= j.bad;
        n_empty += j.n_empty;
        if (j.n_empty) *empty_row = j.empty_row;
        /* the running totals across workers: the first record counts no rows
         * before it, and each other worker's first record continues the
         * previous worker's last (every worker has at least one record: T <= n) */
        for (int b = 0; b < 4; b++)
            bad |= j.first[b] != (i == 0 ? 0 : jobs[i - 1].run[b]);
    }
    /* The last record has no successor to check it, so its counts plus its
     * popcounts must be the reference's base totals: the raw C[] array's steps
     * (validated cumulative, in [0, ref_seq_len - 1]), and for T the rows left
     * after A, C and G and the one sentinel. */
    for (int b = 0; b < 4; b++) {
        const int64_t total = b < 3 ? raw_count[b + 1] - raw_count[b] : ref_seq_len - 1 - raw_count[3];
        bad |= jobs.back().run[b] != (uint64_t)total;
    }
    /* exactly one row below ref_seq_len has no base: the sentinel (checked
     * against sentinel_index once it is read) */
    return bad == 0 && n_empty == 1;
}

int64_t (*FMI_search::cp_read_span_bases(int fd, const char *path, int64_t ref_seq_len,
                                         int span_shift, int64_t *n_spans,
                                         char *io_err, size_t io_err_len))[4]
{
    const int64_t ns = (ref_seq_len >> span_shift) + 1;
    int64_t (*base)[4] = (int64_t (*)[4])calloc((size_t)ns, sizeof *base);
    if (base == NULL) {
        snprintf(io_err, io_err_len, "ERROR: out of memory: checkpoint span bases\n");
        return NULL;
    }
    for (int64_t sp = 0; sp < ns; sp++) {
        const int64_t blk = sp << (span_shift - CP_SHIFT);
        /* the record's cp_count[4] leads it; pread_chunk_read retries EINTR and short reads */
        PreadChunk c{ fd, (char *)base[sp], sizeof base[sp],
                      (off_t)FMI_BWT2BIT_HDR_BYTES + (off_t)blk * (off_t)sizeof(CP_OCC) };
        if (!pread_chunk_read(&c, io_err, io_err_len)) {
            free(base);
            return NULL;
        }
    }
    *n_spans = ns;
    return base;
}

bool FMI_search::cp_convert_records(int fd, const char *path, off_t rec0_off, int64_t n,
                                    int64_t ref_seq_len, const int64_t raw_count[5],
                                    CpCompactForm form, CP_OCC_PLANES *dst,
                                    int64_t (**base)[4], int64_t *n_spans, int nthreads,
                                    int64_t *empty_row, char *io_err, size_t io_err_len)
{
    io_err[0] = '\0';
    *empty_row = -1;
    *n_spans = 0;
    /* span bases are read only when the counts are span-relative */
    *base = form.wide ? cp_read_span_bases(fd, path, ref_seq_len, form.span_shift, n_spans,
                                           io_err, io_err_len) : NULL;
    if (form.wide && *base == NULL) return false;   /* io_err says why */
    /* The middle counts are summed mod 2^32, exact only on narrow counts: load_index
     * and the --low-memory stager refuse a wide index before converting. */
    xassert(!(form.pair_mid && form.wide), "paired middle counts need a narrow index");
    if (cp_load_from_file(fd, path, rec0_off, n, ref_seq_len, raw_count, dst, *base, form.span_shift,
                          form.wide, nthreads, empty_row, io_err, io_err_len, form.pair_mid))
        return true;
    free(*base);
    *base = NULL;
    *n_spans = 0;
    return false;
}

bool FMI_search::cp_compact_convert(int fd, const char *path, int64_t ref_seq_len,
                                    const int64_t raw_count[5], int64_t sentinel_index,
                                    CpCompactForm form,
                                    CP_OCC_PLANES *dst, int64_t (**base)[4], int64_t *n_spans,
                                    int nthreads, char *io_err, size_t io_err_len)
{
    *base = NULL;
    *n_spans = 0;
    io_err[0] = '\0';
    if (!cp_span_shift_ok(form.span_shift)) return false;
    int64_t empty_row = -1;
    if (!cp_convert_records(fd, path, (off_t)FMI_BWT2BIT_HDR_BYTES, (ref_seq_len >> CP_SHIFT) + 1,
                            ref_seq_len, raw_count, form, dst, base, n_spans, nthreads, &empty_row,
                            io_err, io_err_len))
        return false;
    if (cp_sentinel_row_ok(empty_row, sentinel_index)) return true;
    free(*base);
    *base = NULL;
    *n_spans = 0;
    return false;
}

int64_t FMI_search::sa_sample_count() const {
    return sa_count_for(reference_seq_len, sa_compx);
}

bool FMI_search::shm_scalars_ok(const uint8_t *scalars, int64_t sizes[3],
                                char *why, size_t why_len)
{
    int64_t ref_len, cnt[5], sentinel, compx;
    memcpy(&ref_len,  scalars,                       sizeof(int64_t));
    memcpy(cnt,       scalars + sizeof(int64_t),     sizeof(int64_t) * 5);
    memcpy(&sentinel, scalars + sizeof(int64_t) * 6, sizeof(int64_t));
    memcpy(&compx,    scalars + sizeof(int64_t) * 7, sizeof(int64_t));
    char scratch[160];
    if (why == NULL) { why = scratch; why_len = sizeof(scratch); }

    /* Validate scalars before reference_seq_len is used in the section sizes.
     * Bounds match the disk path's asserts in load_index() and the writer-side
     * checks in bwa_shm_compute(). A corrupt segment would otherwise drive
     * negative or overflowing section sizes. */
    if (ref_len <= 0 || ref_len > 0x7fffffffffLL) {
        snprintf(why, why_len, "reference_seq_len=%lld out of bounds", (long long)ref_len);
        return false;
    }
    /* count[] is +1-adjusted by bwa_shm_compute; range [1, ref_seq_len] (the
     * raw counts leave out the one sentinel, so the largest is ref_seq_len - 1),
     * and as the cumulative C[] array it must be non-decreasing. These bounds
     * follow from load_index()'s raw checks in [0, ref_seq_len - 1] and its
     * uniform +1 adjustment: a count[i] == 0 drives smem.k out of cp_occ on
     * the first backwardExt; one
     * of ref_seq_len + 1 lets an interval start at that row, whose occurrence
     * block (cp_occ[(ref_seq_len + 1) >> CP_SHIFT]) is one past the table when
     * ref_seq_len % 64 == 63 (the seed jump table extends even zero-width
     * intervals); and a non-monotone pair yields a negative smem.s (interval
     * width) during seed extraction. So a corrupt segment must fail closed
     * rather than attach with an invalid C array. */
    for (int i = 0; i < 5; ++i) {
        if (cnt[i] < 1 || cnt[i] > ref_len) {
            snprintf(why, why_len, "count[%d]=%lld out of bounds (ref_seq_len=%lld)",
                     i, (long long)cnt[i], (long long)ref_len);
            return false;
        }
        if (i > 0 && cnt[i] < cnt[i - 1]) {
            snprintf(why, why_len,
                     "count[%d]=%lld < count[%d]=%lld (not monotonically non-decreasing)",
                     i, (long long)cnt[i], i - 1, (long long)cnt[i - 1]);
            return false;
        }
    }
    /* every row but the sentinel's holds a base: the last count is ref_seq_len
     * (raw ref_seq_len - 1, +1), as load_index() requires of the disk count[] */
    if (cnt[4] != ref_len) {
        snprintf(why, why_len, "count[4]=%lld != ref_seq_len=%lld", (long long)cnt[4], (long long)ref_len);
        return false;
    }
    if (sentinel < 0 || sentinel >= ref_len) {
        snprintf(why, why_len, "sentinel_index=%lld out of bounds (ref_seq_len=%lld)",
                 (long long)sentinel, (long long)ref_len);
        return false;
    }
    /* [0,6]: same range the -u CLI validates and write_fm_index_streaming
     * enforces (the sample period 1<<sa_compx must divide CP_BLOCK_SIZE=64). */
    if (compx < 0 || compx > 6) {
        snprintf(why, why_len, "sa_compx=%lld out of bounds", (long long)compx);
        return false;
    }
    sizes[0] = cp_occ_bytes_for(ref_len);
    sizes[1] = sa_hi_bytes_for(ref_len, compx);
    sizes[2] = sa_count_for(ref_len, compx) * (int64_t)sizeof(uint32_t);
    return true;
}

/* ===== Seed jump table (see FMI_search.h, seed_jump) =====
 *
 * Used by the bwtSeed walks (bsd_plan_jump) and the SMEM forward walks
 * (ls_init_slot, ls_advance_forward_table), so despite its name
 * BWA3_BWTSEED_JUMP also sets the table for the first- and second-pass SMEM
 * walks.
 * Depth: BWA3_BWTSEED_JUMP (0 = no table, so every walk steps from its first
 * base as before; 2..kSeedJumpDepthMax = the table's depth), default
 * seed_jump_default_depth(reference_seq_len). Unset or empty silently means the default, as for
 * the other integer knobs; any other value is reported and the default used. An internal tuning knob: output is byte-identical
 * at every value. At depth D the table holds (4^(D+1) - 4) / 3 entries of 16
 * bytes: 1.4 MB at 8, 22.4 MB at 10, 89.5 MB at 11, 358 MB at 12. */
static_assert(FMI_search::kSeedJumpDepthMax <= 16, "seed_jump_pack packs at most 16 bases");
/* The default depth D is the largest in [2, kSeedJumpDepthMax] whose level has
 * at least SEED_JUMP_ROWS_PER_STRING BWT rows per string (8 * 4^D <=
 * reference_seq_len), or 2 when no level qualifies (fewer than 128 rows). Measured occupancy of that level (strings with s > 0):
 * hg38 99.8% at 12 (12), chr21 92% at 11 (11; 70% at 12), E. coli 93% at 10
 * (10; 70% at 11), phiX 99% at 5 (5; 84% at 6). A deeper level, mostly empty
 * strings, would cost 4x the table and its build for few walks. */
#define SEED_JUMP_ROWS_PER_STRING 8

int32_t FMI_search::seed_jump_default_depth(int64_t reference_seq_len)
{
    int32_t d = 2;
    while (d < kSeedJumpDepthMax
           && ((int64_t)SEED_JUMP_ROWS_PER_STRING << (2 * (d + 1))) <= reference_seq_len)
        d++;
    return d;
}
/* Levels 1..SEED_JUMP_PREFIX are built serially; deeper levels are built per
 * subtree of a SEED_JUMP_PREFIX-base prefix (64 of them), one subtree at a time
 * per worker, so no level needs a barrier. */
#define SEED_JUMP_PREFIX        3
/* Parents ahead whose two cp_occ blocks a builder prefetches. */
#define SEED_JUMP_PF            16

/* BWA3_BWTSEED_JUMP's depth, or dflt when it is unset, empty or invalid (said
 * on stderr unless quiet). */
static int seed_jump_env_depth(int dflt, bool quiet = false)
{
    const char *e = getenv("BWA3_BWTSEED_JUMP");
    if (e == NULL || *e == '\0') return dflt;
    /* Digits only: strtol alone would also take leading space and a sign. */
    char *end = NULL;
    errno = 0;
    long v = strtol(e, &end, 10);
    if (*e < '0' || *e > '9' || errno != 0 || end == e || *end != '\0'
        || v == 1 || v > FMI_search::kSeedJumpDepthMax) {
        if (!quiet)
            fprintf(stderr, "ERROR: BWA3_BWTSEED_JUMP=\"%s\" is not 0 or an integer in [2, %d]; "
                "ignoring it and using the default depth %d\n", e, (int)FMI_search::kSeedJumpDepthMax,
                dflt);
        return dflt;
    }
    return (int)v;
}

/* Level L's children of the level L - 1 strings [first, first + n): child c
 * of parent q is q * 4 + c, computed exactly as bsd_advance_step steps (swap
 * k <-> l, backwardExt with 3 - c, swap back). */
void FMI_search::seed_jump_children(int L, int64_t first, int64_t n)
{
    if (cp_compact) { if (cp_pair) seed_jump_children_t<2>(L, first, n); else seed_jump_children_t<1>(L, first, n); }
    else            seed_jump_children_t<0>(L, first, n);
}

template <int PL>
void FMI_search::seed_jump_children_t(int L, int64_t first, int64_t n)
{
    const SeedJumpEntry *par = seed_jump + seed_jump_level_off(L - 1) + first;
    SeedJumpEntry *ch = seed_jump + seed_jump_level_off(L) + first * 4;
    for (int64_t i = 0; i < n; i++) {
#ifdef ENABLE_PREFETCH
        if (i + SEED_JUMP_PF < n) {
            const SeedJumpEntry &q = par[i + SEED_JUMP_PF];
            _mm_prefetch(cp_line<PL>(q.l()), _MM_HINT_T0);
            _mm_prefetch(cp_line<PL>(q.l() + q.s()), _MM_HINT_T0);
        }
#endif
        SmemIntv smem_;
        memset(&smem_, 0, sizeof(smem_));
        smem_.k = par[i].l();
        smem_.l = par[i].k();
        smem_.s = par[i].s();
        /* All four before any store, so the compiler can share the two
         * blocks' loads and popcounts among them (a store to ch[] may alias
         * cp_occ). */
        SmemIntv r[4];
        for (int c = 0; c < 4; c++) r[c] = backwardExt_t<PL>(smem_, (uint8_t)(3 - c));
        for (int c = 0; c < 4; c++) ch[i * 4 + c].set(r[c].l, r[c].k, r[c].s);
    }
}

namespace {
struct SeedJumpBuild {
    FMI_search          *fmi;
    std::atomic<int64_t> next;
    int64_t              n_prefix;
};
}  // namespace

void *FMI_search::seed_jump_worker(void *arg)
{
    SeedJumpBuild *b = (SeedJumpBuild *)arg;
    for (;;) {
        const int64_t p = b->next.fetch_add(1, std::memory_order_relaxed);
        if (p >= b->n_prefix) break;
        /* Every level below prefix p, level by level. */
        for (int L = SEED_JUMP_PREFIX + 1; L <= b->fmi->seed_jump_depth; L++) {
            const int64_t n = (int64_t)1 << (2 * (L - 1 - SEED_JUMP_PREFIX));
            b->fmi->seed_jump_children(L, p * n, n);
        }
    }
    return NULL;
}

int FMI_search::seed_jump_depth_wanted(int64_t ref_seq_len)
{
    return seed_jump_env_depth(seed_jump_default_depth(ref_seq_len));
}

bool FMI_search::seed_jump_env_disabled()
{
    return seed_jump_env_depth(2, /*quiet=*/true) < 2;
}

const void *FMI_search::seed_jump_table_for_test(int *depth, bool *from_shm, bool *staged, int *pmd,
                                                 int *copy_workers) const
{
    *depth = seed_jump_depth;
    *from_shm = seed_jump_shm;
    if (staged != NULL) *staged = seed_jump_staged;
    if (pmd != NULL) *pmd = seed_jump_pmd;
    if (copy_workers != NULL) *copy_workers = seed_jump_copy_workers;
    return seed_jump;
}

int64_t FMI_search::seed_jump_shm_section_bytes(int D)
{
    return (int64_t)sizeof(bwa_shm_seed_jump_meta_t)
         + seed_jump_level_off(D + 1) * (int64_t)sizeof(SeedJumpEntry);
}

/* Drop the current table. */
void FMI_search::seed_jump_release()
{
    if (seed_jump != NULL && !seed_jump_shm) _mm_free(seed_jump);
    seed_jump = NULL;
    seed_jump_shm = false;
    seed_jump_staged = false;
    seed_jump_pmd = -1;
    seed_jump_copy_workers = 0;
    seed_jump_depth = 0;
}

void FMI_search::build_seed_jump_table(int n_threads)
{
    build_seed_jump_table_at(seed_jump_depth_wanted(reference_seq_len), n_threads);
}

void FMI_search::build_seed_jump_table_at(int D, int n_threads)
{
    seed_jump_release();
    if (D < 2) return;
    /* An entry packs k, l and s in 40 bits each (SeedJumpEntry). All three are
     * at most reference_seq_len + 1, and load_index and the shm attach refuse
     * reference_seq_len > 0x7fffffffff (2^39 - 1) before the table is built,
     * so they fit; this restates that bound where the packing relies on it. */
    xassert(reference_seq_len > 0 && reference_seq_len <= 0x7fffffffffLL,
            "seed jump table: reference_seq_len out of range for 40-bit entries");

    const int64_t total = seed_jump_level_off(D + 1);
    const size_t bytes = (size_t)total * sizeof(SeedJumpEntry);
    seed_jump = (SeedJumpEntry *)_mm_malloc(bytes, 64);
    if (seed_jump == NULL) {
        /* The table only saves steps, so run without it rather than fail. */
        fprintf(stderr, "ERROR: could not allocate the %.1f MB seed jump table "
                "(BWA3_BWTSEED_JUMP depth %d); seeding without it\n", bytes / 1e6, D);
        return;
    }
    bwamem_madv_hugepage(seed_jump, bytes);
    seed_jump_fill(D, n_threads);
}

/* Levels 1..D into seed_jump (allocated for depth D), on n_threads threads.
 * Sets seed_jump_depth. */
void FMI_search::seed_jump_fill(int D, int n_threads)
{
    seed_jump_depth = D;

    for (int a = 0; a < 4; a++) {   // bsd_init_slot's 1-base interval
        seed_jump[a].set(count[a], count[3 - a], count[a + 1] - count[a]);
    }
    const int P = D < SEED_JUMP_PREFIX ? D : SEED_JUMP_PREFIX;
    for (int L = 2; L <= P; L++)
        seed_jump_children(L, 0, (int64_t)1 << (2 * (L - 1)));
    if (D == P) return;

    SeedJumpBuild b;
    b.fmi = this;
    b.next.store(0, std::memory_order_relaxed);
    b.n_prefix = (int64_t)1 << (2 * P);
    int nt = n_threads > 0 ? n_threads : 1;
    if (nt > b.n_prefix) nt = (int)b.n_prefix;
    std::vector<pthread_t> tids((size_t)nt);
    std::vector<bool>      spawned((size_t)nt, false);
    /* A failed spawn only makes the build less parallel: the main thread's
     * loop takes every prefix no worker took. */
    for (int i = 1; i < nt; i++)
        spawned[i] = pthread_create(&tids[i], NULL, seed_jump_worker, &b) == 0;
    seed_jump_worker(&b);
    for (int i = 1; i < nt; i++)
        if (spawned[i]) pthread_join(tids[i], NULL);
}

int FMI_search::shm_fill_seed_jump(uint8_t *base, size_t len, int D, int n_threads)
{
    uint64_t off = 0, sz = 0;
    if (D < 2 || D > kSeedJumpDepthMax
        || bwa_shm_section_find(base, BWA_SHM_SEC_SEED_JUMP, &off, &sz) != 0
        || (int64_t)sz != seed_jump_shm_section_bytes(D) || off % BWA_SHM_SEED_JUMP_ALIGN != 0) {
        fprintf(stderr, "[W::%s] no seed jump table section of depth %d to fill; runs "
                "attached to this segment build their own\n", __func__, D);
        /* A section that is there but cannot be filled is marked finished without
         * a table, so the segment is complete (segment_state: a tag of 0 is a stage
         * still filling it, or a dead one; a misaligned section counts as none). */
        if (bwa_shm_section_find(base, BWA_SHM_SEC_SEED_JUMP, &off, &sz) == 0
            && sz >= sizeof(bwa_shm_seed_jump_meta_t) && off % BWA_SHM_SEED_JUMP_ALIGN == 0)
            __atomic_store_n(&((bwa_shm_seed_jump_meta_t *)(base + off))->tag,
                             BWA_SHM_SEED_JUMP_ABSENT, __ATOMIC_RELEASE);
        return -1;
    }
    bwa_shm_seed_jump_meta_t *meta = (bwa_shm_seed_jump_meta_t *)(base + off);
    const double t0 = realtime();
    /* A view of the segment, as an attached run's: the walks read its
     * checkpoints and counts, and it writes only the section's entries. The
     * stager owns base (a /dev/shm or System V mapping, or
     * bwa_shm_pack_from_disk's heap buffer) and releases it on every path; the
     * view only borrows it. So the view drops its borrowed pointers on every
     * way out of this block, an exception from the fill included, before
     * ~FMI_search runs: the destructor then frees only the view's own memory
     * (cp_base) and never detaches the stager's buffer. */
    {
        FMI_search fmi("", /*quiet=*/true);
        struct ViewRelease {
            FMI_search &view;
            ~ViewRelease() { view.release_shm_view(); }
        } view_release{fmi};
        /* the segment's own layout (default, compact or low-memory): the
         * intervals do not depend on it */
        fmi.set_staged_layout(bwa_shm_segment_layout(base));
        fmi.load_index_from_shm(base, len, len, /*quiet=*/true, /*recoverable_oom=*/true);
        fmi.seed_jump = (SeedJumpEntry *)(base + off + sizeof(bwa_shm_seed_jump_meta_t));
        fmi.seed_jump_shm = true;
        fmi.seed_jump_fill(D, n_threads > 0 ? n_threads : 1);
        meta->reference_seq_len = fmi.reference_seq_len;
    }
    meta->depth = D;
    meta->entry_bytes = (int64_t)sizeof(SeedJumpEntry);
    meta->n_entries = seed_jump_level_off(D + 1);
    __atomic_store_n(&meta->tag, BWA_SHM_SEED_JUMP_TAG, __ATOMIC_RELEASE);
    fprintf(stderr, "[M::%s] seed jump table: depth %d, %.1f MB, built in %.2f s (%d thread%s)\n",
            __func__, D, (double)sz / 1e6, realtime() - t0, n_threads > 1 ? n_threads : 1,
            n_threads > 1 ? "s" : "");
    return 0;
}

/* Use the attached segment's SEED_JUMP table when it is filled, of this
 * release's entry layout, built against this segment's scalars and at least as
 * deep as this run wants (its first levels are then exactly the shallower
 * table: a level's offset does not depend on the depth). Otherwise false, and
 * load_index builds a private table. When the levels this run reads are on
 * huge pages the walks read the section in place; when any of them is on 4 KB
 * pages (a huge=never /dev/shm, or a segment only partly on huge pages), or
 * when that cannot be told, those levels are copied, on n_threads, into a
 * private buffer advised for huge pages: the table's random lookups on 4 KB
 * pages cost the walks more CPU than the copy saves on a run of any length. */
bool FMI_search::attach_seed_jump_from_shm(int D, int n_threads, int *pmd)
{
    uint64_t off = 0, sz = 0;
    if (D < 2 || shm_base == NULL
        || bwa_shm_section_find(shm_base, BWA_SHM_SEC_SEED_JUMP, &off, &sz) != 0
        || sz < sizeof(bwa_shm_seed_jump_meta_t) || off % BWA_SHM_SEED_JUMP_ALIGN != 0)
        return false;
    const bwa_shm_seed_jump_meta_t *meta = (const bwa_shm_seed_jump_meta_t *)(shm_base + off);
    const uint64_t tag = __atomic_load_n(&meta->tag, __ATOMIC_ACQUIRE);
    if (tag == 0)
        fprintf(stderr, "[M::load_index] the shm segment's seed jump table is not filled yet (its "
                "stage is still building it, or was interrupted: `bwa-mem3 shm` then reclaims and "
                "restages it); building a private table\n");
    /* depth is range-checked before it is used in any size: seed_jump_level_off
     * and seed_jump_shm_section_bytes take depths up to kSeedJumpDepthMax + 1 */
    if (tag != BWA_SHM_SEED_JUMP_TAG
        || meta->entry_bytes != (int64_t)sizeof(SeedJumpEntry)
        || meta->depth < D || meta->depth > kSeedJumpDepthMax
        || meta->n_entries != seed_jump_level_off(meta->depth + 1)
        || (int64_t)sz != seed_jump_shm_section_bytes((int)meta->depth)
        || meta->reference_seq_len != reference_seq_len)
        return false;
    seed_jump_release();
    const SeedJumpEntry *staged = (const SeedJumpEntry *)(shm_base + off + sizeof(bwa_shm_seed_jump_meta_t));
    /* The levels this run reads: the range whose pages decide in place or copied */
    const size_t bytes = (size_t)seed_jump_level_off(D + 1) * sizeof(SeedJumpEntry);
    /* The verdict covers that range of the segment, not its whole mapping (a
     * segment partly on huge pages may hold the table on small ones); see
     * bwa_shm_range_pmd_mapped. */
    const int verdict = bwa_shm_range_pmd_mapped(shm_base, shm_len, staged, bytes);
    if (verdict == 1) {
        seed_jump = const_cast<SeedJumpEntry *>(staged);   /* read only: seed_jump_shm */
        seed_jump_shm = true;
    } else {
        SeedJumpEntry *own = (SeedJumpEntry *)_mm_malloc(bytes, 64);
        if (own == NULL) return false;   /* load_index then builds (and reports) its own */
        bwamem_madv_hugepage(own, bytes);
        /* 2 MB pieces: each huge page of the buffer is faulted by one thread. */
        const size_t chunk = (size_t)2 << 20;
        const uint8_t *src = (const uint8_t *)staged;
        uint8_t *dst = (uint8_t *)own;
        const int64_t n_chunks = (int64_t)((bytes + chunk - 1) / chunk);
        const int workers = parallel_chunks(n_threads, n_chunks, [&](int64_t ci) {
            const size_t at = (size_t)ci * chunk;
            memcpy(dst + at, src + at, std::min(chunk, bytes - at));
        });
        seed_jump = own;
        seed_jump_copy_workers = workers;
        seed_jump_shm = false;
    }
    seed_jump_staged = true;
    seed_jump_pmd = verdict;
    seed_jump_depth = D;
    *pmd = verdict;
    return true;
}

void FMI_search::load_index_from_shm(uint8_t *base, size_t len, size_t map_len, bool quiet,
                                     bool recoverable_oom)
{
    if (base == NULL) {
        fprintf(stderr, "ERROR! load_index_from_shm called with NULL base\n");
        exit(EXIT_FAILURE);
    }
    sa_tag_floor_cache = -1;   /* compat_tag_floor: a new index */
    /* The layout is chosen before the attach (set_compact_occ, set_low_memory;
     * load_index sets the segment's when it prefers the staged one), never
     * switched here. */
    const unsigned seg_layout = bwa_shm_segment_layout(base);
    if (seg_layout != cp_layout_wanted()) {
        fprintf(stderr, "ERROR! load_index_from_shm: the segment holds the %s checkpoint layout "
                "and this index was set to the %s one (set_compact_occ, set_low_memory)\n",
                bwa_shm_cp_layout_name(seg_layout),
                bwa_shm_cp_layout_name(cp_layout_wanted()));
        exit(EXIT_FAILURE);
    }
    const bool seg_tsa = seg_layout == BWA_SHM_CP_LAYOUT_LOWMEM;
    /* the stager converted the counts with pair_mid = cp_layout_pair_mid(seg_layout):
     * a paired reader of start counts, or the reverse, would be off at every row */
    if (cp_pair != cp_layout_pair_mid(seg_layout)) {
        fprintf(stderr, "ERROR! load_index_from_shm: the segment's %s counts do not match this "
                "index's %s ones (set_paired_counts)\n", cp_layout_pair_mid(seg_layout) ? "paired" : "unpaired",
                cp_pair ? "paired" : "unpaired");
        exit(EXIT_FAILURE);
    }
    uint64_t off = 0, sz = 0;

    if (bwa_shm_section_find(base, BWA_SHM_SEC_FMI_SCALARS, &off, &sz) != 0
        || sz != BWA_SHM_FMI_SCALARS_BYTES) {
        fprintf(stderr, "ERROR! shm segment missing or malformed FMI_SCALARS\n");
        exit(EXIT_FAILURE);
    }
    /* Bounds-check the scalars before anything below uses them; bwa_shm's
     * probe of a 1 GB stage applies the same check (shm_scalars_ok). */
    int64_t sizes[3];
    char why[160];
    if (!shm_scalars_ok(base + off, sizes, why, sizeof(why))) {
        fprintf(stderr, "ERROR! shm FMI_SCALARS: %s\n", why);
        exit(EXIT_FAILURE);
    }
    memcpy(&reference_seq_len, base + off,                                    sizeof(int64_t));
    memcpy(count,              base + off + sizeof(int64_t),                  sizeof(int64_t) * 5);
    memcpy(&sentinel_index,    base + off + sizeof(int64_t) * 6,              sizeof(int64_t));
    /* sa_compx: the SA sample-rate shift the staged index was built with.
     * IMPORTANT FIX: this used to stay at the constructor's compile-time
     * default (SA_COMPX) because nothing here overrode it, so a non-default
     * `-u`-built index attached via shm was mis-sized (sa_sample_count() and
     * every sa_hi/sa_ls_word index below used the wrong shift). Reading
     * it from the packed scalars (see BWA_SHM_FMI_SCALARS_BYTES / the PACK
     * side in bwa_shm.cpp) makes shm-attach agree with the disk loader's
     * tail-detected rate. */
    memcpy(&sa_compx,          base + off + sizeof(int64_t) * 7,              sizeof(int64_t));

    /* Only compute the mask once sa_compx is known to be in [0,6]; shifting by
     * an out-of-range value (e.g. a corrupt -1 or 64) would be UB. */
    sa_compx_mask = (1LL << sa_compx) - 1;
    set_sa_hi_geometry();

    /* The FM-index section checks below are written out again in bwa_shm.cpp's
     * fmi_sections_ok (the probe of a 1 GB stage, `shm -l` and a restage): change
     * both together. shm_stage_test case 13b checks that they agree. */
    if (!cp_compact) {
        if (bwa_shm_section_find(base, BWA_SHM_SEC_FMI_CP_OCC, &off, &sz) != 0
            || (int64_t)sz != sizes[0] || off % alignof(CP_OCC) != 0) {
            fprintf(stderr, "ERROR! shm segment missing, misaligned or mis-sized FMI_CP_OCC\n");
            exit(EXIT_FAILURE);
        }
        cp_occ = (CP_OCC *)(base + off);
    } else {
        /* The compact layout: the converted records, their count form and,
         * when the counts are wide, the span bases (copied: process-private,
         * freed by the destructor; NULL otherwise, as after a disk load). */
        if (bwa_shm_section_find(base, BWA_SHM_SEC_FMI_CP_LAYOUT, &off, &sz) != 0
            || sz != BWA_SHM_FMI_CP_LAYOUT_BYTES) {
            fprintf(stderr, "ERROR! shm segment missing or malformed FMI_CP_LAYOUT\n");
            exit(EXIT_FAILURE);
        }
        int64_t lay[2];
        memcpy(lay, base + off, sizeof lay);
        if (!cp_span_shift_ok(lay[0]) || (lay[1] != 0 && lay[1] != 1)) {
            fprintf(stderr, "ERROR! shm FMI_CP_LAYOUT: span_shift=%lld wide=%lld out of bounds\n",
                    (long long)lay[0], (long long)lay[1]);
            exit(EXIT_FAILURE);
        }
        cp_span_shift = (int)lay[0];
        cp_wide       = lay[1] != 0;
        cp_n_spans    = cp_wide ? (reference_seq_len >> cp_span_shift) + 1 : 0;
        if (bwa_shm_section_find(base, BWA_SHM_SEC_FMI_CP_BASE, &off, &sz) != 0
            || sz != (uint64_t)cp_n_spans * sizeof cp_base[0]) {
            fprintf(stderr, "ERROR! shm segment missing or mis-sized FMI_CP_BASE\n");
            exit(EXIT_FAILURE);
        }
        if (cp_wide) {
            cp_base = (int64_t (*)[4])malloc((size_t)sz);
            if (cp_base == NULL && recoverable_oom) throw std::bad_alloc();
            xassert(cp_base != NULL, "out of memory: checkpoint span bases");
            memcpy(cp_base, base + off, (size_t)sz);
        }
        if (seg_tsa && cp_wide) {
            fprintf(stderr, "ERROR! shm FMI_CP_LAYOUT: span-relative counts in a low-memory segment\n");
            exit(EXIT_FAILURE);
        }
        /* 32-byte aligned: two records per cache line, as the disk load's; the
         * low-memory layout holds whole 128-row pairs, each pair a 64-byte line
         * (cp_pair0). */
        const int64_t planes_bytes = seg_tsa ? 2 * tsa_pairs_for(reference_seq_len) * (int64_t)sizeof(CP_OCC_PLANES)
                                             : cp_occ_size_bytes();
        const uint64_t planes_align = seg_tsa ? 2 * sizeof(CP_OCC_PLANES) : sizeof(CP_OCC_PLANES);
        /* cp_pair0 masks the absolute address, so the low-memory planes must start on a
         * 64-byte boundary of memory, not only of the segment */
        if (bwa_shm_section_find(base, BWA_SHM_SEC_FMI_CP_PLANES, &off, &sz) != 0
            || (int64_t)sz != planes_bytes || off % planes_align != 0
            || (uintptr_t)(base + off) % planes_align != 0) {
            fprintf(stderr, "ERROR! shm segment missing, misaligned or mis-sized FMI_CP_PLANES\n");
            exit(EXIT_FAILURE);
        }
        cp_planes = (CP_OCC_PLANES *)(base + off);
    }

    if (seg_tsa) {
        /* The text-sampled SA in place of the row samples (aliasing the segment). */
        tsa_n_pairs = tsa_pairs_for(reference_seq_len);
        /* one marked row per value 0, 16, 32, ... below reference_seq_len */
        tsa_n = ((reference_seq_len - 1) >> TSA_SHIFT) + 1;
        if (bwa_shm_section_find(base, BWA_SHM_SEC_FMI_TSA_RANK, &off, &sz) != 0
            || sz != (uint64_t)tsa_n_pairs * sizeof(uint32_t)) {
            fprintf(stderr, "ERROR! shm segment missing or mis-sized FMI_TSA_RANK\n");
            exit(EXIT_FAILURE);
        }
        tsa_rank_dir = (uint32_t *)(base + off);
        if (bwa_shm_section_find(base, BWA_SHM_SEC_FMI_TSA_VAL, &off, &sz) != 0
            || sz != (uint64_t)tsa_n * sizeof(uint32_t)) {
            fprintf(stderr, "ERROR! shm segment missing or mis-sized FMI_TSA_VAL\n");
            exit(EXIT_FAILURE);
        }
        tsa_val = (uint32_t *)(base + off);
        if (bwa_shm_section_find(base, BWA_SHM_SEC_FMI_TSA_META, &off, &sz) != 0 || sz != sizeof tsa_vmin_all) {
            fprintf(stderr, "ERROR! shm segment missing or mis-sized FMI_TSA_META\n");
            exit(EXIT_FAILURE);
        }
        memcpy(tsa_vmin_all, base + off, sizeof tsa_vmin_all);
        for (int c = 0; c < 7; c++)
            if (tsa_vmin_all[c] < 0 || tsa_vmin_all[c] >= reference_seq_len) {
                fprintf(stderr, "ERROR! shm FMI_TSA_META: a least sampled value is out of bounds\n");
                exit(EXIT_FAILURE);
            }
        tsa_vmin = tsa_vmin_all[sa_compx];
        sa_tag_floor_cache = -1;   /* compat_tag_floor reads tsa_vmin */
        tsa_shm = true;
        tsa_on = true;
        tsa_check_sentinel();
    } else {
    if (bwa_shm_section_find(base, BWA_SHM_SEC_FMI_SA_MS, &off, &sz) != 0
        || (int64_t)sz != sizes[1] || off % alignof(uint64_t) != 0) {
        fprintf(stderr, "ERROR! shm segment missing, misaligned or mis-sized FMI_SA_MS "
                        "(staged by an older bwa-mem3? run `bwa-mem3 shm -d` and stage again)\n");
        exit(EXIT_FAILURE);
    }
    sa_hi = (uint64_t *)(base + off);

    if (bwa_shm_section_find(base, BWA_SHM_SEC_FMI_SA_LS, &off, &sz) != 0
        || (int64_t)sz != sizes[2] || off % alignof(uint32_t) != 0) {
        fprintf(stderr, "ERROR! shm segment missing, misaligned or mis-sized FMI_SA_LS\n");
        exit(EXIT_FAILURE);
    }
    sa_ls_word = (uint32_t *)(base + off);
    }

    shm_base = base;
    shm_len  = map_len;   /* what the destructor unmaps */
    set_cp_sentinel();

    if (!quiet)
    fprintf(stderr, "* FMI attached from shm: ref_seq_len=%ld sentinel_index=%ld%s\n",
            (long)reference_seq_len, (long)sentinel_index,
            seg_tsa ? " (compact checkpoint layout, text-sampled SA)" :
            cp_compact ? " (compact checkpoint layout)" : "");
}

bool FMI_search::densify_sa_into(const CP_OCC *cp_occ_src, const int64_t count_src[5],
                                 int64_t ref_seq_len, int64_t sentinel_idx,
                                 const int8_t *src_ms, const uint32_t *src_ls,
                                 int64_t src_compx,
                                 int8_t *dst_ms, uint64_t *dst_hi, uint32_t *dst_ls,
                                 int64_t dst_compx, int n_threads)
{
    /* Stride validity: the resolver reads a sample at (row >> sa_compx), so a
     * denser destination (smaller shift) is required for this to add samples,
     * and both shifts must be in the writer-enforced [0,6] range (the sample
     * period 1<<compx must divide CP_BLOCK_SIZE=64). */
    if (!(dst_compx >= 0 && dst_compx < src_compx && src_compx <= 6)) {
        fprintf(stderr,
            "ERROR! densify_sa_into: invalid strides (dst=%lld src=%lld)\n",
            (long long)dst_compx, (long long)src_compx);
        exit(EXIT_FAILURE);
    }

    /* This borrows the object's own index-state members (cp_occ/sa_*) and clears
     * them before return, so it must only be called on a fresh FMI_search that
     * owns no loaded buffers -- otherwise those buffers would leak. Both current
     * callers (bwa_shm_pack_into, main_resa) pass a freshly-constructed object;
     * guard the precondition so a future caller on a loaded index fails loudly. */
    xassert(cp_occ == NULL && sa_hi == NULL && sa_ls_word == NULL,
            "densify_sa_into called on an FMI_search with loaded index buffers");

    /* Validate count_src (the +1-adjusted cumulative C[]) before it drives the
     * LF-walk: get_sa_entry_compressed() computes sp = count[b] + occ and indexes
     * cp_occ[sp >> CP_SHIFT] with no bound check, so a non-monotonic or
     * out-of-range C[] would read past cp_occ. The shm and re-sa callers both
     * range-check on their own, but only re-sa checks monotonicity, so guard it
     * here at the shared chokepoint. Valid adjusted range is [1, ref_seq_len]
     * (see shm_scalars_ok: a row of ref_seq_len + 1 can have no occurrence block). */
    for (int i = 0; i < 5; ++i) {
        if (count_src[i] < 1 || count_src[i] > ref_seq_len ||
            (i > 0 && count_src[i] < count_src[i - 1])) {
            fprintf(stderr,
                "ERROR! densify_sa_into: invalid count[] (non-monotonic or out of "
                "[1, %lld])\n", (long long)ref_seq_len);
            exit(EXIT_FAILURE);
        }
    }

    /* Borrow the source index state so get_sa_entry_compressed() resolves any
     * BWT row against the SOURCE samples (its walk terminates on the source
     * mask). The borrowed buffers are the caller's (bwa_shm_pack_into's cp_occ_src
     * is the stager's segment), and the caller alone releases them. So the guard
     * drops them, and frees the one owned temporary (sa_hi), on every way out of
     * this function, an exception from sa_hi_pack included, before ~FMI_search
     * could free them. */
    struct ViewRelease {
        FMI_search &view;
        ~ViewRelease() { view.cp_occ = NULL; free(view.sa_hi); view.sa_hi = NULL; view.sa_ls_word = NULL; }
    } view_release{*this};

    reference_seq_len = ref_seq_len;
    sentinel_index    = sentinel_idx;
    memcpy(count, count_src, sizeof(int64_t) * 5);
    cp_compact    = false;   /* cp_occ_src is the file's layout */
    cp_occ        = const_cast<CP_OCC *>(cp_occ_src);
    sa_ls_word    = const_cast<uint32_t *>(src_ls);
    sa_compx      = src_compx;
    sa_compx_mask = (1LL << src_compx) - 1;
    /* The resolver reads the packed high parts: pack the source bytes into a temporary
     * (1/8 of the source byte array at 1 bit per sample). */
    set_sa_hi_geometry();
    const int64_t src_count = (ref_seq_len >> src_compx) + 1;
    const int64_t src_words = sa_hi_words(src_count, sa_hi_log2);
    sa_hi = (uint64_t *)malloc((size_t)src_words * sizeof(uint64_t));
    if (sa_hi == NULL) {
        fprintf(stderr, "ERROR! densify_sa_into: out of memory packing %lld source SA samples\n",
                (long long)src_count);
        return false;
    }
    if (!sa_hi_pack(src_ms, 0, src_count, sa_hi_log2, sa_hi, n_threads)) {
        fprintf(stderr, "ERROR! densify_sa_into: a source SA sample high part does not fit in "
                        "%d bit(s) (corrupt or mismatched .bwt.2bit.64?)\n", 1 << sa_hi_log2);
        return false;
    }

    const int64_t src_mask = (1LL << src_compx) - 1;
    const int64_t dst_count = (ref_seq_len >> dst_compx) + 1;
    const int T = (n_threads > 1) ? n_threads : 1;

    /* For each destination sample slot j, its BWT row is row = j << dst_compx.
     * If that row is already a SOURCE-sampled row (row & src_mask == 0), copy
     * the stored value verbatim — the source and destination tables must agree
     * bit-for-bit on shared rows. Otherwise recover it by the resolver's own
     * LF-walk against the source stride.
     *
     * The loop runs over packed words of the destination: iteration w fills
     * samples [w * per_word, (w + 1) * per_word), so a packed dst_hi word is
     * built in a register and stored once, with no byte temporary.
     *
     * Parallel-safe: each iteration reads only shared, immutable index state
     * (cp_occ / count / sa_hi / sa_ls_word / masks via get_sa_entry_compressed)
     * and writes disjoint dst_ms[j]/dst_ls[j] slots and its own dst_hi[w] word —
     * no shared mutable state, so no locking. schedule(dynamic) balances the
     * uneven per-row walk lengths (already-sampled rows are O(1); added rows walk
     * up to 2^src_compx-1 LF steps); a chunk is about 4096 samples at any width.
     * Output is independent of thread count and scheduling. */
    const int64_t per_word = 64 >> sa_hi_log2;
    const int64_t n_words  = sa_hi_words(dst_count, sa_hi_log2);
    const int64_t w_chunk  = 4096 / per_word;
    const int     hi_shift = sa_hi_log2;
    const uint64_t hi_mask = sa_hi_mask;
    int bad = 0;
#ifdef _OPENMP
    #pragma omp parallel for num_threads(T) schedule(dynamic, w_chunk) reduction(|:bad)
#else
    (void)T;
    (void)w_chunk;
#endif
    for (int64_t w = 0; w < n_words; ++w) {
        const int64_t j0 = w * per_word;
        const int64_t j1 = (j0 + per_word < dst_count) ? j0 + per_word : dst_count;
        uint64_t word = 0;
        for (int64_t j = j0; j < j1; ++j) {
            const int64_t row = j << dst_compx;
            int64_t v;
            if ((row & src_mask) == 0) {
                const int64_t s = row >> src_compx;
                v = ((int64_t)src_ms[s] << 32) + (int64_t)src_ls[s];
            } else {
                v = get_sa_entry_compressed(row, /*tid=*/0);
            }
            const uint64_t hi = (uint64_t)(v >> 32) & 0xff;
            if (dst_ms != NULL) dst_ms[j] = (int8_t)hi;
            bad |= (hi & ~hi_mask) != 0;
            word |= (hi & hi_mask) << ((j - j0) << hi_shift);
            dst_ls[j] = (uint32_t)(v & 0xffffffffULL);
        }
        if (dst_hi != NULL) dst_hi[w] = word;
    }
    if (dst_hi != NULL && bad) {
        fprintf(stderr, "ERROR! densify_sa_into: a densified SA sample high part does not fit in "
                        "%d bit(s) (corrupt or mismatched .bwt.2bit.64?)\n", 1 << sa_hi_log2);
        return false;
    }

    /* view_release drops the borrowed pointers (they alias the caller's shm
     * buffer and heap temporaries) and frees sa_hi, so ~FMI_search() frees
     * none of them. */
    return true;
}

int FMI_search::build_index(bool emit_unpacked_ref, int sa_compx) {

    char *prefix = file_name;

    // Read only the small header, before building the doubled reference.
    char ann_path[PATH_MAX];
    fmi_build_path(ann_path, sizeof(ann_path), prefix, ".ann");
    int64_t l_pac = 0;
    int32_t n_seqs = 0;
    uint32_t seed = 0;
    if (!bns_read_ann_header(ann_path, &l_pac, &n_seqs, &seed)) return 1;
    if (l_pac <= 0 || l_pac > (0x7fffffffffLL - 1) / 2) {
        fprintf(stderr, "ERROR: reference length in %s is out of bounds\n", ann_path);
        return 1;
    }
    int64_t pac_len = 2 * l_pac;

    LibsaisBuildOpts opts = libsais_build_opts_from_env();
    opts.emit_unpacked_ref = emit_unpacked_ref;
    opts.sa_compx          = sa_compx;
    return libsais_build_fm_index(prefix, pac_len, opts);
}

/* The compact load's one message for a corrupt checkpoint record, whichever
 * check finds it (cp_load_from_file, or a base-less row that is not the
 * sentinel's). */
static const char kCpCorruptMsg[] =
    "FMI index: a checkpoint is not one-hot or out of range, or its counts are not "
    "the running totals (corrupt .bwt.2bit.64?)";

void FMI_search::load_index(bool load_pac, int n_threads, bool build_seed_jump,
                            bwamem_hugetlb_mode_t huge_pages)
{
    /* the setters keep these; a layout state outside them would size or fill the
     * wrong table */
    xassert((!cp_pair || cp_compact) && (!tsa_want || cp_pair),
            "load_index: the paired counts or the text-sampled SA without the compact layout");
    sa_tag_floor_cache = -1;   /* compat_tag_floor: a new index */
    /* Try the staged shm segment first. On hit, both the FMI internals
     * (cp_occ / sa_*) and the BNS+PAC are attached as views into the
     * mapping; the segment lifetime belongs to the shm-loading process.
     * A segment holds one checkpoint layout (bwa_shm_segment_layout: default,
     * compact or low-memory). A caller that prefers the staged one (main_mem:
     * prefer_staged_layout) attaches any and takes its layout, through
     * set_compact_occ and set_low_memory; any other attaches only its own
     * layout (bwa_shm_attach declines another, and this loads from disk). The
     * paired counts alone (set_paired_counts, the tsa16 builder, which needs
     * the row samples) are no staged layout: that load always reads the disk. */
    LoadPhases phases;
    {
        size_t   shm_attach_len = 0, shm_map_len = 0;
        const bool paired_only = cp_pair && !tsa_want;
        uint8_t *shm_base_local = paired_only ? NULL :
            bwa_shm_attach(file_name, &shm_attach_len, &shm_map_len,
                           /*need_pac=*/load_pac,
                           cp_prefer_staged ? -1 : (int)cp_layout_wanted());
        phases.mark("shm_attach");
        if (shm_base_local != NULL) {
            const unsigned seg_layout = bwa_shm_segment_layout(shm_base_local);
            const unsigned want = cp_layout_wanted();
            if (seg_layout != want) {
                if (cp_layout_requested)
                    fprintf(stderr, "[W::load_index] the %s checkpoint layout was requested (%s), but the "
                            "index staged in shared memory holds the %s one, which this run uses "
                            "instead (alignment records are the same in all three for the same suffix-array "
                            "sampling: under --compat=bwa-mem2 a denser staged table can change coordinates); "
                            "to use the %s "
                            "layout, restage it: `bwa-mem3 shm -d` (drops every staged index), then the "
                            "`bwa-mem3 shm` command that staged it (keeping --meth and --huge-pages if "
                            "you used them) %s\n",
                            bwa_shm_cp_layout_name(want),
                            want == BWA_SHM_CP_LAYOUT_LOWMEM ? "--low-memory or BWA3_LOW_MEMORY=1"
                            : want == BWA_SHM_CP_LAYOUT_COMPACT ? "--compact-occ or BWA3_COMPACT_OCC=1"
                                                                : "BWA3_COMPACT_OCC=0 or BWA3_LOW_MEMORY=0",
                            bwa_shm_cp_layout_name(seg_layout), bwa_shm_cp_layout_name(want),
                            want == BWA_SHM_CP_LAYOUT_LOWMEM
                                ? "with --low-memory in place of any --compact-occ and without -u "
                                  "(shm refuses -u with --low-memory)"
                            : want == BWA_SHM_CP_LAYOUT_COMPACT
                                ? "with --compact-occ in place of any --low-memory and without -u "
                                  "(shm refuses -u with --compact-occ)"
                                : "without --compact-occ or --low-memory");
                else
                    fprintf(stderr, "[M::load_index] the index staged in shared memory holds the "
                            "%s checkpoint layout%s; using it\n", bwa_shm_cp_layout_name(seg_layout),
                            seg_layout == BWA_SHM_CP_LAYOUT_LOWMEM
                                ? " (staged with `bwa-mem3 shm --low-memory`)"
                            : seg_layout == BWA_SHM_CP_LAYOUT_COMPACT
                                ? " (staged with `bwa-mem3 shm --compact-occ`)" : "");
                set_staged_layout(seg_layout);   /* nothing is loaded yet */
            }
        }
        if (shm_base_local != NULL) {
            /* shm_map_len: the whole mapping, which can be longer than the
             * packed index it holds, is what the destructor unmaps. */
            load_index_from_shm(shm_base_local, shm_attach_len, shm_map_len);
            phases.mark("shm_fmi");
            /* D3 --meth seed segment is staged bns_only: no PAC section, and
             * idx->pac stays NULL (extension uses meth_orig_pac). */
            bwa_idx_load_ele_from_shm(shm_base_local, shm_attach_len, load_pac);
            if (!fmi_bwt_matches_ann("load_index", file_name, reference_seq_len, idx->bns->l_pac,
                                     /*from_shm=*/true))
                exit(EXIT_FAILURE);
            bns_build_pos2rid(idx->bns);
            phases.mark("shm_bns_pac");
            /* The segment's seed jump table when it holds one this run can
             * use (staged by `bwa-mem3 shm`, see attach_seed_jump_from_shm);
             * otherwise a private one, built as on the disk path. */
            bool jump_nt_overridden = false;
            const int jump_nt = index_load_threads(n_threads, &jump_nt_overridden);
            if (build_seed_jump) {
                const int jump_depth = seed_jump_depth_wanted(reference_seq_len);   /* parsed once */
                int pmd = -1;
                if (attach_seed_jump_from_shm(jump_depth, jump_nt, &pmd))
                    fprintf(stderr, "* seed jump table (depth %d) attached from shm (%s)\n", seed_jump_depth,
                            seed_jump_shm
                                ? "read in place: its range of the segment is on huge pages"
                            : pmd == 0
                                ? "copied to private memory: its range of the segment is not all on huge pages"
                                : "copied to private memory: its range of the segment is not known to be on "
                                  "huge pages");
                else
                    build_seed_jump_table_at(jump_depth, jump_nt);
            }
            /* no jump workers when the attach reads the staged table in place */
            const int jump_limit = build_seed_jump && seed_jump != NULL && !seed_jump_shm ? jump_nt : 0;
            report_load_threads(0, 0, jump_limit, jump_nt_overridden);
            phases.mark("jump_table");
            phases.report("shm", 0, 0, jump_limit);
            fprintf(stderr, "* FMI+BNS%s attached from shm; "
                    "skipping disk load.\n", load_pac ? "+PAC" : "");
            if (huge_pages != BWAMEM_HUGETLB_OFF)
                fprintf(stderr, "[M::load_index] --huge-pages: no effect on an index "
                        "attached from shared memory; its pages are the segment's "
                        "(an index staged with `bwa-mem3 shm --huge-pages` is on 1 GB "
                        "pages)\n");
            return;
        }
    }

    // Running total of index bytes allocated so far in this function.
    // Passed to assert_not_null_load so a failed allocation reports both the
    // attempted size and how much we'd already committed before failing.
    int64_t index_alloc = 0;

    // Worker count for the big-array reads below (read once, out of any loop).
    bool load_nt_overridden = false;
    const int load_nt = index_load_threads(n_threads, &load_nt_overridden);

    char *ref_file_name = file_name;
    //beCalls = 0;
    char cp_file_name[PATH_MAX];
    fmi_build_path(cp_file_name, sizeof(cp_file_name), ref_file_name, CP_FILENAME_SUFFIX);

    // Read the BWT and FM index of the reference sequence
    FILE *cpstream = NULL;
    cpstream = fopen(cp_file_name,"rb");
    if (cpstream == NULL)
    {
        const int open_errno = errno;
        fprintf(stderr, "ERROR! Unable to open the file: %s\n", cp_file_name);
        if (open_errno != ENOENT) {
            fprintf(stderr, "ERROR: %s\n", strerror(open_errno));
            exit(EXIT_FAILURE);
        }
        std::string seed_index = std::string(ref_file_name) + ".meth" + CP_FILENAME_SUFFIX;
        if (access(seed_index.c_str(), R_OK) == 0)
            fprintf(stderr, "This may be a --meth-only index: use mem --meth for methylation "
                            "alignment, or rebuild with index --meth --force (without "
                            "--meth-only) for ordinary alignment.\n");
        else if (!fmi_suggest_convert_index(ref_file_name))
            fprintf(stderr, "The index may be incomplete. Copy the complete index again or rebuild "
                            "from the original FASTA with `bwa-mem3 index --force` "
                            "(add --meth for a methylation index).\n");
        exit(EXIT_FAILURE);
    }
    else
    {
        fprintf(stderr, "* Index file found. Loading index from %s\n", cp_file_name);
    }

#if defined(__linux__)
    // Kick readahead for the whole index so the parallel preads below hit warm
    // pages on a cold cache (no-op benefit when already cached).
    posix_fadvise(fileno(cpstream), 0, 0, POSIX_FADV_WILLNEED);
#endif

    err_fread_noeof(&reference_seq_len, sizeof(int64_t), 1, cpstream);
    // Fail closed on a truncated/corrupt index, mirroring load_index_from_shm's
    // scalar bounds checks (a bad reference_seq_len/count[]/sentinel_index drives
    // smem.k past cp_occ on the first backwardExt -> wrong seeds, not a crash).
    // xassert survives an EXTRA_CXXFLAGS=-DNDEBUG opt-out build; a plain assert would not.
    // That bound (FMI_MAX_REF_SEQ_LEN) is also what lets an SMEM record keep k
    // in SMEM_K_BITS bits beside its rid (FMI_search.h).
    xassert(reference_seq_len > 0 && reference_seq_len <= FMI_MAX_REF_SEQ_LEN,
            "FMI index: reference_seq_len out of bounds (corrupt .bwt.2bit.64?)");

    fprintf(stderr, "* Reference seq len for bi-index = %lld\n", (long long)reference_seq_len);

    // Peek the trailing sa_compx field (if present) before sizing the SA
    // sample arrays below, via the shared detect_sa_compx() helper (see its
    // doc comment in FMI_search.h and implementation comment above for why
    // the tail-detection heuristic is safe). pread doesn't disturb
    // cpstream's buffered read position, so this doesn't affect the
    // sequential reads that follow.
    int64_t cp_file_size = 0;
    {
        struct stat st;
        /* A failed fstat() must not silently fall back to file_size=0: that
         * would make detect_sa_compx() treat a genuinely non-default-rate
         * index as legacy (rate 3), mis-sizing the SA-sample arrays below
         * and producing wrong seed coordinates with no diagnostic. Fail the
         * load instead -- consistent with the ftello/fseeko error handling
         * just above in fmi_pread_from_stream(). */
        if (fstat(fileno(cpstream), &st) != 0) {
            fprintf(stderr, "ERROR: fstat failed during index load: %s\n", strerror(errno));
            exit(EXIT_FAILURE);
        }
        sa_compx = detect_sa_compx(fileno(cpstream), (int64_t)st.st_size, reference_seq_len, SA_COMPX);
        sa_compx_mask = (1LL << sa_compx) - 1;
        if (!fmi_bwt_size_ok("load_index", cp_file_name, (int64_t)st.st_size, reference_seq_len, sa_compx, fileno(cpstream)))
            exit(EXIT_FAILURE);
        cp_file_size = (int64_t)st.st_size;
    }
    /* Refuse inconsistent lengths before allocating or reading the large arrays.
     * The header peek is shared with the builder; the full BNS parse stays later. */
    {
        char ann_path[PATH_MAX];
        fmi_build_path(ann_path, sizeof(ann_path), ref_file_name, ".ann");
        int64_t l_pac;
        int32_t n_seqs;
        uint32_t seed;
        if (!bns_read_ann_header(ann_path, &l_pac, &n_seqs, &seed) ||
            !fmi_bwt_matches_ann("load_index", ref_file_name, reference_seq_len, l_pac))
            exit(EXIT_FAILURE);
        if (load_pac) {
            char pac_path[PATH_MAX];
            bns_pac_path(pac_path, sizeof pac_path, ref_file_name);
            FILE *pac = fopen(pac_path, "rb");
            if (!pac) {
                fprintf(stderr, "ERROR: cannot open %s: %s\n", pac_path, strerror(errno));
                exit(EXIT_FAILURE);
            }
            const bool ok = bns_pac_fp_size_ok("load_index", pac_path, pac, l_pac);
            fclose(pac);
            if (!ok) exit(EXIT_FAILURE);
        }
    }

    phases.mark("open_header");
    // create checkpointed occ
    int64_t cp_occ_size = (reference_seq_len >> CP_SHIFT) + 1;
    cp_occ = NULL;
    cp_planes = NULL;

    err_fread_noeof(&count[0], sizeof(int64_t), 5, cpstream);
    // Validate the RAW on-disk count[] before anything reads it: the compact
    // layout's count width (cp_is_wide takes count[b + 1] - count[b], which a
    // corrupt count[] could overflow) and the +1 adjustment below. Doing the
    // bounds/monotonicity checks on the raw values (rather than after +1) is what
    // makes this overflow-safe: a corrupt count[ii] == INT64_MAX would trigger
    // signed-overflow UB in `count[ii] + 1` before any post-adjustment check
    // could fail closed. On disk count[] is the cumulative C[] array of the
    // reference, which counts every row but the one sentinel, so a valid raw
    // entry lies in [0, reference_seq_len - 1]; the shm producer
    // (bwa_shm_compute) applies the same +1 and load_index_from_shm then
    // validates the adjusted [1, ref_seq_len] range.
    for (int ii = 0; ii < 5; ii++) {
        // A raw count[ii] outside [0, ref_seq_len - 1] (e.g. a disk -1, or a
        // value reaching the reference length) drives smem.k out of cp_occ on
        // the first backwardExt once adjusted: an interval at row
        // ref_seq_len + 1 reads the occurrence block past the table's end.
        xassert(count[ii] >= 0 && count[ii] <= reference_seq_len - 1,
                "FMI index: count[] out of bounds (corrupt .bwt.2bit.64?)");
        // count[] is the cumulative C[] array, so it must be non-decreasing; a
        // non-monotone pair yields a negative smem.s (interval width) downstream.
        // The +1 is applied uniformly, so raw monotonicity == adjusted monotonicity.
        xassert(ii == 0 || count[ii] >= count[ii - 1],
                "FMI index: count[] not monotonically non-decreasing (corrupt .bwt.2bit.64?)");
    }
    // Every row but the sentinel's holds a base, so the last cumulative count is
    // exactly ref_seq_len - 1. A smaller one would pass the checks above yet
    // narrow T's interval (count[4] - count[3]) and silently drop T matches.
    xassert(count[4] == reference_seq_len - 1,
            "FMI index: count[4] != reference_seq_len - 1 (corrupt .bwt.2bit.64?)");
    // The compact layout holds 32-byte CP_OCC_PLANES records (half the file's),
    // converted from the file's records as they are read (below).
    // A paired allocation holds whole 128-row pairs (cp_pair0): the last pair's
    // second record, past the file's records when there is an odd number of them,
    // is zero (the text-sampled SA reads its marks there).
    int64_t cp_occ_bytes = cp_pair ? ((cp_occ_size + 1) & ~(int64_t)1) * (int64_t)sizeof(CP_OCC_PLANES)
                         : cp_occ_size * (cp_compact ? (int64_t)sizeof(CP_OCC_PLANES) : (int64_t)sizeof(CP_OCC));
    CpCompactForm cp_form = cp_compact_form(count);   /* read only when cp_compact */
    cp_form.pair_mid = cp_pair;   /* a stage takes cp_layout_pair_mid, checked at attach against cp_pair */
    if (cp_compact) {
        cp_span_shift = cp_form.span_shift;
        cp_wide = cp_form.wide;
    }
    if (cp_pair && cp_wide) {
        /* tsa16 and index --low-memory refuse such an index before loading (tsa_index_ok) */
        fprintf(stderr, "[E::load_index] --low-memory needs an index where no base occurs 2^32 times "
                "or more (%s); run without --low-memory (and without BWA3_LOW_MEMORY=1); %s\n", cp_file_name,
                wide_low_memory_advice(file_name, sa_compx).c_str());
        exit(EXIT_FAILURE);
    }
    #if SA_COMPRESSION
    /* --low-memory: check <prefix>.tsa16 against the index before the multi-GB reads, so a
     * missing or stale file fails at once; the checked descriptor is read after the
     * checkpoints (tsa_load), without opening or checking the file again. */
    int tsa_fd = -1;
    int64_t tsa_sent = -1, tsa_marked_n = 0;
    uint64_t tsa_payload = 0;
    if (tsa_want) {
        const char *why = NULL;
        /* pread_all: an EINTR or a short read is retried, not reported as corruption */
        xassert(pread_all(fileno(cpstream), &tsa_sent, sizeof tsa_sent,
                          (off_t)fmi_bwt2bit_layout(reference_seq_len, (int)sa_compx).off_sentinel) &&
                tsa_sent >= 0 && tsa_sent < reference_seq_len,
                "FMI index: sentinel_index out of bounds (corrupt .bwt.2bit.64?)");
        tsa_fd = tsa_open_checked(file_name, fileno(cpstream), cp_file_size, reference_seq_len, tsa_sent,
                                  &tsa_marked_n, &why, tsa_vmin_all, load_nt, &tsa_payload);
        if (tsa_fd < 0) tsa_fail("load_index", file_name, why);
    }
    #endif
    // A buffer on pre-faulted 1 GB pages needs no page faults while it is
    // filled, so the read is a plain copy out of the page cache and keeps
    // scaling past the default worker cap (index_load_threads): read it, and
    // fault its pages in, with every worker the run has. An explicit
    // BWA3_LOAD_THREADS (a valid one: a malformed value is ignored, as
    // index_load_threads says) still wins for both, so a filesystem or host
    // that wants fewer readers keeps its cap.
    const int huge_load_nt = load_nt_overridden ? load_nt
                                                : std::max(load_nt, std::min(n_threads, 64));
    if (huge_pages != BWAMEM_HUGETLB_OFF) {
        fmi_map_occ_table_huge(huge_pages, (size_t)cp_occ_bytes, huge_load_nt, &cp_occ_huge);
    }
    const int occurrence_nt = cp_occ_huge.base != NULL ? huge_load_nt : load_nt;
    if (cp_compact) {
        if (cp_occ_huge.base != NULL) {
            cp_planes = (CP_OCC_PLANES *)cp_occ_huge.base;
            index_alloc += cp_occ_bytes;
        } else {
            cp_planes = (CP_OCC_PLANES *)_mm_malloc(cp_occ_bytes, 64);
            index_alloc += cp_occ_bytes;
            assert_not_null_load(cp_planes, cp_occ_bytes, index_alloc);
            bwamem_madv_hugepage(cp_planes, cp_occ_bytes);
        }
        /* cp_pair0 finds a record's pair by masking its address to 64 bytes */
        xassert(!cp_pair || ((uintptr_t)cp_planes & 63) == 0, "load_index: paired checkpoints not 64-byte aligned");
        if (cp_pair && (cp_occ_size & 1)) memset(&cp_planes[cp_occ_size], 0, sizeof(CP_OCC_PLANES));
        // Each worker reads its own range of the file's records and converts
        // it, so the 64-byte records are never all resident and no thread
        // waits on another between read and convert.
        const off_t rec0 = ftello(cpstream);
        xassert(rec0 >= 0, "ftello failed during index load");
        char cp_io_err[256];
        const bool cp_ok = cp_convert_records(fileno(cpstream), cp_file_name, rec0, cp_occ_size,
                                              reference_seq_len, count, cp_form, cp_planes, &cp_base,
                                              &cp_n_spans, occurrence_nt, &cp_empty_row, cp_io_err,
                                              sizeof cp_io_err);
        /* an allocation or read failure is fatal here, as for every other part of the load */
        if (!cp_ok && cp_io_err[0] != '\0') err_fatal_quick_stderr(NULL, "%s", cp_io_err);
        xassert(cp_ok, kCpCorruptMsg);
        xassert(fseeko(cpstream, rec0 + (off_t)cp_occ_size * (off_t)sizeof(CP_OCC), SEEK_SET) == 0,
                "fseeko failed during index load");
    } else {
    if (cp_occ_huge.base != NULL) {
        cp_occ = (CP_OCC *)cp_occ_huge.base;
        index_alloc += cp_occ_bytes;
    } else {
        cp_occ = (CP_OCC *)_mm_malloc(cp_occ_bytes, 64);
        index_alloc += cp_occ_bytes;
        assert_not_null_load(cp_occ, cp_occ_bytes, index_alloc);
        bwamem_madv_hugepage(cp_occ, cp_occ_bytes);
    }

    fmi_pread_from_stream(cpstream, cp_file_name, cp_occ, (size_t)cp_occ_bytes, occurrence_nt);
    }
    phases.mark("cp_occ");
    int64_t ii = 0;
    for(ii = 0; ii < 5; ii++)// update read count structure
    {
        count[ii] = count[ii] + 1;
    }
    // The text-sampled SA (--low-memory, set_low_memory): its samples replace the row
    // samples, which are then neither allocated nor read. It needs sentinel_index
    // first (the file checks it), so that is read out of order here.
    bool tsa_loaded = false;
    #if SA_COMPRESSION
    if (tsa_want) {
        const off_t sent_off = (off_t)fmi_bwt2bit_layout(reference_seq_len, (int)sa_compx).off_sentinel;
        sentinel_index = tsa_sent;
        tsa_load(tsa_fd, tsa_marked_n, tsa_payload, load_nt);
        tsa_loaded = true;
        index_alloc += tsa_n * (int64_t)sizeof(uint32_t) + tsa_n_pairs * (int64_t)sizeof(uint32_t);
        xassert(fseeko(cpstream, sent_off, SEEK_SET) == 0, "fseeko failed during index load");
        phases.mark("tsa");
    }
    #endif
    if (!tsa_loaded) {
    // Suffix-array sample arrays: one entry per sampled row (every row when
    // the SA is not compressed).
    #if SA_COMPRESSION
    const int64_t sa_count = (reference_seq_len >> sa_compx) + 1;
    #else
    const int64_t sa_count = reference_seq_len;
    #endif
    const int64_t sa_ls_bytes = sa_count * (int64_t)sizeof(uint32_t);
    set_sa_hi_geometry();
    /* sa_count, not sa_hi_bytes_for(): the uncompressed (simulation) build keeps every row. */
    const int64_t sa_hi_bytes = sa_hi_words(sa_count, sa_hi_log2) * (int64_t)sizeof(uint64_t);
    sa_hi = (uint64_t *)_mm_malloc(sa_hi_bytes, 64);
    index_alloc += sa_hi_bytes;
    assert_not_null_load(sa_hi, sa_hi_bytes, index_alloc);
    sa_ls_word = (uint32_t *)_mm_malloc(sa_ls_bytes, 64);
    index_alloc += sa_ls_bytes;
    assert_not_null_load(sa_ls_word, sa_ls_bytes, index_alloc);
    bwamem_madv_hugepage(sa_hi, sa_hi_bytes);
    bwamem_madv_hugepage(sa_ls_word, sa_ls_bytes);
    {
        /* One byte per sample on disk, read and packed in parallel a small piece at a time,
         * so the byte array is never resident. The pack assigns every word, so the first
         * touch of sa_hi is here, after the huge-page hint above. */
        const off_t sa_off = ftello(cpstream);
        xassert(sa_off >= 0, "ftello failed during index load");
        const int rc = sa_hi_pread_pack(fileno(cpstream), cp_file_name, sa_off, sa_count,
                                        sa_hi_log2, sa_hi, load_nt);
        xassert(fseeko(cpstream, sa_off + (off_t)sa_count, SEEK_SET) == 0,
                "fseeko failed during index load");
        xassert(rc != SA_HI_READ_OOM, "out of memory: SA sample read buffer");
        xassert(rc != SA_HI_READ_RANGE,
                "FMI index: SA sample high part out of range (corrupt .bwt.2bit.64?)");
    }
    phases.mark("sa_hi_read_pack");
    fmi_pread_from_stream(cpstream, cp_file_name, sa_ls_word, (size_t)sa_ls_bytes, load_nt);
    phases.mark("sa_ls");
    }   /* !tsa_loaded */

    sentinel_index = -1;
    #if SA_COMPRESSION
    err_fread_noeof(&sentinel_index, sizeof(int64_t), 1, cpstream);
    xassert(sentinel_index >= 0 && sentinel_index < reference_seq_len,
            "FMI index: sentinel_index out of bounds (corrupt .bwt.2bit.64?)");
    fprintf(stderr, "* sentinel-index: %lld\n", (long long)sentinel_index);
    #endif
    set_cp_sentinel();
    fclose(cpstream);

    int64_t x;
    #if !SA_COMPRESSION
    for(x = 0; x < reference_seq_len; x++)
    {
        // fprintf(stderr, "x: %ld\n", x);
        #if SA_COMPRESSION
        if(get_sa_entry_compressed(x) == 0) {
            sentinel_index = x;
            break;
        }
        #else
        if(get_sa_entry(x) == 0) {
            sentinel_index = x;
            break;
        }
        #endif
    }
    fprintf(stderr, "\nsentinel_index: %lld\n", (long long)x);
    set_cp_sentinel();
    #endif

    // The compact layout's one base-less row must be the sentinel's: the planes
    // read any other such row as A, where the default layout sees no base.
    if (cp_compact)
        xassert(cp_sentinel_row_ok(cp_empty_row, sentinel_index), kCpCorruptMsg);

    // cp_occ, count[] and sentinel_index are in: build the seed jump table.
    if (build_seed_jump) build_seed_jump_table(load_nt);
    const int jump_limit = build_seed_jump && seed_jump != NULL ? load_nt : 0;
    report_load_threads(load_nt, occurrence_nt, jump_limit, load_nt_overridden);
    phases.mark("jump_table");

    fprintf(stderr, "* Count:\n");
    for(x = 0; x < 5; x++)
    {
        fprintf(stderr, "%lld,\t%lld\n", (long long)x, (long long)count[x]);
    }
    fprintf(stderr, "\n");  

    fprintf(stderr, "* Reading other elements of the index from files %s\n",
            ref_file_name);
    /* D3 --meth: BNS only for the seed index (skip the ~1.6 GB seed pac). The
     * seed bns drives the seed->original remap; extension uses meth_orig_pac. */
    /* Pass the worker count already resolved for this load (line above), so the
     * .pac slurp reuses it rather than re-parsing BWA3_LOAD_THREADS a second
     * time within the same load. Passing the FM rows already loaded re-checks
     * the BNS restored here: the header check above read .ann separately,
     * before the FM arrays. */
    bwa_idx_load_ele(ref_file_name, load_pac ? BWA_IDX_ALL : BWA_IDX_BNS, load_nt,
                     reference_seq_len);
    phases.mark("bns_pac");
    phases.report("disk", load_nt, occurrence_nt, jump_limit);

    fprintf(stderr, "* Done reading Index!!\n");
}

template <int PL>
void FMI_search::getSMEMsOnePosOneThread_t(uint8_t *enc_qdb,
                                         int32_t *query_pos_array,
                                         int32_t *min_intv_array,
                                         int32_t *rid_array,
                                         int32_t numReads,
                                         int32_t batch_size,
                                         const bseq1_t *seq_,
                                         int32_t *query_cum_len_ar,
                                         int32_t max_readlength,
                                         int32_t minSeedLen,
                                         SMEM *matchArray,
                                         int64_t *__numTotalSmem)
{
    int64_t numTotalSmem = *__numTotalSmem;
    // Heap-allocate to avoid stack overflow on long reads (PacBio HiFi /
    // ONT 1 Mbp+); mirrors the lockstep path's max_readlength sizing.
    int64_t prevArray_bytes = (int64_t)max_readlength * sizeof(SmemIntv);
    SmemIntv *prevArray = (SmemIntv *)_mm_malloc((size_t)prevArray_bytes, 64);
    assert_not_null(prevArray, prevArray_bytes, prevArray_bytes);

    // Hoist the FM-index cumulative-count table into a local for the batch (as
    // the bwa-mem2 reference does). count[] is a lifetime-constant member never
    // mutated during seeding, so this is a pure cache of identical values: it
    // trades the per-seed `this->count[..]` member loads for stack reads. Byte-
    // identical to reading the member directly.
    const int64_t counts[5] = {count[0], count[1], count[2], count[3], count[4]};

    uint32_t i;
    // Perform SMEM for original reads
    for(i = 0; i < numReads; i++)
    {
        int x = query_pos_array[i];
        int32_t rid = rid_array[i];
        xassert((uint32_t)rid <= SMEM_RID_MAX, "seeding: read id beyond SMEM_RID_MAX");
        int next_x = x + 1;

        int readlength = seq_[rid].l_seq;
        int offset = query_cum_len_ar[rid];
        // uint8_t a = enc_qdb[rid * readlength + x];
        uint8_t a = enc_qdb[offset + x];

        if(a < 4)
        {
            SmemIntv smem;
            smem.m = x;
            smem.n = x;
            smem.k = counts[a];
            smem.l = counts[3 - a];
            smem.s = counts[a+1] - counts[a];
            int numPrev = 0;
            
            int j;
            for(j = x + 1; j < readlength; j++)
            {
                // a = enc_qdb[rid * readlength + j];
                a = enc_qdb[offset + j];
                next_x = j + 1;
                if(a < 4)
                {
                    // Forward extension is backward extension with the BWT of reverse complement:
                    // swap k <-> l, backwardExt, swap back. `l` is LIVE here — after the swap it is
                    // the k that drives the next forward step, and the full backwardExt's
                    // l-cumulation is what produces it. So backwardExt_konly (which drops the
                    // backward-phase-dead l-chain) does NOT apply to the forward pass; the full
                    // backwardExt is required. konly is backward-only by construction.
                    SmemIntv newSmem = forwardExt_t<PL>(smem, a);
                    newSmem.n = j;

                    int32_t s_neq_mask = newSmem.s != smem.s;

                    prevArray[numPrev] = smem;
                    numPrev += s_neq_mask;
                    if(newSmem.s < min_intv_array[i])
                    {
                        next_x = j;
                        break;
                    }
                    smem = newSmem;
#ifdef ENABLE_PREFETCH
                    /* Next iteration swaps k<->l then backwardExt reads
                     * sp = smem.l, ep = smem.l + smem.s (see ls_advance_forward_step
                     * for the full derivation). Prefetching smem.k targeted an
                     * address never touched; ep was never prefetched. Pure hint. */
                    _mm_prefetch(cp_line<PL>(smem.l), _MM_HINT_T0);
                    _mm_prefetch(cp_line<PL>(smem.l + smem.s), _MM_HINT_T0);
#endif
                }
                else
                {
                    break;
                }
            }
            if(smem.s >= min_intv_array[i])
            {

                prevArray[numPrev] = smem;
                numPrev++;
            }

            SmemIntv *prev;
            prev = prevArray;

            int p;
            for(p = 0; p < (numPrev/2); p++)
            {
                SmemIntv temp = prev[p];
                prev[p] = prev[numPrev - p - 1];
                prev[numPrev - p - 1] = temp;
            }

            // Backward search.
            //
            // This scalar path deliberately keeps the FULL backwardExt (which
            // also maintains the reverse-complement start `l`), NOT the
            // backwardExt_konly used by the lockstep production path
            // (ls_advance_backward_step). Two reasons, both intentional — do not
            // "unify" this to konly:
            //   1. Oracle independence. This function is the reference the
            //      lockstep path is validated against in
            //      test/smem_lockstep_parity_test.cpp; that test cross-checks
            //      konly's k/s against this full implementation's k/s. Making
            //      both use konly would remove the independent check.
            //   2. It is compiled out of production at the shipping
            //      SMEM_LOCKSTEP_N > 1 (getSMEMsAllPosOneThread dispatches to the
            //      lockstep driver), so the extra l-chain work here is off every
            //      shipped path — there is nothing to optimize.
            // (A SMEM_LOCKSTEP_N <= 1 build would run this in production and pay
            // the full-backwardExt cost, but that config is unsupported and the
            // parity test #errors on it.)
            int cur_j = readlength;
            for(j = x - 1; j >= 0; j--)
            {
                int numCurr = 0;
                int curr_s = -1;
                // a = enc_qdb[rid * readlength + j];
                a = enc_qdb[offset + j];

                if(a > 3)
                {
                    break;
                }
                for(p = 0; p < numPrev; p++)
                {
                    SmemIntv smem = prev[p];
                    SmemIntv newSmem = backwardExt_t<PL>(smem, a);
                    newSmem.m = j;

                    if((newSmem.s < min_intv_array[i]) && ((smem.n - smem.m + 1) >= minSeedLen))
                    {
                        cur_j = j;

                        matchArray[numTotalSmem++] = smem_record(smem, (uint32_t)rid);
                        break;
                    }
                    if((newSmem.s >= min_intv_array[i]) && (newSmem.s != curr_s))
                    {
                        curr_s = newSmem.s;
                        prev[numCurr++] = newSmem;
#ifdef ENABLE_PREFETCH
                        _mm_prefetch(cp_line<PL>(newSmem.k), _MM_HINT_T0);
                        _mm_prefetch(cp_line<PL>(newSmem.k + newSmem.s), _MM_HINT_T0);
#endif
                        break;
                    }
                }
                p++;
                for(; p < numPrev; p++)
                {
                    SmemIntv smem = prev[p];

                    SmemIntv newSmem = backwardExt_t<PL>(smem, a);
                    newSmem.m = j;


                    if((newSmem.s >= min_intv_array[i]) && (newSmem.s != curr_s))
                    {
                        curr_s = newSmem.s;
                        prev[numCurr++] = newSmem;
#ifdef ENABLE_PREFETCH
                        _mm_prefetch(cp_line<PL>(newSmem.k), _MM_HINT_T0);
                        _mm_prefetch(cp_line<PL>(newSmem.k + newSmem.s), _MM_HINT_T0);
#endif
                    }
                }
                numPrev = numCurr;
                if(numCurr == 0)
                {
                    break;
                }
            }
            if(numPrev != 0)
            {
                SmemIntv smem = prev[0];
                if(((smem.n - smem.m + 1) >= minSeedLen))
                {

                    matchArray[numTotalSmem++] = smem_record(smem, (uint32_t)rid);
                }
                numPrev = 0;
            }
        }
        query_pos_array[i] = next_x;
    }
    (*__numTotalSmem) = numTotalSmem;
    _mm_free(prevArray);
}

// ===== Lockstep SMEM batching =====
// Per-slot state for the lockstep SMEM walk. One instance per in-flight read
// in the batch. Every field mirrors a per-read local in the scalar
// getSMEMsOnePosOneThread body, so parity with the scalar path follows from
// composing the existing primitives (backwardExt, count[], cp_occ) in the
// same sequence the scalar would.
//
// The prev[] and match_buf[] buffers are heap-allocated by the driver
// (getSMEMsOnePosOneThread_lockstep), sized from the batch's
// max_readlength. No compile-time cap — long reads (PacBio HiFi, ONT)
// fit cleanly.

enum LockstepPhase : uint8_t {
    PH_FWD      = 0,  // forward extension inner loop active
    PH_BWD_INIT = 1,  // between-phases housekeeping pending
    PH_BWD      = 2,  // backward search outer loop active
    PH_DONE     = 3,  // slot finished (ready: match_buf not yet retired) or idle
    PH_S1_LF    = 4,  // unique forward match: LF walk from k to a sampled SA row
    PH_S1_CMP   = 5,  // unique forward match: compare the rest of the read with the text
    PH_FWD_TABLE = 6  // forward walk's first visit: its first steps from seed_jump
};

/* A phase-1 forward walk that reaches a unique match (s == 1) goes on comparing
 * the read with the reference text only when at least this many read bases are
 * left: resolving the match's text position costs an LF walk to a sampled SA
 * row (the SA is sampled by row, so about 7 steps on average at the default
 * 1 sample in 8 rows; sa_compx is per index) and a pac read. */
static constexpr int32_t LS_S1_MIN_REST = 16;

/* The unique-match SA tag (ls_s1_sa_tag, ls_s1_sa_q, ls_s1_tagged,
 * ls_s1_sa_coord) is defined in FMI_search.h, beside smem_record, so the tests
 * use the production encoding. */

/* An untagged s == 1 SMEM U of a read that lies inside a tagged SMEM T of the
 * same read (m_T <= m_U and n_U <= n_T) takes T's tag (its l) unchanged: read[m_U..n_U]
 * occurs once in the text, and T's one occurrence, at q_T + m_T, holds it at
 * q_T + m_U, so SA[k_U] = q_T + m_U, the relation the tag states. Any T that
 * contains U gives the same q. a[0..n) is one read's SMEMs sorted by (m, n)
 * (mem_collect_smem's per-read sort), so one forward pass keeps, of the tagged
 * SMEMs before i, the one with the largest n (all have m_T <= m_i). A U whose
 * only container has the same m sorts before it (n_U <= n_T), so a tagged T
 * also tags the untagged s == 1 SMEMs of its m run that precede it. Containment
 * is transitive, so SMEMs tagged here need not join the running maximum.
 * The common case (an untagged SMEM) takes no data-dependent branch.
 * Every step above relies on the one-read, (m, n)-sorted precondition: an
 * unsorted or mixed-read array would hand a tag to an SMEM that is not inside
 * its source and so write a wrong coordinate without any other symptom. The
 * precondition is therefore checked (one predictable compare per SMEM). */
void FMI_search::s1_tag_contained(SMEM *a, int64_t n)
{
    if (n <= 0) return;
    int64_t best_n = -1;      // largest n_T over the tagged s == 1 SMEMs before i
    int64_t best_tag = 0;
    int64_t run = 0;          // first index of i's m run
    uint32_t m_prev = UINT32_MAX;
    const uint32_t rid0 = smem_rid(&a[0]);
    for (int64_t i = 0; i < n; i++) {
        const int64_t tag = a[i].l;   // the SA tag when bit 63 is set (ls_s1_tagged)
        const uint32_t m = a[i].m;
        const bool s1 = a[i].s == 1;
        const int64_t ni = (int64_t)a[i].n;
        if (__builtin_expect(i != 0 && !(smem_rid(&a[i]) == rid0 &&
                                         (m > m_prev || (m == m_prev && a[i].n >= a[i - 1].n))), 0))
            err_fatal_quick(__func__, "SMEMs must be one read's, sorted by (m, n), but SMEM %lld "
                            "(rid %u, m %u, n %u) follows SMEM %lld (rid %u, m %u, n %u) and the "
                            "run started at rid %u", (long long)i, smem_rid(&a[i]), a[i].m, a[i].n,
                            (long long)(i - 1), smem_rid(&a[i - 1]), a[i - 1].m, a[i - 1].n, rid0);
        run = (m == m_prev) ? run : i;
        m_prev = m;
        if (s1 & (((uint64_t)tag & LS_S1_SA_TAG) != 0)) {
            for (int64_t j = run; j < i; j++)
                if (a[j].s == 1 && ((uint64_t)a[j].l & LS_S1_SA_TAG) == 0) a[j].l = tag;
            if (ni > best_n) {
                best_n = ni;
                best_tag = tag;
            }
        } else {
            a[i].l = (s1 & (ni <= best_n)) ? best_tag : tag;
        }
    }
}

/* The unique-match text compare (ls_s1_*), and with it every SA tag, needs the
 * reference this index was built from: its pac, loaded with the index unless
 * the caller skipped it (--meth loads the seed index without), and of the
 * length the index's text implies (forward + reverse complement + sentinel). */
bool FMI_search::s1_text_available() const
{
    if (!ms1_start.empty()) return true;   // --meth: the original pac (set_meth_s1_text)
    return idx != nullptr && idx->pac != nullptr && idx->bns != nullptr &&
           2 * idx->bns->l_pac + 1 == reference_seq_len;
}

// Merge half-open runs [b, e) (sorted by b) that touch or overlap, in place.
static void ms1_merge_runs(std::vector<std::pair<int64_t, int64_t>> &v)
{
    size_t w = 0;
    for (size_t i = 0; i < v.size(); ++i) {
        if (w > 0 && v[i].first <= v[w - 1].second) {
            if (v[i].second > v[w - 1].second) v[w - 1].second = v[i].second;
        } else {
            v[w++] = v[i];
        }
    }
    v.resize(w);
}

bool FMI_search::set_meth_s1_text(const bntseq_t *orig, const uint8_t *orig_pac, const char **why)
{
    ms1_start.clear();
    ms1_orig.clear();
    ms1_conv.clear();
    ms1_pac = nullptr;
    ms1_l_pac = 0;
    auto refuse = [&](const char *w) {
        if (why != nullptr) *why = w;
        return false;
    };
    const bntseq_t *seed = idx != nullptr ? idx->bns : nullptr;
    if (seed == nullptr || orig == nullptr || orig_pac == nullptr)
        return refuse("no seed index or original reference");
    if (idx->pac != nullptr) return refuse("the seed index has its own pac loaded");
    if (2 * seed->l_pac + 1 != reference_seq_len || bns_meth_seed_mismatch(seed, orig) != NULL)
        return refuse("the seed index's contigs do not match the original reference's");
    std::vector<int64_t> st, og;
    std::vector<uint8_t> cv;
    auto push = [&](int64_t p, int64_t o, uint8_t c) {
        st.push_back(p);
        og.push_back(o);
        cv.push_back(c);
    };
    /* The seed holes of each copy, as original positions: they must cover
     * exactly the original's ambiguous runs (below), since the compare reads
     * the original pac everywhere else. */
    std::vector<std::pair<int64_t, int64_t>> hole_r, hole_f;
    int32_t h = 0;
    int64_t next = 0;   // where the next contig copy must start
    for (int32_t r = 0; r < seed->n_seqs; ++r) {
        const bntann1_t *a = &seed->anns[r];
        const bntann1_t *o = &orig->anns[r >> 1];
        if (a->offset != next || a->offset != 2 * o->offset + ((r & 1) ? o->len : 0) ||
            o->offset + o->len > orig->l_pac)
            return refuse("the seed index's contig copies are not laid out as index --meth writes them");
        const int64_t end = a->offset + a->len;
        const uint8_t c = (uint8_t)(r & 1);   // "r" copies are G->A, "f" copies C->T
        std::vector<std::pair<int64_t, int64_t>> &hv = (r & 1) ? hole_f : hole_r;
        int64_t p = a->offset;
        for (; h < seed->n_holes && seed->ambs[h].offset < end; ++h) {
            const bntamb1_t *m = &seed->ambs[h];
            if (m->offset < p || m->len <= 0 || m->offset + m->len > end)
                return refuse("an ambiguous run of the seed index crosses a contig copy");
            if (m->offset > p) push(p, o->offset + (p - a->offset), c);
            push(m->offset, -1, 2);   // a hole: ms1_orig is never read (-1)
            hv.emplace_back(o->offset + (m->offset - a->offset), o->offset + (m->offset + m->len - a->offset));
            p = m->offset + m->len;
        }
        if (p < end) push(p, o->offset + (p - a->offset), c);
        next = end;
    }
    if (h != seed->n_holes || next != seed->l_pac)
        return refuse("the seed index's ambiguous runs lie outside its contigs");
    /* Original holes are runs of one character (bwa's .amb), so upper-casing
     * can split one seed run into several original ones: compare the covered
     * positions, not the run lists. */
    std::vector<std::pair<int64_t, int64_t>> hole_o;
    hole_o.reserve((size_t)orig->n_holes);
    for (int32_t i = 0; i < orig->n_holes; ++i) {
        const bntamb1_t *m = &orig->ambs[i];
        if (m->len <= 0 || m->offset < 0 || m->offset + m->len > orig->l_pac ||
            (!hole_o.empty() && m->offset < hole_o.back().first))
            return refuse("the original reference's ambiguous runs are malformed");
        hole_o.emplace_back(m->offset, m->offset + m->len);
    }
    ms1_merge_runs(hole_o);
    ms1_merge_runs(hole_r);
    ms1_merge_runs(hole_f);
    if (hole_r != hole_o || hole_f != hole_o)
        return refuse("the original reference's ambiguous runs differ from the seed index's");
    st.push_back(seed->l_pac);   // sentinel: the end of the last segment
    ms1_start.swap(st);
    ms1_orig.swap(og);
    ms1_conv.swap(cv);
    ms1_pac = orig_pac;
    ms1_l_pac = seed->l_pac;
    if (why != nullptr) *why = nullptr;
    return true;
}

// The segment of the --meth seed text holding forward position p (0 <= p < l_pac).
size_t FMI_search::ls_meth_seg(int64_t p) const
{
    return (size_t)(std::upper_bound(ms1_start.begin(), ms1_start.end() - 1, p) -
                    ms1_start.begin()) - 1;
}


// Per-thread cache for the lockstep SMEM driver's prev[]/match_buf[]
// buffers. RAII wrapper exists so the buffers are released at thread
// exit instead of leaking until process exit (LSan complaint, issue
// #116). Holding the cache as `static thread_local LockstepSmemCache`
// inside getSMEMsOnePosOneThread_lockstep keeps the per-call reuse
// behavior unchanged; only the cleanup point moves.
struct LockstepSmemCache {
    SmemIntv *prev  = nullptr;
    SMEM     *match = nullptr;
    size_t per_slot = 0;
    int32_t n_slots = 0;   // lockstep width the buffers were sized for
    ~LockstepSmemCache() {
        if (prev  != nullptr) _mm_free(prev);
        if (match != nullptr) _mm_free(match);
    }
};

// LISA trick #4: hybrid SoA. The per-slot "hot" state stays compact
// (176 bytes) so the driver's pass over slots[0..N) hits a tight
// L1-resident array instead of jumping 32KB strides across embedded
// buffers. The bulk arrays (prev[], match_buf[]; ~32 KB each) live in
// separate per-slot allocations, referenced by pointer (prev and prev_top
// bound the slot's prev entries; the forward phase writes them downward
// from prev_top, see the members below).
struct FMI_search::BatchSlot {
    // Input identity — copied at init, never mutated thereafter.
    int32_t input_idx;           // index into the caller's input arrays
    int32_t rid;                 // rid_array[input_idx]
    int32_t start_pos;           // query_pos_array[input_idx] (saved for bwd init)
    int32_t min_intv;            // min_intv_array[input_idx]
    int32_t readlength;          // seq_[rid].l_seq
    int32_t offset;              // query_cum_len_ar[rid]

    // Output for query_pos_array[input_idx] write-back when the read is retired.
    int32_t next_x;

    // Walk state (mirrors scalar locals).
    SmemIntv smem;               // current SA interval
    int32_t j;                   // current query position in the active phase's inner loop
    int32_t cur_j;               // backward phase bookkeeping (scalar's cur_j)
    LockstepPhase phase;

    // Per-slot bulk-buffer state.
    int32_t numPrev;
    int32_t match_count;
    bool    ready;

    // Per-slot bulk arrays (driver-allocated, >= max_readlength entries). The
    // forward phase writes its prev entries downward from prev_top (one past
    // the slot's prev buffer); a walk from start_pos makes at most readlength -
    // start_pos <= max_readlength of them, so the last, lowest one is at or
    // above the buffer's base. ls_prepare_backward points prev at it, leaving
    // prev[0..numPrev) in the reversed order the scalar path builds by
    // swapping, with no swap; the backward phase reads and compacts via prev.
    SmemIntv *prev;
    SmemIntv *prev_top;
    SMEM     *match_buf;         // the read's emitted records (smem_record)

    // Unique-match text compare (PH_S1_LF, PH_S1_CMP): the LF walk's current
    // row and step count, then (PH_S1_CMP) the text position of read base j.
    // lf_row_l is the walk's second row, stepped from the match's l (the same
    // suffix on the reverse-complement strand) in the same visits; see
    // ls_s1_lf_step.
    int64_t lf_row;
    int64_t lf_off;
    int64_t lf_row_l;
    // The walk's first steps from the jump table (seed_jump): when read[x ..
    // x + jdp) is jdp >= 2 ACGT bases (jdp <= seed_jump_depth), jcode is their
    // 2-bit code, first base most significant, and the slot's first forward
    // visit (PH_FWD_TABLE, ls_advance_forward_table) takes depths 2..jdp from
    // the table. jdp == 0: every step is a backwardExt.
    uint32_t jcode;
    int32_t  jdp;
    // The bwtSeed pass's first walk on this read (BsdFirstWalk), while the
    // forward phase still has to note where it stops: the record, the first
    // step at which it may stop (min_len - 1) and its max_intv. bsd_j is
    // INT32_MAX when nothing is pending, so the forward step's one test
    // (j >= bsd_j) is false.
    BsdFirstWalk *bsd;
    int32_t bsd_j;
    int32_t bsd_intv;
    // The unique-match SA tag (ls_s1_sa_tag; 0 = none yet) and the first prev
    // entry pushed since it was set. The tag lives here and not in smem.l
    // while the forward phase runs, because that phase still reads l (the
    // --meth seed-hole fallback steps forward again, and ls_s1_compare copies
    // l into the BsdFirstWalk record); ls_prepare_backward moves it into the l
    // of prev entries s1_first.. once l is dead.
    int32_t  s1_first;
    // PH_S1_LF: the read base at which the l row's steps found the forward
    // walk ends (INT32_MAX: not found yet); see ls_s1_lf_step.
    int32_t  s1_end_j;
    uint64_t s1_tag;
};

template <int PL>
void FMI_search::ls_prefetch_cp_occ(const BatchSlot *s)
{
#ifdef ENABLE_PREFETCH
#if defined(__APPLE__) && defined(__aarch64__)
    /* Apple silicon: only the two lines the next step reads. Every caller passes a fresh
     * PH_FWD slot, whose next forward step (forwardExt_t) swaps k and l before backwardExt,
     * so it reads the lines of sp = smem.l and ep = smem.l + smem.s, never the smem.k ones
     * (the same targets as the end of ls_advance_forward_step). Dropping the two dead hints
     * measured faster on Apple and slower on Zen 3, so other hosts keep all four.
     * __APPLE__ alone would also take Intel macOS. */
    _mm_prefetch(cp_line<PL>(s->smem.l), _MM_HINT_T0);
    _mm_prefetch(cp_line<PL>(s->smem.l + s->smem.s), _MM_HINT_T0);
#else
    _mm_prefetch(cp_line<PL>(s->smem.k), _MM_HINT_T0);
    _mm_prefetch(cp_line<PL>(s->smem.l), _MM_HINT_T0);
    _mm_prefetch(cp_line<PL>(s->smem.k + s->smem.s), _MM_HINT_T0);
    _mm_prefetch(cp_line<PL>(s->smem.l + s->smem.s), _MM_HINT_T0);
#endif
#else
    (void)s;
#endif
}

// Hint a jump-table entry: one line, since a 16-byte entry in the 64-byte
// aligned table never straddles two.
inline void FMI_search::seed_jump_prefetch(const SeedJumpEntry *e)
{
#ifdef ENABLE_PREFETCH
    _mm_prefetch((const char *)e, _MM_HINT_T0);
#else
    (void)e;
#endif
}

#if defined(__aarch64__)
#define LS_PREFETCH_NEXT_READ 1
// Hint the read bases q[0..n) that the next slot fill starts its walk on. A
// batch's reads are encoded together, long before the seeding passes reach
// them, and a fill's first step loads its read's bases unhinted; the re-seeding
// pass and the later calls of the first pass also take their reads out of
// order. The first 256 bases and the last: a longer read's walk streams on
// from there. A hint only, used by both the SMEM and the bwtSeed driver.
// Built on aarch64 only; x86-64 builds compile both drivers without it.
static inline void seed_prefetch_read(const uint8_t *q, int32_t n)
{
#ifdef ENABLE_PREFETCH
    if (n <= 0) return;
    const int32_t lim = n < 256 ? n : 256;
    for (int32_t off = 0; off < lim; off += 64) _mm_prefetch((const char *)q + off, _MM_HINT_T0);
    _mm_prefetch((const char *)q + n - 1, _MM_HINT_T0);
#else
    (void)q;
    (void)n;
#endif
}
#endif

// Populate a slot from the caller's input arrays at the given input_idx.
// After this call either:
//   phase == PH_FWD  — slot is ready to step the forward-extension inner loop
//   phase == PH_FWD_TABLE — the same, with its first steps planned from the
//                      jump table (ls_advance_forward_table)
//   phase == PH_DONE — the first base is non-ACGT; scalar skips this read, so
//                      we match that (zero matches emitted, ready to retire).
void FMI_search::ls_init_slot(BatchSlot *s,
                              int32_t input_idx,
                              const int32_t *query_pos_array,
                              const int32_t *min_intv_array,
                              const int32_t *rid_array,
                              const bseq1_t *seq_,
                              const int32_t *query_cum_len_ar,
                              const uint8_t *enc_qdb,
                              BsdFirstWalkHint *bsd_hint)
{
    s->input_idx   = input_idx;
    s->rid         = rid_array[input_idx];
    xassert((uint32_t)s->rid <= SMEM_RID_MAX, "seeding: read id beyond SMEM_RID_MAX");
    s->bsd_j       = INT32_MAX;
    s->s1_tag      = 0;   // no text position yet (ls_s1_sa_tag)
    s->start_pos   = query_pos_array[input_idx];
    s->min_intv    = min_intv_array[input_idx];
    /* backwardExt_konly leaves the new k stale on its s'->0 exit and relies on
     * the caller discarding that seed via `newSmem.s < min_intv` — which only
     * holds when min_intv >= 1 (an s'==0 result must compare < min_intv). Every
     * current source of min_intv satisfies this (mem_collect_smem seeds 1 or
     * p->s+1 >= 2; max_mem_intv is guarded > 0 and never reaches this path), so
     * this guard documents and enforces the precondition rather than papering
     * over a live bug. Once per slot init — off the per-step hot path. */
    xassert(s->min_intv >= 1, "ls_init_slot: min_intv must be >= 1");
    s->readlength  = seq_[s->rid].l_seq;
    s->offset      = query_cum_len_ar[s->rid];
    s->next_x      = s->start_pos + 1;
    s->numPrev     = 0;
    s->match_count = 0;
    s->ready       = false;

    int32_t x = s->start_pos;
    uint8_t a = enc_qdb[s->offset + x];
    if (a < 4) {
        s->smem.m   = x;
        s->smem.n   = x;
        s->smem.k   = count[a];
        s->smem.l   = count[3 - a];
        s->smem.s   = count[a + 1] - count[a];
        s->j        = x + 1;
        s->phase    = PH_FWD;
        /* Plan the walk's first steps from the jump table: the longest run
         * read[x .. x + jdp) of ACGT bases with jdp <= seed_jump_depth (0 when
         * there is no table), and hint the entries of depths 2..jdp a pass
         * ahead of the visit that reads them (between the cp_occ blocks the
         * other slots stream, even levels 5-7, 512 KB, miss L2 unhinted). */
        s->jdp = 0;
        int32_t lim = s->readlength - x;
        if (lim > seed_jump_depth) lim = seed_jump_depth;
        if (lim >= 2) {
            const uint8_t *q = enc_qdb + s->offset + x;
            uint32_t any;
            uint32_t code = seed_jump_pack(q, lim, &any);
            int32_t d = lim;
            if (any >= 4) {   // an N: the run ends at the first one
                d = 1;
                while (q[d] < 4) d++;
                code >>= 2 * (lim - d);
            }
            if (d >= 2) {
                s->jcode = code;
                s->jdp   = d;
                s->phase = PH_FWD_TABLE;
#ifdef ENABLE_PREFETCH
                /* Level offsets by their recurrence (as ls_advance_forward_table
                 * walks them) instead of seed_jump_level_off's divide per level. */
                int64_t off = seed_jump_level_off(1);
                for (int32_t L = 2; L <= d; L++) {
                    off = off * 4 + 4;   // seed_jump_level_off(L)
                    seed_jump_prefetch(seed_jump + off + (code >> (2 * (d - L))));
                }
#endif
            }
        }
        /* The bwtSeed pass walks from x = 0 with the same steps as this walk
         * as long as this one goes on, which at min_intv 1 is while s >= 1. */
        if (bsd_hint != nullptr && x == 0 && s->min_intv == 1 && bsd_hint->max_intv >= 1) {
            s->bsd      = &bsd_hint->rec[s->rid];
            s->bsd_j    = bsd_hint->min_len - 1;
            s->bsd_intv = bsd_hint->max_intv;
        }
    } else {
        // Scalar path skips the whole read when the first base is N.
        // Match that by going straight to DONE with zero matches.
        s->phase = PH_DONE;
        s->ready = true;
    }
}
// The bwtSeed pass's first walk (BsdFirstWalk) at forward step j = s->j, which
// extended read[0..j-1] to the interval (k, l, sz): the walk stops here when
// sz < max_intv (the caller tests j >= min_len - 1), emitting the interval as
// its seed when sz > 0, and goes on at x = j + 1.
inline void FMI_search::ls_bsd_note(BatchSlot *s, int64_t k, int64_t l, int64_t sz)
{
    if (sz < s->bsd_intv) {
        BsdFirstWalk *r = s->bsd;
        r->k = k;
        r->l = l;
        r->s = sz;
        r->n = s->j;
        r->x = s->j + 1;
        s->bsd_j = INT32_MAX;
    }
}

// The forward walk stops before the bwtSeed walk has: at read base p, the read's
// end (p >= readlength), a non-ACGT base, or an ACGT base the interval does not
// extend with (s = 0 from step p on). From there the bwtSeed walk steps with
// s = 0, which ends it at the first non-ACGT base p (x = p + 1), at the first
// step p >= min_len - 1 (s = 0 < max_intv, no seed; x = p + 1), or at the
// read's end (x = readlength).
void FMI_search::ls_bsd_resolve(BatchSlot *s, const uint8_t *enc_qdb, int32_t p)
{
    const uint8_t *q = enc_qdb + s->offset;
    const int32_t rl = s->readlength;
    while (p < rl && q[p] < 4 && p < s->bsd_j) p++;
    BsdFirstWalk *r = s->bsd;
    r->s = 0;
    r->x = p < rl ? p + 1 : rl;
    s->bsd_j = INT32_MAX;
}

// Advance one slot through one step of forward extension.
// Mirrors the inner j-loop body of the scalar getSMEMsOnePosOneThread
// (src/FMI_search.cpp — the for(j = x+1; j < readlength; j++) loop).
// On the step that exits forward-ext (end-of-read, non-ACGT at j, or
// s < min_intv), transitions phase to PH_BWD_INIT. When s1_text is set and the
// step leaves a unique match (s == 1) with at least LS_S1_MIN_REST read bases
// to go, transitions to PH_S1_LF instead (ls_s1_lf_step, ls_s1_compare).
template <int PL>
void FMI_search::ls_advance_forward_step(BatchSlot *s, const uint8_t *enc_qdb,
                                         bool s1_text)
{
    if (s->j >= s->readlength) {
        // Ran off the end of the read; keep the still-valid smem if any.
        if (s->smem.s >= s->min_intv) {
            s->prev_top[-1 - s->numPrev] = s->smem;
            s->numPrev++;
        }
        if (s->bsd_j != INT32_MAX) ls_bsd_resolve(s, enc_qdb, s->j);
        s->phase = PH_BWD_INIT;
        return;
    }

    uint8_t a = enc_qdb[s->offset + s->j];
    s->next_x = s->j + 1;
    if (a >= 4) {
        // Non-ACGT base terminates forward ext.
        if (s->smem.s >= s->min_intv) {
            s->prev_top[-1 - s->numPrev] = s->smem;
            s->numPrev++;
        }
        if (s->bsd_j != INT32_MAX) ls_bsd_resolve(s, enc_qdb, s->j);
        s->phase = PH_BWD_INIT;
        return;
    }

    SmemIntv newSmem = forwardExt_t<PL>(s->smem, a);
    newSmem.n = s->j;

    int32_t s_neq_mask = (newSmem.s != s->smem.s);
    s->prev_top[-1 - s->numPrev] = s->smem;
    s->numPrev += s_neq_mask;

    if (newSmem.s < s->min_intv) {
        /* With a bwtSeed walk pending, min_intv is 1: s = 0 from here on. */
        if (s->bsd_j != INT32_MAX) ls_bsd_resolve(s, enc_qdb, s->j);
        s->next_x = s->j;
        s->phase = PH_BWD_INIT;
        return;
    }

    if (s->j >= s->bsd_j) ls_bsd_note(s, newSmem.k, newSmem.l, newSmem.s);
    s->smem = newSmem;
    s->j++;
    /* A unique match (s == 1; newSmem.s >= min_intv above, so min_intv <= 1)
     * keeps its k on every further forward step: the one suffix it names is
     * either extended or dropped. So instead of stepping the rest of the read
     * one base at a time, resolve that suffix's text position from k and
     * compare the read with the text (ls_s1_lf_step, ls_s1_compare). */
    if (s1_text && newSmem.s == 1 && s->readlength - s->j >= LS_S1_MIN_REST) {
        s->lf_row   = newSmem.k;
        s->lf_row_l = newSmem.l;
        s->lf_off   = 0;
        s->s1_end_j = INT32_MAX;
        s->phase    = PH_S1_LF;
        ls_prefetch_sa_row<PL>(newSmem.k);
        ls_prefetch_sa_row<PL>(newSmem.l);
        return;
    }
#ifdef ENABLE_PREFETCH
    /* The NEXT forward step swaps k<->l (see smem_ above) before calling
     * backwardExt, which reads sp = smem.k and ep = smem.k + smem.s. After the
     * swap that is OUR smem.l and smem.l + smem.s -- so those are the two lines
     * to prefetch. The old code prefetched smem.k (an address the next step
     * never touches) and smem.l, leaving the ep line to always miss cold.
     * Same targets as bsd_prefetch_cp_occ(), which fixed this for round 3 in
     * #242; the fix was simply never propagated here. Prefetch is a pure hint,
     * so this cannot change output. */
    _mm_prefetch(cp_line<PL>(s->smem.l), _MM_HINT_T0);
    _mm_prefetch(cp_line<PL>(s->smem.l + s->smem.s), _MM_HINT_T0);
#endif
}

// Prefetch what the next call_one_step on row p reads: the SA sample lines
// for a sampled row, else the row's checkpoint block. A hint only.
template <int PL>
inline void FMI_search::ls_prefetch_sa_row(int64_t p) const
{
#ifdef ENABLE_PREFETCH
    if (pl_pair(PL) && tsa_on) {
        /* whether p is marked is in its checkpoint line; its rank, if it is, starts
         * in the rank directory */
        _mm_prefetch(cp_line<PL>(p), _MM_HINT_T0);
        _mm_prefetch((const char *)&tsa_rank_dir[p >> CP_PAIR_SHIFT], _MM_HINT_T0);
        return;
    }
    uintptr_t m = (uintptr_t)0 - (uintptr_t)((p & sa_compx_mask) == 0);
    BWA_OPAQUE(m);
    const uintptr_t cp = (uintptr_t)cp_line<PL>(p);
    const uintptr_t ms = (uintptr_t)sa_hi_addr(p >> sa_compx);
    const uintptr_t ls = (uintptr_t)&sa_ls_word[p >> sa_compx];
    _mm_prefetch((const char *)((ms & m) | (cp & ~m)), _MM_HINT_T0);
    _mm_prefetch((const char *)((ls & m) | (cp & ~m)), _MM_HINT_T0);
#else
    (void)p;
#endif
}

// The bidirectional index's text is the forward reference (pac, l_pac bases)
// followed by its reverse complement (DoubledText in packed_text.h).
// ls_text_match compares read bases q[j..rl) with text bases t.. and returns
// the first j at which they differ or the text ends (t reaches 2 * l_pac), or
// rl. A non-ACGT read base (> 3) never equals a text base. The aligned bodies
// compare 8 bases at a time: a pac byte expands through a table to its four
// bases, one per byte in text order (forward), or complemented in reverse
// order (the reverse-complement half, read from the end of pac backwards).
struct LsPacLut {
    uint32_t fwd[256];
    uint32_t rev[256];
    constexpr LsPacLut() : fwd(), rev() {
        for (int b = 0; b < 256; b++) {
            uint32_t f = 0, r = 0;
            for (int i = 0; i < 4; i++) {
                const uint32_t base = (uint32_t)(b >> (6 - 2 * i)) & 3;  // _get_pac order
                f |= base << (8 * i);
                r |= (3 - base) << (8 * (3 - i));
            }
            fwd[b] = f;
            rev[b] = r;
        }
    }
};
static constexpr LsPacLut ls_pac_lut{};

// --meth: the seed text through the original pac. Conversion c (0: G->A for an
// "r" copy, 1: C->T for an "f" copy) of an original base, and the same 4-bases-
// per-byte tables as ls_pac_lut with the conversion applied.
static constexpr uint32_t ls_meth_conv(int c, uint32_t b)
{
    return c == 0 ? (b == 2 ? 0u : b) : (b == 1 ? 3u : b);
}
struct LsMethLut {
    uint32_t fwd[2][256];
    uint32_t rev[2][256];
    constexpr LsMethLut() : fwd(), rev() {
        for (int c = 0; c < 2; c++) {
            for (int b = 0; b < 256; b++) {
                uint32_t f = 0, r = 0;
                for (int i = 0; i < 4; i++) {
                    const uint32_t base = ls_meth_conv(c, (uint32_t)(b >> (6 - 2 * i)) & 3);
                    f |= base << (8 * i);
                    r |= (3 - base) << (8 * (3 - i));
                }
                fwd[c][b] = f;
                rev[c][b] = r;
            }
        }
    }
};
static constexpr LsMethLut ls_meth_lut{};

static inline int32_t ls_text_match(const uint8_t *q, int32_t j, int32_t rl,
                                    const uint8_t *pac, int64_t l_pac, int64_t t)
{
    const int64_t tend = 2 * l_pac;
    while (j < rl && t < l_pac) {
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
        if ((t & 3) == 0) {
            while (j + 8 <= rl && t + 8 <= l_pac) {
                uint64_t r;
                memcpy(&r, q + j, 8);
                const uint8_t *pb = pac + (t >> 2);
                const uint64_t x = r ^ ((uint64_t)ls_pac_lut.fwd[pb[0]] |
                                        ((uint64_t)ls_pac_lut.fwd[pb[1]] << 32));
                if (x != 0) return j + (int32_t)(__builtin_ctzll(x) >> 3);
                j += 8;
                t += 8;
            }
            if (!(j < rl && t < l_pac)) break;
        }
#endif
        if (q[j] != (uint8_t)_get_pac(pac, t)) return j;
        j++;
        t++;
    }
    while (j < rl && t < tend) {
        const int64_t u = tend - 1 - t;   // pac base whose complement is text base t
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
        if ((u & 3) == 3) {
            int64_t uu = u;
            while (j + 8 <= rl && uu >= 7) {
                uint64_t r;
                memcpy(&r, q + j, 8);
                const uint8_t *pb = pac + (uu >> 2);
                const uint64_t x = r ^ ((uint64_t)ls_pac_lut.rev[pb[0]] |
                                        ((uint64_t)ls_pac_lut.rev[pb[-1]] << 32));
                if (x != 0) return j + (int32_t)(__builtin_ctzll(x) >> 3);
                j += 8;
                uu -= 8;
            }
            t = tend - 1 - uu;
            if (!(j < rl && t < tend)) break;
            if (q[j] != (uint8_t)(3 - _get_pac(pac, uu))) return j;
            j++;
            t++;
            continue;
        }
#endif
        if (q[j] != (uint8_t)(3 - _get_pac(pac, u))) return j;
        j++;
        t++;
    }
    return j;
}

// ls_text_match for the --meth seed text, read through the original pac
// (set_meth_s1_text): the same result, or -1 when the compare reaches a seed
// hole, whose random bases only the seed pac holds. Segment by segment: a run
// of one contig copy is the original bases at ms1_orig + (p - ms1_start) under
// the copy's conversion, forward, and complemented in reverse order on the
// reverse-complement half.
int32_t FMI_search::ls_meth_text_match(const uint8_t *q, int32_t j, int32_t rl,
                                       int64_t t) const
{
    const uint8_t *pac = ms1_pac;
    const int64_t L = ms1_l_pac, tend = 2 * L;
    while (j < rl && t < L) {
        const size_t si = ls_meth_seg(t);
        const int c = ms1_conv[si];
        if (c > 1) return -1;
        int64_t o = ms1_orig[si] + (t - ms1_start[si]);
        const int64_t avail = ms1_start[si + 1] - t;
        const int32_t jend = avail < (int64_t)(rl - j) ? j + (int32_t)avail : rl;
        const int32_t j0 = j;
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
        while (j < jend && (o & 3) != 0) {
            if (q[j] != (uint8_t)ls_meth_conv(c, _get_pac(pac, o))) return j;
            j++;
            o++;
        }
        while (j + 8 <= jend) {
            uint64_t r;
            memcpy(&r, q + j, 8);
            const uint8_t *pb = pac + (o >> 2);
            const uint64_t x = r ^ ((uint64_t)ls_meth_lut.fwd[c][pb[0]] |
                                    ((uint64_t)ls_meth_lut.fwd[c][pb[1]] << 32));
            if (x != 0) return j + (int32_t)(__builtin_ctzll(x) >> 3);
            j += 8;
            o += 8;
        }
#endif
        while (j < jend) {
            if (q[j] != (uint8_t)ls_meth_conv(c, _get_pac(pac, o))) return j;
            j++;
            o++;
        }
        t += j - j0;
    }
    while (j < rl && t < tend) {
        const int64_t u = tend - 1 - t;   // forward seed base whose complement is text base t
        const size_t si = ls_meth_seg(u);
        const int c = ms1_conv[si];
        if (c > 1) return -1;
        int64_t o = ms1_orig[si] + (u - ms1_start[si]);   // walks down
        const int64_t avail = u - ms1_start[si] + 1;
        const int32_t jend = avail < (int64_t)(rl - j) ? j + (int32_t)avail : rl;
        const int32_t j0 = j;
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
        while (j < jend && (o & 3) != 3) {
            if (q[j] != (uint8_t)(3 - ls_meth_conv(c, _get_pac(pac, o)))) return j;
            j++;
            o--;
        }
        while (j + 8 <= jend) {
            uint64_t r;
            memcpy(&r, q + j, 8);
            const uint8_t *pb = pac + (o >> 2);
            const uint64_t x = r ^ ((uint64_t)ls_meth_lut.rev[c][pb[0]] |
                                    ((uint64_t)ls_meth_lut.rev[c][pb[-1]] << 32));
            if (x != 0) return j + (int32_t)(__builtin_ctzll(x) >> 3);
            j += 8;
            o -= 8;
        }
#endif
        while (j < jend) {
            if (q[j] != (uint8_t)(3 - ls_meth_conv(c, _get_pac(pac, o)))) return j;
            j++;
            o--;
        }
        t += j - j0;
    }
    return j;
}

/* Write the slot's SA tag into the l of the prev entries pushed since it was
 * set (s1_first .. numPrev - 1, in push order; entry p is prev_top[-1 - p]).
 * Their l is dead from here on: the backward phase steps k and s only. */
inline void FMI_search::ls_s1_tag_prev(BatchSlot *s)
{
    for (int32_t p = s->s1_first; p < s->numPrev; p++)
        s->prev_top[-1 - p].l = (int64_t)s->s1_tag;
}

/* Opt-in (BWA_MEM3_DEBUG_S1_EXIT_STATS) counters of the exits ls_s1_lf_step takes, so the
 * lockstep parity test can require that its reads reach each one (fmi_s1_exit_stats,
 * FMI_search.h). Off by default: S1_EXIT_COUNT then compiles to nothing. */
#ifdef BWA_MEM3_DEBUG_S1_EXIT_STATS
static std::atomic<uint64_t> g_s1_exit_stats[S1X_N];
#define S1_EXIT_COUNT(cond, which) \
    do { if (cond) g_s1_exit_stats[(which)].fetch_add(1, std::memory_order_relaxed); } while (0)
void fmi_s1_exit_stats(uint64_t out[S1X_N])
{
    for (int i = 0; i < S1X_N; i++) out[i] = g_s1_exit_stats[i].load(std::memory_order_relaxed);
}
#else
#define S1_EXIT_COUNT(cond, which) ((void)0)
#endif

// One pass of a unique match's SA walk: one LF step from lf_row toward a
// sampled row, or, on a sampled (or the sentinel) row, the match's text
// position. call_one_step is the SA resolver's own step, with the exact
// sentinel offset (drop_sentinel_offset 0) under every --compat, since the
// position here locates text, not a reported coordinate.
//
// Outside --meth the walk also steps a second row, lf_row_l, from the match's
// l, and resolves on whichever row reaches a sampled row first (the expected
// steps to the first of two rows, each sampled 1 in 8, are about half those to
// one). The text is F . RC(F) . $ of length 2 * l_pac + 1: if read[m .. j)
// starts at text position v, its reverse complement starts at
// u = 2 * l_pac - v - (j - m), and l is that suffix's row. After d LF steps
// from l the row's suffix starts at u - d, so a sample there gives u as
// SA + d (call_one_step adds the steps, as for k), and v = 2 * l_pac - u -
// (j - m). The l row's steps are also the forward walk's own steps while it
// lasts: a forward step on s == 1 with read base a keeps s == 1 exactly when
// the l row's BWT symbol is 3 - a, and its new l is then LF(l). So the d-th
// step also tells whether read base j + d extends the match; the symbol is the
// one whose rows [count[b], count[b + 1]) hold LF(l). The first base that does
// not (a non-ACGT base, the read's end, or a mismatch) is where the forward walk
// ends (s1_end_j); then the walk ends there once the position resolves, without
// the text compare (ls_s1_finish). Otherwise the d steps matched read bases
// [j, j + d) and the compare starts at j + d. A sentinel row on the l side is the
// match reaching the text's end; it resolves (SA = 0) and the compare then stops
// at once. Under --meth the compare reads the original pac with its seed holes,
// so MT keeps the k-only walk.
template <int PL, bool MT>
void FMI_search::ls_s1_lf_step(BatchSlot *s, const uint8_t *enc_qdb, const uint8_t *pac,
                               int64_t l_pac)
{
    int64_t v;
    if (MT) {
        if (call_one_step_t<PL>(s->lf_row, v, s->lf_off, 0) == 0) {
            s->lf_row = v;
            ls_prefetch_sa_row<PL>(v);
            return;
        }
    } else {
        const int64_t off = s->lf_off;
        int64_t ok = off;
        if (call_one_step_t<PL>(s->lf_row, v, ok, 0) == 0) {
            int64_t vl, ol = off;
            if (call_one_step_t<PL>(s->lf_row_l, vl, ol, 0) == 0) {
                if (s->s1_end_j == INT32_MAX) {
                    const int32_t jj = s->j + (int32_t)off;
                    const int b = (int)(vl >= count[1]) + (int)(vl >= count[2]) + (int)(vl >= count[3]);
                    const int a = jj < s->readlength ? (int)enc_qdb[s->offset + jj] : 4;
                    if (b != 3 - a) s->s1_end_j = jj;
                    S1_EXIT_COUNT(vl == count[1] || vl == count[2] || vl == count[3], S1X_SYM_EDGE);
                }
                s->lf_row   = v;
                s->lf_row_l = vl;
                s->lf_off   = ok;
                ls_prefetch_sa_row<PL>(v);
                ls_prefetch_sa_row<PL>(vl);
                return;
            }
            S1_EXIT_COUNT(true, s->lf_row_l == sentinel_index ? S1X_L_SENTINEL : S1X_L_ROW);
            v = 2 * l_pac - vl - (int64_t)(s->j - (int32_t)s->smem.m);
        } else {
            S1_EXIT_COUNT(true, S1X_K_ROW);
        }
    }
    // v = SA[k], where read[m..n] starts in the text; read base j = n + 1
    // faces text base v + (j - m). Keep v for SA resolution (ls_s1_sa_tag);
    // m is still the walk's start_pos here. The entries the walk pushes from
    // now on carry the tag (ls_s1_tag_prev); one already set by an earlier
    // compare of this walk stays on the entries pushed under it.
    if (s->s1_tag != 0) ls_s1_tag_prev(s);
    s->s1_tag   = ls_s1_sa_tag(v - (int64_t)s->smem.m);
    s->s1_first = s->numPrev;
    if (!MT) {
        if (s->s1_end_j != INT32_MAX) {
            S1_EXIT_COUNT(true, S1X_L_FINISH);
            S1_EXIT_COUNT(s->bsd_j != INT32_MAX && s->bsd_intv > 1 && s->bsd_j < s->s1_end_j, S1X_L_FINISH_BSD);
            ls_s1_finish(s, enc_qdb, s->s1_end_j);
            return;
        }
        // The l row's lf_off steps matched read bases [j, j + lf_off).
        s->j += (int32_t)s->lf_off;
    }
    const int64_t t = v + (int64_t)(s->j - (int32_t)s->smem.m);
    s->lf_row = t;
    s->phase  = PH_S1_CMP;
#ifdef ENABLE_PREFETCH
    if (MT) {
        // --meth (set_meth_s1_text): hint the original pac line of the first
        // base to compare.
        (void)pac;
        const int64_t u = t < ms1_l_pac ? t : 2 * ms1_l_pac - 1 - t;
        if (u >= 0 && u < ms1_l_pac) {
            const size_t si = ls_meth_seg(u);
            if (ms1_conv[si] <= 1)
                _mm_prefetch((const char *)&ms1_pac[(ms1_orig[si] + (u - ms1_start[si])) >> 2],
                             _MM_HINT_T0);
        }
        return;
    }
    // The bases still to compare span at most a couple of pac lines: hint the
    // first and the last (clamped to the text; the walk stops at its end).
    const int64_t tend = 2 * l_pac;
    int64_t t_last = t + (int64_t)(s->readlength - s->j) - 1;
    if (t_last > tend - 1) t_last = tend - 1;
    const int64_t t0 = t < tend ? t : tend - 1;
    const int64_t b0 = (t0 < l_pac ? t0 : tend - 1 - t0) >> 2;
    const int64_t b1 = (t_last < l_pac ? t_last : tend - 1 - t_last) >> 2;
    _mm_prefetch((const char *)&pac[b0], _MM_HINT_T0);
    _mm_prefetch((const char *)&pac[b1], _MM_HINT_T0);
#else
    (void)l_pac;
#endif
}

// Finish a unique match's forward walk by comparing read bases j.. with text
// bases lf_row.., and take the exit the base-at-a-time walk would take at the
// first base that ends it: the read's end (next_x stays readlength), a
// non-ACGT read base (next_x = j + 1), or a base the text does not continue
// with, the text's end (the sentinel) included (next_x = j). Every exit keeps
// the match (s = 1 >= min_intv) as the walk's last prev entry, with n = j - 1;
// k and s are those the walk would end with. l is left stale, as the backward
// phase's backwardExt_konly leaves it: nothing reads l after seeding.
template <bool MT>
void FMI_search::ls_s1_compare(BatchSlot *s, const uint8_t *enc_qdb,
                               const uint8_t *pac, int64_t l_pac)
{
    const uint8_t *q = enc_qdb + s->offset;
    const int32_t rl = s->readlength;
    const int32_t j = MT ? ls_meth_text_match(q, s->j, rl, s->lf_row)
                         : ls_text_match(q, s->j, rl, pac, l_pac, s->lf_row);
    if (MT && j < 0) {
        /* --meth: the compare reached a seed hole. The walk has not moved:
         * the driver steps the rest of it from read base s->j as the plain
         * forward walk does (the SA tag just set holds for the match it
         * keeps). */
        s->phase = PH_FWD;
        return;
    }
    ls_s1_finish(s, enc_qdb, j);
}

// The end of a unique match's forward walk at read base j, the first base that
// does not extend it (ls_s1_compare, or ls_s1_lf_step when the l row's steps
// found it): the read's end (next_x stays readlength), a non-ACGT read base
// (next_x = j + 1), or a base the text does not continue with, the text's end
// (the sentinel) included (next_x = j).
void FMI_search::ls_s1_finish(BatchSlot *s, const uint8_t *enc_qdb, int32_t j)
{
    const uint8_t *q = enc_qdb + s->offset;
    const int32_t rl = s->readlength;
    const int32_t next_x = j >= rl ? rl : q[j] > 3 ? j + 1 : j;
    /* A pending bwtSeed walk had s = 1 on read bases from the hand-off to
     * j - 1 and stops on the first of them at or past min_len - 1 when
     * 1 < max_intv (the step before the hand-off came before min_len - 1, or
     * ls_bsd_note would have recorded it), with this match's k as its seed;
     * otherwise it goes on from base j. */
    if (s->bsd_j != INT32_MAX) {
        if (s->bsd_intv > 1 && s->bsd_j < j) {
            BsdFirstWalk *r = s->bsd;
            r->k = s->smem.k;
            r->l = s->smem.l;
            r->s = 1;
            r->n = s->bsd_j;
            r->x = s->bsd_j + 1;
            s->bsd_j = INT32_MAX;
        } else {
            ls_bsd_resolve(s, enc_qdb, j);
        }
    }
    s->smem.n = j - 1;
    s->next_x = next_x;
    s->prev_top[-1 - s->numPrev] = s->smem;
    s->numPrev++;
    s->phase = PH_BWD_INIT;
}

// A walk's first forward visit when ls_init_slot planned table steps (jdp >= 2):
// the steps to depths 2..jdp, read[x + 1 .. x + jdp), each one as
// ls_advance_forward_step takes it, with the new interval read from the jump
// table instead of a backwardExt. A table entry is the interval the walk's own
// forward step reaches from the 1-base interval (seed_jump_children), and
// read[x .. x + jdp) is ACGT inside the read, so only the step's s < min_intv
// exit (phase 2's min_intv = s + 1 included) and the unique-match hand-off to
// PH_S1_LF can end the run early. Otherwise the slot steps on from depth
// jdp + 1 with the same prefetch as a forward step.
template <int PL>
void FMI_search::ls_advance_forward_table(BatchSlot *s, const uint8_t *enc_qdb,
                                          bool s1_text)
{
    const int32_t dp = s->jdp;
    const uint32_t code = s->jcode;
    const int32_t x = s->start_pos;
    const int32_t min_intv = s->min_intv;
    SmemIntv *const top = s->prev_top;
    int32_t numPrev = s->numPrev;
    SmemIntv cur = s->smem;
    s->jdp = 0;

    int64_t off = seed_jump_level_off(1);
    for (int32_t d = 2; d <= dp; d++) {
        off = off * 4 + 4;   // seed_jump_level_off(d)
        const SeedJumpEntry *e = seed_jump + off + (code >> (2 * (dp - d)));
        const int32_t j = x + d - 1;
        SmemIntv nw = cur;
        nw.k = e->k();
        nw.l = e->l();
        nw.s = e->s();
        nw.n = j;

        top[-1 - numPrev] = cur;
        numPrev += (nw.s != cur.s);

        if (nw.s < min_intv) {
            s->numPrev = numPrev;
            s->smem = cur;
            s->j = j;
            /* With a bwtSeed walk pending, min_intv is 1: s = 0 from here on. */
            if (s->bsd_j != INT32_MAX) ls_bsd_resolve(s, enc_qdb, j);
            s->next_x = j;
            s->phase = PH_BWD_INIT;
            return;
        }
        if (j >= s->bsd_j) {
            s->j = j;
            ls_bsd_note(s, nw.k, nw.l, nw.s);
        }
        cur = nw;
        if (s1_text && nw.s == 1 && s->readlength - (j + 1) >= LS_S1_MIN_REST) {
            s->numPrev = numPrev;
            s->smem = cur;
            s->j = j + 1;
            s->next_x = j + 1;
            s->lf_row   = nw.k;
            s->lf_row_l = nw.l;
            s->lf_off   = 0;
            s->s1_end_j = INT32_MAX;
            s->phase    = PH_S1_LF;
            ls_prefetch_sa_row<PL>(nw.k);
            ls_prefetch_sa_row<PL>(nw.l);
            return;
        }
    }
    s->numPrev = numPrev;
    s->smem = cur;
    s->j = x + dp;
    s->next_x = x + dp;
    s->phase = PH_FWD;
#ifdef ENABLE_PREFETCH
    _mm_prefetch(cp_line<PL>(cur.l), _MM_HINT_T0);
    _mm_prefetch(cp_line<PL>(cur.l + cur.s), _MM_HINT_T0);
#endif
}

// Between-phases housekeeping: point prev at the forward phase's entries and
// set up backward-phase cursors. The slot leaves as PH_BWD (ready for
// ls_advance_backward_step) or PH_DONE: with no forward entries, or with the
// start position at read base 0, where the backward outer loop cannot run, so
// the final prev[0] emit runs here. An N just left of the start position also
// ends the walk on its first backward visit; that visit runs the emit.
template <int PL>
void FMI_search::ls_prepare_backward(BatchSlot *s, int32_t minSeedLen)
{
    static_assert(sizeof(void *) != 8 || sizeof(BatchSlot) == 176,
                  "BatchSlot size changed: update the slot-size comments");
    // The forward phase is over: l is dead in every prev entry, so the ones
    // pushed under the unique-match tag take it there (ls_s1_sa_tag).
    if (s->s1_tag != 0) ls_s1_tag_prev(s);
    // The forward phase wrote its numPrev entries downward from prev_top, so
    // from the last one written they run in the reversed order the scalar path
    // makes by swapping. The backward phase's compaction writes prev[numCurr]
    // with numCurr <= p, at or below the entry it reads: inside the entries.
    s->prev = s->prev_top - s->numPrev;
    s->cur_j = s->readlength;
    s->j = s->start_pos - 1;  // first position for the backward outer loop

    if (s->numPrev == 0) {
        // Nothing to emit; scalar's final `if (numPrev != 0)` block is a no-op.
        s->phase = PH_DONE;
        s->ready = true;
        return;
    }
    if (s->j < 0) {
        // The backward outer loop cannot execute (start_pos == 0): run its
        // final prev[0] emit now, as ls_advance_backward_step's DONE would on
        // the slot's next visit, so the slot is refilled in this one.
        SmemIntv smem = s->prev[0];
        if ((smem.n - smem.m + 1) >= minSeedLen) {
            s->match_buf[s->match_count++] = smem_record(smem, (uint32_t)s->rid);
        }
        s->numPrev = 0;
        s->phase = PH_DONE;
        s->ready = true;
        return;
    }
#ifdef ENABLE_PREFETCH
    // The first backward step extends every prev entry from its k and k + s
    // checkpoint blocks. The forward step prefetched only the l side, so
    // without this no prev entry's k-side blocks get a hint. Hint every entry
    // into L1 now, a full pass of the other slots ahead of that step. A hint
    // only; nothing reads its result.
    for (int p = 0; p < s->numPrev; p++) {
        _mm_prefetch(cp_line<PL>(s->prev[p].k), _MM_HINT_T0);
        _mm_prefetch(cp_line<PL>(s->prev[p].k + s->prev[p].s), _MM_HINT_T0);
    }
#endif
    s->phase = PH_BWD;
}

// Advance one slot through ONE outer-j iteration of backward search.
// Mirrors the body of the scalar `for (j = x-1; j >= 0; j--)` outer loop
// in getSMEMsOnePosOneThread. On terminating conditions (numCurr == 0,
// j < 0 after decrement, or non-ACGT at j), runs the scalar's final
// prev[0] emit and transitions to PH_DONE.
/* ls_advance_backward_step's numPrev == 1 step on the compact layout, for query base a
 * (backwardExt_konly_rt: no per-base dispatch) and count form P (the paired counts of
 * --low-memory). Returns numCurr (0 or 1); the caller updates numPrev/j. */
template <bool P>
__attribute__((always_inline)) inline
int32_t FMI_search::ls_backward_one(BatchSlot *s, int a, int32_t minSeedLen)
{
    const CpView cpv = cp_view();
    SmemIntv smem = s->prev[0];
    SmemIntv newSmem = backwardExt_konly_rt<P>(cpv, count[a], smem, a);
    newSmem.m = s->j;
    if (newSmem.s < s->min_intv) {
        if ((smem.n - smem.m + 1) >= minSeedLen) {
            s->cur_j = s->j;
            s->match_buf[s->match_count++] = smem_record(smem, (uint32_t)s->rid);
        }
        return 0;
    }
    s->prev[0] = newSmem;
#ifdef ENABLE_PREFETCH
    _mm_prefetch((const char *)(&cp_planes[(newSmem.k) >> CP_SHIFT]), _MM_HINT_T0);
    _mm_prefetch((const char *)(&cp_planes[(newSmem.k + newSmem.s) >> CP_SHIFT]), _MM_HINT_T0);
#endif
    return 1;
}

/* ls_advance_backward_step's two general loops (numPrev > 1) on the compact
 * layout, for base A and count layout WIDE (or the base `a` at run time when A is
 * CP_CGT_RUNTIME; cp_step_dispatch). The slot's fields, the checkpoint state and count[a] are
 * held in locals: read through s and this, clang reloads them after every
 * prev[] store (the SMEM stores may alias them as far as it can tell). prev[]
 * and match_buf[] are driver-owned buffers that overlap neither the slot nor
 * the index, so this is byte-identical. Returns numCurr. */
template <int A, int W>
int32_t FMI_search::ls_backward_general(BatchSlot *s, SmemIntv *prev, int32_t numPrev, int32_t min_intv,
                                        int32_t j, int32_t minSeedLen, int64_t count_a, int a)
{
    const CpView cpv = cp_view();
    const CP_OCC_PLANES *const cpo = cpv.cp;
    int32_t numCurr = 0;
    int32_t curr_s = -1;   /* int32_t, as the loops have always kept it */
    int p;
    for (p = 0; p < numPrev; p++) {
        SmemIntv smem = prev[p];
        SmemIntv newSmem = backwardExt_konly_ab<A, W>(cpv, count_a, smem, a);
        newSmem.m = j;
        if ((newSmem.s < min_intv) && ((smem.n - smem.m + 1) >= minSeedLen)) {
            s->cur_j = j;
            s->match_buf[s->match_count++] = smem_record(smem, (uint32_t)s->rid);
            break;
        }
        if ((newSmem.s >= min_intv) && (newSmem.s != curr_s)) {
            curr_s = newSmem.s;
            prev[numCurr++] = newSmem;
#ifdef ENABLE_PREFETCH
            _mm_prefetch((const char *)(&cpo[(newSmem.k) >> CP_SHIFT]), _MM_HINT_T0);
            _mm_prefetch((const char *)(&cpo[(newSmem.k + newSmem.s) >> CP_SHIFT]), _MM_HINT_T0);
#endif
            break;
        }
    }
    p++;
    if (numCurr == 1) {
        /* As in ls_advance_backward_step's default-layout loops: from the first
         * survivor on every candidate survives, and until the first duplicate
         * a kept candidate is updated in its own slot. */
        SmemIntv *r = prev + p;
        SmemIntv *const end = prev + numPrev;
        SmemIntv *w = prev + 1;
        if (w == r) {
            for (; r < end; r++) {
                const SmemIntv newSmem = backwardExt_konly_ab<A, W>(cpv, count_a, *r, a);
                if (newSmem.s == curr_s) break;
                curr_s = newSmem.s;
                r->k = newSmem.k;
                r->s = newSmem.s;
                r->m = j;
#ifdef ENABLE_PREFETCH
                _mm_prefetch((const char *)(&cpo[(newSmem.k) >> CP_SHIFT]), _MM_HINT_T0);
                _mm_prefetch((const char *)(&cpo[(newSmem.k + newSmem.s) >> CP_SHIFT]), _MM_HINT_T0);
#endif
            }
            w = r;
            r += (r < end);
        }
        for (; r < end; r++) {
            SmemIntv newSmem = backwardExt_konly_ab<A, W>(cpv, count_a, *r, a);
            if (newSmem.s != curr_s) {
                curr_s = newSmem.s;
                newSmem.m = j;
                *w++ = newSmem;
#ifdef ENABLE_PREFETCH
                _mm_prefetch((const char *)(&cpo[(newSmem.k) >> CP_SHIFT]), _MM_HINT_T0);
                _mm_prefetch((const char *)(&cpo[(newSmem.k + newSmem.s) >> CP_SHIFT]), _MM_HINT_T0);
#endif
            }
        }
        return (int32_t)(w - prev);
    }
    for (; p < numPrev; p++) {
        SmemIntv smem = prev[p];
        SmemIntv newSmem = backwardExt_konly_ab<A, W>(cpv, count_a, smem, a);
        newSmem.m = j;
        if ((newSmem.s >= min_intv) && (newSmem.s != curr_s)) {
            curr_s = newSmem.s;
            prev[numCurr++] = newSmem;
#ifdef ENABLE_PREFETCH
            _mm_prefetch((const char *)(&cpo[(newSmem.k) >> CP_SHIFT]), _MM_HINT_T0);
            _mm_prefetch((const char *)(&cpo[(newSmem.k + newSmem.s) >> CP_SHIFT]), _MM_HINT_T0);
#endif
        }
    }
    return numCurr;
}

template <int PL>
void FMI_search::ls_advance_backward_step(BatchSlot *s,
                                          const uint8_t *enc_qdb,
                                          int32_t minSeedLen)
{
    if (s->j < 0) goto DONE;

    {
        int32_t numCurr = 0;
        int32_t curr_s = -1;
        uint8_t a = enc_qdb[s->offset + s->j];
        if (a > 3) goto DONE;

        if (PL) {
            /* The compact layout, with the same bookkeeping as the default
             * layout's code below. The numPrev == 1 path takes the base at run
             * time (ls_backward_one); for the general loops cp_step_dispatch
             * picks a step for the count layout and the base (on arm64, one
             * for A and one for any other base). */
            if (s->numPrev == 1) {
                numCurr = ls_backward_one<pl_pair(PL)>(s, a, minSeedLen);
                s->numPrev = numCurr;
                s->j--;
                if (numCurr == 0 || s->j < 0 || enc_qdb[s->offset + s->j] > 3) goto DONE;
                return;
            }
            SmemIntv *const prev = s->prev;
            const int32_t numPrev = s->numPrev;
            const int32_t min_intv = s->min_intv;
            const int32_t j = s->j;
            const int64_t count_a = count[a];
            numCurr = cp_step_dispatch<int32_t, pl_pair(PL)>(cp_wide, a,
                                                             LsBackwardGeneral{this, s, prev, numPrev, min_intv,
                                                                               j, minSeedLen, count_a});
            s->numPrev = numCurr;
            s->j = j - 1;
            if (numCurr == 0 || j == 0 || enc_qdb[s->offset + j - 1] > 3) goto DONE;
            return;
        }

        /* numPrev==1 straight-line path: the two-loop machinery and the curr_s
         * dedup collapse to a single element. Byte-identical. A hand-kept copy
         * of the general loops below (emit predicate, prefetch pair, numCurr/j--
         * bookkeeping): mirror any edit to that logic here, or numPrev==1 reads
         * (unique matches, the common case) silently diverge; the lockstep
         * parity test's Case 13 guards it. It keeps the member call and s->
         * reads on purpose: one step has no per-iteration reloads for the
         * general loops' hoisted locals to save. The compact layout runs two
         * more hand-kept copies of the same logic, ls_backward_one (this path)
         * and ls_backward_general (the loops below), kept separate so each
         * layout's step inlines into its own loop: mirror an edit in all four.
         * The final prev[0] emit (DONE below) has one more copy, in
         * ls_prepare_backward's start_pos == 0 exit. */
        if (s->numPrev == 1) {
            SmemIntv smem = s->prev[0];
            SmemIntv newSmem = backwardExt_konly_file(smem, a);
            newSmem.m = s->j;
            if (newSmem.s < s->min_intv) {
                if ((smem.n - smem.m + 1) >= minSeedLen) {
                    s->cur_j = s->j;
                    s->match_buf[s->match_count++] = smem_record(smem, (uint32_t)s->rid);
                }
                /* numCurr stays 0 */
            } else {
                s->prev[0] = newSmem;
#ifdef ENABLE_PREFETCH
                _mm_prefetch(cp_line<PL>(newSmem.k), _MM_HINT_T0);
                _mm_prefetch(cp_line<PL>(newSmem.k + newSmem.s), _MM_HINT_T0);
#endif
                numCurr = 1;
            }
            s->numPrev = numCurr;
            s->j--;
            if (numCurr == 0 || s->j < 0 || enc_qdb[s->offset + s->j] > 3) goto DONE;
            return;
        }

        /* The slot's fields, cp_occ and count[a] are read once into locals for
         * the two general loops, and numPrev / j written back once after them.
         * Read through s and this, clang reloads them after every prev[] store
         * (the SMEM stores may alias them as far as it can tell), an extra L1
         * load ahead of each prev[p] load, compare and prefetch. prev[] and
         * match_buf[] are driver-owned buffers that overlap neither the slot nor
         * the index, so this is byte-identical. The index is held as base a's
         * column (cp_col), one register for cp_occ and a: with both, x86 kept
         * a and count[a] on the stack and reloaded them for every candidate.
         * Each prefetch names a's count in the block, on the line the block
         * starts (blocks are line-sized and line-aligned). */
        SmemIntv *const prev = s->prev;
        const int32_t numPrev = s->numPrev;
        const int32_t min_intv = s->min_intv;
        const int32_t j = s->j;
        const char *const pa = cp_col(cp_occ, a);
        const int64_t count_a = count[a];
        int p;
        for (p = 0; p < numPrev; p++) {
            SmemIntv smem = prev[p];
            SmemIntv newSmem = backwardExt_konly_col(pa, count_a, smem);
            newSmem.m = j;
            if ((newSmem.s < min_intv) && ((smem.n - smem.m + 1) >= minSeedLen)) {
                s->cur_j = j;
                s->match_buf[s->match_count++] = smem_record(smem, (uint32_t)s->rid);
                break;
            }
            if ((newSmem.s >= min_intv) && (newSmem.s != curr_s)) {
                curr_s = newSmem.s;
                prev[numCurr++] = newSmem;
#ifdef ENABLE_PREFETCH
                _mm_prefetch(cp_col_blk(pa, newSmem.k), _MM_HINT_T0);
                _mm_prefetch(cp_col_blk(pa, newSmem.k + newSmem.s), _MM_HINT_T0);
#endif
                break;
            }
        }
        p++;
        if (numCurr == 1) {
            /* The candidates are one start position extended to shorter and
             * shorter right ends, so each one's interval holds the one before
             * it, and so do their extensions by the same base: s never falls
             * along prev, and from the first survivor on every candidate
             * survives (s >= min_intv needs no test). A survivor is kept only
             * with a new s. Until the first duplicate a kept candidate is its
             * own slot (the write head is the read cursor), so only k, s and
             * m are stored, not the whole SMEM. */
            SmemIntv *r = prev + p;
            SmemIntv *const end = prev + numPrev;
            SmemIntv *w = prev + 1;
            if (w == r) {
                for (; r < end; r++) {
                    const SmemIntv newSmem = backwardExt_konly_col(pa, count_a, *r);
                    if (newSmem.s == curr_s) break;
                    curr_s = newSmem.s;
                    r->k = newSmem.k;
                    r->s = newSmem.s;
                    r->m = j;
#ifdef ENABLE_PREFETCH
                    _mm_prefetch(cp_col_blk(pa, newSmem.k), _MM_HINT_T0);
                    _mm_prefetch(cp_col_blk(pa, newSmem.k + newSmem.s), _MM_HINT_T0);
#endif
                }
                w = r;               // the duplicate (dropped) or the end
                r += (r < end);
            }
            for (; r < end; r++) {
                SmemIntv newSmem = backwardExt_konly_col(pa, count_a, *r);
                if (newSmem.s != curr_s) {
                    curr_s = newSmem.s;
                    newSmem.m = j;
                    *w++ = newSmem;
#ifdef ENABLE_PREFETCH
                    _mm_prefetch(cp_col_blk(pa, newSmem.k), _MM_HINT_T0);
                    _mm_prefetch(cp_col_blk(pa, newSmem.k + newSmem.s), _MM_HINT_T0);
#endif
                }
            }
            numCurr = (int32_t)(w - prev);
        } else {
            for (; p < numPrev; p++) {
                SmemIntv smem = prev[p];
                SmemIntv newSmem = backwardExt_konly_col(pa, count_a, smem);
                newSmem.m = j;
                if ((newSmem.s >= min_intv) && (newSmem.s != curr_s)) {
                    curr_s = newSmem.s;
                    prev[numCurr++] = newSmem;
#ifdef ENABLE_PREFETCH
                    _mm_prefetch(cp_col_blk(pa, newSmem.k), _MM_HINT_T0);
                    _mm_prefetch(cp_col_blk(pa, newSmem.k + newSmem.s), _MM_HINT_T0);
#endif
                }
            }
        }
        s->numPrev = numCurr;
        s->j = j - 1;          // advance for the next outer step
        /* End now when the next step would end without extending: no
         * candidate left, the read's start, or an N. That step's checks run
         * here and the slot is refilled in this visit instead of the next. */
        if (numCurr == 0 || j == 0 || enc_qdb[s->offset + j - 1] > 3) goto DONE;
        return;                // stay in PH_BWD; next call continues
    }

DONE:
    // Scalar end-of-function final prev[0] emit (lines ~650-659 of scalar).
    if (s->numPrev != 0) {
        SmemIntv smem = s->prev[0];
        if ((smem.n - smem.m + 1) >= minSeedLen) {
            s->match_buf[s->match_count++] = smem_record(smem, (uint32_t)s->rid);
        }
        s->numPrev = 0;
    }
    s->phase = PH_DONE;
    s->ready = true;
}
// ===== End lockstep SMEM batching =====

// ===== Lockstep bwtSeed batching =====
// Per-slot state for the forward-only bwtSeed walk. Mirrors the locals of
// the scalar bwtSeedStrategyAllPosOneThread inner-j loop, plus an outer-x
// cursor. Each slot owns the entire scalar `while (x < x_end)` outer
// loop — outer transitions are handled inline in bsd_advance_step (Heng
// review action: don't burn a stepping-pass on outer-only housekeeping
// when the inner-j loop is shallow, which is exactly bwtSeed's regime).
//
// match_buf[] is a per-slot accumulator flushed in input order; sized
// by the driver from the batch's max_readlength.
enum BwtSeedPhase : uint8_t {
    BSD_FWD  = 0,  // in active inner-j extension (s->j is next j to step; a walk
                   // that ends starts the next one on the same visit, bsd_start_walk)
    BSD_DONE = 1,  // slot retired; match_buf ready for in-order flush
};

// Per-thread cache for the lockstep bwtSeed driver's match_buf[]. RAII
// wrapper parallels LockstepSmemCache above; released at thread exit so
// LSan stays quiet (issue #116 family). Tracked separately from the SMEM
// cache because the access pattern is different (single buffer, not
// prev/match pair) and the watermark can move independently.
struct LockstepBwtSeedCache {
    SMEM  *match    = nullptr;
    size_t per_slot = 0;
    int32_t n_slots = 0;   // lockstep width the buffer was sized for
    ~LockstepBwtSeedCache() {
        if (match != nullptr) _mm_free(match);
    }
};

// The calling thread's lockstep bwtSeed cache for checkpoint layout PL, shared
// by the forward and right-to-left drivers (both BWD instantiations), so a
// thread that runs both keeps one match buffer per layout, not two.
template <int PL>
static LockstepBwtSeedCache &lockstep_bwtseed_cache()
{
    static thread_local LockstepBwtSeedCache cache;
    return cache;
}

struct FMI_search::BwtSeedSlot {
    int32_t input_idx;     // index into the caller's input arrays; doubles as the records' rid
    int32_t max_intv;      // max_intv_array[input_idx] cached at init
    int32_t readlength;    // seq_[input_idx].l_seq
    int32_t offset;        // query_cum_len_ar[input_idx]

    SmemIntv smem;         // current SA interval; m fixed at outer-x init
    int32_t x;             // outer cursor: position of current smem's seed base
    int32_t j;             // inner cursor: next j to step; j < 0 = retired, or between walks (bsd_start_walk)
    int32_t x_end;         // first x from which no walk can emit (bsd_init_slot)

    BwtSeedPhase phase;
    int32_t match_count;
    bool    ready;

    // The walk finds the interval of its first minSeedLen bases right to left
    // (bsd_plan_jump, BWD drivers only): smem.k and smem.s are the interval of
    // read[j .. x + minSeedLen), and each visit takes one k-only backward step
    // to j - 1, down to x. smem.l is not kept up to date meanwhile. Sits in
    // ready's padding, so the slot is the same size with or without it.
    bool    bwd;

    // The read's last walk went on past minSeedLen bases: its interval there
    // still had max_intv rows or more (a repeat), which a right-to-left start
    // only finds out after minSeedLen - jd steps it then has to redo forward.
    // Repeats cluster within a read, so the next walk starts forward instead
    // (bsd_plan_jump), and a forward walk that ends at minSeedLen bases clears
    // it. Scheduling only: either start gives the same seeds. BWD drivers
    // only; also in ready's padding.
    bool    fwd;

    SMEM   *match_buf;     // -> thread-local cache slice, sized = max_readlength

    // Jump-table entry for read[x .. x + jd), planned (and prefetched) when the
    // walk started at x and taken on the slot's next visit; NULL = step. With
    // bwd set it is instead the entry for the walk's last jd bases up to
    // length minSeedLen, read[x + minSeedLen - jd .. x + minSeedLen).
    const SeedJumpEntry *jump;
};

// First x from which no bwtSeed walk can emit. A walk from x emits only at a
// step whose length n - m + 1 is at least minSeedLen, and its last possible
// step ends at the read's last base, so a walk starting at
// x >= readlength - minSeedLen + 1 never emits, nor does any walk after it.
// minSeedLen <= 1 keeps the read end as the bound, so no walk starts past the
// read. -k is parsed to 1..65535, so from the CLI only -k 1 takes that branch;
// a library caller can still pass 0 or below. Shared by the scalar and lockstep drivers.
static inline int32_t bwtseed_x_end(int32_t readlength, int32_t minSeedLen)
{
    return minSeedLen > 1 ? readlength - minSeedLen + 1 : readlength;
}

// Same-slot T0 prefetch for the next inner-j step. The bwtSeed walk is
// forward-only: bsd_advance_step swaps k<->l and calls backwardExt on the
// swapped interval, so the next occ read lands in cp_occ at (smem.l >> CP_SHIFT)
// and ((smem.l + smem.s) >> CP_SHIFT) — i.e. sp and ep of the swapped interval,
// NOT smem.k. Prefetching smem.k (the un-swapped field) targets the wrong lines,
// so every continuation-step prefetch was a no-op and each step paid full cp_occ
// latency. smem.s is unchanged by the k<->l swap.
template <int PL>
void FMI_search::bsd_prefetch_cp_occ(const BwtSeedSlot *s)
{
#ifdef ENABLE_PREFETCH
    _mm_prefetch(cp_line<PL>(s->smem.l), _MM_HINT_T0);
    _mm_prefetch(cp_line<PL>(s->smem.l + s->smem.s), _MM_HINT_T0);
#else
    (void)s;
#endif
}

// Plan the jump for a walk that starts at s->x (smem already the 1-base
// interval, j = x + 1), and prefetch the entry the slot's next visit reads.
//
// The walk cannot end before it is minSeedLen long except at an N or the read
// end, and it ends at that length unless the interval there still has
// max_intv rows or more. So when read[x .. x + minSeedLen) is all ACGT, the
// walk first finds that interval right to left (s->bwd): the entry for its
// last jd bases, then minSeedLen - jd k-only backward steps (bsd_advance_step),
// each cheaper than a forward step (no l, no counts of the other bases). An
// empty interval on the way, or fewer than max_intv rows at x, ends the walk
// exactly where the forward walk would end it: at base x + minSeedLen - 1,
// with the same seed (rid, m, n, k, s) when s > 0. Only a walk whose interval
// is still max_intv rows or more walks forward, from the jump below.
// max_intv <= 0 never takes the backward search: no interval is below it, so
// such a walk never ends at minSeedLen. Nor does a walk whose read's last walk
// went past minSeedLen (s->fwd): it would likely do the same, and then the
// backward steps are thrown away. Only the BWD instantiation does any of
// this (g_bwtseed_bwd_start, lockstep_width.h); BWD = false is the forward walk
// alone.
//
// Otherwise, when read[x .. x + jd) is jd ACGT bases, point s->jump at that
// string's entry in the level-jd table jlev (the walk's state after jd - 1
// forward steps). Otherwise s->jump stays NULL and the walk steps from x as
// before, reaching the N or the read end exactly as it did. The read-end
// checks cannot fire for a walk that starts before x_end (bsd_init_slot),
// since jd <= minSeedLen - 1 (clamped in bwtSeedStrategyAllPosOneThread_lockstep);
// they keep the read in bounds anyway.
template <bool BWD>
void FMI_search::bsd_plan_jump(BwtSeedSlot *s, const uint8_t *enc_qdb,
                               const SeedJumpEntry *jlev, int32_t jd)
{
    if (BWD) {
        /* minSeedLen from the slot's x_end (bwtseed_x_end): a jump plan needs
         * jd >= 2, so minSeedLen >= 3 > 1 and x_end = readlength - minSeedLen + 1.
         * Derived here rather than passed in, and kept inside this block, so the
         * forward-only (BWD = false) callers keep the code they had without it. */
        const int32_t minSeedLen = s->readlength - s->x_end + 1;
        const uint8_t *q = enc_qdb + s->offset + s->x;
        uint32_t any;
        if (!s->fwd && s->max_intv > 0 && s->x + minSeedLen <= s->readlength) {
            const uint32_t head = seed_run_non_acgt(q + 1, minSeedLen - jd - 1);
            const uint32_t code = seed_jump_pack(q + minSeedLen - jd, jd, &any);
            if ((head | any) < 4) {
                s->jump = jlev + code;
                s->bwd  = true;
                seed_jump_prefetch(s->jump);
                return;
            }
        }
    }
    if (s->x + jd > s->readlength) return;
    const uint8_t *q = enc_qdb + s->offset + s->x;
    uint32_t any;
    const uint32_t code = seed_jump_pack(q, jd, &any);
    if (any >= 4) return;   // some base >= 4 (N): the walk stops there
    s->jump = jlev + code;
    seed_jump_prefetch(s->jump);
}

// Initialize a fresh slot for the given input read. Scans forward from
// x=0 for the first ACGT base (matching the scalar's outer while-loop
// skipping non-ACGT) and either enters BSD_FWD with smem seeded (and its
// jump planned, bsd_plan_jump), or goes straight to BSD_DONE when no walk left
// in the read can emit. With a hint, a read whose first walk the SMEM pass
// recorded starts after that walk instead.
//
// No walk from x_end on can emit (bwtseed_x_end): it would only step to an N
// or the read end. The slot retires as soon as its cursor reaches x_end (here,
// at the outer seek, or where a walk ends in bsd_advance_step) instead of
// walking there.
template <bool BWD>
void FMI_search::bsd_init_slot(BwtSeedSlot *s,
                               int32_t input_idx,
                               const int32_t *max_intv_array,
                               const bseq1_t *seq_,
                               const int32_t *query_cum_len_ar,
                               const uint8_t *enc_qdb,
                               const SeedJumpEntry *jlev, int32_t jd,
                               int32_t minSeedLen,
                               const BsdFirstWalkHint *bsd_hint)
{
    s->input_idx   = input_idx;
    s->max_intv    = max_intv_array[input_idx];
    s->readlength  = seq_[input_idx].l_seq;
    s->offset      = query_cum_len_ar[input_idx];
    s->match_count = 0;
    s->ready       = false;
    s->jump        = nullptr;
    if (BWD) s->bwd = s->fwd = false;
    s->x_end       = bwtseed_x_end(s->readlength, minSeedLen);

    int32_t x = 0;
    /* The SMEM pass recorded this read's first walk (BsdFirstWalk): emit its
     * seed and go on where it ended, as the walk itself would. */
    if (bsd_hint != nullptr) {
        const BsdFirstWalk *r = &bsd_hint->rec[input_idx];
        if (r->x > 0 && s->max_intv == bsd_hint->max_intv) {
            if (r->s > 0) {
                /* r->l is a row (>= 0), so the record is untagged:
                 * get_sa_entries_prefetch reads the tag from l */
                s->smem.m   = 0;
                s->smem.n   = r->n;
                s->smem.k   = r->k;
                s->smem.l   = r->l;
                s->smem.s   = r->s;
                s->match_buf[s->match_count++] = smem_record(s->smem, (uint32_t)input_idx);
                /* that walk is this read's last one: as bsd_advance_step sets it */
                if (BWD) s->fwd = (int32_t)r->n + 1 > minSeedLen;
            }
            x = r->x;
        }
    }
    while (x < s->x_end && enc_qdb[s->offset + x] >= 4) x++;
    s->x = x;
    if (x >= s->x_end) {
        s->phase = BSD_DONE;
        s->ready = true;
        return;
    }
    uint8_t a = enc_qdb[s->offset + x];
    s->smem.m   = x;   // l below is a row (>= 0): no SA tag (get_sa_entries_prefetch)
    s->smem.n   = x;
    s->smem.k   = count[a];
    s->smem.l   = count[3 - a];
    s->smem.s   = count[a + 1] - count[a];
    s->j        = x + 1;
    s->phase    = BSD_FWD;
    if (jd > 0) bsd_plan_jump<BWD>(s, enc_qdb, jlev, jd);
}

// Start a slot's next walk, from the first ACGT base at or after s->x (N runs
// are skipped inline, as the scalar does; they are rare in Illumina data).
// From x_end on no walk can emit (bsd_init_slot), so the slot retires there.
// Otherwise smem becomes that base's interval and the walk's jump is planned
// (bsd_plan_jump). Called on the visit that ends the previous walk, so that
// visit also issues the next walk's jump-table prefetch instead of leaving
// both to a visit of their own. Returns true when the visit has nothing left
// to do (retired, or a jump planned for the next visit) and false when the
// walk's first inner-j step may run; its blocks are hinted then, as
// bsd_init_slot's caller does.
template <int PL, bool BWD>
bool FMI_search::bsd_start_walk(BwtSeedSlot *s, const uint8_t *enc_qdb,
                                const SeedJumpEntry *jlev, int32_t jd)
{
    while (s->x < s->x_end && enc_qdb[s->offset + s->x] >= 4) s->x++;
    if (s->x >= s->x_end) {
        s->j     = -1;
        s->phase = BSD_DONE;
        s->ready = true;
        return true;
    }
    uint8_t a = enc_qdb[s->offset + s->x];
    s->smem.m   = s->x;
    s->smem.n   = s->x;
    s->smem.k   = count[a];
    s->smem.l   = count[3 - a];
    s->smem.s   = count[a + 1] - count[a];
    s->j        = s->x + 1;
    if (jd > 0) {
        bsd_plan_jump<BWD>(s, enc_qdb, jlev, jd);
        if (s->jump != nullptr) return true;   // jump on the next visit
    }
    bsd_prefetch_cp_occ<PL>(s);
    return false;
}

// The cp_occ lines of the k-only backward step from smem: rows k and k + s.
template <int PL>
void FMI_search::bsd_prefetch_cp_occ_k(const BwtSeedSlot *s)
{
#ifdef ENABLE_PREFETCH
    _mm_prefetch(cp_line<PL>(s->smem.k), _MM_HINT_T0);
    _mm_prefetch(cp_line<PL>(s->smem.k + s->smem.s), _MM_HINT_T0);
#else
    (void)s;
#endif
}

// Advance one slot by one unit of work. Does one cp_occ access per call when
// the slot is active, so the lockstep pipeline keeps uniform per-pass memory
// parallelism (Heng action 2a — collapse outer transition into the step
// function rather than burning a stepping-pass on housekeeping), except at a
// walk's start when a jump is planned: that visit only prefetches the jump
// table entry, and the next one loads it in place of the walk's first
// jd - 1 steps. A walk whose interval is empty makes no cp_occ access: its
// visit scans the read's bases to the walk's end instead (below).
//
// The semantics are identical to the scalar bwtSeedStrategyAllPosOneThread
// inner-j body + outer-x advancement:
//   for(j = x+1; j < readlength; j++) {
//       next_x = j+1; a = enc_qdb[offset + j];
//       if (a < 4) {
//           SMEM newSmem = forward-ext(smem, 3-a); newSmem.n = j;
//           smem = newSmem;
//           if (s < max_intv && (n - m + 1) >= minSeedLen) {
//               if (s > 0) emit smem;
//               break;
//           }
//       } else { break; }
//   }
//   x = next_x;
template <int PL, bool BWD>
void FMI_search::bsd_advance_step(BwtSeedSlot *s,
                                  const uint8_t *enc_qdb,
                                  int32_t minSeedLen,
                                  const SeedJumpEntry *jlev, int32_t jd)
{
    // A walk's right-to-left start (bsd_plan_jump), one visit: first the jump
    // entry of its last jd bases, read[j .. x + minSeedLen); then one k-only
    // backward step per visit, to the interval of read[j - 1 .. x + minSeedLen).
    // An empty interval stays empty, so the walk ends at x + minSeedLen - 1
    // unemitted, as the forward walk would. At j == x it is the interval the
    // forward walk tests first: fewer than max_intv rows ends the walk there
    // with that seed (k and s are the forward walk's; l is stale, which nothing
    // after seeding reads), and otherwise the walk goes forward from its jump
    // at x. The three exits that end the walk share one copy of the next
    // walk's start.
    if (BWD && s->bwd) {
        if (s->jump != nullptr) {
            const SeedJumpEntry e = *s->jump;
            s->jump   = nullptr;
            s->smem.k = e.k();
            s->smem.s = e.s();
            s->j      = s->x + minSeedLen - jd;
            if (s->smem.s != 0) {
                bsd_prefetch_cp_occ_k<PL>(s);
                return;
            }
        } else {
            const int32_t j = --s->j;
            s->smem = bwd_step_konly_t<PL>(s->smem, enc_qdb[s->offset + j]);
            if (s->smem.s != 0) {   // on s == 0, k is stale: never read
                if (j > s->x) {
                    bsd_prefetch_cp_occ_k<PL>(s);
                    return;
                }
                if (s->smem.s >= s->max_intv) {
                    s->bwd = false;
                    s->fwd = true;   // the read's next walk starts forward
                    uint32_t any;
                    s->jump = jlev + seed_jump_pack(enc_qdb + s->offset + s->x, jd, &any);
                    seed_jump_prefetch(s->jump);
                    return;
                }
                s->smem.n = s->x + minSeedLen - 1;
                s->match_buf[s->match_count++] = smem_record(s->smem, (uint32_t)s->input_idx);
            }
        }
        // End the start where the forward walk would have ended: at its base
        // x + minSeedLen - 1 (bsd_plan_jump), and start the next walk.
        s->bwd = false;
        s->x += minSeedLen;
        bsd_start_walk<PL, true>(s, enc_qdb, jlev, jd);
        return;
    }

    // Jump planned when this walk started at x (prefetched then): the interval
    // of read[x .. x + jd), the state the walk reaches after jd - 1 steps, none
    // of which can exit (length < minSeedLen, no N, inside the read).
    if (s->jump != nullptr) {
        const SeedJumpEntry e = *s->jump;
        s->jump   = nullptr;
        s->smem.k = e.k();
        s->smem.l = e.l();
        s->smem.s = e.s();
        s->smem.n = s->x + jd - 1;
        s->j      = s->x + jd;
        bsd_prefetch_cp_occ<PL>(s);
        return;
    }

    // Outer seek: a walk that ended starts the next one at once
    // (bsd_start_walk), so j < 0 is not seen here today; kept so a slot left
    // between walks still starts its next one. Falls through to one inner-j
    // step when no jump is planned.
    if (s->j < 0 && bsd_start_walk<PL, BWD>(s, enc_qdb, jlev, jd)) return;

    // An empty interval stays empty: every later forward step gives s == 0, which is below
    // max_intv and never emitted, so the walk's end depends only on the read. Find it by
    // scanning bases, with no FM steps: the first j that reaches the read's end, an N, or
    // minSeedLen (the same checks, in the same order, as the steps below).
    if (s->smem.s == 0 && s->max_intv > 0) {
        int32_t j = s->j;
        while (j < s->readlength && enc_qdb[s->offset + j] < 4 &&
               (j - s->smem.m + 1) < minSeedLen)
            j++;
        if (j >= s->readlength) {
            s->x = s->readlength;
        } else {
            s->x = j + 1;   // an N at j, or the walk reached minSeedLen at j without a match
        }
        if (BWD) s->fwd = false;   // empty before minSeedLen bases: no repeat here
        bsd_start_walk<PL, BWD>(s, enc_qdb, jlev, jd);
        return;
    }

    // Inner-j step.
    if (s->j >= s->readlength) {
        // Scalar: inner for-loop exhausted; next_x stays at last iteration's
        // j+1 = readlength, at or past x_end, so the slot retires now.
        s->x = s->readlength;
        s->j = -1;
        s->phase = BSD_DONE;
        s->ready = true;
        return;
    }

    uint8_t a = enc_qdb[s->offset + s->j];
    if (a >= 4) {
        // Scalar: non-ACGT in inner-j sets next_x = j+1 and breaks. A walk
        // ending at x_end or past it is the read's last (bsd_init_slot).
        s->x = s->j + 1;
        bsd_start_walk<PL, BWD>(s, enc_qdb, jlev, jd);
        return;
    }

    // Forward extension = backward extension on the BWT of the reverse
    // complement: swap k <-> l around backwardExt(., 3-a) and swap back.
    SmemIntv newSmem = forwardExt_t<PL>(s->smem, a);
    newSmem.n = s->j;

    if ((newSmem.s < s->max_intv) && ((newSmem.n - newSmem.m + 1) >= minSeedLen)) {
        if (newSmem.s > 0) {
            s->match_buf[s->match_count++] = smem_record(newSmem, (uint32_t)s->input_idx);
        }
        // Past minSeedLen bases: the interval there had max_intv rows or more.
        if (BWD) s->fwd = (int32_t)(newSmem.n - newSmem.m + 1) > minSeedLen;
        s->x = s->j + 1;
        bsd_start_walk<PL, BWD>(s, enc_qdb, jlev, jd);
        return;
    }

    s->smem = newSmem;
    s->j++;
    bsd_prefetch_cp_occ<PL>(s);
}
// ===== End lockstep bwtSeed batching =====

void FMI_search::getSMEMsAllPosOneThread(uint8_t *enc_qdb,
                                         int32_t *min_intv_array,
                                         int32_t *rid_array,
                                         int32_t numReads,
                                         int32_t batch_size,
                                         const bseq1_t *seq_,
                                         int32_t *query_cum_len_ar,
                                         int32_t max_readlength,
                                         int32_t minSeedLen,
                                         SMEM *matchArray,
                                         int64_t *__numTotalSmem,
                                         BsdFirstWalkHint *bsd_hint)
{
    size_t query_pos_bytes = (size_t)numReads * sizeof(int32_t);
    int32_t *query_pos_array = (int32_t *)_mm_malloc(query_pos_bytes, 64);
    assert_not_null(query_pos_array, query_pos_bytes, query_pos_bytes);

    int32_t i;
    for(i = 0; i < numReads; i++)
        query_pos_array[i] = 0;
    /* Mark every read's BsdFirstWalk unrecorded before round 1, so a record
     * the bwtSeed pass trusts (x > 0) is always this call's. Only the lockstep
     * forward walk records one; other builds leave them all unrecorded. */
    if (bsd_hint != nullptr)
        for(i = 0; i < numReads; i++)
            bsd_hint->rec[rid_array[i]].x = -1;

    int32_t numActive = numReads;
    (*__numTotalSmem) = 0;

    do
    {
        int32_t head = 0;
        int32_t tail = 0;
        for(head = 0; head < numActive; head++)
        {
            int readlength = seq_[rid_array[head]].l_seq;
            if(query_pos_array[head] < readlength)
            {
                rid_array[tail] = rid_array[head];
                query_pos_array[tail] = query_pos_array[head];
                min_intv_array[tail] = min_intv_array[head];
                tail++;
            }
        }
#if SMEM_LOCKSTEP_N > 1
        getSMEMsOnePosOneThread_lockstep(enc_qdb,
                                         query_pos_array,
                                         min_intv_array,
                                         rid_array,
                                         tail,
                                         batch_size,
                                         seq_,
                                         query_cum_len_ar,
                                         max_readlength,
                                         minSeedLen,
                                         matchArray,
                                         __numTotalSmem,
                                         bsd_hint);
        // Only the first round's walks start at query position 0.
        bsd_hint = nullptr;
#else
        getSMEMsOnePosOneThread(enc_qdb,
                                query_pos_array,
                                min_intv_array,
                                rid_array,
                                tail,
                                batch_size,
                                seq_,
                                query_cum_len_ar,
                                max_readlength,
                                minSeedLen,
                                matchArray,
                                __numTotalSmem);
#endif
        numActive = tail;
    } while(numActive > 0);

    _mm_free(query_pos_array);
}

template <int PL, bool MT>
void FMI_search::getSMEMsOnePosOneThread_lockstep_t(uint8_t *enc_qdb,
                                                   int32_t *query_pos_array,
                                                   int32_t *min_intv_array,
                                                   int32_t *rid_array,
                                                   int32_t numReads,
                                                   int32_t batch_size,
                                                   const bseq1_t *seq_,
                                                   int32_t *query_cum_len_ar,
                                                   int32_t max_readlength,
                                                   int32_t minSeedLen,
                                                   SMEM *matchArray,
                                                   int64_t *__numTotalSmem,
                                                   BsdFirstWalkHint *bsd_hint)
{
    (void)batch_size;

    if (numReads == 0) return;

    const int32_t N = g_smem_lockstep_n;
    // slots[] is a fixed SMEM_LOCKSTEP_N_MAX stack array indexed in [0, N);
    // the env parser and the host default clamp to that range, but a direct
    // g_smem_lockstep_n write (e.g. a test) could exceed it -- guard the bound.
    xassert(N >= 1 && N <= SMEM_LOCKSTEP_N_MAX,
            "g_smem_lockstep_n out of range [1, SMEM_LOCKSTEP_N_MAX]");
    // LISA trick #4: hybrid SoA layout. `slots[]` holds only the small hot
    // state (176 B per slot: ~2.8 KB at N=16, ~5.6 KB at N=32; see BatchSlot).
    // Bulk per-slot buffers (prev/match_buf) live separately and are reused
    // across calls via thread_local caches sized from the batch's
    // max_readlength so reads of any length fit (see issue #44 / PR #55).
    //
    // The outer driver getSMEMsAllPosOneThread runs this in a do/while
    // loop, so allocating per-call (~2*N*max_readlength*sizeof(SMEM) ≈
    // 384 KB at N=8, max_readlength=1500) imposed measurable allocator
    // pressure. Cache per-thread (so OMP workers don't share) and grow
    // monotonically — max_readlength is bounded by the driver batch and
    // increases rarely in practice.
    //
    // TODO(memory): the cache only grows. For mixed-length workloads (e.g.
    // a single ONT-class read with max_readlength≈1e6 mid-stream — sized
    // to ~640 MB per thread, ~10 GB across 16 OMP workers — followed by
    // short reads), the high-water mark is held until thread exit.
    // Acceptable for the smoke1M Illumina PE150 benchmark (max_readlength≈
    // 150 → ~38 KB/thread). Revisit if a streaming aligner or long-running
    // service pipeline appears: gate the realloc on a configured upper
    // bound (e.g. MAX_SMEM_PER_SLOT) or shrink when cache.per_slot greatly
    // exceeds the current batch.
    /* Fixed-size on the stack (compile-time MAX); only the first N are used,
     * where N = g_smem_lockstep_n is the runtime width resolved at startup
     * (env pin, opt-in probe, host-tuned default, or compile-time default). */
    BatchSlot slots[SMEM_LOCKSTEP_N_MAX] = {};
    static thread_local LockstepSmemCache cache;
    /* The unique-match text compare (ls_s1_*) runs only when the index's
     * reference is at hand (s1_text_available); otherwise the forward walk
     * steps every base. */
    const bool s1_text = s1_text_available();
    /* MT (--meth, set_meth_s1_text) reads the text through the original pac
     * instead (ls_meth_text_match). */
    const uint8_t *s1_pac = s1_text && !MT ? idx->pac : nullptr;
    const int64_t s1_l_pac = s1_text && !MT ? idx->bns->l_pac : 0;
    const size_t per_slot_smems = (size_t)max_readlength;
    if (per_slot_smems > cache.per_slot || N > cache.n_slots) {
        if (cache.prev  != nullptr) _mm_free(cache.prev);
        if (cache.match != nullptr) _mm_free(cache.match);
        // Grow on EITHER dimension: g_smem_lockstep_n (N) can rise after first
        // use (BWA3_SMEM_LOCKSTEP_N / the MLP probe / the host default, or a
        // direct write in a test), and sizing only on per_slot
        // would leave slots[N-1] pointing past the allocation.
        const size_t alloc_slots = (size_t)(N > cache.n_slots ? N : cache.n_slots);
        const size_t alloc_per   = per_slot_smems > cache.per_slot ? per_slot_smems : cache.per_slot;
        /* prev holds SmemIntv and match SMEM, which have the same size, so one
         * byte count sizes both. */
        static_assert(sizeof(SmemIntv) == sizeof(SMEM), "prev and match slots are one size");
        const size_t total_slot_bytes = alloc_slots * alloc_per * sizeof(SmemIntv);
        cache.prev  = (SmemIntv *)_mm_malloc(total_slot_bytes, 64);
        assert_not_null(cache.prev, total_slot_bytes, total_slot_bytes);
        cache.match = (SMEM *)_mm_malloc(total_slot_bytes, 64);
        assert_not_null(cache.match, total_slot_bytes, (size_t)2 * total_slot_bytes);
        cache.per_slot = alloc_per;
        cache.n_slots  = (int32_t)alloc_slots;
    }
    for (int32_t s = 0; s < N; s++) {
        // The forward phase writes below prev_top; ls_prepare_backward moves
        // prev to its last entry, so the base set here is only a defined value.
        slots[s].prev      = cache.prev  + (size_t)s * cache.per_slot;
        slots[s].prev_top  = cache.prev  + (size_t)(s + 1) * cache.per_slot;
        slots[s].match_buf = cache.match + (size_t)s * cache.per_slot;
    }

    // Seed the first min(N, numReads) slots.
    int32_t initial = (numReads < N) ? numReads : N;
    for (int32_t s = 0; s < initial; s++) {
        ls_init_slot(&slots[s], s, query_pos_array, min_intv_array,
                     rid_array, seq_, query_cum_len_ar, enc_qdb, bsd_hint);
        if (slots[s].phase == PH_FWD) ls_prefetch_cp_occ<PL>(&slots[s]);
    }
    // Any unused slots (numReads < N) start idle: DONE with no input, so the
    // stepping pass does nothing for them.
    for (int32_t s = initial; s < N; s++) {
        slots[s].phase = PH_DONE;
        slots[s].ready = false;
        slots[s].input_idx = -1;
    }

    /* A slot is refilled as soon as its read finishes, not when the read is
     * emitted: a read that finishes behind a slower, earlier one would otherwise
     * hold its slot idle until that read is out. Finished reads go through
     * `parked`, which emits them in input order (smem_parked.h), so matchArray is
     * unchanged; only which reads share a stepping pass changes, and a read's walk
     * depends on nothing but its own slot. Inputs start at most `window` reads
     * ahead of the oldest unemitted one, which bounds how many reads are parked. */
    static thread_local LockstepParked parked;
    parked.reset(LockstepParked::window_for(N));
    int32_t next_input = initial;
    int32_t idle       = N - initial;   // slots with no input
    int64_t numTotalSmem = *__numTotalSmem;

    while (parked.cursor() < numReads) {
        // --- Stepping pass: advance each slot by one phase-step. ---
        for (int32_t s = 0; s < N; s++) {
            BatchSlot *sl = &slots[s];
            switch (sl->phase) {
                case PH_FWD:
                    ls_advance_forward_step<PL>(sl, enc_qdb, s1_text);
                    // If forward just transitioned to PH_BWD_INIT, run the
                    // between-phases housekeeping immediately. prepare_backward
                    // may transition straight to PH_DONE (e.g. empty prev[]).
                    if (sl->phase == PH_BWD_INIT) {
                        ls_prepare_backward<PL>(sl, minSeedLen);
                    }
                    break;
                case PH_S1_LF:
                    ls_s1_lf_step<PL, MT>(sl, enc_qdb, s1_pac, s1_l_pac);
                    // The l row's steps can end the walk (ls_s1_finish).
                    if (!MT && sl->phase == PH_BWD_INIT) ls_prepare_backward<PL>(sl, minSeedLen);
                    break;
                case PH_S1_CMP:
                    ls_s1_compare<MT>(sl, enc_qdb, s1_pac, s1_l_pac);
                    /* --meth: a compare that met a seed hole left the walk in
                     * PH_FWD; finish it here, stepping without the compare. */
                    if (MT)
                        while (sl->phase == PH_FWD)
                            ls_advance_forward_step<PL>(sl, enc_qdb, false);
                    ls_prepare_backward<PL>(sl, minSeedLen);
                    break;
                case PH_FWD_TABLE:
                    ls_advance_forward_table<PL>(sl, enc_qdb, s1_text);
                    if (sl->phase == PH_BWD_INIT) {
                        ls_prepare_backward<PL>(sl, minSeedLen);
                    }
                    break;
                case PH_BWD_INIT:
                    ls_prepare_backward<PL>(sl, minSeedLen);
                    break;
                case PH_BWD:
                    ls_advance_backward_step<PL>(sl, enc_qdb, minSeedLen);
                    break;
                case PH_DONE:
                    break;
            }
            // Retire a finished read and refill the slot here, at the slot that
            // just finished (a separate pass over every slot costs more than the
            // idle steps it saves). A fresh read can be done at once (first base
            // non-ACGT), so loop.
            while (sl->phase == PH_DONE && sl->ready) {
                query_pos_array[sl->input_idx] = sl->next_x;
                parked.finish(sl->input_idx, sl->match_buf, sl->match_count,
                              matchArray, &numTotalSmem);
                if (next_input < numReads && parked.admits(next_input)) {
                    ls_init_slot(sl, next_input, query_pos_array, min_intv_array,
                                 rid_array, seq_, query_cum_len_ar, enc_qdb, bsd_hint);
                    if (sl->phase == PH_FWD) ls_prefetch_cp_occ<PL>(sl);
                    next_input++;
#ifdef LS_PREFETCH_NEXT_READ
                    if (next_input < numReads) {
                        // the walk the next fill starts (seed_prefetch_read)
                        const int32_t nr = rid_array[next_input];
                        const int32_t nx = query_pos_array[next_input];
                        seed_prefetch_read(enc_qdb + query_cum_len_ar[nr] + nx, seq_[nr].l_seq - nx);
                    }
#endif
                } else {
                    sl->input_idx = -1;
                    sl->ready = false;
                    idle++;
                }
            }
            /* No cross-slot prefetch for another slot's next visit: each slot
             * already hints what its next step reads, at the end of its last one
             * (ls_advance_forward_step, ls_advance_forward_table,
             * ls_advance_backward_step, ls_prepare_backward, ls_s1_lf_step) or when
             * filled (ls_init_slot's jump-table entry, ls_prefetch_cp_occ). */
        }

        // --- Refill the slots the window turned away, now that it may admit
        // them. A fill that is done at once is retired on its slot's next visit.
        if (idle != 0) {
            for (int32_t s = 0; s < N && next_input < numReads && parked.admits(next_input); s++) {
                BatchSlot *sl = &slots[s];
                if (sl->input_idx >= 0) continue;
                ls_init_slot(sl, next_input, query_pos_array, min_intv_array,
                             rid_array, seq_, query_cum_len_ar, enc_qdb, bsd_hint);
                if (sl->phase == PH_FWD) ls_prefetch_cp_occ<PL>(sl);
                next_input++;
                idle--;
#ifdef LS_PREFETCH_NEXT_READ
                if (next_input < numReads) {
                    const int32_t nr = rid_array[next_input];
                    const int32_t nx = query_pos_array[next_input];
                    seed_prefetch_read(enc_qdb + query_cum_len_ar[nr] + nx, seq_[nr].l_seq - nx);
                }
#endif
            }
        }
    }

    *__numTotalSmem = numTotalSmem;
    /* prev/match buffers are owned by the thread_local cache above; intentionally
     * not freed here so the next call (same thread) reuses them without a
     * round-trip through the allocator. They are released by
     * LockstepSmemCache's destructor at thread exit. */
}

template <int PL>
int64_t FMI_search::bwtSeedStrategyAllPosOneThread_t(uint8_t *enc_qdb,
                                                   int32_t *max_intv_array,
                                                   int32_t numReads,
                                                   const bseq1_t *seq_,
                                                   int32_t *query_cum_len_ar,
                                                   int32_t minSeedLen,
                                                   SMEM *matchArray)
{
    int32_t i;

    int64_t numTotalSeed = 0;
    xassert(numReads <= (int64_t)SMEM_RID_MAX + 1, "seeding: more reads than SMEM_RID_MAX allows");

    for(i = 0; i < numReads; i++)
    {
        int readlength = seq_[i].l_seq;
        // No walk from x_end on can emit (bwtseed_x_end), so the read ends there.
        const int x_end = bwtseed_x_end(readlength, minSeedLen);
        int32_t x = 0;
        while(x < x_end)
        {
            int next_x = x + 1;

            // Forward search
            SmemIntv smem;
            smem.m = x;
            smem.n = x;
            
            int offset = query_cum_len_ar[i];
            uint8_t a = enc_qdb[offset + x];
            // uint8_t a = enc_qdb[i * readlength + x];

            if(a < 4)
            {
                smem.k = count[a];
                smem.l = count[3 - a];
                smem.s = count[a+1] - count[a];


                int j;
                for(j = x + 1; j < readlength; j++)
                {
                    next_x = j + 1;
                    // a = enc_qdb[i * readlength + j];
                    a = enc_qdb[offset + j];
                    if(a < 4)
                    {
                        // Forward extension is backward extension with the BWT of reverse complement
                        SmemIntv newSmem = forwardExt_t<PL>(smem, a);
                        newSmem.n = j;
                        smem = newSmem;
#ifdef ENABLE_PREFETCH
                        /* Same correction as the lockstep path: the next step reads
                         * sp = smem.l, ep = smem.l + smem.s after the k<->l swap.
                         * This is the x86 default round-3 path (the lockstep variant
                         * is arm64-gated), so it was missing the #242 fix entirely. */
                        _mm_prefetch(cp_line<PL>(smem.l), _MM_HINT_T0);
                        _mm_prefetch(cp_line<PL>(smem.l + smem.s), _MM_HINT_T0);
#endif


                        if((smem.s < max_intv_array[i]) && ((smem.n - smem.m + 1) >= minSeedLen))
                        {

                            if(smem.s > 0)
                            {
                                matchArray[numTotalSeed++] = smem_record(smem, (uint32_t)i);
                            }
                            break;
                        }
                    }
                    else
                    {

                        break;
                    }
                }

            }
            x = next_x;
        }
    }
    return numTotalSeed;
}

// Lockstep-batched bwtSeed driver. Drop-in for bwtSeedStrategyAllPosOneThread
// — same input contract, same emission order (reads in input order; within
// a read, outer-x ascending; at most one SMEM per outer x). The interleaving
// runs BWTSEED_LOCKSTEP_N reads' forward-extension walks together so the
// independent cp_occ cache-line misses issue concurrently into Zen 4's
// load queue rather than serializing on per-read load latency.
//
// Structurally parallel to getSMEMsOnePosOneThread_lockstep above; see that
// function's comments for the hybrid SoA per-slot/bulk-buffer layout
// rationale. Prefetch model: same-slot T0 only, at the end of each step
// (bsd_advance_step) and at slot init; as in the SMEM driver, there is no
// cross-slot T1 lookahead (see the stepping pass below).
template <int PL, bool BWD>
int64_t FMI_search::bwtSeedStrategyAllPosOneThread_lockstep_t(uint8_t *enc_qdb,
                                                            int32_t *max_intv_array,
                                                            int32_t numReads,
                                                            const bseq1_t *seq_,
                                                            int32_t *query_cum_len_ar,
                                                            int32_t minSeedLen,
                                                            SMEM *matchArray,
                                                            int32_t max_readlength,
                                                            const BsdFirstWalkHint *bsd_hint)
{
    if (numReads <= 0) return 0;
    xassert(numReads <= (int64_t)SMEM_RID_MAX + 1, "seeding: more reads than SMEM_RID_MAX allows");
    if (bsd_hint != nullptr && bsd_hint->min_len != minSeedLen) bsd_hint = nullptr;

    // Runtime lockstep width (g_bwtseed_lockstep_n, resolved once at startup from a
    // BWA3_BWTSEED_LOCKSTEP_N pin, else the host default: 32 on AMD Zen 5
    // (bwa3_bwtseed_host_default_width), else the compile-time BWTSEED_LOCKSTEP_N (48 on
    // Apple silicon, 24 elsewhere). Byte-identical across widths -- batching only. The on-stack
    // slot array is sized to BWTSEED_LOCKSTEP_N_MAX so the runtime width can exceed the default.
    const int32_t N = g_bwtseed_lockstep_n;
    // slots[] is a fixed BWTSEED_LOCKSTEP_N_MAX stack array indexed in [0, N);
    // the env parser and the host default clamp to that range, but a direct
    // g_bwtseed_lockstep_n write (e.g. a test) could exceed it -- guard the bound.
    xassert(N >= 1 && N <= BWTSEED_LOCKSTEP_N_MAX,
            "g_bwtseed_lockstep_n out of range [1, BWTSEED_LOCKSTEP_N_MAX]");

    // Per-thread cache for match_buf[] slices. One pointer (no prev[]
    // needed — bwtSeed has only a forward pass). Sized from max_readlength;
    // scalar's worst-case emit is one SMEM per x ∈ [0, readlength) so the
    // bound holds. Grown monotonically across calls.
    BwtSeedSlot slots[BWTSEED_LOCKSTEP_N_MAX] = {};
    LockstepBwtSeedCache &cache = lockstep_bwtseed_cache<PL>();
    const size_t per_slot_smems = (size_t)max_readlength;
    if (per_slot_smems > cache.per_slot || N > cache.n_slots) {
        if (cache.match != nullptr) _mm_free(cache.match);
        // Grow on EITHER dimension: g_bwtseed_lockstep_n (N) can rise after first
        // use (a BWA3_BWTSEED_LOCKSTEP_N pin / the host default, or a direct
        // write in a test), and
        // sizing only on per_slot would leave slots[N-1] pointing past the
        // allocation. Mirrors the phase-2 SMEM cache (LockstepSmemCache) above.
        const size_t alloc_slots = (size_t)(N > cache.n_slots ? N : cache.n_slots);
        const size_t alloc_per   = per_slot_smems > cache.per_slot ? per_slot_smems : cache.per_slot;
        const size_t total_bytes = alloc_slots * alloc_per * sizeof(SMEM);
        cache.match = (SMEM *)_mm_malloc(total_bytes, 64);
        assert_not_null(cache.match, total_bytes, total_bytes);
        cache.per_slot = alloc_per;
        cache.n_slots  = (int32_t)alloc_slots;
    }
    for (int32_t s = 0; s < N; s++) {
        slots[s].match_buf = cache.match + (size_t)s * cache.per_slot;
    }

    // Jump depth for this call: walks jump from their first base to length
    // jd = min(table depth, minSeedLen - 1) (bsd_plan_jump); 0 = step only
    // (no table, BWA3_BWTSEED_JUMP=0, or jd < 2, where there is nothing to skip).
    int32_t jd = 0;
    const SeedJumpEntry *jlev = nullptr;
    if (seed_jump != nullptr) {
        jd = seed_jump_depth < minSeedLen - 1 ? seed_jump_depth : minSeedLen - 1;
        if (jd >= 2) jlev = seed_jump + seed_jump_level_off(jd);
        else jd = 0;
    }

    // Seed the first min(N, numReads) slots.
    const int32_t initial = (numReads < N) ? numReads : N;
    for (int32_t s = 0; s < initial; s++) {
        bsd_init_slot<BWD>(&slots[s], s, max_intv_array, seq_, query_cum_len_ar, enc_qdb, jlev, jd,
                      minSeedLen, bsd_hint);
        if (slots[s].phase == BSD_FWD && slots[s].jump == nullptr) bsd_prefetch_cp_occ<PL>(&slots[s]);
    }
    // Unused slots get input_idx = -1 so the flush pass skips them.
    for (int32_t s = initial; s < N; s++) {
        slots[s].phase     = BSD_DONE;
        slots[s].ready     = false;
        slots[s].input_idx = -1;
    }

    int32_t next_input   = initial;
    int32_t flush_cursor = 0;
    int32_t flush_slot   = 0;   // slot holding input flush_cursor (see the flush pass)
    int64_t numTotalSeed = 0;

    while (flush_cursor < numReads) {
        // Stepping pass: advance each active slot by one unit of work.
        for (int32_t s = 0; s < N; s++) {
            if (slots[s].phase == BSD_FWD) {
                bsd_advance_step<PL, BWD>(&slots[s], enc_qdb, minSeedLen, jlev, jd);
            }
            // No cross-slot prefetch for another slot's next visit: a slot that
            // steps next already hinted its two cp_occ lines (smem.l and
            // smem.l + smem.s) at the end of its last step (bsd_advance_step) or
            // at init; a slot with a planned jump next reads only its jump-table
            // entry, which bsd_plan_jump prefetched; and a walk started without
            // a jump hinted its first step's lines (bsd_start_walk). A second
            // hint would only repeat the first or miss.
        }

        // Flush pass: emit retired slots in input order; recycle into the
        // next pending read. As in the SMEM driver, input i always lives in
        // slot i mod N (slot s is seeded with input s, and the slot freed by
        // input k is refilled with input k + N), so the slot holding input
        // `flush_cursor` is a counter that wraps at N instead of a scan.
        while (flush_cursor < numReads) {
            const int32_t s = flush_slot;
            if (!(slots[s].phase == BSD_DONE && slots[s].ready)) break;
            for (int32_t m = 0; m < slots[s].match_count; m++) {
                matchArray[numTotalSeed++] = slots[s].match_buf[m];
            }
            flush_cursor++;
            if (++flush_slot == N) flush_slot = 0;

            if (next_input < numReads) {
                bsd_init_slot<BWD>(&slots[s], next_input,
                              max_intv_array, seq_, query_cum_len_ar, enc_qdb, jlev, jd,
                              minSeedLen, bsd_hint);
                if (slots[s].phase == BSD_FWD && slots[s].jump == nullptr)
                    bsd_prefetch_cp_occ<PL>(&slots[s]);
                next_input++;
#ifdef LS_PREFETCH_NEXT_READ
                if (next_input < numReads)   // the read the next fill walks (seed_prefetch_read)
                    seed_prefetch_read(enc_qdb + query_cum_len_ar[next_input], seq_[next_input].l_seq);
#endif
            } else {
                slots[s].input_idx = -1;
                slots[s].ready     = false;
            }
        }
    }

    return numTotalSeed;
}


/* ---- Shared pieces of the SMEM rid counting sort (sortSMEMs and
 * smem_sort_rid_mn / smem_sort_rid_mn_gather). ---- */

/* Grow a reused scratch buffer to hold at least `need` elements: free + fresh
 * 64-byte-aligned allocation, null-checked, never shrunk (so a buffer is
 * bounded by the largest batch it has seen). Contents are not preserved. */
template <typename T>
static T *smem_scratch_reserve(T *&buf, int64_t &cap, int64_t need)
{
    if (need > cap) {
        _mm_free(buf);
        buf = (T *) _mm_malloc((size_t)need * sizeof(T), 64);
        if (buf == NULL)
            err_fatal_quick(NULL, "ERROR: out of memory in %s\n", __func__);
        cap = need;
    }
    return buf;
}

/* rid range present in a[0, n), n >= 1. A per-thread block holds only its own
 * reads, so the dense rid index is offset by the observed minimum. */
static int64_t smem_rid_range(const SMEM *a, int64_t n, uint32_t *minRidOut)
{
    uint32_t minRid = smem_rid(&a[0]), maxRid = minRid;
    for (int64_t i = 1; i < n; i++) {
        uint32_t r = smem_rid(&a[i]);
        if (r < minRid) minRid = r;
        if (r > maxRid) maxRid = r;
    }
    *minRidOut = minRid;
    return (int64_t)maxRid - (int64_t)minRid + 1;
}

/* Stable counting scatter of a[0, n) by rid: out[] receives make(i) for each
 * input i, grouped by ascending rid, keeping input order within a rid. cnt
 * must hold `range` entries; on return cnt[r] is the END offset of bucket r
 * (its start is cnt[r - 1], or 0 for r == 0). cnt is zeroed over [0, range)
 * here -- only the used prefix, not the whole capacity. */
template <typename T, typename Make>
static void smem_rid_scatter(const SMEM *a, int64_t n, uint32_t minRid, int64_t range,
                             int64_t *cnt, T *out, Make make)
{
    memset(cnt, 0, (size_t)range * sizeof(int64_t));
    for (int64_t i = 0; i < n; i++)
        cnt[smem_rid(&a[i]) - minRid]++;
    int64_t sum = 0;
    for (int64_t r = 0; r < range; r++) { int64_t c = cnt[r]; cnt[r] = sum; sum += c; }
    for (int64_t i = 0; i < n; i++) {
        int64_t b = (int64_t)smem_rid(&a[i]) - minRid;
        out[cnt[b]++] = make(i);
    }
}

void FMI_search::sortSMEMs(SMEM *matchArray,
        int64_t numTotalSmem[],
        int32_t numReads,
        int32_t readlength,
        int nthreads,
        SmemSortScratch &scratch)
{
    /* Stable counting sort of each per-thread block by rid: every SMEM of a
     * read (rid) becomes contiguous, reads in ascending rid order, and SMEMs of
     * one rid keep their incoming relative order. No (m, n) order is applied.
     *
     * The aligner no longer calls this (mem_collect_smem uses smem_sort_rid_mn_gather,
     * which also orders each read by (m, n)); it is kept for the integration
     * tests, which diff its output, so its order must not change. The
     * smem_sort_rid_mn unit test pins it to a stable sort by rid.
     *
     * rid is a dense index in [0, numReads), so a counting sort by rid replaces
     * the old O(n log n) function-pointer qsort with an O(n + rid_range) pass.
     * The count/offset array (`cnt`) and the scatter buffer (`tmp`) live in
     * caller-owned scratch that is allocated once and reused across batches
     * (audit SEED-15). FMI_search is shared across worker threads, so no member
     * scratch may be used here; the scratch comes from the caller and is never
     * shared. */
    int tid;
    int32_t perThreadQuota = (numReads + (nthreads - 1)) / nthreads;
    for(tid = 0; tid < nthreads; tid++)
    {
        int64_t smem_count = numTotalSmem[tid];   /* scalar SMEM count; not the class `count[5]` array */
        if (smem_count <= 1) continue;   /* 0 or 1 element is already sorted */

        int32_t first = tid * perThreadQuota;
        SMEM *myMatchArray = matchArray + (int64_t)first * readlength;

        uint32_t minRid;
        int64_t range = smem_rid_range(myMatchArray, smem_count, &minRid);
        int64_t *cnt = smem_scratch_reserve(scratch.cnt, scratch.cntCap, range);
        SMEM    *tmp = smem_scratch_reserve(scratch.tmp, scratch.tmpCap, smem_count);

        smem_rid_scatter(myMatchArray, smem_count, minRid, range, cnt, tmp,
                         [myMatchArray](int64_t i) { return myMatchArray[i]; });
        /* tmp is distinct scratch storage and cannot overlap myMatchArray */
        memcpy(myMatchArray, tmp, (size_t)smem_count * sizeof(SMEM));
    }
}

/* (sort key, source index) pair for smem_sort_rid_mn_gather; forward-declared as
 * SmemKeyIdx in FMI_search.h so the layout stays private to this file. */
struct smem_key_idx
{
    uint64_t key;   /* (uint64_t)m << 32 | n */
    uint64_t idx;   /* position of the SMEM in the unsorted array */
};

/* Per-rid order of mem_collect_smem: the key (m << 32 | n) ascending. This
 * MUST order exactly as bwamem.cpp's intv_lt1 (KSORT_INIT(mem_intv1)), which
 * defined the order before this sort replaced it; the unit test
 * test/unit/test_smem_sort_rid_mn.cpp enforces it against that comparator. */
#define smem_key_lt(a, b) ((a).key < (b).key)
KSORT_INIT(smem_key_idx, SmemKeyIdx, smem_key_lt)

SMEM *smem_sort_rid_mn_gather(SMEM *a, int64_t n, SmemSortScratch &scratch)
{
    /* Same result as sortSMEMs (nthreads = 1) followed by a per-rid
     * ks_introsort(mem_intv1), by construction:
     *  - the stable counting scatter by rid is the same, except that it moves a
     *    16-byte (key, idx) pair instead of the 32-byte SMEM, so every rid
     *    bucket starts in the same incoming order;
     *  - each bucket is then sorted by the same ks_introsort algorithm with an
     *    identically-ordering comparator on the same keys, so it makes the same
     *    comparisons and applies the same swaps -- the same permutation, ties
     *    included;
     *  - each SMEM is then gathered into scratch (one 32-byte move, against a
     *    scatter + copy-back + every sort shift before); smem_sort_rid_mn
     *    copies the result back for a caller that needs it in place.
     * The rid buckets come straight from the counting offsets, so no rescan
     * for rid boundaries is needed either. */
    if (n <= 1) return a;
    /* a must not be scratch.tmp (header): the gather below reads a while it
     * writes tmp. Not checked here, to keep this function's code unchanged. */

    uint32_t minRid;
    int64_t range = smem_rid_range(a, n, &minRid);
    int64_t    *cnt = smem_scratch_reserve(scratch.cnt, scratch.cntCap, range);
    SMEM       *tmp = smem_scratch_reserve(scratch.tmp, scratch.tmpCap, n);
    SmemKeyIdx *p   = smem_scratch_reserve(scratch.pairs, scratch.pairsCap, n);

    smem_rid_scatter(a, n, minRid, range, cnt, p, [a](int64_t i) {
        SmemKeyIdx e;
        e.key = ((uint64_t)a[i].m << 32) | (uint64_t)a[i].n;
        e.idx = (uint64_t)i;
        return e;
    });

    int64_t start = 0;
    for (int64_t r = 0; r < range; r++) {
        int64_t end = cnt[r];
        if (end - start > 1)
            ks_introsort(smem_key_idx, (size_t)(end - start), p + start);
        start = end;
    }

    for (int64_t i = 0; i < n; i++)
        tmp[i] = a[p[i].idx];
    return tmp;
}

void smem_sort_rid_mn(SMEM *a, int64_t n, SmemSortScratch &scratch)
{
    const SMEM *sorted = smem_sort_rid_mn_gather(a, n, scratch);
    /* the gather target is distinct scratch storage and cannot overlap a */
    if (sorted != a) memcpy(a, sorted, (size_t)n * sizeof(SMEM));
}


/* FMI_search::backwardExt is now defined inline in FMI_search.h
 * (issue #87) so the body inlines into all 9 hot callers, eliminating
 * the SysV-ABI struct-by-value pass and return-slot store that dominate
 * self-time on gcc 12+. */

/* Uncompressed SA accessors: these index sa_hi_at(pos) / sa_ls_word[pos] by the
 * raw BWT row. Under SA_COMPRESSION (the shipped build) those arrays are sized to
 * reference_seq_len >> SA_COMPX, so a raw-row index reads ~SA_COMPX-fold out of
 * bounds. They are only correct for a full (uncompressed) SA, and every in-tree
 * caller is already guarded by `#if !SA_COMPRESSION` (see FMI_search.cpp's
 * sentinel scan and bwamem.cpp's per-read SA resolve), so fence the definitions to
 * match: under SA_COMPRESSION they must not be compiled or callable. The compressed
 * paths (get_sa_entry_compressed / get_sa_entries(..., tid) / get_sa_entries_prefetch)
 * below are the shipped equivalents. */
#if !SA_COMPRESSION
int64_t FMI_search::get_sa_entry(int64_t pos)
{
    int64_t sa_entry = sa_hi_at(pos);
    sa_entry = sa_entry << 32;
    sa_entry = sa_entry + sa_ls_word[pos];
    return sa_entry;
}

void FMI_search::get_sa_entries(int64_t *posArray, int64_t *coordArray, uint32_t count, int32_t nthreads)
{
    uint32_t i;
// #pragma omp parallel for num_threads(nthreads)
    for(i = 0; i < count; i++)
    {
        /* Prefetch the SAL slot SAL_PFD iterations ahead. Both
         * sa_hi and sa_ls_word are random-access arrays (separate
         * cache lines; sa_hi is 8x to 64x smaller and often cached),
         * so issue two prefetches per slot. */
        if (i + SAL_PFD < count) {
            int64_t pf_pos = posArray[i + SAL_PFD];
            _mm_prefetch(sa_hi_addr(pf_pos), _MM_HINT_T0);
            _mm_prefetch((const char *)(sa_ls_word + pf_pos), _MM_HINT_T0);
        }
        int64_t pos = posArray[i];
        int64_t sa_entry = sa_hi_at(pos);
        sa_entry = sa_entry << 32;
        sa_entry = sa_entry + sa_ls_word[pos];
        coordArray[i] = sa_entry;
    }
}

void FMI_search::get_sa_entries(SMEM *smemArray, int64_t *coordArray, int32_t *coordCountArray, uint32_t count, int32_t max_occ)
{
    uint32_t i;
    int32_t totalCoordCount = 0;
    for(i = 0; i < count; i++)
    {
        int32_t c = 0;
        SMEM smem = smemArray[i];
        const int64_t sk = smem_k(&smem);   // the row; rid shares its word
        int64_t hi = sk + smem.s;
        int64_t step = (smem.s > max_occ) ? smem.s / max_occ : 1;
        int64_t j;
        for(j = sk; (j < hi) && (c < max_occ); j+=step, c++)
        {
            int64_t pos = j;
            /* Prefetch SAL_PFD iterations ahead. Both arrays sit on
             * separate cache lines, so issue both prefetches per slot. */
            int64_t pf_pos = pos + SAL_PFD * step;
            if (pf_pos < hi) {
                _mm_prefetch(sa_hi_addr(pf_pos), _MM_HINT_T0);
                _mm_prefetch((const char *)(sa_ls_word + pf_pos), _MM_HINT_T0);
            }
            int64_t sa_entry = sa_hi_at(pos);
            sa_entry = sa_entry << 32;
            sa_entry = sa_entry + sa_ls_word[pos];
            coordArray[totalCoordCount + c] = sa_entry;
        }
        coordCountArray[i] = c;
        totalCoordCount += c;
    }
}
#endif // !SA_COMPRESSION

/* ---- The SA resolver's LF walks (get_sa_entry_compressed, call_one_step) ----
 * One body each for both checkpoint layouts; only the LF step (the base at sp, the
 * sentinel test, its occurrence count) depends on the layout. */

/* The SA value of a sampled row (sp & sa_compx_mask == 0). */
__attribute__((always_inline)) inline int64_t FMI_search::sa_sample_value(int64_t sp) const
{
#if SA_COMPRESSION
    int64_t sa_entry = sa_hi_at(sp >> sa_compx);
    sa_entry = sa_entry << 32;
    sa_entry = sa_entry + sa_ls_word[sp >> sa_compx];
#else
    int64_t sa_entry = sa_hi_at(sp);              // simulation
    sa_entry = sa_entry << 32;
    sa_entry = sa_entry + sa_ls_word[sp];         // simulation
#endif
    return sa_entry;
}

/* The compact layout's LF step at sp, for both walks: false at the sentinel row (which has no
 * base; the planes store it as an A, so it is tested by index, before its block is read, on a
 * branch that is nearly never taken), else sp <- LF(sp). The base at sp is two plane bits: no
 * branch on it (the bases are near uniform, so a branch would mispredict on most LF steps). */
template <bool P>
__attribute__((always_inline)) inline bool FMI_search::sa_lf_step_planes(int64_t &sp) const
{
    if (sp == sentinel_index) return false;
    /* The row's own plane bits give both its base b and b's plane masks (all ones where
     * b has that bit clear), so b's rows before sp need no masks derived from b. */
    const CP_OCC_PLANES &blk = cp_planes[sp >> CP_SHIFT];
    const int y = CP_MASK - (int)(sp & CP_MASK);
    const uint64_t hb = (blk.hi >> y) & 1, lb = (blk.lo >> y) & 1;
    const int b = (int)(hb << 1 | lb);
    if (P) {   /* the pair's middle count (narrow: no span base) */
        const bool sent = __builtin_expect((uint64_t)(sp - cp_sent_after) < cp_sent_len, 0);
        sp = count[b] + cp_mid_occ(cp_pair0(blk).cp_count[b], cp_mid_rows(blk, sp, hb - 1, lb - 1),
                                   (uint32_t)(sent & (b == 0)));
        return true;
    }
    int64_t occ = (int64_t)blk.cp_count[b] + cp_rows(blk, sp, hb - 1, lb - 1);
    if (__builtin_expect(cp_wide, 0)) occ += cp_base[sp >> cp_span_shift][b];
    if (__builtin_expect((uint64_t)(sp - cp_sent_after) < cp_sent_len, 0)) occ -= (int64_t)(b == 0);
    sp = count[b] + occ;
    return true;
}

/* get_sa_entry_compressed's LF step: false at the sentinel row, else sp <- LF(sp). The default
 * layout finds the base plane by plane; its sentinel row sets no plane. */
template <int PL>
__attribute__((always_inline)) inline bool FMI_search::sa_lf_step_walk(int64_t &sp) const
{
    if (PL) return sa_lf_step_planes<pl_pair(PL)>(sp);
    int64_t occ_id_pp_ = sp >> CP_SHIFT;
    int64_t y_pp_ = CP_BLOCK_SIZE - (sp & CP_MASK) - 1;
    const uint64_t *one_hot_bwt_str = cp_occ[occ_id_pp_].one_hot_bwt_str;
    uint8_t b;

    if((one_hot_bwt_str[0] >> y_pp_) & 1)
        b = 0;
    else if((one_hot_bwt_str[1] >> y_pp_) & 1)
        b = 1;
    else if((one_hot_bwt_str[2] >> y_pp_) & 1)
        b = 2;
    else if((one_hot_bwt_str[3] >> y_pp_) & 1)
        b = 3;
    else
        b = 4;

    if (b == 4) return false;

    GET_OCC(sp, b, occ_id_sp, y_sp, occ_sp, one_hot_bwt_str_c_sp, match_mask_sp);

    sp = count[b] + occ_sp;
    return true;
}

/* Walk LF from pos to the nearest sampled row: its SA value plus the steps walked, or the steps
 * walked when the walk reaches the sentinel row (SA value 0). */
template <int PL>
__attribute__((always_inline)) inline int64_t FMI_search::get_sa_entry_walk(int64_t pos)
{
    if (pl_pair(PL) && tsa_on) return tsa_get_sa(pos);
    if ((pos & sa_compx_mask) == 0) return sa_sample_value(pos);
    int64_t offset = 0;
    int64_t sp = pos;
    while (true) {
        if (!sa_lf_step_walk<PL>(sp)) return offset;
        offset ++;
        if ((sp & sa_compx_mask) == 0) break;
    }
    // assert((reference_seq_len >> sa_compx) - 1 >= (sp >> sa_compx));
    return sa_sample_value(sp) + offset;
}

// sa_compression
int64_t FMI_search::get_sa_entry_compressed_file(int64_t pos, int tid)
{
    (void)tid;
    return get_sa_entry_walk<0>(pos);
}

/* The compact layout's walk (get_sa_entry_compressed_file's contract). */
int64_t FMI_search::get_sa_entry_compressed_planes(int64_t pos, int tid)
{
    (void)tid;
    return get_sa_entry_walk<1>(pos);
}

/* The paired compact layout's walk (--low-memory; the text-sampled SA when it is on). */
int64_t FMI_search::get_sa_entry_compressed_paired(int64_t pos, int tid)
{
    (void)tid;
    return get_sa_entry_walk<2>(pos);
}

/* get_sa_entry_compressed on this object's checkpoint layout: the compact
 * layout's walk tests the sentinel row by index (the planes store it as an A),
 * the default layout's by its empty one-hot planes. */
int64_t FMI_search::get_sa_entry_compressed(int64_t pos, int tid)
{
    return cp_compact ? (cp_pair ? get_sa_entry_compressed_paired(pos, tid) : get_sa_entry_compressed_planes(pos, tid))
                      : get_sa_entry_compressed_file(pos, tid);
}

template <int PL>
void FMI_search::get_sa_entries_t(SMEM *smemArray, int64_t *coordArray, int32_t *coordCountArray, uint32_t count, int32_t max_occ, int tid)
{
    
    uint32_t i;
    int32_t totalCoordCount = 0;
    for(i = 0; i < count; i++)
    {
        int32_t c = 0;
        SMEM smem = smemArray[i];
        const int64_t sk = smem_k(&smem);   // the row; rid shares its word
        int64_t hi = sk + smem.s;
        int64_t step = (smem.s > max_occ) ? smem.s / max_occ : 1;
        int64_t j;
        for(j = sk; (j < hi) && (c < max_occ); j+=step, c++)
        {
            int64_t pos = j;
            int64_t sa_entry = get_sa_entry_compressed_t<PL>(pos, tid);
            coordArray[totalCoordCount + c] = sa_entry;
        }
        // coordCountArray[i] = c;
        *coordCountArray += c;
        totalCoordCount += c;
    }
}

/* The LF step of call_one_step and of get_sa_entries_prefetch's lanes: false at the sentinel
 * row, else sp <- LF(sp). The default layout's is branch-free on the base (below), unlike the
 * walk's plane-at-a-time test. */
template <int PL>
__attribute__((always_inline)) inline bool FMI_search::sa_lf_step_one(int64_t &sp) const
{
    if (PL) return sa_lf_step_planes<pl_pair(PL)>(sp);
    int64_t occ_id_pp_ = sp >> CP_SHIFT;
    int64_t y_pp_ = CP_BLOCK_SIZE - (sp & CP_MASK) - 1;
    const uint64_t *one_hot_bwt_str = cp_occ[occ_id_pp_].one_hot_bwt_str;
    uint8_t b;

#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
    /* The BWT symbol at sp is one-hot across the four bit-planes, and the
     * bases are close to uniformly distributed, so testing the planes one
     * branch at a time mispredicts on most steps. Test all four at once
     * and pick the symbol with a ternary over them; the empty case (no plane
     * set) is the sentinel row, kept as the one real branch since it is
     * nearly never taken. The occurrence count then reuses the k-only
     * backward step's NEON popcount, whose d-register loads keep the
     * masked word out of the general-purpose file. Symbol priority
     * (lowest plane wins) matches the plane-at-a-time test exactly. */
    const unsigned t0 = (unsigned)((one_hot_bwt_str[0] >> y_pp_) & 1);
    const unsigned t1 = (unsigned)((one_hot_bwt_str[1] >> y_pp_) & 1);
    const unsigned t2 = (unsigned)((one_hot_bwt_str[2] >> y_pp_) & 1);
    const unsigned t3 = (unsigned)((one_hot_bwt_str[3] >> y_pp_) & 1);
    if ((t0 | t1 | t2 | t3) == 0) return false;   // the sentinel ($) row: no bit-plane set
    b = (uint8_t)(t0 ? 0 : t1 ? 1 : t2 ? 2 : 3);
    const int64_t occ_sp = cp_occ[occ_id_pp_].cp_count[b] +
        occ_popcount64_at(&one_hot_bwt_str[b], sp);
#else
    /* As on NEON above: the symbol at sp is one-hot across the four
     * bit-planes and the bases are near uniform, so a plane-at-a-time
     * branch chain mispredicts on most LF steps, and in this
     * multi-lane pipelined resolver a mispredict also discards
     * the other lanes' in-flight work. Gather the four plane bits into
     * one 4-bit mask and take its lowest set bit, which matches the
     * plane-at-a-time test's priority (lowest plane wins). An empty
     * mask is the sentinel row, kept as the one real branch since it
     * is nearly never taken. */
    const unsigned planes =
          (unsigned)((one_hot_bwt_str[0] >> y_pp_) & 1)
        | ((unsigned)((one_hot_bwt_str[1] >> y_pp_) & 1) << 1)
        | ((unsigned)((one_hot_bwt_str[2] >> y_pp_) & 1) << 2)
        | ((unsigned)((one_hot_bwt_str[3] >> y_pp_) & 1) << 3);
    if (planes == 0) return false;   // the sentinel ($) row: no bit-plane set
    b = (uint8_t)__builtin_ctz(planes);

    GET_OCC(sp, b, occ_id_sp, y_sp, occ_sp, one_hot_bwt_str_c_sp, match_mask_sp);
#endif
    
    sp = count[b] + occ_sp;
    return true;
}

/* One LF step of a pipelined lane (get_sa_entries_prefetch). Returns 1 with the SA entry in
 * sa_entry when pos is a sampled row or the sentinel row, else 0 with sa_entry the next row and
 * offset advanced. At the sentinel row ($) the SA value is 0 and `offset` LF steps were walked to
 * reach it, so the SA entry is 0 + offset, as in get_sa_entry_compressed. bwa-mem2 set
 * sa_entry = 0 there, dropping the walk and reporting positions within the first `offset` bases
 * of the concatenated reference up to `offset` bases too far left; that is kept only for
 * --compat=bwa-mem2 (drop_sentinel_offset), whose contract is to reproduce bwa-mem2's records. */
template <int PL>
__attribute__((always_inline)) inline int64_t FMI_search::call_one_step_walk(int64_t pos, int64_t &sa_entry,
                                                                            int64_t &offset,
                                                                            int drop_sentinel_offset)
{
    if (pl_pair(PL) && tsa_on) {
        /* The text-sampled walk: a marked row ends it (its rank directory line was
         * prefetched with its checkpoint line, ls_prefetch_sa_row), the sentinel row
         * among them; any other row takes one LF step. drop_sentinel_offset
         * (--compat=bwa-mem2) reports 0 where the row-sampled walk would reach the
         * sentinel row, by tsa_resolve_batch_t's rule: a value below tsa_vmin. */
        if (tsa_marked(pos)) {
            const int64_t v = tsa_value(tsa_rank(pos)) + offset;
            sa_entry = (drop_sentinel_offset && v < tsa_vmin) ? 0 : v;
            return 1;
        }
        sa_entry = tsa_lf(pos);
        offset++;
        return 0;
    }
    if ((pos & sa_compx_mask) == 0) {
        // A sampled row: either freshly staged (offset 0) or reached by an LF
        // step on this lane's previous visit (offset = steps walked), whose
        // sample lines the caller has since prefetched.
        sa_entry = sa_sample_value(pos) + offset;
        return 1;
    }
    int64_t sp = pos;
    if (!sa_lf_step_one<PL>(sp)) {
        sa_entry = drop_sentinel_offset ? 0 : offset;
        return 1;
    }
    offset ++;
    // Do not read the sample here even when sp is a sampled row: the load
    // would be an un-prefetched miss into the multi-GB sample arrays. Hand
    // sp back as a continuation; the caller prefetches its sample lines and
    // the lane resolves it on its next visit (the sampled-row branch above).
    sa_entry = sp;
    return 0;
}

// SA_COPMRESSION w/ PREFETCH
int64_t FMI_search::call_one_step_file(int64_t pos, int64_t &sa_entry, int64_t &offset,
                                  int drop_sentinel_offset)
{
    return call_one_step_walk<0>(pos, sa_entry, offset, drop_sentinel_offset);
}

/* The compact layout's step (call_one_step_file's contract). */
int64_t FMI_search::call_one_step_planes(int64_t pos, int64_t &sa_entry, int64_t &offset,
                                  int drop_sentinel_offset)
{
    return call_one_step_walk<1>(pos, sa_entry, offset, drop_sentinel_offset);
}

/* The paired compact layout's step (--low-memory). */
int64_t FMI_search::call_one_step_paired(int64_t pos, int64_t &sa_entry, int64_t &offset,
                                         int drop_sentinel_offset)
{
    return call_one_step_walk<2>(pos, sa_entry, offset, drop_sentinel_offset);
}

int64_t FMI_search::call_one_step(int64_t pos, int64_t &sa_entry, int64_t &offset,
                                  int drop_sentinel_offset)
{
    if (cp_compact && cp_pair) return call_one_step_paired(pos, sa_entry, offset, drop_sentinel_offset);
    return cp_compact ? call_one_step_planes(pos, sa_entry, offset, drop_sentinel_offset)
                      : call_one_step_file(pos, sa_entry, offset, drop_sentinel_offset);
}


/* ---- The text-sampled suffix array (--low-memory; FMI_search.h, set_low_memory) ----
 *
 * `<prefix>.tsa16`: a 128-byte header, then the mark words, two per 128-row pair
 * (tsa_n_pairs * 2 words, the pairs' second records' cp_count in memory), then
 * tsa_n u32 values (SA / 16 of each marked row, in row order). All little-endian.
 * The rank directory is not stored: it is one pass over the marks at load.
 *
 * The header binds the file to its index. The values are text positions, so the
 * binding must cover the text: besides the row count, the sentinel row and a
 * fingerprint of 4096 checkpoint records (which only samples the BWT), it holds a
 * 64-bit hash of the whole `<prefix>.pac`, the text the suffix array indexes (the
 * BWT and every SA value follow from it). Two references whose BWTs have the same
 * shape but whose texts differ, e.g. the same contigs in another order, are told
 * apart by the .pac hash; re-sa, which rewrites only the row samples, keeps both.
 * The header also holds a 64-bit hash of the payload (the mark words, the values and
 * the header's seven per-stride least sampled values, tsa_payload_hash), checked once
 * they are read, so a corrupted value, mark or --compat=bwa-mem2 threshold that still
 * looks plausible fails the load instead of moving a read. Earlier versions (1: no
 * .pac hash, 2: no payload hash, 3: a payload hash without the thresholds) are
 * refused as unsupported. */
namespace {
const char     TSA_MAGIC[8]   = {'B', 'W', 'A', '3', 'T', 'S', 'A', '\0'};
const uint32_t TSA_VERSION    = 4;
const int64_t  TSA_HDR_BYTES  = 128;
struct TsaHeader {
    char     magic[8];
    uint32_t version;
    uint32_t shift;          /* TSA_SHIFT */
    int64_t  ref_seq_len;
    int64_t  sentinel_index;
    int64_t  n_marked;
    int64_t  n_words;        /* mark words: 2 per 128-row pair */
    uint64_t fingerprint;    /* tsa_fingerprint of the .bwt.2bit.64 */
    uint64_t pac_hash;       /* tsa_pac_hash of <prefix>.pac */
    /* vmin[c]: the least SA value of a row r with r % 2^c == 0, for the row-sample
     * strides c = 0..6 (FMI_search::tsa_vmin) */
    int64_t  vmin[7];
    uint64_t payload_hash;   /* tsa_payload_hash of the marks, the values and vmin */
};
static_assert(sizeof(TsaHeader) == TSA_HDR_BYTES, "TsaHeader is 128 bytes");

/* The rows a text-sampled index can hold: a value SA / 16 and a rank must fit a u32. */
const int64_t TSA_MAX_ROWS = (int64_t)1 << 36;

/* One mixing step (the fmix64 multiplier) of the file hashes below. */
uint64_t tsa_mix(uint64_t h, uint64_t x)
{
    h = (h ^ x) * 0xff51afd7ed558ccdull;
    return h ^ (h >> 33);
}

/* A 64-bit hash of a buffer (its length included) or of the whole of a file, in
 * TSA_HASH_CHUNK pieces on up to nthreads threads: each piece is hashed in four
 * interleaved lanes and the piece hashes are combined in order, so the value does not
 * depend on the thread count, and the buffer and file forms agree for the same bytes.
 * Never 0, the failure value: returned when the piece list cannot be allocated. */
const int64_t TSA_HASH_CHUNK = (int64_t)4 << 20;
uint64_t tsa_hash_piece(const uint8_t *p, int64_t len, int64_t ci)
{
    uint64_t l[4] = {0x243f6a8885a308d3ull ^ (uint64_t)ci, 0x13198a2e03707344ull,
                     0xa4093822299f31d0ull, 0x082efa98ec4e6c89ull};
    const int64_t nw = len / 8;
    int64_t k = 0;
    for (; k + 4 <= nw; k += 4)
        for (int q = 0; q < 4; q++) {
            uint64_t w;
            memcpy(&w, p + 8 * (k + q), 8);
            l[q] = tsa_mix(l[q], w);
        }
    for (; k < nw; k++) {
        uint64_t w;
        memcpy(&w, p + 8 * k, 8);
        l[0] = tsa_mix(l[0], w);
    }
    if (len % 8) {   /* a short last word, zero-padded */
        uint64_t w = 0;
        memcpy(&w, p + 8 * nw, (size_t)(len % 8));
        l[0] = tsa_mix(l[0], w);
    }
    return tsa_mix(tsa_mix(tsa_mix(l[0], l[1]), l[2]), l[3]);
}
/* The piece list of a hash of n_chunks pieces, zeroed; false (part left empty) when
 * it cannot be allocated, so the hashes below return their failure value, 0, rather
 * than throw to a caller that must get a value back to roll back or report. */
bool tsa_hash_parts(std::vector<uint64_t> &part, int64_t n_chunks)
{
    try {
        part.assign((size_t)n_chunks, 0);
        return true;
    } catch (const std::bad_alloc &) {
        return false;
    }
}
uint64_t tsa_hash_combine(const std::vector<uint64_t> &part, int64_t size)
{
    uint64_t h = tsa_mix(0x9e3779b97f4a7c15ull, (uint64_t)size);
    for (uint64_t p : part) h = tsa_mix(h, p);
    return h | 1;
}
uint64_t tsa_hash_buf(const void *buf, int64_t size, int nthreads)
{
    const int64_t n_chunks = (size + TSA_HASH_CHUNK - 1) / TSA_HASH_CHUNK;
    std::vector<uint64_t> part;
    if (!tsa_hash_parts(part, n_chunks)) return 0;
    parallel_chunks(nthreads, n_chunks, [&](int64_t ci) {
        const int64_t off = ci * TSA_HASH_CHUNK;
        part[(size_t)ci] = tsa_hash_piece((const uint8_t *)buf + off, std::min(TSA_HASH_CHUNK, size - off), ci);
    });
    return tsa_hash_combine(part, size);
}

/* tsa_hash_buf of the whole of `<prefix>.pac` (the text the suffix array indexes),
 * read piece by piece; 0 when the file cannot be read, or with errno ENOMEM when a
 * buffer cannot be allocated. */
uint64_t tsa_pac_hash(const char *prefix, int nthreads)
{
    char path[PATH_MAX];
    if (snprintf(path, sizeof(path), "%s.pac", prefix) >= (int)sizeof(path)) return 0;
    const int fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0) return 0;
    struct stat st;
    if (fstat(fd, &st) != 0) { close(fd); return 0; }
    const int64_t size = (int64_t)st.st_size;
    const int64_t n_chunks = (size + TSA_HASH_CHUNK - 1) / TSA_HASH_CHUNK;
    std::vector<uint64_t> part;
    if (!tsa_hash_parts(part, n_chunks)) {
        close(fd);
        errno = ENOMEM;
        return 0;
    }
    std::atomic<int> bad{0};   /* 1: a read failed; 2: out of memory */
    parallel_chunks(nthreads, n_chunks, [&](int64_t ci) {
        const int64_t off = ci * TSA_HASH_CHUNK, len = std::min(TSA_HASH_CHUNK, size - off);
        std::unique_ptr<uint8_t[]> buf(new (std::nothrow) uint8_t[(size_t)len]);   /* not zeroed: read whole */
        if (!buf) { bad = 2; return; }
        if (!pread_all(fd, buf.get(), (size_t)len, (off_t)off)) { bad = 1; return; }
        part[(size_t)ci] = tsa_hash_piece(buf.get(), len, ci);
    });
    close(fd);
    if (bad) {
        if (bad == 2) errno = ENOMEM;
        return 0;
    }
    return tsa_hash_combine(part, size);
}

/* The payload hash: tsa_hash_buf of the mark words as the file stores them (two per
 * pair, in pair order, gathered from the pairs' second records piece by piece) mixed
 * with tsa_hash_buf of the values and then with the seven per-stride least sampled
 * values (the header's vmin, which choose --compat=bwa-mem2's zero-or-coordinate
 * branch). Computed from memory by the writer and by every reader once the file is
 * read. Never 0 (as tsa_hash_buf), but 0 when a piece list or a worker's piece
 * buffer cannot be allocated: it returns rather than throw, which would end the
 * process before the shm stager could roll its segment back. */
uint64_t tsa_payload_hash(const CP_OCC_PLANES *planes, int64_t n_pairs, const uint32_t *val, int64_t n_marked,
                          const int64_t vmin[7], int nthreads)
{
    const int64_t mbytes = n_pairs * 16, per = TSA_HASH_CHUNK / 16;   /* pairs per piece */
    const int64_t n_chunks = (mbytes + TSA_HASH_CHUNK - 1) / TSA_HASH_CHUNK;
    std::vector<uint64_t> part;
    if (!tsa_hash_parts(part, n_chunks)) return 0;
    std::atomic<bool> oom{false};
    parallel_chunks(nthreads, n_chunks, [&](int64_t ci) {
        const int64_t p0 = ci * per, np = std::min(per, n_pairs - p0);
        std::unique_ptr<uint8_t[]> words(new (std::nothrow) uint8_t[(size_t)(np * 16)]);   /* filled whole */
        if (!words) { oom = true; return; }
        for (int64_t i = 0; i < np; i++) memcpy(&words[(size_t)(16 * i)], planes[2 * (p0 + i) + 1].cp_count, 16);
        part[(size_t)ci] = tsa_hash_piece(words.get(), np * 16, ci);
    });
    if (oom) return 0;
    const uint64_t hm = tsa_hash_combine(part, mbytes);
    const uint64_t hv = tsa_hash_buf(val, n_marked * (int64_t)sizeof(uint32_t), nthreads);
    if (hv == 0) return 0;
    uint64_t h = tsa_mix(hm, hv);
    for (int c = 0; c < 7; c++) h = tsa_mix(h, (uint64_t)vmin[c]);
    return h | 1;
}

/* Whether every value val[0 .. n_marked) is below n_marked: the marked rows are the
 * rows of SA values 0, 16, 32, ..., so the values (SA / 16) are 0 .. n_marked - 1. */
bool tsa_values_in_range(const uint32_t *val, int64_t n_marked, int nthreads)
{
    const int64_t VCH = (int64_t)1 << 22;
    std::atomic<bool> out_of_range{false};
    parallel_chunks(nthreads, (n_marked + VCH - 1) / VCH, [&](int64_t ci) {
        const int64_t lo = ci * VCH, hi = std::min(n_marked, lo + VCH);
        uint32_t mx = 0;
        for (int64_t k = lo; k < hi; k++) mx = std::max(mx, val[k]);
        if ((int64_t)mx >= n_marked) out_of_range.store(true, std::memory_order_relaxed);
    });
    return !out_of_range.load();
}

/* Whether val[0 .. n) is a permutation of [0, n): every value below n and none twice,
 * marked in a bitmap of n bits (atomic OR, so a value seen by two threads is caught).
 * 1 yes, 0 no, -1 when the bitmap cannot be allocated. */
int tsa_values_permutation(const uint32_t *val, int64_t n, int nthreads)
{
    if (!tsa_values_in_range(val, n, nthreads)) return 0;
    const size_t n_words = (size_t)((n + 63) >> 6);
    std::unique_ptr<uint64_t[]> seen(new (std::nothrow) uint64_t[std::max<size_t>(n_words, 1)]());
    if (!seen) return -1;
    const int64_t VCH = (int64_t)1 << 22;
    std::atomic<bool> dup{false};
    parallel_chunks(nthreads, (n + VCH - 1) / VCH, [&](int64_t ci) {
        const int64_t lo = ci * VCH, hi = std::min(n, lo + VCH);
        for (int64_t k = lo; k < hi && !dup.load(std::memory_order_relaxed); k++) {
            const uint64_t bit = (uint64_t)1 << (val[k] & 63);
            if (__atomic_fetch_or(&seen[val[k] >> 6], bit, __ATOMIC_RELAXED) & bit)
                dup.store(true, std::memory_order_relaxed);
        }
    });
    return dup.load() ? 0 : 1;
}

/* The index's ref_seq_len and raw count[5] from the head of its .bwt.2bit.64. With
 * sa_compx, also its SA sample-rate shift as a disk load finds it
 * (try_detect_sa_compx), or -1 when that cannot be read or ref_seq_len is out of
 * range: the rate only words a message, so it never fails the call. */
bool tsa_read_cp_header(const char *prefix, int64_t *ref_seq_len, int64_t raw_count[5], int64_t *sa_compx = NULL)
{
    char path[PATH_MAX];
    if (snprintf(path, sizeof(path), "%s%s", prefix, CP_FILENAME_SUFFIX) >= (int)sizeof(path)) return false;
    const int fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0) return false;
    int64_t h[6];
    const bool ok = pread_all(fd, h, sizeof h, 0);
    if (ok && sa_compx != NULL) {
        struct stat st;
        *sa_compx = -1;
        if (h[0] > 0 && h[0] <= FMI_MAX_REF_SEQ_LEN && fstat(fd, &st) == 0)
            *sa_compx = std::max<int64_t>(-1, try_detect_sa_compx(fd, (int64_t)st.st_size, h[0], SA_COMPX));
    }
    close(fd);
    if (!ok) return false;
    *ref_seq_len = h[0];
    memcpy(raw_count, h + 1, sizeof(int64_t) * 5);
    return true;
}
}  // namespace

std::string FMI_search::wide_low_memory_advice(const char *prefix, int64_t sa_compx)
{
    /* row samples at the text-sampled array's own rate take about as much as it does,
     * and an index already that sparse gains nothing from the command */
    const std::string resa = "`bwa-mem3 re-sa -u " + std::to_string(TSA_SHIFT);
    if (sa_compx >= TSA_SHIFT)
        return "to save memory instead, use --compact-occ (the index's suffix array is already sampled 1 row in " +
               std::to_string(1LL << sa_compx) + ", so " + resa + "` would not shrink it)";
    const std::string if_denser = sa_compx >= 0 ? "" :
        " (if its suffix array is sampled more densely than 1 row in " + std::to_string(1LL << TSA_SHIFT) + ")";
    return "to save memory instead, run " + resa + " " + prefix + "` once" + if_denser + " and use --compact-occ";
}

bool FMI_search::tsa_path(char *out, size_t n, const char *prefix)
{
    const int w = snprintf(out, n, "%s" TSA_FILENAME_SUFFIX, prefix);
    return w > 0 && (size_t)w < n;
}

int FMI_search::tsa_index_ok(const char *prefix, const char **why, std::string *advice)
{
    int64_t len = 0, raw[5], sa_compx = -1;
    if (advice != NULL) advice->clear();
    if (!tsa_read_cp_header(prefix, &len, raw, &sa_compx)) {
        *why = "its .bwt.2bit.64 cannot be read";
        return -1;
    }
    /* load_index's own bounds on the raw counts, before any arithmetic on them: in
     * [0, len - 1], non-decreasing, and the last one exactly len - 1 (every row but the
     * sentinel's holds a base). A corrupt header is not "too large". */
    bool sane = len > 0 && len <= FMI_MAX_REF_SEQ_LEN;
    for (int i = 0; sane && i < 5; i++)
        sane = raw[i] >= 0 && raw[i] <= len - 1 && (i == 0 || raw[i] >= raw[i - 1]);
    sane = sane && raw[4] == len - 1;
    if (!sane) {
        *why = "its .bwt.2bit.64 header is corrupt";
        return -1;
    }
    const bool rows = len > TSA_MAX_ROWS;
    if (!rows && !cp_compact_form(raw).wide) return 0;
    *why = rows ? "it has more than 2^36 rows"
                : "a base occurs 2^32 times or more in it (a human-scale --meth seed index is one)";
    if (advice != NULL) *advice = wide_low_memory_advice(prefix, sa_compx);
    return 1;
}

uint64_t FMI_search::tsa_fingerprint(int fd, int64_t file_size, int64_t ref_seq_len)
{
    /* The header (ref_seq_len, count[5]) and 4096 evenly spaced checkpoint records:
     * a cheap check that the file belongs to this BWT. The SA samples are left out,
     * so re-sa (a new sample rate over the same BWT) keeps the sidecar; the text
     * itself is bound by tsa_pac_hash. */
    const int64_t n_cp = (ref_seq_len >> CP_SHIFT) + 1;
    const int64_t hdr = 6 * (int64_t)sizeof(int64_t);
    uint64_t h = tsa_mix(0x9e3779b97f4a7c15ull, (uint64_t)file_size >= (uint64_t)(hdr + n_cp * 64) ? 1 : 0);
    int64_t buf[8];
    if (!pread_all(fd, buf, (size_t)hdr, 0)) return 0;
    for (int i = 0; i < 6; i++) h = tsa_mix(h, (uint64_t)buf[i]);
    const int64_t pieces = 4096;
    for (int64_t i = 0; i < pieces; i++) {
        const int64_t rec = n_cp * i / pieces;
        if (!pread_all(fd, buf, sizeof(CP_OCC), (off_t)(hdr + rec * (int64_t)sizeof(CP_OCC))))
            return 0;
        for (int k = 0; k < 8; k++) h = tsa_mix(h, (uint64_t)buf[k]);
    }
    return h | 1;   /* never 0, the failure value */
}

void FMI_search::tsa_clear_marks()
{
    for (int64_t p = 0; p < tsa_n_pairs; p++)
        memset(cp_planes[2 * p + 1].cp_count, 0, sizeof(cp_planes[0].cp_count));
}

int64_t FMI_search::tsa_fill_ranks(const CP_OCC_PLANES *planes, uint32_t *rank_dir, int64_t n_pairs)
{
    int64_t run = 0;
    for (int64_t p = 0; p < n_pairs; p++) {
        rank_dir[p] = (uint32_t)run;
        const tsa_mark_word_t *m = (const tsa_mark_word_t *)planes[2 * p + 1].cp_count;
        run += popcount64(m[0]) + popcount64(m[1]);
    }
    return run;
}

int64_t FMI_search::tsa_ranks()
{
    return tsa_fill_ranks(cp_planes, tsa_rank_dir, tsa_n_pairs);
}

int64_t FMI_search::tsa_get_sa(int64_t pos) const
{
    int64_t sp = pos, off = 0;
    while (!tsa_marked(sp)) {
        sp = tsa_lf(sp);
        off++;
    }
    return tsa_value(tsa_rank(sp)) + off;
}

int64_t FMI_search::tsa_build(int nthreads)
{
    xassert(cp_compact && cp_pair && cp_planes != NULL && sa_ls_word != NULL && sa_hi != NULL && !tsa_on,
            "tsa_build: needs the paired compact layout with the row samples loaded");
    if (reference_seq_len > TSA_MAX_ROWS || cp_wide) return -1;
    tsa_n_pairs = tsa_pairs_for(reference_seq_len);
    if (tsa_rank_dir == NULL) {
        tsa_rank_dir = (uint32_t *)_mm_malloc((size_t)tsa_n_pairs * sizeof(uint32_t), 64);
        xassert(tsa_rank_dir != NULL, "tsa_build: out of memory (rank directory)");
    }
    tsa_clear_marks();
    for (int c = 0; c < 7; c++) tsa_vmin_all[c] = INT64_MAX;

    /* Every row is visited once: walking LF from each row sample (row & sa_compx_mask
     * == 0, value v) to the next one visits the rows of values v, v - 1, ... down to
     * the next sampled value, or to 0 at the sentinel row (whose LF the counts cannot
     * give). Row 0 (the "$" suffix, value ref_seq_len - 1) is a row sample, so every
     * value has a sample at or above it. Pass 0 sets the marks, pass 1 stores the
     * values by rank. Each thread walks W lanes of one chunk of samples at a time. */
    const int64_t n_samples = (reference_seq_len >> sa_compx) + 1;
    const int64_t CH = (int64_t)1 << 16;
    const int64_t n_chunks = (n_samples + CH - 1) / CH;
    for (int pass = 0; pass < 2; pass++) {
        if (pass == 1) {
            tsa_n = tsa_ranks();
            tsa_val = (uint32_t *)_mm_malloc((size_t)std::max<int64_t>(tsa_n, 1) * sizeof(uint32_t), 64);
            xassert(tsa_val != NULL, "tsa_build: out of memory (values)");
            bwamem_madv_hugepage(tsa_val, (size_t)tsa_n * sizeof(uint32_t));
        }
        std::mutex vmin_mx; // a local, not static
        parallel_chunks(nthreads, n_chunks, [&](int64_t ci) {
            int64_t lvmin[7];
            for (int c = 0; c < 7; c++) lvmin[c] = INT64_MAX;
            enum { W = 16 };
            const int64_t lo = ci * CH, hi = std::min(n_samples, lo + CH);
            int64_t next = lo, row[W], val[W];
            auto admit = [&](int a) -> bool {
                while (next < hi) {
                    const int64_t r = next++ << sa_compx;
                    if (r >= reference_seq_len) continue;
                    row[a] = r;
                    val[a] = sa_sample_value(r);
                    _mm_prefetch((const char *)&cp_planes[r >> CP_SHIFT], _MM_HINT_T0);
                    return true;
                }
                return false;
            };
            int nact = 0;
            while (nact < W && admit(nact)) nact++;
            while (nact > 0) {
                for (int a = 0; a < nact; ) {
                    const int64_t r = row[a], v = val[a];
                    if (pass == 0)
                        for (int c = 0; c < 7; c++)
                            if ((r & (((int64_t)1 << c) - 1)) == 0 && v < lvmin[c]) lvmin[c] = v;
                    if ((v & (((int64_t)1 << TSA_SHIFT) - 1)) == 0) {
                        tsa_mark_word_t *m = (tsa_mark_word_t *)cp_planes[((r >> CP_PAIR_SHIFT) << 1) | 1].cp_count;
                        if (pass == 0)
                            __atomic_fetch_or(&m[(r >> CP_SHIFT) & 1], (uint64_t)1 << (CP_MASK - (r & CP_MASK)),
                                              __ATOMIC_RELAXED);
                        else
                            tsa_val[tsa_rank(r)] = (uint32_t)(v >> TSA_SHIFT);
                    }
                    bool ended = r == sentinel_index;
                    if (!ended) {
                        int64_t nr = r;
                        sa_lf_step_planes<true>(nr);
                        row[a] = nr;
                        val[a] = v - 1;
                        _mm_prefetch((const char *)&cp_planes[nr >> CP_SHIFT], _MM_HINT_T0);
                        ended = (nr & sa_compx_mask) == 0;
                    }
                    if (!ended || admit(a)) {
                        a++;
                    } else {
                        nact--;
                        row[a] = row[nact];
                        val[a] = val[nact];
                    }
                }
            }
            if (pass == 0) {
                std::lock_guard<std::mutex> lk(vmin_mx);
                for (int c = 0; c < 7; c++) tsa_vmin_all[c] = std::min(tsa_vmin_all[c], lvmin[c]);
            }
        });
    }
    tsa_vmin = tsa_vmin_all[sa_compx];
    sa_tag_floor_cache = -1;   /* compat_tag_floor reads tsa_vmin */
    tsa_on = true;
    return tsa_n;
}

int64_t FMI_search::tsa_verify(int nthreads)
{
    xassert(tsa_on && sa_ls_word != NULL && sa_hi != NULL, "tsa_verify: needs both samplings loaded");
    /* Every walk ends at a marked row within 15 LF steps only if the sentinel row is
     * marked: the counts do not give its LF, so a walk that passes it unmarked can
     * circle without end (the walks below are bounded as well). */
    if (!tsa_marked(sentinel_index) || tsa_val[tsa_rank(sentinel_index)] != 0) {
        fprintf(stderr, "[E::tsa_verify] the text samples do not sample the sentinel row (%lld) at 0\n",
                (long long)sentinel_index);
        return 1;
    }
    std::atomic<int64_t> bad{0};
    const int64_t CH = (int64_t)1 << 20;
    const int64_t n_chunks = (reference_seq_len + CH - 1) / CH;
    parallel_chunks(nthreads, n_chunks, [&](int64_t ci) {
        const int64_t lo = ci * CH, hi = std::min(reference_seq_len, lo + CH);
        int64_t nbad = 0;
        for (int64_t r = lo; r < hi; r++) {
            /* the row samples' walk (get_sa_entry_walk's, without the tsa dispatch) */
            int64_t sp = r, off = 0, want;
            for (;;) {
                if ((sp & sa_compx_mask) == 0) { want = sa_sample_value(sp) + off; break; }
                if (!sa_lf_step_planes<true>(sp)) { want = off; break; }
                off++;
            }
            /* tsa_get_sa's walk, bounded: a valid table marks a row within 15 LF steps
             * (one per value 0, 16, 32, ...), so a longer walk is a mismatch (-1) */
            int64_t tp = r, got = -1;
            for (int64_t toff = 0; toff < ((int64_t)1 << TSA_SHIFT); toff++) {
                if (tsa_marked(tp)) { got = tsa_value(tsa_rank(tp)) + toff; break; }
                tp = tsa_lf(tp);
            }
            if (got != want) {
                if (nbad < 4)
                    fprintf(stderr, "[E::tsa_verify] row %lld: text samples give %lld, row samples %lld\n",
                            (long long)r, (long long)got, (long long)want);
                nbad++;
            }
        }
        bad.fetch_add(nbad, std::memory_order_relaxed);
    });
    return bad.load();
}

bool FMI_search::tsa_index_identity(const char *prefix, int nthreads, uint64_t *fp, uint64_t *ph)
{
    *fp = *ph = 0;
    int64_t len = 0, raw[5];
    if (!tsa_read_cp_header(prefix, &len, raw) || len <= 0) return false;
    char cp_path[PATH_MAX];
    fmi_build_path(cp_path, sizeof(cp_path), prefix, CP_FILENAME_SUFFIX);
    const int cfd = open(cp_path, O_RDONLY | O_CLOEXEC);
    if (cfd < 0) return false;
    struct stat st;
    *fp = fstat(cfd, &st) == 0 ? tsa_fingerprint(cfd, (int64_t)st.st_size, len) : 0;
    close(cfd);
    if (*fp == 0) return false;
    *ph = tsa_pac_hash(prefix, nthreads);
    if (*ph == 0) {
        *fp = 0;
        return false;
    }
    return true;
}

/* A function try block: what is left that can throw (the temporary's name) is out of
 * memory, -1 with ENOMEM as documented; TmpGuard removes a temporary on the way out. */
int FMI_search::tsa_write(const char *path, int nthreads, uint64_t want_fp, uint64_t want_ph) const
try {
    errno = 0;
    if (!tsa_on) return -1;
    /* What every reader checks of the samples themselves (tsa_open_checked, tsa_read_into,
     * tsa_check_sentinel), checked before anything is written, so a build from damaged
     * row samples is not published as a file every load refuses: one marked row per
     * value 0, 16, 32, ... below the row count, the sentinel row marked with value 0,
     * and the thresholds in [0, rows); and, which no reader checks, that the values are
     * the mark count's distinct values 0 .. tsa_n - 1 (a permutation: a damaged sample
     * can repeat a value with the count unchanged). Values in the right set but on the
     * wrong rows take --verify. */
    {
        bool ok = tsa_n == ((reference_seq_len - 1) >> TSA_SHIFT) + 1 && tsa_marked(sentinel_index) &&
                  tsa_val[tsa_rank(sentinel_index)] == 0;
        for (int c = 0; ok && c < 7; c++) ok = tsa_vmin_all[c] >= 0 && tsa_vmin_all[c] < reference_seq_len;
        const int perm = ok ? tsa_values_permutation(tsa_val, tsa_n, nthreads) : 0;
        if (perm < 0) {
            errno = ENOMEM;
            return -1;
        }
        if (perm == 0) return -3;
    }
    /* tsa_index_identity hashes the whole .pac: out of memory there (errno ENOMEM) is
     * -1 with ENOMEM, not "the index files could not be read". */
    auto identity = [&](uint64_t *f, uint64_t *p, bool *oom) {
        errno = 0;
        const bool ok = tsa_index_identity(file_name, nthreads, f, p);
        *oom = !ok && errno == ENOMEM;
        return ok;
    };
    bool oom = false;
    /* The identity the header records: the caller's, taken before the index was
     * loaded, or the files' now. Checked again before the rename, so a header does not
     * name index files other than the ones that supplied the samples, unless they are
     * replaced between that check and the rename (the two are not atomic with a
     * rebuild: a load then refuses the file as stale). */
    uint64_t fp = want_fp, ph = want_ph;
    if ((fp == 0 || ph == 0) && !identity(&fp, &ph, &oom)) {
        errno = oom ? ENOMEM : 0;
        return -1;
    }
    const uint64_t payload = tsa_payload_hash(cp_planes, tsa_n_pairs, tsa_val, tsa_n, tsa_vmin_all, nthreads);
    if (payload == 0) {
        errno = ENOMEM;
        return -1;
    }

    /* Never a predictable temporary name (it could truncate an unrelated file or
     * follow a symlink): mkstemp. Its 0600 mode is widened to what the published
     * file should have: an existing file's own mode when it is replaced, otherwise
     * the 0644-less-umask mode a plain create gives, so other users of a shared
     * index directory can read it. */
    mode_t mode;
    struct stat old;
    if (stat(path, &old) == 0) {
        mode = old.st_mode & 07777;
    } else {
        const mode_t mask = umask(0);   /* read the umask: there is no other portable way */
        umask(mask);
        mode = 0644 & ~mask;
    }
    std::string pattern = std::string(path) + ".XXXXXX";
    std::vector<char> tmp(pattern.begin(), pattern.end());
    tmp.push_back('\0');
    const int fd = mkstemp(tmp.data());
    if (fd < 0) return -1;
    /* Removes the temporary on every way out (an exception included) until the rename
     * publishes it, keeping errno. */
    struct TmpGuard {
        const char *p;
        bool armed;
        ~TmpGuard()
        {
            if (!armed) return;
            const int e = errno;
            unlink(p);
            errno = e;
        }
    } guard{tmp.data(), true};
    int st_rc = fchmod(fd, mode) == 0 ? 0 : -1;
    TsaHeader h;
    memset(&h, 0, sizeof h);
    memcpy(h.magic, TSA_MAGIC, sizeof h.magic);
    h.version = TSA_VERSION;
    h.shift = (uint32_t)TSA_SHIFT;
    h.ref_seq_len = reference_seq_len;
    h.sentinel_index = sentinel_index;
    h.n_marked = tsa_n;
    h.n_words = 2 * tsa_n_pairs;
    h.fingerprint = fp;
    h.pac_hash = ph;
    h.payload_hash = payload;
    memcpy(h.vmin, tsa_vmin_all, sizeof h.vmin);
    if (st_rc == 0) st_rc = pwrite_all_status(fd, &h, sizeof h, 0);
    const int64_t per = (int64_t)1 << 16;   /* the marks, from the pairs' second records: pairs per 1 MiB piece */
    std::unique_ptr<uint64_t[]> words(new (std::nothrow) uint64_t[(size_t)(2 * per)]);   /* filled per piece */
    if (!words && st_rc == 0) { st_rc = -1; errno = ENOMEM; }   /* fails the write: the temporary is removed */
    for (int64_t p0 = 0; st_rc == 0 && p0 < tsa_n_pairs; p0 += per) {
        const int64_t np = std::min(per, tsa_n_pairs - p0);
        for (int64_t i = 0; i < np; i++)
            memcpy(&words[(size_t)(2 * i)], cp_planes[2 * (p0 + i) + 1].cp_count, 16);
        st_rc = pwrite_all_status(fd, words.get(), (size_t)np * 16, (off_t)(TSA_HDR_BYTES + p0 * 16));
    }
    if (st_rc == 0)
        st_rc = pwrite_all_status(fd, tsa_val, (size_t)tsa_n * sizeof(uint32_t),
                                  (off_t)(TSA_HDR_BYTES + tsa_n_pairs * 16));
    if (st_rc == 0 && fsync(fd) != 0) st_rc = -1;
    if (close(fd) != 0) st_rc = -1;
    if (st_rc == 0) {
        /* the index files must still be the ones the samples came from */
        uint64_t now_fp = 0, now_ph = 0;
        const bool same = identity(&now_fp, &now_ph, &oom) && now_fp == fp && now_ph == ph;
        if (oom) {
            errno = ENOMEM;
            return -1;
        }
        if (!same) {
            errno = 0;
            return -2;
        }
    }
    if (st_rc == 0 && rename(tmp.data(), path) != 0) st_rc = -1;
    if (st_rc == 0) guard.armed = false;
    return st_rc == 0 ? 0 : -1;
} catch (const std::bad_alloc &) {
    errno = ENOMEM;
    return -1;
}

/* Not inlined: load_index calls this form, and keeps calling it out of line. */
__attribute__((noinline))
int FMI_search::tsa_open_checked(const char *prefix, int cp_fd, int64_t cp_file_size, int64_t ref_seq_len,
                                 int64_t sentinel, int64_t *n_marked, const char **why, int64_t *vmin_out,
                                 int nthreads, uint64_t *payload_out, bool check_text)
{
    return tsa_open_checked(prefix, cp_fd, cp_file_size, ref_seq_len, sentinel, n_marked, why, vmin_out, nthreads,
                            payload_out, check_text, NULL);
}

int FMI_search::tsa_open_checked(const char *prefix, int cp_fd, int64_t cp_file_size, int64_t ref_seq_len,
                                 int64_t sentinel, int64_t *n_marked, const char **why, int64_t *vmin_out,
                                 int nthreads, uint64_t *payload_out, bool check_text, uint64_t *pac_hash_out)
{
    char path[PATH_MAX];
    *why = "the index prefix is too long";
    if (!tsa_path(path, sizeof(path), prefix)) return -1;
    const int fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0) {
        *why = "it is missing";
        return -1;
    }
    auto reject = [&](const char *w) {
        *why = w;
        close(fd);
        return -1;
    };
    if (ref_seq_len > TSA_MAX_ROWS) return reject("the index has more than 2^36 rows");
    TsaHeader h;
    struct stat st;
    if (!pread_all(fd, &h, sizeof h, 0) || memcmp(h.magic, TSA_MAGIC, sizeof h.magic) != 0)
        return reject("it is not a text-sampled SA file");
    if (h.version != TSA_VERSION || h.shift != (uint32_t)TSA_SHIFT)
        return reject("its version is not supported (an older release wrote it)");
    const int64_t n_pairs = tsa_pairs_for(ref_seq_len);
    /* one marked row per value 0, 16, 32, ... below ref_seq_len */
    const int64_t want_marked = ((ref_seq_len - 1) >> TSA_SHIFT) + 1;
    if (h.ref_seq_len != ref_seq_len || h.n_words != 2 * n_pairs || h.n_marked != want_marked ||
        h.sentinel_index != sentinel)
        return reject("it was built for another index");
    if (fstat(fd, &st) != 0 ||
        (int64_t)st.st_size != TSA_HDR_BYTES + n_pairs * 16 + h.n_marked * (int64_t)sizeof(uint32_t))
        return reject("it is truncated");
    /* 0 is tsa_fingerprint's read failure, never a fingerprint: refused before the
     * comparison, so a header holding 0 cannot match a failed read */
    const uint64_t fp = tsa_fingerprint(cp_fd, cp_file_size, ref_seq_len);
    if (fp == 0) return reject("the index's .bwt.2bit.64 could not be read to check it");
    if (h.fingerprint != fp)
        return reject("it is stale: its fingerprint does not match the .bwt.2bit.64 (rebuilt index?)");
    for (int c = 0; c < 7; c++)
        if (h.vmin[c] < 0 || h.vmin[c] >= ref_seq_len) return reject("its header is corrupt");
    if (check_text) {
        errno = 0;
        const uint64_t ph = tsa_pac_hash(prefix, nthreads);
        if (ph == 0) return reject(errno == ENOMEM ? kTsaWhyNoMemory : kTsaWhyPacUnreadable);
        if (h.pac_hash != ph)
            return reject("it is stale: it was built from another reference text (its .pac hash does not match; "
                          "rebuilt index?)");
    }
    *n_marked = h.n_marked;
    if (vmin_out != NULL) memcpy(vmin_out, h.vmin, sizeof h.vmin);
    if (payload_out != NULL) *payload_out = h.payload_hash;
    if (pac_hash_out != NULL) *pac_hash_out = h.pac_hash;
    return fd;
}

uint64_t FMI_search::tsa_pac_hash_of(const void *a, int64_t na, const void *b, int64_t nb, int nthreads)
{
    /* tsa_hash_buf of the concatenation: the pieces inside a are hashed in place, and
     * a piece reaching into b (the last one or two: b is a few bytes) from a copy. */
    const int64_t size = na + nb;
    const int64_t n_chunks = (size + TSA_HASH_CHUNK - 1) / TSA_HASH_CHUNK;
    std::vector<uint64_t> part;
    if (!tsa_hash_parts(part, n_chunks)) return 0;
    std::atomic<bool> oom{false};
    parallel_chunks(nthreads, n_chunks, [&](int64_t ci) {
        const int64_t off = ci * TSA_HASH_CHUNK, len = std::min(TSA_HASH_CHUNK, size - off);
        if (off + len <= na) {
            part[(size_t)ci] = tsa_hash_piece((const uint8_t *)a + off, len, ci);
            return;
        }
        std::unique_ptr<uint8_t[]> buf(new (std::nothrow) uint8_t[(size_t)len]);   /* filled whole */
        if (!buf) { oom = true; return; }
        const int64_t in_a = std::max<int64_t>(0, na - off);
        if (in_a > 0) memcpy(buf.get(), (const uint8_t *)a + off, (size_t)in_a);
        memcpy(buf.get() + in_a, (const uint8_t *)b + (off + in_a - na), (size_t)(len - in_a));
        part[(size_t)ci] = tsa_hash_piece(buf.get(), len, ci);
    });
    if (oom) return 0;
    return tsa_hash_combine(part, size);
}

const char *const FMI_search::kTsaWhyPacUnreadable = "the index's .pac cannot be read";
const char *const FMI_search::kTsaWhyNoMemory = "there is not enough memory to check it";

void FMI_search::tsa_report(const char *func, const char *prefix, const char *why, bool mem)
{
    if (why == kTsaWhyPacUnreadable) {   /* the index, not the sidecar, is broken */
        fprintf(stderr, "[E::%s] --low-memory: %s.pac cannot be read, so %s.tsa16 cannot be checked against "
                "the reference text; the index is incomplete: restore or rebuild it\n", func, prefix, prefix);
        return;
    }
    if (why == kTsaWhyNoMemory) {   /* nothing to rebuild */
        fprintf(stderr, "[E::%s] --low-memory: out of memory checking %s" TSA_FILENAME_SUFFIX " against %s.pac\n",
                func, prefix, prefix);
        return;
    }
    char path[PATH_MAX];
    if (!tsa_path(path, sizeof(path), prefix)) snprintf(path, sizeof(path), "<prefix>" TSA_FILENAME_SUFFIX);
    fprintf(stderr, "[E::%s] --low-memory needs %s, and %s: build it with `bwa-mem3 tsa16 %s` "
            "(or rebuild the index with `bwa-mem3 index --low-memory`)%s\n",
            func, path, why, prefix,
            mem ? ", or run without --low-memory (and without BWA3_LOW_MEMORY=1)" : "");
}

void FMI_search::tsa_fail(const char *func, const char *prefix, const char *why)
{
    tsa_report(func, prefix, why, true);
    exit(EXIT_FAILURE);
}

int64_t FMI_search::tsa_pairs_for(int64_t ref_seq_len)
{
    return (((ref_seq_len >> CP_SHIFT) + 1) + 1) >> 1;
}

/* A function try block: the setup allocations of the reads and checks below
 * (parallel_pread_status's chunk and thread lists, the hashes' piece lists) can
 * throw, and the shm stager must get false back to roll its segment back. */
bool FMI_search::tsa_read_into(int fd, const char *prefix, CP_OCC_PLANES *planes, uint32_t *rank_dir,
                               uint32_t *val, int64_t n_pairs, int64_t n_marked, const int64_t vmin[7],
                               int nthreads, uint64_t payload)
try {
    char path[PATH_MAX];
    if (!tsa_path(path, sizeof(path), prefix)) return false;
    /* The marks go into the pairs' second records: read in pieces, by thread. A piece
     * buffer that cannot be allocated fails the read (a worker must not throw: that
     * would end the process before the shm stager could roll its segment back). */
    const int64_t per = (int64_t)1 << 16;   /* pairs per piece (1 MiB) */
    const int64_t n_chunks = (n_pairs + per - 1) / per;
    std::atomic<int> bad{0};   /* 1: a read failed; 2: out of memory */
    parallel_chunks(std::min(nthreads, 16), n_chunks, [&](int64_t ci) {
        std::unique_ptr<uint64_t[]> words(new (std::nothrow) uint64_t[(size_t)(2 * per)]);   /* read whole */
        if (!words) { bad = 2; return; }
        const int64_t p0 = ci * per, np = std::min(per, n_pairs - p0);
        const size_t nb = (size_t)np * 16;
        if (!pread_all(fd, words.get(), nb, (off_t)(TSA_HDR_BYTES + p0 * 16))) { bad = 1; return; }
        for (int64_t i = 0; i < np; i++)
            memcpy(planes[2 * (p0 + i) + 1].cp_count, &words[(size_t)(2 * i)], 16);
    });
    if (bad) {
        fprintf(stderr, "ERROR: reading %s failed%s\n", path, bad == 2 ? ": out of memory" : "");
        return false;
    }
    if (tsa_fill_ranks(planes, rank_dir, n_pairs) != n_marked) {
        fprintf(stderr, "ERROR: %s: the marks do not match its header (corrupt file)\n", path);
        return false;
    }
    /* Not parallel_pread, which exits on a failed read: the shm stager must get false
     * back to roll its partly written segment back (the disk loader exits itself). */
    if (!parallel_pread_status(fd, path, val, (size_t)n_marked * sizeof(uint32_t),
                               (off_t)(TSA_HDR_BYTES + n_pairs * 16), nthreads))
        return false;
    /* The marked rows are the rows of SA values 0, 16, 32, ..., so the values (SA / 16)
     * are 0 .. n_marked - 1: one out of range is a corrupt file, refused here rather
     * than turned into a coordinate past the reference. */
    if (!tsa_values_in_range(val, n_marked, nthreads)) {
        fprintf(stderr, "ERROR: %s: a value is out of range (corrupt file)\n", path);
        return false;
    }
    /* A corrupted mark or value that stays in range: the payload hash written with the
     * file (one more pass over what was just read, in memory), over the thresholds the
     * caller installs (tsa_open_checked's vmin_out), not a second read of the header,
     * so the values checked are the values used. */
    const uint64_t got = tsa_payload_hash(planes, n_pairs, val, n_marked, vmin, nthreads);
    if (got == 0) {
        fprintf(stderr, "ERROR: checking %s failed: out of memory\n", path);
        return false;
    }
    if (got != payload) {
        fprintf(stderr, "ERROR: %s: its contents do not match their checksum (corrupt file)\n", path);
        return false;
    }
    return true;
} catch (const std::bad_alloc &) {
    fprintf(stderr, "ERROR: reading %s" TSA_FILENAME_SUFFIX " failed: out of memory\n", prefix);
    return false;
}

void FMI_search::tsa_load(int fd, int64_t n_marked, uint64_t payload, int nthreads)
{
    tsa_n_pairs = tsa_pairs_for(reference_seq_len);
    tsa_n = n_marked;
    tsa_rank_dir = (uint32_t *)_mm_malloc((size_t)tsa_n_pairs * sizeof(uint32_t), 64);
    tsa_val = (uint32_t *)_mm_malloc((size_t)std::max<int64_t>(tsa_n, 1) * sizeof(uint32_t), 64);
    xassert(tsa_rank_dir != NULL && tsa_val != NULL, "load_index: out of memory (text-sampled SA)");
    bwamem_madv_hugepage(tsa_val, (size_t)tsa_n * sizeof(uint32_t));
    bwamem_madv_hugepage(tsa_rank_dir, (size_t)tsa_n_pairs * sizeof(uint32_t));
    /* The checkpoints' second-record counts are overwritten as the marks go in, so a
     * failure here has no way back to the row samples: exit (fail closed). */
    if (!tsa_read_into(fd, file_name, cp_planes, tsa_rank_dir, tsa_val, tsa_n_pairs, tsa_n, tsa_vmin_all, nthreads,
                       payload)) {
        fprintf(stderr, "[E::load_index] the text-sampled SA file could not be read; rebuild it with "
                "`bwa-mem3 tsa16 %s`\n", file_name);
        exit(EXIT_FAILURE);
    }
    close(fd);
    tsa_vmin = tsa_vmin_all[sa_compx];
    sa_tag_floor_cache = -1;   /* compat_tag_floor reads tsa_vmin */
    tsa_on = true;
    tsa_check_sentinel();
    char path[PATH_MAX];
    tsa_path(path, sizeof(path), file_name);
    fprintf(stderr, "[M::load_index] text-sampled suffix array: %lld rows (%.2f GB) from %s\n",
            (long long)tsa_n, (double)(tsa_n * 4 + tsa_n_pairs * 4) / 1e9, path);
}

bool FMI_search::tsa_sentinel_ok(const CP_OCC_PLANES *planes, const uint32_t *rank_dir,
                                 const uint32_t *val, int64_t n_val, int64_t sentinel)
{
    /* tsa_marked and tsa_rank, on the arrays given */
    const tsa_mark_word_t *m = (const tsa_mark_word_t *)planes[((sentinel >> CP_PAIR_SHIFT) << 1) | 1].cp_count;
    if (!((m[(sentinel >> CP_SHIFT) & 1] >> (CP_MASK - (sentinel & CP_MASK))) & 1)) return false;
    uint64_t m0, m1;
    cp_pair_masks(sentinel, m0, m1);
    const int64_t rank =
        (int64_t)rank_dir[sentinel >> CP_PAIR_SHIFT] + popcount64(m[0] & m0) + popcount64(m[1] & m1);
    return rank < n_val && val[rank] == 0;
}

void FMI_search::tsa_check_sentinel() const
{
    if (!tsa_sentinel_ok(cp_planes, tsa_rank_dir, tsa_val, tsa_n, sentinel_index)) {
        fprintf(stderr, "ERROR: the text-sampled SA does not sample the sentinel row at 0 (corrupt file)\n");
        exit(EXIT_FAILURE);
    }
}

void FMI_search::tsa_resolve_batch(const int64_t *pos_ar, const int64_t *dst, int64_t n,
                                   int64_t *coordArray, int drop_sentinel_offset) const
{
    if (drop_sentinel_offset) tsa_resolve_batch_t<true>(pos_ar, dst, n, coordArray);
    else                      tsa_resolve_batch_t<false>(pos_ar, dst, n, coordArray);
}

template <bool DROP>
void FMI_search::tsa_resolve_batch_t(const int64_t *pos_ar, const int64_t *dst, int64_t n,
                                     int64_t *coordArray) const
{
    /* Lanes in lockstep, as the row-sampled resolver: each visit takes one LF step on a
     * lane whose checkpoint line was prefetched when it last moved. A walk that ends on
     * a marked row leaves its lane and goes through two prefetched queues: stage 1
     * holds (slot, row, steps) while its rank directory line arrives, stage 2
     * (slot, rank, steps) while its value line does. A full queue hands its older half
     * on. The sentinel row is marked with value 0, so a walk that ends there needs
     * neither line.
     *
     * DROP (--compat=bwa-mem2, drop_sentinel_offset): bwa-mem2 reports 0 for a walk
     * that reaches the sentinel row. Its walk is the row-sampled one, which stops at
     * the first row sample (row & sa_compx_mask == 0) it meets, the sentinel row
     * included, so from a row of SA value v it reaches the sentinel exactly when no
     * row of value 0 .. v is a row sample: when v is below tsa_vmin, the least value
     * of a row sample (stored per stride in the file). So under DROP a value below
     * tsa_vmin reports 0, and the walk itself is unchanged. */
    /* W lanes and P-entry queues: fixed here (BWA3_SA_LANES tunes the row-sampled
     * resolver only); a change to either is a hot-path change that needs a same-host A/B. */
    enum { W = 48, P = 64 };
    struct Q { int64_t dst, x, steps; };
    Q q1[P], q2[P];
    int n1 = 0, n2 = 0;
    auto out2 = [&](const Q &e) {
        const int64_t v = tsa_value(e.x) + e.steps;
        coordArray[e.dst] = (DROP && v < tsa_vmin) ? 0 : v;
    };
    auto push2 = [&](int64_t d, int64_t rank, int64_t steps) {
        if (n2 == P) {
            for (int h = 0; h < P / 2; h++) out2(q2[h]);
            memmove(q2, q2 + P / 2, sizeof(Q) * (P / 2));
            n2 = P / 2;
        }
        _mm_prefetch((const char *)&tsa_val[rank], _MM_HINT_T0);
        q2[n2++] = Q{d, rank, steps};
    };
    auto drain1 = [&](int k) {
        for (int h = 0; h < k; h++) push2(q1[h].dst, tsa_rank(q1[h].x), q1[h].steps);
        memmove(q1, q1 + k, sizeof(Q) * (size_t)(n1 - k));
        n1 -= k;
    };
    auto push1 = [&](int64_t d, int64_t row, int64_t steps) {
        if (row == sentinel_index) {
            coordArray[d] = (DROP && steps < tsa_vmin) ? 0 : steps;
            return;
        }
        if (n1 == P) drain1(P / 2);
        _mm_prefetch((const char *)&tsa_rank_dir[row >> CP_PAIR_SHIFT], _MM_HINT_T0);
        q1[n1++] = Q{d, row, steps};
    };
    int64_t sp[W], off[W], ld[W];
    int64_t next = 0;
    auto admit = [&](int a) -> bool {
        if (next >= n) return false;
        sp[a] = pos_ar[next];
        ld[a] = dst[next];
        off[a] = 0;
        next++;
        _mm_prefetch((const char *)&cp_planes[sp[a] >> CP_SHIFT], _MM_HINT_T0);
        return true;
    };
    int nact = 0;
    while (nact < W && admit(nact)) nact++;
    while (nact > 0) {
        for (int a = 0; a < nact; ) {
            const int64_t r = sp[a];
            const bool ended = tsa_marked(r);
            if (ended) {
                push1(ld[a], r, off[a]);
            } else {
                const int64_t nr = tsa_lf(r);
                sp[a] = nr;
                off[a]++;
                _mm_prefetch((const char *)&cp_planes[nr >> CP_SHIFT], _MM_HINT_T0);
            }
            if (!ended || admit(a)) {
                a++;
            } else {
                nact--;
                sp[a] = sp[nact];
                off[a] = off[nact];
                ld[a] = ld[nact];
            }
        }
    }
    drain1(n1);
    for (int h = 0; h < n2; h++) out2(q2[h]);
}

/* Lane count of the pipelined compressed-SA resolver (get_sa_entries_prefetch);
 * see the BWA3_SA_LANES note there. The count only sets how many
 * checkpoint-block and SA-sample fetches are in flight; results are stored by
 * slot and are byte-identical at every width.
 *
 * x86_64: 40. A 20-vs-40 A/B on a 5M-pair WGS slice (3 interleaved reps, user
 * CPU) measured -0.30% on AMD Zen3 (every rep faster) and no change on Intel
 * Sapphire Rapids. x86_64 has not been re-swept since call_one_step began
 * deferring the sampled-row read (below), nor since x86 moved to the refilling
 * lane schedule (BWA3_SA_LANE_REFILL), which does not use call_one_step; 40
 * was tuned for the earlier schedule.
 *
 * Elsewhere: 48. Since call_one_step defers a sampled row's SA read to the
 * lane's next visit (prefetched), each visit keeps one more fetch in flight
 * and the walk gains from more lanes; the earlier 16..40 sweep, flat on
 * Graviton4, predates that. Re-swept on Graviton4 (clang 19, hg38, 3 rotated
 * reps per count, median MEM_SA vs 20 lanes): 5M-pair WGS slice at -t 16,
 * 12 lanes +35.0%, 28 -8.3%, 32 -9.4%, 40 -12.2%, 48 -12.8%, 64 -12.8%;
 * 200k pairs at -t 1, 40 -10.3%, 48 -11.2%, 64 -11.2%. The curve is flat from
 * 40 to 64 (48 was the lowest median at both thread counts, within the
 * rep-to-rep spread of 40 and 64). An A/B of 48 against 20 on the same slice,
 * 6 rotated pairs at -t 16: MEM_SA -13.3%, user CPU -0.59% and wall -0.84%
 * (user lower in 6/6). Only Graviton4 was measured; the value also applies to
 * every other non-x86 build, Apple Silicon included. */
#if defined(__x86_64__) || defined(_M_X64)
#define SA_RESOLVE_LANES_DEFAULT 40
#else
#define SA_RESOLVE_LANES_DEFAULT 48
#endif
#define SA_RESOLVE_LANES_MAX 64
/* The resolver's lane schedule. 1: a walk that reaches a sampled row leaves
 * its lane at once (its sample read waits in a prefetched queue) and the
 * lane takes the next row; a lane with no row left is retired. 0: a walk
 * keeps its lane for one more visit to read the prefetched sample, and an
 * idle lane stays in the loop until the last walk ends. Results are stored
 * by slot, so both are byte-identical. Default 1 on x86_64 and 0 elsewhere
 * (the same architecture test as SA_RESOLVE_LANES_DEFAULT above). The default
 * is a per-architecture choice that still needs a same-host A/B on each
 * shipped x86_64 tier and on NEON (whole-aligner CPU on an hg38 WGS slice);
 * build with -DBWA3_SA_LANE_REFILL=0 or =1 to compare the two schedules. */
#ifndef BWA3_SA_LANE_REFILL
#if defined(__x86_64__) || defined(_M_X64)
#define BWA3_SA_LANE_REFILL 1
#else
#define BWA3_SA_LANE_REFILL 0
#endif
#endif
/* The resolver's lane arrays (lane_sp/lane_off/lane_dst) are sized to
 * SA_RESOLVE_LANES_MAX and indexed by sa_batch_size, which is clamped into
 * [1, SA_RESOLVE_LANES_MAX] for env overrides but defaults to
 * SA_RESOLVE_LANES_DEFAULT unclamped -- guard the default against silently
 * overrunning those stack arrays if it is ever raised past the array size. */
static_assert(SA_RESOLVE_LANES_DEFAULT >= 1 &&
              SA_RESOLVE_LANES_DEFAULT <= SA_RESOLVE_LANES_MAX,
              "SA_RESOLVE_LANES_DEFAULT must be within [1, SA_RESOLVE_LANES_MAX]");

/* Thread-local scratch for the pos_ar/map_ar staging buffers below. These were
 * two _mm_malloc/_mm_free per call, and this function runs once per read — so on
 * a WGS run that is tens of millions of aligned-allocation round-trips. The pair
 * is pure scratch (no state carried between calls), so a per-thread grow-only
 * holder reused across reads removes the churn. FMI_search is shared across
 * worker threads, hence thread_local (not a member). Freed on thread exit. */
namespace {
struct SaPrefetchScratch {
    // Only pos is staged now: the former map_ar array held map_ar[k] == k for
    // every entry (the staging loop writes map_ar[id] = totalCoordCount + c,
    // and totalCoordCount == id on entry to each SMEM while both advance in
    // lockstep with c), so the map index is just the buffer index and the
    // second allocation was dead. Downstream consumers use the index directly.
    int64_t *pos = nullptr;
    int64_t  cap = 0;
    void ensure(int64_t n) {
        if (n <= cap) return;
        _mm_free(pos);
        pos = (int64_t *) _mm_malloc((size_t)n * sizeof(int64_t), 64);
        // Fail loudly on OOM: without this, pos==NULL but cap=n reports capacity,
        // so the next call returns early and the staging loop writes through NULL.
        xassert(pos != NULL, "out of memory: SA prefetch staging buffer");
        cap = n;
    }
    ~SaPrefetchScratch() { _mm_free(pos); }
};
} // namespace

/* ---------------------------------------------------------------------------
 * Cross-read SMEM-interval (k,s) dedup (BWA3_KS_DEDUP).
 *
 * SA resolution is a pure function of (k, s, max_occ): an interval always
 * expands to the same coordinate sub-sequence (positions k, k+step, ... with
 * step=(s>max_occ)?s/max_occ:1, capped at min(s,max_occ)) and resolves to the
 * same coordinates. Different reads in the same SA-resolve chunk frequently
 * carry the SAME (k,s) (shared repeats / common k-mers; measured 17-28% dup).
 * So within a chunk we resolve each distinct (k,s) once (the "rep") and memcpy
 * its resolved slot-run to every duplicate's slot-run -- byte-identical, and
 * skipping the duplicate LF-walks is the whole saving.
 *
 * Modes: 'off' (never), 'on' (always, count>1), 'auto' (default). 'auto' is a
 * net-cycles adaptive controller (mirroring the shipped extension-DP job dedup
 * in read_memo.cpp): because the SA-resolve share is small, dedup bookkeeping
 * must cost less than the LF-walks it removes, so 'auto' MEASURES that trade
 * per chunk and latches ON/OFF from the observed net rather than a dup-rate
 * threshold. A plain on/off knob and optional stats remain available via
 * --ks-dedup / BWA3_KS_DEDUP_STATS. Alignment output is byte-identical in every
 * mode -- the flag only trades duplicate LF-walks for a per-chunk (k,s) dedup.
 * ------------------------------------------------------------------------- */
/* ---- mode + config (mirrors mem_dedup_configure / --dedup, bwamem.cpp) ---- */
enum { KS_DEDUP_OFF = 0, KS_DEDUP_ON = 1, KS_DEDUP_AUTO = 2 };

static int ks_parse_dedup_mode(const char *e)
{
    if (!strcmp(e, "0") || !strcmp(e, "off"))                 return KS_DEDUP_OFF;
    if (!strcmp(e, "1") || !strcmp(e, "on"))                  return KS_DEDUP_ON;
    if (!strcmp(e, "auto") || !strcmp(e, "2"))                return KS_DEDUP_AUTO;
    return -1;
}

/* mode -1 = unresolved (only valid before ks_dedup_configure() has run once);
 * every reader goes through ks_dedup_cfg(), which lazily resolves from env/
 * defaults if some entry point (unit binaries, library use) never called it. */
struct KsDedupCfg { int mode; double z; int64_t reprobe_positions; };
static KsDedupCfg g_ks_cfg = { -1, 2.0, 200000000 };   /* mode -1 = unresolved */

/* CLI(--ks-dedup) > env BWA3_KS_DEDUP > default 'auto'; fatal on a bad value.
 * Declared in FMI_search.h and called once from fastmap.cpp after getopt.
 * Mirrors mem_dedup_configure: a non-empty CLI value wins outright; otherwise
 * consult the env, distinguishing "unset" (default) from "set but empty" (an
 * explicit misconfiguration -> fatal). Expert knobs BWA3_KS_DEDUP_{Z,REPROBE}
 * are env-only, full-string validated. */
void ks_dedup_configure(const char *mode_arg)
{
    if (mode_arg && *mode_arg) {
        const int v = ks_parse_dedup_mode(mode_arg);
        if (v < 0) { fprintf(stderr, "ERROR: --ks-dedup: expected off|on|auto, got '%s'\n", mode_arg); exit(1); }
        g_ks_cfg.mode = v;
    } else {
        const char *m = getenv("BWA3_KS_DEDUP");
        if (m == NULL) g_ks_cfg.mode = KS_DEDUP_AUTO;    /* unset -> default */
        else {
            const int v = ks_parse_dedup_mode(m);         /* "" -> -1 -> fatal */
            if (v < 0) { fprintf(stderr, "ERROR: BWA3_KS_DEDUP: expected off|on|auto, got '%s'\n", m); exit(1); }
            g_ks_cfg.mode = v;
        }
    }
    const char *z = getenv("BWA3_KS_DEDUP_Z");           /* expert knob, env-only */
    if (z) {
        char *end = NULL; errno = 0;
        const double zv = strtod(z, &end);
        if (end == z || end == NULL || *end != '\0' || errno == ERANGE || !std::isfinite(zv) || zv <= 0.0) {
            fprintf(stderr, "ERROR: BWA3_KS_DEDUP_Z: must be a finite number > 0, got '%s'\n", z);
            exit(1);
        }
        g_ks_cfg.z = zv;
    }
    const char *r = getenv("BWA3_KS_DEDUP_REPROBE");     /* expert knob, env-only; positions, 0=off */
    if (r) {
        char *end = NULL; errno = 0;
        const long long rv = strtoll(r, &end, 10);
        if (end == r || end == NULL || *end != '\0' || errno == ERANGE || rv < 0) {
            fprintf(stderr, "ERROR: BWA3_KS_DEDUP_REPROBE: must be a non-negative integer number of positions (0 = off), got '%s'\n", r);
            exit(1);
        }
        g_ks_cfg.reprobe_positions = rv;
    }
}

static inline const KsDedupCfg &ks_dedup_cfg(void)
{
    static std::once_flag once;
    std::call_once(once, []() { if (g_ks_cfg.mode < 0) ks_dedup_configure(NULL); });
    return g_ks_cfg;
}
static inline int    ks_dedup_mode(void)          { return ks_dedup_cfg().mode; }
static inline double ks_net_z_crit(void)          { return ks_dedup_cfg().z; }
static inline int64_t ks_dedup_reprobe_positions(void) { return ks_dedup_cfg().reprobe_positions; }

/* ---------------------------------------------------------------------------
 * Net-cycles adaptive controller (--ks-dedup=auto). Decide ON/OFF from MEASURED
 * time, not a dup-rate threshold. get_sa_entries_prefetch can time BOTH sides
 * of the trade in one call, so this uses the single-observation net model (the
 * shipped extension-DP dedup, "#415"), not read_memo's cross-chunk A/B:
 *
 *   overhead_ns = dedup bookkeeping (build the (k,s) table + the scatter memcpy)
 *                 The two timers span the whole staging loop and the whole copy
 *                 pass, so they also hold work the dedup-off path does too (the
 *                 inside-the-SMEM-before test and its copies); that biases the
 *                 estimate toward OFF, a cost to speed only, never to output.
 *   c_pos       = resolve_kernel_ns / distinct_positions  (measured per-position
 *                 LF-walk cost on THIS host/index/tier)
 *   benefit_ns  = dup_positions * c_pos   (the walks we skipped)
 *   net_ns      = overhead_ns - benefit_ns          (< 0  =>  dedup won here)
 *
 * c_pos is measured, so the break-even self-calibrates -- no magic dup-rate
 * constant. While measuring we run dedup ON (real data is dup-rich, so ON is
 * the productive default and timing a chunk we already run is a few clock
 * reads), pool per-chunk net/position across threads (Welford), and latch when
 * a two-sided z-test clears |z| >= z_crit. Below NET_MIN_BATCHES we never latch
 * (CLT warmup); past NET_MAX_POS with no significance we keep ON (break-even).
 * ------------------------------------------------------------------------- */
enum { KS_NET_MEASURING = 0, KS_NET_LATCH_ON = 1, KS_NET_LATCH_OFF = 2 };
static std::atomic<int>      g_ks_net_state{KS_NET_MEASURING};
static const uint64_t        KS_NET_MIN_BATCHES = 24;         /* CLT floor before any latch */
static const uint64_t        KS_NET_MAX_POS     = 300000000;  /* give up measuring past this */
static const uint64_t        KS_NET_PROBE_MAX_POS = 150000000;/* re-probe cap -> keep incumbent */
static std::atomic<int>      g_ks_net_incumbent{0};   /* 0 = none (initial phase) */
static std::atomic<int64_t>  g_ks_net_since_latch{0}; /* positions since last latch */
/* Never destroyed, as every mutex the workers lock (utils.h, err_fatal_quick). */
static std::mutex &g_ks_net_mtx() { static std::mutex *m = new std::mutex; return *m; }
static uint64_t     g_ks_net_k    = 0;    /* instrumented chunks */
static uint64_t     g_ks_net_pos  = 0;    /* positions measured */
static double       g_ks_net_mean = 0.0;  /* Welford mean of net_ns/chunk */
static double       g_ks_net_m2   = 0.0;  /* Welford sum of squares */

/* Feed one measured chunk into the controller and latch when significant.
 * Incumbent-aware: the initial decision uses a plain z-test with the MAX-pos
 * break-even fallback; a re-probe confirms the incumbent at the ordinary z (or
 * keeps it on a probe-cap timeout), and only flips at a higher bar (z+1) so
 * noise near break-even cannot flap the decision. */
/* always_inline: get_sa_entries_prefetch_t has one instantiation per
 * checkpoint layout, and with two callers clang stops inlining this (and
 * find_or_insert below), which the single-layout driver always did. */
__attribute__((always_inline)) static inline void ks_net_observe(double net_ns, int64_t positions)
{
    if (positions <= 0) return;
    std::lock_guard<std::mutex> lk(g_ks_net_mtx());
    if (g_ks_net_state.load(std::memory_order_relaxed) != KS_NET_MEASURING) return;
    g_ks_net_pos += (uint64_t)positions;
    g_ks_net_k   += 1;
    const double d = net_ns - g_ks_net_mean;
    g_ks_net_mean += d / (double)g_ks_net_k;
    g_ks_net_m2   += d * (net_ns - g_ks_net_mean);
    const int incumbent = g_ks_net_incumbent.load(std::memory_order_relaxed);
    int decision = 0; const char *why = "";
    if (g_ks_net_k >= KS_NET_MIN_BATCHES) {
        const double var = g_ks_net_m2 / (double)(g_ks_net_k - 1);
        const double sd  = var > 0.0 ? sqrt(var) : 0.0;
        const double z   = sd > 0.0 ? g_ks_net_mean * sqrt((double)g_ks_net_k) / sd : 0.0;
        const int    fav = (g_ks_net_mean < 0.0) ? KS_NET_LATCH_ON : KS_NET_LATCH_OFF;
        const double zc  = ks_net_z_crit();
        if (incumbent == 0) {
            if      (fabs(z) >= zc)                 { decision = fav;             why = "measured"; }
            else if (g_ks_net_pos >= KS_NET_MAX_POS){ decision = KS_NET_LATCH_ON; why = "break-even, keeping default"; }
        } else if (fav == incumbent) {
            if      (fabs(z) >= zc)                       { decision = incumbent; why = "re-probe confirmed"; }
            else if (g_ks_net_pos >= KS_NET_PROBE_MAX_POS){ decision = incumbent; why = "re-probe inconclusive, kept"; }
        } else {
            if      (fabs(z) >= zc + 1.0)                 { decision = fav;       why = "re-probe FLIPPED"; }
            else if (g_ks_net_pos >= KS_NET_PROBE_MAX_POS){ decision = incumbent; why = "below flip margin, kept"; }
        }
    }
    if (decision) {
        g_ks_net_incumbent.store(decision, std::memory_order_relaxed);
        g_ks_net_since_latch.store(0, std::memory_order_relaxed);
        g_ks_net_state.store(decision, std::memory_order_relaxed);
        if (bwa_verbose >= 3)
            fprintf(stderr, "[ks-dedup-auto] %s: %llu pos / %llu chunks, mean net=%.1f us/chunk -> ks-dedup %s\n",
                    why, (unsigned long long)g_ks_net_pos, (unsigned long long)g_ks_net_k,
                    g_ks_net_mean / 1e3, decision == KS_NET_LATCH_ON ? "ON" : "OFF");
    }
}

/* Work-based re-probe: called from both latched paths with this chunk's
 * position count. When the cadence elapses, reset the accumulator and re-enter
 * MEASURING. Byte-identity is unaffected: a probe only changes whether the
 * dedup path or the plain path runs, both of which produce identical coords. */
static inline void ks_net_maybe_reprobe(int64_t positions)
{
    const int64_t period = ks_dedup_reprobe_positions();
    if (period <= 0) return;
    if (g_ks_net_since_latch.fetch_add(positions, std::memory_order_relaxed) + positions < period) return;
    /* Relaxed fast-path: once the counter passes `period` it STAYS past it until
     * a probe latches and resets it, so every eligible AUTO chunk would otherwise
     * take the global mutex only to hit the identical measuring-state check
     * below. Skip the lock while a probe is already running. The locked check is
     * retained because the state can change between here and the lock. */
    if (g_ks_net_state.load(std::memory_order_relaxed) == KS_NET_MEASURING) return;
    std::lock_guard<std::mutex> lk(g_ks_net_mtx());
    const int st = g_ks_net_state.load(std::memory_order_relaxed);
    if (st == KS_NET_MEASURING) return;                                   /* probe already running */
    if (g_ks_net_since_latch.load(std::memory_order_relaxed) < period) return;  /* lost the race */
    g_ks_net_k = 0; g_ks_net_pos = 0; g_ks_net_mean = 0.0; g_ks_net_m2 = 0.0;
    g_ks_net_since_latch.store(0, std::memory_order_relaxed);
    if (bwa_verbose >= 3)
        fprintf(stderr, "[ks-dedup-auto] re-probe (incumbent %s)\n", st == KS_NET_LATCH_ON ? "ON" : "OFF");
    g_ks_net_state.store(KS_NET_MEASURING, std::memory_order_relaxed);
}

static inline bool ks_dedup_stats_on(void)
{
    static const bool on = []() {
        const char *e = getenv("BWA3_KS_DEDUP_STATS");
        return e != NULL && *e != '\0' && !(e[0] == '0' && e[1] == '\0');
    }();
    return on;
}

/* Chunk-scoped (k,s) dedup table: open-addressing on a 64-bit mix of (k,s),
 * linear probe, holding a 1-based entry index into parallel key vectors so a
 * fresh (zeroed) slot reads as empty. Thread-local, grow-only, cleared per
 * call -- no allocation churn across chunks. */
namespace {
struct KsDedupTable {
    std::vector<int64_t>  k;        /* rep interval k, per entry            */
    std::vector<int64_t>  s;        /* rep interval s, per entry            */
    std::vector<int64_t>  base;     /* rep's coordArray slot-run start      */
    std::vector<uint32_t> slot;     /* hash slot -> 1-based entry idx, 0=empty */
    uint64_t              mask = 0; /* slot count - 1 (power of two)        */

    static inline uint64_t mix(int64_t kk, int64_t ss) {
        /* FNV-1a-style fold of the two 64-bit words; the table verifies exact
         * (k,s) on probe, so this only needs to spread well, not perfectly. */
        uint64_t h = 1469598103934665603ULL;
        h ^= (uint64_t)kk; h *= 1099511628211ULL;
        h ^= (uint64_t)ss; h *= 1099511628211ULL;
        return h;
    }

    void reset(int64_t n_hint) {
        k.clear(); s.clear(); base.clear();
        /* Load factor ~0.5: slots = next pow2 >= 2*n_hint (min 64). */
        uint64_t want = 64;
        while (want < (uint64_t)(n_hint * 2 + 1)) want <<= 1;
        if (want != mask + 1) { slot.assign(want, 0); mask = want - 1; }
        else                  { std::fill(slot.begin(), slot.end(), 0u); }
    }

    /* Return the rep entry index for (kk,ss); if absent, insert with rep_base
     * and return -1 (caller then stages this interval as the rep). */
    __attribute__((always_inline)) int64_t find_or_insert(int64_t kk, int64_t ss, int64_t rep_base) {
        uint64_t h = mix(kk, ss) & mask;
        for (;;) {
            uint32_t e = slot[h];
            if (e == 0) {                       /* empty -> insert new rep */
                k.push_back(kk); s.push_back(ss); base.push_back(rep_base);
                slot[h] = (uint32_t)k.size();   /* store 1-based */
                return -1;
            }
            if (k[e - 1] == kk && s[e - 1] == ss) return (int64_t)(e - 1);
            h = (h + 1) & mask;                 /* linear probe */
        }
    }
};
} // namespace

/* Stats: distinct-vs-total resolved POSITIONS (weighted by min(s,max_occ)),
 * summed across threads, printed once at exit. These count coordinates: an SMEM
 * whose coordinate comes from its SA tag (trust_s1_tag) counts as a distinct
 * position, every time, although nothing is walked for it. The AUTO controller's inputs
 * (ks_distinct_positions, ks_dup_positions) count LF walks instead, so the two
 * differ when tags are trusted; "saved" here is the share of coordinates that
 * the dedup staging pass copies from another SMEM's slots (a (k,s) duplicate,
 * or an SMEM that lies inside the one before it), not of LF walks. table_pos
 * counts the coordinates copied from a (k,s) duplicate alone, so a test can tell
 * table hits from copies of the SMEM before. */
static std::atomic<uint64_t> g_ksdedup_total_pos{0};
static std::atomic<uint64_t> g_ksdedup_distinct_pos{0};
static std::atomic<uint64_t> g_ksdedup_table_pos{0};

/* Test/observability hook (declared in FMI_search.h): read the process-global
 * (k,s)-dedup position counters. They only accumulate while BWA3_KS_DEDUP_STATS
 * is set (the fetch_adds are gated off the hot staging loop otherwise), so a
 * caller must enable that env before resolving to see nonzero counts. */
void ks_dedup_position_counts(uint64_t *total, uint64_t *distinct)
{
    if (total)    *total    = g_ksdedup_total_pos.load(std::memory_order_relaxed);
    if (distinct) *distinct = g_ksdedup_distinct_pos.load(std::memory_order_relaxed);
}

static struct KsDedupStatsDumper {
    ~KsDedupStatsDumper() {
        if (!ks_dedup_stats_on()) return;
        uint64_t t = g_ksdedup_total_pos.load(), d = g_ksdedup_distinct_pos.load();
        fprintf(stderr,
            "[ks-dedup-stats] total_pos=%llu distinct_pos=%llu saved=%.4f table_pos=%llu\n",
            (unsigned long long)t, (unsigned long long)d,
            t ? 1.0 - (double)d / (double)t : 0.0,
            (unsigned long long)g_ksdedup_table_pos.load());
    }
} g_ksdedup_stats_dumper;

/* The least SA tag coordinate q that get_sa_entries_prefetch may write as is at
 * drop_sentinel_offset 1 (--compat=bwa-mem2), where a walk that reaches the sentinel
 * row reports 0. A walk from the row of text position q visits the rows of q, q - 1,
 * ..., and stops at the first sampled one, so it reaches the sentinel row (text
 * position 0) unsampled only if no row of a position in [1, q] is sampled. Any
 * sampled row with SA value v >= 1 therefore makes every q >= v safe: the walk stops
 * at a sampled row of a position in [v, q] and reports q, the tag's value; a tag
 * below the floor is walked as before. 0 when the sentinel row is itself sampled (no
 * walk ever reports 0 in place of its offset).
 *
 * The text-sampled --low-memory layout already holds the exact floor: tsa_vmin, the
 * least SA value of a row sample at this index's stride, below which its own compat
 * rule reports 0 (call_one_step_walk, tsa_resolve_batch_t), so a tag q >= tsa_vmin is
 * what its walk reports. The row-sampled layouts take v from the first max_samples
 * samples (rows 0, 1 << sa_compx, ...); a prefix can only give a v at or above the
 * least over all samples, which is still safe. compat_tag_floor scans 2^20 (a few
 * hundred bases into the text on chr21, a few thousand on hg38). INT64_MAX (no tag is
 * used) without samples to read. Public for the sentinel parity test, which checks
 * the prefix scan at small max_samples. */
int64_t FMI_search::compat_tag_floor_scan(int64_t max_samples) const
{
#if SA_COMPRESSION
    if (tsa_on) return tsa_vmin;
    if (sa_ls_word == NULL) return INT64_MAX;
    if ((sentinel_index & sa_compx_mask) == 0) return 0;
    const int64_t n_samples = (reference_seq_len >> sa_compx) + 1;
    const int64_t n_scan = n_samples < max_samples ? n_samples : max_samples;
    int64_t f = INT64_MAX;
    for (int64_t i = 0; i < n_scan; i++) {
        const int64_t v = sa_sample_value(i << sa_compx);
        if (v >= 1 && v < f) f = v;
    }
    return f;
#else
    (void)max_samples;
    return INT64_MAX;
#endif
}

/* compat_tag_floor_scan(2^20), worked out once per index and cached in
 * sa_tag_floor_cache (-1: not yet, -2: a thread is scanning). The first caller claims
 * the scan; a call that finds it claimed uses no tag (INT64_MAX: every tagged SMEM is
 * walked, the pre-tag behaviour and always correct) rather than wait or scan again.
 * The cache is cleared wherever the floor's inputs are set after construction:
 * load_index, load_index_from_shm and tsa_vmin's three assignments. Clearing races
 * with no reader: an index is loaded before any thread resolves against it. */
int64_t FMI_search::compat_tag_floor()
{
    int64_t f = __atomic_load_n(&sa_tag_floor_cache, __ATOMIC_ACQUIRE);
    if (f >= 0) return f;
    if (f == -2) return INT64_MAX;
    int64_t expect = -1;
    if (!__atomic_compare_exchange_n(&sa_tag_floor_cache, &expect, (int64_t)-2, false,
                                     __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE))
        return expect >= 0 ? expect : INT64_MAX;
    f = compat_tag_floor_scan((int64_t)1 << 20);
    __atomic_store_n(&sa_tag_floor_cache, f, __ATOMIC_RELEASE);
    return f;
}

template <int PL>
void FMI_search::get_sa_entries_prefetch_t(SMEM *smemArray, int64_t *coordArray,
                                         int64_t *coordCountArray, int64_t count,
                                         const int32_t max_occ, int tid, int64_t &id_,
                                         int drop_sentinel_offset, bool trust_s1_tag)
{
    // Internal invariant for direct callers. max_occ is a divisor below
    // (`step = s / max_occ`) and the dedup slot-run width `c = min(s, max_occ)`,
    // so a non-positive value is a divide-by-zero / meaningless copy length, not
    // a resolvable no-op. The `-c` option parser now rejects <= 0 fatally and
    // the public fmi_seed_sa_prefetch facade still no-ops on <= 0 for its own
    // documented contract (it returns before reaching here), so this guard only
    // catches a future direct caller passing a bad value -- fail loud rather than
    // silently produce no seeds. xassert survives an EXTRA_CXXFLAGS=-DNDEBUG opt-out build.
    xassert(max_occ > 0, "get_sa_entries_prefetch: max_occ must be > 0");

    // uint32_t i;
    // totalCoordCount and id (below) both count entries staged into the int64
    // coordArray/pos_ar/map_ar buffers and are paired with the int64 mem_lim,
    // so keep them int64 to avoid truncating the running offset.
    int64_t totalCoordCount = 0;
    // mem_lim is the exact number of entries the staging loop below writes:
    // each SMEM contributes min(smem.s, max_occ) (the inner loop stops at
    // c < max_occ). Summing min(s, max_occ) instead of the uncapped interval
    // size s both right-sizes the pos_ar/map_ar allocation -- repetitive seeds
    // have s up to the reference length but still write only max_occ entries --
    // and keeps every term bounded by max_occ so the int64 sum cannot run away.
    // id indexes those buffers and is paired with mem_lim, so it is int64 too.
    int64_t mem_lim = 0, id = 0;

    for(int i = 0; i < count; i++)
    {
        SMEM smem = smemArray[i];
        // SMEM.s is a public int64_t. A validated index never yields s < 0
        // (count[] monotonicity guarantees s = count[a+1] - count[a] >= 0), but
        // the field is caller-supplied, and a negative s would make this
        // mem_lim contribution negative (undersizing the scratch), the dedup
        // slot-run width `c` negative, and the scatter memcpy length wrap huge
        // as a size_t. Clamp it to 0 -- a negative/empty interval resolves
        // nothing -- so every downstream use of smem.s (hi, step, c, the (k,s)
        // key) is consistent. Done here and at each SMEM read below.
        if (smem.s < 0) smem.s = 0;
        mem_lim += (smem.s > max_occ) ? max_occ : smem.s;
    }

    /* Reuse the per-thread staging buffers, grown to the high-water mem_lim.
     * mem_lim == 0 leaves the pointers null, but the staging loop below writes
     * nothing in that case (id stays 0), so they are never dereferenced. */
    static thread_local SaPrefetchScratch t_sa;
    t_sa.ensure(mem_lim);
    int64_t *pos_ar = t_sa.pos;

    /* Decide dedup on/off for this chunk from the mode. OFF: never; ON: always
     * (count>1); AUTO: on while MEASURING or latched ON, off when latched OFF.
     * count<2 can't have a cross-read duplicate, so skip the machinery. */
    const int ks_mode = ks_dedup_mode();
    bool dedup;
    if (ks_mode == KS_DEDUP_OFF || count < 2) {
        dedup = false;
    } else if (ks_mode == KS_DEDUP_ON) {
        dedup = true;
    } else { /* AUTO */
        ks_net_maybe_reprobe(mem_lim);
        dedup = (g_ks_net_state.load(std::memory_order_relaxed) != KS_NET_LATCH_OFF);
    }
    /* While AUTO is measuring we run the dedup path AND time it, so the ON/OFF
     * decision comes from observed net (see ks_net_observe). Timers below span
     * only the dedup-specific work; the resolve pipeline is timed separately and
     * its per-position rate turns skipped duplicate positions into a benefit. */
    const bool ks_measure = (ks_mode == KS_DEDUP_AUTO && dedup
                        && g_ks_net_state.load(std::memory_order_relaxed) == KS_NET_MEASURING);
    std::chrono::steady_clock::time_point ks_t_stage0, ks_t_kern0, ks_t_scat0;
    double  ks_stage_ns = 0.0, ks_kernel_ns = 0.0, ks_scatter_ns = 0.0;
    int64_t ks_dup_positions = 0, ks_distinct_positions = 0;

    /* Copy jobs recorded during staging: after the resolve pipeline fills
     * every walked slot-run, each (dst base, src base, n) is a memcpy that
     * reproduces an SMEM's coordinates byte-for-byte from slots that hold the
     * same rows. The jobs run in the order recorded, and a job's source is
     * always an earlier SMEM's slots, so a source that is itself a copy has
     * been filled by then. Two kinds: a (k,s) duplicate copies its
     * representative's slot-run (dedup staging), and an SMEM whose rows lie
     * inside the SMEM before it copies that part of its slot-run (both staging
     * passes; see sa_in_prev below).
     * Thread-local + grow-only to avoid per-chunk allocation. */
    static thread_local std::vector<int64_t> copy_dst, copy_src, copy_cnt;
    static thread_local KsDedupTable ks_tab;
    /* Maps each staged pos_ar entry -> its destination coordArray slot. Staging
     * skips the SMEMs that need no walk (a tagged SMEM, a (k,s) duplicate, an
     * SMEM inside the one before it), so pos_ar is compacted and a staged
     * position must land in its OWN slot (its SMEM's slot-run base + its index
     * in the run), not at its pos_ar index. The pipeline reads this to place
     * each result. (Sized to mem_lim like pos_ar.) */
    static thread_local std::vector<int64_t> ks_dst;
    /* A unique match whose text position the seeding path already resolved
     * (ls_s1_sa_tag, FMI_search.h; written by the lockstep SMEM driver) gets its one
     * coordinate written here, at staging, and no LF walk. It is never a
     * (k,s) representative or duplicate, but it can be the SMEM before the
     * next one (prev_* below), so an SMEM whose row lies inside it copies the
     * tag's coordinate. Only a caller whose
     * SMEMs all come from bwa-mem3's own seeding (which keeps a row, >= 0, in
     * the l of every SMEM it does not tag) passes trust_s1_tag; the
     * fmi_seed_sa_prefetch facade takes SMEMs from external code and does not.
     * CONTRACT: trusting the tag is only correct if every SMEM producer on the
     * seeding path leaves l >= 0 on an SMEM it does not tag. Nothing checks it
     * here (a stray bit 63 on an s == 1 SMEM would be written as a wrong
     * coordinate, and copied to a following SMEM of the same row), so a new or
     * changed producer must keep l a row. The SMEM
     * parity tests check l >= 0 on the untagged output of every producer
     * (getSMEMsOnePosOneThread and its lockstep driver, and both
     * bwtSeedStrategyAllPosOneThread drivers). The tag holds the
     * exact SA value. Under --compat=bwa-mem2 (drop_sentinel_offset 1) a walk
     * that reaches the sentinel row reports 0, so there a tag is used only
     * from tag_floor up, where the walk is known to stop at a sampled row first
     * (compat_tag_floor); a tagged SMEM below it is staged and walked. */
    const int64_t tag_floor = (trust_s1_tag && drop_sentinel_offset) ? compat_tag_floor() : 0;
    const bool use_tag = trust_s1_tag && tag_floor != INT64_MAX;
    auto tag_ok = [&](const SMEM &sm) -> bool {
        return use_tag && ls_s1_tagged(sm) && ls_s1_sa_coord(sm) >= tag_floor;
    };
    /* Grow-only (like the pos_ar scratch): only indices [0, id) are written
     * before they are read, so a plain resize every call would re-zero the tail
     * and thrash the allocator for no benefit. Keep the high-water capacity. */
    if (ks_dst.size() < (size_t)mem_lim) ks_dst.resize((size_t)mem_lim);
    copy_dst.clear(); copy_src.clear(); copy_cnt.clear();

    /* An SMEM whose rows all lie inside the rows of the SMEM staged just
     * before it needs no walk: the SA value of a row does not depend on which
     * SMEM asks for it, and the earlier SMEM's slot-run holds the values of
     * rows prev_k .. prev_k + prev_w - 1 in order when it is unstrided
     * (s <= max_occ), so this SMEM's coordinates are that run from offset
     * k - prev_k. It happens when two matches of a read start at the same read
     * base: the longer one's row interval lies inside the shorter one's, and
     * the per-read (m, n) sort puts the shorter one right before it. An SMEM
     * equal to the one before it is the same case. Only the row intervals are
     * tested, so nothing here relies on that order: any SMEM that passes the
     * test is copied correctly. prev_* describe the last SMEM that was not
     * itself copied this way (one that was lies inside it, so whatever lies
     * inside that one lies inside it too); prev_w < 0 while there is none, or
     * while it is strided (its slots then skip rows). */
    int64_t prev_k = 0, prev_w = -1, prev_base = 0;
    auto sa_in_prev = [&](int64_t k, int64_t s) -> bool {
        return (s <= max_occ) & (k >= prev_k) & (k + s <= prev_k + prev_w);
    };

    if (!dedup) {
        for(int i = 0; i < count; i++)
        {
            SMEM smem = smemArray[i];
            const int64_t sk = smem_k(&smem);   // the row; rid shares its word
            if (smem.s < 0) smem.s = 0;   // clamp negative/empty interval (see mem_lim loop)
            const int64_t run_base = totalCoordCount;
            if (tag_ok(smem)) {
                coordArray[run_base] = ls_s1_sa_coord(smem);
                *coordCountArray += 1;
                totalCoordCount += 1;
                prev_k = sk; prev_w = 1; prev_base = run_base;
                continue;
            }
            const int32_t c = (smem.s > max_occ) ? max_occ : (int32_t)smem.s;
            if (sa_in_prev(sk, smem.s)) {
                copy_dst.push_back(run_base);
                copy_src.push_back(prev_base + (sk - prev_k));
                copy_cnt.push_back(c);
            } else {
                int64_t hi = sk + smem.s;
                int64_t step = (smem.s > max_occ) ? smem.s / max_occ : 1;
                int32_t cc = 0;
                for(int64_t j = sk; (j < hi) && (cc < max_occ); j+=step, cc++)
                {
                    ks_dst[id] = run_base + cc;
                    pos_ar[id++] = j;
                }
                prev_k = sk; prev_w = (smem.s > max_occ) ? -1 : c; prev_base = run_base;
            }
            *coordCountArray += c;
            totalCoordCount += c;
        }
    } else {
        /* Dedup staging: each SMEM i owns the contiguous coordArray slot-run
         * [totalCoordCount, totalCoordCount + c). For a FIRST-seen (k,s) (a
         * "rep") we stage its positions into pos_ar exactly as the plain path
         * (its slots get resolved). For a DUPLICATE (k,s) we stage nothing --
         * skipping those LF-walks is the win -- and record a copy job that,
         * after resolution, replicates the rep's slot-run into this SMEM's. */
        if (ks_measure) ks_t_stage0 = std::chrono::steady_clock::now();
        ks_tab.reset(count);
        uint64_t stat_total = 0, stat_distinct = 0, stat_dup_walk = 0;
        for(int i = 0; i < count; i++)
        {
            SMEM smem = smemArray[i];
            const int64_t sk = smem_k(&smem);   // the row; rid shares its word
            if (smem.s < 0) smem.s = 0;   // clamp negative/empty interval (see mem_lim loop)
            const int64_t run_base = totalCoordCount;
            /* A tagged SMEM (see use_tag) has its coordinate written here,
             * as on the plain path, and stays out of the (k, s) table: it
             * has no walk for a duplicate to skip, so a table entry for it
             * would only cost the insert, or the probe and a copy job (it can
             * still be the SMEM a following one copies from, see sa_in_prev). Its
             * tag is SA[k], the value a walk of k returns, so an untagged
             * SMEM of the same (k, 1) gets the same coordinate whether it
             * copies a tagged SMEM's slot (as it did while tagged SMEMs were
             * in the table) or is walked as the first of its (k, s). */
            if (tag_ok(smem)) {
                coordArray[run_base] = ls_s1_sa_coord(smem);
                *coordCountArray += 1;
                totalCoordCount  += 1;
                stat_total       += 1;
                stat_distinct    += 1;
                prev_k = sk; prev_w = 1; prev_base = run_base;
                continue;
            }
            int64_t hi = sk + smem.s;
            int64_t step = (smem.s > max_occ) ? smem.s / max_occ : 1;
            /* c is min(s, max_occ) -- the slot-run width. Compute it up front
             * (same rule the resolve/consumer loops use) so the rep bookkeeping
             * and the dup copy length agree exactly. s is clamped non-negative
             * above and max_occ > 0 is enforced at entry, so c is in [0, max_occ]
             * -- the scatter memcpy length can never be negative (the retained
             * internal defense against a wrapped size_t). */
            int32_t c = (smem.s > max_occ) ? max_occ : (int32_t)smem.s;

            /* Inside the SMEM before it: a copy of part of that SMEM's
             * slot-run, with no table probe. It is not entered in the table,
             * so it is nobody's rep; a later SMEM of its (k,s) is staged (or
             * copied from its own predecessor) as if this one were absent. */
            if (sa_in_prev(sk, smem.s)) {
                copy_dst.push_back(run_base);
                copy_src.push_back(prev_base + (sk - prev_k));
                copy_cnt.push_back(c);
                *coordCountArray += c;
                totalCoordCount  += c;
                stat_total       += (uint64_t)c;
                continue;
            }

            int64_t rep = ks_tab.find_or_insert(sk, smem.s, run_base);
            if (rep < 0) {
                /* rep: stage its positions, recording each staged entry's true
                 * coordArray destination (run_base + cc) so the pipeline writes
                 * results into this rep's own slot-run, not the compacted
                 * pos_ar index. */
                int32_t cc = 0;
                for(int64_t j = sk; (j < hi) && (cc < max_occ); j+=step, cc++) {
                    ks_dst[id] = run_base + cc;
                    pos_ar[id++] = j;
                }
                stat_distinct += (uint64_t)c;
            } else {
                /* duplicate: no staging; record the memcpy job. */
                copy_dst.push_back(run_base);
                copy_src.push_back(ks_tab.base[rep]);
                copy_cnt.push_back(c);
                stat_dup_walk += (uint64_t)c;
            }
            prev_k = sk; prev_w = (smem.s > max_occ) ? -1 : c; prev_base = run_base;
            *coordCountArray += c;
            totalCoordCount  += c;
            stat_total       += (uint64_t)c;
        }
        if (ks_measure) {
            ks_stage_ns = std::chrono::duration<double, std::nano>(
                              std::chrono::steady_clock::now() - ks_t_stage0).count();
            /* The controller prices LF walks: the positions walked (id; every
             * distinct position but a tagged SMEM's) and the duplicates whose
             * walk dedup skips. An SMEM copied from the one before it is in
             * neither: it is not walked with dedup off either. */
            ks_distinct_positions = id;
            ks_dup_positions      = (int64_t)stat_dup_walk;
        }
        if (ks_dedup_stats_on()) {
            g_ksdedup_total_pos.fetch_add(stat_total, std::memory_order_relaxed);
            g_ksdedup_distinct_pos.fetch_add(stat_distinct, std::memory_order_relaxed);
            g_ksdedup_table_pos.fetch_add(stat_dup_walk, std::memory_order_relaxed);
        }
    }
    
    /* Out-param is the resolved-COORDINATE count, not the compacted staging
     * count. These are equal only when every SMEM is staged. The dedup path
     * stages only reps into pos_ar (local `id`), both paths skip an SMEM that
     * lies inside the one before it and, with SA tags trusted, tagged SMEMs, so
     * `id` under-counts by the skipped SMEMs' coordinates.
     * totalCoordCount advances by min(s,max_occ) for every SMEM in both paths,
     * so accumulating it keeps *id_ invariant to dedup and to tags -- the
     * fmi_seed_sa_prefetch facade documents *id as the coordinate count, and
     * external consumers must not see it shrink when 'auto'/'on' dedup engages.
     * (`id` stays the pipeline's compacted bound.) */
    id_ += totalCoordCount;

    /* Number of SA rows walked concurrently. Each lane's next checkpoint block
     * is prefetched when the lane moves, so the lane count sets how many block
     * fetches are in flight; it does not affect results, which are stored by
     * slot. BWA3_SA_LANES overrides the default for tuning; out
     * of range values (below 1 or above SA_RESOLVE_LANES_MAX) are ignored. */
    static const int32_t sa_batch_size = []() {
        int32_t lanes = SA_RESOLVE_LANES_DEFAULT;
        const char *e = getenv("BWA3_SA_LANES");
        if (e != NULL) {
            // Strict parse: atoi accepts a numeric prefix ("1x" -> 1) and has
            // undefined behavior when the value overflows int. Match the
            // BWA3_LOAD_THREADS parse in index_load_threads -- reject empty,
            // trailing-garbage, and overflowed input, then keep values in
            // [1, SA_RESOLVE_LANES_MAX]. On anything else warn and keep the
            // default (ignore-and-continue, no hard exit).
            char *end = NULL;
            errno = 0;
            const long v = strtol(e, &end, 10);
            if (errno != 0 || end == e || *end != '\0' ||
                v < 1 || v > SA_RESOLVE_LANES_MAX) {
                fprintf(stderr, "[W::get_sa_entries_prefetch] ignoring BWA3_SA_LANES=%s (expected 1..%d)\n",
                        e, (int) SA_RESOLVE_LANES_MAX);
            } else {
                lanes = (int32_t) v;
            }
        }
        return lanes;
    }();
    if (pl_pair(PL) && tsa_on) {
        if (ks_measure) ks_t_kern0 = std::chrono::steady_clock::now();
        tsa_resolve_batch(pos_ar, ks_dst.data(), id, coordArray, drop_sentinel_offset);
    } else {
#if BWA3_SA_LANE_REFILL
    /* Lane state: the row each lane is walking, the LF steps it has taken, and
     * the coordArray slot its result goes to. Lanes [0, nact) are walking. */
    int64_t lane_sp[SA_RESOLVE_LANES_MAX], lane_off[SA_RESOLVE_LANES_MAX], lane_dst[SA_RESOLVE_LANES_MAX];

    /* A walk that reaches a sampled row leaves its lane at once: the row's
     * sample lines are prefetched and the row waits here, as (slot, sample
     * index, steps walked), until the queue fills, when the oldest half is
     * read out (their lines have had SA_PENDING_MAX / 2 queue entries' worth
     * of work to arrive), or until the walks run out. The lane meanwhile
     * takes the next row, so every lane is always doing an LF step. A row
     * staged on a sampled row queues the same way with 0 steps and never
     * takes a lane. Results are stored by slot, so the order they are read
     * out in does not matter. */
    enum { SA_PENDING_MAX = 64 };
    struct SaPending { int64_t dst, idx, steps; };
    SaPending pending[SA_PENDING_MAX];
    int n_pending = 0;
    /* sa_sample_value's decode, taken on the sample index the queue keeps
     * (sa_sample_value takes the row); the two must stay in step. */
    auto sample_at = [&](int64_t idx) -> int64_t {
        return (sa_hi_at(idx) << 32) + sa_ls_word[idx];
    };
    auto queue_sample = [&](int64_t dst, int64_t row, int64_t steps) {
        const int64_t idx = row >> sa_compx;
        _mm_prefetch(sa_hi_addr(idx), _MM_HINT_T0);
        _mm_prefetch(&sa_ls_word[idx], _MM_HINT_T0);
        if (n_pending == SA_PENDING_MAX) {
            for (int h = 0; h < SA_PENDING_MAX / 2; h++)
                coordArray[pending[h].dst] = sample_at(pending[h].idx) + pending[h].steps;
            memmove(pending, pending + SA_PENDING_MAX / 2, sizeof(SaPending) * (SA_PENDING_MAX / 2));
            n_pending = SA_PENDING_MAX / 2;
        }
        pending[n_pending++] = SaPending{dst, idx, steps};
    };
    /* Give lane `a` the next staged row that needs a walk, queueing any
     * sampled rows met on the way. False once the staged rows run out. */
    int64_t next = 0;
    auto admit = [&](int a) -> bool {
        while (next < id) {
            const int64_t pos = pos_ar[next];
            const int64_t dst = ks_dst[next];   // the row's own coordArray slot
            next++;
            if ((pos & sa_compx_mask) == 0) {
                queue_sample(dst, pos, 0);
            } else {
                lane_sp[a] = pos;
                lane_off[a] = 0;
                lane_dst[a] = dst;
                _mm_prefetch(cp_line<PL>(pos), _MM_HINT_T0);
                return true;
            }
        }
        return false;
    };

    if (ks_measure) ks_t_kern0 = std::chrono::steady_clock::now();
    int nact = 0;
    while (nact < sa_batch_size && admit(nact)) nact++;
    /* Each pass takes one LF step on every walking lane, whose block was
     * prefetched when the lane last moved. A lane whose walk ends (a sampled
     * row or the sentinel) takes the next row; when there is none it is
     * retired by moving the last lane into its place, and that lane is
     * stepped in this same pass, so finished lanes are never revisited. */
    while (nact > 0) {
        int a = 0;
        while (a < nact) {
            int64_t sp = lane_sp[a];
            bool ended;
            if (!sa_lf_step_one<PL>(sp)) {
                // Sentinel ($) row: sa 0 + the steps walked (see call_one_step_walk).
                coordArray[lane_dst[a]] = drop_sentinel_offset ? 0 : lane_off[a];
                ended = true;
            } else {
                lane_off[a]++;
                if ((sp & sa_compx_mask) == 0) {
                    queue_sample(lane_dst[a], sp, lane_off[a]);
                    ended = true;
                } else {
                    lane_sp[a] = sp;
                    _mm_prefetch(cp_line<PL>(sp), _MM_HINT_T0);
                    ended = false;
                }
            }
            if (!ended || admit(a)) {
                a++;
            } else {
                nact--;
                lane_sp[a] = lane_sp[nact];
                lane_off[a] = lane_off[nact];
                lane_dst[a] = lane_dst[nact];
            }
        }
    }
    for (int h = 0; h < n_pending; h++)
        coordArray[pending[h].dst] = sample_at(pending[h].idx) + pending[h].steps;
#else
    int64_t working_set[SA_RESOLVE_LANES_MAX], map_pos[SA_RESOLVE_LANES_MAX];
    int64_t offset[SA_RESOLVE_LANES_MAX] = {-1};

    // Prefetch what a lane's next visit to row p reads: the SA sample lines
    // for a sampled row (including one an LF step just reached; call_one_step
    // defers that read to the next visit), else the row's checkpoint block.
    auto prefetch_row = [&](int64_t p) {
        if ((p & sa_compx_mask) == 0) {
            _mm_prefetch(sa_hi_addr(p >> sa_compx), _MM_HINT_T0);
            _mm_prefetch(&sa_ls_word[p >> sa_compx], _MM_HINT_T0);
        }
        else
            _mm_prefetch(cp_line<PL>(p), _MM_HINT_T0);
    };

    if (ks_measure) ks_t_kern0 = std::chrono::steady_clock::now();
    int i = 0, j = 0;    
    while(i<id && j<sa_batch_size)
    {
        int64_t pos =  pos_ar[i];
        working_set[j] = pos;
        map_pos[j] = ks_dst[i];   // the row's own coordArray slot
        offset[j] = 0;
        
        prefetch_row(pos);
        i++;
        j++;
    }
        
    // all_quit counts up to id (int64); lim stays int (bounded by sa_batch_size).
    int lim = j;
    int64_t all_quit = 0;
    while (all_quit < id)
    {
        
        for (int k=0; k<lim; k++)
        {
            int64_t sp = 0, pos = 0;
            bool quit;
            if (offset[k] >= 0) {
                quit = call_one_step_t<PL>(working_set[k], sp, offset[k], drop_sentinel_offset);
            }
            else
                continue;
            
            if (quit) {
                coordArray[map_pos[k]] = sp;
                all_quit ++;
                
                if (i < id)
                {
                    pos = pos_ar[i];
                    working_set[k] = pos;
                    map_pos[k] = ks_dst[i];   // the row's own coordArray slot
                    i++;
                    offset[k] = 0;
                    
                    prefetch_row(pos);
                }
                else
                    offset[k] = -1;
            }
            else {
                working_set[k] = sp;
                prefetch_row(sp);
            }
        }
    }

#endif
    }   /* !(pl_pair(PL) && tsa_on) */
    if (ks_measure)
        ks_kernel_ns = std::chrono::duration<double, std::nano>(
                           std::chrono::steady_clock::now() - ks_t_kern0).count();

    /* Scatter pass: every walked slot-run is now fully resolved in coordArray
     * (and every tagged SMEM's slot was written at staging). Run the copy jobs
     * in the order staging recorded them: each replicates slots that hold the
     * destination's own rows, a (k,s) rep's run or part of the preceding
     * SMEM's. Byte-identical: the destination would have
     * resolved to exactly these coordinates in exactly this order. */
    if (!copy_dst.empty()) {
        if (ks_measure) ks_t_scat0 = std::chrono::steady_clock::now();
        const size_t ndup = copy_dst.size();
        for (size_t d = 0; d < ndup; d++) {
            /* An empty SMEM (s == 0) records a zero-length job, and a caller
             * whose SMEMs are all empty may pass no coordinate buffer: skip
             * it before forming a pointer (memcpy with a null pointer is
             * undefined even at length 0). */
            if (copy_cnt[d] == 0) continue;
            memcpy(coordArray + copy_dst[d],
                   coordArray + copy_src[d],
                   (size_t)copy_cnt[d] * sizeof(int64_t));
        }
        if (ks_measure)
            ks_scatter_ns = std::chrono::duration<double, std::nano>(
                                std::chrono::steady_clock::now() - ks_t_scat0).count();
    }

    /* Net-cycles decision (AUTO, measuring): overhead is the dedup-specific
     * bookkeeping (building the (k,s) table during staging + the scatter
     * memcpy); benefit is the LF-walk time the skipped duplicate positions
     * would have cost, at this chunk's MEASURED per-distinct-position resolve
     * rate. Feed the signed net (overhead - benefit) to the controller. Guard
     * on real signal (some distinct work resolved, some dup skipped, timers
     * nonzero) so a degenerate chunk doesn't feed noise into the z-test. */
    if (ks_measure && ks_distinct_positions > 0 && ks_dup_positions > 0
        && ks_kernel_ns > 0.0) {
        const double c_pos      = ks_kernel_ns / (double)ks_distinct_positions;
        const double benefit_ns = (double)ks_dup_positions * c_pos;
        const double overhead_ns = ks_stage_ns + ks_scatter_ns;
        ks_net_observe(overhead_ns - benefit_ns, ks_distinct_positions + ks_dup_positions);
    }
    /* pos_ar is the reused thread-local scratch — no free here. */
}

/* One worker's share of sa_hi_pack: words [w_begin, w_end) of the call. */
struct SaHiPackJob {
    const int8_t *src; int64_t n, per_word, w0, w_begin, w_end; int log2; uint64_t mask; uint64_t *dst; int bad;
};

static void *sa_hi_pack_worker(void *arg)
{
    SaHiPackJob *j = static_cast<SaHiPackJob *>(arg);
    int bad = 0;
    for (int64_t w = j->w_begin; w < j->w_end; ++w) {
        const int64_t b = w * j->per_word;
        const int64_t e = (b + j->per_word < j->n) ? b + j->per_word : j->n;
        if (j->log2 == 0 && e - b == 64) {
            /* 1 bit per sample, a whole word: gather 8 bytes at a time. Each byte must be 0
             * or 1; multiplying by 0x0102040810204080 moves byte k's low bit to bit 56 + k
             * (every other partial product lands below bit 56 at a distinct position, or
             * above bit 63, so nothing carries into the top byte). */
            uint64_t word = 0, any_high = 0;
            for (int k = 0; k < 8; ++k) {
                uint64_t x;
                memcpy(&x, j->src + b + 8 * k, sizeof(x));
                any_high |= x & 0xfefefefefefefefeull;
                word |= ((x * 0x0102040810204080ull) >> 56) << (8 * k);
            }
            bad |= any_high != 0;
            j->dst[j->w0 + w] = word;
            continue;
        }
        uint64_t word = 0;
        for (int64_t i = b; i < e; ++i) {
            const uint64_t v = (uint8_t)j->src[i];
            bad |= (v & ~j->mask) != 0;
            word |= (v & j->mask) << ((i - b) << j->log2);
        }
        j->dst[j->w0 + w] = word;
    }
    j->bad = bad;
    return NULL;
}

bool FMI_search::sa_hi_pack(const int8_t *src, int64_t first, int64_t n, int log2, uint64_t *dst,
                            int nthreads)
{
    const int64_t per_word = 64 >> log2;
    xassert(first % per_word == 0, "sa_hi_pack: first sample is not on a word boundary");
    const uint64_t mask = sa_hi_mask_for(log2);
    const int64_t nw = (n + per_word - 1) / per_word;
    /* Pthreads, as the index load's parallel reads use, with the same inline fallback when a
     * thread cannot be spawned. This file is compiled with OpenMP, but its OpenMP loop
     * (densify_sa_into) is #ifdef _OPENMP; the pack does not depend on it either way. Each worker
     * owns whole words, so the result does not depend on the split. */
    int T = nthreads > 1 ? nthreads : 1;
    if (T > 64) T = 64;
    if ((int64_t)T > nw / 4096) T = nw / 4096 > 1 ? (int)(nw / 4096) : 1;
    std::vector<SaHiPackJob> jobs((size_t)T);
    std::vector<pthread_t> tids((size_t)T);
    std::vector<bool> spawned((size_t)T, false);
    for (int t = 0; t < T; ++t)
        jobs[t] = SaHiPackJob{ src, n, per_word, first / per_word, nw * t / T, nw * (t + 1) / T, log2, mask, dst, 0 };
    for (int t = 1; t < T; ++t) {
        if (pthread_create(&tids[t], NULL, sa_hi_pack_worker, &jobs[t]) == 0) spawned[t] = true;
        else sa_hi_pack_worker(&jobs[t]);
    }
    sa_hi_pack_worker(&jobs[0]);
    int bad = 0;
    for (int t = 0; t < T; ++t) {
        if (t > 0 && spawned[t]) pthread_join(tids[t], NULL);
        bad |= jobs[t].bad;
    }
    return bad == 0;
}

/* ===== The public drivers: one instantiation per checkpoint layout =====
 * Each picks the layout once per call (a batch of reads, or of SMEMs to
 * resolve), so no occurrence lookup tests it; the default layout's
 * instantiation is that layout's code alone. */
void FMI_search::getSMEMsOnePosOneThread(uint8_t *enc_qdb, int32_t *query_pos_array, int32_t *min_intv_array,
                                         int32_t *rid_array, int32_t numReads, int32_t batch_size,
                                         const bseq1_t *seq_, int32_t *query_cum_len_ar,
                                         int32_t max_readlength, int32_t minSeedLen, SMEM *matchArray,
                                         int64_t *__numTotalSmem)
{
    if (cp_compact && cp_pair)
        getSMEMsOnePosOneThread_t<2>(enc_qdb, query_pos_array, min_intv_array, rid_array, numReads,
                                     batch_size, seq_, query_cum_len_ar, max_readlength, minSeedLen,
                                     matchArray, __numTotalSmem);
    else if (cp_compact)
        getSMEMsOnePosOneThread_t<1>(enc_qdb, query_pos_array, min_intv_array, rid_array, numReads,
                                        batch_size, seq_, query_cum_len_ar, max_readlength, minSeedLen,
                                        matchArray, __numTotalSmem);
    else
        getSMEMsOnePosOneThread_t<0>(enc_qdb, query_pos_array, min_intv_array, rid_array, numReads,
                                         batch_size, seq_, query_cum_len_ar, max_readlength, minSeedLen,
                                         matchArray, __numTotalSmem);
}

void FMI_search::getSMEMsOnePosOneThread_lockstep(uint8_t *enc_qdb, int32_t *query_pos_array,
                                                  int32_t *min_intv_array, int32_t *rid_array,
                                                  int32_t numReads, int32_t batch_size, const bseq1_t *seq_,
                                                  int32_t *query_cum_len_ar, int32_t max_readlength,
                                                  int32_t minSeedLen, SMEM *matchArray,
                                                  int64_t *__numTotalSmem, BsdFirstWalkHint *bsd_hint)
{
    /* --meth with the seed text read through the original pac
     * (set_meth_s1_text) runs its own instantiation, so the plain walk's code
     * is unchanged. */
    if (!ms1_start.empty()) {
        if (cp_compact && cp_pair)
            getSMEMsOnePosOneThread_lockstep_t<2, true>(enc_qdb, query_pos_array, min_intv_array,
                                                        rid_array, numReads, batch_size, seq_,
                                                        query_cum_len_ar, max_readlength, minSeedLen,
                                                        matchArray, __numTotalSmem, bsd_hint);
        else if (cp_compact)
            getSMEMsOnePosOneThread_lockstep_t<1, true>(enc_qdb, query_pos_array, min_intv_array,
                                                           rid_array, numReads, batch_size, seq_,
                                                           query_cum_len_ar, max_readlength, minSeedLen,
                                                           matchArray, __numTotalSmem, bsd_hint);
        else
            getSMEMsOnePosOneThread_lockstep_t<0, true>(enc_qdb, query_pos_array, min_intv_array,
                                                            rid_array, numReads, batch_size, seq_,
                                                            query_cum_len_ar, max_readlength, minSeedLen,
                                                            matchArray, __numTotalSmem, bsd_hint);
        return;
    }
    if (cp_compact && cp_pair)
        getSMEMsOnePosOneThread_lockstep_t<2>(enc_qdb, query_pos_array, min_intv_array, rid_array,
                                              numReads, batch_size, seq_, query_cum_len_ar,
                                              max_readlength, minSeedLen, matchArray, __numTotalSmem,
                                              bsd_hint);
    else if (cp_compact)
        getSMEMsOnePosOneThread_lockstep_t<1>(enc_qdb, query_pos_array, min_intv_array, rid_array,
                                                 numReads, batch_size, seq_, query_cum_len_ar,
                                                 max_readlength, minSeedLen, matchArray, __numTotalSmem,
                                                 bsd_hint);
    else
        getSMEMsOnePosOneThread_lockstep_t<0>(enc_qdb, query_pos_array, min_intv_array, rid_array,
                                                  numReads, batch_size, seq_, query_cum_len_ar,
                                                  max_readlength, minSeedLen, matchArray, __numTotalSmem,
                                                  bsd_hint);
}

int64_t FMI_search::bwtSeedStrategyAllPosOneThread(uint8_t *enc_qdb, int32_t *max_intv_array, int32_t numReads,
                                                   const bseq1_t *seq_, int32_t *query_cum_len_ar,
                                                   int32_t minSeedLen, SMEM *matchArray)
{
    return cp_compact
        ? bwtSeedStrategyAllPosOneThread_compact(enc_qdb, max_intv_array, numReads, seq_, query_cum_len_ar,
                                                 minSeedLen, matchArray)
        : bwtSeedStrategyAllPosOneThread_t<0>(enc_qdb, max_intv_array, numReads, seq_, query_cum_len_ar,
                                                  minSeedLen, matchArray);
}

int64_t FMI_search::bwtSeedStrategyAllPosOneThread_compact(uint8_t *enc_qdb, int32_t *max_intv_array,
                                                           int32_t numReads, const bseq1_t *seq_,
                                                           int32_t *query_cum_len_ar, int32_t minSeedLen,
                                                           SMEM *matchArray)
{
    if (cp_pair)
        return bwtSeedStrategyAllPosOneThread_t<2>(enc_qdb, max_intv_array, numReads, seq_, query_cum_len_ar,
                                                   minSeedLen, matchArray);
    return bwtSeedStrategyAllPosOneThread_t<1>(enc_qdb, max_intv_array, numReads, seq_, query_cum_len_ar,
                                                  minSeedLen, matchArray);
}

/* One bwtSeed lockstep instantiation, called with the dispatchers' own
 * arguments (bwtSeedStrategyAllPosOneThread_lockstep and its two out-of-line
 * drivers). */
#define BSD_LOCKSTEP_CALL(PL_, BWD_)                                                         \
    bwtSeedStrategyAllPosOneThread_lockstep_t<PL_, BWD_>(enc_qdb, max_intv_array, numReads, seq_, \
                                                         query_cum_len_ar, minSeedLen, matchArray, \
                                                         max_readlength, bsd_hint)

int64_t FMI_search::bwtSeedStrategyAllPosOneThread_lockstep(uint8_t *enc_qdb, int32_t *max_intv_array,
                                                            int32_t numReads, const bseq1_t *seq_,
                                                            int32_t *query_cum_len_ar, int32_t minSeedLen,
                                                            SMEM *matchArray, int32_t max_readlength,
                                                            const BsdFirstWalkHint *bsd_hint)
{
    /* g_bwtseed_bwd_start picks the drivers with the walks' right-to-left start
     * (bsd_plan_jump); without it the driver is the forward walk alone. Same
     * seeds either way in (rid, m, n, k, s). The compact and low-memory layouts'
     * drivers sit behind one out-of-line call
     * (bwtSeedStrategyAllPosOneThread_lockstep_compact)
     * and the default layout's right-to-left driver behind another
     * (bwtSeedStrategyAllPosOneThread_lockstep_bwd), so this function, and so its
     * callers once the link inlines it, carries the default layout's forward
     * driver alone: with all four driver copies inlined, the link stopped
     * inlining mem_collect_smem into mem_kernel1_core and moved the seeding code. */
    if (cp_compact)
        return bwtSeedStrategyAllPosOneThread_lockstep_compact(enc_qdb, max_intv_array, numReads, seq_,
                                                               query_cum_len_ar, minSeedLen, matchArray,
                                                               max_readlength, bsd_hint);
    if (g_bwtseed_bwd_start)
        return bwtSeedStrategyAllPosOneThread_lockstep_bwd(enc_qdb, max_intv_array, numReads, seq_,
                                                            query_cum_len_ar, minSeedLen, matchArray,
                                                            max_readlength, bsd_hint);
    return BSD_LOCKSTEP_CALL(0, false);
}

/* The default layout's right-to-left driver, kept out of line
 * (bwtSeedStrategyAllPosOneThread_lockstep). */
__attribute__((noinline))
int64_t FMI_search::bwtSeedStrategyAllPosOneThread_lockstep_bwd(uint8_t *enc_qdb, int32_t *max_intv_array,
                                                                int32_t numReads, const bseq1_t *seq_,
                                                                int32_t *query_cum_len_ar, int32_t minSeedLen,
                                                                SMEM *matchArray, int32_t max_readlength,
                                                                const BsdFirstWalkHint *bsd_hint)
{
    return BSD_LOCKSTEP_CALL(0, true);
}

int64_t FMI_search::bwtSeedStrategyAllPosOneThread_lockstep_compact(uint8_t *enc_qdb,
                                                                    int32_t *max_intv_array, int32_t numReads,
                                                                    const bseq1_t *seq_,
                                                                    int32_t *query_cum_len_ar,
                                                                    int32_t minSeedLen, SMEM *matchArray,
                                                                    int32_t max_readlength,
                                                                    const BsdFirstWalkHint *bsd_hint)
{
    if (cp_pair) {
        if (g_bwtseed_bwd_start) return BSD_LOCKSTEP_CALL(2, true);
        return BSD_LOCKSTEP_CALL(2, false);
    }
    if (g_bwtseed_bwd_start) return BSD_LOCKSTEP_CALL(1, true);
    return BSD_LOCKSTEP_CALL(1, false);
}
#undef BSD_LOCKSTEP_CALL

void FMI_search::get_sa_entries(SMEM *smemArray, int64_t *coordArray, int32_t *coordCountArray, uint32_t count,
                                int32_t max_occ, int tid)
{
    if (cp_compact && cp_pair) get_sa_entries_t<2>(smemArray, coordArray, coordCountArray, count, max_occ, tid);
    else if (cp_compact) get_sa_entries_t<1>(smemArray, coordArray, coordCountArray, count, max_occ, tid);
    else            get_sa_entries_t<0>(smemArray, coordArray, coordCountArray, count, max_occ, tid);
}

void FMI_search::get_sa_entries_prefetch(SMEM *smemArray, int64_t *coordArray, int64_t *coordCountArray,
                                         int64_t count, const int32_t max_occ, int tid, int64_t &id_,
                                         int drop_sentinel_offset, bool trust_s1_tag)
{
    if (cp_compact && cp_pair)
        get_sa_entries_prefetch_t<2>(smemArray, coordArray, coordCountArray, count, max_occ, tid, id_,
                                     drop_sentinel_offset, trust_s1_tag);
    else if (cp_compact)
        get_sa_entries_prefetch_t<1>(smemArray, coordArray, coordCountArray, count, max_occ, tid, id_,
                                        drop_sentinel_offset, trust_s1_tag);
    else
        get_sa_entries_prefetch_t<0>(smemArray, coordArray, coordCountArray, count, max_occ, tid, id_,
                                         drop_sentinel_offset, trust_s1_tag);
}

static int64_t g_sa_hi_read_chunk = (int64_t)1 << 20;

/* One worker of sa_hi_pread_pack: samples [first, first + n) of the call, read a piece at a
 * time into a small private buffer and packed while the piece is still in cache. A worker
 * that cannot read a piece stops there and leaves the diagnostic in io_err (empty
 * otherwise) for sa_hi_pread_pack to report once every worker has joined. */
struct SaHiPreadJob {
    int fd; off_t off; int64_t first, n, piece; int log2; uint64_t *dst; int bad, oom;
    char io_err[256];
};

static void *sa_hi_pread_worker(void *arg)
{
    SaHiPreadJob *j = static_cast<SaHiPreadJob *>(arg);
    if (j->n <= 0) return NULL;
    int8_t *buf = (int8_t *)malloc((size_t)(j->n < j->piece ? j->n : j->piece));
    if (buf == NULL) { j->oom = 1; return NULL; }
    for (int64_t s = 0; s < j->n; s += j->piece) {
        const int64_t m = (j->n - s < j->piece) ? j->n - s : j->piece;
        PreadChunk c{ j->fd, (char *)buf, (size_t)m, j->off + (off_t)s };
        if (!pread_chunk_read(&c, j->io_err, sizeof j->io_err)) break;
        if (!FMI_search::sa_hi_pack(buf, j->first + s, m, j->log2, j->dst, 1)) { j->bad = 1; break; }
    }
    free(buf);
    return NULL;
}

int FMI_search::sa_hi_pread_pack(int fd, const char *path, off_t off, int64_t n, int log2,
                                 uint64_t *dst, int nthreads, char *io_err, size_t io_err_len)
{
    if (io_err != NULL && io_err_len > 0) io_err[0] = '\0';
    /* Split the samples into up to nthreads whole-word ranges (the index load's worker
     * count for this many bytes); each worker reads its range a piece at a time and packs
     * it at once, so the bytes are read from cache and never resident in full. */
    const int T = n > 0 ? fmi_pread_worker_count((size_t)n, nthreads) : 1;
    const int64_t per = ((n + T - 1) / T + 63) / 64 * 64;
    std::vector<SaHiPreadJob> jobs((size_t)T);
    std::vector<pthread_t> tids((size_t)T);
    std::vector<bool> spawned((size_t)T, false);
    for (int t = 0; t < T; ++t) {
        const int64_t b = (int64_t)t * per < n ? (int64_t)t * per : n;
        const int64_t e = b + per < n ? b + per : n;
        const int wfd = (t == 0 || e <= b) ? fd : open_worker_fd(path, fd);
        jobs[(size_t)t] = SaHiPreadJob{ wfd, off + (off_t)b, b, e - b, g_sa_hi_read_chunk, log2, dst,
                                        0, 0, {0} };
    }
    for (int t = 1; t < T; ++t) {
        if (pthread_create(&tids[(size_t)t], NULL, sa_hi_pread_worker, &jobs[(size_t)t]) == 0)
            spawned[(size_t)t] = true;
        else
            sa_hi_pread_worker(&jobs[(size_t)t]);
    }
    sa_hi_pread_worker(&jobs[0]);
    int bad = 0, oom = 0;
    for (int t = 0; t < T; ++t) {
        if (t > 0 && spawned[(size_t)t]) pthread_join(tids[(size_t)t], NULL);
        if (jobs[(size_t)t].fd != fd) close(jobs[(size_t)t].fd);
        bad |= jobs[(size_t)t].bad;
        oom |= jobs[(size_t)t].oom;
    }
    /* Every worker has joined and released its buffer and descriptor: report the first read
     * failure, which leaves part of dst unpacked, ahead of the other outcomes. */
    for (const SaHiPreadJob &j : jobs) {
        if (j.io_err[0] == '\0') continue;
        if (io_err == NULL || io_err_len == 0) err_fatal_quick_stderr(NULL, "%s", j.io_err);
        snprintf(io_err, io_err_len, "%s", j.io_err);
        return SA_HI_READ_IO;
    }
    return oom ? SA_HI_READ_OOM : bad ? SA_HI_READ_RANGE : 0;
}

int64_t FMI_search::sa_hi_read_chunk() { return g_sa_hi_read_chunk; }

void FMI_search::set_sa_hi_read_chunk(int64_t n)
{
    xassert(n > 0 && n % 64 == 0, "set_sa_hi_read_chunk: chunk must be a positive multiple of 64");
    g_sa_hi_read_chunk = n;
}
