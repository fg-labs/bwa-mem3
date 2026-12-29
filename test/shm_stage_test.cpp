/* bwa_shm_stage holds the stager lock only for registry bookkeeping, marks a
 * segment complete only after the pack, and recovers from an interrupted or
 * failed stage. Every check stages a small index under private per-run
 * registry, lock and segment names, so the host registry is never touched.
 *
 * Usage: shm_stage_test <indexed-prefix>   (e.g. test/fixtures/phix.fa)
 */

// Distinct stage/destroy symbols, so an accidental archive fallback cannot
// satisfy those calls with the global-name implementation. The other symbols
// defined here keep libbwa's bwa_shm.o out of the link, as in
// shm_lock_destroy_test.
#define bwa_shm_stage   test_private_shm_stage
#define bwa_shm_destroy test_private_shm_destroy
#include "bwa_shm.h"
#include "framework/stderr_capture.h"
#include "framework/temp_dir.h"
#include "framework/temp_index.h"
#include "framework/scoped_env.h"

#include <algorithm>
#include <semaphore.h>
#include <signal.h>
#include <sys/ipc.h>
#include <sys/mman.h>
#include <sys/shm.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <fcntl.h>
#include <unistd.h>
#include <cerrno>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <stdexcept>
#include <string>
#include <vector>

static char private_control[32], private_lock[32], private_index[32];
// The names older releases shared with upstream bwa (src only reads the registry
// and segments); a case stages as an older release by swapping them in.
static char private_legacy_control[32], private_legacy_lock[32], private_legacy_index[32];
// The wait deadline and the /dev/shm probe are test-controlled: a child sets
// g_wait_s before staging, and g_fake_free_bytes >= 0 makes the probe report
// that many free bytes (otherwise it fails, so the preflight is skipped).
// g_fake_frsize is the allocation unit the probe reports (f_bavail counts
// whole units of it).
static int g_wait_s = 30;
static long long g_fake_free_bytes = -1, g_retry_free_bytes = -1;
static unsigned long g_fake_frsize = 1;
static uint64_t *g_finish_tag = NULL;
static int g_statvfs_calls = 0, g_statvfs_fail_call = 0;
static int fake_statvfs(const char *, struct statvfs *v) {
    ++g_statvfs_calls;
    if (g_statvfs_calls == g_statvfs_fail_call) { errno = EIO; return -1; }
    const long long free_bytes = g_statvfs_calls > 1 && g_retry_free_bytes >= 0
                                   ? g_retry_free_bytes : g_fake_free_bytes;
    if (free_bytes < 0) return -1;
    memset(v, 0, sizeof *v);
    v->f_frsize = g_fake_frsize;
    v->f_bavail = (fsblkcnt_t)((unsigned long long)free_bytes / g_fake_frsize);
    // Finish after recording this free-space sample, before the next
    // reservation walk. A later probe may report fewer free bytes.
    if (g_finish_tag != NULL) {
        __atomic_store_n(g_finish_tag, BWA_SHM_SEED_JUMP_TAG, __ATOMIC_RELEASE);
        g_finish_tag = NULL;
    }
    return 0;
}
// How long `shm -d` waits for a stager lock that another process holds.
static int g_destroy_wait_ms = 5000;
#define BWA_SHM_DESTROY_LOCK_WAIT_MS g_destroy_wait_ms
// A 1 GB stage is test-controlled too: by default it makes an ordinary System V
// segment of whole 64 KiB "pages", which needs no huge page pool, and
// g_token != 0 fixes the stage token, and so the segment's key.
static int g_huge_flags = 0;
static unsigned long long g_huge_page = 65536;
static uint64_t g_token = 0;
static uint64_t stage_token(void);
static uint64_t test_token(void) { return g_token != 0 ? g_token : stage_token(); }
// g_host_is_amd stands in for the host CPU vendor, so the AMD refusal is
// tested on every host and the other 1 GB cases run on AMD hosts too;
// g_rmid_forced likewise for kernel.shm_rmid_forced (1 set, 0 not, -1 it
// cannot be read). g_rmid_fails makes the removal of a System V segment fail
// with EPERM, as for another user's.
static bool g_host_is_amd = false;
static bool test_host_is_amd(void) { return g_host_is_amd; }
#define BWA_SHM_HOST_IS_AMD test_host_is_amd
static int g_rmid_forced = 0;
static int test_rmid_forced(void) {
    if (g_rmid_forced < 0) errno = EACCES;
    return g_rmid_forced;
}
#define BWA_SHM_RMID_FORCED test_rmid_forced
static bool g_rmid_fails = false;
static int test_rmid(int id) {
    if (!g_rmid_fails) return shmctl(id, IPC_RMID, NULL);
    errno = EPERM;
    return -1;
}
#define BWA_SHM_RMID(id) test_rmid(id)
// g_unlink_fails makes the unlink of an index segment fail with EACCES.
static bool g_unlink_fails = false;
static int test_unlink(const char *path) {
    if (!g_unlink_fails) return shm_unlink(path);
    errno = EACCES;
    return -1;
}
#define BWA_SHM_UNLINK(path) test_unlink(path)
#define BWA_SHM_HUGE_FLAGS g_huge_flags
#define BWA_SHM_HUGE_PAGE g_huge_page
#define BWA_SHM_STAGE_TOKEN test_token
#define BWA_SHM_STAGE_WAIT_S g_wait_s
#define BWA_SHM_STATVFS fake_statvfs
// Refuse only the section-directory (1) or tag-page (2) mapping, not headers.
static int g_probe_fail_part = 0;
static void *test_probe_mmap(size_t len, int fd, off_t off) {
    if ((g_probe_fail_part == 1 && off == 0) || (g_probe_fail_part == 2 && off != 0)) {
        errno = ENOMEM;
        return MAP_FAILED;
    }
    return mmap(NULL, len, PROT_READ, MAP_SHARED, fd, off);
}
#define BWA_SHM_PROBE_MMAP test_probe_mmap
// Either capacity sample may lose access to another stage's header.
static int g_header_fail_sample = -1;
static int g_header_failures = 0;
// Refuse a read-only mapping of a whole index segment, not one of its header or
// of the registry.
static bool g_index_map_fails = false;
static void *test_header_mmap(void *addr, size_t len, int prot, int flags, int fd, off_t off) {
    if (g_index_map_fails && len > sizeof(bwa_shm_header_t) && len != BWA_SHM_CTL_SIZE &&
        prot == PROT_READ && fd >= 0) {
        errno = ENOMEM;
        return MAP_FAILED;
    }
    if (g_statvfs_calls == g_header_fail_sample && len == sizeof(bwa_shm_header_t) &&
        prot == PROT_READ && off == 0) {
        ++g_header_failures;
        errno = ENOMEM;
        return MAP_FAILED;
    }
    return mmap(addr, len, prot, flags, fd, off);
}
// Report nonzero allocation after the failed header read, even on macOS where
// POSIX shm st_blocks is zero, so wrongly crediting those blocks is observable.
static bool g_credit_after_header_fail = false;
static int test_credit_fstat(int fd, struct stat *st) {
    const int rc = fstat(fd, st);
    if (rc == 0 && g_credit_after_header_fail && g_header_failures != 0) st->st_blocks = 8;
    return rc;
}
#define mmap test_header_mmap
#define fstat test_credit_fstat
#undef BWA_SHM_CTL_NAME
#undef BWA_SHM_LOCK_NAME
#undef BWA_SHM_IDX_PREFIX
#define BWA_SHM_CTL_NAME private_control
#define BWA_SHM_LOCK_NAME private_lock
#define BWA_SHM_IDX_PREFIX private_index
#undef BWA_SHM_LEGACY_CTL_NAME
#undef BWA_SHM_LEGACY_IDX_PREFIX
#define BWA_SHM_LEGACY_CTL_NAME private_legacy_control
#define BWA_SHM_LEGACY_IDX_PREFIX private_legacy_index
#include "../src/bwa_shm.cpp"
#undef mmap
#undef fstat
#undef BWA_SHM_CTL_NAME
#undef BWA_SHM_LOCK_NAME
#undef BWA_SHM_IDX_PREFIX
#undef BWA_SHM_LEGACY_CTL_NAME
#undef BWA_SHM_LEGACY_IDX_PREFIX
#undef bwa_shm_stage
#undef bwa_shm_destroy

#define CHECK(cond) do { \
    if (!(cond)) throw std::runtime_error(std::string("CHECK failed: ") + #cond + \
                                          " (line " + std::to_string(__LINE__) + ")"); \
} while (0)

namespace {

const char *g_source = NULL;   // indexed prefix from argv[1]

// One case's private namespace: a fresh token, with the registry and lock
// reserved by O_EXCL. Destruction unlinks the token's registry, lock and the
// segments for `bases` (all names only this run can have created).
struct Names {
    bwa_tests::TempDir dir{"ss"};
    std::string segment;                 // the first base's segment
    std::vector<std::string> segments;
    explicit Names(std::initializer_list<const char *> bases) {
        const std::string token = dir.path().substr(dir.path().rfind('.') + 1);
        CHECK(token.size() == 6);
        snprintf(private_control, sizeof private_control, "/ss%sc", token.c_str());
        snprintf(private_lock, sizeof private_lock, "/ss%sl", token.c_str());
        snprintf(private_index, sizeof private_index, "/ss%s-", token.c_str());
        snprintf(private_legacy_control, sizeof private_legacy_control, "/ss%sC", token.c_str());
        snprintf(private_legacy_lock, sizeof private_legacy_lock, "/ss%sL", token.c_str());
        snprintf(private_legacy_index, sizeof private_legacy_index, "/ss%s_", token.c_str());
        for (const char *base : bases) segments.push_back(std::string(private_index) + base);
        segment = segments.at(0);
        const int fd = shm_open(private_control, O_CREAT | O_EXCL | O_RDWR, 0600);
        CHECK(fd >= 0);
        close(fd);
        sem_t *s = sem_open(private_lock, O_CREAT | O_EXCL, 0600, 1);
        CHECK(s != SEM_FAILED);
        sem_close(s);
        for (const std::string &seg : segments)
            CHECK(shm_open(seg.c_str(), O_RDONLY, 0) < 0 && errno == ENOENT);
    }
    ~Names() {
        for (const std::string &seg : segments) shm_unlink(seg.c_str());
        shm_unlink(private_control);
        sem_unlink(private_lock);
        shm_unlink(private_legacy_control);
        sem_unlink(private_legacy_lock);
    }
    // An index prefix named `base` in this case's directory: symlinks to the
    // source index files, or copies when the case alters them.
    std::string prefix(const char *base, bool copy = false) const {
        const std::string p = dir.file(base);
        for (const char *suffix : {".ann", ".amb", ".pac", ".bwt.2bit.64"}) {
            const std::string src = std::string(g_source) + suffix, dst = p + suffix;
            if (!copy) { CHECK(symlink(src.c_str(), dst.c_str()) == 0); continue; }
            FILE *in = fopen(src.c_str(), "rb"), *out = fopen(dst.c_str(), "wb");
            CHECK(in != NULL && out != NULL);
            char buf[1 << 16];
            size_t n;
            while ((n = fread(buf, 1, sizeof buf, in)) > 0) CHECK(fwrite(buf, 1, n, out) == n);
            fclose(in);
            CHECK(fclose(out) == 0);
        }
        return p;
    }
};

bool segment_exists(const std::string &name) {
    const int fd = shm_open(name.c_str(), O_RDONLY, 0);
    if (fd < 0) { CHECK(errno == ENOENT); return false; }
    close(fd);
    return true;
}

// Registry entry names, via the implementation's own parser.
std::vector<std::string> entries() {
    std::vector<std::string> out;
    CHECK(ctl_walk([](int64_t, const char *name, void *ctx) {
        static_cast<std::vector<std::string> *>(ctx)->push_back(name);
        return 0;
    }, &out) == 0);
    return out;
}

// The stager lock exists.
bool lock_exists() {
    sem_t *s = sem_open(private_lock, 0);
    if (s == SEM_FAILED) return false;
    sem_close(s);
    return true;
}

// The stager lock is free: a non-blocking take succeeds (and is undone).
bool lock_free() {
    sem_t *s = sem_open(private_lock, 0);
    if (s == SEM_FAILED) return errno == ENOENT;
    const bool got = sem_trywait(s) == 0;
    if (got) sem_post(s);
    sem_close(s);
    return got;
}

// bwa_shm_list's output, captured through a pipe.
std::string list_output() {
    fflush(stdout);
    int p[2];
    CHECK(pipe(p) == 0);
    const int saved = dup(STDOUT_FILENO);
    dup2(p[1], STDOUT_FILENO);
    close(p[1]);
    const int rc = bwa_shm_list();
    fflush(stdout);
    dup2(saved, STDOUT_FILENO);
    close(saved);
    std::string out;
    char buf[512];
    ssize_t n;
    while ((n = read(p[0], buf, sizeof buf)) > 0) out.append(buf, (size_t)n);
    close(p[0]);
    CHECK(rc == 0);
    return out;
}

// Release what bwa_shm_attach returned, as the aligner does.
void detach(uint8_t *m, size_t map_len) { bwa_shm_detach(m, map_len); }

// Attach succeeds and its bytes equal those of the index packed
// (bwa_shm_pack_from_disk) in the default, compact or low-memory layout; with
// `want_map_len`, the mapping is that long.
void check_attach_matches(const std::string &prefix, size_t want_map_len = 0,
                          bool compact = false, bool low_memory = false) {
    size_t len = 0, map_len = 0;
    uint8_t *m = bwa_shm_attach(prefix.c_str(), &len, &map_len);
    CHECK(m != NULL);
    CHECK(map_len >= len);
    CHECK(want_map_len == 0 || map_len == want_map_len);
    uint8_t *disk = NULL;
    uint64_t disk_len = 0;
    CHECK(bwa_shm_pack_from_disk(prefix.c_str(), &disk, &disk_len, compact, low_memory) == 0);
    CHECK(len == disk_len);
    // The staged header also carries the stager PID and token in reserved[0..1];
    // the rest of reserved stays zero.
    const size_t r0 = offsetof(bwa_shm_header_t, reserved);
    CHECK(std::memcmp(m, disk, r0) == 0);
    const bwa_shm_header_t *h = (const bwa_shm_header_t *)m;
    CHECK(h->reserved[0] != 0 && (h->reserved[1] & 1) == 1);
    CHECK(h->reserved[2] == 0 && h->reserved[3] == 0 && h->reserved[4] == 0);
    // BNS_STRUCT and BNS_ANNS are memcpys of the packer's structs, so their
    // pointer fields are that process's heap addresses. Blank both sections in
    // copies, compare every other byte, then the scalars of the two structs.
    std::vector<uint8_t> a(m, m + len), b(disk, disk + len);
    uint64_t soff = 0, ssize = 0, aoff = 0, asize = 0;
    CHECK(bwa_shm_section_find(disk, BWA_SHM_SEC_BNS_STRUCT, &soff, &ssize) == 0);
    CHECK(bwa_shm_section_find(disk, BWA_SHM_SEC_BNS_ANNS, &aoff, &asize) == 0);
    CHECK(ssize == sizeof(bntseq_t) && asize % sizeof(bntann1_t) == 0);
    for (uint8_t *v : {a.data(), b.data()}) {
        std::memset(v + r0, 0, 16);
        std::memset(v + soff, 0, ssize);
        std::memset(v + aoff, 0, asize);
    }
    CHECK(a == b);
    bntseq_t sb, db;
    std::memcpy(&sb, m + soff, sizeof sb);
    std::memcpy(&db, disk + soff, sizeof db);
    CHECK(sb.l_pac == db.l_pac && sb.n_seqs == db.n_seqs && sb.n_holes == db.n_holes
          && sb.seed == db.seed);
    for (uint64_t k = 0; k < asize / sizeof(bntann1_t); ++k) {
        bntann1_t sa, da;
        std::memcpy(&sa, m + aoff + k * sizeof sa, sizeof sa);
        std::memcpy(&da, disk + aoff + k * sizeof da, sizeof da);
        CHECK(sa.offset == da.offset && sa.len == da.len && sa.n_ambs == da.n_ambs
              && sa.gi == da.gi && sa.is_alt == da.is_alt);
    }
    free(disk);
    detach(m, map_len);
}

// Create segment `name` by hand, `size` bytes, with a header of `magic`, PID
// `pid`, token `token` and total_size `declared` (0: `size`) when size allows.
// With `fill`, every byte is written, so tmpfs allocates every page.
void make_segment(const std::string &name, size_t size, uint64_t magic, uint64_t pid,
                  uint64_t token, uint64_t declared = 0, bool fill = false) {
    const int fd = shm_open(name.c_str(), O_CREAT | O_EXCL | O_RDWR, 0600);
    CHECK(fd >= 0);
    if (size > 0) {
        CHECK(ftruncate(fd, (off_t)size) == 0);
        void *m = mmap(NULL, size, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        CHECK(m != MAP_FAILED);
        if (fill) memset(m, 0xa5, size);
        bwa_shm_header_t hdr;
        memset(&hdr, 0, sizeof hdr);
        hdr.magic = magic;
        hdr.version = BWA_SHM_VERSION;
        hdr.total_size = declared != 0 ? declared : size;
        hdr.reserved[0] = pid;
        hdr.reserved[1] = token;
        memcpy(m, &hdr, sizeof hdr);
        munmap(m, size);
    }
    close(fd);
}

// The header of segment `name` (CHECKs it exists and is header-sized).
bwa_shm_header_t read_header(const std::string &name) {
    const int fd = shm_open(name.c_str(), O_RDONLY, 0);
    CHECK(fd >= 0);
    void *m = mmap(NULL, sizeof(bwa_shm_header_t), PROT_READ, MAP_SHARED, fd, 0);
    close(fd);
    CHECK(m != MAP_FAILED);
    bwa_shm_header_t hdr;
    memcpy(&hdr, m, sizeof hdr);
    munmap(m, sizeof hdr);
    return hdr;
}

// Append a registry entry by hand, through the implementation's own writer
// path (under the private lock).
void register_entry(const char *name, int64_t l_mem) {
    sem_t *lock = ctl_lock_acquire();
    CHECK(lock != NULL);
    int fd = -1;
    void *m = ctl_open_rw(&fd);
    CHECK(m != NULL);
    ctl_header h = ctl_header_load(m);
    memcpy((uint8_t *)m + h.next_write, &l_mem, sizeof l_mem);
    memcpy((uint8_t *)m + h.next_write + sizeof l_mem, name, strlen(name) + 1);
    h.n_entries++;
    h.next_write = (uint16_t)(h.next_write + sizeof l_mem + strlen(name) + 1);
    ctl_header_store(m, h);
    ctl_close(m, fd);
    ctl_lock_release(lock);
}

// Per-child hook behaviour; the child's map hook dispatches on it.
enum HookMode { HOOK_NONE, HOOK_PAUSE, HOOK_SIGKILL, HOOK_FIFO_INPUT, HOOK_FATAL_INPUT,
                HOOK_DESTROY, HOOK_SIGBUS, HOOK_SHORT_SA };
HookMode g_mode = HOOK_NONE;
int g_ready_fd = -1, g_go_fd = -1;
// Parent-side pipe ends of live paused stagers; every stage child closes them,
// so only the parent can release (EOF) a paused stager.
std::vector<int> g_child_close;
std::string g_break_path;
off_t g_truncate_to = 0;
// When set, a stage child's stderr goes to this file (see stage_stderr).
std::string g_child_stderr;
// The -u a stage child passes (-1: none).
int g_sa_target = -1;
// The ids of the System V segments this test's children created, recorded
// by wait_status as each child is reaped (the creator then is that child,
// whose PID nothing else can hold yet): the teardown of a 1 GB case removes
// these ids and nothing found only by key or creator PID.
std::vector<int> g_created_ids;

void stage_hook(const void *, size_t) {
    switch (g_mode) {
    case HOOK_PAUSE: {
        char c = 'r';
        if (write(g_ready_fd, &c, 1) != 1) _exit(90);
        if (read(g_go_fd, &c, 1) < 0) _exit(91);   // EOF releases it
        break;
    }
    case HOOK_SIGKILL: kill(getpid(), SIGKILL); break;
    // What a 1 GB page refused at its first write in the pack delivers.
    case HOOK_SIGBUS: raise(SIGBUS); break;
    case HOOK_FIFO_INPUT:
        // A FIFO in place of the FM-index file: the pack opens it (this child
        // holds it open for writing, so the open does not block) and its
        // fseek fails with ESPIPE, the pack's returning error path.
        if (unlink(g_break_path.c_str()) != 0 || mkfifo(g_break_path.c_str(), 0600) != 0
            || open(g_break_path.c_str(), O_RDWR) < 0) _exit(92);
        break;
    case HOOK_FATAL_INPUT:
        // A missing .pac: the pack's open of it exits the process midway.
        if (unlink(g_break_path.c_str()) != 0) _exit(92);
        break;
    case HOOK_SHORT_SA:
        // Layout validation has completed; lose the last SA high-part byte
        // before the real packer reads it, without changing the checkpoints.
        if (truncate(g_break_path.c_str(), g_truncate_to) != 0) _exit(92);
        break;
    case HOOK_DESTROY: if (test_private_shm_destroy() != 0) _exit(93); break;
    case HOOK_NONE: break;
    }
}

// Fork a child that stages `prefix` with hook `mode` under alarm(20). Its
// exit status is 0 for a stage returning 0, 1 for -1.
pid_t spawn_stage(const std::string &prefix, HookMode mode, bool huge = false,
                  bool compact = false, bool low_memory = false) {
    fflush(NULL);
    const pid_t pid = fork();
    CHECK(pid >= 0);
    if (pid == 0) {
        for (int fd : g_child_close) close(fd);
        alarm(20);
        const struct rlimit no_core = {0, 0};   // a case may kill it with SIGBUS
        setrlimit(RLIMIT_CORE, &no_core);
        if (!g_child_stderr.empty() && freopen(g_child_stderr.c_str(), "w", stderr) == NULL)
            _exit(94);
        g_mode = mode;
        bwa_shm_stage_map_hook = stage_hook;
        const int rc = test_private_shm_stage(prefix.c_str(), false, g_sa_target, 1, huge,
                                              compact, low_memory);
        fflush(NULL);
        _exit(rc == 0 ? 0 : 1);
    }
    return pid;
}

// Record in g_created_ids the segment on the current token's key, if child
// `pid` (just exited, not yet reaped) created it.
void record_created_segment(pid_t pid) {
    if (g_token == 0) return;
    const int id = shmget(huge_key(g_token), 0, 0);
    struct shmid_ds ds;
    if (id >= 0 && shmctl(id, IPC_STAT, &ds) == 0 && ds.shm_cpid == pid &&
        std::find(g_created_ids.begin(), g_created_ids.end(), id) == g_created_ids.end())
        g_created_ids.push_back(id);
}

int wait_status(pid_t pid) {
    // Wait for the exit without reaping, so the PID cannot be reused while the
    // segment its process made is recorded.
    siginfo_t info;
    int w;
    do { w = waitid(P_PID, (id_t)pid, &info, WEXITED | WNOWAIT); } while (w < 0 && errno == EINTR);
    CHECK(w == 0);
    record_created_segment(pid);
    int status = 0;
    pid_t r;
    do { r = waitpid(pid, &status, 0); } while (r < 0 && errno == EINTR);
    CHECK(r == pid);
    return status;
}

bool exited(int status, int code) { return WIFEXITED(status) && WEXITSTATUS(status) == code; }

// The host is Linux, where kernel.shm_rmid_forced exists to be read.
bool is_linux() {
#ifdef __linux__
    return true;
#else
    return false;
#endif
}

// The kernel removes every System V segment when its stager exits, or may
// (the setting cannot be read on Linux): stages that must outlive their
// stager cannot run. Returns why, or NULL when they can.
const char *rmid_forced_skip() {
    const int forced = rmid_forced();
    if (forced > 0) return "=1";
    if (forced < 0 && is_linux()) return "cannot be read";
    return NULL;
}

// Seconds on the monotonic clock.
double mono_now() {
    struct timespec ts;
    CHECK(clock_gettime(CLOCK_MONOTONIC, &ts) == 0);
    return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
}

// A child paused inside its stage's map hook. Destruction releases and reaps
// it, so a failed CHECK cannot leave it blocked.
struct PausedStager {
    pid_t pid = -1;
    int ready[2] = {-1, -1}, go[2] = {-1, -1};
    explicit PausedStager(const std::string &prefix, bool huge = false) {
        CHECK(pipe(ready) == 0 && pipe(go) == 0);
        g_ready_fd = ready[1];
        g_go_fd = go[0];
        g_child_close.push_back(ready[0]);
        g_child_close.push_back(go[1]);
        pid = spawn_stage(prefix, HOOK_PAUSE, huge);
        close(ready[1]); ready[1] = -1;
        close(go[0]); go[0] = -1;
        char c = 0;
        CHECK(read(ready[0], &c, 1) == 1 && c == 'r');   // child is mid-stage
    }
    void forget(int &fd) {
        g_child_close.erase(std::remove(g_child_close.begin(), g_child_close.end(), fd),
                            g_child_close.end());
        close(fd);
        fd = -1;
    }
    int finish() {
        forget(go[1]);   // EOF releases the hook
        const int status = wait_status(pid);
        pid = -1;
        return status;
    }
    ~PausedStager() {
        if (go[1] >= 0) forget(go[1]);
        if (ready[0] >= 0) forget(ready[0]);
        if (pid > 0) {   // not wait_status: a destructor must not throw
            kill(pid, SIGKILL);
            siginfo_t info;
            if (waitid(P_PID, (id_t)pid, &info, WEXITED | WNOWAIT) == 0)
                record_created_segment(pid);
            waitpid(pid, NULL, 0);
        }
    }
};

// The child `pid` has not exited yet.
bool running(pid_t pid) { return waitpid(pid, NULL, WNOHANG) == 0; }

// 1. The lock is free while the pack runs; a second stage of the same index
//    waits for it (holding no lock) and then succeeds.
void check_lock_not_held_during_pack() {
    Names n({"live"});
    const std::string prefix = n.prefix("live");
    PausedStager a(prefix);
    CHECK(lock_free());
    CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
    const std::string listed = list_output();
    CHECK(listed.rfind("live\t", 0) == 0 && listed.find("\tincomplete\n") != std::string::npos);
    const pid_t b = spawn_stage(prefix, HOOK_NONE);
    usleep(1500000);                 // B is in its wait loop by now
    CHECK(running(b));
    CHECK(lock_free());              // and holds no lock while waiting
    CHECK(exited(a.finish(), 0));
    CHECK(exited(wait_status(b), 0));
    CHECK(list_output().find("incomplete") == std::string::npos);
    check_attach_matches(prefix);
    CHECK(entries() == std::vector<std::string>{"live"});
    std::printf("ok 1 lock not held during pack; a concurrent stage waits, then succeeds\n");
}

// 1b. B waits behind A; A is killed; B reclaims and stages.
void check_wait_then_reclaim() {
    Names n({"waitkill"});
    const std::string prefix = n.prefix("waitkill");
    PausedStager a(prefix);
    const pid_t b = spawn_stage(prefix, HOOK_NONE);
    usleep(1500000);
    CHECK(running(b));
    CHECK(kill(a.pid, SIGKILL) == 0);
    const int a_status = wait_status(a.pid);
    a.pid = -1;
    CHECK(WIFSIGNALED(a_status) && WTERMSIG(a_status) == SIGKILL);
    CHECK(exited(wait_status(b), 0));
    check_attach_matches(prefix);
    CHECK(entries() == std::vector<std::string>{"waitkill"});
    std::printf("ok 1b a waiting stage reclaims after the stager is killed\n");
}

// 2. A stager killed mid-pack leaves an incomplete segment the next stage reclaims.
void check_interrupted_stage() {
    Names n({"killed"});
    const std::string prefix = n.prefix("killed");
    const int status = wait_status(spawn_stage(prefix, HOOK_SIGKILL));
    CHECK(WIFSIGNALED(status) && WTERMSIG(status) == SIGKILL);
    CHECK(lock_free());
    CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
    CHECK(list_output().find("killed\t") != std::string::npos);
    CHECK(list_output().find("\tincomplete\n") != std::string::npos);
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));   // reclaimed
    check_attach_matches(prefix);
    CHECK(entries() == std::vector<std::string>{"killed"});
    std::printf("ok 2 interrupted stage reclaimed\n");
}

// 3. A pack that returns failure removes the entry and the segment. A pack that
//    exits the process instead (err_fatal on a missing file) cannot clean up,
//    so it leaves an incomplete segment that the next stage reclaims.
void check_pack_failure() {
    {
        Names n({"fifo"});
        const std::string prefix = n.prefix("fifo", /*copy=*/true);
        g_break_path = prefix + ".bwt.2bit.64";
        CHECK(exited(wait_status(spawn_stage(prefix, HOOK_FIFO_INPUT)), 1));
        CHECK(entries().empty());
        CHECK(!segment_exists(n.segment));
        CHECK(lock_free());
    }
    {
        Names n({"fatal"});
        const std::string prefix = n.prefix("fatal", /*copy=*/true);
        g_break_path = prefix + ".pac";
        CHECK(exited(wait_status(spawn_stage(prefix, HOOK_FATAL_INPUT)), 1));
        CHECK(lock_free());
        CHECK(entries() == std::vector<std::string>{"fatal"});
        CHECK(list_output().find("\tincomplete\n") != std::string::npos);
        CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
        CHECK(symlink((std::string(g_source) + ".pac").c_str(), g_break_path.c_str()) == 0);
        CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));   // reclaimed
        check_attach_matches(prefix);
        CHECK(entries() == std::vector<std::string>{"fatal"});
    }
    std::printf("ok 3 pack failure cleans up (returned) or is reclaimable (fatal exit)\n");
}

// 4. `shm -d` during a stage: the stage fails and leaves no segment or entry.
void check_destroy_during_stage() {
    Names n({"dropped"});
    const std::string prefix = n.prefix("dropped");
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_DESTROY)), 1));
    CHECK(!segment_exists(n.segment));
    CHECK(entries().empty());
    // Step 4 reopens without O_CREAT, so the removed registry and lock stay gone.
    CHECK(shm_open(private_control, O_RDONLY, 0) < 0 && errno == ENOENT);
    CHECK(sem_open(private_lock, 0) == SEM_FAILED && errno == ENOENT);
    std::printf("ok 4 destroy during stage\n");
}

// 5. Restaging a complete index is a no-op.
void check_restage_noop() {
    Names n({"again"});
    const std::string prefix = n.prefix("again");
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
    CHECK(entries() == std::vector<std::string>{"again"});
    check_attach_matches(prefix);
    std::printf("ok 5 restage of a complete index is a no-op\n");
}

// 6. A live stager that never finishes: the waiting stage gives up at the
//    deadline (2 s here) and leaves the segment alone.
void check_wait_deadline() {
    Names n({"stuck"});
    const std::string prefix = n.prefix("stuck");
    make_segment(n.segment, sizeof(bwa_shm_header_t), 0, (uint64_t)getpid(), 7);
    register_entry("stuck", 64);
    const double t0 = mono_now();
    g_wait_s = 2;
    const int status = wait_status(spawn_stage(prefix, HOOK_NONE));
    g_wait_s = 30;
    const double elapsed = mono_now() - t0;
    CHECK(exited(status, 1));
    // The deadline is whole seconds of CLOCK_MONOTONIC from the stage's start,
    // so a 2 s wait lasts more than 1 s; an immediate failure would not.
    CHECK(elapsed > 1.0);
    CHECK(elapsed <= 4.0);
    const bwa_shm_header_t h = read_header(n.segment);
    CHECK(h.magic == 0 && h.reserved[0] == (uint64_t)getpid() && h.reserved[1] == 7);
    CHECK(entries() == std::vector<std::string>{"stuck"});
    std::printf("ok 6 waiting stage gives up at the deadline\n");
}

// 7. The name was taken over mid-stage (another stager reclaimed it): the
//    stage fails and leaves the replacement and its entry alone.
void check_not_ours() {
    Names n({"taken"});
    const std::string prefix = n.prefix("taken");
    PausedStager a(prefix);
    CHECK(shm_unlink(n.segment.c_str()) == 0);
    make_segment(n.segment, sizeof(bwa_shm_header_t), 0, (uint64_t)getpid(), 2);
    CHECK(exited(a.finish(), 1));
    const bwa_shm_header_t h = read_header(n.segment);
    CHECK(h.magic == 0 && h.reserved[1] == 2);
    CHECK(entries() == std::vector<std::string>{"taken"});
    std::printf("ok 7 a taken-over name is left to its new owner\n");
}

// 8. A segment with a foreign magic, or a complete header declaring more bytes
//    than the segment holds, is listed `unusable`, refused and untouched; a
//    registered 0-byte segment (never written) is reclaimed.
void check_bad_and_undersized() {
    Names n({"foreign", "empty", "short"});
    make_segment(n.segments[0], sizeof(bwa_shm_header_t), 0x1234, 0, 0);
    CHECK(exited(wait_status(spawn_stage(n.prefix("foreign"), HOOK_NONE)), 1));
    CHECK(read_header(n.segments[0]).magic == 0x1234);
    const uint64_t declared = 1u << 20;
    make_segment(n.segments[2], sizeof(bwa_shm_header_t), BWA_SHM_MAGIC, 0, 0, declared);
    register_entry("short", (int64_t)declared);
    CHECK(list_output().find("short\t1048576\tunusable\n") != std::string::npos);
    CHECK(bwa_shm_attach(n.prefix("short").c_str(), NULL) == NULL);
    {
        // A truncated segment of this release's version is not "staged by a
        // different release".
        bwa_tests::StderrCapture cap;
        CHECK(exited(wait_status(spawn_stage(n.dir.file("short"), HOOK_NONE)), 1));
        const std::string text = cap.text();
        CHECK(text.find("shorter than its header declares") != std::string::npos);
        CHECK(text.find("different bwa-mem3 release") == std::string::npos);
    }
    CHECK(read_header(n.segments[2]).total_size == declared);
    CHECK(entries() == std::vector<std::string>{"short"});
    make_segment(n.segments[1], 0, 0, 0, 0);
    register_entry("empty", 64);
    const std::string prefix = n.prefix("empty");
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
    check_attach_matches(prefix);
    CHECK(entries() == (std::vector<std::string>{"short", "empty"}));
    std::printf("ok 8 foreign and truncated segments refused; undersized segment reclaimed\n");
}

// 8b. A registered segment of another segment version, as an older release
//     staged it (version 3, before the header recorded the checkpoint layout)
//     or a newer one might, or of this version with a checkpoint layout this
//     release does not know: attach and section lookup refuse it, a stage will
//     not replace it, and both tell the user to run `bwa-mem3 shm -d` first.
//     That removes it, and the stage then succeeds.
void check_other_version() {
    const struct { uint32_t version; uint16_t cp_layout; } cases[] = {
        {BWA_SHM_VERSION - 1, 0}, {BWA_SHM_VERSION + 1, 0}, {BWA_SHM_VERSION, BWA_SHM_CP_LAYOUT_LOWMEM + 1} };
    for (const auto &k : cases) {
        const uint32_t version = k.version;
        Names n({"old"});
        const std::string prefix = n.prefix("old");
        make_segment(n.segment, 4096, BWA_SHM_MAGIC, 0, 0);
        {
            const int fd = shm_open(n.segment.c_str(), O_RDWR, 0);
            CHECK(fd >= 0);
            void *m = mmap(NULL, 4096, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
            close(fd);
            CHECK(m != MAP_FAILED);
            // One section, found while the header is one this release reads,
            // and not once the header is another version's or layout's.
            bwa_shm_header_t *h = static_cast<bwa_shm_header_t *>(m);
            bwa_shm_section_t sec;
            memset(&sec, 0, sizeof sec);
            sec.kind = BWA_SHM_SEC_FMI_SCALARS;
            sec.offset = 128;
            sec.size = 64;
            memcpy((uint8_t *)m + sizeof(bwa_shm_header_t), &sec, sizeof sec);
            h->n_sections = 1;
            CHECK(bwa_shm_section_find((const uint8_t *)m, BWA_SHM_SEC_FMI_SCALARS, NULL, NULL) == 0);
            h->version = version;
            h->cp_layout = k.cp_layout;
            CHECK(bwa_shm_section_find((const uint8_t *)m, BWA_SHM_SEC_FMI_SCALARS, NULL, NULL) != 0);
            munmap(m, 4096);
        }
        register_entry("old", 4096);
        {
            bwa_tests::StderrCapture cap;
            CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
            const std::string text = cap.text();
            CHECK(text.find("unsupported segment version " + std::to_string(version) + " (checkpoint layout "
                            + std::to_string(k.cp_layout) + ")") != std::string::npos);
            CHECK(text.find("run bwa-mem3 shm -d") != std::string::npos);
        }
        {
            // The forked stager writes to the same capture file.
            bwa_tests::StderrCapture cap;
            CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 1));
            const std::string text = cap.text();
            CHECK(text.find("as segment version " + std::to_string(version) + " (checkpoint layout "
                            + std::to_string(k.cp_layout) + ")") != std::string::npos);
            CHECK(text.find("run bwa-mem3 shm -d first") != std::string::npos);
        }
        const bwa_shm_header_t after = read_header(n.segment);
        CHECK(after.version == version);
        CHECK(after.cp_layout == k.cp_layout);   // refusal leaves both fields alone
        CHECK(test_private_shm_destroy() == 0);
        CHECK(!segment_exists(n.segment));
        CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
        check_attach_matches(prefix);
    }
    std::printf("ok 8b a segment of another version is refused with `shm -d` advice, and -d clears it\n");
}

// A direct API request cannot combine compact checkpoints with any target SA
// rate, even when the requested compact index is already staged.
void check_compact_target_rejected() {
    Names n({"compact"});
    const std::string prefix = n.prefix("compact");
    for (const bool staged : {false, true}) {
        if (staged)
            CHECK(test_private_shm_stage(prefix.c_str(), false, -1, 1, false, true) == 0);
        const auto before = entries();
        const bwa_shm_header_t header = staged ? read_header(n.segment) : bwa_shm_header_t{};
        for (const int target : {0, 3, 6, 7}) {
            bwa_tests::StderrCapture cap;
            CHECK(test_private_shm_stage(prefix.c_str(), false, target, 1, false, true) == -1);
            CHECK(cap.text().find("cannot be combined") != std::string::npos);
            CHECK(entries() == before);
            CHECK(segment_exists(n.segment) == staged);
            if (staged) {
                const bwa_shm_header_t after = read_header(n.segment);
                CHECK(std::memcmp(&header, &after, sizeof header) == 0);
            }
        }
        if (staged)
            CHECK(test_private_shm_stage(prefix.c_str(), false, -1, 1, false, true) == 0);
    }
    CHECK(test_private_shm_destroy() == 0);
    std::printf("ok compact plus target SA rate refused before and after staging\n");
}

// A huge-page stub of another version, or of this version declaring a
// checkpoint layout this release does not know, is refused without touching it
// or the registry, with recovery instructions that make the all-indices effect
// of shm -d explicit.
void check_old_stub_recovery() {
    struct variant { uint32_t version; uint16_t cp_layout; };
    for (const variant v : {variant{BWA_SHM_VERSION - 1, BWA_SHM_CP_LAYOUT_DEFAULT},
                            variant{BWA_SHM_VERSION + 1, BWA_SHM_CP_LAYOUT_DEFAULT},
                            variant{BWA_SHM_VERSION, BWA_SHM_CP_LAYOUT_LOWMEM + 1}}) {
        Names n({"oldstub"});
        const std::string prefix = n.prefix("oldstub");
        make_segment(n.segment, sizeof(bwa_shm_header_t), BWA_SHM_HUGE_MAGIC, 0, 1);
        const int fd = shm_open(n.segment.c_str(), O_RDWR, 0);
        CHECK(fd >= 0);
        void *m = mmap(NULL, sizeof(bwa_shm_header_t), PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        close(fd);
        CHECK(m != MAP_FAILED);
        auto *h = static_cast<bwa_shm_header_t *>(m);
        h->version = v.version;
        h->cp_layout = v.cp_layout;
        h->reserved[2] = 65536;   // a stub, but no System V allocation is needed
        const bwa_shm_header_t before = *h;
        munmap(m, sizeof(bwa_shm_header_t));
        register_entry("oldstub", sizeof(bwa_shm_header_t));
        const auto registered = entries();
        bwa_tests::StderrCapture cap;
        CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
        const std::string text = cap.text();
        CHECK(text.find("unsupported 1 GB stub version " + std::to_string(before.version) +
                        " (checkpoint layout " + std::to_string(before.cp_layout) + ")") !=
              std::string::npos);
        CHECK(text.find("bwa-mem3 shm -d") != std::string::npos);
        CHECK(text.find("all staged indices") != std::string::npos);
        CHECK(text.find("stage it again") != std::string::npos);
        const bwa_shm_header_t after = read_header(n.segment);
        CHECK(std::memcmp(&before, &after, sizeof before) == 0);
        CHECK(entries() == registered);
        // The stager refuses it too, naming the version and layout, and keeps it.
        bwa_tests::StderrCapture stage_cap;
        CHECK(test_private_shm_stage(prefix.c_str(), false, -1, 1, false, false) == -1);
        CHECK(stage_cap.text().find("has a 1 GB stub") != std::string::npos);
        CHECK(stage_cap.text().find("checkpoint layout " + std::to_string(before.cp_layout)) !=
              std::string::npos);
        const bwa_shm_header_t kept = read_header(n.segment);
        CHECK(std::memcmp(&before, &kept, sizeof before) == 0);
        CHECK(entries() == registered);
    }
    std::printf("ok 1 GB stub of another version or an unknown layout refused with recovery advice and preserved\n");
}

// 9. Reclaiming one of two entries leaves the other intact; removing the first
//    of three entries keeps the rest in order with the right write cursor.
void check_two_entries() {
    {
        Names n({"keep", "redo"});
        const std::string keep = n.prefix("keep"), redo = n.prefix("redo");
        CHECK(exited(wait_status(spawn_stage(keep, HOOK_NONE)), 0));
        const int status = wait_status(spawn_stage(redo, HOOK_SIGKILL));
        CHECK(WIFSIGNALED(status));
        CHECK(exited(wait_status(spawn_stage(redo, HOOK_NONE)), 0));
        CHECK(entries() == (std::vector<std::string>{"keep", "redo"}));
        check_attach_matches(keep);
        check_attach_matches(redo);
    }
    {
        Names m({"x"});   // a fresh registry for the removal check
        register_entry("aa", 1);
        register_entry("bbb", 2);
        register_entry("c", 3);
        int fd = -1;
        void *map = ctl_open_rw(&fd);
        CHECK(map != NULL);
        ctl_remove(map, "aa");
        const ctl_header h = ctl_header_load(map);
        ctl_close(map, fd);
        CHECK(h.n_entries == 2);
        CHECK(h.next_write == BWA_SHM_CTL_HEADER_BYTES + 2 * sizeof(int64_t) + 4 + 2);
        CHECK(entries() == (std::vector<std::string>{"bbb", "c"}));
    }
    std::printf("ok 9 multi-entry registry survives reclaim and removal\n");
}

// Compute the full stage size and an independent depth-zero size, including
// its smaller directory. A refusal needs less free space than index_only.
void check_staged_seed_table(const std::string &prefix, bool expected);

void stage_sizes(const std::string &prefix, uint64_t *need, uint64_t *index_only) {
    uint8_t *disk = NULL;
    CHECK(bwa_shm_pack_from_disk(prefix.c_str(), &disk, need) == 0);
    free(disk);
    bwa_shm_layout_t l;
    CHECK(bwa_shm_compute(prefix.c_str(), &l) == 0);
    CHECK(l.total_size == *need);
    bwa_shm_layout_free(&l);
    {
        const bwa_tests::ScopedEnv depth_zero("BWA3_BWTSEED_JUMP", "0");
        CHECK(bwa_shm_compute(prefix.c_str(), &l) == 0);
    }
    CHECK(l.seed_jump_sec < 0);
    *index_only = l.total_size;
    bwa_shm_layout_free(&l);
}

// The size of POSIX segment `name` (0 if it cannot be read).
uint64_t segment_bytes(const std::string &name) {
    const int fd = shm_open(name.c_str(), O_RDONLY, 0);
    struct stat st;
    const bool ok = fd >= 0 && fstat(fd, &st) == 0;
    if (fd >= 0) close(fd);
    return ok ? (uint64_t)st.st_size : 0;
}

// 10. Free-space preflight counts other in-progress stages as used.
void check_capacity() {
    Names n({"cap", "other"});
    const std::string prefix = n.prefix("cap");
    uint64_t need = 0, index_only = 0;
    stage_sizes(prefix, &need, &index_only);
    // Another live stager has declared `need` bytes and written only its
    // header. The preflight reserves the part it has not allocated yet (all of
    // it where st_blocks is not reported, as on macOS; see 10b), and what is
    // left is one byte short of even the index without its seed jump table.
    make_segment(n.segments[1], sizeof(bwa_shm_header_t), 0, (uint64_t)getpid(), 9);
    register_entry("other", (int64_t)need);
    uint64_t other_allocated = 0;
    {
        const int fd = shm_open(n.segments[1].c_str(), O_RDONLY, 0);
        CHECK(fd >= 0);
        struct stat st;
        CHECK(fstat(fd, &st) == 0);
        close(fd);
        if (st.st_blocks > 0) other_allocated = (uint64_t)st.st_blocks * 512u;
    }
    const long long reserved = other_allocated < need ? (long long)(need - other_allocated) : 0;
    g_fake_free_bytes = reserved + (long long)index_only - 1;
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 1));
    CHECK(!segment_exists(n.segments[0]));
    g_fake_free_bytes = 2 * (long long)need;   // room for both: staged with its table
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
    CHECK(segment_bytes(n.segments[0]) >= need);
    check_staged_seed_table(prefix, true);
    g_fake_free_bytes = -1;
    std::printf("ok 10 preflight subtracts in-progress stages\n");
}

// 10b. Pages an in-progress stage has already written are in use, so the
//      preflight reserves only its unwritten remainder. Where st_blocks is not
//      reported (macOS) the whole stage stays reserved.
void check_capacity_allocated() {
    Names n({"cap2", "full"});
    const std::string prefix = n.prefix("cap2");
    uint64_t need = 0, index_only = 0;
    stage_sizes(prefix, &need, &index_only);
    make_segment(n.segments[1], (size_t)need, 0, (uint64_t)getpid(), 9, 0, /*fill=*/true);
    register_entry("full", (int64_t)need);
    const int fd = shm_open(n.segments[1].c_str(), O_RDONLY, 0);
    CHECK(fd >= 0);
    struct stat st;
    CHECK(fstat(fd, &st) == 0);
    close(fd);
    const bool reported = st.st_blocks > 0;
    if (reported) CHECK((uint64_t)st.st_blocks * 512u >= need);
    const long long reserved = reported ? 0 : (long long)need;
    // one byte short of even the index without its seed jump table
    g_fake_free_bytes = (long long)index_only + reserved - 1;
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 1));
    CHECK(!segment_exists(n.segments[0]));
    g_fake_free_bytes = (long long)need + reserved;   // exactly the stage with its table
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
    CHECK(segment_bytes(n.segments[0]) >= need);
    check_staged_seed_table(prefix, true);
    g_fake_free_bytes = -1;
    std::printf("ok 10b preflight reserves only the unwritten part of a stage%s\n",
                reported ? "" : " (st_blocks not reported: whole stage reserved)");
}

// A published index header with a sparse, still-unfilled optional table. Only
// the header, section directory and tag are touched, leaving a real reservation
// on hosts that report allocated blocks as well as those that do not.
struct PendingTable {
    static constexpr uint64_t bytes = 64ULL << 20;
    void *map = MAP_FAILED;
    size_t len = 0;
    bwa_shm_seed_jump_meta_t *meta = NULL;
    uint64_t remaining = 0;
    explicit PendingTable(const std::string &segment) {
        make_segment(segment, bytes, BWA_SHM_MAGIC, (uint64_t)getpid(), 9);
        const int fd = shm_open(segment.c_str(), O_RDWR, 0);
        CHECK(fd >= 0);
        const size_t page = (size_t)sysconf(_SC_PAGESIZE);
        len = 2 * page;
        map = mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        if (map == MAP_FAILED) close(fd);
        CHECK(map != MAP_FAILED);
        auto *hdr = (bwa_shm_header_t *)map;
        hdr->n_sections = 1;
        auto *section = (bwa_shm_section_t *)((uint8_t *)map + sizeof *hdr);
        section->kind = BWA_SHM_SEC_SEED_JUMP;
        section->offset = page;
        section->size = sizeof(bwa_shm_seed_jump_meta_t);
        meta = (bwa_shm_seed_jump_meta_t *)((uint8_t *)map + page);
        std::memset(meta, 0, sizeof *meta);
        struct stat st;
        const bool sized = fstat(fd, &st) == 0;
        close(fd);
        try {
            CHECK(sized);
            const uint64_t allocated = st.st_blocks > 0 ? (uint64_t)st.st_blocks * 512u : 0;
            CHECK(allocated < bytes);
            remaining = bytes - allocated;
            register_entry("other", bytes);
        } catch (...) {
            munmap(map, len);
            map = MAP_FAILED;
            throw;
        }
    }
    ~PendingTable() {
        g_probe_fail_part = 0;
        g_header_fail_sample = -1;
        g_credit_after_header_fail = false;
        g_finish_tag = NULL;
        g_fake_free_bytes = -1;
        g_retry_free_bytes = -1;
        g_statvfs_fail_call = 0;
        if (map != MAP_FAILED) munmap(map, len);
    }
};

// A failed directory or tag-page probe must not release a live table fill's
// reservation. Otherwise another stage can consume its unwritten capacity.
void check_capacity_unreadable_table() {
    for (int part : {1, 2}) {
        Names n({"probe", "other"});
        const std::string prefix = n.prefix("probe");
        uint64_t need = 0, index_only = 0;
        stage_sizes(prefix, &need, &index_only);
        PendingTable other(n.segments[1]);
        g_probe_fail_part = part;
        bwa_shm_header_t hdr;
        CHECK(name_state("other", &hdr) == SEG_BAD);
        std::vector<staging_need> needs;
        CHECK(ctl_walk(staging_bytes_cb, &needs) == 0);
        CHECK(needs.size() == 1 && needs[0].l_mem == PendingTable::bytes &&
              needs[0].l_mem - needs[0].allocated == other.remaining);
        g_fake_free_bytes = (long long)(other.remaining + index_only - 1);
        CHECK(test_private_shm_stage(prefix.c_str(), false, -1, 1) == -1);
        CHECK(!segment_exists(n.segments[0]));
        CHECK(entries() == std::vector<std::string>{"other"});
    }
    std::printf("ok unreadable directory and tag probes retain live table reservations\n");
}

// Inspect the section an attached reader would reuse; size and complete index
// status alone do not establish that a filled seed table is present. Each
// check is its own CHECK, so check_seed_table_view_guards can tell which fired.
void check_seed_table_view(const uint8_t *base, size_t len, bool expected) {
    CHECK(base != NULL);
    CHECK(len >= sizeof(bwa_shm_header_t));
    const auto *hdr = (const bwa_shm_header_t *)base;
    CHECK(hdr->total_size >= sizeof *hdr);
    CHECK(hdr->total_size <= len);
    CHECK(hdr->n_sections <= (hdr->total_size - sizeof *hdr) / sizeof(bwa_shm_section_t));
    const auto *directory = (const bwa_shm_section_t *)(base + sizeof *hdr);
    const bwa_shm_section_t *seed = NULL;
    unsigned count = 0;
    for (unsigned i = 0; i < hdr->n_sections; ++i) {
        if (directory[i].kind == BWA_SHM_SEC_SEED_JUMP) {
            seed = &directory[i];
            ++count;
        }
    }
    CHECK(count == (expected ? 1u : 0u));
    if (seed != NULL) {
        CHECK(seed->size <= hdr->total_size);
        CHECK(seed->offset <= hdr->total_size - seed->size);
        CHECK(seed->size >= sizeof(bwa_shm_seed_jump_meta_t));
        CHECK(seed->offset % BWA_SHM_SEED_JUMP_ALIGN == 0);
        const auto *meta = (const bwa_shm_seed_jump_meta_t *)(base + seed->offset);
        CHECK(__atomic_load_n(&meta->tag, __ATOMIC_ACQUIRE) == BWA_SHM_SEED_JUMP_TAG);
    }
}

void check_staged_seed_table(const std::string &prefix, bool expected) {
    struct View {
        uint8_t *base;
        size_t map_len;
        ~View() { if (base != NULL) bwa_shm_detach(base, map_len); }
    } view{NULL, 0};
    size_t len = 0;
    view.base = bwa_shm_attach(prefix.c_str(), &len, &view.map_len);
    CHECK(view.base != NULL);
    check_seed_table_view(view.base, len, expected);
}

// A lookup failure is not proof that the directory omits an optional entry,
// and each check on a present entry rejects on its own. Each header and
// presence case breaks one check, keeps the others valid, and must be rejected
// by that check (its CHECK text); the short-mapping and NULL cases also break
// later checks and are rejected first by check order. The absence cases show that a SEED_JUMP
// entry, complete or malformed, is counted as present rather than skipped. The
// segment declares kTotal bytes inside a buffer twice that size, so a view that
// skipped the broken check would still read only inside the buffer.
void check_seed_table_view_guards() {
    constexpr uint64_t kTotal = 512, kOff = 256;
    constexpr uint64_t kMeta = sizeof(bwa_shm_seed_jump_meta_t);
    alignas(64) uint8_t data[2 * kTotal];
    auto *hdr = (bwa_shm_header_t *)data;
    auto *dir = (bwa_shm_section_t *)(data + sizeof *hdr);
    auto tag_at = [&](uint64_t off, uint64_t tag) { std::memcpy(data + off, &tag, sizeof tag); };
    // One complete SEED_JUMP entry at kOff (or, `present` false, no entry).
    auto reset = [&](bool present) {
        std::memset(data, 0, sizeof data);
        hdr->magic = BWA_SHM_MAGIC;
        hdr->version = BWA_SHM_VERSION;
        hdr->total_size = kTotal;
        hdr->n_sections = 1;
        dir[0].kind = present ? BWA_SHM_SEC_SEED_JUMP : BWA_SHM_SEC_FMI_SCALARS;
        dir[0].offset = kOff;
        dir[0].size = kMeta;
        tag_at(kOff, BWA_SHM_SEED_JUMP_TAG);
    };
    // Rejected, and by the CHECK whose text contains `by`.
    auto rejected = [&](bool expected, const char *by, size_t len = sizeof data) {
        try {
            check_seed_table_view(data, len, expected);
        } catch (const std::runtime_error &e) {
            const std::string want = std::string("CHECK failed: ") + by + " (line ";
            if (std::string(e.what()).find(want) != std::string::npos) return true;
            std::fprintf(stderr, "rejected by another check: %s\n", e.what());
        }
        return false;
    };
    const char *const kCount = "count == (expected ? 1u : 0u)";
    // Controls: a complete entry is present; no entry kind is absence.
    reset(true);
    check_seed_table_view(data, sizeof data, true);
    reset(false);
    check_seed_table_view(data, sizeof data, false);
    hdr->n_sections = 0;
    check_seed_table_view(data, sizeof data, false);

    // Absence: any SEED_JUMP entry, complete or malformed, is not absence.
    for (int mode = 0; mode < 3; ++mode) {
        reset(true);
        if (mode == 1) dir[0].offset = kTotal + 1;
        if (mode == 2) dir[0].size = kTotal;
        CHECK(rejected(false, kCount));
    }

    // Header checks, with the entry matching `expected` so only the header is
    // malformed. A total_size below the header is tested as absence only: as
    // presence, the entry's extent check would also reject it.
    for (bool expected : {false, true}) {
        reset(expected);
        hdr->total_size = sizeof data + 1;     // past the mapping
        CHECK(rejected(expected, "hdr->total_size <= len"));
        reset(expected);
        hdr->n_sections = (kTotal - sizeof *hdr) / sizeof *dir + 1;  // directory past total_size
        CHECK(rejected(expected, "hdr->n_sections <= (hdr->total_size - sizeof *hdr) / sizeof(bwa_shm_section_t)"));
    }
    reset(false);
    hdr->total_size = sizeof *hdr - 8;         // shorter than its own header
    CHECK(rejected(false, "hdr->total_size >= sizeof *hdr"));
    // A mapping shorter than a header, and none at all: rejected first by check order.
    reset(true);
    CHECK(rejected(true, "len >= sizeof(bwa_shm_header_t)", sizeof *hdr - 1));
    bool null_rejected = false;                // no mapping at all
    try {
        check_seed_table_view(NULL, sizeof data, true);
    } catch (const std::runtime_error &e) {
        null_rejected = std::string(e.what()).find("CHECK failed: base != NULL (line ") != std::string::npos;
    }
    CHECK(null_rejected);

    // Presence: each check on the entry rejects on its own.
    reset(true);                               // no SEED_JUMP entry
    dir[0].kind = BWA_SHM_SEC_FMI_SCALARS;
    CHECK(rejected(true, kCount));
    reset(true);                               // two SEED_JUMP entries, both complete
    hdr->n_sections = 2;
    dir[1] = dir[0];
    CHECK(rejected(true, kCount));
    reset(true);                               // size past the segment
    dir[0].size = kTotal + kMeta;
    CHECK(rejected(true, "seed->size <= hdr->total_size"));
    reset(true);                               // extent ends past the segment
    dir[0].offset = kTotal;
    tag_at(kTotal, BWA_SHM_SEED_JUMP_TAG);
    CHECK(rejected(true, "seed->offset <= hdr->total_size - seed->size"));
    reset(true);                               // smaller than its metadata
    dir[0].size = kMeta - 8;
    CHECK(rejected(true, "seed->size >= sizeof(bwa_shm_seed_jump_meta_t)"));
    reset(true);                               // misaligned
    dir[0].offset = kOff + 8;
    tag_at(kOff + 8, BWA_SHM_SEED_JUMP_TAG);
    CHECK(rejected(true, "seed->offset % BWA_SHM_SEED_JUMP_ALIGN == 0"));
    const char *const kTag = "__atomic_load_n(&meta->tag, __ATOMIC_ACQUIRE) == BWA_SHM_SEED_JUMP_TAG";
    reset(true);                               // still being filled (tag 0)
    tag_at(kOff, 0);
    CHECK(rejected(true, kTag));
    reset(true);                               // finished without a table
    tag_at(kOff, BWA_SHM_SEED_JUMP_ABSENT);
    CHECK(rejected(true, kTag));
    std::printf("ok seed-table view rejects each malformed directory or entry on its own\n");
}

// A fill completing after reservation sampling must get one fresh conservative
// sample before a table is omitted or the index is refused; never wait for it.
void check_capacity_resample() {
    for (bool would_reject : {false, true}) {
        Names n({"retry", "other"});
        const std::string prefix = n.prefix("retry");
        uint64_t need = 0, index_only = 0;
        stage_sizes(prefix, &need, &index_only);
        PendingTable other(n.segments[1]);
        g_fake_free_bytes = (long long)(would_reject ? need : other.remaining + index_only);
        g_finish_tag = &other.meta->tag;
        g_statvfs_calls = 0;
        CHECK(test_private_shm_stage(prefix.c_str(), false, -1, 1) == 0);
        CHECK(segment_bytes(n.segments[0]) >= need);
        CHECK(bwa_shm_test_complete(prefix.c_str()) == 1);
        check_staged_seed_table(prefix, true);
        CHECK(g_statvfs_calls == 2 && g_finish_tag == NULL);
    }
    // A fill that remains active still counts on the second sample, and a
    // failed second statvfs must not discard the first valid capacity result.
    for (bool fail_retry : {false, true}) {
        Names n({"short", "other"});
        const std::string prefix = n.prefix("short");
        uint64_t need = 0, index_only = 0;
        stage_sizes(prefix, &need, &index_only);
        PendingTable other(n.segments[1]);
        g_fake_free_bytes = (long long)(other.remaining + index_only - 1);
        g_statvfs_calls = 0;
        g_statvfs_fail_call = fail_retry ? 2 : 0;
        CHECK(test_private_shm_stage(prefix.c_str(), false, -1, 1) == -1);
        CHECK(g_statvfs_calls == 2 && other.meta->tag == 0);
        CHECK(!segment_exists(n.segments[0]));
        CHECK(entries() == std::vector<std::string>{"other"});
    }
    for (bool fail_retry : {false, true}) {
        Names n({"omit", "other"});
        const std::string prefix = n.prefix("omit");
        uint64_t need = 0, index_only = 0;
        stage_sizes(prefix, &need, &index_only);
        PendingTable other(n.segments[1]);
        g_fake_free_bytes = (long long)(other.remaining + index_only);
        g_statvfs_calls = 0;
        g_statvfs_fail_call = fail_retry ? 2 : 0;
        CHECK(test_private_shm_stage(prefix.c_str(), false, -1, 1) == 0);
        CHECK(g_statvfs_calls == 2 && other.meta->tag == 0);
        CHECK(segment_bytes(n.segments[0]) >= index_only && segment_bytes(n.segments[0]) < need);
        CHECK(bwa_shm_test_complete(prefix.c_str()) == 1);
        check_staged_seed_table(prefix, false);
    }
    std::printf("ok capacity resampled once before omission or rejection, active fills still reserved\n");
}

// The other fill consumes its remaining bytes between observations. The second
// reservation is zero, but its newer free-space sample fits only the index.
void check_capacity_resample_consumed() {
    Names n({"used", "other"});
    const std::string prefix = n.prefix("used");
    uint64_t need = 0, index_only = 0;
    stage_sizes(prefix, &need, &index_only);
    PendingTable other(n.segments[1]);
    g_fake_free_bytes = (long long)(other.remaining + index_only);
    g_retry_free_bytes = (long long)index_only;
    g_finish_tag = &other.meta->tag;
    g_statvfs_calls = 0;
    CHECK(test_private_shm_stage(prefix.c_str(), false, -1, 1) == 0);
    CHECK(g_statvfs_calls == 2 && other.meta->tag == BWA_SHM_SEED_JUMP_TAG && g_finish_tag == NULL);
    CHECK(segment_bytes(n.segments[0]) >= index_only && segment_bytes(n.segments[0]) < need);
    CHECK(bwa_shm_test_complete(prefix.c_str()) == 1);
    check_staged_seed_table(prefix, false);
    std::printf("ok resample uses the reduced free space after the other fill completes\n");
}

// If the fill finishes but the second free-space probe fails, the earlier
// conservative pair of observations still applies. Do not mix their ages.
void check_capacity_resample_failed_after_complete() {
    Names n({"failed", "other"});
    const std::string prefix = n.prefix("failed");
    uint64_t need = 0, index_only = 0;
    stage_sizes(prefix, &need, &index_only);
    PendingTable other(n.segments[1]);
    g_fake_free_bytes = (long long)(other.remaining + index_only - 1);
    g_finish_tag = &other.meta->tag;
    g_statvfs_calls = 0;
    g_statvfs_fail_call = 2;
    CHECK(test_private_shm_stage(prefix.c_str(), false, -1, 1) == -1);
    CHECK(g_statvfs_calls == 2 && other.meta->tag == BWA_SHM_SEED_JUMP_TAG && g_finish_tag == NULL);
    CHECK(!segment_exists(n.segments[0]));
    CHECK(entries() == std::vector<std::string>{"other"});
    std::printf("ok failed resample keeps the first result after the other fill completes\n");
}

// An unreadable header on either sample is not evidence that a fill finished:
// both free-space probes succeed, but its reservation must survive.
void check_capacity_unreadable_header() {
    for (int sample : {0, 1}) {
        Names n({"header", "other"});
        const std::string prefix = n.prefix("header");
        uint64_t need = 0, index_only = 0;
        stage_sizes(prefix, &need, &index_only);
        PendingTable other(n.segments[1]);
        g_fake_free_bytes = (long long)(other.remaining + index_only - 1);
        g_statvfs_calls = g_header_failures = 0;
        g_header_fail_sample = sample;
        CHECK(test_private_shm_stage(prefix.c_str(), false, -1, 1) == -1);
        CHECK(g_statvfs_calls == 2 && g_header_failures == 1 && other.meta->tag == 0);
        CHECK(!segment_exists(n.segments[0]));
        CHECK(entries() == std::vector<std::string>{"other"});
        g_statvfs_calls = sample;
        g_header_failures = 0;
        g_credit_after_header_fail = true;
        std::vector<staging_need> needs;
        CHECK(ctl_walk(staging_bytes_cb, &needs) == 0);
        CHECK(g_header_failures == 1 && needs.size() == 1 &&
              needs[0].l_mem == PendingTable::bytes && needs[0].allocated == 0);
    }
    std::printf("ok unreadable headers on either capacity sample keep the registered reservation\n");
}

// 11. Restaging a staged index reads no disk files: with them deleted it still
//     returns 0 (the unlocked early exit).
void check_early_exit() {
    Names n({"gone"});
    const std::string prefix = n.prefix("gone");
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
    for (const char *suffix : {".ann", ".amb", ".pac", ".bwt.2bit.64"})
        CHECK(unlink((prefix + suffix).c_str()) == 0);
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
    std::printf("ok 11 restage of a staged index reads no disk files\n");
}


} // namespace

// ---- 1 GB staging (`shm --huge-pages`): the index in a System V segment ----

// One case's 1 GB stages. Each stage takes its token from fresh(), so its key
// is known in this process: if a CHECK throws, destruction removes what the
// case staged, the System V segments included, and puts the test seams back.
// It removes segments by the ids recorded when a child of this test created
// them (g_created_ids, own_ids), never one found by key: the key alone is no
// evidence, since another program's segment may hold it. Declared after the
// case's Names, so it runs while the registry still exists.
// Stages without the seed jump table (BWA3_BWTSEED_JUMP=0) while in scope:
// the 1 GB cases on System V stand-ins size their pages and hand-made segments
// for the index alone, without the table's section. Children inherit it.
struct NoSeedJump {
    const char *was = getenv("BWA3_BWTSEED_JUMP");
    const std::string old = was != NULL ? was : "";
    const bool had = was != NULL;
    NoSeedJump() { CHECK(setenv("BWA3_BWTSEED_JUMP", "0", 1) == 0); }
    ~NoSeedJump() { if (had) setenv("BWA3_BWTSEED_JUMP", old.c_str(), 1); else unsetenv("BWA3_BWTSEED_JUMP"); }
};

struct HugeCase {
    const uint64_t base = stage_token();
    const size_t first_created = g_created_ids.size();
    std::vector<uint64_t> tokens;
    std::vector<int> own_ids;   // segments a child made that IPC_STAT cannot read
    uint64_t fresh() {
        g_token = base + 2 * (tokens.size() + 1);
        tokens.push_back(g_token);
        return g_token;
    }
    ~HugeCase() {
        g_rmid_fails = g_host_is_amd = g_unlink_fails = false;
        g_rmid_forced = 0;
        g_fake_free_bytes = -1;
        g_fake_frsize = 1;
        g_destroy_wait_ms = 5000;
        g_child_stderr.clear();
        unsetenv("BWAMEM3_SHM_HUGE_PAGES_AMD");
        test_private_shm_destroy();
        for (size_t i = first_created; i < g_created_ids.size(); ++i)
            shmctl(g_created_ids[i], IPC_RMID, NULL);   // gone already: EINVAL, ignored
        g_created_ids.resize(first_created);
        for (const int id : own_ids) shmctl(id, IPC_RMID, NULL);
        g_token = 0;
        g_huge_flags = 0;
        g_huge_page = 65536;
    }
};

// A System V segment made by this test process: "another program's".
struct ForeignSegment {
    key_t key;
    int id;
    ForeignSegment(uint64_t token, size_t bytes) : key(huge_key(token)) {
        id = shmget(key, bytes, IPC_CREAT | IPC_EXCL | 0644);
        CHECK(id >= 0);
    }
    bool exists() const { return shmget(key, 0, 0) == id; }
    ~ForeignSegment() { shmctl(id, IPC_RMID, NULL); }
};

// No System V segment has id `id` any more, attached or not.
bool id_gone(int id) {
    struct shmid_ds ds;
    return shmctl(id, IPC_STAT, &ds) < 0 && (errno == EINVAL || errno == EIDRM);
}

bool key_absent(uint64_t token) {
    return shmget(huge_key(token), 0, 0) < 0 && errno == ENOENT;
}

// The PID of a process that has exited.
uint64_t dead_pid() {
    const pid_t pid = fork();
    CHECK(pid >= 0);
    if (pid == 0) _exit(0);
    wait_status(pid);
    return (uint64_t)pid;
}

// A System V segment of `bytes` bytes with `token`'s key and permissions
// `mode`, made by a child that has exited: what a stager leaves. Returns the
// child's PID.
uint64_t dead_stagers_segment(uint64_t token, size_t bytes, int mode = 0600) {
    fflush(NULL);
    const pid_t stager = fork();
    CHECK(stager >= 0);
    if (stager == 0)
        _exit(shmget(huge_key(token), bytes, IPC_CREAT | IPC_EXCL | mode) >= 0 ? 0 : 1);
    CHECK(exited(wait_status(stager), 0) && !key_absent(token));
    return (uint64_t)stager;
}

// Set reserved[`i`] in the header of POSIX segment `name`.
void set_reserved(const std::string &name, int i, uint64_t value) {
    const int fd = shm_open(name.c_str(), O_RDWR, 0);
    CHECK(fd >= 0);
    void *m = mmap(NULL, sizeof(bwa_shm_header_t), PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    close(fd);
    CHECK(m != MAP_FAILED);
    ((bwa_shm_header_t *)m)->reserved[i] = value;
    munmap(m, sizeof(bwa_shm_header_t));
}

// Set the version in the header of POSIX segment `name`.
void set_version(const std::string &name, uint32_t version) {
    const int fd = shm_open(name.c_str(), O_RDWR, 0);
    CHECK(fd >= 0);
    void *m = mmap(NULL, sizeof(bwa_shm_header_t), PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    close(fd);
    CHECK(m != MAP_FAILED);
    ((bwa_shm_header_t *)m)->version = version;
    munmap(m, sizeof(bwa_shm_header_t));
}

// Set the checkpoint layout in the header of POSIX segment `name`.
void set_cp_layout(const std::string &name, uint16_t cp_layout) {
    const int fd = shm_open(name.c_str(), O_RDWR, 0);
    CHECK(fd >= 0);
    void *m = mmap(NULL, sizeof(bwa_shm_header_t), PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    close(fd);
    CHECK(m != MAP_FAILED);
    ((bwa_shm_header_t *)m)->cp_layout = cp_layout;
    munmap(m, sizeof(bwa_shm_header_t));
}

// Remove registry entry `name` by hand (under the private lock).
void unregister_entry(const char *name) {
    sem_t *lock = ctl_lock_acquire();
    CHECK(lock != NULL);
    int fd = -1;
    void *m = ctl_open_rw(&fd);
    CHECK(m != NULL);
    ctl_remove(m, name);
    ctl_close(m, fd);
    ctl_lock_release(lock);
}

// This process's `kind` ("ipc", "pid") namespace, read independently of the
// implementation: the number in the link text "<kind>:[N]". 0 where there is
// none (not Linux).
uint64_t namespace_from_link(const char *kind) {
    char buf[64];
    const ssize_t n = readlink((std::string("/proc/self/ns/") + kind).c_str(), buf,
                               sizeof buf - 1);
    if (n <= 0) return 0;
    buf[n] = '\0';
    unsigned long long ns = 0;
    CHECK(sscanf(buf, (std::string(kind) + ":[%llu]").c_str(), &ns) == 1 && ns != 0);
    return (uint64_t)ns;
}

// Fill System V segment `id` with `prefix`'s index packed as the stage with
// `token` packs it: a complete header with that token, and every section.
// Returns the index's size.
uint64_t fill_packed_index(int id, const std::string &prefix, uint64_t token) {
    uint8_t *packed = NULL;
    uint64_t len = 0;
    CHECK(bwa_shm_pack_from_disk(prefix.c_str(), &packed, &len) == 0);
    struct shmid_ds ds;
    const bool fits = shmctl(id, IPC_STAT, &ds) == 0 && len <= (uint64_t)ds.shm_segsz;
    uint8_t *m = fits ? (uint8_t *)shmat(id, NULL, 0) : (uint8_t *)-1;
    if (m != (uint8_t *)-1) {
        memcpy(m, packed, len);
        ((bwa_shm_header_t *)m)->reserved[1] = token;
    }
    free(packed);
    CHECK(fits && m != (uint8_t *)-1);
    CHECK(((const bwa_shm_header_t *)m)->magic == BWA_SHM_MAGIC && shmdt(m) == 0);
    return len;
}

// A 1 GB stub made by hand: `magic`, stager `pid`, `token`, and a System V
// segment of `bytes` bytes with no id and no IPC namespace recorded.
void make_stub(const std::string &name, uint64_t magic, uint64_t pid, uint64_t token,
               uint64_t bytes) {
    make_segment(name, sizeof(bwa_shm_header_t), magic, pid, token, /*declared=*/4096);
    set_reserved(name, 2, bytes);
}

std::string slurp(const std::string &path) {
    std::string out;
    FILE *f = fopen(path.c_str(), "rb");
    CHECK(f != NULL);
    char buf[4096];
    size_t got;
    while ((got = fread(buf, 1, sizeof buf, f)) > 0) out.append(buf, got);
    fclose(f);
    return out;
}

bool has(const std::string &text, const char *what) {
    return text.find(what) != std::string::npos;
}

// 12. A load that reads the packed reference declines a stage without one (a
//     seed-only `shm --meth` stage has an empty PAC), so that load reads the
//     disk instead of exiting; a load without PAC still attaches it.
void check_attach_need_pac() {
    Names n({"seedonly"});
    const std::string prefix = n.prefix("seedonly");
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
    const int fd = shm_open(n.segment.c_str(), O_RDWR, 0);
    CHECK(fd >= 0);
    struct stat st;
    CHECK(fstat(fd, &st) == 0);
    uint8_t *seg = (uint8_t *)mmap(NULL, (size_t)st.st_size, PROT_READ | PROT_WRITE,
                                   MAP_SHARED, fd, 0);
    close(fd);
    CHECK(seg != MAP_FAILED);
    const bwa_shm_header_t *hdr = (const bwa_shm_header_t *)seg;
    bwa_shm_section_t *table = (bwa_shm_section_t *)(seg + sizeof(bwa_shm_header_t));
    bwa_shm_section_t *pac = NULL;
    for (uint32_t i = 0; i < hdr->n_sections; ++i)
        if (table[i].kind == BWA_SHM_SEC_PAC) pac = &table[i];
    CHECK(pac != NULL && pac->size > 0);
    const uint64_t pac_size = pac->size;
    pac->size = 0;
    size_t len = 0, map_len = 0;
    uint8_t *seed = bwa_shm_attach(prefix.c_str(), &len, &map_len, /*need_pac=*/false);
    if (seed != NULL) bwa_shm_detach(seed, map_len);
    uint8_t *with_pac = bwa_shm_attach(prefix.c_str(), &len, &map_len, /*need_pac=*/true);
    if (with_pac != NULL) bwa_shm_detach(with_pac, map_len);
    // The load itself: it reads the index from disk instead of exiting.
    const std::string log = n.dir.file("load.log");
    fflush(NULL);
    const pid_t pid = fork();
    CHECK(pid >= 0);
    if (pid == 0) {
        alarm(20);
        if (freopen(log.c_str(), "w", stderr) == NULL) _exit(94);
        FMI_search fmi(prefix.c_str());
        fmi.load_index(/*load_pac=*/true, /*n_threads=*/1);
        fflush(NULL);
        _exit(fmi.idx != NULL && fmi.idx->pac != NULL ? 0 : 1);
    }
    const int load_status = wait_status(pid);
    pac->size = pac_size;
    uint8_t *restored = bwa_shm_attach(prefix.c_str(), &len, &map_len, /*need_pac=*/true);
    if (restored != NULL) bwa_shm_detach(restored, map_len);
    munmap(seg, (size_t)st.st_size);
    CHECK(seed != NULL && with_pac == NULL && restored != NULL);
    CHECK(exited(load_status, 0));
    CHECK(has(slurp(log), "without a usable packed reference") &&
          has(slurp(log), "loading from disk"));
    std::printf("ok 12 a load that reads PAC declines a stage without it\n");
}

// A compact-layout load in a child; returns its stderr. Without
// prefer_staged_layout it attaches only a compact segment, so with a default
// stage (or none) it loads from disk and exits 0.
std::string compact_load_stderr(const Names &n, const std::string &prefix) {
    const std::string log = n.dir.file("compact.log");
    fflush(NULL);
    const pid_t pid = fork();
    CHECK(pid >= 0);
    if (pid == 0) {
        alarm(20);
        if (freopen(log.c_str(), "w", stderr) == NULL) _exit(94);
        FMI_search fmi(prefix.c_str());
        fmi.set_compact_occ(true);
        fmi.load_index(/*load_pac=*/false, /*n_threads=*/1, /*build_seed_jump=*/false);
        fflush(NULL);
        _exit(0);
    }
    CHECK(exited(wait_status(pid), 0));
    return slurp(log);
}

// 13. A compact load's "not attaching" line for a staged default index needs a
//     complete segment: a registry entry whose segment is missing or still
//     being staged holds no index, so the load says nothing about one
//     (bwa_shm_attach declines those before it compares layouts).
void check_compact_warns_only_on_complete() {
    const char *warning = "staged in shared memory with the default checkpoint layout and this "
                          "load uses the compact one; not attaching it";
    Names n({"cmp"});
    const std::string prefix = n.prefix("cmp");
    register_entry("cmp", 64);   // registered, no segment
    CHECK(bwa_shm_test(prefix.c_str()) == 1);
    CHECK(!has(compact_load_stderr(n, prefix), warning));
    make_segment(n.segment, sizeof(bwa_shm_header_t), 0, (uint64_t)getpid(), 7);   // staging
    CHECK(!has(compact_load_stderr(n, prefix), warning));
    CHECK(shm_unlink(n.segment.c_str()) == 0);
    unregister_entry("cmp");
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
    CHECK(has(compact_load_stderr(n, prefix), warning));
    std::printf("ok 13 the compact load warns of a staged index only when it is complete\n");
}

// Stage `prefix` in a child that must exit with `code`; returns its stderr.
std::string stage_stderr(const Names &n, const std::string &prefix, bool huge, int code,
                         bool compact = false, bool low_memory = false) {
    g_child_stderr = n.dir.file("stderr");
    const int status = wait_status(spawn_stage(prefix, HOOK_NONE, huge, compact, low_memory));
    const std::string path = g_child_stderr;
    g_child_stderr.clear();
    CHECK(exited(status, code));
    return slurp(path);
}

// stage_stderr with `-u u` (-1: without).
std::string restage_u(const Names &n, const std::string &prefix, int u, int code,
                      bool huge = false) {
    g_sa_target = u;
    const std::string err = stage_stderr(n, prefix, huge, code);
    g_sa_target = -1;
    return err;
}

// `segment`'s header, its token included, is still `before`.
bool header_is(const std::string &segment, const bwa_shm_header_t &before) {
    const bwa_shm_header_t now = read_header(segment);
    return std::memcmp(&now, &before, sizeof now) == 0;
}

// 5b. With -u, restaging a complete POSIX segment is a no-op when it holds that
//     SA rate, or the one the stage would give it (a -u not denser than phiX's
//     disk rate, 3, gives that one); any other is refused, naming both. A
//     restage without -u is a no-op. Each leaves the segment as it was, and none
//     says that it is staging anything.
void check_restage_other_sa() {
    const struct { int staged, u; const char *asks; } cases[] = {
        {-1, 0, "-u 0 asks for shift 0."}, {-1, 1, "-u 1 asks for shift 1."},
        {-1, 3, NULL}, {-1, 6, NULL}, {-1, -1, NULL},
        {2, 0, "-u 0 asks for shift 0."}, {2, 1, "-u 1 asks for shift 1."}, {2, 2, NULL},
        {2, 3, "-u 3 asks for shift 3."},
        {2, 6, "-u 6 asks for the disk rate, shift 3 (6 is not denser)."}, {2, -1, NULL},
        {0, 0, NULL}, {0, 1, "-u 1 asks for shift 1."}, {0, -1, NULL},
        {6, 3, NULL}, {6, 2, "-u 2 asks for shift 2."},
    };
    for (const int staged : {-1, 2, 0, 6}) {
        Names n({"sa"});
        const std::string prefix = n.prefix("sa");
        const std::string first = restage_u(n, prefix, staged, 0);
        CHECK(!has(first, "already in shm"));
        // A stage that ignores its -u says so.
        CHECK(has(first, "-u 6 ignored") == (staged == 6) && has(first, "ignored") == (staged == 6));
        const bwa_shm_header_t before = read_header(n.segment);
        const std::string refusal = "is already in shm with SA sample-rate shift " +
                                    std::to_string(staged == 2 || staged == 0 ? staged : 3) + "; ";
        for (const auto &c : cases) {
            if (c.staged != staged) continue;
            const std::string err = restage_u(n, prefix, c.u, c.asks != NULL ? 1 : 0);
            CHECK(has(err, "[E::") == (c.asks != NULL) && !has(err, "ignored"));
            CHECK(c.asks == NULL || has(err, (refusal + c.asks).c_str()));
            CHECK(header_is(n.segment, before));
        }
        CHECK(entries() == std::vector<std::string>{"sa"});
        if (staged < 0) check_attach_matches(prefix);
    }
    std::printf("ok 5b restage with -u: the staged rate or the one it would stage, or refused\n");
}

// Rewrite `path`, a .bwt.2bit.64 at SA rate 3, at rate `shift`, with the samples
// of `sampled`, an index staged at that rate (phiX's high parts are all zero).
void resample_file(const std::string &path, const std::string &sampled, int shift) {
    const std::string old = slurp(path);
    int64_t len = 0;
    CHECK(old.size() > sizeof len);
    std::memcpy(&len, old.data(), sizeof len);
    const Bwt2bitLayout from = fmi_bwt2bit_layout(len, 3), to = fmi_bwt2bit_layout(len, shift);
    size_t map_len = 0;
    uint8_t *m = bwa_shm_attach(sampled.c_str(), NULL, &map_len);
    CHECK(m != NULL);
    uint64_t off = 0, size = 0;
    CHECK(bwa_shm_section_find(m, BWA_SHM_SEC_FMI_SA_LS, &off, &size) == 0);
    CHECK((int64_t)size == to.off_sentinel - to.off_ls_word && to.off_ms_byte == from.off_ms_byte);
    std::string now = old.substr(0, (size_t)to.off_ms_byte);
    now.append((size_t)(to.off_ls_word - to.off_ms_byte), '\0');
    now.append((const char *)m + off, (size_t)size);
    now.append(old, (size_t)from.off_sentinel, sizeof(int64_t));
    const int64_t tag = shift;
    now.append((const char *)&tag, sizeof tag);
    detach(m, map_len);
    CHECK((int64_t)now.size() == to.total_bytes);
    FILE *f = fopen(path.c_str(), "wb");
    CHECK(f != NULL && fwrite(now.data(), 1, now.size(), f) == now.size());
    CHECK(fclose(f) == 0);
}

// 5c. The index files changed after a -u 2 stage. Made denser than the staged
//     index (shift 1, as re-sa -u 1 writes them), -u 2 still names the staged
//     rate, and any other -u is refused. Gone, only a -u coarser than the staged
//     rate needs them, and fails saying so.
void check_restage_sa_files_changed() {
    Names n({"sa", "dense"});
    const std::string prefix = n.prefix("sa", /*copy=*/true), fmi = prefix + ".bwt.2bit.64";
    const std::string dense = n.prefix("dense");
    CHECK(!has(restage_u(n, dense, 1, 0), "already in shm"));
    CHECK(!has(restage_u(n, prefix, 2, 0), "already in shm"));
    const bwa_shm_header_t before = read_header(n.segment);
    resample_file(fmi, dense, 1);
    CHECK(!has(restage_u(n, prefix, 2, 0), "ignored"));
    CHECK(has(restage_u(n, prefix, 3, 1),
              "shift 2; -u 3 asks for the disk rate, shift 1 (3 is not denser)."));
    CHECK(has(restage_u(n, prefix, 1, 1), "shift 2; -u 1 asks for shift 1."));
    CHECK(unlink(fmi.c_str()) == 0);
    restage_u(n, prefix, 2, 0);
    restage_u(n, prefix, -1, 0);
    CHECK(has(restage_u(n, prefix, 1, 1), "shift 2; -u 1 asks for shift 1."));
    const std::string err = restage_u(n, prefix, 3, 1);
    CHECK(has(err, "could not be read to tell whether -u 3 asks for that one"));
    CHECK(!has(err, "shm -d"));
    CHECK(header_is(n.segment, before));
    std::printf("ok 5c restage with -u after the index files changed\n");
}

// 5d. -u does not skip the other checks of an index already staged: another
//     checkpoint layout, another index, and another kind of pages are refused
//     though the SA rate is the one asked for.
void check_restage_sa_other_checks() {
    {
        Names n({"sa"});
        const std::string prefix = n.prefix("sa");
        stage_stderr(n, prefix, /*huge=*/false, 0, /*compact=*/true);
        CHECK(has(restage_u(n, prefix, 3, 1), "already in shm with the compact"));
    }
    {
        Names n({"sa"});
        const std::string prefix = n.prefix("sa", /*copy=*/true), ann = prefix + ".ann";
        restage_u(n, prefix, 2, 0);
        // The contig's name: the second word of the .ann's second line.
        std::string text = slurp(ann);
        const size_t name = text.find(' ', text.find('\n')) + 1;
        CHECK(name != 0 && name < text.size());
        text[name] = text[name] == 'z' ? 'y' : 'z';
        FILE *f = fopen(ann.c_str(), "wb");
        CHECK(f != NULL && fwrite(text.data(), 1, text.size(), f) == text.size());
        CHECK(fclose(f) == 0);
        CHECK(has(restage_u(n, prefix, 2, 1), "does not match the index files at that prefix"));
    }
    {
        Names n({"sa"});
        HugeCase c;
        const std::string prefix = n.prefix("sa");
        restage_u(n, prefix, 2, 0);
        c.fresh();
        CHECK(has(restage_u(n, prefix, 2, 1, /*huge=*/true), "and not on 1 GB pages"));
    }
    std::printf("ok 5d restage with -u: layout, content and pages are still checked\n");
}

// 5e. The staged segment cannot be mapped: its SA rate is unknown, so -u fails
//     with the cause, and without advice to drop every staged index; without -u
//     it is left as it is, with a warning. Nor is a rate out of range compared.
void check_restage_unmappable() {
    Names n({"sa"});
    const std::string prefix = n.prefix("sa");
    restage_u(n, prefix, 2, 0);
    g_index_map_fails = true;
    std::string with, without;
    try {
        with = restage_u(n, prefix, 2, 1);
        without = restage_u(n, prefix, -1, 0);
    } catch (...) {
        g_index_map_fails = false;
        throw;
    }
    g_index_map_fails = false;
    CHECK(has(with, (std::string("could not be mapped (") + std::strerror(ENOMEM) + ")").c_str()));
    CHECK(!has(with, "shm -d") && !has(with, "sample-rate shift"));
    CHECK(has(without, "[W::") && has(without, "could not be mapped to compare it"));
    // A rate out of range, in a segment that maps, is no rate either.
    const int fd = shm_open(n.segment.c_str(), O_RDWR, 0);
    CHECK(fd >= 0);
    const size_t len = (size_t)read_header(n.segment).total_size;
    uint8_t *m = (uint8_t *)mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    close(fd);
    CHECK(m != MAP_FAILED);
    uint64_t off = 0, size = 0;
    const bool found = bwa_shm_section_find(m, BWA_SHM_SEC_FMI_SCALARS, &off, &size) == 0;
    const int64_t bad = 7;
    if (found) std::memcpy(m + off + size - sizeof bad, &bad, sizeof bad);
    munmap(m, len);
    CHECK(found && size == BWA_SHM_FMI_SCALARS_BYTES);
    const std::string invalid = restage_u(n, prefix, 2, 1);
    CHECK(has(invalid, "has no valid SA sample rate to compare with -u 2"));
    CHECK(!has(invalid, "shm -d"));
    std::printf("ok 5e restage of a segment that cannot be mapped\n");
}

// Replace the registry with a copy that can only be read, as another user sees
// one of mode 0644.
void make_registry_read_only() {
    std::vector<uint8_t> bytes(BWA_SHM_CTL_SIZE);
    int fd = shm_open(private_control, O_RDONLY, 0);
    CHECK(fd >= 0);
    void *m = mmap(NULL, bytes.size(), PROT_READ, MAP_SHARED, fd, 0);
    close(fd);
    CHECK(m != MAP_FAILED);
    std::memcpy(bytes.data(), m, bytes.size());
    munmap(m, bytes.size());
    CHECK(shm_unlink(private_control) == 0);
    fd = shm_open(private_control, O_CREAT | O_EXCL | O_RDWR, 0444);
    CHECK(fd >= 0 && ftruncate(fd, (off_t)bytes.size()) == 0);
    m = mmap(NULL, bytes.size(), PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    close(fd);
    CHECK(m != MAP_FAILED);
    std::memcpy(m, bytes.data(), bytes.size());
    munmap(m, bytes.size());
}

// 5f. A restage of a complete index is decided, with -u too, without a registry
//     it can write (skipped for root, who can) and without the stager lock, which a killed stage can leave taken.
//     A stage that waits for the lock is killed by its alarm.
void check_restage_without_lock() {
    for (const bool read_only : {true, false}) {
        Names n({"sa"});
        const std::string prefix = n.prefix("sa");
        restage_u(n, prefix, 2, 0);
        if (read_only) {
            make_registry_read_only();
            const int fd = shm_open(private_control, O_RDWR, 0);
            if (fd >= 0) {
                close(fd);
                std::printf("SKIP: 5f read-only registry (this user can write it anyway)\n");
                continue;
            }
        } else {
            sem_t *lock = sem_open(private_lock, 0);
            CHECK(lock != SEM_FAILED);
            const int taken = sem_trywait(lock);
            sem_close(lock);
            CHECK(taken == 0);
        }
        CHECK(has(restage_u(n, prefix, 2, 0), "is already in shm\n"));
        CHECK(has(restage_u(n, prefix, 1, 1), "shift 2; -u 1 asks for shift 1."));
        CHECK(has(restage_u(n, prefix, -1, 0), "is already in shm\n"));
    }
    std::printf("ok 5f restage without the stager lock or a writable registry\n");
}

// 5g. A stage with -u that waited for another stage of the index is held to the
//     same rule once that one is done.
void check_waiting_stage_sa() {
    Names n({"sa"});
    const std::string prefix = n.prefix("sa");
    PausedStager a(prefix);
    std::vector<std::pair<pid_t, std::string>> waiting;
    for (const int u : {1, 6}) {
        g_sa_target = u;
        g_child_stderr = n.dir.file(u == 1 ? "stderr1" : "stderr6");
        waiting.emplace_back(spawn_stage(prefix, HOOK_NONE), g_child_stderr);
    }
    g_sa_target = -1;
    g_child_stderr.clear();
    usleep(1500000);   // both are in their wait loop by now
    const bool both = running(waiting[0].first) && running(waiting[1].first);
    const int done = a.finish();
    const int refused = wait_status(waiting[0].first), accepted = wait_status(waiting[1].first);
    CHECK(both && exited(done, 0));
    CHECK(exited(refused, 1) && has(slurp(waiting[0].second), "shift 3; -u 1 asks for shift 1."));
    CHECK(exited(accepted, 0) && has(slurp(waiting[1].second), "is already in shm\n"));
    CHECK(!has(slurp(waiting[1].second), "ignored"));
    std::printf("ok 5g a stage with -u that waited for another\n");
}

// The stage was killed mid-pack and left what a 1 GB stage must leave: an
// incomplete stub that names the segment its stager created. A stage that died
// of another signal, or was not a 1 GB stage, does not count.
bool killed_huge_stage(int status, const std::string &segment) {
    if (!WIFSIGNALED(status) || WTERMSIG(status) != SIGKILL) return false;
    const bwa_shm_header_t stub = read_header(segment);
    return stub.magic == 0 && is_huge_stub(&stub) && huge_segment(&stub) >= 0;
}

// h1. A 1 GB stage leaves a stub and the index in the System V segment the
//     stub names, of whole pages; attach follows it; a restage changes nothing
//     and warns about the other page kind; a stub whose segment was removed is reclaimed; -d removes both.
void check_huge_stage() {
    uint64_t total = 0;
    {
        Names n({"size"});
        uint8_t *disk = NULL;
        CHECK(bwa_shm_pack_from_disk(n.prefix("size").c_str(), &disk, &total) == 0);
        free(disk);
    }
    CHECK(total > 16384 && total < 32768);
    // One page, two pages, and an index that fills its page exactly.
    for (const unsigned long long page : {65536ull, 16384ull, (unsigned long long)total}) {
        Names n({"huge", "plain"});
        HugeCase c;
        g_huge_page = page;
        const uint64_t want = (total + page - 1) / page * page;
        const std::string prefix = n.prefix("huge");
        c.fresh();
        CHECK(!has(stage_stderr(n, prefix, /*huge=*/true, 0), "[W::"));
        const bwa_shm_header_t stub = read_header(n.segment);
        CHECK(stub.magic == BWA_SHM_HUGE_MAGIC && is_huge_stub(&stub));
        CHECK(stub.total_size == total && stub.reserved[2] == want);
        // The stager's IPC namespace in the low half, its PID namespace in the high.
        CHECK(stub.reserved[4] ==
              (namespace_from_link("ipc") | namespace_from_link("pid") << 32));
        const int id = huge_segment(&stub);
        CHECK(id >= 0 && stub.reserved[3] == (uint64_t)id + 1);
        struct shmid_ds ds;
        CHECK(shmctl(id, IPC_STAT, &ds) == 0 && (uint64_t)ds.shm_segsz == want);
        CHECK((uint64_t)ds.shm_cpid == stub.reserved[0] && (ds.shm_perm.mode & 0777) == 0644);
        check_attach_matches(prefix, (size_t)want);
        // The attachment was given back whole.
        CHECK(shmctl(id, IPC_STAT, &ds) == 0 && ds.shm_nattch == 0);
        CHECK(list_output() == "huge\t" + std::to_string(total) + "\n");
        // Restaging keeps the same stub and segment, and without --huge-pages
        // says which kind of pages the index is on.
        for (const bool huge : {true, false}) {
            c.fresh();
            const std::string err = stage_stderr(n, prefix, huge, 0);
            CHECK(has(err, "is already in shm") && !has(err, "[W::") && !has(err, "[E::"));
            CHECK(has(err, "is already in shm (on 1 GB pages)") == !huge);
            const bwa_shm_header_t again = read_header(n.segment);
            CHECK(std::memcmp(&again, &stub, sizeof stub) == 0 && huge_segment(&again) == id);
        }
        // The reverse: an index staged in POSIX shm stays there, and the 1 GB
        // stage that asked for other pages fails.
        const std::string plain = n.prefix("plain"), plain_seg = n.segments.at(1);
        CHECK(!has(stage_stderr(n, plain, /*huge=*/false, 0), "[W::"));
        const bwa_shm_header_t before = read_header(plain_seg);
        c.fresh();
        CHECK(has(stage_stderr(n, plain, /*huge=*/true, 1),
                  "is already in shm, and not on 1 GB pages"));
        CHECK(key_absent(g_token));
        const bwa_shm_header_t after = read_header(plain_seg);
        CHECK(before.magic == BWA_SHM_MAGIC && std::memcmp(&before, &after, sizeof before) == 0);
        // The segment removed behind the stub (ipcrm, or the host): attach
        // falls back, the listing says incomplete, and a restage reclaims it.
        CHECK(shmctl(id, IPC_RMID, NULL) == 0);
        CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
        CHECK(has(list_output(), ("huge\t" + std::to_string(total) + "\tincomplete\n").c_str()));
        const uint64_t token = c.fresh();
        CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 0),
                  "reclaiming 'huge': its 1 GB segment"));
        const bwa_shm_header_t restaged = read_header(n.segment);
        CHECK(restaged.magic == BWA_SHM_HUGE_MAGIC && restaged.reserved[1] == token);
        CHECK(huge_segment(&restaged) >= 0);
        check_attach_matches(prefix, (size_t)want);
        CHECK(test_private_shm_destroy() == 0);
        CHECK(!segment_exists(n.segment) && !segment_exists(plain_seg));
        CHECK(key_absent(token));
        CHECK(shm_open(private_control, O_RDONLY, 0) < 0 && errno == ENOENT);
    }
    // The key is never IPC_PRIVATE, which would make a segment nothing can find.
    CHECK(IPC_PRIVATE == 0 && huge_key(1) == 1 && huge_key(2) == 1 && huge_key(4) == 2);
    std::printf("ok h1 1 GB stage: stub and System V segment; attach, restage, destroy\n");
}

// h1b. With -u, a restage of a 1 GB stage reads the SA rate from its System V
//      segment: 2 here, not phiX's disk rate, 3.
void check_huge_restage_sa() {
    Names n({"hsa"});
    HugeCase c;
    const std::string prefix = n.prefix("hsa");
    c.fresh();
    restage_u(n, prefix, 2, 0, /*huge=*/true);
    const bwa_shm_header_t stub = read_header(n.segment);
    CHECK(is_huge_stub(&stub));
    for (const int u : {2, 1, 3}) {
        c.fresh();
        const std::string err = restage_u(n, prefix, u, u == 2 ? 0 : 1, /*huge=*/true);
        CHECK(has(err, "is already in shm with SA sample-rate shift 2; ") == (u != 2));
        CHECK(header_is(n.segment, stub) && huge_segment(&stub) >= 0);
    }
    c.fresh();
    CHECK(has(restage_u(n, prefix, 2, 0), "is already in shm (on 1 GB pages)"));
    std::printf("ok h1b restage of a 1 GB stage with -u\n");
}

// h2. A 1 GB stage killed mid-pack leaves its segment named by a registered
//     stub, so a restage, or `shm -d`, removes it.
void check_huge_interrupted() {
    for (const bool restage : {true, false}) {
        Names n({"hkill"});
        HugeCase c;
        const std::string prefix = n.prefix("hkill");
        // An ordinary stage killed at the same point is not a 1 GB leftover.
        CHECK(!killed_huge_stage(wait_status(spawn_stage(prefix, HOOK_SIGKILL)), n.segment));
        CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
        CHECK(test_private_shm_destroy() == 0);
        const uint64_t token = c.fresh();
        CHECK(killed_huge_stage(wait_status(spawn_stage(prefix, HOOK_SIGKILL, true)),
                                n.segment));
        CHECK(read_header(n.segment).reserved[1] == token && !key_absent(token));
        CHECK(lock_free());
        CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
        CHECK(list_output().find("hkill\t") == 0);
        CHECK(has(list_output(), "\tincomplete\n"));
        if (restage) {
            c.fresh();
            CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 0), "left by an interrupted stage"));
            CHECK(key_absent(token));
            check_attach_matches(prefix);
            CHECK(entries() == std::vector<std::string>{"hkill"});
        }
        CHECK(test_private_shm_destroy() == 0);
        CHECK(key_absent(token) && key_absent(g_token) && !segment_exists(n.segment));
    }
    std::printf("ok h2 interrupted 1 GB stage: segment removed by a restage and by destroy\n");
}

// h3. A System V segment the stage did not create is never removed: not when
//     it already holds the stage's key, and not when a stub names it. One that
//     cannot be seen from this IPC namespace is not taken for gone.
void check_huge_foreign() {
    Names n({"hforeign"});
    HugeCase c;
    const std::string prefix = n.prefix("hforeign");
    const uint64_t token = c.fresh();
    ForeignSegment foreign(token, 65536);
    // The stage's key is taken.
    CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1), "another segment already has"));
    CHECK(foreign.exists());
    CHECK(entries().empty() && !segment_exists(n.segment) && lock_free());
    // Complete stubs with the foreign segment's key that their stage did not
    // create: another creator; a recorded id that is not the segment's; the
    // right creator but another size. Each is unusable, not attached, not
    // replaced, and destroy removes only the stub.
    const uint64_t self = (uint64_t)getpid();
    const struct { uint64_t pid, id_plus_1, bytes; } stubs[] = {
        {dead_pid(), 0, 65536}, {self, (uint64_t)foreign.id + 2, 65536}, {self, 0, 131072}};
    for (const auto &s : stubs) {
        make_stub(n.segment, BWA_SHM_HUGE_MAGIC, s.pid, token, s.bytes);
        set_reserved(n.segment, 3, s.id_plus_1);
        register_entry("hforeign", 4096);
        CHECK(has(list_output(), "\tunusable\n"));
        CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
        CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1), "it is another program's"));
        CHECK(read_header(n.segment).magic == BWA_SHM_HUGE_MAGIC);   // not replaced
        CHECK(test_private_shm_destroy() == 0);
        CHECK(foreign.exists() && !segment_exists(n.segment));
    }
    // A stager killed after creating its segment and before recording the id:
    // the segment is the one the stub's PID created, and destroy removes it.
    const uint64_t token2 = c.fresh();
    const uint64_t stager = dead_stagers_segment(token2, 65536);
    make_stub(n.segment, 0, stager, token2, 65536);
    register_entry("hforeign", 4096);
    CHECK(has(list_output(), "\tincomplete\n"));
    CHECK(test_private_shm_destroy() == 0);
    CHECK(key_absent(token2) && foreign.exists() && !segment_exists(n.segment));
    // The same, but the stager was in another PID namespace: the creator PID
    // the kernel reports here cannot be compared with the stub's, so the stub
    // and the segment are kept (destroy fails) until seen from that namespace.
    const uint64_t token4 = c.fresh();
    const uint64_t stager4 = dead_stagers_segment(token4, 65536);
    make_stub(n.segment, 0, stager4, token4, 65536);
    set_reserved(n.segment, 4, ipc_namespace() | (pid_namespace() + 1) << 32);
    register_entry("hforeign", 4096);
    CHECK(test_private_shm_destroy() != 0);
    CHECK(segment_exists(n.segment) && !key_absent(token4));
    CHECK(entries() == std::vector<std::string>{"hforeign"});
    // Nor does a stage reclaim it, or wait for it: whether its stager is
    // alive cannot be told from here.
    const bwa_shm_header_t before4 = read_header(n.segment);
    c.fresh();
    const double t4 = mono_now();
    CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1), "of another PID namespace"));
    CHECK(mono_now() - t4 < 5.0 && !key_absent(token4));
    const bwa_shm_header_t after4 = read_header(n.segment);
    CHECK(std::memcmp(&before4, &after4, sizeof before4) == 0);
    set_reserved(n.segment, 4, stub_namespaces());
    CHECK(test_private_shm_destroy() == 0);
    CHECK(key_absent(token4) && !segment_exists(n.segment));
    // The same stage seen from another IPC namespace too: the advice names
    // the stager's PID namespace as well as its IPC namespace, since from the
    // IPC namespace alone the creator still cannot be checked. Once the id is
    // recorded, the IPC namespace alone is enough.
    const uint64_t token6 = c.fresh();
    const uint64_t stager6 = dead_stagers_segment(token6, 65536);
    const int id6 = shmget(huge_key(token6), 0, 0);
    make_stub(n.segment, 0, stager6, token6, 65536);
    set_reserved(n.segment, 4, (ipc_namespace() + 1) | (pid_namespace() + 1) << 32);
    register_entry("hforeign", 4096);
    for (const uint64_t id_plus_1 : {(uint64_t)0, (uint64_t)id6 + 1}) {
        set_reserved(n.segment, 3, id_plus_1);
        bwa_tests::StderrCapture capture;
        const int rc = test_private_shm_destroy();
        const std::string err = capture.text();
        CHECK(rc != 0 && segment_exists(n.segment) && !key_absent(token6));
        CHECK(has(err, "--ipc --pid bwa-mem3 shm -d") == (id_plus_1 == 0));
        CHECK(has(err, "--ipc bwa-mem3 shm -d") == (id_plus_1 != 0));
    }
    set_reserved(n.segment, 4, stub_namespaces());
    CHECK(test_private_shm_destroy() == 0);
    CHECK(key_absent(token6) && !segment_exists(n.segment));
    // A segment on the stub's key that may not be read (IPC_STAT denied) is
    // not taken for another program's: that does not show whose it is, so the
    // stub stays to name it. (Root reads every segment.)
    if (geteuid() == 0) {
        std::printf("SKIP: h3 segment that may not be inspected (running as root)\n");
    } else {
        const uint64_t token5 = c.fresh();
        const uint64_t stager5 = dead_stagers_segment(token5, 65536, /*mode=*/0);
        c.own_ids.push_back(shmget(huge_key(token5), 0, 0));   // unreadable, so by id
        make_stub(n.segment, 0, stager5, token5, 65536);
        register_entry("hforeign", 4096);
        CHECK(test_private_shm_destroy() != 0);
        CHECK(segment_exists(n.segment) && !key_absent(token5));
        CHECK(entries() == std::vector<std::string>{"hforeign"});
        const int id5 = shmget(huge_key(token5), 0, 0);
        CHECK(id5 >= 0 && shmctl(id5, IPC_RMID, NULL) == 0);   // its owner may remove it
        CHECK(test_private_shm_destroy() == 0);
        CHECK(key_absent(token5) && !segment_exists(n.segment));
    }
    // A complete stub staged in another IPC namespace: its segment's key means
    // nothing here, so it is unusable and neither a stage nor destroy touches
    // the stub or the registry. Seen from its own namespace it is complete.
    const uint64_t token3 = c.fresh();
    const uint64_t stager3 = dead_stagers_segment(token3, 65536);
    make_stub(n.segment, BWA_SHM_HUGE_MAGIC, stager3, token3, 65536);
    const int id3 = shmget(huge_key(token3), 0, 0);
    set_reserved(n.segment, 3, (uint64_t)id3 + 1);
    // The segment holds the index with the stage's token, as a completed stage
    // leaves it.
    fill_packed_index(id3, prefix, token3);
    set_reserved(n.segment, 4, ipc_namespace() + 1);
    register_entry("hforeign", 4096);
    CHECK(has(list_output(), "\tunusable\n"));
    CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
    // (Where a process cannot read its namespace, the message says that.)
    CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1),
              ipc_namespace() != 0 ? "it is in another IPC namespace" : "its IPC namespace"));
    CHECK(test_private_shm_destroy() != 0);
    CHECK(segment_exists(n.segment) && !key_absent(token3));
    CHECK(entries() == std::vector<std::string>{"hforeign"});
    set_reserved(n.segment, 4, ipc_namespace());
    CHECK(list_output() == "hforeign\t4096\n");
    // An index without a section every load reads (an empty table, or one
    // whose first section runs past the index), or with one present but of a
    // size the load cannot use (FMI_CP_OCC empty or one CP_OCC block short,
    // BNS_ANNS one record short, PAC neither empty nor the size its load
    // requires, BNS_NAMES without each sequence's name and annotation), or
    // with a count[] that would put an interval past the occurrence table
    // (count[4] = reference length + 1), or with FMI_CP_OCC, FMI_SA_LS or
    // BNS_AMBS at an offset misaligned for the type a load aliases it as, is
    // unusable too: `mem` would pick the shm load and then fail on it, rather
    // than load from disk.
    bwa_shm_header_t *index3 = (bwa_shm_header_t *)shmat(id3, NULL, 0);
    CHECK(index3 != (void *)-1);
    bwa_shm_section_t *table3 = (bwa_shm_section_t *)(index3 + 1);
    const uint32_t n_sections3 = index3->n_sections;
    const uint64_t offset3 = table3[0].offset;
    bwa_shm_section_t *cp_occ3 = NULL, *anns3 = NULL, *pac3 = NULL, *names3 = NULL;
    bwa_shm_section_t *scalars3 = NULL, *sa_ls3 = NULL, *ambs3 = NULL;
    for (uint32_t i = 0; i < n_sections3; ++i) {
        if (table3[i].kind == BWA_SHM_SEC_FMI_CP_OCC) cp_occ3 = &table3[i];
        if (table3[i].kind == BWA_SHM_SEC_BNS_ANNS) anns3 = &table3[i];
        if (table3[i].kind == BWA_SHM_SEC_PAC) pac3 = &table3[i];
        if (table3[i].kind == BWA_SHM_SEC_BNS_NAMES) names3 = &table3[i];
        if (table3[i].kind == BWA_SHM_SEC_FMI_SCALARS) scalars3 = &table3[i];
        if (table3[i].kind == BWA_SHM_SEC_FMI_SA_LS) sa_ls3 = &table3[i];
        if (table3[i].kind == BWA_SHM_SEC_BNS_AMBS) ambs3 = &table3[i];
    }
    CHECK(names3 != NULL && names3->size >= 2 && scalars3 != NULL);
    int64_t *ref_len3 = (int64_t *)((uint8_t *)index3 + scalars3->offset);
    int64_t *count4_3 = ref_len3 + 1 + 4;   // count[4], after reference_seq_len
    CHECK(*count4_3 == *ref_len3);          // the only value a real index has
    const uint64_t names_size3 = names3->size;
    const int64_t count4_value3 = *count4_3;
    CHECK(cp_occ3 != NULL && cp_occ3->size >= sizeof(CP_OCC));
    CHECK(anns3 != NULL && anns3->size >= sizeof(bntann1_t));
    CHECK(pac3 != NULL && pac3->size > 1);
    const uint64_t cp_occ_size3 = cp_occ3->size, anns_size3 = anns3->size;
    const uint64_t pac_size3 = pac3->size;
    // Each section starts 64-byte aligned, after the table, so one byte (or
    // four, for CP_OCC's 8-byte alignment) earlier stays within the index.
    CHECK(sa_ls3 != NULL && ambs3 != NULL);
    const uint64_t cp_occ_off3 = cp_occ3->offset, sa_ls_off3 = sa_ls3->offset;
    const uint64_t ambs_off3 = ambs3->offset;
    CHECK(cp_occ_off3 % 64 == 0 && sa_ls_off3 % 64 == 0 && ambs_off3 % 64 == 0);
    CHECK(cp_occ_off3 > 64 && sa_ls_off3 > 64 && ambs_off3 > 64);
    for (const int broken : {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12}) {
        if (broken == 0) index3->n_sections = 0;
        else if (broken == 1) table3[0].offset = index3->total_size;
        else if (broken == 2) cp_occ3->size = 0;
        else if (broken == 3) cp_occ3->size = cp_occ_size3 - sizeof(CP_OCC);
        else if (broken == 4) anns3->size = anns_size3 - sizeof(bntann1_t);
        else if (broken == 5) pac3->size = pac_size3 - 1;
        else if (broken == 6) names3->size = 0;                 // no name
        else if (broken == 7) names3->size = names_size3 - 1;   // no NUL after the anno
        else if (broken == 8) names3->size = names_size3 + 1;   // a byte left over
        else if (broken == 9) *count4_3 = *ref_len3 + 1;
        else if (broken == 10) cp_occ3->offset = cp_occ_off3 - 4;
        else if (broken == 11) sa_ls3->offset = sa_ls_off3 - 1;
        else ambs3->offset = ambs_off3 - 1;
        const bool unusable = has(list_output(), "\tunusable\n");
        uint8_t *m3 = bwa_shm_attach(prefix.c_str(), NULL);
        c.fresh();
        const std::string err = stage_stderr(n, prefix, /*huge=*/true, 1);
        index3->n_sections = n_sections3;
        table3[0].offset = offset3;
        cp_occ3->size = cp_occ_size3;
        anns3->size = anns_size3;
        pac3->size = pac_size3;
        names3->size = names_size3;
        *count4_3 = count4_value3;
        cp_occ3->offset = cp_occ_off3;
        sa_ls3->offset = sa_ls_off3;
        ambs3->offset = ambs_off3;
        CHECK(unusable && m3 == NULL);
        CHECK(has(err, "its index lacks a section that every load of its layout reads"));
    }
    // An empty PAC is a seed-only stage's, which a seed load accepts: still
    // usable, and attached for a load without PAC, but declined (so that load
    // reads the disk) for one that reads PAC.
    pac3->size = 0;
    const bool seed_only_usable = list_output() == "hforeign\t4096\n";
    size_t seed_len = 0, seed_map = 0;
    uint8_t *seed_m = bwa_shm_attach(prefix.c_str(), &seed_len, &seed_map, /*need_pac=*/false);
    if (seed_m != NULL) bwa_shm_detach(seed_m, seed_map);
    uint8_t *pac_m = bwa_shm_attach(prefix.c_str(), NULL, NULL, /*need_pac=*/true);
    if (pac_m != NULL) bwa_shm_detach(pac_m, 0);
    pac3->size = pac_size3;
    CHECK(seed_only_usable && seed_m != NULL && pac_m == NULL);
    // With its PAC, a load that reads it attaches.
    uint8_t *full_m = bwa_shm_attach(prefix.c_str(), &seed_len, &seed_map, /*need_pac=*/true);
    CHECK(full_m != NULL);
    bwa_shm_detach(full_m, seed_map);
    CHECK(shmdt(index3) == 0);
    CHECK(list_output() == "hforeign\t4096\n");
    CHECK(test_private_shm_destroy() == 0);
    CHECK(key_absent(token3) && foreign.exists() && !segment_exists(n.segment));
    std::printf("ok h3 only the System V segment a stub's own stager created is removed\n");
}

// h4. A 1 GB stage that fails, loses its stub to `shm -d` or to another
//     stager, or exits mid-pack, removes the segment it created.
void check_huge_rollback() {
    for (const HookMode mode : {HOOK_FIFO_INPUT, HOOK_DESTROY, HOOK_FATAL_INPUT}) {
        Names n({"hfail"});
        HugeCase c;
        const std::string prefix = n.prefix("hfail", /*copy=*/true);
        g_break_path = prefix + (mode == HOOK_FATAL_INPUT ? ".pac" : ".bwt.2bit.64");
        const uint64_t token = c.fresh();
        CHECK(exited(wait_status(spawn_stage(prefix, mode, /*huge=*/true)), 1));
        CHECK(key_absent(token));
        if (mode != HOOK_FATAL_INPUT) {
            CHECK(entries().empty() && !segment_exists(n.segment));
            continue;
        }
        // The pack exited the process, so nothing rolled the stub back: it
        // stays, incomplete, with no segment behind it.
        const bwa_shm_header_t stub = read_header(n.segment);
        CHECK(stub.magic == 0 && is_huge_stub(&stub) && stub.reserved[1] == token);
        CHECK(has(list_output(), "\tincomplete\n"));
        CHECK(test_private_shm_destroy() == 0);
        CHECK(!segment_exists(n.segment));
    }
    {
        // The name was taken over mid-stage (as in 7): the replacement stays,
        // and the segment this stage created still goes.
        Names n({"htaken"});
        HugeCase c;
        const std::string prefix = n.prefix("htaken");
        const uint64_t token = c.fresh();
        PausedStager a(prefix, /*huge=*/true);
        CHECK(!key_absent(token));
        CHECK(shm_unlink(n.segment.c_str()) == 0);
        make_segment(n.segment, sizeof(bwa_shm_header_t), 0, (uint64_t)getpid(), 2);
        CHECK(exited(a.finish(), 1));
        CHECK(key_absent(token));
        const bwa_shm_header_t h = read_header(n.segment);
        CHECK(h.magic == 0 && h.reserved[1] == 2);
        CHECK(entries() == std::vector<std::string>{"htaken"});
    }
#ifdef __linux__
    {
        // The segment removed by hand mid-stage (ipcrm): it lives on, marked
        // for removal, only while the stager is attached, so the stage fails
        // rather than publish an index that is about to vanish.
        Names n({"hipcrm"});
        HugeCase c;
        const std::string prefix = n.prefix("hipcrm");
        const uint64_t token = c.fresh();
        PausedStager a(prefix, /*huge=*/true);
        const int id = shmget(huge_key(token), 0, 0);
        CHECK(id >= 0 && shmctl(id, IPC_RMID, NULL) == 0);
        CHECK(exited(a.finish(), 1));
        CHECK(entries().empty() && !segment_exists(n.segment));
    }
#endif
    {
        // A page refused at its first write in the pack (SIGBUS, on a kernel
        // that cannot prefault): the stage dies of it, as before, but removes
        // its segment first, leaving only an incomplete stub.
        Names n({"hbus"});
        HugeCase c;
        const std::string prefix = n.prefix("hbus");
        const uint64_t token = c.fresh();
        g_child_stderr = n.dir.file("stderr");
        const int status = wait_status(spawn_stage(prefix, HOOK_SIGBUS, /*huge=*/true));
        g_child_stderr.clear();
        CHECK(WIFSIGNALED(status) && WTERMSIG(status) == SIGBUS);
        CHECK(has(slurp(n.dir.file("stderr")), "SIGBUS while packing on 1 GB pages"));
        CHECK(key_absent(token));
        const bwa_shm_header_t stub = read_header(n.segment);
        CHECK(stub.magic == 0 && is_huge_stub(&stub) && stub.reserved[1] == token);
        CHECK(has(list_output(), "\tincomplete\n"));
        CHECK(test_private_shm_destroy() == 0 && !segment_exists(n.segment));
    }
    std::printf("ok h4 failed, destroyed, taken-over or exited 1 GB stage leaves no segment\n");
}

// An SA high-part short read must return through stage_guard, removing the
// private registry entry, POSIX stub and (for fake huge pages) System V segment.
void check_sa_read_rollback() {
    for (const bool huge : {true, false}) {
        Names n({"saread"});
        HugeCase c;
        const std::string prefix = n.prefix("saread", /*copy=*/true);
        bwa_shm_layout_t layout;
        CHECK(bwa_shm_compute(prefix.c_str(), &layout) == 0);
        const int64_t samples = (layout.reference_seq_len >> layout.sa_compx) + 1;
        g_truncate_to = (off_t)BWA_BWT_2BIT_HEADER_BYTES +
                        (off_t)layout.sections[1].size + (off_t)samples - 1;
        bwa_shm_layout_free(&layout);
        g_break_path = prefix + ".bwt.2bit.64";
        const uint64_t token = c.fresh();
        g_child_stderr = n.dir.file("read.log");
        const int status = wait_status(spawn_stage(prefix, HOOK_SHORT_SA, huge));
        g_child_stderr.clear();
        CHECK(exited(status, 1));
        // The stager's own line proves the failure returned to it (a reader's
        // _exit would print only the EOF diagnostic, with the same status).
        const std::string out = slurp(n.dir.file("read.log"));
        CHECK(has(out, "could not read the SA samples of"));
        CHECK(has(out, "unexpected EOF during index load"));
        CHECK(key_absent(token));
        CHECK(entries().empty());
        CHECK(!segment_exists(n.segment));
        CHECK(lock_free());
    }
    std::printf("ok SA read failure rolls back ordinary and fake huge-page stages\n");
}

// h5. A host that cannot take a 1 GB stage refuses one and stages nothing: an
//     AMD x86 host unless BWAMEM3_SHM_HUGE_PAGES_AMD=1, one whose kernel
//     removes a segment when its stager exits or whose setting for that cannot
//     be read, and one that is not Linux. An ordinary stage is not affected.
void check_huge_refused() {
    Names n({"hno"});
    HugeCase c;
    const std::string prefix = n.prefix("hno");
    const auto refused = [&](const char *why) {
        c.fresh();
        CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1), why));
        CHECK(entries().empty() && !segment_exists(n.segment) && key_absent(g_token));
    };
    CHECK(unsetenv("BWAMEM3_SHM_HUGE_PAGES_AMD") == 0);
    g_host_is_amd = true;
    for (const char *value : {(const char *)NULL, "0", "", "yes"}) {
        if (value != NULL) CHECK(setenv("BWAMEM3_SHM_HUGE_PAGES_AMD", value, 1) == 0);
        refused("--huge-pages is refused on AMD x86 hosts");
    }
    CHECK(setenv("BWAMEM3_SHM_HUGE_PAGES_AMD", "1", 1) == 0);
    c.fresh();
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE, /*huge=*/true)), 0));
    CHECK(unsetenv("BWAMEM3_SHM_HUGE_PAGES_AMD") == 0);
    CHECK(read_header(n.segment).magic == BWA_SHM_HUGE_MAGIC && !key_absent(g_token));
    CHECK(test_private_shm_destroy() == 0);
    CHECK(key_absent(g_token));
    // An ordinary stage is allowed, and a 1 GB stage of that index is still
    // refused, not reported as already staged.
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE)), 0));
    c.fresh();
    CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1), "refused on AMD x86 hosts"));
    CHECK(read_header(n.segment).magic == BWA_SHM_MAGIC && key_absent(g_token));
    CHECK(test_private_shm_destroy() == 0);
    g_host_is_amd = false;
    g_rmid_forced = 1;
    refused("kernel.shm_rmid_forced=1");
    g_rmid_forced = -1;   // unknown is not taken for 0
    refused("--huge-pages cannot read kernel.shm_rmid_forced");
    g_rmid_forced = 0;
    g_huge_flags = -1;
    refused("--huge-pages needs Linux");
    g_huge_flags = 0;
    std::printf("ok h5 1 GB stage refused on AMD x86 (unless overridden), with "
                "shm_rmid_forced, and off Linux\n");
}

// h6. A 1 GB segment that cannot be removed keeps its stub, its entry and the
//     registry, and `shm -d` and a reclaiming stage fail, so a later attempt
//     finds it; the entries of the segments that were removed go.
void check_huge_removal_fails() {
    Names n({"hkeep", "hgo", "hstuck"});
    HugeCase c;
    const std::string keep = n.prefix("hkeep"), go = n.prefix("hgo");
    const uint64_t token = c.fresh();
    CHECK(exited(wait_status(spawn_stage(keep, HOOK_NONE, /*huge=*/true)), 0));
    CHECK(exited(wait_status(spawn_stage(go, HOOK_NONE)), 0));
    g_rmid_fails = true;
    // With no stager lock at all, `shm -d` makes one and works under it, so
    // the entries of what it removed still go.
    CHECK(sem_unlink(private_lock) == 0);
    CHECK(test_private_shm_destroy() != 0);
    CHECK(entries() == std::vector<std::string>{"hkeep"});
    CHECK(segment_exists(n.segments[0]) && !segment_exists(n.segments[1]));
    CHECK(!key_absent(token) && lock_exists() && lock_free());
    check_attach_matches(keep);
    g_rmid_fails = false;
    CHECK(test_private_shm_destroy() == 0);
    CHECK(key_absent(token) && !segment_exists(n.segments[0]));
    // The reclaim of a dead 1 GB stage that cannot remove its segment.
    const uint64_t dead = c.fresh();
    CHECK(killed_huge_stage(wait_status(spawn_stage(keep, HOOK_SIGKILL, true)), n.segment));
    g_rmid_fails = true;
    c.fresh();
    CHECK(has(stage_stderr(n, keep, /*huge=*/true, 1), "cannot remove the 1 GB segment"));
    CHECK(!key_absent(dead) && read_header(n.segment).reserved[1] == dead);
    CHECK(entries() == std::vector<std::string>{"hkeep"} && lock_free());
    g_rmid_fails = false;
    c.fresh();
    CHECK(exited(wait_status(spawn_stage(keep, HOOK_NONE, /*huge=*/true)), 0));
    CHECK(key_absent(dead));
    check_attach_matches(keep);
    CHECK(test_private_shm_destroy() == 0);
    // A stage that fails after creating its segment, and cannot remove it,
    // rolls back neither the stub that names it nor the entry.
    const std::string stuck = n.prefix("hstuck", /*copy=*/true);
    g_break_path = stuck + ".bwt.2bit.64";
    const uint64_t stuck_token = c.fresh();
    g_rmid_fails = true;
    CHECK(exited(wait_status(spawn_stage(stuck, HOOK_FIFO_INPUT, /*huge=*/true)), 1));
    g_rmid_fails = false;
    CHECK(!key_absent(stuck_token) && segment_exists(n.segments[2]));
    CHECK(read_header(n.segments[2]).reserved[1] == stuck_token);
    CHECK(entries() == std::vector<std::string>{"hstuck"});
    CHECK(test_private_shm_destroy() == 0);
    CHECK(key_absent(stuck_token) && !segment_exists(n.segments[2]));
    std::printf("ok h6 an unremovable 1 GB segment keeps its stub and entry\n");
}

// h7. Attach maps the segment only if it has the size the stub records and
//     holds the index that the stub's stage packed; `shm -l` and a stage judge
//     it the same way.
void check_huge_attach_validation() {
    Names n({"hval"});
    HugeCase c;
    g_huge_page = 16384;   // two pages, so the segment can also be too large
    const std::string prefix = n.prefix("hval");
    const uint64_t token = c.fresh();
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE, /*huge=*/true)), 0));
    const bwa_shm_header_t stub = read_header(n.segment);
    const int id = huge_segment(&stub);
    CHECK(id >= 0);
    CHECK(stub.reserved[2] == 2 * g_huge_page);
    // A stub that records more bytes than the segment has (mapping that many
    // would run past it), or fewer.
    // Listed and judged by a stage as attach judges it: unusable, and not
    // replaced, rather than reported as already staged.
    for (const uint64_t bytes : {stub.reserved[2] + g_huge_page, stub.reserved[2] - g_huge_page}) {
        set_reserved(n.segment, 2, bytes);
        CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
        CHECK(has(list_output(), "hval\t") && has(list_output(), "\tunusable\n"));
        c.fresh();
        const std::string err = stage_stderr(n, prefix, /*huge=*/true, 1);
        CHECK(has(err, "it is not the size its stub records") && !has(err, "already in shm"));
        CHECK(has(err, "bwa-mem3 shm -d removes it and its segment"));
        CHECK(read_header(n.segment).reserved[2] == bytes && huge_segment(&stub) == id);
        // Without a registry entry `shm -d` does not reach the stub, so the
        // stage says so and gives the removal by hand instead.
        unregister_entry("hval");
        c.fresh();
        const std::string unreg = stage_stderr(n, prefix, /*huge=*/true, 1);
        register_entry("hval", (int64_t)stub.total_size);
        CHECK(has(unreg, "it has no registry entry, so bwa-mem3 shm -d does not reach it"));
        CHECK(!has(unreg, "shm -d removes"));
        CHECK(has(unreg, ("remove it with `ipcrm -m " + std::to_string(id) + "`").c_str()));
        CHECK(read_header(n.segment).reserved[2] == bytes && huge_segment(&stub) == id);
    }
    set_reserved(n.segment, 2, stub.reserved[2]);
    check_attach_matches(prefix);
    // A segment whose index carries another stage's token, or is not complete.
    bwa_shm_header_t *h = (bwa_shm_header_t *)shmat(id, NULL, 0);
    CHECK(h != (void *)-1 && h->reserved[1] == token && h->magic == BWA_SHM_MAGIC);
    h->reserved[1] = token + 2;
    uint8_t *m = bwa_shm_attach(prefix.c_str(), NULL);
    const bool listed_unusable = has(list_output(), "\tunusable\n");
    h->reserved[1] = token;
    CHECK(m == NULL && listed_unusable);
    h->magic = 0;
    m = bwa_shm_attach(prefix.c_str(), NULL);
    const bool incomplete_unusable = has(list_output(), "\tunusable\n");
    h->magic = BWA_SHM_MAGIC;
    CHECK(m == NULL && incomplete_unusable);
    // An index header of another version or checkpoint layout than the stub's,
    // or declaring more bytes than the
    // segment holds, or fewer than the header itself.
    for (const int field : {0, 1, 2, 3}) {
        const uint32_t version = h->version;
        const uint16_t cp_layout = h->cp_layout;
        const uint64_t total = h->total_size;
        if (field == 0) h->version = BWA_SHM_VERSION + 1;
        else if (field == 3) h->cp_layout = BWA_SHM_CP_LAYOUT_COMPACT;
        else h->total_size = field == 1 ? stub.reserved[2] + 1 : 0;
        m = bwa_shm_attach(prefix.c_str(), NULL);
        const bool unusable = has(list_output(), "\tunusable\n");
        c.fresh();
        const std::string err = stage_stderr(n, prefix, /*huge=*/true, 1);
        h->version = version;
        h->cp_layout = cp_layout;
        h->total_size = total;
        CHECK(m == NULL && unusable);
        CHECK(has(err, "another version, or a checkpoint layout other than its stub's, or a size past the segment or shorter than"));
    }
    CHECK(shmdt(h) == 0);
    CHECK(m == NULL);
    check_attach_matches(prefix);
    // A complete stub that lost its registry entry is not replaced either.
    unregister_entry("hval");
    c.fresh();
    CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1), "exists without a registry entry"));
    CHECK(huge_segment(&stub) == id && entries().empty());
    register_entry("hval", (int64_t)stub.total_size);
    check_attach_matches(prefix);
    // A stub of another version is not attached and not replaced, and the
    // message names the version; `shm -d`, run while it still has that
    // version, removes it and its segment.
    set_version(n.segment, BWA_SHM_VERSION + 1);
    CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
    CHECK(has(list_output(), "\tunusable\n"));
    c.fresh();
    CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1),
              ("of version " + std::to_string(BWA_SHM_VERSION + 1)).c_str()));
    CHECK(huge_segment(&stub) == id);
    CHECK(test_private_shm_destroy() == 0);
    CHECK(!segment_exists(n.segment) && key_absent(token) && id_gone(id));
    std::printf("ok h7 attach checks the 1 GB segment's size and token\n");
}

// h8. /dev/shm needs room for a 1 GB stage's stub only, and a 1 GB stage in
//     progress reserves nothing there for the stages beside it.
void check_huge_preflight() {
    Names n({"hfull", "hstub", "hposix"});
    HugeCase c;
    const std::string prefix = n.prefix("hfull"), posix = n.prefix("hposix");
    g_fake_free_bytes = (long long)sizeof(bwa_shm_header_t) - 1;
    c.fresh();
    CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1), "no room for the 64-byte stub"));
    CHECK(entries().empty() && !segment_exists(n.segment) && key_absent(g_token));
    CHECK(lock_free());
    g_fake_free_bytes = (long long)sizeof(bwa_shm_header_t);
    c.fresh();
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE, /*huge=*/true)), 0));
    CHECK(test_private_shm_destroy() == 0);
    uint8_t *disk = NULL;
    uint64_t need = 0;
    CHECK(bwa_shm_pack_from_disk(posix.c_str(), &disk, &need) == 0);
    free(disk);
    make_stub(n.segments[1], 0, (uint64_t)getpid(), c.fresh(), 65536);   // a live stager's
    register_entry("hstub", (int64_t)need);
    g_fake_free_bytes = (long long)need;
    CHECK(exited(wait_status(spawn_stage(posix, HOOK_NONE)), 0));
    g_fake_free_bytes = -1;
    CHECK(test_private_shm_destroy() == 0);
    std::printf("ok h8 /dev/shm preflight counts only the stub of a 1 GB stage\n");
}

// h8b. Every segment takes whole tmpfs pages: a stub is refused when the only
//      free page is the one another stage in progress still needs for the
//      partial last page of its index.
void check_huge_preflight_last_page() {
    Names n({"hlast", "hpart", "hpart2"});
    HugeCase c;
    const std::string prefix = n.prefix("hlast");
    const unsigned long unit = 4096;
    // A live ordinary stage, 64 bytes into a page it has not yet written.
    const auto in_progress = [&](int i, const char *name) {
        make_segment(n.segments[i], sizeof(bwa_shm_header_t), 0, (uint64_t)getpid(), 9);
        const int fd = shm_open(n.segments[i].c_str(), O_RDONLY, 0);
        CHECK(fd >= 0);
        struct stat st;
        CHECK(fstat(fd, &st) == 0);
        close(fd);
        const uint64_t allocated = st.st_blocks > 0 ? (uint64_t)st.st_blocks * 512u : 0;
        CHECK(allocated % unit == 0);
        register_entry(name, (int64_t)(allocated + 64));
    };
    in_progress(1, "hpart");
    g_fake_frsize = unit;
    g_fake_free_bytes = (long long)unit;
    c.fresh();
    CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1), "no room for the 64-byte stub"));
    CHECK(entries() == std::vector<std::string>{"hpart"});
    CHECK(!segment_exists(n.segments[0]) && key_absent(g_token));
    // Two such stages need a page each: with two free pages none is left for
    // the stub, though their unwritten bytes alone would leave nearly two.
    in_progress(2, "hpart2");
    g_fake_free_bytes = 2 * (long long)unit;
    c.fresh();
    CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1), "no room for the 64-byte stub"));
    CHECK(!segment_exists(n.segments[0]) && key_absent(g_token));
    g_fake_free_bytes = 3 * (long long)unit;
    c.fresh();
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE, /*huge=*/true)), 0));
    CHECK(read_header(n.segments[0]).magic == BWA_SHM_HUGE_MAGIC);
    g_fake_free_bytes = -1;
    CHECK(test_private_shm_destroy() == 0);
    std::printf("ok h8b /dev/shm preflight counts whole pages\n");
}

// h10. A stage whose System V segment could not be created rolls back only its
//      own stub and entry. Here one process stages two indexes of one size
//      that draw the same key: the second stage's shmget fails, and the first
//      index's segment, which the second stub's PID and size also match, stays.
void check_huge_rollback_same_key() {
    Names n({"hdup1", "hdup2"});
    HugeCase c;
    const std::string first = n.prefix("hdup1"), second = n.prefix("hdup2");
    const uint64_t token = c.fresh();
    const std::string path = n.dir.file("stderr");
    fflush(NULL);
    const pid_t pid = fork();
    CHECK(pid >= 0);
    if (pid == 0) {
        alarm(20);
        if (freopen(path.c_str(), "w", stderr) == NULL) _exit(94);
        const int a = test_private_shm_stage(first.c_str(), false, -1, 1, true);
        const int b = test_private_shm_stage(second.c_str(), false, -1, 1, true);
        fflush(NULL);
        _exit(a == 0 && b != 0 ? 0 : 1);
    }
    CHECK(exited(wait_status(pid), 0));
    CHECK(has(slurp(path), "another segment already has this stage's System V key"));
    CHECK(!key_absent(token));
    CHECK(entries() == std::vector<std::string>{"hdup1"});
    CHECK(segment_exists(n.segments[0]) && !segment_exists(n.segments[1]));
    check_attach_matches(first);
    CHECK(test_private_shm_destroy() == 0);
    CHECK(key_absent(token) && !segment_exists(n.segments[0]));
    std::printf("ok h10 a stage that could not create its segment removes no other\n");
}

// h11. `shm -d` that could not take the stager lock keeps the stub of a live
//      1 GB stager that has not recorded its segment (it may still create it),
//      or of one whose life cannot be checked (another PID namespace), and
//      leaves that lock in place, so a second `shm -d` cannot take a new one
//      and remove the stub. Without the lock it removes the segments it can
//      but leaves their entries (a live stager may be rewriting the registry);
//      it removes the stub once that stager is known dead.
void check_huge_destroy_unlocked() {
    Names n({"hlive", "hgone"});
    HugeCase c;
    make_stub(n.segment, 0, (uint64_t)getpid(), c.fresh(), 65536);
    register_entry("hlive", 4096);
    make_segment(n.segments[1], sizeof(bwa_shm_header_t), BWA_SHM_MAGIC, 0, 0);
    register_entry("hgone", 64);
    sem_t *lock = sem_open(private_lock, 0);   // a stager holds the lock
    CHECK(lock != SEM_FAILED);
    CHECK(sem_wait(lock) == 0);
    g_destroy_wait_ms = 100;
    const auto kept = [&]() {
        return segment_exists(n.segment) &&
               entries() == std::vector<std::string>{"hlive", "hgone"};
    };
    int rc[3];
    bool after[3], lock_left = false;
    rc[0] = test_private_shm_destroy();
    after[0] = kept() && !segment_exists(n.segments[1]);   // removed, entry left
    lock_left = lock_exists();
    const bool missing = has(list_output(), "hgone\t64\tmissing\n");
    rc[1] = test_private_shm_destroy();   // a second one, the lock still held
    after[1] = kept();
    // Its PID dead here, but the stager was in another PID namespace, where
    // that PID may be a live stager: still kept.
    set_reserved(n.segment, 0, dead_pid());
    set_reserved(n.segment, 4, ipc_namespace() | (pid_namespace() + 1) << 32);
    rc[2] = test_private_shm_destroy();
    after[2] = kept();
    // Dead, seen from its own PID namespace: removed, and the lock its dead
    // holder left is unlinked.
    set_reserved(n.segment, 4, stub_namespaces());
    const int rc_dead = test_private_shm_destroy();
    sem_post(lock);
    sem_close(lock);
    for (int i = 0; i < 3; ++i) CHECK(rc[i] != 0 && after[i]);
    CHECK(lock_left && missing);
    CHECK(rc_dead == 0 && !segment_exists(n.segment) && !lock_exists());
    CHECK(shm_open(private_control, O_RDONLY, 0) < 0 && errno == ENOENT);
    std::printf("ok h11 destroy without the lock keeps a live 1 GB stager's stub and lock\n");
}

// h12. A segment whose header cannot be read may be a 1 GB stub, so `shm -d`
//      keeps it and its entry rather than unlinking it blind; so does one whose
//      unlink fails. (Root reads every segment.)
void check_unreadable_header() {
    Names n({"hidden"});
    HugeCase c;
    if (geteuid() == 0) {
        std::printf("SKIP: h12 unreadable header (running as root)\n");
    } else {
        const int fd = shm_open(n.segment.c_str(), O_CREAT | O_EXCL | O_RDWR, 0);
        CHECK(fd >= 0);
        CHECK(ftruncate(fd, (off_t)sizeof(bwa_shm_header_t)) == 0);
        close(fd);
        register_entry("hidden", 4096);
        CHECK(test_private_shm_destroy() != 0);
        CHECK(entries() == std::vector<std::string>{"hidden"});
        CHECK(shm_unlink(n.segment.c_str()) == 0);   // it was still there
        CHECK(test_private_shm_destroy() == 0);
    }
    // An unlink that fails (other than for a segment already gone) keeps the
    // entry too, so the next `shm -d` retries it.
    make_segment(n.segment, sizeof(bwa_shm_header_t), BWA_SHM_MAGIC, 0, 0);
    register_entry("hidden", 64);
    g_unlink_fails = true;
    const int rc = test_private_shm_destroy();
    g_unlink_fails = false;
    CHECK(rc != 0 && segment_exists(n.segment));
    CHECK(entries() == std::vector<std::string>{"hidden"});
    CHECK(test_private_shm_destroy() == 0 && !segment_exists(n.segment));
    std::printf("ok h12 destroy keeps a segment whose header cannot be read or unlinked\n");
}

// Run `bwa-mem3 shm <args>` (main_shm) in a child; returns its exit status and
// sets *err to what it wrote to stderr (and *out, if given, to its stdout).
int run_shm(const Names &n, const std::vector<std::string> &args, std::string *err,
            std::string *out = NULL) {
    const std::string path = n.dir.file("stderr"), out_path = n.dir.file("stdout");
    fflush(NULL);
    const pid_t pid = fork();
    CHECK(pid >= 0);
    if (pid == 0) {
        alarm(20);
        if (freopen(path.c_str(), "w", stderr) == NULL) _exit(94);
        if (out != NULL && freopen(out_path.c_str(), "w", stdout) == NULL) _exit(94);
        std::vector<char *> argv = {(char *)"shm"};
        for (const std::string &a : args) argv.push_back((char *)a.c_str());
        argv.push_back(NULL);
        // exit, as bwa-mem3 does: a completed 1 GB stage must survive the
        // handler that removes the segment of a stage that exits mid-pack.
        exit(main_shm((int)argv.size() - 1, argv.data()));
    }
    const int status = wait_status(pid);
    CHECK(WIFEXITED(status));
    *err = slurp(path);
    if (out != NULL) *out = slurp(out_path);
    return WEXITSTATUS(status);
}

// h9. The command line: --huge-pages reaches the stage, and is rejected with
//     -l and -d.
void check_huge_cli() {
    Names n({"hcli"});
    HugeCase c;
    const std::string prefix = n.prefix("hcli");
    std::string err;
    for (const char *flag : {"-l", "-d"}) {
        CHECK(run_shm(n, {"--huge-pages", flag}, &err) == 1);
        CHECK(has(err, "--huge-pages cannot be combined with -l or -d"));
    }
    const uint64_t token = c.fresh();
    CHECK(run_shm(n, {"--huge-pages", prefix}, &err) == 0);
    CHECK(has(err, "x 1 GB pages (System V segment id ") && has(err, ", key 0x"));
    CHECK(read_header(n.segment).magic == BWA_SHM_HUGE_MAGIC && !key_absent(token));
    CHECK(run_shm(n, {"-d"}, &err) == 0);
    CHECK(key_absent(token) && !segment_exists(n.segment));
    CHECK(run_shm(n, {prefix}, &err) == 0);
    CHECK(read_header(n.segment).magic == BWA_SHM_MAGIC);
    CHECK(run_shm(n, {"-d"}, &err) == 0);
    std::printf("ok h9 shm --huge-pages on the command line\n");
}

// Create segment `name` of 4096 bytes that starts with `words`, and register it as `entry`.
void make_raw_segment(const std::string &name, const char *entry, const uint64_t (&words)[8]) {
    const int fd = shm_open(name.c_str(), O_CREAT | O_EXCL | O_RDWR, 0600);
    CHECK(fd >= 0 && ftruncate(fd, 4096) == 0);
    void *m = mmap(NULL, 4096, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    close(fd);
    CHECK(m != MAP_FAILED);
    memcpy(m, words, sizeof words);
    munmap(m, 4096);
    register_entry(entry, 4096);
}

// The whole registry `name`, byte for byte.
std::string registry_bytes(const char *name) {
    const int fd = shm_open(name, O_RDONLY, 0);
    CHECK(fd >= 0);
    void *m = mmap(NULL, BWA_SHM_CTL_SIZE, PROT_READ, MAP_SHARED, fd, 0);
    close(fd);
    CHECK(m != MAP_FAILED);
    const std::string bytes((const char *)m, BWA_SHM_CTL_SIZE);
    munmap(m, BWA_SHM_CTL_SIZE);
    return bytes;
}

bool legacy_lock_exists() {
    sem_t *s = sem_open(private_legacy_lock, 0);
    if (s == SEM_FAILED) return false;
    sem_close(s);
    return true;
}

// Exchange this case's names with its old ones, to stage as an older release.
void swap_names() {
    std::swap(private_control, private_legacy_control);
    std::swap(private_lock, private_legacy_lock);
    std::swap(private_index, private_legacy_index);
}

// `what` is in `text` exactly once.
bool has_once(const std::string &text, const std::string &what) {
    return has(text, what.c_str()) && text.find(what) == text.rfind(what);
}

// Replace shared-memory object `name` by one that its owner cannot open either.
void make_unreadable(const char *name) {
    CHECK(shm_unlink(name) == 0 || errno == ENOENT);
    const int fd = shm_open(name, O_CREAT | O_EXCL | O_RDWR, 0);
    CHECK(fd >= 0 && ftruncate(fd, BWA_SHM_CTL_SIZE) == 0);
    close(fd);
}

const char *const kFreeAdvice = "run that older release's `bwa-mem3 shm -d` (it also drops every "
                                "index upstream bwa has staged) or reboot";

// 9b. What an older release staged under the old names (upstream bwa's), its
//     header of the version that release wrote, is only reported: a load and a
//     stage of that basename each say in one line that it is not attached,
//     `shm -l` lists it as `old-name` (also when its stage was killed or still
//     runs), and `shm -d` says in one line that it stays and exits 0. No old
//     segment, no byte of the old registry and not the old lock is touched. bwa's
//     own segments, finished, half copied or still empty, are not taken for ours,
//     and a segment or registry that cannot be read is warned of once.
void check_legacy_names() {
    Names n({"cur", "old"});
    const std::string cur = n.prefix("cur"), old = n.prefix("old"), dead = n.prefix("dead"),
                      live = n.prefix("live"), bwa = n.prefix("bwa"), hidden = n.prefix("hidden");
    auto legacy_seg = [](const char *base) { return std::string(private_legacy_index) + base; };
    const std::vector<const char *> legacy = {"old", "dead", "live", "stub", "bwa", "torn", "zero",
                                              "hidden"};
    for (const char *base : legacy)
        n.segments.push_back(legacy_seg(base));   // unlinked by ~Names if a check fails
    const bool root = geteuid() == 0;   // root reads every segment
    swap_names();   // stage as an older release, beside upstream bwa's indices
    CHECK(!has(stage_stderr(n, old, /*huge=*/false, 0), "[E::"));
    set_version(n.segments[2], 2);   // what v0.12.0 to v0.18.0 wrote
    const pid_t killed = spawn_stage(dead, HOOK_SIGKILL);
    const int status = wait_status(killed);
    CHECK(WIFSIGNALED(status) && WTERMSIG(status) == SIGKILL);
    PausedStager running(live);
    // The stub of a v0.19.0 (version 4) 1 GB stage killed before it created its
    // segment (token 7).
    make_raw_segment(n.segments[5], "stub", {0, 4, 1000, (uint64_t)killed, 7, 1u << 30, 0, 0});
    // bwa's segments start with its bwt_t: primary, L2[0..4], seq_len, bwt_size.
    // The torn one holds all but the first 16 bytes, its L2[2] a dead PID and
    // L2[3] a token, as a stage's header would.
    make_raw_segment(n.segments[6], "bwa", {4000, 0, 2000, 4000, 6000, 8000, 8000, 700});
    make_raw_segment(n.segments[7], "torn", {0, 0, 2000, (uint64_t)killed, 6001, 8000, 8000, 700});
    make_raw_segment(n.segments[8], "zero", {0, 0, 0, 0, 0, 0, 0, 0});
    if (root) {
        std::printf("SKIP: 9b unreadable old segment and registry (running as root)\n");
    } else {
        make_unreadable(n.segments[9].c_str());
        register_entry("hidden", 4096);
    }
    swap_names();
    const std::string registry = registry_bytes(private_legacy_control);

    // A load, and a stage, of a basename staged only under the old names. Neither
    // mentions the other old names, so not the unreadable one either.
    const std::string only = "'old' is staged in shared memory only under the names older bwa-mem3 "
                             "releases used";
    std::string err = compact_load_stderr(n, old), out;
    CHECK(has_once(err, "[W::bwa_shm_attach] " + only) && has_once(err, kFreeAdvice));
    CHECK(!has(err, "cannot read"));
    CHECK(!has(compact_load_stderr(n, cur), "older bwa-mem3"));
    CHECK(!has(compact_load_stderr(n, bwa), "older bwa-mem3"));   // upstream bwa's
    CHECK(!has(stage_stderr(n, cur, /*huge=*/false, 0), "older bwa-mem3"));
    err = stage_stderr(n, old, /*huge=*/false, 0);
    CHECK(has_once(err, "] " + only) && has_once(err, kFreeAdvice));
    const char *const unreadable = "cannot read what is staged as 'hidden' in ";
    const char *const unknown = "it may be upstream bwa's or an older bwa-mem3 release's";
    if (!root) {
        err = compact_load_stderr(n, hidden);
        CHECK(has_once(err, unreadable) && has(err, unknown) && !has(err, "only under the names"));
    }
    // Staged under the new names too: attached, with nothing to say.
    CHECK(!has(stage_stderr(n, old, /*huge=*/false, 0), "older bwa-mem3"));
    check_attach_matches(old);

    const std::string size = std::to_string(read_header(n.segment).total_size);
    CHECK(run_shm(n, {"-l"}, &err, &out) == 0);
    CHECK(out == "cur\t" + size + "\nold\t" + size + "\nold\t" + size + "\told-name\ndead\t" +
                 size + "\told-name\nlive\t" + size + "\told-name\nstub\t4096\told-name\n");
    CHECK(root || (has_once(err, unreadable) && has(err, unknown)));

    // The second time with nothing left under this release's names.
    for (int i = 0; i < 2; ++i) {
        CHECK(run_shm(n, {"-d"}, &err) == 0);
        CHECK(has_once(err, "still in shared memory: 4 staged by an older bwa-mem3 release") &&
              has_once(err, kFreeAdvice));
        CHECK(root || (has_once(err, unreadable) && has(err, unknown)));
        CHECK(!segment_exists(n.segments[0]) && !segment_exists(n.segments[1]));
        for (const char *base : legacy) {
            const int fd = shm_open(legacy_seg(base).c_str(), O_RDONLY, 0);
            CHECK(fd >= 0 || (std::strcmp(base, "hidden") == 0 && errno == (root ? ENOENT : EACCES)));
            if (fd >= 0) close(fd);
        }
        CHECK(registry_bytes(private_legacy_control) == registry && legacy_lock_exists());
    }
    CHECK(exited(running.finish(), 0));   // the older release's stage finishes

    if (!root) {
        // This release's registry cannot be read, so whether 'old' is staged
        // only under the old names is not known, and not said.
        make_unreadable(private_control);
        CHECK(!has(compact_load_stderr(n, old), "only under the names"));
        CHECK(shm_unlink(private_control) == 0);

        // The old registry cannot be read: one warning, and no error.
        make_unreadable(private_legacy_control);
        const std::string warning = std::string("cannot read ") + private_legacy_control + " (";
        CHECK(run_shm(n, {"-l"}, &err, &out) == 0 && out.empty() && has_once(err, warning));
        CHECK(run_shm(n, {"-d"}, &err) == 0 && has_once(err, warning) && !has(err, "still in"));
        CHECK(has_once(compact_load_stderr(n, old), warning));
    }
    CHECK(shm_unlink(private_legacy_control) == 0);   // no old registry: nothing to say
    CHECK(run_shm(n, {"-l"}, &err, &out) == 0 && out.empty() && !has(err, "older bwa-mem3"));
    CHECK(run_shm(n, {"-d"}, &err) == 0 && !has(err, "older bwa-mem3"));
    std::printf("ok 9b an older release's stages under upstream bwa's names are listed and warned "
                "of; they, bwa's segments, the registry and its lock are left alone\n");
}

// The System V segment id that the stub `name` records (CHECKs it does).
int segment_id(const std::string &name) {
    const bwa_shm_header_t stub = read_header(name);
    CHECK(is_huge_stub(&stub) && stub.reserved[3] != 0);
    return (int)(stub.reserved[3] - 1);
}

// h17. A finished 1 GB stage of an older release (v0.19.0: version 4) is listed
//      as `old-name`; `shm -d` leaves its stub and its System V segment, and
//      exits 0.
void check_legacy_huge() {
    Names n({"cur"});
    HugeCase c;
    const std::string big = n.prefix("big"), stub = std::string(private_legacy_index) + "big";
    n.segments.push_back(stub);
    c.fresh();
    swap_names();
    const int status = wait_status(spawn_stage(big, HOOK_NONE, /*huge=*/true));
    swap_names();
    CHECK(exited(status, 0));
    const int id = segment_id(stub);
    set_version(stub, 4);
    std::string err, out;
    CHECK(run_shm(n, {"-l"}, &err, &out) == 0);
    CHECK(out == "big\t" + std::to_string(read_header(stub).total_size) + "\told-name\n");
    CHECK(run_shm(n, {"-d"}, &err) == 0);
    CHECK(has_once(err, "still in shared memory: 1 staged by an older bwa-mem3 release"));
    CHECK(segment_exists(stub) && !id_gone(id));
    std::printf("ok h17 an older release's 1 GB stage is listed and left alone\n");
}

// h15. A 1 GB stub of this segment version whose checkpoint layout this
//      release does not know (a later release's) is not attached, is listed
//      unusable and is not replaced by a stage, which names the layout,
//      whether its System V segment is there or gone (not reclaimed as a dead
//      stage); `shm -d` removes the stub and the segment.
void check_huge_unknown_layout() {
    Names n({"hunk"});
    HugeCase c;
    const std::string prefix = n.prefix("hunk");
    const uint64_t token = c.fresh();
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE, /*huge=*/true)), 0));
    const bwa_shm_header_t stub = read_header(n.segment);
    const int id = huge_segment(&stub);
    CHECK(id >= 0 && stub.cp_layout == BWA_SHM_CP_LAYOUT_DEFAULT);
    const uint16_t unknown = BWA_SHM_CP_LAYOUT_LOWMEM + 1;
    const std::string named = "of version " + std::to_string(BWA_SHM_VERSION) +
                              " (checkpoint layout " + std::to_string(unknown);
    set_cp_layout(n.segment, unknown);
    {
        bwa_tests::StderrCapture cap;
        CHECK(bwa_shm_attach(prefix.c_str(), NULL) == NULL);
        CHECK(has(cap.text(), ("unsupported 1 GB stub version " + std::to_string(BWA_SHM_VERSION) +
                               " (checkpoint layout " + std::to_string(unknown) + ")").c_str()));
    }
    CHECK(has(list_output(), "hunk\t") && has(list_output(), "\tunusable\n"));
    c.fresh();
    CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1), named.c_str()));
    CHECK(read_header(n.segment).cp_layout == unknown && huge_segment(&stub) == id);
    CHECK(test_private_shm_destroy() == 0);
    CHECK(!segment_exists(n.segment) && key_absent(token) && id_gone(id));
    // Its segment gone: still not this release's to reclaim.
    const uint64_t again = c.fresh();
    CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE, /*huge=*/true)), 0));
    const int id2 = segment_id(n.segment);
    set_cp_layout(n.segment, unknown);
    CHECK(shmctl(id2, IPC_RMID, NULL) == 0 && id_gone(id2));
    CHECK(has(list_output(), "\tunusable\n"));
    c.fresh();
    CHECK(has(stage_stderr(n, prefix, /*huge=*/true, 1), named.c_str()));
    CHECK(read_header(n.segment).magic == BWA_SHM_HUGE_MAGIC &&
          read_header(n.segment).cp_layout == unknown);
    CHECK(test_private_shm_destroy() == 0);
    CHECK(!segment_exists(n.segment) && key_absent(again));
    std::printf("ok h15 a 1 GB stub of an unknown checkpoint layout is refused and kept; "
                "shm -d removes it\n");
}

// h13. The teardown of a 1 GB case removes only the segments it recorded a
//      child of this test creating: not one that merely holds a case's key,
//      even one made by a child of this test that the teardown did not see.
void check_teardown_by_id() {
    uint64_t token = 0;
    int other = -1;
    {
        Names n({"htear"});
        HugeCase c;
        token = c.fresh();
        fflush(NULL);
        const pid_t pid = fork();   // reaped directly, so not recorded
        CHECK(pid >= 0);
        if (pid == 0) _exit(shmget(huge_key(token), 65536, IPC_CREAT | IPC_EXCL | 0600) >= 0 ? 0 : 1);
        int status = 0;
        CHECK(waitpid(pid, &status, 0) == pid && exited(status, 0));
        other = shmget(huge_key(token), 0, 0);
        CHECK(other >= 0);
    }
    struct Remove { int id; ~Remove() { shmctl(id, IPC_RMID, NULL); } } remove{other};
    CHECK(!key_absent(token) && !id_gone(other));
    std::printf("ok h13 a 1 GB case's teardown removes only the segments it recorded\n");
}

// Write `prefix`.tsa16, the text-sampled SA a --low-memory stage reads, as
// `bwa-mem3 tsa16` does (in a child: the load may print and exits on error).
void write_tsa16(const std::string &prefix) {
    fflush(NULL);
    const pid_t pid = fork();
    CHECK(pid >= 0);
    if (pid == 0) {
        alarm(20);
        if (freopen("/dev/null", "w", stderr) == NULL) _exit(94);
        char path[PATH_MAX];
        if (!FMI_search::tsa_path(path, sizeof path, prefix.c_str())) _exit(95);
        FMI_search fmi(prefix.c_str());
        fmi.set_low_memory(false);
        fmi.set_compact_occ(true);
        fmi.set_paired_counts(true);
        fmi.load_index(/*load_pac=*/false, /*n_threads=*/1, /*build_seed_jump=*/false);
        _exit(fmi.tsa_build(1) >= 0 && fmi.tsa_write(path) == 0 ? 0 : 1);
    }
    CHECK(exited(wait_status(pid), 0));
}

// The section table entry of `kind` in the packed index at `buf`.
bwa_shm_section_t *section_entry(uint8_t *buf, uint32_t kind) {
    const bwa_shm_header_t *h = (const bwa_shm_header_t *)buf;
    bwa_shm_section_t *t = (bwa_shm_section_t *)(buf + sizeof(bwa_shm_header_t));
    for (uint32_t i = 0; i < h->n_sections; ++i)
        if (t[i].kind == kind) return &t[i];
    return NULL;
}

// The three checkpoint layouts a stage can pack: name, flags, checkpoint layout, the
// FM-index sections its load reads, and the `shm -l` column it is listed with.
struct LayoutCase {
    const char *name;
    bool compact, low_memory;
    uint16_t cp_layout;
    std::vector<uint32_t> fmi_sections;
    const char *listed;
};
const std::vector<LayoutCase> &layout_cases() {
    static const std::vector<LayoutCase> cases = {
        {"default", false, false, BWA_SHM_CP_LAYOUT_DEFAULT,
         {BWA_SHM_SEC_FMI_CP_OCC, BWA_SHM_SEC_FMI_SA_MS, BWA_SHM_SEC_FMI_SA_LS}, ""},
        {"compact", true, false, BWA_SHM_CP_LAYOUT_COMPACT,
         {BWA_SHM_SEC_FMI_CP_PLANES, BWA_SHM_SEC_FMI_CP_BASE, BWA_SHM_SEC_FMI_CP_LAYOUT,
          BWA_SHM_SEC_FMI_SA_MS, BWA_SHM_SEC_FMI_SA_LS}, "\tcompact"},
        {"low-memory", true, true, BWA_SHM_CP_LAYOUT_LOWMEM,
         {BWA_SHM_SEC_FMI_CP_PLANES, BWA_SHM_SEC_FMI_CP_BASE, BWA_SHM_SEC_FMI_CP_LAYOUT,
          BWA_SHM_SEC_FMI_TSA_RANK, BWA_SHM_SEC_FMI_TSA_VAL, BWA_SHM_SEC_FMI_TSA_META},
         "\tcompact\ttsa16"},
    };
    return cases;
}

// Whether FMI_search::load_index_from_shm takes the packed index at `buf`
// (`len` bytes) in the checkpoint layout its header names. Runs in a child,
// since the load exits on a section it rejects; that exit is the "no".
bool load_takes(uint8_t *buf, uint64_t len) {
    fflush(NULL);
    const pid_t pid = fork();
    CHECK(pid >= 0);
    if (pid == 0) {
        alarm(20);
        if (freopen("/dev/null", "w", stderr) == NULL) _exit(94);
        const unsigned layout = bwa_shm_segment_layout(buf);
        FMI_search *fmi = new FMI_search("");   // never destroyed: it would unmap `buf`
        if (layout == BWA_SHM_CP_LAYOUT_LOWMEM) fmi->set_low_memory(true);
        else if (layout == BWA_SHM_CP_LAYOUT_COMPACT) fmi->set_compact_occ(true);
        fmi->load_index_from_shm(buf, (size_t)len, (size_t)len, /*quiet=*/true);
        _exit(0);
    }
    const int status = wait_status(pid);
    CHECK(exited(status, 0) || exited(status, EXIT_FAILURE));
    return exited(status, 0);
}

// 13a2. A 1 GB index with a hole a BNS load refuses (bns_ambs_ok) fails the section
//       checks. The index of 13b has no hole, so this one is built here.
void check_staged_hole() {
    bwa_tests::TempIndex index({{"h", std::string(20, 'A') + std::string(5, 'N') + std::string(35, 'C')}});
    uint64_t len = 0;
    uint8_t *buf = NULL;
    CHECK(bwa_shm_pack_from_disk(index.prefix().c_str(), &buf, &len) == 0);
    struct Free { uint8_t *p; ~Free() { free(p); } } release{buf};
    CHECK(index_sections_ok(buf));
    const bwa_shm_section_t *ambs = section_entry(buf, BWA_SHM_SEC_BNS_AMBS);
    CHECK(ambs != NULL && ambs->size == sizeof(bntamb1_t));
    ((bntamb1_t *)(buf + ambs->offset))->offset = 58;
    CHECK(!index_sections_ok(buf));
}

// 13b. The section checks that attach (and `shm -l`, and a stage) apply to a
//      1 GB index know every checkpoint layout: each packed layout passes,
//      and fails when its header names another layout or an unknown version,
//      when an FM-index section its load reads is missing, mis-sized or
//      misaligned (FMI_CP_PLANES on 32 bytes, the low-memory layout's on 64;
//      FMI_TSA_RANK and FMI_TSA_VAL on 4), or holds a value the load rejects
//      (FMI_CP_LAYOUT's span size or wide flag, wide counts in the low-memory
//      layout, a least sampled value in FMI_TSA_META outside [0, ref_len), a
//      sentinel row the text-sampled SA does not mark with value 0), or
//      when its FM-index rows are not 2 * l_pac + 1 of its BNS reference, or
//      its contigs do not tile that reference.
//      The low-memory layout's SA_MS and SA_LS are not read. Every verdict but
//      the version's (an attach check), the TSA alignment's (the load reads
//      those sections as they lie) and the BNS length's is also the shm load's
//      own (load_takes): fmi_sections_ok writes the load's rules out again, and
//      this keeps the two copies in step. The BNS length is checked against the
//      probe only: load_index_from_shm restores no BNS, and the full load's
//      check of it (fmi_bwt_matches_ann, after the BNS restore in load_index)
//      is not run here. Runs on packed buffers, so no System V segment or huge
//      page pool is needed.
void check_layout_sections() {
    Names n({"lsec"});
    const std::string prefix = n.prefix("lsec");
    write_tsa16(prefix);
    for (const LayoutCase &lc : layout_cases()) {
        uint64_t len = 0;
        uint8_t *buf = NULL;
        CHECK(bwa_shm_pack_from_disk(prefix.c_str(), &buf, &len, lc.compact, lc.low_memory) == 0);
        struct Free { uint8_t *p; ~Free() { free(p); } } release{buf};
        // The verdict of the probe, and (`load_too`) of the load, on `buf` as it is now.
        const auto expect = [&](bool ok, bool load_too = true) {
            CHECK(index_sections_ok(buf) == ok);
            CHECK(!load_too || load_takes(buf, len) == ok);
        };
        bwa_shm_header_t *h = (bwa_shm_header_t *)buf;
        CHECK(h->version == BWA_SHM_VERSION && h->cp_layout == lc.cp_layout && shm_header_known(h));
        expect(true);
        if (lc.low_memory) {
            // The stager converts the checkpoints with its own pair_mid
            // (FMI_search::cp_layout_pair_mid), the disk load with its cp_pair: the staged
            // FMI_CP_PLANES must be byte for byte what a --low-memory disk load holds (each
            // pair's middle counts and planes, and the text-sampled SA's marks).
            bwa_tests::QuietStderr q;
            FMI_search disk(prefix.c_str());
            disk.set_low_memory(true);
            disk.load_index(/*load_pac=*/false, /*n_threads=*/1, /*build_seed_jump=*/false);
            const bwa_shm_section_t *planes = section_entry(buf, BWA_SHM_SEC_FMI_CP_PLANES);
            CHECK(planes != NULL);
            if (planes != NULL) {
                CHECK((int64_t)planes->size == disk.cp_occ_size_bytes());
                CHECK(planes->size > 0 && (int64_t)planes->size == disk.cp_occ_size_bytes() &&
                      std::memcmp(buf + planes->offset, disk.cp_occ_data(), (size_t)planes->size) == 0);
            }
        }
        {   // FM-index rows that do not match the BNS reference length (2 * l_pac + 1):
            // the attach would exit. Only this check refuses l_pac one above or below;
            // an l_pac past the largest reference length is also refused by the
            // packed-reference size check that follows it
            const uint64_t at = section_entry(buf, BWA_SHM_SEC_BNS_STRUCT)->offset +
                                offsetof(bntseq_t, l_pac);
            int64_t l_pac = 0;
            std::memcpy(&l_pac, buf + at, sizeof l_pac);
            // The last contig changes with it, so that the contigs still tile the reference.
            const bwa_shm_section_t *anns = section_entry(buf, BWA_SHM_SEC_BNS_ANNS);
            CHECK(anns != NULL && anns->size >= sizeof(bntann1_t));
            const uint64_t last_at = anns->offset + anns->size - sizeof(bntann1_t);
            bntann1_t last;
            std::memcpy(&last, buf + last_at, sizeof last);
            for (const int64_t bad : {l_pac + 1, l_pac - 1, (int64_t)0x7fffffffffLL}) {
                bntann1_t resized = last;
                resized.len = (int32_t)std::min<int64_t>(last.len + (bad - l_pac), INT32_MAX);
                std::memcpy(buf + last_at, &resized, sizeof resized);
                std::memcpy(buf + at, &bad, sizeof bad);
                CHECK(!index_sections_ok(buf));
            }
            std::memcpy(buf + last_at, &last, sizeof last);
            std::memcpy(buf + at, &l_pac, sizeof l_pac);
            expect(true);
        }
        {   // A contig table a BNS load refuses (bns_anns_ok): the first contig must
            // start at 0 and none has a negative length. As for the BNS length, the
            // load's own check is not run here (test/unit/test_shm_contig_table.cpp).
            const bwa_shm_section_t *anns = section_entry(buf, BWA_SHM_SEC_BNS_ANNS);
            CHECK(anns != NULL && anns->size >= sizeof(bntann1_t));
            bntann1_t was, bad;
            std::memcpy(&was, buf + anns->offset, sizeof was);
            for (const bool offset : {true, false}) {
                bad = was;
                if (offset) bad.offset = 10;
                else bad.len = -bad.len;
                std::memcpy(buf + anns->offset, &bad, sizeof bad);
                CHECK(!index_sections_ok(buf));
            }
            std::memcpy(buf + anns->offset, &was, sizeof was);
            expect(true);
        }
        // A checkpoint layout is independent of the common segment version.
        for (const uint16_t other : {BWA_SHM_CP_LAYOUT_DEFAULT, BWA_SHM_CP_LAYOUT_COMPACT,
                                     BWA_SHM_CP_LAYOUT_LOWMEM, BWA_SHM_CP_LAYOUT_LOWMEM + 1}) {
            if (other == lc.cp_layout) continue;
            h->cp_layout = other;
            expect(false);
            h->cp_layout = lc.cp_layout;
        }
        const uint32_t version = h->version;
        for (const uint32_t bad : {0u, BWA_SHM_VERSION - 1, BWA_SHM_VERSION + 1}) {
            h->version = bad;
            CHECK(!shm_header_known(h));
            expect(false, /*load_too=*/false);
        }
        h->version = version;
        for (const uint32_t kind : lc.fmi_sections) {
            bwa_shm_section_t *e = section_entry(buf, kind);
            CHECK(e != NULL);
            const uint64_t size = e->size;
            if (size > 0) {   // one byte short
                e->size = size - 1;
                expect(false);
            }
            e->size = size + 8;   // one word long
            expect(false);
            e->size = size;
            e->kind = 0xfffffffeu;   // missing
            expect(false);
            e->kind = kind;
        }
        expect(true);
        uint64_t soff = 0, ssize = 0;
        CHECK(bwa_shm_section_find(buf, BWA_SHM_SEC_FMI_SCALARS, &soff, &ssize) == 0);
        int64_t ref_len = 0;
        std::memcpy(&ref_len, buf + soff, sizeof ref_len);
        if (lc.compact) {
            bwa_shm_section_t *lay_e = section_entry(buf, BWA_SHM_SEC_FMI_CP_LAYOUT);
            bwa_shm_section_t *base_e = section_entry(buf, BWA_SHM_SEC_FMI_CP_BASE);
            bwa_shm_section_t *planes = section_entry(buf, BWA_SHM_SEC_FMI_CP_PLANES);
            CHECK(lay_e != NULL && base_e != NULL && planes != NULL);
            int64_t lay[2];
            std::memcpy(lay, buf + lay_e->offset, sizeof lay);
            const auto set_lay = [&](int64_t shift, int64_t wide) {
                const int64_t b[2] = {shift, wide};
                std::memcpy(buf + lay_e->offset, b, sizeof b);
            };
            for (const int64_t bad : {(int64_t)CP_SHIFT - 1, (int64_t)33}) {
                set_lay(bad, lay[1]);
                expect(false);
            }
            // A wide flag other than 0 or 1, and wide counts in the low-memory
            // layout, each with an FMI_CP_BASE of the size that flag gives, so
            // only the flag is at fault (it lies over the planes, which are
            // longer: the checks do not read it).
            const bwa_shm_section_t base_was = *base_e;
            CHECK(lay[1] == 0 && base_was.size == 0);   // the pack's narrow counts
            base_e->offset = planes->offset;
            base_e->size = (uint64_t)((ref_len >> lay[0]) + 1) * 4 * sizeof(int64_t);
            CHECK(base_e->size <= planes->size);
            set_lay(lay[0], 2);
            expect(false);
            set_lay(lay[0], 1);
            expect(!lc.low_memory);
            *base_e = base_was;
            set_lay(lay[0], lay[1]);
            expect(true);
            // FMI_CP_PLANES packs on 64 bytes; the compact layout's needs 32,
            // the low-memory layout's 64 (a pair's two records are one line).
            const uint64_t planes_off = planes->offset;
            CHECK(planes_off % 64 == 0);
            planes->offset = planes_off - 16;
            expect(false);
            planes->offset = planes_off - 32;
            expect(!lc.low_memory);
            planes->offset = planes_off;
        }
        if (lc.low_memory) {
            // Each moved with its contents (the bytes it moves over restored after),
            // so only the alignment differs: those bytes must be padding, which no
            // check reads (no section ends there). The fixture need not leave any
            // (a section whose size is a multiple of 64 ends where the next one
            // starts), so the moves run on a copy with 64 bytes of padding inserted
            // before the section, every later section moved up with its contents.
            for (const uint32_t kind : {BWA_SHM_SEC_FMI_TSA_RANK, BWA_SHM_SEC_FMI_TSA_VAL}) {
                const uint64_t at = section_entry(buf, kind)->offset;
                // 64-byte aligned, as the packer's buffer: the checks read typed
                // section data (CP_OCC_PLANES among it) through the copy.
                void *gap = NULL;
                const bool allocated = posix_memalign(&gap, 64, len + 64) == 0;
                CHECK(allocated);
                if (!allocated) continue;
                const struct FreeGap { void *p; ~FreeGap() { free(p); } } gap_free{gap};
                uint8_t *g = (uint8_t *)gap;
                std::memset(g, 0, len + 64);
                std::memcpy(g, buf, at);
                std::memcpy(g + at + 64, buf + at, len - at);
                bwa_shm_header_t *gh = (bwa_shm_header_t *)g;
                gh->total_size += 64;
                bwa_shm_section_t *secs = (bwa_shm_section_t *)(g + sizeof(bwa_shm_header_t));
                for (uint32_t i = 0; i < gh->n_sections; i++)
                    if (secs[i].size > 0 && secs[i].offset >= at) secs[i].offset += 64;
                CHECK(index_sections_ok(g));   // the inserted padding alone is accepted
                bwa_shm_section_t *e = section_entry(g, kind);
                const uint64_t off = e->offset;
                bool padded = true;
                for (uint32_t i = 0; i < gh->n_sections; i++)
                    if (secs[i].kind != kind && secs[i].size > 0 && secs[i].offset < off &&
                        secs[i].offset + secs[i].size > off - 4)
                        padded = false;
                CHECK(padded);
                if (!padded) continue;
                const std::vector<uint8_t> was(g + off - 4, g + off + e->size);
                for (const uint64_t by : {(uint64_t)1, (uint64_t)4}) {
                    std::memmove(g + off - by, g + off, e->size);
                    e->offset = off - by;
                    CHECK(index_sections_ok(g) == (by == 4));
                    std::memcpy(g + off - 4, was.data(), was.size());
                    e->offset = off;
                }
            }
            expect(true);
            // The sentinel row must be marked, with value 0 (the only value 0:
            // SA position 0), as every walk ends there.
            const bwa_shm_section_t *val_e = section_entry(buf, BWA_SHM_SEC_FMI_TSA_VAL);
            uint32_t *val = (uint32_t *)(buf + val_e->offset);
            const int64_t n_val = (int64_t)(val_e->size / sizeof(uint32_t));
            int64_t zero = -1, n_zero = 0;
            for (int64_t i = 0; i < n_val; i++)
                if (val[i] == 0) { zero = i; ++n_zero; }
            CHECK(n_zero == 1);
            int64_t sentinel = 0;
            std::memcpy(&sentinel, buf + soff + 6 * sizeof(int64_t), sizeof sentinel);
            CHECK(sentinel >= 0 && sentinel < ref_len);
            if (sentinel < 0 || sentinel >= ref_len) continue;
            uint64_t *marks = (uint64_t *)(buf + section_entry(buf, BWA_SHM_SEC_FMI_CP_PLANES)->offset +
                                           (((sentinel >> CP_PAIR_SHIFT) << 1) | 1) * sizeof(CP_OCC_PLANES) +
                                           offsetof(CP_OCC_PLANES, cp_count));
            uint64_t &word = marks[(sentinel >> CP_SHIFT) & 1];
            const uint64_t bit = (uint64_t)1 << (CP_MASK - (sentinel & CP_MASK));
            CHECK((word & bit) != 0);
            if (n_zero == 1 && (word & bit) != 0) {
                word &= ~bit;   // the sentinel row not marked
                expect(false);
                word |= bit;
                val[zero] = 1;   // marked, with another value
                expect(false);
                val[zero] = 0;
                expect(true);
            }
            bwa_shm_section_t *meta = section_entry(buf, BWA_SHM_SEC_FMI_TSA_META);
            int64_t vmin[7];
            std::memcpy(vmin, buf + meta->offset, sizeof vmin);
            for (const int i : {0, 6}) {
                for (const int64_t v : {(int64_t)-1, ref_len, ref_len - 1}) {
                    int64_t m[7];
                    std::memcpy(m, vmin, sizeof m);
                    m[i] = v;
                    std::memcpy(buf + meta->offset, m, sizeof m);
                    expect(v == ref_len - 1);
                }
            }
            std::memcpy(buf + meta->offset, vmin, sizeof vmin);
            // SA_MS and SA_LS are packed empty and not read: missing or
            // mis-sized, the index still passes.
            for (const uint32_t kind : {BWA_SHM_SEC_FMI_SA_MS, BWA_SHM_SEC_FMI_SA_LS}) {
                bwa_shm_section_t *e = section_entry(buf, kind);
                CHECK(e != NULL && e->size == 0);
                e->size = 8;
                expect(true);
                e->size = 0;
                e->kind = 0xfffffffeu;
                expect(true);
                e->kind = kind;
            }
        }
        expect(true);
    }
    std::printf("ok 13b layout-aware section checks, as the shm load's: default, compact and "
                "low-memory\n");
}

// h14. A 1 GB stage of the compact and the low-memory layouts: the stub
//      records the checkpoint layout and the whole pages of that layout's
//      size; attach takes it (the bytes are that layout's packing), `shm -l`
//      marks it, a load of the same layout attaches it, a restage of it is a
//      no-op and one of either other layout is refused naming both. An index
//      header whose layout is not its stub's makes the stage unusable to
//      attach, `shm -l` and a restage alike.
void check_huge_layouts() {
    for (const LayoutCase &lc : layout_cases()) {
        if (!lc.compact) continue;   // the default layout: h1
        Names n({"hlay"});
        HugeCase c;
        const std::string prefix = n.prefix("hlay");
        write_tsa16(prefix);   // for a low-memory stage, or restage
        uint64_t total = 0;
        uint8_t *packed = NULL;
        CHECK(bwa_shm_pack_from_disk(prefix.c_str(), &packed, &total, lc.compact,
                                     lc.low_memory) == 0);
        free(packed);
        for (const unsigned long long page : {65536ull, 16384ull}) {
            g_huge_page = page;
            const uint64_t want = (total + page - 1) / page * page;
            const uint64_t token = c.fresh();
            CHECK(!has(stage_stderr(n, prefix, /*huge=*/true, 0, lc.compact, lc.low_memory),
                       "[W::"));
            const bwa_shm_header_t stub = read_header(n.segment);
            CHECK(stub.magic == BWA_SHM_HUGE_MAGIC && is_huge_stub(&stub));
            CHECK(stub.version == BWA_SHM_VERSION && stub.cp_layout == lc.cp_layout);
            CHECK(stub.total_size == total && stub.reserved[2] == want);
            CHECK(huge_segment(&stub) >= 0);
            check_attach_matches(prefix, (size_t)want, lc.compact, lc.low_memory);
            CHECK(list_output() == "hlay\t" + std::to_string(total) + lc.listed + "\n");
            // Restaged in the same layout: kept; in either other: refused, kept.
            c.fresh();
            const std::string again = stage_stderr(n, prefix, true, 0, lc.compact, lc.low_memory);
            CHECK(has(again, "is already in shm") && !has(again, "[E::"));
            for (const LayoutCase &other : layout_cases()) {
                if (other.cp_layout == lc.cp_layout) continue;
                c.fresh();
                const std::string err = stage_stderr(n, prefix, true, 1, other.compact,
                                                     other.low_memory);
                CHECK(has(err, ("already in shm with the " + std::string(lc.name)).c_str()));
                const bwa_shm_header_t kept = read_header(n.segment);
                CHECK(std::memcmp(&kept, &stub, sizeof stub) == 0);
            }
            // The index header in the segment names another layout than the stub.
            const int id = huge_segment(&stub);
            bwa_shm_header_t *ih = (bwa_shm_header_t *)shmat(id, NULL, 0);
            CHECK(ih != (void *)-1 && ih->cp_layout == lc.cp_layout);
            for (const LayoutCase &other : layout_cases()) {
                if (other.cp_layout == lc.cp_layout) continue;
                ih->cp_layout = other.cp_layout;
                const bool attached = bwa_shm_attach(prefix.c_str(), NULL) != NULL;
                const bool unusable = has(list_output(), "\tunusable\n");
                c.fresh();
                const std::string err = stage_stderr(n, prefix, true, 1, lc.compact,
                                                     lc.low_memory);
                ih->cp_layout = lc.cp_layout;
                CHECK(!attached && unusable);
                CHECK(has(err, "a checkpoint layout other than its stub's"));
                CHECK(huge_segment(&stub) == id);
            }
            CHECK(shmdt(ih) == 0);
            // A load of the staged layout attaches the 1 GB index.
            const std::string log = n.dir.file("load.log");
            fflush(NULL);
            const pid_t pid = fork();
            CHECK(pid >= 0);
            if (pid == 0) {
                alarm(20);
                if (freopen(log.c_str(), "w", stderr) == NULL) _exit(94);
                FMI_search fmi(prefix.c_str());
                if (lc.low_memory) fmi.set_low_memory(true);
                else fmi.set_compact_occ(true);
                fmi.load_index(/*load_pac=*/false, /*n_threads=*/1, /*build_seed_jump=*/false);
                fflush(NULL);
                _exit(fmi.shm_attached_base() != NULL ? 0 : 1);
            }
            CHECK(exited(wait_status(pid), 0));
            CHECK(test_private_shm_destroy() == 0);
            CHECK(!segment_exists(n.segment) && key_absent(token));
        }
    }
    std::printf("ok h14 1 GB stage of the compact and low-memory layouts\n");
}

// h16. The command line: `shm --huge-pages` with --compact-occ or --low-memory
//      reaches the stage, which records that layout, and BWA3_COMPACT_OCC=1
//      or BWA3_LOW_MEMORY=1 leaves a plain `shm --huge-pages` the default one
//      (only `mem` reads them).
void check_huge_layouts_cli() {
    Names n({"hlcli"});
    HugeCase c;
    const std::string prefix = n.prefix("hlcli");
    write_tsa16(prefix);
    std::string err;
    for (const LayoutCase &lc : layout_cases()) {
        if (!lc.compact) continue;
        const uint64_t token = c.fresh();
        CHECK(run_shm(n, {"--huge-pages", lc.low_memory ? "--low-memory" : "--compact-occ",
                          prefix}, &err) == 0);
        CHECK(has(err, "x 1 GB pages (System V segment id "));
        const bwa_shm_header_t stub = read_header(n.segment);
        CHECK(stub.magic == BWA_SHM_HUGE_MAGIC && stub.cp_layout == lc.cp_layout);
        CHECK(has(list_output(), (std::string(lc.listed) + "\n").c_str()));
        CHECK(run_shm(n, {"-d"}, &err) == 0);
        CHECK(key_absent(token) && !segment_exists(n.segment));
    }
    for (const char *var : {"BWA3_COMPACT_OCC", "BWA3_LOW_MEMORY"}) {
        struct Unset { const char *v; ~Unset() { unsetenv(v); } } unset{var};
        CHECK(setenv(var, "1", 1) == 0);
        const uint64_t token = c.fresh();
        CHECK(run_shm(n, {"--huge-pages", prefix}, &err) == 0);
        const bwa_shm_header_t stub = read_header(n.segment);
        CHECK(stub.magic == BWA_SHM_HUGE_MAGIC && stub.cp_layout == BWA_SHM_CP_LAYOUT_DEFAULT);
        CHECK(run_shm(n, {"-d"}, &err) == 0);
        CHECK(key_absent(token) && !segment_exists(n.segment));
    }
    std::printf("ok h16 shm --huge-pages with --compact-occ or --low-memory on the command "
                "line; the variables do not apply\n");
}

#ifdef __linux__
// 1 GB pages neither in use nor reserved; -1 if the host has no 1 GB pool.
long pool_available() {
    long v[2] = {0, 0};
    const char *files[2] = {"free_hugepages", "resv_hugepages"};
    for (int i = 0; i < 2; ++i) {
        const std::string path =
            std::string("/sys/kernel/mm/hugepages/hugepages-1048576kB/") + files[i];
        FILE *f = fopen(path.c_str(), "r");
        if (f == NULL) return -1;
        const int got = fscanf(f, "%ld", &v[i]);
        fclose(f);
        if (got != 1) return -1;
    }
    return v[0] - v[1];
}

// The kernel page size, in kB, of this process's mapping at `addr`.
long kernel_page_kb(const void *addr) {
    FILE *f = fopen("/proc/self/smaps", "r");
    CHECK(f != NULL);
    char line[512];
    unsigned long lo = 0, hi = 0;
    long kb = -1, found = -1;
    bool in = false;
    while (fgets(line, sizeof line, f) != NULL) {
        if (sscanf(line, "%lx-%lx ", &lo, &hi) == 2 && strchr(line, '-') < strchr(line, ' '))
            in = (unsigned long)addr >= lo && (unsigned long)addr < hi;
        else if (in && sscanf(line, "KernelPageSize: %ld kB", &kb) == 1) found = kb;
    }
    fclose(f);
    return found;
}
#endif

// hp. Real 1 GB pages (BWA_TEST_HUGETLB_POOL=1 on a Linux host with a free page in
//     the 1 GB pool and SHM_HUGETLB permission; otherwise skipped, saying
//     why): the attached index is mapped on them, and its segment is gone
//     after destroy and after the reclaim of a killed stage. The pool's counts
//     are host-wide, so they are checked only with BWA_TEST_HUGETLB_POOL=exclusive,
//     which says that nothing else on the host uses the 1 GB pool meanwhile:
//     every page is then back in the pool.
void check_huge_real_pool() {
    std::string why = "not Linux";
#ifdef __linux__
    const char *on = getenv("BWA_TEST_HUGETLB_POOL");
    const bool exclusive = on != NULL && strcmp(on, "exclusive") == 0;
    const long baseline = pool_available();
    why.clear();
    if (on == NULL || (strcmp(on, "1") != 0 && !exclusive)) {
        why = "BWA_TEST_HUGETLB_POOL=1 (or =exclusive) is not set";
    } else if (baseline < 1) {
        why = "the host's 1 GB pool has no free page";
    } else {
        const int probe = shmget(IPC_PRIVATE, (size_t)1 << 30,
                                 IPC_CREAT | SHM_HUGETLB | SHM_HUGE_1GB | 0600);
        if (probe < 0)
            why = std::string("a 1 GB System V segment cannot be created: ") + strerror(errno)
                  + " (it needs CAP_IPC_LOCK or vm.hugetlb_shm_group)";
        else if (shmctl(probe, IPC_RMID, NULL) != 0) {
            // The probe would keep its 1 GB page: stop, naming it so that
            // someone allowed to can remove it.
            const int err = errno;
            throw std::runtime_error("cannot remove the 1 GB probe segment " +
                                     std::to_string(probe) + ": " + strerror(err) +
                                     " (remove it with `ipcrm -m " + std::to_string(probe) +
                                     "`)");
        }
    }
    if (why.empty()) {
        // The pool holds `want` fewer pages than at the start (exclusive only).
        const auto pool_is = [&](long want) { CHECK(!exclusive || pool_available() == want); };
        {
            Names n({"hpool"});
            HugeCase c;
            g_huge_flags = SHM_HUGETLB | SHM_HUGE_1GB;
            g_huge_page = 1ull << 30;
            const std::string prefix = n.prefix("hpool");
            const uint64_t staged = c.fresh();
            CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE, /*huge=*/true)), 0));
            pool_is(baseline - 1);
            size_t len = 0, map_len = 0;
            uint8_t *m = bwa_shm_attach(prefix.c_str(), &len, &map_len);
            CHECK(m != NULL && map_len == (1ull << 30) && kernel_page_kb(m) == 1048576);
            bwa_shm_detach(m, map_len);
            check_attach_matches(prefix, (size_t)1 << 30);
            {   // the seed jump table staged with it is read in place from the 1 GB pages,
                // and the destructor leaves it to the segment
                FMI_search at(prefix.c_str());
                at.load_index(false, 1);
                int d = 0;
                bool in_place = false, from_section = false;
                CHECK(at.seed_jump_table_for_test(&d, &in_place, &from_section) != NULL);
                CHECK(from_section && in_place &&
                      d == FMI_search::seed_jump_depth_wanted(at.reference_seq_len));
            }
            const int staged_id = segment_id(n.segment);
            CHECK(test_private_shm_destroy() == 0);
            // Gone by id, not only by key: IPC_RMID hides the key at once, and
            // a leaked attachment would keep the segment and its page.
            CHECK(key_absent(staged) && id_gone(staged_id));
            pool_is(baseline);
            const uint64_t killed = c.fresh();
            CHECK(killed_huge_stage(wait_status(spawn_stage(prefix, HOOK_SIGKILL, true)),
                                    n.segment));
            CHECK(!key_absent(killed));
            const int killed_id = segment_id(n.segment);
            pool_is(baseline - 1);   // held by the dead stage
            const uint64_t restaged = c.fresh();
            CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE, true)), 0));
            CHECK(key_absent(killed) && id_gone(killed_id) && !key_absent(restaged));
            pool_is(baseline - 1);   // reclaimed, then staged
            const int restaged_id = segment_id(n.segment);
            CHECK(test_private_shm_destroy() == 0);
            CHECK(key_absent(restaged) && id_gone(restaged_id));
            // The compact and low-memory layouts on a real 1 GB page too.
            write_tsa16(prefix);
            for (const LayoutCase &lc : layout_cases()) {
                if (!lc.compact) continue;
                const uint64_t token = c.fresh();
                CHECK(exited(wait_status(spawn_stage(prefix, HOOK_NONE, true, lc.compact,
                                                     lc.low_memory)), 0));
                pool_is(baseline - 1);
                const bwa_shm_header_t stub = read_header(n.segment);
                CHECK(stub.version == BWA_SHM_VERSION && stub.cp_layout == lc.cp_layout);
                // check_attach_matches compares the header and the length mapped;
                // only the page the mapping is on is checked by hand.
                m = bwa_shm_attach(prefix.c_str(), &len, &map_len);
                CHECK(m != NULL && kernel_page_kb(m) == 1048576);
                bwa_shm_detach(m, map_len);
                check_attach_matches(prefix, (size_t)1 << 30, lc.compact, lc.low_memory);
                const int id = segment_id(n.segment);
                CHECK(test_private_shm_destroy() == 0);
                CHECK(key_absent(token) && id_gone(id));
                pool_is(baseline);
            }
        }
        pool_is(baseline);
        std::printf("ok hp real 1 GB pages: mapped on them and removed after destroy (default, "
                    "compact and low-memory layouts) and after reclaim (default)%s\n",
                    exclusive ? "; every page back in the pool" : "");
        return;
    }
#endif
    std::printf("SKIP: hp real 1 GB pages (%s)\n", why.c_str());
}

int main(int argc, char *argv[]) {
    const bool read_rollback_only = argc == 3 && strcmp(argv[2], "--read-rollback-only") == 0;
    if (argc != 2 && !read_rollback_only) {
        std::fprintf(stderr, "usage: %s <indexed-prefix> [--read-rollback-only]\n", argv[0]);
        return 2;
    }
    char resolved[PATH_MAX];
    if (realpath(argv[1], resolved) == NULL) {
        std::fprintf(stderr, "cannot resolve %s: %s\n", argv[1], std::strerror(errno));
        return 2;
    }
    g_source = resolved;
    // The cases size their stages for the default seed jump table depth (and
    // the 1 GB stand-ins for none, NoSeedJump), whatever the caller exported.
    unsetenv("BWA3_BWTSEED_JUMP");
    try {
        if (read_rollback_only) {
            // Only normal-exit cases, using private names and ordinary small
            // System V pages: no signals, global registry, or huge-page pool.
            // The SA rollback case expects its segment gone, which holds
            // whether or not the kernel removes it at exit.
            if (const char *why = rmid_forced_skip()) {
                std::printf("SKIP: h1 1 GB staging (kernel.shm_rmid_forced %s on this "
                            "host)\n", why);
            } else {
                const NoSeedJump small_index;   // the stand-in case's page arithmetic
                check_huge_stage();
                check_huge_restage_sa();
            }
            check_sa_read_rollback();
            std::printf("shm_stage_test read rollback: OK\n");
            return 0;
        }
        check_lock_not_held_during_pack();
        check_wait_then_reclaim();
        check_interrupted_stage();
        check_pack_failure();
        check_destroy_during_stage();
        check_restage_noop();
        check_restage_other_sa();
        check_restage_sa_files_changed();
        check_restage_sa_other_checks();
        check_restage_unmappable();
        check_restage_without_lock();
        check_waiting_stage_sa();
        check_wait_deadline();
        check_not_ours();
        check_bad_and_undersized();
        check_other_version();
        check_compact_target_rejected();
        check_old_stub_recovery();
        check_two_entries();
        check_seed_table_view_guards();
        check_capacity();
        check_capacity_allocated();
        check_capacity_unreadable_table();
        check_capacity_resample();
        check_capacity_resample_consumed();
        check_capacity_resample_failed_after_complete();
        check_capacity_unreadable_header();
        check_early_exit();
        check_attach_need_pac();
        check_compact_warns_only_on_complete();
        check_staged_hole();
        check_layout_sections();
        check_legacy_names();
        // Expects its segment gone, so it runs even where the kernel removes
        // segments at exit.
        check_sa_read_rollback();
        if (const char *why = rmid_forced_skip()) {
            std::printf("SKIP: h1-h17, hp 1 GB staging (kernel.shm_rmid_forced %s on this "
                        "host)\n", why);
        } else {
            {
                const NoSeedJump small_index;   // the stand-in cases' page arithmetic
                check_huge_stage();
                check_huge_restage_sa();
                check_huge_interrupted();
                check_huge_foreign();
                check_huge_rollback();
                check_huge_refused();
                check_huge_removal_fails();
                check_huge_attach_validation();
                check_huge_preflight();
                check_huge_preflight_last_page();
                check_huge_rollback_same_key();
                check_huge_destroy_unlocked();
                check_unreadable_header();
                check_teardown_by_id();
                check_huge_cli();
                check_huge_unknown_layout();
                check_legacy_huge();
            }
            check_huge_layouts();
            check_huge_layouts_cli();
            check_huge_real_pool();   // a real 1 GB page holds the table too
        }
        std::printf("shm_stage_test: OK\n");
        return 0;
    } catch (const std::exception &e) {
        std::fprintf(stderr, "%s (errno=%d %s)\n", e.what(), errno, std::strerror(errno));
        return 1;
    }
}
