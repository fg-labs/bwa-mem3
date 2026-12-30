/* The seed jump table staged in a shm segment (the SEED_JUMP section): where an
 * attached run takes its table from, every check the attach makes on the
 * section's header, the stage state while the table is unfilled, a table fill
 * that throws (the stager's buffer stays the stager's), and the stages that
 * leave the table out when the segment would not fit with it (on 1 GB pages,
 * in each checkpoint layout).
 * Every case stages a copy of a small index under private per-run registry,
 * lock and segment names, so the host registry is never touched. A failed
 * check is counted and reported, never an abort; nothing forks. A case that
 * cannot run on this host prints a `SKIP:` line and is counted as skipped.
 *
 * Usage: shm_seed_jump_test <indexed-prefix>   (e.g. test/fixtures/phix.fa)
 */

// Distinct stage/destroy symbols, as in shm_stage_test: libbwa's bwa_shm.o
// stays out of the link, so FMI_search's attach runs this file's copy.
#define bwa_shm_stage   test_private_shm_stage
#define bwa_shm_destroy test_private_shm_destroy
#include "bwa_shm.h"
// Same lifecycle seam as seed_jump_table_test: release a table on a live index.
#define private public
#include "FMI_search.h"
#undef private
#include "framework/scoped_env.h"
#include "framework/stderr_capture.h"
#include "framework/temp_dir.h"

#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <new>
#include <fcntl.h>
#include <semaphore.h>
#include <string>
#include <sys/ipc.h>
#include <sys/mman.h>
#include <sys/shm.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include <unistd.h>
#include <vector>

static char private_control[32], private_lock[32], private_index[32];
// g_fake_free_bytes >= 0: the /dev/shm probe reports that many free bytes
// (otherwise it fails, and the preflight is skipped).
static long long g_fake_free_bytes = -1;
static int fake_statvfs(const char *, struct statvfs *v) {
    if (g_fake_free_bytes < 0) return -1;
    std::memset(v, 0, sizeof *v);
    v->f_frsize = 1;
    v->f_bavail = (fsblkcnt_t)g_fake_free_bytes;
    return 0;
}
// A 1 GB stage's segment: an ordinary System V segment of 64 KiB "pages", and
// g_shmget_cap >= 0 makes a larger one fail with ENOMEM (the pool is short).
static int g_huge_flags = 0;
static unsigned long long g_huge_page = 65536;
static long long g_shmget_cap = -1;
// Ownership lasts for the whole Case, independently of per-attempt counters.
// Reserve a slot before creating anything: successful exclusive creations and
// probe attachments must never be lost to an allocation or recorder overflow.
// (The most any Case makes is 8, in check_fallback_huge_fault: a probe and 7 stage segments.)
struct OwnedSysV {
    struct Entry { int id; void *mapping; bool removed, probe; } entries[16];
    size_t n = 0;
    int create(key_t key, size_t bytes, int flags, bool probe = false) noexcept {
        const bool exclusive = key == IPC_PRIVATE || (flags & (IPC_CREAT | IPC_EXCL)) == (IPC_CREAT | IPC_EXCL);
        if (exclusive && n == sizeof entries / sizeof entries[0]) { errno = ENOSPC; return -1; }
        const int id = shmget(key, bytes, flags);
        if (id >= 0 && exclusive) entries[n++] = {id, (void *)-1, false, probe};
        return id;
    }
    bool cleanup(size_t begin = 0) noexcept;
};
static OwnedSysV *g_owned_sysv = NULL;
// Per-attempt observations only: a stage makes at most two segments.
static int g_shmget_ids[8];
static size_t g_shmget_n = 0;
static int fake_shmget(key_t key, size_t size, int flags) {
    if (g_shmget_cap >= 0 && (long long)size > g_shmget_cap) {
        errno = ENOMEM;
        return -1;
    }
    if (g_owned_sysv == NULL) { errno = EINVAL; return -1; }
    const int id = g_owned_sysv->create(key, size, flags);
    if (id >= 0) {
        if (g_shmget_n < sizeof g_shmget_ids / sizeof g_shmget_ids[0]) g_shmget_ids[g_shmget_n] = id;
        ++g_shmget_n;
    }
    return id;
}
// g_shmat_errno != 0: attaching a 1 GB stage's segment fails with it (the
// segment was made, but this process cannot map it): every attach, or with
// g_shmat_fail_at = N only the Nth since g_shmat_n was reset (a stage's first
// attach is 1, its fault-time retry's is 2).
static int g_shmat_errno = 0;
static int g_shmat_fail_at = 0;
static int g_shmat_n = 0;
static void *fake_shmat(int id) {
    ++g_shmat_n;
    if (g_shmat_errno != 0 && (g_shmat_fail_at == 0 || g_shmat_n == g_shmat_fail_at)) {
        errno = g_shmat_errno;
        return (void *)-1;
    }
    return shmat(id, NULL, 0);
}
// Refuse removal of only the segment selected by a cleanup regression.
static int g_rmid_fail_id = -1;
static int fake_rmid(int id) {
    if (id == g_rmid_fail_id) {
        errno = EPERM;
        return -1;
    }
    return shmctl(id, IPC_RMID, NULL);
}
// System V segment `id` no longer exists (removed, not merely detached).
static bool shm_id_gone(int id) {
    struct shmid_ds ds;
    return shmctl(id, IPC_STAT, &ds) != 0 && (errno == EINVAL || errno == EIDRM);
}
// Probe-only faults refuse the call before its side effects. Retain the exact
// owned id/address so regressions can rescue even the old cleanup path.
static bool g_probe_rmid_fail = false, g_probe_detach_fail = false;
static int g_probe_cleanup_id = -1;
static void *g_probe_cleanup_mapping = (void *)-1;
static int probe_rmid(int id) {
    g_probe_cleanup_id = id;
    if (g_probe_rmid_fail) { errno = EPERM; return -1; }
    return shmctl(id, IPC_RMID, NULL);
}
static int probe_detach(void *p) {
    g_probe_cleanup_mapping = p;
    if (g_probe_detach_fail) { errno = EINVAL; return -1; }
    return shmdt(p);
}
// Faulting a 1 GB stage's pages in: g_populate_cap >= 0 refuses a larger range
// with g_populate_errno, as a hugetlb cgroup limit does at fault time (ENOMEM,
// or EFAULT where the kernel turns the refused page into SIGBUS; Linux only).
static long long g_populate_cap = -1;
static int g_populate_errno = ENOMEM;
[[maybe_unused]] static int fake_populate(void *, size_t len) {
    if (g_populate_cap >= 0 && (long long)len > g_populate_cap) {
        errno = g_populate_errno;
        return -1;
    }
    return 0;
}
// g_probe_mmap_fail: the seed jump probe's mappings fail (ENOMEM), as when the
// section table cannot be mapped though the header can.
static bool g_probe_mmap_fail = false;
static void *fake_probe_mmap(size_t len, int fd, off_t off) {
    if (g_probe_mmap_fail) {
        errno = ENOMEM;
        return MAP_FAILED;
    }
    return mmap(NULL, len, PROT_READ, MAP_SHARED, fd, off);
}
// The huge-page verdict the seed jump table attach sees (1 read in place, 0 or
// -1 copy), so both paths run on any host.
static int g_verdict = 0;
static int fake_range_pmd(const void *, size_t, const void *, size_t) { return g_verdict; }
static bool test_host_is_amd(void) { return false; }
static int test_rmid_forced(void) { return 0; }
#define BWA_SHM_HOST_IS_AMD test_host_is_amd
#define BWA_SHM_RMID_FORCED test_rmid_forced
#define BWA_SHM_RMID fake_rmid
#define BWA_SHM_HUGE_FLAGS g_huge_flags
#define BWA_SHM_HUGE_PAGE g_huge_page
#define BWA_SHM_STATVFS fake_statvfs
#define BWA_SHM_SHMGET fake_shmget
#define BWA_SHM_SHMAT fake_shmat
#define BWA_SHM_POPULATE fake_populate
#define BWA_SHM_PROBE_MMAP fake_probe_mmap
#define BWA_SHM_RANGE_PMD fake_range_pmd
#undef BWA_SHM_CTL_NAME
#undef BWA_SHM_LOCK_NAME
#undef BWA_SHM_IDX_PREFIX
#define BWA_SHM_CTL_NAME private_control
#define BWA_SHM_LOCK_NAME private_lock
#define BWA_SHM_IDX_PREFIX private_index
#include "framework/shm_no_legacy_names.h"
#include "../src/bwa_shm.cpp"
#undef BWA_SHM_CTL_NAME
#undef BWA_SHM_LOCK_NAME
#undef BWA_SHM_IDX_PREFIX
#undef bwa_shm_stage
#undef bwa_shm_destroy

// Allocation failure on demand (check_fill_exception): while g_new_fail_at > 0,
// operator new on the thread that set it counts its calls (g_new_count), and
// the g_new_fail_at-th throws std::bad_alloc (LONG_MAX: only count). Other
// threads (the stage's workers) are never failed.
static thread_local long g_new_fail_at = 0, g_new_count = 0;
void *operator new(std::size_t n) {
    if (g_new_fail_at > 0 && ++g_new_count == g_new_fail_at) throw std::bad_alloc();
    if (void *p = std::malloc(n ? n : 1)) return p;
    throw std::bad_alloc();
}
void *operator new[](std::size_t n) { return operator new(n); }
void operator delete(void *p) noexcept { std::free(p); }
void operator delete[](void *p) noexcept { std::free(p); }

static int g_pass = 0, g_fail = 0, g_skip = 0;
#define CHECK(cond) do { \
    if (cond) ++g_pass; \
    else { ++g_fail; std::fprintf(stderr, "FAIL (line %d): %s\n", __LINE__, #cond); } \
} while (0)
// System V segment `id` is gone; if not, remove it anyway (it is one this test
// created exclusively), so a red run leaks nothing. A macro, so a failure
// names the caller's line.
#define CHECK_ID_GONE(id) do { \
    const int gone_id_ = (id); \
    CHECK(shm_id_gone(gone_id_)); \
    if (!shm_id_gone(gone_id_)) CHECK(shmctl(gone_id_, IPC_RMID, NULL) == 0); \
} while (0)

// Remove while attached, then detach independently even if removal failed.
// Only exclusively created IDs are recorded; recheck the creator before RMID,
// retire removed IDs, and retain every failed id/address for a later retry.
bool OwnedSysV::cleanup(size_t begin) noexcept {
    bool ok = true;
    for (size_t i = begin; i < n; ++i) {
        Entry &e = entries[i];
        if (!e.removed) {
            struct shmid_ds ds;
            const int rc = shmctl(e.id, IPC_STAT, &ds);
            if (rc != 0 && (errno == EINVAL || errno == EIDRM)) e.removed = true;
            else if (rc == 0 && ds.shm_cpid == getpid() &&
                     (e.probe ? probe_rmid(e.id) : fake_rmid(e.id)) == 0) e.removed = true;
            else {
                ok = false;
                const char *op = rc != 0 ? "IPC_STAT" : "IPC_RMID";
                const char *why = rc == 0 && ds.shm_cpid != getpid() ?
                    "creator is not this process" : std::strerror(errno);
                std::fprintf(stderr, "FAIL: fixture cleanup kept System V id %d (%s: %s)\n", e.id, op, why);
            }
        }
        if (e.mapping != (void *)-1) {
            if (probe_detach(e.mapping) == 0) e.mapping = (void *)-1;
            else {
                ok = false;
                std::fprintf(stderr, "FAIL: fixture cleanup kept System V id %d attachment (shmdt: %s)\n",
                             e.id, std::strerror(errno));
            }
        }
    }
    if (!ok) ++g_fail;
    return ok;
}

namespace {

const char *g_source = NULL;   // indexed prefix from argv[1]

void skip(const std::string &why) {
    ++g_skip;
    std::printf("SKIP: %s\n", why.c_str());
}

// The host is Linux, where kernel.shm_rmid_forced exists to be read.
bool is_linux() {
#ifdef __linux__
    return true;
#else
    return false;
#endif
}

// Whether a 1 GB stand-in stage can run here; *why says why not (for a SKIP).
// The stand-in is an ordinary System V segment (g_huge_flags 0: no huge page
// is needed) of up to `bytes`, which the kernel must keep once the stager
// detaches it (kernel.shm_rmid_forced 0, or unreadable off Linux). When this
// holds, a stand-in stage that fails is a test failure, not a skip.
enum Standin { STANDIN_UNAVAILABLE, STANDIN_AVAILABLE, STANDIN_CLEANUP_FAILED };
Standin huge_standin_available(uint64_t bytes, std::string *why) {
    const int forced = rmid_forced();
    if (forced != 0 && !(forced < 0 && !is_linux())) {
        *why = std::string("kernel.shm_rmid_forced ") + (forced > 0 ? "=1" : "cannot be read") +
               " on this host";
        return STANDIN_UNAVAILABLE;
    }
    const int id = g_owned_sysv->create(IPC_PRIVATE, (size_t)bytes, IPC_CREAT | 0600, true);
    if (id < 0) {
        *why = "no System V segment of " + std::to_string(bytes) + " bytes here (shmget: " +
               std::strerror(errno) + ")";
        return STANDIN_UNAVAILABLE;
    }
    void *p = shmat(id, NULL, 0);
    const int at_errno = errno;
    g_owned_sysv->entries[g_owned_sysv->n - 1].mapping = p;
    // A cleanup error is a failure, including when shmat itself failed. Keep
    // the exact owned ID/address for Case::cleanup rather than calling it a skip.
    if (!g_owned_sysv->cleanup(g_owned_sysv->n - 1)) return STANDIN_CLEANUP_FAILED;
    if (p == (void *)-1) {
        *why = std::string("a System V segment cannot be attached here (shmat: ") +
               std::strerror(at_errno) + ")";
        return STANDIN_UNAVAILABLE;
    }
    return STANDIN_AVAILABLE;
}

// BWA3_BWTSEED_JUMP=depth while in scope (depth < 0: unset); the value it had
// comes back afterwards, on every path out.
struct DepthEnv {
    const std::string value;
    const bwa_tests::ScopedEnv env;
    explicit DepthEnv(int depth)
        : value(std::to_string(depth)), env("BWA3_BWTSEED_JUMP", depth < 0 ? nullptr : value.c_str()) {}
};

// What the most recent Case acquired: its index name was free when it was
// constructed, and it created the registry and the lock. check_pid_unwind's
// rescue removes only these, never a name that was already there.
struct CaseAcquired {
    bool name_free = false, control = false, lock = false;
};
static CaseAcquired g_case_acquired;

// One case's private namespace and index copy (symlinks to the source files).
// It removes only the IPC objects it created: a registry or lock that was
// already there under its names is someone else's. A case runs only when the
// fixture is ready (ready(); a failure is already counted).
struct Case {
    OwnedSysV owned_sysv;
    bwa_tests::TempDir dir{"sjt"};
    std::string prefix, segment;
    bool linked = true, owns_control = false, owns_lock = false, name_free = false;
    explicit Case(const char *base) {
        g_owned_sysv = &owned_sysv;
        const std::string token = dir.path().substr(dir.path().rfind('.') + 1);
        std::snprintf(private_control, sizeof private_control, "/sj%sc", token.c_str());
        std::snprintf(private_lock, sizeof private_lock, "/sj%sl", token.c_str());
        std::snprintf(private_index, sizeof private_index, "/sj%s-", token.c_str());
        segment = std::string(private_index) + base;
        prefix = dir.file(base);
        for (const char *suffix : {".ann", ".amb", ".pac", ".bwt.2bit.64"}) {
            const bool ok = symlink((std::string(g_source) + suffix).c_str(), (prefix + suffix).c_str()) == 0;
            CHECK(ok);
            linked = linked && ok;
        }
        const int fd = shm_open(private_control, O_CREAT | O_EXCL | O_RDWR, 0600);
        CHECK(fd >= 0);
        if (fd >= 0) { close(fd); owns_control = true; }
        sem_t *s = sem_open(private_lock, O_CREAT | O_EXCL, 0600, 1);
        CHECK(s != SEM_FAILED);
        if (s != SEM_FAILED) { sem_close(s); owns_lock = true; }
        // The case stages only under a free index name: a segment already there is
        // someone else's.
        const int seg = shm_open(segment.c_str(), O_RDONLY, 0);
        name_free = seg < 0 && errno == ENOENT;
        if (seg >= 0) close(seg);
        CHECK(name_free);
        g_case_acquired.name_free = name_free;
        g_case_acquired.control = owns_control;
        g_case_acquired.lock = owns_lock;
    }
    bool ready() const { return linked && owns_control && owns_lock && name_free; }
    // Only this fixture's stager can give us ownership of a free name. The
    // header-only probe uses the production mmap reader, including on macOS;
    // neither it nor segment_remove allocates C++ objects. In particular,
    // segment_remove validates a huge stub's token/id or creator before RMID.
    void cleanup() noexcept {
        // The stub may already be gone after a failed rollback. Keep metadata
        // names reachable until every recorded creation/attachment is released.
        if (!owned_sysv.cleanup()) return;
        if (name_free) {
            bwa_shm_header_t h;
            const char *failed = NULL;
            const seg_state state = segment_state(segment.c_str(), &h, &failed, false, false);
            if (state != SEG_ABSENT) {
                const bool owned = failed == NULL && h.reserved[0] == (uint64_t)getpid() &&
                                   h.reserved[1] != 0;
                if (!owned || segment_remove(segment.c_str(), prefix_basename(prefix.c_str())) != 0) {
                    ++g_fail;
                    std::fprintf(stderr, "FAIL: fixture cleanup kept %s and its registry "
                                 "(ownership unproven or removal failed)\n", segment.c_str());
                    return;
                }
            }
        }
        // A failed segment removal returns before either name is lost, so its
        // registry entry remains usable for retry. Only fixture-created names
        // are removed; never walk the production destroy's allocating registry.
        if (owns_control) {
            const bool removed = shm_unlink(private_control) == 0 || errno == ENOENT;
            CHECK(removed);
            if (!removed) return;
            owns_control = false;
        }
        if (owns_lock) {
            const bool removed = sem_unlink(private_lock) == 0 || errno == ENOENT;
            CHECK(removed);
            if (removed) owns_lock = false;
        }
    }
    ~Case() { cleanup(); g_owned_sysv = NULL; }
};

// Stage `prefix` at BWA3_BWTSEED_JUMP=depth (in the default checkpoint layout,
// or the compact or low-memory one); *err (if given) gets its stderr.
int stage(const std::string &prefix, int depth, std::string *err = NULL, bool huge = false,
          bool compact = false, bool low_memory = false) {
    const DepthEnv env(depth);
    bwa_tests::StderrCapture cap;
    const int rc = test_private_shm_stage(prefix.c_str(), false, -1, 1, huge, compact, low_memory);
    if (err != NULL) *err = cap.text();
    return rc;
}

// What an attached (or disk) load got.
struct Got {
    bool attached = false, staged = false, in_place = false, inside = false;
    int depth = 0;
    int copy_workers = -1;   // threads that ran the staged table's copy (0: no copy)
    std::vector<uint8_t> table;   // the table's bytes
};

Got load(const std::string &prefix, int env_depth, int verdict, int n_threads = 4,
         unsigned cp_layout = BWA_SHM_CP_LAYOUT_DEFAULT) {
    const DepthEnv env(env_depth);
    const std::string threads = std::to_string(n_threads);
    const bwa_tests::ScopedEnv load_threads("BWA3_LOAD_THREADS", threads.c_str());
    g_verdict = verdict;
    Got g;
    CHECK(index_load_threads(n_threads) == n_threads);
    bwa_tests::QuietStderr quiet;
    FMI_search f(prefix.c_str());
    if (cp_layout == BWA_SHM_CP_LAYOUT_LOWMEM) f.set_low_memory(true);
    else if (cp_layout == BWA_SHM_CP_LAYOUT_COMPACT) f.set_compact_occ(true);
    f.load_index(/*load_pac=*/false, n_threads);
    const uint8_t *base = f.shm_attached_base();
    g.attached = base != NULL;
    // Page backing may change after attach (THP collapse); inspection must use
    // the original verdict, not re-probe the mapping and contradict the choice.
    g_verdict = verdict == 1 ? 0 : 1;
    int attach_pmd = -2;
    const void *t = f.seed_jump_table_for_test(&g.depth, &g.in_place, &g.staged, &attach_pmd,
                                               &g.copy_workers);
    CHECK(attach_pmd == (g.staged ? verdict : -1));
    CHECK(g.in_place == (g.staged && attach_pmd == 1));
    g_verdict = verdict;
    if (t != NULL) {
        const size_t n = (size_t)(FMI_search::seed_jump_shm_section_bytes(g.depth)
                                  - (int64_t)sizeof(bwa_shm_seed_jump_meta_t));
        g.table.assign((const uint8_t *)t, (const uint8_t *)t + n);
        uint64_t len = 0;
        if (base != NULL) std::memcpy(&len, base + offsetof(bwa_shm_header_t, total_size), sizeof len);
        // Integer addresses: a private copy and the mapping are unrelated allocations.
        const uintptr_t at = (uintptr_t)t, from = (uintptr_t)base;
        g.inside = base != NULL && at >= from && at - from < len;
    }
    f.seed_jump_release();
    int released_depth = -1, released_pmd = -2, released_workers = -1;
    bool released_in_place = true, released_staged = true;
    const void *released = f.seed_jump_table_for_test(&released_depth, &released_in_place,
                                                      &released_staged, &released_pmd, &released_workers);
    CHECK(released == NULL && released_depth == 0 && !released_in_place && !released_staged && released_pmd == -1);
    CHECK(released_workers == 0);
    return g;
}

// The first `bytes` of a and b agree (a level's offset does not depend on the depth).
bool same_prefix(const std::vector<uint8_t> &a, const std::vector<uint8_t> &b, size_t bytes) {
    return a.size() >= bytes && b.size() >= bytes && std::memcmp(a.data(), b.data(), bytes) == 0;
}
size_t table_bytes(int depth) {
    return (size_t)(FMI_search::seed_jump_shm_section_bytes(depth) - (int64_t)sizeof(bwa_shm_seed_jump_meta_t));
}

// Validate the mapped header before lookup, then the metadata record before use.
bool seed_metadata(const uint8_t *base, size_t len, uint64_t *off, uint64_t *size) {
    if (base == NULL || base == MAP_FAILED || len < sizeof(bwa_shm_header_t) ||
        ((const bwa_shm_header_t *)base)->total_size > (uint64_t)len) return false;
    // The lookup bounds the directory and section by the now-bounded total_size.
    return bwa_shm_section_find(base, BWA_SHM_SEC_SEED_JUMP, off, size) == 0 &&
        *size >= sizeof(bwa_shm_seed_jump_meta_t) && *off % BWA_SHM_SEED_JUMP_ALIGN == 0;
}

// check_pid_unwind sets this: a case then throws right after it writes a
// stager PID other than its own, unwinding through its ScopedStagerPid. The
// type is thrown nowhere else, so catching it proves the unwind started there.
struct SyntheticPidThrow {};
bool g_throw_at_pid = false;

// Restore through the original mapping, even if its name was reclaimed. The
// stager-PID cases write through set(), so each write has a live guard and is a
// check_pid_unwind throw site (check_pid_restore's own direct write is its
// plain-unwind probe of this guard).
struct ScopedStagerPid {
    uint64_t &slot;
    const uint64_t original;
    explicit ScopedStagerPid(bwa_shm_header_t *h) noexcept : slot(h->reserved[0]), original(slot) {}
    ~ScopedStagerPid() noexcept { slot = original; }
    void set(uint64_t pid) const {
        slot = pid;
        if (g_throw_at_pid && pid != (uint64_t)getpid()) throw SyntheticPidThrow();
    }
};

// A writable mapping of a POSIX index segment.
struct Rw {
    uint8_t *m = (uint8_t *)MAP_FAILED;
    size_t len = 0;
    uint64_t jump_off = 0, jump_size = 0;
    bool aligned = false;   // the section sits at an offset the packer uses
    explicit Rw(const std::string &segment) {
        const int fd = shm_open(segment.c_str(), O_RDWR, 0);
        CHECK(fd >= 0);
        if (fd < 0) return;
        struct stat st;
        const bool sized = fstat(fd, &st) == 0;
        CHECK(sized);
        if (!sized) { close(fd); return; }
        len = (size_t)st.st_size;
        m = (uint8_t *)mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        close(fd);
        CHECK(m != MAP_FAILED);
        aligned = seed_metadata(m, len, &jump_off, &jump_size);
        if (m != MAP_FAILED) CHECK(aligned);
    }
    ~Rw() { if (m != MAP_FAILED) munmap(m, len); }
    bool ok() const {
        return m != MAP_FAILED && aligned && jump_size >= sizeof(bwa_shm_seed_jump_meta_t);
    }
    bwa_shm_seed_jump_meta_t *meta() { return (bwa_shm_seed_jump_meta_t *)(m + jump_off); }
    uint8_t *entries() { return m + jump_off + sizeof(bwa_shm_seed_jump_meta_t); }
    bwa_shm_header_t *header() { return (bwa_shm_header_t *)m; }
};

// Literal malformed layouts must be rejected before any metadata dereference.
void check_metadata_bounds() {
    alignas(BWA_SHM_SEED_JUMP_ALIGN) uint8_t bytes[1024] = {};
    auto *h = (bwa_shm_header_t *)bytes;
    auto *s = (bwa_shm_section_t *)(bytes + sizeof *h);
    const auto reset = [&]() {
        *h = {};
        h->magic = BWA_SHM_MAGIC;
        h->version = BWA_SHM_VERSION;
        h->n_sections = 1;
        h->total_size = sizeof bytes;
        *s = {};
        s->kind = BWA_SHM_SEC_SEED_JUMP;
        s->offset = 512;
        s->size = sizeof(bwa_shm_seed_jump_meta_t);
    };
    uint64_t off = 0, size = 0;
    reset();
    CHECK(seed_metadata(bytes, sizeof bytes, &off, &size) && off == 512 && size == 64);
    CHECK(!seed_metadata(bytes, sizeof *h - 1, &off, &size));
    h->total_size = sizeof bytes + 1;
    CHECK(!seed_metadata(bytes, sizeof bytes, &off, &size));
    reset();
    h->total_size = sizeof *h + sizeof *s - 1;
    CHECK(!seed_metadata(bytes, sizeof bytes, &off, &size));
    reset();
    h->n_sections = UINT16_MAX;
    CHECK(!seed_metadata(bytes, sizeof bytes, &off, &size));
    reset();
    s->size = 1;
    CHECK(!seed_metadata(bytes, sizeof bytes, &off, &size));
    s->size = 0;
    CHECK(!seed_metadata(bytes, sizeof bytes, &off, &size));
    reset();
    s->offset += 1;
    CHECK(!seed_metadata(bytes, sizeof bytes, &off, &size));
    reset();
    s->offset = sizeof bytes;
    CHECK(!seed_metadata(bytes, sizeof bytes, &off, &size));
    std::printf("ok mapped seed metadata requires a bounded header/directory and a full aligned record\n");
}

// Both exception unwind and same-name reclaim must restore only the old object.
void check_pid_restore(const char *base = "pididx") {
    Case c(base);
    if (!c.ready()) return;
    CHECK(stage(c.prefix, 2) == 0);
    Rw original(c.segment);
    if (!original.ok()) return;
    const uint64_t owner = original.header()->reserved[0];
    bool caught = false;
    try {
        const ScopedStagerPid restore(original.header());
        original.header()->reserved[0] = (uint64_t)INT_MAX;
        throw std::bad_alloc();
    } catch (const std::bad_alloc &) { caught = true; }
    CHECK(caught && original.header()->reserved[0] == owner);
    original.header()->reserved[0] = owner;  // exact-mapping rescue for RED runs
    {
        const ScopedStagerPid restore(original.header());
        original.meta()->tag = 0;
        restore.set((uint64_t)INT_MAX);
        std::string err;
        CHECK(stage(c.prefix, 2, &err) == 0 && err.find("reclaiming") != std::string::npos);
    }
    CHECK(original.header()->reserved[0] == owner);
    original.header()->reserved[0] = owner;  // the replacement is never written here
    Rw replacement(c.segment);
    CHECK(replacement.ok() && replacement.header()->reserved[0] == owner);
    std::printf("ok synthetic stager PIDs restore on unwind and through the original mapping after reclaim\n");
}

// The disk-built table at `depth` (nothing staged).
std::vector<uint8_t> disk_table(const std::string &prefix, int depth) {
    const Got g = load(prefix, depth, 0);
    CHECK(!g.attached && !g.staged && g.depth == depth && g.table.size() == table_bytes(depth));
    return g.table;
}

// The registry's size for `prefix`'s entry (-1: none).
int64_t registered_size(const std::string &prefix) {
    struct Want { const char *name; int64_t l_mem; } want = {prefix_basename(prefix.c_str()), -1};
    CHECK(ctl_walk([](int64_t l_mem, const char *name, void *ctx) {
        Want *w = (Want *)ctx;
        if (std::strcmp(name, w->name) == 0) w->l_mem = l_mem;
        return 0;
    }, &want) == 0);
    return want.l_mem;
}

const int D = 10;   // the staged depth: 22.4 MB, so the copy runs in 11 2 MB pieces, the last partial

// Where the table comes from, and the attach's checks on the section header.
void check_source_and_guards() {
    Case c("srcidx");
    if (!c.ready()) return;
    const std::vector<uint8_t> ref = disk_table(c.prefix, D);
    const std::vector<uint8_t> ref_deeper = disk_table(c.prefix, D + 1);
    const int rc = stage(c.prefix, D);
    CHECK(rc == 0 && bwa_shm_test_complete(c.prefix.c_str()) == 1);
    Rw rw(c.segment);
    if (!rw.ok()) return;
    CHECK(rw.meta()->tag == BWA_SHM_SEED_JUMP_TAG && rw.meta()->depth == D);
    // the whole depth-D table: the entry probe and the moved table below write in it
    const bool full = rw.jump_size == (uint64_t)FMI_search::seed_jump_shm_section_bytes(D);
    CHECK(full);
    if (!full) return;

    // copied (4 KB pages, or unknown) on four threads, and read in place (huge pages)
    for (int v : {0, -1}) {
        const Got g = load(c.prefix, D, v);
        CHECK(g.attached && g.staged && !g.in_place && !g.inside && g.depth == D && g.table == ref);
    }
    // An inherited limit must not change either requested copy-worker case,
    // and load() must restore the original value, including an unset value.
    const char *inherited_values[] = {nullptr, "1", "8", "invalid"};
    for (const char *value : inherited_values) {
        const bwa_tests::ScopedEnv inherited("BWA3_LOAD_THREADS", value);
        for (int nt : {1, 4}) {
            const Got copied = load(c.prefix, D, 0, nt);
            CHECK(copied.attached && copied.staged && !copied.in_place && !copied.inside &&
                  copied.depth == D && copied.table == ref);
            // the copy's 11 pieces run on one thread, or on several (up to the four asked for)
            CHECK(nt == 1 ? copied.copy_workers == 1 : copied.copy_workers > 1 && copied.copy_workers <= nt);
            const char *after = std::getenv("BWA3_LOAD_THREADS");
            CHECK(value == nullptr ? after == nullptr : after != nullptr && std::strcmp(after, value) == 0);
        }
    }
    Got g = load(c.prefix, D, 1);
    CHECK(g.attached && g.staged && g.in_place && g.inside && g.depth == D && g.table == ref);
    CHECK(g.copy_workers == 0);
    g = load(c.prefix, D, 0, /*n_threads=*/1);
    CHECK(g.attached && g.staged && !g.in_place && !g.inside && g.depth == D && g.table == ref);
    CHECK(g.copy_workers == 1);
    // a shallower run takes the staged first levels; a deeper one builds its own
    g = load(c.prefix, D - 1, 0);
    CHECK(g.staged && g.depth == D - 1 && same_prefix(g.table, ref, table_bytes(D - 1)));
    g = load(c.prefix, D + 1, 0);
    CHECK(g.attached && !g.staged && g.depth == D + 1 && g.table == ref_deeper);
    g = load(c.prefix, 0, 0);
    CHECK(g.attached && !g.staged && g.depth == 0 && g.table.empty());

    // the table is the section's: a changed entry shows in the copy and in place
    const size_t at = 7 * 16 + 3;
    const uint8_t was = rw.entries()[at];
    rw.entries()[at] = (uint8_t)(was ^ 0x5a);
    for (int v : {0, 1}) {
        g = load(c.prefix, D, v);
        CHECK(g.staged && g.table.size() == ref.size() && g.table[at] == (uint8_t)(was ^ 0x5a));
    }
    rw.entries()[at] = was;

    // every check on the header: each corruption makes the attach build its own
    // (with the right entries), and is undone afterwards
    const bwa_shm_seed_jump_meta_t good = *rw.meta();
    struct Bad { const char *what; int env; void (*poke)(bwa_shm_seed_jump_meta_t *); };
    const Bad bad[] = {
        {"tag 0 (unfilled)", D, [](bwa_shm_seed_jump_meta_t *m) { m->tag = 0; }},
        {"tag ABSENT", D, [](bwa_shm_seed_jump_meta_t *m) { m->tag = BWA_SHM_SEED_JUMP_ABSENT; }},
        {"tag of entry layout 2", D, [](bwa_shm_seed_jump_meta_t *m) {
             m->tag = ((uint64_t)2 << 32) | (BWA_SHM_SEED_JUMP_TAG & 0xffffffffull); }},
        {"entry_bytes 24", D, [](bwa_shm_seed_jump_meta_t *m) { m->entry_bytes = 24; }},
        {"depth below the wanted", D, [](bwa_shm_seed_jump_meta_t *m) { m->depth = D - 1; }},
        {"depth above the maximum", D, [](bwa_shm_seed_jump_meta_t *m) { m->depth = 13; }},
        {"depth -1", 2, [](bwa_shm_seed_jump_meta_t *m) { m->depth = -1; }},
        {"depth INT64_MAX", D, [](bwa_shm_seed_jump_meta_t *m) { m->depth = INT64_MAX; }},
        {"depth 2^32 + 10 (wraps to 10 as an int)", D,
         [](bwa_shm_seed_jump_meta_t *m) { m->depth = ((int64_t)1 << 32) + D; }},
        {"n_entries + 1", D, [](bwa_shm_seed_jump_meta_t *m) { m->n_entries += 1; }},
        {"depth 9 with its n_entries (the section size disagrees)", D - 2,
         [](bwa_shm_seed_jump_meta_t *m) { m->depth = D - 1; m->n_entries = ((((int64_t)1 << (2 * D)) - 4) / 3); }},
        {"reference_seq_len + 1", D, [](bwa_shm_seed_jump_meta_t *m) { m->reference_seq_len += 1; }},
    };
    for (const Bad &b : bad) {
        b.poke(rw.meta());
        g = load(c.prefix, b.env, 0);
        const bool ok = g.attached && !g.staged && g.depth == b.env &&
                        same_prefix(g.table, ref, table_bytes(b.env));
        CHECK(ok);
        if (!ok) std::fprintf(stderr, "  ... with %s\n", b.what);
        *rw.meta() = good;
    }
    g = load(c.prefix, D, 0);
    CHECK(g.staged && g.table == ref);   // restored
    {   // an unfilled table is reported, and the run builds its own
        rw.meta()->tag = 0;
        std::string err;
        bool staged = true;
        {
            const DepthEnv env(D);
            bwa_tests::StderrCapture cap;
            FMI_search f(c.prefix.c_str());
            f.load_index(false, 1);
            int d = 0;
            bool in_place = false;
            f.seed_jump_table_for_test(&d, &in_place, &staged);
            err = cap.text();
        }
        CHECK(!staged && err.find("seed jump table is not filled yet") != std::string::npos);
        *rw.meta() = good;
    }
    {   // a section at an offset the packer never uses (not a multiple of 64) is
        // no table, however valid its header: here a depth D - 1 table moved to
        // one byte past the section's start, its extent still inside the segment
        bwa_shm_section_t *sec = NULL;
        bwa_shm_section_t *table = (bwa_shm_section_t *)(rw.m + sizeof(bwa_shm_header_t));
        for (uint32_t i = 0; i < rw.header()->n_sections; ++i)
            if (table[i].kind == BWA_SHM_SEC_SEED_JUMP) sec = &table[i];
        CHECK(sec != NULL && sec->offset % BWA_SHM_SEED_JUMP_ALIGN == 0);
        if (sec != NULL) {
            const bwa_shm_section_t sec_was = *sec;
            const std::vector<uint8_t> bytes_was(rw.m + rw.jump_off, rw.m + rw.jump_off + rw.jump_size);
            const uint64_t off = rw.jump_off + 1;
            bwa_shm_seed_jump_meta_t moved = good;
            moved.depth = D - 1;
            moved.n_entries = (((int64_t)1 << (2 * D)) - 4) / 3;
            std::memmove(rw.m + off + sizeof moved, rw.entries(), table_bytes(D - 1));
            std::memcpy(rw.m + off, &moved, sizeof moved);
            sec->offset = off;
            sec->size = (uint64_t)FMI_search::seed_jump_shm_section_bytes(D - 1);
            for (int v : {0, 1}) {   // copied and in place: the attach builds its own
                g = load(c.prefix, D - 1, v);
                CHECK(g.attached && !g.staged && g.depth == D - 1 &&
                      same_prefix(g.table, ref, table_bytes(D - 1)));
            }
            // an unfilled tag there does not hold the stage open
            const uint64_t zero = 0;
            std::memcpy(rw.m + off + offsetof(bwa_shm_seed_jump_meta_t, tag), &zero, sizeof zero);
            CHECK(rw.header()->reserved[0] == (uint64_t)getpid());   // the stager is alive
            CHECK(name_state(prefix_basename(c.prefix.c_str())) == SEG_COMPLETE);
            // and the stager does not fill it (nor store a tag there)
            int rc_fill;
            {
                bwa_tests::QuietStderr quiet;
                rc_fill = FMI_search::shm_fill_seed_jump(rw.m, (size_t)rw.header()->total_size, D - 1, 1);
            }
            uint64_t tag_after = 1;
            std::memcpy(&tag_after, rw.m + off + offsetof(bwa_shm_seed_jump_meta_t, tag), sizeof tag_after);
            CHECK(rc_fill == -1 && tag_after == 0);
            *sec = sec_was;
            std::memcpy(rw.m + rw.jump_off, bytes_was.data(), bytes_was.size());
        }
    }
    g = load(c.prefix, D, 0);
    CHECK(g.staged && g.table == ref);   // restored
    std::printf("ok seed jump table taken from the section (copy, %d threads and 1; in place), "
                "first levels for a shallower run, %zu header corruptions refused, a misaligned "
                "section taken as none\n", 4, sizeof bad / sizeof bad[0]);
}

// While the table is unfilled the stage is not finished: a live stager is
// still staging (its unwritten bytes reserved); a dead one's is reclaimed
// (check_unfilled_reclaim). Any other tag is a finished stage, its stager
// alive or dead: the table's, another entry layout's, or ABSENT (a fill that
// could not run).
void check_unfilled_state(const char *base = "unfidx") {
    Case c(base);
    if (!c.ready()) return;
    int rc = stage(c.prefix, D);
    CHECK(rc == 0);
    {
        Rw rw(c.segment);
        if (!rw.ok()) return;
        const ScopedStagerPid restore(rw.header());
        const std::string name = prefix_basename(c.prefix.c_str());
        bwa_shm_header_t hdr;
        const uint64_t tags[] = {BWA_SHM_SEED_JUMP_TAG, BWA_SHM_SEED_JUMP_ABSENT,
                                 ((uint64_t)2 << 32) | (BWA_SHM_SEED_JUMP_TAG & 0xffffffffull)};
        for (const uint64_t tag : tags)
            for (const uint64_t pid : {(uint64_t)getpid(), (uint64_t)INT_MAX}) {
                rw.meta()->tag = tag;
                restore.set(pid);
                CHECK(name_state(name.c_str(), &hdr) == SEG_COMPLETE);
                CHECK(bwa_shm_test_complete(c.prefix.c_str()) == 1);
            }
        rw.meta()->tag = 0;
        restore.set((uint64_t)getpid());   // the "stager" is alive
        CHECK(name_state(name.c_str(), &hdr) == SEG_STAGING);
        CHECK(bwa_shm_test_complete(c.prefix.c_str()) == 0);
        std::vector<staging_need> needs;
        CHECK(ctl_walk(staging_bytes_cb, &needs) == 0);
        CHECK(needs.size() == 1 && needs[0].l_mem == rw.header()->total_size);
    }
    std::printf("ok an unfilled table: staging while its stager lives (bytes reserved); "
                "any other tag is finished\n");
}

// An unfilled table whose stager PID names no live process is dead, and a
// restage reclaims it and fills its replacement. Each PID gets its own
// fixture, as the reclaim replaces the segment: 0 (never a stager), a stale
// PID (INT_MAX: no such process) and three beyond pid_t, which a cast would
// truncate to 0, to this live process, or to -1 (kill(-1, 0) succeeds).
void check_unfilled_reclaim(const char *base, uint64_t pid) {
    Case c(base);
    if (!c.ready()) return;
    int rc = stage(c.prefix, D);
    CHECK(rc == 0);
    Rw rw(c.segment);
    if (!rw.ok()) return;
    const ScopedStagerPid restore(rw.header());
    rw.meta()->tag = 0;
    restore.set(pid);
    bwa_shm_header_t hdr;
    const bool dead = name_state(prefix_basename(c.prefix.c_str()), &hdr) == SEG_DEAD;
    CHECK(dead);
    if (!dead) return;   // a stage would wait on a stager taken as live
    // Keep the old mapping alive: restoring its PID must not touch the replacement.
    std::string err;
    rc = stage(c.prefix, D, &err);
    CHECK(rc == 0 && err.find("reclaiming") != std::string::npos);
    CHECK(bwa_shm_test_complete(c.prefix.c_str()) == 1);
    Rw replacement(c.segment);
    CHECK(replacement.ok() && replacement.meta()->tag == BWA_SHM_SEED_JUMP_TAG);
}

void check_unfilled_reclaims() {
    check_unfilled_reclaim("unr0idx", 0);
    check_unfilled_reclaim("unr1idx", (uint64_t)INT_MAX);
    check_unfilled_reclaim("unr2idx", (uint64_t)1 << 32);
    check_unfilled_reclaim("unr3idx", ((uint64_t)1 << 32) | (uint64_t)getpid());
    check_unfilled_reclaim("unr4idx", (uint64_t)0xffffffffu);
    std::printf("ok an unfilled table whose stager PID is 0, stale or out of range is "
                "reclaimed and restaged, each in its own fixture\n");
}

// A fill that cannot run (the section is not of the depth asked for) marks the
// section ABSENT: the stage is finished without a table, and stays so (not
// reclaimed and restaged) once its stager is gone; runs build their own.
void check_fill_failure(const char *base = "ffidx") {
    Case c(base);
    if (!c.ready()) return;
    const std::vector<uint8_t> ref = disk_table(c.prefix, D);
    CHECK(stage(c.prefix, D) == 0);
    Rw rw(c.segment);
    if (!rw.ok()) return;
    rw.meta()->tag = 0;   // as the stager leaves it before the fill
    int rc;
    std::string err;
    {
        bwa_tests::StderrCapture cap;
        rc = FMI_search::shm_fill_seed_jump(rw.m, (size_t)rw.header()->total_size, D + 1, 1);
        err = cap.text();
    }
    CHECK(rc == -1 && err.find("no seed jump table section of depth") != std::string::npos);
    CHECK(rw.meta()->tag == BWA_SHM_SEED_JUMP_ABSENT);
    const ScopedStagerPid restore(rw.header());
    restore.set((uint64_t)INT_MAX);   // its stager has exited
    CHECK(name_state(prefix_basename(c.prefix.c_str())) == SEG_COMPLETE);
    CHECK(bwa_shm_test_complete(c.prefix.c_str()) == 1);
    rc = stage(c.prefix, D, &err);   // already staged: kept, not reclaimed
    CHECK(rc == 0 && err.find("reclaiming") == std::string::npos && rw.meta()->tag == BWA_SHM_SEED_JUMP_ABSENT);
    const Got g = load(c.prefix, D, 0);
    CHECK(g.attached && !g.staged && g.depth == D && g.table == ref);
    std::printf("ok a fill that cannot run marks the section ABSENT: finished, kept, runs build their own\n");
}

// A table fill that throws (an allocation) fails the pack, and leaves the
// stager's buffer to the stager: the fill's view of the segment drops its
// borrowed pointers on the way out, so its destructor neither unmaps the buffer
// (a stage then unmaps it again) nor frees it (the heap buffer
// bwa_shm_pack_from_disk packs into; the same release covers it, and this case
// runs the mapped one). Each operator new a whole pack makes on this (the
// stager's) thread throws in turn, one per pack (those the pack absorbs leave
// it to succeed), the fill's own included: they come after its view has
// attached to the buffer, and at least one failed pack must have got that far
// (its index header published, its table tag still 0). Whether the buffer is
// still mapped is probed as the pack returns, before this test allocates
// anything that could reuse the range.
void check_fill_exception() {
    Case c("fxidx");
    if (!c.ready()) return;
    bwa_shm_layout_t l;
    int rc;
    {
        const DepthEnv env(D);
        bwa_tests::QuietStderr q;
        rc = bwa_shm_compute(c.prefix.c_str(), &l);
    }
    CHECK(rc == 0);
    if (rc != 0) return;
    const bool with_table = l.seed_jump_sec >= 0 && l.seed_jump_depth == D;
    CHECK(with_table);
    const size_t len = (size_t)l.total_size;
    uint8_t *buf = (uint8_t *)mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
    CHECK(buf != MAP_FAILED);
    if (!with_table || buf == MAP_FAILED) {
        if (buf != MAP_FAILED) munmap(buf, len);
        bwa_shm_layout_free(&l);
        return;
    }
    bool mapped = true;
    const auto pack = [&](long fail_at) {
        std::memset(buf, 0, len);
        bwa_tests::QuietStderr q;
        g_new_count = 0;
        g_new_fail_at = fail_at;
        const int r = bwa_shm_pack_into(&l, buf);
        mapped = msync(buf, len, MS_ASYNC) == 0;   // false: the pack unmapped the stager's buffer
        g_new_fail_at = 0;
        return r;
    };
    long failed = 0, failed_in_fill = 0, unmapped = 0;
    rc = pack(LONG_MAX);   // counts the pack's allocations
    const long n_new = g_new_count;
    if (!mapped) {   // the buffer is gone: nothing below may write to or unmap its range
        ++unmapped;
        std::fprintf(stderr, "  the counting pack (rc %d) unmapped the stager's buffer\n", rc);
        buf = (uint8_t *)MAP_FAILED;
    }
    CHECK(rc == 0 && n_new > 0 && unmapped == 0);
    for (long k = 1; k <= n_new && buf != MAP_FAILED; k++) {
        rc = pack(k);
        if (rc != 0) ++failed;
        if (!mapped) {
            ++unmapped;
            std::fprintf(stderr, "  operator new #%ld threw; the pack (rc %d) unmapped the stager's buffer\n",
                         k, rc);
            buf = (uint8_t *)mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
            if (buf == MAP_FAILED) break;
            continue;
        }
        uint64_t off = 0, sz = 0;   // failed in the fill: header published, table tag still 0
        if (rc != 0 && seed_metadata(buf, len, &off, &sz) &&
            ((const bwa_shm_seed_jump_meta_t *)(buf + off))->tag == 0)
            ++failed_in_fill;
    }
    CHECK(unmapped == 0 && failed > 0 && failed_in_fill > 0);
    CHECK(buf != MAP_FAILED);
    if (buf != MAP_FAILED) {
        rc = pack(0);
        if (!mapped) {   // as above: its metadata is no longer there to read
            ++unmapped;
            std::fprintf(stderr, "  the last pack (rc %d) unmapped the stager's buffer\n", rc);
            buf = (uint8_t *)MAP_FAILED;
        }
        CHECK(rc == 0 && unmapped == 0);
        uint64_t off = 0, sz = 0;
        if (buf != MAP_FAILED)
            CHECK(seed_metadata(buf, len, &off, &sz) &&
                  ((const bwa_shm_seed_jump_meta_t *)(buf + off))->tag == BWA_SHM_SEED_JUMP_TAG);
    }
    if (buf != MAP_FAILED) munmap(buf, len);
    bwa_shm_layout_free(&l);
    std::printf("ok a table fill that throws leaves the stager's buffer mapped "
                "(each of %ld allocations failed in turn: %ld packs failed, %ld in the table fill; "
                "then one filled the table)\n",
                n_new, failed, failed_in_fill);
}

// Independently compute the full and depth-zero layouts (the default checkpoint
// layout, or the compact or low-memory one): dropping the table also removes
// its directory slot, so the old table offset is not the oracle.
// False (the failure counted) when either layout cannot be computed or the
// table's section is not the last: the caller's case then stops.
bool sizes(const std::string &prefix, int depth, uint64_t *with, uint64_t *without,
           bool compact = false, bool low_memory = false) {
    *with = *without = 0;
    bwa_shm_layout_t l;
    int rc;
    {
        const DepthEnv env(depth);
        bwa_tests::QuietStderr q;
        rc = bwa_shm_compute(prefix.c_str(), &l, false, -1, 1, compact, low_memory);
    }
    CHECK(rc == 0);
    if (rc != 0) return false;
    const bool last = l.seed_jump_sec >= 0 && l.seed_jump_sec == (int32_t)l.n_sections - 1;
    CHECK(last);
    if (!last) { bwa_shm_layout_free(&l); return false; }
    const bwa_shm_section_t &s = l.sections[l.seed_jump_sec];
    *with = l.total_size;
    CHECK(((s.offset + s.size + 63) & ~(uint64_t)63) == l.total_size);
    bwa_shm_layout_free(&l);
    {
        const DepthEnv env(0);
        bwa_tests::QuietStderr q;
        rc = bwa_shm_compute(prefix.c_str(), &l, false, -1, 1, compact, low_memory);
    }
    CHECK(rc == 0);
    if (rc != 0) return false;
    const bool alone = l.seed_jump_sec < 0;
    *without = l.total_size;
    CHECK(alone);
    bwa_shm_layout_free(&l);
    CHECK(*without < *with);
    return alone && *without < *with;
}

// The POSIX segment's size (0 if it cannot be read).
uint64_t segment_size(const std::string &segment) {
    const int fd = shm_open(segment.c_str(), O_RDONLY, 0);
    struct stat st;
    const bool ok = fd >= 0 && fstat(fd, &st) == 0;
    if (fd >= 0) close(fd);
    return ok ? (uint64_t)st.st_size : 0;
}

// No POSIX segment of that name exists (a rolled-back stage removed its stub or
// index segment, rather than only its registry entry).
bool segment_absent(const std::string &segment) {
    const int fd = shm_open(segment.c_str(), O_RDONLY, 0);
    const bool absent = fd < 0 && errno == ENOENT;
    if (fd >= 0) close(fd);
    return absent;
}

// A case unwinding after it wrote a synthetic stager PID restores its own: the
// fixture cleanup then proves ownership and removes the segment. Each site
// throws at its first stager-PID write through ScopedStagerPid::set() of a PID
// other than this process's. A site whose guard is missing leaves the segment
// to a refused cleanup (a counted failure); the names its Case acquired are
// then removed here, and a name that was already there is left alone.
void check_pid_unwind() {
    const struct { const char *base; void (*run)(const char *); } sites[] = {
        {"pididx", check_pid_restore},
        {"unfidx", check_unfilled_state},
        {"unr0idx", [](const char *base) { check_unfilled_reclaim(base, 0); }},
        {"ffidx", check_fill_failure},
    };
    for (const auto &site : sites) {
        bool caught = false;
        g_case_acquired = CaseAcquired();
        g_throw_at_pid = true;
        try { site.run(site.base); } catch (const SyntheticPidThrow &) { caught = true; }
        g_throw_at_pid = false;
        const std::string segment = std::string(private_index) + site.base;
        const bool removed = segment_absent(segment);
        CHECK(caught && removed && segment_absent(private_control));
        if (!removed) {   // the names this case acquired (rescue for RED runs)
            const CaseAcquired got = g_case_acquired;
            if (got.name_free) CHECK(segment_remove(segment.c_str(), site.base) == 0);
            if (got.control) CHECK(shm_unlink(private_control) == 0);
            if (got.lock) CHECK(sem_unlink(private_lock) == 0);
        }
    }
    std::printf("ok a case unwinding after a synthetic stager PID restores it, "
                "so its fixture cleanup removes the segment (%zu sites)\n", sizeof sites / sizeof sites[0]);
}

// A rollback may already have lost its stub. Attempt counters are not an
// ownership ledger: resetting them must not lose either exclusive creation.
void check_cleanup_recorded_ids() {
    Case c("criidx");
    if (!c.ready()) return;
    std::string why;
    const Standin available = huge_standin_available(4096, &why);
    if (available != STANDIN_AVAILABLE) {
        if (available == STANDIN_UNAVAILABLE) skip("recorded cleanup stand-in (" + why + ")");
        return;
    }
    int ids[2] = {-1, -1};
    for (int &id : ids) {
        g_shmget_n = 0;
        id = fake_shmget(IPC_PRIVATE, 4096, IPC_CREAT | IPC_EXCL | 0600);
        CHECK(id >= 0);
        if (id < 0) break;
    }
    g_shmget_n = 0;
    CHECK(segment_absent(c.segment));
    const int failures = g_fail;
    std::string err;
    {
        bwa_tests::StderrCapture cap;
        g_rmid_fail_id = ids[0];
        c.cleanup();
        g_rmid_fail_id = -1;
        err = cap.text();
    }
    const int cleanup_failures = g_fail - failures;
    g_fail = failures;
    CHECK(cleanup_failures == 1 && err.find(std::to_string(ids[0])) != std::string::npos);
    CHECK(!shm_id_gone(ids[0]) && !segment_absent(private_control));
    CHECK(ids[1] < 0 || shm_id_gone(ids[1]));   // the refusal did not stop the walk
    g_new_count = 0;
    g_new_fail_at = 1;
    c.cleanup();
    g_new_fail_at = 0;
    CHECK(g_new_count == 0);
    for (int id : ids) {
        if (id >= 0) CHECK_ID_GONE(id);   // our exact exclusive creations
    }
    CHECK(segment_absent(private_control));
    c.cleanup();
    std::printf("ok exclusive System V IDs survive attempt resets and missing stubs; cleanup retries without allocation\n");
}

// A lookup, even of a same-process segment, grants no cleanup ownership.
// Recorder exhaustion must refuse creation before a new ID can be lost.
void check_sysv_recording_guards() {
    Case c("crgidx");
    if (!c.ready()) return;
    std::string why;
    const Standin available = huge_standin_available(4096, &why);
    if (available != STANDIN_AVAILABLE) {
        if (available == STANDIN_UNAVAILABLE) skip("recording guards stand-in (" + why + ")");
        return;
    }
    int borrowed = -1;
    key_t key = IPC_PRIVATE;
    const uint64_t token = stage_token();
    for (int i = 0; i < 16 && borrowed < 0; ++i) {
        key = huge_key(token + i);
        if (key == IPC_PRIVATE) continue;
        borrowed = shmget(key, 4096, IPC_CREAT | IPC_EXCL | 0600);
        if (borrowed < 0 && errno != EEXIST) break;
    }
    CHECK(borrowed >= 0);
    if (borrowed < 0) return;
    CHECK(fake_shmget(key, 0, 0) == borrowed);
    const size_t saved = c.owned_sysv.n;
    c.owned_sysv.n = sizeof c.owned_sysv.entries / sizeof c.owned_sysv.entries[0];
    g_new_count = 0;
    g_new_fail_at = 1;
    const int overflow = fake_shmget(IPC_PRIVATE, 4096, IPC_CREAT | IPC_EXCL | 0600);
    const int overflow_errno = errno;
    g_new_fail_at = 0;
    c.owned_sysv.n = saved;
    CHECK(overflow < 0 && overflow_errno == ENOSPC && g_new_count == 0);
    if (overflow >= 0) CHECK(shmctl(overflow, IPC_RMID, NULL) == 0);
    c.cleanup();
    CHECK(!shm_id_gone(borrowed));
    // This raw exclusive create was deliberately outside the fixture recorder.
    if (!shm_id_gone(borrowed)) CHECK(shmctl(borrowed, IPC_RMID, NULL) == 0);
    std::printf("ok System V lookups grant no ownership and a full recorder refuses creation\n");
}

// Both cleanup operations must run independently. A failure is not a host
// prerequisite skip; its id/address must remain reachable for fixture retry.
void check_probe_cleanup_failures() {
    for (int mode : {1, 2, 3}) {
        Case c("pcfidx");
        if (!c.ready()) return;
        std::string why;
        const Standin available = huge_standin_available(4096, &why);
        if (available != STANDIN_AVAILABLE) {
            if (available == STANDIN_UNAVAILABLE) skip("probe cleanup stand-in (" + why + ")");
            return;
        }
        const int failures = g_fail, skips = g_skip;
        std::string err;
        int result;
        {
            bwa_tests::StderrCapture cap;
            g_probe_rmid_fail = (mode & 1) != 0;
            g_probe_detach_fail = (mode & 2) != 0;
            result = huge_standin_available(4096, &why);
            g_probe_rmid_fail = g_probe_detach_fail = false;
            err = cap.text();
        }
        const int cleanup_failures = g_fail - failures;
        g_fail = failures;
        const int id = g_probe_cleanup_id;
        void *const p = g_probe_cleanup_mapping;
        CHECK(result == STANDIN_CLEANUP_FAILED && cleanup_failures == 1 && g_skip == skips);
        CHECK(id >= 0 && err.find(std::to_string(id)) != std::string::npos);
        CHECK(err.find("IPC_RMID") != std::string::npos || !(mode & 1));
        CHECK(err.find("shmdt") != std::string::npos || !(mode & 2));
        if (mode == 1) {
            struct shmid_ds ds;
            CHECK(shmctl(id, IPC_STAT, &ds) == 0 && ds.shm_nattch == 0);
        }
        c.cleanup();
        if (mode & 2) {
            // If cleanup forgot the mapping this releases it, but fails the
            // assertion. No new attachment can reuse this address in between.
            CHECK(shmdt(p) == -1 && errno == EINVAL);
        }
        CHECK_ID_GONE(id);
    }
    std::printf("ok probe IPC_RMID and shmdt failures fail, retain ownership, and retry independently\n");
}

// The destructor's cleanup entry point must work with the next allocation
// refused. Calling it directly lets the old throwing path fail without terminate.
void check_cleanup_allocation_failure() {
    Case c("clnidx");
    if (!c.ready()) return;
    CHECK(stage(c.prefix, 0) == 0);
    bool threw = false;
    g_new_count = 0;
    g_new_fail_at = 1;
    try { c.cleanup(); }
    catch (const std::bad_alloc &) { threw = true; }
    g_new_fail_at = 0;
    const long allocations = g_new_count;
    CHECK(!threw && allocations == 0);
    CHECK(segment_absent(c.segment));
    CHECK(segment_absent(private_control));
    sem_t *s = sem_open(private_lock, 0);
    CHECK(s == SEM_FAILED && errno == ENOENT);
    if (s != SEM_FAILED) sem_close(s);
    // Retry with allocation restored, including after the old path threw while
    // holding the semaphore. No production/global registry is involved.
    c.cleanup();
    CHECK(segment_absent(c.segment) && segment_absent(private_control));
    std::printf("ok fixture cleanup refuses allocations without losing private IPC cleanup\n");
}

// Ownership comes from both the fixture's exclusive creates and the staged
// header. A changed creator or missing stage token must not authorize removal.
void check_cleanup_ownership() {
    Case c("cowidx");
    if (!c.ready()) return;
    const int rc = stage(c.prefix, 2);
    CHECK(rc == 0);
    if (rc != 0) return;
    Rw rw(c.segment);
    if (!rw.ok()) return;
    const bwa_shm_header_t original = *rw.header();
    // The creator check compares all 64 bits: a value equal to this PID only in
    // its low 32 bits is foreign.
    const struct { int slot; uint64_t value; } edits[] = {
        {0, (uint64_t)INT_MAX}, {0, 0}, {0, ((uint64_t)1 << 32) | (uint64_t)getpid()}, {1, 0}};
    for (const auto &edit : edits) {
        const int failures = g_fail;
        {
            bwa_tests::QuietStderr quiet;
            rw.header()->reserved[edit.slot] = edit.value;
            c.cleanup();
            *rw.header() = original;
        }
        const int cleanup_failures = g_fail - failures;
        g_fail = failures;
        CHECK(cleanup_failures == 1);
        CHECK(!segment_absent(c.segment) && !segment_absent(private_control));
        sem_t *s = sem_open(private_lock, 0);
        CHECK(s != SEM_FAILED);
        if (s != SEM_FAILED) sem_close(s);
    }
    // Simulate borrowed registry/lock names. They are really ours, so restoring
    // the flags afterwards is safe and permits a final leak-free cleanup.
    c.owns_control = c.owns_lock = false;
    c.cleanup();
    CHECK(segment_absent(c.segment) && !segment_absent(private_control));
    sem_t *s = sem_open(private_lock, 0);
    CHECK(s != SEM_FAILED);
    if (s != SEM_FAILED) sem_close(s);
    c.owns_control = c.owns_lock = true;
    c.cleanup();
    CHECK(segment_absent(private_control));
    s = sem_open(private_lock, 0);
    CHECK(s == SEM_FAILED && errno == ENOENT);
    if (s != SEM_FAILED) sem_close(s);
    std::printf("ok fixture cleanup requires its creator/token and preserves borrowed names\n");
}

// A refused System V removal must leave its stub and registry entry reachable;
// restoring removal then releases precisely that fixture's segment and names.
void check_cleanup_remove_failure() {
    Case c("crmidx");
    if (!c.ready()) return;
    bwa_shm_layout_t layout;
    int computed;
    {
        const DepthEnv env(0);
        bwa_tests::QuietStderr quiet;
        computed = bwa_shm_compute(c.prefix.c_str(), &layout);
    }
    CHECK(computed == 0);
    if (computed != 0) return;
    const uint64_t needed = round_to_unit(layout.total_size, g_huge_page);
    bwa_shm_layout_free(&layout);
    std::string why;
    const Standin available = huge_standin_available(needed, &why);
    if (available != STANDIN_AVAILABLE) {
        if (available == STANDIN_UNAVAILABLE) skip("cleanup System V stand-in (" + why + ")");
        return;
    }
    const int rc = stage(c.prefix, 0, NULL, /*huge=*/true);
    CHECK(rc == 0);
    if (rc != 0) return;
    bwa_shm_header_t hdr;
    const char *failed = NULL;
    segment_state(c.segment.c_str(), &hdr, &failed, false, false);
    const int id = failed == NULL && is_huge_stub(&hdr) ? huge_segment(&hdr) : -1;
    CHECK(id >= 0);
    if (id < 0) return;
    const int64_t bytes = registered_size(c.prefix);
    CHECK(bytes > 0);
    const int failures = g_fail;
    std::string err;
    {
        bwa_tests::StderrCapture cap;
        g_rmid_fail_id = id;
        c.cleanup();
        g_rmid_fail_id = -1;
        err = cap.text();
    }
    const int cleanup_failures = g_fail - failures;
    // The injected failure is expected, not a failing test run. Any missing or
    // extra failure is itself reported after restoring the counter.
    g_fail = failures;
    CHECK(cleanup_failures == 1 && err.find("fixture cleanup kept") != std::string::npos);
    CHECK(!shm_id_gone(id));
    CHECK(!segment_absent(c.segment) && !segment_absent(private_control));
    CHECK(registered_size(c.prefix) == bytes);
    sem_t *s = sem_open(private_lock, 0);
    CHECK(s != SEM_FAILED);
    if (s != SEM_FAILED) sem_close(s);
    c.cleanup();
    CHECK(shm_id_gone(id));
    // Keep the regression leak-free even with the old cleanup, which discarded
    // the stub: this id was just obtained from our stage, not a key scan.
    if (!shm_id_gone(id)) CHECK(shmctl(id, IPC_RMID, NULL) == 0);
    CHECK(segment_absent(c.segment) && segment_absent(private_control));
    s = sem_open(private_lock, 0);
    CHECK(s == SEM_FAILED && errno == ENOENT);
    if (s != SEM_FAILED) sem_close(s);
    std::printf("ok failed System V fixture cleanup keeps its stub and registry for retry\n");
}

// /dev/shm with room for the index but not its table: staged without it, with a
// warning. The boundaries: free space of exactly the index with its table stages
// both; exactly the index alone falls back; one byte less is refused.
void check_fallback_dev_shm() {
    Case c("fbidx");
    if (!c.ready()) return;
    const std::vector<uint8_t> ref = disk_table(c.prefix, D);
    uint64_t with = 0, without = 0;
    if (!sizes(c.prefix, D, &with, &without)) return;
    int rc;
    std::string err;
    g_fake_free_bytes = (long long)without - 1;   // not even the index: refused
    rc = stage(c.prefix, D, &err);
    CHECK(rc != 0 && err.find("needs") != std::string::npos);
    CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
    g_fake_free_bytes = (long long)with;          // exactly the index and its table
    rc = stage(c.prefix, D, &err);
    CHECK(rc == 0 && err.find("without the table") == std::string::npos);
    {
        Rw rw(c.segment);
        CHECK(rw.ok() && rw.meta()->tag == BWA_SHM_SEED_JUMP_TAG && segment_size(c.segment) >= with);
    }
    CHECK(test_private_shm_destroy() == 0);
    g_fake_free_bytes = (long long)without;       // exactly the index alone
    rc = stage(c.prefix, D, &err);
    CHECK(rc == 0 && err.find("without the table") != std::string::npos);
    CHECK(bwa_shm_test_complete(c.prefix.c_str()) == 1);
    CHECK(registered_size(c.prefix) == (int64_t)without);
    {
        const uint64_t got = segment_size(c.segment);
        CHECK(got >= without && got < with);
        const Got g = load(c.prefix, D, 0);
        CHECK(g.attached && !g.staged && g.depth == D && g.table == ref);
    }
    CHECK(test_private_shm_destroy() == 0);
    g_fake_free_bytes = (long long)with - 1;      // the index fits, its table does not
    rc = stage(c.prefix, D, &err);
    g_fake_free_bytes = -1;
    CHECK(rc == 0 && err.find("[W::") != std::string::npos &&
          err.find("without the table") != std::string::npos);
    CHECK(bwa_shm_test_complete(c.prefix.c_str()) == 1);
    CHECK(registered_size(c.prefix) == (int64_t)without);
    // the index alone (macOS rounds a POSIX segment up to whole pages)
    const uint64_t got = segment_size(c.segment);
    CHECK(got >= without && got < with);
    const Got g = load(c.prefix, D, 0);
    CHECK(g.attached && !g.staged && g.depth == D && g.table == ref);
    std::printf("ok /dev/shm too small for the table: staged without it, with a warning "
                "(free = with: both; = without: the index; one less: refused)\n");
}

// A 1 GB stage that cannot get the table's extra page: staged without it, its
// stub and registry entry rewritten to the index alone. One that cannot get
// even the index's pages, or cannot attach them, is rolled back with no warning,
// its error giving both page counts; with no table to leave out, the error does
// not say it is without one.
void check_fallback_huge() {
    Case c("hfbidx");
    if (!c.ready()) return;
    const std::vector<uint8_t> ref = disk_table(c.prefix, D);
    uint64_t with = 0, without = 0;
    if (!sizes(c.prefix, D, &with, &without)) return;
    const auto pages = [](uint64_t b) { return (b + g_huge_page - 1) / g_huge_page; };
    CHECK(pages(without) < pages(with));
    if (pages(without) >= pages(with)) return;
    // The largest segment this case gets is the index alone's: every stage with
    // the table is capped below its size.
    std::string why;
    const Standin available = huge_standin_available(pages(without) * g_huge_page, &why);
    if (available != STANDIN_AVAILABLE) {
        if (available == STANDIN_UNAVAILABLE) skip("1 GB stand-in stage (" + why + ")");
        return;
    }
    int rc;
    std::string err;
    // The page counts the messages give: the index alone's, and with its table.
    const std::string enomem = std::strerror(ENOMEM);
    const std::string of_without = "of " + std::to_string(pages(without)) + " x 1 GB pages";
    const std::string with_it = "(" + std::to_string(pages(with)) + " pages with it)";
    // a stand-in stage of the index alone, no cap: it must work here
    rc = stage(c.prefix, 0, &err, /*huge=*/true);
    CHECK(rc == 0);
    if (rc != 0) {
        std::fprintf(stderr, "  the 1 GB stand-in stage of the index alone failed: %s\n", err.c_str());
        return;
    }
    CHECK(test_private_shm_destroy() == 0);
    // with no table to leave out, a segment that cannot be made or attached is
    // the plain error, which does not say it is without the table
    g_shmget_cap = (long long)(pages(without) * g_huge_page) - 1;
    rc = stage(c.prefix, 0, &err, /*huge=*/true);
    g_shmget_cap = -1;
    CHECK(rc != 0 && err.find("[W::") == std::string::npos &&
          err.find("cannot create") != std::string::npos && err.find(of_without) != std::string::npos &&
          err.find("without its seed jump table") == std::string::npos &&
          err.find(enomem) != std::string::npos);
    CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
    g_shmget_n = 0;
    g_shmat_n = 0;
    g_shmat_errno = ENOMEM;
    rc = stage(c.prefix, 0, &err, /*huge=*/true);
    g_shmat_errno = 0;
    CHECK(rc != 0 && err.find("[W::") == std::string::npos &&
          err.find("cannot attach") != std::string::npos && err.find(of_without) != std::string::npos &&
          err.find("address space or mapping limit") != std::string::npos &&
          err.find("without its seed jump table") == std::string::npos &&
          err.find(enomem) != std::string::npos);
    CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
    CHECK(g_shmget_n == 1 && g_shmat_n == 1);
    for (size_t i = 0; i < g_shmget_n && i < sizeof g_shmget_ids / sizeof g_shmget_ids[0]; ++i)
        CHECK_ID_GONE(g_shmget_ids[i]);
    // too few pages even for the index alone: the retry fails too, and the stage is
    // undone, with no warning that it is staged without the table
    g_shmget_cap = (long long)(pages(without) * g_huge_page) - 1;
    rc = stage(c.prefix, D, &err, /*huge=*/true);
    CHECK(rc != 0 && err.find("[W::") == std::string::npos &&
          err.find("without the table") == std::string::npos &&
          err.find("cannot create") != std::string::npos && err.find(of_without) != std::string::npos &&
          err.find("without its seed jump table " + with_it) != std::string::npos &&
          err.find(enomem) != std::string::npos);
    CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
    // the retry makes the index alone's segment but cannot attach it: the attach
    // error alone, with no warning that it is staged without the table, and the
    // segment it made is removed with the rest of the stage
    g_shmget_cap = (long long)(pages(without) * g_huge_page);
    g_shmget_n = 0;
    g_shmat_n = 0;
    g_shmat_errno = ENOMEM;
    rc = stage(c.prefix, D, &err, /*huge=*/true);
    g_shmat_errno = 0;
    CHECK(rc != 0 && err.find("[W::") == std::string::npos &&
          err.find("without the table") == std::string::npos &&
          err.find("cannot attach") != std::string::npos && err.find(of_without) != std::string::npos &&
          err.find("address space or mapping limit") != std::string::npos &&
          err.find("without its seed jump table " + with_it) != std::string::npos &&
          err.find(enomem) != std::string::npos);
    CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
    CHECK(g_shmget_n == 1 && g_shmat_n == 1);
    // the stage's own exclusive creation
    for (size_t i = 0; i < g_shmget_n && i < sizeof g_shmget_ids / sizeof g_shmget_ids[0]; ++i)
        CHECK_ID_GONE(g_shmget_ids[i]);
    g_shmget_n = 0;
    rc = stage(c.prefix, D, &err, /*huge=*/true);
    g_shmget_cap = -1;
    CHECK(rc == 0 && err.find("[W::") != std::string::npos &&
          err.find("without the table") != std::string::npos &&
          err.find("the " + std::to_string(pages(with)) + " pages") != std::string::npos &&
          err.find("on " + std::to_string(pages(without)) + " pages") != std::string::npos);
    CHECK(registered_size(c.prefix) == (int64_t)without);
    {
        bwa_shm_header_t hdr;
        CHECK(name_state(prefix_basename(c.prefix.c_str()), &hdr) == SEG_COMPLETE);
        CHECK(hdr.total_size == without && hdr.reserved[2] == pages(without) * g_huge_page);
    }
    const Got g = load(c.prefix, D, 1);
    CHECK(g.attached && !g.staged && g.depth == D && g.table == ref);
    std::printf("ok 1 GB pool short of the table's page: staged without it on %llu pages, "
                "with a warning (stub and registry sized for it); short of those, or not "
                "attached: undone, with no warning\n",
                (unsigned long long)pages(without));
}

// A 1 GB stage whose pool reserves the table's extra page but cannot fault it
// in (a hugetlb cgroup limit is charged at fault time, refused as ENOMEM or as
// EFAULT): staged without the table, like the shmget fallback. One that cannot
// fault in even the index's pages, or cannot attach the smaller segment, is
// rolled back, as is a shmget fallback whose fault is then refused.
void check_fallback_huge_fault() {
#ifndef __linux__
    skip("1 GB fault-time fallback (MADV_POPULATE_WRITE is Linux only)");
#else
    unsigned long long saved = 0;
    for (const int code : {ENOMEM, EFAULT}) {
        Case c("hffidx");
        if (!c.ready()) return;
        const std::vector<uint8_t> ref = disk_table(c.prefix, D);
        uint64_t with = 0, without = 0;
        if (!sizes(c.prefix, D, &with, &without)) return;
        const auto pages = [](uint64_t b) { return (b + g_huge_page - 1) / g_huge_page; };
        CHECK(pages(without) < pages(with));
        if (pages(without) >= pages(with)) return;
        std::string why;
        const Standin available = huge_standin_available(pages(with) * g_huge_page, &why);
        if (available != STANDIN_AVAILABLE) {
            if (available == STANDIN_UNAVAILABLE) skip("1 GB stand-in stage (" + why + ")");
            return;
        }
        int rc;
        std::string err;
        g_populate_errno = code;
        // the fault refused even for the index alone: the retry runs, its fault
        // is refused too, and the stage is undone: the fault error alone, saying
        // it is without the table, no warning, and both segments it created
        // removed
        g_populate_cap = (long long)(pages(without) * g_huge_page) - 1;
        g_shmget_n = 0;
        rc = stage(c.prefix, D, &err, /*huge=*/true);
        CHECK(rc != 0 && err.find("[W::") == std::string::npos &&
              err.find("cannot fault in the " + std::to_string(pages(without)) + " x 1 GB pages") !=
                  std::string::npos &&
              err.find("without its seed jump table (" + std::to_string(pages(with)) +
                       " pages with it): " + std::strerror(code)) != std::string::npos);
        CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
        CHECK(g_shmget_n == 2);
        for (size_t i = 0; i < g_shmget_n && i < 2; i++) CHECK_ID_GONE(g_shmget_ids[i]);
        // the fault refused for the table's extra page, and the retry's segment
        // made but not attached (the stage's second attach): the retry's error
        // alone, no warning, and both segments removed
        g_populate_cap = (long long)(pages(without) * g_huge_page);
        g_shmget_n = 0;
        g_shmat_n = 0;
        g_shmat_errno = ENOMEM;
        g_shmat_fail_at = 2;
        rc = stage(c.prefix, D, &err, /*huge=*/true);
        g_shmat_errno = 0;
        g_shmat_fail_at = 0;
        CHECK(rc != 0 && err.find("[W::") == std::string::npos &&
              err.find("could not fault in the " + std::to_string(pages(with)) + " pages") !=
                  std::string::npos &&
              err.find("staging it without the table on " + std::to_string(pages(without)) +
                       " pages failed too: " + std::strerror(ENOMEM)) != std::string::npos);
        CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
        CHECK(g_shmget_n == 2 && g_shmat_n == 2);
        for (size_t i = 0; i < g_shmget_n && i < 2; i++) CHECK_ID_GONE(g_shmget_ids[i]);
        // too few pages for the table (the shmget fallback), and the fault then
        // refused for the index alone: the fault error, saying it is without the
        // table, and no warning that it is staged
        g_shmget_cap = (long long)(pages(without) * g_huge_page);
        g_populate_cap = (long long)(pages(without) * g_huge_page) - 1;
        g_shmget_n = 0;
        rc = stage(c.prefix, D, &err, /*huge=*/true);
        g_shmget_cap = -1;
        CHECK(rc != 0 && err.find("[W::") == std::string::npos &&
              err.find("cannot fault in the " + std::to_string(pages(without)) + " x 1 GB pages") !=
                  std::string::npos &&
              err.find("without its seed jump table (" + std::to_string(pages(with)) +
                       " pages with it): " + std::strerror(code)) != std::string::npos);
        CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
        CHECK(g_shmget_n == 1);
        for (size_t i = 0; i < g_shmget_n && i < 2; i++) CHECK_ID_GONE(g_shmget_ids[i]);
        // refused only for the table's extra page: staged without the table, the
        // larger segment removed and the smaller one kept
        g_populate_cap = (long long)(pages(without) * g_huge_page);
        g_shmget_n = 0;
        rc = stage(c.prefix, D, &err, /*huge=*/true);
        g_populate_cap = -1;
        g_populate_errno = ENOMEM;
        CHECK(rc == 0 && err.find("[W::") != std::string::npos &&
              err.find("could not fault in") != std::string::npos);
        if (rc != 0) std::fprintf(stderr, "  the fault-time fallback stage (%s) failed: %s\n",
                                  std::strerror(code), err.c_str());
        CHECK(g_shmget_n == 2);
        if (g_shmget_n == 2) CHECK(shm_id_gone(g_shmget_ids[0]) && !shm_id_gone(g_shmget_ids[1]));
        CHECK(registered_size(c.prefix) == (int64_t)without);
        {
            bwa_shm_header_t hdr;
            CHECK(name_state(prefix_basename(c.prefix.c_str()), &hdr) == SEG_COMPLETE);
            CHECK(hdr.total_size == without && hdr.reserved[2] == pages(without) * g_huge_page);
        }
        const Got g = load(c.prefix, D, 1);
        CHECK(g.attached && !g.staged && g.depth == D && g.table == ref);
        saved = pages(without);
    }
    std::printf("ok 1 GB pages reserved but the table's page refused at fault time (ENOMEM, "
                "EFAULT): staged without it on %llu pages, with a warning; refused for the "
                "index too, the smaller segment not attached, or a shmget fallback refused at "
                "fault time: undone, with no warning that it is staged\n", saved);
#endif
}

// shm -d removes a POSIX index whose seed jump probe cannot map its section
// table: the header alone says it names no 1 GB segment. The status probe
// still calls it unusable.
void check_remove_probe_unreadable() {
    Case c("rmpidx");
    if (!c.ready()) return;
    std::string err;
    const int rc = stage(c.prefix, D, &err);
    CHECK(rc == 0);
    if (rc != 0) return;
    g_probe_mmap_fail = true;
    bwa_shm_header_t hdr;
    const char *failed = NULL;
    CHECK(segment_state(c.segment.c_str(), &hdr, &failed) == SEG_BAD && failed != NULL);
    int drc;
    {
        bwa_tests::StderrCapture cap;
        drc = test_private_shm_destroy();
    }
    g_probe_mmap_fail = false;
    CHECK(drc == 0);
    CHECK(segment_absent(c.segment));
    CHECK(bwa_shm_test(c.prefix.c_str()) == 0);
    std::printf("ok a POSIX index whose seed jump probe cannot map: listed unusable, removed by shm -d\n");
}

// Write `prefix`.tsa16, the text-sampled SA a --low-memory stage reads, as
// `bwa-mem3 tsa16` does.
bool write_tsa16(const std::string &prefix) {
    char path[PATH_MAX];
    if (!FMI_search::tsa_path(path, sizeof path, prefix.c_str())) return false;
    bwa_tests::QuietStderr q;
    FMI_search fmi(prefix.c_str());
    fmi.set_low_memory(false);
    fmi.set_compact_occ(true);
    fmi.set_paired_counts(true);
    fmi.load_index(/*load_pac=*/false, /*n_threads=*/1, /*build_seed_jump=*/false);
    return fmi.tsa_build(1) >= 0 && fmi.tsa_write(path) == 0;
}

// The header of the POSIX segment `segment` (a 1 GB stage's stub).
bwa_shm_header_t stub_header(const std::string &segment) {
    bwa_shm_header_t h;
    std::memset(&h, 0, sizeof h);
    const int fd = shm_open(segment.c_str(), O_RDONLY, 0);
    CHECK(fd >= 0);
    if (fd < 0) return h;
    void *m = mmap(NULL, sizeof h, PROT_READ, MAP_SHARED, fd, 0);
    close(fd);
    CHECK(m != MAP_FAILED);
    if (m == MAP_FAILED) return h;
    std::memcpy(&h, m, sizeof h);
    munmap(m, sizeof h);
    return h;
}

// A writable view of a 1 GB stage's stub that puts back the magic and stager PID it
// found when it goes out of scope, so an exception between edits leaves the stub to
// the fixture's ownership-checked cleanup. It restores through its own mapping, never
// by reopening the name, and not at all once dismissed: a stage that reclaims the stub
// owns the name from then on.
struct StubEdit {
    bwa_shm_header_t *stub = NULL;
    uint64_t magic = 0, pid = 0;
    explicit StubEdit(const std::string &segment) {
        const int fd = shm_open(segment.c_str(), O_RDWR, 0);
        CHECK(fd >= 0);
        if (fd < 0) return;
        void *m = mmap(NULL, sizeof *stub, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        close(fd);
        CHECK(m != MAP_FAILED);
        if (m == MAP_FAILED) return;
        stub = (bwa_shm_header_t *)m;
        magic = stub->magic;
        pid = stub->reserved[0];
    }
    bool ok() const { return stub != NULL; }
    void set(const uint64_t *new_magic, const uint64_t *new_pid) const {
        if (new_magic != NULL) stub->magic = *new_magic;
        if (new_pid != NULL) stub->reserved[0] = *new_pid;
    }
    void dismiss() noexcept {
        if (stub != NULL) munmap(stub, sizeof *stub);
        stub = NULL;
    }
    ~StubEdit() {
        if (stub == NULL) return;
        stub->magic = magic;
        stub->reserved[0] = pid;
        munmap(stub, sizeof *stub);
    }
    StubEdit(const StubEdit &) = delete;
    StubEdit &operator=(const StubEdit &) = delete;
};

// What `shm -l` prints (bwa_shm_list's stdout).
std::string list_text(const Case &c) {
    const std::string path = c.dir.file("list.txt");
    std::fflush(stdout);
    const int saved = dup(STDOUT_FILENO);
    const int fd = open(path.c_str(), O_CREAT | O_TRUNC | O_WRONLY, 0600);
    CHECK(saved >= 0 && fd >= 0);
    if (saved < 0 || fd < 0) { if (saved >= 0) close(saved); if (fd >= 0) close(fd); return ""; }
    dup2(fd, STDOUT_FILENO);
    close(fd);
    bwa_shm_list();
    std::fflush(stdout);
    dup2(saved, STDOUT_FILENO);
    close(saved);
    return c.dir.read("list.txt");
}

// The 1 GB fallback and stage state in each checkpoint layout (a 1 GB stub
// records its layout): a pool short of the table's page stages the index alone
// on fewer pages, the stub naming that layout and that size, and attached runs
// build their own table; while the stub is not yet complete the stage is
// staging (its stager alive) or interrupted (dead), listed `incomplete`, and
// the next stage reclaims it, now with the table; when leaving the table out
// saves no page (as for a --low-memory stage of hg38: 6 pages either way), the
// stage fails and stages nothing.
void check_fallback_huge_layouts() {
    struct Layout { const char *name; bool compact, low_memory; uint16_t cp_layout; const char *mark; };
    const Layout layouts[] = {
        {"default", false, false, BWA_SHM_CP_LAYOUT_DEFAULT, "\n"},
        {"compact", true, false, BWA_SHM_CP_LAYOUT_COMPACT, "\tcompact\n"},
        {"low-memory", true, true, BWA_SHM_CP_LAYOUT_LOWMEM, "\tcompact\ttsa16\n"},
    };
    const auto pages = [](uint64_t b) { return (b + g_huge_page - 1) / g_huge_page; };
    // A depth-8 table (1.4 MB): the whole stage fits a System V segment where
    // its size is capped at 4 MB (macOS's default kern.sysv.shmmax).
    const int R = 8;
    for (const Layout &l : layouts) {
        Case c("hlfidx");
        if (!c.ready()) continue;
        if (l.low_memory) {
            const bool tsa = write_tsa16(c.prefix);
            CHECK(tsa);
            if (!tsa) continue;
        }
        const std::vector<uint8_t> ref = disk_table(c.prefix, R);
        uint64_t with = 0, without = 0;
        if (!sizes(c.prefix, R, &with, &without, l.compact, l.low_memory)) continue;
        CHECK(pages(without) < pages(with));
        if (pages(without) >= pages(with)) continue;
        // The largest segment this case gets is the restage's, with the table.
        std::string why;
        const Standin available = huge_standin_available(pages(with) * g_huge_page, &why);
        if (available != STANDIN_AVAILABLE) {   // a failed probe cleanup is already counted
            if (available == STANDIN_UNAVAILABLE)
                skip(std::string("1 GB stand-in stage of the ") + l.name + " layout (" + why + ")");
            continue;
        }
        const auto stage_huge = [&](int depth, std::string *err) {
            return stage(c.prefix, depth, err, /*huge=*/true, l.compact, l.low_memory);
        };
        std::string err;
        int rc = stage_huge(0, &err);   // a stand-in stage of the index alone, no cap: it must work here
        CHECK(rc == 0);
        if (rc != 0) {
            std::fprintf(stderr, "  the 1 GB stand-in stage of the %s layout's index alone failed: %s\n",
                         l.name, err.c_str());
            continue;
        }
        CHECK(test_private_shm_destroy() == 0);

        // short of the table's page: the index alone, its stub naming the layout
        g_shmget_cap = (long long)(pages(without) * g_huge_page);
        rc = stage_huge(R, &err);
        g_shmget_cap = -1;
        CHECK(rc == 0 && err.find("[W::") != std::string::npos &&
              err.find("without the table") != std::string::npos);
        bwa_shm_header_t h = stub_header(c.segment);
        CHECK(h.magic == BWA_SHM_HUGE_MAGIC && h.cp_layout == l.cp_layout &&
              h.total_size == without && h.reserved[2] == pages(without) * g_huge_page);
        CHECK(registered_size(c.prefix) == (int64_t)without);
        CHECK(list_text(c).find(std::string("\t") + std::to_string(without) + l.mark) !=
              std::string::npos);
        Got g = load(c.prefix, R, 1, 4, l.cp_layout);
        CHECK(g.attached && !g.staged && g.depth == R && g.table == ref);

        // not yet complete: staging while its stager lives, interrupted once dead
        const uint64_t zero = 0, me = (uint64_t)getpid(), dead = (uint64_t)INT_MAX;
        StubEdit edit(c.segment);
        if (!edit.ok()) continue;
        edit.set(&zero, &me);
        bwa_shm_header_t st;
        CHECK(name_state(prefix_basename(c.prefix.c_str()), &st) == SEG_STAGING);
        CHECK(bwa_shm_test_complete(c.prefix.c_str()) == 0);
        CHECK(list_text(c).find("\tincomplete\n") != std::string::npos);
        edit.set(NULL, &dead);
        CHECK(name_state(prefix_basename(c.prefix.c_str()), &st) == SEG_DEAD);
        CHECK(list_text(c).find("\tincomplete\n") != std::string::npos);
        edit.dismiss();             // the restage below owns the stub from here
        rc = stage_huge(R, &err);   // reclaimed, and restaged with the table
        CHECK(rc == 0 && err.find("reclaiming") != std::string::npos &&
              err.find("without the table") == std::string::npos);
        h = stub_header(c.segment);
        CHECK(h.magic == BWA_SHM_HUGE_MAGIC && h.cp_layout == l.cp_layout &&
              h.total_size == with && h.reserved[2] == pages(with) * g_huge_page);
        CHECK(registered_size(c.prefix) == (int64_t)with);
        g = load(c.prefix, R, 1, 4, l.cp_layout);
        CHECK(g.attached && g.staged && g.in_place && g.depth == R && g.table == ref);
        CHECK(test_private_shm_destroy() == 0);

        // leaving the table out saves no page: the stage fails, staging nothing
        uint64_t with2 = 0, without2 = 0;
        if (!sizes(c.prefix, 2, &with2, &without2, l.compact, l.low_memory)) continue;
        CHECK(pages(without2) == pages(with2));
        g_shmget_cap = (long long)((pages(with2) - 1) * g_huge_page);
        rc = stage_huge(2, &err);
        g_shmget_cap = -1;
        CHECK(rc != 0 && err.find("too few unreserved pages") != std::string::npos &&
              err.find("without the table") == std::string::npos);
        CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
        std::printf("ok 1 GB fallback, %s layout: short of the table's page, staged without it "
                    "on %llu pages (stub layout and size); incomplete while unfinished, "
                    "reclaimed with the table; no page saved: refused\n", l.name,
                    (unsigned long long)pages(without));
    }
}

}  // namespace

int main(int argc, char *argv[]) {
    if (argc != 2) {
        std::fprintf(stderr, "usage: %s <indexed-prefix>\n", argv[0]);
        return 2;
    }
    // The prefix names no file itself (only its sidecars), so resolve its
    // directory and append the base name; each sidecar must then be there.
    const std::string arg = argv[1];
    const size_t slash = arg.rfind('/');
    const std::string dir = slash == std::string::npos ? "." : slash == 0 ? "/" : arg.substr(0, slash);
    const std::string base = slash == std::string::npos ? arg : arg.substr(slash + 1);
    char resolved[PATH_MAX];
    if (base.empty() || realpath(dir.c_str(), resolved) == NULL) {
        std::fprintf(stderr, "cannot resolve the directory of %s: %s\n", argv[1],
                     base.empty() ? "no index base name" : std::strerror(errno));
        return 2;
    }
    static std::string source;
    source = std::string(resolved) + (std::strcmp(resolved, "/") == 0 ? "" : "/") + base;
    for (const char *suffix : {".ann", ".amb", ".pac", ".bwt.2bit.64"})
        if (access((source + suffix).c_str(), R_OK) != 0) {
            std::fprintf(stderr, "index file %s%s: %s\n", source.c_str(), suffix, std::strerror(errno));
            return 2;
        }
    g_source = source.c_str();
    unsetenv("BWA3_BWTSEED_JUMP");
    // An exception (an allocation, a capture) is reported and fails the run
    // once the active case has unwound: its destructor removes the case's
    // private segment, registry and lock, which an uncaught exception need not.
    try {
        check_metadata_bounds();
        check_pid_restore();
        check_cleanup_recorded_ids();
        check_sysv_recording_guards();
        check_probe_cleanup_failures();
        check_cleanup_allocation_failure();
        check_cleanup_ownership();
        check_cleanup_remove_failure();
        check_source_and_guards();
        check_unfilled_state();
        check_unfilled_reclaims();
        check_fill_failure();
        check_pid_unwind();
        check_fill_exception();
        check_fallback_dev_shm();
        check_fallback_huge();
        check_fallback_huge_fault();
        check_remove_probe_unreadable();
        check_fallback_huge_layouts();
    } catch (const std::exception &e) {
        ++g_fail;
        std::fprintf(stderr, "FAIL: exception: %s\n", e.what());
    } catch (...) {
        ++g_fail;
        std::fprintf(stderr, "FAIL: unknown exception\n");
    }
    std::printf("shm_seed_jump_test: %d passed, %d failed, %d skipped\n", g_pass, g_fail, g_skip);
    return g_fail == 0 ? 0 : 1;
}
