/* Index-only fallbacks must have exactly the depth-zero layout, including its
 * smaller section directory. Generate an index and pad its annotation across a
 * 4 KiB boundary; no checked-in fixture or host registry is used.
 * Usage: shm_fallback_layout_test (no arguments).
 */
#define bwa_shm_stage test_layout_shm_stage
#define bwa_shm_destroy test_layout_shm_destroy
#include "bwa_shm.h"
#include "FMI_search.h"
#include "bwa.h"
#include "framework/scoped_env.h"
#include "framework/stderr_capture.h"
#include "framework/temp_dir.h"

#include <cerrno>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#include <fcntl.h>
#include <semaphore.h>
#include <string>
#include <sys/ipc.h>
#include <sys/mman.h>
#include <sys/shm.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

// Arm only immediately before the actual diagnostic capture in the cleanup
// regression; the one-shot failure leaves exception-path teardown operational.
static thread_local bool fail_capture_allocation = false;
void *operator new(std::size_t n) {
    if (fail_capture_allocation) {
        fail_capture_allocation = false;
        throw std::bad_alloc();
    }
    if (void *p = std::malloc(n ? n : 1)) return p;
    throw std::bad_alloc();
}
void *operator new[](std::size_t n) { return operator new(n); }
void operator delete(void *p) noexcept { std::free(p); }
void operator delete[](void *p) noexcept { std::free(p); }

static int passed = 0, failed = 0, skipped = 0;
#define CHECK(c) do { \
    if (c) ++passed; \
    else { ++failed; std::fprintf(stderr, "FAIL line %d: %s\n", __LINE__, #c); } \
} while (0)

static char control_name[32], lock_name[32], index_prefix[32];
static uint64_t free_bytes = 0, shmget_limit = UINT64_MAX, populate_limit = UINT64_MAX;
static int populate_error = ENOMEM;
// Ownership belongs to the fixture, including probes performed before staging.
// Reserve before creation, so allocation failure or overflow cannot lose an ID.
struct OwnedSysV {
    struct Entry { int id; void *mapping; bool removed, probe; } entries[8];
    size_t n = 0;
    bool has_capacity() const noexcept { return n < sizeof entries / sizeof entries[0]; }
    int create(key_t key, size_t bytes, int flags, bool probe = false) noexcept {
        const bool exclusive = key == IPC_PRIVATE || (flags & (IPC_CREAT | IPC_EXCL)) == (IPC_CREAT | IPC_EXCL);
        if (exclusive && !has_capacity()) { errno = ENOSPC; return -1; }
        const int id = shmget(key, bytes, flags);
        if (id >= 0 && exclusive) entries[n++] = {id, (void *)-1, false, probe};
        return id;
    }
    bool cleanup(size_t begin = 0, bool refuse_rmid = false) noexcept;
};
static OwnedSysV *owned_sysv = NULL;
// Probe faults refuse the operation before side effects and identify only the
// exact test-owned resource, so a RED test can rescue its own failed cleanup.
static bool probe_fail_rmid = false, probe_fail_detach = false;
// Declared after Ipc: restore real teardown before its destructor on unwind.
struct ProbeFaultState {
    const bool rmid = probe_fail_rmid, detach = probe_fail_detach;
    ProbeFaultState() noexcept = default;
    ~ProbeFaultState() noexcept {
        probe_fail_rmid = rmid;
        probe_fail_detach = detach;
    }
};
static int probe_id = -1;
static void *probe_mapping = (void *)-1;
static bool probe_detached = true;
static int probe_rmid(int id) {
    probe_id = id;
    if (probe_fail_rmid) { errno = EPERM; return -1; }
    return shmctl(id, IPC_RMID, NULL);
}
static int probe_detach(void *p) {
    probe_mapping = p;
    if (probe_fail_detach) { errno = EINVAL; return -1; }
    const int rc = shmdt(p);
    if (rc == 0) probe_detached = true;
    return rc;
}
static int capacity(const char *, struct statvfs *v) {
    std::memset(v, 0, sizeof *v);
    v->f_frsize = 4096;
    v->f_bavail = free_bytes / 4096;
    return 0;
}
static int limited_shmget(key_t key, size_t size, int flags) {
    if (size > shmget_limit) { errno = ENOMEM; return -1; }
    if (owned_sysv == NULL) { errno = EINVAL; return -1; }
    return owned_sysv->create(key, size, flags);
}
[[maybe_unused]] static int limited_populate(void *, size_t len) {
    if (len > populate_limit) { errno = populate_error; return -1; }
    return 0;
}
static bool not_amd() { return false; }
static int not_forced() { return 0; }
#define BWA_SHM_STATVFS capacity
#define BWA_SHM_SHMGET limited_shmget
#define BWA_SHM_POPULATE limited_populate
#define BWA_SHM_HUGE_FLAGS 0
#define BWA_SHM_HUGE_PAGE 4096ull
#define BWA_SHM_HOST_IS_AMD not_amd
#define BWA_SHM_RMID_FORCED not_forced
#undef BWA_SHM_CTL_NAME
#undef BWA_SHM_LOCK_NAME
#undef BWA_SHM_IDX_PREFIX
#define BWA_SHM_CTL_NAME control_name
#define BWA_SHM_LOCK_NAME lock_name
#define BWA_SHM_IDX_PREFIX index_prefix
#include "framework/shm_no_legacy_names.h"
#include "../src/bwa_shm.cpp"
#undef bwa_shm_stage
#undef bwa_shm_destroy

// Remove while still attached, then detach independently. Retire removed IDs
// rather than retrying them after reuse; retain failed IDs and mappings.
bool OwnedSysV::cleanup(size_t begin, bool refuse_rmid) noexcept {
    bool ok = true;
    for (size_t i = begin; i < n; ++i) {
        Entry &e = entries[i];
        if (!e.removed) {
            struct shmid_ds ds;
            const int rc = shmctl(e.id, IPC_STAT, &ds);
            if (rc != 0 && (errno == EINVAL || errno == EIDRM)) e.removed = true;
            else if (rc == 0 && ds.shm_cpid == getpid() && !refuse_rmid &&
                     (e.probe ? probe_rmid(e.id) : shmctl(e.id, IPC_RMID, NULL)) == 0) e.removed = true;
            else {
                ok = false;
                const char *why = rc == 0 && ds.shm_cpid != getpid() ? "creator is not this process" :
                    refuse_rmid ? "removal refused by test" : std::strerror(errno);
                std::fprintf(stderr, "FAIL: fixture cleanup kept System V id %d (%s: %s)\n",
                             e.id, rc != 0 ? "IPC_STAT" : "IPC_RMID", why);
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
    return ok;
}

namespace {
uint64_t pages(uint64_t n) { return (n + 4095) / 4096 * 4096; }

void skip(const std::string &why) {
    ++skipped;
    std::printf("SKIP: %s\n", why.c_str());
}

// Probe native IPC, not the stager's injected allocation/persistence verdicts.
// Cleanup-only cases do not need a segment to survive the stager's detach.
enum Standin { STANDIN_UNAVAILABLE, STANDIN_AVAILABLE, STANDIN_CLEANUP_FAILED };
Standin huge_standin_available(uint64_t bytes, std::string *why, bool persistent = true) {
    if (persistent) {
        const int forced = rmid_forced();
#ifdef __linux__
        const bool linux_host = true;
#else
        const bool linux_host = false;
#endif
        if (forced != 0 && !(forced < 0 && !linux_host)) {
            *why = std::string("kernel.shm_rmid_forced ") +
                (forced > 0 ? "=1" : "cannot be read") + " on this host";
            return STANDIN_UNAVAILABLE;
        }
    }
    const bool can_record = owned_sysv != NULL && owned_sysv->has_capacity();
    CHECK(can_record);
    if (!can_record) return STANDIN_CLEANUP_FAILED;
    const int id = owned_sysv->create(IPC_PRIVATE, (size_t)bytes, IPC_CREAT | 0600, true);
    if (id < 0) {
        *why = "no System V segment of " + std::to_string(bytes) + " bytes here (shmget: " +
            std::strerror(errno) + ")";
        return STANDIN_UNAVAILABLE;
    }
    void *p = shmat(id, NULL, 0);
    const int at_errno = errno;
    probe_id = id;
    probe_mapping = p;
    probe_detached = p == (void *)-1;
    owned_sysv->entries[owned_sysv->n - 1].mapping = p;
    const bool cleaned = owned_sysv->cleanup(owned_sysv->n - 1);
    CHECK(cleaned);
    if (!cleaned) return STANDIN_CLEANUP_FAILED;
    if (p == (void *)-1) {
        *why = std::string("a System V segment cannot be attached here (shmat: ") +
            std::strerror(at_errno) + ")";
        return STANDIN_UNAVAILABLE;
    }
    return STANDIN_AVAILABLE;
}

bool compute(const std::string &prefix, bool compact, bool low_memory, const char *depth,
             bwa_shm_layout_t *l) {
    const bwa_tests::ScopedEnv env("BWA3_BWTSEED_JUMP", depth);
    const int rc = bwa_shm_compute(prefix.c_str(), l, false, -1, 1, compact, low_memory);
    CHECK(rc == 0);
    return rc == 0;
}

// Private IPC names, all exclusively claimed before any stage. Cleanup uses
// only nonallocating calls and never invokes the production destroy walker.
struct Ipc {
    bwa_tests::TempDir dir{"sfl"};
    OwnedSysV sysv;
    std::string segment;
    bool owns_control = false, owns_lock = false, ready = false;
    bool fail_cleanup_map = false, fail_cleanup_unlink = false, fail_cleanup_rmid = false;
    Ipc() {
        const std::string token = dir.path().substr(dir.path().rfind('.') + 1);
        std::snprintf(control_name, sizeof control_name, "/fl%sc", token.c_str());
        std::snprintf(lock_name, sizeof lock_name, "/fl%sl", token.c_str());
        std::snprintf(index_prefix, sizeof index_prefix, "/fl%s-", token.c_str());
        segment = std::string(index_prefix) + "idx";
        const int fd = shm_open(control_name, O_CREAT | O_EXCL | O_RDWR, 0600);
        owns_control = fd >= 0;
        if (fd >= 0) close(fd);
        sem_t *s = sem_open(lock_name, O_CREAT | O_EXCL, 0600, 1);
        owns_lock = s != SEM_FAILED;
        if (owns_lock) sem_close(s);
        const int seg = shm_open(segment.c_str(), O_RDONLY, 0);
        const bool absent = seg < 0 && errno == ENOENT;
        if (seg >= 0) close(seg);
        CHECK(owns_control && owns_lock && absent);
        ready = owns_control && owns_lock && absent;
        owned_sysv = &sysv;
    }
    // False leaves the registry and lock naming an unreadable, foreign or
    // unremoved segment. Successful partial cleanup is safe to retry.
    bool cleanup() noexcept {
        if (!sysv.cleanup(0, fail_cleanup_rmid)) return false;
        if (ready) {
            const int fd = shm_open(segment.c_str(), O_RDONLY, 0);
            if (fd < 0) {
                if (errno != ENOENT) return false;
            } else {
                struct stat st;
                if (fstat(fd, &st) != 0 || st.st_size < (off_t)sizeof(bwa_shm_header_t)) {
                    close(fd);
                    return false;
                }
                // Darwin POSIX shm objects do not support pread (ESPIPE).
                void *p = fail_cleanup_map ? MAP_FAILED :
                    mmap(NULL, sizeof(bwa_shm_header_t), PROT_READ, MAP_SHARED, fd, 0);
                if (p == MAP_FAILED) { close(fd); return false; }
                bwa_shm_header_t h;
                std::memcpy(&h, p, sizeof h);
                const bool unmapped = munmap(p, sizeof h) == 0;
                const bool closed = close(fd) == 0;
                if (!unmapped || !closed || h.reserved[0] != (uint64_t)getpid()) return false;
                if (fail_cleanup_unlink || (shm_unlink(segment.c_str()) != 0 && errno != ENOENT)) return false;
            }
            ready = false;
        }
        if (owns_control) {
            if (shm_unlink(control_name) != 0 && errno != ENOENT) return false;
            owns_control = false;
        }
        if (owns_lock) {
            if (sem_unlink(lock_name) != 0 && errno != ENOENT) return false;
            owns_lock = false;
        }
        return true;
    }
    ~Ipc() {
        const bool ok = cleanup();
        CHECK(ok);
        if (!ok) std::fprintf(stderr, "IPC cleanup failed: segment=%s registry=%s lock=%s\n",
                              segment.c_str(), control_name, lock_name);
        owned_sysv = NULL;
    }
};

// A refused removal must not suppress detach; a refused detach must retain its
// address even after RMID succeeds. Neither failure is an availability SKIP.
void check_probe_cleanup_failures(int fail_capture_mode = -1) {
    for (int mode = 0; mode < 3; ++mode) {
        // Another mode's prerequisite skip must not excuse a missing unwind.
        if (fail_capture_mode >= 0 && mode != fail_capture_mode) continue;
        Ipc ipc;
        if (!ipc.ready) return;
        std::string why;
        const Standin initial = huge_standin_available(4096, &why, mode == 0);
        if (initial != STANDIN_AVAILABLE) {
            if (initial == STANDIN_UNAVAILABLE) skip("probe cleanup System V stand-in (" + why + ")");
            continue;
        }
        const ProbeFaultState restore_faults;
        probe_fail_rmid = mode != 1;
        probe_fail_detach = mode != 0;
        const int before_failed = failed, before_skipped = skipped;
        Standin available;
        std::string diagnostic;
        {
            bwa_tests::StderrCapture capture;
            available = huge_standin_available(4096, &why, mode == 0);
            if (mode == fail_capture_mode) fail_capture_allocation = true;
            diagnostic = capture.text();
        }
        const bool reported_failure = failed > before_failed;
        failed = before_failed;  // the injected cleanup errors above are expected
        CHECK(available == STANDIN_CLEANUP_FAILED);
        CHECK(reported_failure);
        CHECK(skipped == before_skipped);
        const int id = probe_id;
        CHECK(id >= 0 && probe_mapping != (void *)-1);
        CHECK(diagnostic.find("id " + std::to_string(id)) != std::string::npos);
        CHECK(diagnostic.find(probe_fail_rmid ? "IPC_RMID" : "shmdt") != std::string::npos);
        if (probe_fail_rmid) {
            struct shmid_ds ds;
            const bool live = shmctl(id, IPC_STAT, &ds) == 0;
            CHECK(live);
            if (live) CHECK(ds.shm_nattch == (mode == 0 ? 0u : 1u));
        }
        CHECK(!ipc.cleanup());
        const int ctl = shm_open(control_name, O_RDONLY, 0);
        CHECK(ctl >= 0);
        if (ctl >= 0) close(ctl);
        sem_t *s = sem_open(lock_name, 0);
        CHECK(s != SEM_FAILED);
        if (s != SEM_FAILED) sem_close(s);
        probe_fail_rmid = probe_fail_detach = false;
        CHECK(ipc.cleanup());
        struct shmid_ds ds;
        CHECK(probe_detached);
        CHECK(shmctl(id, IPC_STAT, &ds) != 0 && (errno == EINVAL || errno == EIDRM));
        // Rescue only this regression's exact owned resources when proving RED.
        if (shmctl(id, IPC_STAT, &ds) == 0 && ds.shm_cpid == getpid())
            CHECK(shmctl(id, IPC_RMID, NULL) == 0);
        if (!probe_detached) CHECK(probe_detach(probe_mapping) == 0);
    }
}

// Exercise the actual helper's capture.text() allocation in each fault mode,
// then inspect its native resources after all fixture destructors have run.
void check_probe_cleanup_unwind() {
    for (int mode = 0; mode < 3; ++mode) {
        const int before_failed = failed, before_skipped = skipped;
        bool caught = false;
        try {
            check_probe_cleanup_failures(mode);
        } catch (const std::bad_alloc &) {
            caught = true;
        }
        if (!caught) {
            CHECK(skipped > before_skipped);
            continue;
        }
        const bool only_injected_failure = failed == before_failed + 1;
        failed = before_failed;
        CHECK(only_injected_failure);
        CHECK(!fail_capture_allocation);
        CHECK(!probe_fail_rmid && !probe_fail_detach);
        const int id = probe_id;
        struct shmid_ds ds;
        CHECK(probe_detached);
        CHECK(shmctl(id, IPC_STAT, &ds) != 0 && (errno == EINVAL || errno == EIDRM));
        const int ctl = shm_open(control_name, O_RDONLY, 0);
        CHECK(ctl < 0 && errno == ENOENT);
        if (ctl >= 0) close(ctl);
        sem_t *s = sem_open(lock_name, 0);
        CHECK(s == SEM_FAILED && errno == ENOENT);
        if (s != SEM_FAILED) sem_close(s);
        // RED/mutant rescue uses only the exact resources this helper created.
        probe_fail_rmid = probe_fail_detach = fail_capture_allocation = false;
        if (shmctl(id, IPC_STAT, &ds) == 0 && ds.shm_cpid == getpid())
            CHECK(shmctl(id, IPC_RMID, NULL) == 0);
        if (!probe_detached) CHECK(probe_detach(probe_mapping) == 0);
        if (ctl >= 0) CHECK(shm_unlink(control_name) == 0);
        if (s != SEM_FAILED) CHECK(sem_unlink(lock_name) == 0);
    }
}

// A same-process nonexclusive lookup does not transfer cleanup ownership.
void check_lookup_not_owned() {
    Ipc ipc;
    if (!ipc.ready) return;
    const key_t key = ftok(ipc.dir.path().c_str(), 17);
    CHECK(key != (key_t)-1);
    if (key == (key_t)-1) return;
    const int id = shmget(key, 4096, IPC_CREAT | IPC_EXCL | 0600);
    if (id < 0) {
        skip(std::string("lookup ownership fixture (exclusive shmget: ") + std::strerror(errno) + ")");
        return;
    }
    shmget_limit = UINT64_MAX;
    CHECK(limited_shmget(key, 0, 0600) == id);
    CHECK(ipc.cleanup());
    struct shmid_ds ds;
    const bool exists = shmctl(id, IPC_STAT, &ds) == 0;
    CHECK(exists);
    if (exists) {
        CHECK(ds.shm_cpid == getpid());
        if (ds.shm_cpid == getpid()) CHECK(shmctl(id, IPC_RMID, NULL) == 0);
    }
}

// Explicitly check names after the destructor, so a silent ownership-read
// failure cannot leave an orphaned index while the test still exits zero.
void check_after_scope_cleanup() {
    std::string segment, control, lock;
    {
        Ipc ipc;
        if (!ipc.ready) return;
        segment = ipc.segment;
        control = control_name;
        lock = lock_name;
        const int fd = shm_open(segment.c_str(), O_CREAT | O_EXCL | O_RDWR, 0600);
        CHECK(fd >= 0);
        if (fd < 0) return;
        const bool sized = ftruncate(fd, sizeof(bwa_shm_header_t)) == 0;
        CHECK(sized);
        void *p = sized ? mmap(NULL, sizeof(bwa_shm_header_t), PROT_READ | PROT_WRITE,
                              MAP_SHARED, fd, 0) : MAP_FAILED;
        CHECK(p != MAP_FAILED);
        if (!sized || p == MAP_FAILED) {
            CHECK(close(fd) == 0);
            CHECK(shm_unlink(segment.c_str()) == 0);  // exclusively created above
            return;
        }
        bwa_shm_header_t h = {};
        h.reserved[0] = (uint64_t)getpid();
        std::memcpy(p, &h, sizeof h);
        CHECK(munmap(p, sizeof h) == 0);
        CHECK(close(fd) == 0);
    }
    const int fd = shm_open(segment.c_str(), O_RDONLY, 0);
    CHECK(fd < 0 && errno == ENOENT);
    if (fd >= 0) { close(fd); CHECK(shm_unlink(segment.c_str()) == 0); }
    const int ctl = shm_open(control.c_str(), O_RDONLY, 0);
    CHECK(ctl < 0 && errno == ENOENT);
    if (ctl >= 0) { close(ctl); CHECK(shm_unlink(control.c_str()) == 0); }
    sem_t *s = sem_open(lock.c_str(), 0);
    CHECK(s == SEM_FAILED && errno == ENOENT);
    if (s != SEM_FAILED) { sem_close(s); CHECK(sem_unlink(lock.c_str()) == 0); }
}

bool write_cleanup_header(int fd, uint64_t pid) {
    struct stat st;
    const bool sized = fstat(fd, &st) == 0 &&
        (st.st_size >= (off_t)sizeof(bwa_shm_header_t) || ftruncate(fd, sizeof(bwa_shm_header_t)) == 0);
    CHECK(sized);
    if (!sized) return false;
    void *p = mmap(NULL, sizeof(bwa_shm_header_t), PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    CHECK(p != MAP_FAILED);
    if (p == MAP_FAILED) return false;
    bwa_shm_header_t h = {};
    h.reserved[0] = pid;
    std::memcpy(p, &h, sizeof h);
    const bool unmapped = munmap(p, sizeof h) == 0;
    CHECK(unmapped);
    return unmapped;
}

void check_cleanup_failures() {
    // Short header, foreign owner, failed map/unlink, refused SysV removal, and an
    // owner equal to this PID only in its low 32 bits: each must retain all names,
    // then permit a successful cleanup retry.
    for (int mode = 0; mode < 6; ++mode) {
        Ipc ipc;
        if (!ipc.ready) return;
        std::string why;
        if (mode == 4) {
            const Standin available = huge_standin_available(4096, &why, false);
            if (available != STANDIN_AVAILABLE) {
                if (available == STANDIN_UNAVAILABLE) skip("cleanup System V stand-in (" + why + ")");
                continue;
            }
        }
        const int fd = shm_open(ipc.segment.c_str(), O_CREAT | O_EXCL | O_RDWR, 0600);
        CHECK(fd >= 0);
        if (fd < 0) continue;
        const uint64_t owner = mode == 1 ? (uint64_t)getpid() + 1 :
            mode == 5 ? ((uint64_t)1 << 32) | (uint64_t)getpid() : (uint64_t)getpid();
        if (mode != 0 && !write_cleanup_header(fd, owner)) {
            CHECK(close(fd) == 0);
            CHECK(shm_unlink(ipc.segment.c_str()) == 0);  // exclusively created above
            continue;
        }
        ipc.fail_cleanup_map = mode == 2;
        ipc.fail_cleanup_unlink = mode == 3;
        int id = -1;
        if (mode == 4) {
            shmget_limit = UINT64_MAX;
            id = limited_shmget(IPC_PRIVATE, 4096, IPC_CREAT | 0600);
            CHECK(id >= 0);
            if (id < 0) { close(fd); continue; }
            ipc.fail_cleanup_rmid = true;
        }
        CHECK(!ipc.cleanup());
        const int seg = shm_open(ipc.segment.c_str(), O_RDONLY, 0);
        CHECK(seg >= 0);
        if (seg >= 0) close(seg);
        const int ctl = shm_open(control_name, O_RDONLY, 0);
        CHECK(ctl >= 0);
        if (ctl >= 0) close(ctl);
        sem_t *s = sem_open(lock_name, 0);
        CHECK(s != SEM_FAILED);
        if (s != SEM_FAILED) sem_close(s);
        ipc.fail_cleanup_map = ipc.fail_cleanup_unlink = ipc.fail_cleanup_rmid = false;
        const bool repaired = write_cleanup_header(fd, (uint64_t)getpid());
        CHECK(close(fd) == 0);
        if (!repaired) CHECK(shm_unlink(ipc.segment.c_str()) == 0);  // exclusively created above
        CHECK(ipc.cleanup());
        CHECK(ipc.cleanup());  // already removed IDs must not be acted on twice
        if (id >= 0) {
            struct shmid_ds ds;
            CHECK(shmctl(id, IPC_STAT, &ds) != 0 && (errno == EINVAL || errno == EIDRM));
        }
    }
    // A partially initialized fixture owns only one metadata object and must
    // leave an unclaimed index name alone, even when its header is unreadable.
    for (int mode = 0; mode < 2; ++mode) {
        Ipc ipc;
        if (!ipc.ready) return;
        const int fd = shm_open(ipc.segment.c_str(), O_CREAT | O_EXCL | O_RDWR, 0600);
        CHECK(fd >= 0);
        if (fd < 0) continue;
        CHECK(close(fd) == 0);
        ipc.ready = false;
        if (mode == 0) {
            CHECK(shm_unlink(control_name) == 0);
            ipc.owns_control = false;
        } else {
            CHECK(sem_unlink(lock_name) == 0);
            ipc.owns_lock = false;
        }
        CHECK(ipc.cleanup());
        const int seg = shm_open(ipc.segment.c_str(), O_RDONLY, 0);
        CHECK(seg >= 0);
        if (seg >= 0) close(seg);
        CHECK(shm_unlink(ipc.segment.c_str()) == 0);
    }
}

void same_layout(const bwa_shm_layout_t &got, const bwa_shm_layout_t &want) {
    CHECK(got.total_size == want.total_size);
    CHECK(got.n_sections == want.n_sections);
    CHECK(got.seed_jump_sec == want.seed_jump_sec);
    CHECK(got.seed_jump_depth == want.seed_jump_depth);
    if (got.n_sections != want.n_sections) return;
    for (uint32_t i = 0; i < want.n_sections; ++i) {
        CHECK(got.sections[i].kind == want.sections[i].kind);
        CHECK(got.sections[i].offset == want.sections[i].offset);
        CHECK(got.sections[i].size == want.sections[i].size);
    }
}

// Check the published header, directory and every section against the separately
// packed depth-zero oracle, not just the segment's size or completion state.
// False means inspection stopped before a potentially unsafe raw read or attach,
// including when the published header or directory differs from the oracle.
bool check_segment(const std::string &prefix, const Ipc &ipc, const bwa_shm_layout_t &want,
                   const uint8_t *packed, bool huge, int expected_layout) {
    const int fd = shm_open(ipc.segment.c_str(), O_RDONLY, 0);
    CHECK(fd >= 0);
    if (fd < 0) return false;
    struct stat st;
    const bool stat_ok = fstat(fd, &st) == 0;
    CHECK(stat_ok);
    if (!stat_ok) { close(fd); return false; }
    const bool has_header = st.st_size >= (off_t)sizeof(bwa_shm_header_t);
    CHECK(has_header);
    if (!has_header) { close(fd); return false; }
    const uint64_t logical_size = huge ? sizeof(bwa_shm_header_t) : want.total_size;
#ifdef __APPLE__
    // Darwin reports the POSIX object's VM-page-rounded size after ftruncate.
    const uint64_t vm_page = (uint64_t)sysconf(_SC_PAGESIZE);
    CHECK((uint64_t)st.st_size == (logical_size + vm_page - 1) / vm_page * vm_page);
#else
    CHECK((uint64_t)st.st_size == logical_size);
#endif
    void *stub = mmap(NULL, (size_t)st.st_size, PROT_READ, MAP_SHARED, fd, 0);
    close(fd);
    CHECK(stub != MAP_FAILED);
    if (stub == MAP_FAILED) return false;
    const bwa_shm_header_t *h = (const bwa_shm_header_t *)stub;
    const void *data = stub;
    uint64_t data_bytes = (uint64_t)st.st_size;
    if (huge) {
        // An invalid stub stops inspection before its System V ID is looked up or
        // attached: the ID would come from a stub nobody checked.
        const bool stub_magic_ok = h->magic == BWA_SHM_HUGE_MAGIC;
        const bool stub_size_ok = h->total_size == want.total_size;
        const bool stub_version_ok = h->version == BWA_SHM_VERSION;
        const bool stub_layout_ok = h->cp_layout == BWA_SHM_CP_LAYOUT_DEFAULT;
        const bool stub_pages_ok = h->reserved[2] == pages(want.total_size);
        CHECK(stub_magic_ok);
        CHECK(stub_size_ok);
        CHECK(stub_version_ok);
        CHECK(stub_layout_ok);
        CHECK(stub_pages_ok);
        if (!(stub_magic_ok && stub_size_ok && stub_version_ok && stub_layout_ok && stub_pages_ok)) {
            CHECK(munmap(stub, (size_t)st.st_size) == 0);
            return false;
        }
        struct shmid_ds ds;
        const int id = (int)(h->reserved[3] - 1);
        const bool stat_segment = shmctl(id, IPC_STAT, &ds) == 0;
        CHECK(stat_segment);
        if (!stat_segment) { CHECK(munmap(stub, (size_t)st.st_size) == 0); return false; }
        data_bytes = ds.shm_segsz;
        data = shmat(id, NULL, SHM_RDONLY);
        CHECK(data != (void *)-1);
    }
    const bool covers_layout = data_bytes >= sizeof(bwa_shm_header_t) &&
        data_bytes >= want.total_size && want.total_size >= sizeof(bwa_shm_header_t) &&
        want.n_sections <= sizeof want.sections / sizeof want.sections[0] &&
        want.n_sections <= (want.total_size - sizeof(bwa_shm_header_t)) / sizeof(bwa_shm_section_t);
    CHECK(covers_layout);
    if (!covers_layout || data == (void *)-1) {
        if (huge && data != (void *)-1) CHECK(shmdt(data) == 0);
        CHECK(munmap(stub, (size_t)st.st_size) == 0);
        return false;
    }
    bool payload_safe = true;
    if (data != (void *)-1) {
        h = (const bwa_shm_header_t *)data;
        // A header or directory that differs from the oracle stops inspection: the
        // payload offsets and the attach would follow a layout nobody checked.
        const bool magic_ok = h->magic == BWA_SHM_MAGIC;
        const bool size_ok = h->total_size == want.total_size;
        const bool version_ok = h->version == BWA_SHM_VERSION;
        const bool layout_ok = h->cp_layout == expected_layout;
        const bool count_ok = h->n_sections == want.n_sections;
        CHECK(magic_ok);
        CHECK(size_ok);
        CHECK(version_ok);
        CHECK(layout_ok);
        CHECK(count_ok);
        const bool header_ok = magic_ok && size_ok && version_ok && layout_ok && count_ok;
        const bool directory_ok = header_ok &&
            std::memcmp((const uint8_t *)data + sizeof *h, want.sections,
                        want.n_sections * sizeof(bwa_shm_section_t)) == 0;
        if (header_ok) CHECK(directory_ok);
        if (!directory_ok) {
            if (huge) CHECK(shmdt(data) == 0);
            CHECK(munmap(stub, (size_t)st.st_size) == 0);
            return false;
        }
        for (uint32_t i = 0; i < want.n_sections; ++i) {
            const bwa_shm_section_t &s = want.sections[i];
            const bool in_bounds = s.offset <= want.total_size && s.size <= want.total_size - s.offset &&
                (s.kind != BWA_SHM_SEC_BNS_STRUCT || s.size == sizeof(bntseq_t)) &&
                (s.kind != BWA_SHM_SEC_BNS_ANNS || s.size % sizeof(bntann1_t) == 0);
            CHECK(in_bounds);
            if (!in_bounds) { payload_safe = false; continue; }
            const uint8_t *got = (const uint8_t *)data + s.offset;
            const uint8_t *expected = packed + s.offset;
            // BNS pointer values are process-private and are repatched on attach.
            if (s.kind == BWA_SHM_SEC_BNS_STRUCT) {
                bntseq_t a, b;
                std::memcpy(&a, got, sizeof a);
                std::memcpy(&b, expected, sizeof b);
                CHECK(a.l_pac == b.l_pac && a.n_seqs == b.n_seqs && a.seed == b.seed &&
                      a.n_holes == b.n_holes && a.pos2rid_bucket == NULL);
            } else if (s.kind == BWA_SHM_SEC_BNS_ANNS) {
                for (size_t j = 0; j < s.size; j += sizeof(bntann1_t))
                    CHECK(std::memcmp(got + j, expected + j, offsetof(bntann1_t, name)) == 0);
            } else {
                if (s.kind == BWA_SHM_SEC_SEED_JUMP) {
                    CHECK(s.size >= sizeof(bwa_shm_seed_jump_meta_t));
                    if (s.size >= sizeof(bwa_shm_seed_jump_meta_t)) {
                        const auto *meta = (const bwa_shm_seed_jump_meta_t *)got;
                        CHECK(__atomic_load_n(&meta->tag, __ATOMIC_ACQUIRE) == BWA_SHM_SEED_JUMP_TAG);
                        CHECK(meta->depth == 4 && meta->depth == want.seed_jump_depth);
                        CHECK(meta->entry_bytes == 16);
                        CHECK(meta->n_entries == 340);  // 4 + 16 + 64 + 256
                        CHECK(meta->reference_seq_len == 641);  // 320 bases, both strands + sentinel
                    }
                }
                CHECK(std::memcmp(got, expected, (size_t)s.size) == 0);
            }
        }
        if (huge) CHECK(shmdt(data) == 0);
    }
    CHECK(munmap(stub, (size_t)st.st_size) == 0);
    if (!payload_safe) return false;
    size_t len = 0, map_len = 0;
    uint8_t *attached = bwa_shm_attach(prefix.c_str(), &len, &map_len, false, expected_layout);
    CHECK(attached != NULL);
    if (attached != NULL) {
        CHECK(len == want.total_size);
        bwa_shm_detach(attached, map_len);
    }
    return true;
}

// Malformed objects are parent-owned. A protected oracle makes any attempt to
// inspect payloads observable in the child, before it can read beyond the map.
void check_short_mappings() {
    const long page_size = sysconf(_SC_PAGESIZE);
    CHECK(page_size > 0);
    if (page_size <= 0) return;
    const size_t page = (size_t)page_size;
    void *inaccessible = mmap(NULL, page, PROT_NONE, MAP_PRIVATE | MAP_ANON, -1, 0);
    CHECK(inaccessible != MAP_FAILED);
    if (inaccessible == MAP_FAILED) return;
    // Modes 10-16 publish a header or directory that differs from the oracle, each
    // changing one header field or the directory while the mapping covers the layout.
    // Modes 17-21 publish a valid segment behind a huge stub with one wrong field.
    static const char *const what[] = {
        "short header", "short mapping", "huge short header", "huge short mapping",
        "short directory", "huge short directory", "section past the mapping", "oversized section",
        "BNS struct size", "BNS annotation size", "no sections", "other section size",
        "other checkpoint layout", "wrong magic", "other version", "other total size",
        "huge other section size", "huge stub wrong magic", "huge stub other checkpoint layout",
        "huge stub other version", "huge stub other total size", "huge stub other page count",
    };
    for (int mode = 0; mode < (int)(sizeof what / sizeof what[0]); ++mode) {
        const bool huge = mode == 2 || mode == 3 || mode == 5 || mode >= 16;
        const bool short_header = mode == 0 || mode == 2;
        const bool short_directory = mode == 4 || mode == 5;
        Ipc ipc;
        if (!ipc.ready) break;
        std::string why;
        if (huge) {
            const Standin available = huge_standin_available(short_header ? 1 : page, &why);
            if (available != STANDIN_AVAILABLE) {
                if (available == STANDIN_UNAVAILABLE) skip("short mapping System V stand-in (" + why + ")");
                continue;
            }
        }
        const int fd = shm_open(ipc.segment.c_str(), O_CREAT | O_EXCL | O_RDWR, 0600);
        CHECK(fd >= 0);
        if (fd < 0) continue;
        // This exact name was exclusively created here, so even a failed header
        // write can be cleaned without guessing ownership from unreadable bytes.
        const size_t bytes = short_header ? (huge ? 1 : 0) : page;
        const size_t stub_bytes = huge ? sizeof(bwa_shm_header_t) : bytes;
        const bool sized = ftruncate(fd, (off_t)stub_bytes) == 0;
        CHECK(sized);
        int id = -1;
        if (huge && sized) {
            shmget_limit = UINT64_MAX;
            id = limited_shmget(IPC_PRIVATE, bytes, IPC_CREAT | 0600);
            CHECK(id >= 0);
        }
        void *stub = sized && stub_bytes ? mmap(NULL, stub_bytes, PROT_READ | PROT_WRITE,
                                               MAP_SHARED, fd, 0) : MAP_FAILED;
        CHECK(!stub_bytes || stub != MAP_FAILED);
        CHECK(close(fd) == 0);
        bool ready = sized && (!stub_bytes || stub != MAP_FAILED) && (!huge || id >= 0);
        bwa_shm_layout_t want = {};
        want.total_size = short_directory ? sizeof(bwa_shm_header_t) + 1 :
            short_header || mode >= 6 ? page : page + 64;
        want.n_sections = 1;
        bwa_shm_section_t section = {};
        section.kind = mode == 8 ? BWA_SHM_SEC_BNS_STRUCT : mode == 9 ? BWA_SHM_SEC_BNS_ANNS : BWA_SHM_SEC_PAC;
        section.offset = mode == 6 ? page + 1 : sizeof(bwa_shm_header_t) + sizeof(section);
        section.size = mode == 7 ? UINT64_MAX : 1;
        want.sections[0] = section;
        bwa_shm_header_t h = {};
        h.magic = mode == 13 ? BWA_SHM_MAGIC ^ 1 : BWA_SHM_MAGIC;
        h.version = mode == 14 ? BWA_SHM_VERSION + 1 : BWA_SHM_VERSION;
        h.n_sections = mode == 10 ? 0 : (uint16_t)want.n_sections;
        h.total_size = mode == 15 ? want.total_size - 1 : want.total_size;
        h.cp_layout = mode == 12 ? BWA_SHM_CP_LAYOUT_COMPACT : BWA_SHM_CP_LAYOUT_DEFAULT;
        h.reserved[0] = (uint64_t)getpid();
        bwa_shm_section_t published = section;
        if (mode == 11 || mode == 16) published.size = 2;
        if (ready && stub_bytes) {
            void *data = huge ? shmat(id, NULL, 0) : stub;
            CHECK(data != (void *)-1);
            if (data == (void *)-1) ready = false;
            if (data != (void *)-1) {
                if (bytes >= sizeof h) {
                    std::memcpy(data, &h, sizeof h);
                    std::memcpy((uint8_t *)data + sizeof h, &published, sizeof published);
                }
                if (huge) CHECK(shmdt(data) == 0);
            }
            if (huge) {
                h.magic = BWA_SHM_HUGE_MAGIC;
                h.reserved[2] = pages(want.total_size);  // intentionally not the real segment size
                h.reserved[3] = (uint64_t)id + 1;
                if (mode == 17) h.magic = BWA_SHM_HUGE_MAGIC ^ 1;
                if (mode == 18) h.cp_layout = BWA_SHM_CP_LAYOUT_COMPACT;
                if (mode == 19) h.version = BWA_SHM_VERSION + 1;
                if (mode == 20) h.total_size = want.total_size - 1;
                if (mode == 21) h.reserved[2] = pages(want.total_size) + 4096;
                std::memcpy(stub, &h, sizeof h);
            }
        }
        if (stub != MAP_FAILED) CHECK(munmap(stub, stub_bytes) == 0);
        if (ready) {
            const pid_t child = fork();
            CHECK(child >= 0);
            if (child == 0) {
                // No inherited destructors or core dumps on a rejected mutant.
                std::signal(SIGSEGV, [](int) { _exit(99); });
                std::signal(SIGBUS, [](int) { _exit(99); });
                const int before = failed;
                const bool inspected = check_segment("unused", ipc, want, (const uint8_t *)inaccessible,
                                                     huge, BWA_SHM_CP_LAYOUT_DEFAULT);
                struct shmid_ds ds;
                const bool detached = !huge || (shmctl(id, IPC_STAT, &ds) == 0 && ds.shm_nattch == 0);
                // Modes 10-21 change one header or stub field or the directory:
                // exactly that gate's CHECK fails, not a later one.
                const bool failures_ok = mode >= 10 ? failed == before + 1 : failed > before;
                _exit(!inspected && failures_ok && detached ? 0 : 1);
            }
            if (child > 0) {
                int status = 0;
                pid_t waited;
                do { waited = waitpid(child, &status, 0); } while (waited < 0 && errno == EINTR);
                CHECK(waited == child);
                CHECK(WIFEXITED(status) && WEXITSTATUS(status) == 0);
                if (!WIFEXITED(status) || WEXITSTATUS(status) != 0)
                    std::fprintf(stderr, "short mapping mode %d (%s): child status=%d\n", mode,
                                 what[mode], status);
            }
        }
        CHECK(shm_unlink(ipc.segment.c_str()) == 0);
        CHECK(ipc.cleanup());
    }
    CHECK(munmap(inaccessible, page) == 0);
}

enum Path { POSIX_FALLBACK, POSIX_REFUSE, FULL_FITS, SHMGET_FALLBACK, PREFAULT_ENOMEM, PREFAULT_EFAULT };
void stage_case(const std::string &prefix, bool compact, bool low_memory,
                const bwa_shm_layout_t &plain, const bwa_shm_layout_t &full,
                const uint8_t *packed, Path path) {
    const bool huge = path >= SHMGET_FALLBACK;
    Ipc ipc;
    if (!ipc.ready) return;
    std::string why;
    if (huge) {
        const Standin available = huge_standin_available(
            pages(path == SHMGET_FALLBACK ? plain.total_size : full.total_size), &why);
        if (available != STANDIN_AVAILABLE) {
            const char *name = path == SHMGET_FALLBACK ? "shmget fallback" :
                path == PREFAULT_ENOMEM ? "prefault ENOMEM fallback" : "prefault EFAULT fallback";
            if (available == STANDIN_UNAVAILABLE) skip(std::string(name) + " (" + why + ")");
            return;
        }
    }
    free_bytes = path == FULL_FITS ? pages(full.total_size) : pages(plain.total_size);
    if (path == POSIX_REFUSE) free_bytes -= 4096;
    shmget_limit = path == SHMGET_FALLBACK ? pages(plain.total_size) : UINT64_MAX;
    populate_limit = path >= PREFAULT_ENOMEM ? pages(plain.total_size) : UINT64_MAX;
    populate_error = path == PREFAULT_EFAULT ? EFAULT : ENOMEM;
    const bwa_tests::ScopedEnv env("BWA3_BWTSEED_JUMP", "4");
    const int rc = test_layout_shm_stage(prefix.c_str(), false, -1, 1, huge, compact, low_memory);
    CHECK(rc == (path == POSIX_REFUSE ? -1 : 0));
    if (path == POSIX_REFUSE) {
        CHECK(bwa_shm_test(prefix.c_str()) == 0);
        const int fd = shm_open(ipc.segment.c_str(), O_RDONLY, 0);
        CHECK(fd < 0 && errno == ENOENT);
        if (fd >= 0) close(fd);
    } else if (rc == 0) {
        const int expected_layout = low_memory ? BWA_SHM_CP_LAYOUT_LOWMEM :
            compact ? BWA_SHM_CP_LAYOUT_COMPACT : BWA_SHM_CP_LAYOUT_DEFAULT;
        check_segment(prefix, ipc, path == FULL_FITS ? full : plain, packed, huge, expected_layout);
    }
}

void check_boundary(const std::string &prefix, bool compact, bool low_memory) {
    bwa_shm_layout_t plain, full;
    if (!compute(prefix, compact, low_memory, "0", &plain)) return;
    if (!compute(prefix, compact, low_memory, "4", &full)) { bwa_shm_layout_free(&plain); return; }
    std::printf("layout %s: depth-zero=%llu full=%llu\n", low_memory ? "low-memory" : compact ? "compact" : "default",
                (unsigned long long)plain.total_size, (unsigned long long)full.total_size);
    CHECK(plain.seed_jump_sec == -1 && plain.seed_jump_depth == 0);
    CHECK(full.seed_jump_sec == (int32_t)full.n_sections - 1 && full.seed_jump_depth == 4);
    CHECK(layout_size_without_seed_jump(&plain) == plain.total_size);
    CHECK(layout_size_without_seed_jump(&full) == plain.total_size);
    bwa_shm_layout_t dropped = full;
    layout_drop_seed_jump(&dropped);
    same_layout(dropped, plain);
    layout_drop_seed_jump(&dropped);  // idempotent, including an already depth-zero layout
    same_layout(dropped, plain);
    std::vector<uint8_t> storage((size_t)full.total_size + 128);
    uint8_t *packed = (uint8_t *)(((uintptr_t)storage.data() + 127) & ~(uintptr_t)127);
    const bool packed_plain = bwa_shm_pack_into(&plain, packed) == 0;
    CHECK(packed_plain);
    if (packed_plain) {
        stage_case(prefix, compact, low_memory, plain, full, packed, POSIX_FALLBACK);
        stage_case(prefix, compact, low_memory, plain, full, packed, POSIX_REFUSE);
    }
    const bool packed_full = bwa_shm_pack_into(&full, packed) == 0;
    CHECK(packed_full);
    if (packed_full) stage_case(prefix, compact, low_memory, plain, full, packed, FULL_FITS);
    if (!compact && !low_memory && packed_plain) {
        const bool repacked = bwa_shm_pack_into(&plain, packed) == 0;
        CHECK(repacked);
        if (repacked) {
            stage_case(prefix, false, false, plain, full, packed, SHMGET_FALLBACK);
#ifdef __linux__
            stage_case(prefix, false, false, plain, full, packed, PREFAULT_ENOMEM);
            stage_case(prefix, false, false, plain, full, packed, PREFAULT_EFAULT);
#else
            skip("prefault ENOMEM fallback (MADV_POPULATE_WRITE is Linux only)");
            skip("prefault EFAULT fallback (MADV_POPULATE_WRITE is Linux only)");
#endif
        }
    }
    bwa_shm_layout_free(&plain);
    bwa_shm_layout_free(&full);
}
} // namespace

int main() {
    try {
        bwa_tests::TempDir dir("shm_fallback_layout");
        const std::string prefix = dir.file("idx");
        std::string fasta = ">c x\n";
        uint64_t state = 17;
        for (int i = 0; i < 320; ++i) {
            state = state * 6364136223846793005ull + 1;
            fasta += "ACGT"[(state >> 33) & 3];
        }
        dir.write("ref.fa", fasta + "\n");
        bwa_tests::StderrCapture capture;
        check_after_scope_cleanup();
        check_cleanup_failures();
        check_probe_cleanup_failures();
        check_probe_cleanup_unwind();
        check_lookup_not_owned();
        check_short_mappings();
        if (bwa_idx_build(dir.file("ref.fa").c_str(), prefix.c_str(), 0, 3) != 0) {
            CHECK(false);
        } else {
            {   // Generate the real low-memory sidecar once, before padding BNS names.
                const bwa_tests::ScopedEnv depth("BWA3_BWTSEED_JUMP", "0");
                FMI_search f(prefix.c_str());
                f.set_paired_counts(true);
                f.load_index(false, 1, false);
                if (f.tsa_build(1) < 0 || f.tsa_write((prefix + TSA_FILENAME_SUFFIX).c_str()) != 0)
                    throw std::runtime_error("cannot prepare the low-memory sidecar");
            }
            for (int mode = 0; mode < 3; ++mode) {
                const bool compact = mode != 0, low_memory = mode == 2;
                dir.write("idx.ann", "320 1 11\n0 c x\n0 320 0\n");
                bwa_shm_layout_t base;
                if (!compute(prefix, compact, low_memory, "0", &base)) continue;
                const uint64_t target = pages(base.total_size + 64);
                const uint64_t base_size = base.total_size;
                bwa_shm_layout_free(&base);
                for (int delta : {-64, 0, 64}) {
                    const uint64_t expected = target + delta;
                    const std::string annotation((size_t)(1 + expected - base_size), 'x');
                    dir.write("idx.ann", "320 1 11\n0 c " + annotation + "\n0 320 0\n");
                    bwa_shm_layout_t oracle;
                    if (!compute(prefix, compact, low_memory, "0", &oracle)) continue;
                    CHECK(oracle.total_size == expected);
                    bwa_shm_layout_free(&oracle);
                    check_boundary(prefix, compact, low_memory);
                }
            }
        }
        const std::string diagnostics = capture.text();
        if (failed != 0) std::fputs(diagnostics.c_str(), stderr);
    } catch (const std::exception &e) {
        ++failed;
        std::fprintf(stderr, "FAIL: %s\n", e.what());
    }
    std::printf("shm_fallback_layout_test: %d passed, %d failed, %d skipped\n", passed, failed, skipped);
    return failed == 0 ? 0 : 1;
}
