/* A wide compact index must roll back when the seed-table view cannot copy its
 * span bases. Readers retain their fatal allocation behavior. This translation
 * unit builds its own FMI_search implementation so malloc failures stay local
 * to that implementation, without interposing on the process allocator. */
#define main seed_jump_fixture_main
#include "shm_seed_jump_test.cpp"
#undef main

#include <chrono>
#include <cmath>
#include <cstdarg>
#include <memory>
#include <mutex>
#include <system_error>
#include <thread>
#include <sys/resource.h>
#include <sys/wait.h>
#include "fm_index_writer.h"
#include "smem_parked.h"
#include "seed_jump_pack.h"
#include "libsais_build.h"

static const uint8_t *span_alloc_segment = NULL;
static bool fail_span_alloc = false;
static volatile int *span_alloc_failures = NULL;

static void *span_test_malloc(size_t size) {
    uint64_t off = 0, bytes = 0;
    if (fail_span_alloc && span_alloc_segment != NULL &&
        ((const bwa_shm_header_t *)span_alloc_segment)->magic == BWA_SHM_MAGIC &&
        bwa_shm_section_find(span_alloc_segment, BWA_SHM_SEC_FMI_CP_BASE, &off, &bytes) == 0 &&
        bytes != 0 && size == bytes) {
        ++*span_alloc_failures;
        errno = ENOMEM;
        return NULL;
    }
    return std::malloc(size);
}

#define malloc span_test_malloc
#include "../src/FMI_search.cpp"
#undef malloc

static void span_stage_map(const void *base, size_t) {
    span_alloc_segment = (const uint8_t *)base;
}

// A child never unwinds the parent's IPC-owning Case, even on an exception.
template <class F>
static void span_child(F action) {
    signal(SIGALRM, SIG_DFL);
    alarm(30);
    const struct rlimit no_core = {0, 0};
    setrlimit(RLIMIT_CORE, &no_core);
    try {
        action();
    } catch (const std::exception &e) {
        ++g_fail;
        std::fprintf(stderr, "FAIL: child exception: %s\n", e.what());
    } catch (...) {
        ++g_fail;
        std::fprintf(stderr, "FAIL: unknown child exception\n");
    }
    std::fflush(NULL);
    _exit(g_fail == 0 ? 0 : 1);
}

static int span_wait(pid_t pid) {
    int status = 0;
    pid_t got;
    do { got = waitpid(pid, &status, 0); } while (got < 0 && errno == EINTR);
    CHECK(got == pid);
    return status;
}

static void check_span_alloc_rollback() {
    Case c("oomidx");
    if (!c.ready()) return;
    const DepthEnv depth(2);
    FMI_search::set_cp_layout_for_test(9, true);
    struct Reset {
        ~Reset() {
            FMI_search::set_cp_layout_for_test(0, false);
            bwa_shm_stage_map_hook = NULL;
            span_alloc_segment = NULL;
            fail_span_alloc = false;
            if (span_alloc_failures != NULL && span_alloc_failures != MAP_FAILED)
                munmap((void *)span_alloc_failures, sizeof(int));
            span_alloc_failures = NULL;
        }
    } reset;
    bwa_shm_layout_t layout;
    const int computed = bwa_shm_compute(c.prefix.c_str(), &layout, false, -1, 1, true);
    CHECK(computed == 0);
    if (computed != 0) return;
    CHECK(layout.cp_wide == 1 && layout.seed_jump_sec >= 0);
    bwa_shm_layout_free(&layout);

    span_alloc_failures = (volatile int *)mmap(NULL, sizeof(int), PROT_READ | PROT_WRITE,
                                              MAP_SHARED | MAP_ANON, -1, 0);
    CHECK(span_alloc_failures != MAP_FAILED);
    if (span_alloc_failures == MAP_FAILED) return;
    *span_alloc_failures = 0;
    bwa_shm_stage_map_hook = span_stage_map;
    std::fflush(NULL);
    const pid_t child = fork();
    CHECK(child >= 0);
    if (child == 0) span_child([&]() {
        fail_span_alloc = true;
        const int rc = test_private_shm_stage(c.prefix.c_str(), false, -1, 1, false, true);
        CHECK(rc == -1);
        CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
    });
    if (child > 0) {
        const int status = span_wait(child);
        CHECK(*span_alloc_failures == 1);
        CHECK(WIFEXITED(status) && WEXITSTATUS(status) == 0);
        CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
        std::printf("wide span allocation failure: child %s, failures=%d\n",
                    WIFSIGNALED(status) ? "signaled" : "returned", (int)*span_alloc_failures);
    }

    // The failed stage must leave the name immediately usable for a retry.
    CHECK(test_private_shm_stage(c.prefix.c_str(), false, -1, 1, false, true) == 0);
    CHECK(bwa_shm_test_complete(c.prefix.c_str()) == 1);
    Rw rw(c.segment);
    CHECK(rw.ok());
    if (rw.ok()) {
        CHECK(rw.meta()->tag == BWA_SHM_SEED_JUMP_TAG);
        *span_alloc_failures = 0;
        std::fflush(NULL);
        const pid_t reader = fork();
        CHECK(reader >= 0);
        if (reader == 0) span_child([&]() {
            span_alloc_segment = rw.m;
            fail_span_alloc = true;
            FMI_search f("", true);
            f.set_compact_occ(true);
            f.load_index_from_shm(rw.m, (size_t)rw.header()->total_size, (size_t)rw.header()->total_size);
            _exit(2);   // reader allocation failure must remain fatal
        });
        if (reader > 0) {
            const int status = span_wait(reader);
            CHECK(*span_alloc_failures == 1);
            CHECK(WIFSIGNALED(status) && WTERMSIG(status) == SIGABRT);
            CHECK(bwa_shm_test_complete(c.prefix.c_str()) == 1);
        }
    }
}

// `shm --low-memory` refuses a wide index (some base 2^32 times or more, forced here on
// 512-row spans) in bwa_shm_compute, before anything is staged: the paired middle counts
// are narrow only, and the converter asserts that. The index has a valid .tsa16, so
// without the refusal the compute succeeds and the stage reaches the converter's assert.
static void check_low_memory_wide_refusal() {
    Case c("lowwide");
    if (!c.ready()) return;
    CHECK(write_tsa16(c.prefix));   // before the override: the paired load refuses a wide index
    FMI_search::set_cp_layout_for_test(9, true);
    struct Reset {
        ~Reset() { FMI_search::set_cp_layout_for_test(0, false); }
    } reset;
    {
        bwa_shm_layout_t layout;
        bwa_tests::StderrCapture cap;
        const int computed = bwa_shm_compute(c.prefix.c_str(), &layout, false, -1, 1,
                                             /*compact=*/true, /*low_memory=*/true);
        const std::string err = cap.text();
        CHECK(computed == -1);
        if (computed == 0) bwa_shm_layout_free(&layout);
        CHECK(err.find("--low-memory needs an index where no base occurs 2^32 times or more") != std::string::npos);
        // and says what saves memory there instead
        CHECK(err.find("`bwa-mem3 re-sa -u 4 " + c.prefix + "`") != std::string::npos);
        CHECK(err.find("--compact-occ") != std::string::npos);
    }
    // The stage, in a child (an assert there must not take this process down): it fails
    // with nothing staged, and the name stays free.
    std::fflush(NULL);
    const pid_t child = fork();
    CHECK(child >= 0);
    if (child == 0) span_child([&]() {
        bwa_tests::QuietStderr q;
        const int rc = test_private_shm_stage(c.prefix.c_str(), false, -1, 1, /*huge=*/false,
                                              /*compact=*/true, /*low_memory=*/true);
        CHECK(rc == -1);
        CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
    });
    if (child > 0) {
        const int status = span_wait(child);
        CHECK(WIFEXITED(status) && WEXITSTATUS(status) == 0);
        CHECK(bwa_shm_test(c.prefix.c_str()) == 0 && segment_absent(c.segment));
        std::printf("low-memory wide refusal: child %s\n", WIFSIGNALED(status) ? "signaled" : "returned");
    }
}

int main(int argc, char **argv) {
    if (argc != 2) {
        std::fprintf(stderr, "usage: %s <indexed-prefix>\n", argv[0]);
        return 2;
    }
    try {
        // Case copies only index sidecars, so the prefix itself need not exist.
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
        const std::string source = std::string(resolved) + (std::strcmp(resolved, "/") == 0 ? "" : "/") + base;
        for (const char *suffix : {".ann", ".amb", ".pac", ".bwt.2bit.64"})
            if (access((source + suffix).c_str(), R_OK) != 0) {
                std::fprintf(stderr, "index file %s%s: %s\n", source.c_str(), suffix, std::strerror(errno));
                return 2;
            }
        g_source = source.c_str();
        check_span_alloc_rollback();
        check_low_memory_wide_refusal();
    } catch (const std::exception &e) {
        ++g_fail;
        std::fprintf(stderr, "FAIL: exception: %s\n", e.what());
    } catch (...) {
        ++g_fail;
        std::fprintf(stderr, "FAIL: unknown exception\n");
    }
    std::printf("shm_span_alloc_test: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
