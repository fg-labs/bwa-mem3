// Fast boundary and error checks; real BAM byte identity lives in integration.
#include "htslib/sam.h"
#include "hfile_internal.h"

#include "doctest/doctest.h"
#include "scoped_env.h"
#include "temp_dir.h"
#include "hts_periodic_sync.h"
#include "hts_output.h"
#include "hts_output_errno.h"

#include <cerrno>
#include <csignal>
#include <cstring>
#include <initializer_list>
#include <string>
#include <unistd.h>

namespace {

// Exercise the real hflush frontend without filesystem I/O. Only its backend
// callback counts flushes, independently of the periodic helper's bookkeeping.
struct FlushStream : hFILE {
    int flushes = 0;
    bool fail = false;
    char storage = 0;
    static int flush(hFILE *fp) {
        auto *self = static_cast<FlushStream *>(fp);
        ++self->flushes;
        if (self->fail) { errno = EIO; return -1; }
        return 0;
    }
    FlushStream() : hFILE{} {
        static const hFILE_backend ops = {nullptr, nullptr, nullptr, flush, nullptr};
        buffer = begin = end = limit = &storage;
        backend = &ops;
    }
};

struct Output {
    FlushStream stream;
    BGZF bgzf{};
    htsFile fp{};
    Output() {
        bgzf.fp = &stream;
        fp.is_bgzf = 1;
        fp.fp.bgzf = &bgzf;
    }
};

// Run a test's relative paths inside `to`, restoring the old directory after.
struct Cwd {
    std::string old;
    explicit Cwd(const std::string &to) {
        char buf[4096];
        REQUIRE(getcwd(buf, sizeof buf) != nullptr);
        old = buf;
        REQUIRE(chdir(to.c_str()) == 0);
    }
    ~Cwd() { (void)chdir(old.c_str()); }
};

}  // namespace

TEST_CASE("hts_periodic_sync: flushes at interval boundaries"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::ScopedEnv env("BWA_MEM3_BAM_PERIODIC_SYNC", "");
    Output out;
    hts_periodic_sync_t s;
    hts_periodic_sync_init(&s);
    for (int i = 1; i <= 3; ++i) {
        out.bgzf.block_address = i * HTS_PERIODIC_SYNC_BYTES - 1;
        CHECK(hts_periodic_sync(&s, &out.fp) == 0);
        CHECK(out.stream.flushes == i - 1);
        ++out.bgzf.block_address;
        CHECK(hts_periodic_sync(&s, &out.fp) == 0);
        CHECK(out.stream.flushes == i);
        CHECK(s.n_syncs == i);
        CHECK(hts_periodic_sync(&s, &out.fp) == 0);
        CHECK(out.stream.flushes == i);
    }
}

TEST_CASE("hts_periodic_sync: reports backend flush failures"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::ScopedEnv env("BWA_MEM3_BAM_PERIODIC_SYNC", "");
    Output out;
    out.stream.fail = true;
    out.bgzf.block_address = HTS_PERIODIC_SYNC_BYTES;
    hts_periodic_sync_t s;
    hts_periodic_sync_init(&s);
    CHECK(hts_periodic_sync(&s, &out.fp) == -1);
    CHECK(out.stream.flushes == 1);
    CHECK(out.stream.has_errno == EIO);
}

TEST_CASE("hts_periodic_sync: stands aside for ineligible outputs"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::ScopedEnv env("BWA_MEM3_BAM_PERIODIC_SYNC", "");
    Output out;
    out.bgzf.block_address = HTS_PERIODIC_SYNC_BYTES;
    hts_periodic_sync_t s;
    hts_periodic_sync_init(&s);
    SUBCASE("multithreaded writer") {
        // The helper checks presence only; no pool is dereferenced.
        out.bgzf.mt = reinterpret_cast<decltype(out.bgzf.mt)>(&out.stream);
    }
    SUBCASE("SAM text") { out.fp.is_bgzf = 0; }
    SUBCASE("missing BGZF stream") { out.fp.fp.bgzf = nullptr; }
    CHECK(hts_periodic_sync(&s, &out.fp) == 0);
    CHECK(hts_periodic_sync(&s, nullptr) == 0);
    CHECK(hts_periodic_sync(nullptr, &out.fp) == 0);
    CHECK(out.stream.flushes == 0);
    CHECK(s.n_syncs == 0);
}

TEST_CASE("hts_periodic_sync: environment settings are isolated and restored"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::ScopedEnv outer("BWA_MEM3_BAM_PERIODIC_SYNC", "prior-value");
    for (const char *value : {"0", "1", "", "no"}) {
        CAPTURE(value);
        {
            bwa_tests::ScopedEnv env("BWA_MEM3_BAM_PERIODIC_SYNC", value);
            Output out;
            out.bgzf.block_address = HTS_PERIODIC_SYNC_BYTES;
            hts_periodic_sync_t s;
            hts_periodic_sync_init(&s);
            REQUIRE(hts_periodic_sync(&s, &out.fp) == 0);
            CHECK(out.stream.flushes == (value[0] == '0' ? 0 : 1));
        }
        CHECK(std::string(getenv("BWA_MEM3_BAM_PERIODIC_SYNC")) == "prior-value");
    }
}

// htslib's descriptor backend, taken the way hts_output.cpp takes it.
static const hFILE_backend *htslib_fd_backend() {
    hFILE *p = hdopen(STDERR_FILENO, "wS");
    REQUIRE(p != nullptr);
    const hFILE_backend *b = p->backend;
    hclose_abruptly(p);
    return b;
}

// hts_open_output's backend replaces htslib's, with its own write and close (they
// record the errno, bwa_output_errno) and, synced, its own flush.
static void check_checked_backend(const hFILE *hf, int sync) {
    const hFILE_backend *fd = htslib_fd_backend();
    REQUIRE(hf != nullptr);
    CHECK(hf->backend != fd);
    CHECK(hf->backend->write != fd->write);
    CHECK(hf->backend->close != fd->close);
    if (sync) {
        CHECK(hf->backend->flush != nullptr);
        CHECK(hf->backend->flush != fd->flush);
    } else {
        CHECK(hf->backend->flush == nullptr);
    }
}

TEST_CASE("hts_open_output: every local output is written without a forced sync"
          * doctest::test_suite("unit/mem_io")) {
    // A ':' in the path, after a '/' or as an unregistered "scheme:" prefix, is
    // still a local file on htslib's descriptor backend, and that backend must
    // lose its flush hook; a synced output keeps one (the checked copy).
    bwa_tests::TempDir dir;
    Cwd cwd(dir.file(""));
    // Absolute paths from the directory now current: dir.file() is relative
    // when TMPDIR is, and would name a nested directory from here.
    char here[4096];
    REQUIRE(getcwd(here, sizeof here) != nullptr);
    const std::string abs_colon = std::string(here) + "/a:b.out";
    const std::string file_uri = "file://" + std::string(here) + "/uri.out";  // htslib takes file:/// only
    for (const char *mode : {"wb0", "w"}) {
        CAPTURE(mode);
        for (const char *name : {"plain.out", abs_colon.c_str(), "2026-12-04:run.out", file_uri.c_str()}) {
            CAPTURE(name);
            htsFile *fp = hts_open_output(name, mode, 0);
            REQUIRE(fp != nullptr);
            hFILE *hf = fp->is_bgzf ? fp->fp.bgzf->fp : fp->fp.hfile;
            check_checked_backend(hf, 0);
            CHECK(hts_close(fp) == 0);
        }
    }
    CHECK(access("uri.out", F_OK) == 0);  // the file:/// URI is the local file uri.out
    htsFile *fp = hts_open_output("2026-12-04:synced.bam", "wb6", 1);
    REQUIRE(fp != nullptr);
    check_checked_backend(fp->fp.bgzf->fp, 1);
    CHECK(hts_close(fp) == 0);
}

TEST_CASE("hts_open_output: a failed write's errno is recorded for bwa_output_errno"
          * doctest::test_suite("unit/mem_io")) {
    // A write to a pipe whose reader has gone fails with EPIPE (SIGPIPE ignored here).
    // The writer's thread errno is cleared before asking, so only the recorded value
    // can answer EPIPE.
    int fds[2];
    REQUIRE(pipe(fds) == 0);
    void (*old_pipe)(int) = signal(SIGPIPE, SIG_IGN);
    const std::string path = "/dev/fd/" + std::to_string(fds[1]);
    htsFile *fp = hts_open_output(path.c_str(), "w", 0);
    REQUIRE(fp != nullptr);
    close(fds[0]);
    hFILE *hf = fp->fp.hfile;
    const std::string text(1 << 16, 'x');
    const ssize_t put = hwrite(hf, text.data(), text.size());
    const int flushed = hflush(hf);
    CHECK((put < 0 || flushed != 0));
    errno = 0;
    CHECK(bwa_output_errno() == EPIPE);
    CHECK(std::string(bwa_output_strerror("fallback")) == std::string(strerror(EPIPE)));
    (void)hts_close(fp);
    close(fds[1]);
    signal(SIGPIPE, old_pipe);
}
