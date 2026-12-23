// test/unit/test_fatal_exit.cpp
//
// err_fatal_quick (src/fatal_exit.c, utils.h): the fatal exit for errors raised
// while other threads still run. Each case runs in a forked child and checks
// what it leaves behind: exit status 1, the output its C streams held flushed,
// the message (err_fatal's "[header] message" line, or a NULL header's message
// as given, ended with a newline), no atexit handler or static destructor run,
// and the message printed though stdout's reader has gone. The cases that race
// it against other threads run each child many times, which takes seconds:
// they are in test/integration/test_fatal_exit_races.cpp.

#include "doctest/doctest.h"
#include "../../src/bwa.h"
#include "../../src/fast_reader_bseq.h"
#include "../../src/utils.h"
#include "temp_dir.h"
#include "run_in_child.h"

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <csignal>
#include <cstring>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>

namespace {

// The marker file an atexit handler or a static destructor writes when it runs.
const char *g_marker_path = nullptr;

void write_marker(const char *what) {
    FILE *fp = fopen(g_marker_path, "a");
    if (fp == NULL) return;
    fputs(what, fp);
    fclose(fp);
}

void atexit_marker() { write_marker("atexit\n"); }

struct DestructorMarker {
    ~DestructorMarker() { write_marker("destructor\n"); }
};

}  // namespace

TEST_CASE("err_fatal_quick flushes the output, prints err_fatal's line and exits 1"
          * doctest::test_suite("unit/fatal_exit")) {
    bwa_tests::TempDir dir("fatal_exit");
    const std::string out = dir.file("out"), err = dir.file("err");
    const int status = bwa_tests::run_in_child([&] {
        // Fully buffered and never flushed by the body: only err_fatal_quick's
        // flush can write it, as exit() did for mem's SAM output.
        FILE *fp = fopen(out.c_str(), "w");
        if (fp == NULL || setvbuf(fp, NULL, _IOFBF, 1 << 16) != 0) _exit(2);
        fputs("record of an earlier batch\n", fp);
        err_fatal_quick("unit", "malformed record %d", 7);
    }, err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    CHECK(dir.read("out") == "record of an earlier batch\n");
    CHECK(dir.read("err") == "[unit] malformed record 7\n");
}

TEST_CASE("err_fatal_quick_stderr prints the line and exits 1 without flushing other streams"
          * doctest::test_suite("unit/fatal_exit")) {
    // The index load's variant: a stream the caller did not hand it is left
    // alone, so a host's buffered output to a pipe nobody drains cannot hold
    // up the message. The same body through err_fatal_quick writes "out".
    bwa_tests::TempDir dir("fatal_exit");
    const std::string out = dir.file("out"), err = dir.file("err");
    const int status = bwa_tests::run_in_child([&] {
        FILE *fp = fopen(out.c_str(), "w");
        if (fp == NULL || setvbuf(fp, NULL, _IOFBF, 1 << 16) != 0) _exit(2);
        fputs("a host's buffered output\n", fp);
        err_fatal_quick_stderr(NULL, "ERROR: pread failed (%s)\n", "chunk");
    }, err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    CHECK(dir.read("out").empty());
    CHECK(dir.read("err") == "ERROR: pread failed (chunk)\n");
}

TEST_CASE("err_fatal_quick with a NULL header prints the message as given"
          * doctest::test_suite("unit/fatal_exit")) {
    bwa_tests::TempDir dir("fatal_exit");
    const std::string err = dir.file("err");
    const int status = bwa_tests::run_in_child([&] {
        err_fatal_quick(NULL, "ERROR: unexpected EOF during index load (%s)\n", "chunk");
    }, err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    CHECK(dir.read("err") == "ERROR: unexpected EOF during index load (chunk)\n");
}

TEST_CASE("err_fatal_quick ends a NULL header's message with a newline it lacks"
          * doctest::test_suite("unit/fatal_exit")) {
    bwa_tests::TempDir dir("fatal_exit");
    const std::string err = dir.file("err");
    SUBCASE("the format lacks one") {
        const int status = bwa_tests::run_in_child([&] {
            err_fatal_quick(NULL, "ERROR: out of memory (%d bytes)", 64);
        }, err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        CHECK(dir.read("err") == "ERROR: out of memory (64 bytes)\n");
    }
    SUBCASE("an argument carries it") {
        const int status = bwa_tests::run_in_child([&] {
            err_fatal_quick(NULL, "%s", "ERROR: pread failed\n");
        }, err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        CHECK(dir.read("err") == "ERROR: pread failed\n");
    }
    // Over the 16 KiB buffer the message is formatted in: the check must read
    // the message's last byte there too, not the format's ('s' in "%s").
    const std::string big(20 * 1024, 'x');
    SUBCASE("a 20 KiB argument carries it") {
        const std::string msg = big + "\n";
        const int status = bwa_tests::run_in_child([&] {
            err_fatal_quick(NULL, "%s", msg.c_str());
        }, err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        CHECK(dir.read("err") == msg);
    }
    SUBCASE("a 20 KiB argument lacks it") {
        const int status = bwa_tests::run_in_child([&] {
            err_fatal_quick(NULL, "%s\n%s", "ERROR: long message", big.c_str());
        }, err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        CHECK(dir.read("err") == "ERROR: long message\n" + big + "\n");
    }
}

TEST_CASE("err_fatal_quick runs no atexit handler and no static destructor"
          * doctest::test_suite("unit/fatal_exit")) {
    // What sets it apart from err_fatal: an exit(EXIT_FAILURE) in its place
    // passes every other case here, and fails this one.
    bwa_tests::TempDir dir("fatal_exit");
    const std::string marker = dir.file("marker"), err = dir.file("err");
    // Control: the same body ending in exit() writes both markers, so the
    // check below can see them.
    const int control = bwa_tests::run_in_child([&] {
        g_marker_path = marker.c_str();
        static DestructorMarker destructor_marker;
        (void)destructor_marker;
        atexit(atexit_marker);
        fflush(NULL);
        exit(EXIT_FAILURE);
    });
    REQUIRE(WIFEXITED(control));
    // Under ASan on glibc too: run_in_child registers its on_exit handler
    // before the body registers these, and glibc runs exit handlers in reverse
    // order of registration, so they run before it ends the child.
    CHECK(dir.read("marker") == "atexit\ndestructor\n");
    dir.write("marker", "");
    const int status = bwa_tests::run_in_child([&] {
        g_marker_path = marker.c_str();
        static DestructorMarker destructor_marker;
        (void)destructor_marker;
        atexit(atexit_marker);
        err_fatal_quick("unit", "malformed record %d", 7);
    }, err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    CHECK(dir.read("err") == "[unit] malformed record 7\n");
    CHECK(dir.read("marker") == "");
}

TEST_CASE("err_fatal_quick and err_fatal_quick_stderr run the registered clean-ups once, last first, after the message"
          * doctest::test_suite("unit/fatal_exit")) {
    // kopen ends its `<cmd` producers there: _exit skips the atexit handlers
    // that do it for exit(). The clean-up prints on stderr, whose lock the
    // exit holds, and from the same thread that must not block.
    for (bool stderr_only : {false, true}) {
        CAPTURE(stderr_only);
        bwa_tests::TempDir dir("fatal_exit");
        const std::string err = dir.file("err");
        const int status = bwa_tests::run_in_child([&] {
            err_fatal_quick_cleanup([] { fputs("first\n", stderr); });
            err_fatal_quick_cleanup([] { fputs("second\n", stderr); });
            if (stderr_only) err_fatal_quick_stderr("unit", "failed");
            err_fatal_quick("unit", "failed");
        }, err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        CHECK(dir.read("err") == "[unit] failed\nsecond\nfirst\n");
    }
}

TEST_CASE("err_fatal_quick prints its message though stdout's reader has gone"
          * doctest::test_suite("unit/fatal_exit")) {
    bwa_tests::TempDir dir("fatal_exit");
    const std::string err = dir.file("err");
    const int status = bwa_tests::run_in_child([&] {
        // Output pending for a pipe with no reader: the flush would raise
        // SIGPIPE and end the process before the message, had the signal not
        // been ignored.
        signal(SIGPIPE, SIG_DFL);
        int fds[2];
        if (pipe(fds) != 0) _exit(2);
        close(fds[0]);
        FILE *fp = fdopen(fds[1], "w");
        if (fp == NULL || setvbuf(fp, NULL, _IOFBF, 1 << 16) != 0) _exit(2);
        fputs("record of an earlier batch\n", fp);
        err_fatal_quick("unit", "malformed record %d", 7);
    }, err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    CHECK(dir.read("err") == "[unit] malformed record 7\n");
}

TEST_CASE("err_fatal_quick prints an empty NULL-header message as one newline"
          * doctest::test_suite("unit/fatal_exit")) {
    bwa_tests::TempDir dir("fatal_exit");
    const std::string err = dir.file("err");
    const int status = bwa_tests::run_in_child([&] {
        err_fatal_quick(NULL, "%s", "");
    }, err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    CHECK(dir.read("err") == "\n");
}

// err_gzread reports a failed read as "[gzread] message" and exit status 1,
// through err_fatal_quick on mem's pipeline threads (err_fatal_reader_quick(1))
// and through exit() otherwise: zlib's own message for a corrupt stream, and
// strerror(errno) when the read itself failed (Z_ERRNO).
TEST_CASE("err_gzread exits 1 on a failed read, running atexit handlers only off a pipeline thread"
          * doctest::test_suite("unit/fatal_exit")) {
    bwa_tests::TempDir dir("fatal_exit_gzread");
    // A gzip header (deflate, no flags) followed by a reserved block type
    // (BTYPE 11): zlib fails with "invalid block type".
    const std::string corrupt = dir.file("corrupt.gz");
    {
        FILE *fp = fopen(corrupt.c_str(), "wb");
        REQUIRE(fp != NULL);
        const unsigned char bytes[] = {0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3, 0x07, 0, 0, 0, 0, 0, 0, 0};
        REQUIRE(fwrite(bytes, 1, sizeof bytes, fp) == sizeof bytes);
        REQUIRE(fclose(fp) == 0);
    }
    const std::string sub = dir.file("subdir");
    REQUIRE(mkdir(sub.c_str(), 0700) == 0);
    const std::string err = dir.file("err"), marker = dir.file("marker");
    for (const int quick : {0, 1}) {
        for (const bool dir_read : {false, true}) {
            CAPTURE(quick);
            CAPTURE(dir_read);
            dir.write("marker", "");
            const int status = bwa_tests::run_in_child([&] {
                gzFile fp = NULL;
                if (dir_read) {
                    const int fd = open(sub.c_str(), O_RDONLY);
                    if (fd >= 0) fp = gzdopen(fd, "rb");
                } else {
                    fp = gzopen(corrupt.c_str(), "rb");
                }
                if (fp == NULL) _exit(3);
                g_marker_path = marker.c_str();
                atexit(atexit_marker);
                err_fatal_reader_quick(quick);
                char buf[64];
                (void)err_gzread(fp, buf, sizeof buf);
                _exit(2);   // a failed read must never return
            }, err.c_str());
            REQUIRE(WIFEXITED(status));
            CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
            CHECK(dir.read("marker") == (quick ? "" : "atexit\n"));
            const std::string got = dir.read("err");
            if (dir_read) {
                CHECK(got == std::string("[gzread] ") + strerror(EISDIR) + "\n");
            } else {   // zlib names the file first: "[gzread] <path>: invalid block type"
                CHECK(got.rfind("[gzread] ", 0) == 0);
                const std::string tail = ": invalid block type\n";
                CHECK(got.size() > tail.size());
                CHECK(got.compare(got.size() - std::min(got.size(), tail.size()), tail.size(), tail) == 0);
            }
        }
    }
    CHECK(rmdir(sub.c_str()) == 0);
}

// GCC before 14 rejects __has_feature(...) on a line that also tests
// defined(__has_feature), so the check is nested.
#if defined(__SANITIZE_THREAD__)
#define FATAL_EXIT_TEST_SANITIZED 1
#elif defined(__has_feature)
#if __has_feature(memory_sanitizer) || __has_feature(thread_sanitizer)
#define FATAL_EXIT_TEST_SANITIZED 1
#endif
#endif

// The readers' errors take exit(), and so run a host's atexit handlers, unless
// the calling thread is one of mem's pipeline threads: a library caller's
// bseq_read_one_fasta_file, and main_mem's held-back settings notices, which it
// writes before any other thread starts.
TEST_CASE("a reader's error runs the atexit handlers except on a pipeline thread"
          * doctest::test_suite("unit/fatal_exit")) {
    bwa_tests::TempDir dir("fatal_exit_reader");
    const std::string marker = dir.file("marker"), err = dir.file("err"), fq = dir.file("bad.fq");
    dir.write("bad.fq", "@a\nACGT\n+\nIIII\n@b\nACGT\n+\nII\n");

    void (*fail)(const char *) = nullptr;
    std::string want;
    SUBCASE("a malformed record in bseq_read_one_fasta_file") {
        want = "[bseq_read_orig] malformed FASTQ record or read/decode error in the 1st input (record 1)\n";
        fail = [](const char *path) {
            gzFile fp = gzopen(path, "r");
            if (fp == NULL) _exit(3);
            int n = 0;
            int64_t size = 0;
            read_arena_t *arena = NULL;
            (void)bseq_read_one_fasta_file(1 << 20, &n, fp, &size, &arena);
        };
    }
    SUBCASE("a field the read arena refuses") {
        want = "[read_arena_dup] read field length overflows size_t\n";
        fail = [](const char *) { (void)read_arena_dup(read_arena_create(), "", SIZE_MAX); };
    }
    SUBCASE("a thread that names its input (err_fatal_reader_source)") {
        want = "[read_arena_dup] l.csv:2: read field length overflows size_t\n";
        fail = [](const char *) {
            err_fatal_reader_source("l.csv:2: ");
            (void)read_arena_dup(read_arena_create(), "", SIZE_MAX);
        };
    }
    SUBCASE("a gzip stream cut short, found by err_gzclose") {
        want = "[gzclose] buffer error\n";
        fail = [](const char *path) {
            const std::string gz = std::string(path) + ".gz";
            gzFile out = gzopen(gz.c_str(), "wb");
            if (out == NULL || gzputs(out, "ACGT\n") != 5 || gzclose(out) != Z_OK) _exit(3);
            struct stat st;
            if (stat(gz.c_str(), &st) != 0 || truncate(gz.c_str(), st.st_size - 8) != 0) _exit(3);
            gzFile in = gzopen(gz.c_str(), "rb");
            char buf[64];
            if (in == NULL || gzread(in, buf, sizeof buf) != 5) _exit(3);
            err_fatal_reader_source("l.csv:2: ");
            err_fatal_reader_source(NULL);   // names nothing again
            (void)err_gzclose(in);
        };
    }
#if !defined(BWA_TESTS_ASAN) && !defined(FATAL_EXIT_TEST_SANITIZED)
    // The sanitizers' allocators report a request this large instead of
    // returning NULL, so only plain builds run it.
    SUBCASE("a diagnostic sink that cannot grow") {
        want = "[diag_vappend] failed to hold back 5 bytes of stderr text\n";
        fail = [](const char *) {
            static bseq_diag_t sink;
            sink.len = (size_t)1 << 61;   // the next append asks for 2^62 bytes
            bseq_diag_install(&sink);
            bseq_diag_printf("%s", "note\n");
        };
    }
#endif
    REQUIRE(fail != nullptr);

    for (const bool pipeline_thread : {false, true}) {
        CAPTURE(pipeline_thread);
        dir.write("marker", "");
        const int status = bwa_tests::run_in_child([&] {
            g_marker_path = marker.c_str();
            atexit(atexit_marker);
            if (pipeline_thread) {
                std::thread([&] { err_fatal_reader_quick(1); fail(fq.c_str()); _exit(2); }).join();
            } else {
                // The choice is the calling thread's own.
                std::thread([] { err_fatal_reader_quick(1); }).join();
                fail(fq.c_str());
            }
            _exit(2);   // the error must never return
        }, err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        // The allocator may warn first (macOS malloc does); the message is last.
        const std::string got = dir.read("err");
        CHECK(got.size() >= want.size());
        CHECK(got.compare(got.size() - std::min(got.size(), want.size()), want.size(), want) == 0);
        CHECK(dir.read("marker") == (pipeline_thread ? "" : "atexit\n"));
    }
}
