// test/integration/test_fatal_exit_races.cpp
//
// err_fatal_quick (src/fatal_exit.c, utils.h) raced against other threads: one
// whole message when several threads fail at once, the message last though
// another thread keeps printing, and the registered SAM text stream ending on a
// whole record though another thread keeps writing. The races are not forced,
// so each case runs its child many times, and a case takes from a few hundred
// milliseconds to about two seconds: over the 100 ms unit budget, hence here
// rather than with the single-threaded cases in test/unit/test_fatal_exit.cpp.
// The run counts are what makes them catch a regression: with the stderr lock
// dropped, the message-last case failed 6 to 10 children of 40 across three
// runs on macOS (an Apple M1 Max). At the middle of that range (8 of 40), 15
// runs would miss it about one time in 30 and 40 runs about one in 7,500; at
// the low end (6 of 40), one in 11 and one in 650. CI runs these on Linux,
// where the rate was not measured and may be lower, so a miss there can be
// more likely than these figures say.

#include "doctest/doctest.h"
#include "../../src/utils.h"
#include "temp_dir.h"
#include "run_in_child.h"

#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>

TEST_CASE("err_fatal_quick prints one whole message line when several threads fail at once"
          * doctest::test_suite("integration/fatal_exit")) {
    // Both the exit claim (a second caller waits for the first) and stderr's
    // lock, held from the message to the _exit, give one message; this pins
    // the outcome, not which of the two provides it.
    bwa_tests::TempDir dir("fatal_exit");
    const std::string err = dir.file("err");
    for (int run = 0; run < 40; ++run) {
        CAPTURE(run);
        const int status = bwa_tests::run_in_child([&] {
            // Released together, as the index-load pread workers fail on a
            // truncated file; the main thread fails too.
            std::atomic<bool> go{false};
            std::vector<std::thread> threads;
            for (int i = 0; i < 8; ++i)
                threads.emplace_back([&go, i] {
                    while (!go.load()) std::this_thread::yield();
                    err_fatal_quick("worker", "failed %d", i);
                });
            go.store(true);
            err_fatal_quick("worker", "failed %d", 8);
        }, err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        const std::string text = dir.read("err");
        // One whole line, from whichever thread won.
        REQUIRE(text.size() > 1);
        CHECK(text.rfind("[worker] failed ", 0) == 0);
        CHECK(text.find('\n') == text.size() - 1);
    }
}

TEST_CASE("err_fatal_quick's message is the last line on stderr while another thread prints"
          * doctest::test_suite("integration/fatal_exit")) {
    bwa_tests::TempDir dir("fatal_exit");
    const std::string err = dir.file("err");
    for (int run = 0; run < 40; ++run) {
        CAPTURE(run);
        const int status = bwa_tests::run_in_child([&] {
            // A worker printing its progress lines, as mem's do, without a
            // pause and until the exit: a pause between lines, or a writer
            // that stops, hides an unlocked print. About 35 ms a child.
            std::atomic<bool> started{false};
            std::thread progress([&started] {
                for (;;) {
                    fprintf(stderr, "[0000] progress\n");
                    started.store(true);
                }
            });
            progress.detach();
            while (!started.load()) std::this_thread::yield();
            err_fatal_quick("reader", "malformed record %d", run);
        }, err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        const std::string text = dir.read("err");
        const std::string want = "[reader] malformed record " + std::to_string(run) + "\n";
        REQUIRE(text.size() >= want.size());
        CHECK(text.compare(text.size() - want.size(), want.size(), want) == 0);
    }
}

TEST_CASE("err_fatal_quick ends the registered SAM text stream on a whole record"
          * doctest::test_suite("integration/fatal_exit")) {
    bwa_tests::TempDir dir("fatal_exit");
    const std::string out = dir.file("out"), err = dir.file("err");
    for (int run = 0; run < 20; ++run) {
        CAPTURE(run);
        const int status = bwa_tests::run_in_child([&] {
            // A buffer shorter than a record, so stdio writes records out in
            // pieces; the writer takes the stream's lock for each range of
            // whole records, as write_sam_text_range does.
            FILE *fp = fopen(out.c_str(), "w");
            static char buf[7];
            if (fp == NULL || setvbuf(fp, buf, _IOFBF, sizeof buf) != 0) _exit(2);
            err_fatal_quick_output(fp);
            std::atomic<bool> started{false};
            std::thread writer([fp, &started] {
                for (;;) {
                    flockfile(fp);
                    for (int i = 0; i < 4; ++i) fputs("r\t0\t*\t0\t0\n", fp);
                    funlockfile(fp);
                    started.store(true);
                    // Lets the failing thread take the lock now and then; a
                    // writer that never yields makes each child slow.
                    std::this_thread::yield();
                }
            });
            writer.detach();
            while (!started.load()) std::this_thread::yield();
            err_fatal_quick("reader", "malformed record %d", run);
        }, err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        const std::string text = dir.read("out");
        REQUIRE(!text.empty());
        CHECK(text.back() == '\n');
        CHECK(text.size() % 10 == 0);
    }
}
