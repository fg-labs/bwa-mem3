// test/unit/test_read_arena_fatal.cpp
//
// The read arena's refusals (src/read_arena.h) end the run through
// err_fatal_reader: one "[function] message" line and exit status 1. Which exit
// it takes is checked in test_fatal_exit.cpp. Each case runs in a forked child.
#include "doctest/doctest.h"
#include "../../src/read_arena.h"
#include "run_in_child.h"
#include "temp_dir.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <string>

namespace {

void *volatile g_arena_sink;

template <typename Body>
std::string fatal_stderr(Body &&body)
{
    bwa_tests::TempDir dir("read_arena_fatal");
    const std::string err = dir.file("err");
    const int status = bwa_tests::run_in_child([&] {
        body();
        _exit(2);   // every body below must end the process
    }, err.c_str());
    CHECK(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    return dir.read("err");
}

}  // namespace

TEST_CASE("read_arena_dup refuses a field length of SIZE_MAX"
          * doctest::test_suite("unit/read_arena")) {
    const std::string got = fatal_stderr([] {
        read_arena_t *a = read_arena_create();
        (void)read_arena_dup(a, "", SIZE_MAX);
    });
    CHECK(got == "[read_arena_dup] read field length overflows size_t\n");
}

TEST_CASE("read_arena_unalloc_last refuses bytes that are not the newest allocation"
          * doctest::test_suite("unit/read_arena")) {
    SUBCASE("an older allocation") {
        const std::string got = fatal_stderr([] {
            read_arena_t *a = read_arena_create();
            void *older = read_arena_alloc(a, 8);
            (void)read_arena_alloc(a, 8);
            read_arena_unalloc_last(a, older, 8);
        });
        CHECK(got == "[read_arena_unalloc_last] returned bytes are not the arena's newest allocation\n");
    }
    SUBCASE("more bytes than the block handed out") {
        const std::string got = fatal_stderr([] {
            read_arena_t *a = read_arena_create();
            void *p = read_arena_alloc(a, 8);
            read_arena_unalloc_last(a, p, 9);
        });
        CHECK(got == "[read_arena_unalloc_last] returned bytes are not the arena's newest allocation\n");
    }
    SUBCASE("an arena that has handed out nothing") {
        const std::string got = fatal_stderr([] {
            read_arena_t *a = read_arena_create();
            char byte = 0;
            read_arena_unalloc_last(a, &byte, 1);
        });
        CHECK(got == "[read_arena_unalloc_last] returned bytes are not the arena's newest allocation\n");
    }
    SUBCASE("the newest allocation is given back") {
        read_arena_t *a = read_arena_create();
        (void)read_arena_alloc(a, 8);
        void *p = read_arena_alloc(a, 16);
        read_arena_unalloc_last(a, p, 16);
        CHECK(read_arena_alloc(a, 16) == p);   // the same bytes come back
        read_arena_destroy(a);
    }
}

// GCC before 14 rejects __has_feature(...) on a line that also tests
// defined(__has_feature), so the check is nested.
#if defined(__SANITIZE_THREAD__)
#define READ_ARENA_TEST_SANITIZED 1
#elif defined(__has_feature)
#if __has_feature(memory_sanitizer) || __has_feature(thread_sanitizer)
#define READ_ARENA_TEST_SANITIZED 1
#endif
#endif
#if !defined(BWA_TESTS_ASAN) && !defined(READ_ARENA_TEST_SANITIZED)
// The sanitizers' allocators report a request this large instead of returning
// NULL (unless allocator_may_return_null is set), so only plain builds run it.
TEST_CASE("read_arena_alloc exits 1 when a block cannot be allocated"
          * doctest::test_suite("unit/read_arena")) {
    const size_t huge = SIZE_MAX / 2;   // more than any host can map
    const std::string got = fatal_stderr([huge] {
        read_arena_t *a = read_arena_create();
        g_arena_sink = a;   // escapes, so the compiler cannot drop the block's malloc
        g_arena_sink = read_arena_alloc(a, huge);
    });
    // The allocator may warn first (macOS malloc does); the message is the last line.
    const std::string want = "[read_arena_grow] failed to allocate " + std::to_string(huge) + "-byte read arena block\n";
    CHECK(got.size() >= want.size());
    CHECK(got.compare(got.size() - std::min(got.size(), want.size()), want.size(), want) == 0);
}
#endif
