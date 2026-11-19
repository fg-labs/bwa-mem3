// The --bam-threads default: sized from the compression level and -t, and an
// explicit value (0 included) always wins.
#include "doctest/doctest.h"
#include "bam_threads_default.h"

#include <initializer_list>

TEST_CASE("bam_threads_resolve: level 0 stores blocks, so the default pool is empty"
          * doctest::test_suite("unit/mem_io")) {
    for (int t : {1, 8, 16, 64, 256}) {
        CAPTURE(t);
        CHECK(bam_threads_resolve(-1, 0, t) == 0);
    }
}

TEST_CASE("bam_threads_resolve: levels 1-3 default to max(2, t/8)"
          * doctest::test_suite("unit/mem_io")) {
    for (int level : {1, 2, 3}) {
        CAPTURE(level);
        CHECK(bam_threads_resolve(-1, level, 1) == 2);
        CHECK(bam_threads_resolve(-1, level, 8) == 2);
        CHECK(bam_threads_resolve(-1, level, 16) == 2);
        CHECK(bam_threads_resolve(-1, level, 23) == 2);
        CHECK(bam_threads_resolve(-1, level, 24) == 3);
        CHECK(bam_threads_resolve(-1, level, 64) == 8);
        CHECK(bam_threads_resolve(-1, level, 256) == 32);
    }
}

TEST_CASE("bam_threads_resolve: levels 4-9 default to max(4, t/4)"
          * doctest::test_suite("unit/mem_io")) {
    for (int level = 4; level <= 9; ++level) {
        CAPTURE(level);
        CHECK(bam_threads_resolve(-1, level, 1) == 4);
        CHECK(bam_threads_resolve(-1, level, 8) == 4);
        CHECK(bam_threads_resolve(-1, level, 19) == 4);
        CHECK(bam_threads_resolve(-1, level, 20) == 5);
        CHECK(bam_threads_resolve(-1, level, 32) == 8);
        CHECK(bam_threads_resolve(-1, level, 256) == 64);
    }
}

TEST_CASE("bam_threads_resolve: an explicit value always wins, 0 included"
          * doctest::test_suite("unit/mem_io")) {
    for (int level : {0, 1, 3, 4, 6, 9}) {
        for (int t : {1, 8, 64}) {
            CAPTURE(level);
            CAPTURE(t);
            CHECK(bam_threads_resolve(0, level, t) == 0);
            CHECK(bam_threads_resolve(1, level, t) == 1);
            CHECK(bam_threads_resolve(7, level, t) == 7);
        }
    }
}
