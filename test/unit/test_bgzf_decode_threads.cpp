// test/unit/test_bgzf_decode_threads.cpp
//
// The default number of BGZF decode workers mem starts per input file
// (bgzf_decode_threads_default, src/fastmap.cpp): none up to -t 16, then -t/16
// split over the input files, rounded up, at most 4 a file. The cases tell the
// rule apart from near misses: one worker whenever -t > 16, -t/16 not divided
// by the number of files, or no cap of 4.

#include "doctest/doctest.h"
#include "../../src/fastmap.h"

TEST_CASE("bgzf_decode_threads_default: serial up to -t 16"
          * doctest::test_suite("unit/bgzf_decode_threads")) {
    CHECK(bgzf_decode_threads_default(1, 1) == 0);
    CHECK(bgzf_decode_threads_default(16, 1) == 0);
    CHECK(bgzf_decode_threads_default(16, 2) == 0);
}

TEST_CASE("bgzf_decode_threads_default: -t/16 split over the files, rounded up"
          * doctest::test_suite("unit/bgzf_decode_threads")) {
    CHECK(bgzf_decode_threads_default(17, 1) == 1);
    CHECK(bgzf_decode_threads_default(17, 2) == 1);
    CHECK(bgzf_decode_threads_default(33, 1) == 2);
    CHECK(bgzf_decode_threads_default(33, 2) == 1);
    CHECK(bgzf_decode_threads_default(48, 2) == 2);   // 3 over two files, rounded up
    CHECK(bgzf_decode_threads_default(64, 1) == 4);
    CHECK(bgzf_decode_threads_default(64, 2) == 2);
    CHECK(bgzf_decode_threads_default(96, 2) == 3);
}

TEST_CASE("bgzf_decode_threads_default: at most 4 a file"
          * doctest::test_suite("unit/bgzf_decode_threads")) {
    CHECK(bgzf_decode_threads_default(80, 1) == 4);
    CHECK(bgzf_decode_threads_default(96, 1) == 4);
    CHECK(bgzf_decode_threads_default(256, 2) == 4);
}
