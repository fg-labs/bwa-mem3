// test/unit/test_preread_hold.cpp
//
// The default for whether mem's first-slice read-ahead waits for the index
// load (preread_hold_resolve, src/fastmap.cpp): held when the index is staged
// in shared memory, on any host; otherwise held on an x86-64 build whose host
// caps the load at 8 workers (whatever -t is) and read during the load on
// every other host (AMD Zen 3's cap of 4, arm64). BWA_MEM3_PREREAD_HOLD
// overrides it only when it is exactly "0" or "1". Any other non-empty value
// keeps the default and sets the bad-value flag, which preread_hold_default
// reports on stderr. The reason flag says when the staged index alone made the
// default hold, which the -v 4 line reports. The host, the shm state and the
// variable are passed in, so the cases hold on any runner.

#include "doctest/doctest.h"
#include "../../src/fastmap.h"

TEST_CASE("preread_hold_resolve: without shm, default holds only on x86-64 whose load is capped at 8 workers"
          * doctest::test_suite("unit/preread_hold")) {
    int bad = -1;
    CHECK(preread_hold_resolve(/*is_x86_64=*/1, /*load_cap=*/8, /*shm_staged=*/0, nullptr, &bad, nullptr) == 1);
    CHECK(bad == 0);
    CHECK(preread_hold_resolve(1, 16, 0, nullptr, nullptr, nullptr) == 1);
    CHECK(preread_hold_resolve(1, 4, 0, nullptr, nullptr, nullptr) == 0);   // AMD Zen 3
    CHECK(preread_hold_resolve(1, 7, 0, nullptr, nullptr, nullptr) == 0);
    CHECK(preread_hold_resolve(0, 8, 0, nullptr, nullptr, nullptr) == 0);   // arm64
    CHECK(preread_hold_resolve(0, 0, 0, nullptr, nullptr, nullptr) == 0);
}

TEST_CASE("preread_hold_resolve: an index staged in shm holds by default on every host"
          * doctest::test_suite("unit/preread_hold")) {
    int bad = -1;
    CHECK(preread_hold_resolve(1, 4, /*shm_staged=*/1, nullptr, &bad, nullptr) == 1);   // AMD Zen 3
    CHECK(bad == 0);
    CHECK(preread_hold_resolve(1, 7, 1, nullptr, nullptr, nullptr) == 1);
    CHECK(preread_hold_resolve(1, 8, 1, nullptr, nullptr, nullptr) == 1);
    CHECK(preread_hold_resolve(0, 0, 1, nullptr, nullptr, nullptr) == 1);   // arm64
    CHECK(preread_hold_resolve(0, 8, 1, "", nullptr, nullptr) == 1);
}

TEST_CASE("preread_hold_resolve: the shm reason is set only when the default holds for a staged index"
          * doctest::test_suite("unit/preread_hold")) {
    int why = -1;
    CHECK(preread_hold_resolve(1, 4, 1, nullptr, nullptr, &why) == 1);
    CHECK(why == 1);
    CHECK(preread_hold_resolve(1, 8, 1, "", nullptr, &why) == 1);   // the cap agrees
    CHECK(why == 1);
    CHECK(preread_hold_resolve(1, 8, 0, nullptr, nullptr, &why) == 1);   // the cap alone
    CHECK(why == 0);
    CHECK(preread_hold_resolve(0, 0, 0, nullptr, nullptr, &why) == 0);
    CHECK(why == 0);
    CHECK(preread_hold_resolve(0, 0, 1, "1", nullptr, &why) == 1);   // pinned: not the default
    CHECK(why == 0);
    CHECK(preread_hold_resolve(0, 0, 1, "0", nullptr, &why) == 0);
    CHECK(why == 0);
    int bad = 0;
    CHECK(preread_hold_resolve(0, 0, 1, "yes", &bad, &why) == 1);   // a bad value keeps the default
    CHECK(bad == 1);
    CHECK(why == 1);
}

TEST_CASE("preread_hold_resolve: BWA_MEM3_PREREAD_HOLD=0|1 overrides the default"
          * doctest::test_suite("unit/preread_hold")) {
    int bad = -1;
    CHECK(preread_hold_resolve(1, 8, 0, "0", &bad, nullptr) == 0);
    CHECK(bad == 0);
    CHECK(preread_hold_resolve(1, 4, 0, "1", &bad, nullptr) == 1);
    CHECK(bad == 0);
    CHECK(preread_hold_resolve(0, 0, 0, "1", nullptr, nullptr) == 1);
    CHECK(preread_hold_resolve(0, 8, 0, "0", nullptr, nullptr) == 0);
    // ...including over the shm default
    CHECK(preread_hold_resolve(1, 4, 1, "0", &bad, nullptr) == 0);
    CHECK(bad == 0);
    CHECK(preread_hold_resolve(0, 0, 1, "0", nullptr, nullptr) == 0);
    CHECK(preread_hold_resolve(0, 0, 1, "1", nullptr, nullptr) == 1);
}

TEST_CASE("preread_hold_resolve: an empty value takes the default without a report"
          * doctest::test_suite("unit/preread_hold")) {
    int bad = -1;
    CHECK(preread_hold_resolve(1, 8, 0, "", &bad, nullptr) == 1);
    CHECK(bad == 0);
    CHECK(preread_hold_resolve(1, 4, 0, "", &bad, nullptr) == 0);
    CHECK(bad == 0);
    CHECK(preread_hold_resolve(1, 4, 1, "", &bad, nullptr) == 1);
    CHECK(bad == 0);
}

TEST_CASE("preread_hold_resolve: any other value keeps the default and is flagged"
          * doctest::test_suite("unit/preread_hold")) {
    for (const char *e : {"2", "01", "10", "1 ", " 1", "yes", "true", "-1"}) {
        CAPTURE(e);
        int bad = 0;
        CHECK(preread_hold_resolve(1, 8, 0, e, &bad, nullptr) == 1);
        CHECK(bad == 1);
        bad = 0;
        CHECK(preread_hold_resolve(1, 4, 0, e, &bad, nullptr) == 0);
        CHECK(bad == 1);
        bad = 0;
        CHECK(preread_hold_resolve(0, 8, 0, e, &bad, nullptr) == 0);
        CHECK(bad == 1);
        bad = 0;
        CHECK(preread_hold_resolve(0, 8, 1, e, &bad, nullptr) == 1);   // the shm default
        CHECK(bad == 1);
        CHECK(preread_hold_resolve(0, 8, 0, e, nullptr, nullptr) == 0);   // a NULL flag is allowed
    }
}
