// test/unit/test_rescue_window.cpp
//
// src/rescue_window.h: mem_rescue_window_bounds, the unclipped window both halves of mate rescue
// search for an (anchor, orientation) job, and mem_rescue_window_dropped, the --max-rescue-window
// predicate on that window's length. The oracle below is an independent copy of bwa's four
// orientation formulas for the unclipped window (the ones the helper replaced in
// mem_matesw_batch_pre and _post), so a helper or a predicate that measured a different window (a
// different sign, a missing mate length) fails here; that the call sites feed them the mate's
// length and that the cap is taken before clipping is checked end to end by
// test/regression/rescue_max_window.sh.

#include <cstdint>
#include <climits>

#include "doctest/doctest.h"
#include "rescue_window.h"

namespace {

// bwa's unclipped [rb, re) for orientation r around anchor_rb (mem_matesw).
void oracle_window(int r, int64_t anchor_rb, int low, int high, int l_ms, int64_t *orb, int64_t *ore)
{
    const int is_rev = (r >> 1) != (r & 1), is_larger = !(r >> 1);
    int64_t rb, re;
    if (!is_rev) {
        rb = is_larger ? anchor_rb + low : anchor_rb - high;
        re = (is_larger ? anchor_rb + high : anchor_rb - low) + l_ms;
    } else {
        rb = (is_larger ? anchor_rb + low : anchor_rb - high) - l_ms;
        re = is_larger ? anchor_rb + high : anchor_rb - low;
    }
    *orb = rb;
    *ore = re;
}

int64_t built_window_len(int r, int64_t anchor_rb, int low, int high, int l_ms)
{
    int64_t rb, re;
    oracle_window(r, anchor_rb, low, high, l_ms, &rb, &re);
    return re - rb;
}

}  // namespace

TEST_CASE("mem_rescue_window_dropped: a window exactly the cap is kept, one base longer is dropped" * doctest::test_suite("unit/pair"))
{
    const int low = 120, high = 34000, l_ms = 150;
    const int len = high - low + l_ms;   // 34030
    for (int r = 0; r < 4; ++r) CHECK(built_window_len(r, 1000000, low, high, l_ms) == len);
    CHECK_FALSE(mem_rescue_window_dropped(len, low, high, l_ms));
    CHECK_FALSE(mem_rescue_window_dropped(len + 1, low, high, l_ms));
    CHECK(mem_rescue_window_dropped(len - 1, low, high, l_ms));
    CHECK(mem_rescue_window_dropped(1, low, high, l_ms));
}

TEST_CASE("mem_rescue_window_dropped: a cap of 0 drops nothing" * doctest::test_suite("unit/pair"))
{
    CHECK_FALSE(mem_rescue_window_dropped(0, 0, INT_MAX, INT_MAX));
    CHECK_FALSE(mem_rescue_window_dropped(0, 120, 34000, 150));
}

TEST_CASE("mem_rescue_window_dropped: the length is computed in 64 bits" * doctest::test_suite("unit/pair"))
{
    // high - low + l_ms overflows int here; the predicate must still see a window past the cap.
    CHECK(mem_rescue_window_dropped(INT_MAX, INT_MIN + 1, INT_MAX, 1));
    CHECK(mem_rescue_window_dropped(INT_MAX, 0, INT_MAX, 1));
    CHECK_FALSE(mem_rescue_window_dropped(INT_MAX, 0, INT_MAX - 1, 1));
}

TEST_CASE("mem_rescue_window_bounds and _dropped: match the window mate rescue builds in every orientation" * doctest::test_suite("unit/pair"))
{
    // A low bound that is negative (an RF/FF range can start below 0) or above high is still the
    // same arithmetic, so sweep a grid against the built windows.
    const int lows[] = {-500, 0, 37, 1000};
    const int highs[] = {0, 300, 900, 34000};
    const int lens[] = {1, 100, 151};
    for (int low : lows)
        for (int high : highs)
            for (int l_ms : lens)
                for (int r = 0; r < 4; ++r) {
                    int64_t orb, ore, hrb, hre;
                    oracle_window(r, 5000000, low, high, l_ms, &orb, &ore);
                    mem_rescue_window_bounds(r, 5000000, low, high, l_ms, &hrb, &hre);
                    CAPTURE(low); CAPTURE(high); CAPTURE(l_ms); CAPTURE(r);
                    CHECK(hrb == orb);
                    CHECK(hre == ore);
                    const int64_t len = ore - orb;
                    for (int64_t cap = len - 2; cap <= len + 2; ++cap) {
                        if (cap <= 0 || cap > INT_MAX) continue;
                        CAPTURE(cap);
                        CHECK(mem_rescue_window_dropped((int)cap, low, high, l_ms) == (len > cap));
                    }
                }
}
