// test/unit/test_seed_jump_entry.cpp -- FMI_search::SeedJumpEntry, the 16-byte
// seed jump-table entry that packs k, l and s (each below 2^40) into two words.
//
// The table tests read entries back only on the phiX fixture, whose rows and
// counts are all below 2^24, so they never set l's upper 16 bits (stored in
// the second word) or s above 2^24. This checks the round trip through set()
// and k() / l() / s() over the whole 40-bit range of each field, alone and
// together, against the plain values.
//
// Fixtures are built in-memory; no test data files are read.

#define private public
#include "FMI_search.h"
#undef private

#include "doctest/doctest.h"

#include <cstdint>

namespace {

using Entry = FMI_search::SeedJumpEntry;

const int64_t kMax = ((int64_t)1 << 40) - 1;

// Sets (k, l, s) and checks every field reads back as it was set.
bool round_trips(int64_t k, int64_t l, int64_t s) {
    Entry e;
    e.w0 = e.w1 = ~(uint64_t)0;   // set() must overwrite both words entirely
    e.set(k, l, s);
    return e.k() == k && e.l() == l && e.s() == s;
}

}  // namespace

TEST_CASE("SeedJumpEntry round-trips k, l and s over the whole 40-bit range"
          * doctest::test_suite("unit/mem_seed")) {
    const int64_t edge[] = {0,
                            1,
                            ((int64_t)1 << 24) - 1,
                            (int64_t)1 << 24,
                            ((int64_t)1 << 24) + 1,
                            (int64_t)1 << 32,
                            ((int64_t)1 << 39) - 1,
                            (int64_t)1 << 39,
                            kMax - 1,
                            kMax};
    // Each field alone (the others zero, then all ones): no field bleeds into another.
    for (int64_t v : edge) {
        CHECK(round_trips(v, 0, 0));
        CHECK(round_trips(0, v, 0));
        CHECK(round_trips(0, 0, v));
        CHECK(round_trips(v, kMax, kMax));
        CHECK(round_trips(kMax, v, kMax));
        CHECK(round_trips(kMax, kMax, v));
    }
    // Every combination of the edge values.
    for (int64_t k : edge)
        for (int64_t l : edge)
            for (int64_t s : edge) CHECK(round_trips(k, l, s));
    // Seeded random 40-bit values.
    uint64_t x = 0x5eedULL;
    for (int i = 0; i < 100000; i++) {
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        const int64_t k = (int64_t)(x & (uint64_t)kMax);
        const int64_t l = (int64_t)((x >> 20) & (uint64_t)kMax);
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        const int64_t s = (int64_t)(x & (uint64_t)kMax);
        if (!round_trips(k, l, s)) {
            FAIL("round trip failed at k=" << k << " l=" << l << " s=" << s);
            break;
        }
    }
    CHECK(sizeof(Entry) == 16);
}
