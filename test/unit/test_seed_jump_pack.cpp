// test/unit/test_seed_jump_pack.cpp -- src/seed_jump_pack.h, the 2-bit code
// of a run of read bases for a seed jump-table lookup and the test for a base
// that is not A, C, G or T.
//
// Both are checked against the base-at-a-time definition for every run length
// (the word path's 8..16 with its overlapping last word included), on random
// ACGT runs, on runs with one non-ACGT base at every position, and with the
// bytes around the run poisoned, since only [q, q + n) may be read.
//
// Fixtures are built in-memory; no test data files are read.

#include <cstdint>
#include <vector>

#include "doctest/doctest.h"
#include "seed_jump_pack.h"

namespace {

// Deterministic 64-bit LCG, so every fixture is reproducible.
struct Rng {
    uint64_t s;  // LCG state
    explicit Rng(uint64_t seed) : s(seed) {}
    // Advances the state and returns the high bits, whose period is the long one.
    uint64_t next() { s = s * 6364136223846793005ULL + 1442695040888963407ULL; return s >> 11; }
};

// The definition: first base most significant, each base as its low two bits.
uint32_t ref_code(const uint8_t *q, int n) {
    uint32_t code = 0;
    for (int i = 0; i < n; i++) code = (code << 2) | (q[i] & 3u);
    return code;
}

// Whether one of q[0..n) is not an ACGT code.
bool ref_non_acgt(const uint8_t *q, int n) {
    for (int i = 0; i < n; i++) if (q[i] >= 4) return true;
    return false;
}

const int PAD = 16;   // poisoned bytes on each side of a run

}  // namespace

TEST_CASE("seed_jump_pack matches the base-at-a-time code on ACGT runs"
          * doctest::test_suite("unit/mem_seed")) {
    Rng rng(0x5eed);
    for (int n = 0; n <= 16; n++) {
        for (int rep = 0; rep < 2000; rep++) {
            std::vector<uint8_t> buf(n + 2 * PAD, 0xFF);   // poison: non-ACGT, low bits 3
            for (int i = 0; i < n; i++) buf[PAD + i] = (uint8_t)(rng.next() & 3);
            const uint8_t *q = buf.data() + PAD;
            uint32_t any = 99;
            const uint32_t code = seed_jump_pack(q, n, &any);
            CHECK(code == ref_code(q, n));
            CHECK(any < 4);
            CHECK(seed_run_non_acgt(q, n) < 4);
        }
    }
}

TEST_CASE("seed_jump_pack keeps each base's low two bits and flags a non-ACGT base"
          * doctest::test_suite("unit/mem_seed")) {
    Rng rng(0xacd7);
    const uint8_t bad[] = {4, 5, 7, 0x80, 0xFF};
    for (int n = 1; n <= 16; n++) {
        for (int at = 0; at < n; at++) {
            for (uint8_t b : bad) {
                std::vector<uint8_t> buf(n + 2 * PAD, 0);   // poison: ACGT, so a stray read hides the flag
                for (int i = 0; i < n; i++) buf[PAD + i] = (uint8_t)(rng.next() & 3);
                buf[PAD + at] = b;
                const uint8_t *q = buf.data() + PAD;
                uint32_t any = 0;
                const uint32_t code = seed_jump_pack(q, n, &any);
                CHECK(code == ref_code(q, n));
                CHECK(any >= 4);
                CHECK(seed_run_non_acgt(q, n) >= 4);
            }
        }
    }
}

TEST_CASE("seed_run_non_acgt reads only the run, at every length"
          * doctest::test_suite("unit/mem_seed")) {
    Rng rng(0x9a7);
    for (int n = 0; n <= 70; n++) {
        // Clean run between non-ACGT poison: a read outside the run would flag it.
        std::vector<uint8_t> buf(n + 2 * PAD, 4);
        for (int i = 0; i < n; i++) buf[PAD + i] = (uint8_t)(rng.next() & 3);
        const uint8_t *q = buf.data() + PAD;
        CHECK(seed_run_non_acgt(q, n) < 4);
        CHECK(ref_non_acgt(q, n) == false);
        // One bad base at each position is seen.
        for (int at = 0; at < n; at++) {
            const uint8_t keep = buf[PAD + at];
            buf[PAD + at] = 4;
            CHECK(seed_run_non_acgt(q, n) >= 4);
            buf[PAD + at] = keep;
        }
    }
}

TEST_CASE("seed_jump_pack reads only the run"
          * doctest::test_suite("unit/mem_seed")) {
    Rng rng(0x0b5);
    for (int n = 0; n <= 16; n++) {
        std::vector<uint8_t> buf(n + 2 * PAD, 4);   // non-ACGT poison would set any
        for (int i = 0; i < n; i++) buf[PAD + i] = (uint8_t)(rng.next() & 3);
        uint32_t any = 0;
        (void)seed_jump_pack(buf.data() + PAD, n, &any);
        CHECK(any < 4);
    }
}
