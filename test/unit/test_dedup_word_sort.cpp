// test/unit/test_dedup_word_sort.cpp -- src/dedup_word_sort.h, the sort of
// mem_sort_dedup_patch's packed permutation words.
//
// The networks are proved by the 0-1 principle: a comparator network sorts
// every input iff it sorts every 0-1 input, so each size's network is run over
// all 2^n bit patterns. The whole sort is then checked against std::sort on
// random, presorted, reversed, organ-pipe and duplicate-heavy arrays (the last
// partition badly and reach the depth fallback), for both word widths.
//
// Fixtures are built in-memory; no test data files are read.

#include <algorithm>
#include <cstdint>
#include <vector>

#include "doctest/doctest.h"
#include "dedup_word_sort.h"

namespace {

// Deterministic 64-bit LCG, so every fixture is reproducible.
struct Rng {
    uint64_t s;  // LCG state
    explicit Rng(uint64_t seed) : s(seed) {}
    // Advances the state and returns the high bits, whose period is the long one.
    uint64_t next() { s = s * 6364136223846793005ULL + 1442695040888963407ULL; return s >> 11; }
};

// Sort `v` with dedup_word_sort::sort and report whether it matches std::sort.
template <typename W>
bool sorts_like_std(std::vector<W> v) {
    std::vector<W> want(v), tmp(v.size() + 1);
    std::sort(want.begin(), want.end());
    dedup_word_sort::sort(v.data(), v.size(), tmp.data());
    return v == want;
}

// The array shapes, built from a random draw `r` (distinct when `pool` == 0,
// otherwise drawn from `pool` values).
template <typename W>
std::vector<W> shaped(Rng &rng, size_t n, int shape, uint64_t pool) {
    std::vector<W> v;
    for (size_t i = 0; i < n; ++i) {
        const uint64_t r = pool ? rng.next() % pool : rng.next() * 2654435761ULL + i;
        v.push_back(static_cast<W>(r) << (sizeof(W) * 8 - 64) | static_cast<W>(i));
        if (pool) v.back() = static_cast<W>(r);
    }
    if (shape == 1) std::sort(v.begin(), v.end());
    if (shape == 2) std::sort(v.rbegin(), v.rend());
    if (shape == 3) {   // organ pipe: ascending then descending
        std::sort(v.begin(), v.end());
        std::reverse(v.begin() + static_cast<long>(n / 2), v.end());
    }
    return v;
}

template <typename W>
void check_all_shapes(uint64_t seed) {
    Rng rng(seed);
    const size_t sizes[] = {0, 1, 2, 3, 7, 8, 9, 15, 16, 17, 24, 31, 33, 64, 127, 128, 129, 200, 500, 1000, 4097};
    for (size_t si = 0; si < sizeof sizes / sizeof sizes[0]; ++si)
        for (int shape = 0; shape < 4; ++shape)
            for (int pool = 0; pool <= 3; ++pool) {
                CAPTURE(sizes[si]); CAPTURE(shape); CAPTURE(pool);
                const uint64_t pools[] = {0, 1, 2, 7};
                CHECK(sorts_like_std(shaped<W>(rng, sizes[si], shape, pools[pool])));
            }
}

}  // namespace

TEST_CASE("the small-range networks sort every 0-1 input of every size up to 16"
          * doctest::test_suite("unit/dedup_word_sort")) {
    long cases = 0;
    for (size_t n = 0; n <= dedup_word_sort::SMALL_MAX; ++n)
        for (uint32_t bits = 0; bits < (1u << n); ++bits) {
            uint64_t a[dedup_word_sort::SMALL_MAX];
            for (size_t i = 0; i < n; ++i) a[i] = (bits >> i) & 1;
            dedup_word_sort::small_sort(a, n);
            bool ok = true;
            for (size_t i = 1; i < n; ++i) ok = ok && a[i - 1] <= a[i];
            // and it is a permutation: the count of ones is kept
            int ones = 0;
            for (size_t i = 0; i < n; ++i) ones += static_cast<int>(a[i]);
            ok = ok && ones == __builtin_popcount(bits);
            if (!ok) { CAPTURE(n); CAPTURE(bits); CHECK(ok); }
            ++cases;
        }
    CHECK(cases == (1L << 17) - 1);
}

TEST_CASE("the word sort matches std::sort on 64-bit words"
          * doctest::test_suite("unit/dedup_word_sort")) {
    check_all_shapes<uint64_t>(0xd5d0001ULL);
}

#if defined(__SIZEOF_INT128__)
TEST_CASE("the word sort matches std::sort on 128-bit words"
          * doctest::test_suite("unit/dedup_word_sort")) {
    check_all_shapes<unsigned __int128>(0xd5d0002ULL);
}
#endif

TEST_CASE("the word sort's depth fallback still sorts"
          * doctest::test_suite("unit/dedup_word_sort")) {
    // Depth 0 hands every range above the network size straight to pdqsort;
    // depth 1 partitions once first.
    Rng rng(0xd5d0003ULL);
    for (int depth = 0; depth <= 1; ++depth)
        for (size_t n = 17; n < 300; n += 13) {
            std::vector<uint64_t> v = shaped<uint64_t>(rng, n, 0, 0), want(v), tmp(n);
            std::sort(want.begin(), want.end());
            dedup_word_sort::sort_depth(v.data(), n, tmp.data(), depth);
            CHECK(v == want);
        }
}
