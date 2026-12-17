// test/unit/test_bandedswa_gap_bound.cpp
//
// The extension tiers' gap-cost bounds (bwamem.cpp: bsw8_envelope_ok and bsw16_gap_fits),
// checked on the kernels against scalarBandedSWA.
//
// 16-bit: the 128-bit 16-bit kernel (the one arm64 runs) opens a gap by subtracting o + e,
// in a wrapping int16, from a diagonal score as low as min(h0, 1) + INT8_MIN, so the tier
// admits a pair only while
//
//   min(h0, 1) + INT8_MIN - (o + e) >= INT16_MIN,  i.e.  o + e <= min(h0, 1) + 32640.
//
// At -B 128 a mismatch scores INT8_MIN, so a pair whose first base mismatches reaches that
// lowest diagonal on its first cell. For seed scores 1, -1 and -20, with the cost put in the
// open (e = 1), in the extend (o = 6) or wholly in the extend (o = 0):
//   1. at the bound (o + e equal to it), getScores16 matches scalarBandedSWA on every field of
//      every pair, and sortPairsLenExt keeps every pair on the 16-bit tier;
//   2. one past it, sortPairsLenExt sends every pair to the scalar tier;
//   3. on arm64 only, getScores16 one past the bound differs from scalarBandedSWA on some
//      pair: the gap opens near INT16_MAX, so the bound is tight. The AVX2 and AVX-512BW
//      kernels floor the diagonal at 0 before a saturating gap open and stay exact there,
//      which is why the bound is taken from the 128-bit kernel.
// A large extend inside the bound on long pairs with -A 50 (-E 16400, a lane band of 2) and
// at it is checked too: the 16-bit kernels' first-column seed subtracts e per row without
// clamping and can wrap there, and only the band head moving past column 0 keeps that out of
// the result. It runs on pairs whose first base mismatches (dead after row 0 at -B 128) and on
// pairs with a matching prefix, which the scalar kernel follows through later rows (checked:
// its query end reaches kLivePrefix on every pair) while the band head moves along the seed
// column.
//
// 8-bit: the kernels hold o + e in a byte, so the tier admits a pair only while o + e <= 255.
// At exactly 255 (as 254 + 1 and as 0 + 255), every pair bsw8_envelope_ok admits gets the
// same result from getScores8 as from scalarBandedSWA.
// Deterministic (fixed RNG seeds).
#include <cstdint>
#include <cstdlib>
#include <random>
#include <vector>

#include "doctest/doctest.h"
#include "bandedSWA.h"
#include "bwamem.h"
#include "bsw_may_stop.h"
#include "ext_result.h"

#if HAVE_BSW_VECTOR_8_16

namespace {

using bwa_tests::ExtResult;

constexpr int kW = 100, kZdrop = 100, kEndBonus = 5;

// The largest o + e the 16-bit tier admits for seed score h0.
int oe_bound(int h0) { return (h0 < 1 ? h0 : 1) + INT8_MIN - INT16_MIN; }

// The query lengths of a batch: len2 in [lo, lo + span], len1 = len2 plus up to 20 bases.
struct Lens { int lo, span; };
constexpr Lens kShort{30, 30}, kLong{380, 40};

struct Batch {
    std::vector<uint8_t> ref, qer;
    std::vector<SeqPair> pairs;
};

// The matching prefix of a live-start pair: its random mismatches fall past it.
constexpr int kLivePrefix = 120;

// n pairs seeded at h0: the query copies the reference except two random mismatches and, unless
// live_start, its first base, which mismatches. The random mismatches fall past the first base,
// or past kLivePrefix bases on a live-start pair, and the reference runs up to 20 bases past the
// query. live_start needs lens.lo > kLivePrefix.
Batch make_batch(int h0, long n, uint64_t seed, Lens lens, bool live_start = false)
{
    REQUIRE((!live_start || lens.lo > kLivePrefix));
    const int maxlen = lens.lo + lens.span + 20, stride = maxlen + 64;
    Batch b;
    b.ref.assign((size_t)stride * n, 0);
    b.qer.assign((size_t)stride * n, 0);
    b.pairs.assign(((n + 63) / 64) * 64 + 64, SeqPair{});   // lane round-up plus slack
    std::mt19937_64 rng(seed);
    for (long c = 0; c < n; ++c) {
        const int len2 = lens.lo + (int)(rng() % (lens.span + 1)), len1 = len2 + (int)(rng() % 21);
        uint8_t *s1 = &b.ref[(size_t)c * stride], *s2 = &b.qer[(size_t)c * stride];
        for (int i = 0; i < len1; ++i) s1[i] = (uint8_t)(rng() % 4);
        for (int i = 0; i < len2; ++i) s2[i] = s1[i];
        if (!live_start) s2[0] = (uint8_t)((s1[0] + 1) & 3);
        const int from = live_start ? kLivePrefix : 1;
        for (int k = 0; k < 2; ++k) { const int j = from + (int)(rng() % (len2 - from)); s2[j] = (uint8_t)((s1[j] + 2) & 3); }
        SeqPair &p = b.pairs[c];
        p.id = c; p.seqid = c; p.regid = c;
        p.len1 = len1; p.len2 = len2; p.h0 = h0;
        p.idr = (int)((size_t)c * stride); p.idq = (int)((size_t)c * stride);
        p.score = p.tle = p.gtle = p.qle = p.gscore = p.max_off = -1;
    }
    return b;
}

// getScores8 (width 8) or getScores16 (width 16) against scalarBandedSWA, both gaps at open o
// and extend e, match a and mismatch b; returns the number of pairs whose result differs. The
// comparison is bwa_tests::same_result: every field, except that on an 8-bit call that may have
// stopped lanes gscore and gtle are compared only where the callers read them. min_qle, when
// given, receives the smallest query end the scalar kernel reports over the batch.
long diffs(int width, int h0, int o, int e, int a, int b, Lens lens, long n,
           bool live_start = false, int *min_qle = nullptr)
{
    int8_t mat[25];
    bwa_fill_scmat(a, b, mat);
    BandedPairWiseSW bsw(o, e, o, e, kZdrop, kEndBonus, mat, (int8_t)a, (int8_t)b, 1);

    Batch bt = make_batch(h0, n, 0x6A9B0D16ull ^ (uint64_t)(uint32_t)h0 ^ ((uint64_t)(uint32_t)e << 32), lens,
                          live_start);
    std::vector<ExtResult> oracle(n);
    if (min_qle) *min_qle = INT32_MAX;
    for (long c = 0; c < n; ++c) {
        const SeqPair &p = bt.pairs[c];
        ExtResult &O = oracle[c];
        O.score = bsw.scalarBandedSWA(p.len2, &bt.qer[p.idq], p.len1, &bt.ref[p.idr], kW, h0,
                                      &O.qle, &O.tle, &O.gtle, &O.gscore, &O.max_off);
        if (min_qle && O.qle < *min_qle) *min_qle = O.qle;
    }
    if (width == 8) bsw.getScores8(bt.pairs.data(), bt.ref.data(), bt.qer.data(), (int32_t)n, 1, kW);
    else            bsw.getScores16(bt.pairs.data(), bt.ref.data(), bt.qer.data(), (int32_t)n, 1, kW);
    const bool stops = bwa_tests::bsw8_may_stop(bsw, width);

    long diffs = 0;
    for (long c = 0; c < n; ++c) {
        const SeqPair &g = bt.pairs[c];
        REQUIRE(g.id >= 0); REQUIRE(g.id < n);
        if (!bwa_tests::same_result(bwa_tests::ext_result_of(g), oracle[g.id], kEndBonus, stops)) diffs++;
    }
    return diffs;
}

// sortPairsLenExt's tier counts for the batch, both gaps at open o and extend e, match a.
void tiers(int h0, int o, int e, int a, Lens lens, long n, int &n8, int &n16, int &n1,
           bool live_start = false)
{
    Batch b = make_batch(h0, n, 0x7E125EEDull, lens, live_start);
    std::vector<SeqPair> tmp(b.pairs.size());
    n8 = n16 = n1 = -1;
    sortPairsLenExt(b.pairs.data(), (int32_t)n, tmp.data(), n8, n16, n1, a, kW, kZdrop, o, e, o, e);
}

}  // namespace

TEST_CASE("bandedSWA 16-bit gap bound: exact at the tier's bound, routed off one past it"
          * doctest::test_suite("unit/bandedswa-gap-bound")) {
    constexpr int kA = 1, kB = 128;
    const long n = 200;
    for (int h0 : {1, -1, -20}) {
        const int oe = oe_bound(h0);
        for (int o : {oe - 1, 6, 0}) {   // the cost in the open, in the extend, wholly in the extend
            CAPTURE(h0); CAPTURE(oe); CAPTURE(o);
            int n8, n16, n1;
            tiers(h0, o, oe - o, kA, kShort, n, n8, n16, n1);
            CHECK(n8 == 0); CHECK(n16 == n); CHECK(n1 == 0);
            CHECK(diffs(16, h0, o, oe - o, kA, kB, kShort, n) == 0);

            tiers(h0, o, oe + 1 - o, kA, kShort, n, n8, n16, n1);
            CHECK(n8 == 0); CHECK(n16 == 0); CHECK(n1 == n);
#if defined(__aarch64__)
            CHECK(diffs(16, h0, o, oe + 1 - o, kA, kB, kShort, n) > 0);
#endif
        }
    }
#if !defined(__aarch64__)
    MESSAGE("bound tightness (getScores16 one past the bound) is checked on arm64 only: "
            "the AVX2 and AVX-512BW 16-bit kernels floor the diagonal at 0 and stay exact there");
#endif
}

TEST_CASE("bandedSWA 16-bit gap bound: a large extend inside the bound on wide lane bands"
          * doctest::test_suite("unit/bandedswa-gap-bound")) {
    // -A 50 on 380-440 bp pairs: scores reach about 20,000, so at -E 16400 the band
    // ((qlen * A - o) / e + 1) is 2 and the first-column seed (h0 - o - k*e, wrapping past
    // INT16_MIN at k = 2) lies inside it at row 0; at the bound itself the band is 1. A
    // failure here means a change to the seed column or the band-head masking let it in.
    // Mismatch-first pairs die after row 0; live-start pairs match their first kLivePrefix
    // bases, so the scalar kernel carries them through later rows, where the band head must
    // keep masking the wrapped seed column. min_qle pins that every pair gets through them.
    constexpr int kA = 50, kB = 128, kO = 6;
    const long n = 128;
    for (bool live : {false, true}) {
        for (int h0 : {20, 1}) {
            for (int e : {16400, oe_bound(h0) - kO}) {
                CAPTURE(live); CAPTURE(h0); CAPTURE(e);
                int n8, n16, n1;
                tiers(h0, kO, e, kA, kLong, n, n8, n16, n1, live);
                REQUIRE(n16 == n);
                int min_qle = 0;
                CHECK(diffs(16, h0, kO, e, kA, kB, kLong, n, live, &min_qle) == 0);
                if (live) CHECK(min_qle >= kLivePrefix);
            }
        }
    }
}

TEST_CASE("bandedSWA 8-bit gap bound: exact at o + e == 255"
          * doctest::test_suite("unit/bandedswa-gap-bound")) {
    // The default -B 4: at -B 128 the 8-bit kernels mis-score a mismatch (a separate bound).
    constexpr int kA = 1, kB = 4;
    const long n = 200;
    for (int h0 : {1, 20, 60}) {
        for (int o : {254, 0}) {
            const int e = 255 - o;
            CAPTURE(h0); CAPTURE(o); CAPTURE(e);
            int n8, n16, n1;
            tiers(h0, o, e, kA, kShort, n, n8, n16, n1);
            // Every pair is on the 8-bit tier, unless BWAMEM3_DISABLE_BSW8 sends it to
            // the 16-bit tier; the direct 8-bit kernel comparison below runs either way.
            const char *no8 = std::getenv("BWAMEM3_DISABLE_BSW8");
            if (no8 && std::atoi(no8)) REQUIRE(n16 == n);
            else REQUIRE(n8 == n);
            CHECK(diffs(8, h0, o, e, kA, kB, kShort, n) == 0);
        }
    }
}

#endif  // HAVE_BSW_VECTOR_8_16
