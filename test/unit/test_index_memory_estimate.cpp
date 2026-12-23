// test/unit/test_index_memory_estimate.cpp — the index memory preflight arithmetic.
//
// `bwa-mem3 index` refuses a build whose estimated peak exceeds --max-memory.
// These decide whether that refusal is correct:
//
//   libsais_sa_is_64bit(N)              — whether a suffix array would need int64
//                                         entries; the build then sorts suffixes in
//                                         batches (src/blockbwt.c) instead.
//   libsais_estimate_peak_bytes(N, opts)— the estimate compared against the budget.
//   libsais_meth_budget(l_pac, opts)    — the same for the two builds of --meth.
//
// The thresholds below are derived from the constants themselves — INT32_MAX -
// 10000 for the SA-width switch, 8, 12 or 3 B/base plus the sampled SA for the
// cost — plus, in the last cases, peak-RSS figures recorded from real builds.
//
// `N` throughout is the DOUBLED text length (2 * l_pac), whose suffixes the build
// sorts; a `--meth` seed index doubles it again (4 * l_pac).

#include "doctest/doctest.h"

#include "libsais_build.h"

#include <cstdint>

namespace {

constexpr int64_t kGiB          = 1LL << 30;
constexpr int64_t kSwitchPoint  = (int64_t)INT32_MAX - 10000;   // N + 1 >= this => int64 SA

// Reference lengths (l_pac) of the genomes this preflight actually gates.
constexpr int64_t kHg38Lpac   = 3217346917LL;
constexpr int64_t kChr17Lpac   = 83257441LL;

LibsaisBuildOpts options(int sa_compx, int64_t sa_block = -1)
{
    LibsaisBuildOpts opts;
    opts.sa_compx = sa_compx;
    opts.sa_block = sa_block;
    return opts;
}

const LibsaisBuildOpts kDefault = LibsaisBuildOpts();
const LibsaisBuildOpts kSuffixArray = options(3, 0);

} // namespace

TEST_SUITE("unit/libsais_build") {

TEST_CASE("libsais_sa_is_64bit: switches exactly at INT32_MAX - 10000") {
    CHECK(libsais_sa_is_64bit(kSwitchPoint - 2) == false);
    CHECK(libsais_sa_is_64bit(kSwitchPoint - 1) == true);   // N + 1 == threshold
    CHECK(libsais_sa_is_64bit(kSwitchPoint) == true);
    CHECK(libsais_sa_is_64bit(0) == false);
}

TEST_CASE("libsais_estimate_peak_bytes: 8 B/base int32, 4 by blocks, 12 B/base int64") {
    CHECK(libsais_estimate_peak_bytes(1000, kDefault) == 1001 * 8);
    CHECK(libsais_estimate_peak_bytes(1000, kSuffixArray) == 1001 * 8);
    CHECK((double)libsais_estimate_peak_bytes(kSwitchPoint, kDefault) == doctest::Approx(kSwitchPoint * 4.0));
    CHECK(libsais_estimate_peak_bytes(kSwitchPoint, kSuffixArray) == (kSwitchPoint + 1) * 12);
    CHECK((double)libsais_estimate_peak_bytes(80000000000LL, kDefault) == doctest::Approx(80000000000 * 4.0));
}

TEST_CASE("libsais_estimate_peak_bytes: the .0123 costs no memory") {
    LibsaisBuildOpts opts;
    opts.emit_unpacked_ref = true;
    CHECK(libsais_estimate_peak_bytes(1000, opts) == libsais_estimate_peak_bytes(1000, kDefault));
    CHECK(libsais_estimate_peak_bytes(2 * kHg38Lpac, opts) == libsais_estimate_peak_bytes(2 * kHg38Lpac, kDefault));
}

TEST_CASE("libsais_estimate_peak_bytes: by blocks, a denser SA sample costs more") {
    // The whole sample is held in memory: 8 B per row at -u 0, 1 B at -u 3.
    const int64_t N = 2 * kHg38Lpac;
    CHECK((double)libsais_estimate_peak_bytes(N, options(0)) == doctest::Approx(N * 11.0));
    CHECK((double)libsais_estimate_peak_bytes(N, options(6)) == doctest::Approx(N * 3.125));
}

TEST_CASE("libsais_estimate_peak_bytes: a batch over the default costs 14 B per suffix more") {
    for (int64_t N : {200000000LL, 2 * (long long)kHg38Lpac}) { // forced, or by default in batches
        CAPTURE(N);
        const int64_t batch = N / 8 + 1, by_default = libsais_estimate_peak_bytes(N, options(3, batch));
        CHECK((double)by_default == doctest::Approx(N * 4.0));
        CHECK(libsais_estimate_peak_bytes(N, options(3, 3001)) == by_default);
        CHECK(libsais_estimate_peak_bytes(N, options(3, 2 * batch)) == by_default + 14 * batch);
        // No batch has more suffixes than the text.
        CHECK(libsais_estimate_peak_bytes(N, options(3, N)) == by_default + 14 * (N - batch));
        CHECK(libsais_estimate_peak_bytes(N, options(3, INT64_MAX)) == by_default + 14 * (N - batch));
    }
}

TEST_CASE("libsais_estimate_peak_bytes: hg38 needs ~24 GiB") {
    // Bracketed rather than pinned so a deliberate recalibration of the
    // per-base margin does not fail this test spuriously.
    const int64_t hg38 = libsais_estimate_peak_bytes(2 * kHg38Lpac, kDefault);
    CHECK(hg38 > 23 * kGiB);
    CHECK(hg38 < 25 * kGiB);
}

TEST_CASE("libsais_meth_budget: the seed costs ~2x the original, unless it alone is sorted in batches") {
    // --meth builds the original over 2 * l_pac, then a seed over 4 * l_pac
    // (an f... C->T and an r... G->A contig per chromosome). Both hg38 halves
    // sort by blocks, so the ratio is exactly the text-length ratio.
    const MethBudget hg38 = libsais_meth_budget(kHg38Lpac, kDefault);
    CHECK(hg38.orig_bytes == libsais_estimate_peak_bytes(2 * kHg38Lpac, kDefault));
    CHECK(hg38.seed_bytes == libsais_estimate_peak_bytes(4 * kHg38Lpac, kDefault));
    CHECK(hg38.seed_bytes == doctest::Approx((double)hg38.orig_bytes * 2).epsilon(0.001));
    CHECK(hg38.need_bytes == hg38.seed_bytes);
    CHECK(hg38.need_bytes > 47 * kGiB);
    CHECK(hg38.need_bytes < 49 * kGiB);
    CHECK(hg38.seed_dominates);
    CHECK(hg38.ref_bases == 2 * kHg38Lpac);

    // chr17 stays on the int32 path for BOTH halves, so the 2x holds there too
    // — this is the case the shell tests exercise. A budget can clear the original
    // while the seed cannot fit, which used to be discovered only after the
    // original index had already been built and written.
    const MethBudget chr17 = libsais_meth_budget(kChr17Lpac, kDefault);
    CHECK(libsais_sa_is_64bit(4 * kChr17Lpac) == false);
    CHECK(chr17.seed_bytes == doctest::Approx((double)chr17.orig_bytes * 2).epsilon(0.001));
    CHECK(chr17.need_bytes == chr17.seed_bytes);
    CHECK(chr17.seed_dominates);
    CHECK(chr17.ref_bases == 2 * kChr17Lpac);

    // From ~0.54 to ~1.07 Gbp the original still uses an int32 suffix array, at 8 B
    // per base, and the seed is sorted in batches, at 4 B per base of twice the text:
    // a tie, which either can win by a few bytes, and no reason to blame the seed.
    for (int64_t l_pac : {600000000LL, 700000000LL, 800000001LL}) {
        CAPTURE(l_pac);
        const MethBudget tie = libsais_meth_budget(l_pac, kDefault);
        CHECK(tie.seed_bytes == doctest::Approx((double)tie.orig_bytes).epsilon(0.001));
        CHECK(tie.need_bytes >= tie.seed_bytes);
        CHECK(tie.need_bytes >= tie.orig_bytes);
        CHECK_FALSE(tie.seed_dominates);
        CHECK(tie.ref_bases == l_pac);
    }
}

// The estimate is a promise: the build it gates must not exceed it. These are
// peak-RSS figures MEASURED with /usr/bin/time -l and RSS sampling on arm64
// hosts, so they are a floor on the required margin rather than a universal
// bound -- another host's allocator or thread count can peak higher. They exist to
// stop the per-base constants being lowered back to a value that real builds
// overrun, which is exactly what the int32 constant did at 6 B/base.
namespace {

struct MeasuredPeak {
    const char*      label;
    int64_t          bases;        // of the doubled text, or of the reference for --meth
    int64_t          peak_bytes;   // observed peak RSS
    LibsaisBuildOpts opts;
};

void check_covered(const MeasuredPeak& m, int64_t est)
{
    CAPTURE(m.label);
    CAPTURE(est);
    CAPTURE(m.peak_bytes);
    CHECK(est > m.peak_bytes);
}

// Single builds through a suffix array: `index` on cumulative hg38 slices (and each
// --meth run's first build, which is an ordinary build of the original reference).
const MeasuredPeak kSuffixArrayPeaks[] = {
    {"chr17       (int32)",   166514882,   902348800LL, kSuffixArray},
    {"chr17 seed  (int32)",   333029764,  1776664576LL, kSuffixArray},
    {"chr1        (int32)",   497912844,  2812051456LL, kSuffixArray},
    {"chr1-2      (int32)",   982299902,  5185159168LL, kSuffixArray},
    {"chr1-3      (int32)",  1378891020,  8129052672LL, kSuffixArray},
    {"chr1-4      (int32)",  1759320130, 10151133184LL, kSuffixArray},
    {"chr1-5      (int32)",  2122396648, 12057460736LL, kSuffixArray},
    {"chr1-6      (int64)",  2464008606, 24248434688LL, kSuffixArray},
    {"chr1-7      (int64)",  2782700552, 27249328128LL, kSuffixArray},
    {"chr1-8      (int64)",  3072977824, 29934387200LL, kSuffixArray},
    {"chr1-9      (int64)",  3349767258, 30999101440LL, kSuffixArray},
};

// Single builds that sort suffixes by blocks, the largest of -t 8 and -t 16. Linux for
// the text of one base: there macOS reports 10.8 GB, over the estimate, as it counts
// pages freed since.
const MeasuredPeak kBatchedPeaks[] = {
    {"chr1-6",               2464008606,  7864893440LL, kDefault},
    {"chr1-9",               3349767258, 10936303616LL, kDefault},
    {"GRCh38",               6199845082, 19590971392LL, kDefault},
    {"chr1-6 -u 0",          2464008606, 25120915456LL, options(0)},
    {"15% AT repeats",       2400000000,  8719482880LL, kDefault},
    {"one base",             2400000000,  7403000000LL, kDefault},
};

// `index --meth` whole-process peaks, by the length of the original reference: both
// builds through an int32 suffix array, then the seed or both by blocks.
const MeasuredPeak kMethProcessPeaks[] = {
    {"chr17 --meth",           83257441,  2311536640LL, kDefault},
    {"chr1 --meth",           248956422,  7044399104LL, kDefault},
    {"chr1-2 --meth",         491149951, 11325145088LL, kDefault},
    {"chr1-3 --meth",         689445510,  9651863552LL, kDefault},
    {"chr1-5 --meth",        1061198324, 13517127680LL, kDefault},
    {"GRCh38 --meth",        3099922541, 41193586688LL, kDefault},
};

} // namespace

TEST_CASE("libsais_estimate_peak_bytes: covers every measured single-build peak") {
    for (const MeasuredPeak& m : kSuffixArrayPeaks) check_covered(m, libsais_estimate_peak_bytes(m.bases, m.opts));
    for (const MeasuredPeak& m : kBatchedPeaks) check_covered(m, libsais_estimate_peak_bytes(m.bases, m.opts));
}

TEST_CASE("libsais_meth_budget: covers every measured --meth process peak") {
    // This is the property the old int32 constant broke: the larger build's
    // estimate has to cover the whole invocation, because the original build's
    // memory is still resident when the seed build runs.
    for (const MeasuredPeak& m : kMethProcessPeaks) check_covered(m, libsais_meth_budget(m.bases, m.opts).need_bytes);
}

}  // TEST_SUITE("unit/libsais_build")
