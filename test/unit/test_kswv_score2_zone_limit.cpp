// test/unit/test_kswv_score2_zone_limit.cpp
//
// Mate rescue on reference windows just under the kernels' 32767-row limit (fg-labs/bwa-mem3#810).
// Every batched rescue kernel (kswv, 8- and 16-bit) keeps each job's score2 exclusion zone, its best
// row te plus or minus val = ceil(score / qmax), in int16_t. On a window of up to 32767 rows whose
// best hit ends within val rows of row 32767, te + val wraps negative, the zone excludes nothing,
// and a weaker hit inside it, or the best hit itself, comes back as score2 / te2 where ksw_align2,
// which keeps the zone in int, reports none.
//
// mem_matesw_batch_pre therefore sends a job to the kernels only when kswv_window_fits(len1, len2)
// (len1 - 1 + len2 <= INT16_MAX: te <= len1 - 1 and val <= len2), and every other job to
// ksw_align2. The test scores a batch on the kernels and requires every job the predicate admits to
// match ksw_align2 in every field (score, te, qe, score2, te2, tb and qb). The jobs end their best
// hit on or near the window's last row, with a weaker hit inside the zone, at window lengths on both
// sides of the bound: for a 100-base mate (8-bit) and a 300-base one (16-bit, where val can exceed
// 255). The aligner's own call site is checked end to end by test/regression/rescue_long_window.sh.
//
// Not vacuous: on several jobs the predicate rejects, the kernel's own result differs from
// ksw_align2's, so a looser predicate (for instance the row limit alone) would admit a wrong result.
//
// Run through make_kswv as production runs it (both phases, the runtime tier: BWAMEM3_FORCE_TIER
// selects it), with symmetric scoring and with a --meth freed-cell matrix.

#include <cstdint>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"

#include "ksw_runner.h"
#include "kswr_cmp.h"
#include "kswv_runner.h"  // BWA_TESTS_HAVE_KSWV
#include "meth_scoring.h"
#include "scoring.h"
#include "seqpair.h"

#include "bwamem.h"  // MEM_METH_SCORING_GENOMIC
#include "kswv.h"    // KSWV_MAX_LEN1, kswv_window_fits

TEST_CASE("kswv_window_fits bounds the row count and the 16-bit score2 zone"
          * doctest::test_suite("unit/kswv")) {
    CHECK(KSWV_MAX_LEN1 == INT16_MAX);
    // len1 - 1 + len2 <= INT16_MAX: the zone's upper end te + val stays within int16_t.
    CHECK(kswv_window_fits(INT16_MAX + 1 - 100, 100));
    CHECK_FALSE(kswv_window_fits(INT16_MAX + 2 - 100, 100));
    CHECK(kswv_window_fits(INT16_MAX + 1 - 300, 300));
    CHECK_FALSE(kswv_window_fits(INT16_MAX + 2 - 300, 300));
    CHECK(kswv_window_fits(INT16_MAX, 1));
    CHECK_FALSE(kswv_window_fits(INT16_MAX + 1, 1));
    CHECK_FALSE(kswv_window_fits(INT16_MAX, 100));
    CHECK_FALSE(kswv_window_fits(70000, 100));
    CHECK(kswv_window_fits(1000, 151));
    // The padded mate (kswv_query_quantum8, never less than the 16-bit quantum) is the kernels'
    // int16_t column count: 32752 pads to 32752, 32753 to 32768, which wraps.
    CHECK(kswv_window_fits(7, 32752));
    CHECK_FALSE(kswv_window_fits(7, 32753));
    CHECK_FALSE(kswv_window_fits(7, 32761));   // the 16-bit quantum is 32768 too
    CHECK_FALSE(kswv_window_fits(1, INT16_MAX));
}

#if BWA_TESTS_HAVE_KSWV

#include "simd_dispatch.h"  // make_kswv

namespace {

using bwa_tests::TestPair;

// A hit: a copy of the query whose last base is on reference row `end`, with `mism` substitutions
// spread over it (0: exact).
struct Hit { int end; int mism; };

// A random reference of len1 bases holding `hits`, written in order.
TestPair zone_pair(std::mt19937 &rng, const std::vector<uint8_t> &qry, int len1,
                   const std::vector<Hit> &hits, const std::string &tag) {
    TestPair p;
    p.qry = qry;
    p.ref.resize(len1);
    std::uniform_int_distribution<int> base(0, 3);
    for (auto &b : p.ref) b = (uint8_t)base(rng);
    const int l2 = (int)qry.size();
    for (const Hit &h : hits) {
        REQUIRE(h.end >= l2 - 1);
        REQUIRE(h.end < len1);
        const int start = h.end - l2 + 1;
        for (int k = 0; k < l2; k++) p.ref[start + k] = qry[k];
        for (int m = 0; m < h.mism; m++) {
            const int k = (m + 1) * l2 / (h.mism + 1);
            p.ref[start + k] = (uint8_t)((qry[k] + 1) & 3);
        }
    }
    p.tag = tag;
    return p;
}

// Windows at the predicate's boundary, len1 = INT16_MAX + 1 - l2 (fits) and one row more (does
// not), and, for the 8-bit leg, at 32513 (INT16_MAX - 255 + 1, which a 255-row zone bound would
// admit) and at 32767 too, each with an exact hit ending on or l2 / 2 rows before the last row and a
// weaker one (3 substitutions) ending l2 rows earlier, inside the zone. The batch is kept small:
// ksw_align2 scores every job.
std::vector<TestPair> zone_batch(int l2, uint32_t seed, bool all_windows) {
    std::mt19937 rng(seed);
    std::uniform_int_distribution<int> base(0, 3);
    std::vector<uint8_t> qry(l2);
    for (auto &b : qry) b = (uint8_t)base(rng);

    const int fit = INT16_MAX + 1 - l2;   // the longest window kswv_window_fits admits
    std::vector<int> windows = {fit, fit + 1};
    if (all_windows) windows.insert(windows.end(), {32513, 32767});
    std::vector<TestPair> pairs;
    for (const int len1 : windows) {
        for (const int back : {0, l2 / 2}) {
            const int end = len1 - 1 - back;
            pairs.push_back(zone_pair(rng, qry, len1, {{end - l2, 3}, {end, 0}},
                                      "len1 " + std::to_string(len1) + ", hit ends at " + std::to_string(end)
                                          + ", second inside the zone"));
        }
        // The best hit alone, at the last row: the wrapped zone reports it as its own score2.
        pairs.push_back(zone_pair(rng, qry, len1, {{len1 - 1, 0}},
                                  "len1 " + std::to_string(len1) + ", one hit at the last row"));
    }
    // A short window in the same lane group, and one with its hit far from row 32767.
    pairs.push_back(zone_pair(rng, qry, 1000, {{700, 1}}, "short window"));
    pairs.push_back(zone_pair(rng, qry, 32767, {{5000, 0}, {20000, 2}}, "len1 32767, hits far from the end"));
    return pairs;
}

// Score the batch on the runtime tier's kswv (make_kswv, both phases) and compare every job
// kswv_window_fits admits with ksw_align2 at the same matrix, gaps and xtra, field by field. Require
// the kernel to differ from ksw_align2 on at least `min_wrong` of the jobs it rejects.
void check_zone_batch(const std::vector<TestPair> &pairs, const bwa_tests::ScoringMatrix &mat,
                      const int8_t *mat25, int xtra, bool use16, int min_wrong) {
    int32_t max_ref = 0, max_qry = 0;
    for (const auto &p : pairs) {
        if ((int32_t)p.ref.size() > max_ref) max_ref = (int32_t)p.ref.size();
        if ((int32_t)p.qry.size() > max_qry) max_qry = (int32_t)p.qry.size();
    }
    const std::vector<kswr_t> kern = bwa_tests::run_kswv_batch_runtime(pairs, mat, xtra, max_ref, max_qry,
                                                                       mat25, use16);
    REQUIRE(kern.size() == pairs.size());
    int bad = 0, admitted = 0, rejected = 0, kernel_wrong = 0, fits_at_bound = 0;
    for (size_t i = 0; i < pairs.size(); i++) {
        const kswr_t want = bwa_tests::run_scalar_ksw(pairs[i], mat, bwa_tests::DEFAULT_GAP_OPEN,
                                                      bwa_tests::DEFAULT_GAP_EXTEND, xtra);
        const int len1 = (int)pairs[i].ref.size(), len2 = (int)pairs[i].qry.size();
        if (!kswv_window_fits(len1, len2)) {   // the aligner scores this job with ksw_align2 itself
            ++rejected;
            kernel_wrong += !bwa_tests::kswr_all_fields_eq(want, kern[i]);
            continue;
        }
        ++admitted;
        fits_at_bound += len1 - 1 + len2 == INT16_MAX && want.te == len1 - 1;
        const kswr_t &got = kern[i];
        if (bwa_tests::kswr_all_fields_eq(want, got)) continue;
        ++bad;
        CAPTURE(i);
        CAPTURE(pairs[i].tag);
        CHECK(want.score == got.score);
        CHECK(want.te == got.te);
        CHECK(want.qe == got.qe);
        CHECK(want.score2 == got.score2);
        CHECK(want.te2 == got.te2);
        CHECK(want.tb == got.tb);
        CHECK(want.qb == got.qb);
    }
    const std::string what = std::string(bwa_tests::kswv_batch_tier_name()) + (use16 ? " 16-bit" : " 8-bit")
                           + (mat25 ? " freed-cell" : "");
    MESSAGE(what << ": " << bad << " of " << admitted << " admitted jobs differ from ksw_align2; kswv differs on "
                 << kernel_wrong << " of " << rejected << " rejected jobs");
    CHECK(bad == 0);
    // Not vacuous: the predicate keeps wrong kswv results out. A known kernel limit, not a goal: if
    // this fails because the kernels now keep the score2 zone exactly, kswv_window_fits can be
    // relaxed to the row limit (KSWV_MAX_LEN1) and this witness inverted.
    CHECK_MESSAGE(kernel_wrong >= min_wrong,
                  "kswv matched ksw_align2 on jobs kswv_window_fits rejects: if the kernels now keep the "
                  "score2 zone exactly, relax kswv_window_fits to the row limit and invert this check");
    CHECK(fits_at_bound >= 1);   // the bound is not loose: kswv is exact on the last window it admits
}

// The runtime tier has the freed-cell (--meth) kswv kernel: make_kswv with a freed-cell matrix does
// not fall back to scalar. Evaluated when the test case registers, like the tier predicate.
bool freed_cell_kswv_tier() {
    if (!bwa_tests::runtime_tier_has_batched_kswv()) return false;
    const auto mat = bwa_tests::meth_scoring_matrix(MEM_METH_SCORING_GENOMIC, /*ot=*/true, 1, 4);
    auto probe = make_kswv(bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                           bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                           mat[0], mat[1], 1, 1024, 128, mat.data());
    return !probe->needsScalar();
}

}  // namespace

// A mate of more than 32,760 bases pads (16-bit quantum) to 32768 columns, which the kernels take as a
// negative int16_t ncol: no columns run and every job of its lane group loses its rescue. len1 - 1 +
// len2 <= INT16_MAX alone admits it on a window of at most 7 rows (-k <= 7 at a contig edge). The
// batch puts such a job first, so it shares the first lane group with short jobs on every tier, and
// scores on the kernels only the jobs kswv_window_fits admits, as mem_matesw_batch_pre does.
TEST_CASE("kswv_window_fits keeps a mate that pads past 32767 columns off the kernels"
          * doctest::test_suite("unit/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    std::mt19937 rng(813);
    std::uniform_int_distribution<int> base(0, 3);
    std::vector<uint8_t> long_mate(32761), mate(100);
    for (auto &b : long_mate) b = (uint8_t)base(rng);
    for (auto &b : mate) b = (uint8_t)base(rng);
    std::vector<TestPair> pairs;
    {   // 7 rows holding the long mate's first 7 bases
        TestPair p;
        p.qry = long_mate;
        p.ref.assign(long_mate.begin(), long_mate.begin() + 7);
        p.tag = "7 rows, 32761-base mate";
        pairs.push_back(p);
    }
    for (int k = 0; k < 9; k++)
        pairs.push_back(zone_pair(rng, mate, 600 + 50 * k, {{300 + 20 * k, k % 3}},
                                  "short window " + std::to_string(k)));
    REQUIRE(kswv_query_quantum16((int)long_mate.size()) == INT16_MAX + 1);
    REQUIRE(pairs[0].ref.size() - 1 + pairs[0].qry.size() <= (size_t)INT16_MAX);   // the zone bound admits it

    const auto mat = bwa_tests::build_scoring_matrix(1, 4, 1);
    const int xtra = KSW_XSUBO | KSW_XSTART | bwa_tests::DEFAULT_MIN_SEED_LEN;   // 16-bit, as production
    std::vector<TestPair> batch;
    for (const auto &p : pairs)
        if (kswv_window_fits((int64_t)p.ref.size(), (int)p.qry.size())) batch.push_back(p);
    REQUIRE(batch.size() >= 9);
    int32_t max_ref = 0, max_qry = 0;
    for (const auto &p : batch) {
        if ((int32_t)p.ref.size() > max_ref) max_ref = (int32_t)p.ref.size();
        if ((int32_t)p.qry.size() > max_qry) max_qry = (int32_t)p.qry.size();
    }
    const std::vector<kswr_t> kern = bwa_tests::run_kswv_batch_runtime(batch, mat, xtra, max_ref + 1, max_qry + 16,
                                                                       nullptr, /*use16=*/true);
    REQUIRE(kern.size() == batch.size());
    int bad = 0;
    for (size_t i = 0; i < batch.size(); i++) {
        const kswr_t want = bwa_tests::run_scalar_ksw(batch[i], mat, bwa_tests::DEFAULT_GAP_OPEN,
                                                      bwa_tests::DEFAULT_GAP_EXTEND, xtra);
        if (bwa_tests::kswr_all_fields_eq(want, kern[i])) continue;
        ++bad;
        CAPTURE(batch[i].tag);
        CHECK(want.score == kern[i].score);
        CHECK(want.te == kern[i].te);
        CHECK(want.score2 == kern[i].score2);
    }
    const std::string what = std::string(bwa_tests::kswv_batch_tier_name()) + " 16-bit";
    MESSAGE(what << ": " << bad << " of " << batch.size() << " admitted jobs differ from ksw_align2");
    CHECK(bad == 0);
}

TEST_CASE("kswv equals ksw_align2 on every window near 32767 rows that kswv_window_fits admits"
          * doctest::test_suite("unit/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    {   // 8-bit, symmetric scoring
        const auto mat = bwa_tests::build_scoring_matrix(1, 4, 1);
        check_zone_batch(zone_batch(100, 810, true), mat, nullptr, bwa_tests::default_xtra_flags(1), false, 4);
    }
    {   // 16-bit, symmetric scoring; a 300-base mate, so val (up to 300) exceeds 255
        const auto mat = bwa_tests::build_scoring_matrix(1, 4, 1);
        // No KSW_XBYTE: ksw_align2 scores the 300-base query in 16 bits as the kernel does.
        const int xtra = KSW_XSUBO | KSW_XSTART | bwa_tests::DEFAULT_MIN_SEED_LEN;
        check_zone_batch(zone_batch(300, 811, false), mat, nullptr, xtra, true, 2);
    }
}

TEST_CASE("kswv equals ksw_align2 on every window near 32767 rows that kswv_window_fits admits (--meth freed-cell)"
          * doctest::test_suite("unit/kswv")
          * doctest::skip(!freed_cell_kswv_tier())) {
    const auto mat = bwa_tests::meth_scoring_matrix(MEM_METH_SCORING_GENOMIC, /*ot=*/true, 1, 4);
    check_zone_batch(zone_batch(100, 812, false), mat, mat.data(), bwa_tests::default_xtra_flags(1), false, 2);
}

#endif  // BWA_TESTS_HAVE_KSWV
