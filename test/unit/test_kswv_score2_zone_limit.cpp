// test/unit/test_kswv_score2_zone_limit.cpp
//
// Mate rescue on reference windows near 32767 rows, and the predicates that route rescue windows
// between the batched kernels and ksw_align2 (fg-labs/bwa-mem3#810).
//
// Every batched rescue kernel (kswv, 8- and 16-bit) used to keep each job's score2 exclusion zone,
// its best row te plus or minus val = ceil(score / qmax), in int16_t. On a window of up to 32767 rows
// whose best hit ended within val rows of row 32767, te + val wrapped negative, the zone excluded
// nothing, and a weaker hit inside it, or the best hit itself, came back as score2 / te2 where
// ksw_align2, which keeps the zone in int, reports none. The kernels keep it in int now, so the
// cases below run every job on the kernels and require every field (score, te, qe, score2, te2, tb
// and qb) to equal ksw_align2's: jobs whose best hit ends on or near the window's last row, with a
// weaker hit inside the zone, for a 100-base mate (8-bit) and a 300-base one (16-bit, where val can
// exceed 255). Not vacuous: on several jobs per leg the zone passes row 32767 (te + val >
// INT16_MAX), where the 16-bit zone fails the comparison.
//
// The kernels still take a lane group's padded mate length as an int16_t column count; a case below
// puts a mate that pads past it in a lane group with short jobs and scores only the jobs
// kswv_window_fits admits, the part of mem_matesw_batch_pre's routing (kswv_rescue_admits) that
// bounds the padded mate; at -A 1 the rest admits every short job.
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
#include "kswv_planted.h"
#include "kswv_runner.h"  // BWA_TESTS_HAVE_KSWV
#include "meth_scoring.h"
#include "scoring.h"
#include "seqpair.h"

#include "bwamem.h"  // MEM_METH_SCORING_GENOMIC
#include "kswv.h"    // KSWV_MAX_LEN1, kswv_te_row, kswv_window_fits, kswv_window_short, kswv_matches_ksw_align2

TEST_CASE("kswv_te_row reads a te lane as an unsigned row, keeping -1 as no hit"
          * doctest::test_suite("unit/kswv")) {
    CHECK(kswv_te_row((int16_t)-1) == -1);
    CHECK(kswv_te_row((int16_t)0) == 0);
    CHECK(kswv_te_row((int16_t)32767) == 32767);
    CHECK(kswv_te_row((int16_t)0x8000) == 32768);
    CHECK(kswv_te_row((int16_t)0xFFFE) == 65534);
    // The same through a volatile function pointer: constant arguments may be folded at compile
    // time in an optimizing build, and this keeps both of the function's branches at run time.
    int (*volatile te_row)(int16_t) = kswv_te_row;
    CHECK(te_row((int16_t)-1) == -1);
    CHECK(te_row((int16_t)0x8000) == 32768);
}

TEST_CASE("kswv_window_fits bounds the row count and the padded mate length"
          * doctest::test_suite("unit/kswv")) {
    CHECK(KSWV_MAX_LEN1 == UINT16_MAX);
    // The zone is kept in int, so a window near 32767 rows fits whatever the mate length.
    CHECK(kswv_window_fits(INT16_MAX + 2 - 100, 100));
    CHECK(kswv_window_fits(INT16_MAX, 300));
    CHECK(kswv_window_fits(KSWV_MAX_LEN1, 251));
    CHECK_FALSE(kswv_window_fits(KSWV_MAX_LEN1 + 1, 100));
    CHECK_FALSE(kswv_window_fits(70000, 100));
    // The padded mate (kswv_query_quantum8, never less than the 16-bit quantum) is the kernels'
    // int16_t column count: 32752 pads to 32752, 32753 to 32768, which wraps.
    CHECK(kswv_window_fits(1000, 32752));
    CHECK(kswv_window_fits(7, 32752));
    CHECK_FALSE(kswv_window_fits(7, 32753));
    CHECK_FALSE(kswv_window_fits(7, 32761));   // the 16-bit quantum is 32768 too
    CHECK_FALSE(kswv_window_fits(1000, INT16_MAX));

    // kswv_window_short: the windows the kernels scored while the zone was 16-bit.
    CHECK(kswv_window_short(INT16_MAX + 1 - 100, 100));
    CHECK_FALSE(kswv_window_short(INT16_MAX + 2 - 100, 100));
    CHECK_FALSE(kswv_window_short(40000, 100));

    // kswv_matches_ksw_align2: no 16-bit score past INT16_MAX (padded mate times the largest match
    // score), at any insertion gap open, 0 included (fg-labs/bwa-mem3#896).
    CHECK(kswv_matches_ksw_align2(151, 1, 6, 1, 6, 1, true));
    CHECK(kswv_matches_ksw_align2(151, 1, 1, 1, 6, 1, true));
    CHECK(kswv_matches_ksw_align2(151, 1, 0, 1, 6, 1, true));
    CHECK(kswv_matches_ksw_align2(151, 1, 0, 1, 6, 1, false));
    CHECK(kswv_matches_ksw_align2(151, 1, 0, 1, 0, 1, true));
    CHECK_FALSE(kswv_matches_ksw_align2(16369, 2, 0, 1, 6, 1, false));   // the score bound still applies
    CHECK(kswv_matches_ksw_align2(32752, 1, 6, 1, 6, 1, false));         // 32752 * 1
    CHECK(kswv_matches_ksw_align2(16368, 2, 6, 1, 6, 1, false));         // 16368 * 2 = 32736
    CHECK_FALSE(kswv_matches_ksw_align2(16369, 2, 6, 1, 6, 1, false));   // pads to 16384: 32768
    CHECK_FALSE(kswv_matches_ksw_align2(20000, 2, 6, 1, 6, 1, false));
    CHECK_FALSE(kswv_matches_ksw_align2(6600, 5, 6, 1, 6, 1, false));
}

TEST_CASE("kswv_i16_gap_fits bounds both signed constants and extension intermediates"
          * doctest::test_suite("unit/kswv")) {
    CHECK(kswv_i16_gap_fits(7, 16380));   // o + 2e = 32767
    CHECK(kswv_i16_gap_fits(6, 16381));   // o + 2e = 32768: INT16_MIN is representable
    CHECK_FALSE(kswv_i16_gap_fits(7, 16381));
    CHECK(kswv_i16_gap_fits(32766, 1));   // o + e = INT16_MAX
    CHECK_FALSE(kswv_i16_gap_fits(32767, 1));
    // Zero extension isolates the positive-constant bound from the subtraction bound.
    CHECK(kswv_i16_gap_fits(32767, 0));
    CHECK_FALSE(kswv_i16_gap_fits(32768, 0));
    CHECK_FALSE(kswv_i16_gap_fits(INT_MAX, INT_MAX));
    CHECK_FALSE(kswv_i16_gap_fits(INT_MAX, 1));
    CHECK_FALSE(kswv_i16_gap_fits(6, INT_MAX));
}

TEST_CASE("kswv_matches_ksw_align2 checks gap costs at the selected width"
          * doctest::test_suite("unit/kswv")) {
    CHECK(kswv_matches_ksw_align2(100, 1, 6, 249, 6, 249, true));
    CHECK_FALSE(kswv_matches_ksw_align2(100, 1, 6, 250, 6, 1, true));
    CHECK_FALSE(kswv_matches_ksw_align2(100, 1, 6, 1, 6, 250, true));
    CHECK(kswv_matches_ksw_align2(100, 3, 6, 250, 6, 250, false));
    CHECK_FALSE(kswv_matches_ksw_align2(100, 1, INT_MAX, INT_MAX, 6, 1, true));
    CHECK_FALSE(kswv_matches_ksw_align2(100, 1, 6, 1, INT_MAX, INT_MAX, true));
}

#if BWA_TESTS_HAVE_KSWV

namespace {

using bwa_tests::PlantedHit;
using bwa_tests::TestPair;

// Windows where the old 16-bit zone wrapped: len1 = INT16_MAX + 2 - l2 (one row past the last window
// whose zone stayed within 16 bits, INT16_MAX + 1 - l2) and, for the 8-bit leg, 32513 (INT16_MAX -
// 255 + 1, which a 255-row zone bound would have admitted) and 32767 too, each with an exact hit
// ending on or l2 / 2 rows before the last row and a weaker one (3 substitutions) ending l2 rows
// earlier, inside the zone. Plus the last window the 16-bit zone held (INT16_MAX + 1 - l2), a short
// window in the same lane group and a 32767-row window with its hits far from the end. The batch is
// kept small: ksw_align2 scores every job.
std::vector<TestPair> zone_batch(int l2, uint32_t seed, bool all_windows) {
    std::mt19937 rng(seed);
    const std::vector<uint8_t> qry = bwa_tests::random_query(rng, l2);

    const int last16 = INT16_MAX + 1 - l2;   // the longest window whose zone stayed within 16 bits
    std::vector<int> windows = {last16, last16 + 1};
    if (all_windows) windows.insert(windows.end(), {32513, 32767});
    std::vector<TestPair> pairs;
    for (const int len1 : windows) {
        for (const int back : {0, l2 / 2}) {
            const int end = len1 - 1 - back;
            pairs.push_back(bwa_tests::planted_pair(rng, qry, len1, {{end - l2, 3}, {end, 0}},
                                                    "len1 " + std::to_string(len1) + ", hit ends at "
                                                        + std::to_string(end) + ", second inside the zone"));
        }
        // The best hit alone, at the last row: the wrapped zone reported it as its own score2.
        pairs.push_back(bwa_tests::planted_pair(rng, qry, len1, {{len1 - 1, 0}},
                                                "len1 " + std::to_string(len1) + ", one hit at the last row"));
    }
    pairs.push_back(bwa_tests::planted_pair(rng, qry, 1000, {{700, 1}}, "short window"));
    pairs.push_back(bwa_tests::planted_pair(rng, qry, 32767, {{5000, 0}, {20000, 2}},
                                            "len1 32767, hits far from the end"));
    return pairs;
}

// Score the batch on the runtime tier's kswv (make_kswv, both phases) and compare every job with
// ksw_align2 at the same matrix, gaps and xtra, field by field. Require the zone to pass row 32767
// on at least `min_past` jobs.
void check_zone_batch(const std::vector<TestPair> &pairs, const bwa_tests::ScoringMatrix &mat,
                      const int8_t *mat25, int xtra, bool use16, int min_past) {
    const bwa_tests::PairDims dims = bwa_tests::max_pair_dims(pairs);
    const int32_t max_ref = dims.max_ref, max_qry = dims.max_qry;
    const std::vector<kswr_t> kern = bwa_tests::run_kswv_batch_runtime(pairs, mat, xtra, max_ref, max_qry,
                                                                       mat25, use16);
    REQUIRE(kern.size() == pairs.size());
    int bad = 0, zone_past = 0;
    for (size_t i = 0; i < pairs.size(); i++) {
        REQUIRE(kswv_window_fits((int64_t)pairs[i].ref.size(), (int)pairs[i].qry.size()));
        const kswr_t want = bwa_tests::run_scalar_ksw(pairs[i], mat, bwa_tests::DEFAULT_GAP_OPEN,
                                                      bwa_tests::DEFAULT_GAP_EXTEND, xtra);
        // The largest match score is 1 at every scoring here, so the zone's half-width is the score.
        zone_past += want.score > 0 && want.te + want.score > INT16_MAX;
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
    MESSAGE(what << ": " << bad << " of " << pairs.size() << " jobs differ from ksw_align2; the zone passes row "
                 << "32767 on " << zone_past);
    CHECK(bad == 0);
    CHECK(zone_past >= min_past);   // not vacuous: the 16-bit zone wrapped on these
}

}  // namespace

// A mate of more than 32,760 bases pads (16-bit quantum) to 32768 columns, which the kernels take as a
// negative int16_t ncol: no columns run and every job of its lane group loses its rescue. The batch
// puts such a job (on a 7-row window) first, so it shares the first lane group with short jobs on
// every tier, and scores on the kernels only the jobs kswv_window_fits admits, the part of
// mem_matesw_batch_pre's routing (kswv_rescue_admits) that bounds the padded mate (at -A 1 its
// score bound holds for every mate the kernels hold, and these windows are short).
TEST_CASE("kswv_window_fits keeps a mate that pads past 32767 columns off the kernels"
          * doctest::test_suite("unit/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    std::mt19937 rng(813);
    const std::vector<uint8_t> long_mate = bwa_tests::random_query(rng, 32761);
    const std::vector<uint8_t> mate = bwa_tests::random_query(rng, 100);
    std::vector<TestPair> pairs;
    {   // 7 rows holding the long mate's first 7 bases
        TestPair p;
        p.qry = long_mate;
        p.ref.assign(long_mate.begin(), long_mate.begin() + 7);
        p.tag = "7 rows, 32761-base mate";
        pairs.push_back(p);
    }
    for (int k = 0; k < 9; k++)
        pairs.push_back(bwa_tests::planted_pair(rng, mate, 600 + 50 * k, {{300 + 20 * k, k % 3}},
                                                "short window " + std::to_string(k)));
    REQUIRE(kswv_query_quantum16((int)long_mate.size()) == INT16_MAX + 1);

    const auto mat = bwa_tests::build_scoring_matrix(1, 4, 1);
    const int xtra = KSW_XSUBO | KSW_XSTART | bwa_tests::DEFAULT_MIN_SEED_LEN;   // 16-bit, as production
    std::vector<TestPair> batch;
    for (const auto &p : pairs)
        if (kswv_window_fits((int64_t)p.ref.size(), (int)p.qry.size())) batch.push_back(p);
    REQUIRE(batch.size() >= 9);
    const bwa_tests::PairDims dims = bwa_tests::max_pair_dims(batch);
    const int32_t max_ref = dims.max_ref, max_qry = dims.max_qry;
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

TEST_CASE("kswv equals ksw_align2 on windows near 32767 rows whose score2 zone passes row 32767"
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

TEST_CASE("kswv equals ksw_align2 on windows near 32767 rows whose score2 zone passes row 32767 (--meth freed-cell)"
          * doctest::test_suite("unit/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_freed_cell_kswv())) {
    const auto mat = bwa_tests::meth_scoring_matrix(MEM_METH_SCORING_GENOMIC, /*ot=*/true, 1, 4);
    check_zone_batch(zone_batch(100, 812, false), mat, mat.data(), bwa_tests::default_xtra_flags(1), false, 2);
}

#endif  // BWA_TESTS_HAVE_KSWV
