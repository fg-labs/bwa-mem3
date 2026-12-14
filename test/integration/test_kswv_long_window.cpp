// test/integration/test_kswv_long_window.cpp
//
// The batched mate-rescue kernels (kswv, 8- and 16-bit, at the runtime tier) on reference windows
// of more than 32767 rows, up to KSWV_MAX_LEN1 (fg-labs/bwa-mem3#810). Each job's result -- score,
// te, qe, score2, te2 and, from phase 1, tb and qb -- must equal scalar ksw_align2's, field for
// field, whatever the window length and wherever the hit ends in it.
//
// Two things used to break here. The kernels took a lane group's row count, its longest window,
// as an int16_t: a group whose longest window had 32768 to 65535 rows got a negative count, ran no
// rows, and every job in it came back with score 0, however short its own window. And the best
// row te is a 16-bit lane: read as signed, a hit ending on row 32768 or later came back negative.
// The cases below cover both: hits ending on either side of row 32768 up to the last row of the
// longest window, a second hit across that row from the primary (score2 / te2) and one inside the
// primary's exclusion zone, two equal hits (te must be the first), a long window sharing a lane
// group with short ones, a window just under 32768 rows whose exclusion zone runs past row 32767,
// and a final lane group that is partial on every tier (the job count is not a multiple of 8, the
// narrowest lane count). A second set does the same at an insertion gap open of 0 (-O x,0) on mates
// carrying insertions, and requires kswv_rescue_admits to batch every one of those jobs, the long
// windows included (fg-labs/bwa-mem3#896: an insertion gap open above 0 used to be required).
//
// Another case is a witness of where kswv and ksw_align2 part, which mem_matesw_batch_pre's routing
// keeps every window away from (kswv_i16_score_fits, on a window of any length, and on a long window
// also the padded-length bound in kswv_matches_ksw_align2): the 16-bit kernels add with wraparound
// where ksw_align2's ksw_i16 saturates, so a mate whose score can pass INT16_MAX gets a different
// result.
//
// The last three cases pin the selected-width gap-cost bound (kswv_gap_costs_fit): a byte
// open-plus-extend constant must fit 255, and a word gap state must stay at or above INT16_MIN
// (kswv_i16_gap_fits), or the kernels truncate or wrap where ksw_align2 does not. Two check it on
// long windows, inside kswv_matches_ksw_align2; the third on short windows (kswv_window_short, rows
// plus mate length within 32768), where kswv_rescue_admits applies it before the short-window
// shortcut (fg-labs/bwa-mem3#895). Each admitted job must equal ksw_align2, a refused one runs it,
// and raw kernel results at refused costs witness the divergence the routing avoids.
//
// An integration test: ksw_align2 scores every job, and windows of up to 65535 rows take about a
// second over the first case's configurations and three over the insertion-gap-open-0 case's, past
// the unit-test budget.
//
// Run through make_kswv as production runs it (both phases, the runtime tier: BWAMEM3_FORCE_TIER
// selects it), with symmetric scoring and with a --meth freed-cell matrix.

#include <algorithm>
#include <cstdint>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "doctest/doctest.h"

#include "ksw_runner.h"
#include "kswr_cmp.h"
#include "kswv_planted.h"
#include "kswv_runner.h"  // BWA_TESTS_HAVE_KSWV
#include "meth_scoring.h"
#include "matesw_u8.h"
#include "scoped_rescue_env.h"  // ScopedKswvRescueEnv
#include "scoring.h"
#include "seqpair.h"

#include "bwamem.h"  // MEM_METH_SCORING_GENOMIC
#include "kswv.h"    // KSWV_MAX_LEN1, kswv_i16_score_fits, kswv_matches_ksw_align2

#if BWA_TESTS_HAVE_KSWV

namespace {

using bwa_tests::TestPair;
using bwa_tests::draw;

// Reports, field by field, every job whose kernel result `got` differs from ksw_align2's `want`, and
// returns how many do.
int report_kswr_mismatches(const std::vector<TestPair> &pairs, const std::vector<kswr_t> &want,
                           const std::vector<kswr_t> &got) {
    REQUIRE(want.size() == pairs.size());
    REQUIRE(got.size() == pairs.size());
    int bad = 0;
    for (size_t i = 0; i < pairs.size(); i++) {
        if (bwa_tests::kswr_all_fields_eq(want[i], got[i])) continue;
        ++bad;
        CAPTURE(i);
        CAPTURE(pairs[i].tag);
        CAPTURE(pairs[i].ref.size());
        CHECK(want[i].score == got[i].score);
        CHECK(want[i].te == got[i].te);
        CHECK(want[i].qe == got[i].qe);
        CHECK(want[i].score2 == got[i].score2);
        CHECK(want[i].te2 == got[i].te2);
        CHECK(want[i].tb == got[i].tb);
        CHECK(want[i].qb == got[i].qb);
    }
    return bad;
}

// The jobs of one batch, in the order the kernel's lane groups take them. The first group holds a
// 40000-row window and short windows (the coupling 0.18.0 had: every lane of that group lost its
// hit); its size is the largest lane count of any tier (64), so the long window shares a group with
// short ones on every tier. The count is not a multiple of 8, the narrowest lane count, so the final
// group is partial on every tier.
std::vector<TestPair> long_window_batch(int l2, uint32_t seed) {
    std::mt19937 rng(seed);
    const std::vector<uint8_t> qry = bwa_tests::random_query(rng, l2);
    auto planted = [&](int len1, const std::vector<bwa_tests::PlantedHit> &hits, const std::string &tag) {
        return bwa_tests::planted_pair(rng, qry, len1, hits, tag);
    };

    std::vector<TestPair> pairs;
    pairs.push_back(planted(40000, {{35000, 0}}, "group: long window, hit at 35000"));
    for (int k = 1; k < 64; k++)
        pairs.push_back(planted(1000, {{500 + k, k % 3}}, "group: short window"));

    for (const int len1 : {32767, 32768, 40000, 65535})
        for (const int end : {100, 32766, 32767, 32768, 39999, 65534})
            if (end < len1 && end >= l2 - 1)
                pairs.push_back(planted(len1, {{end, 0}},
                                        "len1 " + std::to_string(len1) + ", hit ends at " + std::to_string(end)));
    // score2 / te2 across row 32768 from the primary, both ways.
    pairs.push_back(planted(40000, {{32000, 0}, {34000, 3}}, "primary 32000, second 34000"));
    pairs.push_back(planted(40000, {{1000, 3}, {38000, 0}}, "primary 38000, second 1000"));
    pairs.push_back(planted(65535, {{65534, 0}, {20000, 2}}, "primary 65534, second 20000"));
    // A second hit inside the primary's exclusion zone (te - val .. te + val, val = score / max match).
    pairs.push_back(planted(40000, {{33500 - l2, 3}, {33500, 0}}, "second inside the zone, past 32768"));
    // A window under the old limit whose zone runs past row 32767 (the old int16_t bounds wrapped).
    pairs.push_back(planted(32767, {{32700 - l2, 3}, {32700, 0}}, "len1 32767, zone past 32767"));
    // Two equal hits across row 32768: te is the first, the other is score2.
    pairs.push_back(planted(40000, {{30000, 0}, {36000, 0}}, "equal hits 30000 and 36000"));
    pairs.push_back(planted(65535, {{33000, 0}, {60000, 0}}, "equal hits 33000 and 60000"));
    // The final group: a few short windows after the long cases.
    for (int k = 0; k < 6; k++)
        pairs.push_back(planted(2000 + k, {{1500 + k, 1}}, "tail: short window"));
    REQUIRE(pairs.size() % 8 != 0);
    return pairs;
}

// Every field of every job, scored on the runtime tier's kswv (both phases), against ksw_align2 at
// the same matrix, gaps and xtra.
void check_long_batch(const std::vector<TestPair> &pairs, const bwa_tests::ScoringMatrix &mat,
                      const int8_t *mat25, int xtra, bool use16) {
    const bwa_tests::PairDims dims = bwa_tests::max_pair_dims(pairs);
    const int32_t max_ref = dims.max_ref, max_qry = dims.max_qry;
    const std::vector<kswr_t> got = bwa_tests::run_kswv_batch_runtime(pairs, mat, xtra, max_ref, max_qry,
                                                                      mat25, use16);
    std::vector<kswr_t> want;
    int long_hits = 0;
    for (const TestPair &p : pairs) {
        want.push_back(bwa_tests::run_scalar_ksw(p, mat, bwa_tests::DEFAULT_GAP_OPEN,
                                                 bwa_tests::DEFAULT_GAP_EXTEND, xtra));
        long_hits += want.back().te > INT16_MAX;
    }
    const int bad = report_kswr_mismatches(pairs, want, got);
    const std::string what = std::string(bwa_tests::kswv_batch_tier_name()) + (use16 ? " 16-bit" : " 8-bit")
                           + (mat25 ? " freed-cell" : "");
    MESSAGE(what << ": " << bad << " of " << pairs.size() << " jobs differ from ksw_align2");
    CHECK(bad == 0);
    CHECK(long_hits >= 10);   // not vacuous: many primaries end past row 32767
}

}  // namespace

TEST_CASE("kswv on windows of up to 65535 rows equals ksw_align2 field for field"
          * doctest::test_suite("integration/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    const bool freed = bwa_tests::runtime_tier_has_freed_cell_kswv();
    if (!freed) MESSAGE("tier has no freed-cell kswv kernel; the --meth configurations are skipped");
    // No KSW_XBYTE on the 16-bit legs: ksw_align2 scores the 251-base query in 16 bits as the kernel does.
    const int xtra16 = KSW_XSUBO | KSW_XSTART | bwa_tests::DEFAULT_MIN_SEED_LEN;
    // Both settings of the two-row sweep: its epilogue stores te for two rows at a time.
    for (const char *rowpair : {"1", "0"}) {
        bwa_tests::ScopedKswvRescueEnv env({{"BWA3_RESCUE_ROWPAIR", rowpair}});
        const std::string rowpair_setting = std::string("BWA3_RESCUE_ROWPAIR=") + rowpair;
        CAPTURE(rowpair_setting);
        {   // 8-bit, symmetric scoring
            const auto mat = bwa_tests::build_scoring_matrix(1, 4, 1);
            check_long_batch(long_window_batch(100, 810), mat, nullptr, bwa_tests::default_xtra_flags(1), false);
        }
        {   // 16-bit, symmetric scoring
            const auto mat = bwa_tests::build_scoring_matrix(1, 4, 1);
            check_long_batch(long_window_batch(251, 811), mat, nullptr, xtra16, true);
        }
        if (freed) {
            const auto mat = bwa_tests::meth_scoring_matrix(MEM_METH_SCORING_GENOMIC, /*ot=*/true, 1, 4);
            // 8-bit, --meth freed-cell matrix
            check_long_batch(long_window_batch(100, 812), mat, mat.data(), bwa_tests::default_xtra_flags(1), false);
            // 16-bit, --meth freed-cell matrix
            check_long_batch(long_window_batch(251, 813), mat, mat.data(), xtra16, true);
        }
    }
}

namespace {

// A copy of qry with a run of 2 to 9 query bases dropped every 12 to 20 bases (so the mate aligns to
// it with insertions, F runs along the query, many of them crossing a stripe boundary) and, after
// every third run, 1 to 3 extra reference bases (a deletion).
std::vector<uint8_t> insertion_copy(std::mt19937 &rng, const std::vector<uint8_t> &qry) {
    std::vector<uint8_t> copy;
    int runs = 0;
    for (size_t i = 0; i < qry.size();) {
        const int keep = draw(rng, 12, 20);
        for (int k = 0; k < keep && i < qry.size(); ++k) copy.push_back(qry[i++]);
        i += (size_t)draw(rng, 2, 9);
        if (++runs % 3 == 0)
            for (int k = draw(rng, 1, 3); k > 0; --k) copy.push_back((uint8_t)draw(rng, 0, 3));
    }
    return copy;
}

// A random reference of len1 bases with an insertion-bearing copy of qry (insertion_copy) ending on
// each row of `ends`; a copy listed twice in `same` is reused, so the two hits score the same.
TestPair insertion_pair(std::mt19937 &rng, const std::vector<uint8_t> &qry, int len1,
                        const std::vector<int> &ends, bool same, const std::string &tag) {
    TestPair p;
    p.qry = qry;
    p.ref.resize((size_t)len1);
    for (auto &b : p.ref) b = (uint8_t)draw(rng, 0, 3);
    std::vector<uint8_t> copy = insertion_copy(rng, qry);
    for (const int end : ends) {
        const int start = end - (int)copy.size() + 1;
        REQUIRE(start >= 0);
        REQUIRE(end < len1);
        std::copy(copy.begin(), copy.end(), p.ref.begin() + start);
        if (!same) copy = insertion_copy(rng, qry);
    }
    p.tag = tag;
    return p;
}

// As long_window_batch, with insertion-bearing hits: a 40000-row window sharing its lane group with
// 63 short ones, hits ending on either side of row 32768 up to row 65534, a second hit across that
// row from the primary, two equal hits, and a final group that is partial on every tier. Every base
// comes from draw, so the batch is the same with every standard library.
std::vector<TestPair> open0_long_window_batch(int l2, uint32_t seed) {
    std::mt19937 rng(seed);
    std::vector<uint8_t> qry((size_t)l2);
    for (auto &b : qry) b = (uint8_t)draw(rng, 0, 3);
    std::vector<TestPair> pairs;
    pairs.push_back(insertion_pair(rng, qry, 40000, {35000}, false, "group: long window, hit at 35000"));
    for (int k = 1; k < 64; k++)
        pairs.push_back(insertion_pair(rng, qry, 1000, {500 + k}, false, "group: short window"));
    for (const int len1 : {32768, 40000, 65535})
        for (const int end : {1000, 32766, 32768, 39999, 65534})
            if (end < len1)
                pairs.push_back(insertion_pair(rng, qry, len1, {end}, false,
                                               "len1 " + std::to_string(len1) + ", hit ends at " + std::to_string(end)));
    pairs.push_back(insertion_pair(rng, qry, 40000, {32000, 34000}, false, "hits 32000 and 34000"));
    pairs.push_back(insertion_pair(rng, qry, 65535, {20000, 65534}, false, "hits 20000 and 65534"));
    pairs.push_back(insertion_pair(rng, qry, 40000, {30000, 36000}, true, "equal hits 30000 and 36000"));
    for (int k = 0; k < 6; k++)
        pairs.push_back(insertion_pair(rng, qry, 2000 + k, {1500 + k}, false, "tail: short window"));
    REQUIRE(pairs.size() % 8 != 0);
    return pairs;
}

}  // namespace

// Long windows at an insertion gap open of 0 (-O x,0), fg-labs/bwa-mem3#896. kswv_rescue_admits must
// batch every job here, the long windows included, and every job's result on the runtime tier's
// kernels must equal ksw_align2's field for field, at 8 and 16 bits, with symmetric scoring and the
// --meth freed-cell matrix, with FScan and the two-row sweep on and off, at a gap scoring FScan
// refuses (-O 6,0 -E 1,1) and two it takes (equal open-plus-extend sums: -O 1,0 -E 1,2 and -O 0,0
// -E 1,1). Not vacuous: many primaries end past row 32767, and on many jobs ksw_align2 scores
// differently with an insertion gap open of 6, so their best paths carry insertions.
TEST_CASE("kswv on windows of up to 65535 rows equals ksw_align2 at an insertion gap open of 0"
          * doctest::test_suite("integration/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    struct Gaps { int od, ed, oi, ei; };
    const Gaps gaps[] = {{6, 1, 0, 1}, {1, 1, 0, 2}, {0, 1, 0, 1}};
    const bool freed = bwa_tests::runtime_tier_has_freed_cell_kswv();
    if (!freed) MESSAGE("tier has no freed-cell kswv kernel; the --meth configurations are skipped");
    int legs = 0, long_admitted = 0, long_hits = 0, insertion_paths = 0;
    for (const bool is_freed : {false, true}) {
        if (is_freed && !freed) continue;
        for (const int l2 : {100, 251}) {
            const auto mat = is_freed ? bwa_tests::meth_scoring_matrix(MEM_METH_SCORING_GENOMIC, /*ot=*/true, 1, 4)
                                      : bwa_tests::build_scoring_matrix(1, 4, 1);
            const int qmax = matesw_u8_qmax(mat.data()), shift = matesw_u8_shift(mat.data());
            const bool use8 = matesw_use_u8(l2, qmax, shift);
            REQUIRE(use8 == (l2 == 100));
            const int xtra = KSW_XSUBO | KSW_XSTART | (use8 ? KSW_XBYTE : 0) | bwa_tests::DEFAULT_MIN_SEED_LEN;
            const std::vector<TestPair> pairs = open0_long_window_batch(l2, 896 + (uint32_t)l2 + (is_freed ? 1 : 0));
            const bwa_tests::PairDims dims = bwa_tests::max_pair_dims(pairs);
            for (const Gaps &g : gaps) {
                CAPTURE(is_freed); CAPTURE(l2); CAPTURE(g.od); CAPTURE(g.ed); CAPTURE(g.oi); CAPTURE(g.ei);
                std::vector<kswr_t> want;
                for (size_t i = 0; i < pairs.size(); ++i) {
                    const TestPair &p = pairs[i];
                    // The routing: every job is batched, long windows included (fg-labs/bwa-mem3#896).
                    const bool admitted = kswv_rescue_admits((int64_t)p.ref.size(), l2, qmax,
                                                             g.oi, g.ei, g.od, g.ed, use8, false);
                    CHECK_MESSAGE(admitted, p.tag);
                    if (admitted && !kswv_window_short((int64_t)p.ref.size(), l2)) ++long_admitted;
                    want.push_back(bwa_tests::run_scalar_ksw_gaps(p, mat, g.od, g.ed, g.oi, g.ei, xtra));
                    REQUIRE(want.back().score > 0);
                    long_hits += want.back().te > INT16_MAX;
                    if (g.od == 6) {
                        const kswr_t opened = bwa_tests::run_scalar_ksw_gaps(p, mat, g.od, g.ed, 6, g.ei, xtra);
                        insertion_paths += opened.score != want.back().score;
                    }
                }
                for (const char *fscan : {"1", "0"})
                    for (const char *rowpair : {"1", "0"}) {
                        bwa_tests::ScopedKswvRescueEnv env({{"BWA3_RESCUE_FSCAN", fscan},
                                                            {"BWA3_RESCUE_ROWPAIR", rowpair}});
                        CAPTURE(fscan); CAPTURE(rowpair);
                        const std::vector<kswr_t> got = bwa_tests::run_kswv_batch_runtime(
                            pairs, mat, xtra, dims.max_ref, dims.max_qry, is_freed ? mat.data() : nullptr, !use8,
                            g.od, g.ed, g.oi, g.ei);
                        CHECK(report_kswr_mismatches(pairs, want, got) == 0);
                        ++legs;
                    }
            }
        }
    }
    MESSAGE(std::string(bwa_tests::kswv_batch_tier_name()) << ": " << legs << " batches, " << long_admitted
            << " long jobs admitted, " << long_hits << " primaries past row 32767, " << insertion_paths
            << " jobs whose score depends on the insertion open");
    CHECK(legs == (freed ? 2 : 1) * 2 * 3 * 4);
    CHECK(long_admitted >= (freed ? 2 : 1) * 2 * 3 * 15);
    CHECK(long_hits >= (freed ? 2 : 1) * 2 * 3 * 4);
    CHECK(insertion_paths >= (freed ? 2 : 1) * 2 * 20);
}


// A witness, not a contract: kswv's 16-bit kernels add with wraparound where ksw_align2's ksw_i16
// saturates, so once a local score can pass INT16_MAX the two report different results. Here -A 5
// with a 6600-base mate (an exact copy scores 33000) against a 6500-base one (32500, which neither
// saturates). kswv_i16_score_fits and kswv_matches_ksw_align2 are both false for the first, so
// mem_matesw_batch_pre sends such a job to ksw_align2 on a window of any length. If the saturating
// job stops differing, the kernels saturate as ksw_i16 does, and both bounds can go.
TEST_CASE("known defect: kswv's 16-bit kernels differ from ksw_align2 once a score saturates"
          * doctest::test_suite("integration/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    const int a = 5, open_ins = bwa_tests::DEFAULT_GAP_OPEN;
    const auto mat = bwa_tests::build_scoring_matrix(a, 4, 1);
    const int xtra = KSW_XSUBO | KSW_XSTART | (bwa_tests::DEFAULT_MIN_SEED_LEN * a);
    std::mt19937 rng(867);
    std::vector<TestPair> pairs;
    const std::vector<uint8_t> big = bwa_tests::random_query(rng, 6600), fits = bwa_tests::random_query(rng, 6500);
    pairs.push_back(bwa_tests::planted_pair(rng, big, 8000, {{7000, 0}}, "6600-base mate, exact copy"));
    pairs.push_back(bwa_tests::planted_pair(rng, fits, 8000, {{7000, 0}}, "6500-base mate, exact copy"));
    REQUIRE_FALSE(kswv_matches_ksw_align2((int)big.size(), a, open_ins, 1, 6, 1, false));
    REQUIRE(kswv_matches_ksw_align2((int)fits.size(), a, open_ins, 1, 6, 1, false));
    REQUIRE_FALSE(kswv_i16_score_fits((int)big.size(), a));
    REQUIRE(kswv_i16_score_fits((int)fits.size(), a));
    const std::vector<kswr_t> got = bwa_tests::run_kswv_batch_runtime(pairs, mat, xtra, 8000, 6600, nullptr,
                                                                      /*use16=*/true);
    REQUIRE(got.size() == pairs.size());
    const kswr_t want_big = bwa_tests::run_scalar_ksw(pairs[0], mat, bwa_tests::DEFAULT_GAP_OPEN,
                                                      bwa_tests::DEFAULT_GAP_EXTEND, xtra);
    const kswr_t want_fits = bwa_tests::run_scalar_ksw(pairs[1], mat, bwa_tests::DEFAULT_GAP_OPEN,
                                                       bwa_tests::DEFAULT_GAP_EXTEND, xtra);
    const std::string tier = bwa_tests::kswv_batch_tier_name();
    MESSAGE(tier << ": saturating job: ksw_align2 score " << want_big.score << " te " << want_big.te << ", kswv score " << got[0].score << " te " << got[0].te);
    CHECK(bwa_tests::kswr_all_fields_eq(want_fits, got[1]));   // below the bound they agree
    CHECK_MESSAGE(!bwa_tests::kswr_all_fields_eq(want_big, got[0]),
                  "kswv matched ksw_align2 on a saturating score: if the kernels now saturate as ksw_i16 "
                  "does, drop kswv_i16_score_fits and the score bound from kswv_matches_ksw_align2 and "
                  "invert this check");
}

TEST_CASE("long-window rescue routing equals ksw_align2 at the signed gap-state boundary"
          * doctest::test_suite("integration/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    struct Gaps { int od, ed, oi, ei; bool safe; };
    const Gaps gaps[] = {
        {6, 1, 6, 1, true},
        {7, 16380, 6, 1, true},       // deletion o + 2e = 32767
        {6, 16381, 6, 1, true},       // deletion o + 2e = 32768
        {7, 16381, 6, 1, false},      // deletion o + 2e = 32769
        {6, 1, 7, 16380, true},       // insertion o + 2e = 32767
        {6, 1, 6, 16381, true},       // insertion o + 2e = 32768
        {6, 1, 7, 16381, false},      // insertion o + 2e = 32769
        {6, 20000, 6, 1, false},
        {6, 1, 6, 20000, false},
        {6, 20000, 6, 20000, false},
        {7, 16380, 7, 16380, true},    // equal gaps also exercise FScan
        {6, 16381, 6, 16381, true},
        {7, 16381, 7, 16381, false},
        {32767, 1, 6, 1, false},      // open + extend does not fit its lane
        {6, 1, 32767, 1, false}
    };
    std::mt19937 rng(885);
    const auto mat = bwa_tests::build_scoring_matrix(1, 4, 1);
    const int xtra = KSW_XSUBO | KSW_XSTART | bwa_tests::DEFAULT_MIN_SEED_LEN;
    const auto query = bwa_tests::random_query(rng, 300);
    std::vector<TestPair> pairs;
    pairs.push_back(bwa_tests::planted_pair(rng, query, 40000, {{35000, 0}}, "long exact hit"));
    pairs.push_back(pairs.front());
    pairs.back().qry.assign(300, 4);  // no positive scalar cell: wrapping gaps manufacture a hit
    pairs.back().tag = "long no-hit window";
    REQUIRE(kswv_window_fits(40000, 300));
    REQUIRE_FALSE(kswv_window_short(40000, 300));
    int batched = 0, scalar = 0, witnesses = 0;
    for (const char *fscan : {"0", "1"}) {
        bwa_tests::ScopedKswvRescueEnv env({{"BWA3_RESCUE_FSCAN", fscan}});
        for (const auto &g : gaps) {
            CAPTURE(fscan);
            CAPTURE(g.od); CAPTURE(g.ed); CAPTURE(g.oi); CAPTURE(g.ei);
            const bool admitted = kswv_matches_ksw_align2(300, 1, g.oi, g.ei, g.od, g.ed, false);
            CHECK(admitted == g.safe);
            const auto raw = bwa_tests::run_kswv_batch_gaps(pairs, mat, g.od, g.ed, g.oi, g.ei,
                                                           xtra, /*use16=*/true);
            REQUIRE(raw.size() == pairs.size());
            for (size_t i = 0; i < pairs.size(); ++i) {
                const kswr_t want = bwa_tests::run_scalar_ksw_gaps(pairs[i], mat, g.od, g.ed,
                                                                  g.oi, g.ei, xtra);
                if (i == 0) REQUIRE(want.te > INT16_MAX);
                else REQUIRE(want.score == 0);
                const bool same = bwa_tests::kswr_all_fields_eq(raw[i], want);
                if (!g.safe && !same) {
                    ++witnesses;
                    if (i == 1) MESSAGE("raw gap-overflow witness: od=" << g.od << " ed=" << g.ed
                                         << " oi=" << g.oi << " ei=" << g.ei << " FScan=" << std::string(fscan)
                                         << " scalar score=" << want.score << " kernel score=" << raw[i].score);
                }
                const kswr_t got = admitted ? raw[i] : want;
                CHECK_MESSAGE(bwa_tests::kswr_all_fields_eq(got, want), pairs[i].tag);
            }
            if (admitted) ++batched; else ++scalar;
        }
    }
    CHECK(batched == 14);
    CHECK(scalar == 16);
    CHECK(witnesses > 0);
    MESSAGE(std::string(bwa_tests::kswv_batch_tier_name()) << ": " << batched << " safe kernel batches, "
            << scalar << " scalar batches, " << witnesses << " raw overflow witnesses");
}

TEST_CASE("long-window rescue routing uses gap constants at the final selected width"
          * doctest::test_suite("integration/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    std::mt19937 rng(919);
    const auto query = bwa_tests::random_query(rng, 100);
    std::vector<TestPair> pairs;
    pairs.push_back(bwa_tests::planted_pair(rng, query, 40000, {{35000, 0}}, "gapped job"));
    pairs.front().ref.insert(pairs.front().ref.begin() + 34950, 3, 0);
    pairs.push_back(bwa_tests::planted_pair(rng, query, 40000, {{35000, 3}}, "mismatched job"));
    struct Gaps { int od, ed, oi, ei; bool safe8; };
    const Gaps gaps[] = {
        {6, 1, 6, 1, true},
        {6, 249, 6, 1, true}, {6, 1, 6, 249, true},  // open + extend = 255
        {6, 249, 6, 249, true},
        {6, 250, 6, 1, false}, {6, 1, 6, 250, false},
        {6, 250, 6, 250, false}                       // open + extend = 256
    };
    int byte_batches = 0, word_batches = 0, scalar_batches = 0, witnesses = 0;
    for (int match : {1, 3}) {
        const auto mat = bwa_tests::build_scoring_matrix(match, 4, 1);
        const bool use8 = matesw_use_u8(100, match, 4);
        REQUIRE(use8 == (match == 1));  // the same mate switches to i16 when its score needs it
        const int xtra = KSW_XSUBO | KSW_XSTART | (use8 ? KSW_XBYTE : 0)
                       | (bwa_tests::DEFAULT_MIN_SEED_LEN * match);
        for (const char *fscan : {"0", "1"}) {
            bwa_tests::ScopedKswvRescueEnv env({{"BWA3_RESCUE_FSCAN", fscan}});
            for (const auto &g : gaps) {
                CAPTURE(match); CAPTURE(g.od); CAPTURE(g.ed); CAPTURE(g.oi); CAPTURE(g.ei);
                const bool admitted = kswv_matches_ksw_align2(100, match, g.oi, g.ei, g.od, g.ed, use8);
                CHECK(admitted == (!use8 || g.safe8));
                const auto raw = bwa_tests::run_kswv_batch_gaps(pairs, mat, g.od, g.ed, g.oi, g.ei,
                                                               xtra, /*use16=*/!use8);
                REQUIRE(raw.size() == pairs.size());
                for (size_t i = 0; i < pairs.size(); ++i) {
                    const auto want = bwa_tests::run_scalar_ksw_gaps(pairs[i], mat, g.od, g.ed, g.oi, g.ei, xtra);
                    REQUIRE(want.score > 0);
                    const bool same = bwa_tests::kswr_all_fields_eq(raw[i], want);
                    if (!same && !admitted) {
                        ++witnesses;
                        MESSAGE("raw byte-constant witness: scalar score=" << want.score
                                << " kernel score=" << raw[i].score);
                    }
                    const kswr_t got = admitted ? raw[i] : want;
                    CHECK_MESSAGE(bwa_tests::kswr_all_fields_eq(got, want), pairs[i].tag);
                }
                if (!admitted) ++scalar_batches;
                else if (use8) ++byte_batches;
                else ++word_batches;
            }
        }
    }
    CHECK(byte_batches == 8);
    CHECK(word_batches == 14);
    CHECK(scalar_batches == 6);
    // The reassociated NEON byte cell drops E -> E; x86's unfused cell may still match scalar
    // after a gap constant truncates. Admission stays portable, but only NEON owns this witness.
    if (bwa_tests::kswv_batch_tier() == BWAMEM3_TIER_NEON) CHECK(witnesses > 0);
    MESSAGE(std::string(bwa_tests::kswv_batch_tier_name()) << ": " << byte_batches << " byte batches, "
            << word_batches << " word batches, " << scalar_batches << " scalar batches, "
            << witnesses << " raw byte-constant witnesses");
}

TEST_CASE("short-window rescue admits only representable selected-width gap costs"
          * doctest::test_suite("integration/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    struct Gaps { int od, ed, oi, ei; bool byte_safe, word_safe; };
    const Gaps gaps[] = {
        {6, 1, 6, 1, true, true},
        {6, 249, 6, 1, true, true}, {6, 1, 6, 249, true, true},
        {6, 249, 6, 249, true, true},
        {6, 250, 6, 1, false, true}, {6, 1, 6, 250, false, true},
        {6, 250, 6, 250, false, true},
        {6, 16381, 6, 1, false, true}, {6, 1, 6, 16381, false, true},
        {6, 16381, 6, 16381, false, true}, // o + 2e == 32768 fits
        {7, 16381, 6, 1, false, false}, {6, 1, 7, 16381, false, false},
        {7, 16381, 7, 16381, false, false},
        {32766, 1, 6, 1, false, true}, {6, 1, 32766, 1, false, true},
        {32767, 1, 6, 1, false, false}, {6, 1, 32767, 1, false, false},
        {6, 20000, 6, 1, false, false}, {6, 1, 6, 20000, false, false}
    };
    // Counted from what the route returns, not from the table: a batch counts as admitted only if
    // kswv_rescue_admits takes every job and the kernel matches ksw_align2 on each, as refused only
    // if it refuses every job.
    int legs = 0, admitted_batches = 0, refused_batches = 0, byte_witnesses = 0, word_witnesses = 0;
    for (bool freed : {false, true}) {
        if (freed && !bwa_tests::runtime_tier_has_freed_cell_kswv()) continue;
        ++legs;
        for (const auto config : {std::pair<int, int>{100, 1}, {100, 3}, {300, 1}}) {
            const int len = config.first, match = config.second;
            const auto mat = freed
                ? bwa_tests::meth_scoring_matrix(MEM_METH_SCORING_GENOMIC, true, match, 4)
                : bwa_tests::build_scoring_matrix(match, 4, 1);
            const int qmax = matesw_u8_qmax(mat.data()), shift = matesw_u8_shift(mat.data());
            const bool use8 = matesw_use_u8(len, qmax, shift);
            REQUIRE(use8 == (len == 100 && match == 1));
            const int xtra = KSW_XSUBO | KSW_XSTART | (use8 ? KSW_XBYTE : 0)
                           | (bwa_tests::DEFAULT_MIN_SEED_LEN * match);
            std::mt19937 rng(919);
            const auto query = bwa_tests::random_query(rng, len);
            std::vector<TestPair> pairs;
            // 35 jobs, 34 with a hit: both phases have partial groups, and admitted AVX-512
            // calls stay above the factory's small-call AVX2 cutoff (32 byte / 16 word jobs).
            for (int k = 0; k < 35; ++k) {
                pairs.push_back(bwa_tests::planted_pair(rng, query, 1000, {{600, k % 3}},
                                                       "short job " + std::to_string(k)));
                if (k % 4 == 0) pairs.back().ref.insert(pairs.back().ref.begin() + 550, 3, 0);
                if (k % 4 == 1) pairs.back().qry.insert(pairs.back().qry.begin() + 50, 3, 1);
                pairs.back().qry.resize(len);
            }
            pairs.back().qry.assign(len, 4); // no positive scalar score; wrapped gaps can invent one
            REQUIRE(pairs.size() % 8 != 0);
            REQUIRE((pairs.size() - 1) % 8 != 0);
            for (const char *fscan : {"0", "1"}) {
                bwa_tests::ScopedKswvRescueEnv env({{"BWA3_RESCUE_FSCAN", fscan}});
                for (const auto &g : gaps) {
                    CAPTURE(freed); CAPTURE(len); CAPTURE(match); CAPTURE(fscan);
                    CAPTURE(g.od); CAPTURE(g.ed); CAPTURE(g.oi); CAPTURE(g.ei);
                    const bool safe = use8 ? g.byte_safe : g.word_safe;
                    const auto raw = bwa_tests::run_kswv_batch_runtime(pairs, mat, xtra, 1004, len + 16,
                                                                        freed ? mat.data() : nullptr, !use8,
                                                                        g.od, g.ed, g.oi, g.ei);
                    REQUIRE(raw.size() == pairs.size());
                    size_t n_admitted = 0, n_matched = 0;
                    for (size_t i = 0; i < pairs.size(); ++i) {
                        const auto &p = pairs[i];
                        REQUIRE(kswv_window_short((int64_t)p.ref.size(), (int)p.qry.size()));
                        const bool admitted = kswv_rescue_admits((int64_t)p.ref.size(), (int)p.qry.size(),
                                                                qmax, g.oi, g.ei, g.od, g.ed, use8, false);
                        CHECK(admitted == safe);
                        if (admitted) ++n_admitted;
                        const auto want = bwa_tests::run_scalar_ksw_gaps(p, mat, g.od, g.ed, g.oi, g.ei, xtra);
                        if (i == pairs.size() - 1) REQUIRE(want.score == 0);
                        else REQUIRE(want.score >= bwa_tests::DEFAULT_MIN_SEED_LEN * match);
                        const bool same = bwa_tests::kswr_all_fields_eq(raw[i], want);
                        if (!safe && !same) {
                            if (use8) ++byte_witnesses; else ++word_witnesses;
                        }
                        // Assert the route independently; never replace a refused raw result with its oracle.
                        if (admitted) {
                            CHECK_MESSAGE(same, p.tag);
                            if (same) ++n_matched;
                        }
                    }
                    if (n_admitted == pairs.size() && n_matched == pairs.size()) ++admitted_batches;
                    else if (n_admitted == 0) ++refused_batches;
                }
            }
        }
    }
    // Per leg (symmetric, and freed-cell where the tier has it) and FScan setting: the byte
    // configuration admits the 4 byte-safe rows and refuses 15; each of the two word configurations
    // admits the 12 word-safe rows and refuses 7.
    CHECK(legs == (bwa_tests::runtime_tier_has_freed_cell_kswv() ? 2 : 1));
    CHECK(admitted_batches == legs * 2 * (4 + 2 * 12));
    CHECK(refused_batches == legs * 2 * (15 + 2 * 7));
    // Every tier's 16-bit kernels (NEON, AVX2, AVX-512BW, FScan or not) subtract gap costs with
    // wrapping vsubq_s16 / _mm256_sub_epi16 / _mm512_sub_epi16 where ksw_i16 saturates, so the
    // no-hit job's gap state wraps positive at the word-unsafe rows on each.
    CHECK(word_witnesses > 0);
    // The reassociated NEON byte cell drops E -> E; x86's unfused byte cell can still match
    // ksw_u8 after a constant truncates (both truncate it the same way), so only NEON owns this
    // witness, as in the long-window byte case above.
    if (bwa_tests::kswv_batch_tier() == BWAMEM3_TIER_NEON) CHECK(byte_witnesses > 0);
    MESSAGE(std::string(bwa_tests::kswv_batch_tier_name()) << ": " << admitted_batches
            << " safe short batches, " << refused_batches << " refused short batches, "
            << byte_witnesses << " raw byte witnesses, " << word_witnesses << " raw word witnesses");
}

#endif  // BWA_TESTS_HAVE_KSWV
