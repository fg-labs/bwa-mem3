// test/unit/test_kswv_i16_saturation.cpp
//
// Mate rescue keeps off the batched kernels every job whose 16-bit score can pass INT16_MAX.
//
// The 16-bit kswv kernels add with wraparound where ksw_align2's ksw_i16 saturates. On a job whose
// local score can pass 32767 (a mate of len2 bases under a largest match score qmax with len2 *
// qmax > 32767: 16,384 bases at -A 2, 6,554 at -A 5, 656 at -A 50) the kernel's diagonal term wraps
// negative, the cell falls back to its gap-state score and climbs again, so the kernel can report
// another best score or end row (often a later one, at up to 32767) where ksw_align2 reports 32767
// at the first row that reaches it, and the rescued mate gets another end, start and score2.
// mem_matesw_batch_pre used to batch such a job whenever its window was short (kswv_window_short);
// it now runs ksw_align2 on it, on a window of any length (kswv_i16_score_fits, part of
// kswv_rescue_admits).
//
// The cases below check the predicates at their boundaries, then score short windows with exact
// copies of mates either side of the bound at -A 50 (small enough for the unit budget) on the
// kernels at the runtime tier (make_kswv, both phases, symmetric scoring and a --meth freed-cell
// matrix): every job kswv_rescue_admits batches must equal ksw_align2 field for field. Not vacuous:
// it refuses some jobs, and ksw_align2 saturates on each. test/integration/test_kswv_i16_saturation.cpp
// does the same at -A 2, -A 5 and -A 7 (a score of exactly 32767).

#include <climits>
#include <cstdint>
#include <vector>

#include "doctest/doctest.h"

#include "kswv_runner.h"  // BWA_TESTS_HAVE_KSWV
#include "kswv_saturation.h"
#include "meth_scoring.h"
#include "scoring.h"

#include "bwamem.h"  // MEM_METH_SCORING_GENOMIC
#include "kswv.h"    // kswv_i16_score_fits, kswv_rescue_admits

TEST_CASE("kswv_i16_score_fits bounds the mate length by the largest match score"
          * doctest::test_suite("unit/kswv")) {
    CHECK(kswv_i16_score_fits(32752, 1));   // every mate kswv_window_fits holds, at -A 1
    CHECK(kswv_i16_score_fits(INT16_MAX, 1));
    CHECK(kswv_i16_score_fits(16383, 2));   // 32766
    CHECK_FALSE(kswv_i16_score_fits(16384, 2));
    CHECK(kswv_i16_score_fits(10922, 3));   // 32766
    CHECK_FALSE(kswv_i16_score_fits(10923, 3));
    CHECK(kswv_i16_score_fits(6553, 5));    // 32765
    CHECK_FALSE(kswv_i16_score_fits(6554, 5));
    CHECK(kswv_i16_score_fits(655, 50));    // 32750
    CHECK_FALSE(kswv_i16_score_fits(656, 50));
    // Exactly INT16_MAX fits: ksw_i16 saturates there and the kernels do not wrap.
    CHECK(kswv_i16_score_fits(4681, 7));    // 32767
    CHECK_FALSE(kswv_i16_score_fits(4682, 7));
    CHECK(kswv_i16_score_fits(1057, 31));   // 32767
    CHECK_FALSE(kswv_i16_score_fits(1058, 31));
    CHECK_FALSE(kswv_i16_score_fits(1000, 127));
    // The 8-bit jobs (len2 * qmax + shift <= 254) are far below it.
    CHECK(kswv_i16_score_fits(254, 1));

    // kswv_rescue_admits applies it to short windows too, which it used to batch whatever the score.
    CHECK(kswv_window_short(16400, 16368));
    CHECK(kswv_rescue_admits(16400, 16368, 2, 6, 1, 6, 1, false, false));
    CHECK_FALSE(kswv_rescue_admits(16384, 16384, 2, 6, 1, 6, 1, false, false));
    CHECK(kswv_rescue_admits(8000, 6553, 5, 6, 1, 6, 1, false, false));
    CHECK_FALSE(kswv_rescue_admits(8000, 6554, 5, 6, 1, 6, 1, false, false));
    CHECK_FALSE(kswv_rescue_admits(8000, 6554, 5, 6, 1, 6, 1, false, true));
    // Within 15 bases of the bound the mate's padded length passes it: a short window is batched, a
    // longer one is not (kswv_matches_ksw_align2 bounds the padded length; both give ksw_align2's
    // result). 16,370 * 2 = 32740, padded to 16,384: 32768.
    CHECK(kswv_i16_score_fits(16370, 2));
    CHECK(kswv_rescue_admits(16000, 16370, 2, 6, 1, 6, 1, false, false));
    CHECK_FALSE(kswv_rescue_admits(40000, 16370, 2, 6, 1, 6, 1, false, false));
    // The rest of the routing: a short window is batched narrowed, a longer one only un-narrowed, at
    // any insertion gap open (0 included since fg-labs/bwa-mem3#896), and the kernels' limits hold.
    CHECK(kswv_rescue_admits(1000, 151, 1, 0, 1, 6, 1, true, true));
    CHECK(kswv_rescue_admits(40000, 151, 1, 6, 1, 6, 1, true, false));
    CHECK(kswv_rescue_admits(40000, 151, 1, 0, 1, 6, 1, true, false));
    CHECK(kswv_rescue_admits(65535, 251, 1, 0, 1, 6, 1, false, false));
    CHECK_FALSE(kswv_rescue_admits(40000, 151, 1, 0, 1, 6, 1, true, true));
    CHECK_FALSE(kswv_rescue_admits(40000, 151, 1, 6, 1, 6, 1, true, true));
    CHECK_FALSE(kswv_rescue_admits(KSWV_MAX_LEN1 + 1, 151, 1, 6, 1, 6, 1, true, false));
    CHECK_FALSE(kswv_rescue_admits(7, 32753, 1, 6, 1, 6, 1, false, false));
}

TEST_CASE("kswv_rescue_admits checks selected-width gap bounds on short and long windows"
          * doctest::test_suite("unit/kswv")) {
    for (int rows : {1000, 40000}) {
        CAPTURE(rows);
        CHECK(kswv_rescue_admits(rows, 100, 1, 6, 249, 6, 249, true, false));
        CHECK_FALSE(kswv_rescue_admits(rows, 100, 1, 6, 250, 6, 1, true, false));
        CHECK_FALSE(kswv_rescue_admits(rows, 100, 1, 6, 1, 6, 250, true, false));
        CHECK_FALSE(kswv_rescue_admits(rows, 100, 1, INT_MAX, INT_MAX, 6, 1, true, false));
        CHECK_FALSE(kswv_rescue_admits(rows, 100, 1, 6, 1, INT_MAX, INT_MAX, true, false));
        CHECK(kswv_rescue_admits(rows, 300, 1, 6, 16381, 6, 16381, false, false));
        CHECK_FALSE(kswv_rescue_admits(rows, 300, 1, 7, 16381, 6, 1, false, false));
        CHECK_FALSE(kswv_rescue_admits(rows, 300, 1, 6, 1, 7, 16381, false, false));
        CHECK(kswv_rescue_admits(rows, 300, 1, 32766, 1, 32766, 1, false, false));
        CHECK_FALSE(kswv_rescue_admits(rows, 300, 1, 32767, 1, 6, 1, false, false));
        CHECK_FALSE(kswv_rescue_admits(rows, 300, 1, 6, 1, 32767, 1, false, false));
        CHECK_FALSE(kswv_rescue_admits(rows, 300, 1, INT_MAX, INT_MAX, 6, 1, false, false));
        CHECK_FALSE(kswv_rescue_admits(rows, 300, 1, 6, 1, INT_MAX, INT_MAX, false, false));
    }
    // A short narrowed window retains its shortcut only when the final width's costs fit.
    CHECK(kswv_rescue_admits(1000, 100, 3, 6, 250, 6, 250, false, true));
    CHECK_FALSE(kswv_rescue_admits(1000, 100, 1, 6, 250, 6, 250, true, true));
    CHECK_FALSE(kswv_rescue_admits(1000, 300, 1, 6, 20000, 6, 20000, false, true));
}

#if BWA_TESTS_HAVE_KSWV

// -A 50: 655 bases reach 32750 and 656 would reach 32800. The second 655-base mate is another random
// sequence at the bound, so three admitted jobs face three refused ones.
TEST_CASE("mate rescue batches no short-window job whose 16-bit score can pass INT16_MAX"
          * doctest::test_suite("unit/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    const int a = 50;
    bwa_tests::check_saturation_batch(bwa_tests::saturation_batch({600, 655, 656, 700, 655, 750}, 16384), a,
                                      bwa_tests::build_scoring_matrix(a, 4, 1), nullptr);
}

TEST_CASE("mate rescue batches no short-window job whose 16-bit score can pass INT16_MAX (--meth freed-cell)"
          * doctest::test_suite("unit/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_freed_cell_kswv())) {
    const int a = 50;
    const auto mat = bwa_tests::meth_scoring_matrix(MEM_METH_SCORING_GENOMIC, /*ot=*/true, a, 4);
    bwa_tests::check_saturation_batch(bwa_tests::saturation_batch({600, 655, 656, 700}, 16386), a, mat,
                                      mat.data());
}

#endif  // BWA_TESTS_HAVE_KSWV
