// test/integration/test_kswv_i16_saturation.cpp
//
// test/unit/test_kswv_i16_saturation.cpp at the match scores where the bound needs long mates: -A 5
// (6,553 bases reach 32765, 6,554 would pass 32767), -A 2 (16,383 bases reach 32766, 16,384 reach
// 32768, on a window of 16,384 rows, the longest a 16,384-base mate's short window can be) and -A 7,
// whose bound is exactly INT16_MAX (4,681 bases reach 32767, which the kernels hold without
// wrapping). Each job mem_matesw_batch_pre's routing (kswv_rescue_admits) batches must equal
// ksw_align2 field for field on the runtime tier's 16-bit kernels; it refuses some jobs, and
// ksw_align2 saturates on each.
//
// An integration test: ksw_align2 and the kernels score windows of up to 16,384 rows against mates
// of up to 16,384 bases, past the unit-test budget. Each match score is its own case, to keep each
// within the integration budget.

#include <vector>

#include "doctest/doctest.h"

#include "kswv_runner.h"  // BWA_TESTS_HAVE_KSWV
#include "kswv_saturation.h"
#include "meth_scoring.h"
#include "scoring.h"

#include "bwamem.h"  // MEM_METH_SCORING_GENOMIC

#if BWA_TESTS_HAVE_KSWV

TEST_CASE("mate rescue batches no short-window job whose 16-bit score can pass INT16_MAX (-A 5)"
          * doctest::test_suite("integration/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    const int a = 5;
    bwa_tests::check_saturation_batch(bwa_tests::saturation_batch({6000, 6553, 6554, 6600}, 16384), a,
                                      bwa_tests::build_scoring_matrix(a, 4, 1), nullptr);
    if (bwa_tests::runtime_tier_has_freed_cell_kswv()) {
        const auto mat = bwa_tests::meth_scoring_matrix(MEM_METH_SCORING_GENOMIC, /*ot=*/true, a, 4);
        bwa_tests::check_saturation_batch(bwa_tests::saturation_batch({6553, 6554}, 16386), a, mat, mat.data());
    }
}

TEST_CASE("mate rescue batches no short-window job whose 16-bit score can pass INT16_MAX (-A 2)"
          * doctest::test_suite("integration/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    const int a = 2;
    bwa_tests::check_saturation_batch(bwa_tests::saturation_batch({16383, 16384}, 16385), a,
                                      bwa_tests::build_scoring_matrix(a, 4, 1), nullptr);
}

// -A 7 divides 32767: two 4,681-base exact copies score exactly INT16_MAX and are batched, so every
// tier's kernels must give ksw_align2's result at the bound itself; the 4,682-base copy is refused.
TEST_CASE("mate rescue batches a short-window job whose 16-bit score is exactly INT16_MAX (-A 7)"
          * doctest::test_suite("integration/kswv")
          * doctest::skip(!bwa_tests::runtime_tier_has_batched_kswv())) {
    const int a = 7;
    bwa_tests::check_saturation_batch(bwa_tests::saturation_batch({4681, 4681, 4682}, 16387), a,
                                      bwa_tests::build_scoring_matrix(a, 4, 1), nullptr);
}

#endif  // BWA_TESTS_HAVE_KSWV
