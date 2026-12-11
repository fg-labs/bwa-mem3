// test/framework/kswv_saturation.h
//
// Rescue jobs on either side of the 16-bit score bound (kswv_i16_score_fits), for
// test/unit/test_kswv_i16_saturation.cpp and test/integration/test_kswv_i16_saturation.cpp: short
// windows holding an exact copy of the mate, scored on the runtime tier's 16-bit kernels and
// compared with ksw_align2 for each job mem_matesw_batch_pre's routing (kswv_rescue_admits) batches.

#ifndef BWA_TESTS_KSWV_SATURATION_H
#define BWA_TESTS_KSWV_SATURATION_H

#include <algorithm>
#include <cstdint>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"

#include "ksw_runner.h"
#include "kswr_cmp.h"
#include "kswv_planted.h"
#include "kswv_runner.h"  // BWA_TESTS_HAVE_KSWV
#include "scoring.h"
#include "seqpair.h"

#include "kswv.h"  // kswv_rescue_admits, kswv_window_short

#if BWA_TESTS_HAVE_KSWV

namespace bwa_tests {

// Short windows (len1 - 1 + len2 <= INT16_MAX) of up to 200 rows more than the mate, each holding an
// exact copy of its mate ending up to 50 rows before the last row, for mates of the given lengths. A
// mate of 16,384 bases leaves a short window no room around it (len1 <= 16384).
inline std::vector<TestPair> saturation_batch(const std::vector<int> &mates, uint32_t seed) {
    std::mt19937 rng(seed);
    std::vector<TestPair> pairs;
    for (const int l2 : mates) {
        const int len1 = std::min(l2 + 200, INT16_MAX + 1 - l2);
        REQUIRE(len1 >= l2);
        REQUIRE(kswv_window_short(len1, l2));
        const int end = len1 - 1 - std::min(50, len1 - l2);
        pairs.push_back(planted_pair(rng, random_query(rng, l2), len1, {{end, 0}},
                                     std::to_string(l2) + "-base mate, exact copy"));
    }
    return pairs;
}

// Score every job on the 16-bit kernels (as production scores these mates) at a matrix whose largest
// entry is the match score a, and compare with ksw_align2. Jobs kswv_rescue_admits batches must agree
// field for field. Not vacuous: it must refuse at least one job, and ksw_align2 must saturate (score
// 32767) on every job it refuses, so the refused jobs are ones whose score really passes 16 bits.
// Whether the kernel differs on them is reported, not checked: that is a property of the kernels,
// which the "known defect" witness in test/integration/test_kswv_long_window.cpp tracks, and it
// depends on the match score (at one that divides 32767, such as 7, an exact copy reaches 32767
// exactly and the wrapped kernel reports it at the same row).
inline void check_saturation_batch(const std::vector<TestPair> &pairs, int a, const ScoringMatrix &mat,
                                   const int8_t *mat25) {
    const PairDims dims = max_pair_dims(pairs);
    const int32_t max_ref = dims.max_ref, max_qry = dims.max_qry;
    const int xtra = KSW_XSUBO | KSW_XSTART | (DEFAULT_MIN_SEED_LEN * a);   // no KSW_XBYTE: 16-bit
    const std::vector<kswr_t> kern = run_kswv_batch_runtime(pairs, mat, xtra, max_ref + 1, max_qry + 16, mat25,
                                                            /*use16=*/true);
    REQUIRE(kern.size() == pairs.size());
    // The routing's qmax is the matrix's largest entry (matesw_u8_qmax_for); the bound and the job
    // lengths above assume it is the match score.
    const int qmax = *std::max_element(mat.begin(), mat.end());
    REQUIRE(qmax == a);
    int admitted = 0, bad = 0, refused = 0, refused_differ = 0;
    for (size_t i = 0; i < pairs.size(); i++) {
        const kswr_t want = run_scalar_ksw(pairs[i], mat, DEFAULT_GAP_OPEN, DEFAULT_GAP_EXTEND, xtra);
        const kswr_t &got = kern[i];
        const bool same = kswr_all_fields_eq(want, got);
        if (!kswv_rescue_admits((int64_t)pairs[i].ref.size(), (int)pairs[i].qry.size(), qmax, DEFAULT_GAP_OPEN,
                                DEFAULT_GAP_EXTEND, DEFAULT_GAP_OPEN, DEFAULT_GAP_EXTEND, false, false)) {
            ++refused;
            refused_differ += !same;
            CAPTURE(pairs[i].tag);
            CHECK(want.score == INT16_MAX);
            continue;
        }
        ++admitted;
        if (same) continue;
        ++bad;
        CAPTURE(pairs[i].tag);
        CHECK(want.score == got.score);
        CHECK(want.te == got.te);
        CHECK(want.qe == got.qe);
        CHECK(want.score2 == got.score2);
        CHECK(want.te2 == got.te2);
        CHECK(want.tb == got.tb);
        CHECK(want.qb == got.qb);
    }
    const std::string what = std::string(kswv_batch_tier_name()) + " 16-bit -A " + std::to_string(a)
                           + (mat25 ? " freed-cell" : "");
    MESSAGE(what << ": " << bad << " of " << admitted << " admitted jobs differ from ksw_align2; "
                 << refused_differ << " of " << refused << " refused jobs differ");
    CHECK(bad == 0);
    CHECK(admitted > 0);
    CHECK(refused > 0);
}

} // namespace bwa_tests

#endif  // BWA_TESTS_HAVE_KSWV

#endif
