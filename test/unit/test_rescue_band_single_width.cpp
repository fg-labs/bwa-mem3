/* RescueBandBatch::plan_full (src/rescue_band.h, aarch64 one-band routing): a FULL window is admitted
 * as one band only while it is at most RB_FULL_MAX_ROWS rows tall (the height one-band routing is
 * measured and gated at; a taller window the aligner enqueues runs kswv) and the band fits the NEON
 * query-end encoding (RB_QE_MAX_W diagonals; a wider band would wrap the qe scan's chunk byte and
 * return a wrong query end). Pruned windows are capped far below both (WCAP rows, QCAP query bases).
 * In the aligner only a FULL window of a very large insert-size bound reaches RB_FULL_MAX_ROWS, and
 * only one of more than about 65,000 rows (kswv_window_fits admits up to KSWV_MAX_LEN1) reaches
 * RB_QE_MAX_W, which RB_FULL_MAX_ROWS declines first; the query-end case below is a direct call.
 * Elsewhere (no RB_SINGLE) a skip. */
#include <cstdint>
#include <vector>

#include "doctest/doctest.h"
#include "kswv_quantum.h"
#include "rescue_band.h"

namespace {
#if RB_SINGLE
/* plan_full on an all-A window of len1 rows against an all-A mate of len2 bases. */
bool admits(int len1, int len2)
{
    const int minsc = 30;
    const rescue_prune_params pp = rescue_prune_params::defaults(minsc);
    REQUIRE(pp.valid);
    RescueBandBatch b;
    b.set_scoring(rb_scoring());
    b.set_single(true);
    const std::vector<uint8_t> t((size_t)len1, 0), q((size_t)len2, 0);
    const bool admitted = b.plan_full(pp, len1, len2, t.data(), q.data());
    b.commit(0);
    b.reset();
    return admitted;
}
#endif
}   // namespace

TEST_CASE("RescueBandBatch::plan_full declines a FULL window taller than RB_FULL_MAX_ROWS"
          * doctest::test_suite("unit/rescue_band"))
{
    CHECK(RB_FULL_MAX_ROWS == INT16_MAX - 254);
#if RB_SINGLE
    if (!rescue_band_pass0_on()) {
        MESSAGE("SKIP: pass-0 banding is off in this run (BWA3_RESCUE_BAND=0 or BWA3_RESCUE_BAND_COST=0)");
        return;
    }
    /* A 151-base mate's band fits the query-end encoding at every height here, so the row bound
     * alone decides. */
    const int len2 = 151;
    REQUIRE((long)INT16_MAX + 1 + kswv_query_quantum8(len2) - 1 + 1000 <= RB_QE_MAX_W);
    for (const int len1 : {RB_FULL_MAX_ROWS - 1, (int)RB_FULL_MAX_ROWS, RB_FULL_MAX_ROWS + 1, INT16_MAX,
                           INT16_MAX + 1, INT16_MAX + 1000}) {
        CAPTURE(len1);
        CHECK(admits(len1, len2) == (len1 <= RB_FULL_MAX_ROWS));
    }
#else
    MESSAGE("plan_full exists on aarch64 only (RB_SINGLE); nothing to check here");
#endif
}

TEST_CASE("RescueBandBatch::plan_full declines a band past the NEON query-end encoding"
          * doctest::test_suite("unit/rescue_band"))
{
    CHECK(RB_QE_MAX_W == 255 * 256);
#if RB_SINGLE
    /* The boundary exists only while pass-0 banding runs: under BWA3_RESCUE_BAND_COST=0 plan_full
     * declines every window, and under BWA3_RESCUE_BAND=0 the aligner never calls it
     * (band_parents), though a direct call with set_single(true) would still admit one. */
    if (!rescue_band_pass0_on()) {
        MESSAGE("SKIP: pass-0 banding is off in this run (BWA3_RESCUE_BAND=0 or BWA3_RESCUE_BAND_COST=0)");
        return;
    }
    /* A mate long enough that the query-end encoding binds below RB_FULL_MAX_ROWS rows. */
    const int len2 = 40000, quanta = kswv_query_quantum8(len2);
    const int fit = RB_QE_MAX_W - quanta + 1;   // len1 + quanta - 1 == RB_QE_MAX_W
    REQUIRE(fit + 1000 < RB_FULL_MAX_ROWS);
    for (const int len1 : {fit - 1, fit, fit + 1, fit + 1000}) {
        CAPTURE(len1);
        CHECK(admits(len1, len2) == (len1 <= fit));
    }
#else
    MESSAGE("plan_full exists on aarch64 only (RB_SINGLE); nothing to check here");
#endif
}
