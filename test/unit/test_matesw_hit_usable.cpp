// test/unit/test_matesw_hit_usable.cpp — the gate that turns a mate-rescue
// Smith-Waterman result into a region (matesw_hit_usable, src/bwamem.h).
//
// At -k 0 the gate used to be `score >= min_seed_len && qb >= 0 && qe < l_ms`,
// which an empty hit passes: rescuing an all-N mate gives score 0 with the
// start computed at qb = tb = 0 and the end at qe = te = -1. The region built
// from it has rb == re, and mem_reg2aln aborted when bwa_gen_cigar4 returned no
// CIGAR for it. The -k parser now refuses values below 1; the gate also refuses
// an empty hit on its own, and for every min_seed_len >= 1 decides exactly as
// before.

#include "doctest/doctest.h"
#include "bwamem.h"

namespace {

kswr_t hit(int score, int qb, int qe, int tb, int te)
{
    kswr_t a = {};
    a.score = score;
    a.qb = qb;
    a.qe = qe;
    a.tb = tb;
    a.te = te;
    a.score2 = -1;
    a.te2 = -1;
    return a;
}

} // namespace

TEST_CASE("matesw_hit_usable: an empty score-0 hit is refused at min_seed_len 0"
          * doctest::test_suite("unit/pair")) {
    // The rescue result of an all-N mate at -k 0 (see the header comment).
    CHECK_FALSE(matesw_hit_usable(hit(0, 0, -1, 0, -1), 0, 100));
}

TEST_CASE("matesw_hit_usable: for min_seed_len >= 1 it decides as the old gate did"
          * doctest::test_suite("unit/pair")) {
    const int l_ms = 100;
    for (int k : {1, 2, 19, 50}) {
        for (int score : {-1, 0, 1, k - 1, k, k + 1, 200}) {
            for (int qb : {-1, 0, 30}) {
                for (int qe : {-1, 0, 60, l_ms - 1, l_ms}) {
                    const kswr_t a = hit(score, qb, qe, qb, qe);
                    const bool old_gate = a.score >= k && a.qb >= 0 && a.qe < l_ms;
                    CAPTURE(k);
                    CAPTURE(score);
                    CAPTURE(qb);
                    CAPTURE(qe);
                    CHECK(matesw_hit_usable(a, k, l_ms) == old_gate);
                }
            }
        }
    }
}

TEST_CASE("matesw_hit_usable: a hit is refused when its start is unknown or its end is past the read"
          * doctest::test_suite("unit/pair")) {
    CHECK(matesw_hit_usable(hit(40, 0, 39, 10, 49), 19, 40));
    CHECK_FALSE(matesw_hit_usable(hit(40, -1, 39, -1, 49), 19, 40));   // no start (below the KSW_XSTART threshold)
    CHECK_FALSE(matesw_hit_usable(hit(40, 0, 40, 10, 50), 19, 40));    // qe runs past the read
    CHECK_FALSE(matesw_hit_usable(hit(18, 0, 17, 10, 27), 19, 40));    // below min_seed_len
}
