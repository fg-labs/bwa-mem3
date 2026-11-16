// test/unit/test_bandedswa_exact_stop.cpp
//
// The exact lane stop of the 8-bit lane-compaction drivers (bsw_exact_stop_enabled; see
// bsw8_exact_stop_neon in src/bandedSWA_compact.inc). A lane stops once no later row can change
// any of its six result fields (score, tle, qle, gscore, gtle, max_off), so every pair must return
// exactly what the plain wrapper (which runs every row) and the pair scored alone return.
//
// The batches are built where the stop fires and where its bound is tight: alignments that reach
// the query end and are followed by long target tails (pure deletions, which z-drop never ends),
// with mismatches just before the end, large h0 seeds (the column -1 seed and the seed row stay
// positive for many rows), short queries against long targets, a query end tied with the best
// score, and a gscore below the best local score. The driver's counter must show stopped lanes.

#include <cstdint>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"
#include "bandedSWA.h"
#include "bsw_compact.h"   // bsw_exact_stop_enabled
#include "bsw_batch.h"

#if HAVE_BSW_VECTOR_8_16 && defined(__aarch64__)

namespace {

using bwa_tests::ExtPair;
using bwa_tests::ExtResult;
using bwa_tests::ExtScoring;

ExtScoring scoring(int a, int b, int o_del, int e_del, int o_ins, int e_ins, int zdrop, int end_bonus)
{
    ExtScoring sc;
    sc.a = a; sc.b = b; sc.o_del = o_del; sc.e_del = e_del; sc.o_ins = o_ins; sc.e_ins = e_ins;
    sc.zdrop = zdrop; sc.pen_clip = end_bonus;
    sc.fill_mat();
    return sc;
}

std::unique_ptr<IBandedPairWiseSW> make(const ExtScoring &sc, int groups)
{
    std::unique_ptr<IBandedPairWiseSW> k(new BandedPairWiseSW(sc.o_del, sc.e_del, sc.o_ins, sc.e_ins, sc.zdrop,
                                                              sc.pen_clip, sc.mat, (int8_t) sc.a, (int8_t) sc.b, 1));
    k->set_lane_compaction(groups, 0);
    return k;
}

std::string show(const ExtResult &o)
{
    return std::to_string(o.score) + "/" + std::to_string(o.tle) + "/" + std::to_string(o.qle) + "/" +
           std::to_string(o.gscore) + "/" + std::to_string(o.gtle) + "/" + std::to_string(o.max_off);
}

/// A query that matches the target's first `len` bases, with `mm` mismatches in its last `tail_mm`
/// bases; the target runs `extra` bases past the query (a deletion tail), with an optional copy of
/// the query's end shifted right by `shift` (a competing alignment the bound must allow for).
ExtPair tail_pair(std::mt19937_64 &rng, int len, int extra, int h0, int mm, int tail_mm, int shift)
{
    ExtPair p;
    p.target.resize(len + extra);
    for (auto &c : p.target) c = (uint8_t) (rng() % 4);
    p.query.assign(p.target.begin(), p.target.begin() + len);
    if (tail_mm > len) tail_mm = len;
    for (int k = 0; k < mm && tail_mm > 0; k++) {
        const int c = len - 1 - (int) (rng() % tail_mm);
        p.query[c] = (uint8_t) ((p.query[c] + 1 + rng() % 3) % 4);
    }
    if (shift > 0 && len >= 12 && shift + 12 < extra)   // the query's last 12 bases again, `shift` rows down
        for (int k = 0; k < 12; k++) p.target[len + shift + k] = p.query[len - 12 + k];
    p.h0 = h0;
    return p;
}

std::vector<ExtPair> tail_batch(std::mt19937_64 &rng, int n)
{
    std::vector<ExtPair> v;
    for (int q = 0; q < n; q++) {
        const int len = 6 + (int) (rng() % 140);
        const int extra = (int) (rng() % 4) == 0 ? (int) (rng() % 8) : 20 + (int) (rng() % 200);
        const int h0 = (int) (rng() % 3) == 0 ? 60 + (int) (rng() % 90) : 1 + (int) (rng() % 60);
        const int mm = (int) (rng() % 4);
        const int tail_mm = 1 + (int) (rng() % 12);
        const int shift = (int) (rng() % 3) == 0 ? (int) (rng() % 30) : 0;
        v.push_back(tail_pair(rng, len, extra, h0, mm, tail_mm, shift));
    }
    return v;
}

}  // namespace

TEST_CASE("exact lane stop: every field equals the plain wrapper and the pair alone, and lanes stop"
          * doctest::test_suite("unit/bsw")) {
    REQUIRE(bsw_exact_stop_enabled());
    std::mt19937_64 rng(0xE2E2C0DEull);
    const std::vector<ExtScoring> scs = {
        scoring(1, 4, 6, 1, 6, 1, 100, 5),
        scoring(1, 4, 6, 1, 6, 1, 0, 5),      // no z-drop: only the stop or the target end ends a lane
        scoring(2, 3, 5, 2, 4, 1, 50, 0),
        scoring(3, 2, 1, 1, 2, 1, 30, 20),    // cheap gaps: the bound stays loose longer
        scoring(1, 1, 0, 1, 0, 1, 100, 5),    // zero gap opens
    };
    uint64_t stops = 0;
    long checked = 0;
    int bad = 0;
    for (const ExtScoring &sc : scs) {
        for (int w : {31, 50, 100}) {
            for (int groups : {2, 8}) {
                const std::vector<ExtPair> batch = tail_batch(rng, 16 * groups * 3 + 7);
                std::vector<const ExtPair *> ptrs;
                for (const ExtPair &p : batch) ptrs.push_back(&p);
                const auto cmp = make(sc, groups), plain = make(sc, 0);
                const std::vector<ExtResult> got = bwa_tests::score_bsw_batch(*cmp, ptrs, 8, w);
                const std::vector<ExtResult> ref = bwa_tests::score_bsw_batch(*plain, ptrs, 8, w);
                stops += cmp->lane_compaction_counts().xstops;
                for (size_t q = 0; q < batch.size(); q++) {
                    const ExtResult alone = bwa_tests::score_bsw_batch(*plain, {ptrs[q]}, 8, w)[0];
                    ++checked;
                    if (got[q] == ref[q] && got[q] == alone) continue;
                    if (bad++ < 6)
                        MESSAGE("w=" << w << " K=" << groups << " pair " << q << ": stop " << show(got[q])
                                     << ", plain " << show(ref[q]) << ", alone " << show(alone) << " (len1="
                                     << batch[q].target.size() << " len2=" << batch[q].query.size()
                                     << " h0=" << batch[q].h0 << "; score/tle/qle/gscore/gtle/max_off)");
                }
            }
        }
    }
    MESSAGE("checked=" << checked << " stopped lanes=" << stops);
    CHECK(bad == 0);
    CHECK(stops > (uint64_t) checked / 4);   // the stop fires on most of these pairs
}

#endif
