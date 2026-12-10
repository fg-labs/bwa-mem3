// Shared synthetic batches and six-field oracles for 16-bit lane compaction tests.
#ifndef BWA_TESTS_BSW_COMPACT16_TEST_H
#define BWA_TESTS_BSW_COMPACT16_TEST_H

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"
#include "bandedSWA.h"
#include "bsw_batch.h"
#include "bsw_compact_tiers.h"
#include "ext_ladder.h"
#include "x86_tier_caps.h"

#if HAVE_BSW_VECTOR_8_16

namespace {

using bwa_tests::ExtPair;
using bwa_tests::ExtResult;
using bwa_tests::ExtScoring;

/// The matrix kinds with_matrix builds: symmetric, then four asymmetric --meth-style ones.
constexpr int kMatrixKinds = 5;

/// `sc` with an asymmetric --meth-style matrix. Kind 0 is symmetric. Kind 1 frees reference C
/// against read T to a match (one freed cell, the rank-1 path); kind 2 also G against A (one
/// freed cell per reference row, the per-row inline override at a match: the all-match test on
/// AVX2); kind 3 frees C against T to 0 (TAPS's and --meth neutral scoring: the per-row override
/// at a non-match value); kind 4 frees C against both T and A (two cells in one reference row,
/// which only the generic score-buffer pre-pass scores).
ExtScoring with_matrix(ExtScoring sc, int kind)
{
    if (kind == 1 || kind == 2) sc.mat[1 * 5 + 3] = (int8_t)sc.a;
    if (kind == 2) sc.mat[2 * 5 + 0] = (int8_t)sc.a;
    if (kind == 3) sc.mat[1 * 5 + 3] = 0;
    if (kind == 4) sc.mat[1 * 5 + 3] = sc.mat[1 * 5 + 0] = (int8_t)sc.a;
    return sc;
}

/// A kernel tier, with its getScores16 lane count and its default groups per superblock (0: it
/// does not compact the 16-bit kernel). Its own view of BswCompactTier, whose lane count is the
/// 8-bit one.
struct Tier {
    std::string name;
    Factory make;
    int lanes;
    int default_groups;
};

/// The tiers with 16-bit compaction that this host runs (bsw_compact_tiers.h: a tier this host
/// cannot run is skipped visibly, and BWA_REQUIRE_COMPACTION_TIER makes a missing one a failure).
std::vector<Tier> compacting_tiers()
{
    std::vector<Tier> ts;
    for (const BswCompactTier &t : bsw_compacting_tiers("lane compaction 16-bit"))
        ts.push_back({t.name, t.make, t.lanes / 2, t.groups16});
    return ts;
}

std::unique_ptr<IBandedPairWiseSW> make(const Tier &t, const ExtScoring &sc, int groups, int rows)
{
    std::unique_ptr<IBandedPairWiseSW> k(
        t.make(sc.o_del, sc.e_del, sc.o_ins, sc.e_ins, sc.zdrop, sc.pen_clip, sc.mat, (int8_t)sc.a, (int8_t)sc.b, 1));
    k->set_lane_compaction16(groups, rows);
    return k;
}

std::string show(const ExtResult &o)
{
    return std::to_string(o.score) + "/" + std::to_string(o.tle) + "/" + std::to_string(o.qle) + "/" +
           std::to_string(o.gscore) + "/" + std::to_string(o.gtle) + "/" + std::to_string(o.max_off);
}

std::vector<uint8_t> random_bases(std::mt19937_64 &rng, int n)
{
    std::vector<uint8_t> v(n);
    for (auto &c : v) c = (uint8_t)(rng() % 4);
    return v;
}

/// A pair that matches perfectly for `len` bases; the target runs `extra` bases further.
ExtPair perfect(std::mt19937_64 &rng, int len, int extra, int h0)
{
    ExtPair p;
    p.target = random_bases(rng, len + extra);
    p.query.assign(p.target.begin(), p.target.begin() + len);
    p.h0 = h0;
    return p;
}

/// A pair with no useful alignment.
ExtPair divergent(std::mt19937_64 &rng, int len1, int len2, int h0)
{
    ExtPair p;
    p.target = random_bases(rng, len1);
    p.query = random_bases(rng, len2);
    p.h0 = h0;
    return p;
}

/// A pair aligned `d` columns right of the main diagonal (the first `d` query bases inserted).
ExtPair shifted(std::mt19937_64 &rng, int d, int len, int h0)
{
    ExtPair p;
    p.target = random_bases(rng, len + 40);
    p.query = random_bases(rng, d);
    p.query.insert(p.query.end(), p.target.begin(), p.target.begin() + len);
    p.h0 = h0;
    return p;
}

/// Staggered finishes: `groups` * `lanes` pairs, mostly matches of lengths spread over [8, 400]
/// with a few mismatches and 16-bit-range seeds, a quarter divergent or z-dropping.
std::vector<ExtPair> staggered_batch(std::mt19937_64 &rng, int lanes, int groups)
{
    std::vector<ExtPair> v;
    for (int q = 0; q < lanes * groups; q++) {
        const int kind = (int)(rng() % 8);
        if (kind == 0) {
            const int len2 = 10 + (int)(rng() % 120);
            v.push_back(divergent(rng, len2 + (int)(rng() % 100), len2, 10 + (int)(rng() % 60)));
        } else if (kind == 1) {   // a match that z-drops part-way
            ExtPair p = perfect(rng, 40 + (int)(rng() % 200), (int)(rng() % 40), 20 + (int)(rng() % 200));
            for (size_t c = p.query.size() / 2; c < p.query.size(); c++) p.query[c] = (uint8_t)(rng() % 4);
            v.push_back(p);
        } else {
            const int len = rng() % 3 == 0 ? 200 + (int)(rng() % 200) : 8 + (int)(rng() % 120);
            ExtPair p = perfect(rng, len, (int)(rng() % 60), 5 + (int)(rng() % 300));
            for (int m = 0; m < len / 50; m++) p.query[rng() % p.query.size()] = (uint8_t)(rng() % 4);
            v.push_back(p);
        }
    }
    return v;
}

/// Score `batch` with compaction at `groups` / `rows` and with it off (the whole batch, then
/// each pair alone) and against the scalar recurrence; every field must agree. Returns the
/// number of disagreements and adds the compacted run's counters to `moves` and `retired`.
int check_batch(const Tier &t, const ExtScoring &sc, const std::vector<ExtPair> &batch, int w, int groups,
                int rows, const std::string &what, uint64_t &moves, uint64_t &retired)
{
    std::vector<const ExtPair *> ptrs;
    for (const ExtPair &p : batch) ptrs.push_back(&p);
    const std::unique_ptr<IBandedPairWiseSW> cmp = make(t, sc, groups, rows);
    const std::unique_ptr<IBandedPairWiseSW> plain = make(t, sc, 0, 0);
    const std::vector<ExtResult> got = bwa_tests::score_bsw_batch(*cmp, ptrs, 16, w);
    const std::vector<ExtResult> ref = bwa_tests::score_bsw_batch(*plain, ptrs, 16, w);
    const BswCompactCounts c = cmp->lane_compaction16_counts();
    moves += c.moves;
    retired += c.retired;
    int bad = 0;
    for (size_t q = 0; q < batch.size(); q++) {
        const ExtResult alone = bwa_tests::score_bsw_batch(*plain, {ptrs[q]}, 16, w)[0];
        const ExtResult scalar = bwa_tests::run_mem3_scalar(sc, batch[q], w);
        if (got[q] == ref[q] && got[q] == alone && got[q] == scalar) continue;
        if (bad++ < 4)
            MESSAGE(t.name << " " << what << " K=" << groups << " R=" << rows << " w=" << w << " pair " << q << ": compacted "
                         << show(got[q]) << ", plain " << show(ref[q]) << ", alone " << show(alone)
                         << ", scalar " << show(scalar)
                         << " (len1=" << batch[q].target.size() << " len2=" << batch[q].query.size()
                         << " h0=" << batch[q].h0 << "; score/tle/qle/gscore/gtle/max_off)");
    }
    return bad;
}

} // namespace


#endif   // HAVE_BSW_VECTOR_8_16
#endif   // BWA_TESTS_BSW_COMPACT16_TEST_H
