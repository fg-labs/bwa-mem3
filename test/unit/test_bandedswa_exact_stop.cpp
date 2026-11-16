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
// A second case repeats this with ambiguous bases (code 4) in both sequences and with non-default
// matrices: a large match score with a steep mismatch (-A 2 -B 6), a matrix whose N cells differ
// from the default -1, and asymmetric bisulfite-style matrices with a freed C->T or G->A cell (the
// generic-matrix path), and cells scored above the match score, since the stop's bound takes its
// per-step maximum from the whole matrix, not from -A.
// The plain wrapper never compacts, so it never stops a lane: it is the stop-off reference
// (BWA3_BSW_EXACT_STOP=0 is read once per process and so cannot be toggled within one test).
// Runs on every compacting tier this host has: NEON on aarch64; AVX2 and AVX-512BW on x86.

#include <cstdint>
#include <cstdlib>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"
#include "bandedSWA.h"
#include "bsw_compact.h"   // bsw_exact_stop_enabled
#include "bsw_batch.h"

#if HAVE_BSW_VECTOR_8_16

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

using Factory = IBandedPairWiseSW *(*)(int, int, int, int, int, int, const int8_t *, int8_t, int8_t, int);

/// A tier whose 8-bit driver compacts lanes (and so runs the stop), with its lane count.
struct Tier {
    std::string name;
    Factory make;
    int lanes;
};

#if defined(__aarch64__)
IBandedPairWiseSW *make_neon(int o_del, int e_del, int o_ins, int e_ins, int zdrop, int end_bonus,
                             const int8_t *mat, int8_t a, int8_t b, int nthreads)
{
    return new BandedPairWiseSW(o_del, e_del, o_ins, e_ins, zdrop, end_bonus, mat, a, b, nthreads);
}
#endif

std::vector<Tier> stop_tiers()
{
    std::vector<Tier> ts;
#if defined(__aarch64__)
    ts.push_back({"neon", make_neon, 16});
#elif defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2")) ts.push_back({"avx2", make_bsw_kernel_avx2, 32});
    if (__builtin_cpu_supports("avx512bw")) ts.push_back({"avx512bw", make_bsw_kernel_avx512bw, 64});
#endif
    /* As test_bandedswa_compact.cpp: a host with no compacting tier is a visible skip, and
     * BWA_REQUIRE_COMPACTION_TIER (1, or a tier name) makes a missing tier a failure. */
    const char *req = std::getenv("BWA_REQUIRE_COMPACTION_TIER");
    if (req != nullptr && req[0] != '\0' && std::string(req) != "0") {
        const std::string want(req);
        bool found = want == "1" ? !ts.empty() : false;
        for (const Tier &t : ts) found = found || t.name == want;
        if (!found) FAIL("exact lane stop: BWA_REQUIRE_COMPACTION_TIER=" << want << " but this host lacks it");
    } else if (ts.empty()) {
        WARN_MESSAGE(false, "exact lane stop: this host has no compacting SIMD tier; skipped");
    }
    return ts;
}

std::unique_ptr<IBandedPairWiseSW> make(const Tier &tier, const ExtScoring &sc, int groups)
{
    std::unique_ptr<IBandedPairWiseSW> k(tier.make(sc.o_del, sc.e_del, sc.o_ins, sc.e_ins, sc.zdrop,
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

/// `pct` percent of each pair's query and target bases replaced by N (code 4).
void add_ns(std::mt19937_64 &rng, std::vector<ExtPair> &v, int pct)
{
    for (ExtPair &p : v)
        for (auto *seq : {&p.query, &p.target})
            for (auto &c : *seq)
                if ((int) (rng() % 100) < pct) c = 4;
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

/// Every pair of tail batches under each scoring, compacted with the stop against the plain
/// wrapper and against the pair alone; `n_pct` percent of bases are N. Checks no field differs
/// and that most lanes stopped.
void check_stop(const Tier &tier, const std::vector<ExtScoring> &scs, std::mt19937_64 &rng, int n_pct)
{
    uint64_t stops = 0;
    long checked = 0;
    int bad = 0;
    for (const ExtScoring &sc : scs) {
        for (int w : {31, 50, 100}) {
            for (int groups : {2, 8}) {
                std::vector<ExtPair> batch = tail_batch(rng, tier.lanes * groups * 3 + 7);
                if (n_pct > 0) add_ns(rng, batch, n_pct);
                std::vector<const ExtPair *> ptrs;
                for (const ExtPair &p : batch) ptrs.push_back(&p);
                const auto cmp = make(tier, sc, groups), plain = make(tier, sc, 0);
                const std::vector<ExtResult> got = bwa_tests::score_bsw_batch(*cmp, ptrs, 8, w);
                const std::vector<ExtResult> ref = bwa_tests::score_bsw_batch(*plain, ptrs, 8, w);
                stops += cmp->lane_compaction_counts().xstops;
                for (size_t q = 0; q < batch.size(); q++) {
                    const ExtResult alone = bwa_tests::score_bsw_batch(*plain, {ptrs[q]}, 8, w)[0];
                    ++checked;
                    if (got[q] == ref[q] && got[q] == alone) continue;
                    if (bad++ < 6)
                        MESSAGE(tier.name << " w=" << w << " K=" << groups << " pair " << q << ": stop " << show(got[q])
                                     << ", plain " << show(ref[q]) << ", alone " << show(alone) << " (len1="
                                     << batch[q].target.size() << " len2=" << batch[q].query.size()
                                     << " h0=" << batch[q].h0 << "; score/tle/qle/gscore/gtle/max_off)");
                }
            }
        }
    }
    MESSAGE(tier.name << " (N " << n_pct << "%): checked=" << checked << " stopped lanes=" << stops);
    CHECK(bad == 0);
    CHECK(stops > (uint64_t) checked / 4);   // the stop fires on most of these pairs
}

/// `sc` with one cell of its matrix (target base t, query base q; codes 0-4) set to v.
ExtScoring with_cell(ExtScoring sc, int t, int q, int v)
{
    sc.mat[t * 5 + q] = (int8_t) v;
    return sc;
}

/// `sc` with every N cell (row and column 4) set to v.
ExtScoring with_n(ExtScoring sc, int v)
{
    for (int k = 0; k < 5; k++) sc.mat[4 * 5 + k] = sc.mat[k * 5 + 4] = (int8_t) v;
    return sc;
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
    for (const Tier &tier : stop_tiers()) check_stop(tier, scs, rng, 0);
}

TEST_CASE("exact lane stop: N bases and non-default matrices leave every field unchanged"
          * doctest::test_suite("unit/bsw")) {
    REQUIRE(bsw_exact_stop_enabled());
    std::mt19937_64 rng(0xE2E2C0DFull);
    const ExtScoring dflt = scoring(1, 4, 6, 1, 6, 1, 100, 5);
    const ExtScoring steep = scoring(2, 6, 6, 1, 6, 1, 100, 5);   // -A 2 -B 6
    const std::vector<ExtScoring> scs = {
        dflt,
        steep,
        scoring(2, 6, 6, 1, 6, 1, 0, 5),                           // -A 2 -B 6, no z-drop
        with_n(dflt, -2),                                          // N cells below the default -1
        with_n(steep, 0),                                          // N cells free
        with_cell(dflt, 1, 3, 1),                                  // C->T freed to +a (OT genomic)
        with_cell(steep, 2, 0, 0),                                 // G->A freed to 0 (OB neutral)
        with_cell(with_n(steep, -3), 1, 3, 2),                     // freed C->T and steeper N
        with_cell(dflt, 1, 3, 3),                                  // a cell above the match score
        with_n(dflt, 2),                                           // N cells above the match score
    };
    for (const Tier &tier : stop_tiers())
        for (int n_pct : {2, 10}) check_stop(tier, scs, rng, n_pct);
}

#endif
