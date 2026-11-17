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
// Production sends only pairs inside the 8-bit routing envelope (bsw8_envelope_ok) to these
// kernels, so every pair is fitted into it (lower h0, then a shorter query) for the scoring's
// largest cell score, and the case checks that none is left outside. One scoring has gap costs
// above 127, which the AVX-512BW driver runs in its unsigned score domain.
// The plain wrapper never compacts, so it never stops a lane: it is the stop-off reference. Every
// pair is checked against it, and every fourth pair also against the pair scored alone.
// BWA3_BSW_EXACT_STOP=0 is read once per process and so cannot be toggled within one test: run
// under it (as `make test` and CI do), the same cases check that the compacting drivers stop no
// lane and still give every field unchanged.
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
#include "bsw_compact_tiers.h"
#include "bwamem.h"        // bsw8_envelope_ok

#if HAVE_BSW_VECTOR_8_16

namespace {

using bwa_tests::ExtPair;
using bwa_tests::ExtResult;
using bwa_tests::ExtScoring;

/// A tier whose 8-bit driver compacts lanes (and so runs the stop), with its lane count.
using Tier = BswCompactTier;

/// Whether this process runs with the stop turned off (BWA3_BSW_EXACT_STOP=0): the off leg
/// `make test` and CI run. The stop is read once per process, so it cannot be toggled in-process.
/// Like the kernels' reader (rescue_env_on), any value starting with '0' turns it off.
bool stop_off_requested()
{
    const char *e = std::getenv("BWA3_BSW_EXACT_STOP");
    return e != nullptr && e[0] == '0';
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

/// The largest score one cell of `sc` can add (at least 1): the envelope's per-step bound.
int max_step(const ExtScoring &sc)
{
    int m = sc.a > 1 ? sc.a : 1;
    for (int k = 0; k < 25; k++) m = sc.mat[k] > m ? sc.mat[k] : m;
    return m;
}

/// `p` moved inside the 8-bit routing envelope (h0 + shorter length * step < 255 - step): h0
/// lowered, and when even h0 = 1 does not fit, the query (the shorter sequence) cut short.
void fit_envelope(ExtPair &p, int step)
{
    const int limit = 255 - step;
    int len = (int) p.query.size();
    if (1 + len * step >= limit) {
        len = (limit - 2) / step;
        p.query.resize(len);
    }
    if (p.h0 + len * step >= limit) p.h0 = limit - 1 - len * step;
}

/// Tail batches under each scoring and band width, compacted with the stop against the plain
/// wrapper and against the pair alone; in scoring k, `n_pcts[k % size]` percent of bases are N.
/// Checks no field differs and that most lanes stopped (none, with the stop turned off).
void check_stop(const Tier &tier, const std::vector<ExtScoring> &scs, std::mt19937_64 &rng,
                const std::vector<int> &n_pcts, const std::vector<int> &widths)
{
    uint64_t stops = 0, unsigned_batches = 0;
    long checked = 0;
    int bad = 0, outside = 0;
    bool wide_gaps = false;   // a scoring the AVX-512BW driver runs in its unsigned domain
    for (size_t k = 0; k < scs.size(); k++) {
        const ExtScoring &sc = scs[k];
        const int n_pct = n_pcts[k % n_pcts.size()];
        wide_gaps = wide_gaps || !bsw8_gap_bytes_fit_int8(sc.o_del, sc.e_del, sc.o_ins, sc.e_ins);
        for (int w : widths) {
            for (int groups : {2, 8}) {
                std::vector<ExtPair> batch = tail_batch(rng, tier.lanes * groups * 3 + 7);
                if (n_pct > 0) add_ns(rng, batch, n_pct);
                const int step = max_step(sc);
                std::vector<const ExtPair *> ptrs;
                for (ExtPair &p : batch) {
                    fit_envelope(p, step);
                    outside += !bsw8_envelope_ok((int) p.target.size(), (int) p.query.size(), w, step, sc.zdrop, p.h0);
                    ptrs.push_back(&p);
                }
                const auto cmp = make(tier, sc, groups), plain = make(tier, sc, 0);
                const std::vector<ExtResult> got = bwa_tests::score_bsw_batch(*cmp, ptrs, 8, w);
                const std::vector<ExtResult> ref = bwa_tests::score_bsw_batch(*plain, ptrs, 8, w);
                stops += cmp->lane_compaction_counts().xstops;
                unsigned_batches += cmp->bsw8_score_domain_counts().unsigned_batches;
                for (size_t q = 0; q < batch.size(); q++) {
                    ++checked;
                    /* Every pair against the plain wrapper; every fourth one also scored alone,
                     * which costs a whole kernel call per pair. */
                    const bool solo = q % 4 == 0;
                    const ExtResult alone = solo ? bwa_tests::score_bsw_batch(*plain, {ptrs[q]}, 8, w)[0] : ref[q];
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
    MESSAGE(tier.name << ": checked=" << checked << " stopped lanes=" << stops);
    CHECK(outside == 0);   // every pair is one production could send to the 8-bit kernels
    if (tier.name == "avx512bw" && wide_gaps)
        CHECK(unsigned_batches > 0);   // the stop ran in the unsigned domain too
    CHECK(bad == 0);
    if (bsw_exact_stop_enabled())
        CHECK(stops > (uint64_t) checked / 4);   // the stop fires on most of these pairs
    else
        CHECK(stops == 0);                       // turned off: no lane stops early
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
    REQUIRE(bsw_exact_stop_enabled() == !stop_off_requested());
    std::mt19937_64 rng(0xE2E2C0DEull);
    const std::vector<ExtScoring> scs = {
        scoring(1, 4, 6, 1, 6, 1, 100, 5),
        scoring(1, 4, 6, 1, 6, 1, 0, 5),      // no z-drop: only the stop or the target end ends a lane
        scoring(2, 3, 5, 2, 4, 1, 50, 0),
        scoring(3, 2, 1, 1, 2, 1, 30, 20),    // cheap gaps: the bound stays loose longer
        scoring(1, 1, 0, 1, 0, 1, 100, 5),    // zero gap opens
    };
    for (const Tier &tier : bsw_compacting_tiers("exact lane stop")) check_stop(tier, scs, rng, {0}, {31, 50, 100});
}

TEST_CASE("exact lane stop: N bases and non-default matrices leave every field unchanged"
          * doctest::test_suite("unit/bsw")) {
    REQUIRE(bsw_exact_stop_enabled() == !stop_off_requested());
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
        scoring(1, 4, 130, 1, 129, 2, 100, 5),                     // gap bytes past 127: unsigned on AVX-512BW
    };
    /* Every matrix at both N rates and every band: the pairs that tell a bound taken from -A
     * alone from one taken from the whole matrix are rare, so this case keeps its full sweep. */
    for (const Tier &tier : bsw_compacting_tiers("exact lane stop"))
        for (int n_pct : {2, 10}) check_stop(tier, scs, rng, {n_pct}, {31, 50, 100});
}

#endif
