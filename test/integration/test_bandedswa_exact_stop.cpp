// test/integration/test_bandedswa_exact_stop.cpp
//
// The exact lane stop of the 8-bit lane-compaction drivers (bsw_exact_stop_enabled; see
// bsw8_exact_stop_neon in src/bandedSWA_compact.inc). A lane stops once no later row can change
// any of its six result fields (score, tle, qle, gscore, gtle, max_off; arm 1), or once its final
// gscore is bound to be clipped by every caller (gscore <= score - end_bonus; arm 2), where gscore and
// gtle are then the query-end capture at the stop, which can differ from the full run's. So every pair
// must return what the plain wrapper (which runs every row) and the pair scored alone return, as the
// callers read it (same_for_caller): every field exact, gscore / gtle exact unless both results are
// clipped, and then no larger than theirs (the capture only grows with the rows). Some clipped lanes
// must come back with other gscore / gtle (arm 2 ran); with the stop off every field must be exact.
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
// Another case uses end bonuses outside 0..255 (-L takes any int; 32768 and up wraps in int16),
// where arm 2 must stop no lane the callers read gscore / gtle from. Above 255 arm 2 is off, so
// those runs hold arm 1 alone to every field, on clipped lanes too (the relaxed comparison
// elsewhere cannot tell an arm-1 error on a clipped lane from arm 2), under several scorings.
// Production sends only pairs inside the 8-bit routing envelope (bsw8_envelope_ok) to the 8-bit
// kernels, so every 8-bit pair is fitted into it (lower h0, then a shorter query) for the scoring's
// largest cell score, and the case checks that none is left outside. One scoring has gap costs
// above 127, which the AVX-512BW driver runs in its unsigned score domain.
// The plain wrapper never compacts, so it never stops a lane: it is the stop-off reference. Every
// pair is checked against it, and every fourth pair also against the pair scored alone.
// A third case pins the counter, on the 8-bit and the 16-bit drivers: a lane the stop clears on
// its last row (mlen - 1, mlen = min(qlen + band, tlen)) would have ended there anyway and is not
// counted in xstops, while a lane with a row still to run is, one count per pair.
// BWA3_BSW_EXACT_STOP=0 is read once per process and so cannot be toggled within one test: run
// under it (as `make test` and CI do), the same cases check that the compacting drivers stop no
// lane and still give every field unchanged.
// A fourth case runs the 16-bit drivers' stop (arm 1 only, so every field must be exact) on short and
// long reads, with h0 past the 8-bit range, N bases and non-default matrices; the 8-bit envelope fit
// and the unsigned-domain check do not apply to it. A fifth runs it with gap costs past INT16_MAX,
// which the 16-bit kernels narrow (possibly to negative costs): the stop must be off there, so no
// lane stops and every field is exact. A sixth does the same with costs that fit int16 but are close
// enough to INT16_MAX for a gap open to wrap on the 128-bit tier, against costs just below that
// limit, where lanes must stop with every field exact.
// Runs on every compacting tier this host has: NEON on aarch64; AVX2 and AVX-512BW on x86.
// An integration test, not a unit test: the second case's sweep takes about 0.35 s on Apple silicon
// (NEON), and the AVX-512BW tier's 64-lane batches are four times the size, well past the unit
// budget; shrinking it would drop the rare pairs that case exists for.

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

/// A kernel with the `width`-bit driver compacting `groups` lane groups (0: the plain wrapper). The
/// 16-bit driver runs blocks of 3 rows, so a stopped lane can also wait out a block.
std::unique_ptr<IBandedPairWiseSW> make(const Tier &tier, const ExtScoring &sc, int groups, int width = 8)
{
    std::unique_ptr<IBandedPairWiseSW> k(tier.make(sc.o_del, sc.e_del, sc.o_ins, sc.e_ins, sc.zdrop,
                                                   sc.pen_clip, sc.mat, (int8_t) sc.a, (int8_t) sc.b, 1));
    if (width == 8) k->set_lane_compaction(groups, 0);
    else            k->set_lane_compaction16(groups, 3);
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

/// Tail pairs; `scale` multiplies the query and tail lengths and the h0 seeds (the 16-bit cases
/// use long reads and seeds past the 8-bit range).
std::vector<ExtPair> tail_batch(std::mt19937_64 &rng, int n, int scale = 1)
{
    std::vector<ExtPair> v;
    for (int q = 0; q < n; q++) {
        const int len = 6 + (int) (rng() % (140 * scale));
        const int extra = (int) (rng() % 4) == 0 ? (int) (rng() % 8) : 20 + (int) (rng() % (200 * scale));
        const int h0 = (int) (rng() % 3) == 0 ? 60 * scale + (int) (rng() % (90 * scale)) : 1 + (int) (rng() % (60 * scale));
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
/// Checks that no field the callers read differs (no field at all with the stop turned off), that
/// most lanes stopped (none, with the stop off) and, with the stop on, that some clipped lanes came
/// back with other gscore / gtle (arm 2 ran; 8-bit only). Adds to `*unset_moved` (if given) the clipped
/// lanes that came back without a gscore the plain wrapper found: lanes arm 2 stopped before they had one.
/// `width` 8 runs getScores8 (the tier's lane count), 16 runs getScores16 (half as many lanes) on
/// pairs `scale` times longer, without the 8-bit envelope fit or the unsigned-domain check.
void check_stop(const Tier &tier, const std::vector<ExtScoring> &scs, std::mt19937_64 &rng,
                const std::vector<int> &n_pcts, const std::vector<int> &widths, int width = 8, int scale = 1,
                long *unset_out = nullptr)
{
    const int lanes = width == 8 ? tier.lanes : tier.lanes / 2;
    uint64_t stops = 0, unsigned_batches = 0;
    long checked = 0, clipped_moved = 0, unset_moved = 0;
    int bad = 0, outside = 0;
    bool relaxed = false;   // some call here can take arm 2
    bool wide_gaps = false;   // a scoring the AVX-512BW driver runs in its unsigned domain
    for (size_t k = 0; k < scs.size(); k++) {
        const ExtScoring &sc = scs[k];
        const int n_pct = n_pcts[k % n_pcts.size()];
        wide_gaps = wide_gaps || !bsw8_gap_bytes_fit_int8(sc.o_del, sc.e_del, sc.o_ins, sc.e_ins);
        for (int w : widths) {
            for (int groups : {2, 8}) {
                std::vector<ExtPair> batch = tail_batch(rng, lanes * groups * 3 + 7, scale);
                if (n_pct > 0) add_ns(rng, batch, n_pct);
                const int step = max_step(sc);
                std::vector<const ExtPair *> ptrs;
                for (ExtPair &p : batch) {
                    /* The 8-bit routing envelope applies to the 8-bit kernels only: the 16-bit
                     * cases' pairs are meant to lie past it (scale, h0 past 255). */
                    if (width == 8) {
                        fit_envelope(p, step);
                        outside += !bsw8_envelope_ok((int) p.target.size(), (int) p.query.size(), w, step, sc.zdrop, p.h0,
                                                  sc.o_del, sc.e_del, sc.o_ins, sc.e_ins);
                    }
                    ptrs.push_back(&p);
                }
                const auto cmp = make(tier, sc, groups, width), plain = make(tier, sc, 0, width);
                const std::vector<ExtResult> got = bwa_tests::score_bsw_batch(*cmp, ptrs, width, w);
                /* 8-bit with the stop on: as the callers read it (arm 2 may move gscore / gtle on
                 * clipped lanes); 16-bit, the stop off, or an end bonus above 255 (arm 2 off): every
                 * field exactly (the 16-bit drivers have arm 1 only; the plain wrapper never stops) */
                const bool relax_k = bwa_tests::clip_stop_may_move(bwa_tests::bsw8_may_stop(*cmp, width), sc.pen_clip);
                relaxed = relaxed || relax_k;
                const std::vector<ExtResult> ref = bwa_tests::score_bsw_batch(*plain, ptrs, width, w);
                stops += width == 8 ? cmp->lane_compaction_counts().xstops : cmp->lane_compaction16_counts().xstops;
                if (width == 8) unsigned_batches += cmp->bsw8_score_domain_counts().unsigned_batches;
                for (size_t q = 0; q < batch.size(); q++) {
                    ++checked;
                    /* Every pair against the plain wrapper; every fourth one also scored alone,
                     * which costs a whole kernel call per pair. */
                    const bool solo = q % 4 == 0;
                    const ExtResult alone = solo ? bwa_tests::score_bsw_batch(*plain, {ptrs[q]}, width, w)[0] : ref[q];
                    const bool exact = got[q] == ref[q] && got[q] == alone;
                    if (exact) continue;
                    /* Arm 2 leaves gscore / gtle as the query-end capture stood at the stop. That
                     * capture only grows with the rows (gscore a running max, gtle the row of its last
                     * >= update), so it is at most the full run's: not just any clipped value. */
                    auto at_stop = [&](const ExtResult &full) {
                        return got[q].gscore <= full.gscore && (got[q].gscore < 0 || got[q].gtle <= full.gtle);
                    };
                    if (relax_k && bwa_tests::same_for_caller(got[q], ref[q], sc.pen_clip) &&
                        bwa_tests::same_for_caller(got[q], alone, sc.pen_clip) && at_stop(ref[q]) && at_stop(alone)) {
                        clipped_moved++;   // arm 2 left a clipped lane's gscore / gtle at the stop
                        unset_moved += got[q].gscore == -1 && ref[q].gscore >= 0;   // stopped before any gscore
                        continue;
                    }
                    if (bad++ < 6)
                        MESSAGE(tier.name << " " << width << "-bit w=" << w << " K=" << groups << " pair " << q << ": stop " << show(got[q])
                                     << ", plain " << show(ref[q]) << ", alone " << show(alone) << " (len1="
                                     << batch[q].target.size() << " len2=" << batch[q].query.size()
                                     << " h0=" << batch[q].h0 << "; score/tle/qle/gscore/gtle/max_off)");
                }
            }
        }
    }
    MESSAGE(tier.name << " " << width << "-bit: checked=" << checked << " stopped lanes=" << stops
                      << " clipped lanes with gscore / gtle moved=" << clipped_moved << " (stopped without a gscore="
                      << unset_moved << ")");
    CHECK(outside == 0);   // every 8-bit pair is one production could send to the 8-bit kernels
    if (width == 8 && tier.name == "avx512bw" && wide_gaps)
        CHECK(unsigned_batches > 0);   // the stop ran in the unsigned domain too
    CHECK(bad == 0);
    if (bsw_exact_stop_enabled())
        CHECK(stops > (uint64_t) checked / 4);   // the stop fires on most of these pairs
    else
        CHECK(stops == 0);                       // turned off: no lane stops early
    if (relaxed)
        CHECK(clipped_moved > 0);   // arm 2 ran: some clipped lanes stopped with other gscore / gtle
    if (unset_out != nullptr) *unset_out += unset_moved;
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

TEST_CASE("exact lane stop: every field the callers read equals the plain wrapper and the pair alone, and lanes stop"
          * doctest::test_suite("integration/bandedswa")) {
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

TEST_CASE("exact lane stop: an end bonus outside 0..255 stops no lane the callers do not clip"
          * doctest::test_suite("integration/bandedswa")) {
    /* -L is any int. Arm 2 compares B with maxScore - end_bonus, so an end bonus above 255 (an
     * 8-bit maxScore minus it is negative) must never stop a lane on arm 2, and a negative one only
     * where arm 1's B <= maxScore holds anyway. With pen_clip this large no lane with gscore > 0 is
     * clipped, so every such field must equal the plain wrapper's. 40000, 65535 and 100000 wrap
     * to negative int16 values (33024..65535 mod 65536), 32768 to INT16_MIN. The negative end
     * bonus clips every lane for the callers, so arm 2 may move gscore / gtle there. Above 255 every
     * field must be exact, so these runs also check arm 1 alone on every lane; the last three
     * scorings (cheap gaps, zero gap opens, a cell above the match score) widen that check. */
    REQUIRE(bsw_exact_stop_enabled() == !stop_off_requested());
    std::mt19937_64 rng(0xE2E2C0E0ull);
    std::vector<ExtScoring> scs;
    for (int eb : {256, 32768, 40000, 65535, 100000, -3}) {
        scs.push_back(scoring(1, 4, 6, 1, 6, 1, 100, eb));
        scs.push_back(scoring(1, 4, 6, 1, 6, 1, 0, eb));   // no z-drop
    }
    scs.push_back(scoring(3, 2, 1, 1, 2, 1, 30, 1000));
    scs.push_back(scoring(1, 1, 0, 1, 0, 1, 100, 1000));
    scs.push_back(with_cell(scoring(1, 4, 6, 1, 6, 1, 100, 1000), 1, 3, 3));
    for (const Tier &tier : bsw_compacting_tiers("exact lane stop, end bonus"))
        check_stop(tier, scs, rng, {0, 5}, {31, 100});
}

TEST_CASE("exact lane stop: N bases and non-default matrices leave every field the callers read unchanged"
          * doctest::test_suite("integration/bandedswa")) {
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
    for (const Tier &tier : bsw_compacting_tiers("exact lane stop")) {
        long unset_moved = 0;
        for (int n_pct : {2, 10}) check_stop(tier, scs, rng, {n_pct}, {31, 50, 100}, 8, 1, &unset_moved);
        /* Arm 2 also stops lanes that have no gscore yet, which arm 1 never can: the AVX2 and
         * AVX-512BW drivers' candidate masks must not limit it to lanes with one. */
        if (bsw_exact_stop_enabled()) CHECK(unset_moved > 0);
    }
}

TEST_CASE("exact lane stop: a lane stopped on its last row is not counted as an early stop"
          * doctest::test_suite("integration/bandedswa")) {
    // Each query matches the start of its target and the rest of the target mismatches it, so the
    // query end (the last query row) scores the running max, h0 + qlen (gscore), and cannot stop,
    // while the row after it scores below it and the stop fires there. A lane's last row is
    // mlen - 1, mlen = min(qlen + band, tlen), and with these scores the band is qlen (the gap
    // reach of a qlen-base query with end bonus 5 and gap open 6). Three legs: a 1-base query
    // against 2 bases (the stop's row is the target's last), against 3 bases (mlen = 2: the stop's
    // row is the lane's last though the target goes on, so a count taken from tlen would be
    // wrong), and a 2-base query against 5 bases (mlen = 4: the stop's row has rows after it).
    // Only the last leg's stops are early stops, one per pair; the stopped lanes are cleared in
    // every leg, and every field matches the plain wrapper. Each leg runs on the 8-bit drivers and
    // on the 16-bit ones, which count by the same rule (bsw_early_stops, bsw16_early_stops).
    REQUIRE(bsw_exact_stop_enabled() == !stop_off_requested());
    std::mt19937_64 rng(0xE2E2C0E0ull);
    const ExtScoring sc = scoring(1, 4, 6, 1, 6, 1, 100, 5);
    struct Leg { const char *what; int qlen, tlen; bool early; };
    const Leg legs[] = {
        {"1-base query, 2-base target", 1, 2, false},
        {"1-base query, 3-base target", 1, 3, false},
        {"2-base query, 5-base target", 2, 5, true},
    };
    for (const Tier &tier : bsw_compacting_tiers("exact lane stop"))
    for (int width : {8, 16}) {   // the 8-bit drivers and the 16-bit ones (half the lanes)
        for (const Leg &leg : legs) {
            std::vector<ExtPair> batch;
            for (int q = 0; q < (width == 8 ? tier.lanes : tier.lanes / 2) * 3; q++) {
                ExtPair p;
                for (int t = 0; t < leg.qlen; t++) p.query.push_back((uint8_t) (rng() % 4));
                p.target = p.query;
                uint8_t other = 0;   // a base no query base matches
                while (other == p.query.front() || other == p.query.back()) other++;
                p.target.resize((size_t) leg.tlen, other);
                p.h0 = 20 + (int) (rng() % 40);
                batch.push_back(p);
            }
            std::vector<const ExtPair *> ptrs;
            for (const ExtPair &p : batch) ptrs.push_back(&p);
            const auto cmp = make(tier, sc, 2, width), plain = make(tier, sc, 0, width);
            const std::vector<ExtResult> got = bwa_tests::score_bsw_batch(*cmp, ptrs, width, 40);
            const std::vector<ExtResult> ref = bwa_tests::score_bsw_batch(*plain, ptrs, width, 40);
            int bad = 0;
            for (size_t q = 0; q < batch.size(); q++) {
                if (got[q] == ref[q]) continue;
                if (bad++ < 4)
                    MESSAGE(tier.name << " " << width << "-bit " << std::string(leg.what) << " pair " << q << ": stop "
                                 << show(got[q]) << ", plain " << show(ref[q]) << " (h0=" << batch[q].h0
                                 << "; score/tle/qle/gscore/gtle/max_off)");
            }
            const uint64_t xstops = width == 8 ? cmp->lane_compaction_counts().xstops
                                               : cmp->lane_compaction16_counts().xstops;
            MESSAGE(tier.name << " " << width << "-bit " << std::string(leg.what) << ": pairs=" << batch.size()
                              << " early stops=" << xstops);
            CHECK(bad == 0);
            // With the stop off nothing stops; with it on, the last leg shows the stop fires on
            // these pairs, so the first two legs' zero is the last-row exclusion, not a silent stop.
            const uint64_t want = bsw_exact_stop_enabled() && leg.early ? batch.size() : 0;
            CHECK(xstops == want);
        }
    }
}

TEST_CASE("exact lane stop, 16-bit: gap costs that do not fit int16 stop no lane"
          * doctest::test_suite("integration/bandedswa")) {
    // The 16-bit kernels load the gap costs as int16 (set1_epi16), so a cost past INT16_MAX (-O and
    // -E take values up to 2^29) narrows, possibly to a negative one that raises the score with each
    // gap step. The stop's bound assumes gap steps only cost, so bsw16_xstop_params turns the stop
    // off for such costs. Every field must equal the plain wrapper's and no lane may stop; the
    // default scoring, on the same batches, shows the batches do stop lanes where the costs fit.
    REQUIRE(bsw_exact_stop_enabled() == !stop_off_requested());
    std::mt19937_64 rng(0xE2E2C16Bull);
    const ExtScoring fits = scoring(1, 4, 6, 1, 6, 1, 100, 5);
    const ExtScoring narrowed[] = {
        scoring(1, 4, 6, 1, 6, 65530, 100, 5),        // insertion extend narrows to -6
        scoring(1, 4, 6, 1, 6, 65535, 100, 5),        // ... to -1
        scoring(1, 4, 6, 1, 65530, 65535, 100, 5),    // open and extend both negative
        scoring(1, 4, 0, 1, 65506, 1, 100, 5),        // insertion open -30
        scoring(1, 4, 6, 65530, 6, 1, 100, 5),        // deletion extend -6
        scoring(1, 4, 6, 40000, 6, 40000, 100, 5),    // both extends -25536
    };
    for (const Tier &tier : bsw_compacting_tiers("exact lane stop, 16-bit narrowed gap costs")) {
        uint64_t stops_fit = 0, stops_narrowed = 0;
        int bad = 0;
        for (int w : {31, 100}) {
            std::vector<ExtPair> batch = tail_batch(rng, tier.lanes / 2 * 2 * 3 + 7, 1);
            std::vector<const ExtPair *> ptrs;
            for (ExtPair &p : batch) ptrs.push_back(&p);
            {
                const auto cmp = make(tier, fits, 2, 16);
                bwa_tests::score_bsw_batch(*cmp, ptrs, 16, w);
                stops_fit += cmp->lane_compaction16_counts().xstops;
            }
            for (const ExtScoring &sc : narrowed) {
                const auto cmp = make(tier, sc, 2, 16), plain = make(tier, sc, 0, 16);
                const std::vector<ExtResult> got = bwa_tests::score_bsw_batch(*cmp, ptrs, 16, w);
                const std::vector<ExtResult> ref = bwa_tests::score_bsw_batch(*plain, ptrs, 16, w);
                stops_narrowed += cmp->lane_compaction16_counts().xstops;
                for (size_t q = 0; q < batch.size(); q++) {
                    if (got[q] == ref[q]) continue;
                    if (bad++ < 4)
                        MESSAGE(tier.name << " w=" << w << " o/e del " << sc.o_del << "/" << sc.e_del << " ins "
                                          << sc.o_ins << "/" << sc.e_ins << " pair " << q << ": stop " << show(got[q])
                                          << ", plain " << show(ref[q]) << "; score/tle/qle/gscore/gtle/max_off");
                }
            }
        }
        MESSAGE(tier.name << " 16-bit: early stops with int16 gap costs=" << stops_fit
                          << ", with narrowed ones=" << stops_narrowed);
        CHECK(bad == 0);
        CHECK(stops_narrowed == 0);
        CHECK((stops_fit > 0) == bsw_exact_stop_enabled());   // non-vacuity: these batches stop lanes
    }
}

TEST_CASE("exact lane stop, 16-bit: gap costs whose gap open can wrap stop no lane"
          * doctest::test_suite("integration/bandedswa")) {
    // Gap costs that fit int16 can still raise the score on the 128-bit tier: it opens a gap from
    // m = h + the cell score without flooring m at 0 (the 256- and 512-bit tiers floor it and subtract
    // saturating), so with 0 < h < -(the lowest cell score) and o + e close to INT16_MAX, m - (o + e)
    // wraps past INT16_MIN to a large positive gap score. bsw16_xstop_params turns the stop off once
    // o + e exceeds INT16_MAX + 2 + the lowest cell score. The pairs here reach the query end early
    // with a high seed (so the stop fires a few rows later) and then run a long deletion tail whose
    // cells decay through 1..3 at rows far past the stop: with the stop on and the costs below that
    // limit, every field equals the plain wrapper's; at or past it, no lane stops.
    REQUIRE(bsw_exact_stop_enabled() == !stop_off_requested());
    std::mt19937_64 rng(0xE2E2C16Cull);
    // a = 1, b = 4: the lowest cell score is -4 (mismatch), so the limit on o + e is 32765
    // The end bonus keeps the band at w: the driver caps a lane's band at (qlen * a + end bonus - o) / e + 1.
    const int eb = 100000;
    const ExtScoring below = scoring(1, 4, 0, 1, 32764, 1, 0, eb);   // insertion o + e 32765
    const ExtScoring wraps[] = {
        scoring(1, 4, 0, 1, 32765, 1, 0, eb),         // insertion o + e 32766
        scoring(1, 4, 0, 1, 32766, 1, 0, eb),         // ... 32767
    };
    for (const Tier &tier : bsw_compacting_tiers("exact lane stop, 16-bit wrapping gap open")) {
        std::vector<ExtPair> batch;
        for (int q = 0; q < tier.lanes / 2 * 2 * 3 + 7; q++) {
            ExtPair p;
            const int len = 8 + (int) (rng() % 24), extra = 250 + (int) (rng() % 100);
            p.target.resize(len + extra);
            for (auto &c : p.target) c = (uint8_t) (rng() % 4);
            p.query.assign(p.target.begin(), p.target.begin() + len);
            p.h0 = 150 + (int) (rng() % 100);
            batch.push_back(p);
        }
        std::vector<const ExtPair *> ptrs;
        for (ExtPair &p : batch) ptrs.push_back(&p);
        const int w = 400;
        uint64_t stops_below = 0, stops_wrap = 0;
        int bad = 0;
        auto run = [&](const ExtScoring &sc) {
            const auto cmp = make(tier, sc, 2, 16), plain = make(tier, sc, 0, 16);
            const std::vector<ExtResult> got = bwa_tests::score_bsw_batch(*cmp, ptrs, 16, w);
            const std::vector<ExtResult> ref = bwa_tests::score_bsw_batch(*plain, ptrs, 16, w);
            for (size_t q = 0; q < batch.size(); q++) {
                if (got[q] == ref[q]) continue;
                if (bad++ < 4)
                    MESSAGE(tier.name << " o/e del " << sc.o_del << "/" << sc.e_del << " ins " << sc.o_ins << "/"
                                      << sc.e_ins << " pair " << q << ": stop " << show(got[q]) << ", plain "
                                      << show(ref[q]) << "; score/tle/qle/gscore/gtle/max_off");
            }
            return cmp->lane_compaction16_counts().xstops;
        };
        stops_below += run(below);
        for (const ExtScoring &sc : wraps) stops_wrap += run(sc);
        MESSAGE(tier.name << " 16-bit: early stops below the wrap limit=" << stops_below << ", past it=" << stops_wrap);
        CHECK(bad == 0);
        CHECK(stops_wrap == 0);
        CHECK((stops_below > 0) == bsw_exact_stop_enabled());   // non-vacuity: these batches stop lanes
    }
}

TEST_CASE("exact lane stop, 16-bit: every field equals the plain wrapper and the pair alone, and lanes stop"
          * doctest::test_suite("integration/bandedswa")) {
    REQUIRE(bsw_exact_stop_enabled() == !stop_off_requested());
    std::mt19937_64 rng(0xE2E2C16Aull);
    const ExtScoring dflt = scoring(1, 4, 6, 1, 6, 1, 100, 5);
    const ExtScoring steep = scoring(2, 6, 6, 1, 6, 1, 100, 5);
    const std::vector<ExtScoring> scs = {
        dflt,
        scoring(1, 4, 6, 1, 6, 1, 0, 5),      // no z-drop
        scoring(3, 2, 1, 1, 2, 1, 30, 20),    // cheap gaps
        scoring(1, 1, 0, 1, 0, 1, 100, 5),    // zero gap opens
        with_n(steep, 0),
        with_cell(with_n(steep, -3), 1, 3, 2),
        with_cell(dflt, 1, 3, 3),             // a cell above the match score
    };
    for (const Tier &tier : bsw_compacting_tiers("exact lane stop, 16-bit")) {
        check_stop(tier, scs, rng, {0, 10}, {31, 100}, 16, 1);
        check_stop(tier, scs, rng, {0, 5}, {50, 100}, 16, 4);   // long reads, h0 past 255
    }
}

#endif
