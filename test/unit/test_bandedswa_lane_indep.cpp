// test/unit/test_bandedswa_lane_indep.cpp
//
// Lane independence of the banded extension kernels (getScores8 / getScores16,
// bandedSWA.cpp). A pair's result must not depend on which other pairs share its
// SIMD lane group: scored inside any batch, every pair must return what it
// returns scored alone, and both must equal the scalar reference
// (scalarBandedSWA, bwa's ksw_extend2), on all six result fields, except where an
// 8-bit call may have stopped lanes (the exact lane stop on and the compaction
// driver in use), which are compared as the callers read them (bwa_tests::same_result: gscore / gtle need not match
// where both results are clipped, which that stop's clip-bound arm allows). See the lane-independence note at the top of bandedSWA.cpp for the
// mechanism.
//
// Kernel copies checked: on x86 every tier the CPU supports (sse41, sse42, avx,
// avx2, avx512bw; the ones it lacks are reported); on aarch64 NEON with both
// BSW8_ROW_LEAN / BSW8_SKEW settings (libbwa.a and src/bandedSWA.rowalt.o; the
// second with lane compaction off, and compacting every band, which runs the
// driver's lean row with that copy's DP column loops). The tiers with same-row
// lane compaction in getScores8 (NEON, avx2, avx512bw) are checked three ways: as
// shipped (the tier's default setting), with compaction off, and compacting every
// band in superblocks of three groups.
//
//   1. The regression guard: directed pairs that were coupled to their group in
//      the old kernels (found by fuzzing them; among them the 16-bit corner
//      len1=8 len2=28 h0=29 w=20), two pairs that pin the band trim, and one
//      that pins the phantom column's zero gap.
//      Each is scored alone and next to a full group of wide partners at the
//      first, a middle and the last slot. The old kernels fail here, and so does
//      the fix with either of its two parts removed (the seed-row write-back, or
//      the zero gap at the phantom column).
//   2. A broader backstop: generated batches (random and asymmetric scoring,
//      negative seed scores, N bases, small z-drop, bands 0 to 124) scored in the
//      generated order, reversed, shuffled, split into random sub-batches and
//      sorted the way bsw_score_batch keys its calls (8-bit by query length,
//      len2; 16-bit by the per-call adaptive two-key order), and a
//      sample next to wide partners. The sort mirrors production's keys rather
//      than calling sortPairsLen16, and the 8-bit tier's w > BSW8_MAX_W divert to
//      the 16-bit kernel (the diverted two-key order) is not exercised: no band
//      here exceeds 124. Coupled pairs are rare, so these batches are not what
//      pins the fix; they keep the property honest on many shapes.
//   3. The real 8-bit tier dispatch (bsw_extend_tier_call, the aligner's tier call
//      outside --meth) at the int8 band limit and past it, where it diverts to the
//      16-bit kernel: every pair, read back by (seqid, regid), carries its scalar
//      result, with extension dedup off and on (with it on, only the distinct jobs are
//      handed to the kernel).
//   4. Dedup's in-place layout: batches whose repeats sit early, late, everywhere or
//      nowhere, through every tier call. With dedup on the call partitions the pair
//      array into [repeats | distinct jobs] by swapping pairs, scores the distinct jobs
//      where they lie and copies each repeat its job's result, so every pair must come
//      back once, whole (every field the kernels do not write unchanged) and with its
//      scalar result.
//   5. Dedup on jobs that agree at both ends of both sequences and differ only in the
//      middle (or only in h0 or a length): each distinct job is scored once and no two
//      are merged, whatever the grouping fingerprint reads.
//   6. The dedup fingerprint itself (no kernel): changing any byte of either sequence,
//      h0 or a length changes it.

#include <algorithm>
#include <cstdint>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"
#include "bandedSWA.h"
#include <cstdlib>
#include "bwamem.h"   // bsw_extend_tier_call, bsw8_envelope_ok, BSW_EXT_CALL_8_MAX_W
#include "bsw_batch.h"
#include "scoped_rescue_env.h"   // ScopedDedupMode
#include "ext_ladder.h"
#include "x86_tier_caps.h"

#if HAVE_BSW_VECTOR_8_16

namespace {

using bwa_tests::ExtPair;     // query, target, h0
using bwa_tests::ExtResult;   // the six result fields, operator==
using bwa_tests::ExtScoring;  // a, b, gap open / extend, pen_clip (end bonus), zdrop, mat

/// The scoring with its matrix filled; `asym` additionally scores reference C
/// against read T as a match (an OT-like --meth matrix).
ExtScoring scoring(int a, int b, int o_del, int e_del, int o_ins, int e_ins, int zdrop, int end_bonus, bool asym)
{
    ExtScoring sc;
    sc.a = a; sc.b = b; sc.o_del = o_del; sc.e_del = e_del; sc.o_ins = o_ins; sc.e_ins = e_ins;
    sc.zdrop = zdrop; sc.pen_clip = end_bonus;
    sc.fill_mat();
    if (asym) sc.mat[1 * 5 + 3] = (int8_t)a;
    return sc;
}

std::string show(const ExtResult &o)
{
    return std::to_string(o.score) + "/" + std::to_string(o.tle) + "/" + std::to_string(o.qle) + "/" +
           std::to_string(o.gscore) + "/" + std::to_string(o.gtle) + "/" + std::to_string(o.max_off);
}

/// A kernel copy and the name it is reported under. The kernel keeps a pointer
/// to the scoring's matrix, so the ExtScoring must outlive it.
struct Kernel {
    std::string name;
    std::unique_ptr<IBandedPairWiseSW> (*make)(const ExtScoring &);
};

template <IBandedPairWiseSW *(*Factory)(int, int, int, int, int, int, const int8_t *, int8_t, int8_t, int)>
std::unique_ptr<IBandedPairWiseSW> make_with(const ExtScoring &sc)
{
    return std::unique_ptr<IBandedPairWiseSW>(Factory(sc.o_del, sc.e_del, sc.o_ins, sc.e_ins, sc.zdrop,
                                                      sc.pen_clip, sc.mat, (int8_t)sc.a, (int8_t)sc.b, 1));
}

/// make_with with getScores8's lane compaction set to `groups` / `min_w`.
template <IBandedPairWiseSW *(*Factory)(int, int, int, int, int, int, const int8_t *, int8_t, int8_t, int),
          int groups, int min_w>
std::unique_ptr<IBandedPairWiseSW> make_compact(const ExtScoring &sc)
{
    std::unique_ptr<IBandedPairWiseSW> k = make_with<Factory>(sc);
    k->set_lane_compaction(groups, min_w);
    return k;
}

#if defined(__aarch64__)
IBandedPairWiseSW *make_lib_raw(int o_del, int e_del, int o_ins, int e_ins, int zdrop, int end_bonus,
                                const int8_t *mat, int8_t a, int8_t b, int nthreads)
{
    return new BandedPairWiseSW(o_del, e_del, o_ins, e_ins, zdrop, end_bonus, mat, a, b, nthreads);
}
#endif

/// Every kernel copy this host can run; the x86 tiers it cannot run are reported.
std::vector<Kernel> host_kernels()
{
    std::vector<Kernel> ks;
#if defined(__aarch64__)
    ks.push_back({"neon", make_with<make_lib_raw>});
    ks.push_back({"neon (lane compaction off)", make_compact<make_lib_raw, 0, 0>});
    ks.push_back({"neon (lane compaction, 3 groups, every band)", make_compact<make_lib_raw, 3, 0>});
    ks.push_back({"neon (other BSW8_ROW_LEAN / BSW8_SKEW setting)", make_compact<make_bsw_kernel_rowalt, 0, 0>});
    ks.push_back({"neon (other BSW8_SKEW setting, lane compaction, 3 groups, every band)",
                  make_compact<make_bsw_kernel_rowalt, 3, 0>});
#elif defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    std::string skipped;
    auto add = [&](bool supported, const char *name, std::unique_ptr<IBandedPairWiseSW> (*make)(const ExtScoring &)) {
        if (supported) ks.push_back({name, make});
        else skipped += std::string(" ") + name;
    };
    add(__builtin_cpu_supports("sse4.1"), "sse41", make_with<make_bsw_kernel_sse41>);
    add(__builtin_cpu_supports("sse4.2"), "sse42", make_with<make_bsw_kernel_sse42>);
    add(__builtin_cpu_supports("avx"), "avx", make_with<make_bsw_kernel_avx>);
    add(__builtin_cpu_supports("avx2"), "avx2", make_with<make_bsw_kernel_avx2>);
    add(__builtin_cpu_supports("avx2"), "avx2 (lane compaction off)", make_compact<make_bsw_kernel_avx2, 0, 0>);
    add(__builtin_cpu_supports("avx2"), "avx2 (lane compaction, 3 groups, every band)",
        make_compact<make_bsw_kernel_avx2, 3, 0>);
    add(bwa_tests::host_runs_avx512bw_kernels(), "avx512bw", make_with<make_bsw_kernel_avx512bw>);
    add(bwa_tests::host_runs_avx512bw_kernels(), "avx512bw (lane compaction off)",
        make_compact<make_bsw_kernel_avx512bw, 0, 0>);
    add(bwa_tests::host_runs_avx512bw_kernels(), "avx512bw (lane compaction, 3 groups, every band)",
        make_compact<make_bsw_kernel_avx512bw, 3, 0>);
    if (!skipped.empty()) MESSAGE("lane independence: this CPU cannot run tier(s)" << skipped << "; not checked here");
#endif
    return ks;
}

/// The largest query a perfect-match partner may have on the 8-bit kernel (the
/// routing envelope: h0 + len2 * a stays below the byte ceiling).
int partner_len2_cap8(const ExtScoring &sc, int h0) { return (250 - h0 - 2 * sc.a) / sc.a; }

/// A long perfect-match pair whose band stays wide for the whole run, so a group
/// that holds it has a column range well past the band of a divergent pair. The
/// target is longer than every pair's, and so is the query where the 8-bit
/// envelope allows. A higher seed on the 16-bit kernel keeps its band from
/// collapsing before the pair's does.
ExtPair wide_partner(std::mt19937_64 &rng, const ExtScoring &sc, const ExtPair &p, int width)
{
    ExtPair x;
    x.h0 = width == 8 ? 5 : 50;
    int len2 = (int)std::max(p.query.size(), p.target.size()) + 24;
    if (width == 8) len2 = std::min(len2, partner_len2_cap8(sc, x.h0));
    const int len1 = std::max<int>(len2, (int)p.target.size() + 24);
    x.target.resize(len1);
    for (auto &c : x.target) c = (uint8_t)(rng() % 4);
    x.query.assign(x.target.begin(), x.target.begin() + len2);
    return x;
}

/// Score `p` alone and next to wide partners filling a 64-lane (8-bit) / 32-lane
/// (16-bit) batch, the widest group of any tier, at the first, a middle and the
/// last slot. Each must equal `want`; returns the number of disagreements and
/// reports the first few.
int check_against_partners(IBandedPairWiseSW &bsw, const std::string &kname, const ExtScoring &sc,
                           const ExtPair &p, int width, int w, const ExtResult &want, std::mt19937_64 &rng)
{
    int bad = 0;
    bool stops = false;   // whether the last call may have stopped 8-bit lanes (same_result)
    auto score = [&](const std::vector<const ExtPair *> &batch) {
        std::vector<ExtResult> r = bwa_tests::score_bsw_batch(bsw, batch, width, w);
        stops = bwa_tests::bsw8_may_stop(bsw, width);
        return r;
    };
    auto expect = [&](const ExtResult &got, const std::string &how) {
        if (bwa_tests::same_result(got, want, sc.pen_clip, stops)) return;   // as the callers read it
        if (bad++ < 3)
            MESSAGE(kname << " getScores" << width << " " << how << ": " << show(got) << " vs expected "
                          << show(want) << " (len1=" << p.target.size() << " len2=" << p.query.size()
                          << " h0=" << p.h0 << " w=" << w << "; score/tle/qle/gscore/gtle/max_off)");
    };
    expect(score({&p})[0], "alone");
    const int lanes = width == 8 ? 64 : 32;
    std::vector<ExtPair> partners;
    for (int q = 0; q < lanes - 1; q++) partners.push_back(wide_partner(rng, sc, p, width));
    for (int slot : {0, lanes / 2 - 3, lanes - 1}) {
        std::vector<const ExtPair *> batch;
        for (const ExtPair &x : partners) batch.push_back(&x);
        batch.insert(batch.begin() + slot, &p);
        expect(score(batch)[slot],
               "next to wide partners, slot " + std::to_string(slot));
    }
    return bad;
}

std::vector<uint8_t> digits(const char *s)
{
    std::vector<uint8_t> v;
    for (; *s; s++) v.push_back((uint8_t)(*s - '0'));
    return v;
}

/// A directed pair with its scalar result.
struct Directed {
    int a, b, o_del, e_del, o_ins, e_ins, zdrop, end_bonus;
    bool asym;
    int w, width, h0;
    const char *ref, *qry;
    int score, tle, qle, gscore, gtle, max_off;   // scalarBandedSWA's result
};

// Bases as digits (0-3 = ACGT, 4 = N).
const Directed kDirected[] = {
    // 8-bit pairs that were coupled to their group
    {1, 4, 6, 1, 8, 1, 50, 20, true, 5, 8, 22,
     "013022211210002112",
     "23122313233300030",
     22, 0, 0, 0, 16, 0},
    {1, 4, 6, 1, 6, 1, 100, 5, false, 4, 8, 49,
     "03121020332203343331233433010310220322031131",
     "0332400202422133431324332200212213231300",
     51, 2, 2, 0, 36, 0},
    {1, 4, 6, 1, 6, 1, 100, 5, false, 16, 8, 69,
     "233232322100130014121243200231132303202122230113300031301231202121",
     "11313111313113002043314300013113232011112103113330003130",
     69, 0, 0, 0, 41, 0},
    {1, 4, 6, 1, 6, 1, 100, 5, false, 16, 8, 85,
     "11102232113210012021231022340101212222231323112324130201303021042122110230301041333002032213331210202302132201023",
     "31102231033241002013212022130000002023222333100312130203302210142123103",
     87, 7, 7, 5, 55, 0},
    {1, 8, 1, 2, 11, 2, 200, 5, true, 2, 8, 116,
     "1001100020301123213212123313020313033223342240102211213313042201120023023000132211404201042040023011100300011411132123310333002303220343311303",
     "3321121330023143300200003214123313033031",
     117, 1, 1, 13, 42, 0},
    // 8-bit pairs that pin the band trim (found against a trim variant that
    // changed the pair's result even alone)
    {2, 9, 10, 3, 11, 1, 200, 0, false, 20, 8, 51,
     "21130133311133100132224132202102231321102310102203",
     "03100332311333202013",
     51, 0, 0, 23, 9, 0},
    {1, 5, 9, 3, 11, 1, 150, 5, false, 50, 8, 69,
     "1022111222310220213131023002123311302",
     "131330112421014103313133433212341231",
     70, 1, 1, 18, 26, 0},
    // An 8-bit pair whose result depends on the phantom column's gap output being
    // stored as 0 (here even its score moves next to wide partners)
    {2, 9, 5, 1, 9, 1, 200, 100, true, 2, 8, 21,
     "2033000121330202100134311131204313033311103003210231113203313403303200202110231033240034233024330212414202023332003231130041112042313040302332123034331032023302300340",
     "133303012333202023401324313314244113043331101003030131330003334034020420214023103342400333",
     21, 0, 0, -1, 0, 0},
    // A zero first row must still record the query-end score before terminating.
    {1, 4, 6, 1, 6, 1, 100, 5, false, 20, 16, 0,
     "0", "1",
     0, 0, 0, 0, 1, 0},
    // 16-bit pairs that were coupled to their group; the first is the corner
    // len1=8 len2=28 h0=29 w=20 (query longer than target)
    {1, 4, 6, 1, 6, 1, 100, 5, false, 20, 16, 29,
     "30003001",
     "0002300142323301230012003002",
     29, 0, 0, 2, 8, 0},
    {1, 4, 6, 1, 6, 1, 100, 5, false, 20, 16, 29,
     "11124202",
     "0112202213232130131330123400",
     29, 0, 0, 0, 8, 0},
    {2, 7, 12, 2, 12, 1, 200, 5, false, 2, 16, 95,
     "3222310013022012121110032111131123031320221302322232110213203202332312301330113321000131131221021332122321201223131301222200230013230103201200200001103021033303032033020010320011232233003301321133203232113313121022030300133231331222120101103002233121123202223310012111223230033321320313121303030113311102213310013213022001312111013333133301013301001333310023320222111311110110303121",
     "3021331111220020130011032010131023031333020",
     97, 1, 1, 12, 42, 0},
};

/// Generated pairs for one batch: three length regimes, 0-70 % substitutions,
/// up to 5 % indels and 8 % N, an occasional negative seed score. 8-bit pairs
/// stay inside the routing envelope (len1 >= len2, h0 + len2 * a below the byte
/// ceiling).
std::vector<ExtPair> make_batch(std::mt19937_64 &rng, const ExtScoring &sc, bool asym, int width, int n)
{
    std::vector<ExtPair> v(n);
    const int mode = (int)(rng() % 3);
    for (ExtPair &p : v) {
        int len1, len2;
        if (width == 8) {
            for (;;) {
                if (mode == 0) { len2 = 1 + (int)(rng() % 150); len1 = len2 + (int)(rng() % 120); }
                else if (mode == 1) { len2 = 1 + (int)(rng() % (200 / sc.a)); len1 = len2 + (int)(rng() % 400); }
                else { len2 = 1 + (int)(rng() % 40); len1 = len2 + (int)(rng() % 10); }
                const int hmax = 250 - 2 * sc.a - len2 * sc.a;
                if (hmax < 1) continue;
                p.h0 = 1 + (int)(rng() % hmax);
                break;
            }
        } else {
            if (mode == 0) { len1 = 1 + (int)(rng() % 150); len2 = 1 + (int)(rng() % 150); }
            else if (mode == 1) { len1 = 1 + (int)(rng() % 40); len2 = len1 + (int)(rng() % 60); }
            else { len1 = 1 + (int)(rng() % 400); len2 = 1 + (int)(rng() % 250); }
            p.h0 = 1 + (int)(rng() % 400);
        }
        if (rng() % 10 == 0) p.h0 = -(int)(rng() % 30);   // --meth rescored seeds
        const unsigned mm = (unsigned)(rng() % 70), npct = (unsigned)(rng() % 9), indel = (unsigned)(rng() % 6);
        p.target.resize(len1);
        for (auto &c : p.target) c = (uint8_t)(rng() % 100 < npct ? 4 : rng() % 4);
        p.query.resize(len2);
        int t = 0;
        for (int q = 0; q < len2; q++) {
            if (rng() % 100 < indel) {
                if (rng() & 1) t++;
                else { p.query[q] = (uint8_t)(rng() % 4); continue; }
            }
            p.query[q] = t < len1 ? p.target[t] : (uint8_t)(rng() % 4);
            t++;
            if (rng() % 100 < mm) p.query[q] = (uint8_t)(rng() % 4);
            if (rng() % 100 < npct) p.query[q] = 4;
            if (asym && p.query[q] == 1 && (rng() & 1)) p.query[q] = 3;   // C->T conversions
        }
    }
    return v;
}

/// Generated batches for one kernel width: every grouping of every batch must
/// give each pair its scalar result (or, for a negative seed on the 8-bit
/// kernel, its result scored alone; see below).
void check_generated(int width, uint64_t seed, int nbatch)
{
    static const int bands[] = {0, 1, 2, 5, 10, 20, 50, 100, 124};
    static const int zdrops[] = {1, 5, 20, 50, 100, 150, 200};
    static const int bonuses[] = {0, 5, 20, 100};
    const std::vector<Kernel> kernels = host_kernels();
    REQUIRE(!kernels.empty());
    for (const Kernel &k : kernels) {
        std::mt19937_64 rng(seed);
        long pairs = 0, bad = 0;
        for (int bi = 0; bi < nbatch; bi++) {
            // Every other batch uses bwa's default scoring, where most coupled pairs
            // were found; the rest draw random scoring.
            const bool dflt = bi % 2 == 0;
            const bool asym = !dflt && rng() % 3 == 0;
            const int a = dflt ? 1 : 1 + (int)(rng() % 3), b = dflt ? 4 : 1 + (int)(rng() % 9);
            const int o_del = dflt ? 6 : (int)(rng() % 17), e_del = dflt ? 1 : 1 + (int)(rng() % 4);
            const int o_ins = dflt ? 6 : (int)(rng() % 17), e_ins = dflt ? 1 : 1 + (int)(rng() % 4);
            const int zdrop = dflt ? 100 : zdrops[rng() % 7], end_bonus = dflt ? 5 : bonuses[rng() % 4];
            const ExtScoring sc = scoring(a, b, o_del, e_del, o_ins, e_ins, zdrop, end_bonus, asym);
            const int w = bands[rng() % 9];
            const std::vector<ExtPair> batch = make_batch(rng, sc, asym, width, 1 + (int)(rng() % 120));
            const std::unique_ptr<IBandedPairWiseSW> bsw = k.make(sc);
            // The expected result is the scalar one. For a negative seed the 8-bit
            // kernels seed the byte DP with max(h0, 0) where the scalar code can
            // start from h0 < 0 (PR #528), so there the pair scored alone is the
            // reference: the grouping property still holds exactly.
            std::vector<ExtResult> want;
            for (const ExtPair &p : batch)
                want.push_back(width == 8 && p.h0 < 0 ? bwa_tests::score_bsw_batch(*bsw, {&p}, width, w)[0]
                                                      : bwa_tests::run_mem3_scalar(sc, p, w));
            std::vector<int> order(batch.size());
            for (size_t q = 0; q < order.size(); q++) order[q] = (int)q;
            // generated order, reversed, two shuffles, random sub-batches, then a
            // stable sort mirroring bsw_score_batch's order (len2 for 8-bit,
            // adaptive two-key order for 16-bit; not a call to sortPairsLen16).
            // The w > BSW8_MAX_W max-key divert is not covered, as w <= 124 here;
            // this draws nothing from rng.
            for (int g = 0; g < 6; g++) {
                if (g == 1) std::reverse(order.begin(), order.end());
                if (g == 2 || g == 3) std::shuffle(order.begin(), order.end(), rng);
                if (g == 5) {
                    for (size_t q = 0; q < order.size(); q++) order[q] = (int)q;
                    const size_t shorter_ref = std::count_if(batch.begin(), batch.end(),
                        [](const ExtPair &p) { return p.target.size() < p.query.size(); });
                    const bool len1_major = shorter_ref > batch.size() / 2;
                    std::stable_sort(order.begin(), order.end(), [&](int x, int y) {
                        const auto &a = batch[x], &b = batch[y];
                        if (width == 8) return a.query.size() < b.query.size();
                        const size_t am = len1_major ? a.target.size() : a.query.size();
                        const size_t bm = len1_major ? b.target.size() : b.query.size();
                        if (am != bm) return am < bm;
                        return len1_major ? a.query.size() < b.query.size()
                                          : a.target.size() < b.target.size();
                    });
                }
                size_t s = 0;
                while (s < order.size()) {
                    const size_t len = g == 4 ? 1 + rng() % 40 : order.size();
                    std::vector<const ExtPair *> sub;
                    for (size_t q = s; q < std::min(order.size(), s + len); q++) sub.push_back(&batch[order[q]]);
                    const std::vector<ExtResult> got = bwa_tests::score_bsw_batch(*bsw, sub, width, w);
                    const bool stops = bwa_tests::bsw8_may_stop(*bsw, width);
                    for (size_t q = 0; q < sub.size(); q++) {
                        const int id = order[s + q];
                        pairs++;
                        if (bwa_tests::same_result(got[q], want[id], sc.pen_clip, stops)) continue;
                        if (bad++ < 5)
                            MESSAGE(k.name << " getScores" << width << " batch " << bi << " grouping " << g
                                           << ": " << show(got[q]) << " vs expected " << show(want[id])
                                           << " (len1=" << batch[id].target.size() << " len2="
                                           << batch[id].query.size() << " h0=" << batch[id].h0 << " w=" << w
                                           << ")");
                    }
                    s += sub.size();
                }
            }
            // a sample of the batch next to wide partners
            for (size_t q = 0; q < batch.size() && q < 2; q++)
                bad += check_against_partners(*bsw, k.name, sc, batch[q], width, w, want[q], rng);
        }
        MESSAGE(k.name << " getScores" << width << ": " << pairs << " pair-scorings, " << bad << " disagreements");
        CHECK(pairs > (width == 8 ? 3000 : 2000));   // the generator did not collapse
        CHECK(bad == 0);
    }
}

/// Pairs that drift to opposite diagonals: a query with a long insertion (its path runs right of
/// the main diagonal, at offset +gap) or a long deletion (left of it, at -gap), with gaps cheap
/// enough to follow for the lanes that can afford them. Mixed in one group, the surviving lanes
/// narrow their bands to disjoint offset ranges, so the masked cell bodies (and their H-band
/// test) run on lanes whose bands do not overlap -- disjoint-diagonal coverage on top of the
/// generated batches above. 8-bit pairs stay inside the routing envelope.
std::vector<ExtPair> make_staggered(std::mt19937_64 &rng, int n)
{
    std::vector<ExtPair> v(n);
    for (int k = 0; k < n; k++) {
        ExtPair &p = v[k];
        const int gap = 25 + (int)(rng() % 30), at = 10 + (int)(rng() % 20);
        const int len2 = 120 + (int)(rng() % 60);
        p.h0 = 1 + (int)(rng() % 40);
        p.target.resize(len2 + gap + 40);
        for (auto &c : p.target) c = (uint8_t)(rng() % 4);
        p.query.clear();
        if (k & 1) {   // insertion: `gap` extra query bases at `at`
            p.query.assign(p.target.begin(), p.target.begin() + at);
            for (int q = 0; q < gap; q++) p.query.push_back((uint8_t)(rng() % 4));
            p.query.insert(p.query.end(), p.target.begin() + at, p.target.begin() + (len2 - gap));
        } else {       // deletion: the query skips `gap` target bases at `at`
            p.query.assign(p.target.begin(), p.target.begin() + at);
            p.query.insert(p.query.end(), p.target.begin() + at + gap, p.target.begin() + at + gap + (len2 - at));
        }
        for (auto &c : p.query)
            if (rng() % 100 < 2) c = (uint8_t)(rng() % 4);
    }
    return v;
}

} // namespace

TEST_CASE("bandedSWA lane independence: formerly coupled pairs score their scalar result in any group"
          * doctest::test_suite("unit/bandedswa")) {
    const std::vector<Kernel> kernels = host_kernels();
    REQUIRE(!kernels.empty());
    for (const Kernel &k : kernels) {
        std::mt19937_64 rng(0x1A9E5EEDull);
        int bad = 0;
        for (const Directed &d : kDirected) {
            const ExtScoring sc = scoring(d.a, d.b, d.o_del, d.e_del, d.o_ins, d.e_ins, d.zdrop, d.end_bonus, d.asym);
            ExtPair p;
            p.target = digits(d.ref);
            p.query = digits(d.qry);
            p.h0 = d.h0;
            ExtResult pinned;
            pinned.score = d.score; pinned.tle = d.tle; pinned.qle = d.qle;
            pinned.gscore = d.gscore; pinned.gtle = d.gtle; pinned.max_off = d.max_off;
            const ExtResult scalar = bwa_tests::run_mem3_scalar(sc, p, d.w);
            if (!(scalar == pinned)) {
                MESSAGE("scalar result " << show(scalar) << " differs from the pinned " << show(pinned));
                bad++;
            }
            const std::unique_ptr<IBandedPairWiseSW> bsw = k.make(sc);
            bad += check_against_partners(*bsw, k.name, sc, p, d.width, d.w, scalar, rng);
        }
        INFO("kernel " << k.name);
        CHECK(bad == 0);
    }
}

TEST_CASE("bandedSWA lane independence: generated 8-bit batches in any grouping"
          * doctest::test_suite("unit/bandedswa")) {
    check_generated(8, 0x1A9E0008ull, 16);
}

TEST_CASE("bandedSWA lane independence: 8-bit lanes on opposite diagonals score their scalar result"
          * doctest::test_suite("unit/bandedswa")) {
    // -A1 -B4, gap open 1 / extend 1, z-drop off in practice: every lane follows its indel and
    // stays live, so the group's bands end up staggered.
    const ExtScoring sc = scoring(1, 4, 1, 1, 1, 1, 250, 5, false);
    const std::vector<Kernel> kernels = host_kernels();
    REQUIRE(!kernels.empty());
    for (const Kernel &k : kernels) {
        std::mt19937_64 rng(0x57A66E2Dull);
        const std::unique_ptr<IBandedPairWiseSW> bsw = k.make(sc);
        long pairs = 0, bad = 0;
        for (int bi = 0; bi < 24; bi++) {
            const int w = bi % 3 == 0 ? 124 : 60 + (int)(rng() % 60);
            const std::vector<ExtPair> batch = make_staggered(rng, 16 * (1 + (int)(rng() % 4)));
            std::vector<const ExtPair *> ptrs;
            for (const ExtPair &p : batch) ptrs.push_back(&p);
            const std::vector<ExtResult> got = bwa_tests::score_bsw_batch(*bsw, ptrs, 8, w);
            const bool stops = bwa_tests::bsw8_may_stop(*bsw);
            for (size_t q = 0; q < batch.size(); q++) {
                const ExtResult want = bwa_tests::run_mem3_scalar(sc, batch[q], w);
                pairs++;
                if (bwa_tests::same_result(got[q], want, sc.pen_clip, stops)) continue;
                if (bad++ < 5)
                    MESSAGE(k.name << " batch " << bi << " pair " << q << ": " << show(got[q])
                                   << " vs scalar " << show(want) << " (w=" << w << ")");
            }
        }
        INFO("kernel " << k.name << ", " << pairs << " pairs");
        CHECK(bad == 0);
    }
}

TEST_CASE("bandedSWA lane independence: generated 16-bit batches in any grouping"
          * doctest::test_suite("unit/bandedswa")) {
    check_generated(16, 0x1A9E0016ull, 10);
}

/// A kernel copy that counts the pairs each batched entry point is handed, then forwards to
/// the real kernel: how many jobs the tier call actually scores (dedup scores each distinct
/// job once).
class CountingBsw final : public IBandedPairWiseSW {
public:
    explicit CountingBsw(std::unique_ptr<IBandedPairWiseSW> inner) : inner_(std::move(inner)) {}
    long scored = 0;   // pairs handed to getScores8 / getScores16 / scalarBandedSWAWrapper
    int calls = 0;

    int scalarBandedSWA(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int32_t w, int h0,
                        int *qle, int *tle, int *gtle, int *gscore, int *max_off) override {
        return inner_->scalarBandedSWA(qlen, query, tlen, target, w, h0, qle, tle, gtle, gscore, max_off);
    }
    void scalarBandedSWAWrapper(SeqPair *pa, uint8_t *ref, uint8_t *qer, int n, int nt, int32_t w) override {
        scored += n; calls++;
        inner_->scalarBandedSWAWrapper(pa, ref, qer, n, nt, w);
    }
    void getScores8(SeqPair *pa, uint8_t *ref, uint8_t *qer, int32_t n, uint16_t nt, int32_t w) override {
        scored += n; calls++;
        inner_->getScores8(pa, ref, qer, n, nt, w);
    }
    void getScores16(SeqPair *pa, uint8_t *ref, uint8_t *qer, int32_t n, uint16_t nt, int32_t w) override {
        scored += n; calls++;
        inner_->getScores16(pa, ref, qer, n, nt, w);
    }
    uint64_t sw_cells() const override { return inner_->sw_cells(); }
    void set_guard_overshoot(bool on) override { inner_->set_guard_overshoot(on); }
    void set_lane_band_slack(int s) override { inner_->set_lane_band_slack(s); }
    int lane_band_slack() const override { return inner_->lane_band_slack(); }
    void set_meth_cpg(int a, int b, int c) override { inner_->set_meth_cpg(a, b, c); }
    void set_lane_compaction(int g, int m) override { inner_->set_lane_compaction(g, m); }
    BswCompactCounts lane_compaction_counts() const override { return inner_->lane_compaction_counts(); }
    BswScoreDomainCounts bsw8_score_domain_counts() const override { return inner_->bsw8_score_domain_counts(); }
    void set_lane_compaction16(int g, int r) override { inner_->set_lane_compaction16(g, r); }
    BswCompactCounts lane_compaction16_counts() const override { return inner_->lane_compaction16_counts(); }
    bool lane_compaction8_ran() const override { return inner_->lane_compaction8_ran(); }

private:
    std::unique_ptr<IBandedPairWiseSW> inner_;
};

/// The 8-bit tier's real dispatch at and past the int8 band limit (BSW_EXT_CALL_8_MAX_W). Pairs
/// the 8-bit routing envelope admits at that limit go through bsw_extend_tier_call: at the
/// limit it runs getScores8; past it, it diverts to getScores16 after the diverted two-key
/// sort. The widths past the limit are the boundary probes limit + 1, limit + 3 and
/// limit + 4 (125, 127, 128: the first widths the divert takes, and the last int8 wrap
/// points), and 200, the ladder's first width past the limit at the default -w 100
/// (opt->w << 1). Every pair, read back by its (seqid, regid), must carry scalarBandedSWA's six
/// fields at that w, with extension dedup off and on. With dedup on, about one job in five
/// repeats an earlier job under a new (seqid, regid), so the copy-to-repeat path runs on the
/// n > 1 batches (a one-pair batch takes the dedup wrapper's n < 2 bypass); a counting
/// wrapper on the kernel checks that such a batch scores only its distinct jobs. getScores8 is
/// never called directly past the limit, where its int8 offsets cannot hold the band.
TEST_CASE("bandedSWA 8-bit tier dispatch past the int8 band limit gives the scalar result"
          * doctest::test_suite("unit/bandedswa")) {
    const ExtScoring sc = scoring(1, 4, 6, 1, 6, 1, 100, 5, false);
    const int lim = BSW_EXT_CALL_8_MAX_W;
    // The routing envelope must admit some pair at the limit, or the generator below finds
    // none. Only the dev A/B hook BWAMEM3_DISABLE_BSW8=1 (read once per process) may close
    // it: skip, visibly, then. Any other rejection is a routing regression, so fail.
    if (!bsw8_envelope_ok(40, 20, lim, sc.a, sc.zdrop, 10, sc.o_del, sc.e_del, sc.o_ins, sc.e_ins)) {
        const char *off = getenv("BWAMEM3_DISABLE_BSW8");
        REQUIRE_MESSAGE((off != nullptr && atoi(off) != 0),
                        "the 8-bit routing envelope rejects a pair it must admit at w = " << lim);
        MESSAGE("skipped: BWAMEM3_DISABLE_BSW8 closes the 8-bit routing envelope");
        return;
    }
    const std::vector<Kernel> kernels = host_kernels();
    REQUIRE(!kernels.empty());
    long checked = 0, dups = 0, dedup_batches = 0;
    std::mt19937_64 rng(0xD1BE7124ull);
    for (const char *dedup : {"off", "on"}) {
        const bwa_tests::ScopedDedupMode dedup_mode(dedup);
        for (int w : {lim, lim + 1, lim + 3, lim + 4, 200}) {
            for (int n : {1, 17, 63}) {   // one pair, a group plus one, several groups and a tail
                // 8-bit-admissible pairs (len1 >= len2, h0 + len2 * a in range), every
                // fifth a repeat of an earlier job under a new (seqid, regid). Lengths and
                // seeds are drawn inside the envelope at default scoring, so a rejection is
                // rare; the attempt bound keeps a closed envelope from looping.
                std::vector<ExtPair> jobs;
                std::vector<int> job_of;
                int attempts = 0;
                while ((int)job_of.size() < n) {
                    REQUIRE(++attempts < 100 * n);
                    if (!jobs.empty() && rng() % 5 == 0) {
                        job_of.push_back((int)(rng() % jobs.size()));
                        dups++;
                        continue;
                    }
                    ExtPair p;
                    const int len2 = 1 + (int)(rng() % 150), len1 = len2 + (int)(rng() % 140);
                    p.h0 = 1 + (int)(rng() % 90);
                    if (!bsw8_envelope_ok(len1, len2, lim, sc.a, sc.zdrop, p.h0, sc.o_del, sc.e_del, sc.o_ins, sc.e_ins)) continue;
                    p.target.resize(len1);
                    for (auto &c : p.target) c = (uint8_t)(rng() % 4);
                    p.query.resize(len2);
                    const unsigned mm = (unsigned)(rng() % 40);
                    for (int q = 0; q < len2; q++) {
                        p.query[q] = rng() % 100 < mm ? (uint8_t)(rng() % 4) : p.target[q];
                        if (rng() % 50 == 0) p.query[q] = 4;
                    }
                    job_of.push_back((int)jobs.size());
                    jobs.push_back(std::move(p));
                }
                std::vector<const ExtPair *> batch;
                for (int q = 0; q < n; q++) batch.push_back(&jobs[job_of[q]]);
                // The scalar oracle depends only on the job and w, not the kernel: score each
                // distinct job once and compare every kernel against the same results.
                std::vector<ExtResult> want_job;
                for (const ExtPair &p : jobs) want_job.push_back(bwa_tests::run_mem3_scalar(sc, p, w));
                for (const Kernel &k : kernels) {
                    CountingBsw bsw(k.make(sc));
                    const std::vector<ExtResult> got = bwa_tests::score_bsw_tier_call(bsw, batch, BSW_EXT_CALL_8, w);
                    const bool stops = bwa_tests::bsw8_may_stop(bsw);
                    // One kernel call; with dedup on (and n >= 2) it scores only the distinct
                    // jobs, so the scalar comparison below also covers each repeat's copied
                    // result. At this seed no two generated jobs coincide (random bases, lengths, h0).
                    const bool dedups = std::string(dedup) == "on" && n >= 2;
                    CHECK(bsw.calls == 1);
                    CHECK(bsw.scored == (dedups ? (long)jobs.size() : (long)n));
                    if (bsw.scored < n) dedup_batches++;
                    int bad = 0;
                    for (int q = 0; q < n; q++) {
                        const ExtResult &want = want_job[job_of[q]];
                        checked++;
                        if (bwa_tests::same_result(got[q], want, sc.pen_clip, stops)) continue;
                        if (bad++ < 3)
                            MESSAGE(k.name << " dedup=" << std::string(dedup) << " w=" << w << " n=" << n << " pair " << q
                                           << ": " << show(got[q]) << " vs scalar " << show(want));
                    }
                    INFO("kernel " << k.name << " dedup=" << std::string(dedup) << " w=" << w << " n=" << n);
                    CHECK(bad == 0);
                }
            }
        }
    }
    MESSAGE("8-bit tier dispatch past the int8 limit: " << checked << " pair results, " << dups
            << " repeated jobs, " << dedup_batches << " batches scoring fewer jobs than pairs");
    CHECK(dups > 0);
    CHECK(dedup_batches > 0);
}

/// Dedup scores a batch's distinct jobs in place: the pair array is partitioned into
/// [repeats | distinct jobs] by swaps, the kernel scores the distinct jobs at the back
/// (its padding lanes past the array's last pair) and each repeat takes its job's result.
/// Batch layouts that stress the partition: a repeat in the second slot (the distinct
/// job in the first slot swaps), one job repeated n times (a single distinct job, swapped
/// to the last slot), repeats only at the end (every repeat swaps), repeats spread through the
/// batch, and no repeat (scored with no swap). Through each tier call, with dedup off and
/// on, every pair must come back exactly once with its scalar result, the kernel must see
/// only the distinct jobs, and every field the kernels do not write (all but the six
/// results and `id`) must be the pair's own.
TEST_CASE("bandedSWA tier call: dedup's in-place layout keeps every pair whole"
          * doctest::test_suite("unit/bandedswa")) {
    const ExtScoring sc = scoring(1, 4, 6, 1, 6, 1, 100, 5, false);
    const int w = 50, n = 40;
    const std::vector<Kernel> kernels = host_kernels();
    REQUIRE(!kernels.empty());
    std::mt19937_64 rng(0x1D7ACE00ull);
    // A pool of distinct jobs, all inside the 8-bit envelope at w (so one pool serves every
    // tier call). Random bases, lengths and h0: no two coincide at this seed.
    std::vector<ExtPair> pool;
    while ((int)pool.size() < n) {
        ExtPair p;
        const int len2 = 1 + (int)(rng() % 100), len1 = len2 + (int)(rng() % 60);
        p.h0 = 1 + (int)(rng() % 60);
        // These fixed bounds fit the numeric 8-bit envelope regardless of the
        // dispatch-only BWAMEM3_DISABLE_BSW8 override: h0 <= 60, len2 <= 100, a = 1.
        REQUIRE(p.h0 + len2 * sc.a < 254);
        p.target.resize(len1);
        for (auto &c : p.target) c = (uint8_t)(rng() % 4);
        p.query.resize(len2);
        for (int q = 0; q < len2; q++) p.query[q] = rng() % 100 < 10 ? (uint8_t)(rng() % 4) : p.target[q];
        pool.push_back(std::move(p));
    }
    std::vector<ExtResult> want_job;
    for (const ExtPair &p : pool) want_job.push_back(bwa_tests::run_mem3_scalar(sc, p, w));

    struct Layout { const char *name; std::vector<int> job_of; };
    std::vector<Layout> layouts(5);
    layouts[0].name = "repeat in slot 1";
    layouts[1].name = "one job";
    layouts[2].name = "repeats last";
    layouts[3].name = "repeats spread";
    layouts[4].name = "no repeat";
    for (int q = 0; q < n; q++) {
        layouts[0].job_of.push_back(q == 0 ? 0 : q - 1);
        layouts[1].job_of.push_back(0);
        layouts[2].job_of.push_back(q < 30 ? q : q - 30);
        layouts[3].job_of.push_back((q * 7) % 11);
        layouts[4].job_of.push_back(q);
    }
    long checked = 0;
    for (const char *dedup : {"off", "on"}) {
        const bwa_tests::ScopedDedupMode dedup_mode(dedup);
        for (const Layout &lay : layouts) {
            std::vector<const ExtPair *> batch;
            for (int q = 0; q < n; q++) batch.push_back(&pool[lay.job_of[q]]);
            std::vector<int> jobs_used(lay.job_of);
            std::sort(jobs_used.begin(), jobs_used.end());
            const long distinct = (long)(std::unique(jobs_used.begin(), jobs_used.end()) - jobs_used.begin());
            for (BswExtCall tier : {BSW_EXT_CALL_8, BSW_EXT_CALL_16, BSW_EXT_CALL_SCALAR}) {
                for (const Kernel &k : kernels) {
                    INFO("kernel " << k.name << " dedup=" << std::string(dedup) << " layout=" << lay.name
                                   << " tier=" << (int)tier);
                    bwa_tests::BswBatch b(batch);
                    // Distinct values in the fields the kernels never write, so a pair that
                    // comes back with another pair's fields (or a stale slot) is caught.
                    for (int q = 0; q < n; q++) {
                        b.sp[q].tight_band = 1 + q;
                        b.sp[q].chain_band = 2 + q;
                        b.sp[q].ugp_walk_score = 3 + q;
                        b.sp[q].ugp_r_attempted = (uint8_t)(q & 1);
                        b.sp[q].meth_hyp = (int8_t)(q % 3 - 1);
                        b.sp[q].probe_band = (int16_t)(5 + q);
                    }
                    const std::vector<SeqPair> in(b.sp.begin(), b.sp.begin() + n);
                    std::vector<SeqPair> scratch(b.sp.size());
                    std::vector<int32_t> hist(MAX_SEQ_LEN16 + 1, 0);
                    CountingBsw bsw(k.make(sc));
                    bsw_extend_tier_call(tier, &bsw, b.sp.data(), b.ref.data(), b.qer.data(), n, w,
                                         scratch.data(), hist.data());
                    CHECK(bsw.calls == 1);
                    CHECK(bsw.scored == (std::string(dedup) == "on" ? distinct : (long)n));
                    std::vector<char> seen(n, 0);
                    int bad = 0;
                    for (int s = 0; s < n; s++) {
                        const SeqPair &p = b.sp[s];
                        const int q = p.seqid - 1000;
                        REQUIRE(q >= 0);
                        REQUIRE(q < n);
                        REQUIRE(p.regid == 7 * q + 3);
                        REQUIRE_FALSE(seen[q]);
                        seen[q] = 1;
                        const SeqPair &o = in[q];
                        CHECK(p.idr == o.idr);
                        CHECK(p.idq == o.idq);
                        CHECK(p.len1 == o.len1);
                        CHECK(p.len2 == o.len2);
                        CHECK(p.h0 == o.h0);
                        CHECK(p.tight_band == o.tight_band);
                        CHECK(p.chain_band == o.chain_band);
                        CHECK(p.ugp_walk_score == o.ugp_walk_score);
                        CHECK(p.ugp_r_attempted == o.ugp_r_attempted);
                        CHECK(p.meth_hyp == o.meth_hyp);
                        CHECK(p.probe_band == o.probe_band);
                        ExtResult got;
                        got.score = p.score; got.qle = p.qle; got.tle = p.tle; got.gtle = p.gtle;
                        got.gscore = p.gscore; got.max_off = p.max_off;
                        const ExtResult &want = want_job[lay.job_of[q]];
                        checked++;
                        if (got == want) continue;
                        if (bad++ < 3) MESSAGE("pair " << q << ": " << show(got) << " vs scalar " << show(want));
                    }
                    CHECK(bad == 0);
                }
            }
        }
    }
    MESSAGE("dedup in-place layouts: " << checked << " pair results");
}

/// Dedup groups jobs by a fingerprint and byte-compares every candidate that shares one, so
/// the byte compare alone decides which pairs share a result. Jobs from repeat windows often
/// agree at both ends of both sequences and differ only in the middle, where an ends-only
/// fingerprint cannot see the difference. This pool is built that way: every job has the same
/// first and last 40 bases of target and query, the same lengths and the same h0, and differs
/// from the others by one middle base (of the target, the query or both); three more differ
/// only in h0, in the query length or in the target length. Each job is repeated four times,
/// interleaved. With dedup on, the kernel must see each distinct job exactly once (near-equal
/// jobs are not merged, true repeats are), and every pair must come back with its own scalar
/// result, through every tier call. The real fingerprint covers every byte, so it alone would
/// already tell these jobs apart; a third pass gives every pair one fingerprint (a forced
/// collision), where only the byte compare can keep them apart and merge the repeats.
TEST_CASE("bandedSWA tier call: dedup keeps jobs apart that differ only in the middle"
          * doctest::test_suite("unit/bandedswa")) {
    const ExtScoring sc = scoring(1, 4, 6, 1, 6, 1, 100, 5, false);
    const int w = 50, len1 = 120, len2 = 90, h0 = 20, reps = 4;
    const std::vector<Kernel> kernels = host_kernels();
    REQUIRE(!kernels.empty());
    std::mt19937_64 rng(0xC0111DEull);
    ExtPair base;
    base.h0 = h0;
    base.target.resize(len1);
    for (auto &c : base.target) c = (uint8_t)(rng() % 4);
    base.query.resize(len2);
    for (int q = 0; q < len2; q++) base.query[q] = rng() % 100 < 10 ? (uint8_t)(rng() % 4) : base.target[q];
    std::vector<ExtPair> pool;
    pool.push_back(base);
    for (int k = 0; k < 6; k++) {   // one middle base of the target (positions 41..79 are middle)
        ExtPair p = base;
        p.target[45 + 5 * k] = (uint8_t)((p.target[45 + 5 * k] + 1) % 4);
        pool.push_back(p);
    }
    for (int k = 0; k < 6; k++) {   // one middle base of the query (positions 41..49)
        ExtPair p = base;
        p.query[41 + k] = (uint8_t)((p.query[41 + k] + 1 + k % 3) % 4);
        pool.push_back(p);
    }
    {   // both: the target change of k = 0 and the query change of k = 0
        ExtPair p = base;
        p.target[45] = (uint8_t)((p.target[45] + 1) % 4);
        p.query[41] = (uint8_t)((p.query[41] + 1) % 4);
        pool.push_back(p);
    }
    {   // same bases, another h0
        ExtPair p = base;
        p.h0 = h0 + 1;
        pool.push_back(p);
    }
    {   // the query one base shorter (same first 89 bases)
        ExtPair p = base;
        p.query.pop_back();
        pool.push_back(p);
    }
    {   // the target one base shorter
        ExtPair p = base;
        p.target.pop_back();
        pool.push_back(p);
    }
    const int distinct = (int)pool.size();
    // Explicit tier calls do not consult the dispatch override. The fixed
    // lengths, h0 and scoring keep every job inside the numeric 8-bit envelope.
    for (const ExtPair &p : pool)
        REQUIRE(p.h0 + (int)std::min(p.target.size(), p.query.size()) * sc.a < 254);
    for (int a = 0; a < distinct; a++)   // the pool really is distinct, and agrees at both ends
        for (int b = a + 1; b < distinct; b++) {
            const ExtPair &x = pool[a], &y = pool[b];
            REQUIRE_FALSE((x.h0 == y.h0 && x.target == y.target && x.query == y.query));
            REQUIRE(std::equal(x.target.begin(), x.target.begin() + 40, y.target.begin()));
            REQUIRE(std::equal(x.query.begin(), x.query.begin() + 40, y.query.begin()));
        }
    std::vector<ExtResult> want_job;
    for (const ExtPair &p : pool) want_job.push_back(bwa_tests::run_mem3_scalar(sc, p, w));
    std::vector<int> job_of;
    for (int r = 0; r < reps; r++)
        for (int j = 0; j < distinct; j++) job_of.push_back((j * 7 + r) % distinct);
    const int n = (int)job_of.size();
    std::vector<const ExtPair *> batch;
    for (int q = 0; q < n; q++) batch.push_back(&pool[job_of[q]]);
    long checked = 0;
    /* collide: every pair gets one fingerprint (bsw_dedup_set_fingerprint_override), so the
     * byte compare alone must keep the near-equal jobs apart and merge the true repeats. */
    struct ScopedFingerprintCollision {
        explicit ScopedFingerprintCollision(bool on) { bsw_dedup_set_fingerprint_override(on, 0x5EEDull); }
        ~ScopedFingerprintCollision() { bsw_dedup_set_fingerprint_override(false, 0); }
    };
    for (const char *dedup : {"off", "on", "on-collide"}) {
        const bool collide = std::string(dedup) == "on-collide";
        const bwa_tests::ScopedDedupMode dedup_mode(collide ? "on" : dedup);
        const ScopedFingerprintCollision collision(collide);
        for (BswExtCall tier : {BSW_EXT_CALL_8, BSW_EXT_CALL_16, BSW_EXT_CALL_SCALAR}) {
            for (const Kernel &k : kernels) {
                INFO("kernel " << k.name << " dedup=" << std::string(dedup) << " tier=" << (int)tier);
                bwa_tests::BswBatch b(batch);
                std::vector<SeqPair> scratch(b.sp.size());
                std::vector<int32_t> hist(MAX_SEQ_LEN16 + 1, 0);
                CountingBsw bsw(k.make(sc));
                bsw_extend_tier_call(tier, &bsw, b.sp.data(), b.ref.data(), b.qer.data(), n, w,
                                     scratch.data(), hist.data());
                CHECK(bsw.calls == 1);
                CHECK(bsw.scored == (std::string(dedup) == "off" ? (long)n : (long)distinct));
                std::vector<char> seen(n, 0);
                int bad = 0;
                for (int s = 0; s < n; s++) {
                    const SeqPair &p = b.sp[s];
                    const int q = p.seqid - 1000;
                    REQUIRE(q >= 0);
                    REQUIRE(q < n);
                    REQUIRE_FALSE(seen[q]);
                    seen[q] = 1;
                    const ExtPair &o = pool[job_of[q]];
                    CHECK(p.len1 == (int)o.target.size());
                    CHECK(p.len2 == (int)o.query.size());
                    CHECK(p.h0 == o.h0);
                    ExtResult got;
                    got.score = p.score; got.qle = p.qle; got.tle = p.tle; got.gtle = p.gtle;
                    got.gscore = p.gscore; got.max_off = p.max_off;
                    const ExtResult &want = want_job[job_of[q]];
                    checked++;
                    if (got == want) continue;
                    if (bad++ < 3) MESSAGE("pair " << q << " (job " << job_of[q] << "): " << show(got)
                                                   << " vs scalar " << show(want));
                }
                CHECK(bad == 0);
            }
        }
    }
    MESSAGE("dedup middle-only differences: " << checked << " pair results");
}

/// A band need never wraps: a clip slack near INT_MAX (a huge clip penalty) gives a need past every
/// width, so the pair runs at the call's w rather than at a negative band.
TEST_CASE("bandedSWA band needs: a huge slack saturates instead of wrapping"
          * doctest::test_suite("unit/bandedswa")) {
    SeqPair sp{};
    sp.probe_band = 1;
    CHECK(bsw_probe_w_need(1, INT32_MAX) == INT32_MAX);
    CHECK(bsw_probe_w_need(32767, INT32_MAX - 1) == INT32_MAX);
    CHECK(bsw_probe_w_need(-1, INT32_MAX) == INT32_MAX);   /* the NUM0 marker counts as 0 */
    CHECK(bsw_probe_w_need(5, 3) == 8);
    CHECK(bsw_lane_band(30, sp, INT32_MAX) == 30);
    SeqPair grp[2] = {sp, sp};
    CHECK(bsw_group_band(30, grp, 2, INT32_MAX) == 30);
}

/// Band needs (set_lane_band_slack), the certified probe rung's widths. With a slack set, a pair
/// whose probe_band is nonzero needs bsw_lane_band(w, pair, slack) = min(w, max(probe_band, 0) +
/// slack) and a pair with probe_band 0 needs w. The batch wrappers run each lane group at the
/// widest need among its pairs (bsw_group_band), so every pair of the group must score exactly
/// as it does alone at that width; so does the AVX2 8-bit lane-compaction driver, whose groups
/// start in call order and whose moved lanes keep their first group's width, so every AVX2
/// getScores8 result must be the group's. The other lane-compaction drivers and
/// scalarBandedSWAWrapper run each pair at its own need, so there it must score as it does
/// alone at that. Which of the two the other getScores calls take depends on the kernel copy's
/// compaction settings and the call, so each of their results must equal one of the two (directed
/// cases below require the pair's own need from the 16-bit drivers and from the NEON and
/// AVX-512BW 8-bit drivers). With
/// the slack cleared, every pair runs at w whatever its probe_band. Checked on every kernel copy
/// (the compacting variants included, at bucket widths and past the 8-bit compaction floor), both
/// widths, through scalarBandedSWAWrapper, and through the tier call with extension dedup on, where two copies of one job that differ only
/// in probe_band must not share a result. The expected widths are derived from the fixture's
/// inputs, not from the kernels' own selectors, and a directed case pins a probe_band-0 pair at w.
TEST_CASE("bandedSWA band needs: each lane scores as it does alone at its group's width"
          * doctest::test_suite("unit/bandedswa")) {
    /* The expected widths, from the fixture's inputs alone rather than bsw_lane_band /
     * bsw_group_band (which the kernels call, so a bug there would move both sides): with a
     * slack, a pair with probe_band 0 keeps w and any other needs min(w, max(probe_band, 0) +
     * slack); a group runs at the widest need of its real pairs. */
    auto own_width = [](int w, int probe_band, int slack) {
        if (slack < 0 || probe_band == 0) return w;
        const int need = (probe_band < 0 ? 0 : probe_band) + slack;
        return need < w ? need : w;
    };
    auto group_width = [&](int w, const SeqPair *p, int nreal, int slack) {
        int g = 0;
        for (int l = 0; l < nreal; l++) g = std::max(g, own_width(w, p[l].probe_band, slack));
        return g;
    };
    const std::vector<Kernel> kernels = host_kernels();
    REQUIRE(!kernels.empty());
    const ExtScoring sc = scoring(1, 4, 6, 1, 6, 1, 100, 5, false);
    std::mt19937_64 rng(0xE4A11CE5ull);
    long checked = 0, narrowed = 0, at_group = 0, at_own = 0, avx2_group = 0;
    bool have_avx2 = false;
    for (const Kernel &k : kernels) {
        const std::unique_ptr<IBandedPairWiseSW> bsw = k.make(sc);
        REQUIRE(bsw->lane_band_slack() == -1);   // off by default
        /* 8-bit lanes per group of this kernel copy (16-bit: half), as bsw_rung_group_lanes. */
        const bool avx2 = k.name.rfind("avx2", 0) == 0;
        have_avx2 |= avx2;
        const int lanes8 = k.name.rfind("avx512bw", 0) == 0 ? 64 : avx2 ? 32 : 16;
        int bad = 0;
        long tells = 0;   // this kernel copy's results that tell the group's and the pair's width apart
        for (int width : {8, 16}) {
            const int lanes = width == 8 ? lanes8 : lanes8 / 2;
            for (int w : {8, 16, 24, 30, 60}) {
                for (int slack : {0, 3, 5}) {
                    const std::vector<ExtPair> jobs = make_batch(rng, sc, false, width, 70);
                    std::vector<const ExtPair *> batch;
                    for (const ExtPair &p : jobs) batch.push_back(&p);
                    bwa_tests::BswBatch b(batch);
                    for (size_t q = 0; q < jobs.size(); q++) {
                        const unsigned r = (unsigned)(rng() % 8);
                        b.sp[q].probe_band = (int16_t)(r == 0 ? 0 : r == 1 ? -1 : 1 + (int)(rng() % (w + 6)));
                    }
                    const int n = (int)jobs.size();
                    for (int on : {1, 0}) {
                        bwa_tests::BswBatch c = b;
                        bsw->set_lane_band_slack(on ? slack : -1);
                        if (width == 8) bsw->getScores8(c.sp.data(), c.ref.data(), c.qer.data(), n, 1, w);
                        else            bsw->getScores16(c.sp.data(), c.ref.data(), c.qer.data(), n, 1, w);
                        const bool stops = bwa_tests::bsw8_may_stop(*bsw, width);
                        bsw->set_lane_band_slack(-1);
                        const std::vector<ExtResult> got = bwa_tests::read_bsw_results(
                            c.sp, batch, "getScores", [](const SeqPair &p) { return p.id; });
                        for (int q = 0; q < n; q++) {
                            /* the pair's own need, and its group's width in call order */
                            const int wl = own_width(w, b.sp[q].probe_band, on ? slack : -1);
                            const int g0 = q / lanes * lanes;
                            const int wg = group_width(w, b.sp.data() + g0, std::min(lanes, n - g0), on ? slack : -1);
                            REQUIRE(wl <= wg);
                            REQUIRE(wg <= w);
                            narrowed += wg < w;
                            const ExtResult want_g = bwa_tests::score_bsw_batch(*bsw, {batch[q]}, width, wg)[0];
                            const bool stops_g = bwa_tests::bsw8_may_stop(*bsw, width);
                            const ExtResult want_l = wl == wg ? want_g
                                                              : bwa_tests::score_bsw_batch(*bsw, {batch[q]}, width, wl)[0];
                            const bool stops_l = wl == wg ? stops_g : bwa_tests::bsw8_may_stop(*bsw, width);
                            /* every call that may have stopped a lane relaxes the comparisons it is in */
                            const bool rel_g = stops || stops_g, rel_l = stops || stops_l;
                            /* whether the result can tell the two widths apart under those comparisons */
                            const bool differ = !bwa_tests::same_result(want_g, want_l, sc.pen_clip, rel_g || rel_l);
                            checked++;
                            /* AVX2 getScores8 (plain wrapper or compaction driver): the group's width only */
                            const bool group_only = avx2 && width == 8;
                            if (bwa_tests::same_result(got[q], want_g, sc.pen_clip, rel_g)) {
                                at_group += differ;
                                avx2_group += group_only && differ;
                                tells += differ;
                                continue;
                            }
                            if (!group_only && bwa_tests::same_result(got[q], want_l, sc.pen_clip, rel_l)) { at_own++; tells++; continue; }
                            if (bad++ < 3)
                                MESSAGE(k.name << " getScores" << width << " w=" << w << " slack=" << (on ? slack : -1)
                                               << " probe_band=" << b.sp[q].probe_band << " own w=" << wl
                                               << " group w=" << wg << ": " << show(got[q]) << " vs alone "
                                               << show(want_g) << " / " << show(want_l));
                        }
                    }
                }
            }
        }
        /* scalarBandedSWAWrapper honours the slack too. */
        {
            const std::vector<ExtPair> jobs = make_batch(rng, sc, false, 16, 40);
            std::vector<const ExtPair *> batch;
            for (const ExtPair &p : jobs) batch.push_back(&p);
            bwa_tests::BswBatch c(batch);
            for (size_t q = 0; q < jobs.size(); q++) c.sp[q].probe_band = (int16_t)(rng() % 20);
            bsw->set_lane_band_slack(4);
            bsw->scalarBandedSWAWrapper(c.sp.data(), c.ref.data(), c.qer.data(), (int)jobs.size(), 1, 30);
            bsw->set_lane_band_slack(-1);
            for (size_t q = 0; q < jobs.size(); q++) {
                const ExtResult want = bwa_tests::run_mem3_scalar(sc, jobs[q], own_width(30, c.sp[q].probe_band, 4));
                ExtResult o;
                o.score = c.sp[q].score; o.qle = c.sp[q].qle; o.tle = c.sp[q].tle;
                o.gtle = c.sp[q].gtle; o.gscore = c.sp[q].gscore; o.max_off = c.sp[q].max_off;
                checked++;
                if (!(o == want) && bad++ < 3)
                    MESSAGE(k.name << " scalarBandedSWAWrapper pair " << q << ": " << show(o) << " vs " << show(want));
            }
        }
        INFO("kernel " << k.name);
        CHECK(bad == 0);
        CHECK(tells > 0);   // non-vacuity on every kernel copy, not only AVX2 getScores8
    }
    MESSAGE("band needs: " << checked << " pair results, " << narrowed << " in a group below the call's w, "
                           << at_group << " that show the group's width (" << avx2_group << " on AVX2 getScores8), "
                           << at_own << " that show the pair's own");
    CHECK(narrowed > 0);
    if (have_avx2) CHECK(avx2_group > 0);   // non-vacuity: some AVX2 8-bit result tells the two widths apart

    /* Dedup: one job twice, at probe bands 1 and 20 (needs 6 and 25 at slack 5), its query
     * missing 8 target bases, so the two widths give different results. The copies must be
     * scored separately: the second must have run at 25, and the first at 6 (its own need) or
     * 25 (the need of the group the two share), never the reverse. */
    ExtPair p;
    p.h0 = 30;
    p.target.resize(90);
    for (auto &c : p.target) c = (uint8_t)(rng() % 4);
    p.query.assign(p.target.begin(), p.target.begin() + 30);
    p.query.insert(p.query.end(), p.target.begin() + 38, p.target.begin() + 70);
    /* probe_band 0 means "no probe band": the pair keeps the call's w whatever the slack. The
     * job misses 8 target bases, so width 5 (the slack alone) and width 30 differ; alone and
     * beside a pair that needs only 6, through each width's batch call and through
     * scalarBandedSWAWrapper, it must score at 30. */
    {
        const ExtResult at5 = bwa_tests::run_mem3_scalar(sc, p, 5);
        const ExtResult at30 = bwa_tests::run_mem3_scalar(sc, p, 30);
        REQUIRE(!(at5 == at30));   // non-vacuity: the two widths differ on this job
        for (const Kernel &k : kernels) {
            const std::unique_ptr<IBandedPairWiseSW> raw = k.make(sc);
            for (int call : {8, 16, 0}) {   // 0: scalarBandedSWAWrapper
                for (int n : {1, 2}) {
                    bwa_tests::BswBatch c(std::vector<const ExtPair *>((size_t) n, &p));
                    c.sp[0].probe_band = 0;
                    if (n == 2) c.sp[1].probe_band = 1;   // needs 6: no wider than the zero-band pair's 30
                    raw->set_lane_band_slack(5);
                    if (call == 8)       raw->getScores8(c.sp.data(), c.ref.data(), c.qer.data(), n, 1, 30);
                    else if (call == 16) raw->getScores16(c.sp.data(), c.ref.data(), c.qer.data(), n, 1, 30);
                    else                 raw->scalarBandedSWAWrapper(c.sp.data(), c.ref.data(), c.qer.data(), n, 1, 30);
                    raw->set_lane_band_slack(-1);
                    const std::vector<ExtResult> got0 = bwa_tests::read_bsw_results(
                        c.sp, std::vector<const ExtPair *>((size_t) n, &p), "zero probe band",
                        [](const SeqPair &sp) { return sp.id; });
                    INFO("kernel " << k.name << " call " << call << " of " << n << " pair(s): "
                                   << show(got0[0]) << " vs " << show(at30));
                    CHECK(got0[0] == at30);
                }
            }
        }
    }

    const std::vector<const ExtPair *> two = {&p, &p};
    for (const Kernel &k : kernels) {
        const bwa_tests::ScopedDedupMode dedup_mode("on");
        CountingBsw bsw(k.make(sc));
        bwa_tests::BswBatch b(two);
        b.sp[0].probe_band = 1;
        b.sp[1].probe_band = 20;
        std::vector<SeqPair> scratch(b.sp.size());
        std::vector<int32_t> hist(MAX_SEQ_LEN16 + 1, 0);
        bsw.set_lane_band_slack(5);
        bsw_extend_tier_call(BSW_EXT_CALL_16, &bsw, b.sp.data(), b.ref.data(), b.qer.data(), 2, 30,
                             scratch.data(), hist.data());
        bsw.set_lane_band_slack(-1);
        const std::vector<ExtResult> got = bwa_tests::read_bsw_results(b.sp, two, "bsw_extend_tier_call",
            [](const SeqPair &q) { const int i = q.seqid - 1000; return q.regid == 7 * i + 3 ? i : -1; });
        const ExtResult narrow = bwa_tests::run_mem3_scalar(sc, p, 6);
        const ExtResult wide = bwa_tests::run_mem3_scalar(sc, p, 25);
        INFO("kernel " << k.name << ": " << show(got[0]) << " / " << show(got[1]) << " vs "
                       << show(narrow) << " / " << show(wide));
        REQUIRE(!(narrow == wide));   // non-vacuity: the two widths differ on this job
        CHECK(bsw.scored == 2);       // the two copies are scored separately
        CHECK((got[0] == narrow || got[0] == wide));
        CHECK(got[1] == wide);
        /* The group's width, directly: the two copies in one lane group both run at 25, the
         * wider need, and the first copy on its own runs at 6. That includes the AVX2
         * getScores8, which with lane compaction on (its default) sends this call through its
         * driver. */
        for (int width : {8, 16}) {
            const std::unique_ptr<IBandedPairWiseSW> raw = k.make(sc);
            for (int n : {2, 1}) {
                bwa_tests::BswBatch c(std::vector<const ExtPair *>(two.begin(), two.begin() + n));
                c.sp[0].probe_band = 1;
                if (n == 2) c.sp[1].probe_band = 20;
                raw->set_lane_band_slack(5);
                if (width == 8) raw->getScores8(c.sp.data(), c.ref.data(), c.qer.data(), n, 1, 30);
                else            raw->getScores16(c.sp.data(), c.ref.data(), c.qer.data(), n, 1, 30);
                const bool stops = bwa_tests::bsw8_may_stop(*raw, width);
                raw->set_lane_band_slack(-1);
                INFO("getScores" << width << " of " << n << " pair(s)");
                for (int q = 0; q < n; q++)
                    CHECK(bwa_tests::same_result(bwa_tests::ext_result_of(c.sp[q]), (n == 2 ? wide : narrow), sc.pen_clip, stops));
            }
        }
        /* The 16-bit lane-compaction driver runs each pair at its own need, not its group's:
         * two full lane groups of the job, the first copy at need 6 and the rest at 25, so the
         * plain wrapper would run the first copy at its group's 25. With compaction on the
         * driver must run (its superblock count grows) and score the first copy at 6; with it
         * off the plain wrapper scores it at 25, so the two results tell the paths apart. The
         * SSE and AVX copies have no 16-bit driver. */
        if (k.name.rfind("neon", 0) == 0 || k.name.rfind("avx2", 0) == 0 || k.name.rfind("avx512bw", 0) == 0) {
            const int lanes16 = k.name.rfind("avx512bw", 0) == 0 ? 32 : k.name.rfind("avx2", 0) == 0 ? 16 : 8;
            const int n = 2 * lanes16;
            for (int groups : {2, 0}) {
                const std::unique_ptr<IBandedPairWiseSW> raw = k.make(sc);
                raw->set_lane_compaction16(groups, BSW16_COMPACT_ROWS_DEFAULT);
                const std::vector<const ExtPair *> copies((size_t) n, &p);
                bwa_tests::BswBatch c(copies);
                for (int q = 0; q < n; q++) c.sp[q].probe_band = (int16_t) (q == 0 ? 1 : 20);
                const uint64_t sb0 = raw->lane_compaction16_counts().superblocks;
                raw->set_lane_band_slack(5);
                raw->getScores16(c.sp.data(), c.ref.data(), c.qer.data(), n, 1, 30);
                raw->set_lane_band_slack(-1);
                INFO("getScores16 of " << n << " pairs, 16-bit compaction groups " << groups);
                CHECK((raw->lane_compaction16_counts().superblocks > sb0) == (groups > 0));
                const std::vector<ExtResult> got16 = bwa_tests::read_bsw_results(
                    c.sp, copies, "getScores16", [](const SeqPair &sp) { return sp.id; });
                for (int q = 0; q < n; q++) {
                    INFO("pair " << q << ": " << show(got16[q]));
                    CHECK(got16[q] == (q == 0 && groups > 0 ? narrow : wide));
                }
            }
        }
        /* The same for the NEON and AVX-512BW 8-bit lane-compaction drivers, which also run each
         * pair at its own need: two full 8-bit lane groups, compaction on at every width (min w
         * 0, so the call's w of 30 qualifies), the driver must run and score the first copy at 6;
         * with compaction off the plain wrapper scores it at its group's 25. (The AVX2 8-bit
         * driver runs a group at its widest need, checked above.) */
        if (k.name.rfind("neon", 0) == 0 || k.name.rfind("avx512bw", 0) == 0) {
            const int lanes8 = k.name.rfind("avx512bw", 0) == 0 ? 64 : 16;
            const int n = 2 * lanes8;
            for (int groups : {2, 0}) {
                const std::unique_ptr<IBandedPairWiseSW> raw = k.make(sc);
                raw->set_lane_compaction(groups, 0);
                const std::vector<const ExtPair *> copies((size_t) n, &p);
                bwa_tests::BswBatch c(copies);
                for (int q = 0; q < n; q++) c.sp[q].probe_band = (int16_t) (q == 0 ? 1 : 20);
                const uint64_t sb0 = raw->lane_compaction_counts().superblocks;
                raw->set_lane_band_slack(5);
                raw->getScores8(c.sp.data(), c.ref.data(), c.qer.data(), n, 1, 30);
                const bool stops = bwa_tests::bsw8_may_stop(*raw, 8);
                raw->set_lane_band_slack(-1);
                INFO("getScores8 of " << n << " pairs, 8-bit compaction groups " << groups);
                CHECK((raw->lane_compaction_counts().superblocks > sb0) == (groups > 0));
                const std::vector<ExtResult> got8 = bwa_tests::read_bsw_results(
                    c.sp, copies, "getScores8", [](const SeqPair &sp) { return sp.id; });
                for (int q = 0; q < n; q++) {
                    INFO("pair " << q << ": " << show(got8[q]));
                    /* as the callers read it: the exact lane stop may leave a clipped lane's gscore / gtle */
                    CHECK(bwa_tests::same_result(got8[q], (q == 0 && groups > 0 ? narrow : wide), sc.pen_clip, stops));
                }
            }
        }
    }
}

/// A lane moved into a lane group can widen the group's width (the moved lane keeps its band,
/// which may be wider). The lanes already in that group must still score as they do alone at
/// their own group's width: the wider scan must not reach a column of theirs that their width
/// left out. One AVX2 superblock of two groups. Group 0 holds 31 long pairs at band need 5 and
/// one short pair, which ends early and leaves a hole; pair 0 (resident in group 0) needs a
/// 6-base query insertion, which band 5 cannot reach and one more column on the right can.
/// Group 1 holds one long pair at need 20 and 31 short pairs; once they end, the AVX2 driver
/// moves that long lane into group 0's hole, widening group 0 to 20. That pair (32) needs a
/// 10-base query insertion, which band 5 cannot reach and band 20 can, so it must keep its own
/// band through the move: scoring it at the group-0 width it lands in would show.
TEST_CASE("bandedSWA band needs: a lane moved into a group does not widen the group's resident lanes"
          * doctest::test_suite("unit/bandedswa")) {
    const ExtScoring sc = scoring(1, 4, 6, 1, 6, 1, 100, 5, false);
    std::mt19937_64 rng(0xB0A2D51Dull);
    auto bases = [&](int n) { std::vector<uint8_t> v((size_t) n); for (auto &c : v) c = (uint8_t)(rng() % 4); return v; };
    std::vector<ExtPair> jobs(64);
    for (int q = 0; q < 64; q++) {
        ExtPair &p = jobs[q];
        p.h0 = 20;
        const bool short_pair = q == 31 || (q >= 33);
        p.target = bases(short_pair ? 8 : 90);
        p.query.assign(p.target.begin(), p.target.end() - (short_pair ? 0 : 10));
    }
    {   /* pair 0: the query has 6 bases the target lacks, after its 30th */
        std::vector<uint8_t> &qv = jobs[0].query;
        const std::vector<uint8_t> ins = bases(6);
        qv.assign(jobs[0].target.begin(), jobs[0].target.begin() + 30);
        qv.insert(qv.end(), ins.begin(), ins.end());
        qv.insert(qv.end(), jobs[0].target.begin() + 30, jobs[0].target.begin() + 70);
    }
    {   /* pair 32: the query has 10 bases the target lacks, after its 30th */
        std::vector<uint8_t> &qv = jobs[32].query;
        const std::vector<uint8_t> ins = bases(10);
        qv.assign(jobs[32].target.begin(), jobs[32].target.begin() + 30);
        qv.insert(qv.end(), ins.begin(), ins.end());
        qv.insert(qv.end(), jobs[32].target.begin() + 30, jobs[32].target.begin() + 80);
    }
    std::vector<const ExtPair *> batch;
    for (const ExtPair &p : jobs) batch.push_back(&p);
    long checked = 0;
    for (const Kernel &k : host_kernels()) {
        if (k.name.rfind("avx2", 0) != 0 || k.name.find("lane compaction off") != std::string::npos) continue;
        const std::unique_ptr<IBandedPairWiseSW> bsw = k.make(sc);
        bwa_tests::BswBatch c(batch);
        for (int q = 0; q < 64; q++) c.sp[q].probe_band = (int16_t)(q == 32 ? 20 : 5);
        const BswCompactCounts before = bsw->lane_compaction_counts();
        bsw->set_lane_band_slack(0);
        bsw->getScores8(c.sp.data(), c.ref.data(), c.qer.data(), 64, 1, 31);   // 31: the compaction floor
        const bool stops = bwa_tests::bsw8_may_stop(*bsw);
        bsw->set_lane_band_slack(-1);
        const BswCompactCounts after = bsw->lane_compaction_counts();
        const std::vector<ExtResult> got = bwa_tests::read_bsw_results(
            c.sp, batch, "getScores8", [](const SeqPair &p) { return p.id; });
        /* `q` scored alone at band `w`, and whether that call may have stopped it on the clip bound */
        auto alone = [&](int q, int w, bool *alone_stops) {
            const ExtResult r = bwa_tests::score_bsw_batch(*bsw, {batch[q]}, 8, w)[0];
            *alone_stops = bwa_tests::bsw8_may_stop(*bsw);
            return r;
        };
        bool s5 = false, s6 = false;
        const ExtResult at5 = alone(0, 5, &s5);
        const ExtResult at6 = alone(0, 6, &s6);
        INFO("kernel " << k.name << ": pair 0 " << show(got[0]) << " vs alone at 5 " << show(at5)
                       << ", at 6 " << show(at6));
        REQUIRE(!(at5 == at6));               // non-vacuity: one more column changes pair 0
        /* ... in a field the callers read, so the relaxed comparison below can tell them apart */
        REQUIRE(!bwa_tests::same_for_caller(at5, at6, sc.pen_clip));
        REQUIRE(after.moves > before.moves);  // non-vacuity: the wide lane was moved
        /* as the callers read it where a call may have stopped lanes: the exact lane stop may leave a
         * clipped lane's gscore / gtle at the stop */
        CHECK(bwa_tests::same_result(got[0], at5, sc.pen_clip, stops || s5));
        for (int q = 1; q < 64; q++) {
            if (q == 32) continue;
            bool sq = false;
            const ExtResult want = alone(q, 5, &sq);
            CHECK(bwa_tests::same_result(got[q], want, sc.pen_clip, stops || sq));
        }
        /* the scalar kernel, an oracle independent of the AVX2 driver (it never stops a lane) */
        const ExtResult moved_at5 = bwa_tests::run_mem3_scalar(sc, jobs[32], 5);
        const ExtResult moved_at20 = bwa_tests::run_mem3_scalar(sc, jobs[32], 20);
        INFO("pair 32 " << show(got[32]) << " vs alone at 5 " << show(moved_at5) << ", at 20 "
                        << show(moved_at20));
        REQUIRE(!(moved_at5 == moved_at20));   // non-vacuity: the moved pair's width shows
        /* ... in a field the callers read, so the relaxed comparison below can tell them apart */
        REQUIRE(!bwa_tests::same_for_caller(moved_at5, moved_at20, sc.pen_clip));
        CHECK(bwa_tests::same_result(got[32], moved_at20, sc.pen_clip, stops));
        checked++;
    }
    if (checked == 0) MESSAGE("moved-lane widening: no AVX2 lane-compacting kernel on this CPU; not checked here");
    else              MESSAGE("moved-lane widening: " << checked << " AVX2 compacting kernel copies");
}

#endif // HAVE_BSW_VECTOR_8_16

/// The dedup fingerprint reads every byte of both sequences at every length: changing any one
/// byte of the target or the query changes it (a byte the fold skipped would put all the jobs
/// that differ only there on one candidate chain, each costing a byte compare). Also h0 and
/// each length. Correctness does not depend on this (every candidate is byte-compared); how
/// few candidates are compared does.
TEST_CASE("extension dedup fingerprint: every byte, h0 and both lengths change it"
          * doctest::test_suite("unit/bandedswa")) {
    std::vector<uint8_t> base(300);
    for (size_t i = 0; i < base.size(); i++) base[i] = (uint8_t)(i * 7 % 5);
    long checked = 0;
    for (int n = 0; n <= (int)base.size(); n++) {
        const int m = n < 40 ? n : 40;   // the other sequence: a short prefix
        for (int swap = 0; swap < 2; swap++) {
            auto fp = [&](const uint8_t *s, int h0) {
                return swap ? bsw_job_fingerprint(base.data(), m, s, n, h0)
                            : bsw_job_fingerprint(s, n, base.data(), m, h0);
            };
            const uint64_t h = fp(base.data(), 3);
            CHECK(fp(base.data(), 4) != h);
            CHECK(fp(base.data(), -3) != h);
            for (int i = 0; i < n; i++) {
                std::vector<uint8_t> v(base.begin(), base.begin() + n);
                v[i] ^= 1;
                INFO("n=" << n << " i=" << i << " swap=" << swap);
                CHECK(fp(v.data(), 3) != h);
                checked++;
            }
        }
        if (n > 0) {   // same bytes, one length shorter: target, then query
            CHECK(bsw_job_fingerprint(base.data(), n - 1, base.data(), m, 3)
                  != bsw_job_fingerprint(base.data(), n, base.data(), m, 3));
            CHECK(bsw_job_fingerprint(base.data(), m, base.data(), n - 1, 3)
                  != bsw_job_fingerprint(base.data(), m, base.data(), n, 3));
        }
    }
    MESSAGE("dedup fingerprint: " << checked << " single-byte changes");
}
