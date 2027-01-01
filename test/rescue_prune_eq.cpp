/* Equivalence check for the SIMD rescue-pruning filter this build compiles in (NEON on aarch64,
 * src/rescue_prune_neon.h; the SSE4.1 / SSSE3 port on x86 AVX2 builds, src/rescue_prune_x86.h)
 * against the scalar filter, through the public rescue_prune_window() API.
 *
 * For every job, at a threshold minsc that varies per job (dumps: 19, 5, 10, 15, 25, 32 in turn;
 * fuzz: 19 half of the time, else 5-40): the SIMD path must return the scalar path's (kind, hb, he),
 * and on a SIMD B2 its view must carry that minsc and the scoring's bound constants and match the
 * scalar arrays -- cnt and minrow (where cnt > 0) on [0, nd), bnd16 == base + fwd + bwd -
 * weight(cnt), the mw / hw bits (bnd >= minsc, and cnt > 0) on [0, nd) and clear on [nd, nd + 64),
 * which band planning reads as whole 64-diagonal words -- and its component list (runs of
 * bnd >= minsc with a hit: a, b, ub, i0, dmax) with its count. The scoring varies too: the default
 * half of the time, else one of SCORINGS (c = 2, a = 2 and 3, large gap opens, split gap costs, and
 * scorings that admit K-mers of 6 to 8), through rescue_prune_params; the scalar reference's tables
 * are cleared in full every 64 jobs, so the wrapper's scalar filter, which resets only the codes the
 * previous query touched, is checked against a clean one. A diagonal with a * cnt <= g
 * weighs as much as one without a hit, so hw must come from cnt. Half of the jobs run twice in a row, the second time from a
 * copy of the bytes in other buffers, which exercises the filter's repeat memo: the repeat must
 * return the same decision and view as the first call, and must not answer the same job at another
 * threshold or scoring. A share of the jobs runs under the --meth relation (set_meth_rel, relx T or
 * A), some of them three times in a row with the other hypothesis in between on identical bytes (the
 * query caches and the memo must key on relx), and the fuzz adds long T- or A-rich mates that exceed
 * the relation's entry cap (FULL on both sides).
 *
 *   rescue_prune_eq fuzz <n> <seed>   n generated jobs (repeats, low complexity, N, tiny and long
 *                                     windows, windows with more components than the filter stores,
 *                                     hit-gate values), each sometimes followed by near-repeats the
 *                                     memo must not match (a prefix of the window, its last base
 *                                     changed)
 *   rescue_prune_eq dump <files...>   jobs from rescue_band_harness dumps (int32 len1, len2; ref;
 *                                     query), each at the hull (400) and banded (1000) gates and
 *                                     with the gate open
 *
 * Exit status 1 on any disagreement, and when no job took the SIMD path (a vacuous run), or, in a
 * fuzz run, when the relation's jobs, or the jobs at some K from 6 to 8 (exact or under the relation),
 * never did. Needs a SIMD
 * filter: aarch64, or x86 built with arch=avx2 / arch=avx512bw; elsewhere rescue_prune_window() is
 * the scalar filter itself. Build: make rescue-prune-eq.
 *
 * RPE_NEGATIVE_CONTROL=1 shifts the scalar filter's hb by one on the first B2 job, so a working
 * check must report a MISMATCH and exit 1; CI runs it first to prove the comparison still bites. */
#define RESCUE_PRUNE_TRACE_WIDE 1   // the x86 core records the wider stages it ran
#include "../src/rescue_prune.h"
#include "../src/rescue_env.h"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#if !RESCUE_PRUNE_HAVE_SIMD
#error "rescue_prune_eq checks the SIMD rescue filter: build on aarch64, or on x86 with arch=avx2 or arch=avx512bw"
#endif

namespace {

using rescue_prune_neon::Comp;

/* Scorings (a, b, o_del, e_del, o_ins, e_ins, k_max), at minsc = k a: K = 5 ones, and ones admitting
 * K > 5 at k_max 6-8, which both SIMD filters take, with exact matching and under the relation. */
const int SCORINGS[][7] = {
    {1, 4, 8, 2, 8, 2, 5},       // -O 8 -E 2: c = 2
    {1, 4, 6, 2, 6, 2, 5},       // -E 2: c = 2
    {1, 6, 6, 1, 6, 1, 5},       // -B 6
    {1, 9, 16, 1, 16, 1, 5},     // -x intractg: tail offset 12
    {2, 8, 12, 2, 12, 2, 5},     // -A 2 scaled: a = 2, c = 2
    {1, 4, 6, 1, 7, 2, 5},       // -O 6,7 -E 1,2
    {1, 4, 6, 1, 5, 1, 5},       // -O 6,5: g = 1, every other constant but the base the default's
    {1, 4, 6, 1, 4, 1, 5},       // -O 6,4: g = 0
    {3, 12, 18, 3, 18, 3, 5},    // a = 3
    {1, 4, 6, 200, 6, 200, 5},   // -E 200: c = 200, past the int16 headroom on short windows (FALLBACK)
    {1, 6, 6, 1, 6, 1, 8},       // -B 6: K = 7
    {1, 9, 16, 1, 16, 1, 8},     // -x intractg: K = 8
    {1, 8, 6, 1, 6, 1, 6},       // -B 8 at k_max 6: K = 6
    {2, 16, 16, 2, 16, 2, 8},    // -A 2 -B 16 -O 16 -E 2: a = 2, K = 8
};
const int NSCORINGS = (int)(sizeof SCORINGS / sizeof SCORINGS[0]);

/* The default scoring at threshold k (which < 0), or SCORINGS[which] at minsc = k a. */
rescue_prune_params scoring(int which, int k)
{
    if (which < 0) return rescue_prune_params::defaults(k);
    const int *x = SCORINGS[which];
    return rescue_prune_params::from(x[0], x[1], x[2], x[3], x[4], x[5], k * x[0], 5, x[6]);
}

/* Whether the SIMD filter decides a and b alike: the same threshold, relation and bound weights.
 * The decision depends on nothing else of the scoring (-B 6 decides as the default does), so the
 * memo may answer across such a change. */
bool same_filter(const rescue_prune_params &a, const rescue_prune_params &b)
{
    return a.minsc == b.minsc && a.relx == b.relx && a.simd_wt() == b.simd_wt();
}

struct Stats {
    long jobs = 0, simd = 0, over_cap = 0, repeats = 0, memo_hits = 0, bad = 0, kind[3] = {0, 0, 0}, rel = 0,
         rel_b2 = 0, rel_simd = 0, wide = 0, wide_simd = 0;
    /* Per wide-mode rotation slot, over the first runs of K = 5 jobs that the core ran (memo hits
     * excluded): jobs, SIMD B2 decisions, the XW_* stages the slot asked for and those that ran. */
    long wslot_jobs[4] = {0}, wslot_simd[4] = {0};
    int wslot_mode[4] = {0}, wslot_ran[4] = {0};
    long kjobs[9] = {0}, ksimd[9] = {0};     // exact-matching jobs and SIMD B2 decisions per K (K > 5)
    long rkjobs[9] = {0}, rksimd[9] = {0};   // ... and the same under the relation
};

/* The scalar fields of two views of one job. Their arrays alias the same per-thread scratch, so
 * comparing the pointers would prove nothing; the contents are checked against the scalar filter
 * by check_view on every call, the repeat included. */
bool same_view(const rescue_prune_view &a, const rescue_prune_view &b)
{
    return a.nd == b.nd && a.off == b.off && a.minsc == b.minsc && a.base == b.base && a.a == b.a && a.c == b.c && a.g == b.g
           && a.ncomp == b.ncomp && a.ncomp_stored == b.ncomp_stored;
}

/* The SIMD view v of a B2 decision under p against the scalar filter's arrays in r for the same job. */
bool check_view(int len1, int len2, const rescue_prune_params &p, const rescue_prune_view &v,
                const rescue_prune_scratch &r, std::string &why)
{
    const int minsc = p.minsc;
    const rescue_prune_view sv = rescue_prune_scalar_view(r, len1, len2, p);
    const int nd = sv.nd;
    if (v.nd != nd || v.off != sv.off) { why = "nd / off"; return false; }
    if (v.minsc != minsc) { why = "view minsc " + std::to_string(v.minsc); return false; }
    if (v.base != p.base() || v.a != p.a || v.c != p.c || v.g != p.g) { why = "view bound constants"; return false; }
    if (!v.mw || !v.hw || !v.comps || v.ncomp < 0) { why = "SIMD view incomplete"; return false; }
    auto bit = [](const uint64_t *w, int x) { return (int)(w[x >> 6] >> (x & 63) & 1); };
    auto bnd = [&](int x) { return p.base() + r.fwd[x] + r.bwd[x] - p.weight(r.cnt[x]); };
    for (int x = 0; x < nd; x++) {
        if (v.cnt[x] != r.cnt[x]) { why = "cnt at " + std::to_string(x); return false; }
        if (r.cnt[x] && v.minrow[x] != r.minrow[x]) { why = "minrow at " + std::to_string(x); return false; }
        if (v.bnd16[x] != bnd(x)) { why = "bnd at " + std::to_string(x); return false; }
        if (bit(v.mw, x) != (bnd(x) >= minsc)) { why = "mw at " + std::to_string(x); return false; }
        if (bit(v.hw, x) != (bnd(x) >= minsc && r.cnt[x] > 0)) { why = "hw at " + std::to_string(x); return false; }
    }
    for (int x = nd; x < nd + 64; x++)
        if (bit(v.mw, x) || bit(v.hw, x)) { why = "bitset pad at " + std::to_string(x); return false; }
    std::vector<Comp> want;
    for (int x = 0; x < nd;) {
        if (bnd(x) < minsc) { x++; continue; }
        const int a = x;
        int ub = INT16_MIN, i0 = INT16_MAX, dmax = -1;
        for (; x < nd && bnd(x) >= minsc; x++) {
            ub = std::max(ub, bnd(x));
            if (r.cnt[x]) { i0 = std::min(i0, (int)r.minrow[x]); dmax = x; }
        }
        if (dmax >= 0) want.push_back(Comp{a, x, ub, i0, dmax});
    }
    if (v.ncomp != (int)want.size()) {
        why = "ncomp " + std::to_string(v.ncomp) + " vs " + std::to_string(want.size());
        return false;
    }
    if (v.ncomp_stored != std::min(v.ncomp, (int)rescue_prune_simd_scratch_t::COMP_CAP)) {
        why = "ncomp_stored";
        return false;
    }
    for (int k = 0; k < v.ncomp_stored; k++) {
        const Comp &a = v.comps[k], &b = want[(size_t)k];
        if (a.a != b.a || a.b != b.b || a.ub != b.ub || a.i0 != b.i0 || a.dmax != b.dmax) {
            why = "comp " + std::to_string(k);
            return false;
        }
    }
    return true;
}

void run_one(const uint8_t *ref, int len1, const uint8_t *q, int len2, const rescue_prune_params &p, int max_hits,
             bool twice, Stats &st)
{
    static rescue_prune_scratch r;
    if (!p.valid) return;   // (a threshold the scoring refuses: rescue_prune_window returns FULL)
    const int minsc = p.minsc;
    /* Now and then the reference's tables are cleared in full, so the wrapper's scalar scratch, which
     * resets only the codes the previous query touched, is checked against a clean one. */
    static long nref = 0;
    if (nref++ % 64 == 0) r.clear_tables();
    /* rescue_prune_window's own guards return FULL before either filter runs */
    const bool guarded = minsc < 5 || len1 < 5 || len2 < 5 || len2 > rescue_prune_scratch::QCAP || len1 > 30000;
    int h0 = -1, e0 = -1;
    const int k0 = guarded ? RESCUE_PRUNE_FULL
                           : rescue_prune_window_scalar(ref, len1, q, len2, p, max_hits, r, &h0, &e0);
    static const bool negative_control = rescue_env_opt_in("RPE_NEGATIVE_CONTROL");
    static bool injected = false;
    if (negative_control && !injected && k0 == RESCUE_PRUNE_B2) { h0++; injected = true; }
    int kind[2] = {-1, -1}, hb[2] = {-1, -1}, he[2] = {-1, -1};
    rescue_prune_view view[2];
    std::vector<uint8_t> ref2, q2;
#if defined(__AVX2__) && !defined(__aarch64__)
    /* The jobs rotate over the 128-bit filter, the host's mode of wider stages
     * (rescue_prune_x86::x86_wide_mode) and the other defaults' 512-bit and 256-bit forms (on a host
     * without the 512-bit stages those fall back to the 256-bit ones), so one run checks each
     * against the scalar filter. */
    using namespace rescue_prune_x86;
    static const int host_mode = x86_wide_mode(), host512 = x86_wide512_host() ? XW_512 : 0;
    static const int rot[4] = {0, host_mode,
                               (XW_ROWS512 | XW_L1_512 | XW_LAYERS512 | XW_ROWS256 | XW_KADANE256) & (host512 | ~XW_512),
                               (XW_ROWS512 | XW_L1_512 | XW_STAGE512 | XW_ROWS256 | XW_KADANE256) & (host512 | ~XW_512)};
    static long nwide = 0;
    const int wslot = (int)(nwide++ & 3), wmode = rot[wslot];
    x86_wide_mode() = wmode;
    const bool wide = wmode != 0;
#else
    const int wslot = 0, wmode = 0;
    const bool wide = false;
#endif
    for (int rep = 0; rep < (twice ? 2 : 1); rep++) {
        const uint8_t *R = ref, *Q = q;
        if (rep == 1) {   // same bytes, other buffers: only the contents can match the memo
            ref2.assign(ref, ref + len1);
            q2.assign(q, q + len2);
            R = ref2.data(); Q = q2.data();
            st.repeats++;
        }
        const uint64_t hits0 = rescue_prune_memo_hits();
#if defined(__AVX2__) && !defined(__aarch64__)
        x86_wide_ran() = 0;
#endif
        kind[rep] = rescue_prune_window(R, len1, Q, len2, p, max_hits, &hb[rep], &he[rep], &view[rep]);
        const bool hit = rescue_prune_memo_hits() != hits0;
        st.memo_hits += hit;
        st.jobs++;
        if (rep == 0) st.kind[kind[0]]++;
        if (rep == 0 && p.relx >= 0) { st.rel++; st.rel_b2 += kind[0] == RESCUE_PRUNE_B2; }
        const bool simd = kind[rep] == RESCUE_PRUNE_B2 && view[rep].bnd16 != nullptr;
        st.simd += simd;
        st.wide += wide && rep == 0;
        st.wide_simd += wide && simd;
        /* Per slot, on first runs the core answered (not the memo) and at K = 5, the only K the
         * core applies the wider stages at: one slot's B2 decisions must not stand in for another's,
         * and the stages that ran are the core's record, not the mask the slot asked for. */
        if (wide && rep == 0 && !hit && p.K == 5) {
            st.wslot_jobs[wslot]++;
            st.wslot_simd[wslot] += simd;
            st.wslot_mode[wslot] = wmode;
#if defined(__AVX2__) && !defined(__aarch64__)
            st.wslot_ran[wslot] |= x86_wide_ran();
#endif
        }
        if (p.K > 5 && p.K <= 8) {
            long *kj = p.relx < 0 ? st.kjobs : st.rkjobs, *ks = p.relx < 0 ? st.ksimd : st.rksimd;
            kj[p.K] += rep == 0;
            ks[p.K] += simd;
        }
        st.rel_simd += simd && p.relx >= 0;
        st.over_cap += simd && view[rep].ncomp > rescue_prune_simd_scratch_t::COMP_CAP;
        std::string why;
        bool ok = kind[rep] == k0 && (k0 != RESCUE_PRUNE_B2 || (hb[rep] == h0 && he[rep] == e0));
        if (!ok) why = "decision (" + std::to_string(kind[rep]) + "," + std::to_string(hb[rep]) + "," +
                       std::to_string(he[rep]) + ") vs scalar (" + std::to_string(k0) + "," + std::to_string(h0) +
                       "," + std::to_string(e0) + ")";
        if (ok && simd) ok = check_view(len1, len2, p, view[rep], r, why);
        if (ok && rep == 1 && !same_view(view[0], view[1])) { ok = false; why = "repeat view differs"; }
        if (ok && view[rep].repeat != hit) { ok = false; why = "view.repeat disagrees with the memo counter"; }
        /* The memo may answer only a byte-for-byte repeat of the previous call that reached the
         * SIMD filter (the wrapper's guards return before it, and a scoring the SIMD filter does not
         * take, such as a > 16, goes to the scalar filter: both leave its memo alone). */
        static std::vector<uint8_t> last_ref, last_q;
        static int last_mh = -1;
        static rescue_prune_params last_p;
        const bool repeat = max_hits == last_mh && same_filter(p, last_p) && last_ref.size() == (size_t)len1 && last_q.size() == (size_t)len2
                            && std::equal(R, R + len1, last_ref.begin()) && std::equal(Q, Q + len2, last_q.begin());
        if (ok && hit && !repeat) { ok = false; why = "memo answered a job that does not repeat the previous one"; }
        if (!guarded && p.simd_ok()) {
            last_ref.assign(R, R + len1);
            last_q.assign(Q, Q + len2);
            last_mh = max_hits;
            last_p = p;
        }
        if (!ok) {
            if (st.bad < 20)
                fprintf(stderr, "MISMATCH len1=%d len2=%d minsc=%d a=%d c=%d base=%d relx=%d max_hits=%d rep=%d: %s\n",
                        len1, len2, minsc, p.a, p.c, p.base(), p.relx, max_hits, rep, why.c_str());
            st.bad++;
        }
    }
}

/* run_one under the relation of hypothesis hyp (relx T for OT, A for OB); alias: then under the other
 * hypothesis and this one again, on the identical bytes. */
void run_rel(const uint8_t *ref, int len1, const uint8_t *q, int len2, rescue_prune_params p, int hyp,
             int max_hits, bool twice, bool alias, Stats &st)
{
    p.set_meth_rel(hyp);
    run_one(ref, len1, q, len2, p, max_hits, twice, st);
    if (!alias) return;
    rescue_prune_params o = p;
    o.set_meth_rel(!hyp);
    run_one(ref, len1, q, len2, o, max_hits, false, st);
    run_one(ref, len1, q, len2, p, max_hits, false, st);
}

int run_dumps(int argc, char **argv, Stats &st)
{
    for (int a = 0; a < argc; a++) {
        FILE *fp = fopen(argv[a], "rb");
        if (!fp) { perror(argv[a]); return 1; }
        long k = 0;
        int32_t h[2];
        std::vector<uint8_t> ref, q;
        size_t got;
        /* A truncated or corrupt dump is a hard error, as in rescue_band_harness's reader: silently
         * dropping jobs would shrink the check without saying so. */
        while ((got = fread(h, 1, sizeof h, fp)) == sizeof h) {
            if (h[0] < 0 || h[1] < 0 || h[0] > (1 << 24) || h[1] > (1 << 16)) {
                fprintf(stderr, "%s: corrupt record %ld (len1 %d, len2 %d)\n", argv[a], k, h[0], h[1]);
                fclose(fp);
                return 1;
            }
            ref.resize((size_t)h[0]);
            q.resize((size_t)h[1]);
            if (fread(ref.data(), 1, (size_t)h[0], fp) != (size_t)h[0]
                || fread(q.data(), 1, (size_t)h[1], fp) != (size_t)h[1]) {
                fprintf(stderr, "%s: truncated record %ld\n", argv[a], k);
                fclose(fp);
                return 1;
            }
            const int mh = k % 3 == 0 ? 400 : k % 3 == 1 ? 1000 : 1 << 30;
            static const int minscs[6] = {19, 5, 10, 15, 25, 32};
            const int which = (k / 18) % 2 == 0 ? -1 : (int)((k / 36) % NSCORINGS);
            const rescue_prune_params sp = scoring(which, minscs[(k / 3) % 6]);
            /* every 4th group of 5 jobs under the relation, hypotheses alternating; each 2nd of them
             * also under the other hypothesis */
            if ((k / 5) % 4 == 3)
                run_rel(ref.data(), h[0], q.data(), h[1], sp, (int)((k / 20) & 1), mh, (k & 1) == 0, (k / 5) % 8 == 7,
                        st);
            else
                run_one(ref.data(), h[0], q.data(), h[1], sp, mh, (k & 1) == 0, st);
            k++;
        }
        const bool err = ferror(fp) != 0;
        fclose(fp);
        if (err || got != 0) {
            fprintf(stderr, "%s: %s after record %ld\n", argv[a], err ? "read error" : "trailing partial header", k);
            return 1;
        }
    }
    return 0;
}

void run_fuzz(long n, unsigned seed, Stats &st)
{
    std::mt19937 rng(seed);
    auto rnd = [&](int lo, int hi) { return std::uniform_int_distribution<int>(lo, hi)(rng); };
    std::vector<uint8_t> q, ref;
    for (long it = 0; it < n; it++) {
        const int mode = rnd(0, 10);
        /* relation jobs: relx = T (hyp 1) or A (hyp 0); mode 10 = a long mate rich in relx, up to
         * poly-relx, which can exceed the relation's entry cap */
        const bool rel = mode == 10 || rnd(0, 2) == 0;
        const int hyp = rnd(0, 1), relx = hyp ? 3 : 0;
        const int len2 = mode == 0 ? rnd(1, 12) : mode == 10 ? rnd(300, 1000) : rnd(5, 320);
        q.resize((size_t)len2);
        /* query: random, low complexity (period 1-4), random with repeats of itself, or relx-rich */
        const int period = mode >= 7 && mode <= 9 ? rnd(1, 4) : 0;
        const int richp = mode == 10 ? rnd(30, 100) : 0;   // % relx
        for (int j = 0; j < len2; j++)
            q[(size_t)j] = richp    ? (rnd(0, 99) < richp ? (uint8_t)relx : (uint8_t)rnd(0, 3))
                           : period ? (uint8_t)((j % period) * 7 % 4)
                                    : (uint8_t)rnd(0, 3);
        if (mode == 6)
            for (int j = rnd(8, 24); j < len2; j++) q[(size_t)j] = q[(size_t)std::max(0, j - rnd(1, 8))];
        /* windows: tiny, near the SIMD filter's capacity (past it the scalar filter decides), long
         * enough for many components, or typical */
        const int len1 = mode == 0 ? rnd(1, 40) : mode == 1 ? rnd(3700, 4200) : mode == 5 ? rnd(2800, 3700)
                                                                                           : rnd(5, 2400);
        ref.resize((size_t)len1);
        for (int i = 0; i < len1; i++)
            ref[(size_t)i] = period && rnd(0, 3) ? (uint8_t)((i % period) * 7 % 4) : (uint8_t)rnd(0, 3);
        /* mode 5: one 20-base query segment planted every `step` rows, one component per copy, which
         * is how a window gets more components than the filter stores (COMP_CAP) */
        if (mode == 5 && len2 >= 20) {
            const int step = rnd(21, 30), qat = rnd(0, len2 - 20);
            for (int at = rnd(0, step - 1); at + 20 <= len1; at += step)
                for (int j = 0; j < 20; j++) ref[(size_t)(at + j)] = q[(size_t)(qat + j)];
        }
        /* mutated copies of the query (the mate's true placement and repeats) */
        const int copies = mode == 5 ? 0 : rnd(0, 4);
        for (int c = 0; c < copies && len1 > len2; c++) {
            const int at = rnd(0, len1 - len2);
            const int subs = rnd(0, 8), indel = rnd(-3, 3);
            const int seg = len2;
            for (int j = 0; j < seg && at + j < len1; j++) ref[(size_t)(at + j)] = q[(size_t)j];
            for (int s = 0; s < subs; s++) ref[(size_t)(at + rnd(0, seg - 1))] = (uint8_t)rnd(0, 3);
            if (indel > 0) {
                const int x = at + rnd(0, seg - 1);
                for (int i = len1 - 1; i >= x + indel; i--) ref[(size_t)i] = ref[(size_t)(i - indel)];
            } else if (indel < 0) {
                const int x = at + rnd(0, seg - 1);
                for (int i = x; i - indel < len1; i++) ref[(size_t)i] = ref[(size_t)(i - indel)];
            }
        }
        if (rnd(0, 49) == 0) ref[(size_t)rnd(0, len1 - 1)] = 4;   // N in the window
        if (rnd(0, 49) == 0) q[(size_t)rnd(0, len2 - 1)] = 4;     // N in the query
        const int mh = rnd(0, 3) == 0 ? rnd(0, 3000) : rnd(0, 1) ? 1000 : 1 << 30;
        const int k = rnd(0, 1) ? 19 : rnd(5, 40);
        const int which = rnd(0, 1) ? -1 : rnd(0, NSCORINGS - 1);
        rescue_prune_params p = scoring(which, k);
        if (rel) {
            const bool alias = rnd(0, 3) == 0;
            run_rel(ref.data(), len1, q.data(), len2, p, hyp, mh, rnd(0, 1) == 0, alias, st);
            p.set_meth_rel(hyp);   // the near-repeats below stay under the relation
        } else {
            run_one(ref.data(), len1, q.data(), len2, p, mh, rnd(0, 1) == 0, st);
        }
        /* near-repeats straight after, which the repeat memo must not mistake for the job above: a
         * prefix of the window (the memo compares only the new job's bytes), and the window with
         * its last base changed */
        if (len1 > 5 && rnd(0, 3) == 0)
            run_one(ref.data(), len1 - rnd(1, std::min(16, len1 - 5)), q.data(), len2, p, mh, false, st);
        if (rnd(0, 3) == 0) {
            ref[(size_t)(len1 - 1)] = (uint8_t)((ref[(size_t)(len1 - 1)] + 1) & 3);
            run_one(ref.data(), len1, q.data(), len2, p, mh, false, st);
        }
        /* the same job at another threshold or scoring straight after: the memo must not answer it */
        if (rnd(0, 7) == 0) {
            rescue_prune_params o = scoring(which, k == 19 ? 25 : 19);
            if (rel) o.set_meth_rel(hyp);
            run_one(ref.data(), len1, q.data(), len2, o, mh, false, st);
        }
        if (rnd(0, 7) == 0) {
            rescue_prune_params o = scoring(which < 0 ? 0 : -1, k);
            if (rel) o.set_meth_rel(hyp);
            run_one(ref.data(), len1, q.data(), len2, o, mh, false, st);
        }
    }
}

}  // namespace

int main(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "usage: %s fuzz <n> <seed> | dump <files...>\n", argv[0]);
        return 2;
    }
    Stats st;
    const std::string mode = argv[1];
    if (mode == "dump") {
        if (run_dumps(argc - 2, argv + 2, st)) return 2;
    } else if (mode == "fuzz" && argc >= 4) {
        run_fuzz(atol(argv[2]), (unsigned)atol(argv[3]), st);
    } else {
        fprintf(stderr, "unknown mode %s\n", argv[1]);
        return 2;
    }
    printf("eq %s: jobs=%ld repeats=%ld memo_hits=%ld simd_b2=%ld over_comp_cap=%ld full=%ld b1=%ld b2=%ld "
           "rel=%ld rel_b2=%ld rel_simd_b2=%ld wide=%ld wide_simd_b2=%ld MISMATCHES=%ld\n",
           mode.c_str(), st.jobs, st.repeats, st.memo_hits, st.simd, st.over_cap, st.kind[RESCUE_PRUNE_FULL],
           st.kind[RESCUE_PRUNE_B1], st.kind[RESCUE_PRUNE_B2], st.rel, st.rel_b2, st.rel_simd, st.wide,
           st.wide_simd, st.bad);
    if (st.simd == 0) fprintf(stderr, "FAIL: no job took the SIMD filter's B2 path; the run compared nothing\n");
    /* Three jobs in four ask for wider stages. In a fuzz run, a slot whose K = 5 jobs never reached
     * B2, or never ran one of the stages it asked for, compared nothing on that path. Dump runs are
     * exempt: a small dump may send a slot no job that gets that far. */
    bool wide_dead = false;
    for (int w = 0; w < 4 && mode == "fuzz"; w++) {
        if (st.wslot_jobs[w] == 0) continue;
        if (st.wslot_simd[w] == 0) {
            fprintf(stderr, "FAIL: %ld K = 5 jobs on wide-mode rotation slot %d and none reached B2 on its first run\n",
                    st.wslot_jobs[w], w);
            wide_dead = true;
        }
        /* XW_ROWS512 runs step 3 in place of XW_ROWS256, so a slot asking for both runs only the
         * 512-bit one. */
        int expect = st.wslot_mode[w];
#if defined(__AVX2__) && !defined(__aarch64__)
        if (expect & rescue_prune_x86::XW_ROWS512) expect &= ~rescue_prune_x86::XW_ROWS256;
#endif
        if (const int missing = expect & ~st.wslot_ran[w]) {
            fprintf(stderr, "FAIL: wide-mode rotation slot %d asked for stages 0x%x and never ran 0x%x\n", w,
                    st.wslot_mode[w], missing);
            wide_dead = true;
        }
    }
    /* Repeats run straight after their job, so a memo that never answers one has stopped working
     * (a correctness no-op, but the repeat checks above would then test nothing). */
    const bool memo_dead = st.repeats > 0 && st.memo_hits == 0;
    if (memo_dead) fprintf(stderr, "FAIL: %ld repeats and no memo hit; the repeat memo never engaged\n", st.repeats);
    /* The fuzz runs a third of its jobs under the relation (and mode 10 always does), so a run
     * whose relation jobs never reached the SIMD filter's B2 path compared the relation's scalar
     * filter with itself. Dump runs are exempt: a small dump may hold no relation job that narrows. */
    const bool rel_dead = mode == "fuzz" && st.rel > 0 && st.rel_simd == 0;
    if (rel_dead)
        fprintf(stderr, "FAIL: %ld relation jobs and none took the SIMD filter's B2 path under the relation\n", st.rel);
    /* Likewise the K-mer instantiations (K = 6 to 8, exact matching and under the relation): a fuzz
     * run that drew jobs at a K and never took the SIMD filter's B2 path there compared the scalar
     * filter with itself. */
    bool k_dead = false;
    for (int k = 6; k <= 8; k++) {
        printf("  K=%d: jobs=%ld simd_b2=%ld relation: jobs=%ld simd_b2=%ld\n", k, st.kjobs[k], st.ksimd[k],
               st.rkjobs[k], st.rksimd[k]);
        if (mode == "fuzz" && st.jobs >= 20000 && st.kjobs[k] == 0) {
            fprintf(stderr, "FAIL: no exact-matching job at K = %d in a fuzz run of %ld jobs\n", k, st.jobs);
            k_dead = true;
        }
        if (mode == "fuzz" && st.kjobs[k] > 0 && st.ksimd[k] == 0) {
            fprintf(stderr, "FAIL: %ld jobs at K = %d and none took the SIMD filter's B2 path\n", st.kjobs[k], k);
            k_dead = true;
        }
        /* A long fuzz run draws relation jobs at every K (a third of its jobs run under the relation,
         * and half the scorings admit K > 5), so none at a K means the draw stopped reaching it. */
        if (mode == "fuzz" && st.jobs >= 20000 && st.rkjobs[k] == 0) {
            fprintf(stderr, "FAIL: no relation job at K = %d in a fuzz run of %ld jobs\n", k, st.jobs);
            k_dead = true;
        }
        if (mode == "fuzz" && st.rkjobs[k] > 0 && st.rksimd[k] == 0) {
            fprintf(stderr, "FAIL: %ld relation jobs at K = %d and none took the SIMD filter's B2 path\n",
                    st.rkjobs[k], k);
            k_dead = true;
        }
    }
    return st.bad || st.simd == 0 || memo_dead || rel_dead || k_dead || wide_dead ? 1 : 0;
}
