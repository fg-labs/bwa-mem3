/* Exact banded mate-rescue DP: component planning, the NEON banded kernel (and, from
 * rescue_band_kernel_x86.h, the AVX2 one; RB_L lanes each), grouping and the per-parent merge.
 * See rescue_band.h for the design and the exactness argument, and
 * docs/src/developer-guide/rescue-banding.md for the overview and its gates. */
#include "rescue_band.h"
#include "rescue_env.h"
#include "simd_dispatch.h"
#include "utils.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <cstring>
/* kswv's score2 / te2 scan over the rows whose (lagged-zeroed) maximum reaches minsc, in row order:
 * the b[] emulation of kswv.cpp with zone [low, high] = [te - Z, te + Z], Z = rb_scoring::zone(S). Both kernels'
 * rb_score2_vec feed it the qualifying rows their vector prefilter finds. */
struct rb_score2_scan {
    int low, high, s2 = -1, t2 = -1, bs = -1, bp = -2;
    rb_score2_scan(int lo, int hi) : low(lo), high(hi) {}
    void row(int i, int val)
    {
        if (bp + 1 != i) {
            if (bp >= 0 && (bp < low || bp > high) && bs > s2) { s2 = bs; t2 = bp; }
            bs = val; bp = i;
        } else if (bs < val) {
            bs = val; bp = i;
        }
    }
    void finish(int *score2, int *te2)
    {
        if (bp >= 0 && (bp < low || bp > high) && bs > s2) { s2 = bs; t2 = bp; }
        *score2 = s2;
        *te2 = t2;
    }
};

#if defined(__aarch64__)
#include <arm_neon.h>
#include "neon_transpose.h"
/* The banded kernel's lanes per group (one job per lane) and the row / position padding unit of
 * its SoA buffers and transposes. */
#define RB_HAVE_SIMD 1
static const int RB_L = 16;
static const int RB_PAD = 16;
static const uint8_t RB_QPAD = 0x40;   // query pad code (see the NEON kernel section)
/* Rows of H rb_dp_wave2 keeps, row x in slot x % RB_RING (a power of two): a row's qe scan waits
 * until the row is about to be overwritten (see rb_dp_wave2_pass). */
static const int RB_RING = 16;
#elif defined(__AVX2__)
#define RB_KERNEL_X86_FROM_RESCUE_BAND_CPP 1
#include "rescue_band_kernel_x86.h"   // RB_L = 32, the AVX2 kernel and run_jobs helpers
#include "rescue_band_avx512.h"       // the 64-lane AVX-512BW group (its own TU)
static_assert(RB512_SC_DFLT == RB_SC_DFLT && RB512_SC_SYM == RB_SC_SYM && RB512_SC_GEN == RB_SC_GEN,
              "rescue_band_avx512.h's scoring forms must be rescue_band.h's");
#endif
#if RB_HAVE_SIMD
/* The most lanes a group of run_jobs can hold: RB_L, or the AVX-512BW group's 64 on x86. */
#if defined(RB_X86)
static const int RB_LMAX = RB512_L;
#else
static const int RB_LMAX = RB_L;
#endif
#endif

/* ------------------------------------------------------------------------------------------ */
/* Toggles and tuning (read once).                                                             */
/* ------------------------------------------------------------------------------------------ */

bool rescue_band_enabled()
{
#if RB_HAVE_SIMD
    static const bool on = rescue_env_on("BWA3_RESCUE_BAND");
    return on;
#else
    return false;
#endif
}

/* Band a parent only when  100 * sum_bands rows * (min(width, quanta) + RB_OVH)  <  pct * hull_rows *
 * quanta, i.e. when the band cells (per row the kernel computes at most ~quanta of them, see
 * rb_dp_core) undercut the hull. Where the band kernel and kswv run the same lane count (NEON: 16
 * and 16; the AVX2 kswv tier: 32 and 32) a cell costs about the same in both, so pct < 100 covers
 * the band path's fixed costs (SoA build, merge, score2); 85 was the best of {40, 55, 70, 85, 100,
 * 130} on a WGS-like sample. Where kswv runs at the AVX-512BW tier it sweeps 64 lanes against the
 * band kernel's 32, so a hull cell costs about half a band cell and the gate as written no longer
 * measures what it claims. In whole runs there (Zen 5, -t 16) the band pass cost more thread-s
 * than the kswv time it removed at every pct measured (kswv pass 0 saved vs band pass 0 spent:
 * 5M-pair WGS slice 2.0 vs 2.9 at 85, 0.5 vs 0.7 at 40; 5M-pair WES slice 3.7 vs 4.5 and 0.9 vs 1.0), and wall was best
 * with no pass-0 band at all (10 interleaved reps, vs the 85 default: 5M-pair WES slice -0.9 %, p = 0.015;
 * 5M-pair WGS slice level), while forcing the AVX2 kswv tier on the same host restores the band's win (band
 * harness, per job: -4.4 % at 85, -5.2 % at 100). So the default was 0 exactly where kswv runs 64
 * lanes; pruning and banded pass 1 (whose cost model compares a band against kswv on the same rows,
 * take_pass1) are unchanged there. The single-thread band harness over WGS dumps still shows a
 * small per-job pass-0 win at that tier (3.79 -> 3.71 us at 85), so this is a whole-run finding to
 * revisit with a 64-lane band kernel. Re-measured after the two-row u8 kswv sweep (#646) made a hull
 * cell cheaper still (Zen 4, 5M-pair WGS slice, -t 16, 5 interleaved reps, wall vs 0): 40 +0.07 %, 85 -0.06 %,
 * 100 -0.08 %, all inside the 0.6 s round spread, the band pass spending about what it saved in kswv
 * pass 0 (1.0 / 4.1 / 5.6 thread-s), so 0 stayed, until lazy score2 (below). On NEON the default is 100: since the two-row band kernel
 * (rb_dp_wave2) a band cell costs no more than a kswv hull cell, and in whole runs on Graviton4
 * (-t 16, interleaved reps) 100 beat 85 on 5M-pair WGS slice by 0.7 % wall (3 reps; 120 and 150 within
 * 0.15 % of 100, 60 worse than 85) and on 5M-pair WES slice by 0.5 % (3 reps). The AVX2 tier kept 85 then: on
 * Zen 5 forced to it, 100 was -0.5 % on 5M-pair WGS slice but mixed on 5M-pair WES slice. Output is the same at every
 * value: the gate only picks which of two exact kernels runs. The AVX-512BW measurements predate
 * the u8 kswv's two-row sweep (BWA3_RESCUE_ROWPAIR), which makes a hull cell cheaper still (the
 * re-sweep below is after it).
 *
 * Lazy score2 (round 1 at the ungapped floor, no row maxima, no round 2 for most parents) then cut
 * a banded parent's cost well below what those measurements saw, and the pruned windows it bands
 * (with the hit gate at 1000, rescue_prune_max_hits_default) now beat the 64-lane hull on the
 * AVX-512BW tier as well (Zen 4, 5M-pair WGS slice, -t 16, interleaved, CPU = user + sys, against the old
 * default of no pass-0 banding and a 400 gate, 395.3 s): 60 383.4 s, 85 383.3 s (-3.0 %), 100
 * 382.4 s (-3.3 %); rescue pass-0 kswv 61 -> 14 thread-s. So the AVX-512BW tier took 85, as AVX2
 * did (100 and 85 are inside the run spread there), until the re-sweep below.
 *
 * Re-swept on both x86 tiers after the AVX2 u8 kswv two-row sweep and the later rescue levers
 * (5M-pair WGS slice, -t 16, CPU = user + sys, paired against 85 on the same host, interleaved, 6 reps,
 * 8 on Zen 4): 100 and 120 were worse on every host and tier (+0.2 to +1.5 %), and 60 was better or
 * level on every one: Sapphire Rapids at AVX-512BW -0.44 % and -0.5 % (two runs, every rep), forced
 * to AVX2 -0.22 % (two runs, every rep), Zen 3 -0.2 % and -0.3 %, Zen 4 at AVX-512BW and forced to
 * AVX2 inside the run spread. 50 and 40 were no better than 60. So both x86 tiers take 60. */
int rescue_band_cost_pct_default(int tier)
{
    return tier == BWAMEM3_TIER_NEON ? 100 : 60;
}
/* BWA3_RESCUE_BAND_COST, else rescue_band_cost_pct_default for the kswv tier this process runs.
 * Read once; the tier is fixed once bwamem3_simd_init has run (idempotent, so calling it here
 * costs nothing when main did). */
static int rb_cost_pct()
{
    static const int v = [] {
        const int e = rescue_env_int("BWA3_RESCUE_BAND_COST", -1);
        if (e >= 0) return e;
        bwamem3_simd_init();
        return rescue_band_cost_pct_default(bwamem3_simd_tier());
    }();
    return v;
}
bool rescue_band_pass0_on()
{
    return rescue_band_enabled() && rb_cost_pct() > 0;
}
/* One-band routing (BWA3_RESCUE_BAND_SINGLE, NEON only): a hull parent the plan declines (cost gate,
 * component cap, no component) and an N-free FULL window run as ONE band holding every cell of
 * their rows instead of going to kswv. A band of every row x every live diagonal holds every cell of
 * the plain DP of those rows, so it is that DP, final in round 1 (T1 = minsc); on NEON a band cell
 * costs no more than a kswv hull cell (see the cost gate above). Off on x86, where a kswv cell is
 * cheaper than a band cell at the AVX-512BW tier. The caller enables it per run (set_single). */
#if RB_SINGLE
bool rescue_band_single_on()   // RB_SINGLE implies aarch64, where the NEON kernel is always built
{
    static const bool on = rescue_env_on("BWA3_RESCUE_BAND_SINGLE");
    return on;
}
#endif
static const int RB_OVH = 8;          // per-row fixed cost of a band lane, in cell units
static const int RB_COMP_CAP = 64;    // more components than this: keep the hull (kswv)

/* Round 2 (the few parents whose round-1 result is not provably final): banded at minsc (default)
 * or kswv on the hull (BWA3_RESCUE_BAND_R2=0). Both are exact. */
static bool rb_r2_banded()
{
    static const bool on = rescue_env_on("BWA3_RESCUE_BAND_R2");
    return on;
}

/* Tight top band (see plan()): T1 = ub1 - delta when the hull is predicted to fit inside the
 * zone [te - Z, te + Z], Z = ceil(S / a). BWA3_RESCUE_BAND_TIGHT = delta (default below); 0 disables. */
static int rb_tight_delta()
{
    static const int v = rescue_env_int("BWA3_RESCUE_BAND_TIGHT", 8);
    return v;
}

/* Which pass-1 jobs run banded (BWA3_RESCUE_BAND_P1): 0 none (kswv phase 1 for all), 1 banded
 * parents only, 2 (default) every eligible 8-bit job. All are exact; see rescue_band.h. Values
 * above 2 act as 2. */
static int rb_p1_mode()
{
    static const int v = rescue_env_int("BWA3_RESCUE_BAND_P1", 2);
    return v;
}

/* Pass-1 cost model (take_pass1): band iff 100 * (min(width, quanta) + RB_OVH) < pct * quanta.
 * Separate from pass 0's pct because the two compare different things (a band against kswv on the
 * same reversed rows, versus bands against the whole hull). The default 130 bands every job with
 * quanta >= 32 even at full width: with the early exit the band kernel beat kswv phase 1 at every
 * width measured (pass-1 thread-s 0.28-0.32 at 130 vs 0.35-0.45 at 85 and 0.80-0.93 with kswv
 * only), presumably because its groups are sorted by width and rows while a kswv group runs to its
 * slowest lane. BWA3_RESCUE_BAND_P1_COST overrides. */
static int rb_p1_cost_pct()
{
    static const int v = rescue_env_int("BWA3_RESCUE_BAND_P1_COST", 130);
    return v;
}

/* The band kernel: 0 = the original cell (rb_dp_core<false>), 1 = the fused G-based cell of
 * rb_dp_core<true> (see RB_CELL1), 2 = rb_dp_wave2, the fused cell on two rows per step with the
 * direct qe scan. All three produce the same score, te, qe, score2, tb and qb (the per-kernel
 * arguments are at RB_CELL1 and rb_dp_wave2). BWA3_RESCUE_FSCAN, the kswv toggle read the same
 * way (rescue_env_on: a leading '0' turns it off), selects 0 when off; otherwise
 * BWA3_RESCUE_BAND_KERNEL picks the kernel (default 2; values above 2 act as 2), so 1 stays
 * reachable as the one-row step between the other two for A/B and bisecting. Each kernel has an
 * instantiation per scoring form (RB_SC_DFLT, RB_SC_SYM, RB_SC_GEN in rescue_band.h; run_jobs picks
 * by rb_scoring::form). Read once, like the other band toggles. */
static int rb_kernel()
{
    static const int v = rescue_env_on("BWA3_RESCUE_FSCAN") ? rescue_env_int("BWA3_RESCUE_BAND_KERNEL", 2) : 0;
    return v;
}

/* BWA3_RESCUE_BAND_SHIFT=0 disables the per-lane band shift of run_jobs (see there); for A/B. */
static bool rb_shift_on()
{
    static const bool on = rescue_env_on("BWA3_RESCUE_BAND_SHIFT");
    return on;
}

/* BWA3_RESCUE_BAND_P1_EXACT=0 gives pass 1 pass 0's width-class grouping (rb_group_key); for A/B. */
static bool rb_p1_exact_on()
{
    static const bool on = rescue_env_on("BWA3_RESCUE_BAND_P1_EXACT");
    return on;
}

#if defined(RB_X86)
/* The 64-lane AVX-512BW kernel's cost gate (rescue_band_avx512.h; run_jobs): 0 when run_jobs runs
 * every group on the 32-lane AVX2 kernel, else pct, and a 64-lane group runs when 100 * its cells
 * <= pct * the cells of the two 32-lane groups it replaces. pct is 50 x the 64-lane kernel's
 * speedup per lane cell over the AVX2 one (rescue_band_kernel_eq time: 1.64x on Zen 5, 1.13x on
 * Sapphire Rapids, 1.23x on Zen 4). The gate is 0 unless the process runs at the AVX-512BW tier
 * (so not under BWAMEM3_FORCE_TIER=avx2) and the band kernel is rb_dp_wave2 (kernels 0 and 1 have
 * no 64-lane form). BWA3_RESCUE_BAND_512 sets pct (0: off). Unset, it is 82 except on a host that
 * splits 512-bit operations in two (bwa3_cpu_splits_512: Zen 4), where it is 0: there the 64-lane
 * kernel cut no rescue time at gates 82 or 61, while Zen 5 and Sapphire Rapids cut the banded
 * rescue stage 7 % and 4 %. Every value gives the same output. */
static int rb_band512_pct()
{
    static const int v = [] {
        if (rb_kernel() < 2) return 0;
        bwamem3_simd_init();
        if (bwamem3_simd_tier() != BWAMEM3_TIER_AVX512BW) return 0;
        const int e = rescue_env_int("BWA3_RESCUE_BAND_512", -1);   // -1: the host default below
        if (e >= 0) return e;
        int is_amd = 0;
        uint32_t family = 0, model = 0;
        bwa3_host_cpu_identity(&is_amd, &family, &model);
        return bwa3_cpu_splits_512(is_amd, family) ? 0 : 82;
    }();
    return v;
}
#endif

static bool rb_stats_on()
{
    static const bool on = rescue_env_opt_in("BWA3_RESCUE_PRUNE_STATS");
    return on;
}

/* Process-wide totals, folded in by reset() when stats are on and printed at exit. */
namespace {
struct rb_global_stats {
    std::atomic<uint64_t> parents{0}, bands1{0}, bands2{0}, r2_band{0}, r2_kswv{0}, single{0};
    std::atomic<uint64_t> cells_req{0}, cells_pad{0}, hull_cells{0}, groups{0}, planned_no{0}, comp_cap{0}, tight{0}, lazy{0}, walked{0};
    std::atomic<uint64_t> p1_band{0}, p1_kswv{0}, p1_guard{0}, p1_cells_pad{0}, p1_wpad{0}, groups512{0};
#if RB_SINGLE
    std::atomic<uint64_t> single_dec{0}, single_full{0}, linked{0}, linked_qe{0}, deferred{0};
#endif
    ~rb_global_stats()
    {
        if (!rb_stats_on()) return;
        fprintf(stderr, "[RESCUE_BAND] banded_parents=%llu tight_T1_planned=%llu declined_by_cost=%llu comp_cap=%llu "
                        "bands_r1=%llu single_band=%llu round2_banded=%llu round2_kswv=%llu bands_r2=%llu "
                        "groups=%llu cells_req=%llu cells_padded=%llu hull_cells_replaced=%llu "
                        "pass1_banded=%llu pass1_kswv=%llu pass1_guard_fallback=%llu pass1_cells_padded=%llu "
                        "pass1_width_pad=%llu lazy_floor_planned=%llu walked=%llu groups512=%llu"
#if RB_SINGLE
                        " single_declined=%llu single_full=%llu linked=%llu linked_qe=%llu deferred=%llu"
#endif
                        "\n",
                (unsigned long long)parents, (unsigned long long)tight, (unsigned long long)planned_no,
                (unsigned long long)comp_cap, (unsigned long long)bands1, (unsigned long long)single,
                (unsigned long long)r2_band, (unsigned long long)r2_kswv, (unsigned long long)bands2,
                (unsigned long long)groups, (unsigned long long)cells_req,
                (unsigned long long)cells_pad, (unsigned long long)hull_cells,
                (unsigned long long)p1_band, (unsigned long long)p1_kswv, (unsigned long long)p1_guard,
                (unsigned long long)p1_cells_pad, (unsigned long long)p1_wpad, (unsigned long long)lazy,
                (unsigned long long)walked, (unsigned long long)groups512
#if RB_SINGLE
                , (unsigned long long)single_dec, (unsigned long long)single_full, (unsigned long long)linked,
                (unsigned long long)linked_qe, (unsigned long long)deferred
#endif
                );
    }
};
rb_global_stats g_rb_stats;
}  // namespace

RescueBandBatch::~RescueBandBatch()
{
#if defined(RB_X86)
    rescue_band_state512_free(s512_);
#endif
}

RescueBandBatch *rescue_band_batch_new() { return new RescueBandBatch(); }
void rescue_band_batch_free(RescueBandBatch *b) { delete b; }

/* ------------------------------------------------------------------------------------------ */
/* Components                                                                                  */
/* ------------------------------------------------------------------------------------------ */

template <class BND>
static inline bool rb_scan_run(const rescue_prune_view &v, BND bnd, int a, int b, std::vector<rb_comp> &out, int cap)
{
    rb_comp k{0, INT_MAX, a - v.off, b - 1 - v.off, INT_MIN};
    for (int x = a; x < b; x++) {
        const int bx = bnd(x);
        if (bx > k.ub) k.ub = bx;
        if (v.cnt[x]) {
            if (v.minrow[x] < k.i0) k.i0 = v.minrow[x];
            k.dmaxhit = x - v.off;
        }
    }
    if (k.dmaxhit == INT_MIN) return true;   // no hit: no alignment can start in it, so it is dropped
    if ((int)out.size() >= cap) return false;
    out.push_back(k);
    return true;
}

template <class BND>
static bool rb_components_scalar(const rescue_prune_view &v, BND bnd, int tau, int xa, int xb,
                                 std::vector<rb_comp> &out, int cap)
{
    for (int x = xa; x < xb;) {
        if (bnd(x) < tau) { x++; continue; }
        const int a = x;
        while (x < xb && bnd(x) >= tau) x++;
        if (!rb_scan_run(v, bnd, a, x, out, cap)) return false;
    }
    return true;
}

/* The whole view at the filter call's threshold (v.minsc) from a SIMD filter: the filter already listed these components (the same
 * runs of mw and the same ub / i0 / dmaxhit a rescan computes; rescue_prune_neon.h step 7, checked
 * against a rescan by the unit tests and rescue_prune_eq). Reproduces the rescan's result -- append
 * until out holds cap, false iff any component did not fit -- into *ok and returns true; returns
 * false, touching nothing, when the list cannot answer (another threshold or a sub-range, no list,
 * or a stored list shorter than the components the cap would take). */
static bool rb_components_listed(const rescue_prune_view &v, int tau, int xa, int xb, std::vector<rb_comp> &out,
                                 int cap, bool *ok)
{
    if (!v.comps || tau != v.minsc || xa != 0 || xb != v.nd || v.ncomp < 0) return false;
    if (v.ncomp != v.ncomp_stored && (int)out.size() + v.ncomp_stored < cap) return false;
    *ok = true;
    for (int k = 0; k < v.ncomp; k++) {
        if ((int)out.size() >= cap) { *ok = false; break; }
        const rescue_prune_neon::Comp &c = v.comps[k];
        rb_comp K;
        K.ub = c.ub; K.i0 = c.i0; K.dlo = c.a - v.off; K.dhi = c.b - 1 - v.off; K.dmaxhit = c.dmax - v.off;
        out.push_back(K);
    }
    return true;
}

#if defined(__aarch64__)
/* NEON view (bnd16 + the filter's bitsets). mw = {bnd >= v.minsc}, hw = {bnd >= v.minsc and cnt > 0}.
 * Every component at tau >= v.minsc lies inside one run of mw, and inside such a run hw is exactly the
 * "has a hit" set, so dmaxhit is the last hw bit of the component. ub and i0 are vector max / masked
 * min over the component's diagonals (cnt and minrow are readable at least 8 entries past nd and
 * bnd16 at least 64, see rescue_prune_view, so 8-wide loads never leave the arrays; lanes past b
 * are masked). */
static inline void rb_run_ub_i0(const rescue_prune_view &v, int a, int b, int &ub, int &i0)
{
    static const int16_t iota[8] = {0, 1, 2, 3, 4, 5, 6, 7};
    const int16x8_t IO = vld1q_s16(iota);
    const int16x8_t big = vdupq_n_s16(32767), small = vdupq_n_s16(-32768);
    int16x8_t mx = small, mn = big, mx2 = small, mn2 = big;
    /* one block of 8 diagonals; in = lanes inside [a, b) */
    auto edge = [&](int x) {
        const int16x8_t pos = vaddq_s16(IO, vdupq_n_s16((int16_t)x));
        const uint16x8_t in = vandq_u16(vcgeq_s16(pos, vdupq_n_s16((int16_t)a)), vcltq_s16(pos, vdupq_n_s16((int16_t)b)));
        const uint16x8_t c = vld1q_u16(v.cnt + x);
        mx = vmaxq_s16(mx, vbslq_s16(in, vld1q_s16(v.bnd16 + x), small));
        mn = vminq_s16(mn, vbslq_s16(vandq_u16(in, vtstq_u16(c, c)), vld1q_s16(v.minrow + x), big));
    };
    /* inner blocks lie wholly inside [a, b): two independent accumulator pairs */
    auto inner = [&](int x, int16x8_t &MX, int16x8_t &MN) {
        const uint16x8_t c = vld1q_u16(v.cnt + x);
        MX = vmaxq_s16(MX, vld1q_s16(v.bnd16 + x));
        MN = vminq_s16(MN, vbslq_s16(vtstq_u16(c, c), vld1q_s16(v.minrow + x), big));
    };
    const int x0 = a & ~7, x1 = b & ~7;
    edge(x0);
    int x = x0 + 8;
    for (; x + 8 < x1; x += 16) { inner(x, mx, mn); inner(x + 8, mx2, mn2); }
    if (x < x1) inner(x, mx, mn);
    if (x1 > x0 && x1 < b) edge(x1);
    mx = vmaxq_s16(mx, mx2);
    mn = vminq_s16(mn, mn2);
    ub = vmaxvq_s16(mx);
    i0 = vminvq_s16(mn);
}

static bool rb_components_neon(const rescue_prune_view &v, int tau, int xa, int xb,
                               std::vector<rb_comp> &out, int cap)
{
    using rescue_prune_neon::bitset_next;
    using rescue_prune_neon::bitset_last;
    auto emit = [&](int a, int b) -> bool {
        const int dm = bitset_last(v.hw, a, b);
        if (dm < 0) return true;   // no hit: dropped
        if ((int)out.size() >= cap) return false;
        rb_comp k;
        rb_run_ub_i0(v, a, b, k.ub, k.i0);
        k.dlo = a - v.off; k.dhi = b - 1 - v.off; k.dmaxhit = dm - v.off;
        out.push_back(k);
        return true;
    };
    if (tau == v.minsc) {
        bool ok;
        if (rb_components_listed(v, tau, xa, xb, out, cap, &ok)) return ok;
        for (int d = bitset_next(v.mw, xa, xb, 0); d < xb;) {
            const int b = bitset_next(v.mw, d, xb, ~0ull);
            if (!emit(d, b)) return false;
            d = bitset_next(v.mw, b, xb, 0);
        }
        return true;
    }
    /* tau > v.minsc: runs of bnd >= tau inside [xa, xb) (a run of mw), 64 diagonals per bitmask word;
     * run starts and ends are the bit transitions of the word (branch per run, not per diagonal). */
    static const uint8_t bw[16] = {1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128};
    const uint8x16_t BW = vld1q_u8(bw);
    const int16x8_t T = vdupq_n_s16((int16_t)tau);
    int run = -1;   // start of the open run, or -1
    for (int x = xa; x < xb; x += 64) {
        static_assert(rescue_prune_neon::NeonScratch::VIEW_PAD >= 64, "a 64-diagonal word must stay in bnd16");
        /* bnd16 holds nd + 64 readable entries (rescue_prune_neon.h), so the word's loads stay in
         * the array; bits at or past xb are masked off below */
        const int16_t *src = v.bnd16 + x;
        uint8x16_t g[4];
        for (int q = 0; q < 4; q++) {
            const uint16x8_t c0 = vcgeq_s16(vld1q_s16(src + 16 * q), T), c1 = vcgeq_s16(vld1q_s16(src + 16 * q + 8), T);
            g[q] = vandq_u8(vcombine_u8(vmovn_u16(c0), vmovn_u16(c1)), BW);
        }
        const uint8x16_t p = vpaddq_u8(vpaddq_u8(g[0], g[1]), vpaddq_u8(g[2], g[3]));
        uint64_t m = vgetq_lane_u64(vreinterpretq_u64_u8(vpaddq_u8(p, p)), 0);   // bit k: x + k
        if (xb - x < 64) m &= (1ull << (xb - x)) - 1;
        uint64_t t = m ^ ((m << 1) | (run >= 0 ? 1u : 0u));   // bit k: the state changes at x + k
        while (t) {
            const int k = __builtin_ctzll(t);
            t &= t - 1;
            if (run < 0) run = x + k;
            else { if (!emit(run, x + k)) return false; run = -1; }
        }
    }
    if (run >= 0 && !emit(run, xb)) return false;
    return true;
}
#endif

#if defined(RB_X86)
/* The x86 filter's view (bnd16 + the same mw / hw bitsets as the NEON filter's, rescue_prune_x86.h),
 * scanned as rb_components_neon scans the NEON one and for the same reasons: every component at
 * tau >= v.minsc lies inside one run of mw, where hw is exactly the "has a hit" set, so dmaxhit is
 * the last hw bit of the component, and ub / i0 are a vector max / masked min over its diagonals.
 * The arrays are FilterScratch's on both architectures, so the same loads stay inside them: cnt
 * and minrow at least 32 entries past nd, bnd16 at least 64 (VIEW_PAD); lanes and bits outside the
 * range asked for are masked. */
static inline void rb_run_ub_i0_x86(const rescue_prune_view &v, int a, int b, int &ub, int &i0)
{
    const __m128i IO = _mm_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7);
    const __m128i big = _mm_set1_epi16(32767), small = _mm_set1_epi16(-32768), zero = _mm_setzero_si128();
    const __m128i A1 = _mm_set1_epi16((int16_t)(a - 1)), B = _mm_set1_epi16((int16_t)b);
    __m128i mx = small, mn = big, mx2 = small, mn2 = big;
    auto ld = [](const void *p) { return _mm_loadu_si128((const __m128i *)p); };
    /* one block of 8 diagonals; in = lanes inside [a, b) */
    auto edge = [&](int x) {
        const __m128i pos = _mm_add_epi16(IO, _mm_set1_epi16((int16_t)x));
        const __m128i in = _mm_and_si128(_mm_cmpgt_epi16(pos, A1), _mm_cmpgt_epi16(B, pos));
        const __m128i hit = _mm_andnot_si128(_mm_cmpeq_epi16(ld(v.cnt + x), zero), in);
        mx = _mm_max_epi16(mx, _mm_blendv_epi8(small, ld(v.bnd16 + x), in));
        mn = _mm_min_epi16(mn, _mm_blendv_epi8(big, ld(v.minrow + x), hit));
    };
    /* inner blocks lie wholly inside [a, b): two independent accumulator pairs */
    auto inner = [&](int x, __m128i &MX, __m128i &MN) {
        MX = _mm_max_epi16(MX, ld(v.bnd16 + x));
        MN = _mm_min_epi16(MN, _mm_blendv_epi8(ld(v.minrow + x), big, _mm_cmpeq_epi16(ld(v.cnt + x), zero)));
    };
    const int x0 = a & ~7, x1 = b & ~7;
    edge(x0);
    int x = x0 + 8;
    for (; x + 8 < x1; x += 16) { inner(x, mx, mn); inner(x + 8, mx2, mn2); }
    if (x < x1) inner(x, mx, mn);
    if (x1 > x0 && x1 < b) edge(x1);
    mx = _mm_max_epi16(mx, mx2);
    mn = _mm_min_epi16(mn, mn2);
    /* signed max / min of the 8 lanes through PHMINPOSUW (an unsigned min): 32767 - v and
     * v + 32768 both map the int16 range onto [0, 65535], the first reversing the order */
    ub = 32767 - (int)(uint16_t)_mm_extract_epi16(_mm_minpos_epu16(_mm_sub_epi16(big, mx)), 0);
    i0 = (int)(uint16_t)_mm_extract_epi16(_mm_minpos_epu16(_mm_xor_si128(mn, small)), 0) - 32768;
}

static bool rb_components_x86(const rescue_prune_view &v, int tau, int xa, int xb,
                              std::vector<rb_comp> &out, int cap)
{
    using rescue_prune_neon::bitset_next;
    using rescue_prune_neon::bitset_last;
    auto emit = [&](int a, int b) -> bool {
        const int dm = bitset_last(v.hw, a, b);
        if (dm < 0) return true;   // no hit: dropped
        if ((int)out.size() >= cap) return false;
        rb_comp k;
        rb_run_ub_i0_x86(v, a, b, k.ub, k.i0);
        k.dlo = a - v.off; k.dhi = b - 1 - v.off; k.dmaxhit = dm - v.off;
        out.push_back(k);
        return true;
    };
    if (tau == v.minsc) {   // the runs of mw (a whole view with a component list is answered before this)
        for (int d = bitset_next(v.mw, xa, xb, 0); d < xb;) {
            const int b = bitset_next(v.mw, d, xb, ~0ull);
            if (!emit(d, b)) return false;
            d = bitset_next(v.mw, b, xb, 0);
        }
        return true;
    }
    /* tau > v.minsc: runs of bnd >= tau inside [xa, xb), 64 diagonals per bitmask word; run starts
     * and ends are the bit transitions of the word (a branch per run, not per diagonal). */
    static_assert(rescue_prune_neon::FilterScratch<false>::VIEW_PAD >= 64, "a 64-diagonal word must stay in bnd16");
    const __m128i T = _mm_set1_epi16((int16_t)tau);
    int run = -1;   // start of the open run, or -1
    for (int x = xa; x < xb; x += 64) {
        const int16_t *src = v.bnd16 + x;
        uint64_t m = 0;   // bit k: bnd16[x + k] >= tau
        for (int q = 0; q < 4; q++) {
            const __m128i lt0 = _mm_cmpgt_epi16(T, _mm_loadu_si128((const __m128i *)(src + 16 * q)));
            const __m128i lt1 = _mm_cmpgt_epi16(T, _mm_loadu_si128((const __m128i *)(src + 16 * q + 8)));
            m |= (uint64_t)(~(unsigned)_mm_movemask_epi8(_mm_packs_epi16(lt0, lt1)) & 0xFFFFu) << (16 * q);
        }
        if (xb - x < 64) m &= (1ull << (xb - x)) - 1;
        uint64_t t = m ^ ((m << 1) | (run >= 0 ? 1u : 0u));   // bit k: the state changes at x + k
        while (t) {
            const int k = __builtin_ctzll(t);
            t &= t - 1;
            if (run < 0) run = x + k;
            else { if (!emit(run, x + k)) return false; run = -1; }
        }
    }
    if (run >= 0 && !emit(run, xb)) return false;
    return true;
}
#endif

bool rescue_band_components(const rescue_prune_view &v, int tau, int xa, int xb,
                            std::vector<rb_comp> &out, int cap)
{
#if defined(__aarch64__)
    if (v.bnd16 && v.mw && v.hw && tau >= v.minsc) return rb_components_neon(v, tau, xa, xb, out, cap);
#else
    {
        bool ok;
        if (rb_components_listed(v, tau, xa, xb, out, cap, &ok)) return ok;   // the x86 filter's list
    }
#if defined(RB_X86)
    if (v.bnd16 && v.mw && v.hw && tau >= v.minsc) return rb_components_x86(v, tau, xa, xb, out, cap);
#endif
#endif
    /* A SIMD filter's view always carries mw / hw, and plan() asks only for tau >= the filter
     * call's minsc, so those views always take a branch above (aarch64, and the x86 builds with a
     * band kernel). What reaches here is a scalar view (fwd / bwd), or an x86 filter's view in a
     * build without one. */
    if (v.bnd16) {
        const int16_t *b16 = v.bnd16;
        return rb_components_scalar(v, [b16](int x) { return (int)b16[x]; }, tau, xa, xb, out, cap);
    }
    const int32_t *fw = v.fwd, *bw = v.bwd;
    const uint16_t *cn = v.cnt;
    return rb_components_scalar(v, [fw, bw, cn, &v](int x) { return v.base + fw[x] + bw[x] - v.weight(cn[x]); },
                                tau, xa, xb, out, cap);
}

/* ------------------------------------------------------------------------------------------ */
/* score2 (kswv emulation)                                                                     */
/* ------------------------------------------------------------------------------------------ */


/* ------------------------------------------------------------------------------------------ */
/* Planning (mem_matesw_batch_pre)                                                             */
/* ------------------------------------------------------------------------------------------ */

/* The first index in [lo, hi] (lo <= hi) holding the largest value of c[lo .. hi]. Two passes with
 * no dependency from one element to the next, which the compiler turns into vector code: the
 * largest value, then the first block of 16 that holds it (one compare-and-reduce per block) and
 * the element inside that block. A single pass carrying (largest so far, its index) costs a
 * compare and two selects per element in one dependency chain; plan() runs this over every
 * diagonal of a lazy parent's strongest component. Reads only [lo, hi]. */
static inline int rb_first_max_u16(const uint16_t *c, int lo, int hi)
{
    uint16_t top = 0;
    for (int x = lo; x <= hi; x++) top = std::max(top, c[x]);
    int x = lo;
    for (; x + 16 <= hi + 1; x += 16) {
        unsigned any = 0;
        for (int k = 0; k < 16; k++) any |= (unsigned)(c[x + k] == top);
        if (any) break;
    }
    while (c[x] != top) x++;   // top is the value of some element of [x, hi]
    return x;
}

struct rb_walk { int score, qb, qe; };   // the segment's score, first and last query column

/* The best ungapped segment on diagonal d: of equal ones the first to end, then the last to start (a
 * running score back at 0 restarts), which are the end and the start passes 0 and 1 report.
 * Not ungapped_scan / ungapped_walk_mis (ungapped_ext.h): those extend from an h0 seed and stop at
 * 0 rather than restart, treat an N against an N as a match (this floor must count it a mismatch),
 * and cap the window at FP_N_MAX columns, where a rescue diagonal can be longer. */
static inline rb_walk rb_ungapped_diag_walk(const uint8_t *t, int len1, const uint8_t *q, int len2, int d, int a, int b)
{
    const int j0 = std::max(0, -d);
    const int j1 = std::max(j0, std::min(len1 - d, len2));
    const uint8_t *qs = q + j0, *ts = t + j0 + d;
    const int n = j1 - j0, pen = std::max(b, 1);
    /* The running score only climbs along a run of matches, so the best ends a run: take each run
     * whole at its mismatch (and at the end), then charge the mismatch (floored at 0). */
    int cur = 0, best = 0, from = 0, start = 0, qb = 0, qe = -1;
    auto run_end = [&](int at) {
        cur += a * (at - from);
        if (cur > best) { best = cur; qb = start; qe = at - 1; }
    };
    auto mismatch = [&](int at) {
        run_end(at);
        cur -= pen;
        from = at + 1;
        if (cur <= 0) { cur = 0; start = from; }
    };
    int k = 0;
    for (; k + 8 <= n; k += 8) {
        uint64_t wq, wt;
        memcpy(&wq, qs + k, 8);
        memcpy(&wt, ts + k, 8);
        /* a byte mismatches when the codes differ or the query code is not a base (N; an N in the
         * target then differs from a base, or equals the query's N, which the second term catches) */
        uint64_t x = (wq ^ wt) | (wq & 0xFCFCFCFCFCFCFCFCull);
        while (x) {
            const int byte = __builtin_ctzll(x) >> 3;
            mismatch(k + byte);
            x &= ~(0xFFull << (byte * 8));
        }
    }
    for (; k < n; k++)
        if (qs[k] != ts[k] || qs[k] > 3) mismatch(k);
    run_end(n);
    return rb_walk{best, j0 + qb, j0 + qe};
}

int rb_ungapped_diag_score(const uint8_t *t, int len1, const uint8_t *q, int len2, int d, int a, int b)
{
    return rb_ungapped_diag_walk(t, len1, q, len2, d, a, b).score;
}

/* The query columns a parent's bands take: a lazy one has no use for the pad columns. Kept to arm64:
 * narrower bands pass the cost gate more often, and that routing is not timed on x86. */
static inline int rb_lazy_cols(bool lazy, int len2, int quanta)
{
#if defined(__aarch64__)
    return lazy ? len2 : quanta;
#else
    (void)lazy; (void)len2;
    return quanta;
#endif
}

bool RescueBandBatch::plan(const rescue_prune_view &v, const rescue_prune_params &pp, int len1, int len2,
                           int hb, int he, const uint8_t *t, const uint8_t *q)
{
    pending_ = -1;
    /* The view's components are at the filter call's minsc, which must be pp's (the filter ran
     * with pp). minsc <= 255 is the kernels' u8 range (and kswv's score2 threshold byte). */
    const int minsc = pp.minsc;
    if (v.nd < 0 || !pp.valid || !sc_ok_ || v.minsc != minsc || minsc > 255) return false;
    /* pp's costs must be the batch's (set_scoring, called by the caller before planning; under
     * --meth the batch's matrix is the group's, set_matrix): bands planned for one scoring and run
     * under another would not be exact, so a mismatch is a caller bug, not a decline. */
    xassert(sc_.same_costs(pp), "band plan: the filter's scoring is not the batch's");
    /* A cost gate of 0 (BWA3_RESCUE_BAND_COST=0; no tier's default, rb_cost_pct) declines
     * every parent, so skip the component work it would decline afterwards; counted as declined by
     * the cost model, which is what the gate below would do. */
    if (rb_cost_pct() == 0) { stats_.planned_no++; return false; }
    const int quanta = kswv_query_quantum8(len2);
    const int H = he - hb + 1;
    bool ok = v.off == quanta && H > 0;
    c19_.clear();
    if (ok && !rescue_band_components(v, minsc, 0, v.nd, c19_, RB_COMP_CAP)) { ok = false; stats_.comp_cap++; }
    if (ok && c19_.empty()) ok = false;
    int T1 = minsc;
    bool lazy = false;
    rb_walk walk{0, 0, -1};   // a lazy parent's floor segment
    if (ok) {
        int ub1 = 0, ub2 = 0, k1 = 0;
        for (int k = 0; k < (int)c19_.size(); k++) {
            const rb_comp &K = c19_[k];
            if (K.ub > ub1) { ub2 = ub1; ub1 = K.ub; k1 = k; }
            else if (K.ub > ub2) ub2 = K.ub;
        }
#if RB_X86
        /* The x86 kernels' former biased cell was exact only while every H + a + shift <= 255; the
         * signed cell they run now has no such bound (rescue_band_kernel_x86.h), but the refusal
         * is kept so x86 bands exactly the jobs it did. A band H is a local alignment score, so at
         * most len2 * a; the 8-bit kernel path admits len2 * a + shift <= 254 (matesw_use_u8), so
         * this refuses len2 * a + a + shift > 255 (at the default scoring len2 > 250, which the
         * 8-bit admission already excludes). */
        if (len2 * sc_.a + sc_.a + sc_.shift() > 255) ok = false;
#endif
        T1 = std::max(minsc, ub2 / 2);
        /* Lazy score2 (set_lazy): the ungapped floor of the strongest component (the first with the
         * largest bound), on its densest hit diagonal (the first with the most hits; the highest hit
         * diagonal without the counts). Which diagonal is taken only affects how narrow the bands
         * get: any segment on any diagonal is an alignment, so the floor never exceeds S. */
        if (ok && lazy_ && t && q && !sc_.asym) {
            const rb_comp &K = c19_[k1];
            int d = K.dmaxhit;
            if (v.cnt) {
                const int lo = std::max(0, K.dlo + v.off), hi = std::min(v.nd - 1, K.dhi + v.off);
                if (lo <= hi) d = rb_first_max_u16(v.cnt, lo, hi) - v.off;
            }
            walk = rb_ungapped_diag_walk(t, len1, q, len2, d, sc_.a, sc_.b);
            const int floor = walk.score;
            if (floor > minsc) { T1 = floor; lazy = true; stats_.lazy++; }
        }
        /* Tight top band. When the whole hull lies inside the zone [te - Z, te + Z], the true
         * score2 is exactly -1 (every row with R >= minsc is in the hull, so no b[] anchor can be
         * out of zone), and round 1 is final as soon as S >= T1 (run_pass0's termination test).
         * Containment needs S >= len2 - 1 in practice (the hull starts at the primary's first hit
         * row - (K - 1) ~ te - len2 + 1, and a mismatched primary's out-of-zone rising edge is a
         * genuine kswv score2 contributor), so predict with S = ub1 (a mismatch costs the score and
         * the bound about the same) and only when ub1 <= a len2 (above that the bound is repeat
         * noise). A wrong prediction only costs a round 2 (exact either way). */
        const int delta = rb_tight_delta();
        if (delta > 0 && !lazy) {
            const rb_comp *K1 = &c19_[0];
            for (const rb_comp &K : c19_) if (K.ub > K1->ub) K1 = &K;
            const int Tt = std::max(minsc, ub1 - delta);
            const int te_pred = K1->dmaxhit + len2 - 1 - hb, Zp = sc_.zone(ub1);
            if (ub1 <= sc_.a * len2 && Tt > T1 && te_pred - Zp <= 0 && te_pred + Zp >= H - 1) { T1 = Tt; stats_.tight++; }
        }
    }
    const std::vector<rb_comp> *cT = &c19_;
    if (ok && T1 > minsc) {
        cT_.clear();
        for (const rb_comp &K : c19_)
            /* K.ub is the max bound over K's diagonals, so K holds no diagonal with bound >= T1
             * when K.ub < T1: the scan would find nothing. */
            if (K.ub >= T1 && !rescue_band_components(v, T1, K.dlo + v.off, K.dhi + v.off + 1, cT_, RB_COMP_CAP)) {
                ok = false; stats_.comp_cap++; break;
            }
        cT = &cT_;
    }
    /* Band of component K at threshold tau, in parent (hull) coordinates; false if it would leave
     * the hull (cannot happen: the hull is the union of the minsc extents, which contain every
     * extent at tau >= minsc -- checked anyway, and the parent then keeps the hull). */
    const int cols = rb_lazy_cols(lazy, len2, quanta);
    auto to_band = [&](const rb_comp &K, int tau, rb_band &b) -> bool {
        const int i0 = std::max(0, K.i0);
        const int i1 = std::min(len1 - 1, K.dmaxhit + cols - 1 + pp.tail(K.ub, tau));
        b.r0 = i0 - hb; b.r1 = i1 - hb;
        if (b.r0 < 0 || b.r1 >= H || b.r0 > b.r1) return false;
        b.dlo = std::max(K.dlo - hb, b.r0 - cols + 1);   // cells below: j >= cols, nonexistent
        b.dhi = std::min(K.dhi - hb, b.r1);              // cells above: j < 0, nonexistent
        b.ub = K.ub;
        if (b.dlo > b.dhi) return false;
        /* Rows with no live cell: r < dlo (every j < 0: H = 0, so starting at dlo is the same zero
         * state) and r > dhi + cols - 1 (every j >= cols). */
        b.r0 = std::max(b.r0, b.dlo);
        b.r1 = std::min(b.r1, b.dhi + cols - 1);
        return b.r0 <= b.r1;
    };
    const size_t b0 = bands_.size();
    if (ok) {
        long cost = 0;
        for (const rb_comp &K : *cT) {
            rb_band b;
            if (!to_band(K, T1, b)) { ok = false; break; }
            bands_.push_back(b);
            /* per row the kernel computes at most min(width, cols) cells (live-cell clipping) */
            cost += (long)(b.r1 - b.r0 + 1) * (std::min(b.dhi - b.dlo + 1, cols) + RB_OVH);
        }
        if (ok && cost * 100 >= (long)H * quanta * rb_cost_pct()) { ok = false; stats_.planned_no++; }
    }
    /* One diagonal alone holds a bound reaching the floor: every alignment scoring that much lies on
     * it, so without a gap, and the floor's segment is the result. It needs no band, and no pass 1. */
    const bool walked = ok && lazy && cT->size() == 1 && (*cT)[0].dlo == (*cT)[0].dhi && T1 + sc_.shift() < 255;
    if (walked) bands_.resize(b0);
    const size_t c0 = bands_.size();
    if (ok && T1 > minsc && !lazy) {   // round 2's bands (a lazy parent has no round 2)
        for (const rb_comp &K : c19_) {
            rb_band b;
            if (!to_band(K, minsc, b)) { ok = false; break; }
            bands_.push_back(b);
        }
    }
    if (!ok) {
        bands_.resize(b0);
#if RB_SINGLE
        /* One-band routing: a parent declined past the hard checks above runs its hull as one band. */
        if (single_ && v.off == quanta && H > 0) {
            push_single(H, len2, minsc);
            stats_.single_dec++;
            return true;
        }
#endif
    } else {
        parent_rec r;
        r.b0 = (int32_t)b0; r.nb = (int32_t)(c0 - b0);
        r.c0 = (int32_t)c0; r.nc = (int32_t)(bands_.size() - c0);
        r.T1 = T1; r.minsc = minsc; r.lazy = lazy;
        r.walked = walked; r.qb = walk.qb; r.qe = walk.qe; r.d = walked ? (*cT)[0].dlo - hb : 0;
        pending_ = (int)recs_.size();
        recs_.push_back(r);
    }
    return ok;
}

#if RB_SINGLE
void RescueBandBatch::push_single(int H, int len2, int minsc)
{
    rb_band b;
    b.r0 = 0; b.r1 = H - 1;
    /* Every real cell. The diagonals below hold pad cells only, which an in-row gap alone reaches; the
     * rows such a path tops are topped through the last real column's diagonal too (rb_pad_rows). */
    b.dlo = -(len2 - 1); b.dhi = H - 1;
    b.ub = 0;
    parent_rec r;
    r.b0 = (int32_t)bands_.size(); r.nb = 1;
    r.c0 = r.b0 + 1; r.nc = 0;
    r.T1 = minsc; r.minsc = minsc; r.lazy = 0; r.walked = 0;
    r.defer_s2 = lazy_ && !sc_.asym;
    bands_.push_back(b);
    pending_ = (int)recs_.size();
    recs_.push_back(r);
}

bool RescueBandBatch::plan_full(const rescue_prune_params &pp, int len1, int len2, const uint8_t *t,
                                const uint8_t *q, int64_t rb, uint64_t mate)
{
    pending_ = -1;
    const int minsc = pp.minsc;
    if (!single_ || !pp.valid || !sc_ok_ || minsc > 255 || len1 <= 0 || rb_cost_pct() == 0) return false;
    /* The band (len1 + quanta - 1 diagonals) must fit rb_qe_scan's query-end encoding (k = chunk * 255
     * + off - 1, one byte each, so k <= RB_QE_MAX_W - 1): a wider one would wrap the chunk byte and
     * misplace qe. Pruned windows never come near it (WCAP rows plus QCAP query bases, both in
     * rescue_prune.h). In the aligner a FULL window reaches it only past about 65,000 rows
     * (kswv_window_fits admits up to KSWV_MAX_LEN1), which RB_FULL_MAX_ROWS below declines too, so
     * this binds first only for a direct caller (the band harness, unit tests). */
    if ((long) len1 + kswv_query_quantum8(len2) - 1 > RB_QE_MAX_W) return false;
    /* A window taller than RB_FULL_MAX_ROWS runs kswv (see RB_FULL_MAX_ROWS). */
    if (len1 > RB_FULL_MAX_ROWS) return false;
    xassert(sc_.same_costs(pp), "band plan: the filter's scoring is not the batch's");
    /* The band kernel holds no N (the filter's FULL also covers windows with one). */
    uint8_t orv = 0;
    for (int k = 0; k < len1; k++) orv |= t[k];
    for (int k = 0; k < len2; k++) orv |= q[k];
    if (orv & 0xFC) return false;
    push_single(len1, len2, minsc);
    recs_.back().rb = rb; recs_.back().mate = mate;
    stats_.single_full++;
    return true;
}

/* The most rows an alignment of positive score spans: its query bases plus its deleted ones, D, where
 * a len2 - o_del - e_del D > 0. */
static inline int rb_max_span(const rb_scoring &sc, int len2)
{
    return len2 + std::max(0, (sc.a * len2 - sc.o_del - 1) / sc.e_del);
}

/* Overlapping FULL windows of one mate (plan_full()'s rb and mate): the rows a window shares with the
 * next one by position, which must end at or past its own end, are aligned in the next one only. The
 * window runs its head, up to rb_max_span rows past the next one's first row, by shortening its band;
 * merge_windows() completes its result. Exact: an alignment that starts above the next window
 * ends inside the head, so past the head every positive cell of the window's DP is the next one's
 * cell too. Only parents whose score2 may be left pending: no row maxima of the whole window exist. */
void RescueBandBatch::link_windows(const SeqPair *pairs, int nb)
{
    wins_.clear();
    keep_.clear();
    for (int i = 0; i < nb; i++) {
        const SeqPair &sp = pairs[i];
        const parent_rec &rec = recs_[regid2parent_[sp.regid]];
        if (rec.defer_s2 && rec.rb >= 0) wins_.push_back(win{rec.mate, rec.rb, i, sp.len1, sp.len2, sp.len1});
    }
    std::sort(wins_.begin(), wins_.end(), [](const win &x, const win &y) {
        return x.mate != y.mate ? x.mate < y.mate : x.rb != y.rb ? x.rb < y.rb : x.i < y.i;
    });
    for (size_t k = 0; k + 1 < wins_.size(); k++) {
        win &x = wins_[k];
        const win &y = wins_[k + 1];
        if (x.mate != y.mate || y.rb + y.len1 < x.rb + x.len1) continue;
        const int64_t rows = y.rb - x.rb + rb_max_span(sc_, x.len2);
        if (rows >= x.len1) continue;
        x.rows = (int)rows;
        stats_.linked++;
        rb_band &b = bands_[recs_[regid2parent_[pairs[x.i].regid]].b0];
        b.r1 = b.dhi = x.rows - 1;
        for (size_t j = k + 1; j < wins_.size() && wins_[j].mate == x.mate && wins_[j].rb < x.rb + x.len1; j++) {
            const int in = (int)(x.rb + x.len1 - wins_[j].rb);   // j's rows inside x
            int32_t &at = ps_[wins_[j].i].keep_at;
            at = at ? std::min(at, in) : in;
        }
    }
}

/* Complete the windows link_windows() shortened, once every band has run: the best of the head and of
 * the later windows' rows inside this one, the earlier window's on a tie (it ends first or level,
 * since it holds the later one's rows up to its own end). A later window whose best end lies past
 * this one's kept its row maxima (keep_), which give the score and end row here but not qe: a second
 * band then runs the rows an alignment ending there can span. In window order, so that the later
 * windows read here still hold the results of their own bands. score2 is left pending at minsc too:
 * the caller computes it at any score. */
void RescueBandBatch::merge_windows()
{
    for (size_t k = 0; k < wins_.size(); k++) {
        const win &x = wins_[k];
        if (x.rows == x.len1) continue;
        pstate &p = ps_[x.i];
        parent_rec &rec = recs_[p.rec];
        bool have_qe = true;
        for (size_t j = k + 1; j < wins_.size() && wins_[j].mate == x.mate && wins_[j].rb < x.rb + x.len1; j++) {
            const pstate &y = ps_[wins_[j].i];
            const int d = (int)(wins_[j].rb - x.rb), in = x.len1 - d;
            if (y.S <= p.S) continue;
            if (y.te < in) { p.S = y.S; p.te = y.te + d; p.qe = y.qe; have_qe = true; continue; }
            const uint8_t *R = keep_.data() + y.kept;
            for (int r = 0; r < in; r++)
                if (R[r] > p.S) { p.S = R[r]; p.te = r + d; have_qe = false; }
        }
        p.s2 = p.S >= rec.minsc ? RB_SCORE2_PENDING : -1;
        p.te2 = -1;
        if (have_qe || p.S < rec.minsc) continue;
        rb_band b;
        b.r0 = std::max(0, p.te - rb_max_span(sc_, x.len2) + 1); b.r1 = p.te;
        b.dlo = b.r0 - (x.len2 - 1); b.dhi = b.r1;
        b.ub = 0;
        rec.c0 = (int32_t)bands_.size(); rec.nc = 1;   // the second band
        bands_.push_back(b);
        p.keep_at = 0;
        r2buf_.push_back(x.i);
        stats_.linked_qe++;
    }
}
#endif

void RescueBandBatch::commit(int regid)
{
    if ((int)regid2parent_.size() <= regid) regid2parent_.resize((size_t)regid + 1024, -1);
    regid2parent_[regid] = pending_;
    pending_ = -1;
}

int RescueBandBatch::partition(SeqPair *pairs, int n)
{
    if (recs_.empty()) return 0;
    if ((int)spscratch_.size() < n) spscratch_.resize(n);
    int nb = 0;
    for (int i = 0; i < n; i++) if (banded(pairs[i].regid)) nb++;
    if (nb == 0) return 0;
    int a = 0, o = nb;
    for (int i = 0; i < n; i++) spscratch_[banded(pairs[i].regid) ? a++ : o++] = pairs[i];
    memcpy(pairs, spscratch_.data(), (size_t)n * sizeof(SeqPair));
    return nb;
}

void RescueBandBatch::reset()
{
    if (rb_stats_on()) {
        g_rb_stats.parents += stats_.parents; g_rb_stats.bands1 += stats_.bands1;
        g_rb_stats.bands2 += stats_.bands2; g_rb_stats.r2_band += stats_.r2_band;
        g_rb_stats.r2_kswv += stats_.r2_kswv; g_rb_stats.single += stats_.single;
        g_rb_stats.cells_req += stats_.cells_req; g_rb_stats.cells_pad += stats_.cells_pad;
        g_rb_stats.hull_cells += stats_.hull_cells; g_rb_stats.groups += stats_.groups;
        g_rb_stats.planned_no += stats_.planned_no; g_rb_stats.comp_cap += stats_.comp_cap;
        g_rb_stats.tight += stats_.tight; g_rb_stats.lazy += stats_.lazy;
        g_rb_stats.p1_band += stats_.p1_band; g_rb_stats.p1_kswv += stats_.p1_kswv;
        g_rb_stats.p1_guard += stats_.p1_guard;
        g_rb_stats.p1_cells_pad += stats_.p1_cells_pad; g_rb_stats.p1_wpad += stats_.p1_wpad;
        g_rb_stats.groups512 += stats_.groups512; g_rb_stats.walked += stats_.walked;
#if RB_SINGLE
        g_rb_stats.single_dec += stats_.single_dec; g_rb_stats.single_full += stats_.single_full;
        g_rb_stats.linked += stats_.linked; g_rb_stats.linked_qe += stats_.linked_qe;
        g_rb_stats.deferred += stats_.deferred;
#endif
        stats_ = rescue_band_stats();
    }
    /* regid2parent_ entries are rewritten by commit() for every regid of the next batch. */
    recs_.clear();
    bands_.clear();
    p1_.clear();
    pending_ = -1;
}

/* ------------------------------------------------------------------------------------------ */
/* NEON 16-lane banded kernel                                                                  */
/* ------------------------------------------------------------------------------------------ */
/* Band coordinates: cell (row r, band k) of lane l is (i, d) = (r0_l + r, dlo_l + k) in parent
 * coordinates, query column j = r - k + o_l with o_l = r0_l - dlo_l. Diagonal predecessor = same
 * k previous row, E predecessor = k - 1 previous row, F predecessor = k + 1 same row (so k runs
 * W-1 .. 0). The query SoA is indexed by p = r - k + C (C = W - 1, lane-uniform):
 * A[p][l] = code(q_l[p - C + o_l]), so every cell reads one lane-uniform address (no gather).
 * Every lane of a group runs the group's width W: a lane's band is WIDENED to W (more diagonals
 * above its own), which rescue_band.h shows is exact, so no per-lane width mask is needed.
 *
 * Query codes: base 0..3; N -> 8; pad [len2, quanta) -> 0x40; nonexistent (j < 0 or
 * j >= quanta) -> 0xC0. 0x40 and 0xC0 index outside the 16-entry table, so vqtbl1q gives 0: the
 * pad scores 0 exactly like kswv's NEON_QPAD8 column (m11 = h00). Ref codes: base 0..3; N -> 4;
 * rows past the lane's range -> 0x80 (also the row-inactive flag). Score index = q ^ r:
 * 0 match (+a), 1..3 mismatch (-b), 4..15 N (-1) -- the kswv table (rb_work::tbl).
 * Nonexistent cells: j < 0 cells have only j < 0 (or row -1) predecessors and score 0, so they
 * stay H = E = F = 0 by induction; j >= quanta cells never feed a j < quanta cell (diagonal, E and
 * F all move to larger or equal j), so they are only excluded from the row max and the qe
 * snapshot (QL mask). The F chain is the 2-cell prefix-scan form: h0 (everything but F) does not
 * depend on F, so f_in(k-1) = max(h0(k) - oe_ins, f_in(k) - e_ins) and f_in(k-2) =
 * max(h0(k-1) - oe_ins, h0(k) - oe_ins - e_ins, f_in(k) - 2 e_ins): one qsub + max per two cells
 * on the loop-carried path (the same values as the 1-cell recurrence; 7 / 1 / 2 at the default
 * scoring). Sym: deletion and insertion open / extend alike, so one h0 - oe serves both gaps.
 * qe = min j with H == gmax in row te == max k; lanes that improved snapshot their row's H at the
 * end of each run of consecutive improving rows (double-buffered H keeps row r-1 available). */
#if defined(__aarch64__)
namespace {

struct rb_work {
    std::vector<uint8_t> A, QL, REF, H, E, R, SNAP, ST, RL, LC;
    alignas(16) uint16_t te[16];
    alignas(16) uint8_t gmax[16];
    /* Per-lane early-exit target (pass 1: the pass-0 score S; 0 for empty lanes). */
    alignas(16) uint8_t target[16];
    /* Per-lane qe threshold (rb_dp_wave2): qe is read off H only for a lane whose gmax reaches it,
     * since a lower result is never read for its qe (pass 0: the parent's minsc; pass 1: the
     * target S). 0 reads every lane's. */
    alignas(16) uint8_t thr[16];
    /* rb_dp_wave2's qe: band index of the lane's qe cell, k = kb_chunk * 255 + kb_off - 1
     * (rb_qe_scan); the other kernels leave it unset and snapshot the H row instead (SNAP). */
    alignas(16) uint8_t kb_chunk[16], kb_off[16];
    /* rb_dp_wave2, pass 0: row r's H at band index r + olast, the last real query column of the lanes
     * whose pad columns run_jobs left out (rb_pad_rows), goes to LC row r + 16 (0 outside the band). */
    int olast;
    alignas(16) uint8_t padm[16];   // 0xFF for those lanes, 0 for the others
    /* The batch scoring (rb_set_scoring): score table indexed by q ^ r (0 match +a, 1..3 mismatch -b,
     * 4..15 N -1), and the gap constants: E (vertical, deletion) opens at oe_del = o_del + e_del and
     * extends by e_del, F (in-row, insertion) likewise with the insertion costs. */
    alignas(16) int8_t tbl[16];
    uint8_t oe_del, e_del, oe_ins, e_ins;
    template <class V> static void fit(V &v, size_t n) { if (v.size() < n) v.resize(n); }
};

static inline void rb_set_scoring(rb_work &w, const rb_scoring &sc)
{
    if (sc.asym) {
        for (int i = 0; i < 16; i++) w.tbl[i] = sc.mat16[i];
    } else {
        w.tbl[0] = (int8_t)sc.a;
        for (int i = 1; i < 4; i++) w.tbl[i] = (int8_t)-sc.b;
        for (int i = 4; i < 16; i++) w.tbl[i] = -1;
    }
    /* Bytes, as kswv loads them; rb_scoring::valid (kswv8_scoring_ok) bounds o + e by 255. */
    w.oe_del = (uint8_t)(sc.o_del + sc.e_del); w.e_del = (uint8_t)sc.e_del;
    w.oe_ins = (uint8_t)(sc.o_ins + sc.e_ins); w.e_ins = (uint8_t)sc.e_ins;
}

static inline uint64_t rb_mask16(uint8x16_t m)
{
    return vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(vreinterpretq_u16_u8(m), 4)), 0);
}

/* ST holds 16 lane-major rows of stride `stride` (a multiple of 16); write n * 16 interleaved
 * bytes (position-major, lane-minor) to dst. */
static inline void rb_transpose_to(const uint8_t *ST, int stride, int n, uint8_t *dst)
{
    uint8x16_t r[16];
    for (int b = 0; b < n; b += 16) {
        for (int l = 0; l < 16; l++) r[l] = vld1q_u8(ST + (size_t)l * stride + b);
        neon_transpose16x16_u8(r);
        const int m = std::min(16, n - b);
        for (int t = 0; t < m; t++) vst1q_u8(dst + (size_t)(b + t) * 16, r[t]);
    }
}

/* Copy row `row`'s H into SNAP for the lanes in msk (live cells only; dead cells 0). */
static inline void rb_snapshot(rb_work &w, const uint8_t *Hrow, int row, int W, uint8x16_t msk)
{
    uint8_t *SNAP = w.SNAP.data();
    const uint8_t *qp = w.QL.data() + (size_t)row * 16;
    for (int k = W - 1; k >= 0; k--, qp += 16) {
        const uint8x16_t m = vandq_u8(msk, vld1q_u8(qp));
        vst1q_u8(SNAP + k * 16, vbslq_u8(m, vld1q_u8(Hrow + k * 16), vbicq_u8(vld1q_u8(SNAP + k * 16), msk)));
    }
}

/* omax = max over lanes of o_l, ominq = min over lanes of (o_l - quanta_l + 1): row r only computes
 * k in [max(0, r + ominq), min(W - 1, r + omax)], the union of the lanes' live cells
 * (0 <= j < quanta_l). Cells above that range are j < 0 in every lane: never written, so they stay 0
 * in both H buffers and in E, which is exactly their value. Cells below it are j >= quanta in every
 * lane: dead, and they only ever feed dead cells, so skipping them changes nothing live. Both bounds
 * advance by one per row, so every computed cell's predecessors were computed (or are those zeros). */
/* early: stop after the first row in which every lane's gmax has reached w.target. Pass 1 only:
 * there gmax can never exceed the target S, so once a lane reaches S no later row improves it, and
 * its te (last strict improvement) and qe snapshot (taken for that row at the latest when the loop
 * ends) are final -- exactly kswv's freeze at KSW_XSTOP. */
/* FScan selects the G-based cell (see RB_CELL1). The two instantiations can differ in band cells
 * off every optimal path, but agree on every value the caller reads -- gmax, te, the SNAP cells
 * equal to gmax, and the rows R the merge uses -- so every output is the same (RB_CELL1). */
/* Score-table index of query code q against reference code r (REF): q ^ r. Under --meth's
 * asymmetric table REF holds r << 2 (run_jobs), and q ^ (r << 2) = (r << 2) | q for bases, since
 * the bits are disjoint (rb_scoring::asym); the pad and inactive codes land outside the table
 * either way. */
/* The kernels' scoring constants for form SC (rb_scoring::form): the table and the gap constants
 * (oe = open + extend, e = extend; insertion on F, deletion on E) as vectors. RB_SC_DFLT folds the
 * default scoring's values in as immediates -- the code the kernels were derived and measured in;
 * RB_SC_SYM takes the batch's table and one constant pair for both gap types (the deletion vectors
 * alias the insertion ones, so the register set is the default form's); RB_SC_GEN takes both pairs. */
static const int8_t rb_tbl_dflt[16] __attribute__((aligned(16))) = {1, -4, -4, -4, -1, -1, -1, -1,
                                                                     -1, -1, -1, -1, -1, -1, -1, -1};
template <int SC>
struct rb_consts {
    uint8x16_t tbl, vOI, vEI, vEI2, vOD, vED;
    explicit rb_consts(const rb_work &w)
    {
        tbl = vld1q_u8((const uint8_t *)(SC == RB_SC_DFLT ? rb_tbl_dflt : w.tbl));
        vOI = vdupq_n_u8(SC == RB_SC_DFLT ? 7 : w.oe_ins);
        vEI = vdupq_n_u8(SC == RB_SC_DFLT ? 1 : w.e_ins);
        vEI2 = vdupq_n_u8(SC == RB_SC_DFLT ? 2 : (uint8_t)std::min(255, 2 * w.e_ins));
        vOD = SC == RB_SC_GEN ? vdupq_n_u8(w.oe_del) : vOI;
        vED = SC == RB_SC_GEN ? vdupq_n_u8(w.e_del) : vEI;
    }
};

template <bool FScan, int SC>
static long rb_dp_core(rb_work &w, int W, int NR, int omax, int ominq, int omaskq, bool early)
{
    constexpr bool Sym = SC != RB_SC_GEN;
    long computed = 0;
    const rb_consts<SC> K(w);
    const uint8x16_t tbl = K.tbl, vOI = K.vOI, vEI = K.vEI, vEI2 = K.vEI2, vOD = K.vOD, vED = K.vED;
    const uint8x16_t v80 = vdupq_n_u8(0x80);
    uint8_t *Hc = w.H.data(), *Hp = Hc + (size_t)W * 16, *E = w.E.data();
    const uint8_t *A = w.A.data(), *QL = w.QL.data(), *REF = w.REF.data();
    uint8_t *Rout = w.R.data();
    memset(Hc, 0, (size_t)W * 32);
    memset(E, 0, (size_t)(W + 1) * 16);
    uint8x16_t gmax = vdupq_n_u8(0), pend = vdupq_n_u8(0);
    const uint8x16_t tgt = vld1q_u8(w.target);
    int rlast = NR - 1;
    uint16x8_t te_lo = vdupq_n_u16(0), te_hi = vdupq_n_u16(0);
    for (int r = 0; r < NR; r++) {
        const uint8x16_t rref = vld1q_u8(REF + (size_t)r * 16);
        uint8x16_t f = vdupq_n_u8(0), rmax = vdupq_n_u8(0);
        const int khi = std::min(W - 1, r + omax), klo = std::max(0, r + ominq);
        computed += khi >= klo ? khi - klo + 1 : 0;
        const size_t p0 = (size_t)(r + (W - 1 - khi)) * 16;                    // p = r + W-1-k
        const uint8_t *ap = A + p0, *qp = QL + p0;
        int k = khi;
        /* k >= kun: every real lane has j < quanta (or j < 0, where H is 0), so the live mask is
         * not needed; below kun some lane may sit on a dead (j >= quanta) cell. */
        const int kun = std::max(klo, r + omaskq);
#define RB_CELL2(MASK)                                                                          \
        {                                                                                      \
            const uint8x16_t qa = vld1q_u8(ap), qb = vld1q_u8(ap + 16);   /* cells k, k-1 */  \
            const uint8x16_t ea = vld1q_u8(E + k * 16), eb = vld1q_u8(E + (k - 1) * 16);      \
            const int8x16_t sa = vreinterpretq_s8_u8(vqtbl1q_u8(tbl, veorq_u8(qa, rref)));    \
            const int8x16_t sb = vreinterpretq_s8_u8(vqtbl1q_u8(tbl, veorq_u8(qb, rref)));    \
            const uint8x16_t h0a = vmaxq_u8(vsqaddq_u8(vld1q_u8(Hp + k * 16), sa), ea);       \
            const uint8x16_t h0b = vmaxq_u8(vsqaddq_u8(vld1q_u8(Hp + (k - 1) * 16), sb), eb); \
            const uint8x16_t h07a = vqsubq_u8(h0a, vOI), h07b = vqsubq_u8(h0b, vOI);          \
            const uint8x16_t fb = vmaxq_u8(h07a, vqsubq_u8(f, vEI));       /* f_in(k-1) */    \
            const uint8x16_t ha = vmaxq_u8(h0a, f), hb = vmaxq_u8(h0b, fb);                    \
            f = vmaxq_u8(vmaxq_u8(h07b, vqsubq_u8(h07a, vEI)), vqsubq_u8(f, vEI2)); /* f_in(k-2) */ \
            vst1q_u8(Hc + k * 16, ha);                                                         \
            vst1q_u8(Hc + (k - 1) * 16, hb);                                                   \
            /* FScan: row max over G (h0), E opened from G - 7 (see RB_CELL1). */            \
            const uint8x16_t ra = FScan ? h0a : ha, rb = FScan ? h0b : hb;                    \
            if (MASK) rmax = vmaxq_u8(rmax, vmaxq_u8(vandq_u8(ra, vld1q_u8(qp)), vandq_u8(rb, vld1q_u8(qp + 16)))); \
            else rmax = vmaxq_u8(rmax, vmaxq_u8(ra, rb));                                      \
            /* Cell k writes E slot k+1 and cell k-1 writes slot k, which cell k already read. */ \
            const uint8x16_t hda = FScan ? (Sym ? h07a : vqsubq_u8(h0a, vOD)) : vqsubq_u8(ha, vOD); \
            const uint8x16_t hdb = FScan ? (Sym ? h07b : vqsubq_u8(h0b, vOD)) : vqsubq_u8(hb, vOD); \
            vst1q_u8(E + (k + 1) * 16, vmaxq_u8(hda, vqsubq_u8(ea, vED)));                     \
            vst1q_u8(E + k * 16, vmaxq_u8(hdb, vqsubq_u8(eb, vED)));                           \
        }
/* FScan, the kswv G-based cell in band coordinates (E opens from G - oe_del, F from G - oe_ins; one
 * shared subtraction when they agree). Here the gap carried in a register is F, the
 * in-row gap (query advances, k - 1, same row), and E is the one carried through memory, the
 * vertical gap (reference advances: slot k + 1 read by row r + 1 at k + 1, same query column).
 * h0 = max(diagonal, E) is G, and F already opens from it, so F -> E (vertical opened straight
 * out of an in-row gap) is the transition E carries and F does not have the mirror of. FScan
 * opens E from G - 7 as well: one sat(G - 7) serves both gaps and E no longer waits on F.
 *  - Values: the zero-state DP keeps every alignment path except those with an in-row gap run
 *    immediately followed by a vertical one. Such a path's twin, the same two runs in the other
 *    order between the same two cells, scores the same (the two runs' costs either way round) and F
 *    admits it. In the FULL DP that makes every H equal (kswv's point 1 at
 *    KSWV_NEON_U8_CELL_PAIR_FS). In a band the twin can leave it -- vertical first climbs to
 *    band index k + b, possibly past W - 1 -- so the band values need not match the original
 *    kernel's. What the band path relies on still holds: (i) any restricted DP never exceeds the
 *    full DP; (ii) the band holds the full-DP value at the end of every alignment scoring >= tau
 *    (pass 0) or of A* (pass 1) -- rescue_band.h -- because that alignment, if optimal with an
 *    in-row run next to a vertical one, has an equally scoring twin (swapping runs never merges
 *    or splits a run of an OPTIMAL alignment, so repeated swaps remove every such adjacency), and
 *    the twin lies in the band too: pass 0's containment covers EVERY alignment scoring >= tau,
 *    and pass 1's diagonal range [-Imax, Dmax] bounds every prefix of any alignment with A*'s
 *    I and D counts. gmax, te, the qe column (cells equal to gmax: exact by (i) + (ii)), the
 *    early exit and the rows R the merge reads are therefore those of the original kernel.
 *  - Row max over G, not H: within a row F only carries earlier cells' G decayed (F = 0 at khi,
 *    sat(x - 7) <= x), and those cells are live or j < 0 (G = 0) -- dead j >= quanta cells lie
 *    after every live one -- so the row max over H equals the row max over G, masked or not.
 *    SNAP still copies H (rb_snapshot reads Hc/Hp, which hold H). */
#define RB_CELL1(MASK)                                                                          \
        {                                                                                      \
            const uint8x16_t q = vld1q_u8(ap);                                                 \
            const uint8x16_t e = vld1q_u8(E + k * 16);                                         \
            const int8x16_t sc = vreinterpretq_s8_u8(vqtbl1q_u8(tbl, veorq_u8(q, rref)));     \
            const uint8x16_t h0 = vmaxq_u8(vsqaddq_u8(vld1q_u8(Hp + k * 16), sc), e);          \
            const uint8x16_t h = vmaxq_u8(h0, f);                                              \
            vst1q_u8(Hc + k * 16, h);                                                          \
            const uint8x16_t r_ = FScan ? h0 : h;                                              \
            rmax = vmaxq_u8(rmax, (MASK) ? vandq_u8(r_, vld1q_u8(qp)) : r_);                   \
            const uint8x16_t h07 = vqsubq_u8(h0, vOI);                                         \
            const uint8x16_t hd = FScan ? (Sym ? h07 : vqsubq_u8(h0, vOD)) : vqsubq_u8(h, vOD); \
            vst1q_u8(E + (k + 1) * 16, vmaxq_u8(hd, vqsubq_u8(e, vED)));                       \
            f = vmaxq_u8(h07, vqsubq_u8(f, vEI));                                              \
        }
        for (; k >= kun + 1; k -= 2, ap += 32, qp += 32) RB_CELL2(false)
        if (k == kun) { RB_CELL1(false) k--; ap += 16; qp += 16; }
        for (; k >= klo + 1; k -= 2, ap += 32, qp += 32) RB_CELL2(true)
        for (; k >= klo; k--, ap += 16, qp += 16) RB_CELL1(true)
#undef RB_CELL2
#undef RB_CELL1
        vst1q_u8(Rout + (size_t)r * 16, rmax);
        const uint8x16_t imp = vandq_u8(vcgtq_u8(rmax, gmax), vcltq_u8(rref, v80));
        const uint8x16_t flush = vbicq_u8(pend, imp);
        if (rb_mask16(flush)) rb_snapshot(w, Hp, r - 1, W, flush);
        gmax = vbslq_u8(imp, rmax, gmax);
        const uint16x8_t rv = vdupq_n_u16((uint16_t)r);
        te_lo = vbslq_u16(vreinterpretq_u16_u8(vzip1q_u8(imp, imp)), rv, te_lo);
        te_hi = vbslq_u16(vreinterpretq_u16_u8(vzip2q_u8(imp, imp)), rv, te_hi);
        pend = imp;
        std::swap(Hc, Hp);
        rlast = r;
        if (early && vminvq_u8(vcgeq_u8(gmax, tgt)) == 0xFF) break;
    }
    if (rb_mask16(pend)) rb_snapshot(w, Hp, rlast, W, pend);
    vst1q_u16(w.te, te_lo);
    vst1q_u16(w.te + 8, te_hi);
    vst1q_u8(w.gmax, gmax);
    return computed;
}

/* qe of the lanes in msk, read off row `row` (H in Hrow; gmax is those lanes' gmax, which this row
 * reached): the largest band index k in the row's computed range [klo, khi] whose live cell holds
 * gmax -- the same cell rb_snapshot + lane_result find, without copying the row. Cells outside the
 * range are never read (in rb_dp_wave2's ring they hold another row's values or the one-cell zero;
 * in the snapshot, cells above khi are j < 0 and those below klo dead, j >= quanta).
 * The index is kept as two bytes, k = chunk * 255 + off - 1: within a chunk of 255 indices the
 * position kv = 1..255 of the last match is kept by one select per cell, scanning k upward, so 0
 * means no match; the last matching chunk wins. A scanned lane always matches: its row max over live
 * cells was gmax in this row (FScan: the row max over H equals the row max over G, RB_CELL1).
 * Lanes outside msk keep their values.
 *  - No live mask: every dead cell of a lane (j >= quanta, k <= row + o_l - quanta_l) lies below every
 *    live one, and a lane in msk has a live cell holding gmax, so the largest matching k is live with
 *    or without the mask; cells before the query start (j < 0) hold 0, and such a lane's gmax > 0.
 *  - Two cells share one position vector kv (the even slot's): m1 keeps the odd slot's position less
 *    one (at most 254), so both selects take the same kv, and since each slot's matches arrive in
 *    increasing k, its last select holds its largest.
 * Cost: 1 load + 2 ops per cell-vector over the row's range, against 3 loads + 4 ops + 1 store over
 * all W slots for the row copy. */
static inline void rb_qe_scan(rb_work &w, const uint8_t *Hrow, int row, int W, int omax, int ominq,
                              uint8x16_t msk, uint8x16_t gmax)
{
    const int khi = std::min(W - 1, row + omax), klo = std::max(0, row + ominq);
    const uint8x16_t v2 = vdupq_n_u8(2);
    uint8x16_t chunk = vld1q_u8(w.kb_chunk), off = vld1q_u8(w.kb_off);
    for (int k0 = klo, c = klo / 255; k0 <= khi; k0 = (c + 1) * 255, c++) {
        const int k1 = std::min(khi, c * 255 + 254);
        uint8x16_t m0 = vdupq_n_u8(0), m1 = vdupq_n_u8(0);
        uint8x16_t kv = vdupq_n_u8((uint8_t)(k0 - c * 255 + 1));
        const uint8_t *hp = Hrow + (size_t)k0 * 16;
        int k = k0;
        for (; k + 1 <= k1; k += 2, hp += 32, kv = vaddq_u8(kv, v2)) {
            m0 = vbslq_u8(vceqq_u8(vld1q_u8(hp), gmax), kv, m0);
            m1 = vbslq_u8(vceqq_u8(vld1q_u8(hp + 16), gmax), kv, m1);
        }
        if (k <= k1) m0 = vbslq_u8(vceqq_u8(vld1q_u8(hp), gmax), kv, m0);
        // m1 holds an odd-slot position less one (at most 254): add the one back where set
        const uint8x16_t mm = vmaxq_u8(m0, vsubq_u8(m1, vtstq_u8(m1, m1)));
        const uint8x16_t any = vtstq_u8(mm, mm);
        off = vbslq_u8(any, mm, off);
        chunk = vbslq_u8(any, vdupq_n_u8((uint8_t)c), chunk);
    }
    vst1q_u8(w.kb_chunk, vbslq_u8(msk, chunk, vld1q_u8(w.kb_chunk)));
    vst1q_u8(w.kb_off, vbslq_u8(msk, off, vld1q_u8(w.kb_off)));
}

/* Row `row`'s entry of w.LC (rb_work::olast), H the row's ring slot. */
static inline void rb_keep_last_col(rb_work &w, const uint8_t *H, int row, int W)
{
    const int k = row + w.olast;
    vst1q_u8(w.LC.data() + (size_t)(row + 16) * 16, k >= 0 && k < W ? vld1q_u8(H + (size_t)k * 16) : vdupq_n_u8(0));
}

/* The default kernel: the fused (FScan) cell of RB_CELL1 on TWO rows per step, (r, k) paired with
 * (r + 1, k + 1). The pair shares the query slot p = r + W - 1 - k (one A / QL load for both), and
 * row r + 1's cell takes its E predecessor (E_out of (r, k)) and its diagonal predecessor (H of
 * (r, k + 1), the previous step's ha) from registers, so per two cells the step loads A, E and Hp
 * once and stores H twice (row r's, for the qe scan) and E once (row r + 1's, for the next pair):
 * 22 ops + 3 loads + 3 stores against 24 + 6 + 4 for RB_CELL2, with two independent F chains.
 * H lives in a ring of RB_RING rows (row x in slot x % RB_RING; row -1's slot, the DP's zero row,
 * is cleared per group). Row r + 1's
 * range is row r's shifted by one, clipped to [0, W - 1]: the top cell (r, W - 1) has no partner
 * when row r already reaches W - 1 (its E_out would feed (r + 1, W), nonexistent), and the bottom
 * cell (r + 1, 0) has none when both rows start at 0 (its E predecessor is slot 0, which is never
 * written: 0, as in the one-row kernel). E slot k + 2, written by (r + 1, k + 1), was last read by
 * (r, k + 2) two steps earlier, so the in-place E buffer is safe. Every value each cell reads is the
 * one the one-row kernel reads (same buffers or the register copy of the same value), the row maxima
 * and the imp / te bookkeeping are the same per row, the early exit is tested after each row (row
 * r + 1's updates are discarded when row r already qualifies), and qe comes from rb_qe_scan on row
 * te, the row the snapshot would use.
 * qe is not read where a run of improving rows ends but where the ring is about to overwrite a row
 * (due): row x is scanned, before row x + RB_RING takes its slot, for the lanes whose te is still x
 * and whose gmax reached their threshold w.thr (pm, set on the improving row). A lane's (te, qe) is
 * that of its last improving row, so a lane that improved again by then has a later te and is
 * scanned at that row instead (a mismatch costs a run a few rows, so most runs resume within the
 * ring), with the same gmax and the same H row as the run-end scan, so the same qe. Every earlier
 * row was scanned the same way, so a pm lane's te is at least the first row due and below it plus
 * 256: te's low byte names it. Below its threshold a lane's qe is never read: pass 0's is the
 * parent's minsc, and a parent scoring below minsc has no qe consumer (pass 1 and
 * mem_matesw_batch_post both drop it); pass 1's is the target S, which gmax never exceeds
 * (rescue_band.h), and a lane that does not reach S fails run_pass1's guard and is rerun through
 * kswv. Such a lane's kb_chunk / kb_off are left as they were. Rows still unscanned when the loop
 * ends are scanned then. A row reads the row above at most one cell past that row's top (the band
 * climbs a diagonal per row) and nothing else of a slot it did not write, so after each row the
 * kernel stores the DP's zero in that one cell of its slot (none past W - 1, where no later row
 * reads), instead of clearing whole slots. */
/* EARLY (pass 1) is a template parameter: each pass gets its own copy, without the other's tests
 * (rb_dp_wave2 below picks one, with the x86 kernel's signature). */
template <int SC, bool EARLY>
static long rb_dp_wave2_pass(rb_work &w, int W, int NR, int omax, int ominq, int omaskq)
{
    constexpr bool early = EARLY;
    constexpr bool Sym = SC != RB_SC_GEN;
    long computed = 0;
    const rb_consts<SC> K(w);
    uint8x16_t vOIk = K.vOI, vEIk = K.vEI;
#if defined(__aarch64__) && defined(__GNUC__)
    /* Hide the default form's immediates from the optimizer: clang otherwise rebuilds both (movi)
     * inside the paired loop, one vector op per step in an op-bound kernel. */
    __asm__("" : "+w"(vOIk), "+w"(vEIk));
#endif
    const uint8x16_t tbl = K.tbl, vOI = vOIk, vEI = vEIk, vOD = Sym ? vOI : K.vOD, vED = Sym ? vEI : K.vED;
    const uint8x16_t v80 = vdupq_n_u8(0x80);
    uint8_t *const H0 = w.H.data(), *E = w.E.data();
    const size_t hs = (size_t)W * 16;
    /* Row x's H (x = -1: slot RB_RING - 1, the DP's zero row, cleared here). */
    auto slot = [H0, hs](int x) { return H0 + (size_t)(x & (RB_RING - 1)) * hs; };
    const uint8_t *A = w.A.data(), *QL = w.QL.data(), *REF = w.REF.data();
    uint8_t *Rout = w.R.data();
    memset(slot(-1), 0, hs);
    memset(E, 0, (size_t)(W + 2) * 16);
    uint8x16_t gmax = vdupq_n_u8(0), pm = vdupq_n_u8(0);
    const uint8x16_t tgt = vld1q_u8(w.target), thr = vld1q_u8(w.thr);
    int rlast = -1;   // the last row whose bookkeeping ran
    int dued = 0;     // the first row whose qe scan (due) has not run
    /* te, the last row a lane improved on, as its low and high bytes, written on every improving
     * row. Rows only grow, so the high byte stays 0 until the first write at a row >= 256. */
    uint8x16_t te_lo8 = vdupq_n_u8(0), te_hi8 = vdupq_n_u8(0);
    /* Row-level update for `row` with row max rmax: R, imp, gmax, te, and pm for the improving lanes
     * at their threshold. */
    auto row_update = [&](int row, uint8x16_t rmax, uint8x16_t rref) {
        vst1q_u8(Rout + (size_t)row * 16, rmax);
        const uint8x16_t imp = vandq_u8(vcgtq_u8(rmax, gmax), vcltq_u8(rref, v80));
        gmax = vbslq_u8(imp, rmax, gmax);
        te_lo8 = vbslq_u8(imp, vdupq_n_u8((uint8_t)row), te_lo8);
        if (row >= 256) te_hi8 = vbslq_u8(imp, vdupq_n_u8((uint8_t)(row >> 8)), te_hi8);
        pm = vorrq_u8(pm, vandq_u8(imp, vcgeq_u8(rmax, thr)));
        rlast = row;
    };
    /* qe off rows [dued, end) for the pm lanes whose te is one of them (n = end - dued <= RB_RING
     * + 1, so te's low byte names the row; see above). */
    auto due = [&](int end) {
        const int x0 = dued, n = end - x0;
        if (n <= 0) return;
        dued = end;
        const uint8x16_t off = vsubq_u8(te_lo8, vdupq_n_u8((uint8_t)x0));
        if (!rb_mask16(vandq_u8(vcltq_u8(off, vdupq_n_u8((uint8_t)n)), pm))) return;
        for (int x = x0; x < end; x++) {
            const uint8x16_t m = vandq_u8(vceqq_u8(te_lo8, vdupq_n_u8((uint8_t)x)), pm);
            if (rb_mask16(m)) {
                rb_qe_scan(w, slot(x), x, W, omax, ominq, m, gmax);
                pm = vbicq_u8(pm, m);
            }
        }
    };
    /* One row on its own (the last row of an odd count, or a row whose pair has an empty range):
     * RB_CELL1 with Hp -> Ha and E in place. The kernel constants are captured by value: captured
     * by reference they would be address-taken, and every vst1q_u8 below (a uint8_t store, which
     * may alias anything) would then force the paired-row loop to reload them from the stack on
     * every step (six vector loads per two cells, measured on Graviton 4). */
    auto single_row = [&, tbl, vOI, vEI, vOD, vED](int r) -> bool {
        due(r - RB_RING + 1);   // row r takes row r - RB_RING's slot
        const uint8_t *const Hp = slot(r - 1);
        uint8_t *const Ha = slot(r);
        const uint8x16_t rref = vld1q_u8(REF + (size_t)r * 16);
        uint8x16_t f = vdupq_n_u8(0), rmax = vdupq_n_u8(0);
        const int khi = std::min(W - 1, r + omax), klo = std::max(0, r + ominq);
        computed += khi >= klo ? khi - klo + 1 : 0;
        const uint8_t *ap = A + (size_t)(r + (W - 1 - khi)) * 16, *qp = QL + (ap - A);
        const int kun = std::max(klo, r + omaskq);
        for (int k = khi; k >= klo; k--, ap += 16, qp += 16) {
            const uint8x16_t q = vld1q_u8(ap), e = vld1q_u8(E + k * 16);
            const int8x16_t sc = vreinterpretq_s8_u8(vqtbl1q_u8(tbl, veorq_u8(q, rref)));
            const uint8x16_t h0 = vmaxq_u8(vsqaddq_u8(vld1q_u8(Hp + k * 16), sc), e);
            vst1q_u8(Ha + k * 16, vmaxq_u8(h0, f));
            rmax = vmaxq_u8(rmax, k >= kun ? h0 : vandq_u8(h0, vld1q_u8(qp)));
            const uint8x16_t h07 = vqsubq_u8(h0, vOI), hd = Sym ? h07 : vqsubq_u8(h0, vOD);
            vst1q_u8(E + (k + 1) * 16, vmaxq_u8(hd, vqsubq_u8(e, vED)));
            f = vmaxq_u8(h07, vqsubq_u8(f, vEI));
        }
        if (khi + 1 >= 0 && khi + 1 < W) vst1q_u8(Ha + (khi + 1) * 16, vdupq_n_u8(0));   // row r + 1's top
        row_update(r, rmax, rref);
        if (!early) rb_keep_last_col(w, Ha, r, W);
        return early && vminvq_u8(vcgeq_u8(gmax, tgt)) == 0xFF;
    };
    int r = 0;
    bool stop = false;
    for (; !stop && r + 1 < NR; r += 2) {
        const int khi_a = std::min(W - 1, r + omax), klo_a = std::max(0, r + ominq);
        const int khi_b = std::min(W - 1, r + 1 + omax), klo_b = std::max(0, r + 1 + ominq);
        /* A row whose computed range is empty (r + omax < 0, or r + ominq > W - 1: the row lies wholly
         * outside every lane's live columns) has no cells to pair with; run both rows one at a time,
         * which for the empty one is just the row update, as in rb_dp_core. Both bounds move with r,
         * so empty rows form only a leading run (each stores the zero its next row reads, at
         * index khi + 1 <= 0) or a trailing one (no later row reads H), never a gap a later row
         * reads across. The generated harness classes
         * do not reach this; it is kept exact rather than asserted unreachable. */
        if (khi_a < klo_a || khi_b < klo_b) { stop = single_row(r) || single_row(r + 1); continue; }
        due(r - RB_RING + 2);   // rows r, r + 1 take rows r - RB_RING, r - RB_RING + 1's slots
        const uint8_t *const Hp = slot(r - 1);
        uint8_t *const Ha = slot(r), *const Hb = slot(r + 1);
        const uint8x16_t rref_a = vld1q_u8(REF + (size_t)r * 16), rref_b = vld1q_u8(REF + (size_t)(r + 1) * 16);
        uint8x16_t fa = vdupq_n_u8(0), fb = vdupq_n_u8(0), rmax_a = vdupq_n_u8(0), rmax_b = vdupq_n_u8(0);
        uint8x16_t diag = vdupq_n_u8(0);   // H of (r, k + 1); zero above row r's range, never written
        const int kun_a = std::max(klo_a, r + omaskq), kun_b = std::max(klo_b, r + 1 + omaskq);
        const int kun = std::max(kun_a, kun_b - 1);   // both cells of a step unmasked iff k >= kun
        const uint8_t *ap = A + (size_t)(r + (W - 1 - khi_a)) * 16, *qp = QL + (ap - A);
        int k = khi_a;
        if (khi_a == W - 1) {   // (r, W - 1) alone: its partner (r + 1, W) does not exist
            const uint8x16_t q = vld1q_u8(ap), e = vld1q_u8(E + k * 16);
            const int8x16_t sc = vreinterpretq_s8_u8(vqtbl1q_u8(tbl, veorq_u8(q, rref_a)));
            const uint8x16_t h0 = vmaxq_u8(vsqaddq_u8(vld1q_u8(Hp + k * 16), sc), e);
            diag = vmaxq_u8(h0, fa);
            vst1q_u8(Ha + k * 16, diag);
            rmax_a = k >= kun_a ? h0 : vandq_u8(h0, vld1q_u8(qp));
            fa = vqsubq_u8(h0, vOI);   // max(h0 - oe_ins, sat(0 - e_ins))
            k--; ap += 16; qp += 16;
        }
        /* The paired-row steps, as a two-deep software pipeline. A step is ~25 vector uops, but
         * its load -> store dependency chain (the A / E / Hp loads, the score gather, h0a, h07a, ea,
         * then h0b, h07b and the E store) is ~24 cycles long, so a rolled loop needs about four
         * steps of uops waiting at once; Neoverse V2's vector issue queues hold fewer, and the
         * rolled loop ran well above its issue floor. Each iteration therefore does, in program
         * order:
         *   RB_W2_S1 for step k - 2: the A, E[k - 2] and Hp[k - 2] loads, t = sat(Hp + score_a)
         *      and the row r + 1 score gather;
         *   RB_W2_S2 for step k - 1: h0a = max(t, e), h07a and ea;
         *   RB_W2_POST for step k: the row r store and F, the rest of row r + 1, the E store, diag
         *      and the row maxima.
         * Only independent work moves earlier, so every cell computes the same expressions from
         * the same inputs: Hp is never written here, and E[k - 2] is next written by step k - 4
         * (the stores of steps k and k - 1 go to E[k + 2] and E[k + 1]), so S1 reads the value the
         * rolled loop reads. A prologue fills the two stages and the drain finishes the last two
         * steps, each masked exactly when k < kun, as in the loops. The loops are unrolled by two so the
         * stage hand-off needs no vector movs (measured with clang; the GCC unroll pragma asks for
         * the same shape). Apple M-series cores, whose windows are larger, also run it faster. */
#if defined(__clang__)
#define RB_W2_UNROLL2 _Pragma("clang loop unroll_count(2)")
#elif defined(__GNUC__)
#define RB_W2_UNROLL2 _Pragma("GCC unroll 2")
#else
#define RB_W2_UNROLL2
#endif
#define RB_W2_S1(KK, APTR, T, EV, SB)                                                          \
        {                                                                                      \
            const uint8x16_t q = vld1q_u8(APTR);                                               \
            EV = vld1q_u8(E + (KK) * 16);                                                      \
            const int8x16_t sca = vreinterpretq_s8_u8(vqtbl1q_u8(tbl, veorq_u8(q, rref_a)));   \
            T = vsqaddq_u8(vld1q_u8(Hp + (KK) * 16), sca);                                     \
            SB = vreinterpretq_s8_u8(vqtbl1q_u8(tbl, veorq_u8(q, rref_b)));                    \
        }
#define RB_W2_S2(T, EV, H0A, H07A, EA)                                                         \
        {                                                                                      \
            H0A = vmaxq_u8(T, EV);                                                             \
            H07A = vqsubq_u8(H0A, vOI);                                                        \
            const uint8x16_t hda = Sym ? H07A : vqsubq_u8(H0A, vOD);                           \
            EA = vmaxq_u8(hda, vqsubq_u8(EV, vED));                                            \
        }
#define RB_W2_POST(MASK)                                                                        \
        {                                                                                      \
            const uint8x16_t ha = vmaxq_u8(h0a, fa);                                           \
            vst1q_u8(Ha + k * 16, ha);                                                         \
            fa = vmaxq_u8(h07a, vqsubq_u8(fa, vEI));                                           \
            const uint8x16_t h0b = vmaxq_u8(vsqaddq_u8(diag, scb), ea);                        \
            const uint8x16_t h07b = vqsubq_u8(h0b, vOI);                                       \
            const uint8x16_t hdb = Sym ? h07b : vqsubq_u8(h0b, vOD);                           \
            vst1q_u8(Hb + (k + 1) * 16, vmaxq_u8(h0b, fb));                                    \
            fb = vmaxq_u8(h07b, vqsubq_u8(fb, vEI));                                           \
            vst1q_u8(E + (k + 2) * 16, vmaxq_u8(hdb, vqsubq_u8(ea, vED)));                     \
            diag = ha;                                                                         \
            if (MASK) {                                                                        \
                const uint8x16_t m = vld1q_u8(qp);                                             \
                rmax_a = vmaxq_u8(rmax_a, vandq_u8(h0a, m));                                   \
                rmax_b = vmaxq_u8(rmax_b, vandq_u8(h0b, m));                                   \
            } else {                                                                           \
                rmax_a = vmaxq_u8(rmax_a, h0a);                                                \
                rmax_b = vmaxq_u8(rmax_b, h0b);                                                \
            }                                                                                  \
        }
#define RB_W2_ITER(MASK)                                                                        \
        {                                                                                      \
            uint8x16_t nt, ne, nh0a, nh07a, nea; int8x16_t nsb;                                \
            RB_W2_S1(k - 2, ap + 32, nt, ne, nsb)                                              \
            RB_W2_S2(t1, e1, nh0a, nh07a, nea)                                                 \
            RB_W2_POST(MASK)                                                                   \
            h0a = nh0a; h07a = nh07a; ea = nea; scb = sb1;                                     \
            t1 = nt; e1 = ne; sb1 = nsb;                                                       \
        }
        if (k >= klo_a) {
            uint8x16_t h0a, h07a, ea, t1, e1;
            int8x16_t scb, sb1;
            RB_W2_S1(k, ap, t1, e1, sb1)
            RB_W2_S2(t1, e1, h0a, h07a, ea)
            scb = sb1;
            if (k > klo_a) RB_W2_S1(k - 1, ap + 16, t1, e1, sb1)
            RB_W2_UNROLL2
            for (; k > klo_a + 1 && k >= kun; k--, ap += 16, qp += 16) RB_W2_ITER(false)
            RB_W2_UNROLL2
            for (; k > klo_a + 1; k--, ap += 16, qp += 16) RB_W2_ITER(true)
            if (k > klo_a) {
                uint8x16_t nh0a, nh07a, nea;
                RB_W2_S2(t1, e1, nh0a, nh07a, nea)
                RB_W2_POST(k < kun)
                h0a = nh0a; h07a = nh07a; ea = nea; scb = sb1;
                k--; ap += 16; qp += 16;
            }
            RB_W2_POST(k < kun)
            k--; ap += 16; qp += 16;
        }
#undef RB_W2_S1
#undef RB_W2_S2
#undef RB_W2_POST
#undef RB_W2_ITER
#undef RB_W2_UNROLL2
        if (klo_b == klo_a) {   // (r + 1, 0) alone: its partner (r, -1) does not exist; E in = slot 0 = 0
            const uint8x16_t q = vld1q_u8(ap);
            const int8x16_t scb = vreinterpretq_s8_u8(vqtbl1q_u8(tbl, veorq_u8(q, rref_b)));
            const uint8x16_t h0b = vsqaddq_u8(diag, scb);
            vst1q_u8(Hb + klo_a * 16, vmaxq_u8(h0b, fb));
            vst1q_u8(E + (klo_a + 1) * 16, vqsubq_u8(h0b, vOD));
            rmax_b = vmaxq_u8(rmax_b, vandq_u8(h0b, vld1q_u8(qp)));
        }
        if (khi_b + 1 < W) vst1q_u8(Hb + (khi_b + 1) * 16, vdupq_n_u8(0));   // row r + 2's top
        computed += khi_a - klo_a + 1;
        /* Row r, then row r + 1 (in pass 1, the early exit after each, with row r re-tested only when
         * the pair qualifies). */
        row_update(r, rmax_a, rref_a);
        if (early && vminvq_u8(vcgeq_u8(gmax, tgt)) == 0xFF) {
            stop = true;
            break;
        }
        computed += khi_b - klo_b + 1;
        row_update(r + 1, rmax_b, rref_b);
        if (!early) { rb_keep_last_col(w, Ha, r, W); rb_keep_last_col(w, Hb, r + 1, W); }
        stop = early && vminvq_u8(vcgeq_u8(gmax, tgt)) == 0xFF;
    }
    if (!stop && r < NR) single_row(r);
    due(rlast + 1);   // the rows still unscanned
    vst1q_u16(w.te, vreinterpretq_u16_u8(vzip1q_u8(te_lo8, te_hi8)));
    vst1q_u16(w.te + 8, vreinterpretq_u16_u8(vzip2q_u8(te_lo8, te_hi8)));
    vst1q_u8(w.gmax, gmax);
    return computed;
}

template <int SC>
static long rb_dp_wave2(rb_work &w, int W, int NR, int omax, int ominq, int omaskq, bool early)
{
    return early ? rb_dp_wave2_pass<SC, true>(w, W, NR, omax, ominq, omaskq)
                 : rb_dp_wave2_pass<SC, false>(w, W, NR, omax, ominq, omaskq);
}

}  // namespace
#endif

/* ------------------------------------------------------------------------------------------ */
/* Group driver + merge                                                                        */
/* ------------------------------------------------------------------------------------------ */


#if defined(__aarch64__)
/* QL[p] = live mask of A[p] (0xFF unless the query code is 0xC0, nonexistent) for p in [0, P). */
static inline void rb_build_ql(const uint8_t *A, uint8_t *QL, int P)
{
    const uint8x16_t vc0 = vdupq_n_u8(0xC0);
    for (int p = 0; p < P; p++) vst1q_u8(QL + p * 16, vcltq_u8(vld1q_u8(A + p * 16), vc0));
}

/* The pad columns' share of the row maxima, for the lanes (msk) run without them: R[r] = max(R[r], C[r - 1 ..
 * r - pads]), C[x] = row x's H in the last real query column (C holds 16 zero rows before row 0; it is
 * overwritten). A pad column scores 0 against every row, so H at the last real column of row x runs
 * undamped down its diagonal through the pad columns of rows x + 1 .. x + pads, which gives >=. And
 * <=: a path to a pad cell leaves the last real column at some row x with at most C[x]. Without a
 * vertical gap after that it ends at most pads rows below x (none below: row x's own maximum); with
 * one of g rows, the path taking that gap in the last real column (or, out of an in-row gap, in that
 * gap's first column) scores the same and leaves at row x + g. Every cell used is a cell of the full
 * DP, and an alignment ending in a pad column shares its diagonal with its last real cell, so the two
 * properties the merge needs (rescue_band.h) hold for these rows as for computed ones. S, te and qe
 * need no pad column: a pad cell never exceeds an earlier row's maximum or its own row's. */
static inline void rb_pad_rows(uint8_t *R, uint8_t *C, int NR, int pads, uint8x16_t msk)
{
    int n = 1;   // C[r] = max of the n rows ending at r
    for (; 2 * n <= pads; n *= 2)
        for (int r = NR - 1; r >= 0; r--)
            vst1q_u8(C + r * 16, vmaxq_u8(vld1q_u8(C + r * 16), vld1q_u8(C + (r - n) * 16)));
    for (int r = 0; r < NR; r++) {
        const uint8x16_t c = vmaxq_u8(vld1q_u8(C + (r - 1) * 16), vld1q_u8(C + (r - 1 - pads + n) * 16));
        vst1q_u8(R + r * 16, vmaxq_u8(vld1q_u8(R + r * 16), vandq_u8(c, msk)));
    }
}

/* R (NR rows of RB_L interleaved row maxima) back to lane-major: lane l's rows at RL + l * rls,
 * then zeroed past its own nrows[l] up to rls, so per-lane work is contiguous vector code. */
static inline void rb_rows_to_lane_major(const uint8_t *R, int NR, int nl, const int *nrows, uint8_t *RL, int rls)
{
    uint8x16_t rr[16];
    for (int b = 0; b < NR; b += 16) {
        for (int t = 0; t < 16; t++) rr[t] = vld1q_u8(R + (size_t)(b + t) * 16);
        neon_transpose16x16_u8(rr);
        for (int l = 0; l < nl; l++) vst1q_u8(RL + (size_t)l * rls + b, rr[l]);
    }
    for (int l = 0; l < nl; l++) memset(RL + (size_t)l * rls + nrows[l], 0, rls - nrows[l]);
}

/* buf[r] = max(buf[r], Rl[r]) for r in [0, n) in whole 16-byte chunks: both buffers are readable
 * and writable (buf: zero slack, Rl: zero past n) up to n rounded up to 16. */
static inline void rb_merge_max(uint8_t *buf, const uint8_t *Rl, int n)
{
    for (int r = 0; r < n; r += 16) vst1q_u8(buf + r, vmaxq_u8(vld1q_u8(buf + r), vld1q_u8(Rl + r)));
}

/* kswv's score2 / te2 for a CONTIGUOUS row-max array R[k] of rows row0 + k, k in [0, n), whose
 * slack R[n, n + 16] is zero (so row n - 1 sees a 0 successor, as it does in the merged hull view):
 * lagged rising-row zeroing (a row followed by a higher one is 0; the last row and every row
 * followed by a 0 row stay), then the b[] emulation, zone [te - Z, te + Z]. The lagged zeroing and the
 * >= minsc test run 16 rows per vector; only qualifying rows reach the scalar b[] emulation. */
static void rb_score2_vec(const uint8_t *R, int n, int row0, int Z, int te, int minsc, int *score2, int *te2)
{
    rb_score2_scan sc(te - Z, te + Z);
    const uint8x16_t ms = vdupq_n_u8((uint8_t)minsc);
    alignas(16) uint8_t vb[16];
    for (int k0 = 0; k0 < n; k0 += 16) {
        const uint8x16_t cur = vld1q_u8(R + k0), nxt = vld1q_u8(R + k0 + 1);
        const uint8x16_t v = vbicq_u8(cur, vcgtq_u8(nxt, cur));   // rising row -> 0
        uint64_t m = rb_mask16(vcgeq_u8(v, ms));
        if (!m) continue;
        vst1q_u8(vb, v);
        do {
            const int t = __builtin_ctzll(m) >> 2;
            m &= ~(0xFull << (t * 4));
            sc.row(row0 + k0 + t, vb[t]);
        } while (m);
    }
    sc.finish(score2, te2);
}
#endif

#if RB_HAVE_SIMD
/* The band kernel rb_kernel() selects, in one scoring form (rb_scoring::form). */
template <int SC>
static long rb_kernel_run(int kern, rb_work &w, int W, int NR, int omax, int ominq, int omaskq, bool early)
{
    return kern >= 2 ? rb_dp_wave2<SC>(w, W, NR, omax, ominq, omaskq, early)
         : kern == 1 ? rb_dp_core<true, SC>(w, W, NR, omax, ominq, omaskq, early)
                     : rb_dp_core<false, SC>(w, W, NR, omax, ominq, omaskq, early);
}
/* The RB_SC_SYM and RB_SC_GEN forms out of line: the default form's kernels inline into run_jobs as
 * they always have, and the other forms, which only other scorings reach, must not triple its code
 * (a call per lane group is nothing next to the kernel). */
static long __attribute__((noinline)) rb_kernel_run_general(int form, int kern, rb_work &w, int W, int NR, int omax,
                                                            int ominq, int omaskq, bool early)
{
    return form == RB_SC_SYM ? rb_kernel_run<RB_SC_SYM>(kern, w, W, NR, omax, ominq, omaskq, early)
                             : rb_kernel_run<RB_SC_GEN>(kern, w, W, NR, omax, ominq, omaskq, early);
}
#endif

/* Run jobs_ in groups of RB_L lanes (or 64 on the AVX-512BW kernel, rb_band512_pct). Pass 0
 * (pass1 == false) merges each lane into its parent (ps_[parent]); pass 1 only needs each lane's
 * gmax / first row / first column, stored in p1res_[parent], and skips the row-max transpose. Stage
 * counters cover pass 0, except pass 1's computed cells and lane widening (p1_cells_pad, p1_wpad)
 * and the 64-lane groups of both passes (groups512). */
void RescueBandBatch::run_jobs(bool pass1)
{
#if RB_HAVE_SIMD
    static thread_local rb_work w;   // kernel scratch, only live within this call
    const int n = (int)jobs_.size();
    if (n == 0) return;
    rb_set_scoring(w, sc_);
    const int form = sc_.form();
    order_.resize(n);
    /* Pass 0 groups by width class, pass 1 by exact width (rb_group_key has the why). */
    const bool exact_w = pass1 && rb_p1_exact_on();
    for (int i = 0; i < n; i++) {
        order_[i] = i;
        jobs_[i].key = rb_group_key(exact_w, jobs_[i].w, jobs_[i].nrows);
    }
    std::sort(order_.begin(), order_.end(), [this](int a, int b) { return jobs_[a].key < jobs_[b].key; });
    const bool st = rb_stats_on() && !pass1, st1 = rb_stats_on() && pass1;
    /* A lane's qe threshold (rb_work::thr): pass 0 the parent's minsc, pass 1 the target S. */
    auto lane_thr = [&](const job &J) -> uint8_t {
        return (uint8_t)(pass1 ? J.target : std::min(255, recs_[ps_[J.parent].rec].minsc));
    };
#if defined(RB_X86)
    const int pct512 = rb_band512_pct();
    if (pct512 > 0 && !s512_) s512_ = rescue_band_state512_new();
    rb512_group *const G512 = s512_ ? &rescue_band_state512_group(s512_) : nullptr;
    /* The cells per lane a group of the m jobs from order_[g0] computes (the kernels' per-row
     * range, as the group body below derives it: W, NR, the band shift, omax and ominq). */
    auto group_cells = [&](int g0, int m) -> long {
        int W = 1, NR = 1, om = INT_MIN;
        for (int l = 0; l < m; l++) {
            const job &J = jobs_[order_[g0 + l]];
            W = std::max(W, J.w);
            NR = std::max(NR, J.nrows);
            om = std::max(om, J.r0 - J.dlo);
        }
        int omax = INT_MIN, ominq = INT_MAX;
        for (int l = 0; l < m; l++) {
            const job &J = jobs_[order_[g0 + l]];
            const int o = J.r0 - J.dlo, e = rb_shift_on() ? o + std::min(om - o, W - J.w) : o;
            omax = std::max(omax, e);
            ominq = std::min(ominq, e - J.quanta + 1);
        }
        long c = 0;
        for (int r = 0; r < NR; r++) {
            const int khi = std::min(W - 1, r + omax), klo = std::max(0, r + ominq);
            if (khi >= klo) c += khi - klo + 1;
        }
        return c;
    };
#endif
    int nl = 0;
    for (int g = 0; g < n; g += nl) {
        nl = std::min(RB_L, n - g);
#if defined(RB_X86)
        /* A 64-lane group computes its lanes' union range for all 64; two 32-lane groups each
         * compute their own, which is narrower when the two halves differ (they are sorted by
         * rb_group_key, but 64 jobs span more width classes and row counts than 32). So take the
         * next 64 jobs as one AVX-512BW group only when its cells, at the 64-lane kernel's cost
         * per lane cell, undercut the 32-lane groups': 100 * c64 <= pct512 * (c0 + c1), pct512 =
         * 50 x the per-cell speedup (rb_band512_pct). Otherwise the next 32 run on the AVX2
         * kernel and the choice is made again from the job after them. A short tail (<= 32 jobs)
         * always runs at 32. Every choice gives the same output (a lane's results do not depend
         * on its group). */
        bool g512 = false;
        if (pct512 > 0 && n - g > RB_L) {
            const int m = std::min(RB512_L, n - g);
            const long c64 = group_cells(g, m), c0 = group_cells(g, RB_L), c1 = group_cells(g + RB_L, m - RB_L);
            if (100 * c64 <= (long)pct512 * (c0 + c1)) { g512 = true; nl = m; }
            if (g512 && (st || st1)) stats_.groups512++;
        }
        const int GL = g512 ? RB512_L : RB_L;
#else
        const int GL = RB_L;
#endif
        const job *L[RB_LMAX];
        int W = 1, NR = 1;
        for (int l = 0; l < nl; l++) {
            L[l] = &jobs_[order_[g + l]];
            W = std::max(W, L[l]->w);
            NR = std::max(NR, L[l]->nrows);
        }
        if (st1)
            for (int l = 0; l < nl; l++) stats_.p1_wpad += (uint64_t)(W - L[l]->w);
        if (st) stats_.groups++;
        /* Band shift: a lane narrower than the group is widened to W anyway; put the spare
         * diagonals BELOW its band (dlo - delta) rather than above whenever that moves its query
         * offset o = r0 - dlo up toward the group's largest, so the lanes' live column ranges
         * line up and the per-row union the kernel computes (omax - ominq wide) shrinks: -9.5% of
         * pass-0 cells on real jobs. Exact: the lane's cells are a superset of its band's, which
         * rescue_band.h shows keeps every property the merge relies on, and the pass-1 band
         * [-Imax, Dmax] only gets more insertion diagonals. oe[l] replaces o everywhere below. */
        int oe[RB_LMAX];
        {
            int om = INT_MIN;
            for (int l = 0; l < nl; l++) om = std::max(om, L[l]->r0 - L[l]->dlo);
            for (int l = 0; l < nl; l++) {
                const int o = L[l]->r0 - L[l]->dlo;
                oe[l] = rb_shift_on() ? o + std::min(om - o, W - L[l]->w) : o;
            }
        }
        /* Prefetch the next group's reference windows (staged by _pre, possibly out of L1/L2);
         * each path calls it once its own SoA build is done. */
        auto prefetch_next = [&] {
            for (int l = 0; l < GL && g + GL + l < n; l++) {
                const job &J = jobs_[order_[g + GL + l]];
                for (int r = 0; r < J.nrows; r += 64) __builtin_prefetch(J.ref + J.r0 + r, 0, 1);
                __builtin_prefetch(J.qry, 0, 1);
                __builtin_prefetch(J.qry + 64, 0, 1);
            }
        };
        const int kern = rb_kernel();
        /* The query columns lane l runs: its job's (lazy parents' jobs already stop at len2), less the
         * pad columns where rb_pad_rows can stand in for them, which takes one last-column offset and
         * one pad count for every lane that still has pads. */
        int cols[RB_LMAX];
        for (int l = 0; l < nl; l++) cols[l] = L[l]->quanta;
#if defined(__aarch64__)
        int pads = 0;
        w.olast = INT_MIN / 2;
        if (!pass1 && kern >= 2) {
            bool same = true;
            for (int l = 0; l < nl; l++) {
                const int np = L[l]->quanta - L[l]->len2, ol = oe[l] - L[l]->len2 + 1;
                if (!np) continue;
                if (!pads) { pads = np; w.olast = ol; }
                else same &= pads == np && w.olast == ol;
            }
            if (!same) pads = 0;
            for (int l = 0; l < RB_L; l++) w.padm[l] = l < nl && L[l]->quanta > L[l]->len2 ? 0xFF : 0;
            if (pads) for (int l = 0; l < nl; l++) cols[l] = L[l]->len2;
        }
#endif
        if (st)
            for (int l = 0; l < nl; l++) stats_.cells_req += (uint64_t)std::min(L[l]->w, cols[l]) * L[l]->nrows;
        int omax = INT_MIN, ominq = INT_MAX, omaskq = INT_MIN;
        for (int l = 0; l < nl; l++) {
            const int o = oe[l];
            omax = std::max(omax, o);
            ominq = std::min(ominq, o - cols[l] + 1);
            omaskq = std::max(omaskq, o - cols[l] + 1);
        }
        const int NRp = (NR + RB_PAD - 1) & ~(RB_PAD - 1);
        long computed;
#if defined(RB_X86)
        if (g512) {   // SoA build, DP and the row-max transpose in the AVX-512BW TU
            rb512_group &G = *G512;
            G.nl = nl; G.W = W; G.NR = NR; G.omax = omax; G.ominq = ominq; G.omaskq = omaskq;
            G.early = pass1; G.asym = sc_.asym; G.rows = !pass1;
            memcpy(G.sc.tbl, w.tbl, 16);
            G.sc.oe_del = w.oe_del; G.sc.e_del = w.e_del; G.sc.oe_ins = w.oe_ins; G.sc.e_ins = w.e_ins;
            G.sc.form = form;
            for (int l = 0; l < nl; l++) {
                const job &J = *L[l];
                G.lane[l] = rb512_lane{J.qry, J.ref + J.r0, J.len2, cols[l], J.nrows, oe[l],
                                       (uint8_t)(pass1 ? J.target : 0), lane_thr(J)};
            }
            prefetch_next();   // the SoA build reads this group's sequences first
            computed = rescue_band_group512(s512_);
        } else
#endif
        {
            /* ---- SoA build ---- */
            const int C = W - 1, P = NR + W - 1;
            const int Pp = (P + RB_PAD - 1) & ~(RB_PAD - 1);
            const int stride = std::max(Pp, NRp);
            rb_work::fit(w.A, (size_t)Pp * RB_L); rb_work::fit(w.QL, (size_t)Pp * RB_L);
            rb_work::fit(w.REF, (size_t)NRp * RB_L); rb_work::fit(w.H, (size_t)W * RB_RING * RB_L);
            rb_work::fit(w.E, (size_t)(W + 2) * RB_L); rb_work::fit(w.R, (size_t)NRp * RB_L);
            rb_work::fit(w.SNAP, (size_t)W * RB_L); rb_work::fit(w.ST, (size_t)stride * RB_L);
#if defined(__aarch64__)
            if (!pass1) rb_work::fit(w.LC, (size_t)(NRp + 16) * RB_L);   // its 16 leading rows stay 0
#endif
            uint8_t *ST = w.ST.data();
            for (int l = 0; l < RB_L; l++) {
                uint8_t *row = ST + (size_t)l * stride;
                memset(row, 0xC0, Pp);
                if (l >= nl) continue;
                const job &J = *L[l];
                const int pq0 = C - oe[l];   // p where j = 0
                const int a = std::max(0, pq0), b = std::min(P, pq0 + J.len2);
                const uint8_t *q = J.qry - pq0;
                for (int p = a; p < b; p++) { const uint8_t c = q[p]; row[p] = c < 4 ? c : 8; }
                const int c0 = std::max(0, pq0 + J.len2), c1 = std::min(P, pq0 + cols[l]);
                if (c1 > c0) memset(row + c0, RB_QPAD, c1 - c0);
            }
            rb_transpose_to(ST, stride, P, w.A.data());
            rb_build_ql(w.A.data(), w.QL.data(), P);
            for (int l = 0; l < RB_L; l++) {
                uint8_t *row = ST + (size_t)l * stride;
                int rows = 0;
                if (l < nl) {
                    const job &J = *L[l];
                    rows = J.nrows;
                    const uint8_t *src = J.ref + J.r0;
                    /* Asymmetric (--meth) table: REF holds r << 2, so the kernels' q ^ REF indexes it
                     * (rb_scoring::asym); no N can reach here. */
                    if (sc_.asym) for (int r = 0; r < rows; r++) row[r] = (uint8_t)(src[r] << 2);
                    else for (int r = 0; r < rows; r++) row[r] = src[r] < 4 ? src[r] : 4;
                }
                if (NRp > rows) memset(row + rows, 0x80, NRp - rows);
            }
            rb_transpose_to(ST, stride, NR, w.REF.data());
            prefetch_next();
            /* ---- DP ---- */
            for (int l = 0; l < RB_L; l++) {
                w.target[l] = pass1 && l < nl ? (uint8_t)L[l]->target : 0;
                w.thr[l] = l < nl ? lane_thr(*L[l]) : 0;
            }
            computed = form == RB_SC_DFLT ? rb_kernel_run<RB_SC_DFLT>(kern, w, W, NR, omax, ominq, omaskq, pass1)
                                          : rb_kernel_run_general(form, kern, w, W, NR, omax, ominq, omaskq, pass1);
        }
        if (st) stats_.cells_pad += (uint64_t)GL * computed;
        if (st1) stats_.p1_cells_pad += (uint64_t)GL * computed;
        /* Lane l's gmax, the first row reaching it and the first column holding it there. */
        auto lane_result = [&](int l) {
            const job &J = *L[l];
#if defined(RB_X86)
            if (g512) {
                const rb512_group &G = *G512;
                lane_res x{G.gmax[l], -1, 0};
                if (x.g > 0) {
                    x.te = J.r0 + G.te[l];
                    x.qe = G.te[l] - G.kq[l] + oe[l];
                }
                return x;
            }
#endif
            lane_res x{w.gmax[l], -1, 0};
            if (x.g > 0) {
                const int rt = w.te[l];
                x.te = J.r0 + rt;
                if (kern >= 2) x.qe = rt - ((int)w.kb_chunk[l] * 255 + (int)w.kb_off[l] - 1) + oe[l];
                else
                    for (int k = W - 1; k >= 0; k--)   // max k == min j
                        if (w.SNAP[k * RB_L + l] == x.g) { x.qe = rt - k + oe[l]; break; }
            }
            return x;
        };
        if (pass1) {
            for (int l = 0; l < nl; l++) p1res_[L[l]->parent] = lane_result(l);
            continue;
        }
        /* ---- merge into the parents ---- */
        /* R back to lane-major, each lane's rows past its range zeroed, so per-lane work below is
         * contiguous vector code. */
        int rls = NRp + 32;
        const uint8_t *RL;
#if defined(RB_X86)
        if (g512) {   // rescue_band_group512 transposed them (G.rows)
            RL = G512->RL;
            rls = G512->rls;
        } else
#endif
        {
            rb_work::fit(w.RL, (size_t)rls * RB_L);
#if defined(__aarch64__)
            /* Whether a lane's row maxima are read below: not a lazy one's, nor those of a one-band
             * parent whose score2 is left pending. */
            bool rows = false;
            for (int l = 0; l < nl; l++) {
                const pstate &p = ps_[L[l]->parent];
                const parent_rec &rec = recs_[p.rec];
                rows |= !p.lazy && (!rec.defer_s2 || w.gmax[l] == rec.minsc);
            }
            if (rows && pads) rb_pad_rows(w.R.data(), w.LC.data() + 16 * RB_L, NR, pads, vld1q_u8(w.padm));
#endif
            int nrows[RB_L];
            for (int l = 0; l < nl; l++) nrows[l] = L[l]->nrows;
#if defined(__aarch64__)
            if (rows)
#endif
            rb_rows_to_lane_major(w.R.data(), NR, nl, nrows, w.RL.data(), rls);
            RL = w.RL.data();
        }
        for (int l = 0; l < nl; l++) {
            const job &J = *L[l];
            pstate &p = ps_[J.parent];
            const lane_res x = lane_result(l);
            const int g8 = x.g, te = x.te, qe = x.qe;
            const uint8_t *Rl = RL + (size_t)l * rls;
            if (p.lazy) {   // no row maxima: S / te / qe by the merge rule below, score2 left pending
                if (g8 > p.S || (g8 == p.S && g8 > 0 && (te < p.te || (te == p.te && qe < p.qe)))) {
                    p.S = g8; p.te = te; p.qe = qe;
                }
                continue;
            }
            if (p.rbuf < 0) {   // the parent's only band: its outputs are the parent's
                p.S = g8; p.te = te; p.qe = qe;
                const int minsc = recs_[p.rec].minsc;
#if RB_SINGLE
                if (p.keep_at && te >= p.keep_at) {
                    p.kept = (int32_t)keep_.size();
                    for (int r = 0; r < J.nrows; r++) keep_.push_back(w.R[(size_t)r * RB_L + l]);
                }
                /* the second band of such a parent holds only the rows that give its qe (merge_windows) */
                if (recs_[p.rec].defer_s2 && (g8 > minsc || p.round == 2)) {
                    p.s2 = RB_SCORE2_PENDING; p.te2 = -1;
                    stats_.deferred += p.round != 2;
                    continue;
                }
#endif
                if (g8 >= minsc) rb_score2_vec(Rl, J.nrows, J.r0, sc_.zone(g8), te, minsc, &p.s2, &p.te2);
                else p.s2 = p.te2 = -1;
            } else {
                /* rbuf has >= 32 bytes of zeroed slack past the hull, and Rl is zero past nrows,
                 * so whole vector chunks can be max-merged. */
                rb_merge_max(rpool_.data() + p.rbuf + J.r0, Rl, J.nrows);
                if (g8 > p.S) { p.S = g8; p.te = te; p.qe = qe; }
                else if (g8 == p.S && g8 > 0) {
                    if (te < p.te) { p.te = te; p.qe = qe; }
                    else if (te == p.te && qe < p.qe) p.qe = qe;
                }
            }
        }
    }
#endif
}

void RescueBandBatch::finish_parent(pstate &p)
{
    if (p.rbuf >= 0) {
        const int minsc = recs_[p.rec].minsc;
        if (p.S >= minsc) {
#if RB_HAVE_SIMD
            rb_score2_vec(rpool_.data() + p.rbuf, p.L, 0, sc_.zone(p.S), p.te, minsc, &p.s2, &p.te2);
#else
            assert(!"banded rescue needs a SIMD kernel: rescue_band_enabled() is false without one");
#endif
        } else
            p.s2 = p.te2 = -1;
    }
}

void RescueBandBatch::run_pass0(const SeqPair *pairs, int nb, const uint8_t *seqBufRef,
                                const uint8_t *seqBufQer, kswr_t *aln, Ikswv *kswv)
{
    if (nb <= 0) return;
    const bool st = rb_stats_on();
    ps_.clear();
    jobs_.clear();
    size_t rused = 0;
    auto add_jobs = [&](int pi, const SeqPair &sp, const rb_band *bb, int nbb, int round) {
        pstate &p = ps_[pi];
        p.S = 0; p.te = -1; p.qe = 0; p.s2 = p.te2 = -1; p.round = round;
        p.lazy = round == 1 && recs_[p.rec].lazy;
        p.rbuf = -1;
        if (nbb > 1 && !p.lazy) {   // merged row-max buffer: the hull rows + 32 zero bytes of slack
            p.rbuf = (int32_t)rused;
            rused += (size_t)p.L + 32;
            if (rpool_.size() < rused) rpool_.resize(rused + 65536);
            memset(rpool_.data() + p.rbuf, 0, (size_t)p.L + 32);
        }
        const int quanta = kswv_query_quantum8(sp.len2);
        for (int k = 0; k < nbb; k++) {
            const rb_band &b = bb[k];
            job J;
            J.ref = seqBufRef + sp.idr; J.qry = seqBufQer + sp.idq;
            J.len2 = sp.len2; J.quanta = rb_lazy_cols(p.lazy, sp.len2, quanta);   // columns to run (run_jobs)
            J.r0 = b.r0; J.nrows = b.r1 - b.r0 + 1; J.dlo = b.dlo; J.w = b.dhi - b.dlo + 1;
            J.parent = pi; J.key = 0;
            jobs_.push_back(J);
        }
    };
    auto write = [&](const pstate &p) {
        kswr_t &a = aln[p.regid];
        const int shift = sc_.shift();   // kswv's 8-bit bias: -min(score matrix) = max(1, b)
        a.score = p.S + shift < 255 ? p.S : 255;
        a.te = p.te;
        a.qe = p.qe;
        if (a.score == 255) { a.score2 = a.te2 = -1; }
        else if (p.lazy) { a.score2 = RB_SCORE2_PENDING; a.te2 = -1; }
        else { a.score2 = p.s2; a.te2 = p.te2; }
    };
    /* ---- round 1: every banded parent's components at T1 ---- */
    ps_.resize(nb);
#if RB_SINGLE
    link_windows(pairs, nb);
#endif
    for (int i = 0; i < nb; i++) {
        const SeqPair &sp = pairs[i];
        const int ri = regid2parent_[sp.regid];
        const parent_rec &rec = recs_[ri];
        pstate &p = ps_[i];
        p.regid = sp.regid; p.L = sp.len1; p.rec = ri;
        add_jobs(i, sp, bands_.data() + rec.b0, rec.nb, 1);
        if (st) {
            stats_.parents++; stats_.bands1 += rec.nb; stats_.single += rec.nb == 1;
            stats_.hull_cells += (uint64_t)sp.len1 * kswv_query_quantum8(sp.len2);
        }
    }
    run_jobs(false);
    /* ---- termination test; round 2 for the rest ---- */
    int n_r2 = 0, n_kswv = 0;
    jobs_.clear();
    rused = 0;
    std::vector<int32_t> &kswv_list = kswv_list_, &r2buf = r2buf_;   // grow-only scratch
    kswv_list.clear();
    r2buf.clear();
#if RB_SINGLE
    merge_windows();   // queues in r2buf the windows still without a qe; the loop below writes them too, for now
#endif
    for (int i = 0; i < nb; i++) {
        pstate &p = ps_[i];
        finish_parent(p);
        const parent_rec &rec = recs_[p.rec];
        /* Exact iff T1 == minsc, or S >= T1 (S / te / qe exact) and either score2 >= T1 (the
         * corrected rule) or the hull lies inside [te - Z, te + Z] (then score2 is -1, and the merged
         * value is -1 too: its anchors are rows with a true R >= minsc, all inside the hull). */
        if (rec.walked) {
            p.S = rec.T1; p.te = rec.qe + rec.d; p.qe = rec.qe;
            write(p);
            aln[p.regid].tb = rec.qb + rec.d;
            aln[p.regid].qb = rec.qb;
            stats_.walked++;
            continue;
        }
        if (p.lazy) {
            /* The floor is a lower bound on S, so round 1's bands held every alignment scoring S. */
            xassert(p.S >= rec.T1, "lazy rescue band: score below its ungapped floor");
            write(p);
            continue;
        }
        const int Z = sc_.zone(p.S);
        const bool done = rec.T1 == rec.minsc
            || (p.S >= rec.T1 && (p.s2 >= rec.T1 || (p.te - Z <= 0 && p.te + Z >= p.L - 1)));
        if (done) { write(p); continue; }
        r2buf.push_back(i);
    }
    for (int32_t i : r2buf) {
        pstate &p = ps_[i];
        const parent_rec &rec = recs_[p.rec];
        if (!rb_r2_banded() || rec.nc == 0) { kswv_list.push_back(i); n_kswv++; continue; }
        /* Components at minsc; skip those confined to (te - Z, te) whose bound is < S when the
         * round-1 S (>= T1) is already exact: no alignment there can beat S or be out of zone. */
        const int Sh = p.S >= rec.T1 ? p.S : 0, teh = p.te, Zh = sc_.zone(Sh);
        const rb_band *cb = &bands_[rec.c0];
        int keep = 0;
        std::vector<rb_band> &kept = kept_;
        kept.clear();
        for (int k = 0; k < rec.nc; k++) {
            const rb_band &b = cb[k];
            if (Sh >= rec.minsc && b.ub < Sh && b.r0 > teh - Zh && b.r1 < teh) continue;
            kept.push_back(b); keep++;
        }
        add_jobs(i, pairs[i], kept.data(), keep, 2);
        n_r2++;
        if (st) stats_.bands2 += keep;
    }
    if (n_r2) {
        run_jobs(false);
        for (int32_t i : r2buf) {
            pstate &p = ps_[i];
            if (p.round != 2) continue;
            finish_parent(p);
            write(p);
        }
    }
    if (st) { stats_.r2_band += n_r2; stats_.r2_kswv += n_kswv; }
    if (n_kswv) {
        if ((int)spscratch_.size() < n_kswv + 64) spscratch_.resize(n_kswv + 64);
        int m = 0;
        for (int32_t i : kswv_list) spscratch_[m++] = pairs[i];
        kswv->getScores8(spscratch_.data(), (uint8_t *)seqBufRef, (uint8_t *)seqBufQer, aln, m, 1, 0);
    }
}

/* ------------------------------------------------------------------------------------------ */
/* Pass 1 (start recovery)                                                                     */
/* ------------------------------------------------------------------------------------------ */

bool RescueBandBatch::take_pass1(const SeqPair &sp, const kswr_t &r, bool banded_parent,
                                 const uint8_t *seqBufRef, const uint8_t *seqBufQer)
{
#if RB_HAVE_SIMD
    if (rb_p1_mode() < (banded_parent ? 1 : 2) || !sc_ok_) return false;
    if (banded_parent && recs_[regid2parent_[sp.regid]].walked) return true;   // run_pass0 wrote tb / qb
    const int S = r.score, te = r.te, qe = r.qe;
    /* 8-bit and unsaturated (kswv's 255 sentinel is S + shift >= 255), and a real end. On x86
     * S + a + shift <= 255 too: the bound of the former biased cell, kept so x86 bands exactly the
     * jobs it did (see plan()). */
    const int sh = sc_.shift();
    if (S <= 0 || S + sh >= 255 || te < 0 || qe < 0 || sp.len2 != qe + 1) { stats_.p1_kswv++; return false; }
#if RB_X86
    if (S + sc_.a + sh > 255) { stats_.p1_kswv++; return false; }
#endif
    /* The asymmetric table's index r << 2 | q has no N entry (N would alias a real cell: a query
     * N, code 8, against r reads entry 8 | r << 2), so both reversed prefixes must be N-free. */
    if (sc_.asym) {
        uint8_t orv = 0;
        const uint8_t *rp = seqBufRef + sp.idr, *qp = seqBufQer + sp.idq;
        for (int i = 0; i <= te; i++) orv |= rp[i];
        for (int j = 0; j <= qe; j++) orv |= qp[j];
        if (orv & 0xFC) { stats_.p1_kswv++; return false; }
    }
    /* The band of rescue_band.h: A* has D <= dall deleted and I <= iall inserted bases, and spans at
     * most qe + 1 + dall rows of the te + 1 reversed ones. Diagonals past the last row (d > nrows - 1)
     * or past the query (d < -(quanta - 1)) hold no cell, so the band is clipped to them. */
    const int quanta = ((qe + 1 + 15) / 16) * 16;
    int dall, iall;
    if (sc_.dflt()) {   // the general bounds at the default scoring, without their divisions
        dall = std::max(0, qe - S - 5);
        iall = dall / 2;
    } else {
        const int top = sc_.a * (qe + 1) - S;
        dall = std::max(0, (top - sc_.o_del) / sc_.e_del);
        iall = std::max(0, (top - sc_.o_ins) / (sc_.a + sc_.e_ins));
    }
    const int nrows = std::min(te + 1, qe + 1 + dall);
    const int dmax = std::min(dall, nrows - 1), imax = std::min(iall, quanta - 1);
    /* Both kswv and the band stop at the first row reaching S (the band via rb_dp_core's early
     * exit), so they run about the same rows: compare the per-row cells. */
    const int w = imax + dmax + 1;
    if ((long)(std::min(w, quanta) + RB_OVH) * 100 >= (long)quanta * rb_p1_cost_pct()) { stats_.p1_kswv++; return false; }
    p1_.push_back(p1job{sp, nrows, imax, dmax});
    return true;
#else
    (void)sp; (void)r; (void)banded_parent; (void)seqBufRef; (void)seqBufQer;
    return false;
#endif
}

void RescueBandBatch::run_pass1(const uint8_t *seqBufRef, const uint8_t *seqBufQer, kswr_t *aln, Ikswv *kswv)
{
    const int n = (int)p1_.size();
    if (n == 0) return;
    jobs_.clear();
    for (int i = 0; i < n; i++) {
        const p1job &P = p1_[i];
        job J;
        J.ref = seqBufRef + P.sp.idr; J.qry = seqBufQer + P.sp.idq;
        J.len2 = P.sp.len2; J.quanta = ((P.sp.len2 + 15) / 16) * 16;
        J.r0 = 0; J.nrows = P.nrows; J.dlo = -P.imax; J.w = P.imax + P.dmax + 1;
        J.parent = i; J.key = 0; J.target = P.sp.h0 & 0xffff;   // KSW_XSTOP | S
        jobs_.push_back(J);
    }
    if ((int)p1res_.size() < n) p1res_.resize(n);
    run_jobs(true);
    /* kswv writes tb / qb only when its phase-1 score equals the pass-0 score; for the band that
     * always holds (rescue_band.h), so a lane that misses S is a broken invariant: rerun it
     * through kswv rather than write anything the kernel did not prove. */
    if ((int)spscratch_.size() < n + 64) spscratch_.resize(n + 64);   // kswv reads whole lane groups
    int m = 0;
    for (int i = 0; i < n; i++) {
        const lane_res &x = p1res_[i];
        kswr_t &a = aln[p1_[i].sp.regid];
        if (x.g == a.score) {
            a.tb = a.te - x.te;
            a.qb = a.qe - x.qe;
            continue;
        }
        spscratch_[m++] = p1_[i].sp;
    }
    stats_.p1_band += n - m;
    stats_.p1_guard += m;
    if (m) kswv->getScores8(spscratch_.data(), (uint8_t *)seqBufRef, (uint8_t *)seqBufQer, aln, m, 1, 1);
    p1_.clear();
}
