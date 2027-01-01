/* Exact banded mate-rescue DP (passes 0 and 1 of the 8-bit kswv rescue path).
 *
 * rescue_prune.h narrows a rescue window to the hull of the K-mer diagonal components whose bound
 * reaches minsc. This file goes further: it runs the pass-0 DP only inside the diagonal BANDS of
 * those components, and reassembles exactly the kswv outputs {score, te, qe, score2} of the hull
 * job from the bands' per-row maxima; pass 1 (start recovery, tb / qb) then runs in a band derived
 * from the pass-0 score (below). mem_matesw_batch_post is unchanged: the parent SeqPair is still
 * the hull window.
 *
 * Why it is exact (test/rescue_band_harness.cpp checks every output field against kswv on the full
 * window, on generated adversarial jobs and on real rescue jobs):
 *  - Every alignment scoring >= tau lies inside ONE diagonal component at threshold tau (the
 *    K-mer bound decays by c per diagonal while a gap excursion costs more per diagonal), and
 *    starts at or after the component's first hit row - (K - 1), and ends by row
 *    i1(tau) = dmaxhit + quanta - 1 + tail(ub, tau) (rescue_prune_params: max(0, ub - tau - 2) at
 *    the default scoring).
 *  - A zero-state DP restricted to any cell set (a band) never exceeds the full DP, and is exact
 *    on every cell of every alignment it contains. So per-row max over bands is <= the true row
 *    max, and equal wherever an alignment scoring >= tau ends. Widening a band (more diagonals,
 *    as grouping lanes into one vector does) keeps both properties, and so does skipping cells that do not
 *    exist in the full DP (query column j < 0 or j >= quanta: the kernel computes, per row, only
 *    the union of its lanes' live columns). The fused (G-based) cells drop an in-row gap run
 *    followed directly by a vertical one; the band then need not match the original cell's
 *    values, but it still holds the full-DP value at the end of every alignment above, because
 *    such an alignment has an equal-scoring twin with the two runs swapped that lies in the same
 *    band (rescue_band.cpp, the note above RB_CELL1).
 *  - Round 1 computes the components at T1 = max(minsc, ub2 / 2) (ub2 = second-largest component
 *    bound at minsc), or at ub1 - delta for a lone near-perfect primary (plan()). The merged
 *    S / te / qe / score2 are exact iff T1 == minsc, or S >= T1 and either score2 >= T1 -- the
 *    termination test --
 *    or the whole hull lies inside the zone [te - Z, te + Z], Z = ceil(S / a) (every row with
 *    R >= minsc is in the hull, so no b[] anchor is out of zone and score2 is -1). Otherwise round 2
 *    computes every component at minsc (skipping those confined to (te - Z, te) with bound < S) and
 *    is exact unconditionally.
 *  - The query's pad columns [len2, quanta) score 0, so they decide only row maxima, that is score2.
 *    On arm64 a lazy parent (set_lazy) has no row maxima and its bands stop at len2; elsewhere the
 *    NEON pass 0 leaves them out where a lane group allows it and takes their row maxima from the last real
 *    column (rb_pad_rows in rescue_band.cpp, with the argument).
 *  - score2 is reproduced from the merged row maxima with kswv's own emulation (lagged rising-row
 *    zeroing, kswv.cpp:~932-936, then the b[] scan, kswv_score2_scan_bits_u8 in kswv_score2.h); the result
 *    depends only on rows the rule above keeps exact.
 *
 * Pass 1 (tb, qb) of every 8-bit job is banded too (take_pass1 / run_pass1),
 * whether its pass 0 was banded or ran through kswv: the argument below needs only the exact
 * pass-0 (S, te, qe) and the scoring, not the pass-0 components. kswv phase 1 runs the
 * DP on the reversed prefixes ref[te..0] x q[qe..0] and stops at the first row whose max reaches S;
 * tb = te - that row, qb = qe - the first column holding S in it. Every alignment scoring S inside
 * that rectangle ends at (te, qe) (an earlier end row would contradict te being the first row of S
 * in pass 0, an earlier end column in row te the same for qe), so the answer is the start of the
 * score-S alignment A* ending at (te, qe) with the latest start row, then the latest start column.
 * A* with M matches, X mismatches, I inserted and D deleted bases has M + X + I <= qe + 1 (its
 * query span) and scores S <= a M - b X - (gap costs), so a deletion run gives
 * S <= a (qe + 1) - o_del - e_del D and an insertion run S <= a (qe + 1 - I) - o_ins - e_ins I;
 * hence D <= Dmax = max(0, (a (qe + 1) - S - o_del) / e_del), I <= Imax =
 * max(0, (a (qe + 1) - S - o_ins) / (a + e_ins)), and it spans at most qe + 1 + Dmax rows (at the
 * default scoring Dmax = max(0, qe - S - 5) and Imax = Dmax / 2). In reversed
 * coordinates A* starts at (0, 0) and every cell lies on a diagonal r - c in [-Imax, Dmax]. A
 * zero-state DP restricted to that band (cells outside nonexistent: H = E = F = 0) never exceeds
 * kswv's reversed DP and holds S at A*'s end, so it has the same first row reaching S and, in that
 * row, the same first column holding S: tb / qb are byte-identical, ties included. The pad columns
 * [qe + 1, quanta) are in both DPs; they cannot hold S on the first row reaching S (a pad cell's
 * value comes from a row above or, reduced by a gap, from its own row), so they never decide
 * either argmax. The band stops a lane group once every lane has reached its S (gmax cannot exceed
 * S, so nothing after that row changes te or qe), like kswv's KSW_XSTOP freeze. Jobs whose band
 * is not cheaper than kswv, or whose banded max is not S (cannot happen; kept as a guard), run
 * kswv phase 1.
 *
 * Scope: the NEON kernel (aarch64, 16 lanes) and the AVX2 kernel (x86, 32 lanes,
 * rescue_band_kernel_x86.h), for any scoring the kernels take (rb_scoring: the score table
 * {a, -b, -1}, or under --meth the pair group's asymmetric matrix, set_matrix; separate deletion
 * and insertion gap costs), 8-bit: pass 0 for jobs the filter pruned (minsc in [5, 255], plan()),
 * pass 1 for every such job. Without a SIMD kernel the hull path runs.
 * Env: the BWA3_RESCUE_BAND* knobs and BWA3_RESCUE_PRUNE_STATS, listed with their defaults in
 * rescue_env.h.
 *
 * Overview and gates: docs/src/developer-guide/rescue-banding.md. */
#ifndef BWA_MEM3_RESCUE_BAND_H
#define BWA_MEM3_RESCUE_BAND_H

#include <stdint.h>
#include <vector>
#include "kswv.h"
#include "rescue_prune.h"

/* The scoring the band kernels run with (per batch: every pair of a batch shares mem_opt_t): match
 * a, mismatch b (N scores -1), gap of length L costs o + e L per type (deletion: reference advances,
 * the kernels' vertical E; insertion: query advances, their in-row F). shift = kswv's 8-bit bias
 * (kswv8_shift): a pass-0 score with S + shift >= 255 is kswv's saturated 255. */
/* The band kernels' scoring forms (rb_scoring::form, one instantiation of every kernel each): the
 * default scoring's constants folded into the code (score table {+1, -4, -1}, gaps 6 + 1 on both
 * types: the form the kernels were derived and measured in, so the default scoring runs the code it
 * always ran), symmetric gaps (rb_scoring::sym_gaps: one gap subtraction and one constant pair serve
 * both types) at a run-time table and constants, or the general form (separate deletion and
 * insertion constants). Under --meth's asymmetric table (rb_scoring::asym) the form is SYM or GEN. */
enum { RB_SC_DFLT = 0, RB_SC_SYM = 1, RB_SC_GEN = 2 };

struct rb_scoring {
    int a = 1, b = 4, o_del = 6, e_del = 1, o_ins = 6, e_ins = 1;
    /* --meth: the kernels take a table of the pair group's matrix (mat_ot / mat_ob, one group at a
     * time in mem_sam_pe_batch) with the reference code pre-shifted, index q ^ (r << 2) (which is
     * (r << 2) | q for bases, the bits being disjoint), instead of the symmetric {a, -b, -1} at
     * q ^ r. That index has no room for N, so no band job of an asymmetric scoring may hold one:
     * pass 0 never does (the filter returns FULL on N) and take_pass1 declines prefixes with N. */
    bool asym = false;
    int8_t mat16[16] = {0};
    void set_matrix(const int8_t *mat25)
    {
        asym = true;
        for (int r = 0; r < 4; r++)
            for (int q = 0; q < 4; q++) mat16[r * 4 + q] = mat25[r * 5 + q];
    }
    int shift() const { return kswv8_shift(b); }
    /* Deletion and insertion alike: one gap subtraction serves both (the kernels' RB_SC_SYM form). */
    bool sym_gaps() const { return o_del + e_del == o_ins + e_ins && e_del == e_ins; }
    /* The default scoring with the symmetric table: the kernels' RB_SC_DFLT form, its constants
     * folded into the code. */
    bool dflt() const { return !asym && a == 1 && b == 4 && o_del == 6 && e_del == 1 && o_ins == 6 && e_ins == 1; }
    /* The kernel form this scoring runs in (rb_kernel_run). */
    int form() const { return dflt() ? RB_SC_DFLT : sym_gaps() ? RB_SC_SYM : RB_SC_GEN; }
    /* score2's zone half-width around te: kswv's ceil(S / qmax), qmax = a (kswv.cpp); no division
     * at a = 1. */
    int zone(int S) const { return a == 1 ? S : (S + a - 1) / a; }
    /* Same match, mismatch and gap costs (not the --meth table): what plan() depends on. */
    bool same_costs(const rb_scoring &o) const
    {
        return a == o.a && b == o.b && o_del == o.o_del && e_del == o.e_del && o_ins == o.o_ins && e_ins == o.e_ins;
    }
    bool same_costs(const rescue_prune_params &p) const
    {
        return a == p.a && b == p.b && o_del == p.o_del && e_del == p.e_del && o_ins == p.o_ins && e_ins == p.e_ins;
    }
    /* What the kernels need: a scoring kswv's 8-bit kernels run exactly (kswv8_scoring_ok). Unlike
     * rescue_prune_params::from, no lemma condition: band pass 1 runs at scorings pruning refuses.
     * The x86 kernels compute in signed bytes (rescue_band_kernel_x86.h), so there each gap's open
     * plus extend must also be a positive signed byte; a scoring past that runs kswv instead. */
    bool valid() const
    {
#if defined(__x86_64__) || defined(__i386__)
        if (o_del + e_del > 127 || o_ins + e_ins > 127) return false;
#endif
        return kswv8_scoring_ok(a, b, o_del, e_del, o_ins, e_ins);
    }
    static rb_scoring from(const rescue_prune_params &p)
    {
        rb_scoring s;
        s.a = p.a; s.b = p.b; s.o_del = p.o_del; s.e_del = p.e_del; s.o_ins = p.o_ins; s.e_ins = p.e_ins;
        return s;
    }
};

/* A diagonal component at some threshold, in full-window coordinates (unshifted diagonals
 * d = i - j). ub = max interval bound; i0 = min over hit diagonals of (first hit end row - (K - 1));
 * dmaxhit = the component's highest diagonal holding a hit. */
struct rb_comp { int ub, i0, dlo, dhi, dmaxhit; };

/* A band job in parent (hull-window) coordinates: rows [r0, r1], diagonals [dlo, dhi] (d = r - j). */
struct rb_band { int32_t r0, r1, dlo, dhi, ub; };

/* score2 of a banded pass-0 result whose second-best score was left to the caller (under
 * RescueBandBatch::set_lazy: a lazy parent, or a one-band parent, linked windows included): never a
 * value kswv reports (-1 or a score >= minsc). te2 is -1. The caller computes it where it is read
 * (mem_pe_lazy_s2_scalar): on aarch64 with rescue_score2_wave (rescue_score2.h), which fills the full
 * matrix by antidiagonals, without a lazy-F loop, and checks the banded score and te; on x86, and where
 * that returns RESCUE_SCORE2_NA, with ksw_align2's forward pass, which checks qe too. Both must give
 * kswv's score2. ksw_align2 does at every gap open, o_ins 0 included (test_ksw_open0_lazy_f.cpp), since its lazy-F loops stop on H as stored
 * before the carried F raises it (#883); before that fix they could stop early at o_ins 0 and miss
 * an insertion across a stripe boundary, so lazy score2 was kept off there (#868) until #887. */
enum { RB_SCORE2_PENDING = -2 };

/* The best ungapped local score of query q (len2) on diagonal d (target row j + d meets query
 * column j) of target t (len1): Kadane over +a per match and -max(b, 1) per mismatch, an N on
 * either side counting as a mismatch. Every such segment is an alignment scoring at least this under
 * the {a, -b, N -1} table, so the result is a lower bound on the local alignment score S. */
int rb_ungapped_diag_score(const uint8_t *t, int len1, const uint8_t *q, int len2, int d, int a, int b);

/* Enumerate the components of a filter view at threshold tau within diagonal indices [xa, xb)
 * (shifted, x = d + off). Appends to out; returns false if more than cap would be produced.
 * Exported for the exactness harness, which checks that the NEON and scalar views of one job give
 * the same components. */
bool rescue_band_components(const rescue_prune_view &v, int tau, int xa, int xb,
                            std::vector<rb_comp> &out, int cap);

/* Width class of a band of w diagonals: classes of 4 diagonals up to 16, of 8 up to 64, of 16 up to
 * 128 and of 32 beyond. This and rb_group_key are RescueBandBatch::run_jobs internals, exported
 * for test/unit/test_rescue_band_key.cpp. */
static inline int rb_width_bucket(int w)
{
    return w <= 16 ? (w + 3) >> 2 : w <= 64 ? 4 + ((w - 16 + 7) >> 3) : w <= 128 ? 10 + ((w - 64 + 15) >> 4)
                                                                                 : 14 + ((w - 128 + 31) >> 5);
}

/* Sort key of a band job in RescueBandBatch::run_jobs, which runs the jobs in key order in groups
 * of RB_L lanes, each widened to its group's largest width: the width, then the row count.
 * Pass 0 keys on the width class (exact_w false): lanes of one class then share their live-cell
 * clipping (rb_dp_core), which measured better than grouping by the clipped width. Pass 1 keys on
 * the exact width (exact_w true; BWA3_RESCUE_BAND_P1_EXACT=0 gives it the class key too): its
 * groups are then mostly uniform, and only a group that straddles two widths widens a lane, so
 * fewer of its cells are padding. Either way the grouping leaves every output unchanged (a lane
 * only ever gains diagonals, and its result goes to its own parent). The width or class is clamped
 * to 15 bits and the rows to 16, so the key stays a non-negative int32_t; jobs past a clamp share a
 * group, as jobs of one class do. */
static inline int32_t rb_group_key(bool exact_w, int w, int nrows)
{
    int k = exact_w ? w : rb_width_bucket(w);
    if (k > 32767) k = 32767;
    return (int32_t)(k << 16) | (nrows < 65535 ? nrows : 65535);
}

/* One-band routing (RescueBandBatch::set_single, rescue_band_single_on) exists on aarch64 only; on x86
 * none of it is compiled, so x86 builds are unchanged by it. */
#if defined(__aarch64__)
#define RB_SINGLE 1
#else
#define RB_SINGLE 0
#endif

struct rescue_band_stats {
    uint64_t parents = 0, bands1 = 0, bands2 = 0, r2_band = 0, r2_kswv = 0, single = 0;
    /* tight and lazy count a choice when plan() makes it, before the component scan, to_band and
     * the cost model can still decline the parent: they are upper bounds on the parents banded with
     * that choice, not exact counts (diagnostic only; output does not read them). */
    uint64_t cells_req = 0, cells_pad = 0, hull_cells = 0, groups = 0, planned_no = 0, comp_cap = 0, tight = 0;
    uint64_t p1_band = 0, p1_kswv = 0, p1_guard = 0;
    /* Pass 1's cells the kernel computed (as cells_pad for pass 0) and its lanes' widening: the sum
     * over lanes of the group's width minus the lane's own (rb_group_key). */
    uint64_t p1_cells_pad = 0, p1_wpad = 0;
    uint64_t lazy = 0;   // parents whose T1 was raised to the ungapped floor (set_lazy), before any decline
    uint64_t walked = 0;   // parents settled from the ungapped floor: no band in pass 0, no pass-1 job
    uint64_t groups512 = 0;   // lane groups (either pass) run on the 64-lane AVX-512BW kernel
#if RB_SINGLE
    uint64_t single_dec = 0, single_full = 0;   // one-band parents: declined hulls, N-free FULL windows
    uint64_t linked = 0, linked_qe = 0;   // windows link_windows shortened, and those given a second band
    uint64_t deferred = 0;   // one-band parents whose score2 was left pending
#endif
};

/* Per-batch banding state, one per tid (mem_cache::rescue_band). mem_matesw_batch_pre plans (plan +
 * commit per enqueued pair), mem_sam_pe_batch runs pass 0 for the banded parents, then reset(). Every buffer is
 * grow-only and reused across batches: nothing is allocated per job. */
/* The widest band (in diagonals) whose query end the NEON qe scan (rb_qe_scan) can encode: the band
 * index k is kept as k + 1 = chunk * 255 + off, chunk and off one byte each, so k <= 255 * 256 - 1. */
enum : int { RB_QE_MAX_W = 255 * 256 };
/* The tallest FULL window plan_full() runs as one band. The limit dates from when the NEON 8-bit kswv
 * kernel kept a window's end row te and its score2 exclusion zone te -/+ val (val = ceil(score / qmax)
 * <= 255) in int16_t, where a taller window could wrap them; one-band routing is measured and gated up
 * to it. kswv now reads te as a row up to KSWV_MAX_LEN1 - 1 and keeps the zone in int, so a taller
 * window that reaches plan_full runs kswv, which gives the band's result on it. A window kswv cannot
 * hold, or a long one mem_matesw_batch_pre keeps off the kernels, never reaches the planner and runs
 * the scalar ksw_align2. */
enum : int { RB_FULL_MAX_ROWS = INT16_MAX - 255 + 1 };

class RescueBandBatch {
public:
    /* Plan the bands of a B2 hull [hb, he] of a full window of len1 rows against a query of len2.
     * v must be the view rescue_prune_window returned with that decision under p (the scoring and
     * threshold), which must be the batch's scoring (set_scoring, and under --meth the group's
     * matrix, set_matrix); the caller guarantees the 8-bit path: rescue_prune_applies admits both
     * kswv widths, so mem_matesw_batch_pre plans only a job with KSW_XBYTE set, and plan() does
     * not check the width itself.
     * Returns true when banding is chosen (the cost model says it beats kswv on the hull);
     * commit() then binds it to the pair's regid. */
    bool plan(const rescue_prune_view &v, const rescue_prune_params &p, int len1, int len2, int hb, int he,
              const uint8_t *t = nullptr, const uint8_t *q = nullptr);
    /* Lazy score2 (set before plan(); kept across reset()): a parent whose ungapped floor -- the best
     * ungapped score on the densest hit diagonal of its strongest component, a lower bound on S --
     * exceeds minsc runs round 1 at that floor and is final there: every alignment scoring >= S lies
     * in a component at the floor, so S / te / qe are exact, and score2 is reported as
     * RB_SCORE2_PENDING for the caller to compute where it reads it. Needs plan()'s t (the full
     * window) and q (the oriented mate) and the symmetric scoring (not --meth). A parent run as one
     * band (set_single) has no floor and keeps its band, but its score2 is left pending too when its
     * score exceeds minsc (or equals it, in a window link_windows shortened), so set this before plan_full() as well. */
    void set_lazy(bool on) { lazy_ = on; }
    /* One-band routing (rescue_band_single_on; set before plan() / plan_full(), kept across reset()):
     * plan() then runs a hull it declines past its hard checks as one band of every hull cell, and
     * plan_full() admits whole windows. Exact: one band of every row and live diagonal is the plain
     * DP of those rows, final in round 1. */
#if RB_SINGLE
    void set_single(bool on) { single_ = on; }
    /* One band covering the whole window t (len1 rows) against the oriented mate q (len2), for a job
     * the filter left FULL; false (kswv) unless set_single is on, the scoring is the batch's and
     * valid, neither sequence holds an N, the window is at most RB_FULL_MAX_ROWS rows tall and the band
     * is at most RB_QE_MAX_W diagonals wide. commit() binds it like plan()'s.
     * rb >= 0 is the window's reference position, and mate then names q: two windows planned since the
     * last reset() with the same mate have the same q, and the same bases wherever their positions
     * overlap. With both, run_pass0 may align the rows two windows share only once (link_windows). */
    bool plan_full(const rescue_prune_params &p, int len1, int len2, const uint8_t *t, const uint8_t *q,
                   int64_t rb = -1, uint64_t mate = 0);
#endif
    /* The scoring of this batch's pass-0 and pass-1 band jobs; set before plan() / take_pass1()
     * and kept across reset(). Pass 0 is planned for any scoring the filter admits, which on x86
     * may still be past the kernels' signed gap bound (valid()): plan() and take_pass1() then
     * decline every job, which runs kswv. */
    void set_scoring(const rb_scoring &sc) { sc_ = sc; sc_ok_ = sc.valid(); }
    /* Bind the pending plan (or "not banded") to regid. Call for every enqueued pair. */
    void commit(int regid);
    bool banded(int regid) const
    {
        return regid >= 0 && regid < (int)regid2parent_.size() && regid2parent_[regid] >= 0;
    }
    /* Whether any parent has been planned since the last reset(): the same test partition() returns
     * early on. When none has, banded() is false for every regid committed since then (an older
     * regid may still read the previous batch's entry), so mem_sam_pe_batch checks this to skip
     * the partition and its banded() lookups. */
    bool has_plans() const { return !recs_.empty(); }
    /* Stable-partition pairs[0, n) so the banded pairs come first; returns their count. The band
     * harness orders its jobs with this; mem_sam_pe_batch applies the same stable partition to its
     * job keys instead (matesw_order in bwamem_pair.cpp, checked against this loop's logic by
     * test_matesw_order.cpp). */
    int partition(SeqPair *pairs, int n);
    /* Pass 0 for the banded parents pairs[0, nb): fills aln[regid].{score, te, qe, score2, te2}
     * exactly as kswv phase 0 on the hull would. Parents that need a round 2 which is not banded
     * run through kswv (phase 0) on the hull. A lazy parent whose floor diagonal is the only one
     * with a bound reaching the floor runs no DP: its floor segment is the only alignment scoring
     * that much, so it also fills {tb, qb}, and take_pass1 takes the job without queueing it. */
    void run_pass0(const SeqPair *pairs, int nb, const uint8_t *seqBufRef,
                   const uint8_t *seqBufQer, kswr_t *aln, Ikswv *kswv);
    /* Pass 1 of an 8-bit rescue job. sp is the pair as prepared for kswv phase 1 (reversed
     * prefixes of lengths te + 1 and qe + 1 in the sequence buffers, len2 = qe + 1, h0 =
     * KSW_XSTOP | S) and r its pass-0 result, scored with set_scoring()'s scoring (valid, and under
     * --meth the group's matrix; a banded parent implies both). Queues the job for the banded pass 1
     * and returns true when BWA3_RESCUE_BAND_P1 admits it and the band is cheaper than kswv; false
     * means the caller runs it through kswv phase 1 as before. Under an asymmetric (--meth) scoring a
     * job whose reversed prefixes (in seqBufRef / seqBufQer at sp.idr / sp.idq) hold an N is
     * declined. */
    bool take_pass1(const SeqPair &sp, const kswr_t &r, bool banded_parent, const uint8_t *seqBufRef,
                    const uint8_t *seqBufQer);
    /* Run the queued pass-1 jobs: fills aln[regid].{tb, qb} exactly as kswv phase 1 would. */
    void run_pass1(const uint8_t *seqBufRef, const uint8_t *seqBufQer, kswr_t *aln, Ikswv *kswv);
    void reset();
    /* Counters of the current batch (folded into the process totals and cleared by reset() when
     * BWA3_RESCUE_PRUNE_STATS=1). */
    const rescue_band_stats &stats() const { return stats_; }

    RescueBandBatch() = default;
    ~RescueBandBatch();
    RescueBandBatch(const RescueBandBatch &) = delete;
    RescueBandBatch &operator=(const RescueBandBatch &) = delete;

private:
    rescue_band_stats stats_;
    /* The batch's scoring is sc_. walked: a lazy parent whose floor segment (query columns [qb, qe] on
     * hull diagonal d) is the result, with no band. defer_s2: a one-band parent planned under
     * set_lazy, whose score2 is left pending when its score exceeds minsc. */
    struct parent_rec { int32_t b0, nb, c0, nc, T1, minsc, lazy, walked, qb, qe, d, defer_s2 = 0;
        int64_t rb = -1; uint64_t mate = 0; };   // plan_full()'s
    struct job {
        const uint8_t *ref, *qry;
        int32_t len2, quanta, r0, nrows, dlo, w, parent, key, target;
    };
    struct pstate {
        int32_t regid, L, S, te, qe, s2, te2, rbuf, rec, round, lazy;
        int32_t keep_at, kept;   // keep the row maxima, at keep_[kept], when te >= keep_at > 0 (link_windows)
    };
    /* A queued pass-1 job: the prepared pair, its reversed row count and band [-imax, dmax]. */
    struct p1job {
        SeqPair sp;
        int32_t nrows, imax, dmax;
    };
    /* Per-lane result of one band job: gmax, its first row (-1 if gmax == 0) and first column. */
    struct lane_res { int32_t g, te, qe; };
    void run_jobs(bool pass1);
    void finish_parent(pstate &p);
#if RB_SINGLE
    void push_single(int H, int len2, int minsc);
    bool single_ = false;
    /* A window planned with its position: parent i of this run_pass0 call, its rows, and how many of
     * them its own band runs at first (all, unless the next window in wins_ covers the rest). */
    struct win { uint64_t mate; int64_t rb; int32_t i, len1, len2, rows; };
    void link_windows(const SeqPair *pairs, int nb);
    void merge_windows();
    std::vector<win> wins_;
    std::vector<uint8_t> keep_;   // row maxima merge_windows() reads
#endif
    std::vector<int32_t> regid2parent_;
    std::vector<parent_rec> recs_;
    std::vector<rb_band> bands_;
    std::vector<rb_comp> c19_, cT_;
    std::vector<job> jobs_;
    std::vector<int32_t> order_;
    std::vector<pstate> ps_;
    std::vector<uint8_t> rpool_;
    std::vector<SeqPair> spscratch_;
    std::vector<int32_t> kswv_list_, r2buf_;
    std::vector<rb_band> kept_;
    std::vector<p1job> p1_;
    std::vector<lane_res> p1res_;
    int pending_ = -1;
    bool lazy_ = false;
    rb_scoring sc_;
    bool sc_ok_ = true;   // sc_.valid(), cached by set_scoring
    /* The 64-lane AVX-512BW kernel's scratch and group (x86; rescue_band_avx512.h), made on this
     * batch's first 64-lane group. A member rather than a thread_local: run_jobs' AVX2 scratch is
     * thread-local, but adding this one to the TLS block moved every thread-local the rescue filter
     * reads (rescue_prune_window's cref / cq) and cost the pre-rescue stage 6 % on Zen 5. */
#if defined(__x86_64__) || defined(__i386__)
    struct rb512_state *s512_ = nullptr;
#endif
};

/* Free a batch made by rescue_band_batch_new (NULL is a no-op). The aligner keeps one per tid in
 * mem_cache (rescue_band, bwamem.h), next to the batch's other per-tid state. */
RescueBandBatch *rescue_band_batch_new();
void rescue_band_batch_free(RescueBandBatch *b);
bool rescue_band_enabled();
#if RB_SINGLE
/* BWA3_RESCUE_BAND_SINGLE (default on): the NEON band kernel's one-band routing. */
bool rescue_band_single_on();
#endif
/* The default of the pass-0 cost gate (BWA3_RESCUE_BAND_COST) when kswv runs at SIMD tier `tier`
 * (simd_dispatch.h): 100 at BWAMEM3_TIER_NEON and 60 at every other tier, AVX-512BW included. See
 * rescue_band_cost_pct_default and rb_cost_pct in rescue_band.cpp. */
int rescue_band_cost_pct_default(int tier);
/* Whether this process bands pruned pass-0 parents: banding on (rescue_band_enabled) and the
 * pass-0 cost gate (BWA3_RESCUE_BAND_COST, else rescue_band_cost_pct_default for the running
 * tier) above 0. Read once. */
bool rescue_band_pass0_on();

#endif
