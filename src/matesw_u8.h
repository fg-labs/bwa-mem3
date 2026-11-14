/* u8 mate-rescue admission, shared by the aligner (bwamem_pair.cpp) and the banded-rescue harness
 * (test/rescue_band_harness.cpp), which must pick the 8-bit jobs exactly as the aligner does. */
#ifndef BWA_MEM3_MATESW_U8_H
#define BWA_MEM3_MATESW_U8_H

#include <stdint.h>
#include "bwamem.h"
#include "ksw.h"          /* KSW_XSTART, KSW_XSUBO */
#include "meth_model.h"   /* meth_cpg_on, METH_M */

/* ------------------------------------------------------------------------- *
 * u8 mate-rescue admission (tier selection)
 *
 * Mate rescue routes each pair to the 8-bit (u8) or 16-bit SW kernel. The u8
 * kernel biases scores by `shift` and stores them in a uint8_t, so it is only
 * byte-identical to the 16-bit kernel while the max attainable biased score
 * cannot saturate/early-break the u8 DP. The binding limit is the u8-only
 * early break `gmax + q->shift >= 255` in ksw.cpp (ksw_u8), i.e. the biased
 * max score must be <= 254; the batched kswv u8 kernel saturates one unit
 * later, so 254 is the tighter, shared bound.
 *
 * `shift` is the kernel's score bias: ksw derives it as `256 - min(matrix)`
 * taken as a uint8_t, which equals `-(min matrix entry)` for every matrix
 * bwa-mem3 builds (>= 1 in practice; the floor guards a degenerate matrix).
 *
 * There is a second, geometric provability condition. The u8 and 16-bit paths
 * pad the query to different widths (16*ceil(l/16) vs 8*ceil(l/8)); a pair may
 * flip tier only when those pad widths are equal, otherwise the two kernels run
 * different padded column counts and their tie-break/XS scan can diverge. That
 * equality holds exactly when l % 16 == 0 || l % 16 >= 9. Pairs already routed
 * to u8 under the historical `l_ms*a < 250` bound keep their routing regardless
 * (they were u8 before and stay u8), so the geometry clause only gates the new
 * admissions the tightened bound opens up.
 * ------------------------------------------------------------------------- */

/* Kernel score bias for an m x m scoring matrix (5, or 7 for a --meth-context
 * cpg matrix), matching ksw_qinit's `256 - (uint8_t)min` reduction over its
 * m*m entries. >= 1 for any real matrix (min <= 0). */
static inline int matesw_u8_shift(const int8_t *mat, int m = 5) {
    int mn = 0;
    for (int i = 0; i < m * m; ++i) if (mat[i] < mn) mn = mat[i];
    int s = -mn;
    return s < 1 ? 1 : s;
}

/* Worst-case (max) bias across every matrix the SW at a site could use. Taking
 * the max only ever routes MORE pairs to the safe 16-bit tier, so it can never
 * over-admit. Under --meth the actual matrix is one of mat_ot/mat_ob (chosen by
 * the rescued mate's read#); folding both in keeps the batched pre/post split
 * consistent no matter which hypothesis a pair ends up scored under. */
static inline int matesw_u8_shift_for(const mem_opt_t *opt, const int8_t *base_mat) {
    int s = matesw_u8_shift(base_mat);
    if (opt->meth.meth_mode) {
        int so = matesw_u8_shift(opt->mat_ot);
        int sb = matesw_u8_shift(opt->mat_ob);
        if (so > s) s = so;
        if (sb > s) s = sb;
        if (meth_cpg_on(opt)) {   /* the 7-code matrices the cpg rescue scores with */
            so = matesw_u8_shift(opt->mat7_ot, METH_M);
            sb = matesw_u8_shift(opt->mat7_ob, METH_M);
            if (so > s) s = so;
            if (sb > s) s = sb;
        }
    }
    return s;
}

/* Largest substitution score across every matrix the SW at a site could use:
 * the most one column can add. It is the match reward opt->a for every scoring
 * with a non-negative mismatch penalty (the --meth matrices top out at it too);
 * a negative mismatch penalty makes the mismatch the larger. Folding the --meth
 * matrices in, as matesw_u8_shift_for does, can only route MORE pairs to the
 * 16-bit tier. */
static inline int matesw_u8_qmax(const int8_t *mat, int m = 5) {
    int mx = mat[0];
    for (int i = 1; i < m * m; ++i) if (mat[i] > mx) mx = mat[i];
    return mx;
}

static inline int matesw_u8_qmax_for(const mem_opt_t *opt, const int8_t *base_mat) {
    int q = matesw_u8_qmax(base_mat);
    if (opt->meth.meth_mode) {
        int qo = matesw_u8_qmax(opt->mat_ot);
        int qb = matesw_u8_qmax(opt->mat_ob);
        if (qo > q) q = qo;
        if (qb > q) q = qb;
        if (meth_cpg_on(opt)) {   /* the 7-code matrices the cpg rescue scores with */
            qo = matesw_u8_qmax(opt->mat7_ot, METH_M);
            qb = matesw_u8_qmax(opt->mat7_ob, METH_M);
            if (qo > q) q = qo;
            if (qb > q) q = qb;
        }
    }
    return q;
}

/* True iff a mate of query length l_ms may be scored on the u8 tier
 * byte-identically. `a` is the largest per-column score
 * (matesw_u8_qmax_for(), opt->a for every scoring with a non-negative mismatch
 * penalty); `shift` the kernel bias from matesw_u8_shift_for(). */
static inline int matesw_use_u8(int l_ms, int a, int shift) {
    int prod = l_ms * a;                              /* max attainable SW score */
    return (prod + shift <= 254)                      /* no u8 saturation / early break */
        && (prod < 250                                /* historical admissions keep routing */
            || l_ms % 16 == 0 || (l_ms % 16) >= 9);   /* new admissions: pad geometry equal */
}

/* Whether mate-rescue pass 1 skips a pass-0 job staged with h0 that scored `score`: ksw_align2's
 * own gate for its reverse pass (a job staged without KSW_XSTART, or whose score is below its
 * KSW_XSUBO threshold). A job it does not skip has its staged prefixes [0, te] and [0, qe]
 * reversed in place first. Pass 1 (mem_sam_pe_batch), the lazy score2 restore that undoes the
 * reversal and the band harness all key on it. Pass 1's two loops and mem_pe_lazy_score2_one
 * write the test out (so their release code stays as it was), each tagged `matesw_pass1_skips`:
 * keep those copies in step with this one. */
static inline bool matesw_pass1_skips(int h0, int score) {
    return (h0 & KSW_XSTART) == 0 || ((h0 & KSW_XSUBO) && score < (h0 & 0xffff));
}

#endif
