/*************************************************************************************
                           The MIT License

   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
   Copyright (C) 2019  Intel Corporation, Heng Li.

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.

Authors: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
*****************************************************************************************/

#ifndef SCALAR_BANDEDSWA_HPP
#define SCALAR_BANDEDSWA_HPP

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <assert.h>
#include "macro.h"

/* SIMD compatibility layer for ARM/x86 */
#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
    /* ARM/Apple Silicon - use sse2neon for SSE translation */
    #include "simd_compat.h"
#elif (__AVX512BW__ || __AVX2__)
    #include <immintrin.h>
#else
    #include <smmintrin.h>  // for SSE4.1
    #ifndef __mmask8
    #define __mmask8 uint8_t
    #endif
    #ifndef __mmask16
    #define __mmask16 uint16_t
    #endif
#endif

#define MAX_SEQ_LEN_REF 256
#define MAX_SEQ_LEN_QER 128
#define MAX_SEQ_LEN_EXT 256
#define MAX_NUM_PAIRS 10000000
#define MAX_NUM_PAIRS_ALLOC 20000

/* Whether any vector banded-SW variant (getScores8/getScores16 +
 * smithWatermanBatchWrapper8/16) is declared and defined. ARM gets the
 * SSE2/NEON path via sse2neon. x86 gets the SSE2 path only with SSSE3
 * (the SSE2/NEON kernels use _mm_shuffle_epi8/PSHUFB), the AVX2 path with
 * AVX2, or the AVX512 path with AVX512BW. The Makefile passes -mssse3 on
 * every x86 arch target, so this is true in every CI build today — but
 * any caller-side dispatch must consult this macro rather than hand-rolled
 * subset checks (e.g. `!__SSE2__`) so a hypothetical SSE2-only-no-SSSE3
 * build still picks scalarBandedSWAWrapper instead of link-failing. */
#if (defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)) || \
    (__AVX512BW__) || (__AVX2__) || ((__SSE2__) && (__SSSE3__))
#define HAVE_BSW_VECTOR_8_16 1
#else
#define HAVE_BSW_VECTOR_8_16 0
#endif

// used in BSW and SAM-SW
#define DEFAULT_AMBIG -1


// SIMD_WIDTH in bits
// ARM64/NEON (128-bit vectors)
#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
#ifndef SIMD_WIDTH8
#define SIMD_WIDTH8 16    // 128-bit / 8-bit = 16 elements
#endif
#ifndef SIMD_WIDTH16
#define SIMD_WIDTH16 8    // 128-bit / 16-bit = 8 elements
#endif

// AVX2
#elif ((!__AVX512BW__) & (__AVX2__))
#define SIMD_WIDTH8 32
#define SIMD_WIDTH16 16

// AVX512
#elif __AVX512BW__
#define SIMD_WIDTH8 64
#define SIMD_WIDTH16 32

// SSE2
#elif ((!__AVX512BW__) & (!__AVX2__) & (__SSE2__))
#define SIMD_WIDTH8 16
#define SIMD_WIDTH16 8

// Scalar
#else
#define SIMD_WIDTH8 1
#define SIMD_WIDTH16 1
#endif

#define MAX_LINE_LEN 256
#define MAX_SEQ_LEN8 1088
#define MAX_SEQ_LEN16 32768
#define MATRIX_MIN_CUTOFF 0
#define LOW_INIT_VALUE -128
#define SORT_BLOCK_SIZE 16384
#define min_(x, y) ((x)>(y)?(y):(x))
#define max_(x, y) ((x)>(y)?(x):(y))

// True when `mat`'s ACGT 4x4 submatrix is NOT the plain symmetric
// match/mismatch matrix implied by (w_match, w_mismatch) — i.e. the cheap
// symmetric XOR LUT cannot represent it and the generic (target-major) LUT
// path is required. The default aligner matrix is symmetric, so this returns
// false on the hot path and the kernels keep their original fast prepass;
// it returns true only for an asymmetric matrix (bisulfite OT/OB), which pays
// the heavier generic prepass. N cells are handled separately, so only the
// ACGT submatrix is inspected. w_mismatch is the kernel's stored (negated)
// penalty, matching how mat off-diagonals are encoded. `m` is the matrix's
// alphabet size (row stride): 5, or 7 for a --meth-context cpg matrix, whose
// ACGT submatrix is read the same way (its CpG rows 5/6 are not inspected).
static inline bool bsw_generic_matrix(const int8_t *mat, int8_t w_match, int8_t w_mismatch,
                                      int m = 5)
{
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            int8_t expect = (i == j) ? w_match : w_mismatch;
            if (mat[i * m + j] != expect) return true;
        }
    return false;
}

// Dev/validation hook: when BWAMEM3_FORCE_GENMAT is set in the environment, the
// SW kernels take the generic-matrix prepass even for a symmetric matrix. This
// lets the standalone kernel bench (which uses the default symmetric matrix)
// (a) measure the generic path's throughput and (b) prove it is byte-identical
// to the symmetric path on symmetric inputs (amat == pmat there). Read once;
// zero cost on the production path when unset (magic-static init, no syscall in
// the hot loop). NEVER affects output for a symmetric matrix — only which
// prepass macro runs.
static inline bool bsw_force_generic_matrix()
{
    static const bool forced = (getenv("BWAMEM3_FORCE_GENMAT") != NULL);
    return forced;
}

// Rank-1 fast-path descriptor for the generic-matrix seam. Bisulfite frees
// exactly ONE ordered off-diagonal cell per strand to a match (OT: ref-C/read-T;
// OB: ref-G/read-A). When the matrix is the plain symmetric matrix plus a single
// such freed-to-match cell, the kernel can skip the byte-shuffle LUT entirely
// and just extend the match condition (SBT_PREPASS16_RANK1) — no TBL, no
// sign-extend, near parity with symmetric. Any other deviation (>=2 freed cells,
// a changed diagonal, or a freed value != w_match) falls back to the general LUT
// path. `rank1` is the only field bandedSWA's kernel branches on; (ref,read) name
// the freed cell. When `forced` is set on an otherwise-symmetric matrix we
// synthesize the no-op cell (0,0) so the bench exercises and times the rank-1 path
// while staying byte-identical to symmetric.
//
// `single` generalizes the structural test to "exactly ONE off-diagonal cell
// deviates from the canonical mismatch, to ANY value, with no diagonal change".
// `value` carries that freed cell's value. `rank1` is exactly `single && value ==
// w_match`, so it is byte-identical to the pre-generalization predicate and every
// bandedSWA caller (which reads only `.rank1`/`.ref`/`.read`) is unaffected. The
// kswv rescue kernel reads `single`/`value` to express NEUTRAL scoring (one cell
// freed to 0), which is single but not rank1.
struct BswFreedCell { bool rank1; bool single; int8_t ref; int8_t read; int8_t value; };
static inline BswFreedCell bsw_freed_cell(const int8_t *mat, int8_t w_match,
                                          int8_t w_mismatch, bool forced, int m = 5)
{
    int n_freed = 0;
    int8_t fr_ref = 0, fr_read = 0, fr_val = w_match;
    bool ok = true;   // no diagonal change (an unexpressible deviation)
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            int8_t expect = (i == j) ? w_match : w_mismatch;
            if (mat[i * m + j] == expect) continue;
            if (i != j) {                                // off-diagonal freed (any value)
                n_freed++; fr_ref = (int8_t)i; fr_read = (int8_t)j;
                fr_val = mat[i * m + j];
            } else {
                ok = false;                              // diagonal change: not expressible
            }
        }
    BswFreedCell c;
    c.single = ok && (n_freed == 1 || (forced && n_freed == 0));
    c.rank1  = c.single && fr_val == w_match;   // preserves the old predicate exactly
    c.ref    = fr_ref;
    c.read   = fr_read;
    c.value  = fr_val;                          // == w_match for the forced no-op
    return c;
}

// COLLAPSED bisulfite (the `--meth` default) frees the conversion cell AND its
// mirror, so C/T (and G/A) are mutually interchangeable: two off-diagonal cells
// (i,j) and (j,i), both to a match, with everything else canonical. This is the
// rank-1 case plus its transpose; the kernel handles it by freeing BOTH ordered
// cells (the rank-1 case is the degenerate (i,j)==(j,i) where the mirror equals
// the primary). `supported` is true ONLY for an exact symmetric mirror pair; a
// non-mirror two-cell matrix (e.g. OT+OB combined), >2 freed cells, a changed
// diagonal, or a non-match freed value all leave it false → scalar fallback.
// (refA,readA) is the primary cell, (refB,readB) its mirror.
struct BswFreedPair { bool supported; int8_t refA, readA, refB, readB; };
static inline BswFreedPair bsw_freed_pair(const int8_t *mat, int8_t w_match,
                                          int8_t w_mismatch, int m = 5)
{
    int n_freed = 0;
    int8_t r[2] = {0, 0}, c[2] = {0, 0};
    bool ok = true;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            int8_t expect = (i == j) ? w_match : w_mismatch;
            if (mat[i * m + j] == expect) continue;
            if (i != j && mat[i * m + j] == w_match) {   // off-diagonal freed to match
                if (n_freed < 2) { r[n_freed] = (int8_t)i; c[n_freed] = (int8_t)j; }
                n_freed++;
            } else {
                ok = false;                              // diagonal change / non-match freed
            }
        }
    BswFreedPair p;
    p.supported = false;
    p.refA = p.readA = p.refB = p.readB = 0;
    if (ok && n_freed == 2 && r[0] == c[1] && c[0] == r[1]) {  // exact (i,j)/(j,i) mirror
        p.supported = true;
        p.refA = r[0]; p.readA = c[0];
        p.refB = r[1]; p.readB = c[1];
    }
    return p;
}

// Per-row freed cells, for the 16-bit compaction drivers' inline scoring of an asymmetric
// matrix. Expressible when the ACGT diagonal is w_match and each reference row ACGT has at most
// one off-diagonal cell that is not w_mismatch (to any value). That covers every --meth matrix:
// genomic (one cell freed to a match), collapsed (a cell and its mirror, one per row) and neutral
// (one cell freed to 0). Such a cell scores as the symmetric matrix overridden on one read code
// per reference row: score(r, q) = q == read[k] && r == ref[k] ? val[k] : sym(r, q). A kernel
// hoists the row's override (read code and value per lane) out of the cell loop. N cells are
// w_ambig in every kernel, so mat's N row and column are not read.
struct BswRowFree { bool ok; int n; int8_t ref[4], read[4], val[4]; };
static inline BswRowFree bsw_row_free(const int8_t *mat, int8_t w_match, int8_t w_mismatch, int m = 5)
{
    BswRowFree f;
    f.ok = true; f.n = 0;
    for (int i = 0; i < 4; i++) { f.ref[i] = 0; f.read[i] = 0; f.val[i] = 0; }
    for (int i = 0; i < 4; i++) {
        int freed = 0;
        for (int j = 0; j < 4; j++) {
            const int8_t v = mat[i * m + j];
            if (i == j) { if (v != w_match) f.ok = false; continue; }
            if (v == w_mismatch) continue;
            if (freed++ == 0) { f.ref[f.n] = (int8_t) i; f.read[f.n] = (int8_t) j; f.val[f.n] = v; f.n++; }
            else f.ok = false;
        }
    }
    return f;
}

typedef struct dnaSeqPair
{
    int32_t idr, idq, id;
    int32_t len1, len2;
    int32_t h0;
    int seqid, regid;
    int32_t score, tle, gtle, qle;
    int32_t gscore, max_off;
    // PR 26c.1: per-pair SW band upper bound derived from the ungapped
    // score. 0 means "use default opt->w"; any positive value is an
    // upper bound on useful band offset for this pair. Default-initialized
    // here so stack-local SeqPair instances that don't reach every
    // construction-site assignment (e.g. RIGHT-only paths that skip the
    // LEFT tight_band assignment, or seeding paths that don't run
    // ungapped_analyze) start at the safe sentinel rather than indeterminate.
    int32_t tight_band = 0;
    // --adaptive-band: per-pair band implied by the chain's seed diagonal spread
    // (capped at opt->w). Retry-floor for adaptive banding; 0 when off/no indel.
    int32_t chain_band = 0;
    // Q3 instrumentation: would-be ungapped extension score (full diagonal
    // walk, mirrors the HIT-path walk semantics). Computed at LEFT queue
    // time for non-HIT pairs; carried through SW retry-collect; read at
    // commit. -1 means undefined (e.g., zero-length).
    int32_t ugp_walk_score = -1;
    // Set by the construction-time RIGHT ungapped attempt (when
    // a->score != -1 made fp_h0 known) so the post-left-SW pass doesn't
    // double-count UGP_R_ATTEMPT / UGP_R_TIGHT / UGP_R_HIT.
    uint8_t ugp_r_attempted = 0;
    // issue 173 / Task 5 (--meth batched mate rescue): per-pair bisulfite
    // hypothesis tag for the batched kswv mate-rescue partition. 1 = OT
    // (mat_ot, frees C->T), 0 = OB (mat_ob, frees G->A); -1 = non-meth
    // (default; the kernels never read this field, so it does not perturb
    // the non-meth getScores8/16 results — proven by the unchanged goldens).
    // Extension pairs carry their region's strand-adjusted hypothesis here
    // (mem_alnreg_t.meth_strand_hyp, same values), set where they are staged.
    int8_t meth_hyp = -1;
    // Certified probe rung's band (ungapped_analyze_pb's probe band): equal to a
    // nonzero tight_band, and also set on non-HIT pairs with
    // FP_TIGHT_MAX < len2 <= FP_N_MAX, whose tight_band stays 0 for the
    // --adaptive-band ladder. Read only by bsw_tb_probe_rung, which uses it to pick
    // a bucket width and certifies at that width, so it never decides output. 0
    // means "no bound"; FP_PROBE_BAND_NUM0 (negative, ungapped_ext.h) marks a non-HIT
    // pair whose band numerator is <= 0 (tight_band 0), which the rung probes at its
    // clip slack. int16 (sits in the struct's tail padding): the band is <= -w, so the
    // INT16_MAX saturation at the stores only guards the narrowing for an extreme -w.
    int16_t probe_band = 0;
}SeqPair;

/* The certified probe rung's band need for a pair: its probe band (a negative
 * FP_PROBE_BAND_NUM0 marker counts as 0) plus the clip slack the rung certifies with.
 * bsw_tb_probe_rung keys its buckets on it and certifies with it, and the kernels read it
 * (bsw_lane_band, bsw_group_band), so the two always agree on a pair's need. */
static inline int bsw_probe_w_need(int probe_band, int slack)
{
    /* Summed wide and saturated: a slack near INT_MAX (a huge clip penalty) must read as a need
     * past every width, not wrap to a negative one. */
    const int64_t need = (int64_t) (probe_band < 0 ? 0 : probe_band) + slack;
    return need > INT32_MAX ? INT32_MAX : (int) need;
}

/* A pair's band need under set_lane_band_slack: with a slack >= 0, a pair with a nonzero
 * probe_band needs min(w, its w_need); otherwise (no slack, or no probe band) the call's w. */
static inline int bsw_lane_band(int w, const SeqPair &sp, int slack)
{
    if (slack < 0 || sp.probe_band == 0) return w;
    const int need = bsw_probe_w_need(sp.probe_band, slack);
    return need < w ? need : w;
}

/* BWA3_PROBE_RUNG_STATS: how many lane groups (the batch wrappers and the AVX2 8-bit driver,
 * which band a group at its widest need) and lanes (the drivers that band each lane on its own,
 * and the scalar kernel) this thread's kernels set up below their call's w under
 * set_lane_band_slack. Counted once per group or lane at setup, never in a cell loop, through an
 * out-of-line cold call so the kernels' code is unchanged when nothing runs narrow; the probe
 * rung reads it around a bucket call. Both are defined in simd_dispatch.cpp, a TU built once
 * (not per tier), so every kernel copy shares them. */
extern __thread uint64_t bsw_lane_band_narrow;
__attribute__((cold, noinline)) void bsw_lane_band_note_narrow(void);

/* bsw_lane_band for a kernel lane: counts the lane in bsw_lane_band_narrow when it runs below w. */
static inline int bsw_lane_band_counted(int w, const SeqPair &sp, int slack)
{
    const int b = bsw_lane_band(w, sp, slack);
    if (b < w) bsw_lane_band_note_narrow();
    return b;
}

/* The band a lane group of the batch wrappers runs at under set_lane_band_slack: the widest
 * bsw_lane_band of its `nreal` real pairs p[0..nreal), so at most w and at least each pair's
 * own need. One width for the whole group, because a group shares its column range (the union
 * of its lanes' bands) and takes the unmasked cell loop only on the columns inside every
 * lane's band: lanes narrower than their neighbours save no column and move the columns
 * between the two widths to the masked loop. The group then runs exactly as a call at that
 * width does (the kernels apply their usual max_ins / max_del clamp per lane on top). */
static inline int bsw_group_band(int w, const SeqPair *p, int nreal, int slack)
{
    if (slack < 0) return w;
    int g = 0;
    for (int l = 0; l < nreal; l++) {
        const int b = bsw_lane_band(w, p[l], slack);
        if (b > g) g = b;
    }
    if (nreal <= 0) return w;
    if (g < w) bsw_lane_band_note_narrow();
    return g;
}

typedef struct dnaOutScore
{
    int32_t score, tle, gtle, qle;
    int32_t gscore, max_off;
} OutScore;

typedef struct {
    int32_t h, e;
} eh_t;


/* Same-row lane compaction in getScores8 (set_lane_compaction; the drivers are
 * bandedSWA_compact.inc, bandedSWA_compact256.inc and bandedSWA_compact512.inc, the plan
 * bsw_compact.h). */
#define BSW_COMPACT_GROUPS_NEON    8    /* groups per superblock, NEON (16 lanes) */
#define BSW_COMPACT_GROUPS_AVX2    6    /* groups per superblock, AVX2 (32 lanes); the 8-bit kernel
                                           at 4 or 8 measured within 2% of 6, at 2 7-11% slower */
#define BSW_COMPACT_GROUPS_AVX512  4    /* groups per superblock, AVX-512BW (64 lanes) */
#define BSW_COMPACT_GROUPS_MAX     32
/* Bands of w <= 30 (the short probe rungs of the extension ladder) have few early-finishing
 * lanes, so compaction would only pay its driver overhead there; they do not compact (AVX2 runs
 * them, and every one-group call, on the driver's lean row at one group per superblock). */
#define BSW_COMPACT_MIN_W_DEFAULT  31

/* Same-row lane compaction in getScores16 (set_lane_compaction16; the drivers are
 * bandedSWA_compact16.inc on NEON, bandedSWA_compact16_256.inc on AVX2 and
 * bandedSWA_compact16_512.inc on AVX-512BW): groups per superblock per tier, and rows per block.
 * Overridable at build time for measurement. The SSE tiers do not compact the 16-bit kernel. */
#ifndef BSW16_COMPACT_GROUPS_NEON
#define BSW16_COMPACT_GROUPS_NEON  8    /* 8-lane groups */
#endif
#ifndef BSW16_COMPACT_GROUPS_AVX2
#define BSW16_COMPACT_GROUPS_AVX2  6    /* 16-lane groups */
#endif
#ifndef BSW16_COMPACT_GROUPS_AVX512
#define BSW16_COMPACT_GROUPS_AVX512 2   /* 32-lane groups */
#endif
#ifndef BSW16_COMPACT_ROWS_DEFAULT
#define BSW16_COMPACT_ROWS_DEFAULT 8
#endif
#if defined(__aarch64__)
#define BSW16_COMPACT_GROUPS_TIER BSW16_COMPACT_GROUPS_NEON
#elif defined(__AVX512BW__)
#define BSW16_COMPACT_GROUPS_TIER BSW16_COMPACT_GROUPS_AVX512
#elif defined(__AVX2__)
#define BSW16_COMPACT_GROUPS_TIER BSW16_COMPACT_GROUPS_AVX2
#else
#define BSW16_COMPACT_GROUPS_TIER 0
#endif

/* Running totals of one kernel object's compaction work (lane_compaction_counts()):
 * superblocks run, lanes moved, and groups retired by evacuation (a group whose lanes all
 * finished is not counted), and lanes stopped early by the exact lane stop (xstops; see
 * bsw_exact_stop_enabled; a lane stopped on its last row, which would have ended there anyway,
 * is not counted: bsw_early_stops, bsw16_early_stops). Never reset. */
struct BswCompactCounts {
    uint64_t superblocks = 0, moves = 0, retired = 0, xstops = 0;
};

/* Running totals of the 8-bit extension batches one kernel object ran in each score domain
 * (bsw8_score_domain_counts()): a batch is one group of the tier's lane count through the
 * plain wrapper, or one group's superblock entry through the compaction driver. Only the
 * AVX-512BW tier has two domains (see bsw8_gap_bytes_fit_int8); the other tiers leave both
 * at zero. One increment per batch, for the tests that pin which instantiation a scoring
 * takes. Never reset. */
struct BswScoreDomainCounts {
    uint64_t signed_batches = 0, unsigned_batches = 0;
};

/* --meth-context cpg reference codes in the kernels' reference stream (the
 * values of METH_C5 / METH_G6 in meth_model.h; test_bandedswa_cpg.cpp checks
 * they agree). See "CpG arm" in bandedSWA.cpp. */
#define BSW_CPG_C5 5
#define BSW_CPG_G6 6

/* The 16-bit compaction drivers' "no freed read code" in a row's override vector (C16_SBT_OVR):
 * equal to no read code in any 16-bit SoA stream (0..3, N 0xFFFF or AMBQ16, pad DUMMY2). */
#define BSW16_OVR_NONE 0x7F7F

/* Function alignment of the smithWaterman*_8 / _16 extension kernels. Their
 * cell loops are sensitive to where they fall relative to 64-byte boundaries:
 * as template instantiations each is a COMDAT section with the default
 * 16-byte alignment, so its 64-byte phase depends on link order, and one such
 * shift measured -3.5% on the AVX2 16-bit kernel (clang 19, Sapphire Rapids)
 * with byte-identical instructions. At 64 bytes every tier's kernel measured
 * within noise of the pre-template build. The 8-bit lane-compaction drivers
 * keep the default: at 64 bytes the AVX2 one measured 1-2% slower. On the
 * declarations: clang does not apply the attribute from an out-of-class
 * template definition alone. */
#define BSW_KERNEL_ALIGN __attribute__((aligned(64)))

#include "kernel_dispatch.h"  /* must come before BandedPairWiseSW class so per-tier compiles see the renamed symbol */

#include <memory>

/* Abstract interface for the banded Smith-Waterman batch kernel.
 * Concrete implementations are per-tier mangled subclasses (BandedPairWiseSW
 * compiled with KERNEL_VARIANT=_sse41/_sse42/_avx/_avx2/_avx512bw on x86,
 * unsuffixed on arm64). Construct via make_banded_pair_wise_sw().
 *
 * getScores8/getScores16 are declared unconditionally here even though the
 * concrete class only defines them when HAVE_BSW_VECTOR_8_16 holds (which
 * currently means at least SSSE3 on x86 or NEON on arm64 — every tier we
 * ship). A future build that disables vector kernels (HAVE_BSW_VECTOR_8_16=0)
 * would fail to compile because the `final` concrete class would lack
 * overrides for these pure-virtual methods. If that build is ever needed,
 * either tighten the guards on these decls to match the cpp side, or
 * provide scalar wrappers. */
/* A kernel object's DP scratch slab: `bytes` bytes at `base` (64-byte aligned), or {NULL, 0} for
 * an object that has none to lend. */
struct BswScratch {
    void *base;
    size_t bytes;
    BswScratch() : base(nullptr), bytes(0) {}
    BswScratch(void *base_, size_t bytes_) : base(base_), bytes(bytes_) {}
};

class IBandedPairWiseSW {
public:
    virtual ~IBandedPairWiseSW() = default;

    /* The scratch slab this object runs its getScores8 / getScores16 calls in, for a second
     * kernel object to run in too (make_bsw_kernel_m_scratch; BswSmallNarrow does this for the
     * AVX2 kernel in the AVX-512BW one's slab, the only pair that shares). No result of a call
     * depends on what the slab held when the call started: it comes from the allocator
     * uninitialised, and test_bsw_small_narrow.cpp overwrites it between calls of that pair. Two
     * objects may use one slab only if their calls never overlap in time and the lender outlives
     * the borrower. {NULL, 0} (the default) when the object has no slab to lend. */
    virtual BswScratch scratch() const { return BswScratch(); }

    virtual int scalarBandedSWA(int qlen, const uint8_t *query, int tlen,
                                const uint8_t *target, int32_t w,
                                int h0, int *_qle, int *_tle,
                                int *_gtle, int *_gscore,
                                int *_max_off) = 0;

    virtual void scalarBandedSWAWrapper(SeqPair *seqPairArray,
                                        uint8_t *seqBufRef,
                                        uint8_t *seqBufQer,
                                        int numPairs,
                                        int nthreads,
                                        int32_t w) = 0;

    /* Batched banded Smith-Waterman over `numPairs` SeqPairs.
     *
     * PADDING-LANE CONTRACT (must be honored by every caller):
     * the kernel rounds the batch up to a whole number of SIMD lanes
     * (SIMD_WIDTH8 for getScores8, SIMD_WIDTH16 for getScores16 — tier
     * dependent, up to 64) and *writes* the trailing padding lanes
     * pairArray[numPairs .. roundup(numPairs, SIMD_WIDTH)) itself, setting
     * their id and zeroing len1/len2/idr/idq/h0 on every tier (idr/idq handling
     * is described below). The caller MUST therefore allocate at
     * least roundup(numPairs, SIMD_WIDTH) SeqPair slots, NOT just numPairs, or those
     * writes (and the SoA gather that reads len1/len2 back) run off the end of
     * the array. A caller that does not know the active tier should round up to
     * the max lane count (64). The pipeline over-allocates and is safe; a
     * direct caller that sized the array to exactly numPairs crashed on
     * AVX2/AVX-512 — see the test helper BatchBuffers
     * (test/framework/seqpair_batch.h), which allocates numPairs + SIMD_WIDTH8
     * SeqPair slots and so satisfies this rule.
     *
     * Every tier's per-lane compute loop iterates over the padded tail (its
     * inner j-loop reaches i+j == roundNumPairs-1) and forms seqBufRef+idr /
     * seqBufQer+idq for each padded lane, though it never dereferences them
     * (padded len1==len2==0, so the copy loops run zero iterations). A padding
     * loop therefore keeps idr/idq in a defined state (zeroed) so that
     * pointer is seqBuf+0 (in-bounds) rather than seqBuf+<indeterminate>. Tiers
     * whose prefetch is bounded to < roundNumPairs also read padded idr/idq to
     * form a prefetch address, which the same zeroing keeps in-bounds. No tier
     * ever reads past the rounded-up region, so no +PFD slack beyond
     * roundup(numPairs, SIMD_WIDTH) is required of the caller:
     *
     *   - The 128-bit 8-bit implementation (SSE2/NEON getScores8) zeroes padded
     *     idr/idq (like the tiers below) and additionally bounds the prefetch of
     *     pairArray[i+j+PFD] to < numPairs -- a pure locality choice, since a
     *     padded successor is non-existent and there is no useful line to
     *     prefetch; the numPairs bound loses no real prefetch.
     *
     *   - Every getScores16 (and the 256-bit/512-bit 8-bit getScores8) bounds the
     *     prefetch to < roundNumPairs, so it reads padded lanes' idr/idq to form
     *     a prefetch address; its padding loop zeroes idr/idq so that read, and
     *     the per-lane compute pointer, both land at seqBuf offset 0.
     *
     * The per-lane SoA seed loop likewise reads back each lane's h0 (the tail of
     * a batch indexes padding lanes, since the inner loop spans a full SIMD_WIDTH);
     * the padding loop zeroes h0 above for the same reason. A padded lane's result
     * is never consumed -- every tier sets its len1 = 0 (so its DP body does no
     * work) and the caller reads results back only for pairArray[0 .. numPairs).
     * Padded lanes do still take part in the batch's cross-lane reductions (e.g.
     * the all-lanes-done exit test), so the zeroing is not purely cosmetic; it is
     * whole-aligner output that is byte-identical with vs. without it (validated
     * across all SIMD tiers), and the zeroing keeps the padded-lane read well-
     * defined for MemorySanitizer besides. */
    virtual void getScores8(SeqPair *pairArray,
                            uint8_t *seqBufRef,
                            uint8_t *seqBufQer,
                            int32_t numPairs,
                            uint16_t numThreads,
                            int32_t w) = 0;

    /* See getScores8 for the padding-lane / prefetch contract. getScores16
     * always takes the < roundNumPairs prefetch branch described there (with
     * SIMD_WIDTH16 lanes) and zeroes padded idr/idq accordingly. */
    virtual void getScores16(SeqPair *pairArray,
                             uint8_t *seqBufRef,
                             uint8_t *seqBufQer,
                             int32_t numPairs,
                             uint16_t numThreads,
                             int32_t w) = 0;

    /* SW_cells is a public field on BandedPairWiseSW today; expose as a getter
     * on the interface so non-virtual access through the unique_ptr works. */
    virtual uint64_t sw_cells() const = 0;

    /* Enable getScores{8,16}'s sub-slice overshoot guard on this object. Off by
     * default: only sub-slice callers (the --meth OT/OB kernels) need it, and
     * for whole-array callers the guard is pure overhead. Set once at setup,
     * before any (possibly multi-threaded) getScores call. */
    virtual void set_guard_overshoot(bool on) = 0;

    /* Band needs for the certified probe rung. With slack >= 0, a pair whose probe_band is
     * nonzero needs only bsw_lane_band(w, pair, slack) <= w, the width the rung certifies it
     * at, and a call runs it at a width between that and w:
     *   - the getScores8/16 batch wrappers run each lane group at the widest need among its
     *     pairs (bsw_group_band), exactly as a call at that width runs it. So does the AVX2
     *     8-bit lane-compaction driver, through which the AVX2 getScores8 sends every call
     *     while lane compaction is on: each group starts at its widest need, and a lane moved
     *     to another group keeps the band it started with;
     *   - the other lane-compaction drivers (NEON and AVX-512BW 8-bit, every 16-bit one) and
     *     scalarBandedSWAWrapper run each pair at its own need.
     * slack < 0 (the default) runs every pair at w. Only the rung sets it, around its own
     * bucket calls: the ladder's pairs carry probe bands too and must run at the ladder's w.
     * Not for concurrent use. */
    virtual void set_lane_band_slack(int slack) = 0;
    virtual int lane_band_slack() const = 0;

    /* --meth-context cpg: switch getScores8/16 to the CpG arm. The object must
     * be built on a 7-code matrix (m = 7, meth_model.h) whose ACGT block is the
     * plain symmetric matrix and whose only other difference from it is one
     * cell: reference code fr_ref_base + 4 (C5 or G6) x read fr_read, worth
     * fr_val, which must not exceed w_match (the band clamp and the 8-bit
     * envelope bound a cell by w_match). The targets it scores are
     * CpG-labelled windows (codes 0..3, 5, 6).
     * Every result equals scalarBandedSWA's on the same object, except gscore and gtle on a
     * lane the 8-bit compaction drivers' exact lane stop retires once every caller is bound to
     * clip it (see set_lane_compaction). OT passes
     * (METH_C, METH_T, mat7_ot's C5 x T cell), OB (METH_G, METH_A, mat7_ob's
     * G6 x A cell). Set once at setup, before any getScores call; there is no
     * way back. */
    virtual void set_meth_cpg(int fr_ref_base, int fr_read, int fr_val) = 0;

    /* Same-row lane compaction in getScores8 (NEON, AVX2 and AVX-512BW tiers; a no-op on the
     * others). A batch runs in superblocks of `groups` lane groups in row lockstep, and the
     * live lanes of a group are moved into dead lanes of the others once they fit, so finished
     * pairs stop costing vector rows. Score, qle, tle and max_off equal the plain wrapper's
     * (exact by lane independence; see bandedSWA_compact.inc), and so do gscore and gtle except
     * on a lane the exact lane stop retires once its final gscore is bound to be clipped by
     * every caller (gscore <= score - end bonus; bsw_exact_stop_enabled in bsw_compact.h), where
     * they are the query-end capture at the stop. `groups` <= 0 runs the plain wrapper;
     * larger values are capped at BSW_COMPACT_GROUPS_MAX. Only bands w >= `min_w` compact, and
     * only batches of more than one lane group (with compaction on, AVX2 runs the calls that do
     * not compact on the driver's lean row, one group per superblock). The defaults are the
     * measured production setting: on AVX-512BW 4 groups, on AVX2 6, on NEON 8 groups on every aarch64
     * build, Apple silicon included (BSW8_ROW_LEAN; the compaction driver always runs that row), off
     * only in -DBSW8_ROW_LEAN=0 builds, all at w >= 31. Other values exist for the unit tests, which
     * compare the two paths on the same build. Set at setup, before getScores; like the rest
     * of this object's state it is not for concurrent use. */
    virtual void set_lane_compaction(int groups, int min_w) = 0;

    /* This object's compaction totals since construction (all zero on tiers without it). */
    virtual BswCompactCounts lane_compaction_counts() const = 0;

    /* This object's 8-bit extension batches per score domain since construction (both zero
     * on tiers with a single domain). */
    virtual BswScoreDomainCounts bsw8_score_domain_counts() const = 0;
    /* Same-row lane compaction in getScores16 (NEON, AVX2 and AVX-512BW tiers; a no-op on the
     * SSE tiers). A batch runs in superblocks of `groups` lane groups in block lockstep, `rows` rows per block,
     * and at block ends the live lanes of a group are moved into dead lanes of the others once
     * they fit, so finished pairs stop costing vector rows. Every result field equals the plain
     * wrapper's (exact by lane independence; see bandedSWA_compact16.inc). `groups` <= 0 runs
     * the plain wrapper; larger values are capped at BSW_COMPACT_GROUPS_MAX; `rows` < 1 counts as
     * 1. Only batches of more than one lane group compact. The default is the measured setting:
     * BSW16_COMPACT_GROUPS_TIER groups and BSW16_COMPACT_ROWS_DEFAULT rows, off on the SSE
     * tiers. Set at setup, before getScores; not for concurrent use. */
    virtual void set_lane_compaction16(int groups, int rows) = 0;

    /* This object's 16-bit compaction totals since construction (all zero without it). */
    virtual BswCompactCounts lane_compaction16_counts() const = 0;

    /* Whether this object's last getScores8 / getScores16 call ran an 8-bit compaction driver
     * (false after a getScores16 call, a plain-wrapper call, or none yet). Only those drivers
     * take the exact lane stop's clip-bound arm, which may leave gscore / gtle at their value at
     * the stop on a lane every caller clips, so a result from any other call is exact in every
     * field. Not read on the alignment path. */
    virtual bool lane_compaction8_ran() const = 0;
};

/* Factory: returns a per-tier concrete BandedPairWiseSW. Construction
 * arguments mirror the BandedPairWiseSW ctor exactly. `m` is the alphabet size
 * of `mat` (its row stride, target-major mat[ref*m + read]): 5, or 7 for a
 * --meth-context cpg matrix (meth_model.h). The SIMD kernels read the ACGT
 * submatrix at stride m; an m = 7 object scores CpG-labelled targets in its
 * SIMD kernels only after set_meth_cpg (scalarBandedSWA scores them at any
 * time). */
std::unique_ptr<IBandedPairWiseSW> make_banded_pair_wise_sw(
    int o_del, int e_del, int o_ins, int e_ins, int zdrop,
    int end_bonus, const int8_t *mat,
    int8_t w_match, int8_t w_mismatch, int numThreads, int m = 5);

/* The x86 8-bit extension kernels broadcast each gap penalty as the byte of its int value
 * ((uint8_t)(o + e) and (uint8_t) e, as _mm512_set1_epi8 / _mm256_set1_epi8 truncate). The
 * AVX-512BW kernel's signed-domain form (smithWaterman512_8Impl<true>, which carries every
 * score byte as score ^ 0x80) subtracts those bytes with int8 saturation, which is exact only
 * when every one of them is at most 127; for any larger byte the unsigned-domain form runs.
 * Decided once per batch; the wrappers seed H in the matching domain. */
static inline bool bsw8_gap_bytes_fit_int8(int o_del, int e_del, int o_ins, int e_ins)
{
    return (uint8_t) (o_del + e_del) <= 127 && (uint8_t) e_del <= 127 &&
           (uint8_t) (o_ins + e_ins) <= 127 && (uint8_t) e_ins <= 127;
}

/* Per-tier factory function forward declarations.
 * Defined in bandedSWA.<tier>.o (each kernel TU compile).
 * Called from simd_dispatch.cpp to construct the right per-tier concrete
 * class without exposing the class layout to the dispatcher TU (which
 * previously caused an ODR size mismatch / heap corruption). */
#if defined(__x86_64__) || defined(__i386__)
/* As make_bsw_kernel_<tier>, plus the matrix's alphabet size `m` (the ctor's). */
extern "C" IBandedPairWiseSW *make_bsw_kernel_m_sse41(int, int, int, int, int, int,
                                                      const int8_t*, int8_t, int8_t, int, int);
extern "C" IBandedPairWiseSW *make_bsw_kernel_m_sse42(int, int, int, int, int, int,
                                                      const int8_t*, int8_t, int8_t, int, int);
extern "C" IBandedPairWiseSW *make_bsw_kernel_m_avx(int, int, int, int, int, int,
                                                    const int8_t*, int8_t, int8_t, int, int);
extern "C" IBandedPairWiseSW *make_bsw_kernel_m_avx2(int, int, int, int, int, int,
                                                     const int8_t*, int8_t, int8_t, int, int);
extern "C" IBandedPairWiseSW *make_bsw_kernel_m_avx512bw(int, int, int, int, int, int,
                                                         const int8_t*, int8_t, int8_t, int, int);
/* As make_bsw_kernel_m_avx2, run in a borrowed scratch slab when it is large enough (see
 * BandedPairWiseSW's constructor). Only the AVX2 tier has a caller (BswSmallNarrow at the
 * AVX-512BW tier); the symbol exists for every tier because the kernel TU is compiled per tier. */
extern "C" IBandedPairWiseSW *make_bsw_kernel_m_scratch_avx2(int, int, int, int, int, int,
                                                             const int8_t*, int8_t, int8_t, int, int,
                                                             void*, size_t);
extern "C" IBandedPairWiseSW *make_bsw_kernel_sse41(int, int, int, int, int, int,
                                                    const int8_t*, int8_t, int8_t, int);
extern "C" IBandedPairWiseSW *make_bsw_kernel_sse42(int, int, int, int, int, int,
                                                    const int8_t*, int8_t, int8_t, int);
extern "C" IBandedPairWiseSW *make_bsw_kernel_avx(int, int, int, int, int, int,
                                                  const int8_t*, int8_t, int8_t, int);
extern "C" IBandedPairWiseSW *make_bsw_kernel_avx2(int, int, int, int, int, int,
                                                   const int8_t*, int8_t, int8_t, int);
extern "C" IBandedPairWiseSW *make_bsw_kernel_avx512bw(int, int, int, int, int, int,
                                                       const int8_t*, int8_t, int8_t, int);
#endif


class BandedPairWiseSW final : public IBandedPairWiseSW {
    
public:
    uint64_t SW_cells;

    /* `m_` is the alphabet size of `mat_` (see make_banded_pair_wise_sw).
     *
     * `borrowed` is another kernel object's scratch slab (IBandedPairWiseSW::scratch) to run
     * in instead of allocating one. It is used only when it is 64-byte aligned and at least as
     * large as the slab this object would allocate for `numThreads`; otherwise (and for the
     * default {NULL, 0}) the object allocates and owns its own. The caller keeps a borrowed slab
     * alive for this object's lifetime and never runs the two objects' calls at the same time. */
    BandedPairWiseSW(const int o_del, const int e_del, const int o_ins,
                     const int e_ins, const int zdrop,
                     const int end_bonus, const int8_t *mat_,
                     const int8_t w_match, const int8_t w_mismatch, int numThreads,
                     int m_ = 5, BswScratch borrowed = BswScratch());
    ~BandedPairWiseSW();

    BswScratch scratch() const override { return BswScratch(dp_slab_, dp_slab_bytes_); }

    // Owns dp_slab_ via raw pointer (unless borrowed); copying or moving would alias the
    // allocation and double-free on destruction. Disable both.
    BandedPairWiseSW(const BandedPairWiseSW&)            = delete;
    BandedPairWiseSW& operator=(const BandedPairWiseSW&) = delete;
    BandedPairWiseSW(BandedPairWiseSW&&)                 = delete;
    BandedPairWiseSW& operator=(BandedPairWiseSW&&)      = delete;

    uint64_t sw_cells() const override { return SW_cells; }

    // When true, getScores{8,16} save/restore the padding-lane overshoot past
    // numPairs (needed only by sub-slice callers -- the --meth OT/OB kernels).
    // Read-only during scoring; set once at setup via set_guard_overshoot.
    bool guard_overshoot_ = false;
    void set_guard_overshoot(bool on) override { guard_overshoot_ = on; }

    // Band-need slack for the certified probe rung (see set_lane_band_slack); -1 = off.
    int lane_band_slack_ = -1;
    void set_lane_band_slack(int slack) override { lane_band_slack_ = slack < 0 ? -1 : slack; }
    int lane_band_slack() const override { return lane_band_slack_; }

    void set_meth_cpg(int fr_ref_base, int fr_read, int fr_val) override;

    // Same-row lane compaction settings, read by getScores8 on the NEON, AVX2 and AVX-512BW tiers
    // (unused elsewhere). The constructor sets the tier's default; see set_lane_compaction.
    int compact_groups_ = 0;
    int compact_min_w_  = BSW_COMPACT_MIN_W_DEFAULT;
    bool compact8_ran_  = false;   // lane_compaction8_ran: set by every getScores8 / getScores16 call
    void set_lane_compaction(int groups, int min_w) override {
        compact_groups_ = groups <= 0 ? 0 : (groups > BSW_COMPACT_GROUPS_MAX ? BSW_COMPACT_GROUPS_MAX : groups);
        compact_min_w_  = min_w;
    }
    BswCompactCounts lane_compaction_counts() const override { return compact_counts_; }
    bool lane_compaction8_ran() const override { return compact8_ran_; }
    BswScoreDomainCounts bsw8_score_domain_counts() const override { return domain_counts_; }

    // Scalar code section
    int scalarBandedSWA(int qlen, const uint8_t *query, int tlen,
                        const uint8_t *target, int32_t w,
                        int h0, int *_qle, int *_tle,
                        int *_gtle, int *_gscore,
                        int *_max_off) override;

    void scalarBandedSWAWrapper(SeqPair *seqPairArray,
                                uint8_t *seqBufRef,
                                uint8_t *seqBufQer,
                                int numPairs,
                                int nthreads,
                                int32_t w) override;

#if (defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)) || ((!__AVX512BW__) && (!__AVX2__) && (__SSE2__) && (__SSSE3__))
    // On ARM: use SSE2 path via sse2neon translation
    // On x86 SSE2: native SSE2 implementation (requires SSSE3 for
    // _mm_shuffle_epi8 / PSHUFB used by SBT_PREPASS8_LUT). The declaration
    // guard here MUST stay in lockstep with the matching definition guard
    // in bandedSWA.cpp — the `#if ((!__AVX512BW__) && (!__AVX2__) &&
    // (__SSE2__) && (__SSSE3__))` block that opens the SSE2/NEON section
    // (search for "SSE2 code"); otherwise the SSE2-only build will link-fail.
    // 8 bit vector code section
    void getScores8(SeqPair *pairArray,
                    uint8_t *seqBufRef,
                    uint8_t *seqBufQer,
                    int32_t numPairs,
                    uint16_t numThreads,
                    int32_t w) override;

    template <bool CPG>
    void smithWatermanBatchWrapper8(SeqPair *pairArray,
                                   uint8_t *seqBufRef,
                                   uint8_t *seqBufQer,
                                   int32_t numPairs,
                                   uint16_t numThreads,
                                   int32_t w);

    template <bool CPG, bool SHARE_OE>
    BSW_KERNEL_ALIGN
    void smithWaterman128_8(uint8_t seq1SoA[],
                            uint8_t seq2SoA[],
                            int nrow,
                            int ncol,
                            SeqPair *p,
                            uint8_t h0[],
                            uint16_t tid,
                            int32_t numPairs,
                            int zdrop,
                            int32_t w,
                            uint8_t myband[]);
#if defined(__aarch64__)
    // Same-row lane compaction: superblocks of K 16-lane groups in row lockstep; see
    // bandedSWA_compact.inc and set_lane_compaction.
    template <bool CPG, bool SHARE_OE>
    void smithWatermanBatchWrapper8Compact(SeqPair *pairArray,
                                           uint8_t *seqBufRef,
                                           uint8_t *seqBufQer,
                                           int32_t numPairs,
                                           int32_t w,
                                           int K);
    // The 16-bit kernel's: superblocks of K 8-lane groups in block lockstep, R rows per block;
    // see bandedSWA_compact16.inc and set_lane_compaction16.
    template <bool CPG, bool SHARE_OE, bool OVR>
    void smithWatermanBatchWrapper16Compact(SeqPair *pairArray,
                                            uint8_t *seqBufRef,
                                            uint8_t *seqBufQer,
                                            int32_t numPairs,
                                            int32_t w,
                                            int K,
                                            int R);
#endif
    // 16 bit vector code section
    void getScores16(SeqPair *pairArray,
                     uint8_t *seqBufRef,
                     uint8_t *seqBufQer,
                     int32_t numPairs,
                     uint16_t numThreads,
                     int32_t w) override;

    template <bool CPG>
    void smithWatermanBatchWrapper16(SeqPair *pairArray,
                                     uint8_t *seqBufRef,
                                     uint8_t *seqBufQer,
                                     int32_t numPairs,
                                     uint16_t numThreads,
                                     int32_t w);

    template <bool CPG, bool SHARE_OE>
    BSW_KERNEL_ALIGN
    void smithWaterman128_16(uint16_t seq1SoA[],
                             uint16_t seq2SoA[],
                             uint16_t nrow,
                             uint16_t ncol,
                             SeqPair *p,
                             uint16_t h0[],
                             uint16_t tid,
                             int32_t numPairs,
                             int zdrop,
                             int32_t w,
                             uint16_t qlen[],
                             uint16_t myband[]);
    
#endif  // ARM/SSE2

#if !defined(__ARM_NEON) && !defined(__aarch64__) && !defined(APPLE_SILICON)
#if ((!__AVX512BW__) & (__AVX2__))
    // AVX256 is not updated for banding and separate ins/del in the inner loop.
    // 8 bit vector code section
    void getScores8(SeqPair *pairArray,
                    uint8_t *seqBufRef,
                    uint8_t *seqBufQer,
                    int32_t numPairs,
                    uint16_t numThreads,
                    int32_t w) override;

    template <bool CPG>
    void smithWatermanBatchWrapper8(SeqPair *pairArray,
                                   uint8_t *seqBufRef,
                                   uint8_t *seqBufQer,
                                   int32_t numPairs,
                                   uint16_t numThreads,
                                   int32_t w);

    template <bool CPG, bool SHARE_OE>
    BSW_KERNEL_ALIGN
    void smithWaterman256_8(uint8_t seq1SoA[],
                            uint8_t seq2SoA[],
                            int nrow,
                            int ncol,
                            SeqPair *p,
                            uint8_t h0[],
                            uint16_t tid,
                            int32_t numPairs,
                            int zdrop,
                            int32_t w,
                            uint8_t myband[]);
    // Same-row lane compaction: superblocks of K 32-lane groups in row lockstep; see
    // bandedSWA_compact256.inc and set_lane_compaction. At K = 1 it is the lean row without
    // compaction (getScores8's calls that do not compact); `counted` false keeps such a call out
    // of lane_compaction_counts.
    template <bool CPG, bool SHARE_OE>
    void smithWatermanBatchWrapper8Compact(SeqPair *pairArray,
                                           uint8_t *seqBufRef,
                                           uint8_t *seqBufQer,
                                           int32_t numPairs,
                                           int32_t w,
                                           int K,
                                           bool counted = true);
    // 16 bit vector code section
    void getScores16(SeqPair *pairArray,
                     uint8_t *seqBufRef,
                     uint8_t *seqBufQer,
                     int32_t numPairs,
                     uint16_t numThreads,
                     int32_t w) override;

    template <bool CPG>
    void smithWatermanBatchWrapper16(SeqPair *pairArray,
                                     uint8_t *seqBufRef,
                                     uint8_t *seqBufQer,
                                     int32_t numPairs,
                                     uint16_t numThreads,
                                     int32_t w);

    template <bool CPG, bool SHARE_OE>
    BSW_KERNEL_ALIGN
    void smithWaterman256_16(uint16_t seq1SoA[],
                             uint16_t seq2SoA[],
                             uint16_t nrow,
                             uint16_t ncol,
                             SeqPair *p,
                             uint16_t h0[],
                             uint16_t tid,
                             int32_t numPairs,
                             int zdrop,
                             int32_t w,
                             uint16_t qlen[],
                             uint16_t myband[]);
    // The 16-bit kernel's lane compaction: superblocks of K 16-lane groups in block lockstep,
    // R rows per block; see bandedSWA_compact16_256.inc and set_lane_compaction16.
    template <bool CPG, bool SHARE_OE, bool OVR>
    void smithWatermanBatchWrapper16Compact(SeqPair *pairArray,
                                            uint8_t *seqBufRef,
                                            uint8_t *seqBufQer,
                                            int32_t numPairs,
                                            int32_t w,
                                            int K,
                                            int R);
    
#endif  //avx2
#endif  // !ARM guard for AVX2

#if !defined(__ARM_NEON) && !defined(__aarch64__) && !defined(APPLE_SILICON)
#if __AVX512BW__
    // 8 bit vector code section
    void getScores8(SeqPair *pairArray,
                    uint8_t *seqBufRef,
                    uint8_t *seqBufQer,
                    int32_t numPairs,
                    uint16_t numThreads,
                    int32_t w) override;

    void smithWatermanBatchWrapper8(SeqPair *pairArray,
                                   uint8_t *seqBufRef,
                                   uint8_t *seqBufQer,
                                   int32_t numPairs,
                                   uint16_t numThreads,
                                   int32_t w);

    // The 8-bit kernel (smithWaterman512_8Impl, private) carries its H/E/F bytes either as the
    // unsigned score or as the score ^ 0x80 when every gap penalty byte fits an int8; this
    // wrapper and the compaction one below decide that once per call and seed H to match. See
    // the score-domain note above MAIN_CODE8_CORE in bandedSWA.cpp.
    // Same-row lane compaction: superblocks of K 64-lane groups in row lockstep; see
    // bandedSWA_compact512.inc and set_lane_compaction.
    void smithWatermanBatchWrapper8Compact(SeqPair *pairArray,
                                           uint8_t *seqBufRef,
                                           uint8_t *seqBufQer,
                                           int32_t numPairs,
                                           int32_t w,
                                           int K);

    // 16 bit vector code section
    void getScores16(SeqPair *pairArray,
                     uint8_t *seqBufRef,
                     uint8_t *seqBufQer,
                     int32_t numPairs,
                     uint16_t numThreads,
                     int32_t w) override;

    template <bool CPG>
    void smithWatermanBatchWrapper16(SeqPair *pairArray,
                                     uint8_t *seqBufRef,
                                     uint8_t *seqBufQer,
                                     int32_t numPairs,
                                     uint16_t numThreads,
                                     int32_t w);
    
    template <bool CPG, bool SHARE_OE>
    BSW_KERNEL_ALIGN
    void smithWaterman512_16(uint16_t seq1SoA[],
                             uint16_t seq2SoA[],
                             uint16_t nrow,
                             uint16_t ncol,
                             SeqPair *p,
                             uint16_t h0[],
                             uint16_t tid,
                             int32_t numPairs,
                             int zdrop,
                             int32_t w,
                             uint16_t qlen[],
                             uint16_t myband[]);
    // The 16-bit kernel's lane compaction: superblocks of K 32-lane groups in block lockstep,
    // R rows per block; see bandedSWA_compact16_512.inc and set_lane_compaction16.
    template <bool CPG, bool SHARE_OE, bool OVR>
    void smithWatermanBatchWrapper16Compact(SeqPair *pairArray,
                                            uint8_t *seqBufRef,
                                            uint8_t *seqBufQer,
                                            int32_t numPairs,
                                            int32_t w,
                                            int K,
                                            int R);
#endif  // __AVX512BW__
#endif  // !ARM guard for AVX512

    int64_t getTicks();
    
private:
    BswCompactCounts compact_counts_;   // see lane_compaction_counts
    BswScoreDomainCounts domain_counts_;   // see bsw8_score_domain_counts
#if __AVX512BW__
    // The AVX-512BW 8-bit extension in one score domain (SIGNED8: every H/E/F byte is the
    // score ^ 0x80; else the unsigned score). Private: each instantiation requires H to be
    // seeded in its domain, which only the public wrappers above guarantee, deciding the domain
    // once per call from the gap penalty bytes (bsw8_gap_bytes_fit_int8). See the score-domain
    // note above MAIN_CODE8_CORE in bandedSWA.cpp. CPG selects the CpG arm (set_meth_cpg; the
    // wrappers pass cpg_), as on every tier's kernel templates.
    template <bool SIGNED8, bool CPG>
    void smithWatermanBatchWrapper8Impl(SeqPair *pairArray,
                                        uint8_t *seqBufRef,
                                        uint8_t *seqBufQer,
                                        int32_t numPairs,
                                        uint16_t numThreads,
                                        int32_t w);
    template <bool SIGNED8, bool CPG, bool SHARE_OE>
    BSW_KERNEL_ALIGN
    void smithWaterman512_8Impl(uint8_t seq1SoA[],
                                uint8_t seq2SoA[],
                                int nrow,
                                int ncol,
                                SeqPair *p,
                                uint8_t h0[],
                                uint16_t tid,
                                int32_t numPairs,
                                int zdrop,
                                int32_t w,
                                uint8_t myband[]);
    template <bool SIGNED8, bool CPG, bool SHARE_OE>
    void smithWatermanBatchWrapper8CompactImpl(SeqPair *pairArray,
                                               uint8_t *seqBufRef,
                                               uint8_t *seqBufQer,
                                               int32_t numPairs,
                                               int32_t w,
                                               int K);
#endif
    int m;            // alphabet size of mat (its row stride): 5, or 7 under --meth-context cpg
    int end_bonus, zdrop;
    int o_del, o_ins, e_del, e_ins;
    const int8_t *mat;

    // Whether a deletion and an insertion open at one cost, o_del + e_del == o_ins + e_ins (bwa's
    // default -O 6 -E 1 does). The extension kernels and their lane-compaction drivers take it as
    // their SHARE_OE template argument, chosen once per call: every cell opens both gaps from the
    // same M as max(M - oe, 0), so under SHARE_OE the deletion reuses the insertion's value
    // instead of computing the identical one again. The extension costs need not match;
    // only the open-plus-extend sum is shared. Unequal sums run the general instantiation. The CpG
    // arm (CPG = true) always runs the general one, to keep its instantiation count down.
    bool bsw_share_oe() const { return o_del + e_del == o_ins + e_ins; }

    int8_t w_match;
    int8_t w_mismatch;
    int8_t w_open;
    int8_t w_extend;
    int8_t w_ambig;

    // Scoring-matrix-derived state. bsw_generic_matrix / bsw_freed_cell /
    // build_pmat16 / build_amat16 are pure functions of mat / w_match /
    // w_mismatch / w_ambig -- all set once in the constructor and never mutated
    // -- yet each vector kernel rebuilt them from scratch on every SIMD-batch
    // call. Compute them once at construction (bsw_build_mat_cache) and have the
    // kernels read these members; the per-call result is bit-identical since the
    // inputs are call-invariant. Filled in the ctor (before any kernel runs), so
    // safe against the concurrent kernels that share one instance by tid.
    //
    // Invariant (structural, not defensively guarded): every constructor must
    // call bsw_build_mat_cache() before the instance is used. Holds because this
    // class is `final` with a single constructor and deleted copy/move, so no
    // instance can reach a kernel with the cache unfilled. A future second ctor
    // MUST call bsw_build_mat_cache() too -- default member initializers are
    // deliberately omitted (a zeroed cache would not be a safe fallback: the
    // kernels would read all-zero pmat/amat LUT bytes and mis-score, not degrade
    // to the symmetric fast path).
    //
    // Alignment: bsw_pmat_bytes_ / bsw_amat_bytes_ are read with the *aligned*
    // _mm_load_si128 at every kernel site. The aligned(16) attribute makes each a
    // 16-aligned member and forces alignof(BandedPairWiseSW) >= 16, so the bytes
    // are 16-aligned for *any* allocation of the object (heap, stack, or embedded)
    // -- the aligned load is always valid, not merely for the current new-only
    // instantiation. bsw_pmat16_lut_ is a 64-byte value but is intentionally kept
    // aligned(16) and read with the *unaligned* _mm512_loadu_si512: aligning it to
    // 64 would force alignof(class)==64 (an over-aligned-new dependency) for a LUT
    // load that runs once per SIMD batch, not in the DP inner loop -- not worth it.
    bool         bsw_gen_mat_;              // bsw_generic_matrix(...) || bsw_force_generic_matrix()
    BswFreedCell bsw_fc_;
    // the 16-bit compaction drivers score a generic matrix inline when bsw_rf_.ok (else the
    // pre-pass); false when gen_mat is only forced (BWAMEM3_FORCE_GENMAT keeps the pre-pass)
    BswRowFree   bsw_rf_;
    int8_t       bsw_pmat_bytes_[16]  __attribute__((aligned(16)));  // build_pmat16 (aligned _mm_load_si128)
    int8_t       bsw_amat_bytes_[16]  __attribute__((aligned(16)));  // build_amat16 (aligned _mm_load_si128)
    int16_t      bsw_pmat16_lut_[32]  __attribute__((aligned(16)));  // build_pmat16_lut (AVX-512 16b, loadu)
    void         bsw_build_mat_cache();

    int8_t *F8_;
    int8_t *H8_, *H8__;

    int16_t *F16_;
    int16_t *H16_, *H16__;

    // Single 64-byte-aligned slab backing F8_/H8_/H8__/F16_/H16_/H16__
    // and the per-thread SBT pre-pass scratch (sbt8_/sbt16_). The eight
    // member pointers above/below are views into this slab; the destructor
    // frees only `dp_slab_`, and only when this object allocated it
    // (dp_slab_owned_; a borrowed slab belongs to the object that lent it).
    // sbt8_ / sbt16_ moved off the stack — the
    // 16-bit variant (MAX_SEQ_LEN16 * SIMD_WIDTH16 * 2 bytes) is multi-MB
    // and was a stack-overflow risk on small-stack threads.
    int8_t  *sbt8_;
    int16_t *sbt16_;
    void *dp_slab_;
    size_t dp_slab_bytes_;
    bool dp_slab_owned_;

    // The CpG arm (set_meth_cpg): when cpg_ is set the wrappers run the kernels'
    // CPG = true instantiations, which score the one gated cell
    // (row code cpg_ref_code_ x read cpg_read_ -> cpg_val_). Read-only during scoring.
    // Last in the class, so the non-cpg fields keep their offsets.
    bool cpg_ = false;
    int8_t cpg_ref_code_ = 0, cpg_read_ = 0, cpg_val_ = 0;

    int64_t sort1Ticks;
    int64_t setupTicks;
    int64_t swTicks;
    int64_t sort2Ticks;

    // Same-row lane compaction settings for getScores16 (NEON, AVX2, AVX-512BW). The
    // tier's default is BSW16_COMPACT_GROUPS_TIER; see set_lane_compaction16. Last in the
    // class, so every other field keeps its offset.
    int compact16_groups_ = BSW16_COMPACT_GROUPS_TIER;
    int compact16_rows_   = BSW16_COMPACT_ROWS_DEFAULT;
    BswCompactCounts compact16_counts_;   // see lane_compaction16_counts
public:
    void set_lane_compaction16(int groups, int rows) override {
        compact16_groups_ = groups <= 0 ? 0 : (groups > BSW_COMPACT_GROUPS_MAX ? BSW_COMPACT_GROUPS_MAX : groups);
        compact16_rows_   = rows < 1 ? 1 : rows;
    }
    BswCompactCounts lane_compaction16_counts() const override { return compact16_counts_; }
};


#define DP  4
#define DP1 5
#define DP2 6
#define DP3 7

#endif
