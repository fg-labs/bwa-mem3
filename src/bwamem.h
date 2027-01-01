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
         Heng Li <hli@jimmy.harvard.edu>
*****************************************************************************************/

#ifndef BWAMEM_HPP
#define BWAMEM_HPP

/* --adaptive-band start band; the chain-geometry retry expands per pair from here */
#define ADAPTIVE_BAND_START 20

#include "bwt.h"
#include "bntseq.h"
#include "bwa.h"
#include "kthread.h"
#include "compat_target.h"
#include "macro.h"
#include "bandedSWA.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>
#include <limits.h>
#include <stdint.h>   /* INT32_MAX -- seqbuf_grow_capacity() bound */
#include <math.h>
#include <vector>
#include "kstring.h"
#include "ksw.h"
#include "kvec.h"
#include "ksort.h"
#include "utils.h"
#include "macro.h"
#include "profiling.h"
#include "FMI_search.h"

#define MEM_MAPQ_COEF 30.0
#define MEM_MAPQ_MAX  60

/* Bounds on the --rescue-kmer / --rescue-band options (mem_opt_t::rescue_kmer,
 * ::rescue_band below). K is capped where a k-mer code stops fitting the uint32
 * the anchor index packs it into; beyond that every K would behave as K=16, so
 * the CLI rejects it rather than silently clamping. The band is capped well past
 * any insert-sized rescue window -- a wider band already covers the whole window,
 * so asking for one is a mistake worth naming -- and the cap also keeps the
 * `anchor_diagonal + read_length + band` arithmetic clear of int overflow. */
#define MEM_RESCUE_KMER_MAX 16
#define MEM_RESCUE_BAND_MAX 1000000
/* Largest --max-rescue-window (mem_opt_t.max_rescue_window is an int). */
#define MEM_MAX_RESCUE_WINDOW_MAX 2147483647
/* K used by bare `--rescue-kmer` and by --fast under --meth-context cpg (the
 * measured wall-time optimum against unpruned rescue); named so those sites and
 * the help text cannot drift apart. The band default is named for the same reason: mem_opt_init sets
 * it and matesw_kmer_narrow repeats it as a defensive fallback for a caller that
 * sets the field directly, and those two must not drift. */
#define MEM_RESCUE_KMER_DEFAULT 6
#define MEM_RESCUE_BAND_DEFAULT 50

/* Vote thresholds on the anchor scan (matesw_kmer_anchor in bwamem_pair.cpp).
 * Fixed constants rather than CLI knobs: they are chosen from a truth-based
 * sweep, and exposing them would ship combinations no sweep ever covered. The
 * #ifndef guards exist so a characterization build can override one from the
 * command line (-DMEM_RESCUE_MIN_VOTES=N) without editing this header.
 *
 * MIN_VOTES gates NARROWING: the winning diagonal must gather at least this many
 * k-mer votes before the rescue SW is banded to it.
 *
 * SKIP_MIN_VOTES / SKIP_FRAC gate SKIPPING the rescue SW outright
 * (opt->rescue_skip): skip when the best diagonal clears neither an absolute
 * floor nor a fraction of the distinct query k-mers the anchor index holds
 * (n_kmer, which is the read's full distinct count until the index stops
 * inserting at 768 codes). The fractional term only binds when n_kmer < ~30
 * (reads under ~36 bp at k=6).
 *
 * Note the skip floor is an absolute count while the vote budget is not: a
 * 150 bp read offers ~145 6-mers and a 75 bp read ~70, so the same 10 votes is
 * twice as harsh a test on short reads. Measured skip rates bear this out --
 * 14% on 150 bp simulated reads, 42% on 125 bp, 79% on 75 bp -- which is why
 * --rescue-skip is opt-in and is NOT part of --fast. */
#ifndef MEM_RESCUE_MIN_VOTES
#  define MEM_RESCUE_MIN_VOTES 3
#endif
#ifndef MEM_RESCUE_SKIP_MIN_VOTES
#  define MEM_RESCUE_SKIP_MIN_VOTES 10
#endif
#ifndef MEM_RESCUE_SKIP_FRAC
#  define MEM_RESCUE_SKIP_FRAC 0.33
#endif

#define MEM_F_PE        0x2
#define MEM_F_NOPAIRING 0x4
#define MEM_F_ALL       0x8
#define MEM_F_NO_MULTI  0x10
#define MEM_F_NO_RESCUE 0x20
#define MEM_F_REF_HDR   0x100
#define MEM_F_SOFTCLIP  0x200
#define MEM_F_SMARTPE   0x400

// Flags from later bwa releases (-5: 0.7.16, -q: 0.7.17, -u: 0.7.18)
#define MEM_F_PRIMARY5  0x800
#define MEM_F_KEEP_SUPP_MAPQ 0x1000
#define MEM_F_XB        0x2000
// --compat is NOT a flag bit: it selects one of several output-compatibility
// targets, which disagree with each other on the fields it shapes (bwa emits
// MQ:i and a default @HD; bwa-mem2 emits neither). See mem_opt_t::compat and
// src/compat_target.h.


/* D3 (--meth): bisulfite/TAPS SW scoring model, selected by --meth-scoring. All
 * three free the conversion cell (OT: ref-C x read-T; OB: ref-G x read-A); they
 * differ in to what value, and whether the mirror cell is freed too:
 *   COLLAPSED: conversion + mirror both freed to +a (C/T interchangeable,
 *              bwameth-compatible placement, -B 2). Opt-in.
 *   GENOMIC:   conversion freed to +a, mirror kept as a mismatch (variant-aware,
 *              -B 4, rank-1 batched-expressible). The em-seq/bisulfite default.
 *   NEUTRAL:   conversion freed to 0 (tolerated but not rewarded), mirror kept a
 *              mismatch (-B 4). For TAPS, whose conversions are sparse (~3% of C),
 *              a full-match reward over-credits spurious C->T alignments; scoring
 *              the conversion neutrally measured ~+0.25 pp placement over GENOMIC
 *              at every methylation load. Not rank-1 (the freed value is neither
 *              match nor mismatch), but the generalized kswv freed-cell blend
 *              scores the cell to its matrix value, so mate rescue is batched on
 *              the freed-capable tiers (NEON/AVX2/AVX512BW) exactly like
 *              GENOMIC/COLLAPSED, and falls back to scalar ksw_align2 on the
 *              freed-less x86 tiers (sse41/sse42/avx) as all three modes do. */
/* --md modes (mem_opt_t.md_mode): which MD:Z each mapped record carries, in SAM
 * and both BAM writers; XA/XB entries never carry MD, so it does not apply to
 * them. FULL (the default) lists every reference base the read differs from.
 * SHORT lists only the mismatches the scoring matrix penalises, the ones NM
 * counts, so under --meth it leaves out the conversions the matrix frees;
 * without --meth every mismatch is penalised and SHORT equals FULL. NONE writes
 * no MD. The values are bwa_gen_cigar4's `want_md` (0 none, 1 literal, 2 short),
 * so mem_reg2aln passes the mode straight through. NONE is 0, so an opt that
 * is not built by mem_opt_init must set md_mode itself. */
enum mem_md_mode { MEM_MD_NONE = 0, MEM_MD_FULL = 1, MEM_MD_SHORT = 2 };

/* --tie-break modes (mem_opt_t.tie_break_mode): what seeds the equal-score
 * tie-breaks (see mem_tie_break_id). INDEX, the default, is the read's input
 * position (mem_index_id); NAME is a hash of the read name. */
enum mem_tie_break_mode { MEM_TIE_BREAK_INDEX = 0, MEM_TIE_BREAK_NAME = 1 };

enum mem_meth_scoring { MEM_METH_SCORING_COLLAPSED = 0, MEM_METH_SCORING_GENOMIC = 1,
                        MEM_METH_SCORING_NEUTRAL = 2 };

/* How --meth MAPQ is computed (--meth-mapq; mem_opt_t.meth_mapq).
 *   SCORING:          MAPQ follows the --meth-scoring model.
 *   CONVERSION_BLIND: MAPQ is capped at an estimate of what the same scoring gives with the
 *                     mirror cell (read C x reference T on the C->T strand, read G x reference A
 *                     on the G->A strand) freed as a conversion, at the same penalties: the
 *                     alignments found are repriced on their genomic gap placement (see
 *                     mem_meth_blind_rescore). Under genomic scoring a
 *                     retained (methylated) C otherwise makes a short read look unique, so a MAPQ
 *                     filter selects methylated molecules and inflates CpG methylation. Placement,
 *                     CIGAR and the other tags stay the scoring model's. Resolved by
 *                     meth_opts_finalize: the em-seq default with genomic scoring, and only ever
 *                     left set under genomic. */
enum mem_meth_mapq { MEM_METH_MAPQ_SCORING = 0, MEM_METH_MAPQ_CONVERSION_BLIND = 1 };

/* --meth-seed-prune modes (mem_opt_t.meth_seed_prune). Shared here so the CLI
 * (fastmap.cpp) and the prune (bwamem.cpp) agree on the numeric values. */
enum mem_meth_seed_prune { MEM_METH_PRUNE_OFF = 0, MEM_METH_PRUNE_SPEC30 = 1,
                           MEM_METH_PRUNE_BASELINE = 2 };

/* Bismark tag selection under --meth (--meth-tags). XR:Z and XG:Z are two-byte
 * strand labels; XM:Z is a read-length methylation-call string and dominates the
 * BAM's aux payload, so it is the one worth being able to turn off. */
#define MEM_METH_TAG_XR   0x1
#define MEM_METH_TAG_XG   0x2
#define MEM_METH_TAG_XM   0x4
#define MEM_METH_TAGS_ALL (MEM_METH_TAG_XR | MEM_METH_TAG_XG | MEM_METH_TAG_XM)

/* Parse a --meth-tags spec into a MEM_METH_TAG_* bitmask.
 *
 * Grammar: `all` | `none` | a comma-separated list of tag names, either all
 * plain (an inclusion set: `XR,XG`) or all exclusions (subtracted from the full
 * set: `^XM`). An exclusion may be written `^XM` or `-XM`; the latter needs no
 * shell quoting. Mixing plain and excluded terms is rejected. Tag names are
 * case-insensitive. Returns 0 on success and writes *out; returns -1 on a
 * malformed spec and writes a human-readable reason to *err (a static string).
 * Exposed for unit testing. */
int mem_opt_parse_meth_tags(const char *spec, int *out, const char **err);

typedef enum {
    SEED_ORDER_OFF = 0,
    SEED_ORDER_GLOBAL_LONGEST,
    SEED_ORDER_LOCAL_LONGEST,
    SEED_ORDER_ABSORB_COUNT,
    SEED_ORDER_MOST_ABSORB
} seed_order_t;

typedef struct mem_opt_t {
    int a, b;               // match score and mismatch penalty
    int o_del, e_del;
    int o_ins, e_ins;
    int pen_unpaired;       // phred-scaled penalty for unpaired reads
    int pen_clip5,pen_clip3;// clipping penalty. This score is not deducted from the DP score.
    int w;                  // band width
    int zdrop;              // Z-dropoff

    uint64_t max_mem_intv;

    int T;                  // output score threshold; only affecting output
    int flag;               // see MEM_F_* macros
    int min_seed_len;       // minimum seed length
    int min_ext_len;        // seeds shorter than this are not extended (0 = off)
    int max_extend_chains;  // cap on chains extended per read: keep only the top-N by weight before banded-SW (0 = off). Opt-in speed lever; NOT byte-identical.
    int mate_concordant_window;  // --extend-mate-concordant: when max_extend_chains caps a PE read, also retain chains concordant with a mate chain within this many bp. 0 = off; -1 = auto (use the estimated proper-pair insert high bound); >0 = fixed window. Recovers the true pair's low-weight chain (mainly --meth). NOT byte-identical.
    int est_insert_high;         // runtime state (NOT a user option): upper proper-pair insert bound (pes[FR].high) estimated from data during the run, or from -I; 0 = not yet estimated. Read by the mate-concordant cap when mate_concordant_window == -1 (auto).
    float extend_tie_frac;       // --extend-tie-frac: extend a chain (ranked at/after extend_tie_floor) only if its weight >= this fraction of the best chain's weight. Complements max_extend_chains (the count cap) and also gates on its own when that cap is off. 0 = off (byte-identical); clamped to [0,1]. Trims non-competitive tail chains from banded-SW. NOT byte-identical when > 0.
    int extend_csub;             // --extend-csub: when the cap/gate drops chains, seed each primary region's competitor score (calibrated estimate from the heaviest dropped chain not shown, by extending it, to align to another part of the read, clamped < primary score) so MAPQ is not inflated by the pruning. 0 = off (byte-identical). Opt-in.
    int extend_tie_floor;        // --extend-tie-floor: always extend at least this many top-ranked chains regardless of extend_tie_frac. 0 = no unconditional floor (the fraction gate governs from rank 0 up; the best chain always survives). Only meaningful when extend_tie_frac > 0.
    seed_order_t seed_emit_order;  // --seed-order; SEED_ORDER_OFF = byte-identical
    int min_chain_weight;
    int max_chain_extend;
    float split_factor;     // split into a seed if MEM is longer than min_seed_len*split_factor
    int split_width;        // split into a seed if its occurence is smaller than this value
    int max_occ;            // skip a seed if its occurence is larger than this value
    int max_chain_gap;      // do not chain seed if it is max_chain_gap-bp away from the closest seed
    int n_threads;          // number of threads
    int64_t chunk_size;         // process chunk_size-bp sequences in a batch
    float mask_level;       // regard a hit as redundant if the overlap with another better hit is over mask_level times the min length of the two hits
    float drop_ratio;       // drop a chain if its seed coverage is below drop_ratio times the seed coverage of a better chain overlapping with the small chain
    float XA_drop_ratio;    // when counting hits for the XA tag, ignore alignments with score < XA_drop_ratio * max_score; only effective for the XA tag
    float mask_level_redun;
    float mapQ_coef_len;
    int mapQ_coef_fac;
    int max_ins;            // when estimating insert size distribution, skip pairs with insert longer than this value
    int max_matesw;         // perform maximally max_matesw rounds of mate-SW for each end
    int rescue_kmer;        // k-mer-anchored banded mate rescue: 0=off, else anchor k-mer length in [1,MEM_RESCUE_KMER_MAX] (opt-in, not byte-identical)
    int rescue_band;        // half-width (bp) of the band around the k-mer anchor diagonal, in [1,MEM_RESCUE_BAND_MAX]
    int rescue_skip;        // 1 = skip the mate-rescue SW outright when no k-mer anchor clears the vote floor; requires rescue_kmer (opt-in, not byte-identical)
    int max_rescue_window;  // --max-rescue-window: drop a mate-rescue job whose window, insert-size range plus mate length before clipping, is longer than this; 0 = no cap (opt-in, not byte-identical; rescue_window.h)
    int max_XA_hits, max_XA_hits_alt; // if there are max_hits or fewer, output them all
    int8_t mat[25];         // scoring matrix; mat[0] == 0 if unset
    /* D3 (--meth): per-hypothesis substitution matrices, built from `mat` by
     * mem_opt_fill_meth_mat() per opt->meth_scoring (target-major mat[ref*5+read],
     * ACGT order A,C,G,T,N). Each frees the conversion cell — mat_ot frees
     * mat[C][T]=mat[1*5+3] (top strand C→T), mat_ob frees mat[G][A]=mat[2*5+0]
     * (bottom strand G→A) — to a value that depends on the mode:
     *   GENOMIC: that cell alone is freed, to a MATCH (+a); the mirror
     *     (mat[T][C], mat[A][G]) STAYS at −b so genuine variants score as
     *     mismatches → one freed cell at +a ⇒ the SIMD rank-1 fast path.
     *     Variant-aware: real variants still count toward NM.
     *   NEUTRAL: that cell alone is freed, to 0 (tolerated, not rewarded); the
     *     mirror STAYS at −b. One freed cell, but NOT rank-1 (the value is
     *     neither match nor mismatch) → bandedSWA's general path; the kswv
     *     freed-cell blend expresses it directly. Variant-aware: real variants
     *     still count toward NM.
     *   COLLAPSED: the mirror cell is ALSO freed (two cells, both to +a) so C/T
     *     and G/A are interchangeable → reproduces bwameth; uses bandedSWA's
     *     general path.
     * Outside --meth these are unused; selection is by mem_chain_t.meth_hypothesis
     * (1 = OT, 0 = OB) via mem_opt_meth_mat(). */
    int8_t mat_ot[25];      // OT (C→T) meth matrix; valid only under --meth
    int8_t mat_ob[25];      // OB (G→A) meth matrix; valid only under --meth
    int8_t mat7_ot[49];     // 7x7 OT/OB matrices over the --meth-context cpg
    int8_t mat7_ob[49];     // alphabet (meth_model.h); conversion freed at CpG only
    int    bam_mode;        // 1 = emit BAM instead of SAM text (--bam). Orthogonal
                            // to meth_mode: --meth picks alignment semantics, --bam
                            // picks the container, on every mode alike.
    int    bam_level;       // 0..9, BGZF deflate level (0 = uncompressed)
    int    bam_threads;     // BGZF deflate threads for --bam output (--bam-threads).
                            // -1 = unset -> auto (bam_threads_resolve, by level and -t);
                            // 0 = serial on the writer thread; N = that many.
    int    meth_mode;       // 1 = bisulfite mode (--meth)
    int    meth_scoring;    // bisulfite matrix mode (--meth-scoring):
                            // MEM_METH_SCORING_{COLLAPSED,GENOMIC,NEUTRAL}
    int    meth_mapq;       // --meth-mapq: a mem_meth_mapq value (resolved by meth_opts_finalize)
    int    meth_mapq_max_len; // --meth-mapq-max-len: conversion-blind caps only reads (pairs: an end)
                              // this long or shorter; 0 = every length
    int    meth_seed_prune; // --meth-seed-prune: prune 3-letter over-seeding before
                            // SA resolution. 0 = off, 1 = spec30 (per-read two-regime),
                            // 2 = baseline (len<25 & hits>1). mem_opt_init sets 0, but
                            // the CLI defaults it to spec30 under --meth (bwa-mem3-native
                            // feature, no upstream reference to preserve); --meth-seed-prune
                            // =off|baseline (or env BWAMEM3_METH_SEED_PRUNE) overrides.
                            // ~30% faster --meth at ~0 truth accuracy cost; NOT byte-identical.
                            // With a .alt, see meth_prune_alt below.
    /* The seed prune's ALT realign (worker_meth_alt_realign in bwamem.cpp): one
     * byte per contig of the --meth original reference, nonzero for a contig the
     * index's .alt lists, or NULL when it lists none (the default, and every
     * non---meth run). A snapshot rather than bntseq's is_alt because -j clears
     * that, and the prune loses the primary-assembly hit of a read from an ALT
     * copy whether or not ALT contigs are treated as such afterwards. Owned by
     * the caller (main_mem or pestat, via mem_meth_prune_alt_marks); mem_opt_t
     * only points at it. */
    const uint8_t *meth_prune_alt;
    int    meth_chem;       // methylation chemistry (--meth=emseq|taps|5base): meth_chem_t.
                            // Selects the XM:Z call polarity and the defaults that
                            // follow from conversion density (--meth-scoring, the
                            // rescue-prune mode); seeding, the converted index and
                            // each mode's scoring matrix are shared, because every
                            // chemistry produces the same C->T / G->A base change
                            // as far as the aligner can see. 5base is TAPS.
    int    meth_tags;       // bitmask of Bismark tags to emit (--meth-tags):
                            // MEM_METH_TAG_{XR,XG,XM}. Tags not selected are
                            // neither computed nor emitted -- clearing XM skips
                            // the per-read meth_build_xm() pass entirely.
    char   meth_set_as_failed;// 'f', 'r', or 0 — flag reads on that strand 0x200
    int    meth_chimera_qc; // 1 to enable bwameth.py-style longest-M <44% chimera heuristic (default off; not in Bismark)
    int    meth_context;    // --meth-context: where a conversion is free, a meth_ctx_t
                            // value (meth_opts.h): METH_CTX_ALL (default; every C) or
                            // METH_CTX_CPG (only at a CpG).
    /* Derive the proper-pair FLAG bit (0x2) from the alignment actually EMITTED
     * (a[which]) instead of the top-scoring region (a[0]). Opt-in; 0 = match
     * bwa and bwa-mem2, which both use a[0] unconditionally.
     *
     * fg-labs/bwa-mem3#17 made a[which] the default, reasoning that deriving the
     * bit from a[0] lets it describe a placement no emitted record carries. That
     * reasoning stands, which is why the behavior is still reachable -- but 0x2
     * is aligner-defined ("properly aligned according to the aligner"), so it is
     * a choice rather than a correction, and as a default it made bwa-mem3
     * differ from BOTH upstreams at once (fg-labs/bwa-mem3#362).
     *
     * Inert without a `.alt` sidecar: a[which] != a[0] requires n_pri < a.n (the
     * read has ALT hits), and is_alt is never set without one.
     *
     * Deliberately NOT a compat_target_t field: both upstreams derive FLAG 0x2
     * from a[0], so the default matches both and no target needs a say in it.
     * --compat and this option are instead mutually exclusive (see main_mem). */
    int    proper_pair_from_emitted;
    /* --tie-break: a mem_tie_break_mode value. MEM_TIE_BREAK_INDEX (default)
     * matches bwa and bwa-mem2, except on -p input that mixes pairs and single
     * reads (mem_ids_by_template); MEM_TIE_BREAK_NAME seeds the equal-score
     * tie-breaks from the read name so they do not depend on where the read
     * sits in the input, which neither upstream can express, so --compat
     * refuses it. */
    int    tie_break_mode;
    /* --alt-project: the ALT -> primary liftover table (alt_lift.h), or NULL
     * (default, byte-identical). When set, each ALT alignment region is lifted
     * onto the primary assembly before primary marking and pairing, so ALT
     * haplotypes can decide where a read is placed; see mem_alt_project. */
    const struct alt_lift_t *alt_lift;
    int    alt_project_min_gap; /* required score advantage in -A units; 0 disables */
    int    alt_project_pair_gap; /* experimental: apply gap to paired confidence, not projection */
    /* --alt-project primary: drop every region still on an ALT contig right after
     * projection (mem_alt_drop_unlifted), so no record, mate, SA or XA names one;
     * a read left with no usable hit is written unmapped with OA:Z. 0 = keep-alt. */
    int    alt_project_primary;
    int    md_mode;         // --md: a mem_md_mode value (MEM_MD_FULL default)
    int    supp_rep_hard_cap; // supp alnregs whose chain's seeds share >=this many genome hits are forced to MAPQ=0; 0 disables
    int    smem_dedup;        // 1 = dedup fully-identical SMEMs before SA expansion (--smem-dedup); 0 = off (default, byte-identical to baseline)
    int    alnreg_sort_fast;  // 1 = strict-total-order comparator + pdqsort at the mem_sort_dedup_patch sort sites (set by --fast); 0 = bwa-mem2's re-only comparator + ks_introsort (default, bwa-mem2-compatible)
    int    skip_contained_ext; // 1 (default, --compat included) = skip banded-SW extension of the seeds the post-extension containment purge (Pass 3) discards; 0 = the reference extension path (--keep-contained-ext). Default: the staged extension (ext_staged_mode in bwamem.cpp) holds back seeds on an earlier seed's diagonal (on a read longer than BWA3_EXT_WIDE_MINLEN, 151, every seed but its chain's first); Pass 3 purges most of them unextended, and once it is about to keep one, that read's remaining held-back seeds are extended (on aarch64, for a read longer than BWA3_EXT_WIDE_MINLEN, in up to BWA3_EXT_WAVES = 3 batches, each but the last extending only the seed it paused on); byte-identical to the reference path whatever the scoring. Under BWA3_EXT_STAGED=0 the two-wave deferral runs instead; its proof needs a non-negative -A (mem_skip_contained_ext_sound), and the driver runs the reference path outside that envelope whatever this says. It changes only which seeds are extended, never the output, so it is on by default; --skip-contained-ext is the deprecated (accepted, no-op) spelling of the default.
    int    band_start;       // >0 = adaptive chain-geometry banding active (start band; set to ADAPTIVE_BAND_START by --adaptive-band); 0 = off (byte-identical). Long-read speed lever; no-op on the 8-bit short-read tier.
    int    band_cert;        // 1 = sound (byte-identical) adaptive band via per-pair tie-break certificate (default); 0 = off, set by --fast/--adaptive-band (which use the aggressive band_start heuristic instead). Skips the wide DP on provably-narrow pairs with bit-for-bit-identical output.
    /* --compat: the selected output-compatibility target. Non-NULL on any
     * mem_opt_t from mem_opt_init(), which sets it to &COMPAT_TARGET_OFF
     * (bwa-mem3's native output), so consumers can dereference it
     * unconditionally. (main_mem's `opt0` "was this set explicitly" sentinel is
     * memset to zero and is NOT such a struct; only its scalars are ever read.)
     * Points into the static table in compat_target.cpp -- not owned, never
     * freed, so the shallow struct copy in the MEM_F_SMARTPE path is correct.
     * Reproduces the target's output: tag and header shaping, the target's own
     * alignment on the two records where bwa and bwa-mem2 disagree, and the
     * upstreams' tie-break ids on -p input that mixes pairs and single reads
     * (see compat_target.h). */
    const compat_target_t *compat;
    /* The read-group ID every record carries as RG:Z, NUL-terminated; empty
     * (the mem_opt_init() default) writes no RG:Z. Set from an -R line by
     * mem_opt_set_rg. Held by value, so each copy of the options (the
     * per-batch copy under -p included) carries its own read group; the
     * record writers read only this. */
    char rg_id[BWA_RG_ID_SIZE];
    /* What a message about this input starts with: "<manifest>:<line>: " for a
     * --fastq-list row, "" (the mem_opt_init() default) for positional input.
     * Never freed. Here because the options are what reaches the pairing and
     * record-writing code on the worker threads; messages only. */
    const char *source;
} mem_opt_t;

/* Whether the conversion-blind MAPQ cap applies. meth_opts_finalize leaves CONVERSION_BLIND set
 * only for em-seq with genomic scoring: it resolves collapsed to SCORING (collapsed already frees
 * the mirror cell) and refuses TAPS/5-base and neutral. */
static inline int meth_mapq_conversion_blind(const mem_opt_t *opt)
{
    return opt->meth_mode && opt->meth_mapq == MEM_METH_MAPQ_CONVERSION_BLIND;
}

/* Whether --meth-mapq-max-len lets the conversion-blind cap apply to a read of length l (for a
 * pair, the shorter end's): the bias it removes is a short-read one. */
static inline int meth_mapq_blind_len(const mem_opt_t *opt, int l)
{
    return opt->meth_mapq_max_len <= 0 || l <= opt->meth_mapq_max_len;
}

struct mem_alnreg_t;
class RescueBandBatch;   // rescue_band.h
// * Chaining *
typedef struct abc {
    abc() {
        rbeg = qbeg = len = score = aln = 0;
        n_hits = 1;
    }
    int64_t rbeg;
    int32_t qbeg;
    int32_t len;
    int32_t score;
    int aln;
    int32_t n_hits;  // SMEM SA occurrence count this seed came from; 1 = unique
} mem_seed_t; // unaligned memory

/* Width of mem_chain_t::w, and the largest value that field can hold.
 *
 * These exist so the bitfield and mem_chain_weight()'s saturating clamp cannot
 * drift apart. They used to disagree: the clamp saturated at (1<<30)-1 while
 * the field was 27 bits, so a weight in [2^27, 2^30) wrapped modulo 2^27 on
 * store and a very heavy chain could come back with a tiny w -- dropped by the
 * `c->w < opt->min_chain_weight` gate, or losing a `drop_ratio` shadowing
 * comparison it should have won (fg-labs/bwa-mem3#309).
 *
 * Unreachable on real data, and the fix is byte-identical because of it: chain
 * weight accumulates non-overlapping seed spans and takes min(query, ref)
 * coverage, so it is bounded by the query length and saturating needs a single
 * ~134 Mbp read. The point is that the two constants now have one definition,
 * not that the old arithmetic ever fired. */
#define MEM_CHAIN_W_BITS 27
#define MEM_CHAIN_W_MAX  ((1u << MEM_CHAIN_W_BITS) - 1u)

typedef struct {
    int32_t seqid, cseed;
    /* n: the seed count. m: after chain_pool_drain (chain_seed_pool.h), only who
     * owns `seeds` -- SEEDS_PER_CHAIN for the per-thread seed window,
     * SEEDS_PER_CHAIN + 1 for a heap array, which the free sites test; it is not
     * a capacity, and n may exceed it. */
    int32_t n, m, first, rid;
    /* meth_hypothesis lives in this bitfield word — NOT as a trailing byte — so
     * sizeof(mem_chain_t) is unchanged from upstream bwa-mem2 (48 B). This struct
     * is the klib kbtree key type (KBTREE_INIT(chn, mem_chain_t, chain_cmp) in
     * bwamem.cpp), and kbtree derives its B-tree node fan-out from sizeof(key_t)
     * (ext .../kbtree.h: b->t = ((size-4-sizeof(void*))/(sizeof(void*)+sizeof(key_t))+1)>>1).
     * Growing the struct changes the tree shape, which changes WHICH chain kb_getp
     * returns as the merge neighbour when two chains tie on chain_cmp (== .pos),
     * which regroups seeds into different chains and silently moves default output.
     * Adding it as a trailing `int8_t` (padded to +8 B) did exactly that — it moved
     * non-meth output away from bwa-mem2 (see the static_assert in bwamem.cpp).
     * Values: 1 = OT (C→T, odd "f" seed contig), 0 = OB (G→A, even "r" seed
     * contig), -1 = not a meth chain (non-meth runs leave this at -1). A signed
     * 2-bit field represents {-2,-1,0,1}, covering all three values.
     *
     * For directional libraries (the --meth contract) each read is projected under
     * a SINGLE hypothesis (R1→OT, R2→OB), so all of a read's seeds carry the same
     * label and no cross-hypothesis merge can occur; test_and_merge is therefore
     * NOT hypothesis-guarded. NOTE (--meth directional invariant): if non-
     * directional / dual-hypothesis-per-read support is ever added, test_and_merge
     * MUST gain a hypothesis guard (it is currently safe only because each read is
     * single-hypothesis). */
    uint32_t w:MEM_CHAIN_W_BITS, kept:2, is_alt:1;   /* unsigned: w/kept/is_alt are 0..N flags (kept reaches 3) */
    int32_t  meth_hypothesis:2;        /* signed: needs -1; packs into the same 4-byte word (static_assert below) */
    float frac_rep;
    int64_t pos;
    /* While mem_chain_seeds chains a read, a chain's seeds live in the per-thread
     * seed pool as a list linked by index (`link`: the pool indices of its first
     * and last seed), so a merge appends without allocating, and `seeds` is not
     * valid yet. When the read's chains are drained, each chain's seeds are
     * copied, contiguous and in merge order, into the seed window (or a heap
     * array of its own once the window is full) and `seeds` points at them;
     * every reader after that sees only `seeds`. Same size as the pointer, so
     * sizeof stays 48 (static_assert below and in bwamem.cpp). */
    union {
        mem_seed_t *seeds;
        struct { int32_t head, tail; } link;
    };
} mem_chain_t;
static_assert(sizeof(((mem_chain_t *) 0)->link) <= sizeof(mem_seed_t *),
              "mem_chain_t::link must fit in the seeds pointer it shares storage with");

/* --extend-csub: one chain the cap/gate dropped before extension: its weight, the query span
 * [qb, qe) and reference span [rb, re) of its seeds (in the chain's own coordinates), and its
 * meth_hypothesis. mem_capped_list may widen [qb, qe). */
typedef struct { int32_t w, qb, qe, meth_hypothesis; int64_t rb, re; } mem_dropped_t;
typedef struct { size_t n, m; mem_dropped_t *a; } mem_dropped_v;

/* What the SAM stage needs of a dropped chain: its weight and the query span its alignment
 * would have, or qe == 0 when that was not measured. A read's list (mem_capped_list) is a
 * malloc'd array ended by an entry with w == 0; NULL when nothing was dropped or the feature
 * is off. */
typedef struct { int32_t w, qb, qe; } mem_capped_t;

typedef struct { size_t n, m, cc; mem_chain_t *a; mem_dropped_v dropped; } mem_chain_v;

/* Width of mem_alnreg_t::alt_bw: the largest band floor a lifted region can
 * carry is (1 << MEM_ALT_BW_BITS) - 2 (MEM_ALT_BW_MAX), so a hit whose ALT
 * indels need a wider band stays on the ALT whatever -w is. */
#define MEM_ALT_BW_BITS 10
#define MEM_ALT_BW_MAX ((1 << MEM_ALT_BW_BITS) - 2)

/* Width of mem_alnreg_t::n_comp (signed) and the value it saturates at. */
#define MEM_N_COMP_BITS 16
#define MEM_N_COMP_MAX ((1 << (MEM_N_COMP_BITS - 1)) - 1)

typedef struct mem_alnreg_t {
    // mem_alnreg_t() {c=NULL;}
    int64_t rb, re; // [rb,re): reference sequence in the alignment
    int qb, qe;     // [qb,qe): query sequence in the alignment
    int rid;        // reference seq ID
    /* Scratch for mem_sort_dedup_patch, perf-only: 0 = unranked, r > 0 = this
     * record sat at position r-1 of the previous dedup call's post-window
     * (reference-end ordered) array. The next dedup-only call starts its `re`
     * sort from that order; the value is never trusted for correctness (a
     * stale or duplicate rank only costs time). Fills the four bytes after `rid`
     * that the 8-byte fields would otherwise leave as padding, so it costs the
     * record nothing (static_assert below). Fresh records are zero-initialised on every alignment-creation
     * path (calloc at extension, memset in mate rescue), so a new record reads
     * as unranked; the --dedup-reads memo copy instead carries the
     * representative's rank, which the sort validates rather than trusts. */
    int32_t dedup_re_rank;
    int score;      // best local SW score
    int truesc;     // actual score corresponding to the aligned region; possibly smaller than $score
    int sub;        // 2nd best SW score
    int alt_sc;
    int csub;       // SW score of a tandem hit
    int sub_n;      // approximate number of suboptimal hits
    int w;          // actual band width used in extension
    int seedcov;    // length of seeds fully inside the region; read only by the legacy MAPQ (-Q <= 0).
                    // Extension paths recount it only under mem_want_seedcov (else it stays 0);
                    // mate rescue sets it directly
    /* `c` and the secondary pair never live at the same time, so they share
     * 8 bytes.
     * c: back-pointer to the originating chain, set at alnreg creation and read
     * only by the seedcov walks inside extension (mem_chain2aln_across_reads_V2).
     * mem_kernel2_core NULLs it at exit, before anything else reads the region,
     * and the chain is freed then. NULL is all-zero bytes, so secondary and
     * secondary_all leave extension as 0, the value calloc gave them, as when
     * they had storage of their own. Nothing reads or writes either during
     * extension: mem_mark_primary_se sets both, later.
     * secondary: index of the parent hit shadowing the current hit; <0 if primary.
     * Mate rescue memsets its new records, so they start at 0 like the rest.
     * (The primary-marking tie-break hash is not stored at all:
     * mem_mark_primary_se derives it where it sorts.) */
    union {
        mem_chain_t *c;
        struct {
            int secondary;
            int secondary_all;
        };
    };
    /* Extension consumes seedlen0 before projection; successful lifts reuse
     * the word for their source contig, discriminated by alt_bw != 0. */
    union { int seedlen0; int alt_source_rid; };
    int chain_n_hits; // max SMEM SA-occurrence count across this chain's seeds (1 = no repetitive seed)
    /* n_comp: number of sub-alignments patched together in dedup, counted as
     * 2k - 1 for k pieces (mem_alnreg_add_comp). Nothing reads it but the
     * --dedup-reads verify compare, so it is a count only; it saturates at
     * MEM_N_COMP_MAX instead of wrapping. The two --meth hypotheses (-1/0/1)
     * ride in the same word as signed 2-bit fields, so they no longer cost a
     * word of their own, and so does alt_bw (below). */
    signed int n_comp:MEM_N_COMP_BITS, is_alt:2;
    /* D3 (--meth, PR-3): bisulfite hypothesis (1=OT, 0=OB, -1=non-meth),
     * propagated from the originating chain so PR-4's asymmetric extension and
     * the output (XG strand) layers can select the right matrix/strand. */
    signed int meth_hypothesis:2;
    /* D3 (--meth, fix): STRAND-ADJUSTED extension hypothesis = meth_hypothesis
     * XOR is_rev. bwa-mem extends reverse-strand seeds against the reverse-
     * complemented reference window, so a conversion that the OT matrix frees
     * (ref-C x read-T) presents as the OB-freed cell (ref-G x read-A) there, and
     * vice-versa. Extension/regen MUST select the matrix from THIS field, not the
     * raw hypothesis, or reverse-strand reads (the bulk of PE) get the wrong
     * matrix, their real conversions are scored as mismatches, and the 5' end
     * soft-clips. Set at alnreg creation from the seed strand; -1 = non-meth.
     * (Output XG/XM still use the raw meth_hypothesis — the genome strand.) */
    signed int meth_strand_hyp:2;
    /* --alt-project: 0 for a region that was not lifted; for a region
     * mem_alt_project lifted off an ALT contig, 1 + the band floor that
     * mem_reg2aln passes on to its alignment to the primary reference (the widest
     * diagonal excursion of the ALT's indels inside the lifted interval).
     * mem_alt_project lifts a region only when the band bwa_gen_cigar4 will use
     * for it (bwa_gen_cigar_band, which caps the band by read length) is at least
     * that floor, and only when the floor is at most MEM_ALT_BW_MAX, the largest
     * value this field can carry. Written only by mem_alt_project and read only
     * when opt->alt_lift is set, so it is 0 on every region of a default run. */
    unsigned int alt_bw:MEM_ALT_BW_BITS;
    float frac_rep;
} mem_alnreg_t;
#ifdef __cplusplus
static_assert(sizeof(mem_alnreg_t) == 88,
              "mem_alnreg_t must stay 88 bytes: it is held for every region of every read in a "
              "batch, and the dedup sorts that gather it are bound by its size");
static_assert(sizeof(((mem_alnreg_t *) 0)->c) == 2 * sizeof(int),
              "mem_alnreg_t::c must exactly cover secondary and secondary_all, so NULLing it "
              "leaves both at 0");
#endif

/* The dedup join: p absorbs q, so p's count grows by q's count plus one. Both
 * counts are in [1, MEM_N_COMP_MAX], so the sum fits an int; the store
 * saturates at MEM_N_COMP_MAX, since a value past the bit-field's width would
 * otherwise be truncated (implementation-defined for a signed bit-field, a
 * wrap to negative on the compilers that build this) and the count would stop
 * being one. */
static inline void mem_alnreg_add_comp(mem_alnreg_t *p, const mem_alnreg_t *q)
{
    const int n = p->n_comp + q->n_comp + 1;
    p->n_comp = n > MEM_N_COMP_MAX ? MEM_N_COMP_MAX : n;
}

/* Dedup's by-score order: score descending, then rb, then qb. The one
 * definition of that key: bwamem.cpp's alnreg_slt (the by-score dedup sorts) is
 * this predicate, and mem_alt_project (alt_lift.cpp) refines it, so its output
 * stays in the order the next dedup-only sort starts from. */
static inline int mem_alnreg_score_lt(const mem_alnreg_t *a, const mem_alnreg_t *b)
{
    return a->score > b->score || (a->score == b->score && (a->rb < b->rb || (a->rb == b->rb && a->qb < b->qb)));
}

/* Whether the query intervals [qb1, qe1) and [qb2, qe2) overlap significantly:
 * they share at least mask_level of the shorter one. */
static inline bool mem_qspan_overlap(int qb1, int qe1, int qb2, int qe2, float mask_level)
{
    const int b_max = qb1 > qb2 ? qb1 : qb2;
    const int e_min = qe1 < qe2 ? qe1 : qe2;
    if (e_min <= b_max) return false;
    const int l1 = qe1 - qb1, l2 = qe2 - qb2;
    const int min_l = l1 < l2 ? l1 : l2;
    return e_min - b_max >= min_l * mask_level;
}

/* mem_qspan_overlap of two regions. Shared by primary marking
 * (mem_mark_primary_se_core), the ALT drop's OA sub (mem_alt_drop_unlifted) and
 * the seed prune's ALT realign trigger (mem_meth_alt_live), so the trigger keeps
 * the rule primary marking uses. (cal_sub in bwamem_pair.cpp and the chain
 * filters still spell the same test out on their own operands.) */
static inline bool mem_alnreg_qoverlap(const mem_alnreg_t *a, const mem_alnreg_t *b, float mask_level)
{
    return mem_qspan_overlap(a->qb, a->qe, b->qb, b->qe, mask_level);
}

/* One read's regions, and the chains the cap/gate dropped before extension, which --extend-csub
 * charges to them at the SAM stage (mem_seed_capped_sub). Owns both (malloc'd; mem_alnreg_v_free),
 * except in the --meth-mapq shadow copies, which own neither: a is a scratch vector's buffer and
 * capped is borrowed from the read they shadow. */
typedef struct { size_t n, m; mem_alnreg_t *a; mem_capped_t *capped; } mem_alnreg_v;

static inline void mem_alnreg_v_free(mem_alnreg_v *v)
{
    free(v->a);
    free(v->capped);
    v->n = v->m = 0;
    v->a = NULL;
    v->capped = NULL;
}

/* Lazy rescue score2. A mate-rescue region whose banded pass 0 left score2 pending
 * (RB_SCORE2_PENDING) stores csub = MEM_CSUB_PENDING(regid): <= -2, which no computed csub is
 * (those are -1 or a score). Every csub read that can see such a region goes through mem_csub()
 * (or mem_max_sub(), which reads it only where sub is below the score), which passes a pending value to mem_csub_note. Once the chunk's emit has begun
 * (mem_pe_lazy_post_begin), that returns the score2, computed on the spot from the staged rescue
 * job; otherwise (BWA3_RESCUE_LAZY_INLINE=0, the fallback) it notes the read and returns -1, and
 * the paired-end emit (mem_sam_pe_batch_post) then redoes the pair once the noted score2 values
 * are computed (mem_pe_lazy_flush).
 *
 * Other than the lazy code's own pending checks (mem_pe_has_pending, mem_pe_lazy_flush), the raw
 * csub reads left cannot see a pending value, each for its own reason, which a change to
 * when lazy score2 runs must keep: the dedup patch merges (sort_dedup_patch_impl, `p->csub =
 * max(...)`) run only with bns, and the rescue dedups pass none; the read memo's field compare
 * (read_memo_alnreg_field_diff) runs before mate rescue; the --meth conversion-blind readers
 * (mem_meth_blind_se_caps, mem_meth_blind_reprice) and the --alt-project trace (alt_lift.cpp) run
 * only where mem_pe_lazy_on keeps lazy score2 off. */
#define MEM_CSUB_PENDING(regid) (-2 - (int)(regid))
static inline int mem_csub_regid(int csub) { return -2 - csub; }
int mem_csub_note(int csub);
/* > 0 while a reader whose result ignores csub runs (mem_gen_alt's XA hits without -u, whose XB
 * entries print a MAPQ that reads csub, and its secondary hits under -u, whose MAPQ is 0; and
 * mem_reg2sam's conversion of a secondary, printed with MAPQ 0 and no XS): a pending csub read
 * there is not noted or computed, and reads as -1, or as its score2 if an inline read already
 * computed it. */
extern thread_local int g_mem_csub_quiet;
/* Holds g_mem_csub_quiet up for its scope (when on), so no exit from a quiet reader leaves it set. */
struct mem_csub_quiet_scope {
    const bool on;
    explicit mem_csub_quiet_scope(bool q = true) : on(q) { if (on) g_mem_csub_quiet++; }
    ~mem_csub_quiet_scope() { if (on) g_mem_csub_quiet--; }
    mem_csub_quiet_scope(const mem_csub_quiet_scope &) = delete;
    mem_csub_quiet_scope &operator=(const mem_csub_quiet_scope &) = delete;
};
static inline int mem_csub(const mem_alnreg_t *a)
{
    const int c = a->csub;
    if (c <= -2) return mem_csub_note(c);
    return c;
}
/* max(sub, csub). A pending score2 never exceeds the region's own score (it is a row maximum of the
 * alignment whose maximum is score), so with sub >= score the answer is sub without computing it. */
static inline int mem_max_sub(const mem_alnreg_t *a)
{
    if (a->csub <= -2 && a->sub >= a->score) return a->sub;
    const int c = mem_csub(a);
    return a->sub > c ? a->sub : c;
}
/* One slot per read in a batch (worker_t::regs), so every byte here is paid per
 * read in every mode: keep it at 32 bytes. Per-mode extras (the --alt-project
 * primary OA:Z candidate, say) go in a side array allocated only in that mode. */
#ifdef __cplusplus
static_assert(sizeof(mem_alnreg_v) == 32, "mem_alnreg_v is per-read in every mode; keep it 32 bytes");
#endif
typedef struct {
    int low, high;   // lower and upper bounds within which a read pair is considered to be properly paired
    int failed;      // non-zero if the orientation is not supported by sufficient data
    double avg, std; // mean and stddev of the insert size distribution
} mem_pestat_t;

typedef struct { // This struct is only used for the convenience of API.
    int64_t pos;     // forward strand 5'-end mapping position
    int rid;         // reference sequence index in bntseq_t; <0 for unmapped
    int flag;        // extra flag
    uint32_t is_rev:1, is_alt:1, mapq:8, NM:22; // is_rev: whether on the reverse strand; mapq: mapping quality; NM: edit distance
    int n_cigar;     // number of CIGAR operations
    uint32_t *cigar; // CIGAR in the BAM encoding: opLen<<4|op; op to integer mapping: MIDSH=>01234
    char *XA;        // alternative mappings
    int HN;          // total # of hits clustered with this primary under XA_drop_ratio; -1 when not computed (e.g., MEM_F_ALL)

    int score, sub, alt_sc;
    int alt_source_rid_plus1; /* zero unless this record was lifted */
    /* --alt-project primary: the OA:Z value (without the tag) for an unmapped
     * record whose read had only unlifted ALT hits, or NULL. Owned by the caller. */
    char *OA;
    /* D3 (--meth, PR-5): bisulfite hypothesis (1=OT, 0=OB, -1=non-meth),
     * copied from the source mem_alnreg_t in mem_reg2aln. The output layer
     * (meth_mem_aln_to_bam) sources the XG strand tag and the XM source
     * strand from THIS, not from the (now retired) f/r contig direction. */
    int8_t meth_hypothesis;
    /* --meth-mapq conversion-blind: the MAPQ the cap replaced, plus one (YQ:i); 0 when the cap
     * did not lower this record's MAPQ. In what was tail padding. */
    uint8_t yq1;
} mem_aln_t;

typedef struct
{
    SeqPair *seqPairArrayAux[MAX_THREADS];
    SeqPair *seqPairArrayLeft128[MAX_THREADS];
    SeqPair *seqPairArrayRight128[MAX_THREADS];
    
    int64_t wsize[MAX_THREADS];

    int64_t wsize_buf_ref[MAX_THREADS*CACHE_LINE]; 
    int64_t wsize_buf_qer[MAX_THREADS*CACHE_LINE];

    uint8_t *seqBufLeftRef[MAX_THREADS*CACHE_LINE];
    uint8_t *seqBufRightRef[MAX_THREADS*CACHE_LINE];
    uint8_t *seqBufLeftQer[MAX_THREADS*CACHE_LINE];
    uint8_t *seqBufRightQer[MAX_THREADS*CACHE_LINE];    

    SMEM *matchArray[MAX_THREADS];
    int32_t *min_intv_ar[MAX_THREADS];
    int32_t *rid[MAX_THREADS];
    int32_t *lim[MAX_THREADS];
    int32_t *query_pos_ar[MAX_THREADS];
    uint8_t *enc_qdb[MAX_THREADS];
    
    // matchArray capacity, in SMEM entries.
    int64_t wsize_mem[MAX_THREADS];
    // Capacity, in int32_t entries, of min_intv_ar, query_pos_ar and rid. Separate from
    // wsize_mem, which mem_collect_smem grows for matchArray alone: a shared gate stopped
    // growing these arrays after a thread's first block. Sized per block by
    // mem_seed_scratch_reserve to at least max(bases, reads).
    int64_t wsize_seed_ar[MAX_THREADS];
    // enc_qdb byte-size tracker. Separate from wsize_mem because
    // mem_collect_smem repurposes wsize_mem as an SMEM-entry count, which
    // breaks the byte-count invariant for enc_qdb on short-read workloads
    // (≤50 bp aDNA), where SMEM count >> tot_len bytes can leave enc_qdb
    // silently undersized between batches.
    int64_t wsize_qdb[MAX_THREADS];

    // Reusable per-thread scratch for smem_sort_rid_mn_gather's rid counting
    // sort (audit SEED-15). Owned here so the count/offset, (key, idx) and
    // gather buffers are allocated once and grown on demand instead of
    // malloc/free'd per batch. Each worker thread touches only its own [tid]
    // slot, so the reuse is safe by construction even though the FMI_search
    // instance itself is shared. Its tmp is not only scratch: when a batch has
    // two or more SMEMs, mem_collect_smem returns tmp, which then holds the
    // batch's sorted SMEMs until mem_kernel1_core has chained them, so nothing
    // else may sort on or grow smem_sort_scratch[tid] in that window.
    SmemSortScratch smem_sort_scratch[MAX_THREADS];

    // Per-tid narrowing offsets for batched mate rescue, indexed by regid:
    // mem_matesw_batch_pre records how far it moved each enqueued window's start
    // (--rescue-kmer narrowing or an exact-pruning hull) and mem_matesw_batch_post
    // applies the same offset to the result. Kept with the rest of the batch's
    // per-tid state (seqPairArrayAux / gar) rather than per OS thread, so _pre and
    // _post may run on different threads for the same tid. Plain pointer + capacity
    // (not a std::vector) so a zero-filled mem_cache is a valid empty one. Grown on
    // demand by _pre; freed with the other per-tid buffers.
    // Each entry also holds the length of the window that pair's SW runs on, which
    // --meth-mapq conversion-blind's shadow reads under --rescue-kmer to re-align the
    // same columns (mem_meth_blind_reprice).
    struct rescue_narrow_t { int32_t off, len; };
    rescue_narrow_t *rescue_narrow[MAX_THREADS];
    int64_t  rescue_narrow_cap[MAX_THREADS];

    // Per-tid, per --meth strand group (bit 1 OT, bit 0 OB): whether mem_matesw_batch_pre
    // enqueued any window narrower than its full window in the current batch (an exact-pruning
    // hull or --rescue-kmer). Cleared when _pre starts a batch (pcnt == 0); mem_sam_pe_batch
    // reads it to skip the x86 --meth length sort of a group with nothing narrowed (set on x86
    // only, at most twice a batch, since the per-tid bytes share cache lines). Any value is
    // safe: it only picks the order a group is scored in.
    uint8_t  rescue_meth_narrowed[MAX_THREADS];

    // Per-tid rescue skip sets (the orientations an anchor needs no rescue SW for; unrelated to
    // the --rescue-skip option), indexed by anchor (gcnt / 4): mem_matesw_batch_pre records each
    // anchor's 4-bit set (scanned, or probed from a sorted copy of the mate list) and the rescue
    // half (mem_pe_rescue_apply) hands it back to mem_matesw_batch_post while the mate list is
    // still the one _pre scanned. Same lifetime and growth as rescue_narrow.
    uint8_t *rescue_skip_set[MAX_THREADS];
    int64_t  rescue_skip_set_cap[MAX_THREADS];

    // Per-tid banded-rescue plans (rescue_band.h): mem_matesw_batch_pre plans the
    // banded pass 0 of each enqueued pair and mem_sam_pe_batch runs it, so the plan
    // lives with the batch's other per-tid state for the same reason as
    // rescue_narrow. NULL until the first plan; created by _pre, freed with the
    // other per-tid buffers (rescue_band_batch_free).
    RescueBandBatch *rescue_band[MAX_THREADS];

    // Pointer into worker_t::ref_string (the unpacked .0123 reference).
    // Set once in the worker_aln/worker_sam entry points; lets helpers like
    // mem_seed_sw and the mem_matesw_* family invoke bns_fetch_seq_v2 without
    // threading ref_string through 8 function signatures. Read-only and
    // shared across threads — every thread sees the same pointer.
    uint8_t *ref_string;
} mem_cache;

/* Grow all three per-thread pair arrays to new_wsize plus MAX_LINE_LEN, preserving
 * their live contents. Updates wsize; callers must reload every pointer alias. */
void matesw_pair_arrays_grow(mem_cache *mmc, int32_t tid, int64_t new_wsize);

/* Size thread tid's seeding buffers for a block of nseq reads and tot_len bases (> 0):
 * enc_qdb (tot_len bytes), matchArray (>= tot_len SMEMs, round 1's bound) and the
 * per-read int arrays (>= max(tot_len, nseq) entries). Each has its own capacity. */
void mem_seed_scratch_reserve(mem_cache *mmc, int tid, int nseq, int64_t tot_len);

/* Free thread tid's seeding buffers (matchArray, the per-read int arrays, enc_qdb and
 * smem_sort_scratch) and zero their capacities. NULL-safe: a thread that never seeded a
 * block holds only NULLs. */
void mem_seed_scratch_free(mem_cache *mmc, int tid);

/* Seed one block of nseq reads (rounds 1-3) on thread tid's buffers, which
 * mem_seed_scratch_reserve sized for it; seed_ar_cap is the capacity of min_intv_ar,
 * query_pos_ar and rid. Returns the SMEMs (tot_smem of them) sorted by (rid, m, n),
 * in thread tid's sort scratch or matchArray: valid until the thread seeds its next block.
 * mem_kernel1_core is the production caller. */
SMEM *mem_collect_smem(FMI_search *fmi, const mem_opt_t *opt, const bseq1_t *seq_, int nseq,
                       SMEM *matchArray, int32_t *min_intv_ar, int32_t *query_pos_ar,
                       uint8_t *enc_qdb, int32_t *rid, int64_t seed_ar_cap, mem_cache *mmc,
                       int64_t &tot_smem, int tid);

struct read_memo_state;     /* read_memo.h */
struct read_memo_handoff;   /* read_memo.h */

// chain moved to .h
typedef struct worker_t {
    const mem_opt_t      *opt;
    //const bntseq_t         *bns;
    // const uint8_t         *pac;
    const mem_pestat_t   *pes;
    bseq1_t          *seqs;
    mem_alnreg_v     *regs;
    int64_t           n_processed;   /* mem_process_seqs' argument; its unit is documented there */
    /* Per-THREAD chaining scratch: nthreads * BATCH_SIZE * xbatch_ext entries,
     * indexed by tid (see worker_alloc). Renamed from chain_ar/seedBuf when they stopped
     * being nreads-sized seq_id-indexed arrays, so that any out-of-tree code
     * still doing `w.chain_ar + seq_id` fails to compile rather than silently
     * running off the end of a much smaller allocation. */
    mem_chain_v      *chain_scratch;
    mem_cache         mmc;
    mem_seed_t       *seed_scratch;
    int64_t           seed_scratch_size;   /* one thread's window, in seeds */
    mem_seed_t       *auxSeedBuf;
    int64_t           auxSeedBufSize;
    uint8_t          *ref_string;
    int16_t           nthreads;
    int32_t           nreads;
    FMI_search       *fmi;
    /* D3 (--meth, PR-3) coordinate cutover. The seed FM-index in `fmi` lives in
     * f/r-doubled SEED coordinates and is used ONLY for candidate generation;
     * every downstream consumer (chaining merge tests, extension ref fetch,
     * pairing/insert-size, mate rescue, output) must run in ORIGINAL-reference
     * coordinates. These handles are the original (un-converted) bns/pac and the
     * original unpacked `.0123` ref_string; seed hits are remapped into the
     * original-doubled-pac space in mem_chain_seeds before chaining, after which
     * these (NOT fmi->idx->bns/pac) are the bns/pac/ref_string the rest of the
     * pipeline uses. NULL outside --meth. */
    const bntseq_t   *meth_orig_bns;
    const uint8_t    *meth_orig_pac;
    uint8_t          *meth_orig_ref_string;
    /* [dedup-reads] per-chunk memoization state (Phase 2 consumer). NULL = no
     * memoization; Phase 1 always leaves it NULL (measure-only). */
    const struct read_memo_state *memo;
    /* Output streaming (see stream_emit_prefix in fastmap.cpp). When non-NULL,
     * the worker_sam pass runs through kt_for_prefix with this callback and
     * context, so finished records can be written while the pass runs. NULL =
     * a plain kt_for. Set and cleared by the pipeline's process step. */
    int             (*emit_prefix)(void *ctx, int st, int ed);
    void             *emit_prefix_ctx;
    /* --alt-project primary only: one entry per regs slot (same index, same
     * length, grown with regs), holding the read's best unlifted ALT region,
     * set aside by mem_alt_drop_unlifted before the drop, for the OA:Z tag of
     * its record if it ends up unmapped; rid < 0 when there is none. NULL in
     * every other mode, so they carry no per-read memory or writes for it. */
    mem_alnreg_t     *alt_oa;
    /* Blocks of BATCH_SIZE reads per align work item (mem_xbatch_ext() at
     * worker_alloc_ref, for the run's input and reference): chain_scratch
     * holds xbatch_ext * BATCH_SIZE entries per thread and seed_scratch
     * xbatch_ext seed windows. 0 is read as 1. */
    int32_t           xbatch_ext;
    /* Blocks of BATCH_SIZE reads per paired-end SAM work item without the override
     * (mem_xbatch_sam_default() at worker_alloc_ref); the SAM pass of its own applies
     * BWA3_XBATCH_SAM over it. 0 (a worker not sized by worker_alloc_ref) is read as
     * mem_xbatch_sam_default(1, 0, 0), the reference-independent default. */
    int32_t           xbatch_sam;
    /* Projection + effective conversion-blind only: retained ORIGINAL regions
     * before real projection/grouping/filtering, parallel to regs/alt_oa.
     * An a==NULL slot means no ALT candidate; each other slot owns its copy. */
    mem_alnreg_v     *alt_src;
} worker_t;

/* Blocks of BATCH_SIZE reads per align work item for paired-end (is_pe != 0)
 * or single-end reads against a reference of l_pac bases (0: unknown), see
 * XBATCH_EXT_DEFAULT in macro.h. BWA3_XBATCH_EXT, when set, is returned for
 * every input. */
int mem_xbatch_ext(int is_pe, int64_t l_pac, int is_meth);
/* Whether a Zen 3 host keeps one block per align item for these inputs: every input
 * except paired-end reads against a reference of 1 to XBATCH_EXT_ZEN3_PE_MAX_LPAC - 1
 * bases (macro.h). Pure; mem_xbatch_ext applies it on Zen 3 only. */
int mem_xbatch_zen3_one_block(int is_pe, int64_t l_pac);
/* Blocks per paired-end SAM item for these inputs, without reading the environment. */
int mem_xbatch_sam_default(int is_pe, int64_t l_pac, int is_meth);
/* Apply BWA3_XBATCH_SAM over a cached worker default; 0 uses the reference-independent
 * default. A malformed override is fatal. Call only for a separate paired-end SAM pass. */
int mem_xbatch_sam_resolve(int default_blocks);
/* Whether a non-memoized cohort slice emits SAM during alignment (SE, or PE with a
 * fixed insert size). Whole-batch callers additionally gate fusion on read-memo state.
 * For smart pairing, pass the classified reads' options, not the CLI's mixed-input flags. */
int mem_cohort_emits_in_align(const mem_opt_t *opt, const mem_pestat_t *pes0);
/* Probe width's clip slack: widened ceil numerator; non-positive e_min uses the startup band. */
int mem_probe_clip_slack(int pen_clip, int e_min);
/* Whether the aarch64 small-reference pooling rule covers these inputs: paired-end
 * reads outside --meth (is_meth == 0) against a reference of 1 to
 * XBATCH_ARM_SMALLREF_MAX_LPAC - 1 bases (macro.h).
 * Pure and platform-independent: callers apply it on aarch64 Linux builds only. */
int mem_xbatch_arm_smallref(int is_pe, int64_t l_pac, int is_meth);

/* D3 (--meth, PR-3) helpers. In --meth, this returns the ORIGINAL bns/pac/
 * ref_string the chaining/extension/pairing/output layers must use; outside
 * --meth it returns the single seed/normal index handles. Centralizes the
 * "which coordinate space" decision so every consumer is converted in one place
 * (the coordinate-cutover audit, B4). */
static inline const bntseq_t *mem_aln_bns(const worker_t *w) {
    return (w->opt->meth_mode && w->meth_orig_bns != NULL)
           ? w->meth_orig_bns : w->fmi->idx->bns;
}
static inline const uint8_t *mem_aln_pac(const worker_t *w) {
    return (w->opt->meth_mode && w->meth_orig_pac != NULL)
           ? w->meth_orig_pac : w->fmi->idx->pac;
}
static inline uint8_t *mem_aln_ref_string(const worker_t *w) {
    return (w->opt->meth_mode && w->meth_orig_ref_string != NULL)
           ? w->meth_orig_ref_string : w->ref_string;
}

/* Whether read ids count templates: under -p, except for a --compat target that
 * keeps the upstreams' numbering (compat_target_t::smartpe_batch_ids). */
static inline bool mem_ids_by_template(const mem_opt_t *opt)
{
    return (opt->flag & MEM_F_SMARTPE) && !opt->compat->smartpe_batch_ids;
}

/* The --tie-break index id of seqs[i]: of the read itself, or under MEM_F_PE of
 * the pair whose first read it is (i even).
 *
 * Under -p (mem_ids_by_template) it is the index of the template, a pair or a
 * single read, in the input, so it does not depend on where the input was cut
 * into batches. Otherwise it is the read's or pair's index counted from
 * n_processed, as in bwa and bwa-mem2: its index in the input, except under -p
 * with a --compat target, where it follows the upstreams' per-batch order.
 *
 * Under -p, seqs holds one kind of read, split from a batch by bseq_classify,
 * which keeps input order within each kind and leaves each read's index in the
 * batch in .id, so no per-read array is needed. Of the .id reads before a single
 * read, i are single and the rest are pairs, so i + (.id - i) / 2 templates
 * precede it. Of those before a pair, i are paired and the rest are single, so
 * i / 2 + (.id - i) templates precede it. Both formulas give the ordinary index
 * when the batch holds one kind only. */
static inline int64_t mem_index_id(const worker_t *w, int i)
{
    const bool pe = (w->opt->flag & MEM_F_PE) != 0;
    if (mem_ids_by_template(w->opt)) {
        const int64_t in_batch = w->seqs[i].id;
        return w->n_processed + (pe ? in_batch - (i >> 1) : (in_batch + i) >> 1);
    }
    return pe ? (w->n_processed >> 1) + (i >> 1) : w->n_processed + i;
}

/* D3 (--meth, PR-4): select the substitution matrix for an extension by the
 * per-chain/per-alnreg OT/OB hypothesis. Outside --meth (or hypothesis < 0,
 * i.e. a non-meth chain) this returns the symmetric `opt->mat` unchanged so the
 * non-meth path is byte-for-byte identical. hypothesis: 1 = OT (mat_ot, frees
 * C→T), 0 = OB (mat_ob, frees G→A). See mem_opt_t::mat_ot/mat_ob. */
static inline const int8_t *mem_opt_meth_mat(const mem_opt_t *opt, int meth_hypothesis) {
    if (!opt->meth_mode || meth_hypothesis < 0) return opt->mat;
    return (meth_hypothesis & 1) ? opt->mat_ot : opt->mat_ob;
}

/* True when mem_aln2sam() builds records as bam1_t (pushed to bseq1_t.bams) and
 * leaves the SAM kstring_t untouched, rather than formatting SAM text into it.
 *
 * This is NOT the same question as "is the output file BAM". --meth always
 * builds bam1_t — the bisulfite overlay (XM:Z, XG:Z, chimera QC) is written into
 * the aux block, and htslib serializes that to either container — so a --meth run
 * WITHOUT --bam still takes the bam1_t path and then writes SAM text. Callers
 * that skip the `str.s` handoff must test THIS, not opt->bam_mode; testing
 * bam_mode alone would send `--meth` (no `--bam`) down the text branch and trip
 * its `assert(str.s != 0)` on a string nothing ever wrote to. */
static inline int mem_opt_records_are_bam(const mem_opt_t *opt) {
    return opt->bam_mode || opt->meth_mode;
}


typedef kvec_t(int) int_v;

mem_opt_t *mem_opt_init(void);
/* Set opt->rg_id from an -R read-group line (bwa_rg_parse) and return the
 * line after one bwa_escape pass, for the header (malloc'd; the caller frees
 * it). A bad line returns NULL, leaves opt->rg_id empty and reports why on
 * stderr at -v 1 and above, with the messages -R has always printed. */
char *mem_opt_set_rg(mem_opt_t *opt, const char *line);
void mem_fill_scmat(int a, int b, int8_t mat[25]);
/* True iff the two-wave contained-seed deferral (BWA3_EXT_STAGED=0) is
 * byte-identical to the reference extension path under opt's scoring: the
 * proof needs cal_max_gap to be non-decreasing in its argument, which holds for
 * every non-negative match score (-A). Under BWA3_EXT_STAGED=0 the driver runs the
 * reference path when this is false; the default staged extension ignores it.
 * main_mem reads it only to report that. */
int mem_skip_contained_ext_sound(const mem_opt_t *opt);
/* True iff the certified adaptive band (opt->band_cert) is safe to apply under the
 * current scoring/gap/zdrop parameters. The certificate bounds the optimal score but
 * not the extension kernel's early-termination heuristics; outside a conservative
 * parameter envelope (small zdrop, large clip penalties, a matrix scoring above a)
 * the caller must fall back to the exact full-width ladder. No-op at default
 * parameters. Defined in bwamem.cpp. */
int mem_band_cert_params_safe(const mem_opt_t *opt);
/* (Re)derive the --meth per-hypothesis matrices (mat_ot/mat_ob, and the 7x7
 * mat7_ot/mat7_ob of meth_model.h) from opt->mat +
 * opt->a. Call after any rebuild of opt->mat (e.g. CLI -A/-B/-x parsing) so meth
 * scoring tracks the user's options instead of the init-time defaults. */
void mem_opt_fill_meth_mat(mem_opt_t *opt);

/* Apply the --meth scoring defaults to `opt`, honouring the user's explicit
 * settings recorded as sentinels in `opt0` (non-zero field == user supplied).
 *
 * The constants are bwameth's (`bwa-mem2 mem -T 40 -B 2 -L 10 -CM`, plus
 * -U 100 for paired), and bwameth runs bwa at its default match score a == 1.
 * They are therefore SCALED BY opt->a here: every one of these options is
 * expressed in units of the match score, and bwa's update_a() scales the
 * non-meth defaults the same way. Applying them flat would silently discard
 * -A -- `--meth -A 2` would leave T at 40 while the alignment scores it gates
 * had doubled. At the default a == 1 the scaling is a no-op, so this is
 * byte-identical to the historical behaviour for every run that does not pass
 * -A.
 *
 * Must be called AFTER -A/-B/-T/-L/-U parsing and after update_a(). */
void mem_opt_apply_meth_defaults(mem_opt_t *opt, const mem_opt_t *opt0);

/* Configure extension-DP job dedup. mode_arg is the --dedup CLI value (NULL =>
 * fall back to env BWAMEM3_DEDUP, then default 'auto'). The controller knobs z
 * and reprobe are expert-only, resolved from env (BWAMEM3_DEDUP_Z default 2.0,
 * BWAMEM3_DEDUP_REPROBE default 12000000) -- no CLI flag, matching the house
 * style for BWAMEM3_* tuning knobs. Must be called before the first alignment
 * batch. A bad --dedup, BWAMEM3_DEDUP_Z or BWAMEM3_DEDUP_REPROBE is fatal; a bad
 * or empty BWAMEM3_DEDUP warns and the default applies. CLI(mode) > env > default. */
void mem_dedup_configure(const char *mode_arg);

// Skip-short-seed extension filter: drop seeds shorter than min_ext_len from a
// chain in place (stable; surviving seeds keep their order). Returns the new
// seed count. min_ext_len <= 0 is a no-op. See mem_opt_t::min_ext_len.
int mem_chain_drop_short_seeds(mem_chain_t *c, int min_ext_len);

// Seed-SW screen over a read's chains (the --min-ext-len filter, then a per-seed
// rescore that only runs for long reads). mem_flt_chained_seeds_noop returns 1
// when mem_flt_chained_seeds would leave every chain of a read of length l_query
// unchanged; it depends only on opt and l_query. Declared here so both are
// unit-testable.
int mem_flt_chained_seeds_noop(const mem_opt_t *opt, int l_query);
// One-entry memo of mem_flt_chained_seeds_noop on the read length, for a loop
// over reads (libraries are usually fixed-length, so log() runs about once per
// batch). Start from MEM_FLT_NOOP_MEMO_INIT; no read has length -1.
typedef struct { int l_query; int noop; } mem_flt_noop_memo_t;
#define MEM_FLT_NOOP_MEMO_INIT { -1, 0 }
int mem_flt_chained_seeds_noop_memo(mem_flt_noop_memo_t *m, const mem_opt_t *opt, int l_query);
void mem_flt_chained_seeds(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                           bseq1_t *seq_, int n_chn, mem_chain_t *a);

// Chain weight: the smaller of the chain's query-axis and reference-axis
// coverage, counting each base once however many seeds span it. Saturates at
// MEM_CHAIN_W_MAX, the largest value mem_chain_t::w can hold (#309). Declared
// here (it was file-local to bwamem.cpp) so the clamp is unit-testable; the
// only callers in the aligner remain the two stores in mem_chain_flt.
int mem_chain_weight(const mem_chain_t *c);

/* `oa` (--alt-project primary only, else NULL): the read's OA:Z candidate,
 * written on its record if the read ends up unmapped and oa->rid >= 0. */
/* id >= 0: the id the regions were marked with, which --meth-mapq conversion-blind needs to redo
 * their selection (mem_meth_blind_se_caps); -1: no cap. id >= 0 requires the single-end worker's
 * own marking (mem_mark_primary_se_rec in bwamem.cpp), which under conversion-blind leaves each
 * region's input position in dedup_re_rank for the shadow to rebuild the real pass's tie-break
 * hashes from; mem_mark_primary_se does not, so a caller that marks with it must pass -1.
 * A nonempty alt_src requires that ID and the original read, and routes eligible
 * reads through source-space projection. Eligible lifted regions without their
 * source snapshot are an invariant failure. */
void mem_reg2sam(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                 bseq1_t *s, mem_alnreg_v *a, int extra_flag, const mem_aln_t *m,
                 const mem_alnreg_t *oa = NULL, int64_t id = -1,
                 const mem_alnreg_v *alt_src = NULL);
/* Whether `anchor` can be mem_reg2aln's unmodified conversion of region `p`
 * (the anchored-record check; see bwamem.cpp). Exported for the unit tests: the
 * aligner calls it only under BWA_MEM3_DEBUG_ANCHOR_CHECK. */
int mem_aln_is_conversion_of(const mem_opt_t *opt, const bntseq_t *bns,
                             const mem_aln_t *anchor, const mem_alnreg_t *p);
/* mem_reg2sam that reuses `anchor`, the caller's unmodified mem_reg2aln of
 * a->a[anchor_k], instead of converting that region again (anchor NULL or
 * anchor_k < 0: none). The caller keeps ownership of `anchor`, whose CIGAR
 * buffer must stay valid for the call. The caller must pass mem_reg2aln's
 * unmodified conversion of a->a[anchor_k]: under BWA_MEM3_DEBUG_ANCHOR_CHECK,
 * if region anchor_k is emitted, an anchor whose contig, position, strand, flag,
 * MAPQ, scores, ALT fields or methylation hypothesis disagree with that region
 * is a fatal error (err_fatal); other builds do not check, and a wrong anchor
 * there emits another region's alignment without a diagnostic. So every new
 * caller of the anchored path must be covered by the BWA_MEM3_DEBUG_ANCHOR_CHECK
 * build (CI's debug-macro job runs the test suite with it).
 * placement_matched, when supplied, is parallel to a: count unmatched emitted
 * nonsecondary records only after uncapped MAPQ passes the existing ceilings.
 * Selection helpers never count emissions; other callers leave it NULL. */
void mem_reg2sam_anchored(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                          bseq1_t *s, mem_alnreg_v *a, int extra_flag, const mem_aln_t *m,
                          int anchor_k, const mem_aln_t *anchor,
                          const mem_alnreg_t *oa = NULL, const int *mapq_cap = NULL,
                          const uint8_t *placement_matched = NULL);

/* --meth-mapq conversion-blind (mem_meth_mapq). mapq_cap above, when non-NULL, holds each
 * region's cap (255: none): a primary or supplementary record's MAPQ above it is lowered to it,
 * and the MAPQ it would otherwise have had kept in mem_aln_t.yq1 (YQ:i).
 *
 * The helpers below are internal to the aligner (bwamem.cpp and bwamem_pair.cpp):
 * mem_meth_blind_prefix: the running counts of C (pc) and G (pg) in the original read, and the
 * read in 2-bit codes (query; N is 4), as mem_meth_blind_rescore takes it.
 * mem_meth_blind_bound: an upper bound on how much freeing the mirror cell can raise region ar's
 * score (mem_meth_blind_rescore): a+b for each read base the mirror cell can take (C on the C->T
 * strand, G on the G->A strand) in the read, plus, when one lies outside the query span, a match
 * for each base past the span; 0 for a non-meth region.
 * mem_meth_blind_rescore: raises ar's score and truesc by what freeing the mirror cell gains on
 * the path its score was taken from: a+b per mirror mismatch on it (on its diagonal when it is
 * certainly gap-free, else on its genomic CIGAR, made with emission's band), and what the path
 * then gains by extending past where the genomic one stopped, within the read and the region's
 * contig. When it raises the score, it also moves ar's span (qb, qe, rb, re) to the path that
 * score is taken over, so that mem_approx_mapq_se's identity and mem_mark_primary_se's overlaps
 * read the raised score on its own span.
 * mem_meth_blind_tmp: mem_mark_primary_se's near-tie margin. */
void mem_meth_blind_prefix(const char *orig, int l_query, std::vector<int> *pc, std::vector<int> *pg,
                           std::vector<uint8_t> *query);
int mem_meth_blind_bound(const mem_opt_t *opt, const bntseq_t *bns, const std::vector<int> &pc,
                         const std::vector<int> &pg, const mem_alnreg_t *ar);
void mem_meth_blind_rescore(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                            int l_query, const uint8_t *query, mem_alnreg_t *ar);
/* Snapshot retained ORIGINAL source regions iff one is ALT. The caller owns
 * snapshot->a and must supply an empty slot. No read-length gate at capture. */
void mem_meth_project_capture(const mem_alnreg_v *regions, mem_alnreg_v *snapshot);
/* Free the owned copy and clear the slot for reuse. NULL is allowed. */
void mem_meth_project_release(mem_alnreg_v *snapshot);
/* Existing opt-in projection trace only: account side-array capacity changes,
 * then report capture fraction, peak live bytes (slots + copies) and unmatched
 * emitted nonsecondary real records with positive final uncapped output MAPQ
 * at worker close. No counters on the shadow pass. */
void mem_meth_project_account_slots(size_t old_count, size_t new_count);
/* Trace source-owned bytes before a new cohort takes ownership, excluding reusable slots. */
void mem_meth_project_batch_begin(const mem_alnreg_v *slots, size_t count);
/* Column-max rescue evidence outside the genomic end zone, excluding the repriced
 * placement's locus. query/ref/mat are in the rescue window's scoring orientation;
 * is_rev maps those coordinates back to the original read and doubled reference. */
int mem_meth_project_rescue_csub(const mem_opt_t *opt, const mem_alnreg_t *placement,
                                int l_query, const uint8_t *query, int l_ref, const uint8_t *ref,
                                const int8_t *mat, int64_t wrb, int64_t l_pac,
                                bool is_rev, int score, int te);
void mem_meth_project_trace_stats(void);
/* Emission-only diagnostics, after the existing uncapped ceilings; cap helpers
 * never count records. flags includes any encoded-secondary bits. */
void mem_meth_project_record_emission(int flags, int final_uncapped_mapq, bool matched);
/* One update per snapshotted pair, including pairs with zero accepted rescues. */
void mem_meth_project_record_rescues(size_t accepted_copies);
/* Independently source-reprice, project and filter; no marking or real side effects. */
void mem_meth_project_regions(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                               const bseq1_t *read, const mem_alnreg_v *snapshot,
                               std::vector<mem_alnreg_t> *out);
/* Same source shadow using the unchanged original read's decoded query and C/G
 * prefixes from mem_meth_blind_prefix. Borrows read-only arrays for this call. */
void mem_meth_project_regions_prepared(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                                       int l_query, const mem_alnreg_v *snapshot,
                                       const std::vector<int> &pc, const std::vector<int> &pg,
                                       const std::vector<uint8_t> &query, std::vector<mem_alnreg_t> *out);
/* After real SE marking: placement-matched caps from independent source selection.
 * Returns 0 only when inactive/ineligible; otherwise fills every cap and optional
 * placement_matched byte. Matching info is per-call emission provenance, never
 * counter updates: a zero cap alone cannot distinguish a matched tie from absence. */
int mem_meth_project_se_caps(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                              const bseq1_t *read, const mem_alnreg_v *real,
                              const mem_alnreg_v *snapshot, int64_t id, int *cap,
                              uint8_t *placement_matched = NULL);
/* The MAPQ the SE / no-pair emitter (mem_reg2sam_anchored) writes, before any cap, for region j
 * of a conversion-blind shadow v (projection or original-index) that it emits: the single-end
 * MAPQ, lowered as a supplementary record's is (to the first emitted record's MAPQ unless
 * MEM_F_KEEP_SUPP_MAPQ or an ALT record, and to 0 under --supp-rep-hard-cap). v is in emission
 * order, after mem_mark_primary_se. */
int mem_meth_blind_emitted_mapq(const mem_opt_t *opt, const mem_alnreg_v *v, int j);
static inline int mem_meth_blind_tmp(const mem_opt_t *opt)
{
    int tmp = opt->a + opt->b;
    tmp = opt->o_del + opt->e_del > tmp ? opt->o_del + opt->e_del : tmp;
    tmp = opt->o_ins + opt->e_ins > tmp ? opt->o_ins + opt->e_ins : tmp;
    return tmp;
}

int mem_approx_mapq_se(const mem_opt_t *opt, const mem_alnreg_t *a) ;
/* --alt-project primary: the number of read ends (an SE read, or one end of a
 * pair) written unmapped with OA:Z because their only usable hits were unlifted
 * ALT hits, summed over threads since the last reset (main_mem resets it). */
long mem_alt_primary_demoted(void);
void mem_alt_primary_demoted_reset(void);
/* This thread's share of mem_alt_primary_demoted since the thread started, and
 * the undo for records it counted that were then discarded (the lazy score2
 * emit drops a pair's first records and emits them again: mem_sam_pe_batch_post,
 * mem_pe_lazy_flush), so each written record counts once. */
long mem_alt_primary_demoted_thread(void);
void mem_alt_primary_demoted_unmark(long n);
/* Append the OA:Z value "RNAME,POS,strand,CIGAR,MAPQ,NM;" for ALT region `ar`
 * of read `s` to `out` (POS 1-based, CIGAR soft-clipped). */
void mem_aln_oa_string(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                       const bseq1_t *s, const mem_alnreg_t *ar, kstring_t *out);

int mem_mark_primary_se(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id);

/* Dedup's redundancy threshold: an overlap of `ovl` bases is redundant when it
 * exceeds mask_level_redun (0.95) of `min_len`, the shorter of the two spans.
 * Shared by dedup_redundant (bwamem.cpp) and mem_alt_project's locus test
 * (alt_lift.cpp), so the two cannot drift apart. */
static inline int mem_overlap_redundant(const mem_opt_t *opt, int64_t ovl, int64_t min_len)
{
    return ovl > opt->mask_level_redun * min_len;
}

/* Largest value mem_tie_break_id returns under --tie-break name. mem_pair takes
 * the id as an int and shifts it left by 8, so a name-derived id must stay below
 * 2^23 for that shift to fit; 23 bits is ample entropy for a tie-break seed. */
#define MEM_TIE_BREAK_NAME_MASK 0x7FFFFFULL

/* The id that seeds a read's (or pair's) equal-score tie-breaks: the order of
 * equal-score regions in mem_mark_primary_se (which becomes primary, and so which
 * segment of a split read is primary and whether a supplementary is emitted) and
 * which of several equal-score pairings mem_pair emits.
 *
 * index_id is mem_index_id's, and is returned unchanged by default: the read
 * index for single-end and the pair index for paired-end, as in bwa and
 * bwa-mem2, or, on -p input that mixes both, the template's index, which is not
 * the upstreams' id. It does not depend on -K or -t, but it does change when the
 * input is reordered, subset or sharded. (A --compat target keeps the upstreams'
 * ids on mixed input too, and those do depend on -K.) Under
 * MEM_TIE_BREAK_NAME the id is instead a hash of the read name, masked to
 * MEM_TIE_BREAK_NAME_MASK, so those changes no longer move the read. Both mates of a pair carry the same name (the readers strip a /1 or
 * /2 suffix), so the paired-end caller passes either mate's name; each mate's
 * own primary is still seeded with its slot (id<<1|0, id<<1|1), so swapping the
 * R1 and R2 files can move mates that do not pair.
 *
 * @param opt       options; only tie_break_mode is read
 * @param name      read name, NUL-terminated (ignored by default)
 * @param index_id  the read's input-position id
 * @return the tie-break seed to pass to mem_mark_primary_se / mem_sam_pe_batch_* */
uint64_t mem_tie_break_id(const mem_opt_t *opt, const char *name, uint64_t index_id);
/* An owned copy of a dropped-chain list (NULL for NULL). */
mem_capped_t *mem_capped_copy(const mem_capped_t *capped);
/* The heaviest dropped chain that counts against an alignment of [qb, qe): one whose span overlaps
 * it by mask_level, the rule primary marking uses, or one that was not measured. 0 when none does. */
int  mem_capped_weight(const mem_capped_t *capped, int qb, int qe, float mask_level);
void mem_seed_capped_sub(mem_alnreg_v *a, int match_a, float mask_level);  /* --extend-csub: seed primary sub from dropped chains */
/* Exposed for unit tests (test/unit/test_chain_cap.cpp, test/unit/test_dropped_spans.cpp). */
int  mem_chain_cap_extend(mem_chain_t *a, int n, int max_n, float tie_frac, int tie_floor,
                          mem_dropped_v *dropped);   /* --max-extend-chains count cap + --extend-tie-frac gate */
int  mem_chain_cap_extend_mate(mem_chain_t *a, int n, int max_n, const mem_chain_t *mate, int mate_n,
                               const bntseq_t *bns, int64_t win, float tie_frac, int tie_floor,
                               mem_dropped_v *dropped);   /* the same, keeping mate-concordant chains */
/* The list the SAM stage reads, from the chains dropped for a read (malloc'd, NULL when none was;
 * the chains are used up). An alignment is spared a dropped chain only when an extension showed that
 * the chain aligns to another part of the read. Its seeds do not show that: they can all lie in the
 * part of the read an alignment clips although the chain would align across it, as when the read's
 * true locus has mismatches there. So this extends the heaviest chains, in order, while that could
 * change a MAPQ, and lists each with its span. The next heaviest is listed without one and counts
 * against every alignment, mate rescue's included, which makes the lighter ones irrelevant. regs:
 * the read's regions, before any --alt-project lift; query and bns/pac: what extension used, the
 * original read and reference under --meth. At most MEM_DROPPED_EXTEND_MAX chains are extended,
 * which bounds the cost on a read that is part repeat and drops hundreds, and none that ties with the
 * first chain past that limit. An extension stays within -w of the chain's diagonal: an alignment
 * whose gaps add up to a larger shift is measured only up to there. */
#define MEM_DROPPED_EXTEND_MAX 20
mem_capped_t *mem_capped_list(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query,
                              const uint8_t *query, const mem_alnreg_v *regs, mem_dropped_v *dropped);
int  mem_capped_pair_subo(const mem_alnreg_v a[2], const int z[2], int o, float mask_level);  /* --extend-csub PE competitor floor */
/* The 8-bit banded-SW routing gate: whether a pair may take getScores8. Exposed for
 * test/bandedswa_negative_h0_test.cpp; see bwamem.cpp for the envelope it enforces. */
int  bsw8_envelope_ok(int len1, int len2, int w, int score_a, int zdrop, int h0,
                      int o_del, int e_del, int o_ins, int e_ins);
/* The extension tier classifier: stably partitions pairArray into 8-bit, 16-bit and
 * scalar runs and returns each tier's count. tempArray needs at least count slots and
 * must not overlap pairArray; it is not written when every pair is 8-bit or count == 0,
 * and count == 0 leaves pairArray untouched too. Exposed for
 * test/bandedswa_negative_h0_test.cpp and test/unit/test_ext_tier_partition.cpp. */
void sortPairsLenExt(SeqPair *pairArray, int32_t count, SeqPair *tempArray,
                     int &numPairs128, int &numPairs16,
                     int &numPairs1, int score_a, int w, int zdrop,
                     int o_del, int e_del, int o_ins, int e_ins);
/* The 16-bit kernel's pair order, chosen per call: len1-major (len2 ties) when strictly more
 * than half of the pairs have len1 < len2, else len2-major (len1 ties); sortPairsLen16 applies
 * it as the order of two stable counting sorts (hist: MAX_SEQ_LEN16 + 1 slots; tempArray: count slots, not
 * overlapping pairArray). `diverted` keys len1 as max(len1, len2), the diverted 8-bit call's
 * key. Exposed for test/unit/test_bsw16_pair_order.cpp; see bwamem.cpp. */
bool bsw16_len1_major_order(const SeqPair *pairArray, int32_t count);
void sortPairsLen16(SeqPair *pairArray, int32_t count, SeqPair *tempArray, int32_t *hist,
                    bool diverted);
/* The 16-bit ladder's long-pair split under the certified band: moves the pairs of pa[0, n) whose
 * shorter side is at least maxlen (min(len1, len2) >= maxlen; none when maxlen <= 0) to the front
 * and returns how many; those skip the narrow rung (BWA3_BSW16_PROBE_MAXLEN, default 160). Exposed
 * for test/unit/test_bsw16_probe_skip.cpp; see bwamem.cpp. */
int bsw16_probe_skip_front_at(SeqPair *pa, int n, int maxlen);
/* Test seam for test/unit/test_bandedswa_lane_indep.cpp and test/unit/test_bsw16_pair_order.cpp;
 * the aligner does not call it. Runs one extension-tier kernel call on `bsw` the way the aligner
 * does outside --meth: extension dedup (BWAMEM3_DEDUP / mem_dedup_configure) over the n pairs,
 * then the tier's pair sort and kernel call --
 *   BSW_EXT_CALL_SCALAR: scalarBandedSWAWrapper, input order;
 *   BSW_EXT_CALL_16:     sortPairsLen16(.., false), then getScores16;
 *   BSW_EXT_CALL_8:      w <= BSW_EXT_CALL_8_MAX_W: a stable len2 sort, then getScores8;
 *                        w above it (the int8 band limit): sortPairsLen16(.., true), then
 *                        getScores16.
 * Results land in each pair's score/tle/qle/gscore/gtle/max_off; pa is left reordered, so read
 * results back by (seqid, regid). Buffers: pa at least roundup(n, SIMD_WIDTH8) slots (the
 * kernels write the padding lanes; see IBandedPairWiseSW::getScores8), sort_scratch at least as
 * many and not overlapping pa, hist MAX_SEQ_LEN16 + 1 slots. Any other tier value is fatal. */
enum BswExtCall : int { BSW_EXT_CALL_SCALAR = 0, BSW_EXT_CALL_16 = 1, BSW_EXT_CALL_8 = 2 };
enum { BSW_EXT_CALL_8_MAX_W = 124 };   /* the 8-bit tier's widest band; past it the call diverts */
void bsw_extend_tier_call(BswExtCall tier, IBandedPairWiseSW *bsw, SeqPair *pa, uint8_t *ref,
                          uint8_t *qer, int n, int32_t w, SeqPair *sort_scratch, int32_t *hist);

/* Test seam for test/unit/test_bandedswa_lane_indep.cpp; the aligner never calls it. on: the
 * extension dedup gives every pair of a batch the fingerprint fp instead of its own, so every
 * pair collides with every other and only the byte compare can keep distinct jobs apart;
 * off: the real fingerprint. Not for concurrent use with extension calls. */
void bsw_dedup_set_fingerprint_override(bool on, uint64_t fp);
/* The extension dedup's job fingerprint (lengths, h0 and every byte of both sequences), as
 * the dedup wrapper computes it. Exposed for test/unit/test_bandedswa_lane_indep.cpp; not
 * called by the aligner. */
uint64_t bsw_job_fingerprint(const uint8_t *target, int len1, const uint8_t *query, int len2, int h0);

static void mem_mark_primary_se_core(const mem_opt_t *opt, int n, mem_alnreg_t *a, int_v *z);

/* The paired path's ALT record of one end: region n_pri (the first non-primary
 * region) when it is emitted as a supplementary ALT record, else -1. The emitter
 * (mem_sam_pe_batch_post) reads XA of this slot and of the pair's primary only. */
static inline int mem_pe_alt_slot(const mem_opt_t *opt, const mem_alnreg_v *a, int n_pri)
{
    if (n_pri >= (int) a->n) return -1;
    const mem_alnreg_t *p = &a->a[n_pri];
    return p->score < opt->T || p->secondary >= 0 || !p->is_alt ? -1 : n_pri;
}

/* The SE/no-pair emitter's ordered region filter. XA generation uses the same
 * decision for its owner slots, without changing the all-hit HN counts. */
static inline int mem_reg2sam_emits_region(const mem_opt_t *opt, const mem_alnreg_v *a, int k)
{
    const mem_alnreg_t *p = &a->a[k];
    if (p->score < opt->T) return 0;
    if (p->secondary >= 0 && (p->is_alt || !(opt->flag & MEM_F_ALL))) return 0;
    if (p->secondary >= 0 && p->secondary < INT_MAX &&
        p->score < a->a[p->secondary].score * opt->drop_ratio) return 0;
    return 1;
}

/* ONLY work after mem_mark_primary_se(); out_hn may be NULL.
 * `meth_orig_query` is forwarded to mem_reg2aln_core for each XA sub-entry so
 * they regenerate under the same NM policy as the primary record (see
 * mem_reg2aln). NULL (the default) keeps the legacy literal regen.
 * `want0`/`want1`: when want0 >= 0, only the XA strings of primaries want0 and
 * want1 are built (the others stay NULL); the hit counts in *out_hn still cover
 * every primary. -1 (the default) builds all of them.
 * `emitted_only` additionally restricts strings to SE/no-pair emitted owners;
 * it never restricts HN counts. */
char **mem_gen_alt(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                   const mem_alnreg_v *a, int l_query, const char *query,
                   int **out_hn, const char *meth_orig_query = NULL,
                   int want0 = -1, int want1 = -1, bool emitted_only = false);
/* Primary k's hit count from the array mem_gen_alt stored in *out_hn. The array is
 * NULL when no region of the read belongs to an XA group; every count is then 0.
 * Under -a (MEM_F_ALL) mem_gen_alt is not called and the array is NULL too, but
 * there HN:i is absent (-1), not 0: every caller tests MEM_F_ALL first, as the emit
 * sites in mem_reg2sam_anchored and mem_pe_emit do. (Folding that test in here
 * changed mem_pe_emit's code, so it stays at the call sites.) */
static inline int mem_gen_alt_hn(const int *hn, int k) { return hn ? hn[k] : 0; }
/* Per-thread count of XA hits whose global alignment mem_gen_alt took from an
 * earlier duplicate hit of the same read (mem_core_key) instead of computing it.
 * Nothing in the aligner reads it: it lets the unit tests see that reuse happened,
 * which the output alone cannot show. It is live in every build (one thread-local
 * increment per reused hit) because the tests link the shipped objects. */
extern thread_local long mem_gen_alt_n_reused;
void mem_aln2sam(const mem_opt_t *opt, const bntseq_t *bns, kstring_t *str, bseq1_t *s,
                 int n, const mem_aln_t *list, int which, const mem_aln_t *m_);

static inline int get_rlen(int n_cigar, const uint32_t *cigar);
static inline int infer_bw(int l1, int l2, int score, int a, int q, int r, int no_ungapped_shortcut);

int mem_kernel1_core(FMI_search *fmi, const mem_opt_t *opt,
                     bseq1_t *seq_,
                     int nseq,
                     mem_chain_v *chain_ar,
                     mem_seed_t *seedBuf,
                     int64_t seedBufSize,
                     mem_cache *mmc,
                     int tid,
                     /* D3 (--meth, PR-3): ORIGINAL bns/pac remap target +
                      * filtering ref. NULL outside --meth → legacy behavior. */
                     const bntseq_t *meth_orig_bns = NULL,
                     const uint8_t  *meth_orig_pac = NULL,
                     /* Nonzero: seed these reads without the --meth seed prune,
                      * whatever the option and BWAMEM3_METH_SEED_PRUNE say
                      * (the prune's ALT realign). */
                     int meth_no_prune = 0);

int mem_kernel2_core(FMI_search *fmi, const mem_opt_t *opt,
                     bseq1_t *seq_, mem_alnreg_v *regs, int nseq,
                     mem_chain_v *chain_ar, mem_cache *mmc,
                     uint8_t *ref_string, int tid,
                     /* D3 (--meth, PR-3): ORIGINAL bns/pac for extension/dedup.
                      * NULL outside --meth → legacy behavior. ref_string above
                      * is already the original .0123 in --meth (see worker_aln). */
                     const bntseq_t *meth_orig_bns = NULL,
                     const uint8_t  *meth_orig_pac = NULL,
                     /* --alt-project primary: alt_oa[0, nseq), parallel to
                      * regs, receives each read's OA:Z candidate; NULL in
                      * every other mode. */
                     mem_alnreg_t *alt_oa = NULL,
                     /* Projection/blind: source snapshots, parallel to regs. */
                     mem_alnreg_v *alt_src = NULL,
                     /* The seed prune's ALT realign: meth_alt_live[0, nseq),
                      * parallel to regs, receives 1 for a read left with a live
                      * ALT region (mem_meth_alt_live) and 0 otherwise. NULL: not
                      * computed. Needs opt->meth_prune_alt. */
                     uint8_t *meth_alt_live = NULL,
                     /* Nonzero: these reads are the seed prune's ALT realign,
                      * which only tags and budgets their --alt-project trace
                      * rows apart (MEM_ALT_TRACE_REALIGN). */
                     int meth_realign = 0);

/* Whether a read's final regions (sorted, deduplicated, before any --alt-project
 * lift) hold a live ALT region: one on a contig is_alt_contig marks (indexed by
 * rid) that no region on an unmarked contig shadows. A region shadows another
 * when its score is equal or higher and their query intervals overlap by at
 * least mask_level of the shorter one, the overlap rule primary marking uses. */
int mem_meth_alt_live(const mem_opt_t *opt, const uint8_t *is_alt_contig, const mem_alnreg_v *regs);

void* _mm_realloc(void *ptr, int64_t csize, int64_t nsize, int16_t dsize);

/* Sentinel returned by seqbuf_grow_capacity() and seqbuf_grow_capacity_to() when
 * the grown capacity could no longer be addressed by an int32 offset. */
#define SEQBUF_CAPACITY_OVERFLOW ((int64_t)-1)

/* Double a seqBuf* capacity, refusing to exceed the int32 offset range.
 *
 * Offsets into the extension buffers reach the SW kernels via SeqPair.idr/.idq
 * (src/bandedSWA.h), which are int32_t, while the accumulators that feed them
 * are int64_t. A capacity above INT32_MAX therefore yields offsets that narrow
 * to a negative index on assignment, and the kernel then indexes outside the
 * allocation. Long-read blocks reach this in ~5 doublings because the buffers
 * are sized on a short-read model (MAX_SEQ_LEN_REF bytes of reference span per
 * seed), so returning the sentinel here is what stops silent corruption.
 *
 * Returns the doubled capacity, or SEQBUF_CAPACITY_OVERFLOW if it would exceed
 * what an int32 offset can address. */
static inline int64_t seqbuf_grow_capacity(int64_t current) {
    if (current > ((int64_t)INT32_MAX) / 2) return SEQBUF_CAPACITY_OVERFLOW;
    return current * 2;
}

/* Grow a seqBuf* capacity to at least `need` bytes for mate rescue staging: double, but let the
 * step that would pass INT32_MAX stop at INT32_MAX, so the buffer can use the whole int32 offset
 * range. seqbuf_grow_capacity stops one doubling short of it (at 2^30 from the power-of-two
 * initial sizes), which halves what the buffer can hold. A `current` of 0 or less doubles from 1,
 * so the loop always ends. Returns SEQBUF_CAPACITY_OVERFLOW only when `need` exceeds INT32_MAX:
 * no int32 offset can then address the data. */
static inline int64_t seqbuf_grow_capacity_to(int64_t current, int64_t need) {
    if (need > (int64_t)INT32_MAX) return SEQBUF_CAPACITY_OVERFLOW;
    int64_t cap = current > 0 ? current : 1;
    while (cap < need)
        cap = cap > (int64_t)INT32_MAX / 2 ? (int64_t)INT32_MAX : cap * 2;
    return cap;
}

/* Most MiB of windows of more than INT16_MAX rows a rescue round may stage for the batched kernels
 * (BWA3_RESCUE_LONG_STAGE_MB clamps to it). With seqbuf_grow_capacity_to, the staging buffer can
 * reach INT32_MAX bytes, so a round that stages this much of long windows still has more than the
 * 1 GiB that the rescue windows of a round could use before long windows were batched. */
#define RESCUE_LONG_STAGE_MB_MAX 1023
static_assert(((int64_t)RESCUE_LONG_STAGE_MB_MAX << 20) + ((int64_t)1 << 30) <= (int64_t)INT32_MAX,
              "the long-window staging budget must leave the round's other windows 1 GiB of int32 offsets");

/* Report an unrepresentable seqBuf* growth and abort.
 *
 * Bounding memory properly requires flushing the accumulated SW batch when the
 * buffers fill rather than growing without limit; until that exists, failing
 * loudly with an actionable message beats corrupting the heap. */
void seqbuf_capacity_fatal(const char *buf_name, const char *func,
                           int64_t current);

void mem_chain2aln_across_reads_V2(const mem_opt_t *opt, const bntseq_t *bns,
                                   const uint8_t *pac, bseq1_t *seq_, int nseq,
                                   mem_chain_v* chain_ar, mem_alnreg_v *av_v,
                                   mem_cache *mmc, uint8_t *ref_string, int tid);

int mem_sam_pe_batch_pre(const mem_opt_t *opt, const bntseq_t *bns,
                         const uint8_t *pac, const mem_pestat_t pes[4],
                         uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                         mem_cache *mmc,  int64_t &pcnt, int32_t &gcnt,
                         int32_t&, int32_t&, int tid);

/* Cache hints for the reference windows mem_matesw_batch_pre will fetch for
 * one pair (seqs[0..1], regs[0..1]); pure hints, output-neutral. */
void mem_prefetch_rescue_pac(const bntseq_t *bns, const uint8_t *pac,
                             const mem_pestat_t pes[4],
                             const bseq1_t *seqs, const mem_alnreg_v *regs);

int mem_matesw_batch_pre(const mem_opt_t *opt, const bntseq_t *bns,
                         const uint8_t *pac, const mem_pestat_t pes[4],
                         const mem_alnreg_t *a, int l_ms, const uint8_t *ms,
                         const char *ms_orig,
                         mem_alnreg_v *ma, mem_cache *mmc, int pcnt, int32_t gcnt,
                         int32_t &maxRefLen, int32_t &maxQerLen, int32_t tid,
                         int mate_meth_ot = -1, int known_skip = -1);
/* known_skip (mem_matesw_batch_pre and mem_matesw_batch_post): -1 scans ma for the anchor's skip
 * set; 0..15 is that set (bit r for orientation r, as mem_matesw_skip computes it) for exactly
 * this anchor against exactly this ma, which the caller vouches for (from a sorted copy of ma's
 * rb values, rescue_rb_index.h, or the set _pre recorded while ma is unchanged). */

/* Given two alignment begin positions (rb) on the 2-bit-packed concat-with-
 * reverse-complement index, infer the pair orientation (0=FF, 1=FR, 2=RF,
 * 3=RR) and the distance between 5' ends. Exposed so that external consumers
 * can share the same proper-pair classification the batched pairing path
 * (mem_sam_pe_batch_post) uses on its no-pairing fallback. */
int mem_infer_dir(int64_t l_pac, int64_t b1, int64_t b2, int64_t *dist);

/* The mate-rescue orientations a region at `rb` needs no SW for: skip[r] = 1 when pes[r] failed
 * or a region of the mate `ma` already lies, in orientation r (mem_infer_dir), at a distance
 * inside [pes[r].low, pes[r].high]. Returns whether all four are set (a consistent pair exists).
 * mem_matesw_skip_query_init + mem_matesw_skip_scan as one call (the form mem_matesw_batch_pre and
 * mem_matesw_batch_post compute, through a static helper that also takes a known skip set). */
bool mem_matesw_skip(int64_t l_pac, int64_t rb, const mem_alnreg_v *ma, const mem_pestat_t pes[4],
                     int skip[4]);

/* The --rescue-kmer anchor scan of the oriented mate `ms` in the window ref[0..M), as the unit
 * tests call it: the votes on the winning diagonal and the distinct query k-mers indexed, or -1 for
 * both when the scan did not run (window or mate shorter than k, or no k-mer indexed). Same
 * arguments as the static matesw_kmer_anchor that mem_matesw_batch_pre calls; k is
 * opt->rescue_kmer. */
void mem_matesw_kmer_anchor_counts(const mem_opt_t *opt, const uint8_t *ref, int M, const uint8_t *ms,
                                   int l_ms, int is_rev, int collapse, int *best_v, int *n_kmer);

/* mem_matesw_skip's test for one region at `rb`, as four intervals of mate rb values, one per
 * orientation: bit r of the skip set is pes[r].failed, or some mate region's rb lies in
 * [lo[r], hi[r]] (inclusive; empty when lo[r] > hi[r], and `live` has bit r set exactly when it
 * is not). A mate on rb's strand has p2 = m and one on the other strand p2 = 2*l_pac - 1 - m;
 * orientations 0 (same strand) and 1 (other) take p2 > rb at distance p2 - rb, 3 (same) and 2
 * (other) take p2 <= rb at distance rb - p2, as in mem_infer_dir. So each orientation's window
 * [pes[r].low, pes[r].high] is one interval of p2, which maps to one interval of m clipped to the
 * matching strand half. */
typedef struct {
    int64_t lo[4], hi[4];
    unsigned failed, live;   // bit r: pes[r].failed / [lo[r], hi[r]] non-empty
} mem_matesw_skip_query_t;

void mem_matesw_skip_query_init(int64_t l_pac, int64_t rb, const mem_pestat_t pes[4],
                                mem_matesw_skip_query_t *q);
/* The skip set (bit r for orientation r) over the n regions at m: same flags as mem_matesw_skip. */
unsigned mem_matesw_skip_scan(const mem_matesw_skip_query_t *q, const mem_alnreg_t *m, size_t n);
/* The same skip set from the mate's rb values sorted ascending (one binary search per orientation). */
unsigned mem_matesw_skip_probe(const mem_matesw_skip_query_t *q, const int64_t *sorted, size_t n);

/* Proper-pair bit (FLAG 0x2) for a pair emitted on the batched pairing path's
 * no-pairing fallback. Returns 2 when properly paired and 0 otherwise, so the result ORs
 * straight into extra_flag. `which[i]` is the index of the region mate i
 * actually emits; both entries must be >= 0 and the two EMITTED regions
 * (a[i].a[which[i]]) must already be known to share a reference sequence. That
 * is all the caller checks, so on the default path -- which reads a[i].a[0] --
 * the two coordinates may sit on different reference sequences and yield a
 * cross-sequence distance. bwa and bwa-mem2 compute it the same way.
 *
 * The single definition of the decision the batched no-pairing path makes:
 * derive 0x2 from the top-scoring region a[0] (bwa and bwa-mem2,
 * the default) or from the emitted a[which] (#17, opt-in via
 * --proper-pair-from-emitted). Inert without a `.alt` sidecar, since the two
 * indices coincide unless the read has ALT hits. */
int mem_proper_pair_extra_flag(const mem_opt_t *opt, int64_t l_pac,
                               const mem_alnreg_v a[2], const int which[2],
                               const mem_pestat_t pes[4]);

/* Pick the best proper pair among the first n_pri[r] regions of each end. Returns the
 * best pair score (0 when no pair forms), writes the indices of the pair's regions to
 * z[], the runner-up pair score to *sub, and to *n_sub the number of pairs below the
 * best that score within one mismatch or gap of the runner-up. Defined in
 * bwamem_pair.cpp. */
int mem_pair(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
             const mem_pestat_t pes[4], bseq1_t s[2], mem_alnreg_v a[2], int id,
             int *sub, int *n_sub, int z[2], int n_pri[2]);

/* The key mem_pair hashes to break ties between equal-score pairings: a
 * candidate pair's packed region indices y, mixed with the pair's id.
 *
 * bwa and bwa-mem2 write this `y ^ id<<8` with a signed int id, the pair's
 * index in the input. From the 2^23-th pair on (about 8.4 million pairs) the
 * shift overflows an int, which is undefined behaviour. Every compiler this
 * project builds with (clang and gcc, x86-64 and aarch64) emits a 32-bit shift
 * followed by sign extension to 64 bits for it, so that is what released output
 * reflects; this spells out exactly those bits in well-defined arithmetic, so
 * output is unchanged and no longer at the optimizer's mercy. The int32_t
 * conversion of a uint32_t above INT32_MAX is modular on every supported
 * compiler (and defined that way from C++20). */
static inline uint64_t mem_pair_tie_key(uint64_t y, int id)
{
    return y ^ (uint64_t)(int64_t)(int32_t)((uint32_t)id << 8);
}

/* Whether a mate-rescue Smith-Waterman result becomes a region: its score
 * reaches min_seed_len, it is not empty (score > 0), and its query span lies in
 * the l_ms-base read (qb is -1 when ksw computed no start). The score > 0 term
 * is implied by the first for any min_seed_len >= 1, which the -k parser
 * enforces; it keeps an empty score-0 hit (tb = 0, te = -1), which would become
 * a zero-length region that mem_reg2aln cannot give a CIGAR, out of the region
 * list should min_seed_len ever be 0. That can still happen: mem_opt_t is
 * public, and a library caller sets min_seed_len after mem_opt_init without
 * passing the parser, so the guard sits here, on the one path that turns a hit
 * into a region, rather than in the parser alone. */
static inline bool matesw_hit_usable(const kswr_t &aln, int min_seed_len, int l_ms)
{
    return aln.score >= min_seed_len && aln.score > 0 && aln.qb >= 0 && aln.qe < l_ms;
}

int mem_sam_pe_batch(const mem_opt_t *opt, mem_cache *mmc,
                     int64_t &pcnt, int64_t &pcnt8, kswr_t *aln,
                     int32_t, int32_t, int tid);

int mem_sam_pe_batch_post(const mem_opt_t *opt, const bntseq_t *bns,
                          const uint8_t *pac, const mem_pestat_t pes[4],
                          uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                          kswr_t **myaln, mem_cache *mmc,
                          int32_t &gcnt, int tid,
                          /* --alt-project primary: the pair's two OA:Z
                           * candidates (see mem_reg2sam); NULL otherwise. */
                          const mem_alnreg_t *oa = NULL,
                          /* The chunk's deferred pairs (mem_pe_lazy_begin); NULL outside a
                           * lazy chunk, where no region can hold a pending csub. */
                          struct mem_pe_lazy_t *lazy = NULL,
                          /* Adjacent preprojection snapshots, parallel to a[2].
                           * Either owned/nonempty slot requires the paired source shadow. */
                          const mem_alnreg_v *sources = NULL);

/* Lazy rescue score2 (rescue_band.h, RescueBandBatch::set_lazy): on for a chunk run between
 * mem_pe_lazy_begin and mem_pe_lazy_flush (worker_sam's), unless --meth, BWA3_RESCUE_LAZY=0, or
 * --alt-project with BWAMEM3_ALT_PROJECT_TRACE set. Any other caller of mem_sam_pe_batch_pre /
 * mem_sam_pe_batch / mem_sam_pe_batch_post or mem_pair_resolve_batch_post gets eager score2: no region it sees holds
 * a pending csub, and it need not pass a lazy object. --meth must stay off: mem_pe_lazy_flush
 * recomputes score2 with kswv at the run's scoring, not the conversion matrix a --meth parent was
 * banded under, and its score/te/qe cross-check aborts on the mismatch once --meth parents are
 * banded. --alt-project may run lazy: the lift runs before rescue (mem_alt_project, per end) and
 * reads no csub, and the one emit side effect outside the records, the --alt-project primary
 * demoted-end count, is undone for a discarded first emit (mem_alt_primary_demoted_unmark). Only
 * its debug trace stays eager: it prints each pair's raw csub and would trace a redone pair twice.
 * test/regression/rescue_lazy_identity.sh pins the identities and the gates. */
bool mem_pe_lazy_on(const mem_opt_t *opt);
/* The pairs of one worker_sam chunk whose emit read a pending csub: their regions as they were
 * before primary marking, and the regids read. There is one per thread, a thread-local singleton:
 * mem_pe_lazy_begin returns it and the other mem_pe_lazy_* calls are handed it (only
 * mem_pe_lazy_post_begin asserts that), while mem_sam_pe_batch_pre (whether to plan lazily) and
 * mem_csub_note (a pending read) read the calling thread's directly, as they take no lazy object. So whether a call sees a lazy chunk is
 * per-thread state that mem_pe_lazy_begin sets and mem_pe_lazy_flush clears, not an argument. */
struct mem_pe_lazy_t;
/* Begin a lazy chunk on this thread: returns the thread's mem_pe_lazy_t, which the chunk's
 * mem_sam_pe_batch_post calls take, or NULL when mem_pe_lazy_on is false (then nothing is armed).
 * Call it before the chunk's first mem_sam_pe_batch_pre, and mem_pe_lazy_flush after its last
 * mem_sam_pe_batch_post (that disarms). */
struct mem_pe_lazy_t *mem_pe_lazy_begin(const mem_opt_t *opt);
/* Whether this thread is inside a lazy chunk (mem_pe_lazy_begin .. mem_pe_lazy_flush). */
bool mem_pe_lazy_armed();
/* Test hook: the regids of the pending csub reads this thread has noted (mem_csub_note) since its
 * last mem_pe_lazy_flush, *n of them, in note order. Valid until the next note or flush. */
const int32_t *mem_pe_lazy_noted(size_t *n);
/* Turn on inline reads for the rest of the lazy chunk lz (unless BWA3_RESCUE_LAZY_INLINE=0): a
 * pending csub read then returns its score2, computed on the spot from the chunk's staged job,
 * instead of being noted for a redo. Call after mem_sam_pe_batch (aln holds its pcnt results) and
 * before the chunk's first mem_sam_pe_batch_post; aln and the staging buffers must stay live until
 * mem_pe_lazy_flush, which turns it off. */
void mem_pe_lazy_post_begin(struct mem_pe_lazy_t *lz, const mem_opt_t *opt, mem_cache *mmc, int tid,
                            const kswr_t *aln, int64_t pcnt);
/* End the lazy chunk mem_pe_lazy_begin began. Under the default inline reads nothing was deferred,
 * so it only disarms. With BWA3_RESCUE_LAZY_INLINE=0 (the snapshot-and-redo fallback) it first
 * computes the noted score2 values on the staged rescue windows, which the chunk's buffers still
 * hold (kswv pass 0, or one job at a time, mem_pe_lazy_s2_scalar, for a flush of fewer than
 * BWA3_RESCUE_LAZY_SCALAR jobs), then redoes every deferred pair's pairing and emit with them.
 * Call after the chunk's last mem_sam_pe_batch_post, with the chunk's aln (pcnt jobs) and staging
 * buffers still live. */
void mem_pe_lazy_flush(struct mem_pe_lazy_t *lz, const mem_opt_t *opt, const bntseq_t *bns,
                       const uint8_t *pac, const mem_pestat_t pes[4], mem_cache *mmc, int tid,
                       const kswr_t *aln, int64_t pcnt, int32_t maxRefLen, int32_t maxQerLen);

/* The resolve half of mem_sam_pe_batch_post (rescue via mem_matesw_batch_post
 * over the kswv results, mem_mark_primary_se, PRIMARY5, mem_seed_capped_sub,
 * mem_pair, is_multi, q_pe/q_se, secondary_all switch) with emission left to the
 * caller. mem_sam_pe_batch_post runs the same two halves (mem_pe_rescue_apply,
 * mem_pe_pair_finish) directly, with its lazy score2 snapshot between them, so
 * this is the shipped code -- not a separate copy -- but it has no lazy emit.
 * Outside a lazy chunk (mem_pe_lazy_begin), which is how an external caller
 * runs it, every rescue score2 is computed eagerly; inside one it aborts if the
 * rescue half leaves a score2 pending. Byte-identical to the former
 * scalar mem_pair_resolve in non-meth mode; under --meth the PE MAPQ follows the
 * current hardened path (folds each end's second-best SE hit into the pair
 * MAPQ), so it differs from the removed scalar resolver there. Call after
 * mem_sam_pe_batch_pre for every pair of the batch, sort_classify, and
 * mem_sam_pe_batch, with the same tid, the same gcnt base, and a[] and pes
 * unchanged since mem_sam_pe_batch_pre: like the gar slots, the per-anchor
 * rescue skip sets _pre recorded (mem_cache::rescue_skip_set) are read back
 * here, and they are those of the mate lists _pre saw. The same holds for
 * mem_sam_pe_batch_post.
 *
 * Out-param contract: n_pri[] is ALWAYS set. q_se[] is written ONLY when
 * *paired_out == 1. z[] is valid ONLY when *paired_out == 1; mem_pair may
 * modify it before the no-pairing / is_multi early returns (which leave
 * *paired_out == 0), so callers must gate both arrays on *paired_out. On
 * *paired_out == 1 *extra_flag_out is fully assembled and carries 0x2 iff the
 * paired alignment was preferred; on *paired_out == 0 it is partial (0x1 only)
 * and the caller owns the proper-pair 0x2 FLAG bit itself (emission-side), as
 * mem_sam_pe does. Returns the mate-rescue hit count. */
/* --meth-mapq conversion-blind: the pairing decision a mirror-free run would make for one pair,
 * from mem_pair_resolve_batch_post to emission (mem_meth_blind_pe_cap in bwamem_pair.cpp). A caller
 * of mem_pair_resolve_batch_post that emits its own records must pass one under conversion-blind
 * and cap each end itself; without it the decision is the scoring one. The regions live in
 * thread-local storage, valid until the thread's next pair resolution. Sources
 * are the adjacent snapshots passed to mem_sam_pe_batch_post; a projection pair
 * must supply blind even when the caller emits outside the built-in writer. */
struct mem_meth_blind_pe_t {
    int on;           // the shadow ran (else no end is capped)
    int paired;       // the shadow paired the ends: z[] and q[] are set
    int placement_matching; // independently projected arrays: match loci, never original indices
    int n_pri[2], z[2], q[2];
    mem_alnreg_v a[2];
    /* each end's regions as the real decision has them, by index: a shadow region's dedup_re_rank
     * (a scratch field) indexes it here, since a rescore can move its span */
    const mem_alnreg_t *orig[2];
};
/* Required for every external resolve/emission consumer; each end matches its
 * own emitted locus. pair=false selects surviving single-end supplementary caps. */
int mem_meth_blind_pe_cap(const mem_opt_t *opt, const mem_meth_blind_pe_t *blind,
                          int end, const mem_alnreg_t *real, bool pair = true);
int mem_pair_resolve_batch_post(const mem_opt_t *opt, const bntseq_t *bns,
                                const uint8_t *pac, const mem_pestat_t pes[4],
                                uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                                kswr_t **myaln, mem_cache *mmc, int32_t &gcnt, int tid,
                                int n_pri[2], int z[2], int q_se[2],
                                int *extra_flag_out, int *paired_out,
                                mem_meth_blind_pe_t *blind = NULL,
                                const mem_alnreg_v *sources = NULL);

/* Caller-owned state of one mate-rescue alnreg vector `ma` across mem_matesw_batch_post calls,
 * kept by mem_rescue_list_insert / mem_rescue_list_dedup / mem_rescue_list_finish (bwamem.cpp has
 * the argument). Start at MEM_RESCUE_DEDUP_STATE_INIT; run mem_rescue_list_finish before anything
 * else reads or edits the vector.
 *  - `settled`: repeating the dedup-only pass on ma, with its `pending` hits put in by-score order,
 *    would change nothing but the perf-only dedup_re_rank, so the pass may be skipped;
 *  - `ins_ok`: also every record of ma is clean and no two are redundant, so a hit that is
 *    redundant with none of them may be appended without a pass;
 *  - `dirty`: a hit was placed that only a full pass can settle;
 *  - `pending`: hits appended at the tail of ma since it was last in by-score order;
 *  - `n_check`: hits checked against ma since its last full pass (its index is built from the
 *    second on), and `ix` that index (NULL: none).
 *
 * The index is one object per thread (bwamem.cpp, mem_rescue_settled_ix_tls), not per state: a
 * state holds it from its first build (a second settled check) until a refused insert (which any
 * full pass on that list follows; the pass's own drop is defensive) or mem_rescue_list_finish,
 * which drop it. So only one state per thread may be between a build and that drop at a time: a
 * second state that built the index then would overwrite the first's, which would then answer its
 * overlap checks from the other list. Drive one list to
 * mem_rescue_list_finish before starting the next, as mem_matesw_batch_post's caller does; a build
 * while another state holds the index aborts. */
struct mem_rescue_settled_ix;
typedef struct {
    int settled;
    int ins_ok;
    int dirty;
    int pending;
    int n_check;
    struct mem_rescue_settled_ix *ix;
} mem_rescue_dedup_state_t;
#define MEM_RESCUE_DEDUP_STATE_INIT {0, 0, 0, 0, 0, NULL}

/* The rb values of the regions one mem_matesw_batch_post call pushed into `ma` (at most one per
 * orientation), for a caller that keeps a sorted copy of ma's rb values across calls
 * (rescue_rb_index.h). The call never rewrites the rb of a region already in ma: its dedups pass
 * bns == NULL, so they only drop regions and reorder them. So ma->n == n_before + n means nothing
 * was dropped and ma's rb values are the old ones plus rb[0, n). */
typedef struct {
    int n;
    int64_t rb[4];
} mem_rescue_pushed_rb_t;

/* The dedup-only call mem_sort_dedup_patch(opt, 0, 0, 0, n, a), byte for byte,
 * that also reports whether its output is a fixed point (src/bwamem.cpp has
 * the argument). */
int mem_dedup_only_fixpoint(const mem_opt_t *opt, int n, mem_alnreg_t *a, int *fixpoint_out);
/* The mate-rescue list steps of mem_matesw_batch_post on `ma` under state `ds` (NULL: no state,
 * every insert placed by score and every dedup run in full). Together they leave ma, after
 * mem_rescue_list_finish, byte-identical to inserting each hit at mem_rescue_insert_pos and running
 * mem_sort_dedup_patch(opt, 0, 0, 0, ...) after each orientation, apart from the perf-only
 * dedup_re_rank (bwamem.cpp has the argument).
 *
 * mem_rescue_list_insert adds rescued region b: appended at the tail when ds->ins_ok and
 * mem_rescue_settled_check proves the next full pass would only place it (2), else put in by-score
 * order and placed by score for that pass (1 when a check refused it, 0 when none ran). The check
 * goes through an index of ma from the second check on a list of at least `index_min_regs`
 * regions (INT_MAX: always scan). */
int mem_rescue_list_insert(const mem_opt_t *opt, mem_alnreg_v *ma, const mem_alnreg_t *b,
                           mem_rescue_dedup_state_t *ds, int index_min_regs);
/* The dedup after an orientation that ran: skipped when ds says it is a no-op (returns 0), else the
 * full dedup-only pass (returns 1). */
int mem_rescue_list_dedup(const mem_opt_t *opt, mem_alnreg_v *ma, mem_rescue_dedup_state_t *ds);
/* Put the pending hits in by-score order and drop the index. */
void mem_rescue_list_finish(mem_alnreg_v *ma, mem_rescue_dedup_state_t *ds);

/* Move the `pending` records at the tail of a[0, n) into the by-score order (alnreg_slt) of the
 * sorted records before them. All (score, rb, qb) keys must be distinct. */
void mem_rescue_settle_order(int n, mem_alnreg_t *a, int pending);

/* Where mem_matesw_batch_post inserts a rescued region into the mate's
 * by-score list a[0, n): before the first record with a strictly lower score,
 * after any equal-score run. Shared with the tests that replay it. */
static inline int mem_rescue_insert_pos(const mem_alnreg_t *a, int n, int score)
{
    int i = 0;
    while (i < n && !(a[i].score < score)) ++i;
    return i;
}

/* `dedup_state`, if non-NULL, tracks `ma` across calls (see
 * mem_rescue_dedup_state_t) so the post-rescue dedup can be skipped when it is
 * provably a no-op, and a hit that provably only adds a record is appended
 * without one (mem_rescue_list_insert). NULL dedups unconditionally. Output is
 * byte-identical either way once the caller runs mem_rescue_list_finish. */
int mem_matesw_batch_post(const mem_opt_t *opt, const bntseq_t *bns,
                          const uint8_t *pac, const mem_pestat_t pes[4],
                          const mem_alnreg_t *a, int l_ms, const uint8_t *ms,
                          mem_alnreg_v *ma, kswr_t **myaln, int32_t gcnt,
                          int32_t *gar, mem_cache *mmc, int32_t tid,
                          const char *ms_orig = NULL,
                          const int8_t *mat = NULL, int mate_meth_ot = -1,
                          mem_rescue_dedup_state_t *dedup_state = NULL,
                          int known_skip = -1, mem_rescue_pushed_rb_t *pushed_rb = NULL);

/* The scalar mem_sam_pe / mem_pair_resolve pairing path was removed; the batched
 * mem_sam_pe_batch* path above is the only mate-rescue/pairing path. */
/**
 * Align a batch of sequences and generate the alignments in the SAM format
 *
 * This routine requires $seqs[i].{l_seq,seq,name} and write $seqs[i].sam.
 * $seqs[i].seq must be ASCII (seq_packed != BSEQ_SEQ_PACKED): a read that
 * bseq_read_fast_ex packed must be unpacked first, as mem's pipeline does.
 * Note that $seqs[i].sam may consist of several SAM lines if the
 * corresponding sequence has multiple primary hits.
 *
 * In the paired-end mode (i.e. MEM_F_PE is set in $opt->flag), query
 * sequences must be interleaved: $n must be an even number and the 2i-th
 * sequence and the (2i+1)-th sequence constitute a read pair. In this
 * mode, there should be enough (typically >50) unique pairs for the
 * routine to infer the orientation and insert size.
 *
 * @param opt    alignment parameters
 * @param bwt    FM-index of the reference sequence
 * @param bns    Information of the reference
 * @param pac    2-bit encoded reference
 * @param n_processed  the base of the reads' tie-break ids (mem_index_id): the reads before $seqs
 *               in the input. When mem_ids_by_template($opt) holds (MEM_F_SMARTPE set), it is instead
 *               the templates before the mixed batch that $seqs was split from, the same value for its
 *               single reads and its pairs, and $seqs[i].id must be the read's index in that batch, as
 *               bseq_classify leaves it.
 * @param n      number of query sequences
 * @param seqs   query sequences; $seqs[i].seq/sam to be modified after the call
 * @param pes0   insert-size info; if NULL, infer from data; if not NULL, it should be an array with 4 elements,
 *               corresponding to each FF, FR, RF and RR orientation. See mem_pestat() for more info.
 * @param pre    [dedup-reads] this chunk's read-memo pre-pass, already run on these same reads (the
 *               pipeline's read step does), or NULL to run it here. Only read; the caller owns it and
 *               must keep it alive until this returns.
 */
void mem_process_seqs(mem_opt_t *opt, int64_t n_processed,
                      int n, bseq1_t *seqs, const mem_pestat_t *pes0,
                      worker_t &w, const struct read_memo_handoff *pre = NULL);

/* [dedup-reads] Whether mem_process_seqs runs the read-memo pre-pass on an n-read
 * chunk (dedup mode not off or VERIFY set, PE, not --meth, even n > 0). The one
 * gate both mem_process_seqs and the pipeline's read step use, so the read step
 * runs the pre-pass early exactly when mem_process_seqs would use it. */
int mem_read_memo_prepass_eligible(const mem_opt_t *opt, int n);

/* Release the read-memo module scratch at shutdown (after the worker pipeline
 * finishes). Idempotent. */
void mem_readmemo_teardown(void);

/**
 * Align one slice of a pestat cohort: seeding + banded SW only, no pairing.
 *
 * mem_process_seqs() is the single-slice special case of
 * mem_align_cohort_slice() + mem_pair_and_emit_cohort(). Splitting them lets the
 * pipeline read and align a cohort in several smaller pieces -- so the first
 * read of a run does not stall the whole compute pipeline -- while mem_pestat
 * still sees exactly the read set it would have seen for the un-sliced batch.
 * That is what keeps the output byte-identical: seeding and BSW are per-read
 * independent, and read ids come from the global n_processed counter rather
 * than from a position within the batch.
 *
 * @param n_processed global id of this slice's FIRST read (cohort base + offset)
 * @param n           reads in this slice; must be even for paired input so a
 *                    slice boundary never splits a pair
 * @param seqs        this slice's reads (cohort array + offset)
 * @param regs        this slice's alnreg output (cohort regs + the same offset);
 *                    must remain live until mem_pair_and_emit_cohort() runs
 *
 * pes0 is the -I insert-size distribution (NULL when it is inferred). When
 * the slice's SAM does not depend on the rest of the cohort (single-end, or
 * paired-end with pes0), each read is emitted here as it is aligned and
 * mem_pair_and_emit_cohort() skips its SAM pass.
 *
 * w.seqs / w.regs / w.n_processed are saved and restored around the call.
 */
void mem_align_cohort_slice(mem_opt_t *opt, int64_t n_processed,
                            int n, bseq1_t *seqs, mem_alnreg_v *regs,
                            const mem_pestat_t *pes0, worker_t &w);

/**
 * Infer the insert size over a complete cohort, then pair and emit it.
 *
 * Must be called with `w.regs` still pointing at the cohort's base and with
 * every slice's alnregs intact: mem_pestat() reads regs[0..n) to build the
 * insert-size distribution, and worker_sam then consumes and frees them.
 *
 * @param n_processed global id of the cohort's first read
 * @param n           reads in the whole cohort
 * @param seqs        the cohort's contiguous reads
 * @param pes0        insert-size info from -I, or NULL to infer from data
 */
void mem_pair_and_emit_cohort(mem_opt_t *opt, int64_t n_processed,
                              int n, bseq1_t *seqs, const mem_pestat_t *pes0,
                              worker_t &w);


/**
 * Generate CIGAR and forward-strand position from alignment region
 *
 * @param opt    alignment parameters
 * @param bns    Information of the reference
 * @param pac    2-bit encoded reference
 * @param l_seq  length of query sequence
 * @param seq    query sequence
 * @param ar     one alignment region
 *
 * @return       CIGAR, strand, mapping quality and forward-strand position
 */
/* D3 (--meth, PR-5): `meth_orig_query` is the read's ORIGINAL (un-projected)
 * bases (bseq1_t.meth_orig_seq), same orientation/order as `seq`. When non-NULL
 * under --meth, the final CIGAR/NM/MD regen runs the ORIGINAL read against the
 * ORIGINAL reference with the per-hypothesis asymmetric matrix
 * (mem_opt_meth_mat(opt, ar->meth_hypothesis)) so output is native-alphabet.
 * NULL (the default) preserves the legacy symmetric `seq`-vs-ref regen exactly
 * for the non-meth path.
 *
 * `want_md` 0 builds no MD string: the returned cigar holds only the n_cigar
 * ops, so the result must not be passed to anything that reads MD after them
 * (mem_aln2sam). NM, the CIGAR and everything else are unchanged. Only the unit
 * tests pass 0 (the XA entries take mem_reg2aln_core's ops instead); the
 * parameter stays because dropping it changes this function's code. `want_md` 1 (the
 * default) asks for the MD that `opt->md_mode` selects, which under --md none
 * is no MD at all: whether MD bytes follow the ops is recorded nowhere in the
 * returned aln, so a writer must test the same `opt->md_mode != MEM_MD_NONE`
 * before reading them, as mem_aln2sam, mem_aln_to_bam and meth_mem_aln_to_bam
 * do.
 *
 * `mapq_override` supplies the final MAPQ for a mapped record when nonnegative,
 * avoiding the SE estimate when the caller already resolved paired MAPQ.
 * The default (-1) computes MAPQ normally; unmapped records retain MAPQ 0. */
mem_aln_t mem_reg2aln(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                      int l_seq, const char *seq, const mem_alnreg_t *ar,
                      const char *meth_orig_query = NULL, int want_md = 1,
                      int mapq_override = -1);

/* What the global alignment of a region (its CIGAR ops and NM, see mem_reg2aln)
 * depends on besides the read and `opt`: two regions of one read with equal keys
 * get the same ops and NM. mem_core_key returns 0 (no key) for a region whose
 * window is empty or does not lie on one strand. */
typedef struct { int qb, qe, rev, truesc, w, hyp, alt_bw; int64_t rlen, fb; } mem_core_key_t;
int mem_core_key(const bntseq_t *bns, const mem_alnreg_t *ar, mem_core_key_t *k);
int mem_core_key_equal(const bntseq_t *bns, const uint8_t *pac, const mem_core_key_t *x,
                       const mem_core_key_t *y);
/* The global alignment step of mem_reg2aln alone, with no MD: appends region ar's
 * CIGAR ops (before the end-deletion squeeze and the clips) to *ops and returns
 * its NM. mem_gen_alt computes it once per mem_core_key for the XA hits
 * (mem_reg2xa_append). */
int mem_reg2aln_core(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query,
                     const char *query, const mem_alnreg_t *ar, const char *meth_orig_query,
                     std::vector<uint32_t> *ops);
/* Append region ar's XA (or, under -u, XB) entry to *xs from its global-alignment
 * ops and NM (mem_reg2aln_core, or a reused equal-key result): the bytes
 * mem_gen_alt used to write from mem_reg2aln's mem_aln_t, without building one. */
void mem_reg2xa_append(const mem_opt_t *opt, const bntseq_t *bns, int l_query, const mem_alnreg_t *ar,
                       const uint32_t *ops, int n_ops, int NM, kstring_t *xs);


/**
 * Infer the insert size distribution from interleaved alignment regions
 *
 * This function can be called after mem_align1(), as long as paired-end
 * reads are properly interleaved.
 *
 * @param opt    alignment parameters
 * @param l_pac  length of concatenated reference sequence
 * @param n      number of query sequences; must be an even number
 * @param regs   region array of size $n; 2i-th and (2i+1)-th elements constitute a pair
 * @param pes    inferred insert size distribution (output)
 */
void mem_pestat(const mem_opt_t *opt, int64_t l_pac, int n, const mem_alnreg_v *regs,
                mem_pestat_t pes[4]);
/* mem_pestat with the candidate count run on the kt_for pool (n_threads
 * workers, per-thread integer histograms summed). Same pes[] and stderr output
 * as mem_pestat. Call only from the thread that drives kt_for. */
void mem_pestat_par(const mem_opt_t *opt, int64_t l_pac, int n, const mem_alnreg_v *regs,
                    mem_pestat_t pes[4], int n_threads);

void mem_reorder_primary5(int T, mem_alnreg_v *a);

#endif
