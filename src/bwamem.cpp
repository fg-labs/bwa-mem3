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

#include "bwamem.h"
#include "kswv.h"      /* kswv_gap_costs_fit: the 8-bit extension tier's gap bound */
#include "log_int.h"
#include "meth_opts.h"   /* METH_CTX_ALL */
#include "meth_model.h"  /* meth_model_fill_mats */
#include "chain_seed_pool.h"
#include "ext_reverse_copy.h"
#include "chain_window_prefetch.h"
#include "chain_flat_key.h" /* ChainFlat's packed (pos, chain index) sort key */
#include "read_memo.h"     /* --dedup-reads whole-read-pair memoization (Phase 1: measure-only) */
#include "alt_lift.h"      /* --alt-project: mem_alt_project */
#include "meth_xm.h"   /* meth_chem_t for the --meth chemistry default */
#include "FMI_search.h"
#include "smem_dedup.h"
#include "rescue_env.h"   /* the env knob readers (rescue_env_int / _on / _opt_in) */
#include "bam_writer.h"
#include "meth_bam.h"
#include "u8vec_scratch.h"
#include "kvec.h"          /* kvec_t/kv_push/kv_resize used directly below */
#include "grow_capacity.h" /* shared geometric-growth policy for scratch buffers */
#include "pdqsort_wrap.h"
#include "dedup_word_sort.h" /* packed-word sort: dedup permutations and primary marking */
#include <inttypes.h>      /* PRId64 for int64_t fprintf format strings */
#include <errno.h>         /* errno/ERANGE: full-string parse of the dedup env knobs */
#include <strings.h>       /* strcasecmp in mem_opt_parse_meth_tags */
#include <algorithm>       /* std::sort / std::adjacent_find: BWA_MEM3_DEBUG_RIGHT_H0_XCHECK */
#include <atomic>          /* net-cycles auto-dedup controller state */
#include <chrono>          /* net-cycles auto-dedup controller timing */
#include <cmath>           /* std::isfinite: reject nan/inf BWAMEM3_DEDUP_Z */
#include <mutex>           /* BWAMEM3_DUMP_PAIRS append lock; net-cycles Welford state */
#include <string>          /* BWAMEM3_DUMP_PAIRS per-batch row buffer */
#include <vector>          /* per-thread extension lim buffer, sized per align item */

#include "sam_encode.h"
#include "stage_prof.h"
#include "seed_order.h"
#include "simd_dispatch.h"  /* bwamem3_simd_tier: the probe rung's lane-group size */
/* Not including <htslib/sam.h>: its kstring.h shares the KSTRING_H guard
 * with bwa-mem3's. Opaque bam1_t wrappers live in bam_writer.h. */

/* RAII bracket for the SAM/BAM build (stage_prof --profile). Accumulates the
 * calling (compute) thread's CPU time across all of mem_aln2sam's return paths
 * into the per-thread encode accumulator; harvested by kt_for. Zero cost when off. */
namespace { struct SpEncodeScope {
    double t0; bool on;
    SpEncodeScope() : t0(0.0), on(sp_enabled()) { if (on) t0 = sp_thread_cpu(); }
    ~SpEncodeScope() { if (on) sp_encode_add(sp_thread_cpu() - t0); }
}; }

/* The small-integer log table (log_int.h): one object, filled before main. Build this
 * constructor without AVX and keep it out of line to avoid an AVX fault here before
 * main's host-floor check. This protects this initializer only: other translation
 * units' initializers still use the build's ISA flags. log() is unchanged. */
#if defined(__x86_64__) || defined(__i386__)
__attribute__((target("no-avx"), noinline))
#endif
bwa_log_int_tab_t::bwa_log_int_tab_t() { for (int i = 0; i < BWA_LOG_INT_N; ++i) v[i] = log((double) i); }
const bwa_log_int_tab_t bwa_log_int_table;

/* D3 (--meth, PR-5): original-reference pac for XM:Z, set in fastmap.cpp.
 * The meth output path is gated on opt->meth_mode (the chrom map that used to
 * gate it was retired with the f/r output layer). */
const uint8_t *g_meth_orig_pac = NULL;

#include "kbtree.h"

#define chain_cmp(a, b) (((b).pos < (a).pos) - ((a).pos < (b).pos))
KBTREE_INIT(chn, mem_chain_t, chain_cmp)

/* chain_cmp orders chains by .pos ONLY, so chains that share a .pos are a tie
 * whose resolution is left to the kbtree's internal structure. klib derives the
 * B-tree node fan-out from sizeof(mem_chain_t) (kbtree.h), so changing that size
 * changes which chain kb_getp returns at a tie, which regroups seeds and silently
 * moves default (non-meth) output. This guard fails the build if mem_chain_t ever
 * grows again — repack new fields into the existing bitfield word (see bwamem.h),
 * do not append. 48 B is upstream bwa-mem2's size; keeping it preserves bwa-mem2
 * chaining parity. */
static_assert(sizeof(mem_chain_t) == 48,
              "sizeof(mem_chain_t) feeds klib kbtree node fan-out; changing it moves default "
              "output at chain_cmp .pos ties. Repack fields into the bitfield word, don't append.");

/* RAII holder for the per-thread persistent chaining B-tree used in
 * mem_chain_seeds. The tree is init'd once per thread (not once per read) and
 * kb_reset between reads to remove per-read kb_init/kb_destroy malloc churn;
 * this destructor kb_destroy's it at thread exit so the thread_local stays
 * leak-clean under ASan, matching the house-style u8vec_scratch_t. */
namespace {
struct ChnTreeScratch {
    kbtree_t(chn) *t;
    ChnTreeScratch() : t(kb_init(chn, KB_DEFAULT_SIZE + 8)) {} // +8, counters in chain
    ~ChnTreeScratch() { if (t) kb_destroy(chn, t); }
    ChnTreeScratch(const ChnTreeScratch&) = delete;
    ChnTreeScratch& operator=(const ChnTreeScratch&) = delete;
};
} // namespace

/* #309: `w` shares its 32-bit word with kept:2, is_alt:1 and meth_hypothesis:2.
 * Narrowing `w` to make room for something else is the drift this catches --
 * mem_chain_weight() saturates at MEM_CHAIN_W_MAX, so a narrower field would
 * silently start wrapping again. Widening it past the word is caught by the
 * sizeof assert above; this one catches the other direction. */
static_assert(MEM_CHAIN_W_BITS + 2 + 1 + 2 == 32,
              "mem_chain_t's bitfield word is full: w + kept + is_alt + meth_hypothesis must be "
              "exactly 32 bits. If w is narrowed, MEM_CHAIN_W_MAX follows it and mem_chain_weight "
              "keeps saturating correctly -- but re-check that the new max still exceeds any "
              "reachable chain weight (bounded by query length).");

/* The per-read SMEM order (m << 32 | n). mem_collect_smem now sorts through
 * smem_sort_rid_mn_gather (FMI_search.cpp), whose smem_key_lt MUST order identically;
 * test/unit/test_smem_sort_rid_mn.cpp enforces that. ks_introsort_mem_intv1 has
 * no aligner caller left -- it is kept as that test's oracle link target. */
#define intv_lt1(a, b) ((((uint64_t)(a).m) <<32 | ((uint64_t)(a).n)) < (((uint64_t)(b).m) <<32 | ((uint64_t)(b).n)))
KSORT_INIT(mem_intv1, SMEM, intv_lt1)

#define max_(x, y) ((x)>(y)?(x):(y))
#define min_(x, y) ((x)>(y)?(y):(x))

/* Extension retry-ladder rung counts.
 *
 * MAX_BAND_TRY is the exact ladder's, and is upstream's: bwa and bwa-mem2 both define
 * MAX_BAND_TRY 2, score an extension at w = opt->w, retry once at 2*opt->w if the stop
 * test (score unchanged from the previous rung, or max_off < 3w/4) fails there, and then
 * keep the 2w result whatever the test says at 2w. A longer ladder is not a no-op: a pair
 * that fails the test at 2w has a record-setting cell at diagonal offset >= 3w/2, and the
 * wider rungs can then find a different alignment (a gap beyond offset 2w) and always record
 * a wider a->w, which bounds the contained-seed purge, the mem_reg2aln CIGAR band and the
 * mem_patch_reg band. Such a cell needs a*L > o_min + e_min*3w/2 aligned columns, so an
 * extension of >= 157 query bases at the default -w and scoring: 150 bp reads never reach a
 * third rung, longer reads can. The rung count is pinned end to end by
 * test/ladder_rungs_test.sh; test/unit/test_extension_ladder.cpp checks the length bound on
 * a model of the ladder against both scalar kernels.
 *
 * ADAPTIVE_BAND_TRY is the --adaptive-band narrowing ladder's (band_start << i on the
 * 16-bit and scalar tiers). That ladder is not byte-identical by design and needs the extra
 * rungs to climb from its narrow start; its 8-bit tier starts at opt->w and follows the
 * exact ladder, so --adaptive-band stays a no-op on short reads. */
#define MAX_BAND_TRY  2
#define ADAPTIVE_BAND_TRY 4

/* ------------------------------------------------------------------------
 * 8-bit (16-lane) SW safe-envelope gate.
 *
 * The recovered 8-bit kernel `smithWaterman128_8` (and the AVX2/AVX-512 ports)
 * runs an UNSIGNED [0,255] score recurrence and is byte-exact for long reads
 * ONLY inside the envelope below. The decisive constraint is that the per-lane
 * score re-baselining must NEVER fire for an admitted pair: its saturating
 * subtract is not generally lossless (it can zero a still-positive off-diagonal
 * cell, which the recurrence then misreads as the h00==0 local-restart sentinel
 * and truncates a valid alignment — z-drop is a row-level early-exit, not a
 * per-cell guarantee). Held inert, the kernel is a plain exact unsigned SW.
 *
 *   - len1, len2 < MAX_SEQ_LEN8  : slab width + the wide per-row position
 *     side channel are sized MAX_SEQ_LEN8; rows/cols at or beyond it would
 *     run off the slab.
 *   - len1 >= len2 (target >= query) : the gscore (query-end) capture is
 *     byte-identical to scalar only when the query-end column lies on/left of
 *     the main diagonal. See smithWaterman128_8 gscore capture.
 *   - w <= BSW8_MAX_W (= 124)     : the band/position quantities are encoded as
 *     signed-int8 diagonal offsets spanning [-(w+1), w+3] (the band-grow term
 *     `myband+1` and the tail-trim term `index+2`, which reaches w+3). The
 *     positive edge w+3 must fit signed int8, so w <= 124; at w >= 125 it wraps
 *     past +127, the band collapses and lanes die mid-alignment. The default
 *     opt->w = 100 qualifies; the wide-band retry (w = 2*opt->w = 200) does
 *     NOT and falls back to 16-bit.
 *   - zdrop + maxStep <= 253      : zdrop is broadcast into the DP as a byte
 *     (_mm256_set1_epi8), so it must fit one, and the maxStep headroom keeps the
 *     z-drop comparison from wrapping at the top of the range. The DP body AND
 *     the h0-prefix column/row seed (smithWaterman*_8 setup) are both unsigned-
 *     saturating [0,255], and the seed is the raw h0 clamped to uint8 (the old
 *     min(h0, zdrop+1) prefix clamp went away with the re-baseline floor).
 *     maxStep is the largest per-step score increment,
 *     max(w_match, w_ambig, 1) = max(opt->a, 1).
 *   - h0 + min(len1,len2)*a < 255 - maxStep : the MAX ATTAINABLE score (seed
 *     plus an all-match diagonal over the shorter sequence) stays below the byte
 *     ceiling, so no row max can ever reach it. This also bounds h0 from
 *     above, which is why there is no upper h0 gate: the former
 *     h0 <= zdrop + 1 condition existed to zero the removed re-baseline floor
 *     and was dropped in EXT-4 (see bsw8_envelope_ok below).
 *   - h0 >= 0 : the seed byte cannot hold a negative h0 (--meth), and clamping
 *     it to 0 turns the seed's diagonal into a local restart.
 *   - o + e <= 255 for each gap : the kernel broadcasts o + e and e into a byte
 *     (_mm_set1_epi8), so 256 would wrap to 0, a free gap open (the bound mate
 *     rescue's 8-bit kernels use; both take it from kswv_gap_costs_fit).
 *
 * NOTE: minval (= h0 + min(len)*a) decides only between the 16-bit and scalar
 * tiers in sortPairsLenExt; it is NOT the 8-bit tier decision. Pairs failing
 * this envelope fall through to the 16-bit tier, or to the scalar tier when
 * they also fail the 16-bit range check. */
#define BSW8_MAX_W 124                 /* max band: the diagonal-offset encoding spans
                                          [-(w+1), w+3] (band-grow `myband+1`, tail-trim
                                          `index+2` reaching w+3), all int8, so w <= 124.
                                          At w>=125 the positive edge wraps past +127:
                                          the band collapses and lanes die mid-alignment. */
#define BSW8_MAX_ZDROP_STEP 253        /* zdrop is broadcast into the DP as a byte
                                          (_mm256_set1_epi8), so it must fit one, and the
                                          max_step headroom keeps the z-drop comparison from
                                          wrapping: zdrop+max_step <= 253. The DP body AND the
                                          h0-prefix column/row seed in the 8-bit wrappers are
                                          both unsigned-saturating [0,255], and the seed is the
                                          raw h0 clamped to uint8. NOTE: the 253 value dates from
                                          the re-baseline era, where it also kept
                                          255-max_step > zdrop+1; with re-baseline gone that
                                          second role is moot, so this bound is now conservative
                                          rather than tight. See smithWaterman128_8 h0-prefix seed. */

int bsw8_envelope_ok(int len1, int len2, int w, int score_a, int zdrop, int h0,
                     int o_del, int e_del, int o_ins, int e_ins)
{
    /* Dev A/B hook: BWAMEM3_DISABLE_BSW8=1 forces every pair off the 8-bit path
     * onto the 16-bit (then scalar) buckets. Used to validate that the 8-bit
     * kernel is byte-identical to the 16-bit reference in the full pipeline
     * (diff the SAM with vs without). Off by default. The function-local static
     * with a non-trivial initializer gets C++11 thread-safe one-time init, so the
     * getenv runs exactly once even under the OpenMP/pthread worker fan-out (a
     * plain `static int x = -1; if (x<0) x = ...;` would be a data race). */
    static const int disable = []() {
        const char *e = getenv("BWAMEM3_DISABLE_BSW8");
        return (e && atoi(e)) ? 1 : 0;
    }();
    if (disable) return 0;
    /* 64-bit math: len < MAX_SEQ_LEN8 and a small score_a keep these tiny in
     * practice, but compute the bounds in int64_t so a pathological scoring
     * parameter cannot wrap an int and admit a pair the guards would reject. */
    int64_t max_step = score_a > 1 ? (int64_t)score_a : 1;   /* max(w_match, w_ambig, 1) */
    int64_t shorter  = len1 < len2 ? (int64_t)len1 : (int64_t)len2;
    /* Max attainable SW score: seed h0 plus an all-match diagonal over the
     * shorter sequence. Must stay strictly below the byte ceiling 255 - max_step
     * so no row max can ever reach it; that alone makes the kernel an exact
     * unsigned [0,255] SW, and since h0 <= max_score it also bounds the seed
     * byte from above; h0 >= 0 below bounds it from below. */
    int64_t max_score = (int64_t)h0 + shorter * (int64_t)score_a;
    return len1 < MAX_SEQ_LEN8 && len2 < MAX_SEQ_LEN8 &&
           /* target (rows, len1) >= query (cols, len2). The re-baseline 8-bit
            * kernel's gscore (query-end score) is byte-identical to scalar ONLY
            * when the query-end column (len2-1) lies on or left of the main
            * diagonal, i.e. len1 >= len2. When len2 > len1 the query end is
            * off-diagonal to the right, where the re-baseline saturating-subtract
            * zeroes those low-scoring cells (they sit >zdrop below the row max),
            * the band trims them, and gscore is lost. Such pairs (rare: only when
            * the reference window is shorter than the read segment, e.g. at contig
            * edges) route to the 16-bit tier, which has no re-baseline and is
            * byte-identical for them. See smithWaterman128_8 gscore capture. */
           len1 >= len2 &&
           w <= BSW8_MAX_W &&
           zdrop + max_step <= BSW8_MAX_ZDROP_STEP &&
           /* EXT-4: the former `h0 <= zdrop + 1` gate has been dropped. It was
            * introduced to force the per-lane re-baseline floor B0 = max(0, h0 -
            * (zdrop+1)) to zero; that re-baseline machinery was removed (the 8-bit
            * DP is now a plain unsigned [0,255] SW), so h0's only remaining
            * constraint is that the seed byte fit a uint8: from above by the
            * max_score bound below (h0 <= max_score < 255 - max_step), from below
            * by h0 >= 0. A second,
            * subtler role — bounding the seed against the z-drop horizon so a
            * high-h0 lane does not z-drop before its row max builds up — was fixed
            * in the kernel by #273 (correct 8-bit z-drop/seed clamp at high seed
            * scores). getScores8 is now byte-identical to scalarBandedSWA across
            * the newly-admitted h0 > zdrop+1 region for the default, moderate, and
            * harsh scoring sweeps (see test/bandedswa_high_h0_zdrop_test.cpp).
            * Admitting these pairs moves ~7.41% of Illumina extension pairs from
            * the 8-lane 16-bit tier to the 16-lane 8-bit tier. */
           max_score < 255 - max_step &&
           /* A negative h0 (--meth rescores the seed in original space) has no
            * byte: the kernels clamp it to 0, which their recurrence reads as a
            * local restart on the seed's diagonal, while scalar and 16-bit carry
            * it. With a match score above 1, h0 in (-a, 0) then lets those start
            * a positive diagonal that the 8-bit kernel cannot, so the pair goes
            * to 16-bit (test/bandedswa_negative_h0_test.cpp). */
           h0 >= 0 &&
           kswv_gap_costs_fit(o_ins, e_ins, o_del, e_del, /*use8=*/true);
}

/* Whether the 16-bit extension kernels can take a gap of open o and extend e on a pair seeded at h0.
 * The bound comes from the 128-bit kernel (bandedSWA.cpp's SSE2/NEON MAIN_CODE16_CORE, which runs on
 * arm64; mem refuses the x86 tiers below AVX2 that also build it). It opens a gap from a diagonal
 * score as low as min(h0, 1) + INT8_MIN (a live predecessor scores at least 1, the first cell's is
 * h0, which --meth can make negative, and a matrix entry is an int8) by subtracting o + e in a
 * wrapping int16, so that must not pass INT16_MIN: past it the gap opens near INT16_MAX. The AVX2
 * and AVX-512BW kernels floor the diagonal at 0 and open gaps with a saturating subtraction, but
 * their extends and first row and column are signed int16, wrong once a cost passes INT16_MAX; this
 * bound keeps o + e below that too, so one rule serves every tier. Pairs whose gaps do not fit go to
 * the scalar tier. */
static inline bool bsw16_gap_fits(int o, int e, int h0)
{
    return (int64_t)(h0 < 1 ? h0 : 1) + INT8_MIN - ((int64_t)o + e) >= INT16_MIN;
}

/* The extension tier a pair takes: 0 (8-bit) when bsw8_envelope_ok holds, else 1 (16-bit) when its
 * lengths and minval (= h0 + min(len1, len2)*a) fit the 16-bit range and both gaps fit it
 * (bsw16_gap_fits), else 2 (scalar). sortPairsLenExt partitions on it and the BWAMEM3_UGP_PROFILE
 * histograms in stage_seed_extension read it, so the two share one rule. */
static inline int ext_pair_tier(const SeqPair &sp, int score_a, int w, int zdrop,
                                int o_del, int e_del, int o_ins, int e_ins)
{
    if (bsw8_envelope_ok(sp.len1, sp.len2, w, score_a, zdrop, sp.h0, o_del, e_del, o_ins, e_ins))
        return 0;
    const int64_t minval = (int64_t)sp.h0 + (int64_t)min_(sp.len1, sp.len2) * (int64_t)score_a;
    if (sp.len1 < MAX_SEQ_LEN16 && sp.len2 < MAX_SEQ_LEN16 && minval >= 0 && minval < MAX_SEQ_LEN16 &&
        bsw16_gap_fits(o_del, e_del, sp.h0) && bsw16_gap_fits(o_ins, e_ins, sp.h0))
        return 1;
    return 2;
}

/* ---------------------------------------------------------------------------
 * BWAMEM3_DUMP_PAIRS=<path>: record the extension pairs handed to the banded-SW
 * batch, one TSV row per SeqPair: len1, len2, h0, w, tier (8 | 16 | 1).
 *
 * Why this exists: the shape of an extension problem is defined by seeding and
 * chaining, so it cannot be recovered from an alignment record after the fact —
 * a BAM says where a read landed, not which DP problems were posed to get it
 * there. Anything that needs to reproduce a representative extension workload
 * (benchmarks, kernel harnesses) has to observe the pairs here.
 *
 * The recorded tier is the routing decision this build actually made, which
 * lets an external mirror of bsw8_envelope_ok() be checked against ground truth
 * rather than against a re-reading of the rule.
 *
 * Off by default and inert when off: one getenv behind a function-local static
 * (C++11 thread-safe init, so the OpenMP/pthread fan-out cannot race it), and
 * the per-batch buffer is only touched when armed. Rows are buffered per batch
 * and appended under a lock — a batch is thousands of pairs of DP work, so the
 * contention is irrelevant next to what it is measuring.
 * ------------------------------------------------------------------------- */
static FILE *bsw_dump_fp(void)
{
    static FILE *fp = []() -> FILE * {
        const char *path = getenv("BWAMEM3_DUMP_PAIRS");
        if (!path || !*path) return NULL;
        FILE *f = fopen(path, "w");
        if (!f) {
            fprintf(stderr, "[bsw-dump] cannot open '%s' for writing; dump disabled\n", path);
            return NULL;
        }
        fprintf(f, "len1\tlen2\th0\tw\ttier\n");
        return f;
    }();
    return fp;
}

static inline bool bsw_dump_armed(void) { return bsw_dump_fp() != NULL; }

static inline void bsw_dump_pair(std::string &buf, const SeqPair &sp, int w, int tier)
{
    char line[64];
    int n = snprintf(line, sizeof line, "%d\t%d\t%d\t%d\t%d\n",
                     sp.len1, sp.len2, sp.h0, w, tier);
    if (n > 0) {
        /* snprintf returns the would-be length; cap to what actually landed in
         * `line` so append never over-reads the stack buffer on truncation. */
        if ((size_t)n >= sizeof line) n = (int)(sizeof line - 1);
        buf.append(line, (size_t)n);
    }
}

static void bsw_dump_flush(std::string &buf)
{
    if (buf.empty()) return;
    static std::mutex &mtx = *new std::mutex;   /* never destroyed (utils.h, err_fatal_quick) */
    FILE *fp = bsw_dump_fp();
    if (!fp) return;   /* defensive: fp is non-null whenever dumping is armed */
    {
        std::lock_guard<std::mutex> lock(mtx);
        fwrite(buf.data(), 1, buf.size(), fp);
    }
    buf.clear();
}

            int tcnt = 0;
/********************
 * Filtering chains *
 ********************/

#define chn_beg(ch) ((ch).seeds->qbeg)
#define chn_end(ch) ((ch).seeds[(ch).n-1].qbeg + (ch).seeds[(ch).n-1].len)

#define flt_lt(a, b) ((a).w > (b).w)
KSORT_INIT(mem_flt, mem_chain_t, flt_lt)

/* Chain-geometry adaptive band (--adaptive-band). Start the banded-SW tight at
 * opt->band_start on the 16-bit and scalar (long-extension) tiers; carry each
 * pair's chain_band (= its chain's seed diagonal spread, capped at opt->w = the
 * implied inter-seed indel). ACCEPT_PAIR gates the score/max_off "converged"
 * accepts on w >= chain_band, so a pair whose chain implies a larger indel keeps
 * retrying to that band while a diagonal-hugging pair (chain_band=0) accepts in
 * one tight pass. The 8-bit tier stays at opt->w (its int8 diagonal encoding caps
 * at 127, and short extensions are sub-band so gain nothing). tight_band keeps its
 * ungapped-estimate accept-early role on this ladder's narrowing tiers only (see
 * ACCEPT_PAIR).
 * band_start<=0 with band_cert off: INIT_W==opt->w and ACCEPT_PAIR reduces to the original
 * full-width condition -> byte-identical.
 *
 * NOTE: the DEFAULT is now the sound band_cert path below (band_cert=1), which narrows to
 * ADAPTIVE_BAND_START and is byte-identical via a per-pair certificate. This band_start path is
 * the separate opt-in AGGRESSIVE narrowing selected by --adaptive-band / --fast (band_cert=0),
 * which trades byte-identity for more speed via the max_off "converged" heuristic above. */
/* ------------------------------------------------------------------------
 * Sound (byte-identical) adaptive extension band  [opt->band_cert, default on]
 *
 * Runs one narrow probe at ADAPTIVE_BAND_START and finalizes only the pairs it can
 * PROVE are already optimal there; every other pair falls through to the standard
 * ceiling ladder and is scored exactly as the non-adaptive path scores it. So the
 * output is bit-for-bit identical to a full-width extension, while the proven-narrow
 * pairs skip the wide DP.
 *
 * Certificate: a gapped alignment reaching diagonal offset d costs >= o_min + d*e_min,
 * so its best possible score is h0 + min_len*a - o_min - d*e_min. That can tie-or-beat
 * the achieved score S only for d <= floor((h0 + min_len*a - o_min - S)/e_min) =: d_max.
 * If the width-w band covers every such offset (w >= d_max) no tying/better alignment
 * exists beyond w -> the width-w cell set (hence the optimal score) matches the ceiling.
 * Recall of the optimal score is 100% by construction. */
static inline bool band_cert_ok(int S, int h0, int len1, int len2, int w, const mem_opt_t *opt) {
    int min_len = len1 < len2 ? len1 : len2;
    int o_min = opt->o_del < opt->o_ins ? opt->o_del : opt->o_ins;
    int e_min = opt->e_del < opt->e_ins ? opt->e_del : opt->e_ins;
    if (e_min <= 0) return false;
    long num = (long)h0 + (long)min_len * opt->a - o_min - (long)S;
    if (num < 0) return true;                 /* no gapped alt can even tie */
    long d_max = num / e_min;                  /* largest offset that could tie/beat S */
    return (long)w >= d_max;                   /* band covers all tying offsets */
}
/* Rung count: narrowing tiers (init_w < opt->w) get one extra rung so the narrow probe
 * sits ahead of the full ceiling ladder [opt->w, 2w]. */
static inline int band_cert_nband(int init_w, const mem_opt_t *opt) {
    return (init_w < opt->w) ? MAX_BAND_TRY + 1 : MAX_BAND_TRY;
}
/* Width per rung: narrowing tiers -> [init_w, opt->w, 2w]; already-wide tiers ->
 * the standard ladder [opt->w, 2w]. */
static inline int32_t band_cert_width(int init_w, int i, const mem_opt_t *opt) {
    if (init_w < opt->w) return (i == 0) ? (int32_t)init_w : (int32_t)(opt->w << (i - 1));
    return (int32_t)(opt->w << i);
}
/* Accept: at the narrow probe (w < opt->w) finalize only on the certificate AND the clip
 * guard (the pair must reach the query end within the clip penalty of the local max, so a
 * band-truncated gscore cannot drive the clip-vs-extend choice at bwamem.cpp's clip
 * branch). Uncertified pairs fall to w >= opt->w and use the standard ceiling-ladder
 * accept clause -> identical to the non-adaptive path.
 *
 * GAP2 (the "restore" at each retry site): before this accept test the caller runs
 * `prev = a->score; a->score = sp->score;`, so the narrow probe overwrites a->score with
 * the width-w0 score. For a pair that fails to certify here, the retry loops restore
 * `a->score = prev` so the opt->w rung reads the pre-probe a->score as its `prev` -- exactly
 * what the non-adaptive ladder reads -- and the `score == prev` converged-accept fires
 * identically. The narrow rung writes no other a->* field before acceptance, so restoring
 * a->score fully un-pollutes the ladder. */
static inline bool band_cert_accept(int sc, int pv, int mo, int w, int i, int nband,
                                    const SeqPair *sp, const mem_opt_t *opt) {
    if (w < opt->w) {
        /* Left extensions clip on pen_clip5, right on pen_clip3; this accept is shared by both
         * directions, so guard with the smaller penalty -> the strictest threshold, which can only
         * under-certify (widen), never wrongly certify, under an asymmetric -L. */
        int pen_clip = opt->pen_clip5 < opt->pen_clip3 ? opt->pen_clip5 : opt->pen_clip3;
        /* Anchor the certificate on S - pen_clip, not S. band_cert_ok(S) alone only proves the
         * LOCAL max S (and its qle/tle) is band-invariant; a certified branch-B pair, however,
         * finalizes with the query-END gscore VALUE and gtle (truesc = gscore, rb -= gtle). Those
         * are a max over the last query row and can still grow when the band widens -- unless we
         * prove no out-of-band cell reaches even S - pen_clip. Since an accepted pair has
         * gscore > S - pen_clip (branch B), certifying at S - pen_clip forces every out-of-band
         * cell (incl. last-row) below the narrow gscore, so gscore's value, gtle, AND the
         * clip-vs-extend decision (threshold S - pen_clip5/pen_clip3 >= S - pen_clip) are all
         * band-invariant. This subsumes the old separate clip guard's soundness role. */
        if (!band_cert_ok(sc - pen_clip, sp->h0, sp->len1, sp->len2, w, opt)) return false;
        return sp->gscore > 0 && sp->gscore > sc - pen_clip;
    }
    /* No tight_band early-accept here (see ACCEPT_PAIR). At w >= opt->w this is exactly
     * the full-width ladder's stop clause, so the certified path is byte-identical to it by
     * construction: both run the same rungs and stop on the same test. On this path
     * tight_band is not a stop input; the certified probe rung keys its buckets on
     * probe_band and finalizes on band_cert_ok, not on either band. */
    return (i + 1 == nband) || (sc == pv || mo < ((w >> 1) + (w >> 2)));
}
static inline int band_cert_mat_max(const int8_t *mat) {
    int mx = mat[0];
    for (int k = 1; k < 25; ++k) if (mat[k] > mx) mx = mat[k];
    return mx;
}
/* Runtime safety envelope for the certified adaptive band.
 *
 * band_cert_ok proves the OPTIMAL SCORE (and, with the S - pen_clip anchor, the
 * accepted pair's gscore value / gtle / clip decision) is band-invariant. It does
 * NOT bound the extension kernel's early-termination CONTROL FLOW: the zdrop break,
 * the all-zero-row (m==0) break, and the band-edge shrink read cells (out-of-band,
 * and in-band cells near the edge whose out-of-band neighbours differ between a
 * narrow and a wide run) that the certificate does not pin. In principle the narrow
 * probe and the full-width run can therefore terminate at different rows and report
 * a different gscore/gtle. On real reads this does not manifest even far from
 * default parameters, but it is only PROVABLY absent inside a parameter envelope
 * where those heuristics cannot diverge; outside it we fall back to the exact
 * full-width ladder (byte-identical for any -d/-L/-O/-E/-A/-B).
 *
 * Each condition is conservative -- it can only DISABLE the probe, never wrongly
 * enable it -- and default parameters are inside the envelope (so this is a no-op
 * at defaults and the ~3% win is preserved):
 *   - e_min > 0                                 division guard.
 *   - max(mat) <= opt->a                        the certificate uses opt->a as the
 *       per-column ceiling (num = h0 + min_len*a - ...); a custom or meth matrix
 *       scoring above a would break that bound. opt->a >= max(mat) keeps it a valid
 *       (conservative) ceiling, so band_cert_ok needs no matrix argument.
 *   - max(pen_clip5,pen_clip3) < o_min + e_min  no gapped path can reach within a
 *       clip penalty of the local max, closing the clip/gtle tie channel on either
 *       extension direction.
 *   - zdrop > o_min + (2*w0+1)*e_max + w0*a      a certified pair wastes <= w0*e_min
 *       and its optimal excursion is <= w0; this bounds the running-max lead an
 *       out-of-band cell can give the wide run, so neither run can zdrop where the
 *       other survives. Default zdrop=100 clears the default bound of 67.
 *   - (opt->w>>1)+(opt->w>>2) > w0 + 1 + (opt->a-1)/e_min   a certified pair finalizes
 *       at the narrow rung with a->w = max(a->w_init=opt->w, w0) = opt->w. The full-width
 *       ladder must reach the same a->w, i.e. accept the pair at its first rung (w=opt->w)
 *       via the max_off heuristic max_off < (w>>1)+(w>>2). max_off advances only on a cell
 *       that beats the running max (bandedSWA.cpp: `if (m > max) max_off = max(max_off,
 *       |mj-i|)`), and that running max is propped by the optimal path itself; combined
 *       with the certificate bounding gains, every record-setting offset on the wide run
 *       is < w0 + 1 + (a-pen_clip-1)/e_min <= w0 + 1 + (a-1)/e_min. Requiring the rung
 *       threshold to exceed that guarantees rung-1 acceptance, so a->w converges on both
 *       paths (else it would diverge -- opt->w vs a widened value -- feeding mem_patch_reg
 *       / mem_reg2aln). A within-w0 pair meets it at defaults; a custom small -w
 *       (opt->w ~ 21..26) or a large -A can fail it, and we fall back to the exact ladder.
 *       Default opt->w=100, a=1 -> 75 > 21. */
/* Envelope check at an arbitrary probe width w0. The two w0-dependent conditions (the
 * zdrop margin and the a->w first-rung-accept condition) TIGHTEN monotonically as w0 grows,
 * so `_w(opt, W) == 1` implies `_w(opt, W') == 1` for every W' <= W. The startup gate below
 * evaluates this at w0 = ADAPTIVE_BAND_START = 20; the certified probe rung re-evaluates it
 * at each wider bucket ceiling (Gate B) so it may only route a pair to a wider band when the
 * control-flow envelope still provably holds AT that band. The parameter-only conditions
 * (e_min>0, a_max<=a, pen_clip<o_min+e_min) are w0-independent and carry over unchanged. */
static int mem_band_cert_params_safe_w(const mem_opt_t *opt, int w0) {
    int o_min = min_(opt->o_del, opt->o_ins);
    int e_min = min_(opt->e_del, opt->e_ins);
    int e_max = max_(opt->e_del, opt->e_ins);
    int pen_clip_max = max_(opt->pen_clip5, opt->pen_clip3);
    if (e_min <= 0) return 0;
    int a_max = band_cert_mat_max(opt->mat);
    if (opt->meth_mode) {
        a_max = max_(a_max, max_(band_cert_mat_max(opt->mat_ot), band_cert_mat_max(opt->mat_ob)));
    }
    if (a_max > opt->a) return 0;
    if (pen_clip_max >= o_min + e_min) return 0;
    long zmargin = (long)o_min + (long)(2 * w0 + 1) * e_max + (long)w0 * opt->a;
    if ((long)opt->zdrop <= zmargin) return 0;
    if ((opt->w >> 1) + (opt->w >> 2) <= w0 + 1 + (opt->a - 1) / e_min) return 0;
    return 1;
}
int mem_band_cert_params_safe(const mem_opt_t *opt) {
    return mem_band_cert_params_safe_w(opt, ADAPTIVE_BAND_START);
}
/* An --adaptive-band tier that actually starts below opt->w (its 8-bit tier starts at
 * opt->w and follows the exact ladder). Only this ladder gets ADAPTIVE_BAND_TRY rungs and
 * the tight-band stop (see ACCEPT_PAIR). */
#define ADAPTIVE_NARROWING(init_w) (opt->band_start > 0 && (init_w) < opt->w)
/* Rungs per ladder: the certified ladder's count; ADAPTIVE_BAND_TRY on an --adaptive-band
 * narrowing tier; upstream's MAX_BAND_TRY everywhere else. */
#define BAND_NBAND(init_w) (opt->band_cert ? band_cert_nband((init_w), opt) \
                            : (ADAPTIVE_NARROWING(init_w) ? ADAPTIVE_BAND_TRY : MAX_BAND_TRY))
#define BAND_WIDTH(init_w,i) (opt->band_cert ? band_cert_width((init_w), (i), opt) : ((int32_t)((init_w) << (i))))
#define INIT_W(w) (opt->band_cert ? min_(ADAPTIVE_BAND_START, (w)) \
                   : (opt->band_start > 0 ? min_(opt->band_start, (w)) : (w)))
/* The band_cert branch does not consult chain_band (cb): cb only gates the
 * aggressive band_start narrowing, and band_cert is mutually exclusive with it
 * -- band_cert=1 implies band_start=0 (the default), while --adaptive-band/--fast
 * set band_start>0 AND band_cert=0. No CLI path enables both, so cb has no role
 * under the certificate; band_cert_accept is a pure per-pair proof + clip guard.
 *
 * Implicit captures (like the sibling INIT_W/BAND_WIDTH macros): ACCEPT_PAIR reads
 * `opt`, `sp`, and `init_w` from the calling scope in addition to its parameters --
 * every retry-loop call site has all three in scope with those exact names. */
/* Tight-band stop. ungapped_analyze's tight_band (tb) proves that no alignment at a
 * diagonal offset >= tb scores above the ungapped walk. That is score-sound, but it pins
 * neither the kernel's early-termination control flow at a wider rung (zdrop, the
 * all-zero-row break and the band-edge shrink, hence qle/tle/gscore/gtle) nor the band
 * width the ladder records as a->w, which bounds the contained-seed purge and feeds
 * mem_patch_reg and mem_reg2aln. Neither is provable at default parameters: the certified
 * probe's control-flow envelope needs zdrop > o_min + (2w+1)*e_max + w*a, ~307 at
 * w = opt->w = 100 against the default 100. Stopping at w = 100 where the full ladder
 * went on to w = 200 recorded a->w = 100 and changed XS on a 306 bp read.
 *
 * So the exact ladders -- band_cert (band_cert_accept) and band_cert off with
 * band_start <= 0 -- never stop on tb. They apply the full-width stop test at every rung
 * and are byte-identical to the full-width ladder by construction.
 *
 * The stop survives only on the --adaptive-band ladder's narrowing tiers (band_start > 0
 * and init_w < opt->w). That ladder is not byte-identical by design and already stops on
 * the chain_band-gated score/max_off heuristic, so the tb bound is a better-founded stop
 * than the one it takes. Its 8-bit tier starts at opt->w and is otherwise the exact
 * ladder (chain_band <= opt->w), so the stop is dropped there as well, which keeps
 * --adaptive-band a no-op on short reads. */
#define ACCEPT_PAIR(sc,pv,mo,w,tb,cb,i) \
    (opt->band_cert \
      ? band_cert_accept((sc),(pv),(mo),(w),(i),band_cert_nband(init_w,opt),sp,opt) \
      : ((i)+1==BAND_NBAND(init_w) || \
         (ADAPTIVE_NARROWING(init_w) && (tb)>0 && (w)>=(tb)) || \
         (((sc)==(pv) || (mo) < ((w)>>1)+((w)>>2)) && (opt->band_start <= 0 || (w) >= (cb)))))
//------------------------------------------------------------------
// Alignment: Construct the alignment from a chain *

static inline int cal_max_gap(const mem_opt_t *opt, int qlen)
{
    // Guard a zero gap-extension penalty: the double/int divide would be
    // inf/NaN and the (int) cast is UB (arch-divergent: INT_MIN on x86-64,
    // saturate on aarch64), giving different seed windows for the same command
    // line. Treat a non-positive penalty as an unbounded gap (opt->w<<1, the
    // clamp below), matching band_cert_ok / mem_band_cert_params_safe_w. -E is
    // also rejected at parse (fastmap.cpp); this is defense in depth.
    //
    // The product is formed in double, not int: qlen*a overflows int for a large
    // -A (which has no range check), and each term is clamped to the 2w cap
    // before the (int) cast so an out-of-range value cannot be UB either. For
    // every qlen*a that fits an int the result is the same as the int form.
    const double cap = (double)(opt->w << 1);
    double t_del = opt->e_del > 0 ? ((double)qlen * opt->a - opt->o_del) / opt->e_del + 1. : cap;
    double t_ins = opt->e_ins > 0 ? ((double)qlen * opt->a - opt->o_ins) / opt->e_ins + 1. : cap;
    int l_del = t_del >= cap ? opt->w<<1 : (t_del <= 1. ? 1 : (int)t_del);
    int l_ins = t_ins >= cap ? opt->w<<1 : (t_ins <= 1. ? 1 : (int)t_ins);

    int l = l_del > l_ins? l_del : l_ins;
    l = l > 1? l : 1;
    return l < opt->w<<1? l : opt->w<<1;
}

/* The proof envelope of the contained-seed extension skip.
 *
 * The two-wave skip purges a deferred seed s only when the real post-extension
 * containment test (pe18_seed_in_container) confirms s against the alnreg of
 * its longest same-diagonal container c, which always sits at an earlier slot
 * than s when it is consulted. The reference path (flag off) instead decides s
 * in Pass 3, against the alnregs Pass 3 has KEPT so far. The two agree when c
 * is kept. When Pass 3 has PURGED c, it did so because some kept alnreg X
 * PE18-contains c, and the skip is exact only if X then also PE18-contains s.
 * The rectangle test and the seedlen0 test carry over trivially (s lies inside
 * c on the same diagonal and is shorter). The diagonal test does not: it
 * compares the same diagonal offset against w = min(cal_max_gap(d), X->w),
 * where d is the distance from X's edge, and that distance is LARGER for s
 * than for c on both sides. So the purge of s follows from the purge of c
 * exactly when cal_max_gap is non-decreasing in d -- the whole envelope. It is
 * scoring-independent otherwise and holds for every read length, -w, -L, -d,
 * -T, preset, and both --compat targets.
 *
 * cal_max_gap's terms are ((d*a - o)/e + 1) clamped to [1, 2w] (e > 0; a
 * non-positive e gives the constant 2w), so it is non-decreasing whenever the
 * match score a is non-negative. A negative -A is the only scoring outside the
 * envelope. There the two-wave path is disabled here (the driver reads this,
 * not the flag), so the flag can never make the aligner unsound; main_mem only
 * reports it. */
int mem_skip_contained_ext_sound(const mem_opt_t *opt)
{
    return opt->a >= 0;
}

/* BWA3_CHAIN_STATS=1: count how the chaining / Pass-3 fast paths resolved, and
 * print the totals once at exit. Measurement only (output is identical armed or
 * not), inert unless armed: each counter is one predictable branch on a cached
 * bool. It exists so a regression test can prove a rare path -- the Pass-3 index
 * falling back to its linear scan, a read falling back to the original scan --
 * actually ran, instead of passing because the fixture never reached it. */
static inline bool chain_stats_on(void)
{
    static const bool on = []() {
        const char *e = getenv("BWA3_CHAIN_STATS");
        return e && *e && !(e[0] == '0' && e[1] == '\0');
    }();
    return on;
}
enum ChainStat {
    CHS_P3_READS,          /* reads whose Pass 3 started on the kept-set index */
    CHS_P3_FALLBACK_READS, /* ... and fell back to the original scan mid-read */
    CHS_P3_BUCKET_WALKS,   /* index queries answered by walking hash buckets */
    CHS_P3_LINEAR_SCANS,   /* index queries answered by scanning every member: the
                            * candidate range spans too many buckets */
    CHS_P3_SMALL_SCANS,    /* ... over a narrower range, because the set was too small
                            * to have been hashed (P3KeptIndex::SMALL_N) */
    CHS_P3_HEAD_DUPS,      /* buckets skipped because their head slot was walked */
    CHS_FLAT_READS,        /* reads chained entirely on the flat index */
    CHS_FLAT_DECLINED_TIE, /* reads the flat index handed to the kbtree: equal key */
    CHS_FLAT_DECLINED_CAP, /* ... : more chains than BWA3_CHAIN_FLAT_CAP, or a seed
                            * position outside [0, 2^43) (unreachable on real genomes) */
    CHS_CONTAINED_DEFERRED, /* seeds the contained-seed skip deferred past the main batch */
    CHS_CONTAINED_PURGED,   /* ... of which the containment test purged (SW skipped) */
    CHS_CONTAINED_EXTENDED, /* ... of which it did not, so they ran in the second batch */
    CHS_STAGED_DEFERRED,    /* seeds the staged extension held back from the main batch */
    CHS_STAGED_PURGED,      /* ... of which Pass 3 purged without their being extended */
    CHS_STAGED_LATE,        /* seeds extended in a second batch, for a read Pass 3 paused on */
    CHS_STAGED_BATCHES,     /* second extension batches run */
    CHS_STAGED_FULL_READS,  /* reads paused because a kept alnreg had no bounds */
    CHS_STAGED_HASH_CHAINS, /* chains whose seen-diagonal test moved to the hash set */
    CHS_N
};
static std::atomic<uint64_t> g_chain_stats[CHS_N];
/* The chain-count cap ChainFlat::cap() resolved (after any clamp), printed as
 * flat_cap; -1 until the first read is chained. */
static std::atomic<int> g_chain_flat_cap{-1};
static inline void chain_stat(ChainStat k)
{
    if (chain_stats_on()) g_chain_stats[k].fetch_add(1, std::memory_order_relaxed);
}
static struct ChainStatsDumper {
    ~ChainStatsDumper() {
        if (!chain_stats_on()) return;
        fprintf(stderr, "[chain-stats] p3_reads=%llu p3_fallback_reads=%llu p3_bucket_walks=%llu "
                "p3_linear_scans=%llu p3_small_scans=%llu p3_head_dups=%llu flat_reads=%llu flat_declined_tie=%llu "
                "flat_declined_cap=%llu contained_deferred=%llu contained_purged=%llu "
                "contained_extended=%llu staged_deferred=%llu staged_purged=%llu staged_late=%llu "
                "staged_batches=%llu staged_full_reads=%llu staged_hash_chains=%llu flat_cap=%d\n",
                (unsigned long long)g_chain_stats[CHS_P3_READS].load(),
                (unsigned long long)g_chain_stats[CHS_P3_FALLBACK_READS].load(),
                (unsigned long long)g_chain_stats[CHS_P3_BUCKET_WALKS].load(),
                (unsigned long long)g_chain_stats[CHS_P3_LINEAR_SCANS].load(),
                (unsigned long long)g_chain_stats[CHS_P3_SMALL_SCANS].load(),
                (unsigned long long)g_chain_stats[CHS_P3_HEAD_DUPS].load(),
                (unsigned long long)g_chain_stats[CHS_FLAT_READS].load(),
                (unsigned long long)g_chain_stats[CHS_FLAT_DECLINED_TIE].load(),
                (unsigned long long)g_chain_stats[CHS_FLAT_DECLINED_CAP].load(),
                (unsigned long long)g_chain_stats[CHS_CONTAINED_DEFERRED].load(),
                (unsigned long long)g_chain_stats[CHS_CONTAINED_PURGED].load(),
                (unsigned long long)g_chain_stats[CHS_CONTAINED_EXTENDED].load(),
                (unsigned long long)g_chain_stats[CHS_STAGED_DEFERRED].load(),
                (unsigned long long)g_chain_stats[CHS_STAGED_PURGED].load(),
                (unsigned long long)g_chain_stats[CHS_STAGED_LATE].load(),
                (unsigned long long)g_chain_stats[CHS_STAGED_BATCHES].load(),
                (unsigned long long)g_chain_stats[CHS_STAGED_FULL_READS].load(),
                (unsigned long long)g_chain_stats[CHS_STAGED_HASH_CHAINS].load(),
                g_chain_flat_cap.load());
    }
} g_chain_stats_dumper;

/* Per-thread memo of cal_max_gap over query lengths (byte-identical). The window
 * derivation and the containment check (pe18_seed_in_container) in
 * mem_chain2aln_across_reads_V2 call cal_max_gap twice per seed tested, but its argument
 * is always a query length in [0, l_query] and its result depends only on that and on the
 * opt fields cal_max_gap reads above. So tabulate it once per thread for every length a
 * batch can ask for; each entry is the value cal_max_gap itself returned. Kept beside
 * cal_max_gap so that its key -- exactly the fields cal_max_gap reads -- is edited with
 * it: a new input to cal_max_gap must be added to key() below. */
struct CalMaxGapMemo {
    std::vector<int> tab;
    int k[6] = {0, 0, 0, 0, 0, -1};   /* -1: no key yet (w is never negative) */

    static void key(const mem_opt_t *opt, int out[6]) {
        out[0] = opt->a; out[1] = opt->o_del; out[2] = opt->e_del;
        out[3] = opt->o_ins; out[4] = opt->e_ins; out[5] = opt->w;
    }
    /* Make every length in [0, max_qlen] a table hit for opt's scoring. */
    void prepare(const mem_opt_t *opt, int max_qlen) {
        int nk[6];
        key(opt, nk);
        if (memcmp(nk, k, sizeof(nk)) != 0) { tab.clear(); memcpy(k, nk, sizeof(nk)); }
        for (int q = (int)tab.size(); q <= max_qlen; ++q) tab.push_back(cal_max_gap(opt, q));
    }
    /* cal_max_gap(opt, qlen), where opt is the scoring prepare() last saw. A length
     * outside the table (not reachable for a seed inside its read) is computed. */
    inline int operator()(const mem_opt_t *opt, int qlen) const {
        return ((unsigned)qlen < (unsigned)tab.size()) ? tab[qlen] : cal_max_gap(opt, qlen);
    }
};

char *mem_opt_set_rg(mem_opt_t *opt, const char *line)
{
    const char *why = NULL;
    char *rg_line = bwa_rg_parse(line, opt->rg_id, &why);
    /* "bwa_set_rg" is the name -R's messages have always carried. */
    if (rg_line == NULL && bwa_verbose >= 1) fprintf(stderr, "[E::bwa_set_rg] %s\n", why);
    return rg_line;
}

mem_opt_t *mem_opt_init()
{
    mem_opt_t *o;
    if ((o = (mem_opt_t *) calloc(1, sizeof(mem_opt_t))) == NULL)  { fprintf(stderr, "ERROR: out of memory\n"); exit(1); }
    o->flag = 0;
    o->source = "";
    o->a = 1; o->b = 4;
    o->o_del = o->o_ins = 6;
    o->e_del = o->e_ins = 1;
    o->w = 100;
    o->T = 30;
    o->zdrop = 100;
    o->pen_unpaired = 17;
    o->pen_clip5 = o->pen_clip3 = 5;

    o->max_mem_intv = 20;

    o->min_seed_len = 19;
    o->min_ext_len = 0;   // off by default -> byte-identical to baseline
    o->max_extend_chains = 0;   // off by default; opt-in speed lever (--max-extend-chains / --fast)
    o->mate_concordant_window = 0;   // off by default; opt-in (--extend-mate-concordant / --fast --meth)
    o->est_insert_high = 0;          // runtime state; set from data (mem_pestat) or -I during the run
    o->extend_csub = 0;          // off by default -> byte-identical; opt-in via --extend-csub
    o->extend_tie_frac = 0.0f;   // off by default -> byte-identical to baseline; opt-in via --extend-tie-frac / --fast
    o->extend_tie_floor = 0;     // no unconditional floor; only meaningful when extend_tie_frac > 0
    o->seed_emit_order = SEED_ORDER_OFF;  // byte-identical default
    o->smem_dedup  = 0;   // off by default -> byte-identical to baseline; opt-in via --smem-dedup
    o->alnreg_sort_fast = 0;  // off by default -> bwa-mem2's dedup sort (see mem_sort_dedup_patch); set by --fast
    o->skip_contained_ext = 1;   // on by default, --compat included: the staged extension (ext_staged_mode: byte-identical to the reference extension path whatever the scoring) skips the contained seeds; BWA3_EXT_STAGED=0 runs the older two-wave deferral instead, inside the envelope mem_skip_contained_ext_sound enforces; --keep-contained-ext opts out to the reference path
    o->band_start  = 0;   // off by default (adaptive chain-geometry band); opt-in via --adaptive-band
    o->band_cert   = 1;   // on by default: sound (byte-identical) adaptive band via per-pair tie-break certificate
    o->split_width = 10;
    o->max_occ = 500;
    o->max_chain_gap = 10000;
    o->max_ins = 10000;
    o->mask_level = 0.50;
    o->drop_ratio = 0.50;
    o->XA_drop_ratio = 0.80;
    o->split_factor = 1.5;
    o->chunk_size = 10000000;
    o->n_threads = 1;
    o->bam_threads = -1;    // -1 = unset: auto-resolved from -t after parsing
    o->max_XA_hits = 5;
    o->max_XA_hits_alt = 200;
    o->max_matesw = 50;
    o->rescue_kmer = 0;      /* off by default (opt-in, not byte-identical) */
    o->rescue_band = MEM_RESCUE_BAND_DEFAULT;
    o->rescue_skip = 0;      /* off by default; requires rescue_kmer (opt-in) */
    o->max_rescue_window = 0; /* no cap by default (opt-in, not byte-identical) */
    o->mask_level_redun = 0.95;
    o->min_chain_weight = 0;
    o->max_chain_extend = 1<<30;
    o->mapQ_coef_len = 50; o->mapQ_coef_fac = log(o->mapQ_coef_len);
    o->meth_scoring = MEM_METH_SCORING_GENOMIC;    /* --meth default (em-seq); collapsed is
                                                      the bwameth-compatible opt-in */
    o->meth_seed_prune = 0;                        /* base default off; --meth turns it on
                                                      (SPEC30), set in fastmap.cpp */
    o->meth_chem    = METH_CHEM_EMSEQ;             /* --meth default chemistry: bisulfite/em-seq */
    o->meth_mapq    = MEM_METH_MAPQ_SCORING;       /* the em-seq default is resolved by meth_opts_finalize */
    o->meth_mapq_max_len = 0;                      /* --meth-mapq-max-len: every length (the uncapped
                                                      MAPQ's bias persists at full length in repeats) */
    o->meth_context = METH_CTX_ALL;                /* --meth-context default: every C converts */
    o->meth_tags    = MEM_METH_TAGS_ALL;           /* --meth default: emit XR/XG/XM (Bismark set) */
    o->compat       = &COMPAT_TARGET_OFF;          /* --compat off: bwa-mem3's native output */
    /* Match bwa and bwa-mem2, which both derive FLAG 0x2 from a[0]. Explicit
     * rather than left to calloc: this default is what keeps the proper-pair
     * bit agreeing with both upstreams on ALT-aware runs (fg-labs/bwa-mem3#362)
     * -- it settles FLAG 0x2 alone, not the rest of the record, which still
     * carries bwa-mem3's own MQ/HN tags and header unless --compat shapes them
     * away -- and a default that important should be visible where the others
     * are set. */
    o->proper_pair_from_emitted = 0;
    o->tie_break_mode = MEM_TIE_BREAK_INDEX;       /* --tie-break index: seeded by input position */
    o->md_mode      = MEM_MD_FULL;                 /* --md default: literal MD */
    bwa_fill_scmat(o->a, o->b, o->mat);
    mem_opt_fill_meth_mat(o);
    return o;
}

/* D3 (--meth, PR-4): (re)derive the per-hypothesis ASYMMETRIC matrices from the
 * symmetric `mat` + match score `a`. Target-major mat[ref*5+read], ACGT order
 * A,C,G,T,N. Free the conversion cell; leave everything else (incl. the mirror
 * cell, a real variant) at the symmetric value:
 *   OT: free mat[C][T] = mat[1*5+3]  (ref C, read T = unmethylated C→T)
 *   OB: free mat[G][A] = mat[2*5+0]  (ref G, read A = bottom-strand G→A)
 * The freed VALUE and whether the mirror is freed too depend on opt->meth_scoring:
 * GENOMIC frees only that cell, to a MATCH (+a) ⇒ the mirror stays a real mismatch
 * and the SIMD kernel takes its rank-1 fast path. NEUTRAL frees only that cell, to
 * 0 (tolerated but not rewarded) ⇒ the mirror likewise stays a mismatch; one freed
 * cell but not rank-1, so bandedSWA uses its general-matrix path. COLLAPSED: the
 * mirror cell is ALSO freed (two cells, both to +a) so C/T and G/A are
 * interchangeable (bwameth-compatible), via bandedSWA's general-matrix path.
 * Selected per chain
 * via mem_opt_meth_mat(); valid only under --meth. MUST be called after EVERY
 * rebuild of opt->mat (mem_opt_init AND after main_mem parses -A/-B/-x and
 * re-runs bwa_fill_scmat) — otherwise the meth matrices keep the default
 * match/mismatch and silently ignore the user's scoring options. */
/* Map one tag name to its MEM_METH_TAG_* bit; 0 if unknown. Case-insensitive. */
static int meth_tag_bit(const char *name, size_t len)
{
    if (len != 2 || (name[0] != 'X' && name[0] != 'x')) return 0;
    switch (name[1]) {
        case 'R': case 'r': return MEM_METH_TAG_XR;
        case 'G': case 'g': return MEM_METH_TAG_XG;
        case 'M': case 'm': return MEM_METH_TAG_XM;
        default:            return 0;
    }
}

int mem_opt_parse_meth_tags(const char *spec, int *out, const char **err)
{
    if (spec == NULL || *spec == '\0') { *err = "empty tag spec"; return -1; }
    if (strcasecmp(spec, "all")  == 0) { *out = MEM_METH_TAGS_ALL; return 0; }
    if (strcasecmp(spec, "none") == 0) { *out = 0;                 return 0; }

    /* A spec is either all-inclusion (`XR,XG`) or all-exclusion (`^XM`).
     * Mixing the two has no obvious reading -- is `XR,^XM` "only XR" or
     * "everything but XM"? -- so reject it rather than pick a meaning. */
    int included = 0, excluded = 0, n_inc = 0, n_exc = 0;
    const char *p = spec;
    while (*p != '\0') {
        const char *comma = strchr(p, ',');
        size_t len = comma != NULL ? (size_t)(comma - p) : strlen(p);
        /* Separate from the unknown-tag case below: in `,XR` or `XR,,XG` there
         * is no tag name to be unknown, and saying so sends the user hunting
         * for a misspelling that isn't there. `XR,` is caught as a trailing
         * comma at the bottom of the loop. */
        if (len == 0) { *err = "empty tag in list"; return -1; }
        /* '-' is accepted as a synonym for '^' because a bare ^XM is a negated
         * glob in zsh with EXTENDED_GLOB (the oh-my-zsh/prezto default), where
         * it silently expands to every file in the directory except XM. '-XM'
         * needs no quoting in any common shell. */
        int is_exclusion = (*p == '^' || *p == '-');
        const char *name = is_exclusion ? p + 1 : p;
        size_t name_len  = is_exclusion ? len - 1 : len;
        int bit = meth_tag_bit(name, name_len);
        if (bit == 0) { *err = "unknown tag (expected XR, XG or XM)"; return -1; }
        if (is_exclusion) { excluded |= bit; ++n_exc; }
        else              { included |= bit; ++n_inc; }
        if (comma == NULL) break;
        p = comma + 1;
        if (*p == '\0') { *err = "trailing comma"; return -1; }
    }
    if (n_inc > 0 && n_exc > 0) {
        *err = "cannot mix included and ^excluded tags in one spec";
        return -1;
    }
    *out = n_exc > 0 ? (MEM_METH_TAGS_ALL & ~excluded) : included;
    return 0;
}

void mem_opt_fill_meth_mat(mem_opt_t *o) {
    memcpy(o->mat_ot, o->mat, sizeof(o->mat));
    memcpy(o->mat_ob, o->mat, sizeof(o->mat));
    /* Conversion cell: +a (rewarded) for COLLAPSED/GENOMIC, 0 (tolerated but not
     * rewarded) for NEUTRAL. See enum mem_meth_scoring for the rationale. */
    int8_t conv = (o->meth_scoring == MEM_METH_SCORING_NEUTRAL) ? 0 : (int8_t)o->a;
    o->mat_ot[1 * 5 + 3] = conv;   /* OT: ref C / read T (C→T conversion)   */
    o->mat_ob[2 * 5 + 0] = conv;   /* OB: ref G / read A (G→A conversion)   */
    if (o->meth_scoring == MEM_METH_SCORING_COLLAPSED) {
        /* bwameth-compatible: free the MIRROR cell too so C/T (and G/A) are
         * mutually interchangeable (collapsed 3-letter space). Two freed cells ⇒
         * bandedSWA general path, not the rank-1 fast path. Loses variant vs.
         * conversion discrimination; reproduces bwameth placement. */
        o->mat_ot[3 * 5 + 1] = o->a;   /* OT: ref T / read C → match */
        o->mat_ob[0 * 5 + 2] = o->a;   /* OB: ref A / read G → match */
    }
    meth_model_fill_mats(o);
}

/* See bwamem.h for the contract. The `* opt->a` factors are the fix for -A
 * being discarded under --meth: bwameth's constants assume a == 1, and bwa
 * scales every other score-derived default by opt->a in update_a(). */
void mem_opt_apply_meth_defaults(mem_opt_t *opt, const mem_opt_t *opt0)
{
    if (!opt0->pen_clip5)    opt->pen_clip5    = 10 * opt->a;   /* bwameth -L 10 */
    if (!opt0->pen_clip3)    opt->pen_clip3    = 10 * opt->a;
    if (!opt0->pen_unpaired) opt->pen_unpaired = 100 * opt->a;  /* bwameth -U 100 (paired) */
    if (!opt0->T)            opt->T            = 40 * opt->a;   /* bwameth -T 40 */
    opt->flag |= MEM_F_NO_MULTI;                                /* -M */
    if (opt->meth_scoring == MEM_METH_SCORING_COLLAPSED) {
        if (!opt0->b) opt->b = 2 * opt->a;                      /* bwameth's lenient -B 2 */
    }
    /* GENOMIC and NEUTRAL keep bwa's default b (already scaled by update_a):
     * both are variant-aware, so the mirror cell must stay a real mismatch. */
}

/******************************
 * De-overlap single-end hits *
 ******************************/

/* The two comparators below are the two halves of the same trade-off, and
 * mem_sort_dedup_patch picks between them on opt->alnreg_sort_fast. Its first
 * sort feeds an ORDER-SENSITIVE dedup loop, so the comparator decides which of
 * several equal-`re` regions survives, propagating to `sub_n` and MAPQ:
 *
 *   mem_ars2_m2 (default) -- bwa-mem2's ORIGINAL comparator, a PARTIAL order on
 *     `re` alone, run under klib's unstable introsort. The surviving set depends
 *     on the *permutation* introsort produces, which is precisely what
 *     bwa-mem2's output is defined by. Kept so the default build reproduces
 *     upstream's dedup outcome exactly.
 *
 *   mem_ars2 (--fast) -- a STRICT TOTAL order: `re`, then the tie-break keys
 *     (rb, score-desc, qb). Every sort algorithm then produces the same
 *     surviving set, so the SAM is bit-equal regardless of which sort runs
 *     (klib introsort is unstable, pdqsort is unstable differently, radix is
 *     stable). Paired with pdqsort here.
 *
 * The two properties are mutually exclusive: any strict total order necessarily
 * picks different winners among equal-`re` records than the permutation
 * introsort happens to leave, so robustness-to-sort-choice and bwa-mem2 parity
 * cannot both hold. Covered by test/unit/test_alnreg_sort_dedup.cpp. */
#define alnreg_slt2_m2(a, b) ((a).re < (b).re)
KSORT_INIT(mem_ars2_m2, mem_alnreg_t, alnreg_slt2_m2)

#define alnreg_slt2(a, b) \
    ((a).re < (b).re || ((a).re == (b).re && \
     ((a).rb < (b).rb || ((a).rb == (b).rb && \
      ((a).score > (b).score || ((a).score == (b).score && \
       (a).qb < (b).qb))))))
KSORT_INIT(mem_ars2, mem_alnreg_t, alnreg_slt2)
PDQSORT_INIT(mem_ars2, mem_alnreg_t, alnreg_slt2)

PDQSORT_INIT(mem_ars2_m2, mem_alnreg_t, alnreg_slt2_m2)

#define alnreg_slt(a, b) mem_alnreg_score_lt(&(a), &(b))   /* bwamem.h; mem_alt_project refines it */
KSORT_INIT(mem_ars, mem_alnreg_t, alnreg_slt)
PDQSORT_INIT(mem_ars, mem_alnreg_t, alnreg_slt)

/*----------------------------------------------------------------------------
 * Tie-free fast path for the default (bwa-mem2-compatible) dedup sorts.
 *
 * Under alnreg_sort_fast == 0 the surviving alnreg set is defined by the
 * *permutation* klib's unstable introsort happens to produce, so substituting a
 * faster sort changes which regions survive -- but only when the comparator
 * actually sees a tie. With no tied pair the sorted sequence is unique, so
 * pdqsort's result is bit-for-bit what introsort would have produced and the
 * substitution is free. Ties are therefore detected, not avoided.
 *
 * Ties are rare. Instrumented over 2.32M calls / 186M regions (533,334 HG00096
 * WGS pairs, -t 16): the `re` sort ties on 0.98% of calls and the closing
 * by-score sort on 0 of them -- two survivors cannot share (rb, qb), see the
 * comment at the end of mem_sort_dedup_patch. So ~99% of calls get pdqsort and
 * the rest pay pdqsort plus a restore plus introsort.
 *
 * Saving the input first is what makes the fallback exact: ks_introsort is
 * input-order-dependent, so running it on the pdqsort-permuted array would give
 * a different permutation -- and a different SAM -- than bwa-mem2.
 *--------------------------------------------------------------------------*/

/* Below ~9 elements pdqsort wins nothing: on the alnreg microbench
 * (an arm64 dedup-sort microbenchmark, 2-8 bucket) klib's introsort
 * leads on the `re` sort (127.4 vs 119.0 Mcell/s) and ties it on the by-score
 * sort (130.8 vs 130.1). Short arrays are ~46% of calls, so the save-copy is not
 * worth paying there for either. */
#define DEDUP_SORT_PDQ_MIN 9

/* Geometric-growth backing for the per-thread dedup scratch buffers below.
 * Grows `s` to hold at least `want` bytes, doubling to amortize repeated calls.
 * realloc returns storage suitably aligned for mem_alnreg_t and the pair types.
 * Returns the buffer, or NULL on allocation failure -- leaving the existing
 * buffer intact so the caller can take the exact (introsort) fallback. */
static inline void *scratch_grow(u8vec_scratch_t &s, size_t want)
{
    if (s.v.m < want) {
        size_t cap = grow_capacity(s.v.m, want, 1);   /* byte-counted: shared growth policy */
        uint8_t *p = (uint8_t *)realloc(s.v.a, cap);
        if (p == NULL) return NULL;   /* keep the existing buffer intact */
        s.v.a = p;
        s.v.m = cap;
    }
    return s.v.a;
}

/* Per-thread save buffer, grown geometrically and released at thread exit. Held
 * as bytes so it can reuse the u8vec scratch holder. Returns NULL only if the
 * allocation fails, in which case the caller takes the exact (introsort) path. */
static inline mem_alnreg_t *alnreg_save_buf(int n)
{
    static thread_local u8vec_scratch_t save;
    return (mem_alnreg_t *)scratch_grow(save, (size_t)n * sizeof(mem_alnreg_t));
}

/* Emit `static void fn(int n, mem_alnreg_t *a)` that sorts `a` exactly as
 * ks_introsort(name, n, a) would, but via pdqsort_##name whenever `lt` sees no
 * tie. `lt` must be the comparator KSORT_INIT was given, and pdqsort_##name's
 * comparator must define the same strict order. Used for the in-place dedup
 * sorts below; the primary-marking sorts use packed words (primary_sort_hlt). */
#define DEDUP_TIE_SORT_INIT(fn, name, lt)                                        \
    static void fn(int n, mem_alnreg_t *a)                                       \
    {                                                                            \
        mem_alnreg_t *save;                                                      \
        if (n < DEDUP_SORT_PDQ_MIN || (save = alnreg_save_buf(n)) == NULL) {     \
            ks_introsort(name, n, a);                                            \
            return;                                                              \
        }                                                                        \
        memcpy(save, a, (size_t)n * sizeof(*a));                                 \
        pdqsort_##name(n, a);                                                    \
        for (int i = 1; i < n; ++i) {                                            \
            /* `a` is sorted, so !lt(a[i-1], a[i]) means the pair is tied. */    \
            if (!lt(a[i - 1], a[i])) {                                           \
                memcpy(a, save, (size_t)n * sizeof(*a));                         \
                ks_introsort(name, n, a);                                        \
                return;                                                          \
            }                                                                    \
        }                                                                        \
    }

DEDUP_TIE_SORT_INIT(dedup_sort_by_re,    mem_ars2_m2, alnreg_slt2_m2)
DEDUP_TIE_SORT_INIT(dedup_sort_by_score, mem_ars,     alnreg_slt)

/* Exposed for test/unit/test_alnreg_sort_dedup.cpp, which asserts each fast path
 * against the introsort it claims to reproduce, array for array. Thin enough not
 * to perturb the call sites above, which still call the static helpers. Each
 * takes the region count `n` and the array `a`, sorted in place. */

/* The `re` sort as mem_sort_dedup_patch runs it by default: pdqsort, or restore
 * plus introsort on a tie. */
void bwamem3_dedup_sort_by_re(int n, mem_alnreg_t *a)          { dedup_sort_by_re(n, a); }
/* The `re` sort bwa-mem2 runs: klib introsort, unconditionally. The oracle the
 * fast path above must match record for record. */
void bwamem3_dedup_sort_by_re_exact(int n, mem_alnreg_t *a)    { ks_introsort(mem_ars2_m2, n, a); }
/* The closing by-score sort as mem_sort_dedup_patch runs it by default. */
void bwamem3_dedup_sort_by_score(int n, mem_alnreg_t *a)       { dedup_sort_by_score(n, a); }
/* The closing by-score sort bwa-mem2 runs, i.e. the oracle for the above. */
void bwamem3_dedup_sort_by_score_exact(int n, mem_alnreg_t *a) { ks_introsort(mem_ars, n, a); }

/*----------------------------------------------------------------------------
 * Permutation-gather dedup sorts (default path).
 *
 * The in-place dedup_sort_by_re/_by_score above keep bwa-mem2 parity on tied
 * `re` (klib introsort's unstable permutation) by saving the whole array aside
 * on every call >= DEDUP_SORT_PDQ_MIN, so a tie can be resolved by restoring and
 * re-running ks_introsort. That record-size save-copy (then 112 bytes) is paid on 100%
 * of calls to cover the ~1% that actually tie.
 *
 * These variants remove it. They sort (key, index) pairs -- 16 or 24 bytes, not
 * 88 -- with the SAME algorithms (pdqsort when tie-free, klib ks_introsort on a
 * tie), so the index order is exactly the permutation the in-place sort would
 * apply, ties included; then one gather materialises the records into a separate
 * `dst`. Since `src` is never overwritten, the tie fallback just rebuilds and
 * re-sorts the cheap pairs -- there is no struct save-copy. Each swap during the
 * sort moves a pair; the records move exactly once, at the gather.
 *
 * `dst` differs from `src`, so mem_sort_dedup_patch alternates its two sorts
 * src<->scratch (an A/B ping-pong) to land the final records back in the
 * caller's own array. Byte-identity to unconditional ks_introsort is asserted in
 * test/unit/test_alnreg_sort_dedup.cpp via the same harness as the in-place
 * fast paths.
 *--------------------------------------------------------------------------*/

typedef struct { int64_t re;    uint32_t idx; } dedup_pair_re;
typedef struct { int score; int64_t rb; int qb; uint32_t idx; } dedup_pair_sc;

/* Pair comparators MUST mirror the record comparators' keys exactly:
 * dedup_pre_lt == alnreg_slt2_m2 (re only); dedup_psc_lt == alnreg_slt
 * (mem_alnreg_score_lt in bwamem.h). */
#define dedup_pre_lt(a, b) ((a).re < (b).re)
#define dedup_psc_lt(a, b) ((a).score > (b).score || ((a).score == (b).score && \
                            ((a).rb < (b).rb || ((a).rb == (b).rb && (a).qb < (b).qb))))
KSORT_INIT(dedup_pre, dedup_pair_re, dedup_pre_lt)
KSORT_INIT(dedup_psc, dedup_pair_sc, dedup_psc_lt)
/* Every pdqsort of these pairs is followed by the tie scan in
 * dedup_pre_finish / dedup_psc_finish, which keeps the result only when it is
 * tie-free (hence unique) and otherwise re-sorts with the introsort, so the
 * branchless partition is output-identical here. dedup_psc_lt_bf is
 * dedup_psc_lt without short-circuits; the tie scan uses dedup_psc_lt, so if
 * the two ever disagreed the scan would see an out-of-order pair as a tie and
 * fall back to the introsort rather than keep a wrong order. */
#define dedup_psc_lt_bf(a, b) (((a).score > (b).score) | (((a).score == (b).score) & \
                               (((a).rb < (b).rb) | (((a).rb == (b).rb) & ((a).qb < (b).qb)))))
PDQSORT_BRANCHLESS_INIT(dedup_pre, dedup_pair_re, dedup_pre_lt)
PDQSORT_BRANCHLESS_INIT(dedup_psc, dedup_pair_sc, dedup_psc_lt_bf)

/* The `re` permutation as packed words: re << 24 | index, one uint64_t per
 * record instead of a 16-byte (re, index) pair, ordered by one unsigned compare.
 * Half the bytes per swap and no field-by-field comparison.
 *
 * Why the result is the pair sort's: the index bits make every word distinct,
 * so the words have exactly one sorted order, and in it the `re` fields are
 * non-decreasing. If no two adjacent words share their `re` bits (the tie scan,
 * on w >> 24), the `re` values are strictly increasing, which is the unique
 * order the tie-free pair sort produces too. On a tie the words are dropped and
 * the pair path's exact fallback runs (pairs rebuilt from `src` in input order,
 * ks_introsort), so the tied case is unchanged.
 *
 * The key is re biased by 2^39 (an order-preserving map of [-2^39, 2^39) onto
 * [0, 2^40); the forward-reverse reference is under 2^34 on any real genome),
 * and n <= 2^24 so every index fits; an input that does not fit takes the pair
 * sort. The words live in the pair scratch, sized for pairs, so the fallback
 * can rebuild pairs in place. */
#define DEDUP_WORD_IX_BITS 24
#define DEDUP_WORD_IX_MASK ((1u << DEDUP_WORD_IX_BITS) - 1)
#define DEDUP_WORD_MAX_N   (1 << DEDUP_WORD_IX_BITS)
#define DEDUP_KEY_BITS     40   /* 64 - DEDUP_WORD_IX_BITS */
#define dedup_word_lt(a, b) ((a) < (b))

/* A 64-bit reference coordinate as a 40-bit key: biased by 2^39 in unsigned
 * arithmetic (no signed overflow), so it is in [0, 2^40) iff the coordinate is
 * in [-2^39, 2^39); see dedup_word_keys_fit. */
static inline uint64_t dedup_coord_key(int64_t x)
{
    return (uint64_t)x + (UINT64_C(1) << (DEDUP_KEY_BITS - 1));
}
static inline uint64_t dedup_re_word(int64_t re, int i)
{
    return dedup_coord_key(re) << DEDUP_WORD_IX_BITS | (uint32_t)i;
}
/* 1 when every dedup_coord_key OR-ed into `acc` is packable: no bit at or
 * above DEDUP_KEY_BITS. */
static inline int dedup_word_keys_fit(uint64_t acc)
{
    return (acc >> DEDUP_KEY_BITS) == 0;
}

/* Sort n distinct words ascending (dedup_word_sort.h: networks for short ranges,
 * a branch-free out-of-place partition above), with a per-thread scratch of n
 * words; pdqsort if that cannot be allocated. Any correct sort gives the same
 * array here, since the words are distinct. */
template <typename W>
static void dedup_sort_words(int n, W *w)
{
    static thread_local u8vec_scratch_t tmp_s;
    W *tmp = (W *)scratch_grow(tmp_s, (size_t)n * sizeof(W));
    if (tmp == NULL) pdqsort_branchless(w, w + n);
    else             dedup_word_sort::sort(w, (size_t)n, tmp);
}

/* The by-score permutation as packed 128-bit words, on the same argument: one
 * unsigned compare on a 16-byte word instead of the three-field compare on a
 * 24-byte (score, rb, qb, index) pair. From the top bit down: score descending
 * (32 bits, ~(score ^ 2^31): the signed order flipped), rb (40 bits,
 * dedup_coord_key), qb (32 bits, qb ^ 2^31: signed order as unsigned) and the
 * index (24 bits). So x < y as words iff x sorts first under alnreg_slt, or the
 * two tie on (score, rb, qb) and x has the lower index; a tie is equal words
 * above the index bits. Needs -2^39 <= rb < 2^39 and n <= 2^24; otherwise the
 * pair sort.
 * The words live in the pair scratch, sized for pairs, which realloc aligns
 * for them (checked; a misaligned buffer takes the pair sort). */
#if defined(__SIZEOF_INT128__)
#define DEDUP_SC_WORDS 1
__extension__ typedef unsigned __int128 dedup_u128;

static inline dedup_u128 dedup_sc_word(const mem_alnreg_t &r, int i)
{
    const uint64_t score_key = (uint32_t)~((uint32_t)r.score ^ 0x80000000u);
    const uint64_t qb_key = (uint32_t)r.qb ^ 0x80000000u;
    const uint64_t rb = dedup_coord_key(r.rb);   /* < 2^40, checked by the caller */
    const uint64_t hi = score_key << 32 | rb >> 8;
    const uint64_t lo = rb << 56 | qb_key << DEDUP_WORD_IX_BITS | (uint32_t)i;
    return (dedup_u128)hi << 64 | lo;
}
/* The pair scratch as words, or NULL when it is not 16-byte aligned. */
static inline dedup_u128 *dedup_sc_words(void *buf)
{
    return ((uintptr_t)buf & 15) == 0 ? (dedup_u128 *)buf : NULL;
}
#else
#define DEDUP_SC_WORDS 0
#endif

/* The by-score permutation in one 64-bit word when the call's fields fit, which
 * they almost always do: each field is stored as its offset from the call's
 * extreme value, in just the bits its range needs. From the top bit down:
 * smax - score (score descending), rb - rb_min, qb - qb_min, then the index;
 * each is non-negative and below 2^width, so the fields sit in disjoint bit
 * ranges and x < y as words iff x sorts first under alnreg_slt, or the two tie
 * on (score, rb, qb) and x has the lower index -- the order of dedup_sc_word,
 * in half the bytes and one 64-bit compare. A call whose widths sum past 63
 * bits takes dedup_sc_word (or the pair sort). The widths depend only on the
 * set of records, not their order. */
struct dedup_sc64_plan_t {
    int64_t smax;           /* the call's largest score */
    uint64_t rb_min, qb_min; /* the smallest rb and qb, as two's-complement words */
    int sh_s, sh_r, sh_q;   /* each field's shift; the index sits at bit 0 */
    int ix_bits;            /* the index width */
};
static inline int dedup_bit_width(uint64_t x) { return x ? 64 - __builtin_clzll(x) : 0; }
/* 1 and the layout in *pl when the n records' (score, rb, qb, index) pack
 * into 63 bits; 0 otherwise. n >= 1. */
static inline int dedup_sc64_plan(int n, const mem_alnreg_t *src, dedup_sc64_plan_t *pl)
{
    int64_t smin = src[0].score, smax = smin, qmin = src[0].qb, qmax = qmin;
    int64_t rmin = src[0].rb, rmax = rmin;
    for (int i = 1; i < n; ++i) {
        const int64_t s = src[i].score, q = src[i].qb, r = src[i].rb;
        smin = s < smin ? s : smin; smax = s > smax ? s : smax;
        qmin = q < qmin ? q : qmin; qmax = q > qmax ? q : qmax;
        rmin = r < rmin ? r : rmin; rmax = r > rmax ? r : rmax;
    }
    /* Unsigned differences: exact for any int64 pair with max >= min. */
    const int ws = dedup_bit_width((uint64_t)smax - (uint64_t)smin);
    const int wr = dedup_bit_width((uint64_t)rmax - (uint64_t)rmin);
    const int wq = dedup_bit_width((uint64_t)qmax - (uint64_t)qmin);
    const int wi = dedup_bit_width((uint64_t)(n - 1));
    if (ws + wr + wq + wi > 63) return 0;   /* every shift below stays < 64 */
    pl->smax = smax;
    pl->rb_min = (uint64_t)rmin;
    pl->qb_min = (uint64_t)qmin;
    pl->ix_bits = wi;
    pl->sh_q = wi;
    pl->sh_r = wi + wq;
    pl->sh_s = wi + wq + wr;
    return 1;
}
static inline uint64_t dedup_sc64_word(const dedup_sc64_plan_t &pl, const mem_alnreg_t &r, int i)
{
    return ((uint64_t)pl.smax - (uint64_t)(int64_t)r.score) << pl.sh_s
         | ((uint64_t)r.rb - pl.rb_min) << pl.sh_r
         | ((uint64_t)(int64_t)r.qb - pl.qb_min) << pl.sh_q
         | (uint64_t)(uint32_t)i;
}

/* Below this the pair indirection costs more than the record moves it saves (set at 112 bytes),
 * and the in-place path pays no save-copy there anyway (< DEDUP_SORT_PDQ_MIN). */
#define DEDUP_PERM_MIN 9

/* Thread-local scratch for the (key,index) pairs and the record gather target,
 * each grown geometrically and reused across calls (bytes-backed to share the
 * u8vec holder). Return NULL only on allocation failure, leaving the existing
 * buffer intact; the caller then takes the in-place path. Also used by the
 * primary-marking sorts' words (primary_scratch), which live in
 * mem_mark_primary_se, and by the settled-list index's (settled_ix_append_by_re), never while a dedup sort holds data here. */
static inline void *dedup_pair_buf(size_t want)
{
    static thread_local u8vec_scratch_t pairs;
    return scratch_grow(pairs, want);
}
static inline mem_alnreg_t *dedup_gather_buf(int n)
{
    static thread_local u8vec_scratch_t gather;
    return (mem_alnreg_t *)scratch_grow(gather, (size_t)n * sizeof(mem_alnreg_t));
}

/* Shared tail of the two `re` pair sorts (see dedup_psc_finish for the
 * by-score twin): `p` holds the n pairs in SOME sorted order. Scan for a tie
 * (equal `re`); on one, rebuild the pairs from `src` in input order and
 * ks_introsort them, reproducing bwa-mem2's permutation exactly; then gather
 * `src` into `dst` through the pairs, exporting the permutation to `idx_out`
 * if given. `tie_counter`, if non-NULL, is bumped when the fallback fires. */
/* The tied case of every `re` sort: rebuild the pairs from `src` in input order
 * and ks_introsort them, reproducing bwa-mem2's permutation exactly. */
static inline void dedup_pre_exact(int n, const mem_alnreg_t *src, dedup_pair_re *p,
                                   unsigned long *tie_counter)
{
    if (tie_counter) ++*tie_counter;
    for (int i = 0; i < n; ++i) { p[i].re = src[i].re; p[i].idx = (uint32_t)i; }
    ks_introsort_dedup_pre((size_t)n, p);
}

/* The single gather through sorted pairs; `idx_out[i]` = input position of
 * dst[i], which the incremental by-score sort uses to read the survivors back
 * in input order. */
static inline void dedup_pre_gather(int n, const mem_alnreg_t *src, mem_alnreg_t *dst,
                                    const dedup_pair_re *p, uint32_t *idx_out)
{
    if (idx_out != NULL) for (int i = 0; i < n; ++i) { dst[i] = src[p[i].idx]; idx_out[i] = p[i].idx; }
    else                 for (int i = 0; i < n; ++i) dst[i] = src[p[i].idx];
}

static inline void dedup_pre_finish(int n, const mem_alnreg_t *src, mem_alnreg_t *dst,
                                    dedup_pair_re *p, uint32_t *idx_out, unsigned long *tie_counter)
{
    for (int i = 1; i < n; ++i)
        if (!dedup_pre_lt(p[i - 1], p[i])) { dedup_pre_exact(n, src, p, tie_counter); break; }
    dedup_pre_gather(n, src, dst, p, idx_out);
}

/* The word twin of dedup_pre_finish: `w` holds the n `re` words sorted (the
 * buffer is sized for n pairs). A tie in the `re` bits drops the words for the
 * exact pair fallback; otherwise the gather reads the index bits. */
static inline void dedup_rew_finish(int n, const mem_alnreg_t *src, mem_alnreg_t *dst,
                                    uint64_t *w, uint32_t *idx_out, unsigned long *tie_counter)
{
    for (int i = 1; i < n; ++i)
        if ((w[i - 1] >> DEDUP_WORD_IX_BITS) == (w[i] >> DEDUP_WORD_IX_BITS)) {
            dedup_pair_re *p = (dedup_pair_re *)(void *)w;
            dedup_pre_exact(n, src, p, tie_counter);
            dedup_pre_gather(n, src, dst, p, idx_out);
            return;
        }
    if (idx_out != NULL)
        for (int i = 0; i < n; ++i) {
            const uint32_t k = (uint32_t)w[i] & DEDUP_WORD_IX_MASK;
            dst[i] = src[k]; idx_out[i] = k;
        }
    else
        for (int i = 0; i < n; ++i) dst[i] = src[(uint32_t)w[i] & DEDUP_WORD_IX_MASK];
}

/* Sort `src` into `dst` by `re` (the default comparator), reproducing
 * ks_introsort(mem_ars2_m2)'s array exactly. On pair-buffer OOM, falls back to an
 * in-place introsort on a straight copy -- still byte-identical. Returns 1 and
 * fills `idx_out` (if non-NULL, n entries) with the permutation applied, or 0
 * on the OOM path where no permutation is available. */
static int dedup_perm_sort_by_re(int n, const mem_alnreg_t *src, mem_alnreg_t *dst,
                                 uint32_t *idx_out)
{
    /* The gather below reads `src` and writes `dst`; they must be distinct
     * buffers. mem_sort_dedup_patch guarantees this by ping-ponging the caller
     * array against the thread-local gather scratch (dedup_gather_buf), so `scr`
     * owns that buffer for the whole call. Aliasing would corrupt records with
     * no diagnostic, so catch it in all builds -- xassert fires under -DNDEBUG,
     * unlike assert, which would compile the check out on the release path. */
    xassert(src != dst, "dedup permutation sort requires distinct source and destination buffers");
    dedup_pair_re *p =
        (dedup_pair_re *)dedup_pair_buf((size_t)n * sizeof(dedup_pair_re));
    if (p == NULL) {
        memcpy(dst, src, (size_t)n * sizeof(*src));
        ks_introsort(mem_ars2_m2, n, dst);
        return 0;   /* sorted in place: no permutation to report */
    }
    if (n <= DEDUP_WORD_MAX_N) {
        uint64_t *w = (uint64_t *)(void *)p, acc = 0;
        for (int i = 0; i < n; ++i) { acc |= dedup_coord_key(src[i].re); w[i] = dedup_re_word(src[i].re, i); }
        if (dedup_word_keys_fit(acc)) {
            dedup_sort_words(n, w);
            dedup_rew_finish(n, src, dst, w, idx_out, NULL);
            return 1;
        }
    }
    /* An `re` outside the packable range: the pair sort, same array. */
    for (int i = 0; i < n; ++i) { p[i].re = src[i].re; p[i].idx = (uint32_t)i; }
    pdqsort_dedup_pre((size_t)n, p);
    dedup_pre_finish(n, src, dst, p, idx_out, NULL);
    return 1;
}

/* Shared tail of the two by-score pair sorts: `p` holds the n pairs in SOME
 * sorted order. Scan for a tie; on one, rebuild the pairs from `src` in input
 * order and ks_introsort them, reproducing bwa-mem2's permutation exactly (a
 * tie-free sorted sequence is unique, so only the tied case depends on the
 * algorithm); then gather `src` into `dst` through the pairs. `tie_counter`,
 * if non-NULL, is bumped when the fallback fires (test observability). One
 * copy of this logic on purpose: both sorts' byte-identity claims rest on it. */
/* The tied case of every by-score sort: rebuild the pairs from `src` in input
 * order and ks_introsort them, reproducing bwa-mem2's permutation exactly. */
static inline void dedup_psc_exact(int n, const mem_alnreg_t *src, dedup_pair_sc *p,
                                   unsigned long *tie_counter)
{
    if (tie_counter) ++*tie_counter;
    for (int i = 0; i < n; ++i) {
        p[i].score = src[i].score; p[i].rb = src[i].rb; p[i].qb = src[i].qb;
        p[i].idx = (uint32_t)i;
    }
    ks_introsort_dedup_psc((size_t)n, p);
}

static inline void dedup_psc_finish(int n, const mem_alnreg_t *src, mem_alnreg_t *dst,
                                    dedup_pair_sc *p, unsigned long *tie_counter)
{
    for (int i = 1; i < n; ++i)
        if (!dedup_psc_lt(p[i - 1], p[i])) { dedup_psc_exact(n, src, p, tie_counter); break; }
    for (int i = 0; i < n; ++i) dst[i] = src[p[i].idx];
}

#if DEDUP_SC_WORDS
/* The word twin of dedup_psc_finish: `w` holds the n by-score words sorted (the
 * buffer is sized for n pairs). Equal bits above the index are a tie: drop the
 * words for the exact pair fallback; otherwise gather by the index bits. */
static inline void dedup_scw_finish(int n, const mem_alnreg_t *src, mem_alnreg_t *dst,
                                    dedup_u128 *w, unsigned long *tie_counter)
{
    for (int i = 1; i < n; ++i)
        if (((w[i - 1] ^ w[i]) >> DEDUP_WORD_IX_BITS) == 0) {
            dedup_pair_sc *p = (dedup_pair_sc *)(void *)w;
            dedup_psc_exact(n, src, p, tie_counter);
            for (int k = 0; k < n; ++k) dst[k] = src[p[k].idx];
            return;
        }
    for (int i = 0; i < n; ++i) dst[i] = src[(uint32_t)w[i] & DEDUP_WORD_IX_MASK];
}
#endif

/* dedup_scw_finish for the 64-bit words of dedup_sc64_word, whose index is the
 * low `ix_bits` bits. */
static inline void dedup_sc64_finish(int n, const mem_alnreg_t *src, mem_alnreg_t *dst,
                                     uint64_t *w, int ix_bits, unsigned long *tie_counter)
{
    for (int i = 1; i < n; ++i)
        if (((w[i - 1] ^ w[i]) >> ix_bits) == 0) {
            dedup_pair_sc *p = (dedup_pair_sc *)(void *)w;
            dedup_psc_exact(n, src, p, tie_counter);
            for (int k = 0; k < n; ++k) dst[k] = src[p[k].idx];
            return;
        }
    const uint64_t mask = (UINT64_C(1) << ix_bits) - 1;
    for (int i = 0; i < n; ++i) dst[i] = src[w[i] & mask];
}

/* The by-score analogue, reproducing ks_introsort(mem_ars). */
static void dedup_perm_sort_by_score(int n, const mem_alnreg_t *src, mem_alnreg_t *dst)
{
    xassert(src != dst, "dedup permutation sort requires distinct source and destination buffers");  /* see dedup_perm_sort_by_re: src/dst must not alias */
    dedup_pair_sc *p =
        (dedup_pair_sc *)dedup_pair_buf((size_t)n * sizeof(dedup_pair_sc));
    if (p == NULL) {
        memcpy(dst, src, (size_t)n * sizeof(*src));
        ks_introsort(mem_ars, n, dst);
        return;
    }
    {
        dedup_sc64_plan_t pl;
        if (dedup_sc64_plan(n, src, &pl)) {
            uint64_t *w = (uint64_t *)(void *)p;   /* 8 n bytes of the 24 n-byte pair buffer */
            for (int i = 0; i < n; ++i) w[i] = dedup_sc64_word(pl, src[i], i);
            dedup_sort_words(n, w);
            dedup_sc64_finish(n, src, dst, w, pl.ix_bits, NULL);
            return;
        }
    }
#if DEDUP_SC_WORDS
    dedup_u128 *w = dedup_sc_words(p);
    if (w != NULL && n <= DEDUP_WORD_MAX_N) {
        uint64_t acc = 0;
        for (int i = 0; i < n; ++i) { acc |= dedup_coord_key(src[i].rb); w[i] = dedup_sc_word(src[i], i); }
        if (dedup_word_keys_fit(acc)) {
            dedup_sort_words(n, w);
            dedup_scw_finish(n, src, dst, w, NULL);
            return;
        }
    }
#endif
    /* An rb outside the packable range (or no 128-bit words): the pair sort. */
    for (int i = 0; i < n; ++i) {
        p[i].score = src[i].score; p[i].rb = src[i].rb; p[i].qb = src[i].qb;
        p[i].idx = (uint32_t)i;
    }
    pdqsort_dedup_psc((size_t)n, p);
    dedup_psc_finish(n, src, dst, p, NULL);
}

/*----------------------------------------------------------------------------
 * Incremental by-score sort for the dedup-only call sites (bns == NULL).
 *
 * Those callers are the mate-rescue paths: they call mem_sort_dedup_patch on a
 * vector that is the PREVIOUS call's output -- already in by-score order -- plus
 * the few regions one rescue call inserted, each placed after its equal-score
 * run. (Under --alt-project, mem_alt_project sits between the patching call and
 * the first of them; it leaves its output in by-score order too.) And with
 * bns == NULL, mem_patch_reg is a no-op, so the window pass can only exclude
 * records: every survivor's (score, rb, qb) is what it was on entry. So the
 * survivors, read back in INPUT order, are the by-score order up
 * to a handful of (rb, qb)-misplaced inserts, and an insertion sort started from
 * that order finishes in O(n + moves) instead of n log n plus a full pair sort.
 *
 * None of that is trusted for correctness. This is a correct sort (insertion
 * sort under a move budget, a full sort if the budget runs out) followed by the
 * SAME tie scan and the SAME input-order ks_introsort fallback as
 * dedup_perm_sort_by_score. A tie-free sorted sequence is unique, so any correct
 * algorithm yields it; on a tie both take the identical fallback on the
 * untouched `src`. The starting order therefore affects time only: a caller
 * that violates the invariant above pays at most the budget's worth of moves
 * before a full sort takes over, and still gets the byte-identical array.
 *
 * Measured on HG002 WGS-1M: the rescue sites run 92% of the dedup sort work
 * (mean 122 records per call, once per rescuing anchor) and remove 11k of 316M
 * input records, so this is where the by-score sort's time is.
 *--------------------------------------------------------------------------*/

/* Test-only kill switch and per-thread counters (see the exposed accessors
 * below); the counters let the unit test prove which path a fixture took. */
static int g_dedup_incremental = 1;
struct dedup_incr_stats_t {
    unsigned long calls, budget_exhausted, tie_fallback, moves;                     /* by-score sort */
    unsigned long re_calls, re_budget_exhausted, re_tie_fallback, re_rank_rejected, re_moves;  /* re sort */
};
static thread_local dedup_incr_stats_t g_dedup_incr_stats = {0, 0, 0, 0, 0, 0, 0, 0, 0};

/* Per-thread scratch: the input index of each gathered record (carried through
 * the compaction so the survivors can be read back in input order) and the
 * scatter slots keyed by input position. */
static inline uint32_t *dedup_idx_buf(int n)
{
    static thread_local u8vec_scratch_t idx;
    return (uint32_t *)scratch_grow(idx, (size_t)n * sizeof(uint32_t));
}
static inline int32_t *dedup_slot_buf(int n)
{
    static thread_local u8vec_scratch_t slots;
    return (int32_t *)scratch_grow(slots, (size_t)n * sizeof(int32_t));
}

/* Emit `static int fn(int n, pair_t *p, long budget)`: insertion sort of
 * p[0..n) under `lt`, spending at most `budget` element moves. Returns 1 when
 * fully sorted, 0 when the budget ran out; the array is a permutation of the
 * input either way. `moves` names the stats field to charge. */
#define DEDUP_INSERTION_SORT_INIT(fn, pair_t, lt, moves)                        \
    static int fn(int n, pair_t *p, long budget)                                 \
    {                                                                            \
        for (int i = 1; i < n; ++i) {                                            \
            const pair_t v = p[i];                                               \
            int j = i;                                                           \
            while (j > 0 && lt(v, p[j - 1])) { p[j] = p[j - 1]; --j; }           \
            p[j] = v;                                                            \
            budget -= i - j;                                                     \
            g_dedup_incr_stats.moves += (unsigned long)(i - j);                  \
            if (budget < 0) return 0;                                            \
        }                                                                        \
        return 1;                                                                \
    }
#if DEDUP_SC_WORDS
DEDUP_INSERTION_SORT_INIT(dedup_insertion_sort_scw, dedup_u128, dedup_word_lt, moves)
#else
DEDUP_INSERTION_SORT_INIT(dedup_insertion_sort_psc, dedup_pair_sc, dedup_psc_lt, moves)
#endif
DEDUP_INSERTION_SORT_INIT(dedup_insertion_sort_rew, uint64_t, dedup_word_lt, re_moves)
DEDUP_INSERTION_SORT_INIT(dedup_insertion_sort_sc64, uint64_t, dedup_word_lt, moves)

/* Incremental `re` sort for the dedup-only call sites: the by-score twin's
 * argument applies unchanged (a correct sort from a good starting order, then
 * the same tie scan and input-order introsort fallback as dedup_perm_sort_by_re,
 * so the result is byte-identical for ANY starting order). The starting order
 * comes from `dedup_re_rank`: each survivor of the previous call carries its
 * position in that call's `re`-ordered (post-window) array, and nothing between
 * the calls changes a record's `re` except mem_alt_project, which moves the
 * regions it lifts and resets their rank to 0. So the ranked records in rank
 * order are already sorted and only the unranked (freshly rescued or lifted,
 * rank 0) records have to be inserted. Ranks are validated, not trusted: any
 * rank outside [1, n] or a duplicate rejects the ranked order (memo-copied
 * reads carry a representative's ranks) and the sort starts from input order
 * instead, where the budget bounds the cost before a full sort takes over. */
static int dedup_incr_sort_by_re(int n, const mem_alnreg_t *src, mem_alnreg_t *dst,
                                 uint32_t *idx_out)
{
    xassert(src != dst, "dedup incremental re sort requires distinct source and destination buffers");
    /* The words live in the pair scratch (sized for pairs, for the tie fallback). */
    uint64_t *w = (n <= DEDUP_WORD_MAX_N)
                  ? (uint64_t *)dedup_pair_buf((size_t)n * sizeof(dedup_pair_re)) : NULL;
    int32_t *slot = (w != NULL) ? dedup_slot_buf(n) : NULL;
    /* Scratch OOM or too many records: the permutation sort (same array;
     * correctness by delegation). */
    if (w == NULL || slot == NULL) return dedup_perm_sort_by_re(n, src, dst, idx_out);

    /* Starting order: ranked records by rank, then unranked in input order. */
    for (int k = 0; k < n; ++k) slot[k] = -1;
    int rejected = 0;
    for (int i = 0; i < n && !rejected; ++i) {
        const int32_t r = src[i].dedup_re_rank;
        if (r == 0) continue;
        if (r < 0 || r > n || slot[r - 1] >= 0) rejected = 1;
        else slot[r - 1] = i;
    }
    int m = 0;
    uint64_t acc = 0;
#define DEDUP_PUT_RE_WORD(i) do { acc |= dedup_coord_key(src[i].re); w[m++] = dedup_re_word(src[i].re, i); } while (0)
    if (rejected) {
        for (int i = 0; i < n; ++i) DEDUP_PUT_RE_WORD(i);
    } else {
        for (int k = 0; k < n; ++k) {
            const int i = slot[k];
            if (i < 0) continue;
            DEDUP_PUT_RE_WORD(i);
        }
        for (int i = 0; i < n; ++i) {
            if (src[i].dedup_re_rank != 0) continue;
            DEDUP_PUT_RE_WORD(i);
        }
    }
#undef DEDUP_PUT_RE_WORD
    xassert(m == n, "dedup incremental re sort: starting order lost a record");
    /* An `re` outside the packable range: the permutation sort's pair path. */
    if (!dedup_word_keys_fit(acc)) return dedup_perm_sort_by_re(n, src, dst, idx_out);
    ++g_dedup_incr_stats.re_calls;
    if (rejected) ++g_dedup_incr_stats.re_rank_rejected;

    if (!dedup_insertion_sort_rew(n, w, 8L * n + 64)) {
        ++g_dedup_incr_stats.re_budget_exhausted;
        dedup_sort_words(n, w);
    }
    dedup_rew_finish(n, src, dst, w, idx_out, &g_dedup_incr_stats.re_tie_fallback);
    return 1;
}

/* Sort `src` (n survivors) into `dst` by score, reproducing
 * ks_introsort(mem_ars)'s array exactly, starting the insertion sort from the
 * survivors' INPUT order: `idx[i]` is the input position (< n_in) of src[i],
 * a partial permutation of [0, n_in). Falls back to dedup_perm_sort_by_score on
 * scratch OOM (same result, no starting-order advantage). */
static void dedup_incr_sort_by_score(int n, const mem_alnreg_t *src, mem_alnreg_t *dst,
                                     const uint32_t *idx, int n_in)
{
    xassert(src != dst, "dedup incremental sort requires distinct source and destination buffers");
    dedup_pair_sc *p =
        (dedup_pair_sc *)dedup_pair_buf((size_t)n * sizeof(dedup_pair_sc));
    int32_t *slot = (p != NULL) ? dedup_slot_buf(n_in) : NULL;
    /* Scratch OOM: delegate to the permutation sort (same array, no starting-
     * order advantage). Correctness of this branch is by delegation, like the
     * OOM branches of the permutation sorts themselves. */
    if (p == NULL || slot == NULL) { dedup_perm_sort_by_score(n, src, dst); return; }

    /* Starting order: survivors by input position (counting scatter, O(n_in)). */
    for (int k = 0; k < n_in; ++k) slot[k] = -1;
    for (int i = 0; i < n; ++i) {
        xassert(idx[i] < (uint32_t)n_in && slot[idx[i]] < 0,
                "dedup incremental sort: input indices must be a partial permutation");
        slot[idx[i]] = i;
    }
    int m = 0;
    dedup_sc64_plan_t pl;
    if (dedup_sc64_plan(n, src, &pl)) {
        uint64_t *w = (uint64_t *)(void *)p;   /* 8 n bytes of the 24 n-byte pair buffer */
        for (int k = 0; k < n_in; ++k) {
            const int i = slot[k];
            if (i < 0) continue;
            w[m++] = dedup_sc64_word(pl, src[i], i);
        }
        xassert(m == n, "dedup incremental sort: scatter lost a survivor");
        ++g_dedup_incr_stats.calls;
        if (!dedup_insertion_sort_sc64(n, w, 8L * n + 64)) {
            ++g_dedup_incr_stats.budget_exhausted;
            dedup_sort_words(n, w);
        }
        dedup_sc64_finish(n, src, dst, w, pl.ix_bits, &g_dedup_incr_stats.tie_fallback);
        return;
    }
#if DEDUP_SC_WORDS
    /* Too many records or a misaligned scratch: the permutation sort's pair path. */
    dedup_u128 *w = (n <= DEDUP_WORD_MAX_N) ? dedup_sc_words(p) : NULL;
    if (w == NULL) { dedup_perm_sort_by_score(n, src, dst); return; }
    uint64_t acc = 0;
    for (int k = 0; k < n_in; ++k) {
        const int i = slot[k];
        if (i < 0) continue;
        acc |= dedup_coord_key(src[i].rb);
        w[m++] = dedup_sc_word(src[i], i);
    }
    xassert(m == n, "dedup incremental sort: scatter lost a survivor");
    /* An rb outside the packable range: the permutation sort's pair path. */
    if (!dedup_word_keys_fit(acc)) { dedup_perm_sort_by_score(n, src, dst); return; }
    ++g_dedup_incr_stats.calls;

    if (!dedup_insertion_sort_scw(n, w, 8L * n + 64)) {
        ++g_dedup_incr_stats.budget_exhausted;
        dedup_sort_words(n, w);
    }
    /* The same tie scan, input-order introsort fallback and gather as
     * dedup_perm_sort_by_score -- shared code, see dedup_scw_finish. */
    dedup_scw_finish(n, src, dst, w, &g_dedup_incr_stats.tie_fallback);
#else
    for (int k = 0; k < n_in; ++k) {
        const int i = slot[k];
        if (i < 0) continue;
        p[m].score = src[i].score; p[m].rb = src[i].rb; p[m].qb = src[i].qb;
        p[m].idx = (uint32_t)i;
        ++m;
    }
    xassert(m == n, "dedup incremental sort: scatter lost a survivor");
    ++g_dedup_incr_stats.calls;

    if (!dedup_insertion_sort_psc(n, p, 8L * n + 64)) {
        ++g_dedup_incr_stats.budget_exhausted;
        pdqsort_dedup_psc((size_t)n, p);
    }
    /* The same tie scan, input-order introsort fallback and gather as
     * dedup_perm_sort_by_score -- shared code, see dedup_psc_finish. */
    dedup_psc_finish(n, src, dst, p, &g_dedup_incr_stats.tie_fallback);
#endif
}

/* Exposed for test/unit/test_alnreg_sort_dedup.cpp: thin in-place wrappers (perm
 * into the gather scratch, then copy back) so the byte-identity harness -- which
 * drives an in-place sort_fn -- can validate the src->dst core. The hot path in
 * mem_sort_dedup_patch calls the core directly and never copies back. */
void bwamem3_dedup_perm_sort_by_re(int n, mem_alnreg_t *a)
{
    mem_alnreg_t *tmp = dedup_gather_buf(n);
    if (tmp == NULL) { ks_introsort(mem_ars2_m2, n, a); return; }
    dedup_perm_sort_by_re(n, a, tmp, NULL);
    memcpy(a, tmp, (size_t)n * sizeof(*a));
}
/* In-place wrapper for the incremental by-score sort: `idx[i]` is the input
 * position of a[i] (a partial permutation of [0, n_in)). */
void bwamem3_dedup_incr_sort_by_score(int n, mem_alnreg_t *a, const uint32_t *idx, int n_in)
{
    mem_alnreg_t *tmp = n > 0 ? dedup_gather_buf(n) : NULL;   /* the word plans read a[0] */
    if (tmp == NULL) { ks_introsort(mem_ars, n, a); return; }
    dedup_incr_sort_by_score(n, a, tmp, idx, n_in);
    memcpy(a, tmp, (size_t)n * sizeof(*a));
}
/* Test-only: disable/enable the incremental sort in mem_sort_dedup_patch, and
 * read/reset this thread's counters. */
/* In-place wrapper for the incremental `re` sort: uses the records' own
 * dedup_re_rank values as the starting order. */
void bwamem3_dedup_incr_sort_by_re(int n, mem_alnreg_t *a)
{
    mem_alnreg_t *tmp = dedup_gather_buf(n);
    if (tmp == NULL) { ks_introsort(mem_ars2_m2, n, a); return; }
    dedup_incr_sort_by_re(n, a, tmp, NULL);
    memcpy(a, tmp, (size_t)n * sizeof(*a));
}
void bwamem3_dedup_incr_re_stats(unsigned long *calls, unsigned long *budget_exhausted,
                                 unsigned long *tie_fallback, unsigned long *rank_rejected,
                                 unsigned long *moves, int reset)
{
    dedup_incr_stats_t &s = g_dedup_incr_stats;
    if (calls) *calls = s.re_calls;
    if (budget_exhausted) *budget_exhausted = s.re_budget_exhausted;
    if (tie_fallback) *tie_fallback = s.re_tie_fallback;
    if (rank_rejected) *rank_rejected = s.re_rank_rejected;
    if (moves) *moves = s.re_moves;
    if (reset) s.re_calls = s.re_budget_exhausted = s.re_tie_fallback = s.re_rank_rejected = s.re_moves = 0;
}
void bwamem3_dedup_incremental_set(int on) { g_dedup_incremental = on ? 1 : 0; }
void bwamem3_dedup_incr_stats(unsigned long *calls, unsigned long *budget_exhausted,
                              unsigned long *tie_fallback, unsigned long *moves, int reset)
{
    if (calls) *calls = g_dedup_incr_stats.calls;
    if (budget_exhausted) *budget_exhausted = g_dedup_incr_stats.budget_exhausted;
    if (tie_fallback) *tie_fallback = g_dedup_incr_stats.tie_fallback;
    if (moves) *moves = g_dedup_incr_stats.moves;
    if (reset) g_dedup_incr_stats.calls = g_dedup_incr_stats.budget_exhausted =
               g_dedup_incr_stats.tie_fallback = g_dedup_incr_stats.moves = 0;
}
void bwamem3_dedup_perm_sort_by_score(int n, mem_alnreg_t *a)
{
    mem_alnreg_t *tmp = n > 0 ? dedup_gather_buf(n) : NULL;   /* the word plans read a[0] */
    if (tmp == NULL) { ks_introsort(mem_ars, n, a); return; }
    dedup_perm_sort_by_score(n, a, tmp);
    memcpy(a, tmp, (size_t)n * sizeof(*a));
}

/* The primary-marking sorts. mem_mark_primary_se orders a read's regions by
 * alnreg_hlt (score descending, then is_alt ascending, then a per-region
 * tie-break hash) and, when the read has both primary-assembly and ALT hits,
 * re-sorts them by alnreg_hlt2 (is_alt, then score, then the hash). The hash is
 * hash_64(id + i), i being the region's index on entry to mem_mark_primary_se,
 * and nothing but these two sorts reads it, so the region does not store it.
 *
 * hash_64 is a bijection on 64-bit words (every step adds a shifted complement,
 * xorshifts, or multiplies by an odd constant, and each is invertible), so the
 * hashes of id + i for i in [0, n) are pairwise distinct. Both comparators are
 * then strict total orders on the regions of one call: no two regions compare
 * equal, the sorted order is unique, and any correct sort gives the same array
 * as bwa's ks_introsort on records that carried the hash.
 *
 * The keys, 34 bits: `score` descending is the strictly decreasing bijection
 * score -> UINT32_MAX - (score ^ 0x80000000) from int32 to uint32, and the
 * signed 2-bit `is_alt` (-2..1) ascending is is_alt + 2 in 2 bits. alnreg_hlt
 * keys on score_key << 2 | alt_key; alnreg_hlt2 on alt_key << 32 | score_key.
 * The fields sit in disjoint bit ranges, so x sorts before y under the
 * comparator iff (key, hash)(x) < (key, hash)(y). bwamem3_sort_orders_agree
 * checks this on extreme values.
 *
 * The first sort orders one 128-bit word per region, key (34 bits) above hash
 * (64) above position (30): the words are distinct and order as the
 * comparator. The ALT re-sort needs no hash: its key holds the same two
 * fields, so its runs of equal keys are the first sort's, which that sort left
 * in hash order; position order inside a run is hash order, and the re-sort
 * orders one 64-bit word, key << 30 | position. Calls of 2^30 or more regions
 * (none occur in practice), or a compiler without 128-bit integers, take a
 * comparison sort on the same orders. */
static inline uint64_t primary_score_key(int score)
{
    return (uint64_t)(UINT32_MAX - ((uint32_t)score ^ 0x80000000u));
}
static inline uint64_t primary_alt_key(int is_alt) { return (uint64_t)(is_alt + 2) & 3; }
static inline uint64_t primary_hlt_key(const mem_alnreg_t &r)
{
    return primary_score_key(r.score) << 2 | primary_alt_key(r.is_alt);
}
static inline uint64_t primary_hlt2_key(const mem_alnreg_t &r)
{
    return primary_alt_key(r.is_alt) << 32 | primary_score_key(r.score);
}
#define PRIMARY_POS_BITS 30
#define PRIMARY_POS_MASK ((UINT64_C(1) << PRIMARY_POS_BITS) - 1)

/* Calls of at most PRIMARY_SMALL_N regions, most calls, order their regions
 * by insertion over stack arrays instead: no scratch lookup and no sort call,
 * which cost more than the sort itself at these sizes. perm[0, n) gets the
 * order of the (k, t) pairs, both strictly increasing; the pairs are distinct,
 * so this is the order the word sorts give. */
#define PRIMARY_SMALL_N 4
static inline void primary_small_order(int n, const uint64_t *k, const uint64_t *t, uint32_t *perm)
{
    for (int j = 0; j < n; ++j) {
        int i = j;
        while (i > 0 && (k[perm[i - 1]] > k[j] || (k[perm[i - 1]] == k[j] && t[perm[i - 1]] > t[j]))) {
            perm[i] = perm[i - 1];
            --i;
        }
        perm[i] = (uint32_t)j;
    }
}

/* A primary sort's scratch, in this thread's dedup pair buffer: 16 n bytes of words (at the
 * allocation's 16-byte alignment) and the permutation. Out of memory here is fatal (no fallback sort). */
static void *primary_scratch(int n, uint32_t **perm)
{
    char *b = (char *)dedup_pair_buf((size_t)n * 20);
    xassert(b != NULL, "out of memory: primary-marking sort scratch");
    *perm = (uint32_t *)(b + (size_t)n * 16);
    return b;
}

/* Put the regions in the order `perm` names, a[j] = (old) a[perm[j]], one
 * cycle at a time through a single temporary, so each region moves about once.
 * Leaves perm[j] == j. */
static void primary_apply_order(int n, mem_alnreg_t *a, uint32_t *perm)
{
    for (int j = 0; j < n; ++j) {
        uint32_t src = perm[j];
        if (src == (uint32_t)j) continue;
        const mem_alnreg_t tmp = a[j];
        uint32_t k = (uint32_t)j;
        do {
            a[k] = a[src];
            perm[k] = k;
            k = src;
            src = perm[k];
        } while (src != (uint32_t)j);
        a[k] = tmp;
        perm[k] = k;
    }
}

/* The first sort on one 64-bit word per region when it can be shown exact,
 * which is almost always: from the top bit down, the key as its offset from
 * the call's smallest key (wk bits, the key range's width), the top wh = 63 -
 * wk - wi bits of the hash (at most `hash_cap`), and the position (wi bits).
 * Truncating the hash keeps its order but may tie two hashes; if no two sorted
 * words agree above the position, every run of equal keys is in strictly
 * increasing truncated-hash order, which is the full hashes' order, so perm
 * gets the 128-bit word's order and this returns 1. Otherwise (or when fewer
 * than 16 hash bits would be left) it returns 0 and the caller sorts the
 * 128-bit words. `w` holds n words. */
static int primary_sort_hlt64(int n, const mem_alnreg_t *a, int64_t id, uint64_t *w,
                              uint32_t *perm, int hash_cap)
{
    uint64_t kmin = UINT64_MAX, kmax = 0;
    for (int j = 0; j < n; ++j) {
        const uint64_t k = primary_hlt_key(a[j]);
        w[j] = k;
        kmin = k < kmin ? k : kmin;
        kmax = k > kmax ? k : kmax;
    }
    const int wk = dedup_bit_width(kmax - kmin), wi = dedup_bit_width((uint64_t)(n - 1));
    int wh = 63 - wk - wi;
    if (wh > hash_cap) wh = hash_cap;
    if (wh < (hash_cap < 16 ? 1 : 16)) return 0;
    for (int j = 0; j < n; ++j)   /* every shift is below 64: wh >= 1 and wh + wi <= 63 */
        w[j] = (w[j] - kmin) << (wh + wi) | (hash_64(id + j) >> (64 - wh)) << wi | (uint64_t)j;
    dedup_sort_words(n, w);
    for (int j = 1; j < n; ++j)
        if (((w[j - 1] ^ w[j]) >> wi) == 0) return 0;
    const uint64_t mask = (UINT64_C(1) << wi) - 1;
    for (int j = 0; j < n; ++j) perm[j] = (uint32_t)(w[j] & mask);
    return 1;
}

/* mem_mark_primary_se's first sort: a[0, n) by alnreg_hlt with the tie-break
 * hashes hash_64(id + i). With `hash_out`, also writes the sorted regions'
 * hashes there (for the test export). `hash_cap` caps the 64-bit word's hash
 * bits (tests force truncated-hash ties with it; 64 = no cap). */
static void primary_sort_hlt(int n, mem_alnreg_t *a, int64_t id, uint64_t *hash_out,
                             int hash_cap = 64)
{
    uint32_t small_perm[PRIMARY_SMALL_N];
    uint32_t *perm = small_perm; uint64_t *w64 = NULL;
    if (n <= PRIMARY_SMALL_N) {
        uint64_t k[PRIMARY_SMALL_N], h[PRIMARY_SMALL_N];
        for (int j = 0; j < n; ++j) k[j] = primary_hlt_key(a[j]), h[j] = hash_64(id + j);
        primary_small_order(n, k, h, perm);
    } else if ((uint64_t)n <= PRIMARY_POS_MASK && (w64 = (uint64_t *)primary_scratch(n, &perm), true)
               && primary_sort_hlt64(n, a, id, w64, perm, hash_cap)) { /* perm is set before it is passed */
        /* ordered on 64-bit words */
    } else
#if defined(__SIZEOF_INT128__)
    if ((uint64_t)n <= PRIMARY_POS_MASK) {
        void *buf = primary_scratch(n, &perm);
        typedef unsigned __int128 u128;
        u128 *w = (u128 *)buf;
        for (int j = 0; j < n; ++j)
            w[j] = (u128)primary_hlt_key(a[j]) << 94 | (u128)hash_64(id + j) << PRIMARY_POS_BITS | (u128)j;
        dedup_sort_words(n, w);
        for (int j = 0; j < n; ++j) perm[j] = (uint32_t)((uint64_t)w[j] & PRIMARY_POS_MASK);
    } else
#endif
    {
        primary_scratch(n, &perm);
        for (int j = 0; j < n; ++j) perm[j] = (uint32_t)j;
        std::sort(perm, perm + n, [a, id](uint32_t x, uint32_t y) {
            const uint64_t kx = primary_hlt_key(a[x]), ky = primary_hlt_key(a[y]);
            return kx < ky || (kx == ky && hash_64(id + x) < hash_64(id + y));
        });
    }
    if (hash_out)
        for (int j = 0; j < n; ++j) hash_out[j] = hash_64(id + perm[j]);
    primary_apply_order(n, a, perm);
}

/* primary_sort_hlt with given tie-break hashes hash[i] for a[i] (not derived from an id). The
 * hashes are distinct (hash_64 is a bijection on distinct ids), so the order is total and any
 * correct sort reproduces the introsort's. Used only by the --meth-mapq shadow. */
static void primary_sort_hlt_given(int n, mem_alnreg_t *a, const uint64_t *hash)
{
    std::vector<uint32_t> perm((size_t)n);
    for (int j = 0; j < n; ++j) perm[(size_t)j] = (uint32_t)j;
    std::sort(perm.begin(), perm.end(), [a, hash](uint32_t x, uint32_t y) {
        const uint64_t kx = primary_hlt_key(a[x]), ky = primary_hlt_key(a[y]);
        return kx < ky || (kx == ky && hash[x] < hash[y]);
    });
    primary_apply_order(n, a, perm.data());
}

/* The ALT re-sort: a[0, n) by alnreg_hlt2, a[0, n) being in alnreg_hlt order
 * as primary_sort_hlt left it (position order inside a run of equal keys is
 * then hash order). With `hash`, permutes hash[0, n) with the regions. */
static void primary_sort_hlt2(int n, mem_alnreg_t *a, uint64_t *hash)
{
    uint32_t small_perm[PRIMARY_SMALL_N];
    uint32_t *perm = small_perm;
    if (n <= PRIMARY_SMALL_N) {
        uint64_t k[PRIMARY_SMALL_N], pos[PRIMARY_SMALL_N];
        for (int j = 0; j < n; ++j) k[j] = primary_hlt2_key(a[j]), pos[j] = (uint64_t)j;
        primary_small_order(n, k, pos, perm);
    } else if ((uint64_t)n <= PRIMARY_POS_MASK) {
        uint64_t *w = (uint64_t *)primary_scratch(n, &perm);
        for (int j = 0; j < n; ++j) w[j] = primary_hlt2_key(a[j]) << PRIMARY_POS_BITS | (uint64_t)j;
        dedup_sort_words(n, w);
        for (int j = 0; j < n; ++j) perm[j] = (uint32_t)(w[j] & PRIMARY_POS_MASK);
    } else {
        primary_scratch(n, &perm);
        for (int j = 0; j < n; ++j) perm[j] = (uint32_t)j;
        std::sort(perm, perm + n, [a](uint32_t x, uint32_t y) {
            const uint64_t kx = primary_hlt2_key(a[x]), ky = primary_hlt2_key(a[y]);
            return kx < ky || (kx == ky && x < y);
        });
    }
    if (hash) {
        std::vector<uint64_t> h(hash, hash + n);
        for (int j = 0; j < n; ++j) hash[j] = h[perm[j]];
    }
    primary_apply_order(n, a, perm);
}

/* The order the sorts above must reproduce, as bwa-mem2 defines it: the klib
 * introsort over records that carry their hash. Test-only reference (see the
 * bwamem3_primary_* exports below and bwamem3_mark_primary_se_ref). */
typedef struct { mem_alnreg_t r; uint64_t hash; } primary_ref_t;
#define primary_ref_lt(a, b)  ((a).r.score > (b).r.score || ((a).r.score == (b).r.score && ((a).r.is_alt < (b).r.is_alt || ((a).r.is_alt == (b).r.is_alt && (a).hash < (b).hash))))
#define primary_ref_lt2(a, b) ((a).r.is_alt < (b).r.is_alt || ((a).r.is_alt == (b).r.is_alt && ((a).r.score > (b).r.score || ((a).r.score == (b).r.score && (a).hash < (b).hash))))
KSORT_INIT(primary_ref_hlt, primary_ref_t, primary_ref_lt)
KSORT_INIT(primary_ref_hlt2, primary_ref_t, primary_ref_lt2)

/* ks_introsort of a[0, n) with hash[i] beside a[i] (alt: by alnreg_hlt2, else
 * alnreg_hlt); hash is permuted with the regions. */
static void primary_sort_ref(int n, mem_alnreg_t *a, uint64_t *hash, int alt)
{
    std::vector<primary_ref_t> v((size_t)n);
    for (int i = 0; i < n; ++i) { v[(size_t)i].r = a[i]; v[(size_t)i].hash = hash[i]; }
    if (alt) ks_introsort(primary_ref_hlt2, (size_t)n, v.data());
    else     ks_introsort(primary_ref_hlt, (size_t)n, v.data());
    for (int i = 0; i < n; ++i) { a[i] = v[(size_t)i].r; hash[i] = v[(size_t)i].hash; }
}

/* Exposed for test/unit/test_alnreg_sort_dedup.cpp. bwamem3_primary_sort_hlt:
 * mem_mark_primary_se's first sort, the hashes it derived written to
 * hash_out[0, n) in the sorted order. bwamem3_primary_sort_hlt2: the ALT
 * re-sort of a[0, n) as bwamem3_primary_sort_hlt left it, hash[i] beside a[i]
 * (in and out; only permuted, never read). bwamem3_primary_sort_ref: the
 * introsort reference for either. */
void bwamem3_primary_sort_hlt(int n, mem_alnreg_t *a, int64_t id, uint64_t *hash_out)
{
    if (n < 1) return;
    if (n == 1) { hash_out[0] = hash_64(id); return; }
    primary_sort_hlt(n, a, id, hash_out);
}
/* bwamem3_primary_sort_hlt with the 64-bit word's hash bits capped at
 * `hash_cap`, so truncated hashes tie and the 128-bit fallback runs. */
void bwamem3_primary_sort_hlt_capped(int n, mem_alnreg_t *a, int64_t id, uint64_t *hash_out, int hash_cap)
{
    if (n < 2) { bwamem3_primary_sort_hlt(n, a, id, hash_out); return; }
    primary_sort_hlt(n, a, id, hash_out, hash_cap);
}
void bwamem3_primary_sort_hlt2(int n, mem_alnreg_t *a, uint64_t *hash)
{
    if (n < 2) return;
    primary_sort_hlt2(n, a, hash);
}
void bwamem3_primary_sort_ref(int n, mem_alnreg_t *a, uint64_t *hash, int alt)
{
    primary_sort_ref(n, a, hash, alt);
}
/* 1 if the by-score words of a (index 0) and b (index 1) order as
 * dedup_psc_lt does, with a (score, rb, qb) tie exactly when the bits above the
 * index match; vacuously 1 when either rb cannot be packed (that record takes
 * the pair sort) or there are no 128-bit words. */
static int dedup_sc_words_agree(const mem_alnreg_t *a, const mem_alnreg_t *b)
{
#if DEDUP_SC_WORDS
    if (!dedup_word_keys_fit(dedup_coord_key(a->rb) | dedup_coord_key(b->rb))) return 1;
    dedup_pair_sc pa, pb;
    pa.score = a->score; pa.rb = a->rb; pa.qb = a->qb; pa.idx = 0;
    pb.score = b->score; pb.rb = b->rb; pb.qb = b->qb; pb.idx = 1;
    const dedup_u128 wa = dedup_sc_word(*a, 0), wb = dedup_sc_word(*b, 1);
    const bool tie = !dedup_psc_lt(pa, pb) && !dedup_psc_lt(pb, pa);
    const bool wtie = ((wa ^ wb) >> DEDUP_WORD_IX_BITS) == 0;
    return tie == wtie && (tie ? wa < wb : (!!dedup_psc_lt(pa, pb) == (wa < wb)));
#else
    (void)a; (void)b;
    return 1;
#endif
}

/* Exposed for test/unit/test_alnreg_sort_dedup.cpp: 1 if each order the fast
 * sorts use agrees with the comparator it stands in for on (a, b): the
 * branch-free dedup_psc_lt_bf with dedup_psc_lt, the packed by-score words with
 * dedup_psc_lt (for packable rb), and the packed primary keys
 * (with the regions' hashes ha, hb) with alnreg_hlt / alnreg_hlt2, including a
 * tie exactly when neither order holds. */
int bwamem3_sort_orders_agree(const mem_alnreg_t *a, const mem_alnreg_t *b, uint64_t ha_, uint64_t hb_)
{
    dedup_pair_sc pa, pb;
    pa.score = a->score; pa.rb = a->rb; pa.qb = a->qb; pa.idx = 0;
    pb.score = b->score; pb.rb = b->rb; pb.qb = b->qb; pb.idx = 1;
    primary_ref_t ra = {*a, ha_}, rb = {*b, hb_};
    const uint64_t ka = primary_hlt_key(*a), kb = primary_hlt_key(*b);
    const uint64_t k2a = primary_hlt2_key(*a), k2b = primary_hlt2_key(*b);
    const bool hlt_tie = !primary_ref_lt(ra, rb) && !primary_ref_lt(rb, ra);
    const bool hlt2_tie = !primary_ref_lt2(ra, rb) && !primary_ref_lt2(rb, ra);
    return ka >> 34 == 0 && kb >> 34 == 0 && k2a >> 34 == 0 && k2b >> 34 == 0 &&
           (!!primary_ref_lt(ra, rb) == (ka < kb || (ka == kb && ha_ < hb_))) &&
           (hlt_tie == (ka == kb && ha_ == hb_)) &&
           (!!primary_ref_lt2(ra, rb) == (k2a < k2b || (k2a == k2b && ha_ < hb_))) &&
           (hlt2_tie == (k2a == k2b && ha_ == hb_)) &&
           (!!dedup_psc_lt(pa, pb) == !!dedup_psc_lt_bf(pa, pb)) &&
           dedup_sc_words_agree(a, b);
}

#define PATCH_MAX_R_BW 0.05f
#define PATCH_MIN_SC_RATIO 0.90f

int mem_patch_reg(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                  uint8_t *query, const mem_alnreg_t *a, const mem_alnreg_t *b,
                  int *_w, const int8_t *mat)
{
    /* D3 (--meth, PR-4): `mat` is the per-hypothesis substitution matrix and
     * `query` the original read bases; the caller passes opt->mat + projected
     * read outside --meth so behavior is unchanged there. */
    int w, score, q_s, r_s;
    double r;
    if (bns == 0 || pac == 0 || query == 0) return 0;
    assert(a->rid == b->rid && a->rb <= b->rb);

    if (a->rb < bns->l_pac && b->rb >= bns->l_pac) return 0; // on different strands
    if (a->qb >= b->qb || a->qe >= b->qe || a->re >= b->re) return 0; // not colinear
    w = (a->re - b->rb) - (a->qe - b->qb); // required bandwidth
    w = w > 0? w : -w; // l = abs(l)
    r = (double)(a->re - b->rb) / (b->re - a->rb) - (double)(a->qe - b->qb) / (b->qe - a->qb); // relative bandwidth
    r = r > 0.? r : -r; // r = fabs(r)

    if (bwa_verbose >= 4)
        fprintf(stderr, "* potential hit merge between [%d,%d)<=>[%ld,%ld) and "
               "[%d,%d)<=>[%ld,%ld), @ %s; w=%d, r=%.4g\n",
               a->qb, a->qe, (long)a->rb, (long)a->re, b->qb, b->qe,
               (long)b->rb, (long)b->re, bns->anns[a->rid].name, w, r);

    if (a->re < b->rb || a->qe < b->qb) // no overlap on query or on ref
    {
        if (w > opt->w<<1 || r >= PATCH_MAX_R_BW) return 0; // the bandwidth or the relative bandwidth is too large
    } else if (w > opt->w<<2 || r >= PATCH_MAX_R_BW*2) return 0; // more permissive if overlapping on both ref and query

    // global alignment
    w += a->w + b->w;
    w = w < opt->w<<2? w : opt->w<<2;

    if (bwa_verbose >= 4)
        fprintf(stderr, "* test potential hit merge with global alignment; w=%d\n", w);

    /* bwa_gen_cigar2's call (no NM, MD unused), at mat's alphabet: under
     * --meth-context cpg a mat7 matrix, whose window bwa_gen_cigar4 labels. */
    bwa_gen_cigar4(mat, meth_mat_m(opt, mat), bns, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, w,
                   bns->l_pac, pac, b->qe - a->qb, query + a->qb, a->rb, b->re,
                   &score, 0, 0, 0, 1);

    q_s = (int)((double)(b->qe - a->qb) / ((b->qe - b->qb) + (a->qe - a->qb)) *
                (b->score + a->score) + .499); // predicted score from query

    r_s = (int)((double)(b->re - a->rb) / ((b->re - b->rb) + (a->re - a->rb)) *
                (b->score + a->score) + .499); // predicted score from ref

    if (bwa_verbose >= 4)
        fprintf(stderr, "* score=%d;(%d,%d)\n", score, q_s, r_s);

    if ((double)score / (q_s > r_s? q_s : r_s) < PATCH_MIN_SC_RATIO) return 0;
    *_w = w;
    return score;
}
/*********************************
 * Test if a seed is good enough *
 *********************************/

#define MEM_SHORT_EXT 50
#define MEM_SHORT_LEN 200

#define MEM_HSP_COEF 1.1f
#define MEM_MINSC_COEF 5.5f
#define MEM_SEEDSW_COEF 0.05f

/* The window pass's redundancy test for q (earlier in `re` order) and p (later),
 * shared by the window pass (sort_dedup_patch_impl) and the mate-rescue
 * settled-insert check (mem_rescue_settled_check), so the copies cannot drift
 * apart. The span form serves the check's index entries. */
static inline int dedup_redundant_span(const mem_opt_t *opt, int64_t q_rb, int64_t q_re, int q_qb, int q_qe,
                                       int64_t p_rb, int64_t p_re, int p_qb, int p_qe)
{
    const int64_t or_ = q_re - p_rb;                                   // overlap length on the reference
    const int64_t oq = q_qb < p_qb ? q_qe - p_qb : p_qe - q_qb;        // overlap length on the query
    const int64_t mr = q_re - q_rb < p_re - p_rb ? q_re - q_rb : p_re - p_rb;   // min ref len
    const int64_t mq = q_qe - q_qb < p_qe - p_qb ? q_qe - q_qb : p_qe - p_qb;   // min qry len
    return mem_overlap_redundant(opt, or_, mr) && mem_overlap_redundant(opt, oq, mq);
}

static inline int dedup_redundant(const mem_opt_t *opt, const mem_alnreg_t *q, const mem_alnreg_t *p)
{
    return dedup_redundant_span(opt, q->rb, q->re, q->qb, q->qe, p->rb, p->re, p->qb, p->qe);
}

/* The body of mem_sort_dedup_patch and mem_dedup_only_fixpoint. `fixpoint_out`,
 * if non-NULL, receives 1 when the returned array is provably a fixed point of a
 * dedup-only call (bns == NULL), i.e. calling mem_sort_dedup_patch(opt, 0, 0, 0,
 * n_out, a) again on it, unmodified, would leave every byte of a[0, n_out)
 * unchanged. See mem_dedup_only_fixpoint for the argument. */
static int sort_dedup_patch_impl(const mem_opt_t *opt, const bntseq_t *bns,
                                 const uint8_t *pac, uint8_t *query, int n,
                                 mem_alnreg_t *a, const int8_t *mat, int *fixpoint_out,
                                 int *rids_nest_out = NULL)
{
    /* D3 (--meth, PR-4): `mat` is the per-read OT/OB matrix and `query` the
     * original read bases (the caller threads both under --meth); outside --meth
     * `mat` is opt->mat and `query` the normal read, so behavior is unchanged.
     * All of a read's alnregs share one hypothesis under directional --meth, so a
     * single per-read matrix is correct for the colinear merge below. mat == NULL
     * (the default used by dedup-only callers, e.g. mate rescue passing 0,0,0)
     * resolves to opt->mat — those callers also pass bns==0 so no patch SW runs. */
    if (mat == NULL) mat = opt->mat;
    int m, i, j;
    /* n <= 1 returns without touching the array, so a repeat call does too. */
    if (fixpoint_out) *fixpoint_out = (bns == NULL);
    /* `rids_nest_out`, if non-NULL, receives 1 when no record of the window pass's `re` order ends
     * inside a later record (re in (rb, re]) of another rid: the condition the settled-list
     * argument (mem_rescue_list_insert) needs, checked where each record's walk stops. */
    if (rids_nest_out) *rids_nest_out = 1;
    if (n <= 1) return n;

    /* The default path reorders the 88-byte records by sorting a (key,index)
     * permutation and gathering once, which drops the per-call save-copy the
     * in-place tie-detection scheme pays (dedup_perm_sort_by_re/_by_score). The
     * gather writes a DIFFERENT buffer than it reads, so the two sorts ping-pong
     * a<->scr and the final records land back in the caller's own array `a_orig`.
     * `scr` is the gather target, sized to the entry n; NULL disables the
     * permutation form (small n, --fast, or scratch OOM), leaving the exact
     * in-place behaviour. The dedup loop below operates on `a`, which the sort1
     * swap may repoint at `scr`. */
    mem_alnreg_t *const a_orig = a;
    const int n_in = n;
    mem_alnreg_t *scr = (!opt->alnreg_sort_fast && n >= DEDUP_PERM_MIN)
                        ? dedup_gather_buf(n) : NULL;
    /* Dedup-only callers (the mate-rescue sites, bns == NULL) take the
     * incremental by-score sort: keep each gathered record's input position
     * through the compaction so the survivors can be read back in input order
     * (see dedup_incr_sort_by_score). NULL = today's permutation sort. */
    uint32_t *idx = (scr != NULL && bns == NULL && g_dedup_incremental)
                    ? dedup_idx_buf(n) : NULL;

    /* Default: bwa-mem2's re-only comparator, ordered exactly as klib introsort
     * would order it -- reproducing upstream's dedup outcome. --fast: strict total
     * order + pdqsort unconditionally, resolving equal-`re` ties differently. */
    if (opt->alnreg_sort_fast) pdqsort_mem_ars2(n, a);       // sort by the END position, not START!
    else if (scr) {
        /* Dedup-only callers start the `re` sort from the previous call's
         * order (dedup_re_rank); the OOM path reports no permutation. */
        const int ok = (idx != NULL) ? dedup_incr_sort_by_re(n, a, scr, idx)
                                     : dedup_perm_sort_by_re(n, a, scr, NULL);
        if (!ok) idx = NULL;
        mem_alnreg_t *t = a; a = scr; scr = t;
    }
    else           dedup_sort_by_re(n, a);

    /* Fixed-point condition 1 of 2: `a` is now sorted by `re`; a tied `re`
     * means the sorted order is not unique (see mem_dedup_only_fixpoint). */
    if (fixpoint_out && *fixpoint_out)
        for (i = 1; i < n; ++i)
            if (a[i].re == a[i - 1].re) { *fixpoint_out = 0; break; }

    for (i = 0; i < n; ++i) a[i].n_comp = 1;
    for (i = 1; i < n; ++i)
    {
        mem_alnreg_t *p = &a[i];
        if (p->rid != a[i-1].rid || p->rb >= a[i-1].re + opt->max_chain_gap) {
            if (rids_nest_out && p->rid != a[i-1].rid && a[i-1].re > p->rb) *rids_nest_out = 0;
            continue; // then no need to go into the loop below
        }

        for (j = i - 1; j >= 0 && p->rid == a[j].rid && p->rb < a[j].re + opt->max_chain_gap; --j) {
            mem_alnreg_t *q = &a[j];
            int score, w;
            if (q->qe == q->qb) continue; // a[j] has been excluded
            if (dedup_redundant(opt, q, p)) { // one of the hits is redundant
                if (p->score < q->score)
                {
                    p->qe = p->qb;
                    break;
                }
                else q->qe = q->qb;
            }
            else if (q->rb < p->rb && (score = mem_patch_reg(opt, bns, pac, query, q, p, &w, mat)) > 0) { // then merge q into p
                mem_alnreg_add_comp(p, q);
                p->seedcov = p->seedcov > q->seedcov? p->seedcov : q->seedcov;
                p->sub = p->sub > q->sub? p->sub : q->sub;
                p->csub = p->csub > q->csub? p->csub : q->csub;
                p->qb = q->qb, p->rb = q->rb;
                p->truesc = p->score = score;
                p->w = w;
                q->qb = q->qe;
            }
        }
        /* The walk stopped at a[j] (or, with p excluded, broke at a same-rid a[j]). */
        if (rids_nest_out && j >= 0 && a[j].rid != p->rid && a[j].re > p->rb) *rids_nest_out = 0;
    }
    for (i = 0, m = 0; i < n; ++i) // exclude identical hits
        if (a[i].qe > a[i].qb) {
            if (m != i) { a[m] = a[i]; if (idx) idx[m] = idx[i]; }
            ++m;
        }
    /* Fixed-point condition 2 of 2: the window pass excluded nothing. */
    if (fixpoint_out && m != n) *fixpoint_out = 0;
    n = m;
    /* Remember this call's `re` order on the survivors (positions in the
     * compacted, still re-ordered array) so a following dedup-only call can
     * start its `re` sort from it. Perf-only scratch, see mem_alnreg_t. */
    for (i = 0; i < n; ++i) a[i].dedup_re_rank = i + 1;
    if (opt->alnreg_sort_fast)                 pdqsort_mem_ars(n, a);
    else if (scr && n >= DEDUP_PERM_MIN) {
        if (idx) dedup_incr_sort_by_score(n, a, scr, idx, n_in);
        else     dedup_perm_sort_by_score(n, a, scr);
        mem_alnreg_t *t = a; a = scr; scr = t;
    }
    else                                       dedup_sort_by_score(n, a);
    /* Return the records to the caller's own buffer. With both sorts permuting
     * (the common large-n case) the a<->scr ping-pong already leaves `a == a_orig`
     * and this is a no-op; the copy only runs when an odd number of gathers landed
     * the data in `scr` (e.g. dedup shrank n below DEDUP_PERM_MIN before sort2),
     * and then only over the few surviving records. */
    if (a != a_orig) memcpy(a_orig, a, (size_t)n * sizeof(*a));
    /* The historical post-sort exact-duplicate passes (mark then exclude regions
     * sharing (score, rb, qb)) have been removed: they are provably dead. Any two
     * regions with equal (rb, qb) have the shorter fully contained in the longer,
     * so on the reference or_ == mr and on the query oq >= mq; with the hardcoded
     * mask_level_redun = 0.95 (< 1) the sliding-window merge above always takes
     * its redundant branch (or_ > 0.95*mr && oq > 0.95*mq) and drops one of them.
     * Same-read alignments sharing rb are always within max_chain_gap, so the pair
     * is always in-window. Hence the exact-(score,rb,qb)-duplicate case is a strict
     * subset of what the merge already removes. Confirmed empirically: 0 removals
     * across 337M regions on HG002 WGS, and SAM output byte-identical. The by-score
     * sort is retained — its ordering is relied on downstream by mem_mark_primary_se
     * / mem_pair (removing it changes primary selection). */
    return n;
}

int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                         const uint8_t *pac, uint8_t *query, int n,
                         mem_alnreg_t *a, const int8_t *mat)
{
    return sort_dedup_patch_impl(opt, bns, pac, query, n, a, mat, NULL);
}

/* The dedup-only call mem_sort_dedup_patch(opt, 0, 0, 0, n, a) -- same result,
 * byte for byte -- that also reports whether its output is a FIXED POINT:
 * *fixpoint_out = 1 guarantees that repeating the call on the returned
 * a[0, n_out), unmodified, would return n_out and leave every byte unchanged, so
 * a caller that has not touched the array since may skip the repeat.
 *
 * It is set iff (1) the `re` sort saw no tied `re` and (2) the window pass
 * excluded nothing (n_out == n_in), or trivially iff n <= 1. Why that suffices:
 * call 1 sorts its input by `re` into X. With no tied `re` the sorted order is
 * unique, so every sort path (pdqsort, introsort, the incremental and
 * permutation forms, --fast's total order) produces X from ANY arrangement of
 * the same records. Call 1 then sets n_comp = 1 on X, runs the window pass --
 * which, with bns == NULL (mem_patch_reg returns 0, so nothing is merged),
 * reads only rid/rb/re/qb/qe/score and writes only qe (on exclusion) -- stamps
 * dedup_re_rank = i + 1 and sorts by score into Z = the returned array. Call 2's
 * input is Z: the records of X with only n_comp (now 1) and dedup_re_rank
 * changed, neither of which the `re` sort reads. So call 2's `re` sort yields X
 * again with those two fields as call 1 left them; setting n_comp = 1 makes it
 * byte-identical to call 1's array at the same point; the window pass therefore
 * makes the same (empty) set of exclusions; the ranks are restamped to the same
 * values; and the by-score sort receives the byte-identical array call 1's did.
 * That sort is a deterministic function of its input array (its starting-order
 * hints only affect time, see dedup_incr_sort_by_score), so call 2 returns Z.
 * Condition (1) is essential: on a tie the `re` permutation depends on input
 * order, which differs between the calls. Condition (2) keeps the argument
 * one of identical arrays rather than of which pairs a shorter array's window
 * pass evaluates; exclusions are rare in rescue (~1 in 30k records), so it
 * forfeits almost nothing. Covered by test/unit/test_alnreg_sort_dedup.cpp. */
int mem_dedup_only_fixpoint(const mem_opt_t *opt, int n, mem_alnreg_t *a, int *fixpoint_out)
{
    return sort_dedup_patch_impl(opt, NULL, NULL, NULL, n, a, NULL, fixpoint_out);
}

/* ---- The mate-rescue list: settled inserts --------------------------------------------------
 *
 * Mate rescue adds hits to the mate's list one orientation at a time and, after each orientation
 * that ran, the reference behaviour reruns the dedup-only pass (mem_sort_dedup_patch with bns ==
 * NULL: sort by re, a window pass that can only exclude, sort by (score, rb, qb)). Most hits
 * interact with nothing, and then the pass only places them. The steps below skip the pass where
 * that is provable, and keep such hits appended at the list's tail until their order is read.
 *
 * Settled lists. Let L be the output of a dedup-only pass whose input had at least two records,
 * run with 0 <= mask_level_redun < 1 and max_chain_gap >= 0, every record of which is clean
 * (rid >= 0, re > rb; the compaction already leaves qe > qb), and in whose `re` order no record
 * ends inside a later record (re in (rb, re]) of another rid: true of real regions, which lie on
 * the contig their rid names, and checked by the pass where each record's walk stops
 * (sort_dedup_patch_impl's rids_nest_out). Then no two records of L are redundant:
 *  - a pair disjoint on the reference has an overlap or_ <= 0, which never passes the test
 *    (mask_level_redun >= 0);
 *  - in a pair that overlaps, every record whose re falls between theirs, the pair's earlier one
 *    included, ends inside the later one and so shares its rid; and the later one's rb lies below
 *    the earlier one's re, so within max_chain_gap. The pass that made L therefore walked from
 *    the later record to the earlier, both alive, and tested them: had the test passed, one of
 *    them would have been excluded. On a tied re the two may have been tested in the other order,
 *    but then the reference overlap is at least the shorter span whichever comes first, which
 *    passes (mask_level_redun < 1), and the query overlap differs between the orders only when qb
 *    is tied too, where it is again at least the shorter span: the test reads the same both ways.
 * A pass on L, in any order, thus excludes nothing; and two records equal on (score, rb, qb) share
 * rb and qb, which makes them redundant, so the closing sort's key is a strict total order on L.
 * The pass returns L as it is, n_comp = 1 included, restamping only dedup_re_rank. That is
 * `settled`, which mem_dedup_only_fixpoint's own fixed-point proof (no tied re, no exclusion)
 * also gives, under any options and records.
 *
 * Settled inserts. Add a clean hit b to such an L. If every record overlapping b on the reference
 * shares b's rid and fails the redundancy test against b (the later re in the later role; on a
 * tied re either order reads the same, as above), L + b again holds only clean records, no
 * redundant pair and no record ending inside another of another rid, so the pass would return it
 * sorted, b in its by-score slot, and the argument repeats for the next hit. Such a hit is appended with the n_comp = 1 the pass gives it, and no
 * pass runs. mem_rescue_settle_order moves the appended hits into their slots with one merge when
 * the order is next read: before a hit that needs the full pass is placed by score, so that pass
 * sees exactly the array the reference gives it, and when the caller is done with the list. A hit
 * the check refuses goes to the full pass, placed by score as before; the check ignores how far
 * the window pass reaches, so it may refuse a hit the pass would only have placed.
 *
 * dedup_re_rank, the perf-only starting order of the next pass's re sort, is not restamped by an
 * append: the old records keep distinct ranks in [1, n] and the hits stay unranked (0), a hint
 * that sort validates and accepts. Every other byte matches the reference. */

/* Whether a record with these spans and rid lets b be appended: disjoint from b on the reference,
 * or on b's rid and not redundant with it. */
static inline int settled_pair_ok(const mem_opt_t *opt, const mem_alnreg_t &b, int64_t rb, int64_t re,
                                  int32_t rid, int qb, int qe)
{
    if (rb >= b.re || re <= b.rb) return 1;
    if (rid != b.rid) return 0;
    return re <= b.re ? !dedup_redundant_span(opt, rb, re, qb, qe, b.rb, b.re, b.qb, b.qe)
                      : !dedup_redundant_span(opt, b.rb, b.re, b.qb, b.qe, rb, re, qb, qe);
}

namespace {
struct SettledIxEntry { int64_t re, rb; int32_t rid, qb, qe; };
static inline bool settled_ix_re_lt(const SettledIxEntry &x, const SettledIxEntry &y) { return x.re < y.re; }

/* Append the spans of src[0, n) to `s` in re order: the packed words of dedup_re_word are sorted
 * and each span is written once. An re they cannot hold, or no scratch, sorts the spans instead.
 * The two may order equal re differently; mem_rescue_settled_check reads the same either way. */
template <typename R>
static void settled_ix_append_by_re(std::vector<SettledIxEntry> &s, size_t n, const R *src)
{
    const auto put = [&s](const R &q) { s.push_back(SettledIxEntry{ q.re, q.rb, q.rid, q.qb, q.qe }); };
    uint64_t *w = n <= DEDUP_WORD_MAX_N ? (uint64_t *)dedup_pair_buf(n * sizeof(uint64_t)) : NULL, acc = 0;
    if (w != NULL)
        for (size_t i = 0; i < n; ++i) { acc |= dedup_coord_key(src[i].re); w[i] = dedup_re_word(src[i].re, (int)i); }
    if (w != NULL && dedup_word_keys_fit(acc)) {
        dedup_sort_words((int)n, w);
        for (size_t i = 0; i < n; ++i) put(src[w[i] & DEDUP_WORD_IX_MASK]);
        return;
    }
    const std::ptrdiff_t m = (std::ptrdiff_t)s.size();
    for (size_t i = 0; i < n; ++i) put(src[i]);
    std::sort(s.begin() + m, s.end(), settled_ix_re_lt);
}
}  // namespace

/* A settled list's spans by re, for the overlap query of mem_rescue_settled_check: the regions
 * overlapping b are those with re > b.rb and rb < b.re, and rb >= re - max_len. It is not a
 * rescue_rb_index (the sorted mate-rb copy): the key (re, not rb), the payload (the spans, rid
 * and query span the redundancy test reads), the query (an overlap range bounded by max_len, not
 * four orientation windows) and the update (a batched unsorted tail, since appends come between
 * queries) all differ. One per thread (mem_rescue_settled_ix_tls): only one list state may hold it
 * at a time (mem_rescue_dedup_state_t). */
struct mem_rescue_settled_ix {
    std::vector<SettledIxEntry> s;     /* sorted by re */
    std::vector<SettledIxEntry> tail;  /* added since the last merge, unsorted */
    int64_t max_len = 0;
    int live = 0;
    void drop() { live = 0; s.clear(); tail.clear(); max_len = 0; }
    void add(const mem_alnreg_t &q) {
        tail.push_back(SettledIxEntry{ q.re, q.rb, q.rid, q.qb, q.qe });
        if (q.re - q.rb > max_len) max_len = q.re - q.rb;
        if (tail.size() > 16) {
            const size_t m = s.size();
            settled_ix_append_by_re(s, tail.size(), tail.data());
            std::inplace_merge(s.begin(), s.begin() + (std::ptrdiff_t)m, s.end(), settled_ix_re_lt);
            tail.clear();
        }
    }
};

mem_rescue_settled_ix *mem_rescue_settled_ix_tls(void)
{
    static thread_local mem_rescue_settled_ix ix;
    return &ix;
}

void mem_rescue_settled_ix_build(mem_rescue_settled_ix *ix, int n, const mem_alnreg_t *a)
{
    /* Every state that held the index dropped it (live = 0), so a live one belongs to another
     * state still between its build and drop, whose checks would read this list's spans. */
    xassert(!ix->live, "mem_rescue_list_insert: another mate list's state still holds this thread's "
                       "settled-list index (finish one list before starting the next)");
    ix->drop();
    ix->s.reserve((size_t)n);
    settled_ix_append_by_re(ix->s, (size_t)n, a);
    for (const SettledIxEntry &e : ix->s)
        if (e.re - e.rb > ix->max_len) ix->max_len = e.re - e.rb;
    ix->live = 1;
}

/* Whether the full dedup-only pass on a[0, n) plus b would exclude nothing, when a[0, n) holds no
 * redundant pair and only clean records (rid >= 0, re > rb, qe > qb): b is clean, and every record
 * overlapping it on the reference shares its rid and is not redundant with it. `ix`, if non-NULL
 * and built, answers the overlap query instead of a scan. Only mem_rescue_list_insert calls it (as
 * it does the two above), so none of the three is in bwamem.h. */
int mem_rescue_settled_check(const mem_opt_t *opt, int n, const mem_alnreg_t *a, const mem_alnreg_t *b,
                             const mem_rescue_settled_ix *ix)
{
    if (n < 1 || b->rid < 0 || b->re <= b->rb || b->qe <= b->qb) return 0;
    if (ix == NULL || !ix->live) {
        for (int i = 0; i < n; ++i)
            if (!settled_pair_ok(opt, *b, a[i].rb, a[i].re, a[i].rid, a[i].qb, a[i].qe)) return 0;
        return 1;
    }
    const std::vector<SettledIxEntry> &s = ix->s;
    size_t i = (size_t)(std::upper_bound(s.begin(), s.end(), SettledIxEntry{ b->rb, 0, 0, 0, 0 },
                                         settled_ix_re_lt) - s.begin());
    for (; i < s.size() && s[i].re - ix->max_len < b->re; ++i)
        if (!settled_pair_ok(opt, *b, s[i].rb, s[i].re, s[i].rid, s[i].qb, s[i].qe)) return 0;
    for (const SettledIxEntry &e : ix->tail)
        if (!settled_pair_ok(opt, *b, e.rb, e.re, e.rid, e.qb, e.qe)) return 0;
    return 1;
}

void mem_rescue_settle_order(int n, mem_alnreg_t *a, int pending)
{
    if (pending <= 0) return;
    xassert(pending <= n, "mem_rescue_settle_order: more pending records than records");
    static thread_local std::vector<mem_alnreg_t> hits;
    const int m = n - pending;
    hits.assign(a + m, a + n);
    std::sort(hits.begin(), hits.end(),
              [](const mem_alnreg_t &x, const mem_alnreg_t &y) { return mem_alnreg_score_lt(&x, &y); });
    /* Backward merge: each hit goes after every record that sorts before it. Written out rather
     * than std::inplace_merge, which allocates a temporary buffer per call; the hits' own copy is
     * the thread-local `hits`, whose capacity is kept. */
    int i = m - 1, k = n - 1;
    for (int j = pending - 1; j >= 0; --j) {
        const mem_alnreg_t &h = hits[(size_t)j];
        while (i >= 0 && mem_alnreg_score_lt(&h, &a[i])) a[k--] = a[i--];
        a[k--] = h;
    }
}

/* mem_rescue_insert_pos on a list whose scores do not increase (a dedup's by-score output), by
 * binary search: the same first index with a strictly lower score. */
static inline int mem_rescue_insert_pos_sorted(const mem_alnreg_t *a, int n, int score)
{
    int lo = 0, hi = n;
    while (lo < hi) {
        const int mid = lo + ((hi - lo) >> 1);
        if (a[mid].score < score) hi = mid;
        else lo = mid + 1;
    }
    return lo;
}

/* Whether these options admit the settled-list argument above. */
static inline int rescue_settled_opts_ok(const mem_opt_t *opt)
{
    return opt->mask_level_redun >= 0.0f && opt->mask_level_redun < 1.0f && opt->max_chain_gap >= 0;
}

int mem_rescue_list_insert(const mem_opt_t *opt, mem_alnreg_v *ma, const mem_alnreg_t *b,
                           mem_rescue_dedup_state_t *ds, int index_min_regs)
{
    int ret = 0;
    if (ds && ds->ins_ok) {
        ret = 1;
        if (ds->ix == NULL && ds->n_check >= 1 && index_min_regs >= 0 && ma->n >= (size_t)index_min_regs) {
            ds->ix = mem_rescue_settled_ix_tls();
            mem_rescue_settled_ix_build(ds->ix, (int)ma->n, ma->a);
        }
        ++ds->n_check;
        if (mem_rescue_settled_check(opt, (int)ma->n, ma->a, b, ds->ix)) {
            kv_push(mem_alnreg_t, *ma, *b);
            ma->a[ma->n - 1].n_comp = 1;
            if (ds->ix) ds->ix->add(*b);
            ++ds->pending;
            return 2;
        }
    }
    /* Placed for a full pass: on the array the reference has here, the pending hits in place. */
    if (ds && ds->pending) {
        mem_rescue_settle_order((int)ma->n, ma->a, ds->pending);
        ds->pending = 0;
    }
    /* A settled list is in by-score order, so its slot is a binary search away. */
    const bool sorted = ds && ds->settled && !ds->dirty;
    kv_push(mem_alnreg_t, *ma, *b);
    int i = (int)ma->n - 1;
    const int k = sorted ? mem_rescue_insert_pos_sorted(ma->a, i, b->score)
                         : mem_rescue_insert_pos(ma->a, i, b->score);
    if (i > k) { memmove(&ma->a[k + 1], &ma->a[k], (size_t)(i - k) * sizeof(*ma->a)); i = k; }
    ma->a[i] = *b;
    if (ds) {
        ds->dirty = 1;
        ds->ins_ok = 0;
        if (ds->ix) { ds->ix->drop(); ds->ix = NULL; }
    }
    return ret;
}

int mem_rescue_list_dedup(const mem_opt_t *opt, mem_alnreg_v *ma, mem_rescue_dedup_state_t *ds)
{
    if (ds && ds->settled && !ds->dirty) return 0;
    xassert(ds == NULL || ds->pending == 0, "mem_rescue_list_dedup: a full pass over unplaced hits");
    const int n_in = (int)ma->n;
    int fp = 0, nest = 0;
    ma->n = (size_t)sort_dedup_patch_impl(opt, NULL, NULL, NULL, n_in, ma->a, NULL, &fp, &nest);
    if (ds) {
        int ok = n_in >= 2 && nest && rescue_settled_opts_ok(opt);
        for (size_t i = 0; ok && i < ma->n; ++i)
            if (ma->a[i].rid < 0 || ma->a[i].re <= ma->a[i].rb) ok = 0;
        ds->ins_ok = ok;
        ds->settled = ok || fp;
        ds->dirty = 0;
        ds->n_check = 0;
        if (ds->ix) { ds->ix->drop(); ds->ix = NULL; }
    }
    return 1;
}

void mem_rescue_list_finish(mem_alnreg_v *ma, mem_rescue_dedup_state_t *ds)
{
    if (ds == NULL) return;
    if (ds->pending) {
        mem_rescue_settle_order((int)ma->n, ma->a, ds->pending);
        ds->pending = 0;
    }
    if (ds->ix) { ds->ix->drop(); ds->ix = NULL; }
}

// return 1 if the seed is merged into the chain
static int test_and_merge(const mem_opt_t *opt, int64_t l_pac, mem_chain_t *c,
                          ChainSeedPool &pool, const mem_seed_t *p, int seed_rid)
{
    int64_t qend, rend, x, y;
    const mem_seed_t *first = &pool.seed[c->link.head];
    const mem_seed_t *last = &pool.seed[c->link.tail];
    qend = last->qbeg + last->len;
    rend = last->rbeg + last->len;

    if (seed_rid != c->rid) return 0; // different chr; request a new chain
    if (p->qbeg >= first->qbeg && p->qbeg + p->len <= qend &&
        p->rbeg >= first->rbeg && p->rbeg + p->len <= rend)
        return 1; // contained seed; do nothing

    if ((last->rbeg < l_pac || first->rbeg < l_pac) &&
        p->rbeg >= l_pac) return 0; // don't chain if on different strand

    x = p->qbeg - last->qbeg; // always non-negtive
    y = p->rbeg - last->rbeg;
    if (y >= 0 && x - y <= opt->w && y - x <= opt->w &&
        x - last->len < opt->max_chain_gap &&
        y - last->len < opt->max_chain_gap) { // grow the chain
        pool.append(c, p);   /* may move the pool: first/last are dead here */
        return 1;
    }
    return 0; // request to add a new chain
}

int mem_seed_sw(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                int l_query, const uint8_t *query, const mem_seed_t *s,
                const int8_t *mat)
{
    /* D3 (--meth, PR-4): `mat` is the (possibly asymmetric, per-hypothesis)
     * substitution matrix for this chain; the caller passes opt->mat outside
     * --meth so behavior is unchanged there. */
    int qb, qe, rid;
    int64_t rb, re, mid, l_pac = bns->l_pac;
    uint8_t *rseq = 0;
    kswr_t x;

    if (s->len >= MEM_SHORT_LEN) return -1; // the seed is longer than the max-extend; no need to do SW
    qb = s->qbeg, qe = s->qbeg + s->len;
    rb = s->rbeg, re = s->rbeg + s->len;
    mid = (rb + re) >> 1;
    qb -= MEM_SHORT_EXT; qb = qb > 0? qb : 0;
    qe += MEM_SHORT_EXT; qe = qe < l_query? qe : l_query;
    rb -= MEM_SHORT_EXT; rb = rb > 0? rb : 0;
    re += MEM_SHORT_EXT; re = re < l_pac<<1? re : l_pac<<1;
    if (rb < l_pac && l_pac < re) {
        if (mid < l_pac) re = l_pac;
        else rb = l_pac;
    }
    if (qe - qb >= MEM_SHORT_LEN || re - rb >= MEM_SHORT_LEN) return -1; // the seed seems good enough; no need to do SW

    {
        /* Prefetch the reference window's first pac[] cache line a few instructions ahead of the
         * fetch (cf. AP6 on the CIGAR-emission path): bns_fetch_seq_into makes a random
         * ~DRAM-latency load. The head start is modest — only the scratch-resize check and
         * bns_pos2rid sit between the hint and the load — but the window is bounded by
         * MEM_SHORT_EXT (~13 packed bytes), so the pre-clamp rb used here and the post-clamp start
         * bns_get_seq_into actually reads almost always land in the same cache line. A short
         * window's first SIMD loads may start up to 4 bytes below its lowest pac byte (the
         * window-start byte on the forward strand), so they can also touch the line below, which
         * this hint does not cover.
         * bns_depos maps the strand-dependent window start (fwd pac[rb>>2]; rev
         * pac[(2*l_pac-1-rb)>>2]). Pure hint -> byte-identical. */
        {
            int is_rev_pf;  // discarded; bns_depos also reports the strand
            __builtin_prefetch(&pac[bns_depos(bns, rb, &is_rev_pf) >> 2], 0, 3);
        }
        static thread_local u8vec_scratch_t t_rseq;
        size_t want = (size_t)((re - rb) + 64);
        if (t_rseq.v.m < want) kv_resize(uint8_t, t_rseq.v, want);
        int64_t rlen;
        bns_fetch_seq_into(bns, pac, &rb, mid, &re, &rid, t_rseq.v.a, &rlen);
        rseq = t_rseq.v.a;
        /* --meth-context cpg: a mat7 matrix scores the CpG-labelled window
         * (labelled in its fetch frame, before ksw_align2's in-place reversal). */
        const int m = meth_mat_m(opt, mat);
        if (m == METH_M) meth_label_window(rseq, rlen, rb, rid, bns, pac, NULL);
        // No qry-profile cache: each seed slices a different sub-query
        // (query+qb, qe-qb), so ksw_align2 always builds a fresh profile.
        x = ksw_align2(qe - qb, (uint8_t*)query + qb, re - rb, rseq, m, mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, KSW_XSTART, NULL);
        /* rseq aliases thread-local scratch; do not free. */
    }
    return x.score;
}

int mem_chain_weight(const mem_chain_t *c)
{
    /* CL-1: fused query- and reference-axis coverage into a single seed sweep.
     * The two accumulations are independent (query coverage keys off qbeg/len,
     * reference coverage off rbeg/len), so interleaving them in one pass with a
     * separate running end per axis is byte-identical to the former two sweeps
     * -- it only halves the loop iterations (the second sweep re-read the same
     * L1-resident seeds), a tidy-up rather than a speedup. */
    int64_t qend, rend;
    int j, wq = 0, wr = 0, w;
    for (j = 0, qend = 0, rend = 0; j < c->n; ++j) {
        const mem_seed_t *s = &c->seeds[j];
        if (s->qbeg >= qend) wq += s->len;
        else if (s->qbeg + s->len > qend) wq += s->qbeg + s->len - qend;
        qend = qend > s->qbeg + s->len? qend : s->qbeg + s->len;
        if (s->rbeg >= rend) wr += s->len;
        else if (s->rbeg + s->len > rend) wr += s->rbeg + s->len - rend;
        rend = rend > s->rbeg + s->len? rend : s->rbeg + s->len;
    }
    w = wq < wr? wq : wr;
    /* Saturate at what mem_chain_t::w can actually hold. The clamp used to be
     * (1<<30)-1, three bits wider than the field, so a weight in [2^27, 2^30)
     * wrapped to a small number on store instead of staying large (#309). The
     * shared MEM_CHAIN_W_MAX keeps the two in step. */
    return w < (int)MEM_CHAIN_W_MAX ? w : (int)MEM_CHAIN_W_MAX;
}

// Skip-short-seed extension filter: in a chain that still has a long-enough
// anchor, drop seeds shorter than min_ext_len so they are never extended (their
// banded Smith-Waterman is skipped downstream) -- those short seeds are collinear
// with the anchor and its extension already covers them, so dropping them is
// near output-neutral and pure speed.
//
// A chain with NO seed >= min_ext_len is left untouched: its only evidence is
// short, so dropping it would empty the chain and the read would go unmapped.
// Such all-short chains (common on low-mappability / repetitive reads) therefore
// extend exactly as the default does. This guarantees the filter never empties a
// non-empty chain, so it can only reduce extension work, never lose a read.
//
// Stable compaction -- surviving seeds keep their order. Returns the new seed
// count. min_ext_len <= 0 is a no-op (default), byte-identical to baseline.
int mem_chain_drop_short_seeds(mem_chain_t *c, int min_ext_len)
{
    if (min_ext_len <= 0) return c->n;
    int j, k;
    for (j = 0; j < c->n; ++j)
        if (c->seeds[j].len >= min_ext_len) break;
    if (j == c->n) return c->n;            /* no anchor: all-short chain, leave intact */
    for (j = k = 0; j < c->n; ++j)
        if (c->seeds[j].len >= min_ext_len)
            c->seeds[k++] = c->seeds[j];
    c->n = k;
    return c->n;
}

/* The seed-SW screen's minimum seed length and length test: functions of
 * (opt, l_query) only. Shared by mem_flt_chained_seeds (per chain) and
 * mem_flt_chained_seeds_noop (per read) so both evaluate the same expressions. */
static inline double mem_seedsw_min_l(const mem_opt_t *opt, int l_query)
{
    return opt->min_chain_weight?
        MEM_HSP_COEF * opt->min_chain_weight : MEM_MINSC_COEF * log(l_query);
}

static inline int mem_seedsw_screen_skips(double min_l, int l_query)
{
    return min_l > MEM_SEEDSW_COEF * l_query;
}

/* 1 when mem_flt_chained_seeds leaves every chain of a read of length l_query
 * unchanged, so the caller can skip the call: the --min-ext-len filter is off
 * and the screen's length test skips every chain. With default options that
 * is every read of 2 to 724 bp (5.5 * ln(150) = 27.6 > 0.05 * 150; ln(0) and
 * ln(1) fail the test). */
int mem_flt_chained_seeds_noop(const mem_opt_t *opt, int l_query)
{
    return opt->min_ext_len <= 0
        && mem_seedsw_screen_skips(mem_seedsw_min_l(opt, l_query), l_query);
}

int mem_flt_chained_seeds_noop_memo(mem_flt_noop_memo_t *m, const mem_opt_t *opt, int l_query)
{
    if (l_query != m->l_query) {
        m->l_query = l_query;
        m->noop = mem_flt_chained_seeds_noop(opt, l_query);
    }
    return m->noop;
}

void mem_flt_chained_seeds(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                           bseq1_t *seq_, int n_chn, mem_chain_t *a)
{
    /* Upstream returned here for short reads. The per-read form of that skip is
     * mem_flt_chained_seeds_noop, which mem_kernel1_core checks before calling. */
    int i, j, k;

    /* min_l/min_HSP_score depend only on (opt, l_query), and l_query is read per
     * chain from seq_[c->seqid], so a one-entry memo on l_query computes them (and
     * the libm log()) once per run of equal-length chains instead of once per
     * chain. The sole caller, mem_kernel1_core, passes one read's chains per call,
     * so in practice that is once per call. Byte-identical: the same inputs produce the same IEEE double. */
    int    memo_l_query = -1;
    double memo_min_l = 0.0;
    int    memo_min_HSP_score = 0;

    /* D3 (--meth, PR-4): the chained-seed SW filter must score the ORIGINAL read
     * against the original ref with the per-chain asymmetric matrix, same as
     * extension — otherwise it over-penalizes bisulfite conversions and drops
     * borderline seeds (the PR-3 placeholder concern). meth_qbuf is the reusable
     * 2-bit encode of meth_orig_seq (same orientation as seq, per bwa.h). */
    uint8_t *meth_qbuf = NULL;
    int      meth_qbuf_cap = 0;

    for (i = 0; i < n_chn; ++i)
    {
        mem_chain_t *c = &a[i];
        const uint8_t *query = (uint8_t*) seq_[c->seqid].seq;
        int l_query = seq_[c->seqid].l_seq;

        // Skip-short-seed extension filter (opt->min_ext_len). Placed BEFORE the
        // MEM_SEEDSW_COEF screen `continue` below, which is skipped for typical
        // read lengths -- dropping seeds inside that loop would no-op on the main
        // workload. Off (min_ext_len==0): no-op, output byte-identical.
        mem_chain_drop_short_seeds(c, opt->min_ext_len);
        if (c->n == 0) continue;  /* Defensive: drop_short_seeds never empties a
                                   * non-empty chain (it leaves all-short chains
                                   * intact), but the meth block below reads
                                   * seeds[0], so guard regardless. */

        double min_l;
        int min_HSP_score;
        if (l_query == memo_l_query) {          /* same read length as the previous chain */
            min_l = memo_min_l;
            min_HSP_score = memo_min_HSP_score;
        } else {
            min_l = mem_seedsw_min_l(opt, l_query);
            /* Clamped rather than converted when a large -W pushes it past
             * INT_MAX, where the (int) conversion is undefined: no score
             * reaches INT_MAX, and the screen below skips such a chain on any
             * read shorter than ~300 Mbp before the value is read. */
            const double hsp = opt->a * min_l + .499;
            min_HSP_score = hsp < (double)INT_MAX ? (int)hsp : INT_MAX;
            memo_l_query = l_query; memo_min_l = min_l; memo_min_HSP_score = min_HSP_score;
        }
        /* Tested before the --meth decode below: a chain that is not screened
         * never reads `query` or `mat`, so decoding the read for it is dead work. */
        if (mem_seedsw_screen_skips(min_l, l_query)) continue;

        /* D3 (--meth, PR-4): swap to the original read + per-hypothesis matrix. */
        const int8_t *mat = opt->mat;
        if (opt->meth_mode && seq_[c->seqid].meth_orig_seq != NULL) {
            if (l_query > meth_qbuf_cap) {
                meth_qbuf_cap = l_query;
                /* CodeRabbit: don't assign realloc() result back to meth_qbuf
                 * directly — a NULL return would leak the old buffer. */
                uint8_t *meth_qbuf_new = (uint8_t *) realloc(meth_qbuf, (size_t) meth_qbuf_cap);
                xassert(meth_qbuf_new != NULL, "out of memory: meth_qbuf_new");
                meth_qbuf = meth_qbuf_new;
            }
            const char *os = seq_[c->seqid].meth_orig_seq;
            if (l_query > 0) nst_nt4_decode4_copy(meth_qbuf, (const unsigned char *) os, (size_t) l_query);
            query = meth_qbuf;
            /* D3 (--meth, fix): strand-adjusted hypothesis — this chain's seeds
             * are single-strand; a reverse chain (seeds[0].rbeg >= l_pac) extends
             * against the RC reference, flipping the conversion's freed cell. */
            int hyp = c->meth_hypothesis;
            if (hyp >= 0 && c->seeds[0].rbeg >= bns->l_pac) hyp ^= 1;
            int m_unused;   /* mem_seed_sw reads it back from the matrix (meth_mat_m) */
            mat = meth_model_mat(opt, hyp, &m_unused);
        }

        for (j = k = 0; j < c->n; ++j)
        {
            mem_seed_t *s = &c->seeds[j];
            s->score = mem_seed_sw(opt, bns, pac, l_query, query, s, mat);
            if (s->score < 0 || s->score >= min_HSP_score)
            {
                s->score = s->score < 0? s->len * opt->a : s->score;
                c->seeds[k++] = *s;
            }
        }
        c->n = k;
    }
    free(meth_qbuf);  /* NULL outside --meth; free() is NULL-safe */
}

/* Fill w[] with the chain weights, set *w_best to the largest, and return whether the
 * weights never increase. */
static inline bool chain_weights(const mem_chain_t *a, int n, int *w, int *w_best)
{
    bool sorted = true;
    *w_best = 0;
    for (int i = 0; i < n; i++) {
        w[i] = a[i].w > 0 ? a[i].w : mem_chain_weight(&a[i]);
        if (w[i] > *w_best) *w_best = w[i];
        if (i > 0 && w[i] > w[i - 1]) sorted = false;
    }
    return sorted;
}

/* Rank of chain i by (weight desc, index asc). mem_chain_flt leaves the chains sorted
 * by descending weight, and then the rank is the index. Counting it for every chain is
 * quadratic, so that is only the fallback for an unsorted list. */
static inline int chain_rank(const int *w, int n, int i, bool sorted)
{
    if (sorted) return i;
    int rank = 0;
    for (int j = 0; j < n; j++)
        if (j != i && (w[j] > w[i] || (w[j] == w[i] && j < i))) rank++;
    return rank;
}

/* Append chain c, of weight w, to the dropped chains. n_chains: how many chains the read
 * has, a bound on the list that makes one allocation enough. */
static inline void dropped_push(mem_dropped_v *v, const mem_chain_t *c, int w, int n_chains)
{
    if (v->a == NULL) {
        v->a = (mem_dropped_t *) malloc(n_chains * sizeof(mem_dropped_t));
        xassert(v->a != NULL, "out of memory: dropped chains");
        v->m = n_chains;
    }
    xassert(v->n < v->m, "more dropped chains than chains");
    const mem_seed_t *last = &c->seeds[c->n - 1];
    v->a[v->n++] = { w, chn_beg(*c), chn_end(*c), c->meth_hypothesis, c->seeds->rbeg, last->rbeg + last->len };
}

mem_capped_t *mem_capped_copy(const mem_capped_t *capped)
{
    if (capped == NULL) return NULL;
    size_t n = 1;   /* the end entry */
    while (capped[n - 1].w > 0) n++;
    mem_capped_t *copy = (mem_capped_t *) malloc(n * sizeof(mem_capped_t));
    xassert(copy != NULL, "out of memory: dropped-chain list");
    memcpy(copy, capped, n * sizeof(mem_capped_t));
    return copy;
}

int mem_capped_weight(const mem_capped_t *capped, int qb, int qe, float mask_level)
{
    int w = 0;
    if (capped == NULL) return 0;
    for (const mem_capped_t *c = capped; c->w > 0; c++)
        if (c->w > w && (c->qe == 0 || mem_qspan_overlap(c->qb, c->qe, qb, qe, mask_level))) w = c->w;
    return w;
}

/* --max-extend-chains: cap the number of chains that reach banded-SW extension
 * to the top `max_n` by chain weight (applied after mem_chain_flt). The dropped
 * chains are the lowest-weight secondaries; on holodeck truth (sim-wgs-place)
 * this keeps high-confidence placement accuracy essentially unchanged while
 * cutting extension work -- errors it does add land in low-MAPQ multimappers,
 * not confident calls. Opt-in speed lever (bundled into --fast); NOT
 * byte-identical (drops candidate secondaries, so XS/secondary/MAPQ can move on
 * multi-mapping reads). Always keeps >= 1 chain. Returns the new chain count.
 * The dropped chains are appended to dropped (unless it is NULL), for --extend-csub. */
#define MAX_EXTEND_CHAINS_CAP 4096
int mem_chain_cap_extend(mem_chain_t *a, int n, int max_n, float tie_frac, int tie_floor,
                         mem_dropped_v *dropped)
{
    /* The competitiveness gate applies even when the count cap does NOT engage
     * (n <= max_n): a read with a handful of chains still pays banded-SW for every
     * non-competitive one, and those reads are the bulk of the workload. Gating only
     * reads that exceed max_n removes almost nothing (measured: -1% to -6% of
     * extension work, vs -20% for a plain top-5 cap). With tie_frac <= 0 the original
     * early-return is preserved exactly, so the gate-off path stays byte-identical. */
    const int cap_on = max_n > 0;
    if (n > MAX_EXTEND_CHAINS_CAP) return n;
    if (tie_frac <= 0.0f && (!cap_on || n <= max_n)) return n;
    int w[MAX_EXTEND_CHAINS_CAP];
    int w_best;
    const bool sorted = chain_weights(a, n, w, &w_best);
    /* competitiveness gate (--extend-tie-frac): a chain ranked at/after tie_floor is
     * extended only if its weight is within tie_frac of the best chain's -- i.e. it is
     * a genuine near-tie that could change placement/MAPQ. tie_frac<=0 disables the gate,
     * reducing this to the pure top-max_n cap (baseline). tie_frac is validated to [0,1]
     * upstream (out-of-range is rejected), so (int)(tie_frac*w_best) <= w_best and the best chain (rank 0) always
     * clears the gate -- the "keep >= 1 chain" invariant holds. */
    int gate = tie_frac > 0.0f ? (int)(tie_frac * w_best) : 0;
    /* keep chain i iff fewer than max_n other chains outrank it by
     * (weight desc, then original index asc) -- a stable top-max_n selection --
     * AND (it is within the always-extend floor OR it clears the competitiveness gate). */
    int k = 0;
    for (int i = 0; i < n; i++) {
        const int rank = chain_rank(w, n, i, sorted);
        if ((!cap_on || rank < max_n) && (rank < tie_floor || w[i] >= gate)) a[k++] = a[i];
        else {
            if (dropped) dropped_push(dropped, &a[i], w[i], n);
            if (a[i].m > SEEDS_PER_CHAIN) free(a[i].seeds);
        }
    }
    return k;
}

/* --extend-mate-concordant: like mem_chain_cap_extend but additionally RETAINS
 * any chain concordant with a mate chain (same contig, FR orientation, within
 * `win` bp) even if it ranks below max_n. Targets the meth --fast pairing
 * regression: the true chain is often low-weight under bisulfite (collapsed
 * alphabet) and gets capped, yet it anchors the true concordant pair, so PE
 * pairing flips both mates to a wrong concordant locus. chain.pos is in the
 * original 2*l_pac coordinate space, so bns_depos gives the forward coord.
 * `win` is the estimated proper-pair insert high bound (pes[FR].high) when
 * available, else MATE_CONCORDANT_WINDOW_FALLBACK, else a fixed CLI value;
 * matching the aligner's own concordance bound keeps only genuine pair anchors
 * (far/spurious concordant chains stay capped, bounding the extra extension).
 * The mate scan is bounded (MATE_SCAN_MAX) to keep this O(n) in practice; the
 * true anchor is virtually always among a read's higher-ranked chains. */
#define MATE_CONCORDANT_WINDOW_FALLBACK 1000  /* used only in --auto before the insert size is estimated (e.g. first chunk) */
#define MATE_SCAN_MAX 256
int mem_chain_cap_extend_mate(mem_chain_t *a, int n, int max_n,
        const mem_chain_t *mate, int mate_n, const bntseq_t *bns, int64_t win,
        float tie_frac, int tie_floor, mem_dropped_v *dropped)
{
    /* See mem_chain_cap_extend: the competitiveness gate also applies when the count
     * cap does not engage. tie_frac <= 0 preserves the original early-return exactly. */
    const int cap_on = max_n > 0;
    if (n > MAX_EXTEND_CHAINS_CAP) return n;
    if (tie_frac <= 0.0f && (!cap_on || n <= max_n)) return n;
    const int MSCAN = MATE_SCAN_MAX;
    int mn = mate_n < MSCAN ? mate_n : MSCAN;
    int64_t mfp[MSCAN]; int mrid[MSCAN], mrev[MSCAN];
    for (int j = 0; j < mn; j++) {
        int is_rev; mfp[j] = bns_depos(bns, mate[j].pos, &is_rev);
        mrid[j] = mate[j].rid; mrev[j] = is_rev;
    }
    int w[MAX_EXTEND_CHAINS_CAP];
    int w_best;
    const bool sorted = chain_weights(a, n, w, &w_best);
    /* competitiveness gate (--extend-tie-frac); see mem_chain_cap_extend. The
     * mate-concordant override below still runs after the gate, so a gate-failed
     * (low-weight) chain that anchors the true concordant pair is still retained --
     * exactly the #202 fix -- and the gate cannot drop a mate-concordant true pair. */
    int gate = tie_frac > 0.0f ? (int)(tie_frac * w_best) : 0;
    int k = 0;
    for (int i = 0; i < n; i++) {
        const int rank = chain_rank(w, n, i, sorted);
        int keep = (!cap_on || rank < max_n) && (rank < tie_floor || w[i] >= gate);
        if (!keep && mn > 0) {
            int is_rev; int64_t fp = bns_depos(bns, a[i].pos, &is_rev);
            for (int j = 0; j < mn; j++)
                if (mrid[j] == a[i].rid && mrev[j] != is_rev &&
                    /* true FR ("innie"): the forward-strand chain must sit
                     * at/upstream of the reverse-strand chain, else an RF
                     * ("outie") pair within win bp would falsely qualify. */
                    ((!is_rev && fp <= mfp[j]) || (is_rev && mfp[j] <= fp))) {
                    int64_t d = fp > mfp[j] ? fp - mfp[j] : mfp[j] - fp;
                    if (d <= win) { keep = 1; break; }
                }
        }
        if (keep) a[k++] = a[i];
        else {
            /* --extend-csub: remember the chains we dropped, so the SAM stage can
             * seed a pruned competitor back into MAPQ (mem_seed_capped_sub). */
            if (dropped) dropped_push(dropped, &a[i], w[i], n);
            if (a[i].m > SEEDS_PER_CHAIN) free(a[i].seeds);
        }
    }
    return k;
}

/* ---- mem_chain_flt greedy pairwise overlap pass (CHN-FLT-2) ----------------
 * The pass compares each weight-sorted chain i against the already-kept chains
 * and decides which chains survive. Two implementations share one signature so
 * a debug build can run both and assert they agree byte-for-byte:
 *   - chn_flt_pairwise_ref : the historical O(n^2) naive scan (reference).
 *   - chn_flt_pairwise_fast: the BI-1 skip that visits only effect-bearing
 *     comparisons (the case analysis is in the block comment above it).
 *
 * Both read the sorted chain array `a` (weight-descending) and the SoA-hoisted
 * query coordinates cb/ce, and write their results into caller-owned arrays:
 *   first[t]  first shadowing chain of sorted-chain t, or -1 (init by caller)
 *   kept[t]   0/2/3 kept-class of sorted-chain t (init 0 by caller)
 *   *surv     survivor list, in scan (weight-descending) order
 * Nothing in `a` is mutated, so the two runs are independent. All indices are
 * into the post-ks_introsort array `a`.
 *
 * The reference is compiled only for the opt-in cross-check build (see the
 * BWA_MEM3_DEBUG_CHN_FLT_XCHECK note at the call site); production builds
 * contain the fast pass alone. */
typedef kvec_t(int) kvi_t;

namespace {
/* Grow-only thread_local kvi_t (the x86-64 survivor list below, and the debug
 * cross-check's reference list on every target). The RAII holder mirrors u8vec_scratch_t:
 * kv_destroy runs at thread exit, so a sanitizer build sees no leak (a bare
 * thread_local kvi_t would never be freed). kv_resize reallocs unconditionally,
 * so callers guard it with a capacity check. */
struct kvi_scratch_t {
    kvi_t v;
    kvi_scratch_t() { kv_init(v); }
    ~kvi_scratch_t() { kv_destroy(v); }
    kvi_scratch_t(const kvi_scratch_t &) = delete;
    kvi_scratch_t &operator=(const kvi_scratch_t &) = delete;
};

/* x86-64 only: chn_flt_pairwise_fast reads its survivors through contiguous
 * records, and mem_chain_flt keeps its survivor list in grow-only scratch and
 * fuses the write-back into the compaction. Measured on Zen4 the chain filter
 * stage is 4-5% faster; on Graviton4 the same change is 0.2-1.2% slower, so
 * every other target compiles the original form. Both forms are byte-identical. */
#if defined(__x86_64__) || defined(_M_X64)
#define CHN_FLT_SURV_RECORDS 1
#else
#define CHN_FLT_SURV_RECORDS 0
#endif

#if CHN_FLT_SURV_RECORDS
/* One survivor's inputs to chn_flt_pairwise_fast's tests, stored at its surv
 * position when the chain is kept (see the pass's comment). */
struct chn_surv_t {
    int cb, ce;   /* chn_beg / chn_end */
    int w;        /* the chain weight, as the tests' int operand */
    float wdr;    /* w * drop_ratio, the domination test's float operand */
    int is_alt;
};
static_assert(sizeof(chn_surv_t) == 20, "chn_surv_t is the 20-byte record the pass comment describes");
#endif
}  // namespace

#ifdef BWA_MEM3_DEBUG_CHN_FLT_XCHECK
static void chn_flt_pairwise_ref(int n_chn, const mem_chain_t *a,
    const int *cb, const int *ce,
    float mask_level, float drop_ratio, int max_chain_gap, int min_seed_gap,
    int *first, int *kept, kvi_t *surv)
{
    int i, k;
    kept[0] = 3;
    kv_push(int, *surv, 0);
    for (i = 1; i < n_chn; ++i)
    {
        int large_ovlp = 0;
        const int cbi = cb[i], cei = ce[i];
        const int li = cei - cbi;
        const int wi = a[i].w;
        const int ai_alt = a[i].is_alt;
        for (k = 0; k < (int)surv->n; ++k)
        {
            int j = surv->a[k];
            int b_max = cb[j] > cbi? cb[j] : cbi;
            int e_min = ce[j] < cei? ce[j] : cei;
            if (e_min > b_max && (!a[j].is_alt || ai_alt)) { // have overlap; don't consider ovlp where the kept chain is ALT while the current chain is primary
                int lj = ce[j] - cb[j];
                int min_l = li < lj? li : lj;
                if (e_min - b_max >= min_l * mask_level && min_l < max_chain_gap) { // significant overlap
                    large_ovlp = 1;
                    if (first[j] < 0) first[j] = i; // keep the first shadowed hit s.t. mapq can be more accurate
                    if (wi < a[j].w * drop_ratio && a[j].w - wi >= min_seed_gap)
                        break;
                }
            }
        }
        if (k == (int)surv->n)
        {
            kv_push(int, *surv, i);
            kept[i] = large_ovlp? 2 : 3;
        }
    }
}
#endif /* BWA_MEM3_DEBUG_CHN_FLT_XCHECK */

/* BI-1 skip: the naive pass wastes the vast majority of its comparisons on kept
 * chains j that can have no observable effect on i -- j already has a first
 * shadower, is too light to dominate i, and is reached after i's large_ovlp latch
 * has fired. This visits only the effect-bearing comparisons and is byte-identical
 * to chn_flt_pairwise_ref (proven by case analysis; asserted per-read in debug).
 *
 * Per i, the three observable effects of a comparison are localized:
 *   (C) large_ovlp latch: fires only on i's FIRST significant overlap; found by a
 *       linear scan (phase 1) that stops there -- exactly what the ref does before
 *       any skipping could begin.
 *   (B) domination break: needs `wi < wj*drop_ratio && wj-wi >= gap`, a pure weight
 *       test. Since `surv` is weight-descending, any chain reached after i's first
 *       significant overlap is no heavier than that one, so if that first overlap did
 *       not dominate i, nothing later can either: the break can only fire at the first
 *       significant overlap (handled in phase 1) or never. i then survives.
 *   (A) first[j]=i: only for j with first<0 that i significantly overlaps. Tracked in
 *       an intrusive doubly-linked list of surv positions whose chain still has
 *       first<0 (phase 2); the list only shrinks (a chain leaves once shadowed) and
 *       grows by one per newly kept chain.
 *
 * On x86-64 (CHN_FLT_SURV_RECORDS), both phases read survivors through a
 * contiguous record per surv position (chn_surv_t), appended when the chain is
 * kept: one 20-byte record per test
 * instead of the surv index, cb[j], ce[j] and two fields of a 48-byte chain.
 * Byte-identical: a record holds copies of values nothing in the pass modifies,
 * position p's record is surv->a[p]'s, and `wdr` is the same float product
 * `w * drop_ratio` (w promoted to int, then converted) the test computed on
 * every comparison, so every test sees the same operands in the same order. */
static void chn_flt_pairwise_fast(int n_chn, const mem_chain_t *a,
    const int *cb, const int *ce,
    float mask_level, float drop_ratio, int max_chain_gap, int min_seed_gap,
    int *first, int *kept, kvi_t *surv)
{
    /* Intrusive DLL over surv positions (0..surv->n-1) with first<0. A position is
     * appended once (when its chain is kept) and removed once (when its chain gets
     * a first shadower), so each entry is live for one contiguous span and phase 2
     * visits every still-unshadowed chain exactly once.
     * Grow-only thread_local scratch; only touched entries are initialized. */
    static thread_local std::vector<int> nxt_v, prv_v;
#if CHN_FLT_SURV_RECORDS
    static thread_local std::vector<chn_surv_t> rec_v;   // survivor records, by surv position
    if ((int)nxt_v.size() < n_chn) { nxt_v.resize(n_chn); prv_v.resize(n_chn); rec_v.resize(n_chn); }
    int *nxt = nxt_v.data(), *prv = prv_v.data();
    chn_surv_t *rec = rec_v.data();
    int f0_head, f0_tail;
    /* Record of sorted chain t, stored at the surv position it is pushed to. */
    auto rec_set = [&](int p, int t) {
        const int w = a[t].w;
        rec[p].cb = cb[t]; rec[p].ce = ce[t];
        rec[p].w = w; rec[p].wdr = w * drop_ratio;
        rec[p].is_alt = a[t].is_alt;
    };
#else
    if ((int)nxt_v.size() < n_chn) { nxt_v.resize(n_chn); prv_v.resize(n_chn); }
    int *nxt = nxt_v.data(), *prv = prv_v.data();
    int f0_head, f0_tail;
#endif

    kept[0] = 3;
    kv_push(int, *surv, 0);
#if CHN_FLT_SURV_RECORDS
    /* Records are read only by the i >= 1 loop. With one chain (the resurrected
     * empty array) cb/ce are NULL and the loop never runs, so no record is made. */
    if (n_chn > 1) rec_set(0, 0);
#endif
    nxt[0] = -1; prv[0] = -1; f0_head = 0; f0_tail = 0;   // f0 = { position 0 }

    for (int i = 1; i < n_chn; ++i)
    {
        const int cbi = cb[i], cei = ce[i];
        const int li = cei - cbi;
        const int wi = a[i].w;
        const int ai_alt = a[i].is_alt;

#if CHN_FLT_SURV_RECORDS
        /* significant overlap of i with the survivor at record r (identical test
         * to the ref's on chain surv->a[p]). */
        auto sig = [&](const chn_surv_t &r) -> bool {
            int b_max = r.cb > cbi? r.cb : cbi;
            int e_min = r.ce < cei? r.ce : cei;
            if (!(e_min > b_max && (!r.is_alt || ai_alt))) return false;
            int lj = r.ce - r.cb;
            int min_l = li < lj? li : lj;
            return (e_min - b_max >= min_l * mask_level && min_l < max_chain_gap);
        };
        /* r is heavy enough to dominate i (pure weight test; overlap-independent). */
        auto wdom = [&](const chn_surv_t &r) -> bool {
            return (wi < r.wdr && r.w - wi >= min_seed_gap);
        };
#else
        /* significant overlap of i with chain j (identical test to the ref). */
        auto sig = [&](int j) -> bool {
            int b_max = cb[j] > cbi? cb[j] : cbi;
            int e_min = ce[j] < cei? ce[j] : cei;
            if (!(e_min > b_max && (!a[j].is_alt || ai_alt))) return false;
            int lj = ce[j] - cb[j];
            int min_l = li < lj? li : lj;
            return (e_min - b_max >= min_l * mask_level && min_l < max_chain_gap);
        };
        /* j is heavy enough to dominate i (pure weight test; overlap-independent). */
        auto wdom = [&](int j) -> bool {
            return (wi < a[j].w * drop_ratio && a[j].w - wi >= min_seed_gap);
        };
#endif
        auto f0_remove = [&](int p) {
            int pv = prv[p], nx = nxt[p];
            if (pv >= 0) nxt[pv] = nx; else f0_head = nx;
            if (nx >= 0) prv[nx] = pv; else f0_tail = pv;
        };
        auto f0_append = [&](int p) {
            nxt[p] = -1; prv[p] = f0_tail;
            if (f0_tail >= 0) nxt[f0_tail] = p; else f0_head = p;
            f0_tail = p;
        };

        int large_ovlp = 0, dominated = 0, k0 = -1, k;
        const int nsurv = (int)surv->n;

        /* Phase 1: linear scan to i's first significant overlap (latches large_ovlp).
         * Nothing is skippable before the latch, so this mirrors the ref exactly. */
        for (k = 0; k < nsurv; ++k) {
#if CHN_FLT_SURV_RECORDS
            if (sig(rec[k])) {
                int j = surv->a[k];
                large_ovlp = 1;
                if (first[j] < 0) { first[j] = i; f0_remove(k); }
                if (wdom(rec[k])) dominated = 1;   // first sig overlap is a dominator -> break here
                k0 = k;
                break;
            }
#else
            int j = surv->a[k];
            if (sig(j)) {
                large_ovlp = 1;
                if (first[j] < 0) { first[j] = i; f0_remove(k); }
                if (wdom(j)) dominated = 1;   // first sig overlap is a dominator -> break here
                k0 = k;
                break;
            }
#endif
        }

        if (large_ovlp == 0) {                // no significant overlap: keep, kept=3
            int p = surv->n;
            kv_push(int, *surv, i);
#if CHN_FLT_SURV_RECORDS
            rec_set(p, i);
#endif
            kept[i] = 3; first[i] = -1;
            f0_append(p);
            continue;
        }
        if (dominated) continue;              // dominated at k0: i dropped, ref broke here too

        /* i survives (kept=2): no chain after k0 can dominate it (see (B) above), so
         * the ref would scan on without breaking. Phase 2: record i as the first
         * shadower of every still-unshadowed chain it significantly overlaps at a
         * position after k0. Positions <= k0 either did not overlap (k0 is the first
         * overlap) or were handled in phase 1. */
        for (int p = f0_head; p >= 0; ) {
            int nx = nxt[p];
#if CHN_FLT_SURV_RECORDS
            if (p > k0 && sig(rec[p])) { first[surv->a[p]] = i; f0_remove(p); }
#else
            if (p > k0) {
                int j = surv->a[p];
                if (sig(j)) { first[j] = i; f0_remove(p); }
            }
#endif
            p = nx;
        }

        int p = surv->n;                      // survives with a large overlap: kept=2
        kv_push(int, *surv, i);
#if CHN_FLT_SURV_RECORDS
        rec_set(p, i);
#endif
        kept[i] = 2; first[i] = -1;
        f0_append(p);
    }
}

int mem_chain_flt(const mem_opt_t *opt, int n_chn_, mem_chain_t *a_, int tid)
{
    int i, k;
    if (n_chn_ == 0) return 0; // no need to filter
    // compute the weight of each chain and drop chains with small weight
    /* CHN-17: with min_chain_weight <= 0 no chain can ever be dropped -- c->w is
     * an unsigned 27-bit bitfield, so it is always >= 0 and `c->w < min_chain_weight`
     * is never true. The general loop below then degenerates to `a_[k++] = *c` with
     * k == i throughout: a per-chain self-copy of a 48-byte mem_chain_t. Take a fast
     * path that updates the gate fields in place and skips the copy. Byte-identical:
     * the surviving array (all chains), their order, and every field value are
     * unchanged, and nothing is freed because nothing is dropped. min_chain_weight
     * defaults to 0, so this is the dominant case. */
    if (opt->min_chain_weight <= 0)
    {
        for (i = 0; i < n_chn_; ++i)
        {
            mem_chain_t *c = &a_[i];
            c->first = -1; c->kept = 0;
            c->w = mem_chain_weight(c);
        }
        /* No chain can be dropped, so there is no compaction and n_chn_ is
         * unchanged; the general path's `k` would have ended at n_chn_. */
    }
    else
    {
        /* Slot 0's seeds are freed LATE *when the target resurrects slot 0*. If
         * every chain is dropped the array is never compacted, so a_[0] still
         * holds chain 0, and the empty-array path below hands exactly that slot
         * back to the caller with kept = 3 (bwa-mem2 behaviour; see the CHN-6/19
         * note). bwa-mem2 frees those seeds here and then returns the chain
         * pointing at the freed block, so what the caller extends depends on
         * whether the allocator has reused it. Deferring this one free yields the
         * same chain with its own seeds still intact -- the result bwa-mem2
         * produces whenever the block is untouched -- without the use-after-free.
         * When at least one chain survives, slot 0 was either kept or overwritten
         * by compaction, and the seeds are freed immediately after the loop.
         *
         * When the target does NOT resurrect (the default and --compat=bwa-mem),
         * nothing reads slot 0 again, so the deferral has nothing to protect and
         * holding the pointer past the early return below would simply leak it.
         * Free it in the loop, exactly as bwa does. */
        const int resurrect_empty =
            (opt->compat != NULL) && opt->compat->chain_flt_resurrect_empty;
        mem_seed_t *slot0_seeds = NULL;
        for (i = k = 0; i < n_chn_; ++i)
        {
            mem_chain_t *c = &a_[i];
            c->first = -1; c->kept = 0;
            c->w = mem_chain_weight(c);
            if (c->w < opt->min_chain_weight)
            {
                if (c->m > SEEDS_PER_CHAIN)
                {
                    if (i == 0 && resurrect_empty) slot0_seeds = c->seeds;  // may be resurrected below
                    else free(c->seeds);
                }
            }
            else a_[k++] = *c;
        }
        // Not resurrected -- drop it now. free(NULL) when chain 0 was kept.
        if (k != 0) free(slot0_seeds);
        n_chn_ = k;

        /* #310: the weight filter emptied the array. bwa reports that honestly
         * (its tail loops are bounded by n_chn == 0, so it returns 0 and the read
         * goes out unmapped); bwa-mem2's seqid-range machinery instead rebuilds a
         * count of 1 and extends the chain it just rejected. Returning here is
         * bwa's answer, and the default: the filter's decision stands. Only
         * `--compat=bwa-mem2` keeps resurrecting, because reproducing that
         * release's records, this port divergence included, is its contract. */
        if (n_chn_ == 0 && !resurrect_empty) return 0;
    }

    /* Fast path for the dominant single-chain (unique-mapper) case. With one
     * surviving chain the pairwise-overlap pass reduces to `a_[0].kept = 3` (set
     * unconditionally, kept through compaction) returning 1 — but the general path
     * still builds a kvec and calls ks_introsort to get there. a_[0].first was
     * already reset to -1 in the weight-filter loop above. (Only n_chn_ == 1 is
     * short-circuited; n_chn_ == 0 falls through to preserve the existing
     * general-path behavior.) */
    if (n_chn_ == 1) {
        a_[0].kept = 3;
        return 1;
    }

    /* CHN-6/19: mem_chain_flt runs once per read (chn = &chain_ar[l]); every chain
     * chain_add_one_seed emits for that read is stamped seqid = l, so all chains
     * reaching here share a single seqid and the removed seqid-run scan always
     * produced exactly one range [0, n_chn_) -- the `c->seqid != pseqid` test could
     * never fire. Run the former per-range body once over the whole array.
     * Byte-identical: with one range `ilag` stays 0, so `a[k++ - ilag] == a[k++]`,
     * and the return value equals `k` (the old `n_numc`). The post-weight-filter
     * n_chn_ == 0 case is preserved exactly: the old scan built the range {0,1} and
     * ran the body over one uncompacted slot, so n_chn falls back to 1 and slot 0
     * is returned with kept = 3. Its seeds are still live -- see the deferred free
     * in the weight filter above. */
    mem_chain_t *a = a_;
    int n_chn = n_chn_ ? n_chn_ : 1;
    /* Survivor list: grow-only thread_local, reserved up front (CHN-19: the kept
     * count is <= n_chn) so the pass's kv_push never reallocs and no read pays a
     * malloc/free for it. */
#if CHN_FLT_SURV_RECORDS
    static thread_local kvi_scratch_t surv_s;
    kvi_t &chains = surv_s.v;
    chains.n = 0;
    if (chains.m < (size_t)n_chn) {
        kv_resize(int, chains, n_chn);
        xassert(chains.a != NULL, "out of memory: chain filter survivor list");
    }
#else
    kvi_t chains = {0,0,0};
    kv_resize(int, chains, n_chn);   // CHN-19: reserve up front (kept count <= n_chn)
#endif
    ks_introsort(mem_flt, n_chn, a);

    /* SoA hoist (#265, byte-identical). chn_beg()/chn_end() each chase a[].seeds --
     * a dependent load of the seeds pointer, then a load from the 65k-entry seedBuf
     * arena. Cache them once into two contiguous int arrays (typical ~25
     * chains/read, so a couple hundred bytes, L1-resident), which the pairwise
     * pass reads for each chain's own side and copies into its survivor records. The seed arrays are not modified anywhere in this loop, so
     * these are exactly the values the macros would have recomputed. thread_local
     * + grow-only: no per-read allocation. */
    static thread_local std::vector<int> cb_v, ce_v;
    int *cb = NULL, *ce = NULL;
    /* Skipped for n_chn < 2. cb/ce are read only by the `i >= 1` pairwise loop
     * below, so with a single chain they are dead -- and the one way to reach
     * here with n_chn == 1 is the resurrected-empty-array path, where bwa-mem2
     * evaluates chn_beg()/chn_end() inline inside that same never-entered loop
     * and so never touches a_[0].seeds at all. Hoisting unconditionally would
     * add a seeds dereference bwa-mem2 does not perform. */
    if (n_chn > 1) {
        if ((int)cb_v.size() < n_chn) { cb_v.resize(n_chn); ce_v.resize(n_chn); }
        cb = cb_v.data(); ce = ce_v.data();
        for (int t = 0; t < n_chn; ++t) { cb[t] = chn_beg(a[t]); ce[t] = chn_end(a[t]); }
    }

    // pairwise chain comparisons
    /* CL-4: hoist the filter constants read every iteration of the nested pass. */
    const float mask_level    = opt->mask_level;
    const float drop_ratio    = opt->drop_ratio;
    const int   max_chain_gap = opt->max_chain_gap;
    const int   min_seed_gap  = opt->min_seed_len << 1;

    /* Run the pairwise pass into caller-owned first[]/kept[] scratch; the results
     * reach a[] only for the chains that survive, in the compaction at the end.
     * Keeping the pass out of a[] lets a debug build
     * cross-check the fast skip against the naive reference on identical inputs.
     * Grow-only thread_local scratch: no per-read allocation. */
    static thread_local std::vector<int> first_v, kept_v;
    if ((int)first_v.size() < n_chn) { first_v.resize(n_chn); kept_v.resize(n_chn); }
    int *first = first_v.data(), *kept = kept_v.data();
    for (int t = 0; t < n_chn; ++t) { first[t] = -1; kept[t] = 0; }

    chn_flt_pairwise_fast(n_chn, a, cb, ce,
                          mask_level, drop_ratio, max_chain_gap, min_seed_gap,
                          first, kept, &chains);

    /* Adversarial cross-check: run the naive reference into separate scratch and
     * assert the fast skip produced identical survivors, first[] and kept[] for
     * this read.
     *
     * Opt-in via BWA_MEM3_DEBUG_CHN_FLT_XCHECK rather than `#ifndef NDEBUG`: no
     * target in this build system ever defines NDEBUG, so an NDEBUG gate would
     * leave the O(n^2) reference -- precisely the work this pass exists to skip --
     * running on every read of every shipped binary. That is the same trap already
     * recorded for the pac-fetch poison in bntseq.cpp. Enable the cross-check with
     *   make EXTRA_CXXFLAGS=-DBWA_MEM3_DEBUG_CHN_FLT_XCHECK
     * Byte-identical: production never defines the macro, so nothing here runs. */
#ifdef BWA_MEM3_DEBUG_CHN_FLT_XCHECK
    {
        static thread_local std::vector<int> rf_v, rk_v;
        if ((int)rf_v.size() < n_chn) { rf_v.resize(n_chn); rk_v.resize(n_chn); }
        int *rfirst = rf_v.data(), *rkept = rk_v.data();
        for (int t = 0; t < n_chn; ++t) { rfirst[t] = -1; rkept[t] = 0; }
        /* Reference survivor list: grow-only thread_local like rf_v/rk_v above
         * and the pass's own list, so the cross-check adds no per-read malloc. */
        static thread_local kvi_scratch_t rs;
        rs.v.n = 0;
        if (rs.v.m < (size_t)n_chn) kv_resize(int, rs.v, n_chn);
        chn_flt_pairwise_ref(n_chn, a, cb, ce,
                             mask_level, drop_ratio, max_chain_gap, min_seed_gap,
                             rfirst, rkept, &rs.v);
        /* xassert, not assert: defining this macro alongside -DNDEBUG would
         * otherwise compile the quadratic reference into the hot path while
         * stripping every check -- full cost, zero verification, which is the
         * one configuration in which enabling the cross-check is strictly
         * worse than not. xassert survives NDEBUG (utils.h), so the check is
         * live whenever the reference is compiled. */
        xassert(rs.v.n == chains.n, "BI-1: survivor count differs from reference");
        for (int t = 0; t < (int)chains.n; ++t)
            xassert(rs.v.a[t] == chains.a[t], "BI-1: survivor set/order differs");
        for (int t = 0; t < n_chn; ++t) {
            xassert(rfirst[t] == first[t], "BI-1: first[] differs from reference");
            xassert(rkept[t] == kept[t], "BI-1: kept[] differs from reference");
        }
    }
#endif /* BWA_MEM3_DEBUG_CHN_FLT_XCHECK */

#if CHN_FLT_SURV_RECORDS
    /* Shadow promotion and the extend-cap count run on the pass's first[]/kept[]
     * scratch, and the write-back into a[] is fused into the compaction below:
     * they read and write only first/kept, so a[] ends with the same values for
     * every chain that survives, and a dropped chain is freed and never read
     * again (callers use a[0..k) only). */
    for (i = 0; i < (int)chains.n; ++i)
    {
        const int f = first[chains.a[i]];
        if (f >= 0) kept[f] = 1;
    }
    for (i = k = 0; i < n_chn; ++i) { // don't extend more than opt->max_chain_extend .kept=1/2 chains
        if (kept[i] == 0 || kept[i] == 3) continue;
        if (++k >= opt->max_chain_extend) break;
    }
#else
    for (int t = 0; t < n_chn; ++t) { a[t].first = first[t]; a[t].kept = kept[t]; }

    for (i = 0; i < chains.n; ++i)
    {
        mem_chain_t *c = &a[chains.a[i]];
        if (c->first >= 0) a[c->first].kept = 1;
    }
    free(chains.a);
    for (i = k = 0; i < n_chn; ++i) { // don't extend more than opt->max_chain_extend .kept=1/2 chains
        if (a[i].kept == 0 || a[i].kept == 3) continue;
        if (++k >= opt->max_chain_extend) break;
    }
#endif
    /* CL-5: the former standalone demotion loop (demote kept<3 chains from the
     * extend-cap cutoff onward to 0) is fused into the free+compact pass below,
     * one scan instead of two. `cap_cutoff` is the index the cap-count loop above
     * stopped at (n_chn if the cap was never reached); chains at or beyond it with
     * kept<3 are demoted inline as we compact. Byte-identical to the two-loop form. */
    const int cap_cutoff = i;

#if CHN_FLT_SURV_RECORDS
    for (i = k = 0; i < n_chn; ++i)  // write back + demote-beyond-cap + free discarded + compact
    {
        mem_chain_t *c = &a[i];
        int kp = kept[i];
        if (i >= cap_cutoff && kp < 3) kp = 0;   // CL-5: former step-10 demotion
        if (kp == 0)
        {
            if (c->m > SEEDS_PER_CHAIN)
                free(c->seeds);
        }
        else
        {
            c->first = first[i]; c->kept = kp;
            a[k++] = *c;
        }
    }
#else
    for (i = k = 0; i < n_chn; ++i)  // demote-beyond-cap + free discarded + compact
    {
        mem_chain_t *c = &a[i];
        if (i >= cap_cutoff && c->kept < 3) c->kept = 0;   // CL-5: former step-10 demotion
        if (c->kept == 0)
        {
            if (c->m > SEEDS_PER_CHAIN)
                free(c->seeds);
        }
        else a[k++] = a[i];
    }
#endif

    return k;
}

SMEM *mem_collect_smem(FMI_search *fmi, const mem_opt_t *opt,
                       const bseq1_t *seq_,
                       int nseq,
                       SMEM *matchArray,
                       int32_t *min_intv_ar,
                       int32_t *query_pos_ar,
                       uint8_t *enc_qdb,
                       int32_t *rid,
                       int64_t seed_ar_cap,
                       mem_cache *mmc,
                       int64_t &tot_smem,
                       int tid)
{
    /* min_intv_ar, query_pos_ar and rid hold seed_ar_cap entries; the caller sizes them
     * to max(bases, reads) for the block (mem_seed_scratch_reserve). The message text is
     * matched by test/unit/test_mem_seed_oracle.cpp. */
    xassert(nseq <= seed_ar_cap,
            "seeding: the block has more reads than the per-thread seed arrays hold");
    int64_t pos = 0;
    /* main_mem bounds -r and -k so this product fits an int; an (int) of a
     * larger one is undefined (x86 gave INT_MIN, re-seeding every seed). */
    xassert(opt->min_seed_len * opt->split_factor + .499 <= (double)INT_MAX,
            "seeding: min_seed_len * split_factor does not fit an int");
    int split_len = (int)(opt->min_seed_len * opt->split_factor + .499);
    /* The third round reads max_mem_intv as int32_t (min_intv_ar and the
     * lockstep hint below), so a larger value would wrap; main_mem bounds -y. */
    xassert(opt->max_mem_intv <= (uint64_t)INT32_MAX,
            "seeding: max_mem_intv does not fit the third round's int32_t");
    int64_t num_smem1 = 0, num_smem2 = 0, num_smem3 = 0;
    int max_readlength = -1;

    int32_t *query_cum_len_ar = (int32_t *)_mm_malloc(nseq * sizeof(int32_t), 64);

    int offset = 0;
    for (int l=0; l<nseq; l++)
    {
        min_intv_ar[l] = 1;
        memcpy(enc_qdb + offset, seq_[l].seq, (size_t)seq_[l].l_seq);
        offset += seq_[l].l_seq;
        rid[l] = l;
    }

    max_readlength = seq_[0].l_seq;
    query_cum_len_ar[0] = 0;
    for(int i = 1; i < nseq; i++) {
        query_cum_len_ar[i] = query_cum_len_ar[i - 1] + seq_[i-1].l_seq;
        if (max_readlength < seq_[i].l_seq)
            max_readlength = seq_[i].l_seq;
    }

    /* The bwtSeed pass's first walk on each read (from x = 0) repeats the
     * first steps of the SMEM pass's first forward walk on it, so that walk
     * records where the bwtSeed walk stops and the bwtSeed pass starts each
     * read there (BsdFirstWalk, FMI_search.h). Lockstep drivers only. */
    BsdFirstWalkHint bsd_hint_v;
    BsdFirstWalkHint *bsd_hint = nullptr;
#if SMEM_LOCKSTEP_N > 1 && BWTSEED_LOCKSTEP_N > 1
    if (opt->max_mem_intv > 0 && g_bwtseed_lockstep) {
        struct BsdFirstWalkCache {
            BsdFirstWalk *rec = nullptr;
            int64_t cap = 0;
            ~BsdFirstWalkCache() { if (rec != nullptr) _mm_free(rec); }
        };
        static thread_local BsdFirstWalkCache bsd_cache;
        if (bsd_cache.cap < nseq) {
            if (bsd_cache.rec != nullptr) _mm_free(bsd_cache.rec);
            const size_t bytes = (size_t)nseq * sizeof(BsdFirstWalk);
            bsd_cache.rec = (BsdFirstWalk *)_mm_malloc(bytes, 64);
            assert_not_null(bsd_cache.rec, bytes, bytes);
            bsd_cache.cap = nseq;
        }
        // getSMEMsAllPosOneThread marks each rid's record unrecorded (x = -1).
        bsd_hint_v.rec      = bsd_cache.rec;
        bsd_hint_v.max_intv = (int32_t)opt->max_mem_intv;   // as min_intv_ar below
        bsd_hint_v.min_len  = opt->min_seed_len + 1;
        bsd_hint = &bsd_hint_v;
    }
#endif

    fmi->getSMEMsAllPosOneThread(enc_qdb, min_intv_ar, rid, nseq, nseq,
                                 seq_, query_cum_len_ar, max_readlength, opt->min_seed_len,
                                 matchArray, &num_smem1, bsd_hint);

    /* pos <= num_smem1 (one increment per iteration at most), so this bounds every write
     * below. Round 1 emits at most one SMEM per query base, and the caller sizes the arrays
     * to the block's bases, so this cannot fire unless that bound is broken. The message
     * text is matched by test/unit/test_mem_seed_oracle.cpp. */
    xassert(num_smem1 <= seed_ar_cap,
            "seeding: round 1 emitted more SMEMs than the per-thread seed arrays hold");

    for (int64_t i=0; i<num_smem1; i++)
    {
        SMEM *p = &matchArray[i];
        int start = p->m, end = p->n +1;
        if (end - start < split_len || p->s > opt->split_width)
            continue;

        int len = seq_[smem_rid(p)].l_seq;

        rid[pos] = smem_rid(p);

        query_pos_ar[pos] = (end + start)>>1;

        xassert(query_pos_ar[pos] < len, "seeding: re-seed position past the end of the read");

        min_intv_ar[pos] = p->s + 1;
        pos ++;
    }

    /* Per-block seeding trace. test/regression/seed_scratch_mixed_blocks.sh parses it
     * (the "seeding block:" prefix and the key=value fields) to show its fixture still
     * needs more of the per-read arrays than an earlier block's sizing gave: keep the
     * wording, or update the script with it. smem_cap is matchArray's capacity at this
     * point, before the round 2 and 3 grows below. */
    if (bwa_verbose >= 4) {
        fprintf(stderr, "[%0.4d] seeding block: reads=%d bases=%d smem_cap=%" PRId64
                " reseed=%" PRId64 " seed_ar_cap=%" PRId64 "\n",
                tid, nseq, offset, mmc->wsize_mem[tid], pos, seed_ar_cap);
    }

    #if 1
    // Pre-walk grow: getSMEMsOnePosOneThread emits at most readlength SMEMs
    // per re-walk position (the scalar walker's worst case is one SMEM per
    // backward step plus the final prev[0]), so the safe upper bound on
    // num_smem2 is pos * max_readlength.
    const int64_t safe_smem2_cap = (int64_t)pos * max_readlength;
    if (mmc->wsize_mem[tid] < num_smem1 + safe_smem2_cap) {
        int64_t tmp = mmc->wsize_mem[tid];
        mmc->wsize_mem[tid] = num_smem1 + safe_smem2_cap;

        SMEM* ptr1 = mmc->matchArray[tid];
        // ptr2 = w.mmc.min_intv_ar;
        // ptr3 =
        if (bwa_verbose >= 4) {
            fprintf(stderr, "[%0.4d] REA Re-allocating SMEM after num_smem1: "
                    "%" PRId64 " -> %" PRId64 "\n",
                    tid, tmp, mmc->wsize_mem[tid]);
        }
        mmc->matchArray[tid]    = (SMEM *) _mm_malloc(mmc->wsize_mem[tid] * sizeof(SMEM), 64);
        xassert(mmc->matchArray[tid] != NULL, "out of memory: mmc->matchArray[tid]");
        matchArray = mmc->matchArray[tid];
        // w.mmc.min_intv_ar[l]   = (int32_t *) malloc(w.mmc.wsize_mem[l] * sizeof(int32_t));
        // w.mmc.query_pos_ar[tid]  = (int16_t *) malloc(w.mmc.wsize_mem[l] * sizeof(int16_t));
        // w.mmc.enc_qdb[l]       = (uint8_t *) malloc(w.mmc.wsize_mem[l] * sizeof(uint8_t));
        // w.mmc.rid[l]           = (int32_t *) malloc(w.mmc.wsize_mem[l] * sizeof(int32_t));
        //w.mmc.lim[l]         = (int32_t *) _mm_malloc((BATCH_SIZE + 32) * sizeof(int32_t), 64);
        // SMEM is trivially copyable POD; ptr1 (old buffer) and the freshly
        // _mm_malloc'd destination are distinct, non-overlapping allocations, so
        // a bulk memcpy of num_smem1 records is byte-identical to the per-element
        // copy it replaces.
        memcpy(mmc->matchArray[tid], ptr1, (size_t)num_smem1 * sizeof(SMEM));
        _mm_free(ptr1);
    }
    #endif
    
#if SMEM_LOCKSTEP_N > 1
    fmi->getSMEMsOnePosOneThread_lockstep(enc_qdb,
                                          query_pos_ar,
                                          min_intv_ar,
                                          rid,
                                          pos,
                                          pos,
                                          seq_,
                                          query_cum_len_ar,
                                          max_readlength,
                                          opt->min_seed_len,
                                          matchArray + num_smem1,
                                          &num_smem2);
#else
    fmi->getSMEMsOnePosOneThread(enc_qdb,
                                 query_pos_ar,
                                 min_intv_ar,
                                 rid,
                                 pos,
                                 pos,
                                 seq_,
                                 query_cum_len_ar,
                                 max_readlength,
                                 opt->min_seed_len,
                                 matchArray + num_smem1,
                                 &num_smem2);
#endif
    // assert(mmc->wsize_mem[tid] > (num_smem1 + num_smem2));
    // fprintwsize_mem_rf(stderr, "num_smem2: %d\n", num_smem2);
    if (opt->max_mem_intv > 0)
    {
        #if 1
		// Pre-walk grow for the third pass. bwtSeedStrategyAllPosOneThread's
		// documented worst case (FMI_search.h) is nseq * max_seq_length SMEMs
		// — one per query position per read — which dwarfs the prior
		// offset/(min_seed_len+1) heuristic. Use the safe bound so the
		// caller cannot overflow matchArray when this pass writes at
		// (num_smem1 + num_smem2).
		const int64_t safe_smem3_cap = (int64_t)nseq * max_readlength;
		const int64_t mem_intv_cap = num_smem1 + num_smem2 + safe_smem3_cap;
		if (mmc->wsize_mem[tid] < mem_intv_cap) {
            int64_t tmp = mmc->wsize_mem[tid];
		    mmc->wsize_mem[tid] = mem_intv_cap;
		    SMEM* ptr1 = mmc->matchArray[tid];
            if (bwa_verbose >= 4) {
                fprintf(stderr, "[%0.4d] REA Re-allocating SMEM after num_smem2: "
                        "%" PRId64 " -> %" PRId64 "\n",
                        tid, tmp, mmc->wsize_mem[tid]);
            }
		    mmc->matchArray[tid]    = (SMEM *) _mm_malloc(mmc->wsize_mem[tid] * sizeof(SMEM), 64);
		    xassert(mmc->matchArray[tid] != NULL, "out of memory: mmc->matchArray[tid]");
		    matchArray = mmc->matchArray[tid];
		    // First pass wrote num_smem1 records at offset 0; the second pass
		    // (getSMEMsOnePosOneThread*) just wrote num_smem2 records at offset
		    // num_smem1. Preserve both — bwtSeedStrategyAllPosOneThread() below
		    // appends at offset num_smem1 + num_smem2.
		    int64_t already_written = (int64_t)num_smem1 + num_smem2;
		    // Bulk-copy the already-written prefix: SMEM is trivially copyable
		    // POD and src/dst are distinct non-overlapping allocations, so this
		    // memcpy is byte-identical to the per-element loop it replaces.
		    memcpy(mmc->matchArray[tid], ptr1, (size_t)already_written * sizeof(SMEM));
		    _mm_free(ptr1);
		}
        #endif
        for (int l=0; l<nseq; l++)
            min_intv_ar[l] = opt->max_mem_intv;

// Third-pass re-seeding: the lockstep driver overlaps N reads' cp_occ misses
// (on by default; g_bwtseed_lockstep is resolved once per run at startup, where
// BWA3_BWTSEED_LOCKSTEP can pin it -- policy and measurements in
// lockstep_width.h). Either way: same (rid, m, n, k, s) seeds, same order, same SAM
// (the parity harness pins it); a seed from a BsdFirstWalk record, or one the walk's
// k-only right-to-left start ends with, may keep a stale l.
#if BWTSEED_LOCKSTEP_N > 1
        if (g_bwtseed_lockstep) {
            num_smem3 = fmi->bwtSeedStrategyAllPosOneThread_lockstep(enc_qdb, min_intv_ar,
                                                                     nseq, seq_, query_cum_len_ar,
                                                                     opt->min_seed_len + 1,
                                                                     matchArray + num_smem1 + num_smem2,
                                                                     max_readlength, bsd_hint);
        } else
#endif
        {
            num_smem3 = fmi->bwtSeedStrategyAllPosOneThread(enc_qdb, min_intv_ar,
                                                            nseq, seq_, query_cum_len_ar,
                                                            opt->min_seed_len + 1,
                                                            matchArray + num_smem1 + num_smem2);
        }
    }
    tot_smem = num_smem1 + num_smem2 + num_smem3;
    // assert(mmc->wsize_mem[tid] > (tot_smem));
    // fprintf(stderr, "num_smems: %d %d %d, %d\n", num_smem1, num_smem2, num_smem3, tot_smem);
    /* rid-ascending, and within each read by (m, n): the same order (ties
     * included) as sortSMEMs followed by a per-rid ks_introsort(mem_intv1). */
    /* The sorted SMEMs stay where the sort gathered them, in the thread's sort
     * scratch (or in matchArray for 0 or 1 SMEMs): everything from here on,
     * this function's passes below and the caller's chaining of this batch,
     * works on the returned array, tot_smem entries long, and is done with it
     * before the thread sorts its next batch. mmc->matchArray[tid] stays the
     * seeding passes' output buffer. */
    matchArray = smem_sort_rid_mn_gather(matchArray, tot_smem, mmc->smem_sort_scratch[tid]);

    /* An s == 1 SMEM inside a tagged one takes its tag (SA resolution then
     * writes its coordinate without an LF walk; FMI_search.cpp,
     * s1_tag_contained). Per read: each rid's run, in the (m, n) order just
     * made. Skipped when seeding cannot tag (no pac and, under --meth, no
     * set_meth_s1_text table): nothing to pass on. Done under a dropped
     * sentinel offset (--compat=bwa-mem2) too, where SA resolution uses a tag
     * only where it equals the walk's coordinate (FMI_search::compat_tag_floor). */
    if (fmi->s1_text_available())
        FMI_search::s1_tag_contained_reads(matchArray, tot_smem);

    if (opt->smem_dedup)
        tot_smem = smem_dedup_inplace(matchArray, tot_smem);

    _mm_free(query_cum_len_ar);

    return matchArray;
}

/* D3 (--meth, PR-3): remap one seed hit from SEED-index (f/r-doubled) coordinates
 * to ORIGINAL-reference coordinates + a bisulfite hypothesis label.
 *
 * The seed reference has 2N contigs in r0,f0,r1,f1,... order (rchrK = G→A / OB,
 * fchrK = C→T / OT); both are FORWARD projections of the original contig K, so
 * the seed-local position equals the original-local position. The seed FM-index
 * additionally doubles its own pac (forward + reverse-complement), so a seed hit
 * `seed_rbeg` lives in [0, 2*L_seed) where >= L_seed means the hit is on the RC
 * of the seed reference. That RC strand is the genomic alignment strand and is
 * INDEPENDENT of the OT/OB hypothesis (which is the f/r contig parity).
 *
 * Inputs:
 *   seed_bns   — the seed (f/r-doubled) BNS, used to decode seed_rbeg.
 *   orig_bns   — the original BNS (N contigs), the remap target.
 *   seed_rbeg  — seed-index doubled-pac coordinate of the seed start.
 *   seed_len   — seed length (>0); used to project the start across strands.
 * Outputs (only written on success):
 *   *orig_rbeg   — start coordinate in ORIGINAL doubled-pac space [0, 2*L_orig).
 *   *orig_rid    — original contig id.
 *   *hypothesis  — 1 = OT (odd "f" seed contig), 0 = OB (even "r" seed contig).
 * Returns 0 on success, -1 if the hit cannot be remapped (bridging / out of
 * range), in which case the caller should drop the seed.
 *
 * NOTE: the reverse-strand re-encoding below is the single most placement-
 * critical step in --meth (spec §5.2 / plan §5: "strand bookkeeping can silently
 * corrupt placement"). It is exercised end-to-end and covered by the seed→
 * original remap + OT/OB PE/strand placement regression tests
 * (test/regression/meth_seed_index.sh and the live mem --meth placement tests).
 */
/* --meth seed-chemistry filter (default ON; BWAMEM3_METH_SEED_FILTER=0 disables).
 * A directional read is projected under a single chemistry by read number
 * (R1=OT/C->T, R2=OB/G->A). Its true seeds therefore only land on converted
 * copies whose implied chemistry matches: a seed on copy parity P at genomic
 * strand S implies chemistry (P XOR S), and the true locus always satisfies
 * (P XOR S) == read#. A seed that disagrees is a paralog/low-complexity
 * coincidence on the wrong converted copy; dropping it stops it from seeding a
 * confident wrong-chromosome placement (the #202 tail). */
static inline bool meth_seed_filter_enabled()
{
    static const bool on = []() {
        const char *e = getenv("BWAMEM3_METH_SEED_FILTER");
        return !(e != NULL && strcmp(e, "0") == 0);
    }();
    return on;
}

/* --meth-seed-prune (mem_opt_t.meth_seed_prune, enum mem_meth_seed_prune).
 * Under --meth the 3-letter alphabet over-seeds with short, high-multiplicity
 * spurious SMEMs while the true placement keeps a long/unique seed. Pruning
 * those before SA resolution removes ~2/3 of meth seed volume at ~0 truth-based
 * accuracy cost (validated on WGS/WES/twist-emseq). ON by default under --meth
 * (SPEC30; see fastmap.cpp), overridable by BWAMEM3_METH_SEED_PRUNE for A/B:
 *   OFF      -> no prune (byte-identical to the pre-prune seeding)
 *   BASELINE -> drop SMEM iff (len < L AND SA-count > Kb)   [L=25,Kb=1]
 *   SPEC30   -> per read, M = longest SMEM length; regime A (M < T) keeps all;
 *               regime B (M >= T) keeps iff (len >= L) OR
 *               (SA-count == 1 AND len >= U).               [T=30,L=25,U=22]
 * The read's longest SMEM is always kept (never empty a read's rid-group).
 *
 * ALT realign. The prune keeps a read's longest seed and drops the short
 * repetitive ones. A read from an ALT copy matches that copy exactly, so its
 * longest seed is the ALT one, while the seeds it shares with the primary
 * assembly can all be short: the pruned read then never finds its
 * primary-assembly hit. So when the index has a .alt (opt->meth_prune_alt), a
 * read whose pruned alignment is left with a live ALT region
 * (mem_meth_alt_live) is aligned again without the prune, with its mate under
 * paired-end, and that result replaces the pruned one
 * (worker_meth_alt_realign). The test reads the read's own regions once they
 * are extended and deduplicated: before any --alt-project lift, and before
 * mate rescue, whose hits it does not see. Invariant: no template is written
 * from an alignment that had a live ALT region unless it was aligned without
 * the prune. Every template's seeding, chaining and extension is therefore
 * either the pruned one or exactly --meth-seed-prune=off's (with -I pinned,
 * so are its records); without a .alt nothing is realigned.
 * BWAMEM3_METH_PRUNE_ALT_REALIGN=off (or 0) turns the realign off (the bare
 * rule, for A/B).
 * Thresholds overridable via BWAMEM3_METH_PRUNE_{T,L,U,KB} (integer 1..4096;
 * a malformed value warns to stderr and keeps the default). */
static int meth_prune_env_int(const char *name, int def)
{
    const char *e = getenv(name);
    if (e == NULL || *e == '\0') return def;
    char *end = NULL;
    errno = 0;
    long v = strtol(e, &end, 10);
    if (end == e || *end != '\0' || errno == ERANGE || v < 1 || v > 4096) {
        fprintf(stderr, "[W::meth-seed-prune] ignoring malformed %s='%s' "
                        "(want integer 1..4096); using %d\n", name, e, def);
        return def;
    }
    return (int)v;
}
/* Cached BWAMEM3_METH_SEED_PRUNE mode override (for A/B against a shipped
 * default): -1 = no override, else a MEM_METH_PRUNE_* value. A C++11 magic
 * static so the getenv/parse/warn runs exactly once and thread-safely -- the
 * worker threads that call meth_seed_prune_mode concurrently from
 * mem_chain_seeds neither re-read the environment on the hot path nor race a
 * warn-once flag. "0" is accepted as off, matching the sibling env knobs
 * (BWAMEM3_METH_SEED_FILTER=0, BWA3_SA_PER_READ=0). */
static inline int meth_prune_env_mode_override()
{
    static const int ov = []() -> int {
        const char *m = getenv("BWAMEM3_METH_SEED_PRUNE");
        if (m == NULL || *m == '\0') return -1;
        if (strcmp(m, "spec30") == 0)                     return MEM_METH_PRUNE_SPEC30;
        if (strcmp(m, "baseline") == 0)                   return MEM_METH_PRUNE_BASELINE;
        if (strcmp(m, "off") == 0 || strcmp(m, "0") == 0) return MEM_METH_PRUNE_OFF;
        fprintf(stderr, "[W::meth-seed-prune] ignoring BWAMEM3_METH_SEED_PRUNE='%s' "
                        "(want off|spec30|baseline); using the --meth-seed-prune setting\n", m);
        return -1;
    }();
    return ov;
}
/* BWAMEM3_METH_PRUNE_ALT_REALIGN=off (or 0): leave the seed prune's ALT realign
 * off (the bare rule, for A/B), the spelling BWAMEM3_METH_SEED_PRUNE takes for
 * off. Unset, empty, on or 1: on. Any other value warns once and keeps it on,
 * so a misspelt A/B arm is not silently the realign. A magic static, like
 * meth_prune_env_mode_override, so the parse and warning run once. */
static inline bool meth_prune_alt_realign_env_on()
{
    static const bool on = []() {
        const char *e = getenv("BWAMEM3_METH_PRUNE_ALT_REALIGN");
        if (e == NULL || *e == '\0') return true;
        if (strcmp(e, "off") == 0 || strcmp(e, "0") == 0) return false;
        if (strcmp(e, "on") == 0 || strcmp(e, "1") == 0) return true;
        fprintf(stderr, "[W::meth-seed-prune] ignoring BWAMEM3_METH_PRUNE_ALT_REALIGN='%s' "
                        "(want off|0|on|1); the ALT realign stays on\n", e);
        return true;
    }();
    return on;
}
static inline int meth_seed_prune_mode(const mem_opt_t *opt, int *T, int *L, int *U, int *Kb)
{
    /* Thresholds: compile-time defaults, env-overridable (validated) for A/B.
     * Each is a C++11 function-local static (a "magic static"): its initializer
     * runs exactly once and thread-safely, so the worker threads that call this
     * concurrently from mem_chain_seeds cannot race the cache -- unlike the
     * hand-rolled `if (!tinit)` flag this replaces, which was a data race on
     * non-atomic statics (matches meth_seed_filter_enabled's IIFE pattern). */
    static const int t  = meth_prune_env_int("BWAMEM3_METH_PRUNE_T",  30);
    static const int l  = meth_prune_env_int("BWAMEM3_METH_PRUNE_L",  25);
    static const int u  = meth_prune_env_int("BWAMEM3_METH_PRUNE_U",  22);
    static const int kb = meth_prune_env_int("BWAMEM3_METH_PRUNE_KB",  1);
    *T = t; *L = l; *U = u; *Kb = kb;
    const int ov = meth_prune_env_mode_override();   /* cached; env wins over the opt field */
    if (ov >= 0) return ov;
    return opt ? opt->meth_seed_prune : MEM_METH_PRUNE_OFF;
}

/* BWAMEM3_METH_SEED_PRUNE_STATS=1: sum input vs kept SMEMs across all pruned
 * batches and print the pruned fraction once at exit, with the ALT realign's
 * counts: alt_fired_reads, the reads whose pruned alignment had a live ALT
 * region, alt_realigned_reads, the reads aligned again without the prune
 * (those and, under paired-end, their mates), and alt_split_rounds, the
 * extension rounds whose realigned reads took more than one BATCH_SIZE kernel
 * call (so a test can see that path ran). The SMEM counts cover the pruned
 * pass only: a realigned read's unpruned seeds are not added. Other diagnostics
 * fed from inside mem_kernel1_core/mem_kernel2_core (the per-read
 * BWAMEM3_ALT_PROJECT_TRACE rows, the chain and BWAMEM3_DEDUP_STATS counters)
 * see a realigned read twice, the discarded pruned pass first and the realign
 * second; only the projection trace's read and snapshot counts are corrected
 * (mem_meth_project_replace). Measurement only (a
 * single cached-bool branch per pruned batch, inert unless armed); mirrors the
 * BWAMEM3_DEDUP_STATS dumper. Lets a test prove the prune actually removes
 * seeds -- an identity/placement-invariance check alone passes even if the
 * prune silently became a no-op. */
static std::atomic<uint64_t> g_meth_prune_total{0};
static std::atomic<uint64_t> g_meth_prune_kept{0};
static std::atomic<uint64_t> g_meth_prune_alt_fired{0};
static std::atomic<uint64_t> g_meth_prune_alt_realigned{0};
static std::atomic<uint64_t> g_meth_prune_alt_split{0};
static inline bool meth_prune_stats_on()
{
    static const bool on = []() {
        const char *e = getenv("BWAMEM3_METH_SEED_PRUNE_STATS");
        return e && *e && !(e[0] == '0' && e[1] == '\0');
    }();
    return on;
}
static struct MethPruneStatsDumper {
    ~MethPruneStatsDumper() {
        if (!meth_prune_stats_on()) return;
        uint64_t t = g_meth_prune_total.load(), k = g_meth_prune_kept.load();
        fprintf(stderr,
            "[meth-seed-prune-stats] total_smem=%llu kept_smem=%llu pruned_frac=%.4f "
            "alt_fired_reads=%llu alt_realigned_reads=%llu alt_split_rounds=%llu\n",
            (unsigned long long)t, (unsigned long long)k,
            t ? 1.0 - (double)k / (double)t : 0.0,
            (unsigned long long)g_meth_prune_alt_fired.load(),
            (unsigned long long)g_meth_prune_alt_realigned.load(),
            (unsigned long long)g_meth_prune_alt_split.load());
    }
} g_meth_prune_stats_dumper;

/* Compact matchArray in place under the resolved prune mode, returning the new
 * SMEM count. rid grouping/order is preserved and each read's longest SMEM
 * (imax, the first on a tie) is always kept, so a read's rid-group is never
 * emptied. spec30: per read M = longest SMEM length; regime A (M < T) keeps
 * all, regime B (M >= T) keeps len >= L or (unique and len >= U). baseline:
 * drop iff len < L and SA-count > Kb. Extracted from mem_chain_seeds so the
 * rule is a single pure function (unit-checkable over hand-built arrays). */
static int64_t meth_prune_compact(SMEM *matchArray, int64_t num_smem,
                                  int mode, int T, int L, int U, int Kb)
{
    int64_t w = 0, ri = 0;
    while (ri < num_smem) {
        int32_t rid_cur = smem_rid(&matchArray[ri]);
        int64_t rj = ri, imax = ri; int32_t M = -1;
        while (rj < num_smem && smem_rid(&matchArray[rj]) == rid_cur) {
            int32_t ln = matchArray[rj].n + 1 - matchArray[rj].m;
            if (ln > M) { M = ln; imax = rj; }
            rj++;
        }
        for (int64_t k = ri; k < rj; k++) {
            int32_t ln = matchArray[k].n + 1 - matchArray[k].m;
            int keep;
            if (k == imax) keep = 1;                 /* never empty a read */
            else if (mode == MEM_METH_PRUNE_SPEC30) {
                if (M < T) keep = 1;                 /* regime A: keep all */
                else keep = (ln >= L) ||             /* regime B */
                            (matchArray[k].s == 1 && ln >= U);
            } else {                                 /* baseline */
                keep = (ln >= L) || (matchArray[k].s <= (int64_t)Kb);
            }
            if (keep) { if (w != k) matchArray[w] = matchArray[k]; w++; }
        }
        ri = rj;
    }
    if (meth_prune_stats_on()) {
        g_meth_prune_total.fetch_add((uint64_t)num_smem, std::memory_order_relaxed);
        g_meth_prune_kept.fetch_add((uint64_t)w, std::memory_order_relaxed);
    }
    return w;
}

static inline int meth_seed_to_orig(const bntseq_t *seed_bns,
                                    const bntseq_t *orig_bns,
                                    int64_t seed_rbeg, int32_t seed_len,
                                    int read_meth_base_ot,
                                    int64_t *orig_rbeg, int *orig_rid,
                                    int8_t *hypothesis)
{
    if (seed_bns == NULL || orig_bns == NULL) return -1;
    if (seed_rbeg < 0 || seed_rbeg >= (seed_bns->l_pac << 1)) return -1;

    /* Decode the seed start to a forward seed coordinate + RC flag. */
    int seed_is_rev = 0;
    int64_t seed_fwd = bns_depos(seed_bns, seed_rbeg, &seed_is_rev); /* [0,L_seed) */
    int seed_rid = bns_pos2rid(seed_bns, seed_fwd);
    if (seed_rid < 0) return -1;

    /* Seed contig order is r0,f0,r1,f1,...: orig contig = rid/2, OT iff odd. */
    int o_rid = seed_rid >> 1;
    if (o_rid < 0 || o_rid >= orig_bns->n_seqs) return -1;
    *hypothesis = (int8_t)(seed_rid & 1); /* 1=f=OT(C→T), 0=r=OB(G→A) */

    /* Drop cross-chemistry seeds by read number (see meth_seed_filter_enabled).
     * parity = seed_rid & 1 (which converted copy: 1=OT/f, 0=OB/r); seed_is_rev =
     * genomic strand; read# = read_meth_base_ot (R1=1/OT, R2=0/OB). Keep iff the
     * seed's implied chemistry (parity XOR strand) equals the read number. */
    if (read_meth_base_ot >= 0 && meth_seed_filter_enabled()) {
        if ((((int)(seed_rid & 1)) ^ seed_is_rev) != (read_meth_base_ot & 1))
            return -1; /* cross-chemistry seed: drop */
    }

    /* f/r seed contigs are forward projections of the original, so the seed-local
     * offset is the original-local offset. Reject seeds that bridge the contig
     * end (parity with bns_intv2rid, which returns -1 on a multi-contig / f-r
     * boundary span). seed_fwd is the FORWARD coordinate of the seed start: for a
     * forward seed the forward span is [seed_local, seed_local+span); for a
     * reverse seed bns_depos returns the rightmost forward base, so the forward
     * span is (seed_local-span, seed_local]. Require that whole span to fit the
     * seed contig (and, since the original shares the layout, the original too). */
    int64_t seed_local = seed_fwd - seed_bns->anns[seed_rid].offset;
    int64_t span = (seed_len > 0) ? (int64_t)seed_len : 1;
    int64_t span_lo = seed_is_rev ? (seed_local - span + 1) : seed_local;
    int64_t span_hi = seed_is_rev ? (seed_local + 1) : (seed_local + span); /* exclusive */
    int64_t seed_contig_len = seed_bns->anns[seed_rid].len;
    int64_t orig_contig_len = orig_bns->anns[o_rid].len;
    if (span_lo < 0 || span_hi > seed_contig_len) return -1;
    if (span_hi > orig_contig_len)                return -1;
    int64_t orig_fwd = orig_bns->anns[o_rid].offset + seed_local; /* [0,L_orig) */

    /* Re-encode the genomic strand into the ORIGINAL doubled-pac space.
     * NOTE: this mirrors the doubled-pac arithmetic used throughout pairing /
     * mate rescue (e.g. b.rb = (l_pac<<1) - (rb + te + 1)).
     * The seed and original references share identical per-contig length and
     * forward layout, so the transform is a pure per-contig forward-coordinate
     * offset shift (seed_offset → orig_offset, already applied to get orig_fwd),
     * re-encoded to the SAME strand. bns_depos is its own inverse on a single
     * position, so the START coordinate is preserved exactly across the shift;
     * extension re-derives the span. */
    if (!seed_is_rev) {
        *orig_rbeg = orig_fwd;                                   /* forward */
    } else {
        *orig_rbeg = (orig_bns->l_pac << 1) - 1 - orig_fwd;      /* reverse */
    }
    /* NOTE: the reverse-strand re-encode above is THE placement-critical line; it
     * is covered by the seed→original remap round-trip and the OT/OB paired-end
     * strand placement regression tests. */
    if (*orig_rbeg < 0 || *orig_rbeg >= (orig_bns->l_pac << 1)) return -1;
    *orig_rid = o_rid;
    return 0;
}

/* Open a new chain holding one seed: the new-chain body shared by the kbtree
 * path (chain_add_one_seed) and the flat index (ChainFlat::add), so the two
 * cannot drift. tmp->pos must already be set; the seed goes to the read's pool
 * (chain_pool_drain gives the chain its seed array). */
static inline void chain_init_new(mem_chain_t *tmp_, const bntseq_t *chain_bns,
                                  ChainSeedPool &pool, int seqid,
                                  const mem_seed_t *seed_in, int rid, int8_t meth_hyp)
{
    mem_chain_t &tmp = *tmp_;
    pool.start(&tmp, seed_in);
    tmp.rid = rid;
    tmp.seqid = seqid;
    /* is_alt indexes the chain-side bns (original in --meth). */
    tmp.is_alt = !!chain_bns->anns[rid].is_alt;
    /* D3: carry the OT/OB hypothesis on the chain (-1 non-meth). */
    tmp.meth_hypothesis = meth_hyp;
}

/* Chain one fully-resolved seed into the per-read kbtree: find the closest
 * existing chain and test_and_merge, else open a new chain. Extracted verbatim
 * from mem_chain_seeds's per-seed body so the two seed-emit paths share it: the
 * default (SEED_ORDER_OFF) streams each seed straight here as it is resolved
 * (single pass, no buffering), while the opt-in reorder modes materialize all
 * seeds, order them, then replay them through here. Behaviour is identical to
 * the previous inline body; only the call site differs. */
static inline __attribute__((always_inline)) void
chain_add_one_seed(const mem_opt_t *opt, int64_t l_pac,
                   const bntseq_t *chain_bns, kbtree_t(chn) *tree,
                   ChainSeedPool &pool, int seqid,
                   const mem_seed_t *seed_in,
                   int rid, int8_t meth_hyp)
{
    /* CHN-15: no local `mem_seed_t s = *seed_in` copy -- seed_in is const and is
     * never mutated here (test_and_merge takes const mem_seed_t*), so the probe
     * and the new-chain store read straight from seed_in. */
    mem_chain_t tmp, *lower;   // CHN-13: `upper` dropped; kb_intervalp never read it
    int to_add = 0;
    tmp.pos = seed_in->rbeg;

    if (kb_size(tree))
    {
        kb_intervalp(chn, tree, &tmp, &lower, NULL); // find the closest chain

        if (!lower || !test_and_merge(opt, l_pac, lower, pool, seed_in, rid))
            to_add = 1;
    }
    else to_add = 1;

    if (to_add) // add the seed as a new chain
    {
        chain_init_new(&tmp, chain_bns, pool, seqid, seed_in, rid, meth_hyp);
        kb_putp(chn, tree, &tmp);
        // CHN-12: (*num_seqid)++ removed with the dead num[] array (see mem_chain_seeds)
    }
}

/* Flat per-read chaining index (byte-identical to the kbtree path).
 *
 * chain_add_one_seed spends most of its time in the B-tree probe: a branchy
 * binary search over 48-byte mem_chain_t keys, one node per level. With
 * distinct keys (.pos) the probe's answer is fully determined -- kb_intervalp
 * returns the chain with the largest pos <= the seed's rbeg, or NULL -- and the
 * final in-order traversal is ascending pos. A sorted array of packed
 * (pos, chain index) keys (chain_flat_key.h) with a branchless upper_bound
 * reproduces both exactly.
 *
 * Equal keys are where the two differ: chain_cmp compares .pos only, so which
 * of two equal-pos chains the B-tree returns depends on its node layout. A
 * duplicate arises only when a new chain's pos equals its predecessor's
 * (test_and_merge never changes a chain's pos), so add() refuses exactly that
 * insert -- before mutating anything -- and the caller replays the read's seeds
 * through the unchanged kbtree path from a clean start. Reads with more than
 * `cap` chains do the same, bounding the O(n) sorted insert. Replay clears the
 * read's seed pool, so the tree path sees exactly the state it would have had
 * from the first seed. A position outside the packed key's range
 * [0, CHAIN_FLAT_POS_LIMIT = 2^43), far beyond any genome, declines the same way
 * and is counted with the cap declines.
 *
 * BWA3_CHAIN_FLAT_CAP (default 512, a non-negative integer) sets the cap; the
 * packed key's chain-index field bounds it at 2^CHAIN_FLAT_CI_BITS (1048576),
 * and a larger value is clamped to that with a warning. 0 sends
 * every read to the tree (the first new chain already meets the cap), and a small
 * cap exercises the mid-read replay; test/regression/chain_flat_replay_identity.sh
 * pins both against the default. A malformed or negative value is reported and
 * the default used. */
struct ChainFlat {
    enum Verdict { OK = 0, TIE, CAP };
    std::vector<mem_chain_t> chains;   /* insertion order */
    std::vector<uint64_t> keys;        /* ascending chain_flat_pack(pos, chains index) */
    std::vector<seed_rec_t> log;       /* this read's streamed seeds, for a replay */
    bool active = false;

    static constexpr int DEFAULT_CAP = 512;
    static_assert(DEFAULT_CAP >= 0 && (uint64_t)DEFAULT_CAP <= CHAIN_FLAT_CI_LIMIT,
                  "the default cap must keep every packed chain index below 2^CHAIN_FLAT_CI_BITS");
    static int cap() {
        static const int c = [] {
            const char *e = getenv("BWA3_CHAIN_FLAT_CAP");
            const chain_flat_cap_t r = chain_flat_parse_cap(e, DEFAULT_CAP);
            if (r.status == CHAIN_FLAT_CAP_MALFORMED)
                fprintf(stderr, "ERROR: BWA3_CHAIN_FLAT_CAP=\"%s\" is not a non-negative "
                        "integer; ignoring it (using %d).\n", e, DEFAULT_CAP);
            else if (r.status == CHAIN_FLAT_CAP_CLAMPED)
                fprintf(stderr, "[W::chain-flat] BWA3_CHAIN_FLAT_CAP=\"%s\" exceeds the flat "
                        "chaining index's %d-chain ceiling; clamping to %d.\n", e, r.cap, r.cap);
            xassert(r.cap >= 0 && (uint64_t)r.cap <= CHAIN_FLAT_CI_LIMIT,
                    "BWA3_CHAIN_FLAT_CAP: effective cap exceeds the packed chain-index field");
            g_chain_flat_cap.store(r.cap, std::memory_order_relaxed);
            return r.cap;
        }();
        return c;
    }
    void begin() {
        chains.clear(); keys.clear(); log.clear();
        active = true;
    }
    /* Chain one seed. TIE / CAP: the tree must take this read (nothing mutated). */
    inline __attribute__((always_inline)) Verdict
    add(const mem_opt_t *opt, int64_t l_pac, const bntseq_t *chain_bns,
        ChainSeedPool &pool, int seqid, const mem_seed_t *seed_in, int rid,
        int8_t meth_hyp)
    {
        const int64_t pos = seed_in->rbeg;
        /* Unpackable position (outside [0, 2^43); no real genome reaches it): the tree
         * decides, and the decline is counted with the cap declines. */
        if (!chain_flat_pos_ok(pos)) return CAP;
        const size_t r = chain_flat_rank_le(keys.data(), keys.size(), pos);
        if (r > 0) {
            const uint64_t lk = keys[r - 1];
            mem_chain_t *lower = &chains[chain_flat_ci(lk)];
            if (test_and_merge(opt, l_pac, lower, pool, seed_in, rid)) return OK;
            if (chain_flat_pos(lk) == pos) return TIE;    /* equal key: tree decides */
        }
        if ((int)chains.size() >= cap()) return CAP;
        mem_chain_t tmp;
        tmp.pos = pos;
        chain_init_new(&tmp, chain_bns, pool, seqid, seed_in, rid, meth_hyp);
        const uint32_t ci = (uint32_t)chains.size();
        chains.push_back(tmp);
        keys.insert(keys.begin() + r, chain_flat_pack(pos, ci));
        return OK;
    }
    /* Undo the flat pass: its chains own nothing, so dropping the read's seeds
     * from the pool is the whole undo. */
    void abandon(ChainSeedPool &pool) {
        pool.clear();
        active = false;
    }
};

/* Chain one seed on the flat index, falling back to (and staying on) the kbtree
 * for the rest of the read once the flat index declines. `prefix` is NULL when
 * seeds stream in (they are logged for a replay); the reorder path passes its
 * already-materialized recs[0, prefix_n) -- this seed last -- and is replayed
 * from them instead of a second copy.
 *
 * This, ChainFlat::add and chain_add_one_seed run once per resolved seed, and
 * clang keeps all three out of line under plain `inline`; always_inline folds
 * the whole per-seed walk into mem_chain_seeds. */
static inline __attribute__((always_inline)) void
chain_add_seed(ChainFlat &cf, const mem_opt_t *opt, int64_t l_pac,
               const bntseq_t *chain_bns, kbtree_t(chn) *tree,
               ChainSeedPool &pool, int seqid,
               const mem_seed_t *seed_in, int rid, int8_t meth_hyp,
               const seed_rec_t *prefix = NULL, int64_t prefix_n = 0)
{
    if (cf.active) {
        if (prefix == NULL) {
            seed_rec_t rec;
            rec.seed = *seed_in; rec.rid = rid; rec.meth_hyp = meth_hyp; rec.orig_ix = 0;
            cf.log.push_back(rec);
        }
        const ChainFlat::Verdict v = cf.add(opt, l_pac, chain_bns, pool, seqid, seed_in, rid,
                                            meth_hyp);
        if (v == ChainFlat::OK) return;
        chain_stat(v == ChainFlat::TIE ? CHS_FLAT_DECLINED_TIE : CHS_FLAT_DECLINED_CAP);
        cf.abandon(pool);
        const seed_rec_t *rs = prefix ? prefix : cf.log.data();
        const int64_t n = prefix ? prefix_n : (int64_t)cf.log.size();
        for (int64_t i = 0; i < n; ++i)
            chain_add_one_seed(opt, l_pac, chain_bns, tree, pool, seqid, &rs[i].seed,
                               rs[i].rid, rs[i].meth_hyp);
        return;
    }
    chain_add_one_seed(opt, l_pac, chain_bns, tree, pool, seqid, seed_in, rid, meth_hyp);
}

/* How many decoded hits ahead mem_chain_seeds prefetches the contig test's
 * pos2rid bucket (bns_prefetch_rid_bucket). */
#ifndef CHAIN_RID_PREFETCH_AHEAD
#define CHAIN_RID_PREFETCH_AHEAD 4
#endif
static_assert(CHAIN_RID_PREFETCH_AHEAD >= 1,
              "CHAIN_RID_PREFETCH_AHEAD must look at least one hit ahead");

/* A thread's SA-coordinate buffer for mem_chain_seeds: cap elements at p,
 * grown by that function and freed when the thread exits. */
struct sa_coord_scratch_t {
    int64_t *p = NULL;
    int64_t  cap = 0;
    sa_coord_scratch_t() {}
    ~sa_coord_scratch_t() { if (p != NULL) _mm_free(p); }
    sa_coord_scratch_t(const sa_coord_scratch_t &) = delete;
    sa_coord_scratch_t &operator=(const sa_coord_scratch_t &) = delete;
};
static thread_local sa_coord_scratch_t t_sa_coord;

/** NEW ONE **/
void mem_chain_seeds(FMI_search *fmi, const mem_opt_t *opt,
                     const bntseq_t *bns,
                     const bntseq_t *meth_orig_bns,
                     const bseq1_t *seq_,
                     int nseq,
                     int tid,
                     mem_chain_v *chain_ar,
                     mem_seed_t *seedBuf,
                     int64_t seedBufSize,
                     SMEM *matchArray,
                     int64_t num_smem,
                     int meth_no_prune)
{
    int b, e, l_rep, size = 0;
    int64_t i, pos = 0;
    int64_t smem_ptr = 0;
    /* `bns` is the SEED (f/r-doubled) BNS used to decode SA coordinates. In
     * --meth we remap each seed hit into ORIGINAL coordinates before chaining, so
     * the chain-side bns / l_pac (rid lookup, strand-boundary merge test) must be
     * the ORIGINAL ones. Outside --meth chain_bns == bns. */
    const int meth_remap = (opt->meth_mode && meth_orig_bns != NULL);
    const bntseq_t *chain_bns = meth_remap ? meth_orig_bns : bns;
    int64_t l_pac = chain_bns->l_pac;
    /* Seed-emit strategy. OFF (the default) streams each resolved seed straight
     * into the kbtree in resolve order — no recs[] buffer, no order_seeds pass —
     * which is byte-identical to, and as cheap as, the pre-seed-order baseline.
     * Only a selected reorder mode needs the materialize/order/replay path. */
    const int reorder = (opt->seed_emit_order != SEED_ORDER_OFF);

    /* CHN-12: the per-read `int num[nseq]` counter (zeroed each batch, incremented
     * once per opened chain via a stack-passed pointer) was never read anywhere --
     * pure dead work. Removed along with chain_add_one_seed's num_seqid parameter. */
    /* sa_coord is this thread's own buffer, kept from one work item to the
     * next (sa_coord_scratch_t). It used to be allocated and freed per call:
     * 24 MB at the default -c, of which a call touches a small part, so with
     * 16 threads taking and returning such blocks the allocator handed out a
     * different range each time and the pages touched in each stayed
     * resident. Its contents are dead on entry (every element read is written
     * first in this call), and capacity never reaches the output, so reusing
     * a buffer a previous call grew changes nothing but where the data sits. */
    int smem_buf_size = 6000;
    if (t_sa_coord.p == NULL || t_sa_coord.cap < (int64_t)opt->max_occ * smem_buf_size) {
        _mm_free(t_sa_coord.p);
        t_sa_coord.p = (int64_t *) _mm_malloc(sizeof(int64_t) * opt->max_occ * smem_buf_size, 64);
        xassert(t_sa_coord.p != NULL, "out of memory: sa_coord");
        t_sa_coord.cap = (int64_t)opt->max_occ * smem_buf_size;
    } else if (opt->max_occ > 0) {
        /* A buffer an earlier call grew: start from the SMEM count it holds. */
        smem_buf_size = (int)std::min<int64_t>(t_sa_coord.cap / opt->max_occ, INT_MAX / 2);
    }
    int64_t *sa_coord = t_sa_coord.p;
    int64_t seedBufCount = 0;

    /* Seed-order refactor (Phase A buffer, Spec S4): one fully-resolved seed per
     * SA hit, sized by RESOLVED-seed count (the prefetch ceiling), NOT SMEM count.
     * Persisted across reads in this call and freed at function end. */
    seed_rec_t *recs = NULL;
    int64_t recs_cap = 0;

    for (int l=0; l<nseq; l++)
        kv_init(chain_ar[l]);

    /* --meth-seed-prune: compact matchArray in place BEFORE SA resolution so the
     * prefetch, resolve loop and chaining all see the pruned set (this is what
     * captures the SA-lookup saving). Preserves rid grouping/order and always
     * keeps each read's longest SMEM, so no read's rid-group is emptied (the loop
     * below maps chains by read-run position). Only active under --meth with a
     * remap bns; OFF (--meth-seed-prune=off) is byte-identical to the pre-prune
     * seeding. Default is SPEC30 under --meth (set in fastmap.cpp). meth_no_prune
     * is the ALT realign's second pass: the caller's choice, passed down rather
     * than read from thread state, so the mode a call runs is in its arguments. */
    {
        int mp_T, mp_L, mp_U, mp_Kb;
        int mp_mode = meth_seed_prune_mode(opt, &mp_T, &mp_L, &mp_U, &mp_Kb);
        if (meth_no_prune) mp_mode = MEM_METH_PRUNE_OFF;
        if (meth_remap && mp_mode != MEM_METH_PRUNE_OFF && num_smem > 0)
            num_smem = meth_prune_compact(matchArray, num_smem,
                                          mp_mode, mp_T, mp_L, mp_U, mp_Kb);
    }

    // filter seq at early stage than this!, shifted to collect!!!
    // if (len < opt->min_seed_len) return chain; // if the query is shorter than the seed length, no match

    /* Cross-read SA resolution (default ON; BWA3_SA_PER_READ=1 restores the
     * per-read call for A/B).
     *
     * get_sa_entries_prefetch is a multi-lane refill pipeline
     * (SA_RESOLVE_LANES_DEFAULT lanes, FMI_search.cpp) over independent
     * compressed-SA walks. Calling it once per read starves it: the median read
     * supplies ~13 positions, so when the pipeline was 20 lanes wide mean lane
     * occupancy was only 10.5/20 and ~20% of all walk rounds ran with a SINGLE
     * lane active (fully serialized DRAM latency). The whole batch's SMEMs are
     * already resident in matchArray, rid-sorted and rid-grouped, so resolving a
     * run of reads per call keeps the lanes full. Measured -21..-28% on MEM_SA / -2.0..-2.4% on kernel time,
     * byte-identical, across Graviton4 / Sapphire Rapids / Zen3.
     *
     * Order-preserving by construction: the per-read loop below consumes SMEM
     * runs contiguously in matchArray order, and the staging loop inside
     * get_sa_entries_prefetch enumerates each SMEM's occurrences with the
     * identical stride/cap rule. A chunk's coordArray is therefore the exact
     * concatenation of the per-read ones it covers, so each read's positions stay
     * in that read's order and `mypos` is a simple cursor from the chunk base. */
#if SA_COMPRESSION
    /* Treat an explicit "0" as off, matching meth_seed_filter_enabled(): a
     * presence-only check would let BWA3_SA_PER_READ=0 silently flip on per-read
     * mode and quietly invalidate an A/B comparison run. */
    static const int sa_per_read = []() {
        const char *e = getenv("BWA3_SA_PER_READ");
        return e != NULL && strcmp(e, "0") != 0;
    }();
    const int sa_across = !sa_per_read;
    /* --compat=bwa-mem2 reproduces bwa-mem2's sentinel-row coordinate (see
     * compat_target_t::sa_sentinel_drop_offset); every other target and the
     * default report the correct one. NULL-tolerant like the chain filter's
     * compat read, although mem_opt_init never leaves compat NULL. */
    const int sa_drop_sentinel_offset =
        (opt->compat != NULL) && opt->compat->sa_sentinel_drop_offset;
#else
    /* The walk inside get_sa_entries_prefetch assumes the compressed-SA index
     * layout; an uncompressed build resolves via get_sa_entries below instead. */
    const int sa_across = 0;
#endif
    /* Resolve in read-run-aligned chunks rather than one whole-batch call. Two
     * independent reasons, and the tighter one sets the size:
     *   1. Memory. A whole-batch position count is unbounded on repetitive input,
     *      and get_sa_entries_prefetch's staging (t_sa) is thread_local and
     *      grow-only, so one pathological batch would pin that high-water for the
     *      life of the process.
     *   2. Cache. Staging is 16 B/position across pos_ar+map_ar. Per-read it was
     *      L1-resident; a whole batch (~58k positions) is ~930 KB and spills L2.
     * 16k positions = 256 KB of staging, still three orders of magnitude more than
     * the ~13-57 a single read supplies -- far past where occupancy saturates.
     * A chunk sweep (1k..256k) is flat, so this is a comfortable default, not a
     * tuned one. */
    constexpr int64_t sa_chunk_positions = 16384;
    int64_t mypos = 0;          /* cursor into sa_coord, relative to chunk start */
    int64_t sa_n = 0;           /* decoded entries in sa_coord (prefetch bound) */
    int64_t chunk_end = 0;      /* exclusive SMEM index resolved so far */
    int64_t sa_cap = t_sa_coord.cap;   /* sa_coord elements */

    uint64_t tim = __rdtsc();
    /* Guard on `smem_ptr < num_smem` (unconsumed SMEMs remain), NOT the legacy
     * `pos < num_smem - 1`. Since `smem_ptr == pos + 1` after any read is
     * processed, the two are identical for every batch with num_smem >= 2 (the
     * entire non-meth path and all normal meth batches). They diverge only on the
     * first iteration when num_smem == 1, where `0 < 0` is false: the legacy form
     * skipped the whole loop and dropped the sole surviving read as unmapped. The
     * --meth-seed-prune compaction above makes a single-SMEM batch reachable (a
     * ragged trailing batch whose one rid-group prunes to its longest seed), so
     * fix the pre-existing off-by-one here. The inner do-while keeps its
     * `pos < num_smem - 1` -- that is a real bounds guard for matchArray[pos+1]. */
    for (int l=0; l<nseq && smem_ptr < num_smem; l++)
    {
        // addition, FIX FIX FIX!!!!! THIS!!!!
        //if (aux_->mem.n == 0) continue;

        if (smem_rid(&matchArray[smem_ptr]) > l) continue;
        if (seq_[l].l_seq < opt->min_seed_len) continue;
        assert(smem_rid(&matchArray[smem_ptr]) == l);

        /* Per-thread persistent chaining B-tree (see ChnTreeScratch above):
         * init once per thread, kb_reset (below) between reads instead of a
         * per-read kb_init/kb_destroy. Byte-identical -- tree structure,
         * comparisons, and traversal order depend only on the seeds inserted,
         * never on node provenance, and chaining never deletes, so the reset
         * reproduces the fresh kb_init state exactly -- and the common
         * single-leaf-root read then does zero allocations. */
        static thread_local ChnTreeScratch chn_scratch;
        kbtree_t(chn) *tree = chn_scratch.t;
        static thread_local ChainFlat chn_flat;
        chn_flat.begin();
        static thread_local ChainSeedPool chn_pool;
        chn_pool.clear();
        mem_chain_v *chain = &chain_ar[l];
        size = 0;

        b = e = l_rep = 0;
        pos = smem_ptr - 1;
        //for (i = 0, b = e = l_rep = 0; i < aux_->mem.n; ++i) // compute frac_rep
        do
        {
            pos ++;
            SMEM *p = &matchArray[pos];
            int sb = p->m, se = p->n + 1;
            if (p->s <= opt->max_occ) continue;
            if (sb > e) l_rep += e - b, b = sb, e = se;
            else e = e > se? e : se;
        } while (pos < num_smem - 1 && smem_rid(&matchArray[pos]) == smem_rid(&matchArray[pos + 1]));
        l_rep += e - b;

        // assert(pos - smem_ptr + 1 < 6000);
        /* sa_across grows sa_coord per chunk below; a grow here would move the
         * buffer out from under the chunk it already filled. */
        if (!sa_across && pos - smem_ptr + 1 >= smem_buf_size)
        {
            /* csize is in ELEMENTS, matching nsize (see _mm_realloc). sa_coord
             * holds max_occ entries per SMEM, so the old element count is
             * max_occ * smem_buf_size -- not smem_buf_size, which understated it
             * by a factor of max_occ and left the tail of the buffer uncopied.
             * Harmless today only because sa_coord's contents are dead here (the
             * resolve that fills it runs after this grow), but it silently
             * corrupts any caller that makes them live across the grow. */
            int64_t csize = (int64_t)opt->max_occ * smem_buf_size;
            /* A single read can yield more than 2x the current SMEM count, so
             * one doubling may not be enough -- grow until the buffer holds the
             * whole run, or the subsequent get_sa_entries* writes overrun it. */
            while (pos - smem_ptr + 1 >= smem_buf_size)
                smem_buf_size *= 2;
            sa_coord = (int64_t *) _mm_realloc(sa_coord, csize,
                                               (int64_t)opt->max_occ * smem_buf_size,
                                               sizeof(int64_t));
            xassert(sa_coord != NULL, "out of memory: sa_coord");
            t_sa_coord.p = sa_coord;
            t_sa_coord.cap = (int64_t)opt->max_occ * smem_buf_size;
        }

        /* Phase A buffer (Spec S4): resolved-seed records for the reorder path.
         * Grow with realloc, persist across reads. Reset nrec per read. Only the
         * opt-in reorder modes populate it; OFF streams straight to chaining. */
        int64_t nrec = 0;
        if (reorder)
        {
            /* Tight ceiling: each SMEM contributes at most min(occ, max_occ)
             * resolved seeds (the resolve loop below stops at the occurrence
             * count and caps at max_occ), so summing that is a far snugger bound
             * than the old (#SMEMs * max_occ) worst case whenever most SMEMs are
             * low-occurrence. Still a strict upper bound on nrec. */
            int64_t recs_need = 0;
            for (int64_t si = smem_ptr; si <= pos; ++si)
            {
                int64_t occ = matchArray[si].s;
                recs_need += occ < opt->max_occ ? occ : opt->max_occ;
            }
            if (recs_need > recs_cap)
            {
                recs_cap = recs_need;
                /* CodeRabbit: temp pointer so a NULL realloc doesn't leak recs. */
                seed_rec_t *recs_new = (seed_rec_t *) realloc(recs, recs_cap * sizeof(seed_rec_t));
                xassert(recs_new != NULL, "out of memory: recs_new");
                recs = recs_new;
            }
        }

        int64_t id = 0, cnt_ = 0;
        #if SA_COMPRESSION
        if (sa_across)
        {
            /* Start a new chunk when this read's run falls outside the resolved
             * one. Chunk boundaries are read-run boundaries, so a read's
             * positions are never split across two calls and `mypos` stays a
             * simple cursor from the chunk's base. */
            if (smem_ptr >= chunk_end)
            {
                int64_t need = 0, si = smem_ptr;
                while (si < num_smem)
                {
                    /* Extend by one whole read-run (matchArray is rid-grouped). */
                    int64_t run_start = si, run_need = 0;
                    int32_t rid_cur = smem_rid(&matchArray[si]);
                    while (si < num_smem && smem_rid(&matchArray[si]) == rid_cur)
                    {
                        int64_t occ = matchArray[si].s;
                        run_need += occ < opt->max_occ ? occ : opt->max_occ;
                        si++;
                    }
                    /* Always take at least one run, even if it alone exceeds the
                     * budget -- a single read must never be split. */
                    if (need > 0 && need + run_need > sa_chunk_positions)
                    {
                        si = run_start;
                        break;
                    }
                    need += run_need;
                    if (need >= sa_chunk_positions) break;
                }
                chunk_end = si;
                if (need > sa_cap)
                {
                    sa_coord = (int64_t *) _mm_realloc(sa_coord, sa_cap, need, sizeof(int64_t));
                    xassert(sa_coord != NULL, "out of memory: sa_coord");
                    sa_cap = need;
                    t_sa_coord.p = sa_coord;
                    t_sa_coord.cap = need;
                }
                uint64_t tim_sa = __rdtsc();
                fmi->get_sa_entries_prefetch(&matchArray[smem_ptr], sa_coord, &cnt_,
                                             chunk_end - smem_ptr, opt->max_occ, tid, id,
                                             sa_drop_sentinel_offset, /*trust_s1_tag=*/true);
                tprof[TPROF_MEM_SA][tid] += __rdtsc() - tim_sa;
                mypos = 0;
                sa_n = cnt_;
            }
        }
        else
        {
            mypos = 0;   /* per-read path: sa_coord is rewritten for each read */
            uint64_t tim = __rdtsc();
            fmi->get_sa_entries_prefetch(&matchArray[smem_ptr], sa_coord, &cnt_,
                                         pos - smem_ptr + 1, opt->max_occ, tid, id,
                                         sa_drop_sentinel_offset,
                                         /*trust_s1_tag=*/true);  // sa compressed prefetch
            tprof[TPROF_MEM_SA][tid] += __rdtsc() - tim;
            sa_n = cnt_;
        }
        #else
        mypos = 0;
        #endif

        for (i = smem_ptr; i <= pos; i++)
        {
            SMEM *p = &matchArray[i];
            int64_t step;
            int32_t count, slen = p->n + 1 - p->m; // seed length
            int64_t k;
            step = p->s > opt->max_occ? p->s / opt->max_occ : 1;

            int cnt = 0;
            #if !SA_COMPRESSION
            uint64_t tim = __rdtsc();
            fmi->get_sa_entries(p, sa_coord, &cnt, 1, opt->max_occ);
            tprof[TPROF_MEM_SA][tid] += __rdtsc() - tim;
            sa_n = cnt;
            #endif

            cnt = 0;
            for (k = count = 0; k < p->s && count < opt->max_occ; k += step, ++count)
            {
                mem_seed_t s;
                int rid;

                /* Phase A (resolve). B2/B3: the SA cursor advances BEFORE any drop
                 * (rid<0 / un-remappable meth) — a dropped hit still consumes a
                 * slot. The #if SA_COMPRESSION / #else regimes index different
                 * cursors (global mypos vs per-SMEM cnt); keep both. */
                #if SA_COMPRESSION
                const int64_t cur = mypos++;
                #else
                const int64_t cur = cnt++;
                #endif
                s.rbeg = sa_coord[cur];
                /* Prefetch the contig test's pos2rid bucket a few hits ahead:
                 * hits are spread over the genome, so each bns_intv2rid would
                 * otherwise miss on a random line of the ~0.75 MB table. The
                 * look-ahead runs across SMEMs (and reads of the same chunk);
                 * in the !SA_COMPRESSION build sa_coord holds one SMEM, so it
                 * only fires on SMEMs with more hits than the distance. Under
                 * --meth, bns is the seed index's and meth_seed_to_orig's
                 * bns_pos2rid reads the same bucket of its (twice as large)
                 * table first, so the same hint serves its remap. */
                if (cur + CHAIN_RID_PREFETCH_AHEAD < sa_n)
                    bns_prefetch_rid_bucket(bns, sa_coord[cur + CHAIN_RID_PREFETCH_AHEAD]);

                s.qbeg = p->m;
                s.score= s.len = slen;
                // Propagate SMEM SA-count so chain_n_hits gates --supp-rep-hard-cap.
                s.n_hits = static_cast<int32_t>(p->s);
                /* CHN-18: dropped the per-seed `if (s.rbeg < 0 || s.len < 0) fprintf`
                 * sanity branch -- a never-firing debug guard (valid SA decodes give
                 * rbeg >= 0 and len = p->n+1-p->m >= 0) that only wrote to stderr and
                 * never altered s or control flow, so removal is output-identical. */

                /* D3 (--meth, PR-3) seed→original remap (spec §5.2). The SA coord
                 * just decoded (s.rbeg) is in SEED (f/r-doubled) coordinates. Map
                 * it to ORIGINAL doubled-pac coords + an OT/OB hypothesis so all
                 * downstream chaining/extension/output sees original space only.
                 * Non-meth: chain_bns == bns and rid is the seed rid as before. */
                int8_t meth_hyp = -1;
                if (meth_remap) {
                    int64_t o_rbeg = 0; int o_rid = -1;
                    if (meth_seed_to_orig(bns, meth_orig_bns, s.rbeg, s.len,
                                          seq_[l].meth_base_ot,
                                          &o_rbeg, &o_rid, &meth_hyp) != 0)
                        continue; /* un-remappable, or cross-chemistry: drop the seed */
                    s.rbeg = o_rbeg;
                    rid = o_rid;
                } else {
                    rid = bns_intv2rid(bns, s.rbeg, s.rbeg + s.len);
                }
                // bridging multiple reference sequences or the
                // forward-reverse boundary; TODO: split the seed;
                // don't discard it!!!
                if (rid < 0) continue;

                if (!reorder)
                {
                    /* OFF (default): chain the seed immediately, in resolve
                     * order — the single-pass streaming path. No recs[] write,
                     * no order_seeds; byte-identical to buffering with the
                     * identity order but without the double memory traffic. */
                    chain_add_seed(chn_flat, opt, l_pac, chain_bns, tree, chn_pool, l,
                                   &s, rid, meth_hyp);
                }
                else
                {
                    // Phase A: append the fully-resolved seed (drops above already
                    // consumed the SA slot). B1: copy the FULL mem_seed_t.
                    seed_rec_t *r = &recs[nrec++];
                    r->seed = s;
                    r->rid = rid;
                    r->meth_hyp = meth_hyp; // -1 when !meth_remap
                    r->orig_ix = (uint32_t)(nrec - 1);
                }
            }
        } // seeds

        if (reorder)
        {
            // Phase B (order). Stable on orig_ix.
            order_seeds(recs, nrec, opt->seed_emit_order);

            // Phase C (chain). Replay the ordered buffer through the shared
            // chaining helper. S5: equal-pos insertion order into the kbtree is
            // preserved (no dedup/compact beyond order_seeds).
            for (int64_t ri = 0; ri < nrec; ++ri)
                chain_add_seed(chn_flat, opt, l_pac, chain_bns, tree, chn_pool, l,
                               &recs[ri].seed, recs[ri].rid, recs[ri].meth_hyp,
                               recs, ri + 1);
        } // reorder

        smem_ptr = pos + 1;
        if (chn_flat.active) {
            chain_stat(CHS_FLAT_READS);
            /* ascending pos == the kbtree's in-order traversal (keys distinct) */
            size = (int)chn_flat.chains.size();
            kv_resize(mem_chain_t, *chain, size);
            for (uint64_t k : chn_flat.keys)
                chain->a[chain->n++] = chain_pool_drain(chn_flat.chains[chain_flat_ci(k)], chn_pool, seedBuf,
                                                        &seedBufCount, seedBufSize);
            chn_flat.active = false;
        } else {
        size = kb_size(tree);

        kv_resize(mem_chain_t, *chain, size);

#define traverse_func(p_) (chain->a[chain->n++] = chain_pool_drain(*(p_), chn_pool, seedBuf, \
                                                                  &seedBufCount, seedBufSize))
        __kb_traverse(mem_chain_t, tree, traverse_func);
#undef traverse_func
        }

        for (i = 0; i < chain->n; ++i)
            chain->a[i].frac_rep = (float)l_rep / seq_[l].l_seq;

        /* Filter this read's chains now, while they and their seeds are still in cache. This
         * was a separate pass over the batch in mem_kernel1_core, after every read had been
         * chained, by which time the batch's chains and seed window had left L2. The filter
         * reads only this read's chains, opt and tid's scratch, and nothing reads the chains
         * between here and that pass, so the result is the same. */
        chain->n = mem_chain_flt(opt, (int)chain->n, chain->a, tid);

        kb_reset(chn, tree); // reuse the tree for the next read (no destroy/re-init)

    } // iterations over input reads
    tprof[TPROF_MEM_SA_BLOCK][tid] += __rdtsc() - tim;

    /* sa_coord stays with the thread (t_sa_coord). */
    free(recs);
}

void mem_seed_scratch_reserve(mem_cache *mmc, int tid, int nseq, int64_t tot_len)
{
    // enc_qdb is sized in *bytes* (= tot_len). Track its capacity via the
    // dedicated wsize_qdb so it stays correct independent of wsize_mem,
    // which mem_collect_smem grows in *SMEM-entry* units. On short-read
    // workloads (≤50 bp aDNA), the post-mem_collect_smem wsize_mem in SMEM
    // units can exceed tot_len in bytes, which would make the legacy
    // `if (tot_len >= wsize_mem)` gate skip the enc_qdb realloc on
    // subsequent batches even when enc_qdb is undersized.
    if (tot_len > mmc->wsize_qdb[tid]) {
        int64_t tmp = mmc->wsize_qdb[tid];
        uint8_t *new_enc_qdb = (uint8_t *) realloc(mmc->enc_qdb[tid],
                                                   tot_len * sizeof(uint8_t));
        if (new_enc_qdb == NULL) err_fatal_quick(__func__, "out of memory growing enc_qdb");
        mmc->enc_qdb[tid] = new_enc_qdb;
        mmc->wsize_qdb[tid] = tot_len;
        if (bwa_verbose >= 4) {
            fprintf(stderr, "[%0.4d] Re-allocating enc_qdb: "
                    "%" PRId64 " -> %" PRId64 "\n",
                    tid, tmp, mmc->wsize_qdb[tid]);
        }
    }

    // matchArray only: round 1 emits at most one SMEM per query base, so tot_len entries
    // hold it; mem_collect_smem grows it before rounds 2 and 3 and raises wsize_mem with it.
    // Strictly greater: at equality the buffer already fits, so there is nothing to grow.
    if (tot_len > mmc->wsize_mem[tid])
    {
        int64_t tmp = mmc->wsize_mem[tid];
        mmc->wsize_mem[tid] = tot_len;
        if (bwa_verbose >= 4) {
            fprintf(stderr, "[%0.4d] Re-allocating SMEM scratch: "
                    "%" PRId64 " -> %" PRId64 "\n",
                    tid, tmp, mmc->wsize_mem[tid]);
        }
        mmc->matchArray[tid]   = (SMEM *) _mm_realloc(mmc->matchArray[tid],
                                                      tmp, mmc->wsize_mem[tid], sizeof(SMEM));
    }

    // The per-read int arrays. mem_collect_smem writes [0, nseq) (rounds 1 and 3) and
    // [0, pos) (round 2), with pos <= num_smem1 <= tot_len. nseq can exceed tot_len when
    // the block holds zero-length reads. Own capacity: wsize_mem grows with matchArray.
    // Contents need not survive a grow: mem_collect_smem rewrites every entry it reads.
    const int64_t need = tot_len > nseq ? tot_len : (int64_t)nseq;
    if (need > mmc->wsize_seed_ar[tid])
    {
        const int64_t old = mmc->wsize_seed_ar[tid];
        const size_t bytes = (size_t)need * sizeof(int32_t);
        int32_t *p;
        if ((p = (int32_t *) realloc(mmc->min_intv_ar[tid], bytes)) == NULL)
            err_fatal_quick(__func__, "out of memory growing min_intv_ar");
        mmc->min_intv_ar[tid] = p;
        if ((p = (int32_t *) realloc(mmc->query_pos_ar[tid], bytes)) == NULL)
            err_fatal_quick(__func__, "out of memory growing query_pos_ar");
        mmc->query_pos_ar[tid] = p;
        if ((p = (int32_t *) realloc(mmc->rid[tid], bytes)) == NULL)
            err_fatal_quick(__func__, "out of memory growing rid");
        mmc->rid[tid] = p;
        mmc->wsize_seed_ar[tid] = need;     /* after all three succeeded */
        if (bwa_verbose >= 4) {
            fprintf(stderr, "[%0.4d] Re-allocating seed arrays: "
                    "%" PRId64 " -> %" PRId64 "\n",
                    tid, old, need);
        }
    }
}

void mem_seed_scratch_free(mem_cache *mmc, int tid)
{
    _mm_free(mmc->matchArray[tid]);
    free(mmc->min_intv_ar[tid]);
    free(mmc->query_pos_ar[tid]);
    free(mmc->enc_qdb[tid]);
    free(mmc->rid[tid]);
    _mm_free(mmc->smem_sort_scratch[tid].cnt);
    _mm_free(mmc->smem_sort_scratch[tid].tmp);
    _mm_free(mmc->smem_sort_scratch[tid].pairs);
    mmc->matchArray[tid] = NULL;
    mmc->min_intv_ar[tid] = mmc->query_pos_ar[tid] = mmc->rid[tid] = NULL;
    mmc->enc_qdb[tid] = NULL;
    mmc->smem_sort_scratch[tid] = SmemSortScratch();
    mmc->wsize_mem[tid] = mmc->wsize_seed_ar[tid] = mmc->wsize_qdb[tid] = 0;
}

int mem_kernel1_core(FMI_search *fmi,
                     const mem_opt_t *opt,
                     bseq1_t *seq_,
                     int nseq,
                     mem_chain_v *chain_ar,
                     mem_seed_t *seedBuf,
                     int64_t seedBufSize,
                     mem_cache *mmc,
                     int tid,
                     const bntseq_t *meth_orig_bns,
                     const uint8_t  *meth_orig_pac,
                     int meth_no_prune)
{
    /* D3 (--meth, PR-3): in --meth chaining/filtering run in ORIGINAL coords;
     * outside --meth (or if a handle is missing) fall back to the seed index so
     * the non-meth path is byte-for-byte unchanged. */
    const bntseq_t *chain_bns = (opt->meth_mode && meth_orig_bns != NULL)
                                ? meth_orig_bns : fmi->idx->bns;
    const uint8_t  *chain_pac = (opt->meth_mode && meth_orig_pac != NULL)
                                ? meth_orig_pac : fmi->idx->pac;
    int i;
    int64_t num_smem = 0, tot_len = 0;
    mem_chain_v *chn;

    uint64_t tim;
    /* convert to 2-bit encoding if we have not done so */
    for (int l=0; l<nseq; l++)
    {
        char *seq = seq_[l].seq;
        int len = seq_[l].l_seq;
        tot_len += len;

        if (len > 0) nst_nt4_decode4_inplace((unsigned char *) seq, (size_t) len);
    }
    // Empty-batch fast path: a 0-base batch (e.g. malformed FASTQ parsed as a
    // single zero-length record) used to reach the seeding-buffer sizing with
    // tot_len(0) >= wsize_mem(0), routing through _mm_realloc(NULL, 0, 0, …)
    // and exiting via the post-collect overflow check. The sizing
    // (mem_seed_scratch_reserve, below) needs tot_len > 0. With no bases, there
    // are no SMEMs to collect — initialize chain_ar to empty so mem_kernel2_core
    // (which walks chain_ar unconditionally and free()s chain_ar[l].a) sees
    // a valid empty state, then let downstream stages emit unmapped records.
    if (tot_len == 0) {
        for (int l = 0; l < nseq; ++l) {
            kv_init(chain_ar[l]);
            kv_init(chain_ar[l].dropped);  /* Pass 2, which sets it, is skipped on this return */
        }
        return 1;
    }
    mem_seed_scratch_reserve(mmc, tid, nseq, tot_len);

    SMEM    *matchArray   = mmc->matchArray[tid];
    int32_t *min_intv_ar  = mmc->min_intv_ar[tid];
    int32_t *query_pos_ar = mmc->query_pos_ar[tid];
    uint8_t *enc_qdb      = mmc->enc_qdb[tid];
    int32_t *rid          = mmc->rid[tid];
    int64_t  *wsize_mem   = &mmc->wsize_mem[tid];

    tim = __rdtsc();
    /********************** Kernel 1: FM+SMEMs *************************/
    printf_(VER, "6. Calling mem_collect_smem.., tid: %d\n", tid);
    matchArray = mem_collect_smem(fmi, opt,
                                  seq_,
                                  nseq,
                                  matchArray,
                                  min_intv_ar,
                                  query_pos_ar,
                                  enc_qdb,
                                  rid,
                                  mmc->wsize_seed_ar[tid],
                                  mmc,
                                  num_smem,
                                  tid);

    // Exact-fit (num_smem == *wsize_mem) is valid: the last write lands at
    // matchArray[*wsize_mem - 1]. Trip only on a true overrun.
    if (num_smem > *wsize_mem){
        err_fatal_quick(NULL, "Error [bug]: num_smem: %lld are more than allocated space %lld.\n",
                        (long long)num_smem, (long long)*wsize_mem);
    }
    printf_(VER, "6. Done! mem_collect_smem, num_smem: %lld\n", (long long)num_smem);
    tprof[TPROF_MEM_COLLECT][tid] += __rdtsc() - tim;


    /********************* Kernel 1.1: SA2REF **********************/
    tim = __rdtsc();
    printf_(VER, "6.1. Calling mem_chain..\n");
    mem_chain_seeds(fmi, opt, fmi->idx->bns,
                    /* remap target (NULL outside --meth) */ meth_orig_bns,
                    seq_, nseq, tid,
                    chain_ar,
                    seedBuf,
                    seedBufSize,
                    matchArray,
                    num_smem,
                    meth_no_prune);

    printf_(VER, "5. Done mem_chain..\n");
    tprof[TPROF_MEM_CHAIN][tid] += __rdtsc() - tim;

    /************** Post-processing of collected smems/chains ************/
    printf_(VER, "6.1. Calling mem_chain_flt..\n");
    /* Pass 1, the chain filter, runs inside mem_chain_seeds at the end of each read
     * (mem_chain_flt there), so every read's filtered chains, and its mate's, are in
     * place for the mate-concordance-aware cap (--extend-mate-concordant) below. */
    int cap_mate_concordant = opt->mate_concordant_window != 0 && (opt->flag & MEM_F_PE)
                              && opt->max_extend_chains > 0;
    /* Resolve the concordance window: fixed CLI value if >0; else (auto == -1) the
     * estimated proper-pair insert high bound if known, else the fallback. */
    int64_t mate_win = 0;
    if (cap_mate_concordant)
        mate_win = opt->mate_concordant_window > 0 ? opt->mate_concordant_window
                 : (opt->est_insert_high > 0 ? opt->est_insert_high
                                             : MATE_CONCORDANT_WINDOW_FALLBACK);
    /* Pass 2: cap chains (mate-concordance-aware when --extend-mate-concordant). */
    for (int l=0; l<nseq; l++)
    {
        chn = &chain_ar[l];
        kv_init(chn->dropped);
        mem_dropped_v *dropped_out = opt->extend_csub ? &chn->dropped : NULL;
        if (cap_mate_concordant && (l ^ 1) < nseq) {
            int ml = l ^ 1;  /* interleaved PE: mate is the sibling index */
            chn->n = mem_chain_cap_extend_mate(chn->a, chn->n, opt->max_extend_chains,
                                               chain_ar[ml].a, chain_ar[ml].n,
                                               chain_bns, mate_win,
                                               opt->extend_tie_frac, opt->extend_tie_floor,
                                               dropped_out);
        } else {
            chn->n = mem_chain_cap_extend(chn->a, chn->n, opt->max_extend_chains,
                                          opt->extend_tie_frac, opt->extend_tie_floor,
                                          dropped_out);
        }
    }
    printf_(VER, "7. Done mem_chain_flt..\n");

    printf_(VER, "8. Calling mem_flt_chained_seeds..\n");
    /* Every chain in chain_ar[l] has seqid == l, so the screen's length test has
     * one answer per read. When it skips and the --min-ext-len filter is off, the
     * call would only walk the chains to reach that `continue` on each, so skip
     * the call. The answer is memoized on the read length (libraries are usually
     * fixed-length, so log() runs about once per batch instead of once per read). */
    mem_flt_noop_memo_t flt_memo = MEM_FLT_NOOP_MEMO_INIT;
    for (int l=0; l<nseq; l++) {
        chn = &chain_ar[l];
        if (mem_flt_chained_seeds_noop_memo(&flt_memo, opt, seq_[l].l_seq)) continue;
        /* D3: seeds are now in ORIGINAL coords (remapped in mem_chain_seeds), so
         * the seed-SW filter fetches the ORIGINAL ref window.
         * D3 (--meth, PR-4): mem_flt_chained_seeds now scores the ORIGINAL read
         * (meth_orig_seq) against the original ref with the per-chain asymmetric
         * OT/OB matrix (mem_opt_meth_mat), so bisulfite conversions are no longer
         * mis-penalized at the seed-filter stage. */
        mem_flt_chained_seeds(opt, chain_bns, chain_pac, seq_, chn->n, chn->a);
    }
    printf_(VER, "8. Done mem_flt_chained_seeds..\n");

    return 1;
}

/* Bases of query[0, qlen) that an alignment of score h0 ending just before them extends over on
 * target[0, tlen), in a band of w: up to the best local score, or all of them when that costs less
 * than the clip penalty. The choice seed extension makes. */
static int dropped_reach(const mem_opt_t *opt, const int8_t *mat, int w, int qlen, const uint8_t *query,
                         int tlen, const uint8_t *target, int pen_clip, int h0)
{
    int qle, tle, gtle, gscore, max_off;
    if (qlen <= 0 || tlen <= 0) return 0;
    const int score = ksw_extend2(qlen, query, tlen, target, meth_mat_m(opt, mat), mat, opt->o_del, opt->e_del,
                                  opt->o_ins, opt->e_ins, w, pen_clip, opt->zdrop, h0,
                                  &qle, &tle, &gtle, &gscore, &max_off);
    return gscore <= 0 || gscore <= score - pen_clip ? qle : qlen;
}

/* Grow d's query span from its seeds to what an extension of the chain would cover. bns, pac and
 * query are what its extension would have used: under --meth the original reference and read. */
static void dropped_extend(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query,
                           const uint8_t *query, mem_dropped_t *d)
{
    const int64_t l_ref = bns->l_pac << 1;
    const int8_t *mat = opt->mat;
    if (opt->meth_mode) {   /* strand-adjusted, as in mem_flt_chained_seeds */
        int m_unused;
        mat = meth_model_mat(opt, d->meth_hypothesis >= 0 && d->rb >= bns->l_pac ? d->meth_hypothesis ^ 1
                                                                                 : d->meth_hypothesis, &m_unused);
    }
    const int h0 = d->w * opt->a;
    /* How far to follow it from its diagonal: -w, or the longest gap the read's bases can pay for. */
    const int w = std::min(opt->w, cal_max_gap(opt, l_query));
    std::vector<uint8_t> ref(l_query + w + 64);
    /* Fetch [rb, re), clamped to the contig and strand of the chain's base at mid. */
    auto fetch = [&](int64_t rb, int64_t mid, int64_t re, int64_t *len) -> int64_t {
        int rid;
        if (rb < 0) rb = 0;
        if (re > l_ref) re = l_ref;
        bns_fetch_seq_into(bns, pac, &rb, mid, &re, &rid, ref.data(), len);
        if (meth_mat_m(opt, mat) == METH_M) meth_label_window(ref.data(), *len, rb, rid, bns, pac, NULL);
        return rb;
    };
    int64_t len;
    const int qb = d->qb, qe = d->qe;
    if (qb > 0) {
        const int tlen = (int) (d->rb - fetch(d->rb - qb - w, d->rb, d->rb + 1, &len));
        std::vector<uint8_t> left(query, query + qb);
        std::reverse(left.begin(), left.end());
        std::reverse(ref.begin(), ref.begin() + tlen);
        d->qb -= dropped_reach(opt, mat, w, qb, left.data(), tlen, ref.data(), opt->pen_clip5, h0);
    }
    if (qe < l_query) {
        fetch(d->re - 1, d->re - 1, d->re + (l_query - qe) + w, &len);
        d->qe += dropped_reach(opt, mat, w, l_query - qe, query + qe, (int) len - 1, ref.data() + 1, opt->pen_clip3, h0);
    }
}

/* Whether dropped chain d, charged to every region, would lower the MAPQ of one that its seeds
 * miss, below what its other competitors leave: the regions on the same bases and the chains
 * already in capped. If so, it is worth measuring where d aligns. This can miss such a region: a
 * hit on its bases that primary marking gives to a third region is taken for its competitor. d then
 * counts against every region without having been measured. */
static bool dropped_lowers_mapq(const mem_opt_t *opt, const bntseq_t *bns, const mem_alnreg_v *regs,
                                const mem_capped_t *capped, const mem_dropped_t *d)
{
    /* An ALT hit does not compete with a primary-assembly one. mem_alnreg_t::is_alt is not set yet. */
    auto is_alt = [&](const mem_alnreg_t &p) { return p.rid >= 0 && bns->anns[p.rid].is_alt; };
    for (size_t i = 0; i < regs->n; ++i) {
        mem_alnreg_t r = regs->a[i];
        if (mem_qspan_overlap(d->qb, d->qe, r.qb, r.qe, opt->mask_level)) continue;
        r.sub = std::max(r.sub, mem_capped_weight(capped, r.qb, r.qe, opt->mask_level) * opt->a);
        const bool r_alt = is_alt(r);
        for (size_t j = 0; j < regs->n; ++j)
            if (j != i && regs->a[j].score > r.sub && (r_alt || !is_alt(regs->a[j]))
                && mem_alnreg_qoverlap(&r, &regs->a[j], opt->mask_level))
                r.sub = regs->a[j].score;
        const int mapq = mem_approx_mapq_se(opt, &r);
        r.sub = std::max(r.sub, std::min(d->w * opt->a, r.score - 1));   /* as mem_seed_capped_sub */
        if (mem_approx_mapq_se(opt, &r) < mapq) return true;
    }
    return false;
}

mem_capped_t *mem_capped_list(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query,
                              const uint8_t *query, const mem_alnreg_v *regs, mem_dropped_v *dropped)
{
    if (dropped->n == 0) return NULL;
    /* One more for the chain that is not measured, and the end entry. */
    mem_capped_t *capped = (mem_capped_t *) calloc(std::min(dropped->n, (size_t) MEM_DROPPED_EXTEND_MAX) + 2,
                                                   sizeof(mem_capped_t));
    xassert(capped != NULL, "out of memory: dropped-chain list");
    for (int k = 0;; ++k) {
        mem_dropped_t *d = std::max_element(dropped->a, dropped->a + dropped->n,
                                            [](const mem_dropped_t &x, const mem_dropped_t &y) { return x.w < y.w; });
        if (d->w <= 0) break;
        /* Past the limit, or tied with the first chain past it. That one would be listed without a
         * span and count everywhere, so where a chain of its weight aligns makes no difference. */
        const auto ties = std::count_if(dropped->a, dropped->a + dropped->n,
                                        [d](const mem_dropped_t &x) { return x.w == d->w; });
        if (k + ties > MEM_DROPPED_EXTEND_MAX || !dropped_lowers_mapq(opt, bns, regs, capped, d)) {
            capped[k].w = d->w;   /* counts everywhere, so no lighter chain matters */
            break;
        }
        dropped_extend(opt, bns, pac, l_query, query, d);
        capped[k] = { d->w, d->qb, d->qe };
        d->w = 0;
    }
    return capped;
}

int mem_meth_alt_live(const mem_opt_t *opt, const uint8_t *is_alt_contig, const mem_alnreg_v *regs)
{
    if (is_alt_contig == NULL) return 0;
    for (size_t i = 0; i < regs->n; ++i) {
        const mem_alnreg_t *a = &regs->a[i];
        if (a->rid < 0 || !is_alt_contig[a->rid]) continue;
        bool shadowed = false;
        for (size_t j = 0; j < regs->n && !shadowed; ++j) {
            const mem_alnreg_t *p = &regs->a[j];
            if (p->rid < 0 || is_alt_contig[p->rid] || p->score < a->score) continue;
            shadowed = mem_alnreg_qoverlap(p, a, opt->mask_level);
        }
        if (!shadowed) return 1;
    }
    return 0;
}

int mem_kernel2_core(FMI_search *fmi,
                     const mem_opt_t *opt,
                     bseq1_t *seq_,
                     mem_alnreg_v *regs,
                     int nseq,
                     mem_chain_v *chain_ar,
                     mem_cache *mmc,
                     uint8_t *ref_string,
                     int tid,
                     const bntseq_t *meth_orig_bns,
                     const uint8_t  *meth_orig_pac,
                     mem_alnreg_t *alt_oa, mem_alnreg_v *alt_src,
                     uint8_t *meth_alt_live,
                     int meth_realign)
{
    int i;
    /* D3 (--meth, PR-3): extension/dedup must run in ORIGINAL coords. ref_string
     * is already the original .0123 (worker_aln passes mem_aln_ref_string).
     * Outside --meth these fall back to the seed/normal index unchanged. */
    const bntseq_t *aln_bns = (opt->meth_mode && meth_orig_bns != NULL)
                              ? meth_orig_bns : fmi->idx->bns;
    const uint8_t  *aln_pac = (opt->meth_mode && meth_orig_pac != NULL)
                              ? meth_orig_pac : fmi->idx->pac;
    for (int l=0; l<nseq; l++)
    {
        kv_init(regs[l]);
    }
    /****************** Kernel 2: B-SWA *********************/
    uint64_t tim = __rdtsc();
    printf_(VER, "9. Calling mem_chain2aln...\n");
    /* D3 (--meth, PR-4): mem_chain2aln_across_reads_V2 now extends the ORIGINAL
     * read bases (seq_[].meth_orig_seq, 2-bit-encoded internally) against the
     * ORIGINAL ref window with the per-hypothesis asymmetric matrix selected from
     * chain->meth_hypothesis. The ungapped fast path is disabled under --meth
     * (it cannot express the matrix). a->score / a->truesc — and therefore
     * selection (mem_mark_primary_se) and MAPQ (mem_approx_mapq_se) downstream —
     * are now original-space γ scores. A MIXED-hypothesis batch (interleaved
     * R1/OT + R2/OB — the common paired-end case) is handled by bsw_run_tier's
     * per-hypothesis partition pass inside the function: each tier's pairs are
     * split by meth_hypothesis and scored against a matching OT/OB SW object, so
     * every pair gets its asymmetric matrix. Homogeneous (single-hypothesis)
     * batches collapse to a single partition with no extra cost. */
    mem_chain2aln_across_reads_V2(opt,
                                  aln_bns,
                                  aln_pac,
                                  seq_,
                                  nseq,
                                  chain_ar,
                                  regs,
                                  mmc,
                                  ref_string,
                                  tid);

    printf_(VER, "9. Done mem_chain2aln...\n\n");
    tprof[TPROF_MEM_ALN2][tid] += __rdtsc() - tim;

    /* D3 (--meth, PR-4): the colinear alnreg merge in mem_sort_dedup_patch
     * recomputes p->score/p->truesc (feeds selection + MAPQ), so it must use the
     * ORIGINAL read + per-read OT/OB matrix like extension. Under directional
     * --meth every alnreg of a read shares one hypothesis, so one matrix per read
     * is correct. Outside --meth (or with no orig seq) it stays the projected
     * read + opt->mat — unchanged. The original read is 2-bit-encoded into a
     * reusable scratch buffer (same orientation as seq, per bwa.h). */
    uint8_t *dd_qbuf = NULL;
    int      dd_qbuf_cap = 0;
    /* One pass per read: free its chains, clear the alnregs' chain back-pointers, drop the
     * empty (purged) alnregs, then dedup/patch, ALT flags and the PE shrink below. Every step
     * reads and writes only read l's own chains and alnregs, so doing them read by read gives
     * the same arrays as doing each step over the whole batch, with each read's alnregs still in
     * cache from one step to the next. */
    for (int l=0; l<nseq; l++) {
        {
            mem_chain_v *chain = &chain_ar[l];
            for (int i = 0; i < chain->n; ++i)
            {
                mem_chain_t chn = chain->a[i];
                if (chn.m > SEEDS_PER_CHAIN)
                    free(chn.seeds);
            }
            free(chain_ar[l].a);

            /* mem_chain2aln_across_reads_V2 parks a back-pointer to the originating
             * chain on every alnreg (a->c) and walks a->c->seeds to compute
             * a->seedcov. Every one of those reads happens above, inside that
             * function; nothing downstream of this point touches a->c. The chain it
             * points at has just been freed, and its seeds lived in this thread's
             * seed_scratch window -- which the very next work item on this thread
             * will overwrite. Clear the pointer so a future reader gets a null
             * dereference instead of silently-recycled seeds. The seedcov walk itself
             * runs only when mem_want_seedcov(opt) holds (the legacy MAPQ model,
             * -Q 0 or negative). Cleared in the same pass that drops the empty
             * (identical, purged) alnregs. `c` shares its bytes with secondary and
             * secondary_all (see mem_alnreg_t), so clearing it also returns those
             * to the 0 calloc gave them; nothing has read them yet. */
            mem_alnreg_t *ea = regs[l].a;
            const int en = (int) regs[l].n;
            int em = 0;
            for (int i2 = 0; i2 < en; ++i2) { // exclude identical hits
                ea[i2].c = NULL;
                if (ea[i2].qe > ea[i2].qb) {
                    if (em != i2) ea[em++] = ea[i2];
                    else ++em;
                }
            }
            regs[l].n = em;
        }
        uint8_t      *dd_query = (uint8_t*) seq_[l].seq;
        const int8_t *dd_mat   = opt->mat;
        if (opt->meth_mode && seq_[l].meth_orig_seq != NULL) {
            int l_query = seq_[l].l_seq;
            if (l_query > dd_qbuf_cap) {
                dd_qbuf_cap = l_query;
                dd_qbuf = (uint8_t *) realloc(dd_qbuf, (size_t) dd_qbuf_cap);
                xassert(dd_qbuf != NULL, "out of memory: dd_qbuf");
            }
            const char *os = seq_[l].meth_orig_seq;
            if (l_query > 0) nst_nt4_decode4_copy(dd_qbuf, (const unsigned char *) os, (size_t) l_query);
            dd_query = dd_qbuf;
            /* per-read STRAND-ADJUSTED hypothesis (see meth_strand_hyp); take the
             * first alnreg's (dedup-patch shares one matrix across the read). */
            int hyp = (regs[l].n > 0) ? regs[l].a[0].meth_strand_hyp : -1;
            int m_unused;   /* mem_patch_reg reads it back from the matrix (meth_mat_m) */
            dd_mat = meth_model_mat(opt, hyp, &m_unused);
        }
        regs[l].n = mem_sort_dedup_patch(opt, aln_bns,
                                         aln_pac,
                                         dd_query,
                                         regs[l].n, regs[l].a, dd_mat);
        /* --extend-csub: the SAM stage charges the dropped chains to these regions. */
        mem_dropped_v *dropped = &chain_ar[l].dropped;
        regs[l].capped = mem_capped_list(opt, aln_bns, aln_pac, seq_[l].l_seq, dd_query, &regs[l], dropped);
        kv_destroy(*dropped);
        kv_init(*dropped);
        /* SAM-A18: stamp is_alt in this same pass. Each read's regions are now
         * final (dedup done) and is_alt is not read by any later read's dedup,
         * so folding the former separate full pass in here is byte-identical. */
        for (i = 0; i < regs[l].n; ++i)
        {
            mem_alnreg_t *p = &regs[l].a[i];
            if (p->rid >= 0 && aln_bns->anns[p->rid].is_alt)
                p->is_alt = 1;
        }
        /* The seed prune's ALT realign reads its trigger here: the regions are
         * final, and still on the contigs they aligned to (the --alt-project
         * lift and drop below move or remove the ALT ones). */
        if (meth_alt_live)
            meth_alt_live[l] = (uint8_t) mem_meth_alt_live(opt, opt->meth_prune_alt, &regs[l]);
        if (opt->alt_lift && meth_mapq_conversion_blind(opt)) {
            xassert(alt_src != NULL, "projection/blind requires ALT source slots");
            mem_meth_project_capture(&regs[l], &alt_src[l]);
        }
        /* --alt-project: lift ALT regions onto the primary assembly now, before
         * primary marking and pairing (and before the shrink below, since the
         * lift can drop regions). Off by default (alt_lift == NULL). */
        if (opt->alt_lift)
            regs[l].n = mem_alt_project(opt, aln_bns, regs[l].n, regs[l].a, seq_[l].name, seq_[l].id,
                                        MEM_ALT_PASS_REAL,
                                        meth_realign ? MEM_ALT_TRACE_REALIGN : MEM_ALT_TRACE_INITIAL);
        /* --alt-project primary: nothing downstream (primary marking, pestat,
         * rescue, pairing, XA/SA, the writers) may see a region still on an ALT
         * contig, so drop them here, keeping the best aside for OA:Z in the
         * side array (alt_oa is NULL in every other mode). */
        if (opt->alt_project_primary) {
            xassert(alt_oa != NULL, "--alt-project primary: no OA:Z side array");
            regs[l].n = mem_alt_drop_unlifted(opt, (int) regs[l].n, regs[l].a, &alt_oa[l]);
        }
        /* Paired-end: give back the slack in this read's regions now that dedup
         * has settled their count. av->a was sized to the total seeds of the
         * read's chains, and the regions are held until the batch's SAM pass
         * (pestat needs the whole batch), so the unused tail would stay
         * allocated for the whole batch. Single-end reads are emitted and freed
         * in the same pass (worker_bwt_aln_sam_se), so they skip this copy.
         * Capacity-only: [0, n) is unchanged, and the SAM stage's rescue
         * kv_push grows the array again when n == m. */
        if ((opt->flag & MEM_F_PE) && regs[l].n < regs[l].m) {
            mem_alnreg_t *t = NULL;
            if (regs[l].n > 0) {
                t = (mem_alnreg_t *) malloc(regs[l].n * sizeof(mem_alnreg_t));
                xassert(t != NULL, "out of memory: regs shrink");
                memcpy(t, regs[l].a, regs[l].n * sizeof(mem_alnreg_t));
            }
            free(regs[l].a); regs[l].a = t; regs[l].m = regs[l].n;
        }
    }
    free(dd_qbuf);  /* NULL outside --meth; free() is NULL-safe */

    return 1;
}

/* Blocks of BATCH_SIZE reads per align work item (XBATCH_EXT_DEFAULT) and per
 * paired-end SAM work item (XBATCH_SAM_DEFAULT), see macro.h. BWA3_XBATCH_EXT /
 * BWA3_XBATCH_SAM override the defaults for A/B runs; a value outside
 * 1..XBATCH_MAX is an error when the caller reads that knob, not a silent clamp. */
static int mem_xbatch_env(const char *name, int dflt)
{
    const char *e = getenv(name);
    bool bad = false;
    /* strict (rescue_env.h): a digit first, the whole string, in range */
    const long long v = bwa3_env_int_strict(e, 1, XBATCH_MAX, dflt, &bad);
    if (bad)
        err_fatal_quick(__func__, "%s must be an integer in 1..%d, got '%s'", name, XBATCH_MAX, e);
    return (int) v;
}

static bool mem_host_is_zen3(void)
{
    static const bool zen3 = [] {
        int is_amd = 0;
        uint32_t family = 0, model = 0;
        bwa3_host_cpu_identity(&is_amd, &family, &model);
        return bwa3_cpu_is_zen3(is_amd, family, model) != 0;
    }();
    return zen3;
}

/* The build's XBATCH_EXT_DEFAULT, except one block per item on AMD Zen 3
 * unless the reads are paired-end and the reference is small (l_pac below
 * XBATCH_EXT_ZEN3_PE_MAX_LPAC), see macro.h. */
static int mem_xbatch_ext_host_default(int is_pe, int64_t l_pac, int is_meth)
{
#if defined(__aarch64__) && defined(__linux__)
    if (mem_xbatch_arm_smallref(is_pe, l_pac, is_meth)) return XBATCH_ARM_SMALLREF_EXT;
#else
    (void) is_meth;
#endif
    if (XBATCH_EXT_DEFAULT > 1 && mem_host_is_zen3() && mem_xbatch_zen3_one_block(is_pe, l_pac)) return 1;
    return XBATCH_EXT_DEFAULT;
}

int mem_xbatch_zen3_one_block(int is_pe, int64_t l_pac) { return !(is_pe && l_pac > 0 && l_pac < XBATCH_EXT_ZEN3_PE_MAX_LPAC); }

int mem_xbatch_arm_smallref(int is_pe, int64_t l_pac, int is_meth)
{
    return is_pe && !is_meth && l_pac > 0 && l_pac < XBATCH_ARM_SMALLREF_MAX_LPAC;
}

int mem_xbatch_ext(int is_pe, int64_t l_pac, int is_meth)
{
    static const int env = mem_xbatch_env("BWA3_XBATCH_EXT", 0);
    return env > 0 ? env : mem_xbatch_ext_host_default(is_pe, l_pac, is_meth);
}

/* Blocks of BATCH_SIZE reads per paired-end SAM work item without the override:
 * XBATCH_SAM_DEFAULT, except XBATCH_ARM_SMALLREF_SAM on aarch64 Linux for paired-end
 * reads against a small reference outside --meth (see XBATCH_ARM_SMALLREF_MAX_LPAC in
 * macro.h). Reads no environment, so a run that never has a paired-end SAM pass of its
 * own (single-end, or a paired-end cohort whose SAM the align pass emits) is not stopped
 * by a malformed BWA3_XBATCH_SAM. */
int mem_xbatch_sam_default(int is_pe, int64_t l_pac, int is_meth)
{
#if defined(__aarch64__) && defined(__linux__)
    if (mem_xbatch_arm_smallref(is_pe, l_pac, is_meth)) return XBATCH_ARM_SMALLREF_SAM;
#else
    (void) is_pe; (void) l_pac; (void) is_meth;
#endif
    return XBATCH_SAM_DEFAULT;
}

/* Resolve a paired-end SAM pass's cached worker default, with the environment
 * taking precedence. Only callers that need a separate SAM pass may parse it. */
int mem_xbatch_sam_resolve(int default_blocks)
{
    static const int env = mem_xbatch_env("BWA3_XBATCH_SAM", 0);
    return env > 0 ? env : default_blocks > 0 ? default_blocks : mem_xbatch_sam_default(1, 0, 0);
}

static inline int worker_xbatch_ext(const worker_t *w)
{
    return w->xbatch_ext > 0 ? w->xbatch_ext : 1;
}

/* Thread tid's chain window: one entry per read slot of an align item. */
static inline mem_chain_v *worker_chain_window(const worker_t *w, int tid)
{
    return w->chain_scratch + (size_t) tid * BATCH_SIZE * worker_xbatch_ext(w);
}

/* Thread tid's seed window for block `blk` of an align item. */
static inline mem_seed_t *worker_seed_window(const worker_t *w, int tid, int blk)
{
    return w->seed_scratch
         + ((size_t) tid * worker_xbatch_ext(w) + blk) * BATCH_SIZE * AVG_SEEDS_PER_READ;
}

static void worker_aln(void *data, int seq_id, int batch_size, int tid, uint8_t *meth_alt_live)
{
    worker_t *w = (worker_t*) data;

    printf_(VER, "11. Calling mem_kernel2_core..\n");
    /* D3 (--meth): pass the ORIGINAL .0123 ref_string and original bns/pac so
     * extension/dedup fetch original bases for the (now original-coord) seeds.
     * mem_aln_* return the seed/normal handles outside --meth (no-op there). */
    mem_kernel2_core(w->fmi, w->opt,
                     w->seqs + seq_id,
                     w->regs + seq_id,
                     batch_size,
                     /* This thread's chain window -- the SAME one
                      * worker_bwt_aln just filled for these reads (one
                      * extension round of its work item). Per-tid, not
                      * per-seq_id; see worker_alloc. */
                     worker_chain_window(w, tid),
                     &w->mmc,
                     mem_aln_ref_string(w),
                     tid,
                     w->meth_orig_bns, w->meth_orig_pac,
                     w->alt_oa ? w->alt_oa + seq_id : NULL,
                     w->alt_src ? w->alt_src + seq_id : NULL,
                     meth_alt_live);
    printf_(VER, "11. Done mem_kernel2_core....\n");

}

/* Whether this run realigns, without the --meth seed prune, the reads the prune
 * leaves with a live ALT region: --meth with a prune in effect, on an index
 * whose .alt lists a contig (the meth_prune_alt snapshot, so also under -j),
 * unless BWAMEM3_METH_PRUNE_ALT_REALIGN is off or 0. */
static inline bool worker_meth_alt_realign_on(const worker_t *w)
{
    /* main_mem and pestat set meth_prune_alt only under --meth with an original bns. */
    int T, L, U, Kb;
    return w->opt->meth_prune_alt != NULL
        && meth_seed_prune_mode(w->opt, &T, &L, &U, &Kb) != MEM_METH_PRUNE_OFF
        && meth_prune_alt_realign_env_on();
}

static void mem_meth_project_replace(mem_alnreg_v *snapshot);

/* The seed prune's ALT realign for one extension round, reads [seq_id, seq_id + n)
 * of which alt_live[0, n) marks those mem_kernel2_core left with a live ALT
 * region. Each marked read, and under paired-end its mate (the round starts on
 * a pair, so the mate is the sibling index; a trailing read without one, in an
 * odd paired-end input, goes alone, as mem_kernel1_core treats it), is seeded
 * and chained again with the prune off and extended, in order and at most
 * BATCH_SIZE at a time, and its regions and --alt-project side slots replace
 * the pruned ones. Mates go together because seeding caps a read's chains
 * against its mate's (--extend-mate-concordant) and the pair is then scored as
 * one.
 *
 * A realigned read's result is the one --meth-seed-prune=off computes for it:
 * seeding, chaining and extension depend on no read but the mate, and the mate
 * is realigned with it. The round's own kernel2 call has freed its chains, so
 * this thread's chain window and first seed window are free to reuse. The reads
 * are passed as struct copies (as worker_bwt_memo does): their bases are already
 * 2-bit, which the in-place conversion in mem_kernel1_core leaves as they are.
 *
 * Under --dedup-reads a duplicate pair has no regions yet, so it is never
 * marked: its representative is realigned here and worker_copy_regs then copies
 * the result, as for any other pair. */
static void worker_meth_alt_realign(worker_t *w, int seq_id, int n, int tid, const uint8_t *alt_live)
{
    static thread_local std::vector<int> picked;
    static thread_local std::vector<bseq1_t> reads;
    static thread_local std::vector<mem_alnreg_v> regs;
    static thread_local std::vector<mem_alnreg_t> oa;
    static thread_local std::vector<mem_alnreg_v> src;
    const bool pe = (w->opt->flag & MEM_F_PE) != 0;
    xassert(!pe || (seq_id & 1) == 0, "ALT realign: a paired-end round starts mid-pair");
    uint64_t n_fired = 0;
    picked.clear();
    for (int l = 0; l < n; ++l) {
        n_fired += alt_live[l];
        if (alt_live[l] || (pe && (l ^ 1) < n && alt_live[l ^ 1])) picked.push_back(l);
    }
    if (picked.empty()) return;
    if (meth_prune_stats_on()) {
        g_meth_prune_alt_fired.fetch_add(n_fired, std::memory_order_relaxed);
        g_meth_prune_alt_realigned.fetch_add((uint64_t) picked.size(), std::memory_order_relaxed);
        if (picked.size() > (size_t) BATCH_SIZE)
            g_meth_prune_alt_split.fetch_add(1, std::memory_order_relaxed);
    }
    mem_chain_v *cw = worker_chain_window(w, tid);
    for (size_t off = 0; off < picked.size(); off += BATCH_SIZE) {
        const int m = (int) std::min<size_t>(BATCH_SIZE, picked.size() - off);
        reads.resize(m);
        regs.assign(m, mem_alnreg_v{});
        oa.assign(m, mem_alnreg_t{});
        src.assign(m, mem_alnreg_v{});
        for (int j = 0; j < m; ++j) reads[j] = w->seqs[seq_id + picked[off + j]];
        mem_kernel1_core(w->fmi, w->opt, reads.data(), m, cw, worker_seed_window(w, tid, 0),
                         w->seed_scratch_size, &w->mmc, tid, w->meth_orig_bns, w->meth_orig_pac,
                         /* meth_no_prune */ 1);
        mem_kernel2_core(w->fmi, w->opt, reads.data(), regs.data(), m, cw, &w->mmc,
                         mem_aln_ref_string(w), tid, w->meth_orig_bns, w->meth_orig_pac,
                         w->alt_oa ? oa.data() : NULL, w->alt_src ? src.data() : NULL,
                         /* meth_alt_live */ NULL, /* meth_realign */ 1);
        for (int j = 0; j < m; ++j) {
            const int g = seq_id + picked[off + j];
            mem_alnreg_v_free(&w->regs[g]);
            w->regs[g] = regs[j];
            if (w->alt_oa) w->alt_oa[g] = oa[j];
            if (w->alt_src) {
                mem_meth_project_replace(&w->alt_src[g]);
                w->alt_src[g] = src[j];
            }
        }
    }
}


/* [dedup-reads] Phase 2 seed/chain stage for a work item when the memo is armed:
 * run kernel1 on the REP pairs only, then scatter each REP's chains back to its
 * original slot and leave DUP slots empty. Kernel2 (worker_aln) then runs
 * UNMODIFIED over the original view -- a DUP's empty chains yield empty regs,
 * which read_memo_copy_regs later overwrites with the REP's. The work item
 * [seq_id, seq_id+batch_size) is pair-aligned (kt_for items start and end on
 * even reads, see kt_item_layout), so whole pairs move as a unit and
 * kernel1's l^1 mate-concordant cap still pairs mates correctly. */
static void worker_bwt_memo(worker_t *w, int seq_id, int batch_size, int tid,
                            mem_chain_v *cw, mem_seed_t *seed_win)
{
    const read_memo_state *memo = w->memo;
    bseq1_t     *seqs = w->seqs + seq_id;

    /* D1: kernel1 converts bases ASCII->2-bit in place, but DUP reads skip
     * kernel1 -- so convert the DUP reads here, so worker_sam sees 2-bit bases
     * for them too. Leave the REPs to kernel1: converting each read exactly once
     * keeps REP bases equal to off's by construction (see
     * read_memo_convert_non_reps). */
    read_memo_convert_non_reps(memo, seqs, seq_id, batch_size);

    /* Compact REP pairs into a dense view (struct copies; seq/name/qual pointers
     * shared). REPs preserve their relative order, so the j-th REP read maps to
     * the j-th compacted slot. */
    static thread_local bseq1_t compact[BATCH_SIZE];
    int n_rep = 0;
    for (int l = 0; l < batch_size; ++l)
        if (memo->role[(seq_id + l) >> 1] == READ_MEMO_ROLE_REP)
            compact[n_rep++] = seqs[l];

    if (n_rep > 0)
        mem_kernel1_core(w->fmi, w->opt, compact, n_rep, cw,
                         seed_win,
                         w->seed_scratch_size, &(w->mmc), tid,
                         w->meth_orig_bns, w->meth_orig_pac);

    /* Scatter cw[0..n_rep) back to the original slots. The j-th REP read sits at
     * original index R[j] >= j, so a single descending pull (original slot l,
     * compact cursor j) moves each REP's chains to its slot and empties every DUP
     * slot, touching each slot exactly once with no aliasing / no double-free.
     * mem_chain_seeds stamped each chain's seqid = its COMPACT index; kernel2
     * asserts c->seqid == l and routes extension results to regs[seqid], so
     * re-stamp seqid to the original slot after moving. */
    int j = n_rep - 1;
    for (int l = batch_size - 1; l >= 0; --l) {
        if (memo->role[(seq_id + l) >> 1] == READ_MEMO_ROLE_REP) {
            if (l != j) cw[l] = cw[j];
            for (size_t k = 0; k < cw[l].n; ++k) cw[l].a[k].seqid = l;
            --j;
        } else {
            kv_init(cw[l]);
            kv_init(cw[l].dropped);   /* not the moved REP's list, which one read must own */
        }
    }
    xassert(j == -1, "read_memo: REP scatter cursor mismatch");
}

/* Seed and chain one block of at most BATCH_SIZE reads into the chain window
 * cw (one entry per read of the block) and the seed window seed_win. */
static void worker_bwt_block(worker_t *w, int seq_id, int batch_size, int tid,
                             mem_chain_v *cw, mem_seed_t *seed_win)
{
    /* Armed: compact to REP-only. VERIFY suppresses the compaction so DUP pairs
     * align normally and worker_copy_regs can compare instead of copy. */
    if (w->memo && !read_memo_verify()) { worker_bwt_memo(w, seq_id, batch_size, tid, cw, seed_win); return; }
    printf_(VER, "4. Calling mem_kernel1_core..%d %d\n", seq_id, tid);

    /* One fixed-size window per thread. The old code additionally granted the
     * final (ragged) work item the whole unused remainder of a global,
     * nreads-sized arena via `(w->nreads - seq_id) * AVG_SEEDS_PER_READ` --
     * which, because nreads is a deliberate over-estimate of the read count
     * (chunk_bases / NREADS_ESTIMATE_AVG_BASES + 10), handed that item millions
     * of extra seed slots. With per-thread windows there is no remainder to
     * grant, so that adjustment is gone.
     *
     * Dropping it only moves where a chain's seeds are allocated: on overflow
     * chain_pool_drain (chain_seed_pool.h) gives the chain a heap array and
     * marks it with m == SEEDS_PER_CHAIN + 1. That flag is output-dead -- it is
     * read only by the `m > SEEDS_PER_CHAIN` free sites -- so a chain's
     * contents, and therefore every alignment, are unchanged. */
    int seedBufSz = w->seed_scratch_size;

    mem_kernel1_core(w->fmi, w->opt,
                     w->seqs + seq_id,
                     batch_size,
                     cw,
                     seed_win,
                     seedBufSz,
                     &(w->mmc),
                     tid,
                     /* D3 (--meth) remap target; NULL outside --meth */
                     w->meth_orig_bns, w->meth_orig_pac);
    printf_(VER, "4. Done mem_kernel1_core....\n");
}

/* Seeds a round may hold before it closes (EXT_ROUND_SEEDS_DEFAULT in macro.h;
 * BWA3_EXT_ROUND_SEEDS overrides it for A/B runs). 0: the whole item is one
 * round. A value that is not a non-negative integer is an error. */
static int64_t mem_ext_round_seeds(void)
{
    static const int64_t v = [] {
        const char *e = getenv("BWA3_EXT_ROUND_SEEDS");
        bool bad = false;
        /* strict (rescue_env.h): a digit first (no sign or whitespace), the whole string, no
         * overflow; unset or empty takes the default */
        const long long x = bwa3_env_int_strict(e, 0, LLONG_MAX, EXT_ROUND_SEEDS_DEFAULT, &bad);
        if (bad)
            err_fatal_quick(__func__, "BWA3_EXT_ROUND_SEEDS must be a non-negative integer, got '%s'", e);
        return (int64_t) x;
    }();
    return v;
}

/* Kernel, called by threads: seed, chain and extend one align work item.
 *
 * The item is seeded and chained block by block: each block of BATCH_SIZE reads
 * runs mem_kernel1_core on its own, with its own seed window, exactly as a
 * BATCH_SIZE item would, so the seeding stage's batch (and the buffers sized
 * from it) does not grow with the item.
 *
 * The extension runs in rounds of consecutive whole blocks. A round closes at a
 * block boundary once its chains hold mem_ext_round_seeds() seeds (0: never),
 * and at the end of the item, and mem_kernel2_core then extends the round's
 * reads together. The extension's in-flight memory grows with the seeds it
 * holds (one region slot and up to two banded-SW jobs per seed), so the seed
 * count bounds it: blocks with few seeds are pooled, which fills the kernel
 * calls, and blocks with many are extended nearly on their own. Seeding and
 * extending the same reads back to back also keeps them hot in this thread's
 * cache (no barrier or DRAM round-trip of the chains between two passes).
 *
 * A round's chains and seeds live in this thread's chain window and seed
 * windows, from their start: kernel2 frees every chain of a round before it
 * returns, so the next round reuses them. A block's chains are stamped with
 * their read's index in the block; kernel2 expects the index in the round, so
 * the blocks after a round's first are re-stamped.
 *
 * Byte-identical: chaining is per read, the chains and seeds are the same
 * whichever window holds them, and every read's extension is independent of
 * which reads share its round.
 *
 * Under --meth with a seed prune on an index with a .alt, each round is followed
 * by the prune's ALT realign (worker_meth_alt_realign). */
static void worker_bwt_aln(void *data, int seq_id, int batch_size, int tid)
{
    worker_t *w = (worker_t*) data;
    static thread_local std::vector<uint8_t> alt_live;
    const bool alt_realign = worker_meth_alt_realign_on(w);
    xassert(batch_size <= BATCH_SIZE * worker_xbatch_ext(w),
            "align item exceeds the per-thread chain window (BATCH_SIZE * xbatch_ext)");
    const int64_t budget = mem_ext_round_seeds();
    mem_chain_v *cw = worker_chain_window(w, tid);
    int rstart = 0;      /* first read of the open round, as an offset in the item */
    int rblk = 0;        /* first block of the open round */
    int rounds = 0;
    int64_t seeds = 0;   /* seeds in the open round's chains */
    for (int off = 0, blk = 0; off < batch_size; off += BATCH_SIZE, ++blk) {
        const int n = batch_size - off < BATCH_SIZE ? batch_size - off : BATCH_SIZE;
        const int roff = off - rstart;
        worker_bwt_block(w, seq_id + off, n, tid, cw + roff, worker_seed_window(w, tid, blk - rblk));
        for (int l = roff; l < roff + n; ++l)
            for (size_t k = 0; k < cw[l].n; ++k) {
                cw[l].a[k].seqid += roff;
                seeds += cw[l].a[k].n;
            }
        if (off + n < batch_size && (budget == 0 || seeds < budget)) continue;
        const int rn = off + n - rstart;
        if (alt_realign) alt_live.assign(rn, 0);
        worker_aln(w, seq_id + rstart, rn, tid, alt_realign ? alt_live.data() : NULL);
        if (alt_realign) worker_meth_alt_realign(w, seq_id + rstart, rn, tid, alt_live.data());
        rstart = off + n;
        rblk = blk + 1;
        seeds = 0;
        ++rounds;
    }
    /* Opt-in observation for test/regression/xbatch_identity.sh, which must see
     * multi-block items and their rounds to know the pooled path ran (output
     * cannot tell). */
    static const bool xb_stats = [] {
        const char *e = getenv("BWA3_XBATCH_STATS");
        return e && strcmp(e, "1") == 0;
    }();
    if (xb_stats && batch_size > BATCH_SIZE)
        fprintf(stderr, "[xbatch] align item of %d reads in %d blocks, %d rounds\n",
                batch_size, (batch_size + BATCH_SIZE - 1) / BATCH_SIZE, rounds);
}

int64_t sort_classify(mem_cache *mmc, int64_t pcnt, int tid)
{

    SeqPair *seqPairArray = mmc->seqPairArrayLeft128[tid];
    // SeqPair *seqPairArrayAux = mmc->seqPairArrayAux[tid];
    SeqPair *seqPairArrayAux = mmc->seqPairArrayRight128[tid];

    int64_t pos8 = 0, pos16 = 0;
    for (int i=0; i<pcnt; i++)
    {
        SeqPair *s = seqPairArray + i;
        int xtra = s->h0;
        int size = (xtra & KSW_XBYTE)? 1 : 2;
        if (size == 1) // 8
        {
            if (pos8 != i) seqPairArray[pos8] = seqPairArray[i];   // in place until the first 16-bit pair
            pos8++;
        } else { // 16
            seqPairArrayAux[pos16++] = seqPairArray[i];
        }
    }
    assert(pos8 + pos16 == pcnt);

    for (int i=pos8; i<pcnt; i++) {
        seqPairArray[i] = seqPairArrayAux[i-pos8];
    }

    return pos8;
}

/* [dedup-reads] Phase 2: deep-copy one read's regs from its representative.
 * mem_alnreg_t is POD (its only pointer, ->c, is dangling-by-design and NULL'd
 * at kernel2 exit), so a plain memcpy is a valid deep copy. Capacity m := n is fine -- the SAM stage's
 * rescue kv_push appends realloc on n == m. Ownership matches worker_sam's
 * mem_alnreg_v_free(&w->regs[i]): each DUP owns independent allocations. */
static inline void read_memo_copy_regs(mem_alnreg_v *dst, const mem_alnreg_v *src)
{
    mem_alnreg_v_free(dst);
    const int n = (int) src->n;
    if (n > 0) {
        dst->a = (mem_alnreg_t *) malloc((size_t) n * sizeof(mem_alnreg_t));
        xassert(dst->a != NULL, "read_memo: out of memory copying regs");
        memcpy(dst->a, src->a, (size_t) n * sizeof(mem_alnreg_t));
    } else {
        dst->a = NULL;
    }
    dst->n = dst->m = (size_t) n;
    /* --extend-csub side channel: the dropped-chain list rides the vector, not
     * the regions, so it must be copied too or a DUP loses its csub seed and
     * --dedup-reads on/off stop being byte-identical under --extend-csub. */
    dst->capped = mem_capped_copy(src->capped);
}

/* [dedup-reads] VERIFY (BWAMEM3_DEDUP_READS_VERIFY): the first mem_alnreg_t field
 * that differs between a duplicate's own regs and its representative's, or NULL
 * if identical. Excludes ->c (dangling, NULL'd at kernel2 exit) and
 * ->dedup_re_rank (perf-only sort scratch);
 * everything else is the position-invariant payload the memo copies. */
static const char *read_memo_alnreg_field_diff(const mem_alnreg_t *a, const mem_alnreg_t *b)
{
#define RM_D(f) do { if ((a)->f != (b)->f) return #f; } while (0)
    RM_D(rb); RM_D(re); RM_D(qb); RM_D(qe); RM_D(rid);
    RM_D(score); RM_D(truesc); RM_D(sub); RM_D(alt_sc); RM_D(csub); RM_D(sub_n);
    RM_D(w); RM_D(seedcov); RM_D(secondary); RM_D(secondary_all);
    if (a->alt_bw) { RM_D(alt_source_rid); }
    else { RM_D(seedlen0); }
    RM_D(chain_n_hits); RM_D(frac_rep);
    RM_D(meth_hypothesis); RM_D(meth_strand_hyp);
#undef RM_D
    if (a->n_comp != b->n_comp) return "n_comp";
    if (a->is_alt != b->is_alt) return "is_alt";
    if (a->alt_bw != b->alt_bw) return "alt_bw";
    return NULL;
}

/* [dedup-reads] VERIFY: assert a duplicate read's independently-computed regs
 * equal its representative's (the position-invariance claim, on real data). */
static void read_memo_verify_regs(const mem_alnreg_v *dup, const mem_alnreg_v *rep, int read_idx)
{
    if (dup->n != rep->n)
        err_fatal_quick(__func__, "dedup-reads VERIFY: read %d has n=%zu but its representative has n=%zu",
                        read_idx, dup->n, rep->n);
    if ((dup->capped != NULL) != (rep->capped != NULL))
        err_fatal_quick(__func__, "dedup-reads VERIFY: read %d has %s dropped chains but its representative has %s",
                        read_idx, dup->capped ? "some" : "no", rep->capped ? "some" : "none");
    for (const mem_capped_t *d = dup->capped, *r = rep->capped; d != NULL; ++d, ++r) {
        if (d->w != r->w || d->qb != r->qb || d->qe != r->qe)
            err_fatal_quick(__func__, "dedup-reads VERIFY: read %d dropped chain w=%d [%d,%d) but its representative has w=%d [%d,%d)",
                            read_idx, d->w, d->qb, d->qe, r->w, r->qb, r->qe);
        if (d->w == 0) break;
    }
    for (size_t i = 0; i < dup->n; ++i) {
        const char *f = read_memo_alnreg_field_diff(&dup->a[i], &rep->a[i]);
        if (f)
            err_fatal_quick(__func__, "dedup-reads VERIFY: read %d alnreg %zu field '%s' diverges from its representative",
                            read_idx, i, f);
    }
}

/* [dedup-reads] VERIFY of the --alt-project primary OA:Z candidates (the
 * w->alt_oa side array): a DUP's must equal its representative's. */
static void read_memo_verify_oa(const mem_alnreg_t *dup, const mem_alnreg_t *rep, int read_idx)
{
    if ((dup->rid >= 0) != (rep->rid >= 0))
        err_fatal_quick(__func__, "dedup-reads VERIFY: read %d has %s OA:Z candidate but its representative has %s",
                        read_idx, dup->rid >= 0 ? "an" : "no", rep->rid >= 0 ? "one" : "none");
    if (dup->rid >= 0) {
        const char *f = read_memo_alnreg_field_diff(dup, rep);
        if (f)
            err_fatal_quick(__func__, "dedup-reads VERIFY: read %d OA region field '%s' diverges from its representative",
                            read_idx, f);
    }
}

/* [dedup-reads] CHECK_BASES: assert a duplicate read's 2-bit bases equal its
 * representative's. They were byte-identical ASCII (the pre-pass byte-verifies
 * every group), so a difference means the armed seed stage converted one of
 * them a different number of times. */
static void read_memo_check_read_bases(const bseq1_t *dup, const bseq1_t *rep, int read_idx)
{
    if (dup->l_seq != rep->l_seq)
        err_fatal_quick(__func__, "dedup-reads CHECK_BASES: read %d has length %d but its representative has %d",
                        read_idx, dup->l_seq, rep->l_seq);
    for (int i = 0; i < dup->l_seq; ++i) {
        if (dup->seq[i] != rep->seq[i])
            err_fatal_quick(__func__, "dedup-reads CHECK_BASES: read %d base %d is %d but its representative's is %d",
                            read_idx, i, (int)(unsigned char) dup->seq[i], (int)(unsigned char) rep->seq[i]);
    }
}

/* [dedup-reads] Phase 2 copy pass: for each DUP pair in this work item, replicate
 * its representative pair's post-extension regs (both mates). Runs as its own
 * kt_for after worker_bwt_aln (all REP regs are final) and strictly before either
 * mem_pestat site, so pairing/MAPQ see the same regs the DUP would have computed.
 * Each DUP read is written by exactly one work item and a REP is never a DUP, so
 * there are no write/write or read/write conflicts across threads.
 *
 * Under VERIFY the DUP pairs were aligned normally (worker_bwt did not compact),
 * so instead of copying we compare each DUP's own regs to the REP's. */
static void worker_copy_regs(void *data, int seq_id, int batch_size, int tid)
{
    worker_t *w = (worker_t*) data;
    const read_memo_state *memo = w->memo;
    const int verify = read_memo_verify();
    const int check_bases = read_memo_check_bases();
    uint64_t verified = 0;
    for (int l = 0; l < batch_size; l += 2) {
        const int gr = seq_id + l;                 /* global read index (pair R1) */
        if (memo->role[gr >> 1] != READ_MEMO_ROLE_DUP) continue;
        const int rep_r1 = (int) memo->rep_pair[gr >> 1] << 1;
        if (check_bases) {
            read_memo_check_read_bases(&w->seqs[gr],     &w->seqs[rep_r1],     gr);
            read_memo_check_read_bases(&w->seqs[gr + 1], &w->seqs[rep_r1 + 1], gr + 1);
        }
        if (verify) {
            ++verified;
            read_memo_verify_regs(&w->regs[gr],     &w->regs[rep_r1],     gr);
            read_memo_verify_regs(&w->regs[gr + 1], &w->regs[rep_r1 + 1], gr + 1);
            if (w->alt_oa) {
                read_memo_verify_oa(&w->alt_oa[gr],     &w->alt_oa[rep_r1],     gr);
                read_memo_verify_oa(&w->alt_oa[gr + 1], &w->alt_oa[rep_r1 + 1], gr + 1);
            }
        } else {
            read_memo_copy_regs(&w->regs[gr],     &w->regs[rep_r1]);
            read_memo_copy_regs(&w->regs[gr + 1], &w->regs[rep_r1 + 1]);
            /* --alt-project primary: the OA:Z candidates ride along. */
            if (w->alt_oa) {
                w->alt_oa[gr]     = w->alt_oa[rep_r1];
                w->alt_oa[gr + 1] = w->alt_oa[rep_r1 + 1];
            }
        }
    }
    if (verified) read_memo_note_verified(verified);
    (void) tid;
}

/* Prefetch the first pac[] cache line of the CIGAR-emission reference window
 * (bwa_gen_cigar3 -> bns_get_seq_into) for an alignment beginning at `rb`. That
 * fetch is a random ~DRAM-latency load; a hint issued ahead of it hides the miss.
 * The window-start byte mirrors bns_get_seq_into's strand split: forward
 * (rb < l_pac) touches pac[rb>>2]; reverse touches pac[((2*l_pac-1-rb)>>2)].
 * A short forward window's first SIMD loads may start up to 4 bytes below
 * that byte, so they can also touch the line below, which this hint does not
 * cover.
 * locality=0 (streaming/NTA): bns_get_seq_into reads the window once and never
 * revisits it, so per simd_compat.h's locality convention this must not evict
 * L1-resident data (L1-keep, locality 3, is reserved there for genuine reuse
 * like the FM-index walk). The `rb < 0` skip is defense-in-depth for the emit-loop
 * look-ahead callers, which pass a raw a[0].rb that mem_reg2aln itself would
 * reject; mem_reg2aln only reaches here after its own rb>=0 check. A prefetch is
 * a pure hint -> byte-identical whatever region is ultimately emitted. */
static inline void mem_prefetch_cigar_ref(const bntseq_t *bns, const uint8_t *pac, int64_t rb)
{
    if (rb < 0) return;
    int64_t l_pac = bns->l_pac;
    int64_t pf = (rb < l_pac) ? (rb >> 2) : (((l_pac << 1) - 1 - rb) >> 2);
    __builtin_prefetch(&pac[pf], 0, 0);
}

/* Rescue rounds: a paired-end SAM item of several BATCH_SIZE blocks (mem_xbatch_sam_resolve)
 * runs its mate rescue in rounds, each a run of consecutive pairs whose rescue
 * jobs share one batched kswv run. A round closes at a block boundary once it
 * holds at least BWA3_RESCUE_ROUND_JOBS jobs (RESCUE_ROUND_JOBS_DEFAULT), or at
 * the end of the item. So blocks are merged only while they are underfilled:
 * reads that give a block few rescue jobs (real short reads whose mates mostly
 * pair without rescue) get fuller kernel calls, and reads that already give a
 * block many keep one block per round, and the rescue memory of one block. 0
 * merges every block of the item. Output does not depend on the rounds: every
 * pair's rescue and emit are independent of which pairs share its round, as
 * for kt_for items. */
static int64_t mem_rescue_round_jobs(void)
{
    static_assert(RESCUE_ROUND_JOBS_DEFAULT == 256, "keep the rescue_env.h knob list default in step");
    static const int64_t v = rescue_env_int("BWA3_RESCUE_ROUND_JOBS", 256);
    return v;
}

/* Opt-in counters (BWA3_RESCUE_ROUND_STATS=1), printed at exit. */
static std::atomic<int64_t> g_rr_rounds{0}, g_rr_pairs{0}, g_rr_jobs{0}, g_rr_bytes{0}, g_rr_max_bytes{0};
static bool mem_rescue_round_stats(void)
{
    static const bool on = [] {
        if (!rescue_env_opt_in("BWA3_RESCUE_ROUND_STATS")) return false;
        atexit([] {
            const int64_t r = g_rr_rounds.load();
            fprintf(stderr, "[rescue-rounds] rounds=%lld pairs=%lld jobs=%lld ref_bytes=%lld "
                    "jobs/round=%.1f bytes/round=%.0f max_bytes=%lld\n",
                    (long long) r, (long long) g_rr_pairs.load(), (long long) g_rr_jobs.load(),
                    (long long) g_rr_bytes.load(), r ? (double) g_rr_jobs.load() / r : 0.0,
                    r ? (double) g_rr_bytes.load() / r : 0.0, (long long) g_rr_max_bytes.load());
        });
        return true;
    }();
    return on;
}

/* One rescue round of a paired-end SAM item: pairs from round_start up to the
 * round's close (see mem_rescue_round_jobs), pre, batched kswv run, post and
 * lazy score2 flush. Returns the first read after the round. seqid is the
 * item's first read (block boundaries are counted from it). Kept out of line:
 * inlined into worker_sam's round loop, the batched kswv run measured about 7%
 * slower on one x86 host (Zen 3) at every item size, a code-layout effect; out
 * of line it runs as fast as the single-round code did. */
static __attribute__((noinline)) int worker_sam_pe_round(worker_t *w, int seqid, int round_start,
                                                          int item_end, int tid,
                                                          int64_t round_jobs, bool rr_stats)
{
    int64_t pcnt = 0;
    int start = round_start;
    int end = item_end;

    // Batched mate-rescue SW (mem_sam_pe_batch_pre/run/post -> kswv). The
    // legacy scalar mem_sam_pe path was removed with the pre-AVX2 tiers.
    // pre-processing
    int32_t maxRefLen = 0, maxQerLen = 0;
    int32_t gcnt = 0;
    /* Rescue windows of pair i + RESCUE_PF_DIST are hinted while pair i
     * runs (see mem_prefetch_rescue_pac). */
    const int RESCUE_PF_DIST = 2;
    const int rescue_pf = !(w->opt->flag & MEM_F_NO_RESCUE);
    /* Lazy rescue score2: _pre plans banded parents lazily only inside a lazy chunk. From
     * mem_pe_lazy_post_begin on, a pending score2 is computed where the emit reads it; only
     * with BWA3_RESCUE_LAZY_INLINE=0 are those pairs redone by mem_pe_lazy_flush below. Each
     * round is its own lazy chunk. */
    mem_pe_lazy_t *lazy = mem_pe_lazy_begin(w->opt);
    for (int i=start; i< end; i+=2)
    {
        if (rescue_pf && i + 2 * RESCUE_PF_DIST < end)
            mem_prefetch_rescue_pac(mem_aln_bns(w), mem_aln_pac(w), w->pes,
                                    &w->seqs[i + 2 * RESCUE_PF_DIST],
                                    &w->regs[i + 2 * RESCUE_PF_DIST]);
        mem_sam_pe_batch_pre(w->opt, mem_aln_bns(w),
                             mem_aln_pac(w), w->pes,
                             mem_tie_break_id(w->opt, w->seqs[i].name, mem_index_id(w, i)),
                             &w->seqs[i],
                             &w->regs[i],
                             &w->mmc,
                             pcnt, gcnt,
                             maxRefLen,
                             maxQerLen,
                             tid);
        /* At a block boundary, close the round once it holds enough jobs
         * (see mem_rescue_round_jobs). */
        if (round_jobs > 0 && pcnt >= round_jobs && i + 2 < end
                && (i + 2 - seqid) % BATCH_SIZE == 0) { end = i + 2; break; }
    }
    if (rr_stats) {
        const int64_t b = pcnt > 0 ? (int64_t) w->mmc.seqPairArrayLeft128[tid][pcnt - 1].idr
                                     + w->mmc.seqPairArrayLeft128[tid][pcnt - 1].len1 : 0;
        g_rr_rounds++; g_rr_pairs += (end - start) / 2; g_rr_jobs += pcnt; g_rr_bytes += b;
        int64_t m = g_rr_max_bytes.load();
        while (b > m && !g_rr_max_bytes.compare_exchange_weak(m, b)) {}
    }

    int64_t pcnt8 = sort_classify(&w->mmc, pcnt, tid);

    kswr_t *aln = (kswr_t *) _mm_malloc ((pcnt + SIMD_WIDTH8) * sizeof(kswr_t), 64);
    xassert(aln != NULL, "out of memory: aln");

    // processing
    mem_sam_pe_batch(w->opt, &w->mmc, pcnt, pcnt8, aln, maxRefLen, maxQerLen, tid);

    // post-processing
    gcnt = 0;
    kswr_t *myaln = aln;
    if (lazy) mem_pe_lazy_post_begin(lazy, w->opt, &w->mmc, tid, aln, pcnt);
    for (int i=start; i< end; i+=2)
    {
        /* Look-ahead: prefetch the next pair's two emit windows (both mates)
         * while this pair's emit (rescue readback + pairing + 2x CIGAR gen +
         * SAM formatting) hides the ~DRAM-latency loads on the next pair's
         * scattered loci. a[0].rb is a best-effort guess of the emitted window:
         * mem_pair() may emit a non-top region (a[z[i]], z[i]!=0) for multi-
         * mappers, so the guess holds for concordant unique pairs and degrades
         * -- harmlessly, still a hint -- for repeats. Pure hint -> byte-identical. */
        if (i + 3 < end) { // next pair (i+2,i+3); i+3 is the highest index touched
            const bntseq_t *nbns = mem_aln_bns(w);
            const uint8_t  *npac = mem_aln_pac(w);
            if (w->regs[i+2].n > 0) mem_prefetch_cigar_ref(nbns, npac, w->regs[i+2].a[0].rb);
            if (w->regs[i+3].n > 0) mem_prefetch_cigar_ref(nbns, npac, w->regs[i+3].a[0].rb);
        }
        mem_sam_pe_batch_post(w->opt, mem_aln_bns(w),
                              mem_aln_pac(w), w->pes,
                              mem_tie_break_id(w->opt, w->seqs[i].name, mem_index_id(w, i)),
                              &w->seqs[i],
                              &w->regs[i],
                              &myaln,
                              &w->mmc,
                              gcnt,
                              tid,
                              w->alt_oa ? &w->alt_oa[i] : NULL,
                              lazy,
                              w->alt_src ? &w->alt_src[i] : NULL);

        mem_alnreg_v_free(&w->regs[i]);
        mem_alnreg_v_free(&w->regs[i+1]);
        if (w->alt_src) {
            mem_meth_project_release(&w->alt_src[i]);
            mem_meth_project_release(&w->alt_src[i+1]);
        }
    }
    if (lazy)
        mem_pe_lazy_flush(lazy, w->opt, mem_aln_bns(w), mem_aln_pac(w), w->pes, &w->mmc, tid,
                          aln, pcnt, maxRefLen, maxQerLen);
    _mm_free(aln);  // kswr_t
    return end;
}

static int mem_mark_primary_se_rec(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id);

static void worker_sam(void *data, int seqid, int batch_size, int tid)
{
    worker_t *w = (worker_t*) data;

    if (w->opt->flag & MEM_F_PE)
    {
        const int item_end = seqid + batch_size;
        const int64_t round_jobs = mem_rescue_round_jobs();
        const bool rr_stats = mem_rescue_round_stats();
        for (int round_start = seqid; round_start < item_end; )
            round_start = worker_sam_pe_round(w, seqid, round_start, item_end, tid,
                                              round_jobs, rr_stats);
    }
    else
    {
        for (int i=seqid; i<seqid + batch_size; i++)
        {
            /* Look-ahead: prefetch the next read's emit window while this read's
             * emit hides the ~DRAM-latency load on its scattered locus. a[0] is
             * the score-top region -- the emitted primary in the default case;
             * mem_reorder_primary5 (--primary5) may promote another, harmlessly.
             * Pure hint -> byte-identical. */
            if (i + 1 < seqid + batch_size && w->regs[i+1].n > 0)
                mem_prefetch_cigar_ref(mem_aln_bns(w), mem_aln_pac(w), w->regs[i+1].a[0].rb);
            const int64_t mark_id = mem_tie_break_id(w->opt, w->seqs[i].name, mem_index_id(w, i));
            mem_mark_primary_se_rec(w->opt, w->regs[i].n, w->regs[i].a, mark_id);
            if (w->opt->flag & MEM_F_PRIMARY5) mem_reorder_primary5(w->opt->T, &w->regs[i]);
            mem_seed_capped_sub(&w->regs[i], w->opt->a, w->opt->mask_level);  /* --extend-csub (no-op when off) */
            /* D3 (--meth): emit in ORIGINAL coords/alphabet via mem_aln_bns/pac. */
            mem_reg2sam(w->opt, mem_aln_bns(w), mem_aln_pac(w), &w->seqs[i],
                        &w->regs[i], 0, 0, w->alt_oa ? &w->alt_oa[i] : NULL, mark_id,
                        w->alt_src ? &w->alt_src[i] : NULL);
            mem_alnreg_v_free(&w->regs[i]);
            if (w->alt_src) mem_meth_project_release(&w->alt_src[i]);
        }
    }
}

/* Align a work item and emit its SAM in the same pass (single-end, or
 * paired-end when -I fixes the insert-size distribution).
 *
 * A single-end read's SAM depends only on its own regions (worker_sam's SE
 * branch reads w->regs[i] and w->seqs[i], never w->pes or another read), so
 * nothing has to wait for the whole batch to be aligned. Running worker_sam
 * right after worker_bwt_aln on the same item frees that item's regions
 * before the thread takes the next item. With two passes, every read's regions
 * stayed live from extension until the SAM pass, and on bisulfite reads (tens
 * of regions per read) that held most of a batch's in-flight memory.
 * Byte-identical: the same per-read calls run in the same per-read order. */
static void worker_bwt_aln_sam_se(void *data, int seq_id, int batch_size, int tid)
{
    worker_bwt_aln(data, seq_id, batch_size, tid);
    worker_sam(data, seq_id, batch_size, tid);
}

/* Run a per-item pass that writes SAM records, through kt_for_prefix when the
 * pipeline asked to stream (w.emit_prefix) so finished records can be written
 * while the pass runs. */
static void mem_kt_for_emit(void (*func)(void*,int,int,int), worker_t &w, int n, long batch)
{
    if (w.emit_prefix)
        kt_for_prefix_b(func, &w, n, w.nthreads, batch, w.emit_prefix, w.emit_prefix_ctx);
    else
        kt_for_b(func, &w, n, batch);
}

/* Full align work item: xbatch_ext blocks of BATCH_SIZE reads (see worker_bwt_aln).
 * A single-end pass takes at most the single-end block count, which differs
 * from the paired-end one on Zen 3 and aarch64 Linux with a small reference
 * (mem_xbatch_ext): that covers the unpaired reads of a -p run, whose worker
 * was sized for paired-end items. */
static inline long mem_align_item_reads(const worker_t &w, const mem_opt_t *opt)
{
    int blocks = worker_xbatch_ext(&w);
    if (!(opt->flag & MEM_F_PE)) {
        const int se = mem_xbatch_ext(0, 0, 0);
        if (blocks > se) blocks = se;
    }
    return (long) BATCH_SIZE * blocks;
}

/* The worker_sam pass over [0, n). When the pipeline asked to stream (w.emit_prefix),
 * the calling thread hands finished items' records to it in read order while
 * the pass runs; worker_sam writes each read's sam only from the item that owns
 * the read, so a record is final once its item has returned. */
static void mem_kt_for_sam(worker_t &w, int n)
{
    /* Paired-end: an item's mate-rescue jobs share one batched kswv run, so a
     * larger item fills its lane groups better. worker_sam borrows no per-tid
     * scratch sized by the item (its rescue buffers grow on demand). */
    const long batch = (w.opt->flag & MEM_F_PE)
        ? (long) BATCH_SIZE * mem_xbatch_sam_resolve(w.xbatch_sam)
        : BATCH_SIZE;
    mem_kt_for_emit(worker_sam, w, n, batch);
}

/* The single-end align + SAM pass over [0, n) (worker_bwt_aln_sam_se), on the guided item
 * layout (kt_for_guided): full align items for the bulk of the pass, then items shrinking to
 * SE_GUIDED_MIN_DEFAULT reads as it drains (SE_GUIDED_DIV_DEFAULT sets how early; see macro.h).
 *
 * Why: a single-end read's cost varies far more than its length suggests, and expensive reads
 * come in runs (a run of repeat-rich long reads costs several times a typical stretch). With
 * fixed items, a full item caught in such a run can start shortly before the pass would end and
 * keep one thread busy while the others wait at the pass barrier; on a 1M-read long single-end
 * set this cost 1.8 s (Zen 4) to 3.2 s (Graviton 4) of a 7-11 s run, and the same reads in
 * shuffled order showed none of it. The layout only moves item boundaries: a single-end read's
 * regions and SAM depend on no other read (worker_bwt_aln_sam_se), so the output is unchanged.
 *
 * stream: hand finished records to w.emit_prefix as the pass runs (mem_kt_for_emit).
 * BWA3_SE_GUIDED=0 restores the fixed layout; BWA3_SE_GUIDED_MIN / BWA3_SE_GUIDED_DIV override
 * the two parameters (measurement knobs). */
static long mem_se_guided_env(const char *name, long dflt)
{
    /* rescue_env_int: a malformed or out-of-range value is reported and takes the default. */
    return rescue_env_int(name, (int) dflt);
}

static void mem_align_emit_se(worker_t &w, int n, const mem_opt_t *opt, bool stream)
{
    static const long on  = mem_se_guided_env("BWA3_SE_GUIDED", 1);
    static const long mn  = mem_se_guided_env("BWA3_SE_GUIDED_MIN", SE_GUIDED_MIN_DEFAULT);
    static const long div = mem_se_guided_env("BWA3_SE_GUIDED_DIV", SE_GUIDED_DIV_DEFAULT);
    const long item = mem_align_item_reads(w, opt);
    kt_prefix_f pf = (stream && w.emit_prefix) ? w.emit_prefix : NULL;
    void *pctx = pf ? w.emit_prefix_ctx : NULL;
    if (on != 0 && mn >= 2 && div >= 1) {
        long lo = mn & ~1L;
        if (lo > item) lo = item;
        kt_for_guided(worker_bwt_aln_sam_se, &w, n, w.nthreads, item, lo, (int) div, pf, pctx);
    } else if (pf) {
        kt_for_prefix_b(worker_bwt_aln_sam_se, &w, n, w.nthreads, item, pf, pctx);
    } else {
        kt_for_b(worker_bwt_aln_sam_se, &w, n, item);
    }
}

/* When -I supplied the insert-size distribution (pes0), publish its FR high
 * bound onto opt BEFORE the align pass, so that pass's mate-concordant chain cap
 * (--extend-mate-concordant auto, which --fast turns on) uses it as its window.
 * Otherwise the bound is only published after pairing, and the first batch is
 * capped with MATE_CONCORDANT_WINDOW_FALLBACK instead of the user's insert size.
 *
 * Both align entry points must call this: mem_process_seqs (a whole batch) and
 * mem_align_cohort_slice (one slice of a batch). When only the first did, the
 * first batch's chain cap depended on whether that batch was read in slices, so
 * the same -I run gave different output with and without cohort slicing.
 *
 * Every later write of est_insert_high under -I (mem_pair_and_emit_cohort and
 * mem_process_seqs, after pairing) stores this same value, so this adds no new
 * ordering between the align and pair steps. pes index 1 = FR orientation. */
static inline void mem_publish_fixed_insert_high(mem_opt_t *opt, const mem_pestat_t *pes0)
{
    if ((opt->flag & MEM_F_PE) && opt->mate_concordant_window == -1 &&
        pes0 && !pes0[1].failed && pes0[1].high > 0)
        opt->est_insert_high = pes0[1].high;
}

/* Does a cohort slice's SAM depend only on its own reads? Single-end always;
 * paired-end only when -I supplied the insert-size distribution, since then
 * pairing never reads the rest of the cohort's regions. */
int mem_cohort_emits_in_align(const mem_opt_t *opt, const mem_pestat_t *pes0)
{
    return !(opt->flag & MEM_F_PE) || pes0 != NULL;
}

/* Align phase for one slice of a pestat cohort: seeding + BSW only.
 *
 * Split out of mem_process_seqs so the pipeline can align a cohort in several
 * smaller physical reads while mem_pestat still sees the whole cohort. Nothing
 * here depends on how the cohort is partitioned: seeding and BSW are per-read
 * independent, and the read ids that feed the tie-break hashes come from the
 * global n_processed counter, so a read gets the same id under any slicing.
 *
 * `seqs` and `regs` point at THIS slice (i.e. cohort base + offset), and
 * `n_processed` is the global id of the slice's first read. The caller's
 * w.seqs / w.regs / w.n_processed are saved and restored, so a slice can never
 * leave w.regs pointing into the middle of the allocation -- worker_free()
 * frees that pointer. */
void mem_align_cohort_slice(mem_opt_t *opt,
                            int64_t n_processed,
                            int n,
                            bseq1_t *seqs,
                            mem_alnreg_v *regs,
                            const mem_pestat_t *pes0,
                            worker_t &w)
{
    bseq1_t      *saved_seqs = w.seqs;
    const mem_pestat_t *saved_pes = w.pes;
    mem_pestat_t pes[4];
    mem_alnreg_v *saved_regs = w.regs;
    mem_alnreg_t *saved_alt_oa = w.alt_oa;
    mem_alnreg_v *saved_alt_src = w.alt_src;
    int64_t       saved_np   = w.n_processed;

    w.opt = opt;
    w.seqs = seqs;
    w.regs = regs;
    /* --alt-project primary: the OA:Z side array is parallel to the cohort's
     * regs, so the slice's part of it starts at the same offset. */
    if (w.alt_oa) w.alt_oa = saved_alt_oa + (regs - saved_regs);
    if (w.alt_src) w.alt_src = saved_alt_src + (regs - saved_regs);
    w.n_processed = n_processed;
    /* [dedup-reads] the cohort-slice align path is not memoized in this version
     * (a DUP's representative can live in another slice, so the copy pass would
     * have to run after all slices, before pestat in mem_pair_and_emit_cohort);
     * keep it byte-identical by leaving the memo unarmed. Note it once under
     * verbose so a --dedup-reads run on this path isn't silently un-accelerated. */
    if (read_memo_mode() != READMEMO_OFF && (opt->flag & MEM_F_PE) && bwa_verbose >= 3) {
        static bool warned = false;   /* serialized caller (pipeline step 1) */
        if (!warned) {
            warned = true;
            fprintf(stderr, "[dedup-reads] cohort/multi-slice align path is not "
                    "memoized in this build; --dedup-reads has no effect here\n");
        }
    }
    w.memo = NULL;

    mem_publish_fixed_insert_high(opt, pes0);

    uint64_t tim = __rdtsc();
    /* Single-end: emit each work item's SAM as soon as it is aligned (see
     * worker_bwt_aln_sam_se); mem_pair_and_emit_cohort then has nothing left to
     * do for this slice. w.n_processed is this slice's first global id, so the
     * per-read hash ids match the whole-cohort SAM pass. No streaming here: the
     * slice's records are written by the write step with the rest of the
     * cohort, in read order. */
    if (mem_cohort_emits_in_align(opt, pes0)) {
        if (pes0) { memcpy(pes, pes0, 4 * sizeof(mem_pestat_t)); w.pes = pes; }
        if (!(opt->flag & MEM_F_PE)) mem_align_emit_se(w, n, opt, false);
        else kt_for_b(worker_bwt_aln_sam_se, &w, n, mem_align_item_reads(w, opt));
    } else {
        kt_for_b(worker_bwt_aln, &w, n, mem_align_item_reads(w, opt));
    }
    tprof[TPROF_WORKER10][0] += __rdtsc() - tim;

    w.pes = saved_pes;
    w.seqs = saved_seqs;
    w.regs = saved_regs;
    w.alt_oa = saved_alt_oa;
    w.alt_src = saved_alt_src;
    w.n_processed = saved_np;
}

/* Pair + emit phase for a complete pestat cohort.
 *
 * mem_pestat runs here, over the cohort's contiguous regs -- exactly the read
 * set bwa-mem2 would have handed it for the same batch -- so the inferred
 * insert-size distribution, and therefore pairing, mate rescue and MAPQ, are
 * unchanged by however many slices the align phase used. */
void mem_pair_and_emit_cohort(mem_opt_t *opt,
                              int64_t n_processed,
                              int n,
                              bseq1_t *seqs,
                              const mem_pestat_t *pes0,
                              worker_t &w)
{
    mem_pestat_t pes[4];
    double ctime = cputime(), rtime = realtime();

    w.opt = opt;
    w.seqs = seqs;
    w.n_processed = n_processed;
    w.pes = &pes[0];

    if (opt->flag & MEM_F_PE) {
        if (pes0)
            memcpy(pes, pes0, 4 * sizeof(mem_pestat_t));
        else {
            /* D3 (--meth): insert-size inference operates on alnreg.rb which are
             * in ORIGINAL doubled-pac space, so use the ORIGINAL l_pac. */
            const bntseq_t *pestat_bns = mem_aln_bns(&w);
            fprintf(stderr, "[0000] Inferring insert size distribution of PE reads from data, "
                    "l_pac: %lld, n: %d\n", (long long)pestat_bns->l_pac, n);
            mem_pestat_par(opt, pestat_bns->l_pac, n, w.regs, pes, w.nthreads);
        }
        /* Publish the FR proper-pair insert high bound onto opt so the NEXT
         * cohort's mate-concordant chain cap (which runs before pairing) can use
         * it as its window (--extend-mate-concordant auto). pes index 1 = FR. */
        if (!pes[1].failed && pes[1].high > 0)
            opt->est_insert_high = pes[1].high;
    }

    /* mem_align_cohort_slice already emitted every read's SAM. */
    if (!mem_cohort_emits_in_align(opt, pes0)) {
        uint64_t tim = __rdtsc();
        fprintf(stderr, "[0000] 3. Calling kt_for - worker_sam\n");
        mem_kt_for_sam(w, n);
        tprof[TPROF_WORKER20][0] += __rdtsc() - tim;
    }

    fprintf(stderr, "\t[0000][ M::%s] Processed %d reads in %.3f "
            "CPU sec, %.3f real sec\n",
            __func__, n, cputime() - ctime, realtime() - rtime);
}

/* Grown-in-place across mem_process_seqs invocations (sized from the pair
 * count); a single instance for the process. File scope (was a function-local
 * static) so mem_readmemo_teardown() can release it at shutdown -- otherwise its
 * role[]/rep_pair[] buffers stay reachable-but-unfreed at exit. */
static read_memo_state g_readmemo_state = { 0, NULL, NULL, 0 };

/* Release the read-memo module scratch (this state's buffers + the module chain
 * scratch). Call once from the aligner teardown after the worker pipeline has
 * finished; idempotent. */
void mem_readmemo_teardown(void)
{
    read_memo_state_free(&g_readmemo_state);
    read_memo_teardown();
}

int mem_read_memo_prepass_eligible(const mem_opt_t *opt, int n)
{
    /* --meth is eligible: the pre-pass keys a pair on its original bases and
     * read numbers (read_memo.cpp, readmemo_meth_eq), which with the projected
     * bases are every per-read input kernel1/kernel2 read under --meth. --meth
     * with --alt-project is not: worker_bwt keeps each read's pre-projection ALT
     * source snapshot (alt_src) for pairing, which a duplicate would not get. */
    return (read_memo_mode() != READMEMO_OFF || read_memo_verify()) && (opt->flag & MEM_F_PE)
           && !(opt->meth_mode && opt->alt_lift) && n > 0 && (n & 1) == 0;
}

void mem_process_seqs(mem_opt_t *opt,
                      int64_t n_processed,
                      int n,
                      bseq1_t *seqs,
                      const mem_pestat_t *pes0,
                      worker_t &w,
                      const read_memo_handoff *pre)
{
    mem_pestat_t pes[4];
    double ctime, rtime;

    ctime = cputime(); rtime = realtime();
    w.opt = opt;
    w.seqs = seqs; w.n_processed = n_processed;
    w.pes = &pes[0];

    /* -I's bound must reach this chunk's chain cap before worker_bwt (see
     * mem_publish_fixed_insert_high). The inferred-from-data path (pes0 == NULL)
     * still publishes below, for the next chunk. */
    mem_publish_fixed_insert_high(opt, pes0);

    //int n_ = (opt->flag & MEM_F_PE) ? n : n;   // this requires n%2==0
    int n_ = n;

    /* [dedup-reads] Fingerprint this chunk's read-pairs and, when armed, align
     * each distinct pair once and copy its regs to the duplicates. read_memo_should_arm
     * returns the latch (auto/on) and, while auto is measuring, alternates the arm
     * decision so the A/B controller gathers both armed and unarmed samples; the
     * measured realized cost of this chunk (align + copy) is fed back below.
     * PE + even n only (--meth included); the cohort-slice entry paths are not memoized
     * in this version (they stay byte-identical, unarmed).
     * EXIT GATE: a regression pinning `--dedup-reads off == on == auto == baseline`
     * SAM byte-identity (compat_byte_identical.sh / cohort_slice_identity.sh
     * style), plus the BWAMEM3_DEDUP_READS_VERIFY regs-invariance instrument. */
    /* g_readmemo_state is now file-scope (see above) so it can be freed at
     * shutdown by mem_readmemo_teardown(); same single-instance lifetime. */
    read_memo_result rm_r; bool rm_measure = false, rm_arm = false, rm_meth_rule = false;
    /* VERIFY (BWAMEM3_DEDUP_READS_VERIFY) is a correctness instrument, not a
     * memoization mode: it must run whenever the prepass can identify DUP pairs,
     * independently of whether the memo is armed. Force the prepass on under
     * VERIFY even in `off` mode (and in `auto` while latched OFF, where rm_arm
     * stays false), so the regs-invariance check actually fires instead of
     * silently doing nothing. */
    const bool rm_verify = read_memo_verify();
    const read_memo_state *rm_st = &g_readmemo_state;
    if (mem_read_memo_prepass_eligible(opt, n_)) {
        /* The pipeline's read step usually ran the pre-pass on these same reads
         * already (fastmap.cpp step 0). Its roles are a function of the reads' bases
         * and order; whether auto runs it at all also reads the process-wide skip
         * counter (read_memo.cpp), which only disarms, so its result is the one
         * computing it here would give, or none, and output is the same either way. */
        if (pre != NULL) {
            xassert(pre->r.pairs == n_ / 2 && pre->st.npairs == n_ / 2,
                    "read-memo pre-pass from the read step does not match this chunk");
            rm_r = pre->r;
            rm_st = &pre->st;
        } else {
            rm_r = read_memo_prepass(opt, seqs, n_, &g_readmemo_state);
        }
        rm_measure = true;
        /* --meth under auto arms on the chunk's duplicate rate (read_memo.cpp);
         * everything else goes through the net-cycles controller. */
        rm_meth_rule = read_memo_meth_auto(opt) != 0;
        rm_arm = rm_meth_rule ? read_memo_meth_should_arm(rm_r) != 0
                              : read_memo_should_arm(rm_r.dup_pairs, rm_r.pairs) != 0;
    }
    /* Set w.memo (so the per-pair pass can find DUP/REP roles) when the memo is
     * armed OR when VERIFY needs to compare unarmed DUP pairs. Under VERIFY the
     * compaction in worker_bwt is suppressed, so DUP pairs are aligned normally
     * and their independently-computed regs are compared to the representative's;
     * real memo copying stays gated on rm_arm below. */
    const bool rm_run_pairs = rm_arm || (rm_measure && rm_verify);
    w.memo = rm_run_pairs ? rm_st : NULL;
    const auto rm_t0 = std::chrono::steady_clock::now();

    uint64_t tim = __rdtsc();
    fprintf(stderr, "[0000] 1. Calling kt_for - worker_bwt_aln (fused)\n");

    /* FUSED: these were two separate kt_for passes over the whole chunk. Both are
     * strictly per-work-item -- worker_bwt writes chain_ar[seq_id..] / seedBuf for
     * its own reads and worker_aln reads exactly those, with no cross-read
     * dependency, and the only thing that sat between them was an fprintf. Running
     * them as one pass removes a 16-way global barrier per chunk and, more
     * importantly, keeps that chunk's chains and seeds in L2 instead of streaming
     * them out to DRAM at the end of pass 1 and back in at the start of pass 2
     * (order of GB per chunk). Byte-identical: per-read results are independent and
     * the only tid-keyed state (w.mmc) is scratch consumed inside a single call.
     * mem_pestat's barrier below is unaffected and must stay. */
    /* Single-end: also emit each work item's SAM in the same pass, so its
     * regions are freed before the thread moves on (worker_bwt_aln_sam_se).
     * The read memo is paired-end only, so it never applies here. */
    /* Paired-end with -I (pes0) is the same: pairing reads the given insert-size
     * distribution, not the batch's regions, so each pair can be emitted with
     * its own work item. kt_for items start and end on even reads
     * (kt_item_layout), which worker_sam's PE branch already relies on. Not
     * when the read memo runs: its copy pass needs every REP aligned first. */
    const bool pe_known = (opt->flag & MEM_F_PE) && pes0 != NULL && !rm_run_pairs;
    if (pe_known) memcpy(pes, pes0, 4 * sizeof(mem_pestat_t));
    const bool se_fused = !(opt->flag & MEM_F_PE) || pe_known;
    xassert(!se_fused || !rm_arm, "read memo armed on a fused align+SAM chunk");
    if (se_fused && !(opt->flag & MEM_F_PE)) mem_align_emit_se(w, n_, opt, true);
    else if (se_fused) mem_kt_for_emit(worker_bwt_aln_sam_se, w, n_, mem_align_item_reads(w, opt));
    else          kt_for_b(worker_bwt_aln, &w, n_, mem_align_item_reads(w, opt)); // SMEMs (+SAL) then BSW, fused
    tprof[TPROF_WORKER10][0] += __rdtsc() - tim;
    const uint64_t rm_align_ns = rm_measure
        ? (uint64_t)std::chrono::duration_cast<std::chrono::nanoseconds>(
              std::chrono::steady_clock::now() - rm_t0).count()
        : 0;

    /* [dedup-reads] Copy each DUP pair's regs from its representative. Runs after
     * the (REP-only) align pass and strictly before pestat/pairing, so the
     * inferred insert-size distribution and every downstream stage see the same
     * regs a full alignment would have produced. Time it: the A/B controller
     * charges this copy cost (plus the compaction folded into the align phase
     * above) into the armed sample, so it never latches ON when the memo's own
     * overhead exceeds the align work saved (e.g. cheap reads at a high dup rate). */
    uint64_t rm_copy_ns = 0;
    if (rm_arm) {
        const auto rm_c0 = std::chrono::steady_clock::now();
        kt_for(worker_copy_regs, &w, n_);
        rm_copy_ns = (uint64_t)std::chrono::duration_cast<std::chrono::nanoseconds>(
                         std::chrono::steady_clock::now() - rm_c0).count();
    } else if (rm_run_pairs) {
        /* VERIFY on an unarmed chunk (auto below its floor or latched OFF, or
         * mode off): every pair was aligned, so the pass only compares each
         * duplicate's regs with its representative's and copies nothing. Not
         * timed: the controller charges copy time to armed chunks only. */
        kt_for(worker_copy_regs, &w, n_);
    }
    if (rm_measure)
        read_memo_controller_observe(rm_r, rm_align_ns, rm_copy_ns, rm_arm, rm_meth_rule);


    // PAIRED_END
    if ((opt->flag & MEM_F_PE) && !pe_known) { // infer insert sizes if not provided
        if (pes0)
            memcpy(pes, pes0, 4 * sizeof(mem_pestat_t)); // if pes0 != NULL, set the insert-size
                                                         // distribution as pes0
        else {
            /* D3 (--meth): insert-size inference operates on alnreg.rb which are
             * now in ORIGINAL doubled-pac space, so use the ORIGINAL l_pac. */
            const bntseq_t *pestat_bns = mem_aln_bns(&w);
            fprintf(stderr, "[0000] Inferring insert size distribution of PE reads from data, "
                    "l_pac: %lld, n: %d\n", (long long)pestat_bns->l_pac, n);
            mem_pestat_par(opt, pestat_bns->l_pac, n, w.regs, pes, w.nthreads); // otherwise, infer the
                                                                                 // insert size distribution from data
        }
        /* Publish the FR proper-pair insert high bound onto opt so the NEXT
         * chunk's mate-concordant chain cap (which runs before pairing) can use
         * it as its window (--extend-mate-concordant auto). opt is shared and
         * mutable across chunks; this write is single-threaded (between kt_for
         * passes), and the cap only reads it. pes index 1 = FR orientation. */
        if (!pes[1].failed && pes[1].high > 0)
            opt->est_insert_high = pes[1].high;
    }

    if (!se_fused) {
        tim = __rdtsc();
        fprintf(stderr, "[0000] 3. Calling kt_for - worker_sam\n");

        mem_kt_for_sam(w, n_);   // SAM
        tprof[TPROF_WORKER20][0] += __rdtsc() - tim;
    }

    /* [dedup-reads] The memo points at g_readmemo_state or the read step's
     * pre-pass, whose role[]/rep_pair[] describe THIS chunk only (and the latter
     * is freed once this returns); clear it so it can never be reused by a later
     * chunk or a different align entry path. */
    w.memo = NULL;

    fprintf(stderr, "\t[0000][ M::%s] Processed %d reads in %.3f "
            "CPU sec, %.3f real sec\n",
            __func__, n, cputime() - ctime, realtime() - rtime);

}

static void mem_mark_primary_se_core(const mem_opt_t *opt, int n, mem_alnreg_t *a, int_v *z)
{ // similar to the loop in mem_chain_flt()
    int i, k, tmp;
    tmp = opt->a + opt->b;
    tmp = opt->o_del + opt->e_del > tmp? opt->o_del + opt->e_del : tmp;
    tmp = opt->o_ins + opt->e_ins > tmp? opt->o_ins + opt->e_ins : tmp;
    z->n = 0;
    kv_push(int, *z, 0);
    for (i = 1; i < n; ++i) {
        for (k = 0; k < z->n; ++k) {
            int j = z->a[k];
            if (mem_alnreg_qoverlap(&a[j], &a[i], opt->mask_level)) { // significant overlap
                if (a[j].sub == 0) a[j].sub = a[i].score;
                if (a[j].score - a[i].score <= tmp && (a[j].is_alt || !a[i].is_alt))
                    ++a[j].sub_n;
                break;
            }
        }
        if (k == z->n) kv_push(int, *z, i);
        else a[i].secondary = z->a[k];
    }
}

uint64_t mem_tie_break_id(const mem_opt_t *opt, const char *name, uint64_t index_id)
{
    if (opt->tie_break_mode != MEM_TIE_BREAK_NAME) return index_id;
    /* FNV-1a over the name, then hash_64 to spread its bits before masking: the
     * low bits of a bare FNV-1a are weak for names that differ only near the end
     * (Illumina tile/x/y fields). Any fixed function of the name gives the order
     * independence; this one is cheap and has no allocation. */
    uint64_t h = 0xcbf29ce484222325ULL;
    for (const unsigned char *p = (const unsigned char *)name; *p; ++p) {
        h ^= *p;
        h *= 0x100000001b3ULL;
    }
    return hash_64(h) & MEM_TIE_BREAK_NAME_MASK;
}

/* Thread-local holder for mem_mark_primary_se's index scratch. Frees the buffer
 * in its destructor, i.e. at thread exit, which is the whole reason it is a
 * struct rather than a bare `static thread_local int_v`: a buffer that is never
 * released is a leak by LeakSanitizer's definition — still-reachable at exit is
 * still unfreed — and the ASan CI row aborts on it. Same shape and rationale as
 * u8vec_scratch_t, kept local because this is its only user. */
struct mark_primary_scratch_t {
    int_v v;
    mark_primary_scratch_t() { kv_init(v); }
    ~mark_primary_scratch_t() { kv_destroy(v); }
};

/* hash_in: sort and mark with tie-break hashes hash_in[i] for a[i] instead of hash_64(id + i)
 * (--meth-mapq's conversion-blind shadow re-marks regions the real pass already sorted, and must
 * break equal-score ties as that pass did). rec_pos: write each region's input position i to
 * dedup_re_rank (perf-only scratch, dead after marking) so that shadow can rebuild those hashes. */
static int mem_mark_primary_se_impl(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id,
                                    const uint64_t *hash_in, bool rec_pos)
{
    int i, n_pri;
    /* Per-thread scratch for the overlap index set. Reused across every read on
     * this thread instead of malloc/free per call: it is pure scratch (only
     * indices, never observable in output), so reuse is byte-identical. Held for
     * the thread's lifetime rather than freed per call, and released at thread
     * exit by the holder's destructor; mem_mark_primary_se_core resets z.n = 0
     * before repopulating, so no stale entry is ever read. */
    static thread_local mark_primary_scratch_t z_scratch;
    int_v &z = z_scratch.v;
    if (n == 0) return 0;

    /* Fast path for the dominant unique-mapper case. With a single region the
     * general path below still runs two ks_introsort calls and a kv_push in
     * mem_mark_primary_se_core (which heap-allocates z.a) only to leave a[0]
     * with these exact values: mem_mark_primary_se_core touches nothing for
     * n==1 (its inner loop starts at i=1), the first rewrite loop sets
     * secondary_all to the rank 0 then normalizes it to secondary (-1), and
     * sub_n is never touched here. Reproduce that directly. */
    if (n == 1) {
        a[0].sub = a[0].alt_sc = 0;
        a[0].secondary = a[0].secondary_all = -1;
        if (rec_pos) a[0].dedup_re_rank = 0;
        return a[0].is_alt ? 0 : 1;
    }

    for (i = n_pri = 0; i < n; ++i)
    {
        a[i].sub = a[i].alt_sc = 0, a[i].secondary = a[i].secondary_all = -1;
        if (rec_pos) a[i].dedup_re_rank = i;   // the input position: hash_64(id + i) is its tie-break
        if (!a[i].is_alt) ++n_pri;
    }
    /* == ks_introsort by (score, is_alt, hash_64(id + i)), or hash_in[i] */
    if (hash_in) primary_sort_hlt_given(n, a, hash_in);
    else primary_sort_hlt(n, a, id, NULL);
    mem_mark_primary_se_core(opt, n, a, &z);
    for (i = 0; i < n; ++i)
    {
        mem_alnreg_t *p = &a[i];
        p->secondary_all = i; // keep the rank in the first round
        if (!p->is_alt && p->secondary >= 0 && a[p->secondary].is_alt)
            p->alt_sc = a[p->secondary].score;
    }
    if (n_pri >= 0 && n_pri < n)
    {
        kv_resize(int, z, n);
        if (n_pri > 0) primary_sort_hlt2(n, a, NULL);   /* == ks_introsort by (is_alt, score, hash) */
        for (i = 0; i < n; ++i) z.a[a[i].secondary_all] = i;
        for (i = 0; i < n; ++i)
        {
            if (a[i].secondary >= 0)
            {
                a[i].secondary_all = z.a[a[i].secondary];
                if (a[i].is_alt) a[i].secondary = INT_MAX;
            } else a[i].secondary_all = -1;
        }
        if (n_pri > 0) { // mark primary for hits to the primary assembly only
            for (i = 0; i < n_pri; ++i) a[i].sub = 0, a[i].secondary = -1;
            mem_mark_primary_se_core(opt, n_pri, a, &z);
        }
    }
    else {
        for (i = 0; i < n; ++i)
            a[i].secondary_all = a[i].secondary;
    }
    /* z.a intentionally NOT freed here: it is a thread-lifetime scratch buffer,
     * released by z_scratch's destructor at thread exit. */
    return n_pri;
}

int mem_mark_primary_se(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id)
{
    return mem_mark_primary_se_impl(opt, n, a, id, NULL, false);
}

/* worker_sam's single-end marking: under --meth-mapq conversion-blind, also leaves each region's
 * input position (its tie-break hash is hash_64(id + position)) in dedup_re_rank, for
 * mem_meth_blind_se_caps to re-mark with the same hashes. */
static int mem_mark_primary_se_rec(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id)
{
    return mem_mark_primary_se_impl(opt, n, a, id, NULL, meth_mapq_conversion_blind(opt) != 0);
}

/* Exposed for test/unit/test_alnreg_sort_dedup.cpp: mem_mark_primary_se as it
 * was when each region stored its hash, written against the klib introsort of
 * (region, hash) records (primary_sort_ref). The test runs both on the same
 * input and compares every field. */
int bwamem3_mark_primary_se_ref(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id)
{
    int i, n_pri;
    int_v z;
    kv_init(z);
    if (n == 0) return 0;
    std::vector<uint64_t> h((size_t)n);
    for (i = n_pri = 0; i < n; ++i)
    {
        a[i].sub = a[i].alt_sc = 0, a[i].secondary = a[i].secondary_all = -1, h[(size_t)i] = hash_64(id+i);
        if (!a[i].is_alt) ++n_pri;
    }
    primary_sort_ref(n, a, h.data(), 0);
    mem_mark_primary_se_core(opt, n, a, &z);
    for (i = 0; i < n; ++i)
    {
        mem_alnreg_t *p = &a[i];
        p->secondary_all = i;
        if (!p->is_alt && p->secondary >= 0 && a[p->secondary].is_alt)
            p->alt_sc = a[p->secondary].score;
    }
    if (n_pri >= 0 && n_pri < n)
    {
        kv_resize(int, z, n);
        if (n_pri > 0) primary_sort_ref(n, a, h.data(), 1);
        for (i = 0; i < n; ++i) z.a[a[i].secondary_all] = i;
        for (i = 0; i < n; ++i)
        {
            if (a[i].secondary >= 0)
            {
                a[i].secondary_all = z.a[a[i].secondary];
                if (a[i].is_alt) a[i].secondary = INT_MAX;
            } else a[i].secondary_all = -1;
        }
        if (n_pri > 0) {
            for (i = 0; i < n_pri; ++i) a[i].sub = 0, a[i].secondary = -1;
            mem_mark_primary_se_core(opt, n_pri, a, &z);
        }
    }
    else {
        for (i = 0; i < n; ++i)
            a[i].secondary_all = a[i].secondary;
    }
    kv_destroy(z);
    return n_pri;
}

/************************
 * Integrated interface *
 ************************/

/* --extend-csub: seed each PRIMARY region's sub with a calibrated estimate of the
 * best chain the cap/gate dropped before extension, so MAPQ (which reads
 * max(sub, csub)) reflects the pruned competitor instead of inflating. A dropped chain
 * shown to align to another part of the read (mem_capped_list), such as the other piece
 * of a split read, is not a competitor and is not charged. The estimate
 * scales the dropped chain's weight by the all-match rate (weight*a; the PE path in
 * mem_capped_pair_subo deliberately uses the observed per-base rate instead, since a
 * pair score sums two estimates), and is clamped strictly below the region's own
 * score, so it lowers MAPQ proportionally rather than forcing it to 0 (the UNCLAMPED
 * weight*a version tripped `sub >= score -> return 0`, which the PE MAPQ
 * recombination then turned into spurious promotions). No-op when nothing was
 * dropped (capped == NULL), so --extend-csub off is byte-identical. */
void mem_seed_capped_sub(mem_alnreg_v *a, int match_a, float mask_level)
{
    if (a->capped == NULL) return;
    for (size_t r = 0; r < a->n; ++r) {
        mem_alnreg_t *p = &a->a[r];
        if (p->secondary >= 0) continue;            /* primary regions only */
        int span = p->qe - p->qb;
        if (span <= 0 || p->score <= 0) continue;
        /* TUNING(csub): all-match rate (weight*a). The clamp below is what makes this
         * safe (the naive unclamped weight*a tripped `sub>=score -> mapq 0`). */
        long est = (long)mem_capped_weight(a->capped, p->qb, p->qe, mask_level) * match_a;
        if (est >= p->score) est = p->score - 1;    /* clamp: never force mapq 0 */
        /* Seed the pruned competitor into `sub`, NOT `csub`. csub is the tandem-hit slot,
         * capped mate-BLIND after the +40 PE pair promotion (bwamem_pair.cpp) -- routing a
         * dropped (mate-non-concordant under the mate-aware --fast cap) chain there over-demotes
         * correct paired reads in paralog/pseudogene regions. `sub` feeds the promotable q_se, so
         * pairing can rescue reads the mate resolves. SE MAPQ and XS both read max(sub,csub), so
         * single-end output is byte-identical. */
        if (est > p->sub) p->sub = (int)est;
    }
}

/* a->seedcov (the summed length of chain seeds fully contained in the region)
 * has exactly one consumer: the legacy MAPQ branch of mem_approx_mapq_se below,
 * which branches on this same predicate, so it is taken exactly when
 * opt->mapQ_coef_len <= 0 (-Q 0 or negative; the default is 50 and no preset
 * changes it). Every seedcov recount site in the extension paths is gated on it,
 * so the default run skips the a->c -> c->seeds walk.
 *
 * When the gate is off, extension-path regions keep the 0 their slot was
 * calloc'd with. Mate-rescue regions (mem_matesw_batch_post, bwamem_pair.cpp)
 * set seedcov directly, without the gate. The other places that touch seedcov do not read
 * it into output: the redundant-region merge (mem_sort_dedup_patch) takes the
 * max of the two regions' seedcov and only writes it back -- every
 * extension-path input to it is gated (0 when off, recounted when on), and a
 * mate-rescue input carries its directly set value either way -- and the
 * dedup-reads VERIFY field compare sees a duplicate and its representative
 * computed under the same gate. Output is byte-identical at every -Q.
 * test/regression/seedcov_mapq_legacy.sh pins the -Q 0 and default-Q MAPQs and
 * checks that every recount here sits under a want_seedcov guard. */
static inline bool mem_want_seedcov(const mem_opt_t *opt)
{
    return opt->mapQ_coef_len <= 0;
}

int mem_approx_mapq_se(const mem_opt_t *opt, const mem_alnreg_t *a)
{
    int mapq, l, sub = a->sub? a->sub : opt->min_seed_len * opt->a;
    double identity;
    if (sub >= a->score) return 0;   // whatever csub is: do not have a pending one computed
    { const int cs = mem_csub(a); sub = cs > sub? cs : sub; }
    if (sub >= a->score) return 0;
    l = a->qe - a->qb > a->re - a->rb? a->qe - a->qb : a->re - a->rb;
    identity = 1. - (double)((int64_t)l * opt->a - a->score) / (opt->a + opt->b) / l;
    if (a->score == 0) {
        mapq = 0;
    } else if (mem_want_seedcov(opt)) {  /* legacy model: the only seedcov reader */
        mapq = (int)(MEM_MAPQ_COEF * (1. - (double)sub / a->score) * bwa_log_int(a->seedcov) + .499);
        mapq = identity < 0.95? (int)(mapq * identity * identity + .499) : mapq;
    } else {
        double tmp;
        tmp = l < opt->mapQ_coef_len? 1. : opt->mapQ_coef_fac / bwa_log_int(l);
        tmp *= identity * identity;
        const double q = 6.02 * ((int64_t)a->score - sub) / opt->a * tmp * tmp + .499;
        // Keep the multiplicity correction before final clipping, even when a
        // synthetic high-score region exceeds the intermediate integer range.
        mapq = q >= INT32_MAX ? INT32_MAX : (int)q;
    }
    if (a->sub_n > 0) mapq -= (int)(4.343 * bwa_log_int((int64_t)a->sub_n + 1) + .499);  /* = log((double)a->sub_n + 1.) */
    if (mapq > 60) mapq = 60;
    if (mapq < 0) mapq = 0;
    mapq = (int)(mapq * (1. - a->frac_rep) + .499);
    return mapq;
}

void mem_reorder_primary5(int T, mem_alnreg_v *a)
{
    int k, n_pri = 0, left_st = INT_MAX, left_k = -1;
    mem_alnreg_t t;
    for (k = 0; k < a->n; ++k)
        if (a->a[k].secondary < 0 && !a->a[k].is_alt && a->a[k].score >= T) ++n_pri;
    if (n_pri <= 1) return; // only one alignment
    for (k = 0; k < a->n; ++k) {
        mem_alnreg_t *p = &a->a[k];
        if (p->secondary >= 0 || p->is_alt || p->score < T) continue;
        if (p->qb < left_st) left_st = p->qb, left_k = k;
    }
    assert(a->a[0].secondary < 0);
    if (left_k == 0) return; // no need to reorder
    t = a->a[0], a->a[0] = a->a[left_k], a->a[left_k] = t;
    for (k = 1; k < a->n; ++k) { // update secondary and secondary_all
        mem_alnreg_t *p = &a->a[k];
        if (p->secondary == 0) p->secondary = left_k;
        else if (p->secondary == left_k) p->secondary = 0;
        if (p->secondary_all == 0) p->secondary_all = left_k;
        else if (p->secondary_all == left_k) p->secondary_all = 0;
    }
}

/* Whether `anchor` can be mem_reg2aln's unmodified conversion of region `p`.
 * Every field mem_reg2aln copies or derives from the region alone must match,
 * and the position must fall inside the region's reference span (mem_reg2aln
 * moves it past a leading deletion, which stays inside that span). Only the
 * CIGAR, NM and MD, which need the alignment itself, go unchecked.
 * mem_reg2sam_anchored calls it only under BWA_MEM3_DEBUG_ANCHOR_CHECK; it is
 * built in every configuration so the unit tests can check it directly. */
int mem_aln_is_conversion_of(const mem_opt_t *opt, const bntseq_t *bns,
                                    const mem_aln_t *anchor, const mem_alnreg_t *p)
{
    int is_rev;
    const int64_t start = bns_depos(bns, p->rb < bns->l_pac ? p->rb : p->re - 1, &is_rev);
    const int flag = p->secondary >= 0 ? 0x100 : 0;
    const int mapq = p->secondary < 0 ? mem_approx_mapq_se(opt, p) : 0;
    if (anchor->rid != p->rid || p->rid < 0) return 0;
    const int64_t pos = anchor->pos + bns->anns[p->rid].offset;
    return anchor->is_rev == (uint32_t)is_rev && pos >= start && pos < start + (p->re - p->rb) &&
           anchor->flag == flag && anchor->mapq == (uint32_t)mapq &&
           anchor->score == p->score && anchor->sub == mem_max_sub(p) &&
           anchor->is_alt == (uint32_t)p->is_alt && anchor->alt_sc == p->alt_sc &&
           anchor->alt_source_rid_plus1 == (opt->alt_lift && p->alt_bw ? p->alt_source_rid + 1 : 0) &&
           anchor->meth_hypothesis == p->meth_hypothesis;
}

/* --alt-project primary: read ends (records) written unmapped because their
 * only usable hits were unlifted ALT hits (each carries OA:Z); a pair with both
 * ends demoted counts 2. Summed over all worker threads; the count does not
 * depend on the thread count or batch layout. */
static std::atomic<long> g_alt_primary_demoted{0};
static thread_local long t_alt_primary_demoted = 0;

long mem_alt_primary_demoted(void)
{
    return g_alt_primary_demoted.load(std::memory_order_relaxed);
}

long mem_alt_primary_demoted_thread(void) { return t_alt_primary_demoted; }

void mem_alt_primary_demoted_unmark(long n)
{
    if (n == 0) return;
    t_alt_primary_demoted -= n;
    g_alt_primary_demoted.fetch_sub(n, std::memory_order_relaxed);
}

void mem_alt_primary_demoted_reset(void)
{
    g_alt_primary_demoted.store(0, std::memory_order_relaxed);
}

/* Append the OA:Z value (no tag prefix) for ALT region `ar` of read `s` to `out`:
 * "RNAME,POS,strand,CIGAR,MAPQ,NM;" in the SAM-tags convention, POS 1-based and
 * the CIGAR with soft clips, as mem_reg2aln aligns it on the ALT contig. */
void mem_aln_oa_string(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                       const bseq1_t *s, const mem_alnreg_t *ar, kstring_t *out)
{
    mem_aln_t o = mem_reg2aln(opt, bns, pac, s->l_seq, s->seq, ar, s->meth_orig_seq);
    /* bwa's kstring.h appends grow through an unchecked realloc, so reserve the
     * whole value first: the name, five commas and the ';', POS (at most 20
     * digits), strand, MAPQ and NM (at most 11 each) and each CIGAR op (at most
     * 10 digits and its letter), or '*', plus the NUL and one more byte, since
     * an append grows when the result would exactly fill the buffer. The appends
     * below then never grow. */
    const size_t name_len = bns_name_len(bns, o.rid);
    const size_t need = out->l + name_len + 6 + 20 + 1 + 11 + 11 + (size_t) o.n_cigar * 11 + 1 + 2;
    if (need > out->m) {
        char *grown = (char *) realloc(out->s, need);
        xassert(grown != NULL, "out of memory: OA:Z value");
        out->s = grown;
        out->m = need;
    }
    kputsn(bns->anns[o.rid].name, (int) name_len, out);
    kputc(',', out); kputl((long) o.pos + 1, out);
    kputc(',', out); kputc(o.is_rev ? '-' : '+', out);
    kputc(',', out);
    for (int i = 0; i < o.n_cigar; ++i) {
        kputw(o.cigar[i] >> 4, out);
        kputc("MIDSH"[o.cigar[i] & 0xf], out);
    }
    if (o.n_cigar == 0) kputc('*', out);
    kputc(',', out); kputw(o.mapq, out);
    kputc(',', out); kputw(o.NM, out);
    kputc(';', out);
    free(o.cigar);
}

static int mem_meth_blind_se_caps(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                                  const bseq1_t *s, const mem_alnreg_v *a, int64_t id, int *cap);

namespace {
bool meth_project_trace_enabled();
void meth_project_count_unmatched();
}

void mem_reg2sam(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                 bseq1_t *s, mem_alnreg_v *a, int extra_flag, const mem_aln_t *m,
                 const mem_alnreg_t *oa, int64_t id, const mem_alnreg_v *alt_src)
{
    // --meth-mapq conversion-blind: each region's cap (id: the mem_mark_primary_se id)
    static thread_local std::vector<int> cap;
    static thread_local std::vector<uint8_t> matched;
    const int *caps = NULL;
    const uint8_t *placement_matched = NULL;
    if (meth_mapq_conversion_blind(opt) && meth_mapq_blind_len(opt, s->l_seq)) {
        const bool has_source = alt_src != NULL && alt_src->a != NULL;
        // A lifted destination cannot recover source scores or real grouping losers.
        if (!has_source && opt->alt_lift)
            for (size_t k = 0; k < a->n; ++k)
                xassert(a->a[k].alt_bw == 0, "eligible lifted region is missing its ALT source snapshot");
        cap.assign(a->n, 255);
        if (has_source) {
            uint8_t *matches = NULL;
            if (meth_project_trace_enabled()) { matched.assign(a->n, 0); matches = matched.data(); }
            if (mem_meth_project_se_caps(opt, bns, pac, s, a, alt_src, id, cap.data(), matches)) {
                caps = cap.data();
                placement_matched = matches;
            }
        } else if (id >= 0 && mem_meth_blind_se_caps(opt, bns, pac, s, a, id, cap.data())) {
            caps = cap.data();
        }
    }
    mem_reg2sam_anchored(opt, bns, pac, s, a, extra_flag, m, -1, NULL, oa, caps, placement_matched);
}

// TODO (future plan): group hits into a uint64_t[] array. This will be cleaner and more flexible
/* mem_reg2sam, reusing `anchor` -- the caller's own, unmodified mem_reg2aln of
 * region a->a[anchor_k] -- instead of converting that region again if it is
 * emitted (anchor NULL or anchor_k < 0: none). mem_reg2aln is deterministic,
 * so the output is unchanged. The record borrows the anchor's CIGAR buffer rather than copying
 * it: the caller still owns `anchor` (and may keep reading it), so that entry
 * is not freed here. Under BWA_MEM3_DEBUG_ANCHOR_CHECK an anchor that fails
 * mem_aln_is_conversion_of is a fatal error (err_fatal) rather than emitting
 * another region's alignment. */
void mem_reg2sam_anchored(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                          bseq1_t *s, mem_alnreg_v *a, int extra_flag, const mem_aln_t *m,
                          int anchor_k, const mem_aln_t *anchor,
                          const mem_alnreg_t *alt_oa, const int *mapq_cap,
                          const uint8_t *placement_matched)
{
    kstring_t str;
    kvec_t(mem_aln_t) aa;
    int k, l;
    size_t borrowed = SIZE_MAX; // entry of aa whose CIGAR belongs to `anchor`
    char **XA = 0;
    int *HN = 0;

    if (!(opt->flag & MEM_F_ALL))
        XA = mem_gen_alt(opt, bns, pac, a, s->l_seq, s->seq, &HN, s->meth_orig_seq, -1, -1, true);

    kv_init(aa);
    str.l = str.m = 0; str.s = 0;
    for (k = l = 0; k < a->n; ++k)
    {
        mem_alnreg_t *p = &a->a[k];
        mem_aln_t *q;
        if (!mem_reg2sam_emits_region(opt, a, k)) continue;
        q = kv_pushp(mem_aln_t, aa);

        if (anchor && k == anchor_k) {
#ifdef BWA_MEM3_DEBUG_ANCHOR_CHECK
            /* Every caller passes the conversion of a->a[anchor_k] it has just made
             * (mem_pe_emit's no-pair block), so this holds by construction. The check
             * recomputes the region's depos and MAPQ for every anchored record, so it
             * is opt-in, like the other BWA_MEM3_DEBUG_* cross-checks; CI's debug-macro
             * build keeps it running over the test suite. */
            /* Quiet: a pending csub read here is not one the emit makes (the anchor's own
             * conversion already noted it), so it must not add to the lazy redo set. */
            g_mem_csub_quiet++;
            const int conv_ok = mem_aln_is_conversion_of(opt, bns, anchor, p);
            g_mem_csub_quiet--;
            if (!conv_ok)
                err_fatal_quick(__func__, "the anchor (rid %d, pos %ld, %s strand, score %d) is not "
                                "the conversion of region %d (rid %d, rb %ld, re %ld, score %d) of read \"%s\"",
                                anchor->rid, (long)anchor->pos, anchor->is_rev ? "reverse" : "forward",
                                anchor->score, k, p->rid, (long)p->rb, (long)p->re, p->score, s->name);
#endif
            *q = *anchor;
            borrowed = aa.n - 1;
        } else {
            /* A secondary (-a) is printed with MAPQ 0 and no XS (its sub is reset below), so its
             * conversion's csub read is quiet: a pending score2 is neither computed nor noted. */
            const mem_csub_quiet_scope secondary_quiet(p->secondary >= 0);
            *q = mem_reg2aln(opt, bns, pac, s->l_seq, s->seq, p, s->meth_orig_seq);
        }
        assert(q->rid >= 0); // this should not happen with the new code
        /* --meth-mapq conversion-blind: the MAPQ the record would have without the cap (unc), taken
         * through the same supplementary rules below as the capped one; YQ:i when they differ. */
        int unc = (int)q->mapq;
        if (mapq_cap && p->secondary < 0 && (int)q->mapq > mapq_cap[k]) q->mapq = (uint32_t)mapq_cap[k];
        q->XA = XA? XA[k] : 0;
        // -a builds no XA and no counts (HN absent); otherwise a NULL array is all zeros
        q->HN = (opt->flag & MEM_F_ALL) ? -1 : mem_gen_alt_hn(HN, k);
        q->flag |= extra_flag; // flag secondary
        if (p->secondary >= 0) q->sub = -1; // don't output sub-optimal score
        if (l && p->secondary < 0) // if supplementary
            q->flag |= (opt->flag&MEM_F_NO_MULTI)? 0x10000 : 0x800;
        // the primary's MAPQ without the cap, for unc
        const int unc0 = l ? (aa.a[0].yq1 ? aa.a[0].yq1 - 1 : (int)aa.a[0].mapq) : 0;
        if (!(opt->flag & MEM_F_KEEP_SUPP_MAPQ) && l && !p->is_alt && q->mapq > aa.a[0].mapq)
            q->mapq = aa.a[0].mapq; // lower mapq for supplementary mappings, unless -5 or -q is applied
        if (!(opt->flag & MEM_F_KEEP_SUPP_MAPQ) && l && !p->is_alt && unc > unc0) unc = unc0;
        // fg-labs: supp alnregs whose chain contains a repetitive seed (many
        // genome occurrences) inherit primary MAPQ despite being ambiguous on
        // their own — upstream issue bwa-mem2/bwa-mem2#260. Opt-in override:
        // force MAPQ=0 when the chain's most-repetitive seed exceeds the cap.
        if (opt->supp_rep_hard_cap > 0 && l && p->secondary < 0 &&
            p->chain_n_hits >= opt->supp_rep_hard_cap)
            q->mapq = 0, unc = 0;
        // Share YQ's final uncapped boundary; the high supp bit serializes as secondary.
        if (placement_matched && p->secondary < 0)
            mem_meth_project_record_emission(q->flag, unc, placement_matched[k] != 0);
        if (mapq_cap && (int)q->mapq < unc) q->yq1 = (uint8_t)(unc + 1);
        ++l;
    }
    if (aa.n == 0) { // no alignments good enough; then write an unaligned record
        mem_aln_t t;
        t = mem_reg2aln(opt, bns, pac, s->l_seq, s->seq, 0);
        t.flag |= extra_flag;
        /* --alt-project primary: the read's only usable hits were on ALT contigs
         * the output leaves out, so it is unmapped; OA:Z records the best one. */
        kstring_t oa = {0, 0, NULL};
        if (opt->alt_project_primary && alt_oa != NULL && alt_oa->rid >= 0) {
            mem_aln_oa_string(opt, bns, pac, s, alt_oa, &oa);
            t.OA = oa.s;
            g_alt_primary_demoted.fetch_add(1, std::memory_order_relaxed);
            t_alt_primary_demoted++;
        }
        mem_aln2sam(opt, bns, &str, s, 1, &t, 0, m);
        free(oa.s);
    } else {
        for (k = 0; k < aa.n; ++k)
            mem_aln2sam(opt, bns, &str, s, aa.n, aa.a, k, m);
        for (size_t i = 0; i < aa.n; ++i)
            if (i != borrowed) free(aa.a[i].cigar);
        free(aa.a);
    }
    s->sam = str.s;
    s->l_sam = bseq_sam_len(str.l);
    if (XA) {
        for (k = 0; k < a->n; ++k) free(XA[k]);
        free(XA);
    }
    free(HN);
}

/* Caller must have called ks_resize beforehand to leave room for
 * n_cigar*16 bytes (worst-case: each op is 11 digits + 1 letter). */
static inline void add_cigar(const mem_opt_t *opt, mem_aln_t *p, kstring_t *str, int which)
{
    int i;
    if (p->n_cigar) { // aligned
        for (i = 0; i < p->n_cigar; ++i) {
            int c = p->cigar[i]&0xf;
            if (!(opt->flag&MEM_F_SOFTCLIP) && !p->is_alt && (c == 3 || c == 4))
                c = which? 4 : 3; // use hard clipping for supplementary alignments
            kputw_u(p->cigar[i]>>4, str); kputc_u("MIDSH"[c], str);
        }
    } else kputc_u('*', str); // having a coordinate but unaligned (e.g. when copy_mate is true)
}

/* Does the TAB-led field list [b, e) hold a field whose tag is tag[0..1]? */
static inline bool sam_has_tag(const char *b, const char *e, const char *tag)
{
    for (; e - b > 3; ++b)
        if (b[0] == '\t' && b[1] == tag[0] && b[2] == tag[1] && b[3] == ':') return true;
    return false;
}

void mem_aln2sam(const mem_opt_t *opt, const bntseq_t *bns, kstring_t *str,
                 bseq1_t *s, int n, const mem_aln_t *list, int which, const mem_aln_t *m_)
{
    SpEncodeScope _enc;   /* stage_prof: time the SAM/BAM build (all return paths) */
    /* bam1_t short-circuit: meth_mode applies the bisulfite overlay (Bismark
     * XR:Z/XG:Z/XM:Z, opt-in chimera QC), plain bam_mode uses the generic
     * writer. Either path leaves `str` untouched, so callers must branch on
     * mem_opt_records_are_bam(), not opt->bam_mode — --meth builds bam1_t even
     * when the container is SAM text. */
    if (opt->meth_mode) {
        struct bam1_t *b = bam_writer_alloc();
        if (b == NULL)
            err_fatal_quick(__func__, "out of memory allocating bam1_t for meth record");
        /* `bns` here is the ORIGINAL bns under --meth (mem_aln_bns()); pair
         * it with the original pac global for the XM:Z reference window. */
        if (meth_mem_aln_to_bam(b, opt, bns, g_meth_orig_pac, s, n, list, which, m_) != 0) {
            bam_writer_free(b);
            err_fatal_quick(__func__, "%smeth BAM conversion failed for read \"%s\"", opt->source, s->name);
        }
        bam_writer_bseq_push(s, b);
        return;
    }
    if (opt->bam_mode) {
        if (bam_writer_push_aln(s, opt, bns, n, list, which, m_) != 0)
            err_fatal_quick(__func__, "%sBAM conversion failed for read \"%s\"", opt->source, s->name);
        return;
    }

    int i, l_name;
    mem_aln_t ptmp = list[which], *p = &ptmp, mtmp, *m = 0; // make a copy of the alignment to convert

    if (m_) mtmp = *m_, m = &mtmp;
    // set flag
    p->flag |= m? 0x1 : 0; // is paired in sequencing
    p->flag |= p->rid < 0? 0x4 : 0; // is mapped
    p->flag |= m && m->rid < 0? 0x8 : 0; // is mate mapped
    if (p->rid < 0 && m && m->rid >= 0) // copy mate to alignment
        p->rid = m->rid, p->pos = m->pos, p->is_rev = m->is_rev, p->n_cigar = 0;
    if (m && m->rid < 0 && p->rid >= 0) // copy alignment to mate
        m->rid = p->rid, m->pos = p->pos, m->is_rev = p->is_rev, m->n_cigar = 0;
    p->flag |= p->is_rev? 0x10 : 0; // is on the reverse strand
    p->flag |= m && m->is_rev? 0x20 : 0; // is mate on the reverse strand
    /* --alt-project primary leaves out every ALT contig; a record or mate still
     * naming one is an aligner bug, not output to write. */
    if (opt->alt_project_primary &&
        ((p->rid >= 0 && bns->anns[p->rid].is_alt) || (m && m->rid >= 0 && bns->anns[m->rid].is_alt)))
        err_fatal_quick(__func__, "--alt-project primary: read \"%s\" would name an ALT contig", s->name);

    /* ─── Pre-size kstring once for the worst-case record length, then use
     * unsafe (no-realloc, no-bound-check) writes throughout. The estimate
     * covers: QNAME + FLAG + RNAME + POS + MAPQ + CIGAR + mate fields +
     * SEQ + QUAL + tags + headers; rare overflow falls back to ks_resize.
     */
    l_name = (int)strlen(s->name);
    /* Cache lengths that are needed both for pre-sizing and for the actual
     * unsafe writes below, so each string is measured exactly once per record:
     *   - md_len   : MD:Z string (SAM-A16)
     *   - rname_len: RNAME contig name (SAM-A14)
     *   - rnext_len: RNEXT contig name (SAM-A14)
     * Each is only *used* at its write site under the same guard that makes it
     * hold a real strlen here, so the cached value is byte-identical to the
     * strlen kputs_u() would have recomputed. */
    size_t md_len = 0;
    if (p->n_cigar && opt->md_mode != MEM_MD_NONE) // --md none: no MD after the CIGAR
        md_len = strlen((const char*)(p->cigar + p->n_cigar));
    /* RNAME/RNEXT contig names can be very long (T2T-style assemblies).
     * Mate CIGAR (MC:Z) is also written via add_cigar(). */
    size_t rname_len = (p->rid >= 0) ? bns_name_len(bns, p->rid) : 1;
    size_t rnext_len = (m && m->rid >= 0 && m->rid != p->rid)
                       ? bns_name_len(bns, m->rid) : 1;
    {
        size_t comm_len = s->comment ? strlen(s->comment) : 0;
        size_t anno_len = ((opt->flag & MEM_F_REF_HDR) && p->rid >= 0
                           && bns->anns[p->rid].anno && bns->anns[p->rid].anno[0])
                          ? strlen(bns->anns[p->rid].anno) : 0;
        size_t xl_len = p->alt_source_rid_plus1 > 0 && !(p->flag & 4)
                      ? bns_name_len(bns, p->alt_source_rid_plus1 - 1) + 6 : 0;
        size_t oa_len = p->OA ? strlen(p->OA) + 6 : 0;
        size_t xa_len   = p->XA ? strlen(p->XA) : 0;
        size_t rg_len   = opt->rg_id[0] ? strlen(opt->rg_id) : 0;
        size_t mate_cigar_len = (m && m->n_cigar) ? (size_t)m->n_cigar * 16 : 0;
        /* SA:Z worst case (only emitted when n>1 and there are other primary
         * hits, but priced unconditionally so the local ks_resize at the
         * SA:Z site can be dropped — single resize keeps the unsafe-fast
         * write invariant for the post-SA:Z tags (XA, HN, comment, XR:Z). */
        size_t sa_need = 16;
        for (int j = 0; j < n; ++j) {
            if (j == which || (list[j].flag&0x100)) continue;
            sa_need += bns_name_len(bns, list[j].rid) + 32 + list[j].n_cigar * 16;
        }
        size_t need = (size_t)l_name
                    + (size_t)s->l_seq * 2     /* SEQ + QUAL */
                    + (size_t)p->n_cigar * 16  /* primary CIGAR */
                    + mate_cigar_len           /* MC:Z mate CIGAR */
                    + rname_len + rnext_len    /* RNAME + RNEXT */
                    + md_len + xa_len + xl_len + oa_len + rg_len + comm_len + anno_len
                    + sa_need                  /* SA:Z (multi-supp) */
                    + 256;                      /* slack for ints + tags
                                                 * (incl. pa:f:, bounded by
                                                 * BWA_PA_TEXT_MAX) */
        ks_resize(str, str->l + need);
    }

    // print up to CIGAR
    kputsn_u(s->name, l_name, str); kputc_u('\t', str); // QNAME
    kputw_u((p->flag&0xffff) | (p->flag&0x10000? 0x100 : 0), str); kputc_u('\t', str); // FLAG
    if (p->rid >= 0) { // with coordinate
        kputsn_u(bns->anns[p->rid].name, (int)rname_len, str); kputc_u('\t', str); // RNAME
        kputl_u(p->pos + 1, str); kputc_u('\t', str); // POS
        kputw_u(p->mapq, str); kputc_u('\t', str); // MAPQ
        // modification from v17
        add_cigar(opt, p, str, which);
    } else kputsn_u("*\t0\t0\t*", 7, str); // without coordinte
    kputc_u('\t', str);

    // print the mate position if applicable
    if (m && m->rid >= 0) {
        if (p->rid == m->rid) kputc_u('=', str);
        else kputsn_u(bns->anns[m->rid].name, (int)rnext_len, str);
        kputc_u('\t', str);
        kputl_u(m->pos + 1, str); kputc_u('\t', str);
        if (p->rid == m->rid) {
            int64_t p0 = p->pos + (p->is_rev? get_rlen(p->n_cigar, p->cigar) - 1 : 0);
            int64_t p1 = m->pos + (m->is_rev? get_rlen(m->n_cigar, m->cigar) - 1 : 0);
            if (m->n_cigar == 0 || p->n_cigar == 0) kputc_u('0', str);
            else kputl_u(-(p0 - p1 + (p0 > p1? 1 : p0 < p1? -1 : 0)), str);
        } else kputc_u('0', str);
    } else kputsn_u("*\t0\t0", 5, str);
    kputc_u('\t', str);

    // print SEQ and QUAL — SIMD via NEON tbl1q_u8 byte LUT.
    // Secondary alignments carry no SEQ and QUAL, and an empty read has none:
    // both are written "*" (as --bam does), never as an empty column.
    if ((p->flag & 0x100) || s->l_seq == 0) {
        kputsn_u("*\t*", 3, str);
    } else if (!p->is_rev) { // forward strand
        int qb = 0, qe = s->l_seq;
        if (p->n_cigar && which && !(opt->flag&MEM_F_SOFTCLIP) && !p->is_alt) {
            if ((p->cigar[0]&0xf) == 4 || (p->cigar[0]&0xf) == 3) qb += p->cigar[0]>>4;
            if ((p->cigar[p->n_cigar-1]&0xf) == 4 || (p->cigar[p->n_cigar-1]&0xf) == 3) qe -= p->cigar[p->n_cigar-1]>>4;
        }
        const int n_seq = qe - qb;
        sam_encode_seq_fwd(str->s + str->l, (const uint8_t*)(s->seq + qb), n_seq);
        str->l += n_seq;
        kputc_u('\t', str);
        if (s->qual) {
            memcpy(str->s + str->l, s->qual + qb, (size_t)n_seq);
            str->l += n_seq;
        } else kputc_u('*', str);
    } else { // reverse strand
        int qb = 0, qe = s->l_seq;
        if (p->n_cigar && which && !(opt->flag&MEM_F_SOFTCLIP) && !p->is_alt) {
            if ((p->cigar[0]&0xf) == 4 || (p->cigar[0]&0xf) == 3) qe -= p->cigar[0]>>4;
            if ((p->cigar[p->n_cigar-1]&0xf) == 4 || (p->cigar[p->n_cigar-1]&0xf) == 3) qb += p->cigar[p->n_cigar-1]>>4;
        }
        const int n_seq = qe - qb;
        sam_encode_seq_rev(str->s + str->l, (const uint8_t*)(s->seq + qb), n_seq);
        str->l += n_seq;
        kputc_u('\t', str);
        if (s->qual) {
            sam_encode_qual_rev(str->s + str->l, (const char*)(s->qual + qb), n_seq);
            str->l += n_seq;
        } else kputc_u('*', str);
    }

    // print optional tags
    const size_t tags_beg = str->l;  // the TAB before the first tag
    if (p->n_cigar) {
        kputsn_u("\tNM:i:", 6, str); kputw_u(p->NM, str);
        if (opt->md_mode != MEM_MD_NONE) {
            kputsn_u("\tMD:Z:", 6, str); kputsn_u((char*)(p->cigar + p->n_cigar), (int)md_len, str);
        }
    }
    if (m && m->n_cigar) { kputsn_u("\tMC:Z:", 6, str); add_cigar(opt, m, str, which); }
    if (m && opt->compat->emit_mq) { kputsn_u("\tMQ:i:", 6, str); kputw_u(m->mapq, str); }
    if (p->score >= 0) { kputsn_u("\tAS:i:", 6, str); kputw_u(p->score, str); }
    if (p->sub >= 0) { kputsn_u("\tXS:i:", 6, str); kputw_u(p->sub, str); }
    if (opt->rg_id[0]) { kputsn_u("\tRG:Z:", 6, str); kputs_u(opt->rg_id, str); }
    if (!(p->flag & 0x100)) { // not multi-hit
        for (i = 0; i < n; ++i)
            if (i != which && !(list[i].flag&0x100)) break;
        if (i < n) { // there are other primary hits; output them
            /* SA:Z capacity is reserved in the outer pre-size above. */
            kputsn_u("\tSA:Z:", 6, str);
            for (i = 0; i < n; ++i) {
                const mem_aln_t *r = &list[i];
                int k;
                if (i == which || (r->flag&0x100)) continue;
                kputsn_u(bns->anns[r->rid].name, (int)bns_name_len(bns, r->rid), str); kputc_u(',', str);
                kputl_u(r->pos+1, str); kputc_u(',', str);
                kputc_u("+-"[r->is_rev], str); kputc_u(',', str);
                for (k = 0; k < r->n_cigar; ++k) {
                    kputw_u(r->cigar[k]>>4, str); kputc_u("MIDSH"[r->cigar[k]&0xf], str);
                }
                kputc_u(',', str); kputw_u(r->mapq, str);
                kputc_u(',', str); kputw_u(r->NM, str);
                kputc_u(';', str);
            }
        }
        if (p->alt_sc > 0) {
            /* Shared with the --bam and --meth writers so the three cannot
             * drift again; see bwa_format_pa_value. The token is at most
             * BWA_PA_TEXT_MAX-1 bytes, covered by the tag slack in the
             * pre-size above, so the unsafe writes stay in bounds. */
            char pa[BWA_PA_TEXT_MAX];
            const int pa_len = bwa_format_pa_value(pa, p->score, p->alt_sc);
            kputsn_u("\tpa:f:", 6, str); kputsn_u(pa, pa_len, str);
        }
    }

    /* -u adds each hit's score and MAPQ to the list and, as in bwa, names it XB. */
    if (p->alt_source_rid_plus1 > 0 && !(p->flag & 4)) {
        kputsn_u("\tXL:Z:", 6, str);
        kputsn_u(bns->anns[p->alt_source_rid_plus1 - 1].name, (int)bns_name_len(bns, p->alt_source_rid_plus1 - 1), str);
    }
    if (p->OA) { kputsn_u("\tOA:Z:", 6, str); kputs_u(p->OA, str); }
    if (p->XA) { kputsn_u((opt->flag & MEM_F_XB)? "\tXB:Z:" : "\tXA:Z:", 6, str); kputs_u(p->XA, str); }
    if (p->HN >= 0 && opt->compat->emit_hn) { kputsn_u("\tHN:i:", 6, str); kputw_u(p->HN, str); }

    /* Suppressed under --meth: that mode repurposes XR:Z for the Bismark
     * read-conversion direction (see docs/src/methylation/tags.md). */
    const bool ref_xr = (opt->flag&MEM_F_REF_HDR) && !opt->meth_mode && p->rid >= 0
                        && bns->anns[p->rid].anno != 0 && bns->anns[p->rid].anno[0] != 0;
    if (s->comment) {
        /* -C: a comment tag (XX:T:value, the value may be empty) that the aligner
         * also writes on this record (a stale NM:i:5 after the aligner's NM) is
         * left out, as --bam does; SAM allows each tag once. Every other token,
         * tag or not, is copied verbatim. */
        const size_t tags_end = str->l;
        for (const char *t = s->comment, *e;; t = e + 1) {
            e = t + strcspn(t, "\t");
            const bool is_tag = e - t >= 5 && t[2] == ':' && t[4] == ':';
            if (!is_tag || !((ref_xr && t[0] == 'X' && t[1] == 'R')
                             || sam_has_tag(str->s + tags_beg, str->s + tags_end, t))) {
                kputc_u('\t', str); kputsn_u(t, (int)(e - t), str);
            }
            if (!*e) break;
        }
    }
    if (ref_xr) {
        int tmp;
        kputsn_u("\tXR:Z:", 6, str);
        tmp = (int)str->l;
        kputs_u(bns->anns[p->rid].anno, str);
        for (i = tmp; i < (int)str->l; ++i) // replace TAB in the comment to SPACE
            if (str->s[i] == '\t') str->s[i] = ' ';
    }
    kputc_u('\n', str);
    str->s[str->l] = 0;  /* single trailing NUL — unsafe writers skipped this */
}

/* Does this region's CIGAR/NM/MD regeneration run in NATIVE (--meth) mode?
 *
 * One predicate, because it selects THREE things at once and they must never
 * disagree: the query bases (original vs projected), the scoring matrix
 * (per-hypothesis asymmetric vs symmetric), and the NM predicate
 * (matrix-derived vs literal; MD is literal either way). A caller that
 * satisfies two of the three inputs but not the third silently produces a
 * record with the OTHER tag semantics and
 * no diagnostic — which is exactly how XA:Z sub-entries ended up reporting
 * conversion-counting NM alongside a conversion-hiding primary (fixed by
 * threading meth_orig_query through mem_gen_alt). Keeping the decision in one
 * named place is what makes that class of mistake reviewable.
 *
 * On the `meth_hypothesis >= 0` term: for a MAPPED region under --meth this is
 * always true, so the term is defensive rather than a real branch.
 *   - Chain seeds that cannot be remapped to an OT/OB hypothesis are DROPPED,
 *     not carried with -1 (mem_chain_seeds -> meth_seed_to_orig returns
 *     non-zero and the seed is skipped).
 *   - meth_orig_bns is NULL only if the reference prefix overflowed PATH_MAX,
 *     which warns loudly at startup.
 *   - Every mem_matesw call site passes `opt->meth_mode ? i : -1`, so a rescued
 *     mate under --meth inherits 0 or 1, never -1.
 * Were it ever false, the fallback is still self-consistent rather than mixed:
 * the symmetric opt->mat has every off-diagonal at -b < 0 (--meth rejects
 * -B 0), so the matrix-derived and literal NM predicates agree on it. */
static int mem_use_native_regen(const mem_opt_t *opt, const mem_alnreg_t *ar,
                                const char *meth_orig_query)
{
    return opt->meth_mode && meth_orig_query != NULL && ar->meth_hypothesis >= 0;
}

/* The key of a region's global alignment (mem_reg2aln_global): everything it reads
 * that can differ between two regions of one read -- the query window, the strand,
 * the reference length and forward-strand start (whose bases mem_core_key_equal
 * compares), the true score and band that set the DP band and the retry loop, the
 * --alt-project band floor of a lifted region, and the --meth hypothesis that
 * picks the matrix. The read itself and `opt` are the same for every region of
 * one mem_gen_alt call, so they are not part of it. Under --meth-context cpg the CpG labels of the window also read the bases
 * beyond it, which this key does not cover, so mem_gen_alt does not key a hit
 * that regenerates on labels. */
int mem_core_key(const bntseq_t *bns, const mem_alnreg_t *ar, mem_core_key_t *k)
{
    const int64_t l_pac = bns->l_pac;
    // the geometry bwa_gen_cigar4 aligns: a non-empty window on one strand
    if (!(ar->rb >= 0 && ar->rb < ar->re && ar->re <= (l_pac << 1) && !(ar->rb < l_pac && ar->re > l_pac))) return 0;
    k->qb = ar->qb; k->qe = ar->qe;
    k->rev = ar->rb >= l_pac;
    k->truesc = ar->truesc; k->w = ar->w;
    k->hyp = ar->meth_hypothesis;
    k->alt_bw = ar->alt_bw;
    k->rlen = ar->re - ar->rb;
    k->fb = k->rev ? (l_pac << 1) - ar->re : ar->rb;
    return 1;
}

int mem_core_key_equal(const bntseq_t *bns, const uint8_t *pac, const mem_core_key_t *x, const mem_core_key_t *y)
{
    return x->qb == y->qb && x->qe == y->qe && x->rev == y->rev && x->rlen == y->rlen
        && x->truesc == y->truesc && x->w == y->w && x->hyp == y->hyp && x->alt_bw == y->alt_bw
        && bns_pac_fwd_equal(bns->l_pac, pac, x->fb, y->fb, x->rlen);
}

/* Region ar's global CIGAR, as emission makes it (mem_reg2aln_global; --meth-mapq's
 * mem_meth_blind_rescore reprices the same alignment): the band inferred from its spans and truesc
 * (at least the --alt-project lift floor; see mem_reg2aln_global), capped by its own w past -w,
 * then widened (to at most 4*w) up to twice while the global score stays below truesc - a. q is
 * the region's query span in nt4 codes; on the reverse strand bwa_gen_cigar4 reverses it in place on
 * every call, retries included. */
static uint32_t *mem_reg_global_cigar(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                                      const mem_alnreg_t *ar, const int8_t *mat, int m, uint8_t *q,
                                      int *score, int *n_cigar, int *NM, int nm_from_mat, int want_md)
{
    int i = 0, w2, tmp, last_sc = -(1<<30);
    const int qb = ar->qb, qe = ar->qe;
    const int64_t rb = ar->rb, re = ar->re;
    const int lift_bw = opt->alt_lift != NULL ? (int) ar->alt_bw - 1 : -1;
    tmp = infer_bw(qe - qb, re - rb, ar->truesc, opt->a, opt->o_del, opt->e_del, lift_bw >= 0);
    w2  = infer_bw(qe - qb, re - rb, ar->truesc, opt->a, opt->o_ins, opt->e_ins, lift_bw >= 0);
    w2 = w2 > tmp? w2 : tmp;
    if (bwa_verbose >= 4) fprintf(stderr, "* Band width: inferred=%d, cmd_opt=%d, alnreg=%d\n", w2, opt->w, ar->w);
    if (w2 > opt->w) w2 = w2 < ar->w? w2 : ar->w;
    if (w2 < lift_bw) w2 = lift_bw;
    uint32_t *cigar = 0;
    do {
        free(cigar);
        w2 = w2 < opt->w<<2? w2 : opt->w<<2;
        cigar = bwa_gen_cigar4(mat, m, bns, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, w2, bns->l_pac, pac, qe - qb, q, rb, re, score, n_cigar, NM, nm_from_mat, want_md);
        if (bwa_verbose >= 4) fprintf(stderr, "* Final alignment: w2=%d, global_sc=%d, local_sc=%d\n", w2, *score, ar->truesc);
        if (*score == last_sc || w2 == opt->w<<2) break; // it is possible that global alignment and local alignment give different scores
        last_sc = *score;
        w2 <<= 1;
    } while (++i < 3 && *score < ar->truesc - opt->a);
    return cigar;
}

/* The global alignment step of mem_reg2aln: the CIGAR ops of region `ar` (followed by
 * its MD when want_md) in a->cigar / a->n_cigar, and its NM in *NM.
 * mem_gen_alt reuses this result for every region with an equal mem_core_key: any new
 * input read here that can differ between two regions of one read (a field of `ar`
 * above all) must be added to mem_core_key and mem_core_key_equal. */
static void mem_reg2aln_global(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query, const char *query_, const mem_alnreg_t *ar, const char *meth_orig_query, int want_md, mem_aln_t *a, int *NM)
{
    int i, score;
    const int qb = ar->qb, qe = ar->qe;
    const int64_t rb = ar->rb;
    /* Shallow same-call prefetch of this alignment's CIGAR-emission window,
     * hidden behind the ~dozens of setup instructions below. The emit loops also
     * issue a deeper look-ahead prefetch of the NEXT read/pair's window (see
     * mem_prefetch_cigar_ref callers), so on the hot path this call's window is
     * already resident and this becomes a no-op hit; it still covers callers
     * that reach mem_reg2aln without a look-ahead. Pure hint -> byte-identical. */
    mem_prefetch_cigar_ref(bns, pac, rb);
    /* D3 (--meth, PR-5): output CIGAR/NM/MD must reflect the ORIGINAL read vs the
     * ORIGINAL reference in the original alphabet, so placement and gap shape are
     * expressed in real coordinates and a real (non-converting) SNP stays a
     * mismatch. When `meth_orig_query` is supplied, regen from the original
     * bases; else fall back to the projected `query_` (non-meth path,
     * byte-for-byte identical to legacy). How conversions themselves are treated
     * in NM and MD is governed by the policy note below, not here. */
    const int use_meth_orig = mem_use_native_regen(opt, ar, meth_orig_query);
    const char *regen_query = use_meth_orig ? meth_orig_query : query_;
    /* Reuse a per-thread nt4 scratch instead of a malloc/free per region. The
     * buffer is consumed within this call (copied into a.cigar via the DP), so
     * one live instance per thread is safe; grown to the high-water l_query. */
    static thread_local u8vec_scratch_t t_query;
    if (t_query.v.m < (size_t)l_query) kv_resize(uint8_t, t_query.v, (size_t)l_query);
    uint8_t *query = t_query.v.a;
    /* SAM-A10: only [qb,qe) of `query` is ever read (bwa_gen_cigar2 below is
     * handed &query[qb] with length qe-qb); the encode was over the whole read.
     * Encode only the consumed window — the untouched prefix/suffix are never
     * referenced, so output is byte-identical. */
    for (i = qb; i < qe; ++i) { // convert to the nt4 encoding
        unsigned char ch = (unsigned char) regen_query[i];
        query[i] = nst_nt4_decode(ch, 5);
    }
    /* --alt-project: a region lifted off an ALT contig keeps the ALT alignment's
     * truesc and w, which describe the read against the ALT, not against this
     * primary window. When the ALT's indels inside the window cancel out, the
     * lengths match and the ALT score is high, so infer_bw would certify an
     * ungapped alignment and the read would come out as one <len>M full of false
     * mismatches. So for a lifted region (alt_bw = 1 + its band floor, see
     * mem_alt_project) the equal-length zero-band shortcut is off and the band
     * passed to bwa_gen_cigar4 is at least the floor: the widest diagonal
     * excursion of the ALT's indels in the window. bwa_gen_cigar4 caps the band
     * by read length (bwa_gen_cigar_band); mem_alt_project lifts a region only
     * when that capped band still covers the floor, so the floor holds here.
     * alt_bw is 0 on every other region and is not read without the flag.
     *
     * The retry loop below compares the global score with truesc, which for a
     * lifted region is the ALT score, not one earned on this window; when the
     * primary differs from the ALT the score stays below it and the loop widens
     * the band once more. That costs one extra bwa_gen_cigar4 call for a lifted
     * region whose score the wider band does not change (score == last_sc ends
     * the loop), and never more than the two extra calls the loop allows any
     * region. The band, its floor and the retry loop live in
     * mem_reg_global_cigar. */
    /* D3 (--meth, PR-5): native-alphabet output regen.
     *   - `regen_query` is the ORIGINAL read (meth_orig_query) under --meth, else
     *     the projected read for non-meth (legacy, unchanged).
     *   - `regen_mat` is the per-hypothesis ASYMMETRIC matrix under --meth so the
     *     CIGAR/gap shape matches the asymmetric extension that selected this
     *     region (using the symmetric matrix with the ORIGINAL read would
     *     re-penalize every conversion as a mismatch and can shift gaps); for
     *     non-meth it is the symmetric opt->mat (legacy, unchanged).
     *
     * NOTE (--meth NM/MD-vs-conversion policy): under --meth, NM is derived
     * from `regen_mat`, not from literal base inequality — an aligned (M) column
     * is an edit iff the matrix penalises it (`bwa_gen_cigar3(..., nm_from_mat=1)`);
     * inserted and deleted bases always count, as without --meth. Because
     * the asymmetric matrix never penalises the conversion cell (it scores it
     * as a match under collapsed/genomic and as 0 under neutral;
     * mem_opt_fill_meth_mat), a bisulfite C→T (OT) / G→A (OB) at a
     * ref-C/ref-G is not an edit for NM exactly as it is not for the DP. MD
     * stays literal and lists every reference base the read differs from,
     * conversions included, so CIGAR + SEQ + MD still rebuilds the real
     * reference.
     *
     * Consequences, by design and by scoring mode:
     *   - Conversions never reach NM. A perfectly converted read is NM:i:0
     *     (issue #327), while its MD lists every converted ref-C/ref-G.
     *   - `genomic` frees only the conversion direction, so a real variant in the
     *     opposite direction stays an edit and remains visible in NM.
     *   - `collapsed` (opt-in) frees the mirror cell too, so C/T (and G/A) are fully
     *     interchangeable and real variants in that class are hidden from NM as
     *     well — the documented cost of bwameth-compatible placement.
     *
     * A read alone cannot distinguish a bisulfite C→T from a real C→T SNP; that
     * aliasing is resolved downstream at the pileup, not here. NM therefore
     * reports what the scoring model treats as divergence. NOTE: this makes NM
     * deliberately non-conformant with the SAM spec's "edit distance to the
     * reference" under --meth (the BISCUIT convention: NM excludes conversions,
     * MD is literal; under `collapsed` NM also excludes mirror-direction C/T and
     * G/A variants, which BISCUIT's NM would count), so NM is smaller than the
     * edit count MD + CIGAR imply; the non-meth path is unchanged. */
    /* D3 (--meth, fix): the CIGAR regen must use the SAME strand-adjusted matrix
     * as the extension (see mem_alnreg_t.meth_strand_hyp). ar->rb is final here,
     * so derive is_rev directly (rb in doubled-pac; >= l_pac = reverse) and flip
     * the hypothesis; otherwise reverse-strand reads regen with the wrong matrix
     * and their conversions become CIGAR mismatches / soft-clips. */
    int regen_hyp = ar->meth_hypothesis;
    if (regen_hyp >= 0 && ar->rb >= bns->l_pac) regen_hyp ^= 1;
    /* Under --meth-context cpg the 7-code matrix (regen_m = 7), whose window
     * bwa_gen_cigar4 labels. */
    int regen_m = 5;
    const int8_t *regen_mat = use_meth_orig
        ? meth_model_mat(opt, regen_hyp, &regen_m) : opt->mat;
    a->cigar = mem_reg_global_cigar(opt, bns, pac, ar, regen_mat, regen_m, &query[qb], &score, &a->n_cigar, NM,
                                    use_meth_orig, want_md);
    /* bwa_gen_cigar4 legitimately returns NULL (with n_cigar = 0) on its
     * geometry rejects -- empty query, rb >= re, or a window bridging the
     * forward/reverse strands -- and the CIGAR moves below (and the strlen,
     * when MD is built) would then read through NULL. A valid alnreg cannot produce any of those, so this is a guard on
     * the callee's contract, not an invariant the local control flow
     * establishes; keep it live in every build. */
    xassert(a->cigar != NULL, "bwa_gen_cigar4 returned no CIGAR for a valid region");
    /* query is the reused thread-local nt4 scratch -- no free here. */
}

mem_aln_t mem_reg2aln(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query, const char *query_, const mem_alnreg_t *ar, const char *meth_orig_query, int want_md, int mapq_override)
{
    mem_aln_t a;
    int qb, qe, NM, is_rev, l_MD;
    int64_t pos, rb, re;

    /* --md: a caller's want_md 1 asks for the record's MD, whose form opt->md_mode
     * picks (mem_md_mode is numbered as want_md): none builds none, and the
     * writers, which test the same opt->md_mode, then emit no MD:Z. */
    if (want_md) want_md = opt->md_mode;
    memset(&a, 0, sizeof(mem_aln_t));
    a.HN = -1; // sentinel: HN not computed unless caller fills from mem_gen_alt out_hn
    a.meth_hypothesis = -1; // non-meth default; overwritten below from ar
    if (ar == 0 || ar->rb < 0 || ar->re < 0) { // generate an unmapped record
        a.rid = -1; a.pos = -1; a.flag |= 0x4;
        return a;
    }
    a.meth_hypothesis = ar->meth_hypothesis; // carry hypothesis to the output layer
    qb = ar->qb, qe = ar->qe;
    rb = ar->rb, re = ar->re;
    a.mapq = mapq_override >= 0 ? mapq_override
        : (ar->secondary < 0 ? mem_approx_mapq_se(opt, ar) : 0);
    if (ar->secondary >= 0) a.flag |= 0x100; // secondary alignment
    mem_reg2aln_global(opt, bns, pac, l_query, query_, ar, meth_orig_query, want_md, &a, &NM);
    l_MD = want_md? strlen((char*)(a.cigar + a.n_cigar)) + 1 : 0; // no MD: the moves below carry only the CIGAR
    a.NM = NM;
    pos = bns_depos(bns, rb < bns->l_pac? rb : re - 1, &is_rev);
    a.is_rev = is_rev;
    /* mem_reg2xa_append repeats the squeeze and the clips below on the XA entries'
     * ops, without building a mem_aln_t: a change to either must be made there too
     * (test_xa_regen_reuse.cpp compares the two). They are not shared through a
     * helper because every form tried changed this function's code. */
    if (a.n_cigar > 0) { // squeeze out leading or trailing deletions
        if ((a.cigar[0]&0xf) == 2) {
            pos += a.cigar[0]>>4;
            --a.n_cigar;
            memmove(a.cigar, a.cigar + 1, a.n_cigar * 4 + l_MD);
        } else if ((a.cigar[a.n_cigar-1]&0xf) == 2) {
            --a.n_cigar;
            memmove(a.cigar + a.n_cigar, a.cigar + a.n_cigar + 1, l_MD); // MD needs to be moved accordingly
        }
    }
    if (qb != 0 || qe != l_query) { // add clipping to CIGAR
        int clip5, clip3;
        clip5 = is_rev? l_query - qe : qb;
        clip3 = is_rev? qb : l_query - qe;
        uint32_t *cigar_new = (uint32_t*) realloc(a.cigar, 4 * (a.n_cigar + 2) + l_MD);
        xassert(cigar_new != NULL, "out of memory: a.cigar");
        a.cigar = cigar_new;
        if (clip5) {
            memmove(a.cigar+1, a.cigar, a.n_cigar * 4 + l_MD); // make room for 5'-end clipping
            a.cigar[0] = clip5<<4 | 3;
            ++a.n_cigar;
        }
        if (clip3) {
            memmove(a.cigar + a.n_cigar + 1, a.cigar + a.n_cigar, l_MD); // make room for 3'-end clipping
            a.cigar[a.n_cigar++] = clip3<<4 | 3;
        }
    }
    /* SAM-A9: the region already carries its rid and bns_pos2rid(bns, pos) is
     * provably equal to it (the original code asserted exactly this). Use the
     * known value rather than recomputing. Output is byte-identical:
     * a.rid == ar->rid == old bns_pos2rid result.
     *
     * The equality is kept as a cross-check, but opt-in rather than under a
     * bare `assert`. Nothing in this build system defines NDEBUG, so an assert
     * here is live in every shipped binary -- meaning the recompute this
     * optimization exists to avoid ran on every emitted alignment, and the
     * saving the comment claimed was never realized anywhere. Enable with
     *   make EXTRA_CXXFLAGS=-DBWA_MEM3_DEBUG_RID_CHECK */
    a.rid = ar->rid;
#ifdef BWA_MEM3_DEBUG_RID_CHECK
    assert(a.rid == bns_pos2rid(bns, pos));
#endif
    a.pos = pos - bns->anns[a.rid].offset;
    a.score = ar->score; a.sub = mem_max_sub(ar);
    a.is_alt = ar->is_alt; a.alt_sc = ar->alt_sc;
    if (opt->alt_lift && ar->alt_bw) a.alt_source_rid_plus1 = ar->alt_source_rid + 1;
    return a;
}

int mem_reg2aln_core(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query,
                     const char *query, const mem_alnreg_t *ar, const char *meth_orig_query,
                     std::vector<uint32_t> *ops)
{
    mem_aln_t a;
    int NM;
    a.cigar = 0; a.n_cigar = 0;
    mem_reg2aln_global(opt, bns, pac, l_query, query, ar, meth_orig_query, /*want_md=*/0, &a, &NM);
    ops->insert(ops->end(), a.cigar, a.cigar + a.n_cigar);
    free(a.cigar);
    return NM;
}

void mem_reg2xa_append(const mem_opt_t *opt, const bntseq_t *bns, int l_query, const mem_alnreg_t *ar,
                       const uint32_t *ops, int n_ops, int NM, kstring_t *xs)
{
    /* mem_reg2aln's steps after the global alignment, on the ops in place: the
     * end-deletion squeeze (a leading D moves the position), the 5'/3' soft clips
     * in output order, and the position on the contig. A copy of mem_reg2aln's:
     * keep the two in step. */
    int is_rev, k;
    int64_t pos = bns_depos(bns, ar->rb < bns->l_pac ? ar->rb : ar->re - 1, &is_rev);
    if (n_ops > 0) {
        if ((ops[0] & 0xf) == 2) pos += ops[0] >> 4, ++ops, --n_ops;
        else if ((ops[n_ops - 1] & 0xf) == 2) --n_ops;
    }
    int clip5 = 0, clip3 = 0;
    if (ar->qb != 0 || ar->qe != l_query) {
        clip5 = is_rev ? l_query - ar->qe : ar->qb;
        clip3 = is_rev ? ar->qb : l_query - ar->qe;
    }
    const int rid = ar->rid;
    pos -= bns->anns[rid].offset;
    /* Reserve the entry's worst case once (the name; ",", strand, a signed
     * 20-digit POS and ","; then per op, clips included, 10 digits and a letter;
     * ",", an 11-char NM; under -u two more ",<11 chars>"; ";" and the NUL), then
     * write without bound checks. */
    const size_t name_len = bns_name_len(bns, rid);
    ks_resize(xs, xs->l + name_len + 24 + (size_t)(n_ops + 2) * 11 + 12 + 24 + 2);
    xassert(xs->s != NULL, "out of memory: XA tag"); /* ks_resize does not report a failed realloc */
    kputsn_u(bns->anns[rid].name, (int)name_len, xs);
    kputc_u(',', xs); kputc_u("+-"[is_rev], xs); kputl_u(pos + 1, xs);
    kputc_u(',', xs);
    if (clip5) { kputw_u(clip5, xs); kputc_u('S', xs); }
    for (k = 0; k < n_ops; ++k) {
        kputw_u(ops[k] >> 4, xs);
        kputc_u("MIDSHN"[ops[k] & 0xf], xs);
    }
    if (clip3) { kputw_u(clip3, xs); kputc_u('S', xs); }
    kputc_u(',', xs); kputw_u(NM & 0x3fffff, xs); /* as mem_aln_t's 22-bit NM field held it */
    if (opt->flag & MEM_F_XB) {
        /* mem_reg2aln's MAPQ, and no read of csub for `sub`, which an entry does not print:
         * the MAPQ notes a pending csub where it depends on it. */
        const int mapq = ar->secondary < 0 ? mem_approx_mapq_se(opt, ar) : 0;
        kputc_u(',', xs); kputw_u(ar->score, xs);
        kputc_u(',', xs); kputw_u(mapq, xs);
    }
    kputc_u(';', xs);
    xs->s[xs->l] = 0;
}

/*****************************
 * Basic hit->SAM conversion *
 *****************************/

/* Infer the DP band width needed to realize an alignment of the given lengths and score.
 *
 * The l1 == l2 early-return is the load-bearing ungapped-CIGAR fast path. On an equal-length
 * window, closing any gap requires a balanced insertion + deletion (two gaps), so the guard
 * returns a zero band whenever the score deficit (l1*a - score) is below the implemented
 * two-gap threshold 2*(q + r - a): no balanced indel could recover that deficit, so the
 * optimal alignment is provably gap-free and a zero band suffices. Emission (mem_reg2aln)
 * feeds that 0 to bwa_gen_cigar3, which then takes bwa.cpp's no-DP equal-length block and
 * emits a single <len>M with no ksw_global2 fill or traceback. This shortcut is what makes the
 * common ungapped case skip the banded DP; keep it. (bwa_gen_cigar3 also reaches that block, for
 * a non-zero band, when bwa_cert_band certifies a zero band, or certifies the diagonal at
 * a band above 0 (diag_ok); see bwa.cpp and cigar_cert.cpp.)
 * no_ungapped_shortcut turns the early return off for a region whose `score` was
 * not earned on this window (a --alt-project lifted region; see mem_reg2aln_global). */
static inline int infer_bw(int l1, int l2, int score, int a, int q, int r, int no_ungapped_shortcut)
{
    int w;
    if (!no_ungapped_shortcut && l1 == l2 && l1 * a - score < (q + r - a)<<1) return 0; // to get equal alignment length, we need at least two gaps
    w = ((double)((l1 < l2? l1 : l2) * a - score - q) / r + 2.);
    if (w < abs(l1 - l2)) w = abs(l1 - l2);
    return w;
}

/* --meth-mapq conversion-blind (mem_meth_mapq): the MAPQ a read would get with the mirror cell
 * (read C x reference T on the C->T strand, read G x reference A on the G->A strand) free, at the
 * same penalties, computed on a copy of its regions after their selection; see
 * docs/src/methylation/flags.md (--meth-mapq). */

/* The strand-adjusted hypothesis a region is scored with (as mem_reg2aln_global regenerates it):
 * 1 frees reference C x read T, 0 reference G x read A; -1 for a non-meth region. */
static inline int meth_blind_region_hyp(const bntseq_t *bns, const mem_alnreg_t *ar)
{
    int h = ar->meth_hypothesis;
    if (h >= 0 && ar->rb >= bns->l_pac) h ^= 1;
    return h;
}

void mem_meth_blind_prefix(const char *orig, int l_query, std::vector<int> *pc, std::vector<int> *pg,
                           std::vector<uint8_t> *query)
{
    pc->assign(l_query + 1, 0);
    pg->assign(l_query + 1, 0);
    query->resize(l_query);
    for (int i = 0; i < l_query; ++i) {
        const unsigned char b = nst_nt4_decode((unsigned char)orig[i], 5);
        (*query)[i] = b;
        (*pc)[i + 1] = (*pc)[i] + (b == 1);
        (*pg)[i + 1] = (*pg)[i] + (b == 2);
    }
}

/* Whether region ar is certainly gap-free, as mem_reg2aln_global decides it (infer_bw == 0 under
 * both gap penalties): equal spans and too few differences for two gaps. An equal-span region
 * can still hold an insertion and a deletion, so equal spans alone do not say it. */
static inline bool meth_blind_ungapped(const mem_opt_t *opt, const mem_alnreg_t *ar)
{
    const int ql = ar->qe - ar->qb;
    const int64_t rl = ar->re - ar->rb;
    // a --alt-project lifted region: emission turns the shortcut off (mem_reg_global_cigar)
    if (ql != rl || (opt->alt_lift != NULL && ar->alt_bw > 0)) return false;
    return infer_bw(ql, (int)rl, ar->truesc, opt->a, opt->o_del, opt->e_del, 0) == 0
        && infer_bw(ql, (int)rl, ar->truesc, opt->a, opt->o_ins, opt->e_ins, 0) == 0;
}

int mem_meth_blind_bound(const mem_opt_t *opt, const bntseq_t *bns, const std::vector<int> &pc,
                         const std::vector<int> &pg, const mem_alnreg_t *ar)
{
    const int h = meth_blind_region_hyp(bns, ar);
    const int l_query = (int)pc.size() - 1;
    if (h < 0 || ar->qb < 0 || ar->qe > l_query || ar->qe <= ar->qb) return 0;
    const std::vector<int> &p = h ? pc : pg; // the read base of the mirror cell: C, or G
    const int in_span = p[ar->qe] - p[ar->qb];
    /* A region, gapped or not, can also extend past its span once a mirror cell is free
     * (mem_meth_blind_rescore): at most a+b per mirror-able base out there, plus a match for every
     * base it then covers. With no mirror-able base outside the span the extension scores as the
     * genomic one did. */
    const int outside = p[l_query] - in_span;
    return (in_span + outside) * (opt->a + opt->b) + (outside ? opt->a * (ar->qb + l_query - ar->qe) : 0);
}

void mem_meth_blind_rescore(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                            int l_query, const uint8_t *query, mem_alnreg_t *ar)
{
    const int h = meth_blind_region_hyp(bns, ar);
    if (h < 0 || query == NULL || ar->qe <= ar->qb || ar->re <= ar->rb || l_query <= 0) return;
    int m = 5;
    const int8_t *gen = meth_model_mat(opt, h, &m);
    if (m != 5) return; // --meth-context cpg: refused with em-seq, so never here
    const int ref_m = h ? 3 : 0, read_m = h ? 1 : 2; // the mirror cell: T x C, or A x G
    int8_t mf[25];
    memcpy(mf, gen, sizeof mf);
    mf[ref_m * 5 + read_m] = (int8_t)opt->a;
    const int64_t l_pac = bns->l_pac;
    static thread_local u8vec_scratch_t t_ref;
    int gain = 0;
    if (meth_blind_ungapped(opt, ar)) {
        /* Ungapped, on the region's diagonal. Its score is a local maximum, which its span can run
         * past (an extension taken to the read end keeps the maximum as its score), so the path it
         * scores is its span unless it was taken past its peak (the running genomic sum from qb
         * peaks at the score while the whole span's sum is less): then only up to that peak. The
         * mirror mismatches on that path gain a+b each, and freed, the path may run on past it,
         * within the read and the region's contig: the best mirror-free extension on each side,
         * less what the genomic one already earned; or a freed seed may anchor the best
         * mirror-free stretch of the diagonal, where the genomic path was held to a worse one. */
        const int64_t rb0 = ar->rb - ar->qb; // the reference position of read base 0
        int64_t rb = rb0 < 0 ? 0 : rb0, re = rb0 + l_query;
        int rid = -1;
        bns_fetch_bounds(bns, &rb, ar->rb, &re, &rid); // the region's contig and strand
        if (rb > ar->rb || re < ar->re) return;
        if (t_ref.v.m < (size_t)(re - rb)) kv_resize(uint8_t, t_ref.v, (size_t)(re - rb));
        uint8_t *ref = t_ref.v.a;
        int64_t len = 0;
        bns_get_seq_into(l_pac, pac, rb, re, ref, &len);
        if (len != re - rb) return;
        auto at = [&](int i) -> int { return (int)(rb0 + i - rb); }; // ref index of read base i
        auto inside = [&](int i) { const int64_t t = rb0 + i; return t >= rb && t < re; };
        int run = 0, peak = INT_MIN, q1 = ar->qb;
        for (int i = ar->qb; i < ar->qe; ++i) {
            run += gen[ref[at(i)] * 5 + query[i]];
            if (run > peak) { peak = run; q1 = i; }
        }
        const int q0 = ar->qb;
        // only a span taken past its peak to the read end (the peak is the score, the whole span's
        // sum is not) leaves cells out of its score
        if (run == ar->score || peak != ar->score) q1 = ar->qe - 1;
        int n_mirror = 0;
        for (int i = q0; i <= q1; ++i) n_mirror += ref[at(i)] == ref_m && query[i] == read_m;
        // the best mirror-free extension on each side (left, right), and what the genomic one past
        // the core already earned (gleft, gright), which is in the score: credit only what freeing
        // the mirror cell adds to it
        // (lq, rq: where each mirror-free extension peaks, the read base it then reaches)
        int left = 0, right = 0, gleft = 0, gright = 0, grun = 0, lq = ar->qb, rq = ar->qe - 1;
        run = 0;
        for (int i = q0 - 1; i >= 0 && inside(i); --i) {
            const int c = ref[at(i)] * 5 + query[i];
            run += mf[c], grun += gen[c];
            if (run > left) left = run, lq = i;
            if (grun > gleft) gleft = grun;
        }
        run = grun = 0;
        for (int i = q1 + 1; i < l_query && inside(i); ++i) {
            const int c = ref[at(i)] * 5 + query[i];
            run += mf[c], grun += gen[c];
            if (run > right) right = run, rq = i > rq ? i : rq;
            if (grun > gright) gright = grun;
        }
        // and the best mirror-free stretch of the diagonal (within the read and the contig), which a
        // freed seed can anchor where the genomic path was held to a worse one ([bq0, bq1])
        int best = 0, bq0 = 0, bq1 = -1;
        run = 0;
        for (int i = 0, st = 0; i < l_query; ++i) {
            if (!inside(i)) { run = 0, st = i + 1; continue; }
            run += mf[ref[at(i)] * 5 + query[i]];
            if (run < 0) run = 0, st = i + 1;
            if (run > best) best = run, bq0 = st, bq1 = i;
        }
        const int path = (opt->a + opt->b) * n_mirror + (left - gleft) + (right - gright);
        gain = path > best - ar->score ? path : best - ar->score;
        // the span the raised score is taken over, so that MAPQ's identity reads it on its own span
        if (gain > 0) {
            int nqb = lq, nqe = rq + 1;
            if (path < best - ar->score) nqb = bq0, nqe = bq1 + 1;
            ar->qb = nqb, ar->qe = nqe, ar->rb = rb0 + nqb, ar->re = rb0 + nqe;
        }
    } else {
        /* Gapped: the mirror mismatches on the region's genomic alignment (its CIGAR, as emission
         * makes it: mem_reg_global_cigar), a+b each, and, as in the gap-free case, what the path
         * then gains by running on past where the genomic one stopped: on the diagonal of its
         * first cell to the left, past its peak and then on the diagonal of its last cell to the
         * right, within the read and the region's contig. */
        const int ql = ar->qe - ar->qb;
        const int64_t rl = ar->re - ar->rb;
        int64_t lo = ar->rb - ar->qb, hi = ar->re + (l_query - ar->qe);
        if (lo < 0) lo = 0;
        int rid = -1;
        bns_fetch_bounds(bns, &lo, ar->rb, &hi, &rid); // the region's contig and strand
        if (lo > ar->rb || hi < ar->re) return;
        if (t_ref.v.m < (size_t)(hi - lo)) kv_resize(uint8_t, t_ref.v, (size_t)(hi - lo));
        uint8_t *win = t_ref.v.a;
        int64_t len = 0;
        bns_get_seq_into(l_pac, pac, lo, hi, win, &len);
        if (len != hi - lo) return;
        const uint8_t *ref = win + (ar->rb - lo); // the region's reference span
        int score, n_cigar = 0, NM;
        // bwa_gen_cigar4 reverses its query in place on the reverse strand: give it a copy
        static thread_local std::vector<uint8_t> span;
        span.assign(query + ar->qb, query + ar->qe);
        uint32_t *cigar = mem_reg_global_cigar(opt, bns, pac, ar, gen, 5, span.data(), &score, &n_cigar, &NM, 1, 0);
        if (cigar == NULL) return;
        /* The alignment's columns in read order (on the reverse strand the CIGAR is over both
         * sequences reversed; bwa_gen_cigar4), each with its genomic and mirror-free score (a
         * gap's penalty on its first column) and whether it is a mirror mismatch. As in the
         * ungapped case, only the mirror mismatches on the path the score was taken from count:
         * all of them, unless the alignment was taken past its peak (the running score peaks at
         * the score). */
        const bool rev = ar->rb >= l_pac;
        struct col_t { int gen, mf, mirror; };
        static thread_local std::vector<col_t> cols;
        cols.clear();
        int q = 0, t = 0;
        for (int k = 0; k < n_cigar; ++k) {
            const int op = cigar[k] & 0xf, n = cigar[k] >> 4;
            if (op == 0) {
                for (int j = 0; j < n; ++j, ++q, ++t) {
                    const int qi = rev ? ql - 1 - q : q;
                    const int64_t ti = rev ? rl - 1 - t : t;
                    if (qi < 0 || qi >= ql || ti < 0 || ti >= rl) continue;
                    const int c = ref[ti] * 5 + query[ar->qb + qi];
                    cols.push_back({ gen[c], mf[c], ref[ti] == ref_m && query[ar->qb + qi] == read_m });
                }
            } else if (op == 1) {
                const int pen = -(opt->o_ins + n * opt->e_ins);
                cols.push_back({ pen, pen, 0 });
                q += n;
            } else if (op == 2) {
                const int pen = -(opt->o_del + n * opt->e_del);
                cols.push_back({ pen, pen, 0 });
                t += n;
            } else if (op == 4) q += n;
        }
        free(cigar);
        if (rev) std::reverse(cols.begin(), cols.end());
        const int nc = (int)cols.size();
        int run = 0, peak = INT_MIN, c1 = 0;
        for (int i = 0; i < nc; ++i) {
            run += cols[i].gen;
            if (run > peak) { peak = run; c1 = i; }
        }
        // as in the gap-free case: only an alignment taken past its peak leaves cells out
        if (run == ar->score || peak != ar->score) c1 = nc - 1;
        int n_mirror = 0;
        for (int i = 0; i <= c1 && i < nc; ++i) n_mirror += cols[i].mirror;
        // the best mirror-free extension on each side (left, right), less what the genomic one
        // already earned (gleft, gright), as in the gap-free case
        // (lq: the read base the left extension peaks at; rq: how far past qe the right one does)
        int left = 0, right = 0, gleft = 0, gright = 0, grun = 0, lq = ar->qb, rq = 0;
        run = 0;
        for (int i = ar->qb - 1; i >= 0; --i) {
            const int64_t at = ar->rb - (ar->qb - i);
            if (at < lo) break;
            const int c = win[at - lo] * 5 + query[i];
            run += mf[c], grun += gen[c];
            if (run > left) left = run, lq = i;
            if (grun > gleft) gleft = grun;
        }
        run = grun = 0;
        for (int i = c1 + 1; i < nc; ++i) { // past the peak, then past the span
            run += cols[i].mf, grun += cols[i].gen;
            if (run > right) right = run;
            if (grun > gright) gright = grun;
        }
        for (int i = ar->qe; i < l_query; ++i) {
            const int64_t at = ar->re + (i - ar->qe);
            if (at >= hi) break;
            const int c = win[at - lo] * 5 + query[i];
            run += mf[c], grun += gen[c];
            if (run > right) right = run, rq = i - ar->qe + 1;
            if (grun > gright) gright = grun;
        }
        gain = (opt->a + opt->b) * n_mirror + (left - gleft) + (right - gright);
        // the span the raised score is taken over, so that MAPQ's identity reads it on its own span
        if (gain > 0) {
            ar->rb -= ar->qb - lq, ar->qb = lq;
            ar->qe += rq, ar->re += rq;
        }
    }
    if (gain > 0) { ar->score += gain; ar->truesc += gain; }
}

namespace {
// Resource diagnostics are inert unless the existing projection trace is armed.
struct meth_project_stats_t {
    std::atomic<size_t> reads{0}, snapshots{0}, live{0}, peak{0}, unmatched{0};
    std::atomic<size_t> pairs{0}, rescue_copies{0};
};
meth_project_stats_t meth_project_stats;
bool meth_project_trace_enabled()
{
    static const bool enabled = getenv("BWAMEM3_ALT_PROJECT_TRACE") != NULL;
    return enabled;
}
void meth_project_live_add(size_t bytes)
{
    const size_t live = meth_project_stats.live.fetch_add(bytes, std::memory_order_relaxed) + bytes;
    size_t peak = meth_project_stats.peak.load(std::memory_order_relaxed);
    while (live > peak && !meth_project_stats.peak.compare_exchange_weak(peak, live, std::memory_order_relaxed)) {}
}
void meth_project_count_unmatched()
{
    if (meth_project_trace_enabled())
        meth_project_stats.unmatched.fetch_add(1, std::memory_order_relaxed);
}
} // namespace

void mem_meth_project_record_emission(int flags, int final_uncapped_mapq, bool matched)
{
    if (!matched && final_uncapped_mapq > 0 && !(flags & (0x100 | 0x10000)))
        meth_project_count_unmatched();
}

void mem_meth_project_record_rescues(size_t accepted_copies)
{
    if (!meth_project_trace_enabled()) return;
    meth_project_stats.pairs.fetch_add(1, std::memory_order_relaxed);
    meth_project_stats.rescue_copies.fetch_add(accepted_copies, std::memory_order_relaxed);
}

void mem_meth_project_account_slots(size_t old_count, size_t new_count)
{
    if (!meth_project_trace_enabled()) return;
    if (new_count >= old_count) meth_project_live_add((new_count - old_count) * sizeof(mem_alnreg_v));
    else meth_project_stats.live.fetch_sub((old_count - new_count) * sizeof(mem_alnreg_v), std::memory_order_relaxed);
}

void mem_meth_project_trace_stats(void)
{
    if (!meth_project_trace_enabled()) return;
    const size_t reads = meth_project_stats.reads.load(std::memory_order_relaxed);
    const size_t snapshots = meth_project_stats.snapshots.load(std::memory_order_relaxed);
    const size_t pairs = meth_project_stats.pairs.load(std::memory_order_relaxed);
    const size_t copies = meth_project_stats.rescue_copies.load(std::memory_order_relaxed);
    fprintf(stderr, "[alt-project-trace]\tmeth_source_stats\treads=%zu\tsnapshots=%zu\tfraction=%.6f"
                    "\tlive_bytes=%zu\tpeak_live_bytes=%zu\tunmatched=%zu"
                    "\tsnapshotted_pairs=%zu\trescue_copies=%zu\trescue_copies_per_pair=%.6f\n",
            reads, snapshots, reads ? (double) snapshots / reads : 0.0,
            meth_project_stats.live.load(std::memory_order_relaxed),
            meth_project_stats.peak.load(std::memory_order_relaxed),
            meth_project_stats.unmatched.load(std::memory_order_relaxed),
            pairs, copies, pairs ? (double)copies / pairs : 0.0);
}

void mem_meth_project_batch_begin(const mem_alnreg_v *slots, size_t count)
{
    if (!meth_project_trace_enabled()) return;
    size_t bytes = 0;
    for (size_t i = 0; i < count; ++i)
        if (slots[i].a) bytes += slots[i].n * sizeof(mem_alnreg_t);
    fprintf(stderr, "[alt-project-trace]\tmeth_source_boundary\tsource_live_bytes=%zu\n", bytes);
}

void mem_meth_project_release(mem_alnreg_v *snapshot)
{
    if (snapshot == NULL) return;
    if (snapshot->a && meth_project_trace_enabled())
        meth_project_stats.live.fetch_sub(snapshot->n * sizeof(mem_alnreg_t), std::memory_order_relaxed);
    mem_alnreg_v_free(snapshot);
}

/* Release a snapshot a second capture of the same read replaces (the seed
 * prune's ALT realign), taking the first capture back out of the opt-in
 * projection trace's read and snapshot counts so each read is counted once. The
 * caller installs the replacement. */
static void mem_meth_project_replace(mem_alnreg_v *snapshot)
{
    if (snapshot == NULL) return;
    if (meth_project_trace_enabled()) {
        meth_project_stats.reads.fetch_sub(1, std::memory_order_relaxed);
        if (snapshot->a) meth_project_stats.snapshots.fetch_sub(1, std::memory_order_relaxed);
    }
    mem_meth_project_release(snapshot);
}

void mem_meth_project_capture(const mem_alnreg_v *regions, mem_alnreg_v *snapshot)
{
    xassert(snapshot != NULL && snapshot->a == NULL, "ALT source capture requires an empty slot");
    *snapshot = {};
    if (meth_project_trace_enabled()) meth_project_stats.reads.fetch_add(1, std::memory_order_relaxed);
    bool has_alt = false;
    for (size_t i = 0; i < regions->n; ++i) has_alt |= regions->a[i].is_alt != 0;
    if (!has_alt) return;
    xassert(regions->n <= SIZE_MAX / sizeof(mem_alnreg_t), "ALT source snapshot size overflow");
    snapshot->a = (mem_alnreg_t *) malloc(regions->n * sizeof(mem_alnreg_t));
    xassert(snapshot->a != NULL, "out of memory: ALT source snapshot");
    memcpy(snapshot->a, regions->a, regions->n * sizeof(mem_alnreg_t));
    snapshot->n = snapshot->m = regions->n;
    snapshot->capped = mem_capped_copy(regions->capped);
    if (meth_project_trace_enabled()) {
        meth_project_stats.snapshots.fetch_add(1, std::memory_order_relaxed);
        meth_project_live_add(snapshot->n * sizeof(mem_alnreg_t));
    }
}

void mem_meth_project_regions(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                               const bseq1_t *read, const mem_alnreg_v *snapshot,
                               std::vector<mem_alnreg_t> *out)
{
    out->clear();
    if (snapshot == NULL || snapshot->a == NULL) return;
    xassert(read->meth_orig_seq != NULL, "ALT source shadow requires the original read");
    std::vector<int> pc, pg;
    std::vector<uint8_t> query;
    mem_meth_blind_prefix(read->meth_orig_seq, read->l_seq, &pc, &pg, &query);
    mem_meth_project_regions_prepared(opt, bns, pac, read->l_seq, snapshot, pc, pg, query, out);
}

void mem_meth_project_regions_prepared(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                                       int l_query, const mem_alnreg_v *snapshot,
                                       const std::vector<int> &pc, const std::vector<int> &pg,
                                       const std::vector<uint8_t> &query, std::vector<mem_alnreg_t> *out)
{
    out->clear();
    if (snapshot == NULL || snapshot->a == NULL) return;
    xassert(l_query >= 0 && query.size() == (size_t) l_query
            && pc.size() == query.size() + 1 && pg.size() == pc.size(),
            "ALT source shadow requires prepared original-read arrays");
    out->assign(snapshot->a, snapshot->a + snapshot->n);
    // No real-output thresholds: even a real grouping loser can win in source space.
    for (auto &r : *out)
        if (mem_meth_blind_bound(opt, bns, pc, pg, &r) > 0)
            mem_meth_blind_rescore(opt, bns, pac, l_query, query.data(), &r);
    out->resize(mem_alt_project(opt, bns, (int) out->size(), out->data(), NULL, -1, MEM_ALT_PASS_SHADOW));
    if (opt->alt_project_primary)
        out->resize(mem_alt_drop_unlifted(opt, (int) out->size(), out->data(), NULL, MEM_ALT_PASS_SHADOW));
}

int mem_meth_blind_emitted_mapq(const mem_opt_t *opt, const mem_alnreg_v *v, int j)
{
    const mem_alnreg_t *p = &v->a[j];
    int first = -1; // the region of the first record mem_reg2sam_anchored writes
    for (int k = 0; k < (int) v->n && first < 0; ++k)
        if (mem_reg2sam_emits_region(opt, v, k)) first = k;
    int q = p->secondary < 0 ? mem_approx_mapq_se(opt, p) : 0;
    if (first < 0 || j == first) return q;
    // The supplementary rules of mem_reg2sam_anchored, uncapped.
    const mem_alnreg_t *f = &v->a[first];
    const int q0 = f->secondary < 0 ? mem_approx_mapq_se(opt, f) : 0;
    if (!(opt->flag & MEM_F_KEEP_SUPP_MAPQ) && !p->is_alt && q > q0) q = q0;
    if (opt->supp_rep_hard_cap > 0 && p->secondary < 0 && p->chain_n_hits >= opt->supp_rep_hard_cap) q = 0;
    return q;
}

int mem_meth_project_se_caps(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                              const bseq1_t *read, const mem_alnreg_v *real,
                              const mem_alnreg_v *snapshot, int64_t id, int *cap,
                              uint8_t *placement_matched)
{
    if (!meth_mapq_conversion_blind(opt) || !meth_mapq_blind_len(opt, read->l_seq)) return 0;
    xassert(snapshot != NULL && snapshot->a != NULL && id >= 0, "missing ALT source selection provenance");
    std::vector<mem_alnreg_t> shadow;
    mem_meth_project_regions(opt, bns, pac, read, snapshot, &shadow);
    for (auto &r : shadow) r.sub_n = 0;
    mem_alnreg_v v{shadow.size(), shadow.size(), shadow.data(), snapshot->capped};
    // Independent selection, with the same read ID and ordinary tie policy.
    mem_mark_primary_se(opt, (int) v.n, v.a, id);
    if (opt->flag & MEM_F_PRIMARY5) mem_reorder_primary5(opt->T, &v);
    mem_seed_capped_sub(&v, opt->a, opt->mask_level);
    for (size_t k = 0; k < real->n; ++k) {
        cap[k] = 255;
        if (placement_matched) placement_matched[k] = 0;
        if (real->a[k].secondary >= 0 || !mem_reg2sam_emits_region(opt, real, (int) k)) continue;
        bool matched = false;
        int minimum = 60;
        for (size_t j = 0; j < v.n; ++j) {
            if (v.a[j].secondary >= 0 || !mem_reg2sam_emits_region(opt, &v, (int) j)
                || !mem_alt_same_locus(opt, &real->a[k], &v.a[j])) continue;
            matched = true;
            // What the shadow would write there: a supplementary record's MAPQ is lowered.
            minimum = std::min(minimum, mem_meth_blind_emitted_mapq(opt, &v, (int) j));
        }
        cap[k] = matched ? minimum : 0;
        if (placement_matched) placement_matched[k] = matched;
    }
    return 1;
}

/* After mem_mark_primary_se_rec(id) (and --primary5, --extend-csub) on a -- not the public
 * mem_mark_primary_se, which leaves dedup_re_rank as it was, so the hashes rebuilt from it below
 * would not be the real pass's (mem_reg2sam's id contract, bwamem.h): cap[k] for each region, the
 * MAPQ the same selection gives on a copy whose regions are rescored (0 for a region that is not
 * primary there). Returns 0, leaving cap alone, when no competitor's bound can reach a primary's
 * sub or near-tie margin and no primary can gain beside another primary, or every primary's MAPQ
 * is already 0 (the cap cannot lower anything). */
static int mem_meth_blind_se_caps(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                                  const bseq1_t *s, const mem_alnreg_v *a, int64_t id, int *cap)
{
    if (!meth_mapq_conversion_blind(opt) || s->meth_orig_seq == NULL || a->n == 0
        || !meth_mapq_blind_len(opt, s->l_seq))
        return 0;
    const int n = (int)a->n;
    const int tmp = mem_meth_blind_tmp(opt);
    // A competitor can lower a primary's MAPQ only by reaching its sub (or its score less tmp,
    // which counts it in sub_n). Bound each region's mirror-free gain; skip the read when none can.
    static thread_local std::vector<int> bound;
    bound.assign(n, 0);
    int64_t thr = INT64_MAX;
    bool any_mapq = false; // a cap can only lower a MAPQ above 0
    for (int k = 0; k < n && !any_mapq; ++k)
        any_mapq = a->a[k].secondary < 0 && mem_approx_mapq_se(opt, &a->a[k]) > 0;
    if (!any_mapq) return 0;
    static thread_local std::vector<int> pc, pg;
    static thread_local std::vector<uint8_t> query;
    mem_meth_blind_prefix(s->meth_orig_seq, s->l_seq, &pc, &pg, &query);
    for (int k = 0; k < n; ++k) {
        const mem_alnreg_t *p = &a->a[k];
        bound[k] = mem_meth_blind_bound(opt, bns, pc, pg, p);
        if (p->secondary >= 0) continue;
        int sub = p->sub ? p->sub : opt->min_seed_len * opt->a;
        sub = p->csub > sub ? p->csub : sub;
        thr = std::min<int64_t>(thr, std::min<int64_t>(sub, (int64_t)p->score - tmp));
    }
    /* A secondary can lower a primary's MAPQ only by reaching thr. A primary gaining can lower
     * another primary's: extended mirror-free over it, it may make that one a secondary (cap 0).
     * With a single primary, its gain only raises its own MAPQ. */
    int n_pri = 0;
    for (int k = 0; k < n; ++k) n_pri += a->a[k].secondary < 0;
    bool any = false;
    for (int k = 0; k < n && !any; ++k)
        any = bound[k] > 0
              && (a->a[k].secondary >= 0 ? (int64_t)a->a[k].score + bound[k] >= thr : n_pri > 1);
    if (!any) return 0;
    static thread_local std::vector<mem_alnreg_t> c;
    static thread_local std::vector<uint64_t> h;
    c.assign(a->a, a->a + n);
    h.resize((size_t)n);
    for (int k = 0; k < n; ++k) {
        // the real pass's tie-break hash, from the input position only mem_mark_primary_se_rec leaves here
        h[(size_t)k] = hash_64(id + c[k].dedup_re_rank);
        c[k].dedup_re_rank = k; // identity through the re-sort below (a scratch field)
        c[k].sub_n = 0;         // mem_mark_primary_se counts it up from 0
        if (bound[k] > 0 && (c[k].secondary < 0 || (int64_t)c[k].score + bound[k] >= thr))
            mem_meth_blind_rescore(opt, bns, pac, s->l_seq, query.data(), &c[k]);
    }
    mem_alnreg_v v = { (size_t)n, (size_t)n, c.data(), a->capped };
    // with the real pass's hashes: re-deriving them from the sorted order could swap equal scores
    mem_mark_primary_se_impl(opt, n, v.a, id, h.data(), false);
    if (opt->flag & MEM_F_PRIMARY5) mem_reorder_primary5(opt->T, &v);
    mem_seed_capped_sub(&v, opt->a, opt->mask_level);
    // each region at the MAPQ the shadow writes for it (a supplementary record's lowered one)
    for (int j = 0; j < n; ++j)
        cap[c[j].dedup_re_rank] = mem_meth_blind_emitted_mapq(opt, &v, j);
    return 1;
}

static inline int get_rlen(int n_cigar, const uint32_t *cigar)
{
    int k, l;
    for (k = l = 0; k < n_cigar; ++k) {
        int op = cigar[k]&0xf;
        if (op == 0 || op == 2)
            l += cigar[k]>>4;
    }
    return l;
}

/************************ New functions, version2*****************************************/
#define _get_pac(pac, l) ((pac)[(l)>>2]>>((~(l)&3)<<1)&3)

void seqbuf_capacity_fatal(const char *buf_name, const char *func,
                           int64_t current) {
    err_fatal_quick(NULL,
                    "ERROR: %s in %s cannot grow past the int32 offset range "
                    "(at %lld bytes).\n"
                    "  The extension buffers are sized on a short-read model, so a "
                    "block of very long reads\n"
                    "  (HiFi/ONT) can exhaust them. Reduce the reads per block "
                    "(lower -K, or fewer threads),\n"
                    "  or split the input. Continuing would index outside the "
                    "allocation.\n",
                    buf_name, func, (long long)current);
}

void* _mm_realloc(void *ptr, int64_t csize, int64_t nsize, int16_t dsize) {
    /* Equal size: the buffer already holds nsize elements, so there is nothing
     * to do and nothing to report. In-tree callers grow only past the current
     * capacity, but a capacity that matches a thread's block exactly depends on
     * which thread took which block, so a message here would make stderr vary
     * between identical runs for any caller that regrows at equality. */
    if (nsize == csize) return ptr;
    if (nsize < csize)
    {
        fprintf(stderr, "[W::%s] shrinking a buffer from %lld to %lld elements is not supported; "
                        "keeping the current buffer.\n",
                __func__, (long long)csize, (long long)nsize);
        return ptr;
    }
    void *nptr = _mm_malloc(nsize * dsize, 64);
    xassert(nptr != NULL, "out of memory: nptr");
    /* csize is in elements (matching nsize), not bytes — multiply by dsize so
     * callers passing dsize > 1 (sa_coord with sizeof(int64_t), matchArray
     * with sizeof(SMEM)) get the full pre-grow contents copied across, not
     * just the first csize bytes. Guard the NULL/empty lazy-init path
     * (matchArray[tid] starts NULL with wsize_mem[tid]=0). */
    if (ptr != NULL && csize > 0) {
        memcpy(nptr, ptr, (size_t)csize * (size_t)dsize);
    }
    _mm_free(ptr);

    return nptr;
}

/* Partition the extension pairs into the three kernel tiers, stably:
 * [8-bit | 16-bit | scalar], each tier in input order, and count them.
 *
 * A pair's tier is decided once: 8-bit when bsw8_envelope_ok holds, else
 * 16-bit when its lengths and minval (= h0 + min(len1, len2)*a) fit the 16-bit
 * range and both gaps fit it (bsw16_gap_fits), else scalar. The order inside a
 * tier is not the kernels' packing order: bsw_score_batch counting-sorts every
 * vector call by its own key (len2 for an 8-bit kernel call, len1 for a
 * 16-bit-tier call, and max(len1, len2) — which is len1 there — for an 8-bit-tier
 * batch diverted to the 16-bit kernel; see sortPairsLen), and the certified probe
 * rung buckets its pairs before that, so the order left here is only those sorts'
 * tie-break.
 * Each pair's result is computed in its own lane and scattered back by its
 * (seqid, regid), so the output does not depend on it.
 *
 * The 8-bit pairs are compacted forward in place, so nothing is copied before
 * the first pair of another tier and nothing at all when every pair is 8-bit
 * (the common short-read batch). 16-bit pairs go to tempArray from the front
 * and scalar pairs from its back (tempArray: count pairs, not overlapping
 * pairArray; the runs cannot meet), and both are copied back behind the 8-bit
 * run, so the layout the tier ladders read is unchanged.
 *
 * tempArray is not written when every pair is 8-bit or count == 0, and
 * count == 0 leaves pairArray untouched too (test_ext_tier_partition.cpp). */
void sortPairsLenExt(SeqPair *pairArray, int32_t count, SeqPair *tempArray,
                     int &numPairs128, int &numPairs16,
                     int &numPairs1, int score_a, int w, int zdrop,
                     int o_del, int e_del, int o_ins, int e_ins)
{
    numPairs128 = numPairs16 = numPairs1 = 0;
    if (count <= 0) return;   /* empty extension side: nothing to partition/count */

    /* BWAMEM3_DUMP_PAIRS observation buffer (empty unless the hook is armed).
     * Recording the tier from inside the branches below — rather than
     * re-deriving it afterwards — is deliberate: the dump is used to validate
     * external mirrors of this routing rule, so it must report the branch this
     * function actually took, not a second opinion that could drift from it.
     * Rows are written in input order. */
    std::string dump_buf;
    const bool dumping = bsw_dump_armed();
    if (dumping) dump_buf.reserve((size_t)count * 24);

    int32_t n8 = 0, n16 = 0, n1 = 0;
    for (int32_t i = 0; i < count; i++)
    {
        const SeqPair &sp = pairArray[i];
        const int tier = ext_pair_tier(sp, score_a, w, zdrop, o_del, e_del, o_ins, e_ins);
        if (tier == 0) {
            if (dumping) bsw_dump_pair(dump_buf, sp, w, 8);
            if (n8 != i) pairArray[n8] = sp;   /* n8 < i: a slot already read */
            n8++;
            continue;
        }
        if (tier == 1) {
            if (dumping) bsw_dump_pair(dump_buf, sp, w, 16);
            tempArray[n16++] = sp;
        }
        else {
            if (dumping) bsw_dump_pair(dump_buf, sp, w, 1);
            tempArray[count - 1 - n1++] = sp;
        }
    }
    if (dumping) bsw_dump_flush(dump_buf);

    for (int32_t k = 0; k < n16; k++) pairArray[n8 + k] = tempArray[k];
    for (int32_t k = 0; k < n1; k++)  pairArray[n8 + n16 + k] = tempArray[count - 1 - k];

    numPairs128 = n8;
    numPairs16  = n16;
    numPairs1   = n1;
}

enum PairSortKey { PAIR_SORT_LEN1, PAIR_SORT_MAX, PAIR_SORT_LEN2 };
static inline int32_t pair_sort_key(const SeqPair &sp, PairSortKey key)
{
    switch (key) {
    case PAIR_SORT_MAX:  return max_(sp.len1, sp.len2);
    case PAIR_SORT_LEN2: return sp.len2;
    case PAIR_SORT_LEN1: break;   /* no default, so clang's -Wswitch flags an unhandled key */
    }
    return sp.len1;
}
/* Counting-sort the tier's pairs so lanes packed into one SIMD group have
 * similar dimensions. `sort_key` selects the sort key:
 *   PAIR_SORT_LEN1 (16-bit tier): len1 (the historical bwa-mem2 behavior).
 *   PAIR_SORT_MAX (8-bit tier diverted to the 16-bit kernel, w > BSW8_MAX_W):
 *     max(len1, len2), the key this call had before (EXT-13); it equals len1, as
 *     bsw8_envelope_ok admits only len1 >= len2.
 *   The 16-bit calls sort on two keys, chosen per call (sortPairsLen16 below).
 *   PAIR_SORT_LEN2 (8-bit kernels): len2, the query length. The int8 kernels
 *     bound each lane by its query: the band's tail is clamped to qlen - i, a
 *     lane ends by its row bound min(len1, len2 + band), and the group's column
 *     count (`ncol`) and gscore threshold (`minq`) come from its largest and
 *     smallest len2. A group runs until its last lane ends, every row with a
 *     finished lane runs the masked cell loop, and each row's columns are the
 *     union of its lanes' bands. An extension pair's len1 is its chain's
 *     reference window, which follows len2 only for a single-seed chain away from
 *     a contig edge, so max(len1, len2) = len1 mixes query lengths in a group.
 *     Keying on len2 groups pairs of one query length, so a group's ncol (its
 *     max len2) and minq (its min len2) fit each of its lanes.
 *
 * This changes only the ORDER in which pairs are packed into lane groups: each
 * pair's banded-SW result is computed per-lane from its own len1/len2/band, and
 * the caller scatters results back by the pair's unique (seqid, regid), so the
 * reorder is output-invariant (byte-identical). The counting sort remains stable
 * (equal keys keep input order) regardless of which key is chosen. */
/* One stable counting-sort pass: scatter src[0, count) into dst in order of
 * `sort_key`, whose values all lie in [minLen, maxLen]. src and dst must not
 * overlap. Bins are keyed directly by the sort key, so only [minLen, maxLen]
 * is ever touched. */
static inline void pair_sort_scatter(const SeqPair *src, int32_t count, SeqPair *dst, int32_t *hist,
                                     PairSortKey sort_key, int32_t minLen, int32_t maxLen)
{
    int32_t i;
    for(i = minLen; i <= maxLen; i++) hist[i] = 0;
    for(i = 0; i < count; i++) hist[pair_sort_key(src[i], sort_key)]++;
    int32_t cumulSum = 0;
    for(i = minLen; i <= maxLen; i++)
    {
        int32_t cur = hist[i];
        hist[i] = cumulSum;
        cumulSum += cur;
    }
    for(i = 0; i < count; i++)
    {
        const int32_t key = pair_sort_key(src[i], sort_key);
        dst[hist[key]++] = src[i];
    }
}

inline void sortPairsLen(SeqPair *pairArray, int32_t count, SeqPair *tempArray, int32_t *hist,
                         PairSortKey sort_key)
{
    int32_t i;
    if (count <= 0) return;

    /* One scan for the key range and for whether the keys already ascend. A
     * stable sort of an ascending array moves nothing, so such a call returns
     * here with pairArray, tempArray and hist untouched: the pairs a band
     * ladder's later rungs get are the previous rung's order with the finished
     * pairs taken out, and a call whose pairs share one key is ascending too. */
    int32_t prev = pair_sort_key(pairArray[0], sort_key);
    int32_t minLen = prev, maxLen = prev;
    bool ascending = true;
    for(i = 1; i < count; i++)
    {
        int32_t L = pair_sort_key(pairArray[i], sort_key);
        ascending &= (L >= prev);
        prev = L;
        if (L < minLen) minLen = L;
        if (L > maxLen) maxLen = L;
    }
    if (ascending) return;

    pair_sort_scatter(pairArray, count, tempArray, hist, sort_key, minLen, maxLen);
    for(i = 0; i < count; i++) {
        pairArray[i] = tempArray[i];
    }
}

/* The 16-bit kernel's pair order (both of its calls: the 16-bit tier and the 8-bit tier
 * diverted to it). A 16-bit lane group runs max(len1) rows (the zero-row break rarely cuts a
 * long lane short) of up to max(len2) columns, and the query-end (gscore) capture runs on the
 * columns past the group's shortest len2. So a group's work is about max(len1) x max(len2), and
 * packing lanes of similar len2 also shrinks the columns past the shortest query.
 *
 * Which key should lead depends on the call's pairs:
 *   - pairs with len1 >= len2 (long extensions: the bulk of 16-bit work on long reads, -A > 1
 *     and wide bands) pack best len2-major with len1 ties: equal-len2 lanes share their
 *     column range and their query end, and len1 then bounds the rows;
 *   - pairs with len1 < len2 (short reference windows at contig edges or past a mismatch
 *     cluster: nearly all of the 16-bit tier on short reads at default settings) spread
 *     widely in len1 at a given len2, so a len2-major order mixes long and short len1 in a
 *     group and every lane pays for the longest; len1-major with len2 ties bounds the rows.
 * Each call takes the order its majority calls for: len1-major when strictly more than half
 * of its pairs have len1 < len2, len2-major otherwise (ties, n = 0 and the diverted call,
 * whose pairs all have len1 >= len2, go len2-major).
 *
 * As for sortPairsLen, only the packing order changes: results scatter back by
 * (seqid, regid), so every order is byte-identical. */
bool bsw16_len1_major_order(const SeqPair *pairArray, int32_t count)
{
    int32_t shorter_ref = 0;
    for (int32_t i = 0; i < count; i++) shorter_ref += pairArray[i].len1 < pairArray[i].len2;
    return shorter_ref > count - shorter_ref;
}

/* Stable two-key order for a 16-bit call (see bsw16_len1_major_order): the order of two stable
 * counting sorts, minor key first (none when already in order). `diverted` selects the diverted 8-bit call, whose len1 key is
 * its historical max(len1, len2) (equal to len1 there). hist needs MAX_SEQ_LEN16 + 1 slots. */
void sortPairsLen16(SeqPair *pairArray, int32_t count, SeqPair *tempArray, int32_t *hist,
                    bool diverted)
{
    const PairSortKey len1_key = diverted ? PAIR_SORT_MAX : PAIR_SORT_LEN1;
    if (count <= 0) return;
    const bool len1_major = bsw16_len1_major_order(pairArray, count);
    const PairSortKey major = len1_major ? len1_key : PAIR_SORT_LEN2;
    const PairSortKey minor = len1_major ? PAIR_SORT_LEN2 : len1_key;
    /* One scan for both key ranges and for whether the pairs already ascend on
     * (major, minor). If they do, the two stable sorts would move nothing.
     * Otherwise the minor-key pass scatters into tempArray and the major-key
     * pass scatters back, which leaves the same order as two full sorts
     * without copying the array back in between and at the end. */
    int32_t pM = pair_sort_key(pairArray[0], major), pm = pair_sort_key(pairArray[0], minor);
    int32_t minM = pM, maxM = pM, minm = pm, maxm = pm;
    bool ascending = true;
    for (int32_t i = 1; i < count; i++) {
        const int32_t M = pair_sort_key(pairArray[i], major), m = pair_sort_key(pairArray[i], minor);
        ascending &= (M > pM) | ((M == pM) & (m >= pm));
        pM = M; pm = m;
        if (M < minM) minM = M;
        if (M > maxM) maxM = M;
        if (m < minm) minm = m;
        if (m > maxm) maxm = m;
    }
    if (ascending) return;
    pair_sort_scatter(pairArray, count, tempArray, hist, minor, minm, maxm);
    pair_sort_scatter(tempArray, count, pairArray, hist, major, minM, maxM);
}

/* ------------------------------------------------------------------------- *
 * D3 (--meth, A1/PR-4): per-hypothesis banded-SW tier dispatch.
 *
 * A worker batch interleaves R1 (OT, C->T) and R2 (OB, G->A) reads, so a single
 * per-object substitution matrix cannot score every pair in the batch correctly
 * (the PR-3 placeholder fell back to the SYMMETRIC matrix for mixed batches).
 * bsw_run_tier() partitions a tier's pair array in place by each pair's own
 * strand-adjusted hypothesis (SeqPair::meth_hyp, copied at staging from the
 * owning alnreg's meth_strand_hyp; OT = odd, OB = even, none = <0) and runs the matching SW
 * object on each contiguous run, so each pair is scored in original space with
 * its asymmetric OT/OB matrix. Each run is single-hypothesis, so the kernel's
 * rank-1 fast path still applies. The kernel re-sorts pairs by length internally
 * and the retry loop reads results back via seqid/regid, so the in-place reorder
 * is safe.
 *
 * Outside --meth the partition is skipped and the call is byte-for-byte the
 * original single kernel invocation on the symmetric object.
 * ------------------------------------------------------------------------- */
enum BswMethTier { BSW_TIER_SCALAR, BSW_TIER_16, BSW_TIER_8 };

/* One tier kernel call over pa[0..n). `sort_scratch` must be a SeqPair buffer
 * DISTINCT from `pa` (sortPairsLen is a counting sort that scatters through it;
 * aliasing pa would corrupt the sort). Scalar tier ignores sort_scratch. */
static inline void bsw_score_batch(BswMethTier tier, IBandedPairWiseSW *bsw,
        SeqPair *pa, uint8_t *ref, uint8_t *qer, int n, int nthreads, int32_t w,
        SeqPair *sort_scratch, int32_t *hist)
{
    switch (tier) {
    case BSW_TIER_SCALAR:
        bsw->scalarBandedSWAWrapper(pa, ref, qer, n, nthreads, w);
        break;
    case BSW_TIER_16:
#if !HAVE_BSW_VECTOR_8_16
        bsw->scalarBandedSWAWrapper(pa, ref, qer, n, nthreads, w);
#else
        sortPairsLen16(pa, n, sort_scratch, hist, false);
        bsw->getScores16(pa, ref, qer, n, nthreads, w);
#endif
        break;
    case BSW_TIER_8:
#if !HAVE_BSW_VECTOR_8_16
        bsw->scalarBandedSWAWrapper(pa, ref, qer, n, nthreads, w);
#else
        /* Pack the int8 lane groups by len2, the query length bounding each lane's
         * band; the diverted 16-bit call takes the 16-bit order (sortPairsLen16).
         * Only the packing order changes; results scatter back by (seqid,regid).
         * int8 diagonals can't encode a band >= 128: past it, divert to 16-bit. */
        if (w <= BSW8_MAX_W) {
            sortPairsLen(pa, n, sort_scratch, hist, PAIR_SORT_LEN2);
            bsw->getScores8(pa, ref, qer, n, nthreads, w);
        } else {
            sortPairsLen16(pa, n, sort_scratch, hist, true);
            bsw->getScores16(pa, ref, qer, n, nthreads, w);
        }
#endif
        break;
    }
}

/* Copy a scored job's six result fields (the only fields the kernels write on a real
 * lane) onto a repeat of that job. */
static inline void bsw_apply_result(SeqPair &sp, const SeqPair &r)
{
    sp.score = r.score; sp.tle = r.tle; sp.qle = r.qle;
    sp.gscore = r.gscore; sp.gtle = r.gtle; sp.max_off = r.max_off;
}

enum { BSW_DEDUP_OFF = 0, BSW_DEDUP_ON = 1, BSW_DEDUP_AUTO = 2 };
/* Parse a dedup mode string. Returns -1 on an unrecognized value. Legacy
 * numeric values from the experimental phase are accepted for pipeline
 * compatibility: "1"/"perbatch" -> on; "4"/"net" -> auto; "2"(crossbatch) and
 * "3"(adaptive) were removed -- they map to auto with a warning. */
static int bsw_parse_dedup_mode(const char *e)
{
    if (!strcmp(e, "0") || !strcmp(e, "off"))                            return BSW_DEDUP_OFF;
    if (!strcmp(e, "1") || !strcmp(e, "on") || !strcmp(e, "perbatch"))   return BSW_DEDUP_ON;
    if (!strcmp(e, "auto") || !strcmp(e, "net") || !strcmp(e, "4"))      return BSW_DEDUP_AUTO;
    if (!strcmp(e, "2") || !strcmp(e, "3")) {
        fprintf(stderr, "[dedup] mode '%s' (crossbatch/adaptive) was removed; using 'auto'\n", e);
        return BSW_DEDUP_AUTO;
    }
    return -1;
}
/* Extension-DP dedup configuration store. mode -1 means "unresolved" -- the
 * only valid state before mem_dedup_configure() has run once; every reader
 * goes through bsw_dedup_cfg(), which lazily resolves via mem_dedup_configure
 * if some entry point (unit binaries, library use) never called it. */
struct BswDedupCfg { int mode; double z; int64_t reprobe_jobs; };
/* Default mode: `auto` on every architecture. The controller runs dedup while it
 * measures the bookkeeping cost against the kernel time saved, then latches on
 * or off. On Arm (NEON), forced on versus off on 5M-pair WGS (hg38, -t 16), dedup
 * cuts extension-kernel time ~14% and wall ~1.6%. On x86 (SSE4.1/AVX2/AVX-512),
 * with the every-byte fingerprint and the open table, `auto` latches on for WGS
 * and on low-dup inputs (chr21 real reads) it latches off within the first 24
 * batches, where forcing dedup on costs ~1%. `off` and `on` stay available. */
static const int BSW_DEDUP_DEFAULT = BSW_DEDUP_AUTO;
static BswDedupCfg g_dedup_cfg = { -1, 2.0, 12000000 };   /* mode -1 = unresolved */

void mem_dedup_configure(const char *mode_arg)
{
    /* A non-empty --dedup wins outright (a bad flag value is fatal; an empty
     * one is rejected earlier by the getopt handler). Otherwise BWAMEM3_DEDUP
     * overrides the default (auto); an unrecognized or empty value
     * warns and the default applies. */
    if (mode_arg && *mode_arg) {
        const int v = bsw_parse_dedup_mode(mode_arg);
        if (v < 0) { fprintf(stderr, "ERROR: --dedup: expected off|on|auto, got '%s'\n", mode_arg); exit(1); }
        g_dedup_cfg.mode = v;
    } else {
        const char *m = getenv("BWAMEM3_DEDUP");
        const int v = m ? bsw_parse_dedup_mode(m) : BSW_DEDUP_DEFAULT;   /* "" -> -1 */
        if (v < 0) {
            /* Report once: entry points that never configured the mode resolve it
             * again on scope exit (tests), and a library caller may re-resolve. */
            static std::atomic<bool> warned{false};
            if (!warned.exchange(true))
                fprintf(stderr, "[W::%s] BWAMEM3_DEDUP: expected off|on|auto, got '%s'; using the default (auto)\n",
                        __func__, m);
        }
        g_dedup_cfg.mode = v < 0 ? BSW_DEDUP_DEFAULT : v;
    }
    const char *z = getenv("BWAMEM3_DEDUP_Z");            /* expert knob, env-only */
    if (z) {                                             /* set (empty -> rejected by the full-string parse) */
        char        *end = NULL;
        errno = 0;
        const double zv  = strtod(z, &end);
        /* Full-string parse: reject trailing junk ("2x") rather than silently
         * taking the leading number, the way atof would. */
        if (end == z || end == NULL || *end != '\0' || errno == ERANGE || !std::isfinite(zv) || zv <= 0.0) {
            fprintf(stderr, "ERROR: BWAMEM3_DEDUP_Z: must be a finite number > 0, got '%s'\n", z);
            exit(1);
        }
        g_dedup_cfg.z = zv;
    }
    const char *r = getenv("BWAMEM3_DEDUP_REPROBE");      /* expert knob, env-only */
    if (r) {                                             /* set (empty -> rejected by the full-string parse) */
        char           *end = NULL;
        errno = 0;
        const long long rv  = strtoll(r, &end, 10);
        /* Full-string parse: reject trailing junk ("12M") rather than silently
         * taking the leading number, the way atoll would. */
        if (end == r || end == NULL || *end != '\0' || errno == ERANGE || rv < 0) {
            fprintf(stderr, "ERROR: BWAMEM3_DEDUP_REPROBE: must be a non-negative integer number of jobs (0 = off), got '%s'\n", r);
            exit(1);
        }
        g_dedup_cfg.reprobe_jobs = rv;
    }
}
/* Lazy resolution for entry points that never call mem_dedup_configure()
 * (unit binaries, library use): resolve from env/defaults on first touch. */
static inline const BswDedupCfg &bsw_dedup_cfg(void)
{
    static std::once_flag once;
    std::call_once(once, []() { if (g_dedup_cfg.mode < 0) mem_dedup_configure(NULL); });
    return g_dedup_cfg;
}
static inline int bsw_dedup_mode(void)
{
    return bsw_dedup_cfg().mode;
}

/* ---------------------------------------------------------------------------
 * Net-cycles adaptive dedup (BWAMEM3_DEDUP=auto): decide ON/OFF from
 * MEASURED wall time, not a dup-rate threshold. Dedup wins exactly when the
 * bookkeeping it adds (fingerprint + map build + result scatter) costs less
 * than the kernel time it removes by scoring m distinct reps instead of n. Both
 * sides are observable per batch, so the decision is the sign of a measured net:
 *
 *   overhead_ns = whole dedup-wrapper time  -  kernel time on the m reps
 *   c_cell      = kernel_ns / dp_cells       (this host's real per-cell DP cost)
 *   benefit_ns  = cells_saved * c_cell       (cells_saved = total_cells - dp_cells)
 *   net_ns      = overhead_ns - benefit_ns   (< 0  =>  dedup won this batch)
 *
 * c_cell is measured, so the break-even self-calibrates to CPU / compiler /
 * SIMD tier / substrate -- there is no magic dup-rate constant. We run dedup ON
 * while measuring (real data is dup-rich, so ON is the productive default and
 * pays ~zero tax; instrumenting a batch we already run is two clock reads), pool
 * per-batch net/job across threads (Welford), and latch the moment a two-sided
 * z-test clears |z| >= NET_Z (a dimensionless confidence level, not a rate).
 * mean net < 0 -> latch ON (keep dedup); > 0 -> latch OFF (flip to plain score).
 * Below NET_MIN_BATCHES we never latch (CLT warmup); past NET_MAX_JOBS with no
 * significance the data is at break-even (cost ~0 either way) so we keep ON.
 * The running net sum is the warmup tax in nanoseconds, reported at latch. */
enum { NET_MEASURING = 0, NET_LATCH_ON = 1, NET_LATCH_OFF = 2 };
static std::atomic<int>      g_net_state{NET_MEASURING};
static const uint64_t        NET_MIN_BATCHES = 24;         /* CLT floor before any latch */
static const uint64_t        NET_MAX_JOBS    = 3000000;    /* give up measuring past this */
/* Confidence level for the latch, overridable (the only knob, and a benign one:
 * a wrong value costs a little decision latency, never a wrong ON/OFF call). */
static inline double net_z_crit(void)
{
    return bsw_dedup_cfg().z;
}
/* Periodic re-probe (C4): once latched, the controller stays ON or OFF
 * forever unless re-checked. `g_net_incumbent` records the current latched
 * direction (0 = none yet, i.e. still in the initial MEASURING phase) so a
 * re-probe can tell "confirm" from "flip" apart, and `g_net_since_latch`
 * counts jobs run under the current latch toward the next re-probe cadence
 * (BWAMEM3_DEDUP_REPROBE jobs; cfg in C5). */
static std::atomic<int>     g_net_incumbent{0};     /* 0 = none (initial phase) */
static std::atomic<int64_t> g_net_since_latch{0};   /* jobs since last latch */
static const uint64_t       NET_PROBE_MAX_JOBS = 1500000; /* probe cap -> keep incumbent */
static inline int64_t bsw_dedup_reprobe_jobs(void); /* env BWAMEM3_DEDUP_REPROBE, default 12000000, 0=off */
static inline void net_maybe_reprobe(int n);
/* Pooled measurement state, guarded by g_net_mtx (held for a few doubles per
 * instrumented batch; batches are milliseconds, so contention is negligible). */
/* Never destroyed, as every mutex the workers lock (utils.h, err_fatal_quick). */
static std::mutex &g_net_mtx() { static std::mutex *m = new std::mutex; return *m; }
static uint64_t     g_net_k    = 0;    /* instrumented batches */
static uint64_t     g_net_jobs = 0;    /* jobs measured */
static double       g_net_mean = 0.0;  /* Welford mean of net_ns/job */
static double       g_net_m2   = 0.0;  /* Welford sum of squares */
static double       g_net_sum  = 0.0;  /* raw sum of net_ns (the warmup tax) */

/* Feed one measured batch into the controller and latch when significant.
 * Incumbent-aware (C4): the initial decision (incumbent == 0) uses a plain
 * z-test with the MAX_JOBS break-even fallback, same as before. A re-probe
 * (incumbent != 0) instead asks whether the NEW evidence still supports the
 * incumbent direction: agreement only needs to *confirm* at the ordinary z
 * (or is kept on an inconclusive probe-cap timeout); disagreement needs a
 * higher bar (z+1) to *flip* the incumbent, so noise near break-even cannot
 * flap the decision back and forth every cadence. */
static inline void net_observe(double net_ns, int n)
{
    if (n <= 0) return;
    std::lock_guard<std::mutex> lk(g_net_mtx());
    if (g_net_state.load(std::memory_order_relaxed) != NET_MEASURING) return;
    g_net_sum  += net_ns;
    g_net_jobs += (uint64_t)n;
    g_net_k    += 1;
    const double d  = net_ns - g_net_mean;            /* Welford, per-BATCH statistic */
    g_net_mean += d / (double)g_net_k;
    g_net_m2   += d * (net_ns - g_net_mean);
    const int incumbent = g_net_incumbent.load(std::memory_order_relaxed);
    int decision = 0; const char *why = "";
    if (g_net_k >= NET_MIN_BATCHES) {
        const double var = g_net_m2 / (double)(g_net_k - 1);
        const double sd  = var > 0.0 ? sqrt(var) : 0.0;
        const double z   = sd > 0.0 ? g_net_mean * sqrt((double)g_net_k) / sd : 0.0;
        const int    fav = (g_net_mean < 0.0) ? NET_LATCH_ON : NET_LATCH_OFF;
        const double zc  = net_z_crit();
        if (incumbent == 0) {                       /* initial: plain test, cap -> ON */
            if      (fabs(z) >= zc)               { decision = fav;           why = "measured"; }
            else if (g_net_jobs >= NET_MAX_JOBS)  { decision = NET_LATCH_ON;  why = "break-even, keeping default"; }
        } else if (fav == incumbent) {              /* re-probe, evidence agrees */
            if      (fabs(z) >= zc)                       { decision = incumbent; why = "re-probe confirmed"; }
            else if (g_net_jobs >= NET_PROBE_MAX_JOBS)    { decision = incumbent; why = "re-probe inconclusive, kept"; }
        } else {                                    /* re-probe, evidence opposes: flip bar is z+1 */
            if      (fabs(z) >= zc + 1.0)                 { decision = fav;       why = "re-probe FLIPPED"; }
            else if (g_net_jobs >= NET_PROBE_MAX_JOBS)    { decision = incumbent; why = "below flip margin, kept"; }
        }
    }
    if (decision) {
        g_net_incumbent.store(decision, std::memory_order_relaxed);
        g_net_since_latch.store(0, std::memory_order_relaxed);
        g_net_state.store(decision, std::memory_order_relaxed);
        if (bwa_verbose >= 3)
            fprintf(stderr, "[dedup-auto] %s: %llu jobs / %llu batches, mean net=%.1f us/batch -> dedup %s\n",
                    why, (unsigned long long)g_net_jobs, (unsigned long long)g_net_k,
                    g_net_mean / 1e3, decision == NET_LATCH_ON ? "ON" : "OFF");
    }
}

/* Env-configured re-probe cadence, in jobs (same style as net_z_crit): 0 or a
 * negative/unset value falls back to the default; 0 explicitly disables
 * re-probing (net_maybe_reprobe short-circuits on period <= 0). */
static inline int64_t bsw_dedup_reprobe_jobs(void)
{
    return bsw_dedup_cfg().reprobe_jobs;
}

/* Work-based re-probe: called from BOTH latched paths with this batch's job
 * count. When the cadence elapses, reset the accumulator and re-enter
 * MEASURING. All stats mutation is under g_net_mtx; the reset happens before
 * the state store, so no thread can feed a stale accumulator. Byte-identity is
 * unaffected: a probe only changes when the kernel is skipped. */
static inline void net_maybe_reprobe(int n)
{
    const int64_t period = bsw_dedup_reprobe_jobs();
    if (period <= 0) return;
    if (g_net_since_latch.fetch_add(n, std::memory_order_relaxed) + n < period) return;
    std::lock_guard<std::mutex> lk(g_net_mtx());
    const int st = g_net_state.load(std::memory_order_relaxed);
    if (st == NET_MEASURING) return;                                   /* probe already running */
    if (g_net_since_latch.load(std::memory_order_relaxed) < period) return;  /* lost the race */
    g_net_k = 0; g_net_jobs = 0; g_net_mean = 0.0; g_net_m2 = 0.0; g_net_sum = 0.0;
    g_net_since_latch.store(0, std::memory_order_relaxed);
    if (bwa_verbose >= 3)
        fprintf(stderr, "[dedup-auto] re-probe (incumbent %s)\n", st == NET_LATCH_ON ? "ON" : "OFF");
    g_net_state.store(NET_MEASURING, std::memory_order_relaxed);
}

/* 64 x 64 -> 128-bit product folded back to 64 bits (wyhash's `mum`). A 128-bit
 * product is one scalar multiply (mul / mulx on x86-64, mul + umulh on AArch64);
 * the compiler does not turn it into an emulated SIMD 64-bit multiply chain. */
static inline uint64_t bsw_mum(uint64_t a, uint64_t b)
{
#if defined(__SIZEOF_INT128__)
    const unsigned __int128 r = (unsigned __int128)a * b;
    return (uint64_t)r ^ (uint64_t)(r >> 64);
#else
    const uint64_t al = (uint32_t)a, ah = a >> 32, bl = (uint32_t)b, bh = b >> 32;
    const uint64_t ll = al * bl, lh = al * bh, hl = ah * bl, hh = ah * bh;
    const uint64_t mid = (ll >> 32) + (uint32_t)lh + (uint32_t)hl;
    const uint64_t lo = (mid << 32) | (uint32_t)ll;
    const uint64_t hi = hh + (lh >> 32) + (hl >> 32) + (mid >> 32);
    return lo ^ hi;
#endif
}

static inline uint64_t bsw_word(const uint8_t *p) { uint64_t v; memcpy(&v, p, 8); return v; }

static constexpr uint64_t BSW_FP_S0 = 0xa0761d6478bd642fULL;   /* wyhash's secrets */
static constexpr uint64_t BSW_FP_S1 = 0xe7037ed1a0b428dbULL;
static constexpr uint64_t BSW_FP_S2 = 0x8ebc6af09c88c6e3ULL;

/* Fold every byte of `s` into a 64-bit value from `seed`: 32 bytes per step in two
 * independent chains, each step one `bsw_mum` of two 64-bit words. The last 1..31
 * bytes go in as up to two 16-byte windows that may overlap bytes already folded
 * (one per chain; the length is hashed separately, so the overlap is harmless), a
 * sequence shorter than 16 bytes as two overlapping words or one zero-padded word.
 * Reads only s[0, len). */
static inline uint64_t bsw_fp_fold(uint64_t seed, const uint8_t *s, int len)
{
    uint64_t a = seed, b = seed ^ BSW_FP_S2;
    int k = 0;
    for (; len - k >= 32; k += 32) {   /* not k + 32 <= len, which overflows for len near INT_MAX */
        a = bsw_mum(bsw_word(s + k)      ^ BSW_FP_S0, bsw_word(s + k + 8)  ^ a);
        b = bsw_mum(bsw_word(s + k + 16) ^ BSW_FP_S1, bsw_word(s + k + 24) ^ b);
    }
    if (k < len) {
        if (len >= 16) {
            if (len - k > 16) a = bsw_mum(bsw_word(s + k) ^ BSW_FP_S0, bsw_word(s + k + 8) ^ a);
            b = bsw_mum(bsw_word(s + len - 16) ^ BSW_FP_S1, bsw_word(s + len - 8) ^ b);
        } else if (len >= 8) {
            a = bsw_mum(bsw_word(s) ^ BSW_FP_S0, bsw_word(s + len - 8) ^ a);
        } else {
            uint64_t v = 0;
            for (int i = 0; i < len; i++) v |= (uint64_t)s[i] << (8 * i);
            a = bsw_mum(v ^ BSW_FP_S0, a);
        }
    }
    return bsw_mum(a ^ BSW_FP_S2, b ^ BSW_FP_S1);
}

/* The dedup fingerprint of one extension job: its lengths, h0 and every byte of
 * both sequences. Any value is correct, because every candidate sharing a
 * fingerprint is byte-verified before a result is reused; the fingerprint only
 * has to keep distinct jobs apart well, so that few candidates are compared.
 *
 * Why every byte: jobs from repeat windows often share the first and last bytes
 * of both sequences and differ in the middle, so a fingerprint of only the ends
 * (32 bytes per end, the earlier scheme) put many distinct jobs on one chain and
 * each of them cost a full byte compare. Why this fold: a byte-at-a-time hash
 * over every byte costs a third of a job's DP; this one takes 16 bytes per
 * multiply, in four independent chains (two per sequence, the query's and the
 * target's from different seeds), so the multiplies overlap. */
static inline uint64_t bsw_job_hash(const uint8_t *s1, int len1,
                                    const uint8_t *s2, int len2, int h0)
{
    uint64_t h = 1469598103934665603ULL;              /* FNV-1a offset basis */
    h ^= ((uint64_t)(uint32_t)len1 << 32) | (uint32_t)len2;
    h *= 1099511628211ULL;
    h ^= (uint64_t)(uint32_t)h0;
    h *= 1099511628211ULL;
    return bsw_mum(bsw_fp_fold(h, s2, len2) ^ BSW_FP_S0,
                   bsw_fp_fold(h ^ BSW_FP_S1, s1, len1) ^ BSW_FP_S2);
}

/* Test seam (bwamem.h, bsw_dedup_set_fingerprint_override): when on, the dedup wrapper gives
 * every pair of a batch this one fingerprint. Off in the aligner, which never sets it. */
static bool g_bsw_fp_override_on = false;
static uint64_t g_bsw_fp_override = 0;
void bsw_dedup_set_fingerprint_override(bool on, uint64_t fp)
{
    g_bsw_fp_override_on = on;
    g_bsw_fp_override = fp;
}

/* Test seam (bwamem.h): the fingerprint above. Not called by the aligner. */
uint64_t bsw_job_fingerprint(const uint8_t *target, int len1, const uint8_t *query, int len2, int h0)
{
    return bsw_job_hash(target, len1, query, len2, h0);
}

/* How many pairs (or jobs) ahead the extension driver's per-pair loops hint the
 * lines they are about to touch. */
static constexpr int EXT_PF_AHEAD = 8;

/* How many packed-reference lines of a chain's window the extension driver
 * hints (plus the window's last line); see chain_window_pac_lines. */
static constexpr int CHAIN_PAC_PF_LINES = 8;

/* Hint the region (`mem_alnreg_t`, 88 bytes: up to three lines) that the loop
 * over `pa[0, n)` will read at pair l + EXT_PF_AHEAD. By the time a batch's
 * rungs run, the batch's regions have left the near caches, and the pairs are in
 * tier and length order, not read order. A pure hint: byte-identical. */
static inline void ext_prefetch_region_ahead(const mem_alnreg_v *av_v, const SeqPair *pa,
                                             int l, int n)
{
    if (l + EXT_PF_AHEAD < n) {
        const SeqPair *q = &pa[l + EXT_PF_AHEAD];
        const char *r = (const char *)&av_v[q->seqid].a[q->regid];
        __builtin_prefetch(r, 0, 3);
        __builtin_prefetch(r + 64, 0, 3);
        __builtin_prefetch(r + sizeof(mem_alnreg_t) - 1, 0, 3);
    }
}

/* How many 64-byte lines of each sequence ext_prefetch_job_ahead hints at most. */
static constexpr int EXT_JOB_PF_LINES = 8;

/* Hint every line (up to EXT_JOB_PF_LINES per sequence) of the target and query
 * of job i + EXT_PF_AHEAD: the dedup fingerprint (bsw_job_hash) reads every
 * byte, and the jobs' bytes sit far apart in the batch's staged windows. A pure
 * hint: byte-identical. */
static inline void ext_prefetch_seq_lines(const uint8_t *p, int len)
{
    if (len <= 0) return;
    const uintptr_t first = (uintptr_t)p & ~(uintptr_t)63;
    const uintptr_t last  = ((uintptr_t)p + (uintptr_t)len - 1) & ~(uintptr_t)63;
    uintptr_t a = first;
    for (int k = 0; k < EXT_JOB_PF_LINES && a <= last; k++, a += 64)
        __builtin_prefetch((const void *)a, 0, 3);
}
static inline void ext_prefetch_job_ahead(const SeqPair *pa, int i, int n,
                                          const uint8_t *ref, const uint8_t *qer)
{
    if (i + EXT_PF_AHEAD < n) {
        const SeqPair &q = pa[i + EXT_PF_AHEAD];
        ext_prefetch_seq_lines(ref + q.idr, q.len1);
        ext_prefetch_seq_lines(qer + q.idq, q.len2);
    }
}

/* A two-stage look-ahead over the reads' chain lists (each read's list is its
 * own heap block): hint the first chain d reads on, and the first seeds of the
 * first chain d - 1 reads on (that chain's line was hinted a read earlier, so
 * reading its seed pointer does not wait). Both seed addresses stay inside the
 * chain's seed array: ps + 64 when the array is longer than 64 bytes (more than
 * two seeds), and the array's last byte otherwise. Pure hints: byte-identical. */
static inline void ext_prefetch_chain_lists_ahead(const mem_chain_v *chain_ar, int l,
                                                  int nseq, int d)
{
    if (l + d < nseq && chain_ar[l + d].n > 0)
        __builtin_prefetch(chain_ar[l + d].a, 0, 3);
    if (l + d - 1 < nseq && chain_ar[l + d - 1].n > 0 && chain_ar[l + d - 1].a[0].n > 0) {
        const mem_chain_t *c0 = &chain_ar[l + d - 1].a[0];
        const char *ps = (const char *)c0->seeds;
        const size_t bytes = (size_t)c0->n * sizeof(mem_seed_t);
        __builtin_prefetch(ps, 0, 3);
        __builtin_prefetch(bytes > 64 ? ps + 64 : ps + bytes - 1, 0, 3);
    }
}

/* BWAMEM3_DEDUP_STATS=1: count distinct-within-batch (m) vs total (n) extension
 * DP jobs and print the batch dup rate once at exit, with the number of chain
 * candidates the grouping byte-compared and how many of them were the same job:
 * the difference is the compares that fingerprint collisions cost. Measurement
 * only; a single cached-bool branch per batch, inert unless armed. */
static std::atomic<uint64_t> g_dedup_total{0};
static std::atomic<uint64_t> g_dedup_distinct{0};
static std::atomic<uint64_t> g_dedup_cand{0};    /* candidates byte-compared (fingerprint matches) */
static std::atomic<uint64_t> g_dedup_cand_eq{0}; /* ... of which were the same job (a repeat found) */
static inline bool bsw_dedup_stats_on(void)
{
    static const bool on = []() {
        const char *e = getenv("BWAMEM3_DEDUP_STATS");
        return e && *e && !(e[0] == '0' && e[1] == '\0');
    }();
    return on;
}
static struct BswDedupStatsDumper {
    ~BswDedupStatsDumper() {
        if (!bsw_dedup_stats_on()) return;
        uint64_t t = g_dedup_total.load(), d = g_dedup_distinct.load();
        uint64_t c = g_dedup_cand.load(), e = g_dedup_cand_eq.load();
        /* candidates - candidate_matches = byte compares a fingerprint collision cost */
        fprintf(stderr,
            "[dedup-stats] total_jobs=%llu distinct_jobs=%llu perbatch_dup_rate=%.4f"
            " candidates=%llu candidate_matches=%llu\n",
            (unsigned long long)t, (unsigned long long)d,
            t ? 1.0 - (double)d / (double)t : 0.0,
            (unsigned long long)c, (unsigned long long)e);
    }
} g_bsw_dedup_stats_dumper;

/* BWAMEM3_EXT_TIME=1: sum the wall time spent inside bsw_tier_kernel (the
 * extension dedup + banded-SW path) across all worker threads, print at exit.
 * Dedup changes only affect this phase, so a small-read smoke run reports the
 * extension delta directly instead of burying it under the fixed index-load +
 * I/O wall. Sums thread-time, which is fine for A/B ratios. Inert unless armed. */
static std::atomic<uint64_t> g_ext_ns{0};
static inline bool bsw_ext_time_on() {
    static const bool on = []() {
        const char *e = getenv("BWAMEM3_EXT_TIME");
        return e && *e && !(e[0] == '0' && e[1] == '\0');
    }();
    return on;
}
static struct BswExtTimeDumper {
    ~BswExtTimeDumper() {
        if (bsw_ext_time_on())
            fprintf(stderr, "[ext-time] bsw_tier_kernel_thread_ms=%.1f\n",
                    g_ext_ns.load() / 1e6);
    }
} g_bsw_ext_time_dumper;
struct BswExtTimer {
    std::chrono::steady_clock::time_point t0;
    bool on;
    BswExtTimer() : on(bsw_ext_time_on()) {
        if (on) t0 = std::chrono::steady_clock::now();
    }
    ~BswExtTimer() {
        if (on) g_ext_ns.fetch_add(
            (uint64_t)std::chrono::duration<double, std::nano>(
                std::chrono::steady_clock::now() - t0).count(),
            std::memory_order_relaxed);
    }
};

/* The dedup's per-batch fingerprint table: open addressing, linear probe, at
 * most half full (capacity the power of two >= 2n, at least 16). A slot holds a
 * fingerprint and the latest group with it (the head of that fingerprint's
 * chain; next_grp links the older ones). Slots are stamped with the call's
 * generation, so a slot from an earlier call reads as empty and the table is
 * not cleared per call; it is zeroed only when it grows or the 32-bit stamp
 * wraps. The table is per thread and only grows (16 B per slot).
 *
 * The grouping pass hints the slot of the pair BSW_DEDUP_TABLE_PF_AHEAD ahead
 * (the fingerprints are computed in a pass of their own first), so the probe,
 * a random access into a table of up to 64 B per pair, rarely waits on memory. */
static constexpr int BSW_DEDUP_TABLE_PF_AHEAD = 16;
struct BswDedupSlot { uint64_t fp; int32_t head; uint32_t gen; };
static_assert(sizeof(BswDedupSlot) == 16, "BswDedupSlot: one slot, 16 bytes");
struct BswDedupTable {
    std::vector<BswDedupSlot> slots;
    size_t   mask = 0;
    uint32_t gen  = 0;
    void begin(int n) {
        size_t cap = 16;
        while (cap < 2 * (size_t)n) cap <<= 1;
        if (slots.size() < cap) {
            slots.assign(cap, BswDedupSlot{0, -1, 0});   /* gen 0 is never a live stamp */
        }
        mask = cap - 1;
        if (++gen == 0) {                                /* stamp wrapped: clear once */
            for (BswDedupSlot &e : slots) e.gen = 0;
            gen = 1;
        }
    }
    size_t home(uint64_t fp) const { return (size_t)((fp * 0x9E3779B97F4A7C15ULL) >> 32) & mask; }
    void prefetch(uint64_t fp) const { __builtin_prefetch(&slots[home(fp)], 1, 3); }
    /* The slot holding fp, or the empty slot where it goes, claimed for fp with
     * head -1. The table is at most half full, so the probe ends. */
    BswDedupSlot &find(uint64_t fp) {
        size_t at = home(fp);
        while (slots[at].gen == gen && slots[at].fp != fp) at = (at + 1) & mask;
        BswDedupSlot &e = slots[at];
        if (e.gen != gen) { e.fp = fp; e.head = -1; e.gen = gen; }
        return e;
    }
};

/* Dedup wrapper over bsw_score_batch: score each distinct (seq1,seq2,h0) job
 * once within this batch and copy its result to the repeats. Byte-identical to
 * scoring all n: every candidate sharing a fingerprint is byte-verified
 * (memcmp on both sequences) before its result is reused, so a fingerprint
 * collision can only cost an extra memcmp, never a wrong or lost dedup.
 *
 * The distinct jobs are scored in place, in pa itself, with no copy of them.
 * A first pass fingerprints each pair; a second looks each fingerprint up in a
 * per-thread open table (BswDedupTable) and assigns the pair a group (the first
 * occurrence of a job is its group's representative). A batch with no repeat
 * (m == n) is then scored as is, exactly as with dedup off. Otherwise a third
 * pass partitions pa into [repeats | reps] by swapping each rep found in
 * pa[0, nd) with a repeat found in pa[nd, n) (nd = n - m repeats; at most nd
 * swaps, none for the reps already in place). The kernel scores the m reps at
 * pa + nd, so its padding lanes land past pa[n), in the slack the caller keeps
 * for the dedup-off call, and each repeat in pa[0, nd) then takes its group's
 * result. The partition changes only which pairs share a SIMD lane group (the
 * tier's length sort already reorders them), and every pair is scored in its own
 * lane, so the results do not depend on it. The caller reads every pair back
 * by (seqid, regid), in any order.
 */
static inline void bsw_tier_kernel(BswMethTier tier, IBandedPairWiseSW *bsw,
        SeqPair *pa, uint8_t *ref, uint8_t *qer, int n, int nthreads, int32_t w,
        SeqPair *sort_scratch, int32_t *hist)
{
    if (n <= 0) return;
    BswExtTimer _ext_timer;           /* inert unless BWAMEM3_EXT_TIME set */
    const int mode = bsw_dedup_mode();
    if (mode == BSW_DEDUP_OFF || n < 2) {
        bsw_score_batch(tier, bsw, pa, ref, qer, n, nthreads, w, sort_scratch, hist);
        return;
    }
    if (mode == BSW_DEDUP_AUTO) {
        net_maybe_reprobe(n);
        if (g_net_state.load(std::memory_order_relaxed) == NET_LATCH_OFF) {
            bsw_score_batch(tier, bsw, pa, ref, qer, n, nthreads, w, sort_scratch, hist);
            return;   /* net-cycles controller measured dedup net-negative here */
        }
    }

    /* net-cycles controller: while measuring (AUTO), run the dedup path AND
     * time it, so the ON/OFF decision comes from observed net wall (see
     * net_observe). net_t0 spans everything the OFF path would NOT do; the
     * kernel call is timed separately and subtracted out to isolate the
     * dedup-wrapper overhead from the DP-kernel cost. */
    const bool net_measure = (mode == BSW_DEDUP_AUTO
                        && g_net_state.load(std::memory_order_relaxed) == NET_MEASURING);
    std::chrono::steady_clock::time_point net_t0;
    int64_t net_total_cells = 0, net_dp_cells = 0;
    double  net_kernel_ns = 0.0;
    /* Banded-SW cost model: a job computes ~ len2 * band cells, NOT len1*len2 --
     * the band (2w+1, capped by the target length) is far narrower than len1, so
     * len1*len2 wildly over-weights long targets and skews the per-cell rate,
     * biasing the ON/OFF decision toward OFF. min(len1, 2w+1) is the true DP width. */
    const int64_t net_band = 2 * (int64_t)w + 1;
    if (net_measure) net_t0 = std::chrono::steady_clock::now();

    static thread_local std::vector<int> grp;       /* per pair: its group */
    static thread_local std::vector<int> rep_of;    /* per group: its rep's index in pa (pass 1) */
    static thread_local std::vector<int> next_grp;  /* per group: the previous group with its fingerprint, -1 = none */
    static thread_local std::vector<int> slot_of;   /* per group: the slot its scored rep landed in */
    static thread_local std::vector<uint64_t> fps;  /* per pair: its fingerprint */
    static thread_local BswDedupTable tab;

    /* Under the probe rung's band needs the width a pair runs at depends on probe bands, and
     * the rung certifies each pair at its own need, so two jobs share a result only if their
     * probe bands match too: a copy with a wider need must not take a result scored below
     * it. (They match whenever the sequences and h0 do, as the probe band is computed from
     * those alone; this only makes the dedup not depend on it.) */
    const bool key_probe_band = bsw->lane_band_slack() >= 0;
    grp.resize((size_t)n);   /* every entry is written below */
    fps.resize((size_t)n);
    rep_of.clear();
    next_grp.clear();

    /* Pass 0: fingerprint every pair, so the grouping pass can hint the table
     * slot of a pair BSW_DEDUP_TABLE_PF_AHEAD pairs ahead. */
    for (int i = 0; i < n; i++) {
        ext_prefetch_job_ahead(pa, i, n, ref, qer);
        const int len1 = pa[i].len1, len2 = pa[i].len2;
        if (net_measure) {
            const int64_t cells = (int64_t)len2 * ((int64_t)len1 < net_band ? (int64_t)len1 : net_band);
            net_total_cells += cells;
        }
        fps[i] = bsw_job_hash(ref + pa[i].idr, len1, qer + pa[i].idq, len2, pa[i].h0);
    }
    /* Test seam (bsw_dedup_set_fingerprint_override): one fingerprint for every pair, so the
     * byte compare alone must keep distinct jobs apart. One load per batch when unset. */
    if (g_bsw_fp_override_on) for (int i = 0; i < n; i++) fps[i] = g_bsw_fp_override;

    tab.begin(n);
    int64_t n_cand = 0;   /* chain candidates byte-compared, for BWAMEM3_DEDUP_STATS */
    for (int i = 0; i < n; i++) {
        if (i + BSW_DEDUP_TABLE_PF_AHEAD < n) tab.prefetch(fps[i + BSW_DEDUP_TABLE_PF_AHEAD]);
        const uint8_t *s1 = ref + pa[i].idr; const int len1 = pa[i].len1;
        const uint8_t *s2 = qer + pa[i].idq; const int len2 = pa[i].len2;
        const int      h0 = pa[i].h0;

        /* Dedup against the distinct jobs already seen in THIS batch. Every
         * candidate sharing this fingerprint is byte-compared (walking the
         * intrusive chain), so a fingerprint collision costs an extra memcmp --
         * it never SPLITS a true group and loses the dedup, which a single-slot
         * map would on collision. Distinct groups never compare equal, so at
         * most one candidate on a chain matches and the walk order is free. */
        int g = -1;
        BswDedupSlot &slot = tab.find(fps[i]);   /* this fingerprint's slot; head -1 if new */
        for (int cand = slot.head; cand >= 0; cand = next_grp[cand]) {
            n_cand++;
            const SeqPair &rep = pa[rep_of[cand]];
            if (rep.len1 == len1 && rep.len2 == len2 && rep.h0 == h0
                && (!key_probe_band || rep.probe_band == pa[i].probe_band)
                && memcmp(ref + rep.idr, s1, (size_t)len1) == 0
                && memcmp(qer + rep.idq, s2, (size_t)len2) == 0) { g = cand; break; }
        }
        if (g < 0) {
            g = (int)rep_of.size();
            rep_of.push_back(i);
            next_grp.push_back(slot.head);   /* the new group's chain-next is the old head (-1 = end) */
            slot.head = g;
        }
        grp[i] = g;
    }

    const int m  = (int)rep_of.size();
    const int nd = n - m;   /* repeats */
    if (bsw_dedup_stats_on()) {   /* count distinct-within-batch vs total */
        g_dedup_total.fetch_add((uint64_t)n, std::memory_order_relaxed);
        g_dedup_distinct.fetch_add((uint64_t)m, std::memory_order_relaxed);
        g_dedup_cand.fetch_add((uint64_t)n_cand, std::memory_order_relaxed);
        g_dedup_cand_eq.fetch_add((uint64_t)nd, std::memory_order_relaxed);  /* each repeat matched exactly one candidate */
    }

    if (nd > 0) {
        /* Partition into [repeats | reps]: a pair is its group's rep iff
         * rep_of[grp[i]] == i. Swap each rep in pa[0, nd) with the next repeat
         * in pa[nd, n); the two counts are equal, so the scan cannot run off. */
        for (int lo = 0, hi = nd; lo < nd; lo++) {
            if (rep_of[grp[lo]] != lo) continue;              /* a repeat: stays */
            while (rep_of[grp[hi]] == hi) hi++;               /* next repeat behind nd */
            std::swap(pa[lo], pa[hi]);
            std::swap(grp[lo], grp[hi]);
            hi++;
        }
        /* Tag each rep's group in the `id` field before scoring permutes
         * pa[nd, n). The kernels write `id` only on the padding lanes
         * (pairArray[ii].id = ii for ii >= numPairs), never on a real slot, and
         * the length sorts move whole SeqPairs, so `id` survives the reorder.
         * Nothing reads a real pair's `id` after the call. */
        for (int k = nd; k < n; k++) pa[k].id = grp[k];
    }
    SeqPair *reps = pa + nd;
    if (net_measure)
        for (int k = 0; k < m; k++) { const int64_t l1 = reps[k].len1;
            net_dp_cells += (int64_t)reps[k].len2 * (l1 < net_band ? l1 : net_band); }

    std::chrono::steady_clock::time_point net_k0;
    if (net_measure) net_k0 = std::chrono::steady_clock::now();
    bsw_score_batch(tier, bsw, reps, ref, qer, m, nthreads, w, sort_scratch, hist);
    if (net_measure)
        net_kernel_ns = std::chrono::duration<double, std::nano>(
                            std::chrono::steady_clock::now() - net_k0).count();

    if (nd > 0) {
        /* Map each group to its scored rep's slot by the `id` tag set above.
         * `id` is kernel-controlled: guard it before indexing so a tier that
         * violates the "id survives untouched on real slots" contract fails
         * loudly (xassert fires under -DNDEBUG too) instead of reading out of
         * bounds. Then copy each repeat its group's result. */
        slot_of.resize((size_t)m);
        for (int k = 0; k < m; k++) {
            const int32_t rk = reps[k].id;
            xassert(rk >= 0 && rk < m, "dedup scatter: kernel-controlled id out of [0, m)");
            slot_of[rk] = k;
        }
        for (int j = 0; j < nd; j++)
            bsw_apply_result(pa[j], reps[slot_of[grp[j]]]);
    }

    /* net-cycles decision: overhead = whole dedup wrapper minus the kernel; the
     * benefit is the kernel time the skipped duplicate cells would have cost, at
     * this batch's measured per-cell rate. Feed the signed net to the controller. */
    if (net_measure && net_dp_cells > 0 && net_kernel_ns > 0.0) {
        const double total_ns = std::chrono::duration<double, std::nano>(
                                    std::chrono::steady_clock::now() - net_t0).count();
        const double overhead_ns  = total_ns - net_kernel_ns;
        const double c_cell       = net_kernel_ns / (double)net_dp_cells;
        const double cells_saved  = (double)(net_total_cells - net_dp_cells);
        const double benefit_ns   = cells_saved * c_cell;
        net_observe(overhead_ns - benefit_ns, n);
    }
}

/* Test seam (bwamem.h): one tier call as bsw_run_tier makes it outside --meth, through the
 * dedup wrapper, the per-call sort and the 8-to-16 divert. Not called by the aligner. It
 * passes nthreads = 1, the only value the aligner's tier calls pass (mem_chain2aln_across_reads_V2);
 * with that constant this second caller of bsw_tier_kernel leaves the aligner's code for
 * bsw_run_tier, bsw_tier_kernel and bsw_score_batch as it was without the seam. */
static_assert(BSW_EXT_CALL_8_MAX_W == BSW8_MAX_W, "bwamem.h's BSW_EXT_CALL_8_MAX_W must track BSW8_MAX_W");
void bsw_extend_tier_call(BswExtCall tier, IBandedPairWiseSW *bsw, SeqPair *pa, uint8_t *ref,
                          uint8_t *qer, int n, int32_t w, SeqPair *sort_scratch, int32_t *hist)
{
    xassert(tier == BSW_EXT_CALL_SCALAR || tier == BSW_EXT_CALL_16 || tier == BSW_EXT_CALL_8,
            "bsw_extend_tier_call: unknown tier");
    const BswMethTier t = tier == BSW_EXT_CALL_8  ? BSW_TIER_8
                        : tier == BSW_EXT_CALL_16 ? BSW_TIER_16
                        :                           BSW_TIER_SCALAR;
    bsw_tier_kernel(t, bsw, pa, ref, qer, n, /*nthreads=*/1, w, sort_scratch, hist);
}

/* Dispatch one tier of `nump` pairs. Non-meth: a single call on `sym` with the
 * original `base_scratch` (= seqPairArrayAux). Meth: 3-way in-place partition by
 * hypothesis, then one call per non-empty run on the matching object, using
 * `meth_scratch` (= the retry loop's pair_ar_aux, always distinct from pair_ar)
 * as the sort scratch. */
static inline void bsw_run_tier(BswMethTier tier, const mem_opt_t *opt,
        IBandedPairWiseSW *sym, IBandedPairWiseSW *ot, IBandedPairWiseSW *ob,
        SeqPair *pair_ar, uint8_t *ref, uint8_t *qer, int nump,
        int nthreads, int32_t w,
        SeqPair *base_scratch, SeqPair *meth_scratch, int32_t *hist)
{
    if (nump <= 0) return;
    if (!opt->meth_mode) {
        bsw_tier_kernel(tier, sym, pair_ar, ref, qer, nump, nthreads, w,
                        base_scratch, hist);
        return;
    }
    /* --meth-context cpg needs no routing here: the OT/OB objects score their
     * CpG-labelled targets in the kernels' CpG arm (set_meth_cpg, set where they
     * are built), on every tier, and the SYM pairs carry plain targets. */
    /* Dutch-flag partition into [OT (key 0) | OB (key 1) | SYM (key 2)]. Order
     * within/among runs is irrelevant: the kernel re-sorts by length and the
     * caller maps each result back to its alnreg by seqid/regid. */
    int lo = 0, mid = 0, hi = nump - 1;
    while (mid <= hi) {
        const SeqPair *sp = &pair_ar[mid];
        /* strand-adjusted hypothesis (see mem_alnreg_t.meth_strand_hyp): the
         * extension matrix must match the conversion direction AS SEEN against
         * the (possibly RC) reference window, not the raw genome-strand hypothesis. */
        /* Both staging sites copy it into the pair (sp.meth_hyp), so the key
         * is read from the pair being moved rather than through its read's
         * region array, two dependent loads a pair on every tier call. */
        const int h = sp->meth_hyp;
        int key = (h < 0) ? 2 : ((h & 1) ? 0 : 1);
        if (key == 0)      { SeqPair t = pair_ar[lo]; pair_ar[lo]  = pair_ar[mid]; pair_ar[mid] = t; lo++; mid++; }
        else if (key == 1) { mid++; }
        else               { SeqPair t = pair_ar[mid]; pair_ar[mid] = pair_ar[hi]; pair_ar[hi]  = t; hi--; }
    }
    int n_ot = lo, n_ob = mid - lo, n_sym = nump - mid;
    bsw_tier_kernel(tier, ot,  pair_ar,       ref, qer, n_ot,  nthreads, w, meth_scratch, hist);
    bsw_tier_kernel(tier, ob,  pair_ar + lo,  ref, qer, n_ob,  nthreads, w, meth_scratch, hist);
    bsw_tier_kernel(tier, sym, pair_ar + mid, ref, qer, n_sym, nthreads, w, meth_scratch, hist);
}

/* The rung's finalize blocks call the ugp_record_*_outcome profiling hooks, which are
 * defined further below (after the rung). Those calls compile only under the profiling
 * build (-DBWAMEM3_UGP_PROFILE=1, off by default), so forward-declare them here to avoid
 * a use-before-definition under that flag. No effect on the default (non-profiling) build. */
#if BWAMEM3_UGP_PROFILE
static inline void ugp_record_left_outcome(const SeqPair *sp, int a_match, int tid);
static inline void ugp_record_right_outcome(const SeqPair *sp, int tid);
#endif

/* ------------------------------------------------------------------------
 * Certified probe rung (tier-parameterized; see `tier`).
 *
 * 8-bit tier: its ladder starts at opt->w, so short-read extensions that carry a proven
 * probe band still pay the full-width band. This rung gives it a narrow probe it lacked.
 * 16-bit tier: its ladder already probes narrow (first rung INIT_W(opt->w) = 20); here the
 * rung REPLACES that single uniform-20 probe with a per-w_need bucketed one and the caller
 * then starts the ladder at opt->w. Both are byte-identical by the same certificate, and both
 * feed the identical downstream ladder. This rung runs the eligible pairs at the probe width
 * BEFORE the ladder and finalizes only those band_cert_accept certifies there --
 * byte-identical to the full-width ladder result, by the same certificate the
 * other tiers ship (band_cert_accept's w < opt->w branch: the S - pen_clip anchor
 * pins score/qle/tle/gscore/gtle and the clip decision; mem_band_cert_params_safe
 * -- implied by opt->band_cert, see fastmap.cpp -- pins the control flow, and its
 * w0 = 20 conditions cover a 20-wide probe verbatim; wider bucket ceilings re-check
 * that envelope at their own width via mem_band_cert_params_safe_w, see Gate B below).
 *
 * Eligibility (gate A): opt->band_cert AND tb != 0 AND w_need(tb) <= w_cap, where tb is the
 * pair's probe_band and w_cap is the widest width whose control-flow envelope still holds
 * (Gate B): the widest admissible bucket ceiling above ADAPTIVE_BAND_START (30 at default
 * params, 24 when only 30 fails), else ADAPTIVE_BAND_START itself, the width the startup
 * gate proved (-d 68..79 or -w 30..35 at default scoring). A bucket runs at
 * min(ceiling, w_cap). probe_band equals tight_band on a TIGHT pair and is also set on
 * non-HIT pairs with FP_TIGHT_MAX < len2 <= FP_N_MAX, whose tight_band stays 0 for
 * --adaptive-band (see FP_TIGHT_MAX in ungapped_ext.h), and on non-HIT pairs whose band
 * numerator is <= 0, as the negative marker FP_PROBE_BAND_NUM0 (w_need = clip slack) where
 * tight_band keeps its 0 sentinel; tb picks only the bucket, and neither the certificate
 * nor the envelope depends on tb or on len2. Ineligible pairs (no proof, or a band wider
 * than w_cap) skip the rung and reach the untouched ladder unchanged. Uncertified pairs
 * GAP2-restore a->score and fall through to the ladder too. The rung returns the count of
 * pairs left for the ladder (ineligible + uncertified), compacted to the front of pair_ar.
 *
 * The bucket call scores a sub-slice of pair_ar, so its padding-lane overshoot
 * would clobber the following region: guard the sym object for its duration
 * (OT/OB are already guarded under --meth). pen_clip / is_left select the
 * extension-direction clip penalty and profiling hook.
 * ------------------------------------------------------------------------- */
/* Forward declarations: the certified probe rung below records post-SW outcomes
 * through these profiling helpers, whose definitions live after the ladder
 * blocks further down this file. */
static inline void ugp_record_left_outcome(const SeqPair *sp, int a_match, int tid);
static inline void ugp_record_right_outcome(const SeqPair *sp, int tid);

/* Lanes in one SIMD group at the dispatched tier (BWAMEM3_FORCE_TIER included), which the bucket
 * carry rounds to: 64 / 32 / 16 8-bit lanes on AVX-512BW / AVX2 / 128-bit, half for 16-bit, 1 in a
 * scalar build. Under BswSmallNarrow (Zen 4) small calls run on AVX2, whose groups divide these, so
 * the rounding only costs time there, never output. Must match SIMD_WIDTH8 of the tier's kernel.
 * The final `: 1` (BSW_TIER_SCALAR) arm is unreachable: the rung only passes BSW_TIER_16 / _8. */
static int bsw_rung_group_lanes(BswMethTier tier)
{
#if !HAVE_BSW_VECTOR_8_16
    (void)tier;
    return 1;
#else
    static const int lanes8 = [] {
        bwamem3_simd_init();   /* idempotent; guarantees the tier is set */
        switch (bwamem3_simd_tier()) {
        case BWAMEM3_TIER_AVX512BW: return 64;
        case BWAMEM3_TIER_AVX2:     return 32;
        default:                    return 16;
        }
    }();
    return tier == BSW_TIER_8 ? lanes8 : tier == BSW_TIER_16 ? lanes8 / 2 : 1;
#endif
}

/* Opt-in regression seam: inspect extension scores and region coordinates before CIGAR
 * reconstruction can mask a difference. One fprintf keeps each row intact across worker
 * threads. Columns after the tag: stage, read id, regid, is_left, read name, len2,
 * probe_band, eligible, score, truesc, qb, rb, qe, re (rb and re are int64), w. */
static inline bool band_cert_trace_enabled()
{
    static const bool enabled = [] {
        const char *e = getenv("BWA3_BAND_CERT_TRACE");
        return e && strcmp(e, "1") == 0;
    }();
    return enabled;
}

static inline void band_cert_trace(const char *stage, const SeqPair *sp,
        const bseq1_t *seq, int is_left, int eligible, const mem_alnreg_t *a)
{
    if (!band_cert_trace_enabled()) return;
    fprintf(stderr, "[band-cert-trace]\t%s\t%d\t%d\t%d\t%s\t%d\t%d\t%d\t%d\t%d"
            "\t%d\t%" PRId64 "\t%d\t%" PRId64 "\t%d\n",
            stage, seq[sp->seqid].id, sp->regid, is_left, seq[sp->seqid].name,
            sp->len2, (int)sp->probe_band, eligible, a->score, a->truesc,
            a->qb, a->rb, a->qe, a->re, a->w);
}

/* BWA3_PROBE_RUNG_LANE_BAND: 1 runs the pairs of a certified probe-rung bucket call at their band
 * needs where the kernel path allows (a lane group's widest w_need on the group-width paths, each
 * pair's own on the per-lane drivers; see bsw_tb_probe_rung), 0 runs every group at the bucket's width. Default 1 on
 * every architecture. A value other than 0 or 1 is reported and takes the default. Either setting is
 * byte-identical. */
static bool probe_rung_lane_band_enabled()
{
    const int dflt = 1;
    int v = rescue_env_int("BWA3_PROBE_RUNG_LANE_BAND", dflt);
    if (v > 1) {
        fprintf(stderr, "ERROR: BWA3_PROBE_RUNG_LANE_BAND=\"%s\" is not 0 or 1; using %d.\n",
                getenv("BWA3_PROBE_RUNG_LANE_BAND"), dflt);
        v = dflt;
    }
    return v != 0;
}
/* w_need histogram slots for the BWA3_PROBE_RUNG_STATS lane line; every w_need is <= w_cap <= 30,
 * and one below 0 (a negative pen_clip makes the clip slack negative; mem refuses -L below 0)
 * is reported as 0. */
#define PROBE_RUNG_LANE_HIST 32

/* The 16-bit ladder's narrow rung (band_cert, w = INIT_W(opt->w) < opt->w) finalizes a pair only
 * when its certificate holds at that width, which needs a score within about w * e_min of the
 * pair's perfect score. Long pairs rarely get there: on long single-end reads (53-1040 bp) the
 * rung accepted 55-81% of the pairs whose shorter side is under 96 bases, 37% at 128-159, 28% at
 * 160-191, 19% at 192-223 and at most 10% from 224 on, while the narrow run costs about a quarter
 * of the opt->w run that every rejected pair then makes as well. Pairs at or past this length (min(len1, len2)) skip
 * the narrow rung and start at opt->w. That is the non-adaptive ladder for those pairs, which the
 * certified ladder is byte-identical to by construction (see band_cert_accept), so only the work
 * changes. Certified ladder only (opt->band_cert): --adaptive-band's narrowing rung is untouched.
 * BWA3_BSW16_PROBE_MAXLEN overrides the length; 0 keeps every pair on the rung. */
#define BSW16_PROBE_MAXLEN_DEFAULT 160
static int bsw16_probe_maxlen()
{
    static const int v = rescue_env_int("BWA3_BSW16_PROBE_MAXLEN", BSW16_PROBE_MAXLEN_DEFAULT);
    return v;
}
/* Move the pairs of pa[0, n) that skip the 16-bit narrow rung at cutoff maxlen (min(len1, len2)
 * >= maxlen > 0; at maxlen <= 0 none does) to the front; returns how many. The order of the pairs
 * does not matter to the ladder: the kernels sort their batch and every result goes back through
 * (seqid, regid). The rung then runs on the tail, whose end is the array's end as before, so the
 * kernels' lane padding past it lands where it always did. Declared in bwamem.h for
 * test/unit/test_bsw16_probe_skip.cpp; the aligner calls it at bsw16_probe_maxlen(). */
int bsw16_probe_skip_front_at(SeqPair *pa, int n, int maxlen)
{
    if (maxlen <= 0) return 0;
    int k = 0;
    for (int l = 0; l < n; l++) {
        if ((pa[l].len1 < pa[l].len2 ? pa[l].len1 : pa[l].len2) >= maxlen) {
            if (l != k) std::swap(pa[l], pa[k]);
            k++;
        }
    }
    return k;
}
static int bsw16_probe_skip_front(SeqPair *pa, int n)
{
    return bsw16_probe_skip_front_at(pa, n, bsw16_probe_maxlen());
}

/* BWA3_PROBE_RUNG_STATS=1: the probe rung's opt-in routing records on stderr ([probe-rung],
 * [probe-rung-lanes] and [probe-rung-skip16]), so regression tests can tell a bypassed rung or
 * an unused knob from byte-identical output. */
static bool probe_rung_stats_enabled()
{
    static const bool on = [] {
        const char *e = getenv("BWA3_PROBE_RUNG_STATS");
        return e && strcmp(e, "1") == 0;
    }();
    return on;
}

/* With BWA3_PROBE_RUNG_STATS=1, one [probe-rung-skip16] line per 16-bit ladder that ran the
 * skip, printed after its narrow rung's call: how many of its n pairs skipped the narrow rung
 * (bsw16_probe_skip_front) and the caller's derived count, ran = n - skipped.
 * This is not an independent count of pairs scored by the kernel. */
static void probe_rung_report_skip16(int is_left, int skipped, int n, int ran)
{
    if (n > 0 && probe_rung_stats_enabled())
        fprintf(stderr, "[probe-rung-skip16] side=%s maxlen=%d skipped=%d of=%d ran=%d\n",
                is_left ? "left" : "right", bsw16_probe_maxlen(), skipped, n, ran);
}

/* Clip slack for the probe's width choice; non-positive extension uses the startup band. */
int mem_probe_clip_slack(int pen_clip, int e_min)
{
    return e_min > 0 ? (int)(((int64_t)pen_clip + e_min - 1) / e_min) : ADAPTIVE_BAND_START;
}

static inline int bsw_tb_probe_rung(BswMethTier tier, const mem_opt_t *opt, mem_alnreg_v *av_v,
        IBandedPairWiseSW *sym, IBandedPairWiseSW *ot, IBandedPairWiseSW *ob,
        SeqPair *pair_ar, uint8_t *ref, uint8_t *qer, int nump,
        int nthreads, SeqPair *scratch, int32_t *hist,
        const bseq1_t *seq_, int pen_clip, int is_left, int tid)
{
    if (nump <= 0 || !opt->band_cert) return nump;
    const bool want_seedcov = mem_want_seedcov(opt);

    /* Quantized bucket ceilings. A pair runs at the smallest ceiling >= its w_need, so a
     * proven-narrow pair does its DP at a band near its tb rather than the uniform probe
     * width -- the whole point, since on the short 8-bit extensions band 20 costs about
     * what band opt->w does. The certificate is evaluated at the bucket ceiling W_b >= tb,
     * so acceptance is byte-identical for every ceiling.
     *
     * The ceilings are 8 apart, not 4: every non-empty bucket is its own bsw_run_tier call
     * (a length sort, a wrapper setup and a partial last lane group), and on the short-read
     * cases fewer, fuller calls cost less than the narrower bands save.
     *
     * Gate B: ceilings ABOVE ADAPTIVE_BAND_START (20) recover the ~10-17% of eligible pairs
     * whose w_need exceeds the startup probe width. They may only be used where the certificate's
     * control-flow envelope still holds AT the wider band, so each such ceiling is admitted only
     * when mem_band_cert_params_safe_w(opt, W_b) passes. Because that predicate tightens
     * monotonically in W_b, the admissible ceilings form a prefix up to a single cap w_cap
     * (= 30 at default params, where the zdrop margin binds: zdrop 100 > 7 + 3*30). Ceilings
     * <= 20 are already covered by the startup gate (opt->band_cert on <=> _w(opt,20) passed).
     * 20 itself is not a ceiling: w_cap starts there and stays there when 24 fails, and a
     * bucket whose ceiling exceeds w_cap runs at w_cap instead (Wb below), so the pairs
     * with w_need 17..20 still certify in the rung, at 20. */
    static const int32_t BUCKET_CEIL[] = {8, 16, 24, 30};
    const int NBUCK = (int)(sizeof(BUCKET_CEIL) / sizeof(BUCKET_CEIL[0]));
    int w_cap = ADAPTIVE_BAND_START;   /* the startup gate's width: always admissible */
    for (int b = 0; b < NBUCK; b++) {
        const int32_t Wc = BUCKET_CEIL[b];
        if (Wc <= ADAPTIVE_BAND_START) continue;
        if (!mem_band_cert_params_safe_w(opt, Wc)) break;  /* monotone: wider ceilings also fail */
        w_cap = Wc;
    }

    /* The certificate at run width W_b needs W_b >= tb + ceil(pen_clip/e_min): the probe band is
     * anchored on the raw ungapped score with no clip slack, but the accept below certifies at
     * S - pen_clip (the direction's clip). So key eligibility and buckets on the width the
     * certificate actually demands, w_need = tb + clip_slack, NOT tb -- otherwise the modal
     * ungapped-optimal pair (sc == max_sc_proof) fails the certificate by exactly that margin and
     * re-runs the ladder. This is a heuristic width choice only; the certificate is still evaluated
     * at the actual run width, so byte-identity is unchanged. */
    const int e_min = opt->e_del < opt->e_ins ? opt->e_del : opt->e_ins;
    const int clip_slack = mem_probe_clip_slack(pen_clip, e_min);
    /* A negative probe band is FP_PROBE_BAND_NUM0 (ungapped_ext.h): a non-HIT pair whose band
     * numerator is <= 0 needs no width beyond the clip slack, so it probes as tb = 0. */
    auto w_need_of = [&](int tb) { return bsw_probe_w_need(tb, clip_slack); };

    /* Band needs (BWA3_PROBE_RUNG_LANE_BAND; default on). A bucket call
     * runs at its ceiling Wb, but each of its pairs only needs w_need <= Wb: every eligible pair
     * has w_need <= w_cap, and a pair only ever moves UP the ceilings (its own bucket, or a
     * wider one by the carry below). With the knob on, the kernel object is given the clip
     * slack (set_lane_band_slack) and runs each lane group at the widest w_need among its pairs
     * on the group-width paths (the batch wrappers and the AVX2 8-bit lane-compaction driver;
     * the NEON and AVX-512BW 8-bit and every 16-bit compaction driver run each lane at its own;
     * see IBandedPairWiseSW::set_lane_band_slack), Wg with w_need <= Wg <= Wb, as a call at Wg would: a
     * group whose pairs all need less than Wb does fewer band columns and stops its rows
     * sooner. The group shares one width because its column range is the union of its lanes'
     * bands, and only the columns inside every lane's band take the kernels' unmasked cell
     * loop: lanes narrower than their neighbours would save nothing and cost masked cells.
     * The accept below certifies each pair at Wl = its own w_need. Byte-identical: band_cert_ok
     * only gets easier as the width grows, so passing at Wl <= Wg is passing at Wg, the
     * certificate of the width the pair ran at (Wg <= Wb <= w_cap, inside Gate B's envelope,
     * which only tightens as the width grows); a pair it rejects goes to the ladder as
     * before. Certifying at Wl instead of Wg is only stricter. */
    static const bool lane_band = probe_rung_lane_band_enabled();
    const int lane_slack = lane_band ? clip_slack : -1;

    /* Partition [ineligible | eligible]; eligible = proven narrow (w_need <= w_cap). */
    int n_inelig = 0;
    for (int l = 0; l < nump; l++) {
        int tb = pair_ar[l].probe_band;
        const bool eligible = tb != 0 && w_need_of(tb) <= w_cap;
        band_cert_trace("select", &pair_ar[l], seq_, is_left, eligible,
                        &av_v[pair_ar[l].seqid].a[pair_ar[l].regid]);
        if (!eligible) {
            SeqPair t = pair_ar[n_inelig]; pair_ar[n_inelig] = pair_ar[l]; pair_ar[l] = t;
            n_inelig++;
        }
    }
    int n_elig = nump - n_inelig;
    if (n_elig <= 0) return nump;
    SeqPair *elig = pair_ar + n_inelig;

    /* Counting-sort the eligible pairs into contiguous ceiling-buckets keyed on w_need (scratch
     * as temp; freed before any bsw_run_tier call reuses it as sort scratch). */
    int cnt[NBUCK] = {0}, off[NBUCK] = {0};
    auto bucket_of = [&](int w_need) { int b = 0; while (b < NBUCK - 1 && BUCKET_CEIL[b] < w_need) b++; return b; };
    for (int l = 0; l < n_elig; l++) cnt[bucket_of(w_need_of(elig[l].probe_band))]++;
    for (int b = 1; b < NBUCK; b++) off[b] = off[b - 1] + cnt[b - 1];
    { int cur[NBUCK]; for (int b = 0; b < NBUCK; b++) cur[b] = off[b];
      for (int l = 0; l < n_elig; l++) { int b = bucket_of(w_need_of(elig[l].probe_band)); scratch[cur[b]++] = elig[l]; }
      for (int l = 0; l < n_elig; l++) elig[l] = scratch[l]; }

    /* Opt-in observations use the actual counts on both sides of the carry, so
     * regression tests can distinguish a bypassed rung from byte-identical output. */
    const bool report_routing = probe_rung_stats_enabled();
    int raw_cnt[NBUCK] = {0};
    if (report_routing)
        for (int b = 0; b < NBUCK; b++) raw_cnt[b] = cnt[b];

    /* Carry each bucket's partial last lane group up a ceiling. Every non-empty bucket is
     * its own bsw_run_tier call, and a call's last group runs all its rows at the cost of
     * a full group (its padding lanes leave every row of it in the kernels' masked cell
     * loop). So below the top admissible ceiling a bucket keeps whole groups of
     * group_lanes pairs (bsw_rung_group_lanes: the selected tier's group) and its
     * cnt % group_lanes remainder joins the next ceiling, cascading up to w_cap. It rounds the
     * count before dedup and outside --meth; either can leave a kernel call fewer pairs.
     *
     * Byte-identical for any assignment: the accept below runs band_cert_ok at the width
     * the pair actually ran at or a narrower one (the ceiling Wb, or its own w_need under
     * lane_band, where it ran at its own w_need or its group's widest, between the two), so
     * a certified pair's fields are the full ladder's and an uncertified one falls through,
     * whichever bucket the batch's counts put it in. The
     * one load-bearing bound is Wb <= w_cap (Gate B's envelope), which the run width
     * min(ceiling, w_cap) holds for every bucket; the carry stops at b_top = bucket_of(w_cap),
     * the bucket that runs at w_cap. Every admissible width is below opt->w (the envelope's
     * first-rung condition), so a->w = max_(a->w, Wl) is unchanged (Wl <= Wb, see
     * lane_band). The rest only avoids ladder fallbacks: the carried pairs are each
     * bucket's tail, so segment b ends at or before bucket b's end and no pair runs below its
     * w_need, and a pair that certifies at its own ceiling certifies at a wider one (same
     * in-band optimum S, and band_cert_ok's w >= d_max only gets easier as w grows). */
    /* Small buckets. A bucket call has a fixed cost (the length sort, the dedup wrapper, the
     * kernel's setup and SoA packing) and pays for whole lane groups, so a call of a few dozen
     * pairs costs more per pair than the ladder's opt->w rung, where the same pairs would ride in
     * the partial groups of a much larger call. Real reads hit this: their batches yield few
     * eligible pairs per bucket (chr21 real PE on Zen 3: 20-40 pairs per bucket call against
     * hundreds on simulated reads), and the rung then cost more than it saved. So a bucket with
     * fewer than min_n pairs carries ALL of them up a ceiling, and a top bucket still below
     * min_n is not run: its pairs go to the ladder with the ineligible ones. Byte-identical
     * either way, by the argument below: a pair certified in any bucket gets the full ladder's
     * fields, and a pair the rung does not run is scored by the ladder itself. */
    /* A non-negative integer (rescue_env_int): a malformed or negative value is reported and
     * takes the default, rather than becoming 0 (every bucket to the rung) through atoi. */
    static const int min_groups = rescue_env_int("BWA3_PROBE_RUNG_MIN_GROUPS", 4);
    int skip_top = 0;
    {
      const int group_lanes = bsw_rung_group_lanes(tier);
      /* 64-bit: min_groups is any non-negative int, and floor * lanes must not wrap */
      const int64_t min_n = (int64_t)min_groups * group_lanes;
      const int b_top = bucket_of(w_cap);
      int carry = 0;
      for (int b = 0; b < NBUCK; b++) {
        const int tot = cnt[b] + carry;
        carry = (b < b_top) ? (tot < min_n ? tot : tot % group_lanes) : 0;
        cnt[b] = tot - carry;
      }
      for (int b = 1; b < NBUCK; b++) off[b] = off[b - 1] + cnt[b - 1];
      skip_top = cnt[b_top] > 0 && cnt[b_top] < min_n;
    }

    /* Score each non-empty bucket at its ceiling, capped at w_cap, and certify there;
     * failures from all buckets compact after the ineligible run (write cursor <= read
     * cursor) for the untouched ladder. Guard the sym object: each bucket is a sub-slice. */
    int n_fail = 0;
    for (int b = 0; b < NBUCK; b++) {
      const int32_t Wb = min_(BUCKET_CEIL[b], (int32_t)w_cap);
      const bool to_ladder = skip_top && b == bucket_of(w_cap);
      /* One line per bucket that held pairs, its own or carried in: run, handed to the ladder
       * (ladder=1: count is the pairs the ladder scores instead; width is the one the rung would
       * have run), or carried up whole (count=0, outgoing = incoming + raw), so each record's
       * incoming is the previous record's outgoing. */
      if (report_routing) {
          int incoming = 0;
          for (int j = 0; j < b; j++) incoming += raw_cnt[j] - cnt[j];
          const int outgoing = incoming + raw_cnt[b] - cnt[b];
          if (raw_cnt[b] + incoming > 0)
              fprintf(stderr, "[probe-rung] cap=%d width=%d lanes=%d top=%d raw=%d incoming=%d outgoing=%d count=%d "
                      "ladder=%d\n",
                      w_cap, Wb, bsw_rung_group_lanes(tier), b == bucket_of(w_cap),
                      raw_cnt[b], incoming, outgoing, cnt[b], (int)to_ladder);
      }
      if (cnt[b] <= 0) continue;
      SeqPair *bkt = elig + off[b];
      if (to_ladder) {
        /* Too few to run (see min_groups): the ladder scores them. off[b] >= n_fail, so the
         * compaction never overwrites a pair it has yet to read. */
        for (int l = 0; l < cnt[b]; l++) elig[n_fail++] = bkt[l];
        continue;
      }
      sym->set_guard_overshoot(true);
      /* Band needs for this call only: the ladder's pairs carry probe bands too and must
       * run at the ladder's w, so the slack is cleared as soon as the bucket call returns. */
      if (lane_slack >= 0) {
          sym->set_lane_band_slack(lane_slack);
          if (ot) ot->set_lane_band_slack(lane_slack);
          if (ob) ob->set_lane_band_slack(lane_slack);
      }
      const uint64_t narrow0 = bsw_lane_band_narrow;   /* this thread's kernels; see bandedSWA.h */
      bsw_run_tier(tier, opt, sym, ot, ob,
                   bkt, ref, qer, cnt[b], nthreads, Wb, scratch, scratch, hist);
      const uint64_t narrow = bsw_lane_band_narrow - narrow0;
      if (lane_slack >= 0) {
          sym->set_lane_band_slack(-1);
          if (ot) ot->set_lane_band_slack(-1);
          if (ob) ob->set_lane_band_slack(-1);
      }
      sym->set_guard_overshoot(false);
      /* BWA3_PROBE_RUNG_STATS: the spread of w_need inside this call (the width each pair is
       * certified at with lane_band on; all run and certify at Wb with it off) and how many
       * failed to certify. */
      int lane_hist[PROBE_RUNG_LANE_HIST] = {0};
      long lane_sum = 0;
      const int n_fail0 = n_fail;
      for (int l = 0; l < cnt[b]; l++) {
        ext_prefetch_region_ahead(av_v, bkt, l, cnt[b]);
        SeqPair *sp = &bkt[l];
        mem_alnreg_t *a = &(av_v[sp->seqid].a[sp->regid]);
        int prev = a->score;
        a->score = sp->score;
        /* Fix 2 (branch-A accept): certify at the direction's pen_clip anchor with NO gscore
         * precondition, then let the finalize block below pick branch A (clipped: qle/tle) or
         * branch B (query-end: gscore/gtle) by the same threshold the ladder uses. band_cert_ok
         * at S - pen_clip proves every out-of-band cell scores strictly below S - pen_clip, so the
         * wide run's branch decision and both branches' finalized fields are band-invariant
         * (checked against the kernel update rules). The direction's pen_clip is REQUIRED:
         * min(pen_clip5,pen_clip3) is unsound for branch A under asymmetric -L. This is a SEPARATE
         * accept from the shared band_cert_accept, so the shipped scalar/16-bit probes are untouched. */
        /* The width this pair certifies at: its own w_need under lane_band (it ran at its
         * group's widest, >= this), else Wb. */
        const int32_t Wl = bsw_lane_band(Wb, *sp, lane_slack);
        if (report_routing) {
            /* a negative pen_clip (mem refuses -L below 0; a library caller can still set one)
             * makes the clip slack, and so w_need, negative: report it as 0 */
            const int wn = std::max(0, w_need_of(sp->probe_band));
            lane_hist[wn < PROBE_RUNG_LANE_HIST ? wn : PROBE_RUNG_LANE_HIST - 1]++;
            lane_sum += wn;
        }
        if (band_cert_ok(a->score - pen_clip, sp->h0, sp->len1, sp->len2, Wl, opt)) {
            /* Finalize exactly as the direction's ladder does (LEFT: qb/rb backward, truesc=;
             * RIGHT: qe/re forward, truesc+=, branch B sets qe=l_query). */
            if (is_left) {
#if BWAMEM3_UGP_PROFILE
                ugp_record_left_outcome(sp, opt->a, tid);
#endif
                if (sp->gscore <= 0 || sp->gscore <= a->score - pen_clip) {
                    a->qb -= sp->qle; a->rb -= sp->tle;
                    a->truesc = a->score;
                } else {
                    a->qb = 0; a->rb -= sp->gtle;
                    a->truesc = sp->gscore;
                }
            } else {
#if BWAMEM3_UGP_PROFILE
                ugp_record_right_outcome(sp, tid);
#endif
                if (sp->gscore <= 0 || sp->gscore <= a->score - pen_clip) {
                    a->qe += sp->qle; a->re += sp->tle;
                    a->truesc += a->score - sp->h0;
                } else {
                    int l_query = seq_[sp->seqid].l_seq;
                    a->qe = l_query; a->re += sp->gtle;
                    a->truesc += sp->gscore - sp->h0;
                }
            }
            a->w = max_(a->w, Wl);
            band_cert_trace("rung", sp, seq_, is_left, 1, a);
            if (want_seedcov && a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_) {
                int ii = 0;
                for (ii = 0, a->seedcov = 0; ii < a->c->n; ++ii) {
                    const mem_seed_t *t = &(a->c->seeds[ii]);
                    if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                        t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                        a->seedcov += t->len;
                }
            }
        } else {
            a->score = prev;              /* GAP2 restore (unconditional) */
            elig[n_fail++] = *sp;          /* carry to the ladder */
        }
      }
      if (report_routing) {
          /* One line per bucket call that ran; hist is w_need:count over its pairs, and narrow
           * the lane groups and lanes the kernels ran below width (bsw_lane_band_narrow). */
          char hbuf[16 * PROBE_RUNG_LANE_HIST];
          int hn = 0;
          hbuf[0] = 0;
          for (int k = 0; k < PROBE_RUNG_LANE_HIST && hn < (int)sizeof(hbuf) - 16; k++)
              if (lane_hist[k])
                  hn += snprintf(hbuf + hn, sizeof(hbuf) - hn, "%s%d:%d", hn ? "," : "", k, lane_hist[k]);
          fprintf(stderr, "[probe-rung-lanes] width=%d lane_band=%d count=%d need_sum=%ld failed=%d narrow=%llu hist=%s\n",
                  Wb, lane_slack >= 0, cnt[b], lane_sum, n_fail - n_fail0, (unsigned long long)narrow, hbuf);
      }
    }
    return n_inelig + n_fail;
}

/* Restructured BSW parent function */
#define FAC 8
#define PFD 2

#include "ungapped_ext.h"


/* Q2 helper: bin an extension's final alignment score into one of 8 buckets.
 * Bins: {0-10, 11-25, 26-50, 51-75, 76-100, 101-125, 126-150, 151+}. */
static inline int ugp_score_bin(int s)
{
    if      (s <=  10) return 0;
    else if (s <=  25) return 1;
    else if (s <=  50) return 2;
    else if (s <=  75) return 3;
    else if (s <= 100) return 4;
    else if (s <= 125) return 5;
    else if (s <= 150) return 6;
    else               return 7;
}

/* Q3 helper: bin a "delta from perfect extension" into one of 8 buckets.
 * delta = h0 + a * len2 - aln_score, where (h0 + a * len2) is the score of a
 * hypothetical all-match ungapped extension. delta == 0 ⇒ extension was
 * perfect (HIT path with all matches); delta grows with mismatches and gaps.
 * Bins: {0, 1-5, 6-10, 11-25, 26-50, 51-75, 76-100, 101+}. */
static inline int ugp_delta_bin(int d)
{
    if      (d ==   0) return 0;
    else if (d <=   5) return 1;
    else if (d <=  10) return 2;
    else if (d <=  25) return 3;
    else if (d <=  50) return 4;
    else if (d <=  75) return 5;
    else if (d <= 100) return 6;
    else               return 7;
}

/* Q1+Q2+Q3 outcome helpers. Each post-SW dispatch (LEFT scalar / 16-bit /
 * 8-bit; RIGHT scalar / 16-bit / 8-bit) commits a final outcome and bumps
 * the same set of profiling counters. Hoisted so categorization changes
 * (extra category, adjusted bin edges, fourth tier, ...) live in one place
 * instead of drifting across six near-identical inlined blocks. */
static inline void ugp_record_left_outcome(const SeqPair *sp, int a_match, int tid)
{
    int _u = (sp->qle == sp->tle);
    tprof[UGP_OUTCOME_BASE + 0 * 2 + (_u ? 0 : 1)][tid]++;
    tprof[UGP_SCORE_HIST_BASE + 0 * UGP_SCORE_HIST_NBINS
          + ugp_score_bin(sp->score)][tid]++;
    /* Q3: per-category delta-from-perfect histograms. Non-HIT by
     * construction at the post-SW commit. cat0=ALL; cat1 (ungapped final)
     * or cat2 (gapped final) by sp->qle == sp->tle proxy; cat4
     * (ungap_final ∩ ~HIT) when ungapped. */
    int _perfect = sp->h0 + a_match * sp->len2;
    int _bin_ung = ugp_delta_bin(_perfect - sp->ugp_walk_score);
    int _bin_fin = ugp_delta_bin(_perfect - sp->score);
    tprof[UGP_L_CAT_UNG_BASE + 0 * UGP_CAT_NBINS + _bin_ung][tid]++;
    tprof[UGP_L_CAT_FIN_BASE + 0 * UGP_CAT_NBINS + _bin_fin][tid]++;
    if (_u) {
        tprof[UGP_L_CAT_UNG_BASE + 1 * UGP_CAT_NBINS + _bin_ung][tid]++;
        tprof[UGP_L_CAT_FIN_BASE + 1 * UGP_CAT_NBINS + _bin_fin][tid]++;
        tprof[UGP_L_CAT_UNG_BASE + 4 * UGP_CAT_NBINS + _bin_ung][tid]++;
        tprof[UGP_L_CAT_FIN_BASE + 4 * UGP_CAT_NBINS + _bin_fin][tid]++;
    } else {
        tprof[UGP_L_CAT_UNG_BASE + 2 * UGP_CAT_NBINS + _bin_ung][tid]++;
        tprof[UGP_L_CAT_FIN_BASE + 2 * UGP_CAT_NBINS + _bin_fin][tid]++;
    }
}

static inline void ugp_record_right_outcome(const SeqPair *sp, int tid)
{
    int _u = (sp->qle == sp->tle);
    tprof[UGP_OUTCOME_BASE + 1 * 2 + (_u ? 0 : 1)][tid]++;
    tprof[UGP_SCORE_HIST_BASE + 1 * UGP_SCORE_HIST_NBINS
          + ugp_score_bin(sp->score)][tid]++;
}


/* ------------------------------------------------------------------------
 * Byte-identical contained-seed extension skip (on by default; --keep-contained-ext
 * opts out): the DEFERRAL filter of the two-wave extension, which BWA3_EXT_STAGED=0 selects.
 *
 * A seed s strictly contained (same diagonal, query subinterval) in a longer
 * seed of the same chain is usually dominated by that longer seed's extension:
 * the longest seed on a diagonal is always extended, its alnreg tends to cover
 * s's region, and s's own alnreg is then purged post-extension by the PE18
 * containment purge (Pass 3 of the extension driver). This predicate selects
 * such seeds BEFORE extension so the driver can DEFER them: instead of being
 * staged in the main extension batch, a flagged seed waits until its container
 * has real post-extension coordinates, and only then is the real PE18
 * containment test run against that alnreg. A seed the test confirms is purged
 * (its banded-SW is skipped -- the whole win); a seed it does not confirm is
 * extended in a second batch, so no alnreg flag-OFF would have produced is ever
 * lost. s stays in c->seeds either way, so seedcov/MAPQ are untouched.
 *
 * This is a pure filter: it decides only WHICH seeds are worth deferring, never
 * whether one is purged. It must be a subset of PE18's purge candidates -- the
 * interference guard below mirrors Pass 3's (a comparably-long seed overlapping
 * s on a *different* diagonal forces extension) using seed coordinates -- so
 * the deferred set carries no seed Pass 3 would keep for that reason. The
 * predicate is coordinate-only (no scoring), so it is valid under --meth too.
 * ---------------------------------------------------------------------- */
/* container_si (optional out-param, may be NULL): on a redundant return (1),
 * receives the seed index of the MAX-length same-diagonal container of s. The
 * post-extension guard needs the *outermost* container, not merely the first
 * one found: same-diagonal containment is transitive query-interval
 * containment, so the longest same-diagonal container is the unique outermost
 * one, is never itself contained, and is therefore always a fully-extended
 * root (never deferred) by the time the second wave looks it up. Choosing the
 * max-length (rather than the first-found) container does NOT change the
 * boolean result -- a container exists iff the longest one does. */
static inline int mem_seed_ext_redundant(const mem_chain_t *c, int si,
                                         const uint64_t *srt, int k,
                                         int *container_si)
{
    const mem_seed_t *s = &c->seeds[si];
    long sd = (long)s->rbeg - s->qbeg;
    int has_container = 0, j;
    int best_j = -1, best_len = -1;
    for (j = 0; j < c->n; ++j) {
        if (j == si) continue;
        const mem_seed_t *t = &c->seeds[j];
        if (t->len <= s->len) continue;                    /* strictly longer */
        if ((long)t->rbeg - t->qbeg != sd) continue;       /* same diagonal */
        if (s->qbeg >= t->qbeg && s->qbeg + s->len <= t->qbeg + t->len) {
            has_container = 1;
            /* Track the max-length container (ties: lowest seed index -- the
             * scan is ascending in j and we replace only on strictly greater
             * length). Equal-length same-diagonal containers have identical
             * query intervals, so any is an equally valid outermost root; the
             * deterministic lowest-index tiebreak keeps this stable. */
            if (t->len > best_len) { best_len = t->len; best_j = j; }
        }
    }
    if (!has_container) return 0;
    if (container_si != NULL) *container_si = best_j;
    /* interference guard: mirror PE18 (a seed >= .95*len overlapping s on a
     * different diagonal by >= s->len/4 means s could lead to a distinct aln).
     * Pass 3 consults only the seeds that precede s in the chain's extension
     * order (srt[k+1..], the same order it walks as srt2[k+1..]), skipping the
     * ones it has purged. Scanning exactly srt[k+1..] -- purged or not, since
     * purges are unknown here -- is still a superset of Pass 3's set, so a seed
     * this guard passes is one Pass 3 also finds no interferer for; scanning the
     * later (lower-priority) seeds too only declined deferrals Pass 3 purges. */
    for (int v = k + 1; v < c->n; ++v) {
        const mem_seed_t *u = &c->seeds[(uint32_t)srt[v]];
        if (u->len < s->len * .95) continue;
        if (s->qbeg <= u->qbeg && s->qbeg + s->len - u->qbeg >= s->len >> 2 &&
            u->qbeg - s->qbeg != u->rbeg - s->rbeg) return 0;
        if (u->qbeg <= s->qbeg && u->qbeg + u->len - s->qbeg >= s->len >> 2 &&
            s->qbeg - u->qbeg != s->rbeg - u->rbeg) return 0;
    }
    return 1;
}

/* PE18 inner candidate test: is seed `s` contained in the (extended) alnreg `p`?
 * Extracted VERBATIM from the Pass-3 containment loop below so both Pass 3 and
 * the two-wave interleaved extension can share the SAME predicate against real
 * post-extension container coordinates (the whole point: replace the
 * pre-extension prediction with PE18's actual decision). Deliberately factors
 * ONLY the per-candidate test; the outer scan, the `lim[l]`/`v` budget, the
 * purged-candidate skip, and the different-diagonal interference scan stay in
 * Pass 3 (correctness depends on that being one incremental traversal, so it
 * must not be re-implemented elsewhere).
 *
 * Returns the two containment outcomes the original inline body produced, so the
 * caller reproduces the exact control flow:
 *   PE18_CONTAINED  -> the original `break`  (s is "around" p; stop scanning)
 *   PE18_NOT        -> the original `v++; continue` (p does not contain s)
 * The purged-candidate case (`p->qb==-1 && p->qe==-1` -> bare continue, no v++)
 * stays at the call site, since it is a candidate-liveness check, not a
 * containment decision. */
/* Two-wave deferral (BWA3_EXT_STAGED=0). A seed mem_seed_ext_redundant flags is
 * DEFERRED (not extended, not purged) in Pass 1; after Pass 2 has scored the
 * roots, this real PE18 containment predicate is run against the container's
 * now-real alnreg and the seed is purged (skip its SW -- the win) only when the
 * container sorts to an earlier slot (container.aln < s.aln, so the purge
 * matches flag-OFF's Pass-3 decision by induction), else it is extended in a
 * second batch. Byte-identical to flag-OFF on ALL read lengths and under
 * --meth: the decision is made on real post-extension coordinates, and the
 * predicate is scoring-independent. */

/* One deferred seed recorded by the two-wave Pass 1, resolved after Pass 2.
 * (l,j) locate the read+chain so the second wave re-derives the identical
 * reference window; seed_idx is the seed within the chain (== the srt[k] value);
 * container_si is the max-length same-diagonal container's seed index (from
 * mem_seed_ext_redundant's out-param). The alnreg slot is s->aln, already set in
 * Pass 1.
 *
 * rmax0/rmax1/chain_band cache the chain's Pass-1 reference window (the
 * post-clamp rmax[] and band that derive_chain_window + bns_fetch_seq_v2
 * produced for this chain). The second wave restores them instead of
 * re-deriving the window: the derivation is O(seeds in chain) with two
 * double-division cal_max_gap calls per seed, and it is only needed when a
 * deferred seed actually survives the guard (a purge needs no window at all).
 * Re-fetching with the cached post-clamp bounds is exact: bns_fetch_seq_v2's
 * contig clamp is idempotent, so rmax[] and the window bytes are identical to
 * Pass 1's. */
struct PendingSeed {
    int l; int j; int seed_idx; int container_si;
    int64_t rmax0; int64_t rmax1; int chain_band;
};

enum pe18_cand_result { PE18_NOT = 0, PE18_CONTAINED = 1 };
static inline enum pe18_cand_result
pe18_seed_in_container(const mem_seed_t *s, const mem_alnreg_t *p,
                       int l_query, const mem_opt_t *opt,
                       const CalMaxGapMemo *mg)
{
    int64_t rd;
    int qd, w, max_gap;
    if (s->rbeg < p->rb || s->rbeg + s->len > p->re || s->qbeg < p->qb
        || s->qbeg + s->len > p->qe) {
        return PE18_NOT; // not fully contained
    }

    if (s->len - p->seedlen0 > .1 * l_query) return PE18_NOT;
    // qd: distance ahead of the seed on query; rd: on reference
    qd = s->qbeg - p->qb; rd = s->rbeg - p->rb;
    // the maximal gap allowed in regions ahead of the seed
    /* mg: the driver's per-thread table of cal_max_gap (prepared for opt and every query
     * length of the batch), whose lookup returns cal_max_gap's value (the two calls' double
     * divisions are most of this check's cost on x86); nullptr computes it (P3_XCHECK). */
    max_gap = mg ? (*mg)(opt, qd < rd? qd : rd) : cal_max_gap(opt, qd < rd? qd : rd);
    w = max_gap < p->w? max_gap : p->w; // bounded by the band width
    if (qd - rd < w && rd - qd < w) return PE18_CONTAINED; // the seed is "around" a previous hit
    // similar to the previous four lines, but this time we look at the region behind
    qd = p->qe - (s->qbeg + s->len); rd = p->re - (s->rbeg + s->len);
    max_gap = mg ? (*mg)(opt, qd < rd? qd : rd) : cal_max_gap(opt, qd < rd? qd : rd);
    w = max_gap < p->w? max_gap : p->w;
    if (qd - rd < w && rd - qd < w) return PE18_CONTAINED;

    return PE18_NOT;
}

/* Per-chain reference and query windows shared by every seed extension staged
 * from one chain.
 *
 * Each seed's LEFT extension targets the reversed reference prefix
 * rseq[0, s->rbeg - rmax[0]) and its RIGHT extension the suffix
 * rseq[re, rmax[1] - rmax[0]), where [rmax[0], rmax[1]) is the chain's window.
 * The window spans the whole chain, so staging a private copy per seed costs
 * O(seeds x chain span) bytes. On a chain of many closely-spaced seeds -- the
 * max_occ-sampled hits of a low-complexity SMEM in a long homopolymer or short
 * tandem repeat, spaced within the band so they all chain -- that is ~500 seeds x
 * tens of kb per read, which exhausts the int32-addressable extension buffers
 * within one batch of ordinary short reads.
 *
 * Every left target of a chain is a suffix of ONE reversed prefix, and every
 * right target is a suffix of ONE forward suffix, so both are staged once per
 * chain (sized for the chain's farthest-reaching seed) and each SeqPair's idr
 * points into the shared copy. The bytes each pair reads, [idr, idr + len1), are
 * exactly those it read from its private copy, so this is byte-identical.
 *
 * The query side has the same shape: a seed's LEFT query target is the reversed
 * read prefix query[0, qbeg) and its RIGHT target the suffix query[qe, l_query),
 * so a chain's left targets are suffixes of one reversed prefix and its right
 * targets suffixes of one forward suffix. Those are shared the same way; per
 * seed they cost O(seeds x read length).
 *
 * `c == nullptr` means no window is bound; a negative length / begin means that
 * window has not been staged for the bound chain. */
struct ChainExtWindow {
    const mem_chain_t *c;
    int64_t rmax0, rmax1;
    int64_t left_base, left_len;    /* reversed rseq[0, left_len) at seqBufLeftRef[left_base]   */
    int64_t right_base, right_beg;  /* rseq[right_beg, rmax1 - rmax0) at seqBufRightRef[right_base] */
    int64_t qleft_base, qleft_len;  /* reversed query[0, qleft_len) at seqBufLeftQer[qleft_base] */
    int64_t qright_base, qright_beg;/* query[qright_beg, l_query) at seqBufRightQer[qright_base] */
    int64_t right_len, qright_len;  /* staged bytes of the two right-side windows */
    /* Whether a staged SeqPair points into each window. A window no pair uses
     * (every seed took the ungapped fast path) is reclaimed when the next chain
     * binds, if it is still the last thing in its buffer. */
    bool left_used, right_used, qleft_used, qright_used;
};

/* The window records offsets into the staging buffers, so it is valid only as
 * long as those offsets are: every site that rewinds leftRefOffset,
 * rightRefOffset, leftQerOffset or rightQerOffset must also reset the window. */
static inline void chain_ext_window_reset(ChainExtWindow &win) {
    win.c = nullptr;
    win.rmax0 = win.rmax1 = 0;
    win.left_base = win.right_base = win.qleft_base = win.qright_base = 0;
    win.left_len = win.right_beg = win.qleft_len = win.qright_beg = -1;
    win.right_len = win.qright_len = 0;
    win.left_used = win.right_used = win.qleft_used = win.qright_used = false;
}

/* Give back a staged window no pair points into, when nothing was staged after
 * it in its buffer. */
static inline void chain_ext_window_reclaim(int64_t &offset, int64_t base, int64_t len,
                                            bool staged, bool used) {
    if (staged && !used && base + len == offset) offset = base;
}

/* Bind `win` to chain `c` with window rmax. When the chain differs from the one
 * bound, first reclaim the previous chain's unused windows, then drop them.
 * rmax is a function of the chain; comparing it too is a cheap cross-check that
 * the staged reference bytes are still the ones this chain reads. */
static inline void chain_ext_window_bind(ChainExtWindow &win, const mem_chain_t *c,
                                         const int64_t rmax[],
                                         int64_t &leftRefOffset, int64_t &rightRefOffset,
                                         int64_t &leftQerOffset, int64_t &rightQerOffset) {
    if (win.c == c && win.rmax0 == rmax[0] && win.rmax1 == rmax[1]) return;
    chain_ext_window_reclaim(leftRefOffset, win.left_base, win.left_len,
                             win.left_len >= 0, win.left_used);
    chain_ext_window_reclaim(rightRefOffset, win.right_base, win.right_len,
                             win.right_beg >= 0, win.right_used);
    chain_ext_window_reclaim(leftQerOffset, win.qleft_base, win.qleft_len,
                             win.qleft_len >= 0, win.qleft_used);
    chain_ext_window_reclaim(rightQerOffset, win.qright_base, win.qright_len,
                             win.qright_beg >= 0, win.qright_used);
    chain_ext_window_reset(win);
    win.c = c;
    win.rmax0 = rmax[0];
    win.rmax1 = rmax[1];
}

/* Pass-3 kept-set index. Pass 3 (the post-extension "discard seeds contained in
 * an earlier alignment" sweep at the end of mem_chain2aln_across_reads_V2) used
 * to answer, for every seed, "is it PE18-contained in one of the first lim[l]
 * live alnregs of av?" with a linear scan of av->a -- ~110 alnregs per seed on
 * average (1.27e9 predicate calls for 500k exome pairs), 99.8% of which fail
 * the very first bounds test.
 *
 * Why an index over the KEPT seeds' alnregs answers the same question:
 *  - Pass 1 gives every seed of a read a fresh alnreg slot in visit order (chain
 *    j ascending, seed k descending in srt order; deferred seeds included), and
 *    Pass 3 visits the seeds in exactly that order. So when Pass 3 is at the seed
 *    with slot X, slots [0, X) belong to seeds it has already decided, and each
 *    of those was either purged here (qb = qe = -1, dead) or kept (lim[l]++).
 *  - A slot a seed is purged INTO is only ever the current seed's own, so a
 *    kept seed's alnreg stays live for the rest of the sweep -- provided it was
 *    live when kept. The caller checks that at every keep and drops to the
 *    original scan for the rest of the read if it ever fails.
 *  - Hence the live slots in [0, X) are exactly the lim[l] kept ones, so "the
 *    first lim[l] live alnregs" the scan walks are precisely the kept set.
 *  - The scan's only consumed result is the boolean `v < lim[l]` (v is reset
 *    by the interference loop before any other read), i.e. "some member of that
 *    set satisfies pe18_seed_in_container == CONTAINED". That is order-free, so
 *    the index may test the members in any order and skip any member whose
 *    [rb,re) x [qb,qe) box cannot contain the seed: pe18_seed_in_container's
 *    first test returns PE18_NOT for exactly those. Every member that passes the
 *    box goes through the unchanged predicate against the unchanged alnreg.
 *
 * Structure: members are appended to `recs` and chained into hash buckets of
 * their rb >> P3_BUCKET_SHIFT. A member containing the seed [S, E) needs
 * rb <= S and re >= E; since re - rb <= maxspan for every member, re >= E also
 * forces rb >= E - maxspan, so only the buckets covering [E - maxspan, S] are
 * walked. Bucket collisions only add candidates (the box test rejects them).
 * If that range spans many buckets (very long alignments) the compact `recs`
 * array is scanned instead. Most reads keep only a handful of members, so the
 * buckets are built lazily: below SMALL_N members `recs` is always scanned and
 * no head is written (nor cleared for the next read); the member that brings
 * the set to SMALL_N chains all of them in. Boxes are copied at insertion; the
 * alnreg fields they mirror are never written again during the sweep (see
 * above). */
struct P3KeptReg { int64_t rb, re; int32_t qb, qe; int32_t slot, next; };

struct P3KeptIndex {
    static constexpr int HBITS = 12;                 /* 4096 bucket heads */
    static constexpr int P3_BUCKET_SHIFT = 10;       /* 1 kb of reference per bucket */
    static constexpr int64_t MAX_BUCKET_WALK = 32;   /* else scan recs linearly */
    static constexpr size_t SMALL_N = 8;             /* fewer members: scan, no buckets */
    std::vector<P3KeptReg> recs;
    std::vector<int32_t> head;
    int64_t maxspan = 0;
    bool hashed = false;                             /* recs are chained into head */

    static inline uint32_t hslot(int64_t bucket) {
        return (uint32_t)(((uint64_t)bucket * 0x9E3779B97F4A7C15ULL) >> (64 - HBITS));
    }
    /* Chain recs[i] into its bucket. */
    inline void link(size_t i) {
        const uint32_t h = hslot(recs[i].rb >> P3_BUCKET_SHIFT);
        recs[i].next = head[h];
        head[h] = (int32_t)i;
    }
    /* Empty the index for the next read: only the heads this read touched. */
    inline void clear() {
        if (hashed) {
            for (const P3KeptReg &r : recs) head[hslot(r.rb >> P3_BUCKET_SHIFT)] = -1;
            hashed = false;
        }
        recs.clear();
        maxspan = 0;
    }
    inline void insert(const mem_alnreg_t *p, int slot) {
        const P3KeptReg r = { p->rb, p->re, p->qb, p->qe, (int32_t)slot, -1 };
        const int64_t span = r.re - r.rb;
        if (recs.empty() || span > maxspan) maxspan = span;
        recs.push_back(r);
        if (hashed) {
            link(recs.size() - 1);
        } else if (recs.size() == SMALL_N) {
            if (head.empty()) head.assign((size_t)1 << HBITS, -1);
            for (size_t i = 0; i < SMALL_N; ++i) link(i);
            hashed = true;
        }
    }
    /* true iff some member satisfies pe18_seed_in_container(s, member) == CONTAINED */
    inline bool contains(const mem_seed_t *s, const mem_alnreg_t *av_a,
                         int l_query, const mem_opt_t *opt,
                         const CalMaxGapMemo *mg) const {
        if (recs.empty()) return false;
        const int64_t S = s->rbeg, E = s->rbeg + s->len;
        const int qS = s->qbeg, qE = s->qbeg + s->len;
        const int64_t lo = E - maxspan;
        if (lo > S) return false;                    /* no member can reach E */
        const P3KeptReg *R = recs.data();
        auto hit = [&](const P3KeptReg &r) -> bool {
            return r.rb <= S && r.re >= E && r.qb <= qS && r.qe >= qE &&
                   pe18_seed_in_container(s, &av_a[r.slot], l_query, opt, mg) == PE18_CONTAINED;
        };
        const int64_t b_lo = lo >> P3_BUCKET_SHIFT, b_hi = S >> P3_BUCKET_SHIFT;
        if (!hashed || b_hi - b_lo >= MAX_BUCKET_WALK) {
            chain_stat(b_hi - b_lo >= MAX_BUCKET_WALK ? CHS_P3_LINEAR_SCANS : CHS_P3_SMALL_SCANS);
            for (size_t t = 0, n = recs.size(); t < n; ++t) if (hit(R[t])) return true;
            return false;
        }
        chain_stat(CHS_P3_BUCKET_WALKS);
        /* Distinct buckets can share a head slot; walk each head once. With
         * b_hi - b_lo < MAX_BUCKET_WALK the dedup below is a tiny linear check. */
        uint32_t seen[MAX_BUCKET_WALK]; int n_seen = 0;
        for (int64_t b = b_lo; b <= b_hi; ++b) {
            const uint32_t h = hslot(b);
            bool dup = false;
            for (int u = 0; u < n_seen; ++u) if (seen[u] == h) { dup = true; break; }
            if (dup) { chain_stat(CHS_P3_HEAD_DUPS); continue; }
            seen[n_seen++] = h;
            for (int32_t t = head[h]; t >= 0; t = R[t].next) if (hit(R[t])) return true;
        }
        return false;
    }
};

/* The staged extension's seen-diagonal set for long chains (mem_chain2aln_across_reads_V2): up to
 * EXT_XDIAG_SCAN_MAX distinct diagonals a chain's seeds are matched by a scan of xdiag, beyond that
 * through an open-addressing hash of them. EXT_XDIAG_EMPTY is no diagonal (rbeg - qbeg is far
 * from INT64_MIN). Either way the answer is the same: whether diag is among those seen. The set
 * is sized per chain and built only for the rare chain that reaches EXT_XDIAG_SCAN_MAX diagonals
 * (staged_hash_chains counts them), so short chains never touch it. */
enum { EXT_XDIAG_SCAN_MAX = 16 };
static const int64_t EXT_XDIAG_EMPTY = INT64_MIN;
static inline uint64_t ext_xdiag_slot(int64_t diag, uint64_t mask)
{
    return ((uint64_t)diag * 0x9E3779B97F4A7C15ull >> 32) & mask;
}
/* Build the set from xd[0, n) with room for every diagonal of a chain of n_seeds seeds (at most
 * half full). Returns its mask (size - 1). */
static uint64_t ext_xdiag_build(std::vector<int64_t> &h, const int64_t *xd, int n, int n_seeds)
{
    uint64_t size = 64;
    while (size < 2 * (uint64_t)n_seeds) size <<= 1;
    h.assign((size_t)size, EXT_XDIAG_EMPTY);
    const uint64_t mask = size - 1;
    for (int k = 0; k < n; ++k) {
        uint64_t i = ext_xdiag_slot(xd[k], mask);
        while (h[i] != EXT_XDIAG_EMPTY) i = (i + 1) & mask;
        h[i] = xd[k];
    }
    return mask;
}
/* Whether diag is in the set; inserts it when not. */
static inline bool ext_xdiag_seen(int64_t *h, uint64_t mask, int64_t diag)
{
    for (uint64_t i = ext_xdiag_slot(diag, mask);; i = (i + 1) & mask) {
        if (h[i] == diag) return true;
        if (h[i] == EXT_XDIAG_EMPTY) { h[i] = diag; return false; }
    }
}

/* Staged extension (default on; BWA3_EXT_STAGED=0 turns it off).
 *
 * Pass 3 purges a seed when an earlier kept alnreg PE18-contains it and no
 * comparably long, earlier, unpurged seed of its chain overlaps it on another
 * diagonal. That decision reads the seed, the earlier kept alnregs and the fates
 * of the chain's earlier seeds -- never the seed's own extension. So a seed Pass 3
 * goes on to purge never needed extending, and the driver holds back the seeds
 * most likely to be purged and lets Pass 3 itself say which of them it needs:
 *
 *  - Pass 1 DEFERS a seed that lies on the diagonal of an earlier seed of its
 *    chain (the pieces of one alignment split by mismatches, and the shorter
 *    re-seeded copies inside a long seed): the earlier seed's extension nearly
 *    always covers it. On a read longer than BWA3_EXT_WIDE_MINLEN (151 bp) it
 *    defers every seed but the chain's first. A deferred seed is not staged;
 *    its alnreg keeps the H0_ coordinates Pass 1 gave it. Every other seed is
 *    staged and extended in the main batch, exactly as without staging.
 *  - Pass 3 runs unchanged over every seed. A deferred seed it purges costs
 *    nothing more. When it is about to KEEP a seed that was never extended it
 *    needs that seed's alnreg, so it pauses the read there.
 *  - The paused reads are finished in up to BWA3_EXT_WAVES second batches
 *    (EXT_WAVES_DEFAULT: 3 on aarch64, 1 on x86; a read of at most
 *    BWA3_EXT_WIDE_MINLEN bases always finishes in the first). Each wave but
 *    the last extends only the seed each read paused on, and Pass 3 resumes
 *    the read there; the next deferred seed it reaches is often contained in
 *    that seed's alnreg, so it is purged without being extended, and the read
 *    may pause again. The last wave extends every deferred seed the paused
 *    reads still hold (no more pauses are then possible). A read paused for
 *    the fallback scan below has all its deferred seeds ahead extended next.
 *
 * This is exact because the choice of which seeds to defer only moves work: a
 * seed is skipped only when Pass 3's own test, on the alnregs it has kept,
 * purges it, and every alnreg Pass 3 reads is an extended one. The one place
 * Pass 3 reads alnregs it has not kept is its fallback scan (taken once a kept
 * alnreg has no bounds, qb == qe == -1), which can run into later slots; a read
 * that enters it with deferred seeds still ahead is paused first as well.
 *
 * BWA3_EXT_WAVES=0 defers nothing (every seed is extended in the main batch). */
/* Default wave count: 3 on aarch64, 1 elsewhere. On long reads the later waves
 * cut extension jobs ~1.5% and CPU ~1% on Graviton 4, but their extra small
 * batches cost more than that on x86 (Sapphire Rapids +0.6% CPU, Zen 4 neutral). */
#if defined(__aarch64__)
#define EXT_WAVES_DEFAULT 3
#else
#define EXT_WAVES_DEFAULT 1
#endif
/* Default BWA3_EXT_WIDE_MINLEN (read in mem_chain2aln_across_reads_V2). */
#define EXT_WIDE_MINLEN_DEFAULT 151
/* BWA3_EXT_WAVES, read once: a non-negative integer (rescue_env.h's reader, so a malformed
 * value is reported and takes the default). 0 defers nothing; n > 0 finishes the paused reads
 * in at most n second batches. */
static int ext_waves()
{
    static const int waves = rescue_env_int("BWA3_EXT_WAVES", EXT_WAVES_DEFAULT);
    return waves;
}
static int ext_staged_mode()   /* -1: off (two-wave path); 0: on, defer nothing; 1: on */
{
    /* BWA3_EXT_STAGED is off for a value starting with '0' (rescue_env_on). */
    static const int mode = !rescue_env_on("BWA3_EXT_STAGED") ? -1 : ext_waves() > 0 ? 1 : 0;
    return mode;
}

/* BWA3_P3_FORCE_FALLBACK=1 (test only; default off) makes Pass 3 treat the first seed it keeps
 * in each read as a kept alnreg with no bounds, so the rest of the read takes the original
 * lim-bounded fallback scan and, under the staged extension, pauses there to have the deferred
 * seeds ahead extended (staged_full_reads). On real input a kept alnreg never has
 * qb == qe == -1, so nothing else reaches that pause; the fallback scan answers exactly as the
 * kept-set index does, so the output must not change. */
static bool p3_force_fallback()
{
    static const bool on = rescue_env_opt_in("BWA3_P3_FORCE_FALLBACK");
    return on;
}

/* Mutable per-thread extension-staging state, threaded through
 * stage_seed_extension() by reference. These pointers/offsets/counters live for
 * the whole mem_chain2aln_across_reads_V2 call and mutate across every seed and
 * read; the SeqPair/seqBuf pointers are additionally reassigned on the grow
 * paths (which also write the moved pointer back into mmc->...[tid]). Bundling
 * them keeps stage_seed_extension()'s signature manageable and lets a second
 * staging wave (the two-wave BWA3_EXT_STAGED=0 deferral, the staged second batch) reuse the identical
 * staging by passing the same ctx. Every field mirrors a local in the driver;
 * the driver initializes a StageCtx from those locals and the helper reads/writes
 * through the references, so behavior is byte-identical to the inline body. */
struct StageCtx {
    SeqPair *&seqPairArrayLeft128;
    SeqPair *&seqPairArrayRight128;
    SeqPair *&seqPairArrayAux;
    uint8_t *&seqBufLeftRef;
    uint8_t *&seqBufRightRef;
    uint8_t *&seqBufLeftQer;
    uint8_t *&seqBufRightQer;
    int64_t &leftRefOffset;
    int64_t &rightRefOffset;
    int64_t &leftQerOffset;
    int64_t &rightQerOffset;
    int     &numPairsLeft;
    int     &numPairsRight;
    int64_t *wsize_pair;      /* = &mmc->wsize[tid]                    */
    int64_t *wsize_buf_ref;   /* = &mmc->wsize_buf_ref[tid*CACHE_LINE] */
    int64_t *wsize_buf_qer;   /* = &mmc->wsize_buf_qer[tid*CACHE_LINE] */
    mem_cache *mmc;
    int      tid;
    ChainExtWindow &ext_win;  /* per-chain shared reference and query windows */
    const UngappedX2 *x2;     /* the one-past-threshold HIT certificate's per-call guards */
#if BWAMEM3_UGP_PROFILE
    int     &numPairsLeft128;
    int     &numPairsLeft16;
    int     &numPairsLeft1;
#endif
};

/* Per-seed extension staging, extracted VERBATIM from the Pass-1 seed loop of
 * mem_chain2aln_across_reads_V2 (the LEFT block, the flag/meth mid-block, and the
 * RIGHT block, including the ungapped fast-path HITs and the no-extension else
 * branches). Called once per (non-skipped) seed. Reads the per-seed/per-read
 * inputs, writes the alnreg `a`, and stages LEFT/RIGHT SeqPairs into `ctx`
 * (growing its buffers as needed). No control-flow escape: the LEFT_DONE/
 * RIGHT_DONE gotos are local labels fully contained here, so this is void.
 *
 * fp_o_min/fp_e_min/fp_x_threshold are the per-call ungapped-fast-path constants
 * (invariant across reads/seeds).
 *
 * Seeds are not staged independently: ctx.ext_win carries the current chain's
 * shared reference and query windows (see ChainExtWindow) from one seed to the
 * next, so the caller must stage a chain's seeds consecutively and reset
 * ext_win wherever it rewinds the staging offsets. */
static inline void stage_seed_extension(
        const mem_seed_t *s, mem_alnreg_t *a, const mem_chain_t *c,
        mem_alnreg_v *av, const uint8_t *query, const uint8_t *rseq,
        const int64_t rmax[], int chain_band, int meth_seed_sc, int l_query,
        const mem_opt_t *opt, int fp_o_min, int fp_e_min, int fp_x_threshold,
        StageCtx &ctx)
{
    const int tid = ctx.tid;
    const bool want_seedcov = mem_want_seedcov(opt);
    mem_cache *mmc = ctx.mmc;
    /* Local aliases so the moved body reads/writes the SAME names it used inline;
     * references bind to the driver's locals through ctx (grows propagate out). */
    SeqPair *&seqPairArrayLeft128  = ctx.seqPairArrayLeft128;
    SeqPair *&seqPairArrayRight128 = ctx.seqPairArrayRight128;
    SeqPair *&seqPairArrayAux      = ctx.seqPairArrayAux;
    uint8_t *&seqBufLeftRef        = ctx.seqBufLeftRef;
    uint8_t *&seqBufRightRef       = ctx.seqBufRightRef;
    uint8_t *&seqBufLeftQer        = ctx.seqBufLeftQer;
    uint8_t *&seqBufRightQer       = ctx.seqBufRightQer;
    int64_t &leftRefOffset  = ctx.leftRefOffset;
    int64_t &rightRefOffset = ctx.rightRefOffset;
    int64_t &leftQerOffset  = ctx.leftQerOffset;
    int64_t &rightQerOffset = ctx.rightQerOffset;
    int &numPairsLeft  = ctx.numPairsLeft;
    int &numPairsRight = ctx.numPairsRight;
    int64_t *wsize_pair    = ctx.wsize_pair;
    int64_t *wsize_buf_ref = ctx.wsize_buf_ref;
    int64_t *wsize_buf_qer = ctx.wsize_buf_qer;
    ChainExtWindow &ext_win = ctx.ext_win;
#if BWAMEM3_UGP_PROFILE
    int &numPairsLeft128 = ctx.numPairsLeft128;
    int &numPairsLeft16  = ctx.numPairsLeft16;
    int &numPairsLeft1   = ctx.numPairsLeft1;
#endif

    int flag = 0;
    std::pair<int, int> pr;
    if (s->qbeg)  // left extension
    {
        SeqPair sp;
        sp.h0 = meth_seed_sc;   /* D3: true seed score (== len*a outside --meth) */
        sp.seqid = c->seqid;
        /* regid is the slot of THIS alnreg. In the Pass-1 seed loop `a` was just
         * pushed, so this equals the former `av->n - 1` (default path unchanged);
         * the two-wave second batch stages a seed whose slot was assigned back
         * in Pass 1, long after av->n stopped moving, so `av->n - 1` there is
         * the read's LAST slot and the scores would scatter onto a foreign,
         * already-extended alnreg (its qb/rb/qe/re/truesc are updated as
         * deltas). Deriving regid from `a` keeps both waves byte-identical to
         * flag-OFF. Mirrored on the RIGHT side below. */
        sp.regid = (int)(a - av->a);
        sp.meth_hyp = (int8_t) a->meth_strand_hyp;   /* bsw_run_tier's partition key */

        if (numPairsLeft >= *wsize_pair) {
            matesw_pair_arrays_grow(mmc, tid, *wsize_pair + numPairsLeft + 2048);
            seqPairArrayAux = mmc->seqPairArrayAux[tid];
            seqPairArrayLeft128 = mmc->seqPairArrayLeft128[tid];
            seqPairArrayRight128 = mmc->seqPairArrayRight128[tid];
        }


        /* Stage the chain's reversed read prefix once (see ChainExtWindow),
         * sized for the chain's largest qbeg; this seed's target is its last
         * qbeg bytes. */
        chain_ext_window_bind(ext_win, c, rmax, leftRefOffset, rightRefOffset,
                              leftQerOffset, rightQerOffset);
        bool qleft_win_staged_here = false;
        if (ext_win.qleft_len < s->qbeg) {
            int64_t qleft_len = s->qbeg;
            for (int k = 0; k < c->n; ++k)
                if (c->seeds[k].qbeg > qleft_len) qleft_len = c->seeds[k].qbeg;
            ext_win.qleft_base = leftQerOffset;
            ext_win.qleft_len = qleft_len;
            ext_win.qleft_used = false;
            leftQerOffset += qleft_len;
            qleft_win_staged_here = true;
        }

        int64_t tmp;
        if (qleft_win_staged_here && leftQerOffset >= *wsize_buf_qer)
        {
            if (bwa_verbose >= 4) fprintf(stderr, "[%0.4d] Re-allocating (doubling) seqBufQers in %s (left)\n",
                    tid, __func__);
            int64_t tmp = *wsize_buf_qer;
            *wsize_buf_qer = seqbuf_grow_capacity(tmp);
            if (*wsize_buf_qer == SEQBUF_CAPACITY_OVERFLOW)
                seqbuf_capacity_fatal("seqBufQer", __func__, tmp);
            xassert(*wsize_buf_qer >= leftQerOffset,
                    "extension: left query window exceeds seqBufQer capacity after grow");

            uint8_t *seqBufQer_ = (uint8_t*)
                _mm_realloc(seqBufLeftQer, tmp, *wsize_buf_qer, sizeof(uint8_t));
            mmc->seqBufLeftQer[tid*CACHE_LINE] = seqBufLeftQer = seqBufQer_;

            seqBufQer_ = (uint8_t*)
                _mm_realloc(seqBufRightQer, tmp, *wsize_buf_qer, sizeof(uint8_t));
            mmc->seqBufRightQer[tid*CACHE_LINE] = seqBufRightQer = seqBufQer_;
        }

        if (qleft_win_staged_here) {
            uint8_t *win = seqBufLeftQer + ext_win.qleft_base;
            ext_reverse_copy(win, query, ext_win.qleft_len);
        }
        xassert(s->qbeg <= ext_win.qleft_len,
                "extension: left query target is longer than the chain's staged read prefix");
        sp.idq = ext_win.qleft_base + ext_win.qleft_len - s->qbeg;
        uint8_t *qs = seqBufLeftQer + sp.idq;

        tmp = s->rbeg - rmax[0];
        /* Stage the chain's reversed reference prefix once (see ChainExtWindow),
         * sized for the chain's farthest left-extending seed; this seed's target
         * is its last `tmp` bytes. */
        bool left_win_staged_here = false;
        if (ext_win.left_len < tmp) {
            int64_t left_len = tmp;
            for (int k = 0; k < c->n; ++k) {
                const mem_seed_t *t = &c->seeds[k];
                if (t->qbeg > 0 && t->rbeg - rmax[0] > left_len)
                    left_len = t->rbeg - rmax[0];
            }
            ext_win.left_base = leftRefOffset;
            ext_win.left_len = left_len;
            ext_win.left_used = false;
            leftRefOffset += left_len;
            left_win_staged_here = true;
        }
        if (left_win_staged_here && leftRefOffset >= *wsize_buf_ref)
        {
            if (bwa_verbose >= 4) fprintf(stderr, "[%0.4d] Re-allocating (doubling) seqBufRefs in %s (left)\n",
                    tid, __func__);
            int64_t tmp = *wsize_buf_ref;
            *wsize_buf_ref = seqbuf_grow_capacity(tmp);
            if (*wsize_buf_ref == SEQBUF_CAPACITY_OVERFLOW)
                seqbuf_capacity_fatal("seqBufRef", __func__, tmp);
            xassert(*wsize_buf_ref >= leftRefOffset,
                    "extension: left reference window exceeds seqBufRef capacity after grow");
            uint8_t *seqBufRef_ = (uint8_t*)
                _mm_realloc(seqBufLeftRef, tmp, *wsize_buf_ref, sizeof(uint8_t));
            mmc->seqBufLeftRef[tid*CACHE_LINE] = seqBufLeftRef = seqBufRef_;

            seqBufRef_ = (uint8_t*)
                _mm_realloc(seqBufRightRef, tmp, *wsize_buf_ref, sizeof(uint8_t));
            mmc->seqBufRightRef[tid*CACHE_LINE] = seqBufRightRef = seqBufRef_;
        }

        if (left_win_staged_here) {
            uint8_t *win = seqBufLeftRef + ext_win.left_base;
            ext_reverse_copy(win, rseq, ext_win.left_len);
        }
        xassert(tmp <= ext_win.left_len,
                "extension: left target is longer than the chain's staged reference prefix");
        sp.idr = ext_win.left_base + ext_win.left_len - tmp;
        uint8_t *rs = seqBufLeftRef + sp.idr;

        sp.len2 = s->qbeg;
        sp.len1 = tmp;
        sp.tight_band = 0; sp.chain_band = chain_band;  // 0 sentinel: "no tight bound known"

        // ungapped analysis.
        //   HIT      → skip SW; fill a->* from ungapped.
        //   TIGHT    → save sp.tight_band (--adaptive-band stop; the probe rung reads sp.probe_band).
        //   FALLBACK → use opt->w.
        /* D3 (--meth, PR-4): the ungapped fast path scores with
         * opt->a/opt->b hardcoded (ungapped_analyze_pb_x2) — it CANNOT
         * express the asymmetric OT/OB matrix, so a HIT would
         * mis-penalize every bisulfite conversion (read T at ref C)
         * as a mismatch and commit a wrong a->score. Disable it under
         * --meth so all extension flows through the matrix-aware SW
         * kernel. (Perf-only fast path; correctness-neutral to skip.) */
        if (!opt->meth_mode && sp.len1 >= sp.len2 && sp.len2 <= FP_N_MAX) {
            tprof[UGP_L_ATTEMPT][tid]++;
            int fp_score, fp_qle, fp_gscore, fp_gtle, fp_band, fp_pband;
            int fp_st = ungapped_analyze_pb_x2(qs, rs, sp.len2, sp.len1, ctx.x2,
                                            sp.h0, opt->a, opt->b,
                                            fp_o_min, fp_e_min,
                                            fp_x_threshold, opt->w, opt->zdrop,
                                            &fp_score, &fp_qle,
                                            &fp_gscore, &fp_gtle,
                                            &fp_band, &fp_pband);
            if (fp_st == FP_STATUS_HIT) {
#if BWAMEM3_UGP_PROFILE
                tprof[UGP_L_HIT][tid]++;
                tprof[UGP_L_UNGAPPED][tid]++;
                tprof[UGP_SCORE_HIST_BASE + 0 * UGP_SCORE_HIST_NBINS
                      + ugp_score_bin(fp_score)][tid]++;
                /* Q3: cat0=ALL, cat1=UNGAP_FINAL, cat3=HIT.
                 * For HIT, fp_score is both the would-be ungapped
                 * score and the committed score, so the delta
                 * (perfect_score - aln_score) is the same for
                 * both histograms. */
                {
                    int _perfect = sp.h0 + opt->a * sp.len2;
                    int _delta = _perfect - fp_score;
                    int _bin = ugp_delta_bin(_delta);
                    tprof[UGP_L_CAT_UNG_BASE + 0 * UGP_CAT_NBINS + _bin][tid]++;
                    tprof[UGP_L_CAT_UNG_BASE + 1 * UGP_CAT_NBINS + _bin][tid]++;
                    tprof[UGP_L_CAT_UNG_BASE + 3 * UGP_CAT_NBINS + _bin][tid]++;
                    tprof[UGP_L_CAT_FIN_BASE + 0 * UGP_CAT_NBINS + _bin][tid]++;
                    tprof[UGP_L_CAT_FIN_BASE + 1 * UGP_CAT_NBINS + _bin][tid]++;
                    tprof[UGP_L_CAT_FIN_BASE + 3 * UGP_CAT_NBINS + _bin][tid]++;
                }
#endif
                // The batch won't reference this seed's targets. A
                // shared query or reference window is rolled back only
                // when this seed staged it (so it is the last thing in
                // its buffer and no staged pair points into it) and it
                // is the chain's only seed. Otherwise it is kept for the
                // chain's other seeds: re-staging it per HIT would copy
                // the whole window per seed, the cost the sharing exists
                // to avoid.
                if (qleft_win_staged_here && c->n == 1) {
                    leftQerOffset -= ext_win.qleft_len;
                    ext_win.qleft_len = -1;
                }
                if (left_win_staged_here && c->n == 1) {
                    leftRefOffset -= ext_win.left_len;
                    ext_win.left_len = -1;
                }
                // Mirror post-SW extraction (~line 2560).
                a->score = fp_score;
                if (fp_gscore <= 0 || fp_gscore <= a->score - opt->pen_clip5) {
                    a->qb = s->qbeg - fp_qle;
                    a->rb = s->rbeg - fp_qle; // tle == qle on diagonal
                    a->truesc = a->score;
                } else {
                    a->qb = 0;
                    a->rb = s->rbeg - fp_gtle;
                    a->truesc = fp_gscore;
                }
                a->w = max_(a->w, opt->w);
                if (want_seedcov && a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_) {
                    int ii;
                    for (ii = 0, a->seedcov = 0; ii < a->c->n; ++ii) {
                        const mem_seed_t *t = &(a->c->seeds[ii]);
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
                goto LEFT_DONE;
            }
            if (fp_st == FP_STATUS_TIGHT) {
                // Fast-path failed but tight_band valid. Pipe
                // to SW via sp.tight_band.
                sp.tight_band = fp_band;
                tprof[UGP_L_TIGHT][tid]++;
                if (fp_band <= 8)        tprof[UGP_L_TB_1_8][tid]++;
                else if (fp_band <= 32)  tprof[UGP_L_TB_9_32][tid]++;
                else                     tprof[UGP_L_TB_33_MAX][tid]++;

            }
            // FALLBACK: sp.tight_band stays 0. sp.probe_band (certified probe rung only) equals a
            // nonzero tight_band, keeps that band on a non-HIT pair past FP_TIGHT_MAX, is
            // FP_PROBE_BAND_NUM0 if the band numerator is <= 0, and 0 otherwise or with the fast path off.
            sp.probe_band = (int16_t)min_(fp_pband, INT16_MAX);   // min_: int16 guard for an extreme -w
        }

#if BWAMEM3_UGP_PROFILE
        /* Per-pair tier routing + tight_band histograms. The
         * numPairsLeft* increments here are dead (sortPairsLenExt
         * below resets and recomputes all three counters, and
         * nothing reads them before that) — only t_tier feeds the
         * UGP histograms, so the whole block is instrumentation. */
        {
            /* sortPairsLenExt's tier rule at the initial band opt->w. */
            const int t_tier = ext_pair_tier(sp, opt->a, opt->w, opt->zdrop,
                                             opt->o_del, opt->e_del, opt->o_ins, opt->e_ins);
            if (t_tier == 0)      numPairsLeft128++;
            else if (t_tier == 1) numPairsLeft16++;
            else                  numPairsLeft1++;   /* scalar; not bucketed */
            /* tight_band histogram bin. */
            int tb_ = sp.tight_band;
            int fine_bin;
            if      (tb_ ==  0) fine_bin = 0;
            else if (tb_ <=  2) fine_bin = 1;
            else if (tb_ <=  4) fine_bin = 2;
            else if (tb_ <=  8) fine_bin = 3;
            else if (tb_ <= 16) fine_bin = 4;
            else if (tb_ <= 32) fine_bin = 5;
            else if (tb_ <= 48) fine_bin = 6;
            else if (tb_ <= 64) fine_bin = 7;
            else if (tb_ <= 80) fine_bin = 8;
            else                fine_bin = 9;
            tprof[UGP_FINE_BASE + 0 * UGP_FINE_NBINS + fine_bin][tid]++;
            if (t_tier <= 1) {
                int band_bin;
                if      (tb_ ==  0) band_bin = 0;
                else if (tb_ <=  8) band_bin = 1;
                else if (tb_ <= 32) band_bin = 2;
                else                band_bin = 3;
                tprof[UGP_TIER_TB_BASE + 0 * 8 + t_tier * 4 + band_bin][tid]++;
            }
        }
#endif

#if BWAMEM3_UGP_PROFILE
        /* Q3: compute would-be ungapped extension score for this
         * non-HIT LEFT pair. The walk handles arbitrary N
         * (including the bypass case len2 > FP_N_MAX where
         * analyze did not run). Cost: O(len2) scalar; instrumentation
         * only (feeds ugp_record_left_outcome's tprof histograms). */
        sp.ugp_walk_score = ungapped_walk_score(qs, rs, sp.len2,
                                                sp.h0, opt->a, opt->b);
#endif

        seqPairArrayLeft128[numPairsLeft] = sp;
        ext_win.left_used = ext_win.qleft_used = true;
        numPairsLeft ++;
        a->qb = s->qbeg; a->rb = s->rbeg;
        LEFT_DONE: ;
    }
    else
    {
        flag = 1;
        a->score = a->truesc = meth_seed_sc, a->qb = 0, a->rb = s->rbeg;  /* D3: true seed score */
    }

    if (s->qbeg + s->len != l_query)  // right extension
    {
        int64_t qe = s->qbeg + s->len;
        int64_t re = s->rbeg + s->len - rmax[0];
        assert(re >= 0);
        SeqPair sp;

        sp.h0 = H0_; //random number
        sp.seqid = c->seqid;
        sp.regid = (int)(a - av->a);   /* see the LEFT-side note: the alnreg's own slot */
        sp.meth_hyp = (int8_t) a->meth_strand_hyp;   /* bsw_run_tier's partition key */

        if (numPairsRight >= *wsize_pair)
        {
            matesw_pair_arrays_grow(mmc, tid, *wsize_pair + numPairsLeft + 2048);
            seqPairArrayAux = mmc->seqPairArrayAux[tid];
            seqPairArrayLeft128 = mmc->seqPairArrayLeft128[tid];
            seqPairArrayRight128 = mmc->seqPairArrayRight128[tid];
        }

        sp.len2 = l_query - qe;
        sp.len1 = rmax[1] - rmax[0] - re;

        /* Stage the chain's read suffix once (see ChainExtWindow), starting
         * at the chain's smallest right-extending seed end; this seed's target
         * is its suffix from qe. */
        chain_ext_window_bind(ext_win, c, rmax, leftRefOffset, rightRefOffset,
                              leftQerOffset, rightQerOffset);
        bool qright_win_staged_here = false;
        if (ext_win.qright_beg < 0 || qe < ext_win.qright_beg) {
            int64_t qright_beg = qe;
            for (int k = 0; k < c->n; ++k) {
                const mem_seed_t *t = &c->seeds[k];
                const int64_t t_qe = t->qbeg + t->len;
                if (t_qe != l_query && t_qe < qright_beg) qright_beg = t_qe;
            }
            ext_win.qright_base = rightQerOffset;
            ext_win.qright_beg = qright_beg;
            ext_win.qright_len = l_query - qright_beg;
            ext_win.qright_used = false;
            rightQerOffset += ext_win.qright_len;
            qright_win_staged_here = true;
        }
        if (qright_win_staged_here && rightQerOffset >= *wsize_buf_qer)
        {
            if (bwa_verbose >= 4) fprintf(stderr, "[%0.4d] Re-allocating (doubling) seqBufQers in %s (right)\n",
                    tid, __func__);
            int64_t tmp = *wsize_buf_qer;
            *wsize_buf_qer = seqbuf_grow_capacity(tmp);
            if (*wsize_buf_qer == SEQBUF_CAPACITY_OVERFLOW)
                seqbuf_capacity_fatal("seqBufQer", __func__, tmp);
            xassert(*wsize_buf_qer >= rightQerOffset,
                    "extension: right query window exceeds seqBufQer capacity after grow");

            uint8_t *seqBufQer_ = (uint8_t*)
                _mm_realloc(seqBufLeftQer, tmp, *wsize_buf_qer, sizeof(uint8_t));
            mmc->seqBufLeftQer[tid*CACHE_LINE] = seqBufLeftQer = seqBufQer_;

            seqBufQer_ = (uint8_t*)
                _mm_realloc(seqBufRightQer, tmp, *wsize_buf_qer, sizeof(uint8_t));
            mmc->seqBufRightQer[tid*CACHE_LINE] = seqBufRightQer = seqBufQer_;
        }

        if (qright_win_staged_here) {
            uint8_t *win = seqBufRightQer + ext_win.qright_base;
            memcpy(win, query + ext_win.qright_beg, (size_t)ext_win.qright_len);
        }
        xassert(qe >= ext_win.qright_beg,
                "extension: right query target starts before the chain's staged read suffix");
        sp.idq = ext_win.qright_base + (qe - ext_win.qright_beg);

        /* Stage the chain's forward reference suffix once (see ChainExtWindow),
         * starting at the chain's leftmost right-extending seed end; this
         * seed's target is its suffix from `re`. */
        const int64_t win_len = rmax[1] - rmax[0];
        bool right_win_staged_here = false;
        if (ext_win.right_beg < 0 || re < ext_win.right_beg) {
            int64_t right_beg = re;
            for (int k = 0; k < c->n; ++k) {
                const mem_seed_t *t = &c->seeds[k];
                const int64_t t_re = t->rbeg + t->len - rmax[0];
                if (t->qbeg + t->len != l_query && t_re < right_beg && t_re >= 0)
                    right_beg = t_re;
            }
            ext_win.right_base = rightRefOffset;
            ext_win.right_beg = right_beg;
            ext_win.right_len = win_len - right_beg;
            ext_win.right_used = false;
            rightRefOffset += ext_win.right_len;
            right_win_staged_here = true;
        }
        if (right_win_staged_here && rightRefOffset >= *wsize_buf_ref)
        {
            if (bwa_verbose >= 4) fprintf(stderr, "[%0.4d] Re-allocating (doubling) seqBufRefs in %s (right)\n",
                    tid, __func__);
            int64_t tmp = *wsize_buf_ref;
            *wsize_buf_ref = seqbuf_grow_capacity(tmp);
            if (*wsize_buf_ref == SEQBUF_CAPACITY_OVERFLOW)
                seqbuf_capacity_fatal("seqBufRef", __func__, tmp);
            xassert(*wsize_buf_ref >= rightRefOffset,
                    "extension: right reference window exceeds seqBufRef capacity after grow");
            uint8_t *seqBufRef_ = (uint8_t*)
                _mm_realloc(seqBufLeftRef, tmp, *wsize_buf_ref, sizeof(uint8_t));
            mmc->seqBufLeftRef[tid*CACHE_LINE] = seqBufLeftRef = seqBufRef_;

            seqBufRef_ = (uint8_t*)
                _mm_realloc(seqBufRightRef, tmp, *wsize_buf_ref, sizeof(uint8_t));
            mmc->seqBufRightRef[tid*CACHE_LINE] = seqBufRightRef = seqBufRef_;
        }

        if (right_win_staged_here) {
            uint8_t *win = seqBufRightRef + ext_win.right_base;
            memcpy(win, rseq + ext_win.right_beg, (size_t)ext_win.right_len); //seq1
        }
        xassert(re >= ext_win.right_beg,
                "extension: right target starts before the chain's staged reference suffix");
        sp.idr = ext_win.right_base + (re - ext_win.right_beg);

        uint8_t *qs = seqBufRightQer + sp.idq;
        uint8_t *rs = seqBufRightRef + sp.idr;

        sp.tight_band = 0; sp.chain_band = chain_band;
        sp.ugp_r_attempted = 0;

        // ungapped analysis on right ext.
        // Precondition a->score != -1 means left either didn't
        // need extension or was fast-pathed — in both cases
        // h0 is known. If left was batched, we skip (can't
        // know h0 yet); SW will run with default band.
        /* D3 (--meth, PR-4): disable the ungapped fast path under
         * --meth — see the LEFT-side rationale above (it can't score
         * the asymmetric OT/OB matrix). */
        if (!opt->meth_mode && a->score != -1 && sp.len1 >= sp.len2 && sp.len2 <= FP_N_MAX) {
            sp.ugp_r_attempted = 1;
            tprof[UGP_R_ATTEMPT][tid]++;
            int fp_h0 = a->score;  // the real h0 for right ext
            int fp_score, fp_qle, fp_gscore, fp_gtle, fp_band, fp_pband;
            int fp_st = ungapped_analyze_pb_x2(qs, rs, sp.len2, sp.len1, ctx.x2,
                                            fp_h0, opt->a, opt->b,
                                            fp_o_min, fp_e_min,
                                            fp_x_threshold, opt->w, opt->zdrop,
                                            &fp_score, &fp_qle,
                                            &fp_gscore, &fp_gtle,
                                            &fp_band, &fp_pband);
            if (fp_st == FP_STATUS_HIT) {
                tprof[UGP_R_HIT][tid]++;
                tprof[UGP_R_UNGAPPED][tid]++;
                tprof[UGP_SCORE_HIST_BASE + 1 * UGP_SCORE_HIST_NBINS
                      + ugp_score_bin(fp_score)][tid]++;
                // Roll back the shared query and reference windows
                // under the LEFT-side conditions.
                if (qright_win_staged_here && c->n == 1) {
                    rightQerOffset -= l_query - ext_win.qright_beg;
                    ext_win.qright_beg = -1;
                }
                if (right_win_staged_here && c->n == 1) {
                    rightRefOffset -= win_len - ext_win.right_beg;
                    ext_win.right_beg = -1;
                }
                // Mirror post-SW extraction (~line 2777).
                a->score = fp_score;
                if (fp_gscore <= 0 || fp_gscore <= a->score - opt->pen_clip3) {
                    a->qe = qe + fp_qle;
                    a->re = rmax[0] + re + fp_qle; // tle == qle on diagonal
                    a->truesc += a->score - fp_h0;
                } else {
                    a->qe = l_query;
                    a->re = rmax[0] + re + fp_gtle;
                    a->truesc += fp_gscore - fp_h0;
                }
                a->w = max_(a->w, opt->w);
                if (want_seedcov && a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_) {
                    int ii;
                    for (ii = 0, a->seedcov = 0; ii < a->c->n; ++ii) {
                        const mem_seed_t *t = &a->c->seeds[ii];
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
                goto RIGHT_DONE;
            }
            if (fp_st == FP_STATUS_TIGHT) {
                sp.tight_band = fp_band;
                tprof[UGP_R_TIGHT][tid]++;
                if (fp_band <= 8)        tprof[UGP_R_TB_1_8][tid]++;
                else if (fp_band <= 32)  tprof[UGP_R_TB_9_32][tid]++;
                else                     tprof[UGP_R_TB_33_MAX][tid]++;

            }
            sp.probe_band = (int16_t)min_(fp_pband, INT16_MAX);   // probe rung only; min_: extreme -w guard
        }

        /* The RIGHT-side tier counters (numPairsRight128/16/1) are
         * recomputed from scratch by sortPairsLenExt below (which
         * resets them to 0 first), and nothing reads them before
         * that call — so the per-pair envelope check and routing
         * that used to live here were dead work. Just stage the
         * pair; the partition assigns its tier. RIGHT histograms (Groups
         * A & B) are populated post-left-SW once the right pass has
         * finalised sp->tight_band. */
        seqPairArrayRight128[numPairsRight] = sp;
        ext_win.right_used = ext_win.qright_used = true;
        numPairsRight ++;
        a->qe = qe; a->re = rmax[0] + re;
        RIGHT_DONE: ;
    }
    else
    {
        a->qe = l_query, a->re = s->rbeg + s->len;
        // Do NOT remove this seedcov recompute: it is load-bearing.
        // This is the no-right-extension branch (s->qbeg + s->len ==
        // l_query). When the seed also needs no left extension
        // (s->qbeg == 0, i.e. it spans the whole read, as perfect-match
        // reads do) no SW pair is staged on either side, so none of the
        // other seedcov recompute sites run -- neither the right-HIT
        // path above, nor the post-SW LEFT-accept loops, nor the
        // RIGHT-accept loops. In that case this block is the ONLY writer
        // of a->seedcov. Dropping it would leave seedcov stale and change
        // mem_approx_mapq_se (log(seedcov)), altering the emitted MAPQ under
        // -Q 0. Like every recount site it is gated on want_seedcov
        // (mem_want_seedcov): at the default -Q the legacy MAPQ branch never
        // reads seedcov, so the walk is skipped there; the gate must stay the
        // same at every site so -Q 0 keeps all of them live.
        if (want_seedcov && a->rb != H0_ && a->qb != H0_)
        {
            int i;
            for (i = 0, a->seedcov = 0; i < c->n; ++i)
            {
                const mem_seed_t *t = &c->seeds[i];
                if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                    t->rbeg >= a->rb && t->rbeg + t->len <= a->re) // seed fully contained
                    a->seedcov += t->len;
            }
        }
    }
    (void)flag; (void)pr;   /* dead scratch retained verbatim from the inline body */
}

/* A thread's seed-order buffer for mem_chain2aln_across_reads_V2: cap elements
 * at p, grown by that function and freed when the thread exits. */
struct seed_order_scratch_t {
    uint32_t *p = NULL;
    size_t    cap = 0;
    seed_order_scratch_t() {}
    ~seed_order_scratch_t() { free(p); }
    seed_order_scratch_t(const seed_order_scratch_t &) = delete;
    seed_order_scratch_t &operator=(const seed_order_scratch_t &) = delete;
};

void mem_chain2aln_across_reads_V2(const mem_opt_t *opt_in, const bntseq_t *bns,
                                   const uint8_t *pac, bseq1_t *seq_, int nseq,
                                   mem_chain_v* chain_ar, mem_alnreg_v *av_v,
                                   mem_cache *mmc, uint8_t *ref_string, int tid)
{
    /* Enforce the certified-band safety envelope at this public entry point.
     * band_cert is default-on, but the certificate is sound only inside the
     * parameter envelope (see mem_band_cert_params_safe). main_mem() applies
     * this same guard for the CLI, so for the shipping binary this is a no-op
     * (opt_in->band_cert already agrees with the guard) and the run stays
     * byte-identical. A library caller that mutates scoring/gap fields after
     * mem_opt_init(), or sets an aggressive adaptive-band start (band_start > 0)
     * without also clearing band_cert the way the --adaptive-band CLI path does,
     * and calls this entry point directly would otherwise select certified
     * narrowing outside the envelope and change alignment records; sanitize a
     * local copy here so every band_cert decision and restore below falls back
     * to the exact full-width ladder when band_start is set or the parameters
     * are unsafe. The short-circuit keeps the mat scan off the hot path whenever
     * band_cert is already off. */
    mem_opt_t opt_sanitized;
    const mem_opt_t *opt = opt_in;
    if (opt_in->band_cert &&
        (opt_in->band_start > 0 || !mem_band_cert_params_safe(opt_in))) {
        opt_sanitized = *opt_in;
        opt_sanitized.band_cert = 0;
        opt = &opt_sanitized;
    }
    const bool want_seedcov = mem_want_seedcov(opt);

    SeqPair *seqPairArrayAux      = mmc->seqPairArrayAux[tid];
    SeqPair *seqPairArrayLeft128  = mmc->seqPairArrayLeft128[tid];
    SeqPair *seqPairArrayRight128 = mmc->seqPairArrayRight128[tid];
    int64_t *wsize_pair = &(mmc->wsize[tid]);

    uint8_t *seqBufLeftRef  = mmc->seqBufLeftRef[tid*CACHE_LINE];
    uint8_t *seqBufRightRef = mmc->seqBufRightRef[tid*CACHE_LINE];
    uint8_t *seqBufLeftQer  = mmc->seqBufLeftQer[tid*CACHE_LINE];
    uint8_t *seqBufRightQer = mmc->seqBufRightQer[tid*CACHE_LINE];
    int64_t *wsize_buf_ref = &(mmc->wsize_buf_ref[tid*CACHE_LINE]);
    int64_t *wsize_buf_qer = &(mmc->wsize_buf_qer[tid*CACHE_LINE]);

    // int32_t *lim_g = mmc->lim + (BATCH_SIZE + 32) * tid;
    int32_t *lim_g = mmc->lim[tid];

    mem_seed_t *s;
    int64_t l_pac = bns->l_pac, rmax[8] __attribute__((aligned(64)));
    // std::vector<int8_t> nexitv(nseq, 0);

    int numPairsLeft = 0, numPairsRight = 0;
    int numPairsLeft1 = 0, numPairsRight1 = 0;
    int numPairsLeft128 = 0, numPairsRight128 = 0;
    int numPairsLeft16 = 0, numPairsRight16 = 0;

    int64_t leftRefOffset = 0, rightRefOffset = 0;
    int64_t leftQerOffset = 0, rightQerOffset = 0;
    ChainExtWindow ext_win;
    chain_ext_window_reset(ext_win);
    /* The staging context of every stage_seed_extension() call (Pass 1, the two-wave second
     * pass, the staged second batch). It binds the staging locals above by reference, so each
     * call sees and updates their current values; grows propagate back through it. */
    StageCtx sctx = {
        seqPairArrayLeft128, seqPairArrayRight128, seqPairArrayAux,
        seqBufLeftRef, seqBufRightRef, seqBufLeftQer, seqBufRightQer,
        leftRefOffset, rightRefOffset, leftQerOffset, rightQerOffset,
        numPairsLeft, numPairsRight,
        wsize_pair, wsize_buf_ref, wsize_buf_qer, mmc, tid, ext_win, nullptr
#if BWAMEM3_UGP_PROFILE
        , numPairsLeft128, numPairsLeft16, numPairsLeft1
#endif
    };
    /* Empty the staging arrays for a second batch: the main batch consumed their jobs, and
     * the chain windows staged into those buffers with them. */
    auto reset_staging = [&]() {
        numPairsLeft = numPairsRight = 0;
        leftRefOffset = rightRefOffset = leftQerOffset = rightQerOffset = 0;
        chain_ext_window_reset(ext_win);
#if BWAMEM3_UGP_PROFILE
        numPairsLeft128 = numPairsLeft16 = numPairsLeft1 = 0;
#endif
    };

    // Ungapped fast-path threshold, computed once per call from the scoring
    // model: the largest mismatch count X for which an ungapped diagonal is
    // provably optimal, so ungapped_analyze_pb_x2 may return FP_STATUS_HIT and
    // skip the banded SW entirely (at X + 1 only when UngappedX2 certifies it).
    //
    // An ungapped walk carrying X mismatches scores X*(a+b) below the all-match
    // diagonal. The cheapest gapped alternative pays at least one gap open plus
    // extend, o_min + e_min, and can at best convert every one of those X
    // mismatches back into a match. So the ungapped walk is safe only while it
    // wins STRICTLY:
    //
    //     X * (a + b) < o_min + e_min   =>   X <= (o_min + e_min - 1) / (a + b)
    //
    // Strictness is load-bearing, not pedantry: on an exact tie the gapped path
    // scores the same, and ksw_extend2 breaks ties with `if (m > max)` -- the
    // cell reached first keeps the max -- so the DP can return the gapped CIGAR
    // while this fast path returns the ungapped one.
    //
    // This previously read o_min / (a + b - e_min), which coincides with the
    // correct bound at bwa's defaults (6/4 == 1 and (6+1-1)/5 == 1) but is too
    // permissive elsewhere. Measured on 250k HG002 WGS pairs vs hg38 against a
    // build with the fast path disabled outright, i.e. always running the DP
    // (what bwa-mem2 does -- it has no ungapped fast path at all):
    //
    //   -B 3             old bound admits X = 2, yet 2*(1+3) = 8 > 6+1, so one
    //                    deletion beats the diagonal:    51/501,821 records
    //                    (0.010%) differ from the DP -- CIGAR in all 51, POS in
    //                    27, MAPQ in none. The fast path emits e.g. 151M and
    //                    148M3S where the DP finds 138M1D13M and 148M1D3M.
    //   -A1 -B1 -O1 -E1  old bound admits X = 1 and 1*(1+1) == 1+1 exactly, the
    //                    tie case:                    1,522/501,091 records
    //                    (0.30%) differ, including 10 MAPQ changes.
    //
    // Defaults are unchanged in both directions, so this costs no fast-path
    // coverage on a stock run.
    //
    // That second scheme is what -x pacbio and -x ont2d set, but long reads
    // never reached it: FP_N_MAX caps the fast path at 128 columns and their
    // extensions are longer, so 2,000 HG002 HiFi reads under -x pacbio come out
    // byte-identical with the bound either way. Note the cap is a coverage
    // limit, not a correctness guard -- the bound above is sound at every
    // scoring scheme tested, so raising FP_N_MAX does not reopen this.
    //
    // The fast path is disabled entirely under --meth (see the three call sites
    // below), since the analyzer hardcodes symmetric opt->a/opt->b and
    // cannot express the asymmetric OT/OB matrix. This bound is not consulted
    // there.
    const int fp_o_min = opt->o_del < opt->o_ins ? opt->o_del : opt->o_ins;
    const int fp_e_min = opt->e_del < opt->e_ins ? opt->e_del : opt->e_ins;
    // -1 (fast path off) when free gaps or a non-positive a+b leave nothing
    // provable, or at -w below 2, where the ladder cannot accept its first rung
    // and would record a->w = 2*opt->w (HIT envelope E1, ungapped_ext.h).
    const int fp_x_threshold = ungapped_x_threshold(opt->a, opt->b, fp_o_min, fp_e_min, opt->w);
    /* One mismatch past fp_x_threshold: the shifted-diagonal HIT certificate's guards
     * (UngappedX2, ungapped_ext.h); its T is 0 (off) for a scoring outside them. */
    const UngappedX2 fp_x2 = ungapped_x2_make(opt->a, opt->b, opt->o_del, opt->e_del,
                                              opt->o_ins, opt->e_ins, fp_x_threshold, opt->zdrop);
    sctx.x2 = &fp_x2;   /* before the first stage_seed_extension call: NULL is "x2 off" */
    // (fp_o_min, fp_e_min above are reused directly by ungapped_analyze_pb_x2.)

    int srt_size = MAX_SEEDS_PER_READ, fac = FAC;
    uint64_t *srt = (uint64_t *) malloc(srt_size * 8);
    xassert(srt != NULL, "out of memory: srt");
    /* Per-read slot count for the srtgg seed-order buffer. A test-only build may
     * shrink it (off by default, so production is byte-identical) to force the
     * realloc-grow path below on ordinary input -- see test/srtgg_grow_test.sh. */
#ifdef BWA_MEM3_DEBUG_SRTGG_TINY
    const int seeds_per_read_eff = 1;
#else
    const int seeds_per_read_eff = SEEDS_PER_READ;
#endif
    /* srtgg is this thread's own buffer, kept from one work item to the next
     * (seed_order_scratch_t), for the reason given at sa_coord in
     * mem_chain_seeds: it was a multi-megabyte block allocated and freed per
     * call. Every element read below is written first in this call. */
    static thread_local seed_order_scratch_t t_srtgg;
    {
        const size_t want = (size_t) nseq * seeds_per_read_eff * fac;
        if (t_srtgg.p == NULL || t_srtgg.cap < want) {
            free(t_srtgg.p);
            t_srtgg.p = (uint32_t *) malloc(want * sizeof(uint32_t));
            xassert(t_srtgg.p != NULL, "out of memory: srtgg");
            t_srtgg.cap = want;
        }
    }
    uint32_t *srtgg = t_srtgg.p;

    int spos = 0;

    /* D3 (--meth, PR-4): extension scores the ORIGINAL (unconverted) read bases
     * against the original reference, not the projected (C→T / G→A) read used for
     * seeding. seq_[l].meth_orig_seq holds the original bases as NUL-terminated
     * ASCII in the SAME orientation/order as seq_[l].seq (see the bseq1_t
     * orientation contract in bwa.h), so a 2-bit encode of it indexes identically
     * to the projected query the extension index math already assumes — every
     * qs[i] = query[...] below stays correct with no index change. We 2-bit-encode
     * into this reusable scratch buffer per read. NULL/unused outside --meth. */
    uint8_t *meth_qbuf = NULL;
    int      meth_qbuf_cap = 0;

    /* The extension query for read `l`: the projected read itself outside
     * --meth, else meth_orig_seq 2-bit-encoded into meth_qbuf (a single
     * per-thread scratch, so the encode is redone on every call -- Pass 1 calls
     * it once per read, and the two-wave second pass calls it again for each
     * read it re-stages a deferred seed for, since the scratch has been
     * overwritten by later reads by then). If meth_orig_seq is missing (should
     * not happen under --meth once ingest populates it) we fall back to the
     * projected read so the path still runs. Shared VERBATIM by both waves so
     * a deferred seed is extended against exactly the bases Pass 1 would have
     * used. */
    auto extension_query = [&](int l, int lq) -> const uint8_t * {
        if (!(opt->meth_mode && seq_[l].meth_orig_seq != NULL))
            return (const uint8_t *) seq_[l].seq;
        if (lq > meth_qbuf_cap) {
            meth_qbuf_cap = lq;
            /* Temp pointer so a NULL realloc does not leak meth_qbuf. */
            uint8_t *meth_qbuf_new = (uint8_t *) realloc(meth_qbuf, (size_t) meth_qbuf_cap);
            xassert(meth_qbuf_new != NULL, "out of memory: meth_qbuf_new");
            meth_qbuf = meth_qbuf_new;
        }
        const char *os = seq_[l].meth_orig_seq;
        if (lq > 0) nst_nt4_decode4_copy(meth_qbuf, (const unsigned char *) os, (size_t) lq);
        return meth_qbuf;
    };

    /* D3 (--meth): the ungapped seed score the extension starts from (h0, and
     * the alnreg score of a seed with no left extension). The seed matched in
     * projected 3-letter space, but its 4-letter score against the ORIGINAL
     * read + ref is not necessarily len*a -- a seed-internal variant (e.g. a
     * C/T mirror that collapsed in seed space) scores as a mismatch under the
     * per-strand matrix. Recompute the true ungapped seed score so the alnreg
     * score (hence AS, MAPQ, and mate rescue) is honest rather than
     * optimistically len*a. --meth-scoring collapsed frees C/T (and G/A) both
     * ways, so this reproduces len*a (bwameth-like); genomic penalizes the
     * variant. `query` is the ORIGINAL read (extension_query above); `rseq` is
     * the original 4-letter ref window whose origin is the function-scope
     * rmax[0]. mat[ref*5+read] is target-major (matches mem_opt_fill_meth_mat).
     * len*a outside --meth. Shared VERBATIM by Pass 1 and the two-wave second
     * pass so a deferred seed's h0 matches what Pass 1 would have staged. */
    auto seed_ext_score = [&](const mem_seed_t *sd, const mem_alnreg_t *ar,
                              const uint8_t *rseq_w, const uint8_t *query_w, int lq) -> int {
        int sc = sd->len * opt->a;
        if (opt->meth_mode && ar->meth_strand_hyp >= 0) {
            /* Under --meth-context cpg the 7-code matrix: the window is labelled
             * (derive_chain_window labels every chain with a hypothesis). */
            int sm;
            const int8_t *seed_mat = meth_model_mat(opt, ar->meth_strand_hyp, &sm);
            const int64_t roff = sd->rbeg - rmax[0];
            if (sm == 5) {
                /* 5x5 matrix: the vector column sum, with the seed's place in the read
                 * (lq bases) and in the window [rmax[0], rmax[1]) as the readable bytes. */
                sc = bwa_diag_score5_in(seed_mat, sd->len, query_w + sd->qbeg, rseq_w + roff,
                                        sd->qbeg, lq - sd->qbeg, (int) roff,
                                        (int) (rmax[1] - sd->rbeg));
            } else {
                sc = 0;
                for (int _i = 0; _i < sd->len; ++_i)
                    sc += seed_mat[ rseq_w[roff + _i] * sm + query_w[sd->qbeg + _i] ];
            }
        }
        return sc;
    };

    /* Two-wave contained-seed skip: seeds deferred in Pass 1 pending the
     * post-Pass-2 guarded purge / second batch. Empty (and the whole two-wave
     * path inert) unless two_wave is set. Per-thread, grows as needed.
     *
     * two_wave is the flag AND the proof envelope (mem_skip_contained_ext_sound):
     * the driver never runs the deferral on a scoring where its byte-identity
     * argument does not hold, whatever the flag says. */
    /* Staged extension (see ext_staged_mode) covers the seeds the two-wave
     * deferral skips, so that deferral is off under it. xlast[l] is read l's
     * last deferred slot (-1: none, or all of them resolved). */
    const int ext_mode = ext_staged_mode();
    const bool staged = ext_mode >= 0 && opt->skip_contained_ext;
    const bool ext_defer = staged && ext_mode > 0;
    /* Reads longer than this defer every seed but each chain's first (below) and may take
     * more than one second batch (the wave loop); on 150 bp WGS both cost more than they
     * save. BWA3_EXT_WIDE_MINLEN sets it: a large value turns the wider deferral off and
     * keeps every read to one second batch, and 0 applies both to every read. */
    static const int ext_wide_minlen = rescue_env_int("BWA3_EXT_WIDE_MINLEN", EXT_WIDE_MINLEN_DEFAULT);
    static thread_local std::vector<int32_t> xlast_tl;
    std::vector<int32_t> &xlast = xlast_tl;
    /* A chain with many distinct diagonals (a repeat) answers the seen-diagonal test from an
     * open-addressing set (ext_xdiag_seen) instead of rescanning its diagonals per seed, which is
     * quadratic in the chain's seeds. Short chains, nearly all of them, keep the scan. */
    static thread_local std::vector<int64_t> xhash_tl;
    std::vector<int64_t> &xhash = xhash_tl;
    if (staged) xlast.assign((size_t)nseq, -1);
    const int two_wave = !staged && opt->skip_contained_ext && mem_skip_contained_ext_sound(opt);
    static thread_local std::vector<PendingSeed> ks_pending;
    ks_pending.clear();

    /* C3b-2: per-chain reference-window derivation, shared VERBATIM between Pass 1
     * and the two-wave second pass so the two can never drift. Sets rmax[0]/rmax[1]
     * (function-scope) and rseq_out; returns chain_band and writes
     * chain_max_n_hits_out. Function-scope (captures only function-scope state +
     * takes lq/rseq_out/counts by param) so the second wave, which runs outside
     * the per-read loop, can call it. Identical computation to the former inline
     * block, so with the two-wave path off this is a pure refactor
     * (byte-identical). The `max` local is a dead write here (never read), kept
     * verbatim. */
    /* cal_max_gap memo for derive_chain_window and pe18_seed_in_container (see CalMaxGapMemo). */
    static thread_local CalMaxGapMemo mg_memo;
    {
        int max_lq = 0;
        for (int l = 0; l < nseq; ++l) if (seq_[l].l_seq > max_lq) max_lq = seq_[l].l_seq;
        mg_memo.prepare(opt, max_lq);
    }
    auto max_gap_memo = [&](int qlen) -> int { return mg_memo(opt, qlen); };

    /* A seed's own term of its chain's reference window: [rbeg - before,
     * rbeg + after). derive_chain_window takes the union of these over the
     * chain's seeds; prefetch_chain_window hints the first seed's. */
    auto seed_window_extent = [&](const mem_seed_t *t, int lq, int64_t &before, int64_t &after) {
        const int tail = lq - t->qbeg - t->len;
        before = t->qbeg + max_gap_memo(t->qbeg);
        after = t->len + (tail + max_gap_memo(tail));
    };

    auto derive_chain_window = [&](mem_chain_t *cc, int lq,
                                   uint8_t *&rseq_out, int &chain_max_n_hits_out) -> int {
        int64_t tmp;
        int max = 0;
        // get the max possible span
        rmax[0] = l_pac<<1; rmax[1] = 0;

        int chain_max_n_hits = 1;
        int64_t cb_lo=0, cb_hi=0; int cb_f=1, chain_band=0;
        for (int i = 0; i < cc->n; ++i) {
            int64_t b, e;
            const mem_seed_t *t = &cc->seeds[i];
            int64_t before, after;
            seed_window_extent(t, lq, before, after);
            b = t->rbeg - before;
            e = t->rbeg + after;

            tmp = rmax[0];
            rmax[0] = tmp < b? rmax[0] : b;
            rmax[1] = (rmax[1] > e)? rmax[1] : e;
            if (t->len > max) max = t->len;
            if (t->n_hits > chain_max_n_hits) chain_max_n_hits = t->n_hits;
            if (opt->band_start > 0) { int64_t _d = t->rbeg - t->qbeg; if (cb_f){cb_lo=cb_hi=_d; cb_f=0;} else { if(_d<cb_lo)cb_lo=_d; if(_d>cb_hi)cb_hi=_d; } }
        }
        int64_t cb_span = cb_hi - cb_lo;
        if (cb_span > opt->w) cb_span = opt->w;
        chain_band = (int)cb_span;

        rmax[0] = rmax[0] > 0? rmax[0] : 0;
        rmax[1] = rmax[1] < l_pac<<1? rmax[1] : l_pac<<1;
        if (rmax[0] < l_pac && l_pac < rmax[1])
        {
            if (cc->seeds[0].rbeg < l_pac) rmax[1] = l_pac;
            else rmax[0] = l_pac;
        }

        /* retrieve the reference sequence */
        {
            int rid = 0;
            // free rseq. cc->rid is the window's contig (asserted below), so
            // pass it as the hint and skip bns_pos2rid's bucket-table load.
            rseq_out = bns_fetch_seq_v2_rid(bns, pac, &rmax[0],
                                    cc->seeds[0].rbeg,
                                    &rmax[1], cc->rid, &rid, ref_string,
                                    (uint8_t*) seqPairArrayAux);
            assert(cc->rid == rid);
            /* --meth-context cpg: a chain with a hypothesis is scored with the
             * 7-code matrices (seed_ext_score, the OT/OB kernel objects), so
             * label its window, in its fetch frame, before the staging copies
             * (ext_reverse_copy reverses the left one). A chain without one
             * stays on plain codes and the symmetric object. */
            if (meth_cpg_on(opt) && cc->meth_hypothesis >= 0)
                meth_label_window(rseq_out, rmax[1] - rmax[0], rmax[0], rid, bns, pac, ref_string);
        }
        (void)max;
        chain_max_n_hits_out = chain_max_n_hits;
        return chain_band;
    };

    /* Each chain's reference window (bns_fetch_seq_v2 in derive_chain_window)
     * starts with a ~DRAM-latency miss on pac[] at a position nothing earlier
     * has touched, and the fetch's first touches are the window's two ends.
     * Hint every packed line of the window the chain's first seed implies (its
     * own term of the window, clamped to the seed's strand, at most
     * CHAIN_PAC_PF_LINES lines plus the last) into L2. Pure hints:
     * byte-identical. */
    auto prefetch_chain_window = [&](const mem_chain_t *cc, int lq) {
        if (cc->n == 0) return;
        const mem_seed_t *s0 = &cc->seeds[0];
        int64_t before, after;
        seed_window_extent(s0, lq, before, after);
        uintptr_t ln[CHAIN_PAC_PF_LINES + 1];
        const int nl = chain_window_pac_lines(pac, l_pac, s0->rbeg, before, after,
                                              CHAIN_PAC_PF_LINES, ln);
        for (int k = 0; k < nl; k++) __builtin_prefetch((const void *)ln[k], 0, 2);
    };

    for (int l=0; l<nseq; l++)
    {
        int max = 0;
        uint8_t *rseq = 0;

        lim_g[l+1] = 0;

        int l_query = seq_[l].l_seq;

        /* D3 (--meth, PR-4): under --meth the extension query is the ORIGINAL
         * read bases, not seq_[l].seq (the projected C→T/G→A read, used only
         * for seeding): extension must score the original read against the
         * original ref with the per-hypothesis asymmetric matrix. See
         * extension_query. */
        const uint8_t *query = extension_query(l, l_query);

        mem_chain_v *chn = &chain_ar[l];
        mem_alnreg_v *av = &av_v[l];  // alignment
        mem_chain_t *c;

        _mm_prefetch((const char*) query, _MM_HINT_NTA);

        /* The chain lists three reads on and their first seeds two on, so the
         * window hint below (one read on) and the read's own chain loop find
         * both cached. */
        ext_prefetch_chain_lists_ahead(chain_ar, l, nseq, 3);

        /* Hint the next read's first chain's window here, at the start of this
         * read, so the hint has this read's whole chain loop to land before the
         * next read's first fetch (prefetch_chain_window). */
        if (l + 1 < nseq && chain_ar[l + 1].n > 0)
            prefetch_chain_window(&chain_ar[l + 1].a[0], seq_[l + 1].l_seq);

        // aln mem allocation
        av->m = 0;
        for (int j=0; j<chn->n; j++) {
            c = &chn->a[j]; av->m += c->n;
        }
        av->a = (mem_alnreg_t*)calloc(av->m, sizeof(mem_alnreg_t));

        // aln mem allocation ends
        for (int j=0; j<chn->n; j++)
        {
            c = &chn->a[j];
            assert(c->seqid == l);

            if (c->n == 0) continue;

            /* The next chain's window, while this one is built. Reading the next
             * chain's first seed to place that hint is itself a load, so the
             * seed line of the chain after it is hinted here too: by the time
             * the window hint for that chain is placed, its seed is cached. */
            if (j + 2 < chn->n && chn->a[j + 2].n > 0)
                __builtin_prefetch((const void *) chn->a[j + 2].seeds, 0, 3);
            if (j + 1 < chn->n) prefetch_chain_window(&chn->a[j + 1], l_query);
            _mm_prefetch((const char*) (srtgg + spos + 64), _MM_HINT_NTA);
            _mm_prefetch((const char*) (lim_g), _MM_HINT_NTA);

            int chain_max_n_hits = 1;
            int chain_band = derive_chain_window(c, l_query, rseq, chain_max_n_hits);
            /* The first EXT_XDIAG_SCAN_MAX distinct diagonals of this chain's visited seeds, in
             * visit order; past them ext_xdiag_seen records the rest in xhash. */
            int64_t xdiag[EXT_XDIAG_SCAN_MAX];
            int xnd = 0;   /* entries of xdiag in use */
            uint64_t xhmask = 0;   /* xhash's size - 1 once built for this chain; 0: scanning */

            _mm_prefetch((const char*) rseq, _MM_HINT_NTA);
            // _mm_prefetch((const char*) rseq + 64, _MM_HINT_NTA);

            // assert(c->n < MAX_SEEDS_PER_READ);  // temp
            if (c->n > srt_size) {
                srt_size = c->n + 10;
                uint64_t *srt_new = (uint64_t *) realloc(srt, srt_size * 8);
                xassert(srt_new != NULL, "out of memory: srt");
                srt = srt_new;
            }

            for (int i = 0; i < c->n; ++i)
                srt[i] = (uint64_t)c->seeds[i].score<<32 | i;

            if (c->n > 1)
                ks_introsort_64(c->n, srt);

            // assert((spos + c->n) < SEEDS_PER_READ * FAC * nseq);
            if ((spos + c->n) > seeds_per_read_eff * fac * nseq) {
                // c->n is not bounded by seeds_per_read_eff, so a single
                // doubling of fac can still leave (spos + c->n) past the new
                // capacity -- keep doubling until the requested prefix fits,
                // then resize once to the final capacity.
                do {
                    fac <<= 1;
                } while ((spos + c->n) > seeds_per_read_eff * fac * nseq);
                // The thread's buffer may already be that large (an earlier
                // work item grew it); only then is there nothing to move.
                const size_t want = (size_t) nseq * seeds_per_read_eff * fac;
                if (want > t_srtgg.cap) {
                    uint32_t *srtgg_new = (uint32_t *) realloc(srtgg, want * sizeof(uint32_t));
                    // realloc may move the block; use srtgg directly everywhere (no
                    // aliasing local pointer to go stale). Fail closed on OOM.
                    xassert(srtgg_new != NULL, "out of memory: srtgg");
                    srtgg = srtgg_new;
                    t_srtgg.p = srtgg;
                    t_srtgg.cap = want;
                }
            }

            for (int i = 0; i < c->n; ++i)
                srtgg[spos++] = srt[i];

            lim_g[l+1] += c->n;

            for (int k=c->n-1; k >= 0; k--)
            {
                s = &c->seeds[(uint32_t)srt[k]];

                mem_alnreg_t *a;
                // a = kv_pushp(mem_alnreg_t, *av);
                a = &av->a[av->n++];
                /* av->a was calloc'd to av->m entries just above; av->n only
                 * ever increments (no slot is reused), so each slot is already
                 * zero on first write — the per-slot memset was redundant. */

                s->aln = av->n-1;
                a->w = opt->w;
                a->score = a->truesc = -1;
                a->rid = c->rid;
                a->frac_rep = c->frac_rep;
                a->seedlen0 = s->len;
                a->c = c; //ptr
                /* D3 (--meth, PR-3): carry the OT/OB hypothesis from chain to
                 * alnreg (-1 outside --meth) so PR-4's asymmetric extension and
                 * the output (XG) layer can select the matrix/strand. */
                a->meth_hypothesis = c->meth_hypothesis;
                /* D3 (--meth, fix): strand-adjusted hypothesis for the extension
                 * matrix. Reverse-strand seeds (s->rbeg >= l_pac, original
                 * doubled-pac) extend against the RC reference window, which
                 * flips the conversion's freed cell — so flip the hypothesis. */
                a->meth_strand_hyp = (c->meth_hypothesis < 0) ? -1
                    : (int8_t)((c->meth_hypothesis ^ (s->rbeg >= l_pac ? 1 : 0)) & 1);
                a->chain_n_hits = chain_max_n_hits;
                a->rb = a->qb = a->re = a->qe = H0_;

                /* Two-wave deferral (BWA3_EXT_STAGED=0): DEFER a seed strictly
                 * contained in a longer same-diagonal seed of this chain. It is
                 * neither staged nor purged here -- a pre-extension purge would
                 * be a prediction of Pass 3's decision, and that prediction is
                 * wrong on kilobase-scale reads (a contained seed can extend to
                 * an alnreg its container's does not cover) and under --meth
                 * (the asymmetric matrix can score the two extensions
                 * differently). Instead the seed is recorded for the post-Pass-2
                 * resolve, where the real PE18 test runs against the container's
                 * real alnreg and the seed is purged or extended accordingly. The
                 * alnreg slot stays at H0_ until then; nothing reads av between
                 * Pass 2 and the second wave. Everything the second wave needs
                 * that Pass 1 set on `a` (meth_strand_hyp above, seedlen0, c, ...)
                 * is already in place at this point. */
                /* On a read longer than ext_wide_minlen, defer every seed but
                 * the chain's first, whatever its diagonal. A long read's chain
                 * usually has seeds on other diagonals too (pieces split by an
                 * indel, or a nearby repeat copy), and the first seed's extension
                 * nearly always covers them, so Pass 3 purges them. Which seeds
                 * are deferred only moves work (see ext_staged_mode). */
                if (ext_defer && k < c->n - 1 && l_query > ext_wide_minlen) {
                    xlast[l] = (int32_t)(av->n - 1);
                    chain_stat(CHS_STAGED_DEFERRED);
                    continue;
                }
                /* Staged extension: defer a seed on the diagonal of an earlier
                 * seed of this chain (see ext_staged_mode). Like the two-wave
                 * deferral below, it leaves the slot at H0_ with everything
                 * else Pass 1 sets on `a` in place. */
                if (ext_defer) {
                    const int64_t diag = s->rbeg - s->qbeg;
                    bool seen;
                    if (xnd < EXT_XDIAG_SCAN_MAX) {
                        const int64_t *xd = xdiag;
                        int q = 0;
                        while (q < xnd && xd[q] != diag) ++q;
                        seen = q < xnd;
                    } else {
                        if (xhmask == 0) {
                            xhmask = ext_xdiag_build(xhash, xdiag, xnd, c->n);
                            chain_stat(CHS_STAGED_HASH_CHAINS);
                        }
                        seen = ext_xdiag_seen(xhash.data(), xhmask, diag);
                    }
                    if (seen) {
                        xlast[l] = (int32_t)(av->n - 1);
                        chain_stat(CHS_STAGED_DEFERRED);
                        continue;
                    }
                    if (xnd < EXT_XDIAG_SCAN_MAX) xdiag[xnd++] = diag;   /* else ext_xdiag_seen added it */
                }
                if (two_wave) {
                    int _container_si = -1;
                    if (mem_seed_ext_redundant(c, (uint32_t)srt[k], srt, k, &_container_si)) {
                        ks_pending.push_back(
                            PendingSeed{ l, j, (int)(uint32_t)srt[k], _container_si,
                                         rmax[0], rmax[1], chain_band });
                        chain_stat(CHS_CONTAINED_DEFERRED);
                        continue;
                    }
                }

                /* D3 (--meth): true ungapped seed score (== len*a outside --meth);
                 * see seed_ext_score. Computed after the deferral check so a
                 * deferred seed's score is derived in the second wave, against
                 * the same window, only if it is actually extended. */
                const int meth_seed_sc = seed_ext_score(s, a, rseq, query, l_query);

                /* Per-seed extension staging (C3a): extracted verbatim into
                 * stage_seed_extension() so the second passes reuse the identical
                 * staging, through the same sctx. */
                stage_seed_extension(s, a, c, av, query, rseq, rmax,
                                     chain_band, meth_seed_sc, l_query,
                                     opt, fp_o_min, fp_e_min, fp_x_threshold,
                                     sctx);
            }  /* end per-seed k-loop body */
        }
    }


    /* C3b-1: the Pass-2 extension scoring block (sort + per-tier band ladders,
     * LEFT then RIGHT, scattering results into av_v[sp->seqid].a[sp->regid]) is
     * wrapped in a [&] lambda so it can run a SECOND time on the guarded
     * two-wave deferred survivors (C3b-2) with zero signature plumbing -- the
     * capture sees every staging local. Scoring scatters by (seqid,regid), so a
     * second batch of re-staged pairs lands in the right alnregs. Invoked once
     * here (the main batch); byte-identical to the prior inline block. */
    auto run_extension_batch = [&]() {
    /* hist backs only sortPairsLen's key-indexed bins (tier ladders and probe rung, via
     * bsw_score_batch); its size is kept from the former tier sort's bin layout. */
    int32_t *hist = (int32_t *)_mm_malloc((MAX_SEQ_LEN8 + MAX_SEQ_LEN16 + 32) *
                                          sizeof(int32_t), 64);
    /* Stable [8-bit | 16-bit | scalar] tier partition; the kernels' sorts pack the lanes */
    sortPairsLenExt(seqPairArrayLeft128, numPairsLeft, seqPairArrayAux,
                    numPairsLeft128, numPairsLeft16, numPairsLeft1, opt->a,
                    opt->w, opt->zdrop, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins);
    assert(numPairsLeft == (numPairsLeft128 + numPairsLeft16 + numPairsLeft1));

#if BWAMEM3_UGP_PROFILE
    /* instrumentation: per-batch narrow bucket size (Group C, LEFT).
     * Counts pairs in the 8-bit tier with tight_band ∈ [1,8] for THIS worker
     * batch — the size a future narrow bucket would have. */
    {
        int narrow_sz = 0;
        for (int l = 0; l < numPairsLeft128; l++) {
            int tb = seqPairArrayLeft128[l].tight_band;
            if (tb > 0 && tb <= 8) narrow_sz++;
        }
        int bin;
        if      (narrow_sz ==   0) bin = 0;
        else if (narrow_sz <   16) bin = 1;
        else if (narrow_sz <   32) bin = 2;
        else if (narrow_sz <   64) bin = 3;
        else if (narrow_sz <  128) bin = 4;
        else if (narrow_sz <  256) bin = 5;
        else if (narrow_sz <  512) bin = 6;
        else                       bin = 7;
        tprof[UGP_NARROW_SZ_BASE + 0 * UGP_NARROW_SZ_NBINS + bin][tid]++;
    }
#endif


    // SWA
    int nthreads = 1;

    /* D3 (--meth, A1/PR-4): per-batch substitution-matrix objects. The banded-SW
     * kernel reads this->mat once per getScores16/getScores8/scalar call for ALL
     * pairs it processes (the matrix is per-SW-object, not per-pair).
     *
     * The symmetric objects (bswLeft/bswRight, built from opt->mat) drive the
     * entire non-meth pipeline and, under --meth, the non-meth (hypothesis < 0)
     * pairs. Under --meth we additionally build per-hypothesis OT/OB objects;
     * bsw_run_tier() partitions each tier's pairs by hypothesis and scores each
     * partition against its matching object, so a MIXED-hypothesis batch (the
     * common paired-end case: R1 OT + R2 OB interleaved) is scored correctly in
     * original space — the remaining PR-4 work, replacing the PR-3 symmetric
     * fallback. A homogeneous batch (e.g. single-end directional input) yields a
     * single non-empty partition, so there is no extra cost there.
     *
     * Outside --meth only the symmetric objects are built and used, and the path
     * is byte-for-byte identical to baseline. */
    // Now, process all the collected seq-pairs
    // First, left alignment, move out these calls
    auto bswLeft = make_banded_pair_wise_sw(
        opt->o_del, opt->e_del, opt->o_ins, opt->e_ins,
        opt->zdrop, opt->pen_clip5,
        opt->mat, opt->a, opt->b, nthreads);

    auto bswRight = make_banded_pair_wise_sw(
        opt->o_del, opt->e_del, opt->o_ins, opt->e_ins,
        opt->zdrop, opt->pen_clip3,
        opt->mat, opt->a, opt->b, nthreads);

    /* Per-hypothesis OT/OB objects (only under --meth). Left/right differ solely
     * in the clip-extension end bonus (pen_clip5 vs pen_clip3), matching the
     * symmetric objects above. */
    std::unique_ptr<IBandedPairWiseSW> bswLeftOt, bswLeftOb, bswRightOt, bswRightOb;
    if (opt->meth_mode) {
        /* Under --meth-context cpg the 7-code matrices (mat_m = 7): the windows
         * of chains with a hypothesis are labelled (derive_chain_window), and the
         * objects run the kernels' CpG arm on the one gated cell of each matrix
         * (set_meth_cpg below). */
        int mat_m;
        const int8_t *m_ot = meth_model_mat(opt, 1, &mat_m);   /* OT: frees C->T */
        const int8_t *m_ob = meth_model_mat(opt, 0, &mat_m);   /* OB: frees G->A */
        bswLeftOt  = make_banded_pair_wise_sw(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins,
                                              opt->zdrop, opt->pen_clip5, m_ot, opt->a, opt->b, nthreads, mat_m);
        bswLeftOb  = make_banded_pair_wise_sw(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins,
                                              opt->zdrop, opt->pen_clip5, m_ob, opt->a, opt->b, nthreads, mat_m);
        bswRightOt = make_banded_pair_wise_sw(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins,
                                              opt->zdrop, opt->pen_clip3, m_ot, opt->a, opt->b, nthreads, mat_m);
        bswRightOb = make_banded_pair_wise_sw(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins,
                                              opt->zdrop, opt->pen_clip3, m_ob, opt->a, opt->b, nthreads, mat_m);
        /* OT/OB kernels score a SUB-SLICE of the pair array in bsw_run_tier, so
         * their padding-lane overshoot would corrupt the next slice: enable the
         * guard on exactly these objects. The SYM object (bswLeft/bswRight) is a
         * whole-array / last-slice caller and stays unguarded. */
        bswLeftOt->set_guard_overshoot(true);
        bswLeftOb->set_guard_overshoot(true);
        bswRightOt->set_guard_overshoot(true);
        bswRightOb->set_guard_overshoot(true);
        if (mat_m == METH_M) {
            const int ot_val = m_ot[METH_C5 * METH_M + METH_T];   /* C5 x read T */
            const int ob_val = m_ob[METH_G6 * METH_M + METH_A];   /* G6 x read A */
            bswLeftOt->set_meth_cpg(METH_C, METH_T, ot_val);
            bswRightOt->set_meth_cpg(METH_C, METH_T, ot_val);
            bswLeftOb->set_meth_cpg(METH_G, METH_A, ob_val);
            bswRightOb->set_meth_cpg(METH_G, METH_A, ob_val);
        }
    }

    int i;
    // Left
    SeqPair *pair_ar = seqPairArrayLeft128 + numPairsLeft128 + numPairsLeft16;
    SeqPair *pair_ar_aux = seqPairArrayAux;
    int nump = numPairsLeft1;

    // per-pair tight_band proofs are still piped in via sp->tight_band
    // (consumed by the --adaptive-band ladder; the certified probe rung reads
    // sp->probe_band, which equals any nonzero tight_band and also covers longer pairs;
    // the exact ladder stops on neither, see ACCEPT_PAIR), but we no
    // longer narrow init_w from opt->w. A batched
    // SW pass shares one band across all pairs in the batch, so narrowing
    // would force FALLBACK pairs (no tight_band proof) to start with a
    // band insufficient for indels their alignment really needs. The
    // heuristic exits (a->score == prev / max_off < 3w/4) can then fire
    // on a suboptimal alignment found within the narrow band, breaking
    // chr22 parity.
    int init_w = INIT_W(opt->w);

    // scalar
    for ( i=0; i<BAND_NBAND(init_w); i++)
    {
        int32_t w = BAND_WIDTH(init_w, i);
        bsw_run_tier(BSW_TIER_SCALAR, opt,
                     bswLeft.get(), bswLeftOt.get(), bswLeftOb.get(),
                     pair_ar, seqBufLeftRef, seqBufLeftQer, nump, nthreads, w,
                     pair_ar_aux, pair_ar_aux, hist);  /* CodeRabbit: base_scratch must
                     * track pair_ar_aux (distinct from pair_ar after the retry swap),
                     * not the static seqPairArrayAux which pair_ar can alias. */

        int num = 0;
        for (int l=0; l<nump; l++)
        {
            ext_prefetch_region_ahead(av_v, pair_ar, l, nump);
            mem_alnreg_t *a;
            SeqPair *sp = &pair_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev
            int prev = a->score;
            a->score = sp->score;

            if (ACCEPT_PAIR(a->score, prev, sp->max_off, w, sp->tight_band, sp->chain_band, i))
            {
#if BWAMEM3_UGP_PROFILE
                ugp_record_left_outcome(sp, opt->a, tid);
#endif
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip5) {
                    a->qb -= sp->qle; a->rb -= sp->tle;
                    a->truesc = a->score;
                } else {
                    a->qb = 0; a->rb -= sp->gtle;
                    a->truesc = sp->gscore;
                }

                a->w = max_(a->w, w);
                band_cert_trace("ladder", sp, seq_, 1, 0, a);
                if (want_seedcov && a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i){
                        const mem_seed_t *t = &(a->c->seeds[i]);
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }

            } else {
                /* GAP2 restore (see band_cert_accept): un-pollute the ladder's `prev`. */
                if (opt->band_cert && w < opt->w) a->score = prev;
                pair_ar_aux[num++] = *sp;
            }
        }
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }


    //****************** Left - vector int16 ***********************
    assert(numPairsLeft == (numPairsLeft128 + numPairsLeft16 + numPairsLeft1));

    pair_ar = seqPairArrayLeft128 + numPairsLeft128;
    pair_ar_aux = seqPairArrayAux;

    nump = numPairsLeft16;
    init_w = INIT_W(opt->w);
    /* item 2: certified probe rung on the 16-bit tier, as a PURE PREPEND. The 16-bit
     * ladder already probes narrow (its first rung is INIT_W(opt->w) = 20); the rung certifies the
     * proven-narrow (tb != 0, w_need <= w_cap) pairs at the per-w_need ceiling (BUCKET_CEIL in
     * bsw_tb_probe_rung, capped at w_cap) and removes them
     * early, byte-identically (a certified pair's fields are band-invariant beyond its bucket, so
     * the bucket and the width-20 probe finalize identically). Everything else -- ineligible pairs
     * (tb == 0, or w_need > w_cap) and the rare uncertified pair -- falls through to the UNCHANGED
     * [20, opt->w, ...] ladder and keeps its cheap w=20 first probe.
     *
     * init_w is deliberately NOT raised to opt->w here (it is on the 8-bit tier, which has no w=20
     * probe to preserve). The 16-bit tier is ~all tb=0 on short reads; raising init_w would force
     * those ineligible pairs to probe at opt->w first (5x wider) -- a measured ~0.12% regression on
     * 2x150 with no offsetting narrow population. As a pure prepend the rung is zero-cost on short
     * reads (no eligible pairs -> immediate return) and wins on long-read/SBX (~25% 16-bit tier). */
    nump = bsw_tb_probe_rung(BSW_TIER_16, opt, av_v, bswLeft.get(), bswLeftOt.get(), bswLeftOb.get(),
                             pair_ar, seqBufLeftRef, seqBufLeftQer, nump, nthreads,
                             pair_ar_aux, hist, seq_, opt->pen_clip5, /*is_left=*/1, tid);
    /* long pairs skip the narrow rung (bsw16_probe_skip_front): they are pair_ar[0, nskip16l) */
    const int nskip16l = opt->band_cert && init_w < opt->w ? bsw16_probe_skip_front(pair_ar, nump) : 0;
    for ( i=0; i<BAND_NBAND(init_w); i++)
    {
        int32_t w = BAND_WIDTH(init_w, i);
        const int skip = i == 0 ? nskip16l : 0;
        SeqPair *const run_ar = pair_ar + skip;
        const int run_n = nump - skip;
        bsw_run_tier(BSW_TIER_16, opt,
                     bswLeft.get(), bswLeftOt.get(), bswLeftOb.get(),
                     run_ar, seqBufLeftRef, seqBufLeftQer, run_n, nthreads, w,
                     pair_ar_aux, pair_ar_aux, hist);  /* CodeRabbit: base_scratch must
                     * track pair_ar_aux (distinct from pair_ar after the retry swap),
                     * not the static seqPairArrayAux which pair_ar can alias. */
        /* Report the caller's slice arithmetic, not a kernel-side observation. */
        if (i == 0 && opt->band_cert && init_w < opt->w) probe_rung_report_skip16(1, nskip16l, nump, run_n);

        int num = 0;
        for (int l=0; l<run_n; l++)
        {
            ext_prefetch_region_ahead(av_v, run_ar, l, run_n);
            mem_alnreg_t *a;
            SeqPair *sp = &run_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev

            int prev = a->score;
            a->score = sp->score;


            if (ACCEPT_PAIR(a->score, prev, sp->max_off, w, sp->tight_band, sp->chain_band, i))
            {
#if BWAMEM3_UGP_PROFILE
                ugp_record_left_outcome(sp, opt->a, tid);
#endif
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip5) {
                    a->qb -= sp->qle; a->rb -= sp->tle;
                    a->truesc = a->score;
                } else {
                    a->qb = 0; a->rb -= sp->gtle;
                    a->truesc = sp->gscore;
                }

                a->w = max_(a->w, w);
                band_cert_trace("ladder", sp, seq_, 1, 0, a);
                if (want_seedcov && a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i){
                        const mem_seed_t *t = &(a->c->seeds[i]);
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
            } else {
                /* GAP2 restore (see band_cert_accept): un-pollute the ladder's `prev`. */
                if (opt->band_cert && w < opt->w) a->score = prev;
                pair_ar_aux[num++] = *sp;
            }
        }
        /* the pairs that skipped the narrow rung go on to the next rung untouched */
        for (int l = 0; l < skip; l++) pair_ar_aux[num++] = pair_ar[l];
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }

    //****************** Left - vector int8 ***********************
    pair_ar = seqPairArrayLeft128;
    pair_ar_aux = seqPairArrayAux;

    nump = numPairsLeft128;
    init_w = opt->w;
    /* commit 4: certified probe rung. Finalizes the proven-narrow
     * 8-bit pairs at the probe width (byte-identical); returns the count left
     * (ineligible + uncertified), compacted to the front, for the ladder. */
    nump = bsw_tb_probe_rung(BSW_TIER_8, opt, av_v, bswLeft.get(), bswLeftOt.get(), bswLeftOb.get(),
                             pair_ar, seqBufLeftRef, seqBufLeftQer, nump, nthreads,
                             pair_ar_aux, hist, seq_, opt->pen_clip5, /*is_left=*/1, tid);
    for ( i=0; i<BAND_NBAND(init_w); i++)
    {
        int32_t w = BAND_WIDTH(init_w, i);

        /* These pairs were bucketed for the 8-bit path at the initial band
         * opt->w (which the envelope proved <= BSW8_MAX_W). Once the doubling
         * retry pushes w >= 128 the diagonal-offset int8 encoding can no longer
         * represent the band, so bsw_run_tier (BSW_TIER_8) diverts that
         * iteration to the 16-bit kernel rather than feeding getScores8 an
         * unrepresentable band. The ladder's stop test is unaffected (it reads
         * the kernel's outputs, not which kernel ran). */
        bsw_run_tier(BSW_TIER_8, opt,
                     bswLeft.get(), bswLeftOt.get(), bswLeftOb.get(),
                     pair_ar, seqBufLeftRef, seqBufLeftQer, nump, nthreads, w,
                     pair_ar_aux, pair_ar_aux, hist);  /* CodeRabbit: base_scratch must
                     * track pair_ar_aux (distinct from pair_ar after the retry swap),
                     * not the static seqPairArrayAux which pair_ar can alias. */

        int num = 0;
        for (int l=0; l<nump; l++)
        {
            ext_prefetch_region_ahead(av_v, pair_ar, l, nump);
            mem_alnreg_t *a;
            SeqPair *sp = &pair_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev

            int prev = a->score;
            a->score = sp->score;

            if (ACCEPT_PAIR(a->score, prev, sp->max_off, w, sp->tight_band, sp->chain_band, i))
            {
#if BWAMEM3_UGP_PROFILE
                ugp_record_left_outcome(sp, opt->a, tid);
#endif
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip5) {
                    a->qb -= sp->qle; a->rb -= sp->tle;
                    a->truesc = a->score;
                } else {
                    a->qb = 0; a->rb -= sp->gtle;
                    a->truesc = sp->gscore;
                }

                a->w = max_(a->w, w);
                band_cert_trace("ladder", sp, seq_, 1, 0, a);
                if (want_seedcov && a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i){
                        const mem_seed_t *t = &(a->c->seeds[i]);
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
            } else {
                /* GAP2 restore (see band_cert_accept): un-pollute the ladder's `prev`. */
                if (opt->band_cert && w < opt->w) a->score = prev;
                pair_ar_aux[num++] = *sp;
            }
        }
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }

    // **********************************************************
    // post-left-SW right-side ungapped pass. The per-seed fast-
    // path skipped right ext for 93% of pairs because a->score was still
    // -1 at construction time (left SW hadn't run yet). Now that left
    // SW is done, a->score is final. Fill each pair's h0 (the right
    // extension's h0 is the left-extension alnreg score) and run ungapped
    // analysis on every right pair, in one pass over the regions. Filling
    // h0 here rather than in a pass of its own reads the same scores: a
    // seed stages at most one right pair and each seed has its own region,
    // so no pair's HIT below writes a region whose score another pair's h0
    // reads.
    //   HIT    → fill a->* directly, compact the pair out of the array.
    //   TIGHT  → set sp->tight_band (--adaptive-band stop; the probe rung reads sp->probe_band).
    //   FALL   → leave tight_band at construction default (typically 0).
#ifdef BWA_MEM3_DEBUG_RIGHT_H0_XCHECK
    /* The one-pass h0 fill below relies on no two right pairs sharing a region.
     * Opt-in check: make EXTRA_CXXFLAGS=-DBWA_MEM3_DEBUG_RIGHT_H0_XCHECK */
    {
        std::vector<uint64_t> keys((size_t)numPairsRight);
        for (int l = 0; l < numPairsRight; l++)
            keys[l] = ((uint64_t)(uint32_t)seqPairArrayRight128[l].seqid << 32)
                    | (uint32_t)seqPairArrayRight128[l].regid;
        std::sort(keys.begin(), keys.end());
        xassert(std::adjacent_find(keys.begin(), keys.end()) == keys.end(),
                "two right-extension pairs share a region; the one-pass h0 fill is not exact");
    }
#endif
    {
        int compacted = 0;
        for (int l = 0; l < numPairsRight; l++) {
            ext_prefetch_region_ahead(av_v, seqPairArrayRight128, l, numPairsRight);
            SeqPair *sp = &seqPairArrayRight128[l];
            mem_alnreg_t *a = &(av_v[sp->seqid].a[sp->regid]);
            sp->h0 = a->score;
            int keep = 1;
            // Skip pairs already analyzed at construction time (a->score
            // was non-(-1) then; UGP_R_ATTEMPT and outcome counters fired
            // there). Without this guard, those pairs would double-count.
            // !opt->meth_mode: the analyzer hardcodes symmetric opt->a/opt->b
            // and cannot honor the per-strand asymmetric matrix, so a HIT here
            // would fill a->score / qe / re from symmetric scoring and compact
            // the pair out, bypassing the asymmetric banded SW. The two
            // construction-time passes are gated the same way (see ~3397/3618).
            if (!opt->meth_mode && !sp->ugp_r_attempted &&
                sp->len1 >= sp->len2 && sp->len2 > 0 && sp->len2 <= FP_N_MAX) {
                tprof[UGP_R_ATTEMPT][tid]++;
                const uint8_t *qs = seqBufRightQer + sp->idq;
                const uint8_t *rs = seqBufRightRef + sp->idr;
                int fp_score, fp_qle, fp_gscore, fp_gtle, fp_band, fp_pband;
                int fp_st = ungapped_analyze_pb_x2(qs, rs, sp->len2, sp->len1, &fp_x2, sp->h0,
                                                 opt->a, opt->b,
                                                 fp_o_min, fp_e_min,
                                                 fp_x_threshold, opt->w, opt->zdrop,
                                                 &fp_score, &fp_qle,
                                                 &fp_gscore, &fp_gtle,
                                                 &fp_band, &fp_pband);
                if (fp_st == FP_STATUS_HIT) {
                    tprof[UGP_R_HIT][tid]++;
                    tprof[UGP_R_UNGAPPED][tid]++;
                    tprof[UGP_SCORE_HIST_BASE + 1 * UGP_SCORE_HIST_NBINS
                          + ugp_score_bin(fp_score)][tid]++;
                    // Mirror post-right-SW extraction. a->qe / a->re were
                    // set in the per-seed construction loop to the pre-
                    // extension anchor positions (s->qbeg+s->len / s->rbeg+s->len).
                    int l_query = seq_[sp->seqid].l_seq;
                    a->score = fp_score;
                    if (fp_gscore <= 0 || fp_gscore <= a->score - opt->pen_clip3) {
                        a->qe += fp_qle;
                        a->re += fp_qle; // tle == qle on diagonal
                        a->truesc += a->score - sp->h0;
                    } else {
                        a->qe = l_query;
                        a->re += fp_gtle;
                        a->truesc += fp_gscore - sp->h0;
                    }
                    a->w = max_(a->w, opt->w);
                    if (want_seedcov && a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_) {
                        int ii;
                        for (ii = 0, a->seedcov = 0; ii < a->c->n; ++ii) {
                            const mem_seed_t *t = &a->c->seeds[ii];
                            if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                                t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                                a->seedcov += t->len;
                        }
                    }
                    keep = 0;
                } else if (fp_st == FP_STATUS_TIGHT) {
                    sp->tight_band = fp_band;
                    tprof[UGP_R_TIGHT][tid]++;
                    if (fp_band <= 8)        tprof[UGP_R_TB_1_8][tid]++;
                    else if (fp_band <= 32)  tprof[UGP_R_TB_9_32][tid]++;
                    else                     tprof[UGP_R_TB_33_MAX][tid]++;

                }
                if (keep) sp->probe_band = (int16_t)min_(fp_pband, INT16_MAX);   // probe rung only; min_: extreme -w guard
            }
            if (keep) {
                if (compacted != l)
                    seqPairArrayRight128[compacted] = *sp;
                compacted++;
            }
        }
        numPairsRight = compacted;
    }

    sortPairsLenExt(seqPairArrayRight128, numPairsRight, seqPairArrayAux,
                    numPairsRight128, numPairsRight16, numPairsRight1, opt->a,
                    opt->w, opt->zdrop, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins);

    assert(numPairsRight == (numPairsRight128 + numPairsRight16 + numPairsRight1));

#if BWAMEM3_UGP_PROFILE
    /* instrumentation (Groups A, B, C — RIGHT). Run after the post-
     * left-SW analyze pass + tier partition: sp->tight_band is now final and
     * the tiers are contiguous runs [8-bit | 16-bit | scalar], in that order. */
    {
        int narrow_sz = 0;
        for (int l = 0; l < numPairsRight; l++) {
            SeqPair *sp_ = &seqPairArrayRight128[l];
            int tb_ = sp_->tight_band;
            int t_tier;
            /* tier = position in sortPairsLenExt's partition (no 2nd copy of its rule) */
            if      (l < numPairsRight128)                    t_tier = 0;
            else if (l < numPairsRight128 + numPairsRight16)  t_tier = 1;
            else                                              t_tier = 2;
            int fine_bin;
            if      (tb_ ==  0) fine_bin = 0;
            else if (tb_ <=  2) fine_bin = 1;
            else if (tb_ <=  4) fine_bin = 2;
            else if (tb_ <=  8) fine_bin = 3;
            else if (tb_ <= 16) fine_bin = 4;
            else if (tb_ <= 32) fine_bin = 5;
            else if (tb_ <= 48) fine_bin = 6;
            else if (tb_ <= 64) fine_bin = 7;
            else if (tb_ <= 80) fine_bin = 8;
            else                fine_bin = 9;
            tprof[UGP_FINE_BASE + 1 * UGP_FINE_NBINS + fine_bin][tid]++;
            if (t_tier <= 1) {
                int band_bin;
                if      (tb_ ==  0) band_bin = 0;
                else if (tb_ <=  8) band_bin = 1;
                else if (tb_ <= 32) band_bin = 2;
                else                band_bin = 3;
                tprof[UGP_TIER_TB_BASE + 1 * 8 + t_tier * 4 + band_bin][tid]++;
            }
            if (t_tier == 0 && tb_ > 0 && tb_ <= 8) narrow_sz++;
        }
        int bin;
        if      (narrow_sz ==   0) bin = 0;
        else if (narrow_sz <   16) bin = 1;
        else if (narrow_sz <   32) bin = 2;
        else if (narrow_sz <   64) bin = 3;
        else if (narrow_sz <  128) bin = 4;
        else if (narrow_sz <  256) bin = 5;
        else if (narrow_sz <  512) bin = 6;
        else                       bin = 7;
        tprof[UGP_NARROW_SZ_BASE + 1 * UGP_NARROW_SZ_NBINS + bin][tid]++;
    }
#endif

    pair_ar = seqPairArrayRight128 + numPairsRight128 + numPairsRight16;
    pair_ar_aux = seqPairArrayAux;
    nump = numPairsRight1;
    init_w = INIT_W(opt->w);

    for ( i=0; i<BAND_NBAND(init_w); i++)
    {
        int32_t w = BAND_WIDTH(init_w, i);
        bsw_run_tier(BSW_TIER_SCALAR, opt,
                     bswRight.get(), bswRightOt.get(), bswRightOb.get(),
                     pair_ar, seqBufRightRef, seqBufRightQer, nump, nthreads, w,
                     pair_ar_aux, pair_ar_aux, hist);  /* CodeRabbit: base_scratch must
                     * track pair_ar_aux (distinct from pair_ar after the retry swap),
                     * not the static seqPairArrayAux which pair_ar can alias. */
        int num = 0;

        for (int l=0; l<nump; l++)
        {
            ext_prefetch_region_ahead(av_v, pair_ar, l, nump);
            mem_alnreg_t *a;
            SeqPair *sp = &pair_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev
            int prev = a->score;
            a->score = sp->score;

            // no further banding
            if (ACCEPT_PAIR(a->score, prev, sp->max_off, w, sp->tight_band, sp->chain_band, i))
            {
#if BWAMEM3_UGP_PROFILE
                ugp_record_right_outcome(sp, tid);
#endif
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip3) {
                    a->qe += sp->qle, a->re += sp->tle;
                    a->truesc += a->score - sp->h0;
                } else {
                    int l_query = seq_[sp->seqid].l_seq;
                    a->qe = l_query, a->re += sp->gtle;
                    a->truesc += sp->gscore - sp->h0;
                }
                a->w = max_(a->w, w);
                band_cert_trace("ladder", sp, seq_, 0, 0, a);
                if (want_seedcov && a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i) {
                        const mem_seed_t *t = &a->c->seeds[i];
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
            } else {
                /* GAP2 restore (see band_cert_accept): un-pollute the ladder's `prev`. */
                if (opt->band_cert && w < opt->w) a->score = prev;
                pair_ar_aux[num++] = *sp;
            }
        }
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }

    // ************************* Right - vector int16 **********************
    pair_ar = seqPairArrayRight128 + numPairsRight128;
    pair_ar_aux = seqPairArrayAux;
    nump = numPairsRight16;
    init_w = INIT_W(opt->w);
    /* item 2: certified probe rung on the 16-bit tier (mirror of the LEFT 16-bit
     * rung; pen_clip3, is_left=0). See the LEFT block for the byte-identity argument and why
     * init_w stays at INIT_W(opt->w) (pure prepend; no short-read regression). */
    nump = bsw_tb_probe_rung(BSW_TIER_16, opt, av_v, bswRight.get(), bswRightOt.get(), bswRightOb.get(),
                             pair_ar, seqBufRightRef, seqBufRightQer, nump, nthreads,
                             pair_ar_aux, hist, seq_, opt->pen_clip3, /*is_left=*/0, tid);

    /* long pairs skip the narrow rung, as on the left */
    const int nskip16r = opt->band_cert && init_w < opt->w ? bsw16_probe_skip_front(pair_ar, nump) : 0;
    for ( i=0; i<BAND_NBAND(init_w); i++)
    {
        int32_t w = BAND_WIDTH(init_w, i);
        const int skip = i == 0 ? nskip16r : 0;
        SeqPair *const run_ar = pair_ar + skip;
        const int run_n = nump - skip;
        bsw_run_tier(BSW_TIER_16, opt,
                     bswRight.get(), bswRightOt.get(), bswRightOb.get(),
                     run_ar, seqBufRightRef, seqBufRightQer, run_n, nthreads, w,
                     pair_ar_aux, pair_ar_aux, hist);  /* CodeRabbit: base_scratch must
                     * track pair_ar_aux (distinct from pair_ar after the retry swap),
                     * not the static seqPairArrayAux which pair_ar can alias. */
        /* Report the caller's slice arithmetic, not a kernel-side observation. */
        if (i == 0 && opt->band_cert && init_w < opt->w) probe_rung_report_skip16(0, nskip16r, nump, run_n);

        int num = 0;

        for (int l=0; l<run_n; l++)
        {
            ext_prefetch_region_ahead(av_v, run_ar, l, run_n);
            mem_alnreg_t *a;
            SeqPair *sp = &run_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev
            //OutScore *o = outScoreArray + l;
            int prev = a->score;
            a->score = sp->score;

            // no further banding
            if (ACCEPT_PAIR(a->score, prev, sp->max_off, w, sp->tight_band, sp->chain_band, i))
            {
#if BWAMEM3_UGP_PROFILE
                ugp_record_right_outcome(sp, tid);
#endif
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip3) {
                    a->qe += sp->qle, a->re += sp->tle;
                    a->truesc += a->score - sp->h0;
                } else {
                    int l_query = seq_[sp->seqid].l_seq;
                    a->qe = l_query, a->re += sp->gtle;
                    a->truesc += sp->gscore - sp->h0;
                }
                a->w = max_(a->w, w);
                band_cert_trace("ladder", sp, seq_, 0, 0, a);
                if (want_seedcov && a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i) {
                        const mem_seed_t *t = &a->c->seeds[i];
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
            } else {
                /* GAP2 restore (see band_cert_accept): un-pollute the ladder's `prev`. */
                if (opt->band_cert && w < opt->w) a->score = prev;
                pair_ar_aux[num++] = *sp;
            }
        }
        /* the pairs that skipped the narrow rung go on to the next rung untouched */
        for (int l = 0; l < skip; l++) pair_ar_aux[num++] = pair_ar[l];
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }


    // ************************* Right, vector int8 **********************
    pair_ar = seqPairArrayRight128;
    pair_ar_aux = seqPairArrayAux;
    nump = numPairsRight128;
    init_w = opt->w;
    /* commit 4: certified probe rung (mirror of the LEFT rung; pen_clip3). */
    nump = bsw_tb_probe_rung(BSW_TIER_8, opt, av_v, bswRight.get(), bswRightOt.get(), bswRightOb.get(),
                             pair_ar, seqBufRightRef, seqBufRightQer, nump, nthreads,
                             pair_ar_aux, hist, seq_, opt->pen_clip3, /*is_left=*/0, tid);

    for ( i=0; i<BAND_NBAND(init_w); i++)
    {
        int32_t w = BAND_WIDTH(init_w, i);

        /* See the LEFT int8 loop: bsw_run_tier (BSW_TIER_8) diverts w >= 128
         * retry iterations to the 16-bit kernel (the diagonal-offset int8 band
         * can't represent it). The ladder's stop test is unaffected. */
        bsw_run_tier(BSW_TIER_8, opt,
                     bswRight.get(), bswRightOt.get(), bswRightOb.get(),
                     pair_ar, seqBufRightRef, seqBufRightQer, nump, nthreads, w,
                     pair_ar_aux, pair_ar_aux, hist);  /* CodeRabbit: base_scratch must
                     * track pair_ar_aux (distinct from pair_ar after the retry swap),
                     * not the static seqPairArrayAux which pair_ar can alias. */

        int num = 0;

        for (int l=0; l<nump; l++)
        {
            ext_prefetch_region_ahead(av_v, pair_ar, l, nump);
            mem_alnreg_t *a;
            SeqPair *sp = &pair_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev
            //OutScore *o = outScoreArray + l;
            int prev = a->score;
            a->score = sp->score;
            // no further banding
            if (ACCEPT_PAIR(a->score, prev, sp->max_off, w, sp->tight_band, sp->chain_band, i))
            {
#if BWAMEM3_UGP_PROFILE
                ugp_record_right_outcome(sp, tid);
#endif
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip3) {
                    a->qe += sp->qle, a->re += sp->tle;
                    a->truesc += a->score - sp->h0;
                } else {
                    int l_query = seq_[sp->seqid].l_seq;
                    a->qe = l_query, a->re += sp->gtle;
                    a->truesc += sp->gscore - sp->h0;
                }
                a->w = max_(a->w, w);
                band_cert_trace("ladder", sp, seq_, 0, 0, a);
                if (want_seedcov && a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i) {
                        const mem_seed_t *t = &a->c->seeds[i];
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
            } else {
                /* GAP2 restore (see band_cert_accept): un-pollute the ladder's `prev`. */
                if (opt->band_cert && w < opt->w) a->score = prev;
                pair_ar_aux[num++] = *sp;
            }
        }
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }

    _mm_free(hist);
    };  /* end run_extension_batch lambda */
    run_extension_batch();

    /* ---- Two-wave second pass, inert unless BWA3_EXT_STAGED=0 selects the two-wave path. Every
     * root/container alnreg now has real post-Pass-2 coords. For each deferred
     * seed, run the REAL PE18 containment test against its container's real
     * alnreg; GUARDED by container.aln < s.aln so the purge matches flag-OFF's
     * Pass-3 decision by induction (the guard closes the long-read
     * seed-rescoring slot-order inversion). Guard-passing seeds are purged
     * (their SW is skipped -- the win); the rest are re-staged and scored by a
     * second run_extension_batch(). Nothing reads av between here and Pass 3,
     * so leaving deferred slots at H0_ until now is safe. ---- */
    if (two_wave && !ks_pending.empty()) {
        reset_staging();   /* reuse the (now-consumed) staging arrays */
        size_t pi = 0;
        while (pi < ks_pending.size()) {
            const int gl = ks_pending[pi].l;
            const int gj = ks_pending[pi].j;
            mem_chain_t *gc = &chain_ar[gl].a[gj];
            mem_alnreg_v *gav = &av_v[gl];
            const int gl_query = seq_[gl].l_seq;

            /* This chain's reference window AND this read's extension query,
             * restored LAZILY the first time a seed of this group survives the
             * guard. On short reads nearly every deferred seed is purged, and a
             * purge needs neither, so most groups never pay for them. When
             * needed, rmax[] is reset to the cached post-clamp bounds and the
             * window re-fetched with them: the fetch clamps idempotently, so
             * rseq and rmax[] are exactly what Pass 1 staged this chain
             * against. The query is re-derived by extension_query: outside
             * --meth it is seq_[gl].seq; under --meth the per-thread encode
             * scratch has been overwritten by later reads since Pass 1, so
             * meth_orig_seq is re-encoded (same input, same bytes). */
            uint8_t *grseq = 0;
            const uint8_t *gquery = NULL;
            int gchain_band = 0;
            bool gwin = false;

            /* Resolve every pending seed of this (l,j) group. */
            for (; pi < ks_pending.size()
                   && ks_pending[pi].l == gl && ks_pending[pi].j == gj; ++pi) {
                /* Pass 2 has run since these seeds were last read, so hint the
                 * next pending seed's lines (its seed and its container seed, in
                 * whichever group) while this one is judged. Hints only. */
                if (pi + 1 < ks_pending.size()) {
                    const PendingSeed &nx = ks_pending[pi + 1];
                    const mem_chain_t *nc = &chain_ar[nx.l].a[nx.j];
                    __builtin_prefetch((const void *) &nc->seeds[nx.seed_idx], 0, 3);
                    __builtin_prefetch((const void *) &nc->seeds[nx.container_si], 0, 3);
                }
                const mem_seed_t *ps = &gc->seeds[ks_pending[pi].seed_idx];
                mem_alnreg_t *pa = &gav->a[ps->aln];
                const mem_seed_t *pc = &gc->seeds[ks_pending[pi].container_si];

                /* GUARD: only pre-purge when the container sits at an earlier
                 * slot (so flag-OFF's Pass 3 also purges ps at its own turn) AND
                 * the real PE18 predicate confirms containment against the
                 * container's real extended alnreg. Else extend ps.
                 *
                 * Why this is exact: flag-OFF extends EVERY seed in the main
                 * batch and only then lets Pass 3 purge, in slot order, each seed
                 * that (A) is PE18-contained in an earlier still-live alnreg and
                 * (B) has no interfering higher-priority same-chain seed. So
                 * extending a deferred seed here is always output-safe (Pass 3
                 * then judges it exactly as flag-OFF does, given its alnreg is
                 * scored into its OWN slot -- see sp.regid in the staging
                 * helper); only a purge must be certain. This purge is: (B) holds
                 * because mem_seed_ext_redundant's interference scan covers a
                 * superset of Pass 3's; (A) holds because the container is
                 * earlier and either stays live, or is itself purged by an
                 * alnreg that, containing the longer same-diagonal seed, also
                 * PE18-contains ps. Testing other earlier alnregs would need
                 * their Pass-3 liveness (not transitive), so it is not done. */
                bool purge = false;
                if (pc->aln < ps->aln) {
                    const mem_alnreg_t *cp = &gav->a[pc->aln];
                    /* container must be a live, extended root (C1 guarantees it
                     * is never itself deferred); guard defensively. */
                    if (!(cp->qb == -1 && cp->qe == -1) &&
                        pe18_seed_in_container(ps, cp, gl_query, opt, &mg_memo) == PE18_CONTAINED)
                        purge = true;
                }
                if (purge) {
                    pa->qb = pa->qe = -1;   /* skip its SW: the two-wave win */
                    chain_stat(CHS_CONTAINED_PURGED);
                    continue;
                }
                chain_stat(CHS_CONTAINED_EXTENDED);
                /* Extend ps in the second batch: restore the window + query,
                 * recompute its seed score exactly as Pass 1 would have (the
                 * meth-matrix score under --meth, len*a otherwise -- with the
                 * restored rmax[0] the ref offset is Pass 1's), and stage. */
                if (!gwin) {
                    rmax[0] = ks_pending[pi].rmax0;
                    rmax[1] = ks_pending[pi].rmax1;
                    int grid = 0;
                    grseq = bns_fetch_seq_v2_rid(bns, pac, &rmax[0], gc->seeds[0].rbeg,
                                             &rmax[1], gc->rid, &grid, ref_string,
                                             (uint8_t *) seqPairArrayAux);
                    xassert(gc->rid == grid, "two-wave: chain rid mismatch on window re-fetch");
                    /* Labelled exactly as derive_chain_window labels it in Pass 1. */
                    if (meth_cpg_on(opt) && gc->meth_hypothesis >= 0)
                        meth_label_window(grseq, rmax[1] - rmax[0], rmax[0], grid, bns, pac, ref_string);
                    gchain_band = ks_pending[pi].chain_band;
                    gquery = extension_query(gl, gl_query);
                    gwin = true;
                }
                const int meth_seed_sc = seed_ext_score(ps, pa, grseq, gquery, gl_query);
                stage_seed_extension(ps, pa, gc, gav, gquery, grseq, rmax,
                                     gchain_band, meth_seed_sc, gl_query,
                                     opt, fp_o_min, fp_e_min, fp_x_threshold,
                                     sctx);
            }
        }
        /* Score the deferred survivors (byte-identical to their being in the
         * main batch; scatter is by (seqid,regid)). Skipped when the guard
         * purged every deferred seed: with no pairs staged the batch has no
         * output effect (the sorts and every tier rung return on an empty
         * input, and the scatter loops run zero times), so this only avoids
         * its fixed per-call setup -- two SW-object constructions and the
         * histogram allocation. */
        if (numPairsLeft > 0 || numPairsRight > 0)
            run_extension_batch();
    }

    if (numPairsLeft >= *wsize_pair || numPairsRight >= *wsize_pair)
    {   // refine it!
        err_fatal_quick(NULL, "Error: Unexpected behaviour!!!\n"
                        "Error: assert failed for seqPair size, "
                        "numPairsLeft: %d, numPairsRight %d, lim: %lld\nExiting.\n",
                        numPairsLeft, numPairsRight, (long long)*wsize_pair);
    }
    /* Discard seeds and hence their alignemnts */

    lim_g[0] = 0;
    for (int l=1; l<nseq; l++)
        lim_g[l] += lim_g[l-1];

    // One counter per read of the item. An align item is up to XBATCH_MAX
    // blocks of BATCH_SIZE reads (cross-item extension pooling), too many for
    // the stack, so a per-thread buffer that only grows: no allocator
    // round-trip per call once it has reached the item size.
    static thread_local std::vector<int> lim_buf;
    lim_buf.assign((size_t) nseq, 0);
    int *lim = lim_buf.data();

    /* Pass-3 kept-set index (byte-identical; see P3KeptIndex). */
    static thread_local P3KeptIndex p3_kept;

    /* Pass 3 for read l, from its slot `resume` on (0: the whole read). Returns
     * -1 when the read is done. Under the staged extension it can instead PAUSE
     * and return the slot to resume at: the slot of a seed it is about to keep
     * whose alnreg was never extended, or the slot after a kept seed that put
     * the read in the fallback scan while deferred seeds lie ahead. Nothing is
     * written for the seed it pauses on. A resumed call first rebuilds the
     * kept-set index and the fallback state from the slots below `resume`:
     * srt2 marks the purged ones, lim[l] already counts the kept ones. A
     * fallback-scan pause, which needs every deferred seed ahead extended, is
     * returned as ~slot (<= -2; see p3_pause). */
    auto p3_read = [&](int l, int resume) -> int {
        int s_start = 0, s_end = 0;
        uint32_t *srtg = srtgg + lim_g[l];
        /* The index answers the scan below exactly while every kept seed's alnreg
         * is live (see P3KeptIndex). p3_fallback flips -- for the rest of the
         * read -- the moment a seed is kept whose slot is dead, and the original
         * lim-bounded scan takes over from there. */
        p3_kept.clear();
        bool p3_fallback = false;
        if (resume == 0) chain_stat(CHS_P3_READS);
        /* A kept alnreg with no bounds puts the read in the fallback scan
         * (BWA3_P3_FORCE_FALLBACK: every kept alnreg counts as one). */
        const bool force_fallback = p3_force_fallback();
        auto p3_dead = [force_fallback](const mem_alnreg_t *r) {
            return force_fallback || (r->qb == -1 && r->qe == -1);
        };

        int l_query = seq_[l].l_seq;
        mem_chain_v *chn = &chain_ar[l];
        mem_alnreg_v *av = &av_v[l];  // alignment
        mem_chain_t *c;

        for (int j=0; j<chn->n; j++)
        {
            c = &chn->a[j];
            assert(c->seqid == l);

            s_end = s_start + c->n;

            uint32_t *srt2 = srtg + s_start;
            s_start += c->n;

            int k = 0;
            for (k = c->n-1; k >= 0; k--)
            {
                if (resume > 0) {
                    if (srt2[k] == UINT_MAX) continue;   /* purged before the pause */
                    s = &c->seeds[srt2[k]];
                    if (s->aln < resume) {                /* kept before the pause */
                        const mem_alnreg_t *_kr = &av->a[s->aln];
                        if (!p3_fallback) {
                            if (p3_dead(_kr)) p3_fallback = true;
                            else p3_kept.insert(_kr, s->aln);
                        }
                        continue;
                    }
                }
                s = &c->seeds[srt2[k]];
                int i = 0;
                int v = 0;
                if (!p3_fallback) {
                    /* Only the boolean `v < lim[l]` of the scan below is consumed
                     * (v is reassigned before its next read), and the index
                     * evaluates exactly that. */
                    v = p3_kept.contains(s, av->a, l_query, opt, &mg_memo) ? 0 : lim[l];
#ifdef BWA_MEM3_DEBUG_P3_XCHECK
                    {   /* cross-check the index and the memo against the original scan */
                        int xv = 0;
                        for (int xi = 0; xi < av->n && xv < lim[l]; ++xi) {
                            const mem_alnreg_t *xp = &av->a[xi];
                            if (xp->qb == -1 && xp->qe == -1) continue;
                            if (pe18_seed_in_container(s, xp, l_query, opt, nullptr) == PE18_CONTAINED) break;
                            xv++;
                        }
                        xassert((xv < lim[l]) == (v < lim[l]), "P3 index disagrees with the scan");
                    }
#endif
                } else {
                    for (i = 0; i < av->n && v < lim[l]; ++i)  // test whether extension has been made before
                    {
                        mem_alnreg_t *p = &av->a[i];
                        if (p->qb == -1 && p->qe == -1) {
                            continue;   // purged candidate: skip, do NOT increment v
                        }

                        /* Shared PE18 containment predicate (see pe18_seed_in_container
                         * above): CONTAINED -> the seed is "around" p, stop scanning
                         * (break); NOT -> p does not contain s, count it (v++) and
                         * keep scanning. Byte-identical to the prior inline body. */
                        if (pe18_seed_in_container(s, p, l_query, opt, &mg_memo) == PE18_CONTAINED)
                            break;
                        v++;
                    }
                }

                // the seed is (almost) contained in an existing alignment;
                // further testing is needed to confirm it is not leading
                // to a different aln
                if (v < lim[l])
                {
                    for (v = k + 1; v < c->n; ++v)
                    {
                        const mem_seed_t *t;
                        if (srt2[v] == UINT_MAX) continue;
                        t = &c->seeds[srt2[v]];
                        // only check overlapping if t is long enough;
                        // TODO: more efficient by early stopping
                        if (t->len < s->len * .95) continue;
                        if (s->qbeg <= t->qbeg && s->qbeg + s->len - t->qbeg >= s->len>>2 &&
                            t->qbeg - s->qbeg != t->rbeg - s->rbeg) break;
                        if (t->qbeg <= s->qbeg && t->qbeg + t->len - s->qbeg >= s->len>>2 &&
                            s->qbeg - t->qbeg != s->rbeg - t->rbeg) break;
                    }
                    if (v == c->n) {                  // no overlapping seeds; then skip extension
                        mem_alnreg_t *ar = &(av_v[l].a[s->aln]);
                        if (staged && ar->qb == H0_) chain_stat(CHS_STAGED_PURGED);
                        ar->qb = ar->qe = -1;         // purge the alingment
                        srt2[k] = UINT_MAX;
                        continue;
                    }
                }
                /* Two-wave invariant (belt-and-suspenders): a seed Pass 3 KEEPS
                 * (lim++) must have a live, extended alnreg. A deferred seed is
                 * either purged in the second wave (slot == -1, and Pass 3 would
                 * purge it here too) or extended there; a slot still at H0_ here
                 * would mean a deferred seed was neither purged nor extended -- a
                 * two-wave bug. Fires under -DNDEBUG too (xassert). */
                if (two_wave) {
                    const mem_alnreg_t *_kar = &av_v[l].a[s->aln];
                    xassert(!(_kar->qb == H0_ || _kar->qe == H0_),
                            "two-wave: Pass 3 kept a seed whose alnreg was never resolved");
                }
                /* Staged extension: Pass 3 keeps this seed, so it needs the
                 * seed's alnreg. Pause the read if it was deferred. */
                if (staged && xlast[l] >= 0 && av_v[l].a[s->aln].qb == H0_)
                    return s->aln;
                /* A seed still held back paused the read just above, so one Pass 3 keeps
                 * on resuming must have been extended. Fires under -DNDEBUG. */
                if (resume > 0)
                    xassert(!staged || av_v[l].a[s->aln].qb != H0_,
                            "staged extension: resumed Pass 3 kept a seed that was never extended");
                bool entered_fallback = false;
                if (!p3_fallback) {
                    const mem_alnreg_t *_kr = &av_v[l].a[s->aln];
                    if (p3_dead(_kr)) {
                        p3_fallback = entered_fallback = true;
                        chain_stat(CHS_P3_FALLBACK_READS);
                    }
                    else p3_kept.insert(_kr, s->aln);
                }
                lim[l]++;
                /* The fallback scan can read slots past this one: have the
                 * deferred ones among them extended first. */
                if (entered_fallback && staged && xlast[l] > s->aln) {
                    chain_stat(CHS_STAGED_FULL_READS);
                    return ~(s->aln + 1);
                }
            }
        }
        return -1;
    };

    /* (read, slot to resume at, whole rest of the read) of the reads Pass 3
     * paused on */
    struct XPause { int32_t l, at; bool full; };
    /* p3_read's pause result -> (read, slot to resume at, whole rest of the read) */
    auto p3_pause = [](int l, int at) -> XPause {
        return at >= 0 ? XPause{l, at, false} : XPause{l, ~at, true};
    };
    static thread_local std::vector<XPause> xpaused_tl, xnext_tl;
    std::vector<XPause> &xpaused = xpaused_tl;
    std::vector<XPause> &xnext = xnext_tl;
    xpaused.clear();
    for (int l=0; l<nseq; l++)
    {
        /* The enqueue's chain-list look-ahead, one read nearer: the chain lists
         * two reads on and their first seeds one on. */
        ext_prefetch_chain_lists_ahead(chain_ar, l, nseq, 2);
        const int at = p3_read(l, 0);
        if (at != -1) xpaused.push_back(p3_pause(l, at));
    }

    /* Staged extension, second batches (see ext_staged_mode). In each wave but
     * the last, a read paused on a seed it keeps has only that seed extended; a
     * read paused for the fallback scan, and every read in the last wave, has
     * every deferred seed it still holds extended, as does a read no longer than
     * ext_wide_minlen in every wave (from the pause slot on; the
     * ones below it are purged). Then Pass 3 resumes each read, which can pause
     * it again before the last wave. A seed is staged against its chain's
     * window and the read's extension query re-derived as Pass 1 derived them
     * (the same inputs, so the same bytes), and scored into its own slot, so
     * its alnreg is the one the main batch would have produced. */
    const int n_waves = ext_waves() > 0 ? ext_waves() : 1;
    for (int wave = 1; !xpaused.empty(); wave++) {
        const bool last = wave >= n_waves;
        reset_staging();
        for (const XPause &pz : xpaused) {
            const int l = pz.l, from = pz.at;
            const int l_query = seq_[l].l_seq;
            /* Short reads (<= BWA3_EXT_WIDE_MINLEN) finish in one wave: on 150 bp
             * WGS the later waves save fewer jobs than their extra batches cost. */
            const bool all = last || pz.full || l_query <= ext_wide_minlen;
            mem_chain_v *chn = &chain_ar[l];
            mem_alnreg_v *av = &av_v[l];
            const uint32_t *srt2 = srtgg + lim_g[l];
            const uint8_t *query = NULL;
            bool done = false;
            for (int j = 0; j < chn->n && !done; srt2 += chn->a[j].n, j++) {
                mem_chain_t *c = &chn->a[j];
                uint8_t *rseq = 0;
                int chain_band = 0;
                bool have_window = false;
                for (int k = c->n - 1; k >= 0; k--) {
                    if (srt2[k] == UINT_MAX) continue;
                    const mem_seed_t *ds = &c->seeds[srt2[k]];
                    mem_alnreg_t *da = &av->a[ds->aln];
                    if (ds->aln < from || da->qb != H0_) continue;
                    if (!all && ds->aln != from) continue;
                    if (!have_window) {
                        int chain_max_n_hits = 1;
                        chain_band = derive_chain_window(c, l_query, rseq, chain_max_n_hits);
                        if (query == NULL) query = extension_query(l, l_query);
                        have_window = true;
                    }
                    const int meth_seed_sc = seed_ext_score(ds, da, rseq, query, l_query);
                    stage_seed_extension(ds, da, c, av, query, rseq, rmax,
                                         chain_band, meth_seed_sc, l_query,
                                         opt, fp_o_min, fp_e_min, fp_x_threshold,
                                         sctx);
                    chain_stat(CHS_STAGED_LATE);
                    if (!all) { done = true; break; }
                }
            }
            /* A paused-on seed is a deferred one, so a partial wave stages it. */
            xassert(all || done, "staged extension: the seed a read paused on was not deferred");
            if (all) xlast[l] = -1;   /* nothing deferred is left in this read */
        }
        if (numPairsLeft > 0 || numPairsRight > 0) {
            run_extension_batch();
            chain_stat(CHS_STAGED_BATCHES);
        }
        xnext.clear();
        for (const XPause &pz : xpaused) {
            const int at = p3_read(pz.l, pz.at);
            xassert(!last || at == -1,
                    "staged extension: Pass 3 paused on a read with nothing deferred left");
            if (at != -1) xnext.push_back(p3_pause(pz.l, at));
        }
        xpaused.swap(xnext);
    }
    /* srtgg stays with the thread (t_srtgg). */
    free(srt);
    free(meth_qbuf);  /* D3 (--meth, PR-4): original-read 2-bit scratch; NULL outside --meth */
}
