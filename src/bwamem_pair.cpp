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

#include <iostream>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <cmath>           /* std::isfinite: mem_pair's pair-score conversion */
#include "kstring.h"
#include "bwamem.h"
#include "pair_penalty.h"
#include "log_int.h"
#include "bam_writer.h"
#include "alt_lift.h"
#include "kvec.h"
#include "utils.h"
#include "ksw.h"
#include "bandedSWA.h"
#include "kswv.h"
#include "matesw_u8.h"
#include "simd_dispatch.h"
#include "rescue_prune.h"
#include "rescue_band.h"
#include "seq_reverse.h"
#include "rescue_env.h"
#include "rescue_rb_index.h"
#include "rescue_window.h"   /* rescue window bounds and the --max-rescue-window cap */
#include "meth_xm.h"   /* meth_chem_t: exact rescue pruning under --meth is EM-seq only */
#include "meth_model.h" /* --meth-context cpg: the 7-code rescue matrices and window labelling */
#include <chrono>

#ifdef USE_MALLOC_WRAPPERS
#  include "malloc_wrap.h"
#endif

/* ---- k-mer-anchored banded mate rescue (opt->rescue_kmer) --------------------
 * Mate rescue Smith-Watermans a read against a ~kilobase reference window chosen
 * by insert size (mem_matesw_batch_pre/post). With --rescue-kmer set, find the
 * read's dominant k-mer exact-match diagonal within that window and band the SW
 * to that diagonal +/- rescue_band, falling back to the full window when no
 * anchor gathers enough votes. Opt-in and NOT byte-identical: the narrowed
 * window yields a different suboptimal score (csub -> MAPQ), so it is off by
 * default and enabled by --fast. The kswv kernel is unchanged -- narrowing just
 * hands it a shorter reference window. (Exact rescue pruning, below, also
 * narrows windows and is on by default where it runs, but only to a hull proven
 * to reproduce every consumed field, so it is byte-identical.) */
#include <vector>
#include <atomic>
#include <cerrno>
#include <climits>
#include <cstdint>
#include <algorithm>

/* BWA_MEM3_DEBUG_RESCUE_STATS: count how the anchor gate actually resolved.
 * Wall time alone cannot distinguish "narrowing helped" from "narrowing almost
 * never fired", and the vote floor and uniqueness guard can silently drive the
 * narrowing rate to zero while the scan still costs its O(M + l_ms) pass. These
 * rates are the metric that explains a wall delta, so they are instrumented
 * rather than inferred. Off in normal builds (the counters do not exist), and
 * named per the BWA_MEM3_DEBUG_* convention the ci.yml -D list is linted
 * against. */
#ifdef BWA_MEM3_DEBUG_RESCUE_STATS
#  include <atomic>
std::atomic<uint64_t> g_rescue_stat_scans{0};      /* anchor scans that ran the vote */
std::atomic<uint64_t> g_rescue_stat_narrowed{0};   /* ... that banded the SW         */
std::atomic<uint64_t> g_rescue_stat_skipped{0};    /* ... that dropped the SW        */
#endif

/* Grow this tid's three pair arrays (seqPairArrayAux, seqPairArrayLeft128, seqPairArrayRight128,
 * which share mem_cache::wsize) to new_wsize pairs plus the MAX_LINE_LEN pad. They move, so a
 * caller reloads every pointer it holds into them. */
void matesw_pair_arrays_grow(mem_cache *mmc, int32_t tid, int64_t new_wsize)
{
    if (bwa_verbose >= 4) fprintf(stderr, "[0000][%0.4d] Re-allocating seqPairs in %s\n", tid, __func__);
    mmc->wsize[tid] = new_wsize;
    const size_t bytes = (size_t)(new_wsize + MAX_LINE_LEN) * sizeof(SeqPair);
    // realloc into a temp + xassert: a failed grow must not leak
    // the old block and leave a NULL slot that later writes deref.
    SeqPair *tmp_aux = (SeqPair *) realloc(mmc->seqPairArrayAux[tid], bytes);
    xassert(tmp_aux != NULL, "out of memory: seqPairArrayAux");
    mmc->seqPairArrayAux[tid] = tmp_aux;
    SeqPair *tmp_left = (SeqPair *) realloc(mmc->seqPairArrayLeft128[tid], bytes);
    xassert(tmp_left != NULL, "out of memory: seqPairArrayLeft128");
    mmc->seqPairArrayLeft128[tid] = tmp_left;
    SeqPair *tmp_right = (SeqPair *) realloc(mmc->seqPairArrayRight128[tid], bytes);
    xassert(tmp_right != NULL, "out of memory: seqPairArrayRight128");
    mmc->seqPairArrayRight128[tid] = tmp_right;
}

namespace {

/* Result of one anchor scan. `scanned` is the contract that matters: it is false
 * on the two paths that return BEFORE the diagonal vote runs (window or read
 * shorter than k; no k-mer indexed at all), and on those paths best_v and
 * n_kmer are meaningless and MUST NOT be consumed. In particular the skip gate
 * keys on `scanned && best_v < ...`, never on `!narrowed` -- the edge-clamp
 * decline below scans successfully and can carry a strong best_v, so treating
 * "did not narrow" as "no anchor" would skip exactly the windows where the read
 * hangs off the window edge. */
struct matesw_anchor_t {
    int  best_v;     /* votes on the winning diagonal (valid iff scanned)       */
    int  n_kmer;     /* distinct query k-mers indexed (valid iff scanned)       */
    int  ob, oe;     /* narrowed window sub-range (valid iff narrowed)          */
    bool narrowed;   /* band the rescue SW to [ob,oe)                           */
    bool scanned;    /* the diagonal vote ran; the counts above are meaningful  */
};

/* Storage model: the index keeps only the NEWEST query position per k-mer code,
 * so each window k-mer casts exactly one vote.
 * The alternative -- chaining every query position, so a code occurring m times
 * in the read and n times in the window casts m*n votes -- never misses a vote
 * on the true diagonal, but costs a chain walk whose length grows as
 * read_length / alphabet^k and is what makes small k expensive.
 *
 * Measured on a 644k-pair bisulfite set: single-position storage narrows 98.29%
 * of scans versus 98.84% for chaining, at equal-or-better accuracy (recall at
 * MAPQ>=60 was 5 reads higher) and ~1% less wall time. The lost votes are the
 * repeated-k-mer case, where keeping the newest occurrence can retain the wrong
 * one; that costs half a percent of narrowing and buys back the chain walk. */

/* Find the dominant k-mer exact-match diagonal of the (oriented) read within the
 * reference window ref[0..M) and report both the banding decision and the raw
 * vote statistics the caller's skip gate needs. Narrowing requires the winning
 * diagonal to clear MEM_RESCUE_MIN_VOTES; the band is opt->rescue_band either
 * side, and is declined when the clamped span would come out shorter than the
 * query.
 *
 * Only mem_matesw_batch_pre calls this: it runs the scan once per enqueued pair
 * and stores the resulting offset in mmc->rescue_narrow[tid] (keyed by regid)
 * for mem_matesw_batch_post to read back, so _post never re-derives the window.
 * `collapse` reduces the alphabet for the anchor scan only (1 = C->T / OT,
 * 2 = G->A / OB, 0 = none) so exact k-mers survive the bisulfite conversion
 * under --meth; the SW still sees the real bases. */
static matesw_anchor_t matesw_kmer_anchor(const mem_opt_t *opt, const uint8_t *ref, int M,
                                          const uint8_t *ms, int l_ms, int is_rev, int collapse)
{
    matesw_anchor_t res = { 0, 0, 0, 0, false, false };

    /* The CLI rejects K outside [1,MEM_RESCUE_KMER_MAX]; clamp defensively so a
     * caller that sets opt->rescue_kmer directly cannot overflow the uint32 code. */
    int k = opt->rescue_kmer;
    if (k < 1) k = 1;
    if (k > MEM_RESCUE_KMER_MAX) k = MEM_RESCUE_KMER_MAX;
    /* Returns before the indexing loop below, so no slot was claimed and the
     * touched-slot reset is vacuous. See the reset-invariant note there. */
    if (M < k || l_ms < k) return res;

    auto col = [collapse](uint8_t b) -> uint8_t {
        if (b > 3) return b;
        if (collapse == 1 && b == 1) return 3;   /* C -> T */
        if (collapse == 2 && b == 2) return 0;   /* G -> A */
        return b;
    };

    /* oriented (RC for is_rev), collapsed query bases */
    static thread_local std::vector<uint8_t> q;
    if ((int)q.size() < l_ms) q.resize(l_ms);
    if (is_rev) for (int i = 0; i < l_ms; ++i) { uint8_t c = ms[l_ms-1-i]; q[i] = col((c < 4)? 3-c : 4); }
    else        for (int i = 0; i < l_ms; ++i) q[i] = col(ms[i]);

    /* index the read's k-mers in a fixed open-addressing hash (O(read) build,
     * O(1) lookup); reset only the touched slots each call.
     *
     * HMAX caps occupancy so both probe loops below always terminate on an empty
     * slot: a read offers up to l_ms - k + 1 distinct k-mers, which exceeds the
     * HS slots for a mate of ~1 kb or longer (the K=6 code space is 4096), and a
     * full table would make linear probing spin forever. touched.size() IS the
     * occupancy -- every insert pushes exactly one slot and the reset loop below
     * empties exactly those -- so no separate counter is needed. Stopping early
     * leaves a partial index, which is safe: the vote scan then sees fewer
     * anchors and falls back to the full window if votes stay under threshold. */
    constexpr int HS = 1024, HMASK = HS - 1;
    constexpr int HMAX = HS - (HS >> 2);                   /* stop inserting at 75% load */
    static_assert(HMAX < HS, "the table must retain empty slots or linear probing cannot terminate");
    /* The empty marker must be a value no k-mer code can take. Codes are 2k bits,
     * so at k = 16 every uint32 is a code: the all-T k-mer is 0xFFFFFFFF. With a
     * uint32 table and that as the marker, an all-T query k-mer claimed a slot
     * that still read as empty (so later codes overwrote it, and each repeat
     * pushed the slot onto `touched` again), and an all-T window k-mer "matched"
     * the first empty slot on its probe and voted with that slot's slot_pos,
     * which the reset never clears: a position from an earlier read on the same
     * thread. Storing codes in 64 bits puts the marker outside the code space at
     * every k; for k < 16, and for every code but the all-T one at k = 16, the
     * probes and votes are unchanged. */
    constexpr uint64_t EMPTY = UINT64_MAX;
    static thread_local std::vector<uint64_t> slot_code;   /* EMPTY = empty */
    static thread_local std::vector<int>      slot_pos;     /* newest query pos per code */
    static thread_local std::vector<int>      touched;
    if ((int)slot_code.size() < HS) { slot_code.assign(HS, EMPTY); slot_pos.assign(HS, -1); }
    touched.clear();

    uint32_t mask = (k >= 16) ? 0xffffffffu : ((1u << (2*k)) - 1);
    { uint32_t code = 0; int valid = 0;
      for (int i = 0; i < l_ms; ++i) {
          uint8_t c = q[i];
          if (c > 3) { valid = 0; code = 0; continue; }
          code = ((code << 2) | c) & mask;
          if (++valid >= k) {
              int pos = i - k + 1;
              uint32_t h = (code * 2654435761u) >> (32 - 10);   /* HS = 1<<10 */
              while (slot_code[h] != EMPTY && slot_code[h] != code) h = (h + 1) & HMASK;
              if (slot_code[h] == EMPTY) {
                  if ((int)touched.size() >= HMAX) break;   /* table full enough: stop indexing */
                  slot_code[h] = code; touched.push_back((int)h);
              }
              /* Keep only the NEWEST occurrence of this code, so each window
               * k-mer casts exactly one vote. See the storage-model note above
               * the function. */
              slot_pos[h] = pos;
          }
      } }
    /* Nothing was inserted, so the reset below would be a no-op: returning here
     * cannot leave a stale slot behind. Every path that DID insert falls through
     * to the single reset + return at the bottom -- see the invariant there. */
    if (touched.empty()) return res;

    /* vote diagonals d = (ref k-mer start) - (read k-mer start), index by d+l_ms */
    int span = M + l_ms + 1;
    static thread_local std::vector<int> dv;
    if ((int)dv.size() < span) dv.resize(span);
    std::fill(dv.begin(), dv.begin() + span, 0);
    int best_d = 0, best_v = 0;
    { uint32_t code = 0; int valid = 0;
      for (int o = 0; o < M; ++o) {
          uint8_t c = col(ref[o]);
          if (c > 3) { valid = 0; code = 0; continue; }
          code = ((code << 2) | c) & mask;
          if (++valid >= k) {
              int opos = o - k + 1;
              uint32_t h = (code * 2654435761u) >> (32 - 10);
              while (slot_code[h] != EMPTY && slot_code[h] != code) h = (h + 1) & HMASK;
              if (slot_code[h] == code) {
                  int p = slot_pos[h];
                  int idx = (opos - p) + l_ms;
                  if (idx >= 0 && idx < span) {
                      int v = ++dv[idx];
                      if (v > best_v) { best_v = v; best_d = opos - p; }
                  }
              }
          }
      } }
    /* RESET INVARIANT: every path that claimed a slot must reach this line. The
     * table is static thread_local and initialized exactly once, so a return
     * placed above it leaves stale slot_code/slot_pos entries; the next call's
     * probe would then find a live-looking slot pointing at the PREVIOUS read's
     * position, casting votes on a garbage diagonal. That corruption does not
     * crash and is invisible to the byte-identity gate, because --rescue-kmer
     * output is not covered by it. Keep the single exit below: do not add an
     * early return past this point. */
    for (int h : touched) slot_code[h] = EMPTY;

    res.scanned = true;
    res.best_v  = best_v;
    res.n_kmer  = (int)touched.size();

    if (best_v >= MEM_RESCUE_MIN_VOTES) {
        int W = opt->rescue_band > 0 ? opt->rescue_band : MEM_RESCUE_BAND_DEFAULT;
        int lo_off = best_d - W;         /* read-0 maps to window offset best_d */
        int hi_off = best_d + l_ms + W;
        if (lo_off < 0) lo_off = 0;
        if (hi_off > M) hi_off = M;
        /* An anchor diagonal near a window edge clamps to a span that can be far
         * shorter than the query (down to ~k + W when the read hangs off the left
         * edge). Such a window cannot host a full-length rescue alignment, so the
         * SW would return a truncated, low score that the caller's
         * `score >= min_seed_len` gate is liable to reject -- a rescue the full
         * window might have kept. Keep the full window in that case. Note this
         * declines NARROWING only: the scan succeeded, so res.scanned stays true
         * and the caller's skip gate still sees a valid best_v. */
        if (hi_off - lo_off >= l_ms) {
            res.ob = lo_off; res.oe = hi_off; res.narrowed = true;
        }
    }
    return res;
}

/* --rescue-skip: should this orientation's rescue SW be dropped entirely rather
 * than run against the full window? Only when the scan actually ran and the best
 * diagonal clears neither the absolute floor nor a fraction of the distinct
 * query k-mers the anchor index holds (n_kmer = touched.size(), the read's full
 * distinct count until indexing stops at HMAX = 768 codes). The fractional term
 * binds only for n_kmer below ~30 -- reads under ~36 bp at k=6 -- and is inert
 * at 150 bp.
 *
 * The floor is an absolute vote count while the vote budget is not: a read offers
 * l_ms - k + 1 k-mers, so ~145 at 150 bp and ~70 at 75 bp, and the same 10 votes
 * is twice as harsh a test on the shorter read. Measured skip rates track read
 * length accordingly -- 14% at 150 bp, 42% at 125 bp, 79% at 75 bp -- so the rate
 * this gate produces has to be measured per read length rather than assumed. */
static bool matesw_anchor_declines_rescue(const mem_opt_t *opt, const matesw_anchor_t &anc)
{
    if (!opt->rescue_skip || !anc.scanned) return false;
    return anc.best_v < MEM_RESCUE_SKIP_MIN_VOTES
        && (double)anc.best_v < (double)anc.n_kmer * MEM_RESCUE_SKIP_FRAC;
}

/* gar[gcnt+r] sentinel for --rescue-skip: "the anchor gate declined this
 * orientation; no rescue SW runs for it". A DISTINCT value from -1 is required:
 * -1 already means "re-run this orientation through the scalar ksw_align2" in
 * mem_matesw_batch_post, so reusing it would run the full UNBANDED scalar SW --
 * the exact opposite of skipping, and slower than doing nothing. */
static const int32_t MATESW_GAR_DECLINED = -2;

/* gar[gcnt+r] sentinel for exact rescue pruning: the filter PROVED this orientation's SW would
 * score below min_seed_len, so it is not enqueued. Unlike MATESW_GAR_DECLINED this must behave
 * exactly like a real failing rescue: mem_matesw_batch_post substitutes a zero-score result and
 * takes the normal gate-fails path (++n and the per-orientation dedup), keeping output identical. */
static const int32_t MATESW_GAR_PROVEN_FAIL = -3;

/* mem_matesw_batch_pre stores the narrowing offset per enqueued pair (keyed by
 * regid, stable under the batch's sort_classify / length-sort reorder), and the length of
 * the window its SW runs on, in mmc->rescue_narrow[tid], so mem_matesw_batch_post reads
 * them back instead of re-running the anchor scan. Returns the slot for regid, growing the
 * buffer. */
static mem_cache::rescue_narrow_t *matesw_narrow_slot(mem_cache *mmc, int32_t tid, int64_t regid)
{
    if (regid >= mmc->rescue_narrow_cap[tid]) {
        const int64_t cap = regid + 1024;
        mem_cache::rescue_narrow_t *grown = (mem_cache::rescue_narrow_t *) realloc(
            mmc->rescue_narrow[tid], (size_t)cap * sizeof(mem_cache::rescue_narrow_t));
        xassert(grown != NULL, "out of memory: rescue_narrow");
        mmc->rescue_narrow[tid] = grown;
        mmc->rescue_narrow_cap[tid] = cap;
    }
    return &mmc->rescue_narrow[tid][regid];
}

/* mem_matesw_batch_pre records each anchor's rescue skip set per tid, keyed by gcnt / 4, so
 * the rescue half (mem_pe_rescue_apply) can hand it back to mem_matesw_batch_post while the mate list is
 * unchanged. Returns the slot for anchor, growing the buffer (as matesw_narrow_slot above). */
static uint8_t *matesw_skip_slot(mem_cache *mmc, int32_t tid, int64_t anchor)
{
    if (anchor >= mmc->rescue_skip_set_cap[tid]) {
        const int64_t cap = anchor + 1024;
        uint8_t *grown = (uint8_t *) realloc(mmc->rescue_skip_set[tid], (size_t)cap);
        xassert(grown != NULL, "out of memory: rescue_skip_set");
        mmc->rescue_skip_set[tid] = grown;
        mmc->rescue_skip_set_cap[tid] = cap;
    }
    return &mmc->rescue_skip_set[tid][anchor];
}

/* The anchor at gcnt owns gar[gcnt .. gcnt + 3] (one slot per orientation), and gar is this tid's
 * seqPairArrayAux read as int32_t. The pcnt check in mem_matesw_batch_pre grows the pair arrays
 * only for the SW jobs it queues, but every anchor takes its four slots, including one that queues
 * no job (skipped, declined or proven to fail). gcnt restarts at each rescue round, and a round
 * spans blocks until it holds enough jobs, so a round of job-less anchors can span a whole
 * multi-block SAM item (or, at a large -m, one block) and need more slots than the arrays hold.
 * Grow the pair arrays until gar holds the anchor's slots, and return gar, which a grow moves. */
static int32_t *matesw_gar_reserve(mem_cache *mmc, int32_t tid, int32_t gcnt)
{
    xassert(gcnt >= 0, "mate-rescue slot count overflowed");
    const int64_t need = (int64_t)gcnt + 4;
    const int64_t per_pair = (int64_t)(sizeof(SeqPair) / sizeof(int32_t));
    const int64_t capacity = (mmc->wsize[tid] + MAX_LINE_LEN) * per_pair;
    if (capacity < need) {
        if (bwa_verbose >= 4)
            fprintf(stderr, "[rescue-gar-grow] tid=%d need=%lld capacity=%lld\n",
                    tid, (long long)need, (long long)capacity);
        matesw_pair_arrays_grow(mmc, tid, (need + per_pair - 1) / per_pair - MAX_LINE_LEN + 1024);
    }
    return (int32_t *) mmc->seqPairArrayAux[tid];
}

/* This tid's banded-rescue batch (mem_cache::rescue_band), created on first use. */
static RescueBandBatch &matesw_band(mem_cache *mmc, int32_t tid)
{
    if (!mmc->rescue_band[tid]) mmc->rescue_band[tid] = rescue_band_batch_new();
    return *mmc->rescue_band[tid];
}

/* Exact rescue pruning (rescue_prune.h). Default ON where it runs (below); BWA3_RESCUE_PRUNE=0
 * disables it (with BWA3_RESCUE_BAND=0, the reference path of the byte-identity A/B).
 * BWA3_RESCUE_PRUNE_MAX_HITS (default: rescue_prune_max_hits below) skips the filter on windows
 * sharing more K-mer hits with the mate than that, where it would cost more than the DP rows it
 * saves; a malformed value is reported and the default used. Read once. */
static bool rescue_prune_enabled()
{
    static const bool on = rescue_env_on("BWA3_RESCUE_PRUNE");
    return on;
}
/* The hit gate: BWA3_RESCUE_PRUNE_MAX_HITS, else rescue_prune_max_hits_default (rescue_prune.h,
 * which the band harness shares). band_parents: this run bands its pruned parents (always without
 * --meth; under --meth where rescue_band_meth_on holds, as for a relation run). band_ok: the band
 * kernels take the run's scoring (rb_scoring::valid; on x86 a gap open plus extend past 127 is
 * refused, so plan() declines every parent and the hull's gate applies). Run-constant (rescue_run). */
static int rescue_prune_max_hits(const mem_opt_t *opt, bool band_parents, bool band_ok)
{
    static const int env = rescue_env_int("BWA3_RESCUE_PRUNE_MAX_HITS", -1);
    if (env >= 0) return env;
    return rescue_prune_max_hits_default(rescue_band_pass0_on() && band_ok, opt->meth_mode && !band_parents);
}
/* The sampled hit count in front of the filter (rescue_prune_simd_probe_over): its threshold in
 * hits for a run whose hit gate is max_hits, 0 for none. BWA3_RESCUE_PRUNE_PROBE is that threshold
 * as a percentage of the hit gate: a job whose sampled estimate of its 5-mer hits exceeds it keeps
 * the full window without being filtered, 0 turns the probe off, and unset it is
 * rescue_prune_probe_pct_default. --meth runs on converted copies only (rescue_run): there the
 * three-letter copies put most jobs over or near the hit gate, where the filter has little left to
 * prove. On x86 the filter's scan of such a job costs about a third of the kswv job it cannot save,
 * so 80 % turns away jobs near the gate too. On aarch64 the NEON filter is cheaper next to its
 * kswv, and a job near the gate is still worth filtering: Graviton 4, -t 16, genomic scoring,
 * filter + kswv thread-s at 80 / 100 / 120 / 150 / 200 % against no probe: EM-seq 68 bp on hg38
 * +8.1 / +0.3 / -0.3 / +1.0 / +2.8 (the probe turns away jobs the filter would prune; above 120 %
 * it samples jobs it then filters), simulated 150 bp on chr21 (99 % of jobs over the gate) -2.8 /
 * -2.8 / -2.7 / -2.3 / -1.7. It only chooses which jobs are filtered, each exact either way. Read
 * once. */
#if defined(__aarch64__)
static const int rescue_prune_probe_pct_default = 120;
#else
static const int rescue_prune_probe_pct_default = 80;
#endif
static int rescue_prune_probe_hits(int max_hits)
{
    static const int pct = [] {
        const int e = rescue_env_int("BWA3_RESCUE_PRUNE_PROBE", -1);
        return e >= 0 ? e : rescue_prune_probe_pct_default;
    }();
    if (pct == 0) return 0;
    const long h = (long)max_hits * pct / 100;
    return (int)std::max(1L, std::min(h, (long)INT_MAX));
}
/* Whether the exact rescue shortcuts are built and enabled at all: they need a SIMD filter (NEON on
 * aarch64, its SSE4.1 / SSSE3 port on the AVX2 and AVX-512 builds; RESCUE_PRUNE_HAVE_SIMD), since
 * the portable scalar filter alone costs more than it saves against the kswv kernels, and
 * BWA3_RESCUE_PRUNE. rescue_prune_runs and rescue_band_runs add the per-run preconditions. */
static bool rescue_prune_on()
{
    return RESCUE_PRUNE_HAVE_SIMD && rescue_prune_enabled();
}
/* BWA3_RESCUE_PRUNE_STATS=1 prints the rescue shortcuts' counters to stderr at exit as one line,
 * "[RESCUE_PRUNE] jobs=.. full=.. b1=.. b2=.. rows_in=.. rows_kept=.. jobs16=.. b1_16=.. b2_16=..
 * kmer_jobs=.. memo_hits=.. reused=.. probe_full=.. <stage times> dedup_run=.. dedup_skip=.. dedup_run_regs=..
 * dedup_skip_regs=.. dedup_settled_checks=.. dedup_appended=.. dedup_checks_with_appended=.. dedup_s=..
 * post_rb_builds=.. post_rb_probes=.. post_rb_drops=..". The first fields are the
 * filter's: jobs filtered, and of them how many kept the full window, were proven to fail (b1, not
 * enqueued) or were narrowed to a hull (b2), with the reference rows before and after, the calls the
 * SIMD filter answered from its repeat memo, and of those the jobs answered from an identical
 * earlier job's result instead of being enqueued (reused, BWA3_RESCUE_REPEAT), and the jobs the
 * sampled hit count kept at the full window before the filter ran (probe_full, counted in jobs and
 * full too; BWA3_RESCUE_PRUNE_PROBE). They are the
 * non-vacuity check for the identity A/B: identical output must come with a nonzero number of
 * pruned rows. jobs16 counts the 16-bit rescue jobs, and b1_16 / b2_16 (included in b1 / b2) the
 * filter's B1 and B2 decisions on them: the same check for the 16-bit kswv kernels. kmer_jobs
 * counts the jobs the SIMD filter decided with K-mers longer than 5 (rescue_prune_kmax; not the
 * scalar filter's decisions), the same check for a scoring that admits them. The dedup_*
 * fields are the post-rescue dedup's (below), which runs on every architecture, so in a run that
 * does not prune (rescue_prune_runs) they, jobs16 and the post_rb_* fields are the line's only
 * nonzero counters. post_rb_* count the sorted mate-rb copies the rescue half (mem_pe_rescue_apply) built
 * once a rescue had changed the list, the skip sets answered from them and the copies discarded
 * after a dedup dropped a region (BWA3_RESCUE_POST_RB_INDEX): the non-vacuity check for that
 * shortcut. */
struct rescue_prune_stats_t {
    std::atomic<uint64_t> jobs{0}, full{0}, b1{0}, b2{0}, rows_in{0}, rows_kept{0}, jobs16{0}, b1_16{0},
        b2_16{0}, kmer_jobs{0}, memo_hits{0}, reused{0}, probe_full{0};
    /* Thread-summed wall time of the rescue stages (ns): filter + band planning in _pre, kswv
     * pass 0 (8-bit + 16-bit), the banded pass 0, kswv pass 1 and the banded pass 1. Only measured
     * when stats are on. */
    std::atomic<uint64_t> ns_filter{0}, ns_k0{0}, ns_band{0}, ns_k1{0}, ns_b1{0};
    /* Mate-rescue dedups (BWA3_RESCUE_DEDUP_SKIP): run (with the records they saw), skipped as
     * provable no-ops, the hits checked against a settled list (mem_rescue_list_insert), how many
     * of those were appended without a dedup, how many of the checked hits (appended or not) met a
     * list already holding appended hits, and the dedups' time. */
    std::atomic<uint64_t> dedup_run{0}, dedup_skip{0}, dedup_run_regs{0}, dedup_skip_regs{0},
        dedup_settled_checks{0}, dedup_appended{0}, dedup_checks_with_appended{0}, ns_dedup{0};
    /* The sorted mate-rb copy the rescue half (mem_pe_rescue_apply) keeps once a rescue has changed the list
     * (BWA3_RESCUE_POST_RB_INDEX): copies built, skip sets answered from one, copies discarded
     * after a dedup dropped a region. */
    std::atomic<uint64_t> post_rb_builds{0}, post_rb_probes{0}, post_rb_drops{0};
    /* Lazy score2: rescued regions inserted with it pending, pairs holding one when emitted (each
     * paid a snapshot of its regions), pairs whose emit read one (redone: paired and emitted
     * twice), score2 values computed, and the time of those computations and reruns.
     * lazy_pairs / lazy_snaps is the share of snapshotted pairs that were redone. */
    std::atomic<uint64_t> lazy_pending{0}, lazy_snaps{0}, lazy_pairs{0}, lazy_s2{0}, ns_lazy{0}, ns_lazy_s2{0},
        ns_lazy_waste{0}, ns_lazy_snap{0}, lazy_s2_scalar{0};
    /* Rescue SWs --max-rescue-window dropped because their window was longer than the cap
     * (rescue_window.h): counted in mem_matesw_batch_post where the job would otherwise have run,
     * after the skip set, the contig check and the min_seed_len length check, so each is one SW
     * the uncapped run would have attempted. */
    std::atomic<uint64_t> window_drops{0};
    bool on = rescue_env_opt_in("BWA3_RESCUE_PRUNE_STATS");
    /* The x86 --meth pruning mode the run resolved (rescue_prune_meth_x86), -1 where none was:
     * aarch64, or a run that never asked. Printed so a test can tell which mode a leg ran. */
    std::atomic<int> meth_x86{-1};
    ~rescue_prune_stats_t() {
        /* The x86 filter's wide-stage mask in effect (BWA3_RESCUE_PRUNE_WIDE after the host
         * drops what it cannot run); -1 without the x86 SIMD filter. */
#if RESCUE_PRUNE_HAVE_SIMD && !defined(__aarch64__)
        const int wide = on ? rescue_prune_x86::x86_wide_mode() : -1;
#else
        const int wide = -1;
#endif
        if (on) fprintf(stderr, "[RESCUE_PRUNE] wide=%d meth_x86=%d jobs=%llu full=%llu b1=%llu b2=%llu rows_in=%llu rows_kept=%llu "
                        "jobs16=%llu b1_16=%llu b2_16=%llu kmer_jobs=%llu memo_hits=%llu reused=%llu probe_full=%llu filter_s=%.3f "
                        "kswv_pass0_s=%.3f band_pass0_s=%.3f kswv_pass1_s=%.3f band_pass1_s=%.3f dedup_run=%llu "
                        "dedup_skip=%llu dedup_run_regs=%llu "
                        "dedup_skip_regs=%llu dedup_settled_checks=%llu dedup_appended=%llu dedup_checks_with_appended=%llu "
                        "dedup_s=%.3f post_rb_builds=%llu post_rb_probes=%llu post_rb_drops=%llu "
                        "lazy_pending=%llu lazy_snaps=%llu lazy_pairs=%llu lazy_score2=%llu lazy_s=%.3f lazy_s2_s=%.3f "
                        "lazy_waste_s=%.3f lazy_snap_s=%.3f lazy_s2_scalar=%llu window_drops=%llu\n",
                        wide, meth_x86.load(), (unsigned long long)jobs, (unsigned long long)full, (unsigned long long)b1,
                        (unsigned long long)b2, (unsigned long long)rows_in, (unsigned long long)rows_kept,
                        (unsigned long long)jobs16, (unsigned long long)b1_16,
                        (unsigned long long)b2_16, (unsigned long long)kmer_jobs, (unsigned long long)memo_hits,
                        (unsigned long long)reused, (unsigned long long)probe_full,
                        ns_filter * 1e-9, ns_k0 * 1e-9, ns_band * 1e-9,
                        ns_k1 * 1e-9, ns_b1 * 1e-9, (unsigned long long)dedup_run,
                        (unsigned long long)dedup_skip, (unsigned long long)dedup_run_regs,
                        (unsigned long long)dedup_skip_regs, (unsigned long long)dedup_settled_checks,
                        (unsigned long long)dedup_appended, (unsigned long long)dedup_checks_with_appended,
                        ns_dedup * 1e-9, (unsigned long long)post_rb_builds,
                        (unsigned long long)post_rb_probes, (unsigned long long)post_rb_drops,
                        (unsigned long long)lazy_pending, (unsigned long long)lazy_snaps,
                        (unsigned long long)lazy_pairs,
                        (unsigned long long)lazy_s2, ns_lazy * 1e-9, ns_lazy_s2 * 1e-9, ns_lazy_waste * 1e-9,
                        ns_lazy_snap * 1e-9, (unsigned long long)lazy_s2_scalar,
                        (unsigned long long)window_drops);
    }
};
static inline uint64_t rescue_now_ns()
{
    return (uint64_t)std::chrono::duration_cast<std::chrono::nanoseconds>(
        std::chrono::steady_clock::now().time_since_epoch()).count();
}
static rescue_prune_stats_t g_rescue_prune_stats;
/* The counters above are the run's totals; the counting sites bump this per-thread copy and its
 * destructor folds it into them when the thread ends. Every worker is joined before exit, and the
 * main thread's thread-local objects are destroyed before the static ones, so the totals are
 * complete when the line prints. Bumping the shared atomics directly from every thread charged
 * the pruning arm of an instrumented A/B seven contended adds per filtered job, against only the
 * dedup counters in an arm that does not prune, so an instrumented run read a pruning win as a
 * regression. What the stats knob still costs is two clock reads per job (rescue_now_ns) and
 * plain adds. */
struct rescue_prune_tstats_t {
    uint64_t jobs = 0, full = 0, b1 = 0, b2 = 0, rows_in = 0, rows_kept = 0, jobs16 = 0, b1_16 = 0,
        b2_16 = 0, kmer_jobs = 0, memo_hits = 0, reused = 0, probe_full = 0;
    uint64_t ns_filter = 0, ns_k0 = 0, ns_band = 0, ns_k1 = 0, ns_b1 = 0;
    uint64_t dedup_run = 0, dedup_skip = 0, dedup_run_regs = 0, dedup_skip_regs = 0, dedup_settled_checks = 0,
        dedup_appended = 0, dedup_checks_with_appended = 0, ns_dedup = 0;
    uint64_t post_rb_builds = 0, post_rb_probes = 0, post_rb_drops = 0;
    uint64_t lazy_pending = 0, lazy_snaps = 0, lazy_pairs = 0, lazy_s2 = 0, ns_lazy = 0, ns_lazy_s2 = 0,
        ns_lazy_waste = 0, ns_lazy_snap = 0, lazy_s2_scalar = 0;
    uint64_t window_drops = 0;
    ~rescue_prune_tstats_t() {
        rescue_prune_stats_t &g = g_rescue_prune_stats;
        g.jobs += jobs; g.full += full; g.b1 += b1; g.b2 += b2; g.rows_in += rows_in;
        g.rows_kept += rows_kept; g.jobs16 += jobs16; g.b1_16 += b1_16; g.b2_16 += b2_16;
        g.kmer_jobs += kmer_jobs; g.memo_hits += memo_hits; g.reused += reused; g.probe_full += probe_full;
        g.ns_filter += ns_filter; g.ns_k0 += ns_k0; g.ns_band += ns_band; g.ns_k1 += ns_k1; g.ns_b1 += ns_b1;
        g.dedup_run += dedup_run; g.dedup_skip += dedup_skip; g.dedup_run_regs += dedup_run_regs;
        g.dedup_skip_regs += dedup_skip_regs; g.dedup_settled_checks += dedup_settled_checks;
        g.dedup_appended += dedup_appended; g.dedup_checks_with_appended += dedup_checks_with_appended;
        g.ns_dedup += ns_dedup;
        g.post_rb_builds += post_rb_builds; g.post_rb_probes += post_rb_probes;
        g.post_rb_drops += post_rb_drops;
        g.lazy_pending += lazy_pending; g.lazy_snaps += lazy_snaps; g.lazy_pairs += lazy_pairs;
        g.lazy_s2 += lazy_s2; g.ns_lazy += ns_lazy; g.ns_lazy_s2 += ns_lazy_s2;
        g.ns_lazy_waste += ns_lazy_waste; g.ns_lazy_snap += ns_lazy_snap; g.lazy_s2_scalar += lazy_s2_scalar;
        g.window_drops += window_drops;
    }
};
static thread_local rescue_prune_tstats_t t_rescue_prune_stats;
/* Skip a mate-rescue dedup that is provably a no-op (see mem_matesw_batch_post). Default ON;
 * BWA3_RESCUE_DEDUP_SKIP=0 runs every dedup, which is how the byte-identity A/B is run. */
static bool rescue_dedup_skip_enabled()
{
    static const bool on = rescue_env_on("BWA3_RESCUE_DEDUP_SKIP");
    return on;
}
/* Reuse a mate-rescue skip set instead of scanning the mate list: the set mem_matesw_batch_pre
 * recorded, in mem_matesw_batch_post while the list is unchanged, and four binary searches over a
 * sorted copy of a list many anchors rescue into, in mem_sam_pe_batch_pre. Default ON;
 * BWA3_RESCUE_SKIP_REUSE=0 scans the list for every anchor in both steps, which is how the
 * byte-identity A/B is run. */
static bool rescue_skip_reuse_enabled()
{
    static const bool on = rescue_env_on("BWA3_RESCUE_SKIP_REUSE");
    return on;
}
/* Answer the mate-rescue skip sets in mem_matesw_batch_post, once the mate list has changed, from
 * a sorted copy of its rb values kept across the calls (rescue_rb_index.h, see
 * mem_pe_rescue_apply). Default ON; BWA3_RESCUE_POST_RB_INDEX=0 scans the list for every
 * such anchor, which is how the byte-identity A/B is run. */
static bool post_rb_index_enabled()
{
    static const bool on = rescue_env_on("BWA3_RESCUE_POST_RB_INDEX");
    return on;
}

/* Answer mem_rescue_list_insert's settled-list overlap check from an index of the list sorted by
 * re, from the second check on a list of at least RESCUE_REG_INDEX_MIN_REGS regions; shorter lists
 * keep scanning (the index costs a pass and a sort to build). Default ON;
 * BWA3_RESCUE_REG_INDEX=0 always scans. */
#define RESCUE_REG_INDEX_MIN_REGS 32
static bool rescue_reg_index_enabled()
{
    static const bool on = rescue_env_on("BWA3_RESCUE_REG_INDEX");
    return on;
}
/* Answer a rescue job that repeats one of the last filtered jobs byte for byte from that job's
 * result instead of enqueueing it (see mem_matesw_batch_pre). Default ON; BWA3_RESCUE_REPEAT=0
 * enqueues every job, which is how the byte-identity A/B is run. */
static bool rescue_repeat_enabled()
{
    static const bool on = rescue_env_on("BWA3_RESCUE_REPEAT");
    return on;
}

#if !defined(__aarch64__)
/* x86 --meth: score a rescue group (OT / OB) in which _pre narrowed no window in enqueue order
 * instead of length-sorting it (mem_sam_pe_batch). Default ON; BWA3_RESCUE_METH_SORT_SKIP=0
 * sorts every group, as aarch64 does, in a run that sorts at all (rescue_run's record_narrow:
 * pruning or --rescue-kmer). Order only: each result is keyed by regid. */
static bool rescue_meth_sort_skip_enabled()
{
    static const bool on = rescue_env_on("BWA3_RESCUE_METH_SORT_SKIP");
    return on;
}
#endif

/* The largest filter K for this run (rescue_prune_params::from takes the largest valid K up to
 * this): BWA3_RESCUE_PRUNE_KMAX (clamped to [5, rescue_prune_scratch_kmax]), else 8 wherever a SIMD
 * filter runs (RESCUE_PRUNE_HAVE_SIMD; a build without one does not prune, so its 5 is moot). A
 * scoring whose mismatch and gap costs admit K > 5 (-B 5 or more with the default gap costs,
 * -x intractg) prunes with longer K-mers: 4x fewer random hits per step, so fewer rows kept.
 * Wall, K = 5 -> up to 8, -t 16, wgs-5M / wes-5M (5 M read pairs each), interleaved reps:
 * Graviton 4 (NEON, 3 reps): -B 6 -9.2 / -3.1 %, -B 8 -10.1 / -1.5 %, -x intractg -13.4 / -3.3 %;
 * Zen 3 (AVX2 tier, 5 reps): -B 6 -4.2 / -0.2 %, -B 8 -3.5 / -1.7 %, -x intractg -5.3 / -2.0 %;
 * Zen 5 (AVX-512BW tier, 5 reps, with the early B1 and the chained 5-mer prefilter), whose cheaper
 * kswv leaves less to prune: -B 6 -0.8 / -1.3 %, -B 8 -0.1 / -1.2 %, -x intractg -0.7 / -1.6 %.
 * --meth takes the same cap, on converted copies and under the relation alike (the lemma for both in
 * rescue_prune.h); its genomic and neutral defaults admit K = 5 only and collapsed scoring
 * (-B 2) none, so --meth -B 5 and up is where it differs. Graviton 4 (NEON), K = 5 -> up to 8, -t 16,
 * 10 interleaved reps, wall: EM-seq 5 M pairs genomic -B 6 -18.6 %, collapsed -B 6 -18.6 %; TAPS
 * 1 M pairs neutral -B 6 -12.4 %, genomic -B 6 -12.8 %; at the --meth defaults flat (K = 5 either way).
 * The default scoring admits K = 5 alone, so it is unchanged. */
static int rescue_prune_kmax()
{
    static const int dflt = RESCUE_PRUNE_HAVE_SIMD ? rescue_prune_scratch_kmax : 5;
    static const int env = rescue_env_int("BWA3_RESCUE_PRUNE_KMAX", -1);
    static const int k = env >= 0 ? std::max(5, std::min(env, rescue_prune_scratch_kmax)) : dflt;
    return k;
}

/* The pruning parameters for this run's scoring and threshold (min_seed_len * a), at K up to
 * rescue_prune_kmax. rescue_prune_params::from checks the lemma's validity conditions, including
 * minsc > (K - 1) a. */
static rescue_prune_params rescue_prune_params_for(const mem_opt_t *opt)
{
    return rescue_prune_params::from(opt->a, opt->b, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins,
                                     opt->min_seed_len * opt->a, 5, rescue_prune_kmax());
}

/* The run's scoring as the band kernels take it (rescue_band.h; from() copies the costs whether or
 * not the lemma admits them). */
static rb_scoring rescue_band_scoring_for(const mem_opt_t *opt)
{
    return rb_scoring::from(rescue_prune_params_for(opt));
}

/* Whether banded pass 1 can run in this run's symmetric-scoring batch: the shortcuts are on
 * (rescue_prune_on), the rescue is non-meth (this batch's kswv and band scoring are the symmetric
 * ones; --meth bands per OT/OB group in mem_sam_pe_batch, rescue_band_meth_on) and the band
 * kernels take the scoring
 * (rb_scoring::valid; the pass-1 band bound of rescue_band.h holds for every such scoring, whether
 * or not the pruning lemma does, so -B 3 or -O 6,2 -E 1 band pass 1 too). */
static bool rescue_band_runs(const mem_opt_t *opt)
{
    return rescue_prune_on() && !opt->meth_mode && rescue_band_scoring_for(opt).valid();
}

/* Whether --meth filters under the relation-expanded filter (rescue_prune_params::set_meth_rel)
 * instead of converted copies: TAPS by default (BWA3_RESCUE_PRUNE_REL: 1 TAPS, 0 never, 2 or more
 * every run the relation fits). The relation is exact only for a matrix that frees the single
 * conversion cell, which the genomic and neutral scorings do and collapsed does not (it frees the
 * mirror cell too, which only converted copies relate); that is checked on the run's two matrices
 * themselves (rescue_meth_rel_matrix_ok), not inferred from --meth-scoring. */
static bool rescue_meth_rel(const mem_opt_t *opt)
{
    static const int mode = rescue_env_int("BWA3_RESCUE_PRUNE_REL", 1);
    if (!opt->meth_mode || mode == 0 || (mode == 1 && opt->meth_chem != METH_CHEM_TAPS)) return false;
    /* --meth-context cpg frees the conversion only at a CpG, which the
     * relation (a 5-code matrix property) does not model. */
    if (meth_cpg_on(opt)) return false;
    return rescue_meth_rel_matrix_ok(opt->mat_ot, 1, opt->a, opt->b)
           && rescue_meth_rel_matrix_ok(opt->mat_ob, 0, opt->a, opt->b);
}

/* x86 --meth pruning (BWA3_RESCUE_PRUNE_METH_X86): 0 keeps x86 --meth on the unpruned rescue path;
 * 1 lets a run on converted copies (EM-seq) prune where the filter fits (rescue_prune_cost_ok); 2
 * lets a run filtering under the relation (TAPS, or any run at BWA3_RESCUE_PRUNE_REL=2) prune too.
 * Unset, the host default (rescue_prune_meth_x86_default): 1, except 0 on AMD Zen 5 when kswv runs
 * at the AVX-512BW tier, where the filter costs more than the 64-lane kswv it saves (figures in the
 * rescue_prune_cost_ok comment). The relation loses on every host measured, which is why the
 * default leaves it out. It couples more than the filter: with pruning on, an EM-seq run on
 * converted copies keeps its pass-1 banding (rescue_band_meth_on: x86's default; at
 * BWA3_RESCUE_BAND_METH=1 it stops banding), a relation run bands its pruned parents at pass 0
 * (band_parents), the OT / OB groups that hold a narrowed window are length-sorted (meth_sort) and
 * the hit gate is the unbanded one where parents are not banded (rescue_prune_max_hits). Every one
 * of those chooses between exact paths. A value above 2 is reported and the host default used.
 * Read once; aarch64 does not read it (or build it). */
#if !defined(__aarch64__)
static int rescue_prune_meth_x86()
{
    static const int mode = [] {
        int v = rescue_env_int("BWA3_RESCUE_PRUNE_METH_X86", -1);
        if (v > 2) {
            fprintf(stderr, "WARNING: BWA3_RESCUE_PRUNE_METH_X86=%d is not 0, 1 or 2; using the host default.\n", v);
            v = -1;
        }
        if (v < 0) {
            bwamem3_simd_init();
            int is_amd = 0;
            uint32_t family = 0, model = 0;
            bwa3_host_cpu_identity(&is_amd, &family, &model);
            v = rescue_prune_meth_x86_default(bwamem3_simd_tier() == BWAMEM3_TIER_AVX512BW,
                                              bwa3_cpu_is_amd_zen5(is_amd, family, model) != 0);
        }
        g_rescue_prune_stats.meth_x86.store(v);
        return v;
    }();
    return mode;
}
#endif

/* Whether pruning can narrow any rescue window in this run, under p = rescue_prune_params_for(opt)
 * (the per-job caller passes the p it computed): the shortcuts are on (rescue_prune_on),
 * a scoring the lemma holds for (rescue_prune_params::valid; under --meth the collapsed
 * scoring is refused there), and the cost gate (rescue_prune_cost_ok in rescue_prune.h: --meth
 * with EM-seq chemistry or under the relation (rescue_meth_rel), on x86 only where the SIMD filter
 * runs and BWA3_RESCUE_PRUNE_METH_X86 admits the run (1 converted copies, 2 the relation too); without --meth on aarch64 always, and on x86 only
 * where the SIMD filter runs and not at the AVX-512BW tier from seed length 25, -k 25 and up at
 * any -A). Keys the length sort
 * (both the non-meth and the per-OT/OB meth batch) and the narrow-offset record / read (each OR'd
 * with --rescue-kmer, which narrows on its own), so a run that cannot prune runs the pre-pruning
 * rescue path, apart from banded pass 1 where rescue_band_runs allows it. */
static bool rescue_prune_runs(const mem_opt_t *opt, const rescue_prune_params &p)
{
    /* The kswv tier, read once; bwamem3_simd_init is idempotent and fixes it, as in rb_cost_pct. */
    static const bool avx512 = [] {
        bwamem3_simd_init();
        return bwamem3_simd_tier() == BWAMEM3_TIER_AVX512BW;
    }();
    /* --meth-context cpg never prunes: the filter's bounds model 5-code matrices, and its
     * repeat reuse compares the unlabelled window with a staged, CpG-labelled one. (The cost
     * gate refuses every cpg run anyway: cpg excludes EM-seq and the relation.) */
    if (meth_cpg_on(opt)) return false;
#if defined(__aarch64__)
    const bool meth_x86 = false;
#else
    /* x86's --meth switch: 1 admits a run on converted copies, 2 one under the relation too. */
    const bool meth_x86 = opt->meth_mode && rescue_prune_meth_x86() >= (rescue_meth_rel(opt) ? 2 : 1);
#endif
    return rescue_prune_on() && p.valid
        && rescue_prune_cost_ok(p, opt->meth_mode != 0,
                                opt->meth_chem == METH_CHEM_EMSEQ || rescue_meth_rel(opt), avx512, meth_x86);
}

/* --meth banding (the group's matrix) where --meth pruning is off or filters under the relation
 * (TAPS): there the band pays in both passes. On top of converted-copy pruning (EM-seq) pass 0 never
 * bands by default, and pass 1 (pass1) does on x86 only. Pass 0 bands pruned parents, so at the
 * default it runs only in the relation case (mode 2 also bands converted-copy pruned parents). Wall,
 * 5 reps, -t 16, band vs no band: m8g (Graviton 4, NEON) EM-seq 5 M genomic +1.1 %, -B 4 +1.5 % (a
 * pass-0 band forced on for the measurement and pass 1 alone both lose), collapsed -0.7 %, TAPS 1 M
 * unpruned -3.3 %; m8a (Zen 5, AVX-512BW; x86 --meth unpruned then) EM-seq genomic -3.5 %, collapsed
 * -2.9 %, -B 4 and TAPS flat; TAPS 1 M on m8g under relation pruning, with vs without banding:
 * neutral -3.4 % (pass 1 only -3.5 %), genomic -3.8 % (pass 1 only -3.2 %). x86 on top of EM-seq
 * pruning (BWA3_RESCUE_PRUNE_METH_X86=1), pass 1 banded vs not, CPU, 4 reps, EM-seq 5.18 M pairs on
 * hg38 / 2 M simulated pairs on chr21: Zen 3 -1.4 / -3.5 %, Sapphire Rapids -1.8 / -4.0 %, Zen 4
 * AVX-512BW -0.8 / -2.5 % (pass 1 on Sapphire Rapids: 3 thread-s banded, 10 through kswv).
 * BWA3_RESCUE_BAND_METH makes the choice A/B-able: 0 never; 1 everywhere but on top of
 * converted-copy pruning; 3 as 1, with pass 1 also on top of converted-copy pruning; 2, or 4 and
 * up, always (as far as the BAND_* knobs allow); unset, 1 on aarch64 and 3 on x86. Like every
 * shortcut it needs rescue_prune_on (a SIMD build, BWA3_RESCUE_PRUNE), and banding
 * (BWA3_RESCUE_BAND). run_prunes is rescue_prune_runs(opt), which the callers hold; pass1 asks for
 * pass 1 alone (mem_sam_pe_batch, which also runs any pass-0 plans _pre made), false for the pass-0
 * plans (rescue_run's band_parents). */
static int rescue_band_meth_mode()
{
    static const int mode = [] {
        const int e = rescue_env_int("BWA3_RESCUE_BAND_METH", -1);
        if (e >= 0) return e;
#if defined(__aarch64__)
        return 1;
#else
        return 3;
#endif
    }();
    return mode;
}
static bool rescue_band_meth_on(const mem_opt_t *opt, bool run_prunes, bool pass1)
{
    const int mode = rescue_band_meth_mode();
    if (!rescue_prune_on() || !rescue_band_enabled() || mode == 0) return false;
    /* --meth-context cpg: the band kernels score 5-code matrices only and have no
     * CpG gate, so a cpg rescue runs through kswv alone (its Cpg arm) or, on a tier
     * without the freed-cell kernels, the scalar ksw_align2. */
    if (meth_cpg_on(opt)) return false;
    /* Pruning applies only without --rescue-kmer (rescue_prune_applies), so a --rescue-kmer run
     * (--fast sets it) prunes nothing and bands as an unpruned run does. */
    const bool prunes = run_prunes && !opt->rescue_kmer;
    if (mode == 3) return pass1 || !prunes || rescue_meth_rel(opt);
    return mode >= 2 || !prunes || rescue_meth_rel(opt);
}

/* Whether pruning applies to one rescue job: the run can prune (run_prunes, rescue_prune_runs,
 * which the caller evaluates once) and --rescue-kmer is off. Both kswv widths: the filter bounds
 * scores, not lanes, and its hull assumes the 8-bit query padding (kswv_query_quantum8), which is
 * at least the 16-bit padding (kswv_query_quantum16), so on a 16-bit job it over-counts the pad
 * columns and its B1 and B2 decisions stay exact. Only banding is 8-bit (the plan() call site). */
static bool rescue_prune_applies(const mem_opt_t *opt, bool run_prunes)
{
    return run_prunes && !opt->rescue_kmer;
}

/* The run-constant rescue decisions, derived from mem_opt_t once per run (rescue_run below) and
 * read by every mem_matesw_batch_pre / mem_matesw_batch_post call and by mem_sam_pe_batch: the
 * pruning parameters (rescue_prune_params_for), whether pruning runs (rescue_prune_runs), with it
 * whether _pre records a narrowing offset per regid for _post to read (record_narrow, also with
 * --rescue-kmer), whether --meth filters under the relation (rescue_meth_rel) and the parameter set
 * each hypothesis takes (pp_ot / pp_ob: the relation, set_meth_rel, or the conversion, set_meth),
 * whether pruned parents are banded (band_parents: always without --meth; under --meth where
 * rescue_band_meth_on holds), the scoring the band kernels take (rescue_band_scoring_for; _pre sets
 * it on its batch before planning), whether banded pass 1 runs (rescue_band_runs), the hit gate
 * (rescue_prune_max_hits) and, for a --meth run on converted copies, the sampled hit count's
 * threshold (rescue_prune_probe_hits; 0: no probe). Deriving them per _pre call cost 0.18 % of the cycles of a default run
 * (an aarch64 host at the NEON tier, wes-5M, -t 16, perf: rescue_prune_params::from's divisions
 * and rescue_prune_runs, once per anchor and before the orientation check that returns most calls
 * early), the regression #541 left at the default scoring. */
struct rescue_run_t {
    /* The inputs the decisions are derived from, so a mem_opt_t rebuilt at the same address or
     * edited in place is derived anew: the opt, the fields the derivation reads (RESCUE_RUN_KEYS of
     * them, rescue_run_key) and, under --meth, the two matrices (rescue_meth_rel). */
    static const int RESCUE_RUN_KEYS = 11;
    const mem_opt_t *opt = NULL;
    int key[RESCUE_RUN_KEYS] = {0};
    int8_t mat_ot[25] = {0}, mat_ob[25] = {0};
    rescue_prune_params pp, pp_ot, pp_ob;
    rb_scoring band_sc;
    bool prunes = false, record_narrow = false, meth_rel = false, band_parents = false, band_runs = false;
    int max_hits = 0, probe_hits = 0;
};
static void rescue_run_key(const mem_opt_t *opt, int key[rescue_run_t::RESCUE_RUN_KEYS])
{
    key[0] = opt->a; key[1] = opt->b; key[2] = opt->o_del; key[3] = opt->e_del; key[4] = opt->o_ins;
    key[5] = opt->e_ins; key[6] = opt->min_seed_len; key[7] = opt->meth_mode; key[8] = opt->meth_chem;
    key[9] = opt->rescue_kmer; key[10] = opt->meth_context;
}
static void rescue_run_derive(rescue_run_t &r, const mem_opt_t *opt, const int key[rescue_run_t::RESCUE_RUN_KEYS])
{
    r.opt = opt;
    memcpy(r.key, key, sizeof r.key);
    memcpy(r.mat_ot, opt->mat_ot, sizeof r.mat_ot);
    memcpy(r.mat_ob, opt->mat_ob, sizeof r.mat_ob);
    r.pp = rescue_prune_params_for(opt);
    r.prunes = rescue_prune_runs(opt, r.pp);
    r.record_narrow = opt->rescue_kmer || r.prunes;
    r.meth_rel = rescue_meth_rel(opt);
    r.band_parents = r.prunes && rescue_band_enabled()
                     && (!opt->meth_mode || rescue_band_meth_on(opt, r.prunes, false));
    r.band_sc = rb_scoring::from(r.pp);
    r.band_runs = rescue_band_runs(opt);
    r.max_hits = r.prunes ? rescue_prune_max_hits(opt, r.band_parents, r.band_sc.valid()) : 0;
    r.probe_hits = r.prunes && opt->meth_mode && !r.meth_rel ? rescue_prune_probe_hits(r.max_hits) : 0;
    r.pp_ot = r.pp; r.pp_ob = r.pp;
    if (r.meth_rel) { r.pp_ot.set_meth_rel(1); r.pp_ob.set_meth_rel(0); }
    else if (opt->meth_mode) { r.pp_ot.set_meth(1); r.pp_ob.set_meth(0); }
}
/* The decisions for opt: this thread's copy, derived when opt or the fields they read change (one
 * run has one mem_opt_t, so once per thread). _pre and _post may run on different threads for the
 * same tid; each derives its own. */
static const rescue_run_t &rescue_run(const mem_opt_t *opt)
{
    static thread_local rescue_run_t r;
    int key[rescue_run_t::RESCUE_RUN_KEYS];
    rescue_run_key(opt, key);
    if (r.opt != opt || memcmp(key, r.key, sizeof key) != 0
        || (opt->meth_mode && (memcmp(r.mat_ot, opt->mat_ot, sizeof r.mat_ot) != 0
                               || memcmp(r.mat_ob, opt->mat_ob, sizeof r.mat_ob) != 0)))
        rescue_run_derive(r, opt, key);
    return r;
}

/* The oriented mate as the rescue SW sees it: the read itself, or its reverse complement (N,
 * code >= 4, stays 4). One definition for the pruning filter's copy, the staging copy and the
 * scalar fallback. */
static inline void matesw_orient(const uint8_t *ms, int l_ms, int is_rev, uint8_t *out)
{
    if (is_rev) for (int l = 0; l < l_ms; l++) out[l] = ms[l_ms - 1 - l] < 4 ? 3 - ms[l_ms - 1 - l] : 4;
    else memcpy(out, ms, (size_t)l_ms);
}

/* A rescue job's sort key: its len1 and its index in the batch. */
struct matesw_key { int32_t len1, idx; };

/* This thread's key scratch, grown to at least n (capacity kept across batches; every batch
 * rewrites the keys it reads). */
static matesw_key *matesw_keys(int64_t n)
{
    static thread_local std::vector<matesw_key> keys;
    if ((int64_t)keys.size() < n) keys.resize((size_t)n);
    return keys.data();
}

/* matesw_order's hyp for "every pair" (the non-meth batch, whatever the pairs' meth_hyp). */
static const int MATESW_ANY_HYP = INT_MIN;

/* The order mem_sam_pe_batch scores a rescue batch in, gathered into dst. Of sp[0, n) it takes
 * the pairs whose meth_hyp is hyp (every pair for MATESW_ANY_HYP), 8-bit (KSW_XBYTE) pairs first
 * and then 16-bit, each in array order, as sort_classify lays the batch out; returns how many it
 * took and sets *n8_out to the 8-bit count. Then:
 *
 * - by_len (--rescue-kmer and pruning, rescue_prune_runs): length-sort each SIMD-width partition
 *   so the narrowed short windows group together -- getScores8/16 runs each SIMD-lane group out to
 *   the group's longest len1, so a full fallback window mixed into a narrowed group wastes the
 *   saving. Each side of the 8/16-bit split is sorted independently, so the split is preserved.
 * - part: the 8-bit pairs whose regid is_banded() (the banded parents) move to the front, stably,
 *   so the kswv remainder keeps its length sort; *nb_out is their count.
 *
 * Result-safe: aln[] and mmc->rescue_narrow[tid] are keyed by regid and seqBuf* by idr/idq,
 * so every key travels with the SeqPair it belongs to.
 *
 * The sort and the partition order an 8-byte (len1, idx) key per pair rather than the 72-byte
 * SeqPairs, and the pairs are gathered once, in the final order. std::sort's control flow depends
 * only on the outcomes of comp(a, b), and comp reads only len1, so sorting the keys makes the same
 * comparisons as sorting the records did and yields the same permutation, ties included (they
 * decide which pairs share a kswv lane group). The partition is RescueBandBatch::partition's
 * stable partition. test_matesw_order.cpp checks both against the record-moving code. */
template <class IsBanded>
static int64_t matesw_order(const SeqPair *sp, int64_t n, int hyp, bool by_len, bool part,
                            IsBanded is_banded, SeqPair *dst, int64_t *n8_out, int64_t *nb_out)
{
    xassert(n <= INT32_MAX, "matesw_order: batch index does not fit the key's int32_t");
    matesw_key *keys = matesw_keys(n);
    int64_t n8 = 0, nb = 0;
    for (int64_t i = 0; i < n; i++) {
        const SeqPair &s = sp[i];
        if ((hyp != MATESW_ANY_HYP && s.meth_hyp != hyp) || !(s.h0 & KSW_XBYTE)) continue;
        keys[n8++] = {s.len1, (int32_t)i};
        if (part && is_banded(s.regid)) ++nb;
    }
    int64_t m = n8;
    for (int64_t i = 0; i < n; i++) {
        const SeqPair &s = sp[i];
        if ((hyp != MATESW_ANY_HYP && s.meth_hyp != hyp) || (s.h0 & KSW_XBYTE)) continue;
        keys[m++] = {s.len1, (int32_t)i};
    }
    if (by_len) {
        auto by_len1 = [](const matesw_key &x, const matesw_key &y) { return x.len1 < y.len1; };
        std::sort(keys, keys + n8, by_len1);
        if (m > n8) std::sort(keys + n8, keys + m, by_len1);
    }
    int64_t a = 0, o = nb;
    for (int64_t i = 0; i < n8; i++) {
        const SeqPair &p = sp[keys[i].idx];
        dst[nb > 0 && is_banded(p.regid) ? a++ : o++] = p;
    }
    for (int64_t i = n8; i < m; i++) dst[i] = sp[keys[i].idx];
    *n8_out = n8;
    *nb_out = nb;
    return m;
}

/* T5/L3: RAII holder for mem_pair's per-thread scratch vectors. Retaining a
 * vector's grown capacity across calls (reset n=0, keep .a/.m) removes two
 * malloc/free pairs per read-pair, but a bare `static thread_local pair64_v`
 * is a POD with no destructor: its backing .a allocation would never be freed
 * and LeakSanitizer (the ASan CI row runs LSan) flags it as a per-thread leak
 * at exit. Wrapping the vector in a type whose destructor frees .a releases the
 * buffer when the worker thread ends, so the reuse is genuinely leak-free. */
struct pair64_scratch {
    pair64_v v = {0, 0, 0};
    ~pair64_scratch() { free(v.a); }
};
} // namespace

/* Test hook: matesw_order over sp[0, n) for every pair (any_hyp) or the pairs whose meth_hyp is
 * hyp, with banded[regid] != 0 marking a banded parent (regid < n_regid; part when n_regid > 0).
 * Returns the number of pairs gathered into dst; *n8_out is the 8-bit count and *nb_out the
 * banded-parent count (the n_banded mem_sam_pe_batch_run gets). */
int64_t bwamem3_matesw_order_by_index(const SeqPair *sp, int64_t n, bool any_hyp, int hyp, bool by_len,
                                      const uint8_t *banded, int n_regid, SeqPair *dst, int64_t *n8_out,
                                      int64_t *nb_out)
{
    auto is_banded = [&](int regid) { return regid >= 0 && regid < n_regid && banded[regid] != 0; };
    return matesw_order(sp, n, any_hyp ? MATESW_ANY_HYP : hyp, by_len, n_regid > 0, is_banded, dst,
                        n8_out, nb_out);
}

/* File-scope forward declaration of the dedup/patch entry point defined in
 * src/bwamem.cpp (kept default-free there). The `mat = NULL` default lives
 * here only, so [dcl.fct.default]/4 (no redefining a default in one TU) is
 * satisfied — the historical per-block-scope re-declarations each repeated the
 * default and only compiled under -fpermissive. */
extern int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                                const uint8_t *pac, uint8_t *query, int n,
                                mem_alnreg_t *a, const int8_t *mat = NULL);


#define MIN_RATIO     0.8
#define MIN_DIR_CNT   10
#define MIN_DIR_RATIO 0.05
#define OUTLIER_BOUND 2.0
#define MAPPING_BOUND 3.0
#define MAX_STDDEV    4.0

int mem_infer_dir(int64_t l_pac, int64_t b1, int64_t b2, int64_t *dist)
{
    int64_t p2;
    int r1 = (b1 >= l_pac), r2 = (b2 >= l_pac);
    p2 = r1 == r2? b2 : (l_pac<<1) - 1 - b2; // p2 is the coordinate of read 2 on the read 1 strand
    *dist = p2 > b1? p2 - b1 : b1 - p2;
    return (r1 == r2? 0 : 1) ^ (p2 > b1? 0 : 3);
}

/* Proper-pair bit (FLAG 0x2) for a pair emitted on the no-pairing path.
 * Returns 2 if the pair is properly paired, 0 otherwise, so callers can OR the
 * result straight into extra_flag. `which[i]` is the index of the region mate i
 * actually EMITS; both entries must already be >= 0 and the two EMITTED regions
 * must be on the same reference sequence (the caller checks h[].rid, which is
 * derived from a[i].a[which[i]] and so is not recoverable here). Note what that
 * does NOT cover: on the default path the coordinates read are a[i].a[0].rb,
 * whose rids nobody compared, so an ALT read can produce a distance spanning
 * two reference sequences. It then lands outside every pes window and the bit
 * stays clear. bwa (bwamem_pair.c:411) and bwa-mem2 do exactly the same.
 *
 * Which alignment the bit is derived from is the whole point of this function.
 * Both upstreams use a[0] unconditionally, even though the record they emit is
 * a[which] (bwa bwamem_pair.c:411; bwa-mem2 inherited it verbatim). #17 switched
 * bwa-mem3 to a[which] so the bit describes the record it rides on -- sound
 * reasoning, but 0x2 is aligner-defined, so it is a choice, and as a default it
 * made bwa-mem3 differ from BOTH upstreams (#362). The default now matches them;
 * #17's behavior is opt-in via --proper-pair-from-emitted.
 *
 * The two expressions differ only when which != 0, which requires the read to
 * have ALT hits, so this is inert on any run without a `.alt` sidecar.
 *
 * Extracted rather than inlined at both mem_sam_pe sites on purpose. The blocks
 * are verbatim copies of each other, the behavioral difference is unreachable
 * without an ALT sidecar, and a fix applied to one copy and not the other would
 * pass every fixture in the suite -- so the duplication is the actual hazard.
 * One definition also gives the option a testable seam
 * (test/unit/test_proper_pair_source.cpp). */
int mem_proper_pair_extra_flag(const mem_opt_t *opt, int64_t l_pac,
                               const mem_alnreg_v a[2], const int which[2],
                               const mem_pestat_t pes[4])
{
    int64_t dist;
    int d;
    const int w0 = opt->proper_pair_from_emitted ? which[0] : 0;
    const int w1 = opt->proper_pair_from_emitted ? which[1] : 0;
    d = mem_infer_dir(l_pac, a[0].a[w0].rb, a[1].a[w1].rb, &dist);
    if (!pes[d].failed && dist >= pes[d].low && dist <= pes[d].high) return 2;
    return 0;
}

static int cal_sub(const mem_opt_t *opt, mem_alnreg_v *r)
{
    int j;
    for (j = 1; j < r->n; ++j) { // choose unique alignment
        int b_max = r->a[j].qb > r->a[0].qb? r->a[j].qb : r->a[0].qb;
        int e_min = r->a[j].qe < r->a[0].qe? r->a[j].qe : r->a[0].qe;
        if (e_min > b_max) { // have overlap
            int min_l = r->a[j].qe - r->a[j].qb < r->a[0].qe - r->a[0].qb? r->a[j].qe - r->a[j].qb : r->a[0].qe - r->a[0].qb;
            if (e_min - b_max >= min_l * opt->mask_level) break; // significant overlap
        }
    }
    return j < r->n? r->a[j].score : opt->min_seed_len * opt->a;
}

/* Value at index `k` of the ascending order described by `cnt[0..max_ins]`.
 *
 * The counts are a permutation-free description of the sorted array: value v
 * occupies the index range [cumulative(v-1), cumulative(v)). So the element the
 * sorted array would hold at `k` is the first v whose cumulative count exceeds k.
 * Callers only ever pass k < total, which the percentile expressions guarantee.
 */
static inline int isize_at_rank(const int64_t *cnt, int max_ins, int64_t k)
{
    int64_t seen = 0;
    for (int v = 0; v <= max_ins; ++v) {
        seen += cnt[v];
        if (seen > k) return v;
    }
    return max_ins;   /* unreachable while k < total; keeps the return total */
}

/* Insert-size distribution as counts rather than a collected-then-sorted
 * array. The candidate filter discards anything above max_ins, so the values are
 * bounded and a direct-address count array is EXACT -- there is no bucketing
 * here and nothing is approximated.
 *
 * Walking the counts in ascending order visits the same values, the same number
 * of times, in the same order as walking the sorted array would, and that is
 * what makes this bit-identical rather than merely equal to within rounding. In
 * particular the mean and variance loops in mem_pestat_from_counts add each
 * value `count` times instead of multiplying by count: multiplying is
 * algebraically the same and numerically different, because floating-point
 * addition is not associative and the original summed the elements one at a
 * time.
 *
 * Bounded before it sizes an allocation. The old code used max_ins purely as a
 * filter on collected values, so any value at all was harmless; here it is a
 * direct-address array bound, and 4*(max_ins+1)*8 bytes with an unbounded
 * max_ins is a caller-controlled allocation. mem_opt_init() sets 10000 (320 kB)
 * and no CLI option changes it, but max_ins is read from the caller's mem_opt_t
 * and this is a library entry point -- an INT_MAX field would ask for 64 GB and
 * a negative one would convert to a huge size_t. Neither is a value any caller
 * means, so clamp rather than trust:
 *
 *   < 0        -> 0. No insert size satisfies `is <= 0`, so every orientation
 *                 ends up failed for want of pairs, which is the same outcome
 *                 as a cohort with no usable pairs.
 *   > the cap  -> the cap. 1 Mbase is orders of magnitude past any real
 *                 paired-end library and still only 32 MB of counters.
 *
 * The candidate filter uses this bounded value, not opt->max_ins: filtering on
 * the unclamped field while indexing a clamped array is a heap overflow, not a
 * fallback. */
static int mem_pestat_bound(const mem_opt_t *opt)
{
    const int kMaxInsCap = 1000000;
    int max_ins = opt->max_ins;
    if (max_ins < 0 || max_ins > kMaxInsCap) {
        int clamped = max_ins < 0 ? 0 : kMaxInsCap;
        fprintf(stderr, "[0000][PE] max_ins of %d is out of range; using %d\n",
                max_ins, clamped);
        max_ins = clamped;
    }
    return max_ins;
}

/* Count the insert-size candidates of pairs [p0, p1) into cnt[dir][is] and
 * total[dir]. Each pair is judged on its own two regs only, so any partition of
 * the pairs counted separately and summed gives the same integers. */
static void mem_pestat_count_pairs(const mem_opt_t *opt, int64_t l_pac, int p0, int p1,
                                   const mem_alnreg_v *regs, int max_ins,
                                   int64_t *const cnt[4], int64_t total[4])
{
    for (int i = p0; i < p1; ++i) {
        int dir;
        int64_t is;
        mem_alnreg_v *r[2];
        r[0] = (mem_alnreg_v*)&regs[i<<1|0];
        r[1] = (mem_alnreg_v*)&regs[i<<1|1];
        if (r[0]->n == 0 || r[1]->n == 0) continue;
        if (cal_sub(opt, r[0]) > MIN_RATIO * r[0]->a[0].score) continue;
        if (cal_sub(opt, r[1]) > MIN_RATIO * r[1]->a[0].score) continue;
        if (r[0]->a[0].rid != r[1]->a[0].rid) continue; // not on the same chr
        dir = mem_infer_dir(l_pac, r[0]->a[0].rb, r[1]->a[0].rb, &is);
        if (is && is <= max_ins) { ++cnt[dir][is]; ++total[dir]; }   /* bounded, not opt->max_ins */
    }
}

/* The percentile / mean / std.dev tail of mem_pestat, from a counted histogram
 * (cnt[d] has max_ins + 1 entries). Shared by the serial and parallel counts so
 * both run the identical floating-point sequence. */
static void mem_pestat_from_counts(int max_ins, int64_t *const cnt[4], const int64_t total[4],
                                   mem_pestat_t pes[4])
{
    int d, x;
    int64_t max;
    memset(pes, 0, 4 * sizeof(mem_pestat_t));
    if (bwa_verbose >= 3) fprintf(stderr, "[0000][PE] # candidate unique pairs for (FF, FR, RF, RR): (%lld, %lld, %lld, %lld)\n",
                                  (long long)total[0], (long long)total[1], (long long)total[2], (long long)total[3]);
    for (d = 0; d < 4; ++d) { // TODO: this block is nearly identical to the one in bwtsw2_pair.c. It would be better to merge these two.
        mem_pestat_t *r = &pes[d];
        const int64_t *q = cnt[d], nq = total[d];
        int p25, p50, p75;
        if (nq < MIN_DIR_CNT) {
            fprintf(stderr, "[0000][PE] skip orientation %c%c as there are not enough pairs\n", "FR"[d>>1&1], "FR"[d&1]);
            r->failed = 1;
            continue;
        } else fprintf(stderr, "[0000][PE] analyzing insert size distribution for orientation %c%c...\n", "FR"[d>>1&1], "FR"[d&1]);
        /* Same indices the sorted array was subscripted with, so the same values. */
        p25 = isize_at_rank(q, max_ins, (int64_t)(.25 * nq + .499));
        p50 = isize_at_rank(q, max_ins, (int64_t)(.50 * nq + .499));
        p75 = isize_at_rank(q, max_ins, (int64_t)(.75 * nq + .499));
        r->low  = (int)(p25 - OUTLIER_BOUND * (p75 - p25) + .499);
        if (r->low < 1) r->low = 1;
        r->high = (int)(p75 + OUTLIER_BOUND * (p75 - p25) + .499);
        fprintf(stderr, "[0000][PE] (25, 50, 75) percentile: (%d, %d, %d)\n", p25, p50, p75);
        fprintf(stderr, "[0000][PE] low and high boundaries for computing mean and std.dev: (%d, %d)\n", r->low, r->high);
        /* The sorted array is ascending, so its [low, high] filter selects one
         * contiguous run -- exactly this range of values, each repeated its own
         * count of times. Hence the inner loops, and hence identical arithmetic. */
        int lo = r->low  > 0       ? r->low  : 0;
        int hi = r->high < max_ins ? r->high : max_ins;
        for (x = 0, r->avg = 0; lo <= hi; ++lo)
            for (int64_t k = 0; k < q[lo]; ++k)
                r->avg += lo, ++x;
        assert(x != 0);
        r->avg /= x;
        lo = r->low > 0 ? r->low : 0;
        for (r->std = 0; lo <= hi; ++lo)
            for (int64_t k = 0; k < q[lo]; ++k)
                r->std += (lo - r->avg) * (lo - r->avg);
        r->std = sqrt(r->std / x);
        fprintf(stderr, "[0000][PE] mean and std.dev: (%.2f, %.2f)\n", r->avg, r->std);
        /* -v 5: the same two doubles exactly (17 digits, as `pestat` writes them),
         * so a test can compare an estimate bit for bit; -v 4 output is unchanged. */
        if (bwa_verbose >= 5)
            fprintf(stderr, "[0000][PE] %c%c mean and std.dev, 17 digits: (%.17g, %.17g)\n",
                    "FR"[d>>1&1], "FR"[d&1], r->avg, r->std);
        r->low  = (int)(p25 - MAPPING_BOUND * (p75 - p25) + .499);
        r->high = (int)(p75 + MAPPING_BOUND * (p75 - p25) + .499);
        if (r->low  > r->avg - MAX_STDDEV * r->std) r->low  = (int)(r->avg - MAX_STDDEV * r->std + .499);
        if (r->high < r->avg + MAX_STDDEV * r->std) r->high = (int)(r->avg + MAX_STDDEV * r->std + .499);
        if (r->low < 1) r->low = 1;
        fprintf(stderr, "[0000][PE] low and high boundaries for proper pairs: (%d, %d)\n", r->low, r->high);
    }
    for (d = 0, max = 0; d < 4; ++d)
        max = max > total[d]? max : total[d];
    for (d = 0; d < 4; ++d)
        if (pes[d].failed == 0 && total[d] < max * MIN_DIR_RATIO) {
            pes[d].failed = 1;
            fprintf(stderr, "[0000][PE] skip orientation %c%c\n", "FR"[d>>1&1], "FR"[d&1]);
        }
}

/* mem_pestat with max_ins already bounded by mem_pestat_bound: the serial count. */
static void mem_pestat_bounded(const mem_opt_t *opt, int64_t l_pac, int n,
                               const mem_alnreg_v *regs, mem_pestat_t pes[4], int max_ins)
{
    const size_t span = (size_t)max_ins + 1;
    int64_t *cnt_buf = (int64_t *) calloc(4 * span, sizeof(int64_t));
    xassert(cnt_buf != NULL, "out of memory allocating insert-size histogram");
    int64_t *const cnt[4] = { cnt_buf, cnt_buf + span, cnt_buf + 2 * span, cnt_buf + 3 * span };
    int64_t total[4] = { 0, 0, 0, 0 };
    mem_pestat_count_pairs(opt, l_pac, 0, n >> 1, regs, max_ins, cnt, total);
    mem_pestat_from_counts(max_ins, cnt, total, pes);
    free(cnt_buf);
}

void mem_pestat(const mem_opt_t *opt, int64_t l_pac, int n,
                const mem_alnreg_v *regs, mem_pestat_t pes[4])
{
    mem_pestat_bounded(opt, l_pac, n, regs, pes, mem_pestat_bound(opt));
}

/* ---- mem_pestat_par: the candidate count on the kt_for pool -----------------
 * mem_pestat needs the whole cohort's regs, so it runs between the align and
 * SAM passes with the pool idle. Its candidate loop (cal_sub over each pair's
 * regs) is most of its cost -- ~16-30 ms per 1M-read chunk -- and is per-pair
 * independent, so it runs here as one more kt_for pass. Each worker counts the
 * pairs of its items into its own histogram slot; the calling thread then sums
 * the slots and runs the unchanged mem_pestat_from_counts.
 *
 * Exact: the counts are integers, and integer addition is associative and
 * commutative, so the summed histogram and totals equal the serial ones no
 * matter how kt_for cut the pairs into items or which thread ran which item.
 * kt_for items start on even reads (kthread.cpp), so an item never splits a
 * pair; `n & ~1` drops a trailing unpaired read exactly as the serial
 * `i < n >> 1` loop does.
 *
 * The context lives on the caller's stack and reaches the workers through
 * kt_for_nt's data pointer. During the pass, worker tid writes only slot tid
 * (its histogram and its pestat_slot_t) and every worker only reads
 * regs/opt, which nothing writes during the pass. kt_for returns after every
 * worker has signalled completion under the pool mutex, which orders their
 * slot writes before the summing reads. The histograms are allocated per call (once per
 * chunk; 4 * (max_ins + 1) * 8 bytes = 320 kB per thread at the default
 * max_ins) and zeroed lazily by the worker that first uses a slot, so a thread
 * that ran no item costs nothing and is skipped by the sum. */

/* Per-worker totals. A worker counts each item's totals in locals and adds
 * them here once per item, so neighbouring slots sharing a cache line cost
 * nothing measurable. */
typedef struct {
    int64_t total[4];       /* this slot's candidate count per orientation */
    int used;               /* the slot's histogram has been zeroed this call */
} pestat_slot_t;

typedef struct {
    const mem_opt_t *opt;
    int64_t l_pac;
    const mem_alnreg_v *regs;
    int max_ins;
    int64_t *hist;          /* [n_threads][4][max_ins + 1] */
    pestat_slot_t *slot;    /* [n_threads] */
} pestat_par_ctx_t;

/* Past this many bytes of per-thread histograms count serially instead --
 * reached only with a raised max_ins on very many threads, where the memory is
 * not worth ~1% of wall. */
static const size_t kPestatParMaxBytes = (size_t)64 << 20;

static void worker_pestat(void *data, int seq_id, int batch_size, int tid)
{
    const pestat_par_ctx_t *c = (const pestat_par_ctx_t *) data;
    const size_t span = (size_t)c->max_ins + 1;
    int64_t *h = c->hist + (size_t)tid * 4 * span;
    pestat_slot_t *sl = &c->slot[tid];
    if (!sl->used) {
        memset(h, 0, 4 * span * sizeof(int64_t));
        sl->used = 1;
    }
    int64_t *const cnt[4] = { h, h + span, h + 2 * span, h + 3 * span };
    int64_t tot[4] = { 0, 0, 0, 0 };   /* counted locally, added to the slot once */
    mem_pestat_count_pairs(c->opt, c->l_pac, seq_id >> 1, (seq_id + batch_size) >> 1,
                           c->regs, c->max_ins, cnt, tot);
    for (int d = 0; d < 4; ++d) sl->total[d] += tot[d];
}

void mem_pestat_par(const mem_opt_t *opt, int64_t l_pac, int n,
                    const mem_alnreg_v *regs, mem_pestat_t pes[4], int n_threads)
{
    const int nt = n_threads > 0 ? n_threads : 1;
    const int max_ins = mem_pestat_bound(opt);
    const size_t span = (size_t)max_ins + 1;
    if (nt == 1 || (size_t)nt * 4 * span * sizeof(int64_t) > kPestatParMaxBytes) {
        mem_pestat_bounded(opt, l_pac, n, regs, pes, max_ins);
        return;
    }

    pestat_par_ctx_t c;
    c.opt = opt;
    c.l_pac = l_pac;
    c.regs = regs;
    c.max_ins = max_ins;
    c.hist = (int64_t *) malloc((size_t)nt * 4 * span * sizeof(int64_t));
    c.slot = (pestat_slot_t *) calloc((size_t)nt, sizeof(pestat_slot_t));
    xassert(c.hist != NULL && c.slot != NULL,
            "out of memory allocating per-thread insert-size histograms");
    kt_for_nt(worker_pestat, &c, n & ~1, nt);

    int64_t *cnt_buf = (int64_t *) calloc(4 * span, sizeof(int64_t));
    xassert(cnt_buf != NULL, "out of memory allocating insert-size histogram");
    int64_t total[4] = { 0, 0, 0, 0 };
    for (int t = 0; t < nt; ++t) {
        if (!c.slot[t].used) continue;   /* ran no item */
        const int64_t *h = c.hist + (size_t)t * 4 * span;
        for (size_t k = 0; k < 4 * span; ++k) cnt_buf[k] += h[k];
        for (int d = 0; d < 4; ++d) total[d] += c.slot[t].total[d];
    }
    free(c.hist);
    free(c.slot);
    int64_t *const cnt[4] = { cnt_buf, cnt_buf + span, cnt_buf + 2 * span, cnt_buf + 3 * span };
    mem_pestat_from_counts(max_ins, cnt, total, pes);
    free(cnt_buf);
}

/* u8 mate-rescue admission (tier selection): src/matesw_u8.h. */


int mem_pair(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, const mem_pestat_t pes[4], bseq1_t s[2], mem_alnreg_v a[2], int id, int *sub, int *n_sub, int z[2], int n_pri[2])
{
    /* T5/L3: v and u are pure per-call working buffers -- rebuilt from n=0 every
     * call, only [0,n) is ever read, and no state survives the return. Making
     * them thread-local persistent buffers (reset n=0, keep the grown capacity)
     * removes two malloc/free pairs per read-pair without changing any bytes:
     * a reset-to-empty vector with retained capacity behaves identically to a
     * fresh kv_init'd one. The pair64_scratch wrapper frees .a at thread exit
     * (LSan-clean; see its definition above). */
    static thread_local pair64_scratch v_buf, u_buf;
    /* The insert-size penalty terms of this thread's current batch (pair_penalty.h). */
    static thread_local PairPenaltyMemo pen;
    pen.reset_for(pes);
    pair64_v &v = v_buf.v, &u = u_buf.v;
    int r, i, k, y[4], ret; // y[] keeps the last hit
    int64_t l_pac = bns->l_pac;
    /* Bound the retained capacity so one pathological high-cardinality pair does
     * not pin a large allocation for the worker thread's lifetime. Below the cap
     * the grown buffer is reused as-is; above it we release and let the next call
     * re-grow from empty. Capacity-only -- [0,n) content and output are
     * byte-identical either way. The cap (64Ki entries = 1 MiB per buffer) sits
     * orders of magnitude above any realistic per-pair candidate count, so the
     * common path never trims. */
    const size_t PAIR_SCRATCH_MAX_M = (size_t)1 << 16;
    if (v.m > PAIR_SCRATCH_MAX_M) { free(v.a); v.a = 0; v.m = 0; }
    if (u.m > PAIR_SCRATCH_MAX_M) { free(u.a); u.a = 0; u.m = 0; }
    v.n = 0; u.n = 0;
    for (r = 0; r < 2; ++r) { // loop through read number
        for (i = 0; i < n_pri[r]; ++i) {
            pair64_t key;
            mem_alnreg_t *e = &a[r].a[i];
            key.x = e->rb < l_pac? e->rb : (l_pac<<1) - 1 - e->rb; // forward position
            key.x = (uint64_t)e->rid<<32 | (key.x - bns->anns[e->rid].offset);
            key.y = (uint64_t)e->score << 32 | i << 2 | (e->rb >= l_pac)<<1 | r;
            kv_push(pair64_t, v, key);
        }
    }

    /* The sort of v below and the pick over u (mem_pair_pick) both rely on keys
     * that are pairwise distinct by construction: v's `y` ends in `i << 2 | strand << 1 | r`, and (i, r) is
     * distinct per element (score and strand ride along); u's `y` is the
     * (k, i) pair, pushed at most once per (k, i). So the sorted order is
     * unique and pdqsort gives the same array as the klib introsort it
     * replaces (faster on the sort microbench's 9-32 element bucket; measured
     * whole-aligner in the PR). Tested against ks_introsort_128 in
     * test/unit/test_pair64_sort.cpp. The strict-order check after the sort of v
     * turns a future key change that breaks v's distinctness into a hard failure;
     * u is not sorted, so its (k, i) distinctness rests on the push below alone. */
    if (v.n > 1) pdqsort_128(v.n, v.a);  // v.a is null when no candidates were pushed; pdqsort_128 forms a + n, UB on a null pointer
    xassert(pair64_strictly_sorted(v.n, v.a), "mem_pair: candidate keys must be pairwise distinct");
    y[0] = y[1] = y[2] = y[3] = -1;
    /* the tie-break hash in the low 32 bits of u's x is read only between pairs that share the
     * best score q (mem_pair_pick's sub and n_sub read the high 32 bits alone), so it is pushed
     * as 0 and filled in after the loop for the best-scoring pairs when more than one has it:
     * the same keys wherever they are compared */
    int q_max = -1, n_q_max = 0;
    for (i = 0; i < v.n; ++i) {
        for (r = 0; r < 2; ++r) { // loop through direction
            int dir = r<<1 | (v.a[i].y>>1&1), which;
            if (pes[dir].failed) continue; // invalid orientation
            which = r<<1 | ((v.a[i].y&1)^1);
            if (y[which] < 0) continue; // no previous hits
            for (k = y[which]; k >= 0; --k) { // TODO: this is a O(n^2) solution in the worst case; remember to check if this loop takes a lot of time (I doubt)
                int64_t dist;
                int q;
                pair64_t *p;
                if ((v.a[k].y&3) != which) continue;
                dist = (int64_t)v.a[i].x - v.a[k].x;
                //printf("%d: %lld\n", k, dist);
                if (dist > pes[dir].high) break;
                if (dist < pes[dir].low)  continue;
                // Guard std==0 (from -I mean,0 or a fixed-insert cohort where
                // mem_pestat yields std=0): every surviving candidate already has
                // dist==avg, so ns=0 is the right limit. Without this the divide
                // is 0/0=NaN, the (int) cast of NaN is UB, and pairing silently
                // collapses (q=0 for every pair).
                /* The scores ride in the key's high 32 bits: read them back signed. A
                 * region scores below zero only under --meth, where the seed is rescored
                 * against the per-strand matrix. A candidate with such an end scores q = 0,
                 * so it is never the chosen pair, but it is still pushed to u and counts
                 * toward *sub / *n_sub (a `continue` would change both, and with them
                 * q_pe). The pair score is converted to int only when it is finite and
                 * non-negative: a far-off insert size underflows erfc to 0, and the int
                 * conversion of log(0) = -inf is undefined. Finite overflow saturates
                 * before conversion; in-range scores keep the same rounding.
                 * test/unit/test_mem_pair_negative_score.cpp has the boundary cases
                 * and per-architecture history. */
                const int sc_i = (int32_t)(uint32_t)(v.a[i].y >> 32);
                const int sc_k = (int32_t)(uint32_t)(v.a[k].y >> 32);
                if (sc_i < 0 || sc_k < 0) q = 0;
                else {
                    /* .721 * log(2 * erfc(|ns| / sqrt 2)), ns = (dist - avg) / std (std == 0: ns = 0),
                     * memoised per (dir, dist) for the batch; the rest of the expression stays
                     * here so it compiles to the same operations (pair_penalty.h). .721 = 1/log(4) */
                    const double qd = (double)sc_i + sc_k + pen.get(pes[dir], dir, dist) * opt->a + .499;
                    q = qd >= 0. && std::isfinite(qd) ? (qd >= INT32_MAX ? INT32_MAX : (int)qd) : 0;
                }
                p = kv_pushp(pair64_t, u);
                p->y = (uint64_t)k<<32 | i;
                p->x = (uint64_t)q<<32;
                if (q > q_max) q_max = q, n_q_max = 1;
                else if (q == q_max) ++n_q_max;
            }
        }
        y[v.a[i].y&3] = i;
    }
    if (n_q_max > 1)
        for (size_t j = 0; j < u.n; ++j)
            if ((int) (u.a[j].x >> 32) == q_max)
                u.a[j].x |= hash_64(mem_pair_tie_key(u.a[j].y, id)) & 0xffffffffU;
    if (u.n) { // found at least one proper pair
        int tmp = opt->a + opt->b;
        tmp = tmp > opt->o_del + opt->e_del? tmp : opt->o_del + opt->e_del;
        tmp = tmp > opt->o_ins + opt->e_ins? tmp : opt->o_ins + opt->e_ins;
        /* Sorted ascending, only the last key (the best pair), the one before it (whose score
         * is sub) and the scores of all but the last were ever read, and the keys are pairwise
         * distinct (see above), so one scan gives the same answers without the sort
         * (mem_pair_pick, pair_penalty.h). */
        const size_t best = mem_pair_pick(u.a, u.n, tmp, sub, n_sub);
        i = u.a[best].y >> 32; k = u.a[best].y << 32 >> 32;
        z[v.a[i].y&1] = v.a[i].y<<32>>34; // index of the best pair
        z[v.a[k].y&1] = v.a[k].y<<32>>34;
        ret = u.a[best].x >> 32;

    } else ret = 0, *sub = 0, *n_sub = 0;
    /* T5/L3: no per-call free -- v/u keep their capacity for reuse across calls;
     * the pair64_scratch destructor releases .a when the worker thread exits. */
    return ret;
}

void mem_aln2sam(const mem_opt_t *opt, const bntseq_t *bns, kstring_t *str, bseq1_t *s, int n, const mem_aln_t *list, int which, const mem_aln_t *m);

/* --meth-mapq conversion-blind: where each region mate rescue added came from, for the shadow to
 * reprice its csub (mem_meth_blind_reprice). Recorded per mate end by mem_matesw_batch_post while
 * mem_pair_resolve_batch_post runs a pair with the shadow on, and cleared at its next pair. */
struct blind_rescue_prov_t {
    int64_t wrb, wre;     // the window [wrb, wre) the shadow re-aligns (mem_matesw_batch_post)
    int64_t rb, re;       // the region rescue added
    int qb, qe, rid;
    int is_rev, hyp;      // the mate's orientation and the matrix hypothesis it was scored with
    int score, te;        // the window's best score and its end (window coordinates)
};
static thread_local bool t_rescue_prov_on = false;
static thread_local bool t_rescue_prov_reg_on = false;
static thread_local std::vector<mem_alnreg_t> t_rescue_prov_reg[2];
static thread_local std::vector<blind_rescue_prov_t> t_rescue_prov[2];

// Preserve the integer MAPQ until after the near-pair correction, but bound
// the conversion when a saturated pair leaves a very large score margin.
static inline int raw_mapq(int64_t diff, int a)
{
    const double q = 6.02 * diff / a + .499;
    return q >= INT32_MAX ? INT32_MAX : q <= INT32_MIN ? INT32_MIN : (int)q;
}


/* --extend-csub (PE): estimate the pair score of a competitor pruned before
 * extension, so the pairing MAPQ raw_mapq(o - subo) reflects it. Each mate contributes
 * its pruned-competitor SE score, estimated from the dropped chain weight scaled by that
 * mate's OBSERVED per-base score rate (score/span). Note this is deliberately gentler
 * than the all-match upper bound (weight * a) that mem_seed_capped_sub uses on the SE
 * side: a pair score is the sum of two such estimates, so the generous bound would
 * overstate subo roughly twice over. The sum is clamped strictly below o, so q_pe drops
 * proportionally to a near-tie rather than being forced to 0.
 * Returns a floor for subo, or 0 to leave subo unchanged. */
int mem_capped_pair_subo(const mem_alnreg_v a[2], const int z[2], int o)
{
    long est = 0;
    for (int i = 0; i < 2; i++) {
        if (a[i].capped_w <= 0 || z[i] < 0 || (size_t)z[i] >= a[i].n) continue;
        const mem_alnreg_t *p = &a[i].a[z[i]];
        int span = p->qe - p->qb;
        if (span > 0 && p->score > 0)
            est += (long)a[i].capped_w * p->score / span;
    }
    if (est <= 0) return 0;
    if (est > (long)o - 1) est = (long)o - 1;   /* clamp: never force q_pe to 0 */
    return (int)est;
}


/* mem_sam_pe_batch_pre answers the rescue skip sets of a mate list through a sorted copy of its rb
 * values when at least this many anchors rescue into a list of at least this many regions (below
 * that a scan per anchor is cheaper than the sort). Either way gives the same skip sets. The
 * opt-in BWA_MEM3_DEBUG_RESCUE_SKIP_XCHECK (off by default; on in CI's debug-macro build) takes
 * the sorted path for every list, so its cross-check covers the probe too. */
#ifdef BWA_MEM3_DEBUG_RESCUE_SKIP_XCHECK
static const size_t MATESW_SKIP_INDEX_MIN_ANCHORS = 1;
static const size_t MATESW_SKIP_INDEX_MIN_REGS = 1;
#else
static const size_t MATESW_SKIP_INDEX_MIN_ANCHORS = 8;
static const size_t MATESW_SKIP_INDEX_MIN_REGS = 16;
#endif

/* The rescue half (mem_pe_rescue_apply) keeps a sorted copy of a mate list's rb values once the list has
 * changed when at least this many anchors are left against a list of at least this many regions.
 * Higher than the _pre gate, since the copy is sorted anew per changed list and then kept up to
 * date. Thread-summed skip-set time, 5 M WGS read pairs -t16, Graviton 4: 2.99 s with the scan,
 * 2.47 s gated at 8 / 16, 2.22 s at 16 / 64. The XCHECK build indexes every list with an anchor
 * left, so its cross-checks cover the copy and every skip set probed from it. */
#ifdef BWA_MEM3_DEBUG_RESCUE_SKIP_XCHECK
static const size_t POST_RB_INDEX_MIN_ANCHORS = 1;
static const size_t POST_RB_INDEX_MIN_REGS = 1;
#else
static const size_t POST_RB_INDEX_MIN_ANCHORS = 16;
static const size_t POST_RB_INDEX_MIN_REGS = 64;
#endif

/* The rescue anchors of a read, as indices into its region list: the regions scoring within
 * pen_unpaired of the list's first, in list order, the first max_matesw of them (the ones the
 * rescue loops visit). The scan stops at the last one it needs, so a repeat's long list is not
 * read to its end. The pre and the post half call this on the same lists (nothing between them
 * touches a[]), so anchor k is the same region in both. */
static inline size_t matesw_anchors(const mem_opt_t *opt, const mem_alnreg_v *a, std::vector<int32_t> &ix)
{
    ix.clear();
    const size_t cap = (size_t)std::max(opt->max_matesw, 0);
    if (a->n == 0 || cap == 0) return 0;
    const int thr = a->a[0].score - opt->pen_unpaired;
    for (size_t j = 0; j < a->n && ix.size() < cap; ++j)
        if (a->a[j].score >= thr) ix.push_back((int32_t)j);
    return ix.size();
}

int mem_sam_pe_batch_pre(const mem_opt_t *opt, const bntseq_t *bns,
                         const uint8_t *pac, const mem_pestat_t pes[4],
                         uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                         mem_cache *mmc, int64_t &pcnt, int32_t &gcnt,
                         int32_t &maxRefLen, int32_t &maxQerLen,
                         int tid)
{
    //uint8_t *seqBufRef = mmc->seqBufLeftRef[tid*CACHE_LINE];
    //uint8_t *seqBufQer = mmc->seqBufLeftQer[tid*CACHE_LINE];
    // int64_t *wsize_buf = &(mmc->wsize_buf[tid]);

    //SeqPair *seqPairArray = mmc->seqPairArrayLeft128[tid];
    //int32_t *gar = (int32_t*) (mmc->seqPairArrayAux[tid]);
    // int64_t *wsize = &(mmc->wsize[tid]);
    
    int i, j, n_aa[2];
    kstring_t str;
    mem_aln_t h[2], g[2];
    // int tid = omp_get_thread_num();
    
    str.l = str.m = 0; str.s = 0;
    memset(h, 0, sizeof(mem_aln_t) * 2);
    memset(g, 0, sizeof(mem_aln_t) * 2);
    n_aa[0] = n_aa[1] = 0;
    
    if (!(opt->flag & MEM_F_NO_RESCUE)) { // then perform SW for the best alignment
        /* The anchors are read where they lie in a[i] (matesw_anchors): this half changes neither
         * list, so it needs no copy of them. */
        static thread_local std::vector<int32_t> anchors;

        // NEW, batching
        for (i = 0; i < 2; ++i) {
            /* Many anchors against one long mate list (a repeat): sort the list's rb values once
             * and answer each anchor's skip set with four binary searches instead of a scan. */
            const size_t n_anchor = matesw_anchors(opt, &a[i], anchors);
            const bool indexed = n_anchor >= MATESW_SKIP_INDEX_MIN_ANCHORS
                              && a[!i].n >= MATESW_SKIP_INDEX_MIN_REGS
                              && rescue_skip_reuse_enabled();
            static thread_local rescue_rb_index mate_rb;
            if (indexed) mate_rb.build(a[!i].a, a[!i].n);
            for (j = 0; j < (int)n_anchor; ++j) {
                const mem_alnreg_t *anchor = &a[i].a[anchors[j]];
                int known_skip = -1;
                if (indexed) {
                    mem_matesw_skip_query_t q;
                    mem_matesw_skip_query_init(bns->l_pac, anchor->rb, pes, &q);
                    known_skip = (int)mate_rb.probe(&q);
                }
                int64_t val = mem_matesw_batch_pre(opt, bns, pac, pes, anchor,
                                                   s[!i].l_seq, (uint8_t*)s[!i].seq,
                                                   opt->meth_mode ? s[!i].meth_orig_seq : NULL,
                                                   &a[!i], mmc, pcnt, gcnt,
                                                   maxRefLen, maxQerLen, tid,
                                                   opt->meth_mode ? i : -1, known_skip);

                pcnt = val;
                gcnt += 4;
            }
        }       
    }
    
    return 1;
}

/* Reverse s[0, l) in place: the aligned prefixes of the query and reference
 * windows that go on to the start-position kswv pass. Vectorized (seq_reverse.h);
 * byte-identical to the scalar swap loop. */
static inline void revseq(int l, uint8_t *s)
{
    seq_reverse_inplace(s, l);
}

/* Task 5: Read the BWAMEM3_METH_BATCHED_RESCUE escape hatch once. Default ON
 * (batched meth mate rescue). Set to "0" to force the legacy scalar ksw_align2
 * rescue path (used by the regression to A/B the same binary). Only consulted
 * under opt->meth_mode; the non-meth path is unaffected. */
static bool meth_batched_rescue_enabled()
{
    static const bool enabled = []() {
        /* Default ON: meth mate rescue runs on the batched SIMD kswv path,
         * which scores the rescued mate under its read#-derived bisulfite matrix
         * (one SW per rescue). Set BWAMEM3_METH_BATCHED_RESCUE=0 to force the
         * scalar ksw_align2 path (same single matrix; slower, used to A/B for
         * parity, which holds at every gap open, -O x,0 included since #883;
         * test_ksw_open0_lazy_f.cpp). */
        const char *e = getenv("BWAMEM3_METH_BATCHED_RESCUE");
        return !(e != NULL && strcmp(e, "0") == 0);
    }();
    return enabled;
}

/* Whether the RUNNING SIMD tier implements the kswv freed-cell override. Only
 * the NEON, AVX2, and AVX-512BW kernel bodies do; on sse41/sse42/avx the
 * mat-aware kswv ctor reports needsScalar() for any freed-cell matrix (see
 * kswv.cpp's `freed_simd_supported`). This must be a RUNTIME query, not a
 * compile-time `#if`: bwamem_pair.cpp is a non-kernel TU compiled once at
 * BASELINE_ARCH, while make_kswv dispatches to a per-tier kernel chosen at
 * runtime (and downgradable via BWAMEM3_FORCE_TIER), so the two need not agree.
 * Cached because the callers below sit in per-pair loops; the tier is fixed
 * once bwamem3_simd_init() has run. */
static bool meth_freed_cell_tier_supported()
{
    static const bool supported = []() {
        bwamem3_simd_init();          /* idempotent; guarantees the tier is set */
        const int tier = bwamem3_simd_tier();
        return tier == BWAMEM3_TIER_AVX2 || tier == BWAMEM3_TIER_AVX512BW
                || tier == BWAMEM3_TIER_NEON;
    }();
    return supported;
}

/* Whether the current --meth-scoring matrix is expressible by the batched kswv
 * kernel. The kernel handles exactly what mem_opt_fill_meth_mat produces:
 * COLLAPSED (conversion cell + its mirror, both freed to +a), GENOMIC (the single
 * conversion cell freed to +a, rank-1), and NEUTRAL (the single conversion cell
 * freed to 0). The kernel's freed-cell blend now scores the freed cell to its
 * matrix value (fr_val), so a single freed cell of ANY value — match (genomic) or
 * 0 (neutral) — is expressible; only a changed diagonal or a non-mirror multi-cell
 * matrix forces scalar. Expressibility is therefore purely a tier question: every
 * scoring mode is batched on a freed-capable tier, and every scoring mode takes
 * the scalar ksw_align2 rescue on the freed-less x86 tiers. Keep this in lockstep
 * with mem_opt_fill_meth_mat and the kswv mat-aware ctor. */
static inline bool meth_scoring_batched_expressible(const mem_opt_t *opt)
{
    /* Every mem_opt_fill_meth_mat matrix is kernel-expressible, and so are the
     * --meth-context cpg matrices (mat7_ot / mat7_ob, meth_model.h): the kernels'
     * Cpg arm frees the conversion only on rows whose reference byte carries the
     * CpG label, which _pre writes into the staged window (meth_label_window).
     * So cpg, too, is batched exactly where the tier has the freed-cell kernels,
     * and takes the scalar ksw_align2 at m = 7 everywhere else. */
    (void) opt;
    return meth_freed_cell_tier_supported();
}

/* Task 5: run the two-phase batched kswv over a contiguous SeqPair slice
 * pairs[0..slice_pcnt) whose 8-bit pairs occupy [0, slice_pcnt8) and 16-bit
 * pairs [slice_pcnt8, slice_pcnt). The slice must have MAX_LINE_LEN trailing
 * headroom (the 16-bit shift writes into pairs[slice_pcnt + MAX_LINE_LEN)).
 * aln is the shared per-batch result array indexed by SeqPair.regid; seqBufRef
 * /seqBufQer are the shared (idr/idq-keyed) sequence buffers. This is the exact
 * body of the pre-Task-5 mem_sam_pe_batch, hoisted verbatim so the non-meth
 * call (one slice = the whole batch) stays byte-identical. */
static void mem_sam_pe_batch_run(Ikswv *pwsw, SeqPair *pairs,
                                 uint8_t *seqBufRef, uint8_t *seqBufQer,
                                 kswr_t *aln, int64_t slice_pcnt,
                                 int64_t slice_pcnt8, int nthreads,
                                 int64_t n_banded = 0, RescueBandBatch *band = NULL,
                                 bool p1_band_any = false)
{
    // Shift 16-bit
    for (int i=0; i<slice_pcnt-slice_pcnt8; i++)
        pairs[slice_pcnt + MAX_LINE_LEN - 1 - i] = pairs[slice_pcnt-i-1];

    /* Exact banded rescue (rescue_band.h): the first n_banded 8-bit pairs are hull parents whose
     * pass 0 runs as banded DP jobs instead of kswv; it fills their aln[regid] exactly as kswv
     * would, so the post-processing below treats every pair alike. Their pass 1 is banded too
     * where that is cheaper (take_pass1), and runs through kswv otherwise. p1_band_any extends the
     * banded pass 1 to every other 8-bit pair; the caller sets it only for a scoring the band
     * kernels take (band's set_scoring, under --meth with the group's matrix), which the band's
     * exactness argument needs (a banded parent implies it). band is this tid's batch; non-NULL
     * whenever n_banded > 0 or p1_band_any. */
    const bool timed = g_rescue_prune_stats.on;
    uint64_t t0 = timed ? rescue_now_ns() : 0;
    pwsw->getScores8(pairs + n_banded, seqBufRef, seqBufQer, aln, slice_pcnt8 - n_banded, nthreads, 0);
    pwsw->getScores16(pairs + slice_pcnt8 + MAX_LINE_LEN, seqBufRef, seqBufQer,
                      aln, slice_pcnt-slice_pcnt8, nthreads, 0);
    if (timed) { uint64_t t1 = rescue_now_ns(); t_rescue_prune_stats.ns_k0 += t1 - t0; t0 = t1; }
    if (n_banded > 0) {
        band->run_pass0(pairs, (int)n_banded, seqBufRef, seqBufQer, aln, pwsw);
        if (timed) { uint64_t t1 = rescue_now_ns(); t_rescue_prune_stats.ns_band += t1 - t0; t0 = t1; }
    }

    // Post-processing
    int pos = 0, pos8 = 0, pos16 = 0;
    for (int i=0; i<slice_pcnt8; i++)
    {
        SeqPair sp = pairs[i];
        int ind = sp.regid;
        kswr_t r = aln[ind];
        int xtra = sp.h0;
        if ((xtra & KSW_XSTART) == 0 || ((xtra & KSW_XSUBO) && r.score < (xtra & 0xffff))) continue;   // matesw_pass1_skips

        sp.h0 = KSW_XSTOP | r.score;
        sp.len2 = r.qe + 1;
        uint8_t *qs = seqBufQer + sp.idq;
        uint8_t *rs = seqBufRef + sp.idr;
        revseq(r.qe + 1, qs); revseq(r.te + 1, rs);
        if ((i < n_banded || p1_band_any) && band->take_pass1(sp, r, i < n_banded, seqBufRef, seqBufQer)) continue;
        pairs[pos++] = sp;
        pos8 ++;
    }

    int id = slice_pcnt8 + MAX_LINE_LEN;
    for (int i=0; i<slice_pcnt-slice_pcnt8; i++)
    {
        SeqPair sp = pairs[i + id];
        int ind = sp.regid;
        kswr_t r = aln[ind];
        int xtra = sp.h0;
        if ((xtra & KSW_XSTART) == 0 || ((xtra & KSW_XSUBO) && r.score < (xtra & 0xffff))) continue;   // matesw_pass1_skips

        sp.h0 = KSW_XSTOP | r.score;
        sp.len2 = r.qe + 1;
        uint8_t *qs = seqBufQer + sp.idq;
        uint8_t *rs = seqBufRef + sp.idr;
        revseq(r.qe + 1, qs); revseq(r.te + 1, rs);
        pairs[pos++] = sp;
        pos16 ++;
    }

    int pcnt2 = pos;
    assert(pos8 + pos16 == pcnt2);
    (void) pcnt2;

    if (timed) t0 = rescue_now_ns();
    pwsw->getScores16(pairs + pos8, seqBufRef, seqBufQer, aln, pos16, nthreads, 1);
    pwsw->getScores8(pairs, seqBufRef, seqBufQer, aln, pos8, nthreads, 1);
    if (timed) { uint64_t t1 = rescue_now_ns(); t_rescue_prune_stats.ns_k1 += t1 - t0; t0 = t1; }
    if (n_banded > 0 || p1_band_any) {
        band->run_pass1(seqBufRef, seqBufQer, aln, pwsw);
        if (timed) t_rescue_prune_stats.ns_b1 += rescue_now_ns() - t0;
    }
}

// This function is equivalent to align2() for axv512
int mem_sam_pe_batch(const mem_opt_t *opt, mem_cache *mmc,
                     int64_t &pcnt, int64_t &pcnt8, kswr_t *aln,
                     int32_t maxRefLen, int32_t maxQerLen, int tid)
{
    uint8_t *seqBufRef = mmc->seqBufLeftRef[tid*CACHE_LINE];
    uint8_t *seqBufQer = mmc->seqBufLeftQer[tid*CACHE_LINE];

    SeqPair *seqPairArray = mmc->seqPairArrayLeft128[tid];

#if DEBUG    // orig function from bwa-mem -- for debugging purpose. Disabled by default.
    // uint64_t tim = __rdtsc();
    SeqPair sp;
    for (int i=0; i<pcnt; i++) {
        sp = seqPairArray[i];
        int xtra = sp.h0;
        uint8_t *qs = seqBufQer + sp.idq;
        uint8_t *rs = seqBufRef + sp.idr;
        /* --meth-context cpg: rs is a CpG-labelled window (_pre), so score it with
         * the pair's 7-code matrix at m = 7 (meth_model_mat), as _post's scalar path does. */
        int m = 5;
        const int8_t *mm = opt->mat;
        if (meth_cpg_on(opt)) mm = meth_model_mat(opt, sp.meth_hyp, &m);
        aln[i] = ksw_align2(sp.len2, qs, sp.len1, rs, m,
                            mm, opt->o_del, opt->e_del,
                            opt->o_ins, opt->e_ins, xtra, 0);
    }
    // tprof[SAM2][0] += __rdtsc() - tim;

#else   // avx512, vectorized function

    for (int i=0; i<pcnt; i++) {
        kswr_t *r = &aln[i];
        r->tb = r->qb = -1;
    }

    /* The per-batch band plans recorded by mem_matesw_batch_pre are consumed here; drop them
     * whichever path returns (the buffers keep their capacity). */
    struct band_reset_guard {
        RescueBandBatch *b;
        ~band_reset_guard() { if (b) b->reset(); }
    } band_reset{mmc->rescue_band[tid]};

    int nthreads = 1; // no multi-threading here

    /* Task 5: under --meth (batched rescue enabled), partition the enqueued
     * mate-rescue pairs by bisulfite hypothesis (OT/OB) and run the kernel once
     * per group with the matching mat-aware kswv object. mat_ot frees C->T (top
     * strand), mat_ob frees G->A (bottom strand); make_kswv installs the
     * freed-cell override for each, so the batched score equals the scalar
     * ksw_align2 score with the asymmetric matrix. Non-meth and the env-OFF
     * escape hatch fall through to the single-object path below, byte-identical
     * to the pre-Task-5 code. */
    if (opt->meth_mode && meth_batched_rescue_enabled()
            && meth_scoring_batched_expressible(opt)) {
        // Scratch slice (Right128 is free here; sort_classify only used it as
        // a transient and the final layout lives in Left128). Sized
        // wsize_pair + MAX_LINE_LEN, which comfortably holds one group plus
        // the 16-bit shift headroom (a group is <= pcnt <= wsize_pair pairs).
        SeqPair *scratch = mmc->seqPairArrayRight128[tid];

        /* --meth-context cpg: the 7-code matrices on the CpG-labelled windows _pre
         * staged (meth_model_mat's matrices for hyp 1 / 0); the kernels' Cpg arm. */
        const bool cpg = meth_cpg_on(opt) != 0;
        auto pwsw_ot = make_kswv(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins,
                                 opt->a, -1*opt->b, nthreads,
                                 maxRefLen, maxQerLen, cpg ? opt->mat7_ot : opt->mat_ot, cpg);
        auto pwsw_ob = make_kswv(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins,
                                 opt->a, -1*opt->b, nthreads,
                                 maxRefLen, maxQerLen, cpg ? opt->mat7_ob : opt->mat_ob, cpg);
        // The batched kernel expresses exactly the matrices mem_opt_fill_meth_mat
        // produces: GENOMIC (one freed cell to +a), NEUTRAL (one freed cell to 0),
        // and COLLAPSED (the conversion cell PLUS its mirror — a symmetric
        // (i,j)/(j,i) pair) — plus, under --meth-context cpg, the 7-code mat7_ot /
        // mat7_ob (one freed cell on the C5 / G6 row, gated per row by the CpG
        // label; kswv::init_meth_cpg). The freed-less x86 tiers never reach here —
        // meth_scoring_batched_expressible() gates this branch on the running
        // tier — so needsScalar() is always false. Guard it at RUNTIME rather
        // than with a bare assert(): under NDEBUG assert is a no-op, which would
        // let a future unsupported matrix run the batched kernel and silently
        // mis-score. Fail loudly instead — this can only fire on a programming
        // error in mem_opt_fill_meth_mat / meth_model_fill_mats (a matrix that is
        // neither a single freed cell nor a mirror pair, or a cpg matrix that is not
        // one gated CpG cell) or a tier gate that drifted out of lockstep
        // with the kswv mat-aware ctor.
        if (pwsw_ot->needsScalar() || pwsw_ob->needsScalar())
            err_fatal(__func__,
                      "meth mate-rescue matrix not expressible by the batched kernel "
                      "(neither a single freed cell nor a collapsed mirror pair)");

        /* Run-constant (rescue_run): the length sort (with --rescue-kmer or pruning) and --meth
         * banding, pass 1 and any pass-0 plans _pre made (rescue_band_meth_on, at a scoring the band
         * kernels take). */
        const rescue_run_t &run = rescue_run(opt);
        const bool meth_sort = run.record_narrow;
        const rb_scoring &meth_band_sc = run.band_sc;
        const bool meth_band = rescue_band_meth_on(opt, run.prunes, true) && meth_band_sc.valid();
        // hyp == 1 -> OT (mat_ot / pwsw_ot); hyp == 0 -> OB (mat_ob / pwsw_ob).
        // -1 (non-meth) cannot occur here: every enqueued pair under meth_mode
        // was tagged with a real hypothesis in mem_matesw_batch_pre. Process
        // each group in the shared scratch buffer one at a time; aln[] is keyed
        // by regid and seqBuf* by idr/idq, so each pair is scored exactly once
        // regardless of grouping.
        int64_t scored = 0;
        for (int hyp = 1; hyp >= 0; --hyp) {
            /* This group's pairs, 8-bit first, length-sorted (--rescue-kmer and exact pruning, as
             * in the non-meth path below: otherwise the narrowed windows sit mixed with full ones
             * inside each SIMD group, paying the scan cost without collecting the saving; like the
             * non-meth sort it covers the whole group, pairs pruning left at full length included
             * (over the hit gate, N); the --meth pruning figures (rescue_prune_cost_ok) are whole
             * runs with it), then the group's banded parents first (keyed by regid, which _pre bound
             * across both groups; _pre plans --meth parents only where rescue_band_meth_on holds, as
             * here). The batch is not created here: one that does not exist yet has no plans. */
            const RescueBandBatch *pb = meth_band ? mmc->rescue_band[tid] : NULL;
            int64_t group_pcnt8 = 0, group_banded = 0;
            /* On x86 a group in which _pre narrowed no window (every job kept its full window: the
             * probe's size gate on long mates, the probe, or the filter's FULL) is scored in enqueue
             * order, as an unpruned run scores it: the sort has nothing to group there, which is
             * nearly every group on 150 bp EM-seq mates. aarch64 keeps the sort, and so does x86 at
             * BWA3_RESCUE_METH_SORT_SKIP=0. Order only: each pair's result is keyed by regid
             * (matesw_order). */
#if defined(__aarch64__)
            const bool group_sort = meth_sort;
#else
            const bool group_sort = meth_sort && (!rescue_meth_sort_skip_enabled()
                                                  || ((mmc->rescue_meth_narrowed[tid] >> hyp) & 1u));
#endif
            const int64_t group_pcnt =
                matesw_order(seqPairArray, pcnt, hyp, group_sort, pb != NULL && pb->has_plans(),
                             [pb](int regid) { return pb->banded(regid); }, scratch,
                             &group_pcnt8, &group_banded);
            scored += group_pcnt;
            if (group_pcnt == 0) continue;

            /* Banding for this group (rescue_band_meth_on): the band kernels score with the group's
             * matrix (rb_scoring::set_matrix), its banded parents come first (above), pass 1
             * follows, and the round-2 / guard fallbacks run through this group's kswv object. */
            RescueBandBatch *gband = NULL;
            if (meth_band) {
                rb_scoring gsc = meth_band_sc;
                gsc.set_matrix(hyp == 1 ? opt->mat_ot : opt->mat_ob);
                gband = &matesw_band(mmc, tid);
                band_reset.b = gband;
                gband->set_scoring(gsc);
            }
            Ikswv *pwsw = (hyp == 1) ? pwsw_ot.get() : pwsw_ob.get();
            mem_sam_pe_batch_run(pwsw, scratch, seqBufRef, seqBufQer,
                                 aln, group_pcnt, group_pcnt8, nthreads, group_banded, gband, gband != NULL);
        }
        // Release-safe invariant guard: the OT/OB partition must cover every
        // enqueued pair. A pair tagged with a hypothesis outside {0,1} would be
        // skipped by both groups, leaving its aln[] entry uninitialized for
        // mem_matesw_batch_post to read. The assert in mem_matesw_batch_pre
        // catches this in normal builds; fail loud under an -DNDEBUG opt-out
        // too rather than emit a silently mis-scored rescue.
        if (scored != pcnt)
            err_fatal(__func__,
                      "batched meth rescue partition missed %ld of %ld pairs "
                      "(a pair carried a hypothesis outside {OT,OB})",
                      (long)(pcnt - scored), (long)pcnt);
        if (pcnt > 0 && getenv("BWAMEM3_ALT_PROJECT_TRACE") != NULL)
            fprintf(stderr, "[alt-project-trace]\tmeth_rescue_batched_jobs=%ld\n", (long)pcnt);
        return 1;
    }

    auto pwsw = make_kswv(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins,
                          opt->a, -1*opt->b, nthreads,
                          maxRefLen, maxQerLen);

    const rescue_run_t &run = rescue_run(opt);
    /* The length sort, then the banded parents first (matesw_order), gathered into Right128
     * (free here, sized like Left128). sort_classify has laid the batch out 8-bit first, so the
     * gather keeps the 8/16-bit split at pcnt8. Left128 keeps the enqueue order: nothing after this
     * reads it in scoring order (results are keyed by regid). The lazy score2 flush
     * (mem_pe_lazy_score2) does read it, by regid, as the staged pass-0 jobs, so it must stay
     * untouched: that holds because `pairs` is Right128 whenever there are banded parents (`part`),
     * which is the only way a score2 can be left pending. */
    RescueBandBatch *pband = band_reset.b;
    const bool part = pband != NULL && pband->has_plans();
    int64_t n_banded = 0;
    SeqPair *pairs = seqPairArray;
    if (run.record_narrow || part) {
        pairs = mmc->seqPairArrayRight128[tid];
        int64_t n8 = 0;
        const int64_t m = matesw_order(seqPairArray, pcnt, MATESW_ANY_HYP, run.record_narrow, part,
                                       [pband](int regid) { return pband->banded(regid); }, pairs,
                                       &n8, &n_banded);
        xassert(m == pcnt && n8 == pcnt8, "mem_sam_pe_batch: pcnt8 disagrees with the batch's 8-bit pair count");
    }

    /* Banded pass 1 beyond the banded parents: needs a scoring the band kernels take (its band bound
     * is derived for any of them) and non-meth (this batch's kswv and band scoring are symmetric;
     * --meth bands both passes per OT/OB group above. This point is also reached under --meth when the
     * batched meth rescue is off, where pruning's
     * length sort above may still run: it changes no result) -- both part of rescue_band_runs,
     * which also keeps BWA3_RESCUE_PRUNE=0 the whole pre-pruning path -- and the banding path (a
     * NEON or AVX2 band kernel; off under BWA3_RESCUE_BAND=0). It does not depend on pruning's
     * cost gate: the pass-1 band comes from the pass-0 result alone. */
    const bool p1_band_any = run.band_runs && rescue_band_enabled();
    if (p1_band_any) band_reset.b = &matesw_band(mmc, tid);   // pass 1 needs a batch even with no plan
    if (band_reset.b) band_reset.b->set_scoring(run.band_sc);
    mem_sam_pe_batch_run(pwsw.get(), pairs, seqBufRef, seqBufQer,
                         aln, pcnt, pcnt8, nthreads, n_banded, band_reset.b, p1_band_any);

#endif

    return 1;
}

struct blind_reprice_ctx_t;
static int mem_pair_decide(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                           const mem_pestat_t pes[4], uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                           int n_pri[2], int z[2], int q_se[2], int *extra_flag_out, int trace,
                           const blind_reprice_ctx_t *rp = NULL);

// mem_meth_blind_pe_prepare's state for mem_meth_blind_pe_run, per thread
static thread_local std::vector<int> t_blind_bound[2];
static thread_local std::vector<mem_alnreg_t> t_blind_regs[2], t_blind_orig[2];
static thread_local std::vector<uint8_t> t_blind_query[2];
static thread_local std::vector<uint8_t> t_blind_repriced[2]; // by original region index

// what mem_meth_blind_reprice needs inside the shadow's pairing decision
struct blind_reprice_ctx_t {
    const mem_opt_t *opt;
    const bntseq_t *bns;
    const uint8_t *pac;
    const bseq1_t *s;
    const mem_meth_blind_pe_t *b;
};

// Read-only per-read inputs borrowed only during the projection shadow call.
struct blind_prepared_query_t {
    const std::vector<int> &pc, &pg;
    const std::vector<uint8_t> &query;
};

/* Projection's column-max approximation, retaining one deterministic winning path
 * per reference column. Start coordinates distinguish a rescued placement (including
 * its prefixes) from another locus; lower-scoring paths hidden by a column winner
 * are not enumerated, just as score2 does not enumerate them. Ties prefer the
 * earliest query start, then reference start, then query end. */
int mem_meth_project_rescue_csub(const mem_opt_t *opt, const mem_alnreg_t *placement,
                                int l_query, const uint8_t *query, int l_ref, const uint8_t *ref,
                                const int8_t *mat, int64_t wrb, int64_t l_pac,
                                bool is_rev, int score, int te)
{
    xassert(l_query >= 0 && l_ref >= 0, "negative projection rescue window length");
    struct cell_t { int score = 0, qb = 0, tb = 0; };
    auto better = [](const cell_t &a, const cell_t &b) {
        return a.score > b.score || (a.score == b.score &&
               (a.qb < b.qb || (a.qb == b.qb && a.tb < b.tb)));
    };
    std::vector<cell_t> h((size_t)l_query + 1), e(h.size());
    int amax = 0;
    for (int k = 0; k < 25; ++k) amax = std::max(amax, (int)mat[k]);
    if (amax <= 0) return placement->csub;
    const int zone = (score + amax - 1) / amax;
    int csub = placement->csub;
    for (int i = 0; i < l_ref; ++i) {
        cell_t diagonal, f, column;
        int qe = 0;
        for (int j = 1; j <= l_query; ++j) {
            const cell_t old = h[j];
            cell_t open = old; open.score -= opt->o_del + opt->e_del;
            e[j].score -= opt->e_del;
            if (better(open, e[j])) e[j] = open;
            open = h[j - 1]; open.score -= opt->o_ins + opt->e_ins;
            f.score -= opt->e_ins;
            if (better(open, f)) f = open;
            cell_t best = diagonal;
            if (diagonal.score == 0) { best.qb = j - 1; best.tb = i; }
            best.score += mat[ref[i] * 5 + query[j - 1]];
            if (better(e[j], best)) best = e[j];
            if (better(f, best)) best = f;
            if (best.score <= 0) best = {};
            h[j] = best;
            diagonal = old;
            if (better(best, column)) { column = best; qe = j; }
        }
        if (column.score <= 0 || column.score < opt->min_seed_len * opt->a
            || (i >= te - zone && i <= te + zone))
            continue;
        mem_alnreg_t candidate = *placement;
        candidate.qb = is_rev ? l_query - qe : column.qb;
        candidate.qe = is_rev ? l_query - column.qb : qe;
        candidate.rb = is_rev ? 2 * l_pac - (wrb + i + 1) : wrb + column.tb;
        candidate.re = is_rev ? 2 * l_pac - (wrb + column.tb) : wrb + i + 1;
        if (!mem_alt_same_locus(opt, placement, &candidate))
            csub = std::max(csub, column.score);
    }
    return csub;
}

/* --meth-mapq conversion-blind: reprice the csub of a shadow region x of end `end` that mate rescue
 * added. Its csub is the rescue window's second-best score (ksw_align2's score2: the best column
 * maximum ending outside te +- ceil(score / max) of the window's best end te), under genomic
 * scoring; with the mirror cell free that alternative can score higher. The window is aligned
 * again with the mirror cell free, and with Z the genomic best's zone: when the free best ends
 * outside Z, an alternative overtook it and csub becomes its score; when the free best ends in Z
 * and its second best outside, csub becomes that; otherwise (Z moved, an artifact of the zone)
 * csub is kept. csub only rises, so the MAPQ only falls.
 *
 * Every such region whose mate has a mirror-able base (C, or G, as the window's matrix sees it) is
 * aligned again: a skip bounded by the genomic score2 is not safe, since its adjacent-column merge
 * can drop a column outside Z for a higher neighbour inside it, which freeing the mirror cell can
 * then overtake. Under --rescue-kmer the window is the K-mer band the genomic SW ran on, not the
 * whole rescue window: csub holds no competitor from outside the band, so counting one here would
 * cap a mate that kept a C, which reaches this shadow, and not its fully converted twin, which
 * has no region that can gain and so is never repriced. Projection reprices every accepted copy
 * eagerly with explicit provenance, first rescoring the rescue itself and then excluding
 * same-locus column winners (including prefixes). This remains a column-max approximation,
 * not a search over every distinct start. The ordinary route retains its lazy index adapter. */
static void mem_meth_blind_reprice_prov(const mem_opt_t *opt, const bntseq_t *bns,
                                        const uint8_t *pac, const bseq1_t *s,
                                        const blind_rescue_prov_t *pv, mem_alnreg_t *x,
                                        const blind_prepared_query_t *prepared = NULL)
{
    const int l_ms = s->l_seq;
    // the mirror cell's read base as the window's matrix sees the oriented mate: C (hyp 1) or G;
    // on the forward read, its complement when the mate is reverse-complemented
    const int mb = pv->hyp ? 1 : 2, fb = pv->is_rev ? 3 - mb : mb;
    bool any_mirror = false;
    if (prepared) {
        xassert(l_ms >= 0 && prepared->query.size() == (size_t) l_ms
                && prepared->pc.size() == prepared->query.size() + 1
                && prepared->pg.size() == prepared->pc.size(),
                "rescue repricing requires prepared original-read arrays");
        any_mirror = (fb == 1 ? prepared->pc : prepared->pg).back() != 0;
    } else {
        for (int i = 0; i < l_ms && !any_mirror; ++i) any_mirror = nst_nt4_decode((unsigned char)s->meth_orig_seq[i], 4) == fb;
    }
    if (!any_mirror) return;
    const int minsc = opt->min_seed_len * opt->a;
    int m = 5;
    const int8_t *gen = meth_model_mat(opt, pv->hyp, &m);
    if (m != 5) return; // --meth-context cpg: refused with em-seq, so never here
    int8_t mf[25];
    memcpy(mf, gen, sizeof mf);
    mf[(pv->hyp ? 3 : 0) * 5 + mb] = (int8_t)opt->a; // ref T x read C, or ref A x read G
    int amax = 0;
    for (int i = 0; i < 25; ++i) amax = std::max(amax, (int)mf[i]);
    if (amax <= 0) return;
    static thread_local std::vector<uint8_t> ref, fwd, qry;
    const int64_t wl = pv->wre - pv->wrb;
    if (wl <= 0) return;
    ref.resize((size_t)wl);
    int64_t got = 0;
    bns_get_seq_into(bns->l_pac, pac, pv->wrb, pv->wre, ref.data(), &got);
    if (got != wl) return;
    const uint8_t *forward = NULL;
    if (prepared) forward = prepared->query.data();
    else {
        fwd.resize((size_t)l_ms);
        for (int i = 0; i < l_ms; ++i) fwd[i] = nst_nt4_decode((unsigned char)s->meth_orig_seq[i], 4);
        forward = fwd.data();
    }
    qry.resize((size_t)l_ms);
    matesw_orient(forward, l_ms, pv->is_rev, qry.data());
    const int u8_shift = matesw_u8_shift_for(opt, opt->mat), u8_qmax = matesw_u8_qmax_for(opt, opt->mat);
    const int xtra = KSW_XSUBO | (matesw_use_u8(l_ms, u8_qmax, u8_shift) ? KSW_XBYTE : 0) | minsc;
    if (prepared) {
        x->csub = mem_meth_project_rescue_csub(opt, x, l_ms, qry.data(), (int)wl, ref.data(), mf,
                                               pv->wrb, bns->l_pac, pv->is_rev, pv->score, pv->te);
        return;
    }
    const kswr_t r = ksw_align2(l_ms, qry.data(), (int)wl, ref.data(), 5, mf, opt->o_del, opt->e_del,
                                opt->o_ins, opt->e_ins, xtra, 0);
    const int zw = (pv->score + amax - 1) / amax;
    auto outside = [&](int te) { return te < pv->te - zw || te > pv->te + zw; };
    int csub = x->csub;
    if (r.score > 0 && outside(r.te)) csub = std::max(csub, r.score);
    else if (r.score2 > 0 && outside(r.te2)) csub = std::max(csub, r.score2);
    x->csub = csub;
}

// Original-index/coordinate lookup is retained only for the nonprojection route.
static void mem_meth_blind_reprice(const blind_reprice_ctx_t *rp, int end, mem_alnreg_t *x)
{
    const mem_opt_t *opt = rp->opt;
    const int k = x->dedup_re_rank;
    std::vector<uint8_t> &done = t_blind_repriced[end];
    if (k < 0 || (size_t)k >= done.size() || done[k]) return;
    done[k] = 1;
    const mem_alnreg_t *o = &rp->b->orig[end][k];
    const blind_rescue_prov_t *pv = NULL;
    for (const blind_rescue_prov_t &e : t_rescue_prov[end])
        if (e.rid == o->rid && e.rb == o->rb && e.re == o->re && e.qb == o->qb && e.qe == o->qe) { pv = &e; break; }
    if (pv == NULL) return;
    const bseq1_t *s = &rp->s[end];
    mem_meth_blind_reprice_prov(opt, rp->bns, rp->pac, s, pv, x);
}

/* --meth-mapq conversion-blind's shadow, in two steps around the real decision.
 * mem_meth_blind_pe_prepare, on the regions after mate rescue: when some region of either end can
 * gain from a free mirror cell (mem_meth_blind_bound > 0), copies both ends' regions and returns
 * 1; else 0 (also when both ends are longer than --meth-mapq-max-len: the whole pair is then left
 * uncapped).
 * mem_meth_blind_pe_run then rescores every copy that can gain (mem_meth_blind_rescore) and runs
 * the same pairing decision on them (b->on = 1). No competitor is pruned by its score, as the
 * single-end shadow does: the pairing MAPQ counts the pairs near the second-best pair (n_sub),
 * which can lie any distance below the pair chosen, so a region out of range on its own can still
 * move it. */
static int mem_meth_blind_pe_prepare(const mem_opt_t *opt, const bntseq_t *bns, const bseq1_t s[2],
                                     const mem_alnreg_v a[2], mem_meth_blind_pe_t *b)
{
    b->on = b->paired = b->placement_matching = 0;
    if (!meth_mapq_conversion_blind(opt) || s[0].meth_orig_seq == NULL || s[1].meth_orig_seq == NULL
        || !meth_mapq_blind_len(opt, s[0].l_seq < s[1].l_seq ? s[0].l_seq : s[1].l_seq))
        return 0;
    static thread_local std::vector<int> pc, pg;
    bool any = false;
    for (int i = 0; i < 2; ++i) {
        const int n = (int)a[i].n;
        std::vector<int> &bound = t_blind_bound[i];
        bound.assign(n, 0);
        if (n == 0) continue;
        mem_meth_blind_prefix(s[i].meth_orig_seq, s[i].l_seq, &pc, &pg, &t_blind_query[i]);
        for (int k = 0; k < n; ++k) {
            bound[k] = mem_meth_blind_bound(opt, bns, pc, pg, &a[i].a[k]);
            if (bound[k] > 0) any = true;
        }
    }
    if (!any) return 0;
    for (int i = 0; i < 2; ++i) {
        t_blind_regs[i].clear(); t_blind_orig[i].clear();
        if (a[i].n) {
            t_blind_regs[i].assign(a[i].a, a[i].a + a[i].n);
            t_blind_orig[i].assign(a[i].a, a[i].a + a[i].n);
        }
        for (size_t k = 0; k < a[i].n; ++k) {
            t_blind_regs[i][k].sub_n = 0;               // mem_mark_primary_se counts it up from 0
            t_blind_regs[i][k].dedup_re_rank = (int)k; // its region in b->orig[i]
        }
        t_blind_repriced[i].assign(a[i].n, 0);
        b->orig[i] = t_blind_orig[i].data();
        b->a[i].n = b->a[i].m = a[i].n;
        b->a[i].a = t_blind_regs[i].data();
        b->a[i].capped_w = a[i].capped_w;
    }
    return 1;
}

static void mem_meth_blind_pe_run(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                                  const mem_pestat_t pes[4], uint64_t id, bseq1_t s[2],
                                  mem_meth_blind_pe_t *b)
{
    for (int i = 0; i < 2; ++i) {
        std::vector<mem_alnreg_t> &c = t_blind_regs[i];
        const std::vector<int> &bound = t_blind_bound[i];
        for (size_t k = 0; k < c.size() && k < bound.size(); ++k)
            if (bound[k] > 0) mem_meth_blind_rescore(opt, bns, pac, s[i].l_seq, t_blind_query[i].data(), &c[k]);
    }
    const blind_reprice_ctx_t rp = { opt, bns, pac, s, b };
    int extra_flag;
    b->paired = mem_pair_decide(opt, bns, pac, pes, id, s, b->a, b->n_pri, b->z, b->q, &extra_flag, 0, &rp);
    // the regions mem_meth_blind_pe_cap may take a single-end MAPQ from
    for (int i = 0; i < 2; ++i)
        for (size_t k = 0; k < b->a[i].n; ++k)
            if (b->a[i].a[k].secondary < 0) mem_meth_blind_reprice(&rp, i, &b->a[i].a[k]);
    b->on = 1;
}

/* Build both ends from source-space entries, then append accepted real rescues
 * unprojected. No real anchors, insert model or discovery work is replayed. */
static void mem_meth_project_pe_run(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                                     const mem_pestat_t pes[4], uint64_t id, bseq1_t s[2],
                                     const mem_alnreg_v sources[2],
                                     const std::vector<mem_alnreg_t> entry[2],
                                     const int entry_capped_w[2], mem_meth_blind_pe_t *b)
{
    for (int end = 0; end < 2; ++end) {
        auto &shadow = t_blind_regs[end];
        int capped_w = entry_capped_w[end];
        std::vector<int> pc, pg;
        mem_meth_blind_prefix(s[end].meth_orig_seq, s[end].l_seq, &pc, &pg, &t_blind_query[end]);
        const blind_prepared_query_t prepared{pc, pg, t_blind_query[end]};
        if (sources[end].a) {
            mem_meth_project_regions_prepared(opt, bns, pac, s[end].l_seq, &sources[end],
                                              pc, pg, t_blind_query[end], &shadow);
            capped_w = sources[end].capped_w;
        } else {
            shadow = entry[end];
            for (auto &r : shadow)
                if (mem_meth_blind_bound(opt, bns, pc, pg, &r) > 0)
                    mem_meth_blind_rescore(opt, bns, pac, s[end].l_seq, t_blind_query[end].data(), &r);
        }
        // Every accepted real rescue is already on its final coordinate path.
        // Reprice with its OWN window before dedup can destroy that identity.
        xassert(t_rescue_prov_reg[end].size() == t_rescue_prov[end].size(),
                "projection rescue copy/provenance mismatch");
        for (size_t k = 0; k < t_rescue_prov_reg[end].size(); ++k) {
            mem_alnreg_t r = t_rescue_prov_reg[end][k];
            if (mem_meth_blind_bound(opt, bns, pc, pg, &r) > 0)
                mem_meth_blind_rescore(opt, bns, pac, s[end].l_seq, t_blind_query[end].data(), &r);
            mem_meth_blind_reprice_prov(opt, bns, pac, &s[end], &t_rescue_prov[end][k], &r, &prepared);
            shadow.push_back(r); // never project a rescue a second time
        }
        for (auto &r : shadow) r.sub_n = 0;
        shadow.resize(mem_sort_dedup_patch(opt, NULL, NULL, NULL, (int)shadow.size(), shadow.data()));
        b->a[end] = {shadow.size(), shadow.size(), shadow.data(), capped_w};
    }
    int shadow_flag;
    b->paired = mem_pair_decide(opt, bns, pac, pes, id, s, b->a, b->n_pri,
                                     b->z, b->q, &shadow_flag, 0);
    b->placement_matching = b->on = 1;
}

/* The cap for an end emitted at region L: 255 when the shadow did not run; when it paired (and
 * pair is set), its MAPQ for that end if it chose the same region, else 0; otherwise the MAPQ the
 * shadow writes for that region (mem_meth_blind_emitted_mapq when it did not pair). Projection
 * uses shared locus matching and caps absent or secondary-only placements at 0; only the
 * original-index route keeps its absent=255 policy. */
static int meth_blind_pe_cap(const mem_opt_t *opt, const mem_meth_blind_pe_t *b, int end,
                             const mem_alnreg_t *L, bool pair, uint8_t *placement_matched = NULL)
{
    if (placement_matched) *placement_matched = 0;
    if (b == NULL || !b->on) return 255;
    if (b->placement_matching) {
        if (pair && b->paired) {
            const bool matched = mem_alt_same_locus(opt, L, &b->a[end].a[b->z[end]]) != 0;
            if (placement_matched) *placement_matched = matched;
            return matched ? b->q[end] : 0;
        }
        int cap = 60;
        bool matched = false;
        for (size_t k = 0; k < b->a[end].n; ++k) {
            const mem_alnreg_t *x = &b->a[end].a[k];
            if (x->secondary >= 0 || !mem_reg2sam_emits_region(opt, &b->a[end], (int)k)
                || (b->paired && x->is_alt
                    && (int)k != mem_pe_alt_slot(opt, &b->a[end], b->n_pri[end]))
                || !mem_alt_same_locus(opt, L, x)) continue;
            matched = true;
            /* An unpaired shadow writes each end as the SE emitter does, lowering a supplementary
             * record's MAPQ; a paired one writes its ALT record at its single-end MAPQ, zeroed
             * under --supp-rep-hard-cap once its chain is repetitive. */
            int q;
            if (!b->paired) q = mem_meth_blind_emitted_mapq(opt, &b->a[end], (int)k);
            else if ((int)k != b->z[end] && opt->supp_rep_hard_cap > 0
                     && x->chain_n_hits >= opt->supp_rep_hard_cap) q = 0;
            else q = mem_approx_mapq_se(opt, x);
            cap = std::min(cap, q);
        }
        if (placement_matched) *placement_matched = matched;
        return matched ? cap : 0;
    }
    auto same = [L, b, end](const mem_alnreg_t *s) {
        const mem_alnreg_t *x = &b->orig[end][s->dedup_re_rank]; // where the real decision has it
        return x->rid == L->rid && x->rb == L->rb && x->re == L->re && x->qb == L->qb && x->qe == L->qe;
    };
    if (pair && b->paired) return same(&b->a[end].a[b->z[end]]) ? b->q[end] : 0;
    for (size_t k = 0; k < b->a[end].n; ++k) {
        const mem_alnreg_t *x = &b->a[end].a[k];
        if (!same(x)) continue;
        if (x->secondary >= 0) return 0;
        /* The MAPQ the shadow writes for the region: as the SE emitter when it did not pair (a
         * supplementary record's lowered one; a region below -T it does not write keeps its
         * single-end MAPQ), else its ALT record's single-end MAPQ, zeroed under
         * --supp-rep-hard-cap once its chain is repetitive, as mem_pe_emit writes it. A paired
         * shadow writes only one ALT record (mem_pe_alt_slot); any other region keeps its
         * single-end MAPQ. */
        if (!b->paired)
            return mem_reg2sam_emits_region(opt, &b->a[end], (int)k)
                       ? mem_meth_blind_emitted_mapq(opt, &b->a[end], (int)k)
                       : mem_approx_mapq_se(opt, x);
        if ((int)k == mem_pe_alt_slot(opt, &b->a[end], b->n_pri[end]) && opt->supp_rep_hard_cap > 0
            && x->chain_n_hits >= opt->supp_rep_hard_cap) return 0;
        return mem_approx_mapq_se(opt, x);
    }
    return 255;
}

int mem_meth_blind_pe_cap(const mem_opt_t *opt, const mem_meth_blind_pe_t *b, int end,
                          const mem_alnreg_t *real, bool pair)
{
    return meth_blind_pe_cap(opt, b, end, real, pair);
}

/* The pairing decision on an end pair's regions after mate rescue: mem_mark_primary_se, PRIMARY5,
 * mem_seed_capped_sub, mem_pair, is_multi and the q_pe/q_se recombination. Returns 1 when the
 * ends are paired (z[] and q_se[] set, *extra_flag_out carrying 0x2 iff the paired alignment is
 * preferred), else 0 (only n_pri[] valid, *extra_flag_out 0x1). trace: write the --alt-project
 * trace (the real decision; --meth-mapq's shadow decision passes 0). */
static int mem_pair_decide(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                           const mem_pestat_t pes[4], uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                           int n_pri[2], int z[2], int q_se[2], int *extra_flag_out, int trace,
                           const blind_reprice_ctx_t *rp)
{
    extern int mem_mark_primary_se(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id);
    extern void mem_seed_capped_sub(mem_alnreg_v *a, int match_a);
    extern int mem_approx_mapq_se(const mem_opt_t *opt, const mem_alnreg_t *a);
    int i, j, o, subo, n_sub, extra_flag = 1;
    n_pri[0] = mem_mark_primary_se(opt, a[0].n, a[0].a, id<<1|0);
    n_pri[1] = mem_mark_primary_se(opt, a[1].n, a[1].a, id<<1|1);

    #if V17
    if (opt->flag & MEM_F_PRIMARY5) {
        mem_reorder_primary5(opt->T, &a[0]);
        mem_reorder_primary5(opt->T, &a[1]);
    }
    #endif

    /* --extend-csub: seed each end's primary competitor score from the chains the
     * cap/gate dropped, before pairing/MAPQ below reads csub. No-op when off. */
    mem_seed_capped_sub(&a[0], opt->a);
    mem_seed_capped_sub(&a[1], opt->a);

    if (trace && opt->alt_lift)
        for (int end = 0; end < 2; ++end)
            mem_alt_trace_pair(bns, "paired_input", s[end].name, s[end].id,
                               (int) a[end].n, a[end].a, n_pri[end], -2);

    if (opt->flag & MEM_F_NOPAIRING) { *extra_flag_out = extra_flag; return 0; }

    // pairing single-end hits
    if (!(n_pri[0] && n_pri[1] &&
          (o = mem_pair(opt, bns, pac, pes, s, a, id, &subo, &n_sub, z, n_pri)) > 0)) {
        *extra_flag_out = extra_flag;
        return 0;
    }

    int is_multi[2], q_pe;
    int64_t score_un;
    // check if an end has multiple hits even after mate-SW
    for (i = 0; i < 2; ++i) {
        for (j = 1; j < n_pri[i]; ++j)
            if (a[i].a[j].secondary < 0 && a[i].a[j].score >= opt->T) break;
        is_multi[i] = j < n_pri[i]? 1 : 0;
    }
    if (is_multi[0] || is_multi[1]) { *extra_flag_out = extra_flag; return 0; } // TODO: in rare cases, the true hit may be long but with low score

    // compute mapQ for the best SE hit
    // The unpaired alternative can exceed the saturated pair score. Keep it
    // wide so that overflow cannot turn an inferior pair into a proper pair.
    score_un = (int64_t)a[0].a[0].score + a[1].a[0].score - opt->pen_unpaired;
    int64_t subo_wide = subo > score_un? subo : score_un;
    if (opt->extend_csub) { int fl = mem_capped_pair_subo(a, z, o); if (fl > subo_wide) subo_wide = fl; }
    {
        /* Meth PE MAPQ hardening (dragmap-style, cf. minibwa r404): fold each
         * end's SECOND-best single-end hit into the pair MAPQ so a repeat on
         * either end deflates confidence even when one paired alignment looks
         * clean. Meth-gated so non-meth PE MAPQ is byte-identical. */
        int64_t qdiff = (int64_t)o - subo_wide;
        if (opt->meth_mode) {
            int se2_0 = (n_pri[0] > 1) ? a[0].a[1].score : 0;
            int se2_1 = (n_pri[1] > 1) ? a[1].a[1].score : 0;
            int64_t cap = (int64_t)o + 4LL * opt->a - ((int64_t)se2_0 + se2_1);
            if (qdiff > cap) qdiff = cap;
        }
        if (qdiff < 0) qdiff = 0;
        q_pe = raw_mapq(qdiff, opt->a);
    }

    if (n_sub > 0) q_pe -= (int)(4.343 * bwa_log_int((int64_t)n_sub + 1) + .499);  /* = log((double)n_sub + 1.) */
    if (q_pe < 0) q_pe = 0;
    if (q_pe > 60) q_pe = 60;

    q_pe = (int)(q_pe * (1. - .5 * (a[0].a[0].frac_rep + a[1].a[0].frac_rep)) + .499);

    // the following assumes no split hits
    if (o > score_un) { // paired alignment is preferred
        mem_alnreg_t *c[2];
        c[0] = &a[0].a[z[0]]; c[1] = &a[1].a[z[1]];
        for (i = 0; i < 2; ++i) {
            if (c[i]->secondary >= 0)
                c[i]->sub = a[i].a[c[i]->secondary].score, c[i]->secondary = -2;
            if (rp) mem_meth_blind_reprice(rp, i, c[i]); // the shadow: reprice a rescued csub
            q_se[i] = mem_approx_mapq_se(opt, c[i]);
        }

        q_se[0] = q_se[0] > q_pe? q_se[0] : q_pe < q_se[0] + 40? q_pe : q_se[0] + 40;
        q_se[1] = q_se[1] > q_pe? q_se[1] : q_pe < q_se[1] + 40? q_pe : q_se[1] + 40;
        extra_flag |= 2;

        // cap at the tandem repeat score
        for (i = 0; i < 2; ++i) {
            const int cap = raw_mapq((int64_t)c[i]->score - mem_csub(c[i]), opt->a);
            q_se[i] = q_se[i] < cap? q_se[i] : cap;
        }
        q_se[0] = q_se[0] > 0? q_se[0] : 0;
        q_se[1] = q_se[1] > 0? q_se[1] : 0;

    } else { // the unpaired alignment is preferred
        z[0] = z[1] = 0;
        if (rp) mem_meth_blind_reprice(rp, 0, &a[0].a[0]), mem_meth_blind_reprice(rp, 1, &a[1].a[0]);
        q_se[0] = mem_approx_mapq_se(opt, &a[0].a[0]);
        q_se[1] = mem_approx_mapq_se(opt, &a[1].a[0]);

    }
    /* Experimental confidence-only guard: preserve every projected locus for
     * pair selection, then subtract the requested margin from the pair's score
     * advantage. Cap both ends so SE/PE recombination cannot undo the guard. */
    if (opt->alt_lift && opt->alt_project_pair_gap && opt->alt_project_min_gap > 0
        && o > score_un && (a[0].a[z[0]].alt_bw || a[1].a[z[1]].alt_bw)) {
        const int64_t margin = (int64_t) opt->alt_project_min_gap * opt->a;
        const int64_t advantage = std::max((int64_t) 0, (int64_t) o - subo_wide - margin);
        const int cap = std::min(60, raw_mapq(advantage, opt->a));
        q_se[0] = std::min(q_se[0], cap);
        q_se[1] = std::min(q_se[1], cap);
    }
    *extra_flag_out = extra_flag;
    return 1;
}

/* --alt-project under --meth-mapq conversion-blind: what the rescue half (mem_pe_rescue_apply)
 * hands the pairing half (mem_pe_pair_finish) for the paired source shadow
 * (mem_meth_project_pe_run): whether this pair runs it, and each end's entry capped weight. An
 * ALT-free end's entry regions are kept in t_project_entry. */
struct mem_meth_project_pe_ctx_t {
    bool projection = false;
    int capped_w[2] = {0, 0};
};
static thread_local std::vector<mem_alnreg_t> t_project_entry[2];

/* The rescue half of mem_sam_pe_batch_post and mem_pair_resolve_batch_post: mate rescue over the batched kswv results into
 * a[] (and its dedup). Returns the mate-rescue hit count. With blind (--meth-mapq
 * conversion-blind), mem_matesw_batch_post also records each rescued region's provenance; with
 * sources (adjacent preprojection snapshots, parallel to a[2]) it also fills pctx and captures
 * each accepted rescue region for the paired source shadow. */
static int mem_pe_rescue_apply(const mem_opt_t *opt, const bntseq_t *bns,
                               const uint8_t *pac, const mem_pestat_t pes[4],
                               uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                               kswr_t **myaln, mem_cache *mmc, int32_t &gcnt, int tid,
                               mem_meth_blind_pe_t *blind, const mem_alnreg_v *sources,
                               mem_meth_project_pe_ctx_t *pctx)
{
    (void)id;
    const bool eligible = meth_mapq_conversion_blind(opt)
        && meth_mapq_blind_len(opt, std::min(s[0].l_seq, s[1].l_seq));
    const bool snapshotted = meth_mapq_conversion_blind(opt) && sources && (sources[0].a || sources[1].a);
    const bool projection = eligible && snapshotted;
    xassert(!projection || (blind && s[0].meth_orig_seq && s[1].meth_orig_seq),
            "projection pair requires a consumed shadow state and original reads");
    if (blind) *blind = {};
    if (eligible && opt->alt_lift)
        for (int end = 0; end < 2; ++end)
            if (sources == NULL || sources[end].a == NULL)
                for (size_t k = 0; k < a[end].n; ++k)
                    xassert(a[end].a[k].alt_bw == 0 && !a[end].a[k].is_alt,
                            "eligible ALT pair is missing its source snapshot");
    #if MATE_SORT
    extern void sort_alnreg_re(int n, mem_alnreg_t* a);
    extern void sort_alnreg_score(int n, mem_alnreg_t* a);
    /* D3 (--meth, PR-6): dedup-only call (query = 0, no patch SW) — matrix
     * unused, opt->mat default correct; asymmetric scoring is in
     * mem_matesw_batch_post's scalar fallback. */
    #endif

    int32_t *gar = (int32_t*) mmc->seqPairArrayAux[tid];

    int n = 0, i, j;

    // An ALT-free end still needs SOURCE repricing, before real rescue can dedup it.
    pctx->projection = projection;
    for (int end = 0; end < 2; ++end) {
        pctx->capped_w[end] = a[end].capped_w;
        t_project_entry[end].clear();
        if (projection && !sources[end].a && a[end].n)
            t_project_entry[end].assign(a[end].a, a[end].a + a[end].n);
    }

    // --meth-mapq conversion-blind: record where rescued regions came from (mem_meth_blind_reprice)
    t_rescue_prov[0].clear(), t_rescue_prov[1].clear();
    t_rescue_prov_reg[0].clear(), t_rescue_prov_reg[1].clear();
    t_rescue_prov_reg_on = projection;
    t_rescue_prov_on = blind != NULL && meth_mapq_conversion_blind(opt)
                       && meth_mapq_blind_len(opt, s[0].l_seq < s[1].l_seq ? s[0].l_seq : s[1].l_seq);

    if (!(opt->flag & MEM_F_NO_RESCUE)) { // then perform SW for the best alignment
        #if MATE_SORT
        mem_alnreg_v b[2];
        kv_init(b[0]); kv_init(b[1]);
        for (i = 0; i < 2; ++i)
            for (j = 0; j < a[i].n; ++j)
                if (a[i].a[j].score >= a[i].a[0].score  - opt->pen_unpaired)
                    kv_push(mem_alnreg_t, b[i], a[i].a[j]);

        for (i = 0; i < 2; ++i) {
            sort_alnreg_re(a[!i].n, a[!i].a);
            int val = 0, swcount = 0;
            for (j = 0; j < b[i].n && j < opt->max_matesw; ++j) {
                /* D3 (--meth): original mate bases (ms_orig). rmat is vestigial —
                 * under --meth `mat` is consulted on neither path: the batched
                 * kswv result was scored in-kernel via the per-pair sp.meth_hyp
                 * (set in mem_matesw_batch_pre), and the scalar index==-1 fallback
                 * derives its matrix from the mate's own read# chemistry
                 * (mate_meth_ot ^ is_rev). So rmat is dead code under --meth. */
                const char  *ms_orig = opt->meth_mode ? s[!i].meth_orig_seq : NULL;
                const int8_t *rmat    = opt->meth_mode
                    ? mem_opt_meth_mat(opt, !b[i].a[j].meth_hypothesis) : NULL;
                val = mem_matesw_batch_post(opt, bns, pac, pes, &b[i].a[j],
                                                s[!i].l_seq, (uint8_t*)s[!i].seq,
                                                &a[!i], myaln, gcnt, gar, mmc, tid,
                                                ms_orig, rmat, opt->meth_mode ? i : -1);
                n += val;
                swcount += val;
                gcnt += 4;
            }
            if (swcount > 0) {
                mem_alnreg_v* ma = &a[!i];
                ma->n = mem_sort_dedup_patch(opt, 0, 0, 0, ma->n, ma->a);
            }
            else {
                sort_alnreg_score(a[!i].n, a[!i].a);
            }
        }
        free(b[0].a); free(b[1].a);
        #else
        /* Each read's anchors are its regions as they were before any rescue of this pair
         * (matesw_anchors, the same ones the pre half visited). Read 0's are read where they lie:
         * its loop changes only a[1]. Read 1's loop runs after that, so its anchors are copied out
         * of a[1] first, but only once a call of read 0's loop can change a[1]: a call whose skip
         * set is known to be all four orientations returns before it touches the list, and that is
         * every call of most pairs (a consistent pair needs no rescue), which then copy nothing. */
        static thread_local std::vector<int32_t> anchors[2];
        static thread_local std::vector<mem_alnreg_t> anchors1_copy;
        matesw_anchors(opt, &a[0], anchors[0]);
        matesw_anchors(opt, &a[1], anchors[1]);
        bool copied1 = false;
        for (i = 0; i < 2; ++i) {
            /* a[!i] is modified only by the calls below, so one state tracks it
             * across them (see mem_matesw_batch_post). It starts unknown: the
             * array as the extension stage left it is not known to be a fixed point. */
            mem_rescue_dedup_state_t ma_dedup_state = MEM_RESCUE_DEDUP_STATE_INIT;
            /* a[!i] is still the list mem_sam_pe_batch_pre scanned (nothing between the halves
             * touches a[], and b[] and the loop bounds are the same, so anchor gcnt / 4 is the
             * same anchor) until a call returns nonzero: only such a call inserts into or dedups
             * a[!i]. Until then the anchor's skip set is the one _pre recorded
             * (BWA3_RESCUE_SKIP_REUSE=0 scans instead). */
            bool ma_unchanged = rescue_skip_reuse_enabled();
            /* Once a call has changed a[!i], the later anchors' skip sets come from a sorted copy
             * of a[!i]'s rb values (rescue_rb_index.h) instead of a scan, when enough anchors are
             * left against a long enough list (POST_RB_INDEX_MIN_*). The copy is built after the
             * first nonzero return and brought up to date after every later call: the rb values the
             * call pushed are added, and when the call's dedup also dropped a region the copy is
             * discarded and the remaining anchors scan. BWA3_RESCUE_POST_RB_INDEX=0 always scans. */
            const size_t n_anchor = anchors[i].size();
            static thread_local rescue_rb_index post_rb;
            post_rb.drop();
            const bool st = g_rescue_prune_stats.on;
            mem_rescue_pushed_rb_t pushed_rb;
            for (j = 0; j < (int)n_anchor; ++j) {
                int known_skip = ma_unchanged && (gcnt >> 2) < mmc->rescue_skip_set_cap[tid]
                               ? (int)mmc->rescue_skip_set[tid][gcnt >> 2] : -1;
                if (i == 0 && !copied1 && known_skip != 15) {   // this call may change a[1]
                    anchors1_copy.resize(anchors[1].size());
                    for (size_t k = 0; k < anchors[1].size(); ++k) anchors1_copy[k] = a[1].a[anchors[1][k]];
                    copied1 = true;
                }
                const mem_alnreg_t *anchor = i == 1 && copied1 ? &anchors1_copy[j] : &a[i].a[anchors[i][j]];
                /* D3 (--meth, PR-6, B3): see MATE_SORT branch above. */
                const char  *ms_orig = opt->meth_mode ? s[!i].meth_orig_seq : NULL;
                const int8_t *rmat    = opt->meth_mode
                    ? mem_opt_meth_mat(opt, !anchor->meth_hypothesis) : NULL;
                if (post_rb.live) {
                    mem_matesw_skip_query_t q;
                    mem_matesw_skip_query_init(bns->l_pac, anchor->rb, pes, &q);
                    known_skip = (int)post_rb.probe(&q);
                    if (st) ++t_rescue_prune_stats.post_rb_probes;
                }
                const size_t n_before = a[!i].n;
                int val = mem_matesw_batch_post(opt, bns, pac, pes, anchor,
                                                s[!i].l_seq, (uint8_t*)s[!i].seq,
                                                &a[!i], myaln, gcnt, gar, mmc, tid,
                                                ms_orig, rmat, opt->meth_mode ? i : -1,
                                                &ma_dedup_state, known_skip, &pushed_rb);
                if (post_rb.live) {
                    if (!post_rb.update(n_before, a[!i].n, pushed_rb) && st)
                        ++t_rescue_prune_stats.post_rb_drops;
                } else if (val && ma_unchanged) {
                    ma_unchanged = false;
                    if (n_anchor - (size_t)j - 1 >= POST_RB_INDEX_MIN_ANCHORS
                        && a[!i].n >= POST_RB_INDEX_MIN_REGS && post_rb_index_enabled()) {
                        post_rb.build(a[!i].a, a[!i].n);
                        if (st) ++t_rescue_prune_stats.post_rb_builds;
                    }
                }
#ifdef BWA_MEM3_DEBUG_RESCUE_SKIP_XCHECK
                xassert(!post_rb.live || post_rb.matches(a[!i].a, a[!i].n),
                        "rescue _post rb index disagrees with the mate list");
#endif
                n += val;
                gcnt += 4;
            }
            /* Put the hits appended without a dedup in by-score order (mem_rescue_list_insert). */
            mem_rescue_list_finish(&a[!i], &ma_dedup_state);
        }
        #endif
    }
    t_rescue_prov_on = t_rescue_prov_reg_on = false; // capture only during this pair's real rescue
    if (snapshotted) mem_meth_project_record_rescues(t_rescue_prov_reg[0].size() + t_rescue_prov_reg[1].size());

    return n;
}

/* The pairing half of mem_sam_pe_batch_post and mem_pair_resolve_batch_post, on a[] as the rescue half left it: the
 * pairing decision (mem_pair_decide: primary marking, PRIMARY5, mem_seed_capped_sub, mem_pair, is_multi,
 * q_pe / q_se), --meth-mapq conversion-blind's shadow of it when blind is set, and the secondary_all
 * switch. Same out-param contract. */
static void mem_pe_pair_finish(const mem_opt_t *opt, const bntseq_t *bns,
                               const uint8_t *pac, const mem_pestat_t pes[4],
                               uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                               int n_pri[2], int z[2], int q_se[2],
                               int *extra_flag_out, int *paired_out, mem_meth_blind_pe_t *blind,
                               const mem_alnreg_v *sources, const mem_meth_project_pe_ctx_t *pctx)
{
    extern int mem_approx_mapq_se(const mem_opt_t *opt, const mem_alnreg_t *a);
    int i, j, extra_flag = 1;
    const bool projection = pctx && pctx->projection;

    *paired_out = 0;
    *extra_flag_out = extra_flag;
    /* --meth-mapq conversion-blind: copies of the regions as the decision below receives them (it
     * sorts them), when a region could gain from a free mirror cell, for the same decision on them
     * rescored (mem_meth_blind_pe_run), which runs only when a record the real decision would emit
     * has a MAPQ above 0 to cap. */
    const int prepared = projection ? 1 : blind ? mem_meth_blind_pe_prepare(opt, bns, s, a, blind) : 0;
    const int paired = mem_pair_decide(opt, bns, pac, pes, id, s, a, n_pri, z, q_se, &extra_flag, 1);
    if (prepared) {
        bool any_mapq = false;
        for (i = 0; i < 2 && !any_mapq; ++i) {
            if (paired) {
                // the pair's region, and the end's ALT record (emitted at its single-end MAPQ)
                any_mapq = q_se[i] > 0;
                const int alt_i = mem_pe_alt_slot(opt, &a[i], n_pri[i]);
                if (alt_i >= 0) any_mapq = any_mapq || mem_approx_mapq_se(opt, &a[i].a[alt_i]) > 0;
            } else {
                for (j = 0; j < (int)a[i].n && !any_mapq; ++j)
                    any_mapq = a[i].a[j].secondary < 0 && mem_approx_mapq_se(opt, &a[i].a[j]) > 0;
            }
        }
        if (any_mapq && projection) {
            mem_meth_project_pe_run(opt, bns, pac, pes, id, s, sources, t_project_entry, pctx->capped_w, blind);
        } else if (any_mapq) mem_meth_blind_pe_run(opt, bns, pac, pes, id, s, blind);
    }
    if (!paired) {
        *extra_flag_out = extra_flag;
        return;
    }
    for (i = 0; i < 2; ++i) {
        int k = a[i].a[z[i]].secondary_all;
        if (k >= 0 && k < n_pri[i]) { // switch secondary and primary if both of them are non-ALT
            xassert(a[i].a[k].secondary_all < 0,
                    "mem_pair_resolve_batch_post: secondary_all switch target must be a primary");
            for (j = 0; j < a[i].n; ++j)
                if (a[i].a[j].secondary_all == k || j == k)
                    a[i].a[j].secondary_all = z[i];
            a[i].a[z[i]].secondary_all = -1;
        }
    }

    *paired_out = 1;
    *extra_flag_out = extra_flag;
}

/* Whether a rescued region of the pair holds a pending score2 (csub <= -2, MEM_CSUB_PENDING). */
static bool mem_pe_has_pending(const mem_alnreg_v a[2])
{
    for (int k = 0; k < 2; ++k)
        for (size_t j = 0; j < a[k].n; ++j)
            if (a[k].a[j].csub <= -2) return true;
    return false;
}

/* Resolve half of mem_sam_pe_batch_post (below): mate rescue over the batched
 * kswv results plus the full pairing decision, with SAM/BAM emission left to
 * the caller. Provided so external callers (and the unit tests) can drive the
 * batched SIMD mate-rescue kernel and then emit however they like. It is NOT a
 * separate copy: it and mem_sam_pe_batch_post call the same two halves
 * (mem_pe_rescue_apply, mem_pe_pair_finish), so they cannot drift. Unlike
 * mem_sam_pe_batch_post it has no lazy emit (no snapshot, no mem_pe_lazy_flush),
 * so it refuses a pending rescue score2. The rescue half leaves none unless the
 * thread is between mem_pe_lazy_begin and mem_pe_lazy_flush, which only
 * worker_sam (with mem_sam_pe_batch_post) is: an external caller of the
 * pre / batch / resolve sequence always gets eager score2.
 *
 * Computes the resolve half of mem_sam_pe_batch_post -- byte-identical to the
 * former scalar mem_pair_resolve in non-meth mode; under --meth the PE MAPQ
 * follows the current hardened path (folds each end's second-best SE hit into
 * the pair MAPQ), so it differs from the removed scalar resolver there.
 *
 * See bwamem.h for the full out-param contract. In brief: n_pri[] is always
 * set; q_se[] is valid only when *paired_out == 1, and z[] is valid only when
 * *paired_out == 1 (mem_pair may modify z before the no-pairing / is_multi
 * early returns, which leave *paired_out == 0), so callers must gate both
 * arrays on *paired_out. On *paired_out == 0 the caller takes the
 * no-pairing emission path and owns the proper-pair 0x2 FLAG bit itself, as
 * mem_sam_pe_batch_post does. */
int mem_pair_resolve_batch_post(const mem_opt_t *opt, const bntseq_t *bns,
                                const uint8_t *pac, const mem_pestat_t pes[4],
                                uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                                kswr_t **myaln, mem_cache *mmc, int32_t &gcnt, int tid,
                                int n_pri[2], int z[2], int q_se[2],
                                int *extra_flag_out, int *paired_out, mem_meth_blind_pe_t *blind,
                                const mem_alnreg_v *sources)
{
    if (blind) blind->on = 0;
    mem_meth_project_pe_ctx_t pctx;
    int n = mem_pe_rescue_apply(opt, bns, pac, pes, id, s, a, myaln, mmc, gcnt, tid, blind, sources, &pctx);
    /* A pending csub would read as -1 in the pairing half's MAPQ and XS, and nothing here redoes
     * the pair once score2 is known (mem_sam_pe_batch_post's lazy emit does). Unreachable unless
     * the caller began a lazy chunk (mem_pe_lazy_begin) and then called this. */
    xassert(!mem_pe_has_pending(a),
            "mem_pair_resolve_batch_post: a rescued region's score2 is pending, and this entry has "
            "no lazy emit (call it outside mem_pe_lazy_begin / mem_pe_lazy_flush)");
    mem_pe_pair_finish(opt, bns, pac, pes, id, s, a, n_pri, z, q_se, extra_flag_out, paired_out, blind,
                       sources, &pctx);
    return n;
}

/* The emit half of mem_sam_pe_batch_post: the pair's SAM / BAM records from a[] and the pairing
 * outputs (mem_pe_pair_finish). */
static void mem_pe_emit(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                        const mem_pestat_t pes[4], bseq1_t s[2], mem_alnreg_v a[2],
                        int n_pri[2], int z[2], int q_se[2], int extra_flag, int paired,
                        const mem_alnreg_t *oa, const mem_meth_blind_pe_t *blind)
{
    int i, j, n_aa[2];
    kstring_t str;
    mem_aln_t h[2], g[2], aa[2][2];

    str.l = str.m = 0; str.s = 0;
    memset(h, 0, sizeof(mem_aln_t) * 2);
    memset(g, 0, sizeof(mem_aln_t) * 2);
    n_aa[0] = n_aa[1] = 0;

    if (opt->alt_lift)
        for (int end = 0; end < 2; ++end)
            mem_alt_trace_pair(bns, "paired_result", s[end].name, s[end].id,
                               (int) a[end].n, a[end].a, n_pri[end],
                               paired ? z[end] : -1, paired ? q_se[end] : -1);

    if (paired) {
        char **XA[2];
        int *HN[2] = { 0, 0 };
        /* Each end's emitted ALT record (-1: none). Only two XA strings of an end are
         * read below, the pair's primary z[i] and alt[i]: build just those. */
        const int alt[2] = { mem_pe_alt_slot(opt, &a[0], n_pri[0]), mem_pe_alt_slot(opt, &a[1], n_pri[1]) };
        if (!(opt->flag & MEM_F_ALL)) {
            for (i = 0; i < 2; ++i)
                XA[i] = mem_gen_alt(opt, bns, pac, &a[i], s[i].l_seq, s[i].seq, &HN[i], s[i].meth_orig_seq,
                                    z[i], alt[i]);
        } else XA[0] = XA[1] = 0;
        // write SAM
        for (i = 0; i < 2; ++i) {
            h[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, &a[i].a[z[i]],
                               s[i].meth_orig_seq, 1, q_se[i]);
            uint8_t matched = 0;
            const int unc = (int)h[i].mapq;
            if (blind) { // --meth-mapq conversion-blind
                const int cap = meth_blind_pe_cap(opt, blind, i, &a[i].a[z[i]], true, &matched);
                if ((int)h[i].mapq > cap) { h[i].yq1 = (uint8_t)(h[i].mapq + 1); h[i].mapq = (uint32_t)cap; }
            }

            h[i].flag |= 0x40<<i | extra_flag;
            if (blind && blind->on && blind->placement_matching)
                mem_meth_project_record_emission(h[i].flag, unc, matched != 0);
            h[i].XA = XA[i]? XA[i][z[i]] : 0;
            // -a builds no XA and no counts (HN absent); otherwise a NULL array is all zeros
            h[i].HN = (opt->flag & MEM_F_ALL) ? -1 : mem_gen_alt_hn(HN[i], z[i]);
            aa[i][n_aa[i]++] = h[i];
            if (alt[i] >= 0) { // the read has an emitted ALT hit
                mem_alnreg_t *p = &a[i].a[alt[i]];
                g[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, p, s[i].meth_orig_seq);
                uint8_t alt_matched = 0;
                int alt_unc = (int)g[i].mapq;
                if (blind) { // --meth-mapq conversion-blind: the ALT hit at its shadow single-end MAPQ
                    const int cap = meth_blind_pe_cap(opt, blind, i, p, false, &alt_matched);
                    if ((int)g[i].mapq > cap) { g[i].yq1 = (uint8_t)(g[i].mapq + 1); g[i].mapq = (uint32_t)cap; }
                }
                g[i].flag |= 0x800 | 0x40<<i | extra_flag;
                g[i].XA = XA[i]? XA[i][alt[i]] : 0;
                g[i].HN = (opt->flag & MEM_F_ALL) ? -1 : mem_gen_alt_hn(HN[i], alt[i]);
                if (opt->supp_rep_hard_cap > 0 && p->chain_n_hits >= opt->supp_rep_hard_cap)
                    g[i].mapq = 0, g[i].yq1 = 0, alt_unc = 0; // fg-labs: force repetitive-supp MAPQ to 0 (with or without the cap)
                if (blind && blind->on && blind->placement_matching)
                    mem_meth_project_record_emission(g[i].flag, alt_unc, alt_matched != 0);
                aa[i][n_aa[i]++] = g[i];
            }
        }
        for (i = 0; i < n_aa[0]; ++i)
            mem_aln2sam(opt, bns, &str, &s[0], n_aa[0], aa[0], i, &h[1]);

        if (mem_opt_records_are_bam(opt)) {
            /* bam1_t path (meth or generic): mem_aln2sam short-circuited into
             * s->bams, leaving str untouched. Skip the str.s dance. Note this
             * is NOT opt->bam_mode — --meth without --bam still builds bam1_t
             * and would hit the `assert(str.s != 0)` below. */
            s[0].sam = NULL; s[0].l_sam = 0;
            str.l = 0;
            for (i = 0; i < n_aa[1]; ++i)
                mem_aln2sam(opt, bns, &str, &s[1], n_aa[1], aa[1], i, &h[0]);
            s[1].sam = NULL; s[1].l_sam = 0;
            free(str.s); str.s = NULL; str.m = 0;
        } else {
            /* Hand each mate's kstring buffer straight to s[i].sam (the
             * writer frees each independently) rather than strdup'ing mate
             * 1's text and reusing the buffer for mate 2: same bytes, no copy. */
            assert(str.s != 0);
            s[0].sam = str.s;
            s[0].l_sam = bseq_sam_len(str.l);
            str.l = str.m = 0; str.s = 0;
            for (i = 0; i < n_aa[1]; ++i)
                mem_aln2sam(opt, bns, &str, &s[1], n_aa[1], aa[1], i, &h[0]);
            assert(str.s != 0);
            s[1].sam = str.s;
            s[1].l_sam = bseq_sam_len(str.l);
        }
        if (strcmp(s[0].name, s[1].name) != 0) err_fatal(__func__, "paired reads have different names: \"%s\", \"%s\"\n", s[0].name, s[1].name);
        // free
        for (i = 0; i < 2; ++i) {
            free(h[i].cigar); free(g[i].cigar);
            free(HN[i]);
            if (XA[i] == 0) continue;
            for (j = 0; j < a[i].n; ++j) free(XA[i][j]);
            free(XA[i]);
        }
        return;
    }

    // No proper pair (MEM_F_NOPAIRING, an end lacks a primary, mem_pair == 0, or
    // is_multi): emit each end independently. z[]/q_se[] are undefined here, so
    // this block reads only n_pri[]/a[] and assembles the 0x2 bit on its own.
    int which[2] = { -1, -1 };
    for (i = 0; i < 2; ++i) {
        if (a[i].n) {
            if (a[i].a[0].score >= opt->T) which[i] = 0;
            else if (n_pri[i] < a[i].n && a[i].a[n_pri[i]].score >= opt->T)
                which[i] = n_pri[i];
        }
        if (which[i] >= 0) h[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, &a[i].a[which[i]], s[i].meth_orig_seq);
        else h[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, 0);
    }
    // Proper-pair bit. Which alignment it is derived from -- the top-scoring
    // region a[0] (both upstreams, the default) or the emitted a[which] (#17,
    // opt-in via --proper-pair-from-emitted) -- lives in one place so this block
    // and its verbatim twin cannot drift apart; see mem_proper_pair_extra_flag.
    if (!(opt->flag & MEM_F_NOPAIRING) && which[0] >= 0 && which[1] >= 0 &&
        h[0].rid == h[1].rid && h[0].rid >= 0)
        extra_flag |= mem_proper_pair_extra_flag(opt, bns->l_pac, a, which, pes);
    // When which[i] >= 0, h[i] is already a[i].a[which[i]] converted; the emit
    // reuses it rather than running mem_reg2aln (and its global alignment) on
    // that region again. When which[i] < 0, h[i] is the unmapped record and
    // nothing is reused.
    /* --meth-mapq conversion-blind: each primary region's cap, and the mates as each record's
     * MQ:i sees them (h[] itself stays the unmodified anchor). */
    static thread_local std::vector<int> pcap[2];
    static thread_local std::vector<uint8_t> pmatch[2];
    const int *caps[2] = { NULL, NULL };
    const uint8_t *matches[2] = { NULL, NULL };
    mem_aln_t mate[2] = { h[0], h[1] };
    if (blind && blind->on)
        for (i = 0; i < 2; ++i) {
            pcap[i].assign(a[i].n, 255);
            if (blind->placement_matching) {
                pmatch[i].assign(a[i].n, 0);
                matches[i] = pmatch[i].data();
            }
            for (j = 0; j < (int)a[i].n; ++j)
                // an ALT record takes its single-end cap, as on the paired path
                if (a[i].a[j].secondary < 0)
                    pcap[i][j] = meth_blind_pe_cap(opt, blind, i, &a[i].a[j], !a[i].a[j].is_alt,
                                                   matches[i] ? &pmatch[i][j] : NULL);
            caps[i] = pcap[i].data();
            if (which[i] >= 0 && (int)mate[i].mapq > pcap[i][which[i]]) mate[i].mapq = (uint32_t)pcap[i][which[i]];
        }
    mem_reg2sam_anchored(opt, bns, pac, &s[0], &a[0], 0x41|extra_flag, &mate[1], which[0], &h[0],
                         oa ? &oa[0] : NULL, caps[0], matches[0]);
    mem_reg2sam_anchored(opt, bns, pac, &s[1], &a[1], 0x81|extra_flag, &mate[0], which[1], &h[1],
                         oa ? &oa[1] : NULL, caps[1], matches[1]);
    if (strcmp(s[0].name, s[1].name) != 0)
        err_fatal(__func__, "paired reads have different names: \"%s\", \"%s\"\n",
                  s[0].name, s[1].name);

    free(h[0].cigar); free(h[1].cigar);
}

/* ---- Lazy rescue score2 (mem_csub, RescueBandBatch::set_lazy) ----------------------------- */

thread_local int g_mem_csub_quiet = 0;

/* A pair whose emit read a pending csub: its regions as the rescue half left them (before primary
 * marking, which the pairing half's rerun starts from), and what the rerun needs besides. */
struct mem_pe_lazy_pair {
    bseq1_t *s;
    uint64_t id;
    const mem_alnreg_t *oa;
    mem_alnreg_v a[2];
};
struct mem_pe_lazy_t {
    /* Set by mem_pe_lazy_begin, cleared by mem_pe_lazy_flush: only then may mem_matesw_batch_pre
     * plan a banded parent lazily, so a caller that never begins (the public pre / batch / post
     * sequence as an external driver runs it) gets every score2 computed eagerly. */
    bool armed = false;
    std::vector<mem_pe_lazy_pair> q;
    std::vector<int32_t> noted;          // regids of pending csub reads since the last flush
    std::vector<int32_t> rid, done;      // flush scratch: regids to compute, computed (sorted)
    std::vector<int32_t> s2;             // score2 of `done`, index for index
    /* Flush scratch kept across chunks so a round allocates nothing once warm: the pairs a round
     * reruns, the new score2 values, and the merge target of done / s2. */
    std::vector<mem_pe_lazy_pair> q_run;
    std::vector<int32_t> s2_new, done_m, s2_m;
    /* Inline reads (mem_pe_lazy_post_begin): while set, a pending csub read computes its score2
     * on the spot from the chunk's staged job (mem_pe_lazy_score2_one) instead of noting it, so no
     * pair is snapshotted or redone. pos maps a regid to its staged index and memo holds the
     * values computed (MEM_PE_S2_UNKNOWN until then); both are built at the chunk's first read. */
    bool inl = false;
    const mem_opt_t *opt = NULL;
    mem_cache *mmc = NULL;
    int tid = 0;
    const kswr_t *aln = NULL;
    int64_t pcnt = 0;
    std::vector<int32_t> pos, memo;
};
static thread_local mem_pe_lazy_t g_pe_lazy;
static const int32_t MEM_PE_S2_UNKNOWN = INT32_MIN;

static int mem_pe_lazy_score2_one(mem_pe_lazy_t *lz, int32_t regid);

int mem_csub_note(int csub)
{
    mem_pe_lazy_t &lz = g_pe_lazy;
    const int32_t regid = mem_csub_regid(csub);
    if (g_mem_csub_quiet) {
        /* A quiet reader ignores the value, but one that cross-checks an emitted record (the debug
         * anchor check) must see what the emit's own read saw: the computed value once there is one. */
        if (lz.inl && !lz.memo.empty() && regid >= 0 && regid < lz.pcnt && lz.memo[regid] != MEM_PE_S2_UNKNOWN)
            return lz.memo[regid];
        return -1;
    }
    if (lz.inl) return mem_pe_lazy_score2_one(&lz, regid);
    lz.noted.push_back(regid);
    return -1;
}

/* Inline lazy reads: on unless BWA3_RESCUE_LAZY_INLINE=0, which keeps the snapshot + redo emit. */
static bool mem_pe_lazy_inline_on()
{
    static const bool on = rescue_env_on("BWA3_RESCUE_LAZY_INLINE");
    return on;
}

void mem_pe_lazy_post_begin(mem_pe_lazy_t *lz, const mem_opt_t *opt, mem_cache *mmc, int tid,
                            const kswr_t *aln, int64_t pcnt)
{
    xassert(lz == &g_pe_lazy && lz->armed, "mem_pe_lazy_post_begin: no lazy chunk on this thread");
    if (!mem_pe_lazy_inline_on()) return;
    lz->inl = true;
    lz->opt = opt; lz->mmc = mmc; lz->tid = tid; lz->aln = aln; lz->pcnt = pcnt;
    lz->pos.clear();
    lz->memo.clear();
}

bool mem_pe_lazy_on(const mem_opt_t *opt)
{
    static const bool env = rescue_env_on("BWA3_RESCUE_LAZY");
    return env && !opt->meth_mode && !(opt->alt_lift && mem_alt_trace_on());
}

mem_pe_lazy_t *mem_pe_lazy_begin(const mem_opt_t *opt)
{
    xassert(!g_pe_lazy.armed && g_pe_lazy.q.empty(), "mem_pe_lazy_begin: the previous chunk was not flushed");
    if (!mem_pe_lazy_on(opt)) return NULL;
    g_pe_lazy.armed = true;
    return &g_pe_lazy;
}

bool mem_pe_lazy_armed() { return g_pe_lazy.armed; }

const int32_t *mem_pe_lazy_noted(size_t *n)
{
    *n = g_pe_lazy.noted.size();
    return g_pe_lazy.noted.data();
}

static mem_alnreg_v mem_alnreg_v_copy(const mem_alnreg_v &v)
{
    mem_alnreg_v c = v;
    c.m = v.n;
    c.a = NULL;
    if (v.n) {
        c.a = (mem_alnreg_t *) malloc(v.n * sizeof(mem_alnreg_t));
        xassert(c.a != NULL, "out of memory: lazy score2 snapshot");
        memcpy(c.a, v.a, v.n * sizeof(mem_alnreg_t));
    }
    return c;
}

/* Drop the records an emit wrote for s (SAM text or bam1_t), so it can be redone. */
static void mem_pe_discard_records(bseq1_t *s)
{
    free(s->sam);
    s->sam = NULL;
    s->l_sam = 0;
    for (int j = 0; j < s->n_bams; ++j) bam_writer_free((struct bam1_t *) s->bams[j]);
    s->n_bams = 0;
}

int mem_sam_pe_batch_post(const mem_opt_t *opt, const bntseq_t *bns,
                          const uint8_t *pac, const mem_pestat_t pes[4],
                          uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                          kswr_t **myaln, mem_cache *mmc,
                          int32_t &gcnt, int tid, const mem_alnreg_t *oa,
                          mem_pe_lazy_t *lazy, const mem_alnreg_v *sources)
{
    int z[2], n_pri[2], q_se[2], extra_flag, paired;
    /* Resolve half -- mate rescue (mem_pe_rescue_apply) then the pairing decision
     * (mem_pe_pair_finish), the two halves of mem_pair_resolve_batch_post -- then emit. On the
     * paired path z[]/q_se[]/extra_flag carry the pairing outputs; on the no-pairing path
     * (paired == 0) only n_pri[] is valid and mem_pe_emit assembles the proper-pair 0x2 FLAG
     * bit itself. */
    /* --meth-mapq conversion-blind: the shadow decision's state (mem_pe_pair_finish), read by
     * the emit's caps. --meth keeps lazy score2 off (mem_pe_lazy_on), so no pending csub meets it. */
    mem_meth_blind_pe_t blind_state;
    mem_meth_blind_pe_t *blind = meth_mapq_conversion_blind(opt) ? &blind_state : NULL;
    if (blind) blind->on = 0;
    mem_meth_project_pe_ctx_t pctx;
    const int n = mem_pe_rescue_apply(opt, bns, pac, pes, id, s, a, myaln, mmc, gcnt, tid, blind, sources,
                                      &pctx);
    /* A rescued region may hold a pending score2 (csub <= -2). Keep the regions as they are now:
     * if the emit below reads one, its records are dropped and the pair is redone from here at
     * the end of the chunk (mem_pe_lazy_flush), when the value is known. Which regions pairing
     * and emit read never depends on a csub value (they read csub only for MAPQ and XS), so the
     * rerun reads the same ones. */
    mem_pe_lazy_pair snap;
    /* With inline reads on (lazy->inl) a pending read is computed where it is read, so the first
     * emit is final and nothing need be kept. */
    const bool deferable = !(lazy && lazy->inl) && mem_pe_has_pending(a);
    xassert(!deferable || lazy != NULL,
            "mem_sam_pe_batch_post: a rescued region's score2 is pending, and no lazy emit was "
            "passed (pass the mem_pe_lazy_begin object)");
    /* The redo (mem_pe_lazy_flush) keeps no source snapshots: --meth, the only mode with them,
     * keeps lazy score2 off (mem_pe_lazy_on). */
    xassert(!deferable || !pctx.projection, "mem_sam_pe_batch_post: a projection pair cannot be deferred");
    size_t noted0 = 0;
    const long demoted0 = mem_alt_primary_demoted_thread();
    const uint64_t tsn = (deferable && g_rescue_prune_stats.on) ? rescue_now_ns() : 0;
    if (deferable) {
        snap.s = s; snap.id = id; snap.oa = oa;
        snap.a[0] = mem_alnreg_v_copy(a[0]);
        snap.a[1] = mem_alnreg_v_copy(a[1]);
        noted0 = lazy->noted.size();
        if (g_rescue_prune_stats.on) t_rescue_prune_stats.lazy_snaps++;
    }
    const uint64_t tpf = (deferable && g_rescue_prune_stats.on) ? rescue_now_ns() : 0;
    if (tpf) t_rescue_prune_stats.ns_lazy_snap += tpf - tsn;
    mem_pe_pair_finish(opt, bns, pac, pes, id, s, a, n_pri, z, q_se, &extra_flag, &paired, blind,
                       sources, &pctx);
    mem_pe_emit(opt, bns, pac, pes, s, a, n_pri, z, q_se, extra_flag, paired, oa, blind);
    if (deferable) {
        if (lazy->noted.size() > noted0) {
            if (tpf) t_rescue_prune_stats.ns_lazy_waste += rescue_now_ns() - tpf;
            mem_pe_discard_records(&s[0]);
            mem_pe_discard_records(&s[1]);
            mem_alt_primary_demoted_unmark(mem_alt_primary_demoted_thread() - demoted0);
            lazy->q.push_back(snap);
            if (g_rescue_prune_stats.on) t_rescue_prune_stats.lazy_pairs++;
        } else {
            free(snap.a[0].a);
            free(snap.a[1].a);
        }
    }
    return n;
}

/* A flush of fewer pending score2 jobs than this is scored one job at a time (mem_pe_lazy_score2);
 * BWA3_RESCUE_LAZY_SCALAR sets it, 0 runs every flush through kswv. */
static int rescue_lazy_scalar_below()
{
    static const int v = rescue_env_int("BWA3_RESCUE_LAZY_SCALAR", 8);
    return v;
}

/* How many bytes of rescue windows the current rescue round may have staged for the batched kernels,
 * counting a window longer than INT16_MAX rows that arrives; past that, the window takes the scalar
 * ksw_align2 (mem_matesw_batch_pre). Each thread stages a round's jobs in its own buffer, from offset
 * 0. BWA3_RESCUE_LONG_STAGE_MB sets it in MiB; values above RESCUE_LONG_STAGE_MB_MAX (1023) act as
 * 1023, and 0 (or less) sends every long window to the scalar path. The buffer is addressed by
 * int32_t offsets and grows on demand up to INT32_MAX bytes (seqbuf_grow_capacity_to), so a round
 * whose long windows fill the budget still leaves its other windows more than 1 GiB, which is
 * more than the whole round could use before long windows were staged (1 GiB). */
static int64_t rescue_long_stage_max()
{
    static const int64_t v = (int64_t)std::max(0, std::min(rescue_env_int("BWA3_RESCUE_LONG_STAGE_MB", 1023),
                                                           RESCUE_LONG_STAGE_MB_MAX)) << 20;
    return v;
}

/* The bytes of reference the current round has staged: the end of the last staged window (staging
 * is contiguous from offset 0), which is where the next window's copy starts. */
static inline int64_t matesw_staged_ref_bytes(const SeqPair *staged, int64_t pcnt)
{
    return pcnt ? (int64_t)staged[pcnt - 1].idr + staged[pcnt - 1].len1 : 0;
}

/* pos[regid] = the index of regid's job in the staged pairs staged[0, pcnt), -1 if none: they are in
 * sort_classify's order (8-bit first), each with its regid. */
static void mem_pe_lazy_pos_map(const SeqPair *staged, int64_t pcnt, std::vector<int32_t> &pos)
{
    pos.assign((size_t)pcnt, -1);
    for (int64_t i = 0; i < pcnt; ++i)
        if (staged[i].regid >= 0 && staged[i].regid < pcnt) pos[staged[i].regid] = (int32_t)i;
}

/* Undo pass 1's in-place reversal of staged job sp (result r), if it ran on it. Call it once per job. */
static void mem_pe_lazy_restore(const SeqPair &sp, const kswr_t &r, uint8_t *ref, uint8_t *qer)
{
    if (matesw_pass1_skips(sp.h0, r.score)) return;
    revseq(r.qe + 1, qer + sp.idq);
    revseq(r.te + 1, ref + sp.idr);
}

/* score2 of restored staged job sp from ksw_align2's forward pass. Without KSW_XSTART it runs no
 * reverse pass, so it leaves the staged bytes as they are. */
static int mem_pe_lazy_s2_scalar(const mem_opt_t *opt, const SeqPair &sp, const kswr_t &r, uint8_t *ref,
                                 uint8_t *qer)
{
    const kswr_t o = ksw_align2(sp.len2, qer + sp.idq, sp.len1, ref + sp.idr, 5, opt->mat, opt->o_del,
                                opt->e_del, opt->o_ins, opt->e_ins, sp.h0 & ~KSW_XSTART, 0);
    /* The banded pass 0 already gave this job's score, te and qe; the scalar kernel must agree. */
    xassert(o.score == r.score && o.te == r.te && o.qe == r.qe,
            "lazy score2: ksw_align2 disagrees with the banded result");
    return o.score2;
}

/* score2 of the 8-bit rescue jobs rid[0, m) (regids of this chunk), as kswv pass 0 computes it on
 * the staged hull window: the value the eager banded path reproduces exactly. Pass 1 reversed the
 * prefixes [0, te] and [0, qe] of a job it ran on in place; reversing them again restores the staged
 * bytes (each regid once: rid is unique and none was restored before).
 *
 * A flush holds the pending reads of one round's redone pairs, usually a handful of jobs, and a
 * kswv lane group costs the same whether it holds one job or all its lanes (16 to 64). So a flush
 * below rescue_lazy_scalar_below() jobs runs each through ksw_align2's forward pass instead: the
 * scalar kernel kswv reproduces field for field (score, te, qe, score2, te2) at every scoring lazy
 * score2 runs at (every gap open, an insertion gap open of 0 included), at about one lane's
 * share of a group's work per job. Without KSW_XSTART it runs no reverse pass and leaves the
 * staged bytes as they are. */
static void mem_pe_lazy_score2(const mem_opt_t *opt, mem_cache *mmc, int tid, const kswr_t *aln,
                               int64_t pcnt, int32_t maxRefLen, int32_t maxQerLen, const int32_t *rid,
                               int m, int32_t *s2)
{
    uint8_t *ref = mmc->seqBufLeftRef[tid * CACHE_LINE];
    uint8_t *qer = mmc->seqBufLeftQer[tid * CACHE_LINE];
    const SeqPair *staged = mmc->seqPairArrayLeft128[tid];
    static thread_local std::vector<int32_t> pos;
    mem_pe_lazy_pos_map(staged, pcnt, pos);
    static thread_local std::vector<SeqPair> sps;
    if ((int)sps.size() < m + MAX_LINE_LEN) sps.resize((size_t)m + MAX_LINE_LEN);
    for (int k = 0; k < m; ++k) {
        xassert(rid[k] >= 0 && rid[k] < pcnt && pos[rid[k]] >= 0, "lazy score2: regid not staged");
        SeqPair sp = staged[pos[rid[k]]];
        xassert(sp.regid == rid[k] && (sp.h0 & KSW_XBYTE), "lazy score2: staged job does not match its regid");
        mem_pe_lazy_restore(sp, aln[rid[k]], ref, qer);
        sp.regid = k;
        sps[k] = sp;
    }
    if (m < rescue_lazy_scalar_below()) {
        for (int k = 0; k < m; ++k) s2[k] = mem_pe_lazy_s2_scalar(opt, sps[k], aln[rid[k]], ref, qer);
        return;
    }
    kswr_t *out = (kswr_t *) _mm_malloc(((size_t)m + SIMD_WIDTH8) * sizeof(kswr_t), 64);
    xassert(out != NULL, "out of memory: lazy score2");
    auto pwsw = make_kswv(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, opt->a, -1 * opt->b, 1,
                          maxRefLen, maxQerLen);
    pwsw->getScores8(sps.data(), ref, qer, out, m, 1, 0);
    for (int k = 0; k < m; ++k) {
        const kswr_t &r = aln[rid[k]];
        /* The banded pass 0 already gave this job's score, te and qe; kswv must agree. */
        xassert(out[k].score == r.score && out[k].te == r.te && out[k].qe == r.qe,
                "lazy score2: kswv pass 0 disagrees with the banded result");
        s2[k] = out[k].score2;
    }
    _mm_free(out);
}

/* score2 of the 8-bit rescue job regid, for an inline read: the job mem_pe_lazy_score2 scores
 * one at a time (ksw_align2's forward pass on the staged window, restored from pass 1's in-place
 * reversal first), memoized so each regid is scored, and restored, once per chunk. */
static int mem_pe_lazy_score2_one(mem_pe_lazy_t *lz, int32_t regid)
{
    const int64_t pcnt = lz->pcnt;
    xassert(regid >= 0 && regid < pcnt, "lazy score2: regid out of range");
    if (lz->memo.empty()) {
        lz->memo.assign((size_t)pcnt, MEM_PE_S2_UNKNOWN);
        lz->pos.assign((size_t)pcnt, -1);
        const SeqPair *staged = lz->mmc->seqPairArrayLeft128[lz->tid];
        for (int64_t i = 0; i < pcnt; ++i)
            if (staged[i].regid >= 0 && staged[i].regid < pcnt) lz->pos[staged[i].regid] = (int32_t)i;
    }
    int32_t &m = lz->memo[regid];
    if (m != MEM_PE_S2_UNKNOWN) return m;
    const uint64_t t0 = g_rescue_prune_stats.on ? rescue_now_ns() : 0;
    xassert(lz->pos[regid] >= 0, "lazy score2: regid not staged");
    const SeqPair &sp = lz->mmc->seqPairArrayLeft128[lz->tid][lz->pos[regid]];
    xassert(sp.regid == regid && (sp.h0 & KSW_XBYTE), "lazy score2: staged job does not match its regid");
    uint8_t *ref = lz->mmc->seqBufLeftRef[lz->tid * CACHE_LINE];
    uint8_t *qer = lz->mmc->seqBufLeftQer[lz->tid * CACHE_LINE];
    const kswr_t &r = lz->aln[regid];
    if ((sp.h0 & KSW_XSTART) && !((sp.h0 & KSW_XSUBO) && r.score < (sp.h0 & 0xffff))) {   // !matesw_pass1_skips
        revseq(r.qe + 1, qer + sp.idq);
        revseq(r.te + 1, ref + sp.idr);
    }
    const mem_opt_t *opt = lz->opt;
    const kswr_t o = ksw_align2(sp.len2, qer + sp.idq, sp.len1, ref + sp.idr, 5, opt->mat, opt->o_del,
                                opt->e_del, opt->o_ins, opt->e_ins, sp.h0 & ~KSW_XSTART, 0);
    /* The banded pass 0 already gave this job's score, te and qe; the scalar kernel must agree. */
    xassert(o.score == r.score && o.te == r.te && o.qe == r.qe,
            "lazy score2: ksw_align2 disagrees with the banded result");
    xassert(o.score2 != MEM_PE_S2_UNKNOWN, "lazy score2: score2 out of range");
    m = o.score2;
    if (t0) {
        t_rescue_prune_stats.lazy_s2++;
        t_rescue_prune_stats.lazy_s2_scalar++;
        t_rescue_prune_stats.ns_lazy_s2 += rescue_now_ns() - t0;
    }
    return m;
}

void mem_pe_lazy_flush(mem_pe_lazy_t *lz, const mem_opt_t *opt, const bntseq_t *bns,
                       const uint8_t *pac, const mem_pestat_t pes[4], mem_cache *mmc, int tid,
                       const kswr_t *aln, int64_t pcnt, int32_t maxRefLen, int32_t maxQerLen)
{
    lz->armed = false;
    lz->inl = false;
    lz->aln = NULL;
    if (lz->q.empty()) { lz->noted.clear(); return; }
    const uint64_t t0 = g_rescue_prune_stats.on ? rescue_now_ns() : 0;
    lz->done.clear();
    lz->s2.clear();
    /* Each round computes the regids noted since the last one and redoes the pairs; a rerun reads
     * the same regions as the first emit, so the second round finds nothing new. */
    for (int round = 0; !lz->q.empty(); ++round) {
        xassert(round < 8, "lazy score2: the pending reads do not settle");
        std::vector<int32_t> &rid = lz->rid;
        rid.clear();
        std::sort(lz->noted.begin(), lz->noted.end());
        for (size_t k = 0; k < lz->noted.size(); ++k) {
            const int32_t r = lz->noted[k];
            if ((k && r == lz->noted[k - 1]) || std::binary_search(lz->done.begin(), lz->done.end(), r)) continue;
            rid.push_back(r);
        }
        lz->noted.clear();
        if (!rid.empty()) {
            lz->s2_new.resize(rid.size());
            const uint64_t ts2 = g_rescue_prune_stats.on ? rescue_now_ns() : 0;
            if (ts2 && (int)rid.size() < rescue_lazy_scalar_below()) t_rescue_prune_stats.lazy_s2_scalar += rid.size();
            mem_pe_lazy_score2(opt, mmc, tid, aln, pcnt, maxRefLen, maxQerLen, rid.data(), (int)rid.size(),
                               lz->s2_new.data());
            if (g_rescue_prune_stats.on) {
                t_rescue_prune_stats.lazy_s2 += rid.size();
                t_rescue_prune_stats.ns_lazy_s2 += rescue_now_ns() - ts2;
            }
            /* Keep done sorted, s2 alongside: rid is sorted and holds no regid of done, so one
             * merge of the two sorted runs does it. */
            const size_t nd = lz->done.size(), nr = rid.size();
            lz->done_m.resize(nd + nr);
            lz->s2_m.resize(nd + nr);
            size_t i = 0, k = 0, o = 0;
            while (i < nd || k < nr) {
                if (k == nr || (i < nd && lz->done[i] < rid[k])) {
                    lz->done_m[o] = lz->done[i]; lz->s2_m[o++] = lz->s2[i++];
                } else {
                    lz->done_m[o] = rid[k]; lz->s2_m[o++] = lz->s2_new[k++];
                }
            }
            lz->done.swap(lz->done_m);
            lz->s2.swap(lz->s2_m);
        }
        std::vector<mem_pe_lazy_pair> &q = lz->q_run;
        q.clear();
        q.swap(lz->q);
        for (mem_pe_lazy_pair &e : q) {
            /* The known values into the snapshot; a still-unknown one stays pending. */
            for (int k = 0; k < 2; ++k)
                for (size_t j = 0; j < e.a[k].n; ++j) {
                    mem_alnreg_t &r = e.a[k].a[j];
                    if (r.csub > -2) continue;
                    const int32_t g = mem_csub_regid(r.csub);
                    auto it = std::lower_bound(lz->done.begin(), lz->done.end(), g);
                    if (it != lz->done.end() && *it == g) r.csub = lz->s2[it - lz->done.begin()];
                }
            mem_alnreg_v w[2] = { mem_alnreg_v_copy(e.a[0]), mem_alnreg_v_copy(e.a[1]) };
            const size_t noted0 = lz->noted.size();
            const long demoted0 = mem_alt_primary_demoted_thread();
            int z[2], n_pri[2], q_se[2], extra_flag, paired;
            mem_pe_discard_records(&e.s[0]);
            mem_pe_discard_records(&e.s[1]);
            mem_pe_pair_finish(opt, bns, pac, pes, e.id, e.s, w, n_pri, z, q_se, &extra_flag, &paired, NULL,
                               NULL, NULL);
            mem_pe_emit(opt, bns, pac, pes, e.s, w, n_pri, z, q_se, extra_flag, paired, e.oa, NULL);
            free(w[0].a);
            free(w[1].a);
            if (lz->noted.size() > noted0) {   // read one still pending: next round
                mem_alt_primary_demoted_unmark(mem_alt_primary_demoted_thread() - demoted0);
                lz->q.push_back(e);
            }
            else { free(e.a[0].a); free(e.a[1].a); }
        }
        q.clear();   // its entries' arrays are freed or now owned by lz->q
    }
    lz->noted.clear();
    if (g_rescue_prune_stats.on) t_rescue_prune_stats.ns_lazy += rescue_now_ns() - t0;
}


/* Prefetch the pac[] lines mate rescue will read for one pair (seqs[0..1],
 * regs[0..1]); worker_sam calls it a couple of pairs ahead. It lives next to
 * mem_matesw_batch_pre because it mirrors that function's window arithmetic:
 * change one, check the other (a stale mirror only loses the speedup, since
 * the hints never change output). mem_matesw_batch_pre fetches, for each
 * read's anchors, one window per orientation r: [rb + low_r, rb + high_r +
 * l_mate] or [rb - high_r - l_mate, rb - low_r] in doubled coordinates, all on
 * the anchor's strand. So every
 * window of the top anchor lies in [rb - H - l_mate, rb + H + l_mate] with H the
 * largest high over usable orientations. Those windows are random DRAM misses
 * (bns_get_seq_into's hottest instructions are its first pac loads), so hint
 * them a couple of pairs ahead. Only a[0] is covered; secondary anchors within
 * pen_unpaired are rare. A window's lowest SIMD piece can start up to 4 bytes
 * below its lowest pac byte, so a window at the low edge of the span may also
 * touch the line below it, which is not hinted. Pure hints: byte-identical. */
void mem_prefetch_rescue_pac(const bntseq_t *bns, const uint8_t *pac,
                             const mem_pestat_t pes[4],
                             const bseq1_t *seqs, const mem_alnreg_v *regs)
{
    int64_t H = -1;
    for (int r = 0; r < 4; ++r)
        if (!pes[r].failed && pes[r].high > H) H = pes[r].high;
    if (H < 0) return;
    const int64_t l_pac = bns->l_pac;
    for (int k = 0; k < 2; ++k) {
        if (regs[k].n == 0) continue;
        const int64_t rb = regs[k].a[0].rb, pad = H + seqs[!k].l_seq;
        int64_t b = rb - pad, e = rb + pad;
        /* stay on rb's strand, as the rescue windows do */
        if (rb < l_pac) { if (b < 0) b = 0; if (e > l_pac) e = l_pac; }
        else { if (b < l_pac) b = l_pac; if (e > l_pac << 1) e = l_pac << 1; }
        /* <= 64 lines: a wider span means a loose insert-size model, where
         * hints would cost more than the misses they hide */
        if (b >= e || e - b > 64 * 64 * 4) continue;
        /* reverse strand: [b, e) is [2l - e, 2l - b) on the forward pac, i.e. bns_depos
         * of both ends (the window is clamped to one strand above) */
        if (b >= l_pac) { const int64_t fb = (l_pac << 1) - e; e = (l_pac << 1) - b; b = fb; }
        for (int64_t x = (b >> 2) & ~(int64_t)63, xe = (e - 1) >> 2; x <= xe; x += 64)
            __builtin_prefetch(pac + x, 0, 1);
    }
}

/* The rescue orientations a region at rb needs no SW for, as four intervals of mate rb values (see
 * mem_matesw_skip_query_t in bwamem.h). For orientation r with window [L, H] = [pes[r].low,
 * pes[r].high] and t = 2*l_pac - 1:
 *   r = 0 (same strand,  p2 = m,     p2 >  rb): m in [max(rb + 1, rb + L), rb + H]
 *   r = 1 (other strand, p2 = t - m, p2 >  rb): m in [t - (rb + H), t - max(rb + 1, rb + L)]
 *   r = 2 (other strand, p2 = t - m, p2 <= rb): m in [t - min(rb, rb - L), t - (rb - H)]
 *   r = 3 (same strand,  p2 = m,     p2 <= rb): m in [rb - H, min(rb, rb - L)]
 * each clipped to its strand half, [INT64_MIN, l_pac - 1] or [l_pac, INT64_MAX] (unbounded ends,
 * so a region outside [0, 2*l_pac) is classified as mem_infer_dir classifies it). rb, L and H are
 * far from the int64_t limits, so no end overflows. */
void mem_matesw_skip_query_init(int64_t l_pac, int64_t rb, const mem_pestat_t pes[4],
                                mem_matesw_skip_query_t *q)
{
    const int64_t t = (l_pac << 1) - 1;
    const bool rev = rb >= l_pac;
    const int64_t same_b = rev ? l_pac : INT64_MIN, same_e = rev ? INT64_MAX : l_pac - 1;
    const int64_t oth_b = rev ? INT64_MIN : l_pac, oth_e = rev ? l_pac - 1 : INT64_MAX;
    int64_t b[4], e[4];
    b[0] = std::max(rb + 1, rb + pes[0].low);      e[0] = rb + pes[0].high;
    b[1] = t - (rb + pes[1].high);                 e[1] = t - std::max(rb + 1, rb + pes[1].low);
    b[2] = t - std::min(rb, rb - pes[2].low);      e[2] = t - (rb - pes[2].high);
    b[3] = rb - pes[3].high;                       e[3] = std::min(rb, rb - pes[3].low);
    q->failed = q->live = 0;
    for (int r = 0; r < 4; ++r) {
        const bool same = r == 0 || r == 3;
        q->lo[r] = std::max(b[r], same ? same_b : oth_b);
        q->hi[r] = std::min(e[r], same ? same_e : oth_e);
        q->live |= (unsigned)(q->lo[r] <= q->hi[r]) << r;
        q->failed |= (pes[r].failed ? 1u : 0u) << r;
    }
}

/* One pass over the regions, four range tests each with no data-dependent branch or load: for a
 * non-empty [lo, hi], lo <= x <= hi exactly when x - lo <= hi - lo in uint64_t (mod 2^64); the
 * empty intervals are masked off with `live`. The flags only turn on, so stopping once all four
 * are set (checked every 8 regions) leaves them those of the full scan. */
unsigned mem_matesw_skip_scan(const mem_matesw_skip_query_t *q, const mem_alnreg_t *m, size_t n)
{
    uint64_t lo[4], w[4];
    for (int r = 0; r < 4; ++r) {
        lo[r] = (uint64_t)q->lo[r];
        w[r] = (uint64_t)q->hi[r] - (uint64_t)q->lo[r];
    }
    unsigned found = 0;
    for (size_t i0 = 0; i0 < n && (q->failed | (found & q->live)) != 15u; i0 += 8) {
        const size_t e = n - i0 < 8 ? n : i0 + 8;
        for (size_t i = i0; i < e; ++i) {
            const uint64_t x = (uint64_t)m[i].rb;
            found |= (unsigned)(x - lo[0] <= w[0])
                   | (unsigned)(x - lo[1] <= w[1]) << 1
                   | (unsigned)(x - lo[2] <= w[2]) << 2
                   | (unsigned)(x - lo[3] <= w[3]) << 3;
        }
    }
    return q->failed | (found & q->live);
}

/* With the values ascending, one lies in [lo, hi] exactly when the first value >= lo exists and is
 * <= hi; duplicates and the original order do not matter. Only an orientation that is live and
 * has not failed is searched: a failed one is set whatever the list holds and an empty interval
 * holds no value, both as the return applies them. A library with one usable orientation, the
 * usual case, then pays one search per anchor instead of four. */
unsigned mem_matesw_skip_probe(const mem_matesw_skip_query_t *q, const int64_t *sorted, size_t n)
{
    unsigned found = 0;
    for (unsigned need = q->live & ~q->failed & 15u; need; need &= need - 1) {
        const int r = __builtin_ctz(need);
        const int64_t *p = std::lower_bound(sorted, sorted + n, q->lo[r]);
        found |= (unsigned)(p != sorted + n && *p <= q->hi[r]) << r;
    }
    return q->failed | (found & q->live);
}

/* The rescue orientations a needs no SW for: skip[r] = 1 when pes[r] failed or a region of the
 * mate already lies at a distance inside pes[r]'s window in orientation r (mem_infer_dir).
 * Returns whether all four are set. The interval form as one call; _pre and _post go through
 * matesw_skip_bits, which also takes a known skip set. */
void mem_matesw_kmer_anchor_counts(const mem_opt_t *opt, const uint8_t *ref, int M, const uint8_t *ms,
                                   int l_ms, int is_rev, int collapse, int *best_v, int *n_kmer)
{
    const matesw_anchor_t anc = matesw_kmer_anchor(opt, ref, M, ms, l_ms, is_rev, collapse);
    *best_v = anc.scanned ? anc.best_v : -1;
    *n_kmer = anc.scanned ? anc.n_kmer : -1;
}

bool mem_matesw_skip(int64_t l_pac, int64_t rb, const mem_alnreg_v *ma, const mem_pestat_t pes[4],
                     int skip[4])
{
    mem_matesw_skip_query_t q;
    mem_matesw_skip_query_init(l_pac, rb, pes, &q);
    const unsigned got = mem_matesw_skip_scan(&q, ma->a, ma->n);
    for (int r = 0; r < 4; ++r) skip[r] = (int)((got >> r) & 1u);
    return got == 15u;
}

/* The skip set of the region at rb against the mate list ma: known_skip when the caller has it
 * (0..15: _pre's sorted copy of ma's rb values, the set _pre recorded for this anchor and this
 * unchanged ma, or _post's sorted copy kept up to date once ma has changed; rescue_rb_index.h),
 * else a scan of ma. */
static unsigned matesw_skip_bits(int64_t l_pac, int64_t rb, const mem_alnreg_v *ma,
                                 const mem_pestat_t pes[4], int known_skip)
{
    unsigned bits;
    if (known_skip >= 0) {
        bits = (unsigned)known_skip;
    } else {
        mem_matesw_skip_query_t q;
        mem_matesw_skip_query_init(l_pac, rb, pes, &q);
        bits = mem_matesw_skip_scan(&q, ma->a, ma->n);
    }
#ifdef BWA_MEM3_DEBUG_RESCUE_SKIP_XCHECK
    {   /* cross-check every skip set (scanned, probed or recorded) against the per-region
         * mem_infer_dir test the interval form replaced */
        unsigned x = 0;
        for (int r = 0; r < 4; ++r) x |= (pes[r].failed ? 1u : 0u) << r;
        for (size_t i = 0; i < ma->n; ++i) {
            int64_t dist;
            const int r = mem_infer_dir(l_pac, rb, ma->a[i].rb, &dist);
            if (dist >= pes[r].low && dist <= pes[r].high) x |= 1u << r;
        }
        if (x != bits)
            fprintf(stderr, "ERROR: rescue skip set %u (known_skip %d) != scan %u at rb %lld, %zu mate regions\n",
                    bits, known_skip, x, (long long)rb, ma->n);
        xassert(x == bits, "rescue skip set disagrees with the scan");
    }
#endif
    return bits;
}

int mem_matesw_batch_pre(const mem_opt_t *opt, const bntseq_t *bns,
                         const uint8_t *pac, const mem_pestat_t pes[4],
                         const mem_alnreg_t *a, int l_ms, const uint8_t *ms,
                         const char *ms_orig,
                         mem_alnreg_v *ma, mem_cache *mmc, int pcnt, int32_t gcnt,
                         int32_t &maxRefLen, int32_t &maxQerLen, int32_t tid,
                         int mate_meth_ot, int known_skip)
{
    /* D3 (--meth, A1/PR-6 → issue 173 Task 5): _pre stages the batched-SIMD
     * mate-rescue query for the kswv getScores8/16 kernel. As of the mat-aware
     * kernels (Tasks 1-4) the batched kernel CAN express the bisulfite OT/OB
     * freed-cell matrices, so under --meth we now stage meth pairs here just
     * like non-meth pairs and tag each with its bisulfite hypothesis
     * (sp.meth_hyp, set near the enqueue below). mem_sam_pe_batch then
     * partitions the enqueued pairs by OT/OB and scores each group with the
     * matching mat-aware kswv object, byte-identical to the per-hypothesis
     * scalar ksw_align2 at every gap open, -O x,0 included since #883
     * (test_ksw_open0_lazy_f.cpp). The legacy scalar path (gar[gcnt+r] = -1 →
     * mem_matesw_batch_post re-runs ksw_align2) is retained as the escape hatch
     * (BWAMEM3_METH_BATCHED_RESCUE=0). The OT/OB matrices mem_opt_fill_meth_mat
     * produces are always expressible on a freed-cell tier (a single cell freed
     * to +a for genomic or to 0 for neutral, or a collapsed mirror pair), so
     * the kswv objects never report needsScalar() here; if a future
     * matrix or tier ever did, mem_sam_pe_batch fails loud via err_fatal rather
     * than silently mis-scoring (see the needsScalar() guard there). The dedup
     * below passes query = 0 (no patch SW), so its mat default (opt->mat) is
     * unused. */

    uint8_t *seqBufRef = mmc->seqBufLeftRef[tid*CACHE_LINE];
    uint8_t *seqBufQer = mmc->seqBufLeftQer[tid*CACHE_LINE];
    int32_t *gar = matesw_gar_reserve(mmc, tid, gcnt);   // before seqPairArray: a grow moves it
    SeqPair *seqPairArray = mmc->seqPairArrayLeft128[tid];

    int64_t *wsize_pair = &(mmc->wsize[tid]);
    int64_t *wsize_buf_ref = &(mmc->wsize_buf_ref[tid*CACHE_LINE]);
    int64_t *wsize_buf_qer = &(mmc->wsize_buf_qer[tid*CACHE_LINE]);
    /* A new batch: no window narrowed yet in either --meth group (mem_cache::rescue_meth_narrowed). */
    if (pcnt == 0) mmc->rescue_meth_narrowed[tid] = 0;
    
    int64_t l_pac = bns->l_pac;
    int i, r, skip[4], rid = -1;
    /* known_skip, when given, is this skip set from the caller's sorted index of ma's rb values.
     * Recorded either way for mem_pair_resolve_batch_post (see mem_cache::rescue_skip_set). */
    const unsigned skip_bits = matesw_skip_bits(l_pac, a->rb, ma, pes, known_skip);
    *matesw_skip_slot(mmc, tid, gcnt >> 2) = (uint8_t)skip_bits;
    for (r = 0; r < 4; ++r) skip[r] = (int)((skip_bits >> r) & 1u);
    if (skip_bits == 15u) // consistent pair exist; no need to perform SW
    {
        gar[gcnt + 3] = gar[gcnt + 2] = gar[gcnt + 1] = gar[gcnt + 0] = -1;
        return pcnt;
    }

    /* The run-constant rescue decisions (rescue_run, derived once per run; read after the check
     * above, which returns most calls): the pruning parameters, whether pruning runs
     * (rescue_prune_runs), and with it whether a narrowing offset is recorded for _post, and whether
     * pruned parents are banded (always without --meth; under --meth where rescue_band_meth_on
     * holds). Pass-0 band plans are made at the run's scoring (under --meth mem_sam_pe_batch adds
     * each group's matrix before running them), so the batch takes it here. */
    const rescue_run_t &run = rescue_run(opt);
    const bool run_prunes = run.prunes;
    const bool record_narrow = run.record_narrow;
    const bool band_parents = run.band_parents;
    /* Lazy score2 (RescueBandBatch::set_lazy) only between mem_pe_lazy_begin and
     * mem_pe_lazy_flush, which only worker_sam calls; any other caller gets eager score2. */
    const bool lazy_s2 = g_pe_lazy.armed;
    if (band_parents) {
        RescueBandBatch &band = matesw_band(mmc, tid);
        band.set_scoring(run.band_sc);
#if RB_SINGLE
        /* One-band routing (rescue_band_single_on, NEON only): plain runs only. */
        band.set_single(rescue_band_single_on() && !opt->meth_mode);
#endif
    }
    const int run_max_hits = run.max_hits;
    const int run_probe_hits = run.probe_hits;

    /* D3 (--meth): score the ORIGINAL (unconverted) mate bases, exactly as
     * mem_matesw_batch_post's scalar path does. Without this the batched kernel
     * aligns the C→T/G→A-projected query (s->seq) — a strict information loss
     * (original-C vs genomic-T is already collapsed), which degrades repeat-mate
     * placement (wrongCHR@30 117 vs the scalar path's 88). 2-bit-encode
     * meth_orig_seq here; the per-orientation RC in the loop below then handles
     * it identically to the projected mate. Freed before the return. */
    uint8_t *ms2 = NULL;
    if (ms_orig != NULL) {
        ms2 = (uint8_t*) malloc(l_ms);
        xassert(ms2 != NULL, "out of memory: ms2");
        if (l_ms > 0) nst_nt4_decode4_copy(ms2, (const unsigned char *) ms_orig, (size_t) l_ms);
        ms = ms2;
    }

    for (r = 0; r < 4; ++r)
    {
        int is_rev, is_larger;
        uint8_t *ref = 0;
        int64_t rb, re;
        if (skip[r]) {
            gar[gcnt + r] = -1;
            continue;
        }
        /* --max-rescue-window: a window longer than the cap is dropped before it is fetched,
         * scanned or staged. mem_matesw_batch_post makes the same decision from the same inputs
         * and never reads this slot for it (it treats the job as a proven failure). */
        if (mem_rescue_window_dropped(opt->max_rescue_window, pes[r].low, pes[r].high, l_ms)) {
            gar[gcnt + r] = -1;
            continue;
        }
        is_rev = (r>>1 != (r&1)); // whether to reverse complement the mate
        is_larger = !(r>>1); // whether the mate has larger coordinate

        /* RESC-A7: the mate query bases ($ms) are directly readable, so the
         * reverse-complement (is_rev orientations) is built straight into the
         * kernel input buffer (seqBufQer) at enqueue time below — eliminating
         * the per-orientation `rev` scratch malloc/free and the redundant
         * second copy that staged rev -> seqBufQer. The forward orientation
         * likewise copies $ms directly. Byte-identical to the old rev buffer
         * (see the enqueue copy below for the equivalence argument). */

        // the unclipped window (rescue_window.h; the same arithmetic in both halves and the cap)
        mem_rescue_window_bounds(r, a->rb, pes[r].low, pes[r].high, l_ms, &rb, &re);

        if (rb < 0) rb = 0;
        if (re > l_pac<<1) re = l_pac<<1;
        // bns_fetch_seq_v2_rid (bns_fetch_seq_v2 with a contig hint) is
        // zero-copy: it returns a pointer into ref_string
        // (the unpacked .0123 reference). The legacy bns_fetch_seq malloc'd a
        // fresh buffer, which the trailing free(ref) below released; v2 has
        // no allocation, so we drop that free. The seqPairArrayAux scratch
        // is unused by v2 but kept for signature parity with the existing v2
        // caller in bwamem.cpp::mem_chain2aln_across_reads_V2. a->rid is the
        // only contig the guard below accepts, so it is the lookup hint.
        if (rb < re) ref = bns_fetch_seq_v2_rid(bns, pac, &rb, (rb+re)>>1, &re, a->rid, &rid,
                                            mmc->ref_string,
                                            (uint8_t*) mmc->seqPairArrayAux[tid]);

        if (a->rid == rid && re - rb >= opt->min_seed_len) { // no funny things happening
            /* D3 (--meth, Task 5): meth mate-rescue is now enqueued for the
             * batched kswv kernel just like a non-meth pair. The kernels are
             * mat-aware (Task 2/4): make_kswv(..., mat_ot/mat_ob) installs the
             * freed-cell override for the bisulfite OT/OB matrices, so
             * the batched score matches the scalar ksw_align2 score with the
             * asymmetric matrix (at every gap open, -O x,0 included since
             * #883). The per-pair hypothesis tag (sp.meth_hyp,
             * below) drives the OT/OB partition in mem_sam_pe_batch, which runs
             * getScores8/16 once per hypothesis group with the matching object.
             * The rescued mate is scored under its OWN read# chemistry
             * (sp.meth_hyp = (mate_meth_ot ^ is_rev) & 1, set below), matching
             * mem_matesw_batch_post's scalar index==-1 fallback. The legacy scalar
             * path remains as a safety fallback for any pair whose object
             * reports needsScalar() (meth never does on a freed-capable tier) and
             * is reachable via BWAMEM3_METH_BATCHED_RESCUE=0 (escape hatch) or on
             * a freed-less SIMD tier (sse41/sse42/avx), where the kswv kernel has
             * no freed-cell override and every scoring mode must score scalar. */
            /* --meth-context cpg takes this route only where the batched path does not
             * run (the escape hatch, or a tier without the freed-cell kernels); _post
             * then re-fetches the window into a private copy, labels it and scores it
             * at m = 7. On the batched path the window is labelled where it is staged
             * below; the k-mer anchor scan and --rescue-kmer narrowing before that read
             * the plain window, and rescue pruning never runs under cpg
             * (rescue_prune_runs). */
            if (opt->meth_mode && (!meth_batched_rescue_enabled()
                    || !meth_scoring_batched_expressible(opt))) {
                // Escape hatch (env=0) or freed-less tier: keep the legacy scalar
                // rescue. Leave gar = -1 so mem_matesw_batch_post re-runs this
                // orientation through ksw_align2 with the asymmetric matrix.
                gar[gcnt + r] = -1;
                continue;
            }
            /* --rescue-kmer: band this window to the anchor diagonal before enqueue
             * (meth collapses the anchor scan to 3 letters on this pair's strand).
             * mem_matesw_batch_post applies the same offset, so coords stay
             * consistent; narrow_ob (0 = full window) is recorded at enqueue. */
            int narrow_ob = 0;
            /* The full window's length: a job counts as narrowed (for the x86 --meth group sort,
             * below) only when --rescue-kmer or a hull left it shorter, not when either covered the
             * whole window. */
            const int64_t full_len = re - rb;
            bool kmer_narrowed = false;
            if (opt->rescue_kmer) {
                int collapse = 0;
                if (opt->meth_mode) { int hyp = (mate_meth_ot ^ is_rev) & 1; collapse = hyp ? 1 : 2; }
                matesw_anchor_t anc = matesw_kmer_anchor(opt, ref, (int)(re - rb),
                                                         ms, l_ms, is_rev, collapse);
                const bool declined = matesw_anchor_declines_rescue(opt, anc);
#ifdef BWA_MEM3_DEBUG_RESCUE_STATS
                if (anc.scanned) {
                    g_rescue_stat_scans.fetch_add(1, std::memory_order_relaxed);
                    if (anc.narrowed) g_rescue_stat_narrowed.fetch_add(1, std::memory_order_relaxed);
                    if (declined)     g_rescue_stat_skipped.fetch_add(1, std::memory_order_relaxed);
                }
#endif
                /* --rescue-skip: no anchor worth the SW. Mark the orientation
                 * declined and do not enqueue. mem_matesw_batch_post reads this
                 * same gar slot under the identical `a->rid == rid && re - rb >=
                 * min_seed_len` guard, so the sentinel is always observed. */
                if (declined) {
                    gar[gcnt + r] = MATESW_GAR_DECLINED;
                    continue;
                }
                if (anc.narrowed) {
                    int64_t rb_full = rb;
                    ref += anc.ob; rb = rb_full + anc.ob; re = rb_full + anc.oe;
                    narrow_ob = anc.ob;
                    kmer_narrowed = true;
                }
            }
            int u8_shift = matesw_u8_shift_for(opt, opt->mat);
            int u8_qmax = matesw_u8_qmax_for(opt, opt->mat);
            const bool use8 = matesw_use_u8(l_ms, u8_qmax, u8_shift);
            /* Route the window (kswv_rescue_admits). kswv_window_fits is what the kernels can hold, and
             * kswv_i16_score_fits keeps off them, on a window of any length, a mate whose 16-bit score
             * can pass INT16_MAX (len2 * qmax > INT16_MAX, never at -A 1): the 16-bit kernels wrap where
             * ksw_align2 saturates, so such a job could get another score, end or score2. Likewise, on
             * a window of any length, kswv_gap_costs_fit keeps off them gap costs that do not fit the
             * selected width (use8): a byte constant would truncate, or a word gap state wrap. Within
             * those bounds, a window whose best row plus score2 zone stays within 16 bits
             * (kswv_window_short) is batched. A longer one is batched only where the route cannot
             * change its result and depends on nothing but the window and the run's options: kswv must
             * give ksw_align2's result at this mate length and scoring (kswv_matches_ksw_align2: the
             * saturation bound on the mate's padded length, and gap costs that fit the selected width,
             * at any insertion gap open), and the window must not be --rescue-kmer narrowed (the
             * scalar route scores the full window, so a narrowed window would get a different answer
             * on each route). A window of more than INT16_MAX rows is also batched only while the
             * current round's staging buffer holds less than rescue_long_stage_max(), counting this
             * window. Anything else runs ksw_align2 over the full window in mem_matesw_batch_post
             * (gar -1), as bwa does, with no pruning, banding or narrowing: what every such window got
             * while the kernels took 16-bit row counts. Decided before pruning, so no banding plan or
             * reuse is recorded for a job that is not enqueued. */
            {
                const int64_t len1 = re - rb;
                const bool batch = kswv_rescue_admits(len1, l_ms, u8_qmax,
                                                     opt->o_ins, opt->e_ins, opt->o_del, opt->e_del, use8, kmer_narrowed)
                                && (len1 <= INT16_MAX
                                    || matesw_staged_ref_bytes(seqPairArray, pcnt) + len1 <= rescue_long_stage_max());
                if (!batch) {
                    gar[gcnt + r] = -1;
                    continue;
                }
            }
            //kswr_t aln;
            //mem_alnreg_t b;
            int xtra = KSW_XSUBO | KSW_XSTART | (use8 ? KSW_XBYTE : 0) | (opt->min_seed_len * opt->a);

            /* Exact rescue pruning (rescue_prune.h), decided before anything is staged: a proven
             * failure is not enqueued at all (MATESW_GAR_PROVEN_FAIL), and a narrowed window moves
             * ref/rb/re exactly like --rescue-kmer's narrowing, so only the sub-window is copied
             * and _post applies the same offset. The oriented mate is built once here and reused
             * for the staging copy below. */
            const bool pruned = rescue_prune_applies(opt, run_prunes);
            if (g_rescue_prune_stats.on && !(xtra & KSW_XBYTE)) t_rescue_prune_stats.jobs16++;
            static thread_local std::vector<uint8_t> oq;   // oriented mate; grows, never shrinks
            /* The last filtered jobs this thread enqueued, by the filter's key of their inputs and
             * regid (oldest overwritten); see the reuse below. */
            struct recent_job_t { uint64_t key; int32_t regid; };
            static const int RECENT = 8;
            static thread_local recent_job_t recent[RECENT] = {
                {0, -1}, {0, -1}, {0, -1}, {0, -1}, {0, -1}, {0, -1}, {0, -1}, {0, -1}};   // empty slots
            static thread_local int recent_pos = 0;
            bool view_keyed = false;
            uint64_t view_key = 0;
            if (pruned) {
                if ((int)oq.size() < l_ms) oq.resize(l_ms);
                matesw_orient(ms, l_ms, is_rev, oq.data());
                /* Under --meth the pair's hypothesis (as tagged at enqueue: 1 OT, 0 OB) picks the
                 * parameter set with the relation (rescue_prune_params::set_meth_rel) or the
                 * conversion (set_meth) the filter applies (run.pp_ot / pp_ob); only the batched meth
                 * rescue reaches here, since the scalar escape hatch returns earlier. */
                const rescue_prune_params &pp = !opt->meth_mode ? run.pp
                                              : ((mate_meth_ot ^ is_rev) & 1) ? run.pp_ot : run.pp_ob;
                int hb, he;
                rescue_prune_view view;
                const uint64_t tf0 = g_rescue_prune_stats.on ? rescue_now_ns() : 0;
                const int kind = rescue_prune_window(ref, (int)(re - rb), oq.data(), l_ms, pp,
                                                     run_max_hits, &hb, &he, &view, run_probe_hits);
                /* A job repeating one of the last filtered ones byte for byte (the same mate
                 * against an identical window, which anchors in identical repeat copies produce)
                 * has that job's kswv result: the kernel is a function of the staged bytes, the
                 * lengths and h0 alone. The filter's key of the inputs picks the candidates among
                 * the recent jobs; a candidate's staged pair is then compared with this job's
                 * inputs, so the reuse is exact by that comparison whatever the key's history (a
                 * new batch, a job never enqueued, a key collision). _post reads a result by regid
                 * and adds the hull offset recorded for it, which equals this job's, so the reused
                 * regid answers this orientation exactly as its own would have. Decided before the
                 * banding plan, which commit() binds to the next enqueued pair. */
                int32_t reuse = -1;
                if (view.keyed && kind != RESCUE_PRUNE_B1 && rescue_repeat_enabled()) {
                    const int ob = kind == RESCUE_PRUNE_B2 ? hb : 0;
                    const int l1 = kind == RESCUE_PRUNE_B2 ? he - hb + 1 : (int)(re - rb);
                    const int8_t hyp = opt->meth_mode ? (int8_t)((mate_meth_ot ^ is_rev) & 1) : (int8_t)-1;
                    for (int c = 0; c < RECENT && reuse < 0; c++) {
                        const int32_t j = recent[c].regid;
                        if (recent[c].key != view.key || j < 0 || j >= pcnt) continue;
                        const SeqPair &pj = seqPairArray[j];
                        if (pj.regid == j && pj.h0 == xtra && pj.len1 == l1 && pj.len2 == l_ms
                            && pj.meth_hyp == hyp && mmc->rescue_narrow[tid][j].off == ob
                            && memcmp(seqBufRef + pj.idr, ref + ob, (size_t)l1) == 0
                            && memcmp(seqBufQer + pj.idq, oq.data(), (size_t)l_ms) == 0)
                            reuse = j;
                    }
                }
                /* Banding plan (rescue_band.h), bound to this pair's regid at enqueue (commit), at
                 * the run's scoring. 8-bit jobs only (a 16-bit job's hull runs through kswv's 16-bit
                 * kernel). Under --meth only where pruned parents are banded (band_parents:
                 * rescue_band_meth_on, by default the relation's runs, not on top of converted-copy
                 * pruning); mem_sam_pe_batch runs them with the pair's group matrix. */
                if (kind == RESCUE_PRUNE_B2 && (xtra & KSW_XBYTE) && reuse < 0 && band_parents) {
                    RescueBandBatch &band = matesw_band(mmc, tid);
                    band.set_lazy(lazy_s2);
                    band.plan(view, pp, (int)(re - rb), l_ms, hb, he, ref, oq.data());
                }
#if RB_SINGLE
                /* One-band routing of an 8-bit FULL window without N (plan_full declines anything else). */
                if (kind == RESCUE_PRUNE_FULL && (xtra & KSW_XBYTE) && reuse < 0 && band_parents)
                    matesw_band(mmc, tid).plan_full(pp, (int)(re - rb), l_ms, ref, oq.data());
#endif
                if (g_rescue_prune_stats.on) t_rescue_prune_stats.ns_filter += rescue_now_ns() - tf0;
                if (g_rescue_prune_stats.on) {
                    t_rescue_prune_stats.jobs++;
                    t_rescue_prune_stats.kmer_jobs += pp.K > 5 && view.keyed;   // the SIMD filter decided
                    t_rescue_prune_stats.memo_hits += view.repeat;
                    t_rescue_prune_stats.reused += reuse >= 0;
                    t_rescue_prune_stats.probe_full += view.probed;
                    t_rescue_prune_stats.rows_in += re - rb;
                    (kind == RESCUE_PRUNE_B1 ? t_rescue_prune_stats.b1 : kind == RESCUE_PRUNE_B2 ? t_rescue_prune_stats.b2 : t_rescue_prune_stats.full)++;
                    t_rescue_prune_stats.rows_kept += kind == RESCUE_PRUNE_B1 ? 0 : kind == RESCUE_PRUNE_B2 ? he - hb + 1 : re - rb;
                    if (!(xtra & KSW_XBYTE) && kind != RESCUE_PRUNE_FULL)
                        (kind == RESCUE_PRUNE_B1 ? t_rescue_prune_stats.b1_16 : t_rescue_prune_stats.b2_16)++;
                }
                if (kind == RESCUE_PRUNE_B1) {
                    gar[gcnt + r] = MATESW_GAR_PROVEN_FAIL;
                    continue;
                }
                if (reuse >= 0) {
                    gar[gcnt + r] = reuse;
                    continue;
                }
                view_keyed = view.keyed; view_key = view.key;
                if (kind == RESCUE_PRUNE_B2) {
                    ref += hb; rb += hb; re = rb + (he - hb + 1);
                    narrow_ob += hb;
                }
            }

            /* D3 (--meth): enqueue ONE SW, scored under the rescued mate's own
             * read-number chemistry (mate_meth_ot: R1=1/OT, R2=0/OB) flipped by
             * the rescue strand (this path RC's the READ, so is_rev toggles the
             * freed cell). This is the chemistry that frees the mate's conversions
             * at its true locus, so the single matrix is correct — replacing the
             * old two-hypothesis (OT+OB) enqueue + keep-max, which cost 2x the
             * rescue SW to empirically rediscover this same matrix. Non-meth also
             * enqueues one pair. */
            int n_hyp = 1;
            for (int hi = 0; hi < n_hyp; ++hi)
            {
                const int refOffset = (int)matesw_staged_ref_bytes(seqPairArray, pcnt);
                int qerOffset = 0;
                if (pcnt != 0)
                {
                    const SeqPair &prev = seqPairArray[pcnt - 1];
                    qerOffset = prev.idq + prev.len2;
                }
                SeqPair sp;
                sp.h0 = xtra;
                // assert(pcnt < BATCH_SIZE * SEEDS_PER_READ);
                // Array is allocated (*wsize_pair + MAX_LINE_LEN); the +1024 grow
                // below keeps pcnt <= *wsize_pair, but a rescue enqueue can
                // momentarily hit pcnt == *wsize_pair before that grow fires, so
                // bound against the true allocation to avoid a debug false-positive.
                assert(pcnt < *wsize_pair + MAX_LINE_LEN);
            
                sp.idq = qerOffset;
                sp.idr = refOffset;
                sp.len1 = re - rb;
                sp.len2 = l_ms;
                sp.id = sp.score = sp.seqid = sp.gtle = sp.tle = sp.qle = sp.max_off = sp.gscore = -1; // not needed, remove while code cleaning
            
                /* Both lengths are cast to size_t as memcpy counts into the
                 * staged seqBufRef/seqBufQer below, so a negative value here
                 * is a heap overrun rather than a wrong answer. re > rb holds
                 * only through the enclosing `re - rb >= opt->min_seed_len`
                 * guard, and a library caller can set min_seed_len to anything
                 * (the -k parser holds it to 1..65535), so keep the check live
                 * in every build (cf. the post-grow capacity xasserts below). */
                xassert(sp.len1 >= 0 && sp.len2 >= 0,
                        "mate rescue: negative reference-window or mate length");
                /* Grow on demand: doubling, with the last step stopping at INT32_MAX (the int32 offset
                 * range), so the long windows rescue_long_stage_max() admits cannot crowd the round's
                 * other windows out of the buffer. The sums are int64 so they cannot wrap near it. */
                if ((int64_t)refOffset + sp.len1 >= *wsize_buf_ref)
                {
                    if (bwa_verbose >= 4) fprintf(stderr, "[0000][%0.4d] Re-allocating (growing) seqBufRefs in %s\n",
                            tid, __func__);
                    int64_t tmp = *wsize_buf_ref;
                    *wsize_buf_ref = seqbuf_grow_capacity_to(tmp, (int64_t)refOffset + sp.len1 + 1);
                    if (*wsize_buf_ref == SEQBUF_CAPACITY_OVERFLOW)
                        seqbuf_capacity_fatal("seqBufRef", __func__, tmp);
                    xassert(*wsize_buf_ref > (int64_t)refOffset + sp.len1,
                            "mate rescue: reference window exceeds seqBufRef capacity after grow");

                    uint8_t *seqBufRef_ = (uint8_t*)
                        _mm_realloc(seqBufRef, tmp, *wsize_buf_ref, sizeof(uint8_t)); 
                    mmc->seqBufLeftRef[tid*CACHE_LINE] = seqBufRef = seqBufRef_;

                    seqBufRef_ = (uint8_t*)
                        _mm_realloc(mmc->seqBufRightRef[tid*CACHE_LINE], tmp,
                                    *wsize_buf_ref, sizeof(uint8_t)); 
                    mmc->seqBufRightRef[tid*CACHE_LINE] = seqBufRef_;               
                }
            
                if ((int64_t)qerOffset + sp.len2 >= *wsize_buf_qer)
                {
                    if (bwa_verbose >= 4) fprintf(stderr, "[0000][%0.4d] Re-allocating (growing) seqBufQers in %s\n",
                            tid, __func__);
                    int64_t tmp = *wsize_buf_qer;
                    *wsize_buf_qer = seqbuf_grow_capacity_to(tmp, (int64_t)qerOffset + sp.len2 + 1);
                    if (*wsize_buf_qer == SEQBUF_CAPACITY_OVERFLOW)
                        seqbuf_capacity_fatal("seqBufQer", __func__, tmp);
                    xassert(*wsize_buf_qer > (int64_t)qerOffset + sp.len2,
                            "mate rescue: mate query exceeds seqBufQer capacity after grow");

                    uint8_t *seqBufQer_ = (uint8_t*)
                        _mm_realloc(seqBufQer, tmp, *wsize_buf_qer, sizeof(uint8_t)); 
                    mmc->seqBufLeftQer[tid*CACHE_LINE] = seqBufQer = seqBufQer_;

                    seqBufQer_ = (uint8_t*)
                        _mm_realloc(mmc->seqBufRightQer[tid*CACHE_LINE], tmp,
                                    *wsize_buf_qer, sizeof(uint8_t)); 
                    mmc->seqBufRightQer[tid*CACHE_LINE] = seqBufQer_;               
                }
            
                if (pcnt >= *wsize_pair)
                {
                    matesw_pair_arrays_grow(mmc, tid, *wsize_pair + 1024);
                    seqPairArray = mmc->seqPairArrayLeft128[tid];
                    gar = (int32_t*) (mmc->seqPairArrayAux[tid]);
                }

                if (maxRefLen < sp.len1) maxRefLen = sp.len1;
                if (maxQerLen < sp.len2) maxQerLen = sp.len2;
            
                uint8_t *qs = seqBufQer + sp.idq;
                uint8_t *rs = seqBufRef + sp.idr;
                /* RESC-A7: the ref-window copy into seqBufRef is IRREDUCIBLE and
                 * is retained. It cannot be replaced by aliasing mmc->ref_string
                 * (the "phase-0 reads ref_string directly" idea) because:
                 *   (1) mem_sam_pe_batch_run reverses seqBufRef+idr IN PLACE
                 *       (revseq) between the two kswv phases, and ref_string may be
                 *       a PROT_READ shm mapping — writing it would corrupt the
                 *       shared reference / SIGSEGV (mirrored by the ref_rw scratch
                 *       copy in mem_matesw_batch_post's scalar fallback); and
                 *   (2) SeqPair.idr is int32, so seqBufRef+idr cannot address the
                 *       doubled reference (~6.4e9 on hg38) even if we tried.
                 * The per-byte loop is kept as memcpy (same bytes, matches the
                 * _post ref_rw memcpy), which is byte-identical. */
                memcpy(rs, ref, (size_t)sp.len1);
                /* --meth-context cpg: label the staged copy (this pair's own bytes in the
                 * thread's seqBufRef, never the fetch scratch or a loaded reference) in
                 * its fetch frame, from its own start rb. That is where any narrowing
                 * (--rescue-kmer) left rb, and it is exactly the labelling of the full
                 * window narrowed afterwards: meth_label_cpg reads an edge base's
                 * neighbour beyond the window from pac, in the same frame and contig.
                 * The kernels' Cpg arm reads the labels (mem_sam_pe_batch builds the
                 * kswv objects on mat7_ot / mat7_ob); the between-phase reversal keeps
                 * them, as ksw_align2's does on the scalar path. */
                if (meth_cpg_on(opt))   // rs is this pair's private staged copy, never a loaded image
                    meth_label_window(rs, sp.len1, rb, rid, bns, pac, NULL);
                /* Query: stage the mate bases directly from $ms (no `rev`
                 * scratch). For is_rev, reverse-complement into qs; this is
                 * byte-identical to the removed two-step (build rev, then
                 * qs[l]=rev[l]) because rev[l] == ms[l_ms-1-l]<4 ? 3-ms[l_ms-1-l]
                 * : 4 and sp.len2 == l_ms. */
                if (pruned)
                    memcpy(qs, oq.data(), (size_t)sp.len2);   // already oriented above
                else if (is_rev)
                    matesw_orient(ms, sp.len2, is_rev, qs);
                else
                    memcpy(qs, ms, (size_t)sp.len2);

                /* Tag the enqueued meth pair with a single hypothesis = the
                 * rescued mate's read# chemistry XOR rescue strand
                 * ((mate_meth_ot ^ is_rev) & 1) — the matrix that frees the mate's
                 * conversions at this locus. The kswv OT/OB partition in
                 * mem_sam_pe_batch scores this pair with the matching matrix;
                 * mem_matesw_batch_post's scalar index==-1 fallback derives the
                 * same value. Non-meth keeps the SeqPair default (-1), which the
                 * kernels ignore. The tag is always in {0,1} under --meth, which
                 * the OT/OB partition requires; the assert (and the runtime guard
                 * in mem_sam_pe_batch) documents that invariant so a future
                 * violation fails loud instead of silently dropping a pair. */
                sp.meth_hyp = opt->meth_mode ? (int8_t)((mate_meth_ot ^ is_rev) & 1) : (int8_t)-1;
                assert(!opt->meth_mode || sp.meth_hyp == 0 || sp.meth_hyp == 1);

                /* gar[gcnt+r] points at this rescue's single enqueued regid. */
                if (hi == 0) gar[gcnt + r] = pcnt;
                if (pruned && view_keyed) {
                    recent[recent_pos] = recent_job_t{view_key, pcnt};
                    recent_pos = (recent_pos + 1) % RECENT;
                }
                sp.regid = pcnt;
                if (record_narrow) {   /* record narrow offset and window length by regid for _post */
                    *matesw_narrow_slot(mmc, tid, pcnt) = { narrow_ob, (int32_t)(re - rb) };
                }
#if !defined(__aarch64__)   /* only x86's group sort reads it */
                if (re - rb < full_len && opt->meth_mode) {
                    /* Stored only when the bit is new, at most twice a batch: the per-tid bytes
                     * share cache lines across threads. */
                    const uint8_t bit = (uint8_t)(1u << (sp.meth_hyp & 1));
                    if (!(mmc->rescue_meth_narrowed[tid] & bit)) mmc->rescue_meth_narrowed[tid] |= bit;
                }
#else
                (void)full_len;
#endif
                if (rescue_band_enabled()) matesw_band(mmc, tid).commit(pcnt);
                seqPairArray[pcnt++] = sp;
            }
        }
        // RESC-A7: no `rev` scratch to free (mate query staged directly above).
        // ref aliases ref_string (see bns_fetch_seq_v2 above); no free.
    }
    if (ms2) free(ms2);
    return pcnt;
}

int mem_matesw_batch_post(const mem_opt_t *opt, const bntseq_t *bns,
                          const uint8_t *pac, const mem_pestat_t pes[4],
                          const mem_alnreg_t *a, int l_ms, const uint8_t *ms,
                          mem_alnreg_v *ma, kswr_t **myaln, int32_t gcnt,
                          int32_t *gar, mem_cache *mmc, int32_t tid, const char *ms_orig,
                          const int8_t *mat, int mate_meth_ot,
                          mem_rescue_dedup_state_t *dedup_state, int known_skip,
                          mem_rescue_pushed_rb_t *pushed_rb)
{
    extern int mem_sort_dedup_patch_rev(const mem_opt_t *opt, const bntseq_t *bns,
                                        const uint8_t *pac, uint8_t *query, int n,
                                        mem_alnreg_t *a);
    /* The mate-rescue dedup at the bottom passes bns/pac/query = 0 (dedup-only,
     * no patch SW), so its matrix is unused; opt->mat default is correct there. */
    /* D3 (--meth, A1/PR-6, B3): meth mate rescue is now scored by the BATCHED
     * kswv kernel (via the OT/OB hypothesis partition in mem_sam_pe_batch) by
     * default — _pre enqueues each pair and tags it with sp.meth_hyp ∈ {0,1}.
     * The scalar ksw_align2 path below (index == -1) is the ESCAPE HATCH for
     * --meth: there it is reached only when BWAMEM3_METH_BATCHED_RESCUE=0 forces
     * the legacy scalar path (gar[gcnt+r] == -1 from _pre), or for any matrix
     * where the kswv object reports needsScalar() (an asymmetric matrix the
     * kernel cannot express, or any freed-cell matrix on a tier without the
     * override). All three --meth-scoring modes are expressible, so on a
     * freed-cell tier the current OT/OB matrices never trigger this. On every
     * run, --meth or not, it is also the route of every job _pre's routing
     * refuses (kswv_rescue_admits false, or a window of more than 32767 rows
     * past the staging budget): a window of more than 65535 rows, a mate that
     * pads past 32767 columns, a mate whose 16-bit score can pass 32767
     * (kswv_i16_score_fits) or gap costs that do not fit the selected width
     * (kswv_gap_costs_fit), each on a window of any length, and a window whose
     * rows plus the mate's length pass 32768 where kswv need not give
     * ksw_align2's result. It scores each over the full window, as bwa does. */
    const int8_t *sw_mat = mat ? mat : opt->mat;
    #if MATE_SORT    
    extern int mem_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                               const uint8_t *pac, uint8_t *query, int n, mem_alnreg_t *a);
    extern void sort_alnreg_re(int n, mem_alnreg_t* a);
    extern void sort_alnreg_score(int n, mem_alnreg_t* a);
    #endif
    
    int64_t l_pac = bns->l_pac;
    int i, r, skip[4], n = 0, rid = -1;
    if (pushed_rb) pushed_rb->n = 0;
    /* BWA3_RESCUE_DEDUP_SKIP=0 ignores the state: every hit placed by score, every dedup in full. */
    mem_rescue_dedup_state_t *ds = rescue_dedup_skip_enabled() ? dedup_state : NULL;
    (void)ds;

    /* D3 (--meth): point the mate query at the ORIGINAL bases (ASCII
     * meth_orig_seq, same orientation as `ms`/seq); the per-orientation RC below
     * reverse-complements them exactly as it would the projected mate. Both the
     * batched kswv path (mem_matesw_batch_pre now stages meth_orig_seq too) and
     * the scalar ksw_align2 fallback (index == -1) score these ORIGINAL bases, so
     * the two paths are byte-identical. Aligning the C→T/G→A-projected s->seq
     * instead would be a strict information loss and degrade repeat-mate
     * placement. Allocated AFTER the skip-all early return below so the
     * consistent-pair fast path (the common case) does not leak it. */
    uint8_t *ms2 = NULL;

    /* known_skip, when given, is the skip set mem_matesw_batch_pre recorded for this anchor, valid
     * while ma is still the list _pre scanned, or, once ma has changed, the set probed from the
     * sorted copy of ma's rb values the caller keeps up to date (see mem_pair_resolve_batch_post,
     * rescue_rb_index.h). */
    const unsigned skip_bits = matesw_skip_bits(l_pac, a->rb, ma, pes, known_skip);
    for (r = 0; r < 4; ++r) skip[r] = (int)((skip_bits >> r) & 1u);
    if (skip_bits == 15u) {
        return 0; // consistent pair exist; no need to perform SW
    }

    if (ms_orig != NULL) {
        ms2 = (uint8_t*) malloc(l_ms);
        xassert(ms2 != NULL, "out of memory: ms2");
        if (l_ms > 0) nst_nt4_decode4_copy(ms2, (const unsigned char *) ms_orig, (size_t) l_ms);
        ms = ms2;
    }

    /* Whether _pre recorded a narrowing offset per regid (rescue_run's record_narrow). */
    const bool narrowed = rescue_run(opt).record_narrow;
    for (r = 0; r < 4; ++r) {
        int is_rev, is_larger;
        uint8_t *seq = 0, *rev = 0, *ref = 0;
        int64_t rb, re;
        if (skip[r]) {
                continue;
        }
        is_rev = (r>>1 != (r&1)); // whether to reverse complement the mate
        is_larger = !(r>>1); // whether the mate has larger coordinate
        // The mate query `seq` (and its reverse-complement buffer `rev`) is read
        // only by the scalar ksw_align2 fallback (index == -1); the batched kswv
        // path reads its result out of *myaln and never touches `seq`. Defer the
        // malloc + fill into that branch so the common batched path skips it.
        // the unclipped window (rescue_window.h; the same arithmetic in both halves and the cap)
        mem_rescue_window_bounds(r, a->rb, pes[r].low, pes[r].high, l_ms, &rb, &re);
        if (rb < 0) rb = 0;
        if (re > l_pac<<1) re = l_pac<<1;
        // Only the clamped window bounds and rid are needed here: the bases are
        // read solely by the scalar ksw_align2 fallback (index == -1), which
        // fetches them itself below. The batched path reads its result from
        // *myaln, so unpacking the window for every job (as _pre already did)
        // was pure memory traffic. bns_fetch_bounds_rid is bns_fetch_seq_v2_rid's
        // own clamp, so rb/re/rid are unchanged. a->rid is the lookup hint, as in _pre.
        if (rb < re) bns_fetch_bounds_rid(bns, &rb, (rb+re)>>1, &re, a->rid, &rid);

        if (a->rid == rid && re - rb >= opt->min_seed_len) { // no funny things happening
            kswr_t aln;
            mem_alnreg_t b;
            // Default -1 (non-meth anchor stays -1); under --meth this is always
            // overwritten below with the matrix hypothesis the mate is scored
            // under in the rescue window ((mate_meth_ot ^ is_rev) & 1). It is
            // relative to the window's strand half, not the genome-strand
            // hypothesis b.meth_hypothesis records (see where b is filled in below).
            int meth_won_hyp = -1;
            int u8_shift = matesw_u8_shift_for(opt, opt->mat);
            int u8_qmax = matesw_u8_qmax_for(opt, opt->mat);
            int xtra = KSW_XSUBO | KSW_XSTART | (matesw_use_u8(l_ms, u8_qmax, u8_shift)? KSW_XBYTE : 0) | (opt->min_seed_len * opt->a);

            //aln = **myaln;
            //(*myaln)++;
            /* --max-rescue-window: _pre dropped this job. It takes the proven-failure path
             * (MATESW_GAR_PROVEN_FAIL below): no SW and no region, but the gate fails, ++n fires
             * and the orientation's dedup at the bottom of the loop runs, exactly as for a job that
             * ran and found nothing. Decided from pes and l_ms, not from the slot, so a slot _pre
             * left for an orientation it skipped (one a dedup has since reopened) cannot send a
             * dropped window to the scalar SW. */
            const bool window_dropped =
                mem_rescue_window_dropped(opt->max_rescue_window, pes[r].low, pes[r].high, l_ms);
            if (window_dropped && g_rescue_prune_stats.on) t_rescue_prune_stats.window_drops++;
            int index = window_dropped ? MATESW_GAR_PROVEN_FAIL : gar[gcnt + r];
            /* --rescue-skip: _pre found no anchor worth an SW for this orientation
             * and did not enqueue it. Nothing to read back -- `rev` and `ref_rw`
             * are not allocated yet, so this leaves nothing to unwind.
             *
             * `++n` still fires. n counts SW ATTEMPTS, not successes, and its only
             * live effect is gating mem_sort_dedup_patch at the bottom of this
             * loop (the caller discards the return value). Skipping an SW should
             * not silently change how often the dedup runs -- that coupling is
             * incidental, and letting it into the ROC signal would confound the
             * skip gate's measured accuracy cost with a dedup difference. */
            if (index == MATESW_GAR_DECLINED) { ++n; continue; }
            /* --rescue-kmer or pruning: apply the same narrowing offset _pre stored
             * for this regid, so aln.tb/te map against the narrowed window start
             * (batched pairs only; an index==-1 scalar-fallback pair scores the full window,
             * dropping any --rescue-kmer narrowing _pre found for it). */
            const int64_t wrb = rb; // the window before narrowing
            if (narrowed && index >= 0)
                rb += mmc->rescue_narrow[tid][index].off;
            if (index == MATESW_GAR_PROVEN_FAIL) {
                /* Proven score < min_seed_len: the gate below fails exactly as for a real SW. */
                memset(&aln, 0, sizeof aln);
                aln.qb = aln.qe = aln.tb = aln.te = aln.score2 = aln.te2 = -1;
            }
            else if (index == -1) {
                // fprintf(stderr, "Re-routing: Encountered -ve index for "
                // "gcnt: %d, look into pre.\n", gcnt + r);
                // Fetch the window's bases only on this scalar path. [rb, re) is
                // already clamped to one contig on one strand (rb is not narrowed
                // for index == -1, even where _pre narrowed it before routing the job
                // here), so this is the same window bns_fetch_seq_v2_rid returned
                // before narrowing.
                {
                    int64_t ref_len_got = 0;
                    ref = bns_get_seq_v2(l_pac, pac, rb, re, &ref_len_got, mmc->ref_string, NULL);
                    xassert(ref != 0 && ref_len_got == re - rb, "rescue post: scalar-fallback window fetch failed");
                }
                // Build the mate query here (only the scalar path reads it):
                // reverse-complement `ms` into `rev` for the RC orientations,
                // else point straight at `ms`. Freed by the `if (rev) free(rev)`
                // at the bottom of the r-loop (rev stays 0 on the batched path).
                if (is_rev) {
                    rev = (uint8_t*) malloc(l_ms); // reverse complement of $ms
                    xassert(rev != NULL, "out of memory: rev");
                    matesw_orient(ms, l_ms, is_rev, rev);
                    seq = rev;
                } else seq = (uint8_t*)ms;
                // ksw_align2 reverses its target argument in place via
                // revseq (see ksw.cpp:375,381). When mmc->ref_string is
                // shm-backed (PROT_READ mmap of /dev/shm/bwaidx-*), that
                // write SIGSEGVs. Copy the slice into a writable scratch
                // buffer before handing it to ksw_align2.
                int64_t ref_len = re - rb;
                uint8_t *ref_rw = (uint8_t*) malloc((size_t)ref_len);
                xassert(ref_rw != NULL, "out of memory: ref_rw");
                memcpy(ref_rw, ref, (size_t)ref_len);
                if (opt->meth_mode && mate_meth_ot >= 0) {
                    /* D3: score the rescued mate under ITS OWN read-number chemistry
                     * (mate_meth_ot) flipped by the rescue strand (this path RC's
                     * the READ). One SW pass with the correct matrix — the matrix
                     * that frees the mate's conversions at its true locus, so the
                     * true-locus cripple that a wrong guess caused cannot happen.
                     * (Replaces the old both-matrices keep-max, which cost 2x SW to
                     * rediscover this same matrix.) */
                    meth_won_hyp = (mate_meth_ot ^ is_rev) & 1;
                    /* --meth-context cpg: the 7-code matrix on the window
                     * labelled in its fetch frame (ref_rw is this job's private
                     * copy; ksw_align2's in-place reversal keeps the labels). */
                    int mm_m;
                    const int8_t *mm = meth_model_mat(opt, meth_won_hyp, &mm_m);
                    if (mm_m == METH_M)
                        meth_label_window(ref_rw, ref_len, rb, rid, bns, pac, NULL);
                    aln = ksw_align2(l_ms, seq, ref_len, ref_rw, mm_m, mm,
                                     opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, xtra, 0);
                } else {
                    aln = ksw_align2(l_ms, seq, ref_len, ref_rw, 5,
                                     sw_mat, opt->o_del, opt->e_del,
                                     opt->o_ins, opt->e_ins, xtra, 0);
                }
                free(ref_rw);
            }
            else if (opt->meth_mode && mate_meth_ot >= 0) {
                /* Single-hypothesis batched rescue: mem_matesw_batch_pre enqueued
                 * ONE pair at `index`, scored by the kswv OT/OB partition under the
                 * mate's read# chemistry (XOR rescue strand). Read it and note the
                 * matrix hypothesis it was scored under — identical to the scalar
                 * single-matrix path (index==-1 branch above). */
                aln = *(*myaln + index);
                meth_won_hyp = (mate_meth_ot ^ is_rev) & 1;
            }
            else
                aln = *(*myaln + index);

            memset(&b, 0, sizeof(mem_alnreg_t));
            if (matesw_hit_usable(aln, opt->min_seed_len, l_ms)) { // something goes wrong if aln.qb < 0, or if aln.qe runs past the read
                b.rid = a->rid;
                b.is_alt = a->is_alt;
                b.qb = is_rev? l_ms - (aln.qe + 1) : aln.qb;
                b.qe = is_rev? l_ms - aln.qb : aln.qe + 1;
                b.rb = is_rev? (l_pac<<1) - (rb + aln.te + 1) : rb + aln.tb;
                b.re = is_rev? (l_pac<<1) - (rb + aln.tb) : rb + aln.te + 1;
                /* D3 (--meth): meth_won_hyp, the matrix the SW scored under, is
                 * relative to the strand half the window was clamped to, and is_rev
                 * only says whether the mate is on the opposite strand from that
                 * half. meth_hypothesis is the GENOME-strand hypothesis (OT=1,
                 * OB=0), which the extension and mem_reg2aln flip themselves for a
                 * region in the reverse half, so take it from the region's own
                 * strand like they do: the mate's read-number chemistry XOR whether
                 * b lies in the reverse half. Do not use the anchor's half: near the
                 * end of the last contig the clamp can put the window on the other
                 * half. Getting this wrong gives the mate the other strand's XG/XM
                 * and regenerates its CIGAR/NM under the wrong conversion.
                 * meth_strand_hyp (meth_hypothesis XOR is_rev) is the mate's
                 * read-number chemistry. -1 (non-meth) stays -1 in both.
                 * Coordinates are already ORIGINAL (l_pac is the original l_pac via
                 * the original bns), so the 6a coordinate fix holds. */
                b.meth_hypothesis = meth_won_hyp < 0 ? -1 : (int8_t)((mate_meth_ot ^ (b.rb >= l_pac)) & 1);
                b.meth_strand_hyp = meth_won_hyp < 0 ? -1 : (int8_t)(mate_meth_ot & 1);
                b.score = aln.score;
                /* A pending score2 (a lazy banded parent, RB_SCORE2_PENDING) is computed where
                 * emit reads it: mem_csub / mem_pe_lazy_flush. */
                if (aln.score2 == RB_SCORE2_PENDING) {
                    xassert(index >= 0, "pending rescue score2 on a scalar rescue job");
                    b.csub = MEM_CSUB_PENDING(index);
                    if (g_rescue_prune_stats.on) t_rescue_prune_stats.lazy_pending++;
                } else b.csub = aln.score2;
                b.secondary = -1;
                b.seedcov = (b.re - b.rb < b.qe - b.qb? b.re - b.rb : b.qe - b.qb) >> 1;
                b.chain_n_hits = 1; // mate-rescue has no SMEM evidence; treat as unique anchor
                if (t_rescue_prov_on && meth_won_hyp >= 0 && mate_meth_ot >= 0) {
                    /* The window the shadow re-aligns: under --rescue-kmer the part the SW ran on
                     * (its K-mer band when the anchor scan narrowed it; pruning does not run then,
                     * rescue_prune_applies), so csub and the shadow see the same columns; else the
                     * whole window, which exact pruning's narrowing leaves the genomic result of.
                     * The scalar route (index -1) scores, and so shadows, the whole window. */
                    const bool kmer = narrowed && index >= 0 && opt->rescue_kmer;
                    const int64_t pwb = kmer ? rb : wrb, pwe = kmer ? rb + mmc->rescue_narrow[tid][index].len : re;
                    t_rescue_prov[mate_meth_ot ^ 1].push_back({ pwb, pwe, b.rb, b.re, b.qb, b.qe, b.rid, is_rev,
                                                                 meth_won_hyp, aln.score,
                                                                 aln.te + (int)(rb - pwb) });
                    if (t_rescue_prov_reg_on) t_rescue_prov_reg[mate_meth_ot ^ 1].push_back(b);
                }

                #if !MATE_SORT
                {
                    /* b goes into ma: appended when it provably only adds a record, else put in
                     * by-score order for the dedup below (mem_rescue_list_insert). */
                    const bool st = g_rescue_prune_stats.on;
                    const int pending = ds ? ds->pending : 0;
                    const int how = mem_rescue_list_insert(opt, ma, &b, ds,
                                                           rescue_reg_index_enabled() ? RESCUE_REG_INDEX_MIN_REGS : INT_MAX);
                    if (st && how) {
                        ++t_rescue_prune_stats.dedup_settled_checks;
                        t_rescue_prune_stats.dedup_appended += how == 2;
                        t_rescue_prune_stats.dedup_checks_with_appended += pending > 0;
                    }
                }
                if (pushed_rb) {
                    xassert(pushed_rb->n < 4, "mate rescue pushed more than one region per orientation");
                    pushed_rb->rb[pushed_rb->n++] = b.rb;
                }
                #else
                int tmp;
                kv_push(mem_alnreg_t, *ma, b); // make room for a new element
                if (pushed_rb) {
                    xassert(pushed_rb->n < 4, "mate rescue pushed more than one region per orientation");
                    pushed_rb->rb[pushed_rb->n++] = b.rb;
                }
                int resort = 0;
                // move b s.t. ma is sorted
                for (i = 0; i < ma->n - 1; ++i) { // find the insertion point
                    if (ma->a[i].re == b.re) {
                        resort = 1;
                        break;
                    }
                    if (ma->a[i].re > b.re) {
                        break;
                    }
                }
                if (resort) {
                    // Don't know where to put this alignment. So let the scores decide
                    sort_alnreg_score(ma->n - 1, ma->a);
                    for (i = 0; i < ma->n - 1; ++i) { // find the insertion point
                        if (ma->a[i].score < b.score) {
                            break;
                        }
                    }
                    tmp = i;
                    for (i = ma->n - 1; i > tmp; --i) ma->a[i] = ma->a[i-1];
                    ma->a[i] = b;
                    // Now we can sort based on end position
                    sort_alnreg_re(ma->n, ma->a);
                }
                else {
                    tmp = i;
                    for (i = ma->n - 1; i > tmp; --i) ma->a[i] = ma->a[i-1];
                    ma->a[i] = b;
                }
                #endif
                // CHN-16: dead tprof[PE26] counter removed (every worker bumped column 0)
            }
            ++n;
        }
        #if !MATE_SORT
        /* `n` counts SW attempts across orientations AND is never reset, so this
         * dedup also runs for every orientation that added nothing -- a failed or
         * proven-failed (MATESW_GAR_PROVEN_FAIL) SW, a job --max-rescue-window dropped
         * (which takes the proven-failure path), or a later orientation after any
         * earlier attempt; a --rescue-skip declined one bumps n but its `continue`
         * skips its own pass, leaving it to the next orientation -- and, via the caller's state, on
         * the next anchor's orientations too. With the state (exact, see
         * mem_rescue_list_insert in src/bwamem.cpp) it is skipped where it would
         * change nothing: on a settled list, nothing placed for it since. Without
         * state, dedup as before. */
        if (n) {
            const bool st = g_rescue_prune_stats.on;
            const uint64_t t0 = st ? rescue_now_ns() : 0;
            const size_t n_regs = ma->n;
            if (mem_rescue_list_dedup(opt, ma, ds)) {
                if (st) {
                    ++t_rescue_prune_stats.dedup_run;
                    t_rescue_prune_stats.dedup_run_regs += n_regs;
                    t_rescue_prune_stats.ns_dedup += rescue_now_ns() - t0;
                }
            } else if (st) {
                ++t_rescue_prune_stats.dedup_skip;
                t_rescue_prune_stats.dedup_skip_regs += n_regs;
            }
        }
        #else
        if (n) ma->n = mem_dedup_patch(opt, 0, 0, 0, ma->n, ma->a);
        #endif

        if (rev) free(rev);
        // ref (fallback path only) aliases ref_string or the pac-fetch scratch; no free.
    }
    if (ms2) free(ms2); // D3 (--meth): original-mate 2-bit scratch
    return n;
}

