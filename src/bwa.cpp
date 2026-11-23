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

#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <zlib.h>
#include <assert.h>
#include <errno.h>
#include <sys/stat.h>
#include "bntseq.h"
#include "bwa.h"
#include "bseq_pairing.h"
#include "ksw.h"
#include "utils.h"
#include "kstring.h"
#include "meth_model.h"  /* METH_M, meth_code_base, meth_label_window: the cpg alphabet in bwa_gen_cigar4 */
#include "kvec.h"
#include "u8vec_scratch.h"
#include "seq_reverse.h"
#include "simd_dispatch.h"  /* bwamem3_x86_avx2_usable: the excursion scan's sub-AVX2 gate */
#include <string>

int bwa_verbose = 3;
char *bwa_pg;
int bwa_hdr_primary_only = 0;

/************************
 * Batch FASTA/Q reader *
 ************************/

#include "kseq.h"
KSEQ_DECLARE(gzFile)
#include "kseq_reads.h"

static inline void trim_readno(kstring_t *s)
{
    const size_t l = bseq_trim_readno_len(s->s, s->l);
    if (l != s->l) s->l = l, s->s[s->l] = 0;
}

static inline void kseq2bseq1(const kseq_t *ks, bseq1_t *s, read_arena_t *arena)
{
    // bseq_read_orig grows `seqs` with realloc, which leaves the
    // new entries uninitialized. Zero first so sam/bams/n_bams/cap_bams
    // start well-defined — the output loop at fastmap.cpp free()s them
    // unconditionally, so garbage from realloc would otherwise be freed.
    memset(s, 0, sizeof(*s));
    /* Honor the bseq1_t.meth_base_ot -1 sentinel ("non-meth") from bwa.h: the
     * memset above would otherwise leave it 0, which the seed-chemistry filter
     * reads as OB. --meth ingest overwrites it with the read-number 0/1. */
    s->meth_base_ot = -1;
    /* PIPE-F6: name/seq/qual are carved from the per-chunk bump arena instead
     * of individually strdup'd. Byte-identical to strdup — read_arena_dup does
     * malloc-then-memcpy-then-NUL, and kseq kstrings are NUL-terminated so
     * ks->name.l/seq.l/qual.l are the exact strlen()s strdup would have copied.
     * `comment` stays heap-owned: --meth (fastmap step 0) frees and reassigns
     * it to a fresh heap string, and the non-copy_comment path frees it early,
     * so its ownership is not uniform enough to live in the arena. */
    s->name = read_arena_dup(arena, ks->name.s, ks->name.l);
    s->comment = ks->comment.l? strdup(ks->comment.s) : 0;
    // A NULL from OOM here would be read as "no comment" and silently drop the
    // comment under -C; fail loudly instead.
    if (ks->comment.l) xassert(s->comment != NULL, "out of memory: comment");
    s->seq = read_arena_dup(arena, ks->seq.s, ks->seq.l);
    s->qual = ks->qual.l? read_arena_dup(arena, ks->qual.s, ks->qual.l) : 0;
    s->l_seq = strlen(s->seq);
}

/* kseq_read for mem's reads (--legacy-reader): kseq_read plus the cut-record
 * rule the default reader shares (see kseq_reads.h). */
KSEQ_READS_INIT(static)

bseq1_t *bseq_read_orig(int64_t chunk_size, int *n_, void *ks1_, void *ks2_, int64_t *s,
                        read_arena_t **arena_out, int smart_pair, int *held)
{
    kseq_t *ks = (kseq_t*)ks1_, *ks2 = (kseq_t*)ks2_;
    int64_t size = 0, m, n;
    // -p: cut between templates, as bseq_read_fast_ex does (see its smart_pair).
    // `pending`: the last read of the batch waits for its mate, as in bseq_classify.
    const int smart = smart_pair && ks2 == NULL;
    if (smart) xassert(held != NULL, "bseq_read_orig: smart_pair needs the reader's held state");
    int pending = 0;
    bseq1_t *seqs;
    m = n = 0; seqs = 0;
    /* In/out: see bseq_read_fast. NULL in = fresh arena; non-NULL = keep carving
     * from the caller's, so one cohort read in several slices ends up with one
     * arena whose lifetime spans them all. */
    const int arena_created_here = (*arena_out == NULL);
    read_arena_t *arena = arena_created_here ? read_arena_create() : *arena_out;
    int r1;
    // kseq_read_reads returns -1 at EOF but < -1 (e.g. -2) for a truncated record,
    // a seq/qual length mismatch, or an '@' record cut before its '+' line. Fail
    // loudly on that, matching the default reader
    // (bseq_read_fast, fixed in the same change), or --legacy-reader silently
    // truncates a corrupt input and exits 0.
    for (;;)
    {
        if (smart && *held) {
            // ks still holds the record the previous call read and left for
            // this batch. Its name was trimmed then: trimming it again would
            // take a second "/<digit>" off a name such as "a/1/2".
            *held = 0;
            r1 = 0;
        } else {
            if ((r1 = kseq_read_reads(ks)) < 0) break;
            trim_readno(&ks->name);
        }
        // The batch is full and its last read still waits: unless this record
        // is its mate, the batch ends before it, and the record stays in ks
        // for the next call.
        if (smart && pending && size >= chunk_size
            && !bseq_name_is_stored(seqs[n-1].name, ks->name.s, ks->name.l)) {
            *held = 1;
            break;
        }
        if (ks2) {
            int r2 = kseq_read_reads(ks2);
            if (r2 < -1)
                err_fatal(__func__, "malformed FASTQ record or read/decode error in the 2nd input (record %ld)", (long)n);
            if (r2 < 0) { // -1 EOF: the 2nd file has fewer reads
                fprintf(stderr, "[W::%s] the 2nd file has fewer sequences.\n", __func__);
                break;
            }
        }
        if (n >= m) {
            bseq1_t *tmp;
            m = m? m<<1 : 256;
            tmp = (bseq1_t*) realloc(seqs, m * sizeof(bseq1_t));
            xassert(tmp != NULL, "out of memory: seqs");
            seqs = tmp;
        }
        kseq2bseq1(ks, &seqs[n], arena);
        seqs[n].id = n;
        //{
        //  size += strlen(seqs[n].name);
        //  size += strlen(seqs[n].comment);
        //  size += strlen(seqs[n].qual);
        //  // fprintf(stderr, "qual len: %d %d\n", strlen(seqs[n].qual), seqs[n].l_seq);
        //  size += 7; // non accounted chars
        //}
        size += seqs[n++].l_seq;

        if (ks2) {
            trim_readno(&ks2->name);
            kseq2bseq1(ks2, &seqs[n], arena);
            seqs[n].id = n;
            size += seqs[n++].l_seq;
        }
        if (smart) pending = bseq_pair_waits(pending, seqs, n);
        // -p: cut after a read that completes a pair; a waiting read is settled above.
        if (size >= chunk_size && (smart ? !pending : (n&1) == 0)) break;
    }
    // The loop exits on r1 < 0; distinguish EOF (-1) from a malformed 1st-input
    // record (< -1) so truncated input fails loudly instead of ending at exit 0.
    if (r1 < -1)
        err_fatal(__func__, "malformed FASTQ record or read/decode error in the 1st input (record %ld)", (long)n);
    if (size == 0) { // test if the 2nd file is finished
        if (ks2) {
            int r2 = kseq_read_reads(ks2);
            if (r2 < -1)
                err_fatal(__func__, "malformed FASTQ record or read/decode error in the 2nd input (record %ld)", (long)n);
            if (r2 >= 0)
                fprintf(stderr, "[W::%s] the 1st file has fewer sequences.\n", __func__);
        }
    }
    /* PIPE-F6: hand the arena to the caller, or destroy it if this batch carved
     * nothing (n == 0 → seqs stays NULL and the pipeline treats it as clean EOF,
     * freeing nothing). Only an arena created here may be destroyed here; a
     * carried one still backs earlier slices of an in-flight cohort. */
    if (n == 0 && arena_created_here) { read_arena_destroy(arena); arena = NULL; }
    *arena_out = arena;
    *n_ = n;
    *s = size;
    return seqs;
}

bseq1_t *bseq_read_one_fasta_file(int64_t chunk_size, int *n_, gzFile fp, int64_t *s,
                                  read_arena_t **arena_out)
{
    kseq_t *ks = kseq_init(fp);
    bseq1_t *seq = bseq_read_orig(chunk_size, n_, ks, NULL, s, arena_out, 0, NULL);
    kseq_destroy(ks);
    return seq;
}

void bseq_classify(int n, bseq1_t *seqs, int m[2], bseq1_t *sep[2])
{
    int i, waits;
    kvec_t(bseq1_t) a[2] = {{0,0,0}, {0,0,0}};
    // An empty batch (reachable via the -p interleaved path when input ends on
    // a cohort-slice boundary) must not fall through to kv_push(..., seqs[i-1])
    // with i == 1 on a NULL seqs.
    if (n <= 0) { m[0] = m[1] = 0; sep[0] = sep[1] = NULL; return; }
    // The pairing rule itself is bseq_pair_waits (bseq_pairing.h), which the -p
    // readers and the --meth tagger also call, so they cannot disagree with
    // this split. `waits`: the read before seqs[i] has no mate yet.
    for (i = 0, waits = 0; i < n; ++i) {
        const int waited = waits;
        waits = bseq_pair_waits(waits, seqs, (int64_t)i + 1);
        if (!waits) {                   // seqs[i] is the mate of seqs[i-1]
            kv_push(bseq1_t, a[1], seqs[i-1]);
            kv_push(bseq1_t, a[1], seqs[i]);
        } else if (waited) {            // seqs[i-1] waited, and seqs[i] is not its mate
            kv_push(bseq1_t, a[0], seqs[i-1]);
        }
    }
    if (waits) kv_push(bseq1_t, a[0], seqs[n-1]);
    sep[0] = a[0].a, m[0] = a[0].n;
    sep[1] = a[1].a, m[1] = a[1].n;
}

/*****************
 * CIGAR related *
 *****************/

void bwa_fill_scmat(int a, int b, int8_t mat[25])
{
    int i, j, k;
    for (i = k = 0; i < 4; ++i) {
        for (j = 0; j < 4; ++j)
            mat[k++] = i == j? a : -b;
        mat[k++] = -1; // ambiguous base
    }
    for (j = 0; j < 5; ++j) mat[k++] = -1;   // DEFAULT AMBIG
}

/* Certified band for the banded global alignment ksw_global2(query[0,qlen), rseq[0,tlen)):
 * every band w >= the returned kc gives the same score and CIGAR as any wider band. (For
 * unequal lengths bwa_gen_cigar3 also keeps w >= |tlen - qlen| + 3, the precondition of the
 * wavefront kernels' own proof; that floor is about dispatch, not about this bound.) A cell's
 * offset below is the number of query bases minus reference bases consumed, so a path runs
 * from offset 0 to offset -d.
 *
 * Lower bound. With d = tlen - qlen and L = min(qlen, tlen), one global alignment aligns the
 * first p columns on the diagonal, has a single gap of |d| bases (a deletion for d > 0, an
 * insertion for d < 0; none for d == 0), and aligns the rest on the end diagonal. The best p
 * is found in one pass, so its score s_lb (the ungapped score when d == 0) bounds the optimum
 * from below. Its path stays between the two diagonals, inside every band >= |d|.
 *
 * Upper bound. Any global alignment has D - I = d deleted minus inserted bases, so
 * I = max(0, -d) + t and D = max(0, d) + t for some t >= 0, and L - t aligned columns. For
 * t >= 1 it has both an insertion and a deletion (opens >= o_ins + o_del), so with a gap of
 * length n costing o + e*n and amax the matrix's largest entry it scores at most
 *   U0 - t*(amax + e_ins + e_del),  U0 = amax*L - o_ins - o_del - e_ins*max(0,-d) - e_del*max(0,d).
 * A path through a cell x off the corridor between the two diagonals ([min(0,-d), max(0,-d)])
 * has t >= x. For amax + e_ins + e_del > 0 and non-negative gap opens, every alignment through
 * a cell more than xc off the corridor therefore scores strictly below s_lb, where
 * xc = floor((U0 - s_lb) / (amax + e_ins + e_del)), or 0 when the numerator is negative; and
 * every cell within xc of the corridor is within kc = |d| + xc of the diagonal.
 *
 * Band equivalence. Any band w >= |d| reaches the end cell and starts the traceback there, and
 * contains the lower-bound path. The band-kc DP maximises over a subset of the band-w paths, so
 * its values never exceed the band-w ones; the band-w optimum scores >= s_lb, so its path lies
 * within kc and the score is the same. Every value the traceback compares that ties the winner,
 * or is the winner, is reached by a prefix that the traced suffix completes (one DP step) into an
 * alignment scoring the band-w optimum, so that prefix lies within kc and the value is the same
 * at both bands; a strict loser can only drop. Every direction bit the traceback reads is
 * therefore unchanged, and so are the score and the CIGAR. At d == 0 and kc == 0 the result is
 * the ungapped alignment.
 *
 * Returns kc (at least |d|), or -1 when the bound does not apply (amax + e_ins + e_del <= 0, a
 * negative gap open, or an empty sequence). */
/* The plain base of reference code r for an alphabet of size M: r itself for
 * M = 5, meth_code_base(r) for the --meth-context cpg alphabet (M = 7), whose
 * labels C5/G6 read as C/G. */
template <int M> static inline uint8_t bwa_ref_base(uint8_t r)
{
    return M == 5 ? r : meth_code_base(r);
}

/* The band bwa_gen_cigar4 aligns a gapped region with, before the certified-band
 * narrowing (which keeps the score and CIGAR): half the longest gap a match run
 * of half the query can pay for, plus half the length difference, capped at the
 * caller's w_, then raised to |rlen - l_query| + 3. `match` is mat[0]. Shared
 * with --alt-project's lift gate (mem_alt_project), which must know the band a
 * lifted region will get, so the two cannot drift apart. */
int bwa_gen_cigar_band(int match, int o_del, int e_del, int o_ins, int e_ins, int w_, int l_query, int64_t rlen)
{
    int max_gap, max_ins, max_del, min_w, w;
    max_ins = (int)((double)(((l_query+1)>>1) * match - o_ins) / e_ins + 1.);
    max_del = (int)((double)(((l_query+1)>>1) * match - o_del) / e_del + 1.);
    max_gap = max_ins > max_del? max_ins : max_del;
    max_gap = max_gap > 1? max_gap : 1;
    w = (max_gap + abs(rlen - l_query) + 1) >> 1;
    w = w < w_? w : w_;
    min_w = abs(rlen - l_query) + 3;
    w = w > min_w? w : min_w;
    return w;
}

/* Equal lengths only: whether no global alignment of query and rseq (both of length L) scores
 * above the ungapped one, S, given that every path scoring S or more lies within kc diagonals of
 * the main one (bwa_global_cert_band_m). When it holds, the traceback walks the diagonal: no path
 * beats S, so H(k,k) equals the diagonal's prefix score for every k (a better prefix completed down
 * the diagonal would beat S), M(k,k) reaches it, and ksw_global2 prefers M on ties. The CIGAR is
 * then one M run with score S, which is what the no-DP path emits.
 *
 * Two tests, cheapest first. (1) A path leaving the diagonal does so in excursions, each holding at
 * least one I and one D run and aligning at least one pair fewer than the query bases it spans (as
 * many fewer as it inserts), so it gains
 * at most sum(amax - s_k) - amax - (o_ins + e_ins) - (o_del + e_del) over its span, s_k the diagonal
 * cells; summed over the whole diagonal that is num - slope (the caller's terms), so num <= slope
 * settles it, ties included. (2) Otherwise bound every excursion within kc diagonals directly: a
 * pair (k, k + d) gains cell(q_k, t_{k+d}) - s_k against the diagonal, an I base -s_k - e_ins - e_del
 * (its own extension and one D base's: an excursion has as many D bases as I bases), and every gap
 * run opens at o_min = min(o_ins, o_del) or more. The scan maximises over a superset of those walks
 * (a pair may follow the previous base's pair on its diagonal or an I base at no cost, or anything
 * for o_min; an I base may follow an I base at no cost, or anything for o_min; an excursion opens
 * for o_min and closes for o_min after a pair, or for nothing after an I run, whose open it already
 * paid). Each real excursion is one of these walks at no more than its real cost, so if no walk
 * closes above 0, no path scores above S. A base whose diagonal cell is amax, met from a fresh
 * state, cannot start a gaining walk, so the scan jumps over those. */
#if defined(__AVX2__) || ((defined(__x86_64__) || defined(__i386__)) && (defined(__clang__) || defined(__GNUC__)))
#include <immintrin.h>
#elif defined(__aarch64__)
#include <arm_neon.h>
#endif

// The scan's helpers are local to this TU; the test hook below the namespace is the only entry.
namespace {

enum { BWA_EXC_MAX_V = 16, BWA_EXC_COST_MAX = 1 << 20 };

/* The largest of a matrix's n entries (amax). */
inline int bwa_mat_max(const int8_t *mat, int n)
{
    int amax = mat[0];
    for (int k = 1; k < n; ++k) amax = mat[k] > amax ? mat[k] : amax;
    return amax;
}

/* The scan's per-base state outside the pair walks, shared by the scalar and vector forms: the
 * I walk gi, best = max(gmax, gi, 0) after the last scanned base, and whether the state is fresh
 * (every walk at -o_min or below, so a new excursion dominates them). enter() gives base k's entry
 * value, max(best - o_min, gi); close() takes base k's diagonal cell s and best pair walk gmax,
 * returns false when a walk closes above 0, and resets gi when the state turns fresh (the caller
 * then resets its pair walks). The resets do not change the answer: once fresh, best is 0 and
 * every walk sits at or below -o_min, which is the next entry, so max(walk, enter) is enter either
 * way; they keep a stale walk from ever being read. */
struct bwa_exc_state {
    int gi = INT32_MIN / 4, best = 0, from = 0;
    bool fresh = true;
    inline int enter(int o_min)
    {
        from = best - o_min;
        return from > gi ? from : gi;
    }
    inline bool close(int s, int gmax, int o_min, int e_pair)
    {
        gi = (-s - e_pair) + (gi > from ? gi : from);
        if (gmax > o_min || gi > 0) return false;
        best = gmax > gi ? gmax : gi;
        best = best > 0 ? best : 0;
        fresh = gmax <= -o_min && gi <= -o_min;
        if (fresh) gi = INT32_MIN / 4;
        return true;
    }
};

template <int M>
static bool bwa_diag_excursions_scalar(const int8_t *mat, int amax, int o_min, int e_pair, int v,
                                       int L, const uint8_t *query, const uint8_t *rseq)
{
    const int NEG = INT32_MIN / 4, W = BWA_EXC_MAX_V;
    int g[2 * BWA_EXC_MAX_V + 1];
    for (int i = 0; i < 2 * W + 1; ++i) g[i] = NEG;
    bwa_exc_state st;
    for (int k = 0; k < L; ++k) {
        const int qk = query[k], s = mat[rseq[k] * M + qk];
        if (st.fresh && s == amax) continue;
        const int enter = st.enter(o_min);
        int gmax = NEG;
        for (int d = 1; d <= v; ++d) {
            // diagonal -d pairs query base k with rseq k - d, diagonal d with rseq k + d
            int x = NEG;
            if (k - d >= 0) {
                const int prev = g[W - d] > enter ? g[W - d] : enter;
                x = mat[rseq[k - d] * M + qk] - s + prev;
            }
            g[W - d] = x;
            gmax = x > gmax ? x : gmax;
            x = NEG;
            if (k + d < L) {
                const int prev = g[W + d] > enter ? g[W + d] : enter;
                x = mat[rseq[k + d] * M + qk] - s + prev;
            }
            g[W + d] = x;
            gmax = x > gmax ? x : gmax;
        }
        if (!st.close(s, gmax, o_min, e_pair)) return false;
        if (st.fresh) for (int i = 0; i < 2 * W + 1; ++i) g[i] = NEG;
    }
    return true;
}

/* The same scan with the 2v pair walks in int16 lanes, both diagonal sides at once (x86 at the
 * avx2 baseline, which the avx512bw tier also runs, and NEON). Lane d of either side holds g for
 * diagonal -d or +d, so the lanes never mix and each one follows the scalar recurrence
 * x = cell - s + max(g, enter). The cells for query base k are gathered with one table lookup of
 * the reference bytes on both sides of k into the matrix column for q_k (bases are below M <= 16,
 * as the scalar's mat[r * M + q] indexing already requires).
 *
 * Bound. While the scan runs, every stored g is at most o_min (a larger pair walk returns false
 * at once), best = max(gmax, gi, 0) is at most o_min and gi at most 0, so enter = max(best - o_min,
 * gi) lies in [-o_min, 0] (the lower end from best >= 0), and max(g, enter) in [-o_min, o_min].
 * A real lane is then cell - s + that, within 255 + o_min of 0 for int8 cells, whatever L is: the
 * walks restart from enter, so nothing accumulates along the read. A lane the scalar leaves at NEG
 * (k - d < 0, k + d >= L, or d > v) gets the cell EXC_PEN instead, which puts it in
 * [EXC_PEN - 255 - o_min, EXC_PEN + 255 + o_min]: below every real lane and below -o_min, so it
 * changes neither gmax when a real lane exists nor, when none does, any test the scalar makes of
 * its NEG gmax (gmax > o_min, best, fresh), and max(g, enter) next base reads enter for it, as for
 * NEG. With o_min <= BWA_EXC_VEC_OMAX all of that fits int16 with room to spare, so the vector
 * form returns the scalar's bool; larger gap opens take the scalar path. SAB, for the unit test's
 * sabotage control only, drops diagonal v from the lanes. */
enum { BWA_EXC_VEC_OMAX = 4096, BWA_EXC_PEN = -16384 };
/* What BWA_EXC_PEN must meet: a masked lane holds PEN - s + max(walk, enter), at most
 * PEN + 128 + o_min, and must stay at or below -o_min, where it can neither raise best above 0 nor
 * keep the state from turning fresh, and reads back as enter at the next base, as the scalar's NEG
 * lane does; that needs PEN + 128 + 2 * o_min <= 0. The lanes must also stay inside int16. -16384
 * meets both for every o_min up to BWA_EXC_VEC_OMAX. */
static_assert(BWA_EXC_PEN + 128 + 2 * BWA_EXC_VEC_OMAX <= 0 && BWA_EXC_PEN - 255 - BWA_EXC_VEC_OMAX > INT16_MIN,
              "a masked lane must stay at or below -o_min, inside int16");

/* The vector forms are kept out of line (one call per region), so the production dispatch and the
 * unit test's hook run the same machine code. */
#define BWA_EXC_NOINLINE __attribute__((noinline))

/* Where base k's windows rseq[k - n .. k - 1] (lo) and rseq[k + 1 .. k + n] (hi), n = 8 or 16,
 * are loaded from: rseq itself, or near an end, where a direct load would leave the sequence,
 * zero-padded copies of its ends built once per scan. head is 16 zeros then rseq[0 .. min(L, 16)),
 * for lo at k < n; tail is rseq[toff .. L) then zeros, toff = max(0, L - 16), for hi at k + n >= L
 * (reads end at tail[31]). A byte outside [0, L) reads 0, and its lane is masked off. */
struct bwa_exc_ends {
    alignas(16) uint8_t head[32];
    alignas(16) uint8_t tail[32];
    int toff;
    bwa_exc_ends(const uint8_t *rseq, int L)
    {
        memset(head, 0, sizeof head);
        memset(tail, 0, sizeof tail);
        if (L > 0) memcpy(head + 16, rseq, L < 16 ? L : 16);
        toff = L > 16 ? L - 16 : 0;
        if (L > 0) memcpy(tail, rseq + toff, L - toff);
    }
    inline const uint8_t *lo(const uint8_t *rseq, int k, int n) const { return k >= n ? rseq + k - n : head + 16 + k - n; }
    inline const uint8_t *hi(const uint8_t *rseq, int L, int k, int n) const
    {
        return k + n < L ? rseq + k + 1 : tail + (k + 1 - toff);
    }
};

template <int M> static inline void bwa_exc_columns(const int8_t *mat, int8_t col[M][16])
{
    for (int q = 0; q < M; ++q)
        for (int r = 0; r < 16; ++r) col[q][r] = r < M ? mat[r * M + q] : 0;
}

/* x86: the avx2 baseline compiles these as they are. A TU built below it (the sse4.1 libbwa that
 * `make test` links) still compiles them, as target("avx2") functions, and dispatches on the CPU,
 * so the unit test exercises the same AVX2 code the aligner runs. */
#if defined(__AVX2__) || ((defined(__x86_64__) || defined(__i386__)) && (defined(__clang__) || defined(__GNUC__)))
#if defined(__AVX2__)
#define BWA_EXC_TGT
#else
#define BWA_EXC_TGT __attribute__((target("avx2")))
#define BWA_EXC_RUNTIME 1
#endif

static inline BWA_EXC_TGT __m256i bwa_exc_mask8(__m256i lane, int ll, int lr)
{
    return _mm256_and_si256(_mm256_cmpgt_epi16(lane, _mm256_set1_epi16((int16_t) (7 - ll))),
                            _mm256_cmpgt_epi16(_mm256_set1_epi16((int16_t) (8 + lr)), lane));
}

/* The signed int16 max of x, by the PHMINPOSUW trick x86_hmax16 (rescue_prune_x86.h) also uses;
 * that header is x86-only and heavy to include here for four lines. */
static inline BWA_EXC_TGT int bwa_exc_hmax(__m256i x)
{
    const __m128i m = _mm_max_epi16(_mm256_castsi256_si128(x), _mm256_extracti128_si256(x, 1));
    // signed max as an unsigned min: x ^ 0x7fff reverses the signed order into the unsigned one
    const __m128i k = _mm_set1_epi16(0x7fff);
    return (int16_t) (_mm_cvtsi128_si32(_mm_minpos_epu16(_mm_xor_si128(m, k))) ^ 0x7fff);
}

/* v <= 8: lanes 0..7 are diagonals -8..-1 (rseq[k - 8 + i]), lanes 8..15 diagonals +1..+8
 * (rseq[k - 7 + i]); lane i is real when 7 - min(v, k) < i < 8 + min(v, L - 1 - k). */
template <int M, bool SAB>
static BWA_EXC_TGT BWA_EXC_NOINLINE bool bwa_diag_excursions_vec8(const int8_t *mat, int amax, int o_min, int e_pair, int v,
                                                 int L, const uint8_t *query, const uint8_t *rseq)
{
    alignas(16) int8_t col[M][16];
    bwa_exc_columns<M>(mat, col);
    const bwa_exc_ends ends(rseq, L);
    const int vm = SAB ? v - 1 : v;
    const __m256i lane = _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
    const __m256i pen = _mm256_set1_epi16(BWA_EXC_PEN), neg = _mm256_set1_epi16(INT16_MIN);
    const __m256i inner = bwa_exc_mask8(lane, vm, vm);
    __m256i g = neg;
    bwa_exc_state st;
    for (int k = 0; k < L; ++k) {
        const int qk = query[k], s = mat[rseq[k] * M + qk];
        if (st.fresh && s == amax) continue;
        const int enter = st.enter(o_min);
        const __m128i idx = _mm_unpacklo_epi64(_mm_loadl_epi64((const __m128i *) ends.lo(rseq, k, 8)),
                                               _mm_loadl_epi64((const __m128i *) ends.hi(rseq, L, k, 8)));
        const __m128i c8 = _mm_shuffle_epi8(_mm_load_si128((const __m128i *) col[qk]), idx);
        const __m256i m = k >= vm && k + vm < L ? inner : bwa_exc_mask8(lane, vm < k ? vm : k, vm < L - 1 - k ? vm : L - 1 - k);
        const __m256i c = _mm256_blendv_epi8(pen, _mm256_cvtepi8_epi16(c8), m);
        g = _mm256_add_epi16(_mm256_sub_epi16(c, _mm256_set1_epi16((int16_t) s)),
                             _mm256_max_epi16(g, _mm256_set1_epi16((int16_t) enter)));
        const int gmax = bwa_exc_hmax(g);
        if (!st.close(s, gmax, o_min, e_pair)) return false;
        if (st.fresh) g = neg;
    }
    return true;
}

/* 8 < v <= 16: lo lane i is diagonal -(16 - i) (rseq[k - 16 + i]), real when i > 15 - min(v, k);
 * hi lane i is diagonal +(i + 1) (rseq[k + 1 + i]), real when i < min(v, L - 1 - k). */
template <int M, bool SAB>
static BWA_EXC_TGT BWA_EXC_NOINLINE bool bwa_diag_excursions_vec16(const int8_t *mat, int amax, int o_min, int e_pair, int v,
                                                  int L, const uint8_t *query, const uint8_t *rseq)
{
    alignas(16) int8_t col[M][16];
    bwa_exc_columns<M>(mat, col);
    const bwa_exc_ends ends(rseq, L);
    const int vm = SAB ? v - 1 : v;
    const __m256i lane = _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
    const __m256i pen = _mm256_set1_epi16(BWA_EXC_PEN), neg = _mm256_set1_epi16(INT16_MIN);
#define BWA_EXC_MLO(ll) _mm256_cmpgt_epi16(lane, _mm256_set1_epi16((int16_t) (15 - (ll))))
#define BWA_EXC_MHI(lr) _mm256_cmpgt_epi16(_mm256_set1_epi16((int16_t) (lr)), lane)
    const __m256i inner_lo = BWA_EXC_MLO(vm), inner_hi = BWA_EXC_MHI(vm);
    __m256i glo = neg, ghi = neg;
    bwa_exc_state st;
    for (int k = 0; k < L; ++k) {
        const int qk = query[k], s = mat[rseq[k] * M + qk];
        if (st.fresh && s == amax) continue;
        const int enter = st.enter(o_min);
        const __m128i ilo = _mm_loadu_si128((const __m128i *) ends.lo(rseq, k, 16));
        const __m128i ihi = _mm_loadu_si128((const __m128i *) ends.hi(rseq, L, k, 16));
        const __m128i t = _mm_load_si128((const __m128i *) col[qk]);
        const __m128i clo8 = _mm_shuffle_epi8(t, ilo), chi8 = _mm_shuffle_epi8(t, ihi);
        const bool in = k >= vm && k + vm < L;
        const __m256i mlo = in ? inner_lo : BWA_EXC_MLO(vm < k ? vm : k);
        const __m256i mhi = in ? inner_hi : BWA_EXC_MHI(vm < L - 1 - k ? vm : L - 1 - k);
        const __m256i sv = _mm256_set1_epi16((int16_t) s), ev = _mm256_set1_epi16((int16_t) enter);
        glo = _mm256_add_epi16(_mm256_sub_epi16(_mm256_blendv_epi8(pen, _mm256_cvtepi8_epi16(clo8), mlo), sv),
                               _mm256_max_epi16(glo, ev));
        ghi = _mm256_add_epi16(_mm256_sub_epi16(_mm256_blendv_epi8(pen, _mm256_cvtepi8_epi16(chi8), mhi), sv),
                               _mm256_max_epi16(ghi, ev));
        const int gmax = bwa_exc_hmax(_mm256_max_epi16(glo, ghi));
        if (!st.close(s, gmax, o_min, e_pair)) return false;
        if (st.fresh) glo = ghi = neg;
    }
    return true;
#undef BWA_EXC_MLO
#undef BWA_EXC_MHI
}
#define BWA_EXC_VEC 1

#elif defined(__aarch64__)

/* v <= 8: lo lane i is diagonal -(8 - i) (rseq[k - 8 + i]), real when i > 7 - min(v, k); hi lane i
 * is diagonal +(i + 1) (rseq[k + 1 + i]), real when i < min(v, L - 1 - k). */
template <int M, bool SAB>
static BWA_EXC_NOINLINE bool bwa_diag_excursions_vec8(const int8_t *mat, int amax, int o_min, int e_pair, int v,
                                     int L, const uint8_t *query, const uint8_t *rseq)
{
    alignas(16) int8_t col[M][16];
    bwa_exc_columns<M>(mat, col);
    const bwa_exc_ends ends(rseq, L);
    const int vm = SAB ? v - 1 : v;
    static const int16_t lane_init[8] = {0, 1, 2, 3, 4, 5, 6, 7};
    const int16x8_t lane = vld1q_s16(lane_init);
    const int16x8_t pen = vdupq_n_s16(BWA_EXC_PEN), neg = vdupq_n_s16(INT16_MIN);
    auto mask_lo = [&](int ll) { return vcgtq_s16(lane, vdupq_n_s16((int16_t) (7 - ll))); };
    auto mask_hi = [&](int lr) { return vcltq_s16(lane, vdupq_n_s16((int16_t) lr)); };
    const uint16x8_t inner_lo = mask_lo(vm), inner_hi = mask_hi(vm);
    int16x8_t glo = neg, ghi = neg;
    bwa_exc_state st;
    for (int k = 0; k < L; ++k) {
        const int qk = query[k], s = mat[rseq[k] * M + qk];
        if (st.fresh && s == amax) continue;
        const int enter = st.enter(o_min);
        const uint8x16_t idx = vcombine_u8(vld1_u8(ends.lo(rseq, k, 8)), vld1_u8(ends.hi(rseq, L, k, 8)));
        const int8x16_t c8 = vqtbl1q_s8(vld1q_s8(col[qk]), idx);
        const bool in = k >= vm && k + vm < L;
        const uint16x8_t mlo = in ? inner_lo : mask_lo(vm < k ? vm : k);
        const uint16x8_t mhi = in ? inner_hi : mask_hi(vm < L - 1 - k ? vm : L - 1 - k);
        const int16x8_t sv = vdupq_n_s16((int16_t) s), ev = vdupq_n_s16((int16_t) enter);
        glo = vaddq_s16(vsubq_s16(vbslq_s16(mlo, vmovl_s8(vget_low_s8(c8)), pen), sv), vmaxq_s16(glo, ev));
        ghi = vaddq_s16(vsubq_s16(vbslq_s16(mhi, vmovl_high_s8(c8), pen), sv), vmaxq_s16(ghi, ev));
        const int gmax = vmaxvq_s16(vmaxq_s16(glo, ghi));
        if (!st.close(s, gmax, o_min, e_pair)) return false;
        if (st.fresh) glo = ghi = neg;
    }
    return true;
}

/* 8 < v <= 16: lo lanes 0..15 (two vectors) are diagonals -(16 - i) (rseq[k - 16 + i]), real when
 * i > 15 - min(v, k); hi lanes 0..15 diagonals +(i + 1) (rseq[k + 1 + i]), real when
 * i < min(v, L - 1 - k). */
template <int M, bool SAB>
static BWA_EXC_NOINLINE bool bwa_diag_excursions_vec16(const int8_t *mat, int amax, int o_min, int e_pair, int v,
                                      int L, const uint8_t *query, const uint8_t *rseq)
{
    alignas(16) int8_t col[M][16];
    bwa_exc_columns<M>(mat, col);
    const bwa_exc_ends ends(rseq, L);
    const int vm = SAB ? v - 1 : v;
    static const int16_t lane_init[16] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
    const int16x8_t lane0 = vld1q_s16(lane_init), lane1 = vld1q_s16(lane_init + 8);
    const int16x8_t pen = vdupq_n_s16(BWA_EXC_PEN), neg = vdupq_n_s16(INT16_MIN);
    struct m2 { uint16x8_t a, b; };
    auto mask_lo = [&](int ll) {
        const int16x8_t t = vdupq_n_s16((int16_t) (15 - ll));
        return m2{vcgtq_s16(lane0, t), vcgtq_s16(lane1, t)};
    };
    auto mask_hi = [&](int lr) {
        const int16x8_t t = vdupq_n_s16((int16_t) lr);
        return m2{vcltq_s16(lane0, t), vcltq_s16(lane1, t)};
    };
    const m2 inner_lo = mask_lo(vm), inner_hi = mask_hi(vm);
    int16x8_t g0 = neg, g1 = neg, g2 = neg, g3 = neg;
    bwa_exc_state st;
    for (int k = 0; k < L; ++k) {
        const int qk = query[k], s = mat[rseq[k] * M + qk];
        if (st.fresh && s == amax) continue;
        const int enter = st.enter(o_min);
        const uint8x16_t ilo = vld1q_u8(ends.lo(rseq, k, 16)), ihi = vld1q_u8(ends.hi(rseq, L, k, 16));
        const int8x16_t t = vld1q_s8(col[qk]);
        const int8x16_t clo = vqtbl1q_s8(t, ilo), chi = vqtbl1q_s8(t, ihi);
        const bool in = k >= vm && k + vm < L;
        const m2 mlo = in ? inner_lo : mask_lo(vm < k ? vm : k);
        const m2 mhi = in ? inner_hi : mask_hi(vm < L - 1 - k ? vm : L - 1 - k);
        const int16x8_t sv = vdupq_n_s16((int16_t) s), ev = vdupq_n_s16((int16_t) enter);
        g0 = vaddq_s16(vsubq_s16(vbslq_s16(mlo.a, vmovl_s8(vget_low_s8(clo)), pen), sv), vmaxq_s16(g0, ev));
        g1 = vaddq_s16(vsubq_s16(vbslq_s16(mlo.b, vmovl_high_s8(clo), pen), sv), vmaxq_s16(g1, ev));
        g2 = vaddq_s16(vsubq_s16(vbslq_s16(mhi.a, vmovl_s8(vget_low_s8(chi)), pen), sv), vmaxq_s16(g2, ev));
        g3 = vaddq_s16(vsubq_s16(vbslq_s16(mhi.b, vmovl_high_s8(chi), pen), sv), vmaxq_s16(g3, ev));
        const int gmax = vmaxvq_s16(vmaxq_s16(vmaxq_s16(g0, g1), vmaxq_s16(g2, g3)));
        if (!st.close(s, gmax, o_min, e_pair)) return false;
        if (st.fresh) g0 = g1 = g2 = g3 = neg;
    }
    return true;
}
#define BWA_EXC_VEC 1
#endif

#ifdef BWA_EXC_RUNTIME
/* Only in a TU compiled below AVX2 (an AVX2 or AVX-512BW build has the vector form natively): the
 * gate meth_model.cpp's labeller shares (AVX2 on the CPU, BWAMEM3_FORCE_TIER honoured). */
static bool bwa_exc_vec_ok()
{
    static const bool ok = bwamem3_x86_avx2_usable();
    return ok;
}
#else
static inline bool bwa_exc_vec_ok() { return true; }
#endif

/* Whether the int16 lanes run the scan: a vector form on this CPU and the bound above holds. The
 * dispatch and the test hook share this one predicate. */
static inline bool bwa_exc_vec_applies(int o_min, int v)
{
#ifdef BWA_EXC_VEC
    return bwa_exc_vec_ok() && o_min >= 0 && o_min <= BWA_EXC_VEC_OMAX && v >= 1 && v <= BWA_EXC_MAX_V;
#else
    (void) o_min; (void) v;
    return false;
#endif
}

/* The scan's dispatch: the int16 lanes when the bound above holds, the scalar otherwise. */
template <int M>
static bool bwa_diag_excursions_cannot_gain(const int8_t *mat, int amax, int o_min, int e_pair, int v,
                                            int L, const uint8_t *query, const uint8_t *rseq)
{
#ifdef BWA_EXC_VEC
    static_assert(M <= 16, "bases index a 16-byte table");
    if (bwa_exc_vec_applies(o_min, v))
        return v <= 8 ? bwa_diag_excursions_vec8<M, false>(mat, amax, o_min, e_pair, v, L, query, rseq)
                      : bwa_diag_excursions_vec16<M, false>(mat, amax, o_min, e_pair, v, L, query, rseq);
#endif
    return bwa_diag_excursions_scalar<M>(mat, amax, o_min, e_pair, v, L, query, rseq);
}

}  // namespace

/* Test hook (see bwa.h): the scan for alphabet M (5 or 7) by path 0 (scalar), 1 (dispatched),
 * 2 (the vector form with diagonal v dropped, the sabotage control) or 3 (the vector form); -1
 * when paths 2 and 3 have no vector form on this tier or the scoring is outside the vector bound
 * (exactly when the dispatch runs the scalar), and on every path for an M other than 5 or 7, a
 * band v outside 1..BWA_EXC_MAX_V (the scalar scan's lanes), a negative L or o_min (no caller
 * passes one), o_min or e_pair above BWA_EXC_COST_MAX (bwa_global_cert_band_m keeps the DP
 * there), or a path outside 0..3. */
int bwa_diag_excursions_test(const int8_t *mat, int M, int o_min, int e_pair, int v, int L,
                             const uint8_t *query, const uint8_t *rseq, int path)
{
    if ((M != 5 && M != 7) || v < 1 || v > BWA_EXC_MAX_V || L < 0 || o_min < 0 || o_min > BWA_EXC_COST_MAX ||
        e_pair > BWA_EXC_COST_MAX || path < 0 || path > 3)
        return -1;
    /* Hide the checked range from the optimiser: the scans are static, so a range every caller
     * guarantees would otherwise be folded into the production scans' code. */
    __asm__ volatile("" : "+r"(v), "+r"(L), "+r"(o_min), "+r"(e_pair));
    const int amax = bwa_mat_max(mat, M * M);
    if (path == 0)
        return M == 5 ? bwa_diag_excursions_scalar<5>(mat, amax, o_min, e_pair, v, L, query, rseq)
                      : bwa_diag_excursions_scalar<7>(mat, amax, o_min, e_pair, v, L, query, rseq);
    if (path == 1)
        return M == 5 ? bwa_diag_excursions_cannot_gain<5>(mat, amax, o_min, e_pair, v, L, query, rseq)
                      : bwa_diag_excursions_cannot_gain<7>(mat, amax, o_min, e_pair, v, L, query, rseq);
#ifdef BWA_EXC_VEC
    if (!bwa_exc_vec_applies(o_min, v)) return -1;
    if (path == 3)
        return M == 5 ? (v <= 8 ? bwa_diag_excursions_vec8<5, false>(mat, amax, o_min, e_pair, v, L, query, rseq)
                                : bwa_diag_excursions_vec16<5, false>(mat, amax, o_min, e_pair, v, L, query, rseq))
                      : (v <= 8 ? bwa_diag_excursions_vec8<7, false>(mat, amax, o_min, e_pair, v, L, query, rseq)
                                : bwa_diag_excursions_vec16<7, false>(mat, amax, o_min, e_pair, v, L, query, rseq));
    if (M == 5)
        return v <= 8 ? bwa_diag_excursions_vec8<5, true>(mat, amax, o_min, e_pair, v, L, query, rseq)
                      : bwa_diag_excursions_vec16<5, true>(mat, amax, o_min, e_pair, v, L, query, rseq);
    return v <= 8 ? bwa_diag_excursions_vec8<7, true>(mat, amax, o_min, e_pair, v, L, query, rseq)
                  : bwa_diag_excursions_vec16<7, true>(mat, amax, o_min, e_pair, v, L, query, rseq);
#else
    return -1;
#endif
}
#undef BWA_EXC_TGT
#undef BWA_EXC_RUNTIME
#undef BWA_EXC_NOINLINE
#undef BWA_EXC_VEC

/* bwa_global_cert_band over a matrix of alphabet size M (row stride M). diag_ok (optional): set to
 * whether the diagonal is provably the traceback even though kc > 0 (equal lengths only; see
 * bwa_diag_excursions_cannot_gain). */
template <int M>
static int bwa_global_cert_band_m(const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins,
                                  int qlen, const uint8_t *query, int tlen, const uint8_t *rseq,
                                  bool *diag_ok = nullptr)
{
    if (diag_ok) *diag_ok = false;
    const int amax = bwa_mat_max(mat, M * M);
    const int64_t slope = (int64_t) amax + e_ins + e_del;
    if (slope <= 0 || o_ins < 0 || o_del < 0 || qlen <= 0 || tlen <= 0) return -1;
    const int64_t d = (int64_t) tlen - qlen, ad = d < 0 ? -d : d;
    const int L = qlen < tlen ? qlen : tlen;
    // column score of the lower-bound alignment
    int64_t cols = 0;
    if (d == 0) {   // ungapped
        for (int k = 0; k < L; ++k) cols += mat[rseq[k] * M + query[k]];
    } else {
        // diagonal 0 before the gap (s0), the end diagonal after it (s1); the best gap
        // position maximises the prefix sum of s0 - s1
        const uint8_t *r1 = d > 0 ? rseq + d : rseq, *q1 = d < 0 ? query - d : query;
        int64_t run = 0, best = 0;
        for (int k = 0; k < L; ++k) {
            const int s0 = mat[rseq[k] * M + query[k]], s1 = mat[r1[k] * M + q1[k]];
            cols += s1;
            run += s0 - s1;
            best = run > best ? run : best;
        }
        cols += best;
    }
    // U0 - s_lb: the lower bound's gap open and extensions cancel against U0's
    const int64_t o_other = d > 0 ? o_ins : d < 0 ? o_del : (int64_t) o_ins + o_del;
    const int64_t num = (int64_t) amax * L - cols - o_other;
    const int64_t kc = ad + (num < 0 ? 0 : num / slope);
    if (diag_ok && d == 0 && kc > 0) {
        // the diagonal may still be the traceback when no path beats it (see above)
        // (the scan's int arithmetic stays far from overflow with o_min and e_ins + e_del at most
        // BWA_EXC_COST_MAX; larger, unrealistic costs keep the DP)
        const int o_min = o_ins < o_del ? o_ins : o_del;
        const int64_t e_pair = (int64_t) e_ins + e_del;
        *diag_ok = num <= slope ||
                   (kc <= BWA_EXC_MAX_V && o_min <= BWA_EXC_COST_MAX && e_pair <= BWA_EXC_COST_MAX &&
                    bwa_diag_excursions_cannot_gain<M>(mat, amax, o_min, (int) e_pair, (int) kc, L, query, rseq));
    }
    return kc > INT32_MAX ? INT32_MAX : (int) kc;
}

int bwa_global_cert_band(const int8_t mat[25], int o_del, int e_del, int o_ins, int e_ins,
                         int qlen, const uint8_t *query, int tlen, const uint8_t *rseq)
{
    return bwa_global_cert_band_m<5>(mat, o_del, e_del, o_ins, e_ins, qlen, query, tlen, rseq);
}

int bwa_global_diag_certified(const int8_t *mat, int M, int o_del, int e_del, int o_ins, int e_ins,
                              int len, const uint8_t *query, const uint8_t *rseq)
{
    xassert(M == 5 || M == 7, "bwa_global_diag_certified: M must be 5 or 7");
    bool ok = false;
    const int kc = M == 5
        ? bwa_global_cert_band_m<5>(mat, o_del, e_del, o_ins, e_ins, len, query, len, rseq, &ok)
        : bwa_global_cert_band_m<7>(mat, o_del, e_del, o_ins, e_ins, len, query, len, rseq, &ok);
    return kc == 0 || ok;
}

#if defined(__AVX2__)
#include <immintrin.h>

/* bwa_gen_cigar4's loops over an M op, 32 columns at a time (x86 at the avx2 baseline; without
 * __AVX2__, these helpers are not compiled). Bit-identical to the scalar loops: the score
 * is the integer sum of the same mat[r*5 + q] values, the mismatches are found by the same
 * `query != rseq` test and visited in ascending column order, so MD gets the same bytes, and NM
 * counts the columns bwa_nm_edit counts (through cig_nm_edits, its lane-mask form). */

/* mat[r*5 + q] for 32 columns by pshufb: `lo` holds mat[0..15], `hi` mat[16..24], and bit 4 of
 * idx = r*5 + q picks the table. In the op's columns, and in the bytes before the op that
 * cig_blocks' backward remainder load covers, bases are 0..4 (rseq from the 2-bit pac, the
 * query by nst_nt4_table), so idx <= 24. The lanes past the op in its forward remainder load
 * can hold any byte (the reference headroom past rlen holds zeros from the scratch's growth, an
 * earlier call's bases, or the unit test's fill), and the 16-bit r << 2 can carry such a byte's
 * top bits into the next-higher lane only. Those lanes are past the op too and masked
 * off, so no kept lane's idx changes. */
struct cig_lut_t { __m256i lo, hi; };

static inline cig_lut_t cig_lut_make(const int8_t mat[25])
{
    const __m128i lo = _mm_loadu_si128((const __m128i *) mat);
    const __m128i hi = _mm_srli_si128(_mm_loadu_si128((const __m128i *) (mat + 9)), 7); // mat[16..24], then 0s
    return cig_lut_t{ _mm256_broadcastsi128_si256(lo), _mm256_broadcastsi128_si256(hi) };
}

static inline __m256i cig_lut_get(const cig_lut_t &t, __m256i r, __m256i q)
{
    const __m256i idx = _mm256_add_epi8(_mm256_add_epi8(_mm256_slli_epi16(r, 2), r), q);
    // blendv reads bit 7 of each byte, which the 16-bit shift fills from bit 4 of the same byte
    return _mm256_blendv_epi8(_mm256_shuffle_epi8(t.lo, idx), _mm256_shuffle_epi8(t.hi, idx),
                              _mm256_slli_epi16(idx, 3));
}

// acc (8 int32 lanes) += the 32 signed bytes of v
static inline __m256i cig_acc(__m256i acc, __m256i v)
{
    const __m256i s16 = _mm256_maddubs_epi16(_mm256_set1_epi8(1), v); // byte pairs, |sum| <= 256
    return _mm256_add_epi32(acc, _mm256_madd_epi16(s16, _mm256_set1_epi16(1)));
}

static inline int cig_hsum(__m256i acc)
{
    __m128i s = _mm_add_epi32(_mm256_castsi256_si128(acc), _mm256_extracti128_si256(acc, 1));
    s = _mm_add_epi32(s, _mm_shuffle_epi32(s, 0x4e));
    s = _mm_add_epi32(s, _mm_shuffle_epi32(s, 0xb1));
    return _mm_cvtsi128_si32(s);
}

// columns whose query and reference bytes differ, as a lane mask
static inline uint32_t cig_mismatch(__m256i q, __m256i r)
{
    return ~(uint32_t) _mm256_movemask_epi8(_mm256_cmpeq_epi8(q, r));
}
#endif

#if defined(__aarch64__) || defined(__ARM_NEON)
#include "neon_utils.h"

/* M=5 only. Full blocks stay inside each M op; the existing scalar loops own
 * the tails, so neither sequence needs padding or an overlapping load. */
static inline int8x16x2_t cig_neon_lut_make(const int8_t mat[25])
{
    const int8x16_t hi = vld1q_s8(mat + 9);
    return int8x16x2_t{{vld1q_s8(mat), vextq_s8(hi, vdupq_n_s8(0), 7)}};
}

static inline int8x16_t cig_neon_lut_get(const int8x16x2_t &lut, uint8x16_t r, uint8x16_t q)
{
    return vqtbl2q_s8(lut, vaddq_u8(vaddq_u8(vshlq_n_u8(r, 2), r), q));
}

static inline int32x4_t cig_neon_acc(int32x4_t acc, int8x16_t scores)
{
    return vpadalq_s16(acc, vpaddlq_s8(scores));
}

template <class V>
static inline int cig_neon_nm(uint8x16_t q, uint8x16_t r, int nm_from_mat, V &&mat_v)
{
    uint8x16_t edits = vmvnq_u8(vceqq_u8(q, r));
    if (nm_from_mat) edits = vandq_u8(edits, vcltq_s8(mat_v(), vdupq_n_s8(0)));
    return vaddvq_u8(vshrq_n_u8(edits, 7));
}
#endif

/* Whether an aligned column (reference code r, query base q) is an edit for NM: a literal
 * difference (of r's plain base), and with `nm_from_mat` only one the matrix penalises (see
 * bwa_gen_cigar4), read at r's own row, so under --meth-context cpg a conversion at a CpG
 * (C5/G6) is free and one at a plain C/G is not. The rule has two forms, which must change
 * together, or an XA hit's NM drifts from its primary's:
 *   - bwa_nm_edit, per column: the MD-building walk, the scalar remainder loops of the MD-free
 *     walks, and the whole of every walk on a target without vector walks or at M = 7;
 *   - cig_nm_edits (AVX2 lane mask) and cig_neon_nm (NEON count): the vector blocks of the
 *     MD-free walks at M = 5 only; both compare raw bytes and read a 25-entry matrix.
 * test/unit/test_gen_cigar_no_md.cpp checks NM from both walks against a naive CIGAR walk. */
template <int M>
static inline int bwa_nm_edit(const int8_t *mat, uint8_t r, uint8_t q, int nm_from_mat)
{
    return bwa_ref_base<M>(r) != q && (!nm_from_mat || mat[r * M + q] < 0);
}

#if defined(__AVX2__)
/* bwa_nm_edit over the lanes in `keep`, as a lane mask: the lanes whose bytes differ and, with
 * `nm_from_mat`, whose mat[r*5 + q] is negative. mat_v() returns those 32 matrix values
 * (cig_lut_get); it is called only under nm_from_mat, so a walk that has not built the table
 * need not. */
template <class V>
static inline uint32_t cig_nm_edits(__m256i qv, __m256i rv, uint32_t keep, int nm_from_mat, V &&mat_v)
{
    uint32_t ed = cig_mismatch(qv, rv) & keep;
    if (nm_from_mat) ed &= (uint32_t) _mm256_movemask_epi8(mat_v()); // mat[r*5 + q] < 0
    return ed;
}
#endif

/* Bytes bwa_gen_cigar4's reference scratch keeps past rlen. Never written by the reference
 * fetch; zeroed when the scratch grows, so every byte is initialised, and otherwise holding
 * whatever an earlier call left. cig_blocks' forward remainder load reads up to 31 of them
 * (static_assert below). */
static constexpr int GEN_CIGAR_RSEQ_HEADROOM = 64;

#if defined(__AVX2__)
/* Calls f(qv, rv, keep, keepv, base) over columns [0, len) of an M op whose query starts at q
 * (q_before bytes of the query before it, q_after from it to the query's end) and whose reference
 * starts at r (r_before bytes before it). Lane j of a call is column base + j; keep (a lane mask)
 * holds the lanes that are columns of the op not visited before. Full blocks of 32 come first;
 * the last len % 32 columns are one load ending at len when both sides have the bytes before it,
 * else one load from the remainder's start when the query has 32 bytes from there (the reference
 * always has: its end is at most rlen, and bwa_gen_cigar4 keeps GEN_CIGAR_RSEQ_HEADROOM bytes
 * past rlen). keepv is keep as 0xff bytes for the full blocks and the load ending at len; the
 * forward load passes it as zero, since no f that reads keepv reaches that load: the ungapped
 * score walks pass q_before = r_before = 0 and q_after = len, so a remainder there is either
 * after a full block (the load ending at len) or the whole of a short op (q_after < 32). Returns
 * the columns visited, len unless a short op near the buffers' ends leaves the rest to a scalar
 * loop. */
template <class F>
static inline int cig_blocks(const uint8_t *q, const uint8_t *r, int len, int q_before, int q_after, int r_before, F &&f)
{
    const __m256i all = _mm256_set1_epi8(-1);
    int i = 0;
    for (; i + 32 <= len; i += 32)
        f(_mm256_loadu_si256((const __m256i *) (q + i)), _mm256_loadu_si256((const __m256i *) (r + i)), 0xffffffffu, all, i);
    const int rem = len - i;
    if (rem == 0) return len;
    if (q_before + len >= 32 && r_before + len >= 32) { // lanes 32 - rem .. 31 are new
        const __m256i iota = _mm256_setr_epi8(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
                                              16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31);
        const int b = len - 32;
        f(_mm256_loadu_si256((const __m256i *) (q + b)), _mm256_loadu_si256((const __m256i *) (r + b)),
          ~0u << (32 - rem), _mm256_cmpgt_epi8(iota, _mm256_set1_epi8((char) (31 - rem))), b);
        return len;
    }
    if (q_after - i >= 32) { // lanes 0 .. rem - 1; the reference load reads up to 31 bytes past r + len
        f(_mm256_loadu_si256((const __m256i *) (q + i)), _mm256_loadu_si256((const __m256i *) (r + i)),
          (1u << rem) - 1, _mm256_setzero_si256(), i);
        return len;
    }
    return i;
}
static_assert(GEN_CIGAR_RSEQ_HEADROOM >= 31,
              "cig_blocks' forward remainder load reads up to 31 bytes past an M op ending at rlen");
#endif

/* bwa_diag_score5 for a stretch inside longer buffers: query has q_before bytes before it and
 * q_after from its start to its end, rseq r_before and r_after likewise (all bases 0..4). The
 * last L % W columns (W = 32 on AVX2, 16 on NEON) are one masked block, loaded ending at L when
 * both buffers have the bytes before it, else from the remainder's start when both have W bytes
 * from there, else summed by the scalar loop. Every lane read is inside the two buffers, and a
 * masked lane's byte (0..4 before the stretch, anything past it) changes no kept lane's table
 * index (see cig_lut_t / cig_neon_lut_make). Same integer sum as the per-column loop. */
int bwa_diag_score5_in(const int8_t *mat, int L, const uint8_t *query, const uint8_t *rseq,
                       int q_before, int q_after, int r_before, int r_after)
{
    int sc = 0, i = 0;
#if defined(__AVX2__)
    if (L >= 8) {
        const cig_lut_t lut = cig_lut_make(mat);
        const __m256i iota = _mm256_setr_epi8(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
                                              16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31);
        __m256i acc = _mm256_setzero_si256();
        for (; i + 32 <= L; i += 32)
            acc = cig_acc(acc, cig_lut_get(lut, _mm256_loadu_si256((const __m256i *) (rseq + i)),
                                           _mm256_loadu_si256((const __m256i *) (query + i))));
        const int rem = L - i;
        if (rem > 0) {
            if (q_before + L >= 32 && r_before + L >= 32) { // lanes 32 - rem .. 31 are new
                const int b = L - 32;
                const __m256i keep = _mm256_cmpgt_epi8(iota, _mm256_set1_epi8((char) (31 - rem)));
                acc = cig_acc(acc, _mm256_and_si256(keep, cig_lut_get(lut, _mm256_loadu_si256((const __m256i *) (rseq + b)),
                                                                      _mm256_loadu_si256((const __m256i *) (query + b)))));
                i = L;
            } else if (q_after - i >= 32 && r_after - i >= 32) { // lanes 0 .. rem - 1
                const __m256i keep = _mm256_cmpgt_epi8(_mm256_set1_epi8((char) rem), iota);
                acc = cig_acc(acc, _mm256_and_si256(keep, cig_lut_get(lut, _mm256_loadu_si256((const __m256i *) (rseq + i)),
                                                                      _mm256_loadu_si256((const __m256i *) (query + i)))));
                i = L;
            }
        }
        sc = cig_hsum(acc);
    }
#elif defined(__aarch64__) || defined(__ARM_NEON)
    if (L >= 8) {
        static const uint8_t iota_b[16] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
        const int8x16x2_t lut = cig_neon_lut_make(mat);
        const uint8x16_t iota = vld1q_u8(iota_b);
        int32x4_t acc = vdupq_n_s32(0);
        for (; i + 16 <= L; i += 16)
            acc = cig_neon_acc(acc, cig_neon_lut_get(lut, vld1q_u8(rseq + i), vld1q_u8(query + i)));
        const int rem = L - i;
        if (rem > 0) {
            if (q_before + L >= 16 && r_before + L >= 16) { // lanes 16 - rem .. 15 are new
                const int b = L - 16;
                const uint8x16_t keep = vcgtq_u8(iota, vdupq_n_u8((uint8_t) (15 - rem)));
                acc = cig_neon_acc(acc, vandq_s8(cig_neon_lut_get(lut, vld1q_u8(rseq + b), vld1q_u8(query + b)),
                                                 vreinterpretq_s8_u8(keep)));
                i = L;
            } else if (q_after - i >= 16 && r_after - i >= 16) { // lanes 0 .. rem - 1
                const uint8x16_t keep = vcltq_u8(iota, vdupq_n_u8((uint8_t) rem));
                acc = cig_neon_acc(acc, vandq_s8(cig_neon_lut_get(lut, vld1q_u8(rseq + i), vld1q_u8(query + i)),
                                                 vreinterpretq_s8_u8(keep)));
                i = L;
            }
        }
        sc = vaddvq_s32(acc);
    }
#else
    (void) q_before; (void) q_after; (void) r_before; (void) r_after;
#endif
    for (; i < L; ++i) sc += mat[rseq[i] * 5 + query[i]];
    return sc;
}

/* bwa_gen_cigar4's reference window scratch, one per thread. */
static inline u8vec_scratch_t &bwa_gen_cigar_rseq_scratch()
{
    static thread_local u8vec_scratch_t t_rseq;
    return t_rseq;
}

/* The scratch, grown to at least `want` bytes. Bytes added by a growth are zeroed (once per
 * growth, not per call), so the headroom past rlen that the reference fetch never writes is
 * still initialised memory when cig_blocks' masked-off lanes read it. */
static inline uint8_t *bwa_gen_cigar_rseq_reserve(size_t want)
{
    u8vec_t &v = bwa_gen_cigar_rseq_scratch().v;
    if (v.m < want) {
        const size_t old = v.m;
        kv_resize(uint8_t, v, want);
        memset(v.a + old, 0, want - old);
    }
    return v.a;
}

/* Test-only: grows this thread's scratch to at least `min_size` bytes and fills all of it with
 * `byte`. A following bwa_gen_cigar4 call on the thread whose window needs no more than that
 * overwrites only [0, rlen), so its headroom holds `byte`; the unit test puts bytes with the
 * high bits set there to pin that the vector walks mask every lane past the op. Not called on
 * any production path, which pays nothing for it. */
extern "C" void bwa_gen_cigar_fill_rseq_scratch(size_t min_size, int byte)
{
    xassert(byte >= 0 && byte <= 255, "bwa_gen_cigar_fill_rseq_scratch: byte must be 0..255");
    bwa_gen_cigar_rseq_reserve(min_size);
    u8vec_t &v = bwa_gen_cigar_rseq_scratch().v;
    memset(v.a, byte, v.m);
}

/* Generate CIGAR when the alignment end points are known.
 *
 * MD (built when `want_md` is 1) lists every column whose bases differ literally
 * (`query != rseq`), so CIGAR + SEQ + MD rebuilds the packed reference (the real one,
 * except that an ambiguous base is the random A/C/G/T the index stored for it). With
 * `want_md` 2 (--md short) it lists only the mismatches NM counts, so under
 * `nm_from_mat` a matrix-freed conversion reads as a match; with `nm_from_mat` 0
 * that is every mismatch, the same MD as 1. `nm_from_mat` selects which
 * of those columns NM counts:
 *   0 (default, non-meth): every one -- the historical bwa behaviour, byte-for-byte.
 *   1 (--meth): only those the SCORING MATRIX penalises (`mat[ref*5 + query] < 0`).
 *     Under --meth `mat` is the per-hypothesis asymmetric matrix whose
 *     bisulfite-conversion cell is set to the match score (or 0 under
 *     `neutral`; mem_opt_fill_meth_mat), so a C->T (OT) / G->A (OB) conversion
 *     is not an edit for NM, exactly as it is not for the DP, but MD still
 *     lists it. See the policy note in mem_reg2aln().
 *
 * The matrix is safe to reuse here because the NM (and MD) pass and the DP share BOTH
 * buffers and frame: on the reverse strand (rb >= l_pac) `query`/`rseq` are
 * reversed in place above and the caller has already flipped the OT/OB
 * hypothesis to match, so `mat` indexes the same way in both passes.
 *
 * `want_md` 0 skips the MD string: NM is counted over the same CIGAR ops with the
 * same rule (bwa_nm_edit per column, cig_nm_edits for the vector blocks under __AVX2__), but
 * nothing is appended to the CIGAR buffer, which then holds just the n_cigar ops (no trailing
 * NUL). For callers that never read MD (the XA hits in mem_gen_alt). */
template <int M>
static uint32_t *bwa_gen_cigar4_m(const int8_t *mat, const bntseq_t *bns, int o_del, int e_del, int o_ins, int e_ins, int w_, int64_t l_pac, const uint8_t *pac, int l_query, uint8_t *query, int64_t rb, int64_t re, int *score, int *n_cigar, int *NM, int nm_from_mat, int want_md)
{
    uint32_t *cigar = 0;
    uint8_t *rseq;
    int i;
    int64_t rlen;
    kstring_t str;
    const char *int2base;

    if (n_cigar) *n_cigar = 0;
    if (NM) *NM = -1;
    if (l_query <= 0 || rb >= re || (rb < l_pac && re > l_pac)) return 0; // reject if negative length or bridging the forward and reverse strand
    // GEN_CIGAR_RSEQ_HEADROOM bytes past rlen for cig_blocks' forward remainder load
    rseq = bwa_gen_cigar_rseq_reserve((size_t)(re - rb) + GEN_CIGAR_RSEQ_HEADROOM);
    bns_get_seq_into(l_pac, pac, rb, re, rseq, &rlen);
    if (re - rb != rlen) goto ret_gen_cigar; // possible if out of range
    if (M == METH_M) {
        /* --meth-context cpg: label the window in its fetch frame, before the
         * reversal below (labels are per base, so they survive it). Its
         * contig is that of the window's first base. */
        int is_rev_w;
        const int rid_w = bns_pos2rid(bns, bns_depos(bns, rb, &is_rev_w));
        meth_label_window(rseq, rlen, rb, rid_w, bns, pac, NULL);
    }
    if (rb >= l_pac) { // then reverse both query and rseq; this is to ensure indels to be placed at the leftmost position
        // vector blocks from both ends (seq_reverse.h); clang 19 leaves the swap loops scalar
        seq_reverse_inplace(query, l_query);
        seq_reverse_inplace(rseq, (int)rlen);
    }
    /* No gap, so no DP: an equal-length region whose band is 0 (below), one whose
     * certified band is 0 (bwa_global_cert_band: every gapped path scores below the
     * ungapped one), or one whose band is above 0 but whose diagonal is certified (diag_ok:
     * no gapped path scores above the ungapped one, and ksw_global2 keeps the diagonal on a
     * tie). Braced so that the `goto ret_gen_cigar` above does not jump over the
     * initialisation of its locals. */
    {
        int ungapped = (l_query == re - rb && w_ == 0);
        int w = 0;
        if (!ungapped) {
            const int min_w = abs(rlen - l_query) + 3;
            w = bwa_gen_cigar_band(mat[0], o_del, e_del, o_ins, e_ins, w_, l_query, rlen);
            // the certified band, when narrower: same score and CIGAR (bwa_global_cert_band)
            // Unequal lengths keep the floor min_w (the wavefront kernels' proof needs it), so
            // there the certificate can only help when w is above it. kc is at least
            // |rlen - l_query|, so kc == 0 (no DP) only happens at equal lengths.
            if (rlen == l_query || w > min_w) {
                bool diag_ok = false;
                const int kc = bwa_global_cert_band_m<M>(mat, o_del, e_del, o_ins, e_ins, l_query, query, (int)rlen, rseq, &diag_ok);
                if (kc == 0 || diag_ok) ungapped = 1;
                else if (kc > 0 && kc < w) w = rlen == l_query || kc > min_w? kc : min_w;
            }
        }
        if (ungapped) {
            // Reached routinely for provably-ungapped, equal-length alignments. mem_reg2aln()
            // derives the emission band from infer_bw() (bwamem.cpp), which returns 0 whenever
            // the score deficit is below the two-gap threshold -- i.e. no balanced indel could
            // improve the score, so the optimal alignment is gap-free. A zero band lands here
            // and emits the single <len>M CIGAR directly, with no ksw_global2 fill or traceback.
            // (An earlier FIXME here claimed this block was unreachable; that was stale.)
            // bwa_global_cert_band's zero band lands here too, for the same reason, and so does
            // a certified diagonal at a band above 0 (diag_ok), whose DP would return this CIGAR.
            if (n_cigar) {
                cigar = (uint32_t*) malloc(4);
                xassert(cigar != NULL, "out of memory: cigar");
                cigar[0] = l_query<<4 | 0;
                *n_cigar = 1;
            }
            if (!want_md && NM && n_cigar) {
                // the NM walk below over the one M op, fused into the score loop
                int n_mm = 0, sc = 0;
                i = 0;
#if defined(__AVX2__)
                if (M == 5) {
                    const cig_lut_t lut = cig_lut_make(mat);
                    __m256i acc = _mm256_setzero_si256();
                    i = cig_blocks(query, rseq, l_query, 0, l_query, 0,
                                   [&](__m256i qv, __m256i rv, uint32_t keep, __m256i keepv, int) {
                        const __m256i v = cig_lut_get(lut, rv, qv);
                        acc = cig_acc(acc, _mm256_and_si256(v, keepv));
                        n_mm += __builtin_popcount(cig_nm_edits(qv, rv, keep, nm_from_mat, [&] { return v; }));
                    });
                    sc = cig_hsum(acc);
                }
#elif defined(__aarch64__) || defined(__ARM_NEON)
                if (M == 5 && l_query >= 16) {
                    const int8x16x2_t lut = cig_neon_lut_make(mat);
                    int32x4_t acc = vdupq_n_s32(0);
                    for (; l_query - i >= 16; i += 16) {
                        const uint8x16_t qv = vld1q_u8(query + i), rv = vld1q_u8(rseq + i);
                        const int8x16_t v = cig_neon_lut_get(lut, rv, qv);
                        acc = cig_neon_acc(acc, v);
                        n_mm += cig_neon_nm(qv, rv, nm_from_mat, [&] { return v; });
                    }
                    sc = vaddvq_s32(acc);
                }
#endif
                for (; i < l_query; ++i) {
                    sc += mat[rseq[i]*M + query[i]];
                    n_mm += bwa_nm_edit<M>(mat, rseq[i], query[i], nm_from_mat);
                }
                *score = sc;
                *NM = n_mm;
                goto reverse_back;
            }
            {
                int sc = 0;
                i = 0;
#if defined(__AVX2__)
                if (M == 5) {
                    const cig_lut_t lut = cig_lut_make(mat);
                    __m256i acc = _mm256_setzero_si256();
                    i = cig_blocks(query, rseq, l_query, 0, l_query, 0,
                                   [&](__m256i qv, __m256i rv, uint32_t, __m256i keepv, int) {
                        acc = cig_acc(acc, _mm256_and_si256(cig_lut_get(lut, rv, qv), keepv));
                    });
                    sc = cig_hsum(acc);
                }
#elif defined(__aarch64__) || defined(__ARM_NEON)
                if (M == 5 && l_query >= 16) {
                    const int8x16x2_t lut = cig_neon_lut_make(mat);
                    int32x4_t acc = vdupq_n_s32(0);
                    for (; l_query - i >= 16; i += 16)
                        acc = cig_neon_acc(acc, cig_neon_lut_get(lut, vld1q_u8(rseq + i), vld1q_u8(query + i)));
                    sc = vaddvq_s32(acc);
                }
#endif
                for (; i < l_query; ++i)
                    sc += mat[rseq[i]*M + query[i]];
                *score = sc;
            }
        } else {
            // NW alignment
            if (bwa_verbose >= 4) {
                /* Format the three lines, then write them in one call: stdio locks
                 * stderr per call, so a base-by-base fputc let other threads'
                 * messages land mid-line. The buffer is sized exactly and its
                 * allocation checked (bwa's kstring appends do not check theirs);
                 * if the allocation fails the dump is skipped with a one-line note
                 * (debug output only). */
                static const char mid[] = "\n* Global query: ";
                char head[64];
                const int hl = snprintf(head, sizeof head, "* Global bandwidth: %d\n* Global ref:   ", w);
                const size_t need = (size_t)hl + (size_t)rlen + (sizeof mid - 1) + (size_t)l_query + 1;
                char *dbg = (char *)malloc(need);
                if (dbg) {
                    char *o = dbg;
                    memcpy(o, head, (size_t)hl); o += hl;
                    for (i = 0; i < rlen; ++i) *o++ = "ACGTN"[(int)bwa_ref_base<M>(rseq[i])];
                    memcpy(o, mid, sizeof mid - 1); o += sizeof mid - 1;
                    for (i = 0; i < l_query; ++i) *o++ = "ACGTN"[(int)query[i]];
                    *o++ = '\n';
                    fwrite(dbg, 1, (size_t)(o - dbg), stderr);
                    free(dbg);
                } else {
                    fprintf(stderr, "* Global alignment dump skipped: out of memory\n");
                }
            }
            *score = ksw_global2(l_query, query, rlen, rseq, M, mat, o_del, e_del, o_ins, e_ins, w, n_cigar, &cigar);
        }
    } // ungapped / NW block
    if (NM && n_cigar && !want_md) { // compute NM only: the MD walk below without the appends
        int k, x, y, n_mm = 0, n_gap = 0;
#if defined(__AVX2__)
        cig_lut_t lut = {};
        if (M == 5 && nm_from_mat) lut = cig_lut_make(mat); // read only under nm_from_mat, at M = 5
#elif defined(__aarch64__) || defined(__ARM_NEON)
        int8x16x2_t lut = {};
        if (M == 5 && nm_from_mat) lut = cig_neon_lut_make(mat);
#endif
        for (k = 0, x = y = 0; k < *n_cigar; ++k) {
            int op = cigar[k]&0xf, len = cigar[k]>>4;
            if (op == 0) { // match
                i = 0;
#if defined(__AVX2__)
                if (M == 5)
                i = cig_blocks(query + x, rseq + y, len, x, l_query - x, y,
                               [&](__m256i qv, __m256i rv, uint32_t keep, __m256i, int) {
                    n_mm += __builtin_popcount(cig_nm_edits(qv, rv, keep, nm_from_mat,
                                                            [&] { return cig_lut_get(lut, rv, qv); }));
                });
#elif defined(__aarch64__) || defined(__ARM_NEON)
                if (M == 5)
                    for (; i + 16 <= len; i += 16) {
                        const uint8x16_t qv = vld1q_u8(query + x + i), rv = vld1q_u8(rseq + y + i);
                        n_mm += cig_neon_nm(qv, rv, nm_from_mat, [&] { return cig_neon_lut_get(lut, rv, qv); });
                    }
#endif
                for (; i < len; ++i)
                    n_mm += bwa_nm_edit<M>(mat, rseq[y + i], query[x + i], nm_from_mat);
                x += len; y += len;
            } else if (op == 2) { // deletion
                if (k > 0 && k < *n_cigar - 1) n_gap += len; // not if D is the first or the last CIGAR
                y += len;
            } else if (op == 1) x += len, n_gap += len; // insertion
        }
        *NM = n_mm + n_gap;
    } else if (NM && n_cigar) {// compute NM and MD
        int k, x, y, u, n_mm = 0, n_gap = 0;
        str.l = str.m = *n_cigar * 4; str.s = (char*)cigar; // append MD to CIGAR
        int2base = rb < l_pac? "ACGTN" : "TGCAN";
        for (k = 0, x = y = u = 0; k < *n_cigar; ++k) {
            int op, len;
            cigar = (uint32_t*)str.s;
            op  = cigar[k]&0xf, len = cigar[k]>>4;
            if (op == 0) { // match
                // each mismatch p: the u matches since the last edit, then its reference base
                int last = 0; // the op's columns before `last` are in u or already written
                auto put_mismatch = [&](int p) {
                    /* NM increment; see the nm_from_mat contract above */
                    const int edit = bwa_nm_edit<M>(mat, rseq[y + p], query[x + p], nm_from_mat);
                    // short MD (want_md 2) lists only the mismatches NM counts; a
                    // skipped one stays in the run of matches, as `last` is unmoved
                    if (want_md == 2 && !edit) return;
                    u += p - last;
                    kputw(u, &str);
                    kputc(int2base[bwa_ref_base<M>(rseq[y + p])], &str);
                    u = 0; last = p + 1;
                    n_mm += edit;
                };
                i = 0;
#if defined(__AVX2__)
                if (M == 5)
                i = cig_blocks(query + x, rseq + y, len, x, l_query - x, y,
                               [&](__m256i qv, __m256i rv, uint32_t keep, __m256i, int base) {
                    for (uint32_t m = cig_mismatch(qv, rv) & keep; m; m &= m - 1)
                        put_mismatch(base + __builtin_ctz(m));
                });
#elif defined(__aarch64__) || defined(__ARM_NEON)
                if (M == 5)
                    for (; i + 16 <= len; i += 16) {
                        const uint8x16_t qv = vld1q_u8(query + x + i), rv = vld1q_u8(rseq + y + i);
                        for (uint32_t m = neon_movemask_u8(vmvnq_u8(vceqq_u8(qv, rv))); m; m &= m - 1)
                            put_mismatch(i + __builtin_ctz(m));
                    }
#endif
                for (; i < len; ++i)
                    if (query[x + i] != bwa_ref_base<M>(rseq[y + i])) put_mismatch(i);
                u += len - last;
                x += len; y += len;
            } else if (op == 2) { // deletion
                if (k > 0 && k < *n_cigar - 1) { // don't do the following if D is the first or the last CIGAR
                    kputw(u, &str); kputc('^', &str);
                    for (i = 0; i < len; ++i)
                        kputc(int2base[bwa_ref_base<M>(rseq[y+i])], &str);
                    u = 0; n_gap += len;
                }
                y += len;
            } else if (op == 1) x += len, n_gap += len; // insertion
        }
        kputw(u, &str); kputc(0, &str);
        *NM = n_mm + n_gap;
        cigar = (uint32_t*)str.s;
    }
reverse_back:
    if (rb >= l_pac) // reverse back query
        seq_reverse_inplace(query, l_query);

ret_gen_cigar:
    /* rseq aliases the thread-local scratch (bwa_gen_cigar_rseq_scratch); do not free. */
    return cigar;
}

uint32_t *bwa_gen_cigar4(const int8_t *mat, int m, const bntseq_t *bns, int o_del, int e_del, int o_ins, int e_ins, int w_, int64_t l_pac, const uint8_t *pac, int l_query, uint8_t *query, int64_t rb, int64_t re, int *score, int *n_cigar, int *NM, int nm_from_mat, int want_md)
{
    if (m == METH_M) {
        xassert(bns != NULL && bns->l_pac == l_pac,
                "bwa_gen_cigar4: the 7-code alphabet needs the reference's bns to label the window");
        return bwa_gen_cigar4_m<METH_M>(mat, bns, o_del, e_del, o_ins, e_ins, w_, l_pac, pac, l_query, query, rb, re, score, n_cigar, NM, nm_from_mat, want_md);
    }
    xassert(m == 5, "bwa_gen_cigar4: alphabet size must be 5 or 7");
    return bwa_gen_cigar4_m<5>(mat, bns, o_del, e_del, o_ins, e_ins, w_, l_pac, pac, l_query, query, rb, re, score, n_cigar, NM, nm_from_mat, want_md);
}

uint32_t *bwa_gen_cigar3(const int8_t mat[25], int o_del, int e_del, int o_ins, int e_ins, int w_, int64_t l_pac, const uint8_t *pac, int l_query, uint8_t *query, int64_t rb, int64_t re, int *score, int *n_cigar, int *NM, int nm_from_mat)
{
    return bwa_gen_cigar4(mat, 5, NULL, o_del, e_del, o_ins, e_ins, w_, l_pac, pac, l_query, query, rb, re, score, n_cigar, NM, nm_from_mat, 1);
}

uint32_t *bwa_gen_cigar2(const int8_t mat[25], int o_del, int e_del, int o_ins, int e_ins, int w_, int64_t l_pac, const uint8_t *pac, int l_query, uint8_t *query, int64_t rb, int64_t re, int *score, int *n_cigar, int *NM)
{
    return bwa_gen_cigar3(mat, o_del, e_del, o_ins, e_ins, w_, l_pac, pac, l_query, query, rb, re, score, n_cigar, NM, 0);
}

uint32_t *bwa_gen_cigar(const int8_t mat[25], int q, int r, int w_, int64_t l_pac, const uint8_t *pac, int l_query, uint8_t *query, int64_t rb, int64_t re, int *score, int *n_cigar, int *NM)
{
    return bwa_gen_cigar2(mat, q, r, q, r, w_, l_pac, pac, l_query, query, rb, re, score, n_cigar, NM);
}


/***********************
 * SAM header routines *
 ***********************/

/* Iterate the records of newline-separated SAM header text.
 *
 * Start with *p at the beginning of the text. Each call sets *line/*len to the
 * next record (newline excluded), advances *p past it, and returns 1; returns 0
 * at end of text. Text with or without a trailing newline both yield exactly
 * the records present -- no phantom empty final record.
 *
 * Exists because this exact walk -- strchr('\n'), length, advance-or-stop --
 * was hand-rolled in six places across three files (fg-labs/bwa-mem3#289),
 * each subtly its own; all six now call here. Callers that care about empty
 * records must still skip them; the iterator reports what is there.
 *
 *     const char *p = hdr_text, *line; size_t len;
 *     while (bwa_hdr_next_line(&p, &line, &len)) { ... }
 */
int bwa_hdr_next_line(const char **p, const char **line, size_t *len)
{
    if (p == NULL || *p == NULL || **p == '\0') return 0;
    const char *start = *p;
    const char *eol = strchr(start, '\n');
    *line = start;
    *len  = eol ? (size_t)(eol - start) : strlen(start);
    *p    = eol ? eol + 1 : start + *len;      /* lands on the NUL when no eol */
    return 1;
}

/* Format the generated @SQ record for contig `ann` into `out` (appended, no
 * trailing newline). Returns 0, or -1 if `out` could not be grown.
 *
 * ONE definition on purpose. This record used to be built independently in
 * three writers -- a snprintf-based writer here, sam_hdr_add_line varargs in
 * bam_writer.cpp, ksprintf in meth_bam.cpp -- and they drifted: AH:* was
 * correct only in this copy, so --bam and --meth lost ALT status for every
 * ALT-aware reference until each copy was fixed separately
 * (fg-labs/bwa-mem3#281); consolidating them so it cannot recur again is
 * fg-labs/bwa-mem3#289. The three sinks all accept SAM header TEXT, so there
 * is no reason for three spellings.
 *
 * Contents match what bwa (bwa.c:430-433) and bwa-mem2 (bwa.cpp:535-548) emit.
 * The DECISION to emit is deliberately NOT here -- each writer gates it
 * differently (-H precedence, sidecar precedence, --meth always-emit) and that
 * is genuine per-path policy.
 *
 * Uses kstring rather than a fixed buffer: the old snprintf into char[512]
 * truncated silently on a long contig name. The one cost of that is that the
 * append can now fail, and ksprintf/kputs swallow their own failures -- so the
 * worst case is reserved up front and the status returned, the same way the
 * MC:Z and SA:Z builders in bam_writer.cpp handle it. Without this, a caller
 * has no way to tell a failed append from a formatted record and would emit
 * (or fputs) a NULL or truncated one. */
int bwa_format_sq_line(kstring_t *out, const bntann1_t *ann)
{
    /* "@SQ\tSN:" + name + "\tLN:" + int + "\tAH:*" + NUL: 7 + 4 + 11 + 5 + 1,
     * rounded up. Pre-sized, the appends below cannot need to grow `out`.
     *
     * The failure test is on `out` rather than a return value because this file
     * uses bwa's kstring.h, whose ks_resize is void and leaves s->s NULL when
     * the realloc fails -- not htslib's, which returns a status. (bam_writer.cpp
     * gets htslib's and can check directly; see the MC:Z path there.) */
    const size_t need = out->l + strlen(ann->name) + 32;
    ks_resize(out, need);
    if (out->s == NULL || out->m < need) return -1;
    ksprintf(out, "@SQ\tSN:%s\tLN:%d", ann->name, ann->len);
    /* AH:* marks an alternate locus. `is_alt` comes from <prefix>.alt at index
     * load and has no representation in an htslib sam_hdr_t, so every writer must
     * re-apply it from bns rather than expect it to survive. */
    if (ann->is_alt) kputs("\tAH:*", out);
    return 0;
}

int bwa_format_pa_value(char *buf, int score, int alt_sc)
{
    /* "%.3f" is what both upstreams emit (bwa bwamem.c, bwa-mem2 bwamem.cpp),
     * and it is the rendering every consumer that goes through SAM text sees.
     *
     * Deliberately no failure return. A short render would make the SAM path
     * emit a valueless `pa:f:` while bwa_pa_tag_value's strtod of the same
     * buffer stored 0 in BAM -- the very disagreement this function exists to
     * remove, reintroduced on an error path. BWA_PA_TEXT_MAX bounds "%.3f" of
     * any int/int ratio, so the guard is unreachable rather than a policy. */
    xassert(alt_sc != 0, "pa:f: has no value when alt_sc is zero");
    const int n = snprintf(buf, BWA_PA_TEXT_MAX, "%.3f", (double)score / alt_sc);
    xassert(n > 0 && n < BWA_PA_TEXT_MAX, "pa:f: value did not fit its buffer");
    return n;
}

float bwa_pa_tag_value(int score, int alt_sc)
{
    /* Round-tripping the SAM token is not a roundabout way to round -- it is
     * the definition. A BAM `pa:f:` field has to hold what `samtools view -b`
     * of the SAM text would store, and htslib parses an 'f' aux field with
     * strtod and narrows to float. Reproducing that literally is the only
     * construction guaranteed to agree with the text path on every input,
     * including the halfway cases where printf's round-to-even and round()'s
     * round-away-from-zero disagree. */
    char buf[BWA_PA_TEXT_MAX];
    bwa_format_pa_value(buf, score, alt_sc);
    return (float)strtod(buf, NULL);
}

/* True if the SAM header text `s` contains a record whose type is `tag` (e.g.
 * "@HD\t"), either as the first line or following a newline. Hoisted out of
 * meth_bam.cpp, where it was static, so the BAM writers stop open-coding it.
 *
 * `tag` is any NUL-terminated prefix, not specifically a 4-character "@XX\t" --
 * hence the name, rather than the `tag4` this carried while it was static with
 * two 4-character call sites.
 *
 * Implemented on the record iterator rather than as a strstr for "\n" + tag.
 * The needle form needs a fixed buffer, and this is public now: a caller
 * passing a longer type than the buffer holds would have its tag silently
 * truncated and get a wrong answer instead of no match. Walking records has no
 * length ceiling, and it keeps this file to one scanner. */
int bwa_hdr_text_has_type(const char *s, const char *tag)
{
    if (s == NULL || tag == NULL) return 0;
    const size_t n = strlen(tag);
    if (n == 0) return 0;
    const char *cur = s, *line; size_t len;
    while (bwa_hdr_next_line(&cur, &line, &len))
        if (len >= n && strncmp(line, tag, n) == 0) return 1;
    return 0;
}

/* The value of the first ID: tag of header record `line` (`len` bytes, no
 * newline): sets *id/*id_len and returns 1, or returns 0 if it has none. The
 * first wins, as in htslib's header parser. */
static int hdr_record_id(const char *line, size_t len, const char **id, size_t *id_len)
{
    const char *end = line + len;
    const char *p = (const char *)memchr(line, '\t', len);
    while (p != NULL) {
        const char *tok = p + 1;
        const char *tok_end = (const char *)memchr(tok, '\t', (size_t)(end - tok));
        if (tok_end == NULL) tok_end = end;
        if (tok_end - tok >= 3 && strncmp(tok, "ID:", 3) == 0) {
            *id = tok + 3;
            *id_len = (size_t)(tok_end - tok - 3);
            return 1;
        }
        p = tok_end < end ? tok_end : NULL;
    }
    return 0;
}

/* Whether a sidecar @RG/@PG record yields to one in the user's header text;
 * contract at the declaration in bwa.h. */
int bwa_hdr_record_overridden(const char *line, size_t len, const char *user_hdr)
{
    if (user_hdr == NULL || len < 4) return 0;
    if (strncmp(line, "@RG\t", 4) != 0 && strncmp(line, "@PG\t", 4) != 0) return 0;
    const char *id, *user_id; size_t id_len, user_id_len;
    if (!hdr_record_id(line, len, &id, &id_len)) return 0;
    const char *cur = user_hdr, *u; size_t u_len;
    while (bwa_hdr_next_line(&cur, &u, &u_len)) {
        if (u_len >= 4 && strncmp(u, line, 4) == 0 &&
            hdr_record_id(u, u_len, &user_id, &user_id_len) &&
            user_id_len == id_len && memcmp(user_id, id, id_len) == 0)
            return 1;
    }
    return 0;
}

// Return 1 iff `lines` contains any @SQ header records.
static int has_SQ(const char *lines)
{
    return bwa_hdr_text_has_type(lines, "@SQ\t");
}

// Count the number of @SQ header records in `lines`.
static int count_SQ(const char *lines)
{
    int n_SQ = 0;
    const char *cur = lines, *line; size_t len;
    while (bwa_hdr_next_line(&cur, &line, &len))
        if (len >= 4 && strncmp(line, "@SQ\t", 4) == 0) ++n_SQ;
    return n_SQ;
}

/* Contig name -> bns index, for the ALT/AH sidecar check below. khash emits
 * static functions, so instantiating a set here does not collide with the
 * kh_str map bntseq.cpp builds for the same kind of lookup. */
#include "khash.h"
KHASH_MAP_INIT_STR(sqname, int)

/* The names of the ALT contigs of `bns`, each mapped to its contig index, or
 * NULL if an allocation fails (a partly built set is destroyed first). Keys are
 * borrowed from bns->anns, so kh_destroy must not free them -- same ownership
 * as the .alt parser in bntseq.cpp. Each caller reports a NULL its own way. */
static khash_t(sqname) *alt_name_set(const bntseq_t *bns)
{
    khash_t(sqname) *alt = kh_init(sqname);
    if (alt == NULL) return NULL;
    for (int i = 0; i < bns->n_seqs; ++i) {
        if (!bns->anns[i].is_alt) continue;
        int absent;
        khiter_t k = kh_put(sqname, alt, bns->anns[i].name, &absent);
        if (absent < 0) { kh_destroy(sqname, alt); return NULL; } /* k is not a writable slot */
        kh_val(alt, k) = i;
    }
    return alt;
}

/* bwa_warn_sidecar_missing_AH ran out of memory and skipped its check. Gated on
 * bwa_verbose >= 2 like the file's other [W::] warnings. */
static void warn_sidecar_AH_oom(void)
{
    if (bwa_verbose >= 2)
        fprintf(stderr, "[W::bwa_warn_sidecar_missing_AH] out of memory checking the sidecar "
                "for ALT/AH; check skipped.\n");
}

/* Scan one @SQ record for its SN value and whether it carries an AH tag.
 * `line`/`line_len` delimit the record (no trailing newline). On a match sets
 * *sn/*sn_len to the SN value (pointing into `line`) and *has_ah, and returns
 * 1; returns 0 if the record has no SN. Tokens are matched whole, so an SN:
 * lookup can never confuse chr1 with chr1_alt. */
static int sq_scan(const char *line, size_t line_len,
                   const char **sn, size_t *sn_len, int *has_ah)
{
    if (line_len < 4 || strncmp(line, "@SQ\t", 4) != 0) return 0;
    const char *end = line + line_len;
    int found = 0;
    *has_ah = 0;
    for (const char *p = line + 3; p < end; ) {
        const char *tok = p + 1;                          /* skip the '\t' */
        const char *tok_end = (const char *)memchr(tok, '\t', (size_t)(end - tok));
        if (tok_end == NULL) tok_end = end;
        const size_t tok_len = (size_t)(tok_end - tok);
        if (tok_len > 3 && strncmp(tok, "SN:", 3) == 0) {
            *sn = tok + 3; *sn_len = tok_len - 3; found = 1;
        } else if (tok_len > 3 && strncmp(tok, "AH:", 3) == 0) {
            *has_ah = 1;
        }
        p = tok_end;
    }
    return found;
}

/* Warn when the index knows about ALT contigs but the sidecar's @SQ block does
 * not carry AH for them.
 *
 * The sidecar's @SQ is authoritative by design -- it is a port of lh3/bwa#348,
 * whose author intended the block to be produced complete by an external dict
 * tool, and `samtools dict --alt <ref>.alt` (samtools/samtools#1676) exists to
 * do exactly that. So we do NOT enrich it: silently rewriting a block the user
 * owns would be a surprise, and it would raise an unanswerable question about
 * an AH the index contradicts. But losing ALT status is also not something to
 * discover downstream in bwa-postalt.js, so say it out loud with the remedy. */
void bwa_warn_sidecar_missing_AH(const bntseq_t *bns, const char *idx_hdr_lines,
                                 const char *prefix)
{
    if (bns == NULL || !has_SQ(idx_hdr_lines) || bwa_verbose < 2) return;

    /* One pass over bns to collect the ALT names, then ONE pass over the
     * sidecar. Looking each ALT contig up separately would rescan the whole
     * block per contig: on hg38 (~3.4k records, ~800 ALT contigs, most of them
     * at the end of the file) that measured ~500x more work, and it was paid
     * even when every record already carries AH and nothing is reported.
     * The set maps each name to its contig index, to recover the stable name
     * below.
     *
     * Out of memory, here or in the name buffer below, skips the check and
     * says so: this function only produces a diagnostic, so failing the run
     * over it would be worse than losing it. A set missing the one contig
     * whose insert failed would instead keep checking and could miss the
     * warning it exists to give, without saying so. */
    khash_t(sqname) *alt = alt_name_set(bns);
    if (alt == NULL) { warn_sidecar_AH_oom(); return; }
    if (kh_size(alt) == 0) { kh_destroy(sqname, alt); return; }

    /* Counts only ALT contigs that the sidecar actually HAS an @SQ for. An ALT
     * contig the sidecar omits entirely is a different (larger) problem -- that
     * contig gets no @SQ at all -- and "missing AH" would misdescribe it; it is
     * already reported by the @SQ-count mismatch warning in
     * bwa_print_sam_hdr2 ("N @SQ lines loaded from index; M sequences"). */
    int n_missing = 0, first_id = -1;
    const char *cur = idx_hdr_lines, *line; size_t line_len;
    /* kh_get needs a NUL-terminated key and `sn` points into the header text, so
     * each SN has to be copied out. One reusable buffer grown to the longest SN
     * seen, NOT a fixed 256-byte stack array: contig names are strdup()ed from
     * the FASTA/.ann name (bntseq.cpp) with no length bound, so a long-named ALT
     * contig CAN exist in bns. Capping the copy silently skipped exactly those
     * records, which is the case this check exists for -- an ALT contig whose
     * sidecar @SQ lacks AH got no warning. It grows a handful of times at most
     * (monotonically), so the single-pass cost the comment above is about is
     * unchanged. */
    char *name = NULL; size_t name_cap = 0;
    while (bwa_hdr_next_line(&cur, &line, &line_len)) {
        const char *sn = NULL; size_t sn_len = 0; int has_ah = 0;
        if (sq_scan(line, line_len, &sn, &sn_len, &has_ah) && !has_ah) {
            if (sn_len + 1 > name_cap) {
                char *tmp = (char *)realloc(name, sn_len + 1);
                if (tmp == NULL) {
                    warn_sidecar_AH_oom();
                    free(name);
                    kh_destroy(sqname, alt);
                    return;
                }
                name = tmp; name_cap = sn_len + 1;
            }
            memcpy(name, sn, sn_len);
            name[sn_len] = '\0';
            khiter_t k = kh_get(sqname, alt, name);
            /* Report bns's copy of the name, not the scratch buffer. */
            if (k != kh_end(alt) && n_missing++ == 0) first_id = kh_val(alt, k);
        }
    }
    free(name);
    kh_destroy(sqname, alt);
    if (n_missing == 0) return;
    const char *first = bns->anns[first_id].name;
    fprintf(stderr,
            "[W::%s] the <prefix>.hdr / <baseprefix>.dict sidecar supplies @SQ "
            "without an AH tag for %d of the index's ALT contig%s (e.g. %s); "
            "ALT status will be absent from the output header. The sidecar's @SQ is "
            "authoritative and is not modified. Regenerate it with the ALT list:\n"
            "[W::%s]   samtools dict --alt %s.alt -o <sidecar> %s\n",
            __func__, n_missing, n_missing == 1 ? "" : "s", first,
            __func__, prefix ? prefix : "<ref>", prefix ? prefix : "<ref>");
}

/* Append `len` bytes of `p`, then `nl` newlines (0 or 1), to `out`. bwa's
 * kstring.h appends (kputsn, kputc) write through an unchecked realloc and
 * crash when it fails, so the header builder grows `out` here instead. Returns
 * 0, or -1 if `out` could not be grown (it is then left as it was). */
static int hdr_put(kstring_t *out, const char *p, size_t len, int nl)
{
    const size_t need = out->l + len + (size_t)nl + 1;
    if (need > out->m) {
        size_t m = need + (need >> 1); // amortized growth
        if (m < need) m = need;        // the add wrapped
        char *s = (char *)realloc(out->s, m);
        if (s == NULL) return -1;
        out->s = s;
        out->m = m;
    }
    memcpy(out->s + out->l, p, len);
    out->l += len;
    if (nl) out->s[out->l++] = '\n';
    out->s[out->l] = '\0';
    return 0;
}

/* Append the records of `lines` (newline-separated, terminated or not) to
 * `out`, one per line, dropping every @HD -- the builder emits the one that
 * wins itself, first -- every empty line, which is not a header record, and
 * every @RG/@PG whose ID the user header text `user_hdr` also declares (NULL
 * for none; see bwa_hdr_record_overridden). */
static int append_records_without_HD(kstring_t *out, const char *lines, const char *user_hdr)
{
    const char *cur = lines, *line; size_t len;
    while (bwa_hdr_next_line(&cur, &line, &len)) {
        if (len == 0 || (len >= 4 && strncmp(line, "@HD\t", 4) == 0)) continue;
        if (bwa_hdr_record_overridden(line, len, user_hdr)) continue;
        if (hdr_put(out, line, len, 1) < 0) return -1;
    }
    return 0;
}

/* The first @HD record of `lines`, or NULL; its length in *len. */
static const char *first_HD(const char *lines, size_t *len)
{
    const char *cur = lines, *line;
    while (bwa_hdr_next_line(&cur, &line, len))
        if (*len >= 4 && strncmp(line, "@HD\t", 4) == 0) return line;
    return NULL;
}

static int build_sam_hdr_core(kstring_t *out, const bntseq_t *bns, const char *idx_hdr_lines,
                              const char *hdr_line, const char *pg,
                              const compat_target_t *compat, int n_seqs_out);

/* --alt-project primary: a copy of the newline-separated header text `lines`
 * without its @SQ records whose SN names an ALT contig of `bns` (contigs named
 * in <idxbase>.alt), adding the number dropped to *n_dropped. Every other record
 * is kept byte for byte, including AH on an @SQ that is not an ALT of `bns`
 * (the .alt decides what is ALT); those are added to *n_ah_kept. Returns NULL
 * for NULL `lines`, and on allocation failure sets *failed. The caller frees
 * the result. */
char *bwa_drop_alt_sq(const char *lines, const bntseq_t *bns, int *n_dropped, int *n_ah_kept,
                         int *failed)
{
    if (lines == NULL) return NULL;
    khash_t(sqname) *alt = alt_name_set(bns);
    if (alt == NULL) { *failed = 1; return NULL; }
    kstring_t out = {0, 0, NULL};
    kstring_t key = {0, 0, NULL};
    const char *p = lines;
    int bad = 0;
    while (*p) {
        const char *eol = strchr(p, '\n');
        const size_t len = eol ? (size_t)(eol - p) : strlen(p);
        const char *sn; size_t sn_len; int has_ah;
        int drop = 0;
        if (sq_scan(p, len, &sn, &sn_len, &has_ah)) {
            key.l = 0;
            if (hdr_put(&key, sn, sn_len, 0) < 0) { bad = 1; break; }
            drop = kh_get(sqname, alt, key.s) != kh_end(alt);
            if (!drop && has_ah) ++*n_ah_kept;
        }
        if (drop) {
            ++*n_dropped;
        } else if (hdr_put(&out, p, len, eol ? 1 : 0) < 0) {
            bad = 1; break;
        }
        if (!eol) break;
        p = eol + 1;
    }
    kh_destroy(sqname, alt);
    free(key.s);
    if (bad) { free(out.s); *failed = 1; return NULL; }
    if (out.s == NULL && hdr_put(&out, "", 0, 0) < 0) { *failed = 1; return NULL; }
    return out.s;
}

/* Build the complete output header -- the one definition the SAM-text writer
 * prints and the --bam writer hands to htslib, so the two containers cannot
 * carry different headers. It merges, in precedence order, the user's -H text
 * (`hdr_line`), the index's <prefix>.hdr / <baseprefix>.dict sidecar
 * (`idx_hdr_lines`) and records generated from `bns`. The precedence follows
 * lh3/bwa#348, and every record is emitted verbatim:
 *   @HD : the user's first @HD > the sidecar's first > the compat target's
 *         default (none, under a target that emits none). At most one is
 *         emitted, and always as the first line, as the SAM spec requires,
 *         wherever it sat in its source; every other @HD is dropped.
 *   @SQ : if -H supplies any, the user's alone (the sidecar is then ignored
 *         entirely); else the sidecar's; else generated from bns.
 *   @RG/@PG: IDs must be unique, so a sidecar record whose type and ID
 *         -H also declares is dropped and only the user's is emitted.
 *   Other: the sidecar's remaining records, then -H's, then `pg` (the @PG
 *         text, newline-terminated; NULL for none).
 * The @SQ block is authoritative as given: it is not reordered or completed
 * against the index. The --bam writer maps its records' contigs onto it by
 * name (bam_writer_open). Under bwa_hdr_primary_only (--alt-project primary)
 * no @SQ names an ALT contig: they are dropped from -H and the sidecar and not
 * generated. Returns 0, or -1 if `out` could not be grown. */
int bwa_build_sam_hdr(kstring_t *out, const bntseq_t *bns, const char *idx_hdr_lines,
                      const char *hdr_line, const char *pg, const compat_target_t *compat)
{
    if (compat == NULL) compat = &COMPAT_TARGET_OFF;
    /* --alt-project primary: the output names no ALT contig, so drop their @SQ
     * from -H and the sidecar here, before the precedence rules below see them,
     * and skip them when generating. The note says so when any were supplied. */
    char *hdr_line_pri = NULL, *idx_hdr_pri = NULL;
    int n_seqs_out = bns->n_seqs;
    if (bwa_hdr_primary_only) {
        int dropped = 0, ah_kept = 0, failed = 0;
        hdr_line_pri = bwa_drop_alt_sq(hdr_line, bns, &dropped, &ah_kept, &failed);
        idx_hdr_pri = failed ? NULL : bwa_drop_alt_sq(idx_hdr_lines, bns, &dropped, &ah_kept, &failed);
        if (failed) { free(hdr_line_pri); free(idx_hdr_pri); return -1; }
        if (hdr_line) hdr_line = hdr_line_pri;
        if (idx_hdr_lines) idx_hdr_lines = idx_hdr_pri;
        for (int i = 0; i < bns->n_seqs; ++i) n_seqs_out -= bns->anns[i].is_alt != 0;
        if (dropped > 0 && bwa_verbose >= 3)
            fprintf(stderr, "[M::%s] --alt-project primary: left out %d ALT @SQ record%s "
                    "supplied by -H or the index's .hdr/.dict sidecar\n", __func__, dropped,
                    dropped == 1 ? "" : "s");
        /* The .alt, not AH, decides what is ALT: an AH on any other @SQ is kept
         * as supplied (and that contig's records are written as usual). */
        if (ah_kept > 0 && bwa_verbose >= 3)
            fprintf(stderr, "[M::%s] --alt-project primary: kept AH on %d @SQ record%s supplied by "
                    "-H or the index's .hdr/.dict sidecar for contigs the index's .alt does not "
                    "list; they are not treated as ALT\n", __func__, ah_kept, ah_kept == 1 ? "" : "s");
    }
    const int rc = build_sam_hdr_core(out, bns, idx_hdr_lines, hdr_line, pg, compat, n_seqs_out);
    free(hdr_line_pri);
    free(idx_hdr_pri);
    return rc;
}

/* bwa_build_sam_hdr after the primary-only @SQ filter; `n_seqs_out` is the
 * number of index contigs the header is expected to describe. */
static int build_sam_hdr_core(kstring_t *out, const bntseq_t *bns, const char *idx_hdr_lines,
                              const char *hdr_line, const char *pg,
                              const compat_target_t *compat, int n_seqs_out)
{
    const int n_SQ = count_SQ(hdr_line);
    // If the user's -H supplies any @SQ, ignore the sidecar entirely: the user
    // has taken responsibility for the @SQ block.
    const char *bns_hdr = n_SQ > 0 ? NULL : idx_hdr_lines;
    if (bns_hdr) {
        const int idx_SQ = count_SQ(bns_hdr);
        if (idx_SQ != 0 && idx_SQ != n_seqs_out && bwa_verbose >= 2)
            fprintf(stderr,
                    "[W::%s] %d @SQ lines loaded from index; %d sequences in the index. "
                    "Continue anyway.\n", "bwa_build_sam_hdr", idx_SQ, n_seqs_out);
    }
    if (n_SQ != 0 && n_SQ != n_seqs_out && bwa_verbose >= 2)
        fprintf(stderr, "[W::%s] %d @SQ lines provided with -H; %d sequences in the index. "
                "Continue anyway.\n", "bwa_build_sam_hdr", n_SQ, n_seqs_out);

    /* @HD policy for the default comes from the selected compat target; the
     * evidence for each row is in src/compat_target.cpp. DO NOT "fix" the
     * missing @HD under a compat target -- suppressing it is deliberate. */
    size_t hd_len = 0;
    const char *hd = first_HD(hdr_line, &hd_len);
    if (hd == NULL) hd = first_HD(bns_hdr, &hd_len);
    if (hd != NULL) {
        if (hdr_put(out, hd, hd_len, 1) < 0) return -1;
    } else if (compat->emit_hd) {
        if (hdr_put(out, compat->hd_line, strlen(compat->hd_line), 1) < 0) return -1;
    }

    // Generate @SQ from bns only when neither -H nor the sidecar supplies any.
    if (n_SQ == 0 && !has_SQ(bns_hdr)) {
        for (int i = 0; i < bns->n_seqs; ++i) {
            if (bwa_hdr_primary_only && bns->anns[i].is_alt) continue;
            // Formatted apart: bwa_format_sq_line grows its buffer through
            // kstring.h, which drops the buffer when the realloc fails.
            kstring_t sq = {0, 0, NULL};
            const int r = bwa_format_sq_line(&sq, &bns->anns[i]) < 0
                          || hdr_put(out, sq.s, sq.l, 1) < 0;
            free(sq.s);
            if (r) return -1;
        }
    }
    if (bns_hdr && append_records_without_HD(out, bns_hdr, hdr_line) < 0) return -1;
    if (hdr_line && append_records_without_HD(out, hdr_line, NULL) < 0) return -1;
    if (pg && hdr_put(out, pg, strlen(pg), 0) < 0) return -1;
    return 0;
}

char *bwa_dict_path(const char *prefix)
{
    std::string path(prefix);
    if (path.size() >= 3 && path.compare(path.size() - 3, 3, ".gz") == 0)
        path.resize(path.size() - 3);
    size_t dot = path.find_last_of('.'), slash = path.find_last_of('/');
    if (dot != std::string::npos && (slash == std::string::npos || dot > slash))
        path.resize(dot);
    char *result = strdup((path + ".dict").c_str());
    if (!result) err_fatal(__func__, "out of memory allocating dictionary path");
    return result;
}

FILE *bwa_open_index_header(const char *prefix, int strict, char **path, int *error)
{
    *error = 0;
    *path = strdup((std::string(prefix) + ".hdr").c_str());
    if (!*path) err_fatal(__func__, "out of memory allocating header path");
    for (int attempt = 0; attempt < 2; ++attempt) {
        struct stat st;
        bool missing = false;
        if (strict && stat(*path, &st) != 0) {
            int saved = errno;
            // A dangling symlink is existing metadata, not absence.
            if (saved != ENOENT || lstat(*path, &st) == 0) {
                *error = saved;
                return NULL;
            }
            missing = true;
        }
        if (strict && !missing && !S_ISREG(st.st_mode)) {
            *error = EINVAL;
            return NULL;
        }
        FILE *fp = missing ? NULL : fopen(*path, "r");
        if (fp) return fp;
        if (strict && !missing) { *error = errno; return NULL; }
        if (attempt == 0) {
            free(*path);
            *path = bwa_dict_path(prefix);
        }
    }
    return NULL;
}

// Preserve the loader's permissive .hdr-open failure -> dictionary fallback.
// The indexer uses the same selector in strict mode before replacing outputs.
// A UTF-8 byte-order mark at the start of the file is skipped and CRs are
// removed; then only the lines whose first byte is '@' are kept (the -H FILE
// reader drops non-@ lines too, but it keeps CRs and a BOM, so a CR- or
// BOM-led line is treated differently there), with trailing newlines removed.
// NULL when no such line is left. Blank and other non-@ lines (a "#" comment,
// say) are dropped silently, but a dropped line that starts with '@' after
// leading spaces, tabs or BOM bytes is a malformed record, not a comment: one
// warning per file gives the count and the first such line. A non-blank .hdr
// with no @ line warns too when it hides an existing .dict, since that .dict
// is not read: the fallback is on opening only. A read error warns and gives
// NULL, so a partial file is never used.
char *bwa_load_hdr_from_index(const char *prefix)
{
    if (prefix == NULL) return NULL;
    char *path = NULL;
    int error = 0;
    FILE *fp = bwa_open_index_header(prefix, 0, &path, &error);

    char *out = NULL;
    if (fp) {
        kstring_t buf = { 0, 0, NULL };
        int at_start = 1, keep = 0, lead = 0;  // lead: in a dropped line's leading blanks
        long line = 0, n_malformed = 0, first_malformed = 0, n_text = 0;
        auto feed = [&](int c) {
            if (c == '\r') return;
            if (at_start) { keep = (c == '@'); lead = !keep; ++line; }
            if (keep) kputc(c, &buf);
            else if (lead && c != ' ' && c != '\t' && c != 0xEF && c != 0xBB && c != 0xBF) {
                lead = 0;
                if (c != '\n') ++n_text;   // a non-blank dropped line
                if (c == '@' && n_malformed++ == 0) first_malformed = line;
            }
            at_start = (c == '\n');
        };
        int c, n_head = 0, head[3];
        while (n_head < 3 && (c = getc(fp)) != EOF) head[n_head++] = c;
        const bool bom = n_head == 3 && head[0] == 0xEF && head[1] == 0xBB && head[2] == 0xBF;
        if (!bom)
            for (int i = 0; i < n_head; ++i) feed(head[i]);
        while ((c = getc(fp)) != EOF) feed(c);
        const bool read_error = ferror(fp) != 0;
        const int read_errno = errno;
        fclose(fp);

        while (buf.l > 0 && buf.s[buf.l - 1] == '\n') --buf.l;
        if (read_error) {
            if (bwa_verbose >= 2)
                fprintf(stderr, "[W::%s] error reading the index header sidecar '%s': %s; "
                        "it is not used\n", __func__, path, strerror(read_errno));
            free(buf.s);
        } else if (buf.l > 0) {
            buf.s[buf.l] = '\0';
            out = buf.s; // transfer ownership
        } else {
            free(buf.s);
        }
        if (!read_error && n_malformed > 0 && bwa_verbose >= 2)
            fprintf(stderr, "[W::%s] dropped %ld line(s) of the index header sidecar '%s' "
                    "that start with '@' only after leading spaces, tabs or byte-order-mark "
                    "bytes (first: line %ld); a header line must start with '@'\n",
                    __func__, n_malformed, path, first_malformed);
        if (!read_error && out == NULL && n_text > 0 && bwa_verbose >= 2) {
            char *dict = bwa_dict_path(prefix);
            struct stat st;
            if (strcmp(path, dict) != 0 && stat(dict, &st) == 0)
                fprintf(stderr, "[W::%s] the index header sidecar '%s' has no line that starts "
                        "with '@', so no sidecar is used; '%s' is not read while it exists\n",
                        __func__, path, dict);
            free(dict);
        }
    }

    free(path);
    return out;
}

void bwa_print_sam_hdr2(const bntseq_t *bns, const char *idx_hdr_lines,
                        const char *hdr_line, FILE *fp,
                        const compat_target_t *compat, const char *out_name)
{
    extern char *bwa_pg;
    kstring_t hdr = {0, 0, NULL};
    /* Fatal, like every other write failure on this path (a record's write is
     * too): a header missing records is not a usable output, and this function
     * has no way to report a partial one to its caller. The message names the
     * output, as a failed record write's does: with a header larger than the
     * output buffer, this is the first write to reach it. A stream error set by
     * a write that still returned its full length (glibc's line-buffered fwrite)
     * counts as a failure too. */
    if (bwa_build_sam_hdr(&hdr, bns, idx_hdr_lines, hdr_line, bwa_pg, compat) < 0)
        err_fatal(__func__, "failed to allocate the SAM header");
    if (hdr.l > 0 && (fwrite(hdr.s, 1, hdr.l, fp) != hdr.l || ferror(fp))) {
        const int e = errno;
        free(hdr.s);
        err_fatal(__func__, "failed to write SAM output '%s': %s", out_name ? out_name : "-",
                  strerror(e));
    }
    free(hdr.s);
}

static char *bwa_escape(char *s)
{
    char *p, *q;
    for (p = q = s; *p; ++p) {
        if (*p == '\\') {
            ++p;
            // A trailing backslash has no escape char after it: stop before the
            // for-loop's ++p walks past the NUL and copies/writes out of bounds.
            if (*p == '\0') break;
            else if (*p == 't') *q++ = '\t';
            else if (*p == 'n') *q++ = '\n';
            else if (*p == 'r') *q++ = '\r';
            else if (*p == '\\') *q++ = '\\';
            // (an unrecognized escape is dropped, unchanged behavior)
        } else *q++ = *p;
    }
    *q = '\0';
    return s;
}

char *bwa_rg_parse(const char *s, char id[BWA_RG_ID_SIZE], const char **why)
{
    char *p, *q, *r, *rg_line = 0;
    memset(id, 0, BWA_RG_ID_SIZE);   // id is a pointer here: sizeof(id) is not the buffer
    *why = NULL;
    if (strstr(s, "@RG") != s) {
        *why = "the read group line is not started with @RG";
        goto err_rg_parse;
    }
    rg_line = strdup(s);
    xassert(rg_line != NULL, "out of memory: rg_line");  // bwa_escape derefs it
    bwa_escape(rg_line);
    if ((p = strstr(rg_line, "\tID:")) == 0) {
        *why = "no ID at the read group line";
        goto err_rg_parse;
    }
    p += 4;
    for (q = p; *q && *q != '\t' && *q != '\n'; ++q);
    if (q == p) {
        *why = "empty ID at the read group line -- give -R a non-empty ID, e.g. '@RG\\tID:sample1'";
        goto err_rg_parse;
    }
    if (q - p + 1 > BWA_RG_ID_SIZE) {
        *why = "@RG:ID is longer than 255 characters";
        goto err_rg_parse;
    }
    for (q = p, r = id; *q && *q != '\t' && *q != '\n'; ++q)
        *r++ = *q;
    return rg_line;

err_rg_parse:
    free(rg_line);
    return 0;
}

// Append `s` to `hdr`, separated by '\n' when `hdr` already holds a prior
// record, WITHOUT touching bwa_escape. Shared by bwa_insert_header (which
// escapes the freshly-joined segment once, immediately after joining) and
// bwa_insert_header_file (which escapes each retained line individually
// before ever reaching this join -- see the comment on that function for why
// that order matters). `*start` receives the offset of the freshly-appended
// segment within the returned buffer, mirroring the accounting bwa_escape
// needs; pass NULL when the caller has no further use for it.
static char *bwa_join_header(const char *s, char *hdr, size_t *start)
{
    size_t len = 0;
    if (hdr) {
        len = strlen(hdr);
        size_t len_s = strlen(s);
        // strlen returns size_t; computing the allocation in int (as before) let
        // an aggregate -H payload above INT_MAX wrap to an undersized realloc and
        // a strcpy past the allocation. Keep the arithmetic in size_t and reject
        // the (pathological) case where len + len_s + 2 would itself overflow.
        if (len > (size_t)-1 - 2 || len_s > (size_t)-1 - 2 - len)
            err_fatal(__func__, "header too large to join");
        char *tmp = (char*) realloc(hdr, len + len_s + 2);
        xassert(tmp != NULL, "out of memory: hdr");  // don't leak/dangle hdr on failure
        hdr = tmp;
        hdr[len++] = '\n';
        strcpy(hdr + len, s);
    } else hdr = strdup(s);
    xassert(hdr != NULL, "out of memory: hdr");
    if (start) *start = len;
    return hdr;
}

char *bwa_insert_header(const char *s, char *hdr)
{
    if (s == 0 || s[0] != '@') return hdr;
    size_t start = 0;
    hdr = bwa_join_header(s, hdr, &start);
    bwa_escape(hdr + start);  // bwa_escape derefs hdr; bwa_join_header already xassert'd it
    return hdr;
}

char *bwa_insert_header_file(FILE *fp, char *hdr)
{
    // Batched counterpart to bwa_insert_header: copy every @-prefixed line from
    // fp into a single buffer, then call bwa_insert_header once on the whole
    // thing. The per-line loop in fastmap.cpp was O(n^2) because
    // bwa_insert_header strlen's and realloc's hdr on every call — this makes
    // ingestion of large (~70 MB, ~1.5 M-line) headers linear.
    //
    // Reads line by line into an explicit growable buffer rather than sizing it
    // with fseek/ftell: the latter returns -1 on a non-seekable stream (a pipe,
    // /dev/stdin, or `-H <(...)` process substitution), and the old code then
    // silently discarded the entire -H file. Every realloc is xassert'd so an
    // OOM fails with a diagnostic rather than a NULL write (a raw kstring append
    // would not check). fgets reads at most sizeof(chunk)-1 bytes; a chunk that
    // fills to that bound without a newline means the line has reached the budget.
    // Whether it *exceeds* the budget is decided on the next chunk (see budget_full
    // below): a line that stops exactly at the budget -- terminated by a newline or
    // by end-of-file -- is accepted; only a line that continues past a full buffer is
    // rejected. Keying on the filled-buffer condition (not a running byte count) means
    // a short unterminated final line never false-fires.
    //
    // Semantics match the old loop: non-@ lines are dropped; kept @-lines are
    // joined by '\n' with no trailing newline.
    //
    // Each retained line is escaped in place as soon as it is complete, BEFORE
    // any later line's '\n' separator is appended after it, and the final
    // buffer is joined onto `hdr` with bwa_join_header (which does not
    // escape). Escaping the whole concatenation in one pass instead (as a
    // single bwa_insert_header call on `buf`) is NOT equivalent to per-line
    // escaping: a retained line ending in an odd number of backslashes has an
    // incomplete escape sequence at its tail, and bwa_escape doesn't know
    // about line boundaries -- it would consume the very next byte it sees as
    // the second half of that sequence. If that next byte is the '\n'
    // separator we inserted, the separator is silently dropped (or
    // mistranslated) and two SAM header records get merged into one line.
    // Escaping each line the moment it is complete -- exactly when the
    // per-line baseline would have escaped it -- means bwa_escape never sees
    // a byte beyond the line it's escaping.
    size_t cap = 0x10000, len = 0;
    char *buf = (char *) malloc(cap);
    xassert(buf != NULL, "out of memory: header buffer");
    char chunk[0x10000];
    int at_line_start = 1;    // is the next fgets result the start of a new line?
    int keep = 0;             // are we inside an @-line being kept?
    size_t line_start = 0;    // offset in buf where the current line's raw content begins
    int budget_full = 0;      // the previous chunk filled the buffer without a newline, so the
                              // current line has reached the budget exactly; it only overflows
                              // if the next chunk continues it with further content.
    while (fgets(chunk, sizeof chunk, fp) != NULL) {
        int clen = (int) strlen(chunk);
        int has_nl = (clen > 0 && chunk[clen - 1] == '\n');
        // A line that filled the buffer last chunk (budget_full) sits exactly at the
        // budget. Only reject it now, once this chunk proves it continues with real
        // content; a chunk that is just the terminating '\n' (or an end-of-file that
        // ends the loop before we get here) leaves the line at the limit and accepted.
        // feof() can't make this call at fill time -- it isn't set until a later read
        // hits EOF, which would falsely reject a final at-budget line.
        // Only a kept (@-prefixed) line is subject to the budget: non-@ lines are
        // dropped regardless of length, so an oversized non-header line must not
        // abort the command. `keep` is decided at each line's first chunk and is
        // stable here -- budget_full can only be set mid-line (the prior chunk had
        // no newline), so this iteration never re-decides it.
        if (budget_full && keep) {
            int cont = has_nl ? clen - 1 : clen;   // content this chunk adds to the same line
            if (cont > 0)
                err_fatal(__func__, "header line exceeds %d-byte budget", (int)(sizeof chunk) - 1);
        }
        budget_full = (!has_nl && clen == (int)(sizeof chunk) - 1);
        if (at_line_start) keep = (chunk[0] == '@');  // decide once, at the line's first chunk
        if (keep) {
            int add = has_nl ? clen - 1 : clen;         // content without the trailing '\n'
            int sep = (len > 0 && at_line_start) ? 1 : 0;  // separator before a new kept line
            if (len + (size_t)sep + (size_t)add + 1 > cap) {
                while (len + (size_t)sep + (size_t)add + 1 > cap) cap <<= 1;
                char *tmp = (char *) realloc(buf, cap);
                xassert(tmp != NULL, "out of memory: header buffer");
                buf = tmp;
            }
            if (sep) buf[len++] = '\n';
            if (at_line_start) line_start = len;  // this chunk starts a new retained line
            memcpy(buf + len, chunk, add);
            len += add;
            if (has_nl) {
                // The line is complete -- escape it now, before a later
                // line's separator can be appended right after it.
                buf[len] = '\0';
                bwa_escape(buf + line_start);
                len = line_start + strlen(buf + line_start);
            }
        }
        at_line_start = has_nl;  // a continuation chunk (no newline yet) is not a new line
    }
    // fgets returns NULL for both EOF and a read error. A read error must fail
    // loudly rather than silently accept a partial retained line as if the
    // stream had ended cleanly -- check ferror before the EOF finalization.
    if (ferror(fp))
        err_fatal(__func__, "error reading -H header stream");
    if (keep && !at_line_start) {
        // The file ended without a trailing newline on the last retained
        // line, so the has_nl branch above never got to escape it.
        buf[len] = '\0';
        bwa_escape(buf + line_start);
        len = line_start + strlen(buf + line_start);
    }
    if (len == 0) { free(buf); return hdr; }
    buf[len] = '\0';
    hdr = bwa_join_header(buf, hdr, NULL);
    free(buf);
    return hdr;
}
