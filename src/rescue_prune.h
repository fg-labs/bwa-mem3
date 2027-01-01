/* Exact mate-rescue window pruning.
 *
 * A mate-rescue Smith-Waterman job (mate `q` against reference window `ref`) contributes only
 * score/te/qe (pass 0), tb/qb (pass 1) and score2 (-> csub) to the output, and nothing at all
 * when score < minsc (the post gate fails). This filter proves, from exact K-mer matches, which
 * part of the window can hold any row whose value matters, so the DP can run on a sub-window
 * (or not at all) with byte-identical results.
 *
 * Lemma (a = 1, b = 4, gap open 6 / extend 1; windows and mates without N -- an N breaks the
 * 2-bit 5-mer encoding, so any N makes the filter return RESCUE_PRUNE_FULL -- and the kernel's
 * query-pad columns, which score <= +1, treated as matches): a local alignment scores at most
 *     4 + (#exact 5-mer hits on its cells) - sum over gaps of (2 + |diagonal change|),
 * because a run of r matches holds max(0, r - 4) 5-mers and every mismatch costs 4. An alignment
 * with hits on k diagonals has at least k - 1 gaps, whose diagonal changes add up to at least the
 * span of those diagonals. Hence one whose hit diagonals span the interval [d1, d2] scores at most
 *     7 + sum_{d in [d1, d2]} (max(cnt_d - 2, 0) - 1),
 * with cnt_d the number of 5-mer hits on diagonal d = i - j: a diagonal is worth entering only for
 * more hits than the gap open that reaches it costs.
 *
 * --meth (rescue_prune_params::set_meth): the filter matches C -> T (OT) or G -> A (OB) converted
 * copies of the window and the mate exactly, which counts every cell the meth matrices score +a or
 * more as a hit (and some more, which only loosens the bound). Under the relation
 * (rescue_prune_params::set_meth_rel; genomic and neutral scoring) a query 5-mer hits every
 * reference 5-mer it relates to base by base -- read T to reference T or C (OT), read A to reference
 * A or G (OB), any other base to itself -- which counts exactly the cells the genomic matrix scores
 * +a (the neutral one's freed cell scores 0 <= a), and every other cell scores -b as before.
 *
 * Other scorings (rescue_prune_params): the same argument with K-mers, K - 1 <= min(b, o_del,
 * o_ins + e_ins) / a (capped at the caller's k_max, at most rescue_prune_scratch_kmax = 8), a
 * per-diagonal charge c, a per-gap charge g and the constant a (K - 1) + g + c in place of 1, 2 and
 * 7, and the tail below scaled to the deletion costs; rescue_prune_params::from refuses a scoring the
 * argument does not hold for (then every window runs in full). A scoring whose mismatch and gap costs
 * admit K > 5 (-B 6 with the default gaps admits K = 7, -x intractg K = 10, capped at 8) counts
 * longer K-mer hits: every step in K cuts random hits 4x, so the bound keeps fewer rows for the
 * same threshold. --meth takes
 * K > 5 too, on either matching: a K-mer hit is a run of K cells the filter counts as hits, each of
 * which the run's meth matrix scores at most +a (above), and every cell it does not count scores -b
 * (converted copies: a pair unequal after conversion is a real mismatch in every meth matrix; the
 * relation: rescue_meth_rel_matrix_ok), so the same separator costs bound K. At the --meth default
 * scorings (b = 4a genomic / neutral, b = 2a collapsed) that is K = 5 or nothing; -B 5 and up with
 * the default gaps admits more.
 *
 * Two corollaries let the SIMD filters skip work without changing a decision. Every diagonal
 * interval is non-empty and sums max(a cnt_d - g, 0) - c, so its bound is at most a (K - 1) + g, which
 * is below minsc (rescue_prune_params::from), or, with a diagonal above g, a (K - 1) + a hits:
 * a job whose total hit count cannot reach minsc is B1 before any diagonal is accumulated (the
 * early B1). And a K-mer hit's row r has every 5-mer of that K-mer in the query, the ones ending
 * at rows r - (K - 5) .. r, so at K > 5 a row is a candidate only if all of those 5-mers are (the
 * chained 5-mer prefilter); the K-mer test itself then decides.
 *
 * Decisions:
 *   RESCUE_PRUNE_B1   no diagonal interval reaches minsc: score < minsc is proven, so the job's
 *                     outputs are dead. The caller does not enqueue it and takes the ordinary
 *                     failing-rescue path instead (MATESW_GAR_PROVEN_FAIL in bwamem_pair.cpp).
 *   RESCUE_PRUNE_B2   rows [*hb, *he] contain every row whose max can reach minsc. A zero-state
 *                     DP started at *hb reproduces all consumed outputs: every alignment scoring
 *                     >= minsc starts at or after the first 5-run of its component (the prefix
 *                     before it nets <= 0), and the tail after its last hit nets <= -(2 + D) per
 *                     gap, which bounds the extent to (last hit diagonal) + quanta - 1 +
 *                     (ub - minsc - 2) at the defaults (rescue_prune_params::tail in general),
 *                     quanta being the 8-bit kernels' query padding, which is at least the
 *                     16-bit kernels' (kswv_quantum.h), so the bound holds on both widths.
 *   RESCUE_PRUNE_FULL no pruning (N present, lengths too short or too long, a scoring or threshold
 *                     the lemma does not hold for -- at the defaults minsc < 5 -- or too many hits
 *                     to be worth it).
 *
 * The bound without g (looser wherever it decides) and the extents were validated against the kswv
 * kernel's own per-row maxima on 31.6 M wgs/wes rescue jobs (zero violations); the bound with g by
 * the band harness (test/rescue_band_harness.cpp) and whole-run output identity.
 *
 * Overview and gates: docs/src/developer-guide/rescue-pruning.md. */
#ifndef BWA_MEM3_RESCUE_PRUNE_H
#define BWA_MEM3_RESCUE_PRUNE_H

#include <stdint.h>
#include <string.h>
#include <algorithm>
#include <vector>
#include "kswv_quantum.h"
#include "rescue_prune_neon.h"
#include "rescue_prune_x86.h"

enum { RESCUE_PRUNE_FULL = 0, RESCUE_PRUNE_B1 = 1, RESCUE_PRUNE_B2 = 2 };
/* The largest K any filter takes, one value for all of them: the SIMD filters' K-mer
 * instantiations stop at FilterScratch::KMAXN (bounded by their 16-bit code storage), and the
 * scalar filter's code tables and production's cap (rescue_prune_kmax) follow it. */
static const int rescue_prune_scratch_kmax = rescue_prune_neon::FilterScratch<true>::KMAXN;

/* kswv's 8-bit bias for the score table {+a, -b, -1}: -min(-b, -1) (a --meth matrix's minimum is
 * still -b, mem_opt_fill_meth_mat). */
static inline int kswv8_shift(int b) { return std::max(1, b); }

/* Whether kswv's 8-bit kernels run a scoring exactly: positive match, mismatch and extends,
 * non-negative opens, the 8-bit score table (a <= 127, b <= 128, a + shift <= 255), and gap
 * constants that fit the byte lanes kswv loads them into (o + e <= 255 per gap type: kswv.cpp
 * broadcasts o + e and e as u8, so a larger sum wraps there). Every exact rescue shortcut is argued
 * against those kernels, so both pruning (rescue_prune_params::from) and the band kernels
 * (rb_scoring::valid) require it; a scoring it refuses keeps the full-window kswv path. */
static inline bool kswv8_scoring_ok(int a, int b, int o_del, int e_del, int o_ins, int e_ins)
{
    return a >= 1 && b >= 1 && e_del >= 1 && e_ins >= 1 && o_del >= 0 && o_ins >= 0 && a <= 127 && b <= 128
           && a + kswv8_shift(b) <= 255 && o_del + e_del <= 255 && o_ins + e_ins <= 255;
}

/* Scoring parameters of the bound: match a, mismatch b, a gap of length L costs o + e L per type.
 * The lemma generalises with K - 1 <= min(b, o_del, o_ins + e_ins) / a (a run of r >= K matches
 * holds r - K + 1 K-mer hits, and every separator -- mismatch, deletion, insertion -- costs at least
 * (K - 1) a), the per-diagonal charge c = min over gap types of min(e, o + e - (K - 1) a), the
 * per-gap charge g = min over gap types of (o + e - (K - 1) a) - c (so a gap of length L costs at
 * least (K - 1) a + g + c L), the interval bound a (K - 1) + g + c + sum_d (max(a cnt_d - g, 0) - c),
 * and a tail of (ub - tau - o_del + (K - 1) a) / e_del deletion columns past the last hit diagonal
 * (the gap that leaves it is one more than the interval bound charges). At the defaults
 * (1, 4, 6/1, 6/1) these are K = 5, c = 1, g = 2, 7 + sum (max(cnt_d - 2, 0) - 1) and ub - tau - 2.
 * Any smaller g >= 0 is sound too; from() lowers it at a threshold so small that a hit-free
 * diagonal's bound, a (K - 1) + g, would reach it. The filter itself takes only these parameters,
 * so a scoring from() refuses (valid false) must not be filtered: every caller checks valid, and rescue_prune_window returns FULL on an invalid p. */
struct rescue_prune_params {
    int K = 5, a = 1, b = 4, c = 1, g = 2;
    int o_del = 6, e_del = 1, o_ins = 6, e_ins = 1;
    int minsc = 19;
    bool valid = false;
    /* --meth (set_meth): the filter runs on copies of the window and the mate with base conv_from
     * rewritten to conv_to (C -> T for OT, G -> A for OB). Exact matching of the converted copies
     * relates every pair the meth matrices score at most +a (the freed cell, its collapsed mirror,
     * the identity) and nothing that scores -b in all of them except the mirror under genomic /
     * neutral scoring: a superset of the match-like cells, and over-counting hits only loosens the
     * bound, so the lemma holds. Default collapsed scoring (b = 2a) forces K = 3 and is refused;
     * --meth -B 4 and the genomic / neutral scorings (b = 4a) are not. */
    int conv_from = -1, conv_to = -1;
    /* --meth, relation-expanded (set_meth_rel): the filter matches the exact relation of the genomic /
     * neutral matrices instead of converted copies. A query base relx relates to the reference bases
     * relx and relx ^ 2 (OT: read T to reference T or C; OB: read A to reference A or G); every other
     * pair is the identity. The freed cell scores +a (genomic) or 0 (neutral) <= a and every
     * unrelated real cell -b, so the lemma holds; unlike the converted copies it does not relate the
     * mirror (reference T / read C), which on mostly unconverted reads (TAPS) is what saturates the
     * windows. Not for collapsed scoring, whose mirror cell scores +a: that needs set_meth. -1: off. */
    int relx = -1;

    int base() const { return a * (K - 1) + g + c; }
    int weight(int cnt) const { return std::max(a * cnt - g, 0) - c; }
    /* Rows past the last hit diagonal's end that an alignment with interval bound ub can still
     * reach at score >= tau. */
    int tail(int ub, int tau) const
    {
        const int n = ub - tau - o_del + (K - 1) * a;
        return n <= 0 ? 0 : e_del == 1 ? n : n / e_del;   // no division at the default -E 1
    }
    /* The SIMD filters take K = 5..rescue_prune_scratch_kmax and any weights (simd_wt), under the
     * --meth relation too (filter_rel_kmer_table above K = 5); a <= 16 keeps a cnt in int16 (they
     * fall back to the scalar filter where a sum would leave it). K = 3 and 4 (the band harness's
     * k_min 3) have no SIMD instantiation and go to the scalar filter. */
    bool simd_ok() const
    {
        return valid && a <= 16 && K >= 5 && K <= rescue_prune_scratch_kmax;
    }
    rescue_prune_neon::Wt simd_wt() const
    {
        rescue_prune_neon::Wt w;
        w.base = base(); w.a = a; w.c = c; w.g = g; w.toff = o_del - (K - 1) * a; w.e = e_del; w.K = K;
        return w;
    }
    /* --meth: the rescued mate is scored with mat_ot (hyp 1: reference C / read T freed) or mat_ob
     * (hyp 0: reference G / read A freed); collapsed scoring also frees the mirror cell. */
    void set_meth(int hyp)
    {
        conv_from = hyp ? 1 : 2;
        conv_to = hyp ? 3 : 0;
        relx = -1;
    }
    /* The relation-expanded alternative to set_meth (relx above): only for a matrix
     * rescue_meth_rel_matrix_ok admits (the genomic and neutral ones, not collapsed). */
    void set_meth_rel(int hyp)
    {
        conv_from = conv_to = -1;
        relx = hyp ? 3 : 0;
    }

    /* The validity conditions in order, kswv8_scoring_ok first so that no division sees a zero.
     * K is the largest valid one up to k_max (itself capped at rescue_prune_scratch_kmax): the
     * separator costs bound it, and a K they admit may still fail the charge (c > 0) or the
     * threshold (minsc > (K - 1) a) where a smaller K passes, so K steps down until one does. A
     * smaller K only makes those two easier (s falls, so c rises), so the first K that passes is
     * the largest valid one, and a scoring is refused only if no K down to max(3, k_min) passes.
     * k_min is the smallest K accepted: K >= 3 is sound, but below 5 hits are so dense (4x per K
     * step on random sequence) that the bound rarely drops below minsc. Production takes k_min 5
     * and k_max from rescue_prune_kmax (bwamem_pair.cpp); k_min below 5, and with it the scalar
     * filter's K = 3 / 4 path, exist for the band harness's random scorings, which check the
     * lemma's generality against kswv. */
    static rescue_prune_params from(int a, int b, int o_del, int e_del, int o_ins, int e_ins, int minsc,
                                    int k_min = 5, int k_max = 5)
    {
        rescue_prune_params p;
        p.a = a; p.b = b; p.o_del = o_del; p.e_del = e_del; p.o_ins = o_ins; p.e_ins = e_ins;
        p.minsc = minsc;
        if (!kswv8_scoring_ok(a, b, o_del, e_del, o_ins, e_ins)) return p;
        // K: a separator (mismatch, deletion, insertion) must cost at least (K - 1) a.
        const int km1 = std::min(std::min(k_max, rescue_prune_scratch_kmax) - 1,
                                 std::min(b, std::min(o_del, o_ins + e_ins)) / a);
        for (p.K = km1 + 1; p.K >= std::max(3, k_min); p.K--) {
            const int s = p.a * (p.K - 1);
            if (b < s || o_del < s || o_del + e_del < s || o_ins + e_ins < s) continue;
            p.c = std::min(std::min(e_del, e_ins), std::min(o_del + e_del - s, o_ins + e_ins - s));
            if (p.c <= 0) continue;      // the bound must decay along a hit-free stretch
            if (minsc <= s) continue;    // a hit-free window must not reach minsc (minsc >= 5 at defaults)
            p.g = std::min(std::min(o_del + e_del, o_ins + e_ins) - s - p.c, minsc - s - 1);
            p.valid = true;
            return p;
        }
        p.K = std::max(3, k_min);        // refused at every K (valid stays false)
        return p;
    }
    static rescue_prune_params defaults(int minsc) { return from(1, 4, 6, 1, 6, 1, minsc); }
};

/* Per-thread scratch for the scalar path. Fixed capacity (windows are capped at WCAP rows and
 * queries at QCAP bases), so nothing is allocated per call. The query tables are cached: they
 * depend only on the oriented mate, which repeats across the anchors rescued with it. */
struct rescue_prune_scratch {
    static const int WCAP = 30000, QCAP = 1024, DCAP = WCAP + QCAP + 2;
    /* Under a relation (relx >= 0) one query K-mer relates to up to 2^K reference codes, so the
     * query table holds entries (query position ent_j, next entry of the same code ent_nxt) instead
     * of query positions; a mate needing more than ECAP entries is not pruned (FULL). The SIMD filters
     * use the same cap. */
    static const int ECAP = rescue_prune_neon::REL_ECAP;
    /* The code tables (head, qcnt) span 4^K codes, allocated on first use at the largest K seen so
     * far (4^5 at the default scoring, 4^8 = 64 K at most), so a thread that never filters at
     * K > 5 never holds the large ones. A new query resets only the codes the previous one set
     * (touched: at most one per entry, so at most ECAP >= QCAP), so the size costs nothing per
     * query; ntouched < 0 means the tables must be cleared in full (clear_tables). */
    static const int KMAX = rescue_prune_scratch_kmax;
    std::vector<int16_t> head;
    std::vector<uint16_t> qcnt;
    int16_t nxt[QCAP];
    int16_t ent_j[ECAP], ent_nxt[ECAP];
    int32_t touched[ECAP];
    int ntouched = -1;
    uint8_t qcache[QCAP];
    int qlen_c = -1, qk_c = 0, qrel_c = -1;   // the cached query tables are for this length, K and relx
    bool q_over = false;                        // ... and exceeded ECAP
    uint16_t cnt[DCAP];
    int16_t minrow[DCAP];
    int32_t fwd[DCAP], bwd[DCAP];
    /* Forget the cached query and clear the code tables in full at the next call (the tests use it
     * to compare the touched-code reset against a clean table). */
    void clear_tables() { ntouched = -1; qlen_c = -1; }
};

/* Scalar implementation: any valid scoring (p.valid, which the caller checks), a build without a
 * SIMD filter, and beyond the SIMD filter's capacity or int16 range. At the parameters the SIMD
 * filters take (simd_ok) it makes the same decisions as they do. */
static inline int rescue_prune_window_scalar(const uint8_t *ref, int len1, const uint8_t *q, int len2,
                                             const rescue_prune_params &p, int max_hits,
                                             rescue_prune_scratch &s, int *hb, int *he)
{
    const int K = p.K, mask = (1 << (2 * K)) - 1, minsc = p.minsc, base = p.base();
    uint8_t orv = 0;
    for (int i = 0; i < len1; i++) orv |= ref[i];
    for (int j = 0; j < len2; j++) orv |= q[j];
    if (orv & 0xFC) return RESCUE_PRUNE_FULL;  // N present: its score (-1) breaks the lemma's accounting

    if (len2 < K || len1 < K) return RESCUE_PRUNE_FULL;
    const int relx = p.relx;
    if (len2 != s.qlen_c || K != s.qk_c || relx != s.qrel_c || memcmp(q, s.qcache, (size_t)len2) != 0) {
        const size_t ncode = (size_t)1 << (2 * K);
        if (s.head.size() < ncode) {   // grow (first use, or a larger K): every entry starts clear
            s.head.assign(ncode, -1);
            s.qcnt.assign(ncode, 0);
            s.ntouched = 0;
        } else if (s.ntouched < 0) {
            std::fill(s.head.begin(), s.head.end(), (int16_t)-1);
            std::fill(s.qcnt.begin(), s.qcnt.end(), (uint16_t)0);
        } else {
            for (int t = 0; t < s.ntouched; t++) { s.head[s.touched[t]] = -1; s.qcnt[s.touched[t]] = 0; }
        }
        s.ntouched = 0;
        s.q_over = false;
        int c = 0;
        for (int j = 0; j < K - 1; j++) c = (c << 2) | q[j];
        if (relx < 0) {
            for (int j = K - 1; j < len2; j++) {
                c = ((c << 2) | q[j]) & mask;
                if (!s.qcnt[c]) s.touched[s.ntouched++] = c;
                s.nxt[j] = s.head[c];
                s.head[c] = (int16_t)j;
                s.qcnt[c]++;
            }
        } else {
            /* The reference codes related to the K-mer ending at j: its code with any subset of the
             * relx positions flipped by ^ 2 (M = those positions' high bits), one entry each. Written
             * out here rather than shared with the SIMD filters' rescue_prune_neon::filter_rel_table
             * on purpose: this filter is their oracle. A
             * reference K-mer has one code, so every (row, j) hit is counted once. Entries go in with
             * j ascending, so each code's chain is j-descending, as nxt is. */
            int ne = 0;
            for (int j = K - 1; j < len2 && !s.q_over; j++) {
                c = ((c << 2) | q[j]) & mask;
                int M = 0;
                for (int t = 0; t < K; t++)
                    if (q[j - t] == relx) M |= 2 << (2 * t);
                for (int sm = M;; sm = (sm - 1) & M) {
                    if (ne == rescue_prune_scratch::ECAP) { s.q_over = true; break; }
                    const int rc = c ^ sm;
                    if (!s.qcnt[rc]) s.touched[s.ntouched++] = rc;
                    s.ent_j[ne] = (int16_t)j;
                    s.ent_nxt[ne] = s.head[rc];
                    s.head[rc] = (int16_t)ne++;
                    s.qcnt[rc]++;
                    if (!sm) break;
                }
            }
        }
        memcpy(s.qcache, q, (size_t)len2);
        s.qlen_c = len2;
        s.qk_c = K;
        s.qrel_c = relx;
    }
    if (s.q_over) return RESCUE_PRUNE_FULL;
    int c0 = 0;
    for (int i = 0; i < K - 1; i++) c0 = (c0 << 2) | ref[i];
    /* Gate: total hits from per-code query counts, without enumerating them. */
    int c = c0, nhits = 0;
    for (int i = K - 1; i < len1; i++) { c = ((c << 2) | ref[i]) & mask; nhits += s.qcnt[c]; }
    if (nhits > max_hits) return RESCUE_PRUNE_FULL;

    const int quanta = kswv_query_quantum8(len2), off = quanta, nd = len1 + quanta + 1;
    memset(s.cnt, 0, (size_t)nd * sizeof s.cnt[0]);
    c = c0;
    for (int i = K - 1; i < len1; i++) {
        c = ((c << 2) | ref[i]) & mask;
        if (relx < 0) {
            for (int j = s.head[c]; j >= 0; j = s.nxt[j]) {
                const int d = i - j + off;
                if (!s.cnt[d]) s.minrow[d] = (int16_t)(i - (K - 1));
                s.cnt[d]++;
            }
        } else {
            for (int e = s.head[c]; e >= 0; e = s.ent_nxt[e]) {
                const int d = i - s.ent_j[e] + off;
                if (!s.cnt[d]) s.minrow[d] = (int16_t)(i - (K - 1));
                s.cnt[d]++;
            }
        }
    }
    /* Kadane over the diagonal weights max(a cnt_d - g, 0) - c: fwd[d] / bwd[d] are the best sums of an
     * interval ending / starting at d. */
    int best = -p.c, f = 0;
    for (int d = 0; d < nd; d++) {
        f = p.weight(s.cnt[d]) + (f > 0 ? f : 0);
        s.fwd[d] = f;
        if (f > best) best = f;
    }
    if (base + best < minsc) return RESCUE_PRUNE_B1;
    int b = 0;
    for (int d = nd - 1; d >= 0; d--) {
        b = p.weight(s.cnt[d]) + (b > 0 ? b : 0);
        s.bwd[d] = b;
    }
    int lo = len1, hi = -1;
    for (int d = 0; d < nd;) {
        if (base + s.fwd[d] + s.bwd[d] - p.weight(s.cnt[d]) < minsc) { d++; continue; }
        int ub = 0, i0 = len1, dmax = -1;
        while (d < nd) {
            const int bnd = base + s.fwd[d] + s.bwd[d] - p.weight(s.cnt[d]);
            if (bnd < minsc) break;
            ub = std::max(ub, bnd);
            if (s.cnt[d]) { i0 = std::min(i0, (int)s.minrow[d]); dmax = d; }
            d++;
        }
        if (dmax < 0) continue;
        lo = std::min(lo, i0);
        hi = std::max(hi, (dmax - off) + quanta - 1 + p.tail(ub, minsc));
    }
    if (hi < 0) return RESCUE_PRUNE_B1;
    *hb = std::max(0, lo);
    *he = std::min(len1 - 1, hi);
    return RESCUE_PRUNE_B2;
}

/* The per-diagonal arrays behind a RESCUE_PRUNE_B2 decision, for deriving diagonal components at
 * thresholds above minsc (rescue_band.h). Diagonal index x in [0, nd) is the unshifted diagonal
 * d = i - j = x - off, with nd = len1 + off + 1 and off the query's 8-bit quantum. Exactly one of
 * bnd16 (SIMD filter: the bound precomputed) or fwd / bwd (scalar: bnd = base + fwd + bwd -
 * weight(cnt), with the call's constants base / a / c / g, which are 7 / 1 / 1 / 2 at the default scoring)
 * is set; mw / hw are set with bnd16. minsc is the threshold of the filter call that produced the view
 * (on the SIMD filter, the threshold of mw, hw and comps). The pointers alias the filter's per-thread scratch, so a view is
 * valid only until the next filter call on the same thread. Readable lengths, which band planning's
 * vector loads rely on: on the SIMD filter (it accepts nd + 32 <= NeonScratch::CAP / X86Scratch::CAP) cnt and
 * minrow at least nd + 32 entries and bnd16 at least nd + 64 (the scratch's VIEW_PAD); on the scalar path nd,
 * which is all the scalar planner reads. */
struct rescue_prune_view {
    int nd = -1, off = 0;
    /* The SIMD filter answered this call from its repeat memo: the window bytes, the mate bytes,
     * the lengths, the hit gate, the threshold, the bound weights and the relation equal the
     * previous filter call's on this thread. */
    bool repeat = false;
    /* keyed: the SIMD filter decided, and key summarizes its inputs (window, mate, lengths, hit
     * gate, threshold, bound weights, relation). Equal inputs have equal keys; a caller finding an
     * earlier job with this key compares the bytes before treating it as the same job
     * (rescue_prune_neon.h whash / qhash). */
    bool keyed = false;
    uint64_t key = 0;
    /* The sampled hit count (rescue_prune_window's probe_hits) kept the full window before the
     * filter ran: keyed and key are set (from the job's inputs, as for a filtered job), nothing
     * else of the view is. */
    bool probed = false;
    int minsc = 0;   // the filter call's threshold
    int base = 7, a = 1, c = 1, g = 2;   // the call's bound constants: bnd = base + fwd + bwd - weight(cnt)
    int weight(int n) const { return std::max(a * n - g, 0) - c; }
    const uint16_t *cnt = nullptr;
    const int16_t *minrow = nullptr;
    const int16_t *bnd16 = nullptr;
    const int32_t *fwd = nullptr, *bwd = nullptr;
    const uint64_t *mw = nullptr;   // SIMD filter: bitset of diagonals with bnd >= minsc
    const uint64_t *hw = nullptr;   // SIMD filter: bitset of diagonals with bnd >= minsc and a hit
    /* SIMD filter: its own components at bnd >= minsc with a hit (all of [0, nd)), in diagonal
     * order; the first min(ncomp, ncomp_stored) are in comps. ncomp < 0: not available. */
    const rescue_prune_neon::Comp *comps = nullptr;
    int ncomp = -1, ncomp_stored = 0;
};

/* The view of a rescue_prune_window_scalar call on (len1, len2) under p that returned
 * RESCUE_PRUNE_B2. */
static inline rescue_prune_view rescue_prune_scalar_view(const rescue_prune_scratch &s, int len1, int len2,
                                                         const rescue_prune_params &p)
{
    rescue_prune_view v;
    v.minsc = p.minsc;
    v.base = p.base(); v.a = p.a; v.c = p.c; v.g = p.g;
    v.off = kswv_query_quantum8(len2);
    v.nd = len1 + v.off + 1;
    v.cnt = s.cnt; v.minrow = s.minrow; v.fwd = s.fwd; v.bwd = s.bwd;
    return v;
}

/* The SIMD filter this build dispatches to, at any threshold: NEON on aarch64
 * (rescue_prune_neon.h), the SSE4.1 / SSSE3 port on the AVX2-floor x86 builds (rescue_prune_x86.h),
 * none elsewhere. Both return the scalar filter's decisions and the same view, under the --meth
 * relation (relx) too. */
#if defined(__aarch64__)
#define RESCUE_PRUNE_HAVE_SIMD 1
typedef rescue_prune_neon::NeonScratch rescue_prune_simd_scratch_t;
static inline rescue_prune_neon::Kind rescue_prune_simd_lean(const rescue_prune_neon::Job &jb,
                                                             rescue_prune_simd_scratch_t &s, int &hb,
                                                             int &he, int max_hits, int minsc,
                                                             const rescue_prune_neon::Wt &wt, int relx)
{
    return rescue_prune_neon::lean_neon(jb, s, hb, he, max_hits, minsc, wt, relx);
}
static inline bool rescue_prune_simd_probe_over(const uint8_t *ref, int len1, const uint8_t *q, int len2, int f,
                                                int t, long thr, rescue_prune_neon::ProbeScratch &ps)
{
    return rescue_prune_neon::probe_over(ref, len1, q, len2, f, t, thr, ps);
}
#elif defined(__AVX2__)
#define RESCUE_PRUNE_HAVE_SIMD 1
typedef rescue_prune_x86::X86Scratch rescue_prune_simd_scratch_t;
static inline rescue_prune_neon::Kind rescue_prune_simd_lean(const rescue_prune_neon::Job &jb,
                                                             rescue_prune_simd_scratch_t &s, int &hb,
                                                             int &he, int max_hits, int minsc,
                                                             const rescue_prune_neon::Wt &wt, int relx)
{
    return rescue_prune_x86::lean_x86(jb, s, hb, he, max_hits, minsc, wt, relx);
}
static inline bool rescue_prune_simd_probe_over(const uint8_t *ref, int len1, const uint8_t *q, int len2, int f,
                                                int t, long thr, rescue_prune_neon::ProbeScratch &ps)
{
    return rescue_prune_x86::probe_over(ref, len1, q, len2, f, t, thr, ps);
}
#else
#define RESCUE_PRUNE_HAVE_SIMD 0
#endif

#if RESCUE_PRUNE_HAVE_SIMD
/* The calling thread's SIMD filter scratch (tables, per-diagonal arrays, query cache, memo). */
static inline rescue_prune_simd_scratch_t &rescue_prune_simd_scratch()
{
    static thread_local rescue_prune_simd_scratch_t ss;
    return ss;
}
#endif

/* Calls on this thread that the SIMD filter answered from its repeat memo (0 without one), for
 * BWA3_RESCUE_PRUNE_STATS and the tests. */
static inline uint64_t rescue_prune_memo_hits()
{
#if RESCUE_PRUNE_HAVE_SIMD
    return rescue_prune_simd_scratch().memo_hits;
#else
    return 0;
#endif
}

/* The default hit gate (BWA3_RESCUE_PRUNE_MAX_HITS unset). pass0_banded: this run bands its pruned
 * pass-0 parents (banding on, a pass-0 cost gate above 0, rescue_band_pass0_on, and a scoring the
 * band kernels take, rb_scoring::valid); meth: a --meth
 * pruning run whose pruned windows are not banded. When pruned windows are banded, 1500 on Apple
 * silicon and 1000 elsewhere, else 400.
 *
 * The gate trades the filter's work on dense windows against the DP rows it saves. Where the
 * pruned windows run as bands, more of them turn into savings, which pays for the filter on the
 * denser windows; where they run on the hull (a pass-0 cost gate of 0, and --meth runs that do not
 * band), 400 stays best. Measured, -t 16, 5M-pair WGS slice, interleaved, output
 * identical at every value:
 *   aarch64 (Graviton 4): best of {400, 1000, 3000, 10^4, 10^9} at minsc 19 is 1000. Re-swept on an
 *   Apple M4 Max after the later rescue levers (hg38, CPU cycles, interleaved, 1500 vs 1000):
 *   simulated 2 x 250 bp, 150 k pairs, -t 8, about -7 % (8 of 8 reps); real 2 x 148 bp, 500 k pairs,
 *   -t 8, under -1 % (8 of 10); 2 x 75 bp and 1.5 M pairs of 148 bp at -t 16
 *   inside the run spread; 2000 no better than 1500. On Graviton 4 (clang 19) 1500 takes 0.1 % more
 *   CPU than 1000 (6 of 6 reps), so only Apple silicon takes 1500. x86 and a TAPS run were not
 *   re-swept.
 *   x86 AVX2, with lazy score2 (round 1 at the ungapped floor, which makes a banded parent much
 *   cheaper than when 400 was chosen there): Zen 3 400 / 1000 / 2000 CPU 730.1 / 676.3 / 680.0 s
 *   (-7.4 % at 1000); Zen 4 forced to AVX2 415.5 / 397.1 / 395.9 s (-4.4 %); full-window jobs
 *   9.65 M -> 1.67 M of 13.46 M.
 *   x86 AVX-512BW on the hull (pass-0 cost gate 0): Zen 4 400 / 1000 CPU 395.3 / 402.0 s, so
 *   400 on the hull; banded with the 1000 gate (at a cost gate of 85 then; 60 now,
 *   rescue_band_cost_pct_default) the same host takes 383.3 s.
 * --meth: a pruning run on converted copies (EM-seq) does not band its pruned windows by default
 * (rescue_band_meth_on), so it takes 400 (Graviton 4, EM-seq panel 5 M pairs, wall, 400 vs 1000:
 * genomic -3.3 %, collapsed -B 4 flat); a relation run (TAPS) bands them and takes the
 * banded gate (Graviton 4, TAPS 1 M pairs, wall, 400 vs 1000: neutral +2.6 %, genomic +2.7 %, 10 reps, p < 1e-4). The
 * 16-bit pruning figures (Graviton 4, prune on vs off, -t 16, 5M-pair WGS slice / 5M-pair WES slice: -A 2 -10.0 /
 * -14.9 %, -A 3 -B 12 -O 18 -E 3 -9.3 / -13.3 %, every job 16-bit) are whole runs at 1000. */
static inline int rescue_prune_max_hits_default(bool pass0_banded, bool meth)
{
#if defined(__aarch64__) && defined(__APPLE__)
    const int banded = 1500;
#else
    const int banded = 1000;
#endif
    return pass0_banded && !meth ? banded : 400;
}

/* Whether a --meth matrix (mat_ot / mat_ob, mem_opt_fill_meth_mat's 5 x 5 [ref * 5 + read] table)
 * scores exactly what the relation of hypothesis hyp (set_meth_rel) relates: at most a on the
 * diagonal and on the freed cell (OT, hyp 1: reference C / read T; OB, hyp 0: reference G / read A),
 * and at most -b on every other A / C / G / T pair, so no pair the relation does not relate can
 * score like a match. The genomic and neutral matrices pass; the collapsed one, which also frees the
 * mirror cell (reference T / read C, reference A / read G), does not. N cells (-1) are outside it: the
 * filters return FULL on N. */
static inline bool rescue_meth_rel_matrix_ok(const int8_t *mat, int hyp, int a, int b)
{
    const int fr = hyp ? 1 : 2, fq = hyp ? 3 : 0;
    for (int r = 0; r < 4; r++)
        for (int q = 0; q < 4; q++) {
            const int v = mat[r * 5 + q];
            if (r == q || (r == fr && q == fq) ? v > a : v > -b) return false;
        }
    return true;
}

/* BWA3_RESCUE_PRUNE_METH_X86's host default (rescue_prune_meth_x86 in bwamem_pair.cpp): 1, except
 * 0 on AMD Zen 5 when kswv runs at the AVX-512BW tier, where the filter costs more than the 64-lane
 * kswv it saves (figures with rescue_prune_cost_ok below). Pure, so the unit tests pin it. */
static inline int rescue_prune_meth_x86_default(bool avx512, bool zen5)
{
    return avx512 && zen5 ? 0 : 1;
}

/* Whether pruning pays for the scoring and threshold p (the cost gate beside the exactness
 * preconditions, p.valid among them, which the caller checks), for a run under --meth (meth) or not,
 * where meth_fits says the run's --meth filter fits its reads (EM-seq / bisulfite chemistry on
 * converted copies, or any run filtering under the relation, set_meth_rel), whose kswv runs at the
 * AVX-512BW tier (avx512) or not, and meth_x86 is whether x86's --meth switch admits the run
 * (BWA3_RESCUE_PRUNE_METH_X86: 1 a run on converted copies, 2 one under the relation too;
 * aarch64 ignores it).
 * On aarch64 everywhere but --meth with other chemistry on converted copies, the scalar filter
 * included (Graviton 4, prune on vs off, wall, 5M-pair WES slice / 5M-pair WGS slice: -B 6 -13.9 / -5.7 %, -O 8 -E 2
 * -6.9 / -2.9 %, -x intractg -6.4 / -1.1 %). The converted-copy filter (set_meth) fits reads whose
 * unmethylated C's are converted; TAPS reads are mostly unconverted, so collapsing them to three
 * letters leaves little to prune (EM-seq panel, 5 M pairs: genomic -9.0 %, collapsed -B 4 -10.1 %;
 * TAPS -0.1 %), while the relation keeps 72 % of TAPS rescue rows where converted copies keep 96 %
 * and pays with banding (TAPS, 1 M pairs, prune + band vs neither: neutral -3.8 %, genomic -4.2 %).
 * On x86 --meth only where BWA3_RESCUE_PRUNE_METH_X86 admits the run (unset: 1, converted copies,
 * except 0 on AMD Zen 5 at the AVX-512BW tier), then where its filter fits
 * (meth_fits, as on aarch64) and the SIMD filter runs, at any seed length (the AVX-512BW
 * seed-length gate below was measured on runs without --meth and does not apply). With the
 * pass-1 band kept, the hit sample in front of the filter and the length sort limited to groups
 * holding a narrowed window: -t 16, CPU (user + sys), 1 vs 0, same binary, 6 to 10 interleaved
 * reps, output identical. EM-seq, 5.18 M pairs of 68 bp reads on hg38, genomic scoring: Zen 3 AVX2
 * -3.5 %, Zen 4 AVX-512BW -2.9 % and forced AVX2 -3.5 %, Sapphire Rapids AVX-512BW -3.7 %, Zen 5
 * forced AVX2 -4.0 %, Zen 5 AVX-512BW +2.3 % (so its default is 0); at -k 25 Zen 4 -3.6 %, Sapphire
 * Rapids -5.4 %, Zen 5 AVX-512BW -0.8 %. Simulated 150 bp EM-seq, 2 M pairs on chr21: -0.5 to +0.6 %
 * on those four hosts (-0.01 % pooled, 28 paired reps), nearly every window kept full by the
 * sample's size gate. TAPS under the relation (2): +5.1 to +10.2 % on every host, so 1 leaves it
 * out. On Zen 5 at the AVX-512BW tier the filter costs more per job than the 64-lane kswv it saves
 * (thread-s on the hg38 set: filter 21.7, kswv pass 0 42.7 -> 25.5). As first measured (both
 * chemistries, pass 1 unbanded on top of EM-seq pruning, no sample) it lost: hg38 EM-seq -2.0 to
 * +5.0 %, chr21 EM-seq +3.8 to +6.8 %, TAPS +5.3 to +9.5 %. Earlier x86 --meth runs, measured
 * before the later AVX2 and AVX-512BW kswv changes, gained nothing either (Zen 5, EM-seq genomic +0.1 %, collapsed -B 4 +1.6 %, TAPS
 * +5.0 %; the relation filter, single thread over 5.57 M TAPS rescue jobs, cost 8.0 s to save
 * about 5 thread-s of kswv). Without --meth, x86 prunes only where the SIMD filter runs
 * (simd_ok: K = 5 to 8, a <= 16): the scalar filter costs more than it
 * saves against the cheaper x86 kswv (Zen 5 AVX-512, prune on vs off, scalar-filtered: -O 8 -E 2 +13.3 / +4.7 %, -x intractg
 * +14.6 / +4.9 %), while the SIMD filter at those scorings wins or breaks even (Zen 3 AVX2: -O 8
 * -E 2 -2.6 / -7.2 %, -x intractg -0.3 / -6.2 %; Zen 5: all within 1 %), and not at the AVX-512BW
 * tier from seed length 25 (-k 25; minsc >= 25 a, since minsc = min_seed_len * a): there
 * the 64-lane kswv is cheap and few rescues pass at a long seed length, so the filter costs more
 * than it saves (Zen 5 5M-pair WGS slice: +1.0 / +2.4 / +1.2 / +1.3 % at -k 25 / 28 / 32 / 40; 5M-pair WES slice
 * -1.3 / +0.9 / -0.8 / -1.2 %). Re-measured after the two-row u8 kswv sweep (#646): dropping the
 * gate still loses (Zen 4 5M-pair WGS slice, 5 interleaved reps, wall: +0.7 % at -k 25, +0.6 % at -k 32; the
 * filter's 12-13 thread-s exceed the 7-10 thread-s of kswv it saves). AVX2 still wins at -k 32 (Zen 3 5M-pair WES slice -3.8 %). The gate is on the
 * seed length, not on minsc: scaling a scales every score and the threshold alike, so -A 2 at the
 * default -k 19 prunes like -A 1 does (Zen 5 AVX-512BW, prune on vs off, -t 16, 3 reps, 5M-pair WGS slice:
 * -A 2 -2.5 %, -A 2 -B 8 -O 12 -E 2 -2.2 %, -A 3 -B 12 -O 18 -E 3 -1.7 %; 5M-pair WES slice flat). The gate
 * covers 16-bit jobs too, which every job at -A 2 with 150 bp mates is: the same filter decides
 * them, and the kswv they save is the 16-bit kernel, which has half the lanes. The Zen 5 AVX-512BW
 * figures were measured on the one-row u8 kswv body; its two-row sweep (BWA3_RESCUE_ROWPAIR) makes
 * each kswv cell cheaper, which moves both break-evens, so re-measure against it before retuning. */
static inline bool rescue_prune_cost_ok(const rescue_prune_params &p, bool meth, bool meth_fits, bool avx512,
                                        bool meth_x86)
{
#if defined(__aarch64__)
    (void)p; (void)avx512; (void)meth_x86;
    return !meth || meth_fits;
#else
    if (meth) return meth_x86 && meth_fits && p.simd_ok();
    return p.simd_ok() && !(avx512 && p.minsc >= 25 * p.a);
#endif
}

/* Decide how much of a rescue window must be computed, for a job on either kswv width. The hull
 * bound counts the query-pad columns of the 8-bit kernels (kswv_query_quantum8) as matches; the
 * 16-bit kernels pad to kswv_query_quantum16, which is never more, and score their pad columns
 * no higher, so on a 16-bit job the bound only over-counts and both decisions stay exact.
 *   ref, len1   reference window, bases 0-3 (>= 4 is N)
 *   q, len2     oriented mate, bases 0-3 (>= 4 is N)
 *   p           the scoring and the rescue score threshold p.minsc (min_seed_len * a); an invalid
 *               p (rescue_prune_params::from refused it) always gives FULL
 *   max_hits    return FULL when the window and mate share more K-mer hits than this: the filter
 *               would cost more than the DP rows it can save
 *   hb, he      inclusive sub-window rows, set for RESCUE_PRUNE_B2
 *   view        optional: for RESCUE_PRUNE_B2, the per-diagonal arrays the decision came from
 *               (rescue_prune_view); left empty (nd = -1) otherwise
 *   probe_hits  --meth converted copies at K = 5 only (ignored elsewhere, and without a SIMD
 *               filter); 0: off. Above 0, a sampled hit count (rescue_prune_simd_probe_over) is
 *               taken first, and a job whose estimate exceeds probe_hits returns FULL without
 *               running the filter (view->probed).
 *               FULL is exact for any job, so this moves no output, only which jobs are filtered. */
/* With the SIMD filter inlined into it this is a few thousand instructions, and whether the aligner's
 * per-job caller (mem_matesw_batch_pre) should hold it or call it differs by architecture, each way
 * measured against the other in one interleaved round (-t 16, 12 reps, 5M-pair WGS slice / 5M-pair WES slice, output
 * identical): on aarch64 the call is faster (Graviton 4, inlined vs called: wall +0.12 % / +0.08 %,
 * user CPU +0.14 % / +0.18 %), on x86 the inlined body is (Zen 5 AVX-512BW, called vs inlined: wall
 * +0.70 % / +1.21 %, user CPU +0.77 % / +0.82 %). The attribute pins each. */
#if defined(__aarch64__)
#define RESCUE_PRUNE_WINDOW_INLINE __attribute__((noinline))
#else
#define RESCUE_PRUNE_WINDOW_INLINE inline
#endif
static RESCUE_PRUNE_WINDOW_INLINE int rescue_prune_window(const uint8_t *ref, int len1, const uint8_t *q, int len2,
                                                          const rescue_prune_params &p, int max_hits, int *hb, int *he,
                                                          rescue_prune_view *view = nullptr, int probe_hits = 0)
{
    if (view) *view = rescue_prune_view();
    *hb = *he = -1;
    (void)probe_hits;   // read where a SIMD filter is built
    // An invalid p (at the defaults, minsc < 5: the base term 5 already reaches the threshold, so
    // nothing is provable) keeps the full window.
    if (!p.valid || len1 < 5 || len2 < 5 || len2 > rescue_prune_scratch::QCAP
        || len1 > rescue_prune_scratch::WCAP)
        return RESCUE_PRUNE_FULL;
    /* The two --meth modes are exclusive (set_meth / set_meth_rel each clear the other); a p with
     * both set would be filtered under neither argument. */
    if (p.conv_from >= 0 && p.relx >= 0) return RESCUE_PRUNE_FULL;
    if (p.conv_from >= 0) {   // --meth: exact matching of converted copies (see conv_from)
        static thread_local uint8_t cref[rescue_prune_scratch::WCAP], cq[rescue_prune_scratch::QCAP];
        const uint8_t f = (uint8_t)p.conv_from, t = (uint8_t)p.conv_to;
        /* The conversion maps a base to a base (f, t < 4), so an N survives it: check for one in
         * the same pass and skip the filter call that would return FULL for it. The filters below
         * then run on the copies; nothing they read of p depends on the conversion. (Not a
         * recursive call, so the function stays one straight path.) */
#if RESCUE_PRUNE_HAVE_SIMD
        /* The sampled hit count, before anything is copied: a job it puts over probe_hits keeps
         * its full window, as one over the hit gate does. */
        if (probe_hits > 0 && p.K == 5) {
            static thread_local rescue_prune_neon::ProbeScratch ps;
            if (rescue_prune_simd_probe_over(ref, len1, q, len2, f, t, probe_hits, ps)) {
                /* Keyed like a filtered job, so a job repeating this one byte for byte can still
                 * read its result (the caller compares the bytes): equal inputs take this branch
                 * alike and get equal keys, from the window (the probe answers true only for
                 * windows of 132 rows and up, so the key's 48 bytes are inside it), the mate, the
                 * conversion and the threshold. */
                if (view) {
                    view->probed = view->keyed = true;
                    view->key = (rescue_prune_neon::filter_window_key(ref, len1) ^ (ps.qhash * 0x9E3779B97F4A7C15ULL))
                                + (uint64_t)probe_hits * 0xD6E8FEB86659FD93ULL + (uint64_t)(f + 1) * 0xA24BAED4963EE407ULL
                                + 0xC2B2AE3D27D4EB4FULL;
                }
                return RESCUE_PRUNE_FULL;
            }
        }
#endif
        uint8_t orv = 0;
        for (int i = 0; i < len1; i++) { orv |= ref[i]; cref[i] = ref[i] == f ? t : ref[i]; }
        for (int j = 0; j < len2; j++) { orv |= q[j]; cq[j] = q[j] == f ? t : q[j]; }
        if (orv & 0xFC) return RESCUE_PRUNE_FULL;   // N: as the filters decide it
        ref = cref; q = cq;
    }
    const int minsc = p.minsc;
#if RESCUE_PRUNE_HAVE_SIMD
    if (p.simd_ok()) {   // the scalar filter's decisions at any minsc, weights and relation, faster
        rescue_prune_simd_scratch_t &ss = rescue_prune_simd_scratch();
        const rescue_prune_neon::Job jb{len1, len2, 0, 0, -1, -1, ref, q};
        int h, e;
        const uint64_t hits0 = ss.memo_hits;
        const rescue_prune_neon::Wt wt = p.simd_wt();
        const rescue_prune_neon::Kind k = rescue_prune_simd_lean(jb, ss, h, e, max_hits, minsc, wt, p.relx);
        if (view) {
            view->repeat = ss.memo_hits != hits0;
            view->keyed = k != rescue_prune_neon::FALLBACK;
            const uint64_t wkey = (uint64_t)(uint32_t)wt.base ^ (uint64_t)(uint32_t)wt.a << 16
                                  ^ (uint64_t)(uint32_t)wt.c << 32 ^ (uint64_t)(uint32_t)wt.g << 8
                                  ^ (uint64_t)(uint32_t)wt.toff << 40
                                  ^ (uint64_t)(uint32_t)wt.e << 52 ^ (uint64_t)(uint32_t)(p.relx + 1) << 60
                                  ^ (uint64_t)(uint32_t)wt.K << 56;
            view->key = (ss.whash ^ (ss.qhash * 0x9E3779B97F4A7C15ULL)) + (uint64_t)max_hits * 0xD6E8FEB86659FD93ULL
                        + (uint64_t)minsc * 0xA24BAED4963EE407ULL + wkey * 0xC2B2AE3D27D4EB4FULL;
        }
        if (k == rescue_prune_neon::B1) return RESCUE_PRUNE_B1;
        if (k == rescue_prune_neon::FULL) return RESCUE_PRUNE_FULL;
        if (k == rescue_prune_neon::B2) {
            *hb = h; *he = e;
            if (view) {
                view->off = kswv_query_quantum8(len2);
                view->nd = len1 + view->off + 1;
                view->minsc = minsc;
                view->base = p.base(); view->a = p.a; view->c = p.c; view->g = p.g;
                view->cnt = ss.cnt; view->minrow = ss.minrow; view->bnd16 = ss.bnd;
                view->mw = ss.mw; view->hw = ss.hw;
                view->comps = ss.comps; view->ncomp = ss.ncomp;
                view->ncomp_stored = std::min(ss.ncomp, (int)rescue_prune_simd_scratch_t::COMP_CAP);
            }
            return RESCUE_PRUNE_B2;
        }
        // FALLBACK: beyond the SIMD filter's capacity or int16 range -> int32 scalar filter below.
    }
#endif
    static thread_local rescue_prune_scratch s;
    const int kind = rescue_prune_window_scalar(ref, len1, q, len2, p, max_hits, s, hb, he);
    if (view && kind == RESCUE_PRUNE_B2) *view = rescue_prune_scalar_view(s, len1, len2, p);
    return kind;
}

#endif
