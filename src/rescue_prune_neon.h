/* NEON implementation of the exact rescue-pruning filter (see rescue_prune.h).
 *
 * rescue_prune_neon::lean_neon() returns exactly the same (kind, hb, he) as the scalar
 * rescue_prune_neon::lean() on every input -- verified with 0 disagreements on 1.97 M real
 * wgs/wes rescue jobs and ~70 K adversarial fuzz jobs (incl. N, tiny lengths, poly-A,
 * int16-range stress) -- and runs ~2x faster on Graviton4. The threshold minsc (min_seed_len * a,
 * 19 at defaults) is a runtime argument; MINSC is only its default. lean() is the int16 reference
 * the NEON rewrite was derived from, kept as a test oracle.
 *
 * Overview and gates: docs/src/developer-guide/rescue-pruning.md. */
#ifndef BWA_MEM3_RESCUE_PRUNE_NEON_H
#define BWA_MEM3_RESCUE_PRUNE_NEON_H

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>
#include "kswv_quantum.h"
#if defined(__aarch64__)
#include <arm_neon.h>
#include "neon_transpose.h"
#endif

namespace rescue_prune_neon {

static const int MINSC = 19;   // the default threshold (min_seed_len * a at defaults)
// The NEON filter's hit capacity: every int16 sum it forms stays in range at or below this many
// hits (steps 6 and 7); above it (reachable only with the hit gate opened past it) it returns
// FALLBACK and the int32 scalar filter decides.
static const int HIT_CAP = 28000;
// Rel (--meth relation): the entry cap of the query tables; a mate needing more entries gives FULL.
// rescue_prune_scratch::ECAP (scalar) is the same.
static const int REL_ECAP = 16384;
// filter_ent4 masks entry ids with REL_ECAP - 1, and entry ids live in int16 (hd, sec, JA / JB, the
// scalar filter's head / ent_nxt) and in ENT's 16-bit next field, with -1 as the chain's end.
static_assert((REL_ECAP & (REL_ECAP - 1)) == 0 && REL_ECAP <= 32767,
              "REL_ECAP must be a power of two that fits an int16 entry id");

struct Job {
    int len1, len2, score, te, hb, he;
    const uint8_t *ref, *qry;
};

/* The bound's constants for K-mer hits (rescue_prune_params::simd_wt): interval bound
 * base + sum_d (max(a cnt_d - g, 0) - c), tail max(0, ub - minsc - toff) / e past the last hit diagonal
 * (toff = o_del - (K - 1) a, e = e_del), and the K-mer length K itself (5, or 6..KMAXN, with exact
 * matching or under the relation). The defaults are the default scoring's: K = 5,
 * 7 + sum (max(cnt - 2, 0) - 1) and ub - minsc - 2. */
struct Wt {
    int base = 7, a = 1, c = 1, g = 2, toff = 2, e = 1, K = 5;
    bool dflt() const { return base == 7 && a == 1 && c == 1 && g == 2 && toff == 2 && e == 1 && K == 5; }
    int tail(int ub, int minsc) const { const int n = ub - minsc - toff; return n <= 0 ? 0 : e == 1 ? n : n / e; }
    bool operator==(const Wt &o) const
    {
        return base == o.base && a == o.a && c == o.c && g == o.g && toff == o.toff && e == o.e && K == o.K;
    }
};

// FALLBACK: the job exceeds the NEON path's capacity (window > ~4000 rows, or more than HIT_CAP
// hits); the caller must use the int32 scalar filter. (lean() below is int16 and
// fixed-size, so it must NOT be used as the fallback.)
enum Kind { FULL = 0, B1 = 1, B2 = 2, FALLBACK = 3 };

struct Scratch {
    int16_t head[1024];
    int16_t nxt[1024];
    uint16_t cnt[4096];
    int16_t minrow[4096];
    int16_t fwd[4096], bwd[4096];
    uint8_t qcnt[1024];
};

// Production-style filter. Returns FULL (N present: run the full window), B1 (proven score <
// minsc) or B2 with the inclusive hull [hb, he].
static inline Kind lean(const Job &jb, Scratch &s, int &hb, int &he, int minsc)
{
    const uint8_t *ref = jb.ref, *q = jb.qry;
    const int len1 = jb.len1, len2 = jb.len2;
    hb = he = -1;
    uint8_t orv = 0;
    for (int i = 0; i < len1; i++) orv |= ref[i];
    for (int j = 0; j < len2; j++) orv |= q[j];
    if (orv & 0xFC) return FULL;
    if (len1 < 5 || len2 < 5) return B1;
    const int quanta = kswv_query_quantum8(len2), off = quanta, nd = len1 + quanta + 1;

    memset(s.head, 0xFF, sizeof s.head);
    int c = (q[0] << 6) | (q[1] << 4) | (q[2] << 2) | q[3];
    for (int j = 4; j < len2; j++) {
        c = ((c << 2) | q[j]) & 1023;
        s.nxt[j] = s.head[c];
        s.head[c] = (int16_t)j;
    }
    memset(s.cnt, 0, nd * sizeof(uint16_t));
    c = (ref[0] << 6) | (ref[1] << 4) | (ref[2] << 2) | ref[3];
    for (int i = 4; i < len1; i++) {
        c = ((c << 2) | ref[i]) & 1023;
        for (int j = s.head[c]; j >= 0; j = s.nxt[j]) {
            const int d = i - j + off;
            if (!s.cnt[d]) s.minrow[d] = (int16_t)(i - 4);
            s.cnt[d]++;
        }
    }
    const int g = std::min(2, minsc - 5);   // rescue_prune_params::g
    auto wt = [&](int d) { return std::max((int)s.cnt[d] - g, 0) - 1; };
    int best = -1, f = 0;
    for (int d = 0; d < nd; d++) {
        f = wt(d) + (f > 0 ? f : 0);
        s.fwd[d] = (int16_t)f;
        if (f > best) best = f;
    }
    if (5 + g + best < minsc) return B1;
    int b = 0;
    for (int d = nd - 1; d >= 0; d--) {
        b = wt(d) + (b > 0 ? b : 0);
        s.bwd[d] = (int16_t)b;
    }
    int lo = len1, hi = -1;
    for (int d = 0; d < nd;) {
        auto bnd = [&](int x) { return 5 + g + s.fwd[x] + s.bwd[x] - wt(x); };
        if (bnd(d) < minsc) { d++; continue; }
        int ub = 0, i0 = len1, dmax = -1;
        while (d < nd && bnd(d) >= minsc) {
            ub = std::max(ub, bnd(d));
            if (s.cnt[d]) { i0 = std::min(i0, (int)s.minrow[d]); dmax = d; }
            d++;
        }
        if (dmax < 0) continue;
        lo = std::min(lo, i0);
        hi = std::max(hi, (dmax - off) + quanta - 1 + std::max(0, ub - minsc - 2));
    }
    if (hi < 0) return B1;
    hb = std::max(0, lo);
    he = std::min(len1 - 1, hi);
    return B2;
}

// ---- lean_neon: NEON rewrite of lean() with identical (Kind, hb, he) on every input ----
//
// Design (aarch64):
//  1. N check (vector OR) while copying ref and query into zero-padded buffers, so the vector
//     5-mer code passes never read past either sequence.
//  2. Query table, cached per oriented query: tab[code] = (off - j_last) | MULTI (0x2000 if the
//     code occurs more than once) | occurrences << 16, a 1024-bit presence bitmap pres[], and
//     nxt[j] chaining earlier occurrences (as lean).
//  3. Hit rows, 16 at a time: 5-mer codes and a presence-bitmap lookup (two 64-byte TBLs) in NEON;
//     the rows whose code occurs in the query (~1/3 of a window) and their codes are left-packed
//     into lists with a TBL shuffle table. No scalar work per window row.
//  4. Layer 1, 8 hit rows at a time: four scalar table loads per 64-bit word of codes give each
//     row's representative hit (latest query occurrence), diagonal d = row + off - j_last; runs of
//     consecutive rows on one diagonal (a run of L rows on d = L hits on d), the multi rows, and
//     the exact hit total for the gate (sum of occurrences) come out of the same vector pass.
//  5. Per run: cnt[d] += L, minrow[d] = first touch (layer-1 runs are applied last to first, so a
//     plain store suffices). Remaining occurrences of multi codes in "layers": layer L holds each
//     row whose code occurs >= L times, with its L-th latest query position; within a layer
//     consecutive rows on one diagonal collapse to runs again, minrow by min, and the next layer
//     is gathered in the same pass. There are no per-hit read-modify-write chains through cnt[]
//     (lean's cost), and no per-row branches (lean's mispredicts).
//  6. Kadane as scans: P = prefix sum of w = max(cnt-2,0)-1, PM(d) = min(0, P[0..d-1]), fwd = P - PM, max fwd
//     < minsc - 7 -> B1; SX(d) = max_{b>=d} P[b]; bnd(d) = 7 + SX(d) - PM(d) (== 7 + fwd + bwd - w).
//     The diagonals are cut into 8 segments (one per lane) and transposed 8x8 in registers, so
//     each scan step is one vertical op for 8 diagonals; segment carries join them. Exact while
//     |P| < 32768, guaranteed by hits <= HIT_CAP; above that it returns FALLBACK and the caller
//     runs the int32 scalar filter (rescue_prune_window_scalar), never the int16 lean().
//  7. Components: bitsets of (bnd >= minsc) and (bnd >= minsc && cnt > 0) built in the backward scan;
//     per component with a hit (few) ub = vector max of bnd, dmax = highest hit bit, and
//     lo = masked vector min of minrow.
//  Rel (--meth relation, relx >= 0; rescue_prune_params::relx): a query base relx relates to the
//  reference bases relx and relx ^ 2, so the 5-mer ending at j relates to its code with any subset
//  of its relx positions flipped by ^ 2. Step 2 inserts one entry per related code: ENT[e] = j |
//  next entry of that code << 16 (j-descending chains, as nxt), with tab / pres per related code as
//  before (occurrences = entries, so the gate and hits stay exact counts) and sec[code] = the
//  code's second-latest entry. Layer 1 is unchanged except that multi rows carry their code;
//  layers >= 2 walk entry ids (J = sec[code], then ENT's next) instead of query positions. A query
//  needing more than ECAP entries gives FULL, as the scalar filter does.
//  K > 5 (KK; Wt::K): step 2 builds the K-mer table (filter_kmer_table; under Rel, filter_rel_kmer_table,
//  whose pres holds the related 5-mers and whose entries chain through hdk / seck), and step 3's
//  5-mer test keeps a superset of the K-mer hit rows: a row whose K-mer occurs in the query has its
//  own 5-mer there, and so do rows r - 1 .. r - (KK - 5), whose 5-mers lie inside that K-mer, so the
//  row's presence bit is ANDed with theirs (the chained prefilter; the previous block's bits carry
//  across blocks). The survivors then get their K-mer code and are kept only if presk has it and
//  they end a K-mer (row >= KK - 1). Steps 4-7 run unchanged on the K-mer table, with
//  minrow = row - (KK - 1).
/* A diagonal component at the filter call's minsc with a hit, as step 7 finds it (shifted diagonal
 * indices x = d + off): the mw run [a, b), ub = max bnd over it, i0 = min minrow over its hit
 * diagonals, dmax = its highest hit diagonal. rescue_band.cpp reuses the list instead of rescanning
 * the view at that minsc. */
struct Comp { int32_t a, b, ub, i0, dmax; };

// The component bitset scanners, plain C++ shared with the x86 port (rescue_prune_x86.h) and
// band planning (rescue_band.cpp).
// First index >= from with bit set (inv=0) / clear (inv=~0) in the bitset w, or n if none.
static inline int bitset_next(const uint64_t *w, int from, int n, uint64_t inv)
{
    if (from >= n) return n;
    int k = from >> 6;
    uint64_t x = (w[k] ^ inv) & (~0ull << (from & 63));
    const int nw = (n + 63) >> 6;
    while (!x) { if (++k >= nw) return n; x = w[k] ^ inv; }
    const int r = (k << 6) + __builtin_ctzll(x);
    return r < n ? r : n;
}

// Highest set bit in [a, b) of bitset w, or -1.
static inline int bitset_last(const uint64_t *w, int a, int b)
{
    if (b <= a) return -1;
    int k = (b - 1) >> 6;
    uint64_t x = w[k] & (~0ull >> (63 - ((b - 1) & 63)));
    for (;;) {
        if (x) { const int r = (k << 6) + 63 - __builtin_clzll(x); return r >= a ? r : -1; }
        if (--k < (a >> 6)) return -1;
        x = w[k];
    }
}

/* The SIMD filters' scratch: lean_neon's (NeonScratch, below) and its x86 port's
 * (rescue_prune_x86::X86Scratch), one layout so rescue_prune.h reads either view the same way.
 * kNeonStaging sizes MH, the per-step bitset staging only the NEON backward scan uses. */
template <bool kNeonStaging>
struct FilterScratch {
    static const int CAP = 4096 + 64;
    alignas(16) uint8_t rbuf[CAP + 64];   // 4 zero bytes, ref, zero padding
    alignas(16) uint8_t qbuf[CAP + 64];   // 4 zero bytes, query, zero padding
    alignas(16) uint16_t qcode[CAP];
    alignas(16) uint16_t RA[CAP], RB[CAP];                  // multi-occurrence layers: rows
    alignas(16) int16_t JA[CAP], JB[CAP];                   // ... and query positions (Rel: codes, then entry ids)
    alignas(16) uint16_t B[CAP], BD[CAP], BR[CAP];          // runs: list index, diagonal, row
    alignas(16) uint32_t tab[1024];       // per code: (off - j_last) | MULTI, occurrences << 16
    alignas(16) uint8_t pres[128];        // bitmap of the 5-mer codes present in the query
    alignas(16) int16_t nxt[CAP];
    alignas(16) uint16_t PR[CAP], PC[CAP];  // hit rows and their codes (5-mer; K-mer once K > 5 filters them)
    alignas(16) uint16_t cnt[CAP + 8];
    alignas(16) int16_t minrow[CAP];
    // P (after 8 zeros: P before each segment's first diagonal), PM: segment-transposed (step 6)
    alignas(16) int16_t P[8 + CAP], PM[CAP];
    // bnd is readable VIEW_PAD entries past any nd the filter accepts (nd + 32 <= CAP): the NEON
    // band planner reads it in whole 64-diagonal words (static_assert in rescue_band.cpp); the x86
    // one reads it one entry at a time, within [0, nd).
    static const int VIEW_PAD = 64;
    alignas(16) int16_t bnd[CAP + VIEW_PAD];
    alignas(16) uint64_t mw[CAP / 64 + 3], hw[CAP / 64 + 3];  // bitsets
    // NEON: per backward step, mw bytes (lane = segment) then hw bytes
    alignas(16) uint8_t MH[kNeonStaging ? (CAP / 64 + 8) * 16 : 16];
    // x86 512-bit layer 1 (XW_STAGE512): the hit rows' table entries, looked up row by row
    alignas(64) uint32_t XE[kNeonStaging ? 16 : CAP + 64];
    alignas(16) uint8_t shuf[256][16];   // left-pack shuffles for 8 x u16 lanes
    /* Step 7's components, in diagonal order: the first min(ncomp, COMP_CAP) are stored; ncomp
     * counts all of them. Valid after a B2 return, with the rest of the view. */
    static const int COMP_CAP = 128;
    Comp comps[COMP_CAP];
    int ncomp = 0;
    uint8_t pc[256];
    // Rel: entries (j | next << 16), each code's latest entry (hd) and second-latest (sec)
    static const int ECAP = REL_ECAP;
    alignas(16) uint32_t ENT[ECAP];
    int16_t hd[1024], sec[1024];
    /* K > 5 (Wt::K, up to KMAXN; exact matching or the relation): the K-mer table (tab's layout)
     * and presence bitmap over 4^K codes, allocated on first use and reset through the codes the
     * previous K-mer query set (touchk: one per distinct K-mer, so at most len2 < CAP on exact
     * matching and at most ECAP under the relation). pres then holds every 5-mer of the query (under
     * the relation, every 5-mer one relates to): a window row whose 5-mer is absent from it cannot
     * end a K-mer hit, so step 3's vector test stays as the prefilter. */
    static const int KMAXN = 8;
    // K-mer codes live in 16 bits: PC, touchk, and the x86 port's epi16 code lanes.
    static_assert(2 * KMAXN <= 16, "a K-mer code must fit 16 bits");
    std::vector<uint32_t> tabk;
    std::vector<uint8_t> presk;
    /* K > 5 under the relation (Rel): each K-mer code's latest and second-latest entry, as hd / sec
     * at K = 5, over 4^KMAXN codes (allocated by the first relation query at K > 5, -1 when
     * untouched). A relation query touches one code per entry, so touchk holds up to ECAP codes. */
    std::vector<int16_t> hdk, seck;
    uint16_t touchk[CAP > REL_ECAP ? CAP : REL_ECAP];
    int ntouchk = 0;
    int qk_c = 5;         // K of the cached query tables
    int qrel_c = -1;      // relx of the cached query tables
    bool q_over = false;  // ... which exceeded ECAP (Rel)
    // Query cache: the query table (qbuf/qcode/tab/pres/nxt) depends only on the oriented mate,
    // which is the same for every anchor rescued with that mate and strand. Rebuilt only when the
    // query bytes differ from the last call's.
    uint8_t qcache[CAP];
    int qlen_c = -1;
    bool q_has_n = false;
    /* Keys of the last window and query the filter saw (whash: the window's first 32 and last 16
     * bytes and its length; qhash: every query byte, computed with the query table). A caller
     * looking for an earlier job with the same inputs compares keys first and bytes after. */
    uint64_t whash = 0, qhash = 0;
    /* Result of the last filter call (memo_ok: a SIMD decision, not FALLBACK; see lean_memo). A
     * call repeating that job exactly -- same window bytes (still in rbuf), query bytes (qcache),
     * lengths, gate, threshold, weights and relation -- returns it again; the per-diagonal arrays
     * behind a B2 (cnt, minrow, bnd, mw, hw, comps) were not touched in between, since only the
     * filter writes them. */
    bool memo_ok = false;
    int memo_len1 = -1, memo_mh = 0, memo_minsc = 0, memo_hb = -1, memo_he = -1, memo_relx = -1;
    Wt memo_wt;
    Kind memo_kind = FULL;
    uint64_t memo_hits = 0;   // calls answered from the memo (BWA3_RESCUE_PRUNE_STATS, tests)
    FilterScratch()
    {
        for (int m = 0; m < 256; m++) {
            int n = 0;
            for (int k = 0; k < 8; k++)
                if (m >> k & 1) { shuf[m][2 * n] = (uint8_t)(2 * k); shuf[m][2 * n + 1] = (uint8_t)(2 * k + 1); n++; }
            for (int k = n; k < 8; k++) shuf[m][2 * k] = shuf[m][2 * k + 1] = 0xFF;
            pc[m] = (uint8_t)n;
        }
        memset(rbuf, 0, sizeof rbuf);
        memset(qbuf, 0, sizeof qbuf);
        memset(cnt, 0, sizeof cnt);
        memset(minrow, 0, sizeof minrow);
        memset(P, 0, sizeof P);
        memset(MH, 0, sizeof MH);
    }
};
typedef FilterScratch<true> NeonScratch;

// Exact repeats of the previous job (a mate rescued twice in a row against the same window) return
// the previous result without recomputing it: the result is a function of the window bytes, the
// query bytes, the lengths, max_hits, minsc, the weights (K among them) and the relation (relx)
// only. core is the filter proper (lean_neon_core, or the x86 port's lean_x86_core), which writes
// the per-diagonal arrays.
template <class S, class Core>
static inline Kind lean_memo(const Job &jb, S &s, int &hb, int &he, int max_hits, int minsc, const Wt &wt,
                             int relx, Core core)
{
    if (s.memo_ok && jb.len1 == s.memo_len1 && jb.len2 == s.qlen_c && max_hits == s.memo_mh &&
        minsc == s.memo_minsc && wt == s.memo_wt && relx == s.memo_relx &&
        memcmp(jb.ref, s.rbuf + 4, (size_t)jb.len1) == 0 && memcmp(jb.qry, s.qcache, (size_t)jb.len2) == 0) {
        hb = s.memo_hb; he = s.memo_he;
        s.memo_hits++;
        return s.memo_kind;
    }
    const Kind k = core(jb, s, hb, he, max_hits, minsc, wt, relx);
    s.memo_ok = k != FALLBACK;
    s.memo_len1 = jb.len1; s.memo_mh = max_hits; s.memo_minsc = minsc; s.memo_wt = wt; s.memo_relx = relx;
    s.memo_hb = hb; s.memo_he = he; s.memo_kind = k;
    return k;
}

// Keys of a job's inputs for the rescue repeat lookup (FilterScratch whash / qhash), shared by the
// NEON filter and the x86 port so both key identically. window_key reads the zero-padded window
// copy: bytes 0-31 (zero past len1) and the last 16; query_key reads every byte of the zero-padded
// query copy, 8 at a time. A key only selects a candidate: the caller compares the bytes after.
static inline uint64_t filter_window_key(const uint8_t *rb, int len1)
{
    uint64_t w[6];
    memcpy(w, rb, 32);
    memcpy(w + 4, rb + (len1 > 16 ? len1 - 16 : 0), 16);
    uint64_t h = ((uint64_t)len1 ^ 0x9E3779B97F4A7C15ULL) * 0xBF58476D1CE4E5B9ULL;
    for (int k = 0; k < 6; k += 2) {
        h = (h ^ w[k]) * 0x94D049BB133111EBULL;
        h = (h ^ w[k + 1]) * 0xBF58476D1CE4E5B9ULL;
    }
    return h ^ (h >> 31);
}
static inline uint64_t filter_query_key(const uint8_t *qb, int len2)
{
    uint64_t h = ((uint64_t)len2 ^ 0xD6E8FEB86659FD93ULL) * 0xBF58476D1CE4E5B9ULL;
    for (int j = 0; j < len2; j += 8) {
        uint64_t w;
        memcpy(&w, qb + j, 8);
        h = (h ^ w) * 0x94D049BB133111EBULL;
    }
    return h ^ (h >> 29);
}

// Rel: the high bits of the relx positions of the n-mer ending at qb[jj] (position jj - t at bits
// 2t), whose subsets (enumerated (sm - 1) & M) give the reference codes that n-mer relates to.
static inline int filter_rel_mask(const uint8_t *qb, int jj, int n, int relx)
{
    int M = 0;
    for (int t = 0; t < n; t++)
        if (qb[jj - t] == relx) M |= 2 << (2 * t);
    return M;
}

// Rel (--meth relation; see the design notes above lean_neon_core): the query-table entries of step 2,
// shared by the NEON filter and the x86 port. For each query 5-mer (codes in s.qcode, bases in qb =
// the zero-padded query copy + 4), one entry per reference code it relates to -- its code with any
// subset of its relx positions flipped by ^ 2 -- chained j-descending per code through ENT (j | next
// entry << 16), with hd / sec each code's latest / second-latest entry and tab / pres per related code
// as for exact matching, so the gate and the hit count stay exact. Sets s.q_over past S::ECAP.
template <class S>
static inline void filter_rel_table(S &s, const uint8_t *qb, int len2, int off, int relx)
{
    memset(s.hd, 0xFF, sizeof s.hd);
    int ne = 0;
    for (int jj = 4; jj < len2 && !s.q_over; jj++) {
        const int c = s.qcode[jj], M = filter_rel_mask(qb, jj, 5, relx);
        for (int sm = M;; sm = (sm - 1) & M) {
            if (ne == S::ECAP) { s.q_over = true; break; }
            const int rc = c ^ sm;
            const uint32_t old = s.tab[rc], occ = (old >> 16) + 1;
            s.ENT[ne] = (uint32_t)jj | (uint32_t)(uint16_t)s.hd[rc] << 16;
            s.sec[rc] = s.hd[rc];
            s.hd[rc] = (int16_t)ne++;
            s.tab[rc] = occ << 16 | (uint32_t)(off - jj) | (occ == 1 ? 0 : 0x2000);
            s.pres[rc >> 3] |= (uint8_t)(1u << (rc & 7));
            if (!sm) break;
        }
    }
}

// The K-mer tables of either kind (filter_kmer_table, filter_rel_kmer_table), allocated on first use
// and reset through the codes the previous K-mer query touched, whichever kind built it.
template <class S>
static inline void filter_kmer_reset(S &s)
{
    if (s.tabk.empty()) {
        const size_t ncode = (size_t)1 << (2 * S::KMAXN);
        s.tabk.assign(ncode, 0);
        s.presk.assign(ncode / 8, 0);
    }
    /* hdk exists once a relation query has run (filter_rel_kmer_table allocates it); the previous
     * query's codes are reset in it either way, since an exact query may follow a relation one. */
    const bool rel_tables = !s.hdk.empty();
    for (int t = 0; t < s.ntouchk; t++) {
        const int c = s.touchk[t];
        s.tabk[c] = 0; s.presk[c >> 3] = 0;
        if (rel_tables) s.hdk[c] = -1;
    }
    s.ntouchk = 0;
}

// K > 5 (exact matching; Wt::K): step 2's query table over K-mers, shared by the NEON filter and the
// x86 port. For every query position jj >= KK - 1, the K-mer ending there goes into tabk and nxt as a
// 5-mer goes into tab and nxt at K = 5 (tabk[code] = (off - j_last) | MULTI | occurrences << 16) and
// into the presence bitmap presk. Every 5-mer of the query (s.qcode[jj], jj >= 4, computed by the
// caller) goes into pres, which step 3 reads as the prefilter: a K-mer hit's last 5-mer and each
// 5-mer inside it (ending 1 to KK - 5 rows earlier) must all be there, so the 5-mers before the
// query's first K-mer end count too. qb is the zero-padded query copy + 4. The tables are reset
// through the codes the previous K-mer query touched, not cleared in full.
template <int KK, class S>
static inline void filter_kmer_table(S &s, const uint8_t *qb, int len2, int off)
{
    // (also instantiated at KK = 5 by the filters' untaken K > 5 branches; called only for K > 5)
    static_assert(KK >= 5 && KK <= S::KMAXN, "the K-mer table spans at most 4^KMAXN codes");
    filter_kmer_reset(s);
    memset(s.pres, 0, sizeof s.pres);
    const int kmask = (1 << (2 * KK)) - 1;
    int ck = 0;
    for (int jj = 0; jj < len2; jj++) {
        ck = ((ck << 2) | qb[jj]) & kmask;
        if (jj >= 4) {
            const int c5 = s.qcode[jj];
            s.pres[c5 >> 3] |= (uint8_t)(1u << (c5 & 7));
        }
        if (jj < KK - 1) continue;
        const uint32_t old = s.tabk[ck], occ = (old >> 16) + 1;
        if (occ == 1) s.touchk[s.ntouchk++] = (uint16_t)ck;
        s.nxt[jj] = occ == 1 ? (int16_t)-1 : (int16_t)(off - (old & 0x1FFF));
        s.tabk[ck] = occ << 16 | (uint32_t)(off - jj) | (occ == 1 ? 0 : 0x2000);
        s.presk[ck >> 3] |= (uint8_t)(1u << (ck & 7));
    }
}

// Rel at K > 5 (--meth relation, Wt::K > 5): step 2's query table over K-mers under the relation,
// shared by the NEON filter and the x86 port. As filter_rel_table with K-mers for 5-mers: one entry
// per reference K-mer code a query K-mer relates to (its code with any subset of its relx positions
// flipped by ^ 2), chained j-descending through ENT, with hdk / seck each code's latest /
// second-latest entry and tabk / presk per related code, so the gate and the hit count stay exact
// counts of related (row, query position) pairs. pres gets every 5-mer code a query 5-mer relates
// to, for step 3's chained prefilter: each 5-mer inside a related K-mer relates to the query 5-mer
// at the same offset. Sets s.q_over past S::ECAP entries, as filter_rel_table does, so the entry
// count matches the scalar filter's (rescue_prune_window_scalar) and so does the FULL it implies.
template <int KK, class S>
static inline void filter_rel_kmer_table(S &s, const uint8_t *qb, int len2, int off, int relx)
{
    static_assert(KK >= 5 && KK <= S::KMAXN, "the K-mer table spans at most 4^KMAXN codes");
    filter_kmer_reset(s);
    if (s.hdk.empty()) {   // the relation's chains, only once a relation query runs at K > 5
        s.hdk.assign((size_t)1 << (2 * S::KMAXN), -1);
        s.seck.assign((size_t)1 << (2 * S::KMAXN), -1);
    }
    memset(s.pres, 0, sizeof s.pres);
    const int kmask = (1 << (2 * KK)) - 1;
    int ck = 0, ne = 0;
    for (int jj = 0; jj < len2; jj++) {
        ck = ((ck << 2) | qb[jj]) & kmask;
        if (jj >= 4) {
            const int c5 = s.qcode[jj], M5 = filter_rel_mask(qb, jj, 5, relx);
            for (int sm = M5;; sm = (sm - 1) & M5) {
                const int rc = c5 ^ sm;
                s.pres[rc >> 3] |= (uint8_t)(1u << (rc & 7));
                if (!sm) break;
            }
        }
        if (jj < KK - 1) continue;
        const int M = filter_rel_mask(qb, jj, KK, relx);
        for (int sm = M;; sm = (sm - 1) & M) {
            if (ne == S::ECAP) { s.q_over = true; return; }
            const int rc = ck ^ sm;
            const uint32_t old = s.tabk[rc], occ = (old >> 16) + 1;
            if (occ == 1) s.touchk[s.ntouchk++] = (uint16_t)rc;
            s.ENT[ne] = (uint32_t)jj | (uint32_t)(uint16_t)s.hdk[rc] << 16;
            s.seck[rc] = s.hdk[rc];
            s.hdk[rc] = (int16_t)ne++;
            s.tabk[rc] = occ << 16 | (uint32_t)(off - jj) | (occ == 1 ? 0 : 0x2000);
            s.presk[rc >> 3] |= (uint8_t)(1u << (rc & 7));
            if (!sm) break;
        }
    }
}

// Rel: the query positions (jv) and next entry ids (nv) of the four entry ids at j, as four u16
// lanes each. Entry ids are < REL_ECAP; lanes past a layer's end hold stale values, so the index is
// masked to stay in ENT[].
static inline void filter_ent4(const uint32_t *ent, const int16_t *j, uint64_t &jv, uint64_t &nv)
{
    uint64_t x;
    memcpy(&x, j, 8);
    const uint64_t m = REL_ECAP - 1;
    const uint32_t e0 = ent[x & m], e1 = ent[(x >> 16) & m], e2 = ent[(x >> 32) & m], e3 = ent[(x >> 48) & m];
    jv = (uint64_t)(e0 & 0xFFFF) | (uint64_t)(e1 & 0xFFFF) << 16 | (uint64_t)(e2 & 0xFFFF) << 32
         | (uint64_t)(e3 & 0xFFFF) << 48;
    nv = (uint64_t)(e0 >> 16) | (uint64_t)(e1 >> 16) << 16 | (uint64_t)(e2 >> 16) << 32 | (uint64_t)(e3 >> 16) << 48;
}

/* A sampled 5-mer hit count, taken before the filter runs (probe_over: NEON below, SSE in
 * rescue_prune_x86.h; rescue_prune_window: --meth converted copies at K = 5, where the three-letter
 * copies are dense in hits and most of the filter's time goes to jobs it then leaves at the full
 * window).
 *
 * The filter's hit gate counts nh = the sum, over the window rows r >= 4, of how often row r's 5-mer
 * occurs in the mate, and returns FULL when nh > max_hits. The probe sums the same occurrences over
 * PROBE_ROWS consecutive rows in every PROBE_SEG rows (a quarter of the window), scales the sum to
 * the whole window and answers whether that estimate exceeds thr. It stops as soon as the running
 * estimate is twice thr (from the second sampled block on), so a window far over the gate costs two
 * blocks. An N in the mate or in a sampled row answers true: the filter returns FULL for either. So
 * does a job too large to be under thr at any usual hit density (PROBE_CELLS), before any sampling.
 *
 * The answer only decides whether the filter runs. A job it turns away keeps its full window, which
 * is the decision the filter itself takes for any job over the hit gate and is exact for every job,
 * so the probe changes which exact path a job takes and never what the job outputs. It reads the
 * unconverted window and mate and converts each base it uses (conv_from -> conv_to) as the caller's
 * copies do. A true answer leaves the mate's key in ps.qhash, for the caller's repeat lookup
 * (rescue_prune_window). Its tables are its own (ProbeScratch), so it touches nothing the filter,
 * its query cache or its repeat memo read. Out of line: the caller is inlined into the per-job
 * rescue step, which every run without --meth shares. */
enum { PROBE_SEG = 64, PROBE_ROWS = 16, PROBE_OFF = 24 };
/* The size gate in front of the sample: a job with more than PROBE_CELLS cells (window rows with a
 * 5-mer times mate 5-mers) per hit of thr answers true unsampled. Three-letter copies hit about once
 * in 80 to 105 cells at the median (EM-seq, simulated 150 bp and real 68 bp mates), and under once
 * in 240 in about 6 % of real windows and 1 % of simulated ones, so a job this large is over thr
 * unless its window is among those; at the default threshold for EM-seq's unbanded windows (x86:
 * 320 hits, 80 % of the 400-hit gate) that is 76,800 cells, a 150 bp mate against 530 rows (aarch64:
 * 480 hits at 120 %, 115,200 cells, about 790 rows). Such a job then costs its mate compare and key,
 * not a sample. */
static const long PROBE_CELLS = 240;
struct ProbeScratch {
    uint16_t occ[1024];                 // occurrences of each 5-mer code in the cached mate's converted copy
    uint8_t q[1024 + 8];                // the cached mate as given (rescue_prune_scratch::QCAP), zero-padded
    int qlen = -1;
    int occ_conv = -1;                  // the conversion occ was built for (from * 4 + to); -1: not built
    bool q_has_n = false;
    uint64_t qhash = 0;                 // filter_query_key of the cached mate
};

#if defined(__aarch64__)

// Left-pack store: the u16 lanes of v selected by the shuffle sh (a row of NeonScratch::shuf),
// moved to the front and stored at out (all 8 lanes are written; the caller advances by pc[]).
static inline void neon_pack_store(uint16_t *out, uint16x8_t v, uint8x16_t sh)
{
    vst1q_u16(out, vreinterpretq_u16_u8(vqtbl1q_u8(vreinterpretq_u8_u16(v), sh)));
}

// 5-mer codes of rows b..b+15, where buf[k + 4] is sequence position k (buf = padded + b).
static inline void neon_codes16(const uint8_t *buf, uint16_t *out)
{
    const uint8x16_t a0 = vld1q_u8(buf), a1 = vld1q_u8(buf + 1), a2 = vld1q_u8(buf + 2),
                     a3 = vld1q_u8(buf + 3), a4 = vld1q_u8(buf + 4);
    uint8x16_t lo = vorrq_u8(vshlq_n_u8(a1, 6), vshlq_n_u8(a2, 4));
    lo = vorrq_u8(lo, vorrq_u8(vshlq_n_u8(a3, 2), a4));
    vst1q_u8((uint8_t *)out, vzip1q_u8(lo, a0));
    vst1q_u8((uint8_t *)out + 16, vzip2q_u8(lo, a0));
}

/* The sampled hit count (PROBE_SEG above): rescue_prune_x86::probe_over's answer on every input,
 * with TBL for its PSHUFB. */
static __attribute__((noinline)) bool probe_over(const uint8_t *ref, int len1, const uint8_t *q, int len2,
                                                 int conv_from, int conv_to, long thr, ProbeScratch &ps)
{
    const int nrows = len1 - 4, nseg = nrows / PROBE_SEG;   // rows with a 5-mer; whole segments
    if (len2 < 5 || len2 > (int)sizeof ps.q - 8 || nseg < 2) return false;
    if (len2 != ps.qlen || memcmp(q, ps.q, (size_t)len2) != 0) {   // a new mate: its copy and key
        uint8_t orv = 0;
        for (int j = 0; j < len2; j++) orv |= q[j];
        memcpy(ps.q, q, (size_t)len2);
        memset(ps.q + len2, 0, 8);   // filter_query_key reads whole 8-byte words
        ps.qlen = len2;
        ps.q_has_n = (orv & 0xFC) != 0;
        ps.occ_conv = -1;
        ps.qhash = filter_query_key(ps.q, len2);
    }
    if (ps.q_has_n) return true;   // an N in the mate: the filter's FULL
    if ((long)nrows * (len2 - 4) > PROBE_CELLS * thr) return true;   // too large to be under thr
    if (ps.occ_conv != conv_from * 4 + conv_to) {   // the mate's 5-mer occurrences, converted
        uint8_t cv[4] = {0, 1, 2, 3};
        cv[conv_from & 3] = (uint8_t)conv_to;
        memset(ps.occ, 0, sizeof ps.occ);
        int c = (cv[ps.q[0]] << 6) | (cv[ps.q[1]] << 4) | (cv[ps.q[2]] << 2) | cv[ps.q[3]];
        for (int j = 4; j < len2; j++) {
            c = ((c << 2) | cv[ps.q[j]]) & 1023;
            ps.occ[c]++;
        }
        ps.occ_conv = conv_from * 4 + conv_to;
    }
    // base -> converted base, through TBL (a base is 0..3; an N, 4 and up, is caught below)
    uint8_t lutb[16] = {0, 1, 2, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    lutb[conv_from & 3] = (uint8_t)conv_to;
    const uint8x16_t lut = vld1q_u8(lutb), kFC = vdupq_n_u8(0xFC);
    const uint16_t *__restrict occ = ps.occ;
    long cnt = 0;
    for (int k = 0; k < nseg; k++) {
        // rows r0 .. r0 + 15; row r's 5-mer is window bases r - 4 .. r, so the loads stay inside
        // [r0 - 4, r0 + 15], within the window (r0 >= 4 and r0 + 15 < len1)
        const uint8_t *p = ref + 4 + k * PROBE_SEG + PROBE_OFF - 4;
        const uint8x16_t r0 = vld1q_u8(p), r4 = vld1q_u8(p + 4);
        if (vmaxvq_u8(vandq_u8(vorrq_u8(r0, r4), kFC))) return true;   // an N: the filter's FULL
        const uint8x16_t a0 = vqtbl1q_u8(lut, r0), a1 = vqtbl1q_u8(lut, vld1q_u8(p + 1)),
                         a2 = vqtbl1q_u8(lut, vld1q_u8(p + 2)), a3 = vqtbl1q_u8(lut, vld1q_u8(p + 3)),
                         a4 = vqtbl1q_u8(lut, r4);
        const uint8x16_t lo = vorrq_u8(vorrq_u8(vshlq_n_u8(a1, 6), vshlq_n_u8(a2, 4)),
                                       vorrq_u8(vshlq_n_u8(a3, 2), a4));
        uint16_t c16[16];   // 16 codes, each < 1024
        vst1q_u8((uint8_t *)c16, vzip1q_u8(lo, a0));
        vst1q_u8((uint8_t *)c16 + 16, vzip2q_u8(lo, a0));
        long s = 0;
        for (int i = 0; i < 16; i++) s += occ[c16[i]];
        cnt += s;
        // estimate = cnt * nrows / (PROBE_ROWS * (k + 1)); twice thr ends the scan
        if (k >= 1 && cnt * nrows > 2 * thr * PROBE_ROWS * (k + 1)) return true;
    }
    return cnt * nrows > thr * PROBE_ROWS * nseg;
}

// max_hits: return FULL when the window and query share more K-mer hits than this (the gate;
// same count as summing per-code query occurrences over the window rows), decided before the
// repeated-code layers and the Kadane scans.
// Gen: general weights (wt: a, c, base, tail); !Gen is the default scoring's code. Rel: the --meth
// relation of relx (see the design notes above); !Rel is the exact-match code. KK: the K-mer length,
// 5 or 6..KMAXN (general weights; exact matching or the relation; the design notes above).
template <bool Gen, bool Rel, int KK = 5>
static inline Kind lean_neon_core(const Job &jb, NeonScratch &s, int &hb, int &he, int max_hits, int minsc,
                                  const Wt &wt, int relx)
{
    static_assert(KK == 5 || (Gen && KK <= NeonScratch::KMAXN), "K > 5: general weights");
    const uint8_t *ref = jb.ref, *q = jb.qry;
    const int len1 = jb.len1, len2 = jb.len2;
    hb = he = -1;
    // ---- 1. N check (+ copy ref and query into zero-padded buffers) ----
    if (__builtin_expect(len1 + 64 > NeonScratch::CAP || len2 + 64 > NeonScratch::CAP, 0))
        return FALLBACK;
    uint8x16_t ov = vdupq_n_u8(0);
    uint8_t orv = 0;
    {
        uint8_t *rb = s.rbuf + 4;
        int i = 0;
        for (; i + 16 <= len1; i += 16) { const uint8x16_t x = vld1q_u8(ref + i); ov = vorrq_u8(ov, x); vst1q_u8(rb + i, x); }
        for (; i < len1; i++) { orv |= ref[i]; rb[i] = ref[i]; }
        vst1q_u8(rb + len1, vdupq_n_u8(0)); vst1q_u8(rb + len1 + 16, vdupq_n_u8(0));
        s.whash = filter_window_key(rb, len1);  // the bytes just written
    }
    const int quanta = kswv_query_quantum8(len2), off = quanta, nd = len1 + quanta + 1;
    // ---- 2. query table (cached per oriented query): copy + N flag, tab[code] = (off - j_last)
    //      | MULTI | occurrences << 16, pres[] = codes present, nxt[] = earlier occurrences ----
    if (len2 != s.qlen_c || (Rel ? relx : -1) != s.qrel_c || KK != s.qk_c
        || memcmp(q, s.qcache, (size_t)len2) != 0) {
        uint8_t *qb = s.qbuf + 4;
        uint8x16_t qv = vdupq_n_u8(0);
        uint8_t qor = 0;
        int j = 0;
        for (; j + 16 <= len2; j += 16) { const uint8x16_t x = vld1q_u8(q + j); qv = vorrq_u8(qv, x); vst1q_u8(qb + j, x); }
        for (; j < len2; j++) { qor |= q[j]; qb[j] = q[j]; }
        vst1q_u8(qb + len2, vdupq_n_u8(0)); vst1q_u8(qb + len2 + 16, vdupq_n_u8(0));
        s.q_has_n = ((qor | vmaxvq_u8(qv)) & 0xFC) != 0;
        memcpy(s.qcache, q, (size_t)len2);
        s.qlen_c = len2;
        s.qhash = filter_query_key(qb, len2);
        s.qrel_c = Rel ? relx : -1;
        s.qk_c = KK;
        s.q_over = false;
        if (KK > 5) {
            if (!s.q_has_n && len2 >= KK) {
                for (int b = 0; b < len2; b += 16) neon_codes16(s.qbuf + b, s.qcode + b);
                if (Rel) filter_rel_kmer_table<KK>(s, qb, len2, off, relx);
                else filter_kmer_table<KK>(s, qb, len2, off);
            }
        } else if (!s.q_has_n && len2 >= 5) {
            memset(s.tab, 0, sizeof s.tab);
            memset(s.pres, 0, sizeof s.pres);
            for (int b = 0; b < len2; b += 16) neon_codes16(s.qbuf + b, s.qcode + b);
            if (!Rel) {
                for (int jj = 4; jj < len2; jj++) {
                    const int c = s.qcode[jj];
                    const uint32_t old = s.tab[c], occ = (old >> 16) + 1;
                    s.nxt[jj] = occ == 1 ? (int16_t)-1 : (int16_t)(off - (old & 0x1FFF));
                    s.tab[c] = occ << 16 | (uint32_t)(off - jj) | (occ == 1 ? 0 : 0x2000);
                    s.pres[c >> 3] |= (uint8_t)(1u << (c & 7));
                }
            } else {
                filter_rel_table(s, qb, len2, off, relx);
            }
        }
    }
    orv |= vmaxvq_u8(ov);
    if ((orv & 0xFC) || s.q_has_n) return FULL;
    if (Rel && s.q_over) return FULL;
    if (KK > 5 && (len1 < KK || len2 < KK)) return FULL;   // as the scalar filter
    if (len1 < 5 || len2 < 5) return B1;
    if (__builtin_expect(nd + 32 > NeonScratch::CAP, 0)) return FALLBACK;

    static const uint16_t wl[8] = {1, 2, 4, 8, 16, 32, 64, 128};
    static const uint16_t wh[8] = {256, 512, 1024, 2048, 4096, 8192, 16384, 32768};
    static const uint16_t io[8] = {0, 1, 2, 3, 4, 5, 6, 7};
    const uint16x8_t WL = vld1q_u16(wl), WH = vld1q_u16(wh), IO = vld1q_u16(io), k8 = vdupq_n_u16(8);

    // ---- 3. rows whose 5-mer occurs in the query (hit rows): 16 rows at a time, 5-mer codes and a
    //      presence-bitmap lookup (two 64-byte TBLs) in NEON; left-pack the hit rows and their codes.
    //      K = 5 gathers the hit bits of four such blocks in one word.
    //      Only hit rows (~1/3 of a window) reach the scalar table loads below. ----
    int np;
    {
        const uint8x16x4_t plo = vld1q_u8_x4(s.pres), phi = vld1q_u8_x4(s.pres + 64);
        static const uint8_t p2[16] = {1, 2, 4, 8, 16, 32, 64, 128, 0, 0, 0, 0, 0, 0, 0, 0};
        static const uint8_t bw[16] = {1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128};
        const uint8x16_t P2 = vld1q_u8(p2), BW = vld1q_u8(bw), k64 = vdupq_n_u8(64), k7 = vdupq_n_u8(7);
        uint16_t *rp = s.PR, *cp = s.PC;
        /* K > 5: the raw presence bits of the previous block (rows b - 16 .. b - 1), for the chained
         * prefilter; zero before block 0, whose rows below KK - 1 are dropped anyway. */
        unsigned ph = 0;
        // the row numbers of the next block's two halves, carried (blocks run b = 0, 16, 32, ...;
        // b + 15 < 65536, so they equal IO + b and IO + b + 8)
        uint16x8_t posA = IO, posB = vaddq_u16(IO, k8);
        const uint16x8_t k16 = vdupq_n_u16(16);
        // the code bytes of rows b..b+15 (lo, a0), and per row its bit of BW if its 5-mer is present
        auto lookup = [&](int b, uint8x16_t &lo, uint8x16_t &a0) {
            const uint8_t *buf = s.rbuf + b;
            const uint8x16_t a1 = vld1q_u8(buf + 1), a2 = vld1q_u8(buf + 2),
                             a3 = vld1q_u8(buf + 3), a4 = vld1q_u8(buf + 4);
            a0 = vld1q_u8(buf);
            // code & 255 = a1 a2 a3 a4 (2 bits each; bases are 0..3, so shift-insert is exact);
            // code >> 8 = a0
            lo = vsliq_n_u8(vsliq_n_u8(vsliq_n_u8(a4, a3, 2), a2, 4), a1, 6);
            const uint8x16_t idx = vsraq_n_u8(vshlq_n_u8(a0, 5), lo, 3);             // code >> 3
            // idx < 64 -> plo; idx >= 64 -> phi (idx - 64 wraps to >= 192 below 64: TBX keeps plo's)
            const uint8x16_t byte = vqtbx4q_u8(vqtbl4q_u8(plo, idx), phi, vsubq_u8(idx, k64));
            const uint8x16_t hit = vtstq_u8(byte, vqtbl1q_u8(P2, vandq_u8(lo, k7)));
            return vandq_u8(hit, BW);
        };
        // left-pack the next block's hit rows: ml, mh = the bits of its low and high 8 rows
        auto pack = [&](uint8x16_t lo, uint8x16_t a0, unsigned ml, unsigned mh) {
            const uint16x8_t c0 = vreinterpretq_u16_u8(vzip1q_u8(lo, a0));
            const uint16x8_t c1 = vreinterpretq_u16_u8(vzip2q_u8(lo, a0));
            const uint16x8_t pos = posA, pos8 = posB;
            posA = vaddq_u16(posA, k16); posB = vaddq_u16(posB, k16);
            const uint8x16_t shl = vld1q_u8(s.shuf[ml]), shh = vld1q_u8(s.shuf[mh]);
            neon_pack_store(rp, pos, shl);
            neon_pack_store(cp, c0, shl);
            rp += s.pc[ml]; cp += s.pc[ml];
            neon_pack_store(rp, pos8, shh);
            neon_pack_store(cp, c1, shh);
            rp += s.pc[mh]; cp += s.pc[mh];
        };
        // rows b..b+15, of which those with bit set in keep are inside the window
        auto block = [&](int b, unsigned keep) {
            uint8x16_t lo, a0, m = lookup(b, lo, a0);
            m = vpaddq_u8(m, m); m = vpaddq_u8(m, m); m = vpaddq_u8(m, m);
            const unsigned hr = vgetq_lane_u16(vreinterpretq_u16_u8(m), 0);
            unsigned m16 = hr & keep;
            if (KK > 5) {   // AND in the bits of rows r - 1 .. r - (KK - 5): bit 16 + i - j of h32 is row b + i - j
                const unsigned h32 = hr << 16 | ph;
                for (int j = 1; j <= KK - 5; j++) m16 &= h32 >> (16 - j);
                ph = hr;
            }
            pack(lo, a0, m16 & 0xFF, m16 >> 8);
        };
        // rows b..b+63, all inside the window (K = 5): one tree gathers the four blocks' bits
        auto block4 = [&](int b) {
            uint8x16_t l0, l1, l2, l3, h0, h1, h2, h3;
            const uint8x16_t m0 = lookup(b, l0, h0), m1 = lookup(b + 16, l1, h1),
                             m2 = lookup(b + 32, l2, h2), m3 = lookup(b + 48, l3, h3);
            uint8x16_t m = vpaddq_u8(vpaddq_u8(m0, m1), vpaddq_u8(m2, m3));
            m = vpaddq_u8(m, m);
            const uint64_t w = vgetq_lane_u64(vreinterpretq_u64_u8(m), 0);   // bit i = row b + i
            pack(l0, h0, w & 0xFF, (w >> 8) & 0xFF);
            pack(l1, h1, (w >> 16) & 0xFF, (w >> 24) & 0xFF);
            pack(l2, h2, (w >> 32) & 0xFF, (w >> 40) & 0xFF);
            pack(l3, h3, (w >> 48) & 0xFF, w >> 56);
        };
        // rows 0..3 have no 5-mer; the last block may extend past the window
        const int nfull = len1 >> 4;
        const unsigned tail = (1u << (len1 & 15)) - 1;
        if (nfull == 0) {
            block(0, 0xFFF0u & tail);
        } else {
            block(0, 0xFFF0u);
            int b = 16;
            if (KK == 5)
                for (; b + 64 <= nfull * 16; b += 64) block4(b);
            for (; b < nfull * 16; b += 16) block(b, 0xFFFFu);
            if (tail) block(nfull * 16, tail);
        }
        np = (int)(rp - s.PR);
    }
    if (KK > 5) {
        /* The prefiltered rows (their 5-mer suffix occurs in the query): keep those that end a K-mer
         * (row >= KK - 1) present in the query, with its K-mer code. rb[r - t] (r >= 4, t <= KK - 1)
         * reaches at most KMAXN - 5 bytes before the window, inside rbuf's 4 leading zero bytes; a
         * row reading them has r < KK - 1 and is dropped. */
        static_assert(NeonScratch::KMAXN - 5 <= 4, "rb[r - t] must stay inside rbuf's 4 leading bytes");
        const uint8_t *rb = s.rbuf + 4, *__restrict pk = s.presk.data();
        int m = 0;
        for (int k = 0; k < np; k++) {
            const int r = s.PR[k];
            int hi = 0;
            for (int t = KK - 1; t >= 5; t--) hi = (hi << 2) | rb[r - t];
            const int code = hi << 10 | s.PC[k];
            s.PR[m] = (uint16_t)r;
            s.PC[m] = (uint16_t)code;
            m += (int)((pk[code >> 3] >> (code & 7)) & 1u) & (int)(r >= KK - 1);
        }
        np = m;
    }
    if (np == 0) return B1;
    /* Early FULL. The gate below counts nh = np + the extra occurrences of the hit rows' codes, and
     * every hit row's code occurs in the query at least once (its presence bit and its table entry
     * are set together), so nh >= np and the count only grows as step 4 walks the rows. Once a
     * count of rows seen plus their extra occurrences passes max_hits, the gate's verdict is FULL
     * whatever the rest of the window holds, and nothing between here and the gate returns anything
     * else: return it now. Here, with every hit row counted once; below, every 64 rows of step 4.
     * (A running test inside step 3's row scan was measured too, on NEON: it slowed the filter by
     * about 10% at the default gate, so the scan runs to the end.) */
    if (np > max_hits) return FULL;
    // ---- 4+5. accumulate hits. The table value of a hit row's code is tab[code] = (off - j_last) |
    //      MULTI, where j_last is the code's latest query occurrence and MULTI (0x2000) marks a code
    //      occurring more than once. Layer 1 = every hit row with its latest occurrence: diagonal
    //      d = row + off - j_last; consecutive rows on one diagonal collapse to runs (a run of L
    //      rows on d = L hits on d). Layer L >= 2 holds each row whose code occurs >= L times, with
    //      its L-th latest occurrence, and again collapses to runs. No per-hit read-modify-write
    //      chains through cnt[] and no per-row branches. ----
    int hits = np;
    const uint16x8_t koff = vdupq_n_u16((uint16_t)off), one16 = vdupq_n_u16(1);
    // Run boundaries of a layer's (row, diagonal) list are left-packed as (list index, diagonal,
    // row) into B / BD / BR; k = 0 is always a boundary and B[nbd] = n closes the last run.
    auto pack_runs = [&](uint16_t *&bp, uint16_t *&dp, uint16_t *&rp, uint16x8_t idx, uint16x8_t d,
                         uint16x8_t r, unsigned m) {
        const uint8x16_t sh = vld1q_u8(s.shuf[m]);
        neon_pack_store(bp, idx, sh);
        neon_pack_store(dp, d, sh);
        neon_pack_store(rp, r, sh);
        bp += s.pc[m]; dp += s.pc[m]; rp += s.pc[m];
    };
    int n;   // rows in the current layer >= 2 (R = s.RA, J = s.JA)
    {
        uint16_t *bp = s.B, *bdp = s.BD, *brp = s.BR, *mp = s.RA, *jp = (uint16_t *)s.JA;
        uint16x8_t pR = vdupq_n_u16(0), pD = vdupq_n_u16(0xFFFF), idx = IO;
        const uint16x8_t vn = vdupq_n_u16((uint16_t)np), k1fff = vdupq_n_u16(0x1FFF), k2000 = vdupq_n_u16(0x2000);
        const uint32_t *__restrict tab = KK > 5 ? s.tabk.data() : s.tab;
        const uint64_t CM = ((uint64_t)1 << (2 * KK)) - 1;   // the table's code mask
        // table entries of four codes (lanes past np hold stale codes: masked below)
        auto look4 = [tab, CM](const uint16_t *c) {
            uint64_t x;
            memcpy(&x, c, 8);
            const uint64_t a = tab[x & CM] | (uint64_t)tab[(x >> 16) & CM] << 32;
            const uint64_t b = tab[(x >> 32) & CM] | (uint64_t)tab[(x >> 48) & CM] << 32;
            return vreinterpretq_u16_u64(vcombine_u64(vcreate_u64(a), vcreate_u64(b)));
        };
        uint32x4_t extra = vdupq_n_u32(0);   // gate: occurrences - 1 summed over the hit rows
        /* One block of 8 hit rows at K0. WHOLE: the block lies wholly below np, so valid is all ones and
         * its ANDs fold away; only the last block can hold lanes at or past np. A macro, not a lambda:
         * WHOLE must be a compile-time constant, and this header is also built as C++11, which has no
         * generic lambdas to pass one through. */
#define RPN_L1(K0, WHOLE)                                                                                   \
        {                                                                                                   \
            const int k0 = (K0);                                                                            \
            const uint16x8_t r = vld1q_u16(s.PR + k0);                                                      \
            const uint16x8_t e0 = look4(s.PC + k0), e1 = look4(s.PC + k0 + 4);                              \
            const uint16x8_t t = vuzp1q_u16(e0, e1), occ = vuzp2q_u16(e0, e1);                              \
            const uint16x8_t tv = vandq_u16(t, k1fff);  /* off - j_last */                                  \
            const uint16x8_t d = vaddq_u16(r, tv);                                                          \
            const uint16x8_t rp = vextq_u16(pR, r, 7), dp = vextq_u16(pD, d, 7);                            \
            pR = r; pD = d;                                                                                 \
            const uint16x8_t valid = WHOLE ? vdupq_n_u16(0xFFFF) : vcltq_u16(idx, vn);                      \
            const uint16x8_t cont = vandq_u16(vceqq_u16(r, vaddq_u16(rp, one16)), vceqq_u16(d, dp));        \
            const uint16x8_t bd = vbicq_u16(valid, cont);                                                   \
            const uint16x8_t mu = vandq_u16(vtstq_u16(t, k2000), valid);                                    \
            extra = vpadalq_u16(extra, vandq_u16(vsubq_u16(occ, one16), valid));                            \
            const unsigned m = vaddvq_u16(vorrq_u16(vandq_u16(bd, WL), vandq_u16(mu, WH)));                 \
            pack_runs(bp, bdp, brp, idx, d, r, m & 0xFF);                                                   \
            const uint8x16_t sh = vld1q_u8(s.shuf[m >> 8]);                                                 \
            neon_pack_store(mp, r, sh);                                                                     \
            neon_pack_store(jp, Rel ? vld1q_u16(s.PC + k0) : vsubq_u16(koff, tv), sh);  /* Rel: the code */ \
            mp += s.pc[m >> 8]; jp += s.pc[m >> 8];                                                         \
            idx = vaddq_u16(idx, k8);                                                                       \
        }
        {
            int kb = 0;
            for (; kb + 16 <= np; kb += 16) {   // two per trip
                RPN_L1(kb, true) RPN_L1(kb + 8, true)
                // early FULL, every 64 rows (see above)
                if ((kb & 63) == 48 && (long)(kb + 16) + vaddvq_u32(extra) > max_hits) return FULL;
            }
            if (kb + 8 <= np) { RPN_L1(kb, true) kb += 8; }
            if (kb < np) RPN_L1(kb, false)
        }
#undef RPN_L1
        n = (int)(mp - s.RA);
        // Gate: the total hit count is known now (each hit row adds its code's occurrences),
        // before anything is accumulated.
        const long nh = (long)np + vaddvq_u32(extra);   // hits over all layers
        if (nh > max_hits) return FULL;
        /* Early B1: an interval of step 6 sums max(a cnt - g, 0) - c over its diagonals (c > 0), so
         * one with a diagonal above g is at most a hits - g - c (hits - 3 at the default weights);
         * with none it is negative, and from() keeps a (K - 1) + g below minsc (rescue_prune.h).
         * When base plus even that misses minsc, B1 is the scalar filter's verdict too (its gate
         * counts the same hits, and its bound is the same sum), so return it here, before the
         * layers and scans. The sum is taken in long, so it holds past the int16 guards below that
         * would otherwise send the job to the scalar filter. Kept to exact matching, where it was
         * measured (under the relation nh counts entries, which is exact as well). */
        if (!Rel && (Gen ? wt.base + (long)wt.a * nh - wt.g - wt.c : 4 + nh) < minsc) return B1;
        // cnt is scanned up to the 8-segment round-up of nd (< nd + 64)
        memset(s.cnt, 0, (((nd + 63) & ~63) + 8) * sizeof(uint16_t));
        // Layer 1 runs, last to first: rows descend, so the last store to minrow[d] is the first
        // touch and needs no read.
        const int nbd = (int)(bp - s.B);
        s.B[nbd] = (uint16_t)np;
        uint16_t *__restrict cnt = s.cnt;
        int16_t *__restrict minrow = s.minrow;
        for (int k = nbd - 1; k >= 0; k--) {
            const int d = s.BD[k];
            cnt[d] = (uint16_t)(cnt[d] + s.B[k + 1] - s.B[k]);
            minrow[d] = (int16_t)(s.BR[k] - (KK - 1));
        }
    }
    // Layers >= 2: diagonals and runs as in layer 1, then minrow by min; the next layer (rows
    // whose occurrence chain continues, J = nxt[J]) is gathered and left-packed in the same pass.
    // Rel: J is an entry id (the code's second-latest entry first), its j and next from ENT.
    {
        uint16_t *R = s.RA, *R2 = s.RB;
        int16_t *J = s.JA, *J2 = s.JB;
        const int16_t *__restrict nxt = s.nxt;
        const uint32_t *__restrict ent = s.ENT;
        if (Rel) {   // J holds the code (a K-mer code may exceed int16: read it as u16)
            const int16_t *__restrict sec = KK > 5 ? s.seck.data() : s.sec;
            for (int k = 0; k < n; k++) J[k] = sec[(uint16_t)J[k]];
        } else {
            for (int k = 0; k < n; k++) J[k] = nxt[J[k]];
        }
        // J < len2 <= 4095; lanes past n hold stale values, so the index is masked to stay in nxt[]
        auto nxt4 = [nxt](const int16_t *j) {
            uint64_t x;
            memcpy(&x, j, 8);
            return (uint64_t)(uint16_t)nxt[x & 4095] | ((uint64_t)(uint16_t)nxt[(x >> 16) & 4095] << 16) |
                   ((uint64_t)(uint16_t)nxt[(x >> 32) & 4095] << 32) | ((uint64_t)(uint16_t)nxt[(x >> 48) & 4095] << 48);
        };
        while (n > 0) {
            hits += n;
            if (__builtin_expect(hits > HIT_CAP, 0)) return FALLBACK;
            uint16_t *bp = s.B, *bdp = s.BD, *brp = s.BR, *rp2 = R2, *jp2 = (uint16_t *)J2;
            uint16x8_t pR = vdupq_n_u16(0), pD = vdupq_n_u16(0xFFFF), idx = IO;
            const uint16x8_t vn = vdupq_n_u16((uint16_t)n);
            // as layer 1 (RPN_L1): whole blocks without the valid mask, the partial last one with it
#define RPN_LK(K0, WHOLE)                                                                                   \
            {                                                                                               \
                const int k0 = (K0);                                                                        \
                const uint16x8_t r = vld1q_u16(R + k0);                                                     \
                uint16x8_t jv;                                                                              \
                int16x8_t jn;                                                                               \
                if (Rel) {                                                                                  \
                    uint64_t j0, n0, j1, n1;                                                                \
                    filter_ent4(ent, J + k0, j0, n0); filter_ent4(ent, J + k0 + 4, j1, n1);                 \
                    jv = vreinterpretq_u16_u64(vcombine_u64(vcreate_u64(j0), vcreate_u64(j1)));             \
                    jn = vreinterpretq_s16_u64(vcombine_u64(vcreate_u64(n0), vcreate_u64(n1)));             \
                } else {                                                                                    \
                    jv = vreinterpretq_u16_s16(vld1q_s16(J + k0));                                          \
                    jn = vreinterpretq_s16_u64(vcombine_u64(vcreate_u64(nxt4(J + k0)), vcreate_u64(nxt4(J + k0 + 4)))); \
                }                                                                                           \
                const uint16x8_t d = vsubq_u16(vaddq_u16(r, koff), jv);                                     \
                const uint16x8_t rp = vextq_u16(pR, r, 7), dp = vextq_u16(pD, d, 7);                        \
                pR = r; pD = d;                                                                             \
                const uint16x8_t valid = WHOLE ? vdupq_n_u16(0xFFFF) : vcltq_u16(idx, vn);                  \
                const uint16x8_t cont = vandq_u16(vceqq_u16(r, vaddq_u16(rp, one16)), vceqq_u16(d, dp));    \
                const uint16x8_t keep = vandq_u16(vcgezq_s16(jn), valid);                                   \
                const unsigned m = vaddvq_u16(vorrq_u16(vandq_u16(vbicq_u16(valid, cont), WL), vandq_u16(keep, WH))); \
                pack_runs(bp, bdp, brp, idx, d, r, m & 0xFF);                                               \
                const uint8x16_t sh = vld1q_u8(s.shuf[m >> 8]);                                             \
                neon_pack_store(rp2, r, sh);                                                                \
                neon_pack_store(jp2, vreinterpretq_u16_s16(jn), sh);                                        \
                rp2 += s.pc[m >> 8]; jp2 += s.pc[m >> 8];                                                   \
                idx = vaddq_u16(idx, k8);                                                                   \
            }
            {
                int kb = 0;
                for (; kb + 8 <= n; kb += 8) RPN_LK(kb, true)
                if (kb < n) RPN_LK(kb, false)
            }
#undef RPN_LK
            const int nbd = (int)(bp - s.B);
            s.B[nbd] = (uint16_t)n;
            uint16_t *__restrict cnt = s.cnt;
            int16_t *__restrict minrow = s.minrow;
            for (int k = 0; k < nbd; k++) {
                const int d = s.BD[k], row = s.BR[k], c = cnt[d], mr = minrow[d];
                minrow[d] = (int16_t)(c ? std::min(mr, row - (KK - 1)) : row - (KK - 1));
                cnt[d] = (uint16_t)(c + s.B[k + 1] - s.B[k]);
            }
            n = (int)(rp2 - R2);
            std::swap(R, R2); std::swap(J, J2);
        }
    }

    // ---- 6. Kadane bounds as scans over the diagonals: P = inclusive prefix sum of
    //      w = max(cnt - 2, 0) - 1, PM(d) = min(0, P[0..d-1]), SX(d) = max(P[d..]); bnd(d) =
    //      7 + SX(d) - PM(d) (== 7 + fwd + bwd - w), max fwd = max(P - PM). Exact while |P| < 32768,
    //      guaranteed by hits <= HIT_CAP. Gen: weights max(a cnt - g, 0) - c and constant base; P lies in
    //      [-c NT, a hits] (the scan runs over all NT = 8 L diagonals, the pad ones past nd included,
    //      each of which subtracts c too) and a segment-local P in [-c L, a hits], so
    //      a hits + c (NT + L) <= 32000 keeps every value below in int16 (the hoisted backward form's
    //      included); past that it returns FALLBACK.
    //      The diagonals are split into 8 segments of L (a multiple of 8), one per lane, and an 8x8
    //      transpose turns 8 consecutive diagonals of every segment into 8 vectors, so each scan
    //      step is one vertical op for 8 diagonals (instead of log-step shuffles within a vector).
    //      Segments are scanned from zero, then combined through per-segment carries. ----
    const int L = ((nd + 63) >> 6) << 3, NT = 8 * L;
    if (Gen && (long)wt.a * hits + (long)wt.c * (NT + L) > 32000) return FALLBACK;
    const int16x8_t big = vdupq_n_s16(32767), small = vdupq_n_s16(-32768), zero = vdupq_n_s16(0);
    const int16x8_t vwc = vdupq_n_s16((int16_t)(Gen ? wt.c : 1));
    const uint16x8_t vwg = vdupq_n_u16((uint16_t)(Gen ? wt.g : 2));
    int16x8_t CP, Mb, Xa;   // per segment: P before it; min(0, P before it); max P after it
    {
        const uint16_t wa = (uint16_t)wt.a;
        int16x8_t p = zero, rm = big, mx = small, bestl = small;
        int16_t *__restrict TP = s.P + 8, *__restrict TM = s.PM;
        for (int t = 0; t < L; t += 8) {
            int16x8_t c[8];
            for (int k = 0; k < 8; k++) c[k] = vreinterpretq_s16_u16(vld1q_u16(s.cnt + k * L + t));
            neon_transpose8x8_s16(c);
            for (int k = 0; k < 8; k++) {
                uint16x8_t w = vreinterpretq_u16_s16(c[k]);
                if (Gen) w = vmulq_n_u16(w, wa);
                p = vaddq_s16(p, vsubq_s16(vreinterpretq_s16_u16(vqsubq_u16(w, vwg)), vwc));
                vst1q_s16(TP + (t + k) * 8, p);
                vst1q_s16(TM + (t + k) * 8, rm);            // segment-local exclusive running min
                bestl = vmaxq_s16(bestl, vqsubq_s16(p, rm));
                rm = vminq_s16(rm, p);
                mx = vmaxq_s16(mx, p);
            }
        }
        // carries across lanes (segments): exclusive prefix sum of the totals; exclusive prefix
        // min (with 0) of the segment minima; exclusive suffix max of the segment maxima
        int16x8_t x = p;
        x = vaddq_s16(x, vextq_s16(zero, x, 7));
        x = vaddq_s16(x, vextq_s16(zero, x, 6));
        x = vaddq_s16(x, vextq_s16(zero, x, 4));
        CP = vextq_s16(zero, x, 7);
        int16x8_t g = vaddq_s16(CP, rm);
        g = vminq_s16(g, vextq_s16(big, g, 7));
        g = vminq_s16(g, vextq_s16(big, g, 6));
        g = vminq_s16(g, vextq_s16(big, g, 4));
        Mb = vextq_s16(zero, g, 7);                            // lane 0: min(0, nothing) = 0
        Mb = vminq_s16(Mb, zero);
        const int16x8_t h = vaddq_s16(CP, mx);
        int16x8_t hs = vmaxq_s16(h, vextq_s16(h, small, 1));
        hs = vmaxq_s16(hs, vextq_s16(hs, small, 2));
        hs = vmaxq_s16(hs, vextq_s16(hs, small, 4));
        Xa = vextq_s16(hs, small, 1);
        // max fwd over segment s = max(local best, max P in s - Mb)
        const int16x8_t best = vmaxq_s16(bestl, vsubq_s16(h, Mb));
        if ((Gen ? wt.base : 7) + vmaxvq_s16(best) < minsc) return B1;
    }
    // Backward: SX, PM and bnd per segment step, and the bitsets mw = {bnd >= minsc} and
    // hw = {bnd >= minsc and cnt > 0} as one byte per segment and step (bit k = step k); bnd is
    // transposed back to diagonal order. cnt > 0 is read from cnt: the weights do not tell a
    // diagonal without a hit from one whose a * cnt is at most g.
    //   The per-segment constants move out of the loop:
    //   SX = max(CP + sx, Xa) = CP + max(sx, Xa - CP), PM = min(Mb, CP + TM) = CP + min(Mb - CP, TM),
    //   so bnd = 7 + max(sx, Xa - CP) - min(Mb - CP, TM), with sx started at Xa - CP. Exact in
    //   int16: |P| <= max(nd, hits) and nd < 4200, so Xa - CP and Mb - CP lie in
    //   [-(HIT_CAP + 4200), HIT_CAP + 4200] (Xa = -32768, no later segment, saturates
    //   below every local P >= -L, as the original max with -32768 ignores it); TM = 32767 (no
    //   earlier diagonal in the segment) gives min = Mb - CP as the saturated original gives Mb.
    //   Gen: the same with the constant base, P in [-c NT, a hits] and local P >= -c L, within
    //   int16 by the guard above.
    uint8_t *mb = (uint8_t *)s.mw, *hbb = (uint8_t *)s.hw;
    {
        const int16x8_t vbase = vdupq_n_s16((int16_t)(Gen ? wt.base : 7)), vminsc = vdupq_n_s16((int16_t)minsc);
        const int16_t *__restrict TP = s.P + 8, *__restrict TM = s.PM;
        const int sb = L >> 3;   // bitset bytes per segment
        const uint8x16_t bits = vreinterpretq_u8_u64(vdupq_n_u64(0x8040201008040201ull));
        const int16x8_t Xl = vqsubq_s16(Xa, CP), Ml = vsubq_s16(Mb, CP);
        int16x8_t sx = Xl;
        for (int t = L - 8; t >= 0; t -= 8) {
            int16x8_t bd[8];
            uint16x8_t am = vdupq_n_u16(0);
            for (int k = 7; k >= 0; k--) {
                const int o = (t + k) * 8;
                sx = vmaxq_s16(sx, vld1q_s16(TP + o));
                bd[k] = vaddq_s16(vbase, vsubq_s16(sx, vminq_s16(Ml, vld1q_s16(TM + o))));
                const uint16x8_t in = vcgeq_s16(bd[k], vminsc);
                am = vsliq_n_u16(in, am, 1);                        // (am << 1) | bit k
            }
            // {cnt > 0}, one byte per segment (bit k = diagonal t + k)
            uint8x16_t hc[4];
            for (int k = 0; k < 4; k++) {
                const uint16x8_t x = vld1q_u16(s.cnt + 2 * k * L + t), y = vld1q_u16(s.cnt + (2 * k + 1) * L + t);
                hc[k] = vandq_u8(vcombine_u8(vmovn_u16(vtstq_u16(x, x)), vmovn_u16(vtstq_u16(y, y))), bits);
            }
            const uint8x16_t hp = vpaddq_u8(vpaddq_u8(hc[0], hc[1]), vpaddq_u8(hc[2], hc[3]));
            const uint8x8_t m8 = vmovn_u16(am), h8 = vand_u8(m8, vget_low_u8(vpaddq_u8(hp, hp)));
            neon_transpose8x8_s16(bd);
            for (int k = 0; k < 8; k++) vst1q_s16(s.bnd + k * L + t, bd[k]);
            vst1q_u8(s.MH + (t >> 3) * 16, vcombine_u8(m8, h8));
        }
        // Scatter MH to the bitsets: byte j of segment s is MH row j, lane s (mw) / 8 + s (hw). Eight
        // rows at a time, transposed 8x8 in registers (both halves at once), one 8-byte store per
        // segment and bitset. Groups go last to first: the last group's stores run past its segment
        // (rows >= sb are stale) into the next segment's first bytes, which group 0 rewrites later,
        // or, for segment 7, into the pad bytes cleared below.
        for (int j0 = (sb - 1) & ~7; j0 >= 0; j0 -= 8) {
            const uint8_t *row = s.MH + j0 * 16;
            uint8x16_t r[8], b[8];
            for (int k = 0; k < 8; k++) r[k] = vld1q_u8(row + 16 * k);
            for (int k = 0; k < 8; k += 2) { b[k] = vtrn1q_u8(r[k], r[k + 1]); b[k + 1] = vtrn2q_u8(r[k], r[k + 1]); }
            uint16x8_t c[8];
            for (int k = 0; k < 8; k += 4)
                for (int e = 0; e < 2; e++) {
                    const uint16x8_t x = vreinterpretq_u16_u8(b[k + e]), y = vreinterpretq_u16_u8(b[k + e + 2]);
                    c[k + e] = vtrn1q_u16(x, y); c[k + e + 2] = vtrn2q_u16(x, y);
                }
            uint8x16_t d[8];   // d[s]: segment s (low half mw, high half hw)
            for (int k = 0; k < 4; k++) {
                const uint32x4_t x = vreinterpretq_u32_u16(c[k]), y = vreinterpretq_u32_u16(c[k + 4]);
                d[k] = vreinterpretq_u8_u32(vtrn1q_u32(x, y)); d[k + 4] = vreinterpretq_u8_u32(vtrn2q_u32(x, y));
            }
            for (int k = 0; k < 8; k++) {   // ascending, so a segment's run-over is rewritten by the next
                vst1_u8(mb + k * sb + j0, vget_low_u8(d[k]));
                vst1_u8(hbb + k * sb + j0, vget_high_u8(d[k]));
            }
        }
        // drop the pad diagonals [nd, NT) from mw (hw has none: cnt = 0 there)
        if (nd & 7) mb[nd >> 3] &= (uint8_t)((1u << (nd & 7)) - 1);
        memset(mb + ((nd + 7) >> 3), 0, (NT >> 3) - ((nd + 7) >> 3) + 16);
        memset(hbb + (NT >> 3), 0, 16);
    }

    // ---- 7. components (runs of mw) with a hit: ub = max bnd; dmax = last hw bit; lo = min over
    //      them of minrow on hit diagonals. 8-wide over [a & ~7, b), lanes outside [a, b) masked. ----
    int hi = -1, lo = 32767, nc = 0;
    for (int d = bitset_next(s.mw, 0, nd, 0); d < nd;) {
        const int a = d, b = bitset_next(s.mw, a, nd, ~0ull);
        const int dmax = bitset_last(s.hw, a, b);
        if (dmax >= 0) {
            const int16x8_t IOs = vreinterpretq_s16_u16(IO), va = vdupq_n_s16((int16_t)a), vb = vdupq_n_s16((int16_t)b);
            int16x8_t mx = small, mn = big;
            // one block of 8 diagonals; in = lanes inside [a, b) (all of them for inner blocks)
            auto block = [&](int x, uint16x8_t in) {
                const uint16x8_t c = vld1q_u16(s.cnt + x);
                mx = vmaxq_s16(mx, vbslq_s16(in, vld1q_s16(s.bnd + x), small));
                mn = vminq_s16(mn, vbslq_s16(vandq_u16(in, vtstq_u16(c, c)), vld1q_s16(s.minrow + x), big));
            };
            auto edge = [&](int x) {
                const int16x8_t pos = vaddq_s16(IOs, vdupq_n_s16((int16_t)x));
                block(x, vandq_u16(vcgeq_s16(pos, va), vcltq_s16(pos, vb)));
            };
            const int x0 = a & ~7, x1 = b & ~7;
            edge(x0);
            for (int x = x0 + 8; x < x1; x += 8) block(x, vdupq_n_u16(0xFFFF));
            if (x1 > x0 && x1 < b) edge(x1);
            const int ub = vmaxvq_s16(mx), i0 = vminvq_s16(mn);
            lo = std::min(lo, i0);
            hi = std::max(hi, (dmax - off) + quanta - 1 + (Gen ? wt.tail(ub, minsc) : std::max(0, ub - minsc - 2)));
            if (nc < NeonScratch::COMP_CAP) s.comps[nc] = Comp{a, b, ub, i0, dmax};
            nc++;
        }
        d = bitset_next(s.mw, b, nd, 0);
    }
    if (hi < 0) return B1;
    hb = std::max(0, lo);
    he = std::min(len1 - 1, hi);
    s.ncomp = nc;
    return B2;
}
// The general-weights, --meth relation and K > 5 cores out of line: the default core inlines into
// the aligner's per-job filter entry as it always has, and the others, which only other scorings
// and --meth reach, must not double that code (a call per job is nothing next to the filter).
template <bool Gen, bool Rel, int KK = 5>
static Kind __attribute__((noinline)) lean_neon_core_gen(const Job &jb, NeonScratch &s, int &hb, int &he,
                                                         int max_hits, int minsc, const Wt &wt, int relx)
{
    return lean_neon_core<Gen, Rel, KK>(jb, s, hb, he, max_hits, minsc, wt, relx);
}
// The K > 5 cores (Wt::K = 6..KMAXN), with exact matching or under the relation (Rel).
template <bool Rel>
static inline Kind lean_neon_kmer(const Job &jb, NeonScratch &s, int &hb, int &he, int max_hits, int minsc,
                                  const Wt &wt, int relx)
{
    return wt.K == 6 ? lean_neon_core_gen<true, Rel, 6>(jb, s, hb, he, max_hits, minsc, wt, relx)
         : wt.K == 7 ? lean_neon_core_gen<true, Rel, 7>(jb, s, hb, he, max_hits, minsc, wt, relx)
         : wt.K == 8 ? lean_neon_core_gen<true, Rel, 8>(jb, s, hb, he, max_hits, minsc, wt, relx)
                     : FALLBACK;
}
// lean_neon_core behind the repeat memo (lean_memo); relx >= 0 runs the --meth relation, wt.K > 5
// the K-mer instantiations (under the relation too).
static inline Kind lean_neon(const Job &jb, NeonScratch &s, int &hb, int &he, int max_hits, int minsc,
                             const Wt &wt, int relx = -1)
{
    return lean_memo(jb, s, hb, he, max_hits, minsc, wt, relx,
                     [](const Job &j, NeonScratch &t, int &b, int &e, int mh, int ms, const Wt &w, int rx) {
                         if (w.K != 5)
                             return rx >= 0 ? lean_neon_kmer<true>(j, t, b, e, mh, ms, w, rx)
                                            : lean_neon_kmer<false>(j, t, b, e, mh, ms, w, -1);
                         if (rx < 0)
                             return w.dflt() ? lean_neon_core<false, false>(j, t, b, e, mh, ms, w, -1)
                                             : lean_neon_core_gen<true, false>(j, t, b, e, mh, ms, w, -1);
                         return w.dflt() ? lean_neon_core_gen<false, true>(j, t, b, e, mh, ms, w, rx)
                                         : lean_neon_core_gen<true, true>(j, t, b, e, mh, ms, w, rx);
                     });
}
#endif  // __aarch64__ (rescue_prune.h dispatches here only on aarch64)

}  // namespace rescue_prune_neon

#endif
