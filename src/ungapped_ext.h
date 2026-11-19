/* ungapped_ext.h -- the ungapped diagonal fast path in front of the banded-SW
 * extension ladder (bwamem.cpp): the mismatch scan, the diagonal walk that
 * reproduces the extension kernel's diagonal, and ungapped_analyze_pb, which
 * decides HIT (skip the DP), TIGHT (carry a band bound) or FALLBACK and also
 * returns the certified probe rung's band (ungapped_analyze is the same
 * decision without it).
 *
 * Header-only so test/unit/test_ungapped_fastpath.cpp can run it
 * differentially against the scalar extension kernels. Only bwamem.cpp
 * includes it in the aligner. */
#ifndef BWA_MEM3_UNGAPPED_EXT_H
#define BWA_MEM3_UNGAPPED_EXT_H

#include <stdint.h>
#include "macro.h"
#include "utils.h"

/* The scan below uses NEON on arm64 and SSE4.1 (the x86 baseline) elsewhere. */
#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
    #include <arm_neon.h>
    #define UNGAPPED_SCAN_NEON 1
#else
    #include <smmintrin.h>  // SSE4.1
#endif
#include <string.h>

// ungapped diagonal-extension analyzer.
//
// Walks the N-step diagonal once (SIMD scan + bitmap + scalar trajectory).
// Emits three possible status codes:
//
//   FP_STATUS_HIT      — ungapped is provably optimal (≤ x_threshold
//                        mismatches, no ambig). Caller skips banded SW
//                        and uses sp.score/qle/gscore/gtle directly.
//
//   FP_STATUS_TIGHT    — fast-path fails (too many mismatches) but the
//                        floored ungapped walk score max_sc bounds the
//                        useful SW band:
//                          tight_band = ceil((N·a + h0 - max_sc - o_min) / e_min)
//                        (N = min(len1,len2) = len2; the caller gates
//                        len1 >= len2.) A gapped path at diagonal offset
//                        d pays at least one open plus d extensions,
//                        o_min + d·e_min, and gains at most N·a, so every
//                        cell at offset >= tight_band scores <= max_sc and
//                        every cell at offset > tight_band scores < max_sc.
//                        A numerator <= 0, or a band wider than default_w
//                        (opt->w at every call site), emits the 0 sentinel
//                        ("no usable bound"); e_min <= 0 emits default_w.
//                        The --adaptive-band ladder uses it to stop early
//                        at w >= tight_band. The certified probe rung reads
//                        the separate probe band ungapped_analyze_pb returns
//                        alongside it (see FP_TIGHT_MAX). The exact ladders
//                        do NOT stop on tight_band -- see ACCEPT_PAIR.
//
//   FP_STATUS_FALLBACK — ambig base, out-of-range length, the fast path off
//                        (x_threshold < 0), a non-HIT pair longer than
//                        FP_TIGHT_MAX, or a HIT candidate whose b*total_mis
//                        exceeds a positive zdrop (E2). Caller uses opt->w.
//
// HIT envelope -- why a HIT commits exactly what the full-width retry ladder
// over the extension kernel (ksw_extend2 semantics: scalarBandedSWA and the
// vector kernels validated against it) would commit. Notation: N = query
// length (len2), rows i index the target (len1 >= N rows exist: the caller
// gates len1 >= len2), X = total_mis <= x_threshold, and D(i) is the
// diagonal cell H(i,i), which equals this walk's cur after i+1 steps while
// the walk is alive.
//
//   Bound. A path to any cell (i,j) with j != i, or to (i,i) through a gap,
//   pays >= o_min + e_min and gains <= a per aligned column, so
//   H(i,j) <= h0 + a*(min(i,j)+1) - o_min - e_min. The diagonal keeps
//   D(i) >= h0 + a*(i+1) - X*(a+b) (X mismatches at -b, each also forgoing
//   +a). x_threshold is the largest X with X*(a+b) < o_min + e_min
//   (ungapped_x_threshold), so every non-diagonal cell in row i is STRICTLY
//   below D(i), and every cell in rows i >= N (no diagonal cell) is strictly
//   below D(N-1).
//   Hence, for every band w >= 0 (the diagonal is always in band, and the
//   band-edge shrink never drops it because D(i) > 0):
//   (1) row max m = D(i) at mj = i, so no record moves off the diagonal:
//       max_off == 0, and qle == tle;
//   (2) the record sequence is the walk's, under the kernel's STRICT
//       `m > max` (earliest tied row): see ungapped_walk_mis_perbase;
//   (3) gscore: the last-column cell of row N-1 is D(N-1) == the walk's final
//       cur, and every other last-column cell is strictly below it, so
//       gscore == cur and (with the kernel's `gscore > h1 ? keep : i`, ties
//       to the later row) gtle == N;
//   (4) the clip decision `gscore <= 0 || gscore <= score - pen_clip` reads
//       only (2) and (3), so both branches commit identical qb/rb/qe/re/truesc.
//   Control flow -- the parts the bound does not pin:
//   (E1) the ladder's first rung accepts on max_off == 0 iff
//        (w>>1)+(w>>2) > 0, i.e. opt->w >= 2, so the region records
//        a->w = opt->w exactly as the HIT commit does. ungapped_x_threshold
//        returns -1 for opt->w < 2, which turns the whole fast path off there
//        (the TIGHT band bound too).
//   (E2) z-drop breaks on max - m > zdrop at zero diagonal distance, and
//        max - D(i) <= b*X, so b*total_mis <= zdrop (or zdrop <= 0) rules it
//        out. ungapped_analyze rejects the rest (guard E2 below).
//   (E3) the all-zero-row break fires exactly where this walk freezes (D(k)
//        reaches 0 at a mismatch, which the walk floors and then skips).
//        Any gapped path alive at some row needs the diagonal above o_min +
//        e_min at its branch row, and the remaining mismatches can lower it by
//        at most b*X < o_min + e_min, so a diagonal that dies never had a live
//        gapped cell: the kernel's gscore is then 0 or -1 and the walk's is 0,
//        both branch A, and (2) already fixes qle/tle. No guard is needed.
//   The bound uses a as the matrix maximum and -b as the mismatch score:
//   opt->mat is bwa_fill_scmat(a, b) whenever the fast path is enabled
//   (--meth turns it off). Ambiguous bases (code >= 4) fall back before any
//   of this. Pinned differentially against scalarBandedSWA and ksw_extend2
//   in test/unit/test_ungapped_fastpath.cpp and end to end against bwa in
//   test/ungapped_hit_parity_test.sh.
//
// Derivation of tight_band: an alignment reaching diagonal offset B needs at
// least B gap units in total and at least one gap open, so it pays
// >= o_min + B·e_min across its gap runs, and it gains at most
// min(len1, len2)·a over the h0 it starts from. With S = max_sc - h0 the
// ungapped walk's gain, a gapped alignment at offset B can beat the walk only if
//   h0 + min_len·a - o_min - B·e_min > h0 + S
//   B < (min_len·a - S - o_min) / e_min
// so tight_band = ceil((min_len·a - S - o_min) / e_min) is the smallest offset
// no gapped alternative can beat from (it may still tie there), and a band
// w >= tight_band keeps every tying-or-better cell inside the DP. S must be the
// FLOORED walk score so that the in-band DP provably reaches it.
#define FP_N_MAX 512
/* Length cap for emitting a tight_band at all (longer pairs HIT or FALLBACK).
 * tight_band feeds the --adaptive-band ladder's narrowing-tier stop. The exact ladders
 * never stop on it (see ACCEPT_PAIR). Keep this <= the old scanner cap so the set of
 * pairs that carry a tight_band is unchanged.
 *
 * The certified probe rung (bsw_tb_probe_rung) reads the separate probe band instead
 * (ungapped_analyze_pb's out_probe_band, SeqPair::probe_band), which every pair with
 * 0 < N <= FP_N_MAX, no ambiguous base, the fast path on (x_threshold >= 0) and too many
 * mismatches for a HIT (total_mis > x_threshold) carries, computed exactly as tight_band
 * is. The rung uses it only to pick a bucket width: it finalizes on band_cert_ok at that
 * width -- not on the band -- inside the mem_band_cert_params_safe_w envelope, and
 * neither depends on N, so the longer pairs it admits cannot change output. */
#define FP_TIGHT_MAX 128
/* Words in the per-pair mismatch bitmap. Sized to FP_N_MAX so every scanned
 * position 0..FP_N_MAX-1 has a bit; a shift by the in-word offset (< 64) can
 * never alias. (Must track FP_N_MAX: at 128 this is 2 words = the old
 * mis_lo/mis_hi pair.) */
#define FP_MIS_NWORDS ((FP_N_MAX + 63) / 64)
#define FP_STATUS_FALLBACK  0
#define FP_STATUS_HIT       1
#define FP_STATUS_TIGHT     2

/* Probe band of a non-HIT pair whose band numerator (N*a + h0 - S_ug - o_min, see
 * ungapped_analyze_pb) is <= 0. Such a pair's tight_band stays at the 0 sentinel (the
 * --adaptive-band stop does not act on it), but it is the easiest pair the certified
 * probe rung sees: the DP score S at any width is >= the floored ungapped score S_ug
 * (the diagonal is always in band), so band_cert_ok(S - pen_clip, ...) has a numerator
 * <= pen_clip and holds at any width >= ceil(pen_clip / e_min), the rung's clip slack.
 * The rung reads this negative marker as tb = 0, i.e. w_need = clip slack (bucket 8 at
 * default scoring). As for every probe band, it only picks the bucket: the rung still
 * certifies at the bucket width, and an uncertified pair falls through to the ladder. */
#define FP_PROBE_BAND_NUM0 (-1)

/* The per-call fast-path threshold: the largest mismatch count X for which a HIT is
 * sound (X*(a+b) < o_min + e_min, the HIT envelope's Bound), or -1 -- fast path off
 * -- when nothing is provable (a+b <= 0 or free gaps) or opt->w < 2 (E1). Computed
 * once per mem_chain2aln_across_reads_V2 call and passed to ungapped_analyze. */
static inline int ungapped_x_threshold(int a, int b, int o_min, int e_min, int w)
{
    const int gap_min = o_min + e_min, denom = a + b;
    return (denom > 0 && gap_min > 0 && w >= 2) ? ((gap_min - 1) / denom) : -1;
}

/* Q3 helper: would-be ungapped extension score for arbitrary N. Mirrors the
 * HIT-path scalar walk in ungapped_analyze (cur with floor at 0; max_sc
 * tracker; ambig terminates the walk to match analyze's FALLBACK semantics).
 * Returned score is what an ungapped extension would produce on this pair
 * regardless of whether the fast-path actually triggered HIT. */
static inline int ungapped_walk_score(const uint8_t *qs, const uint8_t *rs,
                                       int N, int h0, int a, int b)
{
    int cur = h0, max_sc = h0;
    for (int j = 0; j < N; j++) {
        uint8_t qj = qs[j], rj = rs[j];
        if (qj >= 4 || rj >= 4) break;       /* ambig: terminate the walk */
        if (cur == 0) continue;
        if (qj == rj) cur += a;
        else {
            cur -= b;
            if (cur < 0) cur = 0;
        }
        if (cur > max_sc) max_sc = cur;
    }
    return max_sc;
}

/* The per-base walk over the mismatch bitmask: match +a, mismatch -b floored at 0,
 * and frozen once the score reaches 0; max_sc and max_i as the banded SW sees
 * them. The reference form the run-length walk below must equal, and its
 * fallback outside that walk's envelope.
 *
 * Tie-break: the diagonal cell (j, j) is the row maximum of DP row j (see the
 * HIT envelope above), so each step of this walk is one kernel ROW, and the
 * kernel's global record is `if (m > max)` -- strict, the EARLIEST row keeps a
 * tied maximum (ksw_extend2 and scalarBandedSWA alike; the vector kernels
 * update their best-row side channel only when the running max strictly
 * grows). The walk therefore records a new max_i only on a STRICT increase.
 * The kernel's within-row `mj = m > h ? mj : j` (rightmost tie) never applies
 * here because the walk visits one cell per row. An earlier `>=` here moved
 * qle/tle to the LATER tied position and changed the clip decision's qb/rb
 * whenever the extension ended on a tie (`-L 0`, or a scoring scheme admitting
 * a second mismatch after the tie) -- test/ungapped_hit_parity_test.sh. */
static inline void ungapped_walk_mis_perbase(const uint64_t *mis, int N, int h0, int a, int b,
                                             int *out_max_sc, int *out_max_i, int *out_cur)
{
    int cur = h0, max_sc = h0, max_i = 0;
    for (int j = 0; j < N; j++) {
        int is_mis = (int)((mis[j >> 6] >> (j & 63)) & 1ULL);
        if (cur == 0) continue;
        if (!is_mis) cur += a;
        else {
            cur -= b;
            if (cur < 0) cur = 0;
        }
        if (cur > max_sc) { max_sc = cur; max_i = j + 1; }
    }
    *out_max_sc = max_sc; *out_max_i = max_i; *out_cur = cur;
}

/* Mismatch-run form of the ungapped walk (byte-identical to
 * ungapped_walk_mis_perbase). ungapped_analyze has already rejected every pair
 * holding an ambiguous base in [0, N) and built the mismatch bitmask `mis`, with
 * no bit set at or past N, so the per-base walk it then runs (the HIT walk below,
 * and the TIGHT path's walk score) only ever sees match / mismatch steps. With
 * a > 0, b >= 0 and h0 > 0 those steps have a closed form between mismatches:
 *  - cur > 0 on entry to a run of r matches stays > 0 and rises by a per step,
 *    so the run's per-step `cur > max_sc` updates reduce to one test of the
 *    run's last value (strictly increasing: the last step is the largest, and
 *    the only one that can set a new record); if the last value is not above
 *    max_sc, neither is any earlier one.
 *  - a mismatch step is applied exactly as in the loop (cur -= b, floor at 0).
 *    It cannot set a record: cur <= max_sc holds before it and it does not
 *    increase cur (b >= 0), so the per-base walk's `cur > max_sc` test is
 *    false there and is omitted.
 *  - once cur reaches 0 the per-base walk's `if (cur == 0) continue` freezes
 *    every output for the rest of the walk, so the run form stops there.
 * So the walk costs one step per mismatch (<= x_threshold on a HIT, a handful
 * on TIGHT) instead of one per base. Outside that envelope (a <= 0, b < 0,
 * h0 <= 0) the per-base walk runs. */
static inline void ungapped_walk_mis(const uint64_t *mis, int N, int h0, int a, int b,
                                     int *out_max_sc, int *out_max_i, int *out_cur)
{
    if (!(a > 0 && b >= 0 && h0 > 0)) {
        ungapped_walk_mis_perbase(mis, N, h0, a, b, out_max_sc, out_max_i, out_cur);
        return;
    }
    int cur = h0, max_sc = h0, max_i = 0;
    int j = 0;   /* first position of the current run of matches */
    /* The words holding a position < N, capped at the bitmap's size. Mismatches
     * are visited in increasing order by walking each word's set bits: m is the
     * lowest set bit, then bits &= bits - 1 clears it, and the next word is
     * loaded only when this one has none left (no bit is set past N). */
    const int nw = N <= 0 ? 0 : (N > FP_MIS_NWORDS * 64 ? FP_MIS_NWORDS : (N + 63) >> 6);
    for (int w = 0; w < nw; ++w) {
        for (uint64_t bits = mis[w]; bits; bits &= bits - 1) {
            const int m = (w << 6) + __builtin_ctzll(bits);
            /* No `m > j` guard: for an empty run (m == j) cur is unchanged and
             * the record test is false (cur <= max_sc holds on entry: it starts
             * at h0 == max_sc and only a mismatch step, which never raises cur,
             * precedes a run). Dropping the data-dependent guard lets the record
             * update be a pair of conditional moves. */
            cur += (m - j) * a;
            const bool rec = cur > max_sc;
            max_sc = rec ? cur : max_sc;
            max_i  = rec ? m : max_i;
            cur -= b;
            if (cur < 0) cur = 0;
            if (cur == 0) goto walked;
            j = m + 1;
        }
    }
    /* The run after the last mismatch (from 0 if there is none) up to N. It is
     * empty, and skipped, when the last mismatch is at N - 1. */
    if (j < N) {
        cur += (N - j) * a;
        const bool rec = cur > max_sc;
        max_sc = rec ? cur : max_sc;
        max_i  = rec ? N : max_i;
    }
walked:
#ifdef BWA_MEM3_DEBUG_UNGAPPED_XCHECK
    {   /* cross-check the run form against the per-base walk it replaces */
        int rmax, rmi, rc;
        ungapped_walk_mis_perbase(mis, N, h0, a, b, &rmax, &rmi, &rc);
        xassert(rmax == max_sc && rmi == max_i && rc == cur,
                "ungapped_walk_mis disagrees with the per-base walk");
    }
#endif
    *out_max_sc = max_sc; *out_max_i = max_i; *out_cur = cur;
}

/* ungapped_walk_score (the byte walk above) over the mismatch bitmask: the same
 * floored walk score. PRECONDITION: no base in [0, N) is ambiguous -- the byte
 * walk then never takes its early break, and both walks see the identical
 * match/mismatch sequence. Named apart from the byte walk because of that
 * precondition. */
static inline int ungapped_walk_score_mis(const uint64_t *mis, int N, int h0, int a, int b)
{
    int max_sc, max_i, cur;
    ungapped_walk_mis(mis, N, h0, a, b, &max_sc, &max_i, &cur);
    return max_sc;
}

/* The analyzer's diagonal scan, 16 bases a step: the mismatch bitmask and its
 * popcount, and whether any base is ambiguous.
 *
 * Writes mis[w] for every word w < ceil(N / 64) (the words holding a position < N),
 * with bit j of the map set iff qs[j] != rs[j], and no bit set at or past N. Words
 * from ceil(N / 64) on are not written; ungapped_walk_mis and its per-base form read
 * none of them. Returns the number of mismatches in [0, N), or -1 if any base in
 * [0, N) of either sequence is ambiguous (a code with a bit outside 0x03, which
 * includes every code >= 128). Reads only [qs, qs + N) and [rs, rs + N).
 * Precondition: 0 < N <= FP_N_MAX.
 *
 * Per 16-base block it costs two loads, an OR into one running vector for the
 * ambiguity test (decided once, after the last block, instead of a reduction and a
 * branch per block), and one compare-to-mask. The map is built a word at a time in
 * a register, stored and counted once per 64 bases. The bases after the last whole
 * block are one more 16-byte step: for N >= 16 the 16 bytes that end at N (every
 * lane is a base in [0, N); the bases already scanned are shifted out of the mask),
 * and below 16 two overlapping loads (ungapped_short_load). Every byte loaded lies
 * in [0, N), so OR-ing whole vectors into the ambiguity test reads no byte past N.
 * On NEON the mask is an AND with per-lane bit weights and three pairwise adds,
 * not a movemask emulation (two horizontal adds each). */
#if defined(UNGAPPED_SCAN_NEON)
typedef uint8x16_t ungapped_vec;
static inline ungapped_vec ungapped_vload(const uint8_t *p) { return vld1q_u8(p); }
static inline ungapped_vec ungapped_vpair(uint64_t lo, uint64_t hi)
{
    return vcombine_u8(vcreate_u8(lo), vcreate_u8(hi));
}
static inline ungapped_vec ungapped_vzero(void) { return vdupq_n_u8(0); }
static inline ungapped_vec ungapped_vor(ungapped_vec x, ungapped_vec y) { return vorrq_u8(x, y); }
/* Bit k set iff byte k of q and r differ. */
static inline unsigned ungapped_ne_mask(ungapped_vec q, ungapped_vec r)
{
    static const uint8_t kw[16] = {1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128};
    uint8x16_t x = vbicq_u8(vld1q_u8(kw), vceqq_u8(q, r));   /* weight where q != r */
    x = vpaddq_u8(x, x);
    x = vpaddq_u8(x, x);
    x = vpaddq_u8(x, x);   /* byte 0: lanes 0-7, byte 1: lanes 8-15 */
    return vgetq_lane_u16(vreinterpretq_u16_u8(x), 0);
}
/* Some byte of v is >= 4. */
static inline bool ungapped_any_ambig(ungapped_vec v) { return vmaxvq_u8(v) > 3; }
#else
typedef __m128i ungapped_vec;
static inline ungapped_vec ungapped_vload(const uint8_t *p) { return _mm_loadu_si128((const __m128i *)p); }
static inline ungapped_vec ungapped_vpair(uint64_t lo, uint64_t hi)
{
    return _mm_set_epi64x((long long)hi, (long long)lo);
}
static inline ungapped_vec ungapped_vzero(void) { return _mm_setzero_si128(); }
static inline ungapped_vec ungapped_vor(ungapped_vec x, ungapped_vec y) { return _mm_or_si128(x, y); }
static inline unsigned ungapped_ne_mask(ungapped_vec q, ungapped_vec r)
{
    return ~(unsigned)_mm_movemask_epi8(_mm_cmpeq_epi8(q, r)) & 0xFFFFu;
}
static inline bool ungapped_any_ambig(ungapped_vec v)
{
    return !_mm_testz_si128(v, _mm_set1_epi8((char)0xFC));
}
#endif

/* A sequence of 1 <= N < 16 bases as two little-endian words: lo holds bytes [0, a)
 * and hi bytes [N - a, N), a the largest power of two <= N (returned); the other
 * bytes of each word are zero. Together they cover [0, N) and read nothing outside
 * it. The short-sequence branch of x86_soa_tail16 (x86_soa_pack.h) loads the same
 * way; keep the two in step. */
static inline int ungapped_short_load(const uint8_t *s, int N, uint64_t *lo, uint64_t *hi)
{
    if (N >= 8) {
        memcpy(lo, s, 8); memcpy(hi, s + N - 8, 8);
        return 8;
    }
    if (N >= 4) {
        uint32_t x, y; memcpy(&x, s, 4); memcpy(&y, s + N - 4, 4);
        *lo = x; *hi = y;
        return 4;
    }
    if (N >= 2) {
        uint16_t x, y; memcpy(&x, s, 2); memcpy(&y, s + N - 2, 2);
        *lo = x; *hi = y;
        return 2;
    }
    *lo = *hi = s[0];
    return 1;
}

static inline int ungapped_scan(const uint8_t *qs, const uint8_t *rs, int N, uint64_t *mis)
{
    ungapped_vec any;
    uint64_t word;
    int total = 0;
    if (N < 16) {
        /* Lanes [0, a) are positions [0, a), lanes [8, 8 + a) positions [N - a, N);
         * the zero lanes compare equal and are not ambiguous. A position both halves
         * hold sets the same bit twice. */
        uint64_t qlo, qhi, rlo, rhi;
        const int a = ungapped_short_load(qs, N, &qlo, &qhi);
        ungapped_short_load(rs, N, &rlo, &rhi);
        const ungapped_vec q = ungapped_vpair(qlo, qhi), r = ungapped_vpair(rlo, rhi);
        any = ungapped_vor(q, r);
        const unsigned m = ungapped_ne_mask(q, r);
        word = (uint64_t)((m & 0xFFu) | ((m >> 8) << (N - a)));
    } else {
        any = ungapped_vzero();
        word = 0;
        int i = 0;
        for (; i + 16 <= N; i += 16) {
            const ungapped_vec q = ungapped_vload(qs + i), r = ungapped_vload(rs + i);
            any = ungapped_vor(any, ungapped_vor(q, r));
            /* i is 16-aligned, so (i & 63) is 0, 16, 32 or 48: the 16-bit mask lands
             * inside one word, which is full after the block at 48. */
            word |= (uint64_t)ungapped_ne_mask(q, r) << (i & 63);
            if ((i & 63) == 48) {
                mis[i >> 6] = word;
                total += __builtin_popcountll(word);
                word = 0;
            }
        }
        if (i < N) {
            /* r = N - i (1..15) bases left: the 16 bytes ending at N are positions
             * [N - 16, N), so lane k is position i + k - (16 - r) and the mask's low
             * 16 - r bits (positions already scanned) shift out. The tail stays in the
             * word of position i (i & 63 <= 48 and r < 16). */
            const ungapped_vec q = ungapped_vload(qs + N - 16), r = ungapped_vload(rs + N - 16);
            any = ungapped_vor(any, ungapped_vor(q, r));
            word |= (uint64_t)(ungapped_ne_mask(q, r) >> (16 - (N - i))) << (i & 63);
        }
    }
    /* The last word is partial (and not yet stored) iff N is not a multiple of 64. */
    if (N & 63) {
        mis[N >> 6] = word;
        total += __builtin_popcountll(word);
    }
    return ungapped_any_ambig(any) ? -1 : total;
}

/* ungapped_analyze plus the probe band: *out_probe_band is the band bound computed
 * exactly as the TIGHT branch computes tight_band, for every pair with the fast path on
 * (x_threshold >= 0), too many mismatches for a HIT (total_mis > x_threshold),
 * 0 < N <= FP_N_MAX and no ambiguous base, and 0 for every other pair; a non-HIT pair
 * whose band numerator is <= 0 gets the marker FP_PROBE_BAND_NUM0 instead of
 * tight_band's 0 sentinel. For N <= FP_TIGHT_MAX it otherwise equals the TIGHT result's
 * tight_band; for FP_TIGHT_MAX < N <= FP_N_MAX the status stays FP_STATUS_FALLBACK
 * (tight_band is not written), so only a caller that reads the probe band sees it. The
 * certified probe rung is its only consumer (see FP_TIGHT_MAX). */
static inline int ungapped_analyze_pb(const uint8_t *qs, const uint8_t *rs, int N,
                                      int h0, int a, int b,
                                      int o_min, int e_min,
                                      int x_threshold, int default_w, int zdrop,
                                      int *out_score, int *out_qle,
                                      int *out_gscore, int *out_gtle,
                                      int *out_tight_band, int *out_probe_band)
{
    *out_probe_band = 0;
    if (N <= 0 || N > FP_N_MAX || x_threshold < 0) return FP_STATUS_FALLBACK;

    /* Every word ungapped_walk_mis reads (w < ceil(N / 64)) is written by the scan. An
     * ambiguous base returns FALLBACK with nothing but the probe band (0) written. */
    uint64_t mis[FP_MIS_NWORDS];
    const int total_mis = ungapped_scan(qs, rs, N, mis);
    if (total_mis < 0) return FP_STATUS_FALLBACK;  // ambig: give up on both paths

    if (total_mis > x_threshold) {
        // S in the band proof must be REALIZABLE by an actual offset-0 extension.
        // The tight_band derivation shows every out-of-band alignment (band
        // offset B >= tb) scores <= S, so a band >= tb is sufficient ONLY IF the
        // in-band (offset-0) run actually achieves S. ungapped_walk_score is the
        // floored ungapped score under ksw_extend local-truncation semantics
        // (once the running score hits 0 it stays 0) -- exactly the score the
        // rung-1 banded DP can reach on the diagonal, so it is a valid lower
        // bound on the in-band optimum.
        //
        // A no-floor score (which lets a negative prefix recover via later
        // matches) can EXCEED the floor-killed value the DP actually reaches;
        // feeding that larger S shrinks tb below what is sound, so the certified
        // probe rung or the --adaptive-band stop could skip the wider band a gapped
        // alignment in (default_w, wider] genuinely needs -- a CIGAR/coordinate
        // divergence. The run walk costs one step per run of matches and runs
        // only on this non-HIT branch, so its cost is negligible.
        //
        // Band derivation (see comment above):
        //     B < (min_len·a − S − o_min) / e_min        with S = max_sc − h0
        // For LEFT extensions where the caller gates on len1 ≥ len2,
        // min_len = N. Substituting:
        //     numerator = N·a − (max_sc_proof − h0) − o_min
        //               = N·a + h0 − max_sc_proof − o_min
        /* Bitmask form of ungapped_walk_score(qs, rs, N, h0, a, b): no base in
         * [0, N) is ambiguous here (checked above), so the byte walk never
         * breaks early and both return the same floored score. */
        int max_sc_proof = ungapped_walk_score_mis(mis, N, h0, a, b);
        int64_t numerator = (int64_t)N * a + h0 - max_sc_proof - o_min;
        int band;
        if (numerator <= 0) {
            // Ungapped-optimal (same "tight_band = 0 sentinel" semantic as
            // walk-derived numerator ≤ 0: let SW run with fallback width).
            // The probe band gets its own marker instead (FP_PROBE_BAND_NUM0).
            band = 0;
        } else if (e_min <= 0) {
            band = default_w;
        } else {
            band = (int)((numerator + e_min - 1) / e_min);
            // The band proof only excludes diagonal offsets >= band. When the
            // proven band exceeds default_w, clamping to default_w would falsely
            // certify that a width-default_w run is complete, letting the
            // certified probe rung or the --adaptive-band stop skip the wider band
            // a gapped alignment in the unproven window (default_w, band)
            // genuinely needs. Emit the tight_band = 0 fallback sentinel instead,
            // so no tight_band consumer acts on the unproven band.
            if (band > default_w) band = 0;
        }
        *out_probe_band = (numerator <= 0) ? FP_PROBE_BAND_NUM0 : band;
        /* Only a pair within FP_TIGHT_MAX carries a tight_band (see the define);
         * a longer pair that is not a HIT falls back with tight_band unwritten and
         * only the probe band set. */
        if (N > FP_TIGHT_MAX) return FP_STATUS_FALLBACK;
        *out_tight_band = band;
        // Outputs unused on TIGHT; set sane values for any future caller.
        *out_score  = max_sc_proof;
        *out_qle    = 0;
        *out_gscore = 0;
        *out_gtle   = N;
        return FP_STATUS_TIGHT;
    }

    // HIT candidate: total_mis <= x_threshold. Guard E2 (HIT envelope above):
    // z-drop cannot fire. On the diagonal the drop below the running record is
    // at most b*total_mis (the record, then every mismatch), and the kernel
    // breaks on `max - m > zdrop` with a zero diagonal distance, so
    // b*total_mis <= zdrop rules the break out; zdrop <= 0 disables it. With
    // -d 3 at default scoring one mismatch (drop 4) truncated the kernel's
    // extension where the walk went on to a higher score. A no-op at the
    // default -d 100 (b*X = 4).
    if (zdrop > 0 && (int64_t)b * total_mis > zdrop) return FP_STATUS_FALLBACK;

    // Closed-form fast path: total_mis == 0 (perfect-match HIT).
    //
    // With no mismatches the scalar walk below is deterministic:
    //   cur starts at h0 and only increases (+a per iter), so it never
    //   touches the `cur == 0` early-skip after the first iteration.
    //   max_sc rises to h0 + N*a; max_i ends at N (every step is a strict
    //   increase, so every step sets a new record).
    //
    // The h0 > 0 guard preserves bit-identicality with the loop: when
    // h0 == 0 the loop's `if (cur == 0) continue` inhibits all updates,
    // leaving max_sc = 0 / max_i = 0; the closed form would instead
    // compute max_sc = N*a, breaking parity. h0 == 0 is pathological in
    // practice (caller passes a seed score) but the guard is a single
    // compare and free.
    if (total_mis == 0 && h0 > 0) {
        int score = h0 + N * a;
        *out_score      = score;
        *out_qle        = N;
        *out_gscore     = score;
        *out_gtle       = N;
        *out_tight_band = 0;   // unused on HIT (SW skipped)
        return FP_STATUS_HIT;
    }

    // HIT: run the scalar walk for precise qle / gscore / max_sc.
    //
    // MAIN_CODE* local-SW semantics: once cur==0 in the ungapped path it
    // stays 0 (no e/f restart); the kernel's all-zero-row break fires on the
    // same row (HIT envelope, E3).
    //
    // Tie-break: strict, earliest position (see ungapped_walk_mis_perbase):
    // the kernels' cross-row record test is `m > max`.
    int cur, max_sc, max_i;
    ungapped_walk_mis(mis, N, h0, a, b, &max_sc, &max_i, &cur);

    *out_score      = max_sc;
    *out_qle        = max_i;
    *out_gscore     = cur;
    *out_gtle       = N;
    *out_tight_band = 0;   // unused on HIT (SW skipped)
    return FP_STATUS_HIT;
}

/* The HIT / TIGHT / FALLBACK analysis without the probe band (unchanged contract:
 * a non-HIT pair longer than FP_TIGHT_MAX is FP_STATUS_FALLBACK). */
static inline int ungapped_analyze(const uint8_t *qs, const uint8_t *rs, int N,
                                    int h0, int a, int b,
                                    int o_min, int e_min,
                                    int x_threshold, int default_w, int zdrop,
                                    int *out_score, int *out_qle,
                                    int *out_gscore, int *out_gtle,
                                    int *out_tight_band)
{
    int probe_band;
    return ungapped_analyze_pb(qs, rs, N, h0, a, b, o_min, e_min, x_threshold, default_w,
                               zdrop, out_score, out_qle, out_gscore, out_gtle,
                               out_tight_band, &probe_band);
}

#endif /* BWA_MEM3_UNGAPPED_EXT_H */
