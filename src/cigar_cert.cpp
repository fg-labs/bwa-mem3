/* SPDX-License-Identifier: MIT */
/*
 * The certified band and the certified diagonal for bwa_gen_cigar4's global DP (moved here from
 * bwa.cpp): bwa_cert_band, the excursion scan behind it in scalar and int16-lane (AVX2, NEON)
 * forms, and the unit-test hooks bwa_global_cert_band, bwa_global_diag_certified and
 * bwa_diag_excursions_test (declared in bwa.h).
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "bwa.h"
#include "cigar_cert.h"
#include "simd_dispatch.h"  /* bwamem3_x86_avx2_usable: the excursion scan's sub-AVX2 gate */
#include "utils.h"          /* xassert */

#if defined(__AVX2__) || ((defined(__x86_64__) || defined(__i386__)) && (defined(__clang__) || defined(__GNUC__)))
#include <immintrin.h>
#elif defined(__aarch64__)
#include <arm_neon.h>
#endif

// The scan's helpers are local to this TU. They are reached through bwa_global_cert_band_m (the
// production path, via bwa_cert_band) and the test hook bwa_diag_excursions_test, both below.
namespace {

enum { BWA_EXC_MAX_V = 16, BWA_EXC_COST_MAX = 1 << 20 };

/* The largest of a matrix's n entries (amax). */
inline int bwa_mat_max(const int8_t *mat, int n)
{
    int amax = mat[0];
    for (int k = 1; k < n; ++k) amax = mat[k] > amax ? mat[k] : amax;
    return amax;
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
 * cells; summed over the whole diagonal that is num - slope (bwa_global_cert_band_m's terms), so num <= slope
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
bool bwa_diag_excursions_scalar(const int8_t *mat, int amax, int o_min, int e_pair, int v,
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

template <int M> inline void bwa_exc_columns(const int8_t *mat, int8_t col[M][16])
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

inline BWA_EXC_TGT __m256i bwa_exc_mask8(__m256i lane, int ll, int lr)
{
    return _mm256_and_si256(_mm256_cmpgt_epi16(lane, _mm256_set1_epi16((int16_t) (7 - ll))),
                            _mm256_cmpgt_epi16(_mm256_set1_epi16((int16_t) (8 + lr)), lane));
}

/* The signed int16 max of x, by the PHMINPOSUW trick x86_hmax16 (rescue_prune_x86.h) also uses;
 * that header is x86-only and heavy to include here for four lines. */
inline BWA_EXC_TGT int bwa_exc_hmax(__m256i x)
{
    const __m128i m = _mm_max_epi16(_mm256_castsi256_si128(x), _mm256_extracti128_si256(x, 1));
    // signed max as an unsigned min: x ^ 0x7fff reverses the signed order into the unsigned one
    const __m128i k = _mm_set1_epi16(0x7fff);
    return (int16_t) (_mm_cvtsi128_si32(_mm_minpos_epu16(_mm_xor_si128(m, k))) ^ 0x7fff);
}

/* v <= 8: lanes 0..7 are diagonals -8..-1 (rseq[k - 8 + i]), lanes 8..15 diagonals +1..+8
 * (rseq[k - 7 + i]); lane i is real when 7 - min(v, k) < i < 8 + min(v, L - 1 - k). */
template <int M, bool SAB>
BWA_EXC_TGT BWA_EXC_NOINLINE bool bwa_diag_excursions_vec8(const int8_t *mat, int amax, int o_min, int e_pair, int v,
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
BWA_EXC_TGT BWA_EXC_NOINLINE bool bwa_diag_excursions_vec16(const int8_t *mat, int amax, int o_min, int e_pair, int v,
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
BWA_EXC_NOINLINE bool bwa_diag_excursions_vec8(const int8_t *mat, int amax, int o_min, int e_pair, int v,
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
BWA_EXC_NOINLINE bool bwa_diag_excursions_vec16(const int8_t *mat, int amax, int o_min, int e_pair, int v,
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
bool bwa_exc_vec_ok()
{
    static const bool ok = bwamem3_x86_avx2_usable();
    return ok;
}
#else
inline bool bwa_exc_vec_ok() { return true; }
#endif

/* Whether the int16 lanes run the scan: a vector form on this CPU and the bound above holds. The
 * dispatch and the test hook share this one predicate. */
inline bool bwa_exc_vec_applies(int o_min, int v)
{
#ifdef BWA_EXC_VEC
    return bwa_exc_vec_ok() && o_min >= 0 && o_min <= BWA_EXC_VEC_OMAX && v >= 1 && v <= BWA_EXC_MAX_V;
#else
    (void) o_min; (void) v;
    return false;
#endif
}

#ifdef BWA_EXC_VEC
/* The vector form for band v: 16 lanes up to v = 8, 32 above. The dispatch and the test hook's
 * vector paths both pick it here. */
template <int M, bool SAB>
inline bool bwa_diag_excursions_vec(const int8_t *mat, int amax, int o_min, int e_pair, int v, int L,
                                    const uint8_t *query, const uint8_t *rseq)
{
    static_assert(M <= 16, "bases index a 16-byte table");
    return v <= 8 ? bwa_diag_excursions_vec8<M, SAB>(mat, amax, o_min, e_pair, v, L, query, rseq)
                  : bwa_diag_excursions_vec16<M, SAB>(mat, amax, o_min, e_pair, v, L, query, rseq);
}
#endif

/* The scan's dispatch: the int16 lanes when the bound above holds, the scalar otherwise. */
template <int M>
bool bwa_diag_excursions_cannot_gain(const int8_t *mat, int amax, int o_min, int e_pair, int v,
                                     int L, const uint8_t *query, const uint8_t *rseq)
{
#ifdef BWA_EXC_VEC
    if (bwa_exc_vec_applies(o_min, v)) return bwa_diag_excursions_vec<M, false>(mat, amax, o_min, e_pair, v, L, query, rseq);
#endif
    return bwa_diag_excursions_scalar<M>(mat, amax, o_min, e_pair, v, L, query, rseq);
}

}  // namespace

/* Test hook (see bwa.h): the scan for alphabet M (5 or 7) by path 0 (scalar), 1 (dispatched),
 * 2 (the vector form with diagonal v dropped, the sabotage control) or 3 (the vector form); -1
 * when paths 2 and 3 have no vector form on this tier or the scoring is outside the vector bound
 * (exactly when the dispatch runs the scalar), and on every path for an M other than 5 or 7, a
 * band v outside 1..BWA_EXC_MAX_V (the scalar scan's lanes), a negative L, o_min or e_pair (no
 * caller passes one: gap costs are non-negative, and a negative e_pair could overflow the I walk),
 * o_min or e_pair above BWA_EXC_COST_MAX (bwa_global_cert_band_m keeps the DP there), or a path
 * outside 0..3. */
int bwa_diag_excursions_test(const int8_t *mat, int M, int o_min, int e_pair, int v, int L,
                             const uint8_t *query, const uint8_t *rseq, int path)
{
    if ((M != 5 && M != 7) || v < 1 || v > BWA_EXC_MAX_V || L < 0 || o_min < 0 || o_min > BWA_EXC_COST_MAX ||
        e_pair < 0 || e_pair > BWA_EXC_COST_MAX || path < 0 || path > 3)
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
        return M == 5 ? bwa_diag_excursions_vec<5, false>(mat, amax, o_min, e_pair, v, L, query, rseq)
                      : bwa_diag_excursions_vec<7, false>(mat, amax, o_min, e_pair, v, L, query, rseq);
    return M == 5 ? bwa_diag_excursions_vec<5, true>(mat, amax, o_min, e_pair, v, L, query, rseq)
                  : bwa_diag_excursions_vec<7, true>(mat, amax, o_min, e_pair, v, L, query, rseq);
#else
    return -1;
#endif
}
#undef BWA_EXC_TGT
#undef BWA_EXC_RUNTIME
#undef BWA_EXC_NOINLINE
#undef BWA_EXC_VEC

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

template <int M>
int bwa_cert_band(const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins, int qlen, const uint8_t *query,
                  int tlen, const uint8_t *rseq, bool *diag_ok)
{
    return bwa_global_cert_band_m<M>(mat, o_del, e_del, o_ins, e_ins, qlen, query, tlen, rseq, diag_ok);
}
// The two alphabets bwa_gen_cigar4 runs: any other M fails to link.
template int bwa_cert_band<5>(const int8_t *, int, int, int, int, int, const uint8_t *, int, const uint8_t *, bool *);
template int bwa_cert_band<7>(const int8_t *, int, int, int, int, int, const uint8_t *, int, const uint8_t *, bool *);
