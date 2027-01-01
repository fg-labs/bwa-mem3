/* score2 of one 8-bit rescue job whose score and end row are known (a pending lazy score2).
 *
 * ksw_align2 gives it too, but its striped rows wait on the F chain and the lazy-F passes. Here the
 * same matrix is filled by antidiagonals, where no cell depends on another of its vector, and only
 * the row maxima are kept, which ksw_u8's b[] rule turns into score2 as each row completes. The
 * query is padded to 16 columns that score 0 as in ksw_u8: a score carried through them reaches the
 * maxima of later rows. Only aarch64 rescues call it: it is
 * not timed on x86, where only its unit test runs it (SSE4.1 is the x86 floor, so no tier dispatch).
 * Overview and gates: docs/src/developer-guide/rescue-banding.md. */
#ifndef BWA_MEM3_RESCUE_SCORE2_H
#define BWA_MEM3_RESCUE_SCORE2_H

#include <stdint.h>
#include <string.h>
#include <algorithm>
#include <vector>
#if defined(__ARM_NEON) || defined(__aarch64__)
#include "simd_compat.h"
/* _mm_shuffle_epi8 without its index mask: every index used here is below 16 or above 127. */
#define RESCUE_SCORE2_LOOKUP(t, i) vreinterpretq_s64_s8(vqtbl1q_s8(vreinterpretq_s8_s64(t), vreinterpretq_u8_s64(i)))
#else
#include <smmintrin.h>
#define RESCUE_SCORE2_LOOKUP(t, i) _mm_shuffle_epi8(t, i)
#endif
#include "utils.h"

static const int RESCUE_SCORE2_NA = INT32_MIN;

/* The job's score2 (-1: none), or RESCUE_SCORE2_NA where this kernel does not apply: an N in either
 * sequence, more than 256 columns, or a penalty past int8. score and te must be the job's exact
 * score and end row, and the job one that ksw_u8 scores without saturating. */
static inline int rescue_score2_wave(const uint8_t *query, int qlen, const uint8_t *target, int tlen,
                                     int a, int b, int o_del, int e_del, int o_ins, int e_ins,
                                     int minsc, int score, int te)
{
    const int nv = (qlen + 15) >> 4, Q = nv * 16;
    if (nv < 1 || nv > 16 || tlen < 1 || a < 1 || a > 127 || b < 0 || b > 127 || o_del < 0 || e_del < 0
        || o_ins < 0 || e_ins < 0 || (int64_t)o_del + e_del > 127 || (int64_t)o_ins + e_ins > 127)
        return RESCUE_SCORE2_NA;
    /* The target reversed, Q bytes before it (rows past the end: what they hold is never read back)
     * and Q after it (rows before the first: code 8, a mismatch with every base). */
    static thread_local std::vector<uint8_t> buf;
    if (buf.size() < (size_t)tlen + 2 * Q) buf.resize((size_t)tlen + 2 * Q);
    uint8_t *rev = buf.data() + Q, any = 0;
    for (int i = 0; i < tlen; ++i) any |= rev[tlen - 1 - i] = target[i];
    for (int j = 0; j < qlen; ++j) any |= query[j];
    if (any > 3) return RESCUE_SCORE2_NA;
    memset(buf.data(), 8, Q);
    memset(rev + tlen, 8, Q);

    /* Scores are held as int8 less 128: one saturating add per cell, which clamps at 0. h holds the
     * last two antidiagonals, e and f what the next one reads, r the maximum so far of the row each
     * lane is in. st[0] stays 0: it is the first column's left neighbour. */
    struct col_t { __m128i q, h[2], e, f, r; } st[17];
    const __m128i zero = _mm_set1_epi8(-128);
    alignas(16) uint8_t qp[256];
    memset(qp, 0x80, Q);   // a pad column looks up 0
    memcpy(qp, query, qlen);
    for (int v = 0; v <= nv; ++v) {
        st[v].q = v ? _mm_load_si128((const __m128i *)(qp + 16 * (v - 1))) : zero;
        st[v].h[0] = st[v].h[1] = st[v].e = st[v].f = st[v].r = zero;
    }
    const __m128i tbl = _mm_setr_epi8(a, -b, -b, -b, 0, 0, 0, 0, -b, -b, -b, -b, 0, 0, 0, 0);
    const __m128i oe_del = _mm_set1_epi8(o_del + e_del), ed = _mm_set1_epi8(e_del);
    const __m128i oe_ins = _mm_set1_epi8(o_ins + e_ins), ei = _mm_set1_epi8(e_ins);

    const int zone = (score + a - 1) / a;
    int s2 = -1, b_score = -1, b_row = -2, top = 0, top_row = -1;
    auto flush = [&]() {
        if (b_row >= 0 && (b_row < te - zone || b_row > te + zone) && b_score > s2) s2 = b_score;
    };
    for (int d = 0; d < tlen + Q - 1; ++d) {
        /* Only the vectors holding a row in [0, tlen), from the last column down, so that a vector's
         * left neighbour still holds the previous antidiagonals. */
        const int hi = std::min(nv - 1, d >> 4), lo = d - 15 >= tlen ? (d + 1 - tlen) >> 4 : 0;
        const __m128i *t = (const __m128i *)(rev + tlen - 1 - d) + hi;
        const int k = d & 1;
        col_t *c = st + hi + 1, *const end = st + lo;
        __m128i h2 = c->h[k], f = c->f, r = c->r;
        do {
            const __m128i h2l = c[-1].h[k], fl = c[-1].f, rl = c[-1].r;
            const __m128i s = RESCUE_SCORE2_LOOKUP(tbl, _mm_xor_si128(c->q, _mm_loadu_si128(t)));
            f = _mm_alignr_epi8(f, fl, 15);
            const __m128i h = _mm_max_epi8(_mm_max_epi8(_mm_adds_epi8(_mm_alignr_epi8(h2, h2l, 15), s), c->e), f);
            c->h[k] = h;
            c->e = _mm_max_epi8(_mm_subs_epi8(c->e, ed), _mm_subs_epi8(h, oe_del));
            c->f = _mm_max_epi8(_mm_subs_epi8(f, ei), _mm_subs_epi8(h, oe_ins));
            c->r = _mm_max_epi8(_mm_alignr_epi8(r, rl, 15), h);
            h2 = h2l; f = fl; r = rl;
            --t;
        } while (--c != end);
        const int i = d - (Q - 1);   // the row whose last column this antidiagonal holds
        if (i < 0) continue;
        const int m = (uint8_t)_mm_extract_epi8(st[nv].r, 15) ^ 0x80;
        if (m > top) top = m, top_row = i;
        if (m < minsc) continue;
        if (b_row + 1 != i) {
            flush();
            b_score = m, b_row = i;
        } else if (b_score < m) b_score = m, b_row = i;
    }
    flush();
    /* The banded pass 0 already gave this job's score and end row; the row maxima must agree. */
    xassert(top == score && top_row == te, "lazy score2: the wavefront disagrees with the banded result");
    return s2;
}

#endif
