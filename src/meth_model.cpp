/* SPDX-License-Identifier: MIT */

#include "meth_model.h"

#include <string.h>

void meth_fill_mats(const int8_t *mat, int a, const meth_opt_t *m,
                    int8_t ot[25], int8_t ob[25], int8_t ot7[49], int8_t ob7[49])
{
    memcpy(ot, mat, 25);
    memcpy(ob, mat, 25);
    /* Conversion cell: +a (rewarded) for COLLAPSED/GENOMIC, 0 (tolerated but not
     * rewarded) for NEUTRAL. See enum mem_meth_scoring for the rationale. */
    int8_t conv = (m->meth_scoring == MEM_METH_SCORING_NEUTRAL) ? 0 : (int8_t)a;
    ot[1 * 5 + 3] = conv;   /* OT: ref C / read T (C→T conversion)   */
    ob[2 * 5 + 0] = conv;   /* OB: ref G / read A (G→A conversion)   */
    if (m->meth_scoring == MEM_METH_SCORING_COLLAPSED) {
        /* bwameth-compatible: free the MIRROR cell too so C/T (and G/A) are
         * mutually interchangeable (collapsed 3-letter space). Two freed cells ⇒
         * bandedSWA general path, not the rank-1 fast path. Loses variant vs.
         * conversion discrimination; reproduces bwameth placement. */
        ot[3 * 5 + 1] = (int8_t)a;   /* OT: ref T / read C → match */
        ob[0 * 5 + 2] = (int8_t)a;   /* OB: ref A / read G → match */
    }
    /* The 7-code matrices: rows and columns 0..4 copy mat; rows/columns 5/6
     * copy those of C/G; the same conversion value on the CpG rows only. */
    for (int r = 0; r < METH_M; ++r) {
        for (int c = 0; c < METH_M; ++c) {
            int8_t v = mat[meth_code_base((uint8_t)r) * 5 + meth_code_base((uint8_t)c)];
            ot7[r * METH_M + c] = v;
            ob7[r * METH_M + c] = v;
        }
    }
    ot7[METH_C5 * METH_M + METH_T] = conv;   /* OT: ref CpG C / read T */
    ob7[METH_G6 * METH_M + METH_A] = conv;   /* OB: ref CpG G / read A */
}

void meth_unlabel(uint8_t *win, int64_t len)
{
    for (int64_t i = 0; i < len; ++i) win[i] = meth_code_base(win[i]);
}

namespace {

/* Frame geometry of one window. Frame index k (k may be -1 or len, the two
 * outside neighbours) is forward base rb + k on the forward strand and
 * fbase0 - k on the reverse strand, where it reads as the complement. */
struct frame_t {
    int     rev;
    int64_t rb;       /* forward strand: forward coordinate of frame index 0 */
    int64_t fbase0;   /* reverse strand: forward coordinate of frame index 0 */
    int64_t len;
};

inline int64_t frame_to_fwd(const frame_t &f, int64_t k)
{
    return f.rev ? f.fbase0 - k : f.rb + k;
}

inline int64_t fwd_to_frame(const frame_t &f, int64_t p)
{
    return f.rev ? f.fbase0 - p : p - f.rb;
}

struct unlabel_ctx {
    const frame_t *f;
    uint8_t       *win;
};

/* An ambs run [st, en) (forward coordinates): none of its bases, nor the
 * window bases they would pair with, is a CpG. A label at k-1 (C5) depends
 * only on base k, and one at k+1 (G6) only on base k, so undoing those three
 * is exact. */
int unlabel_amb_visit(int64_t st, int64_t en, void *vctx)
{
    unlabel_ctx *c = (unlabel_ctx *)vctx;
    const int64_t len = c->f->len;
    for (int64_t p = st; p < en; ++p) {
        int64_t k = fwd_to_frame(*c->f, p);
        if (k >= 0 && k < len) c->win[k] = meth_code_base(c->win[k]);
        if (k - 1 >= 0 && k - 1 < len && c->win[k - 1] == METH_C5) c->win[k - 1] = METH_C;
        if (k + 1 >= 0 && k + 1 < len && c->win[k + 1] == METH_G6) c->win[k + 1] = METH_G;
    }
    return 0;
}

/* The labeller over one run w[0, n) of window codes, given the plain frame
 * bases just before (pb) and after (nb) it, -1 for none. With b(c) the plain
 * base of a code (meth_code_base), position i becomes C5 when b(w[i]) = C and
 * b(w[i + 1]) = G, G6 when b(w[i]) = G and b(w[i - 1]) = C, and is otherwise
 * left as it is (a label from an earlier call included). As
 * b(c) = C exactly for c in {1, 5} and b(c) = G exactly for c in {2, 6},
 * "b(c) = C" is (c & ~4) == 1 and "b(c) = G" is (c & ~4) == 2, and both new
 * labels are c | 4, so the output is c | 4 * (C & nextG | G & prevC), with
 * every test on the input codes. Labels keep b(c), so a neighbour read after
 * it was labelled gives the same answer: the run may be labelled in place, in
 * any order. */
inline unsigned lab_is(uint8_t c, unsigned b) { return (unsigned)((c & 0xfb) == b); }

void label_run_scalar(uint8_t *w, int64_t n, int pb, int nb)
{
    if (n <= 0) return;
    unsigned pc = pb == METH_C;
    for (int64_t i = 0; i + 1 < n; ++i) {
        const uint8_t c = w[i];
        const unsigned isc = lab_is(c, METH_C);
        const unsigned m = (isc & lab_is(w[i + 1], METH_G)) | (lab_is(c, METH_G) & pc);
        w[i] = (uint8_t)(c | (m << 2));
        pc = isc;
    }
    const uint8_t c = w[n - 1];
    const unsigned m = (lab_is(c, METH_C) & (unsigned)(nb == METH_G)) | (lab_is(c, METH_G) & pc);
    w[n - 1] = (uint8_t)(c | (m << 2));
}

/* The vector forms: blocks of W codes, the next codes by an unaligned load one
 * byte on (never a byte this loop already stored), the previous ones by
 * shifting the last block's C mask in. The last 1..W codes go through a
 * zero-padded copy whose byte r stands for nb (a 0 is not a G). SAB, for the
 * unit test's sabotage control only, drops the C carried across blocks. */
#if defined(__aarch64__)
#include <arm_neon.h>
#define METH_LAB_VEC 1
#define METH_LAB_TGT

template <bool SAB>
inline uint8x16_t lab_block16(uint8x16_t v, uint8x16_t x, uint8x16_t &prevc)
{
    const uint8x16_t k = vdupq_n_u8(0xfb);
    const uint8x16_t vb = vandq_u8(v, k);
    const uint8x16_t isc = vceqq_u8(vb, vdupq_n_u8(METH_C));
    const uint8x16_t isg = vceqq_u8(vb, vdupq_n_u8(METH_G));
    const uint8x16_t ng = vceqq_u8(vandq_u8(x, k), vdupq_n_u8(METH_G));
    const uint8x16_t pc = vextq_u8(SAB ? vdupq_n_u8(0) : prevc, isc, 15);
    const uint8x16_t m = vorrq_u8(vandq_u8(isc, ng), vandq_u8(isg, pc));
    prevc = isc;
    return vorrq_u8(v, vandq_u8(m, vdupq_n_u8(4)));
}

template <bool SAB>
void label_run_vec(uint8_t *w, int64_t n, int pb, int nb)
{
    if (n <= 0) return;
    uint8x16_t prevc = vsetq_lane_u8(pb == METH_C ? 0xff : 0, vdupq_n_u8(0), 15);
    int64_t i = 0;
    for (; i + 16 < n; i += 16)
        vst1q_u8(w + i, lab_block16<SAB>(vld1q_u8(w + i), vld1q_u8(w + i + 1), prevc));
    const int64_t r = n - i;   /* 1..16 */
    alignas(16) uint8_t t[32] = {0};
    memcpy(t, w + i, (size_t)r);
    t[r] = nb == METH_G ? METH_G : 0;
    vst1q_u8(t, lab_block16<SAB>(vld1q_u8(t), vld1q_u8(t + 1), prevc));
    memcpy(w + i, t, (size_t)r);
}

#elif defined(__AVX2__) || ((defined(__x86_64__) || defined(__i386__)) && (defined(__clang__) || defined(__GNUC__)))
/* x86: the avx2 baseline (libbwa, which the avx512bw tier also runs) compiles
 * these as they are; a TU built below it (the sse4.1 libbwa `make test`
 * links) builds them as target("avx2") functions and dispatches on the CPU,
 * so the unit test exercises the code the aligner runs. */
#include <immintrin.h>
#define METH_LAB_VEC 1
#if defined(__AVX2__)
#define METH_LAB_TGT
#else
#define METH_LAB_TGT __attribute__((target("avx2")))
#define METH_LAB_RUNTIME 1
#endif

template <bool SAB>
METH_LAB_TGT inline __m256i lab_block32(__m256i v, __m256i x, __m256i &prevc)
{
    const __m256i k = _mm256_set1_epi8((char)0xfb);
    const __m256i vb = _mm256_and_si256(v, k);
    const __m256i isc = _mm256_cmpeq_epi8(vb, _mm256_set1_epi8(METH_C));
    const __m256i isg = _mm256_cmpeq_epi8(vb, _mm256_set1_epi8(METH_G));
    const __m256i ng = _mm256_cmpeq_epi8(_mm256_and_si256(x, k), _mm256_set1_epi8(METH_G));
    /* pc[j] = isc[j - 1], pc[0] = prevc[31]: [prevc.hi, isc.lo] then alignr per lane. */
    const __m256i t = _mm256_permute2x128_si256(SAB ? _mm256_setzero_si256() : prevc, isc, 0x21);
    const __m256i pc = _mm256_alignr_epi8(isc, t, 15);
    const __m256i m = _mm256_or_si256(_mm256_and_si256(isc, ng), _mm256_and_si256(isg, pc));
    prevc = isc;
    return _mm256_or_si256(v, _mm256_and_si256(m, _mm256_set1_epi8(4)));
}

template <bool SAB>
METH_LAB_TGT void label_run_vec(uint8_t *w, int64_t n, int pb, int nb)
{
    if (n <= 0) return;
    __m256i prevc = _mm256_setr_epi64x(0, 0, 0, pb == METH_C ? (int64_t)0xff00000000000000ULL : 0);
    int64_t i = 0;
    for (; i + 32 < n; i += 32)
        _mm256_storeu_si256((__m256i *)(w + i),
                            lab_block32<SAB>(_mm256_loadu_si256((const __m256i *)(w + i)),
                                             _mm256_loadu_si256((const __m256i *)(w + i + 1)), prevc));
    const int64_t r = n - i;   /* 1..32 */
    alignas(32) uint8_t t[64] = {0};
    memcpy(t, w + i, (size_t)r);
    t[r] = nb == METH_G ? METH_G : 0;
    _mm256_store_si256((__m256i *)t, lab_block32<SAB>(_mm256_load_si256((const __m256i *)t),
                                                      _mm256_loadu_si256((const __m256i *)(t + 1)), prevc));
    memcpy(w + i, t, (size_t)r);
}
#endif

#ifdef METH_LAB_RUNTIME
bool label_vec_ok()
{
    static const bool ok = __builtin_cpu_supports("avx2");
    return ok;
}
#else
inline bool label_vec_ok() { return true; }
#endif

/* Returns 1 when the vector form ran, 0 for the scalar one (for the test hook). */
inline int meth_label_run(uint8_t *w, int64_t n, int pb, int nb)
{
#ifdef METH_LAB_VEC
    if (label_vec_ok()) { label_run_vec<false>(w, n, pb, nb); return 1; }
#endif
    label_run_scalar(w, n, pb, nb);
    return 0;
}

}  // namespace

int meth_label_run_test(uint8_t *w, int64_t n, int pb, int nb, int path)
{
    if (path == 0) { label_run_scalar(w, n, pb, nb); return 0; }
    if (path == 1) return meth_label_run(w, n, pb, nb);
#ifdef METH_LAB_VEC
    if (label_vec_ok()) { label_run_vec<true>(w, n, pb, nb); return 0; }
#endif
    return -1;
}

void meth_label_cpg(uint8_t *win, int64_t len, int64_t rb, int rid,
                    const bntseq_t *bns, const uint8_t *pac)
{
    if (win == NULL || len <= 0 || bns == NULL || pac == NULL) return;
    if (rid < 0 || rid >= bns->n_seqs) return;
    const int64_t l_pac = bns->l_pac;
    frame_t f;
    f.rev    = rb >= l_pac;
    f.rb     = rb;
    f.fbase0 = (l_pac << 1) - 1 - rb;
    f.len    = len;

    /* Contig rid as a half-open range [klo, khi) of frame indices. */
    const int64_t off = bns->anns[rid].offset, end = off + bns->anns[rid].len;
    const int64_t klo = f.rev ? f.fbase0 - end + 1 : off - rb;
    const int64_t khi = f.rev ? f.fbase0 - off + 1 : end - rb;
    const int64_t lo = klo > 0 ? klo : 0, hi = khi < len ? khi : len;
    if (lo >= hi) return;

    /* Frame base at k in [lo-1, hi], or -1 outside the contig. Inside the
     * window it is the window's own code; outside, the pac base in frame. */
    auto base_at = [&](int64_t k) -> int {
        if (k < klo || k >= khi) return -1;
        if (k >= 0 && k < len) return meth_code_base(win[k]);
        int b = (int)_get_pac(pac, frame_to_fwd(f, k));
        return f.rev ? 3 - b : b;
    };

    /* Inside [lo, hi) every neighbour is a window code; only the two outside
     * ones come from base_at (neither reads win: lo - 1 and hi are outside
     * the contig or outside the window). */
    meth_label_run(win + lo, hi - lo, base_at(lo - 1), base_at(hi));

    /* Undo every label an ambs run touches: frame indices [lo-1, hi], clipped
     * to the contig, as a forward range. */
    int64_t k0 = lo - 1 > klo ? lo - 1 : klo;
    int64_t k1 = hi + 1 < khi ? hi + 1 : khi;   /* exclusive */
    int64_t p0 = frame_to_fwd(f, k0), p1 = frame_to_fwd(f, k1 - 1);
    if (p0 > p1) { int64_t t = p0; p0 = p1; p1 = t; }
    unlabel_ctx ctx = { &f, win };
    bns_iter_ambi(bns, p0, (int)(p1 - p0 + 1), unlabel_amb_visit, &ctx);
}
