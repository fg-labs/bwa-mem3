/* AVX-512BW 64-lane banded rescue kernel: rb_dp_wave2 of rescue_band_kernel_x86.h at 64 lanes per
 * group, with the group's SoA build and row-maxima transpose. Built with the AVX-512BW tier's
 * flags (Makefile); see rescue_band_avx512.h for the contract and why it is a TU of its own.
 *
 * The kernel is the AVX2 one with each 32-byte vector widened to 64 bytes and each byte mask to
 * an AVX-512 mask register: the same band coordinates, SoA layout (one byte per lane, 64 lanes
 * per position / row), encodings (query pad 0x80, nonexistent 0xC0, inactive reference row 0x80,
 * H, E and F in the signed domain x - 128 with the cell h = adds_epi8(Hp, PSHUFB(tbl, q ^ r)), the
 * live clamp QL), paired-row steps, te bytes and flush rules. It keeps three rows of H and scans
 * a lane's qe where each of its runs of improving rows ends, for every lane: the AVX2 kernel's
 * H ring and deferred, thresholded scan measured slower at 64 lanes. A run's last row is the
 * lane's best row until a later run beats it, so the last scan reads the same (te, qe) the ring
 * does, and a lane below its thr gets a qe nobody reads (rescue_band_avx512.h). Every other
 * argument for it is in rescue_band_kernel_x86.h and the NEON section of rescue_band.cpp; where
 * an operation differs only in form (a blend by a byte mask becomes a masked move by a mask
 * register), the comment names the AVX2 operation it replaces. Kernels 0
 * and 1 (rb_dp_core) have no 64-lane form: run_jobs runs them at 32 lanes.
 * Overview and gates: docs/src/developer-guide/rescue-banding.md. */
#include "rescue_band_avx512.h"

#if (defined(__x86_64__) || defined(__i386__)) && defined(__AVX512BW__)

#include <immintrin.h>
#include <string.h>
#include <new>
#include "utils.h"          // xassert (its inline helpers are static, so nothing here is shared)
#include "x86_soa_pack.h"   // x86_transpose16x16_u8_x4

namespace {

constexpr int L = RB512_L;
constexpr int PAD = 16;
constexpr uint8_t QPAD = 0x80;
constexpr uint8_t HZ = 0x80;   // the DP's 0 in the signed domain (the AVX2 kernel's RB_HZ)

static inline int imin(int a, int b) { return a < b ? a : b; }
static inline int imax(int a, int b) { return a > b ? a : b; }

/* A grow-only 64-byte-aligned buffer (no std::vector: see rescue_band_avx512.h). Grown buffers
 * are zeroed, as the AVX2 kernel's vectors are. */
struct buf {
    uint8_t *p = nullptr;
    size_t n = 0;
    uint8_t *fit(size_t m)
    {
        if (m > n) {
            const size_t c = (m + 4095) & ~(size_t)4095;
            uint8_t *q = (uint8_t *)_mm_malloc(c, 64);
            xassert(q != nullptr, "out of memory: 64-lane rescue band buffer");
            memset(q, 0, c);
            _mm_free(p);
            p = q;
            n = c;
        }
        return p;
    }
    ~buf() { _mm_free(p); }
};

struct work {
    buf A, QL, REF, H, E, R, ST, RL;
    alignas(64) uint16_t te[L];
    alignas(64) uint8_t gmax[L];
    alignas(64) uint8_t target[L];
    alignas(64) uint8_t kb_chunk[L], kb_off[L];
    alignas(16) int8_t tbl[16];
    uint8_t oe_del, e_del, oe_ins, e_ins;
    void set_scoring(const rb512_scoring &s)
    {
        memcpy(tbl, s.tbl, 16);
        oe_del = s.oe_del; e_del = s.e_del; oe_ins = s.oe_ins; e_ins = s.e_ins;
    }
};

typedef __m512i V;
typedef __mmask64 M;

static inline V ld(const uint8_t *p) { return _mm512_loadu_si512((const void *)p); }
static inline void st(uint8_t *p, V v) { _mm512_storeu_si512((void *)p, v); }
static inline V b1(int x) { return _mm512_set1_epi8((char)(uint8_t)x); }
/* A signed-domain vector back to the unsigned DP value (and a target into the signed domain). */
static inline V flip(V v) { return _mm512_xor_si512(v, b1(HZ)); }
/* every lane's gmax has reached its target (both in the signed domain) */
static inline bool all_ge(V gmax, V tgt) { return _mm512_cmpge_epi8_mask(gmax, tgt) == ~(M)0; }
/* lanes whose code has bit 7 clear (AVX2: cmpgt_epi8(x, -1)) */
static inline M real(V x) { return ~_mm512_movepi8_mask(x); }

/* The kernels' scoring constants for form SC (rb_consts of the AVX2 kernel). */
template <int SC>
struct consts {
    V tbl, vOI, vEI, vOD, vED;
    explicit consts(const work &w)
    {
        const __m128i t = SC == RB512_SC_DFLT ? _mm_setr_epi8(1, -4, -4, -4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1)
                                           : _mm_load_si128((const __m128i *)w.tbl);
        tbl = _mm512_broadcast_i32x4(t);
        vOI = b1(SC == RB512_SC_DFLT ? 7 : w.oe_ins);
        vEI = b1(SC == RB512_SC_DFLT ? 1 : w.e_ins);
        vOD = SC == RB512_SC_GEN ? b1(w.oe_del) : vOI;
        vED = SC == RB512_SC_GEN ? b1(w.e_del) : vEI;
    }
};

/* sat(Hp + score(q, r)) in the signed domain (rb_hs of the AVX2 kernel) */
static inline V hs(V hp, V q, V rref, V tbl)
{
    return _mm512_adds_epi8(hp, _mm512_shuffle_epi8(tbl, _mm512_xor_si512(q, rref)));
}

/* QL[p] = the live clamp of A[p] (rb_build_ql of the AVX2 kernel: 0x7F unless the query code is
 * 0xC0, nonexistent, 0x80 there) for p in [0, P). */
static inline void build_ql(const uint8_t *A, uint8_t *QL, int P)
{
    const V c0 = b1(0xC0), x7f = b1(0x7F), x80 = b1(0x80);
    for (int p = 0; p < P; p++)
        st(QL + (size_t)p * L, _mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(ld(A + (size_t)p * L), c0), x7f, x80));
}

/* ST holds L lane-major rows of stride `stride` (a multiple of 16); write n * L interleaved bytes
 * (position-major, lane-minor) to dst: per 16 positions, register l holds lanes l, l + 16, l + 32,
 * l + 48 in its four 128-bit blocks, and the four-group transpose makes register t the 64-byte row
 * of position t. */
static inline void transpose_to(const uint8_t *ST, int stride, int n, uint8_t *dst)
{
    V r[16];
    for (int p = 0; p < n; p += 16) {
        for (int l = 0; l < 16; l++) {
            const uint8_t *s = ST + (size_t)l * stride + p;
            const size_t g = (size_t)16 * stride;
            const __m256i lo = _mm256_setr_m128i(_mm_loadu_si128((const __m128i *)s),
                                                 _mm_loadu_si128((const __m128i *)(s + g)));
            const __m256i hi = _mm256_setr_m128i(_mm_loadu_si128((const __m128i *)(s + 2 * g)),
                                                 _mm_loadu_si128((const __m128i *)(s + 3 * g)));
            r[l] = _mm512_inserti64x4(_mm512_castsi256_si512(lo), hi, 1);
        }
        x86_transpose16x16_u8_x4(r);
        const int m = imin(16, n - p);
        for (int t = 0; t < m; t++) st(dst + (size_t)(p + t) * L, r[t]);
    }
}

/* R (NR rows of L interleaved row maxima) back to lane-major: lane l's rows at RL + l * rls, then
 * zeroed past its own nrows[l] up to rls (rb_rows_to_lane_major of the AVX2 kernel). */
static inline void rows_to_lane_major(const uint8_t *R, int NR, int nl, const int *nrows, uint8_t *RL, int rls)
{
    V r[16];
    for (int p = 0; p < NR; p += 16) {
        for (int t = 0; t < 16; t++) r[t] = ld(R + (size_t)(p + t) * L);
        x86_transpose16x16_u8_x4(r);
        for (int l = 0; l < nl; l++) {
            const V x = r[l & 15];
            __m128i v;
            switch (l >> 4) {
            case 0: v = _mm512_extracti32x4_epi32(x, 0); break;
            case 1: v = _mm512_extracti32x4_epi32(x, 1); break;
            case 2: v = _mm512_extracti32x4_epi32(x, 2); break;
            default: v = _mm512_extracti32x4_epi32(x, 3); break;
            }
            _mm_storeu_si128((__m128i *)(RL + (size_t)l * rls + p), v);
        }
    }
    for (int l = 0; l < nl; l++) memset(RL + (size_t)l * rls + nrows[l], 0, rls - nrows[l]);
}

/* rb_qe_scan of the AVX2 kernel at 64 lanes: each lane's last band index holding gmax, one masked
 * move per cell (AVX2: a blend by the compare), two cells sharing one position vector. */
static inline void qe_scan(work &w, const uint8_t *Hrow, int row, int W, int omax, int ominq, M msk, V gmax)
{
    const int khi = imin(W - 1, row + omax), klo = imax(0, row + ominq);
    const V v2 = b1(2), one = b1(1), zero = _mm512_setzero_si512();
    V chunk = ld(w.kb_chunk), off = ld(w.kb_off);
    for (int k0 = klo, c = klo / 255; k0 <= khi; k0 = (c + 1) * 255, c++) {
        const int k1 = imin(khi, c * 255 + 254);
        V m0 = zero, m1 = zero;
        V kv = b1(k0 - c * 255 + 1);
        const uint8_t *hp = Hrow + (size_t)k0 * L;
        int k = k0;
        for (; k + 1 <= k1; k += 2, hp += 2 * L, kv = _mm512_add_epi8(kv, v2)) {
            m0 = _mm512_mask_mov_epi8(m0, _mm512_cmpeq_epi8_mask(ld(hp), gmax), kv);
            m1 = _mm512_mask_mov_epi8(m1, _mm512_cmpeq_epi8_mask(ld(hp + L), gmax), kv);
        }
        if (k <= k1) m0 = _mm512_mask_mov_epi8(m0, _mm512_cmpeq_epi8_mask(ld(hp), gmax), kv);
        // m1 holds an odd-slot position less one (at most 254): add the one back where set
        const V mm = _mm512_max_epu8(m0, _mm512_mask_add_epi8(m1, _mm512_test_epi8_mask(m1, m1), m1, one));
        const M none = _mm512_cmpeq_epi8_mask(mm, zero);
        off = _mm512_mask_blend_epi8(none, mm, off);
        chunk = _mm512_mask_blend_epi8(none, b1(c), chunk);
    }
    st(w.kb_chunk, _mm512_mask_mov_epi8(ld(w.kb_chunk), msk, chunk));
    st(w.kb_off, _mm512_mask_mov_epi8(ld(w.kb_off), msk, off));
}

/* rb_dp_wave2_pass of the AVX2 kernel at 64 lanes (see there and the NEON section for the pairing,
 * te and flush arguments). */
template <int SC, bool EARLY>
static long wave2_pass(work &w, int W, int NR, int omax, int ominq, int omaskq)
{
    constexpr bool early = EARLY;
    constexpr bool Sym = SC != RB512_SC_GEN;
    long computed = 0;
    const consts<SC> K(w);
    const V tbl = K.tbl, vOI = K.vOI, vEI = K.vEI, vOD = K.vOD, vED = K.vED, hz = b1(HZ);
    uint8_t *Hp = w.H.p, *Ha = Hp + (size_t)W * L, *Hb = Hp + (size_t)W * 2 * L, *E = w.E.p;
    const uint8_t *A = w.A.p, *QL = w.QL.p, *REF = w.REF.p;
    uint8_t *Rout = w.R.p;
    memset(Hp, HZ, (size_t)W * 3 * L);
    memset(E, HZ, (size_t)(W + 2) * L);
    V gmax = hz;
    M pend = 0;
    const V tgt = flip(ld(w.target));
    int rlast = NR - 1;
    /* te, the last row a lane improved on, as its low and high bytes */
    V te_lo8 = _mm512_setzero_si512(), te_hi8 = _mm512_setzero_si512();
    auto set_te = [&](M m, int row) {
        te_lo8 = _mm512_mask_mov_epi8(te_lo8, m, b1(row & 255));
        if (row >= 256) te_hi8 = _mm512_mask_mov_epi8(te_hi8, m, b1(row >> 8));
    };
    auto flush_run = [&](M m, int row, const uint8_t *Hrow, V g) {
        if (!early) set_te(m, row);
        qe_scan(w, Hrow, row, W, omax, ominq, m, g);
    };
    auto row_update = [&](int row, V rmax, V rref) -> M {
        st(Rout + (size_t)row * L, flip(rmax));
        const M imp = _mm512_mask_cmpgt_epi8_mask(real(rref), rmax, gmax);
        M flush = pend & ~imp;
        if (early) flush &= _mm512_cmpeq_epi8_mask(gmax, tgt);
        gmax = _mm512_mask_mov_epi8(gmax, imp, rmax);
        if (early) set_te(imp, row);
        pend = imp;
        rlast = row;
        return flush;
    };
    /* constants captured by value, as in the AVX2 kernel */
    auto single_row = [&, tbl, vOI, vEI, vOD, vED, hz](int r) -> bool {
        const V rref = ld(REF + (size_t)r * L);
        V f = hz, rmax = hz;
        const int khi = imin(W - 1, r + omax), klo = imax(0, r + ominq);
        computed += khi >= klo ? khi - klo + 1 : 0;
        const size_t p0 = (size_t)(r + (W - 1 - khi)) * L;
        const uint8_t *ap = A + p0, *qp = QL + p0;
        const int kun = imax(klo, r + omaskq);
        for (int k = khi; k >= klo; k--, ap += L, qp += L) {
            const V e = ld(E + (size_t)k * L);
            const V h0 = _mm512_max_epi8(hs(ld(Hp + (size_t)k * L), ld(ap), rref, tbl), e);
            st(Ha + (size_t)k * L, _mm512_max_epi8(h0, f));
            rmax = _mm512_max_epi8(rmax, k >= kun ? h0 : _mm512_min_epi8(h0, ld(qp)));
            const V h07 = _mm512_subs_epi8(h0, vOI), hd = Sym ? h07 : _mm512_subs_epi8(h0, vOD);
            st(E + (size_t)(k + 1) * L, _mm512_max_epi8(hd, _mm512_subs_epi8(e, vED)));
            f = _mm512_max_epi8(h07, _mm512_subs_epi8(f, vEI));
        }
        const M flush = row_update(r, rmax, rref);
        if (flush) flush_run(flush, r - 1, Hp, gmax);
        uint8_t *t = Hp; Hp = Ha; Ha = t;
        return early && all_ge(gmax, tgt);
    };
    int r = 0;
    bool stop = false;
    for (; !stop && r + 1 < NR; r += 2) {
        const int khi_a = imin(W - 1, r + omax), klo_a = imax(0, r + ominq);
        const int khi_b = imin(W - 1, r + 1 + omax), klo_b = imax(0, r + 1 + ominq);
        if (khi_a < klo_a || khi_b < klo_b) { stop = single_row(r) || single_row(r + 1); continue; }
        const V rref_a = ld(REF + (size_t)r * L), rref_b = ld(REF + (size_t)(r + 1) * L);
        V fa = hz, fb = hz, rmax_a = hz, rmax_b = hz;
        V diag = hz;   // H of (r, k + 1); the DP's 0 above row r's range, never written
        const int kun_a = imax(klo_a, r + omaskq), kun_b = imax(klo_b, r + 1 + omaskq);
        const int kun = imax(kun_a, kun_b - 1);   // both cells of a step unmasked iff k >= kun
        const size_t p0 = (size_t)(r + (W - 1 - khi_a)) * L;
        const uint8_t *ap = A + p0, *qp = QL + p0;
        int k = khi_a;
        if (khi_a == W - 1) {   // (r, W - 1) alone: its partner (r + 1, W) does not exist
            const V e = ld(E + (size_t)k * L);
            const V h0 = _mm512_max_epi8(hs(ld(Hp + (size_t)k * L), ld(ap), rref_a, tbl), e);
            diag = _mm512_max_epi8(h0, fa);
            st(Ha + (size_t)k * L, diag);
            rmax_a = k >= kun_a ? h0 : _mm512_min_epi8(h0, ld(qp));
            fa = _mm512_subs_epi8(h0, vOI);
            k--; ap += L; qp += L;
        }
#define RB512_W2_STEP(MASK)                                                                    \
        {                                                                                      \
            const V q = ld(ap), e = ld(E + (size_t)k * L);                                     \
            const V h0a = _mm512_max_epi8(hs(ld(Hp + (size_t)k * L), q, rref_a, tbl), e);      \
            const V h07a = _mm512_subs_epi8(h0a, vOI);                                         \
            const V hda = Sym ? h07a : _mm512_subs_epi8(h0a, vOD);                             \
            const V ha = _mm512_max_epi8(h0a, fa);                                             \
            st(Ha + (size_t)k * L, ha);                                                        \
            fa = _mm512_max_epi8(h07a, _mm512_subs_epi8(fa, vEI));                             \
            const V ea = _mm512_max_epi8(hda, _mm512_subs_epi8(e, vED));  /* E in of (r+1, k+1) */ \
            const V h0b = _mm512_max_epi8(hs(diag, q, rref_b, tbl), ea);                       \
            const V h07b = _mm512_subs_epi8(h0b, vOI);                                         \
            const V hdb = Sym ? h07b : _mm512_subs_epi8(h0b, vOD);                             \
            st(Hb + (size_t)(k + 1) * L, _mm512_max_epi8(h0b, fb));                            \
            fb = _mm512_max_epi8(h07b, _mm512_subs_epi8(fb, vEI));                             \
            st(E + (size_t)(k + 2) * L, _mm512_max_epi8(hdb, _mm512_subs_epi8(ea, vED)));      \
            diag = ha;                                                                         \
            if (MASK) {                                                                        \
                const V m = ld(qp);                                                            \
                rmax_a = _mm512_max_epi8(rmax_a, _mm512_min_epi8(h0a, m));                     \
                rmax_b = _mm512_max_epi8(rmax_b, _mm512_min_epi8(h0b, m));                     \
            } else {                                                                           \
                rmax_a = _mm512_max_epi8(rmax_a, h0a);                                         \
                rmax_b = _mm512_max_epi8(rmax_b, h0b);                                         \
            }                                                                                  \
        }
        for (; k >= kun; k--, ap += L, qp += L) RB512_W2_STEP(false)
        for (; k >= klo_a; k--, ap += L, qp += L) RB512_W2_STEP(true)
#undef RB512_W2_STEP
        if (klo_b == klo_a) {   // (r + 1, 0) alone: its partner (r, -1) does not exist; E in = slot 0 = the DP's 0
            const V h0b = hs(diag, ld(ap), rref_b, tbl);
            st(Hb + (size_t)klo_a * L, _mm512_max_epi8(h0b, fb));
            st(E + (size_t)(klo_a + 1) * L, _mm512_subs_epi8(h0b, vOD));
            rmax_b = _mm512_max_epi8(rmax_b, _mm512_min_epi8(h0b, ld(qp)));
        }
        computed += khi_a - klo_a + 1;
        const M flush_a = row_update(r, rmax_a, rref_a);
        const V gmax_a = gmax;
        if (early && all_ge(gmax_a, tgt)) {
            if (flush_a) flush_run(flush_a, r - 1, Hp, gmax_a);
            uint8_t *t = Hp; Hp = Ha; Ha = t;
            stop = true;
            break;
        }
        computed += khi_b - klo_b + 1;
        const M flush_b = row_update(r + 1, rmax_b, rref_b);
        if (flush_a | flush_b) {
            // disjoint: a lane in flush_a did not improve at row r, so it is not pending at r + 1
            if (flush_a) flush_run(flush_a, r - 1, Hp, gmax_a);
            if (flush_b) flush_run(flush_b, r, Ha, gmax);
        }
        uint8_t *t = Hp; Hp = Hb; Hb = Ha; Ha = t;
        stop = early && all_ge(gmax, tgt);
    }
    if (!stop && r < NR) single_row(r);
    M fin = pend;   // the runs still open at the last row (pass 0: all of them)
    if (early) fin &= _mm512_cmpeq_epi8_mask(gmax, tgt);
    if (fin) flush_run(fin, rlast, Hp, gmax);
    // te bytes to u16: lanes 0-31, then 32-63
    const V lo0 = _mm512_cvtepu8_epi16(_mm512_castsi512_si256(te_lo8));
    const V hi0 = _mm512_cvtepu8_epi16(_mm512_castsi512_si256(te_hi8));
    const V lo1 = _mm512_cvtepu8_epi16(_mm512_extracti64x4_epi64(te_lo8, 1));
    const V hi1 = _mm512_cvtepu8_epi16(_mm512_extracti64x4_epi64(te_hi8, 1));
    _mm512_store_si512((void *)w.te, _mm512_or_si512(lo0, _mm512_slli_epi16(hi0, 8)));
    _mm512_store_si512((void *)(w.te + 32), _mm512_or_si512(lo1, _mm512_slli_epi16(hi1, 8)));
    _mm512_store_si512((void *)w.gmax, flip(gmax));
    return computed;
}

template <int SC>
static long wave2(work &w, int W, int NR, int omax, int ominq, int omaskq, bool early)
{
    return early ? wave2_pass<SC, true>(w, W, NR, omax, ominq, omaskq)
                 : wave2_pass<SC, false>(w, W, NR, omax, ominq, omaskq);
}

/* The default form inline, the other two out of line (as run_jobs does for the AVX2 kernels). */
static long __attribute__((noinline)) wave2_general(int form, work &w, int W, int NR, int omax, int ominq,
                                                    int omaskq, bool early)
{
    return form == RB512_SC_SYM ? wave2<RB512_SC_SYM>(w, W, NR, omax, ominq, omaskq, early)
                             : wave2<RB512_SC_GEN>(w, W, NR, omax, ominq, omaskq, early);
}

static inline long run_kernel(int form, work &w, int W, int NR, int omax, int ominq, int omaskq, bool early)
{
    return form == RB512_SC_DFLT ? wave2<RB512_SC_DFLT>(w, W, NR, omax, ominq, omaskq, early)
                              : wave2_general(form, w, W, NR, omax, ominq, omaskq, early);
}

/* Size the kernel buffers for a W x NR group (P = NR + W - 1 query positions); run_jobs' sizes. */
static inline void fit_kernel(work &w, int W, int Pp, int NRp)
{
    w.A.fit((size_t)Pp * L); w.QL.fit((size_t)Pp * L);
    w.REF.fit((size_t)NRp * L); w.H.fit((size_t)W * 3 * L);
    w.E.fit((size_t)(W + 2) * L); w.R.fit((size_t)NRp * L);
}

static inline void kq_out(const work &w, int32_t *kq)
{
    for (int l = 0; l < L; l++) kq[l] = (int)w.kb_chunk[l] * 255 + (int)w.kb_off[l] - 1;
}

}  // namespace

/* No thread_local here: see RescueBandBatch::s512_. */
struct rb512_state {
    work w;
    rb512_group G;
};

rb512_state *rescue_band_state512_new()
{
    void *p = _mm_malloc(sizeof(rb512_state), 64);   // work is 64-byte aligned
    xassert(p != nullptr, "out of memory: 64-lane rescue band state");
    return new (p) rb512_state();
}

void rescue_band_state512_free(rb512_state *s)
{
    if (!s) return;
    s->~rb512_state();
    _mm_free(s);
}

rb512_group &rescue_band_state512_group(rb512_state *s) { return s->G; }

long rescue_band_group512(rb512_state *s)
{
    work &w = s->w;
    rb512_group &G = s->G;
    w.set_scoring(G.sc);
    const int nl = G.nl, W = G.W, NR = G.NR;
    /* ---- SoA build (run_jobs' AVX2 build at 64 lanes) ---- */
    const int C = W - 1, P = NR + W - 1;
    const int Pp = (P + PAD - 1) & ~(PAD - 1), NRp = (NR + PAD - 1) & ~(PAD - 1);
    const int stride = imax(Pp, NRp);
    fit_kernel(w, W, Pp, NRp);
    uint8_t *ST = w.ST.fit((size_t)stride * L);
    for (int l = 0; l < L; l++) {
        uint8_t *row = ST + (size_t)l * stride;
        memset(row, 0xC0, Pp);
        if (l >= nl) continue;
        const rb512_lane &J = G.lane[l];
        const int pq0 = C - J.oe;   // p where j = 0
        const int a = imax(0, pq0), b = imin(P, pq0 + J.len2);
        const uint8_t *q = J.qry - pq0;
        for (int p = a; p < b; p++) { const uint8_t c = q[p]; row[p] = c < 4 ? c : 8; }
        const int c0 = imax(0, pq0 + J.len2), c1 = imin(P, pq0 + J.quanta);
        if (c1 > c0) memset(row + c0, QPAD, c1 - c0);
    }
    transpose_to(ST, stride, P, w.A.p);
    build_ql(w.A.p, w.QL.p, P);
    for (int l = 0; l < L; l++) {
        uint8_t *row = ST + (size_t)l * stride;
        int rows = 0;
        if (l < nl) {
            const rb512_lane &J = G.lane[l];
            rows = J.nrows;
            const uint8_t *src = J.ref;
            if (G.asym) for (int r = 0; r < rows; r++) row[r] = (uint8_t)(src[r] << 2);
            else for (int r = 0; r < rows; r++) row[r] = src[r] < 4 ? src[r] : 4;
        }
        if (NRp > rows) memset(row + rows, 0x80, NRp - rows);
    }
    transpose_to(ST, stride, NR, w.REF.p);
    /* ---- DP ---- */
    /* kb_chunk / kb_off are not reset: they carry over from the previous group, which cannot change
     * a result. A lane's qe is read only where its gmax is above 0 (run_jobs' lane_result). Without
     * the early exit (pass 0) every lane whose gmax rises above 0 has the run that raised it flushed
     * (flush_run, at the latest at the last row), and that scan finds gmax in the row it ended on
     * and overwrites both bytes (rescue_band_kernel_eq compares every such lane's qe at threshold 0
     * with the AVX2 and one-row kernels'). With the early exit (pass 1) only lanes that reach their target are flushed; any
     * other lane fails run_pass1's guard and is rerun through kswv, so its stale qe is dropped. */
    for (int l = 0; l < L; l++) w.target[l] = l < nl ? G.lane[l].target : 0;
    const long computed = run_kernel(G.sc.form, w, W, NR, G.omax, G.ominq, G.omaskq, G.early);
    memcpy(G.gmax, w.gmax, L);
    memcpy(G.te, w.te, sizeof G.te);
    kq_out(w, G.kq);
    G.RL = nullptr;
    G.rls = 0;
    if (G.rows) {
        const int rls = NRp + 32;
        uint8_t *RL = w.RL.fit((size_t)rls * L);
        int nrows[L];
        for (int l = 0; l < nl; l++) nrows[l] = G.lane[l].nrows;
        rows_to_lane_major(w.R.p, NR, nl, nrows, RL, rls);
        G.RL = RL;
        G.rls = rls;
    }
    return computed;
}

long rescue_band_kernel512(rb512_kernel_io &io)
{
    static rb512_state *s = rescue_band_state512_new();   // test use: one thread
    work &w = s->w;
    w.set_scoring(io.sc);
    const int W = io.W, NR = io.NR, P = NR + W - 1;
    const int Pp = (P + PAD - 1) & ~(PAD - 1), NRp = (NR + PAD - 1) & ~(PAD - 1);
    fit_kernel(w, W, Pp, NRp);
    memcpy(w.A.p, io.A, (size_t)P * L);
    memcpy(w.REF.p, io.REF, (size_t)NR * L);
    build_ql(w.A.p, w.QL.p, P);
    memcpy(w.target, io.target, L);
    /* kb_chunk / kb_off carry over from the previous call, as in rescue_band_group512 (see there). */
    const long computed = run_kernel(io.sc.form, w, W, NR, io.omax, io.ominq, io.omaskq, io.early);
    memcpy(io.gmax, w.gmax, L);
    memcpy(io.te, w.te, sizeof io.te);
    kq_out(w, io.kq);
    memcpy(io.R, w.R.p, (size_t)NR * L);
    return computed;
}

#endif
