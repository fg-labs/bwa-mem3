/* x86 (AVX2 floor) implementation of the exact rescue-pruning filter (see rescue_prune.h).
 *
 * rescue_prune_x86::lean_x86() is a port of rescue_prune_neon::lean_neon() (its design comment,
 * steps 1-7, applies unchanged) to 128-bit SSE4.1 / SSSE3, which every AVX2 host has. It keeps the
 * NEON data layout and scan structure, so it returns the same (Kind, hb, he) on every input AND
 * leaves the same per-diagonal view (cnt, minrow, bnd, the mw / hw bitsets and the component
 * list) that rescue_band.cpp consumes. Differences from the NEON code, none of them in any value:
 *  - step 3's 128-byte presence-bitmap lookup is eight 16-byte PSHUFB lookups joined by a
 *    three-level PBLENDVB tree on the table index bits (PSHUFB reads only index bits 0-3 and 7,
 *    and the index is < 128);
 *  - step 6's bitsets are built after the backward scan from the diagonal-major bnd and cnt with
 *    MOVEMASK (mw = {bnd >= minsc}, hw = mw and {cnt > 0}), instead of per-step bytes transposed
 *    and scattered (both read {cnt > 0} from cnt);
 *  - K > 5 (KK): a hit row's K-mer code is built in step 3's block pass from its 5-mer code and
 *    that of row r - 5 (PALIGNR over the current and previous blocks' codes), and the rows whose
 *    K-mer the query holds are selected 8 at a time with an AVX2 gather over the K-mer presence
 *    bitmap, instead of a scalar loop over the prefiltered rows.
 * The --meth relation (Rel, relx >= 0) is lean_neon's, through the same shared entry-table helpers
 * (filter_rel_table, filter_rel_kmer_table at K > 5, filter_ent4) and cap. Production reaches it under --meth=taps (and
 * BWA3_RESCUE_PRUNE_REL=2) only with BWA3_RESCUE_PRUNE_METH_X86=2 (rescue_prune_runs); the unit
 * tests, rescue_prune_eq and the band harness also do, so the dispatch stays one SIMD filter for
 * every relx on both architectures. The threshold minsc (min_seed_len * a, 19 at defaults) is
 * a runtime argument.
 *
 * At K = 5 some stages also have wider forms (x86_wide_mode, BWA3_RESCUE_PRUNE_WIDE): the hit-row
 * scan at 256 bits (AVX2) or 512 bits (AVX-512 VBMI / VBMI2), the first hit layer and the later
 * exact-match layers at 512 bits, and the Kadane scans over 16 segments at 256 bits. Each leaves
 * what the 128-bit stage leaves, so the decisions and the view do not depend on the mode.
 *
 * Overview and gates: docs/src/developer-guide/rescue-pruning.md. */
#ifndef BWA_MEM3_RESCUE_PRUNE_X86_H
#define BWA_MEM3_RESCUE_PRUNE_X86_H

#include "rescue_prune_neon.h"

#if defined(__AVX2__)
#include <immintrin.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "rescue_env.h"     // rescue_env_int
#include "simd_dispatch.h"  // bwamem3_parse_tier_name (BWAMEM3_FORCE_TIER as the dispatcher reads it),
                            // bwa3_rescue_prune_wide512_default
#include "x86_soa_pack.h"   // x86_transpose8x8_s16

namespace rescue_prune_x86 {

using rescue_prune_neon::B1;
using rescue_prune_neon::B2;
using rescue_prune_neon::Comp;
using rescue_prune_neon::FALLBACK;
using rescue_prune_neon::FULL;
using rescue_prune_neon::HIT_CAP;
using rescue_prune_neon::Job;
using rescue_prune_neon::Kind;
using rescue_prune_neon::Wt;
using rescue_prune_neon::bitset_last;
using rescue_prune_neon::bitset_next;
using rescue_prune_neon::lean_memo;

/* NeonScratch's layout, without the NEON-only bitset staging (MH). */
typedef rescue_prune_neon::FilterScratch<false> X86Scratch;

static inline __m128i x86_ld(const void *p) { return _mm_loadu_si128((const __m128i *)p); }
static inline void x86_st(void *p, __m128i v) { _mm_storeu_si128((__m128i *)p, v); }

// Horizontal max / min of 8 x int16 through SSE4.1's unsigned horizontal minimum (PHMINPOSUW):
// min is direct when every lane is >= 0 (x86_hmin16's callers: minrow, or the 32767 fill), and
// max(v) = 32767 - min(32767 - v), a map of [-32768, 32767] onto [0, 65535] that reverses order.
static inline int x86_hmax16(__m128i v)
{
    const __m128i k = _mm_set1_epi16(32767);
    return 32767 - (int)(uint16_t)_mm_extract_epi16(_mm_minpos_epu16(_mm_sub_epi16(k, v)), 0);
}
static inline int x86_hmin16(__m128i v)
{
    return (int)(uint16_t)_mm_extract_epi16(_mm_minpos_epu16(v), 0);
}

// Low byte of the 5-mer codes of rows b..b+15 (a1 a2 a3 a4, 2 bits each) from buf = padded + b;
// a0 = the code's high 2 bits. Bases are 0..3, so the 16-bit shifts never carry across bytes.
static inline __m128i x86_code_lo(const uint8_t *buf, __m128i &a0)
{
    a0 = x86_ld(buf);
    const __m128i a1 = x86_ld(buf + 1), a2 = x86_ld(buf + 2), a3 = x86_ld(buf + 3), a4 = x86_ld(buf + 4);
    return _mm_or_si128(_mm_or_si128(_mm_slli_epi16(a1, 6), _mm_slli_epi16(a2, 4)),
                        _mm_or_si128(_mm_slli_epi16(a3, 2), a4));
}

/* The wider forms of the filter's stages, as the bits of one mode (BWA3_RESCUE_PRUNE_WIDE). Each
 * leaves exactly what the 128-bit stage it replaces leaves (the hit rows and codes in order, the
 * runs and layers in order, the gate count, bnd / mw / hw on every diagonal a caller reads), so
 * every mode returns the same decisions and view; rescue_prune_eq checks them against the scalar
 * filter, rotating its jobs over the 128-bit filter, the host's mode and the other hosts' modes.
 *   XW_ROWS512    step 3 over 64 rows: one VPERMI2B lookup of the 128-byte presence bitmap, the
 *                 hit test one VPTESTMB, the left-packs VPCOMPRESSW (x86_hit_rows512)
 *   XW_L1_512     layer 1 over 32 hit rows (x86_layer1_512), its table entries gathered, or with
 *   XW_STAGE512   looked up row by row first (no gathers)
 *   XW_LAYERS512  the layers >= 2 of exact matching over 32 rows, next occurrences gathered
 *                 (x86_layer_512)
 *   XW_ROWS256    step 3 over 32 rows at AVX2 (x86_hit_rows256), where XW_ROWS512 is not on
 *   XW_KADANE256  step 6 over 16 segments at AVX2 (x86_kadane256)
 * The 512-bit stages (VBMI / VBMI2 code in functions of their own target) run only at the avx512bw
 * tier: where the host has AVX-512BW, VL and DQ (the tier's own prerequisites,
 * bwamem3_x86_kernel_tier) and VBMI and VBMI2 enabled by the OS, and BWAMEM3_FORCE_TIER does not
 * hold the run below avx512bw (x86_force_tier_below_512: a value the dispatcher ignores does not);
 * elsewhere their bits are dropped. Defaults, from single-thread filter cycles per job on sampled
 * rescue jobs (EM-seq 68 bp --meth and WGS 150 bp PE windows): every host XW_ROWS256 | XW_KADANE256
 * (Zen 3 -4.7% / -6.7%, Zen 4 at AVX2 -3.7% / -5.9%); the 512-bit stages only on the models they
 * were measured on (x86_wide512_default_bits): Intel Sapphire Rapids XW_ROWS512 | XW_L1_512 |
 * XW_LAYERS512 (gathers: -24% / -30%), AMD Zen 4 XW_ROWS512 | XW_L1_512 | XW_STAGE512 (gathers cost
 * more than they save there: -11% / -18%), every other host none (Zen 5, Ice Lake, Rocket Lake,
 * Emerald and Granite Rapids were not measured). BWA3_RESCUE_PRUNE_WIDE=<mask> overrides on any
 * host (0: the 128-bit filter). Read once; the reference is writable so the equivalence tests can
 * switch modes in one process. */
enum : int {
    XW_ROWS512 = 1, XW_L1_512 = 2, XW_LAYERS512 = 4, XW_STAGE512 = 16, XW_512 = 0xFF,
    XW_ROWS256 = 256, XW_KADANE256 = 512,
    XW_DEFINED = XW_ROWS512 | XW_L1_512 | XW_LAYERS512 | XW_STAGE512 | XW_ROWS256 | XW_KADANE256
};
// Whether a BWAMEM3_FORCE_TIER value holds a run on an AVX-512BW host below that tier, as
// bwamem3_simd_init applies it: only a known x86 tier below avx512bw (or scalar) does. An unknown
// name, neon or avx512bw itself is ignored or a no-op there, and leaves the run at avx512bw.
static inline bool x86_force_tier_below_512(const char *t)
{
    const int f = bwamem3_parse_tier_name(t);
    return f >= 0 && f < BWAMEM3_TIER_AVX512BW;
}
/* Whether the 512-bit stages can run: the CPU and OS flags plus BWAMEM3_FORCE_TIER, read as the
 * dispatcher reads it (bwamem3_parse_tier_name, shared). Derived here rather than from
 * bwamem3_simd_tier() so the header stays usable without the dispatcher (rescue_prune_eq builds
 * from the headers alone); a stage's choice never changes output, only which exact path runs. The
 * tier needs AVX-512DQ as well as BW and VL (bwamem3_x86_kernel_tier), so a host that masks DQ runs
 * the avx2 kernels and keeps the stages off too, although they use no DQ instruction. */
static inline bool x86_wide512_flags(bool bw, bool vl, bool dq, bool vbmi, bool vbmi2, const char *force_tier)
{
    return bw && vl && dq && vbmi && vbmi2 && !x86_force_tier_below_512(force_tier);
}
static inline bool x86_wide512_host()
{
    __builtin_cpu_init();
    return x86_wide512_flags(__builtin_cpu_supports("avx512bw"), __builtin_cpu_supports("avx512vl"),
                             __builtin_cpu_supports("avx512dq"), __builtin_cpu_supports("avx512vbmi"),
                             __builtin_cpu_supports("avx512vbmi2"), getenv("BWAMEM3_FORCE_TIER"));
}
// The 512-bit stages a host whose CPU and OS can run them takes by default, by CPU identity
// (bwa3_rescue_prune_wide512_default, simd_dispatch.h: Zen 4 and Sapphire Rapids only).
static inline int x86_wide512_default_bits(int is_amd, int is_intel, unsigned fam, unsigned model)
{
    switch (bwa3_rescue_prune_wide512_default(is_amd, is_intel, fam, model)) {
    case BWA3_WIDE512_GATHER:  return XW_ROWS512 | XW_L1_512 | XW_LAYERS512;
    case BWA3_WIDE512_ROWWISE: return XW_ROWS512 | XW_L1_512 | XW_STAGE512;
    default:                   return 0;
    }
}
// (CPUID by inline asm, so this header needs no <cpuid.h>.)
static inline void x86_cpuid(unsigned leaf, unsigned &a, unsigned &b, unsigned &c, unsigned &d)
{
    __asm__ __volatile__("cpuid" : "=a"(a), "=b"(b), "=c"(c), "=d"(d) : "a"(leaf), "c"(0));
}
// x86_wide512_default_bits for this host: the vendor, and the display family and model as
// bwa3_x86_cpu_family / bwa3_x86_cpu_model read CPUID leaf 1 (header-only here, for rescue_prune_eq).
static inline int x86_host_wide512_default_bits()
{
    unsigned a, b, c, d;
    x86_cpuid(0, a, b, c, d);
    if (a < 1) return 0;
    const int is_intel = b == 0x756e6547 && d == 0x49656e69 && c == 0x6c65746e;   // "GenuineIntel"
    const int is_amd = b == 0x68747541 && d == 0x69746e65 && c == 0x444d4163;     // "AuthenticAMD"
    x86_cpuid(1, a, b, c, d);
    const unsigned base_fam = (a >> 8) & 15;
    const unsigned fam = base_fam == 15 ? base_fam + ((a >> 20) & 0xFF) : base_fam;
    const unsigned model = ((a >> 4) & 15) | ((base_fam == 6 || base_fam == 15) ? ((a >> 16) & 15) << 4 : 0);
    return x86_wide512_default_bits(is_amd, is_intel, fam, model);
}
/* The mode from the host's parts: w512 whether the 512-bit stages can run (x86_wide512_host),
 * dflt512 the 512-bit bits the host takes by default (x86_wide512_default_bits), env the
 * BWA3_RESCUE_PRUNE_WIDE value (rescue_env_int; -1 unset or invalid). Unset, XW_ROWS256 |
 * XW_KADANE256 plus dflt512; set, its defined bits on any host. Either way the 512-bit bits are
 * dropped where they cannot run. */
static inline int x86_wide_mode_resolve(bool w512, int dflt512, int env)
{
    int m = XW_ROWS256 | XW_KADANE256 | dflt512;
    if (env >= 0) {
        // A bit no stage reads is reported and dropped, and so is XW_STAGE512 without the
        // layer it modifies, so a mistyped mask cannot pass for the one meant.
        if (env & ~XW_DEFINED)
            fprintf(stderr, "WARNING: BWA3_RESCUE_PRUNE_WIDE=%d sets bits no stage reads (%d); ignoring them\n",
                    env, env & ~XW_DEFINED);
        if ((env & XW_STAGE512) && !(env & XW_L1_512))
            fprintf(stderr, "WARNING: BWA3_RESCUE_PRUNE_WIDE=%d sets %d (layer 1 looked up row by row) "
                            "without %d (layer 1 at 512 bits), which it modifies; it has no effect\n",
                    env, (int)XW_STAGE512, (int)XW_L1_512);
        m = env & XW_DEFINED;
        if (!(m & XW_L1_512)) m &= ~XW_STAGE512;
    }
    return w512 ? m : m & ~XW_512;
}
inline int &x86_wide_mode()
{
    static int mode = [] {
        const bool w512 = x86_wide512_host();
        return x86_wide_mode_resolve(w512, w512 ? x86_host_wide512_default_bits() : 0,
                                     rescue_env_int("BWA3_RESCUE_PRUNE_WIDE", -1));
    }();
    return mode;
}

/* Which wider stages lean_x86_core ran (XW_* bits), for test/rescue_prune_eq.cpp only: a build that
 * defines RESCUE_PRUNE_TRACE_WIDE before including rescue_prune.h gets the bits ORed in as each
 * stage runs; every other build compiles the calls to nothing. */
#ifdef RESCUE_PRUNE_TRACE_WIDE
inline int &x86_wide_ran()
{
    static int ran = 0;
    return ran;
}
static inline void x86_wide_note(int bits) { x86_wide_ran() |= bits; }
#else
static inline void x86_wide_note(int) {}
#endif

/* lean_x86_core's step 3 at K = 5 over 64 rows per step: the same hit rows, left-packed in the
 * same order with the same codes, as the 16-row SSE blocks. The 128-byte presence bitmap is one
 * VPERMI2B lookup (the index, code >> 3, is < 128), the hit test one VPTESTMB, and the rows and
 * codes are left-packed 32 at a time with VPCOMPRESSW. Lanes of PR / PC past the returned count
 * hold zeros up to the next 32-lane boundary (the SSE blocks leave zeros or stale values there;
 * every later step masks lanes past np). Loads read rbuf up to len1 + 67 < CAP + 64: in the buffer;
 * bytes past the copy's 32 zero bytes are stale, and feed only rows past the window, which the
 * tail mask drops. */
__attribute__((target("avx512f,avx512bw,avx512vl,avx512vbmi,avx512vbmi2,popcnt"), noinline))
static int x86_hit_rows512(const uint8_t *rbuf, const uint8_t *pres, int len1, uint16_t *PR, uint16_t *PC)
{
    const __m512i T0 = _mm512_loadu_si512((const void *)pres), T1 = _mm512_loadu_si512((const void *)(pres + 64));
    const __m512i P2 = _mm512_broadcast_i32x4(_mm_setr_epi8(1, 2, 4, 8, 16, 32, 64, (char)128, 0, 0, 0, 0, 0, 0, 0, 0));
    const __m512i k1f = _mm512_set1_epi8(0x1F), k7 = _mm512_set1_epi8(7);
    const __m512i io = _mm512_set_epi16(31, 30, 29, 28, 27, 26, 25, 24, 23, 22, 21, 20, 19, 18, 17, 16,
                                        15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
    uint16_t *rp = PR, *cp = PC;
    for (int b = 0; b < len1; b += 64) {
        uint64_t keep = len1 - b >= 64 ? ~0ull : (1ull << (len1 - b)) - 1;
        if (b == 0) keep &= ~0xFull;   // rows 0..3 have no 5-mer
        const uint8_t *p = rbuf + b;
        const __m512i a0 = _mm512_loadu_si512((const void *)p), a1 = _mm512_loadu_si512((const void *)(p + 1)),
                      a2 = _mm512_loadu_si512((const void *)(p + 2)), a3 = _mm512_loadu_si512((const void *)(p + 3)),
                      a4 = _mm512_loadu_si512((const void *)(p + 4));
        // as x86_code_lo and step 3's idx (bases are 0..3: the 16-bit shifts never carry across bytes)
        const __m512i lo = _mm512_or_si512(_mm512_or_si512(_mm512_slli_epi16(a1, 6), _mm512_slli_epi16(a2, 4)),
                                           _mm512_or_si512(_mm512_slli_epi16(a3, 2), a4));
        const __m512i idx = _mm512_or_si512(_mm512_slli_epi16(a0, 5), _mm512_and_si512(_mm512_srli_epi16(lo, 3), k1f));
        const __m512i byte = _mm512_permutex2var_epi8(T0, idx, T1);
        const __m512i bit = _mm512_shuffle_epi8(P2, _mm512_and_si512(lo, k7));
        const uint64_t m = _mm512_test_epi8_mask(byte, bit) & keep;   // bit is one bit: (byte & bit) == bit
        if (!m) continue;
        for (int h = 0; h < 2; h++) {
            const __mmask32 mh = (__mmask32)(m >> (32 * h));
            if (!mh) continue;
            const __m256i lo_h = h ? _mm512_extracti64x4_epi64(lo, 1) : _mm512_castsi512_si256(lo);
            const __m256i a0_h = h ? _mm512_extracti64x4_epi64(a0, 1) : _mm512_castsi512_si256(a0);
            const __m512i code = _mm512_or_si512(_mm512_cvtepu8_epi16(lo_h), _mm512_slli_epi16(_mm512_cvtepu8_epi16(a0_h), 8));
            const __m512i pos = _mm512_add_epi16(io, _mm512_set1_epi16((short)(b + 32 * h)));
            _mm512_storeu_si512((void *)rp, _mm512_maskz_compress_epi16(mh, pos));
            _mm512_storeu_si512((void *)cp, _mm512_maskz_compress_epi16(mh, code));
            const int c = __builtin_popcount(mh);
            rp += c; cp += c;
        }
    }
    return (int)(rp - PR);
}

/* lean_x86_core's layer 1 (step 4) at K = 5 over 32 hit rows per step: the same runs (B, BD, BR),
 * the same multi-occurrence rows (RA, and JA: off - j_last, or under Rel the code) in the same
 * order, and the same gate count, as the 8-lane SSE loop. The table entries come from two 16-lane
 * gathers (codes are < 1024, so every lane, stale ones past np included, reads inside tab), the
 * previous lane's row and diagonal from one VPERMT2W over the last step's vectors, and the packs
 * are VPCOMPRESSW. Returns -1 when the early gate fires (FULL, as the SSE loop's test every 64
 * rows: the count only grows, so FULL is the verdict at whatever row it is taken), else the
 * gate's extra count; *nbd and *n are the run and layer counts. */
__attribute__((target("avx512f,avx512bw,avx512vl,avx512vbmi,avx512vbmi2,popcnt"), noinline))
static long x86_layer1_512(const uint16_t *PR, const uint16_t *PC, int np, const uint32_t *tab, int off,
                           int max_hits, bool rel, uint16_t *B, uint16_t *BD, uint16_t *BR, uint16_t *RA,
                           uint16_t *JA, int *nbd, int *n, uint32_t *XE)
{
    if (XE) {   // the entries row by row (no gathers)
#if defined(__clang__)
#pragma clang loop vectorize(disable)
#endif
        for (int k = 0; k < np; k++) XE[k] = tab[PC[k] & 1023];
    }
    const __m512i io = _mm512_set_epi16(31, 30, 29, 28, 27, 26, 25, 24, 23, 22, 21, 20, 19, 18, 17, 16,
                                        15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
    const __m512i sh1 = _mm512_add_epi16(io, _mm512_set1_epi16(31));   // lane i <- (prev, cur)[31 + i]
    const __m512i one = _mm512_set1_epi16(1), koff = _mm512_set1_epi16((short)off);
    const __m512i k1fff = _mm512_set1_epi16(0x1FFF), k2000 = _mm512_set1_epi16(0x2000), k3ff = _mm512_set1_epi32(1023);
    __m512i pR = _mm512_setzero_si512(), pD = _mm512_set1_epi16(-1), extra = _mm512_setzero_si512();
    uint16_t *bp = B, *bdp = BD, *brp = BR, *mp = RA, *jp = JA;
    for (int k0 = 0; k0 < np; k0 += 32) {
        const __mmask32 valid = np - k0 >= 32 ? (__mmask32)~0u : (__mmask32)((1u << (np - k0)) - 1);
        const __m512i r = _mm512_loadu_si512((const void *)(PR + k0)), c = _mm512_loadu_si512((const void *)(PC + k0));
        const __m512i c0 = _mm512_and_si512(_mm512_cvtepu16_epi32(_mm512_castsi512_si256(c)), k3ff);
        const __m512i c1 = _mm512_and_si512(_mm512_cvtepu16_epi32(_mm512_extracti64x4_epi64(c, 1)), k3ff);
        const __m512i e0 = XE ? _mm512_loadu_si512((const void *)(XE + k0)) : _mm512_i32gather_epi32(c0, (const void *)tab, 4);
        const __m512i e1 = XE ? _mm512_loadu_si512((const void *)(XE + k0 + 16)) : _mm512_i32gather_epi32(c1, (const void *)tab, 4);
        const __m512i t = _mm512_inserti64x4(_mm512_castsi256_si512(_mm512_cvtepi32_epi16(e0)), _mm512_cvtepi32_epi16(e1), 1);
        const __m512i occ = _mm512_inserti64x4(_mm512_castsi256_si512(_mm512_cvtepi32_epi16(_mm512_srli_epi32(e0, 16))),
                                               _mm512_cvtepi32_epi16(_mm512_srli_epi32(e1, 16)), 1);
        const __m512i tv = _mm512_and_si512(t, k1fff);   // off - j_last
        const __m512i d = _mm512_add_epi16(r, tv);
        const __m512i rp = _mm512_permutex2var_epi16(pR, sh1, r), dp = _mm512_permutex2var_epi16(pD, sh1, d);
        pR = r; pD = d;
        const __mmask32 cont = _mm512_cmpeq_epi16_mask(r, _mm512_add_epi16(rp, one)) & _mm512_cmpeq_epi16_mask(d, dp);
        const __mmask32 mu = _mm512_test_epi16_mask(t, k2000) & valid;
        extra = _mm512_add_epi32(extra, _mm512_madd_epi16(_mm512_maskz_sub_epi16(valid, occ, one), one));
        const __mmask32 mr = valid & ~cont;
        const __m512i idx = _mm512_add_epi16(io, _mm512_set1_epi16((short)k0));
        _mm512_storeu_si512((void *)bp, _mm512_maskz_compress_epi16(mr, idx));
        _mm512_storeu_si512((void *)bdp, _mm512_maskz_compress_epi16(mr, d));
        _mm512_storeu_si512((void *)brp, _mm512_maskz_compress_epi16(mr, r));
        const int cr = __builtin_popcount(mr);
        bp += cr; bdp += cr; brp += cr;
        _mm512_storeu_si512((void *)mp, _mm512_maskz_compress_epi16(mu, r));
        _mm512_storeu_si512((void *)jp, _mm512_maskz_compress_epi16(mu, rel ? c : _mm512_sub_epi16(koff, tv)));
        const int cm = __builtin_popcount(mu);
        mp += cm; jp += cm;
        if ((k0 & 63) == 32 && k0 + 32 < np && (long)(k0 + 32) + (uint32_t)_mm512_reduce_add_epi32(extra) > max_hits)
            return -1;   // the SSE loop's early FULL, every 64 rows
    }
    *nbd = (int)(bp - B);
    *n = (int)(mp - RA);
    return (uint32_t)_mm512_reduce_add_epi32(extra);
}

/* One layer >= 2 (step 5) of the exact-match filter over 32 rows per step: the same runs and next
 * layer (R2, J2: the next occurrence, kept where it exists) in the same order as the 8-lane SSE
 * loop. nxt is read through a 16-lane dword gather at 2-byte scale (the low half is nxt[j]; the
 * index is masked to 4095, as nxt4 does, so stale lanes stay inside nxt and its successor
 * arrays). Returns the next layer's size; *nbd is the run count. */
__attribute__((target("avx512f,avx512bw,avx512vl,avx512vbmi,avx512vbmi2,popcnt"), noinline))
static int x86_layer_512(const uint16_t *R, const int16_t *J, int n, const int16_t *nxt, int off, uint16_t *B,
                         uint16_t *BD, uint16_t *BR, uint16_t *R2, int16_t *J2, int *nbd)
{
    const __m512i io = _mm512_set_epi16(31, 30, 29, 28, 27, 26, 25, 24, 23, 22, 21, 20, 19, 18, 17, 16,
                                        15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
    const __m512i sh1 = _mm512_add_epi16(io, _mm512_set1_epi16(31));
    const __m512i one = _mm512_set1_epi16(1), koff = _mm512_set1_epi16((short)off), kfff = _mm512_set1_epi32(4095);
    __m512i pR = _mm512_setzero_si512(), pD = _mm512_set1_epi16(-1);
    uint16_t *bp = B, *bdp = BD, *brp = BR, *rp2 = R2, *jp2 = (uint16_t *)J2;
    for (int k0 = 0; k0 < n; k0 += 32) {
        const __mmask32 valid = n - k0 >= 32 ? (__mmask32)~0u : (__mmask32)((1u << (n - k0)) - 1);
        const __m512i r = _mm512_loadu_si512((const void *)(R + k0)), jv = _mm512_loadu_si512((const void *)(J + k0));
        const __m512i j0 = _mm512_and_si512(_mm512_cvtepu16_epi32(_mm512_castsi512_si256(jv)), kfff);
        const __m512i j1 = _mm512_and_si512(_mm512_cvtepu16_epi32(_mm512_extracti64x4_epi64(jv, 1)), kfff);
        const __m512i g0 = _mm512_i32gather_epi32(j0, (const void *)nxt, 2);
        const __m512i g1 = _mm512_i32gather_epi32(j1, (const void *)nxt, 2);
        const __m512i jn = _mm512_inserti64x4(_mm512_castsi256_si512(_mm512_cvtepi32_epi16(g0)), _mm512_cvtepi32_epi16(g1), 1);
        const __m512i d = _mm512_sub_epi16(_mm512_add_epi16(r, koff), jv);
        const __m512i rp = _mm512_permutex2var_epi16(pR, sh1, r), dp = _mm512_permutex2var_epi16(pD, sh1, d);
        pR = r; pD = d;
        const __mmask32 cont = _mm512_cmpeq_epi16_mask(r, _mm512_add_epi16(rp, one)) & _mm512_cmpeq_epi16_mask(d, dp);
        const __mmask32 keep = _mm512_cmpgt_epi16_mask(jn, _mm512_set1_epi16(-1)) & valid;
        const __mmask32 mr = valid & ~cont;
        const __m512i idx = _mm512_add_epi16(io, _mm512_set1_epi16((short)k0));
        _mm512_storeu_si512((void *)bp, _mm512_maskz_compress_epi16(mr, idx));
        _mm512_storeu_si512((void *)bdp, _mm512_maskz_compress_epi16(mr, d));
        _mm512_storeu_si512((void *)brp, _mm512_maskz_compress_epi16(mr, r));
        const int cr = __builtin_popcount(mr);
        bp += cr; bdp += cr; brp += cr;
        _mm512_storeu_si512((void *)rp2, _mm512_maskz_compress_epi16(keep, r));
        _mm512_storeu_si512((void *)jp2, _mm512_maskz_compress_epi16(keep, jn));
        const int ck = __builtin_popcount(keep);
        rp2 += ck; jp2 += ck;
    }
    *nbd = (int)(bp - B);
    return (int)(rp2 - R2);
}

/* lean_x86_core's step 3 at K = 5 over 32 rows per step (AVX2): the table lookup at 256 bits (the
 * 16-byte tables broadcast to both lanes; PSHUFB and PBLENDVB work per lane), the left-pack per 8
 * rows as the SSE blocks, in row order: the in-lane unpacks put rows 0-7 and 16-23 in c0, 8-15 and
 * 24-31 in c1. */
static int x86_hit_rows256(const uint8_t *rbuf, const uint8_t *pres, int len1, uint16_t *PR, uint16_t *PC,
                           const uint8_t (*shuf)[16], const uint8_t *pcnt)
{
    __m256i T[8];
    for (int t = 0; t < 8; t++) T[t] = _mm256_broadcastsi128_si256(x86_ld(pres + 16 * t));
    const __m256i P2 = _mm256_broadcastsi128_si256(_mm_setr_epi8(1, 2, 4, 8, 16, 32, 64, (char)128, 0, 0, 0, 0, 0, 0, 0, 0));
    const __m256i k1f = _mm256_set1_epi8(0x1F), k7 = _mm256_set1_epi8(7);
    const __m128i IO = _mm_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7);
    uint16_t *rp = PR, *cp = PC;
    for (int b = 0; b < len1; b += 32) {
        uint32_t keep = len1 - b >= 32 ? ~0u : (1u << (len1 - b)) - 1;
        if (b == 0) keep &= ~0xFu;
        const uint8_t *p = rbuf + b;
        const __m256i a0 = _mm256_loadu_si256((const __m256i *)p), a1 = _mm256_loadu_si256((const __m256i *)(p + 1)),
                      a2 = _mm256_loadu_si256((const __m256i *)(p + 2)), a3 = _mm256_loadu_si256((const __m256i *)(p + 3)),
                      a4 = _mm256_loadu_si256((const __m256i *)(p + 4));
        const __m256i lo = _mm256_or_si256(_mm256_or_si256(_mm256_slli_epi16(a1, 6), _mm256_slli_epi16(a2, 4)),
                                           _mm256_or_si256(_mm256_slli_epi16(a3, 2), a4));
        const __m256i idx = _mm256_or_si256(_mm256_slli_epi16(a0, 5), _mm256_and_si256(_mm256_srli_epi16(lo, 3), k1f));
        const __m256i s4 = _mm256_slli_epi16(idx, 3), s5 = _mm256_slli_epi16(idx, 2), s6 = _mm256_slli_epi16(idx, 1);
        const __m256i l01 = _mm256_blendv_epi8(_mm256_shuffle_epi8(T[0], idx), _mm256_shuffle_epi8(T[1], idx), s4);
        const __m256i l23 = _mm256_blendv_epi8(_mm256_shuffle_epi8(T[2], idx), _mm256_shuffle_epi8(T[3], idx), s4);
        const __m256i l45 = _mm256_blendv_epi8(_mm256_shuffle_epi8(T[4], idx), _mm256_shuffle_epi8(T[5], idx), s4);
        const __m256i l67 = _mm256_blendv_epi8(_mm256_shuffle_epi8(T[6], idx), _mm256_shuffle_epi8(T[7], idx), s4);
        const __m256i byte = _mm256_blendv_epi8(_mm256_blendv_epi8(l01, l23, s5), _mm256_blendv_epi8(l45, l67, s5), s6);
        const __m256i bit = _mm256_shuffle_epi8(P2, _mm256_and_si256(lo, k7));
        const uint32_t m = (uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(_mm256_and_si256(byte, bit), bit)) & keep;
        if (!m) continue;
        const __m256i c0 = _mm256_unpacklo_epi8(lo, a0), c1 = _mm256_unpackhi_epi8(lo, a0);
        const __m128i cg[4] = {_mm256_castsi256_si128(c0), _mm256_castsi256_si128(c1), _mm256_extracti128_si256(c0, 1),
                               _mm256_extracti128_si256(c1, 1)};
        for (int g = 0; g < 4; g++) {
            const unsigned mg = (m >> (8 * g)) & 0xFF;
            const __m128i sh = x86_ld(shuf[mg]);
            x86_st(rp, _mm_shuffle_epi8(_mm_add_epi16(IO, _mm_set1_epi16((short)(b + 8 * g))), sh));
            x86_st(cp, _mm_shuffle_epi8(cg[g], sh));
            rp += pcnt[mg]; cp += pcnt[mg];
        }
    }
    return (int)(rp - PR);
}

// Lane i of the result: lane i - s of x (i >= s), else fill (a broadcast); s in 1, 2, 4, 8.
static inline __m256i x86_up256(__m256i x, int s, __m256i fill)
{
    const __m256i t = _mm256_permute2x128_si256(x, fill, 0x02);   // (fill.lo, x.lo)
    switch (s) {
    case 1: return _mm256_alignr_epi8(x, t, 14);
    case 2: return _mm256_alignr_epi8(x, t, 12);
    case 4: return _mm256_alignr_epi8(x, t, 8);
    default: return t;
    }
}
// Lane i of the result: lane i + s of x (i + s < 16), else fill (a broadcast); s in 1, 2, 4, 8.
static inline __m256i x86_down256(__m256i x, int s, __m256i fill)
{
    const __m256i t = _mm256_permute2x128_si256(x, fill, 0x31);   // (x.hi, fill.hi)
    switch (s) {
    case 1: return _mm256_alignr_epi8(t, x, 2);
    case 2: return _mm256_alignr_epi8(t, x, 4);
    case 4: return _mm256_alignr_epi8(t, x, 8);
    default: return t;
    }
}

/* Step 6 at the default weights over 16 segments (AVX2, one per int16 lane of a ymm vector) of L16 =
 * 8 * ceil(nd / 128) diagonals: the argument below with 16 segments (the bnd values,
 * the B1 test, the bitsets and their clearing match the SSE loop's). cnt must be zero on [nd, NT16);
 * nd <= 4096. Returns true for B1. */
static __attribute__((noinline)) bool x86_kadane256(const uint16_t *cnt, int nd, int minsc, int16_t *TP, int16_t *TM,
                                                    int16_t *bnd, uint64_t *mw, uint64_t *hw)
{
    const int L = ((nd + 127) >> 7) << 3, NT = 16 * L;
    const __m256i one = _mm256_set1_epi16(1), two = _mm256_set1_epi16(2), big = _mm256_set1_epi16(32767), small = _mm256_set1_epi16(-32768);
    const __m256i zero = _mm256_setzero_si256();
    // ymm i: low half segment i's 8 diagonals from t, high half segment 8 + i's; after the
    // transpose ymm k holds diagonal t + k of segments 0..15
    __m256i p = zero, rm = big, mx = small, bestl = small;
    for (int t = 0; t < L; t += 8) {
        __m256i c[8];
        for (int i = 0; i < 8; i++)
            c[i] = _mm256_inserti128_si256(_mm256_castsi128_si256(x86_ld(cnt + i * L + t)), x86_ld(cnt + (8 + i) * L + t), 1);
        x86_transpose8x8_u16_x2(c);
        for (int k = 0; k < 8; k++) {
            p = _mm256_add_epi16(p, _mm256_sub_epi16(_mm256_subs_epu16(c[k], two), one));
            _mm256_storeu_si256((__m256i *)(TP + (t + k) * 16), p);
            _mm256_storeu_si256((__m256i *)(TM + (t + k) * 16), rm);
            bestl = _mm256_max_epi16(bestl, _mm256_subs_epi16(p, rm));
            rm = _mm256_min_epi16(rm, p);
            mx = _mm256_max_epi16(mx, p);
        }
    }
    __m256i x = p;
    for (int s = 1; s < 16; s <<= 1) x = _mm256_add_epi16(x, x86_up256(x, s, zero));
    const __m256i CP = x86_up256(x, 1, zero);
    __m256i g = _mm256_add_epi16(CP, rm);
    for (int s = 1; s < 16; s <<= 1) g = _mm256_min_epi16(g, x86_up256(g, s, big));
    const __m256i Mb = _mm256_min_epi16(x86_up256(g, 1, zero), zero);
    const __m256i h = _mm256_add_epi16(CP, mx);
    __m256i hs = h;
    for (int s = 1; s < 16; s <<= 1) hs = _mm256_max_epi16(hs, x86_down256(hs, s, small));
    const __m256i Xa = x86_down256(hs, 1, small);
    const __m256i best = _mm256_max_epi16(bestl, _mm256_sub_epi16(h, Mb));
    if (7 + x86_hmax16(_mm_max_epi16(_mm256_castsi256_si128(best), _mm256_extracti128_si256(best, 1))) < minsc) return true;
    const __m256i vbase = _mm256_set1_epi16(7);
    const __m256i Xl = _mm256_subs_epi16(Xa, CP), Ml = _mm256_sub_epi16(Mb, CP);
    __m256i sx = Xl;
    for (int t = L - 8; t >= 0; t -= 8) {
        __m256i bd[8];
        for (int k = 7; k >= 0; k--) {
            const int o = (t + k) * 16;
            sx = _mm256_max_epi16(sx, _mm256_loadu_si256((const __m256i *)(TP + o)));
            bd[k] = _mm256_add_epi16(vbase, _mm256_sub_epi16(sx, _mm256_min_epi16(Ml, _mm256_loadu_si256((const __m256i *)(TM + o)))));
        }
        x86_transpose8x8_u16_x2(bd);
        for (int i = 0; i < 8; i++) {
            x86_st(bnd + i * L + t, _mm256_castsi256_si128(bd[i]));
            x86_st(bnd + (8 + i) * L + t, _mm256_extracti128_si256(bd[i], 1));
        }
    }
    const __m256i tm1 = _mm256_set1_epi16((short)(minsc - 1));
    uint8_t *mb = (uint8_t *)mw, *hbb = (uint8_t *)hw;
    for (int x0 = 0; x0 < NT; x0 += 32) {
        const __m256i b0 = _mm256_cmpgt_epi16(_mm256_loadu_si256((const __m256i *)(bnd + x0)), tm1);
        const __m256i b1 = _mm256_cmpgt_epi16(_mm256_loadu_si256((const __m256i *)(bnd + x0 + 16)), tm1);
        const __m256i q0 = _mm256_cmpgt_epi16(_mm256_loadu_si256((const __m256i *)(cnt + x0)), zero);
        const __m256i q1 = _mm256_cmpgt_epi16(_mm256_loadu_si256((const __m256i *)(cnt + x0 + 16)), zero);
        const uint32_t m = (uint32_t)_mm256_movemask_epi8(_mm256_permute4x64_epi64(_mm256_packs_epi16(b0, b1), 0xD8));
        const uint32_t c = (uint32_t)_mm256_movemask_epi8(_mm256_permute4x64_epi64(_mm256_packs_epi16(q0, q1), 0xD8));
        const uint32_t hh = m & c;
        memcpy(mb + (x0 >> 3), &m, 4);
        memcpy(hbb + (x0 >> 3), &hh, 4);
    }
    if (nd & 7) mb[nd >> 3] &= (uint8_t)((1u << (nd & 7)) - 1);
    memset(mb + ((nd + 7) >> 3), 0, (NT >> 3) - ((nd + 7) >> 3) + 16);
    memset(hbb + (NT >> 3), 0, 16);
    return false;
}

// 5-mer codes of rows b..b+15, where buf[k + 4] is sequence position k (buf = padded + b).
static inline void x86_codes16(const uint8_t *buf, uint16_t *out)
{
    __m128i a0;
    const __m128i lo = x86_code_lo(buf, a0);
    x86_st(out, _mm_unpacklo_epi8(lo, a0));
    x86_st(out + 8, _mm_unpackhi_epi8(lo, a0));
}

/* The sampled 5-mer hit count in front of the --meth filter: its design, constants and scratch are
 * shared with the NEON probe (rescue_prune_neon.h, probe_over); this is the SSE block code. */
using rescue_prune_neon::PROBE_CELLS;
using rescue_prune_neon::PROBE_OFF;
using rescue_prune_neon::PROBE_ROWS;
using rescue_prune_neon::PROBE_SEG;
using rescue_prune_neon::ProbeScratch;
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
        ps.qhash = rescue_prune_neon::filter_query_key(ps.q, len2);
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
    // base -> converted base, through PSHUFB (a base is 0..3; an N, 4 and up, is caught below)
    alignas(16) uint8_t lutb[16] = {0, 1, 2, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    lutb[conv_from & 3] = (uint8_t)conv_to;
    const __m128i lut = _mm_load_si128((const __m128i *)lutb), kFC = _mm_set1_epi8((char)0xFC);
    const uint16_t *__restrict occ = ps.occ;
    // the occurrences of four codes (one 64-bit word of a code vector)
    auto sum4 = [occ](uint64_t w) {
        return (long)occ[w & 0xFFFF] + occ[(w >> 16) & 0xFFFF] + occ[(w >> 32) & 0xFFFF] + occ[w >> 48];
    };
    long cnt = 0;
    for (int k = 0; k < nseg; k++) {
        // rows r0 .. r0 + 15; row r's 5-mer is window bases r - 4 .. r, so the loads stay inside
        // [r0 - 4, r0 + 15], within the window (r0 >= 4 and r0 + 15 < len1)
        const uint8_t *p = ref + 4 + k * PROBE_SEG + PROBE_OFF - 4;
        const __m128i r0 = x86_ld(p), r4 = x86_ld(p + 4);
        if (!_mm_testz_si128(_mm_or_si128(r0, r4), kFC)) return true;   // an N: the filter's FULL
        const __m128i a0 = _mm_shuffle_epi8(lut, r0), a1 = _mm_shuffle_epi8(lut, x86_ld(p + 1)),
                      a2 = _mm_shuffle_epi8(lut, x86_ld(p + 2)), a3 = _mm_shuffle_epi8(lut, x86_ld(p + 3)),
                      a4 = _mm_shuffle_epi8(lut, r4);
        const __m128i lo = _mm_or_si128(_mm_or_si128(_mm_slli_epi16(a1, 6), _mm_slli_epi16(a2, 4)),
                                        _mm_or_si128(_mm_slli_epi16(a3, 2), a4));
        const __m128i c0 = _mm_unpacklo_epi8(lo, a0), c1 = _mm_unpackhi_epi8(lo, a0);   // 16 codes, each < 1024
        cnt += sum4((uint64_t)_mm_cvtsi128_si64(c0)) + sum4((uint64_t)_mm_extract_epi64(c0, 1))
               + sum4((uint64_t)_mm_cvtsi128_si64(c1)) + sum4((uint64_t)_mm_extract_epi64(c1, 1));
        // estimate = cnt * nrows / (PROBE_ROWS * (k + 1)); twice thr ends the scan
        if (k >= 1 && cnt * nrows > 2 * thr * PROBE_ROWS * (k + 1)) return true;
    }
    return cnt * nrows > thr * PROBE_ROWS * nseg;
}

// Gen: general weights (rescue_prune_neon::Wt); !Gen is the default scoring's code. Rel: the --meth
// relation of relx (lean_neon_core); !Rel is the exact-match code. KK: the K-mer length, 5 or
// 6..KMAXN (general weights; exact matching or the relation), as lean_neon_core.
template <bool Gen, bool Rel, int KK = 5>
static inline Kind lean_x86_core(const Job &jb, X86Scratch &s, int &hb, int &he, int max_hits, int minsc,
                                 const Wt &wt, int relx)
{
    static_assert(KK == 5 || (Gen && KK <= X86Scratch::KMAXN), "K > 5: general weights");
    const uint8_t *ref = jb.ref, *q = jb.qry;
    const int len1 = jb.len1, len2 = jb.len2;
    hb = he = -1;
    const __m128i kFC = _mm_set1_epi8((char)0xFC);
    // ---- 1. N check (+ copy ref and query into zero-padded buffers) ----
    if (__builtin_expect(len1 + 64 > X86Scratch::CAP || len2 + 64 > X86Scratch::CAP, 0))
        return FALLBACK;
    __m128i ov = _mm_setzero_si128();
    uint8_t orv = 0;
    {
        uint8_t *rb = s.rbuf + 4;
        int i = 0;
        for (; i + 16 <= len1; i += 16) { const __m128i x = x86_ld(ref + i); ov = _mm_or_si128(ov, x); x86_st(rb + i, x); }
        for (; i < len1; i++) { orv |= ref[i]; rb[i] = ref[i]; }
        x86_st(rb + len1, _mm_setzero_si128()); x86_st(rb + len1 + 16, _mm_setzero_si128());
        s.whash = rescue_prune_neon::filter_window_key(rb, len1);  // as lean_neon_core
    }
    const int quanta = kswv_query_quantum8(len2), off = quanta, nd = len1 + quanta + 1;
    // ---- 2. query table (cached per oriented query), as lean_neon ----
    if (len2 != s.qlen_c || (Rel ? relx : -1) != s.qrel_c || KK != s.qk_c
        || memcmp(q, s.qcache, (size_t)len2) != 0) {
        uint8_t *qb = s.qbuf + 4;
        __m128i qv = _mm_setzero_si128();
        uint8_t qor = 0;
        int j = 0;
        for (; j + 16 <= len2; j += 16) { const __m128i x = x86_ld(q + j); qv = _mm_or_si128(qv, x); x86_st(qb + j, x); }
        for (; j < len2; j++) { qor |= q[j]; qb[j] = q[j]; }
        x86_st(qb + len2, _mm_setzero_si128()); x86_st(qb + len2 + 16, _mm_setzero_si128());
        s.q_has_n = (qor & 0xFC) != 0 || !_mm_testz_si128(qv, kFC);
        memcpy(s.qcache, q, (size_t)len2);
        s.qlen_c = len2;
        s.qhash = rescue_prune_neon::filter_query_key(qb, len2);
        s.qrel_c = Rel ? relx : -1;
        s.qk_c = KK;
        s.q_over = false;
        if (KK > 5) {
            if (!s.q_has_n && len2 >= KK) {
                for (int b = 0; b < len2; b += 16) x86_codes16(s.qbuf + b, s.qcode + b);
                if (Rel) rescue_prune_neon::filter_rel_kmer_table<KK>(s, qb, len2, off, relx);
                else rescue_prune_neon::filter_kmer_table<KK>(s, qb, len2, off);
            }
        } else if (!s.q_has_n && len2 >= 5) {
            memset(s.tab, 0, sizeof s.tab);
            memset(s.pres, 0, sizeof s.pres);
            for (int b = 0; b < len2; b += 16) x86_codes16(s.qbuf + b, s.qcode + b);
            if (!Rel) {
                for (int jj = 4; jj < len2; jj++) {
                    const int c = s.qcode[jj];
                    const uint32_t old = s.tab[c], occ = (old >> 16) + 1;
                    s.nxt[jj] = occ == 1 ? (int16_t)-1 : (int16_t)(off - (old & 0x1FFF));
                    s.tab[c] = occ << 16 | (uint32_t)(off - jj) | (occ == 1 ? 0 : 0x2000);
                    s.pres[c >> 3] |= (uint8_t)(1u << (c & 7));
                }
            } else {
                rescue_prune_neon::filter_rel_table(s, qb, len2, off, relx);
            }
        }
    }
    if ((orv & 0xFC) || !_mm_testz_si128(ov, kFC) || s.q_has_n) return FULL;
    if (Rel && s.q_over) return FULL;
    if (KK > 5 && (len1 < KK || len2 < KK)) return FULL;   // as the scalar filter
    if (len1 < 5 || len2 < 5) return B1;
    if (__builtin_expect(nd + 32 > X86Scratch::CAP, 0)) return FALLBACK;

    const __m128i IO = _mm_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7), k8 = _mm_set1_epi16(8);
    const int wm = KK == 5 ? x86_wide_mode() : 0;   // the wider stages (K = 5 only)
    // step 6 over 16 segments: the default weights, nd within x86_kadane256's arrays
    const bool wide_k = !Gen && nd <= 4096 && (wm & XW_KADANE256);

    // ---- 3. hit rows, 16 at a time; left-pack the hit rows and their codes ----
    int np;
    if (wm & XW_ROWS512) {
        x86_wide_note(XW_ROWS512);
        np = x86_hit_rows512(s.rbuf, s.pres, len1, s.PR, s.PC);
    } else if (wm & XW_ROWS256) {
        x86_wide_note(XW_ROWS256);
        np = x86_hit_rows256(s.rbuf, s.pres, len1, s.PR, s.PC, s.shuf, s.pc);
    } else {
        __m128i T[8];
        for (int t = 0; t < 8; t++) T[t] = x86_ld(s.pres + 16 * t);
        const __m128i P2 = _mm_setr_epi8(1, 2, 4, 8, 16, 32, 64, (char)128, 0, 0, 0, 0, 0, 0, 0, 0);
        const __m128i k1f = _mm_set1_epi8(0x1F), k7 = _mm_set1_epi8(7);
        uint16_t *rp = s.PR, *cp = s.PC;
        /* K > 5: a hit row's full K-mer code, code5(r) | (code5(r - 5) & (4^(KK-5) - 1)) << 10
         * (code5(r - 5)'s low bases are rb[r - 5], rb[r - 6], ...), with code5(r - 5) of the block's
         * rows from the previous block's codes (pc1, zero before block 0: those rows are below
         * KK - 1 and dropped). The chained prefilter as lean_neon_core's: a row's K-mer can occur
         * in the query only if the 5-mers of rows r - 1 .. r - (KK - 5) do, whose raw presence bits
         * sit in hr and in the previous block's (ph, above bit 16). */
        __m128i pc1 = _mm_setzero_si128();
        unsigned ph = 0;
        const __m128i kmk = _mm_set1_epi16((short)((1 << (2 * (KK - 5))) - 1));
        auto block = [&](int b, unsigned keep) {
            __m128i a0;
            const __m128i lo = x86_code_lo(s.rbuf + b, a0);
            // code >> 3 (0..127): a0 << 5 | lo >> 3 (the 16-bit shift pulls the next byte's low
            // bits into bits 5-7, masked off)
            const __m128i idx = _mm_or_si128(_mm_slli_epi16(a0, 5), _mm_and_si128(_mm_srli_epi16(lo, 3), k1f));
            // pres[idx]: PSHUFB reads idx bits 0-3 (bit 7 is clear); bits 4, 5, 6 pick the table
            // through PBLENDVB, which tests byte bit 7 (the 16-bit shifts put bit n there)
            const __m128i s4 = _mm_slli_epi16(idx, 3), s5 = _mm_slli_epi16(idx, 2), s6 = _mm_slli_epi16(idx, 1);
            const __m128i l01 = _mm_blendv_epi8(_mm_shuffle_epi8(T[0], idx), _mm_shuffle_epi8(T[1], idx), s4);
            const __m128i l23 = _mm_blendv_epi8(_mm_shuffle_epi8(T[2], idx), _mm_shuffle_epi8(T[3], idx), s4);
            const __m128i l45 = _mm_blendv_epi8(_mm_shuffle_epi8(T[4], idx), _mm_shuffle_epi8(T[5], idx), s4);
            const __m128i l67 = _mm_blendv_epi8(_mm_shuffle_epi8(T[6], idx), _mm_shuffle_epi8(T[7], idx), s4);
            const __m128i byte = _mm_blendv_epi8(_mm_blendv_epi8(l01, l23, s5), _mm_blendv_epi8(l45, l67, s5), s6);
            const __m128i bit = _mm_shuffle_epi8(P2, _mm_and_si128(lo, k7));
            const __m128i hit = _mm_cmpeq_epi8(_mm_and_si128(byte, bit), bit);
            const unsigned hr = (unsigned)_mm_movemask_epi8(hit);
            unsigned m16 = hr & keep;
            __m128i c0 = _mm_unpacklo_epi8(lo, a0), c1 = _mm_unpackhi_epi8(lo, a0);
            if (KK > 5) {
                const unsigned h32 = hr << 16 | ph;
                for (int j = 1; j <= KK - 5; j++) m16 &= h32 >> (16 - j);
                ph = hr;
                const __m128i p0 = _mm_alignr_epi8(c0, pc1, 6), p1 = _mm_alignr_epi8(c1, c0, 6);   // code5(r - 5)
                pc1 = c1;
                c0 = _mm_or_si128(c0, _mm_slli_epi16(_mm_and_si128(p0, kmk), 10));
                c1 = _mm_or_si128(c1, _mm_slli_epi16(_mm_and_si128(p1, kmk), 10));
            }
            const __m128i pos = _mm_add_epi16(IO, _mm_set1_epi16((short)b));
            const unsigned ml = m16 & 0xFF, mh = m16 >> 8;
            const __m128i shl = x86_ld(s.shuf[ml]), shh = x86_ld(s.shuf[mh]);
            x86_st(rp, _mm_shuffle_epi8(pos, shl));
            x86_st(cp, _mm_shuffle_epi8(c0, shl));
            rp += s.pc[ml]; cp += s.pc[ml];
            x86_st(rp, _mm_shuffle_epi8(_mm_add_epi16(pos, k8), shh));
            x86_st(cp, _mm_shuffle_epi8(c1, shh));
            rp += s.pc[mh]; cp += s.pc[mh];
        };
        // rows 0..3 have no 5-mer; the last block may extend past the window
        const int nfull = len1 >> 4;
        const unsigned tail = (1u << (len1 & 15)) - 1;
        if (nfull == 0) {
            block(0, 0xFFF0u & tail);
        } else {
            block(0, 0xFFF0u);
            for (int b = 16; b < nfull * 16; b += 16) block(b, 0xFFFFu);
            if (tail) block(nfull * 16, tail);
        }
        np = (int)(rp - s.PR);
    }
    if (KK > 5) {
        /* The prefiltered rows (their 5-mer suffix occurs in the query, PC their K-mer codes): keep
         * those whose K-mer does and that end one (row >= KK - 1), 8 at a time: the presence bits
         * through a gather of presk's 32-bit words, then a left-pack in place (the stores stay
         * below the next group's loads). Lanes past np read stale codes (< 4^KK) and are masked. */
        const int *__restrict pk = (const int *)s.presk.data();
        const __m256i k31 = _mm256_set1_epi32(31), one32 = _mm256_set1_epi32(1);
        const __m128i kmin = _mm_set1_epi16((short)(KK - 2));
        int m = 0;
        for (int k = 0; k < np; k += 8) {
            const __m128i r = x86_ld(s.PR + k), c = x86_ld(s.PC + k);
            const __m256i c32 = _mm256_cvtepu16_epi32(c);
            const __m256i w = _mm256_i32gather_epi32(pk, _mm256_srli_epi32(c32, 5), 4);
            const __m256i bit = _mm256_and_si256(_mm256_srlv_epi32(w, _mm256_and_si256(c32, k31)), one32);
            unsigned msk = (unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(bit, one32)));
            msk &= (unsigned)_mm_movemask_epi8(_mm_packs_epi16(_mm_cmpgt_epi16(r, kmin), _mm_setzero_si128()));
            if (np - k < 8) msk &= (1u << (np - k)) - 1;
            const __m128i sh = x86_ld(s.shuf[msk]);
            x86_st(s.PR + m, _mm_shuffle_epi8(r, sh));
            x86_st(s.PC + m, _mm_shuffle_epi8(c, sh));
            m += s.pc[msk];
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
    // ---- 4+5. accumulate hits (layer 1, then layers >= 2), as lean_neon ----
    int hits = np;
    const __m128i koff = _mm_set1_epi16((short)off), one16 = _mm_set1_epi16(1);
    auto pack_runs = [&](uint16_t *&bp, uint16_t *&dp, uint16_t *&rp, __m128i idx, __m128i d, __m128i r, unsigned m) {
        const __m128i sh = x86_ld(s.shuf[m]);
        x86_st(bp, _mm_shuffle_epi8(idx, sh));
        x86_st(dp, _mm_shuffle_epi8(d, sh));
        x86_st(rp, _mm_shuffle_epi8(r, sh));
        bp += s.pc[m]; dp += s.pc[m]; rp += s.pc[m];
    };
    // (valid & ~cont) lanes -> bits 0-7, sel lanes -> bits 8-15 (both are 0 / 0xFFFF per lane)
    auto mask2 = [](__m128i lo8, __m128i hi8) { return (unsigned)_mm_movemask_epi8(_mm_packs_epi16(lo8, hi8)); };
    int n;   // rows in the current layer >= 2 (R = s.RA, J = s.JA)
    {
        uint16_t *bp = s.B, *bdp = s.BD, *brp = s.BR, *mp = s.RA, *jp = (uint16_t *)s.JA;
        __m128i pR = _mm_setzero_si128(), pD = _mm_set1_epi16(-1), idx = IO;
        const __m128i vn = _mm_set1_epi16((short)np), k1fff = _mm_set1_epi16(0x1FFF), k2000 = _mm_set1_epi16(0x2000);
        const __m128i lo16 = _mm_set1_epi32(0xFFFF);
        const uint32_t *__restrict tab = KK > 5 ? s.tabk.data() : s.tab;
        const uint64_t CM = ((uint64_t)1 << (2 * KK)) - 1;   // the table's code mask
        // table entries of four codes (lanes past np hold stale codes: masked below)
        auto look4 = [tab, CM](const uint16_t *c) {
            uint64_t x;
            memcpy(&x, c, 8);
            const uint64_t a = tab[x & CM] | (uint64_t)tab[(x >> 16) & CM] << 32;
            const uint64_t b = tab[(x >> 32) & CM] | (uint64_t)tab[(x >> 48) & CM] << 32;
            return _mm_set_epi64x((long long)b, (long long)a);
        };
        long ex;   // gate: occurrences - 1 summed over the hit rows
        if (wm & XW_L1_512) {
            x86_wide_note(wm & (XW_L1_512 | XW_STAGE512));
            int nbd1 = 0;
            ex = x86_layer1_512(s.PR, s.PC, np, tab, off, max_hits, Rel, s.B, s.BD, s.BR, s.RA, (uint16_t *)s.JA, &nbd1, &n,
                                (wm & XW_STAGE512) ? s.XE : nullptr);
            if (ex < 0) return FULL;
            bp = s.B + nbd1;
        } else {
            __m128i extra = _mm_setzero_si128();   // (u32 lanes)
            for (int k0 = 0; k0 < np; k0 += 8, idx = _mm_add_epi16(idx, k8)) {
                const __m128i r = x86_ld(s.PR + k0);
                const __m128i e0 = look4(s.PC + k0), e1 = look4(s.PC + k0 + 4);
                const __m128i t = _mm_packus_epi32(_mm_and_si128(e0, lo16), _mm_and_si128(e1, lo16));
                const __m128i occ = _mm_packus_epi32(_mm_srli_epi32(e0, 16), _mm_srli_epi32(e1, 16));
                const __m128i tv = _mm_and_si128(t, k1fff);                     // off - j_last
                const __m128i d = _mm_add_epi16(r, tv);
                const __m128i rp = _mm_alignr_epi8(r, pR, 14), dp = _mm_alignr_epi8(d, pD, 14);
                pR = r; pD = d;
                const __m128i valid = _mm_cmplt_epi16(idx, vn);
                const __m128i cont = _mm_and_si128(_mm_cmpeq_epi16(r, _mm_add_epi16(rp, one16)), _mm_cmpeq_epi16(d, dp));
                const __m128i mu = _mm_and_si128(_mm_cmpeq_epi16(_mm_and_si128(t, k2000), k2000), valid);
                extra = _mm_add_epi32(extra, _mm_madd_epi16(_mm_and_si128(_mm_sub_epi16(occ, one16), valid), one16));
                const unsigned m = mask2(_mm_andnot_si128(cont, valid), mu);
                pack_runs(bp, bdp, brp, idx, d, r, m & 0xFF);
                const __m128i sh = x86_ld(s.shuf[m >> 8]);
                x86_st(mp, _mm_shuffle_epi8(r, sh));
                x86_st(jp, _mm_shuffle_epi8(Rel ? x86_ld(s.PC + k0) : _mm_sub_epi16(koff, tv), sh));   // Rel: the code
                mp += s.pc[m >> 8]; jp += s.pc[m >> 8];
                if ((k0 & 63) == 56 && k0 + 8 < np) {   // early FULL, every 64 rows (see above)
                    __m128i x = _mm_add_epi32(extra, _mm_srli_si128(extra, 8));
                    x = _mm_add_epi32(x, _mm_srli_si128(x, 4));
                    if ((long)(k0 + 8) + (uint32_t)_mm_cvtsi128_si32(x) > max_hits) return FULL;
                }
        }
        n = (int)(mp - s.RA);
        extra = _mm_add_epi32(extra, _mm_srli_si128(extra, 8));
        extra = _mm_add_epi32(extra, _mm_srli_si128(extra, 4));
        ex = (uint32_t)_mm_cvtsi128_si32(extra);
        }
        const long nh = (long)np + ex;   // hits over all layers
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
        // cnt is scanned up to the 8-segment round-up of nd (< nd + 64), or the 16-segment one
        // (< nd + 128) where step 6's Kadane scans run at AVX2 width (XW_KADANE256)
        memset(s.cnt, 0, ((wide_k ? (nd + 127) & ~127 : (nd + 63) & ~63) + 8) * sizeof(uint16_t));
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
    {
        uint16_t *R = s.RA, *R2 = s.RB;
        int16_t *J = s.JA, *J2 = s.JB;
        const int16_t *__restrict nxt = s.nxt;
        const uint32_t *__restrict ent = s.ENT;
        if (Rel) {   // Rel: J holds the code (read as u16: a K-mer code may exceed int16), then entry ids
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
        const __m128i m1 = _mm_set1_epi16(-1);
        while (n > 0) {
            hits += n;
            if (__builtin_expect(hits > HIT_CAP, 0)) return FALLBACK;
            int nbd, n2;
            if (!Rel && (wm & XW_LAYERS512)) {
                x86_wide_note(XW_LAYERS512);
                n2 = x86_layer_512(R, J, n, nxt, off, s.B, s.BD, s.BR, R2, J2, &nbd);
            } else {
                uint16_t *bp = s.B, *bdp = s.BD, *brp = s.BR, *rp2 = R2, *jp2 = (uint16_t *)J2;
                __m128i pR = _mm_setzero_si128(), pD = _mm_set1_epi16(-1), idx = IO;
                const __m128i vn = _mm_set1_epi16((short)n);
                for (int k0 = 0; k0 < n; k0 += 8, idx = _mm_add_epi16(idx, k8)) {
                    const __m128i r = x86_ld(R + k0);
                    __m128i jv, jn;
                    if (Rel) {
                        uint64_t j0, n0, j1, n1;
                        rescue_prune_neon::filter_ent4(ent, J + k0, j0, n0);
                        rescue_prune_neon::filter_ent4(ent, J + k0 + 4, j1, n1);
                        jv = _mm_set_epi64x((long long)j1, (long long)j0);
                        jn = _mm_set_epi64x((long long)n1, (long long)n0);
                    } else {
                        jv = x86_ld(J + k0);
                        jn = _mm_set_epi64x((long long)nxt4(J + k0 + 4), (long long)nxt4(J + k0));
                    }
                    const __m128i d = _mm_sub_epi16(_mm_add_epi16(r, koff), jv);
                    const __m128i rp = _mm_alignr_epi8(r, pR, 14), dp = _mm_alignr_epi8(d, pD, 14);
                    pR = r; pD = d;
                    const __m128i valid = _mm_cmplt_epi16(idx, vn);
                    const __m128i cont = _mm_and_si128(_mm_cmpeq_epi16(r, _mm_add_epi16(rp, one16)), _mm_cmpeq_epi16(d, dp));
                    const __m128i keep = _mm_and_si128(_mm_cmpgt_epi16(jn, m1), valid);
                    const unsigned m = mask2(_mm_andnot_si128(cont, valid), keep);
                    pack_runs(bp, bdp, brp, idx, d, r, m & 0xFF);
                    const __m128i sh = x86_ld(s.shuf[m >> 8]);
                    x86_st(rp2, _mm_shuffle_epi8(r, sh));
                    x86_st(jp2, _mm_shuffle_epi8(jn, sh));
                    rp2 += s.pc[m >> 8]; jp2 += s.pc[m >> 8];
            }
            nbd = (int)(bp - s.B);
            n2 = (int)(rp2 - R2);
            }
            s.B[nbd] = (uint16_t)n;
            uint16_t *__restrict cnt = s.cnt;
            int16_t *__restrict minrow = s.minrow;
            for (int k = 0; k < nbd; k++) {
                const int d = s.BD[k], row = s.BR[k], c = cnt[d], mr = minrow[d];
                minrow[d] = (int16_t)(c ? std::min(mr, row - (KK - 1)) : row - (KK - 1));
                cnt[d] = (uint16_t)(c + s.B[k + 1] - s.B[k]);
            }
            n = n2;
            std::swap(R, R2); std::swap(J, J2);
        }
    }

    // ---- 6. Kadane bounds as segment-transposed scans, as lean_neon (and its int16 headroom) ----
    const int L = ((nd + 63) >> 6) << 3, NT = 8 * L;
    if (Gen && (long)wt.a * hits + (long)wt.c * (NT + L) > 32000) return FALLBACK;
    const __m128i vwa = _mm_set1_epi16((short)wt.a), vwc = _mm_set1_epi16((short)(Gen ? wt.c : 1));
    const __m128i vwg = _mm_set1_epi16((short)(Gen ? wt.g : 2));
    const __m128i big = _mm_set1_epi16(32767), small = _mm_set1_epi16(-32768), zero = _mm_setzero_si128();
    if (wide_k) {
        x86_wide_note(XW_KADANE256);
        if (x86_kadane256(s.cnt, nd, minsc, s.P + 8, s.PM, s.bnd, s.mw, s.hw)) return B1;
    } else {
        __m128i CP, Mb, Xa;   // per segment: P before it; min(0, P before it); max P after it
        {
            __m128i p = zero, rm = big, mx = small, bestl = small;
            int16_t *__restrict TP = s.P + 8, *__restrict TM = s.PM;
            for (int t = 0; t < L; t += 8) {
                __m128i c[8];
                for (int k = 0; k < 8; k++) c[k] = x86_ld(s.cnt + k * L + t);
                x86_transpose8x8_s16(c);
                for (int k = 0; k < 8; k++) {
                    const __m128i w = _mm_subs_epu16(Gen ? _mm_mullo_epi16(c[k], vwa) : c[k], vwg);
                    p = _mm_add_epi16(p, _mm_sub_epi16(w, vwc));
                    x86_st(TP + (t + k) * 8, p);
                    x86_st(TM + (t + k) * 8, rm);            // segment-local exclusive running min
                    bestl = _mm_max_epi16(bestl, _mm_subs_epi16(p, rm));
                    rm = _mm_min_epi16(rm, p);
                    mx = _mm_max_epi16(mx, p);
                }
            }
            // carries across lanes (segments): exclusive prefix sum of the totals; exclusive prefix
            // min (with 0) of the segment minima; exclusive suffix max of the segment maxima
            __m128i x = p;
            x = _mm_add_epi16(x, _mm_slli_si128(x, 2));
            x = _mm_add_epi16(x, _mm_slli_si128(x, 4));
            x = _mm_add_epi16(x, _mm_slli_si128(x, 8));
            CP = _mm_slli_si128(x, 2);
            __m128i g = _mm_add_epi16(CP, rm);
            g = _mm_min_epi16(g, _mm_alignr_epi8(g, big, 14));
            g = _mm_min_epi16(g, _mm_alignr_epi8(g, big, 12));
            g = _mm_min_epi16(g, _mm_alignr_epi8(g, big, 8));
            Mb = _mm_min_epi16(_mm_slli_si128(g, 2), zero);         // lane 0: min(0, nothing) = 0
            const __m128i h = _mm_add_epi16(CP, mx);
            __m128i hs = _mm_max_epi16(h, _mm_alignr_epi8(small, h, 2));
            hs = _mm_max_epi16(hs, _mm_alignr_epi8(small, hs, 4));
            hs = _mm_max_epi16(hs, _mm_alignr_epi8(small, hs, 8));
            Xa = _mm_alignr_epi8(small, hs, 2);
            // max fwd over segment s = max(local best, max P in s - Mb)
            const __m128i best = _mm_max_epi16(bestl, _mm_sub_epi16(h, Mb));
            if ((Gen ? wt.base : 7) + x86_hmax16(best) < minsc) return B1;
    }
    // Backward: SX, PM and bnd per segment step, with lean_neon's per-segment constants moved out
    // of the loop (exact in int16 while hits <= HIT_CAP, or under Gen the guard above; see
    // lean_neon), bnd transposed back to diagonal order.
    {
        const __m128i vbase = _mm_set1_epi16((short)(Gen ? wt.base : 7));
        const int16_t *__restrict TP = s.P + 8, *__restrict TM = s.PM;
        const __m128i Xl = _mm_subs_epi16(Xa, CP), Ml = _mm_sub_epi16(Mb, CP);
        __m128i sx = Xl;
        for (int t = L - 8; t >= 0; t -= 8) {
            __m128i bd[8];
            for (int k = 7; k >= 0; k--) {
                const int o = (t + k) * 8;
                sx = _mm_max_epi16(sx, x86_ld(TP + o));
                bd[k] = _mm_add_epi16(vbase, _mm_sub_epi16(sx, _mm_min_epi16(Ml, x86_ld(TM + o))));
            }
            x86_transpose8x8_s16(bd);
            for (int k = 0; k < 8; k++) x86_st(s.bnd + k * L + t, bd[k]);
        }
        // Bitsets from the diagonal-major arrays, 16 diagonals per step: mw = {bnd >= minsc},
        // hw = mw and {cnt > 0} (cnt <= hits <= HIT_CAP here, so the signed compare is exact).
        const __m128i tm1 = _mm_set1_epi16((short)(minsc - 1));
        uint8_t *mb = (uint8_t *)s.mw, *hbb = (uint8_t *)s.hw;
        for (int x0 = 0; x0 < NT; x0 += 16) {
            const unsigned m = (unsigned)_mm_movemask_epi8(_mm_packs_epi16(
                _mm_cmpgt_epi16(x86_ld(s.bnd + x0), tm1), _mm_cmpgt_epi16(x86_ld(s.bnd + x0 + 8), tm1)));
            const unsigned c = (unsigned)_mm_movemask_epi8(_mm_packs_epi16(
                _mm_cmpgt_epi16(x86_ld(s.cnt + x0), zero), _mm_cmpgt_epi16(x86_ld(s.cnt + x0 + 8), zero)));
            const uint16_t mm = (uint16_t)m, hh = (uint16_t)(m & c);
            memcpy(mb + (x0 >> 3), &mm, 2);
            memcpy(hbb + (x0 >> 3), &hh, 2);
        }
        // drop the pad diagonals [nd, NT) from mw (hw has none: cnt = 0 there), as lean_neon
        if (nd & 7) mb[nd >> 3] &= (uint8_t)((1u << (nd & 7)) - 1);
        memset(mb + ((nd + 7) >> 3), 0, (NT >> 3) - ((nd + 7) >> 3) + 16);
        memset(hbb + (NT >> 3), 0, 16);
    }
    }

    // ---- 7. components (runs of mw) with a hit, as lean_neon ----
    int hi = -1, lo = 32767, nc = 0;
    for (int d = bitset_next(s.mw, 0, nd, 0); d < nd;) {
        const int a = d, b = bitset_next(s.mw, a, nd, ~0ull);
        const int dmax = bitset_last(s.hw, a, b);
        if (dmax >= 0) {
            const __m128i va1 = _mm_set1_epi16((short)(a - 1)), vb = _mm_set1_epi16((short)b);
            __m128i mx = small, mn = big;
            // one block of 8 diagonals; in = lanes inside [a, b) (all of them for inner blocks)
            auto block = [&](int x, __m128i in) {
                const __m128i c = x86_ld(s.cnt + x);
                mx = _mm_max_epi16(mx, _mm_blendv_epi8(small, x86_ld(s.bnd + x), in));
                mn = _mm_min_epi16(mn, _mm_blendv_epi8(big, x86_ld(s.minrow + x), _mm_and_si128(in, _mm_cmpgt_epi16(c, zero))));
            };
            auto edge = [&](int x) {
                const __m128i pos = _mm_add_epi16(IO, _mm_set1_epi16((short)x));
                block(x, _mm_and_si128(_mm_cmpgt_epi16(pos, va1), _mm_cmpgt_epi16(vb, pos)));
            };
            const int x0 = a & ~7, x1 = b & ~7;
            edge(x0);
            for (int x = x0 + 8; x < x1; x += 8) block(x, _mm_set1_epi16(-1));
            if (x1 > x0 && x1 < b) edge(x1);
            const int ub = x86_hmax16(mx), i0 = x86_hmin16(mn);
            lo = std::min(lo, i0);
            hi = std::max(hi, (dmax - off) + quanta - 1 + (Gen ? wt.tail(ub, minsc) : std::max(0, ub - minsc - 2)));
            if (nc < X86Scratch::COMP_CAP) s.comps[nc] = Comp{a, b, ub, i0, dmax};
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

// The general-weights, --meth relation and K > 5 cores out of line, as lean_neon_core_gen.
template <bool Gen, bool Rel, int KK = 5>
static Kind __attribute__((noinline)) lean_x86_core_gen(const Job &jb, X86Scratch &s, int &hb, int &he,
                                                        int max_hits, int minsc, const Wt &wt, int relx)
{
    return lean_x86_core<Gen, Rel, KK>(jb, s, hb, he, max_hits, minsc, wt, relx);
}
// The K > 5 cores, as lean_neon_kmer.
template <bool Rel>
static inline Kind lean_x86_kmer(const Job &jb, X86Scratch &s, int &hb, int &he, int max_hits, int minsc,
                                 const Wt &wt, int relx)
{
    return wt.K == 6 ? lean_x86_core_gen<true, Rel, 6>(jb, s, hb, he, max_hits, minsc, wt, relx)
         : wt.K == 7 ? lean_x86_core_gen<true, Rel, 7>(jb, s, hb, he, max_hits, minsc, wt, relx)
         : wt.K == 8 ? lean_x86_core_gen<true, Rel, 8>(jb, s, hb, he, max_hits, minsc, wt, relx)
                     : FALLBACK;
}
// lean_x86_core behind the repeat memo, as lean_neon; relx >= 0 runs the --meth relation, wt.K > 5
// the K-mer instantiations (under the relation too).
static inline Kind lean_x86(const Job &jb, X86Scratch &s, int &hb, int &he, int max_hits, int minsc,
                            const Wt &wt, int relx = -1)
{
    return lean_memo(jb, s, hb, he, max_hits, minsc, wt, relx,
                     [](const Job &j, X86Scratch &t, int &b, int &e, int mh, int ms, const Wt &w, int rx) {
                         if (w.K != 5)
                             return rx >= 0 ? lean_x86_kmer<true>(j, t, b, e, mh, ms, w, rx)
                                            : lean_x86_kmer<false>(j, t, b, e, mh, ms, w, -1);
                         if (rx < 0)
                             return w.dflt() ? lean_x86_core<false, false>(j, t, b, e, mh, ms, w, -1)
                                             : lean_x86_core_gen<true, false>(j, t, b, e, mh, ms, w, -1);
                         return w.dflt() ? lean_x86_core_gen<false, true>(j, t, b, e, mh, ms, w, rx)
                                         : lean_x86_core_gen<true, true>(j, t, b, e, mh, ms, w, rx);
                     });
}

}  // namespace rescue_prune_x86

#endif  // __AVX2__ (rescue_prune.h dispatches here only on AVX2 builds)
#endif
