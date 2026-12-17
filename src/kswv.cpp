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

Authors: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>
*****************************************************************************************/

#include <stddef.h>
#include <string.h>
#include <unistd.h>
#include "kernel_dispatch.h"
#include "kswv.h"
#include "limits.h"
#include "utils.h"  /* xassert: release-active invariant guard; err_fatal_quick */
#include "rescue_env.h"
#include "simd_dispatch.h"  /* bwa3_kswv_avx2_rowpair_*, bwa3_kswv_avx512_addc_*: per-CPU kswv defaults */
#include <mutex>
extern int bwa_verbose;   /* declared in bwa.h; the -v 3 line of rescue_rowpair_avx2_enabled */

/* Column blocking for the u8 kernels' post-row query-end recovery. The row's
 * running max is checkpointed every QE_BLK columns, so the recovery scans only
 * the block(s) holding the max instead of the whole row. Measured on a
 * 5M-read WGS slice at 64 lanes: 68.1 % of the rows that need a query end
 * resolve inside a single block and 89.6 % within two (mean 1.50), cutting
 * the scan from 160 columns to ~34 -- 4.7x. QE_BLK=16 is the flat part of
 * that curve; 8 is a wash and 32 is
 * worse, because halving the block-index sweep doubles the block being scanned.
 *
 * QE_MAXBLK bounds the checkpoint array. In the 8-bit kernels ncol cannot exceed
 * 256 -- the u8 admission bound (matesw_use_u8) caps the real query at len2 <=
 * 250, whose padded quantum8 is at most 256 -- so 256/QE_BLK blocks plus one for
 * a partial tail is always enough. */
#define QE_BLK    16
#define QE_MAXBLK (256 / QE_BLK + 1)

/* ARM/NEON support */
#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
#include "neon_utils.h"
#include "simd_compat.h"
#endif


// ------------------------------------------------------------------------------------
// MACROs for vector code
#if MAINY
uint64_t prof[10][112];
#else
extern uint64_t prof[10][112];
#endif

#define AMBIG_ 4  // ambiguous base
// for 16 bit
#define DUMMY1_ 4
#define DUMMY2_ 5
#define DUMMY3 26
#define AMBR16 15
#define AMBQ16 16
// for 8-bit
#define DUMMY8 8
/* Query-tail pad codes for the 8-bit kernels. A query byte is 0-3, AMBQ (8, the
 * remapped N, which a read '-' is too) or the 0xFF pad, so the pad
 * on [len2, quantum) must be a value none of those can take, with bit 7 clear
 * (the boundary mask must not zero it) and distinct from FREED_INACTIVE8. The
 * kernels elide the pad test below the group's jdummy on the grounds that no
 * lane can hold the pad there (compute_jdummy); a query byte that equalled the
 * pad would be table-scored below jdummy and pad-scored from it, and jdummy
 * depends on the other lanes' len2, so the score would depend on the group.
 *
 * NEON_QPAD8 additionally XORs every reference code (0-3, AMBR = 4) to an index
 * >= 16: vqtbl1q_u8 returns 0 for such indices, so the USQADD kernel body scores
 * the pad as a zero delta straight out of the score gather, with no compare and
 * no blend. X86_QPAD8 cannot do that, because pshufb masks its index to four
 * bits (16 would read entry 0), so the AVX2/AVX-512BW kernels always blend the
 * pad to `shift`; which table entry its xor (or, under the additive code, its
 * sum; see avx2_addc_recode) reads does not matter. (The 5 the
 * x86 kernels used before collided with '-', which nst_nt4_table encoded as 5
 * before it mapped '-' to N.) */
#define NEON_QPAD8 16
#define X86_QPAD8  6
#define AMBRQ 0xFF
#define AMBR 4
#define AMBQ 8

#if defined(__AVX2__)
/* Tiled SoA packing for the AVX2 / AVX-512BW 8-bit batch wrappers (the
 * strided byte scatter they replaced is byte-for-byte reproduced). */
#include "x86_soa_pack.h"
#endif

#include "kswv_quantum.h"
#include "kswv_score2.h"

/* Query-padding contract, shared by the batch wrappers and the kernels.
 *
 * A lane's query occupies columns [0, len2); the wrapper pads [len2, quantum)
 * with the ambiguous-query code (X86_QPAD8 in the x86 8-bit kernels, NEON_QPAD8 in
 * the NEON 8-bit kernel, DUMMY3 in the 16-bit ones) and every column from the
 * lane's quantum out to the group's
 * widest quantum with the high-bit sentinel (0xFF / 0xFFFF). The
 * kernels must therefore zero the DP diagonal term on any cell whose query
 * byte has bit 7 set, and can derive the FIRST such column for a whole group
 * as min(query_quantum(len2)) over its lanes.
 *
 * Both halves read the quantum from kswv_quantum.h so the fill and the mask can
 * never disagree (and neither can the rescue-pruning filter's hull, which uses
 * the same quantum): the lane count is the 8-bit SSE lane width (16) for the
 * 8-bit kernels and the 16-bit one (8) for the 16-bit kernels, matching bwa-mem2. */
static inline int query_quantum8(int len2)  { return kswv_query_quantum8(len2); }
static inline int query_quantum16(int len2) { return kswv_query_quantum16(len2); }

/* The x86 u8 wrappers over-allocate the per-call query SoA by this much and
 * place it with kswv_query_soa_place. */
#define KSWV_QUERY_SOA_SLACK 4096

/* The address in raw[0, KSWV_QUERY_SOA_SLACK) that is 3 KiB past `rails`
 * modulo 4 KiB, so the query SoA sits off all three column rails (0, 1 and
 * 2 KiB; see the constructor) whatever offset the allocator gave either block.
 * It keeps the rails' alignment (the block is 128-byte aligned, and so is
 * 3 KiB). */
static inline uint8_t *kswv_query_soa_place(uint8_t *raw, const void *rails)
{
    const uintptr_t want = ((uintptr_t) rails + 3072) & 4095;
    return raw + ((want - ((uintptr_t) raw & 4095)) & 4095);
}

/* Why the two query pads differ, since only one of them is inert:
 *   [len2, quantum)      X86_QPAD8 / NEON_QPAD8 -> sbt = shift (0 in the USQADD
 *                        form), i.e. m11 = h00. This
 *                        reproduces ksw_qinit's profile-0 padding out to
 *                        slen*p (ksw.cpp:103) -- scalar ksw computes these
 *                        columns and scans them when picking qe (ksw.cpp:221),
 *                        so they are part of the answer and MUST be computed.
 *                        query_quantum8/16 IS ksw's slen*p.
 *   [quantum, maxLen2]   0xFF/0xFFFF. Pure SoA batching slack with no scalar
 *                        counterpart, so it must contribute NOTHING. Padding
 *                        it with the query pad instead would carry the diagonal
 *                        undamped down-right across rows and can become a
 *                        later row's maximum -- clearing minsc and inventing a
 *                        second-best score. The high bit is what lets the
 *                        kernels zero m11 there instead.
 * A lane's own inert region therefore starts at query_quantum, and a whole
 * group's starts at the min over its lanes. */

/* First column of a group at which ANY lane can hold the query pad byte
 * (X86_QPAD8 in the x86 8-bit kernels, NEON_QPAD8 in the NEON 8-bit kernel):
 *
 *     min{ len2 : query_quantum8(len2) > len2 }   over the group's lanes
 *
 * The pad value differs by tier but the column it first appears at does not, so
 * this derivation is tier-shared. A lane writes that pad only on [len2, quantum),
 * so a lane whose len2 is already
 * a multiple of 16 contributes no such column at all and is skipped. Below the
 * minimum, the per-cell "is this the query's tail padding?" test cannot
 * fire on any lane, so the 8-bit kernels elide it there. That holds only because
 * no query byte can equal the pad code (see X86_QPAD8 / NEON_QPAD8): a base that
 * did would be scored differently on either side of a column that depends on
 * the other lanes. This is not a claim about what that test COMPUTES -- it is
 * that no input below the returned column can select it, so the bytes written
 * are identical either way.
 *
 * `cap` clamps the result to the range the caller actually subdivides: the NEON
 * and AVX-512BW kernels pass jsplit, because a group can have a jdummy above
 * jsplit (one lane padding from a long len2 while another has a short
 * exact-multiple len2) and splitting the expensive range as well would cost
 * more loop bodies than it saves. The AVX2 kernel's original body has no
 * jsplit range and passes ncol, which the initial value already satisfies; its
 * FScan body passes jsplit, like the others.
 *
 * `width` is the caller's lane count rather than SIMD_WIDTH8 directly so the
 * three kernels share one definition of a derivation the pad-test elision's
 * correctness rests on -- three hand-maintained copies is how one tier comes to
 * drift from the others. */
static inline int compute_jdummy(const SeqPair *p, int width, int ncol, int cap)
{
    int jdummy = ncol;
    for (int l = 0; l < width; l++) {
        const int len2_l = p[l].len2;
        if (query_quantum8(len2_l) > len2_l && len2_l < jdummy) jdummy = len2_l;
    }
    return jdummy < cap ? jdummy : cap;
}

/* jsplit: the first column any lane pads with the query sentinel (0xFF / 0xFFFF),
 * i.e. min over the group's lanes of the query quantum -- query_quantum8 for the
 * 8-bit kernels, query_quantum16 for the 16-bit ones (i16 = true) -- capped at
 * ncol. Below it no query byte can carry the pad, so the query half of the
 * boundary mask is dead there. One definition for every kernel, for the reason
 * compute_jdummy gives. */
static inline int compute_jsplit(const SeqPair *p, int width, int ncol, bool i16)
{
    int jsplit = ncol;
    for (int l = 0; l < width; l++) {
        const int quanta = i16 ? query_quantum16(p[l].len2) : query_quantum8(p[l].len2);
        if (quanta < jsplit) jsplit = quanta;
    }
    return jsplit;
}

/* Real (non-dummy) lanes of the group starting at po_ind. The batch drivers pad
 * the last group out to the SIMD width with dummy lanes (len1 == len2 == 0,
 * h0 == 0) whose results are never read back. Taking jsplit and jdummy over the
 * real lanes only lets a partial group run the mask-free column range like a
 * full one: below the real lanes' minimum quantum only a dummy lane can carry
 * the query pad, so the query half of the mask there changes dummy cells only.
 * Those cells are no longer zeroed, though -- a dummy lane's reference and query
 * are both 0xFF, which the score table reads as a match -- so each u8 kernel
 * also excludes the dummy lanes from its gmax/te/qe update (frozen from row 0,
 * see kswv_dummy_lane_bytes). Their gmax then stays 0, as it did when every
 * cell was masked, so they still never end the batch early (no KSW_XSTOP
 * target, no saturation) and never trigger a query-end rescan. */
static inline int kswv_real_lanes(int po_ind, int32_t numPairs, int width)
{
    const int n = numPairs - po_ind;
    return n < width ? n : width;
}

/* 0xFF for each dummy lane (l >= nreal), 0x00 for each real one. */
static inline void kswv_dummy_lane_bytes(uint8_t *out, int width, int nreal)
{
    for (int l = 0; l < width; l++) out[l] = l >= nreal ? 0xFF : 0x00;
}

/* "No freed cell active on this lane" markers for the freed-cell (--meth)
 * blend, one per kernel width. Each must be a value a query byte can never
 * take, so the blend provably never fires on a lane with no active freed cell:
 *   8-bit   s2 holds 0-3, X86_QPAD8(6) or NEON_QPAD8(16), AMBQ(8), or the 0xFF pad -> 0xFE
 *   16-bit  s2 holds 0-3, AMBQ16(16), DUMMY3(26), or the 0xFFFF pad -> 0x7FFF
 * Both deliberately avoid the pad value itself. Aliasing it would make the
 * blend fire on every padded column, leaving correctness dependent on the
 * boundary mask zeroing m11 there -- two mechanisms propping each other up.
 * Spelled as #define to match the sentinel block above (X86_QPAD8/AMBQ/...). */
#define FREED_INACTIVE8  0xFE
#define FREED_INACTIVE16 0x7FFF


// -----------------------------------------------------------------------------------
#if __AVX512BW__

/* The u8 cell's table index: s1 ^ s2 (xor code), or under AddC the saturating
 * sum of the row's additive code and s2 (see kswv512_addc_recode). Reads the
 * enclosing kernel's AddC template parameter. */
#define KSWV_X86_U8_IDX512(S1, S2) \
    (AddC ? _mm512_adds_epu8((S1), (S2)) : _mm512_xor_si512((S1), (S2)))

/* BND is the boundary mask: bit 7 set in the reference base (rows past len1) or
 * the query base (columns past this lane's quantum) marks a padding cell whose
 * diagonal term must be zeroed. Callers pass the hoisted per-row
 * rowboundary512 below jsplit, where no query byte can carry the high bit, and
 * the full per-cell movepi8_mask(or(s1,s2)) from jsplit on. */
#define MAIN_SAM_CODE8_OPT(s1, s2, h00, h11, e11, f11, f21, max512, sft512, BND, \
                           NEED_DUMMY)                                  \
    {                                                                   \
        __m512i sbt11, xor11;                                           \
        xor11 = KSWV_X86_U8_IDX512(s1, s2);                             \
        sbt11 = _mm512_shuffle_epi8(permSft512, xor11);                 \
        /* Query-pad test; provably unselectable below jdummy, so the   \
         * cmp+blend pair is elided there. See the jdummy derivation in \
         * the u8 kernel. */                                            \
        if (NEED_DUMMY) {                                               \
            __mmask64 cmpq = _mm512_cmpeq_epu8_mask(s2, qpad512);       \
            sbt11 = _mm512_mask_blend_epi8(cmpq, sbt11, sft512);        \
        }                                                               \
        if (HasFreed && !AddC) {                                        \
            /* One compare + one blend against the per-row active_frread512   \
             * target (built once per row); FREED_INACTIVE8 lanes never match \
             * any s2 value. Fewer ops than the two-blend form and, unlike the\
             * mask-OR collapse, no serializing kor on the blend's input.     \
             * The blend target is freedval512 (fr_val biased by +shift), so  \
             * NEUTRAL's zero-scored conversion cell uses the same path. */   \
            __mmask64 freed = _mm512_cmpeq_epi8_mask(s2, active_frread512); \
            sbt11 = _mm512_mask_blend_epi8(freed, sbt11, freedval512);  \
        }                                                               \
        __mmask64 cmp = (BND);                                          \
        __m512i m11 = _mm512_adds_epu8(h00, sbt11);                     \
        m11 = _mm512_mask_blend_epi8(cmp, m11, zero512);                \
        m11 = _mm512_subs_epu8(m11, sft512);                            \
        h11 = _mm512_max_epu8(m11, e11);                                \
        h11 = _mm512_max_epu8(h11, f11);                                \
        /* Row max only; the query-end column is recovered after the row \
         * from the QE_BLK checkpoints. See kswv_neon_u8_impl. */        \
        imax512 = _mm512_max_epu8(imax512, h11);                        \
        __m512i gapE512 = _mm512_subs_epu8(h11, oe_ins512);             \
        e11 = _mm512_subs_epu8(e11, e_ins512);                          \
        e11 = _mm512_max_epu8(gapE512, e11);                            \
        __m512i gapD512 = _mm512_subs_epu8(h11, oe_del512);             \
        f21 = _mm512_subs_epu8(f11, e_del512);                          \
        f21 = _mm512_max_epu8(gapD512, f21);                            \
    }

#define MAIN_SAM_CODE16_OPT(s1, s2, h00, h11, e11, f11, f21, max512)    \
    {                                                                   \
        __m512i sbt11, xor11, or11;                                     \
        xor11 = _mm512_xor_si512(s1, s2);                               \
        sbt11 = _mm512_permutexvar_epi16(xor11, perm512);               \
        if (HasFreed) {                                                 \
            /* One compare + one blend against the per-row active_frread512   \
             * target (built once per row); FREED_INACTIVE16 lanes never      \
             * match a real u16 s2 (0-3/AMBQ16=16/DUMMY3=26/0xFFFF pad). */   \
            __mmask32 freed = _mm512_cmpeq_epi16_mask(s2, active_frread512); \
            sbt11 = _mm512_mask_blend_epi16(freed, sbt11, freedval512); \
        }                                                               \
        __m512i m11 = _mm512_add_epi16(h00, sbt11);                     \
        or11 =  _mm512_or_si512(s1, s2);                                \
        __mmask64 cmp = _mm512_movepi8_mask(or11);                      \
        m11 = _mm512_mask_blend_epi8(cmp, m11, zero512);                \
        h11 = _mm512_max_epi16(m11, e11);                               \
        h11 = _mm512_max_epi16(h11, f11);                               \
        h11 = _mm512_max_epi16(h11, zero512);                           \
        __mmask32 cmp0 = _mm512_cmpgt_epi16_mask(h11, imax512);         \
        imax512 = _mm512_max_epi16(imax512, h11);                       \
        iqe512 = _mm512_mask_blend_epi16(cmp0, iqe512, l512);           \
        __m512i gapE512 = _mm512_sub_epi16(h11, oe_ins512);             \
        e11 = _mm512_sub_epi16(e11, e_ins512);                          \
        e11 = _mm512_max_epi16(gapE512, e11);                           \
        __m512i gapD512 = _mm512_sub_epi16(h11, oe_del512);             \
        f21 = _mm512_sub_epi16(f11, e_del512);                          \
        f21 = _mm512_max_epi16(gapD512, f21);                           \
    }

/* FScan twins of MAIN_SAM_CODE8_OPT / MAIN_SAM_CODE16_OPT: G = max(m11, f11)
 * (int16: max(m11, f11, 0)), H = max(G, e11), one T = G - oe opening both
 * gaps, row max (16-bit: and strict-greater argmax) over G. The originals open
 * both gaps from H; E's extra term, e11 - oe, is dominated by e11 - e_ins, so
 * e' is unchanged and f' loses only the E -> F transition -- byte-identical by
 * the argument at KSWV_NEON_U8_CELL_PAIR_FS (int16: KSWV_NEON_16_CELL_FS).
 *
 * Only the query half of the boundary mask survives, and only from jsplit on
 * (APPLY_BND); the reference half is dropped as argued in the note above
 * kswv_neon_u8. On a pad row the u8 pshufb returns 0 (bit 7 of the xor index
 * is set), so m11 = sat(h00 - shift) <= h00 (h00 under the X86_QPAD8 blend); the
 * i16 permutexvar reads the xor's low five bits, entries 5 (DUMMY3), 15
 * (AMBQ16) and 28-31 (bases) of the table, all 0 or w_ambig = -1, so
 * m11 <= h00. The pad corner (xor 0, the match entry) is a pad column, still
 * masked. The mask folds into the diagonal add as a zero-masking add over the
 * lanes whose s2 is not the pad, in place of a compare-to-mask and a blend.
 *
 * act and imax name the row's freed-cell target and running row max, so the
 * two-row sweep of kswv512_u8_impl can run the cell once per row of a pair.
 * The row-invariant constants still come from the enclosing scope by name:
 * permS512 / permSft512, qpad512, zero512, sft512, highbit512, oe512, e_ins512,
 * e_del512 and freedval512 (one value for both rows), plus the Sgn and HasFreed
 * template parameters.
 *
 * PADC: a column of the all-pad range [jzero, jsplit) of the signed-domain body,
 * where every real lane's query byte is X86_QPAD8, so the NEED_DUMMY blend makes
 * the score 0 and _mm512_adds_epi8(h00, 0) == h00: m11 is the diagonal as is
 * (see jzero in kswv512_u8_impl). */
#define MAIN_SAM_CODE8_FS(s1, s2, h00, h11, e11, f11, f21, act, imax, APPLY_BND, NEED_DUMMY, PADC) \
    {                                                                   \
        __m512i m11;                                                    \
        if ((PADC) && Sgn) {                                            \
            m11 = (h00);                                                \
        } else {                                                        \
        __m512i sbt11 = _mm512_shuffle_epi8(Sgn ? permS512 : permSft512, KSWV_X86_U8_IDX512(s1, s2)); \
        if (NEED_DUMMY)                                                 \
            sbt11 = _mm512_mask_blend_epi8(_mm512_cmpeq_epu8_mask(s2, qpad512), \
                                           sbt11, Sgn ? zero512 : sft512); \
        if (HasFreed && !AddC)                                          \
            sbt11 = _mm512_mask_blend_epi8(                             \
                _mm512_cmpeq_epi8_mask(s2, act), sbt11, freedval512);   \
        if (Sgn) {                                                      \
            m11 = APPLY_BND                                             \
                ? _mm512_mask_adds_epi8(highbit512, _mm512_testn_epi8_mask(s2, highbit512), h00, sbt11) \
                : _mm512_adds_epi8(h00, sbt11);                         \
        } else {                                                        \
            m11 = APPLY_BND                                             \
                ? _mm512_maskz_adds_epu8(_mm512_testn_epi8_mask(s2, highbit512), h00, sbt11) \
                : _mm512_adds_epu8(h00, sbt11);                         \
            m11 = _mm512_subs_epu8(m11, sft512);                        \
        }                                                               \
        }                                                               \
        const __m512i g11 = Sgn ? _mm512_max_epi8(m11, f11) : _mm512_max_epu8(m11, f11); \
        const __m512i t11 = Sgn ? _mm512_subs_epi8(g11, oe512) : _mm512_subs_epu8(g11, oe512); \
        h11 = Sgn ? _mm512_max_epi8(g11, e11) : _mm512_max_epu8(g11, e11); \
        imax = Sgn ? _mm512_max_epi8(imax, g11) : _mm512_max_epu8(imax, g11); \
        e11 = Sgn ? _mm512_max_epi8(t11, _mm512_subs_epi8(e11, e_ins512)) \
                  : _mm512_max_epu8(t11, _mm512_subs_epu8(e11, e_ins512)); \
        f21 = Sgn ? _mm512_max_epi8(t11, _mm512_subs_epi8(f11, e_del512)) \
                  : _mm512_max_epu8(t11, _mm512_subs_epu8(f11, e_del512)); \
    }

#define MAIN_SAM_CODE16_FS(s1, s2, h00, h11, e11, f11, f21, APPLY_BND)  \
    {                                                                   \
        __m512i sbt11 = _mm512_permutexvar_epi16(_mm512_xor_si512(s1, s2), perm512); \
        if (HasFreed)                                                   \
            sbt11 = _mm512_mask_blend_epi16(                            \
                _mm512_cmpeq_epi16_mask(s2, active_frread512), sbt11, freedval512); \
        __m512i m11 = APPLY_BND                                         \
            ? _mm512_maskz_add_epi16(_mm512_cmpge_epi16_mask(s2, zero512), h00, sbt11) \
            : _mm512_add_epi16(h00, sbt11);                             \
        const __m512i g11 = _mm512_max_epi16(_mm512_max_epi16(m11, f11), zero512); \
        const __m512i t11 = _mm512_sub_epi16(g11, oe512);               \
        h11 = _mm512_max_epi16(g11, e11);                               \
        __mmask32 cmp0 = _mm512_cmpgt_epi16_mask(g11, imax512);         \
        imax512 = _mm512_max_epi16(imax512, g11);                       \
        iqe512 = _mm512_mask_blend_epi16(cmp0, iqe512, l512);           \
        e11 = _mm512_max_epi16(t11, _mm512_sub_epi16(e11, e_ins512));   \
        f21 = _mm512_max_epi16(t11, _mm512_sub_epi16(f11, e_del512));   \
    }

#endif

/* Report "no second-best" (score2 = te2 = -1) for every pair of the batch, as
 * the score2 scan does for a lane it skips. Used where the scan cannot run:
 *
 *   - qmax <= 0. The scan's window is score / qmax around the best row, where
 *     qmax is the largest substitution score. The scores are stored as int8_t,
 *     so a match score of 128 or more wraps, and qmax can come out 0 (for
 *     example -A 128 or -A 256 with the default mismatch scaling). Dividing by
 *     it raises SIGFPE on x86 and is undefined behaviour on every tier; with no
 *     positive substitution score there is no window to exclude either.
 *   - a batch with no live lane: in the 16-bit kernels no lane scored above
 *     0, so every lane's te stays -1 and the scan would write -1 for each of
 *     them; in the 8-bit kernels every lane saturated, which the u8 admission
 *     (matesw_use_u8, kswv_u8_saturation_guard) rules out for an accepted
 *     scoring. Returning without the write would leave score2 and te2 as
 *     whatever the batch's result buffer held, and the rescue reads score2 as
 *     the hit's csub. */
static inline void kswv_score2_none(const SeqPair *p, kswr_t *aln, int po_ind,
                                    int32_t numPairs, int width)
{
    for (int l = 0; l < width && (po_ind + l) < numPairs; l++) {
        aln[p[l].regid].score2 = -1;
        aln[p[l].regid].te2    = -1;
    }
}

// constructor
kswv::kswv(const int o_del, const int e_del, const int o_ins,
           const int e_ins, const int8_t w_match, const int8_t w_mismatch,
           int numThreads, int32_t maxRefLen = MAX_SEQ_LEN_REF_SAM,
           int32_t maxQerLen = MAX_SEQ_LEN_QER_SAM)
{

    this->m = 5;
    this->o_del = o_del;
    this->o_ins = o_ins;
    this->e_del = e_del;
    this->e_ins = e_ins;
    
    this->w_match    = w_match;
    this->w_mismatch = w_mismatch;
    this->w_open     = o_del;  // redundant, used in vector code.
    this->w_extend   = e_del;  // redundant, used in vector code.
    this->w_ambig    = DEFAULT_AMBIG;
    this->g_qmax = max_(w_match, w_mismatch);
    this->g_qmax = max_(this->g_qmax, w_ambig);

    this->maxRefLen = maxRefLen + 16;
    this->maxQerLen = maxQerLen + 16;
    
    this->swTicks = 0;
    setupTicks = 0;
    sort1Ticks = 0;
    swTicks = 0;
    sort2Ticks = 0;

    /* The three column rails share one block, 1 KiB apart modulo 4 KiB. A u8
     * cell stores H1[j+1] and F[j+1] while the next cell loads H0[j+1] and the
     * query SoA at j+1. Three same-size allocations can come back at one
     * offset modulo 4 KiB (the allocator decides), and then those loads match
     * the in-flight stores on address bits 11:0 and the core holds them until
     * the stores resolve. The x86 u8 wrappers place the query SoA 3 KiB off
     * the block (kswv_query_soa_place).
     * Layout only: the kernels touch the same elements in the same order. */
    {
        const size_t rail_b = (size_t) this->maxQerLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t);
        const size_t stride_b = ((rail_b + 4095) & ~(size_t) 4095) + 1024;
        uint8_t *rails = (uint8_t *) _mm_malloc(3 * stride_b, 128);
        xassert(rails != NULL, "out of memory: kswv column rails");
        F16   = (int16_t *) rails;
        H16_0 = (int16_t *) (rails + stride_b);
        H16_1 = (int16_t *) (rails + 2 * stride_b);
    }
    rowMax16 = (int16_t *)_mm_malloc(this->maxRefLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 64);

    F8 = (uint8_t*) F16;
    H8_0 = (uint8_t*) H16_0;
    H8_1 = (uint8_t*) H16_1;
    rowMax8 = (uint8_t*) rowMax16;
    score2Bits8 = (uint8_t *)_mm_malloc((size_t) kswv_score2_bits_blocks(this->maxRefLen)
                                        * SIMD_WIDTH8 * numThreads, 64);
    xassert(score2Bits8 != NULL, "out of memory: score2Bits8");

    /* Column-index broadcast table for the u8 kernels' post-row query-end
     * rescan; see kswv.h. Shared by all threads and never written after
     * construction. */
    colIdx8 = (uint8_t *)_mm_malloc((size_t) this->maxQerLen * SIMD_WIDTH8
                                    * sizeof(uint8_t), 64);
    for (int32_t j = 0; j < this->maxQerLen; ++j)
        for (int k = 0; k < SIMD_WIDTH8; ++k)
            colIdx8[(size_t) j * SIMD_WIDTH8 + k] = (uint8_t) j;

    /* 16-bit twins for the NEON and AVX2 16-bit kernels (see kswv.h): a column-index
     * broadcast table and two rows of per-QE_BLK running-max checkpoints.
     * ncol never exceeds maxQerLen (the wrapper pads each lane's query to its
     * 8-column quantum, and maxQerLen carries a +16 margin), so one extra
     * block per row covers the partial tail. */
    colIdx16 = (int16_t *)_mm_malloc((size_t) this->maxQerLen * SIMD_WIDTH16
                                     * sizeof(int16_t), 64);
    xassert(colIdx16 != NULL, "out of memory: colIdx16");
    for (int32_t j = 0; j < this->maxQerLen; ++j)
        for (int k = 0; k < SIMD_WIDTH16; ++k)
            colIdx16[(size_t) j * SIMD_WIDTH16 + k] = (int16_t) j;
    qeBlk16Stride = ((this->maxQerLen + QE_BLK - 1) / QE_BLK + 1) * SIMD_WIDTH16;
    qeBlk16 = (int16_t *)_mm_malloc((size_t) 2 * qeBlk16Stride * sizeof(int16_t), 64);
    xassert(qeBlk16 != NULL, "out of memory: qeBlk16");
}

// Additive score code for the NEON u8 freed-cell kernels. The XOR table cannot
// express a freed cell (r ^ s2 names a whole diagonal class of cells), so those
// kernels blend fr_val in per cell (a compare and a blend). An additive code
// can: recode each reference byte r in {0-3, AMBR} to row[r] in 0..7 once per
// row, and look a cell up at row[r] + s2 for every query byte s2 in {0-3, AMBQ}
// (sums 0..15, one 16-entry table). Every other byte stays out of the table:
// the query pad NEON_QPAD8 (16) sums to 16..23 and the 0xFF pads saturate (the
// kernel adds with vqaddq_u8, and vqtbx1q_u8 leaves the 0xFF row pad as is), so
// those cells score 0, as they do under the XOR code. The search places the five
// rows depth-first so that every table slot holds one value; it ends within a
// few thousand steps (8^5 placements at most). Codes exist for every --meth
// 5-code matrix (C>T or G>A, single or mirrored pair, any freed value);
// the unit test checks this. Returns false when no code exists (the
// kernel then keeps the per-cell blend). The scores reproduced are exactly the
// blend kernel's: temp[r ^ s2] (match / mismatch / ambig), overridden to fr_val
// where (r, s2) is (fr_ref, fr_read) or (fr_ref2, fr_read2).
static bool kswv_freed_add_code(int8_t w_match, int8_t w_mismatch, int8_t w_ambig,
                         int fr_ref, int fr_read, int fr_ref2, int fr_read2,
                         int8_t fr_val, uint8_t row[16], int8_t tbl[16])
{
    static const int q[5] = {0, 1, 2, 3, AMBQ};
    int8_t sc[5][5];
    for (int r = 0; r < 5; r++)
        for (int y = 0; y < 5; y++) {
            const int x = r ^ q[y];
            int8_t v = x == 0 ? w_match : x < 4 ? w_mismatch : w_ambig;
            if ((r == fr_ref && q[y] == fr_read) || (r == fr_ref2 && q[y] == fr_read2))
                v = fr_val;
            sc[r][y] = v;
        }
    int8_t val[16] = {0};
    int refs[16] = {0};
    int t[5] = {0};
    int r = 0;
    t[0] = -1;
    while (r >= 0) {
        // Remove row r's current placement (if any), then try its next code.
        if (t[r] >= 0)
            for (int y = 0; y < 5; y++) refs[t[r] + q[y]]--;
        bool placed = false;
        while (++t[r] <= 7) {
            bool ok = true;
            for (int y = 0; y < 5 && ok; y++) {
                const int sl = t[r] + q[y];
                ok = refs[sl] == 0 || val[sl] == sc[r][y];
            }
            if (!ok) continue;
            for (int y = 0; y < 5; y++) {
                const int sl = t[r] + q[y];
                val[sl] = sc[r][y];
                refs[sl]++;
            }
            placed = true;
            break;
        }
        if (!placed) { t[r] = -1; r--; continue; }
        if (r == 4) {
            for (int k = 0; k < 16; k++) {
                row[k] = k < 5 ? (uint8_t)t[k] : 0xFF;
                tbl[k] = refs[k] ? val[k] : 0;
            }
            return true;
        }
        t[++r] = -1;
    }
    return false;
}

// Mat-aware constructor (issue 173). Delegates to the 9-arg ctor (identical
// buffer allocation / field init), then inspects the supplied 5x5 scoring
// matrix for the asymmetric (bisulfite OT/OB) freed cell.
//
//   nullptr / symmetric matrix ⇒ the existing symmetric XOR-LUT kernel runs
//     unchanged (has_freed = needs_scalar = false).
//   exactly one off-diagonal cell freed to ANY value in [w_mismatch, w_match]
//     (genomic OT/OB frees it to +a, neutral to 0) ⇒ has_freed, fr_ref/fr_read
//     name it and fr_val carries the value; the kernel blends the cell to fr_val.
//   an exact mirrored freed pair (collapsed --meth) ⇒ has_freed, both ordered
//     cells named; the kernel applies both blends (the single-cell case is the
//     degenerate one where the mirror equals the primary).
//   any other asymmetric matrix (non-mirror multi-cell free, changed diagonal,
//     freed value outside [w_mismatch, w_match]) ⇒ needs_scalar; the caller
//     routes those pairs to ksw_align2.
//   On SSE41/SSE42/AVX tiers (no HasFreed kernel override) ⇒ needs_scalar for
//     ANY freed-cell matrix, so the caller falls back to ksw_align2 rather than
//     running a kernel that would drop the bisulfite override.
//
// Sign convention: w_match is +a, w_mismatch is -b (negative), and mat25's
// off-diagonals are likewise the negated penalty. All three are sign-consistent
// with each other, so they are passed straight through to the Task-1 detectors
// without re-negation.
kswv::kswv(const int o_del, const int e_del, const int o_ins,
           const int e_ins, const int8_t w_match, const int8_t w_mismatch,
           int numThreads, int32_t maxRefLen, int32_t maxQerLen,
           const int8_t *mat25, bool meth_cpg)
    : kswv(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
           numThreads, maxRefLen, maxQerLen)
{
    if (meth_cpg) {
        init_meth_cpg(mat25);
        return;
    }
    if (mat25 != nullptr) {
        // Only the NEON, AVX2, and AVX-512BW kernel bodies implement the
        // HasFreed override; the SSE41/SSE42/AVX tiers ship getScores8/16 as
        // unreachable exiting stubs (see the SSE-only fallback below). Detect
        // the freed cell(s) only where the kernel can actually apply them; on a
        // freed-cell-less tier, leave needs_scalar = true so the caller routes
        // the pair to the scalar ksw_align2 fallback instead of running a
        // kernel that would silently drop the bisulfite override.
        //
        // This compile-time test IS the runtime-tier test, and is not a
        // baseline-vs-host mismatch waiting to happen. kswv.cpp is compiled
        // ONCE PER TIER (KERNEL_SRCS x {sse41,sse42,avx,avx2,avx512bw} in the
        // Makefile), each copy under that tier's -m flags with the class name
        // mangled to kswv_<tier> by kernel_dispatch.h. simd_dispatch.cpp's
        // make_kswv() switches on the runtime g_tier (incl. BWAMEM3_FORCE_TIER)
        // to call make_kswv_kernel_<tier>_mat, which constructs THIS ctor out
        // of the <tier> TU — so the macros below are exactly the ones that
        // selected the kernel body compiled alongside it. Forcing sse41 on an
        // AVX2 host runs kswv_sse41::kswv from kswv.sse41.o, where __AVX2__ is
        // undefined and needs_scalar is correctly set. Keep this predicate in
        // sync with the #if/#elif ladder that guards the kernel bodies below.
#if defined(__AVX512BW__) || defined(__AVX2__) \
        || defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
        constexpr bool freed_simd_supported = true;
#else
        constexpr bool freed_simd_supported = false;
#endif
        // Fold `forced` (BWAMEM3_FORCE_GENMAT) into the outer gate so the
        // documented symmetric no-op path is exercised even for a matrix
        // bsw_generic_matrix() would otherwise treat as symmetric.
        const bool forced  = bsw_force_generic_matrix();
        const bool generic = bsw_generic_matrix(mat25, w_match, w_mismatch) || forced;
        if (generic) {
            BswFreedCell fc = bsw_freed_cell(mat25, w_match, w_mismatch, forced);
            if (fc.single) {
                // ONE off-diagonal cell freed. GENOMIC frees it to a match
                // (fc.value == w_match); NEUTRAL frees it to 0. Either way the
                // mirror == primary, so the kernel's second blend is idempotent.
                // The kernel blends the freed cell to fr_val (see fr_val member);
                // fr_val == w_match reproduces the pre-generalization match blend.
                if (!freed_simd_supported) { needs_scalar = true; return; }
                // bsw_freed_cell accepts ANY freed value, but the 8-bit kernel
                // blends fr_val + shift into the biased u8 domain, which only
                // represents [w_mismatch, w_match]. mem_opt_fill_meth_mat never
                // produces anything outside it (+a or 0), so this cannot fire
                // today — but a freed value below/above the domain would wrap the
                // biased byte and SILENTLY mis-score, so route it to the scalar
                // ksw_align2 fallback (always correct) rather than trust it.
                if (fc.value < w_mismatch || fc.value > w_match) {
                    needs_scalar = true; return;
                }
                has_freed = true;
                fr_ref  = fr_ref2  = fc.ref;
                fr_read = fr_read2 = fc.read;
                fr_val  = fc.value;
            } else {
                // COLLAPSED (the --meth default) frees the conversion cell AND
                // its mirror to a match; the kernel frees both ordered cells.
                BswFreedPair fp = bsw_freed_pair(mat25, w_match, w_mismatch);
                if (fp.supported) {
                    if (!freed_simd_supported) { needs_scalar = true; return; }
                    has_freed = true;
                    fr_ref  = fp.refA;  fr_read  = fp.readA;
                    fr_ref2 = fp.refB;  fr_read2 = fp.readB;
                    fr_val  = w_match;   // collapsed frees both cells to a match
                } else {
                    needs_scalar = true;
                }
            }
        }
    }
    if (has_freed)
        addc = kswv_freed_add_code(w_match, w_mismatch, w_ambig, fr_ref, fr_read,
                                   fr_ref2, fr_read2, fr_val, addc_row, addc_tbl);
}

// --meth-context cpg detection (the mat-aware ctor with meth_cpg). `mat7` is a
// 7-code matrix (stride 7, meth_model.h): reference codes A C G T N, C5, G6 by
// read codes A C G T N. The Cpg arm of each kernel scores a cell as the plain
// symmetric score of the BASE codes (the XOR table, built from w_match /
// w_mismatch / w_ambig), overridden to fr_val where the row's reference byte was
// the label fr_ref + 4 and the read is fr_read. That equals mat7[ref * 7 + read]
// for every reference code 0..6 exactly when the checks below hold, so they are
// the arm's precondition; any other matrix (or a tier without the freed-cell
// kernels) reports needs_scalar, and the caller scores the job with ksw_align2 at
// m = 7 instead. A cpg matrix with no freed cell is refused too: the targets are
// still labelled, so the plain kernel would mis-score them.
void kswv::init_meth_cpg(const int8_t *mat7)
{
    xassert(mat7 != nullptr, "kswv: --meth-context cpg needs its 7-code matrix");
#if defined(__AVX512BW__) || defined(__AVX2__) \
        || defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
    constexpr bool freed_simd_supported = true;   // see the mat-aware ctor
#else
    constexpr bool freed_simd_supported = false;
#endif
    needs_scalar = true;
    if (!freed_simd_supported) return;
    const int M = 7;
    // The ACGT block is the plain symmetric matrix and N (row 4, column 4) is
    // w_ambig: both are what the kernels' XOR table scores.
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            if (mat7[i * M + j] != (i == j ? w_match : w_mismatch)) return;
    for (int k = 0; k < M; k++)
        if (mat7[k * M + 4] != w_ambig || (k <= 4 && mat7[4 * M + k] != w_ambig)) return;
    // Rows C5 / G6 equal their base rows (C / G) but for exactly one cell
    // against a base read.
    int n_freed = 0, r_freed = 0, c_freed = 0;
    for (int r = 5; r <= 6; r++)
        for (int c = 0; c <= 4; c++) {
            if (mat7[r * M + c] == mat7[(r - 4) * M + c]) continue;
            n_freed++; r_freed = r; c_freed = c;
        }
    if (n_freed != 1) return;
    const int8_t v = mat7[r_freed * M + c_freed];
    // The 8-bit kernels blend fr_val (+shift) into the biased u8 domain, which
    // represents [w_mismatch, w_match] only (as for the 5-code matrices).
    if (v < w_mismatch || v > w_match) return;
    has_freed = true;
    cpg = true;
    fr_ref  = fr_ref2  = (int8_t)(r_freed - 4);
    fr_read = fr_read2 = (int8_t)c_freed;
    fr_val  = v;
    needs_scalar = false;
}

// destructor 
kswv::~kswv() {
    _mm_free(F16);   /* H16_0 and H16_1 live in the same block */
    _mm_free(rowMax16);
    _mm_free(score2Bits8);
    _mm_free(colIdx8);
    _mm_free(colIdx16);
    _mm_free(qeBlk16);
}


/* u8-tier saturation guard, shared by every u8 kernel (NEON/AVX2/AVX-512).
 * Defined ahead of the per-arch kernel-body ladder so all three tiers see it.
 *
 * The u8 tier is byte-identical to the 16-bit tier only while the max attainable
 * biased score cannot saturate the uint8_t running value. Bound it on the
 * group's REAL max query length -- max over the lanes of p[i].len2 (padding
 * lanes carry len2 == 0, and every column past a lane's quantum is inert and
 * adds no score) -- NOT the padded column count `ncol`. query_quantum8 rounds a
 * 241..249 bp mate up to 256, so a guard on `ncol` false-trips (256*1 + shift >=
 * 256) on inputs the u8 admission bound in mem_matesw already proved safe; that
 * over-conservative guard aborted lightly-trimmed 2x250 mates on release builds.
 *
 * The routing contract (see matesw_use_u8) admits a pair only when
 * len2*qmax + shift <= 254, which also implies no biased saturation. qmax is
 * the largest entry of the substitution matrix (g_qmax), which is the match
 * score w_match for every scoring with a non-negative mismatch penalty; a
 * negative one makes the mismatch the largest score per column. A
 * violation here is silent score/XS/MAPQ corruption, not a crash, so it is an
 * xassert (release-active). */
static inline void kswv_u8_saturation_guard(const SeqPair *p, int qmax, uint8_t shift) {
    int maxq = 0;
    for (int i = 0; i < SIMD_WIDTH8; ++i) if (p[i].len2 > maxq) maxq = p[i].len2;
    xassert((int64_t)maxq * (int64_t)qmax + (int64_t)shift <= 254,
            "u8 rescue tier: max score + bias can saturate; USQADD and biased "
            "forms would diverge -- the 16-bit tier must handle this score range");
}

#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON) \
    || defined(__AVX2__) || defined(__AVX512BW__)
/* The BWA3_RESCUE_* on/off toggles go through rescue_env_on (rescue_env.h:
 * default ON, a leading "0" disables). Not cached: the env is read on every
 * kernel call so a unit test can flip the selected path in-process (the parity
 * tests rely on this) and a mid-run override takes effect. The cost is one
 * getenv per kernel call, i.e. per lane group of a rescue batch -- never per
 * cell -- so it is negligible; the runtime bool still folds to a monomorphised
 * template. */

/* Overview of the rescue cell and its gates: docs/src/developer-guide/rescue-kswv.md.
 *
 * BWA3_RESCUE_FSCAN (default ON) selects the G-based cell, G = max(m11, f11),
 * in every SIMD kswv body: NEON u8 and i16, AVX2 u8 and i16, AVX-512BW u8 and
 * i16. The cell opens both gaps from one sat(G - oe), so a kernel takes it
 * only when fscan_scoring_ok admits the gap costs (equal insertion and
 * deletion open-plus-extend sums that fit the lane, no negative o or e); the
 * original bodies run otherwise. The cell and its byte-identity argument are
 * at KSWV_NEON_U8_CELL_PAIR_FS, the dropped reference-pad mask is argued in the
 * note above kswv_neon_u8, and the measurements are with the u8 NEON notes. */
static bool rescue_fscan_enabled() { return rescue_env_on("BWA3_RESCUE_FSCAN"); }
/* BWA3_RESCUE_USQADD: apply the u8 cell's substitution score with one saturating add instead of
 * the biased add + de-biasing subtract pair. One op fewer, and it removes the de-bias from the
 * DIAGONAL loop-carried chain (h00 -> m11 -> h11), shortening the critical path of these
 * latency-bound kernels. On NEON it is vsqaddq_u8 (AArch64 USQADD, unsigned-saturating accumulate
 * of a SIGNED addend) on a signed-delta score table: usqadd(h00, delta) == clamp(h00 + delta,
 * 0, 255), the exact value the biased pair produces in the non-saturating range the assert in the
 * kernel guarantees, and the H domain is unbiased in BOTH forms (the bias cancels within the
 * cell), so every downstream H comparison is unchanged. x86 has no such instruction, so the AVX2
 * and AVX-512BW FScan bodies take the signed H - 128 domain instead (kswv256_u8_impl,
 * kswv512_u8_impl). Default ON;
 * BWA3_RESCUE_USQADD=0 restores the biased form. Monomorphised as a template bool (folds like
 * HasFreed), never a per-cell branch. */
__attribute__((unused))   // read by the NEON, AVX2 and AVX-512BW u8 kernels only
static bool rescue_usqadd_enabled() { return rescue_env_on("BWA3_RESCUE_USQADD"); }
/* BWA3_RESCUE_SCORE2_BITS (default ON): the u8 kernels' score2/te2 scan visits only each
 * lane's rows at or above minsc, marked with whole-row compares (kswv_score2.h). 0 marks every
 * row instead, so each lane walks all of its rows as the dense scan did. Every visited row is
 * re-tested against minsc, so the result is the same either way. */
__attribute__((unused))   // read by the NEON, AVX2 and AVX-512BW u8 kernels only
static bool rescue_score2_bits_enabled() { return rescue_env_on("BWA3_RESCUE_SCORE2_BITS"); }
/* BWA3_RESCUE_ROWPAIR (default ON): sweep two target rows per column. Read by the NEON u8 and
 * i16 kernels (see the two-target-row notes after kswvBatchWrapper8) and the AVX-512BW u8 FScan
 * body (kswv512_u8_impl); 0 restores the one-row sweep. The AVX2 u8 FScan body reads it through
 * rescue_rowpair_avx2_enabled, whose default is per CPU. */
__attribute__((unused))   // read by the NEON and AVX-512BW kernels only
static bool rescue_rowpair_enabled() { return rescue_env_on("BWA3_RESCUE_ROWPAIR"); }
/* The AVX2 u8 FScan body's two-row sweep (kswv256_u8_impl): BWA3_RESCUE_ROWPAIR when it is set
 * and not empty, on any host (rescue_env_toggle: off if it starts with '0', else on, as
 * rescue_env_on reads it), else the host default: on for AMD, and on Intel only for a reference
 * of at least KSWV_AVX2_ROWPAIR_INTEL_MIN_LPAC bases (bwa3_kswv_avx2_rowpair_host_default: a
 * measured win on Zen 3 and on Zen 4 at the AVX2 tier, and on Intel for hg38, but a loss on
 * Intel for chr21). Read on every call, as rescue_rowpair_enabled is, so a test can flip it; the
 * choice and its source are logged once at -v 3. */
__attribute__((unused))   // read by the AVX2 u8 kernel only
static bool rescue_rowpair_avx2_enabled()
{
    const char *e = rescue_env_raw("BWA3_RESCUE_ROWPAIR");
    const bool on = rescue_env_toggle(e, bwa3_kswv_avx2_rowpair_host_default()) != 0;
    static std::once_flag logged;
    std::call_once(logged, [&] {
        if (bwa_verbose >= 3)
            fprintf(stderr, "[M::kswv256_u8] AVX2 u8 rescue two-row sweep: %s (%s)\n", on ? "on" : "off",
                    (e && *e) ? "BWA3_RESCUE_ROWPAIR" : "host default: on for AMD, and on Intel for a large reference");
    });
    return on;
}
/* BWA3_RESCUE_ADDC (default ON): whether the NEON and AVX2 u8 kernels (kswv_u8 dispatch and
 * kswv256_u8, so at the AVX-512BW tier also the small calls KswvSmallNarrow sends to the AVX2
 * kernel) score a --meth matrix through the additive code (kswv_freed_add_code) instead of the
 * xor lookup plus the freed-cell compare and blend. 0 keeps the blend: the identity scripts'
 * reference leg sets it, so their --meth legs compare the code against the blend end to end.
 * Read on every call, as the other toggles are, so a test can flip it. */
__attribute__((unused))   // read by the NEON and AVX2 u8 kernels only
static bool rescue_addc_enabled() { return rescue_env_on("BWA3_RESCUE_ADDC"); }
/* BWA3_RESCUE_ADDC512: whether the AVX-512BW u8 kernel scores a --meth matrix through the
 * additive code (kswv512_u8; kswv_freed_add_code) instead of the xor lookup plus the freed-cell
 * compare and blend. Set to 1 or 0, it decides, on any host (another value is reported and the
 * host default kept); unset, the host default, on for
 * AMD Zen 4 and Zen 5 only (bwa3_kswv_avx512_addc_host_default; clang 19.1.7, --meth pairs at
 * -t 16, CPU: Zen 4 -2.3% on chr21 EM-seq and -2.9% on a 5M-pair EM-seq hg38 slice, Sapphire
 * Rapids +2.3% and +0.9%, Zen 5 neutral-or-better; see BWA3_RESCUE_ADDC512 in performance.md). The NEON and AVX2 u8 kernels read
 * BWA3_RESCUE_ADDC instead (rescue_addc_enabled). Read on every call, as
 * rescue_rowpair_avx2_enabled is, so a test can flip it; the choice and its source are logged
 * once at -v 3. */
#if defined(__AVX512BW__)
static bool rescue_addc512_enabled()
{
    const char *e = rescue_env_raw("BWA3_RESCUE_ADDC512");
    const bool on = bwa3_kswv_avx512_addc_resolve(e, bwa3_kswv_avx512_addc_host_default()) != 0;
    static std::once_flag logged;
    std::call_once(logged, [&] {
        const int pin = bwa3_env_pin01_parse(e);
        if (pin == -2)
            fprintf(stderr, "WARNING: BWA3_RESCUE_ADDC512='%s' is not 0 or 1; ignoring it and keeping the host "
                            "default (%s)\n", e, on ? "on" : "off");
        if (bwa_verbose >= 3)
            fprintf(stderr, "[M::kswv512_u8] AVX-512BW u8 --meth additive code: %s (%s)\n", on ? "on" : "off",
                    pin >= 0 ? "BWA3_RESCUE_ADDC512" : "host default: on for AMD Zen 4 and Zen 5 only");
    });
    return on;
}
#endif
/* BWA3_RESCUE_QE_REVSCAN and BWA3_RESCUE_PADCOLS (default ON): the lazy query-end
 * rescan's backward order and the all-pad query columns. QE_REVSCAN is read by the
 * NEON kernels, the AVX-512BW u8 kernel and both AVX2 kernels (avx2_lazy_qe);
 * PADCOLS by the NEON u8 kernel and the AVX-512BW and AVX2 u8 signed-domain FScan
 * bodies. Each one's note is in the NEON section, under its name. */
__attribute__((unused))   // read by the NEON, AVX2 and AVX-512BW kernels only
static bool rescue_qe_revscan_enabled() { return rescue_env_on("BWA3_RESCUE_QE_REVSCAN"); }
__attribute__((unused))   // read by the NEON, AVX2 and AVX-512BW u8 kernels only
static bool rescue_padcols_enabled() { return rescue_env_on("BWA3_RESCUE_PADCOLS"); }
/* Whether the x86 u8 dispatchers (kswv256_u8, kswv512_u8) take the signed-domain FScan body
 * (kswv256_u8_impl): the FScan body is on (fscan: BWA3_RESCUE_FSCAN and fscan_scoring_ok),
 * BWA3_RESCUE_USQADD is on, and the gap constants fit a positive int8. fscan_scoring_ok makes the
 * two open-plus-extend sums equal and every o and e non-negative, so the sum at most 127 bounds
 * each extend too. */
__attribute__((unused))   // read by the AVX2 and AVX-512BW u8 dispatchers only
static bool kswv_u8_signed_ok(bool fscan, int o_ins, int e_ins)
{
    return fscan && rescue_usqadd_enabled() && o_ins + e_ins <= 127;
}

/* The scoring half of the FScan gate, shared by every dispatcher. The cell
 * shares one sat(G - oe) between both gaps, so it needs the insertion and
 * deletion open-plus-extend sums (o + e; the opens themselves may differ) to be
 * equal and to fit the lane (oe_max: 255 for u8, INT16_MAX for i16), and its
 * proof (point 1 at KSWV_NEON_U8_CELL_PAIR_FS) needs oe >= e for both gaps, so
 * every o and e must be non-negative (the -O parser rejects a negative open,
 * so this guards other callers). Anything
 * else takes the original bodies; bwa's defaults and presets all qualify. */
static inline bool fscan_scoring_ok(int o_del, int e_del, int o_ins, int e_ins, int oe_max)
{
    const int oe_ins = o_ins + e_ins, oe_del = o_del + e_del;
    return oe_ins == oe_del && oe_ins <= oe_max &&
        o_ins >= 0 && o_del >= 0 && e_ins >= 0 && e_del >= 0;
}
#endif

#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)

/* NEON SoA pack helpers (neon_transpose* / neon_soa_pack*) live in a shared
 * header so the u8 and 16-bit builds converge on one copy. */
#include "neon_soa_pack.h"

/* --meth-context cpg: a CpG-labelled reference byte (C5 = 5, G6 = 6; see
 * meth_model.h) back to its base code (1, 2). Every other code the wrappers
 * pack -- bases 0-3, N (AMBR 4 / AMBR16 15) and the 0xFF / 0xFFFF row pad --
 * is left as is, so the XOR score tables and the boundary masks see exactly
 * the bytes of an unlabelled window. Run once per row by the Cpg arm of each
 * kernel, before the row's freed-cell target is built from the raw byte. */
static inline uint8x16_t kswv_cpg_decode_u8(uint8x16_t s1)
{
    const uint8x16_t lab = vcleq_u8(vsubq_u8(s1, vdupq_n_u8(5)), vdupq_n_u8(1));
    return vsubq_u8(s1, vandq_u8(lab, vdupq_n_u8(4)));
}
static inline int16x8_t kswv_cpg_decode_16(int16x8_t s1)
{
    const uint16x8_t lab = vcleq_u16(vreinterpretq_u16_s16(vsubq_s16(s1, vdupq_n_s16(5))),
                                     vdupq_n_u16(1));
    return vsubq_s16(s1, vandq_s16(vreinterpretq_s16_u16(lab), vdupq_n_s16(4)));
}

void kswv::getScores8(SeqPair *pairArray,
                      uint8_t *seqBufRef,
                      uint8_t *seqBufQer,
                      kswr_t* aln,
                      int32_t numPairs,
                      uint16_t numThreads,
                      int phase)
{
    kswvBatchWrapper8(pairArray, seqBufRef, seqBufQer, aln,
                      numPairs, numThreads, phase);
}

void kswv::kswvBatchWrapper8(SeqPair *pairArray,
                             uint8_t *seqBufRef,
                             uint8_t *seqBufQer,
                             kswr_t* aln,
                             int32_t numPairs,
                             uint16_t numThreads,
                             int phase)
{
    uint8_t *seq1SoA = NULL;
    seq1SoA = (uint8_t *)_mm_malloc(this->maxRefLen * SIMD_WIDTH8 * numThreads * sizeof(uint8_t), 128);

    uint8_t *seq2SoA = NULL;
    seq2SoA = (uint8_t *)_mm_malloc(this->maxQerLen * SIMD_WIDTH8 * numThreads * sizeof(uint8_t), 128);

    xassert(seq1SoA != NULL, "out of memory: seq1SoA");
    xassert(seq2SoA != NULL, "out of memory: seq2SoA");

    int32_t ii;
    int32_t roundNumPairs = ((numPairs + SIMD_WIDTH8 - 1) / SIMD_WIDTH8) * SIMD_WIDTH8;

    for (ii = numPairs; ii < roundNumPairs; ii++)
    {
        pairArray[ii].regid = ii;
        pairArray[ii].id = ii;
        pairArray[ii].len1 = 0;
        pairArray[ii].len2 = 0;
        // The kernel's per-lane loop reads idr/idq/h0 for every lane up to
        // SIMD_WIDTH, so it reads these padded lanes too; zero them (as id/len1/
        // len2 above) to keep those reads well-defined. Padded lanes join the SIMD
        // batch (and its cross-lane reductions), but the caller reads results back
        // only for real lanes and whole-aligner output is byte-identical (validated).
        pairArray[ii].idr = 0;
        pairArray[ii].idq = 0;
        pairArray[ii].h0 = 0;
    }

    {
        int32_t i;
        uint16_t tid = 0;   // forcing single thread
        uint8_t *mySeq1SoA = seq1SoA + tid * this->maxRefLen * SIMD_WIDTH8;
        uint8_t *mySeq2SoA = seq2SoA + tid * this->maxQerLen * SIMD_WIDTH8;
        int nstart = 0, nend = numPairs;

        for (i = nstart; i < nend; i += SIMD_WIDTH8)
        {
            /* Gather the group's lane geometry once, then build both SoA
             * buffers with the tiled transpose (neon_soa_pack16). Reference:
             * bases then 0xFF from len1 through row maxLen1 inclusive; the old
             * (seq1[k] == AMBIG_ ? AMBR : seq1[k]) remap was the identity
             * (AMBIG_ == AMBR == 4) and is gone. Query: bases (N: 4 -> AMBQ),
             * NEON_QPAD8 on [len2, quantum), 0xFF from the quantum through
             * column maxLen2 inclusive -- the fill contract at the top of
             * this file. */
            const uint8_t *seq1p[SIMD_WIDTH8], *seq2p[SIMD_WIDTH8];
            int len1a[SIMD_WIDTH8], len2a[SIMD_WIDTH8], quant[SIMD_WIDTH8];
            int maxLen1 = 0;
            int maxLen2 = 0;
            for (int j = 0; j < SIMD_WIDTH8; j++)
            {
                const SeqPair &sp = pairArray[i + j];
#if MAINY
                seq1p[j] = seqBufRef + (int64_t)sp.id * this->maxRefLen;
                seq2p[j] = seqBufQer + (int64_t)sp.id * this->maxQerLen;
#else
                seq1p[j] = seqBufRef + sp.idr;
                seq2p[j] = seqBufQer + sp.idq;
#endif
                xassert(sp.len1 < this->maxRefLen, "kswv: reference length exceeds SoA capacity");
                xassert(sp.len2 < this->maxQerLen, "kswv: query length exceeds SoA capacity");
                len1a[j] = sp.len1;
                len2a[j] = sp.len2;
                quant[j] = query_quantum8(sp.len2);
                xassert(quant[j] < this->maxQerLen, "kswv: padded query quantum exceeds SoA capacity");
                if (maxLen1 < sp.len1) maxLen1 = sp.len1;
                if (maxLen2 < quant[j]) maxLen2 = quant[j];
            }
            xassert(maxLen1 <= KSWV_MAX_LEN1, "kswv: reference window exceeds the kernel's row limit");
            xassert(maxLen2 <= INT16_MAX, "kswv: padded query exceeds the kernel's column limit");
            neon_soa_pack16(mySeq1SoA, seq1p, len1a, len1a, maxLen1 + 1,
                            0xFF, 0xFF, /*remap4to8=*/false);
            neon_soa_pack16(mySeq2SoA, seq2p, len2a, quant, maxLen2 + 1,
                            NEON_QPAD8, 0xFF, /*remap4to8=*/true);

            kswv_neon_u8(mySeq1SoA, mySeq2SoA,
                         maxLen1, maxLen2,
                         pairArray + i,
                         aln, i,
                         tid,
                         numPairs,
                         phase);
        }
    }

    _mm_free(seq1SoA);
    _mm_free(seq2SoA);

    return;
}

/* USQADD: see rescue_usqadd_enabled, with the FSCAN toggle above. */

/* Two-target-row blocking of the u8 rescue kernel. Processing rows i and i+1 in
 * one column sweep lets the pair share the query-column load, the vertical-carry
 * load (F[j+1]) and the H/F stores -- row i+1's diagonal is row i's previous-column
 * H and its vertical carry is what row i just produced, both handed over in
 * registers -- so a pair costs five memory ops for two cells instead of ten, and
 * the two independent H chains give the out-of-order engine something to
 * interleave (the point for this latency-bound kernel). Byte-identical: the
 * per-cell arithmetic is untouched and the row epilogues still run in row order,
 * so a freeze at row i still suppresses row i+1.
 *
 * Default ON; BWA3_RESCUE_ROWPAIR=0 (rescue_rowpair_enabled) restores the
 * one-row-at-a-time sweep. Monomorphised as a template bool, never a per-cell
 * branch. */

/* Query-end recovery in the two-row sweep. Row i+1's H is stored (H1) and can be
 * rescanned after the row exactly as the one-row body does; row i's H only ever
 * reached row i+1 through a register, so the paired sweep originally tracked the
 * argmax column INLINE for both rows: a strict-greater compare, a blend of a
 * carried column counter, and the counter's increment -- five of the loop's ~31
 * vector ALU ops, in a loop that is issue-bound rather than latency-bound (two
 * independent E chains of two ops each against ~8 cycles of issue on four SIMD
 * pipes). Those are the same three per-cell ops the one-row body dropped for
 * -2.6% whole-aligner CPU on NEON when it went lazy.
 *
 * LazyQE stores row i's H too, in place: after the pair loads its diagonal
 * H0[j], that slot is dead for the rest of the sweep (the next column reads
 * H0[j+1]), so row i's H for column j is written back to H0[j] -- one store on
 * the idle store pipes instead of five ALU ops -- and the post-row rescan reads
 * row i from H0[j2] where it reads row i+1 from H1[j2+1]. The buffer is fully
 * rewritten by the next row after the swap, and H0[0] (the column -1 boundary,
 * which must read 0) is re-zeroed before the swap. Row maxima are checkpointed
 * per QE_BLK columns for both rows so the rescan stays block-bounded, exactly as
 * in the one-row body. Byte-identical: both forms compute
 * min{ j : H[j] == rowmax } over the same stored values. Default ON;
 * BWA3_RESCUE_LAZYQE=0 restores the inline argmax. */
static bool rescue_lazyqe_enabled() { return rescue_env_on("BWA3_RESCUE_LAZYQE"); }

/* Lazy query-end rescan order (BWA3_RESCUE_QE_REVSCAN, NEON 8- and 16-bit, the
 * AVX-512BW u8 kernel's KSWV512_U8_EPILOGUE and the AVX2 8- and 16-bit kernels'
 * avx2_lazy_qe). The
 * rescan wants, per improved lane, the first column of the row whose H equals the
 * row max, and it only scans the QE_BLK block where that lane's running max first
 * reaches it (the checkpoints are prefix maxima). The forward scan keeps a found
 * mask and a first-hit mask per column: five ops. Scanning the block's columns
 * last to first with an unconditional select needs two (compare, select): the
 * last write is each lane's first column holding the max, and the lanes that
 * newly reached it in this block take it with one select. The block loop carries
 * one `pending` mask (improved lanes not yet found) in place of the found mask
 * and the recomputed improvement mask. Both forms compute
 * min{ j : H[j] == imax } over the same stored values for the same lanes, so the
 * result is identical. Default ON; 0 restores the forward scan. The reader,
 * rescue_qe_revscan_enabled, is with the shared toggles above. */

/* BWA3_RESCUE_PADCOLS (default ON): the u8 NEON FScan bodies (and the AVX-512BW
 * and AVX2 u8 signed-domain FScan bodies; see jzero in kswv512_u8_impl and
 * kswv256_u8_impl) run the group's
 * all-pad query columns, [jzero, jsplit), with a cell that takes the diagonal as
 * m11 instead of gathering a score that is provably 0 there. See jzero in
 * kswv_neon_u8_impl; 0 leaves that range empty. */

/* FScan (BWA3_RESCUE_FSCAN): the u8 NEON cell rebuilt around G = max(m11, f11),
 * the cell's score before the in-row gap, with one sat(G - oe) opening both
 * gaps and the row max taken over G: 11 vector ALU ops per cell instead of 13, a boundary
 * mask that costs one blend per cell only where a lane pads its query (and
 * never for reference padding), and pairs that no longer split at minLen1.
 * See KSWV_NEON_U8_CELL_PAIR_FS and the note below for the byte-identity
 * arguments. Default ON; BWA3_RESCUE_FSCAN=0 restores the original cell
 * bodies (a separate monomorphised instantiation), as does a scoring whose
 * insertion and deletion open-plus-extend sums differ or exceed a byte, or that
 * has a negative gap cost (see fscan_scoring_ok).
 *
 * (The knob's name is historical: it is the idea this started from and did
 * not keep.) With G free of e11, e11 is a prefix-max scan over the row, so two
 * columns can advance it with
 * one qsub + one max on the loop-carried chain (e_{j+2} = max(max(T_{j+1},
 * sat(T_j - e)), sat(e_j - 2e))). But the original body ALREADY computed e11
 * from max(m11, f11), so its chain was already the minimal qsub + max per
 * column, and halving it costs an op per cell. This kernel is issue-bound
 * first. Measured on Apple M2 (isolated kernel benchmark, rescue, 8-bit, qlen
 * 150, window 1040, phase 0), against a 12-op intermediate of this cell: the
 * two-column scan gave back half its gain (+2.6% vs +5% over the original in
 * the Apple unrolled loop, +3.4% vs +8% rolled); breaking the e11 chain
 * outright at equal op count -- a wrong-answer probe -- bounded all that
 * latency could still give at +4.5%; sharing sat(H - oe) between the gaps
 * (11 ops, but H back on the chain) measured -13%. Sharing sat(G - oe)
 * instead, which point 1 at KSWV_NEON_U8_CELL_PAIR_FS licenses, is the 11-op
 * cell here: +18.6% phase 0 / +17% phase 1 in the unrolled loop, +20% rolled
 * (the loop shape non-Apple builds ran before the pipelined sweep,
 * KSWV_U8_SKEW). */

/* Why FScan drops the REFERENCE half of the boundary mask (the per-cell
 * zeroing of m11 on a lane's pad rows, i >= len1) outright, rather than
 * hoisting it per row as the original bodies do:
 *
 * Rows are the outer loop and a lane's pad rows are all at its end, so a
 * pad-row cell feeds only later pad-row cells of the same lane -- never a real
 * cell. Pad rows reach the result only through the row max, via three
 * consumers, each a STRICT comparison against earlier rows:
 *   - gmax/te/qe update on imax > gmax (and qe's rescan only on those lanes);
 *   - the lagged rowMax store zeroes row r when imax(r+1) > imax(r); the
 *     score2 scan reads rows < len1 only, so this is the one pad-row effect
 *     that reaches it (row len1-1);
 *   - freeze/done read gmax only.
 * So it suffices that a pad row's max never EXCEEDS the previous row's. The
 * wrapper pads the reference with 0xFF, and s1 ^ s2 >= 0xEF for every other
 * s2 it writes (0-3, AMBQ, NEON_QPAD8), so the table gather returns 0 and the
 * cell is m11 = h00 (USQADD) or h00 - shift (biased; the NEON_QPAD8 blend
 * gives h00) <= H(i-1, j-1). The one exception, 0xFF ^ 0xFF = 0 (the MATCH
 * entry), is the pad-row x pad-column corner, which the query half of the mask
 * still zeroes. E and F are decayed copies of the same row's G and the
 * previous row's H, so inductively every pad-row H is <= the max of the last
 * real row and none of the strict comparisons can fire -- exactly as with the
 * zeroed m11, whose pad-row H is max(E, F) and equally bounded. No fr_ref
 * matches 0xFF, so the freed-cell override never fires on a pad row. Dummy
 * tail lanes (len1 = len2 = 0) are all pad and stay 0 either way. */

/* Thin dispatcher: route to the HasFreed × USQADD × RowPair × LazyQE × FScan
 * template instantiation (see the per-flag notes at the dispatch site below). The
 * <false> HasFreed path dead-code-eliminates every freed-cell override →
 * byte-identical to the pre-issue-173 kernel for symmetric (non-meth) matrices. */
int kswv::kswv_neon_u8(uint8_t seq1SoA[],
                       uint8_t seq2SoA[],
                       int32_t nrow,
                       int16_t ncol,
                       SeqPair *p,
                       kswr_t *aln,
                       int po_ind,
                       uint16_t tid,
                       int32_t numPairs,
                       int phase)
{
    const bool usq = rescue_usqadd_enabled();
    const bool pair = rescue_rowpair_enabled();
    const bool lazy = pair && rescue_lazyqe_enabled();
    /* See fscan_scoring_ok for why FScan needs these gap costs. */
    const bool fscan = rescue_fscan_enabled() &&
        fscan_scoring_ok(this->o_del, this->e_del, this->o_ins, this->e_ins, 255);

    /* Route to the HasFreed x USQADD x RowPair x LazyQE x FScan instantiation.
     * Each flag folds a per-cell branch out of the monomorphised body; the
     * runtime dispatch is a once-per-call decision, not a per-cell one. LazyQE
     * only exists for the two-row sweep, so the one-row instantiations are
     * always <..., false, false, FS> (24 bodies, not 32). */
#define KSWV_U8_DISPATCH(HF, CG, AC, UQ, RP, LQ, FS)                            \
    kswv_neon_u8_impl<HF, CG, AC, UQ, RP, LQ, FS>(seq1SoA, seq2SoA, nrow, ncol, \
                                                  p, aln, po_ind, tid, numPairs, phase)
#define KSWV_U8_DISPATCH_PAIR(HF, CG, AC, UQ, FS)                               \
    (pair ? (lazy ? KSWV_U8_DISPATCH(HF, CG, AC, UQ, true, true, FS)            \
                  : KSWV_U8_DISPATCH(HF, CG, AC, UQ, true, false, FS))          \
          : KSWV_U8_DISPATCH(HF, CG, AC, UQ, false, false, FS))
#define KSWV_U8_DISPATCH_FS(HF, CG, AC, UQ)                                     \
    (fscan ? KSWV_U8_DISPATCH_PAIR(HF, CG, AC, UQ, true)                        \
           : KSWV_U8_DISPATCH_PAIR(HF, CG, AC, UQ, false))
    /* Cpg (--meth-context cpg) is a HasFreed arm only, and keeps the blend:
     * its seven reference codes have no additive code. */
    if (has_freed && cpg) {
        if (usq)  return KSWV_U8_DISPATCH_FS(true, true, false, true);
        else      return KSWV_U8_DISPATCH_FS(true, true, false, false);
    }
    /* AddC: one add and one lookup per cell instead of the XOR lookup plus
     * the freed-cell compare and blend (see kswv_freed_add_code). */
    if (has_freed && addc && rescue_addc_enabled()) {
        if (usq)  return KSWV_U8_DISPATCH_FS(true, false, true, true);
        else      return KSWV_U8_DISPATCH_FS(true, false, true, false);
    }
    if (has_freed) {
        if (usq)  return KSWV_U8_DISPATCH_FS(true, false, false, true);
        else      return KSWV_U8_DISPATCH_FS(true, false, false, false);
    }
    if (usq)  return KSWV_U8_DISPATCH_FS(false, false, false, true);
    else      return KSWV_U8_DISPATCH_FS(false, false, false, false);
#undef KSWV_U8_DISPATCH_FS
#undef KSWV_U8_DISPATCH_PAIR
#undef KSWV_U8_DISPATCH
}

/* The u8 cell's table index: s1 ^ s2 (XOR code), or under AddC the
 * saturating sum of the row's additive code and s2 (see kswv_freed_add_code). */
#define KSWV_U8_IDX(S1, S2) (AddC ? vqaddq_u8((S1), (S2)) : veorq_u8((S1), (S2)))
template<bool HasFreed, bool Cpg, bool AddC, bool USQADD, bool RowPair, bool LazyQE, bool FScan>
int kswv::kswv_neon_u8_impl(uint8_t seq1SoA[],
                            uint8_t seq2SoA[],
                            int32_t nrow,
                            int16_t ncol,
                            SeqPair *p,
                            kswr_t *aln,
                            int po_ind,
                            uint16_t tid,
                            int32_t numPairs,
                            int phase)
{
    int m_b, n_b;
    uint8_t minsc[SIMD_WIDTH8] __attribute__((aligned(128))) = {0};
    uint8_t endsc[SIMD_WIDTH8] __attribute__((aligned(128))) = {0};
    uint64_t *b;

    uint8x16_t zero_vec = vdupq_n_u8(0);

    /* Per-row running-max checkpoints, one vector per QE_BLK columns. Rewritten
     * every row, so no clearing is needed; a few hundred bytes of stack, hot in
     * L1 beside H0/H1/F. */
    alignas(64) uint8_t blockMax[QE_MAXBLK * SIMD_WIDTH8];
    /* Second checkpoint array for row i+1 of the two-row sweep under LazyQE;
     * blockMax serves row i there and the one-row body otherwise. */
    alignas(64) uint8_t blockMax1[QE_MAXBLK * SIMD_WIDTH8];
    (void) blockMax1;

    m_b = n_b = 0; b = 0;

    int8_t temp[SIMD_WIDTH8] __attribute((aligned(128))) = {0};

    uint8_t shift = 127, mdiff = 0;
    mdiff = max_(this->w_match, (int8_t)this->w_mismatch);
    mdiff = max_(mdiff, (int8_t)this->w_ambig);
    shift = min_(this->w_match, (int8_t)this->w_mismatch);
    shift = min_((int8_t)shift, this->w_ambig);

    shift = 256 - (uint8_t)shift;
    mdiff += shift;

    /* Build scoring table */
    temp[0] = this->w_match;
    temp[1] = temp[2] = temp[3] = this->w_mismatch;
    temp[4] = temp[5] = temp[6] = temp[7] = this->w_ambig;
    temp[8] = temp[9] = temp[10] = temp[11] = this->w_ambig;
    temp[12] = this->w_ambig;
    /* AddC: the additive code's table (see kswv_freed_add_code), indexed by
     * addc_row[s1] + s2 instead of s1 ^ s2; it already holds fr_val in the
     * freed cells, so no per-cell blend runs. */
    if (AddC)
        for (int i = 0; i < 16; i++) temp[i] = this->addc_tbl[i];

    /* USQADD: the table holds the SIGNED deltas themselves and there is no bias
     * (the single vsqaddq_u8 is clamp(h + delta, 0, 255) directly, the exact
     * value the biased add+de-bias pair yields whenever the unbiased result is
     * in [0,255] -- which holds for every live cell of the u8 tier, selected
     * only when the max attainable score fits u8). The biased form instead adds
     * `shift` to every entry here and removes it per cell. Byte-identity is
     * gated per-field by the golden check. */
    if (!USQADD) {
        for (int i = 0; i < 16; i++)
            temp[i] += shift;
    }

    /* u8-tier saturation guard. Bounds on the group's REAL max query length,
     * not the padded `ncol` (which rounds 241..249 up to 256 and false-trips on
     * safe, admitted mates). See kswv_u8_saturation_guard. */
    kswv_u8_saturation_guard(p, this->g_qmax, shift);

    uint8x16_t permSft = vld1q_u8((const uint8_t*)temp);
    /* AddC: the per-row reference recode, applied with vqtbx1q_u8 so the 0xFF
     * row pad passes through unchanged. */
    const uint8x16_t addc_row_vec = vld1q_u8(this->addc_row);
    (void) addc_row_vec;
    uint8x16_t sft_vec = vdupq_n_u8(shift);

    uint16_t minsc_msk_a = 0x0000, endsc_msk_a = 0x0000;
    int val = 0;
    for (int i = 0; i < SIMD_WIDTH8; i++)
    {
        int xtra = p[i].h0;
        val = (xtra & KSW_XSUBO) ? xtra & 0xffff : 0x10000;
        if (val <= 255) {
            minsc[i] = val;
            minsc_msk_a |= (0x1 << i);
        }
        val = (xtra & KSW_XSTOP) ? xtra & 0xffff : 0x10000;
        if (val <= 255) {
            endsc[i] = val;
            endsc_msk_a |= (0x1 << i);
        }
    }

    uint8x16_t endsc_vec = vld1q_u8(endsc);

    uint8x16_t e_del_vec = vdupq_n_u8(this->e_del);
    uint8x16_t oe_del_vec = vdupq_n_u8(this->o_del + this->e_del);
    uint8x16_t e_ins_vec = vdupq_n_u8(this->e_ins);
    uint8x16_t oe_ins_vec = vdupq_n_u8(this->o_ins + this->e_ins);
    /* FScan's one open-plus-extend constant; the dispatcher routes here only
     * when the two sums are equal (see fscan_scoring_ok). */
    const uint8x16_t oe_vec = oe_ins_vec;
    (void) oe_vec;
    /* Query-tail pad code (NEON_QPAD8); only the biased (!USQADD) body compares
     * against it -- see the jdummy note below. */
    uint8x16_t qpad_vec = vdupq_n_u8(NEON_QPAD8);
    (void) qpad_vec;
    /* Per-cell increment for the two-row sweep's carried argmax column counter. */
    const uint8x16_t one_vec = vdupq_n_u8(1);
    /* Padding sentinel test: bit 7 set marks a reference row past len1 or a
     * query column past this lane's quantum. */
    const uint8x16_t highbit_vec = vdupq_n_u8(0x80);
    uint8x16_t gmax_vec = zero_vec;
    // 8-bit SW processes 16 pairs per SIMD batch, but te must be tracked in
    // 16-bit precision (ref positions > 255 are possible). Use two
    // int16x8 vectors — _lo for pairs 0-7, _hi for pairs 8-15 — so every
    // pair has its own te slot. The earlier single int16x8 te_vec plus
    // hacky "duplicate on store" only tracked pairs 0-7 correctly; pairs
    // 8-15 got copies of the wrong pair's te.
    int16x8_t te_vec_lo = vdupq_n_s16(-1);
    int16x8_t te_vec_hi = vdupq_n_s16(-1);
    uint8x16_t cmax_vec = vdupq_n_u8(255);
    // "Frozen" mask: tracks which pairs have hit their KSW_XSTOP target
    // in a prior row. Once frozen, a pair's gmax/te/qe must not be updated
    // — otherwise later rows (which may contain untouched ref bytes when
    // the caller only partially reversed the buffer) can add spurious
    // matches, pushing phase-1's score above phase-0's and breaking the
    // write-back gate `aln[ind].score == score[l]` at line ~538.
    // A partial group's dummy lanes start frozen; see kswv_real_lanes.
    const int nreal = kswv_real_lanes(po_ind, numPairs, SIMD_WIDTH8);
    uint8_t _dummy_bytes[SIMD_WIDTH8];
    kswv_dummy_lane_bytes(_dummy_bytes, SIMD_WIDTH8, nreal);
    uint8x16_t frozen_vec = vld1q_u8(_dummy_bytes);

    /* Per-lane mask of "this lane has a real KSW_XSTOP target set" (derived
     * from endsc_msk_a). endsc[i] defaults to 0 for lanes without a target,
     * which would otherwise make vcgeq_u8(gmax, endsc_vec) trivially true
     * and cause premature freezing. */
    uint8_t _has_endsc_bytes[SIMD_WIDTH8];
    for (int _i = 0; _i < SIMD_WIDTH8; _i++) {
        _has_endsc_bytes[_i] = (endsc_msk_a & (1 << _i)) ? 0xFF : 0x00;
    }
    uint8x16_t has_endsc_vec = vld1q_u8(_has_endsc_bytes);

    /* Per-lane "finished" mask, accumulated in the epilogue: a lane is done
     * once it has hit its KSW_XSTOP target (just_hit) or its biased score has
     * saturated the byte range (cmp2). The batch stops when every lane is done.
     * This replaces a scalar exit0 bitmask that cost two neon_movemask_u8
     * reductions per row; the all-done test is one vminvq_u8. */
    uint8x16_t done_vec = zero_vec;
#define KSWV_U8_ALL_DONE() (vminvq_u8(done_vec) == 0xFF)

    tid = 0;
    uint8_t *H0 = H8_0 + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *H1 = H8_1 + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *F = F8 + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *rowMax = rowMax8 + tid * SIMD_WIDTH8 * this->maxRefLen;

    /* Per-strip warm-up prefetches. F and H1 are read+written every row across
     * all columns (loop-resident, fit in L1), and seq2SoA is swept every row,
     * so they want a keep hint (locality 1-2), not NTA. seq1SoA is read once
     * per row (one vector at seq1SoA[i]) — genuinely streaming, so locality 0.
     * Args: (addr, rw=0 read, locality 0 lowest .. 3 highest). */
    __builtin_prefetch(F + SIMD_WIDTH8, 0, 1);
    __builtin_prefetch(seq2SoA, 0, 2);
    __builtin_prefetch(seq1SoA, 0, 0);
    __builtin_prefetch(H1 + SIMD_WIDTH8, 0, 1);

    /* Initialize arrays */
    for (int i = 0; i <= ncol; i++)
    {
        vst1q_u8(H0 + i * SIMD_WIDTH8, zero_vec);
        vst1q_u8(F + i * SIMD_WIDTH8, zero_vec);
    }

    uint8x16_t max_vec = zero_vec, imax_vec, pimax_vec = zero_vec;

    uint8x16_t qe_vec = vdupq_n_u8(0);
    vst1q_u8(H0, zero_vec);
    vst1q_u8(H1, zero_vec);

    /* Boundary-mask fast-path bounds, both derived from the group's lanes:
     *   jsplit  - first column any lane pads with the 0xFF query sentinel, i.e.
     *             min(query_quantum8(len2)). Below it no query byte can carry
     *             bit 7, so the mask reduces to the per-row high_bit(s1).
     *   minLen1 - shortest reference window. Below it no lane pads its
     *             reference either, so the mask is provably all-zero and the
     *             blend is skipped outright.
     * Together they split the inner loop into three ranges (see below), of
     * which a uniform-length group only ever runs the cheapest. That is the
     * common case in PHASE 0 -- production ref windows and read lengths cluster
     * tightly -- but not in phase 1, where the caller re-enters with
     * len2 = qe + 1 per pair (bwamem_pair.cpp:875): those groups are ragged
     * whatever the input lengths were, so jsplit < ncol and the per-cell range
     * covers most of the row. The measured phase-0 parity therefore does not
     * carry over to phase 1.
     *
     * That cost is now MEASURED, not just predicted: a standalone SW-kernel
     * benchmark drives phase 1 and times it separately (its rescue mode prints
     * a phase-1 table alongside phase 0), and on quiet cloud hosts the
     * per-cell range costs phase-1 8-bit throughput -7.2% at qlen 100 and
     * -4.3% at qlen 150 on avx512bw, and -2.1% / -1.4% on Graviton4 NEON.
     * Phase 0 is at parity on every tier, as
     * this fast path intends.
     *
     * Two cross-checks fall out of that, and both hold, which is what makes the
     * attribution to THIS range rather than something ambient:
     *   - avx2 measures ~0 (-0.8% / +0.5%, i.e. noise). It must: avx2 never had
     *     the hoist to restore, so the fix did not change its code at all (see
     *     the register-pressure note in the avx2 kernel below).
     *   - the cost vanishes at qlen 250 (+0.5% avx512bw, -0.0% NEON), where the
     *     router picks the 16-bit kernel, which this hoist does not touch.
     *
     * The lever, if that ever matters: sort a phase-1 batch by len2 so each lane
     * group's quanta agree and jsplit returns to ncol. bwamem.cpp does this for
     * the extend path (bsw_score_batch packs each 8-bit kernel call by len2 with
     * sortPairsLen), byte-identical there because results scatter back by regid.
     * Not done here because the end-to-end payoff is projected below the +/-0.5%
     * noise floor: kswv is ~31% of mem CPU and phase 1 is a fraction of that.
     * EXT-13's max(len1,len2) key reduced to len1 on the 8-bit tier and measured
     * -0.19% (predicted 1-3%); the len2 key that replaced it tightens ncol/minq.
     * jsplit is taken over the real lanes only (kswv_real_lanes), so a
     * partial final group gets the same column split as a full one. minLen1
     * still spans the dummy lanes (len1 == 0 pins it to 0): it gates only the
     * reference half of the mask, which the default FScan body drops anyway. */
    int minLen1 = p[0].len1;
    for (int l = 0; l < SIMD_WIDTH8; l++)
        if (p[l].len1 < minLen1) minLen1 = p[l].len1;
    const int jsplit = compute_jsplit(p, nreal, ncol, false);

    /* Query-tail padding, [len2, quantum) per lane. The NEON wrapper fills it
     * with NEON_QPAD8 (16), chosen so that the score gather handles it for free
     * in the USQADD body: s1 is 0-3, AMBR (4), or the 0xFF reference pad, so
     * s1 ^ 16 is 16..20 (or 0xEF), and vqtbl1q_u8 returns 0 for any index >= 16
     * -- exactly the zero delta the pad must contribute (m11 = h00, ksw's
     * profile-0 semantics). No compare and no blend: jdummy is pinned to jsplit,
     * so there is no [jdummy, jsplit) pad-blend range. Where every lane holds the
     * pad, the FScan bodies skip the gather too (see jzero below).
     *
     * The biased (!USQADD) body needs the pad to score `shift`, not 0, and a
     * 16-entry table cannot say that for an index >= 16, so it keeps the
     * per-cell vceqq(s2, qpad_vec) + vbslq(.., sft_vec) on [jdummy, jsplit),
     * elided below compute_jdummy's column exactly as before (no lane can hold
     * the pad there; see compute_jdummy). Production pays that only on the
     * legacy toggle path. The AVX2/AVX-512 kernels pad with X86_QPAD8 = 6: pshufb
     * masks its index to four bits, so an index of 16 would read entry 0 there. */
    const int jdummy = USQADD ? jsplit : compute_jdummy(p, nreal, ncol, jsplit);

    /* All-pad columns (BWA3_RESCUE_PADCOLS, USQADD FScan bodies only). From the
     * group's longest query up to jsplit, every lane's query byte is NEON_QPAD8:
     * each lane is past its len2 and short of its quantum. As above, every
     * reference byte XORs with it to a table index of 16 or more, where the gather
     * returns 0, and NEON_SQADD_U8(h, 0) == h, so the cell's m11 is its diagonal as
     * is. [jzero, jsplit) therefore runs a cell with no query load, XOR, TBL or
     * USQADD: 8 vector ALU ops per cell instead of 11 (the last 10 of 160 columns
     * for 150 bp mates). The freed-cell override never fires there either: it
     * compares s2 with a base code or FREED_INACTIVE8, never 16. The FScan bodies
     * apply no boundary mask below jsplit, so nothing else differs. jsplit is
     * taken over the real lanes, and a dummy tail lane is frozen from the start,
     * so its cells in the range do not matter. A lane whose len2 is a multiple of
     * 16 pins jsplit to at most that len2, so the range is empty then. The
     * biased (!USQADD) body is excluded: its pad cell is vqsubq(vqaddq(h, shift),
     * shift), which is not h when h + shift saturates. Default ON; 0 leaves the
     * range empty. */
    int jzero = jdummy;
    if (USQADD && FScan && rescue_padcols_enabled()) {
        int maxLen2 = 0;
        for (int l = 0; l < SIMD_WIDTH8; l++)
            if (p[l].len2 > maxLen2) maxLen2 = p[l].len2;
        jzero = maxLen2 < jsplit ? maxLen2 : jsplit;
    }
    const bool qe_revscan = rescue_qe_revscan_enabled();

    /* Per-row epilogue, shared by the one-row and two-row sweeps. Threads the
     * cross-row state (pimax_vec lagged row-max store, gmax/te/qe, the frozen
     * and done masks) and MUST run once per row in ascending row order,
     * so freezing at row i suppresses row i+1 -- which is exactly what lets the
     * paired sweep call it twice back to back and stay byte-identical to the
     * one-row loop. EPI_INLINE_QE selects how the query-end column is found:
     *   false -- the one-row path's lazy rescan of the stored H for this row,
     *            restricted to the QE_BLK block(s) that can hold the row max;
     *   true  -- a column value already carried per-cell by the paired sweep
     *            (its row i never stores H, so there is nothing to rescan).
     * Both compute min{ j : H1[j+1] == imax }, so the two are byte-identical. */
#define KSWV_U8_EPILOGUE(EPI_ROW, EPI_IMAX, EPI_INLINE_QE, EPI_COL, EPI_BLOCKMAX, EPI_HBASE) \
    {                                                                           \
        const int __row = (EPI_ROW);                                            \
        const uint8x16_t __imax = (EPI_IMAX);                                   \
        uint8_t *const __bmax = (EPI_BLOCKMAX);                                 \
        const uint8_t *const __hbase = (EPI_HBASE);                             \
        int16x8_t i_vec = vdupq_n_s16((int16_t)__row);   /* row mod 2^16 */     \
        /* Close the final (possibly partial) block for the lazy scan; the      \
         * inline-argmax path neither fills the checkpoints nor scans them. */  \
        if (!(EPI_INLINE_QE))                                                    \
            vst1q_u8(__bmax + ((ncol - 1) / QE_BLK) * SIMD_WIDTH8, __imax);      \
        /* Block I - row max tracking (lagged one row via pimax_vec). */        \
        if (__row > 0) {                                                        \
            uint8x16_t cmp_gt = vcgtq_u8(__imax, pimax_vec);                     \
            pimax_vec = vbslq_u8(cmp_gt, zero_vec, pimax_vec);                   \
            vst1q_u8(rowMax + (__row - 1) * SIMD_WIDTH8, pimax_vec);             \
        }                                                                       \
        pimax_vec = __imax;                                                      \
        /* Block II: gmax, te. (The former minsc / row-max / cmp0 scalar     \
         * bitmasks were dead -- nothing read them -- and are gone.) */        \
        uint8x16_t cmp0 = vcgtq_u8(__imax, gmax_vec);                            \
        uint8x16_t cmp0_active = vbicq_u8(cmp0, frozen_vec);                     \
        /* te is int16 per lane: widen the ACTIVE mask by zipping it with     \
         * itself. Zip distributes over the bic, so this equals the old        \
         * zip-both-then-bic form in half the ops. */                          \
        uint16x8_t cmp_lo_16 = vreinterpretq_u16_u8(vzip1q_u8(cmp0_active, cmp0_active)); \
        uint16x8_t cmp_hi_16 = vreinterpretq_u16_u8(vzip2q_u8(cmp0_active, cmp0_active)); \
        uint8x16_t new_gmax = vmaxq_u8(gmax_vec, __imax);                        \
        gmax_vec = vbslq_u8(frozen_vec, gmax_vec, new_gmax);                     \
        te_vec_lo = vbslq_s16(cmp_lo_16, i_vec, te_vec_lo);                      \
        te_vec_hi = vbslq_s16(cmp_hi_16, i_vec, te_vec_hi);                      \
        if (!(EPI_INLINE_QE)) {                                                  \
            if (vmaxvq_u8(cmp0_active) && qe_revscan) {                          \
                /* Backward block rescan; see rescue_qe_revscan_enabled. */      \
                uint8x16_t iqe_vec = vdupq_n_u8(0xFF);                           \
                uint8x16_t pending = cmp0_active;                                \
                const uint8_t *colIdx = this->colIdx8;                           \
                const int nblocks = (ncol + QE_BLK - 1) / QE_BLK;                \
                for (int b = 0; b < nblocks; b++) {                             \
                    uint8x16_t reached = vceqq_u8(vld1q_u8(__bmax + b * SIMD_WIDTH8), __imax); \
                    uint8x16_t newly = vandq_u8(reached, pending);               \
                    pending = vbicq_u8(pending, reached);                        \
                    if (vmaxvq_u8(newly)) {                                      \
                        const int j0 = b * QE_BLK;                               \
                        const int j1 = (j0 + QE_BLK < ncol) ? (j0 + QE_BLK) : ncol; \
                        uint8x16_t bqe = iqe_vec;                                \
                        for (int j2 = j1 - 1; j2 >= j0; j2--)                    \
                            bqe = vbslq_u8(vceqq_u8(vld1q_u8(__hbase + j2 * SIMD_WIDTH8), __imax), \
                                           vld1q_u8(colIdx + j2 * SIMD_WIDTH8), bqe); \
                        iqe_vec = vbslq_u8(newly, bqe, iqe_vec);                 \
                    }                                                           \
                    if (!vmaxvq_u8(pending)) break;                              \
                }                                                               \
                qe_vec = vbslq_u8(cmp0_active, iqe_vec, qe_vec);                 \
            } else if (vmaxvq_u8(cmp0_active)) {                                 \
                uint8x16_t iqe_vec = vdupq_n_u8(0xFF);                           \
                uint8x16_t foundBlk = zero_vec;                                  \
                const uint8_t *colIdx = this->colIdx8;                           \
                const int nblocks = (ncol + QE_BLK - 1) / QE_BLK;                \
                for (int b = 0; b < nblocks; b++) {                             \
                    uint8x16_t reached = vceqq_u8(vld1q_u8(__bmax + b * SIMD_WIDTH8), __imax); \
                    uint8x16_t newly = vandq_u8(vbicq_u8(reached, foundBlk), cmp0_active); \
                    foundBlk = vorrq_u8(foundBlk, reached);                      \
                    if (vmaxvq_u8(newly)) {                                      \
                        const int j0 = b * QE_BLK;                               \
                        const int j1 = (j0 + QE_BLK < ncol) ? (j0 + QE_BLK) : ncol; \
                        uint8x16_t got = zero_vec;                               \
                        for (int j2 = j0; j2 < j1; j2++) {                       \
                            uint8x16_t eq = vandq_u8(                            \
                                vceqq_u8(vld1q_u8(__hbase + j2 * SIMD_WIDTH8), __imax), newly); \
                            uint8x16_t first = vbicq_u8(eq, got);                \
                            iqe_vec = vbslq_u8(first, vld1q_u8(colIdx + j2 * SIMD_WIDTH8), iqe_vec); \
                            got = vorrq_u8(got, eq);                             \
                        }                                                       \
                    }                                                           \
                    if (!vmaxvq_u8(vbicq_u8(cmp0_active, foundBlk))) break;      \
                }                                                               \
                qe_vec = vbslq_u8(cmp0_active, iqe_vec, qe_vec);                 \
            }                                                                   \
        } else {                                                                \
            qe_vec = vbslq_u8(cmp0_active, (EPI_COL), qe_vec);                   \
        }                                                                       \
        /* Check end score threshold */                                        \
        uint8x16_t cmp_end = vcgeq_u8(gmax_vec, endsc_vec);                      \
        uint8x16_t just_hit = vandq_u8(cmp_end, has_endsc_vec);                  \
        frozen_vec = vorrq_u8(frozen_vec, just_hit);                             \
        /* Byte-range saturation check on the biased score. */                  \
        uint8x16_t left_vec = vqaddq_u8(gmax_vec, sft_vec);                      \
        uint8x16_t cmp2 = vcgeq_u8(left_vec, cmax_vec);                          \
        /* just_hit is exactly the old (cmp_end_msk & endsc_msk_a) lane set;   \
         * accumulate both exit causes lane-wise (see done_vec). */             \
        done_vec = vorrq_u8(done_vec, vorrq_u8(just_hit, cmp2));                 \
    }

    /* Two-target-row cell: rows i and i+1 at column j in one body. Row i's
     * diagonal is H0[j] (= H(i-1,j-1)); row i+1's diagonal is row i's H at the
     * PREVIOUS column, carried in d1, and its vertical carry is row i's f21_0,
     * handed over in a register. Only row i+1's H and F reach memory (row i's are
     * consumed entirely by row i+1), so the pair costs five memory ops for two
     * cells. Arithmetic is cell-for-cell identical to KSWV_NEON_U8_CELL. The
     * query-end column is recovered one of two ways (LazyQE, see
     * rescue_lazyqe_enabled): lazily, by writing row i's H back into the dead
     * diagonal slot H0[j] and checkpointing both rows' running maxima per
     * QE_BLK for a post-row rescan; or inline, tracking the argmax column per
     * row (j_v, strict-greater blend). BND0/BND1 are the per-row boundary masks;
     * APPLY_BND/NEED_DUMMY fold at compile time like the one-row macro.
     * Persistent per-sweep regs: imax0/1, e11_0/1, d1 (+ col0/1, j_v inline). */
#define KSWV_NEON_U8_CELL_PAIR(APPLY_BND, BND0, BND1, NEED_DUMMY)               \
        {                                                                       \
            uint8x16_t s2 = vld1q_u8(seq2SoA + j * SIMD_WIDTH8);                 \
            uint8x16_t f11 = vld1q_u8(F + (j + 1) * SIMD_WIDTH8);                \
            uint8x16_t h00 = vld1q_u8(H0 + j * SIMD_WIDTH8);                     \
            uint8x16_t cmpq;                                                     \
            if (NEED_DUMMY && !USQADD) cmpq = vceqq_u8(s2, qpad_vec);            \
            /* ---- Row i (diagonal H0[j]) ---- */                              \
            uint8x16_t sbt0 = vqtbl1q_u8(permSft, KSWV_U8_IDX(s1_0, s2));           \
            if (NEED_DUMMY && !USQADD)                                           \
                sbt0 = vbslq_u8(cmpq, sft_vec, sbt0);                            \
            if (HasFreed && !AddC)                                               \
                sbt0 = vbslq_u8(vceqq_u8(s2, active_frread_0), freedval_vec, sbt0); \
            uint8x16_t m11_0;                                                    \
            if (USQADD) {                                                        \
                m11_0 = NEON_SQADD_U8(h00, sbt0);                                \
                if (APPLY_BND) m11_0 = vbslq_u8((BND0), zero_vec, m11_0);        \
            } else {                                                            \
                m11_0 = vqaddq_u8(h00, sbt0);                                    \
                if (APPLY_BND) m11_0 = vbslq_u8((BND0), zero_vec, m11_0);        \
                m11_0 = vqsubq_u8(m11_0, sft_vec);                              \
            }                                                                   \
            uint8x16_t hme0 = vmaxq_u8(m11_0, e11_0);                            \
            uint8x16_t h11_0 = vmaxq_u8(hme0, f11);                              \
            /* LazyQE: row i's H for column j lands in the diagonal slot just     \
             * consumed above (H0[j]); the rescan reads it back at index j. */  \
            if (LazyQE) vst1q_u8(H0 + j * SIMD_WIDTH8, h11_0);                   \
            else col0 = vbslq_u8(vcgtq_u8(h11_0, imax0), j_v, col0);             \
            imax0 = vmaxq_u8(imax0, h11_0);                                      \
            uint8x16_t mf0 = vmaxq_u8(m11_0, f11);                               \
            e11_0 = vmaxq_u8(vqsubq_u8(mf0, oe_ins_vec),                         \
                             vqsubq_u8(e11_0, e_ins_vec));                       \
            uint8x16_t f21_0 = vmaxq_u8(vqsubq_u8(hme0, oe_del_vec),             \
                                        vqsubq_u8(f11, e_del_vec));              \
            /* ---- Row i+1 (diagonal d1 = row i's prev-col H; vcarry f21_0) -- */  \
            uint8x16_t sbt1 = vqtbl1q_u8(permSft, KSWV_U8_IDX(s1_1, s2));           \
            if (NEED_DUMMY && !USQADD)                                           \
                sbt1 = vbslq_u8(cmpq, sft_vec, sbt1);                            \
            if (HasFreed && !AddC)                                               \
                sbt1 = vbslq_u8(vceqq_u8(s2, active_frread_1), freedval_vec, sbt1); \
            uint8x16_t m11_1;                                                    \
            if (USQADD) {                                                        \
                m11_1 = NEON_SQADD_U8(d1, sbt1);                                 \
                if (APPLY_BND) m11_1 = vbslq_u8((BND1), zero_vec, m11_1);        \
            } else {                                                            \
                m11_1 = vqaddq_u8(d1, sbt1);                                     \
                if (APPLY_BND) m11_1 = vbslq_u8((BND1), zero_vec, m11_1);        \
                m11_1 = vqsubq_u8(m11_1, sft_vec);                              \
            }                                                                   \
            uint8x16_t hme1 = vmaxq_u8(m11_1, e11_1);                            \
            uint8x16_t h11_1 = vmaxq_u8(hme1, f21_0);                            \
            if (!LazyQE) col1 = vbslq_u8(vcgtq_u8(h11_1, imax1), j_v, col1);     \
            imax1 = vmaxq_u8(imax1, h11_1);                                      \
            uint8x16_t mf1 = vmaxq_u8(m11_1, f21_0);                             \
            e11_1 = vmaxq_u8(vqsubq_u8(mf1, oe_ins_vec),                         \
                             vqsubq_u8(e11_1, e_ins_vec));                       \
            uint8x16_t f21_1 = vmaxq_u8(vqsubq_u8(hme1, oe_del_vec),             \
                                        vqsubq_u8(f21_0, e_del_vec));            \
            vst1q_u8(H1 + (j + 1) * SIMD_WIDTH8, h11_1);                         \
            vst1q_u8(F + (j + 1) * SIMD_WIDTH8, f21_1);                          \
            d1 = h11_0;                                                          \
            if (!LazyQE) j_v = vaddq_u8(j_v, one_vec);                           \
        }

    /* ---- FScan: the two-row cell rebuilt around G = max(m11, f11) ----------
     * Naming: in this kernel e11 is the IN-ROW (horizontal, query-direction)
     * gap, the only state carried column to column, and F is the vertical gap
     * carried row to row through memory. oe = o + e, the same byte for both
     * gaps on this path (the dispatcher's condition).
     *
     * The cell, with G = max(m11, f11) and T = sat(G - oe):
     *      H  = max(G, e11)
     *      e' = max(T, sat(e11 - e_ins))
     *      f' = max(T, sat(f11 - e_del))
     *      row max over G
     * 11 vector ALU ops per cell against the original's 13 (it built three
     * maxes, hme = max(m11, e11), H and mf = max(m11, f11), and two opens).
     *
     * 1) F opens from G, i.e. never from E. sat(G - oe) = max(sat(m11 - oe),
     *    sat(f11 - oe)), and the second term is dominated by sat(f11 - e_del)
     *    (oe >= e_del), so f' is the textbook F with the E -> F transition
     *    (a vertical gap opened straight out of a horizontal one) removed. The
     *    original kept that transition through hme; it changes no H. Take any
     *    path that uses it: a horizontal gap of a columns then a vertical gap
     *    of b rows, from cell X to cell Y. Its twin runs the vertical gap
     *    first, then the horizontal one, between the same two cells, at the
     *    same cost (oe + (b-1)e_del + oe + (a-1)e_ins; with the clamp at 0,
     *    sat(sat(x - p) - q) == sat(x - p - q) either way round), and the
     *    recurrence admits it, since e' still opens from G, which contains
     *    F. Gap moves never read the substitution score or the boundary mask,
     *    so the twin exists wherever the original does, pad rows and columns
     *    included. The twin ends in E where the original ended in F; the one
     *    move F has that E lacks is extending vertically, and that path's twin
     *    is again the vertical-first one with the longer vertical gap. So every
     *    H, the only per-cell value the kernel emits or carries between rows
     *    as a score (F in memory is internal), is unchanged. With the E term
     *    gone, one T serves both gaps, and row i's F no longer waits on row i's
     *    e11, so row i+1 no longer does either.
     *
     * 2) The row max is taken over G, not H: e11 at column j is at most
     *    max_{k<j} G_k (induction from e11 = 0 at column 0; sat(x - a) <= x),
     *    so every PREFIX max of H equals the prefix max of G. The row max, the
     *    QE_BLK checkpoints (prefix maxima) and the inline strict-greater
     *    argmax (H_j > M_{j-1} iff G_j > M_{j-1}, since e11_j <= M_{j-1}) are
     *    therefore unchanged, and the stored H the lazy rescan reads is still
     *    H, so its min{ j : H_j == rowmax } is untouched. This keeps e11 off
     *    the imax path at no cost.
     *
     * e11's loop-carried chain stays one qsub + one max per column, and H is
     * now a leaf (store and next diagonal only), so no rolled-loop register
     * copy is needed for the carried diagonal either.
     *
     * Both points hold for any m11, so the boundary blend (which only zeroes
     * m11) composes unchanged -- the 0xFF sentinel columns still let e11/F
     * flow. Only its query half survives here, as cb_ = vtst(s2, 0x80)
     * (COLBND), built once per column for both rows; the reference half is gone
     * (see the note above kswv_neon_u8). */
    /* KSWV_U8_SK_S1 / KSWV_U8_SK_FIN below split this macro for row i + 1 of
     * the pipelined FScan sweep (the score gather and its blends in S1, the add
     * and the boundary blend in FIN); a change here must be made there too. */
#define KSWV_U8_FS_M11(M, DIAG, S1, AFR, APPLY_BND, BND, NEED_DUMMY, ZERO)      \
            if (ZERO) {                                                         \
                /* [jzero, jsplit): the score is 0 in every lane (see jzero). */ \
                M = (DIAG);                                                     \
            } else {                                                            \
                uint8x16_t sbt_ = vqtbl1q_u8(permSft, KSWV_U8_IDX((S1), s2));       \
                if (NEED_DUMMY && !USQADD)                                       \
                    sbt_ = vbslq_u8(cmpq, sft_vec, sbt_);                        \
                if (HasFreed && !AddC)                                           \
                    sbt_ = vbslq_u8(vceqq_u8(s2, (AFR)), freedval_vec, sbt_);    \
                if (USQADD) {                                                    \
                    M = NEON_SQADD_U8((DIAG), sbt_);                             \
                    if (APPLY_BND) M = vbslq_u8((BND), zero_vec, M);             \
                } else {                                                        \
                    M = vqaddq_u8((DIAG), sbt_);                                 \
                    if (APPLY_BND) M = vbslq_u8((BND), zero_vec, M);             \
                    M = vqsubq_u8(M, sft_vec);                                   \
                }                                                               \
            }
    /* The pipelined sweep (KSWV_U8_SKEW below, the default outside Apple
     * builds) computes this cell split across its stages; a change here must
     * be made there too. */
#define KSWV_NEON_U8_CELL_PAIR_FS(APPLY_BND, BND0, BND1, NEED_DUMMY, COLBND, ZERO) \
        {                                                                       \
            uint8x16_t s2 = vld1q_u8(seq2SoA + j * SIMD_WIDTH8);                 \
            uint8x16_t f11 = vld1q_u8(F + (j + 1) * SIMD_WIDTH8);                \
            uint8x16_t h00 = vld1q_u8(H0 + j * SIMD_WIDTH8);                     \
            uint8x16_t cmpq;                                                     \
            if (NEED_DUMMY && !USQADD) cmpq = vceqq_u8(s2, qpad_vec);            \
            (void) cmpq;                                                         \
            uint8x16_t cb_ = zero_vec;                                           \
            if (COLBND) cb_ = vtstq_u8(s2, highbit_vec);                         \
            (void) cb_;                                                          \
            /* ---- Row i (diagonal H0[j]) ---- */                              \
            uint8x16_t m0_;                                                      \
            KSWV_U8_FS_M11(m0_, h00, s1_0, active_frread_0, APPLY_BND, BND0, NEED_DUMMY, ZERO) \
            const uint8x16_t g0_ = vmaxq_u8(m0_, f11);                           \
            const uint8x16_t t0_ = vqsubq_u8(g0_, oe_vec);                       \
            const uint8x16_t f0_ = vmaxq_u8(t0_, vqsubq_u8(f11, e_del_vec));     \
            const uint8x16_t h0_ = vmaxq_u8(g0_, e11_0);                         \
            if (LazyQE) vst1q_u8(H0 + j * SIMD_WIDTH8, h0_);                     \
            else col0 = vbslq_u8(vcgtq_u8(g0_, imax0), j_v, col0);               \
            imax0 = vmaxq_u8(imax0, g0_);                                        \
            e11_0 = vmaxq_u8(t0_, vqsubq_u8(e11_0, e_ins_vec));                  \
            /* ---- Row i+1 (diagonal d1, vertical carry f0_) ---- */            \
            uint8x16_t m1_;                                                      \
            KSWV_U8_FS_M11(m1_, d1, s1_1, active_frread_1, APPLY_BND, BND1, NEED_DUMMY, ZERO)    \
            const uint8x16_t g1_ = vmaxq_u8(m1_, f0_);                           \
            const uint8x16_t t1_ = vqsubq_u8(g1_, oe_vec);                       \
            vst1q_u8(F + (j + 1) * SIMD_WIDTH8,                                  \
                     vmaxq_u8(t1_, vqsubq_u8(f0_, e_del_vec)));                  \
            const uint8x16_t h1_ = vmaxq_u8(g1_, e11_1);                         \
            if (!LazyQE) col1 = vbslq_u8(vcgtq_u8(g1_, imax1), j_v, col1);       \
            imax1 = vmaxq_u8(imax1, g1_);                                        \
            e11_1 = vmaxq_u8(t1_, vqsubq_u8(e11_1, e_ins_vec));                  \
            vst1q_u8(H1 + (j + 1) * SIMD_WIDTH8, h1_);                           \
            d1 = h0_;                                                            \
            if (!LazyQE) j_v = vaddq_u8(j_v, one_vec);                           \
        }

    /* Column-range driver: run BODY over [j, hi) in QE_BLK-aligned blocks and
     * run CKPT (the running-row-max checkpoint store) at every block boundary
     * crossed. Replaces a per-cell `j == qeNext` compare-and-branch: the cell
     * bodies are branch-free and the checkpoint is one store per QE_BLK
     * columns. A range that ends off a block boundary (a partial final block,
     * or the biased body's jdummy) leaves the block open for the next range,
     * exactly as the per-cell cadence did; the epilogue closes the last
     * partial block. Block b is written after column QE_BLK*b + QE_BLK - 1,
     * the same cell the per-cell test fired on. */
#define KSWV_U8_BLOCKS(hi, CKPT, BODY)                                          \
        for (; j < (hi); ) {                                                    \
            const int jnb_ = ((j / QE_BLK) + 1) * QE_BLK;                       \
            const int jend_ = jnb_ < (hi) ? jnb_ : (hi);                        \
            for (; j < jend_; j++) BODY                                         \
            if ((j % QE_BLK) == 0) { CKPT }                                     \
        }
    /* The two-row drivers for the original cell and the FScan cell: the
     * rolled block loop above, with row i+1's diagonal carried in d1. */
#define KSWV_U8_BLOCKS2(hi, CKPT, APPLY_BND, BND0, BND1, NEED_DUMMY)            \
        KSWV_U8_BLOCKS(hi, CKPT, KSWV_NEON_U8_CELL_PAIR(APPLY_BND, BND0, BND1, NEED_DUMMY))
#define KSWV_U8_BLOCKS2_FS(hi, CKPT, APPLY_BND, BND0, BND1, NEED_DUMMY, COLBND, ZERO) \
        KSWV_U8_BLOCKS(hi, CKPT, KSWV_NEON_U8_CELL_PAIR_FS(APPLY_BND, BND0, BND1, \
                                                           NEED_DUMMY, COLBND, ZERO))
    /* KSWV_U8_FS_SKEW selects the pipelined sweep below: on by default outside
     * Apple builds (which run the rolled KSWV_U8_BLOCKS2_FS above), and
     * settable either way (-DKSWV_U8_FS_SKEW=0 / =1), e.g. to run it on a Mac. */
#ifndef KSWV_U8_FS_SKEW
#if defined(__APPLE__)
#define KSWV_U8_FS_SKEW 0
#else
#define KSWV_U8_FS_SKEW 1
#endif
#endif
#if KSWV_U8_FS_SKEW
    /* Two-deep software pipeline of the FScan two-row sweep (KSWV_U8_FS_SKEW).
     * The pair cell is ~25 vector uops (22 ALU + 3 stores) per column, but its
     * load -> store dependency chain is ~24 cycles (the H0 / F / query loads, the
     * row-i score, G, T and F', then row i+1's G, T and the F store). Neoverse V2
     * cannot keep the ~4 columns of uops that chain needs waiting in its vector
     * issue queues, so the rolled loop runs well above its issue floor. Each
     * iteration therefore does, in program order:
     *   S1 for column j+2: the three loads, both score gathers, row i's m11 and
     *      the F decay sat(F[j+3] - e_del);
     *   S2 for column j+1: row i's G = max(m11, F), T = sat(G - oe) and F';
     *   the rest of column j (row i's H store, imax, e11, and all of row i+1).
     * Only independent work moves earlier, so every cell computes the same
     * expressions from the same inputs: S1 of column j+2 reads H0[j+2] and
     * F[j+3], which no store of columns j or j+1 (H0[j], H0[j+1], F[j+1], F[j+2],
     * H1[j+1], H1[j+2]) touches, so it sees the previous row pair's values exactly
     * as the rolled loop does. The loop-carried state (d1, e11_0, e11_1, imax0,
     * imax1) and the QE_BLK checkpoints are updated in the same column order. The
     * loop is unrolled by two so the stage hand-off needs no vector movs. The
     * cell itself is KSWV_NEON_U8_CELL_PAIR_FS split across the stages; a change
     * to that cell or to KSWV_U8_FS_M11 must be made here too. */
#if defined(__clang__)
#define KSWV_U8_SK_UNROLL2 _Pragma("clang loop unroll_count(2)")
#elif defined(__GNUC__)
#define KSWV_U8_SK_UNROLL2 _Pragma("GCC unroll 2")
#else
#define KSWV_U8_SK_UNROLL2
#endif
#define KSWV_U8_SK_S1(C, M0, F11, FD, SB1, CB, APPLY_BND, NEED_DUMMY, COLBND, ZERO)         \
        {                                                                                   \
            const uint8x16_t s2 = vld1q_u8(seq2SoA + (C) * SIMD_WIDTH8);                    \
            F11 = vld1q_u8(F + ((C) + 1) * SIMD_WIDTH8);                                    \
            const uint8x16_t h00 = vld1q_u8(H0 + (C) * SIMD_WIDTH8);                        \
            uint8x16_t cmpq;                                                                \
            if (NEED_DUMMY && !USQADD) cmpq = vceqq_u8(s2, qpad_vec);                       \
            (void) cmpq;                                                                    \
            CB = zero_vec;                                                                  \
            if (COLBND) CB = vtstq_u8(s2, highbit_vec);                                     \
            KSWV_U8_FS_M11(M0, h00, s1_0, active_frread_0, APPLY_BND, CB, NEED_DUMMY, ZERO) \
            FD = vqsubq_u8(F11, e_del_vec);                                                 \
            if (ZERO) {                                                                     \
                SB1 = zero_vec;   /* unread: SK_FIN takes row i+1's diagonal as is */       \
            } else {                                                                        \
                SB1 = vqtbl1q_u8(permSft, KSWV_U8_IDX(s1_1, s2));                              \
                if (NEED_DUMMY && !USQADD) SB1 = vbslq_u8(cmpq, sft_vec, SB1);              \
                if (HasFreed && !AddC) SB1 = vbslq_u8(vceqq_u8(s2, active_frread_1), freedval_vec, SB1); \
            }                                                                               \
        }
#define KSWV_U8_SK_S2(M0, F11, FD, G0, T0, F0) \
        {                                      \
            G0 = vmaxq_u8((M0), (F11));        \
            T0 = vqsubq_u8(G0, oe_vec);        \
            F0 = vmaxq_u8(T0, (FD));           \
        }
#define KSWV_U8_SK_FIN(G0, T0, F0, SB1, CB, APPLY_BND, ZERO)                                \
        {                                                                                   \
            const uint8x16_t h0_ = vmaxq_u8((G0), e11_0);                                   \
            if (LazyQE) vst1q_u8(H0 + j * SIMD_WIDTH8, h0_);                                \
            else col0 = vbslq_u8(vcgtq_u8((G0), imax0), j_v, col0);                         \
            imax0 = vmaxq_u8(imax0, (G0));                                                  \
            e11_0 = vmaxq_u8((T0), vqsubq_u8(e11_0, e_ins_vec));                            \
            uint8x16_t m1_;                                                                 \
            if (ZERO) {                                                                     \
                m1_ = d1;                                                                   \
            } else if (USQADD) {                                                            \
                m1_ = NEON_SQADD_U8(d1, (SB1));                                             \
                if (APPLY_BND) m1_ = vbslq_u8((CB), zero_vec, m1_);                         \
            } else {                                                                        \
                m1_ = vqaddq_u8(d1, (SB1));                                                 \
                if (APPLY_BND) m1_ = vbslq_u8((CB), zero_vec, m1_);                         \
                m1_ = vqsubq_u8(m1_, sft_vec);                                              \
            }                                                                               \
            const uint8x16_t g1_ = vmaxq_u8(m1_, (F0));                                     \
            const uint8x16_t t1_ = vqsubq_u8(g1_, oe_vec);                                  \
            vst1q_u8(F + (j + 1) * SIMD_WIDTH8, vmaxq_u8(t1_, vqsubq_u8((F0), e_del_vec))); \
            const uint8x16_t h1_ = vmaxq_u8(g1_, e11_1);                                    \
            if (!LazyQE) col1 = vbslq_u8(vcgtq_u8(g1_, imax1), j_v, col1);                  \
            imax1 = vmaxq_u8(imax1, g1_);                                                   \
            e11_1 = vmaxq_u8(t1_, vqsubq_u8(e11_1, e_ins_vec));                             \
            vst1q_u8(H1 + (j + 1) * SIMD_WIDTH8, h1_);                                      \
            d1 = h0_;                                                                       \
            if (!LazyQE) j_v = vaddq_u8(j_v, one_vec);                                      \
        }
#define KSWV_U8_SKEW(hi, CKPT, APPLY_BND, NEED_DUMMY, COLBND, ZERO)                              \
        if (j < (hi)) {                                                                          \
            /* a*: column j after S2 (next to finish); b*: column j+1 after S1 */                \
            uint8x16_t aG, aT, aF, aSB, aCB, bM, bF11, bFD, bSB, bCB;                            \
            {                                                                                    \
                uint8x16_t m_, f_, fd_;                                                          \
                KSWV_U8_SK_S1(j, m_, f_, fd_, aSB, aCB, APPLY_BND, NEED_DUMMY, COLBND, ZERO)     \
                KSWV_U8_SK_S2(m_, f_, fd_, aG, aT, aF)                                           \
            }                                                                                    \
            bM = bF11 = bFD = bSB = bCB = zero_vec;                                              \
            if (j + 1 < (hi))                                                                    \
                KSWV_U8_SK_S1(j + 1, bM, bF11, bFD, bSB, bCB, APPLY_BND, NEED_DUMMY, COLBND, ZERO) \
            for (; j + 2 < (hi); ) {                                                             \
                const int jnb_ = ((j / QE_BLK) + 1) * QE_BLK;                                    \
                const int jend_ = jnb_ < (hi) - 2 ? jnb_ : (hi) - 2;                             \
                KSWV_U8_SK_UNROLL2                                                               \
                for (; j < jend_; j++) {                                                         \
                    uint8x16_t nM, nF11, nFD, nSB, nCB, nG, nT, nF;                              \
                    KSWV_U8_SK_S1(j + 2, nM, nF11, nFD, nSB, nCB, APPLY_BND, NEED_DUMMY, COLBND, ZERO) \
                    KSWV_U8_SK_S2(bM, bF11, bFD, nG, nT, nF)                                     \
                    KSWV_U8_SK_FIN(aG, aT, aF, aSB, aCB, APPLY_BND, ZERO)                        \
                    aG = nG; aT = nT; aF = nF; aSB = bSB; aCB = bCB;                             \
                    bM = nM; bF11 = nF11; bFD = nFD; bSB = nSB; bCB = nCB;                       \
                }                                                                                \
                if ((j % QE_BLK) == 0) { CKPT }                                                  \
            }                                                                                    \
            if (j + 1 < (hi)) {                                                                  \
                uint8x16_t nG, nT, nF;                                                           \
                KSWV_U8_SK_S2(bM, bF11, bFD, nG, nT, nF)                                         \
                KSWV_U8_SK_FIN(aG, aT, aF, aSB, aCB, APPLY_BND, ZERO)                            \
                j++;                                                                             \
                if ((j % QE_BLK) == 0) { CKPT }                                                  \
                aG = nG; aT = nT; aF = nF; aSB = bSB; aCB = bCB;                                 \
            }                                                                                    \
            KSWV_U8_SK_FIN(aG, aT, aF, aSB, aCB, APPLY_BND, ZERO)                                \
            j++;                                                                                 \
            if ((j % QE_BLK) == 0) { CKPT }                                                      \
        }
#endif
#define KSWV_U8_CKPT_PAIR                                                       \
        if (LazyQE) {                                                           \
            vst1q_u8(blockMax  + (j / QE_BLK - 1) * SIMD_WIDTH8, imax0);        \
            vst1q_u8(blockMax1 + (j / QE_BLK - 1) * SIMD_WIDTH8, imax1);        \
        }
#define KSWV_U8_CKPT_ONE                                                        \
        vst1q_u8(blockMax + (j / QE_BLK - 1) * SIMD_WIDTH8, imax_vec);

    int i = 0, limit = nrow;
    while (i < nrow)
    {
        /* ---- Two-target-row fast path ---------------------------------------
         * Taken when a full pair remains AND both rows lie on the same side of
         * minLen1, so one uniform column-range body serves the pair. The single
         * pair that straddles minLen1 (i < minLen1 <= i+1) fails the guard and
         * drops to the one-row body below, as does the final odd row and every
         * row when RowPair is compiled out. */
        /* FScan has no reference half of the boundary mask (see the note
         * above kswv_neon_u8), so any two rows pair up there. */
        if (RowPair && i + 1 < nrow &&
            (FScan || (i + 1 < minLen1) || (i >= minLen1))) {
            /* Cpg: the raw (CpG-labelled) bytes pick the freed lanes below; the
             * cells score the decoded base codes (kswv_cpg_decode_u8). */
            const uint8x16_t s1r_0 = vld1q_u8(seq1SoA + (i + 0) * SIMD_WIDTH8);
            const uint8x16_t s1r_1 = vld1q_u8(seq1SoA + (i + 1) * SIMD_WIDTH8);
            /* AddC: the rows' additive codes (see kswv_freed_add_code). */
            uint8x16_t s1_0 = Cpg ? kswv_cpg_decode_u8(s1r_0)
                            : AddC ? vqtbx1q_u8(s1r_0, addc_row_vec, s1r_0) : s1r_0;
            uint8x16_t s1_1 = Cpg ? kswv_cpg_decode_u8(s1r_1)
                            : AddC ? vqtbx1q_u8(s1r_1, addc_row_vec, s1r_1) : s1r_1;
            uint8x16_t imax0 = zero_vec, imax1 = zero_vec;
            /* Inline-argmax state (only touched when !LazyQE). */
            uint8x16_t col0 = zero_vec, col1 = zero_vec;
            uint8x16_t e11_0 = zero_vec, e11_1 = zero_vec;
            uint8x16_t d1 = zero_vec, j_v = zero_vec;

            /* Freed-cell override built once per row for BOTH rows of the pair
             * (s1 differs between them); see the one-row body below for the
             * fold into a single per-lane active_frread. */
            uint8x16_t freedval_vec, active_frread_0, active_frread_1;
            if (HasFreed && !AddC) {
                freedval_vec = vdupq_n_u8((uint8_t)(fr_val + (USQADD ? 0 : (int)shift)));
                /* Cpg: the cell is freed only on a row whose raw byte is the
                 * label fr_ref + 4 (fr_ref2 == fr_ref there). */
                const int lab_ = Cpg ? 4 : 0;
                const uint8x16_t frv  = vdupq_n_u8((uint8_t)(fr_ref + lab_));
                const uint8x16_t frv2 = vdupq_n_u8((uint8_t)(fr_ref2 + lab_));
                const uint8x16_t frd  = vdupq_n_u8((uint8_t)fr_read);
                const uint8x16_t frd2 = vdupq_n_u8((uint8_t)fr_read2);
                const uint8x16_t fin  = vdupq_n_u8(FREED_INACTIVE8);
                const uint8x16_t r0_ = Cpg ? s1r_0 : s1_0, r1_ = Cpg ? s1r_1 : s1_1;
                active_frread_0 = vbslq_u8(vceqq_u8(r0_, frv2), frd2, fin);
                active_frread_0 = vbslq_u8(vceqq_u8(r0_, frv),  frd, active_frread_0);
                active_frread_1 = vbslq_u8(vceqq_u8(r1_, frv2), frd2, fin);
                active_frread_1 = vbslq_u8(vceqq_u8(r1_, frv),  frd, active_frread_1);
            }

            int j = 0;
            if (FScan) {
                /* Only the query half of the boundary mask survives (see the
                 * note above kswv_neon_u8), and only from jsplit on, where its
                 * column half cb_ = vtst(s2, 0x80) is built once per column
                 * for both rows: one shared op plus one blend per cell, in
                 * place of an orr, a tst and a blend per cell. */
                /* Under USQADD jdummy == jsplit, so jzero splits the one
                 * range below jsplit: the gathered cells, then the all-pad
                 * columns (see jzero). Otherwise jzero == jdummy and the
                 * second range is the biased body's pad-blend columns. */
#if !KSWV_U8_FS_SKEW
                KSWV_U8_BLOCKS2_FS(jzero, KSWV_U8_CKPT_PAIR, false, zero_vec, zero_vec, false, false, false)
                if (USQADD) { KSWV_U8_BLOCKS2_FS(jsplit, KSWV_U8_CKPT_PAIR, false, zero_vec, zero_vec, false, false, true) }
                else { KSWV_U8_BLOCKS2_FS(jsplit, KSWV_U8_CKPT_PAIR, false, zero_vec, zero_vec, true, false, false) }
                KSWV_U8_BLOCKS2_FS(ncol, KSWV_U8_CKPT_PAIR, true, cb_, cb_, true, true, false)
#else
                KSWV_U8_SKEW(jzero, KSWV_U8_CKPT_PAIR, false, false, false, false)
                if (USQADD) { KSWV_U8_SKEW(jsplit, KSWV_U8_CKPT_PAIR, false, false, false, true) }
                else { KSWV_U8_SKEW(jsplit, KSWV_U8_CKPT_PAIR, false, true, false, false) }
                KSWV_U8_SKEW(ncol, KSWV_U8_CKPT_PAIR, true, true, true, false)
#endif
            } else {
                if (i + 1 < minLen1) {
                    KSWV_U8_BLOCKS2(jdummy, KSWV_U8_CKPT_PAIR, false, zero_vec, zero_vec, false)
                    KSWV_U8_BLOCKS2(jsplit, KSWV_U8_CKPT_PAIR, false, zero_vec, zero_vec, true)
                } else {
                    const uint8x16_t rb0 = vtstq_u8(s1_0, highbit_vec);
                    const uint8x16_t rb1 = vtstq_u8(s1_1, highbit_vec);
                    KSWV_U8_BLOCKS2(jdummy, KSWV_U8_CKPT_PAIR, true, rb0, rb1, false)
                    KSWV_U8_BLOCKS2(jsplit, KSWV_U8_CKPT_PAIR, true, rb0, rb1, true)
                }
                KSWV_U8_BLOCKS2(ncol, KSWV_U8_CKPT_PAIR, true,
                                vtstq_u8(vorrq_u8(s1_0, s2), highbit_vec),
                                vtstq_u8(vorrq_u8(s1_1, s2), highbit_vec), true)
            }

            /* Row epilogues in row order: a freeze at row i must suppress row
             * i+1. LazyQE rescans row i from the in-place H0 (column j at index
             * j) and row i+1 from H1 (column j at index j+1); otherwise both use
             * the inline argmax column carried by the sweep. */
            if (LazyQE) {
                KSWV_U8_EPILOGUE(i, imax0, false, zero_vec, blockMax, H0)
                if (KSWV_U8_ALL_DONE()) { limit = i; i += 1; break; }
                KSWV_U8_EPILOGUE(i + 1, imax1, false, zero_vec, blockMax1, H1 + SIMD_WIDTH8)
                if (KSWV_U8_ALL_DONE()) { limit = i + 1; i += 2; break; }
                /* Restore the column -1 boundary the in-place store clobbered
                 * (H0[0] held row i's column 0); after the swap this buffer is
                 * H1, then H0 again two rows on, when its [0] must read 0. */
                vst1q_u8(H0, zero_vec);
            } else {
                KSWV_U8_EPILOGUE(i, imax0, true, col0, blockMax, H1 + SIMD_WIDTH8)
                if (KSWV_U8_ALL_DONE()) { limit = i; i += 1; break; }
                KSWV_U8_EPILOGUE(i + 1, imax1, true, col1, blockMax, H1 + SIMD_WIDTH8)
                if (KSWV_U8_ALL_DONE()) { limit = i + 1; i += 2; break; }
            }
            (void) col0; (void) col1; (void) j_v;

            uint8_t *S = H1; H1 = H0; H0 = S;
            i += 2;
            continue;
        }

        uint8x16_t e11 = zero_vec;
        uint8x16_t h00, h11, h10, s1;
        int j;

        const uint8x16_t s1r = vld1q_u8(seq1SoA + (i + 0) * SIMD_WIDTH8);
        s1 = Cpg ? kswv_cpg_decode_u8(s1r)          /* Cpg: see the pair body */
           : AddC ? vqtbx1q_u8(s1r, addc_row_vec, s1r) : s1r;
        h10 = zero_vec;
        imax_vec = zero_vec;

        /* Freed-cell override (issue 173, bisulfite OT/OB + TAPS neutral). The
         * freed cell (s1==fr_ref, s2==fr_read) scores fr_val. s1 is
         * loop-invariant across the inner j loop, so hoist the per-row
         * comparison here; per-cell only the s2 compare + blend remains.
         * freedval_vec is fr_val biased by +shift into the u8 domain (same bias
         * temp[] carries): fr_val==w_match (GENOMIC/COLLAPSED) equals temp[0]
         * exactly, NEUTRAL (fr_val==0) scores the conversion as 0 after unbiasing.
         * When !HasFreed, all of this and the per-cell block below compile out
         * (identical codegen to today). */
        /* Free a SYMMETRIC PAIR of cells: (fr_ref,fr_read) and (fr_ref2,fr_read2).
         * GENOMIC/NEUTRAL set the mirror == primary; COLLAPSED sets it to the
         * transpose so C/T (or G/A) are interchangeable.
         *
         * Fold the pair into ONE per-lane target base, active_frread: a lane whose
         * ref is fr_ref frees against fr_read, a lane whose ref is fr_ref2 frees
         * against fr_read2, and any other lane gets FREED_INACTIVE8. The two
         * ref-side comparisons are mutually exclusive (s1 can't equal both fr_ref
         * and fr_ref2), so at most one wins per lane. s2 holds real bases 0-3, the
         * ambig/pad codes NEON_QPAD8(16)/AMBQ(8), or the 0xFF query pad — never
         * FREED_INACTIVE8 — so on a sentinel lane the single per-cell compare is
         * unconditionally false. This
         * turns the per-cell freed path into one vceqq + one vbslq (down from two
         * compares, two ands, an orr, and a blend). Both cells of the pair score
         * the same fr_val, so one freedval_vec covers the fold. */
        uint8x16_t freedval_vec, active_frread;
        if (HasFreed && !AddC) {
            /* USQADD: signed delta fr_val (no +shift bias). */
            freedval_vec = vdupq_n_u8((uint8_t)(fr_val + (USQADD ? 0 : (int)shift)));
            /* Cpg: the raw byte against the label fr_ref + 4 (see the pair body). */
            const int lab_ = Cpg ? 4 : 0;
            const uint8x16_t r_ = Cpg ? s1r : s1;
            uint8x16_t rowfreed  = vceqq_u8(r_, vdupq_n_u8((uint8_t)(fr_ref + lab_)));
            uint8x16_t rowfreed2 = vceqq_u8(r_, vdupq_n_u8((uint8_t)(fr_ref2 + lab_)));
            active_frread = vbslq_u8(rowfreed2, vdupq_n_u8((uint8_t)fr_read2),
                                     vdupq_n_u8(FREED_INACTIVE8));
            active_frread = vbslq_u8(rowfreed,  vdupq_n_u8((uint8_t)fr_read),
                                     active_frread);
        }

        /* One DP cell. BND is the boundary mask -- bit 7 set in the reference
         * base (rows past len1) or the query base (columns past this lane's
         * quantum) -- and APPLY_BND gates whether it is applied at all. Both
         * are compile-time constants at each call site, so `if (APPLY_BND)`
         * folds exactly like the `if (HasFreed)` below it and no per-cell
         * branch survives. Passing them in lets each column range pay only for
         * the half that can actually fire: nothing below both minLen1 and
         * jsplit, the hoisted per-row reference mask below jsplit, and the full
         * per-cell form from jsplit on. */
#define KSWV_NEON_U8_CELL(APPLY_BND, BND, NEED_DUMMY)                           \
        {                                                                       \
            uint8x16_t f11, s2, f21;                                            \
            h00 = vld1q_u8(H0 + j * SIMD_WIDTH8);                               \
            s2 = vld1q_u8(seq2SoA + j * SIMD_WIDTH8);                           \
            f11 = vld1q_u8(F + (j + 1) * SIMD_WIDTH8);                          \
                                                                                \
            /* Core Smith-Waterman computation using NEON */                    \
            uint8x16_t xor_val = KSWV_U8_IDX(s1, s2);                              \
            uint8x16_t sbt = vqtbl1q_u8(permSft, xor_val);                      \
                                                                                \
            /* Query-tail pad (NEON_QPAD8). In the USQADD body the gather      \
             * above already returned 0 for it (index >= 16); the biased body   \
             * must force `shift` and compares, elided below jdummy where no    \
             * lane can hold the pad -- see the jdummy note above. */           \
            if (NEED_DUMMY && !USQADD) {                                        \
                uint8x16_t cmpq = vceqq_u8(s2, qpad_vec);                       \
                sbt = vbslq_u8(cmpq, sft_vec, sbt);                             \
            }                                                                   \
                                                                                \
            /* Apply the freed-cell override: force the biased freed score      \
             * (fr_val + shift) where this column's read base equals the row's  \
             * active freed base (built once per row in active_frread above).   \
             * One compare + one blend; FREED_INACTIVE8 lanes never match any  \
             * s2 value (0-3/8/16 or the 0xFF pad), so they blend through       \
             * unchanged. */                                                    \
            if (HasFreed && !AddC) {                                            \
                sbt = vbslq_u8(vceqq_u8(s2, active_frread), freedval_vec, sbt); \
            }                                                                   \
                                                                                \
            /* Diagonal: USQADD applies the signed delta and clamps in one op,   \
             * dropping the de-bias vqsubq_u8 from the h00->m11->h11 chain. The   \
             * BND blend to zero still runs after (boundary cells -> 0 in both).  \
             * The biased form: add, blend, then de-bias. */                      \
            uint8x16_t m11;                                                       \
            if (USQADD) {                                                         \
                m11 = NEON_SQADD_U8(h00, sbt);                                    \
                if (APPLY_BND) m11 = vbslq_u8((BND), zero_vec, m11);             \
            } else {                                                             \
                m11 = vqaddq_u8(h00, sbt);                                       \
                if (APPLY_BND) m11 = vbslq_u8((BND), zero_vec, m11);             \
                m11 = vqsubq_u8(m11, sft_vec);                                   \
            }                                                                    \
                                                                                \
            /* hme = max(m11, e11); reused verbatim for `me` (gap-D) below,     \
             * where the original code recomputed the identical max(m11,e11) -- \
             * e11 is not modified between the two, so this is byte-identical   \
             * and drops one vmaxq per cell. */                                 \
            uint8x16_t hme = vmaxq_u8(m11, e11);                                \
            h11 = vmaxq_u8(hme, f11);                                           \
                                                                                \
            /* Row max only. The COLUMN at which it sits (the query end) is    \
             * recovered after the row, and only on the rows that actually     \
             * advance a lane's global max -- see the rescan below. */         \
            imax_vec = vmaxq_u8(imax_vec, h11);                                 \
                                                                                \
            /* Reassociate BOTH gap recurrences off h11 (Daily-scan algebra).   \
             * e uses max(m11,f11), f uses max(m11,e11) — each drops the term   \
             * dominated by its own extension arg (O>=0, saturating u8). me must\
             * read the OLD e11, so compute it before e11 is overwritten. */    \
            uint8x16_t mf = vmaxq_u8(m11, f11);                                 \
            uint8x16_t me = hme;  /* == vmaxq_u8(m11, e11), e11 unchanged */    \
            uint8x16_t gapE = vqsubq_u8(mf, oe_ins_vec);                        \
            e11 = vqsubq_u8(e11, e_ins_vec);                                    \
            e11 = vmaxq_u8(gapE, e11);                                          \
                                                                                \
            /* Gap extension for F (reassociated) */                            \
            uint8x16_t gapD = vqsubq_u8(me, oe_del_vec);                        \
            f21 = vqsubq_u8(f11, e_del_vec);                                    \
            f21 = vmaxq_u8(gapD, f21);                                          \
                                                                                \
            vst1q_u8(H1 + (j + 1) * SIMD_WIDTH8, h11);                          \
            vst1q_u8(F + (j + 1) * SIMD_WIDTH8, f21);                           \
            /* The running row max is checkpointed once per QE_BLK columns by  \
             * the KSWV_U8_BLOCKS driver (see above), so the post-row query-end \
             * recovery can find the block holding the max without rescanning  \
             * the whole row. */                                                \
        }

        /* FScan twin of KSWV_NEON_U8_CELL: G = max(m11, f11), H = max(G, e11),
         * one T = sat(G - oe) opening both gaps, row max over G --
         * byte-identical by the argument at KSWV_NEON_U8_CELL_PAIR_FS. */
#define KSWV_NEON_U8_CELL_FS(APPLY_BND, BND, NEED_DUMMY, ZERO)                  \
        {                                                                       \
            uint8x16_t s2 = vld1q_u8(seq2SoA + j * SIMD_WIDTH8);                \
            const uint8x16_t cb_ = vtstq_u8(s2, highbit_vec); /* dead unless BND names it */ \
            (void) cb_;                                                         \
            uint8x16_t f11 = vld1q_u8(F + (j + 1) * SIMD_WIDTH8);               \
            h00 = vld1q_u8(H0 + j * SIMD_WIDTH8);                               \
            uint8x16_t cmpq;                                                    \
            if (NEED_DUMMY && !USQADD) cmpq = vceqq_u8(s2, qpad_vec);           \
            (void) cmpq;                                                        \
            uint8x16_t m11;                                                     \
            KSWV_U8_FS_M11(m11, h00, s1, active_frread, APPLY_BND, BND, NEED_DUMMY, ZERO) \
            const uint8x16_t g = vmaxq_u8(m11, f11);                            \
            const uint8x16_t t = vqsubq_u8(g, oe_vec);                          \
            h11 = vmaxq_u8(g, e11);                                             \
            imax_vec = vmaxq_u8(imax_vec, g);                                   \
            e11 = vmaxq_u8(t, vqsubq_u8(e11, e_ins_vec));                       \
            vst1q_u8(H1 + (j + 1) * SIMD_WIDTH8, h11);                          \
            vst1q_u8(F + (j + 1) * SIMD_WIDTH8, vmaxq_u8(t, vqsubq_u8(f11, e_del_vec))); \
        }
        j = 0;
        if (FScan) {
            /* Query half of the mask only, from jsplit on; see the pair body. */
            KSWV_U8_BLOCKS(jzero, KSWV_U8_CKPT_ONE, KSWV_NEON_U8_CELL_FS(false, zero_vec, false, false))
            if (USQADD) { KSWV_U8_BLOCKS(jsplit, KSWV_U8_CKPT_ONE, KSWV_NEON_U8_CELL_FS(false, zero_vec, false, true)) }
            else { KSWV_U8_BLOCKS(jsplit, KSWV_U8_CKPT_ONE, KSWV_NEON_U8_CELL_FS(false, zero_vec, true, false)) }
            KSWV_U8_BLOCKS(ncol, KSWV_U8_CKPT_ONE, KSWV_NEON_U8_CELL_FS(true, cb_, true, false))
        } else {
            if (i < minLen1) {
                /* No lane has begun reference padding and no column below jsplit
                 * carries query padding: the mask is provably all-zero here. */
                KSWV_U8_BLOCKS(jdummy, KSWV_U8_CKPT_ONE, KSWV_NEON_U8_CELL(false, zero_vec, false))
                KSWV_U8_BLOCKS(jsplit, KSWV_U8_CKPT_ONE, KSWV_NEON_U8_CELL(false, zero_vec, true))
            } else {
                /* Reference half only; loop-invariant across j. */
                const uint8x16_t rowboundary = vtstq_u8(s1, highbit_vec);
                KSWV_U8_BLOCKS(jdummy, KSWV_U8_CKPT_ONE, KSWV_NEON_U8_CELL(true, rowboundary, false))
                KSWV_U8_BLOCKS(jsplit, KSWV_U8_CKPT_ONE, KSWV_NEON_U8_CELL(true, rowboundary, true))
            }
            KSWV_U8_BLOCKS(ncol, KSWV_U8_CKPT_ONE,
                KSWV_NEON_U8_CELL(true, vtstq_u8(vorrq_u8(s1, s2), highbit_vec), true))
        }
#undef KSWV_NEON_U8_CELL_FS
#undef KSWV_NEON_U8_CELL

        /* One-row epilogue: recover qe lazily from the stored H (EPI_INLINE_QE
         * = false). Byte-identical to the pre-refactor inline body. */
        KSWV_U8_EPILOGUE(i, imax_vec, false, zero_vec, blockMax, H1 + SIMD_WIDTH8)
        if (KSWV_U8_ALL_DONE())
        {
            limit = i;
            i += 1;
            break;
        }

        uint8_t *S = H1; H1 = H0; H0 = S;
        i += 1;
    }
#undef KSWV_NEON_U8_CELL_PAIR
#undef KSWV_NEON_U8_CELL_PAIR_FS
#undef KSWV_U8_FS_M11
#undef KSWV_U8_IDX
#undef KSWV_U8_BLOCKS2_FS
#if KSWV_U8_FS_SKEW
#undef KSWV_U8_SKEW
#undef KSWV_U8_SK_FIN
#undef KSWV_U8_SK_S2
#undef KSWV_U8_SK_S1
#undef KSWV_U8_SK_UNROLL2
#endif
#undef KSWV_U8_BLOCKS2
#undef KSWV_U8_CKPT_ONE
#undef KSWV_U8_CKPT_PAIR
#undef KSWV_U8_BLOCKS
#undef KSWV_U8_ALL_DONE
#undef KSWV_U8_EPILOGUE

    /* Store final row max. Guard on i > 0: when every pair in the batch
     * has len1 == 0, nrow == 0, the DP loop never runs, and `i - 1`
     * underflows into the allocation prefix. Upstream PR 289 / issue 38. */
    if (i > 0) {
        vst1q_u8(rowMax + (i - 1) * SIMD_WIDTH8, pimax_vec);
    }

    /* Extract results */
    uint8_t score[SIMD_WIDTH8] __attribute((aligned(128)));
    int16_t te1[SIMD_WIDTH8] __attribute((aligned(128)));
    uint8_t qe[SIMD_WIDTH8] __attribute((aligned(128)));

    vst1q_u8(score, gmax_vec);
    vst1q_s16(te1, te_vec_lo);       // pairs 0-7
    vst1q_s16(te1 + 8, te_vec_hi);   // pairs 8-15
    vst1q_u8(qe, qe_vec);
    int te[SIMD_WIDTH8];   /* the te lanes as rows, up to 65534 */
    for (int l = 0; l < SIMD_WIDTH8; l++) te[l] = kswv_te_row(te1[l]);

    int live = 0;
    for (int l = 0; l < SIMD_WIDTH8 && (po_ind + l) < numPairs; l++) {
        int ind = po_ind + l;
#if !MAINY
        ind = p[l].regid;
        if (phase) {
            if (aln[ind].score == score[l]) {
                aln[ind].tb = aln[ind].te - te[l];
                aln[ind].qb = aln[ind].qe - qe[l];
            }
        } else {
            aln[ind].score = score[l] + shift < 255 ? score[l] : 255;
            aln[ind].te = te[l];
            aln[ind].qe = qe[l];
            if (aln[ind].score != 255) {
                qe[l] = 1;
                live++;
            }
            else qe[l] = 0;
        }
#else
        aln[ind].score = score[l] + shift < 255 ? score[l] : 255;
        aln[ind].te = te[l];
        aln[ind].qe = qe[l];
        if (aln[ind].score != 255) {
            qe[l] = 1;
            live++;
        }
        else qe[l] = 0;
#endif
    }

#if !MAINY
    if (phase) return 1;
#endif

    if (live == 0) {   /* see kswv_score2_none */
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH8);
        return 1;
    }

    /* Score2 and te2 computation.
     *
     * Per-lane scalar emulation of ksw_u8's b[] build + score2 scan
     * (src/ksw.cpp:201). scalar ksw_u8 collapses consecutive rows >=
     * minsc into a single b[] entry anchored at the max-score row; a
     * plateau straddling the primary region [te - val, te + val] is
     * excluded entirely when its anchor lies inside. A dense SIMD scan
     * treats every row independently and pulls out-of-region rows of a
     * boundary-straddling plateau in as false suboptimals, inflating `sub`.
     * Emulate scalar exactly, per lane, on the precomputed
     * rowMax, visiting only the rows a per-lane bitmap marks as at or
     * above minsc (kswv_score2.h). */
    int qmax = this->g_qmax;
    if (qmax <= 0) {   /* see kswv_score2_none */
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH8);
        return 1;
    }
    int low[SIMD_WIDTH8]  __attribute__((aligned(64)));
    int high[SIMD_WIDTH8] __attribute__((aligned(64)));
    for (int j = 0; j < SIMD_WIDTH8; j++) {
        int val = (score[j] + qmax - 1) / qmax;
        low[j]  = te[j] - val;
        high[j] = te[j] + val;
    }

    /* rowMax entries produced: i == limit on normal completion, and
     * i == limit + 1 after early exit (limit = i++ stores old i). Using i
     * directly gives a single expression that covers both exit paths and
     * includes the terminating row stored at rowMax[limit]. */
    const int processed_rows = i;

    /* Rows at or above each lane's minsc, eight per byte, so each lane's scan
     * below visits only its candidate rows (see kswv_score2.h). */
    uint8_t *score2Bits = score2Bits8
        + (size_t)tid * SIMD_WIDTH8 * kswv_score2_bits_blocks(this->maxRefLen);
    if (minsc_msk_a) {   /* no lane runs the scan otherwise */
        if (rescue_score2_bits_enabled())
            kswv_score2_row_bits_u8<SIMD_WIDTH8>(rowMax, processed_rows, minsc, score2Bits);
        else
            kswv_score2_row_bits_all<SIMD_WIDTH8>(processed_rows, score2Bits);
    }

    for (int l = 0; l < SIMD_WIDTH8 && (po_ind + l) < numPairs; l++) {
        int ind = p[l].regid;
        /* Match scalar ksw_u8: when KSW_XSUBO is absent, minsc = 0x10000
         * so the b[] list never starts and score2/te2 stay at -1.
         * minsc_msk_a tracks lanes with KSW_XSUBO set; lanes not in the
         * mask have minsc[l] zero-initialized and must skip the scan. */
        if (!qe[l] || !(minsc_msk_a & (1u << l))) {
            aln[ind].score2 = -1;
            aln[ind].te2    = -1;
            continue;
        }

        const int len1_l = (int)p[l].len1;
        const int nrows  = processed_rows < len1_l ? processed_rows : len1_l;
        int score2, te2;
        kswv_score2_scan_bits_u8<SIMD_WIDTH8>(rowMax, score2Bits, nrows, l, (int)minsc[l],
                                              (int)low[l], (int)high[l], &score2, &te2);
        aln[ind].score2 = score2;
        aln[ind].te2    = te2;
    }

    return 1;
}

/* 16-bit NEON implementation */
void kswv::getScores16(SeqPair *pairArray,
                       uint8_t *seqBufRef,
                       uint8_t *seqBufQer,
                       kswr_t* aln,
                       int32_t numPairs,
                       uint16_t numThreads,
                       int phase)
{
    kswvBatchWrapper16(pairArray, seqBufRef, seqBufQer, aln,
                       numPairs, numThreads, phase);
}

void kswv::kswvBatchWrapper16(SeqPair *pairArray,
                              uint8_t *seqBufRef,
                              uint8_t *seqBufQer,
                              kswr_t* aln,
                              int32_t numPairs,
                              uint16_t numThreads,
                              int phase)
{
    int16_t *seq1SoA = NULL;
    seq1SoA = (int16_t *)_mm_malloc(this->maxRefLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 128);

    int16_t *seq2SoA = NULL;
    seq2SoA = (int16_t *)_mm_malloc(this->maxQerLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 128);

    xassert(seq1SoA != NULL, "out of memory: seq1SoA");
    xassert(seq2SoA != NULL, "out of memory: seq2SoA");

    int32_t ii;
    int32_t roundNumPairs = ((numPairs + SIMD_WIDTH16 - 1) / SIMD_WIDTH16) * SIMD_WIDTH16;

    for (ii = numPairs; ii < roundNumPairs; ii++)
    {
        pairArray[ii].regid = ii;
        pairArray[ii].id = ii;
        pairArray[ii].len1 = 0;
        pairArray[ii].len2 = 0;
        // The kernel's per-lane loop reads idr/idq/h0 for every lane up to
        // SIMD_WIDTH, so it reads these padded lanes too; zero them (as id/len1/
        // len2 above) to keep those reads well-defined. Padded lanes join the SIMD
        // batch (and its cross-lane reductions), but the caller reads results back
        // only for real lanes and whole-aligner output is byte-identical (validated).
        pairArray[ii].idr = 0;
        pairArray[ii].idq = 0;
        pairArray[ii].h0 = 0;
    }

    {
        int32_t i;
        uint16_t tid = 0;
        int16_t *mySeq1SoA = seq1SoA + tid * this->maxRefLen * SIMD_WIDTH16;
        int16_t *mySeq2SoA = seq2SoA + tid * this->maxQerLen * SIMD_WIDTH16;
        int nstart = 0, nend = numPairs;

        for (i = nstart; i < nend; i += SIMD_WIDTH16)
        {
            /* Gather the group's lane geometry once, then build both int16 SoA
             * buffers with the tiled transpose (neon_soa_pack8_u16). Reference:
             * bases (N: 4 -> AMBR16) then 0xFFFF from len1 through row maxLen1
             * inclusive. Query: bases (N: 4 -> AMBQ16), DUMMY3 on [len2,
             * quantum), 0xFFFF from the quantum through column maxLen2
             * inclusive -- the fill contract at the top of this file. */
            const uint8_t *seq1p[SIMD_WIDTH16], *seq2p[SIMD_WIDTH16];
            int len1a[SIMD_WIDTH16], len2a[SIMD_WIDTH16], quant[SIMD_WIDTH16];
            int maxLen1 = 0;
            int maxLen2 = 0;
            for (int j = 0; j < SIMD_WIDTH16; j++)
            {
                const SeqPair &sp = pairArray[i + j];
#if MAINY
                seq1p[j] = seqBufRef + (int64_t)sp.id * this->maxRefLen;
                seq2p[j] = seqBufQer + (int64_t)sp.id * this->maxQerLen;
#else
                seq1p[j] = seqBufRef + sp.idr;
                seq2p[j] = seqBufQer + sp.idq;
#endif
                xassert(sp.len1 < this->maxRefLen, "kswv: reference length exceeds SoA capacity");
                xassert(sp.len2 < this->maxQerLen, "kswv: query length exceeds SoA capacity");
                len1a[j] = sp.len1;
                len2a[j] = sp.len2;
                quant[j] = query_quantum16(sp.len2);
                xassert(quant[j] < this->maxQerLen, "kswv: padded query quantum exceeds SoA capacity");
                if (maxLen1 < sp.len1) maxLen1 = sp.len1;
                if (maxLen2 < quant[j]) maxLen2 = quant[j];
            }
            xassert(maxLen1 <= KSWV_MAX_LEN1, "kswv: reference window exceeds the kernel's row limit");
            xassert(maxLen2 <= INT16_MAX, "kswv: padded query exceeds the kernel's column limit");
            neon_soa_pack8_u16(mySeq1SoA, seq1p, len1a, len1a, maxLen1 + 1,
                               0xFFFF, 0xFFFF, AMBR16);
            neon_soa_pack8_u16(mySeq2SoA, seq2p, len2a, quant, maxLen2 + 1,
                               DUMMY3, 0xFFFF, AMBQ16);

            kswv_neon_16(mySeq1SoA, mySeq2SoA,
                         maxLen1, maxLen2,
                         pairArray + i,
                         aln, i,
                         tid,
                         numPairs,
                         phase);
        }
    }

    _mm_free(seq1SoA);
    _mm_free(seq2SoA);
    return;
}

/* Thin dispatcher: see kswv_neon_u8. The 16-bit sweep honours the same
 * BWA3_RESCUE_ROWPAIR / BWA3_RESCUE_LAZYQE toggles as the u8 kernel (there is
 * no biased/USQADD split here: int16 has no bias). */
int kswv::kswv_neon_16(int16_t seq1SoA[],
                       int16_t seq2SoA[],
                       int32_t nrow,
                       int16_t ncol,
                       SeqPair *p,
                       kswr_t *aln,
                       int po_ind,
                       uint16_t tid,
                       int32_t numPairs,
                       int phase)
{
    const bool pair = rescue_rowpair_enabled();
    const bool lazy = pair && rescue_lazyqe_enabled();
    /* One open-plus-extend constant for both gaps; see fscan_scoring_ok. */
    const bool fscan = rescue_fscan_enabled() &&
        fscan_scoring_ok(this->o_del, this->e_del, this->o_ins, this->e_ins, INT16_MAX);
#define KSWV_16_DISPATCH(HF, CG, RP, LQ, FS)                                    \
    kswv_neon_16_impl<HF, CG, RP, LQ, FS>(seq1SoA, seq2SoA, nrow, ncol, p, aln, \
                                          po_ind, tid, numPairs, phase)
#define KSWV_16_DISPATCH_PAIR(HF, CG, FS)                                       \
    (pair ? (lazy ? KSWV_16_DISPATCH(HF, CG, true, true, FS)                    \
                  : KSWV_16_DISPATCH(HF, CG, true, false, FS))                  \
          : KSWV_16_DISPATCH(HF, CG, false, false, FS))
#define KSWV_16_DISPATCH_FS(HF, CG)                                             \
    (fscan ? KSWV_16_DISPATCH_PAIR(HF, CG, true) : KSWV_16_DISPATCH_PAIR(HF, CG, false))
    /* Cpg (--meth-context cpg) is a HasFreed arm only. */
    if (has_freed && cpg) return KSWV_16_DISPATCH_FS(true, true);
    return has_freed ? KSWV_16_DISPATCH_FS(true, false) : KSWV_16_DISPATCH_FS(false, false);
#undef KSWV_16_DISPATCH_FS
#undef KSWV_16_DISPATCH_PAIR
#undef KSWV_16_DISPATCH
}

template<bool HasFreed, bool Cpg, bool RowPair, bool LazyQE, bool FScan>
int kswv::kswv_neon_16_impl(int16_t seq1SoA[],
                            int16_t seq2SoA[],
                            int32_t nrow,
                            int16_t ncol,
                            SeqPair *p,
                            kswr_t *aln,
                            int po_ind,
                            uint16_t tid,
                            int32_t numPairs,
                            int phase)
{
    /* NEON 16-bit mate-rescue kernel.
     *
     * Structural port of kswv_neon_u8: real rowMax writes each row,
     * per-lane freeze once a lane hits its KSW_XSTOP target (gated by
     * has_endsc_vec so lanes without a target aren't frozen prematurely),
     * a per-row all-target-lanes-frozen test for the batched early exit, and
     * a scalar b[]-emulation score2 scan over rowMax matching
     * scalar ksw_i16 exactly. It also carries the u8 kernel's sweep
     * structure: the boundary (padding) test is hoisted per row and elided
     * outright below minLen1 / jsplit, the query-end column is recovered
     * lazily after the row from the stored H (per-QE_BLK checkpoints, see
     * KSWV_U8_EPILOGUE), and two target rows are processed per column sweep
     * when RowPair is set (LazyQE selects lazy vs inline argmax there, as in
     * the u8 kernel). The one-row body is always lazy.
     *
     * The pre-rewrite kernel never wrote rowMax, never computed score2
     * (hardcoded to -1), and global-broke the DP as soon as any lane's
     * gmax >= endsc_vec (trivially true for mate-rescue pairs whose
     * endsc_vec defaults to 0 since KSW_XSTOP is unset) — which made
     * `score`/`te`/`qe` almost garbage too. Replaced with proper SIMD
     * semantics matching the 8-bit NEON kernel.
     *
     * 16-bit specifics vs 8-bit:
     *   - 8 lanes (SIMD_WIDTH16), single te_vec (no _lo/_hi split)
     *   - int16 arithmetic; no shift offset, clamp intermediate H to 0
     *     via vmaxq_s16 (scalar ksw_i16 does the same)
     *   - No u8 overflow check; int16 has plenty of headroom for SW scores
     *   - the query-tail pad (DUMMY3) is already folded into the 32-entry
     *     score table, so there is no jdummy split
     */
    int16_t minsc[SIMD_WIDTH16] __attribute((aligned(128))) = {0};
    int16_t endsc[SIMD_WIDTH16] __attribute((aligned(128))) = {0};

    int16x8_t zero_vec = vdupq_n_s16(0);
    int16x8_t one_vec  = vdupq_n_s16(1);
    const uint16x8_t zero_u16 = vdupq_n_u16(0);
    (void) one_vec; (void) zero_u16;

    /* Scoring table: 32-byte int8 table indexed by (s1 ^ s2) in [0..31].
     *
     * IMPORTANT: The table must be byte-wide (not int16-wide) AND must
     * cover all 32 possible xor values. The pre-rewrite kernel used an
     * 8-entry int16 table (16 bytes) and did `vqtbl1q_s8(perm, xor_val)`
     * + reinterpret to int16 — treating each int16 xor value's low+high
     * bytes as two byte indices, producing sbt[i] = (w_match << 8) |
     * perm[xor_low], inflating match scores by 256. That bug was latent
     * while a 1M-read smoke slice never exercised the 16-bit path
     * (l_ms*opt->a < 250 routes to 8-bit), but `-A 2` makes l_ms*2 = 300
     * >= 250 and surfaces it.
     *
     * The 16-bit kernel's SoA uses wider ambig / tail-padding constants
     * than 8-bit (AMBR16=15, AMBQ16=16, DUMMY3=26 vs AMBR=4, AMBQ=8),
     * so xor values can reach 31. A 32-byte table built via
     * vqtbl2_s8 handles all of them:
     *   [0]     -> w_match       (base == base; also AMBR^AMBR, AMBQ^AMBQ,
     *                             but those pairings don't occur)
     *   [1..3]  -> w_mismatch    (base != base)
     *   [21,24..27] -> 0         (anything ^ DUMMY3 = query tail padding,
     *                             must contribute 0 like scalar would)
     *   other   -> w_ambig       (any xor involving AMBR16 or AMBQ16)
     * Boundary (high bit of s1|s2) is handled separately by zeroing m11. */
    int8_t temp8[32] __attribute((aligned(16)));
    for (int i = 0; i < 32; i++) temp8[i] = this->w_ambig;
    temp8[0] = this->w_match;
    temp8[1] = temp8[2] = temp8[3] = this->w_mismatch;
    /* Query-tail DUMMY3 (=26): s1 ∈ {0..3, 15} xor 26 = {21, 24..27}.
     * Those indices must contribute 0 to match scalar's tail semantics. */
    temp8[21] = 0;
    temp8[24] = temp8[25] = temp8[26] = temp8[27] = 0;
    int8x16x2_t perm_vec;
    perm_vec.val[0] = vld1q_s8(temp8);
    perm_vec.val[1] = vld1q_s8(temp8 + 16);

    /* Per-lane minsc / endsc + msk bitmasks. Same convention as the 8-bit
     * kernel: minsc_msk_a bit set iff lane has a real KSW_XSUBO target that
     * fits in s16; same for endsc_msk_a / KSW_XSTOP. */
    uint8_t minsc_msk_a = 0x00, endsc_msk_a = 0x00;
    for (int i = 0; i < SIMD_WIDTH16; i++) {
        int xtra = p[i].h0;
        int val = (xtra & KSW_XSUBO) ? xtra & 0xffff : 0x10000;
        if (val <= SHRT_MAX) { minsc[i] = (int16_t)val; minsc_msk_a |= (0x1 << i); }
        val = (xtra & KSW_XSTOP) ? xtra & 0xffff : 0x10000;
        if (val <= SHRT_MAX) { endsc[i] = (int16_t)val; endsc_msk_a |= (0x1 << i); }
    }

    int16x8_t endsc_vec = vld1q_s16(endsc);

    int16x8_t e_del_vec  = vdupq_n_s16(this->e_del);
    int16x8_t oe_del_vec = vdupq_n_s16(this->o_del + this->e_del);
    int16x8_t e_ins_vec  = vdupq_n_s16(this->e_ins);
    int16x8_t oe_ins_vec = vdupq_n_s16(this->o_ins + this->e_ins);
    /* FScan's one open-plus-extend constant; the dispatcher routes here only
     * when the two sums are equal (see fscan_scoring_ok). */
    const int16x8_t oe_vec = oe_ins_vec;
    (void) oe_vec;

    int16x8_t gmax_vec = zero_vec;
    int16x8_t te_vec   = vdupq_n_s16(-1);
    int16x8_t qe_vec   = zero_vec;

    /* Per-lane freeze once a pair hits its KSW_XSTOP target. Gated by
     * has_endsc_vec so lanes with endsc[i] == 0 (no XSTOP) never freeze. */
    int16x8_t frozen_vec = zero_vec;
    int16_t _has_endsc_arr[SIMD_WIDTH16] __attribute((aligned(128)));
    for (int i = 0; i < SIMD_WIDTH16; i++)
        _has_endsc_arr[i] = (endsc_msk_a & (1 << i)) ? (int16_t)0xFFFF : (int16_t)0x0000;
    int16x8_t has_endsc_vec = vld1q_s16(_has_endsc_arr);
    /* Lanes with NO KSW_XSTOP target count as already frozen for the batched
     * early-exit test, so "all target lanes frozen" is one vminvq_u16 over
     * frozen | ~has_endsc (see KSWV_16_ALL_FROZEN). */
    const uint16x8_t no_endsc_u16 = vmvnq_u16(vreinterpretq_u16_s16(has_endsc_vec));

    tid = 0;
    int16_t *H0     = H16_0    + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *H1     = H16_1    + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *F      = F16      + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *rowMax = rowMax16 + tid * SIMD_WIDTH16 * this->maxRefLen;

    /* Query-end recovery scratch (see kswv.h): the column-index broadcast
     * table and two rows' worth of per-QE_BLK running-max checkpoints
     * (blockMax for the one-row body and row i of a pair, blockMax1 for row
     * i+1). Sized from maxQerLen in the constructor because the 16-bit tier
     * has no 256-column admission bound. */
    const int16_t *colIdx = this->colIdx16;
    const bool qe_revscan = rescue_qe_revscan_enabled();   /* the lazy rescan's order */
    int16_t *blockMax  = this->qeBlk16;
    int16_t *blockMax1 = this->qeBlk16 + this->qeBlk16Stride;
    (void) blockMax1;

    /* Per-strip warm-up prefetches. F and H1 are loop-resident (read+written
     * every row, fit in L1) and seq2SoA is swept every row, so they want a keep
     * hint (locality 1-2), not NTA. seq1SoA is read once per row — streaming, so
     * locality 0. Args: (addr, rw=0 read, locality 0 lowest .. 3 highest). */
    __builtin_prefetch(F + SIMD_WIDTH16, 0, 1);
    __builtin_prefetch(seq2SoA, 0, 2);
    __builtin_prefetch(seq1SoA, 0, 0);
    __builtin_prefetch(H1 + SIMD_WIDTH16, 0, 1);

    for (int i = 0; i <= ncol; i++) {
        vst1q_s16(H0   + i * SIMD_WIDTH16, zero_vec);
        vst1q_s16(F    + i * SIMD_WIDTH16, zero_vec);
    }
    vst1q_s16(H0, zero_vec);
    vst1q_s16(H1, zero_vec);

    /* Boundary-mask fast-path bounds, as in the u8 kernel: jsplit is the
     * first column any lane pads with the 0xFFFF query sentinel
     * (min(query_quantum16(len2))), minLen1 the shortest reference window.
     * Below both no cell can be padding and the mask is skipped; on rows
     * >= minLen1 but columns < jsplit only the reference half applies and
     * is loop-invariant across the row; from jsplit on the full per-cell
     * form runs. Only the 0xFFFF sentinel is negative as int16 (AMBR16 = 15,
     * AMBQ16 = 16 and DUMMY3 = 26 all have bit 15 clear), so the boundary
     * test is a single signed compare against zero. */
    int minLen1 = p[0].len1;
    for (int l = 0; l < SIMD_WIDTH16; l++)
        if (p[l].len1 < minLen1) minLen1 = p[l].len1;
    const int jsplit = compute_jsplit(p, SIMD_WIDTH16, ncol, true);

    int16x8_t pimax_vec = zero_vec;

    /* Boundary mask of an int16 code vector (0xFFFF pad -> lane all-ones),
     * and its application to the diagonal term. */
#define KSWV16_BND(x)             vcltzq_s16(x)
#define KSWV16_ZERO_BND(m11, BND) vreinterpretq_s16_u16(vbicq_u16(vreinterpretq_u16_s16(m11), (BND)))

    /* Substitution score for (row base vector, query column vector): 8-lane
     * int16 table lookup -- narrow the xor (values in [0..31]) to 8 u8
     * indices, gather from the 32-byte int8 table via vqtbl2, sign-extend
     * back to int16 -- plus the rank-1 freed-cell override when HasFreed
     * (one compare against the row's active_frread + one blend;
     * FREED_INACTIVE16 lanes never match a real s2). */
#define KSWV16_SBT(s1v, s2v, out, active_fr)                                    \
    {                                                                           \
        uint8x8_t idx8_ = vmovn_u16(vreinterpretq_u16_s16(veorq_s16((s1v), (s2v)))); \
        out = vmovl_s8(vqtbl2_s8(perm_vec, idx8_));                             \
        if (HasFreed)                                                           \
            out = vbslq_s16(vceqq_s16((s2v), (active_fr)), freedval_vec16, out); \
    }

    /* Per-row epilogue, shared by the one-row and two-row sweeps -- the
     * int16 twin of KSWV_U8_EPILOGUE. Threads the cross-row state (lagged
     * rowMax store via pimax_vec, gmax/te/qe with the per-lane freeze mask,
     * frozen_vec for the batched early exit) and MUST run once per row in
     * ascending row order. EPI_INLINE_QE selects the query-end source: the
     * lazy rescan of EPI_HBASE (column j2 at index j2) restricted to the
     * QE_BLK block(s) EPI_BLOCKMAX says can hold the row max, or a column
     * value carried per cell (EPI_COL). Both give min{ j : H[j] == imax }. */
#define KSWV_16_EPILOGUE(EPI_ROW, EPI_IMAX, EPI_INLINE_QE, EPI_COL, EPI_BLOCKMAX, EPI_HBASE) \
    {                                                                           \
        const int __row = (EPI_ROW);                                            \
        const int16x8_t __imax = (EPI_IMAX);                                    \
        int16_t *const __bmax = (EPI_BLOCKMAX);                                 \
        const int16_t *const __hbase = (EPI_HBASE);                             \
        const int16x8_t i_vec = vdupq_n_s16((int16_t)__row);                    \
        if (!(EPI_INLINE_QE))                                                   \
            vst1q_s16(__bmax + ((ncol - 1) / QE_BLK) * SIMD_WIDTH16, __imax);   \
        /* Block I: write prior-row's pimax to rowMax. No intermediate       \
         * masking -- frozen lanes' imax after the freeze row is still        \
         * produced by the DP but the score2 scan filters by per-lane        \
         * primary region / minsc / qe, which matches scalar. */             \
        if (__row > 0)                                                          \
            vst1q_s16(rowMax + (__row - 1) * SIMD_WIDTH16, pimax_vec);          \
        pimax_vec = __imax;                                                     \
        /* Block II: gmax / te / qe update with per-lane freeze mask. */       \
        uint16x8_t cmp0 = vcgtq_s16(__imax, gmax_vec);                          \
        uint16x8_t frozen_u16 = vreinterpretq_u16_s16(frozen_vec);              \
        uint16x8_t cmp0_active = vbicq_u16(cmp0, frozen_u16);                   \
        int16x8_t new_gmax = vmaxq_s16(gmax_vec, __imax);                       \
        gmax_vec = vbslq_s16(frozen_u16, gmax_vec, new_gmax);                   \
        te_vec = vbslq_s16(cmp0_active, i_vec, te_vec);                         \
        if (!(EPI_INLINE_QE)) {                                                 \
            if (vmaxvq_u16(cmp0_active) && qe_revscan) {                        \
                /* Backward block rescan; see rescue_qe_revscan_enabled. */     \
                int16x8_t iqe_vec = vdupq_n_s16(-1);                            \
                uint16x8_t pending = cmp0_active;                               \
                const int nblocks = (ncol + QE_BLK - 1) / QE_BLK;               \
                for (int b = 0; b < nblocks; b++) {                             \
                    uint16x8_t reached = vceqq_s16(vld1q_s16(__bmax + b * SIMD_WIDTH16), __imax); \
                    uint16x8_t newly = vandq_u16(reached, pending);             \
                    pending = vbicq_u16(pending, reached);                      \
                    if (vmaxvq_u16(newly)) {                                    \
                        const int j0 = b * QE_BLK;                              \
                        const int j1 = (j0 + QE_BLK < ncol) ? (j0 + QE_BLK) : ncol; \
                        int16x8_t bqe = iqe_vec;                                \
                        for (int j2 = j1 - 1; j2 >= j0; j2--)                   \
                            bqe = vbslq_s16(vceqq_s16(vld1q_s16(__hbase + j2 * SIMD_WIDTH16), __imax), \
                                            vld1q_s16(colIdx + j2 * SIMD_WIDTH16), bqe); \
                        iqe_vec = vbslq_s16(newly, bqe, iqe_vec);               \
                    }                                                           \
                    if (!vmaxvq_u16(pending)) break;                            \
                }                                                               \
                qe_vec = vbslq_s16(cmp0_active, iqe_vec, qe_vec);               \
            } else if (vmaxvq_u16(cmp0_active)) {                               \
                int16x8_t iqe_vec = vdupq_n_s16(-1);                            \
                uint16x8_t foundBlk = vdupq_n_u16(0);                           \
                const int nblocks = (ncol + QE_BLK - 1) / QE_BLK;               \
                for (int b = 0; b < nblocks; b++) {                             \
                    uint16x8_t reached = vceqq_s16(vld1q_s16(__bmax + b * SIMD_WIDTH16), __imax); \
                    uint16x8_t newly = vandq_u16(vbicq_u16(reached, foundBlk), cmp0_active); \
                    foundBlk = vorrq_u16(foundBlk, reached);                    \
                    if (vmaxvq_u16(newly)) {                                    \
                        const int j0 = b * QE_BLK;                              \
                        const int j1 = (j0 + QE_BLK < ncol) ? (j0 + QE_BLK) : ncol; \
                        uint16x8_t got = vdupq_n_u16(0);                        \
                        for (int j2 = j0; j2 < j1; j2++) {                      \
                            uint16x8_t eq = vandq_u16(                          \
                                vceqq_s16(vld1q_s16(__hbase + j2 * SIMD_WIDTH16), __imax), newly); \
                            uint16x8_t first = vbicq_u16(eq, got);              \
                            iqe_vec = vbslq_s16(first, vld1q_s16(colIdx + j2 * SIMD_WIDTH16), iqe_vec); \
                            got = vorrq_u16(got, eq);                           \
                        }                                                       \
                    }                                                           \
                    if (!vmaxvq_u16(vbicq_u16(cmp0_active, foundBlk))) break;   \
                }                                                               \
                qe_vec = vbslq_s16(cmp0_active, iqe_vec, qe_vec);               \
            }                                                                   \
        } else {                                                                \
            qe_vec = vbslq_s16(cmp0_active, (EPI_COL), qe_vec);                 \
        }                                                                       \
        /* Freeze newly endsc-qualifying lanes (has_endsc gate prevents     \
         * trivial freeze for lanes without a KSW_XSTOP target). */           \
        uint16x8_t cmp_end  = vcgeq_s16(gmax_vec, endsc_vec);                   \
        uint16x8_t just_hit = vandq_u16(cmp_end, vreinterpretq_u16_s16(has_endsc_vec)); \
        frozen_vec = vorrq_s16(frozen_vec, vreinterpretq_s16_u16(just_hit));    \
    }
    /* Early exit only when every lane that *could* freeze has frozen -- i.e.
     * all KSW_XSTOP-carrying lanes are done. Lanes without a target are
     * OR-ed in as frozen (no_endsc_u16) so they never hold the batch back,
     * and the endsc_msk_a != 0 guard keeps a batch with no targets at all
     * running to completion -- matching scalar ksw_i16 (no batched global
     * exit). One vminvq_u16 in place of the former per-row movemask. */
#define KSWV_16_ALL_FROZEN()                                                    \
    (endsc_msk_a != 0 &&                                                        \
     vminvq_u16(vorrq_u16(vreinterpretq_u16_s16(frozen_vec), no_endsc_u16)) == 0xFFFF)

    /* One DP cell of the one-row sweep. APPLY_BND / BND as in the u8 kernel. */
#define KSWV_NEON_16_CELL(APPLY_BND, BND)                                       \
    {                                                                           \
        int16x8_t h00 = vld1q_s16(H0 + j * SIMD_WIDTH16);                       \
        int16x8_t s2  = vld1q_s16(seq2SoA + j * SIMD_WIDTH16);                  \
        int16x8_t f11 = vld1q_s16(F + (j + 1) * SIMD_WIDTH16);                  \
        int16x8_t sbt;                                                          \
        KSWV16_SBT(s1, s2, sbt, active_frread16);                               \
        int16x8_t m11 = vaddq_s16(h00, sbt);                                    \
        if (APPLY_BND) m11 = KSWV16_ZERO_BND(m11, (BND));                       \
        /* h11 = max(m11, e11, f11, 0); me/mf reuse the clamped partial        \
         * maxima for the reassociated gap recurrences (me reads OLD e11). */  \
        int16x8_t me  = vmaxq_s16(vmaxq_s16(m11, e11), zero_vec);               \
        int16x8_t h11 = vmaxq_s16(me, f11);                                     \
        imax_vec = vmaxq_s16(imax_vec, h11);                                    \
        int16x8_t mf  = vmaxq_s16(vmaxq_s16(m11, f11), zero_vec);               \
        e11 = vmaxq_s16(vsubq_s16(mf, oe_ins_vec), vsubq_s16(e11, e_ins_vec));  \
        int16x8_t f21 = vmaxq_s16(vsubq_s16(me, oe_del_vec),                    \
                                  vsubq_s16(f11, e_del_vec));                   \
        vst1q_s16(H1 + (j + 1) * SIMD_WIDTH16, h11);                            \
        vst1q_s16(F  + (j + 1) * SIMD_WIDTH16, f21);                            \
    }

    /* ---- FScan: the int16 twin of the u8 G-based cell -----------------------
     * With G = max(m11, f11, 0) and T = G - oe (the dispatcher's one open cost):
     *      H  = max(G, e11)
     *      e' = max(T, e11 - e_ins)
     *      f' = max(T, f11 - e_del)
     *      row max (and inline argmax) over G
     * The original computes the same H as max(me, f11) with me = max(m11, e11,
     * 0), opens E from mf = max(m11, f11, 0) = G -- so e' is unchanged -- and F
     * from me. Opening F from G instead drops the E -> F transition, and the
     * row max moves from H to G; both are byte-identical by points 1 and 2 at
     * KSWV_NEON_U8_CELL_PAIR_FS, which need no saturation: the twin path's two
     * gaps cost oe + (a-1)e_ins + oe + (b-1)e_del in either order, and e11 <=
     * the prefix max of G by induction from e11 = 0 <= G_0 (G >= 0). Twelve
     * ops of gap bookkeeping become nine, and row i+1 no longer waits on row
     * i's e11.
     *
     * Pad rows drop their mask exactly as in the u8 kernel (see the note above
     * kswv_neon_u8): the reference pad is 0xFFFF, and for every other s2 the
     * wrapper writes (0-3, AMBQ16, DUMMY3) the narrowed xor index is >= 0xE5,
     * past the 32-entry table, so vqtbl2 returns 0 and m11 = h00. The 0xFFFF x
     * 0xFFFF corner (index 0) is a pad column, still masked. This kernel's
     * lagged rowMax store is a plain store, so the consumers are only the
     * strict gmax/te/qe update and the gmax-only freeze. */
#define KSWV_NEON_16_CELL_FS(APPLY_BND)                                         \
    {                                                                           \
        int16x8_t h00 = vld1q_s16(H0 + j * SIMD_WIDTH16);                       \
        int16x8_t s2  = vld1q_s16(seq2SoA + j * SIMD_WIDTH16);                  \
        int16x8_t f11 = vld1q_s16(F + (j + 1) * SIMD_WIDTH16);                  \
        int16x8_t sbt;                                                          \
        KSWV16_SBT(s1, s2, sbt, active_frread16);                               \
        int16x8_t m11 = vaddq_s16(h00, sbt);                                    \
        if (APPLY_BND) m11 = KSWV16_ZERO_BND(m11, KSWV16_BND(s2));              \
        const int16x8_t g = vmaxq_s16(vmaxq_s16(m11, f11), zero_vec);           \
        const int16x8_t t = vsubq_s16(g, oe_vec);                               \
        const int16x8_t h11 = vmaxq_s16(g, e11);                                \
        imax_vec = vmaxq_s16(imax_vec, g);                                      \
        e11 = vmaxq_s16(t, vsubq_s16(e11, e_ins_vec));                          \
        vst1q_s16(H1 + (j + 1) * SIMD_WIDTH16, h11);                            \
        vst1q_s16(F  + (j + 1) * SIMD_WIDTH16, vmaxq_s16(t, vsubq_s16(f11, e_del_vec))); \
    }

    /* Column-range driver and checkpoint stores: the int16 twins of
     * KSWV_U8_BLOCKS / KSWV_U8_CKPT_* (see the u8 kernel). jsplit and ncol are
     * multiples of 8 here, so a range may end mid-block; the block stays open
     * for the next range and the epilogue closes the last partial one. */
#define KSWV_16_BLOCKS(hi, CKPT, BODY)                                          \
        for (; j < (hi); ) {                                                    \
            const int jnb_ = ((j / QE_BLK) + 1) * QE_BLK;                       \
            const int jend_ = jnb_ < (hi) ? jnb_ : (hi);                        \
            for (; j < jend_; j++) BODY                                         \
            if ((j % QE_BLK) == 0) { CKPT }                                     \
        }
    /* The two-row drivers (original and FScan cell): the rolled block loop. */
#define KSWV_16_BLOCKS2(hi, CKPT, APPLY_BND, BND0, BND1)                        \
        KSWV_16_BLOCKS(hi, CKPT, KSWV_NEON_16_CELL_PAIR(APPLY_BND, BND0, BND1))
#define KSWV_16_BLOCKS2_FS(hi, CKPT, APPLY_BND)                                 \
        KSWV_16_BLOCKS(hi, CKPT, KSWV_NEON_16_CELL_PAIR_FS(APPLY_BND))
#define KSWV_16_CKPT_PAIR                                                       \
        if (LazyQE) {                                                           \
            vst1q_s16(blockMax  + (j / QE_BLK - 1) * SIMD_WIDTH16, imax0);      \
            vst1q_s16(blockMax1 + (j / QE_BLK - 1) * SIMD_WIDTH16, imax1);      \
        }
#define KSWV_16_CKPT_ONE                                                        \
        vst1q_s16(blockMax + (j / QE_BLK - 1) * SIMD_WIDTH16, imax_vec);

    /* Two-target-row cell: rows i and i+1 at column j in one body; the int16
     * twin of KSWV_NEON_U8_CELL_PAIR. Row i's diagonal is H0[j]; row i+1's is
     * row i's previous-column H (carried in d1) and its vertical carry is
     * row i's f21_0 (register). LazyQE writes row i's H back into the dead
     * diagonal slot H0[j] for the post-row rescan and checkpoints both rows'
     * running maxima; otherwise the argmax column is tracked inline (l_vec). */
#define KSWV_NEON_16_CELL_PAIR(APPLY_BND, BND0, BND1)                          \
    {                                                                           \
        int16x8_t s2  = vld1q_s16(seq2SoA + j * SIMD_WIDTH16);                  \
        int16x8_t f11 = vld1q_s16(F + (j + 1) * SIMD_WIDTH16);                  \
        int16x8_t h00 = vld1q_s16(H0 + j * SIMD_WIDTH16);                       \
        /* ---- Row i (diagonal H0[j]) ---- */                                  \
        int16x8_t sbt0;                                                         \
        KSWV16_SBT(s1_0, s2, sbt0, active_frread_0);                            \
        int16x8_t m11_0 = vaddq_s16(h00, sbt0);                                 \
        if (APPLY_BND) m11_0 = KSWV16_ZERO_BND(m11_0, (BND0));                  \
        int16x8_t me0  = vmaxq_s16(vmaxq_s16(m11_0, e11_0), zero_vec);          \
        int16x8_t h11_0 = vmaxq_s16(me0, f11);                                  \
        if (LazyQE) vst1q_s16(H0 + j * SIMD_WIDTH16, h11_0);                    \
        else col0 = vbslq_s16(vcgtq_s16(h11_0, imax0), l_vec, col0);            \
        imax0 = vmaxq_s16(imax0, h11_0);                                        \
        int16x8_t mf0  = vmaxq_s16(vmaxq_s16(m11_0, f11), zero_vec);            \
        e11_0 = vmaxq_s16(vsubq_s16(mf0, oe_ins_vec), vsubq_s16(e11_0, e_ins_vec)); \
        int16x8_t f21_0 = vmaxq_s16(vsubq_s16(me0, oe_del_vec),                 \
                                    vsubq_s16(f11, e_del_vec));                 \
        /* ---- Row i+1 (diagonal d1 = row i's prev-col H; vcarry f21_0) -- */  \
        int16x8_t sbt1;                                                         \
        KSWV16_SBT(s1_1, s2, sbt1, active_frread_1);                            \
        int16x8_t m11_1 = vaddq_s16(d1, sbt1);                                  \
        if (APPLY_BND) m11_1 = KSWV16_ZERO_BND(m11_1, (BND1));                  \
        int16x8_t me1  = vmaxq_s16(vmaxq_s16(m11_1, e11_1), zero_vec);          \
        int16x8_t h11_1 = vmaxq_s16(me1, f21_0);                                \
        if (!LazyQE) col1 = vbslq_s16(vcgtq_s16(h11_1, imax1), l_vec, col1);    \
        imax1 = vmaxq_s16(imax1, h11_1);                                        \
        int16x8_t mf1  = vmaxq_s16(vmaxq_s16(m11_1, f21_0), zero_vec);          \
        e11_1 = vmaxq_s16(vsubq_s16(mf1, oe_ins_vec), vsubq_s16(e11_1, e_ins_vec)); \
        int16x8_t f21_1 = vmaxq_s16(vsubq_s16(me1, oe_del_vec),                 \
                                    vsubq_s16(f21_0, e_del_vec));               \
        vst1q_s16(H1 + (j + 1) * SIMD_WIDTH16, h11_1);                          \
        vst1q_s16(F  + (j + 1) * SIMD_WIDTH16, f21_1);                          \
        d1 = h11_0;                                                             \
        if (!LazyQE) l_vec = vaddq_s16(l_vec, one_vec);                         \
    }

    /* FScan twin of KSWV_NEON_16_CELL_PAIR (see KSWV_NEON_16_CELL_FS). Only
     * the query half of the boundary mask survives, built once per column for
     * both rows when APPLY_BND. */
#define KSWV_NEON_16_CELL_PAIR_FS(APPLY_BND)                                   \
    {                                                                           \
        int16x8_t s2  = vld1q_s16(seq2SoA + j * SIMD_WIDTH16);                  \
        int16x8_t f11 = vld1q_s16(F + (j + 1) * SIMD_WIDTH16);                  \
        int16x8_t h00 = vld1q_s16(H0 + j * SIMD_WIDTH16);                       \
        uint16x8_t cb_ = zero_u16;                                              \
        if (APPLY_BND) cb_ = KSWV16_BND(s2);                                    \
        (void) cb_;                                                             \
        /* ---- Row i (diagonal H0[j]) ---- */                                  \
        int16x8_t sbt0;                                                         \
        KSWV16_SBT(s1_0, s2, sbt0, active_frread_0);                            \
        int16x8_t m0_ = vaddq_s16(h00, sbt0);                                   \
        if (APPLY_BND) m0_ = KSWV16_ZERO_BND(m0_, cb_);                         \
        const int16x8_t g0_ = vmaxq_s16(vmaxq_s16(m0_, f11), zero_vec);         \
        const int16x8_t t0_ = vsubq_s16(g0_, oe_vec);                           \
        const int16x8_t f0_ = vmaxq_s16(t0_, vsubq_s16(f11, e_del_vec));        \
        const int16x8_t h0_ = vmaxq_s16(g0_, e11_0);                            \
        if (LazyQE) vst1q_s16(H0 + j * SIMD_WIDTH16, h0_);                      \
        else col0 = vbslq_s16(vcgtq_s16(g0_, imax0), l_vec, col0);              \
        imax0 = vmaxq_s16(imax0, g0_);                                          \
        e11_0 = vmaxq_s16(t0_, vsubq_s16(e11_0, e_ins_vec));                    \
        /* ---- Row i+1 (diagonal d1, vertical carry f0_) ---- */               \
        int16x8_t sbt1;                                                         \
        KSWV16_SBT(s1_1, s2, sbt1, active_frread_1);                            \
        int16x8_t m1_ = vaddq_s16(d1, sbt1);                                    \
        if (APPLY_BND) m1_ = KSWV16_ZERO_BND(m1_, cb_);                         \
        const int16x8_t g1_ = vmaxq_s16(vmaxq_s16(m1_, f0_), zero_vec);         \
        const int16x8_t t1_ = vsubq_s16(g1_, oe_vec);                           \
        vst1q_s16(F + (j + 1) * SIMD_WIDTH16,                                   \
                  vmaxq_s16(t1_, vsubq_s16(f0_, e_del_vec)));                   \
        const int16x8_t h1_ = vmaxq_s16(g1_, e11_1);                            \
        if (!LazyQE) col1 = vbslq_s16(vcgtq_s16(g1_, imax1), l_vec, col1);      \
        imax1 = vmaxq_s16(imax1, g1_);                                          \
        e11_1 = vmaxq_s16(t1_, vsubq_s16(e11_1, e_ins_vec));                    \
        vst1q_s16(H1 + (j + 1) * SIMD_WIDTH16, h1_);                            \
        d1 = h0_;                                                               \
        if (!LazyQE) l_vec = vaddq_s16(l_vec, one_vec);                         \
    }

    int i = 0, limit = nrow;
    while (i < nrow) {
        /* ---- Two-target-row fast path: a full pair remains AND both rows lie
         * on the same side of minLen1 (see the u8 kernel). FScan has no
         * reference half of the boundary mask, so any two rows pair up. ---- */
        if (RowPair && i + 1 < nrow &&
            (FScan || (i + 1 < minLen1) || (i >= minLen1))) {
            /* Cpg: raw labelled bytes pick the freed lanes, the cells score the
             * decoded base codes (see kswv_neon_u8_impl). */
            const int16x8_t s1r_0 = vld1q_s16(seq1SoA + (i + 0) * SIMD_WIDTH16);
            const int16x8_t s1r_1 = vld1q_s16(seq1SoA + (i + 1) * SIMD_WIDTH16);
            const int16x8_t s1_0 = Cpg ? kswv_cpg_decode_16(s1r_0) : s1r_0;
            const int16x8_t s1_1 = Cpg ? kswv_cpg_decode_16(s1r_1) : s1r_1;
            int16x8_t imax0 = zero_vec, imax1 = zero_vec;
            int16x8_t col0 = zero_vec, col1 = zero_vec;
            int16x8_t e11_0 = zero_vec, e11_1 = zero_vec;
            int16x8_t d1 = zero_vec, l_vec = zero_vec;

            /* Rank-1 freed-cell override per row (see the one-row body). */
            int16x8_t freedval_vec16, active_frread_0, active_frread_1;
            if (HasFreed) {
                freedval_vec16 = vdupq_n_s16((int16_t)fr_val);
                const int lab_ = Cpg ? 4 : 0;   /* Cpg: the label fr_ref + 4 */
                const int16x8_t frv  = vdupq_n_s16((int16_t)(fr_ref + lab_));
                const int16x8_t frv2 = vdupq_n_s16((int16_t)(fr_ref2 + lab_));
                const int16x8_t frd  = vdupq_n_s16((int16_t)fr_read);
                const int16x8_t frd2 = vdupq_n_s16((int16_t)fr_read2);
                const int16x8_t fin  = vdupq_n_s16((int16_t)FREED_INACTIVE16);
                const int16x8_t r0_ = Cpg ? s1r_0 : s1_0, r1_ = Cpg ? s1r_1 : s1_1;
                active_frread_0 = vbslq_s16(vceqq_s16(r0_, frv2), frd2, fin);
                active_frread_0 = vbslq_s16(vceqq_s16(r0_, frv),  frd, active_frread_0);
                active_frread_1 = vbslq_s16(vceqq_s16(r1_, frv2), frd2, fin);
                active_frread_1 = vbslq_s16(vceqq_s16(r1_, frv),  frd, active_frread_1);
            }

            int j = 0;
            if (FScan) {
                /* Query half of the mask only, from jsplit on. */
                KSWV_16_BLOCKS2_FS(jsplit, KSWV_16_CKPT_PAIR, false)
                KSWV_16_BLOCKS2_FS(ncol, KSWV_16_CKPT_PAIR, true)
            } else {
                if (i + 1 < minLen1) {
                    KSWV_16_BLOCKS2(jsplit, KSWV_16_CKPT_PAIR, false, zero_u16, zero_u16)
                } else {
                    const uint16x8_t rb0 = KSWV16_BND(s1_0);
                    const uint16x8_t rb1 = KSWV16_BND(s1_1);
                    KSWV_16_BLOCKS2(jsplit, KSWV_16_CKPT_PAIR, true, rb0, rb1)
                }
                KSWV_16_BLOCKS2(ncol, KSWV_16_CKPT_PAIR, true,
                                KSWV16_BND(vorrq_s16(s1_0, s2)),
                                KSWV16_BND(vorrq_s16(s1_1, s2)))
            }

            /* Row epilogues in row order (a freeze at row i must suppress row
             * i+1). LazyQE rescans row i from the in-place H0 (column j at
             * index j) and row i+1 from H1 (column j at index j+1). */
            if (LazyQE) {
                KSWV_16_EPILOGUE(i, imax0, false, zero_vec, blockMax, H0)
                if (KSWV_16_ALL_FROZEN()) { limit = i; i += 1; break; }
                KSWV_16_EPILOGUE(i + 1, imax1, false, zero_vec, blockMax1, H1 + SIMD_WIDTH16)
                if (KSWV_16_ALL_FROZEN()) { limit = i + 1; i += 2; break; }
                /* Restore the column -1 boundary the in-place store clobbered. */
                vst1q_s16(H0, zero_vec);
            } else {
                KSWV_16_EPILOGUE(i, imax0, true, col0, blockMax, H1 + SIMD_WIDTH16)
                if (KSWV_16_ALL_FROZEN()) { limit = i; i += 1; break; }
                KSWV_16_EPILOGUE(i + 1, imax1, true, col1, blockMax, H1 + SIMD_WIDTH16)
                if (KSWV_16_ALL_FROZEN()) { limit = i + 1; i += 2; break; }
            }
            (void) col0; (void) col1; (void) l_vec;

            int16_t *S = H1; H1 = H0; H0 = S;
            i += 2;
            continue;
        }

        /* ---- One-row sweep (always lazy) ---- */
        int16x8_t e11 = zero_vec;
        const int16x8_t s1r = vld1q_s16(seq1SoA + i * SIMD_WIDTH16);
        const int16x8_t s1 = Cpg ? kswv_cpg_decode_16(s1r) : s1r;   /* Cpg: see the pair body */
        int16x8_t imax_vec = zero_vec;

        /* Rank-1 freed-cell override (issue 173 + TAPS neutral), folded into ONE
         * per-row target base active_frread16 — the u16 analog of
         * kswv_neon_u8_impl's active_frread. A lane whose ref is fr_ref frees
         * against fr_read, a lane whose ref is fr_ref2 frees against fr_read2 (the
         * two ref-side compares are mutually exclusive), and every other lane gets
         * a sentinel no s2 ever equals. u16 s2 ∈ {0-3, AMBQ16=16, DUMMY3=26,
         * 0xFFFF pad}, so FREED_INACTIVE16 is safe here; 0xFFFF, the pad, would
         * NOT be — the u8 path picks FREED_INACTIVE8 over its own 0xFF pad on
         * the same reasoning. The 16-bit kernel has NO shift bias (m11 = h00 +
         * sbt directly), so the freed value is just fr_val: fr_val == w_match
         * (GENOMIC/COLLAPSED) equals temp8[0], NEUTRAL (fr_val==0) scores the
         * conversion as 0. Sign-extended to int16. When !HasFreed, this and the
         * per-cell block compile out. */
        int16x8_t freedval_vec16, active_frread16;
        if (HasFreed) {
            freedval_vec16 = vdupq_n_s16((int16_t)fr_val);
            const int lab_ = Cpg ? 4 : 0;   /* Cpg: the raw byte against fr_ref + 4 */
            const int16x8_t r_ = Cpg ? s1r : s1;
            uint16x8_t rowfreed16   = vceqq_s16(r_, vdupq_n_s16((int16_t)(fr_ref + lab_)));
            uint16x8_t rowfreed2_16 = vceqq_s16(r_, vdupq_n_s16((int16_t)(fr_ref2 + lab_)));
            active_frread16 = vbslq_s16(rowfreed2_16, vdupq_n_s16((int16_t)fr_read2),
                                        vdupq_n_s16((int16_t)FREED_INACTIVE16));
            active_frread16 = vbslq_s16(rowfreed16,  vdupq_n_s16((int16_t)fr_read),
                                        active_frread16);
        }

        int j = 0;
        if (FScan) {
            /* Query half of the mask only, from jsplit on. */
            KSWV_16_BLOCKS(jsplit, KSWV_16_CKPT_ONE, KSWV_NEON_16_CELL_FS(false))
            KSWV_16_BLOCKS(ncol, KSWV_16_CKPT_ONE, KSWV_NEON_16_CELL_FS(true))
        } else {
            if (i < minLen1) {
                KSWV_16_BLOCKS(jsplit, KSWV_16_CKPT_ONE, KSWV_NEON_16_CELL(false, zero_u16))
            } else {
                const uint16x8_t rowboundary = KSWV16_BND(s1);
                KSWV_16_BLOCKS(jsplit, KSWV_16_CKPT_ONE, KSWV_NEON_16_CELL(true, rowboundary))
            }
            KSWV_16_BLOCKS(ncol, KSWV_16_CKPT_ONE, KSWV_NEON_16_CELL(true, KSWV16_BND(vorrq_s16(s1, s2))))
        }

        KSWV_16_EPILOGUE(i, imax_vec, false, zero_vec, blockMax, H1 + SIMD_WIDTH16)
        if (KSWV_16_ALL_FROZEN()) { limit = i; i += 1; break; }

        int16_t *S = H1; H1 = H0; H0 = S;
        i += 1;
    }
#undef KSWV_NEON_16_CELL_PAIR
#undef KSWV_NEON_16_CELL_PAIR_FS
#undef KSWV_16_BLOCKS2
#undef KSWV_16_BLOCKS2_FS
#undef KSWV_NEON_16_CELL
#undef KSWV_NEON_16_CELL_FS
#undef KSWV_16_CKPT_ONE
#undef KSWV_16_CKPT_PAIR
#undef KSWV_16_BLOCKS
#undef KSWV_16_ALL_FROZEN
#undef KSWV_16_EPILOGUE
#undef KSWV16_SBT
#undef KSWV16_ZERO_BND
#undef KSWV16_BND

    /* Store final row's pimax. Guard on i > 0 for all-padding batches
     * (nrow == 0 → i stays at 0 → underflow). See issue 38 / PR 289. */
    if (i > 0) {
        vst1q_s16(rowMax + (i - 1) * SIMD_WIDTH16, pimax_vec);
    }

    /* Extract primary results. */
    int16_t score[SIMD_WIDTH16] __attribute((aligned(128)));
    int16_t te1[SIMD_WIDTH16]   __attribute((aligned(128)));
    int16_t qe[SIMD_WIDTH16]    __attribute((aligned(128)));
    vst1q_s16(score, gmax_vec);
    vst1q_s16(te1,   te_vec);
    vst1q_s16(qe,    qe_vec);
    int te[SIMD_WIDTH16];   /* the te lanes as rows, up to 65534 */
    for (int l = 0; l < SIMD_WIDTH16; l++) te[l] = kswv_te_row(te1[l]);

    int live = 0;
    for (int l = 0; l < SIMD_WIDTH16 && (po_ind + l) < numPairs; l++) {
        int ind = po_ind + l;
#if !MAINY
        ind = p[l].regid;
        if (phase) {
            if (aln[ind].score == score[l]) {
                aln[ind].tb = aln[ind].te - te[l];
                aln[ind].qb = aln[ind].qe - qe[l];
            }
        } else {
            aln[ind].score = score[l];
            aln[ind].te    = te[l];
            aln[ind].qe    = qe[l];
            if (score[l] > 0) { qe[l] = 1; live++; } else qe[l] = 0;
        }
#else
        aln[ind].score = score[l];
        aln[ind].te    = te[l];
        aln[ind].qe    = qe[l];
        if (score[l] > 0) { qe[l] = 1; live++; } else qe[l] = 0;
#endif
    }

#if !MAINY
    if (phase) return 1;
#endif
    if (live == 0) {   /* see kswv_score2_none */
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH16);
        return 1;
    }

    /* Score2 / te2 via per-lane scalar b[]-emulation over the now-
     * populated rowMax. Identical semantics to the 8-bit kernel's
     * score2 scan; differs only in int16_t types and SIMD_WIDTH16 stride. */
    int qmax = this->g_qmax;
    if (qmax <= 0) {   /* see kswv_score2_none */
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH16);
        return 1;
    }
    int low[SIMD_WIDTH16]  __attribute((aligned(128)));
    int high[SIMD_WIDTH16] __attribute((aligned(128)));
    for (int j = 0; j < SIMD_WIDTH16; j++) {
        int val = (score[j] + qmax - 1) / qmax;
        low[j]  = te[j] - val;
        high[j] = te[j] + val;
    }

    /* rowMax entries produced: i == nrow on normal completion, and
     * i == limit + 1 after early exit via KSW_XSTOP (limit = i++ stores
     * the old i). Using i directly covers both paths and includes the
     * terminating row stored at rowMax[i-1]. */
    const int processed_rows = i;

    for (int l = 0; l < SIMD_WIDTH16 && (po_ind + l) < numPairs; l++) {
        int ind = p[l].regid;
        /* Match scalar ksw_i16: when KSW_XSUBO is absent, minsc = 0x10000
         * so the b[] list never starts and score2/te2 stay at -1.
         * minsc_msk_a tracks lanes with KSW_XSUBO set; lanes not in the
         * mask have minsc[l] zero-initialized and must skip the scan.
         *
         * The !qe[l] liveness check is equivalent to kswv512_16's
         * te[l] < 0: the extraction block above overwrites qe[l] with
         * 1 (score > 0) or 0 as a liveness flag before this scan runs,
         * so !qe[l] cleanly marks lanes with no primary alignment. Do
         * not rewrite to te[l] < 0 without also reverting that
         * liveness-flag overwrite. */
        if (!qe[l] || !(minsc_msk_a & (1u << l))) {
            aln[ind].score2 = -1;
            aln[ind].te2    = -1;
            continue;
        }

        int len1_l  = (int)p[l].len1;
        int low_l   = (int)low[l];
        int high_l  = (int)high[l];
        int minsc_l = (int)minsc[l];
        int score2  = -1;
        int te2     = -1;
        int b_score = -1;
        int b_pos   = -2;

        int nrows = processed_rows < len1_l ? processed_rows : len1_l;
        for (int i2 = 0; i2 < nrows; i2++) {
            int imax = (int)rowMax[i2 * SIMD_WIDTH16 + l];
            if (imax < minsc_l) continue;

            if (b_pos + 1 != i2) {
                if (b_pos >= 0 &&
                    (b_pos < low_l || b_pos > high_l) &&
                    b_score > score2) {
                    score2 = b_score;
                    te2    = b_pos;
                }
                b_score = imax;
                b_pos   = i2;
            } else if (b_score < imax) {
                b_score = imax;
                b_pos   = i2;
            }
        }

        if (b_pos >= 0 &&
            (b_pos < low_l || b_pos > high_l) &&
            b_score > score2) {
            score2 = b_score;
            te2    = b_pos;
        }

        aln[ind].score2 = score2;
        aln[ind].te2    = te2;
    }

    return 1;
}

#elif ((!__AVX512BW__) & (__AVX2__))
/* AVX2 kswv kernel — 256-bit vectors, 32 u8 lanes per batch.
 *
 * Direct port of the corrected NEON kernel (kswv_neon_u8 above) with all
 * four bug fixes pre-applied (te split, freeze mask, per-lane score2
 * exclusion, minsc filter in score2 scan).
 *
 * Intrinsic translation notes:
 *   - No unsigned 8-bit compare in AVX2 → sign-flip trick:
 *       cmpgt_u8(a, b) = cmpgt_i8(a ^ 0x80, b ^ 0x80)
 *   - No 8-bit shift → isolate high bit via sign compare against zero.
 *   - 16-byte lookup table → broadcast to 256 bits then shuffle
 *     (shuffle_epi8 is 128-bit-lane; broadcast makes both lanes
 *     identical so any 0..15 index lands on the correct byte).
 *   - te uses SIMD_WIDTH8=32 lanes worth of int16 → two __m256i
 *     (te_vec_lo = pairs 0..15, te_vec_hi = pairs 16..31).
 */

#include <immintrin.h>

static inline __m256i avx2_cmpgt_u8(__m256i a, __m256i b)
{
    const __m256i sign = _mm256_set1_epi8((char)0x80);
    return _mm256_cmpgt_epi8(_mm256_xor_si256(a, sign),
                             _mm256_xor_si256(b, sign));
}

static inline __m256i avx2_cmpge_u8(__m256i a, __m256i b)
{
    /* a >= b  <=>  b <= a  <=>  max(a,b) == a */
    return _mm256_cmpeq_epi8(_mm256_max_epu8(a, b), a);
}

/* NEON-style select: pick src where mask byte is 0xFF, else dst.
 * _mm256_blendv_epi8(dst, src, mask) uses the SIGN bit of each mask
 * byte: 0xFF (sign=1) picks src, 0x00 picks dst. Matches NEON's
 * vbslq_u8(mask, src, dst). */
static inline __m256i avx2_blendv_u8(__m256i mask, __m256i src, __m256i dst)
{
    return _mm256_blendv_epi8(dst, src, mask);
}

/* --meth-context cpg: a labelled reference byte (C5 = 5, G6 = 6) back to its
 * base code; every other packed code is unchanged. See kswv_cpg_decode_u8 in
 * the NEON section. x - 5 <= 1 (unsigned) selects the two labels. */
static inline __m256i avx2_cpg_decode_u8(__m256i s1)
{
    const __m256i d = _mm256_sub_epi8(s1, _mm256_set1_epi8(5));
    const __m256i lab = _mm256_cmpeq_epi8(_mm256_min_epu8(d, _mm256_set1_epi8(1)), d);
    return _mm256_sub_epi8(s1, _mm256_and_si256(lab, _mm256_set1_epi8(4)));
}
static inline __m256i avx2_cpg_decode_16(__m256i s1)
{
    const __m256i d = _mm256_sub_epi16(s1, _mm256_set1_epi16(5));
    const __m256i lab = _mm256_cmpeq_epi16(_mm256_min_epu16(d, _mm256_set1_epi16(1)), d);
    return _mm256_sub_epi16(s1, _mm256_and_si256(lab, _mm256_set1_epi16(4)));
}

/* The u8 freed-cell target of one reference row (see the one-row sweep in kswv256_u8_impl):
 * fr_read where the row's byte is fr_ref, fr_read2 where it is fr_ref2, else FREED_INACTIVE8.
 * The two-row sweep builds one per row with it; the one-row sweep keeps its inline form. */
static inline __m256i avx2_freed_target8(__m256i r, int8_t fr_ref, int8_t fr_read,
                                         int8_t fr_ref2, int8_t fr_read2)
{
    const __m256i rowfreed  = _mm256_cmpeq_epi8(r, _mm256_set1_epi8((char)fr_ref));
    const __m256i rowfreed2 = _mm256_cmpeq_epi8(r, _mm256_set1_epi8((char)fr_ref2));
    __m256i act = avx2_blendv_u8(rowfreed2, _mm256_set1_epi8((char)fr_read2),
                                 _mm256_set1_epi8((char)FREED_INACTIVE8));
    return avx2_blendv_u8(rowfreed, _mm256_set1_epi8((char)fr_read), act);
}

/* AddC (see kswv_freed_add_code): a reference row to its additive codes, once per
 * row. pshufb maps a base or AMBR (0-4) to addc_row[r] (0-7); the blend keeps the
 * 0xFF row pad as it is, as NEON's vqtbx1q_u8 does.
 *
 * The x86 pad rules under the additive index adds_epu8(code, s2), which pshufb
 * reads as idx & 15 (or 0 when bit 7 is set). A real cell's sum is 0..15, so it
 * reads its own slot. Any cell with a 0xFF operand saturates to bit 7 set and
 * reads 0, as the xor did whenever exactly one operand was 0xFF. The one
 * difference is 0xFF x 0xFF, which the xor read as the match entry: that cell
 * is a row pad at a column past the lane's quantum, which the boundary mask
 * zeroes in every body (the column is >= jsplit), or a dummy lane, whose cells
 * are never read. X86_QPAD8 (6) sums to 6..13, a real slot, unlike NEON_QPAD8;
 * the x86 bodies blend the pad cell to `shift` (0 under Sgn) after the lookup
 * on every column that can hold it, so the slot it reads is overwritten, as it
 * was under the xor. */
static inline __m256i avx2_addc_recode(__m256i s1, __m256i addc_row_vec)
{
    return _mm256_blendv_epi8(_mm256_shuffle_epi8(addc_row_vec, s1), s1, s1);
}

/* Deferred query-end recovery shared by the AVX2 u8 and 16-bit bodies (I16): for each lane of
 * `active` (a full-lane mask; active_msk its movemask, non-zero), the first column j2 < ncol whose
 * stored H equals the row max, min{ j2 : H[j2] == imax }. blockMax holds the running row max
 * checkpointed after each QE_BLK columns (prefix maxima), so only the block(s) where a lane first
 * reaches imax are scanned; both are in the H domain the body uses (signed under Sgn). Every
 * operand is one 32-byte vector per column or block: column j2's H is at H1 + (j2 + hoff) vectors
 * (hoff 1 for the H1 layout; 0 for row i of the u8 two-row sweep, whose H sits in its diagonal
 * slot), its index at colIdx + j2 vectors. Lanes outside `active` come back all-ones; the caller blends
 * the result into its qe under `active`. See the rescan in kswv_neon_u8_impl for why this is the
 * column the inline strict-greater argmax picked. */
template<bool I16>
static inline __m256i avx2_lazy_qe(const void *blockMax, const void *H1, const void *colIdx, int ncol,
                                   __m256i imax, __m256i active, int active_msk, bool rev, int hoff = 1)
{
    const __m256i *bm = (const __m256i *)blockMax, *ci = (const __m256i *)colIdx;
    const __m256i *h = (const __m256i *)H1 + hoff;   // column j2's H at h + j2
    auto eqv = [](__m256i a, __m256i b) { return I16 ? _mm256_cmpeq_epi16(a, b) : _mm256_cmpeq_epi8(a, b); };
    __m256i iqe = _mm256_set1_epi8((char)0xFF), found = _mm256_setzero_si256();
    const int nblocks = (ncol + QE_BLK - 1) / QE_BLK;
    for (int b = 0; b < nblocks; b++) {
        const __m256i reached = eqv(_mm256_load_si256(bm + b), imax);
        const __m256i newly = _mm256_and_si256(_mm256_andnot_si256(found, reached), active);
        found = _mm256_or_si256(found, reached);
        if (_mm256_movemask_epi8(newly)) {
            const int j0 = b * QE_BLK, j1 = (j0 + QE_BLK < ncol) ? (j0 + QE_BLK) : ncol;
            if (rev) {
                /* Backward block rescan (BWA3_RESCUE_QE_REVSCAN; see the note above
                 * rescue_qe_revscan_enabled): last to first with an unconditional select under
                 * `newly`, so the last write leaves each such lane at its first column holding
                 * imax, the forward scan's first hit, without its `got` mask. */
                for (int j2 = j1 - 1; j2 >= j0; j2--) {
                    const __m256i eq = _mm256_and_si256(eqv(_mm256_loadu_si256(h + j2), imax), newly);
                    iqe = avx2_blendv_u8(eq, _mm256_loadu_si256(ci + j2), iqe);
                }
            } else {
                __m256i got = _mm256_setzero_si256();
                for (int j2 = j0; j2 < j1; j2++) {
                    const __m256i eq = _mm256_and_si256(eqv(_mm256_loadu_si256(h + j2), imax), newly);
                    iqe = avx2_blendv_u8(_mm256_andnot_si256(got, eq), _mm256_loadu_si256(ci + j2), iqe);
                    got = _mm256_or_si256(got, eq);
                }
            }
        }
        if ((_mm256_movemask_epi8(found) & active_msk) == active_msk) break;
    }
    return iqe;
}

/* Widen the low/high 128 bits of a u8x32 into u16x16, zero-extended. */
static inline __m256i avx2_widen_u8_lo(__m256i v)
{
    return _mm256_cvtepu8_epi16(_mm256_extracti128_si256(v, 0));
}
static inline __m256i avx2_widen_u8_hi(__m256i v)
{
    return _mm256_cvtepu8_epi16(_mm256_extracti128_si256(v, 1));
}

/* Signed 16-bit compares are provided directly by AVX2 (_mm256_cmpgt_epi16,
 * _mm256_cmpeq_epi16). No cmplt / cmpge; synthesize. */
static inline __m256i avx2_cmpgt_s16(__m256i a, __m256i b)
{
    return _mm256_cmpgt_epi16(a, b);
}
static inline __m256i avx2_cmpge_s16(__m256i a, __m256i b)
{
    /* a >= b  <=>  max(a,b) == a (signed). */
    return _mm256_cmpeq_epi16(_mm256_max_epi16(a, b), a);
}

/* Thin dispatcher: route to the HasFreed x FScan template instantiation. The
 * <false> HasFreed path dead-code-eliminates every freed-cell override →
 * byte-identical to the pre-issue-173 kernel for symmetric (non-meth) matrices.
 * FScan is the G-based cell (see rescue_fscan_enabled), taken only when
 * fscan_scoring_ok admits the gap costs. Mirrors kswv_neon_u8. */
int kswv::kswv256_u8(uint8_t seq1SoA[],
                     uint8_t seq2SoA[],
                     int32_t nrow,
                     int16_t ncol,
                     SeqPair *p,
                     kswr_t *aln,
                     int po_ind,
                     uint16_t tid,
                     int32_t numPairs,
                     int phase)
{
    const bool fscan = rescue_fscan_enabled() &&
        fscan_scoring_ok(this->o_del, this->e_del, this->o_ins, this->e_ins, 255);
    const bool sgn = kswv_u8_signed_ok(fscan, this->o_ins, this->e_ins);   // see kswv256_u8_impl
    /* The two-row sweep is an FScan body (as in kswv512_u8). */
    const bool pair = fscan && rescue_rowpair_avx2_enabled();
#define KSWV256_U8_DISPATCH(HF, CG, AC, FS, SG, RP)                             \
    kswv256_u8_impl<HF, CG, AC, FS, SG, RP>(seq1SoA, seq2SoA, nrow, ncol, p,    \
                                            aln, po_ind, tid, numPairs, phase)
#define KSWV256_U8_DISPATCH_FS(HF, CG, AC, SG)                                  \
    (pair ? KSWV256_U8_DISPATCH(HF, CG, AC, true, SG, true)                     \
          : KSWV256_U8_DISPATCH(HF, CG, AC, true, SG, false))
    /* Cpg (--meth-context cpg) is a HasFreed arm only, and keeps the blend:
     * its seven reference codes have no additive code. */
    if (has_freed && cpg)
        return sgn ? KSWV256_U8_DISPATCH_FS(true, true, false, true)
             : fscan ? KSWV256_U8_DISPATCH_FS(true, true, false, false)
             : KSWV256_U8_DISPATCH(true, true, false, false, false, false);
    /* AddC: one add and one lookup per cell instead of the xor lookup plus the
     * freed-cell compare and blend (see kswv_freed_add_code). */
    if (has_freed && addc && rescue_addc_enabled())
        return sgn ? KSWV256_U8_DISPATCH_FS(true, false, true, true)
             : fscan ? KSWV256_U8_DISPATCH_FS(true, false, true, false)
             : KSWV256_U8_DISPATCH(true, false, true, false, false, false);
    if (has_freed)
        return sgn ? KSWV256_U8_DISPATCH_FS(true, false, false, true)
             : fscan ? KSWV256_U8_DISPATCH_FS(true, false, false, false)
             : KSWV256_U8_DISPATCH(true, false, false, false, false, false);
    return sgn ? KSWV256_U8_DISPATCH_FS(false, false, false, true)
         : fscan ? KSWV256_U8_DISPATCH_FS(false, false, false, false)
         : KSWV256_U8_DISPATCH(false, false, false, false, false, false);
#undef KSWV256_U8_DISPATCH_FS
#undef KSWV256_U8_DISPATCH
}

/* The u8 cell's table index: s1 ^ s2 (xor code), or under AddC the saturating
 * sum of the row's additive code and s2 (see avx2_addc_recode). */
#define KSWV_X86_U8_IDX256(S1, S2) \
    (AddC ? _mm256_adds_epu8((S1), (S2)) : _mm256_xor_si256((S1), (S2)))
template<bool HasFreed, bool Cpg, bool AddC, bool FScan, bool Sgn, bool RowPair>
int kswv::kswv256_u8_impl(uint8_t seq1SoA[],
                     uint8_t seq2SoA[],
                     int32_t nrow,
                     int16_t ncol,
                     SeqPair *p,
                     kswr_t *aln,
                     int po_ind,
                     uint16_t tid,
                     int32_t numPairs,
                     int phase)
{
    uint8_t minsc[SIMD_WIDTH8] __attribute__((aligned(64))) = {0};
    uint8_t endsc[SIMD_WIDTH8] __attribute__((aligned(64))) = {0};

    const __m256i zero_vec = _mm256_setzero_si256();

    /* Per-row running-max checkpoints; see kswv_neon_u8_impl. blockMax1 holds
     * row i+1's in the two-row sweep (row i and the one-row sweep use blockMax). */
    alignas(64) uint8_t blockMax[QE_MAXBLK * SIMD_WIDTH8];
    alignas(64) uint8_t blockMax1[QE_MAXBLK * SIMD_WIDTH8];
    (void) blockMax1;
    static_assert(!RowPair || FScan, "the two-row sweep is an FScan body");

    /* Score lookup table (16 bytes). Indexed by (s1 ^ s2). */
    int8_t temp[SIMD_WIDTH8] __attribute__((aligned(64))) = {0};

    uint8_t shift;
    shift = min_(this->w_match, (int8_t)this->w_mismatch);
    shift = min_((int8_t)shift, this->w_ambig);
    shift = 256 - (uint8_t)shift;

    temp[0] = this->w_match;
    temp[1] = temp[2] = temp[3] = this->w_mismatch;
    temp[4] = temp[5] = temp[6] = temp[7] = this->w_ambig;
    temp[8] = temp[9] = temp[10] = temp[11] = this->w_ambig;
    temp[12] = this->w_ambig;
    /* AddC: the additive code's table, indexed by addc_row[s1] + s2 (see
     * kswv_freed_add_code and avx2_addc_recode); it holds fr_val in the freed
     * cells, so no per-cell blend runs. */
    if (AddC)
        for (int i = 0; i < 16; i++) temp[i] = this->addc_tbl[i];
    for (int i = 0; i < 16; i++) temp[i] += shift;

    /* Broadcast 16-byte table across both 128-bit lanes of a 256-bit
     * vector so _mm256_shuffle_epi8 (128-bit-lane) still hits the right
     * entry for any 0..15 index. */
    __m128i permSft_128 = _mm_loadu_si128((const __m128i*)temp);
    __m256i permSft     = _mm256_broadcastsi128_si256(permSft_128);
    __m256i sft_vec     = _mm256_set1_epi8((char)shift);

    /* Sgn: the x86 twin of the NEON USQADD body (rescue_usqadd_enabled). x86 has no unsigned +
     * signed saturating add, so the FScan body keeps H, E and F as H - 128 in int8 instead: that
     * map is an order-preserving bijection of [0, 255] onto [-128, 127] taking unsigned
     * saturation at 0 to signed saturation at -128, so every adds/subs/max_epu8 of the cell has
     * an exact signed twin, and the substitution becomes one adds_epi8 of the unbiased delta
     * (clamp(h00 + delta, 0, 255) shifted, the value the biased add / de-bias pair gives in the
     * range kswv_u8_saturation_guard admits). The 0 of every boundary and pad becomes -128
     * (sb_vec). The row max is taken back to the unsigned domain once per row, so the epilogue,
     * rowMax and score2 are untouched; the lazy query-end rescan compares H and the checkpoints
     * in the signed domain. */
    static_assert(!Sgn || FScan, "the signed-domain body is an FScan body");
    const __m256i sb_vec = _mm256_set1_epi8((char)0x80);
    /* The unbiased score table: the one above less its bias, entry by entry (exact modulo 256,
     * and every unbiased score fits a signed byte). Only the Sgn body reads sb_vec and permS. */
    const __m256i permS  = _mm256_sub_epi8(permSft, sft_vec);
    /* AddC: the per-row reference recode (avx2_addc_recode). */
    const __m256i addc_row_vec = _mm256_broadcastsi128_si256(
        _mm_loadu_si128((const __m128i*)this->addc_row));
    (void) addc_row_vec;

    /* u8-tier saturation guard (see kswv_u8_saturation_guard). The u8 admission
     * bound keeps every admitted pair safe; this catches a violating param set
     * before it silently corrupts scores. */
    kswv_u8_saturation_guard(p, this->g_qmax, shift);

    uint32_t minsc_msk_a = 0, endsc_msk_a = 0;
    for (int i = 0; i < SIMD_WIDTH8; i++) {
        int xtra = p[i].h0;
        int val  = (xtra & KSW_XSUBO) ? (xtra & 0xffff) : 0x10000;
        if (val <= 255) { minsc[i] = (uint8_t)val; minsc_msk_a |= (1u << i); }
        val = (xtra & KSW_XSTOP) ? (xtra & 0xffff) : 0x10000;
        if (val <= 255) { endsc[i] = (uint8_t)val; endsc_msk_a |= (1u << i); }
    }

    const __m256i minsc_vec  = _mm256_loadu_si256((const __m256i*)minsc);
    const __m256i endsc_vec  = _mm256_loadu_si256((const __m256i*)endsc);
    const __m256i e_del_vec  = _mm256_set1_epi8((char)this->e_del);
    const __m256i oe_del_vec = _mm256_set1_epi8((char)(this->o_del + this->e_del));
    const __m256i e_ins_vec  = _mm256_set1_epi8((char)this->e_ins);
    const __m256i oe_ins_vec = _mm256_set1_epi8((char)(this->o_ins + this->e_ins));
    /* FScan's one open-plus-extend constant; the dispatcher routes here only
     * when the two sums are equal (see fscan_scoring_ok). */
    const __m256i oe_vec     = oe_ins_vec;
    (void) oe_vec;
    const __m256i qpad_vec   = _mm256_set1_epi8((char)X86_QPAD8);

    /* First column any lane can hold the X86_QPAD8 query pad. Below it the
     * cmpeq+blendv pair that tests for it cannot fire, so it is elided --
     * same derivation and byte-identity argument as the NEON kernel.
     * Unlike the boundary-mask hoist noted in the loop below, this REMOVES a
     * live vector (qpad_vec is dead in the cheap body) rather than pinning
     * one, so it does not provoke the AVX2 register-file spill that made the
     * boundary hoist a regression on this tier.
     *
     * ncol as the cap, not jsplit: the original body has no jsplit range to
     * subdivide, so the cap is a no-op here (compute_jdummy starts at ncol and
     * only ever lowers it). */
    const int jdummy_a2 = compute_jdummy(p, SIMD_WIDTH8, ncol, ncol);

    /* FScan's column ranges, as in the NEON and AVX-512 kernels: jsplit is the
     * first column any lane pads with the 0xFF query sentinel, i.e.
     * min(query_quantum8(len2)), so below it the query half of the boundary
     * mask -- the only half FScan keeps -- is dead, and jdummy_fs subdivides
     * [0, jsplit) for the X86_QPAD8 test exactly as jdummy_a2 does [0, ncol).
     * Splitting the column range pins no vector, unlike the hoisted mask the
     * register-pressure note in the cell below rules out. Both are taken over
     * the real lanes only, as in the NEON kernel (kswv_real_lanes). */
    const int nreal = kswv_real_lanes(po_ind, numPairs, SIMD_WIDTH8);
    const int jsplit = compute_jsplit(p, nreal, ncol, false);
    const int jdummy_fs = compute_jdummy(p, nreal, ncol, jsplit);
    /* All-pad columns (BWA3_RESCUE_PADCOLS, signed-domain FScan body only), as
     * in kswv512_u8_impl and kswv_neon_u8_impl. From the group's longest query
     * up to jsplit, every real lane's query byte is X86_QPAD8 (past its len2,
     * short of its quantum): the NEED_DUMMY andnot zeroes the score there and
     * _mm256_adds_epi8(h00, 0) == h00, so [jzero, jsplit) takes m11 = h00 with
     * no query load, xor, shuffle, pad compare or add. The freed-cell override
     * never fires there (it compares s2 with a base code or FREED_INACTIVE8,
     * never X86_QPAD8), and no boundary mask applies below jsplit. jsplit is
     * taken over the real lanes; a dummy lane starts frozen and is never read
     * (gmax, te, qe and the results skip it). The biased (!Sgn) body is
     * excluded: its pad cell is subs(adds(h, shift), shift), which is not h
     * when h + shift saturates. 0 leaves the range empty. */
    int jzero = jsplit;
    if (Sgn && FScan && rescue_padcols_enabled()) {
        int maxLen2 = 0;
        for (int l = 0; l < nreal; l++)
            if (p[l].len2 > maxLen2) maxLen2 = p[l].len2;
        jzero = maxLen2 < jsplit ? maxLen2 : jsplit;
        if (jzero < jdummy_fs) jzero = jdummy_fs;
    }
    /* The lazy query-end rescan's order (BWA3_RESCUE_QE_REVSCAN; avx2_lazy_qe). */
    const bool qe_revscan = rescue_qe_revscan_enabled();
    const __m256i cmax_vec   = _mm256_set1_epi8((char)255);

    __m256i gmax_vec   = zero_vec;
    /* Fix 1: split te into two int16 vectors covering 32 pairs. */
    __m256i te_vec_lo  = _mm256_set1_epi16(-1);  /* pairs 0..15 */
    __m256i te_vec_hi  = _mm256_set1_epi16(-1);  /* pairs 16..31 */
    /* Fix 2: per-lane freeze once pair hits KSW_XSTOP. A partial group's
     * dummy lanes start frozen; see kswv_real_lanes. */
    uint8_t _dummy_bytes[SIMD_WIDTH8];
    kswv_dummy_lane_bytes(_dummy_bytes, SIMD_WIDTH8, nreal);
    __m256i frozen_vec = _mm256_loadu_si256((const __m256i *)_dummy_bytes);

    /* Fix 2 helper: only freeze lanes that actually set an endsc target.
     * endsc_vec defaults to 0 for lanes without a target (compares
     * trivially true with vcgeq_u8) — has_endsc_vec masks that out. */
    uint8_t _has_endsc_bytes[SIMD_WIDTH8];
    for (int i = 0; i < SIMD_WIDTH8; i++)
        _has_endsc_bytes[i] = (endsc_msk_a & (1u << i)) ? 0xFF : 0x00;
    __m256i has_endsc_vec = _mm256_loadu_si256((const __m256i*)_has_endsc_bytes);

    uint32_t exit0 = 0xFFFFFFFFu;

    tid = 0;
    uint8_t *H0     = H8_0    + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *H1     = H8_1    + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *F      = F8      + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *rowMax = rowMax8 + tid * SIMD_WIDTH8 * this->maxRefLen;

    // Per-strip L1 prefetches mirroring the AVX-512 8-bit and 16-bit kernels.
    // The 8-bit AVX2 path was missing them; without these the inner loop
    // stalls on L1 misses for F/H1/seq for the first several rows.
    _mm_prefetch((const char*) (F + SIMD_WIDTH8), _MM_HINT_T0);
    _mm_prefetch((const char*) seq2SoA, _MM_HINT_T1);
    _mm_prefetch((const char*) seq1SoA, _MM_HINT_NTA);
    _mm_prefetch((const char*) (H1 + SIMD_WIDTH8), _MM_HINT_T0);

    const __m256i h_zero = Sgn ? sb_vec : zero_vec;   // the DP's 0 in its H domain
    for (int i = 0; i <= ncol; i++) {
        _mm256_storeu_si256((__m256i*)(H0   + i * SIMD_WIDTH8), h_zero);
        _mm256_storeu_si256((__m256i*)(F    + i * SIMD_WIDTH8), h_zero);
    }
    _mm256_storeu_si256((__m256i*)H0, h_zero);
    _mm256_storeu_si256((__m256i*)H1, h_zero);

    __m256i pimax_vec = zero_vec;
    uint32_t mask32   = 0;

    __m256i qe_vec = zero_vec;

    /* Per-row epilogue, shared by the one-row and two-row sweeps (as KSWV512_U8_EPILOGUE is in
     * kswv512_u8_impl): close the final checkpoint block, Block I (the lagged rowMax store),
     * Block II (gmax, te with the freeze mask and the deferred query-end rescan) and the
     * end-score / saturation exit update. It threads the cross-row state (pimax_vec, mask32,
     * gmax_vec, frozen_vec, te_vec_lo/hi, qe_vec, exit0), so it MUST run once per row in ascending
     * row order; the DP cells read none of it, which lets the two-row sweep compute both rows and
     * then run the two epilogues back to back, byte-identical to the one-row loop. Column j's H
     * of the row is at EPI_HBASE + (j + EPI_HOFF) vectors (H1, 1 for the one-row sweep and a
     * pair's row i+1; H0, 0 for a pair's row i). The caller tests exit0. */
#define KSWV256_U8_EPILOGUE(EPI_ROW, EPI_IMAX, EPI_BLOCKMAX, EPI_HBASE, EPI_HOFF) \
    {                                                                                                       \
        const int __row = (EPI_ROW);                                                                        \
        __m256i epi_imax = (EPI_IMAX);                                                                      \
        const __m256i i_vec_s16 = _mm256_set1_epi16((int16_t)__row);                                        \
        /* Close the final (possibly partial) block; see kswv_neon_u8_impl. */                              \
        _mm256_store_si256((__m256i*)((EPI_BLOCKMAX) + ((ncol - 1) / QE_BLK) * SIMD_WIDTH8),                \
                           epi_imax);                                                                       \
        /* Sgn: the row max back to the unsigned domain for the epilogue; the rescan below keeps            \
         * comparing H and the checkpoints against the signed one (imax_h). */                              \
        const __m256i imax_h = epi_imax;                                                                    \
        if (Sgn) epi_imax = _mm256_xor_si256(epi_imax, sb_vec);                                             \
                                                                                                            \
        /* Block I - rowMax tracking. Same shape as NEON. */                                                \
        if (__row > 0) {                                                                                    \
            __m256i cmp_gt = avx2_cmpgt_u8(epi_imax, pimax_vec);                                            \
            uint32_t msk32 = (uint32_t)_mm256_movemask_epi8(cmp_gt);                                        \
            msk32 |= mask32;                                                                                \
            pimax_vec = avx2_blendv_u8(cmp_gt, zero_vec, pimax_vec);                                        \
            _mm256_storeu_si256((__m256i*)(rowMax + (__row - 1) * SIMD_WIDTH8), pimax_vec);                 \
            mask32 = ~msk32;                                                                                \
        }                                                                                                   \
        pimax_vec = epi_imax;                                                                               \
                                                                                                            \
        /* Block II: gmax, te with freeze mask (fix 2) */                                                   \
        __m256i cmp0 = avx2_cmpgt_u8(epi_imax, gmax_vec);                                                   \
                                                                                                            \
        /* 16-bit mirrors of cmp0 for te update (fix 1 split) */                                            \
        __m256i cmp_lo_16 = avx2_cmpgt_s16(                                                                 \
            avx2_widen_u8_lo(epi_imax), avx2_widen_u8_lo(gmax_vec));                                        \
        __m256i cmp_hi_16 = avx2_cmpgt_s16(                                                                 \
            avx2_widen_u8_hi(epi_imax), avx2_widen_u8_hi(gmax_vec));                                        \
                                                                                                            \
        /* 16-bit mirrors of frozen_vec to mask te updates. */                                              \
        __m256i frozen_lo_16 = avx2_cmpgt_s16(                                                              \
            avx2_widen_u8_lo(frozen_vec), _mm256_setzero_si256());                                          \
        __m256i frozen_hi_16 = avx2_cmpgt_s16(                                                              \
            avx2_widen_u8_hi(frozen_vec), _mm256_setzero_si256());                                          \
                                                                                                            \
        cmp_lo_16 = _mm256_andnot_si256(frozen_lo_16, cmp_lo_16);                                           \
        cmp_hi_16 = _mm256_andnot_si256(frozen_hi_16, cmp_hi_16);                                           \
        __m256i cmp0_active = _mm256_andnot_si256(frozen_vec, cmp0);                                        \
                                                                                                            \
        __m256i new_gmax = _mm256_max_epu8(gmax_vec, epi_imax);                                             \
        gmax_vec = avx2_blendv_u8(frozen_vec, gmax_vec, new_gmax);                                          \
                                                                                                            \
        te_vec_lo = avx2_blendv_u8(cmp_lo_16, i_vec_s16, te_vec_lo);                                        \
        te_vec_hi = avx2_blendv_u8(cmp_hi_16, i_vec_s16, te_vec_hi);                                        \
                                                                                                            \
        /* Deferred query-end recovery (avx2_lazy_qe); under Sgn the rescan compares H and the              \
         * checkpoints against the signed row max, imax_h. */                                               \
        const int active_msk = _mm256_movemask_epi8(cmp0_active);                                           \
        if (active_msk)                                                                                     \
            qe_vec = avx2_blendv_u8(cmp0_active,                                                            \
                                    avx2_lazy_qe<false>((EPI_BLOCKMAX), (EPI_HBASE), this->colIdx8, ncol,   \
                                                        imax_h, cmp0_active, active_msk, qe_revscan,        \
                                                        (EPI_HOFF)),                                        \
                                    qe_vec);                                                                \
                                                                                                            \
        /* End-score check + freeze update. */                                                              \
        __m256i cmp_end = avx2_cmpge_u8(gmax_vec, endsc_vec);                                               \
        uint32_t cmp_end_msk = (uint32_t)_mm256_movemask_epi8(cmp_end);                                     \
        cmp_end_msk &= endsc_msk_a;                                                                         \
                                                                                                            \
        __m256i just_hit = _mm256_and_si256(cmp_end, has_endsc_vec);                                        \
        frozen_vec = _mm256_or_si256(frozen_vec, just_hit);                                                 \
                                                                                                            \
        /* Overflow check. */                                                                               \
        __m256i left_vec = _mm256_adds_epu8(gmax_vec, sft_vec);                                             \
        __m256i cmp2     = avx2_cmpge_u8(left_vec, cmax_vec);                                               \
        uint32_t cmp2_msk = (uint32_t)_mm256_movemask_epi8(cmp2);                                           \
                                                                                                            \
        exit0 = (~(cmp_end_msk | cmp2_msk)) & exit0;                                                        \
    }

    int i, limit = nrow;
    for (i = 0; i < nrow; ) {
        if (RowPair && i + 1 < nrow) {
            /* ---- Two target rows per column (the FScan cell only), the AVX2 twin of the
             * kswv512_u8_impl / NEON two-row sweep. Row i reads its diagonal from H0[j] and
             * its vertical gap from F[j+1], as the one-row sweep does. Row i+1's diagonal is
             * row i's H one column back (d, the DP's 0 at column 0) and its vertical gap is
             * row i's F, both in registers. So a column loads the query byte, H0 and F once
             * and stores H1 and F once for both rows, and every lane's cells see the same
             * inputs in the same column order as two one-row sweeps. Row i's H is written
             * back into its dead diagonal slot H0[j] for its query-end rescan; the column -1
             * boundary that clobbers is re-zeroed before the swap. Live across the column
             * loop: the score table, the gap constants, the pad / boundary constants and, per
             * row, s1, e11 and the row max, plus d -- 13 of the 16 ymm registers before the
             * cell's temporaries in the !HasFreed body; the freed-cell targets spill. ---- */
            const __m256i s1r_0 = _mm256_loadu_si256((const __m256i*)(seq1SoA + i * SIMD_WIDTH8));
            const __m256i s1r_1 = _mm256_loadu_si256((const __m256i*)(seq1SoA + (i + 1) * SIMD_WIDTH8));
            /* AddC: the rows' additive codes (see avx2_addc_recode). */
            const __m256i s1_0 = Cpg ? avx2_cpg_decode_u8(s1r_0)
                               : AddC ? avx2_addc_recode(s1r_0, addc_row_vec) : s1r_0;
            const __m256i s1_1 = Cpg ? avx2_cpg_decode_u8(s1r_1)
                               : AddC ? avx2_addc_recode(s1r_1, addc_row_vec) : s1r_1;
            /* Freed-cell targets, one per row (see the one-row sweep below). */
            __m256i freedval256, act0, act1;
            if (HasFreed && !AddC) {
                const int lab_ = Cpg ? 4 : 0;
                freedval256 = _mm256_set1_epi8((char)(Sgn ? fr_val : fr_val + shift));
                act0 = avx2_freed_target8(Cpg ? s1r_0 : s1_0, (int8_t)(fr_ref + lab_), fr_read,
                                          (int8_t)(fr_ref2 + lab_), fr_read2);
                act1 = avx2_freed_target8(Cpg ? s1r_1 : s1_1, (int8_t)(fr_ref + lab_), fr_read,
                                          (int8_t)(fr_ref2 + lab_), fr_read2);
            }
            __m256i e11_0 = h_zero, e11_1 = h_zero;
            __m256i imax0 = h_zero, imax1 = h_zero;
            __m256i d = h_zero;
            int j, qeNext = QE_BLK - 1, qeBlk = 0;

            /* One FScan cell of KSWV_AVX2_U8_CELL_FS (same operations, same order) on
             * register operands: diagonal H00, vertical gap F11 in, H11 and F21 out. */
#define KSWV_AVX2_U8_ROW_FS(S1, ACT, S2, H00, H11, E11, F11, F21, IMAX, NEED_DUMMY, APPLY_BND, PADC) \
            {                                                                       \
                __m256i m11;                                                        \
                if ((PADC) && Sgn) {                                                \
                    m11 = (H00);   /* an all-pad column: see jzero above */         \
                } else {                                                            \
                    __m256i sbt = _mm256_shuffle_epi8(Sgn ? permS : permSft,        \
                                                      KSWV_X86_U8_IDX256((S1), (S2))); \
                    if (NEED_DUMMY) {                                               \
                        const __m256i qp = _mm256_cmpeq_epi8((S2), qpad_vec);       \
                        sbt = Sgn ? _mm256_andnot_si256(qp, sbt)                    \
                                  : avx2_blendv_u8(qp, sft_vec, sbt);               \
                    }                                                               \
                    if (HasFreed && !AddC)                                          \
                        sbt = _mm256_blendv_epi8(sbt, freedval256,                  \
                                                 _mm256_cmpeq_epi8((S2), (ACT)));   \
                    if (Sgn) {                                                      \
                        m11 = _mm256_adds_epi8((H00), sbt);                         \
                        if (APPLY_BND) m11 = _mm256_blendv_epi8(m11, sb_vec, (S2)); \
                    } else {                                                        \
                        m11 = _mm256_adds_epu8((H00), sbt);                         \
                        if (APPLY_BND) m11 = _mm256_blendv_epi8(m11, zero_vec, (S2)); \
                        m11 = _mm256_subs_epu8(m11, sft_vec);                       \
                    }                                                               \
                }                                                                   \
                const __m256i g = Sgn ? _mm256_max_epi8(m11, (F11)) : _mm256_max_epu8(m11, (F11)); \
                const __m256i t = Sgn ? _mm256_subs_epi8(g, oe_vec) : _mm256_subs_epu8(g, oe_vec); \
                (H11) = Sgn ? _mm256_max_epi8(g, (E11)) : _mm256_max_epu8(g, (E11)); \
                (IMAX) = Sgn ? _mm256_max_epi8((IMAX), g) : _mm256_max_epu8((IMAX), g); \
                (E11) = Sgn ? _mm256_max_epi8(t, _mm256_subs_epi8((E11), e_ins_vec)) \
                            : _mm256_max_epu8(t, _mm256_subs_epu8((E11), e_ins_vec)); \
                (F21) = Sgn ? _mm256_max_epi8(t, _mm256_subs_epi8((F11), e_del_vec)) \
                            : _mm256_max_epu8(t, _mm256_subs_epu8((F11), e_del_vec)); \
            }
            /* Reads the pair's state above and the loop index j by name. */
#define KSWV_AVX2_U8_CELL_PAIR_FS(NEED_DUMMY, APPLY_BND, PADC)                      \
            {                                                                       \
                const __m256i h00 = _mm256_loadu_si256((const __m256i*)(H0 + j * SIMD_WIDTH8)); \
                const __m256i f11 = _mm256_loadu_si256((const __m256i*)(F + (j + 1) * SIMD_WIDTH8)); \
                __m256i s2 = zero_vec;                                              \
                if (!((PADC) && Sgn))                                               \
                    s2 = _mm256_loadu_si256((const __m256i*)(seq2SoA + j * SIMD_WIDTH8)); \
                __m256i h0v, h1v, f0, f1;                                           \
                KSWV_AVX2_U8_ROW_FS(s1_0, act0, s2, h00, h0v, e11_0, f11, f0, imax0, \
                                    NEED_DUMMY, APPLY_BND, PADC)                    \
                KSWV_AVX2_U8_ROW_FS(s1_1, act1, s2, d, h1v, e11_1, f0, f1, imax1,  \
                                    NEED_DUMMY, APPLY_BND, PADC)                    \
                _mm256_storeu_si256((__m256i*)(H0 + j * SIMD_WIDTH8), h0v);         \
                _mm256_storeu_si256((__m256i*)(H1 + (j + 1) * SIMD_WIDTH8), h1v);   \
                _mm256_storeu_si256((__m256i*)(F + (j + 1) * SIMD_WIDTH8), f1);     \
                d = h0v;                                                            \
                if (j == qeNext) {                                                  \
                    _mm256_store_si256((__m256i*)(blockMax + qeBlk * SIMD_WIDTH8), imax0); \
                    _mm256_store_si256((__m256i*)(blockMax1 + qeBlk * SIMD_WIDTH8), imax1); \
                    qeBlk++; qeNext += QE_BLK;                                      \
                }                                                                   \
            }
            for (j = 0; j < jdummy_fs; j++) KSWV_AVX2_U8_CELL_PAIR_FS(false, false, false)
            for (; j < jzero; j++)          KSWV_AVX2_U8_CELL_PAIR_FS(true, false, false)
            for (; j < jsplit; j++)         KSWV_AVX2_U8_CELL_PAIR_FS(true, false, true)
            for (; j < ncol; j++)           KSWV_AVX2_U8_CELL_PAIR_FS(true, true, false)
#undef KSWV_AVX2_U8_CELL_PAIR_FS
#undef KSWV_AVX2_U8_ROW_FS

            /* Row epilogues in row order: an exit at row i must stop before row i+1's, as in
             * the one-row loop. */
            KSWV256_U8_EPILOGUE(i, imax0, blockMax, H0, 0)
            if (exit0 == 0) { limit = i; i += 1; break; }
            KSWV256_U8_EPILOGUE(i + 1, imax1, blockMax1, H1, 1)
            if (exit0 == 0) { limit = i + 1; i += 2; break; }
            /* Restore the column -1 boundary the in-place store clobbered (H0[0] held row i's
             * column 0); after the swap this buffer is H1, then H0 again two rows on, when its
             * [0] must read the DP's 0. */
            _mm256_storeu_si256((__m256i*)H0, h_zero);

            uint8_t *S = H1; H1 = H0; H0 = S;
            i += 2;
            continue;
        }

        __m256i e11 = h_zero;
        /* Cpg: the raw (CpG-labelled) byte picks the freed lanes below; the
         * cells score the decoded base code (avx2_cpg_decode_u8). */
        const __m256i s1r = _mm256_loadu_si256((const __m256i*)(seq1SoA + i * SIMD_WIDTH8));
        __m256i s1  = Cpg ? avx2_cpg_decode_u8(s1r)
                    : AddC ? avx2_addc_recode(s1r, addc_row_vec) : s1r;   /* AddC: see the pair */
        __m256i imax_vec = h_zero;

        /* Freed-cell override (issue 173, bisulfite OT/OB + TAPS neutral). The
         * freed cell (s1==fr_ref, s2==fr_read) scores fr_val. s1 is
         * loop-invariant across the inner j loop, so hoist the per-row
         * comparison here; per-cell only the s2 compare + blend remains.
         * freedval256 is fr_val biased by +shift into the u8 domain (same bias
         * temp[] carries): fr_val==w_match (GENOMIC/COLLAPSED) equals temp[0]
         * exactly, NEUTRAL (fr_val==0) scores the conversion as 0 after unbiasing.
         * When !HasFreed, all of this and the per-cell block below compile out
         * (identical codegen to today). */
        /* Free a SYMMETRIC PAIR of cells (collapsed bisulfite); GENOMIC/NEUTRAL set
         * the mirror == primary so the second blend is idempotent. Both cells score
         * the same fr_val, so one freedval256 covers the folded target below. */
        __m256i freedval256, active_frread;
        if (HasFreed && !AddC) {
            freedval256 = _mm256_set1_epi8((char)(Sgn ? fr_val : fr_val + shift));
            /* Cpg: freed only where the raw byte is the label fr_ref + 4. */
            const int lab_ = Cpg ? 4 : 0;
            const __m256i r_ = Cpg ? s1r : s1;
            __m256i rowfreed  = _mm256_cmpeq_epi8(r_, _mm256_set1_epi8((char)(fr_ref + lab_)));
            __m256i rowfreed2 = _mm256_cmpeq_epi8(r_, _mm256_set1_epi8((char)(fr_ref2 + lab_)));
            /* One per-lane freed target: fr_read where ref==fr_ref, fr_read2 where
             * ref==fr_ref2, else FREED_INACTIVE8 (no s2 value — 0-3/5/8 or the
             * 0xFF pad — ever equals it). The two ref tests are mutually exclusive.
             * Collapses the per-cell freed path to one cmpeq + one blendv (see
             * NEON variant). */
            active_frread = avx2_blendv_u8(rowfreed2, _mm256_set1_epi8((char)fr_read2),
                                           _mm256_set1_epi8((char)FREED_INACTIVE8));
            active_frread = avx2_blendv_u8(rowfreed,  _mm256_set1_epi8((char)fr_read),
                                           active_frread);
        }

#define KSWV_AVX2_U8_CELL(NEED_DUMMY) \
{ \
            __m256i h00 = _mm256_loadu_si256((const __m256i*)(H0 + j * SIMD_WIDTH8)); \
            __m256i s2  = _mm256_loadu_si256((const __m256i*)(seq2SoA + j * SIMD_WIDTH8)); \
            __m256i f11 = _mm256_loadu_si256((const __m256i*)(F + (j + 1) * SIMD_WIDTH8)); \
 \
            __m256i xor_val = KSWV_X86_U8_IDX256(s1, s2); \
            __m256i sbt     = _mm256_shuffle_epi8(permSft, xor_val); \
 \
            if (NEED_DUMMY) { \
                __m256i cmpq = _mm256_cmpeq_epi8(s2, qpad_vec); \
                sbt = avx2_blendv_u8(cmpq, sft_vec, sbt); \
            } \
 \
            /* Apply the freed-cell override: force the biased freed score \
             * (fr_val + shift) where this column's read base equals the row's \
             * active freed base (active_frread, built once per row above). One \
             * cmpeq + one blendv; FREED_INACTIVE8 lanes never match any s2 value \
             * (0-3/5/6/8 or the 0xFF pad) so they pass through. */ \
            if (HasFreed && !AddC) { \
                sbt = _mm256_blendv_epi8(sbt, freedval256, \
                                         _mm256_cmpeq_epi8(s2, active_frread)); \
            } \
 \
            /* High bit of (s1 | s2) indicates boundary (padding 0xFF). \
             * Sign compare against zero gives 0xFF wherever high bit is \
             * set in the u8 byte. NB: the jsplit-bounded hoist that NEON and \
             * AVX-512 use below their group's first padded query column \
             * regresses here — AVX2's 16-register file spills once the mask is \
             * loop-invariant (however computed), so this tier keeps the \
             * per-cell s1|s2 form over the whole row. Never hoist the s2 half \
             * away on any tier: query columns past a lane's quantum DO carry \
             * bit 7 (see the query-padding contract at the top of this file). */ \
            __m256i or_val      = _mm256_or_si256(s1, s2); \
            __m256i is_boundary = _mm256_cmpgt_epi8(zero_vec, or_val); \
 \
            __m256i m11 = _mm256_adds_epu8(h00, sbt); \
            m11 = avx2_blendv_u8(is_boundary, zero_vec, m11); \
            m11 = _mm256_subs_epu8(m11, sft_vec); \
 \
            __m256i h11 = _mm256_max_epu8(m11, e11); \
            h11 = _mm256_max_epu8(h11, f11); \
 \
            /* Row max only; the query-end column is recovered after the row. \
             * See the rescan below kswv_neon_u8_impl's equivalent. */ \
            imax_vec = _mm256_max_epu8(imax_vec, h11); \
 \
            __m256i gapE = _mm256_subs_epu8(h11, oe_ins_vec); \
            e11 = _mm256_subs_epu8(e11, e_ins_vec); \
            e11 = _mm256_max_epu8(gapE, e11); \
 \
            __m256i gapD = _mm256_subs_epu8(h11, oe_del_vec); \
            __m256i f21  = _mm256_subs_epu8(f11, e_del_vec); \
            f21 = _mm256_max_epu8(gapD, f21); \
 \
            _mm256_storeu_si256((__m256i*)(H1 + (j + 1) * SIMD_WIDTH8), h11); \
            _mm256_storeu_si256((__m256i*)(F  + (j + 1) * SIMD_WIDTH8), f21); \
            if (j == qeNext) { \
                _mm256_store_si256((__m256i*)(blockMax + qeBlk * SIMD_WIDTH8), imax_vec); \
                qeBlk++; qeNext += QE_BLK; \
            } \
}
        /* FScan twin of KSWV_AVX2_U8_CELL: G = max(m11, f11), H = max(G, e11),
         * one T = sat(G - oe) opening both gaps, row max over G. The original
         * opens BOTH gaps from H, so beyond the NEON cell's E -> F transition
         * it also opens E from e11 itself -- sat(e11 - oe) -- which
         * sat(e11 - e_ins) already dominates (oe >= e_ins): e' is unchanged
         * and f' loses only E -> F. Byte-identical by the argument at
         * KSWV_NEON_U8_CELL_PAIR_FS; the cell's 9 max/subtract ops become 8,
         * and the OR + compare of the boundary mask go (see below).
         *
         * Only the query half of the boundary mask survives, from jsplit on.
         * The reference half is dropped as argued in the note above
         * kswv_neon_u8: here pshufb returns 0 for the pad row's xor index
         * (bit 7 set), so m11 = sat(h00 - shift) <= h00, or h00 under the
         * X86_QPAD8 blend. The query half needs no compare: blendv keys on bit 7
         * of each mask byte, and bit 7 of s2 is set exactly on the 0xFF pad. */
#define KSWV_AVX2_U8_CELL_FS(NEED_DUMMY, APPLY_BND, PADC) \
{ \
            __m256i h00 = _mm256_loadu_si256((const __m256i*)(H0 + j * SIMD_WIDTH8)); \
            __m256i f11 = _mm256_loadu_si256((const __m256i*)(F + (j + 1) * SIMD_WIDTH8)); \
            __m256i m11; \
            if ((PADC) && Sgn) { \
                m11 = h00;   /* an all-pad column: see jzero above */ \
            } else { \
            __m256i s2  = _mm256_loadu_si256((const __m256i*)(seq2SoA + j * SIMD_WIDTH8)); \
            __m256i sbt = _mm256_shuffle_epi8(Sgn ? permS : permSft, KSWV_X86_U8_IDX256(s1, s2)); \
            if (NEED_DUMMY) { \
                const __m256i qp = _mm256_cmpeq_epi8(s2, qpad_vec); \
                sbt = Sgn ? _mm256_andnot_si256(qp, sbt) : avx2_blendv_u8(qp, sft_vec, sbt); \
            } \
            if (HasFreed && !AddC) \
                sbt = _mm256_blendv_epi8(sbt, freedval256, \
                                         _mm256_cmpeq_epi8(s2, active_frread)); \
            if (Sgn) { \
                m11 = _mm256_adds_epi8(h00, sbt); \
                if (APPLY_BND) m11 = _mm256_blendv_epi8(m11, sb_vec, s2); \
            } else { \
                m11 = _mm256_adds_epu8(h00, sbt); \
                if (APPLY_BND) m11 = _mm256_blendv_epi8(m11, zero_vec, s2); \
                m11 = _mm256_subs_epu8(m11, sft_vec); \
            } \
            } \
            const __m256i g = Sgn ? _mm256_max_epi8(m11, f11) : _mm256_max_epu8(m11, f11); \
            const __m256i t = Sgn ? _mm256_subs_epi8(g, oe_vec) : _mm256_subs_epu8(g, oe_vec); \
            const __m256i h11 = Sgn ? _mm256_max_epi8(g, e11) : _mm256_max_epu8(g, e11); \
            imax_vec = Sgn ? _mm256_max_epi8(imax_vec, g) : _mm256_max_epu8(imax_vec, g); \
            e11 = Sgn ? _mm256_max_epi8(t, _mm256_subs_epi8(e11, e_ins_vec)) \
                      : _mm256_max_epu8(t, _mm256_subs_epu8(e11, e_ins_vec)); \
            _mm256_storeu_si256((__m256i*)(H1 + (j + 1) * SIMD_WIDTH8), h11); \
            _mm256_storeu_si256((__m256i*)(F  + (j + 1) * SIMD_WIDTH8), Sgn \
                                ? _mm256_max_epi8(t, _mm256_subs_epi8(f11, e_del_vec)) \
                                : _mm256_max_epu8(t, _mm256_subs_epu8(f11, e_del_vec))); \
            if (j == qeNext) { \
                _mm256_store_si256((__m256i*)(blockMax + qeBlk * SIMD_WIDTH8), imax_vec); \
                qeBlk++; qeNext += QE_BLK; \
            } \
}
        int qeNext = QE_BLK - 1, qeBlk = 0;
        int j = 0;
        if (FScan) {
            for (; j < jdummy_fs; j++) KSWV_AVX2_U8_CELL_FS(false, false, false)
            for (; j < jzero; j++)     KSWV_AVX2_U8_CELL_FS(true, false, false)
            for (; j < jsplit; j++)    KSWV_AVX2_U8_CELL_FS(true, false, true)
            for (; j < ncol; j++)      KSWV_AVX2_U8_CELL_FS(true, true, false)
        } else {
            for (; j < jdummy_a2; j++) KSWV_AVX2_U8_CELL(false)
            for (; j < ncol; j++)      KSWV_AVX2_U8_CELL(true)
        }
#undef KSWV_AVX2_U8_CELL_FS
#undef KSWV_AVX2_U8_CELL

        KSWV256_U8_EPILOGUE(i, imax_vec, blockMax, H1, 1)
        if (exit0 == 0) { limit = i++; break; }

        uint8_t *S = H1; H1 = H0; H0 = S;
        i++;
    }
#undef KSWV256_U8_EPILOGUE
#undef KSWV_X86_U8_IDX256

    /* Guard on i > 0: when every pair in the batch has len1 == 0, nrow
     * is 0, the DP loop never runs, and `i - 1` underflows into the
     * rowMax allocation prefix. See issue 38 / upstream PR 289. */
    if (i > 0) {
        _mm256_storeu_si256((__m256i*)(rowMax + (i - 1) * SIMD_WIDTH8), pimax_vec);
    }

    /* Extract results. */
    uint8_t score[SIMD_WIDTH8] __attribute__((aligned(64)));
    int16_t te1[SIMD_WIDTH8]    __attribute__((aligned(64)));
    uint8_t qe[SIMD_WIDTH8]     __attribute__((aligned(64)));

    _mm256_storeu_si256((__m256i*)score, gmax_vec);
    _mm256_storeu_si256((__m256i*)te1, te_vec_lo);        /* pairs 0..15 */
    _mm256_storeu_si256((__m256i*)(te1 + 16), te_vec_hi); /* pairs 16..31 */
    _mm256_storeu_si256((__m256i*)qe, qe_vec);

    int live = 0;
    for (int l = 0; l < SIMD_WIDTH8 && (po_ind + l) < numPairs; l++) {
        int ind = p[l].regid;
        const int te_l = kswv_te_row(te1[l]);   /* the te lane as a row, up to 65534 */
        if (phase) {
            if (aln[ind].score == score[l]) {
                aln[ind].tb = aln[ind].te - te_l;
                aln[ind].qb = aln[ind].qe - qe[l];
            }
        } else {
            aln[ind].score = score[l] + shift < 255 ? score[l] : 255;
            aln[ind].te = te_l;
            aln[ind].qe = qe[l];
            if (aln[ind].score != 255) { qe[l] = 1; live++; }
            else qe[l] = 0;
        }
    }

    if (phase) return 1;
    if (live == 0) {   /* see kswv_score2_none */
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH8);
        return 1;
    }

    /* Score2 and te2 computation.
     *
     * The SIMD dense-rowMax approach (max2 over every row outside the
     * primary region) diverges from scalar ksw_u8 on plateaus: scalar
     * collapses consecutive rows >= minsc into a single b[] entry
     * anchored at the max-score row, so a plateau straddling the primary
     * region boundary (anchor inside, later rows outside) is excluded
     * entirely. Dense rowMax would otherwise pull partial-plateau rows
     * in and inflate `sub`. Emulate scalar exactly, per lane, on the
     * precomputed rowMax, visiting only the rows a per-lane bitmap marks
     * as at or above minsc (kswv_score2.h). */
    int qmax = this->g_qmax;
    if (qmax <= 0) {   /* see kswv_score2_none */
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH8);
        return 1;
    }
    /* rowMax entries produced: i == limit on normal completion, and
     * i == limit + 1 after early exit (limit = i++ stores old i). Using i
     * directly gives a single expression that covers both exit paths and
     * includes the terminating row stored at rowMax[limit]. */
    const int processed_rows = i;

    /* Rows at or above each lane's minsc, eight per byte, so each lane's scan
     * below visits only its candidate rows (see kswv_score2.h). */
    uint8_t *score2Bits = score2Bits8
        + (size_t)tid * SIMD_WIDTH8 * kswv_score2_bits_blocks(this->maxRefLen);
    if (minsc_msk_a) {   /* no lane runs the scan otherwise */
        if (rescue_score2_bits_enabled())
            kswv_score2_row_bits_u8<SIMD_WIDTH8>(rowMax, processed_rows, minsc, score2Bits);
        else
            kswv_score2_row_bits_all<SIMD_WIDTH8>(processed_rows, score2Bits);
    }

    for (int l = 0; l < SIMD_WIDTH8 && (po_ind + l) < numPairs; l++) {
        int ind = p[l].regid;
        /* Match scalar ksw_u8: when KSW_XSUBO is absent, minsc = 0x10000
         * so the b[] list never starts and score2/te2 stay at -1.
         * minsc_msk_a tracks lanes with KSW_XSUBO set; lanes not in the
         * mask have minsc[l] zero-initialized and must skip the scan. */
        if (!qe[l] || !(minsc_msk_a & (1u << l))) {
            aln[ind].score2 = -1;
            aln[ind].te2    = -1;
            continue;
        }

        const int len1_l = (int)p[l].len1;
        const int nrows  = processed_rows < len1_l ? processed_rows : len1_l;
        /* The exclusion zone around the best row, in int as ksw_align2 keeps it. */
        const int te_l = kswv_te_row(te1[l]);
        const int val  = (score[l] + qmax - 1) / qmax;
        int score2, te2;
        kswv_score2_scan_bits_u8<SIMD_WIDTH8>(rowMax, score2Bits, nrows, l, (int)minsc[l],
                                              te_l - val, te_l + val, &score2, &te2);
        aln[ind].score2 = score2;
        aln[ind].te2    = te2;
    }

    return 1;
}

void kswv::kswvBatchWrapper8_avx2(SeqPair *pairArray,
                                  uint8_t *seqBufRef,
                                  uint8_t *seqBufQer,
                                  kswr_t* aln,
                                  int32_t numPairs,
                                  uint16_t numThreads,
                                  int phase)
{
    uint8_t *seq1SoA = (uint8_t*)_mm_malloc(
        (size_t)this->maxRefLen * SIMD_WIDTH8 * numThreads * sizeof(uint8_t), 128);
    uint8_t *seq2SoA_raw = (uint8_t*)_mm_malloc(
        (size_t)this->maxQerLen * SIMD_WIDTH8 * numThreads * sizeof(uint8_t)
        + KSWV_QUERY_SOA_SLACK, 128);
    xassert(seq1SoA != NULL, "out of memory: seq1SoA");
    xassert(seq2SoA_raw != NULL, "out of memory: seq2SoA");
    uint8_t *seq2SoA = kswv_query_soa_place(seq2SoA_raw, F16);

    int32_t roundNumPairs = ((numPairs + SIMD_WIDTH8 - 1) / SIMD_WIDTH8) * SIMD_WIDTH8;
    for (int32_t ii = numPairs; ii < roundNumPairs; ii++) {
        pairArray[ii].regid = ii;
        pairArray[ii].id    = ii;
        pairArray[ii].len1  = 0;
        pairArray[ii].len2  = 0;
        // The kernel's per-lane loop reads idr/idq/h0 for every lane up to
        // SIMD_WIDTH, so it reads these padded lanes too; zero them (as id/len1/
        // len2 above) to keep those reads well-defined. Padded lanes join the SIMD
        // batch (and its cross-lane reductions), but the caller reads results back
        // only for real lanes and whole-aligner output is byte-identical (validated).
        pairArray[ii].idr = 0;
        pairArray[ii].idq = 0;
        pairArray[ii].h0 = 0;
    }

    uint16_t tid = 0;
    uint8_t *mySeq1SoA = seq1SoA + tid * this->maxRefLen * SIMD_WIDTH8;
    uint8_t *mySeq2SoA = seq2SoA + tid * this->maxQerLen * SIMD_WIDTH8;

    for (int32_t i = 0; i < numPairs; i += SIMD_WIDTH8) {
        int maxLen1 = 0, maxLen2 = 0;

        /* Gather the group's lane geometry once, then build both SoA
         * buffers with the tiled transpose (x86_soa_pack). Reference: bases,
         * then 0xFF from len1 through row maxLen1 inclusive; the old
         * (seq1[k] == AMBIG_ ? AMBR : seq1[k]) remap was the identity
         * (AMBIG_ == AMBR == 4). Query: bases (AMBIG_ -> AMBQ), X86_QPAD8 on
         * [len2, quantum), 0xFF from the quantum through column maxLen2
         * inclusive -- byte-for-byte what the per-lane loops wrote. */
        const uint8_t *seq1p[SIMD_WIDTH8], *seq2p[SIMD_WIDTH8];
        int len1a[SIMD_WIDTH8], len2a[SIMD_WIDTH8], quant[SIMD_WIDTH8];
        for (int j = 0; j < SIMD_WIDTH8; j++) {
            const SeqPair &sp = pairArray[i + j];
            seq1p[j] = seqBufRef + sp.idr;
            seq2p[j] = seqBufQer + sp.idq;
            xassert(sp.len1 < this->maxRefLen, "kswv: reference length exceeds SoA capacity");
            xassert(sp.len2 < this->maxQerLen, "kswv: query length exceeds SoA capacity");
            len1a[j] = sp.len1;
            len2a[j] = sp.len2;
            quant[j] = query_quantum8(sp.len2);
            xassert(quant[j] < this->maxQerLen, "kswv: padded query quantum exceeds SoA capacity");
            if (maxLen1 < sp.len1) maxLen1 = sp.len1;
            if (maxLen2 < quant[j]) maxLen2 = quant[j];
        }
        xassert(maxLen1 <= KSWV_MAX_LEN1, "kswv: reference window exceeds the kernel's row limit");
        xassert(maxLen2 <= INT16_MAX, "kswv: padded query exceeds the kernel's column limit");
        x86_soa_pack<SIMD_WIDTH8>(mySeq1SoA, seq1p, len1a, len1a, maxLen1 + 1, 0xFF, 0xFF, false, AMBIG_, AMBR);
        x86_soa_pack<SIMD_WIDTH8>(mySeq2SoA, seq2p, len2a, quant, maxLen2 + 1, X86_QPAD8, 0xFF, true, AMBIG_, AMBQ);

        kswv256_u8(mySeq1SoA, mySeq2SoA,
                   maxLen1, (int16_t)maxLen2,
                   pairArray + i, aln, i, tid,
                   numPairs, phase);
    }

    _mm_free(seq1SoA);
    _mm_free(seq2SoA_raw);
}

void kswv::getScores8(SeqPair *pairArray,
                      uint8_t *seqBufRef,
                      uint8_t *seqBufQer,
                      kswr_t *aln,
                      int32_t numPairs,
                      uint16_t numThreads,
                      int phase)
{
    kswvBatchWrapper8_avx2(pairArray, seqBufRef, seqBufQer, aln,
                           numPairs, numThreads, phase);
}

/* AVX2 16-bit kswv kernel — 256-bit vectors, 16 int16 lanes per batch.
 *
 * Direct port of the corrected NEON kernel (kswv_neon_16 above). On AVX2,
 * SIMD_WIDTH16 == 16, so all 16 int16 lanes fit in a single __m256i —
 * unlike the 8-bit AVX2 kernel there is no _lo/_hi te split. The NEON
 * template is the mask-free idiom of choice here: where AVX-512's
 * kswv512_16 expresses the per-lane freeze/early-exit with __mmask32
 * registers, AVX2 has no mask registers, so the NEON full-lane-mask
 * (0xFFFF/0x0000) formulation maps over cleanly with blendv/andnot.
 *
 * Intrinsic translation notes (vs NEON kswv_neon_16):
 *   - 32-entry int8 score table → two 16-byte halves, each broadcast to
 *     256 bits, two _mm256_shuffle_epi8, blended by (xor >= 16). The low
 *     byte of each int16 lane carries the looked-up int8 score; it is
 *     sign-extended to int16 via slli(8)+srai(8).
 *   - is_boundary (high bit of s1|s2) → _mm256_srai_epi16(or_val, 15),
 *     which yields 0xFFFF wherever the MSB is set, 0x0000 otherwise.
 *   - vbslq_s16(mask, a, b) → avx2_blendv_u8(mask, a, b) (byte-granular
 *     blend is exact because every mask lane is uniform 0xFFFF / 0x0000).
 *   - vbicq_u16(a, b) → _mm256_andnot_si256(b, a).
 *   - frozen_bits: extract the two 128-bit halves, _mm_packs_epi16 them
 *     to bytes (0xFFFF→0xFF, 0x0000→0x00), then _mm_movemask_epi8 — bit l
 *     == lane l. NB: the 128-bit packs on extracted halves is required;
 *     _mm256_packs_epi16 would lane-cross and scramble lane→bit order.
 */
/* Thin dispatcher: see kswv256_u8 above. FScan's gap costs are checked
 * against the int16 lane (fscan_scoring_ok). */
int kswv::kswv256_16(int16_t seq1SoA[],
                     int16_t seq2SoA[],
                     int32_t nrow,
                     int16_t ncol,
                     SeqPair *p,
                     kswr_t *aln,
                     int po_ind,
                     uint16_t tid,
                     int32_t numPairs,
                     int phase)
{
    const bool fscan = rescue_fscan_enabled() &&
        fscan_scoring_ok(this->o_del, this->e_del, this->o_ins, this->e_ins, INT16_MAX);
#define KSWV256_16_DISPATCH(HF, CG, FS)                                         \
    kswv256_16_impl<HF, CG, FS>(seq1SoA, seq2SoA, nrow, ncol, p, aln,           \
                                po_ind, tid, numPairs, phase)
    /* Cpg (--meth-context cpg) is a HasFreed arm only. */
    if (has_freed && cpg)
        return fscan ? KSWV256_16_DISPATCH(true, true, true) : KSWV256_16_DISPATCH(true, true, false);
    if (has_freed)
        return fscan ? KSWV256_16_DISPATCH(true, false, true) : KSWV256_16_DISPATCH(true, false, false);
    return fscan ? KSWV256_16_DISPATCH(false, false, true) : KSWV256_16_DISPATCH(false, false, false);
#undef KSWV256_16_DISPATCH
}

template<bool HasFreed, bool Cpg, bool FScan>
int kswv::kswv256_16_impl(int16_t seq1SoA[],
                     int16_t seq2SoA[],
                     int32_t nrow,
                     int16_t ncol,
                     SeqPair *p,
                     kswr_t *aln,
                     int po_ind,
                     uint16_t tid,
                     int32_t numPairs,
                     int phase)
{
    int16_t minsc[SIMD_WIDTH16] __attribute__((aligned(64))) = {0};
    int16_t endsc[SIMD_WIDTH16] __attribute__((aligned(64))) = {0};

    const __m256i zero_vec = _mm256_setzero_si256();

    /* 32-entry int8 score table indexed by (s1 ^ s2) in [0..31]. Built
     * identically to the NEON kernel, including the query-tail DUMMY3
     * (=26) entries that must contribute 0. */
    int8_t temp8[32] __attribute__((aligned(16)));
    for (int i = 0; i < 32; i++) temp8[i] = this->w_ambig;
    temp8[0] = this->w_match;
    temp8[1] = temp8[2] = temp8[3] = this->w_mismatch;
    temp8[21] = 0;
    temp8[24] = temp8[25] = temp8[26] = temp8[27] = 0;

    __m256i permLo = _mm256_broadcastsi128_si256(
        _mm_loadu_si128((const __m128i*)temp8));
    __m256i permHi = _mm256_broadcastsi128_si256(
        _mm_loadu_si128((const __m128i*)(temp8 + 16)));
    const __m256i fifteen_vec = _mm256_set1_epi16(15);

    uint32_t minsc_msk_a = 0, endsc_msk_a = 0;
    for (int i = 0; i < SIMD_WIDTH16; i++) {
        int xtra = p[i].h0;
        int val  = (xtra & KSW_XSUBO) ? (xtra & 0xffff) : 0x10000;
        if (val <= SHRT_MAX) { minsc[i] = (int16_t)val; minsc_msk_a |= (1u << i); }
        val = (xtra & KSW_XSTOP) ? (xtra & 0xffff) : 0x10000;
        if (val <= SHRT_MAX) { endsc[i] = (int16_t)val; endsc_msk_a |= (1u << i); }
    }

    const __m256i endsc_vec  = _mm256_loadu_si256((const __m256i*)endsc);
    const __m256i e_del_vec  = _mm256_set1_epi16((int16_t)this->e_del);
    const __m256i oe_del_vec = _mm256_set1_epi16((int16_t)(this->o_del + this->e_del));
    const __m256i e_ins_vec  = _mm256_set1_epi16((int16_t)this->e_ins);
    const __m256i oe_ins_vec = _mm256_set1_epi16((int16_t)(this->o_ins + this->e_ins));
    /* FScan's one open-plus-extend constant (see kswv256_16). */
    const __m256i oe_vec     = oe_ins_vec;
    (void) oe_vec;

    /* FScan's mask-free column range: below jsplit, the first column any lane
     * pads with the 0xFFFF query sentinel, the query half of the boundary mask
     * -- the only half FScan keeps -- is dead. */
    const int jsplit = compute_jsplit(p, SIMD_WIDTH16, ncol, true);
    /* The lazy query-end rescan's order (BWA3_RESCUE_QE_REVSCAN; avx2_lazy_qe). */
    const bool qe_revscan = rescue_qe_revscan_enabled();

    __m256i gmax_vec   = zero_vec;
    __m256i te_vec     = _mm256_set1_epi16(-1);
    __m256i qe_vec     = zero_vec;
    __m256i frozen_vec = zero_vec;

    /* Only freeze lanes that actually set an endsc (KSW_XSTOP) target. */
    int16_t _has_endsc_arr[SIMD_WIDTH16] __attribute__((aligned(64)));
    for (int i = 0; i < SIMD_WIDTH16; i++)
        _has_endsc_arr[i] = (endsc_msk_a & (1u << i)) ? (int16_t)0xFFFF : (int16_t)0x0000;
    __m256i has_endsc_vec = _mm256_loadu_si256((const __m256i*)_has_endsc_arr);

    tid = 0;
    int16_t *H0     = H16_0    + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *H1     = H16_1    + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *F      = F16      + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *rowMax = rowMax16 + tid * SIMD_WIDTH16 * this->maxRefLen;

    /* Per-strip L1 prefetches, mirroring the AVX-512 and NEON 16-bit
     * kernels. F/H1/seq2SoA are loop-resident (T0/T1); seq1SoA is read
     * once per row (NTA). */
    _mm_prefetch((const char*) (F + SIMD_WIDTH16), _MM_HINT_T0);
    _mm_prefetch((const char*) seq2SoA, _MM_HINT_T0);
    _mm_prefetch((const char*) seq1SoA, _MM_HINT_NTA);
    _mm_prefetch((const char*) (H1 + SIMD_WIDTH16), _MM_HINT_T1);

    for (int i = 0; i <= ncol; i++) {
        _mm256_storeu_si256((__m256i*)(H0   + i * SIMD_WIDTH16), zero_vec);
        _mm256_storeu_si256((__m256i*)(F    + i * SIMD_WIDTH16), zero_vec);
    }
    _mm256_storeu_si256((__m256i*)H0, zero_vec);
    _mm256_storeu_si256((__m256i*)H1, zero_vec);

    __m256i pimax_vec = zero_vec;

    /* Lazy query end, as in the u8 kernels and the NEON 16-bit one-row sweep:
     * the running row max is checkpointed once per QE_BLK columns (prefix
     * maxima), and after the row the query end is recovered from the stored H
     * as min{ j : H[j] == rowmax }, scanning only the block(s) the checkpoints
     * say can hold it. That is the inline strict-greater argmax's column (both
     * are the first column reaching the row max; under FScan the prefix maxima
     * of G and H agree, see point 2 above KSWV_NEON_U8_CELL_PAIR_FS), so the
     * cell loses its compare, blend and column counter. */
    int16_t *blockMax = this->qeBlk16;
    const int16_t *colIdx = this->colIdx16;

    __m256i imax_vec;
    int i, limit = nrow;
    for (i = 0; i < nrow; i++) {
        __m256i e11 = zero_vec;
        /* Cpg: raw labelled byte for the freed lanes, decoded base for the cells. */
        const __m256i s1r = _mm256_loadu_si256((const __m256i*)(seq1SoA + i * SIMD_WIDTH16));
        __m256i s1  = Cpg ? avx2_cpg_decode_16(s1r) : s1r;
        imax_vec    = zero_vec;
        __m256i i_vec   = _mm256_set1_epi16((int16_t)i);

        /* Rank-1 freed-cell override (issue 173 + TAPS neutral), folded into ONE
         * per-row target base active_frread — the u16 analog of kswv256_u8_impl's
         * active_frread. A lane whose ref is fr_ref frees against fr_read, a lane
         * whose ref is fr_ref2 frees against fr_read2 (the two ref-side compares
         * are mutually exclusive), and every other lane gets a sentinel no real s2
         * ever equals. u16 s2 ∈ {0-3, AMBQ16=16, DUMMY3=26, 0xFFFF pad}, so FREED_INACTIVE16
         * is safe here. cmpeq_epi16 produces whole-int16 masks, so the byte-wise
         * blendv selects whole lanes correctly. The 16-bit kernel has NO shift bias
         * (m11 = h00 + sbt directly), so the freed value is just fr_val: fr_val ==
         * w_match (GENOMIC/COLLAPSED) equals temp8[0], NEUTRAL (fr_val==0) scores
         * the conversion as 0. !HasFreed → this and the per-cell block compile
         * out. */
        __m256i freedval256, active_frread;
        if (HasFreed) {
            freedval256 = _mm256_set1_epi16((int16_t)fr_val);
            const int lab_ = Cpg ? 4 : 0;   /* Cpg: the raw byte against fr_ref + 4 */
            const __m256i r_ = Cpg ? s1r : s1;
            __m256i rowfreed  = _mm256_cmpeq_epi16(r_, _mm256_set1_epi16((int16_t)(fr_ref + lab_)));
            __m256i rowfreed2 = _mm256_cmpeq_epi16(r_, _mm256_set1_epi16((int16_t)(fr_ref2 + lab_)));
            active_frread = _mm256_blendv_epi8(_mm256_set1_epi16((int16_t)FREED_INACTIVE16),
                                               _mm256_set1_epi16((int16_t)fr_read2), rowfreed2);
            active_frread = _mm256_blendv_epi8(active_frread,
                                               _mm256_set1_epi16((int16_t)fr_read), rowfreed);
        }

        /* FScan twin of the cell below: G = max(m11, f11, 0), H = max(G, e11),
         * one T = G - oe opening both gaps, row max and strict-greater argmax
         * over G. Byte-identical by the int16 argument at KSWV_NEON_16_CELL_FS;
         * as in the u8 AVX2 cell, this body also opened E from e11 itself,
         * which e11 - e_ins dominates. Only the query half of the boundary
         * mask survives, from jsplit on; the reference half is dropped as in
         * the note above kswv_neon_u8 -- a pad row's xor has bit 7 set in its
         * low byte, so both shuffles return 0, sbt = 0 and m11 = h00. */
#define KSWV_AVX2_16_CELL_FS(APPLY_BND)                                          \
        {                                                                        \
            __m256i h00 = _mm256_loadu_si256((const __m256i*)(H0 + j * SIMD_WIDTH16)); \
            __m256i s2  = _mm256_loadu_si256((const __m256i*)(seq2SoA + j * SIMD_WIDTH16)); \
            __m256i f11 = _mm256_loadu_si256((const __m256i*)(F + (j + 1) * SIMD_WIDTH16)); \
            __m256i xor_val = _mm256_xor_si256(s1, s2);                          \
            __m256i sbt_b   = _mm256_blendv_epi8(_mm256_shuffle_epi8(permLo, xor_val), \
                                                 _mm256_shuffle_epi8(permHi, xor_val), \
                                                 _mm256_cmpgt_epi16(xor_val, fifteen_vec)); \
            __m256i sbt     = _mm256_srai_epi16(_mm256_slli_epi16(sbt_b, 8), 8); \
            if (HasFreed)                                                        \
                sbt = _mm256_blendv_epi8(sbt, freedval256, _mm256_cmpeq_epi16(s2, active_frread)); \
            __m256i m11 = _mm256_add_epi16(h00, sbt);                            \
            if (APPLY_BND) m11 = _mm256_andnot_si256(_mm256_srai_epi16(s2, 15), m11); \
            const __m256i g = _mm256_max_epi16(_mm256_max_epi16(m11, f11), zero_vec); \
            const __m256i t = _mm256_sub_epi16(g, oe_vec);                       \
            const __m256i h11 = _mm256_max_epi16(g, e11);                        \
            imax_vec = _mm256_max_epi16(imax_vec, g);                            \
            e11 = _mm256_max_epi16(t, _mm256_sub_epi16(e11, e_ins_vec));         \
            _mm256_storeu_si256((__m256i*)(H1 + (j + 1) * SIMD_WIDTH16), h11);   \
            _mm256_storeu_si256((__m256i*)(F  + (j + 1) * SIMD_WIDTH16),         \
                                _mm256_max_epi16(t, _mm256_sub_epi16(f11, e_del_vec))); \
            if (j == qeNext) {                                                   \
                _mm256_store_si256((__m256i*)(blockMax + qeBlk * SIMD_WIDTH16), imax_vec); \
                qeBlk++; qeNext += QE_BLK;                                       \
            }                                                                    \
        }
        int qeNext = QE_BLK - 1, qeBlk = 0;
        if (FScan) {
            int j = 0;
            for (; j < jsplit; j++) KSWV_AVX2_16_CELL_FS(false)
            for (; j < ncol; j++)   KSWV_AVX2_16_CELL_FS(true)
        } else {
            for (int j = 0; j < ncol; j++) {
                __m256i h00 = _mm256_loadu_si256((const __m256i*)(H0 + j * SIMD_WIDTH16));
                __m256i s2  = _mm256_loadu_si256((const __m256i*)(seq2SoA + j * SIMD_WIDTH16));
                __m256i f11 = _mm256_loadu_si256((const __m256i*)(F + (j + 1) * SIMD_WIDTH16));

                /* 32-entry table lookup (see header comment). The low byte of
                 * each int16 lane is the score; sign-extend it to int16. */
                __m256i xor_val = _mm256_xor_si256(s1, s2);
                __m256i sbt_lo  = _mm256_shuffle_epi8(permLo, xor_val);
                __m256i sbt_hi  = _mm256_shuffle_epi8(permHi, xor_val);
                __m256i hi_sel  = _mm256_cmpgt_epi16(xor_val, fifteen_vec);
                __m256i sbt_b   = _mm256_blendv_epi8(sbt_lo, sbt_hi, hi_sel);
                __m256i sbt     = _mm256_srai_epi16(_mm256_slli_epi16(sbt_b, 8), 8);

                /* Rank-1 freed-cell override (issue 173 + TAPS neutral): force the
                 * freed score where this column's read base equals the row's active
                 * freed base (built once per row in active_frread above). One cmpeq +
                 * one blendv; FREED_INACTIVE16 lanes never match a real s2 so they
                 * pass through. cmpeq_epi16 gives whole-int16 masks, so the byte-wise
                 * blendv is lane-correct. */
                if (HasFreed) {
                    sbt = _mm256_blendv_epi8(sbt, freedval256, _mm256_cmpeq_epi16(s2, active_frread));
                }

                /* Boundary: high bit set in (s1 | s2) marks padding (0xFFFF). */
                __m256i or_val      = _mm256_or_si256(s1, s2);
                __m256i is_boundary = _mm256_srai_epi16(or_val, 15);

                __m256i m11 = _mm256_add_epi16(h00, sbt);
                /* Zero m11 on padding lanes. is_boundary is full-width (0x0000/
                 * 0xFFFF per lane), so andnot(is_boundary, m11) is byte-identical to
                 * blendv(m11, 0, is_boundary) but cheaper here: on this 16-bit kernel
                 * andnot lets clang-19 pick a tighter register allocation, measured
                 * at +8-10% on Intel Sapphire Rapids and neutral on AMD Zen3, avx2
                 * tier (issue #380). NB: the 8-bit twin at the top of this file keeps
                 * blendv on purpose — there andnot perturbs regalloc the other way
                 * and regresses ~2-3% on both vendors. */
                m11 = _mm256_andnot_si256(is_boundary, m11);

                __m256i h11 = _mm256_max_epi16(m11, e11);
                h11 = _mm256_max_epi16(h11, f11);
                h11 = _mm256_max_epi16(h11, zero_vec);

                imax_vec = _mm256_max_epi16(imax_vec, h11);

                __m256i gapE = _mm256_sub_epi16(h11, oe_ins_vec);
                e11 = _mm256_sub_epi16(e11, e_ins_vec);
                e11 = _mm256_max_epi16(gapE, e11);

                __m256i gapD = _mm256_sub_epi16(h11, oe_del_vec);
                __m256i f21  = _mm256_sub_epi16(f11, e_del_vec);
                f21 = _mm256_max_epi16(gapD, f21);

                _mm256_storeu_si256((__m256i*)(H1 + (j + 1) * SIMD_WIDTH16), h11);
                _mm256_storeu_si256((__m256i*)(F  + (j + 1) * SIMD_WIDTH16), f21);
                if (j == qeNext) {
                    _mm256_store_si256((__m256i*)(blockMax + qeBlk * SIMD_WIDTH16), imax_vec);
                    qeBlk++; qeNext += QE_BLK;
                }
            }
        }
#undef KSWV_AVX2_16_CELL_FS

        /* Close the final (possibly partial) block. */
        _mm256_store_si256((__m256i*)(blockMax + ((ncol - 1) / QE_BLK) * SIMD_WIDTH16), imax_vec);

        /* Block I: write prior row's pimax to rowMax (plain store; the
         * score2 scan filters per lane, matching the NEON 16-bit kernel). */
        if (i > 0) {
            _mm256_storeu_si256((__m256i*)(rowMax + (i - 1) * SIMD_WIDTH16), pimax_vec);
        }
        pimax_vec = imax_vec;

        /* Block II: gmax / te / qe update with per-lane freeze mask. */
        __m256i cmp0        = avx2_cmpgt_s16(imax_vec, gmax_vec);
        __m256i cmp0_active = _mm256_andnot_si256(frozen_vec, cmp0);

        __m256i new_gmax = _mm256_max_epi16(gmax_vec, imax_vec);
        gmax_vec = avx2_blendv_u8(frozen_vec, gmax_vec, new_gmax);

        te_vec = avx2_blendv_u8(cmp0_active, i_vec, te_vec);

        /* Deferred query end (see blockMax above; avx2_lazy_qe). */
        const int active_msk = _mm256_movemask_epi8(cmp0_active);
        if (active_msk)
            qe_vec = avx2_blendv_u8(cmp0_active,
                                    avx2_lazy_qe<true>(blockMax, H1, colIdx, ncol, imax_vec, cmp0_active, active_msk, qe_revscan),
                                    qe_vec);

        /* Freeze newly endsc-qualifying lanes (has_endsc gate). */
        __m256i cmp_end  = avx2_cmpge_s16(gmax_vec, endsc_vec);
        __m256i just_hit = _mm256_and_si256(cmp_end, has_endsc_vec);
        frozen_vec = _mm256_or_si256(frozen_vec, just_hit);

        /* Collapse frozen_vec (lanes 0x0000/0xFFFF) to a 16-bit mask:
         * bit l set iff lane l hit its KSW_XSTOP target. 128-bit packs on
         * the extracted halves keeps bit l == lane l (a 256-bit packs
         * would lane-cross). */
        __m128i fr_lo = _mm256_extracti128_si256(frozen_vec, 0);
        __m128i fr_hi = _mm256_extracti128_si256(frozen_vec, 1);
        uint16_t frozen_bits =
            (uint16_t)_mm_movemask_epi8(_mm_packs_epi16(fr_lo, fr_hi));

        /* Early exit only when every KSW_XSTOP-carrying lane is done.
         * Non-XSTOP lanes never contribute to frozen_bits, so this matches
         * scalar ksw_i16 (no batched global exit). */
        if (endsc_msk_a != 0 && (frozen_bits & endsc_msk_a) == endsc_msk_a) {
            limit = i++;
            break;
        }

        int16_t *S = H1; H1 = H0; H0 = S;
    }

    /* Store final row's pimax. Guard on i > 0 for all-padding batches. */
    if (i > 0) {
        _mm256_storeu_si256((__m256i*)(rowMax + (i - 1) * SIMD_WIDTH16), pimax_vec);
    }

    /* Extract primary results. */
    int16_t score[SIMD_WIDTH16] __attribute__((aligned(64)));
    int16_t te1[SIMD_WIDTH16]   __attribute__((aligned(64)));
    int16_t qe[SIMD_WIDTH16]    __attribute__((aligned(64)));
    _mm256_storeu_si256((__m256i*)score, gmax_vec);
    _mm256_storeu_si256((__m256i*)te1,   te_vec);
    _mm256_storeu_si256((__m256i*)qe,    qe_vec);
    int te[SIMD_WIDTH16];   /* the te lanes as rows, up to 65534 */
    for (int l = 0; l < SIMD_WIDTH16; l++) te[l] = kswv_te_row(te1[l]);

    int live = 0;
    for (int l = 0; l < SIMD_WIDTH16 && (po_ind + l) < numPairs; l++) {
        int ind = p[l].regid;
        if (phase) {
            if (aln[ind].score == score[l]) {
                aln[ind].tb = aln[ind].te - te[l];
                aln[ind].qb = aln[ind].qe - qe[l];
            }
        } else {
            aln[ind].score = score[l];
            aln[ind].te    = te[l];
            aln[ind].qe    = qe[l];
            if (score[l] > 0) { qe[l] = 1; live++; } else qe[l] = 0;
        }
    }

    if (phase) return 1;
    if (live == 0) {   /* see kswv_score2_none */
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH16);
        return 1;
    }

    /* Score2 / te2 via per-lane scalar b[]-emulation over rowMax. Identical
     * semantics to the NEON 16-bit kernel; pure scalar, SIMD_WIDTH16 stride. */
    int qmax = this->g_qmax;
    if (qmax <= 0) {   /* see kswv_score2_none */
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH16);
        return 1;
    }
    int low[SIMD_WIDTH16]  __attribute__((aligned(64)));
    int high[SIMD_WIDTH16] __attribute__((aligned(64)));
    for (int j = 0; j < SIMD_WIDTH16; j++) {
        int val = (score[j] + qmax - 1) / qmax;
        low[j]  = te[j] - val;
        high[j] = te[j] + val;
    }

    const int processed_rows = i;

    for (int l = 0; l < SIMD_WIDTH16 && (po_ind + l) < numPairs; l++) {
        int ind = p[l].regid;
        if (!qe[l] || !(minsc_msk_a & (1u << l))) {
            aln[ind].score2 = -1;
            aln[ind].te2    = -1;
            continue;
        }

        int len1_l  = (int)p[l].len1;
        int low_l   = (int)low[l];
        int high_l  = (int)high[l];
        int minsc_l = (int)minsc[l];
        int score2  = -1;
        int te2     = -1;
        int b_score = -1;
        int b_pos   = -2;

        int nrows = processed_rows < len1_l ? processed_rows : len1_l;
        for (int i2 = 0; i2 < nrows; i2++) {
            int imax = (int)rowMax[i2 * SIMD_WIDTH16 + l];
            if (imax < minsc_l) continue;

            if (b_pos + 1 != i2) {
                if (b_pos >= 0 &&
                    (b_pos < low_l || b_pos > high_l) &&
                    b_score > score2) {
                    score2 = b_score;
                    te2    = b_pos;
                }
                b_score = imax;
                b_pos   = i2;
            } else if (b_score < imax) {
                b_score = imax;
                b_pos   = i2;
            }
        }

        if (b_pos >= 0 &&
            (b_pos < low_l || b_pos > high_l) &&
            b_score > score2) {
            score2 = b_score;
            te2    = b_pos;
        }

        aln[ind].score2 = score2;
        aln[ind].te2    = te2;
    }

    return 1;
}

void kswv::kswvBatchWrapper16_avx2(SeqPair *pairArray,
                                   uint8_t *seqBufRef,
                                   uint8_t *seqBufQer,
                                   kswr_t* aln,
                                   int32_t numPairs,
                                   uint16_t numThreads,
                                   int phase)
{
    int16_t *seq1SoA = (int16_t *)_mm_malloc(
        (size_t)this->maxRefLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 128);
    int16_t *seq2SoA = (int16_t *)_mm_malloc(
        (size_t)this->maxQerLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 128);
    xassert(seq1SoA != NULL, "out of memory: seq1SoA");
    xassert(seq2SoA != NULL, "out of memory: seq2SoA");

    int32_t roundNumPairs = ((numPairs + SIMD_WIDTH16 - 1) / SIMD_WIDTH16) * SIMD_WIDTH16;
    for (int32_t ii = numPairs; ii < roundNumPairs; ii++) {
        pairArray[ii].regid = ii;
        pairArray[ii].id    = ii;
        pairArray[ii].len1  = 0;
        pairArray[ii].len2  = 0;
        // The kernel's per-lane loop reads idr/idq/h0 for every lane up to
        // SIMD_WIDTH, so it reads these padded lanes too; zero them (as id/len1/
        // len2 above) to keep those reads well-defined. Padded lanes join the SIMD
        // batch (and its cross-lane reductions), but the caller reads results back
        // only for real lanes and whole-aligner output is byte-identical (validated).
        pairArray[ii].idr = 0;
        pairArray[ii].idq = 0;
        pairArray[ii].h0 = 0;
    }

    uint16_t tid = 0;
    int16_t *mySeq1SoA = seq1SoA + tid * this->maxRefLen * SIMD_WIDTH16;
    int16_t *mySeq2SoA = seq2SoA + tid * this->maxQerLen * SIMD_WIDTH16;

    for (int32_t i = 0; i < numPairs; i += SIMD_WIDTH16) {
        int maxLen1 = 0, maxLen2 = 0;

        /* Gather the group's lane geometry once, then build both int16 SoA
         * buffers with the tiled transpose (x86_soa_pack_u16). Reference: bases
         * (N: 4 -> AMBR16) then 0xFFFF from len1 through row maxLen1 inclusive.
         * Query: bases (N: 4 -> AMBQ16), DUMMY3 on [len2, quantum), 0xFFFF
         * from the quantum through column maxLen2 inclusive. */
        const uint8_t *seq1p[SIMD_WIDTH16], *seq2p[SIMD_WIDTH16];
        int len1a[SIMD_WIDTH16], len2a[SIMD_WIDTH16], quant[SIMD_WIDTH16];
        for (int j = 0; j < SIMD_WIDTH16; j++) {
            const SeqPair &sp = pairArray[i + j];
            seq1p[j] = seqBufRef + sp.idr;
            seq2p[j] = seqBufQer + sp.idq;
            xassert(sp.len1 < this->maxRefLen,
                    "kswv: reference length exceeds SoA capacity");
            xassert(sp.len2 < this->maxQerLen,
                    "kswv: query length exceeds SoA capacity");
            len1a[j] = sp.len1;
            len2a[j] = sp.len2;
            quant[j] = query_quantum16(sp.len2);
            xassert(quant[j] < this->maxQerLen,
                    "kswv: padded query quantum exceeds SoA capacity");
            if (maxLen1 < sp.len1) maxLen1 = sp.len1;
            if (maxLen2 < quant[j]) maxLen2 = quant[j];
        }
        xassert(maxLen1 <= KSWV_MAX_LEN1, "kswv: reference window exceeds the kernel's row limit");
        xassert(maxLen2 <= INT16_MAX, "kswv: padded query exceeds the kernel's column limit");
        x86_soa_pack_u16<SIMD_WIDTH16>((uint16_t *)mySeq1SoA, seq1p, len1a, len1a, maxLen1 + 1, 0xFFFF, 0xFFFF, AMBIG_, AMBR16);
        x86_soa_pack_u16<SIMD_WIDTH16>((uint16_t *)mySeq2SoA, seq2p, len2a, quant, maxLen2 + 1, DUMMY3, 0xFFFF, AMBIG_, AMBQ16);

        kswv256_16(mySeq1SoA, mySeq2SoA,
                   maxLen1, (int16_t)maxLen2,
                   pairArray + i, aln, i, tid,
                   numPairs, phase);
    }

    _mm_free(seq1SoA);
    _mm_free(seq2SoA);
}

void kswv::getScores16(SeqPair *pairArray,
                       uint8_t *seqBufRef,
                       uint8_t *seqBufQer,
                       kswr_t *aln,
                       int32_t numPairs,
                       uint16_t numThreads,
                       int phase)
{
    kswvBatchWrapper16_avx2(pairArray, seqBufRef, seqBufQer, aln,
                            numPairs, numThreads, phase);
}

#elif __AVX512BW__
/* AVX-512 Implementation for x86 */

/* One per-lane freed target for a reference row s1 (issue 173): fr_read where
 * ref == fr_ref, fr_read2 where ref == fr_ref2, else FREED_INACTIVE8 (no s2
 * value -- 0-3/5/8 or the 0xFF pad -- ever equals it). The two ref tests are
 * mutually exclusive; the cell then does a single cmpeq + blend. Shared by the
 * u8 kernel's one-row sweep and both rows of its two-row sweep. */
/* --meth-context cpg: a labelled reference byte (C5 = 5, G6 = 6) back to its
 * base code; every other packed code is unchanged. See kswv_cpg_decode_u8 in
 * the NEON section. */
static inline __m512i kswv512_cpg_decode_u8(__m512i s1)
{
    const __mmask64 lab = _mm512_cmple_epu8_mask(_mm512_sub_epi8(s1, _mm512_set1_epi8(5)),
                                                 _mm512_set1_epi8(1));
    return _mm512_mask_sub_epi8(s1, lab, s1, _mm512_set1_epi8(4));
}
static inline __m512i kswv512_cpg_decode_16(__m512i s1)
{
    const __mmask32 lab = _mm512_cmple_epu16_mask(_mm512_sub_epi16(s1, _mm512_set1_epi16(5)),
                                                  _mm512_set1_epi16(1));
    return _mm512_mask_sub_epi16(s1, lab, s1, _mm512_set1_epi16(4));
}

/* AddC (see kswv_freed_add_code): a reference row to its additive codes, once per
 * row; the 0xFF row pad is kept as it is. The pad rules are avx2_addc_recode's. */
static inline __m512i kswv512_addc_recode(__m512i s1, __m512i addc_row512)
{
    return _mm512_mask_blend_epi8(_mm512_movepi8_mask(s1),
                                  _mm512_shuffle_epi8(addc_row512, s1), s1);
}

static inline __m512i kswv512_freed_target8(__m512i s1, int8_t fr_ref, int8_t fr_read,
                                            int8_t fr_ref2, int8_t fr_read2)
{
    const __mmask64 rowfreed  = _mm512_cmpeq_epi8_mask(s1, _mm512_set1_epi8((char)fr_ref));
    const __mmask64 rowfreed2 = _mm512_cmpeq_epi8_mask(s1, _mm512_set1_epi8((char)fr_ref2));
    __m512i t = _mm512_mask_blend_epi8(rowfreed2, _mm512_set1_epi8((char)FREED_INACTIVE8),
                                       _mm512_set1_epi8((char)fr_read2));
    return _mm512_mask_blend_epi8(rowfreed, t, _mm512_set1_epi8((char)fr_read));
}

void kswv::getScores8(SeqPair *pairArray,
                      uint8_t *seqBufRef,
                      uint8_t *seqBufQer,
                      kswr_t* aln,                    
                      int32_t numPairs,
                      uint16_t numThreads,
                      int phase)
{
    kswvBatchWrapper8(pairArray, seqBufRef, seqBufQer, aln,
                      numPairs, numThreads, phase);
}

#define PFD_ 2
void kswv::kswvBatchWrapper8(SeqPair *pairArray,
                             uint8_t *seqBufRef,
                             uint8_t *seqBufQer,
                             kswr_t* aln,
                             int32_t numPairs,
                             uint16_t numThreads,
                             int phase)
{
    int64_t st1, st2, st3, st4, st5;
#if RDT
    st1 = __rdtsc();
#endif
    uint8_t *seq1SoA = NULL;
    seq1SoA = (uint8_t *)_mm_malloc(this->maxRefLen * SIMD_WIDTH8 * numThreads * sizeof(uint8_t), 64);
    
    uint8_t *seq2SoA_raw = (uint8_t *)_mm_malloc(this->maxQerLen * SIMD_WIDTH8 * numThreads * sizeof(uint8_t)
                                                 + KSWV_QUERY_SOA_SLACK, 64);
    
    xassert(seq1SoA != NULL, "out of memory: seq1SoA");
    xassert(seq2SoA_raw != NULL, "out of memory: seq2SoA");
    uint8_t *seq2SoA = kswv_query_soa_place(seq2SoA_raw, F16);

    int32_t ii;
    int32_t roundNumPairs = ((numPairs + SIMD_WIDTH8 - 1) / SIMD_WIDTH8 ) * SIMD_WIDTH8;
    // assert(roundNumPairs < BATCH_SIZE * SEEDS_PER_READ);
    for(ii = numPairs; ii < roundNumPairs; ii++)
    {
        pairArray[ii].regid = ii;
        pairArray[ii].id = ii;
        pairArray[ii].len1 = 0;
        pairArray[ii].len2 = 0;
        // The kernel's per-lane loop reads idr/idq/h0 for every lane up to
        // SIMD_WIDTH, so it reads these padded lanes too; zero them (as id/len1/
        // len2 above) to keep those reads well-defined. Padded lanes join the SIMD
        // batch (and its cross-lane reductions), but the caller reads results back
        // only for real lanes and whole-aligner output is byte-identical (validated).
        pairArray[ii].idr = 0;
        pairArray[ii].idq = 0;
        pairArray[ii].h0 = 0;
    }

#if RDT
    st2 = __rdtsc();
#endif
    
#if SORT_PAIRS     // disbaled in bwa-mem2 (only used in separate benchmark sw code)
    {
        // Sort the sequences according to decreasing order of lengths
        SeqPair *tempArray = (SeqPair *)_mm_malloc(SORT_BLOCK_SIZE * numThreads *
                                                   sizeof(SeqPair), 64);
        int16_t *hist = (int16_t *)_mm_malloc((this->maxQerLen + 32) * numThreads *
                                              sizeof(int16_t), 64);
        
        #pragma omp parallel num_threads(numThreads)
        {
            int32_t tid = omp_get_thread_num();
            SeqPair *myTempArray = tempArray + tid * SORT_BLOCK_SIZE;
            int16_t *myHist = hist + tid * (this->maxQerLen + 32);
            
            #pragma omp for
            for(ii = 0; ii < roundNumPairs; ii+=SORT_BLOCK_SIZE)
            {
                int32_t first, last;
                first = ii;
                last  = ii + SORT_BLOCK_SIZE;
                if(last > roundNumPairs) last = roundNumPairs;
                sortPairsLen(pairArray + first, last - first, myTempArray, myHist);
            }
        }
        _mm_free(hist);
    }
#endif

#if RDT
    st3 = __rdtsc();
#endif
    
    //#pragma omp parallel num_threads(numThreads)
    {
        int32_t i;
        // uint16_t tid = omp_get_thread_num();
        uint16_t tid = 0;   // forcing single thread
        uint8_t *mySeq1SoA = seq1SoA + tid * this->maxRefLen * SIMD_WIDTH8;
        uint8_t *mySeq2SoA = seq2SoA + tid * this->maxQerLen * SIMD_WIDTH8;
        uint8_t *seq1;
        uint8_t *seq2;
                
        int nstart = 0, nend = numPairs;
        
        // #pragma omp for schedule(dynamic, 128)
        for(i = nstart; i < nend; i+=SIMD_WIDTH8)
        {
            int32_t j, k;
            int maxLen1 = 0;
            int maxLen2 = 0;

            /* Gather the group's lane geometry once, then build both SoA
             * buffers with the tiled transpose (x86_soa_pack); see the AVX2
             * wrapper for the fill contract this reproduces byte-for-byte. */
            const uint8_t *seq1p[SIMD_WIDTH8], *seq2p[SIMD_WIDTH8];
            int len1a[SIMD_WIDTH8], len2a[SIMD_WIDTH8], quant[SIMD_WIDTH8];
            for(j = 0; j < SIMD_WIDTH8; j++)
            {
                const SeqPair &sp = pairArray[i + j];
#if MAINY
                seq1p[j] = seqBufRef + (int64_t)sp.id * this->maxRefLen;
                seq2p[j] = seqBufQer + (int64_t)sp.id * this->maxQerLen;
#else
                seq1p[j] = seqBufRef + sp.idr;
                seq2p[j] = seqBufQer + sp.idq;
#endif
                xassert(sp.len1 < this->maxRefLen, "kswv: reference length exceeds SoA capacity");
                xassert(sp.len2 < this->maxQerLen, "kswv: query length exceeds SoA capacity");
                len1a[j] = sp.len1;
                len2a[j] = sp.len2;
                quant[j] = query_quantum8(sp.len2);
                xassert(quant[j] < this->maxQerLen, "kswv: padded query quantum exceeds SoA capacity");
                if(maxLen1 < sp.len1) maxLen1 = sp.len1;
                if(maxLen2 < quant[j]) maxLen2 = quant[j];
            }
            xassert(maxLen1 <= KSWV_MAX_LEN1, "kswv: reference window exceeds the kernel's row limit");
            xassert(maxLen2 <= INT16_MAX, "kswv: padded query exceeds the kernel's column limit");
            x86_soa_pack<SIMD_WIDTH8>(mySeq1SoA, seq1p, len1a, len1a, maxLen1 + 1, 0xFF, 0xFF, false, AMBIG_, AMBR);
            x86_soa_pack<SIMD_WIDTH8>(mySeq2SoA, seq2p, len2a, quant, maxLen2 + 1, X86_QPAD8, 0xFF, true, AMBIG_, AMBQ);

            kswv512_u8(mySeq1SoA, mySeq2SoA,
                       maxLen1, maxLen2,
                       pairArray + i,
                       aln, i,
                       tid,
                       numPairs,
                       phase);
        }
    }

#if RDT 
    st4 = __rdtsc();
#endif
    
#if SORT_PAIRS     // disbaled in bwa-mem2 (only used in separate benchmark sw code)
    {
        // Sort the sequences according to increasing order of id
        #pragma omp parallel num_threads(numThreads)
        {
            int32_t tid = omp_get_thread_num();
            SeqPair *myTempArray = tempArray + tid * SORT_BLOCK_SIZE;
            
            #pragma omp for
            for(ii = 0; ii < roundNumPairs; ii+=SORT_BLOCK_SIZE)
            {
                int32_t first, last;
                first = ii;
                last  = ii + SORT_BLOCK_SIZE;
                if(last > roundNumPairs) last = roundNumPairs;
                sortPairsId(pairArray + first, first, last - first, myTempArray);
            }
        }
        _mm_free(tempArray);
    }
#endif

#if RDT
    st5 = __rdtsc();
    setupTicks = st2 - st1;
    sort1Ticks = st3 - st2;
    swTicks = st4 - st3;
    sort2Ticks = st5 - st4;
#endif
    
    // free mem
    _mm_free(seq1SoA);
    _mm_free(seq2SoA_raw);
    
    return;
}

/* Thin dispatcher: see kswv256_u8 / kswv_neon_u8. */
int kswv::kswv512_u8(uint8_t seq1SoA[],
                     uint8_t seq2SoA[],
                     int32_t nrow,
                     int16_t ncol,
                     SeqPair *p,
                     kswr_t *aln,
                     int po_ind,
                     uint16_t tid,
                     int32_t numPairs,
                     int phase)
{
    const bool fscan = rescue_fscan_enabled() &&
        fscan_scoring_ok(this->o_del, this->e_del, this->o_ins, this->e_ins, 255);
    const bool sgn = kswv_u8_signed_ok(fscan, this->o_ins, this->e_ins);   // as on AVX2
    /* The two-row sweep is an FScan body only; the original cell keeps one row. */
    const bool pair = fscan && rescue_rowpair_enabled();
#define KSWV512_U8_DISPATCH(HF, CG, AC, FS, SG, RP)                             \
    kswv512_u8_impl<HF, CG, AC, FS, SG, RP>(seq1SoA, seq2SoA, nrow, ncol, p,    \
                                            aln, po_ind, tid, numPairs, phase)
#define KSWV512_U8_DISPATCH_FS(HF, CG, AC, SG)                                  \
    (pair ? KSWV512_U8_DISPATCH(HF, CG, AC, true, SG, true)                     \
          : KSWV512_U8_DISPATCH(HF, CG, AC, true, SG, false))
    /* Cpg (--meth-context cpg) is a HasFreed arm only, and keeps the blend:
     * its seven reference codes have no additive code. */
    if (has_freed && cpg)
        return sgn ? KSWV512_U8_DISPATCH_FS(true, true, false, true)
             : fscan ? KSWV512_U8_DISPATCH_FS(true, true, false, false)
             : KSWV512_U8_DISPATCH(true, true, false, false, false, false);
    /* AddC: one add and one lookup per cell instead of the xor lookup plus the
     * freed-cell compare and blend (see kswv_freed_add_code), where
     * rescue_addc512_enabled says so: by default on AMD Zen 4 and Zen 5 only. */
    if (has_freed && addc && rescue_addc512_enabled())
        return sgn ? KSWV512_U8_DISPATCH_FS(true, false, true, true)
             : fscan ? KSWV512_U8_DISPATCH_FS(true, false, true, false)
             : KSWV512_U8_DISPATCH(true, false, true, false, false, false);
    if (has_freed)
        return sgn ? KSWV512_U8_DISPATCH_FS(true, false, false, true)
             : fscan ? KSWV512_U8_DISPATCH_FS(true, false, false, false)
             : KSWV512_U8_DISPATCH(true, false, false, false, false, false);
    return sgn ? KSWV512_U8_DISPATCH_FS(false, false, false, true)
         : fscan ? KSWV512_U8_DISPATCH_FS(false, false, false, false)
         : KSWV512_U8_DISPATCH(false, false, false, false, false, false);
#undef KSWV512_U8_DISPATCH_FS
#undef KSWV512_U8_DISPATCH
}

template<bool HasFreed, bool Cpg, bool AddC, bool FScan, bool Sgn, bool RowPair>
int kswv::kswv512_u8_impl(uint8_t seq1SoA[],
                     uint8_t seq2SoA[],
                     int32_t nrow,
                     int16_t ncol,
                     SeqPair *p,
                     kswr_t *aln,
                     int po_ind,
                     uint16_t tid,
                     int32_t numPairs,
                     int phase)
{
    int m_b, n_b;
    uint8_t minsc[SIMD_WIDTH8] __attribute__((aligned(64))) = {0};
    uint8_t endsc[SIMD_WIDTH8] __attribute__((aligned(64))) = {0};
    uint64_t *b;

    __m512i zero512 = _mm512_setzero_si512();

    /* Per-row running-max checkpoints; see kswv_neon_u8_impl. blockMax1 holds
     * row i+1's in the two-row sweep (row i and the one-row sweep use blockMax). */
    alignas(64) uint8_t blockMax[QE_MAXBLK * SIMD_WIDTH8];
    alignas(64) uint8_t blockMax1[QE_MAXBLK * SIMD_WIDTH8];
    (void) blockMax1;
    static_assert(!RowPair || FScan, "the two-row sweep is an FScan body");

    m_b = n_b = 0; b = 0;

    int8_t temp[SIMD_WIDTH8] __attribute((aligned(64))) = {0};

    uint8_t shift = 127, mdiff = 0, qmax_;
    mdiff = max_(this->w_match, (int8_t) this->w_mismatch);
    mdiff = max_(mdiff, (int8_t) this->w_ambig);
    shift = min_(this->w_match, (int8_t) this->w_mismatch);
    shift = min_((int8_t) shift, this->w_ambig);

    qmax_ = mdiff;
    shift = 256 - (uint8_t) shift;
    mdiff += shift;
    
    temp[0] = this->w_match;                                   // states: 1. matches
    temp[1] = temp[2] = temp[3] =  this->w_mismatch;           // 2. mis-matches
    temp[4] = temp[5] = temp[6] = temp[7] =  this->w_ambig;    // 3. beyond boundary
    temp[8] = temp[9] = temp[10] = temp[11] = this->w_ambig;   // 4. 0 - sse2 region
    temp[12] = this->w_ambig;                                  // 5. ambig
    /* AddC: the additive code's table, indexed by addc_row[s1] + s2 (see
     * kswv512_addc_recode); it holds fr_val in the freed cells, so no
     * per-cell blend runs. */
    if (AddC)
        for (int i = 0; i < 16; i++) temp[i] = this->addc_tbl[i];

    for (int i=0; i<16; i++) // for shuffle_epi8
        temp[i] += shift;

    int pos = 0;
    for (int i=16; i<SIMD_WIDTH8; i++) {
        temp[i] = temp[pos++];
        if (pos % 16 == 0) pos = 0;
    }
    
    __m512i permSft512 = _mm512_load_si512(temp);
    __m512i sft512 = _mm512_set1_epi8(shift);
    /* Sgn: the signed-domain FScan body (H, E and F as H - 128 in int8), argued at kswv256_u8_impl;
     * highbit512 (0x80) doubles as the domain's 0. Its table is the one above less its bias, entry
     * by entry (exact modulo 256, and every unbiased score fits a signed byte). */
    static_assert(!Sgn || FScan, "the signed-domain body is an FScan body");
    const __m512i permS512 = _mm512_sub_epi8(permSft512, sft512);
    (void) permS512;
    /* AddC: the per-row reference recode (kswv512_addc_recode). */
    const __m512i addc_row512 = _mm512_broadcast_i32x4(
        _mm_loadu_si128((const __m128i*)this->addc_row));
    (void) addc_row512;

    /* u8-tier saturation guard (see kswv_u8_saturation_guard). The u8 admission
     * bound keeps every admitted pair safe; this catches a violating param set
     * before it silently corrupts scores. */
    kswv_u8_saturation_guard(p, this->g_qmax, shift);
    __m512i cmax512 = _mm512_set1_epi8(255);
    
    // __m512i minsc512, endsc512;
    __mmask64 minsc_msk_a = 0x0000, endsc_msk_a = 0x0000;
    int val = 0;
    for (int i=0; i<SIMD_WIDTH8; i++)
    {
        int xtra = p[i].h0;
        val = (xtra & KSW_XSUBO)? xtra & 0xffff : 0x10000;
        if (val <= 255) {
            minsc[i] = val;
            minsc_msk_a |= (0x1L << i);
        }
        // msc_mask;
        val = (xtra & KSW_XSTOP)? xtra & 0xffff : 0x10000;
        if (val <= 255) {
            endsc[i] = val;
            endsc_msk_a |= (0x1L << i);
        }
    }

    __m512i minsc512 = _mm512_load_si512((__m512i*) minsc);
    __m512i endsc512 = _mm512_load_si512((__m512i*) endsc);
       
    __m512i mismatch512 = _mm512_set1_epi8(this->w_mismatch + shift);
    __m512i e_del512    = _mm512_set1_epi8(this->e_del);
    __m512i oe_del512   = _mm512_set1_epi8(this->o_del + this->e_del);
    __m512i e_ins512    = _mm512_set1_epi8(this->e_ins);
    __m512i oe_ins512   = _mm512_set1_epi8(this->o_ins + this->e_ins);
    /* FScan's one open-plus-extend constant (see kswv512_u8) and pad-bit test. */
    const __m512i oe512       = oe_ins512;
    const __m512i highbit512  = _mm512_set1_epi8((char)0x80);
    (void) oe512; (void) highbit512;
    __m512i qpad512     = _mm512_set1_epi8(X86_QPAD8); // query-tail pad code
    __m512i gmax512     = zero512; // exit1 = zero512;
    __m512i te512       = _mm512_set1_epi16(-1);  // changed to -1
    __m512i te512_      = _mm512_set1_epi16(-1);  // changed to -1
    
    __mmask64 exit0 = 0xFFFFFFFFFFFFFFFF;

    tid = 0;  // no threading for now !!
    uint8_t *H0     = H8_0 + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *H1     = H8_1 + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *F      = F8 + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *rowMax = rowMax8 + tid * SIMD_WIDTH8 * this->maxRefLen;

    // Mirror kswv512_16's per-strip prefetches (see kswv.cpp ~line 2547).
    // The 8-bit kernel was overlooked when those prefetches were added in
    // PR #58; without them the inner loop stalls on L1 misses for F/H1/seq
    // for the first several rows. Identical hint shape; load addresses
    // scaled to SIMD_WIDTH8 (64 bytes per row).
    _mm_prefetch((const char*) (F + SIMD_WIDTH8), _MM_HINT_T0);
    _mm_prefetch((const char*) seq2SoA, _MM_HINT_T1);
    _mm_prefetch((const char*) seq1SoA, _MM_HINT_NTA);
    _mm_prefetch((const char*) (H1 + SIMD_WIDTH8), _MM_HINT_T0);

    const __m512i h_zero = Sgn ? _mm512_set1_epi8((char)0x80) : zero512;   // the DP's 0
    for (int i=0; i <=ncol; i++)
    {
        _mm512_store_si512((__m512*) (H0 + i * SIMD_WIDTH8), h_zero);
        _mm512_store_si512((__m512*) (F + i * SIMD_WIDTH8), h_zero);
    }

    __m512i max512 = zero512, imax512, pimax512 = zero512;
    __mmask64 mask512 = 0x0000;
    __mmask64 minsc_msk = 0x0000;

    __m512i qe512 = _mm512_set1_epi8(0);
    _mm512_store_si512((__m512i *)(H0), h_zero);
    _mm512_store_si512((__m512i *)(H1), h_zero);

    /* First column any lane pads with the 0xFF query sentinel, i.e.
     * min(query_quantum8(len2)) over the group -- see the derivation in
     * kswv_neon_u8_impl. Below it the boundary mask reduces to the per-row
     * high_bit(s1); at and above it the full per-cell form is required. A
     * uniform-length group gets jsplit == ncol and never runs the per-cell
     * form -- common in phase 0, but see the phase-1 caveat on the NEON
     * derivation: len2 = qe + 1 makes phase-1 groups ragged regardless of input
     * lengths, so they do run it. (No minLen1 range here: unlike NEON's vbsl,
     * the AVX-512 blend is a masked move that costs the same whether or not the
     * mask is empty, so splitting the reference half out as well buys
     * nothing.) Taken over the real lanes only; real_msk keeps the dummy lanes
     * out of the gmax/te/qe update (see kswv_real_lanes). */
    const int nreal = kswv_real_lanes(po_ind, numPairs, SIMD_WIDTH8);
    const __mmask64 real_msk = nreal >= SIMD_WIDTH8 ? ~(__mmask64)0
                                                   : (((__mmask64)1 << nreal) - 1);
    const int jsplit = compute_jsplit(p, nreal, ncol, false);

    /* First column any lane can hold the X86_QPAD8 query pad, so the cmp+blend
     * for it can be elided below this. Same derivation and same byte-identity
     * argument as the NEON kernel above; clamped to jsplit because it only
     * subdivides the [0, jsplit) range. */
    const int jdummy = compute_jdummy(p, nreal, ncol, jsplit);

    /* All-pad columns (BWA3_RESCUE_PADCOLS, signed-domain FScan bodies only), as
     * in kswv_neon_u8_impl. From the group's longest query up to jsplit, every
     * real lane's query byte is X86_QPAD8: each is past its len2 and short of its
     * quantum. The NEED_DUMMY blend then sets the score to the domain's 0
     * (zero512 under Sgn) and _mm512_adds_epi8(h00, 0) == h00, so the cell's m11
     * is its diagonal as is: [jzero, jsplit) runs a cell with no xor, shuffle,
     * pad compare, blend or add (MAIN_SAM_CODE8_FS's PADC). The freed-cell
     * override never fires there: it compares s2 with a base code or
     * FREED_INACTIVE8, never X86_QPAD8. The FScan bodies apply no boundary mask
     * below jsplit, so nothing else differs. jsplit is taken over the real
     * lanes; a dummy tail lane's cells are never read (real_msk keeps it out of
     * gmax / te / qe, so it never exits either). A lane whose len2 is a multiple
     * of 16 pins jsplit to at most that len2, so the range is empty then. The
     * biased (!Sgn) body is excluded: its pad cell is subs(adds(h, shift),
     * shift), which is not h when h + shift saturates. jdummy <= jzero always
     * (jdummy is some real lane's len2 when below jsplit). 0 leaves the range
     * empty. */
    int jzero = jsplit;
    if (Sgn && FScan && rescue_padcols_enabled()) {
        int maxLen2 = 0;
        for (int l = 0; l < nreal; l++)
            if (p[l].len2 > maxLen2) maxLen2 = p[l].len2;
        jzero = maxLen2 < jsplit ? maxLen2 : jsplit;
        if (jzero < jdummy) jzero = jdummy;
    }
    /* The lazy query-end rescan's order (BWA3_RESCUE_QE_REVSCAN); see the
     * epilogue below. */
    const bool qe_revscan = rescue_qe_revscan_enabled();

    /* Per-row epilogue, shared by the one-row and two-row sweeps, in two parts.
     * KSWV512_U8_EPI_FOLD closes the final checkpoint block, runs Block I (the
     * lagged rowMax store), Block II (gmax, te) and the end-score / saturation
     * exit update, and returns the lanes the row improved (EPI_ACT). It threads
     * the cross-row state (pimax512, mask512, minsc_msk, gmax512, te, exit0),
     * so it MUST run once per row in ascending row order; the DP cells read none
     * of that state, which is what lets the two-row sweep compute both rows
     * first and then fold them back to back, byte-identical to the one-row loop.
     * KSWV512_U8_EPI_QE, the deferred query-end rescan, reads none of the folded
     * state either and writes only qe512, so the two-row sweep runs it after both
     * folds (see there). EPI_HBASE + j * SIMD_WIDTH8
     * holds the row's H at column j (H1 + SIMD_WIDTH8 for the one-row sweep and
     * a pair's row i+1, H0 for a pair's row i). The caller tests exit0. Besides its
 * arguments it reads and writes the enclosing kernel's per-batch state by name
 * (ncol, nblocks, h_zero, pimax512, mask512, minsc_msk, minsc512, gmax512, real_msk,
 * te512, te512_, qe512, exit0, rowMax, colIdx8, endsc512, cmax512, sft512,
 * zero512 and the Sgn template parameter). */
#define KSWV512_U8_EPI_FOLD(EPI_ROW, EPI_IMAX, EPI_BLOCKMAX, EPI_ACT)       \
    {                                                                       \
        const int __row = (EPI_ROW);                                        \
        __m512i __imax = (EPI_IMAX);                                        \
        uint8_t *const __bmax = (EPI_BLOCKMAX);                             \
        const __m512i __i512 = _mm512_set1_epi16((int16_t)__row);           \
        /* Close the final (possibly partial) block; see kswv_neon_u8_impl. */ \
        _mm512_store_si512((__m512i *)(__bmax + ((ncol - 1) / QE_BLK) * SIMD_WIDTH8), \
                           __imax);                                         \
        /* Sgn: the row max back to the unsigned domain; the rescan          \
         * (KSWV512_U8_EPI_QE) compares against the raw EPI_IMAX. */         \
        if (Sgn) __imax = _mm512_xor_si512(__imax, h_zero);                 \
                                                                            \
        /* Block I */                                                       \
        if (__row > 0)                                                      \
        {                                                                   \
            __mmask64 msk64 = _mm512_cmpgt_epu8_mask(__imax, pimax512);     \
            msk64 |= mask512;                                               \
            pimax512 = _mm512_mask_blend_epi8(msk64, pimax512, zero512);    \
            pimax512 = _mm512_mask_blend_epi8(minsc_msk, zero512, pimax512); \
            pimax512 = _mm512_mask_blend_epi8(exit0, zero512, pimax512);    \
                                                                            \
            _mm512_store_si512((__m512i *) (rowMax + (__row-1)*SIMD_WIDTH8), pimax512); \
            mask512 = ~msk64;                                               \
        }                                                                   \
        pimax512 = __imax;                                                  \
        minsc_msk = _mm512_cmpge_epu8_mask(__imax, minsc512);               \
        minsc_msk &= minsc_msk_a;                                           \
                                                                            \
        /* Block II: gmax, te */                                            \
        __mmask64 cmp0 = _mm512_cmpgt_epu8_mask(__imax, gmax512);           \
        cmp0 &= exit0 & real_msk;                                           \
        gmax512 = _mm512_mask_blend_epi8(cmp0, gmax512, __imax);            \
        te512 = _mm512_mask_blend_epi16((__mmask32)cmp0, te512, __i512);    \
        te512_ = _mm512_mask_blend_epi16((__mmask32) (cmp0 >> SIMD_WIDTH16), te512_, __i512); \
        (EPI_ACT) = cmp0;                                                   \
        cmp0 = _mm512_cmpge_epu8_mask(gmax512, endsc512);                   \
        cmp0 &= endsc_msk_a;                                                \
                                                                            \
        __m512i left512 = _mm512_adds_epu8(gmax512, sft512);                \
        __mmask64 cmp2 = _mm512_cmpge_epu8_mask(left512, cmax512);          \
                                                                            \
        exit0 = (~(cmp0 | cmp2)) & exit0;                                   \
    }

    /* The deferred query-end rescan of one row for the lanes in EPI_NEED, which
     * must be lanes the row improved (its EPI_ACT from KSWV512_U8_EPI_FOLD): reads
     * the row's checkpoints EPI_BLOCKMAX, its H at EPI_HBASE and its raw (Sgn:
     * signed-domain) row max EPI_IMAX, and blends qe512 for those lanes. */
#define KSWV512_U8_EPI_QE(EPI_IMAX, EPI_BLOCKMAX, EPI_HBASE, EPI_NEED)      \
    {                                                                       \
        const __m512i imax_h = (EPI_IMAX);                                  \
        const uint8_t *const __bmax = (EPI_BLOCKMAX);                       \
        const uint8_t *const __hbase = (EPI_HBASE);                         \
        const __mmask64 __need = (EPI_NEED);                                \
        /* Deferred query-end recovery over the QE_BLK checkpoints; see     \
         * kswv_neon_u8_impl for the derivation. `found` and the per-block  \
         * masks are k-regs here, so a block that holds no active lane's max \
         * costs one compare, one kandn and one kor. */                     \
        if (__need && qe_revscan)                                           \
        {                                                                   \
            /* Backward column rescan (BWA3_RESCUE_QE_REVSCAN; see the note \
             * above rescue_qe_revscan_enabled). Inside a block the columns are \
             * scanned last to first with a compare masked by `newly` and a \
             * merge-masked load of the column index: the last write leaves each \
             * such lane at its FIRST column holding the max, the forward scan's \
             * first hit, without its `got` mask. */                        \
            __m512i iqe512 = _mm512_set1_epi8(-1);                          \
            __mmask64 foundBlk = 0;                                         \
            const uint8_t *colIdx = this->colIdx8;                          \
            const int nblocks = (ncol + QE_BLK - 1) / QE_BLK;               \
            for (int b = 0; b < nblocks; b++) {                             \
                __mmask64 reached = _mm512_cmpeq_epu8_mask(                 \
                    _mm512_load_si512((__m512i *)(__bmax + b * SIMD_WIDTH8)), imax_h); \
                __mmask64 newly = reached & ~foundBlk & __need;             \
                foundBlk |= reached;                                        \
                if (newly) {                                                \
                    const int j0 = b * QE_BLK;                              \
                    const int j1 = (j0 + QE_BLK < ncol) ? (j0 + QE_BLK) : ncol; \
                    for (int j2 = j1 - 1; j2 >= j0; j2--) {                 \
                        const __mmask64 eq = _mm512_mask_cmpeq_epu8_mask(newly, \
                            _mm512_load_si512((__m512i *)(__hbase + j2 * SIMD_WIDTH8)), \
                            imax_h);                                        \
                        iqe512 = _mm512_mask_loadu_epi8(iqe512, eq,         \
                            (const void *)(colIdx + j2 * SIMD_WIDTH8));     \
                    }                                                       \
                }                                                           \
                if ((foundBlk & __need) == __need) break;                   \
            }                                                               \
            qe512 = _mm512_mask_blend_epi8(__need, qe512, iqe512);          \
        }                                                                   \
        else if (__need)                                                    \
        {                                                                   \
            __m512i iqe512 = _mm512_set1_epi8(-1);                          \
            __mmask64 foundBlk = 0;                                         \
            const uint8_t *colIdx = this->colIdx8;                          \
            const int nblocks = (ncol + QE_BLK - 1) / QE_BLK;               \
            for (int b = 0; b < nblocks; b++) {                             \
                __mmask64 reached = _mm512_cmpeq_epu8_mask(                 \
                    _mm512_load_si512((__m512i *)(__bmax + b * SIMD_WIDTH8)), imax_h); \
                __mmask64 newly = reached & ~foundBlk & __need;             \
                foundBlk |= reached;                                        \
                if (newly) {                                                \
                    const int j0 = b * QE_BLK;                              \
                    const int j1 = (j0 + QE_BLK < ncol) ? (j0 + QE_BLK) : ncol; \
                    __mmask64 got = 0;                                      \
                    for (int j2 = j0; j2 < j1; j2++) {                      \
                        __mmask64 eq = _mm512_cmpeq_epu8_mask(              \
                            _mm512_load_si512((__m512i *)(__hbase + j2 * SIMD_WIDTH8)), \
                            imax_h) & newly;                                \
                        iqe512 = _mm512_mask_blend_epi8(                    \
                            eq & ~got, iqe512,                              \
                            _mm512_loadu_si512((const __m512i *)(colIdx + j2 * SIMD_WIDTH8))); \
                        got |= eq;                                          \
                    }                                                       \
                }                                                           \
                if ((foundBlk & __need) == __need) break;                   \
            }                                                               \
            qe512 = _mm512_mask_blend_epi8(__need, qe512, iqe512);          \
        }                                                                   \
    }
    /* The whole epilogue of one row: fold, then its qe for every lane it
     * improved. */
#define KSWV512_U8_EPILOGUE(EPI_ROW, EPI_IMAX, EPI_BLOCKMAX, EPI_HBASE)     \
    {                                                                       \
        __mmask64 __act;                                                    \
        KSWV512_U8_EPI_FOLD(EPI_ROW, EPI_IMAX, EPI_BLOCKMAX, __act)         \
        KSWV512_U8_EPI_QE(EPI_IMAX, EPI_BLOCKMAX, EPI_HBASE, __act)         \
    }

    int i, limit = nrow;
    for (i=0; i < nrow; )
    {
        if (RowPair && i + 1 < nrow) {
            /* ---- Two target rows per column (the FScan cell only; the NEON
             * kernel's two-row form). Row i reads its diagonal from H0[j] and its
             * vertical gap from F[j+1], as the one-row sweep does. Row i+1's
             * diagonal is row i's H one column back (d, the DP's 0 at column 0)
             * and its vertical gap is row i's F, both in registers. So a column
             * loads the query byte, H0 and F once and stores H1 and F once for
             * both rows, and every lane's cells see the same inputs in the same
             * column order as two one-row sweeps. Row i's H is written back into
             * its dead diagonal slot H0[j] for its query-end rescan; the column
             * -1 boundary that clobbers is re-zeroed before the swap. ---- */
            /* Cpg: the raw (CpG-labelled) bytes pick the freed lanes, against
             * the label fr_ref + 4; the cells score the decoded base codes. */
            const __m512i s1r_0 = _mm512_load_si512((__m512i *)(seq1SoA + i * SIMD_WIDTH8));
            const __m512i s1r_1 = _mm512_load_si512((__m512i *)(seq1SoA + (i + 1) * SIMD_WIDTH8));
            /* AddC: the rows' additive codes (see kswv512_addc_recode). */
            const __m512i s1_0 = Cpg ? kswv512_cpg_decode_u8(s1r_0)
                               : AddC ? kswv512_addc_recode(s1r_0, addc_row512) : s1r_0;
            const __m512i s1_1 = Cpg ? kswv512_cpg_decode_u8(s1r_1)
                               : AddC ? kswv512_addc_recode(s1r_1, addc_row512) : s1r_1;
            /* Freed-cell targets, one per row (see the one-row sweep below). */
            __m512i freedval512, act0, act1;
            (void) act0; (void) act1;
            if (HasFreed && !AddC) {
                const int lab_ = Cpg ? 4 : 0;
                freedval512 = _mm512_set1_epi8((char)(Sgn ? fr_val : fr_val + shift));
                act0 = kswv512_freed_target8(Cpg ? s1r_0 : s1_0, (int8_t)(fr_ref + lab_), fr_read,
                                             (int8_t)(fr_ref2 + lab_), fr_read2);
                act1 = kswv512_freed_target8(Cpg ? s1r_1 : s1_1, (int8_t)(fr_ref + lab_), fr_read,
                                             (int8_t)(fr_ref2 + lab_), fr_read2);
            }
            __m512i e11_0 = h_zero, e11_1 = h_zero;
            __m512i imax0 = h_zero, imax1 = h_zero;
            __m512i d = h_zero;
            int j, qeNext = QE_BLK - 1, qeBlk = 0;

            /* Reads the pair's state above (s1_0/s1_1, act0/act1, e11_0/e11_1,
             * imax0/imax1, d, qeNext, qeBlk) and the loop index j by name. */
#define KSWV_AVX512_U8_CELL_PAIR_FS(APPLY_BND, NEED_DUMMY, PADC)                    \
            {                                                                       \
                __m512i h00, s2, f11, h0v, h1v, f0, f1;                             \
                h00 = _mm512_load_si512((__m512i *)(H0 + j * SIMD_WIDTH8));         \
                s2  = _mm512_load_si512((__m512i *)(seq2SoA + j * SIMD_WIDTH8));    \
                f11 = _mm512_load_si512((__m512i *)(F + (j + 1) * SIMD_WIDTH8));    \
                                                                                    \
                MAIN_SAM_CODE8_FS(s1_0, s2, h00, h0v, e11_0, f11, f0, act0, imax0,  \
                                  (APPLY_BND), (NEED_DUMMY), (PADC));               \
                MAIN_SAM_CODE8_FS(s1_1, s2, d, h1v, e11_1, f0, f1, act1, imax1,     \
                                  (APPLY_BND), (NEED_DUMMY), (PADC));               \
                                                                                    \
                _mm512_store_si512((__m512i *)(H0 + j * SIMD_WIDTH8), h0v);         \
                _mm512_store_si512((__m512i *)(H1 + (j + 1) * SIMD_WIDTH8), h1v);   \
                _mm512_store_si512((__m512i *)(F + (j + 1) * SIMD_WIDTH8), f1);     \
                d = h0v;                                                            \
                if (j == qeNext) {                                                  \
                    _mm512_store_si512((__m512i *)(blockMax + qeBlk * SIMD_WIDTH8), imax0); \
                    _mm512_store_si512((__m512i *)(blockMax1 + qeBlk * SIMD_WIDTH8), imax1); \
                    qeBlk++; qeNext += QE_BLK;                                      \
                }                                                                   \
            }

            for (j = 0; j < jdummy; j++)  KSWV_AVX512_U8_CELL_PAIR_FS(false, false, false)
            for (; j < jzero; j++)        KSWV_AVX512_U8_CELL_PAIR_FS(false, true, false)
            for (; j < jsplit; j++)       KSWV_AVX512_U8_CELL_PAIR_FS(false, true, true)
            for (; j < ncol; j++)         KSWV_AVX512_U8_CELL_PAIR_FS(true, true, false)
#undef KSWV_AVX512_U8_CELL_PAIR_FS

            /* Row folds in row order: an exit at row i must stop before row
             * i+1's, as in the one-row loop. qe is read only at a lane's last
             * improving row, so row i's column is rescanned only for the lanes
             * row i+1 does not improve again (imp_r0 & ~imp_r1; row i+1's fold
             * already excludes a lane row i stopped): for the others row i+1's
             * column replaces it in qe512, as it did when both rows were
             * rescanned. Row i's rescan reads only its own checkpoints
             * (blockMax), its H (in place in H0, restored only after) and imax0,
             * none of which row i+1's fold touches. On an exit after row i, row
             * i+1 never folds, so row i is rescanned for every lane it improved. */
            __mmask64 imp_r0, imp_r1;
            KSWV512_U8_EPI_FOLD(i, imax0, blockMax, imp_r0)
            if (exit0 == 0) {
                KSWV512_U8_EPI_QE(imax0, blockMax, H0, imp_r0)
                limit = i; i += 1; break;
            }
            KSWV512_U8_EPI_FOLD(i + 1, imax1, blockMax1, imp_r1)
            KSWV512_U8_EPI_QE(imax0, blockMax, H0, imp_r0 & ~imp_r1)
            KSWV512_U8_EPI_QE(imax1, blockMax1, H1 + SIMD_WIDTH8, imp_r1)
            if (exit0 == 0) { limit = i + 1; i += 2; break; }
            /* Restore the column -1 boundary the in-place store clobbered (H0[0]
             * held row i's column 0); after the swap this buffer is H1, then H0
             * again two rows on, when its [0] must read the DP's 0. */
            _mm512_store_si512((__m512i *)H0, h_zero);

            uint8_t *S = H1; H1 = H0; H0 = S;
            i += 2;
            continue;
        }

        __m512i e11 = h_zero;
        __m512i h00, h11, s1;
        int j ;
        
        const __m512i s1r = _mm512_load_si512((__m512i *)(seq1SoA + (i + 0) * SIMD_WIDTH8));
        s1 = Cpg ? kswv512_cpg_decode_u8(s1r)          /* Cpg: see the two-row sweep */
           : AddC ? kswv512_addc_recode(s1r, addc_row512) : s1r;   /* AddC: likewise */
        imax512 = h_zero;

        /* Freed-cell override (issue 173, bisulfite OT/OB + TAPS neutral). s1 is
         * loop-invariant across the inner j loop, so hoist the per-row fr_ref
         * comparisons here; MAIN_SAM_CODE8_OPT consumes active_frread512/
         * freedval512 per cell when HasFreed. freedval512 is the freed cell's
         * score (fr_val) biased by +shift into the u8 domain; fr_val==w_match
         * (GENOMIC/COLLAPSED) reproduces the biased match entry temp[0] exactly,
         * while NEUTRAL (fr_val==0) scores the conversion as 0 after unbiasing.
         * When !HasFreed, this and the per-cell block in the macro compile out
         * (identical codegen to today). Mirrors bandedSWA's blessed forms. */
        /* Free a SYMMETRIC PAIR of cells (collapsed bisulfite); GENOMIC/NEUTRAL set
         * the mirror == primary so the second blend is idempotent. Both cells score
         * the same fr_val, so one freedval512 covers the folded target below. */
        __m512i freedval512, active_frread512;
        (void) active_frread512;
        if (HasFreed && !AddC) {
            const int lab_ = Cpg ? 4 : 0;   /* Cpg: the raw byte against fr_ref + 4 */
            freedval512 = _mm512_set1_epi8((char)(Sgn ? fr_val : fr_val + shift));
            active_frread512 = kswv512_freed_target8(Cpg ? s1r : s1, (int8_t)(fr_ref + lab_), fr_read,
                                                     (int8_t)(fr_ref2 + lab_), fr_read2);
        }

        /* Reference-side half of the boundary mask; loop-invariant across j. */
        const __mmask64 rowboundary512 = _mm512_movepi8_mask(s1);

#define KSWV_AVX512_U8_CELL(BND, NEED_DUMMY)                                        \
        {                                                                           \
            __m512i f11, s2, f21;                                                   \
            h00 = _mm512_load_si512((__m512i *)(H0 + j * SIMD_WIDTH8));             \
            s2  = _mm512_load_si512((__m512i *)(seq2SoA + (j) * SIMD_WIDTH8));      \
            f11 = _mm512_load_si512((__m512i *)(F + (j+1) * SIMD_WIDTH8));          \
                                                                                    \
            MAIN_SAM_CODE8_OPT(s1, s2, h00, h11, e11, f11, f21, max512, sft512,     \
                               (BND), (NEED_DUMMY));                                \
                                                                                    \
            _mm512_store_si512((__m512i *)(H1 + (j + 1) * SIMD_WIDTH8), h11);       \
            _mm512_store_si512((__m512i *)(F + (j + 1)* SIMD_WIDTH8), f21);         \
            if (j == qeNext) {                                                      \
                _mm512_store_si512((__m512i *)(blockMax + qeBlk * SIMD_WIDTH8),      \
                                   imax512);                                        \
                qeBlk++; qeNext += QE_BLK;                                          \
            }                                                                       \
        }

        int qeNext = QE_BLK - 1, qeBlk = 0;
        /* Below jsplit the two forms are equal, so the meth (HasFreed)
         * instantiation keeps the per-cell one: hoisting there pins a third
         * live k-reg against the two freed masks and measured slightly slower.
         * Above jsplit, OR the already-computed s1 half with the s2 half as
         * masks rather than re-ORing the vectors -- a kord instead of a vpord,
         * off the contended vector ports. */
        /* FScan: the G-based cell, with only the query half of the boundary
         * mask and only from jsplit on (see MAIN_SAM_CODE8_FS). */
#define KSWV_AVX512_U8_CELL_FS(APPLY_BND, NEED_DUMMY, PADC)                         \
        {                                                                           \
            __m512i f11, s2, f21;                                                   \
            h00 = _mm512_load_si512((__m512i *)(H0 + j * SIMD_WIDTH8));             \
            s2  = _mm512_load_si512((__m512i *)(seq2SoA + (j) * SIMD_WIDTH8));      \
            f11 = _mm512_load_si512((__m512i *)(F + (j+1) * SIMD_WIDTH8));          \
                                                                                    \
            MAIN_SAM_CODE8_FS(s1, s2, h00, h11, e11, f11, f21, active_frread512, imax512, \
                              (APPLY_BND), (NEED_DUMMY), (PADC));           \
                                                                                    \
            _mm512_store_si512((__m512i *)(H1 + (j + 1) * SIMD_WIDTH8), h11);       \
            _mm512_store_si512((__m512i *)(F + (j + 1)* SIMD_WIDTH8), f21);         \
            if (j == qeNext) {                                                      \
                _mm512_store_si512((__m512i *)(blockMax + qeBlk * SIMD_WIDTH8),      \
                                   imax512);                                        \
                qeBlk++; qeNext += QE_BLK;                                          \
            }                                                                       \
        }

        if (FScan) {
            for (j = 0; j < jdummy; j++)  KSWV_AVX512_U8_CELL_FS(false, false, false)
            for (; j < jzero; j++)        KSWV_AVX512_U8_CELL_FS(false, true, false)
            for (; j < jsplit; j++)       KSWV_AVX512_U8_CELL_FS(false, true, true)
            for (; j < ncol; j++)         KSWV_AVX512_U8_CELL_FS(true, true, false)
        } else {
            for (j = 0; j < jdummy; j++)
                KSWV_AVX512_U8_CELL(HasFreed
                    ? _mm512_movepi8_mask(_mm512_or_si512(s1, s2))
                    : rowboundary512, false)
            for (; j < jsplit; j++)
                KSWV_AVX512_U8_CELL(HasFreed
                    ? _mm512_movepi8_mask(_mm512_or_si512(s1, s2))
                    : rowboundary512, true)
            for (; j < ncol; j++)
                KSWV_AVX512_U8_CELL(rowboundary512 | _mm512_movepi8_mask(s2), true)
        }
#undef KSWV_AVX512_U8_CELL_FS
#undef KSWV_AVX512_U8_CELL

        KSWV512_U8_EPILOGUE(i, imax512, blockMax, H1 + SIMD_WIDTH8)
        if (exit0 == 0)
        {
            limit = i++;
            break;
        }       

        uint8_t *S = H1; H1 = H0; H0 = S;
        i += 1;
    } // for nrow
#undef KSWV512_U8_EPILOGUE
#undef KSWV512_U8_EPI_FOLD
#undef KSWV512_U8_EPI_QE

    pimax512 = _mm512_mask_blend_epi8(mask512, pimax512, zero512);
    pimax512 = _mm512_mask_blend_epi8(minsc_msk, zero512, pimax512);
    pimax512 = _mm512_mask_blend_epi8(exit0, zero512, pimax512);
    /* Guard on i > 0: all-len1==0 batches give nrow == 0 and would
     * otherwise underflow into the rowMax allocation. issue 38 / PR 289. */
    if (i > 0) {
        _mm512_store_si512((__m512i *) (rowMax + (i-1) * SIMD_WIDTH8), pimax512);
    }

    /******************* DP loop over *****************************/
    /**************** Partial output setting **********************/
    uint8_t score[SIMD_WIDTH8] __attribute((aligned(64)));
    int16_t te1[SIMD_WIDTH8] __attribute((aligned(64)));
    uint8_t qe[SIMD_WIDTH8] __attribute((aligned(64)));
    /* low[]/high[] are declared inside the score2 block below. */

    _mm512_store_si512((__m512i *) score, gmax512);
    _mm512_store_si512((__m512i *) te1, te512);
    _mm512_store_si512((__m512i *) (te1 + SIMD_WIDTH16), te512_);
    _mm512_store_si512((__m512i *) qe, qe512);
    int te[SIMD_WIDTH8];   /* the te lanes as rows, up to 65534 */
    for (int l = 0; l < SIMD_WIDTH8; l++) te[l] = kswv_te_row(te1[l]);

    int live = 0;
    for (int l=0; l<SIMD_WIDTH8 && (po_ind + l) < numPairs; l++) {
        int ind = po_ind + l;
#if !MAINY
        ind = p[l].regid;    // index of corr. aln
        if (phase) {
            if (aln[ind].score == score[l]) {
                aln[ind].tb = aln[ind].te - te[l];
                aln[ind].qb = aln[ind].qe - qe[l];
            }
        } else {
            aln[ind].score = score[l] + shift < 255? score[l] : 255;
            aln[ind].te = te[l];
            aln[ind].qe = qe[l];
            if (aln[ind].score != 255) {
                qe[l] = 1;
                live ++;                
            }
            else qe[l] = 0;
        }
#else
        aln[ind].score = score[l] + shift < 255? score[l] : 255;
        aln[ind].te = te[l];
        aln[ind].qe = qe[l];
        if (aln[ind].score != 255) {
            qe[l] = 1;
            live ++;                
        }
        else qe[l] = 0;     
#endif
    }
    
#if !MAINY
    if (phase) return 1;
#endif

    if (live == 0) {   /* see kswv_score2_none */
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH8);
        return 1;
    }

    /* Score2 and te2 computation.
     *
     * Per-lane scalar emulation of ksw_u8's b[] build + score2 scan
     * (src/ksw.cpp:201). scalar ksw_u8 collapses consecutive rows >=
     * minsc into a single b[] entry anchored at the max-score row; a
     * plateau straddling the primary region [te - val, te + val] is
     * excluded entirely when its anchor lies inside. A dense SIMD scan
     * treats every row independently and pulls out-of-region rows of a
     * boundary-straddling plateau in as false suboptimals, inflating `sub`.
     * Emulate scalar exactly, per lane, on the precomputed
     * rowMax, visiting only the rows a per-lane bitmap marks as at or
     * above minsc (kswv_score2.h). */
    int qmax = this->g_qmax;
    if (qmax <= 0) {   /* see kswv_score2_none */
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH8);
        return 1;
    }
    int low[SIMD_WIDTH8]  __attribute__((aligned(64)));
    int high[SIMD_WIDTH8] __attribute__((aligned(64)));
    for (int j = 0; j < SIMD_WIDTH8; j++) {
        int val = (score[j] + qmax - 1) / qmax;
        low[j]  = te[j] - val;
        high[j] = te[j] + val;
    }

    /* rowMax entries produced: i == limit on normal completion, and
     * i == limit + 1 after early exit (limit = i++ stores old i). Using i
     * directly gives a single expression that covers both exit paths and
     * includes the terminating row stored at rowMax[limit]. */
    const int processed_rows = i;

    /* Rows at or above each lane's minsc, eight per byte, so each lane's scan
     * below visits only its candidate rows (see kswv_score2.h). */
    uint8_t *score2Bits = score2Bits8
        + (size_t)tid * SIMD_WIDTH8 * kswv_score2_bits_blocks(this->maxRefLen);
    if (minsc_msk_a) {   /* no lane runs the scan otherwise */
        if (rescue_score2_bits_enabled())
            kswv_score2_row_bits_u8<SIMD_WIDTH8>(rowMax, processed_rows, minsc, score2Bits);
        else
            kswv_score2_row_bits_all<SIMD_WIDTH8>(processed_rows, score2Bits);
    }

    for (int l = 0; l < SIMD_WIDTH8 && (po_ind + l) < numPairs; l++) {
        int ind = p[l].regid;
        /* Match scalar ksw_u8: when KSW_XSUBO is absent, minsc = 0x10000
         * so the b[] list never starts and score2/te2 stay at -1.
         * minsc_msk_a tracks lanes with KSW_XSUBO set; lanes not in the
         * mask have minsc[l] zero-initialized and must skip the scan. */
        if (!qe[l] || !(minsc_msk_a & ((__mmask64)1 << l))) {
            aln[ind].score2 = -1;
            aln[ind].te2    = -1;
            continue;
        }

        const int len1_l = (int)p[l].len1;
        const int nrows  = processed_rows < len1_l ? processed_rows : len1_l;
        int score2, te2;
        kswv_score2_scan_bits_u8<SIMD_WIDTH8>(rowMax, score2Bits, nrows, l, (int)minsc[l],
                                              (int)low[l], (int)high[l], &score2, &te2);
        aln[ind].score2 = score2;
        aln[ind].te2    = te2;
    }

    return 1;   
}

/*********************************** Vectorized Code 16 bit *****************************/
/// 16 bit lanes
void kswv::getScores16(SeqPair *pairArray,
                       uint8_t *seqBufRef,
                       uint8_t *seqBufQer,
                       kswr_t* aln,
                       int32_t numPairs,
                       uint16_t numThreads,
                       int phase)
{
    kswvBatchWrapper16(pairArray, seqBufRef, seqBufQer, aln,
                       numPairs, numThreads, phase);
}

void kswv::kswvBatchWrapper16(SeqPair *pairArray,
                              uint8_t *seqBufRef,
                              uint8_t *seqBufQer,
                              kswr_t* aln,
                              int32_t numPairs,                           
                              uint16_t numThreads,
                              int phase)
{
    int64_t st1, st2, st3, st4, st5;
#if RDT
    st1 = __rdtsc();
#endif
    
    int16_t *seq1SoA = NULL;
    seq1SoA = (int16_t *)_mm_malloc(this->maxRefLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 64);
    
    int16_t *seq2SoA = NULL;
    seq2SoA = (int16_t *)_mm_malloc(this->maxQerLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 64);

    xassert(seq1SoA != NULL, "out of memory: seq1SoA");
    xassert(seq2SoA != NULL, "out of memory: seq2SoA");
    
    int32_t ii;
    int32_t roundNumPairs = ((numPairs + SIMD_WIDTH16 - 1) / SIMD_WIDTH16 ) * SIMD_WIDTH16;
    // assert(roundNumPairs < BATCH_SIZE * SEEDS_PER_READ);
    for(ii = numPairs; ii < roundNumPairs; ii++)
    {
        pairArray[ii].regid = ii;
        pairArray[ii].id = ii;
        pairArray[ii].len1 = 0;
        pairArray[ii].len2 = 0;
        // The kernel's per-lane loop reads idr/idq/h0 for every lane up to
        // SIMD_WIDTH, so it reads these padded lanes too; zero them (as id/len1/
        // len2 above) to keep those reads well-defined. Padded lanes join the SIMD
        // batch (and its cross-lane reductions), but the caller reads results back
        // only for real lanes and whole-aligner output is byte-identical (validated).
        pairArray[ii].idr = 0;
        pairArray[ii].idq = 0;
        pairArray[ii].h0 = 0;
    }

#if RDT
    st2 = __rdtsc();
#endif
    
#if SORT_PAIRS     // disbaled in bwa-mem2 (only used in separate benchmark sw code)
    {
        // Sort the sequences according to decreasing order of lengths
        SeqPair *tempArray = (SeqPair *)_mm_malloc(SORT_BLOCK_SIZE * numThreads *
                                                   sizeof(SeqPair), 64);
        int16_t *hist = (int16_t *)_mm_malloc((this->maxQerLen + 32) * numThreads *
                                              sizeof(int16_t), 64);
        
        #pragma omp parallel num_threads(numThreads)
        {
            int32_t tid = omp_get_thread_num();
            SeqPair *myTempArray = tempArray + tid * SORT_BLOCK_SIZE;
            int16_t *myHist = hist + tid * (this->maxQerLen + 32);
            
            #pragma omp for
            for(ii = 0; ii < roundNumPairs; ii+=SORT_BLOCK_SIZE)
            {
                int32_t first, last;
                first = ii;
                last  = ii + SORT_BLOCK_SIZE;
                if(last > roundNumPairs) last = roundNumPairs;
                sortPairsLen(pairArray + first, last - first, myTempArray, myHist);
            }
        }
        _mm_free(hist);
    }
#endif

#if RDT
    st3 = __rdtsc();
#endif
    
// #pragma omp parallel num_threads(numThreads)
    {
        int32_t i;
        // uint16_t tid = omp_get_thread_num();
        uint16_t tid = 0;  // no threading here.
        int16_t *mySeq1SoA = NULL;
        mySeq1SoA = seq1SoA + tid * this->maxRefLen * SIMD_WIDTH16;
            
        int16_t *mySeq2SoA = NULL;
        mySeq2SoA = seq2SoA + tid * this->maxQerLen * SIMD_WIDTH16;
        
        uint8_t *seq1;
        uint8_t *seq2;
        
        int nstart = 0, nend = numPairs;


//#pragma omp for schedule(dynamic, 128)
        for(i = nstart; i < nend; i+=SIMD_WIDTH16)
        {
            int32_t j, k;
            int maxLen1 = 0;
            int maxLen2 = 0;

            /* Gather the group's lane geometry once, then build both int16 SoA
             * buffers with the tiled transpose (x86_soa_pack_u16). Reference:
             * bases (N: 4 -> AMBR16) then 0xFFFF from len1 through row maxLen1
             * inclusive. Query: bases (N: 4 -> AMBQ16), DUMMY3 on [len2,
             * quantum), 0xFFFF from the quantum through column maxLen2
             * inclusive. */
            const uint8_t *seq1p[SIMD_WIDTH16], *seq2p[SIMD_WIDTH16];
            int len1a[SIMD_WIDTH16], len2a[SIMD_WIDTH16], quant[SIMD_WIDTH16];
            for(j = 0; j < SIMD_WIDTH16; j++)
            {
                const SeqPair &sp = pairArray[i + j];
#if MAINY
                seq1p[j] = seqBufRef + (int64_t)sp.id * this->maxRefLen;
                seq2p[j] = seqBufQer + (int64_t)sp.id * this->maxQerLen;
#else
                seq1p[j] = seqBufRef + sp.idr;
                seq2p[j] = seqBufQer + sp.idq;
#endif
                xassert(sp.len1 < this->maxRefLen,
                        "kswv: reference length exceeds SoA capacity");
                xassert(sp.len2 < this->maxQerLen,
                        "kswv: query length exceeds SoA capacity");
                len1a[j] = sp.len1;
                len2a[j] = sp.len2;
                quant[j] = query_quantum16(sp.len2);
                xassert(quant[j] < this->maxQerLen,
                        "kswv: padded query quantum exceeds SoA capacity");
                if(maxLen1 < sp.len1) maxLen1 = sp.len1;
                if(maxLen2 < quant[j]) maxLen2 = quant[j];
            }
            xassert(maxLen1 <= KSWV_MAX_LEN1, "kswv: reference window exceeds the kernel's row limit");
            xassert(maxLen2 <= INT16_MAX, "kswv: padded query exceeds the kernel's column limit");
            x86_soa_pack_u16<SIMD_WIDTH16>((uint16_t *)mySeq1SoA, seq1p, len1a, len1a, maxLen1 + 1, 0xFFFF, 0xFFFF, AMBIG_, AMBR16);
            x86_soa_pack_u16<SIMD_WIDTH16>((uint16_t *)mySeq2SoA, seq2p, len2a, quant, maxLen2 + 1, DUMMY3, 0xFFFF, AMBIG_, AMBQ16);

            kswv512_16(mySeq1SoA, mySeq2SoA,
                       maxLen1, maxLen2,
                       pairArray + i,
                       aln, i,
                       tid,
                       numPairs,
                       phase);
        }
    }

#if RDT
    st4 = __rdtsc();
#endif
    
#if SORT_PAIRS     // disbaled in bwa-mem2 (only used in separate benchmark sw code)
    {
        // Sort the sequences according to increasing order of id
        #pragma omp parallel num_threads(numThreads)
        {
            int32_t tid = omp_get_thread_num();
            SeqPair *myTempArray = tempArray + tid * SORT_BLOCK_SIZE;
            
            #pragma omp for
            for(ii = 0; ii < roundNumPairs; ii+=SORT_BLOCK_SIZE)
            {
                int32_t first, last;
                first = ii;
                last  = ii + SORT_BLOCK_SIZE;
                if(last > roundNumPairs) last = roundNumPairs;
                sortPairsId(pairArray + first, first, last - first, myTempArray);
            }
        }
        _mm_free(tempArray);
    }
#endif

#if RDT
    st5 = __rdtsc();
    setupTicks = st2 - st1;
    sort1Ticks = st3 - st2;
    swTicks = st4 - st3;
    sort2Ticks = st5 - st4;
#endif
    // free mem
    _mm_free(seq1SoA);
    _mm_free(seq2SoA);
    return; 
}

/* Thin dispatcher: see kswv512_u8 above. FScan's gap costs are checked
 * against the int16 lane (fscan_scoring_ok). */
int kswv::kswv512_16(int16_t seq1SoA[],
                     int16_t seq2SoA[],
                     int32_t nrow,
                     int16_t ncol,
                     SeqPair *p,
                     kswr_t *aln,
                     int po_ind,
                     uint16_t tid,
                     int32_t numPairs,
                     int phase)
{
    const bool fscan = rescue_fscan_enabled() &&
        fscan_scoring_ok(this->o_del, this->e_del, this->o_ins, this->e_ins, INT16_MAX);
#define KSWV512_16_DISPATCH(HF, CG, FS)                                         \
    kswv512_16_impl<HF, CG, FS>(seq1SoA, seq2SoA, nrow, ncol, p, aln,           \
                                po_ind, tid, numPairs, phase)
    /* Cpg (--meth-context cpg) is a HasFreed arm only. */
    if (has_freed && cpg)
        return fscan ? KSWV512_16_DISPATCH(true, true, true) : KSWV512_16_DISPATCH(true, true, false);
    if (has_freed)
        return fscan ? KSWV512_16_DISPATCH(true, false, true) : KSWV512_16_DISPATCH(true, false, false);
    return fscan ? KSWV512_16_DISPATCH(false, false, true) : KSWV512_16_DISPATCH(false, false, false);
#undef KSWV512_16_DISPATCH
}

template<bool HasFreed, bool Cpg, bool FScan>
int kswv::kswv512_16_impl(int16_t seq1SoA[],
                     int16_t seq2SoA[],
                     int32_t nrow,
                     int16_t ncol,
                     SeqPair *p,
                     kswr_t *aln,
                     int po_ind,
                     uint16_t tid,
                     int32_t numPairs,
                     int phase)
{
    int m_b, n_b;
    int16_t minsc[SIMD_WIDTH16] __attribute__((aligned(64))) = {0};
    int16_t endsc[SIMD_WIDTH16] __attribute__((aligned(64))) = {0};
    uint64_t *b;
    int limit = nrow;
    
    __m512i zero512 = _mm512_setzero_si512();
    __m512i one512  = _mm512_set1_epi16(1);
    __m512i minus1  = _mm512_set1_epi16(-1);

    int16_t temp[SIMD_WIDTH16] __attribute((aligned(64))) = {0};
    int16_t temp1[SIMD_WIDTH16] __attribute((aligned(64)));
    int16_t temp2[SIMD_WIDTH16] __attribute((aligned(64)));

    /* 32-entry score table indexed by the low five bits of (s1 ^ s2), built
     * exactly as the AVX2 and NEON 16-bit kernels build theirs: w_match at 0,
     * w_mismatch at 1-3, 0 for the query-tail DUMMY3 (=26) entries
     * (s1 in {0..3, AMBR16} xor 26 = {21, 24..27}), and w_ambig everywhere else.
     * The old table had 0 rather than w_ambig at 4-11, 20, 22-23 and 28-30. Of
     * those, valid input reached 4-7 and 10 only through a '-' query base (5,
     * as nst_nt4_table encoded it before it mapped '-' to N, passed through from
     * a forward-oriented mate), which this kernel therefore scored as 0
     * against every reference base where the other tiers score w_ambig; and
     * 28-30 only on a reference pad row, where any value <= 0 gives the same
     * bytes (see the note above kswv_neon_u8). */
    for (int k = 0; k < SIMD_WIDTH16; k++) temp[k] = this->w_ambig;
    temp[0] = this->w_match;
    temp[1] = temp[2] = temp[3] = this->w_mismatch;
    temp[21] = 0;
    temp[24] = temp[25] = temp[26] = temp[27] = 0;
       
    __m512i perm512 = _mm512_load_si512(temp);
        
    m_b = n_b = 0; b = 0;

    __mmask32 minsc_msk_a = 0x0000, endsc_msk_a = 0x0000;
    int val = 0;
    for (int i=0; i<SIMD_WIDTH16; i++) {
        int xtra = p[i].h0;
        val = (xtra & KSW_XSUBO)? xtra & 0xffff : 0x10000;
        if (val <= SHRT_MAX) {
            minsc[i] = val;
            //if (val < SHRT_MIN)
            //  minsc[i] = -1;
            minsc_msk_a |= (0x1 << i);
        }
        // msc_mask;
        val = (xtra & KSW_XSTOP)? xtra & 0xffff : 0x10000;
        if (val <= SHRT_MAX) {
            endsc[i] = val;
            //if (val < SHRT_MIN)
            //  endsc[i] = -1;
            endsc_msk_a |= (0x1 << i);
        }
    }

    __m512i minsc512 = _mm512_load_si512((__m512i*) minsc);
    __m512i endsc512 = _mm512_load_si512((__m512i*) endsc);
    
    __m512i e_del512    = _mm512_set1_epi16(this->e_del);
    __m512i oe_del512   = _mm512_set1_epi16(this->o_del + this->e_del);
    __m512i e_ins512    = _mm512_set1_epi16(this->e_ins);
    __m512i oe_ins512   = _mm512_set1_epi16(this->o_ins + this->e_ins);
    /* FScan's one open-plus-extend constant (see kswv512_16). */
    const __m512i oe512 = oe_ins512;
    (void) oe512;
    __m512i gmax512     = zero512; // exit1 = zero512;
    // __m512i te512       = zero512;  // change to -1
    __m512i te512       = _mm512_set1_epi16(-1);
    __mmask32 exit0 = 0xFFFFFFFF;

    
    tid = 0;  // no threading here.
    int16_t *H0     = H16_0 + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *H1     = H16_1 + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *F      = F16 + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *rowMax = rowMax16 + tid * SIMD_WIDTH16 * this->maxRefLen;
    
    _mm_prefetch((const char*) (F + SIMD_WIDTH16), _MM_HINT_T0);
    _mm_prefetch((const char*) seq2SoA, _MM_HINT_T1);
    _mm_prefetch((const char*) seq1SoA, _MM_HINT_NTA);
    _mm_prefetch((const char*) (H1 + SIMD_WIDTH16), _MM_HINT_T0);

    for (int i=ncol; i >= 0; i--) {
        _mm512_store_si512((__m512*) (H0 + i * SIMD_WIDTH16), zero512);
        _mm512_store_si512((__m512*) (F + i * SIMD_WIDTH16), zero512);
    }

    __m512i max512 = zero512, imax512, pimax512 = zero512;
    __mmask32 mask512 = 0x0000;
    __mmask32 minsc_msk = 0x0000;

    __m512i qe512 = _mm512_set1_epi16(0);
    _mm512_store_si512((__m512i *)(H0), zero512);
    _mm512_store_si512((__m512i *)(H1), zero512);
    __m512i i512 = zero512;

    /* FScan's mask-free column range: below jsplit, the first column any lane
     * pads with the 0xFFFF query sentinel, the query half of the boundary mask
     * -- the only half FScan keeps -- is dead. */
    const int jsplit = compute_jsplit(p, SIMD_WIDTH16, ncol, true);
    
    int i;
    for (i=0; i < nrow; i++)
    {
        __m512i e11 = zero512;
        __m512i h00, h11, h10, s1;
        int j;
        
        /* Cpg: raw labelled byte for the freed lanes, decoded base for the cells. */
        const __m512i s1r = _mm512_load_si512((__m512i *)(seq1SoA + (i + 0) * SIMD_WIDTH16));
        s1 = Cpg ? kswv512_cpg_decode_16(s1r) : s1r;
        h10 = zero512;
        imax512 = zero512;
        __m512i iqe512 = _mm512_set1_epi16(-1);

        /* Rank-1 freed-cell override (issue 173 + TAPS neutral), folded into ONE
         * per-row target base active_frread512 — the u16 analog of
         * kswv512_u8_impl's active_frread (consumed by MAIN_SAM_CODE16_OPT).
         * fr_read where ref==fr_ref, fr_read2 where ref==fr_ref2 (mutually
         * exclusive), else a sentinel no real s2 equals: u16 s2 ∈ {0-3, AMBQ16=16,
         * DUMMY3=26, 0xFFFF pad}, so FREED_INACTIVE16 is safe. The 16-bit kernel has NO shift
         * bias (m11 = h00 + sbt directly), so the freed value is just fr_val:
         * fr_val == w_match (GENOMIC/COLLAPSED) equals temp[0], while NEUTRAL
         * (fr_val==0) scores the conversion as 0. !HasFreed → this and the per-cell
         * block in the macro compile out. */
        __m512i freedval512, active_frread512;
        if (HasFreed) {
            freedval512 = _mm512_set1_epi16((int16_t)fr_val);
            const int lab_ = Cpg ? 4 : 0;   /* Cpg: the raw byte against fr_ref + 4 */
            const __m512i r_ = Cpg ? s1r : s1;
            __mmask32 rowfreed512  = _mm512_cmpeq_epi16_mask(r_, _mm512_set1_epi16((int16_t)(fr_ref + lab_)));
            __mmask32 rowfreed2_512= _mm512_cmpeq_epi16_mask(r_, _mm512_set1_epi16((int16_t)(fr_ref2 + lab_)));
            active_frread512 = _mm512_mask_blend_epi16(rowfreed2_512,
                                   _mm512_set1_epi16((int16_t)FREED_INACTIVE16), _mm512_set1_epi16((int16_t)fr_read2));
            active_frread512 = _mm512_mask_blend_epi16(rowfreed512,
                                   active_frread512, _mm512_set1_epi16((int16_t)fr_read));
        }

        __m512i l512 = zero512;
        /* FScan: the G-based cell (MAIN_SAM_CODE16_FS), mask-free below jsplit
         * and with only the query half of the boundary mask from it on. */
#define KSWV_AVX512_16_CELL_FS(APPLY_BND)                                       \
        {                                                                       \
            __m512i f11, s2, f21;                                               \
            h00 = _mm512_load_si512((__m512i *)(H0 + j * SIMD_WIDTH16));        \
            s2  = _mm512_load_si512((__m512i *)(seq2SoA + (j) * SIMD_WIDTH16)); \
            f11 = _mm512_load_si512((__m512i *)(F + (j+1) * SIMD_WIDTH16));     \
            MAIN_SAM_CODE16_FS(s1, s2, h00, h11, e11, f11, f21, (APPLY_BND));   \
            _mm512_store_si512((__m512i *)(H1 + (j+1) * SIMD_WIDTH16), h11);    \
            _mm512_store_si512((__m512i *)(F + (j+1) * SIMD_WIDTH16), f21);     \
            l512 = _mm512_add_epi16(l512, one512);                              \
        }
        if (FScan) {
            for (j = 0; j < jsplit; j++) KSWV_AVX512_16_CELL_FS(false)
            for (; j < ncol; j++)        KSWV_AVX512_16_CELL_FS(true)
        } else {
            for (j=0; j<ncol; j++)
            {
                __m512i f11, s2, f21;
                h00 = _mm512_load_si512((__m512i *)(H0 + j * SIMD_WIDTH16));
                s2  = _mm512_load_si512((__m512i *)(seq2SoA + (j) * SIMD_WIDTH16));
                f11 = _mm512_load_si512((__m512i *)(F + (j+1) * SIMD_WIDTH16));

                MAIN_SAM_CODE16_OPT(s1, s2, h00, h11, e11, f11, f21, max512);

                _mm512_store_si512((__m512i *)(H1 + (j+1) * SIMD_WIDTH16), h11);
                _mm512_store_si512((__m512i *)(F + (j+1) * SIMD_WIDTH16), f21);
                l512 = _mm512_add_epi16(l512, one512);
                // prof[DP2][0] += 22;

            }   /* Inner DP loop */
        }
#undef KSWV_AVX512_16_CELL_FS
        
        // Block I
        if (i > 0) {
            __mmask32 msk32 = _mm512_cmpgt_epi16_mask(imax512, pimax512);
            msk32 |= mask512;
            // msk32 &= ~minsc_msk;
            pimax512 = _mm512_mask_blend_epi16(msk32, pimax512, minus1);            
            pimax512 = _mm512_mask_blend_epi16(minsc_msk, minus1, pimax512);
            //pimax512 = _mm512_mask_mov_epi16(minus1, minsc_msk, pimax512);

            // new
            // pimax512 = _mm512_mask_blend_epi16(exit0, zero512, pimax512);
            pimax512 = _mm512_mask_blend_epi16(exit0, minus1, pimax512);
            
            _mm512_store_si512((__m512i *) (rowMax + (i-1)*SIMD_WIDTH16), pimax512);
            mask512 = ~msk32;
        }
        pimax512 = imax512;
        minsc_msk = _mm512_cmpge_epi16_mask(imax512, minsc512);
        minsc_msk &= minsc_msk_a;
        
        // Block II: gmax, te
        __mmask32 cmp0 = _mm512_cmpgt_epi16_mask(imax512, gmax512);
        cmp0 &= exit0;
        // gmax512 = _mm512_max_epi16(gmax512, imax512);
        gmax512 = _mm512_mask_blend_epi16(cmp0, gmax512, imax512);
        // te512 = _mm512_mask_mov_epi16(te512, cmp0, i512);
        te512 = _mm512_mask_blend_epi16(cmp0, te512,  i512);
        qe512 = _mm512_mask_blend_epi16(cmp0, qe512,  iqe512);
        
        cmp0 = _mm512_cmpge_epi16_mask(gmax512, endsc512);
        cmp0 &= endsc_msk_a;
        
        exit0 = (~cmp0) & exit0;
        if (exit0 == 0) {
            limit = i++;
            break;
        }
        
        int16_t *S = H1; H1 = H0; H0 = S;
        i512 = _mm512_add_epi16(i512, one512);
    } // for nrow
    
    pimax512 = _mm512_mask_blend_epi16(mask512, pimax512, minus1);
    pimax512 = _mm512_mask_blend_epi16(minsc_msk, minus1, pimax512);
    pimax512 = _mm512_mask_blend_epi16(exit0, minus1, pimax512);
    /* Guard on i > 0: all-len1==0 batches give nrow == 0 and would
     * otherwise underflow into the rowMax allocation. issue 38 / PR 289. */
    if (i > 0) {
        _mm512_store_si512((__m512i *) (rowMax + (i-1) * SIMD_WIDTH16), pimax512);
    }
    // __m512i max512_ = max512;

    /******************* DP loop over *****************************/
    /*************** Partial output setting ***************/
    int16_t score[SIMD_WIDTH16] __attribute((aligned(64)));
    int16_t te1[SIMD_WIDTH16] __attribute((aligned(64)));
    int16_t qe[SIMD_WIDTH16] __attribute((aligned(64)));
    int low[SIMD_WIDTH16] __attribute((aligned(64)));
    int high[SIMD_WIDTH16] __attribute((aligned(64)));
    _mm512_store_si512((__m512i *) score, gmax512); 
    _mm512_store_si512((__m512i *) te1, te512);
    _mm512_store_si512((__m512i *) qe, qe512);
    int te[SIMD_WIDTH16];   /* the te lanes as rows, up to 65534 */
    for (int l = 0; l < SIMD_WIDTH16; l++) te[l] = kswv_te_row(te1[l]);

    int live = 0;
    for (int l=0; l<SIMD_WIDTH16 && (po_ind + l) < numPairs; l++) {
        int ind = po_ind + l;
#if !MAINY
        ind = p[l].regid;    // index of corr. aln
        if (phase) {
            if (aln[ind].score == score[l]) {
                aln[ind].tb = aln[ind].te - te[l];
                aln[ind].qb = aln[ind].qe - qe[l];
            }
        } else {
            aln[ind].score = score[l];
            aln[ind].te = te[l];
            aln[ind].qe = qe[l];
            if (score[l] > 0) live++;
        }
#else
        aln[ind].score = score[l];
        aln[ind].te = te[l];
        aln[ind].qe = qe[l];
        if (score[l] > 0) live++;
#endif
    }
    
#if !MAINY
    if (phase) return 1;
#endif

    /* No lane scored: every te is still -1, so the scan below would write
     * score2 = te2 = -1 for each lane. Write that directly and skip the scan,
     * as the other five kernels do. */
    if (live == 0) {
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH16);
        return 1;
    }

    /*************** Score2 and te2 — per-lane scalar emulation *******************
     *
     * Same b[]-consolidation fix as the 8-bit kernels (see kswv256_u8 for
     * full rationale). Additionally fixes three pre-existing bugs the
     * pre-fix 16-bit kernel carried but 8-bit did not:
     *
     *   (a) aggregate maxl/minh bounds — the same fix-3 issue PR #21
     *       addressed on the AVX-512BW 8-bit kernel; this 16-bit one
     *       never got it. A lane with a tight primary region would see
     *       rows inside its own [low, high] count as score2 candidates
     *       because the outer loop used the batch-wide max(low) /
     *       min(high) instead of per-lane bounds.
     *   (b) no minsc filter — scalar ksw_i16 records b[] entries only
     *       when imax >= minsc; pre-fix 16-bit had no such gate,
     *       leaking sub-minsc plateau scores into max2.
     *   (c) no qe mask — lanes without a valid primary (qe == 0) could
     *       contribute spurious rmax values since their rowMax was
     *       never zeroed.
     *
     * All three fall out of the per-lane scalar loop naturally. */
    int qmax = this->g_qmax;
    if (qmax <= 0) {   /* see kswv_score2_none */
        kswv_score2_none(p, aln, po_ind, numPairs, SIMD_WIDTH16);
        return 1;
    }
    for (int j = 0; j < SIMD_WIDTH16; j++) {
        int val = (score[j] + qmax - 1) / qmax;
        low[j]  = te[j] - val;
        high[j] = te[j] + val;
    }

    /* rowMax entries produced: i == limit on normal completion, and
     * i == limit + 1 after early exit (limit = i++ stores old i). Using i
     * directly gives a single expression that covers both exit paths and
     * includes the terminating row stored at rowMax[limit]. */
    const int processed_rows = i;

    for (int l = 0; l < SIMD_WIDTH16 && (po_ind + l) < numPairs; l++) {
        int ind = p[l].regid;
        /* Match scalar ksw_i16: when KSW_XSUBO is absent, minsc = 0x10000
         * (> SHRT_MAX) so b[] never starts and score2/te2 stay at -1.
         * minsc_msk_a tracks lanes with KSW_XSUBO set; lanes not in the
         * mask have minsc[l] zero-initialized and must skip the scan.
         *
         * Inactive-lane check is te[l] < 0, not !qe[l]: unlike the 8-bit
         * kernels, 16-bit qe[l] is the real query-end coordinate and
         * qe == 0 is a valid endpoint (best cell at query column 0).
         * te[l] is initialized to -1 and only overwritten when a new
         * gmax is recorded, so te[l] < 0 cleanly marks lanes with no
         * primary alignment. */
        if (te[l] < 0 || !(minsc_msk_a & ((__mmask32)1 << l))) {
            aln[ind].score2 = -1;
            aln[ind].te2    = -1;
            continue;
        }

        int len1_l  = (int)p[l].len1;
        int low_l   = (int)low[l];
        int high_l  = (int)high[l];
        int minsc_l = (int)minsc[l];
        int score2  = -1;
        int te2     = -1;
        /* b_pos = -2 sentinel: (-2 + 1) != any real row, forces "append"
         * on the first qualifying row. */
        int b_score = -1;
        int b_pos   = -2;

        int nrows = processed_rows < len1_l ? processed_rows : len1_l;
        for (int i2 = 0; i2 < nrows; i2++) {
            int imax = (int)rowMax[i2 * SIMD_WIDTH16 + l];
            if (imax < minsc_l) continue;

            if (b_pos + 1 != i2) {
                /* APPEND: flush outgoing b[] entry to score2 first. */
                if (b_pos >= 0 &&
                    (b_pos < low_l || b_pos > high_l) &&
                    b_score > score2) {
                    score2 = b_score;
                    te2    = b_pos;
                }
                b_score = imax;
                b_pos   = i2;
            } else if (b_score < imax) {
                /* UPDATE: strict greater extends the run's anchor. */
                b_score = imax;
                b_pos   = i2;
            }
        }

        /* Flush trailing b[] entry. */
        if (b_pos >= 0 &&
            (b_pos < low_l || b_pos > high_l) &&
            b_score > score2) {
            score2 = b_score;
            te2    = b_pos;
        }

        aln[ind].score2 = score2;
        aln[ind].te2    = te2;
    }

    return 1;
}

#elif ((!__AVX512BW__) && (!__AVX2__) && (defined(__SSE2__) || defined(__SSSE3__) || defined(__SSE4_1__)))
/* SSE-only fallback stubs (sse41/sse42/avx tiers).
 *
 * The batched kswv kernel requires AVX2 or AVX-512BW. These methods are
 * unreachable in the shipping single-binary build:
 *   - Non-kernel TUs (incl. src/bwamem_pair.cpp, where the only call site
 *     mem_sam_pe_batch() lives) compile at BASELINE_ARCH, which defaults to
 *     avx2 (Makefile). A binary built with -mavx2 cannot run on a sub-AVX2
 *     CPU, so the runtime dispatcher never selects an SSE-tier kswv there.
 *   - A sub-AVX2 BASELINE_ARCH (sse41/sse42/avx) is now REFUSED by the Makefile.
 *     The pre-AVX2 scalar mate-rescue path (mem_sam_pe/mem_matesw) was removed,
 *     so such a build would otherwise reach these stubs; AVX2+ is the floor.
 *
 * The stubs exist only so the Ikswv vtable resolves at link time on every x86
 * kernel tier the avx2 binary still compiles for runtime dispatch (sse41/sse42/
 * avx all need getScores8/getScores16 bodies even though the dispatcher never
 * calls them). As a second line of defense the mat-aware ctor (above) reports
 * needsScalar() == true on these freed-cell-less tiers. The exit here is the
 * last-resort guard if a future change opens a runtime call site anyway.
 */
void kswv::getScores8(SeqPair * /*pairArray*/,
                      uint8_t * /*seqBufRef*/,
                      uint8_t * /*seqBufQer*/,
                      kswr_t*   /*aln*/,
                      int32_t   /*numPairs*/,
                      uint16_t  /*numThreads*/,
                      int       /*phase*/)
{
    err_fatal_quick(NULL,
                    "[E::%s] batched kswv kernel not available at this SIMD tier (SSE only). "
                    "Recompile with AVX2+ or use the scalar mate-SW path.\n",
                    __func__);
}

void kswv::getScores16(SeqPair * /*pairArray*/,
                       uint8_t * /*seqBufRef*/,
                       uint8_t * /*seqBufQer*/,
                       kswr_t*   /*aln*/,
                       int32_t   /*numPairs*/,
                       uint16_t  /*numThreads*/,
                       int       /*phase*/)
{
    err_fatal_quick(NULL,
                    "[E::%s] batched kswv kernel not available at this SIMD tier (SSE only). "
                    "Recompile with AVX2+ or use the scalar mate-SW path.\n",
                    __func__);
}

#endif // AVX512BW / SSE-only fallback



/**************************************Scalar code***************************************/
/* This is the original SW code from bwa-mem. We are keeping both, 8-bit and 16-bit 
   implementations, here for benchmarking purpose. 
   The interface call to the code is very simple and similar to the one we used above.
   By default the code is disabled.
 */

#if ORIGINAL_SW_SAM
void kswv::bwa_fill_scmat(int8_t mat[25]) {
    int a = this->w_match;
    int b = this->w_mismatch;
    int ambig = this->w_ambig;
    
    int i, j, k;
    for (i = k = 0; i < 4; ++i) {
        for (j = 0; j < 4; ++j)
            mat[k++] = i == j? a : b;
        mat[k++] = ambig; // ambiguous base
    }
    for (j = 0; j < 5; ++j) mat[k++] = ambig;
}

/**
 * Initialize the query data structure
 *
 * @param size   Number of bytes used to store a score; valid valures are 1 or 2
 * @param qlen   Length of the query sequence
 * @param query  Query sequence
 * @param m      Size of the alphabet
 * @param mat    Scoring matrix in a one-dimension array
 *
 * @return       Query data structure
 */
kswq_t* kswv::ksw_qinit(int size, int qlen, uint8_t *query, int m, const int8_t *mat)
{
    kswq_t *q;
    int slen, a, tmp, p;

    size = size > 1? 2 : 1;
    p = 8 * (3 - size); // # values per __m128i
    slen = (qlen + p - 1) / p; // segmented length
    q = (kswq_t*)malloc(sizeof(kswq_t) + 256 + 16 * slen * (m + 4)); // a single block of memory
    q->qp = (__m128i*)(((size_t)q + sizeof(kswq_t) + 15) >> 4 << 4); // align memory
    q->H0 = q->qp + slen * m;
    q->H1 = q->H0 + slen;
    q->E  = q->H1 + slen;
    q->Hmax = q->E + slen;
    q->slen = slen; q->qlen = qlen; q->size = size;
    // compute shift
    tmp = m * m;
    for (a = 0, q->shift = 127, q->mdiff = 0; a < tmp; ++a) { // find the minimum and maximum score
        if (mat[a] < (int8_t)q->shift) q->shift = mat[a];
        if (mat[a] > (int8_t)q->mdiff) q->mdiff = mat[a];
    }
    
    q->max = q->mdiff;
    q->shift = 256 - q->shift; // NB: q->shift is uint8_t
    q->mdiff += q->shift; // this is the difference between the min and max scores

    // An example: p=8, qlen=19, slen=3 and segmentation:
    //  {{0,3,6,9,12,15,18,-1},{1,4,7,10,13,16,-1,-1},{2,5,8,11,14,17,-1,-1}}
    if (size == 1) {
        int8_t *t = (int8_t*)q->qp;
        for (a = 0; a < m; ++a) {
            int i, k, nlen = slen * p;
            const int8_t *ma = mat + a * m;
            for (i = 0; i < slen; ++i)
                for (k = i; k < nlen; k += slen) // p iterations
                    *t++ = (k >= qlen? 0 : ma[query[k]]) + q->shift;
        }
    } else {
        int16_t *t = (int16_t*)q->qp;
        for (a = 0; a < m; ++a) {
            int i, k, nlen = slen * p;
            const int8_t *ma = mat + a * m;
            for (i = 0; i < slen; ++i)
                for (k = i; k < nlen; k += slen) // p iterations
                    *t++ = (k >= qlen? 0 : ma[query[k]]);
        }
    }
    return q;
}

kswr_t kswv::kswvScalar_u8(kswq_t *q, int tlen, const uint8_t *target,
                          int _o_del, int _e_del, int _o_ins, int _e_ins,
                          int xtra) // the first gap costs -(_o+_e)
{
    int slen, i, m_b, n_b, te = -1, gmax = 0, minsc, endsc;
    uint64_t *b;
    __m128i zero, oe_del, e_del, oe_ins, e_ins, shift, *H0, *H1, *E, *Hmax;
    kswr_t r;

#define __max_16(ret, xx) do { \
        (xx) = _mm_max_epu8((xx), _mm_srli_si128((xx), 8)); \
        (xx) = _mm_max_epu8((xx), _mm_srli_si128((xx), 4)); \
        (xx) = _mm_max_epu8((xx), _mm_srli_si128((xx), 2)); \
        (xx) = _mm_max_epu8((xx), _mm_srli_si128((xx), 1)); \
        (ret) = _mm_extract_epi16((xx), 0) & 0x00ff;        \
    } while (0)
    
    // initialization
    r = g_defr;
    minsc = (xtra & KSW_XSUBO)? xtra & 0xffff : 0x10000;
    endsc = (xtra & KSW_XSTOP)? xtra & 0xffff : 0x10000;
    m_b = n_b = 0; b = 0;   zero = _mm_set1_epi32(0);
    oe_del = _mm_set1_epi8(_o_del + _e_del);
    e_del = _mm_set1_epi8(_e_del);
    oe_ins = _mm_set1_epi8(_o_ins + _e_ins);
    e_ins = _mm_set1_epi8(_e_ins);
    shift = _mm_set1_epi8(q->shift);
    H0 = q->H0; H1 = q->H1; E = q->E; Hmax = q->Hmax;
    slen = q->slen;
    for (i = 0; i < slen; ++i) {
        _mm_store_si128(E + i, zero);
        _mm_store_si128(H0 + i, zero);
        _mm_store_si128(Hmax + i, zero);
    }
    // the core loop
    for (i = 0; i < tlen; ++i) {
        int j, k, cmp, imax;
        __m128i e, h, t, f = zero, max = zero, *S = q->qp + target[i] * slen; // s is the 1st score vector
        h = _mm_load_si128(H0 + slen - 1); // h={2,5,8,11,14,17,-1,-1} in the above example
        h = _mm_slli_si128(h, 1); // h=H(i-1,-1); << instead of >> because x64 is little-endian
        for (j = 0; LIKELY(j < slen); ++j) {
            /* SW cells are computed in the following order:
             *   H(i,j)   = max{H(i-1,j-1)+S(i,j), E(i,j), F(i,j)}
             *   E(i+1,j) = max{H(i,j)-q, E(i,j)-r}
             *   F(i,j+1) = max{H(i,j)-q, F(i,j)-r}
             */
            // compute H'(i,j); note that at the beginning, h=H'(i-1,j-1)
            h = _mm_adds_epu8(h, _mm_load_si128(S + j));
            h = _mm_subs_epu8(h, shift); // h=H'(i-1,j-1)+S(i,j)
            e = _mm_load_si128(E + j); // e=E'(i,j)
            h = _mm_max_epu8(h, e);
            h = _mm_max_epu8(h, f); // h=H'(i,j)
            max = _mm_max_epu8(max, h); // set max
            _mm_store_si128(H1 + j, h); // save to H'(i,j)
            // now compute E'(i+1,j)
            e = _mm_subs_epu8(e, e_del); // e=E'(i,j) - e_del
            t = _mm_subs_epu8(h, oe_del); // h=H'(i,j) - o_del - e_del
            e = _mm_max_epu8(e, t); // e=E'(i+1,j)
            _mm_store_si128(E + j, e); // save to E'(i+1,j)
            // now compute F'(i,j+1)
            f = _mm_subs_epu8(f, e_ins);
            t = _mm_subs_epu8(h, oe_ins); // h=H'(i,j) - o_ins - e_ins
            f = _mm_max_epu8(f, t);
            // get H'(i-1,j) and prepare for the next j
            h = _mm_load_si128(H0 + j); // h=H'(i-1,j)
        }
        // NB: we do not need to set E(i,j) as we disallow adjecent insertion and then deletion
        for (k = 0; LIKELY(k < 16); ++k) { // this block mimics SWPS3; NB: H(i,j) updated in the lazy-F loop cannot exceed max
            f = _mm_slli_si128(f, 1);
            for (j = 0; LIKELY(j < slen); ++j) {
                h = _mm_load_si128(H1 + j);
                h = _mm_max_epu8(h, f); // h=H'(i,j)
                _mm_store_si128(H1 + j, h);
                h = _mm_subs_epu8(h, oe_ins);
                f = _mm_subs_epu8(f, e_ins);
                cmp = _mm_movemask_epi8(_mm_cmpeq_epi8(_mm_subs_epu8(f, h), zero));
                if (UNLIKELY(cmp == 0xffff)) goto end_loop16;
            }
        }
end_loop16:
        //int k;for (k=0;k<16;++k)printf("%d ", ((uint8_t*)&max)[k]);printf("\n");
        __max_16(imax, max); // imax is the maximum number in max
        if (imax >= minsc) { // write the b array; this condition adds branching unfornately
            if (n_b == 0 || (int32_t)b[n_b-1] + 1 != i) { // then append
                if (n_b == m_b) {
                    m_b = m_b? m_b<<1 : 8;
                    b = (uint64_t*) realloc (b, 8 * m_b);
                }
                b[n_b++] = (uint64_t)imax<<32 | i;
            } else if ((int)(b[n_b-1]>>32) < imax) b[n_b-1] = (uint64_t)imax<<32 | i; // modify the last
        }
        if (imax > gmax) {
            gmax = imax; te = i; // te is the end position on the target
            for (j = 0; LIKELY(j < slen); ++j) // keep the H1 vector
                _mm_store_si128(Hmax + j, _mm_load_si128(H1 + j));
            if (gmax + q->shift >= 255 || gmax >= endsc) break;
        }
        S = H1; H1 = H0; H0 = S; // swap H0 and H1
    }
    r.score = gmax + q->shift < 255? gmax : 255;
    r.te = te;
    if (r.score != 255) { // get a->qe, the end of query match; find the 2nd best score
        int max = -1, tmp, low, high, qlen = slen * 16;
        uint8_t *t = (uint8_t*) Hmax;
        for (i = 0; i < qlen; ++i, ++t)
            if ((int)*t > max) max = *t, r.qe = i / 16 + i % 16 * slen;
            else if ((int)*t == max && (tmp = i / 16 + i % 16 * slen) < r.qe) r.qe = tmp; 
        if (b) {
            assert(q->max != 0);
            i = (r.score + q->max - 1) / q->max;
            low = te - i; high = te + i;
            for (i = 0; i < n_b; ++i) {
                int e = (int32_t)b[i];
                if ((e < low || e > high) && (int)(b[i]>>32) > r.score2)
                    r.score2 = b[i]>>32, r.te2 = e;
            }
        }
    }
    
#if MAXI
    fprintf(stderr, "score: %d, te: %d, qe: %d, score2: %d, te2: %d\n",
            r.score, r.te, r.qe, r.score2, r.te2);
#endif
    
    free(b);
    return r;
}

kswr_t kswv::kswvScalar_i16(kswq_t *q, int tlen, const uint8_t *target,
                            int _o_del, int _e_del, int _o_ins, int _e_ins,
                            int xtra) // the first gap costs -(_o+_e)
{
    int slen, i, m_b, n_b, te = -1, gmax = 0, minsc, endsc;
    uint64_t *b;
    __m128i zero, oe_del, e_del, oe_ins, e_ins, *H0, *H1, *E, *Hmax;
    kswr_t r;
#define SIMD16 8

#define __max_8(ret, xx) do { \
        (xx) = _mm_max_epi16((xx), _mm_srli_si128((xx), 8)); \
        (xx) = _mm_max_epi16((xx), _mm_srli_si128((xx), 4)); \
        (xx) = _mm_max_epi16((xx), _mm_srli_si128((xx), 2)); \
        (ret) = _mm_extract_epi16((xx), 0); \
    } while (0)

    // initialization
    r = g_defr;
    minsc = (xtra&KSW_XSUBO)? xtra&0xffff : 0x10000;
    endsc = (xtra&KSW_XSTOP)? xtra&0xffff : 0x10000;
    m_b = n_b = 0; b = 0;
    zero = _mm_set1_epi32(0);
    oe_del = _mm_set1_epi16(_o_del + _e_del);
    e_del = _mm_set1_epi16(_e_del);
    oe_ins = _mm_set1_epi16(_o_ins + _e_ins);
    e_ins = _mm_set1_epi16(_e_ins);
    H0 = q->H0; H1 = q->H1; E = q->E; Hmax = q->Hmax;
    slen = q->slen;
    for (i = 0; i < slen; ++i) {
        _mm_store_si128(E + i, zero);
        _mm_store_si128(H0 + i, zero);
        _mm_store_si128(Hmax + i, zero);
    }
    // the core loop
    for (i = 0; i < tlen; ++i) {
        int j, k, imax;
        __m128i e, t, h, f = zero, max = zero, *S = q->qp + target[i] * slen; // s is the 1st score vector
        h = _mm_load_si128(H0 + slen - 1); // h={2,5,8,11,14,17,-1,-1} in the above example
        h = _mm_slli_si128(h, 2);
        for (j = 0; LIKELY(j < slen); ++j) {

            h = _mm_adds_epi16(h, *S++);
            e = _mm_load_si128(E + j);
            h = _mm_max_epi16(h, e);
            h = _mm_max_epi16(h, f);
            max = _mm_max_epi16(max, h);
            _mm_store_si128(H1 + j, h);
            e = _mm_subs_epu16(e, e_del);
            t = _mm_subs_epu16(h, oe_del);
            e = _mm_max_epi16(e, t);
            _mm_store_si128(E + j, e);
            f = _mm_subs_epu16(f, e_ins);
            t = _mm_subs_epu16(h, oe_ins);
            f = _mm_max_epi16(f, t);
            h = _mm_load_si128(H0 + j);
        }
        
        for (k = 0; LIKELY(k < 16); ++k) {
            f = _mm_slli_si128(f, 2);
            for (j = 0; LIKELY(j < slen); ++j) {
                h = _mm_load_si128(H1 + j);
                h = _mm_max_epi16(h, f);
                _mm_store_si128(H1 + j, h);
                h = _mm_subs_epu16(h, oe_ins);
                f = _mm_subs_epu16(f, e_ins);
                if(UNLIKELY(!_mm_movemask_epi8(_mm_cmpgt_epi16(f, h)))) goto end_loop8;
            }
        }
        
end_loop8:
        __max_8(imax, max);
        if (imax >= minsc) {
            if (n_b == 0 || (int32_t)b[n_b-1] + 1 != i) {
                if (n_b == m_b) {
                    m_b = m_b? m_b<<1 : 8;
                    b = (uint64_t*)realloc(b, 8 * m_b);
                }
                b[n_b++] = (uint64_t)imax<<32 | i;
            } else if ((int)(b[n_b-1]>>32) < imax) b[n_b-1] = (uint64_t)imax<<32 | i; // modify the last
        }
        if (imax > gmax) {
            gmax = imax; te = i;
            for (j = 0; LIKELY(j < slen); ++j)
                _mm_store_si128(Hmax + j, _mm_load_si128(H1 + j));
            if (gmax >= endsc) break;
        }
        S = H1; H1 = H0; H0 = S;
    }
    
    r.score = gmax; r.te = te;
    {
        int max = -1, tmp, low, high, qlen = slen * 8;
        uint16_t *t = (uint16_t*)Hmax;
        for (i = 0, r.qe = -1; i < qlen; ++i, ++t)
            if ((int)*t > max) max = *t, r.qe = i / 8 + i % 8 * slen;
            else if ((int)*t == max && (tmp = i / 8 + i % 8 * slen) < r.qe) r.qe = tmp; 
        if (b) {
            assert(q->max != 0);
            i = (r.score + q->max - 1) / q->max;
            low = te - i; high = te + i;
            for (i = 0; i < n_b; ++i) {
                int e = (int32_t)b[i];
                if ((e < low || e > high) && (int)(b[i]>>32) > r.score2)
                    r.score2 = b[i]>>32, r.te2 = e;
            }
        }
    }

    free(b);
    return r;
}

// -------------------------------------------------------------
// kswc scalar, wrapper function, the interface.
//-------------------------------------------------------------
void kswv::kswvScalarWrapper(SeqPair *seqPairArray,
                             uint8_t *seqBufRef,
                             uint8_t *seqBufQer,
                             kswr_t* aln,
                             int numPairs,
                             int nthreads,
                             bool sw, int tid) {
    
    int8_t mat[25];
    bwa_fill_scmat(mat);

    int st = 0, ed = numPairs;    
    for (int i = st; i < ed; i++)
    {
        SeqPair *p = seqPairArray + i;
        kswr_t *myaln = aln + p->regid;
            
        uint8_t *target = seqBufRef + p->idr;
        uint8_t *query = seqBufQer + p->idq;

        int tlen = p->len1;
        int qlen = p->len2;
        int xtra = p->h0;

        kswq_t *q;
        kswr_t ks;
            
        int vw = (xtra & KSW_XBYTE)? 1 : 2;
        if (sw == 0) {
            assert(vw == 1);
            q = ksw_qinit((xtra & KSW_XBYTE)? 1 : 2, qlen, query, this->m, mat);
            ks = kswvScalar_u8(q, tlen, target,
                               o_del, e_del,
                               o_ins, e_ins,
                               xtra, tid, i);
            free(q);
        } else {
            assert(vw == 2);
            q = ksw_qinit(2, qlen, query, this->m, mat);
            ks = kswvScalar_i16(q, tlen, target,
                                o_del, e_del,
                                o_ins, e_ins,
                                xtra);
            free(q);
        }

        myaln->score = ks.score;
        myaln->tb = ks.tb;
        myaln->te = ks.te;
        myaln->qb = ks.qb;
        myaln->qe = ks.qe;
        myaln->score2 = ks.score2;
        myaln->te2 = ks.te2;
    }

}
#endif

/************************** standalone benchmark code *************************************/
/** This is a standalone code for the benchmarking purpose 
    By default it is disabled.
**/

#if MAINY
#define DEFAULT_MATCH 1
#define DEFAULT_MISMATCH -4
#define DEFAULT_OPEN 6
#define DEFAULT_EXTEND 1
#define DEFAULT_AMBIG -1

// #define MAX_NUM_PAIRS 1000
// #define MATRIX_MIN_CUTOFF -100000000
// #define LOW_INIT_VALUE (INT32_MIN/2)
// #define AMBIG 52

int spot = 42419;
double freq = 2.3*1e9;
int32_t w_match, w_mismatch, w_open, w_extend, w_ambig;
uint64_t SW_cells;
char *pairFileName;
FILE *pairFile;
int8_t h0 = 0;
double clock_freq;
//uint64_t prof[10][112], data, SW_cells2;


void parseCmdLine(int argc, char *argv[])
{
    int i;
    w_match = DEFAULT_MATCH;
    w_mismatch = DEFAULT_MISMATCH;
    w_open = DEFAULT_OPEN;
    w_extend = DEFAULT_EXTEND;
    w_ambig = DEFAULT_AMBIG;
    
    int pairFlag = 0;
    for(i = 1; i < argc; i+=2)
    {
        if(strcmp(argv[i], "-match") == 0)
        {
            w_match = atoi(argv[i + 1]);
        }
        if(strcmp(argv[i], "-mismatch") == 0) //penalty, +ve number
        {
            w_mismatch = atoi(argv[i + 1]);
        }
        if(strcmp(argv[i], "-ambig") == 0)
        {
            w_ambig = atoi(argv[i + 1]);
        }

        if(strcmp(argv[i], "-gapo") == 0)
        {
            w_open = atoi(argv[i + 1]);
        }
        if(strcmp(argv[i], "-gape") == 0)
        {
            w_extend = atoi(argv[i + 1]);
        }
        if(strcmp(argv[i], "-pairs") == 0)
        {
            pairFileName = argv[i + 1];
            pairFlag = 1;
        }
        if(strcmp(argv[i], "-h0") == 0)
        {
            h0 = atoi(argv[i + 1]);
        }
    }
    if(pairFlag == 0)
    {
        printf("ERROR! pairFileName not specified.\n");
        exit(EXIT_FAILURE);
    }
}

int loadPairs(SeqPair *seqPairArray, uint8_t *seqBufRef, uint8_t* seqBufQer, FILE *pairFile)
{
    static int32_t cnt = 0;
    int32_t numPairs = 0;
    while(numPairs < MAX_NUM_PAIRS_ALLOC)
    {
        int32_t xtra = 0;
        char temp[10];
        fgets(temp, 10, pairFile);
        sscanf(temp, "%x", &xtra);
        //printf("xtra: %d, %x, %s\n", xtra, xtra, temp);

        //if(!fgets((char *)(seqBuf + numPairs * 2 * MAX_SEQ_LEN), MAX_SEQ_LEN, pairFile))
        if(!fgets((char *)(seqBufRef + numPairs * this->maxRefLen), this->maxRefLen, pairFile))
        {
            break;
        }
        //if(!fgets((char *)(seqBuf + (numPairs * 2 + 1) * MAX_SEQ_LEN), MAX_SEQ_LEN, pairFile))
        if(!fgets((char *)(seqBufQer + numPairs * this->maxQerLen), this->maxQerLen, pairFile)) 
        {
            printf("ERROR! Odd number of sequences in %s\n", pairFileName);
            break;
        }

        SeqPair sp;
        sp.id = numPairs;
        // sp.seq1 = seqBuf + numPairs * 2 * MAX_SEQ_LEN;
        // sp.seq2 = seqBuf + (numPairs * 2 + 1) * MAX_SEQ_LEN;
        sp.len1 = strnlen((char *)(seqBufRef + numPairs * this->maxRefLen), this->maxRefLen) - 1;
        sp.len2 = strnlen((char *)(seqBufQer + numPairs * this->maxQerLen), this->maxQerLen) - 1;
        sp.h0 = xtra;
        // sp.score = 0;

        //uint8_t *seq1 = seqBuf + numPairs * 2 * MAX_SEQ_LEN;
        //uint8_t *seq2 = seqBuf + (numPairs * 2 + 1) * MAX_SEQ_LEN;
        uint8_t *seq1 = seqBufRef + numPairs * this->maxRefLen;
        uint8_t *seq2 = seqBufQer + numPairs * this->maxQerLen;

        for (int l=0; l<sp.len1; l++)
            seq1[l] -= 48;
        for (int l=0; l<sp.len2; l++)
            seq2[l] -= 48;

        seqPairArray[numPairs] = sp;
        numPairs++;
        // SW_cells += (sp.len1 * sp.len2);
    }
    // fclose(pairFile);
    return numPairs;
}

// profiling stats
uint64_t find_stats(uint64_t *val, int nt, double &min, double &max, double &avg)
{
    min = 1e10;
    max = 0;
    avg = 0;
    for (int i=0; i<nt; i++) {
        avg += val[i];
        if (max < val[i]) max = val[i];
        if (min > val[i]) min = val[i];     
    }
    avg /= nt;
}

int main(int argc, char *argv[])
{

#ifdef VTUNE_ANALYSIS
    printf("Vtune analysis enabled....\n");
    __itt_pause();
#endif
    FILE *fsam = fopen("fsam.txt", "w");    
    kswv *mate;

    parseCmdLine(argc, argv);

    SeqPair *seqPairArray = (SeqPair *)_mm_malloc((MAX_NUM_PAIRS + SIMD_WIDTH8) * sizeof(SeqPair), 64);
    uint8_t *seqBufRef = NULL, *seqBufQer = NULL;
    seqBufRef = (uint8_t *)_mm_malloc((this->maxRefLen * MAX_NUM_PAIRS + MAX_LINE_LEN)
                                      * sizeof(int8_t), 64);
    seqBufQer = (uint8_t *)_mm_malloc((this->maxQerLen * MAX_NUM_PAIRS + MAX_LINE_LEN)
                                      * sizeof(int8_t), 64);

    kswr_t *aln = NULL;
    aln = (kswr_t *) _mm_malloc ((MAX_NUM_PAIRS + SIMD_WIDTH8) * sizeof(kswr_t), 64);
    
    if (seqBufRef == NULL || seqBufQer == NULL || aln == NULL)
    {
        printf("Memory not allocated\nExiting...\n");
        exit(EXIT_FAILURE);
    } else {
        printf("Memory allocated: %0.2lf MB\n",
               ((int64_t)(this->maxRefLen + this->maxQerLen ) * MAX_NUM_PAIRS + MAX_LINE_LEN)/1e6);
    }
    uint64_t tim = __rdtsc(), readTim = 0;
    
    int32_t numThreads = 1;
#pragma omp parallel
    {
        int32_t tid = omp_get_thread_num();
        int32_t nt = omp_get_num_threads();
        if(tid == (nt - 1))
        {
            numThreads = nt;
        }
    }
    numThreads =1 ;
    //printf("Done reading input file!!, numPairs: %d, nt: %d\n",
    //     numPairs, numThreads);

#if SORT_PAIRS     // disbaled in bwa-mem2 (only used in separate benchmark sw code)
    printf("\tSorting is enabled !!\n");
#endif

#if MAXI
    printf("\tResults printing (on console) is enabled.....\n");
#endif

    tim = __rdtsc();
    sleep(1);
    freq = __rdtsc() - tim;

    int numPairs = 0, totNumPairs = 0;
    FILE *pairFile = fopen(pairFileName, "r");
    if(pairFile == NULL)
    {
        fprintf(stderr, "Could not open file: %s\n", pairFileName);
        exit(EXIT_FAILURE);
    }

    // BandedPairWiseSW *pwsw = new BandedPairWiseSW(w_match, w_mismatch, w_open,
    //                                            w_extend, w_ambig, end_bonus);
    kswv *pwsw = new kswv(w_open, w_extend, w_open, w_extend, w_match, w_mismatch, numThreads);
    

    int64_t myTicks = 0;
    printf("Processor freq: %0.2lf MHz\n", freq/1e6);
    printf("Executing int8 code....\n");
#if VEC
    printf("Executing AVX512 vectorized code!!\n");
    
    while (1) {
        uint64_t tim = __rdtsc();

        //printf("Loading current batch of pairs..\n");
        numPairs = loadPairs(seqPairArray, seqBufRef, seqBufQer, pairFile);
        totNumPairs += numPairs;
#if STAT
        printf("Loading done, numPairs: %d\n", numPairs);      
        if (totNumPairs > spot) spot -= totNumPairs - numPairs;
        else continue;
#endif
        readTim += __rdtsc() - tim;
        if (numPairs == 0) break;

        tim = __rdtsc();
        int phase = 0;
        pwsw->getScores8(seqPairArray, seqBufRef, seqBufQer, aln, numPairs, numThreads, phase);
        // pwsw->getScores16(seqPairArray, seqBufRef, seqBufQer, aln, numPairs, numThreads, phase);
        myTicks += __rdtsc() - tim;

#if STAT
        for (int l=0; l<10; l++)
        {
            // SeqPair r = seqPairArray[l];
            kswr_t r = aln[l];
            fprintf(stderr, "%d %d %d %d %d %d %d\n", r.score, r.tb, r.te, r.qb, r.qe, r.score2, r.te2);
        }       
        break;
#endif
        
#if MAXI
        // printf("Execution complete!!, writing output!\n");
        //for (int l=0; l<numPairs; l++)
        //{
        //  // SeqPair r = seqPairArray[l];
        //  kswr_t r = aln[l];
        //  fprintf(stderr, "%d %d %d %d %d %d %d\n", r.score, r.tb, r.te, r.qb, r.qe, r.score2, r.te2);
        //}
        // printf("Vector code: Writing output completed!!!\n\n");
        // printf("Vector code -- Wrote output to the file\n");
#endif
    }
    
    // int64_t myTicks = 0;//pwsw->getTicks();
    printf("Read time  = %0.2lf\n", readTim/freq);
    printf("Overall SW cycles = %ld, %0.2lf\n", myTicks, myTicks*1.0/freq);
    printf("SW cells(T)  = %ld\n", SW_cells);
    printf("SW cells(||)  = %ld\n", SW_cells2);
    printf("SW GCUPS  = %lf\n", SW_cells * freq / myTicks);
    
    {
        printf("More stats:\n");
        // double freq = 2.3*1e9;
        double min, max, avg;
        find_stats(prof[1], numThreads, min, max, avg);
        printf("Time in pre-processing: %0.2lf (%0.2lf, %0.2lf)\n",
               avg*1.0/freq, min*1.0/freq, max*1.0/freq);
        find_stats(prof[0], numThreads, min, max, avg);
        printf("Time spent in smithWaterman(): %0.2lf (%0.2lf, %0.2lf)\n",
               avg*1.0/freq, min*1.0/freq, max*1.0/freq);
        printf("\nTotal cells computed: %ld, %0.2lf\n",
               prof[2][0], prof[2][0]*1.0/(totNumPairs));
        printf("\tTotal useful cells computed: %ld, %0.2lf\n",
               prof[3][0], prof[3][0]*1.0/(totNumPairs));
        // printf("Total bp read from memory: %ld\n", data);
        printf("Computations after exit: %ld\n", prof[4][0]);
        printf("Cumulative seq1/2 len: %ld, %ld\n", prof[4][1], prof[4][2]);
    
#if 1
        printf("\nDebugging info:\n");
        printf("Time taken for DP loop: %0.2lf\n", prof[DP][0]*1.0/freq);
        printf("Time taken for DP loop upper part: %0.2lf\n", prof[DP3][0]*1.0/freq);   
        printf("Time taken for DP inner loop: %0.2lf\n", prof[DP1][0]*1.0/freq);
        printf("Time taken for DP loop lower part: %ld\n", prof[DP2][0]);
#endif
    }

    
#else
    printf("Executing scalar code!!\n");
    while (1) {
        uint64_t tim = __rdtsc();
        numPairs = loadPairs(seqPairArray, seqBufRef, seqBufQer, pairFile);
        totNumPairs += numPairs;
#if STAT
        printf("Loading done, numPairs: %d\n", numPairs);
        if (totNumPairs > spot) spot -= totNumPairs - numPairs;
        else continue;
#endif
        readTim += __rdtsc() - tim;
        if (numPairs == 0) break;

        tim = __rdtsc();
        pwsw->kswvScalarWrapper(seqPairArray,
                               seqBufRef,
                               seqBufQer,
                               aln,
                               numPairs,
                               numThreads);
        myTicks += __rdtsc() - tim;
#if STAT
        for (int l=0; l<10; l++)
        {
            // SeqPair r = seqPairArray[l];
            kswr_t r = aln[l];
            fprintf(stderr, "%d %d %d %d %d %d %d\n", r.score, r.tb, r.te, r.qb, r.qe, r.score2, r.te2);
        }       
        break;
#endif
        
    } // while
    
    printf("Read time  = %0.2lf\n", readTim/freq);
    printf("Overall SW cycles = %ld, %0.2lf\n", myTicks, myTicks*1.0/freq);
    printf("Time taken for DP loop lower part: %ld \n", prof[DP2][0]);

#if 1
        printf("\nDebugging info:\n");
        printf("Time taken for DP loop: %0.2lf\n", prof[DP][0]*1.0/freq);
        printf("Time taken for DP loop upper part: %0.2lf\n", prof[DP3][0]*1.0/freq);   
        printf("Time taken for DP inner loop: %0.2lf\n", prof[DP1][0]*1.0/freq);
        printf("Time taken for DP loop lower part: %ld\n", prof[DP2][0]);
#endif

#endif


#ifdef VTUNE_ANALYSIS
    printf("Vtune analysis enabled....\n");
#endif
        
    // free memory
    _mm_free(seqPairArray);
    _mm_free(seqBufRef);
    _mm_free(seqBufQer);
    _mm_free(aln);
    
    fclose(pairFile);
    fclose(fsam);
    return 1;
}

#endif  // MAINY

/* Per-tier factory function. Compiled into each KERNEL_VARIANT build of
 * this TU; the symbol is mangled by kernel_dispatch.h to
 * make_kswv_kernel_<tier>. On arm64 (no KERNEL_VARIANT) this is the
 * unmangled make_kswv_kernel.
 *
 * Returns Ikswv* (not unique_ptr) because extern "C" disallows non-POD
 * return types. The dispatcher in simd_dispatch.cpp wraps it into
 * unique_ptr at the call site. */
extern "C" Ikswv *make_kswv_kernel(
    int o_del, int e_del, int o_ins, int e_ins,
    int8_t w_match, int8_t w_mismatch,
    int numThreads, int32_t maxRefLen, int32_t maxQerLen)
{
    return new kswv(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                    numThreads, maxRefLen, maxQerLen);
}

/* Mat-aware 10-arg per-tier factory (issue 173). Mangled by
 * kernel_dispatch.h to make_kswv_kernel_<tier>_mat (unmangled
 * make_kswv_kernel_mat on arm64). Constructs via the mat-aware ctor so the
 * freed cell is detected; mat25 == nullptr reproduces the 9-arg behavior, and
 * meth_cpg selects the --meth-context cpg detection (see make_kswv). */
extern "C" Ikswv *make_kswv_kernel_mat(
    int o_del, int e_del, int o_ins, int e_ins,
    int8_t w_match, int8_t w_mismatch,
    int numThreads, int32_t maxRefLen, int32_t maxQerLen,
    const int8_t *mat25, bool meth_cpg)
{
    return new kswv(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                    numThreads, maxRefLen, maxQerLen, mat25, meth_cpg);
}
