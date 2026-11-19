/* SPDX-License-Identifier: MIT */

/* BAM SEQ (4 bits per base, two bases per byte, the first in the high nibble)
 * packed straight from a read's nt4 codes, forward or reverse-complemented.
 *
 * The codes are the ones the SAM text encoders take (0..3 = ACGT, 4 = N, and
 * anything above 4 clamped to N as sam_encode.cpp's SAM_NT_CLAMP4 does), and the
 * nibbles are htslib's seq_nt16_table values for the letters those encoders
 * write: A 1, C 2, G 4, T 8, N 15. So the bytes are the ones bam_set1 packs from
 * the SAM text of the same bases. An odd length leaves the last byte's low
 * nibble 0, as bam_set1 does.
 *
 * `dst` holds (n + 1) / 2 bytes and must not overlap `src`. No load or store
 * leaves [0, n) of src or [0, (n + 1) / 2) of dst. */

#ifndef BWAMEM3_BAM_SEQ_PACK_H
#define BWAMEM3_BAM_SEQ_PACK_H

#include <stddef.h>
#include <stdint.h>

#if defined(__aarch64__) && defined(__ARM_NEON)   /* vqtbl1q_u8 is A64-only */
#  include <arm_neon.h>
#  define BWAMEM3_BAM_SEQ_PACK_IMPL 1   /* NEON */
#elif defined(__SSSE3__)
#  include <tmmintrin.h>
#  define BWAMEM3_BAM_SEQ_PACK_IMPL 2   /* SSSE3 and up */
#else
#  define BWAMEM3_BAM_SEQ_PACK_IMPL 0   /* scalar */
#endif

namespace bwamem3 {

/* nt4 code -> nibble; codes 5..15 are never looked up (clamped to 4 first). */
static const uint8_t bam_nib_fwd_lut[16] = { 1, 2, 4, 8, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15 };
static const uint8_t bam_nib_rev_lut[16] = { 8, 4, 2, 1, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15 };

static inline uint8_t bam_nib_fwd(uint8_t c) { return bam_nib_fwd_lut[c <= 4 ? c : 4]; }
static inline uint8_t bam_nib_rev(uint8_t c) { return bam_nib_rev_lut[c <= 4 ? c : 4]; }

/* dst = the packed SEQ of src[0, n). */
static inline void bam_pack_seq_fwd(uint8_t *dst, const uint8_t *src, size_t n)
{
    size_t i = 0;
#if BWAMEM3_BAM_SEQ_PACK_IMPL == 1
    const uint8x16_t lut = vld1q_u8(bam_nib_fwd_lut), four = vdupq_n_u8(4);
    for (; i + 16 <= n; i += 16) {
        /* 16 nibbles; as 8 little-endian u16 lanes each is first | second << 8,
         * and (lane << 4) + (lane >> 8) has first << 4 | second in its low byte */
        const uint16x8_t p = vreinterpretq_u16_u8(vqtbl1q_u8(lut, vminq_u8(vld1q_u8(src + i), four)));
        vst1_u8(dst + (i >> 1), vmovn_u16(vsraq_n_u16(vshlq_n_u16(p, 4), p, 8)));
    }
#elif BWAMEM3_BAM_SEQ_PACK_IMPL == 2
    const __m128i lut = _mm_loadu_si128((const __m128i *) bam_nib_fwd_lut), four = _mm_set1_epi8(4);
    const __m128i mul = _mm_set1_epi16(0x0110); /* first * 16 + second * 1, at most 255 */
    for (; i + 16 <= n; i += 16) {
        const __m128i nib = _mm_shuffle_epi8(lut, _mm_min_epu8(_mm_loadu_si128((const __m128i *) (src + i)), four));
        const __m128i p = _mm_maddubs_epi16(nib, mul);
        _mm_storel_epi64((__m128i *) (dst + (i >> 1)), _mm_packus_epi16(p, p));
    }
#endif
    for (; i + 1 < n; i += 2) dst[i >> 1] = (uint8_t) (bam_nib_fwd(src[i]) << 4 | bam_nib_fwd(src[i + 1]));
    if (i < n) dst[i >> 1] = (uint8_t) (bam_nib_fwd(src[i]) << 4);
}

/* dst = the packed SEQ of the reverse complement of src[0, n): base j of the
 * output is the complement of src[n - 1 - j]. */
static inline void bam_pack_seq_rev(uint8_t *dst, const uint8_t *src, size_t n)
{
    size_t i = 0;
#if BWAMEM3_BAM_SEQ_PACK_IMPL == 1
    static const uint8_t rev_idx[16] = { 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0 };
    const uint8x16_t lut = vld1q_u8(bam_nib_rev_lut), four = vdupq_n_u8(4), rev = vld1q_u8(rev_idx);
    for (; i + 16 <= n; i += 16) {
        const uint8x16_t v = vqtbl1q_u8(vld1q_u8(src + n - 16 - i), rev);
        const uint16x8_t p = vreinterpretq_u16_u8(vqtbl1q_u8(lut, vminq_u8(v, four)));
        vst1_u8(dst + (i >> 1), vmovn_u16(vsraq_n_u16(vshlq_n_u16(p, 4), p, 8)));
    }
#elif BWAMEM3_BAM_SEQ_PACK_IMPL == 2
    const __m128i lut = _mm_loadu_si128((const __m128i *) bam_nib_rev_lut), four = _mm_set1_epi8(4);
    const __m128i mul = _mm_set1_epi16(0x0110);
    const __m128i rev = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
    for (; i + 16 <= n; i += 16) {
        const __m128i v = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i *) (src + n - 16 - i)), rev);
        const __m128i p = _mm_maddubs_epi16(_mm_shuffle_epi8(lut, _mm_min_epu8(v, four)), mul);
        _mm_storel_epi64((__m128i *) (dst + (i >> 1)), _mm_packus_epi16(p, p));
    }
#endif
    for (; i + 1 < n; i += 2)
        dst[i >> 1] = (uint8_t) (bam_nib_rev(src[n - 1 - i]) << 4 | bam_nib_rev(src[n - 2 - i]));
    if (i < n) dst[i >> 1] = (uint8_t) (bam_nib_rev(src[n - 1 - i]) << 4);
}

}  // namespace bwamem3

#endif /* BWAMEM3_BAM_SEQ_PACK_H */
