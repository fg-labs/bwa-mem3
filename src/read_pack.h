/* Read bases held two bits a base between ingest and alignment.
 *
 * The pipeline keeps more than one batch of reads resident: the batch being
 * aligned and the one the reader has ready (plus, briefly, the one being
 * written). Each read's bases were one ASCII byte a base in the batch's read
 * arena for that whole time. The reader now stores a read whose every base is
 * one of the four uppercase bytes A, C, G, T as two bits a base (bseq1_t
 * seq_packed == BSEQ_SEQ_PACKED), a quarter of the bytes. Every other read
 * (an N, any IUPAC code, a lowercase base, a control byte, an empty read)
 * keeps its ASCII bytes exactly as read: two bits cannot hold those, and the
 * fallback is per read, so nothing about such a read changes.
 *
 * Exactness. Packing is restricted to uppercase A/C/G/T so that unpacking
 * gives back the very bytes the reader saw, not merely the same nt4 codes:
 * the map A->0, C->1, G->2, T->3 is a bijection on those four bytes. The
 * process step unpacks every packed read of a batch before anything reads its
 * bases (fastmap.cpp, step 1), so every consumer from there on sees the same
 * bytes, the same length and the same NUL terminator as before. The only
 * readers of packed bases are the read step's own: the --meth projection and
 * the --dedup-reads pre-pass, which handle the packed form explicitly.
 *
 * Layout: base i in bits 2*(i%4) of byte i/4; the unused high bits of the
 * last byte are zero, so two packed reads of the same length hold equal bytes
 * exactly when their bases are equal. */
#ifndef READ_PACK_H
#define READ_PACK_H

#include <stddef.h>
#include <stdint.h>
#include <string.h>
/* arm64 first: its builds define __SSSE3__ for sse2neon (Makefile). */
#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#define READ_PACK_NEON_ 1
#elif (defined(__x86_64__) || defined(__i386__)) && defined(__SSSE3__)
#include <tmmintrin.h>
#define READ_PACK_SSSE3_ 1
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* The bseq1_t.seq_packed values (BSEQ_SEQ_*) are defined in bwa.h, beside the field. */

static inline size_t read_pack_bytes(size_t l) { return (l + 3) >> 2; }

/* Code of a byte: 0..3 for A/C/G/T, 4 (bit 2 set) for anything else. */
#define RP_CODE_(x) ((x) == 'A' ? 0 : (x) == 'C' ? 1 : (x) == 'G' ? 2 : (x) == 'T' ? 3 : 4)
#define RP_CODE4_(b) RP_CODE_(b), RP_CODE_((b) + 1), RP_CODE_((b) + 2), RP_CODE_((b) + 3)
#define RP_CODE16_(b) RP_CODE4_(b), RP_CODE4_((b) + 4), RP_CODE4_((b) + 8), RP_CODE4_((b) + 12)
#define RP_CODE64_(b) RP_CODE16_(b), RP_CODE16_((b) + 16), RP_CODE16_((b) + 32), RP_CODE16_((b) + 48)
static const uint8_t read_pack_code_[256] = {
	RP_CODE64_(0), RP_CODE64_(64), RP_CODE64_(128), RP_CODE64_(192)
};

/* The four ASCII bases a packed byte holds, in order. 'A' + {0, 2, 6, 19}. */
#define RP_BASE_(c) (char)(65 + 2 * (c) + 2 * ((c) >= 2) + 11 * ((c) == 3))
#define RP_QUAD_(b) { RP_BASE_((b) & 3), RP_BASE_(((b) >> 2) & 3), RP_BASE_(((b) >> 4) & 3), RP_BASE_(((b) >> 6) & 3) }
#define RP_QUAD4_(b) RP_QUAD_(b), RP_QUAD_((b) + 1), RP_QUAD_((b) + 2), RP_QUAD_((b) + 3)
#define RP_QUAD16_(b) RP_QUAD4_(b), RP_QUAD4_((b) + 4), RP_QUAD4_((b) + 8), RP_QUAD4_((b) + 12)
#define RP_QUAD64_(b) RP_QUAD16_(b), RP_QUAD16_((b) + 16), RP_QUAD16_((b) + 32), RP_QUAD16_((b) + 48)
static const char read_pack_quad_[256][4] = {
	RP_QUAD64_(0), RP_QUAD64_(64), RP_QUAD64_(128), RP_QUAD64_(192)
};

/* Pack the l bytes at src into read_pack_bytes(l) bytes at dst. Returns 1 when
 * every byte is A, C, G or T (uppercase); otherwise 0, and dst holds nothing
 * meaningful. */
static inline int read_pack_acgt(const char *src, size_t l, uint8_t *dst)
{
	const uint8_t *s = (const uint8_t *)src;
	unsigned bad = 0;
	size_t i = 0, j = 0;
	/* 16 bases at a time: a byte is valid when it equals one of the four
	 * bases, and its code is a 16-entry lookup on its low nibble (A 1, C 3,
	 * G 7, T 4 are distinct); invalid bytes get some code, but then the read
	 * is refused. The codes are then folded four to a byte as the scalar loop
	 * below does. */
#if defined(READ_PACK_SSSE3_)
	{
		const __m128i bA = _mm_set1_epi8('A'), bC = _mm_set1_epi8('C');
		const __m128i bG = _mm_set1_epi8('G'), bT = _mm_set1_epi8('T');
		const __m128i lo = _mm_set1_epi8(0x0F);
		const __m128i tbl = _mm_setr_epi8(0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0);
		const __m128i m14 = _mm_set1_epi16(0x0401);      /* c0 + 4 c1 */
		const __m128i m116 = _mm_set1_epi32(0x00100001); /* p0 + 16 p1 */
		const __m128i gather = _mm_setr_epi8(0, 4, 8, 12, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1);
		__m128i ok = _mm_set1_epi8(-1);
		for (; i + 16 <= l; i += 16, j += 4) {
			const __m128i v = _mm_loadu_si128((const __m128i *)(s + i));
			const __m128i any = _mm_or_si128(_mm_or_si128(_mm_cmpeq_epi8(v, bA), _mm_cmpeq_epi8(v, bC)),
			                                 _mm_or_si128(_mm_cmpeq_epi8(v, bG), _mm_cmpeq_epi8(v, bT)));
			ok = _mm_and_si128(ok, any);
			const __m128i c = _mm_shuffle_epi8(tbl, _mm_and_si128(v, lo));
			const __m128i q = _mm_madd_epi16(_mm_maddubs_epi16(c, m14), m116);
			const uint32_t w = (uint32_t)_mm_cvtsi128_si32(_mm_shuffle_epi8(q, gather));
			memcpy(dst + j, &w, 4);
		}
		bad |= _mm_movemask_epi8(ok) == 0xFFFF ? 0u : 4u;
	}
#elif defined(READ_PACK_NEON_)
	{
		const uint8x16_t bA = vdupq_n_u8('A'), bC = vdupq_n_u8('C');
		const uint8x16_t bG = vdupq_n_u8('G'), bT = vdupq_n_u8('T');
		static const uint8_t tbl_[16] = {0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0};
		const uint8x16_t tbl = vld1q_u8(tbl_);
		uint8x16_t ok = vdupq_n_u8(0xFF);
		for (; i + 16 <= l; i += 16, j += 4) {
			const uint8x16_t v = vld1q_u8(s + i);
			ok = vandq_u8(ok, vorrq_u8(vorrq_u8(vceqq_u8(v, bA), vceqq_u8(v, bC)),
			                           vorrq_u8(vceqq_u8(v, bG), vceqq_u8(v, bT))));
			const uint8x16_t c = vqtbl1q_u8(tbl, vandq_u8(v, vdupq_n_u8(0x0F)));
			uint16x8_t h = vreinterpretq_u16_u8(c);
			h = vandq_u16(vsraq_n_u16(h, h, 6), vdupq_n_u16(0x0F));    /* c0 | c1 << 2 */
			uint32x4_t w = vreinterpretq_u32_u16(h);
			w = vandq_u32(vsraq_n_u32(w, w, 12), vdupq_n_u32(0xFF));  /* p0 | p1 << 4 */
			const uint8x8_t b = vmovn_u16(vcombine_u16(vmovn_u32(w), vmovn_u32(w)));
			const uint32_t o = vget_lane_u32(vreinterpret_u32_u8(b), 0);
			memcpy(dst + j, &o, 4);
		}
		bad |= vminvq_u8(ok) == 0xFF ? 0u : 4u;
	}
#endif
	for (; i + 4 <= l; i += 4, ++j) {
		const unsigned c0 = read_pack_code_[s[i]], c1 = read_pack_code_[s[i + 1]];
		const unsigned c2 = read_pack_code_[s[i + 2]], c3 = read_pack_code_[s[i + 3]];
		bad |= c0 | c1 | c2 | c3;
		dst[j] = (uint8_t)((c0 & 3) | (c1 & 3) << 2 | (c2 & 3) << 4 | (c3 & 3) << 6);
	}
	if (i < l) {
		unsigned v = 0;
		for (unsigned k = 0; i < l; ++i, ++k) {
			const unsigned c = read_pack_code_[s[i]];
			bad |= c;
			v |= (c & 3) << (2 * k);
		}
		dst[j] = (uint8_t)v;
	}
	return (bad & 4) == 0;
}

/* Write the l bases packed at src to dst as ASCII, then a NUL (l + 1 bytes). */
static inline void read_unpack_acgt(const uint8_t *src, size_t l, char *dst)
{
	const size_t n4 = l >> 2;
	size_t j = 0;
	/* 16 bases at a time: copy each packed byte to four lanes, keep lane k's
	 * two bits in place (mask 3 << 2k), and fold both nibbles into one index:
	 * lanes 0 and 1 hold 0..3 or 0,4,8,12 in the low nibble, lanes 2 and 3 the
	 * same in the high one, so one 16-entry lookup gives the base. */
#if defined(READ_PACK_SSSE3_)
	{
		const __m128i spread = _mm_setr_epi8(0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3);
		const __m128i keep = _mm_set1_epi32((int)0xC0300C03u);
		const __m128i lo = _mm_set1_epi8(0x0F);
		const __m128i tbl = _mm_setr_epi8('A', 'C', 'G', 'T', 'C', 0, 0, 0, 'G', 0, 0, 0, 'T', 0, 0, 0);
		for (; j + 4 <= n4; j += 4) {
			uint32_t w;
			memcpy(&w, src + j, 4);
			const __m128i x = _mm_and_si128(_mm_shuffle_epi8(_mm_cvtsi32_si128((int)w), spread), keep);
			const __m128i idx = _mm_or_si128(_mm_and_si128(x, lo), _mm_and_si128(_mm_srli_epi16(x, 4), lo));
			_mm_storeu_si128((__m128i *)(dst + 4 * j), _mm_shuffle_epi8(tbl, idx));
		}
	}
#elif defined(READ_PACK_NEON_)
	{
		static const uint8_t spread_[16] = {0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3};
		static const uint8_t tbl_[16] = {'A', 'C', 'G', 'T', 'C', 0, 0, 0, 'G', 0, 0, 0, 'T', 0, 0, 0};
		const uint8x16_t spread = vld1q_u8(spread_), tbl = vld1q_u8(tbl_);
		const uint8x16_t keep = vreinterpretq_u8_u32(vdupq_n_u32(0xC0300C03u));
		for (; j + 4 <= n4; j += 4) {
			uint32_t w;
			memcpy(&w, src + j, 4);
			const uint8x16_t x = vandq_u8(vqtbl1q_u8(vreinterpretq_u8_u32(vdupq_n_u32(w)), spread), keep);
			const uint8x16_t idx = vorrq_u8(vandq_u8(x, vdupq_n_u8(0x0F)), vshrq_n_u8(x, 4));
			vst1q_u8((uint8_t *)dst + 4 * j, vqtbl1q_u8(tbl, idx));
		}
	}
#endif
	for (; j < n4; ++j) memcpy(dst + 4 * j, read_pack_quad_[src[j]], 4);
	for (size_t i = 4 * n4; i < l; ++i) dst[i] = read_pack_quad_[src[n4]][i - 4 * n4];
	dst[l] = '\0';
}

/* Replace every base of code `from` by code `to` in a packed read of l bases
 * (the --meth C->T / G->A projection). The zero padding bits of the last byte
 * are code 0 (A) and must stay 0, so `from` may not be 0 (callers pass from
 * in {1, 2}); `to` is free, since only codes equal to `from` change. */
static inline void read_pack_replace(uint8_t *p, size_t l, unsigned from, unsigned to)
{
	const size_t nb = read_pack_bytes(l);
	for (size_t j = 0; j < nb; ++j) {
		unsigned v = p[j];
		for (unsigned k = 0; k < 8; k += 2)
			if (((v >> k) & 3) == from) v = (v & ~(3u << k)) | (to << k);
		p[j] = (uint8_t)v;
	}
}

#ifdef __cplusplus
}
#endif

#endif /* READ_PACK_H */
