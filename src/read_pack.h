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
	for (size_t j = 0; j < n4; ++j) memcpy(dst + 4 * j, read_pack_quad_[src[j]], 4);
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
