/* The MIT License

   Copyright (c) 2011 by Attractive Chaos <attractor@live.co.uk>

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

   Modified Copyright (C) 2020 Intel Corporation, Heng Li.
   Contacts: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
   Heng Li <hli@jimmy.harvard.edu> 
*/

#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <assert.h>

/* Per-tier symbol mangling: must come before ksw.h (which re-includes it,
 * but the include guard makes the second inclusion a no-op) and before any
 * function definitions so that kernel TU compiles (KERNEL_VARIANT=_avx2 etc.)
 * rename every ksw_* definition to its tier-mangled equivalent. */
#include "kernel_dispatch.h"

/* SIMD compatibility for ARM/x86 */
#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
    #include "simd_compat.h"
#else
    #include <emmintrin.h>
    #include <smmintrin.h>   /* _mm_testz_si128 (SSE4.1, the x86 floor) */
    #if defined(__SSSE3__)
        #include <tmmintrin.h>
    #endif
#endif

#include "ksw.h"
#include "macro.h"
#include "utils.h"   // xassert — bounds guard for the wavefront direction-byte store

#ifdef USE_MALLOC_WRAPPERS
#  include "malloc_wrap.h"
#endif

/* LIKELY/UNLIKELY come from macro.h (included above). */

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
static kswq_t *ksw_qinit(int size, int qlen, const uint8_t *query, int m, const int8_t *mat)
{
	kswq_t *q;
	int slen, a, tmp, p;

	size = size > 1? 2 : 1;
	p = 8 * (3 - size); // # values per __m128i
	slen = (qlen + p - 1) / p; // segmented length
	q = (kswq_t*)malloc(sizeof(kswq_t) + 256 + 16 * slen * (m + 4)); // a single block of memory
    xassert(q != NULL, "out of memory: q");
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

static kswr_t ksw_u8(kswq_t *q, int tlen, const uint8_t *target,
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
    	(ret) = _mm_extract_epi16((xx), 0) & 0x00ff; \
	} while (0)

	// initialization
	r = g_defr;
	minsc = (xtra & KSW_XSUBO)? xtra & 0xffff : 0x10000;
	endsc = (xtra & KSW_XSTOP)? xtra & 0xffff : 0x10000;
	m_b = n_b = 0; b = 0;
	zero = _mm_set1_epi32(0);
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
		int j, k, imax;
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
		/* The lazy-F loop stops once no lane's carried F, less e_ins, beats H - (o_ins + e_ins),
		 * with H as stored before this pass's carried F raises it (the main loop's H, or one an
		 * earlier pass raised): that H's own F was already carried forward, so the carried F has
		 * nothing left to add. Testing against the raised H instead gives the same answer when
		 * o_ins > 0 (with o_ins + e_ins within the lane), but at o_ins == 0 it holds with equality
		 * right after F raised H and stops before F crosses into the next stripe. */
		for (k = 0; LIKELY(k < 16); ++k) { // this block mimics SWPS3; NB: H(i,j) updated in the lazy-F loop cannot exceed max
			f = _mm_slli_si128(f, 1);
			for (j = 0; LIKELY(j < slen); ++j) {
				h = _mm_load_si128(H1 + j);
				_mm_store_si128(H1 + j, _mm_max_epu8(h, f)); // H'(i,j)
				h = _mm_subs_epu8(h, oe_ins);
				f = _mm_subs_epu8(f, e_ins);
				/* Stop when the saturating F - (H - (o_ins + e_ins)) is zero in every lane. Both forms
				 * below test exactly that; which is faster depends on the tier (measured with clang 19:
				 * the ptest form is faster on NEON and on most SSE4.1/AVX2 hosts; AVX-512BW keeps
				 * compare-and-movemask, which clang lowers to a mask compare and kortest and which was
				 * faster on Sapphire Rapids, though Zen 4 preferred ptest there). */
#if defined(__AVX512BW__)
				if (UNLIKELY(_mm_movemask_epi8(_mm_cmpeq_epi8(_mm_subs_epu8(f, h), zero)) == 0xffff)) goto end_loop16;
#else
				t = _mm_subs_epu8(f, h);
				if (UNLIKELY(_mm_testz_si128(t, t))) goto end_loop16;
#endif
			}
		}
end_loop16:
		__max_16(imax, max); // imax is the maximum number in max

		if (imax >= minsc) { // write the b array; this condition adds branching unfornately
			if (n_b == 0 || (int32_t)b[n_b-1] + 1 != i) { // then append
				if (n_b == m_b) {
					m_b = m_b? m_b<<1 : 8;
					b = (uint64_t*) realloc (b, 8 * m_b);
					xassert(b != NULL, "out of memory: b");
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
		//printf("%d,%d\n", max, gmax);
		if (b) {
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

static kswr_t ksw_i16(kswq_t *q, int tlen, const uint8_t *target, int _o_del, int _e_del, int _o_ins, int _e_ins, int xtra) // the first gap costs -(_o+_e)
{
	int slen, i, m_b, n_b, te = -1, gmax = 0, minsc, endsc;
	uint64_t *b;
	__m128i zero, oe_del, e_del, oe_ins, e_ins, *H0, *H1, *E, *Hmax;
	kswr_t r;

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
			for (j = 0; LIKELY(j < slen); ++j) { // the stop test uses H before F raises it; see ksw_u8
				h = _mm_load_si128(H1 + j);
				_mm_store_si128(H1 + j, _mm_max_epi16(h, f));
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
					xassert(b != NULL, "out of memory: b");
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

static inline void revseq(int l, uint8_t *s)
{
	int i, t;
	for (i = 0; i < l>>1; ++i)
		t = s[i], s[i] = s[l - 1 - i], s[l - 1 - i] = t;
}

kswr_t ksw_align2(int qlen, uint8_t *query, int tlen, uint8_t *target,
				  int m, const int8_t *mat, int o_del, int e_del,
				  int o_ins, int e_ins, int xtra, kswq_t **qry)
{
	// int tid = omp_get_thread_num();
	int size;
	kswq_t *q;
	kswr_t r, rr;
	kswr_t (*func)(kswq_t*, int, const uint8_t*, int, int, int, int, int);

	q = (qry && *qry)? *qry : ksw_qinit((xtra & KSW_XBYTE)? 1 : 2, qlen, query, m, mat);
	// q = (qry && *qry)? *qry : ksw_qinit(2, qlen, query, m, mat); //test
	
	if (qry && *qry == 0) *qry = q;
	func = q->size == 2? ksw_i16 : ksw_u8;
	size = q->size;
	
	r = func(q, tlen, target, o_del, e_del, o_ins, e_ins, xtra);

	if (qry == 0) free(q);
	if ((xtra & KSW_XSTART) == 0 || ((xtra & KSW_XSUBO) && r.score < (xtra & 0xffff))) return r;
	revseq(r.qe + 1, query); revseq(r.te + 1, target); // +1 because qe/te points to the exact end, not the position after the end
	
	q = ksw_qinit(size, r.qe + 1, query, m, mat);

	rr = func(q, tlen, target, o_del, e_del, o_ins, e_ins, KSW_XSTOP | r.score);
	
	revseq(r.qe + 1, query); revseq(r.te + 1, target);
	free(q);

	if (r.score == rr.score) {
		r.tb = r.te - rr.te, r.qb = r.qe - rr.qe;
	}
	return r;
}

kswr_t ksw_align(int qlen, uint8_t *query, int tlen, uint8_t *target, int m, const int8_t *mat, int gapo, int gape, int xtra, kswq_t **qry)
{
	return ksw_align2(qlen, query, tlen, target, m, mat, gapo, gape, gapo, gape, xtra, qry);
}

/********************
 *** SW extension ***
 ********************/

typedef struct {
	int32_t h, e;
} eh_t;

int ksw_extend2(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins, int w, int end_bonus, int zdrop, int h0, int *_qle, int *_tle, int *_gtle, int *_gscore, int *_max_off)
{
	eh_t *eh; // score array
	int8_t *qp; // query profile
	int i, j, k, oe_del = o_del + e_del, oe_ins = o_ins + e_ins, beg, end, max, max_i, max_j, max_ins, max_del, max_ie, gscore, max_off;
	assert(h0 > 0);
	// allocate memory
	qp = (int8_t *) malloc(qlen * m);
    xassert(qp != NULL, "out of memory: qp");
	eh = (eh_t *) calloc(qlen + 1, 8);
    xassert(eh != NULL, "out of memory: eh");
	// generate the query profile
	for (k = i = 0; k < m; ++k) {
		const int8_t *p = &mat[k * m];
		for (j = 0; j < qlen; ++j) qp[i++] = p[query[j]];
	}
	// fill the first row
	eh[0].h = h0; eh[1].h = h0 > oe_ins? h0 - oe_ins : 0;
	for (j = 2; j <= qlen && eh[j-1].h > e_ins; ++j)
		eh[j].h = eh[j-1].h - e_ins;
	// adjust $w if it is too large
	k = m * m;
	for (i = 0, max = 0; i < k; ++i) // get the max score
		max = max > mat[i]? max : mat[i];
	max_ins = (int)((double)(qlen * max + end_bonus - o_ins) / e_ins + 1.);
	max_ins = max_ins > 1? max_ins : 1;
	w = w < max_ins? w : max_ins;
	max_del = (int)((double)(qlen * max + end_bonus - o_del) / e_del + 1.);
	max_del = max_del > 1? max_del : 1;
	w = w < max_del? w : max_del; // TODO: is this necessary?
	// DP loop
	max = h0, max_i = max_j = -1; max_ie = -1, gscore = -1;
	max_off = 0;
	beg = 0, end = qlen;
	for (i = 0; LIKELY(i < tlen); ++i) {
		int t, f = 0, h1, m = 0, mj = -1;
		int8_t *q = &qp[target[i] * qlen];
		// apply the band and the constraint (if provided)
		if (beg < i - w) beg = i - w;
		if (end > i + w + 1) end = i + w + 1;
		if (end > qlen) end = qlen;
		// compute the first column
		if (beg == 0) {
			h1 = h0 - (o_del + e_del * (i + 1));
			if (h1 < 0) h1 = 0;
		} else h1 = 0;
		for (j = beg; LIKELY(j < end); ++j) {
			// At the beginning of the loop: eh[j] = { H(i-1,j-1), E(i,j) }, f = F(i,j) and h1 = H(i,j-1)
			// Similar to SSE2-SW, cells are computed in the following order:
			//   H(i,j)   = max{H(i-1,j-1)+S(i,j), E(i,j), F(i,j)}
			//   E(i+1,j) = max{H(i,j)-gapo, E(i,j)} - gape
			//   F(i,j+1) = max{H(i,j)-gapo, F(i,j)} - gape
			eh_t *p = &eh[j];
			int h, M = p->h, e = p->e; // get H(i-1,j-1) and E(i-1,j)
			p->h = h1;          // set H(i,j-1) for the next row
			M = M? M + q[j] : 0;// separating H and M to disallow a cigar like "100M3I3D20M"
			h = M > e? M : e;   // e and f are guaranteed to be non-negative, so h>=0 even if M<0
			h = h > f? h : f;
			h1 = h;             // save H(i,j) to h1 for the next column
			mj = m > h? mj : j; // record the position where max score is achieved
			m = m > h? m : h;   // m is stored at eh[mj+1]
			t = M - oe_del;
			t = t > 0? t : 0;
			e -= e_del;
			e = e > t? e : t;   // computed E(i+1,j)
			p->e = e;           // save E(i+1,j) for the next row
			t = M - oe_ins;
			t = t > 0? t : 0;
			f -= e_ins;
			f = f > t? f : t;   // computed F(i,j+1)
		}
		eh[end].h = h1; eh[end].e = 0;
		if (j == qlen) {
			max_ie = gscore > h1? max_ie : i;
			gscore = gscore > h1? gscore : h1;
		}
		if (m == 0) break;
		if (m > max) {
			max = m, max_i = i, max_j = mj;
			max_off = max_off > abs(mj - i)? max_off : abs(mj - i);
		} else if (zdrop > 0) {
			if (i - max_i > mj - max_j) {
				if (max - m - ((i - max_i) - (mj - max_j)) * e_del > zdrop) break;
			} else {
				if (max - m - ((mj - max_j) - (i - max_i)) * e_ins > zdrop) break;
			}
		}
		// update beg and end for the next round
		for (j = beg; LIKELY(j < end) && eh[j].h == 0 && eh[j].e == 0; ++j);
		beg = j;
		for (j = end; LIKELY(j >= beg) && eh[j].h == 0 && eh[j].e == 0; --j);
		end = j + 2 < qlen? j + 2 : qlen;
		//beg = 0; end = qlen; // uncomment this line for debugging
	}
	free(eh); free(qp);
	if (_qle) *_qle = max_j + 1;
	if (_tle) *_tle = max_i + 1;
	if (_gtle) *_gtle = max_ie + 1;
	if (_gscore) *_gscore = gscore;
	if (_max_off) *_max_off = max_off;
	return max;
}

int ksw_extend(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int m, const int8_t *mat, int gapo, int gape, int w, int end_bonus, int zdrop, int h0, int *qle, int *tle, int *gtle, int *gscore, int *max_off)
{
	return ksw_extend2(qlen, query, tlen, target, m, mat, gapo, gape, gapo, gape, w, end_bonus, zdrop, h0, qle, tle, gtle, gscore, max_off);
}

/********************
 * Global alignment *
 ********************/

#define MINUS_INF -0x40000000

static inline uint32_t *push_cigar(int *n_cigar, int *m_cigar, uint32_t *cigar, int op, int len)
{
	if (*n_cigar == 0 || op != (cigar[(*n_cigar) - 1]&0xf)) {
		if (*n_cigar == *m_cigar) {
			*m_cigar = *m_cigar? (*m_cigar)<<1 : 4;
			uint32_t *grown = (uint32_t *) realloc(cigar, (*m_cigar) << 2);
			xassert(grown != NULL, "out of memory: cigar");
			cigar = grown;
		}
		cigar[(*n_cigar)++] = len<<4 | op;
	} else cigar[(*n_cigar)-1] += len<<4;
	return cigar;
}

#include "ksw_global2_wave.h"

/* Scalar reference banded Gotoh NW with CIGAR traceback. The per-tier entry
 * point `ksw_global2` (below) routes wide-band CIGAR calls to the byte-identical
 * wavefront SIMD kernel in ksw_global2_wave.h and everything else to
 * ksw_global2_scalar_fast, a tuned scalar gated byte-identical to this one by
 * test/unit/test_ksw_global2_scalar.cpp. This reference is the oracle for both
 * (ksw_global2_scalar_ref) and still serves the shapes the tuned path leaves to
 * it (no CIGAR requested, an empty sequence, a negative band). */
static int ksw_global2_scalar(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins, int w, int *n_cigar_, uint32_t **cigar_)
{
	eh_t *eh;
	int8_t *qp; // query profile
	int i, j, k, oe_del = o_del + e_del, oe_ins = o_ins + e_ins, score, n_col;
	uint8_t *z; // backtrack matrix; in each cell: f<<4|e<<2|h; in principle, we can halve the memory, but backtrack will be a little more complex
	if (n_cigar_) *n_cigar_ = 0;
	// allocate memory
	n_col = qlen < 2*w+1? qlen : 2*w+1; // maximum #columns of the backtrack matrix
    if (n_cigar_ && cigar_) {
        z = (uint8_t *) malloc((long)n_col * tlen);
        xassert(z != NULL, "out of memory: z");
    }
    else {
        z = 0;
    }
	qp = (int8_t *) malloc(qlen * m);
    xassert(qp != NULL, "out of memory: qp");
	eh = (eh_t *) calloc(qlen + 1, 8);
    xassert(eh != NULL, "out of memory: eh");
	// generate the query profile
	for (k = i = 0; k < m; ++k) {
		const int8_t *p = &mat[k * m];
		for (j = 0; j < qlen; ++j) qp[i++] = p[query[j]];
	}
	// fill the first row
	eh[0].h = 0; eh[0].e = MINUS_INF;
	for (j = 1; j <= qlen && j <= w; ++j)
		eh[j].h = -(o_ins + e_ins * j), eh[j].e = MINUS_INF;
	for (; j <= qlen; ++j) eh[j].h = eh[j].e = MINUS_INF; // everything is -inf outside the band
	// DP loop
	for (i = 0; LIKELY(i < tlen); ++i) { // target sequence is in the outer loop
		int32_t f = MINUS_INF, h1, beg, end, t;
		int8_t *q = &qp[target[i] * qlen];
		beg = i > w? i - w : 0;
		end = i + w + 1 < qlen? i + w + 1 : qlen; // only loop through [beg,end) of the query sequence
		h1 = beg == 0? -(o_del + e_del * (i + 1)) : MINUS_INF;
		if (n_cigar_ && cigar_) {
			uint8_t *zi = &z[(long)i * n_col];
			for (j = beg; LIKELY(j < end); ++j) {
				// At the beginning of the loop: eh[j] = { H(i-1,j-1), E(i,j) }, f = F(i,j) and h1 = H(i,j-1)
				// Cells are computed in the following order:
				//   M(i,j)   = H(i-1,j-1) + S(i,j)
				//   H(i,j)   = max{M(i,j), E(i,j), F(i,j)}
				//   E(i+1,j) = max{M(i,j)-gapo, E(i,j)} - gape
				//   F(i,j+1) = max{M(i,j)-gapo, F(i,j)} - gape
				// We have to separate M(i,j); otherwise the direction may not be recorded correctly.
				// However, a CIGAR like "10M3I3D10M" allowed by local() is disallowed by global().
				// Such a CIGAR may occur, in theory, if mismatch_penalty > 2*gap_ext_penalty + 2*gap_open_penalty/k.
				// In practice, this should happen very rarely given a reasonable scoring system.
				eh_t *p = &eh[j];
				int32_t h, m = p->h, e = p->e;
				uint8_t d; // direction
				p->h = h1;
				m += q[j];
				d = m >= e? 0 : 1;
				h = m >= e? m : e;
				d = h >= f? d : 2;
				h = h >= f? h : f;
				h1 = h;
				t = m - oe_del;
				e -= e_del;
				d |= e > t? 1<<2 : 0;
				e  = e > t? e    : t;
				p->e = e;
				t = m - oe_ins;
				f -= e_ins;
				d |= f > t? 2<<4 : 0; // if we want to halve the memory, use one bit only, instead of two
				f  = f > t? f    : t;
				zi[j - beg] = d; // z[i,j] keeps h for the current cell and e/f for the next cell
			}
		} else {
			for (j = beg; LIKELY(j < end); ++j) {
				eh_t *p = &eh[j];
				int32_t h, m = p->h, e = p->e;
				p->h = h1;
				m += q[j];
				h = m >= e? m : e;
				h = h >= f? h : f;
				h1 = h;
				t = m - oe_del;
				e -= e_del;
				e  = e > t? e : t;
				p->e = e;
				t = m - oe_ins;
				f -= e_ins;
				f  = f > t? f : t;
			}
		}
		eh[end].h = h1; eh[end].e = MINUS_INF;
	}
	score = eh[qlen].h;
	if (n_cigar_ && cigar_) { // backtrack
		int n_cigar = 0, m_cigar = 0, which = 0;
		uint32_t *cigar = 0, tmp;
		i = tlen - 1; k = (i + w + 1 < qlen? i + w + 1 : qlen) - 1; // (i,k) points to the last cell
		while (i >= 0 && k >= 0) {
			which = z[(long)i * n_col + (k - (i > w? i - w : 0))] >> (which<<1) & 3;
			if (which == 0)      cigar = push_cigar(&n_cigar, &m_cigar, cigar, 0, 1), --i, --k;
			else if (which == 1) cigar = push_cigar(&n_cigar, &m_cigar, cigar, 2, 1), --i;
			else                 cigar = push_cigar(&n_cigar, &m_cigar, cigar, 1, 1), --k;
		}
		if (i >= 0) cigar = push_cigar(&n_cigar, &m_cigar, cigar, 2, i + 1);
		if (k >= 0) cigar = push_cigar(&n_cigar, &m_cigar, cigar, 1, k + 1);
		for (i = 0; i < n_cigar>>1; ++i) // reverse CIGAR
			tmp = cigar[i], cigar[i] = cigar[n_cigar-1-i], cigar[n_cigar-1-i] = tmp;
		*n_cigar_ = n_cigar, *cigar_ = cigar;
	}
	free(eh); free(qp); free(z);
	return score;
}

/* Tuned scalar banded Gotoh NW with CIGAR traceback: the same score and CIGAR
 * as the reference ksw_global2_scalar above on every feasible band (the
 * w >= |tlen-qlen|+3 floor bwa_gen_cigar3 keeps, or any w for equal lengths),
 * with less work around the cell loop. Short-read calls are
 * mostly narrow (w <= 15, a third at w <= 2, qlen ~150), so a row has 3 to 31
 * cells and the per-call and per-row overhead dominates the cells. Every cell
 * still runs the reference's statements in the reference's order
 * (ksw_g2_cell); what changes:
 *   - qp, eh and z live in per-thread buffers instead of a malloc/calloc/free
 *     per call; a call needing more than KSW_G2_SCRATCH_MAX bytes for any of
 *     them allocates per call, as the reference does, so a thread retains at
 *     most about three times that;
 *   - each z row is zeroed past its in-band cells when the band is narrower
 *     than n_col, so a traceback that strays out of the band reads zeros
 *     rather than a previous call's bytes. That needs an infeasible band,
 *     which production never passes; the reference reads uninitialized
 *     malloc memory there, so this is the one shape where the two can differ;
 *   - the query profile is built with a 16-entry table lookup per 16 query
 *     codes (NEON tbl, SSSE3 pshufb) where every code in the block is < m, and
 *     one entry at a time otherwise (ksw_g2_query_profile);
 *   - rows outside the register window run the reference's plain loop (a 4x
 *     unroll of it measured slower on both Graviton4 and Zen4);
 *   - interior rows at w <= KSW_G2_WINDOW_WMAX (every row with w < i and
 *     i + w + 1 < qlen has exactly 2w + 1 cells) carry the band's eh window in
 *     registers across rows (KswG2Fill::mid_rows) instead of through eh;
 *   - the traceback keeps the current CIGAR run in registers and moves the z
 *     index with each step instead of recomputing it. */
#define KSW_G2_SCRATCH_MAX (256L << 10)
/* Widest band whose interior rows run on the register window (KswG2Fill::mid_rows).
 * From w = 6 (13 cells) the window outgrows the register file and spills. A
 * build-time knob only for re-measuring the cap (0 disables the window; the
 * w = 6 and 7 instantiations exist only for it). */
#ifndef KSW_G2_WINDOW_WMAX
#define KSW_G2_WINDOW_WMAX 5
#endif
static_assert(KSW_G2_WINDOW_WMAX >= 0 && KSW_G2_WINDOW_WMAX <= 7,
              "KswG2Fill::run instantiates the register window for w <= 7 only");

namespace {
struct KswG2ScalarScratch {
	uint8_t *z = nullptr; long z_cap = 0;
	int8_t *qp = nullptr; long qp_cap = 0;
	eh_t *eh = nullptr; long eh_cap = 0;
	~KswG2ScalarScratch() { free(z); free(qp); free(eh); }
};

/* One cell of the reference's CIGAR-route row loop, statement for statement.
 * On entry `hd` = H(i-1,j-1), `e` = E(i,j), `f` = F(i,j), `h1` = H(i,j-1); on
 * exit `e` = E(i+1,j), `f` = F(i,j+1) and `h1` = H(i,j). The reference's new
 * eh[j].h is the entry h1, which the caller saves before the call. Returns the
 * direction byte. */
static inline uint8_t ksw_g2_cell(int32_t hd, int32_t &e, int8_t sc, int32_t &f, int32_t &h1,
                                  int32_t oe_del, int32_t e_del, int32_t oe_ins, int32_t e_ins)
{
	int32_t h, m = hd, t;
	uint8_t d;
	m += sc;
	d = m >= e? 0 : 1;
	h = m >= e? m : e;
	d = h >= f? d : 2;
	h = h >= f? h : f;
	h1 = h;
	t = m - oe_del;
	e -= e_del;
	d |= e > t? 1<<2 : 0;
	e  = e > t? e    : t;
	t = m - oe_ins;
	f -= e_ins;
	d |= f > t? 2<<4 : 0;
	f  = f > t? f    : t;
	return d;
}

struct KswG2Fill {
	eh_t *eh; const int8_t *qp; uint8_t *z; const uint8_t *target;
	int qlen, w, n_col, o_del, e_del, oe_del, oe_ins, e_ins;

	/* Row i, any shape: the reference's row loop. */
	inline void row(int i) const
	{
		int32_t f = MINUS_INF, h1;
		const int beg = i > w? i - w : 0;
		const int end = i + w + 1 < qlen? i + w + 1 : qlen;
		h1 = beg == 0? -(o_del + e_del * (i + 1)) : MINUS_INF;
		const int n = end > beg? end - beg : 0;
		/* An empty row (infeasible band) can have beg past eh's end; base the
		 * unused pointers at end so they stay in range. */
		const int b = n? beg : end;
		const int8_t *q = &qp[target[i] * qlen + b];
		eh_t *p = &eh[b];
		uint8_t *zi = &z[(long)i * n_col];
		if (n < n_col) memset(zi + n, 0, n_col - n);
		for (int k = 0; k < n; ++k) {
			int32_t e0 = p[k].e;
			const int32_t m0 = p[k].h, s0 = h1;
			zi[k] = ksw_g2_cell(m0, e0, q[k], f, h1, oe_del, e_del, oe_ins, e_ins);
			p[k].h = s0; p[k].e = e0;
		}
		eh[end].h = h1; eh[end].e = MINUS_INF;
	}

	/* Rows [i0, i1) strictly inside the band (w < i and i + w + 1 < qlen), each
	 * the full N = 2w + 1 = n_col cells [i - w, i + w] with h1 and f starting at
	 * MINUS_INF. Row i reads eh[i-w .. i+w] and writes back the same span plus
	 * eh[i+w+1] = {h1, MINUS_INF}; row i+1 reads eh[i+1-w .. i+1+w], all written
	 * by row i, and nothing reads eh[i-w] again. So the window is loaded once,
	 * shifted by one cell per row, and stored back after the last row. */
	template <int N>
	inline void mid_rows(int i0, int i1) const
	{
		int32_t wh[N], we[N];
		for (int k = 0; k < N; ++k) wh[k] = eh[i0 - w + k].h, we[k] = eh[i0 - w + k].e;
		for (int i = i0; i < i1; ++i) {
			const int8_t *q = &qp[target[i] * qlen + (i - w)];
			uint8_t *zi = &z[(long)i * N];
			int32_t f = MINUS_INF, h1 = MINUS_INF;
			int32_t nh[N], ne[N];
			for (int k = 0; k < N; ++k) {
				int32_t e = we[k];
				const int32_t s = h1;
				zi[k] = ksw_g2_cell(wh[k], e, q[k], f, h1, oe_del, e_del, oe_ins, e_ins);
				// eh[beg + k] becomes {s, e}; the next row's window starts one cell
				// later, so slot 0's new value is dropped.
				if (k > 0) nh[k - 1] = s, ne[k - 1] = e;
			}
			nh[N - 1] = h1; ne[N - 1] = MINUS_INF;
			for (int k = 0; k < N; ++k) wh[k] = nh[k], we[k] = ne[k];
		}
		for (int k = 0; k < N; ++k) eh[i1 - w + k].h = wh[k], eh[i1 - w + k].e = we[k];
	}

	/* Every row of [0, tlen), interior rows through mid_rows at
	 * w <= KSW_G2_WINDOW_WMAX. */
	inline void run(int tlen) const
	{
		const int lo = w + 1 < tlen? w + 1 : tlen;
		int hi = qlen - w - 1;
		if (hi > tlen) hi = tlen;
		if (hi < lo) hi = lo;
		int i = 0;
		for (; i < lo; ++i) row(i);
		if (hi > lo && w <= KSW_G2_WINDOW_WMAX) {
			switch (w) {
			case 1: mid_rows<3>(lo, hi); i = hi; break;
			case 2: mid_rows<5>(lo, hi); i = hi; break;
			case 3: mid_rows<7>(lo, hi); i = hi; break;
			case 4: mid_rows<9>(lo, hi); i = hi; break;
			case 5: mid_rows<11>(lo, hi); i = hi; break;
			case 6: mid_rows<13>(lo, hi); i = hi; break;
			case 7: mid_rows<15>(lo, hi); i = hi; break;
			default: break;
			}
		}
		for (; i < tlen; ++i) row(i);
	}
};

/* The reference's traceback from the last cell. The current (op, len) run is
 * kept in registers and handed to push_cigar only when the op changes, which
 * builds exactly the words the reference's one-step-at-a-time push_cigar calls
 * build; the trailing D and I pushes then merge into it the same way. The z
 * index is i * n_col + (k - beg(i)) as in the reference, moved with each step
 * rather than recomputed: beg drops by one on a step from row i exactly when
 * i > w, so a diagonal step moves the index by -(n_col + 1) + [i > w], an up
 * step by -n_col + [i > w] and a left step by -1. qlen, tlen >= 1 and w >= 0,
 * so the walk starts in range and takes at least one step. */
static void ksw_g2_backtrack(const uint8_t *z, int qlen, int tlen, int w, int n_col,
                             int *n_cigar_, uint32_t **cigar_)
{
	int n_cigar = 0, m_cigar = 0;
	uint32_t *cigar = 0, tmp;
	int i = tlen - 1, k = (i + w + 1 < qlen? i + w + 1 : qlen) - 1;
	long idx = (long)i * n_col + (k - (i > w? i - w : 0));
	int which = 0, run_op = -1, run_len = 0;
	do {
		which = z[idx] >> (which<<1) & 3;
		const int op = which == 0? 0 : which == 1? 2 : 1;
		if (op == run_op) ++run_len;
		else {
			if (run_op >= 0) cigar = push_cigar(&n_cigar, &m_cigar, cigar, run_op, run_len);
			run_op = op, run_len = 1;
		}
		const long shift = i > w;
		if (which == 0)      idx -= n_col + 1 - shift, --i, --k;
		else if (which == 1) idx -= n_col - shift, --i;
		else                 idx -= 1, --k;
	} while (i >= 0 && k >= 0);
	cigar = push_cigar(&n_cigar, &m_cigar, cigar, run_op, run_len);
	if (i >= 0) cigar = push_cigar(&n_cigar, &m_cigar, cigar, 2, i + 1);
	if (k >= 0) cigar = push_cigar(&n_cigar, &m_cigar, cigar, 1, k + 1);
	for (i = 0; i < n_cigar>>1; ++i) // reverse CIGAR
		tmp = cigar[i], cigar[i] = cigar[n_cigar-1-i], cigar[n_cigar-1-i] = tmp;
	*n_cigar_ = n_cigar, *cigar_ = cigar;
}
}  // anonymous namespace

static thread_local KswG2ScalarScratch g_ksw_g2_scalar_scratch;

/* Grow-only per-thread buffer of at least `need` elements (need > 0). */
template <typename T>
static inline T *ksw_g2_scratch_take(T *&buf, long &cap, long need, const char *what)
{
	if (need > cap) {
		free(buf);
		buf = (T *) malloc(need * sizeof(T));
		xassert(buf != NULL, what);
		cap = need;
	}
	return buf;
}

/* The query profile qp[k*qlen + j] = mat[k*m + query[j]] (k < m), built a
 * 16-entry table lookup per 16 query codes where the ISA has one (NEON tbl,
 * SSSE3 pshufb), and one entry at a time otherwise. The table is row k of a
 * zero-padded copy of mat, so lane c of it is mat[k*m + c] for every c < m; a
 * block whose largest code is >= m is not looked up (its entries would not come
 * from mat), and it and the rest of the row take the per-entry loop, which reads
 * mat exactly as before. So every entry equals the per-entry loop's. */
static inline void ksw_g2_query_profile(int8_t *qp, const uint8_t *query, int qlen, int m, const int8_t *mat)
{
#if defined(__aarch64__) || defined(__SSSE3__)
	if (m >= 1 && m <= 8) {
		int8_t tab[80];   // rows start at k*m <= 56; each reads 16 entries
		memset(tab, 0, sizeof tab);
		memcpy(tab, mat, (size_t)m * m);
		for (int k = 0; k < m; ++k) {
			int8_t *row = &qp[(long)k * qlen];
			const int8_t *p = &mat[k * m];
			int j = 0;
#  if defined(__aarch64__)
			const uint8x16_t T = vld1q_u8((const uint8_t *)&tab[k * m]);
			for (; j + 16 <= qlen; j += 16) {
				const uint8x16_t idx = vld1q_u8(&query[j]);
				if (vmaxvq_u8(idx) >= (unsigned)m) break;
				vst1q_u8((uint8_t *)&row[j], vqtbl1q_u8(T, idx));
			}
#  else
			const __m128i T = _mm_loadu_si128((const __m128i *)&tab[k * m]);
			const __m128i LIM = _mm_set1_epi8((char)(m - 1));
			for (; j + 16 <= qlen; j += 16) {
				const __m128i idx = _mm_loadu_si128((const __m128i *)&query[j]);
				if (_mm_movemask_epi8(_mm_cmpeq_epi8(_mm_min_epu8(idx, LIM), idx)) != 0xFFFF) break;
				_mm_storeu_si128((__m128i *)&row[j], _mm_shuffle_epi8(T, idx));
			}
#  endif
			for (; j < qlen; ++j) row[j] = p[query[j]];
		}
		return;
	}
#endif
	for (int k = 0, i = 0; k < m; ++k) {
		const int8_t *p = &mat[k * m];
		for (int j = 0; j < qlen; ++j) qp[i++] = p[query[j]];
	}
}

static int ksw_global2_scalar_fast(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins, int w, int *n_cigar_, uint32_t **cigar_)
{
	if (!n_cigar_ || !cigar_ || qlen <= 0 || tlen <= 0 || w < 0)
		return ksw_global2_scalar(qlen, query, tlen, target, m, mat, o_del, e_del, o_ins, e_ins, w, n_cigar_, cigar_);
	const int n_col = qlen < 2*w+1? qlen : 2*w+1;
	const long z_len = (long)n_col * tlen;
	KswG2ScalarScratch &scr = g_ksw_g2_scalar_scratch;
	const bool own = z_len > KSW_G2_SCRATCH_MAX || (long)qlen * m > KSW_G2_SCRATCH_MAX ||
	                 (long)(qlen + 1) * (long)sizeof(eh_t) > KSW_G2_SCRATCH_MAX;
	uint8_t *z;
	int8_t *qp;
	eh_t *eh;
	if (own) {
		z = (uint8_t *) malloc(z_len);
		xassert(z != NULL, "out of memory: z");
		qp = (int8_t *) malloc((long)qlen * m);
		xassert(qp != NULL, "out of memory: qp");
		eh = (eh_t *) malloc((long)(qlen + 1) * sizeof(eh_t));
		xassert(eh != NULL, "out of memory: eh");
	} else {
		z = ksw_g2_scratch_take(scr.z, scr.z_cap, z_len, "out of memory: z");
		qp = ksw_g2_scratch_take(scr.qp, scr.qp_cap, (long)qlen * m, "out of memory: qp");
		eh = ksw_g2_scratch_take(scr.eh, scr.eh_cap, (long)qlen + 1, "out of memory: eh");
	}
	ksw_g2_query_profile(qp, query, qlen, m, mat);
	// fill the first row
	int j;
	eh[0].h = 0; eh[0].e = MINUS_INF;
	for (j = 1; j <= qlen && j <= w; ++j)
		eh[j].h = -(o_ins + e_ins * j), eh[j].e = MINUS_INF;
	for (; j <= qlen; ++j) eh[j].h = eh[j].e = MINUS_INF; // everything is -inf outside the band
	const KswG2Fill fill = { eh, qp, z, target, qlen, w, n_col, o_del, e_del,
	                         o_del + e_del, o_ins + e_ins, e_ins };
	fill.run(tlen);
	const int score = eh[qlen].h;
	ksw_g2_backtrack(z, qlen, tlen, w, n_col, n_cigar_, cigar_);
	if (own) { free(eh); free(qp); free(z); }
	return score;
}

/* Test-only instrumentation: counts wavefront-kernel entries on the calling
 * thread. The differential unit test (test/unit/test_ksw_global2_wave.cpp) reads
 * these to assert that, on a SIMD tier, the wavefront path actually executed — a
 * scalar tier (sse41/sse42/avx, or any build with no wavefront kernel) leaves
 * them at zero, so a scalar-vs-scalar run cannot silently masquerade as SIMD
 * coverage. Two counters: the aggregate counts int16 OR int32 entries; the
 * int16-specific one counts only int16-kernel entries, so the int16-tier test
 * can prove the narrow kernel actually ran rather than every pair falling back
 * to the int32 wave. Defined in every per-tier TU (the getters are mangled per
 * tier and dispatched exactly like ksw_global2); thread_local keeps them
 * race-free under the production multi-thread aligner. Not read on any
 * production path. */
static thread_local unsigned long g_ksw_wave_exec_count = 0;
static thread_local unsigned long g_ksw_wave16_exec_count = 0;
extern "C" unsigned long ksw_g2_wave_exec_count(void) { return g_ksw_wave_exec_count; }
extern "C" unsigned long ksw_g2_wave16_exec_count(void) { return g_ksw_wave16_exec_count; }

/* Test-only: the width crossovers this tier's ksw_global2 was compiled with, so
 * the differential unit test can assert routing (which kernel ran at a given w)
 * against the real per-tier constants instead of a hard-coded width -- a
 * regression of either constant then fails loudly rather than passing as
 * scalar-vs-scalar. 0 means this tier has no such kernel. Not read on any
 * production path. */
extern "C" int ksw_g2_wave16_wmin(void) {
#ifdef KSW_WAVE16_WMIN
	return KSW_WAVE16_WMIN;
#else
	return 0;
#endif
}
extern "C" int ksw_g2_wave_wmin(void) {
#ifdef KSW_WAVE_WMIN
	return KSW_WAVE_WMIN;
#else
	return 0;
#endif
}

/* Per-thread wavefront scratch. File-scope (previously a function-local static
 * inside ksw_global2, same static thread_local lifetime) so the test-only
 * capacity getter below can observe the retained direction-byte store zr and
 * prove the windowed decay policy in KswWaveScratch::ensure() actually releases
 * it. Not read on any production path other than as the kernels' scratch. */
static thread_local KswWaveScratch g_ksw_wave_scratch;
extern "C" unsigned long ksw_g2_wave_zr_capacity(void) { return (unsigned long)g_ksw_wave_scratch.zr.capacity(); }

/* Test-only: when set to a byte value (0..255), every wavefront call on this
 * thread first fills the whole direction-byte store zr with it, so a direction
 * byte the backtrack reads that no diagonal of the same call wrote changes the
 * CIGAR (the kernels store whole chunks and rely on later diagonals to overwrite
 * the overhang, Lemma 9). -1, the default, leaves zr alone. Not set on any
 * production path. */
static thread_local int g_ksw_wave_zr_poison = -1;
extern "C" void ksw_g2_wave_set_zr_poison(int byte)
{
	xassert(byte >= -1 && byte <= 255, "ksw_g2_wave_set_zr_poison: byte must be 0..255, or -1 to disable");
	g_ksw_wave_zr_poison = byte;
}
#if defined(KSW_WAVE16_WMIN) || defined(KSW_WAVE_WMIN)
static inline void ksw_wave_prepare(int qlen, int tlen, int w)
{
	g_ksw_wave_scratch.ensure(qlen, tlen, w);
	if (__builtin_expect(g_ksw_wave_zr_poison >= 0, 0)) {   /* test-only; keep the memset out of line */
		/* Only the bytes this call can touch: ksw_wave_zneed bounds every offset
		 * the kernels store and the backtrack reads (+64 slack included), so
		 * poisoning the retained high-water capacity would only cost time. */
		const size_t need = (size_t)ksw_wave_zneed(qlen, tlen, w);
		const size_t have = g_ksw_wave_scratch.zr.size();
		memset(g_ksw_wave_scratch.zr.data(), g_ksw_wave_zr_poison, need < have ? need : have);
	}
	++g_ksw_wave_exec_count;
}
#endif

/* The wavefront kernels' proof needs w >= |tlen-qlen|+3. bwa_gen_cigar3 keeps that floor
 * for unequal lengths; for equal lengths it may pass a narrower certified band
 * (bwa_global_cert_band), down to 1. Certified bands >= 3 meet the floor; bands of 1 and 2
 * must stay on the scalar path, which the minimum widths below guarantee. */
#ifdef KSW_WAVE16_WMIN
static_assert(KSW_WAVE16_WMIN >= 3, "the int16 wavefront kernel must not see w < 3");
#endif
#ifdef KSW_WAVE_WMIN
static_assert(KSW_WAVE_WMIN >= 3, "the int32 wavefront kernel must not see w < 3");
#endif

/* Per-tier entry point. Routes to the byte-identical wavefront SIMD kernel when:
 *   - a CIGAR is requested (the only production call shape), and
 *   - the query is non-empty (qlen >= 1 — the proof excludes qlen == 0), and
 *   - the standard DNA alphabet is in use (m == 5), and
 *   - the direction-byte store area fits int (ksw_g2_wave_area_ok — only a
 *     pathological multi-megabase region fails this), and
 *   - the band meets the kernels' proof floor (w >= |tlen-qlen|+3), and
 *   - the band is wide enough that SIMD beats scalar on this arch (w >= WMIN).
 * Output is byte-identical for every w the kernels' proof covers (w >= |tlen-qlen|+3).
 * The only production caller (bwa_gen_cigar3) always meets that floor, so the floor
 * test only keeps an out-of-contract caller of this public API on the scalar path,
 * which returns MINUS_INF for an infeasible band where a wavefront kernel would not.
 * Above the floor the width gate is purely a throughput choice (narrow bands are
 * faster scalar — see the per-arch crossover), and it also keeps equal-length certified
 * bands below the floor (1 and 2) on the scalar path (static_asserts above). Anything
 * that misses a precondition (qlen == 0, an over-large region, tiers without a
 * wavefront kernel: sse41/sse42/avx) falls through to the tuned scalar path
 * (ksw_global2_scalar_fast), which test_ksw_global2_scalar.cpp gates
 * byte-identical to the reference ksw_global2_scalar these kernels are proven
 * identical to. */
int ksw_global2(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins, int w, int *n_cigar_, uint32_t **cigar_)
{
	/* Byte-identical wavefront cascade (every tier produces identical output;
	 * the widths only choose the fastest safe path):
	 *   1. int16 SIMD  — where the score range provably fits int16;
	 *   2. int32 SIMD  — otherwise, above the per-arch width crossover;
	 *   3. scalar      — narrow bands and everything else.
	 * All tiers share one per-thread scratch. */
#if defined(KSW_WAVE16_WMIN) || defined(KSW_WAVE_WMIN)
	if (qlen >= 1 && n_cigar_ && cigar_ && m == 5 && w >= (tlen > qlen ? tlen - qlen : qlen - tlen) + 3
	    && ksw_g2_wave_area_ok(qlen, tlen, w)) {
#  ifdef KSW_WAVE16_WMIN
		if (w >= KSW_WAVE16_WMIN &&
		    ksw_g2_wave16_safe(qlen, tlen, w, o_del, e_del, o_ins, e_ins, m, mat)) {
			ksw_wave_prepare(qlen, tlen, w);
			++g_ksw_wave16_exec_count;
			return ksw_g2_wave16(qlen, query, tlen, target, m, mat, o_del, e_del, o_ins, e_ins, w, n_cigar_, cigar_, g_ksw_wave_scratch);
		}
#  endif
#  ifdef KSW_WAVE_WMIN
		if (w >= KSW_WAVE_WMIN) {
			ksw_wave_prepare(qlen, tlen, w);
			return ksw_g2_wave(qlen, query, tlen, target, m, mat, o_del, e_del, o_ins, e_ins, w, n_cigar_, cigar_, g_ksw_wave_scratch);
		}
#  endif
	}
#endif
	return ksw_global2_scalar_fast(qlen, query, tlen, target, m, mat, o_del, e_del, o_ins, e_ins, w, n_cigar_, cigar_);
}

/* Test-only hook: exposes the scalar reference implementation so the unit tests
 * (test/unit/test_ksw_global2_wave.cpp, test_ksw_global2_scalar.cpp,
 * test_global_cert_band.cpp) can gate the wavefront kernels and the tuned scalar
 * against it on the same input. The public ksw_global2 above routes a given
 * (input, w) to exactly one path, so a differential test needs a second,
 * unconditional entry to the scalar oracle. Not called on any production path. */
int ksw_global2_scalar_ref(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins, int w, int *n_cigar_, uint32_t **cigar_)
{
	return ksw_global2_scalar(qlen, query, tlen, target, m, mat, o_del, e_del, o_ins, e_ins, w, n_cigar_, cigar_);
}

/* Test-only hook: the tuned scalar ksw_global2_scalar_fast at any band width
 * (shapes it leaves to the reference -- no CIGAR, an empty sequence, w < 0 --
 * still go there), so the unit test (test/unit/test_ksw_global2_scalar.cpp) can
 * gate it against ksw_global2_scalar_ref at widths the public ksw_global2 sends
 * to a wavefront kernel on SIMD tiers. Not called on any production path. */
int ksw_global2_scalar_tuned(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins, int w, int *n_cigar_, uint32_t **cigar_)
{
	return ksw_global2_scalar_fast(qlen, query, tlen, target, m, mat, o_del, e_del, o_ins, e_ins, w, n_cigar_, cigar_);
}

int ksw_global(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int m, const int8_t *mat, int gapo, int gape, int w, int *n_cigar_, uint32_t **cigar_)
{
	return ksw_global2(qlen, query, tlen, target, m, mat, gapo, gape, gapo, gape, w, n_cigar_, cigar_);
}

/*******************************************
 * Main function (not compiled by default) *
 *******************************************/

#ifdef _KSW_MAIN

#include <unistd.h>
#include <stdio.h>
#include <zlib.h>
#include "kseq.h"
KSEQ_INIT(gzFile, err_gzread)

unsigned char seq_nt4_table[256] = {
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  3, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  3, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4
};

int main(int argc, char *argv[])
{
	int c, sa = 1, sb = 3, i, j, k, forward_only = 0, max_rseq = 0;
	int8_t mat[25];
	int gapo = 5, gape = 2, minsc = 0, xtra = KSW_XSTART;
	uint8_t *rseq = 0;
	gzFile fpt, fpq;
	kseq_t *kst, *ksq;

	// parse command line
	while ((c = getopt(argc, argv, "a:b:q:r:ft:1")) >= 0) {
		switch (c) {
			case 'a': sa = atoi(optarg); break;
			case 'b': sb = atoi(optarg); break;
			case 'q': gapo = atoi(optarg); break;
			case 'r': gape = atoi(optarg); break;
			case 't': minsc = atoi(optarg); break;
			case 'f': forward_only = 1; break;
			case '1': xtra |= KSW_XBYTE; break;
		}
	}
	if (optind + 2 > argc) {
		fprintf(stderr, "Usage: ksw [-1] [-f] [-a%d] [-b%d] [-q%d] [-r%d] [-t%d] <target.fa> <query.fa>\n", sa, sb, gapo, gape, minsc);
		return 1;
	}
	if (minsc > 0xffff) minsc = 0xffff;
	xtra |= KSW_XSUBO | minsc;
	// initialize scoring matrix
	for (i = k = 0; i < 4; ++i) {
		for (j = 0; j < 4; ++j)
			mat[k++] = i == j? sa : -sb;
		mat[k++] = 0; // ambiguous base
	}
	for (j = 0; j < 5; ++j) mat[k++] = 0;
	// open file
	fpt = xzopen(argv[optind],   "r"); kst = kseq_init(fpt);
	fpq = xzopen(argv[optind+1], "r"); ksq = kseq_init(fpq);
	// all-pair alignment
	while (kseq_read(ksq) > 0) {
		kswq_t *q[2] = {0, 0};
		kswr_t r;
		for (i = 0; i < (int)ksq->seq.l; ++i) ksq->seq.s[i] = seq_nt4_table[(int)ksq->seq.s[i]];
		if (!forward_only) { // reverse
			if ((int)ksq->seq.m > max_rseq) {
				max_rseq = ksq->seq.m;
				rseq = (uint8_t*)realloc(rseq, max_rseq);
			}
			for (i = 0, j = ksq->seq.l - 1; i < (int)ksq->seq.l; ++i, --j)
				rseq[j] = ksq->seq.s[i] == 4? 4 : 3 - ksq->seq.s[i];
		}
		gzrewind(fpt); kseq_rewind(kst);
		while (kseq_read(kst) > 0) {
			for (i = 0; i < (int)kst->seq.l; ++i) kst->seq.s[i] = seq_nt4_table[(int)kst->seq.s[i]];
			r = ksw_align(ksq->seq.l, (uint8_t*)ksq->seq.s, kst->seq.l, (uint8_t*)kst->seq.s, 5, mat, gapo, gape, xtra, &q[0]);
			if (r.score >= minsc)
				err_printf("%s\t%d\t%d\t%s\t%d\t%d\t%d\t%d\t%d\n", kst->name.s, r.tb, r.te+1, ksq->name.s, r.qb, r.qe+1, r.score, r.score2, r.te2);
			if (rseq) {
				r = ksw_align(ksq->seq.l, rseq, kst->seq.l, (uint8_t*)kst->seq.s, 5, mat, gapo, gape, xtra, &q[1]);
				if (r.score >= minsc)
					err_printf("%s\t%d\t%d\t%s\t%d\t%d\t%d\t%d\t%d\n", kst->name.s, r.tb, r.te+1, ksq->name.s, (int)ksq->seq.l - r.qb, (int)ksq->seq.l - 1 - r.qe, r.score, r.score2, r.te2);
			}
		}
		free(q[0]); free(q[1]);
	}
	free(rseq);
	kseq_destroy(kst); err_gzclose(fpt);
	kseq_destroy(ksq); err_gzclose(fpq);
	return 0;
}
#endif
