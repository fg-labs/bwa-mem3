/* Ported from bwa (https://github.com/lh3/bwa), Apache2 branch, commit a08c7c0.
 * Copyright (c) Heng Li and the bwa contributors; licensed under the Apache License,
 * Version 2.0 (see LICENSE in this directory).
 *
 * MODIFIED from the original: this file holds bwase.c's SAM-producing half in
 * namespace bwa_aln. Printing appends to a kstring_t instead of writing to stdout; the
 * .sai reading and the samse command line are dropped; the BWT is a parameter instead of
 * being reloaded from disk; bns_cnt_ambi (bntseq.c) is copied here as an aln_-local function
 * because bwa-mem3's own variant counts differently (the XN tag must match stock's), while
 * bns_get_seq is bwa-mem3's bns_get_seq_into, whose semantics are upstream's;
 * the SAM header writer follows bwa 0.7.19's output, not this branch's; SAM fields and
 * the MD string are formatted with kputs/kputc/kputl instead of ksprintf, because libc's
 * vfprintf takes a process-wide locale lock that serialises the formatting threads (the
 * text produced is the same); bwa_sa2pos's tail is split out as bwa_pos_from_sa, and
 * bwa_cal_pac_pos makes all its SA lookups in one batch (bwt_sa_batch) before upstream's loop.
 * Known-SNV refinement uses selected-allele CIGARs and original-reference MD/NM for
 * primary and alternative hits. See README.md.
 *
 * aln_bns_cnt_ambi is from bwa's bntseq.c, which carries the MIT licence below (this file's
 * other code is Apache 2.0, as stated above). The reference window in bwa_refine_gapped_core
 * comes from bwa-mem3's bns_get_seq_into, which keeps upstream bns_get_seq's semantics. */
/* The MIT License

   Copyright (c) 2018-     Dana-Farber Cancer Institute
                 2009-2018 Broad Institute, Inc.
                 2008-2009 Genome Research Ltd. (GRL)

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
*/
#include "bwase.h"
#include "aln_alloc.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <vector>

#include "../bwa.h"
#include "../utils.h"
#include "../ksw.h"
#include "bwaseqio.h"
#include "bwtgap.h"

// Decimal formatting without printf (see the header note). kputl takes a long, which must
// hold every int and long long printed here; it also gives INT_MIN the right answer, which
// kputw's negation does not.
static_assert(sizeof(long) == sizeof(long long), "kputl must be 64-bit");
static inline void put_int(kstring_t *s, int v) { kputl((long)v, s); }
static inline void put_ll(kstring_t *s, long long v) { kputl((long)v, s); }

namespace bwa_aln {

int g_log_n[256];

void bwa_aln2seq_core(int n_aln, const bwt_aln1_t *aln, bwa_seq_t *s, int set_main, int n_multi)
{
	int i, cnt, best;
	if (n_aln == 0) {
		s->type = BWA_TYPE_NO_MATCH;
		s->c1 = s->c2 = 0;
		return;
	}

	if (set_main) {
		best = aln[0].score;
		for (i = cnt = 0; i < n_aln; ++i) {
			const bwt_aln1_t *p = aln + i;
			if (p->score > best) break;
			if (drand48() * (p->l - p->k + 1 + cnt) > (double)cnt) {
				s->n_mm = p->n_mm; s->n_gapo = p->n_gapo; s->n_gape = p->n_gape;
				s->ref_shift = (int)p->n_del - (int)p->n_ins;
				s->score = p->score;
				s->sa = p->k + (bwtint_t)((p->l - p->k + 1) * drand48());
			}
			cnt += p->l - p->k + 1;
		}
		s->c1 = cnt;
		for (; i < n_aln; ++i) cnt += aln[i].l - aln[i].k + 1;
		s->c2 = cnt - s->c1;
		s->type = s->c1 > 1? BWA_TYPE_REPEAT : BWA_TYPE_UNIQUE;
	}

	if (n_multi) {
		int k, rest, n_occ, z = 0;
		for (k = n_occ = 0; k < n_aln; ++k) {
			const bwt_aln1_t *q = aln + k;
			n_occ += q->l - q->k + 1;
		}
		if (s->multi) free(s->multi);
		if (n_occ > n_multi + 1) { // if there are too many hits, generate none of them
			s->multi = 0; s->n_multi = 0;
			return;
		}
		/* The following code is more flexible than what is required
		 * here. In principle, due to the requirement above, we can
		 * simply output all hits, but the following samples "rest"
		 * number of random hits. */
		rest = n_occ > n_multi + 1? n_multi + 1 : n_occ; // find one additional for ->sa
		s->multi = (bwt_multi1_t*)aln_calloc(rest, sizeof(bwt_multi1_t));
		for (k = 0; k < n_aln; ++k) {
			const bwt_aln1_t *q = aln + k;
			if (q->l - q->k + 1 <= (bwtint_t)rest) {
				bwtint_t l;
				for (l = q->k; l <= q->l; ++l) {
					s->multi[z].pos = l;
					s->multi[z].gap = q->n_gapo + q->n_gape;
					s->multi[z].ref_shift = (int)q->n_del - (int)q->n_ins;
					s->multi[z++].mm = q->n_mm;
				}
				rest -= q->l - q->k + 1;
			} else { // Random sampling (http://code.activestate.com/recipes/272884/). In fact, we never come here. 
				int j, i;
				for (j = rest, i = q->l - q->k + 1; j > 0; --j) {
					double p = 1.0, x = drand48();
					while (x < p) p -= p * j / (i--);
					s->multi[z].pos = q->l - i;
					s->multi[z].gap = q->n_gapo + q->n_gape;
					s->multi[z].ref_shift = (int)q->n_del - (int)q->n_ins;
					s->multi[z++].mm = q->n_mm;
				}
				rest = 0;
				break;
			}
		}
		s->n_multi = z;
	}
}

void bwa_aln2seq(int n_aln, const bwt_aln1_t *aln, bwa_seq_t *s)
{
	bwa_aln2seq_core(n_aln, aln, s, 1, 0);
}

int bwa_approx_mapQ(const bwa_seq_t *p, int mm)
{
	int n;
	if (p->c1 == 0) return 23;
	if (p->c1 > 1) return 0;
	if (p->n_mm == mm) return 25;
	if (p->c2 == 0) return 37;
	n = (p->c2 >= 255)? 255 : p->c2;
	return (23 < g_log_n[n])? 0 : 23 - g_log_n[n];
}

bwtint_t bwa_pos_from_sa(const bntseq_t *bns, bwtint_t pos_f, int ref_len, int *strand)
{
	int is_rev;
	*strand = 0; // initialise strand to 0 otherwise we could return without setting it
	if (pos_f < (bwtint_t)bns->l_pac && (bwtint_t)bns->l_pac < pos_f + ref_len) return (bwtint_t)-1;
	pos_f = bns_depos(bns, pos_f, &is_rev); // position on the forward strand; this may be the first base or the last base
	*strand = !is_rev;
	if (is_rev) pos_f = pos_f + 1 < (bwtint_t)ref_len? 0 : pos_f - ref_len + 1; // position of the first base
	return pos_f; // FIXME: it is possible that pos_f < bns->anns[ref_id].offset
}

bwtint_t bwa_sa2pos(const bntseq_t *bns, const bwt_t *bwt, bwtint_t sapos, int ref_len, int *strand)
{
	// position on the forward-reverse coordinate, then upstream's tail
	return bwa_pos_from_sa(bns, bwt_sa(bwt, sapos), ref_len, strand);
}

/* bwa_cal_pac_pos_core's body after its type check, with the SA lookup done by the caller:
 * pos_f = bwt_sa(seq->sa). Both callers make the check (the read is UNIQUE or REPEAT). */
static void cal_pac_pos_core_sa(const bntseq_t *bns, bwtint_t pos_f, bwa_seq_t *seq, const int max_mm, const float fnr)
{
	int max_diff, strand;
	max_diff = fnr > 0.0? bwa_cal_maxdiff(seq->len, BWA_AVG_ERR, fnr) : max_mm;
	seq->seQ = seq->mapQ = bwa_approx_mapQ(seq, max_diff);
	seq->pos = bwa_pos_from_sa(bns, pos_f, seq->len + seq->ref_shift, &strand);
	seq->strand = strand;
	seq->seQ = seq->mapQ = bwa_approx_mapQ(seq, max_diff);
	if (seq->pos == (bwtint_t)-1) seq->type = BWA_TYPE_NO_MATCH;
}

/**
 * Derive the actual position in the read from the given suffix array
 * coordinates. Note that the position will be approximate based on
 * whether indels appear in the read and whether calculations are
 * performed from the start or end of the read.
 */
void bwa_cal_pac_pos_core(const bntseq_t *bns, const bwt_t *bwt, bwa_seq_t *seq, const int max_mm, const float fnr)
{
	if (seq->type != BWA_TYPE_UNIQUE && seq->type != BWA_TYPE_REPEAT) return;
	cal_pac_pos_core_sa(bns, bwt_sa(bwt, seq->sa), seq, max_mm, fnr);
}

void bwa_cal_pac_pos(const bntseq_t *bns, const bwt_t *bwt, int n_seqs, bwa_seq_t *seqs, int max_mm, float fnr)
{
	int i, j, strand, n_multi;
	// Pass 1: every SA row the loop below looks up, in its order, resolved in one batch.
	std::vector<bwtint_t> sa;
	sa.reserve((size_t)n_seqs);
	for (i = 0; i != n_seqs; ++i) {
		const bwa_seq_t *p = &seqs[i];
		if (p->type == BWA_TYPE_UNIQUE || p->type == BWA_TYPE_REPEAT) sa.push_back(p->sa);
		for (j = 0; j < p->n_multi; ++j) sa.push_back(p->multi[j].pos);
	}
	bwt_sa_batch(bwt, sa.data(), (int64_t)sa.size(), sa.data());
	// Pass 2: upstream's loop, taking each lookup's result from the batch.
	size_t c = 0;
	for (i = 0; i != n_seqs; ++i) {
		bwa_seq_t *p = &seqs[i];
		if (p->type == BWA_TYPE_UNIQUE || p->type == BWA_TYPE_REPEAT) cal_pac_pos_core_sa(bns, sa[c++], p, max_mm, fnr);
		for (j = n_multi = 0; j < p->n_multi; ++j) {
			bwt_multi1_t *q = p->multi + j;
			q->pos = bwa_pos_from_sa(bns, sa[c++], p->len + q->ref_shift, &strand);
			q->strand = strand;
			if (q->pos != p->pos && q->pos != (bwtint_t)-1)
				p->multi[n_multi++] = *q;
		}
		p->n_multi = n_multi;
	}
}

#define SW_BW 50

// bntseq.c bns_cnt_ambi. bwa-mem3's own variant counts every overlapping N run; this one
// stops at the first, as stock does, and the XN tag must match stock's.
int aln_bns_cnt_ambi(const bntseq_t *bns, int64_t pos_f, int len, int *ref_id)
{
	int left, mid, right, nn;
	if (ref_id) *ref_id = bns_pos2rid(bns, pos_f);
	left = 0; right = bns->n_holes; nn = 0;
	while (left < right) {
		mid = (left + right) >> 1;
		if (pos_f >= bns->ambs[mid].offset + bns->ambs[mid].len) left = mid + 1;
		else if (pos_f + len <= bns->ambs[mid].offset) right = mid;
		else { // overlap
			if (pos_f >= bns->ambs[mid].offset) {
				nn += bns->ambs[mid].offset + bns->ambs[mid].len < pos_f + len?
					bns->ambs[mid].offset + bns->ambs[mid].len - pos_f : len;
			} else {
				nn += bns->ambs[mid].offset + bns->ambs[mid].len < pos_f + len?
					bns->ambs[mid].len : len - (bns->ambs[mid].offset - pos_f);
			}
			break;
		}
	}
	return nn;
}

static bwa_cigar_t *bwa_refine_gapped_core(bwtint_t l_pac, const ubyte_t *pacseq, int len, ubyte_t *seq, int ref_shift, bwtint_t *_rb, int *n_cigar, int64_t alt_pos = -1, int alt_base = 0)
{
	bwa_cigar_t *cigar = 0;
	uint32_t *cigar32 = 0;
	ubyte_t *rseq;
	int64_t k, rb, re, rlen;
	int8_t mat[25];
	int w;

	bwa_fill_scmat(1, 3, mat);
	rb = *_rb; re = rb + len + ref_shift;
	xassert(re <= (int64_t)l_pac, "reference window runs past the packed reference");
	// bwa-mem3's bns_get_seq_into has upstream bns_get_seq's clamp, swap and bridge rules (here
	// 0 <= rb <= re <= l_pac, so none applies) and fills a caller buffer
	xassert(rb <= re, "reference window has a negative length");
	rseq = (ubyte_t*)aln_malloc(re - rb);
	bns_get_seq_into(l_pac, pacseq, rb, re, rseq, &rlen);
	xassert(re - rb == rlen, "reference window length mismatch");
	if (alt_pos >= rb && alt_pos < re) rseq[alt_pos - rb] = alt_base;
	w = abs((int)rlen - len) * 1.5;
	ksw_global(len, seq, rlen, rseq, 5, mat, 5, 1, SW_BW > w? SW_BW : w, n_cigar, &cigar32);
	xassert(*n_cigar > 0, "global alignment returned no CIGAR");
	if ((cigar32[*n_cigar - 1]&0xf) == 1) cigar32[*n_cigar - 1] = (cigar32[*n_cigar - 1]>>4<<4) | 3; // change endding ins to soft clipping
	if ((cigar32[0]&0xf) == 1) cigar32[0] = (cigar32[0]>>4<<4) | 3; // change beginning ins to soft clipping
	if ((cigar32[*n_cigar - 1]&0xf) == 2) --*n_cigar; // delete endding del
	if ((cigar32[0]&0xf) == 2) { // delete beginning del
		*_rb += cigar32[0]>>4;
		--*n_cigar;
		memmove(cigar32, cigar32+1, (*n_cigar) * 4);
	}
	cigar = (bwa_cigar_t*)cigar32;
	for (k = 0; k < *n_cigar; ++k)
		cigar[k] = __cigar_create((cigar32[k]&0xf), (cigar32[k]>>4));
	free(rseq);
	return cigar;
}

static char *bwa_cal_md1(int n_cigar, bwa_cigar_t *cigar, int len, bwtint_t pos, ubyte_t *seq,
						 bwtint_t l_pac, const ubyte_t *pacseq, kstring_t *str, int *_nm)
{
	bwtint_t x, y;
	int z, u, c, nm = 0;
	str->l = 0; // reset
	x = pos; y = 0;
	if (cigar) {
		int k, l;
		for (k = u = 0; k < n_cigar; ++k) {
			l = __cigar_len(cigar[k]);
			if (__cigar_op(cigar[k]) == FROM_M) {
				for (z = 0; z < l && x+z < l_pac; ++z) {
					c = pacseq[(x+z)>>2] >> ((~(x+z)&3)<<1) & 3;
					if (c > 3 || seq[y+z] > 3 || c != seq[y+z]) {
						put_int(str, u);
						kputc("ACGTN"[c], str);
						++nm;
						u = 0;
					} else ++u;
				}
				x += l; y += l;
			} else if (__cigar_op(cigar[k]) == FROM_I || __cigar_op(cigar[k]) == FROM_S) {
				y += l;
				if (__cigar_op(cigar[k]) == FROM_I) nm += l;
			} else if (__cigar_op(cigar[k]) == FROM_D) {
				put_int(str, u);
				kputc('^', str);
				for (z = 0; z < l && x+z < l_pac; ++z)
					kputc("ACGT"[pacseq[(x+z)>>2] >> ((~(x+z)&3)<<1) & 3], str);
				u = 0;
				x += l; nm += l;
			}
		}
	} else { // no gaps
		for (z = u = 0; z < (int)len && x+z < l_pac; ++z) {
			c = pacseq[(x+z)>>2] >> ((~(x+z)&3)<<1) & 3;
			if (c > 3 || seq[y+z] > 3 || c != seq[y+z]) {
				put_int(str, u);
				kputc("ACGTN"[c], str);
				++nm;
				u = 0;
			} else ++u;
		}
	}
	put_int(str, u);
	*_nm = nm;
	return aln_strdup(str->s);
}

static void bwa_correct_trimmed(bwa_seq_t *s)
{
	if (s->len == s->full_len) return;
	if (s->strand == 0) { // forward
		if (s->cigar && __cigar_op(s->cigar[s->n_cigar-1]) == FROM_S) { // the last is S
			s->cigar[s->n_cigar-1] += s->full_len - s->len;
		} else {
			if (s->cigar == 0) {
				s->n_cigar = 2;
				s->cigar = (bwa_cigar_t*)aln_calloc(s->n_cigar, sizeof(bwa_cigar_t));
				s->cigar[0] = __cigar_create(0, s->len);
			} else {
				++s->n_cigar;
				s->cigar = (bwa_cigar_t*)aln_realloc(s->cigar, s->n_cigar * sizeof(bwa_cigar_t));
			}
			s->cigar[s->n_cigar-1] = __cigar_create(3, (s->full_len - s->len));
		}
	} else { // reverse
		if (s->cigar && __cigar_op(s->cigar[0]) == FROM_S) { // the first is S
			s->cigar[0] += s->full_len - s->len;
		} else {
			if (s->cigar == 0) {
				s->n_cigar = 2;
				s->cigar = (bwa_cigar_t*)aln_calloc(s->n_cigar, sizeof(bwa_cigar_t));
				s->cigar[1] = __cigar_create(0, s->len);
			} else {
				++s->n_cigar;
				s->cigar = (bwa_cigar_t*)aln_realloc(s->cigar, s->n_cigar * sizeof(bwa_cigar_t));
				memmove(s->cigar + 1, s->cigar, (s->n_cigar-1) * sizeof(bwa_cigar_t));
			}
			s->cigar[0] = __cigar_create(3, (s->full_len - s->len));
		}
	}
	s->len = s->full_len;
}

void bwa_refine_gapped(const bntseq_t *bns, int n_seqs, bwa_seq_t *seqs, ubyte_t *pacseq,
                       const int64_t *alt_pos, const uint8_t *alt_base)
{
	int i, j, k;
	kstring_t *str;

	for (i = 0; i != n_seqs; ++i) {
		bwa_seq_t *s = seqs + i;
		seq_reverse(s->len, s->seq, 0); // IMPORTANT: s->seq is reversed here!!!
		for (j = k = 0; j < s->n_multi; ++j) {
			bwt_multi1_t *q = s->multi + j;
			int n_cigar;
			if (q->gap) { // gapped alignment
				q->cigar = bwa_refine_gapped_core(bns->l_pac, pacseq, s->len, q->strand? s->rseq : s->seq, q->ref_shift, &q->pos, &n_cigar,
					q->alt_site_plus1 ? (int64_t)((q->alt_site_plus1 - 1) >> 2) : -1,
					(int)((q->alt_site_plus1 - 1) & 3));
				q->n_cigar = n_cigar;
				if (q->cigar) s->multi[k++] = *q;
			} else s->multi[k++] = *q;
		}
		s->n_multi = k; // this squeezes out gapped alignments which failed the CIGAR generation
		if (s->type == BWA_TYPE_NO_MATCH || s->type == BWA_TYPE_MATESW || s->n_gapo == 0) continue;
		s->cigar = bwa_refine_gapped_core(bns->l_pac, pacseq, s->len, s->strand? s->rseq : s->seq, s->ref_shift, &s->pos, &s->n_cigar,
                                              alt_pos ? alt_pos[i] : -1, alt_base ? alt_base[i] : 0);
		if (s->cigar == 0) s->type = BWA_TYPE_NO_MATCH;
	}
	// generate MD tag
	str = (kstring_t*)aln_calloc(1, sizeof(kstring_t));
	for (i = 0; i != n_seqs; ++i) {
		bwa_seq_t *s = seqs + i;
		if (s->type != BWA_TYPE_NO_MATCH) {
			int nm;
			s->md = bwa_cal_md1(s->n_cigar, s->cigar, s->len, s->pos, s->strand? s->rseq : s->seq, bns->l_pac, pacseq, str, &nm);
			s->nm = nm;
		}
		for (j = 0; j < s->n_multi; ++j) {
			bwt_multi1_t *q = s->multi + j;
			if (!q->alt_site_plus1) continue; // untouched hits retain stock XA counts
			char *md = bwa_cal_md1(q->n_cigar, q->cigar, s->len, q->pos, q->strand ? s->rseq : s->seq,
				bns->l_pac, pacseq, str, &q->reference_nm);
			free(md);
		}
	}
	free(str->s); free(str);

	// Correct credited alternatives too: their emitted CIGAR must describe the same
	// searched bases as reference_nm. Leave untouched alternatives byte-identical to stock.
	for (i = 0; i < n_seqs; ++i) {
		bwa_seq_t *s = seqs + i;
		if (s->len != s->full_len) for (j = 0; j < s->n_multi; ++j) {
			bwt_multi1_t *q = s->multi + j;
			if (!q->alt_site_plus1) continue;
			bwa_seq_t t = {};
			t.len = s->len; t.full_len = s->full_len; t.strand = q->strand;
			t.cigar = q->cigar; t.n_cigar = q->n_cigar;
			bwa_correct_trimmed(&t);
			q->cigar = t.cigar; q->n_cigar = t.n_cigar;
		}
		bwa_correct_trimmed(s);
	}
}

int64_t pos_end(const bwa_seq_t *p)
{
	if (p->cigar) {
		int j;
		int64_t x = p->pos;
		for (j = 0; j != p->n_cigar; ++j) {
			int op = __cigar_op(p->cigar[j]);
			if (op == 0 || op == 2) x += __cigar_len(p->cigar[j]);
		}
		return x;
	} else return p->pos + p->len;
}

int64_t pos_end_multi(const bwt_multi1_t *p, int len) // analogy to pos_end()
{
	if (p->cigar) {
		int j;
		int64_t x = p->pos;
		for (j = 0; j != p->n_cigar; ++j) {
			int op = __cigar_op(p->cigar[j]);
			if (op == 0 || op == 2) x += __cigar_len(p->cigar[j]);
		}
		return x;
	} else return p->pos + len;
}

int64_t pos_5(const bwa_seq_t *p)
{
	if (p->type != BWA_TYPE_NO_MATCH)
		return p->strand? pos_end(p) : p->pos;
	return -1;
}

void bwa_print_seq(kstring_t *out, const bwa_seq_t *seq)
{
	int i;
	if (seq->strand == 0) {
		for (i = 0; i < (int)seq->full_len; ++i) kputc("ACGTN"[seq->seq[i]], out);
	} else {
		for (i = (int)seq->full_len - 1; i >= 0; --i) kputc("TGCAN"[seq->seq[i]], out);
	}
}

void bwa_print_sam1(kstring_t *out, const bntseq_t *bns, bwa_seq_t *p, const bwa_seq_t *mate, int mode, int max_top2)
{
	int j;
	if (p->type != BWA_TYPE_NO_MATCH || (mate && mate->type != BWA_TYPE_NO_MATCH)) {
		int seqid, nn, am = 0, flag = p->extra_flag;
		char XT;

		if (p->type == BWA_TYPE_NO_MATCH) {
			p->pos = mate->pos;
			p->strand = mate->strand;
			flag |= SAM_FSU;
			j = 1;
		} else j = pos_end(p) - p->pos; // j is the length of the reference in the alignment

		// get seqid
		nn = aln_bns_cnt_ambi(bns, p->pos, j, &seqid);
		if (p->type != BWA_TYPE_NO_MATCH && (uint64_t)p->pos + (uint64_t)j - (uint64_t)bns->anns[seqid].offset > (uint64_t)bns->anns[seqid].len)
			flag |= SAM_FSU; // flag UNMAP as this alignment bridges two adjacent reference sequences

		// update flag and print it
		if (p->strand) flag |= SAM_FSR;
		if (mate) {
			if (mate->type != BWA_TYPE_NO_MATCH) {
				if (mate->strand) flag |= SAM_FMR;
			} else flag |= SAM_FMU;
		}
		kputs(p->name, out); kputc('\t', out); put_int(out, flag); kputc('\t', out);
		kputs(bns->anns[seqid].name, out); kputc('\t', out);
		put_int(out, (int)(p->pos - bns->anns[seqid].offset + 1)); kputc('\t', out);
		put_int(out, p->mapQ); kputc('\t', out);

		// print CIGAR
		if (p->cigar) {
			for (j = 0; j != p->n_cigar; ++j)
				{ put_int(out, __cigar_len(p->cigar[j])); kputc("MIDS"[__cigar_op(p->cigar[j])], out); }
		} else if (p->type == BWA_TYPE_NO_MATCH) kputc('*', out);
		else { put_int(out, p->len); kputc('M', out); }

		// print mate coordinate
		if (mate && mate->type != BWA_TYPE_NO_MATCH) {
			int m_seqid;
			long long isize;
			am = mate->seQ < p->seQ? mate->seQ : p->seQ; // smaller single-end mapping quality
			// redundant calculation here, but should not matter too much
			aln_bns_cnt_ambi(bns, mate->pos, mate->len, &m_seqid);
			kputc('\t', out); kputs((seqid == m_seqid)? "=" : bns->anns[m_seqid].name, out); kputc('\t', out);
			isize = (seqid == m_seqid)? pos_5(mate) - pos_5(p) : 0;
			if (p->type == BWA_TYPE_NO_MATCH) isize = 0;
			put_int(out, (int)(mate->pos - bns->anns[m_seqid].offset + 1)); kputc('\t', out);
			put_ll(out, isize); kputc('\t', out);
		} else if (mate) {
			kputs("\t=\t", out); put_int(out, (int)(p->pos - bns->anns[seqid].offset + 1)); kputs("\t0\t", out);
		}
		else kputs("\t*\t0\t0\t", out);

		// print sequence and quality
		bwa_print_seq(out, p);
		kputc('\t', out);
		if (p->qual) {
			if (p->strand) seq_reverse(p->len, p->qual, 0); // reverse quality
			kputs((const char*)p->qual, out);
		} else kputc('*', out);

		if (bwa_rg_id[0]) { kputs("\tRG:Z:", out); kputs(bwa_rg_id, out); }
		if (p->bc[0]) { kputs("\tBC:Z:", out); kputs(p->bc, out); }
		if (p->clip_len < (int)p->full_len) { kputs("\tXC:i:", out); put_int(out, p->clip_len); }
		if (p->type != BWA_TYPE_NO_MATCH) {
			int i;
			// calculate XT tag
			XT = "NURM"[p->type];
			if (nn > 10) XT = 'N';
			// print tags
			kputs("\tXT:A:", out); kputc(XT, out); kputc('\t', out);
			kputs((mode & BWA_MODE_COMPREAD)? "NM" : "CM", out); kputs(":i:", out); put_int(out, p->nm);
			if (nn) { kputs("\tXN:i:", out); put_int(out, nn); }
			if (mate) {
				kputs("\tSM:i:", out); put_int(out, (int)p->seQ); kputs("\tAM:i:", out); put_int(out, am);
			}
			if (p->type != BWA_TYPE_MATESW) { // X0 and X1 are not available for this type of alignment
				kputs("\tX0:i:", out); put_int(out, (int)p->c1);
				if ((int)p->c1 <= max_top2) { kputs("\tX1:i:", out); put_int(out, (int)p->c2); }
			}
			kputs("\tXM:i:", out); put_int(out, p->n_mm);
			kputs("\tXO:i:", out); put_int(out, p->n_gapo);
			kputs("\tXG:i:", out); put_int(out, p->n_gapo+p->n_gape);
			if (p->md) { kputs("\tMD:Z:", out); kputs(p->md, out); }
			// print multiple hits
			if (p->n_multi) {
				kputs("\tXA:Z:", out);
				for (i = 0; i < p->n_multi; ++i) {
					bwt_multi1_t *q = p->multi + i;
					int k;
					j = pos_end_multi(q, p->len) - q->pos;
					nn = aln_bns_cnt_ambi(bns, q->pos, j, &seqid);
					kputs(bns->anns[seqid].name, out); kputc(',', out); kputc(q->strand? '-' : '+', out);
					put_int(out, (int)(q->pos - bns->anns[seqid].offset + 1)); kputc(',', out);
					if (q->cigar) {
						for (k = 0; k < (int)q->n_cigar; ++k)
							{ put_int(out, __cigar_len(q->cigar[k])); kputc("MIDS"[__cigar_op(q->cigar[k])], out); }
					} else { put_int(out, p->len); kputc('M', out); }
					kputc(',', out); put_int(out, q->alt_site_plus1 ? q->reference_nm : q->gap + q->mm); kputc(';', out);
				}
			}
		}
		kputc('\n', out);
	} else { // this read has no match
		int flag = p->extra_flag | SAM_FSU;
		if (mate && mate->type == BWA_TYPE_NO_MATCH) flag |= SAM_FMU;
		kputs(p->name, out); kputc('\t', out); put_int(out, flag); kputs("\t*\t0\t0\t*\t*\t0\t0\t", out);
		bwa_print_seq(out, p);
		kputc('\t', out);
		if (p->qual) {
			if (p->strand) seq_reverse(p->len, p->qual, 0); // reverse quality
			kputs((const char*)p->qual, out);
		} else kputc('*', out);
		if (bwa_rg_id[0]) { kputs("\tRG:Z:", out); kputs(bwa_rg_id, out); }
		if (p->bc[0]) { kputs("\tBC:Z:", out); kputs(p->bc, out); }
		if (p->clip_len < (int)p->full_len) { kputs("\tXC:i:", out); put_int(out, p->clip_len); }
		kputc('\n', out);
	}
}

// The header stock bwa 0.7.19 samse prints, with one deliberate exception for a user @HD.
// The Apache2 branch's bwa_print_sam_hdr differs from the release in two ways that show in
// the output: it prints @SQ before @HD and it looks for "@HD" anywhere in the -r text. The
// release is the parity target, so this follows the release's observable behaviour: the
// default @HD, then @SQ (unless the -r text has its own), then the -r text, then pg_line.
// A newline is added to pg_line only if it lacks one (bwa-mem3's @PG line has one).
//
// The exception: when the -r text has a line that starts "@HD<tab>", stock writes that line
// where it sits in the text, after @SQ, which breaks the SAM rule that @HD comes first. Here
// the first such line replaces the default @HD as the first line, and the -r text follows @SQ
// without its @HD lines. This is how mem's header builder (bwa_build_sam_hdr) and
// meth_hdr_text treat a user @HD. The input is still warned about, as in stock, by
// aln_warn_user_hd. A -r text with no @HD line is written verbatim, so the header matches
// stock's byte for byte.
void aln_print_sam_hdr(kstring_t *out, const bntseq_t *bns, const char *hdr_line, const char *pg_line)
{
	int i;
	size_t user_hd_len = 0;
	const char *user_hd = bwa_hdr_first_HD(hdr_line, &user_hd_len);
	const int has_SQ = bwa_hdr_text_has_type(hdr_line, "@SQ\t");
	if (user_hd) { kputsn(user_hd, (int)user_hd_len, out); kputc('\n', out); }
	else kputs("@HD\tVN:1.5\tSO:unsorted\tGO:query\n", out);
	if (!has_SQ) {
		for (i = 0; i < bns->n_seqs; ++i) {
			kputs("@SQ\tSN:", out); kputs(bns->anns[i].name, out); kputs("\tLN:", out); put_int(out, bns->anns[i].len);
			if (bns->anns[i].is_alt) kputs("\tAH:*\n", out);
			else kputc('\n', out);
		}
	}
	if (user_hd) {
		if (bwa_hdr_append_without_HD(out, hdr_line, NULL) < 0) _err_fatal_simple_core("aln", "out of memory");
	} else if (hdr_line) {
		kputs(hdr_line, out); kputc('\n', out);
	}
	if (pg_line && pg_line[0]) {
		size_t n = strlen(pg_line);
		kputs(pg_line, out);
		if (pg_line[n-1] != '\n') kputc('\n', out);
	}
}

// Stock's text names -H and its own function ("[W::bwa_print_sam_hdr] please don't include @HD
// with option -H."), even for samse/sampe -r. aln has no -H, so this names -r and uses aln's
// own message prefix; the test for an @HD line is stock's (a line that starts "@HD<tab>").
void aln_warn_user_hd(FILE *fp, const char *hdr_line)
{
	if (bwa_verbose >= 2 && bwa_hdr_text_has_type(hdr_line, "@HD\t"))
		fprintf(fp, "[W::aln] please don't include @HD with option -r. Continue anyway.\n");
}

void bwase_initialize(void)
{
	int i;
	for (i = 1; i != 256; ++i) g_log_n[i] = (int)(4.343 * log(i) + 0.5);
}

} // namespace bwa_aln
