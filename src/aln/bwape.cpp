/* Ported from bwa (https://github.com/lh3/bwa), Apache2 branch, commit a08c7c0.
 * Copyright (c) Heng Li and the bwa contributors; licensed under the Apache License,
 * Version 2.0 (see LICENSE in this directory).
 *
 * MODIFIED from the original: this file holds bwape.c's pairing half (sampe without the
 * .sai reading and command line) in namespace bwa_aln. Each read's alignments are taken from
 * its own aln array; the dead hash-table branch is dropped; the reference is always
 * the packed in-memory copy. The mate alignment uses bwa-mem3's ksw_align and ksw_global.
 * bwa_cal_pac_pos_pe is cut into four stages and bwa_paired_sw into a counting core and a report
 * (the two stderr lines), so the driver can run them in parallel; each holds upstream's loop body,
 * except that bwa_pe_se_pos and bwa_pe_pair make their SA lookups in batches (bwt_sa_batch) ahead
 * of the code that uses them, and bwa_pe_pair is restructured into per-group phases for that.
 * pairing's insert-size penalty goes through pair_insert_penalty, which defines the conversion
 * of a non-finite penalty as INT_MIN (the value x86-64 builds of upstream produce); --meth
 * and --short-insert pairing skip such a candidate instead.
 * The bwa_paired_sw wrapper itself is not kept (nothing calls it). bwa_pe_pairing and
 * bwa_pe_pair_grouped expose pairing and the grouping to the unit tests. Pairing sorts its rows
 * with aln_pair_sort (pdqsort_128, or a radix sort for large arrays) in place of ks_introsort_128;
 * the sorted array is the same. Known-SNV pairing consumes allele-bearing hit lists and rescue
 * tries single-allele windows. See README.md. */
#include "bwape.h"
#include "aln_alloc.h"

#include <algorithm>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <vector>

#include "../bwa.h"
#include "../kvec.h"
#include "../ksw.h"
#include "../utils.h"
#include "bwase.h"
#include "bwaseqio.h"
#include "bwtgap.h"

namespace bwa_aln {

typedef struct {
	pair64_v arr;
	const bwt_aln1_t *aln[2];
	// --ref-span-insert: each hit's reference span, or null to derive it from aln's n_del/n_ins
	const int32_t *span[2];
	// written by pairing: per end, the reference span of the hit it moved the end to, or -1 when
	// it did not move the end (the end's ref_shift then still describes its hit)
	int32_t moved_span[2];
} pe_data_t;

pe_opt_t *bwa_init_pe_opt(void)
{
	pe_opt_t *po;
	po = (pe_opt_t*)aln_calloc(1, sizeof(pe_opt_t));
	po->max_isize = 500;
	po->force_isize = 0;
	po->max_occ = 100000;
	po->n_multi = 3;
	po->N_multi = 10;
	po->type = BWA_PET_STD;
	po->is_sw = 1;
	po->ap_prior = 1e-5;
	return po;
}

// for normal distribution, this is about 3std
#define OUTLIER_BOUND 2.0

int infer_isize(int n_seqs, bwa_seq_t *seqs[2], isize_info_t *ii, double ap_prior, int64_t L,
                const bntseq_t *bns, int report, bool short_insert, bool ref_span, const uint8_t *excluded,
                const uint8_t *span_excluded)
{
	uint64_t x, *isizes, n_ap = 0;
	int n, i, j, tot, p25, p75, p50, max_len = 1, tmp;
	double skewness = 0.0, kurtosis = 0.0, y;

	ii->avg = ii->std = -1.0;
	ii->low = ii->high = ii->high_bayesian = 0;
	isizes = (uint64_t*)aln_calloc(n_seqs, 8);
	for (i = 0, tot = 0; i != n_seqs; ++i) {
		if (excluded && excluded[i]) continue;
		bwa_seq_t *p[2];
		p[0] = seqs[0] + i; p[1] = seqs[1] + i;
		if (p[0]->mapQ >= 20 && p[1]->mapQ >= 20
			&& (!bns || bns_pos2rid(bns, p[0]->pos) == bns_pos2rid(bns, p[1]->pos))) {
			if (!ref_span) x = (p[0]->pos < p[1]->pos)? p[1]->pos + p[1]->len - p[0]->pos : p[0]->pos + p[0]->len - p[1]->pos;
			else { // the later read's reference end: its start plus the span of the alignment there
				// On equal starts (--short-insert pairs them), read 2's end when only read 2 is reverse,
				// as pairing measures a coincident pair; otherwise read 1's, as before.
				const bool first_later = p[0]->pos > p[1]->pos || (p[0]->pos == p[1]->pos && !(p[1]->strand && !p[0]->strand));
				const bwa_seq_t *b = first_later ? p[0] : p[1], *a = first_later ? p[1] : p[0];
				x = b->pos + (bwtint_t)((int64_t)b->len + b->ref_shift) - a->pos;
			}
			if (x < 100000) isizes[tot++] = x;
		}
		// The fence's floor is the longest read, or with ref_span its longest reference span, so that
		// it is in the same units as the observations.
		for (j = 0; j < 2; ++j) {
			if (ref_span && span_excluded && (span_excluded[i] & (1u << j))) continue;
			const int64_t extent = ref_span ? (int64_t)p[j]->len + p[j]->ref_shift : (int64_t)p[j]->len;
			if (extent > max_len) max_len = (int)extent;
		}
	}
	if (tot < 20) {
		if (report) fprintf(stderr, "[infer_isize] fail to infer insert size: too few good pairs\n");
		free(isizes);
		return -1;
	}
	ks_introsort_64(tot, isizes);
	p25 = isizes[(int)(tot*0.25 + 0.5)];
	p50 = isizes[(int)(tot*0.50 + 0.5)];
	p75 = isizes[(int)(tot*0.75 + 0.5)];
	tmp  = (int)(p25 - OUTLIER_BOUND * (p75 - p25) + .499);
	const int floor = short_insert ? 1 : max_len;
	ii->low = tmp > floor? tmp : floor; // ii->low is unsigned
	ii->high = (int)(p75 + OUTLIER_BOUND * (p75 - p25) + .499);
	if (ii->low > ii->high) {
		if (short_insert) ii->low = ii->high = ii->high_bayesian = 0;
		if (report) fprintf(stderr, "[infer_isize] fail to infer insert size: upper bound is smaller than read length\n");
		free(isizes);
		return -1;
	}
	for (i = 0, x = n = 0; i < tot; ++i)
		if (isizes[i] >= ii->low && isizes[i] <= ii->high)
			++n, x += isizes[i];
	ii->avg = (double)x / n;
	for (i = 0; i < tot; ++i) {
		if (isizes[i] >= ii->low && isizes[i] <= ii->high) {
			double tmp = (isizes[i] - ii->avg) * (isizes[i] - ii->avg);
			ii->std += tmp;
			skewness += tmp * (isizes[i] - ii->avg);
			kurtosis += tmp * tmp;
		}
	}
	kurtosis = kurtosis/n / (ii->std / n * ii->std / n) - 3;
	ii->std = sqrt(ii->std / n); // it would be better as n-1, but n is usually very large
	// Short constant populations can expose the inherited negative variance accumulator.
	// Reject before converting the derived Bayesian bound to an integer.
	if (short_insert && (!isfinite(ii->std) || !isfinite(ii->avg))) {
		ii->low = ii->high = ii->high_bayesian = 0; ii->avg = ii->std = -1.0;
		free(isizes);
		fprintf(stderr, "[infer_isize] fail to infer insert size: weird pairing\n");
		return -1;
	}
	skewness = skewness / n / (ii->std * ii->std * ii->std);
	for (y = 1.0; y < 10.0; y += 0.01)
		if (.5 * erfc(y / M_SQRT2) < ap_prior / L * (y * ii->std + ii->avg)) break;
	{ // std is NaN when every insert is equal (it starts at -1): converting NaN is undefined, and
	  // the weird-pairing branch below discards this value and the n_ap it feeds anyway
		const double hb = y * ii->std + ii->avg + .499;
		ii->high_bayesian = isnan(hb) ? 0 : (bwtint_t)hb;
	}
	for (i = 0; i < tot; ++i)
		if (isizes[i] > ii->high_bayesian) ++n_ap;
	ii->ap_prior = .01 * (n_ap + .01) / tot;
	if (ii->ap_prior < ap_prior) ii->ap_prior = ap_prior;
	free(isizes);
	if (report) fprintf(stderr, "[infer_isize] (25, 50, 75) percentile: (%d, %d, %d)\n", p25, p50, p75);
	if (isnan(ii->std) || p75 > 100000) {
		ii->low = ii->high = ii->high_bayesian = 0; ii->avg = ii->std = -1.0;
		if (report) fprintf(stderr, "[infer_isize] fail to infer insert size: weird pairing\n");
		return -1;
	}
	for (y = 1.0; y < 10.0; y += 0.01)
		if (.5 * erfc(y / M_SQRT2) < ap_prior / L * (y * ii->std + ii->avg)) break;
	ii->high_bayesian = (bwtint_t)(y * ii->std + ii->avg + .499);
	if (report) fprintf(stderr, "[infer_isize] low and high boundaries: %ld and %ld for estimating avg and std\n", (long)ii->low, (long)ii->high);
	if (report) fprintf(stderr, "[infer_isize] inferred external isize from %d pairs: %.3lf +/- %.3lf\n", n, ii->avg, ii->std);
	if (report) fprintf(stderr, "[infer_isize] skewness: %.3lf; kurtosis: %.3lf; ap_prior: %.2e\n", skewness, kurtosis, ii->ap_prior);
	if (report) fprintf(stderr, "[infer_isize] inferred maximum insert size: %ld (%.2lf sigma)\n", (long)ii->high_bayesian, y);
	return 0;
}

/* The insert-size penalty upstream adds to a pair's cost as
 * (int)(-4.343 * log(.5 * erfc(M_SQRT1_2 * fabs(l - avg) / std)) + .499). The value is not
 * always finite: an insert far into the tail of a narrow estimate underflows erfc to 0 (+inf),
 * and a standard deviation of exactly 0 makes an insert at an integer mean 0/0 (NaN).
 * infer_isize can yield zero SD after filtering, but only with a nonintegral mean, so an
 * integer insert still produces +inf rather than NaN. Converting either is undefined: x86-64 builds produce
 * INT_MIN and aarch64 builds INT_MAX for +inf (a constant offset that ranks candidates the
 * same) and 0 for NaN. The changed cost magnitude can alter MAPQ at extreme mismatch penalties
 * even when the winning positions agree. Stock pairing now uses x86-64's INT_MIN on every target; a finite
 * penalty (at least .499 and far below INT_MAX) is converted as before. --meth and --short-insert
 * pairing skip a non-finite candidate before this conversion, so they reach here only with a finite one. */
static inline int pair_insert_penalty(double p)
{
	return isfinite(p) ? (int)p : INT_MIN;
}

/* pdqsort_128's order by (x, y), with an LSD radix sort for large arrays. When the rows' x range and
 * y fit one 63-bit key, ((x - x_min) << by) | y orders the rows exactly as (x, y) does (x - x_min is
 * monotone and does not wrap; y < 2^by), so a stable sort by that key gives the same array as any
 * correct sort (rows equal under the order are identical bytes). Otherwise, and below
 * PAIR_RADIX_MIN rows, pdqsort_128. The sort takes no memory beyond the array: its 2n words hold the
 * n keys and the second buffer. */
enum { PAIR_RADIX_MIN = 256 };
void aln_pair_sort(size_t n, pair64_t *a)
{
	if (n < PAIR_RADIX_MIN) { pdqsort_128(n, a); return; }
	uint64_t x_min = a[0].x, x_max = a[0].x, y_or = 0;
	for (size_t i = 0; i < n; ++i) {
		x_min = a[i].x < x_min ? a[i].x : x_min;
		x_max = a[i].x > x_max ? a[i].x : x_max;
		y_or |= a[i].y;
	}
	const int by = y_or ? 64 - __builtin_clzll(y_or) : 0;
	const uint64_t xr = x_max - x_min;
	const int bx = xr ? 64 - __builtin_clzll(xr) : 0;
	if (bx + by > 63) { pdqsort_128(n, a); return; }
	static_assert(sizeof(pair64_t) == 2 * sizeof(uint64_t), "pair64_t is two words");
	// The array as 2n words, through its bytes (memcpy): a uint64_t pointer into a row may not step
	// past that row's member it points at.
	unsigned char *const w = reinterpret_cast<unsigned char*>(a);
	auto ld = [w](size_t i) { uint64_t v; memcpy(&v, w + 8 * i, 8); return v; };
	auto st = [w](size_t i, uint64_t v) { memcpy(w + 8 * i, &v, 8); };
	// Key i goes to word i once row i (words 2i, 2i + 1) is read: word i <= 2i is part of a row
	// already read. Words [n, 2n) are then free for the second buffer.
	for (size_t i = 0; i < n; ++i) {
		const uint64_t k = (a[i].x - x_min) << by | a[i].y;
		st(i, k);
	}
	size_t k0 = 0, k1 = n; // the first word of the keys and of the second buffer
	const int passes = (bx + by + 7) / 8;
	uint32_t cnt[8][256];
	memset(cnt, 0, sizeof(uint32_t) * 256 * (size_t)passes);
	for (size_t i = 0; i < n; ++i) {
		const uint64_t k = ld(i);
		for (int p = 0; p < passes; ++p) ++cnt[p][k >> (8 * p) & 0xff];
	}
	for (int p = 0; p < passes; ++p) {
		uint32_t *c = cnt[p];
		if (c[ld(k0) >> (8 * p) & 0xff] == n) continue; // every key has this digit
		uint32_t sum = 0;
		for (int b = 0; b < 256; ++b) { const uint32_t t = c[b]; c[b] = sum; sum += t; }
		for (size_t i = 0; i < n; ++i) {
			const uint64_t k = ld(k0 + i);
			st(k1 + c[k >> (8 * p) & 0xff]++, k);
		}
		std::swap(k0, k1);
	}
	// Back to rows: row i is words 2i, 2i + 1. Keys in [0, n) are decoded from the last (rows i' > i
	// at words 2i and 2i + 1 are already done); keys in [n, 2n) from the first (the words written for
	// row i hold keys i' <= i, already read).
	const uint64_t ym = (1ULL << by) - 1;
	if (k0 == 0) {
		for (size_t i = n; i-- > 0;) {
			const uint64_t k = ld(i);
			a[i].x = (k >> by) + x_min;
			a[i].y = k & ym;
		}
	} else {
		for (size_t i = 0; i < n; ++i) {
			const uint64_t k = ld(n + i);
			a[i].x = (k >> by) + x_min;
			a[i].y = k & ym;
		}
	}
}

template <bool SameContig = false>
static int pairing(bwa_seq_t *p[2], pe_data_t *d, const pe_opt_t *opt, int s_mm,
                   const isize_info_t *ii, const bntseq_t *bns = nullptr)
{
	int i, j, o_n, subo_n, cnt_chg = 0, low_bound = ii->low, max_len;
	// --short-insert in effect (-A overrides it): pairing also accepts mates that start at the same
	// base, and floors the outer span at the reads' trimmed lengths (min_outer below).
	const bool coincident = opt->short_insert && !opt->force_isize;
	// --ref-span-insert: the reverse read's end, and the minimum outer span, come from the hits'
	// reference spans (read length plus deletions minus insertions) rather than read lengths.
	const bool ref_span = opt->ref_span_insert;
	auto hit_span = [&](const pair64_t &w) -> int64_t {
		const int j = (int)(w.y & 1);
		if (d->span[j]) return d->span[j][w.y >> 2];
		const bwt_aln1_t *r = d->aln[j] + (w.y >> 2);
		return (int64_t)p[j]->len + (int)r->n_del - (int)r->n_ins;
	};
	// The full read's reference footprint at a hit: its span plus any trimmed bases. Under
	// --short-insert (coincident: in effect unless -A) a fragment can be shorter than the reads, so
	// trimmed bases need not lie in it: the minimum outer span is then the hits' spans alone.
	auto hit_footprint = [&](const pair64_t &w) -> int64_t {
		const bwa_seq_t *q = p[w.y & 1];
		return hit_span(w) + (int64_t)q->full_len - (int64_t)q->len;
	};
	uint64_t o_score, subo_score;
	pair64_t last_pos[2][2], o_pos[2];
	max_len = p[0]->full_len;
	if (max_len < p[1]->full_len) max_len = p[1]->full_len;
	if (low_bound < max_len) low_bound = max_len;
	// The least outer span a pair may have: stock's longer whole read. Under --short-insert (not -A)
	// a fragment can be shorter than the reads, so -q-trimmed bases need not lie inside it: the outer
	// span need only cover the longer trimmed read, as --meth cap rescue already requires.
	const int min_outer = coincident ? std::max(p[0]->len, p[1]->len) : max_len;

	// here v>=u. When ii is set, we check insert size with ii; otherwise with opt->max_isize
#define __pairing_aux(u,v) do { \
		bwtint_t l = (v).x + p[(v).y&1]->len - ((u).x); \
		bwtint_t min_l = (bwtint_t)min_outer; \
		if (ref_span && (u).x != (uint64_t)-1) { \
			l = (v).x + (bwtint_t)hit_span(v) - (u).x; \
			min_l = (bwtint_t)(coincident ? std::max<int64_t>(hit_span(u), hit_span(v)) \
			                                     : std::max<int64_t>(hit_footprint(u), hit_footprint(v))); \
		} \
		if ((u).x != (uint64_t)-1 && ((v).x > (u).x || (coincident && (v).x == (u).x)) \
			&& l >= min_l \
			&& ((ii->high && l <= ii->high_bayesian) || (ii->high == 0 && l <= opt->max_isize))) \
		{ \
			uint64_t s = d->aln[(v).y&1][(v).y>>2].score + d->aln[(u).y&1][(u).y>>2].score; \
			s *= 10; \
			if (ii->high) { \
				const double penalty = -4.343 * log(.5 * erfc(M_SQRT1_2 * fabs(l - ii->avg) / ii->std)) + .499; \
				/* --meth pairing (the only SameContig caller) and --short-insert: a narrow estimate can \
				 * underflow the tail; do not score an unrepresentable candidate. Stock pairing converts \
				 * it as x86-64 does. */ \
				if ((SameContig || opt->short_insert) && (!isfinite(penalty) || penalty > INT_MAX)) break; \
				s += pair_insert_penalty(penalty); \
			} \
			s = s<<32 | (uint32_t)hash_64((u).x<<32 | (v).x); \
			if (s>>32 == o_score>>32) ++o_n; \
			else if (s>>32 < o_score>>32) { subo_n += o_n; o_n = 1; } \
			else ++subo_n; \
			if (s < o_score) subo_score = o_score, o_score = s, o_pos[(u).y&1] = (u), o_pos[(v).y&1] = (v); \
			else if (s < subo_score) subo_score = s; \
		} \
	} while (0)

#define __pairing_aux2(q, w) do { \
		const bwt_aln1_t *r = d->aln[(w).y&1] + ((w).y>>2); \
		(q)->extra_flag |= SAM_FPP; \
		const bool moved = (q)->pos != (w).x || (q)->strand != ((w).y>>1&1); \
		/* Stock installs the hit only when the read moves, and keeps the old hit's ref_shift. The \
		 * option installs the selected hit, and its span, even at the same start and strand: two \
		 * hits there can differ in their indels, and refinement must use the paired hit's span. */ \
		if (moved) d->moved_span[(w).y & 1] = (int32_t)hit_span(w); \
		if (moved || ref_span) { \
			(q)->n_mm = r->n_mm; (q)->n_gapo = r->n_gapo; (q)->n_gape = r->n_gape; (q)->strand = (w).y>>1&1; \
			(q)->score = r->score; \
			(q)->pos = (w).x; \
			if (ref_span) (q)->ref_shift = (int)(hit_span(w) - (int64_t)(q)->len); \
			if (moved && (q)->mapQ > 0) ++cnt_chg; \
		} \
	} while (0)

	o_score = subo_score = (uint64_t)-1;
	o_n = subo_n = 0;
	d->moved_span[0] = d->moved_span[1] = -1;
	/* aln_pair_sort in place of upstream's ks_introsort_128: both order rows by the whole
	 * (x, y), so rows equal under it are identical bytes and the sorted array is the same
	 * (utils.h). The guard keeps the sort from forming a + n on an empty, null array. */
	if (d->arr.n > 1) aln_pair_sort(d->arr.n, d->arr.a);
	/* --short-insert pairs mates that start at the same base (both reads cover the whole
	 * fragment). The loop pairs a reverse hit only with forward hits already seen, so within a
	 * run of equal positions put the forward hits first; the sort alone orders them by hit index. */
	if (coincident)
		for (size_t b = 0, e; b < d->arr.n; b = e) {
			for (e = b + 1; e < d->arr.n && d->arr.a[e].x == d->arr.a[b].x; ++e) {}
			if (e - b > 1)
				std::stable_partition(d->arr.a + b, d->arr.a + e,
				                      [](const pair64_t &q) { return (q.y >> 1 & 1) == 0; });
		}
	for (j = 0; j < 2; ++j) last_pos[j][0].x = last_pos[j][0].y = last_pos[j][1].x = last_pos[j][1].y = (uint64_t)-1;
	if (opt->type == BWA_PET_STD) {
        int last_rid = -1;
		for (i = 0; i < d->arr.n; ++i) {
			pair64_t x = d->arr.a[i];
            if (SameContig) {
                const int rid = bns_pos2rid(bns, x.x);
                if (rid != last_rid) {
                    // Reset only the predecessor cache; aggregate best/runner-up counts
                    // across every eligible contig in this one stock scoring pass.
                    for (j = 0; j < 2; ++j)
                        last_pos[j][0].x = last_pos[j][0].y = last_pos[j][1].x = last_pos[j][1].y = (uint64_t)-1;
                    last_rid = rid;
                }
            }
			int strand = x.y>>1&1;
			if (strand == 1) { // reverse strand, then check
				int y = 1 - (x.y&1);
				__pairing_aux(last_pos[y][1], x);
				__pairing_aux(last_pos[y][0], x);
			} else { // forward strand, then push
				last_pos[x.y&1][0] = last_pos[x.y&1][1];
				last_pos[x.y&1][1] = x;
			}
		}
	} else {
		fprintf(stderr, "[paring] not implemented yet!\n");
		exit(1);
	}
	// set pairing
	//fprintf(stderr, "[%ld, %d, %d, %d]\n", d->arr.n, (int)(o_score>>32), (int)(subo_score>>32), o_n);
	if (o_score != (uint64_t)-1) {
		int mapQ_p = 0; // this is the maximum mapping quality when one end is moved
		//fprintf(stderr, "%d, %d\n", o_n, subo_n);
		if (o_n == 1) {
			if (subo_score == (uint64_t)-1) mapQ_p = 29; // no sub-optimal pair
			else if ((subo_score>>32) - (o_score>>32) > s_mm * 10) mapQ_p = 23; // poor sub-optimal pair
			else {
				int n = subo_n > 255? 255 : subo_n;
				mapQ_p = ((subo_score>>32) - (o_score>>32)) / 2 - g_log_n[n];
				if (mapQ_p < 0) mapQ_p = 0;
			}
		}
		if ((p[0]->pos == o_pos[0].x && p[0]->strand == (o_pos[0].y>>1&1)) && (p[1]->pos == o_pos[1].x && p[1]->strand == (o_pos[1].y>>1&1))) { // both ends not moved
			if (p[0]->mapQ > 0 && p[1]->mapQ > 0) {
				int mapQ = p[0]->mapQ + p[1]->mapQ;
				if (mapQ > 60) mapQ = 60;
				p[0]->mapQ = p[1]->mapQ = mapQ;
			} else {
				if (p[0]->mapQ == 0) p[0]->mapQ = (mapQ_p + 7 < p[1]->mapQ)? mapQ_p + 7 : p[1]->mapQ;
				if (p[1]->mapQ == 0) p[1]->mapQ = (mapQ_p + 7 < p[0]->mapQ)? mapQ_p + 7 : p[0]->mapQ;
			}
		} else if (p[0]->pos == o_pos[0].x && p[0]->strand == (o_pos[0].y>>1&1)) { // [1] moved
			p[1]->seQ = 0; p[1]->mapQ = p[0]->mapQ;
			if (p[1]->mapQ > mapQ_p) p[1]->mapQ = mapQ_p;
		} else if (p[1]->pos == o_pos[1].x && p[1]->strand == (o_pos[1].y>>1&1)) { // [0] moved
			p[0]->seQ = 0; p[0]->mapQ = p[1]->mapQ;
			if (p[0]->mapQ > mapQ_p) p[0]->mapQ = mapQ_p;
		} else { // both ends moved
			p[0]->seQ = p[1]->seQ = 0;
			mapQ_p -= 20;
			if (mapQ_p < 0) mapQ_p = 0;
			p[0]->mapQ = p[1]->mapQ = mapQ_p;
		}
		__pairing_aux2(p[0], o_pos[0]);
		__pairing_aux2(p[1], o_pos[1]);
	}
	return cnt_chg;
}

int bwa_pe_pairing(bwa_seq_t *p[2], pair64_v *arr, const pe_opt_t *opt, int s_mm, const isize_info_t *ii)
{
	pe_data_t d;
	d.arr = *arr;
	d.aln[0] = p[0]->aln, d.aln[1] = p[1]->aln;
	d.span[0] = d.span[1] = nullptr;
	int ret = pairing(p, &d, opt, s_mm, ii);
	*arr = d.arr;
	return ret;
}

int bwa_pe_pairing_same_contig(const bntseq_t *bns, bwa_seq_t *p[2], pair64_v *arr,
                               const pe_opt_t *opt, int s_mm, const isize_info_t *ii,
                               const int32_t *const span[2])
{
    pe_data_t d;
    d.arr = *arr;
    d.aln[0] = p[0]->aln; d.aln[1] = p[1]->aln;
    d.span[0] = span ? span[0] : nullptr; d.span[1] = span ? span[1] : nullptr;
    const int ret = pairing<true>(p, &d, opt, s_mm, ii, bns);
    *arr = d.arr;
    return ret;
}

/* bwa_cal_pac_pos_pe is upstream's single function cut into its stages, so that the driver can
 * run the RNG-free stages in parallel (see bwape.h). Stage bodies are upstream's, in order, apart
 * from the batched SA lookups in bwa_pe_se_pos and bwa_pe_pair (README.md, "Batched SA lookups"). */

void bwa_pe_aln2seq(int n_seqs, bwa_seq_t *seqs[2])
{
	int i, j;
	for (i = 0; i != n_seqs; ++i) {
		for (j = 0; j < 2; ++j) {
			bwa_seq_t *p = seqs[j] + i;
			p->n_multi = 0;
			p->extra_flag |= SAM_FPD | (j == 0? SAM_FR1 : SAM_FR2);
			// generate SE alignment and mapping quality
			bwa_aln2seq(p->n_aln, p->aln, p);
		}
	}
}

void bwa_pe_se_pos(const bntseq_t *bns, const bwt_t *bwt, int n_seqs, bwa_seq_t *seqs[2], const gap_opt_t *gopt)
{
	int i, j;
	// Pass 1: the SA row of every mapped read, in the loop's order, resolved in one batch.
	std::vector<bwtint_t> sa;
	sa.reserve((size_t)n_seqs * 2);
	for (i = 0; i != n_seqs; ++i)
		for (j = 0; j < 2; ++j) {
			const bwa_seq_t *q = seqs[j] + i;
			if (q->type == BWA_TYPE_UNIQUE || q->type == BWA_TYPE_REPEAT) sa.push_back(q->sa);
		}
	bwt_sa_batch(bwt, sa.data(), (int64_t)sa.size(), sa.data());
	// Pass 2: upstream's loop, with bwa_sa2pos's lookup taken from the batch.
	size_t c = 0;
	for (i = 0; i != n_seqs; ++i) {
		bwa_seq_t *p[2];
		for (j = 0; j < 2; ++j) {
			p[j] = seqs[j] + i;
			if (p[j]->type == BWA_TYPE_UNIQUE || p[j]->type == BWA_TYPE_REPEAT) {
				int strand;
				int max_diff = gopt->fnr > 0.0? bwa_cal_maxdiff(p[j]->len, BWA_AVG_ERR, gopt->fnr) : gopt->max_diff;
				p[j]->seQ = p[j]->mapQ = bwa_approx_mapQ(p[j], max_diff);
				p[j]->pos = bwa_pos_from_sa(bns, sa[c++], p[j]->len + p[j]->ref_shift, &strand);
				p[j]->strand = strand;
				if (p[j]->pos == (bwtint_t)-1) p[j]->type = BWA_TYPE_NO_MATCH;
			}
		}
	}
}

void bwa_pe_isize(const bwt_t *bwt, int n_seqs, bwa_seq_t *seqs[2], isize_info_t *ii, const pe_opt_t *opt,
				  const isize_info_t *last_ii)
{
    bwa_pe_isize_ref(bwt->seq_len/2, n_seqs, seqs, ii, opt, last_ii);
}

void bwa_pe_isize_ref(int64_t reference_len, int n_seqs, bwa_seq_t *seqs[2], isize_info_t *ii,
                      const pe_opt_t *opt, const isize_info_t *last_ii, const bntseq_t *bns, int report,
                      const uint8_t *excluded, const uint8_t *span_excluded)
{
	// Shared stock inference/fallback; converted indices must supply the original length.
	infer_isize(n_seqs, seqs, ii, opt->ap_prior, reference_len, bns, report, opt->short_insert,
	            opt->ref_span_insert, excluded, span_excluded);
	if (ii->avg < 0.0 && last_ii->avg > 0.0) *ii = *last_ii;
	if (opt->force_isize) {
		if (report) fprintf(stderr, "[%s] discard insert size estimate as user's request.\n", "bwa_cal_pac_pos_pe");
		ii->low = ii->high = 0; ii->avg = ii->std = -1.0;
	}
}

/* Upstream's eligibility test for pairing: -1 unless both ends are mapped, -2 when an end has
 * more than opt->max_occ hits (upstream's `continue`, which also skips the extra hits), else
 * the number of SA rows the pairing looks up (every row of every alignment of both ends).
 * *n_multi gets an upper bound on the extra hits the pair's body can generate: a read's extra
 * hits are all its hits or none, and none when it has more than max(n_multi, N_multi) + 1. */
static long long pe_pair_rows(bwa_seq_t *p[2], const pe_opt_t *opt, long long *n_multi)
{
	int j, k;
	long long n_occ[2];
	const long long max_multi = (opt->n_multi > opt->N_multi? opt->n_multi : opt->N_multi) + 1LL;
	for (j = 0; j < 2; ++j) {
		n_occ[j] = 0;
		for (k = 0; k < p[j]->n_aln; ++k)
			n_occ[j] += p[j]->aln[k].l - p[j]->aln[k].k + 1;
	}
	*n_multi = 0;
	if (opt->N_multi || opt->n_multi)
		for (j = 0; j < 2; ++j)
			if (n_occ[j] <= max_multi) *n_multi += n_occ[j];
	if (!((p[0]->type == BWA_TYPE_UNIQUE || p[0]->type == BWA_TYPE_REPEAT)
		  && (p[1]->type == BWA_TYPE_UNIQUE || p[1]->type == BWA_TYPE_REPEAT)))
		return -1;
	if (n_occ[0] > opt->max_occ || n_occ[1] > opt->max_occ) {
		*n_multi = 0;
		return -2;
	}
	return n_occ[0] + n_occ[1];
}

/* --known-snvs: one pair where at least one end's hits are given by position (h[j] non-empty).
 * Upstream's per-pair body with that end's array built from its hits and the other end's from its
 * SA rows, one lookup at a time (such pairs are few); the extra hits of a listed end are its other
 * listed hits, under upstream's count rule. A listed end that pairing moves takes its new hit's
 * ref_shift. */
static int pe_pair_listed(const bntseq_t *bns, const bwt_t *bwt, bwa_seq_t *p[2],
						  const std::vector<pe_hit_t> *h[2], const isize_info_t *ii, const pe_opt_t *opt,
						  const gap_opt_t *gopt, int32_t moved_span[2])
{
	int j, cnt_chg = 0;
	std::vector<bwt_aln1_t> syn[2];
	long long n_occ[2];
	for (j = 0; j < 2; ++j) {
		n_occ[j] = 0;
		if (!h[j]->empty()) {
			syn[j].resize(h[j]->size());
			for (size_t k = 0; k < h[j]->size(); ++k) {
				const pe_hit_t &x = (*h[j])[k];
				bwt_aln1_t &a = syn[j][k];
				memset(&a, 0, sizeof a);
				a.n_mm = x.n_mm, a.n_gapo = x.n_gapo, a.n_gape = x.n_gape, a.score = x.score;
				a.n_del = x.ref_shift > 0 ? x.ref_shift : 0;
				a.n_ins = x.ref_shift < 0 ? -x.ref_shift : 0;
			}
			n_occ[j] = (long long)h[j]->size();
		} else
			for (int k = 0; k < p[j]->n_aln; ++k) n_occ[j] += p[j]->aln[k].l - p[j]->aln[k].k + 1;
	}
	const bool mapped = (p[0]->type == BWA_TYPE_UNIQUE || p[0]->type == BWA_TYPE_REPEAT)
		&& (p[1]->type == BWA_TYPE_UNIQUE || p[1]->type == BWA_TYPE_REPEAT);
	if (mapped && (n_occ[0] > opt->max_occ || n_occ[1] > opt->max_occ)) return 0; // upstream's `continue`
	if (mapped) {
		std::vector<pair64_t> arr;
		arr.reserve((size_t)(n_occ[0] + n_occ[1]));
		for (j = 0; j < 2; ++j) {
			if (!h[j]->empty()) {
				for (size_t k = 0; k < h[j]->size(); ++k) {
					pair64_t x;
					x.x = (uint64_t)(*h[j])[k].pos;
					x.y = (uint64_t)k<<2 | (uint64_t)(*h[j])[k].strand<<1 | (uint64_t)j;
					arr.push_back(x);
				}
				continue;
			}
			for (int k = 0; k < p[j]->n_aln; ++k) {
				const bwt_aln1_t *r = p[j]->aln + k;
				const int len = opt->ref_span_insert ? (int)p[j]->len + (int)r->n_del - (int)r->n_ins
				                                     : (int)p[j]->len + p[j]->ref_shift;
				for (bwtint_t l = r->k; l <= r->l; ++l) {
					int strand;
					pair64_t x;
					x.x = bwa_sa2pos(bns, bwt, l, len, &strand);
					x.y = (uint64_t)k<<2 | (uint64_t)strand<<1 | (uint64_t)j;
					arr.push_back(x);
				}
			}
		}
		pe_data_t d;
		d.aln[0] = h[0]->empty() ? p[0]->aln : syn[0].data();
		d.aln[1] = h[1]->empty() ? p[1]->aln : syn[1].data();
		d.span[0] = d.span[1] = nullptr;
		d.arr.a = arr.data(), d.arr.n = d.arr.m = arr.size();
		cnt_chg = pairing(p, &d, opt, gopt->s_mm, ii);
		moved_span[0] = d.moved_span[0], moved_span[1] = d.moved_span[1];
		// ks_override keeps one hit per (start, strand), so the coordinates name the selected hit.
		// With --ref-span-insert, pairing already installed the selected hit's span.
		if (!opt->ref_span_insert)
			for (j = 0; j < 2; ++j)
				for (const pe_hit_t &x : *h[j])
					if ((bwtint_t)x.pos == p[j]->pos && x.strand == (int)p[j]->strand) {
						p[j]->ref_shift = x.ref_shift;
						break;
					}
	}
	if (!(opt->N_multi || opt->n_multi)) return cnt_chg;
	for (j = 0; j < 2; ++j) {
		bwa_seq_t *q = p[j];
		if (q->type == BWA_TYPE_NO_MATCH) continue;
		const int lim = (!(q->extra_flag&SAM_FPP) && p[1-j]->type != BWA_TYPE_NO_MATCH)
			? (q->c1 + q->c2 - 1 > opt->N_multi ? opt->n_multi : opt->N_multi) : opt->n_multi;
		if (h[j]->empty()) {
			bwa_aln2seq_core(q->n_aln, q->aln, q, 0, lim);
			int n_multi = 0;
			for (int k = 0; k < q->n_multi; ++k) {
				int strand;
				bwt_multi1_t m = q->multi[k];
				m.pos = bwa_sa2pos(bns, bwt, m.pos, q->len + m.ref_shift, &strand);
				m.strand = strand;
				if (m.pos != q->pos && m.pos != (bwtint_t)-1) q->multi[n_multi++] = m;
			}
			q->n_multi = n_multi;
			continue;
		}
		if (!lim) continue; // as bwa_aln2seq_core with no extra hits asked for
		free(q->multi);
		q->multi = 0, q->n_multi = 0;
		if (n_occ[j] > lim + 1) continue;
		q->multi = (bwt_multi1_t*)aln_calloc((size_t)n_occ[j], sizeof(bwt_multi1_t));
		for (const pe_hit_t &x : *h[j]) {
			// the primary only: a hit at its start on the other strand is an alternative
			if ((bwtint_t)x.pos == q->pos && x.strand == (int)q->strand) continue;
			bwt_multi1_t &m = q->multi[q->n_multi++];
			m.pos = (bwtint_t)x.pos;
			m.strand = x.strand;
			m.gap = x.n_gapo + x.n_gape;
			m.mm = x.n_mm;
			m.ref_shift = x.ref_shift;
			m.alt_site_plus1 = x.alt_site_plus1;
		}
	}
	return cnt_chg;
}

/* Upstream's loop over the pairs, restructured so that its SA lookups are made in batches. The
 * pairs are taken in groups of consecutive pairs whose weight (pairing rows + the bound on extra
 * hits + 1 per pair) is at most group_rows; a heavier pair is a group alone, so the group's
 * buffers hold at most group_rows entries, or one pair's (no more than upstream holds for that
 * pair). Per group: (A) every pairing row, in upstream's push order, is resolved; (B) pair by
 * pair, upstream's body runs up to the extra hits' lookups, building each pair's array from the
 * resolved rows in the same order upstream pushes it, and pairing; (C) the extra hits' rows of
 * the group are resolved and the rest of the body runs pair by pair. Each pair's state is
 * touched only by its own body, and every value a stage reads is the value upstream's single
 * pass would read there, so the output is the same. The buffers are std::vectors: an allocation
 * failure ends the process with an uncaught std::bad_alloc rather than aln_alloc's message. */
int bwa_pe_pair_grouped(const bntseq_t *bns, const bwt_t *bwt, int n_seqs, bwa_seq_t *seqs[2],
						const isize_info_t *ii, const pe_opt_t *opt, const gap_opt_t *gopt, long long group_rows,
						const std::vector<pe_hit_t> *const hits[2], int32_t *const moved_span[2])
{
	int i, j, g0, g1, cnt_chg = 0;
	if (group_rows < 1) group_rows = 1;
	const int do_multi = opt->N_multi || opt->n_multi;
	pe_data_t *d;
	std::vector<pair64_t> arr;      // per pairing row of the group: (pos, k<<2 | strand<<1 | j)
	std::vector<bwtint_t> rows;     // the group's pairing rows, resolved in place to SA values
	std::vector<long long> st;      // per pair of the group: its start in arr, or pe_pair_rows' -1 / -2
	std::vector<long long> st_n;    // per pair of the group: its number of pairing rows
	std::vector<bwtint_t> mrows;    // the group's extra hits' rows, resolved in place
	std::vector<uint8_t> did;       // per read of the group: its extra hits were generated

	d = (pe_data_t*)aln_calloc(1, sizeof(pe_data_t)); // span[] stays null: spans come from aln

	for (g0 = 0; g0 < n_seqs; g0 = g1) {
		long long n_rows = 0, weight = 0;
		st.clear(), st_n.clear();
		for (g1 = g0; g1 < n_seqs; ++g1) {
			bwa_seq_t *p[2] = {seqs[0] + g1, seqs[1] + g1};
			long long nm = 0, r;
			if (hits && (!hits[0][g1].empty() || !hits[1][g1].empty())) r = -3; // pe_pair_listed
			else r = pe_pair_rows(p, opt, &nm);
			const long long w = (r > 0? r : 0) + nm + 1;
			if (g1 > g0 && weight + w > group_rows) break;
			weight += w;
			st.push_back(r < 0? r : n_rows);
			st_n.push_back(r < 0? 0 : r);
			if (r > 0) n_rows += r;
		}
		// (A) the pairing rows, in upstream's order: end j, then alignment k, then row l
		arr.resize((size_t)n_rows);
		rows.resize((size_t)n_rows);
		for (i = g0; i < g1; ++i) {
			if (st[i - g0] < 0) continue;
			pair64_t *x = arr.data() + st[i - g0];
			bwtint_t *row = rows.data() + st[i - g0];
			for (j = 0; j < 2; ++j) {
				const bwa_seq_t *q = seqs[j] + i;
				for (int k = 0; k < q->n_aln; ++k) {
					const bwt_aln1_t *r = q->aln + k;
					for (bwtint_t l = r->k; l <= r->l; ++l, ++x, ++row) {
						*row = l;
						x->y = k<<2 | j;
					}
				}
			}
		}
		bwt_sa_batch(bwt, rows.data(), (int64_t)rows.size(), rows.data());

		// (B) upstream's body up to the extra hits' lookups
		mrows.clear();
		did.assign((size_t)(g1 - g0) * 2, 0);
		for (i = g0; i < g1; ++i) {
			bwa_seq_t *p[2];
			for (j = 0; j < 2; ++j) {
				p[j] = seqs[j] + i;
				d->aln[j] = p[j]->aln;
			}
			const long long s0 = st[i - g0];
			if (moved_span) moved_span[0][i] = moved_span[1][i] = -1;
			if (s0 == -2) continue;
			if (s0 == -3) {
				const std::vector<pe_hit_t> *h[2] = {hits[0] + i, hits[1] + i};
				int32_t moved[2] = {-1, -1};
				cnt_chg += pe_pair_listed(bns, bwt, p, h, ii, opt, gopt, moved);
				if (moved_span) moved_span[0][i] = moved[0], moved_span[1][i] = moved[1];
				continue;
			}
			if (s0 >= 0) { // only when both ends mapped
				const long long nr = st_n[i - g0];
				pair64_t *a = arr.data() + s0;
				const bwtint_t *sa = rows.data() + s0;
				if (!opt->ref_span_insert)
					for (long long c = 0; c < nr; ++c) {
						int strand;
						const int jj = (int)(a[c].y & 1);
						a[c].x = bwa_pos_from_sa(bns, sa[c], p[jj]->len + p[jj]->ref_shift, &strand);
						a[c].y |= (uint64_t)(strand<<1);
					}
				else // --ref-span-insert: a reverse hit's start from its own span, not the best hit's
					for (long long c = 0; c < nr; ++c) {
						int strand;
						const int jj = (int)(a[c].y & 1);
						const bwt_aln1_t *r = p[jj]->aln + (a[c].y >> 2);
						a[c].x = bwa_pos_from_sa(bns, sa[c], (int)p[jj]->len + (int)r->n_del - (int)r->n_ins, &strand);
						a[c].y |= (uint64_t)(strand<<1);
					}
				d->arr.a = a, d->arr.n = d->arr.m = (size_t)nr;
				cnt_chg += pairing(p, d, opt, gopt->s_mm, ii);
				if (moved_span) moved_span[0][i] = d->moved_span[0], moved_span[1][i] = d->moved_span[1];
			}

			if (do_multi) {
				for (j = 0; j < 2; ++j) {
					if (p[j]->type != BWA_TYPE_NO_MATCH) {
						if (!(p[j]->extra_flag&SAM_FPP) && p[1-j]->type != BWA_TYPE_NO_MATCH) {
							bwa_aln2seq_core(p[j]->n_aln, d->aln[j], p[j], 0, p[j]->c1+p[j]->c2-1 > opt->N_multi? opt->n_multi : opt->N_multi);
						} else bwa_aln2seq_core(p[j]->n_aln, d->aln[j], p[j], 0, opt->n_multi);
						did[(size_t)(i - g0) * 2 + j] = 1;
						for (int k = 0; k < p[j]->n_multi; ++k) mrows.push_back(p[j]->multi[k].pos);
					}
				}
			}
		}

		// (C) the extra hits' positions
		bwt_sa_batch(bwt, mrows.data(), (int64_t)mrows.size(), mrows.data());
		size_t c = 0;
		for (i = g0; i < g1; ++i) {
			for (j = 0; j < 2; ++j) {
				if (!did[(size_t)(i - g0) * 2 + j]) continue;
				bwa_seq_t *pj = seqs[j] + i;
				int k, n_multi;
				for (k = 0, n_multi = 0; k < pj->n_multi; ++k) {
					int strand;
					bwt_multi1_t *q = pj->multi + k;
					q->pos = bwa_pos_from_sa(bns, mrows[c++], pj->len + q->ref_shift, &strand);
					q->strand = strand;
					if (q->pos != pj->pos && q->pos != (bwtint_t)-1)
						pj->multi[n_multi++] = *q;
				}
				pj->n_multi = n_multi;
			}
		}
	}

	d->arr.a = 0; // a view into arr
	free(d);
	return cnt_chg;
}

int bwa_pe_pair(const bntseq_t *bns, const bwt_t *bwt, int n_seqs, bwa_seq_t *seqs[2],
				const isize_info_t *ii, const pe_opt_t *opt, const gap_opt_t *gopt,
				const std::vector<pe_hit_t> *const hits[2], int32_t *const moved_span[2])
{
	return bwa_pe_pair_grouped(bns, bwt, n_seqs, seqs, ii, opt, gopt, ALN_PE_GROUP_ROWS, hits, moved_span);
}

int bwa_cal_pac_pos_pe(const bntseq_t *bns, const bwt_t *bwt, int n_seqs, bwa_seq_t *seqs[2],
					   isize_info_t *ii, const pe_opt_t *opt, const gap_opt_t *gopt,
					   const isize_info_t *last_ii)
{
	// SE
	bwa_pe_aln2seq(n_seqs, seqs);
	bwa_pe_se_pos(bns, bwt, n_seqs, seqs, gopt);
	bwa_pe_isize(bwt, n_seqs, seqs, ii, opt, last_ii);
	return bwa_pe_pair(bns, bwt, n_seqs, seqs, ii, opt, gopt);
}

#define SW_MIN_MATCH_LEN 20
#define SW_MIN_MAPQ 17

// cnt = n_mm<<16 | n_gapo<<8 | n_gape. min_ref is the reference that must remain from *beg: stock
// requires room for the whole mate (len); --short-insert requires only SW_MIN_MATCH_LEN, so a mate
// whose overhang runs past the reference end can still be aligned locally and clipped.
// --known-snvs: sub_pos >= 0 puts sub_base at that packed position of the window (the counts are
// then against that window), and *score gets the local score. *tie (when set) gets the best score
// when it is tied at two loci that do not overlap, which leaves no alignment.
static bwa_cigar_t *bwa_sw_core(bwtint_t l_pac, const ubyte_t *pacseq, int len, const ubyte_t *seq, int64_t *beg, int reglen, int *n_cigar, uint32_t *_cnt, int min_ref,
								int64_t sub_pos = -1, int sub_base = 0, int *score = nullptr, int *tie = nullptr)
{
	kswr_t r;
	uint32_t *cigar32 = 0;
	bwa_cigar_t *cigar = 0;
	ubyte_t *ref_seq;
	bwtint_t k, x, y, l;
	int xtra, gscore;
	int8_t mat[25];

	bwa_fill_scmat(1, 3, mat);
	// check whether there are too many N's
	if (reglen < SW_MIN_MATCH_LEN || (int64_t)l_pac - *beg < min_ref) return 0;
	for (k = 0, x = 0; k < len; ++k)
		if (seq[k] >= 4) ++x;
	if ((float)x/len >= 0.25 || len - x < SW_MIN_MATCH_LEN) return 0;

	// get reference subsequence
	ref_seq = (ubyte_t*)aln_calloc(reglen, 1);
	for (k = *beg, l = 0; l < reglen && k < l_pac; ++k)
		ref_seq[l++] = pacseq[k>>2] >> ((~k&3)<<1) & 3;
	if (sub_pos >= *beg && sub_pos < *beg + (int64_t)l) ref_seq[sub_pos - *beg] = (ubyte_t)sub_base;

	// do alignment
	xtra = KSW_XSUBO | KSW_XSTART | (len < 250? KSW_XBYTE : 0);
	r = ksw_align(len, (uint8_t*)seq, l, ref_seq, 5, mat, 5, 1, xtra, 0);
	gscore = ksw_global(r.qe - r.qb + 1, &seq[r.qb], r.te - r.tb + 1, &ref_seq[r.tb], 5, mat, 5, 1, 50, n_cigar, &cigar32);
	cigar = (bwa_cigar_t*)cigar32;
	for (k = 0; k < *n_cigar; ++k)
		cigar[k] = __cigar_create((cigar32[k]&0xf), (cigar32[k]>>4));

	if (r.score < SW_MIN_MATCH_LEN || r.score2 == r.score || gscore != r.score) { // poor hit or tandem hits or weird alignment
		if (tie && r.score >= SW_MIN_MATCH_LEN && r.score2 == r.score) *tie = r.score;
		free(cigar); free(ref_seq); *n_cigar = 0;
		return 0;
	}

	// check whether the alignment is good enough
	for (k = 0, x = y = 0; k < *n_cigar; ++k) {
		bwa_cigar_t c = cigar[k];
		if (__cigar_op(c) == FROM_M) x += __cigar_len(c), y += __cigar_len(c);
		else if (__cigar_op(c) == FROM_D) x += __cigar_len(c);
		else y += __cigar_len(c);
	}
	if (x < SW_MIN_MATCH_LEN || y < SW_MIN_MATCH_LEN) { // not good enough
		free(cigar); free(ref_seq);
		*n_cigar = 0;
		return 0;
	}

	{ // update cigar and coordinate;
		int start = r.qb, end = r.qe + 1;
		*beg += r.tb;
		cigar = (bwa_cigar_t*)aln_realloc(cigar, sizeof(bwa_cigar_t) * (*n_cigar + 2));
		if (start) {
			memmove(cigar + 1, cigar, sizeof(bwa_cigar_t) * (*n_cigar));
			cigar[0] = __cigar_create(3, start);
			++(*n_cigar);
		}
		if (end < len) {
			/*cigar[*n_cigar] = 3<<14 | (len - end);*/
			cigar[*n_cigar] = __cigar_create(3, (len - end));
			++(*n_cigar);
		}
	}

	{ // set *cnt
		int n_mm, n_gapo, n_gape;
		n_mm = n_gapo = n_gape = 0;
		x = r.tb; y = r.qb;
		for (k = 0; k < *n_cigar; ++k) {
			bwa_cigar_t c = cigar[k];
			if (__cigar_op(c) == FROM_M) {
				for (l = 0; l < (__cigar_len(c)); ++l)
					if (ref_seq[x+l] < 4 && seq[y+l] < 4 && ref_seq[x+l] != seq[y+l]) ++n_mm;
				x += __cigar_len(c), y += __cigar_len(c);
			} else if (__cigar_op(c) == FROM_D) {
				x += __cigar_len(c), ++n_gapo, n_gape += (__cigar_len(c)) - 1;
			} else if (__cigar_op(c) == FROM_I) {
				y += __cigar_len(c), ++n_gapo, n_gape += (__cigar_len(c)) - 1;
			}
		}
		*_cnt = (uint32_t)n_mm<<16 | n_gapo<<8 | n_gape;
	}
	if (score) *score = r.score;
	
	free(ref_seq);
	return cigar;
}

int64_t aln_rescue_anchor_end(const bwa_seq_t *anchor, const pe_opt_t *opt)
{
	// Stock takes the anchor's end from its read length; --ref-span-insert from its reference span.
	return (int64_t)anchor->pos + anchor->len + (opt->ref_span_insert ? anchor->ref_shift : 0);
}

int64_t aln_rescue_window_floor(const bwa_seq_t *anchor, const pe_opt_t *opt)
{
	// A forward anchor's reverse mate starts after the anchor ends (stock), or at its start.
	return opt->short_insert ? (int64_t)anchor->pos : aln_rescue_anchor_end(anchor, opt);
}

int64_t aln_rescue_window_ceiling(const bwa_seq_t *anchor, const pe_opt_t *opt)
{
	// A reverse anchor's forward mate ends before the anchor starts (stock), or at its end.
	return (int64_t)anchor->pos + (opt->short_insert ? anchor->len + anchor->ref_shift : 0);
}

bool aln_rescue_within_fragment(const bwa_seq_t *anchor, int64_t mate_beg, const bwa_cigar_t *cigar,
                                int n_cigar)
{
	const int64_t mate_end = mate_beg + bwa_cigar_ref_span(cigar, n_cigar);
	const int64_t anchor_beg = (int64_t)anchor->pos, anchor_end = anchor_beg + anchor->len + anchor->ref_shift;
	if (anchor->strand == 0) return mate_beg >= anchor_beg && mate_end >= anchor_end; // reverse mate
	return mate_beg <= anchor_beg && mate_end <= anchor_end;                          // forward mate
}

int aln_rescue_pick(const pe_rescue_trial_t *t, int n, const bwa_seq_t *anchor, const pe_opt_t *popt)
{
	int pick = -1, tie = 0;
	int64_t max_beg = 0, min_end = 0; // intersection of all eligible equal-best spans
	for (int i = 0; i < n; ++i) {
		tie = std::max(tie, t[i].tie);
		if (!t[i].cigar) continue;
		if (popt->short_insert && !aln_rescue_within_fragment(anchor, t[i].beg, t[i].cigar, t[i].n_cigar)) continue;
		if (pick < 0 || t[i].score > t[pick].score) {
			pick = i;
			max_beg = t[i].beg;
			min_end = t[i].beg + bwa_cigar_ref_span(t[i].cigar, t[i].n_cigar);
		} else if (t[i].score == t[pick].score) {
			max_beg = std::max(max_beg, t[i].beg);
			min_end = std::min(min_end, t[i].beg + bwa_cigar_ref_span(t[i].cigar, t[i].n_cigar));
		}
	}
	// A trial whose own window ties two loci at a score the pick does not beat leaves the mate as
	// ambiguous as that window: the pick is not the unique best on a genome holding both alleles.
	if (pick >= 0 && tie >= t[pick].score) return -1;
	return pick >= 0 && max_beg >= min_end ? -1 : pick;
}

void aln_rescue_window(int64_t base, bool mate_reverse, int len, const isize_info_t *ii, bool exact,
                       int64_t *beg, int64_t *end)
{
	if (!exact) { // sampe's arithmetic, operation for operation (each assignment truncates)
		*beg = mate_reverse ? (int64_t)(base + ii->avg - 3 * ii->std - len * 1.5)
		                    : (int64_t)(base - ii->avg - 3 * ii->std - len * 0.5);
		*end = (int64_t)(*beg + 6 * ii->std + 2 * len);
		return;
	}
	// Offsets from the integer base, so the rounding does not depend on where the anchor lies.
	const double lo = mate_reverse ? ii->avg - 3 * ii->std - len * 1.5 : -ii->avg - 3 * ii->std - len * 0.5;
	const double hi = mate_reverse ? ii->avg + 3 * ii->std + len * 0.5 : -ii->avg + 3 * ii->std + len * 1.5;
	*beg = base + (int64_t)floor(lo);
	*end = base + (int64_t)ceil(hi);
}

void bwa_paired_sw_core(const bntseq_t *bns, const ubyte_t *_pacseq, int n_seqs, bwa_seq_t *seqs[2], const pe_opt_t *popt,
						const isize_info_t *ii, uint64_t n_tot[2], uint64_t n_mapped[2],
						const pe_alt_sites_t *alt, int64_t *const alt_site[2])
{
	const ubyte_t *pacseq = _pacseq;
	int i;
	std::vector<std::pair<int64_t, uint8_t>> sites; // --known-snvs: the site alleles in a window
	std::vector<pe_rescue_trial_t> trials;           // --known-snvs: the window's alignments

	if (!popt->is_sw || ii->avg < 0.0) return;

	// perform mate alignment
	for (i = 0; i != n_seqs; ++i) {
		bwa_seq_t *p[2];
		p[0] = seqs[0] + i; p[1] = seqs[1] + i;
		if ((p[0]->mapQ >= SW_MIN_MAPQ || p[1]->mapQ >= SW_MIN_MAPQ) && (p[0]->extra_flag&SAM_FPP) == 0) { // unpaired and one read has high mapQ
			int k, n_cigar[2], is_singleton, mapQ = 0, mq_adjust[2];
			int64_t beg[2], end[2], used_site[2] = {-1, -1};
			bwa_cigar_t *cigar[2];
			uint32_t cnt[2];

			/* In the following, _pref points to the reference read
			 * which must be aligned; _pmate points to its mate which is
			 * considered to be modified. */

#define __set_rght_coor(_a, _b, _pref, _pmate) do {						\
				aln_rescue_window((int64_t)_pref->pos, true, _pmate->len, ii, popt->exact_rescue_window, &(_a), &(_b)); \
				if ((_a) < aln_rescue_window_floor(_pref, popt)) (_a) = aln_rescue_window_floor(_pref, popt); \
				if ((_b) > bns->l_pac) (_b) = bns->l_pac;				\
			} while (0)

#define __set_left_coor(_a, _b, _pref, _pmate) do {						\
				aln_rescue_window(aln_rescue_anchor_end(_pref, popt), false, _pmate->len, ii, popt->exact_rescue_window, \
								  &(_a), &(_b));						\
				if ((_a) < 0) (_a) = 0;									\
				if ((_b) > aln_rescue_window_ceiling(_pref, popt)) (_b) = aln_rescue_window_ceiling(_pref, popt); \
			} while (0)
			
#define __set_fixed(_pref, _pmate, _beg, _cnt) do {						\
				_pmate->type = BWA_TYPE_MATESW;							\
				_pmate->pos = _beg;										\
				_pmate->seQ = _pref->seQ;								\
				_pmate->strand = (popt->type == BWA_PET_STD)? 1 - _pref->strand : _pref->strand; \
				_pmate->n_mm = _cnt>>16; _pmate->n_gapo = _cnt>>8&0xff; _pmate->n_gape = _cnt&0xff; \
				_pmate->extra_flag |= SAM_FPP;							\
				_pref->extra_flag |= SAM_FPP;							\
			} while (0)

			mq_adjust[0] = mq_adjust[1] = 255; // not effective
			is_singleton = (p[0]->type == BWA_TYPE_NO_MATCH || p[1]->type == BWA_TYPE_NO_MATCH)? 1 : 0;

			++n_tot[is_singleton];
			cigar[0] = cigar[1] = 0;
			n_cigar[0] = n_cigar[1] = 0;
			if (popt->type != BWA_PET_STD) continue; // other types of pairing is not considered
			for (k = 0; k < 2; ++k) { // p[1-k] is the reference read and p[k] is the read considered to be modified
				ubyte_t *seq;
				if (p[1-k]->type == BWA_TYPE_NO_MATCH) continue; // if p[1-k] is unmapped, skip
				{ // note that popt->type == BWA_PET_STD always true; in older versions, there was a branch for color-space FF/RR reads
					if (p[1-k]->strand == 0) { // then the mate is on the reverse strand and has larger coordinate
						__set_rght_coor(beg[k], end[k], p[1-k], p[k]);
						seq = p[k]->rseq;
					} else { // then the mate is on forward stand and has smaller coordinate
						__set_left_coor(beg[k], end[k], p[1-k], p[k]);
						seq = p[k]->seq;
						seq_reverse(p[k]->len, seq, 0); // because ->seq is reversed; this will reversed back shortly
					}
				}
				// perform SW alignment
				const int min_ref = popt->short_insert ? SW_MIN_MATCH_LEN : p[k]->len;
				if (!alt) cigar[k] = bwa_sw_core(bns->l_pac, pacseq, p[k]->len, seq, &beg[k], end[k] - beg[k], &n_cigar[k], &cnt[k], min_ref);
				else { // the reference window, then each site allele in it (aln_rescue_pick)
					const int64_t beg0 = beg[k];
					sites.clear();
					alt->list(alt->ctx, beg0, end[k], &sites);
					trials.assign(sites.size() + 1, pe_rescue_trial_t{nullptr, 0, 0, beg0, 0, -1, 0});
					for (size_t t = 0; t < trials.size(); ++t) {
						pe_rescue_trial_t &x = trials[t];
						if (t > 0) x.site = aln_site_key(sites[t - 1].first, sites[t - 1].second);
						x.cigar = bwa_sw_core(bns->l_pac, pacseq, p[k]->len, seq, &x.beg, end[k] - beg0, &x.n_cigar, &x.cnt, min_ref,
											  t ? sites[t - 1].first : -1, t ? sites[t - 1].second : 0, &x.score, &x.tie);
					}
					const int pick = aln_rescue_pick(trials.data(), (int)trials.size(), p[1-k], popt);
					cigar[k] = 0, n_cigar[k] = 0;
					for (int t = 0; t < (int)trials.size(); ++t) {
						if (t != pick) { free(trials[t].cigar); continue; }
						cigar[k] = trials[t].cigar, n_cigar[k] = trials[t].n_cigar, cnt[k] = trials[t].cnt;
						beg[k] = trials[t].beg, used_site[k] = trials[t].site;
					}
				}
				if (cigar[k] && popt->short_insert && !aln_rescue_within_fragment(p[1-k], beg[k], cigar[k], n_cigar[k])) {
					free(cigar[k]); cigar[k] = 0; n_cigar[k] = 0;
				}
				if (cigar[k] && p[k]->type != BWA_TYPE_NO_MATCH) { // re-evaluate cigar[k]
					int s_old, clip = 0, s_new;
					if (__cigar_op(cigar[k][0]) == 3) clip += __cigar_len(cigar[k][0]);
					if (__cigar_op(cigar[k][n_cigar[k]-1]) == 3) clip += __cigar_len(cigar[k][n_cigar[k]-1]);
					s_old = (int)((p[k]->n_mm * 9 + p[k]->n_gapo * 13 + p[k]->n_gape * 2) / 3. * 8. + .499);
					s_new = (int)(((cnt[k]>>16) * 9 + (cnt[k]>>8&0xff) * 13 + (cnt[k]&0xff) * 2 + clip * 3) / 3. * 8. + .499);
					s_old += -4.343 * log(ii->ap_prior / bns->l_pac);
					s_new += (int)(-4.343 * log(.5 * erfc(M_SQRT1_2 * 1.5) + .499)); // assume the mapped isize is 1.5\sigma
					if (s_old < s_new) { // reject SW alignment
						mq_adjust[k] = s_new - s_old;
						free(cigar[k]); cigar[k] = 0; n_cigar[k] = 0;
					} else mq_adjust[k] = s_old - s_new;
				}
				// now revserse sequence back such that p[*]->seq looks untouched
				if (popt->type == BWA_PET_STD) {
					if (p[1-k]->strand == 1) seq_reverse(p[k]->len, seq, 0);
				} else {
					if (p[1-k]->strand == 0) seq_reverse(p[k]->len, seq, 0);
				}
			}
			k = -1; // no read to be changed
			if (cigar[0] && cigar[1]) {
				k = p[0]->mapQ < p[1]->mapQ? 0 : 1; // p[k] to be fixed
				mapQ = abs(p[1]->mapQ - p[0]->mapQ);
			} else if (cigar[0]) k = 0, mapQ = p[1]->mapQ;
			else if (cigar[1]) k = 1, mapQ = p[0]->mapQ;
			// Under --short-insert a rescue can start at the anchor's own base, so a mate rescued at
			// reference offset 0 has the pos an unmapped mate also has: install it anyway.
			if (k >= 0 && (p[k]->pos != beg[k] ||
			               (popt->short_insert && p[k]->type == BWA_TYPE_NO_MATCH))) {
				++n_mapped[is_singleton];
				{ // recalculate mapping quality
					int tmp = (int)p[1-k]->mapQ - p[k]->mapQ/2 - 8;
					if (tmp <= 0) tmp = 1;
					if (mapQ > tmp) mapQ = tmp;
					p[k]->mapQ = p[1-k]->mapQ = mapQ;
					p[k]->seQ = p[1-k]->seQ = p[1-k]->seQ < mapQ? p[1-k]->seQ : mapQ;
					if (p[k]->mapQ > mq_adjust[k]) p[k]->mapQ = mq_adjust[k];
					if (p[k]->seQ > mq_adjust[k]) p[k]->seQ = mq_adjust[k];
				}
				// update CIGAR
				free(p[k]->cigar); p[k]->cigar = cigar[k]; cigar[k] = 0;
				p[k]->n_cigar = n_cigar[k];
				// update the rest of information
				__set_fixed(p[1-k], p[k], beg[k], cnt[k]);
				if (alt_site) alt_site[k][i] = used_site[k];
			}
			free(cigar[0]); free(cigar[1]);
		}
	}
}

void bwa_paired_sw_report(const uint64_t n_tot[2], const uint64_t n_mapped[2])
{
	fprintf(stderr, "[bwa_paired_sw] %lld out of %lld Q%d singletons are mated.\n",
			(long long)n_mapped[1], (long long)n_tot[1], SW_MIN_MAPQ);
	fprintf(stderr, "[bwa_paired_sw] %lld out of %lld Q%d discordant pairs are fixed.\n",
			(long long)n_mapped[0], (long long)n_tot[0], SW_MIN_MAPQ);
}

} // namespace bwa_aln
