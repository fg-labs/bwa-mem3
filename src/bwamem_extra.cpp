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

Authors: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
         Heng Li <hli@jimmy.harvard.edu>
*****************************************************************************************/

#include <limits.h>
#include "bwa.h"
#include "bwamem.h"
#include "bntseq.h"
#include "kstring.h"
#include "meth_model.h"
#include <string.h>
#include <vector>


/***********************
 *** Extra functions ***
 ***********************/
#if 0
mem_alnreg_v mem_align1(const mem_opt_t *opt, const bwt_t *bwt, const bntseq_t *bns, const uint8_t *pac, int l_seq, const char *seq_)
{ // the difference from mem_align1_core() is that this routine: 1) calls mem_mark_primary_se(); 2) does not modify the input sequence
	extern mem_alnreg_v mem_align1_core(const mem_opt_t *opt, const bwt_t *bwt, const bntseq_t *bns, const uint8_t *pac, int l_seq, char *seq, void *buf);
	extern void mem_mark_primary_se(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id);
	mem_alnreg_v ar;
	char *seq;
	seq = (char*) malloc(l_seq);
	memcpy(seq, seq_, l_seq); // makes a copy of seq_
	ar = mem_align1_core(opt, bwt, bns, pac, l_seq, seq, 0);
	mem_mark_primary_se(opt, ar.n, ar.a, lrand48());
	free(seq);
	return ar;
}
#endif

static inline int get_pri_idx(double XA_drop_ratio, const mem_alnreg_t *a, int i)
{
	int k = a[i].secondary_all;
	if (k >= 0 && a[i].score >= a[k].score * XA_drop_ratio) return k;
	return -1;
}

/* One computed XA hit of mem_gen_alt's duplicate-hit memo: its key and its global
 * alignment, the n_cigar ops at t_memo_ops[off] and NM. */
typedef struct { mem_core_key_t key; int n_cigar, NM; size_t off; } xa_memo_t;

/* The memo stops taking entries at this size, which bounds the linear scan per hit
 * when -h raises the hit caps; later hits are computed as usual. */
#define XA_MEMO_MAX 256

thread_local long mem_gen_alt_n_reused = 0;

#ifdef BWA_XA6_STATS
/* Diagnostic-only builds: [SE/no-pair][retained/discarded]. Never timed. */
struct xa6_stats_t {
    unsigned long long entries[2][2] = {}, bytes[2][2] = {}, fresh[2][2] = {}, tags[2][2] = {};
    ~xa6_stats_t() {
        for (int pe = 0; pe < 2; ++pe)
            for (int discard = 0; discard < 2; ++discard)
                fprintf(stderr, "[xa6] pe=%d discard=%d entries=%llu bytes=%llu fresh=%llu tags=%llu\n",
                        pe, discard, entries[pe][discard], bytes[pe][discard],
                        fresh[pe][discard], tags[pe][discard]);
    }
};
static thread_local xa6_stats_t xa6_stats;
#endif

// Okay, returning strings is bad, but this has happened a lot elsewhere. If I have time, I need serious code cleanup.
// When out_hn is non-NULL, it is set to a newly-allocated int[a->n] of per-primary
// hit counts (cnt[r]) so callers can emit the HN:i tag; caller owns the buffer.
char **mem_gen_alt(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, const mem_alnreg_v *a, int l_query, const char *query, int **out_hn, const char *meth_orig_query, int want0, int want1, bool emitted_only) // ONLY work after mem_mark_primary_se()
{
	/* XA hits never use a hit's sub (mem_reg2aln's max(sub, csub)): a pending csub read here
	 * needs no score2 (mem_csub). XB (-u) does, for some hits: each entry prints the hit's MAPQ,
	 * which for a hit with secondary < 0 (a non-ALT hit listed under an ALT record) reads csub;
	 * a secondary's MAPQ is 0 and reads none. So under -u a pending csub read for a hit with
	 * secondary < 0 is read like any other: computed on the spot (inline reads), or, with
	 * BWA3_RESCUE_LAZY_INLINE=0, noted and the pair redone with its score2. A secondary hit's
	 * read is quiet (hit_quiet below). */
	const mem_csub_quiet_scope csub_quiet(!(opt->flag & MEM_F_XB));
	int i, k, r, *cnt, tot;
	kstring_t *aln = 0;
	char **XA = 0, *has_alt;
	/* mem_gen_alt runs once per read (twice per pair) and, for the common
	 * unique-mapper case, exits early at `tot == 0` after only allocating these
	 * scratch arrays. Keep the small ones off the heap: has_alt is a per-read
	 * transient sized to a->n (typically a handful of alnregs), so a stack
	 * buffer with a heap fallback for the rare large-a->n read avoids a
	 * calloc/free round-trip on every call. */
	enum { HAS_ALT_STACK_N = 256 };
	char has_alt_stack[HAS_ALT_STACK_N];
#ifdef BWA_XA6_UNRESTRICTED
    emitted_only = false;
#endif
#ifdef BWA_XA6_STATS
    const int stats_pe = !!(opt->flag & MEM_F_PE);
    const bool stats_on = want0 < 0;
#endif

	cnt = (int *) calloc(a->n, sizeof(int));
    xassert(cnt != NULL || a->n == 0, "out of memory: cnt");  /* calloc(0) may return NULL; cnt unused when a->n==0 */
	has_alt = a->n <= HAS_ALT_STACK_N ? has_alt_stack : (char *) malloc(a->n);
    xassert(has_alt != NULL, "out of memory: has_alt");
	memset(has_alt, 0, a->n);
	for (i = 0, tot = 0; i < a->n; ++i) {
		r = get_pri_idx(opt->XA_drop_ratio, a->a, i);
		if (r >= 0) {
			++cnt[r], ++tot;
			if (a->a[i].is_alt) has_alt[r] = 1;
		}
	}
	// Publish per-primary hit counts for HN:i emission before the XA_hits cap
	// can truncate the XA string; HN should reflect what *would* have been in
	// XA, not what was actually emitted. cnt already holds exactly these counts
	// and is not needed after this function, so hand it to the caller directly
	// rather than allocating and copying a second array (caller owns/frees it).
	if (out_hn) *out_hn = cnt;
	if (tot == 0) goto end_gen_alt;
	aln = (kstring_t*) calloc(a->n, sizeof(kstring_t));
    xassert(aln != NULL, "out of memory: aln");
	static thread_local std::vector<xa_memo_t> t_memo;
	static thread_local std::vector<uint32_t> t_memo_ops;
	t_memo.clear(); t_memo_ops.clear();
	for (i = 0; i < a->n; ++i) {
		mem_aln_t t;
		if ((r = get_pri_idx(opt->XA_drop_ratio, a->a, i)) < 0) continue;
		if (want0 >= 0 && r != want0 && r != want1) continue; // XA[r] is never read: leave it NULL
		if (emitted_only && !mem_reg2sam_emits_region(opt, a, r)) continue;
		if (cnt[r] > opt->max_XA_hits_alt || (!has_alt[r] && cnt[r] > opt->max_XA_hits)) continue;
		/* Pass meth_orig_query so each XA sub-entry regenerates under the SAME
		 * NM/MD policy as the primary record. Omitting it silently falls back to
		 * the literal predicate, so one record would report matrix-derived NM:i:
		 * on the primary and conversion-counting NM inside its own XA:Z.
		 * The XA entry takes only the CIGAR and NM, so build no MD (want_md 0). */
		{
			/* Duplicate hits (an ALT contig or a segmental duplication repeating the
			 * same bases) are common: reuse the global alignment of an earlier hit
			 * with an equal key instead of recomputing it. */
			const mem_alnreg_t *p = &a->a[i];
			/* Under -u, a secondary's entry prints MAPQ 0 and no sub: its csub read is quiet. */
			const mem_csub_quiet_scope hit_quiet((opt->flag & MEM_F_XB) && p->secondary >= 0);
			mem_core_key_t key;
			/* Under --meth-context cpg a hit with a hypothesis regenerates on a
			 * CpG-labelled window, and its labels read the reference base on either
			 * side of the window (and the contig and N-run bounds), which the key
			 * does not hold: such a hit is never keyed. */
			const int cpg_regen = meth_cpg_on(opt) && meth_orig_query != NULL && p->meth_hypothesis >= 0;
			const int keyed = !cpg_regen && mem_core_key(bns, p, &key);
			const xa_memo_t *hit = 0;
			if (keyed)
				for (size_t m = 0; m < t_memo.size(); ++m)
					if (mem_core_key_equal(bns, pac, &t_memo[m].key, &key)) { hit = &t_memo[m]; break; }
#ifdef BWA_XA6_STATS
            if (stats_on && !hit)
                ++xa6_stats.fresh[stats_pe][!mem_reg2sam_emits_region(opt, a, r)];
#endif
			if (hit) {
				const mem_cigar_core_t core = { t_memo_ops.data() + hit->off, hit->n_cigar, hit->NM };
				t = mem_reg2aln(opt, bns, pac, l_query, query, p, meth_orig_query, /*want_md=*/0, &core);
				++mem_gen_alt_n_reused;
			} else if (keyed && t_memo.size() < XA_MEMO_MAX) {
				xa_memo_t e = { key, 0, 0, t_memo_ops.size() };
				t = mem_reg2aln(opt, bns, pac, l_query, query, p, meth_orig_query, /*want_md=*/0, 0, &t_memo_ops, &e.NM);
				e.n_cigar = (int)(t_memo_ops.size() - e.off);
				t_memo.push_back(e);
			} else t = mem_reg2aln(opt, bns, pac, l_query, query, p, meth_orig_query, /*want_md=*/0);
		}
		{
			/* Append the entry straight to aln[r]: reserve its worst case once (the
			 * name; ",", strand, a signed 20-digit POS and ","; then per op 10 digits and a
			 * letter; ",", an 11-char NM; under -u two more ",<11 chars>"; ";" and
			 * the NUL), then write without bound checks. */
			kstring_t *xs = &aln[r];
			const size_t entry0 = xs->l;
			const size_t name_len = bns_name_len(bns, t.rid);
			ks_resize(xs, xs->l + name_len + 24 + (size_t)t.n_cigar * 11 + 12 + 24 + 2);
			kputsn_u(bns->anns[t.rid].name, (int)name_len, xs);
			kputc_u(',', xs); kputc_u("+-"[t.is_rev], xs); kputl_u(t.pos + 1, xs);
			kputc_u(',', xs);
			for (k = 0; k < t.n_cigar; ++k) {
				kputw_u(t.cigar[k]>>4, xs);
				kputc_u("MIDSHN"[t.cigar[k]&0xf], xs);
			}
			kputc_u(',', xs); kputw_u(t.NM, xs);
			if (opt->flag & MEM_F_XB) {
				kputc_u(',', xs); kputw_u(t.score, xs);
				kputc_u(',', xs); kputw_u(t.mapq, xs);
			}
			kputc_u(';', xs);
			xs->s[xs->l] = 0;
			free(t.cigar);
#ifdef BWA_XA6_STATS
			if (stats_on) {
				const int discard = !mem_reg2sam_emits_region(opt, a, r);
				++xa6_stats.entries[stats_pe][discard];
				xa6_stats.bytes[stats_pe][discard] += xs->l - entry0;
				if (entry0 == 0) ++xa6_stats.tags[stats_pe][discard];
			}
#else
			(void)entry0;
#endif
		}
	}
	XA = (char**) calloc(a->n, sizeof(char*));
    xassert(XA != NULL, "out of memory: XA");
	for (k = 0; k < a->n; ++k)
		XA[k] = aln[k].s;

end_gen_alt:
	if (has_alt != has_alt_stack) free(has_alt);
	if (!out_hn) free(cnt); // else cnt was handed to *out_hn; caller frees it
	free(aln);
	return XA;
}
