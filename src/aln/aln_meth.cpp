/* SPDX-License-Identifier: MIT */
/* New code for bwa-mem3 (not from upstream bwa): `aln --meth`. See aln_meth.h and README.md. */
#include "aln_meth.h"
#include "aln_meth_realign.h"
#include "aln_meth_search.h"
#include "aln_known_snvs.h"

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <string>
#include <map>
#include <memory>
#include <mutex>

#include "../bwa.h"
#include "../compat_target.h"
#include "../ksw.h"
#include "../kthread.h"
#include "../meth_bam.h"
#include "../meth_model.h"
#include "../meth_opts.h"
#include "../meth_ref.h"
#include "../meth_xm.h"
#include "../utils.h"
#include "aln_alloc.h"
#include "bwape.h"
#include "bwase.h"
#include "bwaseqio.h"
#include "bwtgap.h"

namespace bwa_aln {

/* ---------------------------------------------------------------------------------------------
 * Options, references, header, conversion
 * ------------------------------------------------------------------------------------------- */

void aln_meth_opt_finish(aln_meth_opt_t *mo)
{
	int8_t base[25];
	bwa_fill_scmat(1, 3, base); // aln's scale: stock's refinement and mate rescue use bwa_fill_scmat(1, 3)
	meth_fill_mats(base, 1, &mo->m, mo->mat_ot, mo->mat_ob, mo->mat7_ot, mo->mat7_ob);
	aln_meth_fast_init(*mo, &mo->fast);
}

// Pairing is structural: r<name>,f<name> in original order, with identical lengths and
// contiguous offsets. Metadata cannot detect two different sequences with the same layout.
static int meth_ref_check(aln_meth_ref_t *r, const char *orig_desc, const bntseq_t *conv_bns, const char *hint)
{
	r->conv_bns = conv_bns;
	bool matches = conv_bns && (int64_t)conv_bns->n_seqs == 2LL * r->bns->n_seqs
		&& conv_bns->l_pac == 2 * r->bns->l_pac;
	for (int i = 0; matches && i < r->bns->n_seqs; ++i) {
		const bntann1_t &orig = r->bns->anns[i];
		for (int h = 0; h < 2; ++h) {
			const bntann1_t &conv = conv_bns->anns[2 * i + h];
			const std::string name = std::string(h ? "f" : "r") + orig.name;
			if (name != conv.name || conv.len != orig.len || conv.offset != 2 * orig.offset + h * (int64_t)orig.len)
				matches = false;
		}
	}
	if (!matches) {
		fprintf(stderr, "ERROR: --meth converted index does not match the original reference '%s' "
				"(contig names, lengths or offsets)%s\n", orig_desc, hint);
		aln_meth_ref_free(r);
		return -1;
	}
	return 0;
}

int aln_meth_ref_load(aln_meth_ref_t *r, const char *orig_prefix, const bntseq_t *conv_bns, int n_threads)
{
	r->conv_bns = conv_bns;
	if (meth_orig_ref_load(orig_prefix, &r->bns, &r->pac, n_threads < 1 ? 1 : n_threads) != 0) return -1;
	if (meth_ref_check(r, orig_prefix, conv_bns, "; rebuild with `bwa-mem3 index --meth`") != 0) return -1;
	aln_meth_ref_index_holes(r);
	return 0;
}

int aln_meth_ref_adopt(aln_meth_ref_t *r, bntseq_t *orig_bns, uint8_t *orig_pac, const bntseq_t *conv_bns)
{
	r->bns = orig_bns;
	r->pac = orig_pac;
	if (meth_ref_check(r, "(in-memory windows)", conv_bns, " (internal error: the in-memory window references are inconsistent)") != 0)
		return -1;
	aln_meth_ref_index_holes(r);
	return 0;
}

void aln_meth_ref_index_holes(aln_meth_ref_t *r)
{
	r->hole_bins.clear();
	if (!r->bns || r->bns->n_holes <= 0) return; // no run to find: aln_meth_amb_bits searches none
	const uint64_t n_bins = ((uint64_t)r->bns->l_pac >> ALN_METH_HOLE_SHIFT) + 1;
	r->hole_bins.assign((n_bins + 63) / 64, 0);
	for (int i = 0; i < r->bns->n_holes; ++i) {
		const bntamb1_t &a = r->bns->ambs[i];
		if (a.len <= 0) continue; // no bases
		// A run before the reference start is malformed: leave the bins unbuilt so that every window
		// searches the runs, as it does without them, rather than miss that run's bases.
		if (a.offset < 0) { r->hole_bins.clear(); return; }
		const uint64_t first = (uint64_t)a.offset >> ALN_METH_HOLE_SHIFT;
		const uint64_t last = std::min<uint64_t>(((uint64_t)a.offset + (uint64_t)a.len - 1) >> ALN_METH_HOLE_SHIFT, n_bins - 1);
		for (uint64_t b = first; b <= last; ++b) r->hole_bins[b >> 6] |= 1ULL << (b & 63);
	}
}

void aln_meth_ref_free(aln_meth_ref_t *r)
{
	meth_orig_ref_free(&r->bns, &r->pac);
	std::vector<uint64_t>().swap(r->hole_bins);
}

int aln_meth_header_check(const char *rg_line)
{
	// The original reference supplies the authoritative sequence dictionary.
	for (const char *line = rg_line; line && *line;) {
		if (strncmp(line, "@SQ", 3) == 0 && (line[3] == '\t' || line[3] == '\n' || line[3] == '\0')) {
			fprintf(stderr, "ERROR: --meth does not accept @SQ records in -r; the original index supplies them\n");
			return -1;
		}
		const char *next = strchr(line, '\n');
		line = next ? next + 1 : nullptr;
	}
	return 0;
}

int aln_meth_header(kstring_t *out, const aln_meth_ref_t *ref, const char *rg_line, const char *pg_line,
					const char *orig_hdr_lines)
{
	if (aln_meth_header_check(rg_line) != 0) return -1;
	return meth_hdr_text(out, ref->bns, BWAMEM3_DEFAULT_HD_LINE, rg_line, orig_hdr_lines, pg_line,
						 NULL, "bwa-mem3 aln --meth");
}

void aln_meth_convert(int read_no, const ubyte_t *in, int len, ubyte_t *out)
{
	const ubyte_t from = read_no ? 1 : 2, to = read_no ? 3 : 0; // read 1: C->T, read 2: G->A
	for (int k = 0; k < len; ++k) out[k] = in[k] == from ? to : in[k];
}

/* Original-reference model helpers for tags on the retained alignment. */
// A read's mismatch budget: stock's -n, a fraction (fnr) or a count.
static inline int read_max_diff(const gap_opt_t *opt, int len)
{
    return opt->fnr > 0.0 ? bwa_cal_maxdiff(len, BWA_AVG_ERR, opt->fnr) : opt->max_diff;
}
// --meth-mapq conversion-blind: a locus's cost with its mirror-cell mismatches free.
static inline int64_t mirror_free_cost(int64_t cost, int s_mm, int n_mirror)
{
    return cost - (int64_t)s_mm * n_mirror;
}
static inline const int8_t *meth_mat(const aln_meth_opt_t *mo, int hyp, int *m)
{
    *m = mo->m.meth_context == METH_CTX_CPG ? METH_M : 5;
    return *m == 5 ? (hyp ? mo->mat_ot : mo->mat_ob) : (hyp ? mo->mat7_ot : mo->mat7_ob);
}
static void fetch_window(const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, int64_t rb, int64_t len,
                         int rid, std::vector<uint8_t> &win, int64_t site = -1)
{
    aln_meth_fetch_window(*ref, *mo, rb, (int)len, rid, win, site);
}
static inline uint64_t splitmix64(uint64_t *x)
{
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
uint64_t aln_meth_draw_seed(const aln_meth_ref_t *ref, int read_no, int64_t ord)
{
    uint64_t r = (uint64_t)ref->bns->seed * 0x9e3779b97f4a7c15ULL ^ ((uint64_t)ord << 1 | (uint64_t)read_no);
    splitmix64(&r);
    return r;
}
// e's gaps (see ALN_METH_GAP) into gap[0, e.n_gapo)
static void entry_gaps(const aln_meth_slot_t *x, const gap_entry_t &e, uint32_t *gap)
{
    if (e.n_gapo == 1) gap[0] = (uint32_t)e.last_diff_pos;
    else if (e.n_gapo > 1)
        for (int g = 0; g < (int)e.n_gapo; ++g) gap[g] = x->garena[(size_t)e.last_diff_pos * ALN_METH_MAX_GAPS + g];
}
__attribute__((noinline, cold)) int aln_meth_gap_arena(aln_meth_slot_t *x, const gap_entry_t &p, bool ext, uint32_t w)
{
    uint32_t gap[ALN_METH_MAX_GAPS] = {0, 0, 0, 0};
    entry_gaps(x, p, gap);
    int n = p.n_gapo;
    if (ext) gap[n - 1] += 1u << 16;
    else if (n < ALN_METH_MAX_GAPS) gap[n++] = w;
    else n = ALN_METH_MAX_GAPS + 1;
    if (n > ALN_METH_MAX_GAPS || x->garena.size() / ALN_METH_MAX_GAPS >= (size_t)INT_MAX) {
        fprintf(stderr, "ERROR: --meth search path has more gaps than it can record\n"); exit(1);
    }
    const int idx = (int)(x->garena.size() / ALN_METH_MAX_GAPS);
    x->garena.insert(x->garena.end(), gap, gap + ALN_METH_MAX_GAPS);
    return idx;
}
/* Stock aln's cuts, driven by the verified best B (the lowest cost of a stored row; every row's
 * cost is at least its path's converted score, see score_path). next is the score of the entry
 * the search pops next: every entry below it has been expanded and every hit it made resolved.
 * - Score cut: no row of a path above B + M can be retained, and a path's rows cost at least its
 *   score, so the search stops past B + M (job->score_cut), at any time.
 * - Difference ceiling: once B < next, every row that can cost B has been resolved, so the stored
 *   rows at B are final and stock's top-2 ceiling (their fewest differences + 1, at most -n)
 *   applies. It is taken from the stored rows, as slot_finish takes it: a row a same-locus
 *   replacement discarded does not lower it. While B == next, a later row at B could still
 *   replace the stored row with the fewest differences and raise the finish's ceiling, so the
 *   ceiling waits. A row's converted differences are at most its strict ones, so the ceiling
 *   never cuts a path to a retained row.
 * - -R: with the best stratum complete, more than -R loci at B within the ceiling (under the
 *   TAPS/5base tie-break, the fewest-conversion ones of them) end the search, as stock's top2b
 *   stop does.
 * --meth-mapq conversion-blind only observes the search (blind_note_need, blind_note_top2, and
 * blind_note_cert for a read that ends on a saturation certificate): the cuts, and every limit,
 * are those of --meth-mapq scoring, so the genomic result is the same.
 * "Final" holds only if every row from outside this search's own paths is in before its first
 * step: under --known-snvs, the ALT-window candidates (aln_meth_score_extras, whose search is a
 * generator with cuts of its own, aln_meth_boundary_gen). The finish audits it (meth_audit). */
static bool conv_tiebreak(const aln_meth_opt_t *mo);
static bool mirror_free_better(const aln_meth_occ_t &a, const aln_meth_occ_t &b, int s_mm, bool gape);
// --meth-mapq conversion-blind: the read's loci so far for the mirror-free strata, each with its
// rows (its occ row and its mirror table rows, rows[first, first + n)), its occ row (null for a
// locus only the mirror table holds) and its lowest mirror-free row (mirror_free_better). occ loci
// first, in occ order, then the table's other loci in table order.
struct blind_locus_t { const aln_meth_occ_t *occ, *best; uint32_t first, n; };
static void blind_loci(const std::vector<aln_meth_occ_t> &occ, const std::vector<aln_meth_occ_t> &mirror_rows,
                       int s_mm, bool gape, std::vector<blind_locus_t> &loci, std::vector<const aln_meth_occ_t *> &rows)
{
    loci.clear(); rows.clear();
    if (mirror_rows.empty()) { // the common case: each occ row is its locus's only row
        for (const auto &o : occ) {
            loci.push_back(blind_locus_t{&o, &o, (uint32_t)rows.size(), 1});
            rows.push_back(&o);
        }
        return;
    }
    static thread_local aln_flat_index_t<aln_meth_locus_key_t> ix;
    static thread_local std::vector<std::pair<uint32_t, const aln_meth_occ_t *>> tmp;
    ix.clear(); tmp.clear();
    for (const auto &o : occ) {
        ix.insert(aln_meth_locus_key_t{o.rid, o.hyp, o.strand, o.alignment.rb}, loci.size());
        tmp.emplace_back((uint32_t)loci.size(), &o);
        loci.push_back(blind_locus_t{&o, &o, 0, 0});
    }
    for (const auto &o : mirror_rows) {
        const auto ins = ix.insert(aln_meth_locus_key_t{o.rid, o.hyp, o.strand, o.alignment.rb}, loci.size());
        if (ins.second) loci.push_back(blind_locus_t{nullptr, &o, 0, 0});
        const uint32_t k = (uint32_t)ix.val[ins.first];
        tmp.emplace_back(k, &o);
        if (mirror_free_better(o, *loci[k].best, s_mm, gape)) loci[k].best = &o;
    }
    for (const auto &e : tmp) ++loci[e.first].n;
    uint32_t at = 0;
    for (auto &l : loci) { l.first = at; at += l.n; l.n = 0; }
    rows.resize(tmp.size());
    for (const auto &e : tmp) rows[loci[e.first].first + loci[e.first].n++] = e.second;
}
/* --meth-mapq conversion-blind: whether the mirror-free strata (meth_blind_strata, stock's selection
 * on mirror-free costs) can miss a row because of the cuts, decided where they first apply: the
 * search's next entry has score next, the best stratum is complete, the search has just lowered
 * its difference ceiling to c, and stopping says whether -R ends it here. It reads the search's
 * state and writes only blind_need and need_next, so the search is that of --meth-mapq scoring.
 * A row's converted score is at most its mirror-free cost, which is at most its cost, and the same
 * for its differences. Every row below next is resolved, under the read's own -n (the ceiling was
 * not lowered before), so the mirror-free best B_mf (at most B), the fewest mirror-free
 * differences D_mf among the loci at B_mf (each at its lowest mirror-free row, which the mirror
 * table holds) and the count of those loci are final. A row the strata still need costs at most
 * B_mf + M mirror-free, within the score cut (B + M), with at most min(-n, D_mf + 1) differences:
 * - next past B_mf + M: no such row is left, the strata are complete;
 * - -R stops the search here: a mirror-free run stops too when more than -R loci at B_mf are
 *   within its ceiling (its strata past that are partial, as stock's are), else they are unknown;
 * - otherwise the ceiling keeps every such row when min(-n, D_mf + 1) <= c, else it may not.
 * A mirror-free run's own -R stop, which can come where this search goes on, is blind_note_top2's. */
// The mirror-free strata so far: their best B_mf (INT64_MAX: none), the fewest mirror-free
// differences D_mf among the loci at B_mf (each at its lowest mirror-free row) and the count of
// loci at B_mf within the mirror-free top-2 ceiling (min(-n, D_mf + 1)), which a mirror-free run's
// -R stop counts.
struct blind_top_t { int64_t best = INT64_MAX, fewest = INT64_MAX; long n = 0; };
static __attribute__((noinline)) blind_top_t blind_top(const aln_meth_slot_t *x)
{
    const gap_opt_t &opt = x->job->opt;
    const bool gape = opt.mode & BWA_MODE_GAPE;
    auto mf_diffs = [&](const aln_meth_occ_t &o) { return (int64_t)o.n_mm - o.n_mirror + o.n_gapo + (gape ? o.n_gape : 0); };
    static thread_local std::vector<blind_locus_t> bl;
    static thread_local std::vector<const aln_meth_occ_t *> rows;
    static thread_local std::vector<std::pair<int64_t, int64_t>> loci; // (mirror-free cost, differences)
    blind_loci(x->res->occ, x->res->mirror_rows, opt.s_mm, gape, bl, rows);
    loci.clear();
    blind_top_t t;
    for (const auto &l : bl) {
        loci.emplace_back(mirror_free_cost(l.best->cost, opt.s_mm, l.best->n_mirror), mf_diffs(*l.best));
        t.best = std::min(t.best, loci.back().first);
    }
    if (t.best == INT64_MAX) return t;
    for (const auto &l : loci) if (l.first == t.best) t.fewest = std::min(t.fewest, l.second);
    const int64_t ceiling = std::min<int64_t>(x->max_diff, t.fewest + 1);
    for (const auto &l : loci) t.n += l.first == t.best && l.second <= ceiling;
    return t;
}
static void blind_note_need(aln_meth_slot_t *x, const blind_top_t &t, int next, int64_t c, bool stopping)
{
    const gap_opt_t &opt = x->job->opt;
    x->need_next = next;
    // a mirror-free run stopped on -R at this boundary or an earlier one (blind_note_top2): its
    // strata are the rows resolved there, which the cuts had not pruned
    if (x->mf_stop) return;
    if (t.best == INT64_MAX || (int64_t)next > t.best + opt.s_mm) return;
    if (stopping) x->blind_need |= t.n <= opt.max_top2;
    else x->blind_need |= std::min<int64_t>(x->max_diff, t.fewest + 1) > c;
}
/* --meth-mapq conversion-blind: a mirror-free run's -R stop. Its best B_mf is at most this search's
 * B, so its best stratum is complete (B_mf below the next entry's score, next) at this search's
 * boundary or before it; up to there the two runs are the same search (the same entries and
 * flushes, with no cut but a score cut past B_mf + M that no entry below next reaches), so at that
 * first boundary the mirror-free run has resolved exactly the rows this one has, and B_mf, D_mf and
 * the count of loci at B_mf within its ceiling are final. If that count is over -R the mirror-free
 * run stops there. When this search stops there too (stopping) both keep the same rows; when next
 * is past B_mf + M every row this search resolves later costs more than B_mf + M mirror-free, so
 * the strata leave it out (a locus's lowest mirror-free row, and its lowest one within the
 * ceiling, is one resolved before). Otherwise this search goes on and can resolve rows the
 * mirror-free run never reaches, which could enter the strata (at most B_mf + M mirror-free,
 * within min(-n, D_mf + 1) differences) or give a locus a row within the ceiling: the rows
 * resolved so far (occ and the mirror table) are the mirror-free run's, so they are kept as they
 * are (mf_stop, mf_occ, mf_mirror) and meth_blind_strata takes the strata from them, and the
 * mirror table stops there. The search, which reads none of this, goes on as before. Decided
 * once, at the mirror-free run's first boundary; x->mf_best is B_mf so far. */
static __attribute__((noinline, cold)) void blind_mf_stop(aln_meth_slot_t *x)
{
    x->mf_stop = 1;
    x->mf_occ = x->res->occ;
    x->mf_mirror.swap(x->res->mirror_rows); // the mirror table stops here (store_row)
}
static void blind_note_top2(aln_meth_slot_t *x, const blind_top_t &t, int next, bool stopping)
{
    x->top2_next = next;
    if (t.best == INT64_MAX || t.n <= x->job->opt.max_top2) return;
    if (stopping || (int64_t)next > t.best + x->job->opt.s_mm) return;
    blind_mf_stop(x);
}
// Both observers where the search's own cuts first apply, on one blind_top.
static void blind_note(aln_meth_slot_t *x, int next, int64_t c, bool stopping)
{
    if (x->mf_stop) { x->need_next = next; return; } // blind_note_need's first test
    const blind_top_t t = blind_top(x);
    if (x->top2_next < 0) blind_note_top2(x, t, next, stopping);
    if (x->need_next < 0) blind_note_need(x, t, next, c, stopping);
}
/* --meth-mapq conversion-blind: a saturation certificate of kind k ends the read's row work at
 * converted score s (aln_meth_certify), as it does under --meth-mapq scoring, so rows the
 * mirror-free strata need can be left unresolved. Every row below s is resolved, and a row not
 * yet resolved costs at least s mirror-free. A certificate needs the best stratum complete
 * (B < s), so the mirror-free one is too (B_mf <= B), and B_mf and the loci at it are final, as
 * at blind_note_need's boundary. The strata are known when s is past B_mf + M (no row they need
 * is left), or when a repeat certificate (this search's -R stop) comes with more than -R loci at
 * B_mf within the mirror-free ceiling: a mirror-free run is a repeat there or earlier in the same
 * search, and its strata past that are partial, as stock's are past a -R stop. Otherwise they are
 * unknown (blind_need) and the cap is 0. A mirror-free -R stop taken before (mf_stop) keeps its
 * rows. Like the other observers it writes only blind_need, so the search is that of
 * --meth-mapq scoring. */
static __attribute__((noinline)) void blind_note_cert(aln_meth_slot_t *x, int s, int k)
{
    if (x->mf_stop) return;
    const gap_opt_t &opt = x->job->opt;
    const blind_top_t t = blind_top(x);
    if (t.best == INT64_MAX || (int64_t)s > t.best + opt.s_mm) return;
    if (k == ALN_METH_CERT_REPEAT && t.n > opt.max_top2) return;
    x->blind_need = 1;
}
/* Stock's top-2 ceiling from the stored rows: the fewest differences of a verified row at the best
 * cost B, plus one (INT_MAX with none, or with one at INT_MAX - 1 or more). Final once the best
 * stratum is complete (B < next); a drawn primary (aln_meth_occ_t::drawn) is not verified and does
 * not set it. slot_finish takes the same ceiling. */
static int64_t best_ceiling(const aln_meth_slot_t *x)
{
    const auto &counts = x->cert_counts;
    if (counts.ready && counts.best == x->best && counts.n_occ == x->res->occ.size()) return counts.ceiling;
    const bool gape = x->grp->opt->mode & BWA_MODE_GAPE;
    int64_t fewest_d = INT64_MAX;
    for (const auto &o : x->res->occ)
        if (o.cost == x->best && !o.drawn) fewest_d = std::min(fewest_d, (int64_t)o.n_mm + o.n_gapo + (gape ? o.n_gape : 0));
    return fewest_d >= INT_MAX - 1 ? INT_MAX : fewest_d + 1;
}
// Build once at closure. Later store_row calls maintain the worse-locus count without rescanning.
static const aln_meth_cert_counts_t &cert_counts(aln_meth_slot_t *x)
{
    auto &c = x->cert_counts;
    if (c.ready && c.best == x->best && c.n_occ == x->res->occ.size()) return c;
    c = aln_meth_cert_counts_t();
    c.best = x->best;
    c.ceiling = best_ceiling(x);
    c.cut = c.best + (int64_t)x->job->opt.s_mm;
    c.gape = x->job->opt.mode & BWA_MODE_GAPE;
    const bool conv = conv_tiebreak(x->grp->mo);
    auto kept = [&](const aln_meth_occ_t &o) {
        return !o.drawn && (int64_t)o.n_mm + o.n_gapo + (c.gape ? o.n_gape : 0) <= c.ceiling;
    };
    for (const auto &o : x->res->occ)
        if (o.cost == c.best && kept(o)) { ++c.nb; c.fewest = std::min(c.fewest, o.n_conv); }
    for (const auto &o : x->res->occ) {
        if (!kept(o)) continue;
        if (o.cost == c.best && (!conv || o.n_conv == c.fewest)) { ++c.c1; c.only_mm = o.n_mm; }
        else if (o.cost >= c.best && o.cost <= c.cut) ++c.worse;
    }
    c.n_occ = x->res->occ.size();
    c.ready = true;
    return c;
}
// A window dropped as unrepresentable within best + M (unrep_cost, its cost bound) leaves X0/X1
// unknown: the finish marks the read incomplete (ALN_METH_BIND_UNREP), so no certificate can end
// it. Once the best stratum is complete the best is final, so this is the finish's own test.
static bool unrep_competes(const aln_meth_slot_t *x)
{
    if (!x->res->n_unrepresentable) return false;
    return (x->grp->opt->mode & BWA_MODE_NONSTOP) || x->unrep_cost <= x->best + (int64_t)x->grp->opt->s_mm;
}
/* The saturation certificates, for a read whose rows of converted score below s are all verified
 * (and some of score s). Each needs the best stratum complete, B < s: every row that can cost B is
 * verified, so the best set and its top-2 ceiling (best_ceiling) are final, as aln_meth_boundary
 * requires for the ceiling and -R. Inside the best stratum a row not yet verified could cost B with
 * fewer differences and lower the ceiling, dropping rows a count had taken. The stopping rules:
 * - repeat: more than -R loci at B (under the TAPS/5base tie-break, with the fewest conversions):
 *   X0 is final and X1 is omitted, as at stock's top2b stop. MAPQ is 0 with multiple best loci;
 *   one best locus can certify at -R 0 with positive stock MAPQ.
 * - crowded: one best locus whose mismatches are not the read's full -n (stock's MAPQ 25 case), and
 *   ALN_METH_CROWDED retained worse loci: MAPQ 0 (X1 is a lower bound; XA, which could list only
 *   the verified loci, is omitted).
 * - saturated: ALN_METH_SAT_ROWS best-cost loci under the conversion tie-break, excluding stock's
 *   MAPQ-25 case: exact X0 and stock MAPQ 0, but the potentially unfinished X1 and XA are omitted.
 *   Ordinary repeat/crowded predicates take priority. All fewest-conversion winners are verified,
 *   so the ordinary reservoir draw suffices; this is not a -R stop or an incomplete read.
 * Every count is of the rows the finish keeps: those within the ceiling. Returns the certificate,
 * or 0. A read whose best stratum is still open goes on verifying until a certificate or its lookup
 * budget (aln_meth_cert_cap) ends it. */
static int cert_kind(aln_meth_slot_t *x, int s)
{
    if (x->best == INT64_MAX) return 0;
    const int64_t B = x->best;
    const gap_opt_t &opt = x->job->opt;
    const bool conv = conv_tiebreak(x->grp->mo);
    if (B >= s) return 0; // no certificate can fire inside the best stratum
    if (unrep_competes(x)) return 0;
    const auto &c = cert_counts(x);
    if (c.c1 > opt.max_top2) return ALN_METH_CERT_REPEAT;
    if (c.c1 == 1 && c.only_mm != x->max_diff && c.worse >= ALN_METH_CROWDED) return ALN_METH_CERT_CROWDED;
    // Several conversion winners, or at least 178 displaced ties, give stock MAPQ 0.
    // The cost guard excludes the full -n mismatch case, whose stock MAPQ would be 25.
    if (conv && c.nb >= ALN_METH_SAT_ROWS && opt.s_mm > 0 && B < (int64_t)x->max_diff * opt.s_mm)
        return ALN_METH_CERT_SATURATED;
    return 0;
}
// Checks the certificates at converted score s. Returns 1 when one ends the read (x->stop
// ALN_METH_STOP_CERT) or the read had already stopped.
static int aln_meth_certify(aln_meth_slot_t *x, int s)
{
    // A read already stopped, or already flagged incomplete (a CIGAR storage failure, or -m, whose
    // pending rows are still flushed for its best-known placement), keeps that state: it is never
    // certified.
    if (x->stop || x->res->flags) return x->stop != 0;
    const int k = cert_kind(x, s);
    if (!k) return 0;
    x->res->cert = k;
    if (x->blind) blind_note_cert(x, s, k); // observes only
    x->stop = ALN_METH_STOP_CERT;
    return 1;
}
/* aln_meth_boundary for the --known-snvs ALT-window search (x->gen), a candidate generator for the
 * main search. Its best B is not the read's: the main search can hold a cheaper row away from any
 * site, and the read's retained rows reach B_f + M for that lower final best B_f. So it takes only
 * the cuts that stay valid for every final best at or below B:
 * - the score cut B + M, as the main search does;
 * - when gap extensions count as differences (no -e), the ceiling implied by that cut,
 *   K(B) = (B + M) / mu, where mu = min(M, O, E) is the least a difference costs: a path with more
 *   converted differences already costs more than B + M. It prunes nothing the score cut keeps,
 *   unlike stock's top-2 ceiling (B's differences + 1), which a lower final best with more
 *   differences loosens;
 * - -R only once every row up to B + M is resolved (next > B + M), counting distinct
 *   genomic loci (windows of nearby sites overlap, so one locus is a row in several windows), and
 *   under the TAPS/5base tie-break only loci with no conversions. A lower final best then has every
 *   row within its own B_f + M, and the final best B itself has more than -R loci, as stock's stop.
 * A stop records the horizon (aln_meth_read_t::horizon) the main search checks at its finish.
 * B is min(the seed cap_best, the generator's own best): a seed is an upper bound on the final best,
 * so every argument above holds for it as for a row of the generator's own. */
static __attribute__((noinline)) int aln_meth_boundary_gen(aln_meth_slot_t *x, int next)
{
    gap_job_t *job = x->job;
    const gap_opt_t &opt = job->opt;
    const int64_t B = x->best, M = opt.s_mm;
    job->score_cut = std::min(job->score_cut, gap_score_cut(B, opt.s_mm));
    // Under -e (gap extensions are not differences) the job's max_diff also gates stock's deletion
    // extension (-d: n_gapo + n_gape < max_diff), which K(B) does not bound, so K(B) applies only
    // when gap extensions count as differences.
    if (opt.mode & BWA_MODE_GAPE) {
        const int64_t mu = std::min<int64_t>(std::min<int64_t>(opt.s_mm, opt.s_gapo), opt.s_gape);
        if (mu > 0) {
            const int64_t k = (B + M) / mu;
            if (k < job->max_diff) job->max_diff = (int)k;
        }
    }
    if ((int64_t)next <= B + M) return 0;
    const aln_meth_ref_t *ref = x->grp->ref;
    const bool conv = conv_tiebreak(x->grp->mo);
    struct locus_t {
        int64_t pos; int rid, hs;
        bool operator<(const locus_t &o) const { return pos != o.pos ? pos < o.pos : rid != o.rid ? rid < o.rid : hs < o.hs; }
        bool operator==(const locus_t &o) const { return pos == o.pos && rid == o.rid && hs == o.hs; }
    };
    std::vector<locus_t> loci;
    for (const auto &o : x->res->occ) {
        if (o.cost != B || (conv && o.n_conv)) continue;
        locus_t l{o.alignment.rb, o.rid, o.hyp * 2 + o.strand};
        if (ref->ks_win && o.rid >= 0 && o.rid < ref->bns->n_seqs) { // the window's place on the genome
            const ks_window_t &w = ref->ks_win[o.rid];
            l.rid = w.rid;
            l.pos = w.beg + (o.alignment.rb - ref->bns->anns[o.rid].offset);
        }
        loci.push_back(l);
    }
    std::sort(loci.begin(), loci.end());
    const long n = (long)(std::unique(loci.begin(), loci.end()) - loci.begin());
    if (n <= opt.max_top2) return 0;
    x->res->horizon = std::min<int64_t>(x->res->horizon, next);
    return 1;
}
int aln_meth_boundary(aln_meth_slot_t *x, int next)
{
    // The ALT-window search: with no stored row (only mirror-table rows, which set mf_best) it
    // takes no cut yet. It never tries the no-hit proof (prove is off) or observes the mirror-free
    // strata at its boundaries: the main search computes them.
    if (x->gen) return x->best == INT64_MAX ? 0 : aln_meth_boundary_gen(x, next);
    gap_job_t *job = x->job;
    const gap_opt_t &opt = job->opt;
    // The no-hit proof, once, at the first boundary past the exact stratum. aln_meth_needs_flush
    // calls this for a read with no row only while prove is set; the proof needs no interval
    // (aln_meth_prove_nohit), so it only ever ends such a read. A proven read stops with
    // ALN_METH_STOP_PROVEN: its flush resolves nothing, and aln_meth_resume ends the search.
    if (x->prove) {
        if (next > 0) {
            x->prove = 0;
            if (aln_meth_prove_nohit(x, job)) { x->stop = ALN_METH_STOP_PROVEN; return 1; }
        }
        // fast exit: with no row the code below also returns 0 and changes nothing
        if (x->best == INT64_MAX && x->mf_best == INT64_MAX) return 0;
    }
    // conversion-blind: a mirror-free run's best stratum can be complete before this search's (and
    // with no row this search stores)
    if (x->best >= next && x->blind && x->top2_next < 0 && x->mf_best < next)
        blind_note_top2(x, blind_top(x), next, false);
    if (x->best == INT64_MAX) return 0;
    job->score_cut = std::min(job->score_cut, gap_score_cut(x->best, opt.s_mm));
    if (x->best > next) return 0;
    if (x->cert) { // the certificates replace the -R stop; the ceiling still waits for B < next
        if (x->best < next) {
            const int64_t ceiling = best_ceiling(x);
            if (ceiling < job->max_diff) job->max_diff = (int)ceiling;
            x->ceil_applied = (int)std::min<int64_t>(x->ceil_applied, ceiling);
            // conversion-blind observes the cuts where they first apply. A repeat certificate here
            // is this search's -R stop; any certificate is then blind_note_cert's as well.
            if (x->blind && (x->top2_next < 0 || x->need_next < 0))
                blind_note(x, next, job->max_diff, cert_kind(x, next) == ALN_METH_CERT_REPEAT);
        }
        return aln_meth_certify(x, next);
    }
    if (x->best == next) return 0;
    const bool conv = conv_tiebreak(x->grp->mo), gape = opt.mode & BWA_MODE_GAPE;
    const int64_t ceiling = best_ceiling(x);
    // Under -e, max_diff also bounds gap discovery, including deletion length. Known-SNV main
    // searches keep that discovery budget; retention and -R still use the ceiling below. Record
    // only an actual search cut, and let the blind observer use the actual discovery budget.
    if (gape || !x->grp->ref || !x->grp->ref->known_snvs) {
        if (ceiling < job->max_diff) job->max_diff = (int)ceiling;
        x->ceil_applied = (int)std::min<int64_t>(x->ceil_applied, ceiling);
    }
    // The best stratum's loci as the finish counts them (c1): rows at B within the retention
    // ceiling (an equal-cost row with more differences is not retained), not a drawn primary, and
    // under the TAPS/5base tie-break the fewest-conversion ones of them.
    auto counted = [&](const aln_meth_occ_t &o) {
        return o.cost == x->best && !o.drawn && (int64_t)o.n_mm + o.n_gapo + (gape ? o.n_gape : 0) <= ceiling;
    };
    int fewest = INT_MAX;
    if (conv) for (const auto &o : x->res->occ) if (counted(o)) fewest = std::min(fewest, o.n_conv);
    long n = 0;
    for (const auto &o : x->res->occ) n += counted(o) && (!conv || o.n_conv == fewest);
    const bool stop = n > opt.max_top2;
    if (x->blind && (x->top2_next < 0 || x->need_next < 0)) blind_note(x, next, job->max_diff, stop);
    if (stop) x->r_stop = 1;
    return stop;
}
// Out of line: called from aln_meth_boundary at most once per read.
__attribute__((noinline)) int aln_meth_prove_nohit(aln_meth_slot_t *x, const gap_job_t *j)
{
    if (x->intervals.size()) return 0; // a hit already
    if (j->len < 1) return 0;
    // the spare differences at the root: 1 to ALN_METH_PH_SPARE (ALN_METH_PH_SPARE_SHORT below
    // ALN_METH_PH_LONG_DIFF); with none the search is cheap, with more the proof mostly fails
    const int spare = j->max_diff - j->width[j->len - 1].bid;
    if (spare < 1 || spare > (j->max_diff >= ALN_METH_PH_LONG_DIFF ? ALN_METH_PH_SPARE : ALN_METH_PH_SPARE_SHORT)) return 0;
    return aln_meth_pigeonhole(x->grp->bwt, *x->grp->ref, j->seq, j->len, j->max_diff, j->width, &x->ph);
}
int aln_meth_prove_enable = 1;
const aln_meth_ref_t *aln_plain_prove_ref = nullptr;
int aln_plain_prove_force = 0;
std::atomic<long> aln_plain_prove_ends{0};

namespace {
/* The plain proof's gate. Whether the proof runs changes only how a no-hit read's search ends, never
 * its result, so the gate is free to follow cost. Two things decide it:
 * - Per read-length bin (4 bases), the proven rate: reads with a hit elsewhere, or windows that
 *   survive, are tried for nothing, so a bin is tried while it proves at least half of its recent
 *   attempts (a window of PG_WIN, halved when full).
 * - For the run, whether a proof saves more time than it takes. A proof saves the rest of a no-hit
 *   search, which is long on a large genome and short on a small one, and costs about the same
 *   either way, so on a small genome the proof can cost more than the search it ends. The gate
 *   keeps the time attempts take and samples of the time a proven read's search takes, and tries
 *   the proof while proven rate x saved > time taken, over the bins it tries.
 * A sample is a probe: a read tried and proven whose search runs anyway (same result), timed from
 * the proof, before the search starts, to the end. The search interleaves ALN_GROUP reads in turns
 * of one lookup, so the read's own share is that interval, less the thread's proofs within it, over
 * ALN_GROUP.
 *
 * The run's comparison is made on a trial: PG_TRIAL attempts (and PG_LEARN samples) during which
 * the proof runs wherever a bin proves, with a probe about every PG_PROBE_TRIAL / 2 attempts (each
 * thread's next probe is drawn from 1..PG_PROBE_TRIAL attempts on), so both sides are measured
 * with the proof running, which is the state the decision is about. The first
 * half of a trial is not counted (the windows start again at its midpoint, and a probe started
 * before they last started again gives no sample): a run's first proofs
 * are several times slower than the rest, because they touch index pages the search does not (the
 * suffix array and the text), which are mapped in on first use when the index is attached from
 * shared memory, and the first probes to finish are the shortest searches. The estimate is first
 * read at the trial's end, with one exception: a trial is given up in its first half, from
 * PG_TRIAL / 8 attempts and PG_LEARN / 4 samples on, once the proof would not pay even at a
 * quarter of its measured cost (a small genome, where a whole trial would cost more than the run
 * can spare; the slow first proofs of a large index overstate its cost by less than that). A run
 * the trial leaves off starts another after PG_WAIT eligible reads of bins that prove, doubling
 * per trial that ends off up to PG_WAIT_MAX, and back to PG_WAIT once a trial ends on: the few
 * probes of a run that is off cannot replace a window of attempts that says the proof does not
 * pay, so without a new trial it would stay off. The trial's counting is pg_run_t::count and
 * settle, the wait pg_wait_step; both run only on an attempt or on a read the gate passes over,
 * in the noinline aln_plain_prove_nohit, never in the search loop.
 *
 * Some eligible reads are probes whatever the state, so the estimates follow the input: each thread
 * counts down to its next probe per bin from a countdown drawn from 1 to the bin's gap (pg_draw),
 * so a probe comes about every (gap + 1) / 2 eligible reads. The gap is PG_PROBE where the proof
 * runs; where it does not, it starts at PG_PROBE_OFF and doubles after each probe that leaves it
 * off, up to PG_PROBE_MAX, so a bin or a run the proof does not pay for costs little.
 *
 * The windows are the run's, shared by the search threads (relaxed atomics, updated once per
 * attempt, a small fraction of the reads); a halving can race and lose an update, and the gate is
 * only a cost model. */
enum { PG_BINS = 64, PG_BIN_SHIFT = 2, PG_WARM = 8, PG_WIN = 64, PG_LEARN = 256, PG_TRIAL = 4096, PG_TWIN = 4096,
       PG_SWIN = 1024, PG_PROBE = 64, PG_PROBE_TRIAL = 8, PG_PROBE_OFF = 1024, PG_PROBE_MAX = 16384,
       PG_WAIT = 1 << 20, PG_WAIT_MAX = 1 << 24 };
// A thread's proof scratch is released after a proof that left it above this many bytes: a few
// reads grow it far past the usual (nodes up to the step cap), and a kept high-water per thread
// would raise peak memory.
constexpr size_t PG_SCRATCH_KEEP = (size_t)1 << 20;

template <class T> T pg_get(const std::atomic<T> &a) { return a.load(std::memory_order_relaxed); }
template <class T> void pg_set(std::atomic<T> &a, T v) { a.store(v, std::memory_order_relaxed); }
template <class T> void pg_add(std::atomic<T> &a, T v) { a.fetch_add(v, std::memory_order_relaxed); }

struct pg_bin_t {
    std::atomic<int> tried{0}, proven{0}; // recent attempts and how many were proven
    std::atomic<int> gap{PG_PROBE};        // the most a probe countdown draws (pg_draw)
    bool proves() const { const int t = pg_get(tried); return t < PG_WARM || 2 * pg_get(proven) >= t; }
};
struct pg_run_t {
    std::atomic<int64_t> tried{0}, proven{0}, cost{0}; // attempts in bins that prove, their time (ns)
    std::atomic<int64_t> sn{0}, saved{0};              // probe samples, the search time they saved (ns)
    std::atomic<int64_t> att{0};                       // the current trial's attempts
    std::atomic<int64_t> gave_up{0};                   // the current trial was given up: off until the next
    std::atomic<int64_t> wait{PG_WAIT}, wait_len{PG_WAIT}; // off: eligible reads to the next trial; that interval
    std::atomic<int64_t> epoch{0};                     // the windows' start count (a probe keeps its own)
    // a trial is running: the proof runs whatever the estimate says
    bool trial() const { return !pg_get(gave_up) && (pg_get(att) < PG_TRIAL || pg_get(sn) < PG_LEARN); }
    // the proof saves more than it costs (or a trial is running)
    bool pays() const
    {
        const int64_t n = pg_get(sn), t = pg_get(tried);
        if (pg_get(gave_up)) return false;
        return n < PG_LEARN || pg_get(att) < PG_TRIAL || (t > 0 && pg_get(proven) * (pg_get(saved) / n) > pg_get(cost));
    }
    // the proof would not pay even at a quarter of its measured cost (see the trial's early end)
    bool hopeless() const
    {
        const int64_t n = pg_get(sn);
        return n >= PG_LEARN / 4 && 4 * pg_get(proven) * (pg_get(saved) / n) < pg_get(cost);
    }
    void start_trial()
    {
        reset_windows();
        pg_set<int64_t>(att, 0); pg_set<int64_t>(gave_up, 0);
    }
    void reset_windows()
    {
        for (std::atomic<int64_t> *x : {&tried, &proven, &cost, &sn, &saved}) pg_set<int64_t>(*x, 0);
        pg_add<int64_t>(epoch, 1);
    }
    // An attempt in a bin that proves (r: proven; dt: its time, ns): adds it to the windows, restarts
    // them at the trial's midpoint, and gives the trial up where its first half is hopeless.
    void count(int r, int64_t dt)
    {
        pg_add<int64_t>(tried, 1); pg_add<int64_t>(proven, r); pg_add(cost, dt);
        const int64_t a = att.fetch_add(1, std::memory_order_relaxed) + 1;
        if (a == PG_TRIAL / 2) reset_windows();
        else if (a >= PG_TRIAL / 8 && a < PG_TRIAL / 2 && hopeless()) pg_set<int64_t>(gave_up, 1);
        if (pg_get(tried) > PG_TWIN)
            for (std::atomic<int64_t> *x : {&tried, &proven, &cost}) pg_set(*x, pg_get(*x) / 2);
    }
    // After an attempt, with on = pays(): a trial has ended with the proof on, so the next one, if
    // the run turns off, comes after the first wait again.
    void settle(bool on)
    {
        if (on && pg_get(wait_len) != PG_WAIT && !trial()) {
            pg_set<int64_t>(wait_len, PG_WAIT);
            pg_set<int64_t>(wait, PG_WAIT);
        }
    }
};
pg_bin_t pg_bins[PG_BINS];
pg_run_t pg_run;
unsigned pg_gen = 0; // the run (aln_plain_prove_begin): a thread's counters from another run are reset

inline int64_t pg_now()
{
    return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
template <class T> size_t cap_bytes(const std::vector<T> &v) { return v.capacity() * sizeof(T); }
size_t ph_bytes(const aln_meth_ph_scratch_t &s)
{
    return cap_bytes(s.cur) + cap_bytes(s.next) + cap_bytes(s.bid) + cap_bytes(s.occ_k) + cap_bytes(s.occ_l) +
           cap_bytes(s.occ_a) + cap_bytes(s.rows) + cap_bytes(s.starts) + cap_bytes(s.vs.text) + cap_bytes(s.vs.dp);
}

// A thread's gate counters (plain data: no thread_local initialisation on the per-read path) and its
// proof scratch (touched only by an attempt).
struct pg_thread_t {
    unsigned gen;
    uint32_t rng;
    int left[PG_BINS];  // eligible reads to the next probe, per bin
    int64_t proof_time; // this thread's proofs so far (ns)
    // The probes running in this thread's slots: each one's start and the thread's proof time then
    // (ns), and the windows' epoch then (a probe from before they started again gives no sample);
    // bit i of pr_used is set while pr[i] is taken (gap_job_t::probe_entry = i + 1). A thread
    // runs ALN_GROUP slots, each with at most one job, and every job's end reaches
    // aln_plain_probe_done, which frees its entry, so ALN_GROUP entries suffice; a probe that finds
    // none is not timed. Each search thread has its own table (thread_local, never shared), indexed
    // by entry, not by thread, so its size does not depend on -t.
    struct { int64_t t0, p0, epoch; } pr[ALN_GROUP];
    uint32_t pr_used;
};
static_assert(ALN_GROUP >= 1 && ALN_GROUP < 32, "pg_thread_t::pr_used holds a bit per slot, and one more stays clear");
thread_local pg_thread_t pg_thread;

/* Proof scratch. The search threads are started per batch, so a thread_local scratch would be
 * allocated anew by every batch's threads, each growing its vectors in its own allocator heap,
 * and the heaps of finished threads are not all reused before the next batch's grow theirs: peak
 * memory rose by tens of MB. The run owns the scratch instead: one per search thread, allocated
 * and sized for the usual proof by aln_plain_prove_begin on the calling thread; a search thread
 * takes one from the run's free list at its first proof and gives it back when it ends. */
std::mutex pg_pool_mu;
std::vector<std::unique_ptr<aln_meth_ph_scratch_t>> pg_pool_all; // every scratch of the run
std::vector<aln_meth_ph_scratch_t *> pg_pool_free;
struct pg_scratch_ref_t {
    aln_meth_ph_scratch_t *p = nullptr;
    unsigned gen = 0;
    aln_meth_ph_scratch_t &get()
    {
        if (!p || gen != pg_gen) {
            std::lock_guard<std::mutex> lk(pg_pool_mu);
            if (pg_pool_free.empty()) {
                pg_pool_all.emplace_back(new aln_meth_ph_scratch_t());
                p = pg_pool_all.back().get();
            } else {
                p = pg_pool_free.back();
                pg_pool_free.pop_back();
            }
            gen = pg_gen;
        }
        return *p;
    }
    ~pg_scratch_ref_t()
    {
        if (!p) return;
        std::lock_guard<std::mutex> lk(pg_pool_mu);
        if (gen == pg_gen) pg_pool_free.push_back(p); // (after the run ended, the run has freed it)
    }
};
thread_local pg_scratch_ref_t pg_scratch;

inline int pg_draw(pg_thread_t &t, int gap) // 1..gap
{
    t.rng = t.rng * 1664525u + 1013904223u;
    return 1 + (int)((t.rng >> 8) % (uint32_t)gap);
}

// An eligible read of a bin that proves, passed over because the run's estimate says the proof does
// not pay: counts down to the next trial and starts it (new windows; the next wait is twice as long).
__attribute__((noinline)) void pg_wait_step()
{
    if (pg_run.wait.fetch_sub(1, std::memory_order_relaxed) > 1) return;
    static std::mutex mu;
    std::lock_guard<std::mutex> lk(mu);
    if (pg_get(pg_run.wait) > 0) return; // another thread has just started it
    const int64_t len = std::min<int64_t>(2 * pg_get(pg_run.wait_len), PG_WAIT_MAX);
    pg_run.start_trial();
    pg_set(pg_run.wait_len, len); pg_set(pg_run.wait, len);
}
} // namespace

void aln_plain_prove_begin(const aln_meth_ref_t *ref, int n_threads)
{
    { // one scratch per search thread, sized for the usual proof, allocated here (see pg_pool_all)
        std::lock_guard<std::mutex> lk(pg_pool_mu);
        for (int i = 0; i < std::max(1, n_threads); ++i) {
            pg_pool_all.emplace_back(new aln_meth_ph_scratch_t());
            aln_meth_ph_scratch_t &x = *pg_pool_all.back();
            x.cur.reserve(2048); x.next.reserve(2048); x.bid.reserve(256);
            x.occ_k.reserve(512); x.occ_l.reserve(512); x.occ_a.reserve(512);
            x.rows.reserve(ALN_METH_PH_ROWS); x.starts.reserve(ALN_METH_PH_ROWS);
            x.vs.text.reserve(1024); x.vs.dp.reserve(512);
            pg_pool_free.push_back(&x);
        }
    }
    for (pg_bin_t &w : pg_bins) { pg_set(w.tried, 0); pg_set(w.proven, 0); pg_set(w.gap, (int)PG_PROBE); }
    pg_run.start_trial();
    pg_set<int64_t>(pg_run.wait, PG_WAIT); pg_set<int64_t>(pg_run.wait_len, PG_WAIT);
    ++pg_gen;
    aln_plain_prove_ref = ref;
}
void aln_plain_prove_end(void)
{
    aln_plain_prove_ref = nullptr;
    std::lock_guard<std::mutex> lk(pg_pool_mu); // the search threads have ended
    ++pg_gen;                                    // a thread's scratch from this run is no longer its own
    pg_pool_free.clear();
    pg_pool_all.clear();
}

namespace {
// The calling thread's gate counters, reset when they are from another run.
pg_thread_t &pg_thread_get()
{
    pg_thread_t &t = pg_thread;
    if (t.gen != pg_gen) {
        memset(&t, 0, sizeof(t));
        t.gen = pg_gen;
        t.rng = (uint32_t)(uintptr_t)&t ^ (uint32_t)pg_now();
        for (int b = 0; b < PG_BINS; ++b) t.left[b] = pg_draw(t, pg_get(pg_bins[b].gap));
    }
    return t;
}
// Takes a free probe entry for j, started at t1 (ns); with none free the read is not timed.
void pg_probe_take(pg_thread_t &t, gap_job_t *j, int64_t t1)
{
    const int at = __builtin_ctz(~t.pr_used); // the first free entry (pr_used's top bits stay clear)
    if (at >= ALN_GROUP) return;
    t.pr_used |= 1u << at;
    t.pr[at].t0 = t1; t.pr[at].p0 = t.proof_time; t.pr[at].epoch = pg_get(pg_run.epoch);
    j->probe_entry = at + 1;
}
} // namespace

__attribute__((noinline)) int aln_plain_prove_nohit(gap_job_t *j, const bwt_t *bwt)
{
    if (j->len < 1 || j->max_diff - j->width[j->len - 1].bid < 1) return 0;
    pg_thread_t &t = pg_thread_get();
    const int b = std::min(j->len >> PG_BIN_SHIFT, PG_BINS - 1);
    pg_bin_t &w = pg_bins[b];
    const bool proves = w.proves(), trial = proves && pg_run.trial(), on = proves && pg_run.pays();
    bool probe = false;
    // a trial probes about every PG_PROBE_TRIAL / 2 attempts: cut short a countdown from before it
    if (trial && t.left[b] > PG_PROBE_TRIAL) t.left[b] = pg_draw(t, PG_PROBE_TRIAL);
    if (__builtin_expect(aln_plain_prove_force != 0, 0)) { // test hook (aln_meth_search.h)
        if (aln_plain_prove_force < 0) return 0;
    } else if (--t.left[b] <= 0) { probe = true; t.left[b] = pg_draw(t, trial ? (int)PG_PROBE_TRIAL : pg_get(w.gap)); }
    else if (!on) { // not worth it here
        if (proves) pg_wait_step();
        return 0;
    }
    aln_meth_ph_scratch_t &ph = pg_scratch.get();
    const int64_t t0 = pg_now();
    const int r = aln_meth_pigeonhole(bwt, *aln_plain_prove_ref, j->seq, j->len, j->max_diff, j->width, &ph);
    const int64_t t1 = pg_now(), dt = t1 - t0;
    t.proof_time += dt;
    pg_add(w.tried, 1); pg_add(w.proven, r);
    if (pg_get(w.tried) > PG_WIN) { pg_set(w.tried, pg_get(w.tried) / 2); pg_set(w.proven, pg_get(w.proven) / 2); }
    if (proves) pg_run.count(r, dt);
    // the bin's gap: short where the proof runs, backing off where it does not
    const bool pays = pg_run.pays();
    if (w.proves() && pays) pg_set(w.gap, (int)PG_PROBE);
    else if (probe) {
        const int g = pg_get(w.gap);
        pg_set(w.gap, g < PG_PROBE_OFF ? (int)PG_PROBE_OFF : std::min(2 * g, (int)PG_PROBE_MAX));
    }
    pg_run.settle(pays);
    if (ph_bytes(ph) > PG_SCRATCH_KEEP) ph = aln_meth_ph_scratch_t();
    if (probe) {
        if (r) pg_probe_take(t, j, t1);
        return 0; // the search runs on, with the same result
    }
    if (r) aln_plain_prove_ends.fetch_add(1, std::memory_order_relaxed);
    return r;
}

void aln_plain_probe_done(const gap_job_t *j)
{
    pg_thread_t &t = pg_thread;
    const int at = j->probe_entry - 1;
    if (t.gen != pg_gen || !(t.pr_used >> at & 1)) return; // (not this run's)
    t.pr_used &= ~(1u << at);
    if (j->n_aln) return; // (a proven read ends with no hit)
    if (t.pr[at].epoch != pg_get(pg_run.epoch)) return; // started before the windows started again
    const int64_t saved = std::max<int64_t>(0, (pg_now() - t.pr[at].t0 - (t.proof_time - t.pr[at].p0)) / ALN_GROUP);
    pg_add<int64_t>(pg_run.sn, 1); pg_add(pg_run.saved, saved);
    if (pg_get(pg_run.sn) > PG_SWIN) { pg_set(pg_run.sn, pg_get(pg_run.sn) / 2); pg_set(pg_run.saved, pg_get(pg_run.saved) / 2); }
}

// Unit-test hooks for the run's gate (aln_meth_search.h); the aligner never calls them.
__attribute__((noinline)) aln_plain_gate_t aln_plain_gate_get(void)
{
    aln_plain_gate_t g;
    g.att = pg_get(pg_run.att); g.tried = pg_get(pg_run.tried); g.proven = pg_get(pg_run.proven);
    g.cost = pg_get(pg_run.cost); g.sn = pg_get(pg_run.sn); g.saved = pg_get(pg_run.saved);
    g.gave_up = pg_get(pg_run.gave_up); g.wait = pg_get(pg_run.wait); g.wait_len = pg_get(pg_run.wait_len);
    g.trial = pg_run.trial(); g.pays = pg_run.pays();
    return g;
}
__attribute__((noinline)) void aln_plain_gate_set(const aln_plain_gate_t *g)
{
    pg_set(pg_run.att, g->att); pg_set(pg_run.tried, g->tried); pg_set(pg_run.proven, g->proven);
    pg_set(pg_run.cost, g->cost); pg_set(pg_run.sn, g->sn); pg_set(pg_run.saved, g->saved);
    pg_set(pg_run.gave_up, g->gave_up); pg_set(pg_run.wait, g->wait); pg_set(pg_run.wait_len, g->wait_len);
}
__attribute__((noinline)) void aln_plain_gate_attempt(int proven, int64_t ns)
{
    pg_run.count(proven, ns);
    pg_run.settle(pg_run.pays());
}
__attribute__((noinline)) void aln_plain_gate_pass(int64_t n)
{
    for (int64_t i = 0; i < n; ++i) pg_wait_step();
}
__attribute__((noinline)) void aln_plain_gate_probe(gap_job_t *j)
{
    pg_probe_take(pg_thread_get(), j, pg_now());
}
void aln_meth_hit(aln_meth_slot_t *x, const gap_entry_t *e, bwtint_t k, bwtint_t l)
{
    // Reaching the same interval along a path with the same gaps adds no new candidate rows; a path
    // with other gaps (another placement in a tandem repeat, say) can cost differently.
    aln_meth_pend_t h;
    h.k = k; h.l = l; h.e = *e;
    for (int g = 0; g < ALN_METH_MAX_GAPS; ++g) h.gap[g] = 0;
    entry_gaps(x, *e, h.gap);
    aln_meth_iv_key_t key{k, l, (uint32_t)e->n_gapo, {h.gap[0], h.gap[1], h.gap[2], h.gap[3]}};
    if (!x->intervals.insert(key, 0).second) return;
    x->pend.push_back(h);
}
const ubyte_t *aln_meth_slot_start(aln_meth_slot_t *x, bwa_seq_t *p, aln_meth_read_t *res, int64_t ord, int max_diff, int has_copy,
                                   int64_t cap_best)
{
    x->p = p; x->res = res; x->len = p->len; x->max_diff = max_diff;
    x->keep = has_copy ? ALN_METH_KEEP_COPIES : x->grp->keep_strata ? ALN_METH_KEEP_STRATA : 0;
    *res = aln_meth_read_t();
    x->rng = aln_meth_draw_seed(x->grp->ref, x->grp->read_no, ord);
    x->vseq.resize(p->len); x->rd_fwd.resize(p->len); x->rd_rev.resize(p->len);
    aln_meth_convert(x->grp->read_no, p->seq, p->len, x->vseq.data());
    // The search takes any code above 3 as ambiguous, but the realigner accepts only 0-4: aln
    // reads '-' as 5, so the refinement queries carry it as 4 (N). p->seq and p->rseq keep it.
    for (int k = 0; k < (int)p->len; ++k) {
        x->rd_fwd[k] = std::min<ubyte_t>(p->seq[p->len - 1 - k], 4);
        x->rd_rev[k] = std::min<ubyte_t>(p->rseq[k], 4);
    }
    x->pend.clear(); x->windows.clear(); x->intervals.clear(); x->loci.clear(); x->garena.clear();
    x->mirror_loci.clear(); x->mirror_bytes = 0; x->blind_keys.clear();
    x->genomic_loci = aln_flat_index_t<aln_meth_diff_key_t>(); x->genomic_bytes = 0;
    x->sa_ix.clear(); x->sa_rows.clear();
    x->bits_ready = 0;
    x->alignment_bytes = 0; x->unrep_cost = INT64_MAX;
    x->final_flush = x->stop = 0;
    x->flushed_score = -1;
    const gap_opt_t *o = x->grp->opt;
    // Under --known-snvs the main search's cuts rest on the ALT-window search holding every
    // placement that covers a site (aln_meth_boundary_gen), so a read that does not fit a window
    // takes none. The ALT-window search itself (gen) keeps its cuts at any length.
    x->gen = x->grp->ref->ks_window;
    const gap_opt_t *fit_opt = x->grp->fit_opt ? x->grp->fit_opt : o;
    x->cut = aln_meth_takes_cuts(o) && (!x->grp->ref->known_snvs || x->gen || ks_fits_window(x->len, fit_opt));
    // The ALT-window search (a candidate generator) never tries the no-hit proof.
    x->prove = x->cut && !x->gen && aln_meth_prove_enable && (o->mode & BWA_MODE_GAPE) && max_diff >= ALN_METH_PH_MIN_DIFF;
    // A generator's seed is its starting best: its cuts then apply from its first entry.
    x->cap_best = x->gen ? cap_best : INT64_MAX;
    x->best = x->cap_best; x->flushed = 0;
    x->cert_counts = aln_meth_cert_counts_t();
    x->blind = x->grp->mo && meth_mapq_conversion_blind(&x->grp->mo->m);
    x->need_next = x->top2_next = -1; x->blind_need = 0; x->mf_best = INT64_MAX; x->mf_stop = 0;
    x->mf_occ.clear(); x->mf_mirror.clear();
    x->extras_done = 0; x->ceil_applied = INT_MAX; x->r_stop = 0;
    // Certificates stay off under --known-snvs (main and ALT-window search): the window search is a
    // generator whose best is not the read's, and the main search's rows below its best are final
    // only through the window search's horizon, which the finish audits, not a certificate.
    x->cert = x->cut && !x->grp->keep_strata && !x->grp->ref->known_snvs && !x->grp->ref->ks_window;
    x->ivs.clear();
    // The verification order follows the read's bases and length only, as the search does: identical
    // reads verify the same rows whether or not duplicate sharing searches them once. The ordinal
    // stays in the primary's draw seed (x->rng).
    uint64_t h = 0x6a09e667f3bcc909ULL ^ (uint64_t)p->len;
    for (int i = 0; i < p->len; ++i) h = (h ^ x->vseq[i]) * 0x100000001b3ULL;
    x->perm_rng = splitmix64(&h);
    // A --known-snvs probe searches the exact stratum only and keeps only its cheapest row: no proof
    // or certificate, and no conversion-blind mirror table, which only observes rows and which no
    // one reads from a probe (the cheapest row is the same without it).
    if (x->grp->probe) { x->prove = 0; x->cert = 0; x->blind = 0; }
    return x->vseq.data();
}
static bool conv_tiebreak(const aln_meth_opt_t *mo)
{
    return mo && mo->m.meth_chem == METH_CHEM_TAPS &&
        mo->m.meth_scoring == MEM_METH_SCORING_NEUTRAL;
}

static int conv_mapq_cap(int gap)
{
    return gap < 10 ? 6 * gap : 60;
}

// Rank the fixed-refinement CIGAR by stock cost, not by its refinement reward; then by stock
// differences (see aln_meth_search.h).
bool aln_meth_row_better(const aln_meth_occ_t &a, const aln_meth_occ_t &b, bool conversions, bool gape)
{
    if (a.cost != b.cost) return a.cost < b.cost;
    const int64_t da = (int64_t)a.n_mm + a.n_gapo + (gape ? a.n_gape : 0);
    const int64_t db = (int64_t)b.n_mm + b.n_gapo + (gape ? b.n_gape : 0);
    if (da != db) return da < db;
    if (conversions && a.n_conv != b.n_conv) return a.n_conv < b.n_conv;
    // --known-snvs: the reference, then the lower (position, ALT) site allele (aln_site_key, -1 first)
    if (a.ks_site != b.ks_site) return (uint64_t)(a.ks_site + 1) < (uint64_t)(b.ks_site + 1);
    if (a.alignment.cigar != b.alignment.cigar) return a.alignment.cigar < b.alignment.cigar;
    if (a.alignment.re != b.alignment.re) return a.alignment.re < b.alignment.re;
    return a.alignment.raw_cigar < b.alignment.raw_cigar;
}

/* Account on the raw global alignment: terminal gaps still cost O+(k-1)E even
 * when display normalization clips/removes them. Neutral conversions are free.
 * Returns false when the counts cannot be stored in a record (8-bit fields). A refined
 * window can drift far from its search hit (a low-complexity read whose converted form
 * matches a homopolymer, say); callers drop such a candidate, and a read whose dropped
 * candidate could have competed (cost within the retained window) is marked incomplete.
 * win is the alignment's reference window as aln_meth_fetch_window returns it. */
static bool account_alignment(const aln_meth_opt_t *mo, const gap_opt_t *opt, const std::vector<uint8_t> &win,
                              const ubyte_t *query, int len, aln_meth_occ_t *o)
{
    int m;
    const int8_t *mat = meth_mat(mo, o->hyp, &m);
    int q = 0, t = 0;
    for (uint32_t item : o->alignment.raw_cigar) {
        const int op = item & 15, n = item >> 4;
        if (n <= 0 || op > 2 || (op != 2 && n > len - q) ||
            (op != 1 && n > (int)win.size() - t)) {
            fprintf(stderr, "ERROR: --meth invalid raw CIGAR accounting\n"); exit(1);
        }
        if (op == 0) {
            for (int k = 0; k < n; ++k) {
                const int read = query[q++], base = win[t++];
                if (read > 3 || mat[base * m + read] < 0) {
                    ++o->n_mm;
                    // the mirror cell: the converted base read over a reference base that is
                    // already it (OT: read C over T; OB: read G over A)
                    if (read == (o->hyp ? 1 : 2) && meth_code_base(base) == (o->hyp ? 3 : 0)) ++o->n_mirror;
                }
                else if (read != meth_code_base(base)) ++o->n_conv;
            }
        } else {
            ++o->n_gapo; o->n_gape += n - 1;
            if (op == 1) { o->n_ins += n; q += n; }
            else { o->n_del += n; t += n; }
        }
    }
    if (q != len || t != (int)win.size() || opt->s_mm < 0 || opt->s_gapo < 0 || opt->s_gape < 0) {
        fprintf(stderr, "ERROR: --meth invalid alignment dimensions or penalties\n"); exit(1);
    }
    // Counts are bounded by query+window lengths (<=131070); int penalties fit int64 products.
    o->cost = (int64_t)opt->s_mm * o->n_mm + (int64_t)opt->s_gapo * o->n_gapo +
              (int64_t)opt->s_gape * o->n_gape;
    return o->cost <= INT_MAX && o->n_mm <= 255 && o->n_gapo <= 255 && o->n_gape <= 255;
}
// account_alignment on the window [rb, re) of o's contig, fetched here.
static bool account_alignment(const aln_meth_ref_t *ref, const aln_meth_opt_t *mo,
                              const gap_opt_t *opt, int64_t rb, int64_t re,
                              const ubyte_t *query, int len, aln_meth_occ_t *o, int64_t site = -1)
{
    std::vector<uint8_t> win;
    fetch_window(ref, mo, rb, re - rb, o->rid, win, site);
    return account_alignment(mo, opt, win, query, len, o);
}
static void resolve_one(aln_meth_slot_t *x, const aln_meth_candidate_t &candidate, const ubyte_t *query,
                        int64_t site, int n_ins, int n_del, bool bounded = false);

/* ---------------------------------------------------------------------------------------------
 * Path cost: a hit's rows are scored on the original reference along the search path that found
 * them, as stock aln scores a hit by its path (no window DP in the search). The converted search
 * sees a converted mismatch wherever the original reference has one, and the gap terms are the
 * same, so a row's strict cost is never below its path's converted score.
 * ------------------------------------------------------------------------------------------- */

// The path's gaps in query orientation (aln_meth_layout_t) from its gap events (ALN_METH_GAP),
// whose indexes are into the complemented read the job steps over, S. S is the query of strand 1
// (rd_rev, from p->rseq) base for base; strand 0's query (rd_fwd) is S reversed.
static void meth_layout(const uint32_t *gap, int n_gapo, int len, int strand, aln_meth_layout_t *L)
{
    L->n = n_gapo;
    for (int g = 0; g < n_gapo; ++g) {
        const int i = (int)(gap[g] & 0xffff), gl = (int)(gap[g] >> 16 & 0x7fff), del = (int)(gap[g] >> 31);
        // S index: an insertion's first base in S order; for a deletion, the S bases before it
        const int s0 = del ? i + 1 : i - gl + 1;
        L->qpos[g] = strand ? s0 : del ? len - s0 : len - s0 - gl;
        L->len[g] = gl; L->del[g] = del;
    }
    for (int a = 1; a < L->n; ++a) // ascending qpos (at most ALN_METH_MAX_GAPS)
        for (int b = a; b > 0 && L->qpos[b - 1] > L->qpos[b]; --b) {
            std::swap(L->qpos[b - 1], L->qpos[b]); std::swap(L->len[b - 1], L->len[b]); std::swap(L->del[b - 1], L->del[b]);
        }
}
static int layout_span(const aln_meth_layout_t &L, int len)
{
    int span = len;
    for (int g = 0; g < L.n; ++g) span += L.del[g] ? L.len[g] : -L.len[g];
    return span;
}
// The layout as a raw CIGAR (BAM op codes) in *c; false when it is not a valid alignment of len
// bases. c null: the validity test alone (layout_ok), the one rule both paths use.
static inline bool layout_cigar(const aln_meth_layout_t &L, int len, std::vector<uint32_t> *c)
{
    if (c) c->clear();
    int q = 0;
    for (int g = 0; g < L.n; ++g) {
        if (L.qpos[g] < q || L.len[g] <= 0) return false;
        if (c) {
            if (L.qpos[g] > q) c->push_back((uint32_t)(L.qpos[g] - q) << 4);
            c->push_back((uint32_t)L.len[g] << 4 | (L.del[g] ? 2u : 1u));
        }
        q = L.qpos[g] + (L.del[g] ? 0 : L.len[g]);
    }
    if (q > len) return false;
    if (c && q < len) c->push_back((uint32_t)(len - q) << 4);
    return true;
}
// Whether layout_cigar(L, len) succeeds, without building the CIGAR.
static inline bool layout_ok(const aln_meth_layout_t &L, int len) { return layout_cigar(L, len, nullptr); }
// The layout of a raw CIGAR of M/I/D operations (false: another operation, or too many gaps).
static bool cigar_layout(const uint32_t *c, size_t n, aln_meth_layout_t *L)
{
    L->n = 0;
    int q = 0;
    for (size_t k = 0; k < n; ++k) {
        const int op = c[k] & 15, l = (int)(c[k] >> 4);
        if (op == 0) { q += l; continue; }
        if ((op != 1 && op != 2) || L->n == ALN_METH_MAX_GAPS) return false;
        L->qpos[L->n] = q; L->len[L->n] = l; L->del[L->n] = op == 2; ++L->n;
        if (op == 1) q += l;
    }
    return true;
}
// Display normalization of a raw global CIGAR, as aln_meth_realign_window does it: a terminal
// insertion is soft-clipped, a terminal deletion is dropped from the reference span.
static void normalize_display(aln_meth_alignment_t *a)
{
    a->cigar = a->raw_cigar;
    if ((a->cigar.back() & 15) == 1) a->cigar.back() = (a->cigar.back() & ~15u) | 4;
    if ((a->cigar.front() & 15) == 1) a->cigar.front() = (a->cigar.front() & ~15u) | 4;
    if ((a->cigar.back() & 15) == 2) { a->re -= a->cigar.back() >> 4; a->cigar.pop_back(); }
    if (!a->cigar.empty() && (a->cigar.front() & 15) == 2) { a->rb += a->cigar.front() >> 4; a->cigar.erase(a->cigar.begin()); }
}
// The difference counts of the path's gap events made inside the seed, as the search counts them
// against -k: a difference is constrained when the step that makes it is at an index above the
// seed's offset (bwt_match_gap's seed test runs for ii = i - seed_off > 0).
static int seed_gap_diffs(const uint32_t *gap, int n_gapo, int seed_off, bool gape)
{
    int d = 0;
    for (int g = 0; g < n_gapo; ++g) {
        const int i = (int)(gap[g] & 0xffff), gl = (int)(gap[g] >> 16 & 0x7fff), del = (int)(gap[g] >> 31);
        if (i > seed_off) ++d; // the open
        if (!gape) continue;
        if (del) d += i > seed_off ? gl - 1 : 0; // a deletion's extensions step at the same index
        else for (int s = i - 1; s > i - gl; --s) d += s > seed_off; // an insertion's at i-1, i-2, ...
    }
    return d;
}
// One gap's share of layout_seed_diffs: a gap of gl bases (a deletion when del) at query position qpos.
static int gap_seed_diffs(int qpos, int gl, bool del, int strand, int len, int seed_off, bool gape)
{
    const int s0 = strand ? qpos : del ? len - qpos : len - qpos - gl;
    const int i = del ? s0 - 1 : s0 + gl - 1; // the S index of the gap's first step
    int d = i > seed_off; // the open
    if (!gape) return d;
    if (del) d += i > seed_off ? gl - 1 : 0;
    else for (int s = i - 1; s > i - gl; --s) d += s > seed_off;
    return d;
}
// seed_gap_diffs for a path given as a layout (meth_layout's inverse for each gap): an ALT-window
// candidate's path, which comes as a CIGAR.
static int layout_seed_diffs(const aln_meth_layout_t &L, int strand, int len, int seed_off, bool gape)
{
    int d = 0;
    for (int g = 0; g < L.n; ++g) d += gap_seed_diffs(L.qpos[g], L.len[g], L.del[g], strand, len, seed_off, gape);
    return d;
}
int aln_meth_seed_gap_diffs(const uint32_t *gap, int n_gapo, int seed_off, bool gape)
{
    return seed_gap_diffs(gap, n_gapo, seed_off, gape);
}
int aln_meth_layout_seed_diffs(const uint32_t *gap, int n_gapo, int len, int strand, int seed_off, bool gape)
{
    aln_meth_layout_t L;
    meth_layout(gap, n_gapo, len, strand, &L);
    return layout_seed_diffs(L, strand, len, seed_off, gape);
}
// Whether query position q (orientation ori: 0 rd_fwd, 1 rd_rev) is inside the seed's constrained
// part (S index above seed_off).
static inline bool seed_pos(int q, int ori, int len, int seed_off) { return ori ? q > seed_off : q < len - 1 - seed_off; }
// The read's bit planes for orientation ori, with the seed mask when the read is seeded.
static const aln_meth_read_bits_t &slot_bits(aln_meth_slot_t *x, int ori)
{
    if (!(x->bits_ready >> ori & 1)) {
        const ubyte_t *query = ori ? x->rd_rev.data() : x->rd_fwd.data();
        aln_meth_read_bits_t &b = x->bits[ori];
        aln_meth_read_bits(query, x->len, &b);
        b.seed.clear();
        if (x->job && x->job->seed_width) {
            b.seed.assign(b.code.size(), 0);
            for (int q = 0; q < x->len; ++q)
                if (seed_pos(q, ori, x->len, x->job->c.seed_off)) b.seed[q >> 5] |= 1ULL << (62 - 2 * (q & 31));
        }
        x->bits_ready |= 1 << ori;
    }
    return x->bits[ori];
}
/* Scores path L of the read at window [rb, rb + span) of contig rid under hypothesis hyp, strand
 * strand, with site allele site alone in place (--known-snvs; -1: the reference), into o (counts,
 * cost, CIGARs, start); *seed_mm gets its strict mismatches in the seed's constrained part (0 for an
 * unseeded read), and *seed_mirror the mirror-cell mismatches among them. The bit-parallel blocks serve the 5-letter model on the reference; otherwise the
 * window is fetched (with that site's ALT, CpG labels) and counted base by base as
 * account_alignment counts.
 * defer, on the bit-parallel path: o gets its counts and cost only. Its CIGARs stay empty (the
 * marker of a deferred row; a built CIGAR of a read of at least one base is never empty), its
 * alignment.rb/re are the raw window's and pos is rb; its CIGARs, displayed span and pos come from
 * materialize_row, which must run before anything reads them (store_row and store_mirror_row do). */
static bool score_path(aln_meth_slot_t *x, const aln_meth_layout_t &L, int rid, int hyp, int strand, int64_t rb,
                       int span, int64_t site, aln_meth_occ_t *o, int *seed_mm, int *seed_mirror,
                       bool defer = false)
{
    aln_meth_group_t *g = x->grp;
    const int len = x->len, ori = strand ? 1 : 0;
    o->rid = rid; o->hyp = hyp; o->strand = strand; o->ks_site = site;
    o->alignment.rb = rb; o->alignment.re = rb + span;
    const bool fast = site < 0 && g->mo->fast.ok;
    // defer (the bit-parallel blocks only): the CIGARs are left to store_row (materialize_row),
    // which builds them only for a row it keeps
    const bool deferred = defer && fast;
    if (deferred) {
        if (!layout_ok(L, len)) return false;
    } else if (!layout_cigar(L, len, &o->alignment.raw_cigar)) return false;
    *seed_mm = *seed_mirror = 0;
    const bool seeded = x->job && x->job->seed_width;
    if (fast) {
        const aln_meth_read_bits_t &rd = slot_bits(x, ori);
        aln_meth_amb_bits(*g->ref, rb, span, &x->amb);
        aln_meth_block_counts_t c;
        int q = 0, w = 0;
        for (int k = 0; k <= L.n; ++k) {
            const int end = k < L.n ? L.qpos[k] : len;
            if (end > q) aln_meth_score_block(*g->ref, g->mo->fast, hyp, rb + w, q, end - q, rd, x->amb.data(), w, &c);
            w += end - q; q = end;
            if (k == L.n) break;
            ++o->n_gapo; o->n_gape += L.len[k] - 1;
            if (L.del[k]) { o->n_del += L.len[k]; w += L.len[k]; }
            else { o->n_ins += L.len[k]; q += L.len[k]; }
        }
        o->n_mm = c.n_mm; o->n_conv = c.n_conv; o->n_mirror = c.n_mirror;
        *seed_mm = c.n_seed_mm; *seed_mirror = c.n_seed_mirror;
    } else {
        std::vector<uint8_t> &win = x->win;
        fetch_window(g->ref, g->mo, rb, span, rid, win, site);
        const ubyte_t *query = ori ? x->rd_rev.data() : x->rd_fwd.data();
        int m;
        const int8_t *mat = meth_mat(g->mo, hyp, &m);
        int q = 0, t = 0;
        for (uint32_t item : o->alignment.raw_cigar) {
            const int op = item & 15, n = (int)(item >> 4);
            if (op == 0) {
                for (int k = 0; k < n; ++k, ++q, ++t) {
                    const int read = query[q], base = win[t];
                    if (read > 3 || mat[base * m + read] < 0) {
                        ++o->n_mm;
                        // the mirror cell, as account_alignment counts it
                        const bool mirror = read == (hyp ? 1 : 2) && meth_code_base(base) == (hyp ? 3 : 0);
                        o->n_mirror += mirror;
                        if (seeded && seed_pos(q, ori, len, x->job->c.seed_off)) {
                            ++*seed_mm;
                            *seed_mirror += mirror;
                        }
                    } else if (read != meth_code_base(base)) ++o->n_conv;
                }
            } else {
                ++o->n_gapo; o->n_gape += n - 1;
                if (op == 1) { o->n_ins += n; q += n; } else { o->n_del += n; t += n; }
            }
        }
    }
    o->cost = (int64_t)g->opt->s_mm * o->n_mm + (int64_t)g->opt->s_gapo * o->n_gapo + (int64_t)g->opt->s_gape * o->n_gape;
    if (deferred) { o->pos = rb; return true; } // CIGARs, displayed span and pos: materialize_row
    normalize_display(&o->alignment);
    o->pos = o->alignment.rb;
    return true;
}
// bounded (--known-snvs, a window the ALT-window search proposed): the read's own search never
// proposes an alignment over its difference limit, so neither may this path. The bound is the
// gap search's: n_mm + n_gapo (+ n_gape under the default gap-extension mode) <= the read's
// max_diff (x->max_diff, the limit store_row also applies), at most max_gapo gap opens and
// max_gape gap extensions.
// mirror_free: the mirror mismatches count as conversions, as --meth-mapq conversion-blind takes them.
static bool within_read_limits(const aln_meth_slot_t *x, const aln_meth_occ_t &o, bool mirror_free = false)
{
    const gap_opt_t *op = x->grp->opt;
    const int diffs = o.n_mm - (mirror_free ? o.n_mirror : 0) + o.n_gapo + ((op->mode & BWA_MODE_GAPE) ? o.n_gape : 0);
    return diffs <= x->max_diff && o.n_gapo <= std::max(0, op->max_gapo) && o.n_gape <= std::max(0, op->max_gape);
}
// A deferred row's CIGARs and start, as score_path makes them. score_path validated L (layout_ok,
// the same rule); a layout that fails here, or an empty CIGAR, is an internal error.
static void materialize_row(aln_meth_occ_t &o, const aln_meth_layout_t &L, int len)
{
    const bool built = layout_cigar(L, len, &o.alignment.raw_cigar);
    xassert(built && !o.alignment.raw_cigar.empty(), "--meth deferred row's layout is not an alignment");
    normalize_display(&o.alignment);
    o.pos = o.alignment.rb;
}
// Whether a window row's displayed span covers the ALT site that candidate export requires.
// Materialize first: terminal deletion normalization can move or shorten that span.
static bool window_row_covers_site(aln_meth_slot_t *x, aln_meth_occ_t &o, const aln_meth_layout_t *lay)
{
    const aln_meth_ref_t *ref = x->grp->ref;
    if (!ref || !ref->is_window()) return true;
    if (lay && o.alignment.raw_cigar.empty()) materialize_row(o, *lay, x->len);
    xassert(o.rid >= 0 && (size_t)o.rid < ref->window_site.size(), "--known-snvs window without a recorded site");
    const int64_t off = o.alignment.rb - (int64_t)ref->bns->anns[o.rid].offset;
    const int64_t site = ref->window_site[o.rid];
    return site >= off && site < off + (o.alignment.re - o.alignment.rb);
}
// --meth-mapq conversion-blind: whether row a is a better row of its locus than b with their
// mirror mismatches free. Under collapsed scoring a mirror mismatch is a conversion and a row's
// CIGARs (its search path's) are the same, so this is store_row's order on mirror-free costs:
// cost, mirror-free differences, the site allele, then the CIGARs. The TAPS conversion count is
// left out (conversion-blind is EM-seq only).
static bool mirror_free_better(const aln_meth_occ_t &a, const aln_meth_occ_t &b, int s_mm, bool gape)
{
    const int64_t ca = mirror_free_cost(a.cost, s_mm, a.n_mirror), cb = mirror_free_cost(b.cost, s_mm, b.n_mirror);
    if (ca != cb) return ca < cb;
    const int64_t da = (int64_t)a.n_mm - a.n_mirror + a.n_gapo + (gape ? a.n_gape : 0);
    const int64_t db = (int64_t)b.n_mm - b.n_mirror + b.n_gapo + (gape ? b.n_gape : 0);
    if (da != db) return da < db;
    if (a.ks_site != b.ks_site) return (uint64_t)(a.ks_site + 1) < (uint64_t)(b.ks_site + 1);
    if (a.alignment.cigar != b.alignment.cigar) return a.alignment.cigar < b.alignment.cigar;
    if (a.alignment.re != b.alignment.re) return a.alignment.re < b.alignment.re;
    return a.alignment.raw_cigar < b.alignment.raw_cigar;
}
// --meth-mapq conversion-blind: notes row o in the mirror table (aln_meth_read_t::mirror_rows)
// when it is within the read's limits with its mirror mismatches free, as collapsed scoring
// applies them: -n, -k, a record's fields and, for a bounded window, within_read_limits. A copy is
// kept; o is not changed, so store_row goes on as under scoring, but for a deferred row's CIGARs
// and start (lay), which are built once the row passes those checks. The table keeps, per locus,
// the best row by mirror_free_better. On the main reference, without the stock cuts, only rows with
// a mirror mismatch and blind-only ALT-window rows need an entry: an ordinary row without a mirror
// mismatch costs its genomic cost mirror-free, so the row that beats it in occ is no worse
// mirror-free (meth_blind_strata takes the better of the two), while a blind-only row never enters
// occ. Under the cuts the mirror-free strata apply a difference ceiling, and a mirror-free run
// keeps a locus's best row among those it reaches (meth_blind_strata), which can be a row without
// a mirror mismatch that occ does not hold: store_row then also passes the row its locus's occ row
// beats or replaces, and the table keeps the best per locus and number of mirror-free differences.
// A row store_row drops otherwise is not needed: without a mirror mismatch it is over the read's
// limits or past the best + M on both costs.
// On an ALT-window reference the table holds only rows that cover their window's site: the rows
// ks_meth_candidates can forward. It takes such a row with or without mirror mismatches: the
// locus's genomic hit can be a cheaper row that misses the site, which is not forwarded, and
// must not leave the window with no path for that locus.
// The table has a CIGAR budget of its own; past it the strata are unknown (blind_partial).
static __attribute__((noinline)) void store_mirror_row(aln_meth_slot_t *x, aln_meth_occ_t &o, int seed_diffs,
                                                       bool bounded, int seed_mirror,
                                                       const aln_meth_layout_t *lay = nullptr)
{
    const gap_opt_t *op = x->grp->opt;
    aln_meth_read_t *r = x->res;
    if (!window_row_covers_site(x, o, lay)) return;
    const int64_t differences = (int64_t)o.n_mm - o.n_mirror + o.n_gapo + ((op->mode & BWA_MODE_GAPE) ? o.n_gape : 0);
    const bool seeded = x->job && x->job->seed_width;
    if (differences > x->max_diff || (seeded && seed_diffs - seed_mirror > op->max_seed_diff)) return;
    if (mirror_free_cost(o.cost, op->s_mm, o.n_mirror) > INT_MAX || o.n_mm - o.n_mirror > 255
        || o.n_gapo > 255 || o.n_gape > 255) return;
    if (bounded && !within_read_limits(x, o, true)) return;
    if (r->blind_partial) return;
    // Under the cut, mirror-free rows above the current genomic best + M cannot be retained.
    // A known-SNV generator bounds its own ALT-indexed source: converted path score is a lower
    // bound on same-haplotype mirror-free cost. The finish audit checks that source's finite
    // horizon against the main mirror-free best + M; insufficient coverage leaves the strata
    // unknown, without assuming the main search rediscovers every source placement.
    // A seed (cap_best) starts the generator's best, so this drop and the horizon it reports
    // (meth_gen_finish) both use min(cap_best, its own best).
    if (x->cut && x->best != INT64_MAX && mirror_free_cost(o.cost, op->s_mm, o.n_mirror) > x->best + op->s_mm) return;
    // The tie-break, the budget and the key's start need the row's CIGARs: build a deferred row's
    // (on an ALT-window reference they are built above).
    if (lay && o.alignment.raw_cigar.empty()) materialize_row(o, *lay, x->len);
    xassert(!o.alignment.raw_cigar.empty(), "--meth mirror-table row without its CIGARs");
    const aln_meth_mirror_key_t key{aln_meth_locus_key_t{o.rid, o.hyp, o.strand, o.alignment.rb},
                                    x->cut ? (int)differences : 0};
    size_t pos;
    const int32_t at = x->mirror_loci.find(key, &pos);
    if (at >= 0 && !mirror_free_better(o, r->mirror_rows[x->mirror_loci.val[at]], op->s_mm, op->mode & BWA_MODE_GAPE)) return;
    const uint64_t bytes = (o.alignment.raw_cigar.size() + o.alignment.cigar.size()) * sizeof(uint32_t);
    if (bytes > (64ULL << 20) - x->mirror_bytes) {
        r->blind_partial = 1;
        std::vector<aln_meth_occ_t>().swap(r->mirror_rows);
        return;
    }
    x->mirror_bytes += bytes;
    x->mf_best = std::min(x->mf_best, mirror_free_cost(o.cost, op->s_mm, o.n_mirror));
    if (at >= 0) r->mirror_rows[x->mirror_loci.val[at]] = o;
    else {
        x->mirror_loci.insert(key, r->mirror_rows.size());
        r->mirror_rows.push_back(o);
    }
}
/* Retain an already accepted, materialized loser after its winner is installed in occ. Only
 * known-SNV flows need this store. Move the paths: store_row already charged their CIGARs once.
 * A covering window row can matter even when a cheaper non-covering canonical row dominates it,
 * because that canonical row is not exportable. Within each bucket keep the deterministic best. */
static __attribute__((noinline)) void store_genomic_alternative(aln_meth_slot_t *x, aln_meth_occ_t &o)
{
    aln_meth_read_t *r = x->res;
    const bool gape = x->grp->opt->mode & BWA_MODE_GAPE, conv = conv_tiebreak(x->grp->mo);
    auto diffs = [&](const aln_meth_occ_t &a) { return a.n_mm + a.n_gapo + (gape ? a.n_gape : 0); };
    if (!window_row_covers_site(x, o, nullptr)) return;
    const aln_meth_diff_key_t key{{o.rid, o.hyp, o.strand, o.alignment.rb}, diffs(o)};
    size_t pos;
    const int32_t locus = x->loci.find(key.locus, &pos);
    xassert(locus >= 0, "--known-snvs alternative without a canonical locus");
    aln_meth_occ_t &canonical = r->occ[x->loci.val[locus]];
    if (diffs(canonical) <= key.diffs && window_row_covers_site(x, canonical, nullptr)) return;
    // Lower-difference rows of no greater cost dominate this one at every possible ceiling.
    if (!x->genomic_loci.tab.empty()) for (int d = 0; d <= key.diffs; ++d) {
        const int32_t at = x->genomic_loci.find(aln_meth_diff_key_t{key.locus, d}, &pos);
        if (at < 0) continue;
        const aln_meth_occ_t &cur = r->genomic_rows[x->genomic_loci.val[at]];
        if (d < key.diffs ? cur.cost <= o.cost : !aln_meth_row_better(o, cur, conv, gape)) return;
    }
    // Charge vector/index growth conservatively as well as the moved CIGAR allocation capacities.
    // Replacements are charged again; no refund lets churn evade the cumulative ownership bound.
    const uint64_t bytes = 2 * (sizeof(aln_meth_occ_t) + sizeof(aln_meth_diff_key_t) + sizeof(size_t)) +
        8 * sizeof(int32_t) + (o.alignment.raw_cigar.capacity() + o.alignment.cigar.capacity()) * sizeof(uint32_t);
    if (bytes > (64ULL << 20) - x->genomic_bytes) {
        r->flags |= ALN_METH_BIND_CIGAR;
        x->stop = ALN_METH_STOP_CIGAR;
        x->blind_need = 1; // an incomplete genomic selection cannot establish a positive blind cap
        if (x->gen) r->horizon = std::min(r->horizon, o.cost);
        return;
    }
    x->genomic_bytes += bytes;
    const auto ins = x->genomic_loci.insert(key, r->genomic_rows.size());
    if (ins.second) r->genomic_rows.push_back(std::move(o));
    else r->genomic_rows[x->genomic_loci.val[ins.first]] = std::move(o);
}
/* Canonical rows have fixed B/cut/ceiling already. Substitute at most one admissible row per
 * locus before blind-cap accounting and either packing path, without adding any locus/count. */
static __attribute__((noinline)) void select_genomic_alternatives(aln_meth_slot_t *x, int64_t cut, int64_t ceiling)
{
    aln_meth_read_t *r = x->res;
    const bool gape = x->grp->opt->mode & BWA_MODE_GAPE, conv = conv_tiebreak(x->grp->mo);
    auto admissible = [&](const aln_meth_occ_t &o) {
        return o.cost <= cut && (int64_t)o.n_mm + o.n_gapo + (gape ? o.n_gape : 0) <= ceiling;
    };
    for (auto &o : r->genomic_rows) {
        if (!admissible(o)) continue;
        size_t pos;
        const int32_t at = x->loci.find(aln_meth_locus_key_t{o.rid, o.hyp, o.strand, o.alignment.rb}, &pos);
        xassert(at >= 0, "--known-snvs alternative lost its canonical locus");
        aln_meth_occ_t &cur = r->occ[x->loci.val[at]];
        if (!admissible(cur) || aln_meth_row_better(o, cur, conv, gape)) {
            // The displaced genomic row can still qualify under the mirror-free ceiling.
            if (x->blind && !x->mf_stop) store_mirror_row(x, cur, 0, false, 0);
            std::swap(cur, o);
        }
    }
    std::vector<aln_meth_occ_t>().swap(r->genomic_rows);
    x->genomic_loci = aln_flat_index_t<aln_meth_diff_key_t>();
}
// Applies the strict -n/-k filters and stores o as its locus's candidate (the cheaper wins).
// seed_mirror: the mirror-cell mismatches among seed_diffs. blind_only (a row of a candidate from
// the ALT-window search's mirror table, ks_meth_candidates): o is never a genomic locus; it is
// observed by the mirror table even if rescoring against the reference removes its mirror cells.
// lay: the row's layout when score_path deferred its CIGARs (built only for a row that is kept).
static void store_row(aln_meth_slot_t *x, aln_meth_occ_t &o, int seed_diffs, bool bounded = false, int seed_mirror = 0,
                      bool blind_only = false, const aln_meth_layout_t *lay = nullptr)
{
    aln_meth_group_t *g = x->grp;
    // lay comes with a deferred row (CIGARs not built yet) and only with one
    xassert((lay != nullptr) == o.alignment.raw_cigar.empty(), "--meth row's layout and CIGARs disagree");
    // In CpG mode an off-span ALT can make a non-covering row artificially cheap by relabelling
    // its terminal base. Such a row is never exported: do not let it set a generator bound or
    // displace a legal covering candidate at the same start. Other contexts retain their cuts.
    if (x->gen && g->mo->m.meth_context == METH_CTX_CPG && !window_row_covers_site(x, o, lay)) return;
    // --meth-mapq conversion-blind observes the rows with a mirror mismatch before the filters
    // below (and, under the cuts, the rows a locus's occ row beats or replaces), until a
    // mirror-free run stops on -R where this search goes on (mf_stop). On an ALT-window reference a
    // row without mirror mismatches is observed too, as is a blind-only row: the table keeps those
    // that cover their window's site (store_mirror_row).
    if ((o.n_mirror || blind_only || (g->ref && g->ref->is_window())) && x->blind && !x->mf_stop)
        store_mirror_row(x, o, seed_diffs, bounded, seed_mirror, lay);
    // Stock aln never reports a hit with more differences than the read's -n allows, or more in its
    // seed than -k allows. The converted search cannot see a read C over a reference T, so it can
    // reach a row within -n (-k) converted differences whose original-reference path has more; drop
    // it before it is a locus (no X0/X1, MAPQ or pairing). Differences are counted as stock aln
    // counts them: mismatches plus gap opens, plus gap extensions unless -e is positive.
    const bool gape = g->opt->mode & BWA_MODE_GAPE;
    const int64_t differences = (int64_t)o.n_mm + o.n_gapo + (gape ? o.n_gape : 0);
    const bool seeded = x->job && x->job->seed_width;
    const bool over_diff = differences > x->max_diff;
    const bool over_seed = !over_diff && seed_diffs > g->opt->max_seed_diff && seeded;
    if (blind_only || over_diff || over_seed) {
        if (!blind_only) ++(over_diff ? x->res->n_over_diff : x->res->n_over_seed);
        return;
    }
    if (!(o.cost <= INT_MAX && o.n_mm <= 255 && o.n_gapo <= 255 && o.n_gape <= 255)) {
        ++x->res->n_unrepresentable;
        x->unrep_cost = std::min(x->unrep_cost, o.cost);
        return;
    }
    if (bounded && !within_read_limits(x, o)) return;
    ++x->res->n_rescored;
    // Under the cut a row above the current best + M can never be retained (the best only falls).
    // The mirror table saw the row first (a row without a mirror mismatch costs as much mirror-free).
    if (x->cut && x->best != INT64_MAX && o.cost > x->best + g->opt->s_mm) return;
    x->best = std::min(x->best, o.cost);
    if (lay && o.alignment.raw_cigar.empty()) materialize_row(o, *lay, x->len);
    xassert(!o.alignment.raw_cigar.empty(), "--meth row stored without its CIGARs");
    const uint64_t bytes = (o.alignment.raw_cigar.size() + o.alignment.cigar.size()) * sizeof(uint32_t);
    // Cumulative CIGAR bytes conservatively bound ownership even when a locus is replaced.
    if (bytes > (64ULL << 20) - x->alignment_bytes) {
        x->res->flags |= ALN_METH_BIND_CIGAR;
        x->stop = ALN_METH_STOP_CIGAR;
        return;
    }
    x->alignment_bytes += bytes;
    const auto ins = x->loci.insert(aln_meth_locus_key_t{o.rid, o.hyp, o.strand, o.alignment.rb}, x->res->occ.size());
    if (ins.second) {
        x->cert_counts.update(nullptr, o, x->res->occ.size() + 1);
        x->res->occ.push_back(std::move(o));
    } else {
        const size_t at = x->loci.val[ins.first];
        const aln_meth_occ_t &cur = x->res->occ[at];
        const bool better = aln_meth_row_better(o, cur, conv_tiebreak(g->mo), gape);
        // --meth-mapq conversion-blind under the cuts: the losing row of a locus, if it has no
        // mirror mismatch (the table already holds those), for the mirror-free strata
        // (store_mirror_row). It passed the read's limits, so it passes them mirror-free too.
        aln_meth_occ_t &loser = better ? x->res->occ[at] : o; // built: store_row materialized o above
        if (x->cut && x->blind && !x->mf_stop && !loser.n_mirror) store_mirror_row(x, loser, 0, false, 0);
        if (better) {
            x->cert_counts.update(&cur, o, x->res->occ.size());
            if (x->gen || g->ref->known_snvs) std::swap(x->res->occ[at], o); // keep the displaced paths
            else x->res->occ[at] = std::move(o);
        }
        if (x->gen || g->ref->known_snvs) store_genomic_alternative(x, o);
    }
}
// Scores a row along path L as the reference and, under --known-snvs, once per site allele in its
// window with that ALT alone in place (as resolve_with_sites does for a refined window); a site the
// row does not cover leaves it as the reference's. false: L is not an alignment of the read.
static bool score_row_sites(aln_meth_slot_t *x, const aln_meth_layout_t &L, int rid, int hyp, int strand,
                            int64_t rb, int span, int seed_gaps, bool bounded, bool blind_only = false)
{
    aln_meth_group_t *g = x->grp;
    auto one = [&](int64_t site) {
        aln_meth_occ_t o;
        int seed_mm = 0, seed_mirror = 0;
        if (!score_path(x, L, rid, hyp, strand, rb, span, site, &o, &seed_mm, &seed_mirror, true)) return false;
        if (site >= 0) {
            o.alt = ks_site_rel(g->ref->known_snvs, g->ref->bns, rid, o.alignment.rb, site);
            if (aln_site_key_pos(site) < o.alignment.rb || aln_site_key_pos(site) >= o.alignment.re || !o.alt) return true;
        }
        // A deferred row (score_path left its CIGARs empty) passes its layout: its CIGARs are built
        // only if store_row (or the mirror table) keeps it. A built row passes none.
        store_row(x, o, seed_mm + seed_gaps, bounded, seed_mirror, blind_only,
                  o.alignment.raw_cigar.empty() ? &L : nullptr);
        return true;
    };
    if (!one(-1)) return false;
    if ((x->res->flags & ALN_METH_BIND_CIGAR) || !g->ref->known_snvs) return true;
    std::vector<int64_t> keys;
    aln_meth_window_sites(*g->ref, rb, span, &keys);
    for (const int64_t key : keys) {
        if (x->res->flags & ALN_METH_BIND_CIGAR) break; // the read's CIGAR storage is full
        one(key);
    }
    return true;
}
/* --known-snvs: resolves a candidate window against the reference, then once per site allele in it
 * (aln_meth_window_sites) with that ALT alone in place; its locus keeps the cheapest (see
 * resolve_one). */
static void resolve_with_sites(aln_meth_slot_t *x, const aln_meth_candidate_t &candidate, const ubyte_t *query,
                               int n_ins, int n_del, bool bounded = false)
{
    resolve_one(x, candidate, query, -1, n_ins, n_del, bounded);
    if ((x->res->flags & ALN_METH_BIND_CIGAR) || !x->grp->ref->known_snvs) return;
    std::vector<int64_t> keys;
    aln_meth_window_sites(*x->grp->ref, candidate.rb, (int)(candidate.re - candidate.rb), &keys);
    for (const int64_t key : keys) {
        if (x->res->flags & ALN_METH_BIND_CIGAR) return; // the read's CIGAR storage is full
        resolve_one(x, candidate, query, key, n_ins, n_del, bounded);
    }
}
/* A row's window on the original reference, from the row's SA value (locate_row): METH_ROW_NONE no
 * window (the row is skipped), METH_ROW_WRONG_COPY the other conversion copy (resolve_located counts
 * it, then skips it), METH_ROW_WINDOW a window [rb, rb + span) of contig rid, hypothesis hyp, strand
 * strand. */
enum meth_row_kind_t { METH_ROW_NONE = 0, METH_ROW_WRONG_COPY = 1, METH_ROW_WINDOW = 2 };
struct meth_row_loc_t { int64_t rb; int kind, rid, hyp, strand; };
static inline meth_row_loc_t locate_row(const aln_meth_slot_t *x, int span, bwtint_t sa)
{
    const aln_meth_group_t *g = x->grp;
    meth_row_loc_t L{0, METH_ROW_NONE, 0, 0, 0};
    if (span <= 0) return L;
    int strand;
    const bwtint_t pos = bwa_pos_from_sa(g->ref->conv_bns, sa, span, &strand);
    if (pos == (bwtint_t)-1) return L;
    const int crid = bns_pos2rid(g->ref->conv_bns, pos);
    if (crid < 0) return L;
    const bntann1_t &ca = g->ref->conv_bns->anns[crid];
    if (pos < (bwtint_t)ca.offset || pos - ca.offset > (bwtint_t)ca.len ||
        (bwtint_t)span > (bwtint_t)ca.len - (pos - ca.offset)) return L;
    L.hyp = crid & 1, L.rid = crid >> 1, L.strand = strand;
    if ((L.hyp ^ strand) != g->read_no) { L.kind = METH_ROW_WRONG_COPY; return L; }
    L.kind = METH_ROW_WINDOW;
    L.rb = g->ref->bns->anns[L.rid].offset + (pos - ca.offset);
    return L;
}
// Scores one row of hit h, located at L (locate_row of its SA value, for h's reference span span),
// along h's path, as the reference and each site allele of its window.
static void resolve_located(aln_meth_slot_t *x, const aln_meth_pend_t &h, int span, const meth_row_loc_t &L)
{
    aln_meth_group_t *g = x->grp;
    if (L.kind == METH_ROW_NONE) return;
    if (L.kind == METH_ROW_WRONG_COPY) { ++x->res->n_wrong_copy; return; }
    const int hyp = L.hyp, rid = L.rid, strand = L.strand;
    const int64_t rb = L.rb;
    aln_meth_win_key_t key{rid, hyp, strand, rb, rb + span, aln_meth_layout_t()};
    meth_layout(h.gap, h.e.n_gapo, x->len, strand, &key.lay);
    if (layout_span(key.lay, x->len) != span) {
        fprintf(stderr, "ERROR: --meth search path's gaps (%d) do not give its reference span\n", (int)h.e.n_gapo); exit(1);
    }
    // An ungapped row's window cannot repeat within a read: the read's ungapped hits are distinct
    // strings of its length (aln_meth_hit keeps one per interval), so their SA rows, and the windows
    // those rows locate, are distinct; and a gapped key never equals an ungapped one. Under
    // --known-snvs the read's ALT-window candidates are scored first (aln_meth_score_extras) and
    // their keys are in the set, so there every row's key is checked against it and kept.
    const bool dedup = key.lay.n != 0 || g->ref->known_snvs || g->ref->ks_window;
    if (dedup && !x->windows.insert(key, 0).second) return;
    // A 65535-base read with a deletion spans more than a window holds. Drop the window as
    // unrepresentable, with cost 0 as its bound: any retained placement is then incomplete.
    if (span > ALN_MAX_READ_LEN) {
        ++x->res->n_unrepresentable;
        x->unrep_cost = 0;
        return;
    }
    const int seed_gaps = x->job && x->job->seed_width
        ? seed_gap_diffs(h.gap, h.e.n_gapo, x->job->c.seed_off, g->opt->mode & BWA_MODE_GAPE) : 0;
    if (!score_row_sites(x, key.lay, rid, hyp, strand, rb, span, seed_gaps, false)) {
        fprintf(stderr, "ERROR: --meth search path (%d gaps: %#x %#x %#x %#x) is not an alignment of the %d-base read\n",
                (int)h.e.n_gapo, h.gap[0], h.gap[1], h.gap[2], h.gap[3], x->len);
        exit(1);
    }
}
// The rows resolve_rows locates (and prefetches) ahead of scoring them.
enum { ALN_METH_LOCATE_AHEAD = 16 };
// The two stop tests resolve_rows takes: flush_cert stops on a CIGAR stop; resolve_in_order on any stop.
struct meth_stop_cigar_t {
    bool operator()(const aln_meth_slot_t *x) const { return x->res->flags & ALN_METH_BIND_CIGAR; }
};
struct meth_stop_any_t {
    bool operator()(const aln_meth_slot_t *x) const { return x->stop != 0; }
};
// Prefetches the reference bytes window [rb, rb + span) is scored from: its first byte, and the
// last byte the block scorer may read for it (aln_meth_prefetch_end, kept inside the allocation).
static inline void prefetch_ref_window(const uint8_t *pac, int64_t l_pac, int64_t rb, int span)
{
    __builtin_prefetch(pac + (rb >> 2));
    __builtin_prefetch(pac + aln_meth_prefetch_end(rb, span, l_pac));
}
// Scores rows[0, n) of hit h in order, as resolve_located; each group of up to ALN_METH_LOCATE_AHEAD
// rows is located first and the reference bytes of its windows prefetched, so that scoring does not
// wait on them row by row. Stop: the caller's stop test, checked before each row is scored, exactly
// where the caller's own row loop checks it, and also before each group is located (a stop between
// groups skips locating the rest; locating rows past a stop changes nothing, as locate_row only
// reads). Lookups are counted by the caller, as before.
template <class Stop>
static void resolve_rows(aln_meth_slot_t *x, const aln_meth_pend_t &h, const bwtint_t *rows, size_t n, Stop stopped)
{
    const int span = x->len + (int)h.e.n_del - (int)h.e.n_ins;
    const uint8_t *pac = x->grp->ref->pac;
    const int64_t l_pac = (int64_t)x->grp->ref->bns->l_pac;
    meth_row_loc_t loc[ALN_METH_LOCATE_AHEAD];
    for (size_t b = 0; b < n && !stopped(x); b += ALN_METH_LOCATE_AHEAD) {
        const size_t m = std::min<size_t>(ALN_METH_LOCATE_AHEAD, n - b);
        for (size_t k = 0; k < m; ++k) {
            loc[k] = locate_row(x, span, rows[b + k]);
            if (loc[k].kind == METH_ROW_WINDOW) prefetch_ref_window(pac, l_pac, loc[k].rb, span);
        }
        for (size_t k = 0; k < m && !stopped(x); ++k) resolve_located(x, h, span, loc[k]);
    }
}
/* The seed differences of a window-DP alignment o of query over win (its raw CIGAR), as the search
 * counts them against -k for a path: strict mismatches in the seed's constrained part (score_path's
 * seed_mm; conversions are free) plus the gap differences there (layout_seed_diffs). *seed_mirror
 * gets the mirror-cell mismatches among them, freed only by the mirror-table filter. Both counts
 * are 0 for an unseeded read. */
static int realigned_seed_diffs(const aln_meth_slot_t *x, const aln_meth_occ_t &o, const std::vector<uint8_t> &win,
                                const ubyte_t *query, int *seed_mirror)
{
    *seed_mirror = 0;
    if (!(x->job && x->job->seed_width)) return 0;
    const aln_meth_group_t *g = x->grp;
    const int len = x->len, ori = o.strand ? 1 : 0, seed_off = x->job->c.seed_off;
    const bool gape = g->opt->mode & BWA_MODE_GAPE;
    int m;
    const int8_t *mat = meth_mat(g->mo, o.hyp, &m);
    int d = 0, q = 0, t = 0;
    for (uint32_t item : o.alignment.raw_cigar) {
        const int op = item & 15, n = (int)(item >> 4);
        if (op == 0) {
            for (int k = 0; k < n; ++k, ++q, ++t) {
                const int read = query[q], base = win[t];
                if ((read > 3 || mat[base * m + read] < 0) && seed_pos(q, ori, len, seed_off)) {
                    ++d;
                    *seed_mirror += read == (o.hyp ? 1 : 2) && meth_code_base(base) == (o.hyp ? 3 : 0);
                }
            }
        } else {
            d += gap_seed_diffs(q, n, op == 2, o.strand, len, seed_off, gape);
            if (op == 1) q += n; else t += n;
        }
    }
    return d;
}
// A --known-snvs candidate window without a path (its CIGAR is not one): refined by the window DP,
// as before path costs, and filtered by store_row with -k on the refined alignment's seed
// differences (realigned_seed_diffs), as a path row is.
static void resolve_one(aln_meth_slot_t *x, const aln_meth_candidate_t &candidate, const ubyte_t *query,
                        int64_t site, int n_ins, int n_del, bool bounded)
{
    aln_meth_group_t *g = x->grp;
    // Realigns the window (band_limit as aln_meth_realign_window takes it) into a fresh o, with
    // fits whether its counts fit a record; false when the result misses its site.
    aln_meth_occ_t o;
    bool fits = false;
    // The accounting reads the same window the refinement fetched (same window, contig and site).
    std::vector<uint8_t> &win = x->win;
    auto evaluate = [&](int band_limit) {
        o = aln_meth_occ_t();
        o.rid = candidate.rid; o.hyp = candidate.hyp; o.strand = candidate.strand; o.ks_site = site;
        const auto status = aln_meth_realign_window(*g->ref, *g->mo, candidate, query, x->len,
                                                   n_ins, n_del, &o.alignment, site, &win, band_limit);
        // Invalid/resource/empty normalized alignments must never be silently omitted competitors.
        if (status != aln_meth_eval_status::ok) {
            fprintf(stderr, "ERROR: --meth cannot evaluate a generated candidate window; stopping\n");
            exit(1);
        }
        if (site >= 0) { // --known-snvs: a site the alignment does not cover leaves it as the reference's
            o.alt = ks_site_rel(g->ref->known_snvs, g->ref->bns, candidate.rid, o.alignment.rb, site);
            if (aln_site_key_pos(site) < o.alignment.rb || aln_site_key_pos(site) >= o.alignment.re || !o.alt) return false;
        }
        fits = account_alignment(g->mo, g->opt, win, query, x->len, &o);
        return true;
    };
    if (!evaluate(-1)) return;
    // A bounded window whose best-scoring alignment breaks the read's limits (within_read_limits)
    // is realigned once more with its indels held to the window's own extent (n_ins, n_del:
    // ungapped for a window of the read's length); store_row keeps it only if that alignment is
    // within the limits.
    if (bounded && fits && !within_read_limits(x, o)) {
        const int narrow = std::max(n_ins, n_del);
        if (o.alignment.band > narrow && !evaluate(narrow)) return;
    }
    if (!fits) { // counts past a record's fields
        ++x->res->n_unrepresentable;
        x->unrep_cost = std::min(x->unrep_cost, o.cost);
        return;
    }
    o.pos = o.alignment.rb;
    int seed_mirror = 0;
    const int seed_diffs = realigned_seed_diffs(x, o, win, query, &seed_mirror);
    store_row(x, o, seed_diffs, bounded, seed_mirror);
}
static inline int pend_score(const aln_meth_slot_t *x, const aln_meth_pend_t &h)
{
    const gap_opt_t *o = x->grp->opt;
    return (int)((int64_t)o->s_mm * h.e.n_mm + (int64_t)o->s_gapo * h.e.n_gapo + (int64_t)o->s_gape * h.e.n_gape);
}
// A slot's place in aln_meth_flush_parked's plan (g->flush_plan): the slot and its next entry.
struct flush_cursor_t { int slot; size_t at; };
// Resolve a flush's pending hits in the order they were found, rows k..l in turn, up to limit
// lookups in all (the ordinary flush, and a doomed certificate read's bind). An interval already
// resolved (reached again along a path with other gaps) reuses its SA rows: it costs no lookups.
// A hit left short of its rows marks the read incomplete (ALN_METH_BIND_BEST). With a plan cursor,
// a hit whose rows the plan looked up (same hit, same count) copies them; any other hit looks its
// rows up here. The plan only caches SA values, each of which depends on its row alone: the count,
// the lookups charged and every stop are decided here as without it.
static void resolve_in_order(aln_meth_group_t *g, aln_meth_slot_t &x, int64_t limit, flush_cursor_t *plan = nullptr)
{
    for (size_t j = 0; j < x.pend.size(); ++j) {
        const aln_meth_pend_t &h = x.pend[j];
        if (x.stop) break;
        const bwtint_t width = h.l - h.k + 1;
        size_t pos;
        const int32_t c = x.sa_ix.find(aln_meth_kl_key_t{h.k, h.l}, &pos);
        if (c >= 0) {
            const size_t off = x.sa_ix.val[c];
            resolve_rows(&x, h, x.sa_rows.data() + off, width, meth_stop_any_t());
            continue;
        }
        const int64_t remaining = limit - x.res->n_lookups;
        const int n = (int)std::min<uint64_t>(width, (uint64_t)std::max<int64_t>(0, remaining));
        const size_t off = x.sa_rows.size();
        x.sa_rows.resize(off + n);
        bwtint_t *rows = x.sa_rows.data() + off;
        const aln_meth_group_t::flush_plan_t *e = nullptr;
        if (plan) {
            const auto &fp = g->flush_plan;
            while (plan->at < fp.size() && fp[plan->at].slot == plan->slot && fp[plan->at].hit < j) ++plan->at;
            if (plan->at < fp.size() && fp[plan->at].slot == plan->slot && fp[plan->at].hit == j && fp[plan->at].n == n)
                e = &fp[plan->at++];
        }
        if (e) {
            std::copy_n(g->flush_rows.data() + e->off, n, rows);
            ++g->flush_plan_hits;
        } else { // no plan, or not as planned (or no rows): look them up here
            for (int k = 0; k < n; ++k) rows[k] = h.k + k;
            bwt_sa_batch(g->bwt, rows, n, rows);
        }
        // Every SA value in the batch, even past a CIGAR stop below. Rows the flush's plan looked up
        // for hits this loop never reaches (a CIGAR stop on an earlier hit) are not counted.
        x.res->n_lookups += n;
        if ((bwtint_t)n == width) x.sa_ix.insert(aln_meth_kl_key_t{h.k, h.l}, off);
        resolve_rows(&x, h, x.sa_rows.data() + off, n, meth_stop_any_t());
        // A CIGAR stop on this interval's looked-up rows is final: keep it over the lookup
        // stop, which aln_meth_slot_finish lifts to resolve the ALT-window candidates.
        if ((bwtint_t)n < width) {
            x.res->flags |= ALN_METH_BIND_BEST;
            if (!x.stop) x.stop = ALN_METH_STOP_LOOKUP;
        }
    }
}
// Intervals wider than this are verified in a pseudo-random order, so that a certificate can end
// them early on a sample that does not favour either end of the interval.
enum { ALN_METH_WIDE = 256 };
// The order flush_cert verifies a flush's pending hits in: by converted score, narrow intervals first.
static bool verified_before(const aln_meth_slot_t *x, const aln_meth_pend_t &a, const aln_meth_pend_t &b)
{
    const int sa = pend_score(x, a), sb = pend_score(x, b);
    return sa != sb ? sa < sb : a.l - a.k < b.l - b.k;
}
/* For a read whose best stratum is closed: its retained worse loci (c.worse) plus the rows flush_cert
 * can still verify in this flush that could add one each, capped once ALN_METH_CROWDED is reached.
 * Only a row scoring at most best + s_mm (c.cut) can add a worse locus. The hits are walked in the
 * loop's own order (verified_before) under its lookup rules: a cached interval's rows cost no
 * lookups, nor does a fresh interval reached again once its first visit has cached it whole; the
 * first fresh interval that what is left of the cap cannot finish contributes the rows that remain
 * and ends the walk, since the lookup stop skips every later hit, cached or not. CIGAR stops are not
 * modelled, so this is an upper bound. */
static uint64_t crowded_reach(const aln_meth_slot_t &x, const aln_meth_cert_counts_t &c, int64_t cap)
{
    static thread_local std::vector<const aln_meth_pend_t *> walk;
    static thread_local aln_flat_index_t<aln_meth_kl_key_t> fetched;
    walk.clear(); fetched.clear();
    for (const auto &h : x.pend)
        if (pend_score(&x, h) <= c.cut) walk.push_back(&h);
    std::stable_sort(walk.begin(), walk.end(),
                     [&](const aln_meth_pend_t *a, const aln_meth_pend_t *b) { return verified_before(&x, *a, *b); });
    uint64_t left = (uint64_t)std::max<int64_t>(0, cap - x.res->n_lookups), reach = c.worse;
    for (const aln_meth_pend_t *h : walk) {
        if (reach >= ALN_METH_CROWDED) break;
        const uint64_t width = h->l - h->k + 1;
        const aln_meth_kl_key_t kl{h->k, h->l};
        size_t pos;
        if (x.sa_ix.find(kl, &pos) >= 0 || fetched.find(kl, &pos) >= 0) {
            reach += width;
        } else if (width <= left) {
            left -= width;
            reach += width;
            fetched.insert(kl, 0);
        } else {
            reach += left;
            break;
        }
    }
    return reach;
}
/* A flush of a certificate read (aln_meth_slot_t::cert): its hits are verified in order of
 * converted score, narrow intervals first, wide ones in a pseudo-random order seeded from the
 * read, ALN_METH_CHUNK rows at a time, checking the certificates (cert_kind) after each chunk; rows
 * of an interval already resolved go in the same chunks at no lookup cost. Every row of a lower
 * score was verified at an earlier flush (one runs at each score boundary). The lookup budget is
 * aln_meth_cert_cap: --meth-cert-budget when given, otherwise the ordinary one, p_best + p_second.
 * A read is incomplete if it leaves a required interval unfinished without a certificate. */
static void flush_cert(aln_meth_group_t *g, aln_meth_slot_t &x)
{
    // A read that no certificate can end within the cap is doomed; bind it as the ordinary path
    // does (aln_meth_flush_parked): ALN_METH_BIND_ROWS more lookups, in the order they were found,
    // for a best-known placement, then the read ends incomplete. Rows cost at least their
    // interval's converted score.
    const int64_t cap = aln_meth_cert_cap(g->mo);
    if (!x.stop && !x.pend.empty()) {
        int s0 = INT_MAX;
        for (const auto &h : x.pend) s0 = std::min(s0, pend_score(&x, h));
        int64_t bound = -1; // the pending intervals scoring at most bound must all be verified
        // A read already flagged incomplete by -m is never certified (aln_meth_certify): it completes
        // only by verifying every pending row. (A CIGAR storage failure also stops the read.)
        if (x.res->flags) bound = INT64_MAX;
        // Open (B >= s0, or no best): the best stays at least s0, so no certificate fires (cert_kind
        // needs B < s) before every row scoring s0 is verified. Rows above s0 are not required: a
        // score-s0 row could still lower the best below them.
        else if (x.best >= s0) bound = s0;
        else {
            // Closed (B < s0): no row can cost B, so the best set and its counts are final. The
            // boundary at s0 has already checked repeat and saturated on these final counts (a
            // flush without one, as in unit tests, checks them here). Only a crowded certificate can
            // still become true, as worse loci up to best + s_mm accrue. Without it the read
            // completes only by verifying every pending row.
            const auto &c = cert_counts(&x);
            // Short of ALN_METH_CROWDED retained worse loci even counting every row this flush can
            // still verify (crowded_reach), the crowded certificate cannot be reached.
            const bool may_crowd = c.c1 == 1 && c.only_mm != x.max_diff && s0 <= c.cut && !unrep_competes(&x) &&
                                   crowded_reach(x, c, cap) >= ALN_METH_CROWDED;
            if (!cert_kind(&x, s0) && !may_crowd) bound = INT64_MAX;
        }
        if (bound >= 0) {
            static thread_local std::vector<std::pair<bwtint_t, bwtint_t>> need;
            need.clear();
            for (const auto &h : x.pend) {
                if (pend_score(&x, h) > bound) continue;
                size_t pos;
                if (x.sa_ix.find(aln_meth_kl_key_t{h.k, h.l}, &pos) < 0) need.emplace_back(h.k, h.l);
            }
            std::sort(need.begin(), need.end());
            need.erase(std::unique(need.begin(), need.end()), need.end());
            const uint64_t left = (uint64_t)std::max<int64_t>(0, cap - x.res->n_lookups);
            uint64_t width = 0;
            for (const auto &kl : need) {
                width += kl.second - kl.first + 1;
                if (width > left) break; // enough to decide; no overflow
            }
            if (width > left) {
                x.ivs.insert(x.ivs.end(), x.pend.begin(), x.pend.end());
                resolve_in_order(g, x, std::min<int64_t>(cap, x.res->n_lookups + ALN_METH_BIND_ROWS));
                x.res->flags |= ALN_METH_BIND_BEST;
                if (!x.stop) x.stop = ALN_METH_STOP_LOOKUP;
                return;
            }
        }
    }
    // crowded_reach (above) mirrors this loop's order and lookup rules; keep the two in step.
    std::stable_sort(x.pend.begin(), x.pend.end(),
                     [&](const aln_meth_pend_t &a, const aln_meth_pend_t &b) { return verified_before(&x, a, b); });
    for (const auto &h : x.pend) {
        x.ivs.push_back(h);
        if (x.stop) continue;
        const int s = pend_score(&x, h);
        const bwtint_t width = h.l - h.k + 1;
        size_t pos;
        const int32_t c = x.sa_ix.find(aln_meth_kl_key_t{h.k, h.l}, &pos);
        if (c >= 0) { // rows of an interval already resolved: no lookups, but the same chunks
            const size_t off = x.sa_ix.val[c];
            for (bwtint_t done = 0; done < width && !(x.res->flags & ALN_METH_BIND_CIGAR);) {
                const bwtint_t end = std::min<bwtint_t>(width, done + ALN_METH_CHUNK);
                resolve_rows(&x, h, x.sa_rows.data() + off + done, end - done, meth_stop_cigar_t());
                done = end; // past a CIGAR stop the loop ends after this chunk's certify, as row by row
                if (aln_meth_certify(&x, s)) break;
            }
            continue;
        }
        // row t of the order: k + t, or k + (a t + b) mod width with gcd(a, width) = 1
        bwtint_t a = 1, b = 0;
        if (width > ALN_METH_WIDE) {
            a = 1 + splitmix64(&x.perm_rng) % (width - 1);
            auto gcd = [](bwtint_t u, bwtint_t v) { while (v) { const bwtint_t t = u % v; u = v; v = t; } return u; };
            while (gcd(a, width) != 1) a = a + 1 == width ? 1 : a + 1;
            b = splitmix64(&x.perm_rng) % width;
        }
        const size_t off = x.sa_rows.size();
        const bool wide = width > ALN_METH_WIDE;
        bwtint_t done = 0, r = b; // r = (a t + b) mod width at t = done, stepped by a (a < width)
        bool certified = false;
        while (done < width && !(x.res->flags & ALN_METH_BIND_CIGAR)) {
            const int64_t left = cap - x.res->n_lookups;
            if (left <= 0) break;
            const int n = (int)std::min<uint64_t>(std::min<uint64_t>(width - done, ALN_METH_CHUNK), (uint64_t)left);
            const size_t at = x.sa_rows.size();
            x.sa_rows.resize(at + n);
            bwtint_t *rows = x.sa_rows.data() + at;
            if (wide)
                for (int k = 0; k < n; ++k) {
                    rows[k] = h.k + r;
                    r += a;
                    if (r >= width) r -= width;
                }
            else
                for (int k = 0; k < n; ++k) rows[k] = h.k + done + k;
            bwt_sa_batch(g->bwt, rows, n, rows);
            x.res->n_lookups += n; // every SA value in the batch, even past a CIGAR stop below
            if (wide) { // counted as n_lookups is: once its first rows are looked up, then per batch
                x.res->n_wide += done == 0;
                x.res->n_wide_rows += n;
            }
            resolve_rows(&x, h, x.sa_rows.data() + at, n, meth_stop_cigar_t());
            done += n;
            if (aln_meth_certify(&x, s)) { certified = x.stop == ALN_METH_STOP_CERT; break; }
        }
        if (wide) {
            x.res->n_wide_cert += certified && done < width;
            // a CIGAR stop in the last batch looked up every row but did not verify them all
            x.res->n_wide_done += done == width && !(x.res->flags & ALN_METH_BIND_CIGAR);
        }
        if (done == width) x.sa_ix.insert(aln_meth_kl_key_t{h.k, h.l}, off);
        else if (!certified) { // out of budget, or a CIGAR stop (which is final: keep it)
            x.res->flags |= ALN_METH_BIND_BEST;
            if (!x.stop) x.stop = ALN_METH_STOP_LOOKUP;
        }
    }
}
// The ALT-window generator's flush bound (its budget or CIGAR cap): its rows are complete only below
// the lowest converted score of the hits that flush held.
static __attribute__((noinline, cold)) void meth_gen_bound(aln_meth_slot_t *x)
{
    for (const auto &h : x->pend) x->res->horizon = std::min<int64_t>(x->res->horizon, pend_score(x, h));
}
// The fresh intervals of parked slot x's flush (pending hits not yet resolved, each (k, l) once,
// sorted) and its lookup limit (budget: the read's lookup budget). A flush whose pending rows exceed
// what is left of the budget binds it: the read ends incomplete (ALN_METH_BIND_BEST) whatever those
// rows resolve to, keeping only a MAPQ-0 best-known placement. Resolve just ALN_METH_BIND_ROWS more
// rows for that placement rather than the rest of the budget. Earlier flushes are unchanged, so the
// same reads end incomplete. An interval already resolved (reached again along a path with other
// gaps) reuses its SA rows: it costs no lookups, so it does not count toward the budget. Two paths
// can reach one uncached interval in the same flush: its rows are looked up once, so they count once.
// plan_flush computes it once per planned slot and caches it in g->flush_limits for the flush; the
// flush computes it here only for a slot the plan skipped.
static int64_t flush_limit(const aln_meth_slot_t &x, int64_t budget,
                           const std::vector<std::pair<bwtint_t, bwtint_t>> **fresh_out = nullptr)
{
    static thread_local std::vector<std::pair<bwtint_t, bwtint_t>> fresh;
    fresh.clear();
    for (const auto &h : x.pend) {
        size_t pos;
        if (x.sa_ix.find(aln_meth_kl_key_t{h.k, h.l}, &pos) < 0) fresh.emplace_back(h.k, h.l);
    }
    std::sort(fresh.begin(), fresh.end());
    fresh.erase(std::unique(fresh.begin(), fresh.end()), fresh.end());
    if (fresh_out) *fresh_out = &fresh;
    int64_t pending = 0;
    for (const auto &kl : fresh) pending += (int64_t)(kl.second - kl.first + 1);
    return pending > budget - x.res->n_lookups ? std::min<int64_t>(budget, x.res->n_lookups + ALN_METH_BIND_ROWS) : budget;
}
// Test hook: 0 leaves aln_meth_flush_parked's plan empty, so every hit looks its rows up itself.
int aln_meth_flush_plan_enable = 1;
// The rows parked slot i's flush will look up, hit by hit, as resolve_in_order decides them (a hit
// whose interval is resolved by then needs none), appended to g->flush_rows and g->flush_plan. It
// cannot foresee a CIGAR stop part way: rows planned past one are looked up but never reached, so
// never counted (resolve_in_order checks each hit against the plan).
static void plan_flush(aln_meth_group_t *g, int i, int64_t budget)
{
    const aln_meth_slot_t &x = g->slot[i];
    if (x.stop) return;
    const std::vector<std::pair<bwtint_t, bwtint_t>> *fresh = nullptr;
    const int64_t limit = flush_limit(x, budget, &fresh);
    g->flush_limits[i] = limit;
    // planned[t]: fresh interval t is looked up in full earlier in this flush, so resolve_in_order
    // finds it in sa_ix by then. An interval outside fresh is in sa_ix already. Every hit planned
    // before the current one has all its rows: the plan ends at the first hit left short.
    static thread_local std::vector<uint8_t> planned;
    planned.assign(fresh->size(), 0);
    int64_t lookups = x.res->n_lookups;
    for (size_t j = 0; j < x.pend.size(); ++j) {
        const aln_meth_pend_t &h = x.pend[j];
        const auto it = std::lower_bound(fresh->begin(), fresh->end(), std::make_pair(h.k, h.l));
        if (it == fresh->end() || *it != std::make_pair(h.k, h.l)) continue; // resolved before this flush
        uint8_t &done = planned[it - fresh->begin()];
        if (done) continue;
        done = 1;
        const bwtint_t width = h.l - h.k + 1;
        const int n = (int)std::min<uint64_t>(width, (uint64_t)std::max<int64_t>(0, limit - lookups));
        if (n > 0) {
            g->flush_plan.push_back({i, j, g->flush_rows.size(), n});
            for (int k = 0; k < n; ++k) g->flush_rows.push_back(h.k + k);
        }
        lookups += n;
        if ((bwtint_t)n < width) break;
    }
}
void aln_meth_flush_parked(aln_meth_group_t *g)
{
    const int64_t budget = g->probe ? (int64_t)ALN_METH_PROBE_ROWS : std::max<int64_t>(0, (int64_t)g->mo->p_best + g->mo->p_second);
    if (budget > 65536) { fprintf(stderr, "ERROR: --meth lookup budget exceeds 65536 rows per read\n"); exit(1); }
    // The SA rows of every parked slot's hits are looked up in one batch first, so that slots whose
    // flush holds a row or two (a unique read) overlap their walks. Certificate slots are not planned:
    // which of their hits are visited, and so their perm_rng draws, depends on the certificates their
    // earlier chunks fire. Rows are scored, and lookups counted, slot by slot and hit by hit as before.
    g->flush_rows.clear();
    g->flush_plan.clear();
    g->flush_limits.assign(g->n_slots, -1);
    if (aln_meth_flush_plan_enable)
        for (int i = 0; i < g->n_slots; ++i)
            if (g->cores[i].state == GAP_SLOT_PARKED && !g->slot[i].cert) plan_flush(g, i, budget);
    if (!g->flush_rows.empty()) bwt_sa_batch(g->bwt, g->flush_rows.data(), (int64_t)g->flush_rows.size(), g->flush_rows.data());
    size_t plan = 0;
    for (int i = 0; i < g->n_slots; ++i) {
        if (g->cores[i].state != GAP_SLOT_PARKED) continue;
        aln_meth_slot_t &x = g->slot[i];
        // a proven read has no pending row: it is no flush (n_flushes, flushed), only the search's end
        if (x.stop == ALN_METH_STOP_PROVEN) { g->cores[i].state = GAP_SLOT_SEARCH; continue; }
        ++x.res->n_flushes;
        x.flushed = 1;
        if (x.cert) {
            flush_cert(g, x);
            x.pend.clear();
            g->cores[i].state = GAP_SLOT_SEARCH;
            continue;
        }
        while (plan < g->flush_plan.size() && g->flush_plan[plan].slot < i) ++plan; // hits never reached
        flush_cursor_t cur{i, plan};
        // The limit plan_flush cached is the one flush_limit would give now: it depends only on this
        // slot's pending hits, sa_ix and n_lookups, which the batched SA lookup leaves unchanged, and
        // resolving slots j < i touches only their own state. A stopped slot resolves nothing
        // (resolve_in_order ends at once), so its limit is never read.
        const int64_t limit = x.stop ? 0 : g->flush_limits[i] >= 0 ? g->flush_limits[i] : flush_limit(x, budget);
        resolve_in_order(g, x, limit, &cur);
        plan = cur.at;
        if (x.gen && x.res->flags) meth_gen_bound(&x);
        x.pend.clear();
        g->cores[i].state = GAP_SLOT_SEARCH;
    }
    g->n_parked = 0;
}
// The reservoir draw among the best-cost loci (the fewest-conversion ones once conversions
// displaced an equal-cost locus); -1 when there are none. One body for the search's occ and a
// finished read's hits, so a duplicate copy's draw over hits matches the search's draw.
template <class Locus>
static int draw_main(const std::vector<Locus> &loci, int n_conv_moved, uint64_t rng)
{
    int64_t best = INT64_MAX;
    for (const auto &o : loci) best = std::min<int64_t>(best, o.cost);
    int fewest = INT_MAX;
    if (n_conv_moved)
        for (const auto &o : loci) if (o.cost == best) fewest = std::min(fewest, (int)o.n_conv);
    int held = -1, count = 0;
    for (int i = 0; i < (int)loci.size(); ++i) {
        if (loci[i].cost != best || (n_conv_moved && loci[i].n_conv != fewest)) continue;
        ++count;
        if (count == 1 || (splitmix64(&rng) % (uint64_t)count) == 0) held = i;
    }
    return held;
}
// --meth-mapq conversion-blind: collapsed scoring's order of a read's loci (slot_finish's sort).
static bool blind_collapsed_order(const aln_meth_blind_row_t &a, const aln_meth_blind_row_t &b)
{
    return std::make_tuple(a.rid, a.hyp, a.strand, a.pos) < std::make_tuple(b.rid, b.hyp, b.strand, b.pos);
}
// --meth-mapq conversion-blind: the index of the main hit collapsed scoring draws among the n
// mirror-free best loci (in blind_collapsed_order): draw_main over them with the same seed.
// collapsed draws over all its loci in that order, but only a best-cost locus takes a draw, and
// conversion-blind is EM-seq only (no TAPS conversion tie-break). The draw reads only how many
// loci there are, not the loci. -1 when there are none.
static int blind_draw(size_t n, uint64_t rng)
{
    int held = -1;
    for (int i = 0; i < (int)n; ++i) // draw_main's loop over loci that all take a draw
        if (i == 0 || (splitmix64(&rng) % (uint64_t)(i + 1)) == 0) held = i;
    return held;
}
// Kept out of line: its one caller is slot_finish, which the search kernel inlines, and LTO
// inlining it there changed the kernel's code (clang 19).
__attribute__((noinline)) void aln_meth_redraw(aln_meth_read_t *res, uint64_t rng)
{
    if (res->main < 0) return;
    res->main = draw_main(res->occ, res->n_conv_moved, rng);
}
// Whether aln_meth_trim cuts a read with n loci to its main hit. A crowded or saturated certificate
// can leave worse loci unverified, so its XA could only be partial: it is omitted.
static bool partial_xa(const aln_meth_read_t *res)
{
    return res->cert == ALN_METH_CERT_SATURATED || res->cert == ALN_METH_CERT_CROWDED;
}
static bool trims(const aln_meth_read_t *res, size_t n, int max_xa_hits)
{
    return res->flags || partial_xa(res) || (int64_t)n > (int64_t)max_xa_hits + 1;
}
// Packs a locus into a hit; a CIGAR of more than one operation goes to the cig table.
static aln_meth_hit_t meth_hit(const aln_meth_occ_t &o, std::vector<uint32_t> &cig)
{
    const std::vector<uint32_t> &c = o.alignment.cigar;
    const int64_t span = o.alignment.re - o.alignment.rb;
    // pos is the alignment's start, so pos + span is its end (cap rescue's anchor bounds).
    if ((!c.empty() && o.alignment.rb != (int64_t)o.pos) ||
        span < INT32_MIN || span > INT32_MAX || o.cost < 0 || o.cost > INT_MAX ||
        o.n_mm < 0 || o.n_mm > 255 || o.n_gapo < 0 || o.n_gapo > 255 || o.n_gape < 0 || o.n_gape > 255 ||
        cig.size() > UINT32_MAX - c.size()) {
        fprintf(stderr, "ERROR: --meth locus does not fit its stored record\n"); exit(1);
    }
    aln_meth_hit_t h;
    h.pos = o.pos; h.span = (int32_t)span; h.cost = (int32_t)o.cost; h.rid = o.rid; h.n_conv = o.n_conv;
    h.n_cig = (uint32_t)c.size();
    if (c.size() == 1) h.cig = c[0];
    else if (c.size() > 1) { h.cig = (uint32_t)cig.size(); cig.insert(cig.end(), c.begin(), c.end()); }
    else h.cig = 0; // no CIGAR: no table offset to go stale
    h.strand = (uint8_t)o.strand; h.hyp = (uint8_t)o.hyp;
    h.n_mm = (uint8_t)o.n_mm; h.n_gapo = (uint8_t)o.n_gapo; h.n_gape = (uint8_t)o.n_gape;
    h.alt = (uint8_t)o.alt; // ks_site_rel's index, relative to h.pos == o.alignment.rb
    h.n_mirror = (uint8_t)o.n_mirror; // <= n_mm <= 255
    return h;
}
void aln_meth_store_loci(aln_meth_read_t *res)
{
    if (res->occ.empty()) return;
    xassert(res->hits.empty() && res->cig.empty(), "--meth loci stored twice"); // main indexes occ, then hits
    size_t n_cig = 0;
    for (const auto &o : res->occ) if (o.alignment.cigar.size() > 1) n_cig += o.alignment.cigar.size();
    res->hits.reserve(res->occ.size());
    res->cig.reserve(n_cig);
    for (const auto &o : res->occ) res->hits.push_back(meth_hit(o, res->cig));
    std::vector<aln_meth_occ_t>().swap(res->occ);
}
// Finishes a read whose main hit is drawn: stores its loci as hits and frees what only the search
// used (occ: raw_cigar, the counts and alignment fields no reader of a finished read uses). An
// incomplete read (flags != 0) is never paired or mate-rescued, never anchors cap rescue (which
// reads only its main hit's cost, as a bound) and reports no X0/X1/XA, so it keeps only its
// best-cost loci, in their order: a redraw of a duplicate copy ranges over the same loci, and
// c1/c2 still count every retained locus. Repeating it is a no-op. Kept out of line: one body
// shared by both callers.
static __attribute__((noinline)) void meth_release_finished(aln_meth_read_t *res)
{
    if (res->main < 0 || res->occ.empty()) return;
    if (res->flags) {
        const int64_t best = res->occ[res->main].cost;
        size_t n = 0;
        for (size_t i = 0; i < res->occ.size(); ++i) {
            if (res->occ[i].cost > best) continue;
            if ((int64_t)i == res->main) res->main = (int)n;
            if (n != i) res->occ[n] = std::move(res->occ[i]);
            ++n;
        }
        res->occ.resize(n);
    }
    // Free the search-only raw CIGARs first, so they are not held alongside the packed hits.
    for (auto &o : res->occ) std::vector<uint32_t>().swap(o.alignment.raw_cigar);
    aln_meth_store_loci(res);
}
void aln_meth_trim(aln_meth_read_t *res, int max_xa_hits)
{
    if (res->main < 0) return;
    // A read not yet stored stores only its main locus. That locus has the best cost, so an
    // incomplete read's best-cost filter keeps it.
    if (!res->occ.empty() && trims(res, res->occ.size(), max_xa_hits)) {
        aln_meth_occ_t main = std::move(res->occ[res->main]);
        res->occ.clear(); res->occ.push_back(std::move(main)); res->main = 0;
    }
    meth_release_finished(res);
    // A stored read (a duplicate copy, after its draw) trims its hits.
    if (res->hits.size() > 1 && trims(res, res->hits.size(), max_xa_hits)) {
        aln_meth_hit_t main = res->hits[res->main];
        std::vector<uint32_t> cig;
        if (main.n_cig > 1) {
            const uint32_t *c = aln_meth_hit_cigar(*res, main);
            cig.assign(c, c + main.n_cig);
            main.cig = 0;
        }
        res->cig.swap(cig);
        std::vector<aln_meth_hit_t>(1, main).swap(res->hits); res->main = 0;
    }
}
// aln_meth_redraw's draw over a finished read's hits (draw_main is shared).
void aln_meth_redraw_hits(aln_meth_read_t *res, uint64_t rng)
{
    if (res->main < 0) return;
    res->main = draw_main(res->hits, res->n_conv_moved, rng);
}
void aln_meth_copy_dup(aln_meth_read_t *dst, aln_meth_read_t *src, uint64_t rng, int keep_all, int max_xa_hits,
                       int64_t ord)
{
    // src is finished: its loci are stored as hits (has_copy kept them all for these draws).
    xassert(src->main < 0 || src->occ.empty(), "--meth duplicate copied before its loci were stored");
    // Copy every field except the packed loci: src's are set aside, then restored. In particular,
    // generator genomic_rows and their owned paths copy normally, just like mirror_rows.
    std::vector<aln_meth_hit_t> hits, copied;
    std::vector<uint32_t> cig, copied_cig;
    std::vector<aln_meth_blind_row_t> ties; // a copy keeps only the locus it draws (blind_pick)
    std::vector<aln_meth_read_t::copy_draw_t> draws; // read below, never copied to a copy
    hits.swap(src->hits); cig.swap(src->cig); ties.swap(src->blind_ties); draws.swap(src->copy_draw);
    *dst = *src;
    src->hits.swap(hits); src->cig.swap(cig); src->blind_ties.swap(ties); src->copy_draw.swap(draws);
    // a copy ran no search: the work counters (aln_meth_report) stay with its first copy
    dst->n_lookups = dst->n_wrong_copy = dst->n_rescored = dst->n_flushes = dst->n_unrepresentable = 0;
    dst->n_wide = dst->n_wide_rows = dst->n_wide_cert = dst->n_wide_done = 0;
    dst->n_over_diff = dst->n_over_seed = 0;
    dst->audit = 0;
    if (src->main >= 0) {
        // A repeat certificate's copy takes the draw its first copy's search made for it. copy_draw
        // is in ascending ordinal (the copies' order) and hits in (rid, hyp, strand, pos) order
        // (aln_meth_slot_finish sorts the loci), so both are binary searches.
        int placed = -1;
        const auto &cd = src->copy_draw;
        const auto d = std::lower_bound(cd.begin(), cd.end(), ord,
                                        [](const aln_meth_read_t::copy_draw_t &a, int64_t o) { return a.ord < o; });
        if (d != cd.end() && d->ord == ord) {
            auto key = [](const aln_meth_hit_t &x) { return std::make_tuple(x.rid, (int)x.hyp, (int)x.strand, x.pos); };
            const auto want = std::make_tuple(d->rid, d->hyp, d->strand, d->pos);
            const auto h = std::lower_bound(src->hits.begin(), src->hits.end(), want,
                                            [&](const aln_meth_hit_t &x, const decltype(want) &w) { return key(x) < w; });
            if (h != src->hits.end() && key(*h) == want) placed = (int)(h - src->hits.begin());
        }
        dst->main = placed >= 0 ? placed : draw_main(src->hits, src->n_conv_moved, rng);
    }
    dst->blind_main = blind_draw(src->blind_ties.size(), rng); // its own draw, as the main hit's
    if (dst->blind_main >= 0) dst->blind_pick = src->blind_ties[dst->blind_main];
    if (src->main >= 0 && !keep_all && trims(src, src->hits.size(), max_xa_hits)) {
        // Copy only the drawn primary, not the representative's whole locus list.
        aln_meth_hit_t main = src->hits[dst->main];
        if (main.n_cig > 1) {
            const uint32_t *c = aln_meth_hit_cigar(*src, main);
            copied_cig.assign(c, c + main.n_cig);
            main.cig = 0;
        }
        copied.push_back(main);
        dst->main = 0;
    } else { copied = src->hits; copied_cig = src->cig; }
    // Fresh vectors: dst's old buffers are freed.
    dst->hits.swap(copied); dst->cig.swap(copied_cig);
}
// The out-of-line tail of aln_meth_slot_finish. keep 0, and STRATA on an incomplete read (pairing
// never reads it past its main hit): trim. STRATA on a complete read, and COPIES (copies redraw
// over the ties; aln_meth_search_batch trims after drawing them): release only.
// Keep this work here, not in slot_finish or aln_meth_redraw: slot_finish is inlined into the
// search kernel, and under LTO a change to either altered the kernel's search-loop code
// (clang 19, x86 and arm64).
static __attribute__((noinline)) void meth_slot_finish_tail(aln_meth_read_t *res, int keep, int max_xa_hits)
{
    if (!keep || (keep == ALN_METH_KEEP_STRATA && res->flags)) aln_meth_trim(res, max_xa_hits);
    else meth_release_finished(res);
}
// --meth-mapq conversion-blind: locus o at row o (its lowest mirror-free row), named pos.
static aln_meth_blind_row_t blind_row(const aln_meth_occ_t &o, bwtint_t pos, int s_mm)
{
    aln_meth_blind_row_t row = aln_meth_blind_row_t();
    xassert(o.alignment.re - o.alignment.rb <= ALN_MAX_READ_LEN, "--meth-mapq locus spans more than a row holds");
    row.pos = pos; row.span = (uint16_t)(o.alignment.re - o.alignment.rb);
    row.cost = (int32_t)mirror_free_cost(o.cost, s_mm, o.n_mirror);
    row.rid = o.rid; row.strand = (uint8_t)o.strand; row.hyp = (uint8_t)o.hyp; row.alt = (uint8_t)o.alt;
    row.n_mm = (uint8_t)(o.n_mm - o.n_mirror);
    row.n_gapo = (uint8_t)o.n_gapo; row.n_gape = (uint8_t)o.n_gape;
    return row;
}
/* The ALT-window source must cover the full retained cost window, genomic or mirror-free.
 * Preloaded candidates can remain at or beyond a later -R stop, so that stop cannot reduce the
 * source's required horizon. A horizon h guarantees rows only below h, not at h. */
static int64_t meth_audit_need(const aln_meth_slot_t *x, int64_t best)
{
    return best + (int64_t)x->grp->opt->s_mm;
}
// --meth-mapq conversion-blind: the strata with the mirror cell freed, over every candidate
// before the stock cut (a locus the cut drops can still tie or beat the main hit once its mirror
// mismatches are free), each locus at its lowest mirror-free row among its occ row and its mirror
// table rows (blind_loci), which also hold the loci whose every row the -n (or -k) limit dropped
// but would keep with the mirror mismatches free. That is the row collapsed scoring keeps there.
// For a path on its source's indexed haplotype, converted FM score is a lower bound on mirror-free
// cost. ALT rows rely on their own ALT-window source, not the main REF-index path score. The source
// horizon audit and blind_note_need account for cuts that may leave needed rows undiscovered.
// Under stock's cuts (cuts) the strata also apply stock's top-2 ceiling on
// mirror-free differences, with each locus at the row a mirror-free run that takes the cuts keeps
// there, so they are stock's selection on mirror-free costs, as collapsed scoring computes it,
// unless the cuts may have pruned a row they need (blind_note_need; blind_incomplete). The loci
// in the strata that are not hits (the genomic finish drops them, on its cost cut, genomic_cut,
// or its difference ceiling, genomic_ceiling, or they are not in occ) are kept as rows for the
// paired-end shadow pairing, and a hit whose row is not its own as blind_alt. Out of line, as
// meth_slot_finish_tail is.
static __attribute__((noinline)) void meth_blind_strata(aln_meth_slot_t *x, aln_meth_read_t *r,
                                                        int64_t genomic_cut, int64_t genomic_ceiling, bool cuts)
{
    const gap_opt_t *opt = x->grp->opt;
    const bool gape = opt->mode & BWA_MODE_GAPE;
    if (r->blind_partial) {
        std::vector<aln_meth_occ_t>().swap(r->mirror_rows);
        x->mf_occ.clear(); x->mf_mirror.clear();
        return;
    }
    // the cuts may have pruned a row these strata need (blind_note_need), or a saturation
    // certificate ended the read before one was resolved (blind_note_cert): the cap is 0. So it is
    // when the search went on past a mirror-free -R stop (mf_stop) and its result is then
    // incomplete (flags): a mirror-free run, complete at its stop, would pair the read, and with
    // this one left out of pairing its mate's cap would not follow that pairing.
    r->blind_incomplete = x->blind_need || (x->mf_stop && r->flags);
    // Each locus once: its row, its occ row (null when only the mirror table holds it), and
    // whether it is a hit. After a mirror-free -R stop (mf_stop) the loci are those of the rows
    // resolved there (mf_occ, mf_mirror), each with its row in occ now (null if none).
    static thread_local std::vector<blind_locus_t> bl;
    static thread_local std::vector<const aln_meth_occ_t *> rows;
    blind_loci(x->mf_stop ? x->mf_occ : r->occ, x->mf_stop ? x->mf_mirror : r->mirror_rows,
               opt->s_mm, opt->mode & BWA_MODE_GAPE, bl, rows);
    auto is_hit = [&](const aln_meth_occ_t *o) {
        return o && o->cost <= genomic_cut && (int64_t)o->n_mm + o->n_gapo + (gape ? o->n_gape : 0) <= genomic_ceiling;
    };
    static thread_local aln_flat_index_t<aln_meth_locus_key_t> now; // mf_stop: occ's loci
    static thread_local std::vector<char> reached;                  // mf_stop: per occ row
    if (x->mf_stop) {
        now.clear();
        for (size_t k = 0; k < r->occ.size(); ++k) {
            const aln_meth_occ_t &o = r->occ[k];
            now.insert(aln_meth_locus_key_t{o.rid, o.hyp, o.strand, o.alignment.rb}, k);
        }
        reached.assign(r->occ.size(), 0);
    }
    struct cand_t { const aln_meth_occ_t *row, *occ; bool hit; };
    static thread_local std::vector<cand_t> cand;
    cand.clear();
    for (const auto &l : bl) {
        const aln_meth_occ_t *occ = l.occ;
        if (x->mf_stop) {
            const aln_meth_occ_t &b = *l.best;
            size_t pos;
            const int32_t at = now.find(aln_meth_locus_key_t{b.rid, b.hyp, b.strand, b.alignment.rb}, &pos);
            occ = at >= 0 ? &r->occ[now.val[at]] : nullptr;
            if (occ) reached[now.val[at]] = 1;
        }
        cand.push_back(cand_t{l.best, occ, is_hit(occ)});
    }
    // mf_stop: a hit at a locus the mirror-free run never reached is not in its selection
    if (x->mf_stop)
        for (size_t k = 0; k < r->occ.size(); ++k) {
            const aln_meth_occ_t &o = r->occ[k];
            if (reached[k] || !is_hit(&o)) continue;
            aln_meth_blind_row_t row = blind_row(o, o.pos, opt->s_mm);
            row.unreached = 1;
            r->blind_alt.push_back(row);
        }
    if (cand.empty()) {
        // --known-snvs: with no locus at all, a window row the ALT-window search left unfound (a
        // finite horizon) could be the mirror-free best (see below)
        if (x->extra && x->extra->horizon != INT64_MAX) r->blind_incomplete = 1;
        return;
    }
    auto mf_diffs = [&](const aln_meth_occ_t &o) {
        return (int64_t)o.n_mm - o.n_mirror + o.n_gapo + (gape ? o.n_gape : 0);
    };
    auto mf = [&](const aln_meth_occ_t &o) { return mirror_free_cost(o.cost, opt->s_mm, o.n_mirror); };
    int64_t best = INT64_MAX;
    for (const auto &e : cand) best = std::min(best, mf(*e.row));
    const int64_t cut = (opt->mode & BWA_MODE_NONSTOP) ? INT64_MAX : best + (int64_t)opt->s_mm;
    // stock's top-2 ceiling on the mirror-free strata: the mirror-free best rows' fewest
    // mirror-free differences + 1, as slot_finish takes it on the genomic rows
    int64_t ceiling = INT64_MAX;
    if (cuts)
        for (const auto &e : cand)
            if (mf(*e.row) == best) ceiling = std::min(ceiling, mf_diffs(*e.row) + 1);
    // A mirror-free run that takes the cuts reaches every row at its best cost before it applies
    // the ceiling, and a row above that cost only within the ceiling: a locus whose lowest
    // mirror-free row is above the best and over the ceiling holds its best row within the
    // ceiling instead (if it has none, the ceiling drops the locus below). After a mirror-free -R
    // stop (mf_stop) that run never applied the ceiling to the search: it resolved every row
    // kept there and keeps each locus at its lowest one, which the ceiling then keeps or drops.
    if (cuts && !x->mf_stop)
        for (size_t k = 0; k < cand.size(); ++k) {
            cand_t &e = cand[k];
            if (mf(*e.row) == best || mf_diffs(*e.row) <= ceiling) continue;
            const blind_locus_t &l = bl[k];
            for (uint32_t j = l.first; j < l.first + l.n; ++j)
                if (mf_diffs(*rows[j]) <= ceiling
                    && (mf_diffs(*e.row) > ceiling || mirror_free_better(*rows[j], *e.row, opt->s_mm, opt->mode & BWA_MODE_GAPE)))
                    e.row = rows[j];
        }
    r->blind_best = best;
    r->blind_cut = cut; r->blind_ceiling = ceiling;
    // The best-cost loci, for the draw of collapsed's main hit (a read that pairs or has
    // duplicate copies). Only the drawn locus is kept, unless the read's copies draw again over
    // them all (blind_ties); the rest are gathered in a per-thread buffer.
    static thread_local std::vector<aln_meth_blind_row_t> ties_buf;
    std::vector<aln_meth_blind_row_t> &ties = x->keep == ALN_METH_KEEP_COPIES ? r->blind_ties : ties_buf;
    ties.clear();
    for (const auto &e : cand) {
        const aln_meth_occ_t &o = *e.row;
        // a hit whose row is not its own (the table can hold a copy of the occ row), keyed as the
        // hit is (aln_meth_blind_view)
        if (e.hit && e.row != e.occ
            && (mirror_free_better(*e.row, *e.occ, opt->s_mm, opt->mode & BWA_MODE_GAPE)
                || mirror_free_better(*e.occ, *e.row, opt->s_mm, opt->mode & BWA_MODE_GAPE)))
            r->blind_alt.push_back(blind_row(o, e.occ->pos, opt->s_mm));
        const int64_t c = mf(o);
        if (c > cut || mf_diffs(o) > ceiling) continue;
        if (c == best) {
            ++r->blind_c1;
            if (x->keep) ties.push_back(blind_row(o, o.alignment.rb, opt->s_mm));
        } else ++r->blind_c2;
        // store_mirror_row and account_alignment bound the cost and counts
        if (!e.hit) r->blind_rows.push_back(blind_row(o, o.alignment.rb, opt->s_mm));
    }
    // --known-snvs: the ALT-window source guarantees rows strictly below its horizon. Preloaded
    // rows can survive a later genomic or mirror-free -R stop, so the strata still need coverage
    // through B_mf + M (every cost under -N). A horizon at or below that leaves the strata unknown,
    // as where the cuts may have pruned a row they need (blind_need): the cap is 0.
    if (x->extra && x->extra->horizon != INT64_MAX) {
        const int64_t need = meth_audit_need(x, best);
        if ((opt->mode & BWA_MODE_NONSTOP) || x->extra->horizon <= need) r->blind_incomplete = 1;
    }
    std::sort(r->blind_rows.begin(), r->blind_rows.end(), blind_collapsed_order);
    r->blind_main = blind_draw(ties.size(), x->rng);
    if (r->blind_main >= 0) {
        // The loci are distinct in blind_collapsed_order (one row per locus), so the drawn index
        // names the same locus whether the ties are sorted or only partitioned around it.
        if (&ties == &r->blind_ties) std::sort(ties.begin(), ties.end(), blind_collapsed_order);
        else std::nth_element(ties.begin(), ties.begin() + r->blind_main, ties.end(), blind_collapsed_order);
        r->blind_pick = ties[r->blind_main];
    }
    // sorted for aln_meth_blind_view's binary search (a pair can hold many hits)
    std::sort(r->blind_alt.begin(), r->blind_alt.end(), [](const aln_meth_blind_row_t &a, const aln_meth_blind_row_t &b) {
        return a.pos != b.pos ? a.pos < b.pos : a.strand < b.strand;
    });
    std::vector<aln_meth_occ_t>().swap(r->mirror_rows);
    x->mf_occ.clear(); x->mf_mirror.clear();
}
// The --meth-mapq gate for meth_blind_strata (x->blind, as store_row's). ALT-window searches keep
// their mirror table's paths, even without genomic loci, for ks_meth_candidates to forward to the
// main search. Only the main search consumes it, including an unmapped end's strata for its mate's
// shadow pairing.
static __attribute__((noinline)) void meth_blind_cap(aln_meth_slot_t *x, aln_meth_read_t *r, int64_t cut,
                                                     int64_t ceiling)
{
    if (x->grp->ref && x->grp->ref->is_window()) return;
    if (x->blind) meth_blind_strata(x, r, cut, ceiling, x->cut);
    else std::vector<aln_meth_occ_t>().swap(r->mirror_rows);
}
/* The row of hit h at SA value sa, scored along h's path and filtered as store_row filters (the
 * reference haplotype: a certificate read has no --known-snvs sites). False for a row that is not a
 * locus (wrong copy, outside its contig, over -n or -k). */
static bool draw_row(aln_meth_slot_t *x, const aln_meth_pend_t &h, bwtint_t sa, aln_meth_occ_t *o)
{
    aln_meth_group_t *g = x->grp;
    const int span = x->len + (int)h.e.n_del - (int)h.e.n_ins;
    const meth_row_loc_t L = locate_row(x, span, sa); // a wrong copy is no locus here: not counted
    if (L.kind != METH_ROW_WINDOW) return false;
    const int hyp = L.hyp, rid = L.rid, strand = L.strand;
    const int64_t rb = L.rb;
    aln_meth_layout_t lay;
    meth_layout(h.gap, h.e.n_gapo, x->len, strand, &lay);
    int seed_mm = 0, seed_mirror = 0; // the genomic filters: mirror mismatches count
    if (layout_span(lay, x->len) != span || span > ALN_MAX_READ_LEN ||
        !score_path(x, lay, rid, hyp, strand, rb, span, -1, o, &seed_mm, &seed_mirror)) return false;
    const bool gape = g->opt->mode & BWA_MODE_GAPE;
    const int seed = seed_mm + (x->job && x->job->seed_width ? seed_gap_diffs(h.gap, h.e.n_gapo, x->job->c.seed_off, gape) : 0);
    if ((int64_t)o->n_mm + o->n_gapo + (gape ? o->n_gape : 0) > x->max_diff) return false;
    return !(x->job && x->job->seed_width && seed > g->opt->max_seed_diff);
}
// The hits a repeat draw picks from (converted score at most the best cost), with their cumulative
// widths: row u of the draw is in the first hit whose cumulative width exceeds it.
// off: where the hit's SA values are in sa_rows (flush_cert caches every fully verified interval,
// and these all are), or -1 to look them up.
struct meth_draw_index_t {
    std::vector<const aln_meth_pend_t *> hit;
    std::vector<uint64_t> end;
    std::vector<int64_t> off;
};
static void meth_draw_index(const aln_meth_slot_t *x, meth_draw_index_t *ix)
{
    uint64_t total = 0;
    for (const auto &h : x->ivs)
        if (pend_score(x, h) <= x->best) {
            total += h.l - h.k + 1; ix->hit.push_back(&h); ix->end.push_back(total);
            size_t pos;
            const int32_t c = x->sa_ix.find(aln_meth_kl_key_t{h.k, h.l}, &pos);
            ix->off.push_back(c >= 0 ? (int64_t)x->sa_ix.val[c] : -1);
        }
}
/* A repeat certificate's primary: a row drawn uniformly from every hit whose converted score is at
 * most the best cost B (the best stratum is complete, so these hold every row that can cost B, all
 * of them verified), weighted by width, and accepted when it is a best-cost locus (under the
 * TAPS/5base tie-break, one with at most the fewest conversions verified). Expected draws: one
 * over the best rows' share of those hits. Gives up after 256 draws (the caller then draws among
 * the verified best loci). rng: the read's draw seed (a copy's own, for a duplicate copy); fewest:
 * the fewest conversions of a verified best locus. Placement is aln_meth_draw_place: the drawn
 * locus is added to occ if new, as drawn (not counted), and *key gets it; a drawn row with more
 * differences than the verified best rows' plus one (the top-2 ceiling the finish applies) is
 * rejected, as is one whose locus keeps such a row, as neither would be kept. Rows come from the
 * cached SA values of those verified hits, so a draw makes no SA lookups. ix: the hits to draw
 * from (meth_draw_index). */
static __attribute__((noinline)) bool meth_repeat_draw(aln_meth_slot_t *x, const meth_draw_index_t &ix, uint64_t rng,
                                                       int fewest, aln_meth_locus_key_t *key)
{
    if (ix.end.empty()) return false;
    const uint64_t total = ix.end.back();
    const int64_t ceiling = best_ceiling(x); // the verified rows' (a drawn row sets none)
    rng ^= 0xbb67ae8584caa73bULL;
    for (int t = 0; t < 256; ++t) {
        uint64_t u = splitmix64(&rng) % total;
        const size_t i = (size_t)(std::upper_bound(ix.end.begin(), ix.end.end(), u) - ix.end.begin());
        const aln_meth_pend_t *hit = ix.hit[i];
        if (i) u -= ix.end[i - 1];
        aln_meth_occ_t o;
        // A cached interval's rows are stored in its verification order, a permutation of its
        // rows: entry u is still a uniform pick, with no SA lookup past the budget.
        const bwtint_t sa = ix.off[i] >= 0 ? x->sa_rows[(size_t)ix.off[i] + u] : bwt_sa(x->grp->bwt, hit->k + u);
        if (!draw_row(x, *hit, sa, &o)) continue;
        if (aln_meth_draw_place(x, o, fewest, ceiling, key)) return true;
    }
    return false;
}
// A drawn row o (scored by draw_row) lands when the finish keeps its locus as a best-cost locus:
// o itself and, for a locus already held, the row kept there both cost B, have at most fewest
// conversions under the TAPS/5base tie-break, and are within ceiling (best_ceiling). A new locus is
// added to occ as drawn. *key gets the locus only on success.
bool aln_meth_draw_place(aln_meth_slot_t *x, aln_meth_occ_t &o, int fewest, int64_t ceiling,
                         aln_meth_locus_key_t *key)
{
    const bool conv = conv_tiebreak(x->grp->mo), gape = x->grp->opt->mode & BWA_MODE_GAPE;
    // a best-cost locus the finish keeps: within the verified rows' top-2 ceiling
    auto kept = [&](const aln_meth_occ_t &r) {
        return r.cost == x->best && !(conv && r.n_conv > fewest) &&
               (int64_t)r.n_mm + r.n_gapo + (gape ? r.n_gape : 0) <= ceiling;
    };
    if (!kept(o)) return false;
    const aln_meth_locus_key_t k{o.rid, o.hyp, o.strand, o.alignment.rb};
    const auto ins = x->loci.insert(k, x->res->occ.size());
    if (!ins.second) {
        // The locus key omits the path: the row kept there can be another same-cost path with more
        // differences (the locus keeps the best of the rows the search stored, aln_meth_row_better,
        // and a drawn row is not one of them), which the finish drops. The draw lands on the locus
        // only if that kept row passes the same tests.
        if (!kept(x->res->occ[x->loci.val[ins.first]])) return false;
    } else {
        o.drawn = 1;
        x->res->occ.push_back(std::move(o));
    }
    *key = k;
    return true;
}
/* The ALT-window search's candidates as rows of this read's main search, as the reference and with
 * each site allele in place (see aln_meth.h). Called before the main search's first step (bwtaln.cpp's job start), so that its
 * best, ceiling and -R start from them: then a candidate, which the main search may not propose
 * itself, can never lower the best after a cut was taken on a higher one. */
__attribute__((noinline)) void aln_meth_score_extras(aln_meth_slot_t *x)
{
    if (x->extras_done || !x->extra) return;
    x->extras_done = 1;
    for (const aln_meth_candidate_t &c : x->extra->rows) {
        // a lookup-budget stop still scores them; a CIGAR cap does not
        if (x->res->flags & ALN_METH_BIND_CIGAR) break;
        if ((c.hyp ^ c.strand) != x->grp->read_no) continue;
        const int64_t span = c.re - c.rb;
        // The window search's path (its hit's CIGAR) when it is one: scored as a search row.
        aln_meth_win_key_t key{c.rid, c.hyp, c.strand, c.rb, c.re, aln_meth_layout_t()};
        const bool path = !c.cig.empty() && cigar_layout(c.cig.data(), c.cig.size(), &key.lay) &&
            layout_span(key.lay, x->len) == span;
        if (!path) key.lay.n = -1;
        // A path's gap differences in the seed count toward -k, as a search row's do.
        const int seed_gaps = path && x->job && x->job->seed_width
            ? layout_seed_diffs(key.lay, c.strand, x->len, x->job->c.seed_off, x->grp->opt->mode & BWA_MODE_GAPE) : 0;
        if (c.blind) {
            // --meth-mapq conversion-blind: a blind-only row (the window search's mirror table) is
            // scored along its path only, for the mirror table alone, and never makes the read
            // incomplete. It does not claim its window: these rows are scored before the main
            // search's first step, and a window the search later reaches along the same path must
            // still be scored as a genomic row (resolve_located). A genomic candidate of the same
            // window and path, scored already, covers it. Overlapping ALT windows can forward the
            // same blind-only path more than once: blind_keys scores it once, without claiming it.
            size_t pos;
            if (!path || span > ALN_MAX_READ_LEN || x->windows.find(key, &pos) >= 0) continue;
            if (!x->blind_keys.insert(key, 0).second) continue;
            score_row_sites(x, key.lay, c.rid, c.hyp, c.strand, c.rb, (int)span, seed_gaps, true, true);
            continue;
        }
        if (!x->windows.insert(key, 0).second) continue;
        // As in resolve_located: a span past a window's limit is dropped as unrepresentable.
        if (span > ALN_MAX_READ_LEN) {
            ++x->res->n_unrepresentable;
            x->unrep_cost = 0;
            continue;
        }
        if (path) { score_row_sites(x, key.lay, c.rid, c.hyp, c.strand, c.rb, (int)span, seed_gaps, true); continue; }
        const ubyte_t *query = c.strand ? x->rd_rev.data() : x->rd_fwd.data();
        resolve_with_sites(x, c, query, std::max(0, x->len - (int)span), std::max(0, (int)span - x->len), true);
    }
}
/* Audit source coverage even when the main search already has flags. For an otherwise complete
 * result, also check the applied ceiling and -R stop against the final best: incomplete strata
 * cannot establish separate ceiling or repeat failures. Under --known-snvs, failures add the
 * window flags for insufficient coverage (BIND_BEST if none), or BIND_BEST for ceiling/repeat
 * alone, without clearing existing flags. The finish then rolls back any conversion tie-break. */
static __attribute__((noinline)) void meth_audit(aln_meth_slot_t *x, int64_t best, int64_t ceiling)
{
    aln_meth_read_t *r = x->res;
    const gap_opt_t *opt = x->grp->opt;
    int audit = 0, wflags = 0;
    if (x->extra && x->extra->horizon != INT64_MAX) {
        // Under -N the read keeps every row within -n, at any cost: a finite horizon can miss one.
        // Otherwise it retains rows through B + M, including preloaded candidates at a later -R
        // stop. That stop does not establish the source's completeness at the retained costs.
        const bool nonstop = opt->mode & BWA_MODE_NONSTOP;
        const int64_t need = meth_audit_need(x, best);
        if (nonstop || x->extra->horizon <= need) { audit |= ALN_METH_AUDIT_HORIZON; wflags = x->extra->flags; }
    }
    if (!r->flags) {
        if (ceiling != INT64_MAX && (int64_t)x->ceil_applied < std::min<int64_t>(x->max_diff, ceiling))
            audit |= ALN_METH_AUDIT_CEILING;
        if (x->r_stop && r->c1 <= opt->max_top2) audit |= ALN_METH_AUDIT_REPEAT;
    }
    r->audit = audit;
    if (audit && x->grp->ref->known_snvs) r->flags |= wflags ? wflags : ALN_METH_BIND_BEST;
}
/* aln_meth_slot_finish for the --known-snvs ALT-window search (x->gen): its rows are candidates for
 * the main search, which applies the read's cuts from the final best, so they get no top-2 ceiling
 * and are never trimmed, only the score cut from the window search's own best (a lower final best
 * only narrows it). The horizon (aln_meth_read_t::horizon) says how far the rows are complete: a
 * stop at the score cut leaves out rows above B + M, a stop on -R (aln_meth_boundary_gen) or a bind
 * leaves out rows from where it stopped. */
static __attribute__((noinline)) void meth_gen_finish(aln_meth_slot_t *x)
{
    aln_meth_read_t *r = x->res;
    const gap_opt_t *opt = x->grp->opt;
    // the -m work bound ends the search between two flushes: every row below the last boundary
    if (r->flags & ALN_METH_BIND_M) r->horizon = std::min<int64_t>(r->horizon, std::max(0, x->flushed_score));
    int64_t best = x->cap_best; // the seed, when one was given, bounds the cut as a row at it would
    for (const auto &o : r->occ) best = std::min(best, o.cost);
    const bool nonstop = !x->cut;
    const int64_t cut = nonstop || best == INT64_MAX ? INT64_MAX : best + (int64_t)opt->s_mm;
    if (cut != INT64_MAX) r->horizon = std::min<int64_t>(r->horizon, cut + 1);
    if (r->n_unrepresentable && x->unrep_cost <= cut) {
        r->flags |= ALN_METH_BIND_UNREP;
        r->horizon = std::min<int64_t>(r->horizon, x->unrep_cost);
    }
    struct order_t { int rid, hyp, strand; bwtint_t pos; uint32_t i; };
    std::vector<order_t> order;
    order.reserve(r->occ.size());
    for (size_t i = 0; i < r->occ.size(); ++i) {
        const aln_meth_occ_t &o = r->occ[i];
        if (o.cost > cut) continue;
        if (o.cost == best) ++r->c1;
        else ++r->c2;
        order.push_back(order_t{o.rid, o.hyp, o.strand, o.pos, (uint32_t)i});
    }
    std::sort(order.begin(), order.end(), [](const order_t &a, const order_t &b) {
        return std::make_tuple(a.rid, a.hyp, a.strand, a.pos) < std::make_tuple(b.rid, b.hyp, b.strand, b.pos);
    });
    std::vector<aln_meth_occ_t> keep;
    keep.reserve(order.size());
    for (const order_t &k : order) keep.push_back(std::move(r->occ[k.i]));
    r->occ.swap(keep);
    r->main = draw_main(r->occ, r->n_conv_moved, x->rng);
    r->genomic_rows.erase(std::remove_if(r->genomic_rows.begin(), r->genomic_rows.end(),
        [&](const aln_meth_occ_t &o) { return o.cost > cut; }), r->genomic_rows.end());
    x->genomic_loci = aln_flat_index_t<aln_meth_diff_key_t>(); // packing/trimming invalidates search indexes
    aln_meth_store_loci(r);
}
/* aln_meth_slot_finish for a --known-snvs probe (aln_meth_probe_batch): keeps only its cheapest
 * verified row, whose cost is an upper bound on the read's final best. */
static __attribute__((noinline)) void meth_probe_finish(aln_meth_slot_t *x)
{
    std::vector<aln_meth_occ_t> &occ = x->res->occ;
    if (occ.empty()) return;
    // the first of the cheapest rows
    const auto m = std::min_element(occ.begin(), occ.end(),
        [](const aln_meth_occ_t &a, const aln_meth_occ_t &b) { return a.cost < b.cost; });
    std::vector<aln_meth_occ_t> one;
    one.push_back(std::move(*m));
    occ.swap(one);
}
void aln_meth_slot_finish(aln_meth_slot_t *x)
{
    // Finishing may add, reorder or release loci; the search-only snapshot ends here.
    x->cert_counts.ready = false;
    aln_meth_read_t *r = x->res;
    if (x->grp->probe) { meth_probe_finish(x); return; }
    if (x->gen) { meth_gen_finish(x); return; }
    // --known-snvs: candidates the job's start did not score are scored now. The lookup budget ends
    // only the genomic lookups, so a lookup stop still scores them, under the CIGAR budget
    // (ALN_METH_BIND_BEST keeps the read incomplete: MAPQ 0, no pairing promotion).
    if (x->extra && !x->extras_done) {
        if (x->stop == ALN_METH_STOP_LOOKUP) x->stop = 0;
        aln_meth_score_extras(x);
    }
    if (r->occ.empty()) {
        // Every candidate was dropped: any of them could have been the best locus. Set before
        // the strata, which read the flags after a mirror-free -R stop (as the nonempty branch).
        if (r->n_unrepresentable) r->flags |= ALN_METH_BIND_UNREP;
        // --known-snvs: with no row retained, any window row the ALT-window search left unfound
        // (a finite horizon) could have been the read's best, so the audit fails as meth_audit's
        // horizon check does for a read with a best. Before the strata, which read the flags.
        if (x->extra && x->extra->horizon != INT64_MAX) {
            r->audit = ALN_METH_AUDIT_HORIZON;
            if (x->grp->ref->known_snvs) r->flags |= x->extra->flags ? x->extra->flags : ALN_METH_BIND_BEST;
        }
        // Keep ALT-window paths; the main search can still place this end in the shadow pairing.
        meth_blind_cap(x, r, -1, -1);
        std::vector<aln_meth_occ_t>().swap(r->genomic_rows);
        x->genomic_loci = aln_flat_index_t<aln_meth_diff_key_t>();
        x->mf_occ.clear(); x->mf_mirror.clear();
        return;
    }
    aln_meth_locus_key_t drawn{};
    bool repeat_draw = false;
    if (r->cert == ALN_METH_CERT_REPEAT && !r->flags) {
        // The draws over the whole best set: the read's, and each duplicate copy's with its own seed
        // (so a copy draws what a search of its own would). The verified loci fix the conversion
        // floor first, so the draws do not depend on each other.
        const int64_t ceiling = best_ceiling(x);
        const bool gape = x->grp->opt->mode & BWA_MODE_GAPE;
        int fewest = INT_MAX;
        for (const auto &o : r->occ)
            if (o.cost == x->best && !o.drawn &&
                (int64_t)o.n_mm + o.n_gapo + (gape ? o.n_gape : 0) <= ceiling)
                fewest = std::min(fewest, o.n_conv);
        meth_draw_index_t ix;
        meth_draw_index(x, &ix);
        repeat_draw = meth_repeat_draw(x, ix, x->rng, fewest, &drawn);
        if (x->copy_ords)
            for (int64_t ord : *x->copy_ords) {
                aln_meth_locus_key_t k;
                if (meth_repeat_draw(x, ix, aln_meth_draw_seed(x->grp->ref, x->grp->read_no, ord), fewest, &k))
                    r->copy_draw.push_back({ord, k.rid, k.hyp, k.strand, (bwtint_t)k.rb});
            }
    }
    int64_t best = INT64_MAX;
    for (const auto &o : r->occ) best = std::min(best, o.cost);
    const bool nonstop = x->grp->opt->mode & BWA_MODE_NONSTOP;
    const int64_t cut = nonstop ? INT64_MAX : best + (int64_t)x->grp->opt->s_mm;
    // Stock's top-2 ceiling, for a search that takes the cuts: a retained row has at most the best
    // rows' fewest differences + 1 (the search applies the same ceiling once the best stratum is
    // complete, aln_meth_boundary). A search without the cuts keeps the cost window alone.
    const bool gape = x->grp->opt->mode & BWA_MODE_GAPE;
    auto diffs = [&](const aln_meth_occ_t &o) { return (int64_t)o.n_mm + o.n_gapo + (gape ? o.n_gape : 0); };
    // From verified rows only: a drawn primary is placed, not verified, so it sets no ceiling.
    int64_t ceiling = INT64_MAX;
    if (x->cut) for (const auto &o : r->occ) if (o.cost == best && !o.drawn) ceiling = std::min(ceiling, diffs(o) + 1);
    // A dropped candidate that could be a best or retained worse locus leaves X0/X1 unknown.
    if (r->n_unrepresentable && x->unrep_cost <= cut) r->flags |= ALN_METH_BIND_UNREP;
    if (x->grp->ref && x->grp->ref->known_snvs) select_genomic_alternatives(x, cut, ceiling);
    meth_blind_cap(x, r, cut, ceiling);
    // The retained loci in (rid, hyp, strand, pos) order. On x86-64 their keys are sorted with their
    // indexes and each locus is moved once. No two retained loci share a key (occ holds one row per
    // locus of x->loci, keyed by the same rid, hyp, strand and start, and pos is that start), so the
    // order is the one sorting the loci themselves gives, whatever the sort does with ties.
    // Other targets sort the loci themselves. slot_finish is inlined into the search kernel, and on
    // arm64 (clang 19, LTO, Graviton4) the key sort, inline or in a noinline helper, recompiled the
    // kernel's search loop to run 1.7-2.6% more instructions, against about 0.1% the sort saves.
#if defined(__x86_64__) || defined(_M_X64)
    struct order_t { int rid, hyp, strand; bwtint_t pos; uint32_t i; };
    std::vector<order_t> order;
    order.reserve(r->occ.size());
    for (size_t i = 0; i < r->occ.size(); ++i) {
        const aln_meth_occ_t &o = r->occ[i];
        if (o.cost > cut || diffs(o) > ceiling) continue;
        if (o.drawn) {} // a drawn primary is placed, not counted: X0 stays the verified count
        else if (o.cost == best) ++r->c1;
        else ++r->c2; // stock c2 counts every retained worse cost, not only the next distinct one
        order.push_back(order_t{o.rid, o.hyp, o.strand, o.pos, (uint32_t)i});
    }
    std::sort(order.begin(), order.end(), [](const order_t &a, const order_t &b) {
        return std::make_tuple(a.rid, a.hyp, a.strand, a.pos) < std::make_tuple(b.rid, b.hyp, b.strand, b.pos);
    });
    std::vector<aln_meth_occ_t> keep;
    keep.reserve(order.size());
    for (const order_t &k : order) keep.push_back(std::move(r->occ[k.i]));
#else
    std::vector<aln_meth_occ_t> keep;
    for (auto &o : r->occ) {
        if (o.cost > cut || diffs(o) > ceiling) continue;
        if (o.drawn) {} // a drawn primary is placed, not counted: X0 stays the verified count
        else if (o.cost == best) ++r->c1;
        else ++r->c2; // stock c2 counts every retained worse cost, not only the next distinct one
        keep.push_back(std::move(o));
    }
    std::sort(keep.begin(), keep.end(), [](const aln_meth_occ_t &a, const aln_meth_occ_t &b) {
        return std::make_tuple(a.rid, a.hyp, a.strand, a.pos) < std::make_tuple(b.rid, b.hyp, b.strand, b.pos);
    });
#endif
    r->occ.swap(keep); r->main = 0;
    if (conv_tiebreak(x->grp->mo) && !r->flags) {
        int fewest = INT_MAX, gap = INT_MAX;
        for (const auto &o : r->occ) if (o.cost == best && !o.drawn) fewest = std::min(fewest, o.n_conv);
        for (const auto &o : r->occ) if (o.cost == best && !o.drawn && o.n_conv > fewest) {
            ++r->n_conv_moved;
            gap = std::min(gap, o.n_conv - fewest);
        }
        if (r->n_conv_moved) {
            r->conv_gap = gap;
            r->c1 -= r->n_conv_moved;
            r->c2 += r->n_conv_moved;
        }
    }
    meth_audit(x, best, ceiling);
    // An audit-flagged read is incomplete and finishes as a search-flagged one: no TAPS/5base
    // conversion tie-break (the block above runs only on a read with no flags), and, under
    // --meth-mapq conversion-blind, the strata rule for a read flagged after a mirror-free -R
    // stop (meth_blind_strata, which ran before the audit could set the flags).
    if (r->flags && r->n_conv_moved) {
        r->c1 += r->n_conv_moved;
        r->c2 -= r->n_conv_moved;
        r->n_conv_moved = r->conv_gap = 0;
    }
    if (r->flags && x->mf_stop) r->blind_incomplete = 1;
    int held = -1;
    if (repeat_draw)
        for (size_t i = 0; i < r->occ.size(); ++i) {
            const aln_meth_occ_t &o = r->occ[i];
            if (o.rid == drawn.rid && o.hyp == drawn.hyp && o.strand == drawn.strand && o.alignment.rb == drawn.rb) held = (int)i;
        }
    if (held >= 0) r->main = held;
    else aln_meth_redraw(r, x->rng);
    meth_slot_finish_tail(r, x->keep, x->grp->max_xa_hits);
}
void aln_meth_report(int read_no, int n, const aln_meth_read_t *res)
{
    if (bwa_verbose < 4) return;
    long lookups = 0, wrong = 0, scored = 0, flushes = 0, incomplete = 0, dropped = 0, over = 0, blind = 0;
    long repeat = 0, crowded = 0, saturated = 0, wide = 0, wide_rows = 0, wide_cert = 0, wide_done = 0;
    long audit[3] = {0, 0, 0};
    for (int i = 0; i < n; ++i) {
        lookups += res[i].n_lookups; wrong += res[i].n_wrong_copy; scored += res[i].n_rescored;
        dropped += res[i].n_unrepresentable; over += res[i].n_over_diff + res[i].n_over_seed;
        flushes += res[i].n_flushes; incomplete += res[i].flags != 0; blind += res[i].blind_incomplete;
        repeat += res[i].cert == ALN_METH_CERT_REPEAT;
        crowded += res[i].cert == ALN_METH_CERT_CROWDED;
        saturated += res[i].cert == ALN_METH_CERT_SATURATED;
        wide += res[i].n_wide; wide_rows += res[i].n_wide_rows;
        wide_cert += res[i].n_wide_cert; wide_done += res[i].n_wide_done;
        for (int b = 0; b < 3; ++b) audit[b] += res[i].audit >> b & 1;
    }
    fprintf(stderr, "[M::aln] --meth read %d: %d reads, %ld SA lookups (%ld wrong-copy), %ld unique windows scored (%ld dropped as unrepresentable), %ld flushes; %ld incomplete; %ld rows over -n/-k dropped; %ld with mirror-free strata the cuts may have pruned or a certificate left incomplete; %ld repeat certificates; %ld crowded certificates; %ld saturated certificates; %ld wide intervals verified in pseudo-random order (%ld SA lookups; %ld ended by a certificate, %ld completed); stock cost/count MAPQ; audit: %ld horizon, %ld ceiling, %ld repeat\n",
            read_no ? 1 : 2, n, lookups, wrong, scored, dropped, flushes, incomplete, over, blind, repeat, crowded, saturated,
            wide, wide_rows, wide_cert, wide_done, audit[0], audit[1], audit[2]);
}

void aln_meth_probe_report(int read_no, int n, const aln_meth_read_t *res)
{
    if (bwa_verbose < 4) return;
    long lookups = 0, flushes = 0, bounded = 0;
    for (int i = 0; i < n; ++i) {
        lookups += res[i].n_lookups; flushes += res[i].n_flushes; bounded += !res[i].occ.empty();
    }
    fprintf(stderr, "[M::aln] --known-snvs probe read %d: %d reads, %ld SA lookups, %ld flushes; %ld with a bound\n",
            read_no ? 1 : 2, n, lookups, flushes, bounded);
}

/* bwa_cal_md1 with NM counting only the mismatches the mode does not free (and gap lengths); MD
 * stays literal (conversions are listed, as mem does). */
/* Matrix-parameterized twin of bwase.cpp's bwa_cal_md1; the stock twin stays unchanged. */
static char *meth_cal_md(const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, int hyp, int n_cigar,
						 bwa_cigar_t *cigar, int len, bwtint_t pos, const ubyte_t *seq, kstring_t *str, int *_nm)
{
	const int64_t l_pac = ref->bns->l_pac;
	int m;
	const int8_t *mat = meth_mat(mo, hyp, &m);
	// reference span, labelled for cpg
	int64_t span = cigar ? bwa_cigar_ref_span(cigar, n_cigar) : len;
	if ((int64_t)pos + span > l_pac) span = l_pac - (int64_t)pos;
	std::vector<uint8_t> win;
	fetch_window(ref, mo, (int64_t)pos, span, bns_pos2rid(ref->bns, (int64_t)pos), win);
	int64_t x = 0, y = 0;
	int u = 0, nm = 0;
	str->l = 0;
	auto put_mm = [&](int64_t xi, int64_t yi) {
		const uint8_t fb = win[xi], c = meth_code_base(fb), rb = seq[yi];
		if (c > 3 || rb > 3 || c != rb) {
			kputl(u, str);
			kputc("ACGTN"[c], str);
			u = 0;
			if (rb > 3 || mat[fb * m + rb] < 0) ++nm;
		} else ++u;
	};
	if (cigar) {
		for (int k = 0; k < n_cigar; ++k) {
			const int l = __cigar_len(cigar[k]), op = __cigar_op(cigar[k]);
			if (op == FROM_M) {
				for (int z = 0; z < l && x + z < span; ++z) put_mm(x + z, y + z);
				x += l; y += l;
			} else if (op == FROM_I || op == FROM_S) {
				y += l;
				if (op == FROM_I) nm += l;
			} else if (op == FROM_D) {
				kputl(u, str);
				kputc('^', str);
				for (int z = 0; z < l && x + z < span; ++z) kputc("ACGTN"[meth_code_base(win[x + z])], str);
				u = 0;
				x += l; nm += l;
			}
		}
	} else {
		for (int z = 0; z < len && z < span; ++z) put_mm(z, z);
	}
	kputl(u, str);
	*_nm = nm;
	return aln_strdup(str->s);
}

/* Restore the known read tail in wide BAM operations before legacy 14-bit splitting.
 * The query is still the trimmed, oriented sequence when MD/NM is computed. */
static bwa_cigar_t *legacy_cigar(const uint32_t *cigar, size_t n_cigar, int *n,
                               int len, int full_len, int strand, int max_ops = INT_MAX)
{
    if (len <= 0 || full_len < len || strand < 0 || strand > 1 || n_cigar == 0) {
        fprintf(stderr, "ERROR: --meth invalid CIGAR/trim dimensions\n"); exit(1);
    }
    std::vector<uint32_t> wide(cigar, cigar + n_cigar);
    const uint64_t trim = (uint64_t)full_len - len;
    if (trim) {
        const size_t end = strand ? 0 : wide.size() - 1;
        const bool merge = (wide[end] & 15) == 4;
        const uint64_t clip = trim + (merge ? wide[end] >> 4 : 0);
        if (clip > (UINT32_MAX >> 4)) {
            fprintf(stderr, "ERROR: --meth restored soft clip exceeds BAM capacity\n"); exit(1);
        }
        const uint32_t item = (uint32_t)(clip << 4) | 4;
        if (merge) wide[end] = item;
        else if (strand) wide.insert(wide.begin(), item);
        else wide.push_back(item);
    }
    uint64_t count = 0, query_span = 0;
    for (uint32_t item : wide) {
        const unsigned code = item & 15, length = item >> 4;
        if (!length || (code != 0 && code != 1 && code != 2 && code != 4)) {
            fprintf(stderr, "ERROR: --meth invalid stored CIGAR\n"); exit(1);
        }
        count += (length + (uint64_t)CIGAR_LN_MASK - 1) / CIGAR_LN_MASK;
        if (code != 2) query_span += length;
    }
    if (query_span != (uint64_t)full_len || count > (uint64_t)max_ops ||
        count > SIZE_MAX / sizeof(bwa_cigar_t)) {
        fprintf(stderr, "ERROR: --meth restored CIGAR exceeds record capacity or query span\n"); exit(1);
    }
    auto *out = (bwa_cigar_t*)aln_malloc((size_t)count * sizeof(bwa_cigar_t));
    int k = 0;
    for (uint32_t item : wide) {
        int length = item >> 4, code = item & 15;
        if (code == 4) code = FROM_S;
        while (length) {
            const int take = std::min(length, CIGAR_LN_MASK);
            out[k++] = __cigar_create(code, take); length -= take;
        }
    }
    *n = k;
    return out;
}
static bwa_cigar_t *legacy_cigar(const std::vector<uint32_t> &cigar, int *n,
                               int len, int full_len, int strand, int max_ops = INT_MAX)
{
    return legacy_cigar(cigar.data(), cigar.size(), n, len, full_len, strand, max_ops);
}
static bwa_cigar_t *legacy_cigar(const aln_meth_read_t *r, const aln_meth_hit_t &h, int *n,
                               int len, int full_len, int strand, int max_ops = INT_MAX)
{
    return legacy_cigar(aln_meth_hit_cigar(*r, h), h.n_cig, n, len, full_len, strand, max_ops);
}
// Select/account first; emission can then keep a pairing decision's MAPQ unchanged.
static void meth_set_main(bwa_seq_t *s, aln_meth_read_t *r, const gap_opt_t *opt)
{
    s->mapQ = s->seQ = 0;
    if (r->main < 0) { s->type = BWA_TYPE_NO_MATCH; r->hyp = -1; return; }
    const auto &o = r->hits[r->main];
    s->pos = o.pos; s->strand = o.strand; s->score = (int)o.cost; r->hyp = o.hyp;
    s->type = r->flags || r->c1 > 1 ? BWA_TYPE_REPEAT : BWA_TYPE_UNIQUE;
    s->c1 = r->flags ? 0 : r->c1; s->c2 = r->flags ? 0 : r->c2;
    s->n_mm = o.n_mm; s->n_gapo = o.n_gapo; s->n_gape = o.n_gape;
    s->ref_shift = (int)o.span - (int)s->len;
    s->mapQ = s->seQ = r->flags ? 0 : bwa_approx_mapQ(s, read_max_diff(opt, s->len));
    if (r->n_conv_moved && s->mapQ > conv_mapq_cap(r->conv_gap))
        s->mapQ = s->seQ = conv_mapq_cap(r->conv_gap);
}

// --meth-mapq conversion-blind: collapsed scoring's single-end MAPQ for end s of read r, at its
// main hit (blind_main): the stock MAPQ on the mirror-free strata's counts and that row's mismatches.
static int meth_blind_main_mapq(const aln_meth_read_t *r, const bwa_seq_t *s, const gap_opt_t *opt)
{
    bwa_seq_t t = *s;
    t.c1 = r->blind_c1; t.c2 = r->blind_c2; t.n_mm = r->blind_pick.n_mm;
    return bwa_approx_mapQ(&t, read_max_diff(opt, s->len));
}
// --meth-mapq conversion-blind: the stock single-end MAPQ the main hit would get with the mirror
// cell freed (meth_blind_strata; the main hit's locus at its mirror-free row), or 0 when a
// mirror-free locus beats it, the mirror-free ceiling drops it, or the strata are unknown
// (blind_partial, blind_incomplete); 255 (no cap) when the read has no strata (an incomplete read
// already has MAPQ 0). Read after meth_set_main, on the same max_diff.
static int meth_blind_se_cap(const aln_meth_read_t *r, const bwa_seq_t *s, const gap_opt_t *opt)
{
    if (r->main < 0 || r->flags) return 255;
    if (r->blind_partial || r->blind_incomplete) return 0;
    if (r->blind_best == INT64_MAX) return 255;
    // the main hit is not a mirror-free best locus: past the best, or over the mirror-free ceiling
    if (!aln_meth_blind_selected(*r, r->hits[r->main], opt->s_mm, opt->mode & BWA_MODE_GAPE)) return 0;
    const aln_meth_blind_row_t m = aln_meth_blind_view(*r, r->hits[r->main], opt->s_mm);
    if (m.cost > r->blind_best) return 0;
    bwa_seq_t t = *s;
    t.c1 = r->blind_c1; t.c2 = r->blind_c2; t.n_mm = m.n_mm;
    return bwa_approx_mapQ(&t, read_max_diff(opt, s->len));
}
// Lowers a record's MAPQ to its end's cap, keeping the replaced MAPQ for YQ:i.
static void meth_apply_blind_cap(bwa_seq_t *s, aln_meth_read_t *r, int cap)
{
    if (s->type == BWA_TYPE_NO_MATCH || s->mapQ <= cap) return;
    r->yq = s->mapQ;
    s->mapQ = cap;
}

static void meth_emit(const aln_meth_ref_t *ref, const aln_meth_opt_t *mo,
                      int max_xa_hits, int n, bwa_seq_t *seqs, aln_meth_read_t *res)
{
    kstring_t str = {0, 0, 0};
    for (int i = 0; i < n; ++i) {
        bwa_seq_t *s = seqs + i; aln_meth_read_t *r = res + i;
        seq_reverse(s->len, s->seq, 0);
        if (s->type == BWA_TYPE_NO_MATCH) { s->len = s->full_len; continue; }
        const auto &o = r->hits[r->main];
        s->cigar = legacy_cigar(r, o, &s->n_cigar, s->len, s->len, s->strand);
        int nm;
        s->md = meth_cal_md(ref, mo, o.hyp, s->n_cigar, s->cigar, s->len, s->pos,
                            s->strand ? s->rseq : s->seq, &str, &nm);
        if (nm > 4095) { fprintf(stderr, "ERROR: --meth NM exceeds record capacity\n"); exit(1); }
        s->nm = nm;
        s->n_multi = 0; s->multi = nullptr;
        if (!r->flags && r->cert != ALN_METH_CERT_SATURATED && r->hits.size() > 1 &&
            (int64_t)r->hits.size() <= (int64_t)max_xa_hits + 1) {
            s->multi = (bwt_multi1_t*)aln_calloc(r->hits.size()-1, sizeof(bwt_multi1_t));
            for (int k = 0; k < (int)r->hits.size(); ++k) {
                if (k == r->main) continue;
                const auto &alt = r->hits[k]; bwt_multi1_t *q = &s->multi[s->n_multi++];
                q->pos = alt.pos; q->strand = alt.strand;
                int nc, edits;
                q->cigar = legacy_cigar(r, alt, &nc, s->len, s->len, q->strand, 32767);
                if (nc > 32767) { fprintf(stderr, "ERROR: --meth XA CIGAR exceeds record capacity\n"); exit(1); }
                q->n_cigar = nc;
                char *md = meth_cal_md(ref, mo, alt.hyp, nc, q->cigar, s->len, q->pos,
                                      q->strand ? s->rseq : s->seq, &str, &edits);
                free(md);
                if (edits > 255) { // the XA edit field is 8 bits: omit XA for this read, keep the primary
                    for (int j = 0; j < s->n_multi; ++j) free(s->multi[j].cigar);
                    free(s->multi); s->multi = nullptr; s->n_multi = 0;
                    break;
                }
                q->mm = edits; q->gap = 0;
                if (s->len != s->full_len) {
                    free(q->cigar);
                    q->cigar = legacy_cigar(r, alt, &nc, s->len, s->full_len, q->strand, 32767);
                    q->n_cigar = nc;
                }
            }
        }
        if (s->len != s->full_len) {
            free(s->cigar);
            s->cigar = legacy_cigar(r, o, &s->n_cigar, s->len, s->full_len, s->strand);
        }
        s->len = s->full_len;
    }
    free(str.s);
}

void aln_meth_finish_se(const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, const gap_opt_t *opt,
                        int max_xa_hits, int n, bwa_seq_t *seqs, aln_meth_read_t *res)
{
    const bool blind = meth_mapq_conversion_blind(&mo->m);
    for (int i = 0; i < n; ++i) {
        meth_set_main(seqs + i, res + i, opt);
        if (blind) meth_apply_blind_cap(seqs + i, res + i, meth_blind_se_cap(res + i, seqs + i, opt));
    }
    meth_emit(ref, mo, max_xa_hits, n, seqs, res);
}

/* ---------------------------------------------------------------------------------------------
 * sampe under --meth
 * ------------------------------------------------------------------------------------------- */

void aln_meth_pe_stage1(const gap_opt_t *opt, int n, bwa_seq_t *seqs[2], aln_meth_read_t *res[2])
{
	for (int i = 0; i < n; ++i)
		for (int j = 0; j < 2; ++j) {
			bwa_seq_t *p = seqs[j] + i;
			p->extra_flag |= SAM_FPD | (j == 0 ? SAM_FR1 : SAM_FR2);
			meth_set_main(p, res[j] + i, opt);
		}
}

#define SW_MIN_MATCH_LEN 20
#define SW_MIN_MAPQ 17

/* bwape.cpp's bwa_sw_core with the anchor's matrix (labelled window under cpg) on the original
 * reference; *_cnt's n_mm counts only the mismatches the mode does not free. --known-snvs: with site
 * set the window carries that site allele's ALT (aln_meth_fetch_window), and *score gets the local score.
 * With fail set, a window past the allocation budget or a rescue it cannot evaluate sets *fail and
 * gives no alignment, without an ERROR line, where it otherwise stops the run. */
static bwa_cigar_t *meth_sw_core(const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, int hyp, int rid,
                                 int len, const ubyte_t *raw_seq, int64_t *beg, int64_t end,
                                 int *n_cigar, uint32_t *_cnt,
                                 const gap_opt_t *account_opt = nullptr, aln_meth_occ_t *owned = nullptr,
                                 int64_t site = -1, int *score = nullptr, int *tie = nullptr,
                                 bool *fail = nullptr)
{
    *n_cigar = 0;
    if (len <= 0 || len > 65535 || rid < 0 || rid >= ref->bns->n_seqs) return nullptr;
    // aln reads a FASTQ '-' as code 5; local rescue and the realigner take codes 0-4, so the
    // rescue scores it as N. The mate's own buffers keep it.
    std::vector<uint8_t> query(raw_seq, raw_seq + len);
    for (uint8_t &c : query) c = std::min<uint8_t>(c, 4);
    const uint8_t *seq = query.data();
    const auto &ann = ref->bns->anns[rid];
    const int64_t contig_end = ann.offset + ann.len;
    // The anchor owns the window, even when its unbounded start falls in a neighbor.
    *beg = std::max<int64_t>(*beg, ann.offset);
    end = std::min(end, contig_end);
    const int64_t span = end - *beg;
    if (span < SW_MIN_MATCH_LEN) return nullptr;
    // The local-rescue profile and traceback must remain within a bounded evaluation window.
    if (span > 65535 || 2ULL * len * span + 128ULL * (len + span) > (64ULL << 20)) {
        if (fail) { *fail = true; return nullptr; }
        fprintf(stderr, "ERROR: --meth rescue window exceeds allocation budget\n"); exit(1);
    }
    int ambiguous = 0;
    for (int k = 0; k < len; ++k) ambiguous += seq[k] >= 4;
    if (ambiguous * 4 >= len || len - ambiguous < SW_MIN_MATCH_LEN) return nullptr;
    int m;
    const int8_t *mat = meth_mat(mo, hyp, &m);
    std::vector<uint8_t> target;
    fetch_window(ref, mo, *beg, span, rid, target, site);
    const int xtra = KSW_XSUBO | KSW_XSTART | (len < 250 ? KSW_XBYTE : 0);
    const kswr_t r = ksw_align(len, const_cast<uint8_t*>(seq), (int)span, target.data(), m, mat, 5, 1, xtra, nullptr);
    if (tie && r.score >= SW_MIN_MATCH_LEN && r.score2 == r.score) *tie = r.score; // tied at two loci
    if (r.score < SW_MIN_MATCH_LEN || r.score2 == r.score || r.qb < 0 || r.tb < 0 ||
        r.qe < r.qb || r.te < r.tb || r.qe >= len || r.te >= span ||
        r.qe-r.qb+1 < SW_MIN_MATCH_LEN || r.te-r.tb+1 < SW_MIN_MATCH_LEN) return nullptr;
    // Reuse the bounded, certified global refiner for the selected local rescue segment.
    const aln_meth_candidate_t candidate{rid, 0, hyp, *beg+r.tb, *beg+r.te+1};
    aln_meth_alignment_t alignment;
    // With fail set the caller recovers from a failed realignment, so it prints no ERROR line.
    if (aln_meth_realign_window(*ref, *mo, candidate, seq+r.qb, r.qe-r.qb+1, 0, 0, &alignment, site,
                                nullptr, -1, fail != nullptr) != aln_meth_eval_status::ok) {
        if (fail) { *fail = true; return nullptr; }
        fprintf(stderr, "ERROR: --meth cannot evaluate mate rescue\n"); exit(1);
    }
    if (alignment.reward != r.score) return nullptr; // stock rejects inconsistent local/global scores
    if (alignment.rb < ann.offset || alignment.re > contig_end || alignment.rb >= alignment.re) {
        if (fail) { *fail = true; return nullptr; }
        fprintf(stderr, "ERROR: --meth rescued interval leaves anchor contig\n"); exit(1);
    }
    int q = r.qb, t = r.tb, mm = 0, opens = 0, extensions = 0;
    for (uint32_t item : alignment.raw_cigar) {
        const int op=item&15, length=item>>4;
        if (op==0) {
            for (int k=0;k<length;++k) {
                const int base=target[t++], read=seq[q++];
                if (read>3 || mat[base*m+read]<0) ++mm;
            }
        } else {
            ++opens; extensions+=length-1;
            if(op==1) q+=length; else t+=length;
        }
    }
    if (mm>255 || opens>255 || extensions>255) return nullptr; // not representable: no rescue
    *_cnt=(uint32_t)mm<<16 | (uint32_t)opens<<8 | extensions;
    // Local-query clipping and global terminal normalization are merged before legacy splitting.
    auto cigar=alignment.cigar;
    if (r.qb) {
        if ((cigar.front()&15)==4) cigar.front() += (uint32_t)r.qb<<4;
        else cigar.insert(cigar.begin(), (uint32_t)r.qb<<4|4);
    }
    const int tail=len-r.qe-1;
    if (tail) {
        if ((cigar.back()&15)==4) cigar.back() += (uint32_t)tail<<4;
        else cigar.push_back((uint32_t)tail<<4|4);
    }
    if (owned) {
        *owned = aln_meth_occ_t();
        owned->rid=rid;owned->hyp=hyp;owned->pos=alignment.rb;
        owned->alignment=alignment;
        if (!account_alignment(ref,mo,account_opt,candidate.rb,candidate.re,seq+r.qb,r.qe-r.qb+1,owned))
            return nullptr;
        owned->alignment.cigar=cigar;
    }
    *beg=alignment.rb;
    if (score) *score = r.score;
    return legacy_cigar(cigar,n_cigar,len,len,0);
}

/* Bounded local evidence can improve placement, but cannot resolve omitted genomic loci. */
static int meth_cap_rescue(const aln_meth_ref_t *ref, const aln_meth_opt_t *mo,
                          const gap_opt_t *opt, const isize_info_t *ii,
                          bwa_seq_t *p[2], aln_meth_read_t *r[2], int end, bool short_insert,
                          bool ref_span, bool exact_window) try
{
    const int mate=1-end;
    auto *pm=p[end];auto *pa=p[mate];auto *ra=r[mate];auto *rm=r[end];
    if (rm->flags & ALN_METH_BIND_CIGAR) return 0; // retain the capped placement without more DP
    if (ra->flags || ra->main<0 || ra->hits.empty()) return 0;
    if (!isfinite(ii->avg) || !isfinite(ii->std) || ii->avg<0 || ii->std<0 ||
        ii->avg>INT_MAX || ii->std>INT_MAX) {
        fprintf(stderr,"ERROR: --meth invalid cap-rescue insert-size range\n");exit(1);
    }
    const int64_t anchor_cost=ra->hits[ra->main].cost;
    int anchors=0;
    for(const auto &a:ra->hits) anchors+=a.cost==anchor_cost;
    if(anchors>255) return 0; // Refuse instead of truncating the anchor competitors.
    if(pm->len<=0 || pm->len>65535) {
        fprintf(stderr,"ERROR: --meth cap-rescue query length out of range\n");exit(1);
    }
    const int64_t bound=rm->main<0?INT64_MAX:rm->hits[rm->main].cost;
    std::map<std::tuple<int,int,int,int64_t,int64_t>,aln_meth_occ_t> windows;
    uint64_t bytes=0;
    int best_anchor=-1;
    int64_t best_score=INT64_MAX;
    std::pair<int64_t,int> best_rank={INT64_MAX,INT_MAX},runner_rank=best_rank;
    int tied_best=0,valid_pairs=0;
    int best_conv=INT_MAX;
    aln_meth_occ_t best;
    auto canonical=[&](const aln_meth_occ_t &o,const aln_meth_hit_t &a) {
        return std::make_tuple(std::string(ref->bns->anns[o.rid].name),
            o.pos-ref->bns->anns[o.rid].offset,o.strand,o.hyp,
            o.alignment.cigar,o.alignment.re-o.pos,a.pos-ref->bns->anns[a.rid].offset,a.strand);
    };
    for(int index=0;index<(int)ra->hits.size();++index) {
        const auto &a=ra->hits[index];if(a.cost!=anchor_cost) continue;
        const int64_t a_re=(int64_t)a.pos+a.span;
        if(a.rid<0 || a.rid>=ref->bns->n_seqs || a.span<=0) {
            fprintf(stderr,"ERROR: --meth invalid cap-rescue anchor\n");exit(1);
        }
        const auto &ann=ref->bns->anns[a.rid];
        if(a.pos<(uint64_t)ann.offset || a_re>ann.offset+ann.len) {
            fprintf(stderr,"ERROR: --meth cap-rescue anchor leaves contig\n");exit(1);
        }
        // The anchor's end as mate rescue takes it (aln_rescue_anchor_end): its read length, or
        // its reference span under --ref-span-insert. It places a reverse anchor's window and,
        // without --short-insert, floors a forward anchor's.
        const int64_t a_end=ref_span?a_re:(int64_t)a.pos+pa->len;
        const double begin=a.strand ? a_end-ii->avg-3*ii->std-pm->len*.5
                                   : a.pos+ii->avg-3*ii->std-pm->len*1.5;
        const double finish=begin+6*ii->std+2*pm->len;
        if(!isfinite(begin) || !isfinite(finish) || begin<INT64_MIN || finish>=INT64_MAX) {
            fprintf(stderr,"ERROR: --meth cap-rescue window out of range\n");exit(1);
        }
        int64_t beg=(int64_t)begin,last=(int64_t)finish;
        // --exact-rescue-window: the same window as mate rescue's, rounded outward from the anchor.
        if(exact_window) aln_rescue_window(a.strand?a_end:(int64_t)a.pos,!a.strand,pm->len,ii,true,&beg,&last);
        // As in mate rescue, --short-insert lets the window cover the anchor's own span; the
        // reverse anchor's ceiling is then its reference end either way.
        if(a.strand) last=std::min<int64_t>(last,short_insert?a_re:(int64_t)a.pos);
        else beg=std::max<int64_t>(beg,short_insert?(int64_t)a.pos:a_end);
        beg=std::max<int64_t>(beg,ann.offset);last=std::min<int64_t>(last,ann.offset+ann.len);
        if(last<=beg) continue;
        const auto key=std::make_tuple(a.rid,a.hyp,1-a.strand,beg,last);
        aln_meth_occ_t candidate;
        const auto cached=windows.find(key);
        if(cached!=windows.end()) {
            if(cached->second.alignment.cigar.empty()) continue;
            candidate=cached->second;
        } else {
            ubyte_t *query=a.strand?pm->seq:pm->rseq;
            if(a.strand) seq_reverse(pm->len,query,0);
            int nc=0;uint32_t cnt=0;
            auto *cigar=meth_sw_core(ref,mo,a.hyp,a.rid,pm->len,query,&beg,last,&nc,&cnt,opt,&candidate);
            if(a.strand) seq_reverse(pm->len,query,0);
            if(!cigar) {windows.emplace(key,aln_meth_occ_t());continue;}
            free(cigar);
            candidate.strand=1-a.strand;
            windows.emplace(key,candidate);
        }
        const auto &display=candidate.alignment.cigar;
        const uint64_t used=(display.size()+candidate.alignment.raw_cigar.size())*sizeof(uint32_t);
        if(used>(64ULL<<20)-bytes) {
            fprintf(stderr,"ERROR: --meth cap-rescue CIGAR budget exceeded\n");exit(1);
        }
        bytes+=used;
        if(display.empty() || (display.front()&15)==4 || (display.back()&15)==4 || candidate.cost>bound) continue;
        // Keep the candidate inside the fragment: the forward read neither starts nor ends after the reverse.
        if(short_insert && (a.strand ? (candidate.alignment.rb>(int64_t)a.pos || candidate.alignment.re>a_re)
                                     : (candidate.alignment.rb<(int64_t)a.pos || candidate.alignment.re<a_re)))
            continue;
        const int64_t length=a.strand?a_re-candidate.alignment.rb:candidate.alignment.re-a.pos;
        // --ref-span-insert: the outer span must cover both alignments' reference spans, as in pairing.
        if(length<(ref_span?std::max<int64_t>(a.span,candidate.alignment.re-candidate.alignment.rb)
                            :(int64_t)std::max(p[0]->len,p[1]->len))) continue;
        int64_t score=(a.cost+candidate.cost)*10;
        if(ii->high) {
            if(ii->std<=0) {fprintf(stderr,"ERROR: --meth invalid cap-rescue insert deviation\n");exit(1);}
            const double penalty=-4.343*log(.5*erfc(M_SQRT1_2*fabs(length-ii->avg)/ii->std));
            // An underflowed Gaussian tail cannot support this candidate pair.
            if(!isfinite(penalty)) continue;
            // Match pairing's opt-in rejection of numerically unrepresentable likelihoods.
            if(short_insert && penalty+.499>INT_MAX) continue;
            if(penalty>INT_MAX) {
                fprintf(stderr,"ERROR: --meth cap-rescue pair score out of range\n");exit(1);
            }
            score+=(int)(penalty+.499);
        }
        const int conversions=conv_tiebreak(mo)?a.n_conv+candidate.n_conv:0;
        ++valid_pairs;
        const auto rank=std::make_pair(score,conversions);
        if(rank<best_rank) {runner_rank=best_rank;best_rank=rank;tied_best=1;}
        else {runner_rank=std::min(runner_rank,rank);if(rank==best_rank) ++tied_best;}
        const bool better=best_anchor<0 || score<best_score ||
            (score==best_score && (conversions<best_conv ||
             (conversions==best_conv && canonical(candidate,a)<canonical(best,ra->hits[best_anchor]))));
        if(better) {
            best_score=score;best_conv=conversions;
            best_anchor=index;best=std::move(candidate);
        }
    }
    if(best_anchor<0) return 0;
    if(bwa_verbose>=4) fprintf(stderr,"[M::aln] cap rescue: %d evaluated pairs, %d best ties; "
        "best cost %lld, runner-up cost %lld; incomplete MAPQ 0\n",valid_pairs,tied_best,
        (long long)best_rank.first,(long long)(runner_rank.first==INT64_MAX?-1:runner_rank.first));
    const auto &a=ra->hits[best_anchor];
    const bool unchanged=ra->main==best_anchor;
    ra->main=best_anchor;ra->hyp=a.hyp;
    const int saved_q=pa->mapQ,saved_se=pa->seQ;
    meth_set_main(pa,ra,opt);
    if(unchanged && ra->c1==1) {pa->mapQ=saved_q;pa->seQ=saved_se;}
    else pa->mapQ=pa->seQ=0;
    std::vector<uint32_t> cig;const aln_meth_hit_t stored=meth_hit(best,cig);
    rm->cig.swap(cig);std::vector<aln_meth_hit_t>(1,stored).swap(rm->hits);
    rm->main=0;rm->hyp=a.hyp;
    rm->c1=rm->c2=0;
    const auto &o=rm->hits[0];
    free(pm->cigar);pm->cigar=legacy_cigar(rm,o,&pm->n_cigar,pm->len,pm->len,o.strand);
    pm->pos=o.pos;pm->strand=o.strand;pm->type=BWA_TYPE_MATESW;
    pm->score=(int)o.cost;pm->n_mm=o.n_mm;pm->n_gapo=o.n_gapo;pm->n_gape=o.n_gape;
    pm->ref_shift=(int)o.span-(int)pm->len;
    pm->mapQ=pm->seQ=pm->c1=pm->c2=0;
    pm->extra_flag&=~SAM_FPP;pa->extra_flag&=~SAM_FPP;
    return 1;
} catch(const std::bad_alloc &) {
    fprintf(stderr,"ERROR: --meth cannot allocate cap-rescue candidates\n");exit(1);
}

/* Mate rescue for one pair whose ends are complete and that qualifies (an end of MAPQ at least
 * SW_MIN_MAPQ, not a proper pair; standard pair type): bwa_paired_sw_core with the anchor's matrix
 * (hyp[] is each end's hypothesis), on p[] in place. Returns the rescued end, or -1, and sets *site
 * to the site allele the rescue substituted (--known-snvs), or -1. The caller gives the rescued end
 * its anchor's hypothesis. With fail set, what would stop the run (meth_sw_core's, or a rescued
 * cost past the record) sets *fail instead, and the result is not meaningful; a meth_sw_core
 * failure stops the rescue there, before p[] changes, and it returns -1. */
static int meth_mate_rescue(const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, const gap_opt_t *gopt,
                            const pe_opt_t *popt, const isize_info_t *ii, bwa_seq_t *const p[2],
                            const int hyp[2], int64_t *site, bool *fail = nullptr)
{
    const int64_t l_pac = ref->bns->l_pac;
    int rescued = -1;
    *site = -1;
    int n_cigar[2] = {0, 0}, mapQ = 0, mq_adjust[2] = {255, 255};
    int64_t site_used[2] = {-1, -1};
    int64_t beg[2], end[2];
    bwa_cigar_t *cigar[2] = {0, 0};
    uint32_t cnt[2];
    for (int k = 0; k < 2; ++k) {
        bwa_seq_t *pref = p[1 - k], *pmate = p[k];
        if (pref->type == BWA_TYPE_NO_MATCH) continue;
        ubyte_t *seq;
        if (pref->strand == 0) {
            aln_rescue_window((int64_t)pref->pos, true, pmate->len, ii, popt->exact_rescue_window, &beg[k], &end[k]);
            if (beg[k] < aln_rescue_window_floor(pref, popt)) beg[k] = aln_rescue_window_floor(pref, popt);
            if (end[k] > l_pac) end[k] = l_pac;
            seq = pmate->rseq;
        } else {
            aln_rescue_window(aln_rescue_anchor_end(pref, popt), false, pmate->len, ii, popt->exact_rescue_window,
                              &beg[k], &end[k]);
            if (beg[k] < 0) beg[k] = 0;
            if (end[k] > aln_rescue_window_ceiling(pref, popt)) end[k] = aln_rescue_window_ceiling(pref, popt);
            seq = pmate->seq;
            seq_reverse(pmate->len, seq, 0);
        }
        const int anchor_rid = bns_pos2rid(ref->bns, pref->pos);
        const int64_t beg0 = beg[k];
        std::vector<int64_t> keys; // --known-snvs: the window's site alleles
        if (ref->known_snvs && end[k] > beg0)
            aln_meth_window_sites(*ref, beg0, (int)std::min<int64_t>(end[k] - beg0, INT_MAX), &keys,
                                  anchor_rid); // meth_sw_core clips each trial to this contig too
        if (keys.empty()) {
            cigar[k] = meth_sw_core(ref, mo, hyp[1-k], anchor_rid, pmate->len, seq,
                                    &beg[k], end[k], &n_cigar[k], &cnt[k], nullptr, nullptr, -1, nullptr,
                                    nullptr, fail);
        } else { // the window as the reference, then with each site allele alone (aln_rescue_pick)
            std::vector<pe_rescue_trial_t> trials(keys.size() + 1, pe_rescue_trial_t{nullptr, 0, 0, beg0, 0, -1, 0});
            for (size_t t = 0; t < trials.size(); ++t) {
                pe_rescue_trial_t &x = trials[t];
                x.site = t ? keys[t - 1] : -1;
                x.cigar = meth_sw_core(ref, mo, hyp[1-k], anchor_rid, pmate->len, seq,
                                       &x.beg, end[k], &x.n_cigar, &x.cnt, nullptr, nullptr, x.site, &x.score,
                                       &x.tie, fail);
                if (fail && *fail) break; // the result is no longer meaningful: skip the other alleles
            }
            if (fail && *fail) {
                for (pe_rescue_trial_t &x : trials) free(x.cigar);
            } else {
                const int pick = aln_rescue_pick(trials.data(), (int)trials.size(), pref, popt);
                for (int t = 0; t < (int)trials.size(); ++t) {
                    if (t != pick) { free(trials[t].cigar); continue; }
                    cigar[k] = trials[t].cigar, n_cigar[k] = trials[t].n_cigar, cnt[k] = trials[t].cnt;
                    beg[k] = trials[t].beg, site_used[k] = trials[t].site;
                }
            }
        }
        if (fail && *fail) { // the result is not meaningful: release this pair's buffers and stop
            if (pref->strand == 1) seq_reverse(pmate->len, seq, 0);
            free(cigar[0]); free(cigar[1]);
            return -1;
        }
        if (cigar[k] && popt->short_insert && !aln_rescue_within_fragment(pref, beg[k], cigar[k], n_cigar[k])) {
            free(cigar[k]); cigar[k] = 0; n_cigar[k] = 0;
        }
        if (cigar[k] && pmate->type != BWA_TYPE_NO_MATCH) {
            int64_t s_old, s_new; int clip = 0;
            if (__cigar_op(cigar[k][0]) == 3) clip += __cigar_len(cigar[k][0]);
            if (__cigar_op(cigar[k][n_cigar[k] - 1]) == 3) clip += __cigar_len(cigar[k][n_cigar[k] - 1]);
            s_old = (int64_t)(((int64_t)pmate->n_mm * gopt->s_mm + (int64_t)pmate->n_gapo * gopt->s_gapo + (int64_t)pmate->n_gape * gopt->s_gape) / 3. * 8. + .499);
            s_new = (int64_t)(((int64_t)(cnt[k] >> 16) * gopt->s_mm + (int64_t)(cnt[k] >> 8 & 0xff) * gopt->s_gapo + (int64_t)(cnt[k] & 0xff) * gopt->s_gape + (int64_t)clip * gopt->s_mm) / 3. * 8. + .499);
            s_old += -4.343 * log(ii->ap_prior / l_pac);
            s_new += (int)(-4.343 * log(.5 * erfc(M_SQRT1_2 * 1.5) + .499));
            if (s_old < s_new) {
                mq_adjust[k] = (int)std::min<int64_t>(255, s_new - s_old);
                free(cigar[k]); cigar[k] = 0; n_cigar[k] = 0;
            } else mq_adjust[k] = (int)std::min<int64_t>(255, s_old - s_new);
        }
        if (pref->strand == 1) seq_reverse(pmate->len, seq, 0);
    }
    int k = -1;
    if (cigar[0] && cigar[1]) {
        k = p[0]->mapQ < p[1]->mapQ ? 0 : 1;
        mapQ = abs(p[1]->mapQ - p[0]->mapQ);
    } else if (cigar[0]) k = 0, mapQ = p[1]->mapQ;
    else if (cigar[1]) k = 1, mapQ = p[0]->mapQ;
    // an unmapped mate's pos is 0, which is not a placement: a rescue there still installs;
    // so does one at the mate's own start on the other strand (the rescue takes the strand
    // opposite the anchor's, so a mate on the anchor's strand is a different placement)
    if (k >= 0 && (p[k]->type == BWA_TYPE_NO_MATCH || p[k]->pos != (bwtint_t)beg[k] ||
                   p[k]->strand == p[1 - k]->strand)) {
        int tmp = (int)p[1 - k]->mapQ - p[k]->mapQ / 2 - 8;
        if (tmp <= 0) tmp = 1;
        if (mapQ > tmp) mapQ = tmp;
        p[k]->mapQ = p[1 - k]->mapQ = mapQ;
        p[k]->seQ = p[1 - k]->seQ = p[1 - k]->seQ < mapQ ? p[1 - k]->seQ : mapQ;
        if (p[k]->mapQ > mq_adjust[k]) p[k]->mapQ = mq_adjust[k];
        if (p[k]->seQ > mq_adjust[k]) p[k]->seQ = mq_adjust[k];
        free(p[k]->cigar); p[k]->cigar = cigar[k]; cigar[k] = 0;
        p[k]->n_cigar = n_cigar[k];
        p[k]->type = BWA_TYPE_MATESW;
        p[k]->pos = beg[k];
        p[k]->seQ = p[1 - k]->seQ;
        p[k]->strand = 1 - p[1 - k]->strand;
        p[k]->n_mm = cnt[k] >> 16; p[k]->n_gapo = cnt[k] >> 8 & 0xff; p[k]->n_gape = cnt[k] & 0xff;
        const int64_t cost=(int64_t)p[k]->n_mm*gopt->s_mm+(int64_t)p[k]->n_gapo*gopt->s_gapo+(int64_t)p[k]->n_gape*gopt->s_gape;
        if(cost>INT_MAX && !fail) { fprintf(stderr,"ERROR: --meth rescued cost exceeds record capacity\n"); exit(1); }
        if(cost>INT_MAX) *fail = true;
        p[k]->score=(int)std::min<int64_t>(cost,INT_MAX);
        p[k]->extra_flag |= SAM_FPP;
        p[1 - k]->extra_flag |= SAM_FPP;
        *site = site_used[k], rescued = k;
    }
    free(cigar[0]); free(cigar[1]);
    return rescued;
}

// --meth-mapq conversion-blind: what meth_blind_shadow knows of collapsed scoring's pairing.
enum meth_blind_shadow_t {
    METH_BLIND_NONE = 0, // nothing: the ends' caps are already set
    METH_BLIND_PAIRED,   // the collapsed state of the ends, after its pairing
    METH_BLIND_SAME      // collapsed's pairing is the genomic one: its state is the genomic pairing's
};
// The shadow pairing's buffers, reused across pairs.
struct meth_blind_scratch_t {
    std::vector<aln_meth_blind_row_t> rows[2];
    std::vector<bwt_aln1_t> a[2];
    std::vector<int32_t> span[2];
    std::vector<pair64_t> arr;
};
// The fields of a collapsed end at row m that pairing and mate rescue read (meth_set_main's).
static void meth_blind_set_row(bwa_seq_t *s, int *hyp, const aln_meth_blind_row_t &m)
{
    s->pos = m.pos; s->strand = m.strand; *hyp = m.hyp;
    s->n_mm = m.n_mm; s->n_gapo = m.n_gapo; s->n_gape = m.n_gape; s->score = m.cost;
    s->ref_shift = m.span - (int)s->len;
}
// --meth-mapq conversion-blind, a pair whose ends are complete and of which the genomic search maps
// at least one: the state a collapsed run gives the ends before its mate rescue (cs, each end's
// hypothesis in hyp), which the conversion-blind MAPQ caps each end by once that rescue is rerun.
// An end collapsed places (blind_main) starts at its main hit with collapsed's single-end MAPQ; an
// end it does not place is unmapped (cs NO_MATCH). With both ends placed it pairs collapsed's
// candidates: the mirror-free strata (each end's hits within the mirror-free selection, the cost
// cut blind_best + s_mm and the ceiling, at their mirror-free rows, aln_meth_blind_view, and
// blind_rows), in collapsed's order, with collapsed's
// insert size ii (same_ii: whether it is the genomic pairing's); with more than --max-occ loci on
// an end collapsed does not pair, and each end stays at its main hit. Pairing then reselects each
// end's row as the genomic pairing does (the first at its start and strand). Returns
// METH_BLIND_SAME when nothing differs from the genomic run (the same insert size, no mirror
// mismatch on any hit, no hit outside the mirror-free selection, no row only the mirror-free
// strata have, no moved row, neither single-end cap below its MAPQ), where collapsed's state is
// the genomic pairing's. Returns METH_BLIND_NONE, with both caps set to 0, when an end's
// mirror-free strata are unknown (blind_partial, blind_incomplete) or a
// row's cost is past the pairing record's 20 bits. Otherwise returns METH_BLIND_PAIRED, with
// cs[j].cigar null.
static meth_blind_shadow_t meth_blind_shadow(const aln_meth_ref_t *ref, const gap_opt_t *gopt, const pe_opt_t *popt,
                                             const isize_info_t *ii, bool same_ii, bwa_seq_t *const p[2],
                                             aln_meth_read_t *const r[2], bwa_seq_t cs[2], int hyp[2],
                                             meth_blind_scratch_t &sc)
{
    if (r[0]->blind_partial || r[1]->blind_partial || r[0]->blind_incomplete || r[1]->blind_incomplete) {
        r[0]->blind_cap = r[1]->blind_cap = 0;
        return METH_BLIND_NONE;
    }
    const bool gape = gopt->mode & BWA_MODE_GAPE;
    bool differs = !same_ii;
    for (int j = 0; j < 2 && !differs; ++j) {
        differs = !r[j]->blind_rows.empty() || !r[j]->blind_alt.empty() || r[j]->blind_cap < p[j]->mapQ;
        // a hit outside the mirror-free selection (past its cut, over its ceiling, or never reached)
        for (size_t x = 0; x < r[j]->hits.size() && !differs; ++x)
            differs = r[j]->hits[x].n_mirror > 0 || !aln_meth_blind_selected(*r[j], r[j]->hits[x], gopt->s_mm, gape);
    }
    if (!differs) return METH_BLIND_SAME;
    bool fits = true;
    for (int j = 0; j < 2; ++j) {
        cs[j] = *p[j];
        cs[j].cigar = nullptr; cs[j].n_cigar = 0;
        cs[j].extra_flag &= ~SAM_FPP;
        if (r[j]->blind_main < 0) { // collapsed leaves it unmapped
            cs[j].type = BWA_TYPE_NO_MATCH;
            cs[j].mapQ = cs[j].seQ = 0;
            hyp[j] = -1;
            continue;
        }
        cs[j].type = r[j]->blind_c1 > 1 ? BWA_TYPE_REPEAT : BWA_TYPE_UNIQUE;
        cs[j].mapQ = cs[j].seQ = meth_blind_main_mapq(r[j], p[j], gopt);
        meth_blind_set_row(&cs[j], &hyp[j], r[j]->blind_pick);
        fits = fits && (int64_t)r[j]->blind_c1 + r[j]->blind_c2 <= popt->max_occ;
    }
    if (r[0]->blind_main < 0 || r[1]->blind_main < 0 || !fits) return METH_BLIND_PAIRED; // no pairing
    sc.arr.clear();
    for (int j = 0; j < 2; ++j) {
        // the hits within the mirror-free selection (aln_meth_blind_selected: its cost cut and
        // ceiling, and reached by a run that stops on -R where this one goes on), in collapsed's
        // order as finishing sorts them, merged with blind_rows (sorted);
        // filled in place, without per-row vector appends
        const auto &hits = r[j]->hits;
        const auto &extra = r[j]->blind_rows;
        auto &rows = sc.rows[j];
        rows.resize(hits.size() + extra.size());
        size_t n_hits = 0;
        for (const aln_meth_hit_t &h : hits)
            if (aln_meth_blind_selected(*r[j], h, gopt->s_mm, gape)) rows[n_hits++] = aln_meth_blind_view(*r[j], h, gopt->s_mm);
        if (!std::is_sorted(rows.begin(), rows.begin() + n_hits, blind_collapsed_order))
            std::sort(rows.begin(), rows.begin() + n_hits, blind_collapsed_order);
        std::copy(extra.begin(), extra.end(), rows.begin() + n_hits);
        rows.resize(n_hits + extra.size());
        std::inplace_merge(rows.begin(), rows.begin() + n_hits, rows.end(), blind_collapsed_order);
        const size_t n = rows.size(), base = sc.arr.size();
        const bool with_span = popt->ref_span_insert;
        sc.a[j].resize(n);
        sc.span[j].resize(with_span ? n : 0);
        sc.arr.resize(base + n);
        bwt_aln1_t *a = sc.a[j].data();
        int32_t *span = sc.span[j].data();
        pair64_t *arr = sc.arr.data() + base;
        bool over = false;
        for (size_t x = 0; x < n; ++x) {
            const aln_meth_blind_row_t &o = rows[x];
            over |= o.cost > ((1 << 20) - 1);
            bwt_aln1_t b = bwt_aln1_t();
            b.n_mm = o.n_mm; b.n_gapo = o.n_gapo; b.n_gape = o.n_gape;
            b.score = (uint32_t)o.cost & ((1u << 20) - 1);
            a[x] = b;
            if (with_span) span[x] = o.span;
            arr[x].x = o.pos;
            arr[x].y = (uint64_t)x << 2 | (uint64_t)o.strand << 1 | (uint64_t)j;
        }
        // a cost past the pairing record's 20 bits stops a collapsed run (as below): unknown
        if (over) {
            r[0]->blind_cap = r[1]->blind_cap = 0;
            return METH_BLIND_NONE;
        }
        cs[j].aln = sc.a[j].data();
    }
    const int32_t *spans[2] = {sc.span[0].data(), sc.span[1].data()};
    bwa_seq_t *sp[2] = {&cs[0], &cs[1]};
    pair64_v v;
    v.a = sc.arr.data(); v.n = v.m = sc.arr.size();
    bwa_pe_pairing_same_contig(ref->bns, sp, &v, popt, std::min(gopt->s_mm, INT_MAX/10), ii,
                               popt->ref_span_insert ? spans : nullptr);
    // each end's row as aln_meth_pe_stage2 reselects it after pairing: the first at its start and
    // strand (with --ref-span-insert, also of its span and cost)
    for (int j = 0; j < 2; ++j) {
        cs[j].aln = p[j]->aln;
        for (const aln_meth_blind_row_t &o : sc.rows[j])
            if (o.pos == cs[j].pos && o.strand == (int)cs[j].strand
                && (!popt->ref_span_insert || (o.span - (int)cs[j].len == cs[j].ref_shift && o.cost == cs[j].score))) {
                meth_blind_set_row(&cs[j], &hyp[j], o);
                break;
            }
    }
    return METH_BLIND_PAIRED;
}

// --meth-mapq conversion-blind: collapsed's mate rescue of a pair, rerun with collapsed's matrices
// (cmo) and insert size (ii) from cs, its state before that rescue (with same, the genomic pairing's
// state, p, which this copies), as aln_meth_pe_stage2 runs it. Each end's blind_place_* get where
// collapsed then leaves it, and its MAPQ there (0 where it leaves the end unmapped). What would stop
// a collapsed run's rescue (a window past meth_sw_core's allocation bound, a rescue it cannot
// evaluate, a rescued cost past the record) leaves both at MAPQ 0 instead.
static void meth_blind_place(const aln_meth_ref_t *ref, const aln_meth_opt_t *cmo, const gap_opt_t *gopt,
                             const pe_opt_t *popt, const isize_info_t *ii, bwa_seq_t *const p[2],
                             aln_meth_read_t *const r[2], bwa_seq_t cs[2], int hyp[2], bool same)
{
    if (same)
        for (int j = 0; j < 2; ++j) {
            cs[j] = *p[j];
            cs[j].cigar = nullptr; cs[j].n_cigar = 0;
            hyp[j] = r[j]->hyp;
        }
    bool unknown = false;
    if (popt->is_sw && ii->avg >= 0.0 && popt->type == BWA_PET_STD
        && (cs[0].mapQ >= SW_MIN_MAPQ || cs[1].mapQ >= SW_MIN_MAPQ) && (cs[0].extra_flag & SAM_FPP) == 0) {
        bwa_seq_t *cp[2] = {&cs[0], &cs[1]};
        int64_t site;
        const int k = meth_mate_rescue(ref, cmo, gopt, popt, ii, cp, hyp, &site, &unknown);
        if (k >= 0) { free(cs[k].cigar); cs[k].cigar = nullptr; }
    }
    for (int j = 0; j < 2; ++j) {
        r[j]->blind_place_pos = cs[j].pos; r[j]->blind_place_strand = cs[j].strand;
        r[j]->blind_place_mapq = unknown || cs[j].type == BWA_TYPE_NO_MATCH ? 0 : cs[j].mapQ;
    }
}

void aln_meth_blind_isize(const aln_meth_ref_t *ref, const gap_opt_t *gopt, const pe_opt_t *popt, int n,
                          bwa_seq_t *seqs[2], aln_meth_read_t *const res[2], const uint8_t *excluded,
                          const isize_info_t *last_ii, isize_info_t *ii)
{
    // Each end's fields infer_isize reads, set to collapsed's single-end selection and then restored.
    struct saved_t { bwtint_t pos; int strand, mapq, ref_shift; };
    std::vector<saved_t> saved[2];
    std::vector<uint8_t> span_excluded;
    for (int j = 0; j < 2; ++j) {
        saved[j].resize(n);
        for (int i = 0; i < n; ++i) {
            bwa_seq_t *s = seqs[j] + i;
            const aln_meth_read_t &r = res[j][i];
            saved[j][i] = saved_t{s->pos, (int)s->strand, (int)s->mapQ, s->ref_shift};
            // An unknown selection supplies neither an observation nor a reference-span floor.
            if (r.blind_partial || r.blind_incomplete) {
                s->mapQ = 0;
                if (popt->ref_span_insert) {
                    if (span_excluded.empty()) span_excluded.resize(n, 0);
                    span_excluded[i] |= 1u << j;
                }
                continue;
            }
            const bool placed = s->type == BWA_TYPE_UNIQUE || s->type == BWA_TYPE_REPEAT
                || (s->type == BWA_TYPE_NO_MATCH && r.blind_main >= 0); // collapsed places it
            if (!placed || r.flags) continue;
            if (r.blind_main >= 0) {
                const aln_meth_blind_row_t &m = r.blind_pick;
                s->mapQ = meth_blind_main_mapq(&r, s, gopt);
                s->pos = m.pos; s->strand = m.strand; s->ref_shift = m.span - (int)s->len;
            }
        }
    }
    bwa_pe_isize_ref(ref->bns->l_pac, n, seqs, ii, popt, last_ii, ref->bns, 0, excluded,
                     span_excluded.empty() ? nullptr : span_excluded.data());
    for (int j = 0; j < 2; ++j)
        for (int i = 0; i < n; ++i) {
            bwa_seq_t *s = seqs[j] + i;
            s->pos = saved[j][i].pos; s->strand = saved[j][i].strand;
            s->mapQ = saved[j][i].mapq; s->ref_shift = saved[j][i].ref_shift;
        }
}

int aln_meth_pe_stage2(const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, const gap_opt_t *gopt, const pe_opt_t *popt,
					   const isize_info_t *ii, int n, bwa_seq_t *seqs[2], aln_meth_read_t *res[2],
					   uint64_t n_tot[2], uint64_t n_mapped[2], const isize_info_t *blind_ii)
{
	int cnt_chg = 0;
	// Complete means no lookup/work cutoff in configured discovery, not all genome hits.
	const int max_occ = popt->max_occ;
	std::vector<bwt_aln1_t> a[2];
	std::vector<int32_t> span[2]; // --ref-span-insert: each hit's reference span, for pairing
	std::vector<pair64_t> arr;
	meth_blind_scratch_t shadow; // --meth-mapq conversion-blind: the shadow pairing's buffers
	long n_blind_unknown = 0; // pairs with an end whose mirror-free strata are unknown
	kstring_t str = {0, 0, 0};
    std::vector<std::pair<int,int>> initial_selection(n);
    for(int i=0;i<n;++i) initial_selection[i]={res[0][i].main,res[1][i].main};
    // --meth-mapq conversion-blind: each end starts capped at its single-end conversion-blind
    // MAPQ (stage 1's selection); for a complete pair with a mapped end, where collapsed's pairing
    // and mate rescue leave each end (meth_blind_shadow, meth_blind_place) replaces that.
    const bool blind = meth_mapq_conversion_blind(&mo->m);
    // whether collapsed's insert size is the genomic pairing's (pairing reads every field)
    // (pairing reads low and high, and with high set avg, std and high_bayesian)
    const bool same_ii = !blind_ii || (blind_ii->low == ii->low && blind_ii->high == ii->high
        && (ii->high == 0 || (blind_ii->avg == ii->avg && blind_ii->std == ii->std
                              && blind_ii->high_bayesian == ii->high_bayesian)));
    // An end whose mirror-free strata are unknown (blind_partial, blind_incomplete) leaves the
    // pair's unknown, whether or not the pairing below runs: both ends get 0, without the shadow.
    if (blind)
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < 2; ++j) res[j][i].blind_cap = meth_blind_se_cap(res[j] + i, seqs[j] + i, gopt);
            const bool unknown = res[0][i].blind_partial || res[1][i].blind_partial || res[0][i].blind_incomplete
                || res[1][i].blind_incomplete;
            if (unknown) res[0][i].blind_cap = res[1][i].blind_cap = 0;
            n_blind_unknown += res[0][i].blind_incomplete || res[1][i].blind_incomplete;
        }
    // collapsed scoring's options, for its mate rescue (meth_blind_place): its matrices
    aln_meth_opt_t cmo;
    if (blind) {
        cmo = *mo;
        cmo.m.meth_scoring = MEM_METH_SCORING_COLLAPSED;
        cmo.m.meth_mapq = MEM_METH_MAPQ_SCORING;
        aln_meth_opt_finish(&cmo);
    }
	for (int i = 0; i < n; ++i) {
		bwa_seq_t *p[2] = {seqs[0] + i, seqs[1] + i};
		aln_meth_read_t *r[2] = {res[0] + i, res[1] + i};
		// Explicitly incomplete ends cannot be promoted by pairing or rescue.
		const bool incomplete = r[0]->flags || r[1]->flags;
		const bool mapped = (p[0]->type == BWA_TYPE_UNIQUE || p[0]->type == BWA_TYPE_REPEAT)
			&& (p[1]->type == BWA_TYPE_UNIQUE || p[1]->type == BWA_TYPE_REPEAT);
		// --meth-mapq conversion-blind: collapsed scoring's state of the ends before its mate rescue
		// (meth_blind_shadow), from where they start, for a complete pair the genomic search maps an
		// end of. An end the genomic search left unmapped is placed by collapsed when it has mirror-free
		// strata (rows -n or -k dropped only for their mirror mismatches).
		bwa_seq_t cs[2];
		int cs_hyp[2] = {-1, -1};
		const meth_blind_shadow_t shadow_st = blind && !incomplete
			&& (p[0]->type != BWA_TYPE_NO_MATCH || p[1]->type != BWA_TYPE_NO_MATCH)
			? meth_blind_shadow(ref, gopt, popt, blind_ii ? blind_ii : ii, same_ii, p, r, cs, cs_hyp, shadow)
			: METH_BLIND_NONE;
		// pairing on the retained stock-cost occurrences
		if (mapped) {
			if (!incomplete && (int)r[0]->hits.size() <= max_occ && (int)r[1]->hits.size() <= max_occ) {
				arr.clear();
				for (int j = 0; j < 2; ++j) {
					a[j].assign(r[j]->hits.size(), bwt_aln1_t());
					if (popt->ref_span_insert) {
						span[j].resize(r[j]->hits.size());
						for (size_t x = 0; x < r[j]->hits.size(); ++x) span[j][x] = r[j]->hits[x].span;
					}
					for (size_t x = 0; x < r[j]->hits.size(); ++x) {
						const aln_meth_hit_t &o = r[j]->hits[x];
						a[j][x].n_mm = o.n_mm; a[j][x].n_gapo = o.n_gapo; a[j][x].n_gape = o.n_gape;
						if (o.cost > ((1<<20)-1)) {
                            fprintf(stderr, "ERROR: --meth pairing cost exceeds record capacity\n"); exit(1);
                        }
                        a[j][x].score = o.cost;
						pair64_t q;
						q.x = o.pos;
						q.y = (uint64_t)x << 2 | (uint64_t)o.strand << 1 | (uint64_t)j;
						arr.push_back(q);
					}
				}
				pair64_v v;
				const int32_t *spans[2] = {span[0].data(), span[1].data()};
				v.a = arr.data(); v.n = v.m = arr.size();
				bwt_aln1_t *save[2] = {p[0]->aln, p[1]->aln};
				p[0]->aln = a[0].data(); p[1]->aln = a[1].data();
                // Stock multiplies s_mm by ten; clamp only above all representable pair-score gaps.
                cnt_chg += bwa_pe_pairing_same_contig(ref->bns, p, &v, popt,
                                                     std::min(gopt->s_mm, INT_MAX/10), ii,
                                                     popt->ref_span_insert ? spans : nullptr);
				p[0]->aln = save[0]; p[1]->aln = save[1];
				// the ends' new loci (pairing may move either): their hypotheses and gaps. With
				// --ref-span-insert pairing installs the selected hit's cost and span even when the end
				// keeps its start and strand, so match those too rather than the first hit there.
				for (int j = 0; j < 2; ++j) {
					for (size_t x = 0; x < r[j]->hits.size(); ++x) {
						const aln_meth_hit_t &o = r[j]->hits[x];
						if (o.pos == p[j]->pos && o.strand == (int)p[j]->strand
						    && (!popt->ref_span_insert
						        || ((int)o.span - (int)p[j]->len == p[j]->ref_shift && (int)o.cost == p[j]->score))) {
							r[j]->main = (int)x; r[j]->hyp = o.hyp;
                            p[j]->n_mm=o.n_mm; p[j]->n_gapo=o.n_gapo; p[j]->n_gape=o.n_gape;
                            p[j]->score=(int)o.cost;
                            p[j]->ref_shift=(int)o.span-(int)p[j]->len;
							break;
						}
					}
				}
                // Summing unchanged ends' qualities is not independent evidence for a conversion choice.
                // Compare owned selections: an unchanged end can also start with seQ=0.
                for (int j = 0; j < 2; ++j)
                    if (r[j]->n_conv_moved && r[j]->main == (j ? initial_selection[i].second : initial_selection[i].first) && p[j]->mapQ > conv_mapq_cap(r[j]->conv_gap))
                        p[j]->mapQ = conv_mapq_cap(r[j]->conv_gap);
				xassert(!((p[0]->extra_flag & SAM_FPP) && r[0]->hyp != r[1]->hyp), "a proper pair's ends must share a hypothesis");
			}
		}
		// collapsed's mate rescue, rerun from that state with collapsed's matrices and insert size,
		// and where it leaves each end (meth_blind_place): an end is capped at collapsed's MAPQ where
		// collapsed places it as the genomic run finally does, else 0
		if (shadow_st != METH_BLIND_NONE)
			meth_blind_place(ref, &cmo, gopt, popt, blind_ii ? blind_ii : ii, p, r, cs, cs_hyp,
			                 shadow_st == METH_BLIND_SAME);
	}
    if(popt->is_sw && ii->avg>=0 && popt->type==BWA_PET_STD)
        for(int i=0;i<n;++i) {
            bwa_seq_t *p[2]={seqs[0]+i,seqs[1]+i};
            aln_meth_read_t *r[2]={res[0]+i,res[1]+i};
            const bool cap0=r[0]->flags&ALN_METH_BIND_BEST,cap1=r[1]->flags&ALN_METH_BIND_BEST;
            if(cap0!=cap1) cnt_chg+=meth_cap_rescue(ref,mo,gopt,ii,p,r,cap0?0:1,popt->short_insert,
                                                popt->ref_span_insert,popt->exact_rescue_window);
        }
	// mate rescue (bwa_paired_sw_core with the anchor's matrix; the rescued mate takes its hypothesis)
	if (popt->is_sw && ii->avg >= 0.0) {
		for (int i = 0; i < n; ++i) {
			bwa_seq_t *p[2] = {seqs[0] + i, seqs[1] + i};
			aln_meth_read_t *r[2] = {res[0] + i, res[1] + i};
			if (r[0]->flags || r[1]->flags) continue;
			if (!((p[0]->mapQ >= SW_MIN_MAPQ || p[1]->mapQ >= SW_MIN_MAPQ) && (p[0]->extra_flag & SAM_FPP) == 0)) continue;
			const int is_singleton = (p[0]->type == BWA_TYPE_NO_MATCH || p[1]->type == BWA_TYPE_NO_MATCH) ? 1 : 0;
			++n_tot[is_singleton];
			if (popt->type != BWA_PET_STD) continue;
			const int hyp[2] = {r[0]->hyp, r[1]->hyp};
			int64_t site;
			const int k = meth_mate_rescue(ref, mo, gopt, popt, ii, p, hyp, &site);
			if (k >= 0) {
				++n_mapped[is_singleton];
				r[k]->hyp = r[1 - k]->hyp; // the rescued mate is on the anchor's genome strand
				r[k]->ks_site = site;
			}
		}
	}
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < 2; ++j) {
            bwa_seq_t *s = seqs[j] + i;
            aln_meth_read_t *r = res[j] + i;
            // Rescue must not inflate an unchanged conversion-selected anchor either. A rescued
            // (MATESW) end has left its conversion-selected locus (r->main is stale for it): its
            // MAPQ comes from the pair and is already bounded by the capped anchor's.
            if (r->n_conv_moved && s->type != BWA_TYPE_MATESW &&
                r->main == (j ? initial_selection[i].second : initial_selection[i].first) &&
                s->mapQ > conv_mapq_cap(r->conv_gap)) s->mapQ = conv_mapq_cap(r->conv_gap);
            // Where collapsed's state is known (meth_blind_place), an end is capped at collapsed's
            // MAPQ where collapsed leaves it at this end's start and strand, else 0. Otherwise
            // (no shadow: an incomplete end, or unknown strata or costs, which set the caps) a
            // rescued (MATESW) end, which has no strata of its own, takes its anchor's cap.
            if (blind) {
                int cap = r->blind_cap;
                if (r->blind_place_mapq >= 0)
                    cap = r->blind_place_pos == s->pos && r->blind_place_strand == (int)s->strand ? r->blind_place_mapq : 0;
                else if (s->type == BWA_TYPE_MATESW) cap = res[1 - j][i].blind_cap;
                meth_apply_blind_cap(s, r, cap);
            }
            int lim = popt->n_multi;
            if (!(s->extra_flag & SAM_FPP) && seqs[1-j][i].type != BWA_TYPE_NO_MATCH)
                lim = (int64_t)s->c1 + s->c2 - 1 > popt->N_multi ? popt->n_multi : popt->N_multi;
            if (s->type == BWA_TYPE_MATESW) {
                seq_reverse(s->len, s->seq, 0);
                int nm;
                s->md = meth_cal_md(ref, mo, r->hyp, s->n_cigar, s->cigar, s->len, s->pos,
                                    s->strand ? s->rseq : s->seq, &str, &nm);
                if (nm > 4095) { fprintf(stderr, "ERROR: --meth rescued NM exceeds capacity\n"); exit(1); }
                s->nm = nm;
                std::vector<uint32_t> cigar;
                for (int k = 0; k < s->n_cigar; ++k) {
                    const int op = __cigar_op(s->cigar[k]);
                    cigar.push_back((uint32_t)__cigar_len(s->cigar[k]) << 4 | (op == FROM_S ? 4 : op));
                }
                free(s->cigar);
                s->cigar = legacy_cigar(cigar, &s->n_cigar, s->len, s->full_len, s->strand);
                s->len = s->full_len;
            } else meth_emit(ref, mo, lim, 1, s, r);
        }
    }
	if (blind && bwa_verbose >= 4)
		fprintf(stderr, "[M::aln] --meth-mapq conversion-blind: %ld of %d pairs have an end whose mirror-free strata the cuts may have pruned (both ends capped to 0)\n",
				n_blind_unknown, n);
	free(str.s);
	return cnt_chg;
}

/* ---------------------------------------------------------------------------------------------
 * Output
 * ------------------------------------------------------------------------------------------- */

// SEQ text for a --meth record. aln reads a FASTQ '-' as code 5 (upstream's table, kept for
// stock parity); stock prints it as a NUL byte. --meth records have no stock counterpart, so
// any code above 3 is printed as N.
static void meth_seq_text(std::string *out, const bwa_seq_t *p)
{
	out->clear();
	out->reserve(p->full_len);
	if (p->strand == 0) for (int i = 0; i < (int)p->full_len; ++i) out->push_back("ACGTN"[std::min<ubyte_t>(p->seq[i], 4)]);
	else for (int i = (int)p->full_len - 1; i >= 0; --i) out->push_back("TGCAN"[std::min<ubyte_t>(p->seq[i], 4)]);
}
static void meth_print_seq(kstring_t *out, const bwa_seq_t *p)
{
	std::string text;
	meth_seq_text(&text, p);
	kputsn(text.data(), (int)text.size(), out);
}

void aln_meth_print_sam1(kstring_t *out, const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, bwa_seq_t *p,
						 const aln_meth_read_t *r, int read_no, const bwa_seq_t *mate, int mode, int max_top2)
{
	const bntseq_t *bns = ref->bns;
	const char *xr = read_no ? "CT" : "GA";
	int j;
	if (p->type != BWA_TYPE_NO_MATCH || (mate && mate->type != BWA_TYPE_NO_MATCH)) {
		int seqid, nn, am = 0, flag = p->extra_flag;
		if (p->type == BWA_TYPE_NO_MATCH) {
			p->pos = mate->pos;
			p->strand = mate->strand;
			flag |= SAM_FSU;
			j = 1;
		} else j = (int)(pos_end(p) - p->pos);
		nn = aln_bns_cnt_ambi(bns, p->pos, j, &seqid);
		const int rec_seqid = seqid; // the XA loop below reuses seqid for the other hits' contigs
		if (p->type != BWA_TYPE_NO_MATCH && (uint64_t)p->pos + (uint64_t)j - (uint64_t)bns->anns[seqid].offset > (uint64_t)bns->anns[seqid].len)
			flag |= SAM_FSU;
		if (p->strand) flag |= SAM_FSR;
		if (mate) {
			if (mate->type != BWA_TYPE_NO_MATCH) {
				if (mate->strand) flag |= SAM_FMR;
			} else flag |= SAM_FMU;
		}
		const int mapped = p->type != BWA_TYPE_NO_MATCH && !(flag & SAM_FSU);
		int hyp = -1;
		if (p->type != BWA_TYPE_NO_MATCH) hyp = r->hyp;
		if (mapped && mo->m.meth_set_as_failed && ((mo->m.meth_set_as_failed == 'f') == (hyp == 1))) flag |= 0x200;
		kputs(p->name, out); kputc('\t', out); kputl(flag, out); kputc('\t', out);
		kputs(bns->anns[seqid].name, out); kputc('\t', out);
		kputl((long)(p->pos - bns->anns[seqid].offset + 1), out); kputc('\t', out);
		kputl(p->mapQ, out); kputc('\t', out);
		if (p->cigar) {
			for (j = 0; j != p->n_cigar; ++j) { kputl(__cigar_len(p->cigar[j]), out); kputc("MIDS"[__cigar_op(p->cigar[j])], out); }
		} else if (p->type == BWA_TYPE_NO_MATCH) kputc('*', out);
		else { kputl(p->len, out); kputc('M', out); }
		if (mate && mate->type != BWA_TYPE_NO_MATCH) {
			int m_seqid;
			long long isize;
			am = mate->seQ < p->seQ ? mate->seQ : p->seQ;
			aln_bns_cnt_ambi(bns, mate->pos, mate->len, &m_seqid);
			kputc('\t', out); kputs((seqid == m_seqid) ? "=" : bns->anns[m_seqid].name, out); kputc('\t', out);
			isize = (seqid == m_seqid) ? pos_5(mate) - pos_5(p) : 0;
			if (p->type == BWA_TYPE_NO_MATCH) isize = 0;
			kputl((long)(mate->pos - bns->anns[m_seqid].offset + 1), out); kputc('\t', out);
			kputl((long)isize, out); kputc('\t', out);
		} else if (mate) {
			kputs("\t=\t", out); kputl((long)(p->pos - bns->anns[seqid].offset + 1), out); kputs("\t0\t", out);
		} else kputs("\t*\t0\t0\t", out);
		meth_print_seq(out, p);
		kputc('\t', out);
		if (p->qual) {
			if (p->strand) seq_reverse(p->len, p->qual, 0);
			kputs((const char*)p->qual, out);
		} else kputc('*', out);
		if (bwa_rg_id[0]) { kputs("\tRG:Z:", out); kputs(bwa_rg_id, out); }
		if (p->bc[0]) { kputs("\tBC:Z:", out); kputs(p->bc, out); }
		if (p->clip_len < (int)p->full_len) { kputs("\tXC:i:", out); kputl(p->clip_len, out); }
		if (p->type != BWA_TYPE_NO_MATCH) {
			char XT = "NURM"[p->type];
			if (nn > 10) XT = 'N';
			kputs("\tXT:A:", out); kputc(XT, out); kputc('\t', out);
			kputs((mode & BWA_MODE_COMPREAD) ? "NM" : "CM", out); kputs(":i:", out); kputl(p->nm, out);
			if (nn) { kputs("\tXN:i:", out); kputl(nn, out); }
			if (mate) { kputs("\tSM:i:", out); kputl((int)p->seQ, out); kputs("\tAM:i:", out); kputl(am, out); }
			if (p->type != BWA_TYPE_MATESW && !r->flags) {
				kputs("\tX0:i:", out); kputl((int)p->c1, out);
				if ((int)p->c1 <= max_top2 && r->cert != ALN_METH_CERT_SATURATED) { kputs("\tX1:i:", out); kputl((int)p->c2, out); }
			}
			if (r->yq >= 0) { kputs("\tYQ:i:", out); kputl(r->yq, out); }
			if (p->md) { kputs("\tMD:Z:", out); kputs(p->md, out); }
			if (p->n_multi && !partial_xa(r)) {
				kputs("\tXA:Z:", out);
				for (int i = 0; i < p->n_multi; ++i) {
					bwt_multi1_t *q = p->multi + i;
					j = (int)(pos_end_multi(q, p->len) - q->pos);
					nn = aln_bns_cnt_ambi(bns, q->pos, j, &seqid);
					kputs(bns->anns[seqid].name, out); kputc(',', out); kputc(q->strand ? '-' : '+', out);
					kputl((long)(q->pos - bns->anns[seqid].offset + 1), out); kputc(',', out);
					if (q->cigar) {
						for (int k = 0; k < (int)q->n_cigar; ++k) { kputl(__cigar_len(q->cigar[k]), out); kputc("MIDS"[__cigar_op(q->cigar[k])], out); }
					} else { kputl(p->len, out); kputc('M', out); }
					kputc(',', out); kputl(q->gap + q->mm, out); kputc(';', out);
				}
			}
		}
		if (mo->m.meth_tags & MEM_METH_TAG_XR) { kputs("\tXR:Z:", out); kputs(xr, out); }
		if (mapped && hyp >= 0) {
			if (mo->m.meth_tags & MEM_METH_TAG_XG) { kputs("\tXG:Z:", out); kputs(hyp ? "CT" : "GA", out); }
			if (mo->m.meth_tags & MEM_METH_TAG_XM) {
				// BAM CIGAR ops (S is 4 in BAM, 3 in aln's FROM_S)
				std::vector<uint32_t> bc;
				if (p->cigar) {
					for (int k = 0; k < p->n_cigar; ++k) {
						const int op = __cigar_op(p->cigar[k]);
						bc.push_back((uint32_t)__cigar_len(p->cigar[k]) << 4 | (uint32_t)(op == FROM_S ? 4 : op));
					}
				} else bc.push_back((uint32_t)p->len << 4);
				std::string seq_text;
				meth_seq_text(&seq_text, p);
				char *xm = meth_build_xm(bns, ref->pac, rec_seqid, (int64_t)(p->pos - bns->anns[rec_seqid].offset), hyp == 1,
										 bc.data(), (int)bc.size(), seq_text.c_str(), (int)p->full_len, (meth_chem_t)mo->m.meth_chem);
				if (xm) { kputs("\tXM:Z:", out); kputs(xm, out); }
			}
		}
		kputc('\n', out);
	} else {
		int flag = p->extra_flag | SAM_FSU;
		if (mate && mate->type == BWA_TYPE_NO_MATCH) flag |= SAM_FMU;
		kputs(p->name, out); kputc('\t', out); kputl(flag, out); kputs("\t*\t0\t0\t*\t*\t0\t0\t", out);
		meth_print_seq(out, p);
		kputc('\t', out);
		if (p->qual) {
			if (p->strand) seq_reverse(p->len, p->qual, 0);
			kputs((const char*)p->qual, out);
		} else kputc('*', out);
		if (bwa_rg_id[0]) { kputs("\tRG:Z:", out); kputs(bwa_rg_id, out); }
		if (p->bc[0]) { kputs("\tBC:Z:", out); kputs(p->bc, out); }
		if (p->clip_len < (int)p->full_len) { kputs("\tXC:i:", out); kputl(p->clip_len, out); }
		if (mo->m.meth_tags & MEM_METH_TAG_XR) { kputs("\tXR:Z:", out); kputs(xr, out); }
		kputc('\n', out);
	}
}

} // namespace bwa_aln
