/* SPDX-License-Identifier: MIT */
/* `aln --known-snvs`: the known SNV sites a run places reads against. New code. */
#ifndef BWA_MEM3_ALN_KNOWN_SNVS_H
#define BWA_MEM3_ALN_KNOWN_SNVS_H

#include <atomic>
#include "../bntseq.h"
#include "bwtaln.h"
#include "bwape.h"

#include <cstdint>
#include <string>
#include <vector>

class FMI_search;

namespace bwa_aln {

struct bwt_t;

/* One allele at one position: 0-based position on its contig, REF and ALT as 2-bit codes (A=0,
 * C=1, G=2, T=3). A multi-allelic record gives one entry per ALT at the same position; they are
 * alternatives, never combined into one haplotype. */
struct ks_site_t {
	int64_t pos;
	uint8_t ref, alt;
};

struct ks_sites_t {
	std::vector<std::vector<ks_site_t>> by_contig; // bns->n_seqs lists, each sorted by (pos, alt)
	int64_t n_sites = 0;       // alleles kept
	int64_t n_records = 0;     // VCF records read
	int64_t n_not_snv = 0;     // alleles skipped: not a single-base substitution (indel, MNV, symbolic)
	int64_t n_duplicate = 0;   // alleles skipped: the same position and ALT as an earlier record

	bool empty() const { return n_sites == 0; }
};

/* Loads the biallelic and multi-allelic SNVs of a VCF or BCF (optionally compressed) against the
 * reference `bns`/`pac` (the original reference under --meth). FILTER is ignored. A record whose
 * CHROM is not a reference contig, or whose REF base differs from the reference (or falls in an
 * ambiguous N run), is an error naming it. Returns 0, or -1 with an error on stderr. */
int ks_load(const char *path, const bntseq_t *bns, const uint8_t *pac, ks_sites_t *out);

/* Half-width of an ALT window: a read that fits one (ks_fits_window) and covers a site lies inside
 * its window. Longer reads are searched too, but ordinary placement override falls back to stock
 * and the --meth main search takes no cuts; methylation genomic refinement and paired rescue have
 * separate bounds. */
#define KS_WINDOW_HALF 160

/* Whether a read of len bases fits an ALT window under the search options opt. A window is the
 * 2 * KS_WINDOW_HALF + 1 bases around its site, so it holds every placement over the site that
 * spans at most KS_WINDOW_HALF + 1 bases. A placement spans len plus its deleted bases, at most one
 * per gap open and gap extension opt allows, so a read fits when len + max(0, -o - 1) + max(0, -e)
 * <= KS_WINDOW_HALF (exact for -o >= 1; under -o 0, which allows no gap, a base short). Then each
 * placement of the read that covers a site lies inside that site's window and the window index
 * holds it. */
static inline bool ks_fits_window(int64_t len, const gap_opt_t *opt)
{
	return len + (opt->max_gapo > 1 ? opt->max_gapo - 1 : 0) + (opt->max_gape > 0 ? opt->max_gape : 0) <= KS_WINDOW_HALF;
}

/* --known-snvs under --meth: the seed (starting best) of a read's ALT-window search, from upper, an
 * upper bound U on the read's final best B_f (its probe's cheapest verified row, INT64_MAX: none).
 * Every capped read, single-end or paired, takes U + M, so its window search stops at U + 2M. The
 * read then finishes as with a window search that ran uncapped to its own stop:
 * - B_f <= U. The probe's rows are the first rows of the main search's first hit (its exact
 *   stratum), and the main search looks up at least as many of them (aln_meth_flush_parked).
 * - The read retains only rows within B_f + M <= U + M (the finish's score cut), each scored on the
 *   reference or with one site's ALT in place. A window is the reference with one site's ALT in
 *   place, so a row costs the same there as with that ALT credited, and within M of its cost on the
 *   reference: one column differs.
 * - So a retained row credited an ALT costs at most U + M in that ALT's window, and a retained
 *   reference row over a site at most U + 2M in that site's window: the window search reaches both.
 * - A window row above U + 2M gives no retained row. It costs more than U + M on the reference. With
 *   another site's ALT credited it could cost U + M or less, but that site's window then holds it at
 *   that cost (the read fits its windows), so the window search's own best is at most U + M and its
 *   cut at most U + 2M: it never kept the row. Without such rows the retained rows are the same, and
 *   so are X0, X1, XA and the rows pairing uses.
 * - The capped search is complete below min(U + M, its own best) + M + 1, above every cost the
 *   finish audit asks for (B_f + M), so the cap adds no audit failure. It does less work than an
 *   uncapped search, so it can finish within -m where that one runs out and leaves the read
 *   incomplete.
 * - Under --meth-mapq conversion-blind the same holds for the mirror-free strata (meth_blind_strata).
 *   They need window rows up to B_mf + M on mirror-free costs, where B_mf <= B_f <= U, so a row they
 *   need costs at most U + 2M mirror-free in its window, and its converted score is at most that:
 *   the capped search reaches it, and the mirror table's cut (store_mirror_row, past the search's
 *   best + M) keeps it. The horizon is above B_mf + M as above, so for a read whose main search
 *   completes the cap leaves no strata unknown that an uncapped search leaves known. A read the
 *   main search leaves incomplete with no row has no B_f to bound U: if its capped window search
 *   found no row either, its finite horizon leaves the strata unknown (meth_blind_strata, cap 0).
 * The seed is U + M, not U, because a main search that stops on -R keeps only the rows it found and
 * the window search's, and both paired-end pairing and single-end XA output use a reference row
 * within B_f + M that only a window holds, at up to U + 2M.
 * B_f <= U needs the main search to finish the exact stratum the probe walked. A read whose main
 * search runs out of -m entries first can end with B_f > U; it is incomplete either way, and the
 * bound can change the placement it reports.
 * A read that does not fit an ALT window (ks_fits_window) can cover a site outside that site's
 * window, so it can need a row that only another site's window holds, at up to 2M more: it runs
 * unbounded (INT64_MAX), as does a read with no bound. Under --meth-context cpg an ALT can relabel
 * its neighbour's CpG, changing two columns, so ks_meth_search runs no probe there and every read
 * runs unbounded. */
static inline int64_t ks_meth_window_seed(int64_t upper, int len, const gap_opt_t *opt)
{
	if (upper == INT64_MAX || !ks_fits_window(len, opt)) return INT64_MAX;
	return upper + opt->s_mm;
}

/* One ALT window: the reference [beg, beg + len) of contig rid with the ALT of one site in place. */
struct ks_window_t {
	int rid;
	int64_t beg;
	int32_t len;
	int64_t site_pos; // the site, 0-based on rid
	uint8_t alt;
	// Original genomic neighbors, not indexed text; 4 means absent or ambiguous.
	uint8_t left_flank, right_flank;

	// Preserve five-field brace construction under C++11, with unknown exterior context.
	ks_window_t(int rid_ = 0, int64_t beg_ = 0, int32_t len_ = 0, int64_t site_pos_ = 0, uint8_t alt_ = 0)
		: rid(rid_), beg(beg_), len(len_), site_pos(site_pos_), alt(alt_), left_flank(4), right_flank(4) {}
};

/* The ALT windows of a site set and their FM-index, built and held entirely in memory (no files,
 * no temporary directory). Window i is contig i of the index. */
struct ks_windows_t {
	std::vector<ks_window_t> win;
	::FMI_search *fmi = nullptr;
	bwt_t *bwt = nullptr;
	const bntseq_t *bns = nullptr;       // the window index's contigs (one per window)
	struct aln_meth_ref_t *mref = nullptr; // --meth: the windows' converted index as a reference
	bool from_cache = false;               // the FM-index was read from --known-snvs-cache
};

/* Builds one window per site allele from `pac` (its stored bases, so N runs carry the main index's
 * fill) and indexes them in memory: the windows as a forward-only reference (ks_windows_ref), the
 * FM-index from libsais, adopted by an FMI_search. Under `meth` the FM-index is built over the
 * converted windows (ks_windows_meth_convert) and `mref` holds the original windows; no
 * original-alphabet window index is built. With `cache_path` the FM-index is read from that file
 * when it was written for the same indexed text (a 128-bit hash of it, its length, the SA sample
 * rate and the mode) and passes its checksum; otherwise it is built as above and the file
 * rewritten (a failed write is a warning). Either way the index is the same. Returns 0, or -1 with
 * an error on stderr. */
int ks_windows_build(const ks_sites_t *sites, const bntseq_t *bns, const uint8_t *pac, int n_threads,
					 int meth, ks_windows_t *out, const char *cache_path = nullptr);

/* The windows as a forward-only reference: bns (one contig `w<i>` per window, with the
 * reference's ambiguity holes that fall in it, translated to window coordinates; other fields as
 * bns_restore gives) and pac (l_pac/4+1 bytes, as bwa_idx_load_ele loads; a hole's bases are the
 * main index's fill). Caller owns both (bns_destroy / free). */
void ks_windows_ref(const std::vector<ks_window_t> &win, const bntseq_t *bns, const uint8_t *pac,
					bntseq_t **out_bns, uint8_t **out_pac);
/* --meth: per window `r<name>` (G->A) then `f<name>` (C->T), the layout aln_meth_ref_load checks.
 * Converts the packed codes as stored, a hole's fill included (as `index --meth` converts the
 * main index's fill); the holes themselves are kept on the original windows, for scoring. */
void ks_windows_meth_convert(const bntseq_t *orig_bns, const uint8_t *orig_pac, bntseq_t **conv_bns,
							 uint8_t **conv_pac);

/* --meth: the candidate windows (original reference, rid = contig) of the hits a read's search on
 * the converted window index found that cover their window's site, then, under --meth-mapq
 * conversion-blind, its mirror table's rows (blind candidates), with that search's horizon, flags
 * and blind_partial (aln_meth_extra_t). */
void ks_meth_candidates(const ks_windows_t *w, const bntseq_t *bns, const struct aln_meth_read_t &wres,
						struct aln_meth_extra_t *out);
void ks_windows_free(ks_windows_t *w);

/* The options a read's plain (not --meth) ALT-window search runs with: the user's, so it takes
 * stock's cuts (score cut, top-2 ceiling and -R stop) from its own first hit, and ks_merge runs it
 * again when those cuts may have left out hits the merged set keeps (ks_cuts_too_tight). Under -N,
 * which takes no ceiling or score cut, it also takes no -R stop and runs to -n. Under positive -e,
 * without -N, it takes no ceiling either (BWA_MODE_KEEP_DIFF): the ceiling would also shorten the
 * deletions it can find, which the merged set counts as one difference; the merge applies the
 * ceiling. Under -N the options are stock's but for -R: the merge keeps every hit within -n there,
 * so stock's duplicate check and interval shadowing hold as they are. */
gap_opt_t ks_window_opt(const gap_opt_t &opt);

/* Whether a read's plain ALT-window search, under the user's options opt, keeps the read's
 * difference budget on its first hit instead of taking the top-2 ceiling: under positive -e
 * (BWA_MODE_GAPE clear) without -N. Under -N no search takes a ceiling and the merge keeps every
 * hit within -n, so there is nothing to keep and stock's hit rules stay as they are. The one rule
 * for every side: ks_window_opt sets BWA_MODE_KEEP_DIFF from it, ks_cuts_too_tight counts no
 * ceiling against such a window search, ks_research sets the bit from it, and ks_merge runs the
 * main search again for a contributing read whose first hit took a ceiling below its -n. */
static inline bool ks_window_keeps_diff(const gap_opt_t *opt)
{
	return !(opt->mode & (BWA_MODE_GAPE | BWA_MODE_NONSTOP));
}

struct aln_opt_t;
struct aln_dup_state_t;
struct aln_meth_read_t;
/* --meth with --known-snvs (o->ks_windows set; without it, the genomic search alone): reads
 * [0, n) searched on the ALT-window index, a candidate generator, then on the converted index
 * `bwt` with each read's window candidates (aln_meth_extra_t: rows, horizon, flags and
 * blind_partial), scored before its first step. The window horizon must be strictly above B + M
 * even after -R; under -N or without a retained row, any finite horizon is insufficient. A failed
 * finish-time audit reports the read incomplete with the window search's flags. Arguments and
 * the return value are aln_meth_search_batch's; window_dup is the window search's duplicate state.
 * The window search is capped from a probe of the main search (ks_meth_window_seed). */
int ks_meth_search(const aln_opt_t *o, const bwt_t *bwt, int n, bwa_seq_t *seqs, int read_no, int64_t ord,
				   int keep, aln_dup_state_t *dup, aln_dup_state_t *window_dup, aln_meth_read_t *res);

/* Which of a read's two plain searches ks_cuts_too_tight checks. */
enum ks_search_t {
	KS_MAIN_SEARCH = 0, // on the reference
	KS_WINDOW_SEARCH,   // on the ALT-window index
};

/* Without --meth: whether a read's main or ALT-window search (`search`), with hits a/n and top2b
 * (it ended on its -R stop), took cuts from its own first hit (the top-2 ceiling, which the window
 * search does not take under positive -e, ks_window_opt; the -R stop on its best stratum; for the
 * window search, its score cut) that may have left out hits the merged set keeps, whose best is
 * best and whose cap on differences is cap. The main search's score cut
 * (its best + M) never does: no merged best is above its own. A window search's own best can be
 * below the merged best, when it is a row running from one window into the next (the window index
 * holds them back to back), which the merge drops; that always counts. An -R stop counts when the
 * merged best + M is above the search's own best and, for the main search, the merged best is
 * below it; for a window search it counts also at its own best, since its -R counts one locus once
 * per window holding it. Under -N there is no ceiling or score cut and the merge keeps every hit
 * within -n, so only a main search's -R stop counts, when the merged best ties or improves on its
 * own; the window search takes no -R stop under -N (ks_window_opt), so it never counts. ks_merge
 * then runs that search again (ks_research), unless the read's first genomic or ALT-window search
 * stopped at -m (ks_merge). */
bool ks_cuts_too_tight(const gap_opt_t *opt, int max_diff, const bwt_aln1_t *a, int n, bool top2b, int best, int cap,
					   ks_search_t search);

/* What ks_override did to a read. */
enum ks_outcome_t {
	KS_UNTOUCHED = 0,   // no window hit within the searches' cuts covers its site: stock result
	KS_SAME,            // window hits cover a site but change no hit's cost (under positive -e,
	                    // also those of a second main search run only for the deletion bound,
	                    // ks_merge): stock result
	KS_CREDITED,        // placement, counts and MAPQ recomputed with the ALT credited
	KS_INCOMPLETE,      // too many hits to expand, a read too long for its window, or a genomic or
	                    // window search (or one run again) stopped at -m: stock result. A read whose
	                    // first search stopped at -m is not searched again on either index.
	KS_N_OUTCOMES
};

/* Crediting for one single-end read after bwa_cal_pac_pos (stock position and MAPQ set) and
 * before bwa_refine_gapped. `s->aln` holds the main search's hits; win_aln/win_n the same read's
 * hits on the window index (win_top2b: that search ended on its -R stop). Window hits that cover
 * their window's site join the main hits; per locus the lower search score wins; then c1/c2, the
 * primary (the stock one when still among the best, else a per-read draw, never drand48), MAPQ
 * (bwa_approx_mapQ) and the alternative hits are recomputed with aln's cuts (score <= best +
 * mismatch penalty, differences <= min(max_diff, best's + 1)), applied before the main intervals
 * are expanded. *alt_site is the site allele (aln_site_key) whose ALT the new primary's cost
 * assumes, or -1. */
/* Paired end: `hits` gets the kept hits, best first, with each selected allele in
 * pe_hit_t::alt_site_plus1; it is cleared unless the read is credited. `stopped`: the read's
 * genomic or window search stopped at -m, so either may lack same-score competitors; a read that
 * would be credited then keeps its stock result (KS_INCOMPLETE), and neither index is searched
 * again for it: a read whose cuts were too tight is KS_INCOMPLETE without a second search. */
ks_outcome_t ks_override(const ks_windows_t *w, const bntseq_t *bns, const bwt_t *bwt, const gap_opt_t *opt,
						 int max_xa_hits, bwa_seq_t *s, const bwt_aln1_t *win_aln, int win_n, bool win_top2b,
						 int64_t *alt_site, std::vector<pe_hit_t> *hits = nullptr, bool stopped = false);
/* Mate rescue's site lister (pe_alt_sites_t::list) over a ks_rescue_ctx_t: the site alleles in the
 * packed range [beg, end), on every contig it reaches, at most KS_RESCUE_MAX_SITES. The first range
 * holding more prints a warning (once per run; ks_site_cap_warned, which tests reset). */
#define KS_RESCUE_MAX_SITES 32
std::atomic<bool> &ks_site_cap_warned();
struct ks_rescue_ctx_t {
	const ks_sites_t *sites;
	const bntseq_t *bns;
};
void ks_rescue_sites(const void *ctx, int64_t beg, int64_t end, std::vector<std::pair<int64_t, uint8_t>> *out);
/* bwa_aln2seq for a twin: the same primary choice with its draws from a per-read stream, so the
 * run's drand48 stream never sees the twin. */
void ks_aln2seq_nodraw(const bntseq_t *bns, bwa_seq_t *s);

/* Start tolerance for "the twin lands on the same locus" (refinement can shift a gapped start). */
#define KS_TWIN_SLOP 5

/* Whether [pos, pos + span) is a positive span inside the contig that holds contig_pos. Both
 * positions are forward-reference packed coordinates. */
bool ks_span_in_contig(const bntseq_t *bns, int64_t pos, int64_t span, int64_t contig_pos);
/* Whether a twin's full positive span stays in the original placement's contig and its start
 * is within KS_TWIN_SLOP of the original's. Both positions are forward-reference packed coordinates. */
bool ks_twin_same_contig(const bntseq_t *bns, int64_t twin_pos, int64_t span, int64_t original_pos);
/* As above, with the twin's refined CIGAR span when it has one, otherwise the search's
 * len + ref_shift. */
bool ks_twin_read_same_contig(const bntseq_t *bns, const bwa_seq_t *twin, int64_t original_pos);
/* A paired twin as ks_twin_read_same_contig, and a mapped supporting mate's span inside the
 * contig its start is on. The mate is only bounds-checked (no slop: it is not compared with any
 * original). An end with a CIGAR spans its CIGAR's reference length. Without one, an end pairing
 * moved spans its new hit's span (twin_span, mate_span: bwa_pe_pair's moved_span, -1 when not
 * moved), since stock pairing leaves such an end's ref_shift as its previous hit's; any other end
 * spans len + ref_shift. */
bool ks_twin_pair_same_contig(const bntseq_t *bns, const bwa_seq_t *twin, const bwa_seq_t *mate,
							  int64_t original_pos, int64_t twin_span = -1, int64_t mate_span = -1);

/* Where a twin read lands, without a draw: its main hits (t->aln) and window hits merged as for
 * ks_override (win_top2b as there). Returns 1 when it has one best hit at (pos, strand) within
 * KS_TWIN_SLOP whose whole reference span lies in the contig holding pos (ks_twin_same_contig), 0
 * when not (no hit, a tie, elsewhere, or a span off that contig), -1 when incomplete; *mapq is its
 * MAPQ. */
int ks_twin_place(const ks_windows_t *w, const bntseq_t *bns, const bwt_t *bwt, const gap_opt_t *opt,
				  const bwa_seq_t *t, const bwt_aln1_t *win_aln, int win_n, bool win_top2b, int64_t pos, int strand,
				  int *mapq);

/* One site under a read's final placement. */
struct ks_vote_t {
	const ks_site_t *site;
	int rid;
	int qi;        // index in the reference-oriented read
	char allele;   // 'R', 'A', 'O' (another base) or, under --meth, 'H' (either allele)
	int away;      // the placement's differences away from the site
	int max_diff;  // the read's mismatch budget
	bool conv;     // under --meth: the strand's conversion applies at the site (see ks_site_votes)
};

/* --meth stores a credited site allele in a hit's 8-bit field as its index from the hit's start:
 * ks_site_rel gives 1 + the index of `key` (aln_site_key) among contig rid's site alleles at or
 * after packed position pos, in (position, ALT) order, or 0 (none, not found, or past 255);
 * ks_site_of_rel turns it back into the key, or -1. */
int ks_site_rel(const ks_sites_t *sites, const bntseq_t *bns, int rid, int64_t pos, int64_t key);
int64_t ks_site_of_rel(const ks_sites_t *sites, const bntseq_t *bns, int rid, int64_t pos, int rel);

/* The sites under a refined single-end record (s->seq in read order, CIGAR set), in position
 * order. alt_site: the site allele (aln_site_key) whose ALT the placement's cost assumes, every
 * other site at REF, or -1 for the REF at every site. A vote's `away` leaves out the site's own
 * base. hyp: -1 for a plain record; under --meth the
 * converted strand (1: C->T, 0: G->A), and an allele the conversion can explain on that strand
 * ('H': hidden) gets no twin, as a vote that cannot tell REF from ALT. With cpg (--meth-context
 * cpg; `pac` is then the original reference) the conversion applies only where the aligner allows
 * it, at a CpG: a C followed by a G (C->T), or a G preceded by a C (G->A), with the placement's
 * credited ALT in place and outside an ambiguity run. Elsewhere only literal allele matches count.
 * The difference budget uses clip_len (the search length); full len still indexes emitted bases
 * and soft clips. collapsed frees the scoring model's mirror conversion cell without changing
 * biological REF/ALT classification. With plain pac, differences are recounted from the final
 * CIGAR and credited allele. Returns the index of the first REF or ALT vote (the one that gets a twin), or -1. */
int ks_site_votes(const ks_sites_t *sites, const bntseq_t *bns, const gap_opt_t *opt, const bwa_seq_t *s,
				  int64_t alt_site, int hyp, std::vector<ks_vote_t> *out, const uint8_t *pac = nullptr,
				  int cpg = 0, int collapsed = 0);

/* The quality-trimmed read (clip_len bases), in read order, with REF and ALT swapped at the vote's
 * site (under --meth, hyp >= 0,
 * the swapped-in base as the conversion leaves it unmethylated, where the conversion applies:
 * v.conv). */
void ks_twin_seq(const bwa_seq_t *s, const ks_vote_t &v, int hyp, std::vector<uint8_t> *read_order);

/* The XV:Z value: one `contig:pos:REF>ALT,allele,away,max_diff,twin_same,twin_mapq` per site,
 * `;`-separated; %, :, , and ; in contig names are percent-escaped with uppercase hex.
 * The twin fields are NA except for votes[twin_of] (twin_same >= 0). */
void ks_format_xv(const bntseq_t *bns, const std::vector<ks_vote_t> &votes, int twin_of, int twin_same,
				  int twin_mapq, std::string *out);

} // namespace bwa_aln

#endif
