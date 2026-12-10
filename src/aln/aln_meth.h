/* SPDX-License-Identifier: MIT */
/* New code for bwa-mem3 (not from upstream bwa): methylation-aware `aln --meth`.
 *
 * Converted-space search generates candidate windows within the user's discovery limits.
 * Each exact window is realigned against the original reference with the chemistry matrix.
 * Primary and competitors use stock cost/count accounting on those reward-refined CIGARs.
 * Lookup/work caps mark incomplete results, never an exact unique stratum.
 *
 * Without --meth none of this runs: AlnStock, the stock instantiation, is unchanged. */
#ifndef BWA_MEM3_ALN_METH_H
#define BWA_MEM3_ALN_METH_H

#include <stdint.h>
#include <algorithm>
#include <vector>

#include "../bntseq.h"
#include "../kstring.h"
#include "../meth_opt.h"
#include "aln_bwt.h"
#include "bwtaln.h"
#include "bwape.h"

namespace bwa_aln {

/* The equal-span scorer's matrix classes (aln_meth_realign.h, aln_meth_fast_init): every cell
 * is a match, a mismatch, an ambiguity (either base N) or the conversion cell(s), and each class
 * has one value. ok is false when the scorer does not apply (--meth-context cpg, or another
 * matrix). best_cell is ungapped_is_optimal's largest cell (0 when every cell is negative). */
struct aln_meth_fast_t {
    bool ok = false, collapsed = false;
    int match = 0, mism = 0, amb = 0, conv = 0, best_cell = 0;
};

/* The run's --meth settings. The matrices are at aln's scale (bwa_fill_scmat(1, 3)). */
struct aln_meth_opt_t {
	meth_opt_t m;                  // the shared options (meth_opt.h)
	aln_meth_opt_t() { meth_opt_init(&m); }
	int p_best = 4096;              // legacy budget component; total lookup budget is p_best + p_second
	int p_second = 500;             // second component of the single total budget
	int8_t mat_ot[25], mat_ob[25], mat7_ot[49], mat7_ob[49];
	aln_meth_fast_t fast; // set by aln_meth_opt_finish
	// The row budget of a read verified with saturation certificates: -1 (the default) takes the
	// ordinary total, p_best + p_second; --meth-cert-budget sets a value of at least 1. Read it
	// through aln_meth_cert_cap.
	int cert_budget = -1;
};

/* The SA lookups a read verified with saturation certificates may make: cert_budget when set,
 * otherwise the ordinary total, p_best + p_second (0 if negative). */
static inline int64_t aln_meth_cert_cap(const aln_meth_opt_t *mo)
{
	if (mo->cert_budget >= 0) return mo->cert_budget;
	const int64_t total = (int64_t)mo->p_best + mo->p_second;
	return total > 0 ? total : 0;
}

/* Builds the matrices (meth_fill_mats on aln's base matrix); call once the options are final. */
void aln_meth_opt_finish(aln_meth_opt_t *mo);

/* The converted index's bns (contigs r0,f0,r1,f1,...: rid>>1 is the original contig, rid&1 is 1
 * for the C->T copy, OT, and 0 for the G->A copy, OB) and the original reference's bns and pac. */
struct aln_meth_ref_t {
	const bntseq_t *conv_bns = nullptr;
	bntseq_t *bns = nullptr;
	uint8_t *pac = nullptr;
	const struct ks_sites_t *known_snvs = nullptr; // --known-snvs sites (null without); not owned
	// --known-snvs ALT windows as a reference: contig i's site, as an offset in it (else empty)
	std::vector<int32_t> window_site;
	// whether this is the ALT-window reference (its search is the ALT-window search)
	bool is_window() const { return !window_site.empty(); }
	// set for the --known-snvs ALT-window search, whose windows are candidates for the main search:
	// it runs as a candidate generator (aln_meth_boundary_gen), with no certificates and no no-hit
	// proof
	int ks_window = 0;
	// the ALT-window search: window i's place on the original reference (ks_windows_t::win), so a
	// window row's genomic locus is known; null elsewhere
	const struct ks_window_t *ks_win = nullptr;
	// plain (non-converted) index: conv_bns == bns and the index text is pac itself (plain aln's
	// no-hit proof; positions of an .amb run may be any base)
	int plain = 0;
	// One bit per 2^ALN_METH_HOLE_SHIFT bases of the original reference, set where an ambiguity run
	// (bns->ambs) overlaps that bin, so that a window over clear bins is known to hold no run
	// without searching the runs (aln_meth_amb_bits). Empty: not built (the runs are searched).
	std::vector<uint64_t> hole_bins;
};
enum { ALN_METH_HOLE_SHIFT = 16 };
/* Builds r->hole_bins from r->bns (aln_meth_ref_load and aln_meth_ref_adopt call it); leaves them
 * empty when a run starts before the reference (malformed), so that every window searches the runs. */
void aln_meth_ref_index_holes(aln_meth_ref_t *r);
int aln_meth_ref_load(aln_meth_ref_t *r, const char *orig_prefix, const bntseq_t *conv_bns, int n_threads);
/* Takes ownership of an in-memory original reference (bns, pac) and checks it pairs with
 * conv_bns exactly as aln_meth_ref_load does. Returns 0, or -1 with the same error (the reference
 * is freed). */
int aln_meth_ref_adopt(aln_meth_ref_t *r, bntseq_t *orig_bns, uint8_t *orig_pac, const bntseq_t *conv_bns);
void aln_meth_ref_free(aln_meth_ref_t *r);

/* Reject user @SQ records before any output/index work; returns 0 or -1 with an error. */
int aln_meth_header_check(const char *rg_line);
/* The --meth header: the shared header text (meth_hdr_text) with aln's @HD, the -r text and
 * aln's @PG, then the second @PG. orig_hdr_lines: the original reference's sidecar, or NULL.
 * Returns 0 on success or -1 on invalid user header text or allocation failure. */
int aln_meth_header(kstring_t *out, const aln_meth_ref_t *ref, const char *rg_line, const char *pg_line,
					const char *orig_hdr_lines);

/* The converted read: read 1 (read_no 1, also single-end) C->T, read 2 (read_no 0) G->A, per base,
 * so any orientation of the read converts the same way. */
void aln_meth_convert(int read_no, const ubyte_t *in, int len, ubyte_t *out);

/* Owned original-reference alignment. Reward includes raw global terminal-gap penalties;
 * display CIGAR uses stock terminal normalization. All CIGAR vectors use BAM op codes.
 * raw_cigar is used while the search ranks and accounts windows, and by mate and cap rescue on
 * the alignments they build. Finishing a read stores its loci as aln_meth_hit_t, without it. */
struct aln_meth_alignment_t {
    int reward = 0;
    int64_t rb = 0, re = 0;
    int band = 0;
    std::vector<uint32_t> raw_cigar, cigar;
};
/* A final locus is (original contig, hypothesis, strand, normalized start). All windows
 * reaching it compete by cost, then stock differences, then neutral TAPS conversion count when
 * enabled, then (--known-snvs) the reference before a site allele and the lower site key, then
 * normalized CIGAR/end and raw CIGAR for deterministic ties (aln_meth_row_better).
 * Counts/cost describe the raw scored alignment, before terminal display normalization. */
struct aln_meth_occ_t {
    bwtint_t pos;
    int rid, strand, hyp;
    int n_mm = 0, n_gapo = 0, n_gape = 0, n_ins = 0, n_del = 0, n_conv = 0;
    int n_mirror = 0;      // mismatches in the mirror cell (OT read C x ref T, OB read G x ref A); in n_mm
    int alt = 0;           // --known-snvs: the credited site allele as ks_site_rel gives it (0: none)
    int64_t ks_site = -1;  // --known-snvs: the credited site allele (aln_site_key), or -1
    int drawn = 0; // a repeat's drawn primary (or a copy's), not a verified row: kept, not counted
    int64_t cost = 0;
    aln_meth_alignment_t alignment;
};
/* A finished read's stored locus: what pairing, rescue and output read from an aln_meth_occ_t,
 * packed (40 bytes, not 136 plus a CIGAR allocation). pos is the locus start, which is the
 * alignment's start (rb); span is its reference length (re - rb). The display CIGAR is cig
 * itself when it has one operation (nearly every locus), else n_cig operations at offset cig in
 * the read's cig table; see aln_meth_hit_cigar. account_alignment refuses a cost or count that
 * does not fit; storing a locus (meth_hit) is fatal on any field that does not, on pos != rb, and
 * on a cig table past 2^32 entries. */
struct aln_meth_hit_t {
    bwtint_t pos;
    int32_t span, cost, rid, n_conv;
    uint32_t cig, n_cig;
    uint8_t strand, hyp, n_mm, n_gapo, n_gape;
    uint8_t alt; // --known-snvs: the credited site allele, ks_site_rel from pos (0: none; in the padding)
    uint8_t n_mirror; // the locus's mirror-cell mismatches (counted in n_mm; in the padding)
};
static_assert(sizeof(aln_meth_hit_t) == 40, "aln_meth_hit_t is a 40-byte record");
/* --meth-mapq conversion-blind: a locus at its lowest mirror-free row (the row collapsed scoring
 * keeps there), at that row's mirror-free cost and mismatches, its gaps and its span. rid and hyp
 * with strand and pos give collapsed's order of its loci (pairing indexes them, the draw of the
 * main hit walks them). unreached (blind_alt only): the hit's locus is not one a mirror-free run
 * reaches (it stops on -R before this search resolves the locus), so it is not in the mirror-free
 * selection. A row is built value-initialized (unreached 0): a bit-field has no default. */
struct aln_meth_blind_row_t {
    bwtint_t pos;
    int32_t cost, rid;
    uint16_t span; // a row never spans more than ALN_MAX_READ_LEN (0xffff): longer windows are dropped
    uint8_t strand : 1, unreached : 1; // in strand's byte, so the row stays 24 bytes
    uint8_t hyp, n_mm, n_gapo, n_gape;
    uint8_t alt; // --known-snvs: the row's credited site allele, ks_site_rel from pos (0: none)
};
static_assert(sizeof(aln_meth_blind_row_t) == 24, "aln_meth_blind_row_t is a 24-byte record");
// incomplete: lookup budget, an unrepresentable competitor, CIGAR storage, -m work budget
enum { ALN_METH_BIND_BEST = 1, ALN_METH_BIND_UNREP = 2, ALN_METH_BIND_CIGAR = 4, ALN_METH_BIND_M = 8 };
/* A complete read whose row work ended on a saturation certificate (aln_meth_read_t::cert), taken
 * once its best stratum is complete: REPEAT, more than -R loci at the best cost (fewest conversions
 * under the tie-break): X0 their full count, X1 omitted, MAPQ 0 with multiple best loci (a single
 * best can certify at -R 0 with positive stock MAPQ). CROWDED, a unique best whose mismatches are
 * not the read's full -n (n_mm != max_diff, excluding stock's MAPQ-25 case) and at least
 * ALN_METH_CROWDED retained worse loci: X1 is a lower bound, XA omitted, MAPQ 0. SATURATED, at least
 * ALN_METH_SAT_ROWS best-cost loci under the conversion tie-break, with a positive mismatch
 * penalty and the best cost below max_diff * s_mm (again excluding the full-n MAPQ-25 case):
 * exact X0, omitted X1/XA, stock MAPQ 0, and the usual primary draw among the fewest-conversion
 * winners. */
enum { ALN_METH_CERT_REPEAT = 1, ALN_METH_CERT_CROWDED = 2, ALN_METH_CERT_SATURATED = 3 };
enum { ALN_METH_CROWDED = 255, ALN_METH_SAT_ROWS = 179 };
/* The finish-time audit (aln_meth_slot_finish): HORIZON, the ALT-window search's horizon is at
 * or below the highest retained cost (B + M even after an -R stop; any finite horizon under -N,
 * or for a read with no row retained), independently of existing main-search flags.
 * For an otherwise complete main result: CEILING, its applied top-2 difference ceiling was tighter
 * than the final best's; REPEAT, it stopped on -R but the final best has at most -R loci.
 * Under --known-snvs, failures add the window flags for HORIZON (BIND_BEST if none), or BIND_BEST
 * for CEILING/REPEAT alone, without clearing existing flags. Otherwise they are only counted. */
enum { ALN_METH_AUDIT_HORIZON = 1, ALN_METH_AUDIT_CEILING = 2, ALN_METH_AUDIT_REPEAT = 4 };
struct aln_meth_read_t {
    // The search's candidate loci; finishing the read moves the retained ones to hits and frees it.
    std::vector<aln_meth_occ_t> occ;
    int main = -1;
    int c1 = 0, c2 = 0;
    // Equal-cost loci displaced from c1 to c2, and their nearest conversion disadvantage.
    int n_conv_moved = 0, conv_gap = 0;
    int flags = 0, hyp = -1;
    // Search work (aln_meth_report); zero on a duplicate that copied another read's search.
    long n_lookups = 0, n_wrong_copy = 0, n_rescored = 0, n_flushes = 0;
    long n_unrepresentable = 0; // refined windows whose counts do not fit a record
    // Certificate reads: intervals of more than 256 rows verified in pseudo-random order (counted
    // once their first rows are looked up), their SA lookups, and how many a certificate ended
    // before their last row or were verified whole. An interval read again from the cache is not
    // counted.
    long n_wide = 0, n_wide_rows = 0, n_wide_cert = 0, n_wide_done = 0;
    // A finished read's best and retained worse-cost loci, canonical order (main indexes these).
    // An incomplete read (flags != 0) keeps only its best-cost loci, and only its main hit once
    // nothing redraws over them (no duplicate copies left to draw); c1/c2 still count every
    // retained locus. cig holds the CIGARs of more than one operation. Declared last, so the
    // search's fields above keep their offsets.
    std::vector<aln_meth_hit_t> hits;
    std::vector<uint32_t> cig;
    int64_t ks_site = -1; // --known-snvs: the site allele mate rescue credited (aln_site_key), or -1
    long n_over_diff = 0; // rows dropped for more strict differences than the read's -n allows
    long n_over_seed = 0; // rows dropped for more strict differences in the seed than -k allows
    // --meth-mapq conversion-blind: the strata with the mirror cell freed (cost minus s_mm per
    // mirror mismatch), counted over every candidate before the stock cut: the best mirror-free
    // cost, the loci at it, and the loci up to s_mm above it (under the stock cuts, only those
    // within stock's top-2 ceiling on mirror-free differences). blind_best is INT64_MAX when unset.
    int64_t blind_best = INT64_MAX;
    int blind_c1 = 0, blind_c2 = 0;
    // The mirror-free strata's loci that are not hits: the genomic finish drops them (a locus that
    // costs two or more mirror mismatches more than the genomic best, or one over the genomic
    // top-2 ceiling), or the -n (or -k) limit drops every row of theirs, but not once its mirror
    // mismatches are free (also for a read with no hit at all). For the paired-end shadow pairing,
    // in collapsed's order.
    std::vector<aln_meth_blind_row_t> blind_rows;
    // The hits whose locus's lowest mirror-free row is not the hit's own row (the genomic search
    // keeps the genomically cheapest row of a locus, on equal cost the fewest differences, then
    // aln_meth_row_better's other ties), at that
    // row, and the hits a mirror-free run never reaches (unreached); pos and strand name the hit,
    // sorted by them. Read through aln_meth_blind_view.
    std::vector<aln_meth_blind_row_t> blind_alt;
    // blind_main: the index, among the mirror-free strata's best-cost loci (blind_best) in
    // collapsed's order (rid, hyp, strand, pos), of the one collapsed scoring draws as the main
    // hit (the same draw over the same loci with the read's seed), and blind_pick that locus. For
    // the paired-end shadow pairing, which starts each end where collapsed does; drawn only for a
    // read that pairs or has duplicate copies (otherwise blind_main is -1). blind_ties holds the
    // loci themselves only while a read's duplicate copies draw again over them, each with its own
    // seed (aln_meth_copy_dup); aln_meth_search_batch frees them once the copies are drawn.
    std::vector<aln_meth_blind_row_t> blind_ties;
    aln_meth_blind_row_t blind_pick = aln_meth_blind_row_t();
    int blind_main = -1;
    // Where collapsed scoring's pairing and mate rescue leave this end, and the cap they give it
    // there. blind_place_mapq -1: no placement-based cap recorded (see aln_meth_pe_stage2); 0: a cap
    // of 0 whatever the placement (an end collapsed leaves unmapped or gives MAPQ 0, or both ends
    // after a replay that cannot be completed).
    bwtint_t blind_place_pos = 0;
    int blind_place_strand = 0, blind_place_mapq = -1;
    // The mirror table, while the read is searched: per locus, the lowest mirror-free row among
    // its mirror-mismatch rows and blind-only ALT-window candidates within mirror-free limits,
    // with CIGARs kept for the tie-break. A read C over a reference T is a mismatch genomically
    // but a conversion mirror-free. It only observes the search: no search decision reads it.
    // Consumed and cleared when the main search finishes. An ALT-window search retains it
    // with its paths for ks_meth_candidates, including when it has no genomic hit, and holds
    // only rows that cover their window's site, with or without mirror mismatches.
    std::vector<aln_meth_occ_t> mirror_rows;
    // Cumulative accepted mirror CIGARs (including replacements) outgrew the budget: the strata
    // are not known, so each end's conversion-blind cap is 0. Propagated from the ALT-window
    // search separately from genomic incompleteness (flags).
    int blind_partial = 0;
    // Under the stock cuts the search may have pruned a row of the mirror-free strata
    // (blind_note_need), a saturation certificate ended the read before one was resolved
    // (blind_note_cert), or it went on past a mirror-free -R stop and was then left incomplete
    // (meth_blind_strata), so they are not known: the conversion-blind cap is 0, for both ends of
    // a pair.
    int blind_incomplete = 0;
    // The mirror-free selection's cost cut (blind_best + s_mm, or none under -N) and difference
    // ceiling (none without the stock cuts): a hit outside them is not a locus of the mirror-free
    // run, so the shadow pairing leaves it out (aln_meth_blind_selected).
    int64_t blind_cut = INT64_MAX, blind_ceiling = INT64_MAX;
    // The MAPQ cap the record's end carries to emission (255: none), and the MAPQ it replaced
    // when the cap lowered it (YQ:i), else -1.
    int blind_cap = 255, yq = -1;
    int cert = 0; // ALN_METH_CERT_*: the certificate that ended a complete read's row work, or 0
    // A repeat certificate's draws for the read's duplicate copies (each its own search's draw):
    // the copy's ordinal and its main locus, which is among hits; in ascending ordinal.
    struct copy_draw_t { int64_t ord; int rid, hyp, strand; bwtint_t pos; };
    std::vector<copy_draw_t> copy_draw;
    // The --known-snvs ALT-window search's exclusive completeness horizon for canonical rows
    // and bounded eligible alternatives, not every candidate path. INT64_MAX: no finite horizon.
    int64_t horizon = INT64_MAX;
    int audit = 0; // ALN_METH_AUDIT_*: insufficient source coverage or cuts invalid for the final best
    // --known-snvs only: owned same-locus alternatives, cheapest per strict difference count.
    // They never count as loci. The main finish consumes them after fixing its cuts; an ALT-window
    // generator keeps their raw paths through packing and duplicate copies for genomic export.
    std::vector<aln_meth_occ_t> genomic_rows;
};
// --meth-mapq conversion-blind: hit h of r at its locus's lowest mirror-free row (blind_alt), or,
// when that is h's own row, at h with its mirror mismatches free.
static inline aln_meth_blind_row_t aln_meth_blind_view(const aln_meth_read_t &r, const aln_meth_hit_t &h, int s_mm)
{
    auto before = [](const aln_meth_blind_row_t &x, const aln_meth_blind_row_t &y) {
        return x.pos != y.pos ? x.pos < y.pos : x.strand < y.strand;
    };
    aln_meth_blind_row_t b = aln_meth_blind_row_t();
    b.pos = h.pos; b.strand = h.strand; b.rid = h.rid; b.hyp = h.hyp;
    const auto it = std::lower_bound(r.blind_alt.begin(), r.blind_alt.end(), b, before);
    if (it != r.blind_alt.end() && it->pos == h.pos && it->strand == h.strand) return *it;
    b.span = (uint16_t)h.span;
    b.cost = (int32_t)((int64_t)h.cost - (int64_t)s_mm * h.n_mirror); // in [0, h.cost]
    b.n_mm = (uint8_t)(h.n_mm - h.n_mirror); b.n_gapo = h.n_gapo; b.n_gape = h.n_gape;
    return b;
}
// --meth-mapq conversion-blind: whether hit h of r is a locus of the mirror-free selection
// (meth_blind_strata's cost cut and ceiling), at its lowest mirror-free row.
static inline bool aln_meth_blind_selected(const aln_meth_read_t &r, const aln_meth_hit_t &h, int s_mm, int gape)
{
    const aln_meth_blind_row_t m = aln_meth_blind_view(r, h, s_mm);
    return !m.unreached && m.cost <= r.blind_cut && (int64_t)m.n_mm + m.n_gapo + (gape ? m.n_gape : 0) <= r.blind_ceiling;
}
// The pointer is into h itself (one operation) or into r.cig, so it is valid while both are.
static inline const uint32_t *aln_meth_hit_cigar(const aln_meth_read_t &r, const aln_meth_hit_t &h)
{
    return h.n_cig == 1 ? &h.cig : r.cig.data() + h.cig;
}

/* --meth's per-slot search state (AlnMeth::ext_t): see aln_meth.cpp. */
struct aln_meth_group_t;

/* Whether a --meth search takes stock's cuts (score cut, ceiling, -R): not under -N or with a
 * negative penalty. The --known-snvs probe runs only when they apply. */
static inline bool aln_meth_takes_cuts(const gap_opt_t *o)
{
    return !(o->mode & BWA_MODE_NONSTOP) && o->s_mm >= 0 && o->s_gapo >= 0 && o->s_gape >= 0;
}

/* Searches every read of a batch under --meth (the counterpart of aln_search_batch: the same
 * threads, read claiming, interleaved slots and duplicate handling). read_no: 1 for single-end
 * and read 1, 0 for read 2. The reads' ordinals in their stream are ord0 + i (each read's main-hit
 * draw is seeded from it). res[i] gets read i's result. keep_strata: keep every locus of both
 * strata (paired-end pairs on them; an incomplete read, which never pairs, keeps only its main
 * hit); otherwise a read keeps its main hit, and the other loci only when they will be printed as
 * XA (at most max_xa_hits + 1 occurrences). extra (--known-snvs, or null): per read, the ALT-window
 * search's candidates (aln_meth_extra_t), windows the search did not have to propose, scored (as
 * the reference and with each site allele in place) before the read's search starts
 * (aln_meth_score_extras); identical reads share a search only with equal extras. */
struct aln_meth_extra_t;
int aln_meth_search_batch(const bwt_t *bwt, const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, int n_seqs,
						  bwa_seq_t *seqs, const gap_opt_t *opt, int n_threads, int read_no, int64_t ord0,
						  int keep_strata, int max_xa_hits, struct aln_dup_state_t *dup, aln_meth_read_t *res,
						  const aln_meth_extra_t *extra = nullptr);

/* The rows (SA lookups) a --known-snvs probe resolves per read (aln_meth_probe_batch): a few verified
 * rows suffice for an upper bound, and a wide interval would cost its whole width. */
enum { ALN_METH_PROBE_ROWS = 32 };
/* --known-snvs: the probe of the main search for reads [0, n) of seqs (read_no as for that search,
 * ordinals ord0 + i). Each read's search runs over its exact stratum only (paths of converted score 0)
 * and verifies at most ALN_METH_PROBE_ROWS rows on the original reference, scored and filtered as
 * the main search scores and filters them. upper[i] gets the lowest cost of a row verified for read
 * i, or INT64_MAX when none was. Each such row is a row of the read's main search, so its cost is an
 * upper bound on the read's final best whenever that search completes; ks_meth_window_seed turns it
 * into the seed of the read's ALT-window search. ref must be the main reference, not an ALT-window
 * one. At -v 4 the probe's work is reported on its own line. */
void aln_meth_probe_batch(const bwt_t *bwt, const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, int n_seqs,
						  bwa_seq_t *seqs, const gap_opt_t *opt, int n_threads, int read_no, int64_t ord0,
						  int64_t *upper);

/* samse under --meth for reads [0, n). Caller must run bwase_initialize once
 * before dispatching any finish workers (as aln_run_se_meth does). */
void aln_meth_finish_se(const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, const gap_opt_t *opt,
						int max_xa_hits, int n, bwa_seq_t *seqs, aln_meth_read_t *res);

/* sampe stages: select SE cost/counts, infer insert size, then pair on retained loci.
 * Stage2 preserves the selected owned CIGAR and applies stock pairing MAPQ and mate rescue.
 * Caller initializes the stock MAPQ table before dispatch; explicit incomplete ends are not promoted. */
void aln_meth_pe_stage1(const gap_opt_t *opt, int n, bwa_seq_t *seqs[2], aln_meth_read_t *res[2]);
/* --meth-mapq conversion-blind, after stage 1: the insert size a collapsed run would infer, from
 * each end at collapsed's single-end selection (aln_meth_read_t::blind_main) with collapsed's
 * single-end MAPQ, with last_ii the previous batch's such estimate (as bwa_pe_isize_ref). An end
 * whose mirror-free strata are unknown (blind_partial or blind_incomplete) counts as MAPQ 0 and
 * does not contribute a reference-span floor under --ref-span-insert; its known mate still does,
 * unless excluded (--known-snvs) drops the whole pair, which then contributes neither end.
 * An end with no strata keeps its genomic selection. The ends are restored; nothing is reported. */
void aln_meth_blind_isize(const aln_meth_ref_t *ref, const gap_opt_t *gopt, const pe_opt_t *popt, int n,
                          bwa_seq_t *seqs[2], aln_meth_read_t *const res[2], const uint8_t *excluded,
                          const isize_info_t *last_ii, isize_info_t *ii);
/* blind_ii: under --meth-mapq conversion-blind, the insert size aln_meth_blind_isize gave, for the
 * pairing a collapsed run makes (null: ii). */
int aln_meth_pe_stage2(const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, const gap_opt_t *opt, const pe_opt_t *popt,
					   const isize_info_t *ii, int n, bwa_seq_t *seqs[2], aln_meth_read_t *res[2],
					   uint64_t n_tot[2], uint64_t n_mapped[2], const isize_info_t *blind_ii = nullptr);

/* bwa_print_sam1 under --meth: the stock record without XM:i/XO:i/XG:i, X0/X1 as the strata say,
 * and XR:Z/XG:Z/XM:Z as --meth-tags selects. read_no as for the search. */
void aln_meth_print_sam1(kstring_t *out, const aln_meth_ref_t *ref, const aln_meth_opt_t *mo, bwa_seq_t *p,
						 const aln_meth_read_t *r, int read_no, const bwa_seq_t *mate, int mode, int max_top2);

} // namespace bwa_aln

#endif
