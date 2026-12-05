/* SPDX-License-Identifier: MIT */
/* New code for bwa-mem3 (not from upstream bwa): exact refutations for the `aln --meth` search.
 *
 * The --meth search runs on the converted index. A search path is an alignment of the complemented
 * converted read (the job's seq, "S" below) to the index text T (the converted reference, both
 * copies, then its reverse complement), and under BWA_MODE_GAPE each of its differences (a
 * mismatch, a gap open or a gap extension) is one unit edit: a mismatch, or one inserted or
 * deleted base. So a lower bound on the unit edit distance between S and T at a locus bounds every
 * path to that locus, whatever the search's own limits (seed, gap opens, end skips), which only
 * remove paths. The functions here compute such bounds against T itself; a bound above a path's
 * remaining differences proves that no path reaches a hit there. Nothing here changes what a
 * search that is not cut short would report.
 *
 * T is read from the original reference (aln_meth_ref_t::pac) as base masks: a position holds a
 * set of bases, and a read base matches when it is in the set. The converted copy of an original C
 * (C->T copy) or G (G->A copy) may be either base: `index --meth` converts every base (it
 * upper-cases soft-masked ones first), but it reuses an up-to-date <fa>.meth.fa without checking
 * it, and one produced elsewhere may leave some bases unconverted. An ambiguous original base (an
 * .amb run, which the converted index fills with bases of its own) may be any base. A read N
 * matches nothing, as in the search. So a bound computed on the masks is a bound on T as indexed. */
#ifndef BWA_MEM3_ALN_METH_PROVE_H
#define BWA_MEM3_ALN_METH_PROVE_H

#include <stdint.h>
#include <vector>

#include "aln_bwt.h"
#include "aln_meth.h"

namespace bwa_aln {

/* The base masks of T[y0, y1) (bit b: base b may be there) into out[0, y1 - y0). T has length
 * bwt seq_len = 2 * conv l_pac; positions in [conv l_pac, 2 * conv l_pac) are the reverse
 * complement of the converted forward text. Requires 0 <= y0 <= y1 <= 2 * conv l_pac. */
void aln_meth_text_masks(const aln_meth_ref_t &ref, int64_t y0, int64_t y1, uint8_t *out);

/* Banded unit edit distance of query q[0, n) (codes 0-3, or 4 for N, which matches nothing) against
 * text masks t[0, m), over the cells D[a][b] with dlo <= b - a <= dhi. Row 0 is D[0][b] = b
 * (anchored start), or 0 with free_start (the alignment may start anywhere in t); the result is
 * min over b of D[n][b] (the end in t is free), or kmax + 1 as soon as a whole row exceeds kmax
 * (row minima never decrease). Any alignment that stays in the band and costs at most kmax is
 * counted, so the result never exceeds the true minimum over such alignments. The kernel of
 * aln_meth_refute_starts on a text given in full, exposed for its unit test. */
int aln_meth_band_ed(const ubyte_t *q, int n, const uint8_t *t, int m, int dlo, int dhi, bool free_start, int kmax,
                     std::vector<int16_t> *scratch);

/* Scratch for the window refutations (per search slot; reused). */
struct aln_meth_verify_scratch_t {
    std::vector<uint8_t> text;
    std::vector<int16_t> dp;
    std::vector<uint64_t> planes; // the text masks as bit planes (aln_meth_band_ed_bits)
};

/* aln_meth_band_ed computed on bit vectors, one 64-bit word per distance 0..kmax over the band's
 * diagonals: the same cells, so the same result. Bands wider than 64 diagonals or kmax above
 * ALN_METH_BITS_KMAX go to aln_meth_band_ed. aln_meth_refute_starts takes the same route. */
enum { ALN_METH_BITS_KMAX = 31 };
int aln_meth_band_ed_bits(const ubyte_t *q, int n, const uint8_t *t, int m, int dlo, int dhi, bool free_start, int kmax,
                          aln_meth_verify_scratch_t *s);

/* Whether S[0, len) has no alignment of at most kmax unit edits starting at a T position in
 * [y_lo, y_hi] (y_lo <= y_hi; the text after the alignment is free): the semi-global distance on the
 * band of those starts, in one pass over their union. One-way: 1 proves no such alignment exists; 0
 * is inconclusive, not a hit (the text masks can admit an alignment the indexed bases do not). */
int aln_meth_refute_starts(const aln_meth_ref_t &ref, int64_t seq_len, const ubyte_t *seq, int len, int64_t y_lo,
                           int64_t y_hi, int kmax, aln_meth_verify_scratch_t *s);

// The pigeonhole proof's limits. A read allowed fewer than ALN_METH_PH_MIN_DIFF differences is not
// tried (its search is cheap); one allowed 2 * ALN_METH_PH_MAX_PIECES or more is not either.
// The search tries it only under the stock cuts (aln_meth_prove_nohit in aln_meth_search.h), on a
// read whose spare differences (its -n limit less the root's absent-substring bound) number 1 to
// ALN_METH_PH_SPARE, or 1 to ALN_METH_PH_SPARE_SHORT when it is
// allowed fewer than ALN_METH_PH_LONG_DIFF: with more to spare, a read without an exact hit mostly
// has an inexact one, and the failed proof costs about as much again as its search.
enum {
    ALN_METH_PH_MIN_DIFF = 3,
    ALN_METH_PH_LONG_DIFF = 5,
    ALN_METH_PH_SPARE = 2,
    ALN_METH_PH_SPARE_SHORT = 1,
    ALN_METH_PH_MAX_PIECES = 32,
    ALN_METH_PH_MIN_PIECE = 12, // bases per piece at least: shorter pieces have too many occurrences
    ALN_METH_PH_ROWS = 4096,    // candidate rows resolved at most
    ALN_METH_PH_NODES = 1 << 18 // charged lookup steps at most: one per Occ lookup from the pieces'
                                // width walks on, plus one per base a width walk skips once past its
                                // piece's allowance; checked after the width walks and after each
                                // enumeration round, so the count can pass it within a round
};

/* The pieces of a read of len bases for a limit of kmax differences (0 <= kmax < 2 *
 * ALN_METH_PH_MAX_PIECES): n1 = (kmax + 1) / 2 pieces allowing one edit, then n0 = (kmax + 1) % 2
 * exact ones, so that sum(e_j + 1) = 2 n1 + n0 = kmax + 1. Piece j is [pa[j], pa[j + 1]) with
 * allowance pe[j]; pa has p + 1 entries, pe p. Returns p. */
static inline int aln_meth_ph_pieces(int len, int kmax, int *pa, int *pe)
{
    const int n1 = (kmax + 1) / 2, p = n1 + (kmax + 1) % 2;
    for (int j = 0; j <= p; ++j) pa[j] = (int)((int64_t)j * len / p);
    for (int j = 0; j < p; ++j) pe[j] = j < n1 ? 1 : 0;
    return p;
}

struct aln_meth_ph_node_t { bwtint_t k, l; int32_t j; uint8_t piece, used; };

// aln_meth_pigeonhole's outcome (aln_meth_ph_scratch_t::why).
enum {
    ALN_METH_PH_NONE = 0,     // not run yet
    ALN_METH_PH_PROVEN = 1,   // every window refuted: no hit
    ALN_METH_PH_SHORT = 2,    // not tried: a limit outside [0, 2 * ALN_METH_PH_MAX_PIECES), or a read
                              // shorter than ALN_METH_PH_MIN_PIECE bases per piece
    ALN_METH_PH_ROWS_CAP = 3, // more than max_rows candidate rows
    ALN_METH_PH_NODES_CAP = 4, // more than max_steps charged lookup steps
    ALN_METH_PH_WINDOW = 5,   // a window that may hold an alignment
    ALN_METH_PH_NOT_TEXT = 6  // a row whose suffix-array value is not a text position (a guard: the
                              // enumeration only reaches rows past the `$` row)
};

/* Scratch for aln_meth_pigeonhole (per search slot; reused), and what its last call reports. */
struct aln_meth_ph_scratch_t {
    std::vector<aln_meth_ph_node_t> cur, next;
    std::vector<int> bid;    // per piece: bid[off + t] bounds S[a, a + t]
    std::vector<bwtint_t> occ_k, occ_l;
    std::vector<int> occ_a;  // each occurrence's piece start
    std::vector<bwtint_t> rows;
    std::vector<int64_t> starts;
    aln_meth_verify_scratch_t vs;
    // The caps; a test lowers them to reach the cap paths, which the search never changes.
    int64_t max_rows = ALN_METH_PH_ROWS, max_steps = ALN_METH_PH_NODES;
    // false: skip the first pass over the starts reported more than once (a test compares the
    // outcome with and without it, which must be the same)
    bool vote_first = true;
    // Outputs of the last call, for the tests (the search reads only the return value).
    int why = ALN_METH_PH_NONE; // ALN_METH_PH_*
    long steps = 0;             // lookup steps charged (see ALN_METH_PH_NODES)
    long rows_seen = 0;         // candidate rows counted (past max_rows when that cap ended it)
    long windows = 0;           // window refutations run
};

/* The pigeonhole proof that a read has no hit (no search path within kmax differences reaches
 * i == 0). S[0, len) is cut into the pieces of aln_meth_ph_pieces. Any alignment of S with at most
 * kmax unit edits aligns some piece within its allowance (otherwise its edits would number at least
 * sum(e_j + 1) = kmax + 1). Each piece's occurrences within its allowance are enumerated completely
 * by a backtracking search on the index (mismatches, inserted and deleted bases, pruned only by the
 * piece's own absent-substring bound). Every occurrence row allows S the 2 kmax + 1 starts within
 * kmax of its diagonal; overlapping start ranges are merged and each union is refuted with
 * aln_meth_refute_starts. The read has no hit when every range is refuted. A start reported by two
 * or more rows (several pieces, or edit placements, on one diagonal: what an inexact hit gives) is
 * checked first, on its own range: that range lies inside its union, so a range that survives there
 * survives in the union too, and the outcome is the same, found sooner.
 *
 * width: the search's widths of S (bwt_cal_width order, so width[t].bid bounds S[0, t]), or null
 * (piece 0 is then walked like the others).
 * Returns 1 when the proof is complete, 0 when it is not, and s->why says which: a range that may
 * hold an alignment, more than s->max_rows candidate rows (the pieces' exact occurrences alone, a
 * subset of them, are counted first, right after the width walks), more than s->max_steps charged
 * lookup steps, a limit of 2 * ALN_METH_PH_MAX_PIECES or more (or negative), a read shorter than
 * ALN_METH_PH_MIN_PIECE bases per piece, or a row that is not a text position. The caller then
 * searches as usual. */
int aln_meth_pigeonhole(const bwt_t *bwt, const aln_meth_ref_t &ref, const ubyte_t *seq, int len, int kmax,
                        const bwt_width_t *width, aln_meth_ph_scratch_t *s);

} // namespace bwa_aln

#endif
