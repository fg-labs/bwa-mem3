/* Ported from bwa (https://github.com/lh3/bwa), Apache2 branch, commit a08c7c0.
 * Copyright (c) Heng Li and the bwa contributors; licensed under the Apache License,
 * Version 2.0 (see LICENSE in this directory).
 *
 * MODIFIED from the original: the types and constants are moved into namespace bwa_aln, and
 * bwa_cigar_t is widened from 16 to 32 bits; the .sai/BAM-input declarations and the
 * extern "C" block are dropped. Known-SNV metadata extends alternative hits, and reads
 * carry plain-search work-limit completeness. An internal mode bit (BWA_MODE_KEEP_DIFF) lets the
 * plain known-SNV ALT-window search and second searches keep their difference budget. See README.md. */
#ifndef BWA_MEM3_ALN_BWTALN_H
#define BWA_MEM3_ALN_BWTALN_H

#include <stdint.h>
#include "aln_bwt.h"

#define BWA_TYPE_NO_MATCH 0
#define BWA_TYPE_UNIQUE 1
#define BWA_TYPE_REPEAT 2
#define BWA_TYPE_MATESW 3

#define SAM_FPD   1 // paired
#define SAM_FPP   2 // properly paired
#define SAM_FSU   4 // self-unmapped
#define SAM_FMU   8 // mate-unmapped
#define SAM_FSR  16 // self on the reverse strand
#define SAM_FMR  32 // mate on the reverse strand
#define SAM_FR1  64 // this is read one
#define SAM_FR2 128 // this is read two
#define SAM_FSC 256 // secondary alignment

#define BWA_AVG_ERR 0.02
#define BWA_MIN_RDLEN 35 // for read trimming

#define BWA_MAX_BCLEN 63 // maximum barcode length; 127 is the maximum
#define ALN_MAX_READ_LEN 0xffff // the search packs the remaining length into 16 bits; read input refuses longer reads

#ifndef bns_pac
#define bns_pac(pac, k) ((pac)[(k)>>2] >> ((~(k)&3)<<1) & 3)
#endif

#define FROM_M 0
#define FROM_I 1
#define FROM_D 2
#define FROM_S 3

namespace bwa_aln {

typedef struct {
	bwtint_t w;
	int bid;
} bwt_width_t;

typedef struct {
	uint64_t n_mm:8, n_gapo:8, n_gape:8, score:20, n_ins:10, n_del:10;
	bwtint_t k, l;
} bwt_aln1_t;

/* 32 bits where stock has 16 (op in the top 2 bits, length in the low 14), so an operation of
 * 16384 bases or more keeps its length instead of wrapping into the op bits. Every CIGAR stock
 * can hold comes out the same. */
typedef uint32_t bwa_cigar_t;
/* rgoya: If changing order of bytes, beware of operations like:
 *     s->cigar[0] += s->full_len - s->len;
 */
#define CIGAR_OP_SHIFT 28
#define CIGAR_LN_MASK 0x0fffffff

#define __cigar_op(__cigar) ((__cigar)>>CIGAR_OP_SHIFT)
#define __cigar_len(__cigar) ((__cigar)&CIGAR_LN_MASK)
#define __cigar_create(__op, __len) ((__op)<<CIGAR_OP_SHIFT | (__len))

/* The reference bases a CIGAR spans: the sum of its M and D lengths. This layout only; mem's
 * CIGARs (cigar_ref_len_mem) pack op and length differently. */
static inline int64_t bwa_cigar_ref_span(const bwa_cigar_t *cigar, int n_cigar)
{
	int64_t span = 0;
	for (int i = 0; i < n_cigar; ++i)
		if (__cigar_op(cigar[i]) == FROM_M || __cigar_op(cigar[i]) == FROM_D) span += __cigar_len(cigar[i]);
	return span;
}

typedef struct {
	uint32_t n_cigar:15, gap:8, mm:8, strand:1;
	int ref_shift;
	bwtint_t pos;
	bwa_cigar_t *cigar;
	uint64_t alt_site_plus1; // selected packed site allele + 1; zero keeps stock XA behavior
	int reference_nm;       // original-reference edit distance after ALT-aware refinement
} bwt_multi1_t;

typedef struct {
	char *name;
	ubyte_t *seq, *rseq, *qual;
	// top2b: its search ended on the -R (top2b) stop (--known-snvs re-searches such a read)
	uint32_t len:20, strand:1, type:2, top2b:1, extra_flag:8;
	uint32_t n_mm:8, n_gapo:8, n_gape:8, mapQ:8;
	int score;
	int clip_len;
	// alignments in SA coordinates
	int n_aln;
	bwt_aln1_t *aln;
	int search_incomplete; // plain search exceeded -m; copied with duplicate search results
	// multiple hits
	int n_multi;
	bwt_multi1_t *multi;
	// alignment information
	bwtint_t sa, pos;
	uint64_t c1:28, c2:28, seQ:8; // number of top1 and top2 hits; single-end mapQ
	int ref_shift;
	int n_cigar;
	bwa_cigar_t *cigar;
	// for multi-threading only
	int tid;
	// barcode
	char bc[BWA_MAX_BCLEN+1]; // null terminated; up to BWA_MAX_BCLEN bases
	// NM and MD tags
	uint32_t full_len:20, nm:12;
	char *md;
} bwa_seq_t;

#define BWA_MODE_GAPE       0x01
#define BWA_MODE_COMPREAD   0x02
#define BWA_MODE_LOGGAP     0x04
#define BWA_MODE_CFY        0x08
#define BWA_MODE_NONSTOP    0x10
#define BWA_MODE_BAM        0x20
#define BWA_MODE_BAM_SE     0x40
#define BWA_MODE_BAM_READ1  0x80
#define BWA_MODE_BAM_READ2  0x100
#define BWA_MODE_IL13       0x200
// Internal, never a user option (ks_window_opt and ks_research set it under positive -e without
// the user's -N): the search's first hit sets its score cut as usual and best-score hits still
// count toward the -R stop, but it does not tighten its difference budget to the top-2 ceiling, so
// the read's original budget keeps bounding a long deletion (-d). The -R count can therefore
// include best-score hits past that ceiling, which the ceiling would have pruned. The caller
// applies a ceiling to the hits it retains, so the search reports hits stock's would not, and
// stock's duplicate check and interval shadowing would let those hide hits the caller keeps. A hit
// past the search's own ceiling (its first hit's differences + 1) therefore shadows nothing, and
// makes a later gapped hit at its SA interval a duplicate only if it has no more differences. Hits
// within that ceiling keep stock's rules. The guarantee is relative to the search's own ceiling,
// not the caller's: where the caller's is tighter, a hit between the two (the first hit can be
// one) still hides what stock's rules let it hide. Read by gap_job_hit only; upstream's
// bwt_match_gap ignores it.
#define BWA_MODE_KEEP_DIFF  0x400

typedef struct {
	int s_mm, s_gapo, s_gape;
	int mode; // bit 24-31 are the barcode length
	int indel_end_skip, max_del_occ, max_entries;
	float fnr;
	int max_diff, max_gapo, max_gape;
	int max_seed_diff, seed_len;
	int n_threads;
	int max_top2;
	int trim_qual;
} gap_opt_t;

#define BWA_PET_STD   1

typedef struct {
	int max_isize, force_isize;
	int max_occ;
	int n_multi, N_multi;
	int type, is_sw, is_preload;
	double ap_prior;
	int short_insert; // opt-in: estimate below the batch's longest read length; pair coincident starts
	int ref_span_insert; // opt-in: measure inserts from each alignment's reference span, not its read length
	int exact_rescue_window; // opt-in (default under --meth): mate-rescue window bounds rounded outward, not truncated
} pe_opt_t;

struct __bwa_seqio_t;
typedef struct __bwa_seqio_t bwa_seqio_t;

} // namespace bwa_aln

#endif
