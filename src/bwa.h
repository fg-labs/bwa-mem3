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

#ifndef BWA_H_
#define BWA_H_

#include <stdint.h>
#include <stdio.h>
#include <zlib.h>
#include "bntseq.h"
#include "bwt.h"
#include "macro.h"
#include "compat_target.h"
#include "kstring.h"
#include "read_arena.h"

#define BWA_IDX_BWT 0x1
#define BWA_IDX_BNS 0x2
#define BWA_IDX_PAC 0x4
#define BWA_IDX_ALL 0x7

/* Buffer size for bwa_format_pa_value(). The widest "%.3f" of an int/int
 * ratio is "-2147483648.000" (15 chars + NUL), so this cannot truncate. */
#define BWA_PA_TEXT_MAX 20

typedef struct {
	bwt_t    *bwt; // FM-index
	bntseq_t *bns; // information on the reference sequences
	uint8_t  *pac; // the actual 2-bit encoded reference sequences with 'N' converted to a random base

	int    is_shm;
	int64_t l_mem;
	uint8_t  *mem;
} bwaidx_t;


typedef struct {
	int l_seq, id;
	char *name, *comment, *seq, *qual, *sam;
	/* BAM output: per-read list of bam1_t* accumulated by worker threads
	 * (used by --bam and --meth alike). Typed as void* to keep htslib out
	 * of this header. */
	void **bams;
	int    n_bams;
	int    cap_bams;
	/* --meth (D3) only: the ORIGINAL, unconverted read bases captured at
	 * ingest *before* the in-place C->T (R1) / G->A (R2) projection
	 * overwrites `seq`. NUL-terminated ASCII, length `l_seq`. NULL for
	 * non-meth reads (no behavior change).
	 *
	 * It replaced the `YS:Z:` comment carrier (no longer written), so the D3
	 * extension/scoring (PR-4) and the SAM/XM writers (PR-5) read the
	 * original bases without parsing a comment in the hot path.
	 *
	 * ORIENTATION CONTRACT (spec S1): stored in the SAME orientation/order as
	 * `seq` at ingest — i.e. original read order, exactly as it came off the
	 * sequencer. It is NOT pre-reverse-complemented. Every downstream consumer
	 * MUST apply the SAME reverse-complement to `meth_orig_seq` that it applies
	 * to `seq`/the projected read — notably the extension/scoring path and
	 * `mem_matesw` (which reverse-complements the mate before rescue), and the
	 * SAM/XM emitters. Storing `seq` projected-forward while CIGAR/MD describe
	 * the original (or vice versa) yields an internally inconsistent BAM. */
	char  *meth_orig_seq;
	/* --meth (D3) only: the read's bisulfite chemistry from read number
	 * (R1 = 1 = OT/C->T, R2 = 0 = OB/G->A; SE = R1). -1 for non-meth. Used by the
	 * seed-chemistry filter in meth_seed_to_orig to drop cross-chemistry seeds. */
	int8_t meth_base_ot;
	/* How `seq` holds the bases (BSEQ_SEQ_*, defined after the struct; the
	 * packing is in read_pack.h): BSEQ_SEQ_ASCII (0, as read),
	 * BSEQ_SEQ_PACKED (two bits a base, set only by mem's reader, between
	 * ingest and the process step) or BSEQ_SEQ_UNPACKED (ASCII again, in the
	 * process step's scratch, which is freed once the read's records are
	 * built: seq dangles after that). Code tests only for BSEQ_SEQ_PACKED;
	 * BSEQ_SEQ_UNPACKED is a marker, so a debugger can tell a read whose seq
	 * points into that scratch from one the reader kept as ASCII. Every
	 * producer zeroes the struct, so 0 is the default; only mem's pipeline sets
	 * the others. Fits in the padding after
	 * meth_base_ot, so sizeof(bseq1_t) is unchanged. */
	uint8_t seq_packed;
	/* Length of `sam` in bytes, set wherever `sam` is set, so the SAM writer
	 * need not strlen each record. 0 means not known (the writer then uses
	 * strlen): a record too long for 32 bits, or a producer that does not set
	 * it. Fits in the padding after seq_packed, so sizeof(bseq1_t) is
	 * unchanged. */
	uint32_t l_sam;
} bseq1_t;

/* bseq1_t.seq_packed values. */
#define BSEQ_SEQ_ASCII    0  /* seq: l_seq ASCII bytes + NUL, as read */
#define BSEQ_SEQ_PACKED   1  /* seq: read_pack_bytes(l_seq) packed bytes, all A/C/G/T */
#define BSEQ_SEQ_UNPACKED 2  /* seq: ASCII again, in the process step's scratch
                              * (a marker only: no code tests for it) */

/* The bseq1_t::l_sam value for a record of `l` bytes (0: too long to hold). */
static inline uint32_t bseq_sam_len(size_t l)
{
	return l <= (size_t) UINT32_MAX ? (uint32_t) l : 0;
}

extern int bwa_verbose;
/* Bytes of a read-group ID buffer (mem_opt_t::rg_id, bwa_rg_parse): an ID of
 * at most 255 characters and its NUL. */
#define BWA_RG_ID_SIZE 256
/* `--alt-project primary`: when nonzero, bwa_build_sam_hdr writes no @SQ for an
 * ALT contig (generated, sidecar or -H) and the --bam writer maps ALT contigs
 * to no header entry. 0 (every other mode) leaves the header untouched. */
extern int bwa_hdr_primary_only;

/* The input errors both paired readers (bseq_read_orig, bseq_read_fast)
 * raise with err_fatal, so their wording stays in step.
 *
 * BSEQ_UNEVEN_FMT: the two files hold different numbers of reads. Its
 * arguments are the file that ended first ("1st" or "2nd") and the number of
 * records that file holds. BSEQ_UNEVEN_HINT ends it.
 *
 * BSEQ_INPUT_ERR_FMT: a malformed record or a decode error. Its arguments are
 * the input ("1st" or "2nd") and the record number, counted from 0 in that
 * file. For a malformed record it is the failing record. For a decode error
 * it is the record the reader was parsing when the decoder reported the
 * error: on paired input --legacy-reader finds the record the cut falls in
 * (on a single input, only if the cut leaves that record malformed; any other
 * cut is reported at close, through err_gzclose), and the default reader can
 * stop short of it (fast_reader_bseq.h). */
#define BSEQ_UNEVEN_HINT " (paired files must hold the same number of reads)"
#define BSEQ_UNEVEN_FMT "the %s file has fewer sequences: it holds %ld" BSEQ_UNEVEN_HINT
#define BSEQ_INPUT_ERR_FMT "malformed FASTQ record or read/decode error in the %s input (record %ld)"

#ifdef __cplusplus
extern "C" {
#endif
    /* On success (return != NULL) *arena_out receives the per-chunk bump arena
     * that backs the returned reads' name/seq/qual fields; the caller owns it
     * and must read_arena_destroy() it after the chunk is fully consumed. At
     * EOF (return NULL) *arena_out is set to NULL and there is nothing to free.
     * See read_arena.h and the PIPE-F6 note for the ownership contract.
     * A malformed record, a decode error or paired files with different read
     * counts terminate the process via err_fatal.
     *
     * smart_pair (-p, one interleaved input): cut the batch only between
     * templates, as bseq_read_fast_ex documents; 0 is the even-record-count
     * cut. With it, `held` must point to this reader's state for ks1_: an int
     * the caller owns, sets to 0 before the first call and passes to every
     * call on the same ks1_ (kseq_t has no room for it). *held is 1 between
     * two calls when ks1_ still holds a record the earlier call read and left
     * for the next batch. `held` is not read when smart_pair is 0, and
     * smart_pair has no effect with a second input (ks2_ != NULL). */
    bseq1_t *bseq_read_orig(int64_t chunk_size, int *n_, void *ks1_, void *ks2_, int64_t *s,
                            read_arena_t **arena_out, int smart_pair, int *held);

    bseq1_t *bseq_read_one_fasta_file(int64_t chunk_size, int *n_, gzFile fp, int64_t *s,
                                      read_arena_t **arena_out);
    
    void bseq_classify(int n, bseq1_t *seqs, int m[2], bseq1_t *sep[2]);
    
	void bwa_fill_scmat(int a, int b, int8_t mat[25]);
    
	/* Test hook. Band within which ksw_global2's score and CIGAR are certified for a query
	 * and a reference of any lengths, or -1: the M = 5 band of bwa_cert_band (cigar_cert.h),
	 * which bwa_gen_cigar3 and bwa_gen_cigar4 call. */
	int bwa_global_cert_band(const int8_t mat[25], int o_del, int e_del, int o_ins, int e_ins,
	                         int qlen, const uint8_t *query, int tlen, const uint8_t *rseq);
	/* Test hook. Equal lengths: 1 when ksw_global2's result is provably the ungapped
	 * alignment (one M run scoring the diagonal) for an M x M matrix, M = 5 or 7 (the
	 * --meth-context cpg alphabet, whose CIGARs bwa_gen_cigar4_m<7> certifies through the
	 * same code); aborts on any other M (bwa_diag_excursions_test returns -1 instead, since
	 * its callers probe the contract's edges). */
	int bwa_global_diag_certified(const int8_t *mat, int M, int o_del, int e_del, int o_ins, int e_ins,
	                              int len, const uint8_t *query, const uint8_t *rseq);
	/* Test hook: cigar_cert.cpp's excursion scan behind bwa_global_diag_certified, for an M x M
	 * matrix (M = 5 or 7), by path 0 (scalar), 1 (as dispatched), 2 (the vector form with
	 * one diagonal dropped, a sabotage control) or 3 (the vector form); 1/0 for the scan's
	 * answer, -1 when paths 2 and 3 do not apply on this tier or scoring (exactly when the
	 * dispatch runs the scalar), or on any path when M is not 5 or 7, v is outside 1..16,
	 * L, o_min or e_pair is negative, o_min or e_pair is above 2^20 or path is outside 0..3. */
	int bwa_diag_excursions_test(const int8_t *mat, int M, int o_min, int e_pair, int v, int L,
	                             const uint8_t *query, const uint8_t *rseq, int path);
	/* The band bwa_gen_cigar4 uses for a gapped region of l_query query and rlen
	 * reference bases given the caller's band w_ (`match` = mat[0]), before the
	 * certified-band narrowing, which keeps the score and CIGAR (see bwa.cpp). */
	int bwa_gen_cigar_band(int match, int o_del, int e_del, int o_ins, int e_ins, int w_,
	                       int l_query, int64_t rlen);
	uint32_t *bwa_gen_cigar(const int8_t mat[25], int q, int r, int w_,
							int64_t l_pac, const uint8_t *pac, int l_query,
							uint8_t *query, int64_t rb, int64_t re,
							int *score, int *n_cigar, int *NM);
	
	uint32_t *bwa_gen_cigar2(const int8_t mat[25], int o_del, int e_del,
							 int o_ins, int e_ins, int w_, int64_t l_pac,
							 const uint8_t *pac, int l_query, uint8_t *query,
							 int64_t rb, int64_t re, int *score,
							 int *n_cigar, int *NM);

	/* As bwa_gen_cigar2, plus `nm_from_mat`: 0 counts every literal base
	 * difference in NM (bwa default); 1 counts only those the scoring matrix
	 * penalises. MD lists every literal difference either way. --meth uses 1 so
	 * a bisulfite conversion is not an edit for NM, as for the DP, while MD
	 * still records it. */
	uint32_t *bwa_gen_cigar3(const int8_t mat[25], int o_del, int e_del,
							 int o_ins, int e_ins, int w_, int64_t l_pac,
							 const uint8_t *pac, int l_query, uint8_t *query,
							 int64_t rb, int64_t re, int *score,
							 int *n_cigar, int *NM, int nm_from_mat);

	/* As bwa_gen_cigar3, plus `want_md`: 0 builds no MD string, so the returned
	 * buffer holds only the n_cigar ops (no MD, no NUL after them); 1 builds the
	 * literal MD; 2 builds a short MD that lists only the mismatches NM counts
	 * (the same as 1 when `nm_from_mat` is 0). NM is the same value in all three.
	 *
	 * `m` is the alphabet size of `mat` (target-major mat[ref*m + read]): 5, as
	 * for bwa_gen_cigar3, or 7 for a --meth-context cpg matrix (meth_model.h).
	 * With m = 7 the fetched window is CpG-labelled in its fetch frame
	 * (meth_label_cpg) before the DP, so the CpG rows of `mat` apply; `bns` must
	 * then be the original reference's (the one `pac` belongs to). NM reads the
	 * matrix at the labelled code; MD compares and prints plain bases. `bns` is
	 * not read for m = 5 and may be NULL. */
	uint32_t *bwa_gen_cigar4(const int8_t *mat, int m, const bntseq_t *bns,
							 int o_del, int e_del,
							 int o_ins, int e_ins, int w_, int64_t l_pac,
							 const uint8_t *pac, int l_query, uint8_t *query,
							 int64_t rb, int64_t re, int *score,
							 int *n_cigar, int *NM, int nm_from_mat, int want_md);

	/* The sum of mat[rseq[k] * 5 + query[k]] over k in [0, L) (bases 0..4, mat 5x5 target-major),
	 * vectorised; query has q_before bytes before it and q_after from its start to its end in
	 * readable memory, rseq r_before / r_after likewise. The --meth seed start score. */
	int bwa_diag_score5_in(const int8_t *mat, int L, const uint8_t *query, const uint8_t *rseq,
						   int q_before, int q_after, int r_before, int r_after);

	/* emit_unpacked_ref=0 (the default) skips writing `<prefix>.0123`. `mem`
	 * pac-fetches the original reference from `<prefix>.pac` on demand
	 * (bns_get_seq_v2), so the unpacked `.0123` (~8x the `.pac`) is never read
	 * and not worth building. Pass 1 only to emit it for an external consumer
	 * that still requires the unpacked file (e.g. bwa-mem2). `int` (not bool)
	 * and a C++-only default keep this declaration valid C: bwa.h is inside
	 * extern "C" and is transitively included by fast_reader_bseq.c.
	 *
	 * sa_compx=3 (the default) reproduces the historical SA sample rate
	 * (1/8) byte-for-byte; `bwa-mem3 index -u INT` overrides it, validated
	 * to [0,6] by the CLI before it reaches here. */
#ifdef __cplusplus
	int bwa_idx_build(const char *fa, const char *prefix, int emit_unpacked_ref = 0, int sa_compx = 3);
#else
	int bwa_idx_build(const char *fa, const char *prefix, int emit_unpacked_ref, int sa_compx);
#endif

	/* `compat` selects the output-compatibility target whose @HD policy the
	 * header follows; NULL means COMPAT_TARGET_OFF (bwa-mem3's native output).
	 * It shapes only the default @HD -- a user's -H or a <prefix>.hdr still
	 * wins, and @SQ is untouched. A failed or short write of the header to fp,
	 * or one that leaves fp's error flag set, is fatal, naming `out_name` (the
	 * -o path, or "-" for stdout; NULL: "-"). */
	void bwa_print_sam_hdr2(const bntseq_t *bns, const char *idx_hdr_lines,
	                        const char *hdr_line, FILE *fp,
	                        const compat_target_t *compat, const char *out_name);
	/* Append the complete output header that bwa_print_sam_hdr2 prints -- the
	 * one definition the SAM-text and --bam writers share -- to `out`, ending
	 * with `pg` (the @PG text; NULL for none). Precedence and the verbatim @SQ
	 * rule are documented at the definition (bwa.cpp). Returns 0, or -1 if
	 * `out` could not be grown. */
	int bwa_build_sam_hdr(kstring_t *out, const bntseq_t *bns, const char *idx_hdr_lines,
	                      const char *hdr_line, const char *pg, const compat_target_t *compat);
	/* Allocated copy without SQ naming an is_alt contig of bns. Keeps all
	 * other records, including non-ALT AH tags, verbatim. Adds counts to
	 * n_dropped/n_ah_kept. Caller initializes counters/failed to zero and
	 * frees result. NULL input returns NULL; OOM sets *failed, returns NULL. */
	char *bwa_drop_alt_sq(const char *lines, const bntseq_t *bns,
	                      int *n_dropped, int *n_ah_kept, int *failed);
	/* Append the generated @SQ record for `ann` (SN, LN, and AH:* when the
	 * contig is ALT) to `out`, without a trailing newline. The single
	 * definition shared by the SAM-text, --bam and --meth writers. Returns 0,
	 * or -1 if `out` could not be grown -- on -1 no record was appended and
	 * `out->s` may be NULL, so callers must not emit `out`. */
	int bwa_format_sq_line(kstring_t *out, const bntann1_t *ann);
	/* Render the `pa` tag value -- the ratio of a hit's score to the score of
	 * the better overlapping ALT hit -- into `buf`, which must be at least
	 * BWA_PA_TEXT_MAX bytes. Returns the length written, excluding the NUL.
	 *
	 * The single definition shared by the SAM-text, --bam and --meth writers.
	 * It exists because those three used to render `pa` independently: the SAM
	 * path rounded to three decimals (as both upstreams do) while the two BAM
	 * paths stored the raw quotient, so a `--bam` run and a `samtools view -b`
	 * of the same run's SAM disagreed on ~90% of the records that carry the
	 * tag (fg-labs/bwa-mem3#365). `alt_sc` must be non-zero. The return is
	 * always positive: there is no short-render path, because one would make
	 * the SAM and BAM writers disagree again. */
	int bwa_format_pa_value(char *buf, int score, int alt_sc);
	/* The same value as the float32 a BAM `pa:f:` field holds, i.e. exactly
	 * what a consumer that parses the SAM token above would store. Derived
	 * from that token rather than computed independently: rounding the
	 * quotient arithmetically is NOT equivalent, because printf breaks a tie
	 * at the fourth decimal to even where round() breaks it away from zero
	 * (39/48 renders as 0.812, not 0.813). */
	float bwa_pa_tag_value(int score, int alt_sc);
	/* True if SAM header text `s` contains a record whose type is `tag`
	 * ("@HD\t", "@SQ\t", ...), as the first line or after a newline. The type
	 * may be any length; an empty one matches nothing. */
	int bwa_hdr_text_has_type(const char *s, const char *tag);
	/* Iterate newline-separated SAM header records. Start with *p at the text;
	 * sets *line/*len to the next record (no newline) and advances *p, returning
	 * 1, or returns 0 at end of text. */
	int bwa_hdr_next_line(const char **p, const char **line, size_t *len);
	/* True if the header record `line` (`len` bytes, no newline) is an @RG or
	 * @PG whose ID: also names a record of the same type in `user_hdr`, the
	 * user's -R/-H header text (NULL for none). SAM requires those IDs to be
	 * unique, so a writer forwarding index-sidecar records drops each one the
	 * user's text redeclares: user > sidecar, as for @HD and @SQ. Only the
	 * first ID: tag of a record counts, as in htslib; a record without one is
	 * never overridden. The single definition shared by the SAM-text, --bam
	 * and --meth writers. */
	int bwa_hdr_record_overridden(const char *line, size_t len, const char *user_hdr);
	/* Allocate the dictionary fallback path; caller frees the result. */
	char *bwa_dict_path(const char *prefix);
	/* Open .hdr then dictionary. strict rejects existing unreadable/nonregular
	 * metadata instead of falling back. path is allocated even on absence;
	 * error is nonzero only for a strict inspection/open failure. */
	FILE *bwa_open_index_header(const char *prefix, int strict, char **path, int *error);
	/* The sidecar's header lines, or NULL; a .dict's @HD is left out. */
	char *bwa_load_hdr_from_index(const char *prefix);
	/* Warn (at bwa_verbose >= 2) when the index marks contigs ALT but the
	 * sidecar's @SQ block carries no AH for them. The sidecar is authoritative
	 * and is never modified; this only reports the gap and its remedy. */
	void bwa_warn_sidecar_missing_AH(const bntseq_t *bns,
	                                 const char *idx_hdr_lines,
	                                 const char *prefix);
	/* Parse an -R read-group line. Returns the line after one bwa_escape pass
	 * (malloc'd; the caller frees it) and writes its ID, the text after the
	 * first "\tID:" up to the next TAB or newline, NUL-terminated, to id. A
	 * line that does not start with "@RG", has no "\tID:" or has an ID that is
	 * empty or longer than 255 characters returns NULL, leaves id empty and
	 * points *why at the reason. Reads and writes no global and prints nothing,
	 * so every caller (mem_opt_set_rg and fastq_list_read, which report *why)
	 * applies the same rules. */
	char *bwa_rg_parse(const char *s, char id[BWA_RG_ID_SIZE], const char **why);
	char *bwa_insert_header(const char *s, char *hdr);
	char *bwa_insert_header_file(FILE *fp, char *hdr);
#ifdef __cplusplus
}
#endif

#endif
