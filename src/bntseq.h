/* The MIT License

   Copyright (c) 2008 Genome Research Ltd (GRL).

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

/* Contact: Heng Li <hli@jimmy.harvard.edu> */

#ifndef BWT_BNTSEQ_H
#define BWT_BNTSEQ_H

#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <zlib.h>

#ifndef BWA_UBYTE
#define BWA_UBYTE
typedef uint8_t ubyte_t;
#endif

typedef struct {
	int64_t offset;
	int32_t len;
	int32_t n_ambs;
	uint32_t gi;
	int32_t is_alt;
	char *name, *anno;
} bntann1_t;

typedef struct {
	int64_t offset;
	int32_t len;
	char amb;
} bntamb1_t;

/* SAM-A3: bucket width (in bp, as a power-of-two shift) for the position->rid
 * acceleration table. One int32 table entry per 2^SHIFT bp of the packed
 * forward genome, plus one trailing bracket entry. At 2^14 (16 KiB) the hg38
 * (~3.1 Gbp) table is ~189k entries (~0.75 MB); the per-query search is bounded
 * by log2 of the number of contig starts inside a single bucket window (see
 * bns_pos2rid / bns_build_pos2rid). */
#define BNS_POS2RID_SHIFT 14

typedef struct {
	int64_t l_pac;
	int32_t n_seqs;
	uint32_t seed;
	bntann1_t *anns; // n_seqs elements
	int32_t n_holes;
	bntamb1_t *ambs; // n_holes elements
	FILE *fp_pac;
	/* SAM-A3: coarse position->rid bucket table, or NULL when not built.
	 * pos2rid_bucket[p >> BNS_POS2RID_SHIFT] holds the largest rid whose
	 * anns[rid].offset <= (bucket start); that entry and the next one bracket
	 * the exact rid, which bns_pos2rid resolves with a binary search over the
	 * bracket. The same allocation (bns_build_pos2rid) then holds, after the
	 * n_buckets + 1 bucket entries, the n_seqs contig-name lengths
	 * (bns_name_len_index, bns_name_len) and, 8-byte aligned, a packed copy of
	 * anns[].offset closed by INT64_MAX (bns_rid_off_index, bns_rid_off). The
	 * field keeps the bucket table's name and type: it is the one pointer the
	 * detach and free paths below handle, and the other two regions are only
	 * ever reached through those helpers, never by indexing it directly.
	 *
	 * Derived from anns[].offset and NOT serialized. Both ends uphold that:
	 * every writer that copies this struct wholesale detaches the pointer
	 * first so the image carries NULL (bwa_shm_pack_into), and
	 * every restore path that memcpy's it back (shm attach, mem-blob restore)
	 * resets this to NULL and rebuilds via bns_build_pos2rid before the first
	 * lookup. The reader-side reset is deliberately unconditional rather than
	 * relying on the writer: an image staged by an older or out-of-tree writer
	 * may still carry a heap address from that process, which is meaningless
	 * (and unfreeable) here. */
	int32_t *pos2rid_bucket;
} bntseq_t;

extern unsigned char nst_nt4_table[256];

/* Re-encode one sequence byte to its nt4 code. A value already in [0, limit)
 * passes through (limit is 4 for the plain path, 5 for callers that already hold
 * N=4); anything else is mapped through nst_nt4_table. The parameter is
 * unsigned char, so a signed `char` argument converts value-mod-256 at the call
 * boundary -- a high-bit byte (>= 0x80) can never sneak past the guard as a
 * negative value and be stored verbatim / index the table out of bounds. */
static inline unsigned char nst_nt4_decode(unsigned char c, unsigned char limit) {
    return c < limit ? c : nst_nt4_table[c];
}

/* nst_nt4_decode(c, 4) from compares instead of a table read: the table maps
 * only A/C/G/T of either case to 0..3 and every other byte to 4, and clearing
 * bit 5 folds a lowercase letter onto its uppercase one and moves no other
 * byte onto A, C, G or T. A byte below 4 passes through, as in
 * nst_nt4_decode. A loop of these compares and selects is vector code; a loop
 * of table reads is not. */
static inline unsigned char nst_nt4_code4(unsigned char c) {
    const unsigned char u = (unsigned char)(c & 0xDF);
    unsigned char r = 4;
    r = u == 'A' ? 0 : r;
    r = u == 'C' ? 1 : r;
    r = u == 'G' ? 2 : r;
    r = u == 'T' ? 3 : r;
    return c < 4 ? c : r;
}

/* nst_nt4_decode(c, 4) over the n bytes at s, in place (nst_nt4_code4). */
static inline void nst_nt4_decode4_inplace(unsigned char *s, size_t n) {
    for (size_t i = 0; i < n; ++i) s[i] = nst_nt4_code4(s[i]);
}

/* 2-bit pac primitives — published so callers in other TUs (e.g. the
 * meth XM:Z slice path) can decode bases inline without going through
 * the malloc'ing bns_get_seq path. `pac` is the standard 2-bit packed
 * buffer (4 bases/byte, top-first); `l` is the global bp offset.
 *
 * Arguments must be side-effect-free: `l` is evaluated 3x in _get_pac
 * and 3x in _set_pac. The macro bodies are fully parenthesized so that
 * arithmetic on the result (e.g. `_get_pac(pac, i) + 1`) sees the
 * intended `& 3` masking instead of `& (3 + 1)`. */
#ifndef _get_pac
#define _get_pac(pac, l) ((((pac)[(l) >> 2]) >> ((~(l) & 3) << 1)) & 3)
#endif
#ifndef _set_pac
#define _set_pac(pac, l, c) ((pac)[(l) >> 2] |= (uint8_t)((c) << ((~(l) & 3) << 1)))
#endif

/* dst[i] = nst_nt4_decode(src[i], 4) for the n bytes at src (nst_nt4_code4);
 * dst and src must not overlap. */
static inline void nst_nt4_decode4_copy(unsigned char *__restrict dst, const unsigned char *__restrict src, size_t n) {
    for (size_t i = 0; i < n; ++i) dst[i] = nst_nt4_code4(src[i]);
}

#ifdef __cplusplus
extern "C" {
#endif

	void bns_dump(const bntseq_t *bns, const char *prefix);
	bntseq_t *bns_restore(const char *prefix);
    /* Same metadata, ALT handling and open .pac as bns_restore, but no
     * reference-length-scaled position table. Validate file/header consistency
     * before calling bns_build_pos2rid if the consumer needs that table. */
    bntseq_t *bns_restore_metadata(const char *prefix);
    /* The same metadata from streams the caller opened, and closes, on the
     * .ann and .amb (the names only label messages), and on the .alt when
     * fp_alt is not NULL (NULL flags no ALT contig). Opens no file, so it
     * never exits on one it cannot open, and leaves fp_pac NULL. A malformed
     * or unreadable .ann or .amb, or a read error on the .alt, still ends the
     * process, as in bns_restore. */
    bntseq_t *bns_restore_metadata_fp(const char *ann_filename, FILE *fp_ann,
                                      const char *amb_filename, FILE *fp_amb,
                                      const char *alt_filename, FILE *fp_alt);
	/* Build the .pac path bns_restore opens for `prefix` ("<prefix>.pac") into
	 * `out` (sized `outsz`, e.g. PATH_MAX); aborts if it would not fit. */
	void bns_pac_path(char *out, size_t outsz, const char *prefix);
	/* The same for the .alt sidecar bns_restore reads the ALT contig names from
	 * ("<prefix>.alt"); `mem --alt-project` reads the alignments from it too. */
	void bns_alt_path(char *out, size_t outsz, const char *prefix);
	/* The longest contig name an index carries, in characters: .ann keeps at
	 * most this many, and bns_restore matches .alt names of up to this length,
	 * so any contig of the index can be flagged ALT. A longer .alt name names
	 * no contig and flags nothing. */
#define BNS_MAX_NAME 8192
	bntseq_t *bns_restore_core(const char *ann_filename, const char* amb_filename, const char* pac_filename);
    /* Read only the .ann header, without allocating contig records or opening
     * .pac. Returns 1 on success, 0 with a diagnostic for malformed/unreadable headers. */
    int bns_read_ann_header(const char *path, int64_t *l_pac, int32_t *n_seqs, uint32_t *seed);
    /* Check the open .pac's exact size and trailing l_pac%4 byte against .ann.
     * Does not move its file offset. Returns 1, or 0 with a repair diagnostic. */
    int bns_pac_fp_size_ok(const char *func, const char *pac_path, FILE *fp_pac, int64_t l_pac);
	/* --meth: NULL when `seed` metadata is compatible with the layout `index --meth`
	 * writes for `orig` (the <prefix> index): contigs r<name>, f<name> for each original contig, in
	 * order, each the original's length, which is the layout meth_seed_to_orig maps seeds through.
	 * Otherwise a short static description of the first difference. Names and lengths are metadata checks, not content provenance: a same-length
	 * sequence substitution may pass. */
	const char *bns_meth_seed_mismatch(const bntseq_t *seed, const bntseq_t *orig);
	/* The contig name and annotation of one FASTA record, from kseq's name and comment, as `index`
	 * stores them; the --meth seed writer names its r/f contigs from the same name. kseq ends the
	 * name at the first blank, so `> chr1 desc` and `>\tchr1` give an empty name and the comment
	 * `chr1 desc`. An empty name takes the comment's first word (blanks before it skipped), and
	 * the annotation is the rest less the one blank that ends the word, as kseq drops the one
	 * blank that ends a name: `> chr1  desc` and `>chr1  desc` both give the annotation ` desc`.
	 * A header with no word after its '>' (`>` alone, or blanks only) keeps the empty name a bare
	 * '>' has always had. A non-empty name and its comment are returned as they are. Blanks are
	 * the isspace() set, which kseq and the .ann reader split on. The name, and an empty name's
	 * comment, end at a NUL byte, as the strdup() that stored them did, so a header whose name
	 * starts with a NUL is read as a blank-led one. The pointers point into the inputs; a zero
	 * anno_len means no annotation. */
	typedef struct {
		const char *name, *anno;
		size_t name_len, anno_len;
	} bns_fasta_header_t;
	bns_fasta_header_t bns_fasta_header(const char *name, size_t name_len, const char *comment, size_t comment_len);
	void bns_destroy(bntseq_t *bns);
	/* Drop every isspace() byte from s[0..l) in place, NUL-terminate at the new length and
	 * return it; s must hold l + 1 bytes (a kseq buffer does). A space, tab or the lone '\r'
	 * of a blank CRLF line inside a sequence is not a base, and the .amb cannot hold it as a
	 * hole. Every index-time reader of the reference FASTA (bns_fasta2bntseq and the --meth
	 * preflight and seed writer) calls this, so all of them see the same bases. */
	size_t bns_seq_strip_space(char *s, size_t l);
	int64_t bns_fasta2bntseq(gzFile fp_fa, const char *prefix);
	/* The most bases one contig of an index can have: the .ann stores a contig's length as
	 * int32_t, and a SAM @SQ LN cannot be longer either. */
#define BNS_MAX_CONTIG_LEN INT32_MAX
	/* The checks every load of an index makes on its contig table, from the .ann or a staged
	 * segment: names are unique (each is one SAM @SQ line), and the contigs tile [0, l_pac) in
	 * order, none with a negative length (an empty one is allowed: older indexes have them).
	 * Reads l_pac, n_seqs and anns. Returns 1, or 0 with what is wrong in `why`, which must not
	 * be NULL. */
	int bns_anns_ok(const bntseq_t *bns, char *why, size_t why_size);
	/* The same for the holes, from the .amb or a staged segment: each lies inside
	 * [0, l_pac), has a positive length and starts no earlier than the one before it ends
	 * (bns_iter_ambi searches them by offset). Reads l_pac, n_holes and ambs. */
	int bns_ambs_ok(const bntseq_t *bns, char *why, size_t why_size);
	/* Unit-test seam: set the limit BnsContigCheck checks (BNS_MAX_CONTIG_LEN restores
	 * it), so a test reaches the refusal through its real callers with a small FASTA.
	 * Production code never calls it. */
	void bns_set_max_contig_len_for_test(int64_t len);
	int bns_pos2rid(const bntseq_t *bns, int64_t pos_f);
	/* SAM-A3: build the coarse position->rid bucket table (see bntseq_t).
	 * Idempotent and safe on NULL: a no-op if bns is NULL, the table is
	 * already built, or l_pac/n_seqs are non-positive (bns_pos2rid then
	 * transparently falls back to the exact binary search). */
	void bns_build_pos2rid(bntseq_t *bns);
	/* Where bns_build_pos2rid's allocation keeps the contig-name lengths, in
	 * int32 units from pos2rid_bucket: after the n_buckets + 1 bucket entries. */
	static inline size_t bns_name_len_index(int64_t l_pac)
	{
		return (size_t)(l_pac >> BNS_POS2RID_SHIFT) + 2;
	}
	/* strlen(bns->anns[rid].name), read from the copy bns_build_pos2rid keeps
	 * after its bucket table; measured here when that table was not built. */
	static inline size_t bns_name_len(const bntseq_t *bns, int rid)
	{
		if (bns->pos2rid_bucket != NULL) {
			const int32_t l = bns->pos2rid_bucket[bns_name_len_index(bns->l_pac) + (size_t)rid];
			if (l >= 0) return (size_t)l;
		}
		return strlen(bns->anns[rid].name);
	}
	/* Where bns_build_pos2rid's allocation keeps its copy of anns[].offset, in
	 * int32 units from pos2rid_bucket: after the n_buckets + 1 bucket entries and
	 * the n_seqs name lengths, rounded up to 8 bytes. */
	static inline size_t bns_rid_off_index(int64_t l_pac, int32_t n_seqs)
	{
		return (bns_name_len_index(l_pac) + (size_t)n_seqs + 1) & ~(size_t)1;
	}
	/* anns[rid].offset for rid in [0, n_seqs), packed into one array, and
	 * INT64_MAX at n_seqs. Requires a built table. */
	static inline const int64_t *bns_rid_off(const bntseq_t *bns)
	{
		return (const int64_t *)(bns->pos2rid_bucket + bns_rid_off_index(bns->l_pac, bns->n_seqs));
	}
	/* Iterate over the bns->ambs intervals overlapping [pos_f, pos_f + len),
	 * in sorted (offset) order. `fn` receives the half-open interval
	 * [amb_st, amb_en) clipped to [pos_f, pos_f + len) plus the caller
	 * context. Iteration stops when fn returns nonzero. Returns the last
	 * fn return value (0 if no intervals visited). */
	typedef int (*bns_amb_visit_fn)(int64_t amb_st, int64_t amb_en, void *ctx);
	int bns_iter_ambi(const bntseq_t *bns, int64_t pos_f, int len,
	                  bns_amb_visit_fn fn, void *ctx);
	/* Whether forward-strand bases [a, a + len) and [b, b + len) of the 2-bit
	 * `pac` are identical. Both ranges must lie in [0, l_pac). Ambiguous (N)
	 * positions compare by their stored 2-bit code, as bns_get_seq_into decodes
	 * them. */
	int bns_pac_fwd_equal(int64_t l_pac, const uint8_t *pac, int64_t a, int64_t b, int64_t len);
	/* Decode forward/reverse-complement bases [beg, end) of `pac` into
	 * caller-provided `dst` (capacity must be >= max(end - beg, 0)).
	 * `dst` is filled with 2-bit-decoded bases (0..3 = A/C/G/T); ambiguous
	 * (N) positions are NOT marked here — callers that care consult
	 * bns->ambs separately (see bns_iter_ambi). On bridging the
	 * forward/reverse boundary `*len_out` is set to 0 and dst is
	 * untouched. Otherwise `*len_out == end - beg` (after end-clamp to
	 * `2 * l_pac` and beg-clamp to 0). */
	void bns_get_seq_into(int64_t l_pac, const uint8_t *pac,
	                      int64_t beg, int64_t end,
	                      uint8_t *dst, int64_t *len_out);
	void bns_fetch_seq_into(const bntseq_t *bns, const uint8_t *pac,
	                        int64_t *beg, int64_t mid, int64_t *end, int *rid,
	                        uint8_t *dst, int64_t *len_out);
	// Zero-copy v2 variants used by mem_chain2aln_across_reads_V2 and the
	// mem_matesw_batch_* path. Callers must NOT free the returned pointer.
	//
	// Two lifetime regimes, selected by `ref_string`:
	//   - ref_string != NULL: returns a pointer into the pre-unpacked `.0123`
	//     reference materialized at startup. Stable for the run; any number of
	//     windows may be held live at once.
	//   - ref_string == NULL (pac-fetch): the `.0123` was not loaded, so the
	//     window is reconstructed on demand from `pac` into a PER-THREAD scratch
	//     buffer. SINGLE LIVE WINDOW — the returned pointer aliases scratch that
	//     this thread's NEXT v2 call overwrites, so each caller must consume (or
	//     copy) the window before fetching again on the same thread. Do NOT cache
	//     multiple pac-fetch windows across calls.
	// The seqb scratch arg is currently unused by both v2 variants (kept for
	// signature parity with their original definition); pass any buffer or NULL.
	uint8_t *bns_get_seq_v2(int64_t l_pac, const uint8_t *pac, int64_t beg, int64_t end,
	                        int64_t *len, uint8_t *ref_string, uint8_t *seqb);
	uint8_t *bns_fetch_seq_v2(const bntseq_t *bns, const uint8_t *pac,
	                          int64_t *beg, int64_t mid, int64_t *end, int *rid,
	                          uint8_t *ref_string, uint8_t *seqb);
	// The window arithmetic of bns_fetch_seq_v2 without the fetch: swaps
	// [*beg, *end) into order, sets *rid to the contig holding `mid`, and clamps
	// the window to that contig on mid's strand. For callers that need only the
	// clamped bounds and rid, not the bases.
	void bns_fetch_bounds(const bntseq_t *bns, int64_t *beg, int64_t mid, int64_t *end, int *rid);
	// bns_fetch_seq_v2 / bns_fetch_bounds for a caller that already knows which
	// contig `mid` should fall in. When bns_pos_in_rid(mid's forward position,
	// rid_hint) holds, *rid = rid_hint without the bns_pos2rid lookup; otherwise
	// (including a rid_hint outside [0, n_seqs)) the lookup runs as before. For
	// 0 <= mid < 2 * l_pac on an index with non-decreasing anns[].offset (which
	// bns_pos2rid itself assumes), the outputs are identical to the unhinted
	// functions for every rid_hint. The unhinted functions stay as the plain API
	// (and are the hinted ones with rid_hint = -1).
	uint8_t *bns_fetch_seq_v2_rid(const bntseq_t *bns, const uint8_t *pac,
	                              int64_t *beg, int64_t mid, int64_t *end, int rid_hint, int *rid,
	                              uint8_t *ref_string, uint8_t *seqb);
	void bns_fetch_bounds_rid(const bntseq_t *bns, int64_t *beg, int64_t mid, int64_t *end,
	                          int rid_hint, int *rid);
	int bns_intv2rid(const bntseq_t *bns, int64_t rb, int64_t re);

#ifdef __cplusplus
}
#endif

static inline int64_t bns_depos(const bntseq_t *bns, int64_t pos, int *is_rev)
{
	return (*is_rev = (pos >= bns->l_pac))? (bns->l_pac<<1) - 1 - pos : pos;
}

/* Whether bns_pos2rid(bns, pos_f) == rid, tested from anns[rid] and
 * anns[rid + 1] alone. For pos_f < l_pac, bns_pos2rid returns the largest rid
 * with anns[rid].offset <= pos_f, or 0 when there is none (offsets are
 * non-decreasing). That is `rid` exactly when rid is 0 or starts at or before
 * pos_f, and rid is the last contig or the next one starts after pos_f. Uses
 * anns[rid + 1].offset rather than offset + len so it stays exact whatever the
 * gap between contigs. Requires 0 <= rid < n_seqs and 0 <= pos_f (bns_depos
 * of any position in [0, 2 * l_pac) is). bns_intv2rid repeats this test on the
 * packed offsets (bns_rid_off) inline: a change here must be made there too. */
static inline int bns_pos_in_rid(const bntseq_t *bns, int64_t pos_f, int rid)
{
	return pos_f < bns->l_pac && (rid == 0 || bns->anns[rid].offset <= pos_f) &&
	       (rid + 1 == bns->n_seqs || pos_f < bns->anns[rid + 1].offset);
}

/* The pos2rid bucket whose bracket (entries b and b + 1) bns_intv2rid's
 * in-range lookup reads first for an interval starting at rb (doubled
 * coordinates), or -1 when the table is unbuilt or rb is outside
 * [0, 2 * l_pac), where there is nothing worth prefetching. */
static inline int64_t bns_rid_bucket(const bntseq_t *bns, int64_t rb)
{
	if (bns->pos2rid_bucket == NULL) return -1;
	int is_rev;
	int64_t d = bns_depos(bns, rb, &is_rev);
	if (d < 0) return -1;   // rb < 0 or rb >= 2 * l_pac; depos never reaches l_pac
	return d >> BNS_POS2RID_SHIFT;
}

/* Prefetch that bracket, for a caller that knows rb a few seeds ahead. Entry
 * b + 1 always exists (the table has a trailing entry) and shares b's cache
 * line except when b's entry ends a line. A hint only: nothing reads its
 * result, so it never changes an answer. */
static inline void bns_prefetch_rid_bucket(const bntseq_t *bns, int64_t rb)
{
	int64_t b = bns_rid_bucket(bns, rb);
	if (b >= 0) {
		__builtin_prefetch(&bns->pos2rid_bucket[b], 0, 3);
		__builtin_prefetch(&bns->pos2rid_bucket[b + 1], 0, 3);
	}
}

#endif
