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

   Modified Copyright (C) 2020 Intel Corporation, Heng Li.
   Contacts: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
   Heng Li <hli@jimmy.harvard.edu> 
*/


#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <zlib.h>
#include <unistd.h>
#include <errno.h>
#include <limits.h>
#include <sys/stat.h>
/* SIMD 2-bit->byte unpack fast path in bns_get_seq_into. Written once in SSE2/SSSE3;
 * on ARM it runs via sse2neon (as the rest of the aligner's SSE does), natively on x86.
 * Requires SSSE3 (pshufb) for the reverse strand; the x86 baseline is -mssse3, and
 * sse2neon provides it. Any build below SSSE3 falls back to the scalar LUT (no regression). */
#if defined(__aarch64__) || defined(__ARM_NEON)
#include "simd_compat.h"
#define BNS_SIMD_UNPACK 1
#elif defined(__SSSE3__)
#include <immintrin.h>
#define BNS_SIMD_UNPACK 1
#endif
#include "bntseq.h"
#include "bns_contig_check.h"
#include "utils.h"
#include "macro.h"

#include "kseq.h"
KSEQ_DECLARE(gzFile)

#include "khash.h"
KHASH_MAP_INIT_STR(str, int)

/* Build "<prefix><suffix>" into `out` (sized `outsz`), aborting via err_fatal
 * if the result would exceed `outsz`. Used by the bns_* file-path helpers
 * below; replaces the prior strcpy_s/strcat_s calls. */
static void bns_build_path(char *out, size_t outsz, const char *prefix, const char *suffix)
{
	int n = snprintf(out, outsz, "%s%s", prefix, suffix);
	if (n < 0 || (size_t)n >= outsz)
		err_fatal(__func__, "path too long for prefix '%s' (suffix '%s')", prefix, suffix);
}

/* ASCII -> 2-bit base code: A/C/G/T (either case) -> 0..3, everything else -> 4 (N).
 * '-' is N too. Upstream bwa/bwa-mem2 map it to a separate code 5 that no scoring
 * matrix row defines, so each alignment kernel scored it however its N test happened
 * to work (a read past the 5x5 matrix row in the scalar paths, w_ambig or w_mismatch
 * by SIMD tier and width in the vector ones), and SEQ printed a NUL for it. Mapping it
 * to 4 scores and prints a read '-' as N on every path and tier. The reference parser
 * (bns_fasta2bntseq) treats every code >= 4 as a hole keyed on the raw character, so
 * index construction is unchanged. */
unsigned char nst_nt4_table[256] = {
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4 /*'-'*/, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  3, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  3, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4, 
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4
};

void bns_dump(const bntseq_t *bns, const char *prefix)
{
	char str[PATH_MAX];
	FILE *fp;
	int i;
	{ // dump .ann
		bns_build_path(str, sizeof(str), prefix, ".ann");
		fp = xopen(str, "w");
		err_fprintf(fp, "%lld %d %u\n", (long long)bns->l_pac, bns->n_seqs, bns->seed);
		for (i = 0; i != bns->n_seqs; ++i) {
			bntann1_t *p = bns->anns + i;
			err_fprintf(fp, "%d %s", p->gi, p->name);
			if (p->anno[0]) err_fprintf(fp, " %s\n", p->anno);
			else err_fprintf(fp, "\n");
			err_fprintf(fp, "%lld %d %d\n", (long long)p->offset, p->len, p->n_ambs);
		}
		err_fflush(fp);
		err_fclose(fp);
	}
	{ // dump .amb
		bns_build_path(str, sizeof(str), prefix, ".amb");
		fp = xopen(str, "w");
		err_fprintf(fp, "%lld %d %u\n", (long long)bns->l_pac, bns->n_seqs, bns->n_holes);
		for (i = 0; i != bns->n_holes; ++i) {
			bntamb1_t *p = bns->ambs + i;
			err_fprintf(fp, "%lld %d %c\n", (long long)p->offset, p->len, p->amb);
		}
		err_fflush(fp);
		err_fclose(fp);
	}
}

/* Whether `ann_filename` is the .ann of an `index --meth` seed index. */
static bool bns_is_meth_seed(const char *ann_filename)
{
	static const char suffix[] = ".meth.ann";
	const size_t n = strlen(ann_filename), m = sizeof(suffix) - 1;
	return n >= m && strcmp(ann_filename + n - m, suffix) == 0;
}

int bns_anns_ok(const bntseq_t *bns, char *why, size_t why_size)
{
	khash_t(str) *h = kh_init(str);
	xassert(h != NULL, "out of memory: bns name hash");
	int64_t end = 0;
	int absent;
	why[0] = 0;
	for (int i = 0; i < bns->n_seqs && !why[0]; ++i) {
		const bntann1_t *p = bns->anns + i;
		kh_put(str, h, p->name, &absent);
		xassert(absent >= 0, "out of memory: bns name hash");
		if (!absent)
			snprintf(why, why_size, "contig name '%s' appears more than once", p->name);
		else if (p->len < 0)
			snprintf(why, why_size, "contig '%s' has a negative length (%d)", p->name, p->len);
		else if (p->offset != end)
			snprintf(why, why_size, "contig '%s' has offset %lld and length %d, but the contigs before it end at %lld",
			         p->name, (long long)p->offset, p->len, (long long)end);
		end += p->len;
	}
	if (!why[0] && end != bns->l_pac)
		snprintf(why, why_size, "the contig lengths add up to %lld, not the reference length %lld",
		         (long long)end, (long long)bns->l_pac);
	kh_destroy(str, h);
	return why[0] == 0;
}

int bns_ambs_ok(const bntseq_t *bns, char *why, size_t why_size)
{
	int64_t end = 0;
	for (int i = 0; i < bns->n_holes; ++i) {
		const bntamb1_t *p = bns->ambs + i;
		if (p->offset < 0 || p->len <= 0 || p->offset > bns->l_pac - p->len) {
			snprintf(why, why_size, "hole %d (offset %lld, length %d) is empty or outside the reference (%lld bases)",
			         i, (long long)p->offset, p->len, (long long)bns->l_pac);
			return 0;
		}
		if (p->offset < end) {
			snprintf(why, why_size, "hole %d (offset %lld, length %d) starts before the end of hole %d (%lld)",
			         i, (long long)p->offset, p->len, i - 1, (long long)end);
			return 0;
		}
		end = p->offset + p->len;
	}
	return 1;
}

/* fp_ann / fp_amb: a stream the caller opened on that file (and closes) to read
 * in place of opening the named one, which then only names it in messages;
 * NULL opens the named file, exiting when it cannot, and closes it. A NULL
 * pac_filename opens no .pac (fp_pac stays NULL). */
static bntseq_t *bns_restore_core_impl(const char *ann_filename, FILE *fp_ann,
                                      const char* amb_filename, FILE *fp_amb,
                                      const char* pac_filename, bool build_pos2rid)
{
	char str[BNS_MAX_NAME + 1];
	static_assert(BNS_MAX_NAME == 8192, "the %8192s widths below read at most BNS_MAX_NAME characters");
	FILE *fp;
	const char *fname;
	bntseq_t *bns;
	long long xx, cnt;
	int i;
	int scanres;
	bns = (bntseq_t*)calloc(1, sizeof(bntseq_t));
	xassert(bns != NULL, "out of memory: bns");
	{ // read .ann
		fname = ann_filename;
		fp = fp_ann != NULL ? fp_ann : xopen(fname, "r");
		// The header counts are read as long long and range-checked before
		// narrowing: %d into an int would wrap an oversized count to a small one.
		scanres = fscanf(fp, "%lld%lld%u", &xx, &cnt, &bns->seed);
		if (scanres != 3) goto badread;
		if (xx < 0) err_fatal("bns_restore_core", "corrupt index %s: reference length %lld is negative", fname, xx);
		if (cnt < 0 || cnt > INT_MAX) err_fatal("bns_restore_core", "corrupt index %s: sequence count %lld is out of range", fname, cnt);
		bns->n_seqs = (int32_t)cnt;
		bns->l_pac = xx;
		bns->anns = (bntann1_t*)calloc(bns->n_seqs, sizeof(bntann1_t));
        // A zero-sequence .ann is degenerate but not an allocation failure:
        // calloc(0, ...) is free to return NULL, so only a non-empty request
        // coming back NULL means we are out of memory.
        xassert(bns->n_seqs == 0 || bns->anns != NULL, "out of memory: bns->anns");
		for (i = 0; i < bns->n_seqs; ++i) {
			bntann1_t *p = bns->anns + i;
			char *q = str;
			int c;
			// read gi and sequence name
			scanres = fscanf(fp, "%u%8192s", &p->gi, str);
			if (scanres != 2) goto badread;
			p->name = strdup(str);
			// read fasta comments; a line longer than str keeps its first
			// sizeof(str) - 1 characters, and the rest is skipped with a warning
			int truncated = 0;
			while (q - str < sizeof(str) - 1 && (c = fgetc(fp)) != '\n' && c != EOF) *q++ = c;
			while (c != '\n' && c != EOF) {
				c = fgetc(fp);
				if (c != '\n' && c != EOF) truncated = 1;
			}
			if (c == EOF) {
				scanres = EOF;
				goto badread;
			}
			*q = 0;
			if (truncated)
				fprintf(stderr, "[W::%s] %s: the comment of '%s' is longer than %d characters and was truncated\n",
						"bns_restore_core", fname, p->name, (int)sizeof(str) - 2);
			if (q - str > 1 && strcmp(str, " (null)") != 0) p->anno = strdup(str + 1); // skip leading space
			else p->anno = strdup("");
			// read the rest
			scanres = fscanf(fp, "%lld%d%d", &xx, &p->len, &p->n_ambs);
			if (scanres != 3) goto badread;
			p->offset = xx;
		}
		if (fp_ann == NULL) err_fclose(fp);
		char why[BNS_MAX_NAME + 128];
		if (!bns_anns_ok(bns, why, sizeof(why)))
			err_fatal("bns_restore_core", "corrupt index %s: %s. Rebuild it from the FASTA with `bwa-mem3 index --force` "
			          "(add --meth for a methylation index), after renaming any repeated contig%s", fname, why,
			          bns_is_meth_seed(fname) ? "; a .meth index holds each contig of the FASTA twice, with an r "
			                                    "and an f before its name" : "");
	}
	{ // read .amb
		long long n_seqs;
		fname = amb_filename;
		fp = fp_amb != NULL ? fp_amb : xopen(fname, "r");
		scanres = fscanf(fp, "%lld%lld%lld", &xx, &n_seqs, &cnt);
		if (scanres != 3) goto badread;
		if (cnt < 0 || cnt > INT_MAX) err_fatal("bns_restore_core", "corrupt index %s: hole count %lld is out of range", fname, cnt);
		bns->n_holes = (int32_t)cnt;
		if (xx != bns->l_pac || n_seqs != bns->n_seqs)
			err_fatal("bns_restore_core", "corrupt index %s: header (%lld %lld) does not match the .ann header (%lld %d)",
					  fname, xx, n_seqs, (long long)bns->l_pac, bns->n_seqs);
        if(bns->n_holes){
            bns->ambs = (bntamb1_t*)calloc(bns->n_holes, sizeof(bntamb1_t));
            xassert(bns->ambs != NULL, "out of memory: bns->ambs");
        }
        else{
            bns->ambs = 0;
        }
		for (i = 0; i < bns->n_holes; ++i) {
			bntamb1_t *p = bns->ambs + i;
			scanres = fscanf(fp, "%lld%d%8192s", &xx, &p->len, str);
			if (scanres != 3) goto badread;
			p->offset = xx;
			p->amb = str[0];
		}
		if (fp_amb == NULL) err_fclose(fp);
		char why[192];
		if (!bns_ambs_ok(bns, why, sizeof(why)))
			err_fatal("bns_restore_core", "corrupt index %s: %s. Rebuild it from the FASTA with `bwa-mem3 index --force` "
			          "(add --meth for a methylation index)", fname, why);
	}
	if (pac_filename != NULL) bns->fp_pac = xopen(pac_filename, "rb");
	if (build_pos2rid) bns_build_pos2rid(bns);
	return bns;

 badread:
	{
		// Builds before whitespace was dropped at index time (and upstream's) wrote a hole for
		// each space or tab inside a sequence line, which the .amb reader cannot parse.
		const char *repair = fname == amb_filename
			? "; if its FASTA has spaces or tabs inside sequence lines, rebuild it with `bwa-mem3 index --force` (add `--meth` for a `--meth` index)"
			: "";
		if (EOF == scanres) {
			err_fatal("bns_restore_core", "Error reading %s : %s%s\n", fname,
					  ferror(fp) ? strerror(errno) : "Unexpected end of file", repair);
		}
		err_fatal("bns_restore_core", "Parse error reading %s%s\n", fname, repair);
	}
}

bntseq_t *bns_restore_core(const char *ann_filename, const char* amb_filename, const char* pac_filename)
{
    return bns_restore_core_impl(ann_filename, NULL, amb_filename, NULL, pac_filename, true);
}

int bns_read_ann_header(const char *path, int64_t *l_pac, int32_t *n_seqs, uint32_t *seed)
{
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "ERROR: cannot open %s: %s\n", path, strerror(errno));
        return 0;
    }
    long long len = -1, count = -1;
    unsigned int raw_seed = 0;
    const int scanned = fscanf(fp, "%lld%lld%u", &len, &count, &raw_seed);
    const int closed = fclose(fp);
    if (scanned != 3 || closed != 0 || len < 0 || count < 0 || count > INT_MAX) {
        fprintf(stderr, "ERROR: malformed .ann header in %s\n", path);
        return 0;
    }
    *l_pac = (int64_t)len;
    *n_seqs = (int32_t)count;
    *seed = raw_seed;
    return 1;
}

int bns_pac_fp_size_ok(const char *func, const char *pac_path, FILE *fp_pac, int64_t l_pac)
{
    struct stat st;
    if (fstat(fileno(fp_pac), &st) != 0) {
        fprintf(stderr, "[E::%s] fstat(%s) failed: %s\n", func, pac_path, strerror(errno));
        return 0;
    }
    const int64_t want = l_pac / 4 + 2;
    if (l_pac <= 0 || (int64_t)st.st_size != want) {
        fprintf(stderr, "[E::%s] %s is %lld bytes, but the .ann describes %lld reference bases "
                "(%lld .pac bytes required). Copy the complete index again or rebuild from "
                "the original FASTA with `bwa-mem3 index --force` (add --meth for a methylation index).\n",
                func, pac_path, (long long)st.st_size, (long long)l_pac, (long long)want);
        return 0;
    }
    unsigned char remainder = 0xff;
    ssize_t n;
    do { n = pread(fileno(fp_pac), &remainder, 1, (off_t)(st.st_size - 1)); }
    while (n < 0 && errno == EINTR);
    if (n == 1 && remainder == (l_pac & 3)) return 1;
    fprintf(stderr, "[E::%s] %s has an invalid length remainder byte for %lld reference bases. "
            "Copy the complete index again or rebuild from the original FASTA with "
            "`bwa-mem3 index --force` (add --meth for a methylation index).\n",
            func, pac_path, (long long)l_pac);
    return 0;
}

const char *bns_meth_seed_mismatch(const bntseq_t *seed, const bntseq_t *orig)
{
	if ((int64_t)seed->n_seqs != 2 * (int64_t)orig->n_seqs) return "contig count";
	if (orig->l_pac <= 0 || orig->l_pac > INT64_MAX / 2 || seed->l_pac != 2 * orig->l_pac) return "reference length";
	for (int32_t i = 0; i < orig->n_seqs; ++i) {
		const bntann1_t *o = &orig->anns[i];
		for (int k = 0; k < 2; ++k) {
			const bntann1_t *c = &seed->anns[2 * i + k];
			if (c->len != o->len) return "contig length";
			if (c->name[0] != "rf"[k]) return "contig name";
			/* .ann keeps at most 8192 name bytes. Empty original names
			 * round-trip as "(null)", while their seed names are just r/f;
			 * a prefixed long name loses one extra byte. Preserve these
			 * existing writer/reader forms rather than rejecting valid sets. */
			const char *name = c->name + 1;
			const bool empty = strcmp(o->name, "(null)") == 0 && *name == '\0';
			const bool truncated = strlen(c->name) == 8192 && strlen(o->name) >= 8191 &&
			                       strncmp(name, o->name, 8191) == 0;
			if (!empty && !truncated && strcmp(name, o->name) != 0) return "contig name";
		}
	}
	return NULL;
}

bns_fasta_header_t bns_fasta_header(const char *name, size_t name_len, const char *comment, size_t comment_len)
{
	if (name == NULL) name = "", name_len = 0;
	if (comment == NULL) comment = "", comment_len = 0; // kseq leaves it NULL until a header has one
	// The name ends at a NUL byte, as the strdup() that stored it always made it end.
	name_len = strnlen(name, name_len);
	bns_fasta_header_t h = { name, comment, name_len, comment_len };
	if (name_len > 0) return h;
	// `> chr1 desc`: an empty name would be written to .ann as nothing, which the reader's %s skips.
	// The comment ends at a NUL byte too, so that the name chosen from it is the one strndup() stores.
	comment_len = strnlen(comment, comment_len);
	size_t i = 0;
	while (i < comment_len && isspace((unsigned char)comment[i])) ++i;
	const size_t start = i;
	while (i < comment_len && !isspace((unsigned char)comment[i])) ++i;
	h.name = comment + start;
	h.name_len = i - start;
	// Drop the one blank that ends the word, as kseq drops the one that ends a name: `> chr1  desc`
	// and `>chr1  desc` both keep the annotation ` desc`.
	if (i < comment_len) ++i;
	h.anno = comment + i;
	h.anno_len = comment_len - i;
	return h;
}

void bns_pac_path(char *out, size_t outsz, const char *prefix)
{
	bns_build_path(out, outsz, prefix, ".pac");
}

void bns_alt_path(char *out, size_t outsz, const char *prefix)
{
	bns_build_path(out, outsz, prefix, ".alt");
}

/* Flag the contigs the .alt open on `fp` names (is_alt = 1); alt_filename only
 * names it in messages. */
static void bns_mark_alt(bntseq_t *bns, const char *alt_filename, FILE *fp)
{
	/* As long as the longest name .ann keeps, so every contig the index
	 * can carry, and the --alt-project lift table can name, is flagged. */
	char str[BNS_MAX_NAME + 1];
	khash_t(str) *h;
	int c, i, absent;
	khint_t k;
	h = kh_init(str);
	xassert(h != NULL, "out of memory: bns name hash");
	for (i = 0; i < bns->n_seqs; ++i) {
		k = kh_put(str, h, bns->anns[i].name, &absent);
		xassert(absent >= 0, "out of memory: bns name hash");
		kh_val(h, k) = i;
	}
	i = 0;
	int truncated = 0;
	/* Set once a non-header line's name has ended at a tab, i.e. the file
	 * holds SAM records rather than bare names. */
	int sam_records = 0;
	/* End of file ends a pending name too, so a .alt of bare names whose
	 * last line has no newline still flags that name. A read error is not
	 * an end of file: it leaves the loop with the partial name unused. */
	while ((c = fgetc(fp)) != EOF || (i > 0 && !ferror(fp))) {
		if (c == '\t' || c == '\n' || c == '\r' || c == EOF) {
			str[i] = 0;
			int lookup = !truncated && str[0] != '@';
			if (c == '\t' && str[0] != '@') sam_records = 1;
			if (c == EOF && sam_records && str[0] != '@') {
				/* In a file of SAM records a last line with no tab is a
				 * record cut off inside its QNAME; the prefix read so far
				 * could name another contig, so it flags nothing. */
				fprintf(stderr, "[W::%s] %s: the last line has no tab and no final newline, so it is "
				        "read as a truncated SAM record and flags no contig\n", "bns_restore", alt_filename);
				lookup = 0;
			}
			if (lookup) {
				k = kh_get(str, h, str);
				if (k != kh_end(h))
					bns->anns[kh_val(h, k)].is_alt = 1;
			}
			while (c != '\n' && c != EOF) c = fgetc(fp);
			i = 0;
			truncated = 0;
		} else if (i + 1 < (int)sizeof(str)) {
			str[i++] = c;
		} else {
			// Name exceeds sizeof(str)-1; drop remaining chars to avoid
			// overflowing the stack buffer, and skip the hash lookup so
			// a truncated prefix can't accidentally match a different
			// contig that shares those leading bytes.
			truncated = 1;
		}
	}
	/* A read error would leave the ALT names after it unflagged, so the
	 * load fails, as the --alt-project lift loader fails on the same file. */
	if (ferror(fp))
		err_fatal("bns_restore", "Error reading %s: %s", alt_filename, strerror(errno));
	kh_destroy(str, h);
}

static bntseq_t *bns_restore_impl(const char *prefix, bool build_pos2rid)
{
	char ann_filename[PATH_MAX], amb_filename[PATH_MAX], pac_filename[PATH_MAX], alt_filename[PATH_MAX];
	FILE *fp;
	bntseq_t *bns;
	bns_build_path(ann_filename, sizeof(ann_filename), prefix, ".ann");
	bns_build_path(amb_filename, sizeof(amb_filename), prefix, ".amb");
	bns_pac_path(pac_filename, sizeof(pac_filename), prefix);
	bns = bns_restore_core_impl(ann_filename, NULL, amb_filename, NULL, pac_filename, build_pos2rid);
	if (bns == 0) return 0;
	bns_alt_path(alt_filename, sizeof(alt_filename), prefix);
	if ((fp = fopen(alt_filename, "r")) != 0) { // read .alt file if present
		bns_mark_alt(bns, alt_filename, fp);
		fclose(fp);
	}
	return bns;
}

bntseq_t *bns_restore_metadata_fp(const char *ann_filename, FILE *fp_ann,
                                  const char *amb_filename, FILE *fp_amb,
                                  const char *alt_filename, FILE *fp_alt)
{
	bntseq_t *bns = bns_restore_core_impl(ann_filename, fp_ann, amb_filename, fp_amb, NULL, false);
	if (bns != NULL && fp_alt != NULL) bns_mark_alt(bns, alt_filename, fp_alt);
	return bns;
}

bntseq_t *bns_restore(const char *prefix)
{
    return bns_restore_impl(prefix, true);
}

bntseq_t *bns_restore_metadata(const char *prefix)
{
    return bns_restore_impl(prefix, false);
}

void bns_destroy(bntseq_t *bns)
{
	if (bns == 0) return;
	else {
		int i;
		if (bns->fp_pac) err_fclose(bns->fp_pac);
		free(bns->pos2rid_bucket); // SAM-A3: free(NULL) is a no-op when never built
		free(bns->ambs);
		for (i = 0; i < bns->n_seqs; ++i) {
			free(bns->anns[i].name);
			free(bns->anns[i].anno);
		}
		free(bns->anns);
		free(bns);
	}
}

/* _get_pac and _set_pac now published in bntseq.h so meth_orig_ref.cpp
 * (and any other in-tree caller that needs inline 2-bit decode) can use
 * them without re-defining. */

static int64_t bns_max_contig_len = BNS_MAX_CONTIG_LEN;

void bns_set_max_contig_len_for_test(int64_t len)
{
	bns_max_contig_len = len;
}

bool BnsContigCheck::ok(const bns_fasta_header_t &h, size_t len)
{
	const std::string name = h.name_len == 0 ? std::string("(null)")
	                                         : std::string(h.name, h.name_len < BNS_MAX_NAME ? h.name_len : BNS_MAX_NAME);
	if (len > (uint64_t)bns_max_contig_len) {
		fprintf(stderr, "ERROR: contig '%s' has %zu bases, but an index stores a contig's length as a "
		                "32-bit integer, so a contig can have at most %lld; split the contig before indexing\n",
		        name.c_str(), len, (long long)bns_max_contig_len);
		return false;
	}
	if (len == 0) {
		fprintf(stderr, "ERROR: contig '%s' has no bases, but the length in a SAM @SQ line must be at least 1; "
		                "remove the empty record before indexing\n", name.c_str());
		return false;
	}
	if (names.insert(name.substr(0, name_max)).second) return true;
	fprintf(stderr, "ERROR: contig name '%s' appears more than once, but a SAM header can hold a name only once; "
	                "rename or remove the repeated contig before indexing\n", name.c_str());
	// The FASTA itself need not repeat the name: say how two headers became one.
	if (name == "(null)")
		fprintf(stderr, "ERROR: an index stores a contig with no name as '(null)'\n");
	else if (name.size() >= name_max)
		fprintf(stderr, "ERROR: names are compared by their first %zu characters, the most an index keeps\n", name_max);
	return false;
}

static uint8_t *add1(const kseq_t *seq, const bns_fasta_header_t &h, bntseq_t *bns, uint8_t *pac, int64_t *m_pac, int *m_seqs, int *m_holes, bntamb1_t **q)
{
	bntann1_t *p;
	int i;
	int lasts = 256; // the byte before this one; 256 is no byte, so a leading NUL starts a hole too
	if (bns->n_seqs == *m_seqs) {
		*m_seqs <<= 1;
		/* Grow via a temp so a failed realloc neither leaks the old block nor
		 * leaves the live pointer NULL (deref'd below). */
		bntann1_t *tmp = (bntann1_t*)realloc(bns->anns, *m_seqs * sizeof(bntann1_t));
		xassert(tmp != NULL, "out of memory: bns->anns");
		bns->anns = tmp;
	}
	p = bns->anns + bns->n_seqs;
	p->name = strndup(h.name, h.name_len);
	p->anno = h.anno_len > 0? strndup(h.anno, h.anno_len) : strdup("(null)");
	xassert(p->name != NULL && p->anno != NULL, "out of memory: contig name");
	p->gi = 0; p->len = seq->seq.l;
	p->offset = (bns->n_seqs == 0)? 0 : (p-1)->offset + (p-1)->len;
	p->n_ambs = 0;
	for (i = 0; i < seq->seq.l; ++i) {
		int c = nst_nt4_table[(unsigned char)seq->seq.s[i]];
		if (c >= 4) { // N
			if (lasts == seq->seq.s[i]) { // contiguous N
				++(*q)->len;
			} else {
				if (bns->n_holes == *m_holes) {
					(*m_holes) <<= 1;
					/* temp + check: a failed realloc-onto-self would leak the old
					 * block and NULL bns->ambs, then *q below derefs it. */
					bntamb1_t *tmp = (bntamb1_t*)realloc(bns->ambs, (*m_holes) * sizeof(bntamb1_t));
					xassert(tmp != NULL, "out of memory: bns->ambs");
					bns->ambs = tmp;
				}
				*q = bns->ambs + bns->n_holes;
				(*q)->len = 1;
				(*q)->offset = p->offset + i;
				(*q)->amb = seq->seq.s[i];
				++p->n_ambs;
				++bns->n_holes;
			}
		}
		lasts = seq->seq.s[i];
		{ // fill buffer
			if (c >= 4) c = lrand48()&3;
			if (bns->l_pac == *m_pac) { // double the pac size
				*m_pac <<= 1;
				/* temp + check: without it a failed realloc leaks the old pac and
				 * the memset below derefs the NULL it left behind. */
				uint8_t *tmp = (uint8_t*) realloc(pac, *m_pac/4);
				if (tmp == NULL) { perror("Reallocation of pac failed"); exit(EXIT_FAILURE); }
				pac = tmp;
				memset(pac + bns->l_pac/4, 0, (*m_pac - bns->l_pac)/4);
			}
			_set_pac(pac, bns->l_pac, c);
			++bns->l_pac;
		}
	}
	++bns->n_seqs;
	return pac;
}

size_t bns_seq_strip_space(char *s, size_t l)
{
	size_t n = 0;
	for (size_t k = 0; k < l; ++k)
		if (!isspace((unsigned char)s[k])) s[n++] = s[k];
	s[n] = 0;
	return n;
}

int64_t bns_fasta2bntseq(gzFile fp_fa, const char *prefix)
{
	kseq_t *seq;
	char name[PATH_MAX];
	bntseq_t *bns;
	uint8_t *pac = 0;
	int32_t m_seqs, m_holes;
	int64_t ret = -1, m_pac;
	bntamb1_t *q;
	FILE *fp;

	// initialization
	seq = kseq_init(fp_fa);
	bns = (bntseq_t*)calloc(1, sizeof(bntseq_t));
    xassert(bns != NULL, "out of memory: bns");
	bns->seed = 11; // fixed seed for random generator
	srand48(bns->seed);
	m_seqs = m_holes = 8; m_pac = 0x10000;
	bns->anns = (bntann1_t*)calloc(m_seqs, sizeof(bntann1_t));
    xassert(bns->anns != NULL, "out of memory: bns->anns");
	bns->ambs = (bntamb1_t*)calloc(m_holes, sizeof(bntamb1_t));
    xassert(bns->ambs != NULL, "out of memory: bns->ambs");
	pac = (uint8_t*) calloc(m_pac/4, 1);
	if (pac == NULL) { perror("Allocation of pac failed"); exit(EXIT_FAILURE); }
	q = bns->ambs;
	// read sequences
	int64_t kr; // -1 is the end of the input; below that, a malformed record
	BnsContigCheck contigs;
	while ((kr = kseq_read(seq)) >= 0) {
		// Whitespace inside a sequence line is not a base: add1 would make it a hole that
		// the .amb cannot hold (its reader stops at whitespace), so no index could load.
		// Dropped before the checks, so a record of only whitespace has no bases.
		seq->seq.l = bns_seq_strip_space(seq->seq.s, seq->seq.l);
		if (seq->seq.l == 0 && bns_gz_failed(fp_fa)) break; // a cut-off record, not an empty one
		const bns_fasta_header_t h = bns_fasta_header(seq->name.s, seq->name.l, seq->comment.s, seq->comment.l);
		if (!contigs.ok(h, seq->seq.l)) exit(EXIT_FAILURE);
		pac = add1(seq, h, bns, pac, &m_pac, &m_seqs, &m_holes, &q);
	}
	{ // zlib can report a truncated gzip stream as EOF to kseq, so check both error channels
		int ze;
		gzerror(fp_fa, &ze);
		if (kr < -1 || (ze != Z_OK && ze != Z_STREAM_END)) {
			fprintf(stderr, "ERROR: cannot read the reference FASTA: a malformed record or a truncated "
			                "or corrupt gzip stream after %d contig%s\n", bns->n_seqs, bns->n_seqs == 1 ? "" : "s");
			exit(EXIT_FAILURE);
		}
	}
	ret = bns->l_pac;
	{ // finalize .pac file
		ubyte_t ct;
		// Opened only now, so a FASTA refused or unreadable above leaves no empty .pac at the prefix.
		bns_build_path(name, sizeof(name), prefix, ".pac");
		fp = xopen(name, "wb");
		err_fwrite(pac, 1, (bns->l_pac>>2) + ((bns->l_pac&3) == 0? 0 : 1), fp);
		// the following codes make the pac file size always (l_pac/4+1+1)
		if (bns->l_pac % 4 == 0) {
			ct = 0;
			err_fwrite(&ct, 1, 1, fp);
		}
		ct = bns->l_pac % 4;
		err_fwrite(&ct, 1, 1, fp);
		// close .pac file
		err_fflush(fp);
		err_fclose(fp);
	}
	bns_dump(bns, prefix);
	bns_destroy(bns);
	kseq_destroy(seq);
	free(pac);
	return ret;
}

/* SAM-A3: build the coarse position->rid bucket table. bucket[b] is the
 * largest rid whose anns[rid].offset <= (b << BNS_POS2RID_SHIFT), i.e. the
 * contig that covers the first position of bucket b. Because anns[].offset is
 * monotonically increasing, a single linear merge over contigs fills the whole
 * table in O(n_buckets + n_seqs).
 *
 * The table carries one extra trailing entry past the last in-range bucket so
 * that bns_pos2rid can always read bucket[b + 1]; that pair brackets the answer
 * and is what bounds the lookup (see bns_pos2rid).
 *
 * The same allocation then holds each contig's name length (bns_name_len), so
 * the emitters copy a name with its known length instead of measuring it per
 * record. It shares the table's lifetime: never staged into shm, rebuilt on
 * attach once anns[] names are in place. */
void bns_build_pos2rid(bntseq_t *bns)
{
	int64_t n_buckets, b;
	int rid;
	if (bns == NULL || bns->pos2rid_bucket != NULL) return; // NULL or already built
	if (bns->l_pac <= 0 || bns->n_seqs <= 0) return;        // leave NULL: fall back to binary search
	n_buckets = (bns->l_pac >> BNS_POS2RID_SHIFT) + 1;
	// Bucket entries, name lengths, then (8-byte aligned) the contig-offset copy.
	bns->pos2rid_bucket = (int32_t*)calloc((size_t)bns_rid_off_index(bns->l_pac, bns->n_seqs)
	                                       + 2 * ((size_t)bns->n_seqs + 1), sizeof(int32_t));
	if (bns->pos2rid_bucket == NULL) return;                // OOM: fall back to binary search
	rid = 0;
	for (b = 0; b <= n_buckets; ++b) { // <=: fill the trailing bracket entry too
		int64_t pos = b << BNS_POS2RID_SHIFT;
		while (rid + 1 < bns->n_seqs && bns->anns[rid + 1].offset <= pos) ++rid;
		bns->pos2rid_bucket[b] = rid;
	}
	{ // the name lengths, after the bucket table (bns_name_len)
		int32_t *name_len = bns->pos2rid_bucket + bns_name_len_index(bns->l_pac);
		for (rid = 0; rid < bns->n_seqs; ++rid) {
			const char *name = bns->anns[rid].name; // NULL only in table-only test fakes
			const size_t l = name != NULL ? strlen(name) : (size_t)INT32_MAX + 1;
			name_len[rid] = l <= (size_t)INT32_MAX ? (int32_t)l : -1; // -1: measure at the call
		}
	}
	{ // anns[].offset packed into one array (bns_rid_off), closed by a sentinel above every position
		int64_t *off = (int64_t *)(bns->pos2rid_bucket + bns_rid_off_index(bns->l_pac, bns->n_seqs));
		for (rid = 0; rid < bns->n_seqs; ++rid) off[rid] = bns->anns[rid].offset;
		off[bns->n_seqs] = INT64_MAX;
	}
}

/* Read the [lo, hi] rid bracket the pos2rid table records for bucket `b`:
 * bucket[b] is the last contig starting at or before this bucket's first
 * position, bucket[b+1] the last one starting at or before the NEXT bucket's
 * first position, so any pos_f inside bucket `b` resolves to some rid in
 * [lo, hi]. lo == hi means no contig start falls inside the bucket window, so
 * the whole window is rid == lo. This is the single reader of pos2rid_bucket[]
 * shared by bns_pos2rid (which then narrows a non-empty bracket) and the
 * bns_intv2rid fast path (which only needs the lo == hi shortcut), so the two
 * cannot drift apart in how they decode the table. Requires a built table and
 * 0 <= b <= n_buckets (the trailing bracket entry is filled, so b+1 is valid). */
static inline void bns_bucket_bracket(const bntseq_t *bns, int64_t b, int *lo, int *hi)
{
	*lo = bns->pos2rid_bucket[b];
	*hi = bns->pos2rid_bucket[b + 1];
}

int bns_pos2rid(const bntseq_t *bns, int64_t pos_f)
{
	if (pos_f >= bns->l_pac) return -1;
	if (bns->pos2rid_bucket != NULL) { // SAM-A3: O(1) bucket bracket + bounded search
		int lo, hi;
		// Negative pos_f clamps to bucket 0, matching the binary-search branch
		// below (which returns rid 0 for any pos_f < anns[0].offset).
		int64_t b = pos_f < 0? 0 : (pos_f >> BNS_POS2RID_SHIFT);
		// The answer is bracketed by [lo, hi] (see bns_bucket_bracket): hi - lo
		// is the number of contig starts inside this bucket window, and the
		// common case (no contig starts inside the window) has lo == hi and
		// returns without touching anns[] at all.
		bns_bucket_bracket(bns, b, &lo, &hi);
		// Narrow to the largest rid with anns[rid].offset <= pos_f. This is
		// the exact same predicate the binary search resolves, so the returned
		// rid is byte-identical (including on-offset boundaries and, since
		// offsets are strictly increasing, ties resolve to the largest index).
		// Searching rather than scanning keeps a reference packed with many
		// sub-bucket-width contigs (panels, transcriptomes) logarithmic in the
		// bucket's contig count instead of linear in it.
		// The offsets come from bns_rid_off (anns[].offset packed, so a search
		// touches a line or two rather than one 40-byte bntann1_t per probe),
		// and each step selects rather than branches on the comparison.
		const int64_t *off = bns_rid_off(bns);
		while (lo < hi) {
			int mid = lo + ((hi - lo + 1) >> 1); // round up: mid > lo, so this terminates
			const int le = off[mid] <= pos_f;
			lo = le ? mid : lo;
			hi = le ? hi : mid - 1;
		}
		return lo;
	}
	{ // fallback: exact original binary search (bns without a built table)
		int left, mid, right;
		left = 0; mid = 0; right = bns->n_seqs;
		while (left < right) { // binary search
			mid = (left + right) >> 1;
			if (pos_f >= bns->anns[mid].offset) {
				if (mid == bns->n_seqs - 1) break;
				if (pos_f < bns->anns[mid+1].offset) break; // bracketed
				left = mid + 1;
			} else right = mid;
		}
		return mid;
	}
}

int bns_intv2rid(const bntseq_t *bns, int64_t rb, int64_t re)
{
	int is_rev, rid_b, rid_e;
	if (rb < bns->l_pac && re > bns->l_pac) return -2;
	assert(rb <= re);
	int64_t dpos_b = bns_depos(bns, rb, &is_rev);
	if (rb >= re) // degenerate empty interval: single lookup (matches rid_e = rid_b)
		return bns_pos2rid(bns, dpos_b);
	int64_t dpos_e = bns_depos(bns, re - 1, &is_rev);
	/* Single-bucket fast path (byte-identical): the two ends resolve to the same
	 * rid iff they land in the same contig. When the pos2rid bucket table is
	 * built and both depos'd ends fall in the SAME bucket whose bracket is empty
	 * (no contig start inside the 16 kb window -- the overwhelmingly common case
	 * for a short seed), that bracket's rid covers BOTH ends, so we return it
	 * once without the second bns_pos2rid call or any anns[] access. bb == be
	 * means both ends share one bracket, so bns_bucket_bracket(bb) -- the same
	 * table read bns_pos2rid uses -- yields the answer for both. Every other case
	 * (different bucket, a contig boundary inside the window, out-of-range, or
	 * the unbuilt-table fallback) drops to the exact original two-call form, so
	 * the returned rid is unchanged. */
	if (bns->pos2rid_bucket != NULL
	    && dpos_b >= 0 && dpos_b < bns->l_pac
	    && dpos_e >= 0 && dpos_e < bns->l_pac) {
		int64_t bb = dpos_b >> BNS_POS2RID_SHIFT;
		int64_t be = dpos_e >> BNS_POS2RID_SHIFT;
		if (bb == be) {
			int lo, hi;
			bns_bucket_bracket(bns, bb, &lo, &hi);
			if (lo == hi) return lo; // empty bracket: both ends are rid == lo
		}
	}
	rid_b = bns_pos2rid(bns, dpos_b);
	/* With the table built, rid_e == rid_b exactly when dpos_e lies in rid_b
	 * (bns_pos_in_rid's test, on the packed offsets, whose sentinel stands in
	 * for "rid_b is the last contig"; written out here because a shared helper
	 * changed this function's code), so the end costs two offset reads
	 * instead of a second lookup. rid_b < 0 (dpos_b >= l_pac) or dpos_e < 0
	 * (an end past 2 * l_pac) take the two-lookup form. */
	if (bns->pos2rid_bucket != NULL && rid_b >= 0 && dpos_e >= 0) {
		const int64_t *off = bns_rid_off(bns);
		const int in = (dpos_e < bns->l_pac) & (rid_b == 0 || off[rid_b] <= dpos_e) & (dpos_e < off[rid_b + 1]);
		return in ? rid_b : -1;
	}
	rid_e = bns_pos2rid(bns, dpos_e);
	return rid_b == rid_e? rid_b : -1;
}

/* Iterate ambs intervals overlapping [pos_f, pos_f + len). Sorted by
 * offset. */
int bns_iter_ambi(const bntseq_t *bns, int64_t pos_f, int len,
                  bns_amb_visit_fn fn, void *ctx)
{
	int left, mid, right;
	int64_t window_end = pos_f + len;
	int rc = 0;
	if (bns == NULL || bns->n_holes == 0 || len <= 0 || fn == NULL) return 0;

	/* Lower-bound on offset+len: find the first amb whose end-position
	 * is greater than pos_f (i.e. whose interval can possibly overlap). */
	left = 0; right = bns->n_holes;
	while (left < right) {
		mid = (left + right) >> 1;
		if ((int64_t)(bns->ambs[mid].offset + bns->ambs[mid].len) <= pos_f) left = mid + 1;
		else right = mid;
	}

	/* Walk forward through overlapping ambs until we run off the end. */
	for (int i = left; i < bns->n_holes; ++i) {
		const bntamb1_t *a = &bns->ambs[i];
		if ((int64_t)a->offset >= window_end) break;
		int64_t st = (int64_t)a->offset > pos_f ? (int64_t)a->offset : pos_f;
		int64_t en = (int64_t)(a->offset + a->len) < window_end
		             ? (int64_t)(a->offset + a->len) : window_end;
		if (st >= en) continue;
		rc = fn(st, en, ctx);
		if (rc != 0) return rc;
	}
	return rc;
}

/* Byte->4-base lookup tables for the 2-bit packed `.pac`.
 *
 * A packed byte holds 4 bases, most-significant-first, matching `_get_pac`:
 * for a global position `p`, the base occupies bits `(~p & 3) << 1 .. +1`, so
 * the base at intra-byte position `j` (j == p & 3) is `(byte >> ((3-j)<<1)) & 3`.
 *
 *   fwd[byte][j] = base at intra-byte position j  (forward order, j = 0..3)
 *   rev[byte][j] = 3 - base at intra-byte position (3-j)  (reverse strand:
 *                  bases emitted high-position-first and base-complemented,
 *                  i.e. rev[byte][j] = 3 - ((byte >> (j<<1)) & 3))
 *
 * The tables are `const` and populated exactly once at first use; the
 * function-local static gives C++11 thread-safe initialization with no
 * per-call rebuild.
 */
namespace {
struct Pac2Nt4Lut {
	uint8_t fwd[256][4];
	uint8_t rev[256][4];
	Pac2Nt4Lut() {
		for (int b = 0; b < 256; ++b) {
			for (int j = 0; j < 4; ++j) {
				fwd[b][j] = (uint8_t)((b >> ((3 - j) << 1)) & 3);
				rev[b][j] = (uint8_t)(3 - ((b >> (j << 1)) & 3));
			}
		}
	}
};
const Pac2Nt4Lut &pac2nt4_lut() {
	static const Pac2Nt4Lut lut;
	return lut;
}
}  // namespace

/* bns_pac_load32, and bns_pac16_end in SIMD builds, build a big-endian word from a native load
 * and a byte swap, which puts the lower-addressed pac byte on top only on a little-endian host. */
static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__,
              "the pac word loads below assume a little-endian host");

#ifdef BNS_SIMD_UNPACK
/* Expand 16 packed bytes (64 2-bit bases) into four __m128i, then interleave to base order.
 * In-byte positions are bits [7:6],[5:4],[3:2],[1:0] (MSB-first, matching _get_pac); a
 * 16-bit shift + &3 isolates each position per byte (cross-byte bits are masked away).
 * The unpack ladder interleaves the four position vectors to base0,base1,base2,base3 per
 * byte, so o0..o3 hold bases [0..63] in ascending order. */
static inline void bns_expand4(__m128i v, __m128i *o0, __m128i *o1, __m128i *o2, __m128i *o3)
{
	const __m128i m3 = _mm_set1_epi8(3);
	__m128i b0 = _mm_and_si128(_mm_srli_epi16(v, 6), m3), b1 = _mm_and_si128(_mm_srli_epi16(v, 4), m3);
	__m128i b2 = _mm_and_si128(_mm_srli_epi16(v, 2), m3), b3 = _mm_and_si128(v, m3);
	__m128i lo01 = _mm_unpacklo_epi8(b0, b1), hi01 = _mm_unpackhi_epi8(b0, b1);
	__m128i lo23 = _mm_unpacklo_epi8(b2, b3), hi23 = _mm_unpackhi_epi8(b2, b3);
	*o0 = _mm_unpacklo_epi16(lo01, lo23); *o1 = _mm_unpackhi_epi16(lo01, lo23);
	*o2 = _mm_unpacklo_epi16(hi01, hi23); *o3 = _mm_unpackhi_epi16(hi01, hi23);
}

/* Reverse the order of 16 bases (pshufb) and complement them (^3). */
static inline __m128i bns_rc16(__m128i x)
{
	const __m128i rmask = _mm_set_epi8(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
	return _mm_xor_si128(_mm_shuffle_epi8(x, rmask), _mm_set1_epi8(3));
}

/* Forward bases [k, k+64) to d[0..64); k is a multiple of 4, so the block is the 16 pac bytes
 * from k>>2. Byte-identical to the LUT loops (verified vs them over 200k random windows). */
static inline void bns_block(const uint8_t *pac, int64_t k, uint8_t *d)
{
	__m128i v = _mm_loadu_si128((const __m128i *)(pac + (k >> 2))), o0, o1, o2, o3;
	bns_expand4(v, &o0, &o1, &o2, &o3);
	_mm_storeu_si128((__m128i *)d,        o0);
	_mm_storeu_si128((__m128i *)(d + 16), o1);
	_mm_storeu_si128((__m128i *)(d + 32), o2);
	_mm_storeu_si128((__m128i *)(d + 48), o3);
}

/* Forward bases k, k-1, ..., k-63, complemented, to d[0..64); k is the last base of its byte.
 * Forward-expands the 16-byte block [k-63, k], then reverse-complements each 16 bases;
 * byte-identical to the rev-LUT (verified over 200k windows). The load reads
 * pac[(k>>2)-15 .. k>>2], the same span the LUT loop reads; the callers keep k-64 >= beg_f,
 * and beg_f >= -1 after the end <= 2*l_pac clamp, so it never reads before pac[0]. */
static inline void bns_block_rc(const uint8_t *pac, int64_t k, uint8_t *d)
{
	__m128i v = _mm_loadu_si128((const __m128i *)(pac + ((k >> 2) - 15))), o0, o1, o2, o3;
	bns_expand4(v, &o0, &o1, &o2, &o3);   // o0..o3 = forward bases [k-63, k] ascending
	_mm_storeu_si128((__m128i *)d,        bns_rc16(o3));
	_mm_storeu_si128((__m128i *)(d + 16), bns_rc16(o2));
	_mm_storeu_si128((__m128i *)(d + 32), bns_rc16(o1));
	_mm_storeu_si128((__m128i *)(d + 48), bns_rc16(o0));
}

/* The first of the 8 pac bytes bns_pac16_end loads for the piece ending at base e. */
static constexpr int64_t bns_pac16_first_byte(int64_t e) { return ((e - 1) >> 2) - 7; }

/* The lowest piece end for which bns_pac16_end reads nothing before pac[0]. */
static constexpr int64_t BNS_PIECE_END_MIN = 29;
static_assert(bns_pac16_first_byte(BNS_PIECE_END_MIN) == 0 &&
              bns_pac16_first_byte(BNS_PIECE_END_MIN - 1) < 0,
              "BNS_PIECE_END_MIN must be the lowest piece end whose load starts at pac[0]");

/* The forward bases [e-16, e) at any phase, as 4 packed bytes in memory order in the low 32 bits.
 * Loads the 8 pac bytes from bns_pac16_first_byte(e), 3-4 bytes below the byte holding base
 * e-16, to the byte holding base e-1. Needs BNS_PIECE_END_MIN <= e <= l_pac. */
static inline __m128i bns_pac16_end(const uint8_t *pac, int64_t e)
{
	uint64_t w;
	memcpy(&w, pac + bns_pac16_first_byte(e), 8);
	w = __builtin_bswap64(w) >> ((~(e - 1) & 3) << 1);   // MSB-first, base e-1 in bits 1:0
	return _mm_cvtsi32_si128((int)__builtin_bswap32((uint32_t)w));
}

/* Forward bases [e-16, e) to d[0..16): o0 of bns_expand4 on bns_pac16_end's 4 bytes. */
static inline void bns_piece(const uint8_t *pac, int64_t e, uint8_t *d)
{
	__m128i o0, o1, o2, o3;
	bns_expand4(bns_pac16_end(pac, e), &o0, &o1, &o2, &o3);
	_mm_storeu_si128((__m128i *)d, o0);
}

/* Forward bases e-1, e-2, ..., e-16, complemented, to d[0..16). */
static inline void bns_piece_rc(const uint8_t *pac, int64_t e, uint8_t *d)
{
	__m128i o0, o1, o2, o3;
	bns_expand4(bns_pac16_end(pac, e), &o0, &o1, &o2, &o3);
	_mm_storeu_si128((__m128i *)d, bns_rc16(o0));
}

/* Thresholds for the window tails below. With fewer than BNS_TAIL_MIN_LEFT bases left, the LUT
 * loops are cheaper. A window shorter than BNS_TAIL_MIN_WINDOW cannot hold a whole piece. The
 * lowest piece ends at or above beg+16 forward and beg_f+17 reverse, so the start floors keep
 * every piece end at or above BNS_PIECE_END_MIN. */
static constexpr int64_t BNS_TAIL_MIN_LEFT = 8;
static constexpr int64_t BNS_TAIL_MIN_WINDOW = 16;
static constexpr int64_t BNS_TAIL_BEG_MIN = BNS_PIECE_END_MIN - 16;     // forward beg
static constexpr int64_t BNS_TAIL_BEG_F_MIN = BNS_PIECE_END_MIN - 17;   // reverse beg_f

/* Window tails. After the leading partial bases and the whole blocks, bns_tail and bns_tail_rc
 * write the rest of the window at any base phase instead of the LUT loops. They do so only when
 * at least BNS_TAIL_MIN_LEFT bases are left, the window holds at least BNS_TAIL_MIN_WINDOW bases,
 * and beg >= BNS_TAIL_BEG_MIN (forward) or beg_f >= BNS_TAIL_BEG_F_MIN (reverse).
 * Otherwise they write nothing and return false, and the LUT and scalar loops write the tail.
 *
 * If more than 32 bases are left and a whole block fits in the window at a byte boundary, they
 * write the block that ends closest to the window's end. If 1-3 bases follow that block, one
 * 16-base piece ending at the window's end writes them. Otherwise they write 16-base pieces from
 * the first unwritten base, and the last piece ends exactly at the window's end.
 *
 * The block and the pieces may rewrite bases already written, with the same values. Nothing is
 * written outside the window. A window's lowest piece reads up to 4 pac bytes below the
 * window's lowest byte (see bns_pac16_end). */

/* Forward bases [k, end) of the window [beg, end) to d[0 ..]; k >= beg is a multiple of 4 and
 * end <= l_pac. */
static inline bool bns_tail(const uint8_t *pac, int64_t beg, int64_t k, int64_t end, uint8_t *d)
{
	if (end - k < BNS_TAIL_MIN_LEFT || end - beg < BNS_TAIL_MIN_WINDOW || beg < BNS_TAIL_BEG_MIN)
		return false;
	const int64_t kb = (end - 64) & ~(int64_t)3;   // last block start that ends inside the window
	if (end - k > 32 && kb >= beg) {
		bns_block(pac, kb, d + (kb - k));
		if (kb + 64 < end) bns_piece(pac, end, d + (end - 16 - k));
		return true;
	}
	for (int64_t e = k + 16; ; e += 16) {
		if (e > end) e = end;
		bns_piece(pac, e, d + (e - 16 - k));
		if (e == end) break;
	}
	return true;
}

/* Forward bases k, k-1, ..., beg_f+1, complemented, to d[0 ..]: the reverse window's bases from
 * forward base k down to beg_f+1. k <= end_f is the last base of its byte. */
static inline bool bns_tail_rc(const uint8_t *pac, int64_t beg_f, int64_t k, int64_t end_f,
                               uint8_t *d)
{
	if (k - beg_f < BNS_TAIL_MIN_LEFT || end_f - beg_f < BNS_TAIL_MIN_WINDOW ||
	    beg_f < BNS_TAIL_BEG_F_MIN)
		return false;
	const int64_t lo = beg_f + 17;         // the lowest piece: bases beg_f+1 .. beg_f+16
	const int64_t kb = (beg_f + 64) | 3;   // lowest block top whose block stays above beg_f
	if (k - beg_f > 32 && kb <= end_f) {
		bns_block_rc(pac, kb, d + (k - kb));
		if (kb - 64 > beg_f) bns_piece_rc(pac, lo, d + (k + 1 - lo));
		return true;
	}
	for (int64_t e = k + 1; ; e -= 16) {
		if (e < lo) e = lo;
		bns_piece_rc(pac, e, d + (k + 1 - e));
		if (e == lo) break;
	}
	return true;
}
#endif

/* 32 forward-strand bases of the 2-bit pac starting at base p, the first base in
 * the top two bits. Reads pac bytes [p>>2, (p>>2) + 8]. The byte swap puts pac
 * byte p>>2 on top only on a little-endian host (see the static_assert above). */
static inline uint64_t bns_pac_load32(const uint8_t *pac, int64_t p)
{
	const uint8_t *q = pac + (p >> 2);
	uint64_t x;
	memcpy(&x, q, 8);
	x = __builtin_bswap64(x);
	const int sh = (int)(p & 3) << 1;
	if (sh) x = x << sh | (uint64_t) q[8] >> (8 - sh);
	return x;
}

int bns_pac_fwd_equal(int64_t l_pac, const uint8_t *pac, int64_t a, int64_t b, int64_t len)
{
	if (a == b || len <= 0) return 1;
	const int64_t hi = a > b ? a : b;
	if (hi + len + 64 < l_pac) { // every bns_pac_load32 stays inside the pac
		for (; len >= 32; a += 32, b += 32, len -= 32)
			if (bns_pac_load32(pac, a) != bns_pac_load32(pac, b)) return 0;
		return len == 0 || ((bns_pac_load32(pac, a) ^ bns_pac_load32(pac, b)) >> (64 - 2 * len)) == 0;
	}
	for (int64_t k = 0; k < len; ++k) // near the end of the pac: one base at a time
		if (_get_pac(pac, a + k) != _get_pac(pac, b + k)) return 0;
	return 1;
}

void bns_get_seq_into(int64_t l_pac, const uint8_t *pac,
                      int64_t beg, int64_t end,
                      uint8_t *dst, int64_t *len_out)
{
	if (end < beg) end ^= beg, beg ^= end, end ^= beg; // if end is smaller, swap
	if (end > l_pac<<1) end = l_pac<<1;
	if (beg < 0) beg = 0;
	if (beg >= l_pac || end <= l_pac) {
		int64_t k, l = 0;
		*len_out = end - beg;
		if (beg >= l_pac) { // reverse strand
			int64_t beg_f = (l_pac<<1) - 1 - end;
			int64_t end_f = (l_pac<<1) - 1 - beg;
			const uint8_t (*rev)[4] = pac2nt4_lut().rev;
			k = end_f;
			// leading partial bases until k is the last base of its byte
			for (; k > beg_f && (k & 3) != 3; --k) dst[l++] = 3 - _get_pac(pac, k);
#ifdef BNS_SIMD_UNPACK
			for (; k - 64 >= beg_f; k -= 64, l += 64) bns_block_rc(pac, k, dst + l);
			if (bns_tail_rc(pac, beg_f, k, end_f, dst + l)) return;
#endif
			// whole packed bytes: expand 4 rev-complemented bases per indexed load
			for (; k - 4 >= beg_f; k -= 4) {
				const uint8_t *q = rev[pac[k >> 2]];
				dst[l++] = q[0]; dst[l++] = q[1]; dst[l++] = q[2]; dst[l++] = q[3];
			}
			// trailing partial bases
			for (; k > beg_f; --k) dst[l++] = 3 - _get_pac(pac, k);
		} else { // forward strand
			const uint8_t (*fwd)[4] = pac2nt4_lut().fwd;
			k = beg;
			// leading partial bases until k is byte-aligned
			for (; k < end && (k & 3) != 0; ++k) dst[l++] = _get_pac(pac, k);
#ifdef BNS_SIMD_UNPACK
			for (; k + 64 <= end; k += 64, l += 64) bns_block(pac, k, dst + l);
			if (bns_tail(pac, beg, k, end, dst + l)) return;
#endif
			// whole packed bytes: expand 4 bases per indexed load
			for (; k + 4 <= end; k += 4) {
				const uint8_t *q = fwd[pac[k >> 2]];
				dst[l++] = q[0]; dst[l++] = q[1]; dst[l++] = q[2]; dst[l++] = q[3];
			}
			// trailing partial bases
			for (; k < end; ++k) dst[l++] = _get_pac(pac, k);
		}
	} else {
		*len_out = 0; // if bridging the forward-reverse boundary, return nothing
	}
}

/* The window arithmetic shared by bns_fetch_seq_into, bns_fetch_seq_v2 and
 * bns_fetch_bounds (and the _rid variants of the last two): order [*beg, *end), find the
 * contig holding `mid`, and clamp the window to it on mid's strand. *far_beg /
 * *far_end get that contig's bounds in the same doubled coordinates as the
 * window (for the callers' diagnostics).
 *
 * rid_hint is the contig the caller expects (-1 for none). The extension's
 * chain window and the mate-rescue windows always know it, and testing it
 * reads only anns[rid_hint] (which the clamp reads anyway) and its neighbour,
 * where bns_pos2rid loads a pos2rid_bucket[] entry from a ~0.75 MB table on
 * hg38 -- often a cache miss. bns_pos_in_rid is exactly bns_pos2rid's
 * predicate for mid in [0, 2 * l_pac) (every caller's), so *rid is the same
 * value either way. */
static void bns_clamp_window(const bntseq_t *bns, int64_t *beg, int64_t mid, int64_t *end,
                             int rid_hint, int *rid,
                             int64_t *far_beg_out, int64_t *far_end_out)
{
	int64_t far_beg, far_end, pos_f;
	int is_rev;

	if (*end < *beg) *end ^= *beg, *beg ^= *end, *end ^= *beg; // if end is smaller, swap
	assert(*beg <= mid && mid < *end);

	pos_f = bns_depos(bns, mid, &is_rev);
	if (rid_hint >= 0 && rid_hint < bns->n_seqs && bns_pos_in_rid(bns, pos_f, rid_hint))
		*rid = rid_hint;
	else
		*rid = bns_pos2rid(bns, pos_f);
	far_beg = bns->anns[*rid].offset;
	far_end = far_beg + bns->anns[*rid].len;
	if (is_rev) { // flip to the reverse strand
		int64_t tmp = far_beg;
		far_beg = (bns->l_pac<<1) - far_end;
		far_end = (bns->l_pac<<1) - tmp;
	}
	*beg = *beg > far_beg? *beg : far_beg;
	*end = *end < far_end? *end : far_end;
	*far_beg_out = far_beg;
	*far_end_out = far_end;
}

void bns_fetch_seq_into(const bntseq_t *bns, const uint8_t *pac,
                        int64_t *beg, int64_t mid, int64_t *end, int *rid,
                        uint8_t *dst, int64_t *len_out)
{
	int64_t far_beg, far_end;

	bns_clamp_window(bns, beg, mid, end, -1, rid, &far_beg, &far_end);

	bns_get_seq_into(bns->l_pac, pac, *beg, *end, dst, len_out);

	if (*end - *beg != *len_out) {
		fprintf(stderr, "[E::%s] begin=%ld, mid=%ld, end=%ld, len=%ld, rid=%d, far_beg=%ld, far_end=%ld\n",
				__func__, (long)*beg, (long)mid, (long)*end, (long)(*len_out), *rid, (long)far_beg, (long)far_end);
	}
	assert(*end - *beg == *len_out); // assertion failure should never happen
}

// pac-fetch scratch buffer (used by bns_get_seq_v2's ref_string==NULL path).
// Thread-local so each worker reconstructs windows into its own buffer; the
// destructor frees it at thread exit (via __cxa_thread_atexit), so a worker
// thread's buffer is not leaked when the thread terminates — without it,
// LeakSanitizer flags one live allocation per worker thread.
namespace {
struct PacFetchScratch {
    uint8_t *buf = nullptr;
    int64_t  cap = 0;
    int64_t  prev_len = 0;  // length of the window currently held in buf (debug poison only)
    ~PacFetchScratch() { free(buf); }
};
}  // namespace

// Zero-copy v2 variants. Identical semantics to bns_get_seq / bns_fetch_seq
// except they return a pointer into the caller-supplied `ref_string` (the
// .0123 reference materialized at startup) rather than a malloc'd copy. The
// `seqb` parameter is retained for signature parity with an earlier draft and
// is currently unused.
uint8_t *bns_get_seq_v2(int64_t l_pac, const uint8_t *pac, int64_t beg, int64_t end,
                        int64_t *len, uint8_t *ref_string, uint8_t *seqb)
{
	uint8_t *seq = 0;
	if (ref_string == NULL) {
		/* pac-fetch: the unpacked `.0123` was not loaded. Reconstruct the window
		 * by unpacking the ORIGINAL `.pac` on demand (bns_get_seq_into: forward
		 * 2-bit unpack; reverse-strand window = reverse + complement) — byte-
		 * identical to the `.0123` it replaces.
		 *
		 * CONTRACT (single live window): the returned pointer aliases a per-thread
		 * scratch that this thread's NEXT call overwrites. Every caller must
		 * consume (or copy) the window before fetching again on the same thread —
		 * exactly the zero-copy `.0123` contract. All current consumers honor it
		 * (extension consumes rseq within the chain iteration; both mate-rescue
		 * sites copy the window into seqBufRef immediately). This is a convention,
		 * NOT enforceable as an in-function assert (the function cannot observe a
		 * caller's later deref). The BWA_MEM3_DEBUG_POISON poison-fill below is a
		 * best-effort detector: it 0xFF's the prior window so a stale read trips the byte-
		 * identity / BAM-cmp golden gate rather than silently mis-scoring.
		 * seqb (the caller's scratch) is intentionally left untouched. */
		static thread_local PacFetchScratch t_pf;
		int64_t b = beg, e = end;
		if (e < b) { int64_t t = b; b = e; e = t; }
		if (e > l_pac<<1) e = l_pac<<1;
		if (b < 0) b = 0;
		int64_t need = e - b;
		if (need <= 0) { *len = 0; return 0; }
		/* A window bridging the forward/reverse boundary yields nothing (the
		 * legacy `.0123` path returns empty without allocating; bns_get_seq_into
		 * likewise sets len=0 and writes no bytes). Short-circuit BEFORE the
		 * realloc so a bad bridge query can't grow t_pf.buf toward the doubled
		 * reference (~6.4 GB on hg38) just to return an empty window. */
		if (b < l_pac && e > l_pac) { *len = 0; return 0; }
		if (need > t_pf.cap) {
			/* Grow via a temp so a failed realloc neither leaks the old buffer nor
			 * leaves the buffer NULL with cap > 0 (which would deref NULL below).
			 * err_fatal_quick, not exit(): the fetch runs on mem's workers. */
			uint8_t *nb = (uint8_t*)realloc(t_pf.buf, (size_t)need);
			if (nb == NULL) err_fatal_quick(NULL, "Reallocation of pac-fetch buffer failed: %s\n", strerror(errno));
			t_pf.buf = nb; t_pf.cap = need;
		}
		(void)seqb;
		/* Poisoning the prior window is a DEBUG aid, not production behaviour. It was
		 * gated on `#ifndef NDEBUG`, but this build never defines NDEBUG, so it ran in
		 * every shipped binary -- and it memset the whole high-water `cap`, not the
		 * `need` bytes actually about to be written. On a 5M-pair PE run that is tens of
		 * millions of ~1 KB memsets (tens of GB of stores) whose result is immediately
		 * overwritten by bns_get_seq_into below.
		 *
		 * Now opt-in via BWA_MEM3_DEBUG_POISON so it cannot silently return. Poison the
		 * FULL prior window (`t_pf.prev_len`, recorded after the last fetch), not the
		 * current `need`: the point is to catch a caller that stale-reads the previous
		 * window, which may be LONGER than this fetch -- scoping to `need` would leave
		 * the prior window's tail (bytes need..prev_len) un-poisoned and stale reads
		 * there undetected. prev_len is always <= cap by construction, so this stays in
		 * bounds. Byte-identical: production never defines the macro, so nothing runs. */
#ifdef BWA_MEM3_DEBUG_POISON
		if (t_pf.buf && t_pf.prev_len > 0) memset(t_pf.buf, 0xFF, (size_t)t_pf.prev_len); /* poison prior window */
#endif
		/* Fetch with the already-clamped [b, e) so the bytes written stay in
		 * lock-step with `need` (the buffer size). bns_get_seq_into re-derives
		 * the same clamp, so this is byte-identical to passing [beg, end). */
		bns_get_seq_into(l_pac, pac, b, e, t_pf.buf, len);
#ifdef BWA_MEM3_DEBUG_POISON
		t_pf.prev_len = *len;  /* record this window's length so the NEXT call poisons all of it */
#endif
		return (*len > 0) ? t_pf.buf : 0;
	}
	if (end < beg) end ^= beg, beg ^= end, end ^= beg; // if end is smaller, swap
	if (end > l_pac<<1) end = l_pac<<1;
	if (beg < 0) beg = 0;
	if (beg >= l_pac || end <= l_pac) {
		*len = end - beg;
		seq = ref_string + beg; // forward and reverse halves both live in ref_string
	} else *len = 0; // if bridging the forward-reverse boundary, return nothing
	return seq;
}

void bns_fetch_bounds_rid(const bntseq_t *bns, int64_t *beg, int64_t mid, int64_t *end,
                          int rid_hint, int *rid)
{
	int64_t far_beg, far_end;
	bns_clamp_window(bns, beg, mid, end, rid_hint, rid, &far_beg, &far_end);
}

void bns_fetch_bounds(const bntseq_t *bns, int64_t *beg, int64_t mid, int64_t *end, int *rid)
{
	bns_fetch_bounds_rid(bns, beg, mid, end, -1, rid);
}

uint8_t *bns_fetch_seq_v2(const bntseq_t *bns, const uint8_t *pac,
                          int64_t *beg, int64_t mid, int64_t *end, int *rid,
                          uint8_t *ref_string, uint8_t *seqb)
{
	return bns_fetch_seq_v2_rid(bns, pac, beg, mid, end, -1, rid, ref_string, seqb);
}

uint8_t *bns_fetch_seq_v2_rid(const bntseq_t *bns, const uint8_t *pac,
                              int64_t *beg, int64_t mid, int64_t *end, int rid_hint, int *rid,
                              uint8_t *ref_string, uint8_t *seqb)
{
	int64_t len, far_beg, far_end;
	uint8_t *seq;

	bns_clamp_window(bns, beg, mid, end, rid_hint, rid, &far_beg, &far_end);

	seq = bns_get_seq_v2(bns->l_pac, pac, *beg, *end, &len, ref_string, seqb);

	if (seq == 0 || *end - *beg != len) {
		fprintf(stderr, "[E::%s] begin=%ld, mid=%ld, end=%ld, len=%ld, seq=%p, rid=%d, far_beg=%ld, far_end=%ld\n",
				__func__, (long)*beg, (long)mid, (long)*end, (long)len, seq, *rid, (long)far_beg, (long)far_end);
	}
	assert(seq && *end - *beg == len); // assertion failure should never happen

	return seq;
}
