/* SPDX-License-Identifier: MIT */
#ifndef BWAMEM3_BAM_WRITER_H
#define BWAMEM3_BAM_WRITER_H

#include <stdint.h>
#include "bwa.h"
#include "bwamem.h"
#include "bntseq.h"

/* htslib/sam.h and bwa-mem3's kstring.h share the KSTRING_H guard, so htslib
 * headers are only included inside src/bam_writer.cpp. Callers get a
 * forward-declared bam1_t and opaque writer handle. */
struct bam1_t;
struct sam_hdr_t;
namespace bwamem3 { struct BamRecScratch; }

#ifdef __cplusplus
extern "C" {
#endif

typedef struct bam_writer_s bam_writer_t;

/* Build original RID -> output TID map by name/length. Omitted ALT contigs
 * map to -1 in primary-only mode. Returns 0, or -1 on failure. *map_out is
 * NULL for identity; otherwise caller owns the allocated map. */
int bam_writer_build_tid_map(const struct sam_hdr_t *hdr, const bntseq_t *bns,
                             int32_t **map_out);

/* Apply a nonidentity map ONCE, just before serialization, after original-
 * reference tags. NULL map is an identity fast path. Returns -1 for invalid
 * or omitted record/mate RIDs without modifying either, else 0.
 * n_index_contigs is the map length (original BNS contig count). */
int bam_writer_apply_tid_map(struct bam1_t *record, const int32_t *map,
                             int n_index_contigs);

/* Open a BAM writer at `path` ("-" for stdout). compression_level 0 = no
 * deflate (fast, same size as SAM), 1..9 = BGZF deflate levels. The header is
 * the SAM-text writer's, from bwa_build_sam_hdr over `idx_hdr_lines` (records
 * loaded from <prefix>.hdr or <baseprefix>.dict, or NULL), `hdr_line` (the
 * user's -R / -H text) and `bwa_pg`, with the same precedence; all three may be
 * NULL. `compat` selects the output-compatibility target whose @HD policy the
 * header follows (NULL = COMPAT_TARGET_OFF). The @SQ block is taken as given,
 * so records are mapped onto its contigs by name when written; an index contig
 * with no @SQ record, or with an @SQ LN other than its length, fails the open
 * with a message on stderr. Returns NULL on failure. */
bam_writer_t *bam_writer_open(const char *path, const bntseq_t *bns,
                              const char *idx_hdr_lines,
                              const char *hdr_line, const char *bwa_pg,
                              int compression_level,
                              const compat_target_t *compat,
                              int n_bgzf_threads);

/* Write one record. Returns 0 on success, -1 on error. */
int bam_writer_write(bam_writer_t *w, struct bam1_t *b);

/* Close the writer (flushes BGZF EOF marker). Returns 0 on success. */
int bam_writer_close(bam_writer_t *w);

/* bam1_t allocation wrappers — keep htslib out of callers that can't include
 * <htslib/sam.h> because of the kstring.h guard collision. */
struct bam1_t *bam_writer_alloc(void);
void           bam_writer_free(struct bam1_t *b);

/* Append `b` to `s->bams`, growing the array as needed. On OOM, frees `b`. */
void bam_writer_bseq_push(bseq1_t *s, struct bam1_t *b);

/* Convert a mem_aln_t to a bam1_t. Analogous to mem_aln2sam but emits a
 * bam1_t directly with no SAM-text intermediate. Caller owns `b`. */
int mem_aln_to_bam(struct bam1_t *b,
                   const mem_opt_t *opt, const bntseq_t *bns,
                   const bseq1_t *s, int n_alns,
                   const mem_aln_t *list, int which,
                   const mem_aln_t *m);

/* Allocate a bam1_t, fill via mem_aln_to_bam, and append to s->bams. */
int bam_writer_push_aln(bseq1_t *s,
                        const mem_opt_t *opt, const bntseq_t *bns,
                        int n_alns, const mem_aln_t *list, int which,
                        const mem_aln_t *m);

/* The values that differ between --bam and --meth in the tags that
 * bam_writer_append_aln_tags writes. */
typedef struct {
    int mate_mapq;       /* MQ:i; not read without a mate */
    const int *sa_mapq;  /* the MAPQ of each list[] hit in SA:Z; NULL: the hit's own */
    int32_t yq;          /* YQ:i, or -1 for none */
} bam_aln_tag_values_t;

/* Append the alignment's tags, NM to HN, for both mem_aln_to_bam (--bam) and
 * meth_mem_aln_to_bam (--meth). `b` holds the record up to its qualities, `p` is
 * list[which] as the record has it, `mp` the mate (or NULL). Returns -1 on
 * failure (htslib sets errno), which leaves the record incomplete. */
int bam_writer_append_aln_tags(struct bam1_t *b, const mem_opt_t *opt,
                               const bntseq_t *bns, int n_alns,
                               const mem_aln_t *list, int which,
                               const mem_aln_t *p, const mem_aln_t *mp,
                               struct bwamem3::BamRecScratch *scratch,
                               const bam_aln_tag_values_t *v);

/* Append two groups of aux tags that mem_aln2sam emits unconditionally from
 * the SAM-text path (so BAM and SAM carry the same auxiliary information):
 *   1. Tags parsed from `s->comment` (FASTQ-carried SAM tokens under -C; in
 *      --meth mode YS:Z/YC:Z are filtered out). A token that is not
 *      TAG:TYPE:VALUE, is B-typed, has no parsable value or has an i value
 *      outside -2^31..2^32-1 is skipped, which is not a failure.
 *   2. XR:Z from `bns->anns[rid].anno` when MEM_F_REF_HDR is set (-V).
 *
 * Factored out so both the generic bam_writer path and the meth_bam path
 * produce identical output for --bam vs --meth. `rid` is the bwa-mem3
 * internal contig index (bns-relative), not a post-remap output tid. */
/* Returns 0 on success, -1 if a tag could not be appended (htslib sets errno
 * to ENOMEM or EINVAL). On -1 the record is incomplete and must not be
 * emitted -- a partially-tagged record is the silent corruption this return
 * exists to prevent. */
int bam_writer_append_generic_aux(struct bam1_t *b,
                                  const bseq1_t *s,
                                  const mem_opt_t *opt,
                                  const bntseq_t *bns,
                                  int rid);

#ifdef __cplusplus
}
#endif

#endif
