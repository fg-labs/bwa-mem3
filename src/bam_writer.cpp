/* SPDX-License-Identifier: MIT */

/* htslib headers before any bwa-mem3 header that pulls in kstring.h
 * (they share the KSTRING_H include guard). */
#include "htslib/sam.h"
#include "htslib/kstring.h"
#include "htslib/hts_log.h"
#include "htslib/bgzf.h"
#include "htslib/hfile.h"

#include "bam_rec_scratch.h"
#include "bam_seq_pack.h"
#include "bam_writer.h"
#include "cigar_util.h"
#include "hts_output.h"
#include "hts_periodic_sync.h"
#include "utils.h"

#include <cassert>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>

struct bam_writer_s {
    htsFile   *fp;
    sam_hdr_t *hdr;
    /* Index contig -> header contig (tid), or NULL when they coincide. The
     * records carry the index's contig numbers; the header's @SQ block may list
     * the contigs in another order (it is taken verbatim from -H or the index
     * sidecar), so they are mapped by name when written. */
    int32_t   *tid_map;
    int        n_index_contigs;
    hts_periodic_sync_t sync; /* see hts_periodic_sync.h; off below BAM_SYNC_MIN_LEVEL */
};

/* Map every index contig to the header's @SQ record of the same name. Returns
 * 0 and sets *map_out (NULL when the header lists the index's contigs first and
 * in index order, so no record needs remapping), or -1 when an index contig has
 * no @SQ record, or one whose LN is not the contig's length: a BAM record can
 * only name a contig the header lists, labelling it with the wrong one is not
 * an option, and an LN that differs means the header describes another
 * reference (records could extend past the length it declares). */
int bam_writer_build_tid_map(const sam_hdr_t *hdr, const bntseq_t *bns, int32_t **map_out)
{
    *map_out = NULL;
    int32_t *map = (int32_t *)malloc(sizeof(int32_t) * (size_t)(bns->n_seqs > 0 ? bns->n_seqs : 1));
    if (map == NULL) return -1;
    int identity = 1;
    for (int i = 0; i < bns->n_seqs; ++i) {
        /* --alt-project primary: the header has no ALT @SQ, so an ALT contig maps
         * to none (-1) and bam_writer_write refuses any record that still names
         * one. The map is then always kept, so that check runs on every record. */
        if (bwa_hdr_primary_only && bns->anns[i].is_alt) {
            map[i] = -1;
            identity = 0;
            continue;
        }
        const int tid = sam_hdr_name2tid((sam_hdr_t *)hdr, bns->anns[i].name);
        if (tid < 0) {
            if (tid == -1)
                fprintf(stderr,
                        "ERROR: contig '%s' of the index has no @SQ record in the output "
                        "header; with --bam, the @SQ block (from -H or the index's .hdr / "
                        ".dict sidecar) must name every contig of the index\n",
                        bns->anns[i].name);
            else
                fprintf(stderr, "ERROR: failed to index the output header's @SQ records "
                        "while looking up contig '%s'\n", bns->anns[i].name);
            free(map);
            return -1;
        }
        const hts_pos_t sq_len = sam_hdr_tid2len((sam_hdr_t *)hdr, tid);
        if (sq_len != (hts_pos_t)bns->anns[i].len) {
            fprintf(stderr,
                    "ERROR: contig '%s' is %lld bp in the index but its @SQ record in the "
                    "output header has LN:%lld; with --bam, the @SQ block (from -H or the "
                    "index's .hdr / .dict sidecar) must describe the index's reference\n",
                    bns->anns[i].name, (long long)bns->anns[i].len, (long long)sq_len);
            free(map);
            return -1;
        }
        map[i] = tid;
        if (tid != i) identity = 0;
    }
    if (identity) free(map);
    else *map_out = map;
    return 0;
}

int bam_writer_apply_tid_map(bam1_t *record, const int32_t *map, int n_index_contigs)
{
    if (map == NULL) return 0;
    if (record == NULL) return -1;
    const int32_t tid = record->core.tid, mtid = record->core.mtid;
    if (tid < -1 || mtid < -1 || tid >= n_index_contigs || mtid >= n_index_contigs) {
        fprintf(stderr, "ERROR: record '%s' has an invalid original reference ID\n",
                bam_get_qname(record));
        return -1;
    }
    if ((tid >= 0 && map[tid] < 0) || (mtid >= 0 && map[mtid] < 0)) {
        fprintf(stderr, "ERROR: --alt-project primary: record '%s' names an ALT contig "
                "absent from the output header\n", bam_get_qname(record));
        return -1;
    }
    if (tid >= 0) record->core.tid = map[tid];
    if (mtid >= 0) record->core.mtid = map[mtid];
    return 0;
}

extern "C" {
struct bam1_t *bam_writer_alloc(void)             { return bam_init1(); }
void           bam_writer_free(struct bam1_t *b)  { if (b) bam_destroy1(b); }
}

bam_writer_t *bam_writer_open(const char *path, const bntseq_t *bns,
                              const char *idx_hdr_lines,
                              const char *hdr_line, const char *bwa_pg,
                              int compression_level,
                              const compat_target_t *compat,
                              int n_bgzf_threads)
{
    /* A failure that is not an I/O error sets errno itself (EINVAL: a header that
     * cannot be built or does not match the index), so the caller's message never
     * shows an errno a successful call left behind. */
    if (path == NULL || bns == NULL) { errno = EINVAL; return NULL; }
    if (compat == NULL) compat = &COMPAT_TARGET_OFF;

    // The header is the SAM-text writer's, built by the same function, so the
    // two containers carry the same header: --bam is a container choice, not a
    // content change.
    sam_hdr_t *hdr = NULL;
    int32_t *tid_map = NULL;
    {
        kstring_t text = {0, 0, NULL};
        if (bwa_build_sam_hdr(&text, bns, idx_hdr_lines, hdr_line, bwa_pg, compat) < 0) {
            free(text.s);
            errno = EINVAL;
            return NULL;
        }
        hdr = sam_hdr_parse(text.l, text.s);
        free(text.s);
        if (hdr == NULL) { errno = EINVAL; return NULL; }
    }
    if (bam_writer_build_tid_map(hdr, bns, &tid_map) < 0) { errno = EINVAL; goto fail; }

    {
        if (compression_level < 0) compression_level = 0;
        if (compression_level > 9) compression_level = 9;
        char mode[8];
        snprintf(mode, sizeof(mode), "wb%d", compression_level);
        /* Below BAM_SYNC_MIN_LEVEL, written without a forced sync, like SAM
         * output (hts_output.h). From it up, synced as before: htslib's syncs,
         * and the single-threaded writer's periodic sync (hts_periodic_sync.h). */
        const int synced = compression_level >= BAM_SYNC_MIN_LEVEL;
        htsFile *fp = hts_open_output(path, mode, synced);
        if (fp == NULL) goto fail;
        /* Attach a BGZF compression thread pool. htslib's ordered tpool
         * emits blocks in dispatch order, so the compressed byte stream is
         * identical to the serial path (the same guarantee `samtools -@`
         * relies on) -- only the per-block deflate moves off the writer
         * thread. Non-fatal if it fails; the writer stays serial, but warn so
         * the user knows --bam-threads was not applied. */
        if (n_bgzf_threads > 0 && hts_set_threads(fp, n_bgzf_threads) < 0)
            fprintf(stderr,
                    "WARNING: --bam-threads %d could not be applied (htslib "
                    "thread-pool setup failed); compressing BGZF on the single "
                    "writer thread.\n",
                    n_bgzf_threads);
        if (sam_hdr_write(fp, hdr) < 0) { const int e = errno; hts_close(fp); errno = e; goto fail; }
        bam_writer_t *w = (bam_writer_t *)calloc(1, sizeof(*w));
        if (w == NULL) { hts_close(fp); errno = ENOMEM; goto fail; }
        w->fp = fp; w->hdr = hdr; w->tid_map = tid_map;
        w->n_index_contigs = bns->n_seqs;
        hts_periodic_sync_init(&w->sync);
        if (!synced) w->sync.off = 1;
        return w;
    }
fail:
    {
        const int e = errno;
        free(tid_map);
        sam_hdr_destroy(hdr);
        errno = e;
    }
    return NULL;
}

int bam_writer_write(bam_writer_t *w, struct bam1_t *b)
{
    if (w == NULL || b == NULL) return -1;
    if (w->tid_map != NULL && bam_writer_apply_tid_map(b, w->tid_map, w->n_index_contigs) < 0)
        return -1;
    if (sam_write1(w->fp, w->hdr, b) < 0) return -1;
    return hts_periodic_sync(&w->sync, w->fp);
}

int bam_writer_close(bam_writer_t *w)
{
    if (w == NULL) return 0;
    int rc = 0;
    if (w->hdr) { sam_hdr_destroy(w->hdr); w->hdr = NULL; }
    if (w->fp)  { if (hts_close(w->fp) < 0) rc = -1; w->fp = NULL; }
    free(w->tid_map);
    free(w);
    return rc;
}

/* ------------------------------------------------------------------- */
/* mem_aln_t -> bam1_t                                                  */
/* ------------------------------------------------------------------- */

/* Append SAM-text aux fields ("TAG:TYPE:VALUE" tokens, TAB-separated) onto
 * `b` as packed BAM aux. Mirrors how mem_aln2sam appends s->comment, so --bam
 * preserves -C output: a tag `b` already has, or XR when `ref_xr` says the
 * caller writes it next, is left out. Only TAB is treated as a separator
 * (matching SAM's grammar); spaces are kept inside Z values, as on the SAM
 * path. Only the common scalar types (A/i/f/Z/H) are handled; B (typed array)
 * is skipped because parsing it is non-trivial and FASTQ comments effectively
 * never use it. Tokens with no parsable value, and i values outside the
 * -2^31..2^32-1 BAM can hold, are skipped silently; junk after a number is
 * ignored, as htslib does. */
static int append_sam_aux_tokens(struct bam1_t *b, const char *s, int meth_mode, bool ref_xr)
{
    if (s == NULL) return 0;
    bam1_t aln = *b;   /* a view of the record as it is now, with only the aligner's tags */
    while (*s) {
        while (*s == '\t') ++s;
        if (!*s) break;
        const char *tok = s;
        while (*s && *s != '\t') ++s;
        size_t tok_len = (size_t)(s - tok);
        /* Need at least "XX:T:" (5 chars) and a non-empty value. */
        if (tok_len < 6 || tok[2] != ':' || tok[4] != ':') continue;
        /* A tag the aligner also writes on this record (NM, AS, RG, ...) is not
         * added again: SAM allows each tag once. The lookup leaves out the tags
         * added below, so it neither rescans them nor drops a tag the comment
         * itself repeats. */
        if (ref_xr && tok[0] == 'X' && tok[1] == 'R') continue;
        aln.data = b->data;   /* an append below may have moved it */
        if (bam_aux_get(&aln, tok) != NULL) continue;
        /* Under --meth, YS:Z and YC:Z were once internal carriers (original
         * bases, conversion direction). Neither is written any more, but both
         * stay filtered so a FASTQ comment carrying one cannot appear beside
         * the Bismark XR:Z/XG:Z/XM:Z tag set. */
        if (meth_mode
                && ((tok[0] == 'Y' && tok[1] == 'S')
                 || (tok[0] == 'Y' && tok[1] == 'C'))) {
            continue;
        }
        char tag[2] = { tok[0], tok[1] };
        char type   = tok[3];
        const char *val  = tok + 5;
        size_t      vlen = tok_len - 5;
        switch (type) {
            case 'A':
                if (vlen >= 1) {
                    char c = val[0];
                    if (bam_aux_append(b, tag, 'A', 1, (const uint8_t *)&c) < 0) return -1;
                }
                break;
            case 'i': {
                char *end = NULL;
                int64_t iv = (int64_t)strtoll(val, &end, 10);
                if (end == val || iv < INT32_MIN || iv > UINT32_MAX) break;
                /* BAM holds the upper half of the range as I (uint32).
                 * An int32 in range has the same 32 bits as its uint32 cast. */
                uint32_t u32 = (uint32_t)iv;
                if (bam_aux_append(b, tag, iv > INT32_MAX ? 'I' : 'i', sizeof(u32),
                                   (const uint8_t *)&u32) < 0) return -1;
                break;
            }
            case 'f': {
                char *end = NULL;
                float fv = strtof(val, &end);
                if (end != val) {
                    if (bam_aux_append(b, tag, 'f', sizeof(fv),
                                       (const uint8_t *)&fv) < 0) return -1;
                }
                break;
            }
            case 'Z':
            case 'H': {
                char *buf = (char *)malloc(vlen + 1);
                if (buf == NULL) return -1;
                memcpy(buf, val, vlen);
                buf[vlen] = '\0';
                const int rc = bam_aux_append(b, tag, type, (int)vlen + 1,
                                              (const uint8_t *)buf);
                free(buf);   /* before the failure return: bam_aux_append copies */
                if (rc < 0) return -1;
                break;
            }
            default:
                /* B-type and unknown — leave unconverted rather than emit a
                 * wrong-typed tag. */
                break;
        }
    }
    return 0;
}

/* One aux field appended to the record: the bytes bam_aux_append writes (the
 * tag, the type, then `len` bytes of `data`), without its call when the record
 * has room for them. mem_aln_to_bam reserves that room for its leading tags
 * through bam_set1's l_aux; a --meth record has only what htslib over-allocated
 * and grows through bam_aux_append after that. */
static inline int aux_put(bam1_t *b, char t0, char t1, char type, const void *data, size_t len)
{
    if ((size_t)b->m_data - (size_t)b->l_data < 3 + len) {
        const char tag[2] = {t0, t1};
        return bam_aux_append(b, tag, type, (int)len, (const uint8_t *)data);
    }
    uint8_t *cp = b->data + b->l_data;
    cp[0] = (uint8_t)t0; cp[1] = (uint8_t)t1; cp[2] = (uint8_t)type;
    memcpy(cp + 3, data, len);
    b->l_data += (int)(3 + len);
    return 0;
}
static inline int aux_put_i32(bam1_t *b, char t0, char t1, int32_t v)
{
    return aux_put(b, t0, t1, 'i', &v, sizeof(v));
}

/* Contig name for an SA:Z hit and its length, "*" when the rid names no contig.
 * The SA:Z block sizes its buffer in one loop and fills it in another; both must
 * agree on the length, or the buffer is under-sized. */
static inline const char *sa_ref_name(const bntseq_t *bns, int32_t rid, size_t *len)
{
    const char *name = (rid >= 0 && rid < bns->n_seqs) ? bns->anns[rid].name : NULL;
    *len = name != NULL ? bns_name_len(bns, rid) : 1;
    return name != NULL ? name : "*";
}

int mem_aln_to_bam(struct bam1_t *b,
                   const mem_opt_t *opt, const bntseq_t *bns,
                   const bseq1_t *s, int n_alns,
                   const mem_aln_t *list, int which,
                   const mem_aln_t *m_)
{
    if (b == NULL || opt == NULL || s == NULL || list == NULL) return -1;

    static thread_local bwamem3::BamRecScratch bs;   /* reused per-record scratch (C2) */

    mem_aln_t p = list[which];
    mem_aln_t m;
    const mem_aln_t *mp = NULL;
    if (m_ != NULL) { m = *m_; mp = &m; }

    p.flag |= mp ? 0x1 : 0;
    p.flag |= p.rid < 0 ? 0x4 : 0;
    p.flag |= mp && mp->rid < 0 ? 0x8 : 0;
    if (p.rid < 0 && mp && mp->rid >= 0) {
        p.rid = mp->rid; p.pos = mp->pos; p.is_rev = mp->is_rev; p.n_cigar = 0;
    }
    if (mp && mp->rid < 0 && p.rid >= 0) {
        m.rid = p.rid; m.pos = p.pos; m.is_rev = p.is_rev; m.n_cigar = 0;
    }
    p.flag |= p.is_rev ? 0x10 : 0;
    p.flag |= mp && mp->is_rev ? 0x20 : 0;

    uint16_t flag16 = (uint16_t)((p.flag & 0xffff) | (p.flag & 0x10000 ? 0x100 : 0));

    /* Remap primary CIGAR: bwa-mem3 ops -> BAM ops, + soft->hard for supp */
    uint32_t *bam_cigar = NULL;
    size_t    bam_n_cigar = 0;
    int64_t   p_rlen = 0;   /* F3: primary ref-consumed length, folded from the
                             * remap loop below to avoid a second CIGAR walk for
                             * TLEN. Read op (0=M,2=D) BEFORE the soft->hard remap
                             * (which only touches 3/4), so the M/D sum matches
                             * cigar_ref_len_mem(p.cigar, p.n_cigar) exactly. */
    if (p.n_cigar > 0) {
        bam_cigar = bs.ensure_cigar((size_t)p.n_cigar);
        if (bam_cigar == NULL) return -1;
        for (int i = 0; i < p.n_cigar; ++i) {
            int op  = p.cigar[i] & 0xf;
            int len = p.cigar[i] >> 4;
            if (op == 0 || op == 2) p_rlen += len;
            if (!(opt->flag & MEM_F_SOFTCLIP) && !p.is_alt && (op == 3 || op == 4))
                op = which ? 4 : 3;
            uint32_t bam_op = (op >= 0 && op < 5) ? BAM_OP_FROM_MEM[op] : 0;
            bam_cigar[i] = ((uint32_t)len << 4) | bam_op;
        }
        bam_n_cigar = (size_t)p.n_cigar;
    }

    hts_pos_t tlen = 0;
    if (mp && mp->rid >= 0 && p.rid == mp->rid && p.n_cigar > 0 && m.n_cigar > 0) {
        /* TLEN uses ref-consumed lengths. bwa-mem3 and BAM both encode
         * M=0, D=2, so we can count directly on the pre-remap CIGARs.
         * p_rlen was accumulated in the remap loop above (F3). */
        int64_t m_rlen = cigar_ref_len_mem(m.cigar, m.n_cigar);
        int64_t p0 = p.pos + (p.is_rev ? p_rlen - 1 : 0);
        int64_t p1 = m.pos + (m.is_rev ? m_rlen - 1 : 0);
        tlen = -(p0 - p1 + (p0 > p1 ? 1 : p0 < p1 ? -1 : 0));
    }

    /* SEQ/QUAL range with supp soft-clip trim */
    int qb = 0, qe = s->l_seq;
    if (p.n_cigar && which && !(opt->flag & MEM_F_SOFTCLIP) && !p.is_alt) {
        int c0 = p.cigar[0] & 0xf;
        int cN = p.cigar[p.n_cigar-1] & 0xf;
        if (!p.is_rev) {
            if (c0 == 3 || c0 == 4) qb += p.cigar[0] >> 4;
            if (cN == 3 || cN == 4) qe -= p.cigar[p.n_cigar-1] >> 4;
        } else {
            if (c0 == 3 || c0 == 4) qe -= p.cigar[0] >> 4;
            if (cN == 3 || cN == 4) qb += p.cigar[p.n_cigar-1] >> 4;
        }
    }

    int emit_seq = !(p.flag & 0x100);
    size_t l_emit = 0;
    if (emit_seq && qe > qb) l_emit = (size_t)(qe - qb);

    /* SEQ and QUAL are written into the record below, straight from the read's
     * nt4 codes and quality bytes, so bam_set1 is given no sequence (l_seq 0)
     * and room for them as spare capacity. It would have checked a mapped
     * record's sequence against its CIGAR; those two checks are made here
     * instead, with its messages. */
    if (!(flag16 & BAM_FUNMAP) && l_emit > 0) {
        if (bam_n_cigar == 0) {
            hts_log_error("Mapped query must have a CIGAR");
            errno = EINVAL;
            return -1;
        }
        if ((size_t)bam_cigar2qlen((int)bam_n_cigar, bam_cigar) != l_emit) {
            hts_log_error("CIGAR and query sequence are of different length");
            errno = EINVAL;
            return -1;
        }
    }
    const size_t l_seq_bytes = (l_emit + 1) / 2;
    /* Room for the tags every record starts with, so they are written without
     * growing the record (aux_put): NM, MD, MC (at most 11 bytes per
     * mate op), MQ, AS, XS and RG, each with its 3-byte tag and type and a
     * string's NUL. An upper bound; the tags after them grow the record as
     * before. */
    const char *md = NULL;
    size_t md_len = 0;
    if (p.n_cigar > 0 && opt->md_mode != MEM_MD_NONE) { // --md none: no MD after the CIGAR
        md = (const char *)(p.cigar + p.n_cigar);
        md_len = strlen(md);
    }
    const size_t rg_len = opt->rg_id[0] ? strlen(opt->rg_id) : 0;
    const size_t l_lead_aux = 7 + (md ? 3 + md_len + 1 : 0)
                            + (mp && mp->n_cigar > 0 ? 3 + (size_t)mp->n_cigar * 12 + 1 : 0)
                            + 7 + 7 + 7 + (rg_len ? 3 + rg_len + 1 : 0);
    int ret = bam_set1(b,
                       strlen(s->name), s->name,
                       flag16, p.rid, (hts_pos_t)p.pos, p.mapq,
                       bam_n_cigar, bam_cigar,
                       mp ? mp->rid : -1, mp ? (hts_pos_t)mp->pos : -1, tlen,
                       /* l_seq */ 0, NULL, NULL,
                       /* l_aux: spare room, for SEQ, QUAL and the leading tags */
                       l_seq_bytes + l_emit + l_lead_aux);
    /* bam_cigar is the reused thread-local scratch (C2) — no free here;
     * bam_set1 has already copied it into b->data. */
    if (ret < 0) return -1;
    xassert((size_t)b->m_data - (size_t)b->l_data >= l_seq_bytes + l_emit + l_lead_aux,
            "bam_set1 left less spare room than l_aux asked for");
    if (l_emit > 0) {
        /* The record ends after the CIGAR and has room for l_seq_bytes + l_emit
         * more bytes (bam_set1's l_aux). The bytes are the ones bam_set1 writes
         * from the SAM text: the packed bases (bam_seq_pack.h; for the reverse
         * strand base i is the complement of s->seq[qe - 1 - i]), then the
         * qualities less 33, or 0xff for each base of a read without them. */
        uint8_t *cp = b->data + b->l_data;
        const uint8_t *src = (const uint8_t *)(s->seq + qb);
        if (!p.is_rev) bwamem3::bam_pack_seq_fwd(cp, src, l_emit);
        else           bwamem3::bam_pack_seq_rev(cp, src, l_emit);
        cp += l_seq_bytes;
        if (s->qual) {
            const uint8_t *q = (const uint8_t *)s->qual;
            if (!p.is_rev) {
                for (size_t i = 0; i < l_emit; ++i) cp[i] = (uint8_t)(q[(size_t)qb + i] - 33);
            } else {
                for (size_t i = 0; i < l_emit; ++i) cp[i] = (uint8_t)(q[(size_t)qe - 1 - i] - 33);
            }
        } else {
            memset(cp, 0xff, l_emit);
        }
        b->core.l_qseq = (int32_t)l_emit;
        b->l_data += (int)(l_seq_bytes + l_emit);
    }

    const bam_aln_tag_values_t v = { mp ? (int)mp->mapq : 0, NULL, -1 };
    if (bam_writer_append_aln_tags(b, opt, bns, n_alns, list, which, &p, mp, &bs, &v) < 0) return -1;
    if (bam_writer_append_generic_aux(b, s, opt, bns, p.rid) < 0) return -1;

    return 0;
}

extern "C" int bam_writer_append_aln_tags(struct bam1_t *b, const mem_opt_t *opt,
                                          const bntseq_t *bns, int n_alns,
                                          const mem_aln_t *list, int which,
                                          const mem_aln_t *p, const mem_aln_t *mp,
                                          bwamem3::BamRecScratch *scratch,
                                          const bam_aln_tag_values_t *v)
{
    kstring_t *mc = &scratch->mc, *sa = &scratch->sa;
    if (p->n_cigar > 0) {
        if (aux_put_i32(b, 'N', 'M', (int32_t)p->NM) < 0) return -1;
        if (opt->md_mode != MEM_MD_NONE) { // --md none: no MD after the CIGAR
            const char *md = (const char *)(p->cigar + p->n_cigar);
            if (aux_put(b, 'M', 'D', 'Z', md, strlen(md) + 1) < 0) return -1;
        }
    }
    if (mp && mp->n_cigar > 0) {
        /* Dynamic buffer: CIGARs with >~800 ops would silently truncate a
         * fixed stack buffer. Reused thread-local kstring, grown as needed. */
        mc->l = 0;   /* reset the reused scratch; capacity/mc->s persist */
        /* Propagate OOM: on failure ks_resize leaves the buffer too small, and
         * kputw/kputc swallow their own failures, so without this the record
         * could emit with MC silently truncated/omitted. */
        if (ks_resize(mc, (size_t)mp->n_cigar * 12 + 1) < 0) return -1;   /* worst case: 10 digits + op + NUL */
        for (int i = 0; i < mp->n_cigar; ++i) {
            int op = mp->cigar[i] & 0xf;
            int len = mp->cigar[i] >> 4;
            if (!(opt->flag & MEM_F_SOFTCLIP) && !mp->is_alt && (op == 3 || op == 4))
                op = which ? 4 : 3;
            /* kputw + kputc instead of ksprintf("%d%c"): same bytes, no vsnprintf
             * (which ran twice per op — measure then format). */
            kputw(len, mc);
            kputc("MIDSH"[op], mc);
        }
        if (mc->l > 0 && aux_put(b, 'M', 'C', 'Z', mc->s, mc->l + 1) < 0) return -1;
        /* no free: mc->s persists across records, freed on thread exit */
    }
    /* MQ:i on `mp` alone, not on the MC block's n_cigar, so a mate with no CIGAR still gets it. */
    if (mp && opt->compat->emit_mq && aux_put_i32(b, 'M', 'Q', (int32_t)v->mate_mapq) < 0) return -1;
    if (p->score >= 0 && aux_put_i32(b, 'A', 'S', (int32_t)p->score) < 0) return -1;
    if (p->sub >= 0 && aux_put_i32(b, 'X', 'S', (int32_t)p->sub) < 0) return -1;
    if (v->yq >= 0 && aux_put_i32(b, 'Y', 'Q', v->yq) < 0) return -1;
    if (opt->rg_id[0] && aux_put(b, 'R', 'G', 'Z', opt->rg_id, strlen(opt->rg_id) + 1) < 0) return -1;
    /* SA:Z (other primary hits) and pa:f — mirrors mem_aln2sam, which emits
     * both only for non-secondary records and in this order. */
    if (!(p->flag & 0x100)) {
        int has_other = 0;
        for (int i = 0; i < n_alns; ++i)
            if (i != which && !(list[i].flag & 0x100)) { has_other = 1; break; }
        if (has_other) {
            sa->l = 0;   /* reset the reused scratch; capacity/sa->s persist */
            /* Propagate OOM like the MC:Z path above: kputs/kputw/kputc swallow
             * their own failures, so without pre-sizing the record could emit
             * with SA silently truncated/omitted. Worst case per hit: rname +
             * n_cigar*(10 digits + op) + 64 (pos/strand/mapq/NM/commas/;). */
            size_t max_sa_len = 0;
            for (int i = 0; i < n_alns; ++i) {
                if (i == which || (list[i].flag & 0x100)) continue;
                size_t name_len;
                sa_ref_name(bns, list[i].rid, &name_len);
                max_sa_len += name_len + (size_t)list[i].n_cigar * 12 + 64;
            }
            if (ks_resize(sa, max_sa_len + 1) < 0) return -1;
            for (int i = 0; i < n_alns; ++i) {
                const mem_aln_t *r = &list[i];
                if (i == which || (r->flag & 0x100)) continue;
                size_t name_len;
                const char *name = sa_ref_name(bns, r->rid, &name_len);
                kputsn(name, (int)name_len, sa); kputc(',', sa);
                kputl(r->pos + 1, sa); kputc(',', sa);
                kputc("+-"[r->is_rev], sa); kputc(',', sa);
                for (int k = 0; k < r->n_cigar; ++k) {
                    kputw(r->cigar[k] >> 4, sa);
                    kputc("MIDSH"[r->cigar[k] & 0xf], sa);
                }
                kputc(',', sa); kputw(v->sa_mapq != NULL ? v->sa_mapq[i] : (int)r->mapq, sa);
                kputc(',', sa); kputw(r->NM, sa);
                kputc(';', sa);
            }
            if (sa->l > 0)
                if (bam_aux_append(b, "SA", 'Z', (int)sa->l + 1, (const uint8_t *)sa->s) < 0) return -1;
            /* no free: sa->s persists across records, freed on thread exit */
        }
        if (p->alt_sc > 0) {
            /* The float32 the SAM token decodes to, not the raw quotient —
             * --bam is a container choice, not a content change. Shared with
             * the SAM-text writer; see bwa_pa_tag_value. */
            float pa_f = bwa_pa_tag_value(p->score, p->alt_sc);
            if (bam_aux_append(b, "pa", 'f', sizeof(pa_f), (const uint8_t *)&pa_f) < 0) return -1;
        }
    }
    /* --alt-project: XL:Z, the ALT a lifted hit came from, and OA:Z, a demoted read's ALT hit */
    if (p->alt_source_rid_plus1 > 0 && !(b->core.flag & BAM_FUNMAP)) {
        const char *source = bns->anns[p->alt_source_rid_plus1 - 1].name;
        if (bam_aux_append(b, "XL", 'Z', (int) bns_name_len(bns, p->alt_source_rid_plus1 - 1) + 1, (const uint8_t *) source) < 0) return -1;
    }
    if (p->OA != NULL) {
        if (bam_aux_append(b, "OA", 'Z', (int) strlen(p->OA) + 1, (const uint8_t *) p->OA) < 0) return -1;
    }
    if (p->XA != NULL) {   /* XB under -u, as in the SAM writer */
        if (bam_aux_append(b, (opt->flag & MEM_F_XB) ? "XB" : "XA", 'Z', (int)strlen(p->XA) + 1, (const uint8_t *)p->XA) < 0) return -1;
    }
    if (p->HN >= 0 && opt->compat->emit_hn) {
        int32_t hn = (int32_t)p->HN;
        if (bam_aux_append(b, "HN", 'i', sizeof(hn), (const uint8_t *)&hn) < 0) return -1;
    }
    return 0;
}

extern "C" int bam_writer_append_generic_aux(struct bam1_t *b,
                                             const bseq1_t *s,
                                             const mem_opt_t *opt,
                                             const bntseq_t *bns,
                                             int rid)
{
    if (b == NULL || s == NULL || opt == NULL) return -1;

    /* -V: XR:Z is written below, so a comment's own XR is left out. Suppressed
     * under --meth, which repurposes XR:Z for the Bismark read-conversion
     * direction (see docs/src/methylation/tags.md). */
    const bool ref_xr = (opt->flag & MEM_F_REF_HDR) && !opt->meth_mode && rid >= 0 &&
                        bns != NULL && bns->anns[rid].anno != NULL &&
                        bns->anns[rid].anno[0] != '\0';

    /* FASTQ-carried tags (-C; YS:Z/YC:Z filtered in --meth mode). mem_aln2sam
     * appends s->comment to the SAM line as text; here we parse it as
     * SAM-text aux tokens and emit each as a packed BAM aux so the BAM and
     * SAM paths carry the same tags. */
    if (s->comment != NULL && s->comment[0] != '\0') {
        if (append_sam_aux_tokens(b, s->comment, opt->meth_mode, ref_xr) < 0) return -1;
    }

    /* Reference annotation (-V / MEM_F_REF_HDR). Mirrors mem_aln2sam: emit
     * bns->anns[rid].anno as XR:Z, replacing TAB with SPACE. */
    if (ref_xr) {
        const char *anno = bns->anns[rid].anno;
        size_t alen = strlen(anno);
        char *xr = (char *)malloc(alen + 1);
        if (xr == NULL) return -1;
        for (size_t i = 0; i < alen; ++i)
            xr[i] = (anno[i] == '\t') ? ' ' : anno[i];
        xr[alen] = '\0';
        const int rc = bam_aux_append(b, "XR", 'Z', (int)alen + 1, (const uint8_t *)xr);
        free(xr);   /* before the failure return: bam_aux_append copies */
        if (rc < 0) return -1;
    }
    return 0;
}

extern "C" void bam_writer_bseq_push(bseq1_t *s, struct bam1_t *b)
{
    if (s == NULL || b == NULL) return;
    /* The record is complete here and is held until the batch is written.
     * htslib sized b->data to the next power of two plus 32 as it grew, which
     * leaves ~100 bytes unused per short read; give that back. Only the
     * capacity changes (m_data = l_data), so the record's bytes do not, and a
     * failed shrink just keeps the larger buffer. */
    if (b->data != NULL && b->m_data - b->l_data >= 64
            && !(b->mempolicy & BAM_USER_OWNS_DATA)) {
        uint8_t *nd = (uint8_t *)realloc(b->data, (size_t)b->l_data);
        if (nd != NULL) { b->data = nd; b->m_data = (uint32_t)b->l_data; }
    }
    if (s->n_bams == s->cap_bams) {
        /* Most reads carry exactly one record, so start at one slot. */
        int new_cap = s->cap_bams ? s->cap_bams * 2 : 1;
        void **nb = (void **)realloc(s->bams, (size_t)new_cap * sizeof(void *));
        if (nb == NULL) {
            bam_destroy1(b);
            err_fatal_quick(__func__, "out of memory growing per-read BAM list");
        }
        s->bams = nb;
        s->cap_bams = new_cap;
    }
    s->bams[s->n_bams++] = (void *)b;
}

int bam_writer_push_aln(bseq1_t *s,
                        const mem_opt_t *opt, const bntseq_t *bns,
                        int n_alns, const mem_aln_t *list, int which,
                        const mem_aln_t *m)
{
    if (s == NULL) return -1;
    bam1_t *b = bam_init1();
    if (b == NULL) return -1;
    if (mem_aln_to_bam(b, opt, bns, s, n_alns, list, which, m) < 0) {
        bam_destroy1(b);
        return -1;
    }
    bam_writer_bseq_push(s, b);
    return 0;
}
