/* SPDX-License-Identifier: MIT */

#include "meth_xm.h"

#include <cstdint>
#include <cstdlib>
#include <cstring>

#include "bntseq.h"
#include "kstring.h"

/* Thread-local growable scratch for the per-record ref-window slice and
 * the assembled XM:Z payload. Reused across calls; capacity grows on
 * demand via ks_resize and is freed at thread exit by the RAII wrapper.
 *
 * The kstring_t pattern matches the rest of meth_bam.cpp (XA, SA tag
 * builders), but those use stack-allocated kstrings that malloc + free
 * per record. Promoting them to thread_local removes the per-record
 * allocator round-trip on the BAM-emission hot path. */
namespace {
struct ks_scratch_t {
    kstring_t buf{0, 0, nullptr};
    ~ks_scratch_t() { free(buf.s); }
};
}
static thread_local ks_scratch_t t_ref_scratch;
static thread_local ks_scratch_t t_xm_scratch;

/* Per-source-strand rule table, indexed by is_top_strand (1 = top, 0 = bottom).
 *
 * For top-strand methylation (XG:Z:CT, i.e. f-contig alignment): the C of
 * interest is the forward-strand C; methylated reads as 'C', unmethylated
 * as 'T'; downstream context on top is forward[P+1], forward[P+2]; CpG
 * marker downstream is 'G'. Note the SAM 0x10 (RC) flag is independent —
 * CTOT reads (R2 mapped to top with 0x10 set) have is_top_strand=1.
 *
 * For bottom-strand methylation (XG:Z:GA, i.e. r-contig alignment): the
 * C of interest is a forward G (bottom-strand C); methylated reads as
 * 'G' (after BAM SEQ orientation), unmethylated as 'A'; downstream context
 * on bottom is upstream on forward — forward[P-1], forward[P-2]; CpG
 * marker downstream-on-bottom is 'C' on forward (complement of G).
 *
 * Both strand cases consume seq_text and ref_buf in SEQ orientation
 * (= forward-genome orientation per BAM convention).
 */
static const char C_MARKER[2]       = {'G', 'C'};  /* [bottom, top] */
static const char CTX_CPG_MARKER[2] = {'C', 'G'};

/* Methylated / unmethylated read base, indexed [chemistry][is_top_strand].
 *
 * Both chemistries convert the same way as far as the ALIGNER is concerned
 * (ref C -> read T on top, ref G -> read A on bottom), which is why seeding,
 * the converted index and the scoring matrices are shared. They differ only in
 * WHICH cytosines convert, and that inverts the meaning of the observed base:
 *
 *   EMSEQ: unmethylated C converts, so a RETAINED C reads as methylated and a
 *          converted T reads as unmethylated.
 *   TAPS:  methylated 5mC/5hmC converts, so a retained C reads as UNmethylated
 *          and a converted T reads as METHYLATED — the exact inverse.
 *
 * Only these two tables are chemistry-dependent. C_MARKER (which base is the
 * cytosine of interest on each strand) and CTX_CPG_MARKER (context
 * classification) are properties of the REFERENCE, not of the chemistry, so
 * CpG/CHG/CHH assignment is identical either way. */
static const char METH_MARKER[2][2] = {
    /* [METH_CHEM_EMSEQ] */ {'G', 'C'},   /* retained base  = methylated   */
    /* [METH_CHEM_TAPS]  */ {'A', 'T'},   /* converted base = methylated   */
};
static const char UNMETH_MARKER[2][2] = {
    /* [METH_CHEM_EMSEQ] */ {'A', 'T'},   /* converted base = unmethylated */
    /* [METH_CHEM_TAPS]  */ {'G', 'C'},   /* retained base  = unmethylated */
};

/* D3 (--meth, PR-5): slice forward-genome ASCII bases [st, en) of contig
 * `real_tid` directly from the ORIGINAL (un-converted) bns + 2-bit pac,
 * replacing the retired meth_orig_ref f/r fold. `dst` capacity must be
 * >= en - st. OOB chrom-relative positions and bns->ambs overlaps fill
 * 'N'. `real_tid` indexes bns->anns (the alignment's original rid). */
namespace {

struct n_mask_ctx {
    uint8_t *dst;
    int64_t  pac_off;   /* contig's global pac offset */
    int64_t  st_dst;    /* caller's chrom-relative slice start */
    int64_t  out_len;   /* dst length; bounds the write window */
};

int n_mask_visit(int64_t amb_st, int64_t amb_en, void *vctx)
{
    n_mask_ctx *c = (n_mask_ctx *)vctx;
    int64_t lo = amb_st - c->pac_off - c->st_dst;
    int64_t hi = amb_en - c->pac_off - c->st_dst;
    /* bns_iter_ambi already clips [amb_st, amb_en) to its query window (see
     * bns_iter_ambi: st=max(offset,pos_f), en=min(offset+len,window_end)), so
     * lo>=0 and hi<=out_len here. Clamp anyway: this is a buffer write and the
     * guarantee lives in another function — keep the callback self-contained. */
    if (lo < 0) lo = 0;
    if (hi > c->out_len) hi = c->out_len;
    for (int64_t j = lo; j < hi; ++j) c->dst[j] = 'N';
    return 0;
}

void orig_ref_slice(const bntseq_t *bns, const uint8_t *pac,
                    int real_tid, int64_t st, int64_t en, uint8_t *dst)
{
    if (bns == NULL || pac == NULL || dst == NULL || en <= st) return;
    static const char NT_ASCII[4] = {'A', 'C', 'G', 'T'};
    int64_t out_len = en - st;
    if (real_tid < 0 || real_tid >= bns->n_seqs) {
        std::memset(dst, 'N', (size_t)out_len);
        return;
    }
    int64_t chrom_len = bns->anns[real_tid].len;
    int64_t off       = bns->anns[real_tid].offset;
    int64_t st_clipped = (st < 0 ? 0 : st);
    int64_t en_clipped = (en > chrom_len ? chrom_len : en);
    /* N outside the contig; inside it, the 2-bit pac bases as ASCII, a whole pac byte (four
     * bases, first base in the high bits, as _get_pac reads them) at a time where aligned. */
    if (en_clipped <= st_clipped) {
        std::memset(dst, 'N', (size_t)out_len);
    } else {
        if (st_clipped > st) std::memset(dst, 'N', (size_t)(st_clipped - st));
        if (en > en_clipped) std::memset(dst + (en_clipped - st), 'N', (size_t)(en - en_clipped));
        uint8_t *o = dst + (st_clipped - st);
        int64_t g = off + st_clipped;
        const int64_t g_end = off + en_clipped;
        for (; g < g_end && (g & 3); ++g) *o++ = (uint8_t)NT_ASCII[_get_pac(pac, g)];
        for (; g + 4 <= g_end; g += 4, o += 4) {
            const uint8_t byte = pac[g >> 2];
            o[0] = (uint8_t)NT_ASCII[byte >> 6];
            o[1] = (uint8_t)NT_ASCII[(byte >> 4) & 3];
            o[2] = (uint8_t)NT_ASCII[(byte >> 2) & 3];
            o[3] = (uint8_t)NT_ASCII[byte & 3];
        }
        for (; g < g_end; ++g) *o++ = (uint8_t)NT_ASCII[_get_pac(pac, g)];
    }
    int64_t pac_len = en_clipped - st_clipped;
    if (pac_len > 0) {
        n_mask_ctx ctx = { dst, off, st, out_len };
        bns_iter_ambi(bns, off + st_clipped, (int)pac_len, n_mask_visit, &ctx);
    }
}

}  // namespace

extern "C"
char *meth_build_xm(const bntseq_t *bns, const uint8_t *pac, int real_tid,
                    int64_t pos, int is_top_strand,
                    const uint32_t *bam_cigar, int n_cigar,
                    const char *seq_text, int l_emit,
                    meth_chem_t chem)
{
    if (bns == NULL || pac == NULL || bam_cigar == NULL
            || seq_text == NULL || l_emit <= 0)
        return NULL;

    /* Compute ref length on bam_cigar (M/D/N/=/X consume ref). */
    int64_t rlen = 0;
    for (int i = 0; i < n_cigar; ++i) {
        int op = (int)(bam_cigar[i] & 0xf);
        int len = (int)(bam_cigar[i] >> 4);
        if (op == 0 /*M*/ || op == 2 /*D*/ || op == 3 /*N*/
                || op == 7 /*=*/ || op == 8 /*X*/)
            rlen += len;
    }

    /* Slice forward-genome ref [pos - 2, pos + rlen + 2). The +/-2 covers
     * both is_rev=0 (downstream context lookahead by +2) and is_rev=1
     * (downstream-on-bottom lookahead by -2 on forward). OOB filled with N
     * by orig_ref_slice. Both ref_buf and xm reuse thread-local
     * kstring_t scratch — no per-record malloc/free on the hot path. */
    int64_t buf_len = rlen + 4;
    ks_resize(&t_ref_scratch.buf, (size_t)buf_len);
    if (t_ref_scratch.buf.s == NULL) return NULL;
    uint8_t *ref_buf = (uint8_t *)t_ref_scratch.buf.s;
    orig_ref_slice(bns, pac, real_tid, pos - 2, pos + rlen + 2, ref_buf);

    ks_resize(&t_xm_scratch.buf, (size_t)l_emit + 1);
    if (t_xm_scratch.buf.s == NULL) return NULL;
    char *xm = t_xm_scratch.buf.s;

    int r = 0;        /* read cursor (index into seq_text and into xm) */
    int64_t t = 0;    /* ref cursor (offset from `pos` on forward strand) */
    int idx = is_top_strand ? 1 : 0;
    /* Clamp defensively: an out-of-range chemistry must not index off the end
     * of the marker tables. Unknown values fall back to em-seq, the default. */
    int cidx = (chem == METH_CHEM_TAPS) ? METH_CHEM_TAPS : METH_CHEM_EMSEQ;
    char c_marker      = C_MARKER[idx];
    char meth_marker   = METH_MARKER[cidx][idx];
    char unmeth_marker = UNMETH_MARKER[cidx][idx];
    char cpg_marker    = CTX_CPG_MARKER[idx];

    for (int i = 0; i < n_cigar && r < l_emit; ++i) {
        int op = (int)(bam_cigar[i] & 0xf);
        int len = (int)(bam_cigar[i] >> 4);
        switch (op) {
            case 0: /* M */
            case 7: /* = */
            case 8: /* X */
                {
                    /* One M run as a branch-free select per base, so the loop vectorises. The
                     * reference base is ref_buf[t + 2 + k] and its two context bases sit one and
                     * two further along the strand (right on top, left on bottom); all three are
                     * inside ref_buf (t + k < rlen for every base of the run, and buf_len = rlen + 4,
                     * so t + 2 + k +/- 2 lies in [0, buf_len)), so no bounds test. */
                    const int n = (len < l_emit - r) ? len : l_emit - r;
                    const uint8_t *rp = ref_buf + t + 2;
                    const uint8_t *c1p = rp + (is_top_strand ? 1 : -1);
                    const uint8_t *c2p = rp + (is_top_strand ? 2 : -2);
                    const uint8_t *qp = (const uint8_t *)seq_text + r;
                    uint8_t *op = (uint8_t *)xm + r;
                    const uint8_t cm = (uint8_t)c_marker, mm = (uint8_t)meth_marker,
                                  um = (uint8_t)unmeth_marker, gm = (uint8_t)cpg_marker;
                    for (int k = 0; k < n; ++k) {
                        const uint8_t c1 = c1p[k], c2 = c2p[k], q = qp[k];
                        const bool n1 = (c1 == 'N') | (c1 == 'X');
                        const bool n2 = (c2 == 'N') | (c2 == 'X');
                        uint8_t letter = (c2 == gm) ? (uint8_t)'X' : (uint8_t)'H';
                        letter = n2 ? (uint8_t)'U' : letter;
                        letter = (c1 == gm) ? (uint8_t)'Z' : letter;
                        letter = n1 ? (uint8_t)'U' : letter;
                        /* Upper case methylated; | 0x20 lowers U, Z, X, H. */
                        const uint8_t call = (q == mm) ? letter : (uint8_t)(letter | 0x20);
                        const bool hit = (rp[k] == cm) & ((q == mm) | (q == um));
                        op[k] = hit ? call : (uint8_t)'.';
                    }
                    r += n;
                    t += n;
                }
                break;
            case 1: /* I */
            case 4: /* S */
                for (int k = 0; k < len && r < l_emit; ++k) {
                    xm[r++] = '.';
                }
                break;
            case 2: /* D */
            case 3: /* N */
                t += len;
                break;
            case 5: /* H */
            case 6: /* P */
            default:
                /* No read or ref consume. */
                break;
        }
    }

    /* Defensive padding if cigar walk ended short of l_emit. */
    while (r < l_emit) xm[r++] = '.';
    xm[l_emit] = '\0';
    return xm;
}
