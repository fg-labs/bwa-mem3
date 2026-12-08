/* bandedSWA_compact.inc -- same-row lane compaction for the NEON 8-bit extension kernel.
 * Included from bandedSWA.cpp right after smithWaterman128_8 (aarch64 only), so it runs that
 * kernel's cell loops and gscore fold through the same macros (EXT13_RUN_SPLIT8_128,
 * EXT13_SBT8_*, DP_CELL_BODY8_128[_FAST], BSW8_GSCORE_NARROW). getScores8 runs it for batches of
 * more than one group at bands w >= compact_min_w_ when compact_groups_ > 0 (see
 * BandedPairWiseSW::set_lane_compaction).
 *
 * The plain wrapper runs each group of 16 pairs to its longest lane: a lane whose pair has
 * finished idles until the whole group ends. Here a superblock of K groups runs in row lockstep
 * (every lane at the same target row i). After a row in which lanes finished, bsw_compact_plan()
 * retires the emptiest group whenever the live lanes fit in one group fewer, moving its live
 * lanes into dead slots of the others. Because every lane is at row i, a lane keeps the
 * absolute-column frame: moving it is a copy of its slot (DP row from its head to ncol, query and
 * remaining target bytes, the per-lane trackers). The row body is the lean (BSW8_ROW_LEAN) row
 * of smithWaterman128_8 with its persistent vectors kept in a per-group struct.
 *
 * Exactness: a lane's result depends only on its own slot and on the group's column range
 * covering its band (lane independence; see the note at the top of bandedSWA.cpp). A move copies
 * the whole slot right of the lane's head, widens the receiving group's column range to cover the
 * moved lane ([nbeg, nend] union with the donor group's, ncol up to and minq down to the lane's
 * query length), and clears the receiving slot left of the head (see move_run), so every pair's
 * six result fields equal the plain kernel's, except gscore / gtle on a lane the exact lane stop's
 * arm 2 retires (one every caller clips; see bsw8_exact_stop_neon). That holds for every input the 8-bit kernel is
 * defined on: pairs inside the routing envelope, w <= BSW8_MAX_W (124), gap extends >= 1.
 *
 * Any change to the row body here must be mirrored in smithWaterman128_8's BSW8_ROW_LEAN path
 * (and vice versa); test/unit/test_bandedswa_compact.cpp compares the two field by field, as the
 * callers read gscore / gtle where the exact lane stop may have moved them (bwa_tests::same_result). */
#if defined(__aarch64__)

#include <algorithm>
#include <cstring>

#include "bsw_compact.h"

static_assert(SIMD_WIDTH8 == 16, "bandedSWA_compact.inc: Bsw8CVec and bsw8c_lane_mask hold 16 lanes");

#if BSW8_SKEW
#define BSW8C_ROW_INLINE __attribute__((always_inline))   /* see the row lambda */
#else
#define BSW8C_ROW_INLINE
#endif

namespace {
struct alignas(64) Bsw8CVec {
    uint8_t head[16], tail[16], maxend[16], exit0[16], maxScore[16], y[16], max_off[16], h0[16], myband[16];
    uint8_t gbest8[16], gset8[16];
    int16_t xrow16[16], ierow16[16];
    int32_t qlenw[16], mlenw[16], tlenw[16], best_abs[16];
    SeqPair *pair[16];
    int nbeg, nend, ncol, minq;
    uint8_t *seq1, *seq2;
    int8_t *H, *F;
};
struct Bsw8CBuf {
    uint8_t *mem = nullptr; size_t cap = 0;
    ~Bsw8CBuf() { if (mem) _mm_free(mem); }
};
}  // namespace
/* Per-thread scratch, grown on demand and kept until thread exit: the pipeline builds a new
 * kernel object for every batch (mem_chain2aln_across_reads_V2), so a per-object buffer would
 * be allocated and faulted in again each time. */
static thread_local Bsw8CBuf g_bsw8c_buf;

/* Exact lane stop. At the end of row i every cell of a later row descends, through match /
 * mismatch steps worth at most xmaxsc each and gap steps that only cost (zero cells are dead
 * ends: extension never restarts), from one of:
 *   - a nonzero cell of row i, at most the row max rm, from column c0 = i + first on, so with at
 *     most min(tlen - 1 - i, qlen - c0) diagonal steps left;
 *   - the column -1 seed, at most h0 - o_del - (i + 1) e_del from row i on, with at most
 *     min(tlen - 1 - i, qlen) diagonal steps;
 *   - the never-computed seed row (h0 - oe_ins - (c - 1) e_ins at column c), right of the lane's
 *     furthest computed column, so at column c_lo = i + maxend - 1 or beyond (two columns of
 *     slack), with at most min(tlen - 1 - i, qlen - c_lo + 1) diagonal steps.
 * (Computed cells right of the band are zero: the band only leaves zero cells behind.) So every
 * later cell scores at most B, the largest of those three bounds. maxScore moves only on a strict
 * increase and the query-end capture (gscore, gtle) on >=, so once B <= maxScore and B < gscore
 * none of the six result fields can change again, and the lane can stop: the same fields, fewer
 * rows (arm 1). Arm 2: once B <= maxScore - end_bonus, every later query-end cell scores at most
 * maxScore - end_bonus, so whether the lane stops now or runs on, its final gscore is at most
 * maxScore - end_bonus (it is the current one, which arm 1 failing puts at <= B, or a later cell's,
 * <= B). Every caller then clips: they all read gscore / gtle only when gscore > score - pen_clip,
 * with pen_clip the end_bonus this kernel object was built with (left pen_clip5, right pen_clip3)
 * or the smaller of the two (band_cert_accept), and score = maxScore. So arm 2 may leave gscore /
 * gtle at their current values (a different query-end capture than the full run's, on a lane every
 * caller clips), and score, qle, tle and max_off unchanged. Returns 0xFF on the candidate lanes
 * (cand) that may stop. All terms in int16 (k.eb comes clamped to [0, 256]): steps are
 * clamped to [0, 255] and xmaxsc to <= 127 (the caller disables the stop otherwise), so B stays
 * under 255 + 255 * 127. The step clamp is not exact (an 8-bit query can be up to 1087 bases long,
 * so a lane can have more than 255 diagonal steps left) and it is still safe, because it can only
 * bite where the stop cannot fire: there the bound is at least 255 * xmaxsc >= 255 (with xmaxsc
 * 0 the steps do not enter B at all), and gscore is at most 255 (an 8-bit score), so B < gscore
 * fails and the lane runs on. The other clamps (sub and the seed row's gap count, to 255) only
 * raise B. */
struct Bsw8XStop { int on, maxsc, o_del8, e_del8, oe_ins8, e_ins8, eb; };
static inline uint8x16_t bsw8_exact_stop_neon(uint8x16_t cand, uint8x16_t rm, uint8x16_t ms,
                                              uint8x16_t gb, uint8x16_t gs, int8x16_t first_rel, int8x16_t maxend_rel,
                                              uint8x16_t h0, const int32_t *tlen, const int32_t *qlen,
                                              int i, const Bsw8XStop &k)
{
    long sub = (long) k.o_del8 + (long) (i + 1) * k.e_del8;
    if (sub > 255) sub = 255;
    const int16x8_t zero = vdupq_n_s16(0), c255 = vdupq_n_s16(255), one = vdupq_n_s16(1);
    const int16x8_t ip1 = vdupq_n_s16((int16_t) (i + 1)), iv = vdupq_n_s16((int16_t) i);
    const int16x8_t sc = vdupq_n_s16((int16_t) k.maxsc), subv = vdupq_n_s16((int16_t) sub);
    const uint16x8_t oe_ins = vdupq_n_u16((uint16_t) k.oe_ins8), e_ins = vdupq_n_u16((uint16_t) k.e_ins8);
    const int16x8_t ebv = vdupq_n_s16((int16_t) k.eb);
    uint16x8_t res[2];
    for (int h = 0; h < 2; h++) {
        const int16x8_t tl = vcombine_s16(vmovn_s32(vld1q_s32(tlen + 8 * h)), vmovn_s32(vld1q_s32(tlen + 8 * h + 4)));
        const int16x8_t ql = vcombine_s16(vmovn_s32(vld1q_s32(qlen + 8 * h)), vmovn_s32(vld1q_s32(qlen + 8 * h + 4)));
        const uint8x8_t rm8 = h ? vget_high_u8(rm) : vget_low_u8(rm);
        const uint8x8_t ms8 = h ? vget_high_u8(ms) : vget_low_u8(ms);
        const uint8x8_t gb8 = h ? vget_high_u8(gb) : vget_low_u8(gb);
        const uint8x8_t gs8 = h ? vget_high_u8(gs) : vget_low_u8(gs);
        const uint8x8_t h08 = h ? vget_high_u8(h0) : vget_low_u8(h0);
        const int8x8_t fr8 = h ? vget_high_s8(first_rel) : vget_low_s8(first_rel);
        const int8x8_t me8 = h ? vget_high_s8(maxend_rel) : vget_low_s8(maxend_rel);
        const int16x8_t rows = vsubq_s16(tl, ip1);
        const int16x8_t h0s = vreinterpretq_s16_u16(vmovl_u8(h08));
        /* nonzero cells of row i */
        const int16x8_t c0 = vaddq_s16(vmovl_s8(fr8), iv);
        int16x8_t st = vminq_s16(vmaxq_s16(vminq_s16(rows, vsubq_s16(ql, c0)), zero), c255);
        int16x8_t B = vmlaq_s16(vreinterpretq_s16_u16(vmovl_u8(rm8)), st, sc);
        /* the column -1 seed */
        const int16x8_t s1 = vmaxq_s16(vsubq_s16(h0s, subv), zero);
        st = vminq_s16(vmaxq_s16(vminq_s16(rows, ql), zero), c255);
        B = vbslq_s16(vcgtzq_s16(s1), vmaxq_s16(B, vmlaq_s16(s1, st, sc)), B);
        /* the never-computed seed row */
        const int16x8_t clo = vmaxq_s16(vaddq_s16(vmovl_s8(me8), vsubq_s16(iv, one)), one);
        const uint16x8_t kk = vreinterpretq_u16_s16(vminq_s16(vsubq_s16(clo, one), c255));
        const int16x8_t s2 = vreinterpretq_s16_u16(vqsubq_u16(vqsubq_u16(vmovl_u8(h08), oe_ins), vmulq_u16(kk, e_ins)));
        st = vminq_s16(vmaxq_s16(vminq_s16(rows, vaddq_s16(vsubq_s16(ql, clo), one)), zero), c255);
        B = vbslq_s16(vcgtzq_s16(s2), vmaxq_s16(B, vmlaq_s16(s2, st, sc)), B);
        const int16x8_t msv = vreinterpretq_s16_u16(vmovl_u8(ms8));
        const uint16x8_t arm1 = vandq_u16(vreinterpretq_u16_s16(vmovl_s8(vreinterpret_s8_u8(gs8))),
                                          vcltq_s16(B, vreinterpretq_s16_u16(vmovl_u8(gb8))));
        const uint16x8_t arm2 = vcleq_s16(B, vsubq_s16(msv, ebv));
        res[h] = vandq_u16(vcleq_s16(B, msv), vorrq_u16(arm1, arm2));
    }
    return vandq_u8(cand, vcombine_u8(vmovn_u16(res[0]), vmovn_u16(res[1])));
}

static inline uint32_t bsw8c_lane_mask(__m128i m)
{
    static const uint8_t bits[16] = {1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128};
    const uint8x16_t b = vandq_u8(vreinterpretq_u8_m128i(m), vld1q_u8(bits));
    return (uint32_t) vaddv_u8(vget_low_u8(b)) | ((uint32_t) vaddv_u8(vget_high_u8(b)) << 8);
}

template <bool CPG, bool SHARE_OE>
void BandedPairWiseSW::smithWatermanBatchWrapper8Compact(SeqPair *pairArray,
                                                         uint8_t *seqBufRef,
                                                         uint8_t *seqBufQer,
                                                         int32_t numPairs,
                                                         int32_t w,
                                                         int K)
{
    if (K < 1) K = 1;
    if (K > BSW_COMPACT_GROUPS_MAX) K = BSW_COMPACT_GROUPS_MAX;
    const int32_t roundNumPairs = ((numPairs + SIMD_WIDTH8 - 1) / SIMD_WIDTH8) * SIMD_WIDTH8;
    for (int32_t ii = numPairs; ii < roundNumPairs; ii++) {   // padding lanes, as the plain wrapper
        pairArray[ii].id = ii; pairArray[ii].len1 = 0; pairArray[ii].len2 = 0;
        pairArray[ii].idr = 0; pairArray[ii].idq = 0; pairArray[ii].h0 = 0;
    }
    const size_t S = (size_t) MAX_SEQ_LEN8 * SIMD_WIDTH8;
    const size_t need = (size_t) K * (sizeof(Bsw8CVec) + 4 * S) + 128;
    if (g_bsw8c_buf.cap < need) {
        if (g_bsw8c_buf.mem) _mm_free(g_bsw8c_buf.mem);
        g_bsw8c_buf.mem = (uint8_t *) _mm_malloc(need, 64);
        if (g_bsw8c_buf.mem == NULL) { fprintf(stderr, "Error! Mem not allocated!!!\n"); exit(EXIT_FAILURE); }
        g_bsw8c_buf.cap = need;
    }
    Bsw8CVec *Vs = (Bsw8CVec *) g_bsw8c_buf.mem;
    uint8_t *slab = g_bsw8c_buf.mem + (size_t) K * sizeof(Bsw8CVec);
    slab = (uint8_t *) (((uintptr_t) slab + 63) & ~(uintptr_t) 63);
    for (int v = 0; v < K; v++) {
        Vs[v].seq1 = slab + (size_t) (4 * v + 0) * S;
        Vs[v].seq2 = slab + (size_t) (4 * v + 1) * S;
        Vs[v].H    = (int8_t *) (slab + (size_t) (4 * v + 2) * S);
        Vs[v].F    = (int8_t *) (slab + (size_t) (4 * v + 3) * S);
    }

    /* ---- constants (as smithWatermanBatchWrapper8 + smithWaterman128_8) ---- */
    const int eb = end_bonus;
    int8_t maxsc = 0;
    if (maxsc < w_match) maxsc = w_match;
    if (maxsc < w_mismatch) maxsc = w_mismatch;
    if (maxsc < w_ambig) maxsc = w_ambig;
    assert(this->zdrop >= 0 && "8-bit banded SW: negative zdrop");
    const int zdrop = this->zdrop;
#ifdef BSW8_ASSERT_ENVELOPE
    const int BYTE_CEIL = 255 - std::max(1, std::max((int) this->w_match, (int) this->w_ambig));
#endif

    __m128i match128     = _mm_set1_epi8(this->w_match);
    __m128i w_ambig_128  = _mm_set1_epi8(this->w_ambig);
    const bool gen_mat = bsw_gen_mat_;
    const BswFreedCell fc = bsw_fc_;
    __m128i frref128  = _mm_set1_epi8(fc.ref);
    __m128i frread128 = _mm_set1_epi8(fc.read);
    __m128i pmat128 = _mm_load_si128((__m128i *)bsw_pmat_bytes_);
#if !BSW8_DIAG_SGN
    __m128i pmat_pos128, pmat_neg128;
    SBT_SPLIT8(pmat128, pmat_pos128, pmat_neg128, _mm_setzero_si128());
#endif
    __m128i amat128 = _mm_load_si128((__m128i *)bsw_amat_bytes_);
    __m128i three128 = _mm_set1_epi8(3);
    // CpG arm (CPG only; see "CpG arm" in bandedSWA.cpp), as smithWaterman128_8
    __m128i cpgref128  = _mm_set1_epi8(this->cpg_ref_code_);
    __m128i cpgread128 = _mm_set1_epi8(this->cpg_read_);
    __m128i cpgval128  = _mm_set1_epi8(this->cpg_val_);
    BSW8_SCORES_NOMIN8();
    __m128i e_del128    = _mm_set1_epi8(this->e_del);
    __m128i oe_del128   = _mm_set1_epi8(this->o_del + this->e_del);
    __m128i e_ins128    = _mm_set1_epi8(this->e_ins);
    __m128i oe_ins128   = _mm_set1_epi8(this->o_ins + this->e_ins);
    const __m128i zero128 = _mm_setzero_si128();
    const __m128i one128  = _mm_set1_epi8(1);
    const __m128i two128  = _mm_set1_epi8(2);
    const __m128i ff128   = _mm_set1_epi8(0xFF);
    /* column -1 deletion seed H_v[i+1] = subs_epu8 chain h0 - o_del - (i+1)*e_del, with the
     * byte-cast o_del / e_del the plain wrapper's set1_epi8 uses: closed form of the chain. */
    const int o_del8 = (uint8_t) (int8_t) this->o_del, e_del8 = (uint8_t) (int8_t) this->e_del;
    const bool zgate_exact = BSW8_ZDROP_GATE_EXACT(this->e_del, this->e_ins);
    const __m128i zgate128 = _mm_set1_epi8((int8_t) (zdrop < 255 ? zdrop : 255));
    /* band-edge write: byte penalties, as the seed row's set1_epi8 / subs_epu8 uses them */
    const int oe_ins8 = (uint8_t) (this->o_ins + this->e_ins), e_ins8 = (uint8_t) this->e_ins;

    /* the exact lane stop (bsw8_exact_stop_neon): the largest cell score any table can add */
    /* eb clamped to [0, 256] for bsw8_exact_stop_neon's int16 arm 2 (-L is any int, and a bare
     * (int16_t) cast wraps): eb < 0 leaves B <= maxScore, which the stop needs anyway, and eb > 255
     * makes the 8-bit maxScore - eb negative, below every B, exactly as the unclamped values do. */
    Bsw8XStop xs = {bsw_exact_stop_enabled() ? 1 : 0, 0, o_del8, e_del8, oe_ins8, e_ins8,
                    eb < 0 ? 0 : (eb > 256 ? 256 : eb)};
    /* arm 2 needs B <= maxScore - eb with B >= the row max, so its candidates have
     * rm <= maxScore - eb: maxScore -sat eb (the byte) is the cut; -L < 0 clamps to 0 (rm <= maxScore anyway). */
    const __m128i eb128 = _mm_set1_epi8((int8_t) (uint8_t) (eb < 0 ? 0 : (eb > 255 ? 255 : eb)));
    {
        int mx = std::max((int) this->w_match, (int) this->w_ambig);
        for (int q = 0; q < 16; q++) mx = std::max(mx, std::max((int) bsw_pmat_bytes_[q], (int) bsw_amat_bytes_[q]));
        if (CPG) mx = std::max(mx, (int) this->cpg_val_);
        xs.maxsc = mx < 0 ? 0 : mx;
        if (xs.maxsc > 127) xs.on = 0;
    }

    uint64_t live[BSW_COMPACT_GROUPS_MAX];
    uint8_t active[BSW_COMPACT_GROUPS_MAX];
    BswMove moves[BSW_COMPACT_GROUPS_MAX * SIMD_WIDTH8];

    auto writeback = [&](Bsw8CVec &V, int l) {
        SeqPair *p = V.pair[l];
        if (!p) return;
        const int xr = V.xrow16[l];
        int sc = V.best_abs[l];
        if (xr != 0 && (int) V.maxScore[l] > sc) sc = V.maxScore[l];
        p->score   = sc;
        p->tle     = xr;
        p->qle     = (xr == 0) ? 0 : ((int) (int8_t) V.y[l] + xr - 1);
        p->max_off = (uint8_t) V.max_off[l];
        p->gscore  = V.gset8[l] ? (int) V.gbest8[l] : -1;
        p->gtle    = V.ierow16[l];
        V.pair[l] = nullptr;
    };

    for (int32_t sb0 = 0; sb0 < roundNumPairs; sb0 += K * SIMD_WIDTH8) {
        const int nv = std::min(K, (int) ((roundNumPairs - sb0) / SIMD_WIDTH8));
        int nrow = 0, ncol = 0;
        compact_counts_.superblocks++;
        for (int q = sb0; q < sb0 + nv * SIMD_WIDTH8; q++) {
            const SeqPair &sp = pairArray[q];
            if (sp.len1 < 0 || sp.len1 >= MAX_SEQ_LEN8)
                err_fatal(__func__, "bandedSWA: ref window length (len1) %d for pair %d is out of range [0, MAX_SEQ_LEN8=%d)", sp.len1, sp.id, MAX_SEQ_LEN8);
            if (sp.len2 < 0 || sp.len2 >= MAX_SEQ_LEN8)
                err_fatal(__func__, "bandedSWA: query length (len2) %d for pair %d is out of range [0, MAX_SEQ_LEN8=%d)", sp.len2, sp.id, MAX_SEQ_LEN8);
            if (nrow < sp.len1) nrow = sp.len1;
            if (ncol < sp.len2) ncol = sp.len2;
        }

        /* ---- pack and seed every group (the plain wrapper's setup, at superblock extents) ---- */
        for (int v = 0; v < nv; v++) {
            Bsw8CVec &V = Vs[v];
            SeqPair *p = pairArray + sb0 + v * SIMD_WIDTH8;
            const uint8_t *seq1p[SIMD_WIDTH8], *seq2p[SIMD_WIDTH8];
            int len1a[SIMD_WIDTH8], len2a[SIMD_WIDTH8];
            int vcol = 0, minq = 10000000;
            for (int l = 0; l < SIMD_WIDTH8; l++) {
                int h0p = p[l].h0; if (h0p < 0) h0p = 0; if (h0p > 255) h0p = 255;
                V.h0[l] = (uint8_t) h0p;
                seq1p[l] = seqBufRef + (int64_t) p[l].idr; len1a[l] = p[l].len1;
                seq2p[l] = seqBufQer + (int64_t) p[l].idq; len2a[l] = p[l].len2;
                if (vcol < p[l].len2) vcol = p[l].len2;
                if (p[l].len2 < minq) minq = p[l].len2;
                const int reach = p[l].len2 * maxsc + eb;
                int max_ins = (int) ((double) (reach - o_ins) / e_ins + 1.0); if (max_ins < 1) max_ins = 1;
                int max_del = (int) ((double) (reach - o_del) / e_del + 1.0); if (max_del < 1) max_del = 1;
                /* the certified probe rung's per-lane band (set_lane_band_slack) */
                int band = (lane_band_slack_ >= 0 && sb0 + v * SIMD_WIDTH8 + l < numPairs)
                         ? bsw_lane_band_counted(w, p[l], lane_band_slack_) : w;
                if (max_ins < band) band = max_ins; if (max_del < band) band = max_del;
                V.myband[l] = (uint8_t) band;
                V.tlenw[l] = p[l].len1; V.qlenw[l] = p[l].len2;
                int ml = p[l].len2 + V.myband[l]; if (ml > p[l].len1) ml = p[l].len1;
                V.mlenw[l] = ml;
                V.best_abs[l] = p[l].h0;
                V.pair[l] = &p[l];
                V.head[l] = 0; V.tail[l] = 127; V.maxend[l] = (uint8_t) -128; V.exit0[l] = 0xFF;
                V.maxScore[l] = V.h0[l]; V.y[l] = 0; V.max_off[l] = 0;
                V.gbest8[l] = 0; V.gset8[l] = 0; V.xrow16[l] = 0; V.ierow16[l] = 0;
            }
            V.nbeg = 0; V.nend = vcol; V.ncol = vcol; V.minq = minq - 1;
            neon_soa_pack16(V.seq1, seq1p, len1a, len1a, nrow + 1, DUMMY1, DUMMY1, false);
            neon_soa_pack16(V.seq2, seq2p, len2a, len2a, ncol + 1, DUMMY2, DUMMY2, true);
            const __m128i h0_128 = _mm_load_si128((const __m128i *) V.h0);
            _mm_store_si128((__m128i *) (V.H + ncol * SIMD_WIDTH8), zero128);
            _mm_store_si128((__m128i *) V.H, h0_128);
            __m128i t = _mm_subs_epu8(h0_128, oe_ins128);
            _mm_store_si128((__m128i *) (V.H + SIMD_WIDTH8), t);
            for (int k = 2; k < ncol; k++) {
                t = _mm_subs_epu8(t, e_ins128);
                _mm_store_si128((__m128i *) (V.H + k * SIMD_WIDTH8), t);
            }
            for (int j = 0; j <= ncol; j++) _mm_store_si128((__m128i *) (V.F + j * SIMD_WIDTH8), zero128);
            active[v] = 1;
        }

        /* ---- one row of one group: the lean row of smithWaterman128_8 ----
         * BSW8C_ROW_INLINE: with the pipelined cell loops (BSW8_SKEW) clang 19 otherwise
         * outlines this lambda, and the pipelined driver then measured 2-3% slower than the
         * plain one on real batches instead of 6% faster. */
        /* the row's cell loops record the narrowing offsets (BSW8_NF_TRACK in bandedSWA.cpp) */
#undef BSW8_NF_TRACK
#define BSW8_NF_TRACK(hs_, fs_, pj_) BSW8_NF_TRACK_ON(hs_, fs_, pj_)
        auto row = [&](Bsw8CVec &V, const int i) BSW8C_ROW_INLINE -> uint32_t {
            int8_t *H_h = V.H, *F = V.F;
            const uint8_t *seq2SoA = V.seq2;
            const int minq = V.minq, vncol = V.ncol;
            __m128i head128     = _mm_load_si128((const __m128i *) V.head);
            __m128i tail128     = _mm_load_si128((const __m128i *) V.tail);
            __m128i maxend128   = _mm_load_si128((const __m128i *) V.maxend);
            __m128i exit0       = _mm_load_si128((const __m128i *) V.exit0);
            __m128i maxScore128 = _mm_load_si128((const __m128i *) V.maxScore);
            __m128i y128        = _mm_load_si128((const __m128i *) V.y);
            __m128i max_off128  = _mm_load_si128((const __m128i *) V.max_off);
            const __m128i myband128 = _mm_load_si128((const __m128i *) V.myband);
            const __m128i h0_128    = _mm_load_si128((const __m128i *) V.h0);
            int j;

            __m128i e11 = zero128;
            __m128i h00, h11, h10;
            __m128i s10 = _mm_load_si128((const __m128i *) (V.seq1 + i * SIMD_WIDTH8));
            int beg = V.nbeg, end = V.nend;
            if (beg < i - w) beg = i - w;
            if (end > i + w + 1) end = i + w + 1;
            if (end > vncol) end = vncol;
            h10 = zero128;
            if (beg == 0) {
                long sub = (long) o_del8 + (long) (i + 1) * e_del8;
                if (sub > 255) sub = 255;
                h10 = _mm_subs_epu8(h0_128, _mm_set1_epi8((char) (uint8_t) sub));
            }
            __m128i j128 = zero128;
            __m128i maxRS1 = zero128;
            __m128i y1_128 = zero128;
            __m128i hqe128 = zero128, qfire128 = zero128;

            int8_t qlen_off_a[SIMD_WIDTH8]   __attribute((aligned(16)));
            int8_t qlen_valid_a[SIMD_WIDTH8] __attribute((aligned(16)));
            int8_t cmpim_a[SIMD_WIDTH8]      __attribute((aligned(16)));
            for (int l = 0; l < SIMD_WIDTH8; l++) {
                int qoff = V.qlenw[l] - i;
                int qoff_sat = qoff;
                if (qoff_sat >  127) qoff_sat =  127;
                if (qoff_sat < -128) qoff_sat = -128;
                qlen_off_a[l]   = (int8_t) qoff_sat;
                qlen_valid_a[l] = (qoff >= -w && qoff <= w + 1) ? (int8_t) 0xFF : 0;
                cmpim_a[l]      = ((i + 1) > V.mlenw[l]) ? (int8_t) 0xFF : 0;
            }
            __m128i qlen_off128   = _mm_load_si128((__m128i *) qlen_off_a);
            __m128i qlen_valid128 = _mm_load_si128((__m128i *) qlen_valid_a);

            __m128i phead128 = head128, ptail128 = tail128;
            head128 = _mm_max_epi8(head128, _mm_sub_epi8(zero128, myband128));
            tail128 = _mm_min_epi8(tail128, _mm_add_epi8(myband128, one128));
            tail128 = _mm_min_epi8(tail128, qlen_off128);
            {   /* band-edge write, as in smithWaterman128_8 */
                __m128i need_ = _mm_and_si128(_mm_cmpeq_epi8(_mm_sub_epi8(tail128, maxend128), two128), exit0);
                if (any_lane_set8(need_)) {
                    int8_t need_a[SIMD_WIDTH8] __attribute((aligned(16)));
                    int8_t me_a[SIMD_WIDTH8]   __attribute((aligned(16)));
                    _mm_store_si128((__m128i *) need_a, need_);
                    _mm_store_si128((__m128i *) me_a, maxend128);
                    for (int l = 0; l < SIMD_WIDTH8; l++) if (need_a[l]) {
                        const int c = i + me_a[l] + 1;
                        H_h[c * SIMD_WIDTH8 + l] = (int8_t) (uint8_t) bsw_seed_row(V.h0[l], oe_ins8, e_ins8, c);
                        F[c * SIMD_WIDTH8 + l] = 0;
                    }
                }
                maxend128 = _mm_max_epi8(maxend128, tail128);
            }
            {   /* trim, counted (BSW8_ROW_LEAN) */
                __m128i cmph = _mm_and_si128(_mm_cmpeq_epi8(head128, phead128), _mm_cmpeq_epi8(tail128, ptail128));
                if (!all_lanes_set8(cmph)) {
                    int trim_hi = i + hmax_epi8(head128);
                    if (trim_hi > end) trim_hi = end;
                    for (int l = beg; l < trim_hi; l++) {
                        __m128i h128 = _mm_load_si128((__m128i *)(H_h + l * SIMD_WIDTH8));
                        __m128i f128 = _mm_load_si128((__m128i *)(F + l * SIMD_WIDTH8));
                        __m128i pj128 = _mm_set1_epi8(l - i);
                        __m128i cmp1 = _mm_or_si128(_mm_cmpgt_epi8(head128, pj128), _mm_cmpgt_epi8(pj128, tail128));
                        h128 = blendv_fullmask8(h128, zero128, cmp1);
                        f128 = blendv_fullmask8(f128, zero128, cmp1);
                        _mm_store_si128((__m128i *)(F + l * SIMD_WIDTH8), f128);
                        _mm_store_si128((__m128i *)(H_h + l * SIMD_WIDTH8), h128);
                    }
                }
            }
            {
                __m128i cmpim = _mm_load_si128((__m128i *) cmpim_a);
                cmpim = _mm_or_si128(cmpim, _mm_cmpeq_epi8(tail128, head128));
                cmpim = _mm_or_si128(cmpim, _mm_cmpgt_epi8(head128, tail128));
                exit0 = blendv_fullmask8(exit0, zero128, cmpim);
            }
            const __m128i qsent128 = bsw8_qsent128(qlen_off128, qlen_valid128, tail128, exit0);

            j128 = _mm_set1_epi8(beg - i);
            __m128i nf_seen128 = zero128, nf_acc128 = zero128;   // see BSW8_NF_TRACK
            __m128i nf_last128 = _mm_set1_epi8(beg - 1 - i);
            int fast_lo = beg, fast_hi = beg;
            if (all_lanes_set8(exit0)) {
                fast_lo = i + hmax_epi8(head128);
                fast_hi = i + hmin_epi8(tail128);
                if (fast_lo < beg) fast_lo = beg;
                if (fast_lo > end) fast_lo = end;
                if (fast_hi < fast_lo) fast_hi = fast_lo;
                if (fast_hi > end) fast_hi = end;
            }
            __m128i hband128, hwid128;
            bsw8_hband128(head128, tail128, &hband128, &hwid128);
            /* the cell loops of smithWaterman128_8, through its own macros */
            if (CPG) {
                __m128i rowcpg;
                BSW_CPG_ROW8_128(s10, rowcpg, cpgref128);
                EXT13_RUN_SPLIT8_128(EXT13_SBT8_CPG);
            } else if (!gen_mat) {
                EXT13_RUN_SPLIT8_128(EXT13_SBT8_XOR);
            } else if (fc.rank1) {
                __m128i rowfreed = _mm_cmpeq_epi8(s10, frref128);
                EXT13_RUN_SPLIT8_128(EXT13_SBT8_RANK1);
            } else {
                EXT13_RUN_SPLIT8_128(EXT13_SBT8_AMAT);
            }
            {
                __m128i cmp1 = _mm_or_si128(_mm_cmpgt_epi8(head128, j128), _mm_cmpgt_epi8(j128, tail128));
                h10 = blendv_fullmask8(h10, zero128, cmp1);
                _mm_store_si128((__m128i *)(H_h + j * SIMD_WIDTH8), h10);
                _mm_store_si128((__m128i *)(F + j * SIMD_WIDTH8), zero128);
                BSW8_NF_END(h10, j128)   // j128 == end - i here
            }

            /* BSW8_GSCORE_NARROW (smithWaterman128_8) folds into these, by name */
            uint8_t *gbest8 = V.gbest8, *gset8 = V.gset8;
            int16_t *ierow16 = V.ierow16;

            __m128i bmaxScore128 = maxScore128;
            __m128i tmp = _mm_cmpeq_epi8(maxRS1, zero128);
            if (vmaxvq_u8(vreinterpretq_u8_m128i(maxRS1)) == 0) {
                /* every lane's row max is zero: the plain kernel folds this row's query-end
                 * capture and leaves the group; every lane is finished. */
                BSW8_GSCORE_NARROW();
                _mm_store_si128((__m128i *) V.exit0, zero128);
                return 0;
            }
            exit0 = blendv_fullmask8(exit0, zero128, tmp);
            __m128i score128 = _mm_max_epu8(maxScore128, maxRS1);
            maxScore128 = blendv_fullmask8(maxScore128, score128, exit0);
            __m128i cmp = _mm_xor_si128(_mm_cmpeq_epi8(maxScore128, bmaxScore128), ff128);
            y128 = blendv_fullmask8(y128, y1_128, cmp);
            {
                __m128i t2 = _mm_abs_epi8(_mm_sub_epi8(y1_128, one128));
                __m128i bmax_off128 = max_off128;
                t2 = _mm_max_epu8(max_off128, t2);
                max_off128 = blendv_fullmask8(bmax_off128, t2, cmp);
            }
            {   /* lean epilogue: xrow16, gscore, gated z-drop */
                const __m128i vip1_16 = _mm_set1_epi16((int16_t) (i + 1));
                __m128i xl = _mm_load_si128((const __m128i *) V.xrow16);
                __m128i xh = _mm_load_si128((const __m128i *) (V.xrow16 + 8));
                xl = blendv_fullmask8(xl, vip1_16, _mm_unpacklo_epi8(cmp, cmp));
                xh = blendv_fullmask8(xh, vip1_16, _mm_unpackhi_epi8(cmp, cmp));
                _mm_store_si128((__m128i *) V.xrow16, xl);
                _mm_store_si128((__m128i *) (V.xrow16 + 8), xh);
                BSW8_GSCORE_NARROW();
                if (zdrop > 0) {
                    const __m128i need_z = _mm_subs_epu8(_mm_subs_epu8(maxScore128, maxRS1), zgate128);
                    if (!zgate_exact || any_lane_set8(need_z)) {
                        int8_t  y1_a[SIMD_WIDTH8]   __attribute((aligned(16)));
                        int8_t  y_a[SIMD_WIDTH8]    __attribute((aligned(16)));
                        int8_t  ms_a[SIMD_WIDTH8]   __attribute((aligned(16)));
                        int8_t  rs_a[SIMD_WIDTH8]   __attribute((aligned(16)));
                        int8_t  exit_a[SIMD_WIDTH8] __attribute((aligned(16)));
                        _mm_store_si128((__m128i *) y1_a, y1_128);
                        _mm_store_si128((__m128i *) y_a, y128);
                        _mm_store_si128((__m128i *) ms_a, maxScore128);
                        _mm_store_si128((__m128i *) rs_a, maxRS1);
                        _mm_store_si128((__m128i *) exit_a, exit0);
                        const __m128i vi   = _mm_set1_epi32(i);
                        const __m128i vip1 = _mm_set1_epi32(i + 1);
                        const __m128i vone = _mm_set1_epi32(1);
                        const __m128i vzd  = _mm_set1_epi32(zdrop);
                        const __m128i vedel = _mm_set1_epi32(this->e_del);
                        const __m128i veins = _mm_set1_epi32(this->e_ins);
                        __m128i die_g[SIMD_WIDTH8 / 4];
                        for (int g = 0; g < SIMD_WIDTH8 / 4; g++) {
                            const int base = g * 4;
                            __m128i msg  = _mm_cvtepu8_epi32(_mm_cvtsi32_si128(*(const int32_t *)(ms_a   + base)));
                            __m128i rsg  = _mm_cvtepu8_epi32(_mm_cvtsi32_si128(*(const int32_t *)(rs_a   + base)));
                            __m128i exitg= _mm_cvtepi8_epi32(_mm_cvtsi32_si128(*(const int32_t *)(exit_a + base)));
                            __m128i y1g  = _mm_cvtepi8_epi32(_mm_cvtsi32_si128(*(const int32_t *)(y1_a   + base)));
                            __m128i yg   = _mm_cvtepi8_epi32(_mm_cvtsi32_si128(*(const int32_t *)(y_a    + base)));
                            __m128i xrg  = _mm_cvtepi16_epi32(_mm_loadl_epi64((const __m128i *)(V.xrow16 + base)));
                            __m128i y1c  = _mm_add_epi32(y1g, vi);
                            __m128i yc   = _mm_add_epi32(yg, _mm_sub_epi32(xrg, vone));
                            yc = _mm_andnot_si128(_mm_cmpeq_epi32(xrg, _mm_setzero_si128()), yc);
                            __m128i tmpi = _mm_sub_epi32(vip1, xrg);
                            __m128i tmpj = _mm_sub_epi32(y1c, yc);
                            __m128i zdelta = _mm_sub_epi32(tmpi, tmpj);
                            __m128i zesel  = blendv_fullmask8(veins, vedel,
                                                 _mm_cmpgt_epi32(zdelta, _mm_setzero_si128()));
                            __m128i dif  = _mm_mullo_epi32(_mm_abs_epi32(zdelta), zesel);
                            __m128i drop = _mm_sub_epi32(msg, rsg);
                            __m128i die  = _mm_cmpgt_epi32(_mm_sub_epi32(drop, dif), vzd);
                            die_g[g] = _mm_and_si128(die, exitg);
                        }
                        __m128i die01 = _mm_packs_epi32(die_g[0], die_g[1]);
                        __m128i die23 = _mm_packs_epi32(die_g[2], die_g[3]);
                        exit0 = _mm_andnot_si128(_mm_packs_epi16(die01, die23), exit0);
                    }
                }
            }
            /* as in smithWaterman128_8: with no band columns maxRS1 stays 0 and the row returned above */
            xassert(beg < end, "lane compaction: empty band reached the narrowing");
            {   /* narrowing (BSW8_ROW_LEAN): first / last nonzero column per lane, recorded by the
                 * cell loops (BSW8_NF_TRACK) */
                const __m128i first128 = _mm_add_epi8(_mm_set1_epi8(end - i), nf_acc128);
                const __m128i last128  = nf_last128;
                if (xs.on) {   /* the exact lane stop: arm 1 candidates have a gscore above the row max,
                                * arm 2 candidates a row max at most maxScore - eb */
                    const uint8x16_t gb = vld1q_u8(gbest8), gs = vld1q_u8(gset8);
                    const uint8x16_t rm = vreinterpretq_u8_m128i(maxRS1);
                    const uint8x16_t ms = vreinterpretq_u8_m128i(maxScore128);
                    /* arm 2 is tested on every fourth row only: its candidates (a row max at least eb
                     * below the max) are most live lanes past their best cell, and the bound costs
                     * more than the rows it saves when tested on all of them. Any subset of rows is
                     * exact (a lane it misses stops later or runs to its end). On other rows the
                     * arm-1 candidates (gs, rm < gb) still reach bsw8_exact_stop_neon, which tests
                     * both arms for them: the x86 drivers test arm 2 on every fourth row only, so the
                     * tiers can stop different clipped lanes (their gscore / gtle no caller reads). */
                    const uint8x16_t a2 = (i & 3) == 3 ? vcleq_u8(rm, vqsubq_u8(ms, vreinterpretq_u8_m128i(eb128)))
                                                       : vdupq_n_u8(0);
                    const uint8x16_t cand = vandq_u8(vreinterpretq_u8_m128i(exit0),
                                                     vorrq_u8(vandq_u8(gs, vcltq_u8(rm, gb)), a2));
                    if (vmaxvq_u8(cand)) {
                        const uint8x16_t stop = bsw8_exact_stop_neon(
                            cand, rm, ms, gb, gs,
                            vreinterpretq_s8_m128i(first128), vreinterpretq_s8_m128i(maxend128),
                            vld1q_u8(V.h0), V.tlenw, V.qlenw, i, xs);
                        exit0 = _mm_andnot_si128(vreinterpretq_m128i_u8(stop), exit0);
                        compact_counts_.xstops += bsw_early_stops(bsw8c_lane_mask(vreinterpretq_m128i_u8(stop)),
                                                                  V.mlenw, i);
                    }
                }
                const int minfirst = hmin_epi8(first128);
                if (minfirst > beg - i) V.nbeg = i + minfirst - 1;
                const int l = i + hmax_epi8(last128);
                V.nend = l + 2 < vncol ? l + 2 : vncol;
                __m128i upd = _mm_andnot_si128(_mm_cmpeq_epi8(first128, _mm_set1_epi8(beg - i)), exit0);
                head128 = blendv_fullmask8(head128, first128, upd);
                upd = _mm_andnot_si128(_mm_cmpeq_epi8(last128, _mm_set1_epi8(end - i)), exit0);
                __m128i index128 = blendv_fullmask8(tail128, last128, upd);
                index128 = _mm_add_epi8(index128, two128);
                tail128 = _mm_min_epi8(index128, qlen_off128);
            }
            maxend128 = _mm_subs_epi8(maxend128, one128);   /* frame shift, saturating */
            head128 = _mm_sub_epi8(head128, one128);
#ifdef BSW8_ASSERT_ENVELOPE   /* debug only: see the byte-ceiling check in smithWaterman128_8 */
            assert(!_mm_movemask_epi8(_mm_cmpeq_epi8(
                       _mm_subs_epu8(_mm_set1_epi8((int8_t) BYTE_CEIL), maxRS1), zero128)) &&
                   "8-bit banded SW: row max hit the byte ceiling (lane compaction)");
#endif
            tail128 = _mm_sub_epi8(tail128, one128);
            _mm_store_si128((__m128i *) V.head, head128);
            _mm_store_si128((__m128i *) V.tail, tail128);
            _mm_store_si128((__m128i *) V.maxend, maxend128);
            _mm_store_si128((__m128i *) V.exit0, exit0);
            _mm_store_si128((__m128i *) V.maxScore, maxScore128);
            _mm_store_si128((__m128i *) V.y, y128);
            _mm_store_si128((__m128i *) V.max_off, max_off128);
            return bsw8c_lane_mask(exit0);
        };
#undef BSW8_NF_TRACK
#define BSW8_NF_TRACK(hs_, fs_, pj_) BSW8_NF_TRACK_OFF(hs_, fs_, pj_)   /* off again */

        /* ---- move live lanes of one group into dead slots of another, between rows (next
         * row r) ----
         * Each moved lane takes its slot with it: the per-lane trackers; its DP row (H, F) and
         * query bytes from its head to the superblock's last column; and its target rows r to
         * tlen - 1. That is everything the lane still reads. From row tlen on it is finished
         * (the mlen exit fires before that row's cells), so the target bytes the slot keeps
         * there from its previous lane are never used for it. Left of a lane's head the kernel
         * needs zero H/F wherever the group range reaches (the trim/store invariant): those
         * cells feed the horizontal carry (h11/e11) into the lane's first in-band column. The
         * slot still holds the previous lane's cells there, so they are cleared from the
         * group's lowest future column (nbeg never decreases except here) up to the head.
         *
         * The k moves of a run share their source and destination groups and touch distinct
         * lanes, so their slot copies go a column at a time for all k lanes: each source column
         * is gathered into the destination lanes with one table lookup and blended in, a few
         * vector operations per column instead of k strided byte copies. Within a column each
         * lane's choice (take the source's byte, clear to 0, or keep) depends only on how the
         * column compares with the lanes' heads and with the cleared range's start, so the
         * columns split into at most k + 1 segments of constant masks; likewise the target
         * rows split at the lanes' target lengths. */
        auto move_run = [&](Bsw8CVec &Sv, Bsw8CVec &D, const BswMove *mv, int k, int r) {
            /* k <= 15 in practice (a destination is an active group, so it has a live lane), and
             * the per-lane arrays below hold up to 16; the breakpoint lists hold k + 1 or k + 2 */
            assert(k >= 1 && k <= SIMD_WIDTH8 && "move_run: a run moves 1 to 16 lanes");
            uint8_t idx_a[16], dl_a[16];   /* idx_a: source lane per destination lane; dl_a: destination lanes */
            int ha_a[16], tl_a[16];
            memset(idx_a, 0xFF, sizeof idx_a);   /* out-of-range index: vqtbl1q_u8 yields 0 */
            for (int q = 0; q < k; q++) {
                const int sl = mv[q].sl, dl = mv[q].dl;
                writeback(D, dl);
                D.head[dl] = Sv.head[sl]; D.tail[dl] = Sv.tail[sl]; D.maxend[dl] = Sv.maxend[sl];
                D.exit0[dl] = Sv.exit0[sl]; D.maxScore[dl] = Sv.maxScore[sl]; D.y[dl] = Sv.y[sl];
                D.max_off[dl] = Sv.max_off[sl]; D.h0[dl] = Sv.h0[sl]; D.myband[dl] = Sv.myband[sl];
                D.gbest8[dl] = Sv.gbest8[sl]; D.gset8[dl] = Sv.gset8[sl];
                D.xrow16[dl] = Sv.xrow16[sl]; D.ierow16[dl] = Sv.ierow16[sl];
                D.qlenw[dl] = Sv.qlenw[sl]; D.mlenw[dl] = Sv.mlenw[sl]; D.tlenw[dl] = Sv.tlenw[sl];
                D.best_abs[dl] = Sv.best_abs[sl]; D.pair[dl] = Sv.pair[sl];
                int ha = r + (int8_t) Sv.head[sl];
                if (ha < 0) ha = 0;
                idx_a[dl] = (uint8_t) sl; dl_a[q] = (uint8_t) dl;
                ha_a[q] = ha; tl_a[q] = Sv.tlenw[sl];
                if (Sv.qlenw[sl] > D.ncol) D.ncol = Sv.qlenw[sl];
                if (Sv.qlenw[sl] - 1 < D.minq) D.minq = Sv.qlenw[sl] - 1;
            }
            if (Sv.nbeg < D.nbeg) D.nbeg = Sv.nbeg;
            if (Sv.nend > D.nend) D.nend = Sv.nend;
            const int cstart = D.nbeg < 0 ? 0 : D.nbeg;   /* the clear runs from here to each head */
            const uint8x16_t idx = vld1q_u8(idx_a);
            /* the mask of the destination lanes of the moves q for which pred(q) holds */
            auto lanes_where = [&](auto pred) {
                uint8_t m[16] = {0};
                for (int q = 0; q < k; q++) if (pred(q)) m[dl_a[q]] = 0xFF;
                return vld1q_u8(m);
            };
            int bp[17], nb = 0;   /* column breakpoints: cstart and every head (k + 1) */
            bp[nb++] = cstart;
            for (int q = 0; q < k; q++) bp[nb++] = ha_a[q];
            std::sort(bp, bp + nb);
            nb = (int) (std::unique(bp, bp + nb) - bp);
            const uint8x16_t moved = lanes_where([](int) { return true; });
            uint8_t *dH = (uint8_t *) D.H, *dF = (uint8_t *) D.F, *dQ = D.seq2;
            const uint8_t *sH = (const uint8_t *) Sv.H, *sF = (const uint8_t *) Sv.F, *sQ = Sv.seq2;
            /* The columns stop at ncol, as the old per-lane copy did; the clear (cstart up to a
             * head) never needs more, since a live lane's head is at most its tail, which is at
             * most its query length, so ha <= D.ncol <= ncol. */
            for (int j = 0; j < nb; j++) {
                const int c0 = bp[j], c1 = (j + 1 < nb) ? bp[j + 1] : ncol + 1;
                if (c0 > ncol) break;
                bool any_take = false;
                for (int q = 0; q < k; q++) any_take |= ha_a[q] <= c0;
                const uint8x16_t take = lanes_where([&](int q) { return ha_a[q] <= c0; });   /* c >= head: the source's byte */
                /* c < head and c >= cstart: cleared; otherwise the destination keeps its byte */
                const uint8x16_t clear = (c0 >= cstart) ? vbicq_u8(moved, take) : vdupq_n_u8(0);
                const uint8x16_t keep = vmvnq_u8(vorrq_u8(take, clear));
                for (int c = c0; c < c1 && c <= ncol; c++) {
                    const size_t o = (size_t) c * SIMD_WIDTH8;
                    const uint8x16_t h = vqtbl1q_u8(vld1q_u8(sH + o), idx);
                    const uint8x16_t f = vqtbl1q_u8(vld1q_u8(sF + o), idx);
                    vst1q_u8(dH + o, vorrq_u8(vandq_u8(h, take), vandq_u8(vld1q_u8(dH + o), keep)));
                    vst1q_u8(dF + o, vorrq_u8(vandq_u8(f, take), vandq_u8(vld1q_u8(dF + o), keep)));
                    if (any_take)   /* the query row is only copied, never cleared */
                        vst1q_u8(dQ + o, vbslq_u8(take, vqtbl1q_u8(vld1q_u8(sQ + o), idx), vld1q_u8(dQ + o)));
                }
            }
            /* target rows r to tlen - 1 of each lane */
            int rp[17], nr = 0;   /* row breakpoints: r and every target length past it (k + 1) */
            rp[nr++] = r;
            for (int q = 0; q < k; q++) if (tl_a[q] > r) rp[nr++] = tl_a[q];
            std::sort(rp, rp + nr);
            nr = (int) (std::unique(rp, rp + nr) - rp);
            uint8_t *d1 = D.seq1; const uint8_t *s1 = Sv.seq1;
            for (int j = 0; j + 1 < nr; j++) {
                const int r0 = rp[j];
                const uint8x16_t take = lanes_where([&](int q) { return tl_a[q] > r0; });
                for (int rr = rp[j]; rr < rp[j + 1]; rr++) {
                    const size_t o = (size_t) rr * SIMD_WIDTH8;
                    vst1q_u8(d1 + o, vbslq_u8(take, vqtbl1q_u8(vld1q_u8(s1 + o), idx), vld1q_u8(d1 + o)));
                }
            }
            for (int q = 0; q < k; q++) { Sv.pair[mv[q].sl] = nullptr; Sv.exit0[mv[q].sl] = 0; }
        };

        /* ---- row lockstep over the superblock ---- */
        int prev_live = -1;
        for (int i = 0; i < nrow; i++) {
            int total = 0, nact = 0;
            for (int v = 0; v < nv; v++) {
                if (!active[v]) { live[v] = 0; continue; }
                live[v] = row(Vs[v], i);
                total += __builtin_popcountll(live[v]);
                if (live[v]) nact++; else active[v] = 0;
            }
            if (nact == 0) break;
            if (nv > 1 && total != prev_live && nact > (total + SIMD_WIDTH8 - 1) / SIMD_WIDTH8) {
                const int nm = bsw_compact_plan(live, active, nv, SIMD_WIDTH8, moves);
                /* in plan order, a run of moves with one source and one destination group at a
                 * time (a later run may move lanes out of an earlier run's destination) */
                for (int k0 = 0; k0 < nm;) {
                    int k1 = k0 + 1;
                    while (k1 < nm && moves[k1].sv == moves[k0].sv && moves[k1].dv == moves[k0].dv) k1++;
                    move_run(Vs[moves[k0].sv], Vs[moves[k0].dv], moves + k0, k1 - k0, i + 1);
                    k0 = k1;
                }
                int nleft = 0;
                for (int v = 0; v < nv; v++) nleft += active[v];
                compact_counts_.moves += (uint64_t) nm;
                compact_counts_.retired += (uint64_t) (nact - nleft);
            }
            prev_live = total;
        }
        for (int v = 0; v < nv; v++)
            for (int l = 0; l < SIMD_WIDTH8; l++) writeback(Vs[v], l);
    }
}

#endif  /* __aarch64__ */
