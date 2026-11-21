/* bandedSWA_compact256.inc -- same-row lane compaction for the AVX2 8-bit extension kernel.
 * Included from bandedSWA.cpp right after smithWaterman256_8 (avx2 tier only). The driver is
 * bandedSWA_compact512.inc's, on 32-lane groups: superblocks of K groups in row lockstep,
 * bsw_compact_plan() after a row in which lanes finished, moved lanes copied slot to slot in the
 * absolute column frame, the receiving slot cleared left of the lane's head over the group range.
 * The row body is smithWaterman256_8's (its cell loops through the same EXT13_CELL8_256_*
 * macros) with its persistent vectors kept in a per-group struct.
 *
 * Any change to the row body here must be mirrored in smithWaterman256_8 (and vice versa);
 * test/unit/test_bandedswa_compact.cpp compares the two field by field, as the callers read
 * gscore / gtle where the exact lane stop may have moved them (bwa_tests::same_result). */
#if ((!__AVX512BW__) && (__AVX2__))

#include <algorithm>

#include "bsw_compact.h"

static_assert(SIMD_WIDTH8 == 32, "bandedSWA_compact256.inc: Bsw8CVec256 holds 32 lanes");

namespace {
struct alignas(32) Bsw8CVec256 {
    uint8_t head[SIMD_WIDTH8], tail[SIMD_WIDTH8], maxend[SIMD_WIDTH8], exit0[SIMD_WIDTH8],
            maxScore[SIMD_WIDTH8], y[SIMD_WIDTH8], max_off[SIMD_WIDTH8], h0[SIMD_WIDTH8], myband[SIMD_WIDTH8];
    uint8_t gbest8[SIMD_WIDTH8], gset8[SIMD_WIDTH8];     /* gscore byte, and 0xFF where it is set (-1 otherwise) */
    int16_t xrow16[SIMD_WIDTH8], ierow16[SIMD_WIDTH8];   /* best row and best-gscore row (rows < MAX_SEQ_LEN8) */
    int32_t h0_raw[SIMD_WIDTH8], qlenw[SIMD_WIDTH8], mlenw[SIMD_WIDTH8], tlenw[SIMD_WIDTH8];
    SeqPair *pair[SIMD_WIDTH8];
    int nbeg, nend, ncol, minq;
    int wg;   /* the group's band: w, or its widest band need under set_lane_band_slack */
    uint8_t *seq1, *seq2;
    int8_t *H, *F;
};
struct Bsw8CBuf256 {
    uint8_t *mem = nullptr; size_t cap = 0;
    ~Bsw8CBuf256() { if (mem) _mm_free(mem); }
};
}  // namespace
/* Per-thread scratch, grown on demand and kept until thread exit (see bandedSWA_compact512.inc). */
static thread_local Bsw8CBuf256 g_bsw8c_buf256;

/* The lean 8-bit row on AVX2 (the NEON BSW8_ROW_LEAN row and the AVX-512BW port's; every result
 * field is unchanged, each piece below says why):
 *   - the band-trim loop runs a precomputed trip count, i + max(head) - beg (see the row);
 *   - the per-row epilogue keeps xrow / ierow as int16 and gscore as a byte plus a "set" mask,
 *     updated without branches on every row; only z-drop stays wide, behind a gate (drop >
 *     min(zdrop, 255) in some live lane) that is exact while BSW8_ZDROP_GATE_EXACT holds.
 * Horizontal signed-byte max / min over the 32 lanes: identical to a scalar loop over them. */
static inline int bsw8_hmax_epi8_256(__m256i v)
{
    __m128i x = _mm_max_epi8(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
    x = _mm_max_epi8(x, _mm_srli_si128(x, 8));
    x = _mm_max_epi8(x, _mm_srli_si128(x, 4));
    x = _mm_max_epi8(x, _mm_srli_si128(x, 2));
    x = _mm_max_epi8(x, _mm_srli_si128(x, 1));
    return (int8_t) _mm_cvtsi128_si32(x);
}
static inline int bsw8_hmin_epi8_256(__m256i v)
{
    __m128i x = _mm_min_epi8(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
    x = _mm_min_epi8(x, _mm_srli_si128(x, 8));
    x = _mm_min_epi8(x, _mm_srli_si128(x, 4));
    x = _mm_min_epi8(x, _mm_srli_si128(x, 2));
    x = _mm_min_epi8(x, _mm_srli_si128(x, 1));
    return (int8_t) _mm_cvtsi128_si32(x);
}
/* The query-end (gscore) fold on the narrow side channels. The wide form took hqe / i+1 where
 * qfire and hqe >= gbest_abs, with gbest_abs = -1 while unset; hqe is an unsigned score byte, so
 * that is "always" where unset and an unsigned byte compare where set. ierow16 takes ip1 on the
 * same lanes (its two 16-lane halves get the byte mask sign-extended to 16 bits). */
static inline void bsw8_gscore_narrow256(Bsw8CVec256 &V, __m256i hqe, __m256i qfire, int ip1)
{
    __m256i gb = _mm256_load_si256((const __m256i *) V.gbest8);
    const __m256i gs = _mm256_load_si256((const __m256i *) V.gset8);
    const __m256i ge = _mm256_cmpeq_epi8(_mm256_max_epu8(hqe, gb), hqe);   /* hqe >= gb, unsigned */
    const __m256i gm = _mm256_and_si256(qfire, _mm256_or_si256(_mm256_xor_si256(gs, _mm256_set1_epi8(-1)), ge));
    if (_mm256_testz_si256(gm, gm)) return;
    gb = _mm256_blendv_epi8(gb, hqe, gm);
    _mm256_store_si256((__m256i *) V.gbest8, gb);
    _mm256_store_si256((__m256i *) V.gset8, _mm256_or_si256(gs, gm));
    const __m256i v16 = _mm256_set1_epi16((int16_t) ip1);
    __m256i il = _mm256_load_si256((const __m256i *) V.ierow16);
    __m256i ih = _mm256_load_si256((const __m256i *) (V.ierow16 + 16));
    il = _mm256_blendv_epi8(il, v16, _mm256_cvtepi8_epi16(_mm256_castsi256_si128(gm)));
    ih = _mm256_blendv_epi8(ih, v16, _mm256_cvtepi8_epi16(_mm256_extracti128_si256(gm, 1)));
    _mm256_store_si256((__m256i *) V.ierow16, il);
    _mm256_store_si256((__m256i *) (V.ierow16 + 16), ih);
}
/* Lean z-drop, on rows where the gate is open: the wide epilogue's int32 arithmetic, with xrow read
 * from the int16 halves xl / xh (already holding this row's update). Returns exit0 with the dying
 * live lanes cleared. */
static inline __m256i bsw8_zdrop_wide256(__m256i exit0, __m256i y1_256, __m256i y256, __m256i maxScore256,
                                         __m256i maxRS1, __m256i xl, __m256i xh, int i, int zdrop,
                                         int e_del, int e_ins)
{
    int8_t  y1_a[SIMD_WIDTH8] __attribute((aligned(32)));
    int8_t  y_a[SIMD_WIDTH8]  __attribute((aligned(32)));
    uint8_t ms_a[SIMD_WIDTH8] __attribute((aligned(32)));
    uint8_t rs_a[SIMD_WIDTH8] __attribute((aligned(32)));
    int8_t  ex_a[SIMD_WIDTH8] __attribute((aligned(32)));
    int16_t xr_a[SIMD_WIDTH8] __attribute((aligned(32)));
    _mm256_store_si256((__m256i *) y1_a, y1_256);
    _mm256_store_si256((__m256i *) y_a, y256);
    _mm256_store_si256((__m256i *) ms_a, maxScore256);
    _mm256_store_si256((__m256i *) rs_a, maxRS1);
    _mm256_store_si256((__m256i *) ex_a, exit0);
    _mm256_store_si256((__m256i *) xr_a, xl);
    _mm256_store_si256((__m256i *) (xr_a + 16), xh);
    const __m256i vi = _mm256_set1_epi32(i), vip1 = _mm256_set1_epi32(i + 1), vone = _mm256_set1_epi32(1);
    const __m256i vzd = _mm256_set1_epi32(zdrop), vedel = _mm256_set1_epi32(e_del), veins = _mm256_set1_epi32(e_ins);
    for (int g = 0; g < SIMD_WIDTH8 / 8; g++) {
        const int base = g * 8;
        __m256i msg  = _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i *)(ms_a + base)));
        __m256i rsg  = _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i *)(rs_a + base)));
        __m256i exitg= _mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(ex_a + base)));
        __m256i y1g  = _mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(y1_a + base)));
        __m256i yg   = _mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(y_a  + base)));
        __m256i xrg  = _mm256_cvtepi16_epi32(_mm_load_si128((const __m128i *)(xr_a + base)));
        __m256i y1c  = _mm256_add_epi32(y1g, vi);
        __m256i yc   = _mm256_add_epi32(yg, _mm256_sub_epi32(xrg, vone));
        yc = _mm256_andnot_si256(_mm256_cmpeq_epi32(xrg, _mm256_setzero_si256()), yc);
        __m256i tmpi = _mm256_sub_epi32(vip1, xrg);
        __m256i tmpj = _mm256_sub_epi32(y1c, yc);
        __m256i zdelta = _mm256_sub_epi32(tmpi, tmpj);
        __m256i zesel  = _mm256_blendv_epi8(veins, vedel, _mm256_cmpgt_epi32(zdelta, _mm256_setzero_si256()));
        __m256i dif  = _mm256_mullo_epi32(_mm256_abs_epi32(zdelta), zesel);
        __m256i drop = _mm256_sub_epi32(msg, rsg);
        __m256i die  = _mm256_and_si256(_mm256_cmpgt_epi32(_mm256_sub_epi32(drop, dif), vzd), exitg);
        __m128i d16 = _mm_packs_epi32(_mm256_castsi256_si128(die), _mm256_extracti128_si256(die, 1));
        __m128i d8  = _mm_packs_epi16(d16, d16);
        __m128i ex  = _mm_loadl_epi64((const __m128i *)(ex_a + base));
        _mm_storel_epi64((__m128i *)(ex_a + base), _mm_andnot_si128(d8, ex));
    }
    return _mm256_load_si256((const __m256i *) ex_a);
}

template <bool CPG, bool SHARE_OE>
void BandedPairWiseSW::smithWatermanBatchWrapper8Compact(SeqPair *pairArray,
                                                         uint8_t *seqBufRef,
                                                         uint8_t *seqBufQer,
                                                         int32_t numPairs,
                                                         int32_t w,
                                                         int K,
                                                         bool counted)
{
    if (K < 1) K = 1;
    if (K > BSW_COMPACT_GROUPS_MAX) K = BSW_COMPACT_GROUPS_MAX;
    const int32_t roundNumPairs = ((numPairs + SIMD_WIDTH8 - 1) / SIMD_WIDTH8) * SIMD_WIDTH8;
    for (int32_t ii = numPairs; ii < roundNumPairs; ii++) {   // padding lanes, as the plain wrapper
        pairArray[ii].id = ii; pairArray[ii].len1 = 0; pairArray[ii].len2 = 0;
        pairArray[ii].idr = 0; pairArray[ii].idq = 0; pairArray[ii].h0 = 0;
    }
    const size_t S = (size_t) MAX_SEQ_LEN8 * SIMD_WIDTH8;
    const size_t need = (size_t) K * (sizeof(Bsw8CVec256) + 4 * S) + S + 128;   // + one shared sbt_buf
    if (g_bsw8c_buf256.cap < need) {
        if (g_bsw8c_buf256.mem) _mm_free(g_bsw8c_buf256.mem);
        g_bsw8c_buf256.mem = (uint8_t *) _mm_malloc(need, 64);
        if (g_bsw8c_buf256.mem == NULL) { fprintf(stderr, "Error! Mem not allocated!!!\n"); exit(EXIT_FAILURE); }
        g_bsw8c_buf256.cap = need;
    }
    Bsw8CVec256 *Vs = (Bsw8CVec256 *) g_bsw8c_buf256.mem;
    uint8_t *slab = g_bsw8c_buf256.mem + (size_t) K * sizeof(Bsw8CVec256);
    slab = (uint8_t *) (((uintptr_t) slab + 63) & ~(uintptr_t) 63);
    for (int v = 0; v < K; v++) {
        Vs[v].seq1 = slab + (size_t) (4 * v + 0) * S;
        Vs[v].seq2 = slab + (size_t) (4 * v + 1) * S;
        Vs[v].H    = (int8_t *) (slab + (size_t) (4 * v + 2) * S);
        Vs[v].F    = (int8_t *) (slab + (size_t) (4 * v + 3) * S);
    }
    int8_t *sbt_buf = (int8_t *) (slab + (size_t) (4 * K) * S);   // per-row score pre-pass scratch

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

    /* the constants of smithWaterman256_8, under the names its cell macros use */
    __m256i match256     = _mm256_set1_epi8(this->w_match);
    __m256i w_ambig_256  = _mm256_set1_epi8(this->w_ambig);
    __m128i pmat128 = _mm_load_si128((__m128i *)bsw_pmat_bytes_);
    __m256i pmat256 = _mm256_broadcastsi128_si256(pmat128);
    const bool gen_mat = bsw_gen_mat_;
    const BswFreedCell fc = bsw_fc_;
    __m256i frref256  = _mm256_set1_epi8(fc.ref);
    __m256i frread256 = _mm256_set1_epi8(fc.read);
    __m256i amat256 = _mm256_broadcastsi128_si256(_mm_load_si128((__m128i *)bsw_amat_bytes_));
    __m256i three256_8 = _mm256_set1_epi8(3);
    // CpG arm (CPG only; see "CpG arm" in bandedSWA.cpp), as smithWaterman256_8
    __m256i cpgref256  = _mm256_set1_epi8(this->cpg_ref_code_);
    __m256i cpgread256 = _mm256_set1_epi8(this->cpg_read_);
    __m256i cpgval256  = _mm256_set1_epi8(this->cpg_val_);
    __m256i e_del256    = _mm256_set1_epi8(this->e_del);
    __m256i oe_del256   = _mm256_set1_epi8(this->o_del + this->e_del);
    __m256i e_ins256    = _mm256_set1_epi8(this->e_ins);
    __m256i oe_ins256   = _mm256_set1_epi8(this->o_ins + this->e_ins);
    const __m256i zero256 = _mm256_setzero_si256();
    const __m256i one256  = _mm256_set1_epi8(1);
    const __m256i two256  = _mm256_set1_epi8(2);
    const __m256i ff256   = _mm256_set1_epi8(0xFF);
    /* lean z-drop gate threshold byte: drop <= 255, so for zdrop >= 255 no lane can die */
    const __m256i zgate256 = _mm256_set1_epi8((int8_t) (zdrop < 255 ? zdrop : 255));
    const __m256i nf_none256 = _mm256_set1_epi8(127);   /* a zero column's stand-in in the first-offset min */
    /* the epilogue skip below is exact only for gap extends inside this bound */
    const bool zgate_exact = BSW8_ZDROP_GATE_EXACT(this->e_del, this->e_ins);
    const uint32_t dmask = 0xFFFFFFFFu;
    const int o_del8 = (uint8_t) (int8_t) this->o_del, e_del8 = (uint8_t) (int8_t) this->e_del;
    /* band-edge write: byte penalties, as the seed row's set1_epi8 / subs_epu8 uses them */
    const int oe_ins8 = (uint8_t) (this->o_ins + this->e_ins), e_ins8 = (uint8_t) this->e_ins;

    /* The exact lane stop (see bsw8_exact_stop_neon in bandedSWA_compact.inc for the bound): the
     * largest cell score any of the kernel's tables can add. */
    bool xs_on = bsw_exact_stop_enabled();
    int xmaxsc = std::max((int) this->w_match, (int) this->w_ambig);
    for (int q = 0; q < 16; q++) xmaxsc = std::max(xmaxsc, std::max((int) bsw_pmat_bytes_[q], (int) bsw_amat_bytes_[q]));
    if (CPG) xmaxsc = std::max(xmaxsc, (int) this->cpg_val_);
    if (xmaxsc < 0) xmaxsc = 0;
    if (xmaxsc > 127) xs_on = false;

    uint64_t live[BSW_COMPACT_GROUPS_MAX];
    uint8_t active[BSW_COMPACT_GROUPS_MAX];
    BswMove moves[BSW_COMPACT_GROUPS_MAX * SIMD_WIDTH8];

    auto writeback = [&](Bsw8CVec256 &V, int l) {
        SeqPair *p = V.pair[l];
        if (!p) return;
        /* The lean row (see the row below): the score is max(raw h0, maxScore) once a row improved the
         * max, exactly the old best_abs (the max only moves on such rows), and gscore is -1 while
         * unset. */
        const int xr = V.xrow16[l];
        int sc = V.h0_raw[l];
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
        if (counted) compact_counts_.superblocks++;
        for (int q = sb0; q < sb0 + nv * SIMD_WIDTH8; q++) {
            const SeqPair &sp = pairArray[q];
            if (sp.len1 < 0 || sp.len1 >= MAX_SEQ_LEN8)
                err_fatal(__func__, "bandedSWA: ref window length (len1) %d for pair %d is out of range [0, MAX_SEQ_LEN8=%d)", sp.len1, sp.id, MAX_SEQ_LEN8);
            if (sp.len2 < 0 || sp.len2 >= MAX_SEQ_LEN8)
                err_fatal(__func__, "bandedSWA: query length (len2) %d for pair %d is out of range [0, MAX_SEQ_LEN8=%d)", sp.len2, sp.id, MAX_SEQ_LEN8);
            if (nrow < sp.len1) nrow = sp.len1;
            if (ncol < sp.len2) ncol = sp.len2;
        }
        for (int v = 0; v < nv; v++) {
            Bsw8CVec256 &V = Vs[v];
            SeqPair *p = pairArray + sb0 + v * SIMD_WIDTH8;
            const uint8_t *seq1p[SIMD_WIDTH8], *seq2p[SIMD_WIDTH8];
            int len1a[SIMD_WIDTH8], len2a[SIMD_WIDTH8];
            int vcol = 0, minq = 10000000;
            /* The certified probe rung's band needs (set_lane_band_slack): this group runs at its
             * widest pair's need, as the batch wrappers' groups do (bsw_group_band). A lane moved
             * in later keeps the band it started with (move_lane). */
            const int wg = lane_band_slack_ >= 0
                         ? bsw_group_band(w, p, std::min(SIMD_WIDTH8, numPairs - (sb0 + v * SIMD_WIDTH8)), lane_band_slack_)
                         : w;
            V.wg = wg;
            for (int l = 0; l < SIMD_WIDTH8; l++) {
                int h0p = p[l].h0; if (h0p < 0) h0p = 0; if (h0p > 255) h0p = 255;
                V.h0[l] = (uint8_t) h0p;
                seq1p[l] = seqBufRef + (int64_t) p[l].idr; len1a[l] = p[l].len1;
                seq2p[l] = seqBufQer + (int64_t) p[l].idq; len2a[l] = p[l].len2;
                if (vcol < p[l].len2) vcol = p[l].len2;
                if (p[l].len2 < minq) minq = p[l].len2;
                /* the plain wrapper's per-lane band clamp, on len2 * max_sc */
                const int reach = p[l].len2 * maxsc + eb;
                int max_ins = (int) ((double) (reach - o_ins) / e_ins + 1.0); if (max_ins < 1) max_ins = 1;
                int max_del = (int) ((double) (reach - o_del) / e_del + 1.0); if (max_del < 1) max_del = 1;
                int band = wg;
                if (max_ins < band) band = max_ins; if (max_del < band) band = max_del;
                V.myband[l] = (uint8_t) band;
                V.tlenw[l] = p[l].len1; V.qlenw[l] = p[l].len2;
                int ml = p[l].len2 + V.myband[l]; if (ml > p[l].len1) ml = p[l].len1;
                V.mlenw[l] = ml;
                V.xrow16[l] = 0; V.ierow16[l] = 0; V.h0_raw[l] = p[l].h0; V.gbest8[l] = 0; V.gset8[l] = 0;
                V.pair[l] = &p[l];
                V.head[l] = 0; V.tail[l] = 127; V.maxend[l] = (uint8_t) -128; V.exit0[l] = 0xFF;
                V.maxScore[l] = V.h0[l]; V.y[l] = 0; V.max_off[l] = 0;
            }
            V.nbeg = 0; V.nend = vcol; V.ncol = vcol; V.minq = minq - 1;
            x86_soa_pack<SIMD_WIDTH8>(V.seq1, seq1p, len1a, len1a, nrow + 1, DUMMY1, DUMMY1, false, AMBIG, 8);
            x86_soa_pack<SIMD_WIDTH8>(V.seq2, seq2p, len2a, len2a, ncol + 1, DUMMY2, DUMMY2, true, AMBIG, 8);
            /* the h0-prefix insertion seed row, as the plain wrapper's H1 */
            const __m256i h0_256 = _mm256_load_si256((const __m256i *) V.h0);
            _mm256_store_si256((__m256i *) (V.H + ncol * SIMD_WIDTH8), zero256);
            _mm256_store_si256((__m256i *) V.H, h0_256);
            __m256i t = _mm256_subs_epu8(h0_256, oe_ins256);
            _mm256_store_si256((__m256i *) (V.H + SIMD_WIDTH8), t);
            for (int k = 2; k < ncol; k++) {
                t = _mm256_subs_epu8(t, e_ins256);
                _mm256_store_si256((__m256i *) (V.H + k * SIMD_WIDTH8), t);
            }
            for (int j = 0; j <= ncol; j++) _mm256_store_si256((__m256i *) (V.F + j * SIMD_WIDTH8), zero256);
            active[v] = 1;
        }

        /* ---- one row of one group: the row of smithWaterman256_8 ---- */
        auto row = [&](Bsw8CVec256 &V, const int i) -> uint64_t {
            int8_t *H_h = V.H, *F = V.F;
            const uint8_t *seq2SoA = V.seq2;
            const int wr = V.wg;   /* the group's band: every lane's myband is at most this */
            const int minq = V.minq, vncol = V.ncol;
            __m256i head256     = _mm256_load_si256((const __m256i *) V.head);
            __m256i tail256     = _mm256_load_si256((const __m256i *) V.tail);
            __m256i maxend256   = _mm256_load_si256((const __m256i *) V.maxend);
            __m256i exit0       = _mm256_load_si256((const __m256i *) V.exit0);
            __m256i maxScore256 = _mm256_load_si256((const __m256i *) V.maxScore);
            __m256i y256        = _mm256_load_si256((const __m256i *) V.y);
            __m256i max_off256  = _mm256_load_si256((const __m256i *) V.max_off);
            const __m256i myband256 = _mm256_load_si256((const __m256i *) V.myband);
            const __m256i h0_256    = _mm256_load_si256((const __m256i *) V.h0);
            int j;

            __m256i e11 = zero256;
            __m256i h00, h11, h10;
            __m256i s10 = _mm256_load_si256((const __m256i *) (V.seq1 + i * SIMD_WIDTH8));
            int beg = V.nbeg, end = V.nend;
            if (beg < i - wr) beg = i - wr;
            if (end > i + wr + 1) end = i + wr + 1;
            if (end > vncol) end = vncol;
            /* column -1: the h0-prefix deletion seed the plain wrapper keeps in H2 */
            h10 = zero256;
            if (beg == 0) {
                long sub = (long) o_del8 + (long) (i + 1) * e_del8;
                if (sub > 255) sub = 255;
                h10 = _mm256_subs_epu8(h0_256, _mm256_set1_epi8((char) (uint8_t) sub));
            }
            __m256i j256 = zero256;
            __m256i maxRS1 = zero256;
            __m256i y1_256 = zero256;
            __m256i hqe256 = zero256, qfire256 = zero256;

            __m256i qlen_off256, qlen_valid256, cmpim_len256;
            bsw8_row_lanes256(V.qlenw, V.mlenw, i, wr, qlen_off256, qlen_valid256, cmpim_len256);

            __m256i phead256 = head256, ptail256 = tail256;
            head256 = _mm256_max_epi8(head256, _mm256_sub_epi8(zero256, myband256));
            tail256 = _mm256_min_epi8(tail256, _mm256_add_epi8(myband256, one256));
            tail256 = _mm256_min_epi8(tail256, qlen_off256);
            {   /* band-edge write, as in smithWaterman256_8 */
                __m256i need_ = _mm256_and_si256(_mm256_cmpeq_epi8(_mm256_sub_epi8(tail256, maxend256), two256), exit0);
                uint32_t nm_ = (uint32_t) _mm256_movemask_epi8(need_);
                if (nm_) {
                    int8_t me_a[SIMD_WIDTH8] __attribute((aligned(32)));
                    _mm256_store_si256((__m256i *) me_a, maxend256);
                    while (nm_) { const int l = __builtin_ctz(nm_); nm_ &= nm_ - 1;
                        const int c = i + me_a[l] + 1;
                        H_h[c * SIMD_WIDTH8 + l] = (int8_t) (uint8_t) bsw_seed_row(V.h0[l], oe_ins8, e_ins8, c);
                        F[c * SIMD_WIDTH8 + l] = 0; }
                }
                maxend256 = _mm256_max_epi8(maxend256, tail256);
            }
            {   /* trim, counted (the lean row): the original loop broke at the first column where no
                 * lane has head > pj; pj = l - i grows with l and head is fixed for the row, so that
                 * column is i + max(head), and the loop runs [beg, min(end, i + max(head))) with no
                 * per-column reduction or branch. Same columns, same writes. */
                __m256i cmph = _mm256_and_si256(_mm256_cmpeq_epi8(head256, phead256), _mm256_cmpeq_epi8(tail256, ptail256));
                const uint32_t cmp_ht = (uint32_t) _mm256_movemask_epi8(cmph);
                int trim_hi = beg;
                if (cmp_ht != dmask) { trim_hi = i + bsw8_hmax_epi8_256(head256); if (trim_hi > end) trim_hi = end; }
                for (int l = beg; l < trim_hi; l++) {
                    __m256i h256 = _mm256_load_si256((__m256i *)(H_h + l * SIMD_WIDTH8));
                    __m256i f256 = _mm256_load_si256((__m256i *)(F + l * SIMD_WIDTH8));
                    __m256i pj256 = _mm256_set1_epi8(l - i);
                    __m256i cmp1 = _mm256_or_si256(_mm256_cmpgt_epi8(head256, pj256), _mm256_cmpgt_epi8(pj256, tail256));
                    h256 = _mm256_andnot_si256(cmp1, h256);
                    f256 = _mm256_andnot_si256(cmp1, f256);
                    _mm256_store_si256((__m256i *)(F + l * SIMD_WIDTH8), f256);
                    _mm256_store_si256((__m256i *)(H_h + l * SIMD_WIDTH8), h256);
                }
            }
            {
                __m256i cmpim = cmpim_len256;
                cmpim = _mm256_or_si256(cmpim, _mm256_cmpeq_epi8(tail256, head256));
                cmpim = _mm256_or_si256(cmpim, _mm256_cmpgt_epi8(head256, tail256));
                exit0 = _mm256_andnot_si256(cmpim, exit0);
            }
            const __m256i qsent256 = bsw8_qsent256(qlen_off256, qlen_valid256, tail256, exit0);
            if (CPG) {
                // CpG arm (see "CpG arm"): the row split, then the per-cell score
                __m256i rowcpg;
                BSW_CPG_ROW8_256(s10, rowcpg, cpgref256);
                for (int jp = beg; jp < end; jp++) {
                    __m256i s2 = _mm256_load_si256((__m256i *)(seq2SoA + jp * SIMD_WIDTH8));
                    __m256i sbt11;
                    SBT_PREPASS8_RANK1(s10, s2, rowcpg, sbt11, pmat256, cpgval256, cpgread256);
                    _mm256_store_si256((__m256i *)(sbt_buf + jp * SIMD_WIDTH8), sbt11);
                }
            } else if (!gen_mat) {
                for (int jp = beg; jp < end; jp++) {
                    __m256i s2 = _mm256_load_si256((__m256i *)(seq2SoA + jp * SIMD_WIDTH8));
                    __m256i sbt11;
                    SBT_PREPASS8_XOR(s10, s2, sbt11, pmat256);
                    _mm256_store_si256((__m256i *)(sbt_buf + jp * SIMD_WIDTH8), sbt11);
                }
            } else if (fc.rank1) {
                __m256i rowfreed = _mm256_cmpeq_epi8(s10, frref256);
                for (int jp = beg; jp < end; jp++) {
                    __m256i s2 = _mm256_load_si256((__m256i *)(seq2SoA + jp * SIMD_WIDTH8));
                    __m256i sbt11;
                    SBT_PREPASS8_RANK1(s10, s2, rowfreed, sbt11, pmat256, match256, frread256);
                    _mm256_store_si256((__m256i *)(sbt_buf + jp * SIMD_WIDTH8), sbt11);
                }
            } else {
                for (int jp = beg; jp < end; jp++) {
                    __m256i s2 = _mm256_load_si256((__m256i *)(seq2SoA + jp * SIMD_WIDTH8));
                    __m256i sbt11;
                    SBT_PREPASS8_AMAT(s10, s2, sbt11, amat256, w_ambig_256, three256_8);
                    _mm256_store_si256((__m256i *)(sbt_buf + jp * SIMD_WIDTH8), sbt11);
                }
            }
            int fast_lo = beg, fast_hi = beg;
            if (_mm256_movemask_epi8(exit0) == -1) {
                const int maxhead = bsw8_hmax_epi8_256(head256);
                const int mintail = bsw8_hmin_epi8_256(tail256);
                fast_lo = i + maxhead; if (fast_lo < beg) fast_lo = beg; if (fast_lo > end) fast_lo = end;
                fast_hi = i + mintail; if (fast_hi < fast_lo) fast_hi = fast_lo; if (fast_hi > end) fast_hi = end;
            }
            j256 = _mm256_set1_epi8(beg - i);
            /* The lean row's narrowing fold: every column of [beg, end) stores its F and H exactly
             * once, in the cell bodies, the column end stores the masked carry and F = 0 after
             * them, and nothing writes F or H between the cell loops and the narrowing. So the
             * cell bodies record, per lane, the offsets of the first and the last column whose
             * stored F or H is nonzero, and the four narrowing scans become functions of those two
             * offsets. nf_first starts at end - i (the scans' "none") and takes a signed min with
             * pj where nonzero; nf_last starts at beg - 1 - i ("none") and takes pj where nonzero.
             * Columns run in increasing j, so the min is the first nonzero offset and the latest
             * store the last. All offsets lie in [-w-1, w+1] (w <= BSW8_MAX_W), so int8 holds them. */
            __m256i nf_first256 = _mm256_set1_epi8(end - i);
            __m256i nf_last256  = _mm256_set1_epi8(beg - 1 - i);
#undef BSW8_NF_TRACK256
#define BSW8_NF_TRACK256(hs_, fs_, pj_)                                                         \
            {                                                                                   \
                const __m256i z_ = _mm256_cmpeq_epi8(_mm256_or_si256((fs_), (hs_)), zero256);  \
                nf_first256 = _mm256_min_epi8(nf_first256, _mm256_blendv_epi8((pj_), nf_none256, z_)); \
                nf_last256  = _mm256_blendv_epi8((pj_), nf_last256, z_);                        \
            }
            /* the cell loops of smithWaterman256_8, through its own macros */
            EXT13_RUN8_256(beg, fast_lo, EXT13_CELL8_256_MASKED)
            EXT13_RUN8_256(fast_lo, fast_hi, EXT13_CELL8_256_FAST)
            EXT13_RUN8_256(fast_hi, end, EXT13_CELL8_256_MASKED)
#undef BSW8_NF_TRACK256
#define BSW8_NF_TRACK256(hs_, fs_, pj_)
            {
                __m256i cmp1 = _mm256_or_si256(_mm256_cmpgt_epi8(head256, j256), _mm256_cmpgt_epi8(j256, tail256));
                h10 = _mm256_andnot_si256(cmp1, h10);
                _mm256_store_si256((__m256i *)(H_h + j * SIMD_WIDTH8), h10);
                _mm256_store_si256((__m256i *)(F + j * SIMD_WIDTH8), zero256);
                /* the end column (j == end, j256 == end - i): F is 0 there, H the masked carry */
                nf_last256 = _mm256_blendv_epi8(j256, nf_last256, _mm256_cmpeq_epi8(h10, zero256));
            }
            /* exit due to zero score by a row */
            __m256i bmaxScore256 = maxScore256;
            __m256i tmp = _mm256_cmpeq_epi8(maxRS1, zero256);
            if ((uint32_t) _mm256_movemask_epi8(tmp) == dmask) {
                /* finalize this row's query-end capture, as smithWaterman256_8's zero-row break */
                bsw8_gscore_narrow256(V, hqe256, qfire256, i + 1);
                _mm256_store_si256((__m256i *) V.exit0, zero256);
                return 0;
            }
            exit0 = _mm256_andnot_si256(tmp, exit0);
            __m256i score256 = _mm256_max_epu8(maxScore256, maxRS1);
            maxScore256 = _mm256_blendv_epi8(maxScore256, score256, exit0);
            __m256i cmp = _mm256_xor_si256(_mm256_cmpeq_epi8(maxScore256, bmaxScore256), ff256);
            y256 = _mm256_blendv_epi8(y256, y1_256, cmp);
            {
                __m256i ind256 = _mm256_abs_epi8(_mm256_sub_epi8(y1_256, one256));
                __m256i bmax_off256 = max_off256;
                ind256 = _mm256_max_epu8(max_off256, ind256);
                max_off256 = _mm256_blendv_epi8(bmax_off256, ind256, cmp);
            }
            {   /* lean epilogue: xrow16 and the gscore byte on every row, z-drop behind its gate
                 * (the NEON / AVX-512BW lean row's epilogue; see the note above
                 * bsw8_gscore_narrow256). */
                const __m256i vip1_16 = _mm256_set1_epi16((int16_t) (i + 1));
                __m256i xrow_lo = _mm256_load_si256((const __m256i *) V.xrow16);
                __m256i xrow_hi = _mm256_load_si256((const __m256i *) (V.xrow16 + 16));
                xrow_lo = _mm256_blendv_epi8(xrow_lo, vip1_16, _mm256_cvtepi8_epi16(_mm256_castsi256_si128(cmp)));
                xrow_hi = _mm256_blendv_epi8(xrow_hi, vip1_16, _mm256_cvtepi8_epi16(_mm256_extracti128_si256(cmp, 1)));
                _mm256_store_si256((__m256i *) V.xrow16, xrow_lo);
                _mm256_store_si256((__m256i *) (V.xrow16 + 16), xrow_hi);
                bsw8_gscore_narrow256(V, hqe256, qfire256, i + 1);
                if (zdrop > 0) {
                    /* a live lane dies only if drop - dif > zdrop with dif >= 0, so drop > zdrop is
                     * necessary; drop = maxScore - maxRS1 is exact in bytes on live lanes */
                    const __m256i need_z = _mm256_and_si256(
                        _mm256_subs_epu8(_mm256_subs_epu8(maxScore256, maxRS1), zgate256), exit0);
                    if (!zgate_exact || !_mm256_testz_si256(need_z, need_z))
                        exit0 = bsw8_zdrop_wide256(exit0, y1_256, y256, maxScore256, maxRS1, xrow_lo, xrow_hi,
                                                   i, zdrop, this->e_del, this->e_ins);
                }
            }
            {   /* narrowing from the tracked first / last offsets (the four scans' results):
                 *   nbeg: the last leading column that is zero in every lane = i + min(first) - 1,
                 *         set only if there is such a column;
                 *   nend: one past the last column nonzero in some lane, plus one, capped;
                 *   head: a live lane's first nonzero offset, where it has leading zeros;
                 *   tail: a live lane's last nonzero offset + 2, where it has trailing zeros,
                 *         else the old tail + 2; then capped at the query end as before. */
                const int minfirst = bsw8_hmin_epi8_256(nf_first256);
                if (minfirst > beg - i) V.nbeg = i + minfirst - 1;
                const int l = i + bsw8_hmax_epi8_256(nf_last256);
                V.nend = l + 2 < vncol ? l + 2 : vncol;
                __m256i upd = _mm256_andnot_si256(_mm256_cmpeq_epi8(nf_first256, _mm256_set1_epi8(beg - i)), exit0);
                head256 = _mm256_blendv_epi8(head256, nf_first256, upd);
                upd = _mm256_andnot_si256(_mm256_cmpeq_epi8(nf_last256, _mm256_set1_epi8(end - i)), exit0);
                __m256i index256 = _mm256_blendv_epi8(tail256, nf_last256, upd);
                index256 = _mm256_add_epi8(index256, two256);
                tail256 = _mm256_min_epi8(index256, qlen_off256);
            }
            /* The exact lane stop, in int32 lanes (the bound of bsw8_exact_stop_neon in
             * bandedSWA_compact.inc). The narrowed head is at most the lane's first nonzero
             * column, so c0 = i + head is a valid lower bound for it. Candidates: live lanes whose
             * row max is below their running max (B >= the row max, and B <= max is needed) and
             * that have a gscore (arm 1 needs B < gscore, which a lane without one never meets),
             * plus, on the rows arm 2 is tested (every fourth), the lanes without a gscore, which
             * arm 2 can still stop. */
            if (xs_on) {
                const bool a2on = (i & 3) == 3;
                const __m256i gs8v = _mm256_load_si256((const __m256i *) V.gset8);
                const __m256i cand8 = _mm256_and_si256(
                    _mm256_andnot_si256(_mm256_cmpeq_epi8(_mm256_max_epu8(maxRS1, maxScore256), maxRS1), exit0),
                    a2on ? _mm256_set1_epi8(-1) : gs8v);
                if (!_mm256_testz_si256(cand8, cand8)) {
                    int8_t c_a[SIMD_WIDTH8] __attribute((aligned(32))), rm_a[SIMD_WIDTH8] __attribute((aligned(32)));
                    int8_t ms_a[SIMD_WIDTH8] __attribute((aligned(32))), hd_a[SIMD_WIDTH8] __attribute((aligned(32)));
                    int8_t me_a[SIMD_WIDTH8] __attribute((aligned(32)));
                    _mm256_store_si256((__m256i *) c_a, cand8);
                    _mm256_store_si256((__m256i *) rm_a, maxRS1);
                    _mm256_store_si256((__m256i *) ms_a, maxScore256);
                    _mm256_store_si256((__m256i *) hd_a, head256);
                    _mm256_store_si256((__m256i *) me_a, maxend256);
                    long sub = (long) o_del8 + (long) (i + 1) * e_del8;
                    if (sub > 255) sub = 255;
                    const __m256i z = _mm256_setzero_si256(), one = _mm256_set1_epi32(1);
                    const __m256i vi = _mm256_set1_epi32(i), vip1 = _mm256_set1_epi32(i + 1);
                    const __m256i sc = _mm256_set1_epi32(xmaxsc), subv = _mm256_set1_epi32((int) sub);
                    const __m256i oev = _mm256_set1_epi32(oe_ins8), ev = _mm256_set1_epi32(e_ins8);
                    const __m256i ebv = _mm256_set1_epi32(eb);
                    /* arm 2 on every fourth row only (the NEON driver also tests it on other rows for its arm-1
                     * candidates; both are exact for the callers) */
                    const __m256i a2row = _mm256_set1_epi32(a2on ? -1 : 0);
                    uint32_t stop_bits = 0;
                    for (int g = 0; g < SIMD_WIDTH8 / 8; g++) {
                        const int base = g * 8;
                        const __m256i cg  = _mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(c_a + base)));
                        if (_mm256_testz_si256(cg, cg)) continue;
                        const __m256i rm  = _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i *)(rm_a + base)));
                        const __m256i ms  = _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i *)(ms_a + base)));
                        const __m256i hd  = _mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(hd_a + base)));
                        const __m256i me  = _mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(me_a + base)));
                        const __m256i h0v = _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i *)(V.h0 + base)));
                        const __m256i tl  = _mm256_loadu_si256((const __m256i *)(V.tlenw + base));
                        const __m256i ql  = _mm256_loadu_si256((const __m256i *)(V.qlenw + base));
                        /* gscore, -1 where the lane has none (a candidate only on an arm-2 row) */
                        const __m256i gs8 = _mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i *)(V.gset8 + base)));
                        const __m256i gb  = _mm256_blendv_epi8(_mm256_set1_epi32(-1),
                                                               _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i *)(V.gbest8 + base))),
                                                               gs8);
                        const __m256i rows = _mm256_sub_epi32(tl, vip1);
                        /* nonzero cells of row i, from column c0 on */
                        const __m256i c0 = _mm256_add_epi32(hd, vi);
                        __m256i st = _mm256_max_epi32(_mm256_min_epi32(rows, _mm256_sub_epi32(ql, c0)), z);
                        __m256i B = _mm256_add_epi32(rm, _mm256_mullo_epi32(st, sc));
                        /* the column -1 seed */
                        const __m256i s1 = _mm256_max_epi32(_mm256_sub_epi32(h0v, subv), z);
                        st = _mm256_max_epi32(_mm256_min_epi32(rows, ql), z);
                        B = _mm256_blendv_epi8(B, _mm256_max_epi32(B, _mm256_add_epi32(s1, _mm256_mullo_epi32(st, sc))),
                                               _mm256_cmpgt_epi32(s1, z));
                        /* the never-computed seed row, from column clo = i + maxend - 1 on */
                        const __m256i clo = _mm256_max_epi32(_mm256_add_epi32(me, _mm256_sub_epi32(vi, one)), one);
                        const __m256i s2 = _mm256_max_epi32(_mm256_sub_epi32(_mm256_sub_epi32(h0v, oev),
                                                            _mm256_mullo_epi32(_mm256_sub_epi32(clo, one), ev)), z);
                        st = _mm256_max_epi32(_mm256_min_epi32(rows, _mm256_add_epi32(_mm256_sub_epi32(ql, clo), one)), z);
                        B = _mm256_blendv_epi8(B, _mm256_max_epi32(B, _mm256_add_epi32(s2, _mm256_mullo_epi32(st, sc))),
                                               _mm256_cmpgt_epi32(s2, z));
                        /* arm 1: B < gscore (gb is -1 where unset); arm 2: B <= maxScore - eb (see
                         * bsw8_exact_stop_neon); both need B <= maxScore, which arm 2 implies for eb >= 0 (eb is any int
                         * here: int32 holds maxScore - eb, except that an eb within 255 of INT_MIN wraps it negative, which only turns arm 2 off) */
                        const __m256i arm12 = _mm256_or_si256(_mm256_cmpgt_epi32(gb, B),
                                                              _mm256_andnot_si256(_mm256_cmpgt_epi32(B, _mm256_sub_epi32(ms, ebv)),
                                                                                  a2row));
                        const __m256i stop = _mm256_and_si256(_mm256_and_si256(cg, arm12),
                                                              _mm256_xor_si256(_mm256_cmpgt_epi32(B, ms),
                                                                               _mm256_set1_epi32(-1)));
                        stop_bits |= (uint32_t) _mm256_movemask_ps(_mm256_castsi256_ps(stop)) << base;
                    }
                    if (stop_bits) {
                        int8_t s_a[SIMD_WIDTH8] __attribute((aligned(32)));
                        for (int l = 0; l < SIMD_WIDTH8; l++) s_a[l] = (stop_bits >> l) & 1 ? (int8_t) 0xFF : 0;
                        exit0 = _mm256_andnot_si256(_mm256_load_si256((const __m256i *) s_a), exit0);
                        if (counted) compact_counts_.xstops += bsw_early_stops(stop_bits, V.mlenw, i);
                    }
                }
            }
            maxend256 = _mm256_subs_epi8(maxend256, one256);   /* frame shift, saturating */
            head256 = _mm256_sub_epi8(head256, one256);
            tail256 = _mm256_sub_epi8(tail256, one256);
#ifdef BSW8_ASSERT_ENVELOPE   /* debug only: see the byte-ceiling check in smithWaterman256_8 */
            assert(!_mm256_movemask_epi8(_mm256_cmpeq_epi8(
                       _mm256_subs_epu8(_mm256_set1_epi8((int8_t) BYTE_CEIL), maxRS1), zero256)) &&
                   "8-bit banded SW: row max hit the byte ceiling (lane compaction)");
#endif
            _mm256_store_si256((__m256i *) V.head, head256);
            _mm256_store_si256((__m256i *) V.tail, tail256);
            _mm256_store_si256((__m256i *) V.maxend, maxend256);
            _mm256_store_si256((__m256i *) V.exit0, exit0);
            _mm256_store_si256((__m256i *) V.maxScore, maxScore256);
            _mm256_store_si256((__m256i *) V.y, y256);
            _mm256_store_si256((__m256i *) V.max_off, max_off256);
            return (uint64_t) (uint32_t) _mm256_movemask_epi8(exit0);
        };

        auto move_lane = [&](Bsw8CVec256 &Sv, int sl, Bsw8CVec256 &D, int dl, int r) {
            writeback(D, dl);
            D.head[dl] = Sv.head[sl]; D.tail[dl] = Sv.tail[sl]; D.maxend[dl] = Sv.maxend[sl];
            D.exit0[dl] = Sv.exit0[sl]; D.maxScore[dl] = Sv.maxScore[sl]; D.y[dl] = Sv.y[sl];
            D.max_off[dl] = Sv.max_off[sl]; D.h0[dl] = Sv.h0[sl]; D.myband[dl] = Sv.myband[sl];
            D.xrow16[dl] = Sv.xrow16[sl]; D.ierow16[dl] = Sv.ierow16[sl]; D.h0_raw[dl] = Sv.h0_raw[sl];
            D.gbest8[dl] = Sv.gbest8[sl]; D.gset8[dl] = Sv.gset8[sl];
            D.qlenw[dl] = Sv.qlenw[sl]; D.mlenw[dl] = Sv.mlenw[sl]; D.tlenw[dl] = Sv.tlenw[sl];
            D.pair[dl] = Sv.pair[sl];
            int ha = r + (int8_t) Sv.head[sl];
            if (ha < 0) ha = 0;
            /* As in bandedSWA_compact.inc: the slot from the head on, target rows r to tlen - 1.
             * The columns stop at the lane's query length, not the superblock's ncol: the lane's
             * tail never passes qlen - i, so no in-band cell of it reads a later column (its H, F
             * or query byte), and an out-of-band cell's value is masked before any store, max or
             * capture. */
            int cend = Sv.qlenw[sl];
            if (cend > ncol) cend = ncol;
            for (int c = ha; c <= cend; c++) {
                D.H[c * SIMD_WIDTH8 + dl]    = Sv.H[c * SIMD_WIDTH8 + sl];
                D.F[c * SIMD_WIDTH8 + dl]    = Sv.F[c * SIMD_WIDTH8 + sl];
                D.seq2[c * SIMD_WIDTH8 + dl] = Sv.seq2[c * SIMD_WIDTH8 + sl];
            }
            for (int rr = r; rr < Sv.tlenw[sl]; rr++)
                D.seq1[rr * SIMD_WIDTH8 + dl] = Sv.seq1[rr * SIMD_WIDTH8 + sl];
            if (Sv.nbeg < D.nbeg) D.nbeg = Sv.nbeg;
            /* the receiving group's range must cover the lane's band, which it brought along */
            if (Sv.wg > D.wg) D.wg = Sv.wg;
            if (Sv.nend > D.nend) D.nend = Sv.nend;
            for (int c = D.nbeg < 0 ? 0 : D.nbeg; c < ha; c++) {   /* see move_lane in bandedSWA_compact.inc */
                D.H[c * SIMD_WIDTH8 + dl] = 0;
                D.F[c * SIMD_WIDTH8 + dl] = 0;
            }
            if (Sv.qlenw[sl] > D.ncol) D.ncol = Sv.qlenw[sl];
            if (Sv.qlenw[sl] - 1 < D.minq) D.minq = Sv.qlenw[sl] - 1;
            Sv.pair[sl] = nullptr; Sv.exit0[sl] = 0;
        };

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
                for (int k = 0; k < nm; k++)
                    move_lane(Vs[moves[k].sv], moves[k].sl, Vs[moves[k].dv], moves[k].dl, i + 1);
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

#endif  /* AVX2 (not AVX-512BW) */
