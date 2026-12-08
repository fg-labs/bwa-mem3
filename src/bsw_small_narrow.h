// src/bsw_small_narrow.h
#ifndef BWAMEM3_BSW_SMALL_NARROW_H
#define BWAMEM3_BSW_SMALL_NARROW_H

#include "bandedSWA.h"

#include <functional>
#include <memory>

/* The production bounds (make_banded_pair_wise_sw): calls that fit one AVX-512BW lane group, 64
 * 8-bit or 32 16-bit pairs (two AVX2 groups). On Zen 4 the AVX-512BW kernel is 30-45% slower than
 * the AVX2 one on such calls; bounds of one AVX2 group (32/16) leave part of that loss, and bounds
 * of two or four AVX-512BW groups gain no more extension time. */
constexpr int32_t kBswNarrowMax8 = 64;
constexpr int32_t kBswNarrowMax16 = 32;

/* The AVX-512BW tier's banded extension, with small calls sent to the AVX2 kernel, on hosts that
 * run a 512-bit operation as two 256-bit halves.
 *
 * The AVX-512BW extension kernels run their pairs in lane groups of 64 (8-bit) or 32 (16-bit),
 * twice the AVX2 kernels' groups, and every group computes all its rows in every lane. On a host
 * with a full 512-bit datapath that costs nothing extra and the AVX-512BW kernel is the faster one
 * at every call size. On a host that splits each 512-bit operation in two (AMD Zen 4) a call of a
 * few lane groups pays two halves for lanes the AVX2 kernel would not have, and runs 30-45%
 * slower per call than the AVX2 kernel; only large calls, where lane compaction keeps the groups
 * full, come out ahead. So on such hosts a call of at most max8 8-bit (max16 16-bit) pairs runs on
 * the AVX2 kernel. simd_dispatch.cpp decides whether the host is one of them.
 *
 * Byte-identical: each pair's result depends only on that pair (the kernels are lane-parallel, and
 * every tier gives the same result as the callers read it: gscore and gtle may differ only on a lane
 * the 8-bit compaction drivers' exact lane stop retires once every caller is bound to clip it, see
 * IBandedPairWiseSW::set_lane_compaction), and both objects are built from the same arguments and get
 * the same setup calls. The AVX2 object is built on the first small call, so a batch without one
 * pays nothing; setup calls made before then are recorded and replayed onto it.
 *
 * One scratch slab: the factory is handed the AVX-512BW object's slab (IBandedPairWiseSW::scratch)
 * and the AVX2 object runs in it instead of allocating a second one. That is safe because a call
 * runs on exactly one of the two objects and returns before the next call starts (a kernel
 * object already takes one call at a time), no result depends on what the slab held when its
 * call started, the AVX2 layout (half the lanes) fits inside the AVX-512BW one, and `wide_`
 * is declared before `narrow_`, so it is destroyed after it.
 *
 * Portable (no SIMD of its own), so the routing is unit-tested on every build
 * (test_bsw_small_narrow.cpp); only the AVX-512BW factory constructs one. */
class BswSmallNarrow final : public IBandedPairWiseSW {
public:
    /* Builds the narrow object; `scratch` is the wide object's slab for it to run in. */
    using Factory = std::function<IBandedPairWiseSW *(BswScratch scratch)>;

    BswSmallNarrow(IBandedPairWiseSW *wide, Factory make_narrow, int32_t max8, int32_t max16)
        : wide_(wide), make_narrow_(std::move(make_narrow)), max8_(max8), max16_(max16) {}

    /* Whether a call of numPairs runs on the narrow (AVX2) kernel. */
    bool narrow8(int32_t numPairs) const { return numPairs <= max8_; }
    bool narrow16(int32_t numPairs) const { return numPairs <= max16_; }
    /* Whether the narrow object has been built (by the first small call). */
    bool has_narrow() const { return narrow_ != nullptr; }
    /* Whether the narrow object exists and runs in the wide object's scratch slab. */
    bool narrow_shares_scratch() const
    {
        return narrow_ != nullptr && wide_->scratch().base != nullptr &&
               narrow_->scratch().base == wide_->scratch().base;
    }
    /* The wide object's slab, which the narrow object is offered. */
    BswScratch scratch() const override { return wide_->scratch(); }

    int scalarBandedSWA(int qlen, const uint8_t *query, int tlen, const uint8_t *target, int32_t w,
                        int h0, int *qle, int *tle, int *gtle, int *gscore, int *max_off) override
    {
        return wide_->scalarBandedSWA(qlen, query, tlen, target, w, h0, qle, tle, gtle, gscore,
                                      max_off);
    }
    void scalarBandedSWAWrapper(SeqPair *pa, uint8_t *ref, uint8_t *qer, int n, int nthreads,
                                int32_t w) override
    {
        wide_->scalarBandedSWAWrapper(pa, ref, qer, n, nthreads, w);
    }
    void getScores8(SeqPair *pa, uint8_t *ref, uint8_t *qer, int32_t n, uint16_t nthreads,
                    int32_t w) override
    {
        last_ = narrow8(n) ? narrow() : wide_.get();
        last_->getScores8(pa, ref, qer, n, nthreads, w);
    }
    void getScores16(SeqPair *pa, uint8_t *ref, uint8_t *qer, int32_t n, uint16_t nthreads,
                     int32_t w) override
    {
        last_ = narrow16(n) ? narrow() : wide_.get();
        last_->getScores16(pa, ref, qer, n, nthreads, w);
    }
    uint64_t sw_cells() const override
    {
        return wide_->sw_cells() + (narrow_ ? narrow_->sw_cells() : 0);
    }
    void set_guard_overshoot(bool on) override
    {
        guard_ = on;
        wide_->set_guard_overshoot(on);
        if (narrow_) narrow_->set_guard_overshoot(on);
    }
    void set_lane_band_slack(int slack) override
    {
        lane_slack_ = slack < 0 ? -1 : slack;
        wide_->set_lane_band_slack(lane_slack_);
        if (narrow_) narrow_->set_lane_band_slack(lane_slack_);
    }
    int lane_band_slack() const override { return lane_slack_; }
    void set_meth_cpg(int fr_ref_base, int fr_read, int fr_val) override
    {
        cpg_set_ = true;
        cpg_ref_ = fr_ref_base;
        cpg_read_ = fr_read;
        cpg_val_ = fr_val;
        wide_->set_meth_cpg(fr_ref_base, fr_read, fr_val);
        if (narrow_) narrow_->set_meth_cpg(fr_ref_base, fr_read, fr_val);
    }
    void set_lane_compaction(int groups, int min_w) override
    {
        lc_set_ = true;
        lc_groups_ = groups;
        lc_min_w_ = min_w;
        wide_->set_lane_compaction(groups, min_w);
        if (narrow_) narrow_->set_lane_compaction(groups, min_w);
    }
    BswCompactCounts lane_compaction_counts() const override
    {
        return sum(wide_->lane_compaction_counts(),
                   narrow_ ? narrow_->lane_compaction_counts() : BswCompactCounts());
    }
    BswScoreDomainCounts bsw8_score_domain_counts() const override
    {
        BswScoreDomainCounts a = wide_->bsw8_score_domain_counts();
        if (narrow_) {
            const BswScoreDomainCounts b = narrow_->bsw8_score_domain_counts();
            a.signed_batches += b.signed_batches;
            a.unsigned_batches += b.unsigned_batches;
        }
        return a;
    }
    void set_lane_compaction16(int groups, int rows) override
    {
        lc16_set_ = true;
        lc16_groups_ = groups;
        lc16_rows_ = rows;
        wide_->set_lane_compaction16(groups, rows);
        if (narrow_) narrow_->set_lane_compaction16(groups, rows);
    }
    /* The object the last call ran on answers for it. */
    bool lane_compaction8_ran() const override
    {
        return last_ != nullptr && last_->lane_compaction8_ran();
    }
    BswCompactCounts lane_compaction16_counts() const override
    {
        return sum(wide_->lane_compaction16_counts(),
                   narrow_ ? narrow_->lane_compaction16_counts() : BswCompactCounts());
    }

private:
    static BswCompactCounts sum(BswCompactCounts a, const BswCompactCounts &b)
    {
        a.superblocks += b.superblocks;
        a.moves += b.moves;
        a.retired += b.retired;
        a.xstops += b.xstops;
        return a;
    }
    IBandedPairWiseSW *narrow()
    {
        if (!narrow_) {
            narrow_.reset(make_narrow_(wide_->scratch()));
            if (guard_) narrow_->set_guard_overshoot(true);
            if (lane_slack_ >= 0) narrow_->set_lane_band_slack(lane_slack_);
            if (cpg_set_) narrow_->set_meth_cpg(cpg_ref_, cpg_read_, cpg_val_);
            if (lc_set_) narrow_->set_lane_compaction(lc_groups_, lc_min_w_);
            if (lc16_set_) narrow_->set_lane_compaction16(lc16_groups_, lc16_rows_);
        }
        return narrow_.get();
    }

    /* Order matters: narrow_ may run in wide_'s scratch slab, so it must be destroyed first. */
    std::unique_ptr<IBandedPairWiseSW> wide_, narrow_;
    IBandedPairWiseSW *last_ = nullptr;   // the object the last getScores8 / getScores16 call ran on
    Factory make_narrow_;
    int32_t max8_, max16_;
    bool guard_ = false, cpg_set_ = false, lc_set_ = false, lc16_set_ = false;
    int lane_slack_ = -1;
    int cpg_ref_ = 0, cpg_read_ = 0, cpg_val_ = 0;
    int lc_groups_ = 0, lc_min_w_ = 0, lc16_groups_ = 0, lc16_rows_ = 0;
};

#endif  // BWAMEM3_BSW_SMALL_NARROW_H
