// src/kswv_small_narrow.h
#ifndef BWAMEM3_KSWV_SMALL_NARROW_H
#define BWAMEM3_KSWV_SMALL_NARROW_H

#include "kswv.h"

#include <cstdint>
#include <functional>
#include <memory>
#include <utility>

/* The AVX-512BW tier's kswv, with calls too small for its lane groups sent to the AVX2 kernel.
 *
 * A kswv call runs its pairs in lane groups of 64 (8-bit) or 32 (16-bit) at AVX-512BW, and every
 * group computes all its rows in every lane, used or not. Rescue calls are often tiny: after
 * pruning and banding, the pass-0 jobs left for kswv number a few per batch (chr21 real PE on
 * Zen 4: 76,432 jobs in 24,538 calls, about three per call). A 64-lane group of three pairs does
 * twice the vector work of a 32-lane one; on Zen 4, which runs a 512-bit operation as two 256-bit
 * halves, the AVX-512BW kernel took 1.8x the AVX2 kernel's time on the same jobs. So a call that
 * fits one AVX2 lane group (at most 32 8-bit or 16 16-bit pairs) runs on the AVX2 kernel.
 *
 * Byte-identical: each pair's result depends only on that pair (the kernels are lane-parallel,
 * and every tier gives the same results), and both objects are built from the same arguments, so
 * either kernel writes the same aln[] entry. Two 16-bit exceptions stay on the wide kernel, where
 * the AVX2 kernel's result for a pair can differ: a call that mixes pairs with and without a
 * KSW_XSTOP target (stops_uniform) and gap costs outside the nonnegative int16 bound (gaps16_fit):
 * every open and extend must be non-negative, and open plus twice the extend must be at most
 * INT16_MAX for both gap types. The objects hold only per-call scratch, so phase 0 and phase 1 of
 * a pair may run on different ones.
 *
 * The narrow kernel is built on first use (make_narrow), not with the wide one: an object that
 * only ever sees wide calls does not pay for a second kernel's construction, freed-cell detection
 * and scratch, and an empty call (mem_sam_pe_batch_run calls both widths, one often with no pairs)
 * runs neither kernel and builds nothing. needsScalar() builds it too, since its answer must cover both; the --meth rescue
 * asks needsScalar() of its two objects on every batch, so there both narrow kernels are built
 * every batch.
 *
 * The narrow kernel is an AVX2 kswv, so its u8 two-row sweep takes the AVX2 per-CPU default
 * (bwa3_kswv_avx2_rowpair_default), not the AVX-512BW one. Measured on Zen 4 only (the header's
 * numbers); make_kswv wraps on every AVX-512BW host unless BWA3_RESCUE_KSWV_NARROW=0
 * (bwa3_kswv_small_narrow_enabled), which keeps every call on the AVX-512BW kernel.
 *
 * Portable (no SIMD of its own), so the routing is unit-tested on every build
 * (test_kswv_small_narrow.cpp); only the AVX-512BW factory constructs one. Not thread-safe, like
 * the kernels it wraps: one object per caller. */
/* The widest scoring matrix make_kswv copies for the narrow kernel: the --meth-context cpg
 * matrix, KSWV_NARROW_MAT_M x KSWV_NARROW_MAT_M (METH_M, meth_model.h, which this header does not
 * include; test_kswv_cpg_dispatch.cpp asserts the two agree). */
enum : int { KSWV_NARROW_MAT_M = 7 };

class KswvSmallNarrow final : public Ikswv {
public:
    /* The AVX2 kswv's lane groups: 32 8-bit pairs, 16 16-bit pairs. */
    enum : int32_t { NARROW_LANES8 = 32, NARROW_LANES16 = NARROW_LANES8 / 2 };
    /* Whether a call of numPairs runs on the narrow (AVX2) kernel, by size alone. */
    static bool narrow8(int32_t numPairs) { return numPairs <= NARROW_LANES8; }
    static bool narrow16(int32_t numPairs) { return numPairs <= NARROW_LANES16; }
    /* Whether nonnegative gap costs keep the 16-bit kernels' gap arithmetic from wrapping:
     * E and F are updated as
     * max(H - (o + e), E - e) with plain (wrapping) int16 subtraction, and H >= 0, so E, F >= -(o + e)
     * and the next E - e, F - e >= -(o + 2e). With o, e >= 0 and o + 2e <= INT16_MAX on both gap types no value
     * leaves int16 and the two kernels compute the same cells. Past it the wrapped values differ in
     * where the two kernels find the query end (the AVX2 kernel rescans H, the AVX-512BW one keeps
     * the first maximum), so such scorings keep every 16-bit call on the wide kernel. */
    static bool gaps16_fit(int o_del, int e_del, int o_ins, int e_ins)
    {
        auto fits = [](long o, long e) { return o >= 0 && e >= 0 && o + 2 * e <= INT16_MAX; };
        return fits(o_del, e_del) && fits(o_ins, e_ins);
    }
    /* Whether every pair of a call has a KSW_XSTOP target, or none has. The AVX2 16-bit kernel ends
     * the whole call once every pair with a target has reached it, which cuts short a pair without
     * one; the AVX-512BW kernel keeps scoring it. Production calls are uniform (phase 0 sets no
     * target, phase 1 sets one on every pair), but a mixed call stays on the wide kernel. */
    static bool stops_uniform(const SeqPair *pairArray, int32_t numPairs)
    {
        int with = 0;
        for (int32_t i = 0; i < numPairs; i++) with += (pairArray[i].h0 & KSW_XSTOP) != 0;
        return with == 0 || with == numPairs;
    }
    /* Builds the narrow kernel (with the wide one's arguments); called at most once. gaps_fit:
     * gaps16_fit of the kernels' gap costs (false keeps every 16-bit call wide). */
    using NarrowFactory = std::function<Ikswv *()>;
    KswvSmallNarrow(Ikswv *wide, Ikswv *narrow, bool gaps_fit)
        : wide_(wide), narrow_(narrow), gaps16_fit_(gaps_fit) {}
    KswvSmallNarrow(Ikswv *wide, NarrowFactory make_narrow, bool gaps_fit)
        : wide_(wide), make_narrow_(std::move(make_narrow)), gaps16_fit_(gaps_fit) {}
    void getScores8(SeqPair *pairArray, uint8_t *seqBufRef, uint8_t *seqBufQer, kswr_t *aln,
                    int32_t numPairs, uint16_t numThreads, int phase) override
    {
        if (numPairs == 0) return;   // nothing to score: neither kernel runs, so no narrow one is built
        (narrow8(numPairs) ? narrow() : wide_.get())->getScores8(
            pairArray, seqBufRef, seqBufQer, aln, numPairs, numThreads, phase);
    }
    void getScores16(SeqPair *pairArray, uint8_t *seqBufRef, uint8_t *seqBufQer, kswr_t *aln,
                     int32_t numPairs, uint16_t numThreads, int phase) override
    {
        if (numPairs == 0) return;   // as getScores8
        const bool to_narrow = narrow16(numPairs) && gaps16_fit_ && stops_uniform(pairArray, numPairs);
        (to_narrow ? narrow() : wide_.get())->getScores16(
            pairArray, seqBufRef, seqBufQer, aln, numPairs, numThreads, phase);
    }
    bool needsScalar() const override { return wide_->needsScalar() || narrow()->needsScalar(); }
    /* The additive code is detected from the matrix alone, the same on every tier, so the wide
     * kernel's answer is the narrow one's too; asking it does not build the narrow kernel. */
    bool freedAddCode() const override { return wide_->freedAddCode(); }
    /* Whether the narrow kernel has been built (tests). */
    bool narrow_built() const { return narrow_ != nullptr; }
private:
    Ikswv *narrow() const
    {
        if (!narrow_) narrow_.reset(make_narrow_());
        return narrow_.get();
    }
    std::unique_ptr<Ikswv> wide_;
    mutable std::unique_ptr<Ikswv> narrow_;
    NarrowFactory make_narrow_;
    bool gaps16_fit_;
};

#endif  // BWAMEM3_KSWV_SMALL_NARROW_H
