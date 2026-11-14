// test/unit/test_kswv_cpg_dispatch.cpp -- make_kswv with a --meth-context cpg matrix, at the
// runtime tier, through the production factory (src/simd_dispatch.cpp).
//
// Under --meth-context cpg the batched mate rescue builds its kswv objects from the 7-code
// matrices (mat7_ot / mat7_ob, stride METH_M = 7) with meth_cpg = true, and mem_sam_pe_batch
// exits if either object reports needsScalar() on a tier with the freed-cell kernels (NEON,
// AVX2, AVX-512BW). At the AVX-512BW tier the factory returns a KswvSmallNarrow whose AVX2
// kernel is built later from a copy of the matrix; a copy of only the 5x5 prefix left that
// kernel's cpg check reading past the end of the copy, so it reported needsScalar() and every
// paired-end --meth-context cpg run on an AVX-512BW host exited 1.
//
// Unlike test_kswv_cpg.cpp, this file is not gated on BWA_TESTS_HAVE_KSWV: it only constructs
// objects through the dispatcher and asks needsScalar(), so it needs no kernel symbols and runs
// on the multi-tier x86 build (whose tests compile at the SSE4.1 baseline) at whatever tier the
// host dispatches to, AVX-512BW included.

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "doctest/doctest.h"
#include "bwa.h"
#include "bwamem.h"
#include "kswv.h"
#include "kswv_small_narrow.h"
#include "meth_model.h"
#include "simd_dispatch.h"

// make_kswv copies KSWV_NARROW_MAT_M x KSWV_NARROW_MAT_M bytes of a cpg matrix for the narrow kernel.
static_assert(KSWV_NARROW_MAT_M == METH_M, "make_kswv's cpg matrix copy must cover METH_M x METH_M");

namespace {

bool tier_has_freed_kernel()
{
    bwamem3_simd_init();
    const int t = bwamem3_simd_tier();
    return t == BWAMEM3_TIER_NEON || t == BWAMEM3_TIER_AVX2 || t == BWAMEM3_TIER_AVX512BW;
}

// Leaves freed heap blocks of the size a 5x5 copy would take filled with a byte no cpg matrix
// cell holds, so a short copy that is read past its end sees that byte rather than leftovers
// that might happen to pass the check. Best effort (the allocator decides reuse); the short
// copy also fails without it, on the bytes the allocator leaves there.
void poison_small_blocks()
{
    std::vector<int8_t *> blocks;
    for (int i = 0; i < 64; ++i) {
        int8_t *p = static_cast<int8_t *>(std::malloc(40));
        REQUIRE(p != nullptr);
        std::memset(p, 0x55, 40);
        blocks.push_back(p);
    }
    for (int8_t *p : blocks) std::free(p);
}

}  // namespace

TEST_CASE("make_kswv: --meth-context cpg matrices are batched on every freed-cell tier"
          * doctest::test_suite("unit/kswv_cpg"))
{
    const bool simd = tier_has_freed_kernel();
    MESSAGE("kswv cpg dispatch: active SIMD tier "
            << std::string(bwamem3_simd_tier_name(bwamem3_simd_tier())));
    const int scorings[] = {MEM_METH_SCORING_NEUTRAL, MEM_METH_SCORING_GENOMIC};
    for (int sc : scorings)
    for (int hyp = 0; hyp < 2; ++hyp) {
        CAPTURE(sc); CAPTURE(hyp);
        mem_opt_t *o = mem_opt_init();
        bwa_fill_scmat(o->a, o->b, o->mat);
        o->meth.meth_scoring = sc;
        mem_opt_fill_meth_mat(o);   // the 5x5 and the 7-code matrices
        // The caller's matrix is a temporary that is gone before the narrow kernel is built,
        // as the factory allows (it copies the matrix).
        int8_t *mat7 = static_cast<int8_t *>(std::malloc(METH_M * METH_M));
        REQUIRE(mat7 != nullptr);
        std::memcpy(mat7, hyp ? o->mat7_ot : o->mat7_ob, METH_M * METH_M);
        poison_small_blocks();
        std::unique_ptr<Ikswv> k = make_kswv(o->o_del, o->e_del, o->o_ins, o->e_ins,
                                             (int8_t)o->a, (int8_t)-o->b, 1, 512, 256, mat7, true);
        std::memset(mat7, 0x55, METH_M * METH_M);
        std::free(mat7);
        // At the AVX-512BW tier with the narrow route on, the copied matrix is what the narrow
        // kernel checks; anything else would pass without reaching it.
        if (bwamem3_simd_tier() == BWAMEM3_TIER_AVX512BW && bwa3_kswv_small_narrow_enabled())
            CHECK(dynamic_cast<KswvSmallNarrow *>(k.get()) != nullptr);
        // needsScalar() covers both kernels of a KswvSmallNarrow (it builds the narrow one).
        CHECK(k->needsScalar() == !simd);
        free(o);
    }
}
