// test/framework/kswv_runner.cpp
#include "kswv_runner.h"

#if BWA_TESTS_HAVE_KSWV

#include <cstdio>
#include <cstdlib>
#include <memory>

#include "bwamem.h"        // MEM_METH_SCORING_GENOMIC
#include "kswv.h"
#include "meth_scoring.h"
#include "seqpair_batch.h"
#include "simd_dispatch.h"  // make_kswv

namespace bwa_tests {

int kswv_batch_tier() {
    bwamem3_simd_init();
    const int tier = bwamem3_simd_tier();
#if defined(__x86_64__) || defined(__i386__)
    return tier < BWAMEM3_TIER_AVX2 ? BWAMEM3_TIER_AVX2 : tier;
#else
    return tier;
#endif
}

bool runtime_tier_has_batched_kswv() {
    bwamem3_simd_init();
    const int tier = bwamem3_simd_tier();
    return tier == BWAMEM3_TIER_AVX2 || tier == BWAMEM3_TIER_AVX512BW || tier == BWAMEM3_TIER_NEON;
}

bool runtime_tier_has_freed_cell_kswv() {
    if (!runtime_tier_has_batched_kswv()) return false;
    const auto mat = meth_scoring_matrix(MEM_METH_SCORING_GENOMIC, /*ot=*/true, 1, 4);
    auto probe = make_kswv(DEFAULT_GAP_OPEN, DEFAULT_GAP_EXTEND, DEFAULT_GAP_OPEN, DEFAULT_GAP_EXTEND,
                           mat[0], mat[1], 1, 1024, 128, mat.data());
    return !probe->needsScalar();
}

const char *kswv_batch_tier_name() {
    switch (kswv_batch_tier()) {
        case BWAMEM3_TIER_AVX512BW: return "AVX-512BW";
        case BWAMEM3_TIER_AVX2:     return "AVX2";
        case BWAMEM3_TIER_NEON:     return "NEON";
        default:                    return "none";
    }
}

namespace {

// The kswv object run_kswv_batch_gaps drives: kswv_batch_tier()'s kernel object on
// x86, the single NEON kswv on arm64.
std::unique_ptr<Ikswv> make_batch_kswv(int o_del, int e_del, int o_ins, int e_ins,
                                       int8_t w_match, int8_t w_mismatch,
                                       int32_t maxRefLen, int32_t maxQerLen) {
#if defined(__x86_64__) || defined(__i386__)
    Ikswv *raw = kswv_batch_tier() == BWAMEM3_TIER_AVX512BW
        ? make_kswv_kernel_avx512bw(o_del, e_del, o_ins, e_ins, w_match, w_mismatch, 1,
                                    maxRefLen, maxQerLen)
        : make_kswv_kernel_avx2(o_del, e_del, o_ins, e_ins, w_match, w_mismatch, 1,
                                maxRefLen, maxQerLen);
    return std::unique_ptr<Ikswv>(raw);
#else
    return make_kswv(o_del, e_del, o_ins, e_ins, w_match, w_mismatch, 1, maxRefLen,
                     maxQerLen);
#endif
}

} // namespace

std::vector<kswr_t> run_kswv_batch(const std::vector<TestPair> &pairs,
                                   const ScoringMatrix &mat,
                                   int gap_open,
                                   int gap_extend,
                                   int xtra_flags,
                                   bool use16) {
    return run_kswv_batch_gaps(pairs, mat, gap_open, gap_extend, gap_open, gap_extend,
                               xtra_flags, use16);
}

std::vector<kswr_t> run_kswv_batch_gaps(const std::vector<TestPair> &pairs,
                                        const ScoringMatrix &mat,
                                        int o_del, int e_del, int o_ins, int e_ins,
                                        int xtra_flags,
                                        bool use16) {
    if (xtra_flags == 0) {
        // Derive the KSW_XSUBO threshold (low 16 bits) from the matrix's
        // match score so the batched runner agrees with run_scalar_ksw
        // when tests use non-unit match matrices.
        xtra_flags = default_xtra_flags(static_cast<int>(mat[0]));
    }

    // Short-circuit for an empty pair set so we never construct kswv with
    // maxRefLen=maxQerLen=0 (the SIMD inner kernel's allocation/loop
    // bounds are not validated for n==0). Current callers don't hit this,
    // but defensive: future tests that build pair sets dynamically might.
    if (pairs.empty()) {
        return {};
    }

    BatchBuffers bb(pairs, xtra_flags);

    // Determine kswv sizing parameters.
    int32_t maxRefLen = 0, maxQerLen = 0;
    for (const auto &p : pairs) {
        if (static_cast<int32_t>(p.ref.size()) > maxRefLen) {
            maxRefLen = static_cast<int32_t>(p.ref.size());
        }
        if (static_cast<int32_t>(p.qry.size()) > maxQerLen) {
            maxQerLen = static_cast<int32_t>(p.qry.size());
        }
    }

    // RAII guarantees pwsw is destroyed even if a later step (prepare_phase1,
    // vector copy) throws.
    std::unique_ptr<Ikswv> pwsw = make_batch_kswv(
        o_del, e_del, o_ins, e_ins,
        mat[0],   // match weight (diagonal entry, +match)
        mat[1],   // mismatch weight (off-diagonal, -mismatch)
        maxRefLen, maxQerLen);

    // Phase 0: forward pass.
    if (use16) {
        pwsw->getScores16(bb.pairs(), bb.ref_buf(), bb.qer_buf(),
                          bb.aln(), bb.n(), 1, 0);
    } else {
        pwsw->getScores8(bb.pairs(), bb.ref_buf(), bb.qer_buf(),
                         bb.aln(), bb.n(), 1, 0);
    }

    if (std::getenv("BWA_TESTS_DEBUG_PHASE0")) {
        int nprint = (bb.n() < 5) ? bb.n() : 5;
        for (int i = 0; i < nprint; i++) {
            kswr_t r = bb.aln()[i];
            std::fprintf(stderr,
                         "[debug-phase0] pair %d: score=%d te=%d qe=%d tb=%d qb=%d\n",
                         i, r.score, r.te, r.qe, r.tb, r.qb);
        }
    }

    // Phase 0 → 1 transition: revseq + compact survivors.
    int pos = bb.prepare_phase1();

    // Snapshot phase-0 result so phase-1 diagnostics can compare. Only
    // populated when BWA_TESTS_DEBUG_PHASE1 is set — copying ~10k kswr_t
    // per call adds up in the bulk-random unit test.
    const char *dbg1 = std::getenv("BWA_TESTS_DEBUG_PHASE1");
    std::vector<kswr_t> pre_phase1;
    if (dbg1) {
        pre_phase1.assign(bb.aln(), bb.aln() + bb.n());
    }

    // Phase 1: reverse pass fills tb/qb.
    if (use16) {
        pwsw->getScores16(bb.pairs(), bb.ref_buf(), bb.qer_buf(),
                          bb.aln(), pos, 1, 1);
    } else {
        pwsw->getScores8(bb.pairs(), bb.ref_buf(), bb.qer_buf(),
                         bb.aln(), pos, 1, 1);
    }

    if (dbg1) {
        int dumped = 0;
        for (int i = 0; i < bb.n() && dumped < 10; i++) {
            kswr_t r = bb.aln()[i];
            if (r.tb == -1 && pre_phase1[i].score > 0) {
                std::fprintf(stderr,
                             "[debug-phase1] pair %d: phase0{score=%d te=%d qe=%d} "
                             "post_phase1{score=%d te=%d qe=%d tb=%d qb=%d}\n",
                             i, pre_phase1[i].score, pre_phase1[i].te, pre_phase1[i].qe,
                             r.score, r.te, r.qe, r.tb, r.qb);
                dumped++;
            }
        }
    }

    std::vector<kswr_t> out(bb.aln(), bb.aln() + bb.n());
    return out;
}

std::vector<kswr_t> run_kswv_batch_runtime(const std::vector<TestPair> &pairs,
                                           const ScoringMatrix &mat,
                                           int xtra_flags,
                                           int32_t maxRefLen, int32_t maxQerLen,
                                           const int8_t *mat25, bool use16) {
    BatchBuffers bb(pairs, xtra_flags);
    std::unique_ptr<Ikswv> pwsw = make_kswv(DEFAULT_GAP_OPEN, DEFAULT_GAP_EXTEND,
                                            DEFAULT_GAP_OPEN, DEFAULT_GAP_EXTEND,
                                            mat[0], mat[1], 1, maxRefLen, maxQerLen, mat25);
    if (pwsw->needsScalar()) return {};
    auto scores = [&](int n, int phase) {
        if (use16) pwsw->getScores16(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), n, 1, phase);
        else       pwsw->getScores8(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), n, 1, phase);
    };
    scores(bb.n(), 0);
    const int survivors = bb.prepare_phase1();
    if (survivors > 0) scores(survivors, 1);
    // aln() stays indexed by input order; prepare_phase1 compacts only pairs().
    return std::vector<kswr_t>(bb.aln(), bb.aln() + pairs.size());
}

} // namespace bwa_tests

#endif // BWA_TESTS_HAVE_KSWV
