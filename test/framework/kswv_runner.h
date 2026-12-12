// test/framework/kswv_runner.h
//
// Batched SIMD kswv runner — two-pass (phase 0 + phase 1) execution
// matching the production mate-rescue path at bwamem_pair.cpp:660-676.

#ifndef BWA_TESTS_KSWV_RUNNER_H
#define BWA_TESTS_KSWV_RUNNER_H

#include <vector>

#include "ksw.h"
#include "ksw_runner.h"  // DEFAULT_* constants
#include "scoring.h"
#include "seqpair.h"
#include "simd_dispatch.h"  // BWAMEM3_TIER_*

// Mirrors the ifdef logic at src/kswv.cpp:175 / 1182 / 1692 that gates
// kswv::getScores8 definitions. On SSE4.1-only x86 no SIMD branch compiles,
// so libbwa.a omits the symbol. Tests that would call run_kswv_batch must
// #if on BWA_TESTS_HAVE_KSWV. Test build and libbwa.a MUST be compiled
// with the same arch flags so this macro evaluates consistently.
#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON) || \
    defined(__AVX2__) || defined(__AVX512BW__)
#define BWA_TESTS_HAVE_KSWV 1
#else
#define BWA_TESTS_HAVE_KSWV 0
#endif

namespace bwa_tests {

// The SIMD tier whose kswv kernel run_kswv_batch and run_kswv_batch_gaps run: the
// runtime tier (bwamem3_simd_tier(), which honors BWAMEM3_FORCE_TIER), raised to
// avx2 on x86, where the sse41 / sse42 / avx tiers have no batched kswv kernel. On
// x86 the kernel comes from that tier's kernel object (make_kswv_kernel_<tier>), the
// same object production dispatches to, not from the kswv class compiled into this
// test binary at its build floor. kswv_batch_tier_name() is its display name
// ("AVX-512BW", "AVX2" or "NEON") for test messages.
int kswv_batch_tier();
const char *kswv_batch_tier_name();

// Whether the runtime tier itself (bwamem3_simd_tier(), no raise to avx2) has a
// batched kswv kernel, i.e. whether make_kswv returns one: AVX2, AVX-512BW or NEON.
// Safe to call when a test case registers (it initializes the dispatcher), so it
// can feed doctest::skip; a BWAMEM3_FORCE_TIER override must already be set.
bool runtime_tier_has_batched_kswv();

// Whether the runtime tier has the freed-cell (--meth) kswv kernel: make_kswv with a freed-cell
// matrix does not fall back to scalar. Safe when a test case registers, like the predicate above.
bool runtime_tier_has_freed_cell_kswv();

// Run getScores8 over `pairs`, at kswv_batch_tier(), through the full two-pass
// sequence production uses for mate rescue. Returns one kswr_t per pair (same order
// as input). xtra_flags = 0 is a sentinel meaning "derive from mat[0]" via
// default_xtra_flags(match_score); pass an explicit non-zero value to
// override. When use16 is true the batch is driven through getScores16
// (the 16-bit kernel) instead of getScores8 — used to exercise the wider
// precision path independent of the production l_ms*a >= 250 routing.
std::vector<kswr_t> run_kswv_batch(const std::vector<TestPair> &pairs,
                                   const ScoringMatrix &mat,
                                   int gap_open   = DEFAULT_GAP_OPEN,
                                   int gap_extend = DEFAULT_GAP_EXTEND,
                                   int xtra_flags = 0,
                                   bool use16     = false);

// As run_kswv_batch, with separate deletion and insertion gap costs (o_del,
// e_del, o_ins, e_ins, the kswv constructor's order), for tests of the paths
// that key on whether the two agree.
std::vector<kswr_t> run_kswv_batch_gaps(const std::vector<TestPair> &pairs,
                                        const ScoringMatrix &mat,
                                        int o_del, int e_del, int o_ins, int e_ins,
                                        int xtra_flags = 0,
                                        bool use16     = false);

// As run_kswv_batch_gaps, but built through make_kswv:
// the kernel is whichever one make_kswv picks for the runtime tier, with no raise
// to avx2 (callers gate on the tier), and a non-null mat25 selects the mat-aware
// (--meth freed-cell) kernel. maxRefLen / maxQerLen are the kswv capacities;
// use16 drives both phases through getScores16 instead of getScores8.
// Returns {} when the kernel reports needsScalar(), so callers must REQUIRE the
// result's size.
std::vector<kswr_t> run_kswv_batch_runtime(const std::vector<TestPair> &pairs,
                                           const ScoringMatrix &mat,
                                           int xtra_flags,
                                           int32_t maxRefLen, int32_t maxQerLen,
                                           const int8_t *mat25 = nullptr,
                                           bool use16 = false,
                                           int o_del = DEFAULT_GAP_OPEN,
                                           int e_del = DEFAULT_GAP_EXTEND,
                                           int o_ins = DEFAULT_GAP_OPEN,
                                           int e_ins = DEFAULT_GAP_EXTEND);

} // namespace bwa_tests

#endif
