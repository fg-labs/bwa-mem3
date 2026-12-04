// test/framework/bsw_compact_tiers.h
//
// The banded-extension kernels whose drivers compact lanes (NEON on aarch64; AVX2 and AVX-512BW
// on x86), the scoring helper their tests share, and the one policy for a host that lacks a tier:
// an empty list records a WARN (counted by doctest, so the skip is visible), and
// BWA_REQUIRE_COMPACTION_TIER turns a missing tier into a failure so a driver's field-by-field
// equivalence cannot go unchecked where it must run. Set to 1 it requires some compacting tier;
// set to a tier name (the AVX-512 CI job sets avx512bw) it requires that tier, so a misspelled
// name fails rather than passing. Unset, empty or 0: no requirement.
//
// Used by test_bandedswa_compact.cpp (8-bit), bsw_compact16_test.h (16-bit) and
// test_bandedswa_exact_stop.cpp.
#ifndef BWA_TESTS_BSW_COMPACT_TIERS_H
#define BWA_TESTS_BSW_COMPACT_TIERS_H

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <vector>

#include "doctest/doctest.h"
#include "bandedSWA.h"
#include "bsw_batch.h"
#include "x86_tier_caps.h"  // bwa_tests::host_runs_avx512bw_kernels

#if HAVE_BSW_VECTOR_8_16

namespace {

/// Default affine scoring with the given parameters, its matrix filled.
inline bwa_tests::ExtScoring scoring(int a, int b, int o_del, int e_del, int o_ins, int e_ins, int zdrop,
                                     int end_bonus)
{
    bwa_tests::ExtScoring sc;
    sc.a = a; sc.b = b; sc.o_del = o_del; sc.e_del = e_del; sc.o_ins = o_ins; sc.e_ins = e_ins;
    sc.zdrop = zdrop; sc.pen_clip = end_bonus;
    sc.fill_mat();
    return sc;
}

using Factory = IBandedPairWiseSW *(*)(int, int, int, int, int, int, const int8_t *, int8_t, int8_t, int);

/// A compacting tier: its name (as BWA_REQUIRE_COMPACTION_TIER spells it), its kernel factory,
/// its getScores8 lane count (getScores16 runs half as many) and its default 16-bit groups per
/// superblock (BSW16_COMPACT_GROUPS_<tier>).
struct BswCompactTier {
    std::string name;
    Factory make;
    int lanes;
    int groups16;
};

#if defined(__aarch64__)
inline IBandedPairWiseSW *make_neon(int o_del, int e_del, int o_ins, int e_ins, int zdrop, int end_bonus,
                                    const int8_t *mat, int8_t a, int8_t b, int nthreads)
{
    return new BandedPairWiseSW(o_del, e_del, o_ins, e_ins, zdrop, end_bonus, mat, a, b, nthreads);
}
#endif

/// The compacting tiers this host runs, under the policy above. `what` names the caller's tests
/// in the WARN and FAIL messages.
inline std::vector<BswCompactTier> bsw_compacting_tiers(const char *what)
{
    std::vector<BswCompactTier> ts;
#if defined(__aarch64__)
    ts.push_back({"neon", make_neon, 16, BSW16_COMPACT_GROUPS_NEON});
#elif defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2")) ts.push_back({"avx2", make_bsw_kernel_avx2, 32, BSW16_COMPACT_GROUPS_AVX2});
    // The avx512bw kernels need AVX-512BW, VL and DQ (the dispatcher's rule).
    if (bwa_tests::host_runs_avx512bw_kernels())
        ts.push_back({"avx512bw", make_bsw_kernel_avx512bw, 64, BSW16_COMPACT_GROUPS_AVX512});
#endif
    const char *req = std::getenv("BWA_REQUIRE_COMPACTION_TIER");
    if (req != nullptr && req[0] != '\0' && std::string(req) != "0") {
        const std::string want(req);
        const bool named = want != "1";
        const bool found = named ? std::any_of(ts.begin(), ts.end(),
                                               [&](const BswCompactTier &t) { return t.name == want; })
                                 : !ts.empty();
        if (!found)
            FAIL(std::string(what) << ": BWA_REQUIRE_COMPACTION_TIER=" << want << " but this host has "
                                   << std::string(named ? "no such compacting SIMD tier" : "no compacting SIMD tier")
                                   << "; the equivalence tests cannot run");
    } else if (ts.empty()) {
        WARN_MESSAGE(false, (std::string(what) + ": this host has no compacting SIMD tier (needs avx2 or "
                                                 "avx512bw on x86); the equivalence tests are skipped here"));
    }
    return ts;
}

}  // namespace

#endif  // HAVE_BSW_VECTOR_8_16

#endif  // BWA_TESTS_BSW_COMPACT_TIERS_H
