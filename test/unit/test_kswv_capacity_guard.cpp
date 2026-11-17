// test/unit/test_kswv_capacity_guard.cpp
//
// The kswv rescue wrappers pack each lane's reference/query into a per-thread
// SoA buffer sized maxRefLen*SIMD_WIDTH / maxQerLen*SIMD_WIDTH, where
// maxRefLen/maxQerLen are the constructor arguments plus a fixed +16 headroom
// (kswv ctor, kswv.cpp). A pair whose len1 >= maxRefLen (or whose padded query
// quantum >= maxQerLen) would write past that buffer, so every rescue wrapper
// guards the gather loop with xassert(sp.len1 < maxRefLen) /
// xassert(sp.len2 < maxQerLen) / xassert(quant[j] < maxQerLen). xassert stays
// live under an EXTRA_CXXFLAGS=-DNDEBUG opt-out build, unlike the plain assert() these
// replaced/joined -- so the guard must ABORT, not silently overrun, when a
// pair exceeds capacity.
//
// This exercises that contract on whatever tier the host builds (the guard is
// present in all six rescue wrappers -- NEON/AVX2/AVX-512BW x 8-bit/16-bit).
// It constructs a kswv with a deliberately tiny capacity and a pair far larger
// than it, drives getScores16, and requires the process to die on SIGABRT
// with the guard's message on stderr rather than run into the pack. A
// positive control with adequate capacity must instead complete cleanly,
// proving the death is the guard and not the harness setup.
//
// At the AVX-512BW tier make_kswv returns a KswvSmallNarrow, which sends this
// one-pair call to the AVX2 wrapper. CI's forced-tier kernel suites therefore
// also run at the avx512bw tier with BWA3_RESCUE_KSWV_NARROW=0, which keeps the
// call on the AVX-512BW wrapper, so its guard is exercised too.
//
// Forked like test/unit/test_xassert_macro.cpp: the child restores the default
// SIGABRT disposition and silences stderr/core dumps, so the parent can read
// how it terminated without the child re-entering the doctest runner.

#include <csignal>
#include <cstdint>
#include <memory>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

#include "doctest/doctest.h"
#include "run_in_child.h"

#include "ksw_runner.h"    // DEFAULT_GAP_OPEN / DEFAULT_GAP_EXTEND
#include "kswv_runner.h"   // BWA_TESTS_HAVE_KSWV
#include "scoring.h"
#include "seqpair.h"
#include "seqpair_batch.h"
#include "temp_dir.h"

#if BWA_TESTS_HAVE_KSWV

#include "kswv.h"
#include "simd_dispatch.h"  // make_kswv, bwamem3_simd_tier, BWAMEM3_TIER_*

namespace {

// Whether the RUNNING tier has a batched kswv kernel at all. Only AVX2,
// AVX-512BW and NEON do; the sse41/sse42/avx classes are exit() stubs. These
// tests reach the kernel through make_kswv, which honors BWAMEM3_FORCE_TIER, so
// a tier sweep down to SSE would exit() out of the forked child with a nonzero
// status rather than the guard's SIGABRT. Skip there: the capacity-guard
// contract only applies on the tiers that actually carry the batched kernel.
bool batched_kswv_available() {
    bwamem3_simd_init();
    const int tier = bwamem3_simd_tier();
    return tier == BWAMEM3_TIER_AVX2 || tier == BWAMEM3_TIER_AVX512BW ||
           tier == BWAMEM3_TIER_NEON;
}

using bwa_tests::run_in_child;   // forked death-test harness (run_in_child.h)

// A single ref/query pair, both `len` bases long (2-bit encoded, repeating
// A/C/G/T so the content is well-formed for the kernel in the passing case).
bwa_tests::TestPair long_pair(int len) {
    bwa_tests::TestPair p;
    p.ref.resize(len);
    p.qry.resize(len);
    for (int i = 0; i < len; ++i) {
        p.ref[i] = static_cast<uint8_t>(i & 3);
        p.qry[i] = static_cast<uint8_t>((i + 1) & 3);
    }
    p.tag = "capacity-guard";
    return p;
}

// Drive getScores16 (phase 0 runs the gather loop that carries the guard) over
// one `pairLen`-base pair through a kswv constructed with capacity `cap`. With
// cap << pairLen the guard must fire; with cap >= pairLen it must not.
void run_one(int cap, int pairLen) {
    const bwa_tests::ScoringMatrix mat = bwa_tests::build_scoring_matrix(1, 4, 1);
    const std::vector<bwa_tests::TestPair> pairs = {long_pair(pairLen)};
    bwa_tests::BatchBuffers bb(pairs, /*xtra_flags=*/0);
    // Construct through the make_kswv factory (held via Ikswv) rather than naming
    // a concrete kswv: make_kswv dispatches on the runtime tier and honors
    // BWAMEM3_FORCE_TIER, so a tier sweep exercises the capacity guard in each
    // selected SIMD wrapper, not just the one this TU would otherwise pick.
    std::unique_ptr<Ikswv> w = make_kswv(
        bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
        bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
        mat[0], mat[1], /*numThreads=*/1, /*maxRefLen=*/cap, /*maxQerLen=*/cap);
    w->getScores16(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), bb.n(),
                   /*numThreads=*/1, /*phase=*/0);
}

// cap 8 -> internal capacity 24 (8 + 16 headroom); a 64-base pair blows past it.
void trip_guard() { run_one(/*cap=*/8, /*pairLen=*/64); }

// cap 64 -> internal capacity 80; the same 64-base pair fits with room to spare.
void within_capacity() { run_one(/*cap=*/64, /*pairLen=*/64); }

}  // namespace

TEST_CASE("kswv rescue wrapper aborts when a pair exceeds SoA capacity"
          * doctest::test_suite("unit/kswv")) {
    if (!batched_kswv_available()) {
        MESSAGE("tier has no batched kswv kernel (SSE exit-stub); skipping");
        return;
    }
    bwa_tests::TempDir dir{"kswv-capguard"};
    const std::string err = dir.file("err");
    const int status = run_in_child(trip_guard, err.c_str());
    // The guard must abort the process (SIGABRT via _err_fatal_simple_core ->
    // abort()); a clean exit, a plain nonzero exit, or a SIGSEGV overrun all fail.
    REQUIRE(WIFSIGNALED(status));
    CHECK(WTERMSIG(status) == SIGABRT);
    // And it must be the guard that aborted: an unguarded pack can also end in
    // SIGABRT (the allocator detecting the overrun), so require its message.
    const std::string msg = dir.read("err");
    INFO("child stderr: " << msg);
    CHECK(msg.find("exceeds SoA capacity") != std::string::npos);
}

TEST_CASE("kswv rescue wrapper runs when the pair fits within SoA capacity"
          * doctest::test_suite("unit/kswv")) {
    if (!batched_kswv_available()) {
        MESSAGE("tier has no batched kswv kernel (SSE exit-stub); skipping");
        return;
    }
    const int status = run_in_child(within_capacity);
    REQUIRE(WIFEXITED(status));  // WEXITSTATUS is only defined once this holds
    CHECK(WEXITSTATUS(status) == 0);
}

#endif  // BWA_TESTS_HAVE_KSWV
