// test/unit/test_bsw_len_range_fatal.cpp
//
// Every vector banded-SW batch driver refuses a pair whose reference window
// (len1) or query (len2) does not fit its SoA rows (MAX_SEQ_LEN8 / MAX_SEQ_LEN16)
// with err_fatal_quick: one "[driver] bandedSWA: ... is out of range" line and
// exit status 1, before it copies a base. Each tier this host runs is driven
// through getScores8 / getScores16 with lane compaction off (the plain drivers)
// and on (the compacting drivers, on the tiers that have them; the others
// ignore the setting), in a forked child.
#include "doctest/doctest.h"
#include "bandedSWA.h"
#include "run_in_child.h"
#include "temp_dir.h"
#include "x86_tier_caps.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#if HAVE_BSW_VECTOR_8_16

namespace {

using Factory = IBandedPairWiseSW *(*)(int, int, int, int, int, int, const int8_t *, int8_t, int8_t, int);

struct LenTier {
    const char *name;
    Factory make;
};

#if defined(__aarch64__)
IBandedPairWiseSW *make_neon_kernel(int o_del, int e_del, int o_ins, int e_ins, int zdrop, int end_bonus,
                                    const int8_t *mat, int8_t a, int8_t b, int nthreads)
{
    return new BandedPairWiseSW(o_del, e_del, o_ins, e_ins, zdrop, end_bonus, mat, a, b, nthreads);
}
#endif

std::vector<LenTier> host_tiers()
{
    std::vector<LenTier> ts;
#if defined(__aarch64__)
    ts.push_back({"neon", make_neon_kernel});
#elif defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("sse4.1")) ts.push_back({"sse41", make_bsw_kernel_sse41});
    if (__builtin_cpu_supports("sse4.2")) ts.push_back({"sse42", make_bsw_kernel_sse42});
    if (__builtin_cpu_supports("avx")) ts.push_back({"avx", make_bsw_kernel_avx});
    if (__builtin_cpu_supports("avx2")) ts.push_back({"avx2", make_bsw_kernel_avx2});
    if (bwa_tests::host_runs_avx512bw_kernels()) ts.push_back({"avx512bw", make_bsw_kernel_avx512bw});
#endif
    return ts;
}

// Enough pairs that every tier's compacting driver runs a full superblock
// (numPairs > the 16-bit lane count of the widest tier), pair 0 the bad one.
constexpr int kPairs = 129;
constexpr int kLen = 20;

struct Batch {
    std::vector<uint8_t> ref, qer;
    std::vector<SeqPair> sp;
};

// Pair 0 gets `bad_len` as its len1 (`bad_len1`) or its len2; the rest are
// short exact matches. The buffers hold every byte the lengths name.
Batch make_batch(int bad_len, bool bad_len1)
{
    Batch b;
    b.sp.resize(kPairs + 128);   // the drivers read whole lane groups past numPairs
    memset(b.sp.data(), 0, b.sp.size() * sizeof(SeqPair));
    for (int q = 0; q < kPairs; q++) {
        const int len1 = (q == 0 && bad_len1) ? bad_len : kLen;
        const int len2 = (q == 0 && !bad_len1) ? bad_len : kLen;
        SeqPair &p = b.sp[q];
        p.id = q;
        p.idr = (int)b.ref.size();
        p.idq = (int)b.qer.size();
        p.len1 = len1;
        p.len2 = len2;
        p.h0 = 10;
        for (int i = 0; i < len1; i++) b.ref.push_back((uint8_t)((q + i) & 3));
        for (int i = 0; i < len2; i++) b.qer.push_back((uint8_t)((q + i) & 3));
    }
    b.ref.resize(b.ref.size() + 4096, 0);
    b.qer.resize(b.qer.size() + 4096, 0);
    return b;
}

// Runs one getScores call on a batch whose pair 0 is out of range and returns
// the child's stderr; requires exit status 1.
std::string run_out_of_range(const LenTier &t, int width, bool compact, bool bad_len1)
{
    const int max_len = width == 8 ? MAX_SEQ_LEN8 : MAX_SEQ_LEN16;
    bwa_tests::TempDir dir("bsw_len_range");
    const std::string err = dir.file("err");
    const int status = bwa_tests::run_in_child([&] {
        int8_t mat[25];
        for (int i = 0; i < 5; i++)
            for (int j = 0; j < 5; j++) mat[i * 5 + j] = (i == 4 || j == 4) ? -1 : (i == j ? 1 : -4);
        std::unique_ptr<IBandedPairWiseSW> k(t.make(6, 1, 6, 1, 100, 5, mat, 1, 4, 1));
        k->set_lane_compaction(compact ? 2 : 0, 0);
        k->set_lane_compaction16(compact ? 2 : 0, 4);
        Batch b = make_batch(max_len, bad_len1);
        if (width == 8) k->getScores8(b.sp.data(), b.ref.data(), b.qer.data(), kPairs, 1, 100);
        else            k->getScores16(b.sp.data(), b.ref.data(), b.qer.data(), kPairs, 1, 100);
        _exit(2);   // an out-of-range pair must never be scored
    }, err.c_str());
    CHECK(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    return dir.read("err");
}

}  // namespace

TEST_CASE("bandedSWA drivers exit 1 on a pair longer than their rows"
          * doctest::test_suite("unit/bandedswa")) {
    const std::vector<LenTier> tiers = host_tiers();
    REQUIRE(!tiers.empty());
    for (const LenTier &t : tiers) {
        for (const int width : {8, 16}) {
            for (const bool compact : {false, true}) {
                for (const bool bad_len1 : {true, false}) {
                    CAPTURE(t.name);
                    CAPTURE(width);
                    CAPTURE(compact);
                    CAPTURE(bad_len1);
                    const int max_len = width == 8 ? MAX_SEQ_LEN8 : MAX_SEQ_LEN16;
                    const std::string got = run_out_of_range(t, width, compact, bad_len1);
                    const std::string want =
                        std::string(bad_len1 ? "(len1) " : "(len2) ") + std::to_string(max_len) +
                        " for pair 0 is out of range [0, MAX_SEQ_LEN" + std::to_string(width) + "=" +
                        std::to_string(max_len) + ")\n";
                    CHECK(got.find("bandedSWA: ") != std::string::npos);
                    CHECK(got.size() >= want.size());
                    CHECK(got.compare(got.size() - std::min(got.size(), want.size()), want.size(), want) == 0);
                }
            }
        }
    }
}

#endif  // HAVE_BSW_VECTOR_8_16
