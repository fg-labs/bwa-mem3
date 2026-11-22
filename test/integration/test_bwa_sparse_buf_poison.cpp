// test/integration/test_bwa_sparse_buf_poison.cpp -- the banded-extension kernels on reused
// pool buffers (src/bwa_sparse_buf.h): the pool hands a freed buffer, with its last user's data,
// to the next request, so the kernels must write every DP and staging cell before they read it.
// It fills and frees buffers of every kernel size of every tier, tens of MB per kernel run, and
// runs every kernel tier the host supports, so it runs here rather than with the pool's own unit
// tests (test/unit/test_bwa_sparse_buf.cpp).

#include "doctest/doctest.h"

#include "bwa_sparse_buf.h"
#include "bandedSWA.h"   // the kernels whose buffers the pool serves (MAX_SEQ_LEN*)
#include "bsw_batch.h"
#include "x86_tier_caps.h"   // bwa_tests::host_runs_avx512bw_kernels

#include <cstdint>
#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace {

using Factory = IBandedPairWiseSW *(*)(int, int, int, int, int, int, const int8_t *, int8_t, int8_t, int);

#if defined(__aarch64__)
IBandedPairWiseSW *make_neon(int o_del, int e_del, int o_ins, int e_ins, int zdrop, int end_bonus,
                             const int8_t *mat, int8_t a, int8_t b, int nthreads)
{
    return new BandedPairWiseSW(o_del, e_del, o_ins, e_ins, zdrop, end_bonus, mat, a, b, nthreads);
}
#endif

/* Every kernel tier this host runs, through its own factory: a kernel object built directly
 * is the build's baseline tier, which BWAMEM3_FORCE_TIER does not change. */
std::vector<std::pair<std::string, Factory>> host_tiers()
{
    std::vector<std::pair<std::string, Factory>> ts;
#if defined(__aarch64__)
    ts.push_back({"neon", make_neon});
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

/* Fill with `byte` and free pool buffers of every size a one-thread kernel object or 16-bit
 * call asks for on any tier (the DP slab: 4 x 8-bit + 4 x 16-bit rails; the 16-bit SoA staging
 * buffers), so the next kernel built or called reuses junk. Every tier's sizes, since every tier
 * the host runs is tested, not only the one this file's SIMD widths match. Two of each:
 * a call takes two staging buffers, and the pool hands out the first best fit in the order it
 * holds them, which is the order these were taken in, so the next requests get these. Largest
 * first, so a larger buffer an earlier kernel left in the pool is taken, and filled whole, by a
 * request of its own size rather than by a smaller one that would fill only its prefix. Returns
 * whether every buffer is a pool mapping: a heap fallback (no BWA_SPARSE_MMAP, or a failed
 * mapping) frees them to the C heap, so the next requests need not get them back. */
bool poison_kernel_sizes(unsigned char byte)
{
    std::vector<std::pair<void *, size_t>> held;
    bool mapped = true;
    for (size_t w8 : {64, 32, 16}) {
        const size_t w16 = w8 / 2;
        const size_t sz8 = (size_t) MAX_SEQ_LEN8 * w8, sz16 = (size_t) MAX_SEQ_LEN16 * w16 * sizeof(int16_t);
        for (size_t bytes : {4 * sz8 + 4 * sz16, sz16})
            for (int k = 0; k < 2; k++) {
                void *p = bwa_sparse_alloc(bytes);
                REQUIRE(p != nullptr);
                held.push_back({p, bytes});
            }
    }
    for (auto &h : held) {
        mapped = mapped && bwa_sparse_is_mapped(h.first);
        memset(h.first, byte, h.second);
        bwa_sparse_free(h.first);
    }
    return mapped;
}

/* Score `pairs` at `width` on a kernel object of the tier `make` builds after poisoning the pool
 * with `byte` (0: a zeroed pool, as fresh mappings are), filling the object's own DP slab with
 * `byte` whatever buffer the pool gave it, and poisoning the pool again before the call's own
 * staging buffers. Clears `*mapped` if a poisoned buffer was not a pool mapping. */
std::vector<bwa_tests::ExtResult> score_on_poisoned(Factory make, const bwa_tests::ExtScoring &sc,
                                                    const std::vector<const bwa_tests::ExtPair *> &pairs,
                                                    int width, int w, unsigned char byte, bool *mapped)
{
    *mapped = poison_kernel_sizes(byte) && *mapped;
    std::unique_ptr<IBandedPairWiseSW> bsw(make(sc.o_del, sc.e_del, sc.o_ins, sc.e_ins, sc.zdrop, sc.pen_clip,
                                                sc.mat, (int8_t) sc.a, (int8_t) sc.b, 1));
    const BswScratch slab = bsw->scratch();
    REQUIRE(slab.base != nullptr);
    memset(slab.base, byte, slab.bytes);
    // The 8- and 16-bit compaction drivers (on by default on NEON, AVX2 and AVX-512BW, the AVX2
    // 8-bit one for every call) keep their own buffers, so turn both off: the plain kernels run
    // in the pooled DP slab and staging buffers on every tier.
    bsw->set_lane_compaction(0, BSW_COMPACT_MIN_W_DEFAULT);
    bsw->set_lane_compaction16(0, 3);
    *mapped = poison_kernel_sizes(byte) && *mapped;
    return bwa_tests::score_bsw_batch(*bsw, pairs, width, w);
}

}  // namespace

TEST_CASE("bwa_sparse_alloc: kernels built and run on reused, junk-filled buffers score as on zeroed ones"
          * doctest::test_suite("integration/bwa_sparse_buf")) {
    // The pool hands a freed buffer, with its last user's data, to the next request; the kernels
    // must write every DP and staging cell before they read it. Every result field must match
    // the run on zeroed buffers (the same kernel and inputs, so the same lanes stop), and the
    // zeroed run must match the scalar kernel, an independent oracle (compaction is off, so no
    // field is exempt).
    bwa_tests::ExtScoring sc;
    sc.a = 1; sc.b = 4; sc.o_del = 6; sc.e_del = 1; sc.o_ins = 6; sc.e_ins = 1; sc.pen_clip = 5; sc.zdrop = 100;
    sc.fill_mat();
    std::mt19937_64 rng(0x5BA75EEDull);
    const auto tiers = host_tiers();
    REQUIRE(!tiers.empty());
    std::string names;
    for (const auto &t : tiers) names += " " + t.first;
    MESSAGE("kernel tiers checked:" << names);
    bool mapped = true;
    for (int width : {8, 16}) {
        CAPTURE(width);
        std::vector<bwa_tests::ExtPair> batch;
        for (int q = 0; q < 200; q++) {
            bwa_tests::ExtPair p;
            const int len = width == 8 ? 20 + (int) (rng() % 80) : 50 + (int) (rng() % 1500);
            p.target.resize(len + (int) (rng() % 40));
            for (auto &c : p.target) c = (uint8_t) (rng() % 4);
            p.query.assign(p.target.begin(), p.target.begin() + len);
            for (auto &c : p.query) if (rng() % 12 == 0) c = (uint8_t) (rng() % 5);   // mismatches and N
            if (rng() % 4 == 0) p.query.erase(p.query.begin() + (long) (rng() % (p.query.size() - 1)));
            p.h0 = width == 8 ? 1 + (int) (rng() % 40) : 1 + (int) (rng() % 400);
            batch.push_back(p);
        }
        std::vector<const bwa_tests::ExtPair *> ptrs;
        for (const auto &p : batch) ptrs.push_back(&p);
        // The whole batch, and a batch of two (fewer pairs than one SIMD block).
        std::vector<const bwa_tests::ExtPair *> few(ptrs.begin(), ptrs.begin() + 2);
        std::vector<bwa_tests::ExtResult> scalar[2];   // per w, for the whole batch
        for (int wi = 0; wi < 2; wi++)
            for (const auto *p : ptrs) scalar[wi].push_back(bwa_tests::run_mem3_scalar(sc, *p, wi ? 100 : 20));
        for (const auto &tier : tiers) {
            CAPTURE(tier.first);
            for (const auto *set : {&ptrs, &few}) {
                for (int w : {20, 100}) {
                    CAPTURE(w);
                    CAPTURE(set->size());
                    const auto zeroed = score_on_poisoned(tier.second, sc, *set, width, w, 0x00, &mapped);
                    int off = 0;
                    for (size_t q = 0; q < set->size(); q++) off += !(zeroed[q] == scalar[w == 100][q]);
                    CHECK(off == 0);
                    for (unsigned char byte : {(unsigned char) 0xA5, (unsigned char) 0x7F}) {
                        CAPTURE((int) byte);
                        const auto junk = score_on_poisoned(tier.second, sc, *set, width, w, byte, &mapped);
                        int bad = 0;
                        for (size_t q = 0; q < set->size(); q++) bad += !(junk[q] == zeroed[q]);
                        CHECK(bad == 0);
                    }
                }
            }
        }
    }
    // Each kernel object's DP slab is filled directly, so that holds on any build; reuse of the
    // poisoned staging buffers needs the pool's own mappings.
    if (!mapped)
        MESSAGE("SKIP: the pool fell back to the C heap here, so reuse of the poisoned staging "
                "buffers was not checked (the DP slab was)");
}
