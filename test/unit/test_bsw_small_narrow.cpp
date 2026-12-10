// test/unit/test_bsw_small_narrow.cpp -- the AVX-512BW tier's small extension-call
// routing (BswSmallNarrow, src/bsw_small_narrow.h) and its host gate
// (bwa3_cpu_splits_512 / bwa3_bsw_small_narrow_parse_env, src/simd_dispatch.h).
//
// The wrapper's output equals either kernel's (each pair's result depends only on
// that pair), so no output comparison can see a wrong boundary; it would only lose
// or waste time. These cases pin the boundary, that each call is forwarded once
// with its arguments unchanged, that the narrow object is built lazily and gets
// the setup calls made before it existed, that counters sum over both
// objects, and that the object the last call ran on answers lane_compaction8_ran. Portable: the
// routing is plain C++, so it runs on every build. One more case, on x86 hosts that run the
// AVX-512BW kernels, wraps the real AVX-512BW kernel around the real AVX2 one, as the factory does
// on Zen 4, and requires every call size's results equal to the plain AVX-512BW kernel's: every
// field, or as the callers read them where either 8-bit call ran a compaction driver, whose exact
// lane stop may leave a clipped lane's gscore / gtle at the stop (bwa_tests::same_result). (The
// AVX-512 CI step requires that tier by name.) The narrow object runs in
// the wide object's scratch slab: the portable cases check that the factory is handed that slab,
// and the real-kernel cases that the AVX2 kernel takes it, that results do not depend on what the
// slab holds between calls, and that a slab too small or misaligned for it is refused.

#include "doctest/doctest.h"
#include "bsw_small_narrow.h"
#include "simd_dispatch.h"
#include "rescue_env.h"   /* rescue_env_toggle */

#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <vector>

#if HAVE_BSW_VECTOR_8_16 && (defined(__x86_64__) || defined(__i386__))
#include "bsw_compact_tiers.h"
#endif

namespace {

struct Call {
    int width;   // 8 or 16
    int32_t n;
    uint16_t nthreads;
    int32_t w;
    const void *pairs, *ref, *qer;
};

struct Setup {
    bool guard = false;
    int wrapper_calls = 0;
    int lane_slack = -1;
    int cpg[3] = {0, 0, 0};
    int lc[2] = {0, 0};
    int lc16[2] = {0, 0};
};

class Recorder final : public IBandedPairWiseSW {
public:
    /* scalar: what scalarBandedSWA returns, distinct per object so a test can tell which one
     * answered. */
    Recorder(std::vector<Call> *calls, Setup *setup, uint64_t cells, int scalar = 7)
        : calls_(calls), setup_(setup), cells_(cells), scalar_(scalar) {}
    int scalarBandedSWA(int, const uint8_t *, int, const uint8_t *, int32_t, int, int *, int *,
                        int *, int *, int *) override { return scalar_; }
    void scalarBandedSWAWrapper(SeqPair *, uint8_t *, uint8_t *, int, int, int32_t) override {
        ++setup_->wrapper_calls;
    }
    void getScores8(SeqPair *p, uint8_t *r, uint8_t *q, int32_t n, uint16_t t,
                    int32_t w) override { calls_->push_back({8, n, t, w, p, r, q}); }
    void getScores16(SeqPair *p, uint8_t *r, uint8_t *q, int32_t n, uint16_t t,
                     int32_t w) override { calls_->push_back({16, n, t, w, p, r, q}); }
    uint64_t sw_cells() const override { return cells_; }
    /* A slab to lend, distinct per object (never dereferenced by a Recorder). */
    BswScratch scratch() const override {
        return BswScratch(const_cast<char *>(slab_), sizeof slab_);
    }
    void set_guard_overshoot(bool on) override { setup_->guard = on; }
    void set_lane_band_slack(int s) override { setup_->lane_slack = s; }
    int lane_band_slack() const override { return setup_->lane_slack; }
    void set_meth_cpg(int a, int b, int c) override {
        setup_->cpg[0] = a; setup_->cpg[1] = b; setup_->cpg[2] = c;
    }
    void set_lane_compaction(int g, int m) override { setup_->lc[0] = g; setup_->lc[1] = m; }
    BswCompactCounts lane_compaction_counts() const override {
        BswCompactCounts c; c.superblocks = cells_; c.moves = 1; return c;
    }
    BswScoreDomainCounts bsw8_score_domain_counts() const override {
        BswScoreDomainCounts c; c.signed_batches = cells_; c.unsigned_batches = 2; return c;
    }
    void set_lane_compaction16(int g, int r) override { setup_->lc16[0] = g; setup_->lc16[1] = r; }
    BswCompactCounts lane_compaction16_counts() const override {
        BswCompactCounts c; c.retired = cells_; c.xstops = 3; return c;
    }
    /* As a kernel answers it: whether this object's own last call was an 8-bit one. */
    bool lane_compaction8_ran() const override { return !calls_->empty() && calls_->back().width == 8; }
private:
    std::vector<Call> *calls_;
    Setup *setup_;
    uint64_t cells_;
    int scalar_;
    char slab_[64] = {0};
};

}  // namespace

TEST_CASE("BswSmallNarrow: calls up to the bounds run on the narrow kernel"
          * doctest::test_suite("unit/bsw")) {
    std::vector<Call> wide, narrow;
    Setup ws, ns;
    int built = 0;
    BswScratch offered;
    Recorder *const wide_obj = new Recorder(&wide, &ws, 10);
    BswSmallNarrow k(wide_obj,
                     [&](BswScratch scratch) {
                         ++built;
                         offered = scratch;
                         return new Recorder(&narrow, &ns, 5, 9);
                     },
                     kBswNarrowMax8, kBswNarrowMax16);
    /* The wrapper lends the wide object's slab, and nothing else. */
    CHECK(k.scratch().base == wide_obj->scratch().base);
    CHECK(k.scratch().bytes == wide_obj->scratch().bytes);
    SeqPair pairs[1];
    uint8_t ref[1], qer[1];

    /* Large calls never build the narrow object. */
    k.getScores8(pairs, ref, qer, 65, 4, 100);
    k.getScores16(pairs, ref, qer, 33, 4, 100);
    CHECK(!k.has_narrow());
    CHECK(built == 0);
    CHECK(k.sw_cells() == 10);

    struct Case { int width; int32_t n; bool to_narrow; };
    const Case cases[] = {
        {8, 1, true},   {8, 63, true},  {8, 64, true},  {8, 65, false}, {8, 128, false},
        {16, 1, true},  {16, 32, true}, {16, 33, false}, {16, 64, false},
    };
    for (const Case &c : cases) {
        CAPTURE(c.width);
        CAPTURE(c.n);
        const size_t nw = wide.size(), nn = narrow.size();
        if (c.width == 8) k.getScores8(pairs, ref, qer, c.n, 3, 50);
        else              k.getScores16(pairs, ref, qer, c.n, 3, 50);
        std::vector<Call> &to = c.to_narrow ? narrow : wide;
        CHECK(wide.size() == nw + (c.to_narrow ? 0 : 1));
        CHECK(narrow.size() == nn + (c.to_narrow ? 1 : 0));
        const Call &got = to.back();
        CHECK(got.width == c.width);
        /* the object that ran the call answers lane_compaction8_ran, not the other one */
        CHECK(k.lane_compaction8_ran() == (c.width == 8));
        CHECK(got.n == c.n);
        CHECK(got.nthreads == 3);
        CHECK(got.w == 50);
        CHECK(got.pairs == pairs);
        CHECK(got.ref == ref);
        CHECK(got.qer == qer);
    }
    /* Widths interleaved across the objects, so the two objects' own answers differ: a narrow
     * 16-bit call right after a wide 8-bit one (the wide object answers true, the wrapper must
     * answer false), then a wide 8-bit call right after it (the narrow object answers false, the
     * wrapper must answer true). A wrapper that asked either object regardless of which one ran
     * the last call fails one of the two. */
    k.getScores8(pairs, ref, qer, 65, 3, 50);
    CHECK(k.lane_compaction8_ran());
    k.getScores16(pairs, ref, qer, 1, 3, 50);
    CHECK(narrow.back().width == 16);
    CHECK(wide.back().width == 8);
    CHECK(!k.lane_compaction8_ran());
    k.getScores8(pairs, ref, qer, 65, 3, 50);
    CHECK(narrow.back().width == 16);
    CHECK(wide.back().width == 8);
    CHECK(k.lane_compaction8_ran());
    CHECK(built == 1);
    /* The factory was handed the wide object's scratch slab for the narrow object to run in. */
    CHECK(offered.base == wide_obj->scratch().base);
    CHECK(offered.bytes == wide_obj->scratch().bytes);
    /* This narrow object (a Recorder) kept its own slab, and the wrapper reports that. */
    CHECK(!k.narrow_shares_scratch());
    CHECK(k.sw_cells() == 15);
    CHECK(k.lane_compaction_counts().superblocks == 15);
    CHECK(k.lane_compaction_counts().moves == 2);
    CHECK(k.lane_compaction16_counts().retired == 15);
    CHECK(k.lane_compaction16_counts().xstops == 6);
    CHECK(k.bsw8_score_domain_counts().signed_batches == 15);
    CHECK(k.bsw8_score_domain_counts().unsigned_batches == 4);
    /* The scalar entry points stay on the wide object even once the narrow one exists. */
    CHECK(k.scalarBandedSWA(0, qer, 0, ref, 0, 0, nullptr, nullptr, nullptr, nullptr,
                            nullptr) == 7);
    k.scalarBandedSWAWrapper(pairs, ref, qer, 1, 1, 50);
    CHECK(ws.wrapper_calls == 1);
    CHECK(ns.wrapper_calls == 0);
}

TEST_CASE("BswSmallNarrow: setup made before the narrow object exists is replayed onto it"
          * doctest::test_suite("unit/bsw")) {
    std::vector<Call> wide, narrow;
    Setup ws, ns;
    BswSmallNarrow k(new Recorder(&wide, &ws, 0),
                     [&](BswScratch) { return new Recorder(&narrow, &ns, 0); }, kBswNarrowMax8,
                     kBswNarrowMax16);
    k.set_guard_overshoot(true);
    k.set_meth_cpg(5, 3, -2);
    k.set_lane_compaction(4, 100);
    k.set_lane_compaction16(2, 64);
    k.set_lane_band_slack(5);
    CHECK(ws.guard);
    CHECK(!ns.guard);
    /* The wide object gets every setup argument at once, before the narrow one exists. */
    CHECK(ws.cpg[0] == 5);
    CHECK(ws.cpg[1] == 3);
    CHECK(ws.cpg[2] == -2);
    CHECK(ws.lc[0] == 4);
    CHECK(ws.lc[1] == 100);
    CHECK(ws.lc16[0] == 2);
    CHECK(ws.lc16[1] == 64);
    CHECK(ws.lane_slack == 5);
    CHECK(ns.lane_slack == -1);

    SeqPair pairs[1];
    uint8_t ref[1], qer[1];
    k.getScores16(pairs, ref, qer, 2, 1, 10);
    CHECK(k.has_narrow());
    CHECK(ns.guard);
    CHECK(ns.cpg[0] == 5);
    CHECK(ns.cpg[1] == 3);
    CHECK(ns.cpg[2] == -2);
    CHECK(ns.lc[0] == 4);
    CHECK(ns.lc[1] == 100);
    CHECK(ns.lc16[0] == 2);
    CHECK(ns.lc16[1] == 64);
    CHECK(ns.lane_slack == 5);
    CHECK(k.lane_band_slack() == 5);

    /* Setup after the narrow object exists reaches both. */
    k.set_guard_overshoot(false);
    k.set_lane_compaction(6, 20);
    k.set_lane_band_slack(-3);
    CHECK(ws.lane_slack == -1);
    CHECK(ns.lane_slack == -1);
    CHECK(k.lane_band_slack() == -1);
    CHECK(!ws.guard);
    CHECK(!ns.guard);
    CHECK(ws.lc[0] == 6);
    CHECK(ws.lc[1] == 20);
    CHECK(ns.lc[0] == 6);
    CHECK(ns.lc[1] == 20);
    k.set_meth_cpg(1, 2, 3);
    CHECK(ws.cpg[0] == 1);
    CHECK(ws.cpg[1] == 2);
    CHECK(ws.cpg[2] == 3);
    CHECK(ns.cpg[0] == 1);
    CHECK(ns.cpg[1] == 2);
    CHECK(ns.cpg[2] == 3);
    k.set_lane_compaction16(3, 32);
    CHECK(ws.lc16[0] == 3);
    CHECK(ws.lc16[1] == 32);
    CHECK(ns.lc16[0] == 3);
    CHECK(ns.lc16[1] == 32);
}

/* The production bounds are one AVX-512BW lane group per width (the boundary cases above pin
 * the routing at exactly these values). */
static_assert(kBswNarrowMax8 == 64, "one AVX-512BW 8-bit lane group");
static_assert(kBswNarrowMax16 == 32, "one AVX-512BW 16-bit lane group");

TEST_CASE("bwa3_cpu_splits_512: only AMD family 0x19 (Zen 4)"
          * doctest::test_suite("unit/bsw")) {
    CHECK(bwa3_cpu_splits_512(1, 0x19u));
    CHECK_FALSE(bwa3_cpu_splits_512(1, 0x1au));   // Zen 5: full 512-bit datapath
    CHECK_FALSE(bwa3_cpu_splits_512(1, 0x17u));   // Zen 2: no AVX-512
    CHECK_FALSE(bwa3_cpu_splits_512(0, 0x19u));   // not AMD
    CHECK_FALSE(bwa3_cpu_splits_512(0, 0x6u));    // Intel
}

TEST_CASE("bwa3_kswv_avx2_rowpair: on for AMD, size-gated on Intel, BWA3_RESCUE_ROWPAIR overrides both ways"
          * doctest::test_suite("unit/kswv")) {
    const int64_t gate = KSWV_AVX2_ROWPAIR_INTEL_MIN_LPAC;
    CHECK(bwa3_kswv_avx2_rowpair_default(1, 0));             // AMD: on whatever the reference
    CHECK(bwa3_kswv_avx2_rowpair_default(1, 46709983));
    CHECK(bwa3_kswv_avx2_rowpair_default(1, 3099922541LL));
    CHECK_FALSE(bwa3_kswv_avx2_rowpair_default(0, 0));       // Intel, reference unknown: off
    CHECK_FALSE(bwa3_kswv_avx2_rowpair_default(0, -1));
    CHECK_FALSE(bwa3_kswv_avx2_rowpair_default(0, 46709983)); // Intel, chr21: off
    CHECK_FALSE(bwa3_kswv_avx2_rowpair_default(0, gate - 1));
    CHECK(bwa3_kswv_avx2_rowpair_default(0, gate));           // Intel, at the gate: on
    CHECK(bwa3_kswv_avx2_rowpair_default(0, 3099922541LL));   // Intel, hg38: on
    /* kswv.cpp reads BWA3_RESCUE_ROWPAIR over this default with rescue_env_toggle. */
    CHECK(rescue_env_toggle(nullptr, 1) == 1);   // unset: the host default
    CHECK(rescue_env_toggle(nullptr, 0) == 0);
    CHECK(rescue_env_toggle("", 1) == 1);        // empty: the host default
    CHECK(rescue_env_toggle("", 0) == 0);
    for (const char *on : {"1", "2", "on", "off", " 0", "10"}) {   // not starting with '0': on
        CHECK(rescue_env_toggle(on, 0) == 1);   // forced on, on Intel
        CHECK(rescue_env_toggle(on, 1) == 1);
    }
    for (const char *off : {"0", "00", "01", "0 "}) {   // starting with '0': off, as rescue_env_on
        CHECK(rescue_env_toggle(off, 1) == 0);   // forced off, on AMD
        CHECK(rescue_env_toggle(off, 0) == 0);
    }
}

// The AVX-512BW u8 --meth additive code defaults on for the AMD models it was measured on only:
// Zen 4 and Zen 5. Pure, so it runs on every build.
TEST_CASE("bwa3_kswv_avx512_addc_default: on for AMD Zen 4 and Zen 5 only"
          * doctest::test_suite("unit/kswv")) {
    CHECK(bwa3_kswv_avx512_addc_default(1, 0x19, 0x11));          // Zen 4 (EPYC 9R14, measured)
    CHECK(bwa3_kswv_avx512_addc_default(1, 0x19, 0x61));          // Zen 4 client
    CHECK(bwa3_kswv_avx512_addc_default(1, 0x1A, 0x02));          // Zen 5 (measured)
    CHECK(bwa3_kswv_avx512_addc_default(1, 0x1A, 0x44));          // Zen 5 client
    CHECK_FALSE(bwa3_kswv_avx512_addc_default(1, 0x19, 0x01));    // Zen 3: no AVX-512
    CHECK_FALSE(bwa3_kswv_avx512_addc_default(1, 0x1A, 0x50));    // Zen 6: not measured
    CHECK_FALSE(bwa3_kswv_avx512_addc_default(1, 0x17, 0x31));    // Zen 2: not measured
    CHECK_FALSE(bwa3_kswv_avx512_addc_default(0, 6, 0x8F));       // Sapphire Rapids: a loss
    CHECK_FALSE(bwa3_kswv_avx512_addc_default(0, 0x19, 0x11));    // not AMD
}

#if defined(__x86_64__) || defined(__i386__)
TEST_CASE("bwa3_kswv_avx512_addc: BWA3_RESCUE_ADDC512 overrides the host default both ways"
          * doctest::test_suite("unit/kswv")) {
    CHECK(bwa3_kswv_avx512_addc_resolve(nullptr, 1) == 1);  // unset: the host default
    CHECK(bwa3_kswv_avx512_addc_resolve(nullptr, 0) == 0);
    CHECK(bwa3_kswv_avx512_addc_resolve("", 1) == 1);       // empty: the host default
    CHECK(bwa3_kswv_avx512_addc_resolve("", 0) == 0);
    CHECK(bwa3_kswv_avx512_addc_resolve("1", 0) == 1);      // forced on, on Intel
    CHECK(bwa3_kswv_avx512_addc_resolve("0", 1) == 0);      // forced off, on AMD
    for (const char *bad : {"2", "yes", "00", "1 ", "on"}) {  // not exactly 0 or 1: the host default
        CAPTURE(std::string(bad));
        CHECK(bwa3_kswv_avx512_addc_resolve(bad, 0) == 0);
        CHECK(bwa3_kswv_avx512_addc_resolve(bad, 1) == 1);
    }
}
#endif

TEST_CASE("bwa3_bsw_small_narrow_parse_env" * doctest::test_suite("unit/bsw")) {
    CHECK(bwa3_bsw_small_narrow_parse_env(nullptr) == -1);
    CHECK(bwa3_bsw_small_narrow_parse_env("") == -1);
    CHECK(bwa3_bsw_small_narrow_parse_env("0") == 0);
    CHECK(bwa3_bsw_small_narrow_parse_env("1") == 1);
    CHECK(bwa3_bsw_small_narrow_parse_env("2") == -2);
    CHECK(bwa3_bsw_small_narrow_parse_env("yes") == -2);
    CHECK(bwa3_bsw_small_narrow_parse_env("10") == -2);
}

/* A real kernel object of this build, run in the scratch slab it is handed when the constructor
 * accepts it: the AVX2 kernel on x86 (the one BswSmallNarrow builds this way), the build's only
 * kernel elsewhere. NULL when the host cannot run it. */
static std::unique_ptr<IBandedPairWiseSW> kernel_in(void *base, size_t bytes) {
    static const int8_t mat[25] = {1, -4, -4, -4, -1, -4, 1,  -4, -4, -1, -4, -4, 1,
                                   -4, -1, -4, -4, -4, 1,  -1, -1, -1, -1, -1, -1};
#if defined(__x86_64__) || defined(__i386__)
    if (!__builtin_cpu_supports("avx2")) return nullptr;
    return std::unique_ptr<IBandedPairWiseSW>(
        make_bsw_kernel_m_scratch_avx2(6, 1, 6, 1, 100, 5, mat, 1, 4, 1, 5, base, bytes));
#else
    return std::unique_ptr<IBandedPairWiseSW>(
        new BandedPairWiseSW(6, 1, 6, 1, 100, 5, mat, 1, 4, 1, 5, BswScratch(base, bytes)));
#endif
}

TEST_CASE("BandedPairWiseSW: a kernel borrows a scratch slab only when it fits and is aligned"
          * doctest::test_suite("unit/bsw")) {
    /* What the kernel needs: the slab it allocates when it is given none. */
    const std::unique_ptr<IBandedPairWiseSW> own = kernel_in(nullptr, 0);
    if (own == nullptr) {
        MESSAGE("SKIP: this host does not run the AVX2 kernels");
        return;
    }
    const size_t need = own->scratch().bytes;
    REQUIRE(own->scratch().base != nullptr);
    REQUIRE(need > 64);

    struct Free { void operator()(void *p) const { _mm_free(p); } };
    const std::unique_ptr<void, Free> slab(_mm_malloc(need + 64, 64));
    REQUIRE(slab != nullptr);
    char *const base = static_cast<char *>(slab.get());

    /* Exactly large enough, or larger: borrowed, and it reports its own layout's size. */
    CHECK(kernel_in(base, need)->scratch().base == base);
    CHECK(kernel_in(base, need + 64)->scratch().base == base);
    CHECK(kernel_in(base, need + 64)->scratch().bytes == need);
    /* One byte short: its layout would run past the end, so it allocates its own. */
    const std::unique_ptr<IBandedPairWiseSW> short_loan = kernel_in(base, need - 1);
    REQUIRE(short_loan->scratch().base != nullptr);
    CHECK(short_loan->scratch().base != base);
    CHECK(short_loan->scratch().bytes == need);
    /* Not 64-byte aligned: the kernels load and store the slab aligned, so it allocates its own. */
    const std::unique_ptr<IBandedPairWiseSW> misaligned = kernel_in(base + 1, need);
    REQUIRE(misaligned->scratch().base != nullptr);
    CHECK(misaligned->scratch().base != base + 1);
    CHECK(misaligned->scratch().bytes == need);
    CHECK((reinterpret_cast<uintptr_t>(misaligned->scratch().base) & 63) == 0);
    /* A size without an address, or neither: it allocates its own. */
    CHECK(kernel_in(nullptr, need)->scratch().base != nullptr);
}

TEST_CASE("BWA3_RESCUE_KSWV_NARROW's grammar: on unless it starts with '0'"
          * doctest::test_suite("unit/kswv")) {
    /* bwa3_kswv_small_narrow_enabled reads it once as rescue_env_toggle(value, 1). */
    CHECK(rescue_env_toggle(nullptr, 1) == 1);   // unset: on
    CHECK(rescue_env_toggle("", 1) == 1);        // empty: on
    for (const char *on : {"1", "2", "off", "no", " 0"}) CHECK(rescue_env_toggle(on, 1) == 1);
    for (const char *off : {"0", "00", "0x"}) CHECK(rescue_env_toggle(off, 1) == 0);
}

#if HAVE_BSW_VECTOR_8_16 && (defined(__x86_64__) || defined(__i386__))
TEST_CASE("BswSmallNarrow: the AVX-512BW kernel around the AVX2 one equals the AVX-512BW kernel"
          * doctest::test_suite("unit/bsw")) {
    Factory avx2 = nullptr, avx512 = nullptr;
    for (const BswCompactTier &t : bsw_compacting_tiers("BswSmallNarrow on the real kernels")) {
        if (t.name == "avx2") avx2 = t.make;
        if (t.name == "avx512bw") avx512 = t.make;
    }
    if (avx2 == nullptr || avx512 == nullptr) {
        MESSAGE("SKIP: this host does not run both the AVX2 and the AVX-512BW kernels");
        return;
    }
    const bwa_tests::ExtScoring sc = scoring(1, 4, 6, 1, 6, 1, 100, 5);
    auto make = [&](Factory f) {
        return f(sc.o_del, sc.e_del, sc.o_ins, sc.e_ins, sc.zdrop, sc.pen_clip, sc.mat, (int8_t) sc.a,
                 (int8_t) sc.b, 1);
    };
    /* Pairs inside the 8-bit envelope (h0 + query length < 253 at -A 1): a target, a query from its
     * start with a few substitutions, and a seed score. */
    std::mt19937_64 rng(0x5A11A770ull);
    std::vector<bwa_tests::ExtPair> pairs(200);
    for (bwa_tests::ExtPair &p : pairs) {
        p.target.resize(40 + rng() % 100);
        for (auto &c : p.target) c = (uint8_t) (rng() % 4);
        p.query.assign(p.target.begin(), p.target.begin() + 20 + (long) (rng() % 20));
        for (int k = 0; k < 3; k++) p.query[rng() % p.query.size()] = (uint8_t) (rng() % 4);
        p.h0 = 1 + (int) (rng() % 60);
    }
    /* The AVX2 kernel as the factory builds it on Zen 4: in the scratch slab it is handed. */
    auto make_avx2_in = [&](BswScratch scratch) {
        return make_bsw_kernel_m_scratch_avx2(sc.o_del, sc.e_del, sc.o_ins, sc.e_ins, sc.zdrop,
                                              sc.pen_clip, sc.mat, (int8_t) sc.a, (int8_t) sc.b, 1,
                                              5, scratch.base, scratch.bytes);
    };
    /* Overwrites the whole slab, as the other kernel's call (or anything else) might leave it:
     * a different byte each time, cycling through the extremes of both score widths and domains
     * (a memset keeps the case inside the unit-test time budget; the slab is several MB). */
    int scribbles = 0;
    auto scribble = [&](BswScratch s) {
        static const int fill[] = {0xFF, 0x80, 0x7F, 0x01, 0xA5, 0x00};
        memset(s.base, fill[scribbles++ % 6], s.bytes);
    };
    /* Two legs. With lane compaction at its default, the compaction drivers score most calls in
     * their own thread-local buffers, not in the slab. With it off on both objects (and on the
     * reference), every call runs the plain kernels, which keep their DP rows in the slab, so the
     * AVX2 object scores in the AVX-512BW object's scribbled slab. */
    for (bool compact : {true, false})
    for (int width : {8, 16}) {
        const int bound = width == 8 ? kBswNarrowMax8 : kBswNarrowMax16;
        BswSmallNarrow k(make(avx512), make_avx2_in, kBswNarrowMax8, kBswNarrowMax16);
        const std::unique_ptr<IBandedPairWiseSW> plain(make(avx512));
        if (!compact) {
            k.set_lane_compaction(0, BSW_COMPACT_MIN_W_DEFAULT);
            k.set_lane_compaction16(0, BSW16_COMPACT_ROWS_DEFAULT);
            plain->set_lane_compaction(0, BSW_COMPACT_MIN_W_DEFAULT);
            plain->set_lane_compaction16(0, BSW16_COMPACT_ROWS_DEFAULT);
        }
        REQUIRE(k.scratch().base != nullptr);
        /* Small and large calls alternate, so each kernel runs in a slab the other one (and the
         * scribble) has just written. */
        for (int n : {1, bound + 1, bound / 2, 200, bound, bound + 1, 3}) {
            CAPTURE(compact);
            CAPTURE(width);
            CAPTURE(n);
            std::vector<const bwa_tests::ExtPair *> ptrs;
            for (int q = 0; q < n; q++) ptrs.push_back(&pairs[q]);
            for (int w : {31, 100}) {
                scribble(k.scratch());
                const std::vector<bwa_tests::ExtResult> got = bwa_tests::score_bsw_batch(k, ptrs, width, w);
                const bool got_stops = bwa_tests::bsw8_may_stop(k, width);
                const std::vector<bwa_tests::ExtResult> ref = bwa_tests::score_bsw_batch(*plain, ptrs, width, w);
                const bool stops = got_stops || bwa_tests::bsw8_may_stop(*plain, width);
                int bad = 0;
                for (int q = 0; q < n; q++) bad += !bwa_tests::same_result(got[q], ref[q], sc.pen_clip, stops);
                CHECK(bad == 0);
            }
        }
        CHECK(k.has_narrow());   // the small calls ran on the AVX2 object
        CHECK(k.narrow_shares_scratch());   // ... in the AVX-512BW object's slab, not one of its own
        if (!compact) {
            /* No compaction driver ran, so every call scored in the slab. */
            CHECK(k.lane_compaction_counts().superblocks == 0);
            CHECK(k.lane_compaction16_counts().superblocks == 0);
        }
    }
}

#endif
