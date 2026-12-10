// test/unit/test_kswv_tier_agreement.cpp
//
// At the AVX-512BW tier, make_kswv returns a KswvSmallNarrow (src/kswv_small_narrow.h): a kswv
// call of at most 32 8-bit or 16 16-bit pairs runs on the AVX2 kernel, a larger one on the
// AVX-512BW kernel. Which kernel scores a pair therefore follows how many pairs share its call
// (a thread's batch composition, the phase-1 survivor count, the lazy score2 recompute), so byte
// identity on an AVX-512BW host, -t 1 against -t 4 included, rests on the two kernels agreeing on
// every result field of every pair. test_kswv_small_narrow.cpp pins the routing with stand-ins;
// these cases run the real kernels:
//
//   1. The same pairs through the AVX2 and the AVX-512BW kernel, both phases (score, te, qe,
//      score2 and te2 from phase 0; tb and qb from phase 1), 8- and 16-bit, must agree on every
//      field: random pairs, pairs with N bases, tandem repeats (many near-threshold secondary
//      maxima, which is what score2 and te2 read), alternating query lengths in one call (ragged
//      lane quanta), the --meth freed-cell matrices on bisulfite-converted queries, and an
//      asymmetric gap scoring (the routing does not depend on the scoring).
//   2. KswvSmallNarrow itself, at the boundary (31, 32, 33, 64 and 65 8-bit pairs; 15, 16, 17 and
//      33 16-bit pairs) and on a 40-pair call whose phase 0 runs on the AVX-512BW kernel and whose
//      phase-1 survivors (fewer than 33) run on the AVX2 kernel, must give every field the
//      AVX-512BW kernel alone gives and match scalar ksw_align2. Recording wrappers check which
//      kernel each call reached, so the cross-kernel case cannot pass with both phases on one.
//   3. The two 16-bit calls KswvSmallNarrow keeps on the AVX-512BW kernel whatever their size, where
//      the AVX2 kernel's result differs: a call mixing pairs with and without a KSW_XSTOP target,
//      and gap costs past the int16 bound (KswvSmallNarrow::gaps16_fit).
//
// Both cases run under BWA3_RESCUE_ROWPAIR=0 and =1, so each u8 sweep of the AVX2 kernel is
// compared on every runner (unset, the AVX2 sweep follows the CPU vendor).
//
// x86 only, and only where the dispatcher ranks the host AVX-512BW (AVX-512BW, VL and DQ).
// Elsewhere each case records a WARN (counted by doctest, so the skip is visible);
// BWA_REQUIRE_KSWV_AVX512=1, which the AVX-512BW CI step sets, makes a missing tier a failure, and
// on x86 also a test binary built without the batched kswv kernels.

#include <cstdint>
#include <cstdlib>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"

#include "ksw_runner.h"
#include "kswr_cmp.h"
#include "kswv_runner.h"  // BWA_TESTS_HAVE_KSWV
#include "meth_scoring.h"
#include "scoped_rescue_env.h"
#include "scoring.h"
#include "seqpair_batch.h"
#include "seqpair_gen.h"

#if BWA_TESTS_HAVE_KSWV && (defined(__x86_64__) || defined(__i386__))

#include "bwamem.h"  // MEM_METH_SCORING_*
#include "kswv.h"
#include "kswv_small_narrow.h"
#include "x86_tier_caps.h"   // host_runs_avx512bw_kernels

namespace {

constexpr int kRefLen = 460;   // a typical mate-rescue window

/// Whether this host runs the AVX-512BW kswv tier (the dispatcher's own ranking); a missing tier
/// is a WARN, or a failure under BWA_REQUIRE_KSWV_AVX512=1.
bool avx512_kswv_host(const char *what)
{
    const bool have = bwa_tests::host_runs_avx512bw_kernels();
    if (!have) {
        const char *req = std::getenv("BWA_REQUIRE_KSWV_AVX512");
        if (req != nullptr && std::string(req) == "1")
            FAIL(std::string(what) << ": BWA_REQUIRE_KSWV_AVX512=1 but this host lacks AVX-512BW, VL or DQ");
        WARN_MESSAGE(false, (std::string(what) + ": this host lacks AVX-512BW, VL or DQ; skipped"));
    }
    return have;
}

using Factory = Ikswv *(*)(int, int, int, int, int8_t, int8_t, int, int32_t, int32_t, const int8_t *, bool);

/// Gap scoring: deletion open and extend, then insertion open and extend.
struct Gaps {
    int o_del, e_del, o_ins, e_ins;
};
constexpr Gaps kDefaultGaps = {bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                               bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND};

Ikswv *make_kernel(Factory f, const bwa_tests::ScoringMatrix &mat, const int8_t *mat25, int max_qlen,
                   const Gaps &g = kDefaultGaps)
{
    return f(g.o_del, g.e_del, g.o_ins, g.e_ins, mat[0], mat[1], 1, kRefLen, max_qlen, mat25, false);
}

/// One call a Recorder forwarded: its width (8 or 16), pair count and phase.
struct Call {
    int width;
    int32_t numPairs;
    int phase;
};

/// Forwards to a real kernel and records each call.
class Recorder final : public Ikswv {
public:
    Recorder(Ikswv *k, std::vector<Call> *calls) : k_(k), calls_(calls) {}
    void getScores8(SeqPair *p, uint8_t *r, uint8_t *q, kswr_t *a, int32_t n, uint16_t t, int phase) override
    {
        calls_->push_back({8, n, phase});
        k_->getScores8(p, r, q, a, n, t, phase);
    }
    void getScores16(SeqPair *p, uint8_t *r, uint8_t *q, kswr_t *a, int32_t n, uint16_t t, int phase) override
    {
        calls_->push_back({16, n, phase});
        k_->getScores16(p, r, q, a, n, t, phase);
    }
    bool needsScalar() const override { return k_->needsScalar(); }
    bool freedAddCode() const override { return k_->freedAddCode(); }

private:
    std::unique_ptr<Ikswv> k_;
    std::vector<Call> *calls_;
};

/// Both phases of the production mate-rescue sequence on `k`; results in input order. Sets
/// `survivors` to the phase-1 call's pair count.
std::vector<kswr_t> run_two_phase(Ikswv &k, const std::vector<bwa_tests::TestPair> &pairs, int xtra, bool use16,
                                  int &survivors)
{
    bwa_tests::BatchBuffers bb(pairs, xtra);
    if (use16) k.getScores16(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), bb.n(), 1, 0);
    else       k.getScores8(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), bb.n(), 1, 0);
    survivors = bb.prepare_phase1();
    if (survivors > 0) {
        if (use16) k.getScores16(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), survivors, 1, 1);
        else       k.getScores8(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), survivors, 1, 1);
    }
    return std::vector<kswr_t>(bb.aln(), bb.aln() + pairs.size());
}

std::string show(const kswr_t &r)
{
    return std::to_string(r.score) + "/" + std::to_string(r.te) + "/" + std::to_string(r.qe) + "/" +
           std::to_string(r.score2) + "/" + std::to_string(r.te2) + "/" + std::to_string(r.tb) + "/" +
           std::to_string(r.qb);
}

/// Every field of `got` against `want`, pair by pair; returns the number of pairs that differ
/// (the first few are reported).
int count_diffs(const char *what, const std::vector<kswr_t> &want, const std::vector<kswr_t> &got)
{
    REQUIRE(want.size() == got.size());
    int bad = 0;
    for (size_t i = 0; i < want.size(); i++) {
        if (bwa_tests::kswr_all_fields_eq(want[i], got[i])) continue;
        if (bad++ < 4)
            MESSAGE(what << " pair " << i << ": " << show(want[i]) << " vs " << show(got[i])
                         << " (score/te/qe/score2/te2/tb/qb)");
    }
    return bad;
}

/// OT frees ref C x read T, OB ref G x read A: convert most such query bases so the freed cell
/// fires.
void convert_bisulfite(std::mt19937 &rng, bwa_tests::TestPair &p, bool ot)
{
    const uint8_t from = ot ? 1 : 2, to = ot ? 3 : 0;
    for (uint8_t &b : p.qry)
        if (b == from && rng() % 10 < 8) b = to;
}

/// A mixed batch: tandem-repeat, random and (with `with_n`) N-bearing pairs, with query lengths
/// alternating between `len_a` and `len_b`.
std::vector<bwa_tests::TestPair> mixed_batch(std::mt19937 &rng, int n, int len_a, int len_b, bool with_n)
{
    std::vector<bwa_tests::TestPair> v;
    for (int i = 0; i < n; i++) {
        const int qlen = i % 2 ? len_b : len_a;
        switch (i % 3) {
        case 0: v.push_back(bwa_tests::gen_tandem_repeat_pair(rng, qlen, kRefLen)); break;
        case 1:
            v.push_back(with_n ? bwa_tests::gen_with_n_bases_pair(rng, qlen, kRefLen, 5)
                               : bwa_tests::gen_tandem_repeat_pair(rng, qlen, kRefLen));
            break;
        default: v.push_back(bwa_tests::gen_random_pair(rng, qlen, kRefLen)); break;
        }
    }
    return v;
}

}  // namespace

TEST_CASE("kswv AVX2 and AVX-512BW kernels agree on every field, 8- and 16-bit, both phases"
          * doctest::test_suite("unit/kswv")) {
    if (!avx512_kswv_host("kswv tier agreement")) return;
    std::mt19937 rng(0x5EED7A11u);
    struct Arm {
        const char *name;
        bwa_tests::ScoringMatrix mat;
        bool meth, ot, use16;
        Gaps gaps;
    };
    /* KswvSmallNarrow routes a call by its size whatever the scoring, so the two kernels must
     * also agree off the default gaps: the asymmetric arms take larger, unequal deletion and
     * insertion costs (open plus extend still within the x86 signed-domain bound of 127). */
    const Gaps asym = {9, 2, 5, 3};
    std::vector<Arm> arms = {
        {"u8", bwa_tests::build_scoring_matrix(1, 4, 1), false, false, false, kDefaultGaps},
        {"u16", bwa_tests::build_scoring_matrix(14, 8, 1), false, false, true, kDefaultGaps},
        {"u8 asymmetric gaps", bwa_tests::build_scoring_matrix(1, 4, 1), false, false, false, asym},
        {"u16 asymmetric gaps", bwa_tests::build_scoring_matrix(14, 8, 1), false, false, true, asym},
    };
    for (int scoring : {MEM_METH_SCORING_GENOMIC, MEM_METH_SCORING_NEUTRAL})
        for (bool ot : {true, false}) {
            arms.push_back({"u8 --meth", bwa_tests::meth_scoring_matrix(scoring, ot, 1, 4), true, ot, false, kDefaultGaps});
            arms.push_back({"u16 --meth", bwa_tests::meth_scoring_matrix(scoring, ot, 14, 8), true, ot, true, kDefaultGaps});
        }
    long compared = 0, scored = 0;
    for (const Arm &arm : arms) {
        const int xtra = bwa_tests::default_xtra_flags(static_cast<int>(arm.mat[0]));
        const int8_t *mat25 = arm.meth ? arm.mat.data() : nullptr;
        /* Odd counts leave a partial last group at every width; 129 spans several groups. */
        for (int n : {7, 33, 129}) {
            std::vector<bwa_tests::TestPair> pairs = mixed_batch(rng, n, 143, 151, true);
            if (arm.meth)
                for (auto &p : pairs) convert_bisulfite(rng, p, arm.ot);
            std::unique_ptr<Ikswv> a2(make_kernel(make_kswv_kernel_avx2_mat, arm.mat, mat25, 151, arm.gaps));
            std::unique_ptr<Ikswv> a5(make_kernel(make_kswv_kernel_avx512bw_mat, arm.mat, mat25, 151, arm.gaps));
            REQUIRE_FALSE(a2->needsScalar());
            REQUIRE_FALSE(a5->needsScalar());
            /* Both sweeps of the x86 u8 FScan bodies, pinned: unset, the AVX2 one follows the
             * runner's vendor (bwa3_kswv_avx2_rowpair_host_default). */
            for (const char *rowpair : {"0", "1"}) {
                bwa_tests::ScopedKswvRescueEnv env({{"BWA3_RESCUE_ROWPAIR", rowpair}});
                int s2 = 0, s5 = 0;
                const std::vector<kswr_t> r2 = run_two_phase(*a2, pairs, xtra, arm.use16, s2);
                const std::vector<kswr_t> r5 = run_two_phase(*a5, pairs, xtra, arm.use16, s5);
                CAPTURE(arm.name);
                CAPTURE(arm.ot);
                CAPTURE(n);
                CAPTURE(std::string(rowpair));
                CHECK(s2 == s5);
                CHECK(count_diffs(arm.name, r2, r5) == 0);
                compared += n;
                for (const kswr_t &r : r5) scored += r.score > 0;
            }
        }
    }
    MESSAGE("compared " << compared << " pairs, " << scored << " with a positive score");
    CHECK(scored > compared / 2);   // non-vacuous: most pairs align
}

TEST_CASE("KswvSmallNarrow at AVX-512BW: every call size, and phase 0 wide with phase 1 narrow, "
          "matches the AVX-512BW kernel and scalar"
          * doctest::test_suite("unit/kswv")) {
    if (!avx512_kswv_host("KswvSmallNarrow kernels")) return;
    std::mt19937 rng(0x5EED7A12u);
    for (const bool use16 : {false, true}) {
        const int lanes = use16 ? KswvSmallNarrow::NARROW_LANES16 : KswvSmallNarrow::NARROW_LANES8;
        std::vector<int> sizes = use16 ? std::vector<int>{15, 16, 17, 33} : std::vector<int>{31, 32, 33, 64, 65};
        sizes.push_back(-40);   // the cross-kernel call: 40 pairs, survivors held below lanes + 1
        for (const int size : sizes) {
            const bool cross = size < 0;
            const int n = cross ? -size : size;
            /* The 16-bit calls score at -A 14 -B 8 (a 16-bit job), except the cross-kernel call: with
             * gaps of 6 + 1 against a match of 14, an unrelated pair clears minsc (19 x 14), so every
             * pair would reach phase 1. At -A 1 -B 4 an unrelated 151 bp mate does not. KSW_XBYTE is
             * cleared on the 16-bit calls so the scalar oracle below is ksw_i16, as the kernel is. */
            const bwa_tests::ScoringMatrix mat = use16 && !cross ? bwa_tests::build_scoring_matrix(14, 8, 1)
                                                                 : bwa_tests::build_scoring_matrix(1, 4, 1);
            const int xtra = bwa_tests::default_xtra_flags(static_cast<int>(mat[0])) & (use16 ? ~KSW_XBYTE : ~0);
            std::vector<bwa_tests::TestPair> pairs;
            if (cross) {
                /* Phase 0 runs all n pairs (more than one AVX2 group); only the tandem-repeat
                 * pairs clear the phase-1 gate, the independent random ones do not, so fewer
                 * than `lanes` reach phase 1. */
                for (int i = 0; i < n; i++)
                    pairs.push_back(i < lanes - 4 ? bwa_tests::gen_tandem_repeat_pair(rng, 151, kRefLen)
                                                  : bwa_tests::gen_random_pair(rng, 151, kRefLen));
            } else {
                /* No N bases here: the scalar comparison below is the one the other kswv tests
                 * make on tandem-repeat and random pairs; the N-bearing pairs are compared
                 * kernel against kernel in the case above. */
                pairs = mixed_batch(rng, n, 143, 151, false);
            }
            /* The same pairs under both sweeps, pinned: unset, the AVX2 one follows the runner's
             * vendor (bwa3_kswv_avx2_rowpair_host_default). */
            for (const char *rowpair : {"0", "1"}) {
                bwa_tests::ScopedKswvRescueEnv env({{"BWA3_RESCUE_ROWPAIR", rowpair}});
                std::vector<Call> wide_calls, narrow_calls;
                KswvSmallNarrow k(new Recorder(make_kernel(make_kswv_kernel_avx512bw_mat, mat, nullptr, 151), &wide_calls),
                                  new Recorder(make_kernel(make_kswv_kernel_avx2_mat, mat, nullptr, 151), &narrow_calls),
                                  KswvSmallNarrow::gaps16_fit(kDefaultGaps.o_del, kDefaultGaps.e_del,
                                                              kDefaultGaps.o_ins, kDefaultGaps.e_ins));
                std::unique_ptr<Ikswv> alone(make_kernel(make_kswv_kernel_avx512bw_mat, mat, nullptr, 151));
                int s_k = 0, s_alone = 0;
                const std::vector<kswr_t> got = run_two_phase(k, pairs, xtra, use16, s_k);
                const std::vector<kswr_t> ref = run_two_phase(*alone, pairs, xtra, use16, s_alone);
                CAPTURE(use16);
                CAPTURE(n);
                CAPTURE(std::string(rowpair));
                CHECK(s_k == s_alone);
                CHECK(count_diffs(use16 ? "small-narrow u16" : "small-narrow u8", ref, got) == 0);

                /* Which kernel each phase reached. */
                const bool p0_narrow = n <= lanes;
                int p0w = 0, p0n = 0, p1w = 0, p1n = 0;
                for (const Call &c : wide_calls) (c.phase == 0 ? p0w : p1w)++;
                for (const Call &c : narrow_calls) (c.phase == 0 ? p0n : p1n)++;
                CHECK(p0n == (p0_narrow ? 1 : 0));
                CHECK(p0w == (p0_narrow ? 0 : 1));
                if (s_k > 0) {
                    CHECK(p1n == (s_k <= lanes ? 1 : 0));
                    CHECK(p1w == (s_k <= lanes ? 0 : 1));
                }
                if (cross) {
                    REQUIRE(s_k > 0);          // non-vacuous: phase 1 ran ...
                    REQUIRE(s_k <= lanes);     // ... on the AVX2 kernel, after phase 0 on the AVX-512BW one
                    CHECK(p0w == 1);
                    CHECK(p1n == 1);
                }

                /* And the scalar oracle, with the tolerances production applies. */
                int bad = 0;
                for (size_t i = 0; i < pairs.size(); i++) {
                    const kswr_t want = bwa_tests::run_scalar_ksw(pairs[i], mat, bwa_tests::DEFAULT_GAP_OPEN,
                                                                  bwa_tests::DEFAULT_GAP_EXTEND, xtra);
                    if (bwa_tests::kswr_score_eq(want, got[i]) && bwa_tests::kswr_score2_eq(want, got[i])
                        && bwa_tests::kswr_ends_eq(want, got[i]) && bwa_tests::kswr_coords_eq(want, got[i]))
                        continue;
                    if (bad++ < 4)
                        MESSAGE("pair " << i << ": scalar " << show(want) << ", KswvSmallNarrow " << show(got[i]));
                }
                CHECK(bad == 0);
            }
        }
    }
}

TEST_CASE("KswvSmallNarrow at AVX-512BW: 16-bit calls the AVX2 kernel scores differently stay on the AVX-512BW kernel"
          * doctest::test_suite("unit/kswv")) {
    if (!avx512_kswv_host("KswvSmallNarrow 16-bit exceptions")) return;
    const bwa_tests::ScoringMatrix mat = bwa_tests::build_scoring_matrix(1, 4, 1);
    /* One 16-bit phase-0-style call of `pairs` (h0 per pair) on `k`; results in input order. */
    auto run16 = [](Ikswv &k, const std::vector<bwa_tests::TestPair> &pairs, const std::vector<int> &h0) {
        bwa_tests::BatchBuffers bb(pairs, 0);
        for (size_t i = 0; i < pairs.size(); i++) bb.pairs()[i].h0 = h0[i];
        k.getScores16(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), bb.n(), 1, 0);
        return std::vector<kswr_t>(bb.aln(), bb.aln() + pairs.size());
    };
    SUBCASE("a call mixing pairs with and without a KSW_XSTOP target") {
        /* Two pairs of 16 matching bases; only the first has a target (1). The AVX2 kernel ends the
         * call once that target is reached, cutting the second pair short; the AVX-512BW one scores
         * the second pair to its end (16). */
        bwa_tests::TestPair p;
        for (int i = 0; i < 16; i++) { p.ref.push_back((uint8_t)(i & 3)); p.qry.push_back((uint8_t)(i & 3)); }
        const std::vector<bwa_tests::TestPair> pairs = {p, p};
        const std::vector<int> h0 = {KSW_XSTOP | 1, KSW_XSTART};
        std::vector<Call> wide_calls, narrow_calls;
        KswvSmallNarrow k(new Recorder(make_kernel(make_kswv_kernel_avx512bw_mat, mat, nullptr, 16), &wide_calls),
                          new Recorder(make_kernel(make_kswv_kernel_avx2_mat, mat, nullptr, 16), &narrow_calls),
                          true);
        std::unique_ptr<Ikswv> a5(make_kernel(make_kswv_kernel_avx512bw_mat, mat, nullptr, 16));
        std::unique_ptr<Ikswv> a2(make_kernel(make_kswv_kernel_avx2_mat, mat, nullptr, 16));
        const std::vector<kswr_t> got = run16(k, pairs, h0), want = run16(*a5, pairs, h0), avx2 = run16(*a2, pairs, h0);
        CHECK(count_diffs("mixed KSW_XSTOP", want, got) == 0);
        CHECK(want[1].score == 16);
        CHECK(wide_calls.size() == 1u);
        CHECK(narrow_calls.empty());
        /* non-vacuity: the AVX2 kernel alone does differ on this call */
        CHECK(count_diffs("mixed KSW_XSTOP, AVX2 alone (expected to differ)", want, avx2) > 0);
    }
    SUBCASE("gap costs past the int16 bound (gap open 0, extend 16,400)") {
        /* Target CA against a 256-base poly-A query: with these costs the 16-bit E / F updates wrap,
         * and the two kernels place the query end differently. */
        const Gaps big = {0, 16400, 0, 16400};
        bwa_tests::TestPair p;
        p.ref = {1, 0};
        p.qry.assign(256, 0);
        const std::vector<bwa_tests::TestPair> pairs = {p};
        const std::vector<int> h0 = {KSW_XSTART};
        std::vector<Call> wide_calls, narrow_calls;
        KswvSmallNarrow k(new Recorder(make_kernel(make_kswv_kernel_avx512bw_mat, mat, nullptr, 256, big), &wide_calls),
                          new Recorder(make_kernel(make_kswv_kernel_avx2_mat, mat, nullptr, 256, big), &narrow_calls),
                          KswvSmallNarrow::gaps16_fit(big.o_del, big.e_del, big.o_ins, big.e_ins));
        std::unique_ptr<Ikswv> a5(make_kernel(make_kswv_kernel_avx512bw_mat, mat, nullptr, 256, big));
        std::unique_ptr<Ikswv> a2(make_kernel(make_kswv_kernel_avx2_mat, mat, nullptr, 256, big));
        const std::vector<kswr_t> got = run16(k, pairs, h0), want = run16(*a5, pairs, h0), avx2 = run16(*a2, pairs, h0);
        CHECK(count_diffs("int16 gap wrap", want, got) == 0);
        CHECK(wide_calls.size() == 1u);
        CHECK(narrow_calls.empty());
        CHECK(count_diffs("int16 gap wrap, AVX2 alone (expected to differ)", want, avx2) > 0);
    }
}

#else

namespace {

/// The cases cannot run in this test binary. On x86 that is a build without the batched kswv
/// kernels (a test TU below AVX2), which BWA_REQUIRE_KSWV_AVX512=1 turns into a failure.
void skip_kswv_agreement(const char *what)
{
#if defined(__x86_64__) || defined(__i386__)
    const char *req = std::getenv("BWA_REQUIRE_KSWV_AVX512");
    if (req != nullptr && std::string(req) == "1")
        FAIL(std::string(what) << ": BWA_REQUIRE_KSWV_AVX512=1 but this test binary was built without "
                                  "the batched kswv kernels (compile it with AVX2 or higher)");
    MESSAGE(std::string(what) << " skipped: this test binary was built without the batched kswv kernels");
#else
    MESSAGE(std::string(what) << " skipped: the AVX2 and AVX-512BW kswv kernels exist on x86 builds only");
#endif
}

}  // namespace

TEST_CASE("kswv AVX2 and AVX-512BW kernels agree on every field, 8- and 16-bit, both phases"
          * doctest::test_suite("unit/kswv")) {
    skip_kswv_agreement("kswv tier agreement");
}

TEST_CASE("KswvSmallNarrow at AVX-512BW: every call size, and phase 0 wide with phase 1 narrow, "
          "matches the AVX-512BW kernel and scalar"
          * doctest::test_suite("unit/kswv")) {
    skip_kswv_agreement("KswvSmallNarrow kernels");
}

TEST_CASE("KswvSmallNarrow at AVX-512BW: 16-bit calls the AVX2 kernel scores differently stay on the AVX-512BW kernel"
          * doctest::test_suite("unit/kswv")) {
    skip_kswv_agreement("KswvSmallNarrow 16-bit exceptions");
}

#endif
