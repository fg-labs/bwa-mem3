// test/unit/test_ksw_open0_lazy_f.cpp
//
// Insertion gap open 0 (-O x,0): the scalar ksw_align2 8-bit kernel against an
// exact local Smith-Waterman (Gotoh, asymmetric gaps) and against kswv.
//
// ksw_u8's lazy-F loop stops once no lane's carried F, extended once more, beats
// H - (o_ins + e_ins). With o_ins = 0 that test is met with equality right after
// the carried F raised H, so the loop can stop before the F has crossed into the
// next segment, and the kernel misses alignments whose best path runs an
// insertion across a stripe boundary (ksw_i16 has the same stop test). kswv (and
// the rescue band kernels, which match kswv) score them exactly. Lazy rescue
// score2 (mem_pe_lazy_s2_scalar, mem_pe_lazy_score2_one) needs ksw_align2's
// forward pass to reproduce kswv field for field, which fails at o_ins = 0, so
// rb_lazy_s2_ok keeps lazy score2 off there. The kernels match upstream's, so the
// other ksw_align2 callers stay as upstream scores them.

#include <algorithm>
#include <cstdint>
#include <random>
#include <vector>

#include "doctest/doctest.h"

#include "ksw.h"
#include "ksw_runner.h"
#include "kswv_runner.h"
#include "scoring.h"
#include "seqpair.h"

#if BWA_TESTS_HAVE_KSWV

namespace {

// Exact local alignment score, query along j, target along i, as ksw_u8 frames
// it: E (deletion) runs along the target with o_del / e_del, F (insertion)
// along the query with o_ins / e_ins, a k-long gap costs o + k * e.
int exact_sw(const std::vector<uint8_t> &q, const std::vector<uint8_t> &t, const int8_t *mat, int o_del,
             int e_del, int o_ins, int e_ins)
{
    const int ql = (int)q.size(), tl = (int)t.size(), NEG = -(1 << 28);
    std::vector<int> H(ql + 1, 0), Hp(ql + 1, 0), E(ql + 1, NEG);
    int best = 0;
    for (int i = 1; i <= tl; ++i) {
        int F = NEG;
        H[0] = 0;
        for (int j = 1; j <= ql; ++j) {
            E[j] = std::max(Hp[j] - o_del - e_del, E[j] - e_del);
            F = std::max(H[j - 1] - o_ins - e_ins, F - e_ins);
            int h = Hp[j - 1] + mat[t[i - 1] * 5 + q[j - 1]];
            h = std::max(std::max(h, 0), std::max(E[j], F));
            H[j] = h;
            best = std::max(best, h);
        }
        std::swap(H, Hp);
    }
    return best;
}

// A draw in [lo, hi] from mt19937's raw output, which the standard fixes, so the pairs
// (and the counts the cases report) are the same with every standard library; the
// std:: distributions are implementation-defined.
int draw(std::mt19937 &rng, int lo, int hi) { return lo + (int)(rng() % (uint32_t)(hi - lo + 1)); }

// A mate copied from a random stretch of the reference with edits every 8 to 40
// bases: mostly runs of 1 to 12 extra query bases (insertions, so the best path
// carries long F runs), and also runs of 1 to 12 skipped reference bases
// (deletions, E), single mismatches, and an occasional N.
bwa_tests::TestPair mutated_pair(std::mt19937 &rng, int qlen, int rlen)
{
    bwa_tests::TestPair p;
    p.ref.resize((size_t)rlen);
    for (auto &b : p.ref) b = (uint8_t)draw(rng, 0, 3);
    const int off = draw(rng, 0, std::max(0, rlen - qlen));
    for (int i = off; (int)p.qry.size() < qlen && i < rlen; ++i) {
        p.qry.push_back(p.ref[(size_t)i]);
        if ((i - off) % draw(rng, 8, 40) != 0) continue;
        const int kind = draw(rng, 0, 9);   // 0-5 insertion, 6-7 deletion, 8 mismatch, 9 N
        if (kind <= 5)
            for (int k = draw(rng, 1, 12); k > 0 && (int)p.qry.size() < qlen; --k) p.qry.push_back((uint8_t)draw(rng, 0, 3));
        else if (kind <= 7)
            i += draw(rng, 1, 12);
        else
            p.qry.back() = kind == 9 ? 4 : (uint8_t)((p.qry.back() + draw(rng, 1, 3)) & 3);
    }
    while ((int)p.qry.size() < qlen) p.qry.push_back((uint8_t)draw(rng, 0, 3));
    p.tag = "mutated";
    return p;
}

struct Gaps { int a, b, o_del, e_del, o_ins, e_ins; };

// Returns how many pairs ksw_align2's forward pass reports differently from kswv
// (score, te, qe, score2 or te2); kswv must match the exact score on every pair.
int scalar_vs_kswv(const Gaps &g)
{
    auto mat = bwa_tests::build_scoring_matrix(g.a, g.b, 1);
    std::mt19937 rng(20261206);
    std::vector<bwa_tests::TestPair> pairs;
    for (int i = 0; i < 300; ++i) {
        const int qlen = draw(rng, 60, 150);
        pairs.push_back(mutated_pair(rng, qlen, qlen + draw(rng, 20, 400)));
    }
    const int minsc = 30 * g.a;
    const int xtra = KSW_XSUBO | KSW_XBYTE | minsc;
    const auto v = bwa_tests::run_kswv_batch_gaps(pairs, mat, g.o_del, g.e_del, g.o_ins, g.e_ins, xtra);
    REQUIRE(v.size() == pairs.size());
    int kswv_bad = 0, scalar_bad = 0;
    for (size_t i = 0; i < pairs.size(); ++i) {
        const auto &p = pairs[i];
        const int ex = exact_sw(p.qry, p.ref, mat.data(), g.o_del, g.e_del, g.o_ins, g.e_ins);
        if (ex + std::max(g.b, g.a) >= 250) continue;   // past the 8-bit kernels' exact range
        const kswr_t s = bwa_tests::run_scalar_ksw_gaps(p, mat, g.o_del, g.e_del, g.o_ins, g.e_ins, xtra);
        kswv_bad += v[i].score != ex;
        scalar_bad += s.score != ex || s.te != v[i].te || s.qe != v[i].qe || s.score2 != v[i].score2
                      || s.te2 != v[i].te2;
    }
    MESSAGE("o_del=" << g.o_del << " o_ins=" << g.o_ins << " e_ins=" << g.e_ins << ": kswv score != exact: "
            << kswv_bad << ", ksw_align2 (score, te, qe, score2, te2) != kswv: " << scalar_bad << " of "
            << pairs.size());
    CHECK(kswv_bad == 0);
    return scalar_bad;
}

} // namespace

TEST_SUITE_BEGIN("unit/rescue_lazy");

// The lazy score2 scalar path's contract (mem_pe_lazy_s2_scalar,
// mem_pe_lazy_score2_one): ksw_align2's forward pass equals kswv field for field
// (score, te, qe, score2, te2). It holds wherever the insertion gap open is
// positive, a deletion open of 0 included (E has no lazy loop), on mates with
// insertions, deletions, mismatches and N; test_kswv_correctness.cpp covers the
// default scoring.
TEST_CASE("ksw_align2 reproduces kswv at a positive insertion gap open")
{
    for (const Gaps g : {Gaps{1, 9, 10, 3, 1, 5}, Gaps{1, 4, 0, 1, 1, 1}}) {
        CAPTURE(g.o_del); CAPTURE(g.o_ins); CAPTURE(g.e_ins);
        CHECK(scalar_vs_kswv(g) == 0);
    }
}

// A witness of a known kernel defect, not a contract: at o_ins 0 ksw_align2 is not
// exact (kswv is), which is why rb_lazy_s2_ok keeps lazy score2 off there; the gate
// itself is checked in test_mem_pe_lazy_arm.cpp. Only the e_ins 1 scoring, where a
// fifth of the pairs differ, is asserted; at 1,9,10,3,0,5 (the scoring that showed
// the defect in CI) few do, so that count is reported, not asserted. If the check
// fails, either the lazy-F stop was made exact at o_ins 0 (then invert this case and
// lift the gate) or the generator stopped making stripe-crossing insertions (then fix
// the generator).
TEST_CASE("known defect: ksw_align2 is not exact at insertion gap open 0, so lazy score2 stays off there")
{
    scalar_vs_kswv(Gaps{1, 9, 10, 3, 0, 5});
    CHECK_MESSAGE(scalar_vs_kswv(Gaps{1, 4, 6, 1, 0, 1}) > 0,
                  "ksw_align2 matched kswv on every pair at o_ins 0: if the kernel is now exact there, "
                  "invert this case and lift rb_lazy_s2_ok; otherwise the generator lost its "
                  "stripe-crossing insertions");
}

TEST_SUITE_END();

#endif // BWA_TESTS_HAVE_KSWV
