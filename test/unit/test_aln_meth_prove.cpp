// Unit tests for the --meth refutations (src/aln/aln_meth_prove.h): the text masks against the index
// text, the banded edit distance against full dynamic programming, and the row and window
// refutations against exhaustive edit distances on the index text.

#include "doctest/doctest.h"

#include "aln_meth_prove_fixture.h"

#include <cctype>
#include <vector>

namespace {

namespace ba = bwa_aln;
using aln_prove_test::full_ed;
using aln_prove_test::prove_index;
using aln_prove_test::Rng;

// A read-like string from T[y, y + n) with e random unit edits (mismatch, insertion or deletion).
std::vector<uint8_t> mutate(const std::vector<uint8_t> &text, int64_t y, int n, int e, Rng &rng)
{
    std::vector<uint8_t> s(text.begin() + y, text.begin() + y + n);
    for (int k = 0; k < e && s.size() > 2; ++k) {
        const int at = rng.below((int)s.size());
        switch (rng.below(3)) {
        case 0: s[at] = (uint8_t)((s[at] + 1 + rng.below(3)) & 3); break;
        case 1: s.insert(s.begin() + at, (uint8_t)rng.below(4)); break;
        default: s.erase(s.begin() + at); break;
        }
    }
    return s;
}

} // namespace

TEST_SUITE_BEGIN("unit/aln_meth_prove");

TEST_CASE("aln_meth_prove: every text mask holds the base the converted index holds there")
{
    auto &x = prove_index();
    const int64_t n = (int64_t)x.bwt->seq_len;
    std::vector<uint8_t> m(n);
    ba::aln_meth_text_masks(x.ref, 0, n, m.data());
    for (int64_t y = 0; y < n; ++y) REQUIRE((m[y] >> x.text[y] & 1) == 1);
    // And each mask is exactly the one the original contigs give: a C on the C->T copy may be C or
    // T, a G on the G->A copy G or A (kept for a converted FASTA that leaves bases unconverted), an
    // N any base, every other base itself; the reverse half is the complement of the forward one.
    // Derived from the FASTA as written and the converted index's contig layout (contigs r0, f0,
    // r1, f1, ...: rid >> 1 is the original contig, rid & 1 is 1 for the C->T copy).
    const bntseq_t *cb = x.ref.conv_bns;
    const int64_t lc = cb->l_pac;
    REQUIRE(2 * lc == n);
    REQUIRE(cb->n_seqs == 2 * (int)x.contigs.size());
    std::vector<uint8_t> want(n, 0);
    int64_t covered = 0;
    for (int crid = 0; crid < cb->n_seqs; ++crid) {
        const std::string &c = x.contigs[crid >> 1];
        const int hyp = crid & 1;
        REQUIRE(cb->anns[crid].len == (int)c.size());
        for (size_t i = 0; i < c.size(); ++i) {
            const char u = (char)std::toupper(c[i]);
            const int b = u == 'A' ? 0 : u == 'C' ? 1 : u == 'G' ? 2 : u == 'T' ? 3 : 4;
            uint8_t v = b == 4 ? 0xf : (uint8_t)(1 << b);
            if (hyp == 1 && b == 1) v |= 1 << 3;
            if (hyp == 0 && b == 2) v |= 1 << 0;
            want[cb->anns[crid].offset + (int64_t)i] = v;
            ++covered;
        }
    }
    REQUIRE(covered == lc);
    for (int64_t y = lc; y < n; ++y) {
        const uint8_t f = want[2 * lc - 1 - y];
        want[y] = (uint8_t)((f & 1) << 3 | (f & 2) << 1 | (f & 4) >> 1 | (f & 8) >> 3);
    }
    int64_t wrong = 0;
    for (int64_t y = 0; y < n; ++y) wrong += m[y] != want[y];
    CHECK(wrong == 0);
    // any window agrees with the whole-text masks (contig, strand and junction boundaries)
    Rng rng(7);
    for (int t = 0; t < 2000; ++t) {
        const int64_t y0 = rng.below((int)n), len = rng.below(300);
        const int64_t y1 = std::min(n, y0 + len);
        std::vector<uint8_t> w(y1 - y0);
        ba::aln_meth_text_masks(x.ref, y0, y1, w.data());
        for (int64_t y = y0; y < y1; ++y) REQUIRE(w[y - y0] == m[y]);
    }
}

// The same distance as full_ed with every cell off the diagonals [lo, hi] (b - a, t's index minus
// q's) excluded: the restricted DP aln_meth_band_ed computes, by plain dynamic programming.
static int band_full_ed(const std::vector<uint8_t> &q, const std::vector<uint8_t> &t, int lo, int hi, bool free_start)
{
    const int n = (int)q.size(), m = (int)t.size(), INF = 1 << 20;
    auto in = [&](int a, int b) { return b - a >= lo && b - a <= hi; };
    std::vector<int> prev(m + 1), cur(m + 1);
    for (int b = 0; b <= m; ++b) prev[b] = in(0, b) ? (free_start ? 0 : b) : INF;
    for (int a = 1; a <= n; ++a) {
        for (int b = 0; b <= m; ++b) {
            if (!in(a, b)) { cur[b] = INF; continue; }
            int v = prev[b] + 1;
            if (b >= 1) v = std::min({v, prev[b - 1] + (q[a - 1] < 4 && q[a - 1] == t[b - 1] ? 0 : 1), cur[b - 1] + 1});
            cur[b] = std::min(v, INF);
        }
        std::swap(prev, cur);
    }
    return *std::min_element(prev.begin(), prev.end());
}

TEST_CASE("aln_meth_prove: the banded edit distance equals full dynamic programming within its band")
{
    Rng rng(11);
    std::vector<int16_t> dp;
    { // q = t = A on the single diagonal 0: distance 0
        const std::vector<uint8_t> q1 = {0}, t1 = {1};
        CHECK(ba::aln_meth_band_ed(q1.data(), 1, t1.data(), 1, 0, 0, false, 1, &dp) == 0);
    }
    for (int t = 0; t < 4000; ++t) {
        const int n = 1 + rng.below(30), m = rng.below(40), kmax = rng.below(8);
        std::vector<uint8_t> q(n), tc(m), tm(m);
        for (auto &c : q) c = (uint8_t)(rng.below(20) == 0 ? 4 : rng.below(4));
        for (int b = 0; b < m; ++b) { tc[b] = (uint8_t)rng.below(4); tm[b] = (uint8_t)(1 << tc[b]); }
        if (rng.below(2) && n <= m) // make it close: t derived from q
            for (int b = 0; b < n; ++b) if (q[b] < 4 && rng.below(4)) { tc[b] = q[b]; tm[b] = (uint8_t)(1 << q[b]); }
        for (bool free_start : {false, true}) {
            const int want = full_ed(q, tc, !free_start, true);
            // a band of every diagonal: exact up to kmax
            const int got = ba::aln_meth_band_ed(q.data(), n, tm.data(), m, -n, m, free_start, kmax, &dp);
            CHECK(got == std::min(want, kmax + 1));
            // any band: never below the true distance when that is within kmax
            const int lo = -rng.below(n + 1), hi = rng.below(m + 1);
            const int banded = ba::aln_meth_band_ed(q.data(), n, tm.data(), m, lo, hi, free_start, kmax, &dp);
            CHECK(banded >= std::min(want, kmax + 1));
            // and exactly the distance restricted to that band, up to kmax
            CHECK(banded == std::min(band_full_ed(q, tc, lo, hi, free_start), kmax + 1));
        }
    }
}

// The fewest edits of q against t[s, e) over every start s <= w and end e, by one dynamic
// programming pass: full_ed(q, t[s, ...), true, true) minimised over s, as row 0's cost of reaching
// column b is the deletions past the latest allowed start, max(0, b - w). An alignment within kmax
// edits of a len-base q spans at most len + kmax text bases, so t may end there for the last start.
static int starts_ed(const std::vector<uint8_t> &q, const std::vector<uint8_t> &t, int w)
{
    const size_t n = q.size(), m = t.size();
    std::vector<int> prev(m + 1), cur(m + 1);
    for (size_t b = 0; b <= m; ++b) prev[b] = std::max(0, (int)b - w);
    for (size_t a = 1; a <= n; ++a) {
        cur[0] = prev[0] + 1;
        for (size_t b = 1; b <= m; ++b)
            cur[b] = std::min({prev[b - 1] + (q[a - 1] < 4 && q[a - 1] == t[b - 1] ? 0 : 1), prev[b] + 1, cur[b - 1] + 1});
        std::swap(prev, cur);
    }
    return *std::min_element(prev.begin(), prev.end());
}

TEST_CASE("aln_meth_prove: a window refutation never refutes an alignment that starts in its band")
{
    auto &x = prove_index();
    const int64_t n = (int64_t)x.bwt->seq_len;
    Rng rng(17);
    ba::aln_meth_verify_scratch_t s;
    int found = 0, refuted = 0;
    for (int t = 0; t < 3000; ++t) {
        const int len = 40 + rng.below(80), kmax = 2 + rng.below(5);
        const int64_t y = rng.below((int)(n - 200));
        std::vector<uint8_t> seq = mutate(x.text, y, len, rng.below(kmax + 3), rng);
        // the window's start: the true start, shifted by up to kmax either way (as a piece's diagonal is)
        const int64_t y0 = y - kmax + rng.below(2 * kmax + 1);
        const int got = ba::aln_meth_refute_starts(x.ref, n, seq.data(), (int)seq.size(), y0, y0 + 2 * kmax, kmax, &s);
        // exhaustive: an alignment of seq starting in [y0, y0 + 2 kmax], every start in one DP
        const int64_t st = std::max<int64_t>(0, y0);
        const int64_t end = std::min<int64_t>(n, y0 + 2 * kmax + (int64_t)seq.size() + kmax);
        const std::vector<uint8_t> tt(x.text.begin() + st, x.text.begin() + end);
        const bool any = starts_ed(seq, tt, (int)(y0 + 2 * kmax - st)) <= kmax;
        if (t % 30 == 0) { // the one-pass DP agrees with full DP from each start in turn
            bool each = false;
            for (int64_t s0 = st; s0 <= y0 + 2 * kmax && !each; ++s0) {
                const int64_t e0 = std::min<int64_t>(n, s0 + (int64_t)seq.size() + kmax);
                each = full_ed(seq, std::vector<uint8_t>(x.text.begin() + s0, x.text.begin() + e0), true, true) <= kmax;
            }
            CHECK(each == any);
        }
        if (any) CHECK(got == 0);
        (got ? refuted : found) += 1;
    }
    CHECK(found > 100);
    CHECK(refuted > 100);
}

TEST_CASE("aln_meth_prove: a window refutation keeps the alignments at the text's start and end")
{
    // Reads copied from T's first and last bases with kmax substitutions (none at either end of
    // the read), with every window of 2 kmax + 1 starts that holds the copy's start: the window is
    // clamped to the text at one end or the other, and the alignment must not be refuted.
    auto &x = prove_index();
    const int64_t n = (int64_t)x.bwt->seq_len;
    ba::aln_meth_verify_scratch_t s;
    int checked = 0;
    for (int kmax = 2; kmax <= 6; ++kmax) {
        const int len = 40 + 10 * kmax;
        for (int64_t y : {(int64_t)0, (int64_t)1, (int64_t)kmax, n - len, n - len - 1}) {
            std::vector<uint8_t> seq(x.text.begin() + y, x.text.begin() + y + len);
            for (int k = 0; k < kmax; ++k) seq[5 + 7 * k] = (uint8_t)((seq[5 + 7 * k] + 1) & 3);
            for (int64_t y0 = y - 2 * kmax; y0 <= y; ++y0) {
                CAPTURE(kmax); CAPTURE(y); CAPTURE(y0);
                CHECK(ba::aln_meth_refute_starts(x.ref, n, seq.data(), len, y0, y0 + 2 * kmax, kmax, &s) == 0);
                ++checked;
            }
        }
    }
    CHECK(checked > 200);
}

TEST_SUITE_END();
