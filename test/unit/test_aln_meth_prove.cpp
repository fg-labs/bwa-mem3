// Unit tests for the --meth refutations (src/aln/aln_meth_prove.h): the text masks against the index
// text, the banded edit distance against full dynamic programming, and the row and window
// refutations against exhaustive edit distances on the index text.

#include "doctest/doctest.h"

#include "aln_meth_prove_fixture.h"
#include "../../src/aln/bwtgap.h"

#include <cctype>
#include <climits>
#include <functional>
#include <vector>

namespace {

namespace ba = bwa_aln;
using aln_prove_test::full_ed;
using aln_prove_test::myers_search;
using aln_prove_test::search_ed;
using aln_prove_test::prove_index;
using aln_prove_test::prove_index_plain;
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

// Independent full matrix oracle: no rolling diagonals or early termination.
static int masked_band_oracle(const std::vector<uint8_t> &q, const std::vector<uint8_t> &text,
                              int lo, int hi, bool free_start, int limit)
{
    const int n = (int)q.size(), m = (int)text.size(), inf = 1000000;
    static std::vector<int> cells; // one flat (n + 1) x (m + 1) matrix, reused across calls
    cells.assign((size_t)(n + 1) * (m + 1), inf);
    auto d = [&](int a, int b) -> int & { return cells[(size_t)a * (m + 1) + b]; };
    for (int b = 0; b <= m; ++b)
        if (lo <= b && b <= hi) d(0, b) = free_start ? 0 : b;
    for (int a = 1; a <= n; ++a) {
        for (int b = 0; b <= m; ++b) {
            if (b - a < lo || b - a > hi) continue;
            d(a, b) = d(a - 1, b) + 1;
            if (b) d(a, b) = std::min({d(a, b), d(a, b - 1) + 1,
                d(a - 1, b - 1) + (q[a - 1] < 4 && (text[b - 1] >> q[a - 1] & 1) ? 0 : 1)});
        }
    }
    return std::min(*std::min_element(cells.end() - (m + 1), cells.end()), limit + 1);
}

// Random text masks: mostly one base; some converted-copy pairs and some ambiguous runs.
static uint8_t random_mask(Rng &rng)
{
    const int r = rng.below(20);
    return r == 0 ? (uint8_t)0xf : r <= 2 ? (uint8_t)(1 << 1 | 1 << 3) : r == 3 ? (uint8_t)(1 << 0 | 1 << 2) : (uint8_t)(1 << rng.below(4));
}

TEST_CASE("aln_meth_prove: the bit-parallel banded edit distance equals the cell-by-cell one")
{
    Rng rng(13);
    std::vector<int16_t> dp;
    ba::aln_meth_verify_scratch_t s;
    long below = 0, above = 0;
    for (int t = 0; t < 1000; ++t) { // a bounded sample: the unit budget is ~100 ms per case
        const int n = rng.below(90), m = rng.below(160), kmax = rng.below(t % 7 == 0 ? 32 : 10);
        std::vector<uint8_t> q(n), tm(m);
        for (auto &c : q) c = (uint8_t)(rng.below(25) == 0 ? 4 : rng.below(4));
        for (auto &b : tm) b = random_mask(rng);
        if (rng.below(3) && n > 0) { // a near copy of the query somewhere in the text
            const int at = rng.below(m + 1);
            for (int a = 0; a < n && at + a < m; ++a)
                if (q[a] < 4 && rng.below(8)) tm[at + a] = (uint8_t)(1 << q[a]);
        }
        // bands like the refutations' (around a start offset), and arbitrary ones up to 72 wide
        int lo, hi;
        if (rng.below(2)) {
            const int c = rng.below(40), span = rng.below(6 * std::max(kmax, 1) + 1);
            lo = -kmax - c; hi = span + kmax - c;
        } else {
            lo = -rng.below(n + 30); hi = lo + rng.below(72);
        }
        for (bool free_start : {false, true}) {
            const int want = ba::aln_meth_band_ed(q.data(), n, tm.data(), m, lo, hi, free_start, kmax, &dp);
            const int got = ba::aln_meth_band_ed_bits(q.data(), n, tm.data(), m, lo, hi, free_start, kmax, &s);
            INFO("t=" << t << " n=" << n << " m=" << m << " kmax=" << kmax << " band=[" << lo << "," << hi << "] free=" << free_start);
            REQUIRE(got == want);
            REQUIRE(got == masked_band_oracle(q, tm, lo, hi, free_start, kmax));
            (want <= kmax ? below : above) += 1;
        }
    }
    MESSAGE("within kmax " << below << ", above kmax " << above << " of 2000");
    CHECK(below > 100); // not vacuous: both outcomes are common
    CHECK(above > 100);
}

TEST_CASE("aln_meth_prove: the bit-parallel kernel equals the cell-by-cell one at its routing limits")
{
    // Bands of 1 to 65 diagonals (64 is the widest the bit kernel takes) at kmax 0, 1, 30, 31 (its
    // largest) and 32, texts of every length mod 8 (the planes are filled 8 masks at a time), and
    // queries near a copy of the text, so that every limit is met with distances below, at and above
    // kmax. Past either limit aln_meth_band_ed_bits routes to aln_meth_band_ed, so equality there is
    // trivial; the cases that matter are the ones at W <= 64 and kmax <= 31.
    Rng rng(97);
    std::vector<int16_t> dp;
    ba::aln_meth_verify_scratch_t s;
    long in_bits = 0, at_limit = 0, below = 0, above = 0;
    for (int t = 0; t < 1500; ++t) {
        static const int widths[] = {1, 2, 31, 32, 33, 63, 64, 65};
        static const int kmaxes[] = {0, 1, 2, 30, 31, 32};
        const int W = widths[rng.below(8)], kmax = kmaxes[rng.below(6)];
        const int n = rng.below(100), m = rng.below(140);
        std::vector<uint8_t> q(n), tm(m);
        for (auto &b : tm) b = random_mask(rng);
        const int at = rng.below(m + 1);
        for (int a = 0; a < n; ++a) { // a copy of the text from `at`, with sparse edits
            q[a] = at + a < m ? (uint8_t)__builtin_ctz(tm[at + a]) : (uint8_t)rng.below(4);
            if (rng.below(kmax > 2 ? 6 : 30) == 0) q[a] = (uint8_t)(rng.below(15) == 0 ? 4 : rng.below(4));
        }
        const int lo = at - rng.below(W) - (rng.below(4) ? 0 : rng.below(20)), hi = lo + W - 1;
        for (bool free_start : {false, true}) {
            const int want = ba::aln_meth_band_ed(q.data(), n, tm.data(), m, lo, hi, free_start, kmax, &dp);
            const int got = ba::aln_meth_band_ed_bits(q.data(), n, tm.data(), m, lo, hi, free_start, kmax, &s);
            INFO("t=" << t << " n=" << n << " m=" << m << " kmax=" << kmax << " band=[" << lo << "," << hi << "] free=" << free_start);
            REQUIRE(got == want);
            const bool bits = W <= 64 && kmax <= ba::ALN_METH_BITS_KMAX;
            in_bits += bits;
            at_limit += bits && (W == 64 || kmax == ba::ALN_METH_BITS_KMAX);
            if (bits) (want <= kmax ? below : above) += 1;
        }
    }
    CHECK(in_bits > 1500);
    CHECK(at_limit > 500);
    CHECK(below > 250);
    CHECK(above > 250);
}

TEST_CASE("aln_meth_prove: lazy mask planes preserve the scalar result across text boundaries")
{
    for (auto *xp : {&prove_index(), &prove_index_plain()}) {
        auto &x = *xp;
        const int64_t n = (int64_t)x.bwt->seq_len;
        Rng rng(41);
        ba::aln_meth_verify_scratch_t s;
        std::vector<int16_t> dp;
        const int64_t lc = x.ref.conv_bns->l_pac;
        const int64_t edges[] = {-20, -1, 0, 1, lc - 1, lc, lc + 1, n - 1, n, n + 1};
        for (int t = 0; t < 500; ++t) {
            const int len = 1 + rng.below(150), k = rng.below(12), span = rng.below(6 * k + 1);
            const int64_t lo = t < 10 ? edges[t] : rng.below((int)n + 40) - 20, hi = lo + span;
            std::vector<uint8_t> seq(len);
            for (auto &c : seq) c = (uint8_t)rng.below(5);
            if (t % 2 && lo >= 0 && lo + len < n)
                std::copy(x.text.begin() + lo, x.text.begin() + lo + len, seq.begin());
            const int64_t w0 = std::max<int64_t>(0, lo), w1 = std::min<int64_t>(n, hi + len + k);
            int want = 1;
            if (w1 > w0 && hi >= w0) {
                std::vector<uint8_t> masks(w1 - w0);
                ba::aln_meth_text_masks(x.ref, w0, w1, masks.data());
                const int c = (int)(w0 - lo), dlo = -k - c, dhi = span + k - c;
                want = ba::aln_meth_band_ed(seq.data(), len, masks.data(), (int)masks.size(), dlo, dhi, true, k, &dp) > k;
                REQUIRE(want == (masked_band_oracle(seq, masks, dlo, dhi, true, k) > k));
            }
            INFO("plain=" << x.ref.plain << " t=" << t << " len=" << len << " k=" << k << " lo=" << lo << " hi=" << hi);
            REQUIRE(ba::aln_meth_refute_starts(x.ref, n, seq.data(), len, lo, hi, k, &s) == want);
        }
    }
}

TEST_CASE("aln_meth_prove: an early refutation leaves unread scratch words untouched")
{
    auto &x = prove_index();
    const int len = 4096, k = 3;
    const int64_t lo = 256, n = (int64_t)x.bwt->seq_len;
    const uint64_t poison = ~0ULL;
    const std::vector<uint8_t> seq(len, 4); // every row costs one edit: reject after four rows
    for (int span : {6, 64}) { // bit kernel, then scalar fallback; both consume only a short prefix
        CAPTURE(span);
        const int m = (int)(std::min(n, lo + span + len + k) - lo);
        std::vector<uint8_t> masks(m);
        ba::aln_meth_text_masks(x.ref, lo, lo + m, masks.data());
        std::vector<int16_t> dp;
        REQUIRE(ba::aln_meth_band_ed(seq.data(), len, masks.data(), m, -k, span + k, true, k, &dp) > k);
        ba::aln_meth_verify_scratch_t s;
        s.text.assign(8192, 0xa5);
        s.planes.assign(4096, poison);
        REQUIRE(ba::aln_meth_refute_starts(x.ref, n, seq.data(), len, lo, lo + span, k, &s) == 1);
        CHECK(s.text.size() == 8192);
        CHECK(std::equal(masks.begin(), masks.begin() + 32, s.text.begin()));
        CHECK(s.text[256] == 0xa5); // unread text must not be cleared on each candidate
        CHECK(s.planes[5] == poison); // nor words beyond the readable plane prefix/sentinel
        for (int j = 0; j < 8; ++j) CHECK(s.text[m + j] == 0);
    }
}

TEST_CASE("aln_meth_prove: reused scratch isolates poisoned chunks and changing plane strides")
{
    for (auto *xp : {&prove_index(), &prove_index_plain()}) {
        auto &x = *xp;
        const int64_t n = (int64_t)x.bwt->seq_len, lc = x.ref.conv_bns->l_pac;
        ba::aln_meth_verify_scratch_t s;
        s.text.resize(8192);
        s.planes.resize(4096);
        std::vector<int16_t> dp;
        Rng rng(127);
        for (int i = 0; i < 36; ++i) {
            static const int lengths[] = {1200, 17, 633, 7, 2048, 33, 257, 1500, 1, 65, 511, 129};
            static const int limits[] = {0, 1, 3, 7, 8};
            const int len = lengths[i % 12], k = limits[i % 5], span = 6 * k;
            const int64_t lo = i % 2 ? lc - len / 2 : 64;
            const int m = (int)(std::min(n, lo + span + len + k) - lo);
            if (i % 4 == 0) {
                std::fill(s.text.begin(), s.text.end(), 0xa5);
                std::fill(s.planes.begin(), s.planes.end(), ~0ULL);
            }
            std::vector<uint8_t> seq(x.text.begin() + lo, x.text.begin() + lo + len), masks(m);
            if (i % 3 == 1) { // reach several words before rejecting, or use the full successful path
                for (int j = len / 2; j < len; j += 5) seq[j] = (uint8_t)((seq[j] + 1) & 3);
            } else if (i % 3 == 2) {
                for (auto &c : seq) c = (uint8_t)rng.below(4);
            }
            ba::aln_meth_text_masks(x.ref, lo, lo + m, masks.data());
            const int want = ba::aln_meth_band_ed(seq.data(), len, masks.data(), m, -k, span + k, true, k, &dp);
            INFO("plain=" << x.ref.plain << " i=" << i << " len=" << len << " k=" << k);
            REQUIRE(ba::aln_meth_refute_starts(x.ref, n, seq.data(), len, lo, lo + span, k, &s) == (want > k));
            REQUIRE(ba::aln_meth_band_ed_bits(seq.data(), len, masks.data(), m, -k, span + k, true, k, &s) == want);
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
    // The pigeonhole proof keeps them too: its start ranges are clamped the same way.
    ba::aln_meth_ph_scratch_t ph;
    for (int kmax = 3; kmax <= 6; ++kmax) {
        const int len = 40 + 16 * kmax;
        for (int64_t y : {(int64_t)0, n - len}) {
            std::vector<uint8_t> seq(x.text.begin() + y, x.text.begin() + y + len);
            for (int k = 0; k < kmax; ++k) seq[5 + 7 * k] = (uint8_t)((seq[5 + 7 * k] + 1) & 3);
            CAPTURE(kmax); CAPTURE(y);
            CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), len, kmax, nullptr, &ph) == 0);
            CHECK(ph.why == ba::ALN_METH_PH_WINDOW);
        }
    }
}

// Semi-global unit edit distance against the permissive masks (a read N matches nothing).
// This is a lower bound on the indexed-text distance, not an oracle for actual indexed hits.
static int mask_ed_anywhere(const std::vector<uint8_t> &seq, const std::vector<uint8_t> &masks, int kmax)
{
    const size_t n = seq.size(), m = masks.size();
    std::vector<int> prev(m + 1, 0), cur(m + 1);
    for (size_t a = 1; a <= n; ++a) {
        cur[0] = (int)a;
        const int q = seq[a - 1];
        int rmin = cur[0];
        for (size_t b = 1; b <= m; ++b) {
            cur[b] = std::min({prev[b - 1] + (q < 4 && (masks[b - 1] >> q & 1) ? 0 : 1), prev[b] + 1, cur[b - 1] + 1});
            rmin = std::min(rmin, cur[b]);
        }
        if (rmin > kmax) return kmax + 1;
        std::swap(prev, cur);
    }
    return std::min(*std::min_element(prev.begin(), prev.end()), kmax + 1);
}

// mask_ed_anywhere, bit-parallel: a text position matches every base its mask holds.
static int mask_search_ed(const std::vector<uint8_t> &seq, const std::vector<uint8_t> &masks, int kmax)
{
    unsigned __int128 by_mask[16]; // the query positions each mask matches, from peq on first use
    bool ready = false;
    const int ed = myers_search(seq, masks.size(), [&](const unsigned __int128 *peq, size_t b) {
        if (!ready) {
            for (int v = 0; v < 16; ++v) {
                by_mask[v] = 0;
                for (int c = 0; c < 4; ++c)
                    if (v >> c & 1) by_mask[v] |= peq[c];
            }
            ready = true;
        }
        return by_mask[masks[b] & 15];
    });
    return std::min(ed, kmax + 1);
}

// The pieces aln_meth_pigeonhole cuts a read of len bases into for kmax, and their allowances.
static void pieces(int len, int kmax, std::vector<int> *pa, std::vector<int> *pe)
{
    int a[ba::ALN_METH_PH_MAX_PIECES + 1], e[ba::ALN_METH_PH_MAX_PIECES];
    const int p = ba::aln_meth_ph_pieces(len, kmax, a, e);
    pa->assign(a, a + p + 1);
    pe->assign(e, e + p);
}

TEST_CASE("aln_meth_prove: the pieces cover the read and their allowances plus one sum to kmax + 1")
{
    for (int kmax = 0; kmax < 2 * ba::ALN_METH_PH_MAX_PIECES; ++kmax)
        for (int len : {kmax + 1, 37, 100, 151, 400}) {
            CAPTURE(kmax); CAPTURE(len);
            std::vector<int> pa, pe;
            pieces(len, kmax, &pa, &pe);
            const int p = (int)pe.size();
            // as few pieces as allowances of at most one edit allow: ceil((kmax + 1) / 2)
            CHECK(p == (kmax + 2) / 2);
            REQUIRE(pa.size() == pe.size() + 1);
            CHECK(pa.front() == 0);
            CHECK(pa.back() == len);
            int sum = 0, lo = len, hi = 0, exact = 0;
            for (int j = 0; j < p; ++j) {
                CHECK(pa[j] <= pa[j + 1]);
                CHECK((pe[j] == 0 || pe[j] == 1));
                exact += pe[j] == 0;
                sum += pe[j] + 1;
                lo = std::min(lo, pa[j + 1] - pa[j]);
                hi = std::max(hi, pa[j + 1] - pa[j]);
            }
            CHECK(sum == kmax + 1); // any alignment within kmax edits aligns some piece within its allowance
            CHECK(exact <= 1);
            CHECK(hi - lo <= 1); // as even as the length allows
        }
}

// A segment of exactly want bases aligned to the text from *y on with d edits (positions in the
// segment chosen at random, the first and last base favoured); *y moves past the text it used.
static std::vector<uint8_t> edited_segment(const std::vector<uint8_t> &text, int64_t *y, int want, int d, Rng &rng)
{
    std::vector<int> type(d);
    int net = 0; // inserted - deleted read bases
    for (int &t : type) { t = rng.below(3); net += t == 1 ? 1 : t == 2 ? -1 : 0; }
    const int take = want - net;
    std::vector<uint8_t> s(text.begin() + *y, text.begin() + *y + take);
    *y += take;
    for (int t : type) {
        const int r = rng.below(6);
        const int at = r == 0 ? 0 : r == 1 ? (int)s.size() - 1 : rng.below((int)s.size());
        if (t == 0) s[at] = (uint8_t)((s[at] + 1 + rng.below(3)) & 3);
        else if (t == 1) {
            // each draw in its own statement: argument evaluation order is unspecified
            const int after = rng.below(2) && at + 1 <= (int)s.size() ? 1 : 0;
            const uint8_t base = (uint8_t)rng.below(4);
            s.insert(s.begin() + at + after, base);
        }
        else s.erase(s.begin() + at);
    }
    REQUIRE((int)s.size() == want);
    return s;
}

TEST_CASE("aln_meth_prove: a planted hit is found for every split of its edits over the pieces")
{
    auto &x = prove_index();
    const int64_t n = (int64_t)x.bwt->seq_len;
    Rng rng(19);
    ba::aln_meth_ph_scratch_t s;
    int planted = 0;
    for (int kmax = 3; kmax <= 7; ++kmax) {
        const int len = 40 + 16 * kmax;
        std::vector<int> pa, pe;
        pieces(len, kmax, &pa, &pe);
        const int p = (int)pe.size();
        // every composition of kmax edits into p pieces (d_0 + ... + d_{p-1} = kmax)
        std::vector<int> d(p, 0);
        std::function<void(int, int)> each = [&](int j, int left) {
            if (j == p - 1) {
                d[j] = left;
                for (int rep = 0; rep < 3; ++rep) {
                    int64_t y = 50 + rng.below((int)(n - len - 200));
                    std::vector<uint8_t> seq;
                    for (int q = 0; q < p; ++q) {
                        std::vector<uint8_t> seg = edited_segment(x.text, &y, pa[q + 1] - pa[q], d[q], rng);
                        seq.insert(seq.end(), seg.begin(), seg.end());
                    }
                    REQUIRE((int)seq.size() == len);
                    CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), len, kmax, nullptr, &s) == 0);
                    CHECK(s.steps > 0);
                    // not a row or node cap: the planted alignment reached window verification
                    CHECK(s.why == ba::ALN_METH_PH_WINDOW);
                    ++planted;
                }
                return;
            }
            for (int v = 0; v <= left; ++v) { d[j] = v; each(j + 1, left - v); }
        };
        each(0, kmax);
    }
    CHECK(planted > 300);
}

TEST_CASE("aln_meth_prove: mask-only alignments do not prevent an indexed-text no-hit proof")
{
    auto &x = prove_index();
    // Regression: the permissive masks admit five edits, but the actual indexed bases need seven.
    const std::string bases = "TGTTTTTTTGAAAGGTATTGGGGTTATTCTAATAATTGTTGTATTTTTATAATTTAAATATGATATGAGTTTGTTAGATGTTTTGTTTATNTTTTGGGGTAAATTAAACAAATGTGTGTTG";
    std::vector<uint8_t> seq;
    for (char c : bases) seq.push_back(c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4);
    std::vector<uint8_t> masks(x.text.size());
    ba::aln_meth_text_masks(x.ref, 0, (int64_t)x.text.size(), masks.data());
    CHECK(mask_ed_anywhere(seq, masks, 5) == 5);
    REQUIRE(full_ed(seq, x.text, false, true) == 7);
    ba::aln_meth_ph_scratch_t s;
    CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), 5, nullptr, &s) == 1);
    CHECK(s.why == ba::ALN_METH_PH_PROVEN);
    // The same read has a real alignment at seven edits and must not be refuted at that limit.
    CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), 7, nullptr, &s) == 0);
    // This 121-base read is too short for its pieces from kmax 20 on (11 pieces of 12 bases).
    ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), 19, nullptr, &s);
    CHECK(s.why != ba::ALN_METH_PH_SHORT);
    for (int kmax : {20, 63}) {
        CAPTURE(kmax);
        CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), kmax, nullptr, &s) == 0);
        CHECK(s.why == ba::ALN_METH_PH_SHORT);
    }
    // A limit past the piece cap is not tried, up to -n INT_MAX (kmax + 1 must not overflow), and
    // neither is a negative one.
    for (int kmax : {64, 65, 1 << 20, INT_MAX - 1, INT_MAX, -1}) {
        CAPTURE(kmax);
        CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), kmax, nullptr, &s) == 0);
        CHECK(s.why == ba::ALN_METH_PH_SHORT);
    }
}

TEST_CASE("aln_meth_prove: the piece cap admits a limit of 63 and refuses 64 on a long enough read")
{
    // 400 random bases: long enough for 32 pieces of 12 bases (kmax 63) and for 33 (kmax 64), so
    // only the piece cap tells the two apart.
    auto &x = prove_index();
    Rng rng(31);
    std::vector<uint8_t> seq(400);
    for (auto &c : seq) c = (uint8_t)rng.below(4);
    ba::aln_meth_ph_scratch_t s;
    ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), 63, nullptr, &s);
    CHECK(s.why != ba::ALN_METH_PH_SHORT);
    CHECK(s.steps > 0);
    CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), 64, nullptr, &s) == 0);
    CHECK(s.why == ba::ALN_METH_PH_SHORT);
    CHECK(s.steps == 0);
}

TEST_CASE("aln_meth_prove: past its row or lookup cap the proof gives up")
{
    // A read from the repeated unit: its pieces occur in many copies. With a cap lowered below what
    // the read needs, the proof gives up (returns 0, the search runs as usual) before it checks a
    // window.
    auto &x = prove_index();
    // The first copy of the unit on c4's C->T copy (conv contig 7), as the index text holds it.
    const bntann1_t &c4 = x.ref.conv_bns->anns[7];
    REQUIRE(c4.len > 50 + 120);
    const std::vector<uint8_t> seq(x.text.begin() + c4.offset + 50, x.text.begin() + c4.offset + 50 + 120);
    const int kmax = 4;
    ba::aln_meth_ph_scratch_t s;
    ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), kmax, nullptr, &s);
    const long rows = s.rows_seen, steps = s.steps;
    REQUIRE(rows > 8); // the repeat's pieces occur in several copies
    CHECK(s.why != ba::ALN_METH_PH_ROWS_CAP);
    CHECK(s.why != ba::ALN_METH_PH_NODES_CAP);
    s.max_rows = rows - 1;
    CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), kmax, nullptr, &s) == 0);
    CHECK(s.why == ba::ALN_METH_PH_ROWS_CAP);
    CHECK(s.rows_seen > s.max_rows);
    s.max_rows = ba::ALN_METH_PH_ROWS;
    s.max_steps = steps - 1;
    CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), kmax, nullptr, &s) == 0);
    CHECK(s.why == ba::ALN_METH_PH_NODES_CAP);
    CHECK(s.steps > s.max_steps);
    // exactly the rows and lookups it needs: neither cap is passed
    s.max_rows = rows;
    s.max_steps = steps;
    ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), kmax, nullptr, &s);
    CHECK(s.why == ba::ALN_METH_PH_WINDOW);
    // A random read: no piece occurs within its allowance, so nothing is enumerated, and the
    // lookups counted against the cap are the pieces' whole width walks, one per base, even where a
    // walk stops early once its bound passes the piece's allowance.
    Rng rng(41);
    std::vector<uint8_t> rnd(100);
    for (auto &c : rnd) c = (uint8_t)rng.below(4);
    s.max_rows = ba::ALN_METH_PH_ROWS;
    s.max_steps = ba::ALN_METH_PH_NODES;
    CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, rnd.data(), (int)rnd.size(), kmax, nullptr, &s) == 1);
    CHECK(s.rows_seen == 0);
    CHECK(s.steps == (long)rnd.size());
}

TEST_CASE("aln_meth_prove: the lookup cap also applies when no piece is enumerated")
{
    // A 24-base all-C read on an all-A reference, kmax 2: two pieces of 12 (one edit, then exact).
    // Neither piece's first base occurs, so both widths pass their allowances at once and no piece
    // is enumerated; the width walks charge one lookup per base, 24 in all. Past max_steps the proof
    // gives up there, as it does in the enumeration; within it the empty enumeration proves no hit.
    const aln_prove_test::ProveIndex x({{"a", std::string(200, 'A')}});
    const std::vector<uint8_t> seq(24, 1);
    const int kmax = 2;
    ba::aln_meth_ph_scratch_t s;
    s.max_steps = 1;
    CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), kmax, nullptr, &s) == 0);
    CHECK(s.why == ba::ALN_METH_PH_NODES_CAP);
    CHECK(s.steps == 24);
    CHECK(s.rows_seen == 0);
    CHECK(s.windows == 0);
    s.max_steps = 24; // exactly the lookups it needs
    CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), kmax, nullptr, &s) == 1);
    CHECK(s.why == ba::ALN_METH_PH_PROVEN);
    CHECK(s.steps == 24);
    CHECK(s.rows_seen == 0);
}

TEST_CASE("aln_meth_prove: the pigeonhole proof never refutes an indexed hit and proves mask no-hits")
{
    auto &x = prove_index();
    const int64_t n = (int64_t)x.bwt->seq_len;
    std::vector<uint8_t> masks(n);
    ba::aln_meth_text_masks(x.ref, 0, n, masks.data());
    Rng rng(23);
    ba::aln_meth_ph_scratch_t s;
    int proven = 0, found = 0;
    for (int t = 0; t < 160; ++t) {
        const int kmax = 3 + rng.below(4), len = 56 + rng.below(70);
        std::vector<uint8_t> seq;
        int64_t src = 0; // where a read from the text came from
        if (t % 4 == 0) { // random bases: no hit
            for (int b = 0; b < len; ++b) seq.push_back((uint8_t)rng.below(4));
        } else { // from the text with kmax - 1 .. kmax + 2 edits: near misses either side
            const int64_t y = rng.below((int)(n - len - 20));
            seq = mutate(x.text, y, len, kmax - 1 + rng.below(4), rng);
            src = y;
        }
        if (t % 9 == 0) seq[rng.below((int)seq.size())] = 4;
        // full DP over the whole text costs seconds per case: the bit-parallel equivalents, each
        // checked against full DP on a slice around the read's source (the text's start for a
        // random read)
        const int masked_ed = mask_search_ed(seq, masks, kmax);
        const int indexed_ed = search_ed(seq, x.text);
        {
            const int64_t b = std::max<int64_t>(0, src - 100), e = std::min<int64_t>(n, src + len + 100);
            const std::vector<uint8_t> slice(x.text.begin() + b, x.text.begin() + e);
            const std::vector<uint8_t> mslice(masks.begin() + b, masks.begin() + e);
            CHECK(search_ed(seq, slice) == full_ed(seq, slice, false, true));
            CHECK(mask_search_ed(seq, mslice, kmax) == mask_ed_anywhere(seq, mslice, kmax));
        }
        const int got = ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), kmax, nullptr, &s);
        INFO("t=" << t << " kmax=" << kmax << " indexed_ed=" << indexed_ed << " masked_ed=" << masked_ed);
        CHECK(masked_ed <= indexed_ed);
        // Safety is against the actual index, independently recovered through the suffix array.
        if (indexed_ed <= kmax) CHECK(got == 0);
        if (got) CHECK(indexed_ed > kmax);
        // A mask no-hit is sufficient but not necessary: piece enumeration uses actual bases.
        // No resource cap binds on this small index.
        if (masked_ed > kmax) CHECK(got == 1);
        (got ? proven : found) += 1;
    }
    CHECK(proven > 40);
    CHECK(found > 30);
}

TEST_CASE("aln_meth_prove: checking the starts reported more than once first leaves every outcome as it was")
{
    // aln_meth_pigeonhole checks the starts two or more rows report before the merged ranges
    // (vote_first, on by default). Each such range lies inside a merged one, so the outcome must be
    // the same with and without that pass: the return value, the reason and the counts of lookups
    // and rows, read by read. Reads from the text with kmax - 2 to kmax + 2 edits, so that pieces
    // agree on a diagonal both where a hit exists (the pass finds the surviving range sooner) and
    // where it does not (the pass refutes the range and the merged ranges still prove the read).
    // Each outcome is also held to the independent edit distances over the whole text.
    auto &x = prove_index();
    const int64_t n = (int64_t)x.bwt->seq_len;
    std::vector<uint8_t> masks(n);
    ba::aln_meth_text_masks(x.ref, 0, n, masks.data());
    Rng rng(31);
    ba::aln_meth_ph_scratch_t s;
    int sooner = 0, proven_after_pass = 0, proven = 0, found = 0;
    for (int t = 0; t < 240; ++t) {
        const int kmax = 3 + rng.below(4), len = 56 + rng.below(70);
        const int64_t y = rng.below((int)(n - len - 20));
        std::vector<uint8_t> seq = mutate(x.text, y, len, std::max(0, kmax - 2 + rng.below(5)), rng);
        const int L = (int)seq.size();
        s.vote_first = true;
        const int a = ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), L, kmax, nullptr, &s);
        const int why_a = s.why;
        const long steps_a = s.steps, rows_a = s.rows_seen, win_a = s.windows;
        s.vote_first = false;
        const int b = ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), L, kmax, nullptr, &s);
        const long win_b = s.windows;
        s.vote_first = true;
        const int indexed_ed = search_ed(seq, x.text), masked_ed = mask_search_ed(seq, masks, kmax);
        INFO("t=" << t << " kmax=" << kmax << " indexed_ed=" << indexed_ed << " masked_ed=" << masked_ed);
        CHECK(a == b);
        CHECK(why_a == s.why);
        CHECK(steps_a == s.steps);
        CHECK(rows_a == s.rows_seen);
        if (indexed_ed <= kmax) CHECK(a == 0);
        if (masked_ed > kmax) CHECK(a == 1);
        sooner += win_a < win_b; // the pass found the surviving range with fewer refutations
        proven_after_pass += a == 1 && win_a > win_b; // the pass ran and refuted every range it checked
        (a ? proven : found) += 1;
    }
    CHECK(proven > 30);
    CHECK(found > 30);
    CHECK(sooner > 5);
    CHECK(proven_after_pass > 10);
}

TEST_CASE("aln_meth_prove: on a plain index the masks are the indexed base, or any base in an N run")
{
    auto &x = prove_index_plain();
    const int64_t n = (int64_t)x.bwt->seq_len;
    REQUIRE(n == 2 * (int64_t)x.ref.bns->l_pac);
    std::vector<uint8_t> m(n);
    ba::aln_meth_text_masks(x.ref, 0, n, m.data());
    // the fixture's one N run: c2[1500, 1530), and its reverse complement on the other strand
    const int64_t l_pac = (int64_t)x.ref.bns->l_pac, nb = (int64_t)x.ref.bns->anns[1].offset + 1500, ne = nb + 30;
    int64_t any = 0;
    for (int64_t y = 0; y < n; ++y) {
        CAPTURE(y);
        const bool in_n = (y >= nb && y < ne) || (y >= 2 * l_pac - ne && y < 2 * l_pac - nb);
        REQUIRE(m[y] == (in_n ? 0xf : 1u << x.text[y]));
        any += in_n;
    }
    CHECK(any == 2 * 30);
    Rng rng(11);
    for (int t = 0; t < 2000; ++t) {
        const int64_t y0 = rng.below((int)n), len = rng.below(300);
        const int64_t y1 = std::min(n, y0 + len);
        std::vector<uint8_t> w(y1 - y0);
        ba::aln_meth_text_masks(x.ref, y0, y1, w.data());
        for (int64_t y = y0; y < y1; ++y) REQUIRE(w[y - y0] == m[y]);
    }
}

TEST_CASE("aln_meth_prove: plain-index ambiguous masks are not indexed occurrences")
{
    auto &x = prove_index_plain();
    // Derived from text [5480, 5552), changing only bases in the original N run [5500, 5530).
    const std::string bases = "GGACTGATCGTTTGACCTGTGTTTCCGCTGAGAGGAATCTGAGATATTTATCAATAACAGCAGATGCCACTT";
    std::vector<uint8_t> seq;
    for (char c : bases) seq.push_back(c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3);
    std::vector<uint8_t> masks(x.text.size());
    ba::aln_meth_text_masks(x.ref, 0, (int64_t)x.text.size(), masks.data());
    const int masked_ed = mask_ed_anywhere(seq, masks, 3);
    const int indexed_ed = full_ed(seq, x.text, false, true);
    ba::aln_meth_ph_scratch_t s;
    const int got = ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), 3, nullptr, &s);
    CHECK(masked_ed == 0);
    REQUIRE(indexed_ed == 21);
    CHECK(got == 1);
    // An actual indexed substring crossing that same run must never be refuted.
    seq.assign(x.text.begin() + 5480, x.text.begin() + 5552);
    REQUIRE(full_ed(seq, x.text, false, true) == 0);
    CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), (int)seq.size(), 3, nullptr, &s) == 0);
}

TEST_CASE("aln_meth_prove: on a plain index the proof never refutes an indexed hit and proves mask no-hits")
{
    auto &x = prove_index_plain();
    const int64_t n = (int64_t)x.bwt->seq_len;
    std::vector<uint8_t> masks(n);
    ba::aln_meth_text_masks(x.ref, 0, n, masks.data());
    Rng rng(29);
    ba::aln_meth_ph_scratch_t s;
    int proven = 0, found = 0, refused_short = 0;
    for (int t = 0; t < 160; ++t) {
        const int kmax = 3 + rng.below(4), len = 40 + rng.below(80);
        std::vector<uint8_t> seq;
        int64_t src = 0; // where a read from the text came from
        if (t % 4 == 0) {
            for (int b = 0; b < len; ++b) seq.push_back((uint8_t)rng.below(4));
        } else {
            const int64_t y = rng.below((int)(n - len - 20));
            seq = mutate(x.text, y, len, kmax - 1 + rng.below(4), rng);
            src = y;
        }
        if (t % 9 == 0) seq[rng.below((int)seq.size())] = 4;
        const int L = (int)seq.size(); // mutate inserts and erases bases: the proof's length, not len
        // bit-parallel whole-text oracles (full DP costs seconds per case), each checked against
        // full DP on a slice around the read's source (the text's start for a random read)
        const int masked_ed = mask_search_ed(seq, masks, kmax);
        const int indexed_ed = search_ed(seq, x.text);
        {
            const int64_t b = std::max<int64_t>(0, src - 100), e = std::min<int64_t>(n, src + L + 100);
            const std::vector<uint8_t> slice(x.text.begin() + b, x.text.begin() + e);
            const std::vector<uint8_t> mslice(masks.begin() + b, masks.begin() + e);
            CHECK(search_ed(seq, slice) == full_ed(seq, slice, false, true));
            CHECK(mask_search_ed(seq, mslice, kmax) == mask_ed_anywhere(seq, mslice, kmax));
        }
        const int got = ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), L, kmax, nullptr, &s);
        INFO("t=" << t << " kmax=" << kmax << " indexed_ed=" << indexed_ed << " masked_ed=" << masked_ed);
        CHECK(masked_ed <= indexed_ed);
        // Ambiguous text masks are permissive; safety must be checked against actual indexed bases.
        if (indexed_ed <= kmax) CHECK(got == 0);
        if (got) CHECK(indexed_ed > kmax);
        // A read too short for the pieces (fewer than ALN_METH_PH_MIN_PIECE bases each) is refused
        // by design; any other mask no-hit is proven.
        std::vector<int> pa, pe;
        pieces(L, kmax, &pa, &pe);
        const bool short_read = L < (int)pe.size() * ba::ALN_METH_PH_MIN_PIECE;
        refused_short += short_read;
        CHECK((s.why == ba::ALN_METH_PH_SHORT) == short_read);
        if (masked_ed > kmax && !short_read) CHECK(got == 1);
        (got ? proven : found) += 1;
    }
    CHECK(proven > 40);
    CHECK(found > 30);
    CHECK(refused_short > 0); // the SHORT refusal is reached, not only the proof
    // The refusal's bound itself: a read one base shorter than the pieces need is refused, one of
    // exactly that length is tried.
    for (int kmax = 3; kmax <= 6; ++kmax) {
        std::vector<int> pa, pe;
        pieces(100, kmax, &pa, &pe);
        const int need = (int)pe.size() * ba::ALN_METH_PH_MIN_PIECE;
        for (const int L : {need - 1, need}) {
            std::vector<uint8_t> seq;
            for (int b = 0; b < L; ++b) seq.push_back((uint8_t)rng.below(4));
            ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), L, kmax, nullptr, &s);
            CAPTURE(kmax);
            CAPTURE(L);
            CHECK((s.why == ba::ALN_METH_PH_SHORT) == (L < need));
        }
    }
}

TEST_CASE("aln_meth_prove: the proof uses the search's widths for its first piece and agrees without them")
{
    auto &x = prove_index();
    const int64_t n = (int64_t)x.bwt->seq_len;
    Rng rng(29);
    ba::aln_meth_ph_scratch_t s;
    for (int t = 0; t < 200; ++t) {
        const int kmax = 3 + rng.below(4), len = 60 + rng.below(60);
        const int64_t y = rng.below((int)(n - len - 20));
        std::vector<uint8_t> seq = mutate(x.text, y, len, kmax + rng.below(3) - 1, rng);
        const int L = (int)seq.size();
        // the search's widths: bwt_cal_width on the uncomplemented bases
        std::vector<uint8_t> v(L);
        for (int b = 0; b < L; ++b) v[b] = seq[b] > 3 ? 4 : (uint8_t)(3 - seq[b]);
        std::vector<ba::bwt_width_t> w(L + 1);
        ba::bwt_cal_width(x.bwt, L, v.data(), w.data());
        const int a = ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), L, kmax, w.data(), &s);
        const long s1 = s.steps, r1 = s.rows_seen;
        const int b = ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), L, kmax, nullptr, &s);
        const long s2 = s.steps, r2 = s.rows_seen;
        CHECK(a == b);
        CHECK(r1 == r2);
        // the widths replace piece 0's walk: one Occ lookup fewer per base of it (the read has no N)
        std::vector<int> pa, pe;
        pieces(L, kmax, &pa, &pe);
        CHECK(s2 - s1 == pa[1]);
    }
}

TEST_CASE("aln_meth_prove: exact-count precheck abandons capped attempts without proving planted hits")
{
    // A read copied from the text: every piece occurs exactly, so with max_rows 0 the exact
    // occurrences alone pass the row cap right after the width walks. The proof gives up there
    // (ROWS_CAP, no enumeration lookups) even though the read has a hit, and the lookup cap keeps
    // its precedence: past max_steps the same attempt ends NODES_CAP instead.
    auto &x = prove_index();
    ba::aln_meth_ph_scratch_t scratch;
    scratch.max_rows = 0;
    for (int k : {3, 4, 5, 6, 7}) {
        CAPTURE(k);
        const int len = 120, p0 = len / ((k + 2) / 2); // piece 0's length
        std::vector<uint8_t> seq(x.text.begin() + 100, x.text.begin() + 100 + len), complement(len);
        for (int a = 0; a < len; ++a) complement[a] = (uint8_t)(3 - seq[a]);
        std::vector<ba::bwt_width_t> width(len + 1);
        ba::bwt_cal_width(x.bwt, len, complement.data(), width.data());
        REQUIRE(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), len, k, width.data(), &scratch) == 0);
        const long walked = scratch.steps, counted = scratch.rows_seen;
        CHECK(scratch.why == ba::ALN_METH_PH_ROWS_CAP);
        CHECK(counted > 0);
        CHECK(walked == len - p0); // only width walks, no approximate frontier
        CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), len, k, nullptr, &scratch) == 0);
        CHECK(scratch.why == ba::ALN_METH_PH_ROWS_CAP);
        CHECK(scratch.rows_seen == counted);
        CHECK(scratch.steps == walked + p0);
        // the lookup cap is checked first
        scratch.max_steps = walked - 1;
        CHECK(ba::aln_meth_pigeonhole(x.bwt, x.ref, seq.data(), len, k, width.data(), &scratch) == 0);
        CHECK(scratch.why == ba::ALN_METH_PH_NODES_CAP);
        CHECK(scratch.rows_seen == 0);
        scratch.max_steps = ba::ALN_METH_PH_NODES;
    }
}

TEST_SUITE_END();
