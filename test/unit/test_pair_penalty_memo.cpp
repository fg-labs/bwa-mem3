// Unit tests for mem_pair's memoised insert-size penalty term, its single-scan pick, and the
// small-integer log table (src/pair_penalty.h, src/log_int.h).
//
// Every memoised or tabled value must be bit-identical to the expression it replaced, including
// the far tails where erfc underflows to 0 and log returns -inf, the std == 0 guard, a new batch's
// statistics (re-keying), and windows wider than the memo's span. The pick must give the same best
// pairing, sub and n_sub as reading the ascending-sorted list, including heavy score ties.

#include "doctest/doctest.h"

#include "log_int.h"
#include "pair_penalty.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <random>
#include <vector>

namespace {

uint64_t bits(double d) { uint64_t u; std::memcpy(&u, &d, sizeof u); return u; }

// The penalty term exactly as mem_pair wrote it before the memo.
double reference(const mem_pestat_t &p, int64_t dist)
{
    double ns = p.std > 0. ? (dist - p.avg) / p.std : 0.;
    return .721 * log(2. * erfc(fabs(ns) * M_SQRT1_2));
}

mem_pestat_t pes_of(int low, int high, double avg, double std)
{
    mem_pestat_t p;
    std::memset(&p, 0, sizeof p);
    p.low = low; p.high = high; p.avg = avg; p.std = std;
    return p;
}

}  // namespace

TEST_CASE("pair penalty memo is bit-identical to the direct term"
          * doctest::test_suite("unit/pair")) {
    std::mt19937_64 g(0x5eed1234);
    PairPenaltyMemo memo;
    for (int round = 0; round < 40; ++round) {
        mem_pestat_t pes[4];
        for (int d = 0; d < 4; ++d) {
            const double avg = 50. + (double) (g() % 600000) / 100.;
            // std from tiny (tails underflow fast) to wide, and 0 (the ns = 0 guard)
            const double std = (round % 7 == 3 && d == 1) ? 0. : 0.01 + (double) (g() % 300000) / 100.;
            const int low = (int) (g() % 400);
            const int high = round % 5 == 0 && d == 2 ? low + PairPenaltyMemo::SPAN + 500  // past the span
                                                      : low + 1 + (int) (g() % 20000);
            pes[d] = pes_of(low, high, avg, std);
        }
        memo.reset_for(pes);
        for (int pass = 0; pass < 2; ++pass)   // miss, then hit
            for (int d = 0; d < 4; ++d)
                for (int s = 0; s < 400; ++s) {
                    const int64_t dist = pes[d].low + (int64_t) (g() % ((uint64_t) (pes[d].high - pes[d].low) + 1));
                    const double want = reference(pes[d], dist);
                    const double got = memo.get(pes[d], d, dist);
                    REQUIRE(bits(got) == bits(want));
                }
        // the window edges, and the tails where erfc underflows to 0 (log -> -inf)
        for (int d = 0; d < 4; ++d)
            for (int64_t dist : {(int64_t) pes[d].low, (int64_t) pes[d].high})
                CHECK(bits(memo.get(pes[d], d, dist)) == bits(reference(pes[d], dist)));
    }
    // an extreme tail: erfc(ns/sqrt2) underflows, the term is -inf, and q's isfinite guard sees it
    mem_pestat_t tail = pes_of(0, 100000, 10., 0.5);
    mem_pestat_t four[4] = {tail, tail, tail, tail};
    memo.reset_for(four);
    const double t = memo.get(tail, 0, 99999);
    CHECK(std::isinf(t));
    CHECK(bits(t) == bits(reference(tail, 99999)));
    // a NaN average makes a NaN term: still the same NaN (recomputed each time)
    mem_pestat_t nanp = pes_of(0, 10, NAN, 1.);
    mem_pestat_t fourn[4] = {nanp, nanp, nanp, nanp};
    memo.reset_for(fourn);
    CHECK(std::isnan(memo.get(nanp, 3, 5)));
    CHECK(std::isnan(memo.get(nanp, 3, 5)));
}

TEST_CASE("pair penalty memo: every distance of a window, both sweep orders, against the direct term"
          * doctest::test_suite("unit/pair")) {
    // Every insert size of each window, swept upward on one memo and downward on another, so a
    // slot read for the wrong distance (an off-by-one in the index or the range) returns a
    // neighbour's already-filled value and is caught. std runs from 0 (the ns = 0 guard) and
    // tiny (the tails underflow within a few bases) to wider than the window.
    const struct { int low, high; double avg, std; } cases[] = {
        {180, 420, 300., 30.},  {1, 600, 250., 0.},     {50, 450, 250., 1e-3}, {0, 2000, 900., 0.4},
        {10, 1200, 600., 5000.}, {300, 300, 300., 12.}, {7, 8007, 4000., 333.}};
    for (const auto &c : cases) {
        CAPTURE(c.low);
        CAPTURE(c.std);
        const mem_pestat_t p = pes_of(c.low, c.high, c.avg, c.std);
        mem_pestat_t four[4] = {p, p, p, p};
        PairPenaltyMemo up, down;
        up.reset_for(four);
        down.reset_for(four);
        for (int pass = 0; pass < 2; ++pass)   // fill, then read back the filled slots
            for (int64_t d = c.low; d <= c.high; ++d) {
                const int64_t e = (int64_t) c.high - (d - c.low);
                REQUIRE(bits(up.get(p, 1, d)) == bits(reference(p, d)));
                REQUIRE(bits(down.get(p, 2, e)) == bits(reference(p, e)));
            }
    }
}

TEST_CASE("pair penalty memo: a window wider than the span is exact across the span's edge"
          * doctest::test_suite("unit/pair")) {
    // [low, low + SPAN) is memoised and the rest computed directly; the edge on both sides, and
    // every distance near it, in both orders.
    const int low = 25, high = low + PairPenaltyMemo::SPAN + 300;
    const mem_pestat_t p = pes_of(low, high, low + PairPenaltyMemo::SPAN - 10., 40.);
    mem_pestat_t four[4] = {p, p, p, p};
    PairPenaltyMemo memo;
    memo.reset_for(four);
    const int64_t edge = (int64_t) low + PairPenaltyMemo::SPAN;
    for (int pass = 0; pass < 2; ++pass) {
        for (int64_t d = edge - 200; d <= edge + 200; ++d)
            REQUIRE(bits(memo.get(p, 0, d)) == bits(reference(p, d)));
        for (int64_t d = edge + 200; d >= edge - 200; --d)
            REQUIRE(bits(memo.get(p, 3, d)) == bits(reference(p, d)));
        CHECK(bits(memo.get(p, 0, low)) == bits(reference(p, low)));
        CHECK(bits(memo.get(p, 0, high)) == bits(reference(p, high)));
    }
}

TEST_CASE("pair penalty memo: a change to any one field of an orientation re-keys it"
          * doctest::test_suite("unit/pair")) {
    // Fill a window, then change one of low, high, avg, std (the rest kept) and read every
    // distance of the new window: a slot kept across the change would hold the old term, or the
    // old index's term (low moves every slot's distance).
    const mem_pestat_t base = pes_of(100, 700, 400., 45.);
    for (int field = 0; field < 4; ++field) {
        CAPTURE(field);
        mem_pestat_t next = base;
        if (field == 0) next.low = 103;
        if (field == 1) next.high = 1100;
        if (field == 2) next.avg = 400.5;
        if (field == 3) next.std = 45.25;
        PairPenaltyMemo memo;
        mem_pestat_t a4[4] = {base, base, base, base}, b4[4] = {base, next, base, base};
        memo.reset_for(a4);
        for (int64_t d = base.low; d <= base.high; ++d) (void) memo.get(base, 1, d);
        memo.reset_for(b4);
        for (int64_t d = next.low; d <= next.high; ++d)
            REQUIRE(bits(memo.get(next, 1, d)) == bits(reference(next, d)));
        // the untouched orientations still answer for their own statistics
        for (int64_t d = base.low; d <= base.high; d += 37)
            REQUIRE(bits(memo.get(base, 0, d)) == bits(reference(base, d)));
    }
}

TEST_CASE("pair penalty memo re-keys when a batch's statistics change"
          * doctest::test_suite("unit/pair")) {
    PairPenaltyMemo memo;
    mem_pestat_t a = pes_of(10, 900, 400., 50.), b = a;
    b.avg = 401.;
    mem_pestat_t pa[4] = {a, a, a, a}, pb[4] = {a, b, a, a};
    memo.reset_for(pa);
    CHECK(bits(memo.get(a, 1, 500)) == bits(reference(a, 500)));
    memo.reset_for(pb);   // orientation 1 changed: its slot must not be reused
    CHECK(bits(memo.get(b, 1, 500)) == bits(reference(b, 500)));
    CHECK(bits(memo.get(b, 1, 500)) != bits(reference(a, 500)));
    CHECK(bits(memo.get(a, 0, 500)) == bits(reference(a, 500)));
}

TEST_CASE("mem_pair_pick matches the ascending-sorted list"
          * doctest::test_suite("unit/pair")) {
    std::mt19937_64 g(0xabcdef);
    for (size_t n : {1, 2, 3, 7, 40, 300})
        for (uint64_t spread : {2ull, 9ull, 1000ull})
            for (int tmp : {0, 5, 11})
                for (int rep = 0; rep < 20; ++rep) {
                    std::vector<pair64_t> u(n);
                    for (size_t j = 0; j < n; ++j) {
                        u[j].x = (g() % spread) << 32 | (g() & 0xffff);
                        u[j].y = (uint64_t) j;   // distinct keys, as mem_pair's (k, i)
                    }
                    int sub = -1, n_sub = -1;
                    const size_t best = mem_pair_pick(u.data(), n, tmp, &sub, &n_sub);
                    std::vector<pair64_t> s = u;
                    std::sort(s.begin(), s.end(), [](const pair64_t &a, const pair64_t &b) { return pair64_lt(a, b); });
                    int want_sub = n > 1 ? (int) (s[n - 2].x >> 32) : 0, want_n = 0;
                    for (long i = (long) n - 2; i >= 0; --i)
                        if (want_sub - (int) (s[i].x >> 32) <= tmp) ++want_n;
                    CHECK(u[best].x == s[n - 1].x);
                    CHECK(u[best].y == s[n - 1].y);
                    CHECK(sub == want_sub);
                    CHECK(n_sub == want_n);
                }
}

TEST_CASE("mem_pair_pick: ties on the score and on the whole x go to the larger y"
          * doctest::test_suite("unit/pair")) {
    // Every candidate with the same x: the best is the largest y (pair64_lt's tie-break), sub is
    // that same score and every other candidate counts toward n_sub. Then all on one score with
    // distinct hashes, and many candidates (mem_pair's u can hold thousands on a repeat).
    std::mt19937_64 g(0x7155);
    for (size_t n : {2, 5, 64, 3000}) {
        CAPTURE(n);
        std::vector<pair64_t> u(n);
        std::vector<uint64_t> ys(n);
        for (size_t j = 0; j < n; ++j) ys[j] = (uint64_t) (g() % 50000) << 32 | j;
        for (size_t j = 0; j < n; ++j) u[j].x = (uint64_t) 77 << 32 | 0x1234, u[j].y = ys[j];
        int sub = -1, n_sub = -1;
        size_t best = mem_pair_pick(u.data(), n, 0, &sub, &n_sub);
        CHECK(u[best].y == *std::max_element(ys.begin(), ys.end()));
        CHECK(sub == 77);
        CHECK(n_sub == (int) n - 1);
        // equal scores, distinct low halves: the largest low half wins whatever its position
        for (size_t j = 0; j < n; ++j) u[j].x = (uint64_t) 77 << 32 | (uint32_t) (g() >> 1);
        size_t want = 0;
        for (size_t j = 1; j < n; ++j)
            if (u[j].x > u[want].x || (u[j].x == u[want].x && u[j].y > u[want].y)) want = j;
        best = mem_pair_pick(u.data(), n, 0, &sub, &n_sub);
        CHECK(best == want);
        CHECK(sub == 77);
        CHECK(n_sub == (int) n - 1);
        // one strictly best score: sub drops to the shared score, n_sub counts within tmp of it
        u[n / 2].x = (uint64_t) 90 << 32;
        for (size_t j = 0; j < n; ++j)
            if (j != n / 2) u[j].x = (uint64_t) (70 + j % 8) << 32 | (uint32_t) j;
        int want_sub = 0;
        for (size_t j = 0; j < n; ++j)
            if (j != n / 2) want_sub = std::max(want_sub, 70 + (int) (j % 8));
        int want_n = 0;
        for (size_t j = 0; j < n; ++j)
            if (j != n / 2 && want_sub - (70 + (int) (j % 8)) <= 3) ++want_n;
        best = mem_pair_pick(u.data(), n, 3, &sub, &n_sub);
        CHECK(best == n / 2);
        CHECK(sub == want_sub);
        CHECK(n_sub == want_n);
    }
}

TEST_CASE("bwa_log_int is libm log bit for bit"
          * doctest::test_suite("unit/pair")) {
    for (int n : {-3, -1, 0, 1, 2, 3, 149, 150, 151, 1022, 1023, 1024, 1025, 5000, 2147483647}) {
        const double want = log((double) n);
        const double got = bwa_log_int(n);
        if (std::isnan(want)) CHECK(std::isnan(got));
        else CHECK(bits(got) == bits(want));
    }
    for (int n = 0; n < 2048; ++n) CHECK(bits(bwa_log_int(n)) == bits(log((double) n)));
    // The count correction widens before adding one, including at INT32_MAX.
    for (int k = 0; k < 2000; ++k) CHECK(bits(bwa_log_int((int64_t) k + 1)) == bits(log((double) k + 1.)));
    const int counts[] = {1022, 1023, 1024, INT32_MAX - 1, INT32_MAX};
    for (int k : counts) CHECK(bits(bwa_log_int((int64_t) k + 1)) == bits(log((double) k + 1.)));
}

TEST_CASE("bwa_log_int preserves wide values beyond the int boundary"
          * doctest::test_suite("unit/pair")) {
    const int64_t values[] = {INT64_MIN, -1, 0, 1, 1023, 1024,
                              (int64_t) INT32_MAX + 1, INT64_MAX};
    for (int64_t n : values) {
        const double want = log((double) n);
        const double got = bwa_log_int(n);
        if (std::isnan(want)) CHECK(std::isnan(got));
        else CHECK(bits(got) == bits(want));
    }
}
