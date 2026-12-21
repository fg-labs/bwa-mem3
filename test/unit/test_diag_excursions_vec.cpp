// test/unit/test_diag_excursions_vec.cpp
//
// Gate for the int16-lane form of bwa_global_diag_certified's excursion scan
// (src/cigar_cert.cpp): on every tier with a vector form, the vector form (wherever the
// predicate the dispatch shares with the hook lets it run) and the dispatched scan must return
// the scalar scan's answer. The
// inputs are near-diagonal pairs (a query copied from the reference with sparse substitutions,
// N bases and short shifted runs, so walks run across the whole read), periodic references (so
// shifted diagonals score), and fully random pairs, under the default matrix, random
// match/mismatch ones (symmetric or not), saturating int8 matrices (entries at -128 and 127), and 7-letter matrices like the cpg
// alphabet's; with every band v from 1 to 16 (both lane widths and their ends), gap opens from 0
// to the vector bound and past it (the scalar fallback), and lengths from 1 to 3000 (the padded
// end copies at both ends of the read and the lanes the ends mask off). A sabotage control runs the
// vector form with diagonal v dropped from its lanes and requires the comparison to catch it.

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

#include "doctest/doctest.h"

#include "bwa.h"

namespace {

struct Case {
    int M, o_min, e_pair, v;
    std::vector<int8_t> mat;
    std::vector<uint8_t> q, t;
};

Case make_case(std::mt19937_64 &g, int it)
{
    auto below = [&](int n) { return (int) (g() % (uint64_t) n); };
    Case c;
    c.M = below(4) == 0 ? 7 : 5;
    const int MM = c.M * c.M;
    c.mat.assign(MM, 0);
    const int kind = it % 4;
    if (kind == 0 && c.M == 5) {   // the default scoring and its neighbours
        int8_t m[25];
        const int a = 1 + below(3);   // draws in a fixed order: argument order is unspecified
        bwa_fill_scmat(a, 1 + below(6), m);
        c.mat.assign(m, m + 25);
    } else if (kind == 1) {        // saturating int8 entries
        for (int i = 0; i < MM; ++i) c.mat[i] = below(3) == 0 ? -128 : below(2) ? (int8_t) (below(256) - 128) : -100;
        for (int i = 0; i < c.M; ++i) c.mat[i * c.M + i] = below(2) ? 127 : (int8_t) (60 + below(68));
    } else {                       // random match/mismatch matrices, symmetric or not
        const int a = 1 + below(10), b = 1 + below(20);
        for (int r = 0; r < c.M; ++r)
            for (int q = 0; q < c.M; ++q) c.mat[r * c.M + q] = r == q ? a : -b;
        if (below(2)) {   // an off-diagonal cell at or above the match (draws in a fixed order)
            const int cell = below(MM);
            c.mat[cell] = (int8_t) (a + below(3));
        }
        if (below(3) == 0) for (int r = 0; r < c.M; ++r) c.mat[r * c.M + 4 % c.M] = c.mat[4 % c.M * c.M + r] = -1;
    }
    // gap opens: small ones (the scan runs), the vector bound's edges and past it (scalar fallback)
    const int og = below(10);
    c.o_min = og < 6 ? below(12) : og == 6 ? 4096 : og == 7 ? 4095 : og == 8 ? 4097 + below(5000) : below(4097);
    if (kind == 1 && og < 6) c.o_min = below(600);
    c.e_pair = below(4) == 0 ? below(400) : 2 + below(6);
    c.v = 1 + below(16);
    const int lk = below(10);
    const int L = lk == 0 ? 1 + below(20) : lk < 8 ? 20 + below(300) : 300 + below(2700);
    c.t.resize(L);
    const int alpha = c.M == 7 && below(2) ? 7 : below(3) == 0 ? 5 : 4;   // with N bases, or the 7 codes
    const int period = below(3) == 0 ? 1 + below(6) : 0;
    for (int i = 0; i < L; ++i) c.t[i] = period && i >= period ? c.t[i - period] : (uint8_t) below(alpha);
    if (below(8) == 0) {   // unrelated query
        c.q.resize(L);
        for (int i = 0; i < L; ++i) c.q[i] = (uint8_t) below(alpha);
    } else {
        c.q = c.t;
        const int mm = below(3) == 0 ? below(4) : below(1 + L / 8);
        for (int k = 0; k < mm; ++k) {
            const int at = below(L);
            c.q[at] = (uint8_t) below(alpha);
        }
        if (L > 8 && below(3) == 0) {   // a short run shifted by up to v: a gaining or tying excursion
            const int len = 2 + below(6), sh = 1 + below(c.v), p = below(L);
            for (int k = 0; k < len && p + k + sh < L; ++k) c.q[p + k] = c.t[p + k + sh];
        }
    }
    return c;
}

// Whether this host must run a vector form, worked out without the scan's own gate
// (bwamem3_x86_avx2_usable), so that a gate that wrongly turns the vector form off fails the
// floors below instead of switching them off too: arm64 always; x86-64 when the CPU has AVX2
// (every supported host: the aligner requires it) and BWAMEM3_FORCE_TIER does not name a tier
// below AVX2, which the scan honours by running scalar.
bool vec_form_expected()
{
#if defined(__aarch64__)
    return true;
#elif defined(__x86_64__)
    if (const char *f = getenv("BWAMEM3_FORCE_TIER")) {
        for (const char *lower : {"scalar", "sse41", "sse4.1", "sse42", "sse4.2", "avx"})
            if (strcmp(f, lower) == 0) return false;
    }
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2");
#else
    return false;
#endif
}

}  // namespace

TEST_CASE("bwa_diag_excursions: the vector scan returns the scalar scan's answer"
          * doctest::test_suite("unit/cigar")) {
    std::mt19937_64 g(0xE8C0517ull);
    long n = 0, yes = 0, no = 0, vec = 0, sab_diff = 0, long_yes = 0, wide_yes = 0, narrow_yes = 0, m7 = 0;
    // 6000 cases keep every floor below with margin (the inputs are seeded, so the scalar counts
    // (certified, declined and the three certified splits) are the same on every host, while
    // vector_tier_cases and sabotage_caught depend on whether the host runs a vector form;
    // 12000 took twice as long for no case the floors need).
    for (int it = 0; it < 6000; ++it) {
        const Case c = make_case(g, it);
        const int L = (int) c.t.size();
        const int s0 = bwa_diag_excursions_test(c.mat.data(), c.M, c.o_min, c.e_pair, c.v, L, c.q.data(), c.t.data(), 0);
        const int s1 = bwa_diag_excursions_test(c.mat.data(), c.M, c.o_min, c.e_pair, c.v, L, c.q.data(), c.t.data(), 1);
        const int s2 = bwa_diag_excursions_test(c.mat.data(), c.M, c.o_min, c.e_pair, c.v, L, c.q.data(), c.t.data(), 2);
        const int s3 = bwa_diag_excursions_test(c.mat.data(), c.M, c.o_min, c.e_pair, c.v, L, c.q.data(), c.t.data(), 3);
        ++n;
        if (s0 != s1 || (s3 >= 0 && s3 != s0)) {
            FAIL_CHECK("M=" << c.M << " o_min=" << c.o_min << " e_pair=" << c.e_pair << " v=" << c.v << " L=" << L
                            << " scalar=" << s0 << " dispatched=" << s1 << " vector=" << s3);
        }
        s0 ? ++yes : ++no;
        if (s0 && L >= 300) ++long_yes;
        if (s0 && c.v > 8) ++wide_yes;
        if (s0 && c.v <= 8) ++narrow_yes;
        if (c.M == 7) ++m7;
        if (s3 >= 0) {
            ++vec;
            if (s2 != s0) ++sab_diff;
        }
    }
    MESSAGE("cases=" << n << " certified=" << yes << " declined=" << no << " long_certified=" << long_yes
                     << " v>8_certified=" << wide_yes << " v<=8_certified=" << narrow_yes << " m7=" << m7
                     << " vector_tier_cases=" << vec << " sabotage_caught=" << sab_diff);
    CHECK(yes > 2500);
    CHECK(no > 1000);
    CHECK(long_yes > 500);
    CHECK(wide_yes > 1000);
    CHECK(narrow_yes > 1000);
    // every supported host runs a vector form, even when this test's libbwa is compiled below
    // AVX2, unless BWAMEM3_FORCE_TIER holds an x86 run below it
    if (vec_form_expected()) CHECK(vec > 0);
    // the sabotage control: dropping one diagonal from the lanes must change some answers, or
    // the comparison above could not tell a broken vector form from a correct one
    if (vec > 0) CHECK(sab_diff > 40);
}

TEST_CASE("bwa_diag_excursions: adversarial edges of the lane bound"
          * doctest::test_suite("unit/cigar")) {
    // Each block checks the vector form and the dispatch against the scalar scan, and floors the
    // outcomes so that a wrong answer for the wrong reason cannot pass as an agreeing one.
    // scan(...) runs paths 0, 1 and 3 and returns the scalar answer; vec counts path-3 runs.
    long vec = 0;
    auto scan = [&](const std::vector<int8_t> &mat, int M, int o_min, int e_pair, int v, const std::vector<uint8_t> &q,
                    const std::vector<uint8_t> &t) {
        const int L = (int) t.size();
        const int s0 = bwa_diag_excursions_test(mat.data(), M, o_min, e_pair, v, L, q.data(), t.data(), 0);
        const int s1 = bwa_diag_excursions_test(mat.data(), M, o_min, e_pair, v, L, q.data(), t.data(), 1);
        const int s3 = bwa_diag_excursions_test(mat.data(), M, o_min, e_pair, v, L, q.data(), t.data(), 3);
        CHECK_MESSAGE((s0 == s1 && (s3 < 0 || s3 == s0)),
                      "M=" << M << " v=" << v << " L=" << L << " o=" << o_min << " e=" << e_pair << " scalar=" << s0
                           << " dispatched=" << s1 << " vector=" << s3);
        if (s3 >= 0) ++vec;
        return s0;
    };
    std::mt19937_64 g(0xADE65ull);
    auto below = [&](int n) { return (int) (g() % (uint64_t) n); };
    for (int M : {5, 7}) {
        std::vector<int8_t> mat(M * M, -4);
        for (int i = 0; i < M; ++i) mat[i * M + i] = 1;

        // (1) A gain on the outermost diagonal only (d = v), at both ends of the read and in the
        // middle: a run of the query copied from v bases downstream on a random reference, where
        // the other diagonals rarely pair up, and e_pair 8 so that I walks lose on the run's
        // mismatches (-s - e_pair < 0). Each base the run changes gains 5 on diagonal v (a match
        // against a -4 diagonal cell) and an unchanged one 0, so 3 or more changed bases close
        // above every gap open here (15 - o_min > o_min): the scan must decline those, and the
        // sabotage control, which drops diagonal v from the lanes, must certify some of them.
        long declined = 0, certified = 0, sab_diff = 0;
        for (int v = 1; v <= 16; ++v) {
            for (int L : {1, 2, v + 1, 2 * v + 1, 40, 200}) {
                for (int where : {0, 1, 2}) {
                    for (int o_min : {0, 1, 3, 6}) {
                        std::vector<uint8_t> t(L), q;
                        for (int i = 0; i < L; ++i) t[i] = (uint8_t) below(4);
                        q = t;
                        const int len = 6, p = where == 0 ? 0 : where == 1 ? L / 2 : L - len - v;
                        int changed = 0;
                        for (int k = 0; k < len; ++k) {
                            const int i = p + k;
                            if (i >= 0 && i < L && i + v < L) {
                                changed += t[i] != t[i + v];
                                q[i] = t[i + v];
                            }
                        }
                        const int s0 = scan(mat, M, o_min, 8, v, q, t);
                        if (changed >= 3) CHECK_MESSAGE(s0 == 0, "M=" << M << " v=" << v << " L=" << L << " where=" << where
                                                                       << " o=" << o_min << " changed=" << changed);
                        s0 ? ++certified : ++declined;
                        const int s2 = bwa_diag_excursions_test(mat.data(), M, o_min, 8, v, L, q.data(), t.data(), 2);
                        if (s2 >= 0 && s2 != s0) ++sab_diff;
                    }
                }
            }
        }
        CAPTURE(M);
        MESSAGE("M=" << M << " shifted runs: declined=" << declined << " certified=" << certified
                     << " sabotage_caught=" << sab_diff);
        CHECK(declined > 500);
        CHECK(certified > 450);
        // (at gap opens of 0 and 1 a chance pair on an inner diagonal already declines, so the
        // control changes the answer mostly at opens of 3 and 6)
        if (vec > 0) CHECK(sab_diff > 80);

        // (2) Lanes past either end of the read: the reference holds only G and T near the ends,
        // the query a C against each of its first and last v bases, and the matrix scores a
        // reference A against a query C as a match (a --meth-style cell). A lane that read past
        // an end would see the zero padding as an A and gain 5 per base, enough to close above 0
        // at a gap open of 2 or less; every real lane pairs C with G or T and gains nothing, and
        // the I walks lose (e_pair 8 > 4). So the scan must certify every case, and a lane mask
        // or inner-window test that is off by one at either end turns that into a decline.
        std::vector<int8_t> mat_ac = mat;
        mat_ac[0 * M + 1] = 1;   // reference A, query C
        long ends_certified = 0, ends_n = 0;
        for (int v = 1; v <= 16; ++v) {
            for (int L : {v + 1, 2 * v + 1, 40}) {
                for (int side : {0, 1, 2}) {   // head, tail, both
                    for (int o_min : {0, 1, 2}) {
                        std::vector<uint8_t> t(L), q;
                        for (int i = 0; i < L; ++i) t[i] = (uint8_t) (2 + below(2));   // G or T
                        q = t;
                        for (int i = 0; i < L; ++i) {
                            const bool head = side != 1 && i < v, tail = side != 0 && i >= L - v;
                            if (head || tail) { t[i] = 2; q[i] = 1; }   // reference G, query C
                        }
                        ++ends_n;
                        ends_certified += scan(mat_ac, M, o_min, 8, v, q, t) == 1;
                    }
                }
            }
        }
        CHECK(ends_certified == ends_n);

        // (3) Saturating cells. (a) Every off-diagonal cell 127 against a -128 diagonal, at gap
        // opens around the vector bound: the walks run far above 0, so every case declines.
        // (b) The reverse, a 127 diagonal against -128 elsewhere, with a few substitutions in the
        // query: a substituted base (s = -128) is scanned, a shifted pair gains up to 255 against
        // it but never closes above a gap open of 4095 or more, so every case certifies.
        std::vector<int8_t> sat(M * M, 127), sat2(M * M, -128);
        for (int i = 0; i < M; ++i) { sat[i * M + i] = -128; sat2[i * M + i] = 127; }
        long sat_no = 0, sat2_yes = 0, sat_n = 0;
        for (int o_min : {4095, 4096, 4097}) {
            for (int v : {1, 8, 9, 16}) {
                const int L = 3000;
                std::vector<uint8_t> t(L), q(L);
                for (int i = 0; i < L; ++i) { t[i] = (uint8_t) (i % 3); q[i] = t[i]; }
                std::vector<uint8_t> t2(L), q2;
                for (int i = 0; i < L; ++i) t2[i] = (uint8_t) below(4);
                q2 = t2;
                for (int k = 0; k < 20; ++k) {
                    const int at = below(L);
                    q2[at] = (uint8_t) ((q2[at] + 1 + below(3)) % 4);
                }
                for (int e : {0, 2, 255}) {
                    ++sat_n;
                    sat_no += scan(sat, M, o_min, e, v, q, t) == 0;
                    sat2_yes += scan(sat2, M, o_min, e, v, q2, t2) == 1;
                }
            }
        }
        CHECK(sat_no == sat_n);
        CHECK(sat2_yes == sat_n);
    }
    if (vec_form_expected()) CHECK(vec > 0);
}

TEST_CASE("bwa_diag_excursions: the test hook rejects arguments outside the scan's contract"
          * doctest::test_suite("unit/cigar")) {
    // The scalar scan keeps one lane per diagonal for v up to 16 and indexes an M x M matrix
    // with M = 5 or 7; the hook returns -1 on every path rather than scan past either, and for a
    // negative length, gap open or e_pair (no caller passes one) or a path outside 0..3.
    std::vector<int8_t> mat(49, -4);
    for (int i = 0; i < 7; ++i) mat[i * 7 + i] = 1;
    std::vector<uint8_t> t(40), q(40);
    for (int i = 0; i < 40; ++i) t[i] = q[i] = (uint8_t) (i % 4);
    for (int path : {0, 1, 2, 3}) {
        CAPTURE(path);
        CHECK(bwa_diag_excursions_test(mat.data(), 7, -1, 2, 4, 40, q.data(), t.data(), path) == -1);
        CHECK(bwa_diag_excursions_test(mat.data(), 7, 3, 2, 17, 40, q.data(), t.data(), path) == -1);
        CHECK(bwa_diag_excursions_test(mat.data(), 7, 3, 2, 0, 40, q.data(), t.data(), path) == -1);
        CHECK(bwa_diag_excursions_test(mat.data(), 6, 3, 2, 4, 40, q.data(), t.data(), path) == -1);
        CHECK(bwa_diag_excursions_test(mat.data(), 7, 3, 2, 4, -1, q.data(), t.data(), path) == -1);
        CHECK(bwa_diag_excursions_test(mat.data(), 7, 3, -1, 4, 40, q.data(), t.data(), path) == -1);
        CHECK(bwa_diag_excursions_test(mat.data(), 7, 3, INT32_MIN, 4, 40, q.data(), t.data(), path) == -1);
    }
    for (int path : {0, 1, 2, 3}) {   // costs above 2^20, where bwa_global_cert_band_m keeps the DP
        CAPTURE(path);
        CHECK(bwa_diag_excursions_test(mat.data(), 7, (1 << 20) + 1, 2, 4, 40, q.data(), t.data(), path) == -1);
        CHECK(bwa_diag_excursions_test(mat.data(), 7, 3, (1 << 20) + 1, 4, 40, q.data(), t.data(), path) == -1);
    }
    CHECK(bwa_diag_excursions_test(mat.data(), 7, 3, 2, 4, 40, q.data(), t.data(), -1) == -1);
    CHECK(bwa_diag_excursions_test(mat.data(), 7, 3, 2, 4, 40, q.data(), t.data(), 4) == -1);
    // in contract: the scalar and dispatched paths answer (an identical pair cannot gain)
    CHECK(bwa_diag_excursions_test(mat.data(), 7, 3, 2, 16, 40, q.data(), t.data(), 0) == 1);
    std::vector<int8_t> mat5(25, -4);
    for (int i = 0; i < 5; ++i) mat5[i * 5 + i] = 1;
    CHECK(bwa_diag_excursions_test(mat5.data(), 5, 3, 2, 1, 40, q.data(), t.data(), 1) == 1);
}
