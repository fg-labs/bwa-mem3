// test/unit/test_ungapped_x2.cpp
//
// Differential check of the one-past-threshold HIT certificate (UngappedX2 in
// src/ungapped_ext.h): when ungapped_analyze_pb_x2 returns FP_STATUS_HIT for a pair with
// x_threshold + 1 mismatches on its diagonal, both extension kernels -- bwa-mem3's
// scalarBandedSWA and upstream bwa's ksw_extend2 -- must return exactly the HIT's score,
// qle (= tle), gscore, gtle and max_off == 0, at the caller's band and at other widths
// (the certificate is proved for every w >= 1). Pairs come from an exhaustive enumeration
// over a binary alphabet (which maximizes matches on the shifted diagonals) under several
// scorings, and from randomized random/periodic/homopolymer generators with mismatches
// biased to the ends and to adjacent positions, ambiguous target tails, and random
// scoring.
//
// The checks can fail: a naive certificate (T = x_threshold + 1 and an alive walk, no
// shifted-diagonal checks) run through the same comparison must be caught, and the shapes
// where the walk is wrong -- an insertion reaching the last column, a dying diagonal (which
// the naive certificate's own alive-walk check already declines), an ambiguous target base
// past the query end, and a scoring only the stale seed-row guard G3 rules out -- must be
// declined by the real one while the walk differs from ksw_extend2 on each.
//
// The cases are named unit/ungapped_x2 but tagged with the unit/ungapped_fastpath suite on
// purpose: ci.yml's AVX-512BW tier step runs that suite (-ts=unit/ungapped_fastpath), so it
// runs these too, with the analyzer compiled at that tier.
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"
#include "ext_ladder.h"
#include "ungapped_ext.h"

using bwa_tests::ExtPair;
using bwa_tests::ExtResult;
using bwa_tests::ExtScoring;

namespace {

struct X2Case { ExtScoring sc; int w; };

ExtScoring make_sc(int a, int b, int o_del, int e_del, int o_ins, int e_ins, int pen_clip, int zdrop) {
    ExtScoring s{a, b, o_del, e_del, o_ins, e_ins, pen_clip, zdrop, {0}};
    s.fill_mat();
    return s;
}

int diag_mis(const ExtPair &p) {
    int n = 0;
    for (size_t j = 0; j < p.query.size(); ++j) n += p.query[j] != p.target[j];
    return n;
}

struct Hit { int status, score, qle, gscore, gtle; };

Hit analyze_x2(const X2Case &c, const ExtPair &p) {
    const ExtScoring &s = c.sc;
    const int X = s.x_threshold(c.w);
    const UngappedX2 x2 = ungapped_x2_make(s.a, s.b, s.o_del, s.e_del, s.o_ins, s.e_ins, X, s.zdrop);
    Hit h; int tb, pb;
    h.status = ungapped_analyze_pb_x2(p.query.data(), p.target.data(), (int)p.query.size(),
                                      (int)p.target.size(), &x2, p.h0, s.a, s.b, s.o_min(),
                                      s.e_min(), X, c.w, s.zdrop, &h.score, &h.qle, &h.gscore,
                                      &h.gtle, &tb, &pb);
    return h;
}

// What a HIT would commit for p: the diagonal walk's fields, with no guard, no aliveness
// test and no shifted-diagonal check.
Hit walk_hit(const ExtScoring &s, const ExtPair &p) {
    const int N = (int)p.query.size();
    uint64_t mis[FP_MIS_NWORDS] = {0};
    for (int j = 0; j < N; ++j)
        if (p.query[j] != p.target[j]) mis[j >> 6] |= 1ULL << (j & 63);
    Hit h; int c2;
    ungapped_walk_mis(mis, N, p.h0, s.a, s.b, &h.score, &h.qle, &c2);
    h.gscore = c2; h.gtle = N; h.status = FP_STATUS_HIT;
    return h;
}

// The naive certificate the proof rules out: T = X + 1, guards G0-G3/E2, an alive walk,
// and nothing else. Returns false when it would not certify.
bool naive_x2(const X2Case &c, const ExtPair &p, Hit *h) {
    const ExtScoring &s = c.sc;
    const int N = (int)p.query.size();
    if (N <= 0 || N > FP_N_MAX || p.h0 <= 0) return false;
    const int X = s.x_threshold(c.w);
    const UngappedX2 x2 = ungapped_x2_make(s.a, s.b, s.o_del, s.e_del, s.o_ins, s.e_ins, X, s.zdrop);
    if (!x2.T) return false;
    for (int j = 0; j < N; ++j) if (p.query[j] > 3 || p.target[j] > 3) return false;
    if (diag_mis(p) != x2.T) return false;
    long cur = p.h0;
    for (int j = 0; j < N; ++j) {
        cur += p.query[j] != p.target[j] ? -s.b : s.a;
        if (cur <= 0) return false;
    }
    *h = walk_hit(s, p);
    return true;
}

bool kernel_equals(const ExtResult &r, const Hit &h) {
    return r.score == h.score && r.qle == h.qle && r.tle == h.qle && r.gscore == h.gscore &&
           r.gtle == h.gtle && r.max_off == 0;
}

// bwa_tests::run_mem3_scalar, but with one BandedPairWiseSW kept until the scoring changes.
// scalarBandedSWA reads only the object's scoring and allocates its own scratch, so the
// result is the same as from a fresh object. A fresh object per call allocates the multi-MB
// vector DP slab millions of times here, which under ASAN took these cases past the CI job
// timeout.
ExtResult run_mem3_scalar_kept(const ExtScoring &sc, const ExtPair &p, int w) {
    static ExtScoring kept;  // the object points at kept.mat
    static std::unique_ptr<BandedPairWiseSW> bsw;
    if (!bsw || kept.a != sc.a || kept.b != sc.b || kept.o_del != sc.o_del || kept.e_del != sc.e_del ||
        kept.o_ins != sc.o_ins || kept.e_ins != sc.e_ins || kept.pen_clip != sc.pen_clip ||
        kept.zdrop != sc.zdrop || std::memcmp(kept.mat, sc.mat, sizeof kept.mat) != 0) {
        bsw.reset();
        kept = sc;
        bsw.reset(new BandedPairWiseSW(kept.o_del, kept.e_del, kept.o_ins, kept.e_ins, kept.zdrop,
                                       kept.pen_clip, kept.mat, (int8_t)kept.a, (int8_t)kept.b, 1));
    }
    ExtResult r;
    r.score = bsw->scalarBandedSWA((int)p.query.size(), p.query.data(), (int)p.target.size(),
                                   p.target.data(), w, p.h0, &r.qle, &r.tle, &r.gtle, &r.gscore,
                                   &r.max_off);
    return r;
}

// Both kernels at the caller's band and two more widths.
bool kernels_agree(const X2Case &c, const ExtPair &p, const Hit &h, std::mt19937_64 &rng, long *kcalls) {
    static const int kWs[] = {1, 2, 3, 4, 5, 6, 8, 12, 20, 30, 50, 100, 200};
    const int ws[3] = {c.w, kWs[rng() % (sizeof kWs / sizeof kWs[0])], 1 + (int)(rng() % (p.query.size() + 3))};
    for (int k = 0; k < 3; ++k) {
        const ExtResult r1 = bwa_tests::run_upstream_ksw(c.sc, p, ws[k]);
        const ExtResult r2 = run_mem3_scalar_kept(c.sc, p, ws[k]);
        *kcalls += 2;
        if (!kernel_equals(r1, h) || !kernel_equals(r2, h)) return false;
    }
    return true;
}

X2Case random_case(std::mt19937_64 &rng) {
    const int r = (int)(rng() % 10);
    if (r < 4) return {make_sc(1, 4, 6, 1, 6, 1, 5, 100), 100};
    if (r < 6) {
        static const int clips[] = {0, 1, 5, 5, 5, 10, 20};
        static const int zd[] = {0, 8, 10, 100, 100, 100};
        static const int ws[] = {2, 3, 4, 5, 8, 20, 100, 100, 100};
        return {make_sc(1, 4, 6, 1, 6, 1, clips[rng() % 7], zd[rng() % 6]), ws[rng() % 9]};
    }
    for (;;) {
        const int a = 1 + (int)(rng() % 3), b = (int)(rng() % 10);
        const int o_del = (int)(rng() % 14), o_ins = (rng() & 1) ? o_del : (int)(rng() % 14);
        const int e_del = 1 + (int)(rng() % 4), e_ins = (rng() & 1) ? e_del : 1 + (int)(rng() % 4);
        static const int clips[] = {0, 1, 5, 5, 10};
        static const int zd[] = {0, 3, 8, 20, 100, 100, 100};
        static const int ws[] = {2, 2, 3, 4, 5, 8, 20, 100, 100};
        X2Case c{make_sc(a, b, o_del, e_del, o_ins, e_ins, clips[rng() % 5], zd[rng() % 7]), ws[rng() % 9]};
        const int X = c.sc.x_threshold(c.w);
        if (X < 0 || X > 5) continue;
        return c;
    }
}

uint8_t other(std::mt19937_64 &rng, uint8_t b, int K) {
    if (K < 2) K = 2;
    return (uint8_t)((b + 1 + (int)(rng() % (K - 1))) % K);
}

// A pair with exactly T diagonal mismatches (when N >= T): random alphabet-K, periodic, or
// homopolymer/dinucleotide sequence, paired edits that keep the diagonal but break shifted
// runs, mismatches biased to the start, the end and adjacent positions, and sometimes an
// ambiguous target base just past the query end.
ExtPair gen_pair(std::mt19937_64 &rng, int T, int h0) {
    static const int Ns[] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 17, 20, 25, 31, 33, 40, 50, 63, 64, 65, 76, 100, 127, 129, 150};
    const int gen = (int)(rng() % 4);
    int N = (rng() % 4 == 0) ? Ns[rng() % (sizeof Ns / sizeof Ns[0])] : 2 + (int)(rng() % 34);
    if (N < T) N = T;
    int tail = (rng() % 5 == 0) ? 0 : (int)(rng() % 14);
    if (rng() % 16 == 0) tail = 20 + (int)(rng() % 120);
    const int L = N + tail;
    const int K = gen == 0 ? 2 + (int)(rng() % 3) : 4;
    ExtPair p; p.h0 = h0; p.query.resize(N); p.target.resize(L);
    if (gen == 0) {
        for (int i = 0; i < N; ++i) p.query[i] = (uint8_t)(rng() % K);
        for (int i = 0; i < L; ++i) p.target[i] = i < N ? p.query[i] : (uint8_t)(rng() % K);
    } else {
        int per = 1 + (int)(rng() % 6);
        if (gen == 2) per = 1 + (int)(rng() % 2);
        uint8_t unit[8]; for (int i = 0; i < per; ++i) unit[i] = (uint8_t)(rng() % 4);
        const int phase = (int)(rng() % per);
        for (int i = 0; i < L; ++i) {
            const uint8_t v = unit[(i + phase) % per];
            if (i < N) p.query[i] = v;
            p.target[i] = (i >= N && rng() % 3 == 0 && gen != 2) ? (uint8_t)(rng() % 4) : v;
        }
        const int np = gen == 3 ? (int)(rng() % 4) : (int)(rng() % 2);
        for (int k = 0; k < np; ++k) {
            const int z = (int)(rng() % N); const uint8_t nb = other(rng, p.query[z], 4);
            p.query[z] = nb; p.target[z] = nb;
        }
        if (tail > 0 && (rng() & 1)) { const int z = N + (int)(rng() % tail); p.target[z] = other(rng, p.target[z], 4); }
    }
    if (tail > 0 && rng() % 12 == 0) p.target[N + (int)(rng() % std::min(tail, 6))] = 4;
    std::vector<int> pos;
    for (int guard = 0; (int)pos.size() < T && guard < 1000; ++guard) {
        int q;
        if (!pos.empty() && rng() % 4 == 0) q = pos.back() + 1 + (int)(rng() % 3);
        else switch (rng() % 5) {
            case 0: q = (int)(rng() % std::min(N, 4)); break;
            case 1: q = N - 1 - (int)(rng() % std::min(N, 5)); break;
            default: q = (int)(rng() % N);
        }
        if (q < 0 || q >= N || std::find(pos.begin(), pos.end(), q) != pos.end()) continue;
        pos.push_back(q);
    }
    for (int q : pos) p.target[q] = other(rng, p.query[q], K);
    return p;
}

int pick_h0(std::mt19937_64 &rng, int bT) {
    switch (rng() % 6) {
    case 0: return 1 + (int)(rng() % 12);
    case 1: return std::max(1, bT - 2 + (int)(rng() % 6));
    case 2: return 19 + (int)(rng() % 12);
    case 3: return 1 + (int)(rng() % 40);
    default: return 20 + (int)(rng() % 130);
    }
}

ExtPair pair_of(const char *q, const char *t, int h0) {
    auto enc = [](char ch) -> uint8_t {
        switch (ch) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return 4; }
    };
    ExtPair p; p.h0 = h0;
    for (const char *s = q; *s; ++s) p.query.push_back(enc(*s));
    for (const char *s = t; *s; ++s) p.target.push_back(enc(*s));
    return p;
}

}  // namespace

TEST_CASE("unit/ungapped_x2: a certified HIT equals both kernels, exhaustively over short binary-alphabet pairs"
          * doctest::test_suite("unit/ungapped_fastpath")) {
    const X2Case cases[] = {
        {make_sc(1, 4, 6, 1, 6, 1, 5, 100), 100},   // defaults
        {make_sc(1, 4, 6, 1, 6, 1, 5, 100), 2},     // -w 2
        {make_sc(1, 4, 6, 1, 6, 1, 0, 8), 5},       // -L 0 -d 8 -w 5
        {make_sc(1, 2, 3, 1, 4, 1, 5, 100), 100},   // c = 3, gmin = 4
        {make_sc(2, 3, 5, 2, 4, 3, 5, 100), 100},   // asymmetric gaps
        {make_sc(1, 1, 4, 1, 4, 1, 5, 100), 100},   // X = 2, so T = 3
    };
    static const int h0s[] = {1, 2, 4, 5, 8, 9, 10, 11, 12, 30};
    static const int tails[] = {0, 1, 2, 4};
    std::mt19937_64 rng(0xE22A11ull);
    long n_cert = 0, kcalls = 0;
    for (size_t ic = 0; ic < sizeof cases / sizeof cases[0]; ++ic) {
        const X2Case &c = cases[ic];
        const int nmax = ic == 0 ? 7 : 6;
        for (int N = 1; N <= nmax; ++N) for (int ti = 0; ti < 4; ++ti) {
            const int L = N + tails[ti];
            ExtPair p; p.query.resize(N); p.target.resize(L);
            for (uint32_t qm = 0; qm < (1u << N); ++qm) {
                for (int i = 0; i < N; ++i) p.query[i] = (qm >> i) & 1;
                for (uint32_t tm = 0; tm < (1u << L); ++tm) {
                    for (int i = 0; i < L; ++i) p.target[i] = (tm >> i) & 1;
                    if (diag_mis(p) != c.sc.x_threshold(c.w) + 1) continue;
                    for (int h0 : h0s) {
                        p.h0 = h0;
                        const Hit h = analyze_x2(c, p);
                        if (h.status != FP_STATUS_HIT) continue;
                        ++n_cert;
                        CAPTURE(ic); CAPTURE(N); CAPTURE(L); CAPTURE(qm); CAPTURE(tm); CAPTURE(h0);
                        REQUIRE(kernels_agree(c, p, h, rng, &kcalls));
                    }
                }
            }
        }
    }
    MESSAGE("exhaustive: certified " << n_cert << ", kernel calls " << kcalls);
    REQUIRE(n_cert > 20000);
}

TEST_CASE("unit/ungapped_x2: a certified HIT equals both kernels on randomized pairs and scorings"
          * doctest::test_suite("unit/ungapped_fastpath")) {
    std::mt19937_64 rng(0xE22B22ull);
    long n_cert = 0, n_decl = 0, kcalls = 0;
    for (long it = 0; it < 300000; ++it) {
        const X2Case c = random_case(rng);
        const int X = c.sc.x_threshold(c.w);
        const ExtPair p = gen_pair(rng, X + 1, pick_h0(rng, c.sc.b * (X + 1)));
        if (diag_mis(p) != X + 1) continue;
        const Hit h = analyze_x2(c, p);
        if (h.status != FP_STATUS_HIT) { ++n_decl; continue; }
        ++n_cert;
        CAPTURE(it); CAPTURE(c.sc.a); CAPTURE(c.sc.b); CAPTURE(c.sc.o_del); CAPTURE(c.sc.e_del);
        CAPTURE(c.sc.o_ins); CAPTURE(c.sc.e_ins); CAPTURE(c.sc.pen_clip); CAPTURE(c.sc.zdrop);
        CAPTURE(c.w); CAPTURE(p.h0); CAPTURE(p.query.size()); CAPTURE(p.target.size());
        REQUIRE(kernels_agree(c, p, h, rng, &kcalls));
    }
    MESSAGE("randomized: certified " << n_cert << ", declined " << n_decl << ", kernel calls " << kcalls);
    REQUIRE(n_cert > 50000);
}

TEST_CASE("unit/ungapped_x2: the shapes that break a naive certificate are declined"
          * doctest::test_suite("unit/ungapped_fastpath")) {
    const X2Case def{make_sc(1, 4, 6, 1, 6, 1, 5, 100), 100};
    // a = 1, b = 9, o = 10, e = 1 at -w 2: X = 1, T = 2, T*c = 20. G0, G2 (20 < 2*11) and E2
    // hold; G3 does not (o_ins + 3*e_ins + 2*a = 15 <= 20), and only G3 declines this pair.
    const X2Case g3{make_sc(1, 9, 10, 1, 10, 1, 5, 100), 2};
    struct Shape { const char *what; X2Case c; ExtPair p; bool naive_certifies; };
    const Shape shapes[] = {
        {"an insertion reaching the last column beats the diagonal", def, pair_of("CA", "AC", 30), true},
        {"a dying diagonal (E3; the naive alive-walk check declines it too)", def, pair_of("AA", "CC", 1), false},
        {"an ambiguous target base past the query end", def, pair_of("CCC", "CTGCNCGCCCCA", 31), true},
        {"a path through the kernel's stale seed-row read (G3)", g3, pair_of("AAAAAA", "CAAACA", 20), false},
    };
    for (const Shape &sh : shapes) {
        const X2Case &c = sh.c;
        const ExtPair &p = sh.p;
        INFO("shape: " << std::string(sh.what));
        REQUIRE(diag_mis(p) == c.sc.x_threshold(c.w) + 1);
        // the real certificate declines it
        REQUIRE(analyze_x2(c, p).status != FP_STATUS_HIT);
        // the naive certificate takes the shapes it is meant to break
        Hit h;
        REQUIRE(naive_x2(c, p, &h) == sh.naive_certifies);
        // and the walk is wrong there: a HIT would have changed a kernel field
        const Hit wh = walk_hit(c.sc, p);
        REQUIRE_FALSE(kernel_equals(bwa_tests::run_upstream_ksw(c.sc, p, c.w), wh));
        REQUIRE_FALSE(kernel_equals(bwa_tests::run_mem3_scalar(c.sc, p, c.w), wh));
    }
}

TEST_CASE("unit/ungapped_x2: sabotage control -- the comparison catches a naive certificate"
          * doctest::test_suite("unit/ungapped_fastpath")) {
    std::mt19937_64 rng(0xE22C33ull);
    long n_naive = 0, n_naive_wrong = 0, kcalls = 0;
    for (long it = 0; it < 100000; ++it) {
        const X2Case c = random_case(rng);
        const int X = c.sc.x_threshold(c.w);
        const ExtPair p = gen_pair(rng, X + 1, pick_h0(rng, c.sc.b * (X + 1)));
        Hit h;
        if (!naive_x2(c, p, &h)) continue;
        ++n_naive;
        if (!kernels_agree(c, p, h, rng, &kcalls)) ++n_naive_wrong;
    }
    MESSAGE("naive certificate: " << n_naive << " certified, " << n_naive_wrong << " wrong");
    REQUIRE(n_naive_wrong > 100);
}
