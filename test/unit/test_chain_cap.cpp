// test/unit/test_chain_cap.cpp — the score-gated chain-extension cap.
//
// Covers the two functions that PRODUCE the gate's pruning signal (test_extend_csub.cpp
// covers only the downstream MAPQ seed):
//
//   mem_chain_cap_extend  — the --max-extend-chains count cap + the --extend-tie-frac
//                           competitiveness gate + the --extend-tie-floor "always keep
//                           top-N" floor. Trims a[] in place, returns the kept count, and
//                           reports the dropped chains' weights and spans (what
//                           --extend-csub feeds into MAPQ).
//   mem_chain_cap_extend_mate — the same for paired-end reads, keeping a dropped chain
//                           that is concordant with one of the mate's.
//   mem_capped_pair_subo  — the paired-end competitor-score floor: per-arm
//                           weight*score/span of the heaviest dropped chain not shown to
//                           align to another part of the read than the chosen region, summed,
//                           clamped strictly below o so a pruned pair is never forced to MAPQ 0.
//
// Invariants pinned here: the gate-OFF early return (tie_frac<=0, no count cap) leaves
// chains untouched with nothing reported (the byte-identity-off contract); the best chain
// always survives for tie_frac in [0,1] (gate = floor(tie_frac*w_best) <= w_best);
// tie_floor keeps exactly the top-N regardless of the fraction; the charged weight is the MAX (not
// min/last) of the chains dropped; and the PE floor clamps to o-1. Every expectation is derived
// from the contract; fixtures are built in memory, no data files.

#include <algorithm>
#include <cstring>
#include <functional>
#include <memory>
#include <random>
#include <tuple>
#include <vector>

#include "doctest/doctest.h"
#include "capped_list.h"
#include "bwamem.h"

namespace {

const int READ_LEN = 100;

// A chain with an explicit weight, a caller-chosen identity (stored in `pos`) and the query
// span [qb, qe), given by one seed. mem_chain_cap_extend uses a[i].w directly when > 0 and
// never reads `pos`, so `pos` is a clean marker that lets a test tell WHICH of two
// equal-weight chains survived a tie. The cap frees only seeds of a chain with
// m > SEEDS_PER_CHAIN; m==0 here, so a shared_ptr can own them.
struct TestChain {
    mem_chain_t c;
    std::shared_ptr<mem_seed_t> seed;
};
TestChain chain(uint32_t w, int64_t id = 0, int qb = 0, int qe = READ_LEN) {
    TestChain t;
    t.seed = std::make_shared<mem_seed_t>();
    t.seed->qbeg = qb;
    t.seed->len = qe - qb;
    memset(&t.c, 0, sizeof(t.c));
    t.c.w = w;
    t.c.pos = id;
    t.c.n = 1;
    t.c.seeds = t.seed.get();
    return t;
}
std::vector<mem_chain_t> raw(const std::vector<TestChain> &chains) {
    std::vector<mem_chain_t> v;
    for (const TestChain &t : chains) v.push_back(t.c);
    return v;
}

typedef std::vector<std::tuple<int, int, int>> Entries;   // (weight, qb, qe), sorted

struct CapResult {
    int n;
    int capped_w;                   // the heaviest dropped chain
    Entries dropped;                // what was recorded of the dropped chains
    std::vector<uint32_t> weights;  // surviving weights, in SURVIVOR ORDER (not sorted):
                                    // mem_chain_cap_extend must preserve input order, and
                                    // a stable top-N tie must keep the earlier input chain.
    std::vector<int64_t> ids;       // survivors' identities (`pos`), in the same order.
};

CapResult cap_result(const std::vector<mem_chain_t> &a, int n, mem_dropped_v &dropped) {
    CapResult r;
    r.n = n;
    r.capped_w = 0;
    for (size_t i = 0; i < dropped.n; i++) {
        const mem_dropped_t &d = dropped.a[i];
        if (d.w > 0) r.dropped.emplace_back(d.w, d.qb, d.qe);
        r.capped_w = std::max(r.capped_w, d.w);
    }
    std::sort(r.dropped.begin(), r.dropped.end());
    free(dropped.a);
    for (int i = 0; i < n; i++) { r.weights.push_back(a[i].w); r.ids.push_back(a[i].pos); }
    return r;
}

CapResult run_cap(const std::vector<TestChain> &chains, int max_n, float tie_frac, int tie_floor) {
    std::vector<mem_chain_t> a = raw(chains);
    mem_dropped_v dropped = {0, 0, NULL};
    const int n = mem_chain_cap_extend(a.data(), (int)a.size(), max_n, tie_frac, tie_floor, &dropped);
    return cap_result(a, n, dropped);
}

// The paired-end cap on a one-contig reference of l_pac bases, with the mate's chains.
CapResult run_cap_mate(const std::vector<TestChain> &chains, const std::vector<TestChain> &mate,
                       int max_n, float tie_frac, int tie_floor) {
    std::vector<mem_chain_t> a = raw(chains), m = raw(mate);
    bntseq_t bns;
    memset(&bns, 0, sizeof(bns));
    bns.l_pac = 1000000;
    mem_dropped_v dropped = {0, 0, NULL};
    const int n = mem_chain_cap_extend_mate(a.data(), (int)a.size(), max_n, m.data(), (int)m.size(),
                                            &bns, /*win=*/500, tie_frac, tie_floor, &dropped);
    return cap_result(a, n, dropped);
}

// One paired-end arm: a single chosen region [qb,qe) with score, plus the dropped chains
// mem_capped_pair_subo reads. An int is one dropped chain of that weight on the whole read.
struct PairArm {
    mem_alnreg_t regs[1];
    bwa_tests::CappedList capped;
    mem_alnreg_v v;
    PairArm(int qb, int qe, int score, int w)
        : PairArm(qb, qe, score, bwa_tests::capped_whole(w, READ_LEN)) {}
    PairArm(int qb, int qe, int score, bwa_tests::CappedList dropped) : capped(std::move(dropped)) {
        memset(regs, 0, sizeof(regs));
        regs[0].qb = qb;
        regs[0].qe = qe;
        regs[0].score = score;
        memset(&v, 0, sizeof(v));
        v.a = regs;
        v.n = 1;
        v.m = 1;
        v.capped = capped.get();
    }
    PairArm(const PairArm &) = delete;
    PairArm &operator=(const PairArm &) = delete;
};

const float MASK_LEVEL = 0.50f;   // opt->mask_level default

}  // namespace

TEST_CASE("cap: off-state (tie_frac=0, no count cap) keeps every chain, capped_w=0"
          * doctest::test_suite("unit/chain_cap")) {
    // This is the --extend-tie-frac 0 / default path: byte-identical to baseline, nothing dropped.
    auto r = run_cap({chain(100), chain(50), chain(10)}, /*max_n=*/0, /*tie_frac=*/0.0f, /*tie_floor=*/0);
    CHECK(r.n == 3);
    CHECK(r.capped_w == 0);
}

TEST_CASE("cap: the count cap keeps the top-N by weight and reports max dropped weight"
          * doctest::test_suite("unit/chain_cap")) {
    // max_n=2 keeps the two highest (100, 50); drops {30, 10}; capped_w = max dropped = 30.
    auto r = run_cap({chain(100), chain(30), chain(50), chain(10)}, /*max_n=*/2, 0.0f, 0);
    CHECK(r.n == 2);
    CHECK(r.weights == std::vector<uint32_t>{100, 50});  // survivor order = input order
    CHECK(r.capped_w == 30);
}

TEST_CASE("cap: a count-cap tie keeps the earlier input chain (stable top-N order)"
          * doctest::test_suite("unit/chain_cap")) {
    // Two equal-weight chains (50) below the best (100); max_n=2 keeps the best plus exactly
    // one of the tied pair. The stable (weight desc, index asc) selection must keep the
    // EARLIER input chain — id=2, not id=3. Sorting the survivors would hide a regression here.
    auto r = run_cap({chain(100, /*id=*/1), chain(50, /*id=*/2), chain(50, /*id=*/3)},
                     /*max_n=*/2, 0.0f, 0);
    CHECK(r.n == 2);
    CHECK(r.weights == std::vector<uint32_t>{100, 50});
    CHECK(r.ids == std::vector<int64_t>{1, 2});  // earlier tied chain survives, in input order
    CHECK(r.capped_w == 50);
}

TEST_CASE("cap: the competitiveness gate prunes non-competitive chains with no count cap"
          * doctest::test_suite("unit/chain_cap")) {
    // best=100, gate = floor(0.9*100) = 90. Keep w>=90 (100, 95); drop 80, 50.
    auto r = run_cap({chain(100), chain(95), chain(80), chain(50)}, /*max_n=*/0, 0.9f, /*tie_floor=*/0);
    CHECK(r.n == 2);
    CHECK(r.weights == std::vector<uint32_t>{100, 95});
    CHECK(r.capped_w == 80);  // MAX of {80, 50}
}

TEST_CASE("cap: a chain whose weight equals the gate threshold is kept (>=, not >)"
          * doctest::test_suite("unit/chain_cap")) {
    // best=100, gate = floor(0.5*100) = 50. Weight 50 must survive; 49 must drop.
    auto r = run_cap({chain(100), chain(50), chain(49)}, 0, 0.5f, 0);
    CHECK(r.weights == std::vector<uint32_t>{100, 50});
    CHECK(r.capped_w == 49);
}

TEST_CASE("cap: tie_floor keeps exactly the top-N; lower-ranked chains still face the gate"
          * doctest::test_suite("unit/chain_cap")) {
    // best=100, gate=90. tie_floor=2 forces ranks 0,1 (100, 80) to stay; rank 2 (50) fails the gate.
    auto kept2 = run_cap({chain(100), chain(80), chain(50)}, 0, 0.9f, /*tie_floor=*/2);
    CHECK(kept2.n == 2);
    CHECK(kept2.weights == std::vector<uint32_t>{100, 80});
    CHECK(kept2.capped_w == 50);
    // tie_floor=3 keeps all three regardless of the gate; nothing dropped.
    auto kept3 = run_cap({chain(100), chain(80), chain(50)}, 0, 0.9f, /*tie_floor=*/3);
    CHECK(kept3.n == 3);
    CHECK(kept3.capped_w == 0);
}

TEST_CASE("cap: the best chain always survives (n=1, and tie_frac=1 keeps only exact-weight ties)"
          * doctest::test_suite("unit/chain_cap")) {
    auto one = run_cap({chain(42)}, /*max_n=*/0, /*tie_frac=*/1.0f, /*tie_floor=*/0);
    CHECK(one.n == 1);
    CHECK(one.weights == std::vector<uint32_t>{42});
    CHECK(one.capped_w == 0);
    // tie_frac=1.0 -> gate = w_best; only chains tied at the best weight survive.
    auto ties = run_cap({chain(100), chain(99), chain(100)}, 0, 1.0f, 0);
    CHECK(ties.n == 2);
    CHECK(ties.weights == std::vector<uint32_t>{100, 100});
    CHECK(ties.capped_w == 99);
}

TEST_CASE("cap: capped_w is the MAX dropped weight, not the last or the min"
          * doctest::test_suite("unit/chain_cap")) {
    // max_n=1 keeps only the best (100); drops {70, 90, 20} in that order — max is 90, mid-list.
    auto r = run_cap({chain(100), chain(70), chain(90), chain(20)}, /*max_n=*/1, 0.0f, 0);
    CHECK(r.n == 1);
    CHECK(r.weights == std::vector<uint32_t>{100});
    CHECK(r.capped_w == 90);
}

TEST_CASE("cap: matches a brute-force ranking on sorted and unsorted chains with ties"
          * doctest::test_suite("unit/chain_cap")) {
    // mem_chain_flt hands over weight-sorted chains, where a chain's rank is its index; an
    // unsorted list must still be ranked by counting. Few distinct weights force many ties.
    std::mt19937 rng(42);
    for (int iter = 0; iter < 2000; iter++) {
        const int n = 1 + rng() % 60, max_n = rng() % 25, tie_floor = rng() % 4;
        const float tie_frac = (rng() % 3) * 0.475f;  // 0, 0.475 or 0.95
        std::vector<uint32_t> w(n);
        for (auto &x : w) x = 19 + rng() % 30;
        if (iter % 2) std::sort(w.begin(), w.end(), std::greater<uint32_t>());
        std::vector<TestChain> chains;
        for (int i = 0; i < n; i++) chains.push_back(chain(w[i], i));

        std::vector<int64_t> want;
        int want_capped = 0;
        const int gate = (int)(tie_frac * *std::max_element(w.begin(), w.end()));
        const bool gated = tie_frac > 0.0f || (max_n > 0 && n > max_n);
        for (int i = 0; i < n; i++) {
            int rank = 0;
            for (int j = 0; j < n; j++) rank += w[j] > w[i] || (w[j] == w[i] && j < i);
            if (!gated || ((max_n == 0 || rank < max_n) && (rank < tie_floor || (int)w[i] >= gate)))
                want.push_back(i);
            else want_capped = std::max(want_capped, (int)w[i]);
        }
        CAPTURE(iter);
        CAPTURE(n);
        CAPTURE(max_n);
        CAPTURE(tie_frac);
        CAPTURE(tie_floor);
        auto r = run_cap(chains, max_n, tie_frac, tie_floor);
        REQUIRE(r.ids == want);
        REQUIRE(r.capped_w == want_capped);
    }
}

TEST_CASE("pair_subo: no capped_w on either arm returns 0 (leaves subo unchanged)"
          * doctest::test_suite("unit/chain_cap")) {
    PairArm a0(0, 100, 80, /*dropped weight=*/0), a1(0, 100, 80, 0);
    mem_alnreg_v arms[2] = {a0.v, a1.v};
    int z[2] = {0, 0};
    CHECK(mem_capped_pair_subo(arms, z, /*o=*/160, MASK_LEVEL) == 0);
}

TEST_CASE("pair_subo: sums per-arm capped_w*score/span across both mates"
          * doctest::test_suite("unit/chain_cap")) {
    // arm0: 40*80/100 = 32 ; arm1: 20*60/100 = 12 ; total 44 (o large, no clamp).
    PairArm a0(0, 100, 80, 40), a1(0, 100, 60, 20);
    mem_alnreg_v arms[2] = {a0.v, a1.v};
    int z[2] = {0, 0};
    CHECK(mem_capped_pair_subo(arms, z, /*o=*/1000, MASK_LEVEL) == 44);
}

TEST_CASE("pair_subo: clamps the floor strictly below o so q_pe is never forced to 0"
          * doctest::test_suite("unit/chain_cap")) {
    // arm0 alone estimates 200*80/100 = 160; with o=100 it must clamp to 99.
    PairArm a0(0, 100, 80, 200), a1(0, 100, 80, 0);
    mem_alnreg_v arms[2] = {a0.v, a1.v};
    int z[2] = {0, 0};
    CHECK(mem_capped_pair_subo(arms, z, /*o=*/100, MASK_LEVEL) == 99);
}

TEST_CASE("pair_subo: an out-of-bounds chosen index skips that arm"
          * doctest::test_suite("unit/chain_cap")) {
    PairArm a0(0, 100, 80, 40), a1(0, 100, 80, 40);
    mem_alnreg_v arms[2] = {a0.v, a1.v};
    int z_hi[2] = {0, 5};  // z[1]=5 >= n(1) -> arm1 skipped, only arm0's 32 counts
    CHECK(mem_capped_pair_subo(arms, z_hi, 1000, MASK_LEVEL) == 32);
    int z_neg[2] = {-1, 0};  // z[0]<0 -> arm0 skipped, only arm1's 32 counts
    CHECK(mem_capped_pair_subo(arms, z_neg, 1000, MASK_LEVEL) == 32);
}

TEST_CASE("pair_subo: an arm with zero span or non-positive score contributes nothing"
          * doctest::test_suite("unit/chain_cap")) {
    PairArm a0(50, 50, 80, 40) /*span 0*/, a1(0, 100, 0, 40) /*score 0*/;
    mem_alnreg_v arms[2] = {a0.v, a1.v};
    int z[2] = {0, 0};
    CHECK(mem_capped_pair_subo(arms, z, 1000, MASK_LEVEL) == 0);
}

TEST_CASE("cap: every dropped chain is recorded with its query span"
          * doctest::test_suite("unit/chain_cap")) {
    // A split read: the best chain on [0, 60), and chains dropped on both parts, two of
    // them on one span.
    auto r = run_cap({chain(60, 1, 0, 60), chain(38, 2, 60, 100), chain(40, 3, 60, 100),
                      chain(30, 4, 0, 50), chain(25, 5, 0, 50)},
                     /*max_n=*/0, /*tie_frac=*/0.95f, /*tie_floor=*/1);
    CHECK(r.ids == std::vector<int64_t>{1});
    CHECK(r.dropped == Entries{std::make_tuple(25, 0, 50), std::make_tuple(30, 0, 50),
                               std::make_tuple(38, 60, 100), std::make_tuple(40, 60, 100)});
}

TEST_CASE("cap: a dropped chain is recorded with its reference span and hypothesis"
          * doctest::test_suite("unit/chain_cap")) {
    // Two seeds, 30 bases at read 10 / reference 5010 and 20 at read 50 / reference 5053.
    mem_seed_t seeds[2];
    memset(seeds, 0, sizeof(seeds));
    seeds[0].qbeg = 10, seeds[0].rbeg = 5010, seeds[0].len = 30;
    seeds[1].qbeg = 50, seeds[1].rbeg = 5053, seeds[1].len = 20;
    TestChain best = chain(100);
    mem_chain_t a[2] = {best.c, best.c};
    a[1].w = 50, a[1].n = 2, a[1].seeds = seeds, a[1].meth_hypothesis = -1;
    mem_dropped_v dropped = {0, 0, NULL};
    REQUIRE(mem_chain_cap_extend(a, 2, 0, 0.95f, 1, &dropped) == 1);
    REQUIRE(dropped.n == 1);
    CHECK(dropped.a[0].w == 50);
    CHECK(dropped.a[0].qb == 10);
    CHECK(dropped.a[0].qe == 70);
    CHECK(dropped.a[0].rb == 5010);
    CHECK(dropped.a[0].re == 5073);
    CHECK(dropped.a[0].meth_hypothesis == -1);
    free(dropped.a);
}

TEST_CASE("cap_mate: dropped chains are recorded with their query spans, kept ones are not"
          * doctest::test_suite("unit/chain_cap")) {
    // The mate has one reverse-strand chain; its forward coordinate is
    // 2 * 1000000 - 1 - 1997999 = 2000. Chain 2, forward at 1800, is concordant with it and
    // stays although it fails the gate; chains 3 (the other part of the read) and 4 (the
    // best chain's part) are 48 kb or more away and are dropped.
    const std::vector<TestChain> mate = {chain(100, 1997999)};
    const std::vector<TestChain> chains = {chain(60, 900000, 0, 60), chain(40, 1800, 60, 100),
                                           chain(38, 50000, 61, 100), chain(30, 70000, 0, 50)};
    auto r = run_cap_mate(chains, mate, /*max_n=*/20, /*tie_frac=*/0.95f, /*tie_floor=*/1);
    CHECK(r.ids == std::vector<int64_t>{900000, 1800});
    CHECK(r.dropped == Entries{std::make_tuple(30, 0, 50), std::make_tuple(38, 61, 100)});
    // With no mate chain it drops what the single-end cap drops.
    auto alone = run_cap_mate(chains, {}, 20, 0.95f, 1);
    auto single = run_cap(chains, 20, 0.95f, 1);
    CHECK(alone.ids == single.ids);
    CHECK(alone.dropped == single.dropped);
    CHECK(alone.dropped.size() == 3);
}

TEST_CASE("cap: a NULL output drops the same chains"
          * doctest::test_suite("unit/chain_cap")) {
    std::vector<TestChain> chains = {chain(100, 1), chain(50, 2), chain(99, 3)};
    std::vector<mem_chain_t> a = raw(chains);
    REQUIRE(mem_chain_cap_extend(a.data(), 3, 0, 0.95f, 1, NULL) == 2);
    CHECK(a[0].pos == 1);
    CHECK(a[1].pos == 3);
}

TEST_CASE("capped list: a copy is independent, end entry and all"
          * doctest::test_suite("unit/chain_cap")) {
    bwa_tests::CappedList list({{69, 0, 100}, {50, 100, 150}, {30, 0, 0}});
    mem_capped_t *copy = mem_capped_copy(list.get());
    CHECK(copy != list.get());
    CHECK(bwa_tests::capped_entries(copy)
          == Entries{std::make_tuple(30, 0, 0), std::make_tuple(50, 100, 150), std::make_tuple(69, 0, 100)});
    CHECK(mem_capped_weight(copy, 200, 300, MASK_LEVEL) == 30);
    free(copy);
    CHECK(mem_capped_copy(NULL) == nullptr);
}

TEST_CASE("pair_subo: a dropped chain shown to align elsewhere than the chosen region does not count"
          * doctest::test_suite("unit/chain_cap")) {
    // arm0's region is [0, 100): the heavier chain on [100, 150) is another part of the
    // read, so only the 40 on [0, 90) counts: 40*80/100 = 32. arm1 dropped one elsewhere.
    PairArm a0(0, 100, 80, bwa_tests::CappedList({{50, 100, 150}, {40, 0, 90}}));
    PairArm a1(0, 100, 80, bwa_tests::CappedList({{50, 100, 150}}));
    mem_alnreg_v arms[2] = {a0.v, a1.v};
    int z[2] = {0, 0};
    CHECK(mem_capped_pair_subo(arms, z, 1000, MASK_LEVEL) == 32);
}
