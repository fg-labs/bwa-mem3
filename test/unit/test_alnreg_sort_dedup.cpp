// test/unit/test_alnreg_sort_dedup.cpp — mem_sort_dedup_patch's two sort modes.
//
// mem_sort_dedup_patch opens with a sort by reference END position whose result
// feeds an ORDER-SENSITIVE dedup loop, so the choice of comparator decides which
// of several equal-`re` regions survives:
//
//   opt->alnreg_sort_fast == 0 (default, set by mem_opt_init)
//       bwa-mem2's comparator -- a PARTIAL order on `re` alone -- plus klib's
//       unstable ks_introsort. Equal-`re` records keep whatever permutation
//       introsort leaves them in, which is exactly what bwa-mem2's output is
//       defined by. Consequence: the survivor depends on the input permutation.
//
//   opt->alnreg_sort_fast == 1 (set by --fast)
//       a STRICT TOTAL order (re, rb, score desc, qb) plus pdqsort. Equal-`re`
//       records are fully ordered, so the survivor is permutation-independent --
//       and necessarily differs from bwa-mem2's on some ties.
//
// The two properties are mutually exclusive, which is why the lever exists. The
// cases below pin both halves: divergence on a tie, agreement when there is no
// tie to resolve, and the permutation (in)dependence that distinguishes them.
//
// Every expectation here is derived from the comparators themselves, not
// recorded from a run:
//   * ks_introsort's n == 2 fast path is a single compare-swap, and the re-only
//     comparator reports `false` for equal `re`, so a 2-element equal-`re` input
//     is returned in its original order.
//   * The strict total order breaks an equal-`re` tie on `rb` ascending.
//   * In the dedup loop's redundancy branch, `p->score < q->score` is false when
//     the scores are equal, so the EARLIER record (q) is dropped -- i.e. the
//     region the first sort placed LAST survives.
//
// Fixtures are built in-memory; no test data files are read.

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <set>
#include <vector>

#include <csignal>
#include <cstdio>
#include <string>
#include <sys/wait.h>

#include "doctest/doctest.h"
#include "bwamem.h"
#include "alnreg_rescue_fixture.h"
#include "run_in_child.h"   // forked death test
#include "temp_dir.h"
#include "wang_hash64.h"  // the oracle's own copy of hash_64, so a change to the library's is caught

namespace {

// Region end shared by every tie fixture; the exact value is irrelevant, only
// that the tied regions agree on it.
const int64_t TIE_RE = 1150;

// A tie member: [TIE_RE - len, TIE_RE) on the reference, [150 - len, 150) on the
// query. Every pair of these is mutually redundant under mask_level_redun = 0.95
// (the reference overlap is the shorter region's full length and the query
// overlap equals the shorter query span), so the dedup loop always takes its
// redundancy branch and mem_patch_reg -- which would dereference the NULL bns we
// pass -- is never reached.
mem_alnreg_t tie_reg(int len, int score) {
    return reg(TIE_RE - len, TIE_RE, 150 - len, 150, score);
}

// Run mem_sort_dedup_patch over a copy of `in` with the given sort mode and
// return the surviving regions.
std::vector<mem_alnreg_t> dedup(const std::vector<mem_alnreg_t> &in, int sort_fast) {
    mem_opt_t *opt = mem_opt_init();
    opt->alnreg_sort_fast = sort_fast;
    std::vector<mem_alnreg_t> a(in);
    int n = mem_sort_dedup_patch(opt, NULL, NULL, NULL,
                                 static_cast<int>(a.size()), a.data(), NULL);
    free(opt);
    REQUIRE(n >= 0);
    REQUIRE(n <= static_cast<int>(a.size()));
    a.resize(static_cast<size_t>(n));
    return a;
}

// The `rb` of every survivor, in output order.
std::vector<int64_t> rbs(const std::vector<mem_alnreg_t> &a) {
    std::vector<int64_t> v;
    for (size_t i = 0; i < a.size(); ++i) v.push_back(a[i].rb);
    return v;
}

// The closing sort's key: score descending, then rb ascending, then qb ascending
// (alnreg_slt in src/bwamem.cpp). mem_mark_primary_se / mem_pair rely on it, so
// it must hold in BOTH modes.
bool ordered_by_score(const std::vector<mem_alnreg_t> &a) {
    for (size_t i = 1; i < a.size(); ++i) {
        const mem_alnreg_t &p = a[i - 1], &q = a[i];
        bool ok = p.score > q.score ||
                  (p.score == q.score &&
                   (p.rb < q.rb || (p.rb == q.rb && p.qb <= q.qb)));
        if (!ok) return false;
    }
    return true;
}

}  // namespace

// ---------------------------------------------------------------------------
// Default contract
// ---------------------------------------------------------------------------

TEST_CASE("mem_opt_init defaults to the bwa-mem2-compatible dedup sort"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    mem_opt_t *opt = mem_opt_init();
    CHECK(opt->alnreg_sort_fast == 0);
    free(opt);
}

TEST_CASE("n <= 1 short-circuits identically in both modes"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    for (int fast = 0; fast <= 1; ++fast) {
        CAPTURE(fast);
        CHECK(dedup(std::vector<mem_alnreg_t>(), fast).empty());

        std::vector<mem_alnreg_t> one(1, tie_reg(150, 150));
        std::vector<mem_alnreg_t> out = dedup(one, fast);
        REQUIRE(out.size() == 1u);
        CHECK(out[0].rb == one[0].rb);
    }
}

// ---------------------------------------------------------------------------
// Equal-`re` tie: the modes pick different survivors
// ---------------------------------------------------------------------------

TEST_CASE("equal-`re` tie: default keeps bwa-mem2's input-order outcome, --fast does not"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Two mutually redundant regions ending at TIE_RE with equal scores. `wide`
    // starts earlier (smaller rb), `narrow` later (larger rb).
    mem_alnreg_t wide   = tie_reg(150, 150);  // rb = 1000
    mem_alnreg_t narrow = tie_reg(148, 150);  // rb = 1002
    REQUIRE(wide.rb < narrow.rb);
    REQUIRE(wide.re == narrow.re);
    REQUIRE(wide.score == narrow.score);

    SUBCASE("input already in strict-total-order (narrow last): modes agree") {
        std::vector<mem_alnreg_t> in;
        in.push_back(wide); in.push_back(narrow);
        // Default: equal `re` => no swap => narrow stays last => narrow survives.
        // Fast: rb ascending puts narrow last => narrow survives. Same answer.
        CHECK(rbs(dedup(in, 0)) == std::vector<int64_t>(1, narrow.rb));
        CHECK(rbs(dedup(in, 1)) == std::vector<int64_t>(1, narrow.rb));
    }

    SUBCASE("input reversed (narrow first): the modes diverge") {
        std::vector<mem_alnreg_t> in;
        in.push_back(narrow); in.push_back(wide);
        // Default preserves the given order, so `wide` is last and survives --
        // this is the bwa-mem2 outcome the PR restores.
        CHECK(rbs(dedup(in, 0)) == std::vector<int64_t>(1, wide.rb));
        // Fast re-sorts on the total order, so `narrow` is last and survives.
        CHECK(rbs(dedup(in, 1)) == std::vector<int64_t>(1, narrow.rb));
    }
}

// ---------------------------------------------------------------------------
// Permutation (in)dependence over a larger tie cluster
// ---------------------------------------------------------------------------

TEST_CASE("tie cluster: --fast is permutation-independent, the default is not"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Six equal-`re`, equal-score, mutually redundant regions. All but one are
    // dropped, so each permutation yields exactly one survivor.
    std::vector<mem_alnreg_t> base;
    for (int len = 145; len <= 150; ++len) base.push_back(tie_reg(len, 150));
    const int64_t max_rb = TIE_RE - 145;  // the largest rb in the cluster

    std::vector<mem_alnreg_t> perm(base);
    std::sort(perm.begin(), perm.end(),
              [](const mem_alnreg_t &x, const mem_alnreg_t &y) { return x.rb < y.rb; });

    std::set<int64_t> default_survivors, fast_survivors;
    do {
        std::vector<mem_alnreg_t> slow_out = dedup(perm, 0);
        std::vector<mem_alnreg_t> fast_out = dedup(perm, 1);
        REQUIRE(slow_out.size() == 1u);
        REQUIRE(fast_out.size() == 1u);
        default_survivors.insert(slow_out[0].rb);
        fast_survivors.insert(fast_out[0].rb);
    } while (std::next_permutation(
                 perm.begin(), perm.end(),
                 [](const mem_alnreg_t &x, const mem_alnreg_t &y) { return x.rb < y.rb; }));

    // The strict total order puts the largest `rb` last among equal `re`, and the
    // redundancy branch keeps the last region, for every one of the 720 inputs.
    CHECK(fast_survivors == std::set<int64_t>{max_rb});
    // The re-only comparator leaves ties to the sort's permutation, so the
    // survivor moves with the input -- the property bwa-mem2's output depends on.
    CHECK(default_survivors.size() > 1u);
}

// ---------------------------------------------------------------------------
// No ties to resolve: the modes must agree
// ---------------------------------------------------------------------------

TEST_CASE("well-separated regions survive intact and identically in both modes"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Spaced far beyond max_chain_gap (10000), so the dedup loop's window check
    // skips every pair and nothing is merged or dropped. What remains is the
    // closing by-score sort, which downstream primary selection depends on.
    std::vector<mem_alnreg_t> in;
    in.push_back(reg(5000000, 5000150, 0, 150, 120));
    in.push_back(reg(1000000, 1000150, 0, 150, 150));
    in.push_back(reg(3000000, 3000150, 0, 150, 90));
    in.push_back(reg(7000000, 7000150, 0, 150, 150));

    std::vector<mem_alnreg_t> slow_out = dedup(in, 0);
    std::vector<mem_alnreg_t> fast_out = dedup(in, 1);

    REQUIRE(slow_out.size() == in.size());
    REQUIRE(fast_out.size() == in.size());
    CHECK(ordered_by_score(slow_out));
    CHECK(ordered_by_score(fast_out));
    // Score desc, then rb asc: 150@1000000, 150@7000000, 120@5000000, 90@3000000.
    std::vector<int64_t> want;
    want.push_back(1000000); want.push_back(7000000);
    want.push_back(5000000); want.push_back(3000000);
    CHECK(rbs(slow_out) == want);
    CHECK(rbs(fast_out) == want);
}

TEST_CASE("distinct-score redundant regions: the best scoring one wins in both modes"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Same tie cluster geometry, but the scores are distinct, so the redundancy
    // branch decides on score rather than on position -- no tie for the two
    // comparators to disagree about.
    std::vector<mem_alnreg_t> in;
    in.push_back(tie_reg(150, 130));
    in.push_back(tie_reg(148, 170));  // the unique best score
    in.push_back(tie_reg(146, 110));
    const int64_t best_rb = TIE_RE - 148;

    CHECK(rbs(dedup(in, 0)) == std::vector<int64_t>(1, best_rb));
    CHECK(rbs(dedup(in, 1)) == std::vector<int64_t>(1, best_rb));
}

// ---------------------------------------------------------------------------
// The tie-free fast path must be invisible
// ---------------------------------------------------------------------------
//
// In the default mode each of mem_sort_dedup_patch's two sorts runs pdqsort
// whenever the sorted array has no tied adjacent pair -- the ordering is then
// unique, so every correct comparison sort agrees -- and otherwise restores the
// input and runs ks_introsort over it. Both regimes have to be indistinguishable
// from running ks_introsort unconditionally. That is the whole correctness
// claim, so it is asserted directly on the sorts rather than inferred from the
// dedup output.

// src/bwamem.cpp: each fast path and the exact introsort it must reproduce.
extern void bwamem3_dedup_sort_by_re(int n, mem_alnreg_t *a);
extern void bwamem3_dedup_sort_by_re_exact(int n, mem_alnreg_t *a);
extern void bwamem3_dedup_sort_by_score(int n, mem_alnreg_t *a);
extern void bwamem3_dedup_sort_by_score_exact(int n, mem_alnreg_t *a);

// The permutation-gather sorts mem_sort_dedup_patch uses on the default path:
// they sort a (key,index) permutation and gather the 112-byte records once,
// dropping the per-call save-copy the tie-detection scheme otherwise pays. They
// MUST reproduce the exact same array (permutation included) as the unconditional
// ks_introsort oracle -- the whole correctness claim -- so they run through the
// identical `agrees()` harness. Thin in-place wrappers (perm into a thread-local
// buffer, then copy back) so the existing sort_fn harness can drive them; the
// hot path calls the src->dst core directly and never copies back.
extern void bwamem3_dedup_perm_sort_by_re(int n, mem_alnreg_t *a);
extern void bwamem3_dedup_perm_sort_by_score(int n, mem_alnreg_t *a);

// The incremental by-score sort the dedup-only (rescue) call sites use: an
// insertion sort started from the survivors' input order, under a move budget,
// with the same tie scan and introsort fallback as the permutation sort. Its
// correctness claim is that the starting order affects time only, so it is
// checked against the same oracle on rescue-shaped inputs AND on inputs that
// violate the rescue invariant. The counters prove which path a fixture took.
extern void bwamem3_dedup_incr_sort_by_score(int n, mem_alnreg_t *a, const uint32_t *idx, int n_in);
// The incremental `re` sort: starts from the records' own dedup_re_rank values
// (the previous dedup call's `re` order, stamped on its survivors), inserts the
// unranked ones, same budget / pdqsort / tie-scan / introsort-fallback scheme.
extern void bwamem3_dedup_incr_sort_by_re(int n, mem_alnreg_t *a);
extern void bwamem3_dedup_incr_re_stats(unsigned long *calls, unsigned long *budget_exhausted,
                                        unsigned long *tie_fallback, unsigned long *rank_rejected,
                                        unsigned long *moves, int reset);
extern void bwamem3_dedup_incremental_set(int on);
extern void bwamem3_dedup_incr_stats(unsigned long *calls, unsigned long *budget_exhausted,
                                     unsigned long *tie_fallback, unsigned long *moves, int reset);
// The primary-marking sorts (mem_mark_primary_se): (key, hash, index) pair
// sorts on the (score, is_alt, hash) comparators, the hash derived from the read
// id and each region's entry index rather than stored in the region, against
// the klib introsort over (region, hash) records they must reproduce, and the
// whole of mem_mark_primary_se against the stored-hash form it replaced.
extern void bwamem3_primary_sort_hlt(int n, mem_alnreg_t *a, int64_t id, uint64_t *hash_out);
extern void bwamem3_primary_sort_hlt_capped(int n, mem_alnreg_t *a, int64_t id, uint64_t *hash_out,
                                            int hash_cap);
extern void bwamem3_primary_sort_hlt2(int n, mem_alnreg_t *a, uint64_t *hash);
extern void bwamem3_primary_sort_ref(int n, mem_alnreg_t *a, uint64_t *hash, int alt);
extern int bwamem3_mark_primary_se_ref(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id);
// The orders the fast sorts use (the branch-free by-score spelling, the packed
// primary-marking keys) against the comparators they stand in for.
extern int bwamem3_sort_orders_agree(const mem_alnreg_t *a, const mem_alnreg_t *b, uint64_t ha, uint64_t hb);

namespace {

// `n` regions on one reference. re_pool > 0 draws the reference end from that
// many slots, so equal-`re` ties (the fallback) are common; re_pool == 0 gives
// every region a distinct end, so the `re` sort is tie-free (the fast path).
// Scores are drawn from a small range so the closing sort sees ties too.
std::vector<mem_alnreg_t> random_regs(Rng &rng, int n, int re_pool) {
    std::vector<int64_t> ends;
    for (int i = 0; i < n; ++i)
        ends.push_back(1000 + 37 * (re_pool > 0 ? rng.in(0, re_pool - 1) : i));
    for (int i = n - 1; i > 0; --i) std::swap(ends[i], ends[rng.in(0, i)]);  // shuffle

    std::vector<mem_alnreg_t> v;
    for (int i = 0; i < n; ++i) {
        const int len = rng.in(20, 150);
        const int qb = rng.in(0, 150 - len);
        v.push_back(reg(ends[i] - len, ends[i], qb, qb + len, rng.in(1, 12)));
    }
    return v;
}

// Sort one fixture both ways and report whether they agree; `tied` reports
// whether the sorted array actually contained a tie, so a test can prove it
// exercised the fallback instead of passing vacuously.
typedef void (*sort_fn)(int, mem_alnreg_t *);
bool agrees(const std::vector<mem_alnreg_t> &in, sort_fn fast, sort_fn exact,
            bool (*tied)(const mem_alnreg_t &, const mem_alnreg_t &), bool *saw_tie) {
    std::vector<mem_alnreg_t> f(in), e(in);
    fast(static_cast<int>(f.size()), f.data());
    exact(static_cast<int>(e.size()), e.data());
    for (size_t i = 1; i < e.size(); ++i)
        if (tied(e[i - 1], e[i])) { *saw_tie = true; break; }
    return same_records(f, e);
}

// The two `tied` predicates `agrees` takes: each says when its comparator ranks
// the pair equally, i.e. when the fast path's tie scan would fire.

// alnreg_slt2_m2 orders on `re` alone, so equal ends are a tie.
bool tied_by_re(const mem_alnreg_t &x, const mem_alnreg_t &y) { return x.re == y.re; }
// alnreg_slt breaks score ties on (rb, qb), so all three must match.
bool tied_by_score(const mem_alnreg_t &x, const mem_alnreg_t &y) {
    return x.score == y.score && x.rb == y.rb && x.qb == y.qb;
}

}  // namespace

TEST_CASE("the `re` fast path is byte-identical to unconditional ks_introsort"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    const int TRIALS = 150;

    SUBCASE("tie-free arrays (the pdqsort path itself)") {
        Rng rng(0x51ed0001ULL);
        bool saw_tie = false;
        for (int t = 0; t < TRIALS; ++t) {
            // n spans both sides of the n >= 9 gate.
            CHECK(agrees(random_regs(rng, 1 + t, 0), bwamem3_dedup_sort_by_re,
                         bwamem3_dedup_sort_by_re_exact, tied_by_re, &saw_tie));
        }
        CHECK_FALSE(saw_tie);  // distinct ends by construction
    }

    SUBCASE("tie-heavy arrays (the restore-and-introsort fallback)") {
        Rng rng(0x51ed0002ULL);
        bool saw_tie = false;
        for (int t = 0; t < TRIALS; ++t) {
            CHECK(agrees(random_regs(rng, 1 + t, 3), bwamem3_dedup_sort_by_re,
                         bwamem3_dedup_sort_by_re_exact, tied_by_re, &saw_tie));
        }
        CHECK(saw_tie);  // guards against a vacuous pass
    }

    SUBCASE("mixed arrays") {
        Rng rng(0x51ed0003ULL);
        bool saw_tie = false;
        for (int t = 0; t < TRIALS; ++t) {
            const int n = 1 + t;
            CHECK(agrees(random_regs(rng, n, n / 2 + 1), bwamem3_dedup_sort_by_re,
                         bwamem3_dedup_sort_by_re_exact, tied_by_re, &saw_tie));
        }
        CHECK(saw_tie);
    }
}

TEST_CASE("the by-score fast path is byte-identical to unconditional ks_introsort"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Real inputs never tie here -- two survivors cannot share (rb, qb) -- but
    // the fast path must not depend on that, so feed it ties anyway. Duplicated
    // regions give equal (score, rb, qb).
    Rng rng(0x51ed0004ULL);
    bool saw_tie = false;
    for (int t = 0; t < 150; ++t) {
        std::vector<mem_alnreg_t> in = random_regs(rng, 1 + t, 4);
        for (size_t i = 1; i < in.size(); i += 3) in[i] = in[i - 1];  // force exact duplicates
        CHECK(agrees(in, bwamem3_dedup_sort_by_score,
                     bwamem3_dedup_sort_by_score_exact, tied_by_score, &saw_tie));
    }
    CHECK(saw_tie);
}

// ---------------------------------------------------------------------------
// The permutation-gather sorts must be byte-identical to the same oracle
// ---------------------------------------------------------------------------
//
// Same contract as the fast paths above, and tested the same way: not merely
// "sorted" but the SAME ARRAY ks_introsort produces, element for element. The
// permutation is what makes this non-trivial -- the (key,index) pairs are sorted
// with klib's OWN ks_introsort, so on tied keys the gathered order can only match
// if the two sorts applied the same permutation. These wrappers have no
// DEDUP_PERM_MIN gate (that gate lives in mem_sort_dedup_patch), so the n-sweep
// drives the permutation core directly at every n in [1, 150].

TEST_CASE("the `re` permutation sort is byte-identical to unconditional ks_introsort"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    const int TRIALS = 150;

    SUBCASE("tie-free arrays") {
        Rng rng(0x9e370001ULL);
        bool saw_tie = false;
        for (int t = 0; t < TRIALS; ++t)
            CHECK(agrees(random_regs(rng, 1 + t, 0), bwamem3_dedup_perm_sort_by_re,
                         bwamem3_dedup_sort_by_re_exact, tied_by_re, &saw_tie));
        CHECK_FALSE(saw_tie);
    }
    SUBCASE("tie-heavy arrays (the introsort-on-pairs permutation)") {
        Rng rng(0x9e370002ULL);
        bool saw_tie = false;
        for (int t = 0; t < TRIALS; ++t)
            CHECK(agrees(random_regs(rng, 1 + t, 3), bwamem3_dedup_perm_sort_by_re,
                         bwamem3_dedup_sort_by_re_exact, tied_by_re, &saw_tie));
        CHECK(saw_tie);
    }
    SUBCASE("mixed arrays") {
        Rng rng(0x9e370003ULL);
        bool saw_tie = false;
        for (int t = 0; t < TRIALS; ++t) {
            const int n = 1 + t;
            CHECK(agrees(random_regs(rng, n, n / 2 + 1), bwamem3_dedup_perm_sort_by_re,
                         bwamem3_dedup_sort_by_re_exact, tied_by_re, &saw_tie));
        }
        CHECK(saw_tie);
    }
}

TEST_CASE("the by-score permutation sort is byte-identical to unconditional ks_introsort"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    Rng rng(0x9e370004ULL);
    bool saw_tie = false;
    for (int t = 0; t < 150; ++t) {
        std::vector<mem_alnreg_t> in = random_regs(rng, 1 + t, 4);
        // Force a (score, rb, qb) tie, then perturb a NON-key field (seedcov) so
        // the two records stay distinguishable by memcmp. Byte-identical dupes
        // pass under either permutation, so the tie would prove nothing; with a
        // distinct seedcov a wrong permutation on the tied pair is observable.
        for (size_t i = 1; i < in.size(); i += 3) {
            in[i] = in[i - 1];
            in[i].seedcov = in[i - 1].seedcov + 1;
        }
        CHECK(agrees(in, bwamem3_dedup_perm_sort_by_score,
                     bwamem3_dedup_sort_by_score_exact, tied_by_score, &saw_tie));
    }
    CHECK(saw_tie);
}

namespace {

// Insert `b` the way mem_matesw does (bwamem_pair.cpp): before the first record
// with a strictly lower score, i.e. after any equal-score run, ignoring (rb, qb).
void rescue_insert(std::vector<mem_alnreg_t> &a, const mem_alnreg_t &b) {
    const int i = mem_rescue_insert_pos(a.data(), static_cast<int>(a.size()), b.score);
    a.insert(a.begin() + static_cast<long>(i), b);
}

// A rescue-shaped input: `n_old` records in exact by-score order (as the
// previous dedup call leaves them) plus `k` rescue-inserted records. Scores are
// drawn from a small range so equal-score runs are long. Odd-numbered inserts
// get an `rb` BELOW every old record, so rescue_insert -- which appends to the
// end of the equal-score run regardless of rb -- leaves them (rb, qb)-misplaced
// inside the run: the case the strict-chain check misses and the insertion sort
// must fix. Even-numbered inserts get an `rb` above every old record and land
// correctly, so both shapes are present.
std::vector<mem_alnreg_t> rescue_shaped(Rng &rng, int n_old, int k) {
    std::vector<mem_alnreg_t> a = random_regs(rng, n_old, 0);
    bwamem3_dedup_sort_by_score_exact(static_cast<int>(a.size()), a.data());
    std::vector<mem_alnreg_t> news = random_regs(rng, k, 0);
    for (int i = 0; i < k; ++i) {
        const int64_t shift = (i & 1) ? -100000 - 7 * i : 100000 + 7 * i;  // distinct (rb, qb) either way
        news[i].rb += shift;
        news[i].re += shift;
        rescue_insert(a, news[i]);
    }
    return a;
}

// Drive the incremental sort on `in` with the identity index (input order ==
// array order) and compare against the oracle, like agrees().
bool incr_agrees(const std::vector<mem_alnreg_t> &in, bool *saw_tie) {
    const int n = static_cast<int>(in.size());
    std::vector<uint32_t> idx(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) idx[static_cast<size_t>(i)] = static_cast<uint32_t>(i);
    std::vector<mem_alnreg_t> f(in), e(in);
    bwamem3_dedup_incr_sort_by_score(n, f.data(), idx.data(), n);
    bwamem3_dedup_sort_by_score_exact(n, e.data());
    for (size_t i = 1; i < e.size(); ++i)
        if (tied_by_score(e[i - 1], e[i])) { *saw_tie = true; break; }
    return same_records(f, e);
}

// Same, but through a shuffled array with `idx` carrying the original position
// and `n_in` larger than n (some input positions absent, as after a dedup that
// excluded records): exercises the scatter rather than the identity mapping.
bool incr_agrees_scattered(Rng &rng, const std::vector<mem_alnreg_t> &in, bool *saw_tie) {
    const int n = static_cast<int>(in.size());
    const int n_in = n + rng.in(0, 5);
    // Input positions: n distinct values in [0, n_in), in increasing order so the
    // scatter reproduces the array order of `in`.
    std::vector<uint32_t> pos;
    for (int i = 0; i < n_in; ++i) pos.push_back(static_cast<uint32_t>(i));
    for (int i = n_in - 1; i > 0; --i) std::swap(pos[static_cast<size_t>(i)], pos[static_cast<size_t>(rng.in(0, i))]);
    pos.resize(static_cast<size_t>(n));
    std::sort(pos.begin(), pos.end());
    // Shuffle the array; idx[i] is the input position of the shuffled a[i].
    std::vector<int> perm;
    for (int i = 0; i < n; ++i) perm.push_back(i);
    for (int i = n - 1; i > 0; --i) std::swap(perm[static_cast<size_t>(i)], perm[static_cast<size_t>(rng.in(0, i))]);
    std::vector<mem_alnreg_t> f;
    std::vector<uint32_t> idx;
    for (int i = 0; i < n; ++i) { f.push_back(in[static_cast<size_t>(perm[static_cast<size_t>(i)])]); idx.push_back(pos[static_cast<size_t>(perm[static_cast<size_t>(i)])]); }
    // The oracle must see the same (shuffled) array: on a tie the fallback
    // reproduces introsort's permutation of the ACTUAL input order, and only a
    // tie-free result is independent of it.
    std::vector<mem_alnreg_t> e(f);
    bwamem3_dedup_incr_sort_by_score(n, f.data(), idx.data(), n_in);
    bwamem3_dedup_sort_by_score_exact(n, e.data());
    for (size_t i = 1; i < e.size(); ++i)
        if (tied_by_score(e[i - 1], e[i])) { *saw_tie = true; break; }
    return same_records(f, e);
}
// Regions as mem_mark_primary_se sees them: random score/is_alt from small
// ranges, so equal (score, is_alt) runs are long and the order inside them is
// decided by the tie-break hash alone. seedcov is the input index so a wrong
// permutation is observable. `alt_pct` is the chance of an ALT hit; at 0 the
// read has no ALT hit and the ALT re-sort does not run. Overlapping query
// spans (q in [0, 150)) make mem_mark_primary_se_core mark secondaries.
std::vector<mem_alnreg_t> primary_regs(Rng &rng, int n, int alt_pct = 50) {
    std::vector<mem_alnreg_t> v = random_regs(rng, n, 0);
    for (int i = 0; i < n; ++i) {
        mem_alnreg_t &r = v[static_cast<size_t>(i)];
        r.score = rng.in(30, 34);   // few distinct scores: long equal-score runs
        r.is_alt = rng.in(0, 99) < alt_pct ? 1 : 0;
        r.seedcov = i;
        r.sub_n = rng.in(0, 2);     // mem_mark_primary_se adds to it, never resets it
    }
    return v;
}

}  // namespace

TEST_CASE("the incremental by-score sort is byte-identical to ks_introsort on rescue-shaped input"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    bwamem3_dedup_incr_stats(NULL, NULL, NULL, NULL, 1);
    Rng rng(0x9e370005ULL);
    bool saw_tie = false;
    const int sizes[] = {9, 10, 16, 33, 64, 128, 300, 600};
    for (int si = 0; si < 8; ++si)
        for (int k = 1; k <= 8; ++k)
            for (int t = 0; t < 12; ++t) {
                CHECK(incr_agrees(rescue_shaped(rng, sizes[si], k), &saw_tie));
                CHECK(incr_agrees_scattered(rng, rescue_shaped(rng, sizes[si], k), &saw_tie));
            }
    CHECK_FALSE(saw_tie);
    unsigned long calls = 0, budget = 0, tie = 0, moves = 0;
    bwamem3_dedup_incr_stats(&calls, &budget, &tie, &moves, 1);
    CHECK(calls == 8UL * 8UL * 12UL * 2UL);
    // Up to 4 inserts per rescue call is the production shape and must never
    // exhaust the budget; the test goes to 8 to show the margin, still within it.
    CHECK(budget == 0);
    CHECK(tie == 0);
    // The misplaced inserts really were moved: the fixtures with k >= 2 each
    // carry at least one insert that has to travel to the front of its run.
    CHECK(moves > 8UL * 8UL * 12UL);
}

TEST_CASE("the incremental by-score sort stays byte-identical when the rescue invariant is violated"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    Rng rng(0x9e370006ULL);
    bool saw_tie = false;
    SUBCASE("random order (no useful starting order)") {
        bwamem3_dedup_incr_stats(NULL, NULL, NULL, NULL, 1);
        for (int t = 0; t < 150; ++t) {
            CHECK(incr_agrees(random_regs(rng, 9 + t, 0), &saw_tie));
            CHECK(incr_agrees_scattered(rng, random_regs(rng, 9 + t, 0), &saw_tie));
        }
        unsigned long budget = 0, tie = 0;
        bwamem3_dedup_incr_stats(NULL, &budget, &tie, NULL, 1);
        CHECK(budget > 0);   // the budget path ran and still agreed
        // Tie-free input: a fallback here would mean the pdqsort's branch-free
        // comparator disagreed with the tie scan's.
        CHECK(tie == 0);
    }
    SUBCASE("reverse by-score order (worst case for insertion sort)") {
        bwamem3_dedup_incr_stats(NULL, NULL, NULL, NULL, 1);
        for (int t = 0; t < 40; ++t) {
            std::vector<mem_alnreg_t> a = random_regs(rng, 20 + 10 * t, 0);
            bwamem3_dedup_sort_by_score_exact(static_cast<int>(a.size()), a.data());
            std::reverse(a.begin(), a.end());
            CHECK(incr_agrees(a, &saw_tie));
        }
        unsigned long budget = 0, tie = 0;
        bwamem3_dedup_incr_stats(NULL, &budget, &tie, NULL, 1);
        CHECK(budget > 0);
        CHECK(tie == 0);
    }
    CHECK_FALSE(saw_tie);
}

TEST_CASE("the incremental by-score sort takes the introsort fallback on (score, rb, qb) ties"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    bwamem3_dedup_incr_stats(NULL, NULL, NULL, NULL, 1);
    Rng rng(0x9e370007ULL);
    bool saw_tie = false;
    for (int t = 0; t < 150; ++t) {
        std::vector<mem_alnreg_t> in = rescue_shaped(rng, 9 + t, 3);
        // As in the permutation-sort test: force full-key ties, keep the records
        // distinguishable by memcmp so a wrong permutation is observable.
        for (size_t i = 1; i < in.size(); i += 3) {
            in[i] = in[i - 1];
            in[i].seedcov = in[i - 1].seedcov + 1;
        }
        CHECK(incr_agrees(in, &saw_tie));
        CHECK(incr_agrees_scattered(rng, in, &saw_tie));
    }
    CHECK(saw_tie);
    unsigned long tie = 0;
    bwamem3_dedup_incr_stats(NULL, NULL, &tie, NULL, 1);
    CHECK(tie > 0);
}

TEST_CASE("mem_sort_dedup_patch on a rescue sequence is byte-identical with the incremental sort on and off"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Emulate the rescue loop: dedup (dedup-only, bns == NULL), insert a few
    // rescued regions at their score position, dedup again, several rounds --
    // once with the incremental sort and once with today's permutation sort.
    // The kill switch is a process global; restore it however this case exits
    // (a failed REQUIRE throws), so no later case sees the path disabled.
    struct RestoreIncremental { ~RestoreIncremental() { bwamem3_dedup_incremental_set(1); } } restore;
    mem_opt_t *opt = mem_opt_init();
    REQUIRE(opt->alnreg_sort_fast == 0);
    Rng rng(0x9e370008ULL);
    bwamem3_dedup_incr_stats(NULL, NULL, NULL, NULL, 1);
    bwamem3_dedup_incr_re_stats(NULL, NULL, NULL, NULL, NULL, 1);
    // Budget hits during the FIRST call of each fixture, whose input is in
    // random order and carries no ranks (in production that call is the
    // extension-site one, which is not incremental); every later call must
    // stay within budget for both sorts and never reject its ranks.
    unsigned long seed_budget = 0, seed_re_budget = 0;
    for (int t = 0; t < 60; ++t) {
        const int n0 = 9 + 4 * t;
        // Two identical runs from the same seed and fixture.
        std::vector<mem_alnreg_t> seed = random_regs(rng, n0, (t % 3 == 0) ? 4 : 0);
        std::vector<mem_alnreg_t> out[2];
        for (int mode = 0; mode < 2; ++mode) {
            bwamem3_dedup_incremental_set(mode);
            Rng r2(0x1234ULL + static_cast<uint64_t>(t));
            std::vector<mem_alnreg_t> a(seed);
            for (int round = 0; round < 4; ++round) {
                unsigned long b_before = 0, b_after = 0, rb_before = 0, rb_after = 0;
                bwamem3_dedup_incr_stats(NULL, &b_before, NULL, NULL, 0);
                bwamem3_dedup_incr_re_stats(NULL, &rb_before, NULL, NULL, NULL, 0);
                int n = mem_sort_dedup_patch(opt, NULL, NULL, NULL,
                                             static_cast<int>(a.size()), a.data(), NULL);
                REQUIRE(n >= 0);
                a.resize(static_cast<size_t>(n));
                bwamem3_dedup_incr_stats(NULL, &b_after, NULL, NULL, 0);
                bwamem3_dedup_incr_re_stats(NULL, &rb_after, NULL, NULL, NULL, 0);
                if (round == 0) { seed_budget += b_after - b_before; seed_re_budget += rb_after - rb_before; }
                const int k = r2.in(1, 4);
                std::vector<mem_alnreg_t> news = random_regs(r2, k, 0);
                for (int i = 0; i < k; ++i) {
                    // Alternate above / below the old records (see rescue_shaped)
                    // so some inserts land misplaced inside their score run.
                    const int64_t shift = (i & 1) ? -(50000 * (round + 1) + 11 * i)
                                                  : 50000 * (round + 1) + 11 * i;
                    news[static_cast<size_t>(i)].rb += shift;
                    news[static_cast<size_t>(i)].re += shift;
                    rescue_insert(a, news[static_cast<size_t>(i)]);
                }
            }
            int n = mem_sort_dedup_patch(opt, NULL, NULL, NULL,
                                         static_cast<int>(a.size()), a.data(), NULL);
            REQUIRE(n >= 0);
            a.resize(static_cast<size_t>(n));
            out[mode] = a;
        }
        CHECK(same_records(out[0], out[1]));
    }
    unsigned long calls = 0, budget = 0, moves = 0;
    bwamem3_dedup_incr_stats(&calls, &budget, NULL, &moves, 1);
    // The incremental path ran inside mem_sort_dedup_patch, its production idx
    // plumbing (compaction, ping-pong) delivered the near-sorted starting order
    // -- the budget never fired -- and the misplaced inserts were moved. A
    // plumbing bug that left idx stale would still be byte-identical (the
    // fallbacks guarantee that) but would show up here as budget > 0.
    CHECK(calls > 0);
    CHECK(budget == seed_budget);
    CHECK(moves > 0);
    unsigned long re_calls = 0, re_budget = 0, re_rejected = 0, re_moves = 0;
    bwamem3_dedup_incr_re_stats(&re_calls, &re_budget, NULL, &re_rejected, &re_moves, 1);
    // The `re` fast path ran, the ranks stamped by the previous call were a
    // valid order (never rejected), only the seed calls (no ranks) hit the
    // budget, and the rescued records were moved into place.
    CHECK(re_calls > 0);
    CHECK(re_rejected == 0);
    CHECK(re_budget == seed_re_budget);
    CHECK(re_moves > 0);
    free(opt);
}
TEST_CASE("mem_alnreg_t: the chain pointer covers exactly the secondary pair, and clearing it leaves both at 0"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Extension parks the chain pointer in the bytes of secondary and
    // secondary_all, and mem_kernel2_core NULLs it at exit. The record must then
    // read as calloc left it, with every other field untouched.
    static mem_chain_t chain;
    mem_alnreg_t a;
    memset(&a, 0, sizeof a);
    a.rid = 3, a.dedup_re_rank = 0, a.score = 77, a.truesc = 70, a.sub = 0, a.alt_sc = 0;
    a.seedcov = 5, a.seedlen0 = 19, a.chain_n_hits = 2, a.frac_rep = 0.5f;
    const mem_alnreg_t before = a;
    a.c = &chain;
    CHECK(a.c == &chain);
    a.c = NULL;
    CHECK(a.secondary == 0);
    CHECK(a.secondary_all == 0);
    CHECK(memcmp(&a, &before, sizeof a) == 0);
    CHECK(sizeof(mem_alnreg_t) == 88);
}

TEST_CASE("the primary-marking sorts give the introsort's array, deriving the hashes from the read id"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Every size from 1 to 150 and both sorts. The reference is the klib
    // introsort over (region, hash) records with hash_64(id + i) beside region
    // i, the array bwa-mem2 sorted when the hash lived in the region. Both the
    // regions (byte for byte) and the hashes that come back must match.
    Rng rng(0x9e370010ULL);
    const int64_t ids[] = {0, 1, 7, 1000003, INT64_C(1) << 40, INT64_MAX - 200};
    for (int t = 0; t < 150; ++t) {
        const int n = 1 + t;
        const int64_t id = ids[t % 6];
        CAPTURE(n);
        CAPTURE(id);
        const std::vector<mem_alnreg_t> in = primary_regs(rng, n);
        // The hashes on entry, as the stored-hash code stamped them.
        std::vector<uint64_t> h_in(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) h_in[static_cast<size_t>(i)] = bwa_tests::wang_hash64(static_cast<uint64_t>(id + i));
        {
            std::set<uint64_t> distinct(h_in.begin(), h_in.end());
            REQUIRE(distinct.size() == h_in.size());   // the hash is a bijection
        }
        // First sort.
        std::vector<mem_alnreg_t> f(in), e(in);
        std::vector<uint64_t> hf(static_cast<size_t>(n)), he(h_in);
        bwamem3_primary_sort_hlt(n, f.data(), id, hf.data());
        bwamem3_primary_sort_ref(n, e.data(), he.data(), 0);
        CHECK(same_records(f, e));
        CHECK(hf == he);
        // The ALT re-sort, from where the first left the regions and hashes.
        bwamem3_primary_sort_hlt2(n, f.data(), hf.data());
        bwamem3_primary_sort_ref(n, e.data(), he.data(), 1);
        CHECK(same_records(f, e));
        CHECK(hf == he);
    }
}

TEST_CASE("the primary-marking sorts order long tie runs and extreme keys by hash"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // The sorts order one (key, position) word per region and then put each run
    // of equal (score, is_alt) in hash order. Cover runs of every length up to
    // the whole call (one score), the extreme scores, and all four values of the
    // signed 2-bit is_alt.
    Rng rng(0x9e370012ULL);
    const int scores[] = {INT_MIN, INT_MIN + 1, -1, 0, 1, INT_MAX - 1, INT_MAX};
    for (int t = 0; t < 240; ++t) {
        // The second half stays at 2..6 regions, across the small-call path's bound.
        const int n = t < 120 ? 2 + static_cast<int>(rng.next() % 300) : 2 + t % 5;
        const int n_scores = 1 + t % 4, n_alts = 1 + (t / 4) % 4;
        const int64_t id = static_cast<int64_t>(rng.next() >> 1) - (INT64_C(1) << 62);
        CAPTURE(n);
        CAPTURE(t);
        std::vector<mem_alnreg_t> f = primary_regs(rng, n);
        for (mem_alnreg_t &r : f) {
            r.score = scores[(t + static_cast<int>(rng.next() % n_scores)) % 7];
            r.is_alt = static_cast<int>(rng.next() % n_alts) - 2;
        }
        std::vector<mem_alnreg_t> e(f);
        std::vector<uint64_t> hf(static_cast<size_t>(n)), he(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) he[static_cast<size_t>(i)] = bwa_tests::wang_hash64(static_cast<uint64_t>(id + i));
        bwamem3_primary_sort_hlt(n, f.data(), id, hf.data());
        bwamem3_primary_sort_ref(n, e.data(), he.data(), 0);
        CHECK(same_records(f, e));
        CHECK(hf == he);
        bwamem3_primary_sort_hlt2(n, f.data(), hf.data());
        bwamem3_primary_sort_ref(n, e.data(), he.data(), 1);
        CHECK(same_records(f, e));
        CHECK(hf == he);
    }
}

TEST_CASE("the primary-marking first sort keeps the full-hash order when truncated hashes tie"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // The first sort orders 64-bit words holding only the top bits of each hash,
    // and falls back to the 128-bit words when two words tie above the position.
    // Capping the hash bits (1..20) makes those ties common; uncapped (64) covers
    // the normal path with key ranges from one value to the full 34 bits. Every
    // call must give the introsort's array and hashes.
    Rng rng(0x9e370014ULL);
    const int scores[] = {INT_MIN, INT_MIN + 1, -1, 0, 1, INT_MAX - 1, INT_MAX};
    const int caps[] = {1, 2, 3, 5, 8, 12, 20, 64};
    for (int t = 0; t < 480; ++t) {
        const int n = 5 + static_cast<int>(rng.next() % 200);
        const int cap = caps[t % 8];
        const int64_t id = static_cast<int64_t>(rng.next() >> 1) - (INT64_C(1) << 62);
        CAPTURE(n);
        CAPTURE(cap);
        std::vector<mem_alnreg_t> f = primary_regs(rng, n);
        if (t % 3 == 1)
            for (mem_alnreg_t &r : f) r.score = scores[rng.next() % 7];
        if (t % 3 == 2)
            for (mem_alnreg_t &r : f) r.score = 40 + static_cast<int>(rng.next() % 3);
        std::vector<mem_alnreg_t> e(f);
        std::vector<uint64_t> hf(static_cast<size_t>(n)), he(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) he[static_cast<size_t>(i)] = bwa_tests::wang_hash64(static_cast<uint64_t>(id + i));
        bwamem3_primary_sort_hlt_capped(n, f.data(), id, hf.data(), cap);
        bwamem3_primary_sort_ref(n, e.data(), he.data(), 0);
        CHECK(same_records(f, e));
        CHECK(hf == he);
    }
}

TEST_CASE("mem_mark_primary_se is field-for-field the stored-hash form on equal-score, ALT and overlapping hits"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // The whole marking, not just the sorts: secondary, secondary_all, sub,
    // sub_n, alt_sc, the order of the regions and the n_pri return, compared
    // byte for byte against the stored-hash reference on the same input. The
    // fixtures cover reads with no ALT hit, all-ALT reads (n_pri == 0), mixed
    // reads (the re-sort and the second marking round), and n == 1.
    mem_opt_t *opt = mem_opt_init();
    Rng rng(0x9e370011ULL);
    const int alt_pcts[] = {0, 100, 30, 70};
    int mixed = 0, all_alt = 0, no_alt = 0, with_secondary = 0;
    for (int t = 0; t < 600; ++t) {
        const int n = 1 + static_cast<int>(rng.next() % 40);
        const int alt_pct = alt_pcts[t % 4];
        const int64_t id = static_cast<int64_t>(rng.next() >> 2);
        CAPTURE(t);
        std::vector<mem_alnreg_t> f = primary_regs(rng, n, alt_pct);
        std::vector<mem_alnreg_t> e(f);
        const int nf = mem_mark_primary_se(opt, n, f.data(), id);
        const int ne = bwamem3_mark_primary_se_ref(opt, n, e.data(), id);
        CHECK(nf == ne);
        CHECK(same_records(f, e));
        if (ne > 0 && ne < n) ++mixed;
        else if (ne == 0) ++all_alt;
        else ++no_alt;
        for (const mem_alnreg_t &r : f)
            if (r.secondary >= 0) { ++with_secondary; break; }
    }
    // Each branch of the marking ran.
    CHECK(mixed > 0);
    CHECK(all_alt > 0);
    CHECK(no_alt > 0);
    CHECK(with_secondary > 0);
    free(opt);
}

namespace {

// A rescue-shaped input for the `re` sort: `n_old` records sorted by `re` as
// the previous call's window pass left them, ranks stamped from that order,
// then permuted into by-score order (as that call's closing sort does -- the
// ranks travel with the records), then `k` unranked records inserted by the
// rescue rule. `re_pool` > 0 draws ends from a small pool so equal-`re` ties
// (the introsort fallback) are common; 0 keeps every `re` distinct.
std::vector<mem_alnreg_t> re_rescue_shaped(Rng &rng, int n_old, int k, int re_pool) {
    std::vector<mem_alnreg_t> a = random_regs(rng, n_old, re_pool);
    bwamem3_dedup_sort_by_re_exact(static_cast<int>(a.size()), a.data());
    for (int i = 0; i < n_old; ++i) a[static_cast<size_t>(i)].dedup_re_rank = i + 1;
    bwamem3_dedup_sort_by_score_exact(static_cast<int>(a.size()), a.data());
    std::vector<mem_alnreg_t> news = random_regs(rng, k, 0);
    for (int i = 0; i < k; ++i) {
        // Land the new ends anywhere across (and beyond) the old range so the
        // inserts travel to arbitrary positions of the ranked order. The old
        // ends are all == 1 (mod 37); the extra 2 + i keeps each new end off
        // that residue and off the other inserts', so the tie-free fixtures
        // really are tie-free.
        const int64_t shift = ((i & 1) ? -(rng.in(0, 40) * 37) : rng.in(1, 40) * 37 + 37 * n_old) + 2 + i;
        news[static_cast<size_t>(i)].rb += shift;
        news[static_cast<size_t>(i)].re += shift;
        news[static_cast<size_t>(i)].dedup_re_rank = 0;
        rescue_insert(a, news[static_cast<size_t>(i)]);
    }
    return a;
}

bool incr_re_agrees(const std::vector<mem_alnreg_t> &in, bool *saw_tie) {
    return agrees(in, bwamem3_dedup_incr_sort_by_re, bwamem3_dedup_sort_by_re_exact, tied_by_re, saw_tie);
}

}  // namespace

TEST_CASE("the incremental `re` sort is byte-identical to ks_introsort on rescue-shaped input"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    bwamem3_dedup_incr_re_stats(NULL, NULL, NULL, NULL, NULL, 1);
    Rng rng(0x9e370040ULL);
    bool saw_tie = false;
    const int sizes[] = {9, 10, 16, 33, 64, 128, 300, 600};
    for (int si = 0; si < 8; ++si)
        for (int k = 1; k <= 8; ++k)
            for (int t = 0; t < 12; ++t)
                CHECK(incr_re_agrees(re_rescue_shaped(rng, sizes[si], k, 0), &saw_tie));
    CHECK_FALSE(saw_tie);
    unsigned long calls = 0, budget = 0, tie = 0, rejected = 0, moves = 0;
    bwamem3_dedup_incr_re_stats(&calls, &budget, &tie, &rejected, &moves, 1);
    CHECK(calls == 8UL * 8UL * 12UL);
    CHECK(budget == 0);      // k <= 8 inserts never exhaust 8n + 64 moves
    CHECK(tie == 0);
    CHECK(rejected == 0);    // the stamped ranks were a valid partial permutation
    CHECK(moves > 0);        // the inserts really were moved into place
}

TEST_CASE("the incremental `re` sort stays byte-identical with corrupted or absent ranks"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    Rng rng(0x9e370050ULL);
    bool saw_tie = false;
    unsigned long budget = 0, rejected = 0;
    {   // all ranks zero: nothing ranked, input (by-score) order, budget path
        bwamem3_dedup_incr_re_stats(NULL, NULL, NULL, NULL, NULL, 1);
        for (int t = 0; t < 100; ++t) {
            std::vector<mem_alnreg_t> a = re_rescue_shaped(rng, 20 + 5 * t, 2, 0);
            for (size_t i = 0; i < a.size(); ++i) a[i].dedup_re_rank = 0;
            CHECK(incr_re_agrees(a, &saw_tie));
        }
        bwamem3_dedup_incr_re_stats(NULL, &budget, NULL, &rejected, NULL, 1);
        CHECK(budget > 0);
        CHECK(rejected == 0);
    }
    {   // duplicate ranks (not a valid permutation): rejected, still identical
        bwamem3_dedup_incr_re_stats(NULL, NULL, NULL, NULL, NULL, 1);
        for (int t = 0; t < 100; ++t) {
            std::vector<mem_alnreg_t> a = re_rescue_shaped(rng, 20 + 5 * t, 2, 0);
            a[0].dedup_re_rank = a[1].dedup_re_rank = 1;
            CHECK(incr_re_agrees(a, &saw_tie));
        }
        bwamem3_dedup_incr_re_stats(NULL, NULL, NULL, &rejected, NULL, 1);
        CHECK(rejected == 100);
    }
    {   // out-of-range and negative ranks: rejected, still identical
        bwamem3_dedup_incr_re_stats(NULL, NULL, NULL, NULL, NULL, 1);
        for (int t = 0; t < 100; ++t) {
            std::vector<mem_alnreg_t> a = re_rescue_shaped(rng, 20 + 5 * t, 2, 0);
            a[3].dedup_re_rank = (t & 1) ? static_cast<int32_t>(a.size()) + 7 : -5;
            CHECK(incr_re_agrees(a, &saw_tie));
        }
        bwamem3_dedup_incr_re_stats(NULL, NULL, NULL, &rejected, NULL, 1);
        CHECK(rejected == 100);
    }
    {   // reversed ranks: a valid permutation in the worst order; budget, still identical
        bwamem3_dedup_incr_re_stats(NULL, NULL, NULL, NULL, NULL, 1);
        for (int t = 0; t < 60; ++t) {
            std::vector<mem_alnreg_t> a = re_rescue_shaped(rng, 30 + 10 * t, 0, 0);
            const int n = static_cast<int>(a.size());
            for (int i = 0; i < n; ++i) a[static_cast<size_t>(i)].dedup_re_rank = n - a[static_cast<size_t>(i)].dedup_re_rank + 1;
            CHECK(incr_re_agrees(a, &saw_tie));
        }
        bwamem3_dedup_incr_re_stats(NULL, &budget, NULL, &rejected, NULL, 1);
        CHECK(budget > 0);
        CHECK(rejected == 0);
    }
    CHECK_FALSE(saw_tie);
}

TEST_CASE("the incremental `re` sort takes the introsort fallback on equal-`re` ties"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    bwamem3_dedup_incr_re_stats(NULL, NULL, NULL, NULL, NULL, 1);
    Rng rng(0x9e370060ULL);
    bool saw_tie = false;
    for (int t = 0; t < 150; ++t)
        CHECK(incr_re_agrees(re_rescue_shaped(rng, 9 + t, 3, 3), &saw_tie));
    CHECK(saw_tie);
    unsigned long tie = 0;
    bwamem3_dedup_incr_re_stats(NULL, NULL, &tie, NULL, NULL, 1);
    CHECK(tie > 0);
}

TEST_CASE("the `re` sorts keep the pair order when an `re` cannot be packed into a word"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Both `re` permutation sorts order packed words, (re + 2^39) << 24 | index,
    // which need -2^39 <= re < 2^39. Any other `re` must send the call to the pair
    // sort with the same array out; and the values just inside must sort right.
    const int64_t B = INT64_C(1) << 39;
    const int64_t bad[] = {B, B + 37, INT64_MAX, -B - 1, INT64_MIN};
    const int64_t edge[] = {-B, B - 1, -1};
    Rng rng(0x9e370070ULL);
    for (int pool = 0; pool <= 4; pool += 4) {   // tie-free, then tie-heavy
        bool saw_tie = false;
        for (int t = 0; t < 120; ++t) {
            std::vector<mem_alnreg_t> a = random_regs(rng, 9 + t, pool);
            const int64_t v = (t % 2) ? bad[t % 5] : edge[t % 3];
            mem_alnreg_t &r = a[static_cast<size_t>(rng.in(0, static_cast<int>(a.size()) - 1))];
            r.re = v;
            r.rb = v;   // only `re` is read by these sorts; v - 30 would overflow at INT64_MIN
            CHECK(agrees(a, bwamem3_dedup_perm_sort_by_re, bwamem3_dedup_sort_by_re_exact,
                         tied_by_re, &saw_tie));
            CHECK(agrees(a, bwamem3_dedup_incr_sort_by_re, bwamem3_dedup_sort_by_re_exact,
                         tied_by_re, &saw_tie));
        }
        CHECK(saw_tie == (pool > 0));
    }
    // The incremental sort counts only the calls it runs itself: an unpackable
    // `re` hands the call to the permutation sort.
    bwamem3_dedup_incr_re_stats(NULL, NULL, NULL, NULL, NULL, 1);
    std::vector<mem_alnreg_t> ok = random_regs(rng, 40, 0), out = ok;
    out[7].re = B;
    std::vector<mem_alnreg_t> x(ok);
    bwamem3_dedup_incr_sort_by_re(static_cast<int>(x.size()), x.data());
    x = out;
    bwamem3_dedup_incr_sort_by_re(static_cast<int>(x.size()), x.data());
    unsigned long calls = 0;
    bwamem3_dedup_incr_re_stats(&calls, NULL, NULL, NULL, NULL, 1);
    CHECK(calls == 1);
}

TEST_CASE("the dedup-only pass's fixed-point report is exact"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // mem_dedup_only_fixpoint == mem_sort_dedup_patch, and when it reports a
    // fixed point, repeating mem_sort_dedup_patch changes no byte.
    Rng rng(0x9e3700d1ULL);
    unsigned long fixpoints = 0, not_fixpoints = 0;
    for (int sort_fast = 0; sort_fast < 2; ++sort_fast) {
        mem_opt_t *opt = mem_opt_init();
        opt->alnreg_sort_fast = sort_fast;
        for (int t = 0; t < 2000; ++t) {
            std::vector<mem_alnreg_t> a;
            const int n0 = rng.in(0, 40);
            for (int i = 0; i < n0; ++i) a.push_back(rescue_like(rng, a));
            std::vector<mem_alnreg_t> full(a), c(a);
            int fp = 0;
            full.resize(static_cast<size_t>(mem_sort_dedup_patch(opt, NULL, NULL, NULL,
                                                                 static_cast<int>(full.size()), full.data(), NULL)));
            c.resize(static_cast<size_t>(mem_dedup_only_fixpoint(opt, static_cast<int>(c.size()), c.data(), &fp)));
            REQUIRE(same_records(full, c));
            if (fp) {
                ++fixpoints;
                std::vector<mem_alnreg_t> rep(c);
                rep.resize(static_cast<size_t>(mem_sort_dedup_patch(opt, NULL, NULL, NULL,
                                                                    static_cast<int>(rep.size()), rep.data(), NULL)));
                CHECK(same_records(rep, c));
            } else ++not_fixpoints;
        }
        free(opt);
    }
    CHECK(fixpoints > 100);
    CHECK(not_fixpoints > 100);
}

namespace {

// m reference-separated records (distinct re, no pair redundant) at query
// [qb, qe), scores 100, 90, ..., as the full dedup leaves them.
std::vector<mem_alnreg_t> settled_z(const mem_opt_t *opt, int m, int qb = 0, int qe = 100)
{
    std::vector<mem_alnreg_t> z;
    for (int i = 0; i < m; ++i)
        z.push_back(reg(1000 + 40000 * i, 1100 + 40000 * i, qb, qe, 100 - 10 * i, 0));
    int fp = 0;
    z.resize(static_cast<size_t>(mem_dedup_only_fixpoint(opt, static_cast<int>(z.size()), z.data(), &fp)));
    REQUIRE(fp == 1);
    REQUIRE(static_cast<int>(z.size()) == m);
    return z;
}

// Run z (settled by one dedup) then the hits through the list steps and the reference, one
// orientation each; returns the decisions and checks the final list against the reference.
std::vector<int> run_hits(const mem_opt_t *opt, const std::vector<mem_alnreg_t> &z,
                          const std::vector<mem_alnreg_t> &hits, std::vector<mem_alnreg_t> *out = nullptr)
{
    RescueList l(z, true, INT_MAX);
    REQUIRE(l.dedup(opt) == 1);
    std::vector<int> how;
    for (const mem_alnreg_t &b : hits) {
        how.push_back(l.insert(opt, b));
        l.dedup(opt);
    }
    const std::vector<mem_alnreg_t> f = l.finish();
    REQUIRE(same_but_rank(f, l.ref));
    if (out) *out = f;
    return how;
}

}  // namespace

TEST_CASE("settled appends land at every by-score slot, score ties broken by rb then qb"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // One hit per slot 0 .. m, then hits taking exactly Z[s]'s score so that rb, or with rb
    // tied too, qb decides the side of Z[s] they land on; then several hits appended in one
    // run before the order is read, in an order unrelated to their slots, so the one merge
    // has to interleave them.
    mem_opt_t *opt = mem_opt_init();
    for (int m = 2; m <= 6; ++m) {
        const std::vector<mem_alnreg_t> z = settled_z(opt, m);
        for (int slot = 0; slot <= m; ++slot) {
            CAPTURE(m); CAPTURE(slot);
            std::vector<mem_alnreg_t> f;
            const mem_alnreg_t b = reg(21000 + 40000 * slot, 21100 + 40000 * slot, 0, 100, 105 - 10 * slot, 0);
            REQUIRE(run_hits(opt, z, {b}, &f) == std::vector<int>{2});
            CHECK(f[static_cast<size_t>(slot)].re == b.re);
        }
        for (int s = 0; s < m; ++s)
            for (int pos = 0; pos <= m; ++pos) {
                CAPTURE(m); CAPTURE(s); CAPTURE(pos);
                // b.rb < Z[s].rb exactly when pos <= s.
                std::vector<mem_alnreg_t> f;
                const mem_alnreg_t b = reg(-19000 + 40000 * pos, -18900 + 40000 * pos, 0, 100, 100 - 10 * s, 0);
                if (b.rb < 0) continue;
                REQUIRE(run_hits(opt, z, {b}, &f) == std::vector<int>{2});
                CHECK(f[static_cast<size_t>(pos <= s ? s : s + 1)].re == b.re);
            }
        const std::vector<mem_alnreg_t> zq = settled_z(opt, m, 150, 250);
        for (int s = 0; s < m; ++s)
            for (int lower = 0; lower <= 1; ++lower) {
                CAPTURE(m); CAPTURE(s); CAPTURE(lower);
                // Z[s]'s score and rb, a later re, a disjoint query span: overlapping, not redundant.
                const int qb = lower ? 0 : 300;
                const mem_alnreg_t b = reg(zq[static_cast<size_t>(s)].rb, zq[static_cast<size_t>(s)].re + 7,
                                           qb, qb + 100, 100 - 10 * s, 0);
                std::vector<mem_alnreg_t> f;
                REQUIRE(run_hits(opt, zq, {b}, &f) == std::vector<int>{2});
                CHECK(f[static_cast<size_t>(lower ? s : s + 1)].re == b.re);
            }
        // All slots at once, appended in reverse and interleaved with equal-score hits.
        std::vector<mem_alnreg_t> hits;
        for (int slot = m; slot >= 0; --slot) {
            hits.push_back(reg(21000 + 40000 * slot, 21100 + 40000 * slot, 0, 100, 105 - 10 * slot, 0));
            if (slot < m) hits.push_back(reg(23000 + 40000 * slot, 23100 + 40000 * slot, 0, 100, 100 - 10 * slot, 1));
        }
        std::vector<mem_alnreg_t> f;
        const std::vector<int> how = run_hits(opt, z, hits, &f);
        CHECK(std::count(how.begin(), how.end(), 2) == static_cast<long>(hits.size()));
        CHECK(f.size() == z.size() + hits.size());
        CHECK(ordered_by_score(f));
    }
    free(opt);
}

TEST_CASE("settled appends refuse what the full pass must decide"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    mem_opt_t *opt = mem_opt_init();
    const std::vector<mem_alnreg_t> z = settled_z(opt, 4);   // re 1100, 41100, 81100, 121100
    std::vector<mem_alnreg_t> f;
    SUBCASE("an exact duplicate") {
        mem_alnreg_t b = z[1];
        b.dedup_re_rank = 0;
        CHECK(run_hits(opt, z, {b}, &f) == std::vector<int>{1});
        CHECK(f.size() == z.size());
    }
    SUBCASE("a redundant overlap with a higher score replaces the record") {
        const mem_alnreg_t b = reg(z[2].rb + 1, z[2].re + 1, 0, 100, 95, 0);
        CHECK(run_hits(opt, z, {b}, &f) == std::vector<int>{1});
        CHECK(f.size() == z.size());
        CHECK(f[0].score == 100);
        CHECK(f[1].score == 95);
    }
    SUBCASE("a redundant overlap with a lower score is dropped") {
        const mem_alnreg_t b = reg(z[2].rb - 2, z[2].re - 1, 0, 100, 5, 0);
        CHECK(run_hits(opt, z, {b}, &f) == std::vector<int>{1});
        CHECK(f.size() == z.size());
    }
    SUBCASE("an equal-score redundant overlap keeps the later re") {
        const mem_alnreg_t b = reg(z[2].rb + 3, z[2].re + 3, 2, 100, z[2].score, 0);
        CHECK(run_hits(opt, z, {b}, &f) == std::vector<int>{1});
        CHECK(f.size() == z.size());
    }
    SUBCASE("an overlap on another rid") {
        const mem_alnreg_t b = reg(z[1].rb + 50, z[1].re + 50, 0, 100, 50, 1);
        CHECK(run_hits(opt, z, {b}, &f) == std::vector<int>{1});
    }
    SUBCASE("an empty query span, and a record off every contig") {
        CHECK(run_hits(opt, z, {reg(20000, 20050, 40, 40, 3, 0)}, &f) == std::vector<int>{1});
        CHECK(run_hits(opt, z, {reg(20000, 20050, 0, 40, 3, -1)}, &f) == std::vector<int>{1});
    }
    SUBCASE("a tied re that is not redundant is appended, and the hit after it too") {
        const mem_alnreg_t b = reg(z[1].re - 20, z[1].re, 110, 130, 50, 0);
        const mem_alnreg_t c = reg(z[3].re - 30, z[3].re, 105, 135, 50, 0);
        CHECK(run_hits(opt, z, {b, c}, &f) == std::vector<int>{2, 2});
        CHECK(f.size() == z.size() + 2);
    }
    SUBCASE("a list holding a tied re settles, and a later redundant hit still takes the pass") {
        // Z itself has a tied re (no fixed-point report): the dedup after a hit-less
        // orientation is skipped all the same, and a redundant hit is refused.
        std::vector<mem_alnreg_t> zt(z);
        zt.push_back(reg(z[1].re - 20, z[1].re, 110, 130, 50, 0));
        RescueList l(zt, true, INT_MAX);
        REQUIRE(l.dedup(opt) == 1);
        CHECK(l.ds.settled == 1);
        CHECK(l.ds.ins_ok == 1);
        CHECK(l.dedup(opt) == 0);
        CHECK(l.insert(opt, reg(z[3].rb, z[3].re + 2, 0, 100, 99, 0)) == 1);
        CHECK(l.dedup(opt) == 1);
        CHECK(same_but_rank(l.finish(), l.ref));
    }
    free(opt);
}

namespace {

// Settle l (one dedup) and give it two hits that are appended: for a list with index_min_regs 0
// the second check builds the thread's settled-list index, which l then holds.
void hold_index(const mem_opt_t *opt, RescueList &l, int64_t at)
{
    REQUIRE(l.dedup(opt) == 1);
    REQUIRE(l.insert(opt, reg(at, at + 100, 0, 100, 40, 0)) == 2);
    REQUIRE(l.insert(opt, reg(at + 20000, at + 20100, 0, 100, 40, 0)) == 2);
    REQUIRE((l.ds.ix != nullptr) == (l.index_min == 0));
}

}  // namespace

TEST_CASE("the settled-list index is released by finish and a refused insert"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // The index is one object per thread; each way a list lets go of it must drop it, or the
    // next list's build aborts (a list still holding it). Then the next list's decisions must be
    // the scan's. A full pass cannot find the index held: only a settled list builds it, and a
    // settled list's pass runs only after a refused insert, which already dropped it.
    mem_opt_t *opt = mem_opt_init();
    const std::vector<mem_alnreg_t> z = settled_z(opt, 4);
    for (int how = 0; how < 3; ++how) {
        CAPTURE(how);
        {
            RescueList a(z, true, 0);
            hold_index(opt, a, 5000);
            if (how == 0) a.finish();
            else if (how == 1) {
                REQUIRE(a.insert(opt, z[1]) == 1);   // an exact duplicate: refused, placed by score
                REQUIRE(a.ds.ix == nullptr);
                a.finish();
            } else {
                REQUIRE(a.insert(opt, z[1]) == 1);   // refused, then the full pass it leads to
                REQUIRE(a.dedup(opt) == 1);
                a.finish();
            }
            REQUIRE(a.ds.ix == nullptr);
        }
        RescueList b(z, true, 0), scan(z, true, INT_MAX);
        hold_index(opt, b, 7000);
        hold_index(opt, scan, 7000);
        const mem_alnreg_t hits[] = {reg(z[2].rb + 1, z[2].re + 1, 0, 100, 95, 0),
                                     reg(60000, 60100, 0, 100, 30, 0)};
        for (const mem_alnreg_t &h : hits) CHECK(b.insert(opt, h) == scan.insert(opt, h));
        CHECK(same_records(b.finish(), scan.finish()));
    }
    free(opt);
}

TEST_CASE("a second list building the settled-list index while another holds it aborts"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Two lists on one thread share the index object: had the second build gone on, the first
    // list's next check would read the second list's spans and could append a redundant hit.
    mem_opt_t *opt = mem_opt_init();
    const std::vector<mem_alnreg_t> z = settled_z(opt, 4);
    const bwa_tests::TempDir dir("settled_ix_death");
    const std::string err = dir.path() + "/child.err";
    const int status = bwa_tests::run_in_child([&] {
        RescueList a(z, true, 0), b(z, true, 0);
        hold_index(opt, a, 5000);
        hold_index(opt, b, 7000);   // aborts in the build
    }, err.c_str());
    CHECK(WIFSIGNALED(status));
    CHECK(WTERMSIG(status) == SIGABRT);
    FILE *f = fopen(err.c_str(), "r");
    REQUIRE(f != nullptr);
    char buf[512] = {0};
    const size_t got = fread(buf, 1, sizeof buf - 1, f);
    fclose(f);
    CHECK(std::string(buf, got).find("still holds this thread's settled-list index") != std::string::npos);
    free(opt);
}

TEST_CASE("the settled-list index merges its appended tail and answers from the merged entries"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // The index (index_min 0: built at the second check, from the list as it then stands)
    // keeps later appends in an unsorted tail and merges the tail into its sorted part once
    // it holds 17. Twenty appends, one orientation each, run that merge with appends left in
    // the tail after it; then a hit redundant with an append that went through the merge, and
    // one redundant with an append still in the tail, must each be refused, as the scanning
    // list refuses them, and both lists must finish as the reference does. An index that lost
    // the merged entries, or the tail, would append the redundant hit instead. The appends come
    // in descending re, so the build and the merge must each sort what they add; at 2^39 an re
    // no longer fits a packed word, and the spans themselves are sorted.
    mem_opt_t *opt = mem_opt_init();
    for (const int64_t off : {INT64_C(0), INT64_C(1) << 39})
    for (const int probe : {0, 1, 19}) {
        CAPTURE(off); CAPTURE(probe);
        std::vector<mem_alnreg_t> z = settled_z(opt, 40);   // rb 1000 + 40000 i, score 100 - 10 i
        for (mem_alnreg_t &q : z) { q.rb += off; q.re += off; }
        RescueList ixd(z, true, 0), scan(z, true, INT_MAX);
        REQUIRE(ixd.dedup(opt) == 1);
        REQUIRE(scan.dedup(opt) == 1);
        std::vector<mem_alnreg_t> hits;
        for (int i = 0; i < 20; ++i) {   // between the settled records, never overlapping them
            const int64_t rb = off + 20000 + 40000 * (19 - i);
            hits.push_back(reg(rb, rb + 100, 0, 100, 60 - i, 0));
        }
        for (const mem_alnreg_t &b : hits) {
            REQUIRE(ixd.insert(opt, b) == 2);
            REQUIRE(scan.insert(opt, b) == 2);
            ixd.dedup(opt);
            scan.dedup(opt);
        }
        CHECK(ixd.ds.ix != nullptr);
        CHECK(ixd.ds.pending == 20);
        // hits[0] was in the list the index was built from; hits[1] is its first tail entry, so
        // it went through the merge; hits[19] arrived after it and is still in the tail.
        const mem_alnreg_t &src = hits[static_cast<size_t>(probe)];
        const mem_alnreg_t dup = reg(src.rb + 1, src.re + 1, 0, 100, src.score - 1, 0);
        CHECK(scan.insert(opt, dup) == 1);
        CHECK(ixd.insert(opt, dup) == 1);
        scan.dedup(opt);
        ixd.dedup(opt);
        const std::vector<mem_alnreg_t> f_scan = scan.finish(), f_ixd = ixd.finish();
        CHECK(same_but_rank(f_scan, scan.ref));
        CHECK(same_but_rank(f_ixd, ixd.ref));
        CHECK(f_ixd.size() == z.size() + hits.size());
    }
    free(opt);
}

TEST_CASE("mem_rescue_settle_order puts pending records in by-score order with one merge"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // A sorted prefix with distinct keys plus pending records in random order, keys distinct
    // from it and from each other: the result is the sorted whole, prefix records and pending
    // ones alike, including runs at the front, between, and at the end.
    Rng rng(0x5e7700ddULL);
    for (int t = 0; t < 3000; ++t) {
        std::set<std::vector<int64_t>> keys;
        std::vector<mem_alnreg_t> all;
        const int n = rng.in(0, 40), p = n == 0 ? 0 : rng.in(0, n);
        while (static_cast<int>(all.size()) < n) {
            mem_alnreg_t r = reg(rng.in(0, 20) * 100, rng.in(0, 20) * 100 + 50, rng.in(0, 3), 140, rng.in(1, 6),
                                 rng.in(0, 1));
            r.seedcov = static_cast<int>(all.size());   // identity, so a misplaced record shows
            if (keys.insert({r.score, r.rb, r.qb}).second) all.push_back(r);
        }
        std::vector<mem_alnreg_t> prefix(all.begin(), all.begin() + (n - p)), pend(all.begin() + (n - p), all.end());
        std::sort(prefix.begin(), prefix.end(),
                  [](const mem_alnreg_t &x, const mem_alnreg_t &y) { return mem_alnreg_score_lt(&x, &y); });
        std::vector<mem_alnreg_t> a(prefix);
        a.insert(a.end(), pend.begin(), pend.end());
        std::vector<mem_alnreg_t> e(all);
        std::sort(e.begin(), e.end(),
                  [](const mem_alnreg_t &x, const mem_alnreg_t &y) { return mem_alnreg_score_lt(&x, &y); });
        mem_rescue_settle_order(static_cast<int>(a.size()), a.data(), p);
        REQUIRE(same_records(a, e));
    }
}

TEST_CASE("each fast-sort order agrees with the comparator it stands in for"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Fields drawn from tiny ranges so every equal-prefix branch of the orders is
    // taken, plus extremes: the full int range of score (the primary keys map
    // it to an unsigned descending key) and every value of the signed 2-bit
    // is_alt field.
    Rng rng(0x9e370040ULL);
    const int64_t rbs[] = {0, 1, 2, INT64_MAX, INT64_MIN};
    const uint64_t hashes[] = {0, 1, 2, UINT64_MAX};   // the hash rides beside the region
    const int scores[] = {INT_MIN, INT_MIN + 1, -2, -1, 0, 1, INT_MAX - 1, INT_MAX};
    int n = 0;
    for (int t = 0; t < 20000; ++t) {
        mem_alnreg_t a, b;
        memset(&a, 0, sizeof a); memset(&b, 0, sizeof b);
        a.score = scores[rng.next() % 8];     b.score = scores[rng.next() % 8];
        a.is_alt = (int)(rng.next() % 4) - 2; b.is_alt = (int)(rng.next() % 4) - 2;
        const uint64_t ha = hashes[rng.next() % 4], hb = hashes[rng.next() % 4];
        a.rb = rbs[rng.next() % 5];           b.rb = rbs[rng.next() % 5];
        a.qb = (int)(rng.next() % 3);         b.qb = (int)(rng.next() % 3);
        CHECK(bwamem3_sort_orders_agree(&a, &b, ha, hb));
        ++n;
    }
    CHECK(n == 20000);
}

TEST_CASE("the by-score sorts keep the pair order when an rb cannot be packed into a word"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // Both by-score permutation sorts order packed 64-bit words when the call's
    // field ranges fit, else packed 128-bit words (score, rb + 2^39, qb, index),
    // which need -2^39 <= rb < 2^39. Any other call goes to the pair sort with the
    // same array out; values just inside, and the full range of score and qb, must
    // sort right. Ties are forced (equal (score, rb, qb), a distinct seedcov) so
    // the fallback runs too.
    const int64_t B = INT64_C(1) << 39;
    const int64_t bad[] = {B, B + 37, INT64_MAX, -B - 1, INT64_MIN};
    const int64_t edge[] = {-B, B - 1, -1, 0};
    const int qbs[] = {INT_MIN, INT_MIN + 1, -1, 0, 1, INT_MAX - 1, INT_MAX};
    const int scores[] = {INT_MIN, -1, 0, 1, INT_MAX};
    Rng rng(0x9e370090ULL);
    bool saw_tie = false;
    for (int t = 0; t < 160; ++t) {
        std::vector<mem_alnreg_t> a = random_regs(rng, 9 + t, 4);
        for (size_t i = 0; i < a.size(); ++i) {
            if (rng.in(0, 3) == 0) a[i].qb = qbs[rng.in(0, 6)];
            if (rng.in(0, 3) == 0) a[i].score = scores[rng.in(0, 4)];
            if (rng.in(0, 5) == 0) a[i].rb = edge[rng.in(0, 3)];
        }
        if (t % 2) a[static_cast<size_t>(rng.in(0, static_cast<int>(a.size()) - 1))].rb = bad[t % 5];
        if (t % 3 == 0)
            for (size_t i = 1; i < a.size(); i += 4) { a[i] = a[i - 1]; a[i].seedcov = a[i - 1].seedcov + 1; }
        CHECK(agrees(a, bwamem3_dedup_perm_sort_by_score, bwamem3_dedup_sort_by_score_exact,
                     tied_by_score, &saw_tie));
        CHECK(incr_agrees(a, &saw_tie));
        CHECK(incr_agrees_scattered(rng, a, &saw_tie));
    }
    CHECK(saw_tie);
    // The incremental sort counts only the calls it runs itself: an rb that fits
    // neither word (outside the 128-bit word's range, and so far from the others
    // that the 64-bit word's rb field alone needs 63 bits) hands the call to the
    // permutation sort.
    bwamem3_dedup_incr_stats(NULL, NULL, NULL, NULL, 1);
    std::vector<mem_alnreg_t> ok = random_regs(rng, 40, 0), out = ok;
    out[7].rb = INT64_MAX;
    bool unused = false;
    CHECK(incr_agrees(ok, &unused));
    CHECK(incr_agrees(out, &unused));
    unsigned long calls = 0;
    bwamem3_dedup_incr_stats(&calls, NULL, NULL, NULL, 1);
    CHECK(calls == 1);
}

TEST_CASE("the 64-bit by-score words sort right at every field width, up to and past 63 bits"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // The 64-bit word stores score, rb and qb as offsets from the call's extreme
    // values in just the bits each range needs, plus the index. Pin each range to
    // an exact width (both ends drawn), at total widths around the 63-bit limit,
    // so calls on both sides of it run; bases sit anywhere in the field's type,
    // negative included. Every call must give the exact sort's array.
    Rng rng(0x9e3700b0ULL);
    bool saw_tie = false;
    long fits_63 = 0;
    for (int t = 0; t < 3000; ++t) {
        const int n = rng.in(9, 70);
        int wi = 0;
        while ((1 << wi) < n) ++wi;                       // bits for the index n - 1
        const int total = rng.in(58, 66);                // around the 63-bit limit
        int ws = rng.in(0, 32), wq = rng.in(0, 32);
        if (ws + wq + wi > total) { ws = (total - wi) / 2; wq = total - wi - ws; }
        if (ws > 32) ws = 32;
        if (wq > 32) wq = 32;
        int wr = total - wi - ws - wq;
        if (wr < 0) wr = 0;
        if (wr > 63) wr = 63;
        if (ws + wq + wr + wi <= 63) ++fits_63;
        // A field of width w spans [base, base + 2^w - 1] (width 0: one value),
        // with the base drawn so the span fits the field's type.
        auto span = [](int w) { return w == 0 ? UINT64_C(0) : (UINT64_C(1) << w) - 1; };
        auto r64 = [&rng]() { return rng.next() << 11 ^ rng.next(); };
        auto below = [&r64](uint64_t m) { return m == 0 ? r64() : r64() % m; };   // [0, m), m == 0 for 2^64
        const uint64_t ss = span(ws), sq = span(wq), sr = span(wr);
        const int64_t sbase = INT_MIN + static_cast<int64_t>(below((UINT64_C(1) << 32) - ss));
        const int64_t qbase = INT_MIN + static_cast<int64_t>(below((UINT64_C(1) << 32) - sq));
        const uint64_t rbase = static_cast<uint64_t>(INT64_MIN) + below(0 - sr);
        std::vector<mem_alnreg_t> a = random_regs(rng, n, 0);
        for (int i = 0; i < n; ++i) {
            // Records 1, 2 and 3 take the top of the score, qb and rb spans, so
            // each range is exactly its width.
            const uint64_t ds = i == 1 ? ss : i == 0 ? 0 : below(ss + 1);
            const uint64_t dq = i == 2 ? sq : i == 0 ? 0 : below(sq + 1);
            const uint64_t dr = i == 3 ? sr : i == 0 ? 0 : below(sr + 1);
            mem_alnreg_t &r = a[static_cast<size_t>(i)];
            r.score = static_cast<int>(sbase + static_cast<int64_t>(ds));
            r.qb = static_cast<int>(qbase + static_cast<int64_t>(dq));
            r.rb = static_cast<int64_t>(rbase + dr);
        }
        for (int i = n - 1; i > 0; --i) std::swap(a[static_cast<size_t>(i)], a[static_cast<size_t>(rng.in(0, i))]);
        if (t % 3 == 0)
            for (size_t i = 1; i < a.size(); i += 5) { a[i] = a[i - 1]; a[i].seedcov = a[i - 1].seedcov + 1; }
        CHECK(agrees(a, bwamem3_dedup_perm_sort_by_score, bwamem3_dedup_sort_by_score_exact,
                     tied_by_score, &saw_tie));
        CHECK(incr_agrees(a, &saw_tie));
        CHECK(incr_agrees_scattered(rng, a, &saw_tie));
    }
    CHECK(saw_tie);
    CHECK(fits_63 > 500);
    CHECK(fits_63 < 2500);
}

TEST_CASE("the packed by-score words order as the comparator over the full score and qb range"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    Rng rng(0x9e3700a0ULL);
    const int64_t B = INT64_C(1) << 39;
    const int64_t rbs[] = {-B, -B + 1, -1, 0, 1, B - 2, B - 1};
    const int qbs[] = {INT_MIN, INT_MIN + 1, -1, 0, 1, INT_MAX - 1, INT_MAX};
    const int scores[] = {INT_MIN, INT_MIN + 1, -1, 0, 1, INT_MAX - 1, INT_MAX};
    for (int t = 0; t < 20000; ++t) {
        mem_alnreg_t a, b;
        memset(&a, 0, sizeof a); memset(&b, 0, sizeof b);
        a.score = scores[rng.next() % 7]; b.score = scores[rng.next() % 7];
        a.rb = rbs[rng.next() % 7];       b.rb = rbs[rng.next() % 7];
        a.qb = qbs[rng.next() % 7];       b.qb = qbs[rng.next() % 7];
        CHECK(bwamem3_sort_orders_agree(&a, &b, 0, 1));
    }
}

// ---------------------------------------------------------------------------
// The whole pass against a reference built from the exact sorts, merges on
// ---------------------------------------------------------------------------
//
// mem_sort_dedup_patch's sorts are checked one by one above. This drives the
// whole pass with a real reference and query, so the window pass's colinear
// merge (mem_patch_reg, bns != NULL) runs, against the pass written plainly:
// klib introsort by `re`, the window pass, compaction, ranks, klib introsort by
// score. Inputs mix pieces of one gapped alignment (mergeable), copies sharing an
// end (`re` ties), near-copies (redundant) and unrelated loci.

extern int mem_patch_reg(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                         uint8_t *query, const mem_alnreg_t *a, const mem_alnreg_t *b,
                         int *_w, const int8_t *mat);

namespace {

// The pass as bwa-mem2 runs it, record for record (the window pass is the one
// in src/bwamem.cpp; only the sorts differ in how they are run).
int ref_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                         uint8_t *query, int n, mem_alnreg_t *a, bool *saw_re_tie) {
    if (n <= 1) return n;
    bwamem3_dedup_sort_by_re_exact(n, a);
    for (int i = 1; i < n; ++i) if (a[i].re == a[i - 1].re) *saw_re_tie = true;
    for (int i = 0; i < n; ++i) a[i].n_comp = 1;
    for (int i = 1; i < n; ++i) {
        mem_alnreg_t *p = &a[i];
        if (p->rid != a[i - 1].rid || p->rb >= a[i - 1].re + opt->max_chain_gap) continue;
        for (int j = i - 1; j >= 0 && p->rid == a[j].rid && p->rb < a[j].re + opt->max_chain_gap; --j) {
            mem_alnreg_t *q = &a[j];
            int score, w;
            if (q->qe == q->qb) continue;
            const int64_t or_ = q->re - p->rb;
            const int64_t oq = q->qb < p->qb ? q->qe - p->qb : p->qe - q->qb;
            const int64_t mr = std::min(q->re - q->rb, p->re - p->rb);
            const int64_t mq = std::min(q->qe - q->qb, p->qe - p->qb);
            if (mem_overlap_redundant(opt, or_, mr) && mem_overlap_redundant(opt, oq, mq)) {
                if (p->score < q->score) { p->qe = p->qb; break; }
                else q->qe = q->qb;
            } else if (q->rb < p->rb &&
                       (score = mem_patch_reg(opt, bns, pac, query, q, p, &w, opt->mat)) > 0) {
                mem_alnreg_add_comp(p, q);
                p->seedcov = std::max(p->seedcov, q->seedcov);
                p->sub = std::max(p->sub, q->sub);
                p->csub = std::max(p->csub, q->csub);
                p->qb = q->qb, p->rb = q->rb;
                p->truesc = p->score = score;
                p->w = w;
                q->qb = q->qe;
            }
        }
    }
    int m = 0;
    for (int i = 0; i < n; ++i)
        if (a[i].qe > a[i].qb) a[m++] = a[i];
    for (int i = 0; i < m; ++i) a[i].dedup_re_rank = i + 1;
    bwamem3_dedup_sort_by_score_exact(m, a);
    return m;
}

}  // namespace

TEST_CASE("mem_sort_dedup_patch with merges on matches the plain pass built from the exact sorts"
          * doctest::test_suite("unit/alnreg_sort_dedup")) {
    // A random 6 kb forward strand. The read is ref[2000, 2100) + ref[2103, 2203):
    // one alignment with a 3 bp deletion at query 100, so pieces from either side
    // are colinear and mem_patch_reg merges them (score 200 - 9 vs 200 predicted).
    const int64_t L = 6000;
    Rng rng(0x9e370080ULL);
    std::vector<uint8_t> ref((size_t)L), pac((size_t)(L + 3) / 4, 0);
    for (int64_t i = 0; i < L; ++i) {
        ref[(size_t)i] = (uint8_t)(rng.next() & 3);
        pac[(size_t)(i >> 2)] |= (uint8_t)(ref[(size_t)i] << ((~i & 3) << 1));
    }
    std::vector<uint8_t> query;
    for (int64_t i = 2000; i < 2100; ++i) query.push_back(ref[(size_t)i]);
    for (int64_t i = 2103; i < 2203; ++i) query.push_back(ref[(size_t)i]);
    bntseq_t bns;
    memset(&bns, 0, sizeof bns);
    bns.l_pac = L;
    mem_opt_t *opt = mem_opt_init();

    // A piece of the true alignment: query [qb, qe) on one side of the deletion.
    auto piece = [&](int qb, int qe) {
        const int64_t off = qb < 100 ? 2000 : 2003;
        return reg(off + qb, off + qe, qb, qe, qe - qb);
    };
    int merged = 0, trials_with_tie = 0;
    for (int t = 0; t < 400; ++t) {
        std::vector<mem_alnreg_t> in;
        const int n = 2 + t % 40;
        bool tie = false;
        while ((int)in.size() < n) {
            const int kind = rng.in(0, 5);
            if (kind <= 1) {   // a piece left or right of the deletion
                const int left = rng.in(0, 1);
                const int lo = left ? 0 : 100, hi = left ? 100 : 200;
                const int qb = rng.in(lo, hi - 30), qe = rng.in(qb + 20, hi);
                in.push_back(piece(qb, qe));
            } else if (kind == 2 && !in.empty()) {   // shares an end with an earlier record
                mem_alnreg_t b = in[(size_t)rng.in(0, (int)in.size() - 1)];
                const int cut = rng.in(1, 15);
                if (b.qe - b.qb > cut + 5) { b.qb += cut; b.rb += cut; b.score -= cut; }
                b.score += rng.in(-2, 2);
                in.push_back(b);
            } else if (kind == 3 && !in.empty()) {   // near-copy: redundant with it
                mem_alnreg_t b = in[(size_t)rng.in(0, (int)in.size() - 1)];
                b.score = rng.in(5, 120);
                in.push_back(b);
            } else {   // an unrelated locus, sometimes overlapping another one
                const int64_t rb = rng.in(0, 3) ? 3000 + 37 * rng.in(0, 60) : 2000 + rng.in(0, 150);
                const int len = rng.in(20, 120), qb = rng.in(0, 200 - len);
                in.push_back(reg(rb, rb + len, qb, qb + len, rng.in(5, 120)));
            }
            in.back().seedcov = rng.in(0, 1000);   // tells copies apart byte-wise
        }
        std::vector<mem_alnreg_t> got(in), want(in);
        std::vector<uint8_t> q1(query), q2(query);
        const int ng = mem_sort_dedup_patch(opt, &bns, pac.data(), q1.data(), (int)got.size(),
                                            got.data(), NULL);
        const int nw = ref_sort_dedup_patch(opt, &bns, pac.data(), q2.data(), (int)want.size(),
                                            want.data(), &tie);
        REQUIRE(ng == nw);
        got.resize((size_t)ng);
        want.resize((size_t)nw);
        CHECK(same_records(got, want));
        for (int i = 0; i < nw; ++i) merged += want[(size_t)i].n_comp > 1;
        trials_with_tie += tie;
    }
    CHECK(merged > 0);           // the patch branch really ran
    CHECK(trials_with_tie > 0);  // and equal-`re` ties reached the window pass
    free(opt);
}
