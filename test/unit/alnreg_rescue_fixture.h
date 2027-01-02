// test/unit/alnreg_rescue_fixture.h — shared helpers for the region-dedup tests.
//
// The record builder, the deterministic LCG, the byte-identity comparisons and
// the mate-rescue list driver (RescueList: the production list steps next to
// the insert-by-score-then-dedup reference), shared by
// test/unit/test_alnreg_sort_dedup.cpp and
// test/integration/test_rescue_list_steps.cpp, which holds the list steps'
// random-sequence sweep (too slow for the unit budget). Everything is in an
// unnamed namespace, so each including translation unit gets its own copy.
#ifndef BWA_TEST_ALNREG_RESCUE_FIXTURE_H
#define BWA_TEST_ALNREG_RESCUE_FIXTURE_H

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "bwamem.h"

// Defined in src/bwamem.cpp. `mat` defaults to NULL there via a declaration in
// src/bwamem_pair.cpp; spell it out here so this TU introduces no new default.
extern int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                                const uint8_t *pac, uint8_t *query, int n,
                                mem_alnreg_t *a, const int8_t *mat);

namespace {

// Build the subset of mem_alnreg_t fields mem_sort_dedup_patch reads: the
// [rb,re) / [qb,qe) spans, rid and score. Everything else is zeroed.
mem_alnreg_t reg(int64_t rb, int64_t re, int qb, int qe, int score, int rid = 0) {
    mem_alnreg_t a;
    memset(&a, 0, sizeof(a));
    a.rb = rb; a.re = re;
    a.qb = qb; a.qe = qe;
    a.rid = rid;
    a.score = a.truesc = score;
    a.meth_hypothesis = a.meth_strand_hyp = -1;
    return a;
}

// Deterministic 64-bit LCG. std::rand would make the fixtures platform-defined.
struct Rng {
    uint64_t s;  // LCG state; seeded per test so every fixture is reproducible.
    explicit Rng(uint64_t seed) : s(seed) {}
    // Advances the state and returns the high bits, whose period is the long one.
    uint64_t next() { s = s * 6364136223846793005ULL + 1442695040888963407ULL; return s >> 11; }
    // A draw from the inclusive range [lo, hi]; the modulo bias is irrelevant here.
    int in(int lo, int hi) { return lo + static_cast<int>(next() % static_cast<uint64_t>(hi - lo + 1)); }
};

// Byte-identity over the whole record, not just the sort key: the fast path has
// to reproduce introsort's *permutation*, so two arrays that merely compare equal
// under the comparator are not good enough.
bool same_records(const std::vector<mem_alnreg_t> &x, const std::vector<mem_alnreg_t> &y) {
    if (x.size() != y.size()) return false;
    for (size_t i = 0; i < x.size(); ++i)
        if (memcmp(&x[i], &y[i], sizeof(mem_alnreg_t)) != 0) return false;
    return true;
}

// One mate-rescue-like record: usually a fresh random locus (a few clusters, so
// windows hold several records, the cluster naming the rid except now and then:
// real regions never share coordinates across rids, but the check against it
// must be exercised too), sometimes
// a variant of an existing record: a near-copy (redundant with it), a copy of its
// `re` with a disjoint query span (not redundant, `re` tied), a copy of its
// (score, rb, qb) key moved to the other rid, an exact duplicate, or a copy
// shifted along the reference that overlaps it without being redundant.
// `kind_out`, if non-NULL, gets which (0: fresh; 7..11 as below).
mem_alnreg_t rescue_like(Rng &rng, const std::vector<mem_alnreg_t> &have, int *kind_out = nullptr) {
    int kind = have.empty() ? 0 : rng.in(0, 11);
    if (kind == 9 && rng.in(0, 3) != 0) kind = 0;   // rarer: it leaves the list unsettled
    if (kind_out) *kind_out = kind >= 7 ? kind : 0;
    if (kind >= 7) {
        mem_alnreg_t b = have[static_cast<size_t>(rng.in(0, static_cast<int>(have.size()) - 1))];
        b.n_comp = 0;
        b.dedup_re_rank = 0;
        if (kind == 7) { b.rb += rng.in(0, 3); b.qb += rng.in(0, 2); b.score = rng.in(1, 12); }  // redundant
        else if (kind == 8) { b.rb -= rng.in(1, 40); b.qb = b.qe + 1; b.qe = b.qb + rng.in(1, 20); b.score = rng.in(1, 12); }  // same re
        else if (kind == 9) { b.rid ^= 1; b.re += rng.in(1, 40); b.qe = b.qb + rng.in(1, 20); }   // same (score, rb, qb)
        else if (kind == 10) { /* exact duplicate */ }
        else {   // overlapping on the reference by a few bases, query disjoint: not redundant
            const int64_t len = b.re - b.rb;
            b.rb = b.re - 5;
            b.re = b.rb + len;
            b.qb = b.qe < 150 ? b.qe : 0;
            b.qe = b.qb + 1 + rng.in(0, 20);
            b.score = rng.in(1, 12);
        }
        return b;
    }
    const int len = rng.in(20, 150);
    const int qb = rng.in(0, 150 - len);
    const int cluster = rng.in(0, 3);
    const int64_t end = 1000 + 20000 * cluster + rng.in(0, 3000);
    // The cluster names the rid, as a contig would, except now and then.
    return reg(end - len, end, qb, qb + len, rng.in(1, 12), rng.in(0, 299) == 0 ? rng.in(0, 1) : cluster & 1);
}

// Where mem_matesw_batch_post's insertion puts `b` (the shared helper).
int rescue_insert_pos(const std::vector<mem_alnreg_t> &a, const mem_alnreg_t &b) {
    return mem_rescue_insert_pos(a.data(), static_cast<int>(a.size()), b.score);
}

// Every field but dedup_re_rank, which an append leaves unstamped (perf-only).
bool same_but_rank(const std::vector<mem_alnreg_t> &x, const std::vector<mem_alnreg_t> &y) {
    if (x.size() != y.size()) return false;
    for (size_t i = 0; i < x.size(); ++i) {
        mem_alnreg_t p = x[i], q = y[i];
        p.dedup_re_rank = q.dedup_re_rank = 0;
        if (memcmp(&p, &q, sizeof(mem_alnreg_t)) != 0) return false;
    }
    return true;
}

// A mate list as mem_matesw_batch_post holds it (a malloc'd kvec), driven through the
// production steps, next to the reference: every hit inserted at mem_rescue_insert_pos
// and mem_sort_dedup_patch after every orientation.
struct RescueList {
    mem_alnreg_v v;
    mem_rescue_dedup_state_t ds;
    bool with_state;
    int index_min;
    std::vector<mem_alnreg_t> ref;
    RescueList(const std::vector<mem_alnreg_t> &init, bool state, int index_min_regs)
        : with_state(state), index_min(index_min_regs), ref(init) {
        v.n = v.m = init.size();
        v.capped = NULL;
        v.a = static_cast<mem_alnreg_t *>(malloc(sizeof(mem_alnreg_t) * (init.size() + 1)));
        if (!init.empty()) memcpy(v.a, init.data(), sizeof(mem_alnreg_t) * init.size());
        const mem_rescue_dedup_state_t s0 = MEM_RESCUE_DEDUP_STATE_INIT;
        ds = s0;
    }
    // Finish a list a failed REQUIRE left mid-way: it may hold the thread's settled-list index,
    // which the next list's build would find still held.
    ~RescueList() {
        if (with_state) mem_rescue_list_finish(&v, &ds);
        free(v.a);
    }
    RescueList(const RescueList &) = delete;
    RescueList &operator=(const RescueList &) = delete;
    mem_rescue_dedup_state_t *state() { return with_state ? &ds : nullptr; }
    int insert(const mem_opt_t *opt, const mem_alnreg_t &b) {
        ref.insert(ref.begin() + rescue_insert_pos(ref, b), b);
        return mem_rescue_list_insert(opt, &v, &b, state(), index_min);
    }
    int dedup(const mem_opt_t *opt) {
        ref.resize(static_cast<size_t>(mem_sort_dedup_patch(opt, NULL, NULL, NULL, static_cast<int>(ref.size()),
                                                            ref.data(), NULL)));
        return mem_rescue_list_dedup(opt, &v, state());
    }
    // The list as the reader would see it: pending hits placed (on a copy).
    std::vector<mem_alnreg_t> placed() const {
        std::vector<mem_alnreg_t> c(v.a, v.a + v.n);
        mem_rescue_settle_order(static_cast<int>(c.size()), c.data(), with_state ? ds.pending : 0);
        return c;
    }
    std::vector<mem_alnreg_t> finish() {
        mem_rescue_list_finish(&v, state());
        return std::vector<mem_alnreg_t>(v.a, v.a + v.n);
    }
};

}  // namespace

#endif  // BWA_TEST_ALNREG_RESCUE_FIXTURE_H
