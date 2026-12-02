// test/integration/test_rescue_list_steps.cpp — the mate-rescue list steps'
// random-sequence sweep.
//
// mem_rescue_list_insert / _dedup / _finish (src/bwamem.cpp) append a rescued
// region to a settled mate list without a dedup where that is provably exact,
// and must leave the list byte-identical to inserting every hit by score and
// running mem_sort_dedup_patch after every orientation. The sweep below drives
// thousands of random rescue sequences through both, scanning and through the
// index, and requires every decision kind to occur; with the window pass's
// rids_nest_out report removed it fails byte-identity. It runs here rather than
// beside the list steps' targeted unit cases (test/unit/test_alnreg_sort_dedup.cpp)
// because it takes about 0.13 s on Apple silicon, past the ~100 ms unit budget,
// and fewer sequences would thin its non-vacuity floors. The fixtures are
// generated in memory (test/unit/alnreg_rescue_fixture.h).

#include <algorithm>
#include <climits>
#include <vector>

#include "doctest/doctest.h"
#include "bwamem.h"
#include "../unit/alnreg_rescue_fixture.h"

// src/bwamem.cpp: the incremental `re` sort's counters (calls, budget
// exhaustions, tie fallbacks, rank rejections, moves; reset when the last
// argument is nonzero).
extern void bwamem3_dedup_incr_re_stats(unsigned long *calls, unsigned long *budget_exhausted,
                                        unsigned long *tie_fallback, unsigned long *rank_rejected,
                                        unsigned long *moves, int reset);

TEST_CASE("the mate-rescue list steps are byte-identical to inserting by score and deduping every orientation"
          * doctest::test_suite("integration/alnreg_sort_dedup")) {
    // Drive the production steps (mem_rescue_list_insert / _dedup / _finish) through
    // random rescue sequences, three ways: without state (the BWA3_RESCUE_DEDUP_SKIP=0
    // path), with state scanning, and with state through the index from the second check.
    // Each round is one orientation that ran: maybe a hit, then the dedup. After every
    // round the list, its appended hits placed, must equal the reference apart from
    // dedup_re_rank (a skipped pass does not restamp it either), the two stateful lists
    // must take the same decisions, and after finish all three must agree. 200 sequences per
    // config keep every non-vacuity floor below with margin, at about a third of the cost of 600.
    Rng rng(0x5e771ed1ULL);
    // An append leaves dedup_re_rank unstamped on the new records, a hint the next pass's
    // incremental re sort must validate and accept: count its calls and rejections.
    bwamem3_dedup_incr_re_stats(NULL, NULL, NULL, NULL, NULL, 1);
    unsigned long appended = 0, refused = 0, unchecked = 0, skipped = 0, ran = 0;
    unsigned long settled_on_tied_re = 0, appended_by_kind[12] = {0}, refused_by_kind[12] = {0};
    unsigned long appended_with_pending = 0, max_pending = 0;
    // Configs: both dedup sorts at the default mask level; then the options where the
    // settled-insert argument does not hold and every hit must take the full pass
    // (rescue_settled_opts_ok): a negative mask level, a negative -G (which fastmap takes
    // unchecked) and a mask level of 1.
    for (int cfg = 0; cfg < 5; ++cfg) {
        mem_opt_t *opt = mem_opt_init();
        opt->alnreg_sort_fast = cfg == 1;
        if (cfg == 2) { opt->mask_level_redun = -40.0f; opt->max_chain_gap = 3000; }
        if (cfg == 3) opt->max_chain_gap = -30;
        if (cfg == 4) opt->mask_level_redun = 1.0f;
        for (int t = 0; t < 200; ++t) {
            std::vector<mem_alnreg_t> init;
            const int n0 = rng.in(0, t % 3 == 0 ? 120 : 30);
            for (int i = 0; i < n0; ++i) init.push_back(rescue_like(rng, init));
            RescueList none(init, false, INT_MAX), scan(init, true, INT_MAX), ixd(init, true, 0);
            for (int round = 0; round < 30; ++round) {
                CAPTURE(cfg); CAPTURE(t); CAPTURE(round);
                if (round == 0 || rng.in(0, 3) != 0) {
                    int kind = 0;
                    const mem_alnreg_t b = rescue_like(rng, scan.ref, &kind);
                    none.insert(opt, b);
                    const int pending = scan.ds.pending;
                    const int how = scan.insert(opt, b);
                    REQUIRE(ixd.insert(opt, b) == how);
                    if (how == 2) {
                        ++appended; ++appended_by_kind[kind];
                        appended_with_pending += pending > 0;
                        CHECK(cfg < 2);
                    } else if (how == 1) { ++refused; ++refused_by_kind[kind]; }
                    else ++unchecked;
                    max_pending = std::max(max_pending, static_cast<unsigned long>(scan.ds.pending));
                }
                CHECK(none.dedup(opt) == 1);
                const int r = scan.dedup(opt);
                REQUIRE(ixd.dedup(opt) == r);
                if (r) ++ran; else ++skipped;
                if (r && scan.ds.settled) {
                    // A list settled although it holds a tied re (no fixed-point report).
                    std::vector<int64_t> res;
                    for (const mem_alnreg_t &x : scan.ref) res.push_back(x.re);
                    std::sort(res.begin(), res.end());
                    settled_on_tied_re += std::adjacent_find(res.begin(), res.end()) != res.end();
                }
                REQUIRE(same_records(none.placed(), none.ref));
                REQUIRE(same_but_rank(scan.placed(), scan.ref));
                REQUIRE(same_but_rank(ixd.placed(), ixd.ref));
                REQUIRE(ixd.ds.pending == scan.ds.pending);
            }
            const std::vector<mem_alnreg_t> f0 = none.finish(), f1 = scan.finish(), f2 = ixd.finish();
            REQUIRE(same_records(f0, none.ref));
            REQUIRE(same_but_rank(f1, f0));
            REQUIRE(same_but_rank(f2, f0));
            REQUIRE(scan.ds.pending == 0);
            REQUIRE(scan.ds.ix == nullptr);
            REQUIRE(ixd.ds.ix == nullptr);
        }
        free(opt);
    }
    unsigned long re_calls = 0, re_rejected = 0;
    bwamem3_dedup_incr_re_stats(&re_calls, NULL, NULL, &re_rejected, NULL, 1);
    MESSAGE("appended=" << appended << " refused=" << refused << " unchecked=" << unchecked << " ran=" << ran
            << " skipped=" << skipped << " settled_on_tied_re=" << settled_on_tied_re
            << " appended_with_pending=" << appended_with_pending << " max_pending=" << max_pending
            << " re_calls=" << re_calls << " re_rejected=" << re_rejected
            << " kinds appended/refused 7:" << appended_by_kind[7] << "/" << refused_by_kind[7]
            << " 8:" << appended_by_kind[8] << "/" << refused_by_kind[8]
            << " 9:" << appended_by_kind[9] << "/" << refused_by_kind[9]
            << " 10:" << appended_by_kind[10] << "/" << refused_by_kind[10]
            << " 11:" << appended_by_kind[11] << "/" << refused_by_kind[11]);
    // The incremental re sort ran on these lists and never rejected the rank hint an append
    // leaves (a rejection is a silent fall back to input order: perf only, so only this sees it).
    CHECK(re_calls > 0);
    CHECK(re_rejected == 0);
    // Non-vacuity: both decisions, both dedup outcomes, lists that settle with a tied re,
    // runs of appends, and each kind of near-copy seen on the side it must take.
    CHECK(appended > 2000);
    CHECK(refused > 500);
    CHECK(unchecked > 500);
    CHECK(skipped > 2000);
    CHECK(ran > 2000);
    CHECK(settled_on_tied_re > 50);
    CHECK(appended_with_pending > 500);
    CHECK(max_pending >= 8);
    CHECK(appended_by_kind[7] == 0);    // a near-copy is redundant: always the full pass
    CHECK(refused_by_kind[7] > 50);
    CHECK(appended_by_kind[10] == 0);   // so is an exact duplicate
    CHECK(refused_by_kind[10] > 50);
    CHECK(appended_by_kind[9] == 0);    // a (score, rb, qb) copy overlaps its source on another rid
    CHECK(refused_by_kind[9] > 50);
    CHECK(appended_by_kind[8] > 50);    // a tied re that is not redundant is appended
    CHECK(appended_by_kind[11] > 50);   // and so is an overlapping hit that is not redundant
}
