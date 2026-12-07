// test/unit/test_kt_item_layout.cpp — how a kt_for() pass is cut into work items.
//
// kt_for() hands each worker items of BATCH_SIZE reads, except about the last
// n_threads * BATCH_SIZE reads of the pass (rounded up to whole batches), which
// are cut into quarter-size items so the workers reach the end-of-pass barrier
// closer together. That is output-neutral only if the items still tile the
// pass exactly: every read in exactly one item, in order, no item larger than
// its item size (per-thread scratch is sized for one), and no item starting on an
// odd read (a read pair must never straddle two items -- the paired-end
// callbacks index pairs as seq_id >> 1).
//
// The first group checks kt_item_layout / kt_item_range directly over a grid of
// pass sizes, thread counts and batch sizes; the second drives real kt_for()
// passes and records what the callbacks were actually handed, which also covers
// the strided dispatch and the work-stealing loop. All inputs are synthetic.

#include "doctest/doctest.h"

#include "kthread.h"
#include "bwamem.h"   // worker_t
#include "macro.h"    // BATCH_SIZE
#include "rescue_env.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <thread>
#include <vector>

namespace {

struct Item { long st, ed; };

// Every item of a layout, in index order, via kt_item_range.
std::vector<Item> items_of(const kt_item_layout_t &L)
{
    std::vector<Item> out;
    for (long k = 0;; ++k) {
        int st = -1, ed = -1;
        if (!kt_item_range(&L, k, &st, &ed)) break;
        out.push_back({st, ed});
        if (out.size() > (size_t)L.n + 1) break;   // never loops forever (n_items CHECK fails)
    }
    return out;
}

// The invariants every layout must satisfy, independent of how it is computed.
void check_layout(long n, int n_threads, long batch)
{
    CAPTURE(n); CAPTURE(n_threads); CAPTURE(batch);
    kt_item_layout_t L;
    kt_item_layout(n, n_threads, batch, &L);
    const std::vector<Item> items = items_of(L);

    CHECK((long)items.size() == L.n_items);
    // Tiles [0, n): contiguous, in order, no gaps, no overlaps, nothing past n.
    // Violations are counted rather than CHECKed per item: a pass can have
    // thousands of items, and a per-item CHECK would dominate the runtime.
    long next = 0, gaps = 0, empty = 0, oversize = 0, odd_start = 0, odd_len = 0;
    for (size_t k = 0; k < items.size(); ++k) {
        const long len = items[k].ed - items[k].st;
        gaps      += items[k].st != next;
        empty     += len <= 0;
        oversize  += len > batch;                       // fits a full-batch scratch
        odd_start += items[k].st % 2 != 0;              // a pair never straddles items
        odd_len   += k + 1 < items.size() && len % 2 != 0;  // only the last may be odd
        next = items[k].ed;
    }
    CHECK(gaps == 0);
    CHECK(empty == 0);
    CHECK(oversize == 0);
    CHECK(odd_start == 0);
    CHECK(odd_len == 0);
    CHECK(next == n);

    // The head is the legacy layout exactly: item k is [k*batch, (k+1)*batch).
    long not_legacy = 0;
    for (long k = 0; k < L.n_full; ++k)
        not_legacy += items[k].st != k * batch || items[k].ed != (k + 1) * batch;
    CHECK(not_legacy == 0);
    // The finer items cover the last n_threads * batch reads (rounded up to a
    // whole batch so the head stays batch-aligned), or the whole pass if smaller.
    const long tail = (long)n_threads * batch;
    const long tail_reads = n - L.full_end;
    CHECK(L.full_end % batch == 0);
    if (n > tail) {
        CHECK(tail_reads >= tail);
        CHECK(tail_reads < tail + batch);
    } else {
        CHECK(L.full_end == 0);
    }
    long tail_oversize = 0;
    for (long k = L.n_full; k < L.n_items; ++k)
        tail_oversize += items[k].ed - items[k].st > L.tail_batch;
    CHECK(tail_oversize == 0);
}

} // namespace

TEST_CASE("kt_item_layout: items tile every pass exactly, in order, on even boundaries"
          * doctest::test_suite("unit/kt_for")) {
    const long batches[] = { 512, 1024, 16 };
    const int threads[] = { 1, 2, 3, 7, 16, 64 };
    for (long batch : batches) {
        for (int nt : threads) {
            const long t = (long)nt * batch;
            const long ns[] = { 0, 1, 2, 3, batch - 1, batch, batch + 1, batch + 2,
                                t - 2, t - 1, t, t + 1, t + 2, t + batch - 1, t + batch,
                                t + batch + 1, 3 * t + 5, 10 * t + batch / 2 + 2,
                                1000000, 1000001 };
            for (long n : ns) check_layout(n, nt, batch);
        }
    }
}

TEST_CASE("kt_item_layout: the tail is cut into quarter-batch items"
          * doctest::test_suite("unit/kt_for")) {
    // 16 threads, 1024-read batches, a 40-batch pass: the first 24 batches stay
    // whole and the last 16 become 64 items of 256 reads.
    kt_item_layout_t L;
    kt_item_layout(40 * 1024, 16, 1024, &L);
    CHECK(L.tail_batch == 256);
    CHECK(L.n_full == 24);
    CHECK(L.full_end == 24 * 1024);
    CHECK(L.n_items == 24 + 64);

    // A pass no bigger than one round is all quarter items.
    kt_item_layout(16 * 512, 16, 512, &L);
    CHECK(L.n_full == 0);
    CHECK(L.n_items == 64);

    // A ragged end: the last item is short, the rest are full quarter items.
    kt_item_layout(5000, 4, 512, &L);
    const std::vector<Item> items = items_of(L);
    REQUIRE(!items.empty());
    CHECK(items.back().ed == 5000);
    CHECK(items.back().ed - items.back().st == (5000 - L.full_end) % 128);
}

TEST_CASE("kt_item_range: indices outside the layout are rejected"
          * doctest::test_suite("unit/kt_for")) {
    kt_item_layout_t L;
    kt_item_layout(3000, 2, 512, &L);
    int st = -7, ed = -7;
    CHECK(kt_item_range(&L, L.n_items, &st, &ed) == 0);
    CHECK(kt_item_range(&L, L.n_items + 100, &st, &ed) == 0);
    CHECK(kt_item_range(&L, -1, &st, &ed) == 0);
    CHECK(st == -7);
    CHECK(ed == -7);

    kt_item_layout(0, 16, 512, &L);
    CHECK(L.n_items == 0);
    CHECK(kt_item_range(&L, 0, &st, &ed) == 0);
}

// ---- real kt_for() passes ----------------------------------------------------

namespace {

// Per read: how many items covered it. Per call: whether the item was legal.
std::vector<int> g_hits;
int g_bad_items;

void mark_item(void *data, int st, int len, int tid)
{
    worker_t *w = (worker_t *) data;
    if (st < 0 || st % 2 != 0 || len <= 0 || len > BATCH_SIZE || tid < 0 || tid >= w->nthreads
        || (size_t)st + (size_t)len > g_hits.size()) {
        __sync_fetch_and_add(&g_bad_items, 1);
        return;   // never index past g_hits
    }
    for (int i = st; i < st + len; ++i) __sync_fetch_and_add(&g_hits[i], 1);
}

} // namespace

TEST_CASE("xbatch: Zen 3 pools paired-end extension on small references only"
          * doctest::test_suite("unit/kt_for")) {
    CHECK_FALSE(mem_xbatch_zen3_one_block(1, 46709983LL));                    // chr21 pairs pool
    CHECK_FALSE(mem_xbatch_zen3_one_block(1, XBATCH_EXT_ZEN3_PE_MAX_LPAC - 1));
    CHECK(mem_xbatch_zen3_one_block(1, XBATCH_EXT_ZEN3_PE_MAX_LPAC));
    CHECK(mem_xbatch_zen3_one_block(1, 3099922541LL));                        // hg38
    CHECK(mem_xbatch_zen3_one_block(1, 0));                                   // unknown reference
    CHECK(mem_xbatch_zen3_one_block(0, 46709983LL));                          // single-end
}

TEST_CASE("kt_for: every read is handed to exactly one callback, in legal items"
          * doctest::test_suite("unit/kt_for")) {
    worker_t *w = (worker_t *) calloc(1, sizeof(worker_t));
    REQUIRE(w != NULL);
    const int threads[] = { 1, 3, 16 };
    for (int nt : threads) {
        w->nthreads = nt;
        const int ns[] = { 0, 1, 2, BATCH_SIZE, nt * BATCH_SIZE - 2, nt * BATCH_SIZE + 1,
                           7 * nt * BATCH_SIZE + 333 };
        for (int n : ns) {
            CAPTURE(nt); CAPTURE(n);
            g_hits.assign((size_t)n, 0);
            g_bad_items = 0;
            kt_for(mark_item, w, n);
            CHECK(g_bad_items == 0);
            int wrong = 0;
            for (int i = 0; i < n; ++i) wrong += g_hits[i] != 1;
            CHECK(wrong == 0);
        }
    }
    kt_pool_destroy();
    free(w);
}

// ---- kt_for_b(): items of a caller-chosen size ------------------------------

namespace {

long g_item_cap;   // the batch the pass was run with
int  g_full_items; // items of exactly g_item_cap reads
// Prefix delivery: while set, the pass's last item (when it is not also the first) waits until
// the caller has consumed an offer, so the pass stays open until at least one offer is made.
bool g_hold_last = false;
std::atomic<int> g_offers{0};
std::atomic<int> g_held{0};
std::atomic<int> g_hold_timed_out{0};

void mark_item_b(void *data, int st, int len, int tid)
{
    worker_t *w = (worker_t *) data;
    if (st < 0 || st % 2 != 0 || len <= 0 || len > g_item_cap || tid < 0 || tid >= w->nthreads
        || (size_t)st + (size_t)len > g_hits.size()) {
        __sync_fetch_and_add(&g_bad_items, 1);
        return;
    }
    if (len == g_item_cap) __sync_fetch_and_add(&g_full_items, 1);
    for (int i = st; i < st + len; ++i) __sync_fetch_and_add(&g_hits[i], 1);
    if (g_hold_last && st > 0 && (size_t)st + (size_t)len == g_hits.size()) {
        g_held++;
        const auto give_up = std::chrono::steady_clock::now() + std::chrono::seconds(10);
        while (g_offers.load() == 0) {
            if (std::chrono::steady_clock::now() > give_up) { g_hold_timed_out++; break; }
            std::this_thread::sleep_for(std::chrono::microseconds(100));
        }
    }
}

} // namespace

TEST_CASE("kt_for_b: items of several BATCH_SIZE blocks tile the pass"
          * doctest::test_suite("unit/kt_for")) {
    // Mate-rescue pooling (XBATCH_MAX in macro.h) runs the paired-end SAM pass
    // with items of up to XBATCH_MAX * BATCH_SIZE reads: every read must still be
    // handed out exactly once, no item may exceed the requested size, and a pass
    // long enough to have a head must actually use full-size items.
    worker_t *w = (worker_t *) calloc(1, sizeof(worker_t));
    REQUIRE(w != NULL);
    const int threads[] = { 1, 4 };
    const long mults[] = { 1, 3, 4, XBATCH_MAX };
    for (int nt : threads) {
        w->nthreads = nt;
        for (long m : mults) {
            g_item_cap = m * BATCH_SIZE;
            const long round = (long)nt * g_item_cap;
            const int ns[] = { 0, 2, (int)(g_item_cap - 2), (int)(round + 1),
                               (int)(3 * round + g_item_cap / 2 + 6) };
            for (int n : ns) {
                CAPTURE(nt); CAPTURE(m); CAPTURE(n);
                g_hits.assign((size_t)n, 0);
                g_bad_items = 0;
                g_full_items = 0;
                kt_for_b(mark_item_b, w, n, g_item_cap);
                CHECK(g_bad_items == 0);
                int wrong = 0;
                for (int i = 0; i < n; ++i) wrong += g_hits[i] != 1;
                CHECK(wrong == 0);
                if (n > round + g_item_cap) CHECK(g_full_items > 0);
            }
        }
    }
    kt_pool_destroy();
    free(w);
}

// ---- the guided layout (kt_item_layout_guided / kt_for_guided) ---------------

TEST_CASE("kt_item_layout_guided: items tile the pass, shrink toward its end, within [min, max], for any divisor"
          * doctest::test_suite("unit/kt_for")) {
    const int threads[] = { 1, 2, 7, 16, 64 };
    const long sizes[][2] = { { 512, 128 }, { 1024, 128 }, { 2048, 256 }, { 16, 2 }, { 8, 8 } };
    for (int nt : threads) {
        for (const auto &mm : sizes) {
            const long mx = mm[0], mn = mm[1];
            const long ns[] = { 0, 1, 2, 3, mn - 1, mn, mn + 1, mx, mx + 1, 2L * nt * mx - 1,
                                2L * nt * mx, 2L * nt * mx + 3, 37L * nt * mx + 11, 414674 };
            for (long n : ns) for (int dv : { 1, 2, 8 }) {
                CAPTURE(nt); CAPTURE(mx); CAPTURE(mn); CAPTURE(n); CAPTURE(dv);
                kt_item_layout_t L;
                kt_item_layout_guided(n, nt, mx, mn, dv, &L);
                REQUIRE(L.starts != NULL);
                const std::vector<Item> items = items_of(L);
                CHECK((long)items.size() == L.n_items);
                long next = 0, gaps = 0, bad_size = 0, odd_start = 0, grew = 0, prev = mx, off_rule = 0;
                for (size_t k = 0; k < items.size(); ++k) {
                    const long len = items[k].ed - items[k].st;
                    // The documented size rule: the reads left over div * threads, even, clamped
                    // to [mn, mx], and cut at the end of the pass.
                    const long left = n - items[k].st;
                    const long want = std::min(std::max(std::min((left / ((long)dv * nt)) & ~1L, mx), mn), left);
                    off_rule += len != want;
                    gaps += items[k].st != next;
                    odd_start += items[k].st % 2 != 0;
                    const bool last = k + 1 == items.size();
                    bad_size += len <= 0 || len > mx || (!last && (len < mn || len % 2 != 0));
                    if (!last) { grew += len > prev; prev = len; }
                    next = items[k].ed;
                }
                CHECK(gaps == 0);
                CHECK(odd_start == 0);
                CHECK(bad_size == 0);
                CHECK(grew == 0);   // non-increasing: the small items come last
                CHECK(off_rule == 0);
                CHECK(next == n);
                // A pass long enough to have a bulk starts with full-size items.
                if (n >= (long)dv * nt * mx + mx) CHECK(items.front().ed - items.front().st == mx);
                free((void *) L.starts);
            }
        }
    }
}

TEST_CASE("kt_for_guided: every read is handed to exactly one callback, with and without a prefix"
          * doctest::test_suite("unit/kt_for")) {
    worker_t *w = (worker_t *) calloc(1, sizeof(worker_t));
    REQUIRE(w != NULL);
    int held_cases = 0;   // prefix passes whose last item was held open
    g_hold_timed_out = 0;
    const int threads[] = { 1, 3, 16 };
    for (int nt : threads) {
        w->nthreads = nt;
        g_item_cap = 512;
        const int ns[] = { 0, 2, 511, (int)(2L * nt * 512 + 1), (int)(9L * nt * 512 + 77) };
        for (int n : ns) {
            for (int with_prefix = 0; with_prefix < 2; ++with_prefix) {
                CAPTURE(nt); CAPTURE(n); CAPTURE(with_prefix);
                g_hits.assign((size_t)n, 0);
                g_bad_items = 0;
                g_full_items = 0;
                g_offers = 0;
                g_held = 0;
                g_hold_last = with_prefix != 0;
                struct Pfx { long next = 0; long bad = 0; } pfx;
                auto on_prefix = [](void *ctx, int st, int ed) -> int {
                    Pfx *p = (Pfx *) ctx;
                    p->bad += st != p->next || ed < st;   // offered in order, contiguous
                    p->next = ed;
                    g_offers++;
                    return 1;
                };
                kt_for_guided(mark_item_b, w, n, nt, 512, 128, 4, with_prefix ? +on_prefix : NULL, &pfx);
                g_hold_last = false;
                CHECK(g_bad_items == 0);
                int wrong = 0;
                for (int i = 0; i < n; ++i) wrong += g_hits[i] != 1;
                CHECK(wrong == 0);
                if (with_prefix) CHECK(pfx.bad == 0);
                // Reads not consumed by the end of the pass are not offered (kthread.h), so the
                // offers cover a prefix of the pass; with the last item held open, at least one.
                if (with_prefix) CHECK(pfx.next <= n);
                if (with_prefix && g_held > 0) CHECK(pfx.next > 0);
                if (with_prefix) held_cases += g_held > 0;
                if (n > 4L * nt * 512) CHECK(g_full_items > 0);
            }
        }
    }
    CHECK(held_cases > 0);
    CHECK(g_hold_timed_out == 0);
    kt_pool_destroy();
    free(w);
}

TEST_CASE("xbatch: the aarch64 small-reference pooling rule covers paired-end reads on small references only, outside --meth"
          * doctest::test_suite("unit/kt_for")) {
    CHECK(mem_xbatch_arm_smallref(1, 46709983LL, 0));                         // chr21
    CHECK(mem_xbatch_arm_smallref(1, XBATCH_ARM_SMALLREF_MAX_LPAC - 1, 0));
    CHECK_FALSE(mem_xbatch_arm_smallref(1, XBATCH_ARM_SMALLREF_MAX_LPAC, 0));
    CHECK_FALSE(mem_xbatch_arm_smallref(1, 3099922541LL, 0));                 // hg38
    CHECK_FALSE(mem_xbatch_arm_smallref(0, 46709983LL, 0));                   // single-end
    CHECK_FALSE(mem_xbatch_arm_smallref(1, 0, 0));                            // unknown reference
    CHECK_FALSE(mem_xbatch_arm_smallref(1, 46709983LL, 1));                // --meth
#if defined(__aarch64__) && defined(__linux__)
    CHECK(mem_xbatch_sam_default(1, 46709983LL, 0) == XBATCH_ARM_SMALLREF_SAM);
    CHECK(mem_xbatch_sam_default(1, 3099922541LL, 0) == XBATCH_SAM_DEFAULT);
#endif
    CHECK(mem_xbatch_sam_default(0, 46709983LL, 0) == XBATCH_SAM_DEFAULT);
    CHECK(mem_xbatch_sam_default(1, 0, 0) == XBATCH_SAM_DEFAULT);
    if (getenv("BWA3_XBATCH_EXT") == NULL) {
#if defined(__aarch64__) && defined(__linux__)
        CHECK(mem_xbatch_ext(1, 46709983LL, 0) == XBATCH_ARM_SMALLREF_EXT);
        CHECK(mem_xbatch_ext(1, 3099922541LL, 0) == XBATCH_EXT_DEFAULT);
#endif
        CHECK(mem_xbatch_ext(0, 46709983LL, 0) == mem_xbatch_ext(0, 0, 0));
    }
}

TEST_CASE("xbatch: SAM item parser accepts decimal spellings and rejects invalid values"
          * doctest::test_suite("unit/kt_for")) {
    const struct { const char *value; long long expected; bool bad; } cases[] = {
        {nullptr, 0, false}, {"", 0, false},
        {"1", 1, false}, {"2", 2, false}, {"3", 3, false}, {"4", 4, false},
        {"5", 5, false}, {"6", 6, false}, {"7", 7, false}, {"8", 8, false},
        {"01", 1, false}, {"08", 8, false}, {"0008", 8, false},
        {"0000000000000000000000000000000000000008", 8, false},
        {"0", 0, true}, {"000", 0, true}, {"9", 0, true}, {"0009", 0, true},
        {"+1", 0, true}, {"-1", 0, true}, {" 1", 0, true}, {"\t1", 0, true},
        {"1 ", 0, true}, {"1x", 0, true}, {"0x1", 0, true}, {"1.0", 0, true},
        {"abc", 0, true}, {"9223372036854775808", 0, true},
        {"99999999999999999999999999999999999999", 0, true}
    };
    for (const auto &c : cases) {
        CAPTURE(c.value);
        bool bad = !c.bad;
        CHECK(bwa3_env_int_strict(c.value, 1, XBATCH_MAX, 0, &bad) == c.expected);
        CHECK(bad == c.bad);
    }
}

TEST_CASE("xbatch: SAM resolver applies the environment over the worker default"
          * doctest::test_suite("unit/kt_for")) {
    bool bad = false;
    // Reuse the production grammar so valid decimal spellings cannot skip this test.
    const int override_blocks = (int)bwa3_env_int_strict(getenv("BWA3_XBATCH_SAM"), 1, XBATCH_MAX, 0, &bad);
    // Fatal rejection is exercised in separate CLI processes (the resolver is cached).
    if (bad) {
        MESSAGE("skipped: invalid BWA3_XBATCH_SAM belongs to the CLI rejection test");
        return;
    }
    for (int blocks : {0, 1, 4, 8})
        CHECK(mem_xbatch_sam_resolve(blocks) == (override_blocks ? override_blocks :
              blocks ? blocks : mem_xbatch_sam_default(1, 0, 0)));
}

TEST_CASE("xbatch: cohort SAM fusion depends on pairing and fixed inserts"
          * doctest::test_suite("unit/kt_for")) {
    mem_opt_t *opt = mem_opt_init();
    REQUIRE(opt != nullptr);
    mem_pestat_t pes[4] = {};
    for (int pe : {0, MEM_F_PE}) {
        opt->flag = pe;
        CHECK(mem_cohort_emits_in_align(opt, nullptr) == !pe);
        CHECK(mem_cohort_emits_in_align(opt, pes));
    }
    free(opt);
}
