// Unit tests for the 32-byte SMEM record (fmi_seed_api.h) and the seeding
// walks' SmemIntv (FMI_search.h): the layout, the k_rid packing at the
// extremes of both fields, smem_record's copy of a walk interval, and the
// record's users that read the packed word (the rid sort, dedup) and the SA tag
// kept in l (s1_tag_contained_reads).

#include "doctest/doctest.h"
#include "FMI_search.h"
#include "smem_dedup.h"
#include "run_in_child.h"
#include "temp_dir.h"

#include <cstddef>
#include <cstring>
#include <string>
#include <vector>

static_assert(sizeof(SMEM) == 32, "SMEM is 32 bytes");
static_assert(alignof(SMEM) == 8, "SMEM is 8-byte aligned");
static_assert(offsetof(SMEM, m) == 0 && offsetof(SMEM, n) == 4 && offsetof(SMEM, k_rid) == 8 &&
                  offsetof(SMEM, l) == 16 && offsetof(SMEM, s) == 24,
              "SMEM field offsets");
static_assert(sizeof(SmemIntv) == 32 && alignof(SmemIntv) == 8, "SmemIntv is 32 bytes");
static_assert(offsetof(SmemIntv, m) == 0 && offsetof(SmemIntv, n) == 4 && offsetof(SmemIntv, k) == 8 &&
                  offsetof(SmemIntv, l) == 16 && offsetof(SmemIntv, s) == 24,
              "SmemIntv shares SMEM's offsets");
static_assert(SMEM_K_BITS == 40 && SMEM_RID_MAX == (1u << 24) - 1, "k_rid split");

namespace {

// The largest row load_index accepts (reference_seq_len <= 2^39 - 1, counts up
// to reference_seq_len + 1) and the largest value the k field holds.
const int64_t kMaxRow   = 0x7fffffffffLL + 1;
const int64_t kMaxField = (int64_t)SMEM_K_MASK;

// An SA tag as the lockstep driver writes it, and decoded: the production
// helpers (FMI_search.h, ls_s1_sa_tag / ls_s1_sa_q).
int64_t tag_of(int64_t q) { return (int64_t)ls_s1_sa_tag(q); }
int64_t q_of(int64_t tag) { return ls_s1_sa_q((uint64_t)tag); }

SmemIntv intv(uint32_t m, uint32_t n, int64_t k, int64_t l, int64_t s)
{
    SmemIntv w;
    std::memset(&w, 0, sizeof(w));
    w.m = m; w.n = n; w.k = k; w.l = l; w.s = s;
    return w;
}

SMEM rec(uint32_t rid, uint32_t m, uint32_t n, int64_t k, int64_t l, int64_t s)
{
    return smem_record(intv(m, n, k, l, s), rid);
}

}  // namespace

TEST_CASE("SMEM: k and rid round-trip through k_rid at the extremes of both"
          * doctest::test_suite("unit/smem"))
{
    const int64_t ks[] = {0, 1, 63, 64, (int64_t)1 << 32, kMaxRow - 1, kMaxRow, kMaxField};
    const uint32_t rids[] = {0, 1, 1023, 0xFFFF, SMEM_RID_MAX - 1, SMEM_RID_MAX};
    int checked = 0;
    for (int64_t k : ks) {
        for (uint32_t rid : rids) {
            CAPTURE(k);
            CAPTURE(rid);
            SMEM r;
            std::memset(&r, 0, sizeof(r));
            r.k_rid = smem_k_rid(k, rid);
            REQUIRE(smem_k(&r) == k);
            REQUIRE(smem_rid(&r) == rid);
            // The fields are disjoint: rid changes without touching k.
            SMEM r0 = r;
            r0.k_rid = smem_k_rid(k, 0);
            CHECK(smem_k(&r0) == k);
            CHECK((r.k_rid & SMEM_K_MASK) == (r0.k_rid & SMEM_K_MASK));
            checked++;
        }
    }
    CHECK(checked == 8 * 6);
    CHECK(kMaxRow <= kMaxField);
}

TEST_CASE("smem_record: every field of the walk interval, and rid, survive"
          * doctest::test_suite("unit/smem"))
{
    const uint32_t ms[] = {0, 1, 150, 0x7FFFFFFFu, 0xFFFFFFFFu};
    const int64_t ls[] = {0, 1, kMaxRow, tag_of(0), tag_of(-(int64_t)0x7FFFFFFF - 1),
                          tag_of(kMaxRow + 0x7FFFFFFF), tag_of(((int64_t)1 << 62) - 1)};
    const int64_t ss[] = {0, 1, 2, kMaxRow};
    int checked = 0;
    for (uint32_t m : ms)
        for (uint32_t n : ms)
            for (int64_t l : ls)
                for (int64_t s : ss)
                    for (uint32_t rid : {0u, 7u, SMEM_RID_MAX}) {
                        const int64_t k = (int64_t)((m ^ n ^ (uint64_t)s) % (uint64_t)(kMaxRow + 1));
                        const SmemIntv w = intv(m, n, k, l, s);
                        const SMEM r = smem_record(w, rid);
                        REQUIRE(r.m == m);
                        REQUIRE(r.n == n);
                        REQUIRE(smem_k(&r) == k);
                        REQUIRE(smem_rid(&r) == rid);
                        REQUIRE(r.l == l);
                        REQUIRE(r.s == s);
                        checked++;
                    }
    CHECK(checked == 5 * 5 * 7 * 4 * 3);
}

// tag_of / q_of call the production ls_s1_sa_tag / ls_s1_sa_q, so this case pins
// their encoding: sign bit set, q sign-extended from bit 62, every q in range
// round-trips, and the coordinate get_sa_entries_prefetch writes
// (ls_s1_sa_coord) is q + m.
TEST_CASE("SMEM: the SA tag in l decodes to its q, and a row never reads as a tag"
          * doctest::test_suite("unit/smem"))
{
    // q = SA[k] - m: SA in [0, 2^39], m in [0, 2^32).
    const int64_t qs[] = {0, 1, -1, -(int64_t)0xFFFFFFFF, kMaxRow, kMaxRow - 0xFFFFFFFF,
                          ((int64_t)1 << 62) - 1, -((int64_t)1 << 62)};
    for (int64_t q : qs) {
        CAPTURE(q);
        const int64_t t = tag_of(q);
        CHECK(t < 0);
        CHECK(((uint64_t)t & SMEM_SA_TAG) != 0);
        CHECK(q_of(t) == q);
        SMEM x = rec(7, 1000, 1150, 5, t, 1);
        CHECK(ls_s1_tagged(x));
        CHECK(ls_s1_sa_coord(x) == q + 1000);
        x.s = 2;   // a tag counts only on a unique match
        CHECK(!ls_s1_tagged(x));
    }
    for (int64_t row : {(int64_t)0, (int64_t)1, kMaxRow, kMaxField}) {
        CHECK(((uint64_t)row & SMEM_SA_TAG) == 0);
        CHECK(!ls_s1_tagged(rec(7, 0, 9, 5, row, 1)));
    }
}

TEST_CASE("smem_dedup_inplace: k_rid compares rid and k, each to its own bits"
          * doctest::test_suite("unit/smem"))
{
    // Same (m, n, s); the rid differs only in its top bit, or k only in its
    // top bit, or neither.
    std::vector<SMEM> a = {
        rec(SMEM_RID_MAX >> 1, 5, 20, kMaxField, 0, 1),
        rec(SMEM_RID_MAX,      5, 20, kMaxField, 0, 1),
        rec(SMEM_RID_MAX,      5, 20, kMaxField, tag_of(3), 1),   // only l differs: merged
        rec(SMEM_RID_MAX,      5, 20, kMaxField >> 1, 0, 1),
    };
    const int64_t n = smem_dedup_inplace(a.data(), (int64_t)a.size());
    REQUIRE(n == 3);
    CHECK(smem_rid(&a[0]) == SMEM_RID_MAX >> 1);
    CHECK(smem_rid(&a[1]) == SMEM_RID_MAX);
    CHECK(smem_k(&a[1]) == kMaxField);
    CHECK(a[1].l == 0);   // the first of the merged pair is kept
    CHECK(smem_k(&a[2]) == kMaxField >> 1);
}

TEST_CASE("smem_sort_rid_mn: rid from the top of k_rid orders reads, whatever k holds"
          * doctest::test_suite("unit/smem"))
{
    // Two reads whose rids differ only in the low bit, at the top of the rid
    // range, with k at its largest in the later read and 0 in the earlier one:
    // the sort must order by rid alone, then by (m, n).
    std::vector<SMEM> a = {
        rec(SMEM_RID_MAX,     3, 9, 0,         1, 1),
        rec(SMEM_RID_MAX - 1, 4, 9, kMaxField, 2, 1),
        rec(SMEM_RID_MAX,     1, 9, kMaxField, 3, 1),
        rec(SMEM_RID_MAX - 1, 0, 9, 0,         4, 1),
    };
    SmemSortScratch scratch = {NULL, 0, NULL, 0, NULL, 0};
    smem_sort_rid_mn(a.data(), (int64_t)a.size(), scratch);
    _mm_free(scratch.cnt);
    _mm_free(scratch.tmp);
    _mm_free(scratch.pairs);
    const uint32_t want_rid[] = {SMEM_RID_MAX - 1, SMEM_RID_MAX - 1, SMEM_RID_MAX, SMEM_RID_MAX};
    const uint32_t want_m[] = {0, 4, 1, 3};
    const int64_t want_l[] = {4, 2, 3, 1};
    for (size_t i = 0; i < a.size(); i++) {
        CAPTURE(i);
        CHECK(smem_rid(&a[i]) == want_rid[i]);
        CHECK(a[i].m == want_m[i]);
        CHECK(a[i].l == want_l[i]);
    }
}

TEST_CASE("s1_tag_contained_reads: a tag passes inside one read only, at the extremes"
          * doctest::test_suite("unit/smem"))
{
    // Read SMEM_RID_MAX - 1 has a tagged unique match T (m 2..30) and an
    // untagged unique match inside it, which takes T's tag; read SMEM_RID_MAX
    // has an untagged unique match at the same offsets, which keeps its row.
    // The contained match has another row than T (as a real one at m_U > m_T
    // does), so only grouping by the read id, not by the whole k_rid word,
    // passes T's tag to it; the other read's match shares T's row, so grouping
    // by k alone would pass the tag across reads.
    const int64_t t = tag_of(kMaxRow + 0x7FFFFFFF);
    const int64_t kT = kMaxField, kU = kMaxField >> 1;
    std::vector<SMEM> a = {
        rec(SMEM_RID_MAX - 1, 2, 30, kT, t, 1),
        rec(SMEM_RID_MAX - 1, 5, 20, kU, kMaxRow, 1),
        rec(SMEM_RID_MAX - 1, 6, 20, 0, 17, 2),          // s == 2: keeps its row
        rec(SMEM_RID_MAX,     5, 20, kT, kMaxRow, 1),
    };
    FMI_search::s1_tag_contained_reads(a.data(), (int64_t)a.size());
    CHECK(a[0].l == t);
    CHECK(a[1].l == t);
    CHECK(q_of(a[1].l) == kMaxRow + 0x7FFFFFFF);
    CHECK(a[2].l == 17);
    CHECK(a[3].l == kMaxRow);
    const int64_t want_k[] = {kT, kU, 0, kT};
    for (size_t i = 0; i < a.size(); i++) {
        CAPTURE(i);
        CHECK(smem_k(&a[i]) == want_k[i]);
        CHECK(smem_rid(&a[i]) == (i < 3 ? SMEM_RID_MAX - 1 : SMEM_RID_MAX));
    }
}

TEST_CASE("s1_tag_contained: SMEMs out of (m, n) order or from two reads end the run"
          * doctest::test_suite("unit/smem"))
{
    // The precondition check: one read's SMEMs, sorted by (m, n). A broken
    // order would pass a tag to the wrong match, so it is fatal (exit 1).
    const std::vector<std::vector<SMEM>> bad = {
        {rec(3, 5, 20, 0, 17, 1), rec(3, 2, 30, 0, 18, 1)},   // m goes down
        {rec(3, 2, 30, 0, 17, 1), rec(3, 2, 20, 0, 18, 1)},   // same m, n goes down
        {rec(3, 2, 20, 0, 17, 1), rec(4, 5, 30, 0, 18, 1)},   // a second read
    };
    for (size_t c = 0; c < bad.size(); c++) {
        CAPTURE(c);
        bwa_tests::TempDir dir("s1_tag_order");
        const std::string err = dir.file("err");
        std::vector<SMEM> a = bad[c];
        const int status = bwa_tests::run_in_child([&] {
            FMI_search::s1_tag_contained(a.data(), (int64_t)a.size());
            _exit(2);
        }, err.c_str());
        CHECK(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        const std::string got = dir.read("err");
        CHECK(got.rfind("[s1_tag_contained] SMEMs must be one read's, sorted by (m, n), but SMEM 1 ", 0) == 0);
        CHECK(got.find("follows SMEM 0 (rid 3,") != std::string::npos);
    }
}
