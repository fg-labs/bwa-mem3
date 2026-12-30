// test/unit/test_tie_break_id.cpp — the seed of the equal-score tie-breaks.
//
// mem_mark_primary_se (which equal-score region becomes primary) and mem_pair
// (which equal-score pairing is emitted) break ties with a hash of an id. bwa and
// bwa-mem2 pass the read's position in the input (on -p input that mixes pairs
// and single reads, a position that depends on the batches), so the same read can
// make a different choice when the input is reordered, subset or sharded.
// --tie-break name passes a hash of the read name instead.
//
// These cases pin the contract of mem_tie_break_id, the one place the id is
// chosen: the default returns the input-position id unchanged, and name mode
// returns a value that depends on the name alone, fits the bound mem_pair's
// `int id << 8` needs, and is a fixed function of the name across builds (golden
// values), so shards aligned by different builds agree.
// mem_index_id's cases pin that input-position id: for a batch of -p input that
// mixes pairs and single reads, the template's index in the whole input.
// test/regression/tie_break_name.sh drives both end to end.

#include "doctest/doctest.h"
#include "bwamem.h"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <set>
#include <string>
#include <vector>

// mem_pair takes the id as an int and computes `id << 8`; a name-derived id must
// therefore stay below 2^23. Checked at compile time so widening the mask fails
// the build rather than overflowing at run time.
static_assert((MEM_TIE_BREAK_NAME_MASK << 8) <= (unsigned long long)INT32_MAX,
              "a name tie-break id must fit mem_pair's int id << 8");

namespace {
// mem_opt_init() allocates; free through a guard so a failing CHECK cannot leak.
struct OptGuard {
    mem_opt_t *o;
    OptGuard() : o(mem_opt_init()) {}
    ~OptGuard() { free(o); }
};
} // namespace

TEST_CASE("tie-break defaults to the input-position id"
          * doctest::test_suite("unit/tie_break")) {
    OptGuard g;
    CHECK(g.o->tie_break_mode == MEM_TIE_BREAK_INDEX);
    // Unchanged for any id, including ones past 2^23 and 2^32: the default seed is
    // exactly mem_index_id's.
    for (uint64_t id : {0ULL, 1ULL, 12345ULL, 0x7FFFFFULL, 0x800000ULL, 0x1234567890ULL}) {
        CHECK(mem_tie_break_id(g.o, "read/1", id) == id);
        CHECK(mem_tie_break_id(g.o, "another", id) == id);
    }
}

TEST_CASE("tie-break name: the id depends on the name, not the input position"
          * doctest::test_suite("unit/tie_break")) {
    OptGuard g;
    g.o->tie_break_mode = MEM_TIE_BREAK_NAME;
    const char *name = "A00744:46:HV3C3DSXX:2:2330:14281:12633";
    const uint64_t first = mem_tie_break_id(g.o, name, 0);
    for (uint64_t id : {1ULL, 2ULL, 999999ULL, 0x1234567890ULL})
        CHECK(mem_tie_break_id(g.o, name, id) == first);
    CHECK(first <= MEM_TIE_BREAK_NAME_MASK);
}

TEST_CASE("tie-break name: the id is a fixed function of the name"
          * doctest::test_suite("unit/tie_break")) {
    // Golden values: the hash is part of the output contract, since it decides
    // which tied placement name mode reports. Changing it would make two builds
    // place the same read differently, so any change must be deliberate and
    // documented. Regenerate only together with a release note.
    OptGuard g;
    g.o->tie_break_mode = MEM_TIE_BREAK_NAME;
    CHECK(mem_tie_break_id(g.o, "read1", 0) == 1317512ULL);
    CHECK(mem_tie_break_id(g.o, "A00744:46:HV3C3DSXX:2:2330:14281:12633", 0) == 5557930ULL);
    CHECK(mem_tie_break_id(g.o, "", 0) == 7727541ULL);
}

TEST_CASE("tie-break name: different names spread over the id range"
          * doctest::test_suite("unit/tie_break")) {
    // Names that differ only in their last field (Illumina y coordinate) must not
    // collapse onto a few ids, or reads sharing a tile would tie-break alike.
    OptGuard g;
    g.o->tie_break_mode = MEM_TIE_BREAK_NAME;
    std::set<uint64_t> ids;
    char name[64];
    const int n = 4096;
    for (int y = 0; y < n; ++y) {
        snprintf(name, sizeof(name), "A00744:46:HV3C3DSXX:2:2330:14281:%d", y);
        const uint64_t id = mem_tie_break_id(g.o, name, 0);
        CHECK(id <= MEM_TIE_BREAK_NAME_MASK);
        ids.insert(id);
    }
    // 4096 draws from 2^23 values: the expected number of collisions is about 1.
    CHECK(ids.size() >= (size_t)(n - 16));
}

namespace {
// The ids mem_index_id gives `batch` (whole templates, named by template, so
// that adjacent equal names are a pair), indexed by the read's place in it,
// when n_templates templates came before it. Both reads of a pair get its id.
std::vector<int64_t> template_ids(mem_opt_t *opt, std::vector<std::string> &batch,
                                  int64_t n_templates) {
    const int n = (int)batch.size();
    std::vector<bseq1_t> seqs((size_t)n);
    for (int i = 0; i < n; ++i) {
        seqs[(size_t)i].id = i;
        seqs[(size_t)i].name = &batch[(size_t)i][0];
    }
    int m[2];
    bseq1_t *sep[2];
    bseq_classify(n, seqs.data(), m, sep);
    std::vector<int64_t> ids((size_t)n, -1);
    worker_t w = {};
    w.opt = opt;
    w.n_processed = n_templates;
    w.seqs = sep[0];
    opt->flag |= MEM_F_SMARTPE;
    opt->flag &= ~MEM_F_PE;
    for (int i = 0; i < m[0]; ++i) ids[(size_t)sep[0][i].id] = mem_index_id(&w, i);
    w.seqs = sep[1];
    opt->flag |= MEM_F_PE;
    for (int i = 0; i < m[1]; i += 2)
        ids[(size_t)sep[1][i].id] = ids[(size_t)sep[1][i + 1].id] = mem_index_id(&w, i);
    free(sep[0]);
    free(sep[1]);
    return ids;
}
} // namespace

TEST_CASE("index id: a template of mixed -p input has its index in the input, wherever batches are cut"
          * doctest::test_suite("unit/tie_break")) {
    OptGuard g;
    std::mt19937 rng(972);
    for (int percent_pairs : {0, 10, 50, 90, 100}) {
        std::vector<int> reads_of(200);   // reads in each template
        for (int &r : reads_of) r = (int)(rng() % 100) < percent_pairs ? 2 : 1;
        for (size_t per_batch : {1, 2, 7, 64, 200}) {
            CAPTURE(percent_pairs);
            CAPTURE(per_batch);
            for (size_t first = 0; first < reads_of.size(); first += per_batch) {
                std::vector<std::string> batch;
                std::vector<int64_t> want;
                for (size_t t = first; t < reads_of.size() && t < first + per_batch; ++t)
                    for (int r = 0; r < reads_of[t]; ++r) {
                        batch.push_back("t" + std::to_string(t));
                        want.push_back((int64_t)t);
                    }
                CHECK(template_ids(g.o, batch, (int64_t)first) == want);
            }
        }
    }
}

TEST_CASE("index id: outside a mixed -p batch, the read index or the pair index"
          * doctest::test_suite("unit/tie_break")) {
    // As bwa: n_processed + i for a single read, (n_processed >> 1) + the pair's
    // rank for a pair. .id is not read: a cohort slice's reads carry others.
    OptGuard g;
    std::vector<bseq1_t> seqs(6);
    for (bseq1_t &s : seqs) s.id = 1000;
    worker_t w = {};
    w.opt = g.o;
    w.seqs = seqs.data();
    w.n_processed = 5000000001LL;
    g.o->flag &= ~MEM_F_PE;
    CHECK(mem_index_id(&w, 0) == 5000000001LL);
    CHECK(mem_index_id(&w, 5) == 5000000006LL);
    g.o->flag |= MEM_F_PE;
    CHECK(mem_index_id(&w, 0) == 2500000000LL);   // odd base: --compat, after an odd number of single reads
    CHECK(mem_index_id(&w, 4) == 2500000002LL);
}
