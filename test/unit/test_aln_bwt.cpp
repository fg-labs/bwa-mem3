// Unit tests for the bwa FM-index API adapter (src/aln/aln_bwt.{h,cpp}).
//
// The adapter answers bwa's occ/SA queries from bwa-mem3's own index. These
// tests build a small index from the shared synthetic reference and check the
// adapter's bwa-semantics contract directly: exact-match recovery of known
// positions, the `$`-removed occ identity, 2occ/2occ4 agreement with occ, and
// L2. The row-for-row comparison against a stock `bwa index` is
// test/aln_index_parity_test.

#include "doctest/doctest.h"

#include "aln_test_ref.h"
#include "run_in_child.h"
#include "temp_dir.h"
#include "temp_index.h"
#include "../../src/FMI_search.h"
#include "../../src/aln/aln_bwt.h"
#include "../../src/bwa.h"

#include <cstdio>
#include <csignal>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>

namespace {

namespace ba = bwa_aln;

// Builds and loads the index once for all cases, then deletes its files: load_index has read
// the whole index (and the packed reference) into memory.
struct AlnIndex {
    bwa_tests::TempDir tmp_dir{"aln_bwt_unit"}; // removed only by the process that made it
    std::string dir = tmp_dir.path(), prefix;
    int64_t l_pac = 0;
    std::unique_ptr<FMI_search> fmi;
    ba::bwt_t *bwt = nullptr;

    AlnIndex()
    {
        prefix = dir + "/" + dir.substr(dir.rfind('/') + 1) + ".fa";
        REQUIRE(aln_test::write_test_fasta(prefix));
        REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
        fmi.reset(new FMI_search(prefix.c_str()));
        fmi->load_index(true, 1, /*build_seed_jump=*/false);  // as main_aln loads it
        bwt = ba::bwt_from_fmi(fmi.get());
        l_pac = (int64_t)bwt->seq_len / 2;
        tmp_dir.remove();
    }
    ~AlnIndex()
    {
        ba::bwt_destroy(bwt);
        fmi.reset();
    }
};

AlnIndex &index_fixture()
{
    static AlnIndex idx;
    return idx;
}

} // namespace

TEST_CASE("aln_bwt: exact match of every reference 20-mer recovers its position"
          * doctest::test_suite("unit/aln_bwt")) {
    AlnIndex &ix = index_fixture();
    const std::string c1 = aln_test::test_contigs()[0].second;
    const int len = 20;
    for (size_t i = 0; i + len <= c1.size(); ++i) {
        // bwt_match_exact_alt consumes str from its last base to its first (a
        // standard backward search), so the pattern's own 0..3 codes find the
        // pattern. (bwa aln stores reads reversed and walks them from the front,
        // which is the same backward search of the read as sequenced.)
        std::string pat = c1.substr(i, len);
        ba::ubyte_t str[len];
        for (int j = 0; j < len; ++j)
            str[j] = (ba::ubyte_t)(pat[j] == 'A' ? 0 : pat[j] == 'C' ? 1 : pat[j] == 'G' ? 2 : 3);
        ba::bwtint_t k = 0, l = ix.bwt->seq_len;
        int n = ba::bwt_match_exact_alt(ix.bwt, len, str, &k, &l);
        REQUIRE(n > 0);
        bool found = false;
        for (ba::bwtint_t r = k; r <= l && !found; ++r) found = (ba::bwt_sa(ix.bwt, r) == (ba::bwtint_t)i);
        CHECK_MESSAGE(found, "position " << i << " not among the " << n << " hits");
    }
}

TEST_CASE("aln_bwt: occ is monotone and sums to row count"
          * doctest::test_suite("unit/aln_bwt")) {
    AlnIndex &ix = index_fixture();
    for (int c = 0; c < 4; ++c) CHECK(ba::bwt_occ(ix.bwt, (ba::bwtint_t)(-1), (ba::ubyte_t)c) == 0);
    ba::bwtint_t prev[4] = {0, 0, 0, 0};
    for (ba::bwtint_t k = 0; k <= ix.bwt->seq_len; ++k) {
        ba::bwtint_t sum = 0;
        for (int c = 0; c < 4; ++c) {
            ba::bwtint_t o = ba::bwt_occ(ix.bwt, k, (ba::ubyte_t)c);
            REQUIRE(o >= prev[c]);
            REQUIRE(o <= prev[c] + 1);
            prev[c] = o;
            sum += o;
        }
        // Rows 0..k hold k+1 characters, one of which is the `$` once k reaches primary.
        REQUIRE(sum == k + 1 - (k >= ix.bwt->primary ? 1 : 0));
    }
}

TEST_CASE("aln_bwt: ba::bwt_2occ / ba::bwt_2occ4 agree with ba::bwt_occ"
          * doctest::test_suite("unit/aln_bwt")) {
    AlnIndex &ix = index_fixture();
    const ba::bwtint_t n = ix.bwt->seq_len, p = ix.bwt->primary;
    std::vector<ba::bwtint_t> ks = {(ba::bwtint_t)(-1), p - 1, p, p + 1, 0, n};
    uint32_t state = 5;
    auto rnd = [&]() { state = state * 1103515245u + 12345u; return (ba::bwtint_t)((state >> 8) % (n + 1)); };
    int checked = 0;
    for (int it = 0; it < 10000; ++it) {
        ba::bwtint_t k, l;
        if (it < 36) { k = ks[it / 6]; l = ks[it % 6]; }
        else { k = rnd(); l = rnd(); }
        if (k != (ba::bwtint_t)(-1) && (l == (ba::bwtint_t)(-1) || k > l)) std::swap(k, l); // bwa requires k <= l
        if (k != (ba::bwtint_t)(-1) && l == (ba::bwtint_t)(-1)) continue;
        ba::bwtint_t ok, ol, ck[4], cl[4];
        ba::bwt_2occ4(ix.bwt, k, l, ck, cl);
        for (int c = 0; c < 4; ++c) {
            ba::bwt_2occ(ix.bwt, k, l, (ba::ubyte_t)c, &ok, &ol);
            REQUIRE(ok == ba::bwt_occ(ix.bwt, k, (ba::ubyte_t)c));
            REQUIRE(ol == ba::bwt_occ(ix.bwt, l, (ba::ubyte_t)c));
            REQUIRE(ck[c] == ok);
            REQUIRE(cl[c] == ol);
        }
        ++checked;
    }
    CHECK(checked > 9000);
}

TEST_CASE("aln_bwt: L2 is cumulative base counts of the fwd+revcomp text"
          * doctest::test_suite("unit/aln_bwt")) {
    AlnIndex &ix = index_fixture();
    // Count bases straight from the packed forward strand (the .pac load_index
    // read, 2 bits per base, N positions already replaced by bwa's pseudo-random
    // bases). Each forward base c also appears as 3 - c on the reverse strand.
    const uint8_t *pac = ix.fmi->idx->pac;
    REQUIRE(pac != nullptr);
    ba::bwtint_t fwd[4] = {0, 0, 0, 0};
    for (int64_t j = 0; j < ix.l_pac; ++j) ++fwd[pac[j >> 2] >> ((~j & 3) << 1) & 3];

    CHECK(ix.bwt->L2[0] == 0);
    CHECK(ix.bwt->L2[4] == ix.bwt->seq_len);
    for (int c = 0; c < 4; ++c)
        CHECK(ix.bwt->L2[c + 1] - ix.bwt->L2[c] == fwd[c] + fwd[3 - c]);
}

TEST_CASE("aln_bwt: bwt_sa_batch equals bwt_sa for every row, in any order, with repeats"
          * doctest::test_suite("unit/aln_bwt")) {
    AlnIndex &ix = index_fixture();
    const ba::bwtint_t n = ix.bwt->seq_len; // rows 0..seq_len
    std::vector<ba::bwtint_t> want(n + 1);
    for (ba::bwtint_t k = 0; k <= n; ++k) want[k] = ba::bwt_sa(ix.bwt, k);
    CHECK(want[0] == (ba::bwtint_t)(-1));

    // every row in order, row 0 and the last row included; separate and in-place output
    std::vector<ba::bwtint_t> rows(n + 1), out(n + 1);
    for (ba::bwtint_t k = 0; k <= n; ++k) rows[k] = k;
    ba::bwt_sa_batch(ix.bwt, rows.data(), (int64_t)rows.size(), out.data());
    for (ba::bwtint_t k = 0; k <= n; ++k) REQUIRE_MESSAGE(out[k] == want[k], "row " << k);
    ba::bwt_sa_batch(ix.bwt, rows.data(), (int64_t)rows.size(), rows.data());
    for (ba::bwtint_t k = 0; k <= n; ++k) REQUIRE_MESSAGE(rows[k] == want[k], "row " << k << " (in place)");

    // every row in reverse order
    for (ba::bwtint_t k = 0; k <= n; ++k) rows[k] = n - k;
    ba::bwt_sa_batch(ix.bwt, rows.data(), (int64_t)rows.size(), out.data());
    for (ba::bwtint_t k = 0; k <= n; ++k) REQUIRE(out[k] == want[n - k]);

    // empty batch
    ba::bwt_sa_batch(ix.bwt, nullptr, 0, nullptr);

    // random batches: sizes around the lane count, random order, duplicates, runs of row 0
    uint32_t state = 17;
    auto rnd = [&](uint32_t m) { state = state * 1103515245u + 12345u; return (state >> 8) % m; };
    const int L = SA_RESOLVE_LANES_DEFAULT; // bwt_sa_batch's lane count
    const int sizes[] = {1, 2, 7, L - 1, L, L + 1, 2 * L - 1, 2 * L, 2 * L + 1, 500, 3000};
    for (int it = 0; it < 200; ++it) {
        const int sz = sizes[it % (int)(sizeof(sizes) / sizeof(sizes[0]))];
        std::vector<ba::bwtint_t> r((size_t)sz), o((size_t)sz, 12345);
        for (int i = 0; i < sz; ++i) {
            const uint32_t kind = rnd(10);
            if (kind == 0) r[i] = 0;
            else if (kind == 1) r[i] = n;
            else if (kind == 2 && i > 0) r[i] = r[rnd((uint32_t)i)];
            else r[i] = rnd((uint32_t)(n + 1));
        }
        ba::bwt_sa_batch(ix.bwt, r.data(), sz, o.data());
        for (int i = 0; i < sz; ++i) REQUIRE_MESSAGE(o[i] == want[r[i]], "batch " << it << " index " << i);
    }
    for (int it = 0; it < 100; ++it) { // in place, checked against a copy of the rows
        const int sz = sizes[it % (int)(sizeof(sizes) / sizeof(sizes[0]))];
        std::vector<ba::bwtint_t> r((size_t)sz);
        for (int i = 0; i < sz; ++i) r[i] = rnd(4) == 0 ? 0 : rnd((uint32_t)(n + 1));
        const std::vector<ba::bwtint_t> r0 = r;
        ba::bwt_sa_batch(ix.bwt, r.data(), sz, r.data());
        for (int i = 0; i < sz; ++i) REQUIRE_MESSAGE(r[i] == want[r0[i]], "in-place batch " << it << " index " << i);
    }
}

TEST_CASE("aln_bwt: bwt_from_fmi refuses an index in the compact or low-memory layout"
          * doctest::test_suite("unit/aln_bwt")) {
    // aln's occ functions read the file's 64-byte checkpoints; the compact layout holds 32-byte
    // records there, so every count would be wrong without a diagnostic.
    std::string contig;
    uint32_t state = 20261211u;
    for (int i = 0; i < 701; ++i) {
        state = state * 1664525u + 1013904223u;
        contig += "ACGT"[state >> 30];
    }
    bwa_tests::TempIndex base({{"g1", contig}});
    bwa_tests::TempDir dir{"aln_bwt_layout"};
    const std::string err = dir.file("err");
    for (bool compact : {false, true}) {
        CAPTURE(compact);
        const int status = bwa_tests::run_in_child(
            [&] {
                FMI_search f(base.prefix().c_str());
                f.set_compact_occ(compact);
                f.load_index(/*load_pac=*/false, /*n_threads=*/1, /*build_seed_jump=*/false);
                ba::bwt_t *bwt = ba::bwt_from_fmi(&f);
                ba::bwt_destroy(bwt);
                _exit(0);
            },
            err.c_str());
        if (compact) {
            REQUIRE(WIFSIGNALED(status));
            CHECK(WTERMSIG(status) == SIGABRT);
            CHECK(dir.read("err").find("aln needs the default index layout") != std::string::npos);
        } else {
            REQUIRE(WIFEXITED(status));
            CHECK(WEXITSTATUS(status) == 0);
        }
    }
}
