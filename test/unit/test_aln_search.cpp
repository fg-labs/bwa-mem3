// Unit tests for the bwa backtracking search port (src/aln/bwtgap.{h,cpp}, bwtaln.cpp).
//
// The reads come from the shared synthetic reference (aln_test_ref.h) through the
// ported FASTQ reader, so they have bwa's in-memory form (seq reversed, rseq reverse
// complemented). The byte-for-byte comparison against stock `bwa aln` .sai output is
// test/regression/aln_sai_parity.sh; these cases pin the search's behaviour on a
// reference small enough to reason about.

#include "doctest/doctest.h"

#include "aln_test_ref.h"
#include "run_in_child.h"
#include "../../src/FMI_search.h"
#include "../../src/aln/aln_bwt.h"
#include "../../src/aln/bwaseqio.h"
#include "../../src/aln/bwtgap.h"
#include "../../src/bwa.h"

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <initializer_list>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <tuple>
#include <random>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#include <pthread.h>
#include <unistd.h>

namespace {

namespace ba = bwa_aln;

struct SearchIndex {
    bwa_tests::TempDir tmp_dir{"aln_search_unit"}; // removed only by the process that made it
    std::string dir = tmp_dir.path(), prefix;
    std::unique_ptr<FMI_search> fmi;
    ba::bwt_t *bwt = nullptr;

    SearchIndex() : SearchIndex(aln_test::test_contigs()) {}
    explicit SearchIndex(const std::vector<std::pair<std::string, std::string>> &contigs)
    {
        prefix = dir + "/" + dir.substr(dir.rfind('/') + 1) + ".fa";
        REQUIRE(aln_test::write_test_fasta(prefix, contigs));
        REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
        fmi.reset(new FMI_search(prefix.c_str()));
        fmi->load_index(false, 1, /*build_seed_jump=*/false);  // as main_aln loads it
        bwt = ba::bwt_from_fmi(fmi.get());
        tmp_dir.remove(); // loaded: the cases need only the in-memory index
    }
    ~SearchIndex()
    {
        ba::bwt_destroy(bwt);
        fmi.reset();
    }
};

SearchIndex &index_fixture()
{
    static SearchIndex idx;
    return idx;
}

// A reference with a diverged copy: p2 is p1[50:350] with a 1-bp deletion (at p1 150), a 1-bp
// insertion (after p1 250) and two mismatches (p1 100 and 300), so one read can align exactly or
// with mismatches to p1 and with a gap to p2.
std::vector<std::pair<std::string, std::string>> paralog_contigs()
{
    uint32_t st = 77;
    std::string p1 = aln_test::lcg_dna(st, 400), p3 = aln_test::lcg_dna(st, 300);
    std::string c = p1.substr(50, 300); // c[i] = p1[50 + i]
    auto other = [](char b) { return b == 'A' ? 'C' : 'A'; };
    c[250] = other(c[250]);                  // p1 300
    c.insert(201, 1, other(c[200]));         // after p1 250
    c.erase(100, 1);                         // p1 150
    c[50] = other(c[50]);                    // p1 100
    return {{"p1", p1}, {"p2", c}, {"p3", p3}};
}

SearchIndex &paralog_fixture()
{
    static SearchIndex idx(paralog_contigs());
    return idx;
}

// Reads for a batch, loaded through bwa_read_seq from a FASTQ in the batch's own scratch
// directory (removed with the file on destruction).
struct Batch {
    bwa_tests::TempDir dir{"aln_search_fq"};
    ba::bwa_seq_t *seqs = nullptr;
    int n = 0;
    explicit Batch(const std::vector<std::string> &reads)
    {
        std::string text;
        for (size_t i = 0; i < reads.size(); ++i)
            text += "@r" + std::to_string(i) + "\n" + reads[i] + "\n+\n" + std::string(reads[i].size(), 'I') + "\n";
        dir.write("r.fq", text); // throws on a short write
        ba::bwa_seqio_t *bs = ba::bwa_seq_open(dir.file("r.fq").c_str());
        REQUIRE(bs != nullptr);
        seqs = ba::bwa_read_seq(bs, 0x40000, &n, 0, 0);
        ba::bwa_seq_close(bs);
        REQUIRE(n == (int)reads.size());
    }
    ~Batch() { ba::bwa_free_read_seq(n, seqs); }
    Batch(const Batch &) = delete;
    Batch &operator=(const Batch &) = delete;
};

ba::gap_opt_t make_opt(int max_diff, int max_gapo)
{
    ba::gap_opt_t *o = ba::gap_init_opt();
    ba::gap_opt_t opt = *o;
    free(o);
    opt.max_diff = max_diff;
    opt.fnr = -1.0; // fixed number of differences, as `-n INT`
    opt.max_gapo = max_gapo;
    return opt;
}

const std::string &c1() { static const std::string s = aln_test::test_contigs()[0].second; return s; }

// 32-mer well outside the c1/c2 reverse-complement copy (c1[100:400]).
std::string exact32() { return c1().substr(450, 32); }

// 40-mer with c1[480] deleted: a 1-bp deletion in the read relative to the reference.
std::string deletion40() { return c1().substr(460, 20) + c1().substr(481, 20); }

// Checks that alignment `a` is a single SA row placing the read on the forward strand of c1 at
// 0-based `start`, covering `span` reference bases. The index text is the forward strand followed
// by its reverse complement (l_pac bases each, c1 first). bwa aln searches the read reversed, so a
// read that matches the forward strand is found in the reverse-complement half, at row value
// 2 * l_pac - (start + span); bwa_sa2pos maps that back with strand = !is_rev. A reverse-strand
// read would be found in the forward half.
void check_planted(const ba::bwt_t *bwt, const ba::bwt_aln1_t &a, int64_t start, int64_t span)
{
    REQUIRE(a.l == a.k);
    const int64_t l_pac = (int64_t)bwt->seq_len / 2, sa = (int64_t)ba::bwt_sa(bwt, a.k);
    CAPTURE(sa);
    CHECK(sa >= l_pac); // a forward-strand hit
    CHECK(sa == 2 * l_pac - (start + span));
}

bool same_aln(const ba::bwt_aln1_t &a, const ba::bwt_aln1_t &b)
{
    return a.n_mm == b.n_mm && a.n_gapo == b.n_gapo && a.n_gape == b.n_gape && a.score == b.score
        && a.n_ins == b.n_ins && a.n_del == b.n_del && a.k == b.k && a.l == b.l;
}

} // namespace

TEST_CASE("aln_search: priority stack bounds saturate without overflowing"
          * doctest::test_suite("unit/aln_search")) {
    ba::gap_opt_t opt = make_opt(3, 0);
    opt.s_mm = 1 << 30;
    ba::gap_stack_t *stack = ba::gap_init_stack(3, 0, 6, &opt);
    CHECK(stack->n_stacks == 2048);
    ba::gap_destroy_stack(stack);
    opt.s_mm = 1024;
    stack = ba::gap_init_stack(3, 0, 6, &opt);
    CHECK(stack->n_stacks == 2048);
    ba::gap_destroy_stack(stack);
    opt.s_mm = 3;
    stack = ba::gap_init_stack(3, 0, 6, &opt);
    CHECK(stack->n_stacks == 51);
    ba::gap_destroy_stack(stack);
    opt.s_mm = 2047;
    opt.s_gapo = opt.s_gape = 0;
    stack = ba::gap_init_stack(0, 0, 0, &opt);
    CHECK(stack->n_stacks == 2047);
    ba::gap_destroy_stack(stack);
    opt.s_mm = 2048;
    stack = ba::gap_init_stack(0, 0, 0, &opt);
    CHECK(stack->n_stacks == 2048);
    ba::gap_destroy_stack(stack);
    opt.s_mm = opt.s_gapo = opt.s_gape = INT_MAX;
    stack = ba::gap_init_stack(INT_MAX, INT_MAX, INT_MAX, &opt);
    CHECK(stack->n_stacks == 2048);
    ba::gap_destroy_stack(stack);
}

TEST_CASE("aln_search: chunked stack bounds saturate like the priority stack"
          * doctest::test_suite("unit/aln_search")) {
    // The interleaved search uses gap_cstack_t, so its bound must follow gap_init_stack's.
    struct Case { int s_mm, s_gapo, s_gape, mm, gapo, gape, want; };
    const Case cases[] = {
        {1 << 30, 11, 4, 3, 0, 6, 2048}, {1024, 11, 4, 3, 0, 6, 2048}, {3, 11, 4, 3, 0, 6, 51},
        {2047, 0, 0, 0, 0, 0, 2047},     {2048, 0, 0, 0, 0, 0, 2048},
        {INT_MAX, INT_MAX, INT_MAX, INT_MAX, INT_MAX, INT_MAX, 2048},
    };
    ba::gap_pool_t pool;
    ba::gap_init_pool(&pool, 4);
    for (const Case &c : cases) {
        ba::gap_opt_t opt = make_opt(3, 0);
        opt.s_mm = c.s_mm; opt.s_gapo = c.s_gapo; opt.s_gape = c.s_gape;
        ba::gap_stack_t *ref = ba::gap_init_stack(c.mm, c.gapo, c.gape, &opt);
        ba::gap_cstack_t *stack = ba::gap_init_cstack(c.mm, c.gapo, c.gape, &opt, &pool);
        CHECK(stack->n_stacks == c.want);
        CHECK(stack->n_stacks == ref->n_stacks);
        ba::gap_destroy_cstack(stack);
        ba::gap_destroy_stack(ref);
    }
    ba::gap_destroy_pool(&pool);
}

TEST_CASE("aln_search: exact 32-mer from c1 gives one hit, score 0, n_mm 0"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    Batch b({exact32()});
    ba::gap_opt_t opt = make_opt(2, 1);
    ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 1);
    REQUIRE(b.seqs[0].n_aln == 1);
    const ba::bwt_aln1_t &a = b.seqs[0].aln[0];
    CHECK((int)a.score == 0);
    CHECK((int)a.n_mm == 0);
    CHECK((int)a.n_gapo == 0);
    CHECK(a.l - a.k + 1 == 1);
    check_planted(ix.bwt, a, 450, 32);
    CHECK((int)b.seqs[0].type == BWA_TYPE_NO_MATCH);
    CHECK(b.seqs[0].sa == 0);
    CHECK((uint64_t)b.seqs[0].c1 == 0);
    CHECK((uint64_t)b.seqs[0].c2 == 0);
}

TEST_CASE("aln_search: one planted mismatch gives n_mm 1 at -n 2"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    std::string r = exact32();
    r[16] = r[16] == 'A' ? 'C' : 'A';
    Batch b({r});
    ba::gap_opt_t opt = make_opt(2, 1);
    ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 1);
    REQUIRE(b.seqs[0].n_aln >= 1);
    CHECK((int)b.seqs[0].aln[0].n_mm == 1);
    CHECK((int)b.seqs[0].aln[0].n_gapo == 0);
    CHECK((int)b.seqs[0].aln[0].score == opt.s_mm);
    check_planted(ix.bwt, b.seqs[0].aln[0], 450, 32);
}

TEST_CASE("aln_search: one planted 1-bp deletion found with -o 1, not with -o 0"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    Batch with_gap({deletion40()});
    ba::gap_opt_t o1 = make_opt(2, 1);
    ba::aln_search_batch(ix.bwt, with_gap.n, with_gap.seqs, &o1, 1);
    REQUIRE(with_gap.seqs[0].n_aln >= 1);
    CHECK((int)with_gap.seqs[0].aln[0].n_gapo == 1);
    CHECK((int)with_gap.seqs[0].aln[0].n_del == 1);
    CHECK((int)with_gap.seqs[0].aln[0].n_mm == 0);
    check_planted(ix.bwt, with_gap.seqs[0].aln[0], 460, 41);

    Batch no_gap({deletion40()});
    ba::gap_opt_t o0 = make_opt(2, 0);
    ba::aln_search_batch(ix.bwt, no_gap.n, no_gap.seqs, &o0, 1);
    CHECK(no_gap.seqs[0].n_aln == 0);
}

TEST_CASE("aln_search: AC-repeat read gives c1 > 1 (the repeat type is set later, in aln2seq)"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    std::string r;
    for (int i = 0; i < 16; ++i) r += "AC";
    Batch b({r});
    ba::gap_opt_t opt = make_opt(2, 1);
    ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 1);
    REQUIRE(b.seqs[0].n_aln >= 1);
    // The search records the number of top hits as the SA interval's width; bwa's
    // c1 is that sum over the best-scoring alignments (computed after the search).
    uint64_t top = 0;
    for (int i = 0; i < b.seqs[0].n_aln; ++i)
        if (b.seqs[0].aln[i].score == b.seqs[0].aln[0].score)
            top += b.seqs[0].aln[i].l - b.seqs[0].aln[i].k + 1;
    // c3 is 64 x "AC" (128 bp), so a 32-mer "ACAC..." starts at every even offset 0..96: 49
    // places, all with zero differences; no other contig holds it.
    CHECK(top == 49);
}

TEST_CASE("aln_search: max_gapo cap uses the batch's longest read"
          * doctest::test_suite("unit/aln_search")) {
    // Stock formula (bwtaln.c): the differences allowed for an l-bp read at error rate
    // 0.02 and miss probability 0.04. Evaluated on paper: 20 bp -> 2, 100 bp -> 5.
    CHECK(ba::bwa_cal_maxdiff(20, BWA_AVG_ERR, 0.04) == 2);
    CHECK(ba::bwa_cal_maxdiff(100, BWA_AVG_ERR, 0.04) == 5);

    ba::gap_opt_t opt = make_opt(-1, 4);
    opt.fnr = 0.04;
    opt.max_diff = -1;
    opt.max_gapo = 4; // `-n 0.04 -o 4`

    const std::string r20 = c1().substr(450, 20), r100 = c1().substr(480, 100);
    Batch alone(std::vector<std::string>{r20});
    Batch mixed(std::vector<std::string>{r20, r100});
    Batch longer(std::vector<std::string>{r100});

    // The cap follows the longest read of the batch handed to the search, not the read
    // being searched: 2 for the lone 20 bp read, 4 once a 100 bp read shares its batch.
    CHECK(ba::aln_batch_max_gapo(alone.n, alone.seqs, &opt) == 2);
    CHECK(ba::aln_batch_max_gapo(mixed.n, mixed.seqs, &opt) == 4);
    CHECK(ba::aln_batch_max_gapo(longer.n, longer.seqs, &opt) == 4);
    // A smaller -o is never raised, and a fixed -n bounds it independent of the batch.
    opt.max_gapo = 1;
    CHECK(ba::aln_batch_max_gapo(mixed.n, mixed.seqs, &opt) == 1);
    opt.fnr = -1.0; opt.max_diff = 3; opt.max_gapo = 4;
    CHECK(ba::aln_batch_max_gapo(alone.n, alone.seqs, &opt) == 3);
    CHECK(ba::aln_batch_max_gapo(mixed.n, mixed.seqs, &opt) == 3);

    SearchIndex &ix = index_fixture();
    // The cap is applied through the search: with the same options the short read's
    // result does not depend on who shares its batch (its own differences allowed,
    // bwa_cal_maxdiff(20) == 2, bound it first), and the 20 bp read with two
    // 1-bp deletions is found in both.
    std::string two_del = c1().substr(450, 8) + c1().substr(459, 10) + c1().substr(470, 12);
    opt = make_opt(-1, 4);
    opt.fnr = 0.04; opt.max_diff = -1; opt.max_gapo = 4; opt.indel_end_skip = 5;
    Batch a2(std::vector<std::string>{two_del});
    Batch m2(std::vector<std::string>{two_del, r100});
    ba::aln_search_batch(ix.bwt, a2.n, a2.seqs, &opt, 1);
    ba::aln_search_batch(ix.bwt, m2.n, m2.seqs, &opt, 1);
    CHECK(a2.seqs[0].n_aln >= 1); // found (with two gap opens) in both
    REQUIRE(a2.seqs[0].n_aln == m2.seqs[0].n_aln);
    for (int i = 0; i < a2.seqs[0].n_aln; ++i) CHECK(same_aln(a2.seqs[0].aln[i], m2.seqs[0].aln[i]));
}

TEST_CASE("aln_search: name/seq/rseq/qual survive the search unchanged"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    std::string mm = exact32();
    mm[10] = mm[10] == 'G' ? 'T' : 'G';
    Batch b({exact32(), mm, deletion40()});
    struct Snap { std::string name, seq, rseq, qual; };
    std::vector<Snap> before;
    for (int i = 0; i < b.n; ++i) {
        const ba::bwa_seq_t &s = b.seqs[i];
        before.push_back({s.name, std::string((const char *)s.seq, s.len),
                          std::string((const char *)s.rseq, s.len),
                          std::string((const char *)s.qual, s.len)});
    }
    ba::gap_opt_t opt = make_opt(2, 1);
    ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 2);
    for (int i = 0; i < b.n; ++i) {
        const ba::bwa_seq_t &s = b.seqs[i];
        REQUIRE(s.name != nullptr);
        REQUIRE(s.seq != nullptr);
        REQUIRE(s.rseq != nullptr);
        REQUIRE(s.qual != nullptr);
        CHECK(before[i].name == s.name);
        CHECK(before[i].seq == std::string((const char *)s.seq, s.len));
        CHECK(before[i].rseq == std::string((const char *)s.rseq, s.len));
        CHECK(before[i].qual == std::string((const char *)s.qual, s.len));
    }
}

TEST_CASE("aln_search: n_threads 1 and 4 give identical aln arrays"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    // 300 reads, several ALN_CLAIM_CHUNKs, so that -t 4 splits them among the threads
    std::vector<std::string> reads;
    for (int i = 0; i < 300; ++i) {
        std::string r = c1().substr((i * 13) % 520, 32 + (i % 5));
        if (i % 3 == 1) r[12] = r[12] == 'A' ? 'T' : 'A';
        if (i % 7 == 2) r = deletion40();
        if (i % 11 == 3) { r.clear(); for (int j = 0; j < 16; ++j) r += "AC"; }
        reads.push_back(r);
    }
    Batch one(reads), four(reads);
    ba::gap_opt_t opt = make_opt(2, 1);
    ba::aln_search_batch(ix.bwt, one.n, one.seqs, &opt, 1);
    ba::aln_search_batch(ix.bwt, four.n, four.seqs, &opt, 4);
    int found = 0;
    for (int i = 0; i < one.n; ++i) {
        REQUIRE(one.seqs[i].n_aln == four.seqs[i].n_aln);
        found += one.seqs[i].n_aln > 0;
        for (int j = 0; j < one.seqs[i].n_aln; ++j) CHECK(same_aln(one.seqs[i].aln[j], four.seqs[i].aln[j]));
    }
    CHECK(found > 20); // the comparison is not vacuous
}

// ---------------------------------------------------------------------------------------
// bwt_match_gap (upstream's loop) and gap_job_start/gap_job_run (the resumable copy the
// aligner runs) must give the same hits for the same read and options.

namespace {

struct GapResult {
    std::vector<ba::bwt_aln1_t> aln;
    long exact_yields = 0; // gap_job_run calls that stopped inside an exact-match tail
    int max_entries = 0; // job only: the most entries its stack held
};

// Prepares one read as bwa_cal_sa_reg_gap does, then runs it through both loops.
// `codes` are nt4 codes (4 = N); the search takes the complemented read.
// `batch_max_gapo` >= 0 is the driver's batch-wide cap on max_gapo (aln_batch_max_gapo);
// -1 caps it with this read's own max_diff.
// `pool_keep` is the job stack's pool cap (free chunks kept); production uses ALN_POOL_KEEP.
void both_loops(const ba::bwt_t *bwt, const std::vector<uint8_t> &codes, const ba::gap_opt_t &base,
                GapResult &ref, GapResult &job, int batch_max_gapo = -1, int pool_keep = ba::ALN_POOL_KEEP)
{
    const int len = (int)codes.size();
    ba::gap_opt_t opt = base;
    if (opt.fnr > 0.0) opt.max_diff = ba::bwa_cal_maxdiff(len, BWA_AVG_ERR, opt.fnr);
    if (batch_max_gapo >= 0) opt.max_gapo = batch_max_gapo;
    else if (opt.max_diff < opt.max_gapo) opt.max_gapo = opt.max_diff;
    ba::gap_opt_t ropt = opt;
    ropt.seed_len = opt.seed_len < len ? opt.seed_len : 0x7fffffff;

    std::vector<ba::bwt_width_t> w(len + 1), seed_w(opt.seed_len + 1);
    std::vector<uint8_t> cseq(len + 1);
    ba::bwt_cal_width(bwt, len, codes.data(), w.data());
    if (len > opt.seed_len)
        ba::bwt_cal_width(bwt, opt.seed_len, codes.data() + (len - opt.seed_len), seed_w.data());
    for (int k = 0; k < len; ++k) cseq[k] = codes[k] > 3 ? 4 : 3 - codes[k];
    ba::bwt_width_t *sw = len <= opt.seed_len ? nullptr : seed_w.data();

    ba::gap_stack_t *st1 = ba::gap_init_stack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt);
    int n1 = 0;
    ba::bwt_aln1_t *a1 = ba::bwt_match_gap(const_cast<ba::bwt_t *>(bwt), len, cseq.data(), w.data(), sw, &ropt, &n1, st1);
    ref.aln.assign(a1, a1 + n1);
    free(a1);
    ba::gap_destroy_stack(st1);

    // gap_shadow narrows the widths in place while a search runs, so the job gets fresh ones
    ba::bwt_cal_width(bwt, len, codes.data(), w.data());
    if (len > opt.seed_len)
        ba::bwt_cal_width(bwt, opt.seed_len, codes.data() + (len - opt.seed_len), seed_w.data());
    ba::gap_job_t j;
    memset(&j, 0, sizeof j);
    j.opt = ropt;
    j.len = len;
    j.seq = cseq.data();
    j.width = w.data();
    j.seed_width = sw;
    ba::gap_pool_t pool;
    ba::gap_init_pool(&pool, pool_keep);
    j.stack = ba::gap_init_cstack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt, &pool);
    if (!ba::gap_job_start(&j, bwt)) {
        int guard = 0;
        while (!ba::gap_job_run(&j, bwt)) {
            REQUIRE(++guard < 100000000);
            job.exact_yields += j.pending == ba::JOB_EXACT;
        }
    }
    // a finished job has given every chunk back: none in use, at most pool_keep kept
    CHECK(j.stack->n_entries == 0);
    CHECK(pool.n_alloc == pool.n_free);
    CHECK(pool.n_free <= pool_keep);
    job.aln.assign(j.aln, j.aln + j.n_aln);
    job.max_entries = j.max_entries;
    free(j.aln);
    ba::gap_destroy_cstack(j.stack);
    ba::gap_destroy_pool(&pool);
    CHECK(pool.n_alloc == 0);
}

std::vector<uint8_t> to_codes(const std::string &s)
{
    // bwa_read_seq keeps the read reversed in `seq`; the search complements that copy
    std::vector<uint8_t> v;
    for (auto it = s.rbegin(); it != s.rend(); ++it)
        v.push_back(*it == 'A' ? 0 : *it == 'C' ? 1 : *it == 'G' ? 2 : *it == 'T' ? 3 : 4);
    return v;
}

} // namespace

TEST_CASE("aln_search: gap_job_run gives the same hits as bwt_match_gap"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    auto contigs = aln_test::test_contigs();
    const std::string &s1 = contigs[0].second, &s2 = contigs[1].second;
    auto flip = [](std::string r, size_t i) { r[i] = r[i] == 'A' ? 'T' : 'A'; return r; };

    std::vector<std::string> reads;
    reads.push_back("");                                    // length 0
    reads.push_back("A");                                   // length 1
    reads.push_back(s1.substr(10, 5));                      // short
    reads.push_back(s1.substr(450, 32));                    // exact
    reads.push_back(s1.substr(200, 36));                    // in the reverse-complement copy
    for (int i = 0; i < 12; ++i) {                          // mismatches
        std::string r = s1.substr(i * 40, 30 + i);
        reads.push_back(flip(r, 5));
        reads.push_back(flip(flip(r, 3), r.size() - 4));
        reads.push_back(flip(flip(flip(r, 2), 11), r.size() - 3));
    }
    reads.push_back(s1.substr(30, 20) + s1.substr(52, 20));           // 2 bp deletion
    reads.push_back(s1.substr(30, 20) + "GG" + s1.substr(50, 20));    // insertion
    reads.push_back(s1.substr(300, 25) + s1.substr(327, 30));         // 2 bp deletion, longer
    reads.push_back(s1.substr(100, 24) + "T" + s1.substr(125, 24));   // deletion plus context
    reads.push_back(s1.substr(400, 18) + "ACA" + s1.substr(418, 20)); // insertion plus mismatch below
    reads.push_back(flip(s1.substr(400, 18) + "ACA" + s1.substr(418, 20), 30));
    {   // N-heavy
        std::string r = s1.substr(60, 40);
        for (size_t i : {3, 9, 10, 17, 25, 33}) r[i] = 'N';
        reads.push_back(r);
        reads.push_back(std::string(30, 'N'));
        reads.push_back("N" + s1.substr(70, 30));
        reads.push_back(s1.substr(70, 30) + "N");
        reads.push_back(s2.substr(290, 40));                // spans the N run of the reference
    }
    {   // tandem repeats: many equal suffixes
        std::string r;
        for (int i = 0; i < 16; ++i) r += "AC";
        reads.push_back(r);
        reads.push_back(flip(r, 9));
        reads.push_back(r.substr(0, 11));
    }
    {   // the exact-match tail (no differences left): reads with an N (which force a width restart,
        // so none reaches the tail with an N still ahead), a miss part-way, long tails
        std::string r = s1.substr(500, 40);
        for (size_t n : {1, 6, 20, 33, 38}) {
            std::string a = r; a[n] = 'N';
            reads.push_back(a);
            reads.push_back(flip(a, n < 20 ? 30 : 4));
            reads.push_back(flip(flip(a, n < 20 ? 30 : 4), 15));
        }
        uint32_t x = 12345;
        for (int t = 0; t < 6; ++t) { // not in the reference: every tail misses
            std::string q;
            for (int i = 0; i < 28 + 4 * t; ++i) { x = x * 1103515245u + 12345u; q += "ACGT"[(x >> 16) & 3]; }
            reads.push_back(q);
            reads.push_back(s1.substr(410 + 7 * t, 18) + q.substr(0, 10 + t)); // matches, then misses
        }
        reads.push_back(flip(s1.substr(420, 150), 75));     // a long tail
        reads.push_back(flip(flip(s1.substr(470, 90), 3), 85));
    }

    struct Case { const char *name; int max_diff; int max_gapo; int max_entries; int max_top2; int mode_or; int seed_len; int max_seed_diff; double fnr; };
    const Case cases[] = {
        {"defaults",       -1, 1, 2000000, 30,         0,                 32, 2, 0.04},
        {"fixed -n 3 -o 2", 3, 2, 2000000, 30,         0,                 32, 2, -1.0},
        {"tiny -m",        -1, 1, 5,       30,         0,                 32, 2, 0.04},
        {"-m 1",            3, 1, 1,       30,         0,                 32, 2, -1.0},
        {"-m 3",            3, 2, 3,       30,         0,                 32, 2, -1.0},
        {"-m 10",           3, 2, 10,      30,         0,                 32, 2, -1.0},
        {"-m 40",           4, 2, 40,      30,         0,                 32, 2, -1.0},
        {"small -R",       -1, 1, 2000000, 1,          0,                 32, 2, 0.04},
        {"-R 0",            3, 1, 2000000, 0,          0,                 32, 2, -1.0},
        {"NONSTOP",         3, 2, 2000000, 0x7fffffff, BWA_MODE_NONSTOP,  32, 2, -1.0},
        {"NONSTOP -n 0.04",-1, 1, 2000000, 0x7fffffff, BWA_MODE_NONSTOP,  32, 2, 0.04},
        {"short seed",      3, 1, 2000000, 30,         0,                 12, 1, -1.0},
        {"aDNA-like",      -1, 2, 2000000, 30,         0,                 1024, 2, 0.04},
        {"-L log gap",      3, 2, 2000000, 30,         BWA_MODE_LOGGAP,   32, 2, -1.0},
        {"-n 0",            0, 1, 2000000, 30,         0,                 32, 2, -1.0}, // root entry runs as an exact tail
    };
    long compared = 0, with_hits = 0, exact_yields = 0;
    for (const Case &c : cases) {
        ba::gap_opt_t *o = ba::gap_init_opt();
        ba::gap_opt_t opt = *o;
        free(o);
        opt.max_diff = c.max_diff;
        opt.fnr = (float)c.fnr;
        opt.max_gapo = c.max_gapo;
        opt.max_entries = c.max_entries;
        opt.max_top2 = c.max_top2;
        opt.mode |= c.mode_or;
        opt.seed_len = c.seed_len;
        opt.max_seed_diff = c.max_seed_diff;
        for (size_t i = 0; i < reads.size(); ++i) {
            INFO("case " << std::string(c.name) << ", read " << i << " (" << reads[i] << ")");
            GapResult ref, job;
            both_loops(ix.bwt, to_codes(reads[i]), opt, ref, job);
            REQUIRE(ref.aln.size() == job.aln.size());
            for (size_t k = 0; k < ref.aln.size(); ++k) CHECK(same_aln(ref.aln[k], job.aln[k]));
            ++compared;
            with_hits += !ref.aln.empty();
            exact_yields += job.exact_yields;
        }
    }
    CHECK(compared > 400);
    CHECK(with_hits > compared / 4); // not vacuous
    CHECK(exact_yields > compared); // the exact-match tails yield (one stop per base), not run in one call
}

// gap_job_run runs an exact-match tail one base per call. With no difference allowed (-n 0) the
// root entry is itself the tail: each call stops before the next base, so the stops count down
// from the read's length to its first base, one per call, and only then is the hit recorded.
TEST_CASE("aln_search: an exact-match tail advances one base per gap_job_run call"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    const std::string read = aln_test::test_contigs()[0].second.substr(450, 40); // once in the reference
    const std::vector<uint8_t> codes = to_codes(read);
    const int len = (int)codes.size();
    ba::gap_opt_t *o = ba::gap_init_opt();
    ba::gap_opt_t opt = *o;
    free(o);
    opt.max_diff = 0;
    opt.fnr = -1.0;
    opt.max_gapo = 0;
    opt.seed_len = 0x7fffffff; // no seed region, as bwa_cal_sa_reg_gap sets for a read within the seed length

    std::vector<ba::bwt_width_t> w(len + 1);
    std::vector<uint8_t> cseq(len + 1);
    ba::bwt_cal_width(ix.bwt, len, codes.data(), w.data());
    for (int k = 0; k < len; ++k) cseq[k] = codes[k] > 3 ? 4 : 3 - codes[k];
    ba::gap_job_t j;
    memset(&j, 0, sizeof j);
    j.opt = opt;
    j.len = len;
    j.seq = cseq.data();
    j.width = w.data();
    j.seed_width = nullptr;
    ba::gap_pool_t pool;
    ba::gap_init_pool(&pool, 64);
    j.stack = ba::gap_init_cstack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt, &pool);
    REQUIRE(ba::gap_job_start(&j, ix.bwt) == 0);
    std::vector<int> stops;
    while (!ba::gap_job_run(&j, ix.bwt)) {
        REQUIRE(stops.size() < 1000);
        REQUIRE(j.pending == ba::JOB_EXACT); // at -n 0 nothing is expanded: every stop is in the tail
        CHECK(j.n_aln == 0);                 // the hit comes only after the last base
        stops.push_back(j.i);
    }
    REQUIRE((int)stops.size() == len); // one stop per base, so no call did two
    for (int k = 0; k < len; ++k) CHECK(stops[k] == len - k);
    REQUIRE(j.n_aln == 1);
    CHECK((int)j.aln[0].n_mm == 0);
    CHECK((int)j.aln[0].score == 0);
    CHECK(j.aln[0].l == j.aln[0].k); // a single occurrence
    free(j.aln);
    ba::gap_destroy_cstack(j.stack);
    ba::gap_destroy_pool(&pool);
}

// Stack-heavy searches: many differences allowed (NONSTOP keeps every branch alive), so the job's
// stack holds thousands of entries spread over its buckets, buckets drain and refill, chunks
// cross between buckets through the pool, and -m caps fall on and around the chunk size. Small
// pool caps make the pool free chunks it cannot keep. One case per option set (the slowest split by
// reads), so that each stays short.
struct LargeStackCase {
    const char *name;
    int max_diff, max_gapo, max_gape, max_entries, mode_or, pool_keep;
    size_t lo, hi; // the reads of large_stack_reads() this case runs, [lo, hi)
};
struct LargeStackStats { long compared = 0, with_hits = 0, big = 0, capped = 0, max_seen = 0; };

static const std::vector<std::string> &large_stack_reads()
{
    static const std::vector<std::string> reads = [] {
        auto contigs = aln_test::test_contigs();
        const std::string &s1 = contigs[0].second, &s2 = contigs[1].second;
        auto flip = [](std::string r, size_t i) { r[i] = r[i] == 'A' ? 'T' : 'A'; return r; };
        std::vector<std::string> v;
        uint32_t x = 4242;
        auto rnd = [&x](uint32_t n) { x = x * 1103515245u + 12345u; return (x >> 16) % n; };
        for (int t = 0; t < 16; ++t) {
            int len = 40 + (int)rnd(60);
            const std::string &src = t & 1 ? s2 : s1;
            std::string r = src.substr(rnd((uint32_t)(src.size() - len)), len);
            for (int f = 0; f < t % 4; ++f) r = flip(r, rnd(len));
            v.push_back(r);
            std::string q;
            for (int k = 0; k < len; ++k) q += "ACGT"[rnd(4)];
            v.push_back(q);
        }
        { std::string r; for (int i = 0; i < 25; ++i) r += "AC"; v.push_back(flip(r, 20)); }
        return v;
    }();
    return reads;
}

static LargeStackStats large_stack_run(const LargeStackCase &c)
{
    SearchIndex &ix = index_fixture();
    const int C = ba::GAP_CHUNK_ENTRIES;
    const std::vector<std::string> &reads = large_stack_reads();
    LargeStackStats st;
    ba::gap_opt_t opt = make_opt(c.max_diff, c.max_gapo);
    opt.max_gape = c.max_gape;
    opt.max_entries = c.max_entries;
    opt.mode |= c.mode_or;
    opt.max_top2 = c.mode_or & BWA_MODE_NONSTOP ? 0x7fffffff : opt.max_top2;
    for (size_t i = c.lo; i < reads.size() && i < c.hi; ++i) {
        INFO("case " << std::string(c.name) << ", read " << i << " (" << reads[i] << ")");
        GapResult ref, job;
        both_loops(ix.bwt, to_codes(reads[i]), opt, ref, job, -1, c.pool_keep);
        REQUIRE(ref.aln.size() == job.aln.size());
        for (size_t k = 0; k < ref.aln.size(); ++k) CHECK(same_aln(ref.aln[k], job.aln[k]));
        ++st.compared;
        st.with_hits += !ref.aln.empty();
        st.big += job.max_entries > 4 * C;
        if (job.max_entries > st.max_seen) st.max_seen = job.max_entries;
        st.capped += job.max_entries > c.max_entries;
    }
    // each case reaches what it is there for: an -m case stops on its cap at least once, and
    // an uncapped NONSTOP case builds a stack of more than 4 chunks at least once
    INFO("case " << std::string(c.name) << ": stopped by -m " << st.capped << ", over 4 chunks " << st.big
         << ", largest stack " << st.max_seen << ", with hits " << st.with_hits << " of " << st.compared);
    if (c.max_entries < 2000000) CHECK(st.capped > 0);
    else if (c.mode_or & BWA_MODE_NONSTOP) CHECK(st.big > 0);
    if (c.max_entries > 1) CHECK(st.with_hits > st.compared / 4); // not vacuous (-m 1 stops every read)
    return st;
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-n 5 -o 2 NONSTOP)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-n 5 -o 2 NONSTOP", 5, 2, 6, 2000000, BWA_MODE_NONSTOP, ba::ALN_POOL_KEEP, 0, SIZE_MAX});
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-n 6 -o 2 -e 3 NONSTOP keep 0)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-n 6 -o 2 -e 3 NONSTOP keep 0", 6, 2, 3, 2000000, BWA_MODE_NONSTOP, 0, 0, SIZE_MAX});
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-n 6 -o 2 keep 2)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-n 6 -o 2 keep 2", 6, 2, 6, 2000000, 0, 2, 0, SIZE_MAX});
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-n 6 -o 2 -m 1)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-n 6 -o 2 -m 1", 6, 2, 6, 1, BWA_MODE_NONSTOP, ba::ALN_POOL_KEEP, 0, SIZE_MAX});
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-m chunk-1)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-m chunk-1", 6, 2, 6, ba::GAP_CHUNK_ENTRIES - 1, BWA_MODE_NONSTOP, 1, 0, SIZE_MAX});
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-m chunk)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-m chunk", 6, 2, 6, ba::GAP_CHUNK_ENTRIES, BWA_MODE_NONSTOP, 1, 0, SIZE_MAX});
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-m chunk+1)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-m chunk+1", 6, 2, 6, ba::GAP_CHUNK_ENTRIES + 1, BWA_MODE_NONSTOP, 1, 0, SIZE_MAX});
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-m 2chunk+1)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-m 2chunk+1", 6, 2, 6, 2 * ba::GAP_CHUNK_ENTRIES + 1, BWA_MODE_NONSTOP, 3, 0, SIZE_MAX});
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-m 4chunk+1)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-m 4chunk+1", 6, 2, 6, 4 * ba::GAP_CHUNK_ENTRIES + 1, BWA_MODE_NONSTOP, ba::ALN_POOL_KEEP, 0, SIZE_MAX});
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-n 8 -o 2 NONSTOP keep 4, reads 0-5)"
          * doctest::test_suite("unit/aln_search")) {
    const LargeStackStats st = large_stack_run({"-n 8 -o 2 NONSTOP keep 4", 8, 2, 6, 2000000, BWA_MODE_NONSTOP, 4, 0, 6});
    CHECK(st.max_seen > 16 * ba::GAP_CHUNK_ENTRIES); // a stack of more than 16 chunks (fixed-seed reads)
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-n 8 -o 2 NONSTOP keep 4, reads 6-10)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-n 8 -o 2 NONSTOP keep 4", 8, 2, 6, 2000000, BWA_MODE_NONSTOP, 4, 6, 11});
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-n 8 -o 2 NONSTOP keep 4, reads 11-21)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-n 8 -o 2 NONSTOP keep 4", 8, 2, 6, 2000000, BWA_MODE_NONSTOP, 4, 11, 22});
}

TEST_CASE("aln_search: gap_job_run matches bwt_match_gap on large stacks (-n 8 -o 2 NONSTOP keep 4, reads 22-32)"
          * doctest::test_suite("unit/aln_search")) {
    large_stack_run({"-n 8 -o 2 NONSTOP keep 4", 8, 2, 6, 2000000, BWA_MODE_NONSTOP, 4, 22, 33});
}

// gap_job_start gives a stack's chunks back to the pool before it checks the read, so a job that
// ends at once on too many Ns still leaves the stack empty: a stack a caller reuses without a
// finished job in between (here, one stopped part-way) holds no chunks afterwards.
TEST_CASE("aln_search: gap_job_start releases the stack before refusing a read with too many Ns"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    ba::gap_opt_t opt = make_opt(4, 1);
    opt.mode |= BWA_MODE_NONSTOP;
    opt.max_top2 = 0x7fffffff;
    opt.seed_len = 0x7fffffff;
    ba::gap_pool_t pool;
    ba::gap_init_pool(&pool, 0); // keep no free chunk: every chunk in the pool is one in use
    ba::gap_cstack_t *stack = ba::gap_init_cstack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt, &pool);

    auto start = [&](const std::string &read, std::vector<ba::bwt_width_t> &w, std::vector<uint8_t> &cseq, ba::gap_job_t &j) {
        const std::vector<uint8_t> codes = to_codes(read);
        const int len = (int)codes.size();
        w.assign(len + 1, ba::bwt_width_t());
        cseq.assign(len + 1, 0);
        ba::bwt_cal_width(ix.bwt, len, codes.data(), w.data());
        for (int k = 0; k < len; ++k) cseq[k] = codes[k] > 3 ? 4 : 3 - codes[k];
        memset(&j, 0, sizeof j);
        j.opt = opt;
        j.len = len;
        j.seq = cseq.data();
        j.width = w.data();
        j.stack = stack;
        return ba::gap_job_start(&j, ix.bwt);
    };
    std::vector<ba::bwt_width_t> w;
    std::vector<uint8_t> cseq;
    ba::gap_job_t j;
    // a 60-base read with four differences allowed fills the stack within a few steps; stop there
    REQUIRE(start(aln_test::test_contigs()[0].second.substr(440, 60), w, cseq, j) == 0);
    for (int t = 0; t < 8 && stack->n_entries < 2; ++t) REQUIRE(ba::gap_job_run(&j, ix.bwt) == 0);
    REQUIRE(stack->n_entries > 0);
    REQUIRE(pool.n_alloc > pool.n_free);
    free(j.aln);

    // five Ns with four differences allowed: done at start, with the earlier entries released
    ba::gap_job_t j2;
    REQUIRE(start(std::string(5, 'N') + aln_test::test_contigs()[0].second.substr(440, 40), w, cseq, j2) == 1);
    CHECK(j2.n_aln == 0);
    CHECK(stack->n_entries == 0);
    CHECK(pool.n_alloc == pool.n_free);
    free(j2.aln);
    ba::gap_destroy_cstack(stack);
    ba::gap_destroy_pool(&pool);
}

// Targets gap_job_run's top-of-stack forwarding (the last child of an expansion used without a
// store and a pop when it is the entry the pop would return, counted as pushed). Forwarding is
// common (the match child usually lands in the lowest bucket), so a -m cap swept over every small
// value makes the -m break fall on a forwarded entry (counted with the stack) as well as on stored
// ones; -R swept over small values does the same for the top2 break. Scoring variants change which
// child is pushed last and which bucket is lowest: with -O below -M an insertion child can sit below
// the last (mismatch) child, which must then be stored and the older entry popped; reads with an N
// give four children in the same bucket. Forwarding is output-neutral by design, so this checks
// that forwarding is correct, not that it happens: a build that never forwards passes too (and
// only runs slower).
TEST_CASE("aln_search: gap_job_run matches bwt_match_gap at every small -m and -R and under odd scoring"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    auto contigs = aln_test::test_contigs();
    const std::string &s1 = contigs[0].second, &s2 = contigs[1].second;
    auto flip = [](std::string r, size_t i) { r[i] = r[i] == 'A' ? 'T' : 'A'; return r; };
    std::vector<std::string> reads;
    uint32_t x = 31337;
    auto rnd = [&x](uint32_t n) { x = x * 1103515245u + 12345u; return (x >> 16) % n; };
    for (int t = 0; t < 10; ++t) {
        int len = 25 + (int)rnd(40);
        const std::string &src = t & 1 ? s2 : s1;
        std::string r = src.substr(rnd((uint32_t)(src.size() - len)), len);
        for (int f = 0; f < 1 + t % 3; ++f) r = flip(r, rnd(len));
        if (t % 4 == 3) r[rnd(len)] = 'N';
        if (t % 5 == 4) r = r.substr(0, len / 2) + r.substr(len / 2 + 1); // deletion
        reads.push_back(r);
    }
    { std::string r; for (int i = 0; i < 14; ++i) r += "AC"; reads.push_back(r); reads.push_back(flip(r, 7)); }
    { std::string r = s1.substr(120, 36); r[10] = 'N'; r[25] = 'N'; reads.push_back(r); }

    struct Score { const char *name; int s_mm, s_gapo, s_gape; };
    const Score scores[] = {{"stock", 3, 11, 4}, {"-M 5 -O 2 -E 1", 5, 2, 1}, {"-M 1 -O 1 -E 1", 1, 1, 1}};
    long compared = 0, with_hits = 0, capped = 0, m_compared = 0;
    for (const Score &sc : scores) {
        // -m 1..48 at -n 3 -o 2, NONSTOP off and on
        for (int nonstop = 0; nonstop < 2; ++nonstop) {
            for (int m = 1; m <= 48; ++m) {
                ba::gap_opt_t opt = make_opt(3, 2);
                opt.s_mm = sc.s_mm; opt.s_gapo = sc.s_gapo; opt.s_gape = sc.s_gape;
                opt.max_entries = m;
                if (nonstop) { opt.mode |= BWA_MODE_NONSTOP; opt.max_top2 = 0x7fffffff; }
                for (size_t i = 0; i < reads.size(); ++i) {
                    INFO("scoring " << sc.name << ", NONSTOP " << nonstop << ", -m " << m << ", read " << i << " (" << reads[i] << ")");
                    GapResult ref, job;
                    both_loops(ix.bwt, to_codes(reads[i]), opt, ref, job);
                    REQUIRE(ref.aln.size() == job.aln.size());
                    for (size_t k = 0; k < ref.aln.size(); ++k) CHECK(same_aln(ref.aln[k], job.aln[k]));
                    ++compared;
                    ++m_compared;
                    with_hits += !ref.aln.empty();
                    capped += job.max_entries > m;
                }
            }
        }
        // -R 0..12 (top2 break), at -n 2 and -n 4
        for (int top2 = 0; top2 <= 12; ++top2) {
            for (int nd : {2, 4}) {
                ba::gap_opt_t opt = make_opt(nd, 1);
                opt.s_mm = sc.s_mm; opt.s_gapo = sc.s_gapo; opt.s_gape = sc.s_gape;
                opt.max_top2 = top2;
                for (size_t i = 0; i < reads.size(); ++i) {
                    INFO("scoring " << sc.name << ", -R " << top2 << ", -n " << nd << ", read " << i << " (" << reads[i] << ")");
                    GapResult ref, job;
                    both_loops(ix.bwt, to_codes(reads[i]), opt, ref, job);
                    REQUIRE(ref.aln.size() == job.aln.size());
                    for (size_t k = 0; k < ref.aln.size(); ++k) CHECK(same_aln(ref.aln[k], job.aln[k]));
                    ++compared;
                    with_hits += !ref.aln.empty();
                }
            }
        }
    }
    MESSAGE("compared " << compared << ", with hits " << with_hits << ", stopped by -m " << capped << " of "
            << m_compared);
    CHECK(with_hits > compared / 4);
    CHECK(capped > m_compared / 2); // the -m sweep does stop most of its searches
}

// The score break (stop once the entry popped scores above the first hit's score + s_mm) only
// changes the hits when an entry above that score could still become a hit: one more difference
// than the best hit, where that difference is a gap (it costs more than s_mm). Reads with a
// mismatch or an indel next to a short repeat give such second alignments; -M 1 makes every gap
// cost more than the cut allows.
TEST_CASE("aln_search: gap_job_run matches bwt_match_gap where the score break decides the hits"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = paralog_fixture();
    auto contigs = paralog_contigs();
    const std::string &s1 = contigs[0].second, &s2 = contigs[1].second;
    uint32_t x = 2718;
    auto rnd = [&x](uint32_t n) { x = x * 1103515245u + 12345u; return (x >> 16) % n; };
    auto mutate = [&](std::string r, size_t i) { r[i] = "ACGT"[(std::string("ACGT").find(r[i]) + 1 + rnd(3)) % 4]; return r; };
    std::vector<std::string> reads;
    // 300 reads: an off-by-one score_cut (best_score + s_mm + 1) changes the hits of 12 read/option pairs
    for (int t = 0; t < 300; ++t) {
        int len = 30 + (int)rnd(30);
        const std::string &src = t % 3 == 2 ? s2 : s1;
        // mostly from the diverged span p1[50:350] (or its copy), so most reads have a second locus
        size_t start = t % 6 == 5 ? rnd((uint32_t)(src.size() - len - 4)) : (&src == &s1 ? 50 : 0) + rnd(300 - len - 4);
        std::string r = src.substr(start, len + 2);
        switch (t % 5) {
        case 4: break; // unchanged
        case 0: r = mutate(r, 8 + rnd(len - 16)); break;
        case 1: { size_t p = 8 + rnd(len - 16); r = r.substr(0, p) + r.substr(p + 1); } break; // deletion
        case 2: { size_t p = 8 + rnd(len - 16); r = r.substr(0, p) + r[p] + r.substr(p); } break; // duplicated base
        default: { // two substitutions; each draw is its own statement so the read set is compiler-independent
            size_t p1 = 6 + rnd(len / 2 - 6);
            r = mutate(r, p1);
            size_t p2 = len / 2 + rnd(len / 2 - 6);
            r = mutate(r, p2);
        } break;
        }
        reads.push_back(r.substr(0, len));
    }
    struct Case { const char *name; int max_diff, max_gapo, s_mm, s_gapo, s_gape; };
    const Case cases[] = {
        {"-n 2 -o 1", 2, 1, 3, 11, 4}, {"-n 3 -o 1", 3, 1, 3, 11, 4}, {"-n 3 -o 2", 3, 2, 3, 11, 4},
        {"-n 2 -o 1 -M 1", 2, 1, 1, 11, 4}, {"-n 3 -o 2 -M 1", 3, 2, 1, 11, 4}, {"-n 3 -o 2 -M 2 -O 5 -E 3", 3, 2, 2, 5, 3},
    };
    long compared = 0, with_hits = 0, gapped = 0;
    for (const Case &c : cases) {
        ba::gap_opt_t opt = make_opt(c.max_diff, c.max_gapo);
        opt.s_mm = c.s_mm; opt.s_gapo = c.s_gapo; opt.s_gape = c.s_gape;
        for (size_t i = 0; i < reads.size(); ++i) {
            INFO("case " << std::string(c.name) << ", read " << i << " (" << reads[i] << ")");
            GapResult ref, job;
            both_loops(ix.bwt, to_codes(reads[i]), opt, ref, job);
            REQUIRE(ref.aln.size() == job.aln.size());
            for (size_t k = 0; k < ref.aln.size(); ++k) CHECK(same_aln(ref.aln[k], job.aln[k]));
            ++compared;
            with_hits += !ref.aln.empty();
            bool g = false;
            for (const auto &a : ref.aln) g = g || a.n_gapo;
            gapped += g;
        }
    }
    MESSAGE("compared " << compared << ", with hits " << with_hits << ", with a gapped hit " << gapped);
    CHECK(with_hits > compared / 2);
    CHECK(gapped > compared / 10);
}

// gap_cstack_t (the job's stack) against gap_stack_t (upstream's): random push/pop sequences
// must pop the same entries in the same order, with the same counts and best bucket after
// every step; and the pool must hold exactly the chunks the buckets need. Run as one case per
// pool cap and phase, so that each stays short: (1) one bucket across the chunk size, (2) and (4)
// random sequences, (3) two stacks on one pool.
static void cstack_order_run(int keep, int phase, uint32_t seed, long min_pops)
{
    ba::gap_opt_t opt = make_opt(4, 2);
    opt.max_gape = 3;
    const int C = ba::GAP_CHUNK_ENTRIES;
    REQUIRE(C > 8);
    uint32_t x = seed;
    auto rnd = [&x](uint32_t n) { x = x * 1103515245u + 12345u; return (x >> 8) % n; };
    {
        ba::gap_pool_t pool;
        ba::gap_init_pool(&pool, keep);
        ba::gap_stack_t *a = ba::gap_init_stack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt);
        ba::gap_cstack_t *b = ba::gap_init_cstack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt, &pool);
        REQUIRE(a->n_stacks == b->n_stacks);
        ba::gap_stack_reset_ext(a); // as bwt_match_gap does before its first push
        long n_pops = 0, seq_id = 0, peak_in_use = 0;
        // compared with plain C++ and asserted once per call: a doctest assertion per bucket per
        // step would cost ~0.5 s
        auto check_state = [&]() {
            const char *bad = nullptr;
            int bad_bucket = -1;
            long chunks = 0;
            if (a->n_entries != b->n_entries) bad = "n_entries";
            else if (a->best != b->best) bad = "best";
            for (int s = 0; s < b->n_stacks && !bad; ++s) {
                if (a->stacks[s].n_entries != b->stacks[s].n_entries) { bad = "bucket n_entries"; bad_bucket = s; }
                chunks += (b->stacks[s].n_entries + C - 1) / C;
            }
            if (!bad && pool.n_alloc - pool.n_free != chunks) bad = "in-use chunks != entries' chunks";
            if (!bad && pool.n_free > keep) bad = "pool keeps more than max_free";
            // free chunks are reused before new ones are allocated: the pool never holds more
            // chunks than were in use at once
            if (pool.n_alloc - pool.n_free > peak_in_use) peak_in_use = pool.n_alloc - pool.n_free;
            if (!bad && pool.n_alloc > peak_in_use) bad = "pool allocated a chunk while holding a free one";
            INFO("sequence " << seq_id << ", pop " << n_pops << ": " << (bad ? bad : "") << " (bucket " << bad_bucket << ")");
            REQUIRE(bad == nullptr);
        };
        // one push into the bucket of (mm, go, ge), with the other fields drawn at random
        auto push = [&](int mm, int go, int ge) {
            int i = (int)rnd(200), state = (int)rnd(3), is_diff = (int)rnd(2);
            ba::bwtint_t k = rnd(100000), l = k + rnd(1000);
            int ins = (int)rnd(5), del = (int)rnd(5);
            ba::gap_stack_push_ext(a, i, k, l, mm, go, ge, ins, del, state, is_diff, &opt);
            ba::gap_cstack_push_ext(b, i, k, l, mm, go, ge, ins, del, state, is_diff, &opt);
        };
        auto pop = [&]() {
            ba::gap_entry_t ea, eb;
            ba::gap_stack_pop_ext(a, &ea);
            ba::gap_cstack_pop_ext(b, &eb);
            const bool same = ea.info == eb.info && ea.n_mm == eb.n_mm && ea.n_gapo == eb.n_gapo
                && ea.n_gape == eb.n_gape && ea.state == eb.state && ea.n_ins == eb.n_ins
                && ea.n_del == eb.n_del && ea.last_diff_pos == eb.last_diff_pos && ea.k == eb.k && ea.l == eb.l;
            INFO("sequence " << seq_id << ", pop " << n_pops << ": info " << ea.info << "/" << eb.info
                 << " k " << ea.k << "/" << eb.k << " l " << ea.l << "/" << eb.l);
            REQUIRE(same);
            ++n_pops;
        };
        auto rand_push = [&]() {
            push((int)rnd(opt.max_diff + 1), (int)rnd(opt.max_gapo + 1), (int)rnd(opt.max_gape + 1));
        };
        // (1) one bucket filled to 1, C-1, C, C+1, 2C, 2C+1 entries, drained, refilled
        if (phase == 1) for (int n : {1, C - 1, C, C + 1, 2 * C, 2 * C + 1}) {
            ++seq_id;
            for (int r = 0; r < 2; ++r) {
                for (int t = 0; t < n; ++t) { push(1, 0, 0); check_state(); }
                for (int t = 0; t < n; ++t) { pop(); check_state(); }
            }
            // oscillate across the chunk boundary
            for (int t = 0; t < n; ++t) push(1, 0, 0);
            for (int r = 0; r < 5; ++r) { push(1, 0, 0); check_state(); pop(); check_state(); pop(); check_state(); push(1, 0, 0); }
            while (a->n_entries) { pop(); check_state(); }
        }
        // (2) random sequences: bursts of pushes into random buckets, then runs of pops, so
        // the best bucket moves up and down and buckets drain and refill
        // (phase 2 runs sequences 0-14 and phase 4 runs 15-29, each from its own seed)
        if (phase == 2 || phase == 4) for (int sq = phase == 2 ? 0 : 15; sq < (phase == 2 ? 15 : 30); ++sq) {
            ++seq_id;
            int steps = 50 + (int)rnd(400);
            for (int st = 0; st < steps; ++st) {
                if (a->n_entries == 0 || rnd(100) < 55) {
                    int burst = rnd(10) == 0 ? (int)rnd(3 * C) : 1 + (int)rnd(8);
                    if (rnd(4) == 0) { // all in one bucket, to cross chunk boundaries
                        int mm = (int)rnd(opt.max_diff + 1), go = (int)rnd(opt.max_gapo + 1), ge = (int)rnd(opt.max_gape + 1);
                        for (int t = 0; t < burst; ++t) push(mm, go, ge);
                    } else {
                        for (int t = 0; t < burst; ++t) rand_push();
                    }
                } else {
                    int run = rnd(10) == 0 ? (int)rnd(3 * C) : 1 + (int)rnd(8);
                    for (int t = 0; t < run && a->n_entries; ++t) pop();
                }
                check_state();
            }
            if (sq % 2) { // empty both the way the searches do at the start of a read
                ba::gap_stack_reset_ext(a);
                ba::gap_release_cstack(b);
                check_state();
                REQUIRE(pool.n_alloc == pool.n_free);
            } else {
                while (a->n_entries) pop();
                check_state();
            }
        }
        // (3) two stacks sharing the pool, as a thread's slots do: interleaved pushes and pops on
        // both, each checked against its own gap_stack_t, and the pool's in-use chunks equal to
        // the two stacks' chunks together
        if (phase == 3) {
            ++seq_id;
            ba::gap_stack_t *a2 = ba::gap_init_stack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt);
            ba::gap_cstack_t *b2 = ba::gap_init_cstack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt, &pool);
            ba::gap_stack_reset_ext(a2);
            auto chunks_of = [&](const ba::gap_cstack_t *s) {
                long n = 0;
                for (int q = 0; q < s->n_stacks; ++q) n += (s->stacks[q].n_entries + C - 1) / C;
                return n;
            };
            bool ok = true;
            for (int st = 0; st < 3000 && ok; ++st) {
                const bool second = rnd(2) != 0;
                ba::gap_stack_t *ra = second ? a2 : a;
                ba::gap_cstack_t *rb = second ? b2 : b;
                if (ra->n_entries == 0 || rnd(100) < 52) {
                    const int burst = rnd(20) == 0 ? (int)rnd(2 * C) : 1 + (int)rnd(6);
                    const int mm = (int)rnd(opt.max_diff + 1), go = (int)rnd(opt.max_gapo + 1), ge = (int)rnd(opt.max_gape + 1);
                    for (int t = 0; t < burst; ++t) {
                        int i = (int)rnd(200), state = (int)rnd(3), is_diff = (int)rnd(2);
                        ba::bwtint_t k = rnd(100000), l = k + rnd(1000);
                        ba::gap_stack_push_ext(ra, i, k, l, mm, go, ge, 0, 0, state, is_diff, &opt);
                        ba::gap_cstack_push_ext(rb, i, k, l, mm, go, ge, 0, 0, state, is_diff, &opt);
                    }
                } else {
                    const int run = rnd(20) == 0 ? (int)rnd(2 * C) : 1 + (int)rnd(6);
                    for (int t = 0; t < run && ra->n_entries && ok; ++t) {
                        ba::gap_entry_t ea, eb;
                        ba::gap_stack_pop_ext(ra, &ea);
                        ba::gap_cstack_pop_ext(rb, &eb);
                        ok = ea.info == eb.info && ea.k == eb.k && ea.l == eb.l && ea.last_diff_pos == eb.last_diff_pos
                            && ea.n_mm == eb.n_mm && ea.n_gapo == eb.n_gapo && ea.n_gape == eb.n_gape && ea.state == eb.state;
                    }
                }
                ok = ok && a->n_entries == b->n_entries && a2->n_entries == b2->n_entries && a->best == b->best
                    && a2->best == b2->best && pool.n_alloc - pool.n_free == chunks_of(b) + chunks_of(b2)
                    && pool.n_free <= keep;
            }
            INFO("keep " << keep << ": two stacks on one pool");
            REQUIRE(ok);
            ba::gap_destroy_stack(a2);
            ba::gap_destroy_cstack(b2);
            ba::gap_stack_reset_ext(a);
            ba::gap_release_cstack(b);
            REQUIRE(pool.n_alloc == pool.n_free);
        }
        CHECK(n_pops >= min_pops); // a floor for this phase's fixed seed
        ba::gap_destroy_stack(a);
        ba::gap_destroy_cstack(b);
        CHECK(pool.n_alloc == pool.n_free);
        CHECK(pool.n_free <= keep);
        ba::gap_destroy_pool(&pool);
        CHECK(pool.n_alloc == 0);
    }
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep 0, one bucket across the chunk size)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(0, 1, 99, 10000);
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep 0, random sequences 0-14)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(0, 2, 99, 100000);
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep 0, random sequences 15-29)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(0, 4, 1999, 130000);
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep 0, two stacks on one pool)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(0, 3, 99, 0);
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep 1, one bucket across the chunk size)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(1, 1, 99, 10000);
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep 1, random sequences 0-14)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(1, 2, 99, 100000);
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep 1, random sequences 15-29)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(1, 4, 1999, 130000);
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep 1, two stacks on one pool)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(1, 3, 99, 0);
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep ALN_POOL_KEEP, one bucket across the chunk size)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(ba::ALN_POOL_KEEP, 1, 99, 10000);
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep ALN_POOL_KEEP, random sequences 0-14)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(ba::ALN_POOL_KEEP, 2, 99, 100000);
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep ALN_POOL_KEEP, random sequences 15-29)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(ba::ALN_POOL_KEEP, 4, 1999, 130000);
}

TEST_CASE("aln_search: gap_cstack_t pops in gap_stack_t's order (pool keep ALN_POOL_KEEP, two stacks on one pool)"
          * doctest::test_suite("unit/aln_search")) {
    cstack_order_run(ba::ALN_POOL_KEEP, 3, 99, 0);
}

// gap_cstack_t refuses a remaining length that an entry cannot hold (info's low 16 bits) as
// gap_stack_t does: a 65,536-base push exits 1 with gap_push's message, directly and as a job's
// root entry. Each refusal runs in a child. 65,535 is accepted by both and popped back unchanged.
TEST_CASE("aln_search: gap_cstack_t refuses a 65536-base length as gap_stack_t does"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    bwa_tests::TempDir tmp{"aln_search_len"};
    const ba::gap_opt_t opt = make_opt(2, 1);
    {
        ba::gap_pool_t pool;
        ba::gap_init_pool(&pool, ba::ALN_POOL_KEEP);
        ba::gap_stack_t *a = ba::gap_init_stack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt);
        ba::gap_cstack_t *b = ba::gap_init_cstack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt, &pool);
        ba::gap_stack_reset_ext(a);
        ba::gap_stack_push_ext(a, 65535, 0, 7, 0, 0, 0, 0, 0, 0, 0, &opt);
        ba::gap_cstack_push_ext(b, 65535, 0, 7, 0, 0, 0, 0, 0, 0, 0, &opt);
        ba::gap_entry_t ea, eb;
        ba::gap_stack_pop_ext(a, &ea);
        ba::gap_cstack_pop_ext(b, &eb);
        CHECK((ea.info & 0xffff) == 65535);
        CHECK(eb.info == ea.info);
        CHECK(eb.l == ea.l);
        ba::gap_destroy_stack(a);
        ba::gap_destroy_cstack(b);
        ba::gap_destroy_pool(&pool);
    }
    // the stderr of a child that runs body, which must exit 1
    auto refused = [&](const char *name, const std::function<void()> &body) {
        const std::string err = tmp.path() + "/" + name + ".err";
        const int status = bwa_tests::run_in_child(body, err.c_str());
        INFO(name);
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == 1);
        std::ifstream in(err);
        std::stringstream ss;
        ss << in.rdbuf();
        return ss.str();
    };
    const std::string stock = refused("stack", [&] {
        ba::gap_stack_t *a = ba::gap_init_stack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt);
        ba::gap_stack_reset_ext(a);
        ba::gap_stack_push_ext(a, 65536, 0, 7, 0, 0, 0, 0, 0, 0, 0, &opt);
    });
    CHECK(stock.find("[E::aln] a read of 65536 bases cannot be searched (the maximum is 65535)") != std::string::npos);
    const std::string direct = refused("cstack", [&] {
        ba::gap_pool_t pool;
        ba::gap_init_pool(&pool, ba::ALN_POOL_KEEP);
        ba::gap_cstack_t *b = ba::gap_init_cstack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt, &pool);
        ba::gap_cstack_push_ext(b, 65536, 0, 7, 0, 0, 0, 0, 0, 0, 0, &opt);
    });
    CHECK(direct == stock);
    const std::string job = refused("job", [&] {
        uint32_t state = 4243;
        const std::vector<uint8_t> codes = to_codes(aln_test::lcg_dna(state, 65536)); // no N
        std::vector<uint8_t> cseq(codes.size());
        for (size_t k = 0; k < codes.size(); ++k) cseq[k] = 3 - codes[k];
        ba::gap_pool_t pool;
        ba::gap_init_pool(&pool, ba::ALN_POOL_KEEP);
        ba::gap_job_t j;
        memset(&j, 0, sizeof j);
        j.opt = opt;
        j.len = (int)cseq.size();
        j.seq = cseq.data();
        j.stack = ba::gap_init_cstack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt, &pool);
        ba::gap_job_start(&j, ix.bwt);
    });
    CHECK(job == stock);
}

// The aligner's driver (aln_search_batch: ALN_GROUP reads in flight per thread, each slot
// refilled as its read finishes) gives every read exactly bwt_match_gap's hits.
TEST_CASE("aln_search: aln_search_batch gives the same hits as bwt_match_gap for each read"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    auto contigs = aln_test::test_contigs();
    const std::string &s1 = contigs[0].second, &s2 = contigs[1].second;
    auto flip = [](std::string r, size_t i) { r[i] = r[i] == 'A' ? 'T' : 'A'; return r; };
    std::vector<std::string> reads;
    uint32_t x = 777;
    auto rnd = [&x](uint32_t n) { x = x * 1103515245u + 12345u; return (x >> 16) % n; };
    for (int i = 0; i < 150; ++i) { // mixed lengths and kinds, so slots finish at different times
        const std::string &src = (i % 4 == 3) ? s2 : s1;
        int len = 20 + (int)rnd(60);
        std::string r = src.substr(rnd((uint32_t)(src.size() - len)), len);
        switch (i % 6) {
        case 1: r = flip(r, rnd(len)); break;
        case 2: r = flip(flip(r, rnd(len)), rnd(len)); break;
        case 3: r[rnd(len)] = 'N'; r = flip(r, rnd(len)); break;
        case 4: r = r.substr(0, len / 2) + r.substr(len / 2 + 1 + rnd(2)); break; // deletion
        case 5: { std::string q; for (int k = 0; k < len; ++k) q += "ACGT"[rnd(4)]; r = (i % 12 == 5) ? q : r.substr(0, len / 2) + q.substr(len / 2); } break;
        default: break;
        }
        reads.push_back(r);
    }
    for (int i = 0; i < 8; ++i) { std::string r; for (int j = 0; j < 12 + i; ++j) r += "AC"; reads.push_back(r); }
    // edge lengths and contents: a single base, all-N, exactly seed_len (32) and seed_len + 1
    reads.push_back("A");
    reads.push_back("N");
    reads.push_back(std::string(25, 'N'));
    reads.push_back(s1.substr(200, 32));
    reads.push_back(s1.substr(200, 33));
    reads.push_back(flip(s1.substr(240, 32), 10));
    reads.push_back(flip(s1.substr(240, 33), 10));

    struct Case { const char *name; int max_diff; int max_gapo; int max_entries; double fnr; };
    const Case cases[] = {
        {"-n 2 -o 1", 2, 1, 2000000, -1.0},
        {"-n 3 -o 2", 3, 2, 2000000, -1.0},
        {"defaults", -1, 1, 2000000, 0.04},
        {"-n 3 -m 5", 3, 1, 5, -1.0},
        {"-n 0", 0, 1, 2000000, -1.0}, // the root entry runs as an exact tail
        // more differences, so the slots' stacks hold more chunks and draw on the thread's pool;
        // the pool cap (ALN_POOL_KEEP) is not reached here: the single-stack tests (pool caps 0
        // and 1) and "two stacks sharing the pool" cover the path where the pool frees chunks
        {"-n 5 -o 2", 5, 2, 2000000, -1.0},
        {"-n 5 -o 2 -m chunk+1", 5, 2, ba::GAP_CHUNK_ENTRIES + 1, -1.0},
    };
    long with_hits = 0, compared = 0;
    for (const Case &c : cases) {
        ba::gap_opt_t opt = make_opt(c.max_diff, c.max_gapo);
        opt.fnr = (float)c.fnr;
        opt.max_entries = c.max_entries;
        for (int nt : {1, 3}) {
            Batch b(reads);
            ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, nt);
            const int cap = ba::aln_batch_max_gapo(b.n, b.seqs, &opt); // what the driver applies
            for (int i = 0; i < b.n; ++i) {
                INFO("case " << std::string(c.name) << ", -t " << nt << ", read " << i << " (" << reads[i] << ")");
                GapResult ref, job;
                both_loops(ix.bwt, to_codes(reads[i]), opt, ref, job, cap);
                REQUIRE(b.seqs[i].n_aln == (int)ref.aln.size());
                for (int k = 0; k < b.seqs[i].n_aln; ++k) CHECK(same_aln(ref.aln[k], b.seqs[i].aln[k]));
                ++compared;
                with_hits += !ref.aln.empty();
            }
        }
    }
    CHECK(compared == 2L * (long)(sizeof cases / sizeof cases[0]) * (long)reads.size());
    CHECK(with_hits > compared / 3); // not vacuous
}

// ALN_GROUP per target: 12 on every aarch64 target (Linux included, not only Apple), 8 elsewhere.
// The hit-parity tests cannot catch a wrong depth, since a read's hits do not depend on it.
TEST_CASE("aln_search: ALN_GROUP is 12 on every arm64 target and 8 elsewhere"
          * doctest::test_suite("unit/aln_search")) {
#if defined(__aarch64__)
    CHECK(ba::ALN_GROUP == 12);
#else
    CHECK(ba::ALN_GROUP == 8);
#endif
}

// The search steps through gap_slot_core_t, whose first member is the job: plain aln's no-hit proof
// keeps only gap_job_t::probe_entry there, in the job's tail padding, and its probe times in a
// per-thread table, so the job stays 256 bytes and the slot 368 (64-bit targets), with the slot's
// other members at the offsets they had before the proof. Moving the times back into the job made
// it 272 bytes and moved ww, sw and state by 16.
TEST_CASE("aln_search: the plain proof leaves gap_job_t and gap_slot_core_t at their sizes"
          * doctest::test_suite("unit/aln_search")) {
    REQUIRE(sizeof(void *) == 8); // the sizes below are for 64-bit targets
    CHECK(sizeof(ba::gap_job_t) == 256);
    CHECK(sizeof(ba::gap_slot_core_t) == 368);
    CHECK(offsetof(ba::gap_slot_core_t, ww) == 256);
}

// gap_slots_run's slot states: batches smaller than, equal to and just over the group size
// (ALN_GROUP: 8, or 12 on arm64), all within one ALN_CLAIM_CHUNK, so the first thread to
// claim searches the whole batch and the others get no read; some slots never fill or go empty
// early; all-N and one-base reads end in gap_job_start,
// before any search step, so their slot is refilled straight from GAP_SLOT_WIDTHS.
TEST_CASE("aln_search: aln_search_batch gives bwt_match_gap's hits for batches around the group size"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    auto contigs = aln_test::test_contigs();
    const std::string &s1 = contigs[0].second;
    uint32_t x = 4242;
    auto rnd = [&x](uint32_t n) { x = x * 1103515245u + 12345u; return (x >> 16) % n; };
    std::vector<std::string> pool;
    for (int i = 0; i < 30; ++i) {
        if (i % 5 == 1) { pool.push_back(std::string(20 + i, 'N')); continue; }
        if (i % 5 == 3) { pool.push_back("ACGT"[i % 4] + std::string()); continue; }
        int len = 25 + (int)rnd(30);
        std::string r = s1.substr(rnd((uint32_t)(s1.size() - len)), len);
        if (i % 2) r[rnd(len)] = r[0] == 'A' ? 'C' : 'A';
        pool.push_back(r);
    }
    ba::gap_opt_t opt = make_opt(2, 1);
    long compared = 0, with_hits = 0;
    for (int n : {1, 2, 7, 8, 9, 11, 12, 13, 25}) {
        std::vector<std::string> reads(pool.begin(), pool.begin() + n);
        for (int nt : {1, 3, 16}) {
            Batch b(reads);
            ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, nt);
            const int cap = ba::aln_batch_max_gapo(b.n, b.seqs, &opt);
            for (int i = 0; i < b.n; ++i) {
                INFO("batch " << n << ", -t " << nt << ", read " << i << " (" << reads[i] << ")");
                GapResult ref, job;
                both_loops(ix.bwt, to_codes(reads[i]), opt, ref, job, cap);
                REQUIRE(b.seqs[i].n_aln == (int)ref.aln.size());
                for (int k = 0; k < b.seqs[i].n_aln; ++k) CHECK(same_aln(ref.aln[k], b.seqs[i].aln[k]));
                ++compared;
                with_hits += !ref.aln.empty();
            }
        }
    }
    CHECK(compared == 3L * (1 + 2 + 7 + 8 + 9 + 11 + 12 + 13 + 25));
    CHECK(with_hits > compared / 3);
}

// The reads of the thread-count cases below: random 20-79 bp substrings of the first contig with
// up to two substitutions each, the first n of a fixed list of 701 (so 640 is a multiple of the
// chunk size and 701 is not).
std::vector<std::string> claim_reads(int n)
{
    const std::string &s1 = c1();
    uint32_t x = 1618;
    auto rnd = [&x](uint32_t m) { x = x * 1103515245u + 12345u; return (x >> 16) % m; };
    std::vector<std::string> all;
    for (int i = 0; i < 701; ++i) {
        int len = 20 + (int)rnd(60);
        std::string r = s1.substr(rnd((uint32_t)(s1.size() - len)), len);
        for (int m = (int)rnd(3); m > 0; --m) r[rnd(len)] = "ACGT"[rnd(4)];
        all.push_back(r);
    }
    return std::vector<std::string>(all.begin(), all.begin() + n);
}

// Searches the n reads at -t 1 and checks each against bwt_match_gap (the independent reference),
// then at each thread count of nts and checks each read gets the -t 1 hits.
void check_thread_counts(int n, std::initializer_list<int> nts)
{
    SearchIndex &ix = index_fixture();
    std::vector<std::string> reads = claim_reads(n);
    ba::gap_opt_t opt = make_opt(2, 1);
    Batch one(reads);
    for (int i = 0; i < one.n; ++i) one.seqs[i].n_aln = -1;
    ba::aln_search_batch(ix.bwt, one.n, one.seqs, &opt, 1);
    const int cap = ba::aln_batch_max_gapo(one.n, one.seqs, &opt);
    long with_hits = 0;
    for (int i = 0; i < one.n; ++i) {
        INFO("batch " << n << ", -t 1, read " << i);
        REQUIRE(one.seqs[i].n_aln >= 0); // searched
        GapResult ref, job;
        both_loops(ix.bwt, to_codes(reads[i]), opt, ref, job, cap);
        REQUIRE(one.seqs[i].n_aln == (int)ref.aln.size());
        for (int k = 0; k < one.seqs[i].n_aln; ++k) CHECK(same_aln(ref.aln[k], one.seqs[i].aln[k]));
        with_hits += one.seqs[i].n_aln > 0;
    }
    if (n) CHECK(with_hits > one.n / 2);
    for (int nt : nts) {
        INFO("batch " << n << ", -t " << nt);
        Batch b(reads);
        for (int i = 0; i < b.n; ++i) b.seqs[i].n_aln = -1;
        ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, nt);
        for (int i = 0; i < b.n; ++i) {
            INFO("read " << i);
            REQUIRE(b.seqs[i].n_aln == one.seqs[i].n_aln);
            for (int k = 0; k < b.seqs[i].n_aln; ++k) CHECK(same_aln(one.seqs[i].aln[k], b.seqs[i].aln[k]));
        }
    }
}

// The threads claim chunks of reads from a shared counter. Every read must be searched and get
// bwt_match_gap's hits, whatever the thread count, including batches that are and are not a
// multiple of the chunk size, more threads than chunks, an empty batch and -t 0. (That no read is
// searched twice is checked on the claims themselves, in the read_claim_t cases.)
TEST_CASE("aln_search: aln_search_batch gives every read the same hits at any thread count (701 reads, -t 0/2)"
          * doctest::test_suite("unit/aln_search")) {
    check_thread_counts(701, {0, 2});
}

TEST_CASE("aln_search: aln_search_batch gives every read the same hits at any thread count (701 reads, -t 3/7)"
          * doctest::test_suite("unit/aln_search")) {
    check_thread_counts(701, {3, 7});
}

TEST_CASE("aln_search: aln_search_batch gives every read the same hits at any thread count (701 reads, -t 16/40)"
          * doctest::test_suite("unit/aln_search")) {
    check_thread_counts(701, {16, 40});
}

TEST_CASE("aln_search: aln_search_batch gives every read the same hits at any thread count (640 reads, -t 0/2)"
          * doctest::test_suite("unit/aln_search")) {
    check_thread_counts(640, {0, 2});
}

TEST_CASE("aln_search: aln_search_batch gives every read the same hits at any thread count (640 reads, -t 3/7)"
          * doctest::test_suite("unit/aln_search")) {
    check_thread_counts(640, {3, 7});
}

TEST_CASE("aln_search: aln_search_batch gives every read the same hits at any thread count (640 reads, -t 16/40)"
          * doctest::test_suite("unit/aln_search")) {
    check_thread_counts(640, {16, 40});
}

TEST_CASE("aln_search: aln_search_batch gives every read the same hits at any thread count (0 reads)"
          * doctest::test_suite("unit/aln_search")) {
    check_thread_counts(0, {0, 2, 3, 7, 16, 40});
}

// Thread creation hooks for aln_thread_create: one that always fails and one that fails every
// other call; ThreadCreateHook installs one for a scope and puts pthread_create back.
std::atomic<int> create_calls{0};
int create_fail_all(pthread_t *, const pthread_attr_t *, void *(*)(void *), void *)
{
    create_calls.fetch_add(1);
    return EAGAIN;
}
int create_fail_odd(pthread_t *t, const pthread_attr_t *a, void *(*f)(void *), void *d)
{
    return create_calls.fetch_add(1) % 2 ? EAGAIN : pthread_create(t, a, f, d);
}
struct ThreadCreateHook {
    explicit ThreadCreateHook(int (*f)(pthread_t *, const pthread_attr_t *, void *(*)(void *), void *))
        : prev(ba::aln_thread_create) { ba::aln_thread_create = f; }
    ~ThreadCreateHook() { ba::aln_thread_create = prev; }
    int (*prev)(pthread_t *, const pthread_attr_t *, void *(*)(void *), void *);
};

// When the search threads cannot be created, the calling thread searches in their place: with
// every creation failing it searches the whole batch alone, with some failing it shares the batch
// with the threads that started. Every read gets the -t 1 hits.
TEST_CASE("aln_search: aln_search_batch searches every read when its threads cannot be created"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    std::vector<std::string> reads = claim_reads(300);
    ba::gap_opt_t opt = make_opt(2, 1);
    Batch one(reads);
    ba::aln_search_batch(ix.bwt, one.n, one.seqs, &opt, 1);
    long with_hits = 0;
    for (int i = 0; i < one.n; ++i) with_hits += one.seqs[i].n_aln > 0;
    CHECK(with_hits > one.n / 2); // not vacuous
    struct { const char *name; int (*f)(pthread_t *, const pthread_attr_t *, void *(*)(void *), void *); } hooks[] = {
        {"every creation fails", create_fail_all}, {"every other creation fails", create_fail_odd}};
    for (const auto &h : hooks) {
        for (int nt : {2, 5}) {
            INFO(h.name << ", -t " << nt);
            create_calls = 0;
            ThreadCreateHook hook(h.f);
            Batch b(reads);
            for (int i = 0; i < b.n; ++i) b.seqs[i].n_aln = -1;
            ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, nt);
            CHECK(create_calls == nt); // every creation went through the hook
            for (int i = 0; i < b.n; ++i) {
                INFO("read " << i);
                REQUIRE(b.seqs[i].n_aln == one.seqs[i].n_aln); // searched (not -1), with the same hits
                for (int k = 0; k < b.seqs[i].n_aln; ++k) CHECK(same_aln(one.seqs[i].aln[k], b.seqs[i].aln[k]));
            }
        }
    }
}

// read_claim_t: threads claiming at once get disjoint chunks of at most ALN_CLAIM_CHUNK reads that
// cover [0, n) exactly once, and every claim after the counter is used up returns -1. The threads
// start claiming together (a spin barrier) and each configuration is repeated `reps` times, so the
// claims overlap more often (not guaranteed); each read's owner is set with an atomic exchange, so
// two claims of the same read are always seen.
void check_concurrent_claims(std::initializer_list<int> ns, int reps)
{
    for (int n : ns) {
        for (int nt : {1, 4, 16}) {
            for (int rep = 0; rep < reps; ++rep) {
                INFO("n " << n << ", " << nt << " threads, repeat " << rep);
                ba::read_claim_t claim(n);
                std::unique_ptr<std::atomic<int>[]> owner(new std::atomic<int>[n > 0 ? n : 1]);
                for (int i = 0; i < n; ++i) owner[i].store(-1, std::memory_order_relaxed);
                std::vector<char> bad(nt, 0);
                std::atomic<int> ready{0};
                std::vector<std::thread> th;
                for (int t = 0; t < nt; ++t)
                    th.emplace_back([&, t] {
                        ready.fetch_add(1);
                        while (ready.load() < nt) std::this_thread::yield();
                        int st, en;
                        while ((st = claim.claim(&en)) >= 0) {
                            if (en <= st || en - st > ba::ALN_CLAIM_CHUNK || en > n) bad[t] = 1;
                            for (int i = st; i < en && i < n; ++i)
                                if (owner[i].exchange(t, std::memory_order_relaxed) != -1) bad[t] = 1; // claimed twice
                        }
                        if (claim.claim(&en) >= 0) bad[t] = 1; // used up stays used up
                    });
                for (auto &x : th) x.join();
                for (int t = 0; t < nt; ++t) CHECK(!bad[t]);
                long covered = 0;
                for (int i = 0; i < n; ++i) covered += owner[i].load() >= 0;
                CHECK(covered == n);
            }
        }
        // one thread: exactly [k * ALN_CLAIM_CHUNK, min((k + 1) * ALN_CLAIM_CHUNK, n)) for k = 0, 1, ...
        ba::read_claim_t claim(n);
        int st, en = -1, k = 0;
        while ((st = claim.claim(&en)) >= 0) {
            CHECK(st == k * ba::ALN_CLAIM_CHUNK);
            CHECK(en == std::min((k + 1) * ba::ALN_CLAIM_CHUNK, n));
            ++k;
        }
        CHECK(k == (n + ba::ALN_CLAIM_CHUNK - 1) / ba::ALN_CLAIM_CHUNK);
    }
}

TEST_CASE("aln_search: read_claim_t chunks cover the batch once under concurrent claims (at most two chunks)"
          * doctest::test_suite("unit/aln_search")) {
    check_concurrent_claims({0, 1, 63, 64, 65}, 3);
}

TEST_CASE("aln_search: read_claim_t chunks cover the batch once under concurrent claims (about ten chunks)"
          * doctest::test_suite("unit/aln_search")) {
    check_concurrent_claims({640, 701}, 3);
}

TEST_CASE("aln_search: read_claim_t chunks cover the batch once under concurrent claims (1563 chunks)"
          * doctest::test_suite("unit/aln_search")) {
    check_concurrent_claims({100000}, 2);
}

// read_claim_t at the end of a batch of INT_MAX reads: the last chunk's end does not overflow, and
// the counter does not wrap however many claims follow (each would add ALN_CLAIM_CHUNK to it).
TEST_CASE("aln_search: read_claim_t ends a batch of INT_MAX reads without overflowing"
          * doctest::test_suite("unit/aln_search")) {
    ba::read_claim_t claim(INT_MAX, INT_MAX - 100);
    int en = 0;
    CHECK(claim.claim(&en) == INT_MAX - 100);
    CHECK(en == INT_MAX - 100 + ba::ALN_CLAIM_CHUNK);
    CHECK(claim.claim(&en) == INT_MAX - 100 + ba::ALN_CLAIM_CHUNK);
    CHECK(en == INT_MAX);
    bool used_up = true;
    for (int i = 0; i < 1000000; ++i) used_up = used_up && claim.claim(&en) == -1;
    CHECK(used_up);
}

// Reads for the duplicate tests: exact repeats of reads with and without hits, reads that share
// their length and 16 bases at each end but differ in the middle, reads that are a prefix of
// another, short reads (under 8 bases), and N or IUPAC runs (both code 4, so "NNNN" and "RYKM" are
// the same read to the search).
std::vector<std::string> dup_test_reads(int n, uint32_t seed)
{
    const std::string &s1 = c1();
    uint32_t x = seed;
    auto rnd = [&x](uint32_t m) { x = x * 1103515245u + 12345u; return (x >> 16) % m; };
    std::vector<std::string> distinct;
    for (int i = 0; i < 40; ++i) {
        int len = 1 + (int)rnd(60);
        std::string r = s1.substr(rnd((uint32_t)(s1.size() - len)), len);
        if (i % 3 == 1) r[rnd(len)] = r[0] == 'A' ? 'C' : 'A';
        distinct.push_back(r);
    }
    { std::string a = s1.substr(200, 50), b = a; b[25] = b[25] == 'G' ? 'T' : 'G'; distinct.push_back(a); distinct.push_back(b); }
    { std::string a = s1.substr(320, 33), b = a; b[16] = b[16] == 'G' ? 'T' : 'G'; distinct.push_back(a); distinct.push_back(b); }
    distinct.push_back(s1.substr(80, 40));
    distinct.push_back(s1.substr(80, 41)); // the previous read plus one base
    distinct.push_back(std::string(30, 'N'));
    distinct.push_back("RYKMSWRYKMSWRYKMSWRYKMSWRYKMSW"); // all code 4, the same read as 30 N
    distinct.push_back(std::string(30, 'A'));
    // one length, the same 16 bases at each end, different middles: told apart only by the middle
    for (int m = 0; m < 6; ++m) {
        std::string r = s1.substr(100, 16) + s1.substr(150 + 7 * m, 18) + s1.substr(300, 16);
        distinct.push_back(r);
    }
    std::vector<std::string> reads;
    for (int i = 0; i < n; ++i) reads.push_back(distinct[rnd((uint32_t)distinct.size())]);
    return reads;
}

// The bases of every read of a batch as the search sees them (codes, so N and IUPAC codes are one),
// keyed with the length.
std::string read_key(const ba::bwa_seq_t &p) { return std::string((const char*)p.seq, p.len); }

TEST_CASE("aln_search: find_dup_reads points each read at the first read with its length and bases"
          * doctest::test_suite("unit/aln_search")) {
    // n = 17000 computes the fingerprints on the thread pool at -t 16; n = 5000 is every copy of
    // one read, which takes one slot however many copies there are
    struct Run { int n; int nt; };
    const Run runs[] = {{0, 1}, {1, 4}, {2, 1}, {3, 16}, {17, 4}, {500, 1}, {500, 16},
                        {3000, 1}, {3000, 4}, {3000, 16}, {5000, 1}, {5000, 16}, {17000, 16}};
    for (const Run &run : runs) {
        const int n = run.n, nt = run.nt;
        INFO("batch of " << n << ", " << nt << " threads");
        auto reads = dup_test_reads(n, 99 + n);
        if (n == 5000) reads.assign(n, c1().substr(10, 45));
        std::vector<int> rep(n, -2); // an entry left unwritten fails the check below
        std::vector<int> first(n);
        int n_dups = 0, expected_dups = 0;
        {
            Batch b(reads);
            n_dups = ba::detail::find_dup_reads(b.n, b.seqs, rep.data(), nt);
            std::map<std::string, int> seen; // independent of the fingerprint and the table
            for (int i = 0; i < n; ++i) {
                auto it = seen.emplace(read_key(b.seqs[i]), i).first;
                first[i] = it->second;
                expected_dups += first[i] != i;
            }
        }
        for (int i = 0; i < n; ++i) {
            INFO("read " << i << " (" << reads[i] << ")");
            CHECK(rep[i] == first[i]);
        }
        CHECK(n_dups == expected_dups);
        if (n >= 500) CHECK(n_dups > n / 2); // not vacuous
    }
}

namespace {

// Every field of a read, its name/seq/qual bytes included, except the aln pointer itself (the
// hits are compared by value).
void check_same_read(const ba::bwa_seq_t &a, const ba::bwa_seq_t &b)
{
    CHECK(std::string(a.name) == std::string(b.name));
    CHECK((int)a.len == (int)b.len);
    CHECK(std::string((const char*)a.seq, a.len) == std::string((const char*)b.seq, b.len));
    CHECK(std::string((const char*)a.rseq, a.len) == std::string((const char*)b.rseq, b.len));
    CHECK(std::string((const char*)a.qual, a.len) == std::string((const char*)b.qual, b.len));
    CHECK((int)a.strand == (int)b.strand);
    CHECK((int)a.type == (int)b.type);
    CHECK((int)a.extra_flag == (int)b.extra_flag);
    CHECK((int)a.n_mm == (int)b.n_mm);
    CHECK((int)a.n_gapo == (int)b.n_gapo);
    CHECK((int)a.n_gape == (int)b.n_gape);
    CHECK((int)a.mapQ == (int)b.mapQ);
    CHECK(a.score == b.score);
    CHECK(a.clip_len == b.clip_len);
    CHECK(a.n_multi == b.n_multi);
    CHECK(a.sa == b.sa);
    CHECK(a.pos == b.pos);
    CHECK((uint64_t)a.c1 == (uint64_t)b.c1);
    CHECK((uint64_t)a.c2 == (uint64_t)b.c2);
    CHECK((int)a.seQ == (int)b.seQ);
    CHECK(a.ref_shift == b.ref_shift);
    CHECK(a.n_cigar == b.n_cigar);
    CHECK(a.tid == b.tid);
    CHECK(std::string(a.bc) == std::string(b.bc));
    CHECK((int)a.full_len == (int)b.full_len);
    CHECK((int)a.nm == (int)b.nm);
    REQUIRE(a.n_aln == b.n_aln);
    for (int k = 0; k < a.n_aln; ++k) CHECK(same_aln(a.aln[k], b.aln[k]));
}

} // namespace

// Duplicated reads are searched once, as a compacted batch of the distinct reads; every read
// still gets bwt_match_gap's hits, in an aln array of its own, and is back at its index with every
// field as a read-by-read search leaves it.
TEST_CASE("aln_search: aln_search_batch gives duplicated reads bwt_match_gap's hits in their own arrays"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    auto reads = dup_test_reads(300, 7);
    long compared = 0, with_hits = 0, dups = 0;
    for (int nt : {1, 3, 16}) {
        for (int md : {0, 2}) {
            ba::gap_opt_t opt = make_opt(md, 1);
            Batch plain(reads), b(reads);
            for (int i = 0; i < b.n; ++i) {
                for (ba::bwa_seq_t *p : {plain.seqs + i, b.seqs + i}) {
                    p->n_aln = -1; p->c1 = 7; p->c2 = 7; p->sa = 7; p->type = BWA_TYPE_UNIQUE;
                }
            }
            std::vector<ba::bwa_seq_t> before(b.seqs, b.seqs + b.n); // the pointers each read owns
            CHECK(ba::aln_search_batch(ix.bwt, plain.n, plain.seqs, &opt, nt) == 0);
            ba::aln_dup_state_t st;
            const int skipped = ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, nt, &st);
            const int cap = ba::aln_batch_max_gapo(b.n, b.seqs, &opt);
            std::vector<int> rep(b.n);
            CHECK(skipped == ba::detail::find_dup_reads(b.n, b.seqs, rep.data(), nt));
            CHECK(skipped > b.n / 2); // the duplicates were not searched
            CHECK(st.skip_left == 0);  // a batch with duplicates leaves the check on
            for (int i = 0; i < b.n; ++i) {
                INFO("-t " << nt << ", -n " << md << ", read " << i << " (" << reads[i] << ")");
                GapResult ref, job;
                both_loops(ix.bwt, to_codes(reads[i]), opt, ref, job, cap);
                REQUIRE(b.seqs[i].n_aln == (int)ref.aln.size());
                for (int k = 0; k < b.seqs[i].n_aln; ++k) CHECK(same_aln(ref.aln[k], b.seqs[i].aln[k]));
                check_same_read(b.seqs[i], plain.seqs[i]);
                // the entry that went back to index i is read i's own
                CHECK(b.seqs[i].name == before[i].name);
                CHECK(b.seqs[i].seq == before[i].seq);
                CHECK(b.seqs[i].rseq == before[i].rseq);
                CHECK(b.seqs[i].qual == before[i].qual);
                CHECK(b.seqs[i].aln != nullptr);
                if (rep[i] != i) {
                    CHECK(b.seqs[i].aln != b.seqs[rep[i]].aln);
                    ++dups;
                }
                ++compared;
                with_hits += !ref.aln.empty();
            }
        }
    }
    CHECK(compared == 6L * 300);
    CHECK(dups > compared / 2);
    CHECK(with_hits > compared / 4);
}

// A batch with too few duplicates turns the check off for its stream's next ALN_DUP_RECHECK - 1
// batches, which are searched read by read (aln_search_batch returns 0) and still get the same
// hits; the batch after them is checked again, and a one-read batch counts as one of them. Each
// stream has its own state: two streams in turn (paired-end's two files) do not turn each other's
// check off.
TEST_CASE("aln_search: batches that skip the duplicate check give the same hits"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    ba::gap_opt_t opt = make_opt(2, 1);
    std::vector<std::string> distinct;
    for (int i = 0; i < 40; ++i) distinct.push_back(c1().substr(20 + 13 * i, 30));
    auto dup = dup_test_reads(3000, 5);
    std::vector<std::vector<ba::bwt_aln1_t>> ref(dup.size());
    {
        Batch b(dup);
        CHECK(ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 16) == 0);
        for (int i = 0; i < b.n; ++i) ref[i].assign(b.seqs[i].aln, b.seqs[i].aln + b.seqs[i].n_aln);
    }
    auto check_ref = [&](const Batch &b) {
        for (int i = 0; i < b.n; ++i) {
            REQUIRE(b.seqs[i].n_aln == (int)ref[i].size());
            for (int j = 0; j < b.seqs[i].n_aln; ++j) CHECK(same_aln(ref[i][j], b.seqs[i].aln[j]));
        }
    };
    ba::aln_dup_state_t st;
    {
        Batch b(distinct);
        CHECK(ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 4, &st) == 0);
        CHECK(st.skip_left == ba::ALN_DUP_RECHECK - 1);
    }
    for (int k = 1; k <= ba::ALN_DUP_RECHECK; ++k) {
        Batch b(dup);
        const int skipped = ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 16, &st);
        INFO("batch " << k << " after the batch without duplicates");
        if (k < ba::ALN_DUP_RECHECK) CHECK(skipped == 0); // every read searched
        else CHECK(skipped > b.n / 2);                    // checked again
        check_ref(b);
    }
    // two streams in turn, as paired-end searches R1 then R2: the stream without duplicates turns
    // only its own check off, every batch of the other stream is still deduplicated
    ba::aln_dup_state_t r1, r2;
    for (int k = 0; k < 2 * ba::ALN_DUP_RECHECK + 1; ++k) {
        INFO("batch pair " << k);
        { Batch b(distinct); CHECK(ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 4, &r1) == 0); }
        Batch b(dup);
        CHECK(ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 4, &r2) > b.n / 2);
        check_ref(b);
    }
    // a one-read batch is a batch of the stream too: it counts toward the batches skipped
    ba::aln_dup_state_t one;
    {
        Batch b(distinct);
        CHECK(ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 4, &one) == 0);
        CHECK(one.skip_left == ba::ALN_DUP_RECHECK - 1);
    }
    for (int k = 1; k < ba::ALN_DUP_RECHECK; ++k) {
        Batch b(std::vector<std::string>{distinct[0]});
        CHECK(ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 4, &one) == 0);
        CHECK(one.skip_left == ba::ALN_DUP_RECHECK - 1 - k);
    }
    {
        Batch b(dup);
        CHECK(ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 16, &one) > b.n / 2); // checked again
        check_ref(b);
    }
}

std::vector<std::string> sample_test_reads(int n, int dup_per_mille, uint32_t seed);

// Batches of at least ALN_DUP_SAMPLE_MIN reads go through the samples: one without duplicates is
// searched read by read and turns the check off, one with duplicates gets the full pass, and its
// reads get the hits a read-by-read search gives them.
TEST_CASE("aln_search: a sampled batch with duplicates gives every read the read-by-read hits"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    ba::gap_opt_t opt = make_opt(2, 1);
    const int n = ba::ALN_DUP_SAMPLE_MIN;
    {
        ba::aln_dup_state_t st;
        Batch b(sample_test_reads(n, 0, 11));
        CHECK(ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 16, &st) == 0);
        CHECK(st.skip_left == ba::ALN_DUP_RECHECK - 1); // the sample said no
    }
    // copies of reads from the reference (with hits) and random reads (none), 40% duplicates
    std::vector<std::string> reads = sample_test_reads(n, 400, 12);
    for (int i = 0; i < n; i += 3) reads[i] = c1().substr(i % 400, 36);
    Batch plain(reads);
    REQUIRE(ba::aln_search_batch(ix.bwt, plain.n, plain.seqs, &opt, 16) == 0);
    for (int nt : {1, 16}) {
        INFO("-t " << nt);
        ba::aln_dup_state_t st;
        Batch b(reads);
        CHECK(ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, nt, &st) > n / 4);
        long with_hits = 0;
        for (int i = 0; i < n; ++i) {
            REQUIRE(b.seqs[i].n_aln == plain.seqs[i].n_aln);
            for (int k = 0; k < b.seqs[i].n_aln; ++k) CHECK(same_aln(b.seqs[i].aln[k], plain.seqs[i].aln[k]));
            with_hits += b.seqs[i].n_aln > 0;
        }
        CHECK(with_hits > n / 4);
    }
}

// Random reads (no two alike) with copies of earlier reads mixed in at a given rate.
std::vector<std::string> sample_test_reads(int n, int dup_per_mille, uint32_t seed)
{
    std::mt19937 gen(seed);
    auto rnd = [&gen](uint32_t m) { return (uint32_t)(gen() % m); };
    std::vector<std::string> reads;
    reads.reserve(n);
    for (int i = 0; i < n; ++i) {
        if (i > 0 && (int)rnd(1000) < dup_per_mille) { reads.push_back(reads[rnd((uint32_t)i)]); continue; }
        std::string r(30 + rnd(70), 'A');
        for (char &c : r) c = "ACGT"[rnd(4)];
        reads.push_back(r);
    }
    return reads;
}

namespace {

// A read of c1 at some offset whose key is (or is not) sampled.
std::string read_keyed(bool sampled, int len)
{
    for (int off = 0; off + len <= (int)c1().size(); ++off) {
        Batch b({c1().substr(off, len)});
        if (ba::detail::dup_key_sampled(b.seqs) == sampled) return c1().substr(off, len);
    }
    FAIL("no read of c1 with the wanted key");
    return "";
}

} // namespace

TEST_CASE("aln_search: the duplicate samples run the full pass only when the batch has duplicates"
          * doctest::test_suite("unit/aln_search")) {
    const int n = 2 * ba::ALN_DUP_SAMPLE_MIN;
    { Batch b(sample_test_reads(n, 0, 1)); CHECK(ba::detail::dup_sample_check(b.n, b.seqs) == 0); }
    { Batch b(sample_test_reads(n, 1, 2)); CHECK(ba::detail::dup_sample_check(b.n, b.seqs) == 0); }   // 0.1%
    { Batch b(sample_test_reads(n, 50, 3)); CHECK(ba::detail::dup_sample_check(b.n, b.seqs) == 1); }  // 5%
    { Batch b(sample_test_reads(n, 400, 4)); CHECK(ba::detail::dup_sample_check(b.n, b.seqs) == 1); } // 40%
    // too small to sample: the full pass decides
    { Batch b(sample_test_reads(ba::ALN_DUP_SAMPLE_MIN - 1, 0, 5)); CHECK(ba::detail::dup_sample_check(b.n, b.seqs) == 1); }
    // reads that share their key words but differ between them, none alike: one key, so the key
    // sample is all or none and cannot decide
    {
        auto reads = sample_test_reads(n, 0, 6);
        for (auto &r : reads) { r.resize(40, 'C'); r.replace(0, 8, "ACGTACGT"); r.replace(16, 8, "TTGGCCAA"); r.replace(32, 8, "GATTACAG"); }
        Batch b(reads);
        CHECK(ba::detail::dup_sample_by_key(b.n, b.seqs) == 1);
    }
}

TEST_CASE("aln_search: the key sample cannot decide when it is empty or over-full"
          * doctest::test_suite("unit/aln_search")) {
    // every copy of one read whose key is not sampled: an empty sample
    {
        Batch b(std::vector<std::string>(2 * ba::ALN_DUP_SAMPLE_MIN, read_keyed(false, 45)));
        CHECK(ba::detail::dup_sample_by_key(b.n, b.seqs) == 1);
    }
    // every copy of one read whose key is sampled, more copies than the sample's buffer holds:
    // the sample stops at its cap (an index past the buffer would overrun it)
    {
        Batch b(std::vector<std::string>(40000, read_keyed(true, 45)));
        REQUIRE(ba::detail::dup_key_sampled(b.seqs));
        CHECK(ba::detail::dup_sample_by_key(b.n, b.seqs) == 1);
    }
}

TEST_CASE("aln_search: the position sample catches a read with many copies whose key is not sampled"
          * doctest::test_suite("unit/aln_search")) {
    const int n = 2 * ba::ALN_DUP_SAMPLE_MIN;
    auto reads = sample_test_reads(n, 0, 7);
    const std::string hot = read_keyed(false, 45);
    std::mt19937 gen(8);
    for (int i = 0; i < n; ++i)
        if (gen() % 10 < 3) reads[i] = hot; // 30% of the batch, not in the key sample
    Batch b(reads);
    CHECK(ba::detail::dup_sample_by_key(b.n, b.seqs) == 0);
    CHECK(ba::detail::dup_sample_by_position(b.n, b.seqs) == 1);
    CHECK(ba::detail::dup_sample_check(b.n, b.seqs) == 1);
    // without the copies, neither sample has duplicates
    Batch none(sample_test_reads(n, 0, 7));
    CHECK(ba::detail::dup_sample_by_position(none.n, none.seqs) == 0);
}

// The resumable width walk (width_walk_init/width_walk_run, which the driver interleaves) must
// write exactly what bwt_cal_width writes, and end on the same bid.
TEST_CASE("aln_search: width_walk_run matches bwt_cal_width"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    auto contigs = aln_test::test_contigs();
    const std::string &s1 = contigs[0].second;
    auto flip = [](std::string r, size_t i) { r[i] = r[i] == 'A' ? 'T' : 'A'; return r; };
    std::vector<std::string> reads;
    reads.push_back("");                                  // len 0
    reads.push_back("A");                                 // len 1
    reads.push_back(s1.substr(10, 1));
    reads.push_back(std::string(40, 'N'));                // all N
    { std::string r = s1.substr(60, 50); r[20] = r[21] = r[22] = 'N'; reads.push_back(r); } // N run mid-read
    { std::string r = s1.substr(60, 50); r[7] = 'N'; reads.push_back(r); }
    reads.push_back(flip(s1.substr(300, 60), 30));        // mid-read miss (k > l restart)
    reads.push_back(s1.substr(300, 28) + "ACGTTGCAACGTTGCAGGCCTTAAGGCC"); // match, then off-reference
    reads.push_back(s1.substr(500, 32));                  // seed_len
    reads.push_back(s1.substr(500, 33));                  // seed_len + 1
    reads.push_back(s1.substr(150, 400));                 // long (c1 is 600 bp)
    reads.push_back(flip(flip(s1.substr(150, 400), 100), 300));
    long restarts = 0;
    for (const std::string &r : reads) {
        INFO("read " << r);
        std::vector<uint8_t> codes = to_codes(r);
        const int len = (int)codes.size();
        std::vector<ba::bwt_width_t> a(len + 1), b(len + 1);
        for (auto &x : a) { x.w = 0; x.bid = 0; }
        for (auto &x : b) { x.w = 0; x.bid = 0; }
        int bid = ba::bwt_cal_width(ix.bwt, len, codes.data(), a.data());
        ba::width_walk_t ww;
        ba::width_walk_init(&ww, ix.bwt, len, codes.data(), b.data());
        int yields = 0;
        while (!ba::width_walk_run(&ww, ix.bwt))
            if (++yields >= 10000000) break;
        // one yield before each Occ lookup, i.e. per non-N base, so the walk interleaves
        int lookups = 0;
        for (uint8_t c : codes) lookups += c < 4;
        CHECK(yields == lookups);
        CHECK(ww.bid == bid);
        for (int i = 0; i <= len; ++i) {
            CHECK(a[i].w == b[i].w);
            CHECK(a[i].bid == b[i].bid);
        }
        restarts += bid > 1;
    }
    CHECK(restarts >= 6); // restarts are exercised
}

// The search packs the remaining read length into 16 bits of each stack entry, so 65,535 bases
// is the longest read it can hold (read input refuses longer ones). At that boundary an N-free
// read that matches nothing must give no hit at all: a wrapped length would start the search
// near i == 0 and report a zero-score hit that matched no bases. Asserted directly, not by
// comparing two implementations.
TEST_CASE("aln_search: a 65535-base read that matches nothing gives no hit"
          * doctest::test_suite("unit/aln_search")) {
    SearchIndex &ix = index_fixture();
    uint32_t state = 4242;
    const std::string r = aln_test::lcg_dna(state, 65535); // the index's contigs are 600 bp or less
    REQUIRE(r.find('N') == std::string::npos);
    const std::vector<uint8_t> codes = to_codes(r);
    ba::gap_opt_t opt = make_opt(2, 1);
    GapResult ref, job;
    both_loops(ix.bwt, codes, opt, ref, job);
    CHECK(ref.aln.empty());
    CHECK(job.aln.empty());
    Batch b({r});
    ba::aln_search_batch(ix.bwt, b.n, b.seqs, &opt, 1);
    REQUIRE(b.n == 1);
    CHECK(b.seqs[0].n_aln == 0);
}

TEST_CASE("aln_search: gap_scores_fit holds only when no score within the limits can reach the stack bound"
          * doctest::test_suite("unit/aln_search")) {
    namespace ba = bwa_aln;
    ba::gap_opt_t *o = ba::gap_init_opt();
    REQUIRE((o->mode & BWA_MODE_GAPE) != 0);
    o->max_diff = 4;
    CHECK(ba::gap_scores_fit(o, ba::GAP_SCORE_LIMIT)); // the defaults
    o->max_diff = 3; o->s_gapo = o->s_gape = 1;
    o->s_mm = 682; CHECK(ba::gap_scores_fit(o, ba::GAP_SCORE_LIMIT));  // 3 x 682 = 2046
    o->s_mm = 683; CHECK(!ba::gap_scores_fit(o, ba::GAP_SCORE_LIMIT)); // 3 x 683 = 2049
    o->s_mm = 2048; CHECK(!ba::gap_scores_fit(o, ba::GAP_SCORE_LIMIT)); // one mismatch is too much
    o->s_mm = 3; o->s_gapo = 700; CHECK(!ba::gap_scores_fit(o, ba::GAP_SCORE_LIMIT)); // gap opens too
    o->s_gapo = 11; o->s_gape = 700; CHECK(!ba::gap_scores_fit(o, ba::GAP_SCORE_LIMIT)); // extensions too
    // without GAPE, extensions are not differences: up to max_gape of them come on top
    o->mode &= ~BWA_MODE_GAPE; o->s_gape = 4; o->max_gape = 6;
    CHECK(ba::gap_scores_fit(o, 3 * 11 + 6 * 4 + 1));
    CHECK(!ba::gap_scores_fit(o, 3 * 11 + 6 * 4));
    o->max_diff = INT_MAX; CHECK(!ba::gap_scores_fit(o, ba::GAP_SCORE_LIMIT));
    free(o);
}

// BWA_MODE_KEEP_DIFF (under positive -e without -N: the plain --known-snvs ALT-window search,
// ks_window_opt, and the second searches, ks_research, which also set NONSTOP and so take no cut
// from their own hits anyway): the first hit leaves the read's difference budget as it is instead
// of tightening it to the top-2 ceiling, but still sets the score cut (best + M) and counts toward
// the -R stop. What the bit changes for hits past that ceiling is in the tests below.
TEST_CASE("aln_search: BWA_MODE_KEEP_DIFF takes no top-2 ceiling; the score cut and -R stop still apply"
          * doctest::test_suite("unit/aln_search")) {
    uint32_t st = 4242;
    const std::string a = aln_test::lcg_dna(st, 60), b = aln_test::lcg_dna(st, 60);
    auto mutate = [](std::string s, std::initializer_list<int> at) {
        for (int q : at) s[q] = std::string("CATG")[std::string("ACGT").find(s[q])];
        return s;
    };
    char gap_base = 'A';
    for (char base : std::string("ACGT"))
        if (base != a[29] && base != a[30]) { gap_base = base; break; }
    // Read a: P (a with one base deleted after base 30), G (five mismatches), H (six mismatches).
    // Read b: two exact copies and one with a mismatch. start[i] is segment i's 0-based start.
    std::string text = aln_test::lcg_dna(st, 300);
    std::vector<int64_t> start;
    for (const std::string &seg : {a.substr(0, 30) + gap_base + a.substr(30), mutate(a, {5, 15, 25, 35, 45}),
                                   mutate(a, {4, 14, 24, 34, 44, 54}), b, b, mutate(b, {30})}) {
        start.push_back((int64_t)text.size());
        text += seg + aln_test::lcg_dna(st, 300);
    }
    enum { P, G, H, B1, B2, B_MM };
    SearchIndex ix({{"k1", text}});
    auto search = [&](const std::string &read, const ba::gap_opt_t &opt) {
        std::unique_ptr<Batch> batch(new Batch(std::vector<std::string>{read}));
        REQUIRE(ba::aln_search_batch(ix.bwt, batch->n, batch->seqs, &opt, 1) == 0);
        return batch;
    };
    // Checks every count of alignment x (and its score); its SA rows are checked separately.
    auto check_counts = [](const ba::bwt_aln1_t &x, int n_mm, int n_del, int score) {
        CHECK((int)x.n_mm == n_mm); CHECK((int)x.n_gapo == (n_del > 0));
        CHECK((int)x.n_gape == (n_del > 1 ? n_del - 1 : 0));
        CHECK((int)x.n_ins == 0); CHECK((int)x.n_del == n_del); CHECK((int)x.score == score);
    };

    SUBCASE("the score cut from the first hit still bounds the search") {
        // -M 1 -O 4 -E 1, -n 6, positive -e. P is the first hit: 4, one difference, so the top-2
        // ceiling is 2 and the score cut 5. G (5, five differences) is within the score cut but past
        // the ceiling: only the budget-keeping search finds it. H (6, six differences) is within -n
        // but past the score cut, which must still drop it.
        ba::gap_opt_t opt = make_opt(6, 1);
        opt.s_mm = 1; opt.s_gapo = 4; opt.s_gape = 1; opt.seed_len = 1024;
        opt.mode &= ~BWA_MODE_GAPE; opt.max_gape = 5;
        const auto stock = search(a, opt);
        REQUIRE(stock->seqs[0].n_aln == 1);
        check_counts(stock->seqs[0].aln[0], 0, 1, 4);
        check_planted(ix.bwt, stock->seqs[0].aln[0], start[P], 61); // P: the read plus one deleted base
        opt.mode |= BWA_MODE_KEEP_DIFF;
        const auto keep = search(a, opt);
        const ba::bwa_seq_t &s = keep->seqs[0];
        // P and G only, in score order: H (score 6) is past the score cut.
        REQUIRE(s.n_aln == 2);
        CHECK(same_aln(s.aln[0], stock->seqs[0].aln[0]));
        check_counts(s.aln[1], 5, 0, 5); // G: the ceiling was not taken
        check_planted(ix.bwt, s.aln[1], start[G], 60);
        CHECK(s.top2b == 0);
    }
    SUBCASE("the -R stop still ends the search") {
        // Default penalties, -n 3, -R 1, positive -e: b's two exact copies (one interval of width
        // 2) pass -R 1, so the one-mismatch copy, within the score cut and the ceiling, ends the
        // search on -R before it is added, as without the bit.
        ba::gap_opt_t opt = make_opt(3, 1);
        opt.seed_len = 1024; opt.max_top2 = 1;
        opt.mode &= ~BWA_MODE_GAPE; opt.max_gape = 5;
        const auto stock = search(b, opt);
        opt.mode |= BWA_MODE_KEEP_DIFF;
        const auto keep = search(b, opt);
        // b's two exact copies, one SA interval of width 2: the read's forward strand at each.
        const int64_t l_pac = (int64_t)ix.bwt->seq_len / 2;
        std::vector<int64_t> copies = {2 * l_pac - (start[B1] + 60), 2 * l_pac - (start[B2] + 60)};
        std::sort(copies.begin(), copies.end());
        for (const ba::bwa_seq_t *s : {&stock->seqs[0], &keep->seqs[0]}) {
            CHECK(s->top2b == 1);
            REQUIRE(s->n_aln == 1);
            check_counts(s->aln[0], 0, 0, 0);
            REQUIRE(s->aln[0].l - s->aln[0].k + 1 == 2);
            std::vector<int64_t> rows = {(int64_t)ba::bwt_sa(ix.bwt, s->aln[0].k),
                                         (int64_t)ba::bwt_sa(ix.bwt, s->aln[0].l)};
            std::sort(rows.begin(), rows.end());
            CHECK(rows == copies);
        }
        CHECK(same_aln(keep->seqs[0].aln[0], stock->seqs[0].aln[0]));
    }
}

namespace {

// One read's search as a job (gap_job_start/gap_job_run), prepared as bwa_cal_sa_reg_gap does,
// with the widths gap_shadow left behind when it ended.
struct KeepDiffRun {
    std::vector<ba::bwt_aln1_t> aln;
    std::vector<ba::bwt_width_t> width;
};

KeepDiffRun run_job(const ba::bwt_t *bwt, const std::string &read, const ba::gap_opt_t &opt)
{
    const std::vector<uint8_t> codes = to_codes(read);
    const int len = (int)codes.size();
    REQUIRE(len <= opt.seed_len); // no seeding
    KeepDiffRun out;
    out.width.resize(len + 1);
    ba::bwt_cal_width(bwt, len, codes.data(), out.width.data());
    std::vector<uint8_t> cseq(len + 1);
    for (int k = 0; k < len; ++k) cseq[k] = codes[k] > 3 ? 4 : 3 - codes[k];
    ba::gap_job_t j;
    memset(&j, 0, sizeof j);
    j.opt = opt;
    j.opt.seed_len = 0x7fffffff;
    j.len = len;
    j.seq = cseq.data();
    j.width = out.width.data();
    j.seed_width = nullptr;
    ba::gap_pool_t pool;
    ba::gap_init_pool(&pool, ba::ALN_POOL_KEEP);
    j.stack = ba::gap_init_cstack(opt.max_diff, opt.max_gapo, opt.max_gape, &opt, &pool);
    if (!ba::gap_job_start(&j, bwt)) {
        int guard = 0;
        while (!ba::gap_job_run(&j, bwt)) REQUIRE(++guard < 100000000);
    }
    out.aln.assign(j.aln, j.aln + j.n_aln);
    free(j.aln);
    ba::gap_destroy_cstack(j.stack);
    ba::gap_destroy_pool(&pool);
    return out;
}

// A tandem repeat in which a gapped and an ungapped alignment of the read end at the same reference
// base, so they share one SA row. The read r is 60 bases: its first 40 are periodic with period 4
// except at the bases in `breaks`, its last 20 random. The text holds:
// P: r with p_deleted extra bases after its base 50 (a deletion in the read's alignment).
// T: r with r[36..40) inserted after its base 40. Two alignments end at T's end: B, r from T's
//    start with those four bases deleted, and A, r ungapped over T's last 60 bases (from
//    t_start + 4), which mismatches only at the breaks in the period.
struct TandemText {
    std::string r, text;
    int64_t p_start = 0, t_start = 0;

    explicit TandemText(std::initializer_list<int> breaks, int p_deleted = 2)
    {
        uint32_t st = 9091;
        r.assign(60, 'A');
        const std::string unit = aln_test::lcg_dna(st, 4), tail = aln_test::lcg_dna(st, 20);
        for (int q = 0; q < 4; ++q) r[36 + q] = unit[q];
        for (int q = 35; q >= 0; --q) {
            r[q] = r[q + 4];
            if (std::find(breaks.begin(), breaks.end(), q) != breaks.end())
                r[q] = std::string("CATG")[std::string("ACGT").find(r[q])];
        }
        for (int q = 0; q < 20; ++q) r[40 + q] = tail[q];
        text = aln_test::lcg_dna(st, 300);
        p_start = (int64_t)text.size();
        text += r.substr(0, 50) + aln_test::lcg_dna(st, p_deleted) + r.substr(50) + aln_test::lcg_dna(st, 300);
        t_start = (int64_t)text.size();
        const std::string t = r.substr(0, 40) + r.substr(36, 4) + r.substr(40);
        text += t + aln_test::lcg_dna(st, 300);
        int a_mm = 0;
        for (int q = 0; q < 60; ++q) a_mm += r[q] != t[4 + q];
        REQUIRE(a_mm == (int)breaks.size());
    }
};

std::tuple<int, int, int, int, int, int> hit_counts(const ba::bwt_aln1_t &x)
{
    return std::make_tuple((int)x.n_mm, (int)x.n_gapo, (int)x.n_gape, (int)x.n_ins, (int)x.n_del, (int)x.score);
}

bool same_widths(const KeepDiffRun &a, const KeepDiffRun &b)
{
    if (a.width.size() != b.width.size()) return false;
    for (size_t i = 0; i < a.width.size(); ++i)
        if (a.width[i].w != b.width[i].w || a.width[i].bid != b.width[i].bid) return false;
    return true;
}

} // namespace

// BWA_MODE_KEEP_DIFF searches (the plain --known-snvs ALT-window search and the second searches,
// under positive -e without -N) keep the read's difference budget, so they report hits past their
// own top-2 ceiling (their first hit's differences + 1), which stock's search would not, and the
// caller then filters their hits by a difference cap. Stock's duplicate check drops a gapped hit
// whose SA interval an earlier hit has, and gap_shadow narrows the widths for the bases an added
// hit matched after its last difference; both assume the earlier hit is kept. So a hit past the
// search's own ceiling must not hide one within it.
TEST_CASE("aln_search: under BWA_MODE_KEEP_DIFF a hit past the search's own ceiling hides no hit within it"
          * doctest::test_suite("unit/aln_search")) {
    // -n 3 -o 1, positive -e (-e 5), -M 2 -O 4 -E 1, default -d: a deletion of L bases costs
    // 4 + (L - 1) with one difference. TandemText with breaks at bases 5, 15 and 25:
    // P: 5, one difference: the first hit, so the top-2 ceiling is 2 and the score cut 7.
    // B: 7, one difference; within the ceiling.
    // A: 6, three differences; past the ceiling. Its third difference uses up the budget, so it
    //    ends on the exact-match tail, the only way a hit reaches gap_shadow with bases left after
    //    its last difference (a child pushed on a match resets last_diff_pos to 0).
    // Stock's search takes the ceiling: it finds P and B. A budget-keeping search also finds A, at a
    // lower score than B: B must still be added, and A, which the caller will drop, must not narrow
    // the widths.
    const TandemText f({5, 15, 25});
    const std::string &r = f.r;
    const int64_t p_start = f.p_start, t_start = f.t_start;
    SearchIndex ix({{"k1", f.text}});
    ba::gap_opt_t opt = make_opt(3, 1);
    opt.s_mm = 2; opt.s_gapo = 4; opt.s_gape = 1; opt.seed_len = 1024;
    opt.mode &= ~BWA_MODE_GAPE; opt.max_gape = 5;
    auto counts = hit_counts;
    const auto p_counts = std::make_tuple(0, 1, 1, 0, 2, 5), mm3_counts = std::make_tuple(3, 0, 0, 0, 0, 6),
               b_counts = std::make_tuple(0, 1, 3, 0, 4, 7);
    const KeepDiffRun stock = run_job(ix.bwt, r, opt);
    // gap_job_run without the bit is bwt_match_gap (the parity tests): P, then B.
    REQUIRE(stock.aln.size() == 2);
    CHECK(counts(stock.aln[0]) == p_counts);
    check_planted(ix.bwt, stock.aln[0], p_start, 62);
    CHECK(counts(stock.aln[1]) == b_counts);
    check_planted(ix.bwt, stock.aln[1], t_start, 64);
    opt.mode |= BWA_MODE_KEEP_DIFF;
    const KeepDiffRun keep = run_job(ix.bwt, r, opt);
    // P, A, then B, though B shares A's SA row (stock's duplicate check would have dropped B).
    REQUIRE(keep.aln.size() == 3);
    CHECK(same_aln(keep.aln[0], stock.aln[0]));
    CHECK(counts(keep.aln[1]) == mm3_counts);
    check_planted(ix.bwt, keep.aln[1], t_start + 4, 60);
    CHECK(same_aln(keep.aln[2], stock.aln[1]));
    CHECK(keep.aln[1].k == keep.aln[2].k); CHECK(keep.aln[1].l == keep.aln[2].l);
    // The widths are as the stock search left them: A, past the ceiling, did not narrow them.
    CHECK(same_widths(keep, stock));
    // Control: a search that takes no ceiling but keeps stock's rules (NONSTOP alone, which also
    // takes no score cut, so it can go on to hits past the score cut) finds P and then A as its
    // first two hits, and never adds a gapped hit at A's SA row: B is dropped as A's duplicate. Its
    // widths end up narrower than the stock search's; A's shadow is one cause, but the hits it adds
    // after A shadow too, so the widths alone do not show which.
    ba::gap_opt_t nonstop = opt;
    nonstop.mode = (nonstop.mode & ~BWA_MODE_KEEP_DIFF) | BWA_MODE_NONSTOP;
    const KeepDiffRun ctl = run_job(ix.bwt, r, nonstop);
    REQUIRE(ctl.aln.size() >= 2);
    CHECK(same_aln(ctl.aln[0], keep.aln[0]));
    CHECK(same_aln(ctl.aln[1], keep.aln[1]));
    bool ctl_b = false;
    for (const ba::bwt_aln1_t &x : ctl.aln) ctl_b |= x.k == keep.aln[2].k && x.l == keep.aln[2].l && x.n_gapo > 0;
    CHECK_FALSE(ctl_b);
    CHECK_FALSE(same_widths(ctl, stock));
}

TEST_CASE("aln_search: under BWA_MODE_KEEP_DIFF a hit within the search's own ceiling keeps stock's duplicate rule"
          * doctest::test_suite("unit/aln_search")) {
    // Two alignments that end at the same reference base are reported once when the earlier one is
    // within the search's own top-2 ceiling, as stock reports them, whatever their differences:
    // the caller's cap can keep both, and they would then count as two loci.
    // -n 3 -o 1, positive -e (-e 5), -M 3 -O 4 -E 1. TandemText with breaks at bases 5 and 15:
    // P: 5, one difference: the first hit, so the top-2 ceiling is 2 and the score cut 8.
    // A: 6, two differences; within the ceiling.
    // B: 7, one difference, fewer than A, at A's SA row.
    // Stock's search finds P and A and drops B as A's duplicate. So does a budget-keeping search:
    // its hits are stock's. (Its widths need not be: stock's A spends the last of the tightened
    // budget and ends on the exact-match tail, so it shadows, while here A has budget left and
    // ends on a match child, whose last_diff_pos is 0.)
    const TandemText f({5, 15});
    SearchIndex ix({{"k1", f.text}});
    ba::gap_opt_t opt = make_opt(3, 1);
    opt.s_mm = 3; opt.s_gapo = 4; opt.s_gape = 1; opt.seed_len = 1024;
    opt.mode &= ~BWA_MODE_GAPE; opt.max_gape = 5;
    const KeepDiffRun stock = run_job(ix.bwt, f.r, opt);
    REQUIRE(stock.aln.size() == 2);
    CHECK(hit_counts(stock.aln[0]) == std::make_tuple(0, 1, 1, 0, 2, 5)); // P
    check_planted(ix.bwt, stock.aln[0], f.p_start, 62);
    CHECK(hit_counts(stock.aln[1]) == std::make_tuple(2, 0, 0, 0, 0, 6)); // A
    check_planted(ix.bwt, stock.aln[1], f.t_start + 4, 60);
    opt.mode |= BWA_MODE_KEEP_DIFF;
    const KeepDiffRun keep = run_job(ix.bwt, f.r, opt);
    CAPTURE(keep.aln.size());
    REQUIRE(keep.aln.size() == 2);
    CHECK(same_aln(keep.aln[0], stock.aln[0]));
    CHECK(same_aln(keep.aln[1], stock.aln[1]));
}

TEST_CASE("aln_search: under BWA_MODE_KEEP_DIFF a past-ceiling hit still hides a gapped hit with more differences"
          * doctest::test_suite("unit/aln_search")) {
    // Count gap extensions as differences (GAPE), -n 4 -o 1, -M 3 -O 7 -E 1:
    // P: 7, one deleted base, one difference: the first hit, so the ceiling is 2 and score cut 10.
    // A: 9, three mismatches, past the ceiling.
    // B: 10, four deleted bases, four differences, at A's SA row; A must still suppress it.
    const TandemText f({5, 15, 25}, 1);
    SearchIndex ix({{"k1", f.text}});
    ba::gap_opt_t opt = make_opt(4, 1);
    opt.s_mm = 3; opt.s_gapo = 7; opt.s_gape = 1; opt.seed_len = 1024;
    opt.mode |= BWA_MODE_GAPE; opt.max_gape = 5;
    const KeepDiffRun stock = run_job(ix.bwt, f.r, opt);
    REQUIRE(stock.aln.size() == 1); // Both A and B are past stock's tightened difference budget.
    CHECK(hit_counts(stock.aln[0]) == std::make_tuple(0, 1, 0, 0, 1, 7));
    check_planted(ix.bwt, stock.aln[0], f.p_start, 61);
    opt.mode |= BWA_MODE_KEEP_DIFF;
    const KeepDiffRun keep = run_job(ix.bwt, f.r, opt);
    REQUIRE(keep.aln.size() >= 2);
    CHECK(same_aln(keep.aln[0], stock.aln[0]));
    CHECK(hit_counts(keep.aln[1]) == std::make_tuple(3, 0, 0, 0, 0, 9));
    check_planted(ix.bwt, keep.aln[1], f.t_start + 4, 60);
    for (const ba::bwt_aln1_t &x : keep.aln) {
        INFO("mm=" << x.n_mm << " gapo=" << x.n_gapo << " gape=" << x.n_gape
             << " del=" << x.n_del << " score=" << x.score);
        CHECK_FALSE((x.k == keep.aln[1].k && x.l == keep.aln[1].l && x.n_gapo > 0));
    }
    CHECK(keep.aln.size() == 2); // P, then A; B is a duplicate even though A is past the ceiling.
}
