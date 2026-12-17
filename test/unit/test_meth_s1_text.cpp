// test/unit/test_meth_s1_text.cpp
//
// The --meth seed text compare (FMI_search::set_meth_s1_text and the lockstep
// SMEM driver's MT instantiation, which reads the seed text through the
// original reference's pac). The seed index here is built the way
// `index --meth` builds it (meth_write_seed_fasta in src/bwtindex.cpp: the
// original contigs upper-cased, then per contig an "r" copy with every G as A
// and an "f" copy with every C as T), over an original reference with N runs
// inside a contig, at a contig's end and at the next contig's start, an IUPAC
// run and lowercase bases (so one seed run covers several original ones). Its
// pac holds its own random bases inside those runs, which the original pac
// does not share.
//
// The same converted reads, slices of the seed text on both strands (many
// running into an N run or across two contig copies) with substitutions, are
// seeded three ways at lockstep widths up to SMEM_LOCKSTEP_N_MAX, by the
// round-1 resume loop (getSMEMsAllPosOneThread, with the bwtSeed first-walk
// hint mem_collect_smem passes) and by round-2 calls (one walk from every
// third read position):
//   - with the seed index's pac loaded: the plain text compare, on the seed
//     text itself (the reference result, tags included);
//   - without it, with set_meth_s1_text: the --meth compare, with and without
//     the seed jump table (without it, as under BWA3_BWTSEED_JUMP=0, every
//     walk reaches the compare from a forward step, not from table steps);
//   - without it, compare off: every walk stepped.
// The --meth SMEMs must equal the stepped ones in (rid, m, n, k, s), and the
// plain compare's in (rid, m, n, k, s) and the SA tag (l < 0) too. The bwtSeed
// first-walk records must agree in (k, s, n, x) (l is stale after a text
// compare by design, FMI_search.h).
//
// A second case plants original/seed pairs whose ambiguous runs do not line
// up (a stale original rebuilt with N runs masked, and the reverse):
// set_meth_s1_text must refuse each, so seeding stays on the stepped walk. A
// pair with a contig that starts with a NUL byte lines up and is accepted. The
// parser of BWA3_METH_S1_TEXT is checked too.

#include "doctest/doctest.h"
#include "temp_index.h"
#include "../lockstep_parity_test_util.h"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "FMI_search.h"
#include "bntseq.h"
#include "lockstep_width.h"

namespace {

using bwa_tests::Contig;

std::vector<Contig> original_reference() {
    std::mt19937 rng(20261128u);
    std::string a = bwa_tests::random_acgt(rng, 3000), b = bwa_tests::random_acgt(rng, 2500),
                c = bwa_tests::random_acgt(rng, 1800);
    a.replace(1200, 40, std::string(40, 'N'));         // inside a contig
    a.replace(1300, 6, "nnNNnN");                      // one seed run, four original runs
    a.replace(2990, 10, std::string(10, 'N'));         // at a contig's end ...
    b.replace(0, 25, std::string(25, 'N'));            // ... and the next contig's start
    b.replace(900, 3, "RYK");                          // IUPAC codes (three one-base runs)
    for (size_t i = 1500; i < 1560; ++i) b[i] = (char)(b[i] - 'A' + 'a');   // lowercase
    c.replace(700, 1, "N");                            // a single N
    const std::string rep = a.substr(400, 300);        // a repeat: multi-hit seeds
    c.replace(1000, rep.size(), rep);
    return {{"chrA", a}, {"chrB", b}, {"chrC", c}};
}

// The seed contigs as `index --meth` writes them.
std::vector<Contig> seed_reference(const std::vector<Contig> &orig) {
    std::vector<Contig> out;
    for (const Contig &o : orig) {
        std::string up = o.seq;
        for (char &ch : up)
            if (ch >= 'a' && ch <= 'z') ch = (char)(ch - 'a' + 'A');
        std::string r = up, f = up;
        for (char &ch : r)
            if (ch == 'G') ch = 'A';
        for (char &ch : f)
            if (ch == 'C') ch = 'T';
        out.push_back({"r" + o.name, r});
        out.push_back({"f" + o.name, f});
    }
    return out;
}

bool is_acgt(char ch) { return ch == 'A' || ch == 'C' || ch == 'G' || ch == 'T'; }

// Converted reads: slices of the seed text (the copies concatenated, so a read
// can cross from one copy into the next), either strand, non-ACGT filled with
// random bases, 1% substitutions. Every other read starts within a read length
// of an ambiguous base.
std::vector<std::vector<uint8_t>> seed_reads(const std::vector<Contig> &seed, int n) {
    std::mt19937 rng(11u);
    std::string text;
    for (const Contig &c : seed) text += c.seq;
    std::vector<size_t> edges;
    for (size_t i = 0; i < text.size(); ++i)
        if (!is_acgt(text[i])) edges.push_back(i);
    std::vector<std::vector<uint8_t>> reads;
    for (int k = 0; k < n; ++k) {
        const size_t len = 60 + rng() % 91;
        size_t p;
        if (k % 2 == 0 && !edges.empty()) {
            const size_t e = edges[rng() % edges.size()];
            p = e > len ? e - rng() % len : 0;
        } else {
            p = rng() % (text.size() - len);
        }
        if (p + len > text.size()) p = text.size() - len;
        std::string s = text.substr(p, len);
        for (char &ch : s)
            if (!is_acgt(ch)) ch = "ACGT"[rng() & 3];
        if (rng() & 1) s = bwa_tests::revcomp(s);
        for (char &ch : s)
            if (rng() % 100 == 0) ch = "ACGT"[rng() & 3];
        reads.push_back(bwa_tests::nt4(s));
    }
    return reads;
}

struct Batch {
    std::vector<std::vector<char>> codes;
    std::vector<bseq1_t> seqs;
    std::vector<uint8_t> enc;
    std::vector<int32_t> cum;
    int32_t max_len = 0;

    explicit Batch(const std::vector<std::vector<uint8_t>> &reads) {
        codes.resize(reads.size());
        seqs.resize(reads.size());
        for (size_t i = 0; i < reads.size(); ++i) {
            codes[i].assign(reads[i].begin(), reads[i].end());
            codes[i].push_back(0);
            std::memset(&seqs[i], 0, sizeof(bseq1_t));
            seqs[i].l_seq = (int)reads[i].size();
            seqs[i].seq = codes[i].data();
            cum.push_back((int32_t)enc.size());
            enc.insert(enc.end(), reads[i].begin(), reads[i].end());
            if ((int32_t)reads[i].size() > max_len) max_len = (int32_t)reads[i].size();
        }
        enc.push_back(4);
    }
    int32_t size() const { return (int32_t)seqs.size(); }
};

struct WidthGuard {
    int32_t n = g_smem_lockstep_n;
    ~WidthGuard() { g_smem_lockstep_n = n; }
};

// Round-2 probes: one walk from every third position of every read.
struct Probes {
    std::vector<int32_t> qpos, min_intv, rid;
    explicit Probes(const Batch &b) {
        for (int32_t r = 0; r < b.size(); ++r)
            for (int32_t x = 0; x < b.seqs[(size_t)r].l_seq; x += 3) {
                qpos.push_back(x);
                min_intv.push_back(1);
                rid.push_back(r);
            }
    }
};

// One seeding of the batch: round-1 SMEMs and first-walk records, round-2 SMEMs.
struct Seeds {
    std::vector<SMEM> r1, r2;
    std::vector<BsdFirstWalk> rec;
};

// The drivers write into `scratch`, sized once to the bound the callers use
// (positions x max read length) and left uninitialised: only what a call
// writes is touched, and each result is copied out at its exact size.
struct Seeder {
    Batch &b;
    Probes p;
    std::unique_ptr<SMEM[]> scratch;
    size_t cap;
    explicit Seeder(Batch &batch)
        : b(batch), p(batch),
          cap(std::max(p.qpos.size(), (size_t)batch.size()) * (size_t)batch.max_len + 1) {
        scratch.reset(new SMEM[cap]);
    }
    Seeds run(FMI_search *fmi) {
        Seeds out;
        const int32_t nr = b.size();
        std::vector<int32_t> min_intv((size_t)nr, 1), rid((size_t)nr);
        for (int32_t i = 0; i < nr; ++i) rid[(size_t)i] = i;
        out.rec.assign((size_t)nr, BsdFirstWalk{});
        BsdFirstWalkHint hint;   // as mem_collect_smem passes it (-y 20, -k 19)
        hint.rec = out.rec.data();
        hint.max_intv = 20;
        hint.min_len = 20;
        int64_t n = 0;
        fmi->getSMEMsAllPosOneThread(b.enc.data(), min_intv.data(), rid.data(), nr, nr, b.seqs.data(),
                                     b.cum.data(), b.max_len, 19, scratch.get(), &n, &hint);
        REQUIRE(n <= (int64_t)cap);
        out.r1.assign(scratch.get(), scratch.get() + n);
        const int32_t np = (int32_t)p.qpos.size();
        std::vector<int32_t> qpos = p.qpos;   // the driver writes positions back
        n = 0;
        fmi->getSMEMsOnePosOneThread_lockstep(b.enc.data(), qpos.data(), p.min_intv.data(), p.rid.data(), np, np,
                                              b.seqs.data(), b.cum.data(), b.max_len, 1, scratch.get(), &n);
        REQUIRE(n <= (int64_t)cap);
        out.r2.assign(scratch.get(), scratch.get() + n);
        return out;
    }
};

// "" when a and b agree in (rid, m, n, k, s) and, with info, in the SA tag too;
// else the first difference.
std::string first_diff(const std::vector<SMEM> &a, const std::vector<SMEM> &b, bool info) {
    if (a.size() != b.size()) return "count " + std::to_string(a.size()) + " vs " + std::to_string(b.size());
    for (size_t i = 0; i < a.size(); ++i) {
        const SMEM &x = a[i], &y = b[i];
        if (x.k_rid != y.k_rid || x.m != y.m || x.n != y.n || x.s != y.s || (info && smem_sa_tag(x) != smem_sa_tag(y)))
            return "SMEM " + std::to_string(i) + ": rid " + std::to_string(smem_rid(&x)) + "/" +
                   std::to_string(smem_rid(&y)) + " m " + std::to_string(x.m) + "/" + std::to_string(y.m) + " n " +
                   std::to_string(x.n) + "/" + std::to_string(y.n) + " k " + std::to_string(smem_k(&x)) + "/" +
                   std::to_string(smem_k(&y)) + " s " + std::to_string(x.s) + "/" + std::to_string(y.s) + " tag " +
                   std::to_string(smem_sa_tag(x)) + "/" + std::to_string(smem_sa_tag(y));
    }
    return "";
}

std::string first_rec_diff(const std::vector<BsdFirstWalk> &a, const std::vector<BsdFirstWalk> &b) {
    if (a.size() != b.size()) return "count";
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i].x != b[i].x || (a[i].x >= 0 && (a[i].k != b[i].k || a[i].s != b[i].s || a[i].n != b[i].n)))
            return "record " + std::to_string(i) + ": x " + std::to_string(a[i].x) + "/" + std::to_string(b[i].x) +
                   " n " + std::to_string(a[i].n) + "/" + std::to_string(b[i].n) + " k " + std::to_string(a[i].k) +
                   "/" + std::to_string(b[i].k) + " s " + std::to_string(a[i].s) + "/" + std::to_string(b[i].s);
    return "";
}

std::string seeds_diff(const Seeds &a, const Seeds &b, bool info) {
    std::string d = first_diff(a.r1, b.r1, info);
    if (d.empty()) d = first_diff(a.r2, b.r2, info);
    if (d.empty()) d = first_rec_diff(a.rec, b.rec);
    return d;
}

size_t n_tagged(const Seeds &v) {
    size_t n = 0;
    for (const SMEM &s : v.r1) n += s.l < 0;
    for (const SMEM &s : v.r2) n += s.l < 0;
    return n;
}

size_t n_recorded(const Seeds &v) {
    size_t n = 0;
    for (const BsdFirstWalk &r : v.rec) n += r.x >= 0;
    return n;
}

// The seed index loaded as --meth loads it: no pac, the test's checkpoint layout.
std::unique_ptr<FMI_search> load_meth(const bwa_tests::TempIndex &six, bool jump) {
    std::unique_ptr<FMI_search> f(new FMI_search(six.prefix().c_str()));
    f->set_compact_occ(FMI_search::compact_occ_env());   // the compact-layout test legs
    f->load_index(/*load_pac=*/false, /*n_threads=*/1, /*build_seed_jump=*/jump);
    return f;
}

}  // namespace

TEST_CASE("set_meth_s1_text: --meth SMEMs equal the stepped walk's and the seed pac compare's, tags included"
          * doctest::test_suite("unit/mem_seed")) {
    const std::vector<Contig> orig = original_reference();
    const std::vector<Contig> seed = seed_reference(orig);
    // No jump tables but the --meth load's (small: the default depth is capped by these references' size).
    bwa_tests::TempIndex oix(orig, 3, false);
    bwa_tests::TempIndex six(seed, 3, false);   // loaded with its pac: the plain text compare
    REQUIRE(six.bns()->n_holes > 0);
    REQUIRE(oix.bns()->n_holes > six.bns()->n_holes / 2);   // "nnNNnN": more original runs than seed runs
    REQUIRE(six.fmi()->s1_text_available());

    std::unique_ptr<FMI_search> meth[2] = {load_meth(six, true), load_meth(six, false)};
    REQUIRE(meth[0]->compact_occ() == six.fmi()->compact_occ());
    REQUIRE_FALSE(meth[1]->seed_jump_built());   // meth[0] has one unless BWA3_BWTSEED_JUMP=0
    REQUIRE_FALSE(meth[0]->s1_text_available());

    // Refused: an index whose own pac is loaded.
    const char *why = nullptr;
    CHECK_FALSE(six.fmi()->set_meth_s1_text(oix.bns(), oix.pac(), &why));
    REQUIRE(why != nullptr);
    CHECK(std::string(why).find("own pac") != std::string::npos);

    Batch b(seed_reads(seed, 100));
    Seeder sd(b);
    WidthGuard guard;
    const int32_t ws[] = {1, 3, 16, 33, 64};   // up to the runtime ceiling, past the compile-time default
    int32_t n_widths = 0;
    size_t tagged = 0, recorded = 0;
    for (const int32_t w : ws) {
        if (w > SMEM_LOCKSTEP_N_MAX) continue;
        ++n_widths;
        CAPTURE(w);
        g_smem_lockstep_n = w;
        const Seeds plain = sd.run(six.fmi());
        for (int j = 0; j < 2; ++j) {
            CAPTURE(j);   // 0: with the seed jump table, 1: without (BWA3_BWTSEED_JUMP=0)
            FMI_search *m = meth[j].get();
            REQUIRE_FALSE(m->s1_text_available());
            const Seeds stepped = sd.run(m);
            CHECK(n_tagged(stepped) == 0);
            REQUIRE(m->set_meth_s1_text(oix.bns(), oix.pac(), &why));
            CHECK(why == nullptr);
            REQUIRE(m->s1_text_available());
            const Seeds mt = sd.run(m);
            CHECK(seeds_diff(mt, stepped, false) == "");
            CHECK(seeds_diff(mt, plain, true) == "");
            tagged += n_tagged(mt);
            recorded += n_recorded(mt);
            // Turned off again (a refused call clears the table).
            CHECK_FALSE(m->set_meth_s1_text(nullptr, nullptr, &why));
        }
    }
    if (SMEM_LOCKSTEP_N_MAX >= 64) CHECK(n_widths == 5);   // a build with a lower ceiling runs fewer
    // The --meth compare ran (it tags the unique matches it resolves), and the
    // first-walk hint recorded walks.
    CHECK(tagged > 0);
    CHECK(recorded > 0);
}

TEST_CASE("set_meth_s1_text: refuses an original whose ambiguous runs differ from the seed index's"
          * doctest::test_suite("unit/mem_seed")) {
    const std::vector<Contig> orig = original_reference();
    std::vector<Contig> masked = orig;   // the same names and lengths, N runs moved
    masked[0].seq.replace(2000, 60, std::string(60, 'N'));
    masked[2].seq.replace(300, 60, std::string(60, 'N'));
    bwa_tests::TempIndex oix(orig, 3, false), mix(masked, 3, false);
    bwa_tests::TempIndex six(seed_reference(orig), 3, false), smx(seed_reference(masked), 3, false);

    struct Pair { const char *what; const bwa_tests::TempIndex *seed, *orig; };
    const Pair pairs[] = {{"stale original with masked runs", &six, &mix},
                          {"original without the seed's runs", &smx, &oix}};
    for (const Pair &pr : pairs) {
        const std::string what = pr.what;
        CAPTURE(what);
        std::unique_ptr<FMI_search> m = load_meth(*pr.seed, false);
        const char *why = nullptr;
        CHECK_FALSE(m->set_meth_s1_text(pr.orig->bns(), pr.orig->pac(), &why));
        CHECK(std::string(why != nullptr ? why : "").find("ambiguous runs differ") != std::string::npos);
        CHECK_FALSE(m->s1_text_available());
    }
    // The matching pairs are accepted.
    std::unique_ptr<FMI_search> m = load_meth(smx, false);
    CHECK(m->set_meth_s1_text(mix.bns(), mix.pac()));

    // A contig starting with a NUL byte. bwa's .amb records no run there and
    // lengthens the last earlier run instead (in the original, a run of chrA;
    // in the seed, a run of the copy before), so a pair built from one FASTA
    // differed and was refused. The NUL is a run of its own, so it is accepted.
    std::vector<Contig> nul = orig;
    nul[0].seq.replace(2990, 10, std::string(10, 'A'));   // chrA no longer ends in a run ...
    nul[1].seq.replace(0, 25, std::string(25, 'A'));
    nul[1].seq[0] = '\0';                                 // ... so the run before the NUL is far from it
    bwa_tests::TempIndex nix(nul, 3, false), snx(seed_reference(nul), 3, false);
    std::unique_ptr<FMI_search> mn = load_meth(snx, false);
    const bntseq_t *nb = nix.bns();
    int at_start = 0;   // holes of one base at chrB's first position
    for (int32_t i = 0; i < nb->n_holes; ++i)
        at_start += nb->ambs[i].offset == nb->anns[1].offset && nb->ambs[i].len == 1;
    CHECK(at_start == 1);
    const char *why = nullptr;
    CHECK(mn->set_meth_s1_text(nix.bns(), nix.pac(), &why));
    CHECK(std::string(why != nullptr ? why : "") == "");
}

TEST_CASE("bwa3_meth_s1_text_parse_env: unset and empty keep the default, 0/1 pin, anything else is reported"
          * doctest::test_suite("unit/mem_seed")) {
    CHECK(bwa3_meth_s1_text_parse_env(nullptr) == -1);
    CHECK(bwa3_meth_s1_text_parse_env("") == -1);
    CHECK(bwa3_meth_s1_text_parse_env("0") == 0);
    CHECK(bwa3_meth_s1_text_parse_env("1") == 1);
    CHECK(bwa3_meth_s1_text_parse_env("yes") == -2);
    CHECK(bwa3_meth_s1_text_parse_env("01") == -2);
    CHECK(bwa3_meth_s1_text_parse_env(" 1") == -2);
}
