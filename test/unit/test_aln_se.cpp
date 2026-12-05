// Unit tests for the single-end half of `bwa-mem3 aln` (src/aln/bwase.cpp, aln_out.cpp,
// aln_main.cpp). Byte-for-byte agreement with stock bwa aln + samse is
// test/regression/aln_parity.sh; these cases pin the header layout and the once-per-run
// drand48 seeding on the shared synthetic reference (the BAM sink is test_aln_se_bam.cpp).

#include "doctest/doctest.h"

#include "aln_test_gz.h"
#include "aln_test_ref.h"
#include "run_in_child.h"
#include "../../src/FMI_search.h"
#include "../../src/aln/aln_main.h"
#include "../../src/aln/aln_meth_search.h"
#include "../../src/aln/bwase.h"
#include "../../src/aln/bwaseqio.h"
#include "../../src/bwa.h"
#include "../../src/read_index_ele.h"

#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cctype>
#include <fstream>
#include <functional>
#include <memory>
#include <sstream>
#include <string>
#include <vector>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

namespace {

namespace ba = bwa_aln;

struct SeIndex {
    bwa_tests::TempDir tmp_dir{"aln_se_unit"}; // removed only by the process that made it
    std::string dir = tmp_dir.path(), prefix;
    std::unique_ptr<FMI_search> fmi;
    ba::bwt_t *bwt = nullptr;

    SeIndex()
    {
        prefix = dir + "/" + dir.substr(dir.rfind('/') + 1) + ".fa";
        REQUIRE(aln_test::write_test_fasta(prefix));
        REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
        fmi.reset(new FMI_search(prefix.c_str()));
        fmi->load_index(true, 1, /*build_seed_jump=*/false);  // as main_aln loads it
        bwt = ba::bwt_from_fmi(fmi.get());
        tmp_dir.remove(); // loaded: the cases need only the in-memory index
    }
    ~SeIndex()
    {
        ba::bwt_destroy(bwt);
        fmi.reset();
    }
    const bntseq_t *bns() const { return fmi->idx->bns; }
};

SeIndex &index_fixture()
{
    static SeIndex idx;
    return idx;
}

std::string header(const char *hdr_line, const char *pg_line)
{
    kstring_t ks = {0, 0, 0};
    ba::aln_print_sam_hdr(&ks, index_fixture().bns(), hdr_line, pg_line);
    std::string s(ks.s ? ks.s : "", ks.l);
    free(ks.s);
    return s;
}

std::vector<std::string> lines(const std::string &s)
{
    std::vector<std::string> v;
    std::istringstream in(s);
    for (std::string l; std::getline(in, l);) v.push_back(l);
    return v;
}

std::string write_fastq(const std::string &dir, const std::string &name, const std::vector<std::string> &reads)
{
    std::string path = dir + "/" + name;
    FILE *fp = fopen(path.c_str(), "w");
    REQUIRE(fp != nullptr);
    bool ok = true;
    for (size_t i = 0; i < reads.size(); ++i)
        ok = ok && fprintf(fp, "@r%zu\n%s\n+\n%s\n", i, reads[i].c_str(), std::string(reads[i].size(), 'I').c_str()) >= 0;
    REQUIRE((fclose(fp) == 0 && ok));
    return path;
}

// Runs the SE pipeline over `fq` and returns the SAM text it wrote; *err (if given) gets what it
// printed on stderr, captured in out_path + ".err".
std::string run_se(int batch_size, const std::string &fq, const std::string &out_path, int share_dup_search = 1,
                   std::string *err = nullptr)
{
    SeIndex &ix = index_fixture();
    ba::aln_opt_t o;
    ba::aln_opt_init(&o);
    o.batch_size = batch_size;
    o.share_dup_search = share_dup_search;
    o.gap.max_diff = 2;
    o.gap.fnr = -1.0;
    ba::aln_out_t *out = ba::aln_out_open(out_path.c_str(), 0, 0, "");
    REQUIRE(out != nullptr);
    int saved = -1;
    FILE *ef = nullptr;
    if (err) {
        fflush(stderr);
        saved = dup(fileno(stderr));
        ef = fopen((out_path + ".err").c_str(), "w");
        REQUIRE(saved >= 0);
        REQUIRE(ef != nullptr);
        REQUIRE(dup2(fileno(ef), fileno(stderr)) >= 0);
    }
    const int ret = ba::aln_run_se(&o, ix.bwt, ix.bns(), ix.fmi->idx->pac, fq.c_str(), out);
    if (err) {
        fflush(stderr);
        REQUIRE(dup2(saved, fileno(stderr)) >= 0);
        close(saved);
        fclose(ef);
        std::ifstream e(out_path + ".err");
        std::stringstream es;
        es << e.rdbuf();
        *err = es.str();
    }
    REQUIRE(ret == 0);
    REQUIRE(ba::aln_out_close(out) == 0);
    std::ifstream in(out_path);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

} // namespace

TEST_CASE("aln_se: header is @HD, @SQ lines, then RG, then PG"
          * doctest::test_suite("unit/aln_se")) {
    std::vector<std::string> l = lines(header("@RG\tID:x\tSM:y", "@PG\tID:bwa-mem3\n"));
    REQUIRE(l.size() == 6);
    CHECK(l[0] == "@HD\tVN:1.5\tSO:unsorted\tGO:query");
    CHECK(l[1] == "@SQ\tSN:c1\tLN:600");
    CHECK(l[2] == "@SQ\tSN:c2\tLN:550");
    CHECK(l[3] == "@SQ\tSN:c3\tLN:128");
    CHECK(l[4] == "@RG\tID:x\tSM:y");
    CHECK(l[5] == "@PG\tID:bwa-mem3");
    // no -r and a @PG line without its newline
    l = lines(header(nullptr, "@PG\tID:p"));
    REQUIRE(l.size() == 5);
    CHECK(l[4] == "@PG\tID:p");
}

TEST_CASE("aln_se: an @HD in the -r text replaces the default and is the first line"
          * doctest::test_suite("unit/aln_se")) {
    // The SAM spec requires @HD first. Stock bwa 0.7.19 writes a user @HD after @SQ; this is
    // the one header divergence from it, and it applies only when -r carries an @HD.
    struct Case { const char *desc; const char *hdr_line; };
    const Case cases[] = {
        { "leading @HD",     "@HD\tVN:1.6\tSO:coordinate\n@RG\tID:x" },
        { "non-leading @HD", "@RG\tID:x\n@HD\tVN:1.6\tSO:coordinate" },
    };
    for (const Case &c : cases) {
        CAPTURE(c.desc);
        CHECK(header(c.hdr_line, "@PG\tID:p\n") ==
              "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:600\n@SQ\tSN:c2\tLN:550\n"
              "@SQ\tSN:c3\tLN:128\n@RG\tID:x\n@PG\tID:p\n");
    }
}

TEST_CASE("aln_se: of several @HD lines in the -r text the first wins, the rest are dropped"
          * doctest::test_suite("unit/aln_se")) {
    CHECK(header("@RG\tID:x\n@HD\tVN:1.6\tSO:coordinate\n@CO\tc\n@HD\tVN:1.5", "@PG\tID:p\n") ==
          "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:600\n@SQ\tSN:c2\tLN:550\n"
          "@SQ\tSN:c3\tLN:128\n@RG\tID:x\n@CO\tc\n@PG\tID:p\n");
}

TEST_CASE("aln_se: -r text without @HD is written verbatim after @SQ, as stock does"
          * doctest::test_suite("unit/aln_se")) {
    // Byte parity with stock for every -r without @HD, including a mid-line "@HD<tab>".
    const std::string h = header("@RG\tID:x\tDS:@HD\tz\n@CO\tc", nullptr);
    CHECK(h == "@HD\tVN:1.5\tSO:unsorted\tGO:query\n@SQ\tSN:c1\tLN:600\n@SQ\tSN:c2\tLN:550\n"
               "@SQ\tSN:c3\tLN:128\n@RG\tID:x\tDS:@HD\tz\n@CO\tc\n");
}

// What aln_warn_user_hd writes to a stream, at verbosity `verbose`.
static std::string user_hd_warning(const char *hdr_line, int verbose)
{
    char *buf = NULL; size_t len = 0;
    FILE *fp = open_memstream(&buf, &len);
    REQUIRE(fp != NULL);
    const int saved = bwa_verbose;
    bwa_verbose = verbose;
    ba::aln_warn_user_hd(fp, hdr_line);
    bwa_verbose = saved;
    fclose(fp);
    std::string s(buf ? buf : "", len);
    free(buf);
    return s;
}

TEST_CASE("aln_se: an @HD line in the -r text is warned about, as stock does"
          * doctest::test_suite("unit/aln_se")) {
    const std::string warning = "[W::aln] please don't include @HD with option -r. Continue anyway.\n";
    // Warned once, wherever the @HD sits and however many there are.
    CHECK(user_hd_warning("@HD\tVN:1.6", 3) == warning);
    CHECK(user_hd_warning("@RG\tID:x\n@HD\tVN:1.6\n@HD\tVN:1.5", 3) == warning);
    CHECK(user_hd_warning("@RG\tID:x\n@HD\tVN:1.6", 2) == warning);
    // Not without an @HD line: none, a read group only, or "@HD<tab>" in mid-line.
    CHECK(user_hd_warning(nullptr, 3).empty());
    CHECK(user_hd_warning("@RG\tID:x\tSM:y", 3).empty());
    CHECK(user_hd_warning("@RG\tID:x\tDS:@HD\tz", 3).empty());
    // Stock's gate: silent below verbosity 2.
    CHECK(user_hd_warning("@HD\tVN:1.6", 1).empty());
}

TEST_CASE("aln_se: drand48 is seeded once per run, not per batch"
          * doctest::test_suite("unit/aln_se")) {
    SeIndex &ix = index_fixture();
    bwa_tests::TempDir scratch{"aln_se_case"}; // this case's files, removed when it ends
    // c1[150:186] lies in the c1/c2 reverse-complement copy: two equally good hits, so every
    // read draws from drand48. Four copies of it, as one batch of 4 and as two batches of 2.
    std::string rep = aln_test::test_contigs()[0].second.substr(150, 36);
    std::string fq = write_fastq(scratch.path(), "rep.fq", {rep, rep, rep, rep});
    std::string one = run_se(4, fq, scratch.path() + "/one.sam");
    std::string two = run_se(2, fq, scratch.path() + "/two.sam");
    CHECK(one == two);
    CHECK(one.find("X0:i:2") != std::string::npos);
    // A re-run in the same process reseeds, so it reproduces the first run.
    CHECK(run_se(4, fq, scratch.path() + "/again.sam") == one);
}

TEST_CASE("aln_se: duplicated reads give the same records whether or not they share a search"
          * doctest::test_suite("unit/aln_se")) {
    // Copies of reads with one hit, with two equally good hits (c1[150:186] lies in the c1/c2
    // reverse-complement copy, so its copies draw from drand48), with mismatches, and without
    // hits, shuffled, in one batch and in batches of 7.
    SeIndex &ix = index_fixture();
    const std::string c1 = aln_test::test_contigs()[0].second;
    std::vector<std::string> distinct = {c1.substr(150, 36), c1.substr(40, 36), c1.substr(300, 30),
                                         std::string(30, 'N'), "ACGTTGCAACGTTGCAACGTTGCAACGTTG"};
    { std::string r = c1.substr(77, 40); r[20] = r[20] == 'A' ? 'C' : 'A'; distinct.push_back(r); }
    std::vector<std::string> reads;
    uint32_t x = 1;
    for (int i = 0; i < 200; ++i) {
        x = x * 1103515245u + 12345u;
        reads.push_back(distinct[(x >> 16) % distinct.size()]);
    }
    bwa_tests::TempDir tmp{"aln_se_dups"}; // this case's scratch files, removed when it ends
    const std::string fq = write_fastq(tmp.path(), "dups.fq", reads);
    // the driver reports, per batch, how many reads shared an identical read's search
    auto n_shared = [](const std::string &err) {
        long n = 0;
        std::istringstream in(err);
        for (std::string l; std::getline(in, l);) {
            long k = 0;
            if (l.find("shared an identical read's search") != std::string::npos
                && std::sscanf(l.c_str(), "[M::aln] %ld of", &k) == 1)
                n += k;
        }
        return n;
    };
    struct RestoreVerbose { int v = bwa_verbose; ~RestoreVerbose() { bwa_verbose = v; } } restore;
    bwa_verbose = 4;
    for (int bs : {0x40000, 7}) {
        INFO("batch size " << bs);
        std::string err_on, err_off;
        const std::string shared = run_se(bs, fq, tmp.file("dups_on.sam"), 1, &err_on);
        CHECK(run_se(bs, fq, tmp.file("dups_off.sam"), 0, &err_off) == shared);
        CHECK(shared.find("X0:i:2") != std::string::npos);
        // not vacuous: copies shared a search with the switch on (any 7 of six distinct reads hold
        // a copy), and nothing did with it off
        CHECK(n_shared(err_on) >= (bs == 7 ? 28 : 150));
        CHECK(n_shared(err_off) == 0);
        CHECK(err_off.find("shared an identical read's search") != std::string::npos);
    }
}

TEST_CASE("aln_se: a huge -l allocates no seed widths for shorter reads and matches -l 1024"
          * doctest::test_suite("unit/aln_se")) {
    // The seed-width buffer is sized only for a read longer than -l. Sized per search slot up
    // front, -l 2^28 would zero-fill 8 x 4 GiB per thread here; with INT_MAX, -l + 1 overflowed.
    SeIndex &ix = index_fixture();
    bwa_tests::TempDir scratch{"aln_se_case"}; // this case's files, removed when it ends
    const std::string c1 = aln_test::test_contigs()[0].second;
    std::string fq = write_fastq(scratch.path(), "seedw.fq", {c1.substr(40, 36), c1.substr(300, 36), c1.substr(77, 30)});
    auto run = [&](int seed_len, const std::string &out_path) {
        ba::aln_opt_t o;
        ba::aln_opt_init(&o);
        o.gap.seed_len = seed_len;
        ba::aln_out_t *out = ba::aln_out_open(out_path.c_str(), 0, 0, "");
        REQUIRE(out != nullptr);
        REQUIRE(ba::aln_run_se(&o, ix.bwt, ix.bns(), ix.fmi->idx->pac, fq.c_str(), out) == 0);
        REQUIRE(ba::aln_out_close(out) == 0);
        std::ifstream in(out_path);
        std::stringstream ss;
        ss << in.rdbuf();
        return ss.str();
    };
    const std::string base = run(1024, scratch.path() + "/seedw_1024.sam");
    CHECK(base.find("\tXT:A:U") != std::string::npos);
    CHECK(run(1 << 28, scratch.path() + "/seedw_big.sam") == base);
    CHECK(run(INT_MAX, scratch.path() + "/seedw_max.sam") == base);
    // and a read longer than -l still gets its seed widths
    CHECK(run(20, scratch.path() + "/seedw_20.sam").find("\tXT:A:U") != std::string::npos);
}

TEST_CASE("aln_pe: drand48 is seeded once per run, not per batch, in aln_run_pe too"
          * doctest::test_suite("unit/aln_se")) {
    // Both ends of each pair lie in c1[100:400], which c2 holds reverse-complemented, so each
    // end has two equally good hits and draws from drand48. Eight copies of the pair, in batches
    // of 4 and of 2: the draws stay in one serial pass seeded once per run, so the records match.
    SeIndex &ix = index_fixture();
    bwa_tests::TempDir scratch{"aln_se_case"}; // this case's files, removed when it ends
    const std::string c1 = aln_test::test_contigs()[0].second;
    const std::string m1 = c1.substr(150, 36), m2 = aln_test::revcomp(c1.substr(150 + 200 - 36, 36));
    std::vector<std::string> v1(8, m1), v2(8, m2);
    const std::string f1 = write_fastq(scratch.path(), "rep_pe1.fq", v1), f2 = write_fastq(scratch.path(), "rep_pe2.fq", v2);
    auto run = [&](int bs, const std::string &path) {
        ba::aln_opt_t o;
        ba::aln_opt_init(&o);
        o.batch_size = bs;
        ba::aln_out_t *out = ba::aln_out_open(path.c_str(), 0, 0, "");
        REQUIRE(out != nullptr);
        REQUIRE(ba::aln_run_pe(&o, ix.bwt, ix.bns(), ix.fmi->idx->pac, f1.c_str(), f2.c_str(), out) == 0);
        REQUIRE(ba::aln_out_close(out) == 0);
        std::ifstream in(path);
        std::stringstream ss;
        ss << in.rdbuf();
        return ss.str();
    };
    const std::string four = run(4, scratch.path() + "/rep_pe_4.sam");
    CHECK(four.find("X0:i:2") != std::string::npos);
    CHECK(run(2, scratch.path() + "/rep_pe_2.sam") == four);
    CHECK(run(4, scratch.path() + "/rep_pe_again.sam") == four);
}

// --- SAM formatting without printf -------------------------------------------------------
// bwa_print_sam1 formats with kputs/kputc/kputl so the formatting threads do not contend on
// libc's locale lock. These cases hold that text equal to what ksprintf produced.

namespace {

// The integer helpers behind bwa_print_sam1 are kputl((long)v); check them against "%d" /
// "%lld" at the edges, so a change to either side shows up.
std::string via_kputl(long long v)
{
    kstring_t ks = {0, 0, 0};
    kputl((long)v, &ks);
    std::string s(ks.s, ks.l);
    free(ks.s);
    return s;
}

std::string via_ksprintf_ll(long long v)
{
    kstring_t ks = {0, 0, 0};
    ksprintf(&ks, "%lld", v);
    std::string s(ks.s, ks.l);
    free(ks.s);
    return s;
}

// The pre-change bwa_print_sam1, verbatim apart from the helpers it needs (ksprintf everywhere).
struct RefSam {
    static int64_t pos_5(const ba::bwa_seq_t *p)
    {
        if (p->type != BWA_TYPE_NO_MATCH) return p->strand ? ba::pos_end(p) : p->pos;
        return -1;
    }
    static int64_t pos_end_multi(const ba::bwt_multi1_t *p, int len)
    {
        if (p->cigar) {
            int64_t x = p->pos;
            for (int j = 0; j != (int)p->n_cigar; ++j) {
                int op = __cigar_op(p->cigar[j]);
                if (op == 0 || op == 2) x += __cigar_len(p->cigar[j]);
            }
            return x;
        }
        return p->pos + len;
    }
    static void print_seq(kstring_t *out, const ba::bwa_seq_t *seq)
    {
        if (seq->strand == 0) {
            for (int i = 0; i < (int)seq->full_len; ++i) kputc("ACGTN"[seq->seq[i]], out);
        } else {
            for (int i = (int)seq->full_len - 1; i >= 0; --i) kputc("TGCAN"[seq->seq[i]], out);
        }
    }
    static void print(kstring_t *out, const bntseq_t *bns, ba::bwa_seq_t *p, const ba::bwa_seq_t *mate, int mode,
                      int max_top2)
    {
        int j;
        if (p->type != BWA_TYPE_NO_MATCH || (mate && mate->type != BWA_TYPE_NO_MATCH)) {
            int seqid, nn, am = 0, flag = p->extra_flag;
            char XT;
            if (p->type == BWA_TYPE_NO_MATCH) {
                p->pos = mate->pos;
                p->strand = mate->strand;
                flag |= SAM_FSU;
                j = 1;
            } else j = ba::pos_end(p) - p->pos;
            nn = bns_cnt_ambi(bns, p->pos, j, &seqid);
            if (p->type != BWA_TYPE_NO_MATCH &&
                (uint64_t)p->pos + (uint64_t)j - (uint64_t)bns->anns[seqid].offset > (uint64_t)bns->anns[seqid].len)
                flag |= SAM_FSU;
            if (p->strand) flag |= SAM_FSR;
            if (mate) {
                if (mate->type != BWA_TYPE_NO_MATCH) {
                    if (mate->strand) flag |= SAM_FMR;
                } else flag |= SAM_FMU;
            }
            ksprintf(out, "%s\t%d\t%s\t", p->name, flag, bns->anns[seqid].name);
            ksprintf(out, "%d\t%d\t", (int)(p->pos - bns->anns[seqid].offset + 1), p->mapQ);
            if (p->cigar) {
                for (j = 0; j != p->n_cigar; ++j)
                    ksprintf(out, "%d%c", __cigar_len(p->cigar[j]), "MIDS"[__cigar_op(p->cigar[j])]);
            } else if (p->type == BWA_TYPE_NO_MATCH) ksprintf(out, "*");
            else ksprintf(out, "%dM", p->len);
            if (mate && mate->type != BWA_TYPE_NO_MATCH) {
                int m_seqid;
                long long isize;
                am = mate->seQ < p->seQ ? mate->seQ : p->seQ;
                bns_cnt_ambi(bns, mate->pos, mate->len, &m_seqid);
                ksprintf(out, "\t%s\t", (seqid == m_seqid) ? "=" : bns->anns[m_seqid].name);
                isize = (seqid == m_seqid) ? pos_5(mate) - pos_5(p) : 0;
                if (p->type == BWA_TYPE_NO_MATCH) isize = 0;
                ksprintf(out, "%d\t%lld\t", (int)(mate->pos - bns->anns[m_seqid].offset + 1), isize);
            } else if (mate) ksprintf(out, "\t=\t%d\t0\t", (int)(p->pos - bns->anns[seqid].offset + 1));
            else ksprintf(out, "\t*\t0\t0\t");
            print_seq(out, p);
            kputc('\t', out);
            if (p->qual) {
                if (p->strand) ba::seq_reverse(p->len, p->qual, 0);
                ksprintf(out, "%s", p->qual);
            } else ksprintf(out, "*");
            if (bwa_rg_id[0]) ksprintf(out, "\tRG:Z:%s", bwa_rg_id);
            if (p->bc[0]) ksprintf(out, "\tBC:Z:%s", p->bc);
            if (p->clip_len < (int)p->full_len) ksprintf(out, "\tXC:i:%d", p->clip_len);
            if (p->type != BWA_TYPE_NO_MATCH) {
                XT = "NURM"[p->type];
                if (nn > 10) XT = 'N';
                ksprintf(out, "\tXT:A:%c\t%s:i:%d", XT, (mode & BWA_MODE_COMPREAD) ? "NM" : "CM", p->nm);
                if (nn) ksprintf(out, "\tXN:i:%d", nn);
                if (mate) ksprintf(out, "\tSM:i:%d\tAM:i:%d", (int)p->seQ, am);
                if (p->type != BWA_TYPE_MATESW) {
                    ksprintf(out, "\tX0:i:%d", (int)p->c1);
                    if ((int)p->c1 <= max_top2) ksprintf(out, "\tX1:i:%d", (int)p->c2);
                }
                ksprintf(out, "\tXM:i:%d\tXO:i:%d\tXG:i:%d", p->n_mm, p->n_gapo, p->n_gapo + p->n_gape);
                if (p->md) ksprintf(out, "\tMD:Z:%s", p->md);
                if (p->n_multi) {
                    ksprintf(out, "\tXA:Z:");
                    for (int i = 0; i < p->n_multi; ++i) {
                        ba::bwt_multi1_t *q = p->multi + i;
                        j = pos_end_multi(q, p->len) - q->pos;
                        nn = bns_cnt_ambi(bns, q->pos, j, &seqid);
                        ksprintf(out, "%s,%c%d,", bns->anns[seqid].name, q->strand ? '-' : '+',
                                 (int)(q->pos - bns->anns[seqid].offset + 1));
                        if (q->cigar) {
                            for (int k = 0; k < (int)q->n_cigar; ++k)
                                ksprintf(out, "%d%c", __cigar_len(q->cigar[k]), "MIDS"[__cigar_op(q->cigar[k])]);
                        } else ksprintf(out, "%dM", p->len);
                        ksprintf(out, ",%d;", q->gap + q->mm);
                    }
                }
            }
            kputc('\n', out);
        } else {
            int flag = p->extra_flag | SAM_FSU;
            if (mate && mate->type == BWA_TYPE_NO_MATCH) flag |= SAM_FMU;
            ksprintf(out, "%s\t%d\t*\t0\t0\t*\t*\t0\t0\t", p->name, flag);
            print_seq(out, p);
            kputc('\t', out);
            if (p->qual) {
                if (p->strand) ba::seq_reverse(p->len, p->qual, 0);
                ksprintf(out, "%s", p->qual);
            } else ksprintf(out, "*");
            if (bwa_rg_id[0]) ksprintf(out, "\tRG:Z:%s", bwa_rg_id);
            if (p->bc[0]) ksprintf(out, "\tBC:Z:%s", p->bc);
            if (p->clip_len < (int)p->full_len) ksprintf(out, "\tXC:i:%d", p->clip_len);
            kputc('\n', out);
        }
    }
};

struct ReadBuf {
    std::vector<ubyte_t> seq, qual;
    std::string name;
    std::vector<ba::bwa_cigar_t> cigar, mcigar;
    std::vector<ba::bwt_multi1_t> multi;
    std::string md;
    ba::bwa_seq_t s;
    ReadBuf(int len, uint32_t type, bwtint_t pos, int strand)
    {
        std::memset(&s, 0, sizeof s);
        for (int i = 0; i < len; ++i) { seq.push_back((ubyte_t)(i % 5)); qual.push_back((ubyte_t)('!' + i % 40)); }
        qual.push_back(0);
        name = "read/1";
        s.name = &name[0];
        s.seq = seq.data();
        s.qual = qual.data();
        s.len = s.full_len = len;
        s.clip_len = len;
        s.type = type;
        s.pos = pos;
        s.strand = strand;
    }
    void finish() { s.cigar = cigar.empty() ? nullptr : cigar.data(); s.n_cigar = (int)cigar.size();
                    s.multi = multi.empty() ? nullptr : multi.data(); s.n_multi = (int)multi.size();
                    s.md = md.empty() ? nullptr : &md[0]; }
};

// Prints (p, mate) with the shipped printer and the ksprintf reference on separate copies
// (the printers reverse .qual in place on the reverse strand) and compares the text.
void check_same(ReadBuf &a, ReadBuf *mate, int mode, int max_top2)
{
    SeIndex &ix = index_fixture();
    a.finish();
    if (mate) mate->finish();
    ReadBuf b = a;            // vectors are copied; repoint the raw pointers into the copy
    b.s.name = &b.name[0]; b.s.seq = b.seq.data(); b.s.qual = b.qual.data();
    b.s.cigar = b.cigar.empty() ? nullptr : b.cigar.data();
    b.s.multi = b.multi.empty() ? nullptr : b.multi.data();
    for (size_t i = 0; i < b.multi.size(); ++i) b.multi[i].cigar = a.multi[i].cigar ? b.mcigar.data() : nullptr;
    b.s.md = b.md.empty() ? nullptr : &b.md[0];
    kstring_t k1 = {0, 0, 0}, k2 = {0, 0, 0};
    ba::bwa_print_sam1(&k1, ix.bns(), &a.s, mate ? &mate->s : nullptr, mode, max_top2);
    RefSam::print(&k2, ix.bns(), &b.s, mate ? &mate->s : nullptr, mode, max_top2);
    std::string s1(k1.s, k1.l), s2(k2.s, k2.l);
    free(k1.s); free(k2.s);
    CHECK(s1 == s2);
    CHECK(!s1.empty());
}

} // namespace

TEST_CASE("aln_se: kputl formats integers like ksprintf at the edges"
          * doctest::test_suite("unit/aln_se")) {
    static_assert(sizeof(long) == sizeof(long long), "kputl must hold 64 bits");
    const long long vals[] = {0, 1, -1, 9, 10, -10, 99, 100, 2147483647LL, -2147483647LL - 1, 2147483648LL,
                              4294967295LL, 4294967296LL, 123456789012345LL, -123456789012345LL,
                              9223372036854775807LL, -9223372036854775807LL};
    for (long long v : vals) CHECK(via_kputl(v) == via_ksprintf_ll(v));
    // The int paths print through (long)int: INT_MIN must not wrap (kputw's negation does).
    kstring_t ks = {0, 0, 0};
    ksprintf(&ks, "%d", INT_MIN);
    CHECK(via_kputl((long)INT_MIN) == std::string(ks.s, ks.l));
    free(ks.s);
}

TEST_CASE("aln_se: bwa_print_sam1 matches the ksprintf printer"
          * doctest::test_suite("unit/aln_se")) {
    const int mode = 0;
    std::strcpy(bwa_rg_id, "");
    {   // unique forward hit on c1, ungapped, with MD, a barcode and a clipped read
        ReadBuf r(36, BWA_TYPE_UNIQUE, 100, 0);
        r.s.mapQ = 37; r.s.seQ = 37; r.s.c1 = 1; r.s.c2 = 0; r.s.nm = 2; r.s.n_mm = 2;
        r.s.clip_len = 30; r.md = "10A5C19";
        std::strcpy(r.s.bc, "ACGTAC");
        check_same(r, nullptr, mode, 1);
    }
    {   // reverse hit on c2 (offset 600), gapped CIGAR, read group, repeat with XA hits
        std::strcpy(bwa_rg_id, "grp1");
        ReadBuf r(40, BWA_TYPE_REPEAT, 650, 1);
        r.cigar = {(ba::bwa_cigar_t)__cigar_create(0, 10), (ba::bwa_cigar_t)__cigar_create(1, 2),
                   (ba::bwa_cigar_t)__cigar_create(0, 20), (ba::bwa_cigar_t)__cigar_create(2, 3),
                   (ba::bwa_cigar_t)__cigar_create(3, 8)};
        r.s.mapQ = 0; r.s.seQ = 0; r.s.c1 = 5; r.s.c2 = 3; r.s.nm = 4095; r.s.n_mm = 255; r.s.n_gapo = 255;
        r.s.n_gape = 255; r.md = "10^AC20";
        r.mcigar = {(ba::bwa_cigar_t)__cigar_create(0, 40)};
        ba::bwt_multi1_t m0; std::memset(&m0, 0, sizeof m0);
        m0.pos = 20; m0.strand = 1; m0.gap = 1; m0.mm = 2; m0.n_cigar = 1;
        ba::bwt_multi1_t m1; std::memset(&m1, 0, sizeof m1);
        m1.pos = 610; m1.strand = 0; m1.gap = 0; m1.mm = 255;
        r.multi = {m0, m1};
        r.multi[0].cigar = r.mcigar.data();
        r.multi[1].cigar = nullptr;
        check_same(r, nullptr, mode | BWA_MODE_COMPREAD, 100);
        std::strcpy(bwa_rg_id, "");
    }
    {   // a pair on one contig (negative and positive insert size), and across contigs
        ReadBuf r1(30, BWA_TYPE_UNIQUE, 200, 0), r2(30, BWA_TYPE_UNIQUE, 150, 1);
        r1.s.mapQ = 60; r1.s.seQ = 40; r1.s.c1 = 1; r1.s.extra_flag = SAM_FPD | SAM_FR1;
        r2.s.mapQ = 55; r2.s.seQ = 30; r2.s.c1 = 1; r2.s.extra_flag = SAM_FPD | SAM_FR2;
        check_same(r1, &r2, mode, 1);
        check_same(r2, &r1, mode, 1);
        ReadBuf r3(30, BWA_TYPE_MATESW, 700, 0);
        r3.s.mapQ = 20; r3.s.seQ = 10; r3.s.extra_flag = SAM_FPD | SAM_FR2;
        check_same(r1, &r3, mode, 1);
        check_same(r3, &r1, mode, 1);
    }
    {   // unmapped, alone and next to a mapped mate and an unmapped mate
        ReadBuf u(25, BWA_TYPE_NO_MATCH, 0, 0), v(25, BWA_TYPE_NO_MATCH, 0, 1), m(25, BWA_TYPE_UNIQUE, 120, 1);
        m.s.mapQ = 25; m.s.seQ = 25; m.s.c1 = 1;
        u.s.clip_len = 20;
        check_same(u, nullptr, mode, 1);
        check_same(u, &v, mode, 1);
        check_same(u, &m, mode, 1);
        u.qual.clear(); u.s.qual = nullptr;
        check_same(u, nullptr, mode, 1);
    }
}

namespace {

// A one-contig index of `len` bases, for reads longer than the shared reference's contigs.
struct LongIndex {
    bwa_tests::TempDir tmp_dir{"aln_se_long"}; // removed only by the process that made it
    std::string dir = tmp_dir.path(), prefix, contig;
    std::unique_ptr<FMI_search> fmi;
    ba::bwt_t *bwt = nullptr;

    explicit LongIndex(int len)
    {
        prefix = dir + "/" + dir.substr(dir.rfind('/') + 1) + ".fa";
        uint32_t state = 97;
        contig = aln_test::lcg_dna(state, len);
        FILE *fp = fopen(prefix.c_str(), "w");
        REQUIRE(fp != nullptr);
        const bool ok = fprintf(fp, ">long\n%s\n", contig.c_str()) >= 0;
        REQUIRE((fclose(fp) == 0 && ok));
        REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
        fmi.reset(new FMI_search(prefix.c_str()));
        fmi->load_index(true, 1, /*build_seed_jump=*/false);  // as main_aln loads it
        bwt = ba::bwt_from_fmi(fmi.get());
    }
    ~LongIndex()
    {
        ba::bwt_destroy(bwt);
        fmi.reset();
    }
};

} // namespace

TEST_CASE("aln_se: a CIGAR operation of 16384 bases or more keeps its length"
          * doctest::test_suite("unit/aln_se")) {
    // stock's 16-bit bwa_cigar_t holds 14 bits of length: 17000M would wrap into another op
    LongIndex ix(21000);
    const std::string read = ix.contig.substr(500, 17000) + ix.contig.substr(17501, 3000); // 1-bp deletion
    const std::string fq = write_fastq(ix.dir, "long.fq", {read});
    ba::aln_opt_t o;
    ba::aln_opt_init(&o);
    o.gap.max_diff = 2;
    o.gap.fnr = -1.0;
    const std::string out_path = ix.dir + "/long.sam";
    ba::aln_out_t *out = ba::aln_out_open(out_path.c_str(), 0, 0, "");
    REQUIRE(out != nullptr);
    REQUIRE(ba::aln_run_se(&o, ix.bwt, ix.fmi->idx->bns, ix.fmi->idx->pac, fq.c_str(), out) == 0);
    REQUIRE(ba::aln_out_close(out) == 0);
    std::ifstream in(out_path);
    std::string rec;
    for (std::string l; std::getline(in, l);)
        if (!l.empty() && l[0] != '@') rec = l;
    std::istringstream f(rec);
    std::string name, flag, rname, pos, mapq, cigar;
    f >> name >> flag >> rname >> pos >> mapq >> cigar;
    CHECK(rname == "long");
    CHECK(pos == "501");
    // the deletion may be placed anywhere in a run of equal bases; the lengths must sum to the read
    int m = 0, d = 0, big = 0;
    for (size_t i = 0; i < cigar.size();) {
        size_t j = i;
        while (j < cigar.size() && isdigit((unsigned char)cigar[j])) ++j;
        REQUIRE(j < cigar.size());
        const int len = std::stoi(cigar.substr(i, j - i));
        if (cigar[j] == 'M') m += len;
        else if (cigar[j] == 'D') d += len;
        if (len >= 16384) ++big;
        i = j + 1;
    }
    CAPTURE(cigar);
    CHECK(m == 20000);
    CHECK(d == 1);
    CHECK(big == 1);
}

TEST_CASE("aln_se: a read of 65536 bases is refused at input and the run exits 1"
          * doctest::test_suite("unit/aln_se")) {
    LongIndex ix(70000);
    const std::string fq = write_fastq(ix.dir, "huge.fq", {ix.contig.substr(100, 65536)});
    const std::string err_path = ix.dir + "/huge.err";
    const int status = bwa_tests::run_in_child([&] {
        ba::aln_opt_t o;
        ba::aln_opt_init(&o);
        o.gap.max_diff = 2;
        o.gap.fnr = -1.0;
        ba::aln_out_t *out = ba::aln_out_open((ix.dir + "/huge.sam").c_str(), 0, 0, "");
        if (!out) _exit(3);
        int rc = ba::aln_run_se(&o, ix.bwt, ix.fmi->idx->bns, ix.fmi->idx->pac, fq.c_str(), out);
        if (ba::aln_out_close(out) != 0) rc = 4;
        _exit(rc);
    }, err_path.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 1);
    std::ifstream e(err_path);
    std::stringstream ss;
    ss << e.rdbuf();
    CHECK(ss.str().find("record 1 has 65536 bases; the maximum is 65535") != std::string::npos);
    std::ifstream sam(ix.dir + "/huge.sam");
    std::stringstream body;
    body << sam.rdbuf();
    for (const std::string &l : lines(body.str())) CHECK(l[0] == '@'); // the read is not stored, so not written
}

// Plain aln's no-hit proof ends a read with no exact occurrence before its search when the proof
// shows it has no hit within -n unit edits (aln_plain_prove_nohit). Its cost gate keeps some proven
// reads searching (its probes) and stops trying a read length whose reads mostly have a hit, so the
// hook forces it: every eligible read is tried and ended on a proof. Three kinds of reads from c1,
// with -n 6: 1 to 6 mismatches spread over the read (a hit; the proof must fail), 6 mismatches past
// the seed in two runs two bases apart (a hit at exactly -n, with a width bound below -n so the
// proof is tried: it must fail), and 7 to 9 in two such runs (no hit, tried: it must prove most of
// them). The records must equal a run that never tries the proof. Then the gate itself, on the
// reads with no hit alone: a run's first attempts are a trial, in which the proof runs for real, so
// an ordinary run this small ends reads on a proof too, with the same records.
TEST_CASE("aln_se: plain aln's no-hit proof leaves every record as the full search gives it"
          * doctest::test_suite("unit/aln_se")) {
    SeIndex &ix = index_fixture();
    bwa_tests::TempDir scratch{"aln_se_prove"};
    const std::string c1 = aln_test::test_contigs()[0].second;
    uint32_t st = 790;
    auto below = [&](uint32_t n) { st = st * 1664525u + 1013904223u; return (st >> 8) % n; };
    const std::string acgt = "ACGT";
    std::vector<std::string> reads;
    std::vector<int> kind;
    for (int i = 0; i < 180; ++i) {
        const int len = 60 + (int)below(21);
        std::string r = c1.substr(below((uint32_t)(c1.size() - len)), len);
        auto change = [&](int at) { r[at] = acgt[(acgt.find(r[at]) + 1 + below(3)) % 4]; };
        if (i % 3 == 0) { // 1 to 6 mismatches, one per slice of the read
            const int edits = 1 + (i / 3) % 6;
            for (int e = 0; e < edits; ++e) {
                const int a = e * len / edits;
                change(a + (int)below((uint32_t)((e + 1) * len / edits - a)));
            }
        } else if (i % 3 == 1) { // 6 at bases 34-38 and 50-54, after the 32-base seed
            for (int at : {34, 36, 38, 50, 52, 54}) change(at);
        } else { // 7 to 9 in two runs
            const int edits = 7 + (i / 3) % 3;
            for (int e = 0; e < edits; ++e) change((e % 2 ? len / 4 : 3 * len / 4) + 2 * (e / 2));
        }
        reads.push_back(r);
        kind.push_back(i % 3);
    }
    const std::string fq = write_fastq(scratch.path(), "prove.fq", reads);
    std::vector<std::string> nohit_reads;
    for (size_t i = 0; i < reads.size(); ++i)
        if (kind[i] == 2) nohit_reads.push_back(reads[i]);
    const std::string nohit_fq = write_fastq(scratch.path(), "nohit.fq", nohit_reads);
    auto run = [&](int force, const std::string &in, const char *tag) {
        struct restore_t { ~restore_t() { ba::aln_plain_prove_force = 0; } } restore;
        ba::aln_plain_prove_force = force;
        ba::aln_opt_t o;
        ba::aln_opt_init(&o);
        o.gap.max_diff = 6;
        o.gap.fnr = -1.0;
        o.gap.n_threads = 1;
        const std::string out_path = scratch.path() + "/prove" + tag + std::to_string(force + 1) + ".sam";
        ba::aln_out_t *out = ba::aln_out_open(out_path.c_str(), 0, 0, "");
        REQUIRE(out != nullptr);
        REQUIRE(ba::aln_run_se(&o, ix.bwt, ix.bns(), ix.fmi->idx->pac, in.c_str(), out) == 0);
        REQUIRE(ba::aln_out_close(out) == 0);
        std::ifstream sam(out_path);
        std::vector<std::string> recs;
        for (std::string l; std::getline(sam, l);)
            if (!l.empty() && l[0] != '@') recs.push_back(l);
        return recs;
    };
    const std::vector<std::string> never = run(-1, fq, "");
    ba::aln_plain_prove_ends = 0;
    const std::vector<std::string> forced = run(1, fq, "");
    const long ended = ba::aln_plain_prove_ends;
    REQUIRE(never.size() == reads.size());
    REQUIRE(forced.size() == never.size());
    int mapped_inexact = 0, unmapped = 0;
    for (size_t i = 0; i < never.size(); ++i) {
        CAPTURE(i);
        CHECK(forced[i] == never[i]);
        std::istringstream f(never[i]);
        std::string name;
        int flag = 0;
        f >> name >> flag;
        if (kind[i] == 1) CHECK((flag & 4) == 0); // its six mismatches are a hit within -n
        if (flag & 4) ++unmapped;
        else mapped_inexact += never[i].find("\tNM:i:0") == std::string::npos;
    }
    CAPTURE(ended);
    CAPTURE(mapped_inexact);
    CAPTURE(unmapped);
    CHECK(ended >= 30);          // the proof ended reads
    CHECK(ended <= unmapped);    // and only reads the full search leaves unmapped
    CHECK(mapped_inexact >= 90); // reads with a hit but no exact occurrence were kept

    // the gate, unforced
    const std::vector<std::string> nohit_never = run(-1, nohit_fq, "nohit");
    ba::aln_plain_prove_ends = 0;
    const std::vector<std::string> nohit_gated = run(0, nohit_fq, "nohit");
    const long gate_ended = ba::aln_plain_prove_ends;
    REQUIRE(nohit_never.size() == nohit_reads.size());
    CHECK(nohit_gated == nohit_never);
    CAPTURE(gate_ended);
    CHECK(gate_ended >= 10); // the trial ran the proof for real (the rest were its probes, or not proven)
    CHECK(gate_ended <= (long)nohit_reads.size());
}

// The plain proof gate's run-level state, driven through its test hooks (aln_meth_search.h): a
// fresh state for a running trial, with the windows given, and the state put back as a new run
// starts it when the case ends.
namespace {
ba::aln_plain_gate_t gate_state(int64_t att, int64_t sn, int64_t saved, int64_t proven, int64_t cost)
{
    ba::aln_plain_gate_t g{};
    g.att = att; g.tried = proven; g.proven = proven; g.cost = cost; g.sn = sn; g.saved = saved;
    g.gave_up = 0; g.wait = g.wait_len = 1 << 20;
    return g;
}
struct gate_restore_t {
    ~gate_restore_t() { const ba::aln_plain_gate_t g = gate_state(0, 0, 0, 0, 0); ba::aln_plain_gate_set(&g); }
};
} // namespace

// A trial is given up in its first half, from attempt 512 (PG_TRIAL / 8) and 64 samples (PG_LEARN
// / 4) on, once proven x saved per sample, times 4, is below the attempts' cost; never before 512
// or from the midpoint (2,048) on, where the windows restart. Each step is one attempt that adds
// nothing to the windows (not proven, 0 ns), so the estimate is the one given.
TEST_CASE("aln_se: plain proof gate gives a hopeless trial up only at its bounds"
          * doctest::test_suite("unit/aln_se")) {
    gate_restore_t restore;
    // 64 samples saving 1,000 ns each, 100 proven: the proof would pay at up to 100,000 ns of
    // attempts, and is hopeless from 4 x 100,000 + 1 on
    const int64_t hopeless = 400001, edge = 400000;
    auto step = [](const ba::aln_plain_gate_t &before) {
        ba::aln_plain_gate_set(&before);
        ba::aln_plain_gate_attempt(0, 0);
        return ba::aln_plain_gate_get();
    };
    SUBCASE("before attempt 512 the trial runs on") {
        const ba::aln_plain_gate_t g = step(gate_state(510, 64, 64000, 100, hopeless));
        CHECK(g.att == 511);
        CHECK(g.gave_up == 0);
        CHECK(g.trial);
        CHECK(g.pays);
    }
    SUBCASE("at attempt 512 it is given up, and the run is off") {
        const ba::aln_plain_gate_t g = step(gate_state(511, 64, 64000, 100, hopeless));
        CHECK(g.att == 512);
        CHECK(g.gave_up == 1);
        CHECK_FALSE(g.trial);
        CHECK_FALSE(g.pays);
    }
    SUBCASE("with 63 samples it runs on") {
        const ba::aln_plain_gate_t g = step(gate_state(511, 63, 63000, 100, hopeless));
        CHECK(g.gave_up == 0);
        CHECK(g.pays);
    }
    SUBCASE("at exactly four times the saving it runs on") {
        const ba::aln_plain_gate_t g = step(gate_state(511, 64, 64000, 100, edge));
        CHECK(g.gave_up == 0);
        CHECK(g.pays);
    }
    SUBCASE("the last attempt of the first half can give it up") {
        const ba::aln_plain_gate_t g = step(gate_state(2046, 64, 64000, 100, hopeless));
        CHECK(g.att == 2047);
        CHECK(g.gave_up == 1);
    }
    SUBCASE("at the midpoint the windows restart instead") {
        const ba::aln_plain_gate_t g = step(gate_state(2047, 64, 64000, 100, hopeless));
        CHECK(g.att == 2048);
        CHECK(g.gave_up == 0);
        CHECK(g.tried == 0);
        CHECK(g.proven == 0);
        CHECK(g.cost == 0);
        CHECK(g.sn == 0);
        CHECK(g.saved == 0);
        CHECK(g.trial);
        CHECK(g.pays);
    }
    SUBCASE("in the second half it runs on to the end") {
        const ba::aln_plain_gate_t g = step(gate_state(2048, 64, 64000, 100, hopeless));
        CHECK(g.gave_up == 0);
        CHECK(g.trial);
        CHECK(g.pays);
    }
    SUBCASE("at the trial's end the estimate decides") {
        // 256 samples of 1,000 ns, 100 proven: pays while the attempts took under 100,000 ns
        const ba::aln_plain_gate_t off = step(gate_state(4095, 256, 256000, 100, 100000));
        CHECK(off.att == 4096);
        CHECK(off.gave_up == 0);
        CHECK_FALSE(off.trial);
        CHECK_FALSE(off.pays);
        const ba::aln_plain_gate_t on = step(gate_state(4095, 256, 256000, 100, 99999));
        CHECK_FALSE(on.trial);
        CHECK(on.pays);
        // and with fewer than 256 samples the trial goes on
        const ba::aln_plain_gate_t more = step(gate_state(4095, 255, 255000, 100, 100000));
        CHECK(more.trial);
        CHECK(more.pays);
    }
}

// A probe's sample counts only in the windows it started in: a probe still running when they start
// again, at the trial's midpoint (attempt 2,048) or at a new trial, gives none. A probe started after
// the restart gives its sample, so the path is reached.
TEST_CASE("aln_se: plain proof gate takes no sample from a probe started before the windows restart"
          * doctest::test_suite("unit/aln_se")) {
    gate_restore_t restore;
    auto sample = [](bool before, const std::function<void()> &restart) { // the samples after one probe ends with no hit
        ba::gap_job_t j{};
        if (before) ba::aln_plain_gate_probe(&j);
        restart();
        if (!before) ba::aln_plain_gate_probe(&j);
        REQUIRE(j.probe_entry != 0);
        REQUIRE(j.n_aln == 0);
        ba::aln_plain_probe_done(&j);
        return ba::aln_plain_gate_get().sn;
    };
    auto midpoint = [] { // the trial's attempt 2,048 (PG_TRIAL / 2) starts the windows again
        const ba::aln_plain_gate_t g = gate_state(2047, 0, 0, 0, 0);
        ba::aln_plain_gate_set(&g);
        ba::aln_plain_gate_attempt(0, 0);
        REQUIRE(ba::aln_plain_gate_get().att == 2048);
    };
    auto new_trial = [] { // the last read of a run left off starts a new trial
        ba::aln_plain_gate_t g = gate_state(600, 0, 0, 0, 0);
        g.gave_up = 1; g.wait = 1;
        ba::aln_plain_gate_set(&g);
        ba::aln_plain_gate_pass(1);
        REQUIRE(ba::aln_plain_gate_get().gave_up == 0);
    };
    CHECK(sample(true, midpoint) == 0);
    CHECK(sample(false, midpoint) == 1);
    CHECK(sample(true, new_trial) == 0);
    CHECK(sample(false, new_trial) == 1);
}

// A run the trial leaves off starts a new trial after 1,048,576 eligible reads of bins that prove
// (PG_WAIT), each later wait twice the one before up to 16,777,216 (PG_WAIT_MAX), and the wait goes
// back to 1,048,576 once a trial ends with the proof on. A new run starts with a trial and the
// first wait.
TEST_CASE("aln_se: plain proof gate retries a run left off after 1M reads, doubling to 16M"
          * doctest::test_suite("unit/aln_se")) {
    gate_restore_t restore;
    const int64_t M = 1 << 20;
    auto off = [](int64_t wait, int64_t wait_len) { // a given-up trial, with the windows it left
        ba::aln_plain_gate_t g = gate_state(600, 64, 64000, 100, 400001);
        g.gave_up = 1; g.wait = wait; g.wait_len = wait_len;
        return g;
    };
    SUBCASE("a new run starts on a trial with the first wait") {
        const ba::aln_plain_gate_t dirty = off(5, 8 * M);
        ba::aln_plain_gate_set(&dirty);
        ba::aln_plain_prove_begin(nullptr, 1);
        const ba::aln_plain_gate_t g = ba::aln_plain_gate_get();
        ba::aln_plain_prove_end();
        CHECK(g.att == 0);
        CHECK(g.gave_up == 0);
        CHECK(g.sn == 0);
        CHECK(g.wait == M);
        CHECK(g.wait_len == M);
        CHECK(g.trial);
        CHECK(g.pays);
    }
    SUBCASE("the first retry comes at exactly 1,048,576 reads") {
        const ba::aln_plain_gate_t start = off(M, M);
        ba::aln_plain_gate_set(&start);
        ba::aln_plain_gate_pass(M - 1);
        ba::aln_plain_gate_t g = ba::aln_plain_gate_get();
        CHECK(g.gave_up == 1);
        CHECK(g.wait == 1);
        CHECK_FALSE(g.pays);
        ba::aln_plain_gate_pass(1);
        g = ba::aln_plain_gate_get();
        CHECK(g.gave_up == 0); // a new trial: its attempts and windows from zero
        CHECK(g.att == 0);
        CHECK(g.tried == 0);
        CHECK(g.sn == 0);
        CHECK(g.trial);
        CHECK(g.pays);
        CHECK(g.wait_len == 2 * M); // and the next wait is twice as long
        CHECK(g.wait == 2 * M);
    }
    SUBCASE("each later wait doubles, up to 16,777,216") {
        // the last read of each wait (counted down in full above), from a wait of 1M on
        const int64_t want[] = {2 * M, 4 * M, 8 * M, 16 * M, 16 * M, 16 * M};
        int64_t len = M;
        for (const int64_t w : want) {
            const ba::aln_plain_gate_t last = off(2, len);
            ba::aln_plain_gate_set(&last);
            ba::aln_plain_gate_pass(1);
            CHECK(ba::aln_plain_gate_get().gave_up == 1); // one read short
            ba::aln_plain_gate_pass(1);
            const ba::aln_plain_gate_t g = ba::aln_plain_gate_get();
            CAPTURE(len);
            CHECK(g.gave_up == 0);
            CHECK(g.wait_len == w);
            CHECK(g.wait == w);
            len = g.wait_len;
        }
    }
    SUBCASE("a trial that ends on puts the wait back to 1,048,576") {
        // a retry's trial at its last attempt (sn 256: paying), after waits that had grown to 8M
        ba::aln_plain_gate_t g = gate_state(4095, 256, 256000, 100, 1000);
        g.wait = g.wait_len = 8 * M;
        ba::aln_plain_gate_set(&g);
        ba::aln_plain_gate_attempt(1, 10);
        g = ba::aln_plain_gate_get();
        CHECK_FALSE(g.trial);
        CHECK(g.pays);
        CHECK(g.wait_len == M);
        CHECK(g.wait == M);
    }
    SUBCASE("a trial still running, or ending off, keeps the longer wait") {
        ba::aln_plain_gate_t g = gate_state(100, 256, 256000, 100, 1000);
        g.wait = g.wait_len = 8 * M;
        ba::aln_plain_gate_set(&g);
        ba::aln_plain_gate_attempt(1, 10);
        g = ba::aln_plain_gate_get();
        CHECK(g.trial);
        CHECK(g.wait_len == 8 * M);
        g = gate_state(4095, 256, 256000, 100, 1000000);
        g.wait = g.wait_len = 8 * M;
        ba::aln_plain_gate_set(&g);
        ba::aln_plain_gate_attempt(1, 10);
        g = ba::aln_plain_gate_get();
        CHECK_FALSE(g.pays);
        CHECK(g.wait_len == 8 * M);
    }
}

// The driver reads the next batch on a helper thread. A gzip read error there must not end the run
// before the batch being aligned is written: stock writes every batch before the one whose read
// fails, then exits 1 with the gzread message, and so must the driver (batches of 1000 reads, the
// first two at least written). The input's path is longer than 255 bytes, so the message, which
// zlib starts with the path, is checked to keep the cause at its end.
TEST_CASE("aln_se: a gzip read error in the next batch still lets the current batch be written"
          * doctest::test_suite("unit/aln_se")) {
    SeIndex &ix = index_fixture();
    bwa_tests::TempDir scratch{"aln_se_case"}; // this case's files, removed when it ends
    const std::string c1 = aln_test::test_contigs()[0].second;
    std::vector<std::string> reads;
    for (int i = 0; i < 6000; ++i) reads.push_back(c1.substr(420 + (i % 7) * 20, 36)); // outside the c1/c2 copy
    const std::string long_dir = scratch.path() + "/" + std::string(200, 'd');
    REQUIRE((mkdir(long_dir.c_str(), 0700) == 0 || errno == EEXIST));
    const std::string fq = aln_test::write_fastq_gz_corrupt_tail(long_dir + "/" + std::string(100, 'c') + ".fq.gz", reads, "r");
    REQUIRE(fq.size() > 255);
    const int batch = 1000;
    // Where stock's loop stops: the reads of the batches read before the read that fails (zlib
    // can report the error before the first member's last bytes, so this is counted, not assumed),
    // counted from zlib directly rather than with the reader under test.
    const int expected = aln_test::gz_reads_before_error(fq, batch);
    REQUIRE(expected >= 2 * batch); // the error falls in a batch read ahead while an earlier one is aligned
    // The driver reads the next batch on a helper thread; its read error is reported after the
    // current batch is written, and the run returns 1 (stderr captured around it).
    const std::string out_path = scratch.path() + "/corrupt.sam", err_path = scratch.path() + "/corrupt.err";
    ba::aln_opt_t o;
    ba::aln_opt_init(&o);
    o.batch_size = batch;
    ba::aln_out_t *out = ba::aln_out_open(out_path.c_str(), 0, 0, "");
    REQUIRE(out != nullptr);
    fflush(stderr);
    const int saved = dup(fileno(stderr));
    FILE *ef = fopen(err_path.c_str(), "w");
    REQUIRE(saved >= 0);
    REQUIRE(ef != nullptr);
    REQUIRE(dup2(fileno(ef), fileno(stderr)) >= 0);
    const int ret = ba::aln_run_se(&o, ix.bwt, ix.bns(), ix.fmi->idx->pac, fq.c_str(), out);
    fflush(stderr);
    REQUIRE(dup2(saved, fileno(stderr)) >= 0);
    close(saved);
    fclose(ef);
    REQUIRE(ba::aln_out_close(out) == 0);
    CHECK(ret == 1);
    std::ifstream in(out_path);
    int n_rec = 0;
    for (std::string l; std::getline(in, l);) {
        if (l.empty() || l[0] == '@') continue;
        CHECK(l.substr(0, l.find('\t')) == "r" + std::to_string(n_rec)); // the first reads, in order
        ++n_rec;
    }
    CHECK(n_rec == expected);
    std::ifstream e(err_path);
    std::stringstream ss;
    ss << e.rdbuf();
    INFO("stderr: " << ss.str());
    // zlib's message is the path, then the cause: all of it is printed
    CHECK(ss.str().find("[gzread] " + fq + ": invalid block type\n") != std::string::npos);
}
