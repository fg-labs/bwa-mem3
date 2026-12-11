// `bwa-mem3 aln --known-snvs` (src/aln/aln_known_snvs.cpp): loading the sites, the errors that
// name a bad record, and output that does not change when no read is affected.

// HTSlib first: its kstring API must precede the aligner's same-guard header.
#include "htslib/vcf.h"
#include <zlib.h>
#include "doctest/doctest.h"

#include "aln_test_ref.h"
#include "../framework/run_in_child.h"
#include "../framework/stderr_capture.h"
#include "../../src/aln/aln_main.h"
#include "../../src/aln/aln_bwt.h"
#include "../../src/aln/aln_known_snvs.h"
#include "../../src/aln/aln_meth_realign.h"
#include "../../src/aln/aln_meth_search.h"
#include "../../src/meth_opts.h"
#include "../../src/meth_model.h"
#include "../../src/aln/bwape.h"
#include "../../src/aln/bwaseqio.h"
#include "../../src/aln/bwtgap.h"
#include "../../src/FMI_search.h"
#include "../../src/bntseq.h"
#include "../../src/aln/bwase.h"
#include "../../src/bwa.h"

#include <algorithm>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <sstream>
#include <tuple>
#include <vector>
#include <unistd.h>
#include <fcntl.h>
#include <dirent.h>
#include <getopt.h>
#include <map>
#include <memory>
#include <set>
#include <sys/stat.h>

int bwa_index(int argc, char *argv[]); // src/bwtindex.cpp, the `index` command

namespace {

// A case's index (a few kilobases, built in milliseconds), with the reads over it. Each case
// builds its own, and its files are removed when the case ends: most cases run the aln command,
// which loads the index from disk itself, so the files cannot be dropped once loaded
// (TempIndex::drop_files). A case's own scratch files (VCF, reads, output) go in its own TempDir,
// and a case that needs the converted index builds its own (KsMethIndex).
struct KsIndex {
    bwa_tests::TempDir tmp_dir{"aln_known_snvs_unit"};
    std::string dir = tmp_dir.path(), prefix, fq;
    std::string c1, c2;

    KsIndex()
    {
        prefix = tmp_dir.unique_file();
        REQUIRE(aln_test::write_test_fasta(prefix));
        REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
        const auto contigs = aln_test::test_contigs();
        c1 = contigs[0].second;
        c2 = contigs[1].second;
        fq = dir + "/r.fq";
        FILE *fp = fopen(fq.c_str(), "w");
        REQUIRE(fp != nullptr);
        for (int i = 0; i < 6; ++i)
            fprintf(fp, "@r%d\n%s\n+\n%s\n", i, c1.substr(80 + 30 * i, 32).c_str(), std::string(32, 'I').c_str());
        REQUIRE(fclose(fp) == 0);
    }
};

int run(std::vector<std::string> args)
{
    std::vector<char *> argv;
    std::string name = "aln";
    argv.push_back(&name[0]);
    for (std::string &s : args) argv.push_back(&s[0]);
    argv.push_back(nullptr);
    return main_aln((int)argv.size() - 1, argv.data());
}

std::string slurp(const std::string &path)
{
    std::string s;
    FILE *fp = fopen(path.c_str(), "r");
    if (!fp) return s;
    char buf[4096];
    size_t n;
    while ((n = fread(buf, 1, sizeof buf, fp)) > 0) s.append(buf, n);
    fclose(fp);
    return s;
}

// The records and every header line but @PG (it holds the command line).
std::string body(const std::string &sam)
{
    std::string out;
    size_t i = 0;
    while (i < sam.size()) {
        size_t j = sam.find('\n', i);
        if (j == std::string::npos) j = sam.size();
        if (sam.compare(i, 3, "@PG") != 0) out.append(sam, i, j - i + 1);
        i = j + 1;
    }
    return out;
}

std::string write_vcf(const std::string &path, const std::vector<std::string> &rows)
{
    FILE *fp = fopen(path.c_str(), "w");
    REQUIRE(fp != nullptr);
    fprintf(fp, "##fileformat=VCFv4.2\n##contig=<ID=c1>\n##contig=<ID=c2>\n##contig=<ID=c3>\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    for (const std::string &r : rows) fprintf(fp, "%s\n", r.c_str());
    REQUIRE(fclose(fp) == 0);
    return path;
}

char other(char b, char not_this = 0)
{
    for (char c : {'A', 'C', 'G', 'T'})
        if (c != b && c != not_this) return c;
    return 'N';
}

std::string revcomp(const std::string &s)
{
    std::string r(s.rbegin(), s.rend());
    for (char &c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N';
    return r;
}

// Each SAM record's tab-separated fields (header lines skipped). Every record must carry the 11
// mandatory fields, so a caller can index them: a truncated record fails here, not as a crash.
std::vector<std::vector<std::string>> records(const std::string &sam)
{
    std::vector<std::vector<std::string>> out;
    size_t i = 0;
    while (i < sam.size()) {
        size_t j = sam.find('\n', i);
        if (j == std::string::npos) j = sam.size();
        if (sam[i] != '@') {
            std::vector<std::string> f;
            size_t a = i;
            while (a <= j) {
                size_t b = sam.find('\t', a);
                if (b == std::string::npos || b > j) b = j;
                f.push_back(sam.substr(a, b - a));
                a = b + 1;
            }
            CAPTURE(sam.substr(i, j - i));
            REQUIRE(f.size() >= 11);
            out.push_back(f);
        }
        i = j + 1;
    }
    return out;
}

// Exact name/mate multiset, independent of output ordering and of a second execution.
void require_records(const std::string &sam, const std::vector<std::string> &names, bool paired)
{
    std::map<std::pair<std::string, int>, int> expected, actual;
    for (const auto &name : names) {
        ++expected[{name, paired ? 64 : 0}];
        if (paired) ++expected[{name, 128}];
    }
    const auto rec = records(sam);
    REQUIRE(rec.size() == names.size() * (paired ? 2 : 1));
    for (const auto &r : rec) {
        REQUIRE(r.size() >= 11);
        const int flag = std::stoi(r[1]);
        const int mate = flag & (64 | 128);
        // a paired record has 0x1 and exactly one mate bit; a single-end record has none of them
        if (paired) REQUIRE(((flag & 1) && (mate == 64 || mate == 128)));
        else REQUIRE((flag & (1 | 64 | 128)) == 0);
        ++actual[{r[0], mate}];
    }
    CHECK(actual == expected);
}

std::string tags_of(const std::vector<std::string> &r)
{
    std::string t;
    for (size_t i = 11; i < r.size(); ++i) t += r[i] + " ";
    return t;
}

std::string row(const char *chrom, int pos1, char ref, const std::string &alt, const char *filter = "PASS")
{
    return std::string(chrom) + "\t" + std::to_string(pos1) + "\t.\t" + ref + "\t" + alt + "\t.\t" + filter + "\t.";
}

// Builds `index --meth` for the reference at prefix. --force: the fixture's plain index is
// already there, and `index` refuses to replace index files without it.
void build_meth_index(const std::string &prefix)
{
    std::vector<std::string> a = {"index", "--meth", "--force", prefix};
    std::vector<char *> argv;
    for (std::string &s : a) argv.push_back(&s[0]);
    argv.push_back(nullptr);
    bwa_tests::StderrCapture quiet;
    // BSD getopt resets with optreset; glibc needs optind = 0 for a full reset.
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optind = 1;
    optreset = 1;
#else
    optind = 0;
#endif
    REQUIRE(bwa_index((int)a.size(), argv.data()) == 0);
}

// A case's own copy of the fixture with its `index --meth` converted index too, removed with the
// case: the shared fixture never holds converted index files.
struct KsMethIndex : KsIndex {
    KsMethIndex() { build_meth_index(prefix); }
};

std::string write_fq(const std::string &path, const std::vector<std::pair<std::string, std::string>> &reads)
{
    FILE *fp = fopen(path.c_str(), "w");
    REQUIRE(fp != nullptr);
    for (const auto &r : reads)
        fprintf(fp, "@%s\n%s\n+\n%s\n", r.first.c_str(), r.second.c_str(), std::string(r.second.size(), 'I').c_str());
    REQUIRE(fclose(fp) == 0);
    return path;
}

void check_window_storage(const bwa_aln::aln_opt_t &o, bwa_aln::bwa_seq_t *reads, int64_t ord,
                          const std::vector<int> &source, const bwa_aln::aln_meth_window_batch_t &batch);

// MD:Z and the mismatch count of an ungapped forward read against the reference segment under it.
std::string md_of(const std::string &ref, const std::string &read, int *n_mm)
{
    std::string md;
    int run = 0;
    *n_mm = 0;
    for (size_t i = 0; i < read.size(); ++i) {
        if (read[i] == ref[i]) { ++run; continue; }
        md += std::to_string(run) + ref[i];
        run = 0;
        ++*n_mm;
    }
    return md + std::to_string(run);
}

// A forward, ungapped read's expected record at 1-based pos on c1, from the reference itself: SEQ,
// QUAL, CIGAR, NM and MD. The caller fills flag, MAPQ, mate fields and the remaining tags.
struct expect_t {
    std::vector<std::string> f;
    int nm = 0;
};
expect_t expect_fwd(const std::string &name, const std::string &c1, int pos, const std::string &read)
{
    expect_t e;
    const std::string md = md_of(c1.substr(pos - 1, read.size()), read, &e.nm);
    e.f = {name, "", "c1", std::to_string(pos), "", std::to_string(read.size()) + "M", "", "", "", read,
           std::string(read.size(), 'I'), "NM:i:" + std::to_string(e.nm), "MD:Z:" + md};
    return e;
}

// The tag with this two-letter name and type (e.g. "XV:Z:"), or "" when absent.
std::string tag(const std::vector<std::string> &r, const std::string &prefix)
{
    for (size_t i = 11; i < r.size(); ++i)
        if (r[i].rfind(prefix, 0) == 0) return r[i];
    return "";
}

// Replaces the tag with `value`'s two-letter name and type (e.g. "XA:Z:...") in r; it must be there.
void set_tag(std::vector<std::string> &r, const std::string &value)
{
    for (size_t i = 11; i < r.size(); ++i)
        if (r[i].compare(0, 5, value, 0, 5) == 0) { r[i] = value; return; }
    FAIL("no " << value.substr(0, 5) << " tag to replace");
}

} // namespace

TEST_CASE("aln_known_snvs: merge guards cover large options and distinct combined loci"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x;
    FMI_search fmi(x.prefix.c_str()); fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    // Synthetic window hits use the main index's coordinate system; merging only reads rows.
    ba::ks_windows_t w; w.bns = fmi.idx->bns; w.bwt = bwt;
    w.win.resize(w.bns->n_seqs);
    w.win[0].rid = 0; w.win[0].beg = 0; w.win[0].len = x.c1.size();
    w.win[0].site_pos = 499; w.win[0].alt = 0;
    std::vector<ba::bwtint_t> rows(x.c1.size(), (ba::bwtint_t)-1);
    for (ba::bwtint_t r = 0; r <= bwt->seq_len; ++r) {
        int strand;
        const auto p = ba::bwa_sa2pos(w.bns, bwt, r, 120, &strand);
        if (strand == 0 && p < rows.size()) rows[p] = r;
    }
    auto hit = [&](int pos) {
        REQUIRE(rows[pos] != (ba::bwtint_t)-1);
        ba::bwt_aln1_t h = {}; h.k = h.l = rows[pos]; return h;
    };
    ba::gap_opt_t *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 2;
    std::vector<ba::bwt_aln1_t> main, win{hit(400)};
    ba::ks_outcome_t expected = ba::KS_CREDITED;
    bool top2b = false;
    SUBCASE("large gap extension bound falls back") {
        opt->max_gape = INT_MAX; expected = ba::KS_INCOMPLETE;
    }
    SUBCASE("large mismatch penalty retains the best gapped hit") {
        opt->s_mm = INT_MAX; win[0].score = 11; win[0].n_gapo = 1;
    }
    SUBCASE("exactly 256 combined loci are allowed") {
        for (int p = 0; p < 156; ++p) main.push_back(hit(p));
        win.clear(); for (int p = 380; p < 480; ++p) win.push_back(hit(p));
    }
    SUBCASE("257 combined loci fall back") {
        for (int p = 0; p < 157; ++p) main.push_back(hit(p));
        win.clear(); for (int p = 380; p < 480; ++p) win.push_back(hit(p));
        expected = ba::KS_INCOMPLETE;
    }
    SUBCASE("duplicate main rows are not distinct loci") {
        for (int p = 0; p < 200; ++p) main.push_back(hit(p / 2));
        win.clear(); for (int p = 380; p < 480; ++p) win.push_back(hit(p));
    }
    SUBCASE("unchanged window hits preserve the stock result") {
        for (int p = 340; p < 596; ++p) main.push_back(hit(p));
        expected = ba::KS_SAME;
    }
    SUBCASE("equal duplicate -N -R window hits skip an unnecessary second search") {
        for (int p = 340; p < 596; ++p) main.push_back(hit(p));
        opt->mode |= BWA_MODE_NONSTOP; opt->max_top2 = 1; opt->max_entries = 0;
        top2b = true; expected = ba::KS_SAME;
    }
    SUBCASE("worse duplicate -N -R window hits skip an unnecessary second search") {
        for (int p = 340; p < 596; ++p) main.push_back(hit(p));
        win[0].score = opt->s_mm; win[0].n_mm = 1;
        opt->mode |= BWA_MODE_NONSTOP; opt->max_top2 = 1; opt->max_entries = 0;
        top2b = true; expected = ba::KS_SAME;
    }
    uint8_t seq[120] = {};
    ba::bwa_seq_t s = {}; s.len = 120; s.seq = seq;
    s.aln = main.data(); s.n_aln = main.size(); s.pos = 7; s.top2b = top2b;
    int64_t alt = -1;
    // A search that stopped at -m may lack competitors: a read that would be credited keeps its
    // stock result (and no listed hits); the other outcomes are unchanged.
    std::vector<ba::pe_hit_t> stopped_hits(1);
    CHECK(ba::ks_override(&w, w.bns, bwt, opt, 0, &s, win.data(), win.size(), false, &alt, &stopped_hits, true)
          == (expected == ba::KS_CREDITED || top2b ? ba::KS_INCOMPLETE : expected));
    CHECK(s.pos == 7); CHECK(alt == -1); CHECK(stopped_hits.empty());
    CHECK(ba::ks_override(&w, w.bns, bwt, opt, 0, &s, win.data(), win.size(), false, &alt) == expected);
    if (expected != ba::KS_CREDITED) { CHECK(s.pos == 7); CHECK(alt == -1); }
    ba::bwt_destroy(bwt); free(opt);
}

TEST_CASE("aln_known_snvs: a read whose search stopped at -m is not searched again"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // The main search took its cuts from its own first hit (a gap open, score 11, one difference:
    // ceiling 2); the window hit (three mismatches, score 9) is the merged best, whose ceiling (4) is
    // wider, so ks_merge would search the read again. A read whose search stopped at -m keeps its stock result if
    // credited (KS_INCOMPLETE), so the second search is skipped: here the main index is null, which
    // only that search reads, and the stopped read returns KS_INCOMPLETE without touching it.
    namespace ba = bwa_aln;
    KsIndex x;
    FMI_search fmi(x.prefix.c_str()); fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::ks_windows_t w; w.bns = fmi.idx->bns; w.bwt = bwt;
    w.win.resize(w.bns->n_seqs);
    w.win[0].rid = 0; w.win[0].beg = 0; w.win[0].len = x.c1.size();
    w.win[0].site_pos = 499; w.win[0].alt = 0;
    std::vector<ba::bwtint_t> rows(x.c1.size(), (ba::bwtint_t)-1);
    for (ba::bwtint_t r = 0; r <= bwt->seq_len; ++r) {
        int strand;
        const auto p = ba::bwa_sa2pos(w.bns, bwt, r, 120, &strand);
        if (strand == 0 && p < rows.size()) rows[p] = r;
    }
    REQUIRE(rows[300] != (ba::bwtint_t)-1); REQUIRE(rows[400] != (ba::bwtint_t)-1);
    ba::gap_opt_t *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 4;
    ba::bwt_aln1_t own = {}; own.k = own.l = rows[300]; own.score = opt->s_gapo; own.n_gapo = 1;
    ba::bwt_aln1_t win = {}; win.k = win.l = rows[400]; win.score = 3 * opt->s_mm; win.n_mm = 3;
    // the premise: the merged set (best 9, cap 4) is wider than the ceiling the main search took
    REQUIRE(ba::ks_cuts_too_tight(opt, 4, &own, 1, false, 3 * opt->s_mm, 4, ba::KS_MAIN_SEARCH));
    uint8_t seq[120] = {};
    // In a child: a second search would dereference the null index there, not in the runner.
    const int stopped = bwa_tests::run_in_child([&] {
        ba::bwa_seq_t s = {}; s.len = 120; s.seq = seq;
        s.aln = &own; s.n_aln = 1; s.pos = 7;
        int64_t alt = -1;
        _exit((int)ba::ks_override(&w, w.bns, nullptr, opt, 0, &s, &win, 1, false, &alt, nullptr, true));
    });
    REQUIRE(WIFEXITED(stopped));
    CHECK(WEXITSTATUS(stopped) == (int)ba::KS_INCOMPLETE);
    ba::bwt_destroy(bwt); free(opt);
}

TEST_CASE("aln_known_snvs: an ALT-window search run again that stops at -m keeps the stock result"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x;
    FMI_search fmi(x.prefix.c_str()); fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    // As "merge guards" above: one synthetic window hit at 400, over the site at 499.
    ba::ks_windows_t w; w.bns = fmi.idx->bns; w.bwt = bwt;
    w.win.resize(w.bns->n_seqs);
    w.win[0].rid = 0; w.win[0].beg = 0; w.win[0].len = x.c1.size();
    w.win[0].site_pos = 499; w.win[0].alt = 0;
    ba::bwt_aln1_t win = {};
    bool found = false;
    for (ba::bwtint_t r = 0; r <= bwt->seq_len && !found; ++r) {
        int strand;
        if (ba::bwa_sa2pos(w.bns, bwt, r, 120, &strand) == 400 && strand == 0) { win.k = win.l = r; found = true; }
    }
    REQUIRE(found);
    ba::gap_opt_t *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 2;
    opt->max_entries = 0; // any search run again stops at -m at once
    uint8_t seq[120] = {};
    auto read = [&]() { ba::bwa_seq_t s = {}; s.len = 120; s.seq = seq; s.pos = 7; return s; };
    int64_t alt = -1;
    std::vector<ba::pe_hit_t> hits(1);
    // The window search ended on its -R stop: it runs again, that search stops at -m, and the read
    // keeps its stock result; a twin is incomplete.
    ba::bwa_seq_t s = read();
    CHECK(ba::ks_override(&w, w.bns, bwt, opt, 0, &s, &win, 1, true, &alt, &hits) == ba::KS_INCOMPLETE);
    CHECK(s.pos == 7); CHECK(alt == -1);
    int mapq = -1;
    CHECK(ba::ks_twin_place(&w, w.bns, bwt, opt, &s, &win, 1, true, 400, 0, &mapq) == -1);
    // Without the stop nothing runs again and the window hit is credited.
    CHECK(ba::ks_override(&w, w.bns, bwt, opt, 0, &s, &win, 1, false, &alt, &hits) == ba::KS_CREDITED);
    CHECK(s.pos == 400);
    free(s.multi); free(opt); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: an ALT-window search runs again on any -R stop within the merged cut"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt = ba::gap_init_opt(); opt->max_diff = 4;
    const int M = opt->s_mm, O = opt->s_gapo;
    // The search's own hits: a gapped best (one difference) and a worse hit behind it (only the
    // lowest score and the first hit's differences matter here).
    std::vector<ba::bwt_aln1_t> a(2);
    a[0].score = O; a[0].n_gapo = 1; a[1].score = O + M - 1; a[1].n_mm = 2; // its ceiling: 2
    // Its own best is the merged best (cap 2): the main search's -R stop lost nothing the merge
    // keeps (its best stratum counts loci), but a window search's counted a locus once per window.
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, true, O, 2, ba::KS_MAIN_SEARCH));
    CHECK(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, true, O, 2, ba::KS_WINDOW_SEARCH));
    // Without the stop, its own ceiling is the merged one: no second search.
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, false, O, 2, ba::KS_WINDOW_SEARCH));
    // A cheaper hit elsewhere with three mismatches (9, cap 4) loosens the ceiling.
    CHECK(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, false, 3 * M, 4, ba::KS_WINDOW_SEARCH));
    CHECK(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, false, 3 * M, 4, ba::KS_MAIN_SEARCH));
    // A stop at or past the merged best + M lost only hits the merged cut drops: a cheaper exact hit
    // (0, cap 1) is M + 8 below its own.
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, true, 0, 1, ba::KS_WINDOW_SEARCH));
    // A window search's own best below the merged one (a row across two windows, which the merge
    // drops): its score cut may have dropped hits the merge keeps.
    CHECK(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, false, O + M, 2, ba::KS_WINDOW_SEARCH));
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, false, O + M, 2, ba::KS_MAIN_SEARCH));
    // Under -N (no ceiling, no score cut) only a main search's -R stop counts, when the merged best
    // ties or improves on its own best: the window search takes no -R stop there (ks_window_opt),
    // so it is never run again.
    opt->mode |= BWA_MODE_NONSTOP;
    CHECK(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, true, 0, 2, ba::KS_MAIN_SEARCH));
    CHECK(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, true, O, 2, ba::KS_MAIN_SEARCH));
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, true, O, 2, ba::KS_WINDOW_SEARCH));
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, true, 0, 2, ba::KS_WINDOW_SEARCH));
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, false, 3 * M, 4, ba::KS_WINDOW_SEARCH));
    // nor for an own best below the merged best (a row across two windows): under -N it took no
    // score cut, so it dropped nothing
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, false, O + M, 2, ba::KS_WINDOW_SEARCH));
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 4, a.data(), 2, false, INT32_MAX, 2, ba::KS_WINDOW_SEARCH));
    free(opt);
}

TEST_CASE("aln_known_snvs: the plain ALT-window search takes the user's cuts (no ceiling under positive -e), and no -R under -N"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt = ba::gap_init_opt(); opt->max_top2 = 5; opt->max_diff = 3;
    for (bool nonstop : {false, true}) {
        CAPTURE(nonstop);
        if (nonstop) opt->mode |= BWA_MODE_NONSTOP;
        const ba::gap_opt_t w = ba::ks_window_opt(*opt);
        CHECK(w.mode == opt->mode);
        CHECK(w.max_top2 == (nonstop ? INT_MAX : 5));
        CHECK(w.max_diff == 3); CHECK(w.s_mm == opt->s_mm);
        CHECK(w.max_gapo == opt->max_gapo); CHECK(w.max_gape == opt->max_gape);
        CHECK(w.max_entries == opt->max_entries);
    }
    // Positive -e (BWA_MODE_GAPE cleared) without -N: the window search keeps the read's difference
    // budget (no top-2 ceiling, which would also bound its deletions); nothing else differs, and
    // ks_cuts_too_tight then never counts a ceiling against it. Without -e the options are the
    // user's exactly, and a looser merged ceiling runs the window search again. Under -N with a
    // positive -e the bit stays clear: no ceiling is taken there anyway, and the bit would change
    // stock's duplicate check and interval shadowing.
    {
        ba::gap_opt_t o = *opt; // still -N
        o.mode &= ~BWA_MODE_GAPE;
        CHECK(ba::ks_window_opt(o).mode == o.mode);
        CHECK(ba::ks_window_opt(o).max_top2 == INT_MAX);
    }
    opt->mode &= ~BWA_MODE_NONSTOP;
    CHECK((ba::ks_window_opt(*opt).mode & BWA_MODE_KEEP_DIFF) == 0);
    std::vector<ba::bwt_aln1_t> a(1);
    a[0].score = 3; a[0].n_mm = 1; // own ceiling 2
    CHECK(ba::ks_cuts_too_tight(opt, 3, a.data(), 1, false, 3, 3, ba::KS_WINDOW_SEARCH));
    opt->mode &= ~BWA_MODE_GAPE;
    {
        const ba::gap_opt_t w = ba::ks_window_opt(*opt);
        CHECK(w.mode == (opt->mode | BWA_MODE_KEEP_DIFF));
        CHECK(w.max_top2 == 5);
        CHECK(w.max_diff == 3); CHECK(w.s_mm == opt->s_mm);
        CHECK(w.max_gapo == opt->max_gapo); CHECK(w.max_gape == opt->max_gape);
        CHECK(w.max_entries == opt->max_entries);
    }
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 3, a.data(), 1, false, 3, 3, ba::KS_WINDOW_SEARCH));
    CHECK(ba::ks_cuts_too_tight(opt, 3, a.data(), 1, false, 3, 3, ba::KS_MAIN_SEARCH)); // the main search took it
    CHECK(ba::ks_cuts_too_tight(opt, 3, a.data(), 1, true, 3, 3, ba::KS_WINDOW_SEARCH)); // its -R stop still counts
    CHECK(ba::ks_cuts_too_tight(opt, 3, a.data(), 1, false, 4, 3, ba::KS_WINDOW_SEARCH)); // and a cross-window best
    // One predicate (ks_window_keeps_diff) decides both the bit ks_window_opt sets and whether
    // ks_cuts_too_tight counts a window search's own ceiling.
    for (bool gape : {false, true})
        for (bool nonstop : {false, true}) {
            CAPTURE(gape); CAPTURE(nonstop);
            ba::gap_opt_t o = *opt;
            o.mode &= ~(BWA_MODE_GAPE | BWA_MODE_NONSTOP);
            if (gape) o.mode |= BWA_MODE_GAPE;
            if (nonstop) o.mode |= BWA_MODE_NONSTOP;
            CHECK(ba::ks_window_keeps_diff(&o) == (!gape && !nonstop));
            CHECK(((ba::ks_window_opt(o).mode & BWA_MODE_KEEP_DIFF) != 0) == ba::ks_window_keeps_diff(&o));
            if (!nonstop) // -N returns before the ceiling test
                CHECK(ba::ks_cuts_too_tight(&o, 3, a.data(), 1, false, 3, 3, ba::KS_WINDOW_SEARCH) == gape);
        }
    free(opt);
}

TEST_CASE("aln_known_snvs: a read whose search stopped at -m is not searched again on the ALT-window index"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // A read whose first genomic or ALT-window search stopped at -m keeps its stock record whatever
    // a second search finds, so neither index is searched again; where the window search's cuts
    // were too tight the read is KS_INCOMPLETE (whether a window hit covers a site is unknown
    // without that search).
    namespace ba = bwa_aln;
    KsIndex x;
    FMI_search fmi(x.prefix.c_str()); fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::ks_windows_t w; w.bns = fmi.idx->bns; w.bwt = bwt;
    w.win.resize(w.bns->n_seqs);
    w.win[0].rid = 0; w.win[0].beg = 0; w.win[0].len = x.c1.size(); w.win[0].alt = 0;
    // One synthetic exact window hit at 400 (span 120), which ended on its -R stop.
    ba::bwt_aln1_t win = {};
    bool found = false;
    for (ba::bwtint_t r = 0; r <= bwt->seq_len && !found; ++r) {
        int strand;
        if (ba::bwa_sa2pos(w.bns, bwt, r, 120, &strand) == 400 && strand == 0) { win.k = win.l = r; found = true; }
    }
    REQUIRE(found);
    ba::gap_opt_t *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 2; // default -m
    // The read's bases: 120 A, which have no placement within two differences on the random
    // reference, so a window search run again finds no hit at all.
    uint8_t seq[120] = {};
    SUBCASE("the window hit covers its site") {
        // Merged best 0 (the window hit), cap 1: the window search's -R stop fell within the merged
        // best + M, so its cuts were too tight (ks_cuts_too_tight, window).
        w.win[0].site_pos = 499;
    }
    SUBCASE("the window hit misses its site") {
        // No covering hit and no main hit: the merged best is none, above the window search's own,
        // so its cuts were too tight; the read reaches the gate with no window hit.
        w.win[0].site_pos = 50;
    }
    REQUIRE(ba::ks_cuts_too_tight(opt, 2, &win, 1, true, w.win[0].site_pos == 499 ? 0 : INT32_MAX,
                                  w.win[0].site_pos == 499 ? 1 : 2, ba::KS_WINDOW_SEARCH));
    auto read = [&]() { ba::bwa_seq_t s = {}; s.len = 120; s.seq = seq; s.pos = 7; return s; };
    // Control: not stopped, the window search runs again and finds nothing. The first search's
    // covering hit is kept (the merge keeps both searches' covering hits), so a covering hit is
    // credited at 400; with none the stock result stands (KS_UNTOUCHED). A gate that returned
    // early here would give KS_INCOMPLETE.
    {
        const bool covers = w.win[0].site_pos == 499;
        ba::bwa_seq_t s = read();
        int64_t alt = 5;
        std::vector<ba::pe_hit_t> hits(1);
        CHECK(ba::ks_override(&w, w.bns, bwt, opt, 0, &s, &win, 1, true, &alt, &hits, false) ==
              (covers ? ba::KS_CREDITED : ba::KS_UNTOUCHED));
        CHECK(s.pos == (covers ? 400 : 7)); CHECK((alt == -1) == !covers); CHECK(hits.empty() == !covers);
        free(s.multi);
    }
    // Stopped: no second search on either index, and the read keeps every stock field.
    {
        ba::bwa_seq_t s = read();
        s.strand = 1; s.n_mm = 1; s.score = 3; s.c1 = 2; s.c2 = 1; s.type = BWA_TYPE_REPEAT; s.mapQ = s.seQ = 0;
        const ba::bwa_seq_t before = s;
        int64_t alt = 5;
        std::vector<ba::pe_hit_t> hits(1);
        CHECK(ba::ks_override(&w, w.bns, bwt, opt, 0, &s, &win, 1, true, &alt, &hits, true) == ba::KS_INCOMPLETE);
        CHECK(alt == -1); CHECK(hits.empty());
        // Bit-fields: compare as int (doctest binds its operands by reference).
        CHECK(s.pos == before.pos); CHECK(int(s.strand) == int(before.strand)); CHECK(int(s.n_mm) == int(before.n_mm));
        CHECK(int(s.n_gapo) == int(before.n_gapo)); CHECK(int(s.n_gape) == int(before.n_gape)); CHECK(s.score == before.score);
        CHECK(int(s.c1) == int(before.c1)); CHECK(int(s.c2) == int(before.c2)); CHECK(int(s.type) == int(before.type));
        CHECK(int(s.mapQ) == int(before.mapQ)); CHECK(int(s.seQ) == int(before.seQ));
        CHECK(s.multi == nullptr); CHECK(s.n_multi == 0);
    }
    // No search ran: a copy of the window index without its Occ table still gives the window hit's
    // position (an SA lookup reads only the FM index's own tables) but crashes any search (which
    // walks the Occ table). In a child, so a crash fails the case rather than the runner. The
    // control shows the poisoned index does break a read that is searched again.
    {
        ba::bwt_t no_occ = *bwt;
        no_occ.cp = nullptr;
        ba::ks_windows_t poisoned = w;
        poisoned.bwt = &no_occ;
        auto in_child = [&](bool stopped) {
            return bwa_tests::run_in_child([&] {
                ba::bwa_seq_t s = read();
                int64_t alt = -1;
                _exit((int)ba::ks_override(&poisoned, w.bns, bwt, opt, 0, &s, &win, 1, true, &alt, nullptr, stopped));
            });
        };
        // (a crash, or under a sanitizer its error exit: not the outcome the real index gives)
        const int searched = in_child(false);
        CHECK_FALSE((WIFEXITED(searched) && WEXITSTATUS(searched) == (int)ba::KS_UNTOUCHED));
        const int skipped = in_child(true);
        REQUIRE(WIFEXITED(skipped));
        CHECK(WEXITSTATUS(skipped) == (int)ba::KS_INCOMPLETE);
    }
    free(opt); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: a read too long for a window is incomplete once a window hit covers its site"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // A read too long for an ALT window can cover a site outside its window, so it keeps its stock
    // result once any window hit covers a site (KS_INCOMPLETE, which a twin's placement reads as
    // -1). A covering hit from the first window search needs no second search; with none, the window
    // search still runs again when its cuts were too tight, and is untouched if that finds none.
    namespace ba = bwa_aln;
    KsIndex x;
    FMI_search fmi(x.prefix.c_str()); fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::ks_windows_t w; w.bns = fmi.idx->bns; w.bwt = bwt;
    w.win.resize(w.bns->n_seqs);
    w.win[0].rid = 0; w.win[0].beg = 0; w.win[0].len = x.c1.size(); w.win[0].alt = 0;
    ba::gap_opt_t *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 2;
    const int len = KS_WINDOW_HALF + 1;
    REQUIRE_FALSE(ba::ks_fits_window(len, opt));
    // One synthetic exact window hit at 400 (span len), which ended on its -R stop.
    ba::bwt_aln1_t win = {};
    bool found = false;
    for (ba::bwtint_t r = 0; r <= bwt->seq_len && !found; ++r) {
        int strand;
        if (ba::bwa_sa2pos(w.bns, bwt, r, len, &strand) == 400 && strand == 0) { win.k = win.l = r; found = true; }
    }
    REQUIRE(found);
    // All A: no placement within two differences on the random reference, so a second window
    // search finds no hit.
    std::vector<uint8_t> seq(len, 0);
    auto read = [&]() { ba::bwa_seq_t s = {}; s.len = len; s.seq = seq.data(); s.pos = 7; return s; };
    // A copy of the window index without its Occ table crashes any search (see the -m case above).
    ba::bwt_t no_occ = *bwt;
    no_occ.cp = nullptr;
    ba::ks_windows_t poisoned = w;
    poisoned.bwt = &no_occ;
    auto in_child = [&](const ba::ks_windows_t *index) {
        return bwa_tests::run_in_child([&] {
            ba::bwa_seq_t s = read();
            int64_t alt = -1;
            _exit((int)ba::ks_override(index, w.bns, bwt, opt, 0, &s, &win, 1, true, &alt, nullptr, false));
        });
    };
    SUBCASE("the first window search's hit covers its site: incomplete, with no second search") {
        w.win[0].site_pos = 450; poisoned.win[0].site_pos = 450;
        const int status = in_child(&poisoned);
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == (int)ba::KS_INCOMPLETE);
        ba::bwa_seq_t s = read();
        int64_t alt = 5;
        CHECK(ba::ks_override(&w, w.bns, bwt, opt, 0, &s, &win, 1, true, &alt) == ba::KS_INCOMPLETE);
        CHECK(s.pos == 7); CHECK(alt == -1);
    }
    SUBCASE("no hit covers a site: the window search runs again, and finds none") {
        w.win[0].site_pos = 50; poisoned.win[0].site_pos = 50;
        // its cuts were too tight: no covering hit and no main hit, so the merged best is none
        REQUIRE(ba::ks_cuts_too_tight(opt, 2, &win, 1, true, INT32_MAX, 2, ba::KS_WINDOW_SEARCH));
        const int status = in_child(&poisoned);
        CHECK_FALSE((WIFEXITED(status) && WEXITSTATUS(status) == (int)ba::KS_UNTOUCHED));
        ba::bwa_seq_t s = read();
        int64_t alt = 5;
        CHECK(ba::ks_override(&w, w.bns, bwt, opt, 0, &s, &win, 1, true, &alt) == ba::KS_UNTOUCHED);
        CHECK(s.pos == 7); CHECK(alt == -1);
    }
    free(opt); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: merged histories count each locus once and restore -R"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x;
    FMI_search fmi(x.prefix.c_str()); fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::ks_windows_t w; w.bns = fmi.idx->bns; w.bwt = bwt;
    w.win.resize(w.bns->n_seqs);
    w.win[0].rid = 0; w.win[0].len = x.c1.size(); w.win[0].site_pos = 410; w.win[0].alt = 0;
    auto hit = [&](int pos, int score) {
        ba::bwt_aln1_t h = {}; h.score = score; h.n_mm = score / 3;
        bool found = false;
        for (ba::bwtint_t r = 0; r <= bwt->seq_len; ++r) {
            int strand;
            if (ba::bwa_sa2pos(w.bns, bwt, r, 32, &strand) == (ba::bwtint_t)pos && strand == 0) {
                h.k = h.l = r; found = true; break;
            }
        }
        REQUIRE(found); return h;
    };
    ba::gap_opt_t *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 3;
    std::vector<ba::bwt_aln1_t> main{hit(400, 3), hit(400, 3), hit(100, 3)}, win{hit(400, 0)};
    int want_c2 = 1;
    SUBCASE("duplicate main histories are collapsed") {}
    SUBCASE("-R zero excludes the worse stratum") { opt->max_top2 = 0; want_c2 = 0; }
    SUBCASE("-R equality retains the worse stratum") { opt->max_top2 = 1; }
    SUBCASE("exhaustive mode ignores -R") { opt->mode |= BWA_MODE_NONSTOP; opt->max_top2 = 0; }
    ba::bwa_seq_t s = {}; s.len = 32; s.aln = main.data(); s.n_aln = main.size();
    uint8_t seq[32] = {}; s.seq = seq;
    int64_t alt;
    std::vector<ba::pe_hit_t> hits;
    REQUIRE(ba::ks_override(&w, w.bns, bwt, opt, 10, &s, win.data(), win.size(), false, &alt, &hits) == ba::KS_CREDITED);
    CHECK((int)s.c1 == 1); CHECK((int)s.c2 == want_c2);
    CHECK(hits.size() == (size_t)(1 + want_c2));
    CHECK(s.n_multi == want_c2);
    free(s.multi); free(opt); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: contig-crossing refined alignments have no votes"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    bntann1_t anns[2] = {}; anns[0].len = 20; anns[1].offset = 20; anns[1].len = 20;
    bntseq_t bns = {}; bns.n_seqs = 2; bns.anns = anns; bns.l_pac = 40;
    ba::ks_sites_t sites; sites.by_contig.resize(2); sites.by_contig[0] = {{15, 0, 1}};
    ba::gap_opt_t *opt = ba::gap_init_opt();
    uint8_t seq[25] = {}; ba::bwa_seq_t s = {};
    s.seq = seq; s.pos = 8; s.len = 25; s.type = BWA_TYPE_UNIQUE;
    ba::bwa_cigar_t cigar[4] = {__cigar_create(FROM_M, 12), __cigar_create(FROM_S, 13)};
    bool crosses = true;
    SUBCASE("ungapped crosses") {}
    SUBCASE("deletion crosses") {
        // Without the deletion the span (5 + 7) ends exactly at the contig end; with it, one past.
        cigar[0] = __cigar_create(FROM_M, 5); cigar[1] = __cigar_create(FROM_D, 1);
        cigar[2] = __cigar_create(FROM_M, 7); cigar[3] = __cigar_create(FROM_S, 13);
        s.cigar = cigar; s.n_cigar = 4;
    }
    SUBCASE("soft clip ends at the boundary") { s.cigar = cigar; s.n_cigar = 2; crosses = false; }
    std::vector<ba::ks_vote_t> votes;
    CHECK(ba::ks_site_votes(&sites, &bns, opt, &s, -1, -1, &votes) == (crosses ? -1 : 0));
    CHECK(votes.size() == (crosses ? 0 : 1));
    free(opt);
}

TEST_CASE("aln_known_snvs: under -N an -R stop reruns the main search for an ALT improvement or tie"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt = ba::gap_init_opt();
    opt->mode |= BWA_MODE_NONSTOP; opt->max_top2 = 0x7fffffff; opt->max_diff = 3;
    const int M = opt->s_mm;
    // The main search's own best: one mismatch, and a worse hit with three.
    std::vector<ba::bwt_aln1_t> a(2);
    a[0].score = M; a[0].n_mm = 1; a[1].score = 3 * M; a[1].n_mm = 3;
    // Plain -N never stops on -R: whatever the merged best and cap, no second search.
    for (int best : {0, M, 2 * M}) for (int cap : {0, 1, 3})
        CHECK_FALSE(ba::ks_cuts_too_tight(opt, 3, a.data(), 2, false, best, cap, ba::KS_MAIN_SEARCH));
    // -N -R k: the merge keeps worse hits even when the ALT ties the main best. Both an ALT
    // improvement and a tie therefore need the competitors an -R stop may have left undiscovered.
    CHECK(ba::ks_cuts_too_tight(opt, 3, a.data(), 2, true, 0, 1, ba::KS_MAIN_SEARCH));
    CHECK(ba::ks_cuts_too_tight(opt, 3, a.data(), 2, true, M, 1, ba::KS_MAIN_SEARCH));
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 3, a.data(), 2, true, 2 * M, 3, ba::KS_MAIN_SEARCH));
    // The window search takes no -R stop under -N (ks_window_opt): it is never searched again, not
    // even at a tie that searches the main search again.
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 3, a.data(), 2, true, M, 1, ba::KS_WINDOW_SEARCH));
    // Without -N the ceiling and the score cut apply.
    opt->mode &= ~BWA_MODE_NONSTOP;
    CHECK_FALSE(ba::ks_cuts_too_tight(opt, 3, a.data(), 2, true, M, 2, ba::KS_MAIN_SEARCH)); // its own best and ceiling
    CHECK(ba::ks_cuts_too_tight(opt, 3, a.data(), 2, false, M, 3, ba::KS_MAIN_SEARCH));      // the merged ceiling is looser
    free(opt);
}

TEST_CASE("aln_known_snvs: with -N -R 1 an ALT improvement or tie keeps every hit within -n"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bool tied = false;
    SUBCASE("ALT improves the main best") {}
    SUBCASE("ALT ties the main best") { tied = true; }
    CAPTURE(tied);
    bwa_tests::TempDir tmp{"ks_nonstop_r"}; const std::string dir = tmp.path();
    // The read, 40 bases. Locus A (c1) holds it with the REF base at a site whose ALT is the read's
    // base: one mismatch on the reference, none with the ALT. Two more copies have one (other)
    // mismatch each, and one copy has two. Under -N -R 1 the main search sees three loci at one
    // mismatch and stops on -R before the two-mismatch copy; the merged best (the ALT, no
    // mismatch) is below its own. In the tied subcase A has one additional mismatch, so its ALT
    // ties the two one-mismatch copies. Both merges must keep the two-mismatch copy under -N.
    uint32_t st = 2718;
    const std::string read = aln_test::lcg_dna(st, 40);
    auto with = [&](std::initializer_list<int> at) {
        std::string c = read;
        for (int p : at) c[p] = std::string("CATG")[std::string("ACGT").find(c[p])];
        return c;
    };
    std::string genome = aln_test::lcg_dna(st, 200);
    const int locus_a = (int)genome.size();
    genome += (tied ? with({20, 25}) : with({20})) + aln_test::lcg_dna(st, 200);
    const int copy1 = (int)genome.size(); genome += with({5}) + aln_test::lcg_dna(st, 200);
    const int copy2 = (int)genome.size(); genome += with({33}) + aln_test::lcg_dna(st, 200);
    const int copy3 = (int)genome.size(); genome += with({8, 30}) + aln_test::lcg_dna(st, 200);
    const std::string prefix = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", genome}}));
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    const std::string vcf = write_vcf(dir + "/s.vcf",
        {row("c1", locus_a + 21, genome[locus_a + 20], std::string(1, read[20]))});
    const std::string fq = write_fq(dir + "/r.fq", {{"r", read}});
    const std::string sam = dir + "/out.sam";
    bwa_tests::StderrCapture quiet;
    // Establish that -R really removes the worse reference loci before the ALT merge.
    const std::string stopped_sam = dir + "/stopped.sam", exhaustive_sam = dir + "/exhaustive.sam";
    REQUIRE(run({"-N", "-R", "1", "-n", "3", "-l", "1024", "-f", stopped_sam, prefix, fq}) == 0);
    REQUIRE(run({"-N", "-n", "3", "-l", "1024", "-f", exhaustive_sam, prefix, fq}) == 0);
    const auto stopped = records(slurp(stopped_sam)), exhaustive = records(slurp(exhaustive_sam));
    REQUIRE(stopped.size() == 1); REQUIRE(exhaustive.size() == 1);
    auto reference_loci = [&](const std::vector<std::string> &record) {
        REQUIRE(record.size() >= 11);
        REQUIRE(record[0] == "r"); REQUIRE(record[1] == "0"); REQUIRE(record[2] == "c1");
        REQUIRE(record[5] == "40M"); REQUIRE(record[9] == read);
        const std::string mm = tag(record, "XM:i:"), xa = tag(record, "XA:Z:");
        REQUIRE(mm.compare(0, 5, "XM:i:") == 0);
        REQUIRE(xa.compare(0, 5, "XA:Z:") == 0);
        std::vector<std::string> loci = {"c1,+" + record[3] + ",40M," + mm.substr(5)};
        std::istringstream entries(xa.substr(5));
        for (std::string entry; std::getline(entries, entry, ';');) loci.push_back(entry);
        std::sort(loci.begin(), loci.end());
        return loci;
    };
    auto ref_hit = [](int pos, int mm) { return "c1,+" + std::to_string(pos + 1) + ",40M," + std::to_string(mm); };
    std::vector<std::string> stopped_loci = {ref_hit(copy1, 1), ref_hit(copy2, 1)};
    if (!tied) stopped_loci.push_back(ref_hit(locus_a, 1));
    std::vector<std::string> exhaustive_loci = {ref_hit(locus_a, tied ? 2 : 1), ref_hit(copy1, 1),
                                               ref_hit(copy2, 1), ref_hit(copy3, 2)};
    std::sort(stopped_loci.begin(), stopped_loci.end());
    std::sort(exhaustive_loci.begin(), exhaustive_loci.end());
    CHECK(reference_loci(stopped[0]) == stopped_loci);
    CHECK(reference_loci(exhaustive[0]) == exhaustive_loci);
    REQUIRE(run({"--known-snvs", vcf, "-N", "-R", "1", "-n", "3", "-l", "1024", "-f", sam, prefix, fq}) == 0);
    const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
    CAPTURE(slurp(sam));
    CHECK(rec[0][1] == "0"); CHECK(rec[0][2] == "c1"); CHECK(rec[0][5] == "40M");
    CHECK(tag(rec[0], "XM:i:") == (tied ? "XM:i:1" : "XM:i:0"));
    CHECK(tag(rec[0], "X0:i:") == (tied ? "X0:i:3" : "X0:i:1"));
    CHECK(tag(rec[0], "X1:i:") == (tied ? "" : "X1:i:3")); // stock omits X1 when X0 exceeds -R
    const int primary = std::stoi(rec[0][3]) - 1;
    CHECK((primary == locus_a || (tied && (primary == copy1 || primary == copy2))));
    const std::string xa = tag(rec[0], "XA:Z:");
    REQUIRE(xa.compare(0, 5, "XA:Z:") == 0);
    std::vector<std::string> alternatives, expected;
    std::istringstream entries(xa.substr(5));
    for (std::string entry; std::getline(entries, entry, ';');) alternatives.push_back(entry);
    for (const auto &locus : {std::make_pair(locus_a, tied ? 2 : 1), std::make_pair(copy1, 1),
                              std::make_pair(copy2, 1), std::make_pair(copy3, 2)})
        if (locus.first != primary)
            expected.push_back("c1,+" + std::to_string(locus.first + 1) + ",40M," + std::to_string(locus.second));
    std::sort(alternatives.begin(), alternatives.end());
    std::sort(expected.begin(), expected.end());
    CHECK(alternatives == expected);
}

namespace {
// An exhaustive search's options from the user's (-N and no -R stop): the reference that cut
// searches (a plain search with the user's cuts, the --meth ALT-window generator) are compared with.
bwa_aln::gap_opt_t exhaustive_opt(const bwa_aln::gap_opt_t &opt)
{
    bwa_aln::gap_opt_t exhaustive = opt;
    exhaustive.mode |= BWA_MODE_NONSTOP;
    exhaustive.max_top2 = INT_MAX;
    return exhaustive;
}
} // namespace

TEST_CASE("aln_known_snvs: a tied ALT ceiling invalidates the original -R stop"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"ks_tied_r_ceiling"};
    bwa_tests::StderrCapture quiet;
    uint32_t state = 17013;
    const std::string read = aln_test::lcg_dna(state, 100);
    const char deleted = other(read[49], read[50]);
    auto mismatches = [&](std::initializer_list<int> positions) {
        std::string sequence = read;
        for (int p : positions) sequence[p] = other(read[p]);
        return sequence;
    };
    // Default costs: both five-mismatch copies and the ALT's two-base deletion cost 15.
    // Only the ALT has two differences, so its cap of three removes both genomic best loci.
    std::string genome = aln_test::lcg_dna(state, 200);
    const int copy1 = (int)genome.size();
    genome += mismatches({10, 25, 45, 70, 90}) + aln_test::lcg_dna(state, 200);
    const int copy2 = (int)genome.size();
    genome += mismatches({10, 25, 45, 70, 90}) + aln_test::lcg_dna(state, 200);
    std::string alt_reference = mismatches({20});
    alt_reference.insert(50, 2, deleted);
    const int alt_locus = (int)genome.size();
    genome += alt_reference + aln_test::lcg_dna(state, 200);
    std::string competitor = mismatches({25, 75});
    competitor.insert(50, 1, deleted);
    const int worse_locus = (int)genome.size();
    genome += competitor + aln_test::lcg_dna(state, 200);
    const std::string prefix = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", genome}}));
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    const std::string fq = write_fq(tmp.path() + "/r.fq", {{"r", read}});
    const std::string vcf = write_vcf(tmp.path() + "/s.vcf",
        {row("c1", alt_locus + 21, alt_reference[20], std::string(1, read[20]))});
    FMI_search fmi(prefix.c_str()); fmi.load_index(true, 1, false);
    std::unique_ptr<ba::bwt_t, decltype(&ba::bwt_destroy)> bwt(ba::bwt_from_fmi(&fmi), &ba::bwt_destroy);
    std::unique_ptr<ba::gap_opt_t, decltype(&free)> opt(ba::gap_init_opt(), &free);
    opt->fnr = -1; opt->max_diff = 6; opt->seed_len = 1024; opt->max_top2 = 1;
    REQUIRE(opt->s_mm == 3); REQUIRE(opt->s_gapo == 11); REQUIRE(opt->s_gape == 4);
    REQUIRE((opt->mode & BWA_MODE_GAPE) != 0); REQUIRE(ba::ks_fits_window(100, opt.get()));
    auto free_read = [](ba::bwa_seq_t *s) { ba::bwa_free_read_seq(1, s); };
    auto search = [&](const ba::bwt_t *index, const ba::gap_opt_t &options) {
        auto *input = ba::bwa_seq_open(fq.c_str()); REQUIRE(input != nullptr);
        int n = 0;
        auto *s = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
        ba::bwa_seq_close(input); REQUIRE(n == 1); REQUIRE(s != nullptr);
        std::unique_ptr<ba::bwa_seq_t, decltype(free_read)> owned(s, free_read);
        REQUIRE(ba::aln_search_batch(index, 1, s, &options, 1) == 0);
        REQUIRE_FALSE(s->search_incomplete);
        return owned;
    };
    using SearchHit = std::tuple<int64_t, int, int, int, int, int, int, int>;
    auto expand = [&](const ba::bwa_seq_t *s) {
        std::set<SearchHit> hits;
        for (int k = 0; k < s->n_aln; ++k) {
            const auto &h = s->aln[k];
            const int span = s->len + (int)h.n_del - (int)h.n_ins;
            for (ba::bwtint_t r = h.k; r <= h.l; ++r) {
                int strand = -1;
                const auto pos = ba::bwa_sa2pos(fmi.idx->bns, bwt.get(), r, span, &strand);
                if (pos == (ba::bwtint_t)-1) continue;
                hits.emplace((int64_t)pos, strand, (int)h.score, (int)h.n_mm, (int)h.n_gapo,
                             (int)h.n_gape, (int)h.n_del, (int)h.n_ins);
            }
        }
        return hits;
    };
    auto original = search(bwt.get(), *opt);
    REQUIRE((bool)original->top2b);
    const std::set<SearchHit> original_expected = {
        SearchHit{copy1, 0, 15, 5, 0, 0, 0, 0}, SearchHit{copy2, 0, 15, 5, 0, 0, 0, 0}};
    REQUIRE(expand(original.get()) == original_expected);
    const SearchHit worse{worse_locus, 0, 17, 2, 1, 0, 1, 0};
    REQUIRE(expand(original.get()).count(worse) == 0);
    // An adequate-discovery positive control proves the missing locus is reachable, with
    // score 17 <= 15 + M and three differences, independently of any merge implementation.
    const ba::gap_opt_t discovery = exhaustive_opt(*opt);
    auto exhaustive = search(bwt.get(), discovery);
    REQUIRE_FALSE((bool)exhaustive->top2b);
    const auto discovered = expand(exhaustive.get());
    REQUIRE(discovered.count(worse) == 1);
    REQUIRE(discovered.count(SearchHit{alt_locus, 0, 18, 1, 1, 1, 2, 0}) == 1);
    ba::ks_sites_t sites;
    REQUIRE(ba::ks_load(vcf.c_str(), fmi.idx->bns, fmi.idx->pac, &sites) == 0);
    REQUIRE(sites.by_contig.size() == 1); REQUIRE(sites.by_contig[0].size() == 1);
    ba::ks_windows_t windows;
    REQUIRE(ba::ks_windows_build(&sites, fmi.idx->bns, fmi.idx->pac, 1, 0, &windows) == 0);
    auto window = search(windows.bwt, discovery);
    bool legal_alt = false;
    for (int k = 0; k < window->n_aln; ++k) {
        const auto &h = window->aln[k];
        if (h.score != 15 || h.n_mm != 0 || h.n_gapo != 1 || h.n_gape != 1 || h.n_del != 2 || h.n_ins != 0)
            continue;
        for (ba::bwtint_t r = h.k; r <= h.l; ++r) {
            int strand = -1;
            const auto pos = ba::bwa_sa2pos(windows.bns, windows.bwt, r, 102, &strand);
            if (pos == (ba::bwtint_t)-1) continue;
            const int wid = bns_pos2rid(windows.bns, (int64_t)pos);
            REQUIRE(wid >= 0); REQUIRE(wid < (int)windows.win.size());
            const auto &w = windows.win[wid];
            const int64_t off = (int64_t)pos - windows.bns->anns[wid].offset;
            const int64_t start = w.beg + off;
            legal_alt |= strand == 0 && w.rid == 0 && start == alt_locus && off >= 0 &&
                         off + 102 <= w.len && start <= w.site_pos && w.site_pos < start + 102;
        }
    }
    REQUIRE(legal_alt);
    const int final_cap = std::min(opt->max_diff, 0 + 1 + 1 + 1);
    REQUIRE(final_cap == 3);
    for (int k = 0; k < original->n_aln; ++k) {
        const auto &h = original->aln[k];
        REQUIRE((int)h.n_mm + (int)h.n_gapo + (int)h.n_gape > final_cap);
    }
    // This tie does not trigger the earlier metadata-only recovery guard. Every original row
    // fails cap 3, so only a prohibited recovery search would dereference the null main index.
    REQUIRE_FALSE(ba::ks_cuts_too_tight(opt.get(), 6, original->aln, original->n_aln,
                                       original->top2b, 15, final_cap, ba::KS_MAIN_SEARCH));
    // Raw search has no alternative-hit records to deep-copy. Preserve their empty state too.
    REQUIRE(original->multi == nullptr);
    REQUIRE(original->n_multi == 0);
    const ba::bwa_seq_t before = *original;
    const int stopped_status = bwa_tests::run_in_child([&] {
        int64_t stopped_site = -1;
        std::vector<ba::pe_hit_t> stopped_hits;
        const auto outcome = ba::ks_override(&windows, fmi.idx->bns, nullptr, opt.get(), 10,
            original.get(), window->aln, window->n_aln, false, &stopped_site, &stopped_hits, true);
        const bool stock_selection_unchanged = original->pos == before.pos && original->strand == before.strand &&
            original->type == before.type && original->c1 == before.c1 && original->c2 == before.c2 &&
            original->score == before.score && original->n_mm == before.n_mm &&
            original->n_gapo == before.n_gapo && original->n_gape == before.n_gape &&
            original->ref_shift == before.ref_shift && original->seQ == before.seQ &&
            original->multi == before.multi && original->n_multi == before.n_multi &&
            original->mapQ == before.mapQ && original->aln == before.aln && original->n_aln == before.n_aln &&
            original->top2b == before.top2b && original->seq == before.seq && original->qual == before.qual;
        _exit(outcome == ba::KS_INCOMPLETE && stopped_site == -1 && stopped_hits.empty() && stock_selection_unchanged ? 0 : 1);
    });
    REQUIRE(WIFEXITED(stopped_status));
    CHECK(WEXITSTATUS(stopped_status) == 0);
    ba::bwase_initialize();
    int64_t selected = -1;
    std::vector<ba::pe_hit_t> kept;
    REQUIRE(ba::ks_override(&windows, fmi.idx->bns, bwt.get(), opt.get(), 10, original.get(),
        window->aln, window->n_aln, false, &selected, &kept) == ba::KS_CREDITED);
    const int64_t expected_site = ba::aln_site_key(alt_locus + 20, (int)std::string("ACGT").find(read[20]));
    CHECK(selected == expected_site);
    using KeptHit = std::tuple<int64_t, int, int, int, int, int, int, uint64_t>;
    std::set<KeptHit> actual_kept;
    for (const auto &h : kept)
        actual_kept.emplace(h.pos, h.strand, h.score, h.n_mm, h.n_gapo, h.n_gape, h.ref_shift, h.alt_site_plus1);
    const std::set<KeptHit> expected_kept = {
        KeptHit{alt_locus, 0, 15, 0, 1, 1, 2, (uint64_t)(expected_site + 1)},
        KeptHit{worse_locus, 0, 17, 2, 1, 0, 1, 0}};
    CHECK(actual_kept == expected_kept);
    CHECK(kept.size() == 2); CHECK((int)original->c1 == 1); CHECK((int)original->c2 == 1);
    CHECK((int)original->mapQ == 23);
    const std::string sam = tmp.path() + "/out.sam";
    REQUIRE(run({"-t", "1", "-n", "6", "-l", "1024", "-R", "1", "--known-snvs", vcf,
                 "-f", sam, prefix, fq}) == 0);
    const auto output = records(slurp(sam));
    REQUIRE(output.size() == 1); REQUIRE(output[0].size() >= 11);
    const auto &record = output[0];
    CHECK(record[0] == "r"); CHECK(record[1] == "0"); CHECK(record[2] == "c1");
    CHECK(record[3] == std::to_string(alt_locus + 1)); CHECK(record[4] == "23"); CHECK(record[5] == "50M2D50M");
    CHECK(record[6] == "*"); CHECK(record[7] == "0"); CHECK(record[8] == "0");
    CHECK(record[9] == read); CHECK(record[10] == std::string(100, 'I'));
    CHECK(tag(record, "X0:i:") == "X0:i:1"); CHECK(tag(record, "X1:i:") == "X1:i:1");
    CHECK(tag(record, "XM:i:") == "XM:i:0"); CHECK(tag(record, "NM:i:") == "NM:i:3");
    CHECK(tag(record, "MD:Z:") == "MD:Z:20" + std::string(1, alt_reference[20]) + "29^" + std::string(2, deleted) + "50");
    CHECK(tag(record, "XA:Z:") == "XA:Z:c1,+" + std::to_string(worse_locus + 1) + ",50M1D50M,3;");
    ba::ks_windows_free(&windows);
}

TEST_CASE("aln_known_snvs: the final ceiling selects an eligible same-start ALT row"
          * doctest::test_suite("unit/aln_known_snvs")) {
    uint32_t st = 17013;
    std::string head = aln_test::lcg_dna(st, 40); head[39] = 'A';
    const std::string read = head + std::string(20, 'T') + std::string(20, 'A') + std::string(20, 'C');
    auto change = [&](char base) { return std::string("CATG")[std::string("ACGT").find(base)]; };
    std::string physical = head; physical[20] = change(read[20]);
    physical += 'G' + read.substr(40);
    std::string original = physical; original[10] = change(read[10]);
    char deletion = 'A';
    for (char base : std::string("ACGT"))
        if (base != read[19] && base != read[20]) { deletion = base; break; }
    const std::string off = read.substr(0, 20) + deletion + read.substr(20);
    // Independent counts: the physical ALT's ungapped row has four mismatches (cost12),
    // while 40M1D60M has one mismatch and one gap (cost14, two differences).
    int ungapped_mm = 0, gapped_mm = 0;
    for (size_t q = 0; q < read.size(); ++q) {
        ungapped_mm += read[q] != physical[q];
        gapped_mm += read[q] != physical[q < 40 ? q : q + 1];
    }
    REQUIRE(ungapped_mm == 4); REQUIRE(gapped_mm == 1);
    bwa_tests::TempDir tmp{"ks_eligible_row"}; const std::string dir = tmp.path();
    const std::string prefix = tmp.unique_file();
    std::string off_ref = aln_test::lcg_dna(st, 200); off_ref += off;
    off_ref += aln_test::lcg_dna(st, 200);
    std::string site_ref = aln_test::lcg_dna(st, 200); site_ref += original;
    site_ref += aln_test::lcg_dna(st, 200);
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", off_ref}, {"c2", site_ref}}));
    build_meth_index(prefix);
    const std::string fq = write_fq(dir + "/r.fq", {{"r", read}});
    const std::string vcf = write_vcf(dir + "/s.vcf",
        {row("c2", 211, original[10], std::string(1, read[10]))});
    for (int max_diff : {2, 4}) {
        CAPTURE(max_diff);
        const std::string sam = dir + "/n" + std::to_string(max_diff) + ".sam";
        bwa_tests::StderrCapture quiet;
        const int rc = run({"--meth=5base", "--meth-scoring", "genomic", "--meth-mapq", "scoring",
            "--known-snvs", vcf, "-n", std::to_string(max_diff), "-o", "1", "-M", "3", "-O", "11",
            "-E", "4", "-l", "1024", "-f", sam, prefix, fq});
        CAPTURE(quiet.text()); REQUIRE(rc == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
        const auto &got = rec[0]; CAPTURE(slurp(sam));
        // The off-site one-gap best costs11 and sets ceiling2. n4 must not first store
        // cost12/diff4, discard cost14/diff2, then lose the site locus at that ceiling.
        REQUIRE(got[1] == "0"); REQUIRE(got[2] == "c1"); REQUIRE(got[3] == "201");
        CHECK(got[5] == "20M1D80M"); CHECK(got[4] == "23");
        CHECK(tag(got, "NM:i:") == "NM:i:1");
        CHECK(tag(got, "MD:Z:") == "MD:Z:20^" + std::string(1, deletion) + "80");
        CHECK(tag(got, "X0:i:") == "X0:i:1"); CHECK(tag(got, "X1:i:") == "X1:i:1");
        CHECK(tag(got, "XA:Z:") == "XA:Z:c2,+201,40M1D60M,3;");
    }
    namespace ba = bwa_aln;
    FMI_search fmi((prefix + ".meth").c_str()); fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, prefix.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t sites; ba::ks_windows_t windows;
    REQUIRE(ba::ks_load(vcf.c_str(), mr.bns, mr.pac, &sites) == 0);
    REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
    mr.known_snvs = &sites;
    auto *gap = ba::gap_init_opt(); gap->fnr = -1; gap->max_diff = 4;
    gap->max_gapo = 1; gap->seed_len = 1024;
    auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    ba::bwa_seq_close(input); REQUIRE(n == 1);
    const int64_t off_rb = mr.bns->anns[0].offset + 200;
    const int64_t site_rb = mr.bns->anns[1].offset + 200;
    const std::vector<uint32_t> wanted = {40u << 4, (1u << 4) | 2u, 60u << 4};
    for (int mapq : {MEM_METH_MAPQ_SCORING, MEM_METH_MAPQ_CONVERSION_BLIND}) {
        CAPTURE(mapq);
        ba::aln_meth_opt_t mo; mo.m.meth_mode = 1;
        mo.m.meth_scoring = MEM_METH_SCORING_GENOMIC; mo.m.meth_mapq = mapq;
        ba::aln_meth_opt_finish(&mo);
        ba::aln_meth_read_t generated;
        ba::aln_meth_search_batch(windows.bwt, windows.mref, &mo, 1, reads, gap, 1, 1, 0,
                                  1, 1000, nullptr, &generated);
        ba::aln_meth_extra_t extra;
        ba::ks_meth_candidates(&windows, mr.bns, generated, &extra);
        const auto gapped = std::find_if(extra.rows.begin(), extra.rows.end(), [&](const ba::aln_meth_candidate_t &c) {
            return !c.blind && c.rid == 1 && c.strand == 0 && c.rb == site_rb && c.cig == wanted;
        });
        REQUIRE(gapped != extra.rows.end());
        CHECK(gapped->re == site_rb + 101);
        const auto batch_fq = write_fq(dir + "/arena-genomic.fq",
            {{"a", read}, {"b", read}, {"c", read}, {"d", read}});
        auto *batch_input = ba::bwa_seq_open(batch_fq.c_str()); int batch_n = 0;
        auto *batch_reads = ba::bwa_read_seq(batch_input, 4, &batch_n, BWA_MODE_COMPREAD, 0);
        ba::bwa_seq_close(batch_input); REQUIRE(batch_n == 4);
        ba::aln_opt_t batch_opt; ba::aln_opt_init(&batch_opt);
        batch_opt.gap = *gap; batch_opt.gap.n_threads = 1; batch_opt.meth = &mo;
        batch_opt.meth_ref = &mr; batch_opt.ks_windows = &windows;
        ba::aln_meth_window_batch_t batch; ba::aln_dup_state_t batch_dup;
        CHECK(ba::ks_meth_window_search(&batch_opt, batch_n, batch_reads, 1, 53, &batch_dup, &batch) == 3);
        REQUIRE(!batch.windows[0].genomic_rows.empty());
        check_window_storage(batch_opt, batch_reads, 53, {0, 0, 0, 0}, batch);
        ba::bwa_free_read_seq(batch_n, batch_reads);
        // Generator copies must carry alternatives as genomic paths, not just blind-only rows.
        ba::aln_meth_read_t copy;
        ba::aln_meth_copy_dup(&copy, &generated, 17, 1, 3);
        ba::aln_meth_extra_t copied;
        ba::ks_meth_candidates(&windows, mr.bns, copy, &copied);
        REQUIRE(copied.rows.size() == extra.rows.size());
        CHECK(copied.horizon == extra.horizon); CHECK(copied.flags == extra.flags);
        CHECK(copied.blind_partial == extra.blind_partial);
        for (size_t i = 0; i < copied.rows.size(); ++i) {
            const auto &a = copied.rows[i], &b = extra.rows[i];
            CHECK(std::make_tuple(a.rid, a.strand, a.hyp, a.rb, a.re, a.blind, a.cig) ==
                  std::make_tuple(b.rid, b.strand, b.hyp, b.rb, b.re, b.blind, b.cig));
        }
        const ba::aln_meth_candidate_t best{0, 0, 1, off_rb, off_rb + 101,
            {20u << 4, (1u << 4) | 2u, 80u << 4}, false};
        ba::aln_meth_group_t group; group.ref = &mr; group.mo = &mo; group.opt = gap;
        group.keep_strata = 1;
        ba::aln_meth_slot_t slot; slot.grp = &group;
        for (bool reverse : {false, true}) for (bool best_first : {false, true}) {
            CAPTURE(reverse); CAPTURE(best_first);
            ba::aln_meth_extra_t ordered = extra;
            if (reverse) std::reverse(ordered.rows.begin(), ordered.rows.end());
            ordered.rows.insert(best_first ? ordered.rows.begin() : ordered.rows.end(), best);
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_start(&slot, reads, &result, 0, 4, 0); slot.extra = &ordered;
            ba::aln_meth_slot_finish(&slot);
            REQUIRE(result.flags == 0); CHECK(result.audit == 0);
            CHECK(result.c1 == 1); CHECK(result.c2 == 1); REQUIRE(result.hits.size() == 2);
            const auto hit = std::find_if(result.hits.begin(), result.hits.end(),
                                          [](const ba::aln_meth_hit_t &h) { return h.rid == 1; });
            REQUIRE(hit != result.hits.end());
            CHECK(hit->pos == (bwtint_t)site_rb); CHECK(hit->span == 101); CHECK(hit->cost == 14);
            CHECK(hit->strand == 0); CHECK(hit->hyp == 1); CHECK(hit->alt == 1);
            CHECK(hit->n_mm == 1); CHECK(hit->n_gapo == 1); CHECK(hit->n_gape == 0);
            CHECK(hit->n_conv == 0); CHECK(hit->n_mirror == 0);
            const auto *cigar = ba::aln_meth_hit_cigar(result, *hit);
            CHECK(std::vector<uint32_t>(cigar, cigar + hit->n_cig) == wanted);
            CHECK(result.genomic_rows.empty()); // main finish releases search-only alternatives
        }
        // A fresh slot use with no candidates must not inherit rows or accounting.
        ba::aln_meth_extra_t empty;
        ba::aln_meth_read_t reset;
        ba::aln_meth_slot_start(&slot, reads, &reset, 0, 4, 0); slot.extra = &empty;
        ba::aln_meth_slot_finish(&slot);
        CHECK(reset.hits.empty()); CHECK(reset.genomic_rows.empty()); CHECK(slot.genomic_bytes == 0);
        // Exhaustion is incomplete, never a silently truncated eligible-locus set.
        ba::aln_meth_extra_t bounded = extra; bounded.rows.insert(bounded.rows.begin(), best);
        ba::aln_meth_read_t limited;
        ba::aln_meth_slot_start(&slot, reads, &limited, 0, 4, 0); slot.extra = &bounded;
        slot.genomic_bytes = 64ULL << 20;
        ba::aln_meth_slot_finish(&slot);
        CHECK((limited.flags & ba::ALN_METH_BIND_CIGAR) != 0);
        // Without known sites, the new genomic side table must stay inactive.
        mr.known_snvs = nullptr;
        ba::aln_meth_read_t ordinary;
        ba::aln_meth_slot_start(&slot, reads, &ordinary, 0, 4, 0); slot.extra = &bounded;
        ba::aln_meth_slot_finish(&slot);
        CHECK(slot.genomic_bytes == 0); CHECK(ordinary.genomic_rows.empty());
        REQUIRE(ordinary.hits.size() == 1); CHECK(ordinary.hits[0].rid == 0);
        mr.known_snvs = &sites;
    }
    ba::bwa_free_read_seq(1, reads); free(gap);
    ba::ks_windows_free(&windows); ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_known_snvs: reruns retain deletions within the original discovery budget"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bool recover = false;
    SUBCASE("qualifying original deletion survives") {}
    SUBCASE("a longer deletion must be recovered by the rerun") { recover = true; }
    uint32_t st = 17013;
    const std::string read = aln_test::lcg_dna(st, 100);
    char gap_base = 'A';
    for (char base : std::string("ACGT"))
        if (base != read[49] && base != read[50]) { gap_base = base; break; }
    std::string genome = aln_test::lcg_dna(st, 200);
    const int deletion = (int)genome.size();
    genome += read.substr(0, 50) + std::string(4, gap_base) + read.substr(50);
    genome += aln_test::lcg_dna(st, 200);
    const int recovered = (int)genome.size();
    if (recover) {
        genome += read.substr(0, 50) + std::string(6, gap_base) + read.substr(50);
        genome += aln_test::lcg_dna(st, 200);
    }
    const int alt_locus = (int)genome.size();
    std::string mismatch = read;
    for (int p : {20, 45, 75})
        mismatch[p] = std::string("CATG")[std::string("ACGT").find(read[p])];
    genome += mismatch + aln_test::lcg_dna(st, 200);
    bwa_tests::TempDir tmp{"ks_rerun_deletion"};
    const std::string dir = tmp.path(), prefix = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", genome}}));
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    const std::string fq = write_fq(dir + "/r.fq", {{"r", read}});
    const std::string vcf = write_vcf(dir + "/s.vcf",
        {row("c1", alt_locus + 46, mismatch[45], std::string(1, read[45]))});
    auto align = [&](bool credited, int max_del_occ, const std::string &name) {
        const std::string sam = dir + "/" + name + ".sam";
        std::vector<std::string> args = {"-n", recover ? "6" : "5", "-o", "1", "-e", recover ? "5" : "4", "-d",
            std::to_string(max_del_occ), "-M", "3", "-O", "4", "-E", "1", "-l", "1024", "-f", sam};
        if (credited) args.insert(args.end(), {"--known-snvs", vcf});
        args.insert(args.end(), {prefix, fq});
        bwa_tests::StderrCapture quiet;
        const int rc = run(args);
        CAPTURE(quiet.text()); REQUIRE(rc == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
        return rec[0];
    };
    // Four deleted bases cost 4 + 3*1 = 7, but count as one difference under explicit -e.
    // Establish the original search discovers that row before its first-hit ceiling tightens.
    const auto original = align(false, 0, "original");
    REQUIRE(original[1] == "0"); REQUIRE(original[2] == "c1");
    REQUIRE(original[3] == std::to_string(deletion + 1)); REQUIRE(original[5] == "50M4D50M");
    if (recover) {
        // Prove the original intervals themselves lack the six-base deletion: unioning those
        // intervals cannot satisfy this subcase if the rerun's discovery budget shrinks again.
        namespace ba = bwa_aln;
        FMI_search fmi(prefix.c_str()); fmi.load_index(true, 1, false);
        auto *bwt = ba::bwt_from_fmi(&fmi);
        auto *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 6; opt->max_gapo = 1;
        opt->max_gape = 5; opt->mode &= ~BWA_MODE_GAPE; opt->max_del_occ = 0;
        opt->s_mm = 3; opt->s_gapo = 4; opt->s_gape = 1; opt->seed_len = 1024;
        auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
        auto *seqs = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
        ba::bwa_seq_close(input); REQUIRE(n == 1);
        REQUIRE(ba::aln_search_batch(bwt, 1, seqs, opt, 1) == 0);
        bool saw_original = false, saw_recovered = false;
        for (int k = 0; k < seqs[0].n_aln; ++k) {
            const auto &h = seqs[0].aln[k];
            const int span = seqs[0].len + (int)h.n_del - (int)h.n_ins;
            for (ba::bwtint_t r = h.k; r <= h.l; ++r) {
                int strand;
                const auto pos = ba::bwa_sa2pos(fmi.idx->bns, bwt, r, span, &strand);
                saw_original |= strand == 0 && pos == (ba::bwtint_t)deletion && h.n_del == 4;
                saw_recovered |= strand == 0 && pos == (ba::bwtint_t)recovered && h.n_del == 6;
            }
        }
        REQUIRE(saw_original); REQUIRE_FALSE(saw_recovered);
        ba::bwa_free_read_seq(1, seqs); ba::bwt_destroy(bwt); free(opt);
    }
    for (int max_del_occ : {0, 10}) {
        CAPTURE(max_del_occ);
        const auto got = align(true, max_del_occ, "credited." + std::to_string(max_del_occ));
        CAPTURE(got[3]); CAPTURE(tag(got, "XA:Z:"));
        CHECK(got[1] == "0"); CHECK(got[2] == "c1");
        CHECK(got[3] == std::to_string(alt_locus + 1)); CHECK(got[5] == "100M");
        CHECK(tag(got, "XM:i:") == "XM:i:2");
        CHECK(tag(got, "X0:i:") == "X0:i:1");
        CHECK(tag(got, "X1:i:") == (recover ? "X1:i:2" : "X1:i:1"));
        std::string expected_xa = "XA:Z:c1,+" + std::to_string(deletion + 1) + ",50M4D50M,4;";
        if (recover) expected_xa += "c1,+" + std::to_string(recovered + 1) + ",50M6D50M,6;";
        CHECK(tag(got, "XA:Z:") == expected_xa);
    }
}

namespace {

// The ALT-window deletion cases: R, a random 100-base read (seed 31337), and a genome built from
// segments derived from R, each followed by 400 random bases. Each case gets its own scratch
// directory and index.
struct KsDeletionGenome {
    uint32_t st = 31337;
    std::string read, genome;
    char gap_base = 'A'; // the deleted bases: neither R's base 49 nor 50, so a deletion's place is unique
    bwa_tests::TempDir tmp;
    std::string dir, prefix, fq;

    explicit KsDeletionGenome(const char *name) : tmp{name}, dir(tmp.path())
    {
        read = aln_test::lcg_dna(st, 100);
        for (char base : std::string("ACGT"))
            if (base != read[49] && base != read[50]) { gap_base = base; break; }
        genome = aln_test::lcg_dna(st, 400);
    }
    // R with a mismatch at each read base in `at`.
    std::string with(std::initializer_list<int> at) const
    {
        std::string c = read;
        for (int q : at) c[q] = std::string("CATG")[std::string("ACGT").find(c[q])];
        return c;
    }
    // Appends seg and 400 random bases; returns seg's 0-based start.
    int add(const std::string &seg)
    {
        const int at = (int)genome.size();
        genome += seg + aln_test::lcg_dna(st, 400);
        return at;
    }
    // Appends seg (a variant of R) with n_del bases deleted from the read after its base 50
    // (50M<n_del>D50M on the forward strand); returns its start.
    int add_deletion(const std::string &seg, int n_del)
    {
        return add(seg.substr(0, 50) + std::string(n_del, gap_base) + seg.substr(50));
    }
    // The genome position of read base q in a segment add_deletion placed at `at`.
    static int deletion_pos(int at, int q, int n_del) { return at + q + (q >= 50 ? n_del : 0); }
    // A VCF row at genome position pos whose ALT is any base but the reference's.
    std::string site(int pos) const
    {
        return row("c1", pos + 1, genome[pos], std::string(1, std::string("CATG")[std::string("ACGT").find(genome[pos])]));
    }
    // A VCF row at genome position pos whose ALT is `alt`.
    std::string site(int pos, char alt) const { return row("c1", pos + 1, genome[pos], std::string(1, alt)); }
    // Writes the genome and R and builds the index; call after the last add.
    void build()
    {
        prefix = tmp.unique_file();
        REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", genome}}));
        REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
        fq = write_fq(dir + "/r.fq", {{"r", read}});
    }
    // Aligns R with `args` (plus --known-snvs vcf unless vcf is empty) into <name>.sam; returns its
    // one record, and the run's stderr in *err if err is not null.
    std::vector<std::string> align(std::vector<std::string> args, const std::string &vcf, const std::string &name,
                                   std::string *err = nullptr) const
    {
        const std::string sam = dir + "/" + name + ".sam";
        args.insert(args.end(), {"-f", sam});
        if (!vcf.empty()) args.insert(args.end(), {"--known-snvs", vcf});
        args.insert(args.end(), {prefix, fq});
        bwa_tests::StderrCapture quiet;
        const int rc = run(args);
        CAPTURE(quiet.text()); REQUIRE(rc == 0);
        if (err) *err = quiet.text();
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
        return rec[0];
    }
};

} // namespace

TEST_CASE("aln_known_snvs: an ALT-window search run again keeps deletions within the original discovery budget"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // Under explicit -e a gap extension is not a difference, but stock's deletion extension still
    // stops at the search's difference budget, so a second search with the merged ceiling as its
    // budget could not find a longer deletion the merge retains. With -M 3 -O 4 -E 1:
    // P: R with two mismatches (6, two differences), the read's best: merged ceiling 3, score cut 9.
    //    Two sites just before it put it in two ALT windows with the reference bases (rows that
    //    miss their sites).
    // W: R with three mismatches (9, three differences), one site just before it.
    // D: R with six deleted bases and, at a site, a mismatch whose ALT is R's base: 4 + 5 = 9 with
    //    the ALT (one difference), 12 on the reference, past the main search's score cut, so only
    //    the window index proposes it. Extending its deletion to six bases needs a budget of 6.
    // Under -R 1 the window search stops on -R after P's two window rows (W ends it: D needs more
    // than its three-difference ceiling), before D; a window -R stop within the merged best + M
    // runs it again, and with the read's -n (6) it finds D. With the merged ceiling (3) as its
    // budget it would reach only three deleted bases.
    KsDeletionGenome g("ks_window_rerun_deletion");
    const int p = g.add(g.with({20, 70}));
    const int w = g.add(g.with({10, 40, 85}));
    const int d = g.add_deletion(g.with({75}), 6);
    const int d_site = KsDeletionGenome::deletion_pos(d, 75, 6);
    REQUIRE(g.genome[d_site] == g.with({75})[75]);
    g.build();
    const std::string vcf = write_vcf(g.dir + "/s.vcf",
        {g.site(p - 30), g.site(p - 20), g.site(w - 30), g.site(d_site, g.read[75])});
    const std::vector<std::string> opts = {"-n", "6", "-o", "1", "-e", "5", "-d", "0", "-M", "3", "-O", "4",
        "-E", "1", "-l", "1024", "-R", "1"};
    const std::string w_xa = "c1,+" + std::to_string(w + 1) + ",100M,", d_xa = "c1,+" + std::to_string(d + 1) + ",50M6D50M,";
    // Stock: P, with W its only competitor.
    const auto stock = g.align(opts, "", "stock");
    REQUIRE(stock[3] == std::to_string(p + 1)); REQUIRE(stock[5] == "100M");
    REQUIRE(tag(stock, "X0:i:") == "X0:i:1"); REQUIRE(tag(stock, "X1:i:") == "X1:i:1");
    REQUIRE(stock[4] == "23"); // stock bwa_approx_mapQ: a unique best and one competitor (c2 = 1)
    REQUIRE(tag(stock, "XA:Z:") == "XA:Z:" + w_xa + "3;"); // W and its three mismatches
    // Credited: D (with its ALT) is a second competitor at W's cost. The complete record is
    // stock's with D added: X1:i:2, MAPQ 20 (bwa_approx_mapQ with c2 = 2) and D's XA entry with
    // its reference edit distance (six deleted bases and the site's mismatch).
    const auto got = g.align(opts, vcf, "credited");
    CAPTURE(tag(got, "XA:Z:"));
    CHECK(got[1] == "0"); CHECK(got[3] == std::to_string(p + 1)); CHECK(got[5] == "100M");
    CHECK(tag(got, "X0:i:") == "X0:i:1");
    CHECK(tag(got, "X1:i:") == "X1:i:2");
    CHECK(got[4] == "20");
    CHECK(tag(got, "XA:Z:") == "XA:Z:" + w_xa + "3;" + d_xa + "7;");
    std::vector<std::string> want = stock;
    want[4] = "20";
    set_tag(want, "X1:i:2");
    set_tag(want, "XA:Z:" + w_xa + "3;" + d_xa + "7;");
    CHECK(got == want);
}

TEST_CASE("aln_known_snvs: the first ALT-window search keeps deletions within the original discovery budget"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // Under positive -e a gap extension is not a difference, but stock's deletion extension stops
    // at the search's difference budget, which its first hit tightens to the top-2 ceiling. A
    // window search that took that bound would lose a longer deletion the merge retains, with cuts
    // that look wide enough (the merged ceiling is its own), so nothing would run it again. With
    // -M 3 -O 4 -E 1:
    // P: R with two mismatches (6, two differences), the read's best on both indexes: ceiling 3,
    //    score cut 9. A site just before it puts it in an ALT window with the reference bases (a
    //    row that misses its site), so it is the window search's first hit.
    // D: R with six deleted bases and, at a site, a mismatch whose ALT is R's base: 4 + 5 = 9 with
    //    the ALT (one difference), 12 on the reference, past the main search's score cut, so only
    //    the window index proposes it. Extending its deletion to six bases needs a budget of 6
    //    (the read's -n); with P's ceiling (3) as the bound it reaches only three.
    // No -R stop, no cross-window row and a merged ceiling equal to the window search's own: the
    // window search is not run again, so its first pass must find D.
    // Stock applies the bound only to a deletion whose partial match has at least -d occurrences:
    // any (-d 0), or under the default -d 10 a locus that ten or more windows hold, as the windows
    // of nearby sites do (twelve more sites just before D, whose windows hold D with the reference
    // base at its site; the search reaches the deletion before D's site).
    bool dense = false;
    SUBCASE("-d 0: every deletion extension is bounded") {}
    SUBCASE("default -d: a locus in ten or more overlapping windows") { dense = true; }
    KsDeletionGenome g("ks_window_first_deletion");
    const int p = g.add(g.with({20, 70}));
    const int site_base = 75; // the search reaches the deletion first: every window still holds its partial match
    const int d = g.add_deletion(g.with({site_base}), 6);
    const int d_site = KsDeletionGenome::deletion_pos(d, site_base, 6);
    REQUIRE(g.genome[d_site] == g.with({site_base})[site_base]);
    g.build();
    std::vector<std::string> rows = {g.site(p - 30)};
    if (dense)
        for (int q = d - 14; q < d - 2; ++q) rows.push_back(g.site(q));
    rows.push_back(g.site(d_site, g.read[site_base]));
    const std::string vcf = write_vcf(g.dir + "/s.vcf", rows);
    auto align = [&](bool credited, bool positive_e, const std::string &name) {
        std::vector<std::string> args = {"-n", "6", "-o", "1", "-M", "3", "-O", "4", "-E", "1", "-l", "1024"};
        if (!dense) args.insert(args.end(), {"-d", "0"});
        if (positive_e) args.insert(args.end(), {"-e", "5"});
        return g.align(args, credited ? vcf : "", name);
    };
    const std::string d_xa = "c1,+" + std::to_string(d + 1) + ",50M6D50M,";
    // Stock: P alone (D costs 12 on the reference).
    const auto stock = align(false, true, "stock");
    REQUIRE(stock[3] == std::to_string(p + 1)); REQUIRE(stock[5] == "100M");
    REQUIRE(tag(stock, "X0:i:") == "X0:i:1"); REQUIRE(tag(stock, "X1:i:") == "X1:i:0");
    // Credited: D (with its ALT) is a competitor at P's cost + M.
    const auto got = align(true, true, "credited");
    CAPTURE(tag(got, "XA:Z:"));
    CHECK(got[1] == "0"); CHECK(got[3] == std::to_string(p + 1)); CHECK(got[5] == "100M");
    CHECK(tag(got, "X0:i:") == "X0:i:1");
    CHECK(tag(got, "X1:i:") == "X1:i:1");
    CHECK(got[4] == "23"); // stock bwa_approx_mapQ: a unique best and one competitor (c2 = 1)
    // D alone, with its reference edit distance (six deleted bases and the site's mismatch)
    CHECK(tag(got, "XA:Z:") == "XA:Z:" + d_xa + "7;");
    // Without -e (the default) a gap extension is a difference: D has six, past the ceiling in
    // discovery and in retention alike, so the read keeps its stock record.
    CHECK(align(true, false, "plain_credited") == align(false, false, "plain_stock"));
}

TEST_CASE("aln_known_snvs: under positive -e a read a window contributes to is searched again on the main index"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // Under positive -e the main search's first pass keeps stock's first-hit tightening to the top-2
    // ceiling, which under -d also bounds a deletion's extension, while the first ALT-window search
    // keeps the read's -n (BWA_MODE_KEEP_DIFF). So for a read a window contributes to, ks_merge
    // searches the main index again with the read's -n whenever that ceiling is below it (unless
    // its -R stop still holds, tested below), and the reference search then has the window
    // search's difference budget. If that is the only reason for the second search and the windows
    // then add nothing, the read keeps its stock record.
    // -n 6 -o 1 -e 5 -d 0 -M 3 -O 4 -E 1 -v 3. P: R with two mismatches (6, two differences), the
    // best on both indexes, with a site 30 bases before it, so it is also the window search's first
    // hit: ceiling 3, score cut 9. A six-base deletion costs 4 + 5 = 9 with one difference, inside
    // both cuts, but under -d 0 a budget of 3 extends a deletion to three bases only.
    const std::vector<std::string> opts = {"-n", "6", "-o", "1", "-e", "5", "-d", "0", "-M", "3", "-O", "4",
        "-E", "1", "-l", "1024", "-v", "3"};
    SUBCASE("an equal-cost long deletion on the reference is a competitor") {
        // D: R with six deleted bases and a mismatch at a site whose ALT is R's base (9 with the ALT,
        // one difference), found by the window search. D2: R with the same six deleted bases and no
        // site (9 on the reference, one difference), which the main search's first pass cannot
        // reach. D makes the window contribute, so the main index is searched again and D2 is found:
        // the merge keeps both.
        KsDeletionGenome g("ks_e_research_reference");
        const int p = g.add(g.with({20, 70}));
        const int d = g.add_deletion(g.with({75}), 6);
        const int d2 = g.add_deletion(g.read, 6);
        g.build();
        const std::string vcf = write_vcf(g.dir + "/s.vcf",
            {g.site(p - 30), g.site(KsDeletionGenome::deletion_pos(d, 75, 6), g.read[75])});
        const auto stock = g.align(opts, "", "stock");
        REQUIRE(stock[3] == std::to_string(p + 1)); REQUIRE(stock[5] == "100M");
        REQUIRE(tag(stock, "X0:i:") == "X0:i:1");
        REQUIRE(tag(stock, "X1:i:") == "X1:i:0"); // stock finds neither deletion
        REQUIRE(stock[4] == "37");
        std::string err;
        const auto got = g.align(opts, vcf, "credited", &err);
        CAPTURE(tag(got, "XA:Z:")); CAPTURE(d2);
        CHECK(err.find(" 1 reads credited, 0 at a site with no change, 0 kept stock") != std::string::npos);
        // The complete record: stock's with D and D2 as competitors (X1:i:2, MAPQ 20 from
        // bwa_approx_mapQ with c2 = 2), each XA entry with its reference edit distance.
        const std::string xa = "XA:Z:c1,+" + std::to_string(d + 1) + ",50M6D50M,7;c1,+" + std::to_string(d2 + 1) +
            ",50M6D50M,6;";
        CHECK(got[3] == std::to_string(p + 1)); CHECK(got[5] == "100M");
        CHECK(tag(got, "X1:i:") == "X1:i:2");
        CHECK(got[4] == "20");
        CHECK(tag(got, "XA:Z:") == xa);
        std::vector<std::string> want = stock;
        want[4] = "20";
        set_tag(want, "X1:i:2");
        REQUIRE(tag(stock, "XA:Z:").empty());
        want.push_back(xa); // XA is the last tag
        CHECK(got == want);
    }
    SUBCASE("a window that then adds nothing leaves the stock record") {
        // L: R with six deleted bases and no mismatch (9 on the reference, one difference), which
        // the main search's first pass cannot reach. A site among L's deleted bases changes no cost,
        // but the window search finds L in that site's window, and a row whose reference span holds
        // the site counts as covering it (ks_window_hits), so the window contributes L. The main
        // index is searched again and finds L at the same cost, so the window adds nothing: the read
        // is a site with no change and keeps its stock record, as without that site.
        KsDeletionGenome g("ks_e_research_inside");
        const int p = g.add(g.with({20, 70}));
        const int l = g.add_deletion(g.read, 6);
        g.build();
        const std::string outside = write_vcf(g.dir + "/outside.vcf", {g.site(p - 30)});
        const std::string inside = write_vcf(g.dir + "/inside.vcf", {g.site(p - 30), g.site(l + 52)});
        const auto stock = g.align(opts, "", "stock");
        REQUIRE(stock[3] == std::to_string(p + 1)); REQUIRE(tag(stock, "X1:i:") == "X1:i:0");
        CHECK(g.align(opts, outside, "outside") == stock);
        std::string err;
        const auto got = g.align(opts, inside, "inside", &err);
        CAPTURE(tag(got, "XA:Z:")); CAPTURE(l);
        CHECK(err.find(" 0 reads credited, 1 at a site with no change, 0 kept stock") != std::string::npos);
        CHECK(got == stock);
    }
}

TEST_CASE("aln_known_snvs: a second main search the other rules call for keeps a credited read credited"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // Only a second main search run for the positive -e deletion bound alone falls back to the stock
    // record when the windows then add nothing. One the other rules call for (here -N with a main
    // search that ended on its -R stop) installs what it recovers even if it also finds the window's
    // row at the same cost. -N -R 1 -n 2 -v 3 (-n 2 keeps out gapped variants of P that -N would
    // otherwise also list):
    // P: two exact copies of R, one SA interval of width 2: the best, two loci against -R 1.
    // Y: R with a mismatch at a site whose ALT is neither R's base nor the reference's (3 on both
    //    indexes). Finding it ends the main search on -R, before it is added.
    // The window search takes no -R stop under -N and finds Y, a locus the main search lacks; under
    // -N an -R stop with a merged best at or below the main search's own runs that search again
    // without it. It finds Y on the reference at the same cost, so the window then adds nothing, but
    // the read stays credited with the recovered set: under -N the merge keeps every hit within -n,
    // so Y joins as a competitor. The same holds under positive -e, where -N rules out the deletion
    // rerun.
    std::vector<std::string> extra;
    SUBCASE("default -e") {}
    SUBCASE("positive -e") { extra = {"-e", "5"}; }
    KsDeletionGenome g("ks_research_nonstop_same");
    const int p1 = g.add(g.read), p2 = g.add(g.read);
    const int y = g.add(g.with({75}));
    g.build();
    const char ref = g.genome[y + 75], alt = other(ref, g.read[75]);
    REQUIRE(alt != g.read[75]);
    const std::string vcf = write_vcf(g.dir + "/s.vcf", {g.site(y + 75, alt)});
    std::vector<std::string> opts = {"-N", "-R", "1", "-n", "2", "-l", "1024", "-v", "3"};
    opts.insert(opts.end(), extra.begin(), extra.end());
    const auto stock = g.align(opts, "", "stock");
    CAPTURE(p1); CAPTURE(p2); CAPTURE(y); CAPTURE(tags_of(stock));
    REQUIRE((stock[3] == std::to_string(p1 + 1) || stock[3] == std::to_string(p2 + 1)));
    REQUIRE(stock[5] == "100M");
    REQUIRE(tag(stock, "X0:i:") == "X0:i:2"); REQUIRE(tag(stock, "XT:A:") == "XT:A:R");
    REQUIRE(tag(stock, "X1:i:").empty()); // a repeat's record has no X1
    const std::string other_p = stock[3] == std::to_string(p1 + 1) ? std::to_string(p2 + 1) : std::to_string(p1 + 1);
    REQUIRE(tag(stock, "XA:Z:") == "XA:Z:c1,+" + other_p + ",100M,0;");
    std::string err;
    const auto got = g.align(opts, vcf, "credited", &err);
    CAPTURE(tags_of(got));
    CHECK(err.find(" 1 reads credited, 0 at a site with no change, 0 kept stock") != std::string::npos);
    // The complete record: stock's with Y as a competitor (its XA entry after the other P).
    std::vector<std::string> want = stock;
    set_tag(want, "XA:Z:c1,+" + other_p + ",100M,0;c1,+" + std::to_string(y + 1) + ",100M,1;");
    CHECK(got == want);
}

TEST_CASE("aln_known_snvs: a second main search for a lapsed -R stop keeps a credited read credited"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // The same without -N, under positive -e, where the deletion rule could also apply (the first
    // hit's ceiling is below -n): a second main search that another rule called for keeps the read
    // credited when it finds the window's row at the same cost.
    // -n 6 -o 1 -e 5 -M 2 -O 3 -E 3 -R 1 -v 3; a deletion of L bases costs 3 + 3(L - 1) with one
    // difference:
    // G: R with three mismatches (6, three differences), the main search's first hit: ceiling 4.
    //    (It is found before D because -E is above -M: the search takes its entries by score, the
    //    latest first, and G's last mismatch is pushed from score 4, after D's extension from 3.)
    // D: R with two deleted bases (6, one difference). Two best loci against -R 1.
    // Y: R with two deleted bases and a mismatch at a site whose ALT is neither R's base nor the
    //    reference's (8 on both indexes, two differences). Finding it ends the main search on -R,
    //    before it is added.
    // Stock's record is the repeat G, D. The window search finds Y, a locus the main search lacks.
    // The merged ceiling is 2 (D's difference + 1), which drops G: one best locus is left, so the
    // -R stop no longer holds and the main index is searched again. That search finds Y at the
    // same cost, so the window then adds nothing, but the read stays credited: D, unique, with Y
    // as its competitor.
    KsDeletionGenome g("ks_research_lapsed_r_same");
    const int gg = g.add(g.with({20, 45, 70}));
    const int d = g.add_deletion(g.read, 2);
    const int y = g.add_deletion(g.with({75}), 2);
    g.build();
    const int y_site = KsDeletionGenome::deletion_pos(y, 75, 2);
    const char alt = other(g.genome[y_site], g.read[75]);
    REQUIRE(alt != g.read[75]);
    const std::string vcf = write_vcf(g.dir + "/s.vcf", {g.site(y_site, alt)});
    const std::vector<std::string> opts = {"-n", "6", "-o", "1", "-e", "5", "-M", "2", "-O", "3", "-E", "3",
        "-R", "1", "-l", "1024", "-v", "3"};
    const auto stock = g.align(opts, "", "stock");
    CAPTURE(gg); CAPTURE(d); CAPTURE(y); CAPTURE(tags_of(stock));
    REQUIRE((stock[3] == std::to_string(gg + 1) || stock[3] == std::to_string(d + 1)));
    REQUIRE(tag(stock, "X0:i:") == "X0:i:2"); REQUIRE(tag(stock, "XT:A:") == "XT:A:R");
    REQUIRE(stock[4] == "0");
    std::string err;
    const auto got = g.align(opts, vcf, "credited", &err);
    CAPTURE(tags_of(got));
    CHECK(err.find(" 1 reads credited, 0 at a site with no change, 0 kept stock") != std::string::npos);
    CHECK(got[3] == std::to_string(d + 1)); CHECK(got[5] == "50M2D50M");
    CHECK(tag(got, "XT:A:") == "XT:A:U");
    CHECK(tag(got, "X0:i:") == "X0:i:1");
    CHECK(tag(got, "X1:i:") == "X1:i:1");
    CHECK(got[4] == "23"); // bwa_approx_mapQ: a unique best and one competitor (c2 = 1)
    // Y alone, with its reference edit distance (two deleted bases and the site's mismatch).
    CHECK(tag(got, "XA:Z:") == "XA:Z:c1,+" + std::to_string(y + 1) + ",50M2D50M,3;");
}

TEST_CASE("aln_known_snvs: under positive -e a main search whose -R stop still holds is not searched again"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // The positive -e deletion rule does not run the main search again when that search ended on its
    // -R stop and the merged best still has more than -R loci: only the best stratum is then kept,
    // and a second search takes no -R stop, so it would walk the whole repeat and could leave the
    // read incomplete where the stop left it credited. -n 4 -o 1 -e 5 -R 1 -v 3, default penalties:
    // P: two exact copies of R (0), two loci against -R 1; the first hit's ceiling (1) is below -n.
    // X: R with a mismatch at a site whose ALT is R's base: 0 with the ALT, a third best locus.
    // Q: 260 copies of R with one mismatch each (3, within the merged score cut and ceiling). The
    //    first one found ends the main search on -R. A second search without that stop returns all
    //    of them, past the 256-locus cap, and the read would keep its stock record.
    KsDeletionGenome g("ks_e_r_stop_holds");
    const int p1 = g.add(g.read), p2 = g.add(g.read);
    const int x = g.add(g.with({75}));
    for (int k = 0; k < 260; ++k) g.add(g.with({k % 70})); // never base 75
    g.build();
    const std::string vcf = write_vcf(g.dir + "/s.vcf", {g.site(x + 75, g.read[75])});
    const std::vector<std::string> opts = {"-n", "4", "-o", "1", "-e", "5", "-R", "1", "-l", "1024", "-v", "3"};
    const auto stock = g.align(opts, "", "stock");
    CAPTURE(p1); CAPTURE(p2); CAPTURE(x); CAPTURE(tags_of(stock));
    REQUIRE((stock[3] == std::to_string(p1 + 1) || stock[3] == std::to_string(p2 + 1)));
    REQUIRE(tag(stock, "X0:i:") == "X0:i:2"); REQUIRE(tag(stock, "XT:A:") == "XT:A:R");
    const std::string other_p = stock[3] == std::to_string(p1 + 1) ? std::to_string(p2 + 1) : std::to_string(p1 + 1);
    REQUIRE(tag(stock, "XA:Z:") == "XA:Z:c1,+" + other_p + ",100M,0;");
    std::string err;
    const auto got = g.align(opts, vcf, "credited", &err);
    CAPTURE(tags_of(got));
    CHECK(err.find(" 1 reads credited, 0 at a site with no change, 0 kept stock") != std::string::npos);
    // The complete record: stock's with X tied at the best (X0:i:3, its XA entry after the other P).
    std::vector<std::string> want = stock;
    set_tag(want, "X0:i:3");
    set_tag(want, "XA:Z:c1,+" + other_p + ",100M,0;c1,+" + std::to_string(x + 1) + ",100M,1;");
    CHECK(got == want);
}

namespace {

// A tandem repeat in which a gapped and an ungapped alignment of the read end at the same reference
// base, so they share one SA row. Makes R's first 60 bases periodic with period 4 except at bases
// 5, 15 and 25 (its last 40 stay random) and adds, in this order:
// P: n_p copies of R with two bases deleted after its base 80 (one gap open, two deleted bases).
// T: R with R[56..60) inserted after its base 60, and at read base 75 a mismatch (T's base s_off).
//    Two alignments end at T's end: B, R from T's start with those four bases deleted (plus the
//    mismatch), and A, R ungapped over T's last 100 bases (from t_at + 4), with mismatches at the
//    three breaks in the period (plus the mismatch at base 75).
// Call before g.build(); a site at t_at + s_off whose ALT is R's base removes the mismatch, and
// t_mismatch false leaves it out. p_seg is P's sequence.
struct KsTandem {
    std::vector<int> p;
    std::string p_seg;
    int t_at = 0;
    static const int s_off = 4 + 75; // read base 75 in T

    KsTandem(KsDeletionGenome &g, int n_p, bool t_mismatch = true)
    {
        std::string r = g.read;
        for (int q = 55; q >= 0; --q) {
            r[q] = r[q + 4];
            if (q == 5 || q == 15 || q == 25) r[q] = std::string("CATG")[std::string("ACGT").find(r[q])];
        }
        g.read = r;
        char p_gap = 'A'; // neither R's base 79 nor 80, so P's deletion has one place
        for (char base : std::string("ACGT"))
            if (base != r[79] && base != r[80]) { p_gap = base; break; }
        p_seg = r.substr(0, 80) + std::string(2, p_gap) + r.substr(80);
        for (int k = 0; k < n_p; ++k) p.push_back(g.add(p_seg));
        std::string t = r.substr(0, 60) + r.substr(56, 4) + r.substr(60);
        if (t_mismatch) t[s_off] = std::string("CATG")[std::string("ACGT").find(r[75])];
        t_at = g.add(t);
        int a_mm = 0;
        for (int q = 0; q < 100; ++q) a_mm += q != 75 && r[q] != t[4 + q];
        REQUIRE(a_mm == 3);
    }
};

} // namespace

TEST_CASE("aln_known_snvs: under positive -e a window row past the window search's own ceiling hides no row within it"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // A window search under positive -e keeps the read's -n (BWA_MODE_KEEP_DIFF), so it can find a
    // row past its own top-2 ceiling (its first hit's differences + 1), which stock's search would
    // not have reported, before a row at the same SA interval within it. Stock's duplicate check
    // would then drop the second row. -n 4 -o 1 -e 5 -M 2 -O 4 -E 1 -v 3; a deletion of L bases
    // costs 4 + (L - 1) with one difference (KsTandem):
    // P: 5, one difference: the read's best, with a site 30 bases before it, so it is in a window
    //    and is the window search's first hit too (ceiling 2, as the merged ceiling; score cut 7).
    // T, with a site at its mismatch whose ALT is R's base: B is 7 with the ALT (one difference;
    //    9 on the reference, past the main search's score cut), and A is 6 with the ALT (three
    //    differences, past both ceilings).
    // The window search finds P, then A, then B at A's row. With B the window contributes a
    // competitor (X1:i:1); without it, only A, which the merged ceiling drops, so the read would
    // keep its stock record.
    // The guarantee is relative to the window search's own ceiling only. Without the site before
    // P, A is the window search's first hit, so it is within its own ceiling (4), keeps stock's
    // rules and drops B as its duplicate, though the merged ceiling (2, from P on the reference)
    // then drops A: that read keeps its stock record (second subcase).
    KsDeletionGenome g("ks_e_window_duplicate");
    const KsTandem f(g, 1);
    const int p = f.p[0], t_at = f.t_at;
    g.build();
    const std::string t_site = g.site(t_at + KsTandem::s_off, g.read[75]);
    const std::vector<std::string> opts = {"-n", "4", "-o", "1", "-e", "5", "-M", "2", "-O", "4", "-E", "1",
        "-l", "1024", "-v", "3"};
    const auto stock = g.align(opts, "", "stock");
    REQUIRE(stock[3] == std::to_string(p + 1)); REQUIRE(stock[5] == "80M2D20M");
    REQUIRE(tag(stock, "X0:i:") == "X0:i:1"); REQUIRE(tag(stock, "X1:i:") == "X1:i:0");
    REQUIRE(stock[4] == "37");
    std::string err;
    SUBCASE("a row past the window search's own ceiling") {
        const std::string vcf = write_vcf(g.dir + "/s.vcf", {g.site(p - 30), t_site});
        const auto got = g.align(opts, vcf, "credited", &err);
        CAPTURE(tag(got, "XA:Z:")); CAPTURE(t_at);
        CHECK(err.find(" 1 reads credited, 0 at a site with no change, 0 kept stock") != std::string::npos);
        CHECK(got[1] == "0"); CHECK(got[3] == std::to_string(p + 1)); CHECK(got[5] == "80M2D20M");
        CHECK(tag(got, "X0:i:") == "X0:i:1");
        CHECK(tag(got, "X1:i:") == "X1:i:1");
        CHECK(got[4] == "23"); // bwa_approx_mapQ: a unique best and one competitor (c2 = 1)
        // B alone, from T's start, with its reference edit distance (four deleted bases and the
        // site's mismatch); refinement places its deletion just after the period's last break (read
        // base 25).
        const std::string xa = "XA:Z:c1,+" + std::to_string(t_at + 1) + ",26M4D74M,5;";
        CHECK(tag(got, "XA:Z:") == xa);
        // The complete record: stock's with B as a competitor.
        std::vector<std::string> want = stock;
        want[4] = "23";
        set_tag(want, "X1:i:1");
        REQUIRE(tag(stock, "XA:Z:").empty());
        want.push_back(xa); // XA is the last tag
        CHECK(got == want);
    }
    SUBCASE("a first hit within its own ceiling keeps stock's duplicate rule") {
        const std::string vcf = write_vcf(g.dir + "/t.vcf", {t_site});
        CHECK(g.align(opts, vcf, "first_hit", &err) == stock);
        CHECK(err.find(" 0 reads credited, 1 at a site with no change, 0 kept stock") != std::string::npos);
    }
}

TEST_CASE("aln_known_snvs: under positive -e a second main search's row past its own ceiling hides no row within it"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // The same for a second search of the main index (ks_research sets BWA_MODE_KEEP_DIFF under
    // positive -e). -n 4 -o 1 -e 5 -d 0 -M 2 -O 4 -E 1 -v 3 (KsTandem, T without its mismatch):
    // P: 5, one difference, the read's best and the main search's first hit: ceiling 2, score cut 7.
    // C: P with a mismatch at read base 90, at a site whose ALT is R's base: 7 on the reference
    //    (stock's first pass finds it, which the test requires) and 5 with the ALT, so the window
    //    contributes and, the ceiling being below -n, the main index is searched again.
    // A: 6, three differences, past the ceiling: only the second search reports it.
    // B: 7, one difference, at A's SA row. Under -d 0 a budget of 2 extends a deletion to two bases
    //    only, so the first pass cannot reach B's four; the second search finds it after A.
    // With B the read has a competitor (X1:i:1); under stock's duplicate rule A would hide it, and
    // the merged ceiling then drops A.
    KsDeletionGenome g("ks_e_research_duplicate");
    const KsTandem f(g, 1, false);
    const int p = f.p[0];
    std::string c_seg = f.p_seg;
    const int c_off = 90 + 2; // read base 90, after the two deleted bases
    c_seg[c_off] = std::string("CATG")[std::string("ACGT").find(c_seg[c_off])];
    const int c = g.add(c_seg);
    g.build();
    const std::string vcf = write_vcf(g.dir + "/s.vcf", {g.site(c + c_off, g.read[90])});
    const std::vector<std::string> opts = {"-n", "4", "-o", "1", "-e", "5", "-d", "0", "-M", "2", "-O", "4",
        "-E", "1", "-l", "1024", "-v", "3"};
    const auto stock = g.align(opts, "", "stock");
    CAPTURE(tags_of(stock)); CAPTURE(p); CAPTURE(c); CAPTURE(f.t_at);
    REQUIRE(stock[3] == std::to_string(p + 1)); REQUIRE(stock[5] == "80M2D20M");
    REQUIRE(tag(stock, "X0:i:") == "X0:i:1"); REQUIRE(tag(stock, "X1:i:") == "X1:i:1");
    const std::string c_xa = "c1,+" + std::to_string(c + 1) + ",80M2D20M,3;"; // two deleted bases and the site
    REQUIRE(tag(stock, "XA:Z:") == "XA:Z:" + c_xa); // stock's first pass finds C but not B
    std::string err;
    const auto got = g.align(opts, vcf, "credited", &err);
    CAPTURE(tags_of(got));
    CHECK(err.find(" 1 reads credited, 0 at a site with no change, 0 kept stock") != std::string::npos);
    // The complete record: stock's with C tied at the best (X0:i:2, a repeat, MAPQ 0) and B as the
    // one competitor, from T's start with its reference edit distance (four deleted bases).
    std::vector<std::string> want = stock;
    want[4] = "0";
    set_tag(want, "XT:A:R");
    set_tag(want, "X0:i:2");
    set_tag(want, "X1:i:1");
    set_tag(want, "XA:Z:" + c_xa + "c1,+" + std::to_string(f.t_at + 1) + ",26M4D74M,4;");
    CHECK(got == want);
}

TEST_CASE("aln_known_snvs: under -N a positive -e leaves stock's duplicate rule in both searches"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // Under -N no search takes a ceiling and the merge keeps every hit within -n, so neither the
    // window search nor a second search sets BWA_MODE_KEEP_DIFF: in a tandem repeat the gapped row
    // that stock drops as a duplicate of the ungapped row at its SA interval stays dropped. With the
    // bit it would be added as a second, overlapping locus (one more X1/XA entry, a lower MAPQ).
    // -N -n 4 -o 1 -e 5 -M 2 -O 4 -E 1 -v 3 (KsTandem): on the reference A is 8 (four mismatches)
    // and B 9 (two differences); with the site's ALT A is 6 (three) and B 7 (one). Every search
    // finds A before B.
    std::vector<std::string> opts = {"-N", "-n", "4", "-o", "1", "-e", "5", "-M", "2", "-O", "4", "-E", "1",
        "-l", "1024", "-v", "3"};
    int n_p = 1;
    SUBCASE("the window search") {
        // One P (5), the best. The main search runs to -n and finds A; the window search finds A at
        // a lower cost, so the window contributes, and nothing is searched again.
    }
    // A site 30 bases before P puts it in a window, so P (one difference) is the window search's
    // first hit too and A is past the ceiling P would set: the case the bit changes.
    SUBCASE("a second main search") {
        // -R 1 and two copies of P: the main search ends on its -R stop before A, and the window's A
        // has it run again without the stop (ks_research), which finds A and then B's row.
        n_p = 2;
        opts.insert(opts.end(), {"-R", "1"});
    }
    KsDeletionGenome g("ks_e_nonstop_duplicate");
    const KsTandem f(g, n_p);
    g.build();
    const std::string vcf = write_vcf(g.dir + "/s.vcf",
        {g.site(f.p[0] - 30), g.site(f.t_at + KsTandem::s_off, g.read[75])});
    const auto stock = g.align(opts, "", "stock");
    CAPTURE(tags_of(stock)); CAPTURE(f.t_at);
    const std::string a_xa = "c1,+" + std::to_string(f.t_at + 4 + 1) + ",100M,4;"; // A: three breaks and the site
    std::string err;
    const auto got = g.align(opts, vcf, "credited", &err);
    CAPTURE(tags_of(got));
    CHECK(err.find(" 1 reads credited, 0 at a site with no change, 0 kept stock") != std::string::npos);
    CHECK(tag(got, "XA:Z:").find(",26M4D74M,") == std::string::npos); // no B
    if (n_p == 1) {
        // Stock's record already has A as P's one competitor; crediting only lowers A's cost.
        REQUIRE(stock[3] == std::to_string(f.p[0] + 1)); REQUIRE(stock[5] == "80M2D20M");
        REQUIRE(tag(stock, "X0:i:") == "X0:i:1"); REQUIRE(tag(stock, "X1:i:") == "X1:i:1");
        REQUIRE(tag(stock, "XA:Z:") == "XA:Z:" + a_xa);
        CHECK(got == stock);
    } else {
        // Stock's record is the two P; the second search adds A as their one competitor.
        REQUIRE(tag(stock, "X0:i:") == "X0:i:2"); REQUIRE(tag(stock, "XT:A:") == "XT:A:R");
        const std::string p1 = std::to_string(f.p[0] + 1), p2 = std::to_string(f.p[1] + 1);
        REQUIRE((stock[3] == p1 || stock[3] == p2));
        const std::string other_p = "c1,+" + (stock[3] == p1 ? p2 : p1) + ",80M2D20M,2;";
        REQUIRE(tag(stock, "XA:Z:") == "XA:Z:" + other_p);
        std::vector<std::string> want = stock;
        set_tag(want, "XA:Z:" + other_p + a_xa);
        CHECK(got == want);
    }
}

TEST_CASE("aln_known_snvs: under positive -e window rows past the ceiling count toward the 256-locus cap"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // The first ALT-window search under positive -e takes no top-2 ceiling (BWA_MODE_KEEP_DIFF), so
    // it also returns rows past the merged ceiling, which the merge drops, but ks_window_hits counts
    // them toward the 256-locus cap first: a read they push past it keeps its stock record. With
    // -n 6 -o 1 -e 5 -M 1 -O 4 -E 1:
    // P: R with one deleted base (4, one difference), the best, with a site 30 bases before it:
    //    ceiling 2, score cut 5.
    // C: R with one deleted base and a mismatch at a site whose ALT is R's base: 4 with the ALT
    //    (one difference), a tie with P; 5 on the reference (two differences), stock's competitor.
    // Q: three copies of R with five mismatches (5, five differences: within the score cut, past
    //    the ceiling), each in 122 windows (sites just before and just after it whose windows hold
    //    it), so 366 window rows. A window search that took P's ceiling would not reach them, and
    //    the read would be credited with C tied with P.
    KsDeletionGenome g("ks_e_cap");
    const int p = g.add_deletion(g.read, 1);
    const int c = g.add_deletion(g.with({75}), 1);
    std::vector<int> q;
    for (int k = 0; k < 3; ++k) q.push_back(g.add(g.with({10, 30, 50, 70, 90})));
    g.build();
    std::vector<std::string> rows = {g.site(p - 30), g.site(KsDeletionGenome::deletion_pos(c, 75, 1), g.read[75])};
    std::vector<std::string> two_copies; // the control: Q's first two copies' 244 rows fit the cap
    for (int at : q) {
        if (at == q[2]) two_copies = rows;
        // a site's window is the KS_WINDOW_HALF bases on each side: these 61 + 61 hold all of Q
        for (int s = at + 99 - KS_WINDOW_HALF; s < at; ++s) rows.push_back(g.site(s));
        for (int s = at + 100; s <= at + KS_WINDOW_HALF; ++s) rows.push_back(g.site(s));
    }
    REQUIRE(rows.size() == 2 + 3 * 122);
    const std::string vcf = write_vcf(g.dir + "/s.vcf", rows);
    const std::vector<std::string> opts = {"-n", "6", "-o", "1", "-e", "5", "-M", "1", "-O", "4", "-E", "1",
        "-l", "1024", "-v", "3"};
    const auto stock = g.align(opts, "", "stock");
    REQUIRE(stock[3] == std::to_string(p + 1)); REQUIRE(stock[5] == "50M1D50M");
    REQUIRE(tag(stock, "X0:i:") == "X0:i:1"); REQUIRE(tag(stock, "X1:i:") == "X1:i:1");
    std::string err;
    CHECK(g.align(opts, vcf, "credited", &err) == stock);
    CHECK(err.find(" 0 reads credited, 0 at a site with no change, 1 kept stock") != std::string::npos);
    // Control: with Q in 244 windows the rows fit the cap and the read is credited, C tied with P.
    REQUIRE(two_copies.size() == 2 + 2 * 122);
    const auto fits = g.align(opts, write_vcf(g.dir + "/two.vcf", two_copies), "two_copies", &err);
    CHECK(err.find(" 1 reads credited, 0 at a site with no change, 0 kept stock") != std::string::npos);
    CHECK(tag(fits, "X0:i:") == "X0:i:2"); CHECK(tag(fits, "X1:i:") == "X1:i:0");
    // The stock primary P is kept while it is among the best; C stays its XA entry, with its
    // reference edit distance (the deleted base and the site's mismatch).
    CHECK(fits[3] == std::to_string(p + 1)); CHECK(fits[5] == "50M1D50M");
    const std::string c_xa = "XA:Z:c1,+" + std::to_string(c + 1) + ",50M1D50M,2;";
    REQUIRE(tag(stock, "XA:Z:") == c_xa);
    CHECK(tag(fits, "XA:Z:") == c_xa);
    // The complete record: stock's, with C tied (X0:i:2, XT:A:R) and MAPQ 0 (bwa_approx_mapQ, c1 > 1).
    std::vector<std::string> want = stock;
    want[4] = "0";
    set_tag(want, "XT:A:R");
    set_tag(want, "X0:i:2");
    set_tag(want, "X1:i:0");
    CHECK(fits == want);
}

TEST_CASE("aln_known_snvs: XA uses selected-allele CIGAR and reference edit distance"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_xa"}; const std::string dir = tmp.path();
    const std::string ref = "GCTAGTCAGTATGCATCCCATCTCGGCTCTCTGACTCCGG";
    std::string alt_ref = ref; alt_ref[25] = 'A';
    const std::string prefix = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", alt_ref}, {"c2", ref}}));
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c2", 26, 'G', "A")});
    for (bool gapped : {false, true}) for (bool reverse : {false, true})
    for (bool paired : {false, true}) for (bool trimmed : {false, true}) {
        CAPTURE(gapped); CAPTURE(reverse); CAPTURE(paired); CAPTURE(trimmed);
        const std::string read = gapped ? "GCTAGTCAGTATGCATCCCATCTCGATCTCTGACTCCGG" : alt_ref;
        const std::string fq = dir + "/r.fq";
        const std::string bases = (reverse ? revcomp(read) : read) + (trimmed ? "NNNNN" : "");
        const std::string qual = std::string(read.size(), 'I') + (trimmed ? "!!!!!" : "");
        FILE *fp = fopen(fq.c_str(), "w"); REQUIRE(fp != nullptr);
        fprintf(fp, "@r\n%s\n+\n%s\n", bases.c_str(), qual.c_str()); REQUIRE(fclose(fp) == 0);
        const std::string mate = write_fq(dir + "/m.fq", {{"r", std::string(30, 'N')}});
        const std::string sam = dir + "/out.sam";
        std::vector<std::string> args = {"--known-snvs", vcf, "-q", "20", "-n", "2", "-f", sam, prefix, fq};
        if (paired) args.push_back(mate);
        bwa_tests::StderrCapture capture;
        REQUIRE(run(args) == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == (paired ? 2 : 1));
        CHECK(rec[0][2] == "c1");
        const std::string cigar = std::string(trimmed && reverse ? "5S" : "")
            + (gapped ? "26M1D13M" : "40M") + (trimmed && !reverse ? "5S" : "");
        const std::string expected = std::string("XA:Z:c2,") + (reverse ? "-" : "+") + "1,"
            + cigar + (gapped ? ",2;" : ",1;");
        CHECK(tag(rec[0], "XA:Z:") == expected);
    }
}

TEST_CASE("aln_known_snvs: sites load, non-SNVs and duplicates are counted, FILTER is ignored"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    const char r100 = x.c1[99], r200 = x.c1[199];
    const std::string vcf = write_vcf(dir + "/ok.vcf", {
        row("c1", 100, r100, std::string(1, other(r100))),
        row("c1", 200, r200, std::string(1, other(r200)) + "," + other(r200, other(r200)), "LowQual"),
        row("c1", 300, x.c1[299], std::string(1, x.c1[299]) + "T"),  // insertion: skipped
        row("c1", 100, r100, std::string(1, other(r100))),           // duplicate allele
    });
    const std::string out = dir + "/ok.sam";
    bwa_tests::StderrCapture capture;
    CHECK(run({"--known-snvs", vcf, "-f", out, x.prefix, x.fq}) == 0);
    CHECK(capture.text().find("3 SNV alleles from 4 records (1 alleles not SNVs, 1 duplicates skipped)")
          != std::string::npos);
}

TEST_CASE("aln_known_snvs: sampled VCF compressed VCF and BCF load identical sites and reject truncation"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x;
    bwa_tests::TempDir tmp{"ks_formats"}; const std::string dir = tmp.path();
    const std::string text = dir + "/s.vcf";
    FILE *fp = fopen(text.c_str(), "w"); REQUIRE(fp != nullptr);
    fprintf(fp, "##fileformat=VCFv4.2\n##contig=<ID=c1>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n");
    for (int p = 200; p < 500; ++p)
        fprintf(fp, "c1\t%d\t.\t%c\t%c\t.\tPASS\t.\tGT\t0/1\n", p + 1, x.c1[p], other(x.c1[p]));
    REQUIRE(fclose(fp) == 0);
    // Flush the header into its own BGZF block so truncation is necessarily in record data.
    for (bool binary : {false, true}) {
        htsFile *in = hts_open(text.c_str(), "r"); REQUIRE(in != nullptr);
        bcf_hdr_t *hdr = bcf_hdr_read(in); REQUIRE(hdr != nullptr);
        const std::string path = dir + (binary ? "/s.bcf" : "/s.vcf.gz");
        htsFile *out = hts_open(path.c_str(), binary ? "wb" : "wz"); REQUIRE(out != nullptr);
        REQUIRE(bcf_hdr_write(out, hdr) == 0); REQUIRE(hts_flush(out) == 0);
        bcf1_t *r = bcf_init(); REQUIRE(r != nullptr);
        int rc;
        while ((rc = bcf_read(in, hdr, r)) == 0) REQUIRE(bcf_write(out, hdr, r) == 0);
        REQUIRE(rc == -1);
        bcf_destroy(r); bcf_hdr_destroy(hdr);
        REQUIRE(hts_close(in) == 0); REQUIRE(hts_close(out) == 0);
        std::string bytes = slurp(path);
        REQUIRE(bytes.size() > 100);
        // A partial last data block, not just a missing optional EOF marker.
        bytes.resize(bytes.size() - 40);
        const std::string truncated = path + ".truncated";
        fp = fopen(truncated.c_str(), "wb"); REQUIRE(fp != nullptr);
        REQUIRE(fwrite(bytes.data(), 1, bytes.size(), fp) == bytes.size()); REQUIRE(fclose(fp) == 0);
    }
    // Ordinary gzip is a distinct supported transport from BGZF-compressed VCF.
    const std::string gzip = dir + "/ordinary.vcf.gz", contents = slurp(text);
    gzFile gz = gzopen(gzip.c_str(), "wb"); REQUIRE(gz != nullptr);
    REQUIRE(gzwrite(gz, contents.data(), contents.size()) == (int)contents.size()); REQUIRE(gzclose(gz) == Z_OK);
    std::string gzip_bytes = slurp(gzip); REQUIRE(gzip_bytes.size() > 40); gzip_bytes.resize(gzip_bytes.size() - 20);
    fp = fopen((gzip + ".truncated").c_str(), "wb"); REQUIRE(fp != nullptr);
    REQUIRE(fwrite(gzip_bytes.data(), 1, gzip_bytes.size(), fp) == gzip_bytes.size()); REQUIRE(fclose(fp) == 0);
    FMI_search fmi(x.prefix.c_str()); fmi.load_index(true, 1, false);
    ba::ks_sites_t baseline;
    REQUIRE(ba::ks_load(text.c_str(), fmi.idx->bns, fmi.idx->pac, &baseline) == 0);
    REQUIRE(baseline.n_sites == 300);
    for (const std::string suffix : {"/s.vcf.gz", "/s.bcf", "/ordinary.vcf.gz"}) {
        ba::ks_sites_t sites;
        REQUIRE(ba::ks_load((dir + suffix).c_str(), fmi.idx->bns, fmi.idx->pac, &sites) == 0);
        CHECK(sites.n_records == baseline.n_records); CHECK(sites.n_sites == baseline.n_sites);
        REQUIRE(sites.by_contig[0].size() == baseline.by_contig[0].size());
        for (size_t i = 0; i < baseline.by_contig[0].size(); ++i) {
            CHECK(sites.by_contig[0][i].pos == baseline.by_contig[0][i].pos);
            CHECK(sites.by_contig[0][i].ref == baseline.by_contig[0][i].ref);
            CHECK(sites.by_contig[0][i].alt == baseline.by_contig[0][i].alt);
        }
        bwa_tests::StderrCapture quiet;
        CHECK(ba::ks_load((dir + suffix + ".truncated").c_str(), fmi.idx->bns, fmi.idx->pac, &sites) == -1);
        const std::string error = quiet.text();
        if (suffix == "/ordinary.vcf.gz")
            CHECK(error.find("not a VCF or BCF file") != std::string::npos);
        else CHECK(error.find("read error after record") != std::string::npos);
    }
}

TEST_CASE("aln_known_snvs: a contig, REF or position the reference does not have is an error naming the record"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    struct bad_t { std::string row, msg; };
    // c2 is revcomp(c1[100, 400)) + 50 Ns + 200 bases: positions 301-350 are N.
    const std::vector<bad_t> bads = {
        {row("chr9", 5, 'A', "C"), "chr9:5: contig 'chr9' is not in the reference"},
        {row("c1", 100, other(x.c1[99]), "T"), "c1:100: REF " + std::string(1, other(x.c1[99]))
             + " does not match the reference base " + x.c1[99]},
        {row("c2", 320, 'A', "C"), "c2:320: REF A, but the reference base is N"},
        {row("c1", 601, 'A', "C"), "c1:601 is past the end of the contig (600 bp)"},
    };
    for (size_t i = 0; i < bads.size(); ++i) {
        CAPTURE(bads[i].row);
        const std::string vcf = write_vcf(dir + "/bad" + std::to_string(i) + ".vcf", {bads[i].row});
        const std::string out = dir + "/bad.sam";
        bwa_tests::StderrCapture capture;
        CHECK(run({"--known-snvs", vcf, "-f", out, x.prefix, x.fq}) == 1);
        CHECK(capture.text().find(bads[i].msg) != std::string::npos);
    }
    bwa_tests::StderrCapture capture;
    CHECK(run({"--known-snvs", dir + "/missing.vcf", "-f", dir + "/m.sam", x.prefix, x.fq}) == 1);
    CHECK(capture.text().find("--known-snvs: cannot open") != std::string::npos);
}

TEST_CASE("aln_known_snvs: an empty site set leaves the output unchanged"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    const std::string base = dir + "/base.sam", with = dir + "/empty.sam";
    const std::string vcf = write_vcf(dir + "/empty.vcf", {row("c1", 300, x.c1[299], std::string(1, x.c1[299]) + "T")});
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"-f", base, x.prefix, x.fq}) == 0);
    REQUIRE(run({"--known-snvs", vcf, "-f", with, x.prefix, x.fq}) == 0);
    const std::vector<std::string> names{"r0", "r1", "r2", "r3", "r4", "r5"};
    require_records(slurp(base), names, false); require_records(slurp(with), names, false);
    CHECK(body(slurp(base)) == body(slurp(with)));
    REQUIRE(run({"-f", base + ".pe", x.prefix, x.fq, x.fq}) == 0);
    REQUIRE(run({"--known-snvs", vcf, "-f", with + ".pe", x.prefix, x.fq, x.fq}) == 0);
    require_records(slurp(base + ".pe"), names, true); require_records(slurp(with + ".pe"), names, true);
    CHECK(body(slurp(base + ".pe")) == body(slurp(with + ".pe")));
}

TEST_CASE("aln_known_snvs: an ALT read over the mismatch budget is placed; its REF twin's record is unchanged"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    // Site c1:500 (0-based 499), outside the part of c1 that c2 copies. A 20-base read has a
    // mismatch budget of 2 (aln -n 0.04): two errors plus the ALT is 3 against the reference, so
    // stock leaves it unmapped; crediting the ALT makes it 2, at MAPQ 25 (n_mm == max_diff).
    const char ref = x.c1[499], alt = other(ref);
    std::string ref_read = x.c1.substr(489, 20), alt_read = ref_read;
    alt_read[10] = alt;
    alt_read[3] = other(alt_read[3]);
    alt_read[16] = other(alt_read[16]);
    const std::string fq = dir + "/alt.fq";
    FILE *fp = fopen(fq.c_str(), "w");
    REQUIRE(fp != nullptr);
    fprintf(fp, "@ref\n%s\n+\n%s\n@alt\n%s\n+\n%s\n", ref_read.c_str(), std::string(20, 'I').c_str(),
            alt_read.c_str(), std::string(20, 'I').c_str());
    REQUIRE(fclose(fp) == 0);
    const std::string vcf = write_vcf(dir + "/site.vcf", {row("c1", 500, ref, std::string(1, alt))});
    const std::string stock = dir + "/stock.sam", ks = dir + "/ks.sam";
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"-f", stock, x.prefix, fq}) == 0);
    REQUIRE(run({"--known-snvs", vcf, "-f", ks, x.prefix, fq}) == 0);
    const auto s = records(slurp(stock)), k = records(slurp(ks));
    REQUIRE(s.size() == 2);
    REQUIRE(k.size() == 2);
    // the REF read: the same record plus XV (REF; no differences away from the site; budget 2;
    // its ALT twin lands on the same locus)
    REQUIRE(k[0].size() == s[0].size() + 1);
    CHECK(std::vector<std::string>(k[0].begin(), k[0].end() - 1) == s[0]);
    const std::string site = std::string("c1:500:") + ref + ">" + alt;
    CHECK(k[0].back() == "XV:Z:" + site + ",R,0,2,1,37");
    CHECK(s[1][1] == "4");                     // stock: the ALT read is unmapped
    // Credited: forward at the read's true locus; NM and MD against the reference (three
    // mismatches, the ALT among them); XM the search's two, with the ALT credited; MAPQ 25
    // (n_mm == max_diff). XV: ALT, 2 differences away from the site with a budget of 2 (the budget
    // rule leaves it out); its REF twin (2 mismatches) lands on the same locus at MAPQ 25.
    const expect_t e = expect_fwd("alt", x.c1, 490, alt_read);
    REQUIRE(e.nm == 3);
    const std::vector<std::string> want = {"alt", "0", "c1", "490", "25", "20M", "*", "0", "0", alt_read,
        std::string(20, 'I'), "XT:A:U", e.f[11], "X0:i:1", "X1:i:0", "XM:i:" + std::to_string(e.nm - 1),
        "XO:i:0", "XG:i:0", e.f[12], "XV:Z:" + site + ",A," + std::to_string(e.nm - 1) + ",2,1,25"};
    CHECK(k[1] == want);
}

TEST_CASE("aln_known_snvs: a read whose search stops at -m keeps its stock record"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // A 20-base read over a site with the ALT and two errors: three differences against the
    // reference, over its budget of 2, so stock leaves it unmapped; crediting places it. On a
    // 20 kb reference, -m 16 stops its genomic search but not its ALT-window search: the window
    // hit cannot be credited against a genomic search that may have missed competitors.
    bwa_tests::TempDir tmp{"ks_stopped"}; const std::string dir = tmp.path();
    uint32_t state = 911; const std::string c1 = aln_test::lcg_dna(state, 20000);
    const std::string prefix = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", c1}}));
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    const int site = 10000;
    const char ref = c1[site], alt = other(ref);
    std::string alt_read = c1.substr(site - 10, 20);
    alt_read[10] = alt;
    alt_read[3] = other(alt_read[3]);
    alt_read[16] = other(alt_read[16]);
    const std::string mate = revcomp(c1.substr(site + 30, 20));
    const std::string fq = dir + "/alt.fq", fq2 = dir + "/mate.fq";
    for (const auto &f : {std::make_pair(fq, alt_read), std::make_pair(fq2, mate)}) {
        FILE *fp = fopen(f.first.c_str(), "w");
        REQUIRE(fp != nullptr);
        fprintf(fp, "@alt\n%s\n+\n%s\n", f.second.c_str(), std::string(20, 'I').c_str());
        REQUIRE(fclose(fp) == 0);
    }
    const std::string vcf = write_vcf(dir + "/site.vcf", {row("c1", site + 1, ref, std::string(1, alt))});
    const std::string stock = dir + "/stock.sam", ks = dir + "/ks.sam";
    for (bool paired : {false, true}) {
        CAPTURE(paired);
        std::vector<std::string> in = {prefix, fq};
        if (paired) in.push_back(fq2);
        auto aln = [&](std::vector<std::string> a) {
            a.insert(a.end(), in.begin(), in.end());
            bwa_tests::StderrCapture capture;
            REQUIRE(run(a) == 0);
            return capture.text();
        };
        const std::string what = paired ? "ends" : "reads";
        // control: the default -m completes both searches and the read is credited
        std::string err = aln({"-v", "3", "-f", ks, "--known-snvs", vcf});
        CHECK(err.find(" 1 " + what + " credited, 0 at a site with no change, 0 kept stock") != std::string::npos);
        const auto control = records(slurp(ks));
        REQUIRE(control.size() == (paired ? 2u : 1u));
        REQUIRE(control[0].size() >= 11);
        CHECK((std::stoi(control[0][1]) & 4) == 0);
        aln({"-m", "16", "-f", stock});
        err = aln({"-m", "16", "-v", "3", "-f", ks, "--known-snvs", vcf});
        INFO(err);
        CHECK(err.find(" 0 " + what + " credited, 0 at a site with no change, 1 kept stock") != std::string::npos);
        const auto s = records(slurp(stock)), k = records(slurp(ks));
        REQUIRE(s.size() == (paired ? 2u : 1u));
        REQUIRE(k.size() == s.size());
        CHECK((std::stoi(s[0][1]) & 4) != 0); // stock: unmapped
        if (!paired) CHECK(k == s);           // paired: ALT-aware mate rescue may still place it
    }
}

TEST_CASE("aln_known_snvs: paired end, an ALT mate is placed by its own search or by mate rescue"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    // Site c1:500 (0-based 499). Pairs of 25-base reads with 55- to 65-base inserts from
    // c1[400, 600) (outside the part c2 copies) give the batch an insert size; two pairs with
    // 60-base inserts test the site:
    //  - "own": read 1 is the 20-base over-budget ALT read of the single-end test; its own search
    //    places it once the ALT is credited, and the pairing keeps it.
    //  - "resc": read 1 is c1[480, 512) with the ALT and three more mismatches: three differences
    //    with the ALT credited, over a 32-base read's budget of 2, so no search places it; mate
    //    rescue scores 32 - 4 * 3 = 20 against the window with the ALT (the minimum) and 16 against
    //    the reference, so only the ALT-aware rescue places it.
    const char ref = x.c1[499], alt = other(ref);
    std::string own = x.c1.substr(489, 20);
    own[10] = alt;
    own[3] = other(own[3]);
    own[16] = other(own[16]);
    std::string resc = x.c1.substr(480, 32);
    resc[19] = alt;
    for (int q : {4, 12, 27}) resc[q] = other(resc[q]);
    const std::string fq1 = dir + "/pe1.fq", fq2 = dir + "/pe2.fq";
    FILE *f1 = fopen(fq1.c_str(), "w"), *f2 = fopen(fq2.c_str(), "w");
    REQUIRE(f1 != nullptr);
    REQUIRE(f2 != nullptr);
    auto pair = [&](const std::string &name, const std::string &r1, int r2_end) {
        const std::string r2 = revcomp(x.c1.substr(r2_end - 25, 25));
        fprintf(f1, "@%s\n%s\n+\n%s\n", name.c_str(), r1.c_str(), std::string(r1.size(), 'I').c_str());
        fprintf(f2, "@%s\n%s\n+\n%s\n", name.c_str(), r2.c_str(), std::string(25, 'I').c_str());
    };
    for (int p = 400, i = 0; p + 65 <= 600; p += 5, ++i)
        pair("bg" + std::to_string(i), x.c1.substr(p, 25), p + 55 + i % 11);
    pair("own", own, 489 + 60);
    pair("resc", resc, 480 + 60);
    REQUIRE(fclose(f1) == 0);
    REQUIRE(fclose(f2) == 0);
    const std::string vcf = write_vcf(dir + "/pe.vcf", {row("c1", 500, ref, std::string(1, alt))});
    const std::string stock = dir + "/pe.stock.sam", ks = dir + "/pe.ks.sam";
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"-f", stock, x.prefix, fq1, fq2}) == 0);
    REQUIRE(run({"--known-snvs", vcf, "-f", ks, x.prefix, fq1, fq2}) == 0);
    const auto s = records(slurp(stock)), k = records(slurp(ks));
    REQUIRE(s.size() == k.size());
    std::vector<std::string> names;
    for (int i = 0; i < 28; ++i) names.push_back("bg" + std::to_string(i));
    names.push_back("own"); names.push_back("resc");
    require_records(slurp(stock), names, true); require_records(slurp(ks), names, true);
    const size_t n = s.size();
    // the background pairs are unchanged; a read over the site (all REF) gains XV
    for (size_t i = 0; i + 4 < n; ++i) {
        std::vector<std::string> ki = k[i];
        if (ki.back().rfind("XV:Z:", 0) == 0) {
            CHECK(ki.back().rfind("XV:Z:c1:500:", 0) == 0);
            CHECK(ki.back().find(",R,0,") != std::string::npos);
            ki.pop_back();
        }
        CHECK(ki == s[i]);
    }
    const std::vector<std::string> &s_own = s[n - 4], &s_resc = s[n - 2];
    REQUIRE(k[n - 4][0] == "own");
    REQUIRE(k[n - 2][0] == "resc");
    const std::string site = std::string("c1:500:") + ref + ">" + alt;
    CHECK((std::stoi(s_own[1]) & 4) != 0); // stock: unmapped
    CHECK((std::stoi(s_resc[1]) & 4) != 0);
    // Credited and paired, both ends forward/reverse in a proper pair (99/147), 60-base inserts.
    // NM and MD come from the reference; XM is the search's count with the ALT credited; XV's
    // `away` leaves out the site. MAPQ, SM and AM are the pairing's.
    const expect_t eo = expect_fwd("own", x.c1, 490, own), er = expect_fwd("resc", x.c1, 481, resc);
    REQUIRE(eo.nm == 3);
    REQUIRE(er.nm == 4);
    const std::string q20(20, 'I'), q25(25, 'I'), q32(32, 'I');
    const std::vector<std::string> want_own = {"own", "99", "c1", "490", "60", "20M", "=", "525", "60", own, q20,
        "XT:A:U", eo.f[11], "SM:i:25", "AM:i:25", "X0:i:1", "X1:i:0", "XM:i:2", "XO:i:0", "XG:i:0", eo.f[12],
        "XV:Z:" + site + ",A,2,2,1,60"};
    // rescued: XT:A:M, no X0/X1; three differences away from the site, over the budget of 2
    const std::vector<std::string> want_resc = {"resc", "99", "c1", "481", "29", "32M", "=", "516", "60", resc, q32,
        "XT:A:M", er.f[11], "SM:i:29", "AM:i:29", "XM:i:3", "XO:i:0", "XG:i:0", er.f[12],
        "XV:Z:" + site + ",A,3,2,1,29"};
    CHECK(k[n - 4] == want_own);
    CHECK(k[n - 2] == want_resc);
    // The mates: stock's records with the pair's flags, mate fields and MAPQs (their own XT, NM,
    // X0/X1, XM/XO/XG and MD unchanged).
    auto mate = [&](std::vector<std::string> r, const char *mapq, const char *pnext, const char *sm, const char *am) {
        r[1] = "147", r[4] = mapq, r[6] = "=", r[7] = pnext, r[8] = "-60";
        for (std::string &t : r)
            if (t.rfind("SM:i:", 0) == 0) t = std::string("SM:i:") + sm;
            else if (t.rfind("AM:i:", 0) == 0) t = std::string("AM:i:") + am;
        return r;
    };
    CHECK(k[n - 3] == mate(s[n - 3], "60", "490", "37", "25"));
    CHECK(k[n - 1] == mate(s[n - 1], "29", "481", "29", "29"));
    CHECK(s[n - 3][5] == "25M");
    CHECK(s[n - 1][5] == "25M");
}

TEST_CASE("aln_known_snvs: unrelated sites retain safe methylation stopping and confidence"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_stop_unrelated"}; const std::string dir = tmp.path();
    uint32_t state = 15652; const std::string read = aln_test::lcg_dna(state, 30);
    std::string copy = read;
    for (int p : {7, 19}) copy[p] = read[p] == 'A' ? 'G' : 'A';
    std::string genome = aln_test::lcg_dna(state, 100) + read + aln_test::lcg_dna(state, 100);
    for (int i = 0; i < 5000; ++i) genome += copy + "GAGAG";
    genome += aln_test::lcg_dna(state, 1000);
    const int site = genome.size() - 50;
    const std::string prefix = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", genome}}));
    build_meth_index(prefix);
    std::string converted = read; for (char &b : converted) if (b == 'C') b = 'T';
    const std::string fq = write_fq(dir + "/r.fq", {{"r", converted}});
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", site + 1, genome[site], std::string(1, other(genome[site])))});
    bwa_tests::StderrCapture quiet;
    std::vector<std::string> stock;
    for (int mode = 0; mode < 3; ++mode) {
        const std::string sam = dir + "/out.sam";
        std::vector<std::string> args = {"--meth", "-f", sam};
        if (mode) args.insert(args.end(), {"--known-snvs", vcf});
        if (mode == 2) args.push_back("-N");
        args.insert(args.end(), {prefix, fq}); REQUIRE(run(args) == 0);
        require_records(slurp(sam), {"r"}, false); const auto rec = records(slurp(sam));
        if (!mode) stock = rec[0];
        else if (mode == 1) CHECK(rec[0] == stock);
        if (mode < 2) { CHECK(rec[0][4] == "37"); CHECK(tag(rec[0], "X0:i:") == "X0:i:1"); }
        else { CHECK(rec[0][4] == "0"); CHECK(tag(rec[0], "X0:i:").empty()); }
    }
}

namespace {

// One exact locus for `read` on c1 and 5000 two-difference copies on c2: without an early stop the
// genomic search spends its whole lookup budget on the copies and the read loses its confidence.
// The copies differ by transversions, which no conversion model scores as a match. The cases below
// share it (offsite()); each case's own files go in its own TempDir.
struct OffsiteStop {
    bwa_tests::TempDir tmp{"ks_stop_offsite"};
    std::string prefix, read, c1;
    static constexpr int locus = 100;

    OffsiteStop()
    {
        uint32_t state = 15652; read = aln_test::lcg_dna(state, 30);
        std::string copy = read;
        for (int p : {7, 19}) copy[p] = std::string("CATG")[std::string("ACGT").find(read[p])];
        c1 = aln_test::lcg_dna(state, locus) + read + aln_test::lcg_dna(state, 1000);
        std::string c2;
        for (int i = 0; i < 5000; ++i) c2 += copy + "GAGAG";
        c2 += aln_test::lcg_dna(state, 1000);
        prefix = tmp.unique_file();
        REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", c1}, {"c2", c2}}));
        build_meth_index(prefix);
    }
    // The read's bases from either strand, with `base` at c1 position `site` when one is given.
    std::string oriented(bool reverse, int site = -1, char base = 0) const
    {
        std::string r = read;
        if (site >= 0) r[site - locus] = base;
        return reverse ? revcomp(r) : r;
    }
    // A single-end read (C->T converted, as read 1) from either strand of the exact locus.
    std::string fragment(bool reverse, int site = -1, char base = 0) const
    {
        std::string r = oriented(reverse, site, base);
        for (char &b : r) if (b == 'C') b = 'T';
        return r;
    }
};

OffsiteStop &offsite()
{
    static OffsiteStop x;
    return x;
}

// A transversion: no conversion model scores it as a match, on either converted copy.
char transversion(char b) { return std::string("CATG")[std::string("ACGT").find(b)]; }

// The default --meth lookup budget, which the genomic search spends in full when it cannot stop.
int full_lookup_budget()
{
    const bwa_aln::aln_meth_opt_t mo;
    return mo.p_best + mo.p_second;
}

// Direct searches against offsite(): its converted index and original reference, and the ALT
// windows of each site set (c1 positions, each with its transversion as ALT), built once per case.
struct OffsiteSearch {
    struct site_set_t {
        bwa_aln::ks_sites_t sites;
        bwa_aln::ks_windows_t windows;
    };
    struct outcome_t {
        bwa_aln::aln_meth_read_t window, genomic;
        bwa_aln::aln_meth_extra_t extra; // the window search's candidates, horizon and flags
    };
    bwa_tests::TempDir tmp{"ks_stop_search"};
    FMI_search fmi{(offsite().prefix + ".meth").c_str()};
    bwa_aln::bwt_t *bwt = nullptr;
    bwa_aln::aln_meth_ref_t mr;
    bwa_aln::gap_opt_t opt; // -n 2 -o 0, unseeded
    std::map<std::vector<int>, std::unique_ptr<site_set_t>> built;

    OffsiteSearch()
    {
        fmi.load_index(/*load_pac=*/false, 1, /*build_seed_jump=*/false, BWAMEM_HUGETLB_OFF, /*allow_shm=*/false);
        bwt = bwa_aln::bwt_from_fmi(&fmi);
        REQUIRE(bwa_aln::aln_meth_ref_load(&mr, offsite().prefix.c_str(), fmi.idx->bns, 1) == 0);
        bwa_aln::gap_opt_t *g = bwa_aln::gap_init_opt();
        opt = *g; free(g);
        opt.fnr = -1; opt.max_diff = 2; opt.max_gapo = 0; opt.seed_len = 1024;
    }
    ~OffsiteSearch()
    {
        for (auto &b : built) bwa_aln::ks_windows_free(&b.second->windows);
        bwa_aln::aln_meth_ref_free(&mr);
        bwa_aln::bwt_destroy(bwt);
    }
    site_set_t &site_set(const std::vector<int> &site_pos)
    {
        std::unique_ptr<site_set_t> &w = built[site_pos];
        if (w) return *w;
        w.reset(new site_set_t);
        const std::string &c1 = offsite().c1;
        std::vector<std::string> rows;
        for (int p : site_pos) rows.push_back(row("c1", p + 1, c1[p], std::string(1, transversion(c1[p]))));
        const std::string vcf = write_vcf(tmp.file("s" + std::to_string(built.size()) + ".vcf"), rows);
        REQUIRE(bwa_aln::ks_load(vcf.c_str(), mr.bns, mr.pac, &w->sites) == 0);
        bwa_tests::StderrCapture quiet;
        REQUIRE(bwa_aln::ks_windows_build(&w->sites, mr.bns, mr.pac, 1, 1, &w->windows) == 0);
        return *w;
    }
    // `bases` (reference orientation of its strand, unconverted) as a one-read batch, converted
    // as read read_no (read 1: C->T, read 2: G->A). Free with free_read.
    bwa_aln::bwa_seq_t *read(const std::string &bases, int read_no)
    {
        std::string converted = bases;
        for (char &b : converted) if (b == (read_no ? 'C' : 'G')) b = read_no ? 'T' : 'A';
        const std::string fq = write_fq(tmp.file("r.fq"), {{"r", converted}});
        bwa_aln::bwa_seqio_t *input = bwa_aln::bwa_seq_open(fq.c_str());
        int n = 0;
        bwa_aln::bwa_seq_t *reads = bwa_aln::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
        bwa_aln::bwa_seq_close(input);
        REQUIRE(n == 1);
        return reads;
    }
    // The window search (a candidate generator, with the read's options), then (with `genomic`)
    // the genomic search with its candidates, horizon and flags, as ks_meth_search composes them.
    outcome_t search(const std::vector<int> &site_pos, int read_no, const std::string &bases, int budget,
                     const bwa_aln::gap_opt_t &gap, bool genomic = true)
    {
        site_set_t &s = site_set(site_pos);
        mr.known_snvs = &s.sites;
        bwa_aln::aln_meth_opt_t mo; mo.p_best = budget; mo.p_second = 0; bwa_aln::aln_meth_opt_finish(&mo);
        bwa_aln::bwa_seq_t *reads = read(bases, read_no);
        outcome_t out;
        bwa_aln::aln_meth_search_batch(s.windows.bwt, s.windows.mref, &mo, 1, reads, &gap, 1, read_no, 0, 1,
                                       1000, nullptr, &out.window);
        bwa_aln::ks_meth_candidates(&s.windows, mr.bns, out.window, &out.extra);
        if (genomic)
            bwa_aln::aln_meth_search_batch(bwt, &mr, &mo, 1, reads, &gap, 1, read_no, 0, 1, 1000, nullptr,
                                           &out.genomic, &out.extra);
        bwa_aln::bwa_free_read_seq(1, reads);
        mr.known_snvs = nullptr;
        return out;
    }
};

void check_window_candidates(const bwa_aln::aln_meth_extra_t &got, const bwa_aln::aln_meth_extra_t &want)
{
    CHECK(got.horizon == want.horizon);
    CHECK(got.flags == want.flags);
    CHECK(got.blind_partial == want.blind_partial);
    REQUIRE(got.rows.size() == want.rows.size());
    for (size_t i = 0; i < want.rows.size(); ++i) {
        CAPTURE(i);
        const auto &a = got.rows[i], &b = want.rows[i];
        CHECK(std::make_tuple(a.rid, a.strand, a.hyp, a.rb, a.re, a.blind, a.cig) ==
              std::make_tuple(b.rid, b.strand, b.hyp, b.rb, b.re, b.blind, b.cig));
    }
}

// Compare every exported record with a standalone production search, but count physical owned
// storage, not logical views: aliasing a view while retaining hidden duplicate vectors must fail.
void check_window_storage(const bwa_aln::aln_opt_t &o, bwa_aln::bwa_seq_t *reads, int64_t ord,
                          const std::vector<int> &source, const bwa_aln::aln_meth_window_batch_t &batch)
{
    namespace ba = bwa_aln;
    REQUIRE(batch.windows.size() == source.size());
    REQUIRE(batch.extra.size() == source.size());
    REQUIRE(batch.source.size() == source.size());
    size_t want_hits = 0, want_cig = 0, max_cigar = 0, want_genomic = 0, want_mirror = 0;
    size_t want_rows = 0, want_paths = 0;
    std::map<int, ba::aln_meth_extra_t> expected;
    std::map<int, ba::aln_meth_read_t> oracle;
    for (size_t i = 0; i < source.size(); ++i) {
        if (source[i] != (int)i) continue;
        auto &single = oracle[(int)i];
        ba::aln_meth_search_batch(o.ks_windows->bwt, o.ks_windows->mref, o.meth, 1, reads + i, &o.gap,
                                  1, 1, ord + (int64_t)i, 1, o.max_xa_hits, nullptr, &single);
        auto &extra = expected[(int)i];
        ba::ks_meth_candidates(o.ks_windows, o.meth_ref->bns, single, &extra);
        want_hits += single.hits.capacity();
        want_cig += single.cig.capacity();
        for (const auto &hit : single.hits) max_cigar = std::max(max_cigar, (size_t)hit.n_cig);
        want_genomic += single.genomic_rows.capacity();
        want_mirror += single.mirror_rows.capacity();
        want_rows += extra.rows.capacity();
        for (const auto &row : extra.rows) want_paths += row.cig.capacity();
        CHECK(batch.windows[i].n_lookups == single.n_lookups);
        CHECK(batch.windows[i].n_rescored == single.n_rescored);
        CHECK(batch.windows[i].n_wrong_copy == single.n_wrong_copy);
    }
    size_t hits = 0, cig = 0, genomic = 0, mirror = 0, rows = 0, paths = 0;
    for (size_t i = 0; i < source.size(); ++i) {
        CAPTURE(i);
        REQUIRE(batch.source[i] >= 0);
        REQUIRE((size_t)batch.source[i] < source.size());
        CHECK(batch.source[i] == source[i]);
        check_window_candidates(batch.candidates((int)i), expected.at(source[i]));
        CHECK(&batch.candidates((int)i) == &batch.candidates(source[i]));
        CHECK(batch.windows[i].flags == expected.at(source[i]).flags);
        CHECK(batch.windows[i].horizon == expected.at(source[i]).horizon);
        CHECK(batch.windows[i].blind_partial == expected.at(source[i]).blind_partial);
        const auto &single = oracle.at(source[i]);
        CHECK(batch.windows[i].c1 == single.c1);
        CHECK(batch.windows[i].c2 == single.c2);
        CHECK(batch.windows[i].n_conv_moved == single.n_conv_moved);
        CHECK(batch.windows[i].conv_gap == single.conv_gap);
        CHECK(batch.windows[i].blind_main == single.blind_main);
        int drawn = single.main;
        if (source[i] != (int)i && drawn >= 0) {
            // Independent reservoir draw over best-cost hits in their retained order.
            uint64_t rng = ba::aln_meth_draw_seed(o.ks_windows->mref, 1, ord + (int64_t)i);
            const auto best = std::min_element(single.hits.begin(), single.hits.end(),
                [](const ba::aln_meth_hit_t &a, const ba::aln_meth_hit_t &b) { return a.cost < b.cost; })->cost;
            int count = 0;
            for (size_t h = 0; h < single.hits.size(); ++h) {
                if (single.hits[h].cost != best) continue;
                if (++count == 1) { drawn = (int)h; continue; }
                uint64_t z = (rng += 0x9e3779b97f4a7c15ULL);
                z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
                z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
                z ^= z >> 31;
                if (z % (uint64_t)count == 0) drawn = (int)h;
            }
        }
        auto key = [](const ba::aln_meth_hit_t &h) {
            return std::make_tuple(h.pos, h.span, h.cost, h.rid, h.n_conv, h.n_cig, h.strand, h.hyp,
                                  h.n_mm, h.n_gapo, h.n_gape, h.alt, h.n_mirror);
        };
        auto same_hit = [&key](const ba::aln_meth_read_t &gr, const ba::aln_meth_hit_t &got,
                               const ba::aln_meth_read_t &wr, const ba::aln_meth_hit_t &want) {
            CHECK(key(got) == key(want));
            const auto *a = ba::aln_meth_hit_cigar(gr, got), *b = ba::aln_meth_hit_cigar(wr, want);
            CHECK(std::vector<uint32_t>(a, a + got.n_cig) == std::vector<uint32_t>(b, b + want.n_cig));
        };
        if (source[i] == (int)i) {
            // A representative keeps the standalone search's every hit, not just the drawn one: a
            // worse hit is neither exported nor drawn, so only this comparison checks it.
            REQUIRE(batch.windows[i].hits.size() == single.hits.size());
            for (size_t h = 0; h < single.hits.size(); ++h) {
                CAPTURE(h);
                same_hit(batch.windows[i], batch.windows[i].hits[h], single, single.hits[h]);
            }
        }
        CHECK((batch.windows[i].main < 0) == (drawn < 0));
        if (drawn >= 0) {
            const auto &owner = batch.windows[i].hits.empty() ? batch.windows[batch.source[i]] : batch.windows[i];
            REQUIRE(batch.windows[i].main >= 0);
            REQUIRE((size_t)batch.windows[i].main < owner.hits.size());
            same_hit(owner, owner.hits[batch.windows[i].main], single, single.hits[drawn]);
        }
        if (source[i] != (int)i) {
            CHECK(batch.windows[i].n_lookups == 0);
            CHECK(batch.windows[i].n_rescored == 0);
            CHECK(batch.windows[i].n_wrong_copy == 0);
            CHECK(batch.windows[i].n_flushes == 0);
            CHECK(batch.windows[i].n_unrepresentable == 0);
            CHECK(batch.windows[i].n_wide == 0);
            CHECK(batch.windows[i].n_wide_rows == 0);
            CHECK(batch.windows[i].n_wide_cert == 0);
            CHECK(batch.windows[i].n_wide_done == 0);
            CHECK(batch.windows[i].n_over_diff == 0);
            CHECK(batch.windows[i].n_over_seed == 0);
            CHECK(batch.windows[i].audit == 0);
        }
        hits += batch.windows[i].hits.capacity();
        cig += batch.windows[i].cig.capacity();
        genomic += batch.windows[i].genomic_rows.capacity();
        mirror += batch.windows[i].mirror_rows.capacity();
        rows += batch.extra[i].rows.capacity();
        for (const auto &row : batch.extra[i].rows) paths += row.cig.capacity();
    }
    // A per-copy drawn primary is allowed, but never a full retained row/path list per copy.
    CHECK(hits <= want_hits + source.size());
    CHECK(cig <= want_cig + source.size() * max_cigar);
    CHECK(genomic == want_genomic);
    CHECK(mirror == want_mirror);
    CHECK(rows == want_rows);
    CHECK(paths == want_paths);
}

} // namespace

TEST_CASE("aln_known_snvs: a site its ALT window holds beside the read keeps methylation stopping and confidence"
          * doctest::test_suite("unit/aln_known_snvs")) {
    const OffsiteStop &x = offsite();
    bwa_tests::TempDir tmp{"ks_stop_beside"}; const std::string dir = tmp.path();
    // The site is 50 bases past the read: its ALT window holds an exact copy of the read that does
    // not cover the site, so no candidate placement covers a site and the record must not change.
    const int site = OffsiteStop::locus + 79;
    const std::string fq = write_fq(dir + "/r.fq", {{"fwd", x.fragment(false)}, {"rev", x.fragment(true)}});
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", site + 1, x.c1[site], std::string(1, other(x.c1[site])))});
    bwa_tests::StderrCapture quiet;
    std::vector<std::vector<std::string>> stock;
    for (bool known : {false, true}) {
        const std::string sam = dir + "/out.sam";
        std::vector<std::string> args{"--meth", "-n", "2", "-o", "0", "-l", "1024", "-f", sam};
        if (known) args.insert(args.end(), {"--known-snvs", vcf});
        args.insert(args.end(), {x.prefix, fq}); REQUIRE(run(args) == 0);
        require_records(slurp(sam), {"fwd", "rev"}, false); const auto rec = records(slurp(sam));
        if (!known) stock = rec;
        for (size_t i = 0; i < rec.size(); ++i) {
            CAPTURE(known); CAPTURE(rec[i][0]);
            CHECK(rec[i] == stock[i]);
            CHECK(rec[i][2] == "c1"); CHECK(rec[i][3] == std::to_string(OffsiteStop::locus + 1));
            CHECK(rec[i][4] == "37"); CHECK(tag(rec[i], "X0:i:") == "X0:i:1"); CHECK(tag(rec[i], "X1:i:") == "X1:i:0");
            CHECK(tag(rec[i], "XV:Z:").empty());
        }
    }
}

TEST_CASE("aln_known_snvs: an ALT placement at the read's own locus does not cost it its confidence"
          * doctest::test_suite("unit/aln_known_snvs")) {
    const OffsiteStop &x = offsite();
    bwa_tests::TempDir tmp{"ks_stop_under"}; const std::string dir = tmp.path();
    // The read covers the site with the reference base, so the site's ALT window places it with one
    // difference, at the read's own locus: that placement collapses into the best locus and is no
    // competitor, and the copies lie past the best cost plus one mismatch. The window search is
    // complete there, so the record is the stock one plus XV.
    const int site = OffsiteStop::locus + 10;
    const std::string fq = write_fq(dir + "/r.fq", {{"fwd", x.fragment(false)}, {"rev", x.fragment(true)}});
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", site + 1, x.c1[site], std::string(1, other(x.c1[site])))});
    bwa_tests::StderrCapture quiet;
    std::vector<std::vector<std::string>> stock;
    for (bool known : {false, true}) {
        const std::string sam = dir + "/out.sam";
        std::vector<std::string> args{"--meth", "-n", "2", "-o", "0", "-l", "1024", "-f", sam};
        if (known) args.insert(args.end(), {"--known-snvs", vcf});
        args.insert(args.end(), {x.prefix, fq}); REQUIRE(run(args) == 0);
        require_records(slurp(sam), {"fwd", "rev"}, false); const auto rec = records(slurp(sam));
        if (!known) { stock = rec; continue; }
        for (size_t i = 0; i < rec.size(); ++i) {
            const auto &r = rec[i];
            CAPTURE(r[0]);
            CHECK(r[2] == "c1"); CHECK(r[3] == std::to_string(OffsiteStop::locus + 1)); CHECK(r[5] == "30M");
            CHECK(r[4] == "37"); CHECK(tag(r, "X0:i:") == "X0:i:1"); CHECK(tag(r, "X1:i:") == "X1:i:0");
            CHECK(tag(r, "XV:Z:").find("c1:" + std::to_string(site + 1) + ":") != std::string::npos);
            // every field but XV is the run's without --known-snvs
            std::vector<std::string> without_xv;
            for (const auto &f : r) if (f.compare(0, 5, "XV:Z:") != 0) without_xv.push_back(f);
            CHECK(without_xv == stock[i]);
        }
    }
}

TEST_CASE("aln_known_snvs: the ALT-window generator hands on its site-covering rows, horizon and flags"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    const OffsiteStop &x = offsite();
    OffsiteSearch s;
    const int full_budget = full_lookup_budget(), locus = OffsiteStop::locus;
    const int64_t M = s.opt.s_mm;
    for (int read_no : {0, 1}) for (bool reverse : {false, true}) {
        CAPTURE(read_no); CAPTURE(reverse);
        // Beside the read: the window index holds the read exactly, but no placement covers the
        // site, so there are no candidates. The window search stops at its score cut (B + M, with
        // B = 0): every row below it was found.
        auto beside = s.search({locus + 79}, read_no, x.oriented(reverse), full_budget, s.opt);
        CHECK(beside.window.flags == 0);
        CHECK(beside.extra.rows.empty()); CHECK(beside.extra.flags == 0); CHECK(beside.extra.horizon == M + 1);
        CHECK(beside.genomic.flags == 0); CHECK(beside.genomic.audit == 0);
        CHECK(beside.genomic.c1 == 1); CHECK(beside.genomic.c2 == 0);
        // Under the read, which carries the ALT: the ALT placement is exact, and the one candidate.
        auto under_alt = s.search({locus + 10}, read_no, x.oriented(reverse, locus + 10, transversion(x.c1[locus + 10])),
                                  full_budget, s.opt, false);
        CHECK(under_alt.window.flags == 0);
        REQUIRE(under_alt.extra.rows.size() == 1); CHECK(under_alt.extra.horizon == M + 1);
        CHECK(under_alt.extra.rows[0].rb == s.mr.bns->anns[0].offset + locus);
        // Under the read at either end: the placement still covers its site. One base outside
        // either end: no placement of the read covers the site.
        for (int edge : {locus, locus + 29})
            CHECK(s.search({edge}, read_no, x.oriented(reverse), full_budget, s.opt, false).extra.rows.size() == 1);
        for (int edge : {locus - 1, locus + 30})
            CHECK(s.search({edge}, read_no, x.oriented(reverse), full_budget, s.opt, false).extra.rows.empty());
    }
    // Under the read, which carries the reference base: the window index holds only the ALT
    // placement, at one mismatch (B = M), so the window search is complete below 2M + 1. The
    // genomic search's best is the exact locus (0), which needs rows below M only: it completes,
    // and the candidate (the same locus) costs it no confidence.
    auto under_ref = s.search({locus + 10}, 1, x.oriented(false), full_budget, s.opt);
    CHECK(under_ref.window.flags == 0);
    REQUIRE(under_ref.extra.rows.size() == 1); CHECK(under_ref.extra.horizon == 2 * M + 1);
    CHECK(under_ref.genomic.flags == 0); CHECK(under_ref.genomic.audit == 0);
    CHECK(under_ref.genomic.c1 == 1); CHECK(under_ref.genomic.c2 == 0);
    // Two windows hold the read beside their sites. A lookup budget of one row binds the window
    // search in the read's best stratum: its horizon is 0, below every cost the read retains, so
    // the audit reports the genomic result incomplete with the window search's flags.
    auto bound = s.search({locus + 79, locus + 85}, 1, x.oriented(false), 1, s.opt);
    CHECK(bound.window.flags == ba::ALN_METH_BIND_BEST);
    CHECK(bound.extra.flags == ba::ALN_METH_BIND_BEST); CHECK(bound.extra.horizon == 0);
    CHECK(bound.genomic.flags == ba::ALN_METH_BIND_BEST);
    CHECK(bound.genomic.audit == ba::ALN_METH_AUDIT_HORIZON);
    // The same windows searched to completion leave the genomic result complete.
    auto unbound = s.search({locus + 79, locus + 85}, 1, x.oriented(false), full_budget, s.opt);
    CHECK(unbound.window.flags == 0); CHECK(unbound.extra.horizon == M + 1);
    CHECK(unbound.genomic.flags == 0); CHECK(unbound.genomic.audit == 0);
    CHECK(unbound.genomic.c1 == 1); CHECK(unbound.genomic.c2 == 0);
}

TEST_CASE("aln_known_snvs: duplicate copies of a flagged ALT-window search keep every row"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    const OffsiteStop &x = offsite();
    OffsiteSearch s;
    const int locus = OffsiteStop::locus;
    // Five windows hold the read: four beside their sites, and one over its site at locus + 10,
    // whose ALT the read carries (a site-covering row, a candidate for the main search). A two-row
    // lookup budget binds the window search: it is incomplete but keeps every row it found, which a
    // copy must not trim to its main hit (max_xa_hits 0 trims any trimmed result to it).
    OffsiteSearch::site_set_t &w = s.site_set({locus + 10, locus + 79, locus + 85, locus + 91, locus + 97});
    s.mr.known_snvs = &w.sites;
    ba::aln_meth_opt_t mo; mo.p_best = 2; mo.p_second = 0; ba::aln_meth_opt_finish(&mo);
    std::string converted = x.oriented(false, locus + 10, transversion(x.c1[locus + 10]));
    for (char &b : converted) if (b == 'C') b = 'T';
    const int n = 8;
    std::vector<std::pair<std::string, std::string>> fq_reads;
    for (int i = 0; i < n; ++i) fq_reads.push_back({"r" + std::to_string(i), converted});
    const std::string fq = write_fq(s.tmp.file("dups.fq"), fq_reads);
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    int got = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, n, &got, BWA_MODE_COMPREAD, 0);
    ba::bwa_seq_close(input);
    REQUIRE(got == n);
    ba::aln_meth_read_t single;
    ba::aln_meth_search_batch(w.windows.bwt, w.windows.mref, &mo, 1, reads, &s.opt, 1, 1, 0, 1, 0, nullptr, &single);
    REQUIRE(single.flags != 0); REQUIRE(single.hits.size() > 1); // the premise
    std::vector<ba::aln_meth_read_t> batch(n);
    ba::aln_dup_state_t dup;
    CHECK(ba::aln_meth_search_batch(w.windows.bwt, w.windows.mref, &mo, n, reads, &s.opt, 1, 1, 0, 1, 0, &dup,
                                    batch.data()) == n - 1);
    ba::aln_meth_extra_t want;
    ba::ks_meth_candidates(&w.windows, s.mr.bns, single, &want);
    REQUIRE(!want.rows.empty()); // the site-covering row
    // A hit as the copies must hold it: its place, counts and CIGAR.
    auto hit_key = [](const ba::aln_meth_read_t &r, const ba::aln_meth_hit_t &h) {
        return std::make_tuple(h.rid, h.pos, h.strand, h.hyp, h.span, h.cost, h.n_mm, h.n_gapo, h.n_gape, h.n_conv,
                               h.alt, std::vector<uint32_t>(ba::aln_meth_hit_cigar(r, h),
                                                            ba::aln_meth_hit_cigar(r, h) + h.n_cig));
    };
    for (int i = 0; i < n; ++i) {
        CAPTURE(i);
        CHECK(batch[i].flags == single.flags); CHECK(batch[i].horizon == single.horizon);
        REQUIRE(batch[i].hits.size() == single.hits.size());
        for (size_t h = 0; h < single.hits.size(); ++h) {
            CAPTURE(h);
            CHECK(hit_key(batch[i], batch[i].hits[h]) == hit_key(single, single.hits[h]));
        }
        ba::aln_meth_extra_t got_extra;
        ba::ks_meth_candidates(&w.windows, s.mr.bns, batch[i], &got_extra);
        REQUIRE(got_extra.rows.size() == want.rows.size());
        for (size_t r = 0; r < want.rows.size(); ++r) {
            CAPTURE(r);
            const ba::aln_meth_candidate_t &a = got_extra.rows[r], &b = want.rows[r];
            CHECK(a.rid == b.rid); CHECK(a.strand == b.strand); CHECK(a.hyp == b.hyp);
            CHECK(a.rb == b.rb); CHECK(a.re == b.re); CHECK(a.cig == b.cig);
        }
        CHECK(got_extra.horizon == want.horizon); CHECK(got_extra.flags == want.flags);
    }
    ba::bwa_free_read_seq(n, reads);
    s.mr.known_snvs = nullptr;
}

TEST_CASE("aln_known_snvs: a window batch owns duplicate payloads once and survives move and reuse"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    const OffsiteStop &x = offsite();
    OffsiteSearch s;
    const int locus = OffsiteStop::locus;
    auto &w = s.site_set({locus + 10, locus + 79, locus + 85, locus + 91, locus + 97});
    ba::aln_meth_opt_t mo; mo.p_best = 2; mo.p_second = 0; ba::aln_meth_opt_finish(&mo);
    ba::aln_opt_t o; ba::aln_opt_init(&o);
    o.gap = s.opt; o.gap.n_threads = 1; o.meth = &mo; o.meth_ref = &s.mr; o.ks_windows = &w.windows;
    o.max_xa_hits = 0;
    std::string alt = x.oriented(false, locus + 10, transversion(x.c1[locus + 10]));
    for (char &base : alt) if (base == 'C') base = 'T';
    std::vector<std::pair<std::string, std::string>> input;
    std::vector<int> source;
    for (int i = 0; i < 8; ++i) {
        const bool absent = i % 3 == 2;
        input.push_back({"r" + std::to_string(i), absent ? std::string(30, 'N') : alt});
        source.push_back(absent ? 2 : 0);
    }
    const auto fq = write_fq(s.tmp.file("arena.fq"), input);
    auto *stream = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(stream, (int)input.size(), &n, BWA_MODE_COMPREAD, 0);
    ba::bwa_seq_close(stream); REQUIRE(n == (int)input.size());
    ba::aln_meth_window_batch_t batch;
    ba::aln_dup_state_t dup;
    CHECK(ba::ks_meth_window_search(&o, n, reads, 1, 37, &dup, &batch) == n - 2);
    REQUIRE(batch.windows[0].flags != 0);
    REQUIRE(batch.windows[0].hits.size() > 1);
    REQUIRE(!batch.candidates(0).rows.empty());
    CHECK(batch.windows[2].main == -1);
    CHECK(batch.candidates(2).rows.empty());
    check_window_storage(o, reads, 37, source, batch);
    // Main-search compaction maps its second slot to original read 2. With main sharing off,
    // original duplicate 1 is searched too and must read window owner 0, not the empty slot 1.
    REQUIRE(batch.source[1] == 0);
    REQUIRE(batch.source[1] != 1);
    REQUIRE(!batch.candidates(1).rows.empty());
    REQUIRE(batch.candidates(1).horizon != batch.extra[1].horizon);
    REQUIRE(batch.candidates(1).flags != batch.extra[1].flags);
    s.mr.known_snvs = &w.sites;
    std::vector<ba::aln_meth_read_t> separate_main(n);
    CHECK(ba::ks_meth_search(&o, s.bwt, n, reads, 1, 37, 0, nullptr, nullptr, separate_main.data()) == 0);
    REQUIRE((separate_main[1].audit & ba::ALN_METH_AUDIT_HORIZON) != 0);
    REQUIRE(separate_main[1].flags != 0);
    for (bool share_main : {false, true}) for (bool share_window : {false, true}) {
        CAPTURE(share_main); CAPTURE(share_window);
        std::vector<ba::aln_meth_read_t> results(n);
        ba::aln_dup_state_t main_dup, window_dup;
        CHECK(ba::ks_meth_search(&o, s.bwt, n, reads, 1, 37, 0, share_main ? &main_dup : nullptr,
            share_window ? &window_dup : nullptr, results.data()) == (share_main ? n - 2 : 0));
        for (int i = 0; i < n; ++i) {
            CAPTURE(i);
            const auto &a = results[i], &b = separate_main[i];
            CHECK(std::make_tuple(a.main, a.c1, a.c2, a.flags, a.hyp, a.n_conv_moved, a.conv_gap) ==
                  std::make_tuple(b.main, b.c1, b.c2, b.flags, b.hyp, b.n_conv_moved, b.conv_gap));
            // Audit is work accounting: a main-search copy intentionally reports none. Every
            // searched read, including a window duplicate, must retain its source-horizon audit.
            CHECK(a.audit == (share_main && source[i] != i ? 0 : b.audit));
            REQUIRE(a.hits.size() == b.hits.size());
            for (size_t h = 0; h < a.hits.size(); ++h) {
                const auto &x = a.hits[h], &y = b.hits[h];
                auto key = [](const ba::aln_meth_hit_t &hit) {
                    return std::make_tuple(hit.pos, hit.span, hit.cost, hit.rid, hit.n_conv, hit.n_cig,
                        hit.strand, hit.hyp, hit.n_mm, hit.n_gapo, hit.n_gape, hit.alt, hit.n_mirror);
                };
                CHECK(key(x) == key(y));
                const auto *xc = ba::aln_meth_hit_cigar(a, x), *yc = ba::aln_meth_hit_cigar(b, y);
                CHECK(std::vector<uint32_t>(xc, xc + x.n_cig) == std::vector<uint32_t>(yc, yc + y.n_cig));
            }
        }
    }
    const auto retained = batch.candidates(0);
    ba::aln_meth_window_batch_t moved = std::move(batch);
    // Reusing the moved-from owner for another batch must not invalidate the retained arena.
    ba::aln_dup_state_t fresh;
    CHECK(ba::ks_meth_window_search(&o, 1, reads + 2, 1, 100, &fresh, &batch) == 0);
    check_window_storage(o, reads + 2, 100, {0}, batch);
    CHECK(batch.candidates(0).rows.empty());
    ba::bwa_free_read_seq(n, reads);
    std::vector<ba::aln_meth_read_t>().swap(moved.windows);
    check_window_candidates(moved.candidates(0), retained);
    check_window_candidates(moved.candidates(1), retained);
    // Destruction of one owner must not release another batch's candidate paths.
    batch = ba::aln_meth_window_batch_t();
    check_window_candidates(moved.candidates(3), retained);
}

TEST_CASE("aln_known_snvs: window searches draw best-cost loci for representatives and duplicates"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"ks_arena_draw"};
    bwa_tests::StderrCapture quiet;
    bool first_worse = false;
    SUBCASE("equal-best loci use the representative's ordinal") {}
    SUBCASE("the first coordinate is worse than the later best locus") { first_worse = true; }
    uint32_t state = 271828;
    const std::string reference = aln_test::lcg_dna(state, 40);
    std::string query = reference;
    query[20] = transversion(reference[20]);
    // The ALT makes both 40M loci exact unless c1 also has a transversion at base 10.
    // Then coordinate order is cost 3 followed by cost 0; both fit the generator's B + M cut.
    // Only the converted window index is built; no full-reference index or repeat scan is needed.
    bntann1_t ann[2] = {};
    ann[0].name = const_cast<char *>("c1"); ann[1].name = const_cast<char *>("c2");
    for (int rid = 0; rid < 2; ++rid) { ann[rid].len = 40; ann[rid].offset = 40 * rid; }
    bntseq_t bns = {}; bns.n_seqs = 2; bns.anns = ann; bns.l_pac = 80;
    std::vector<uint8_t> pac(21, 0);
    for (int k = 0; k < 80; ++k) {
        const char base = first_worse && k == 10 ? transversion(reference[10]) : reference[k % 40];
        pac[k >> 2] |= (uint8_t)(std::string("ACGT").find(base) << ((~k & 3) << 1));
    }
    ba::ks_sites_t sites; sites.by_contig.resize(2); sites.n_sites = 2;
    for (auto &contig : sites.by_contig)
        contig.push_back({20, (uint8_t)std::string("ACGT").find(reference[20]),
                            (uint8_t)std::string("ACGT").find(query[20])});
    ba::ks_windows_t windows;
    REQUIRE(ba::ks_windows_build(&sites, &bns, pac.data(), 1, 1, &windows) == 0);
    ba::aln_meth_ref_t original; original.bns = &bns; original.pac = pac.data();
    ba::aln_meth_opt_t mo; mo.m.meth_mode = 1;
    mo.m.meth_scoring = MEM_METH_SCORING_GENOMIC; mo.m.meth_mapq = MEM_METH_MAPQ_SCORING;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_opt_t o; ba::aln_opt_init(&o);
    o.meth = &mo; o.meth_ref = &original; o.ks_windows = &windows;
    o.gap.fnr = -1; o.gap.max_diff = first_worse ? 1 : 0; o.gap.max_gapo = 0;
    o.gap.seed_len = 1024; o.gap.n_threads = 1;
    REQUIRE(o.gap.s_mm == 3);
    const int n = 16;
    const int64_t ord = 77;
    std::vector<std::pair<std::string, std::string>> input;
    for (int i = 0; i < n; ++i) input.push_back({"r" + std::to_string(i), query});
    input.push_back({"absent", std::string(40, 'N')});
    input.push_back({"absent_copy", std::string(40, 'N')});
    const int total = (int)input.size();
    const auto fq = write_fq(tmp.file("r.fq"), input);
    auto *stream = ba::bwa_seq_open(fq.c_str()); int count = 0;
    auto *reads = ba::bwa_read_seq(stream, total, &count, BWA_MODE_COMPREAD, 0);
    ba::bwa_seq_close(stream); REQUIRE(count == total);
    ba::aln_meth_window_batch_t batch; ba::aln_dup_state_t dup;
    CHECK(ba::ks_meth_window_search(&o, total, reads, 1, ord, &dup, &batch) == total - 2);
    const auto &owner = batch.windows[0];
    REQUIRE(owner.flags == 0);
    REQUIRE(owner.hits.size() == 2);
    REQUIRE(owner.hits[0].cost == (first_worse ? 3 : 0));
    REQUIRE(owner.hits[1].cost == 0);
    REQUIRE(owner.hits[0].n_mm == (first_worse ? 1 : 0));
    REQUIRE(owner.hits[1].n_mm == 0);
    REQUIRE(owner.hits[0].rid == 0); REQUIRE(owner.hits[1].rid == 1);
    REQUIRE(owner.hits[0].pos == 0); REQUIRE(owner.hits[1].pos == 40);
    // Independent ordinal oracle: seed setup advances SplitMix64 once; the second reservoir
    // item consumes the next output and replaces the first iff it is even. No production RNG
    // or redraw helper is called to obtain the expected index.
    auto expected = [&](int64_t ordinal) {
        if (first_worse) return 1; // only the later locus is best, so no RNG output is consumed
        const uint64_t step = 0x9e3779b97f4a7c15ULL;
        uint64_t rng = (uint64_t)windows.mref->bns->seed * step ^ ((uint64_t)ordinal << 1 | 1ULL);
        rng += step;
        uint64_t z = (rng += step);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        z ^= z >> 31;
        return z % 2 == 0 ? 1 : 0;
    };
    REQUIRE(expected(77) == 1); // index 0 cannot accidentally satisfy the representative's draw
    REQUIRE(expected(73) == (first_worse ? 1 : 0));
    auto hit_key = [](const ba::aln_meth_read_t &r, const ba::aln_meth_hit_t &h) {
        const auto *cigar = ba::aln_meth_hit_cigar(r, h);
        return std::make_tuple(h.pos, h.span, h.cost, h.rid, h.n_conv, h.n_cig, h.strand, h.hyp,
                              h.n_mm, h.n_gapo, h.n_gape, h.alt, h.n_mirror,
                              std::vector<uint32_t>(cigar, cigar + h.n_cig));
    };
    auto check_main = [&](const ba::aln_meth_read_t &result, const ba::aln_meth_read_t &storage, int want) {
        CHECK(result.main == want);
        REQUIRE(result.main >= 0);
        REQUIRE((size_t)result.main < storage.hits.size());
        const auto &hit = storage.hits[result.main];
        // Length first: hit_key reads n_cig CIGAR words, from the arena when n_cig > 1.
        REQUIRE(hit.n_cig == 1); REQUIRE(owner.hits[want].n_cig == 1);
        CHECK(hit_key(storage, hit) == hit_key(owner, owner.hits[want]));
        CHECK(hit.rid == want); CHECK(hit.pos == (bwtint_t)(40 * want));
        CHECK(hit.cost == 0); CHECK(hit.span == 40); CHECK(hit.n_mm == 0);
        CHECK(hit.n_gapo == 0); CHECK(hit.n_gape == 0);
        CHECK(*ba::aln_meth_hit_cigar(storage, hit) == 40u << 4);
    };
    std::set<int> expected_loci;
    for (int i = 0; i < n; ++i) expected_loci.insert(expected(ord + i));
    REQUIRE(expected_loci.size() == (first_worse ? 1u : 2u));
    std::set<int> selected_loci;
    for (int i = 0; i < n; ++i) {
        CAPTURE(i);
        CHECK(batch.source[i] == 0);
        // A duplicate's main indexes the representative's hits, not its own empty vector.
        check_main(batch.windows[i], owner, expected(ord + i));
        selected_loci.insert(owner.hits[batch.windows[i].main].rid);
    }
    CHECK(selected_loci == expected_loci);
    for (int64_t ordinal : {73, 77}) {
        CAPTURE(ordinal);
        ba::aln_meth_read_t single;
        CHECK(ba::aln_meth_search_batch(windows.bwt, windows.mref, &mo, 1, reads, &o.gap, 1, 1,
                                        ordinal, 1, o.max_xa_hits, nullptr, &single) == 0);
        REQUIRE(single.hits.size() == owner.hits.size());
        for (size_t h = 0; h < owner.hits.size(); ++h)
            CHECK(hit_key(single, single.hits[h]) == hit_key(owner, owner.hits[h]));
        check_main(single, single, expected(ordinal));
    }
    CHECK(batch.source[n] == n); CHECK(batch.source[n + 1] == n);
    CHECK(batch.windows[n].main == -1); CHECK(batch.windows[n].hits.empty());
    CHECK(batch.windows[n + 1].main == -1); CHECK(batch.windows[n + 1].hits.empty());
    ba::aln_meth_read_t absent;
    CHECK(ba::aln_meth_search_batch(windows.bwt, windows.mref, &mo, 1, reads + n, &o.gap, 1, 1,
                                    ord + n, 1, o.max_xa_hits, nullptr, &absent) == 0);
    CHECK(absent.main == -1); CHECK(absent.hits.empty());
    std::vector<int> source(n, 0);
    source.push_back(n); source.push_back(n);
    check_window_storage(o, reads, ord, source, batch);
    ba::bwa_free_read_seq(total, reads);
    ba::ks_windows_free(&windows);
}

TEST_CASE("aln_known_snvs: ks_meth_search passes the window rows, horizon and flags to the genomic search"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    const OffsiteStop &x = offsite();
    OffsiteSearch s;
    const int locus = OffsiteStop::locus;
    ba::aln_opt_t o; ba::aln_opt_init(&o); o.gap = s.opt; o.gap.n_threads = 1;
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
    o.meth = &mo; o.meth_ref = &s.mr;
    auto run_search = [&](const std::vector<int> &site_pos, const std::string &bases) {
        OffsiteSearch::site_set_t &w = s.site_set(site_pos);
        s.mr.known_snvs = o.known_snvs = &w.sites; o.ks_windows = &w.windows;
        ba::bwa_seq_t *reads = s.read(bases, 1);
        ba::aln_meth_read_t res;
        ba::ks_meth_search(&o, s.bwt, 1, reads, 1, 0, 0, nullptr, nullptr, &res);
        ba::bwa_free_read_seq(1, reads);
        s.mr.known_snvs = nullptr;
        return res;
    };
    // The site beside the read, and the site under it: the read stops at its exact locus on its
    // own cuts instead of spending the lookup budget on the copies, as the direct searches do.
    for (int site : {locus + 79, locus + 10}) {
        CAPTURE(site);
        const auto direct = s.search({site}, 1, x.oriented(false), full_lookup_budget(), s.opt);
        const auto res = run_search({site}, x.oriented(false));
        CHECK(res.flags == 0); CHECK(res.audit == 0); CHECK(res.c1 == 1); CHECK(res.c2 == 0);
        CHECK(res.n_lookups == direct.genomic.n_lookups);
        CHECK(res.n_lookups < full_lookup_budget());
    }
    // (That a flagged window search's read loses the neutral tie-break is pinned in test_aln_meth.cpp,
    // where TAPS neutral scoring makes the difference visible.)
}

TEST_CASE("aln_known_snvs: conservative downstream counting excludes both conversion-source alleles"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    // This recipe belongs to downstream counting, not the aligner's R/A/H or twin semantics.
    auto old_recipe = [](const ba::ks_vote_t &v, int mapq, int same, int twin_mapq) {
        return (v.allele == 'R' || v.allele == 'A') && mapq >= 20 && same == 1 && twin_mapq >= 20
            && v.away <= v.max_diff - 1;
    };
    for (int hyp : {0, 1}) for (bool cpg : {false, true})
        for (int context : {0, 1, 2, 3}) { // active, wrong neighbor, ambiguous neighbor, boundary
        const uint8_t source = hyp ? 1 : 2, target = hyp ? 3 : 0;
        for (int kind : {0, 1, 2}) {
            const uint8_t refbase = kind == 2 ? (hyp ? 0 : 1) : kind == 1 ? target : source;
            const uint8_t altbase = kind == 2 ? (hyp ? 2 : 3) : kind == 1 ? source : (hyp ? 0 : 3);
            const int p = context == 3 ? (hyp ? 19 : 0) : 10;
            const int neighbor = hyp ? p + 1 : p - 1;
            uint8_t pac[5] = {}; const uint8_t context_base = hyp ? 2 : 1;
            auto set = [&](int i, uint8_t b) { pac[i / 4] |= b << ((3 - i % 4) * 2); };
            set(p, refbase);
            if (neighbor >= 0 && neighbor < 20) set(neighbor, context == 1 ? 0 : context_base);
            bntann1_t ann = {}; ann.name = const_cast<char *>("c1"); ann.len = 20;
            bntamb1_t amb = {}; amb.offset = neighbor; amb.len = 1;
            bntseq_t bns = {}; bns.n_seqs = 1; bns.anns = &ann; bns.l_pac = 20;
            if (context == 2) { bns.n_holes = 1; bns.ambs = &amb; }
            ba::ks_sites_t sites; sites.by_contig = {{{p, refbase, altbase}}};
            auto *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 2;
            // Independent downstream context rule: same contig, no N in either CpG base.
            const bool active = !cpg || (context == 0);
            const bool exclude = active && (refbase == source || altbase == source);
            for (uint8_t observed : {refbase, altbase}) {
                uint8_t seq[20] = {}; seq[p] = observed;
                ba::bwa_seq_t s = {}; s.len = s.clip_len = 20; s.type = BWA_TYPE_UNIQUE; s.seq = seq;
                std::vector<ba::ks_vote_t> votes;
                ba::ks_site_votes(&sites, &bns, opt, &s, -1, hyp, &votes, pac, cpg);
                REQUIRE(votes.size() == 1);
                CHECK(votes[0].conv == active);
                // Placeable literal source can be informative even when its counterpart is hidden.
                const bool old_count = old_recipe(votes[0], 37, 1, 37);
                // The documented rule, applied to the observed vote: drop it when the conversion
                // applies at the site (conv) and either site allele is the conversion source.
                REQUIRE(votes[0].site != nullptr);
                const bool rule_excludes = votes[0].conv && (votes[0].site->ref == source || votes[0].site->alt == source);
                CHECK(rule_excludes == exclude); // against the fixture's own expectation
                const bool count = !rule_excludes && old_count;
                if (exclude) CHECK_FALSE(count);
                else CHECK(count); // unchanged inactive-context and nonsource R/A controls
                if (active && kind == 1) {
                    CHECK(votes[0].allele == (observed == target ? 'H' : 'A'));
                    CHECK(old_count == (observed == source));
                }
            }
            free(opt);
        }
    }
    // Actual alignments reproduce the C>A paralog and complementary G>T observation asymmetry.
    bwa_tests::TempDir tmp{"ks_counting"}; const std::string dir = tmp.path();
    uint32_t state = 7731; std::string genome = aln_test::lcg_dna(state, 1000); genome[210] = 'C';
    std::string paralog = genome; paralog[210] = 'T';
    bwa_tests::StderrCapture quiet;
    for (bool ga : {false, true}) {
        const std::string prefix = tmp.unique_file(ga ? ".ga.fa" : ".ct.fa");
        REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", ga ? revcomp(genome) : genome},
                                                 {"c2", ga ? revcomp(paralog) : paralog}}));
        build_meth_index(prefix);
        std::string a = genome.substr(200, 35); a[10] = 'A';
        const std::string fq = write_fq(dir + "/r.fq", {{"ref", genome.substr(200, 35)}, {"alt", a}});
        const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", ga ? 790 : 211, ga ? 'G' : 'C', ga ? "T" : "A")});
        const std::string sam = dir + "/out.sam";
        // The REF read's retained C (G) also matches the paralog's T (A) once converted, so the
        // default conversion-blind MAPQ is 0 (the scoring MAPQ kept in YQ:i); the ALT read's A
        // (T) is no conversion, so it keeps its MAPQ. The checks below read the scoring MAPQ.
        REQUIRE(run({"--meth", "--known-snvs", vcf, "-n", "2", "-o", "0", "-f", sam, prefix, fq}) == 0);
        {
            const auto blind = records(slurp(sam));
            REQUIRE(blind.size() == 2);
            CHECK(blind[0][4] == "0"); CHECK(tag(blind[0], "YQ:i:") == "YQ:i:23");
            CHECK(blind[1][4] == "23"); CHECK(tag(blind[1], "YQ:i:").empty());
        }
        REQUIRE(run({"--meth", "--meth-mapq", "scoring", "--known-snvs", vcf, "-n", "2", "-o", "0", "-f", sam,
                     prefix, fq}) == 0);
        require_records(slurp(sam), {"ref", "alt"}, false);
        const auto rec = records(slurp(sam));
        for (int i = 0; i < 2; ++i) {
            CHECK(rec[i][2] == "c1"); CHECK(rec[i][3] == (ga ? "766" : "201"));
            CHECK(rec[i][4] == "23"); CHECK(rec[i][5] == "35M");
            CHECK(tag(rec[i], "XG:Z:") == (ga ? "XG:Z:GA" : "XG:Z:CT"));
            const std::string site = ga ? "c1:790:G>T" : "c1:211:C>A";
            CHECK(tag(rec[i], "XV:Z:") == "XV:Z:" + site + (i ? ",A,0,2,0,0" : ",R,0,2,1,23"));
            // An independent consumer interprets the numeric twin fields as placement only.
            const std::string xv = tag(rec[i], "XV:Z:");
            const size_t last = xv.rfind(','), prior = xv.rfind(',', last - 1);
            const bool old_count = std::stoi(rec[i][4]) >= 20 && xv.substr(prior + 1, last - prior - 1) == "1"
                && std::stoi(xv.substr(last + 1)) >= 20;
            CHECK(old_count == (i == 0));
            const bool source_present = ga ? site.find("G>") != std::string::npos : site.find("C>") != std::string::npos;
            CHECK_FALSE((old_count && !source_present)); // both alleles excluded, without altering tags
        }
    }
    // TAPS/CpG: the literal source is identifiable ALT, but the target observation is hidden.
    genome[210] = 'T'; genome[211] = 'G';
    for (bool ga : {false, true}) {
        const std::string prefix = tmp.unique_file(ga ? ".tapsga.fa" : ".tapsct.fa");
        REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", ga ? revcomp(genome) : genome}}));
        build_meth_index(prefix);
        std::string alt = genome.substr(200, 35); alt[10] = 'C';
        const std::string fq = write_fq(dir + "/taps.fq", {{"ref", genome.substr(200, 35)}, {"alt", alt}});
        const std::string vcf = write_vcf(dir + "/taps.vcf", {row("c1", ga ? 790 : 211, ga ? 'A' : 'T', ga ? "G" : "C")});
        const std::string sam = dir + "/taps.sam";
        REQUIRE(run({"--meth=taps", "--meth-context", "cpg", "--known-snvs", vcf, "-n", "2", "-o", "0", "-f", sam, prefix, fq}) == 0);
        require_records(slurp(sam), {"ref", "alt"}, false);
        const auto rec = records(slurp(sam));
        for (int i = 0; i < 2; ++i) {
            CHECK(rec[i][3] == (ga ? "766" : "201")); CHECK(rec[i][4] == "37"); CHECK(rec[i][5] == "35M");
            CHECK(tag(rec[i], "XG:Z:") == (ga ? "XG:Z:GA" : "XG:Z:CT"));
            const std::string site = ga ? "c1:790:A>G" : "c1:211:T>C";
            CHECK(tag(rec[i], "XV:Z:") == "XV:Z:" + site + (i ? ",A,0,2,1,37" : ",H,0,2,NA,NA"));
            const std::string xv = tag(rec[i], "XV:Z:");
            const bool old_count = xv.find(",A,0,2,1,37") != std::string::npos;
            CHECK(old_count == (i == 1));
            const char source = ga ? 'G' : 'C';
            const bool excluded = site.back() == source; // active CpG in either allele context
            CHECK_FALSE((old_count && !excluded));
        }
    }
    // Saved C>A/paralog observation pattern: both actual reads MAPQ23, but only C's A twin passes.
    ba::ks_vote_t literal_c = {}, literal_a = {}; literal_c.allele = 'R'; literal_a.allele = 'A';
    literal_c.max_diff = literal_a.max_diff = 2;
    CHECK(old_recipe(literal_c, 23, 1, 23)); CHECK_FALSE(old_recipe(literal_a, 23, 0, 0));
    const bool ct_source_exclusion = true; // C>A on active CT: exclude BOTH, not just the bad twin.
    CHECK_FALSE((!ct_source_exclusion && old_recipe(literal_c, 23, 1, 23)));
    CHECK_FALSE((!ct_source_exclusion && old_recipe(literal_a, 23, 0, 0)));
}

TEST_CASE("aln_known_snvs: overlapping mates swap the same site in plain and methylation twins"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_overlap"}; const std::string dir = tmp.path();
    uint32_t state = 76323;
    std::string c1 = aln_test::lcg_dna(state, 1000); c1[500] = 'A';
    std::string c2 = aln_test::lcg_dna(state, 100) + c1.substr(475, 55) + aln_test::lcg_dna(state, 100);
    c2[125] = 'G';
    const std::string prefix = tmp.unique_file();
    FILE *fp = fopen(prefix.c_str(), "w"); REQUIRE(fp != nullptr);
    fprintf(fp, ">c1\n%s\n>c2\n%s\n", c1.c_str(), c2.c_str()); REQUIRE(fclose(fp) == 0);
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    build_meth_index(prefix);
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", 501, 'A', "G")});
    bwa_tests::StderrCapture quiet;
    for (bool meth : {false, true}) {
        std::vector<std::vector<std::string>> result[2];
        for (int swapped = 0; swapped < 2; ++swapped) {
            std::string fq[2];
            for (int end = 0; end < 2; ++end) {
                const int beg = end ? 490 : 480;
                std::string read = c1.substr(beg, 35);
                if (swapped) read[500 - beg] = 'G'; // independent oracle swaps BOTH input mates
                if (meth) for (char &b : read) if (b == 'C') b = 'T';
                if (end) read = revcomp(read);
                fq[end] = write_fq(dir + "/r" + std::to_string(end) + ".fq", {{"r", read}});
            }
            const std::string sam = dir + "/" + std::to_string(swapped) + ".sam";
            std::vector<std::string> args{"--known-snvs", vcf, "-n", "2", "-l", "1024", "-f", sam};
            if (meth) args.push_back("--meth");
            args.insert(args.end(), {prefix, fq[0], fq[1]}); REQUIRE(run(args) == 0);
            require_records(slurp(sam), {"r"}, true); result[swapped] = records(slurp(sam));
        }
        for (int end = 0; end < 2; ++end) {
            const auto &original = result[0][end], &oracle = result[1][end];
            REQUIRE(original[2] == "c1"); REQUIRE(std::stoi(original[4]) > 0);
            const bool same = !(std::stoi(oracle[1]) & 4) && oracle[2] == original[2]
                && ((std::stoi(oracle[1]) ^ std::stoi(original[1])) & 16) == 0
                && std::abs(std::stoi(oracle[3]) - std::stoi(original[3])) <= 5;
            CHECK_FALSE(same); CHECK(oracle[4] == "0");
            const std::string xv = tag(original, "XV:Z:");
            CHECK(xv == "XV:Z:c1:501:A>G,R,0,2," + std::to_string(same) + "," + oracle[4]);
        }
    }
}

TEST_CASE("aln_known_snvs: paired end under --meth, an over-budget ALT mate is placed and pairs"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsMethIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    // Unmethylated directional fragments from c1[400, 600): read 1 is the fragment's start with
    // every C read as T, read 2 the reverse complement of its end. The site is the first A or T in
    // c1[495, 505) with G as its ALT (no conversion explains either base on read 1's strand).
    int q = 495;
    while (q < 505 && x.c1[q] != 'A' && x.c1[q] != 'T') ++q;
    REQUIRE(q < 505);
    const char ref = x.c1[q], alt = 'G';
    auto conv = [](std::string s) { for (char &c : s) if (c == 'C') c = 'T'; return s; };
    const std::string fq1 = dir + "/m1.fq", fq2 = dir + "/m2.fq";
    FILE *f1 = fopen(fq1.c_str(), "w"), *f2 = fopen(fq2.c_str(), "w");
    REQUIRE(f1 != nullptr);
    REQUIRE(f2 != nullptr);
    auto pair = [&](const std::string &name, std::string frag) {
        const std::string r1 = conv(frag).substr(0, 25), r2 = revcomp(conv(frag).substr(frag.size() - 25));
        fprintf(f1, "@%s\n%s\n+\n%s\n", name.c_str(), r1.c_str(), std::string(25, 'I').c_str());
        fprintf(f2, "@%s\n%s\n+\n%s\n", name.c_str(), r2.c_str(), std::string(25, 'I').c_str());
    };
    for (int p = 400, i = 0; p + 65 <= 600; p += 5, ++i) pair("bg" + std::to_string(i), x.c1.substr(p, 55 + i % 11));
    // "own": the ALT plus two mismatches (bases no conversion explains) in read 1: three
    // differences against the reference, over a 25-base read's budget of 2; two with the ALT.
    const int beg = q - 10;
    std::string frag = x.c1.substr(beg, 60);
    frag[10] = alt;
    int n_mm = 0;
    for (int k = 0; k < 25 && n_mm < 2; ++k)
        if (k != 10 && k % 7 == 3 && (frag[k] == 'A' || frag[k] == 'G')) frag[k] = frag[k] == 'A' ? 'G' : 'A', ++n_mm;
    REQUIRE(n_mm == 2);
    pair("own", frag);
    REQUIRE(fclose(f1) == 0);
    REQUIRE(fclose(f2) == 0);
    const std::string vcf = write_vcf(dir + "/m.vcf", {row("c1", q + 1, ref, std::string(1, alt))});
    const std::string stock = dir + "/m.stock.sam", ks = dir + "/m.ks.sam";
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"--meth", "-f", stock, x.prefix, fq1, fq2}) == 0);
    const int ks_rc = run({"--meth", "--known-snvs", vcf, "-f", ks, x.prefix, fq1, fq2});
    REQUIRE(ks_rc == 0);
    const auto s = records(slurp(stock)), k = records(slurp(ks));
    REQUIRE(s.size() == k.size());
    std::vector<std::string> names;
    for (int i = 0; i < 28; ++i) names.push_back("bg" + std::to_string(i));
    names.push_back("own");
    require_records(slurp(stock), names, true); require_records(slurp(ks), names, true);
    const size_t n = s.size();
    for (size_t i = 0; i + 2 < n; ++i) { // background: unchanged apart from XV on reads over the site
        std::vector<std::string> ki = k[i];
        if (ki.back().rfind("XV:Z:", 0) == 0) ki.pop_back();
        CHECK(ki == s[i]);
    }
    REQUIRE(k[n - 2][0] == "own");
    CHECK((std::stoi(s[n - 2][1]) & 4) != 0);       // stock: unmapped
    CHECK((std::stoi(k[n - 2][1]) & 0x16) == 0x2);  // credited: forward, in a proper pair
    CHECK(k[n - 2][3] == std::to_string(beg + 1));
    const std::string site = "c1:" + std::to_string(q + 1) + ":" + ref + ">" + alt;
    // Independent ungapped CT oracle: literal MD includes conversions, NM does not.
    // Both mates see the same converted fragment in reference orientation.
    auto expected = [&](int end) {
        const int start = beg + (end ? 35 : 0);
        const std::string aligned = conv(frag).substr(end ? 35 : 0, 25);
        const std::string genome = x.c1.substr(start, 25);
        int literal_nm = 0, nm = 0;
        const std::string md = md_of(genome, aligned, &literal_nm);
        std::string xm(25, '.');
        for (int i = 0; i < 25; ++i) {
            const char rb = genome[i], qb = aligned[i];
            if (rb != qb && !(rb == 'C' && qb == 'T')) ++nm;
            if (rb != 'C' || (qb != 'C' && qb != 'T')) continue;
            const char context = x.c1[start + i + 1] == 'G' ? 'z'
                : x.c1[start + i + 2] == 'G' ? 'x' : 'h';
            xm[i] = qb == 'C' ? context - 'a' + 'A' : context;
        }
        CHECK(nm == (end ? 0 : 3));
        std::vector<std::string> record = {"own", end ? "147" : "99", "c1", std::to_string(start + 1), "60",
            "25M", "=", std::to_string(beg + (end ? 1 : 36)), end ? "-60" : "60", aligned,
            std::string(25, 'I'), "XT:A:U", "NM:i:" + std::to_string(nm), end ? "SM:i:37" : "SM:i:25",
            "AM:i:25", "X0:i:1", "X1:i:0", "MD:Z:" + md, end ? "XR:Z:GA" : "XR:Z:CT", "XG:Z:CT", "XM:Z:" + xm};
        if (!end) record.push_back("XV:Z:" + site + ",A,2,2,1,60");
        return record;
    };
    CHECK(k[n - 2] == expected(0));
    CHECK(k[n - 1] == expected(1));
}

TEST_CASE("aln_known_snvs: with -e, a gap's extensions are not differences, as in the gap search"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // -e clears BWA_MODE_GAPE: the gap search then counts a gap as one difference whatever its
    // length, and the ALT-window cuts and XV:Z's `away` must count it the same way.
    bwa_tests::TempDir tmp{"ks_gape"};
    const std::string dir = tmp.path(), prefix = tmp.unique_file();
    uint32_t st = 4242;
    const std::string a = aln_test::lcg_dna(st, 600), b0 = aln_test::lcg_dna(st, 100);
    // "tie": its exact copy is a[100, 140); c2 holds it again with 5 extra reference bases after
    // its 20th base and a site (REF not the read's base, ALT the read's base) under its 31st base.
    const std::string tie = a.substr(100, 40), extra = "GATCA";
    std::string c2 = b0 + tie.substr(0, 20) + extra + tie.substr(20) + aln_test::lcg_dna(st, 100);
    const int site2 = 100 + 20 + 5 + 10; // 0-based, under tie[30]
    c2[site2] = other(tie[30]);
    // "del": a[450, 493) with a[470, 473) deleted (one gap open, two extensions), over a site at
    // a[460] where the read carries REF. (Its window, a[300, 600), does not hold "tie"'s exact copy,
    // which would end the window search at that copy before it reached c2's gapped hit.)
    const std::string del = a.substr(450, 20) + a.substr(473, 20);
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", a}, {"c2", c2}}));
    {
        bwa_tests::StderrCapture quiet;
        REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    }
    const std::string vcf = write_vcf(dir + "/gape.vcf", {row("c1", 461, a[460], std::string(1, other(a[460]))),
                                                          row("c2", site2 + 1, c2[site2], std::string(1, tie[30]))});
    const std::string fq = write_fq(dir + "/gape.fq", {{"tie", tie}, {"del", del}});
    SUBCASE("the ALT-window cuts") {
        // -O 0 -E 0: the deletion is free, so c2's ALT-credited placement (one gap: one
        // difference) ties c1's exact one in score, and the difference cut (the exact best's 0, plus
        // one) keeps it. Counting the gap's four extensions too would drop it.
        const std::string out = dir + "/tie.sam";
        bwa_tests::StderrCapture capture;
        REQUIRE(run({"--known-snvs", vcf, "-n", "2", "-e", "5", "-O", "0", "-E", "0", "-l", "1024", "-f", out,
                     prefix, fq}) == 0);
        const auto r = records(slurp(out));
        REQUIRE(r.size() == 2);
        REQUIRE(r[0][0] == "tie");
        CHECK(tag(r[0], "X0:i:") == "X0:i:2"); // was 1: the 5-base gap counted as five differences
        CHECK(r[0][4] == "0");
    }
    SUBCASE("XV:Z's away") {
        const std::string out = dir + "/del.sam";
        bwa_tests::StderrCapture capture;
        REQUIRE(run({"--known-snvs", vcf, "-n", "2", "-e", "3", "-l", "1024", "-f", out, prefix, fq}) == 0);
        const auto r = records(slurp(out));
        REQUIRE(r.size() == 2);
        REQUIRE(r[1][0] == "del");
        REQUIRE(r[1][5].find("3D") != std::string::npos); // placed with the deletion
        const std::string site = std::string("c1:461:") + a[460] + ">" + other(a[460]);
        CHECK(tag(r[1], "XV:Z:").rfind("XV:Z:" + site + ",R,1,2,", 0) == 0); // was away 3
    }
}

TEST_CASE("aln_known_snvs: under --meth-context cpg a converted base counts as its allele only at a CpG"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    FMI_search fmi(x.prefix.c_str());
    fmi.load_index(/*load_pac=*/true, 1, /*build_seed_jump=*/false);
    const bntseq_t *bns = fmi.idx->bns;
    const uint8_t *pac = fmi.idx->pac;
    auto *opt = bwa_aln::gap_init_opt();
    // A C>A site at c1[p]; a 25-base forward read on the C->T strand (hyp 1) over it, from c1[p - 10].
    auto votes = [&](int p, char read_base, int cpg, std::vector<uint8_t> *twin) {
        bwa_aln::ks_sites_t sites;
        sites.by_contig.assign(bns->n_seqs, {});
        sites.by_contig[0] = {{p, 1, 0}};
        sites.n_sites = 1;
        std::vector<uint8_t> seq(25);
        for (int i = 0; i < 25; ++i) seq[i] = nst_nt4_table[(int)x.c1[p - 10 + i]];
        seq[10] = nst_nt4_table[(int)read_base];
        bwa_aln::bwa_seq_t s{};
        s.seq = seq.data();
        s.len = 25;
        s.type = BWA_TYPE_UNIQUE;
        s.pos = (bwtint_t)(p - 10);
        std::vector<bwa_aln::ks_vote_t> v;
        const int first = bwa_aln::ks_site_votes(&sites, bns, opt, &s, -1, /*hyp=*/1, &v, pac, cpg);
        REQUIRE(v.size() == 1);
        if (twin && first == 0) bwa_aln::ks_twin_seq(&s, v[0], 1, twin);
        return v[0].allele;
    };
    int p_cpg = -1, p_plain = -1; // a C followed by G, and a C followed by another base
    for (int p = 20; p < 500 && (p_cpg < 0 || p_plain < 0); ++p) {
        if (x.c1[p] != 'C') continue;
        if (x.c1[p + 1] == 'G' && p_cpg < 0) p_cpg = p;
        else if (x.c1[p + 1] != 'G' && x.c1[p - 1] != 'C' && p_plain < 0) p_plain = p;
    }
    REQUIRE(p_cpg > 0);
    REQUIRE(p_plain > 0);
    CHECK(votes(p_plain, 'T', 0, nullptr) == 'R'); // --meth-context all: the conversion of a REF C
    CHECK(votes(p_plain, 'T', 1, nullptr) == 'O'); // cpg: a mismatch, as the alignment scores it
    CHECK(votes(p_cpg, 'T', 1, nullptr) == 'R');
    CHECK(votes(p_plain, 'C', 1, nullptr) == 'R');
    // The twin of an ALT read swaps the REF C in; it reads as T only where it would convert.
    std::vector<uint8_t> twin;
    CHECK(votes(p_cpg, 'A', 1, &twin) == 'A');
    REQUIRE(twin.size() == 25);
    CHECK(twin[10] == 3);
    twin.clear();
    CHECK(votes(p_plain, 'A', 1, &twin) == 'A');
    REQUIRE(twin.size() == 25);
    CHECK(twin[10] == 1);
    twin.clear();
    CHECK(votes(p_plain, 'A', 0, &twin) == 'A');
    REQUIRE(twin.size() == 25);
    CHECK(twin[10] == 3);
    free(opt);
}

TEST_CASE("aln_known_snvs: trimmed votes retain the search budget and twins retain only searched bases"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt = ba::gap_init_opt();
    opt->fnr = 0.04;
    bntann1_t ann = {}; ann.name = const_cast<char *>("c;:,%1"); ann.len = 100;
    bntseq_t bns = {}; bns.n_seqs = 1; bns.anns = &ann; bns.l_pac = 100;
    ba::ks_sites_t sites; sites.by_contig = {{{10, 0, 1}}};
    ba::bwa_seq_t s = {}; s.len = s.full_len = 80; s.clip_len = 25; s.type = BWA_TYPE_UNIQUE;
    std::vector<uint8_t> seq(80, 0); s.seq = seq.data();
    ba::bwa_cigar_t cigar[2] = {__cigar_create(FROM_M, 25), __cigar_create(FROM_S, 55)};
    s.cigar = cigar; s.n_cigar = 2;
    for (int strand : {0, 1}) {
        s.strand = strand;
        if (strand) { std::fill(seq.begin(), seq.end(), 3); cigar[0] = __cigar_create(FROM_S, 55); cigar[1] = __cigar_create(FROM_M, 25); }
        std::vector<ba::ks_vote_t> votes;
        REQUIRE(ba::ks_site_votes(&sites, &bns, opt, &s, -1, -1, &votes) == 0);
        REQUIRE(votes.size() == 1);
        CHECK(votes[0].max_diff == ba::bwa_cal_maxdiff(25, BWA_AVG_ERR, opt->fnr));
        std::vector<uint8_t> twin;
        ba::ks_twin_seq(&s, votes[0], -1, &twin);
        REQUIRE(twin.size() == 25);
        CHECK(twin[strand ? 14 : 10] == (strand ? 2 : 1));
        std::string xv;
        ba::ks_format_xv(&bns, votes, 0, 1, 37, &xv);
        CHECK(xv.find("c%3B%3A%2C%251:") == 0);
    }
    free(opt);
}

TEST_CASE("aln_known_snvs: listed pairing retains the selected duplicate's reference span"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x;
    FMI_search fmi(x.prefix.c_str());
    fmi.load_index(/*load_pac=*/true, 1, /*build_seed_jump=*/false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::bwa_seq_t a = {}, b = {};
    a.type = b.type = BWA_TYPE_UNIQUE;
    a.full_len = a.clip_len = a.len = b.full_len = b.clip_len = b.len = 50;
    a.c1 = b.c1 = 1; a.mapQ = b.mapQ = a.seQ = b.seQ = 37;
    a.pos = 1000; b.pos = 1100; b.strand = 1;
    ba::bwa_seq_t *seqs[2] = {&a, &b};
    std::vector<ba::pe_hit_t> h[2] = {{{1000, 0, 0, 0, 0, 0, 0}},
        {{1100, 1, 3, 1, 0, 0, 0}, {1100, 1, 0, 0, 0, 0, 20}}};
    const std::vector<ba::pe_hit_t> *hits[2] = {h, h + 1};
    auto *pe = ba::bwa_init_pe_opt(); auto *gap = ba::gap_init_opt();
    pe->ref_span_insert = 1; pe->n_multi = pe->N_multi = 0;
    ba::isize_info_t ii = {}; ii.avg = -1;
    // Grouping resolves an empty SA batch even when both ends use listed hits.
    ba::bwa_pe_pair(fmi.idx->bns, bwt, 1, seqs, &ii, pe, gap, hits);
    CHECK(b.ref_shift == 20);
    ba::bwt_destroy(bwt);
    free(pe); free(gap);
}

TEST_CASE("aln_known_snvs: listed extra hits keep the primary's start on the other strand"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x;
    FMI_search fmi(x.prefix.c_str());
    fmi.load_index(/*load_pac=*/true, 1, /*build_seed_jump=*/false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::bwa_seq_t a = {}, b = {};
    a.type = b.type = BWA_TYPE_UNIQUE;
    a.full_len = a.clip_len = a.len = b.full_len = b.clip_len = b.len = 50;
    a.c1 = b.c1 = 1; a.c2 = 1; a.mapQ = b.mapQ = a.seQ = b.seQ = 37;
    a.pos = 1000; b.pos = 1100; b.strand = 1;
    ba::bwa_seq_t *seqs[2] = {&a, &b};
    // End 0's primary is (1000, +); (1000, -) is an alternative at the same start.
    std::vector<ba::pe_hit_t> h[2] = {{{1000, 0, 0, 0, 0, 0, 0}, {1000, 1, 3, 1, 0, 0, 0}},
        {{1100, 1, 0, 0, 0, 0, 0}}};
    const std::vector<ba::pe_hit_t> *hits[2] = {h, h + 1};
    auto *pe = ba::bwa_init_pe_opt(); auto *gap = ba::gap_init_opt();
    pe->n_multi = pe->N_multi = 3;
    ba::isize_info_t ii = {}; ii.avg = -1;
    ba::bwa_pe_pair(fmi.idx->bns, bwt, 1, seqs, &ii, pe, gap, hits);
    CHECK(a.pos == 1000); CHECK((int)a.strand == 0);
    REQUIRE(a.n_multi == 1);
    CHECK(a.multi[0].pos == 1000); CHECK((int)a.multi[0].strand == 1); CHECK((int)a.multi[0].mm == 1);
    free(a.multi); free(b.multi);
    ba::bwt_destroy(bwt);
    free(pe); free(gap);
}

TEST_CASE("aln_known_snvs: twins use trimmed bases for single ends and paired mate copies"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsMethIndex x;
    bwa_tests::TempDir tmp{"ks_trim"}; const std::string dir = tmp.path();
    int p = 480; while (x.c1[p] == 'C') ++p;
    const char ref = x.c1[p], alt = other(ref, 'C');
    const std::string vcf = write_vcf(dir + "/sites.vcf", {row("c1", p + 1, ref, std::string(1, alt))});
    auto ct = [](std::string s) { for (char &b : s) if (b == 'C') b = 'T'; return s; };
    // A 70-base fragment: read 1 covers the site with REF, read 2 is the fragment's last 35 bases.
    const std::string f1 = x.c1.substr(p - 10, 35), f2 = x.c1.substr(p + 25, 35);
    auto fq = [&](const std::string &path, const std::string &read, bool trim) {
        FILE *fp = fopen(path.c_str(), "w"); REQUIRE(fp != nullptr);
        const std::string bases = read + (trim ? std::string(55, 'N') : "");
        const std::string qual = std::string(35, 'I') + (trim ? std::string(55, '!') : "");
        fprintf(fp, "@r\n%s\n+\n%s\n", bases.c_str(), qual.c_str()); REQUIRE(fclose(fp) == 0);
    };
    const std::string site = "XV:Z:c1:" + std::to_string(p + 1) + ":" + ref + ">" + alt + ",R,0,2,1,";
    for (bool meth : {false, true}) for (bool paired : {false, true}) for (bool trim : {false, true}) {
        CAPTURE(meth); CAPTURE(paired); CAPTURE(trim);
        const std::string a = dir + "/a.fq", b = dir + "/b.fq", sam = dir + "/out.sam";
        fq(a, meth ? ct(f1) : f1, trim); fq(b, revcomp(meth ? ct(f2) : f2), trim);
        std::vector<std::string> args = {"-q", "20", "-f", sam, x.prefix, a};
        if (meth) args.insert(args.begin(), "--meth");
        args.insert(args.begin(), {"--known-snvs", vcf});
        if (paired) args.push_back(b);
        REQUIRE(run(args) == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == (paired ? 2 : 1));
        INFO(slurp(sam));
        // Both reads are exact and unique. The 70-base fragment pairs at the searched length (35)
        // but not at the untrimmed one (90), which pairing's minimum outer span uses: a trimmed
        // pair stays unpaired, single-end MAPQ 37, and its ALT twin pair must pair alike.
        const int mapq = paired && !trim ? 60 : 37;
        CHECK(rec[0][3] == std::to_string(p - 9));
        CHECK(rec[0][4] == std::to_string(mapq));
        CHECK(tag(rec[0], "XV:Z:") == site + std::to_string(mapq));
    }
}

TEST_CASE("aln_known_snvs: excluded ALT spans cannot raise the insert-size floor"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    ba::bwa_seq_t ends[2][31] = {};
    uint8_t excluded[31] = {};
    for (int i = 0; i < 31; ++i) {
        ends[0][i].pos = i * 1000;
        ends[1][i].pos = i * 1000 + 130 + i % 11;
        for (int j = 0; j < 2; ++j) ends[j][i].len = 50, ends[j][i].mapQ = 37;
    }
    ends[1][30].ref_shift = 10000;
    ends[0][30].mapQ = ends[1][30].mapQ = 0;
    excluded[30] = 1;
    ba::bwa_seq_t *seqs[2] = {ends[0], ends[1]};
    ba::isize_info_t ii = {};
    REQUIRE(ba::infer_isize(31, seqs, &ii, 1e-5, 100000, nullptr, 0, false, true, excluded) == 0);
    CHECK(ii.avg > 0);
    CHECK(ba::infer_isize(31, seqs, &ii, 1e-5, 100000, nullptr, 0, false, true) == -1);
}

TEST_CASE("aln_known_snvs: XV escapes delimiters in contig names"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bntann1_t ann = {}; ann.name = const_cast<char *>("c;:,%1");
    bntseq_t bns = {}; bns.anns = &ann;
    bwa_aln::ks_site_t site = {10, 0, 1};
    bwa_aln::ks_vote_t vote = {}; vote.site = &site; vote.rid = 0; vote.allele = 'R'; vote.max_diff = 2;
    std::string xv;
    bwa_aln::ks_format_xv(&bns, {vote}, 0, 1, 37, &xv);
    CHECK(xv == "c%3B%3A%2C%251:11:A>C,R,0,2,1,37");
}

TEST_CASE("aln_known_snvs: rejected junction rows cannot produce a credited merge with no best hit"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x;
    FMI_search fmi(x.prefix.c_str());
    fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::ks_sites_t sites; sites.by_contig.resize(fmi.idx->bns->n_seqs);
    sites.by_contig[0] = {{499, (uint8_t)nst_nt4_table[(int)x.c1[499]], 0}};
    sites.n_sites = 1;
    ba::ks_windows_t w;
    REQUIRE(ba::ks_windows_build(&sites, fmi.idx->bns, fmi.idx->pac, 1, 0, &w) == 0);
    ba::bwt_aln1_t main = {}, win = {};
    auto row_at = [](const ba::bwt_t *b, const bntseq_t *bns, int64_t pos, int span) {
        for (ba::bwtint_t r = 0; r <= b->seq_len; ++r) {
            int strand;
            if ((int64_t)ba::bwa_sa2pos(bns, b, r, span, &strand) == pos && strand == 0) return r;
        }
        return (ba::bwtint_t)-1;
    };
    main.k = (ba::bwtint_t)-1;
    for (ba::bwtint_t r = 0; r <= bwt->seq_len; ++r)
        if (ba::bwt_sa(bwt, r) == (ba::bwtint_t)fmi.idx->bns->l_pac - 10) main.k = r;
    main.l = main.k;
    win.k = win.l = row_at(w.bwt, w.bns, 150, 20);
    REQUIRE(main.k != (ba::bwtint_t)-1); REQUIRE(win.k != (ba::bwtint_t)-1);
    win.score = 3; win.n_mm = 1;
    ba::bwa_seq_t s = {}; s.len = 20; s.n_aln = 1; s.aln = &main;
    uint8_t seq[20] = {}; s.seq = seq;
    ba::gap_opt_t *opt = ba::gap_init_opt();
    int64_t alt = -1;
    const int status = bwa_tests::run_in_child([&] {
        const auto result = ba::ks_override(&w, fmi.idx->bns, bwt, opt, 0, &s, &win, 1, false, &alt);
        _exit(result == ba::KS_INCOMPLETE ? 0 : 2);
    });
    REQUIRE(WIFEXITED(status)); CHECK(WEXITSTATUS(status) == 0);
    ba::ks_windows_free(&w); ba::bwt_destroy(bwt); free(opt);
}

TEST_CASE("aln_known_snvs: a main row joining two contigs neither ties nor stays the primary"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x;
    FMI_search fmi(x.prefix.c_str());
    fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    const bntseq_t *bns = fmi.idx->bns;
    ba::ks_sites_t sites; sites.by_contig.resize(bns->n_seqs);
    sites.by_contig[0] = {{499, (uint8_t)nst_nt4_table[(int)x.c1[499]], 0}};
    sites.n_sites = 1;
    ba::ks_windows_t w;
    REQUIRE(ba::ks_windows_build(&sites, bns, fmi.idx->pac, 1, 0, &w) == 0);
    auto row_at = [](const ba::bwt_t *b, const bntseq_t *n, int64_t pos, int span) {
        for (ba::bwtint_t r = 0; r <= b->seq_len; ++r) {
            int strand;
            if ((int64_t)ba::bwa_sa2pos(n, b, r, span, &strand) == pos && strand == 0) return r;
        }
        return (ba::bwtint_t)-1;
    };
    // The main search's row reads across the c1/c2 junction, at the same score as the ALT hit.
    const int64_t join = (int64_t)bns->anns[1].offset - 10;
    REQUIRE(!ba::ks_span_in_contig(bns, join, 20, join));
    ba::bwt_aln1_t main = {}, win = {};
    main.k = main.l = row_at(bwt, bns, join, 20);
    win.k = win.l = row_at(w.bwt, w.bns, 150, 20);
    REQUIRE(main.k != (ba::bwtint_t)-1); REQUIRE(win.k != (ba::bwtint_t)-1);
    main.score = win.score = 3; main.n_mm = win.n_mm = 1;
    ba::bwa_seq_t s = {}; s.len = 20; s.n_aln = 1; s.aln = &main;
    uint8_t seq[20] = {}; s.seq = seq;
    // The stock primary is the joining row.
    s.type = BWA_TYPE_UNIQUE; s.pos = (ba::bwtint_t)join; s.strand = 0;
    ba::gap_opt_t *opt = ba::gap_init_opt();
    int64_t alt = -1;
    REQUIRE(ba::ks_override(&w, bns, bwt, opt, 0, &s, &win, 1, false, &alt) == ba::KS_CREDITED);
    CHECK((int64_t)s.pos != join);
    CHECK(ba::ks_span_in_contig(bns, (int64_t)s.pos, 20, (int64_t)s.pos));
    CHECK(alt >= 0);
    CHECK((int)s.c1 == 1);
    CHECK((int)s.c2 == 0);
    CHECK((int)s.type == BWA_TYPE_UNIQUE);
    ba::ks_windows_free(&w); ba::bwt_destroy(bwt); free(opt);
}

TEST_CASE("aln_known_snvs: -f naming the --known-snvs file, by path or hard link, is refused before writing"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    const std::string vcf = write_vcf(dir + "/alias.vcf", {row("c1", 500, x.c1[499], std::string(1, other(x.c1[499])))});
    const std::string link = dir + "/alias.link.vcf";
    unlink(link.c_str());
    REQUIRE(::link(vcf.c_str(), link.c_str()) == 0);
    const std::string before = slurp(vcf);
    for (const std::string &out : {vcf, link}) {
        CAPTURE(out);
        bwa_tests::StderrCapture capture;
        CHECK(run({"--known-snvs", vcf, "-f", out, x.prefix, x.fq}) == 1);
        CHECK(capture.text().find("-f '" + out + "' is the --known-snvs file") != std::string::npos);
        CHECK(slurp(vcf) == before);
    }
}

TEST_CASE("aln_known_snvs: --known-snvs and a read file cannot both be standard input"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    // The sites are read to the end before the reads, which would find standard input empty.
    for (const std::vector<std::string> &reads : {std::vector<std::string>{"-"},
                                                  std::vector<std::string>{"-", x.fq},
                                                  std::vector<std::string>{x.fq, "-"}}) {
        CAPTURE(reads.size());
        std::vector<std::string> args = {"--known-snvs", "-", "-f", dir + "/stdin.sam", x.prefix};
        args.insert(args.end(), reads.begin(), reads.end());
        bwa_tests::StderrCapture capture;
        CHECK(run(args) == 1);
        CHECK(capture.text().find("can stand for only one of --known-snvs and the read files") != std::string::npos);
    }
}

TEST_CASE("aln_known_snvs: -f naming the --known-snvs file on standard input is refused and the sites are kept"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF and output, removed when it ends
    const char ref = x.c1[100], alt = ref == 'A' ? 'G' : 'A'; // a valid site: c1:101 is its REF
    const std::string vcf = write_vcf(scratch.path() + "/sites.vcf", {row("c1", 101, ref, std::string(1, alt))});
    const std::string before = slurp(vcf), out = scratch.path() + "/out.sam";
    // Runs aln with the VCF on standard input for --known-snvs -, writing -f `to`.
    auto run_piped = [&](const std::string &to, std::string *err) {
        const int saved = dup(STDIN_FILENO);
        REQUIRE(saved >= 0);
        const int fd = open(vcf.c_str(), O_RDONLY);
        REQUIRE(fd >= 0);
        REQUIRE(dup2(fd, STDIN_FILENO) == STDIN_FILENO);
        close(fd);
        int rc;
        {
            bwa_tests::StderrCapture capture;
            rc = run({"--known-snvs", "-", "-f", to, x.prefix, x.fq});
            *err = capture.text();
        }
        REQUIRE(dup2(saved, STDIN_FILENO) == STDIN_FILENO);
        close(saved);
        return rc;
    };
    // -f naming the file on standard input: opening it would truncate the sites before they are read
    std::string err;
    CHECK(run_piped(vcf, &err) == 1);
    CHECK(err.find("is the --known-snvs file") != std::string::npos);
    CHECK(slurp(vcf) == before);
    // a piped VCF with a separate output file still runs
    INFO(err);
    CHECK(run_piped(out, &err) == 0);
    CHECK(slurp(vcf) == before);
    CHECK(!records(slurp(out)).empty());
}

TEST_CASE("aln_known_snvs: a run that ends with exit() leaves nothing under TMPDIR"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // Exec only this case: a plain fork inherits other tests' worker TLS and OpenMP state.
    // This deliberately non-unwinding child does not leak-check; its ASAN memory checks and
    // the parent runner's full leak check remain enabled. Real exit() handlers must still run.
    const char *child_root = getenv("BWA_TEST_KS_EXIT_ROOT");
    const char *child_prefix = getenv("BWA_TEST_KS_EXIT_PREFIX");
    if (child_root && child_prefix) {
        if (setenv("TMPDIR", child_root, 1) != 0) _exit(4);
        FMI_search fmi(child_prefix);
        fmi.load_index(/*load_pac=*/true, 1, /*build_seed_jump=*/false);
        bwa_aln::ks_sites_t sites;
        sites.by_contig.assign(fmi.idx->bns->n_seqs, {});
        sites.by_contig[0] = {{300, 0, 1}};
        sites.n_sites = 1;
        bwa_aln::ks_windows_t w;
        if (bwa_aln::ks_windows_build(&sites, fmi.idx->bns, fmi.idx->pac, 1, 0, &w) != 0) _exit(2);
        if (w.fmi == nullptr) _exit(3);
        // A status of its own: a failed index load also ends with exit(1), before any window index.
        exit(42);
    }
    REQUIRE(child_root == nullptr);
    REQUIRE(child_prefix == nullptr);
    KsIndex x;
    bwa_tests::TempDir tmp{"ks_exit"};
    const std::string root = tmp.path();
    const std::string executable = doctest::getContextOptions()->binary_name.c_str();
    const char *asan_env = getenv("ASAN_OPTIONS");
    const bool had_asan = asan_env != nullptr;
    const std::string old_asan = asan_env ? asan_env : "";
    const std::string asan = old_asan + ":detect_leaks=0";
    // Prepare the environment before fork, while worker/library locks are safe to use.
    REQUIRE(setenv("BWA_TEST_KS_EXIT_ROOT", root.c_str(), 1) == 0);
    REQUIRE(setenv("BWA_TEST_KS_EXIT_PREFIX", x.prefix.c_str(), 1) == 0);
    REQUIRE(setenv("ASAN_OPTIONS", asan.c_str(), 1) == 0);
    fflush(nullptr);
    const pid_t child = fork();
    if (child == 0) {
        const char *args[] = {executable.c_str(),
            "--test-case=aln_known_snvs: a run that ends with exit() leaves nothing under TMPDIR",
            "--no-colors", nullptr};
        execvp(args[0], const_cast<char *const *>(args));
        _exit(127);
    }
    REQUIRE(unsetenv("BWA_TEST_KS_EXIT_ROOT") == 0);
    REQUIRE(unsetenv("BWA_TEST_KS_EXIT_PREFIX") == 0);
    if (had_asan) REQUIRE(setenv("ASAN_OPTIONS", old_asan.c_str(), 1) == 0);
    else REQUIRE(unsetenv("ASAN_OPTIONS") == 0);
    REQUIRE(child > 0);
    int status = 0;
    REQUIRE(waitpid(child, &status, 0) == child);
    REQUIRE(WIFEXITED(status));
    REQUIRE(WEXITSTATUS(status) == 42); // 1: index load failed; 2-4: setup failed; 127: exec failed
    std::vector<std::string> left;
    DIR *d = opendir(root.c_str());
    REQUIRE(d != nullptr);
    for (struct dirent *e; (e = readdir(d)) != nullptr;)
        if (strcmp(e->d_name, ".") != 0 && strcmp(e->d_name, "..") != 0) left.push_back(e->d_name);
    closedir(d);
    CHECK(left.empty());
}

TEST_CASE("aln_known_snvs: mate rescue lists the sites of every contig its range crosses"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bntseq_t *bns = bns_restore(x.prefix.c_str());
    REQUIRE(bns != nullptr);
    REQUIRE(bns->n_seqs == 3);
    bwa_aln::ks_sites_t sites;
    sites.by_contig.assign(3, {});
    // c1 is 600 bp; c2 starts at packed 600 and c3 after c2.
    sites.by_contig[0] = {{590, 0, 1}, {599, 2, 3}};
    sites.by_contig[1] = {{10, 1, 2}, {(int64_t)bns->anns[1].len - 1, 3, 0}};
    sites.by_contig[2] = {{5, 0, 1}};
    sites.n_sites = 5;
    const bwa_aln::ks_rescue_ctx_t ctx = {&sites, bns};
    const int64_t c2 = bns->anns[1].offset, c3 = bns->anns[2].offset;
    std::vector<std::pair<int64_t, uint8_t>> got;
    bwa_aln::ks_rescue_sites(&ctx, 580, 620, &got);
    CHECK(got == std::vector<std::pair<int64_t, uint8_t>>{{590, 1}, {599, 3}, {c2 + 10, 2}});
    got.clear();
    bwa_aln::ks_rescue_sites(&ctx, 595, c3 + 6, &got); // c1's tail, all of c2, c3's head
    CHECK(got == std::vector<std::pair<int64_t, uint8_t>>{{599, 3}, {c2 + 10, 2}, {c3 - 1, 0}, {c3 + 5, 1}});
    got.clear();
    bwa_aln::ks_rescue_sites(&ctx, 591, 599, &got); // between sites
    CHECK(got.empty());
    bns_destroy(bns);
}

TEST_CASE("aln_known_snvs: --meth mate rescue lists only its anchor contig's sites"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bntseq_t *bns = bns_restore(x.prefix.c_str());
    REQUIRE(bns != nullptr);
    REQUIRE(bns->n_seqs == 3);
    // c1's last 40 bases hold more site alleles than the cap; c2 has one site near its start.
    bwa_aln::ks_sites_t sites;
    sites.by_contig.assign(3, {});
    for (int64_t p = 560; p < 600; ++p) sites.by_contig[0].push_back({p, 0, 1});
    REQUIRE(sites.by_contig[0].size() > KS_RESCUE_MAX_SITES);
    sites.by_contig[1] = {{10, 1, 2}};
    sites.n_sites = (int64_t)sites.by_contig[0].size() + 1;
    bwa_aln::aln_meth_ref_t ref;
    ref.bns = bns;
    ref.known_snvs = &sites;
    const int64_t c2 = bns->anns[1].offset;
    // A window from c1's tail into c2's head (a reverse anchor near c2's start): c1's sites would
    // fill the cap and c2's site, the only one rescue can use, would never be tried.
    std::vector<int64_t> keys;
    {
        bwa_tests::StderrCapture capture; // over the cap: the once-per-run warning
        bwa_aln::aln_meth_window_sites(ref, 550, (int)(c2 + 50 - 550), &keys);
    }
    CHECK(keys.size() == (size_t)KS_RESCUE_MAX_SITES);
    CHECK(std::find(keys.begin(), keys.end(), bwa_aln::aln_site_key(c2 + 10, 2)) == keys.end());
    bwa_aln::aln_meth_window_sites(ref, 550, (int)(c2 + 50 - 550), &keys, /*rid=*/1);
    CHECK(keys == std::vector<int64_t>{bwa_aln::aln_site_key(c2 + 10, 2)});
    // and the forward case: a window from c1 running past its end lists c1's sites only
    bwa_aln::aln_meth_window_sites(ref, 595, 30, &keys, /*rid=*/0);
    CHECK(keys == std::vector<int64_t>{bwa_aln::aln_site_key(595, 1), bwa_aln::aln_site_key(596, 1), bwa_aln::aln_site_key(597, 1),
                                       bwa_aln::aln_site_key(598, 1), bwa_aln::aln_site_key(599, 1)});
    bwa_aln::aln_meth_window_sites(ref, c2 + 20, 30, &keys, /*rid=*/0); // wholly outside the contig
    CHECK(keys.empty());
    bns_destroy(bns);
}

TEST_CASE("aln_known_snvs: a range over more site alleles than the cap lists the first ones and warns once"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bntseq_t *bns = bns_restore(x.prefix.c_str());
    REQUIRE(bns != nullptr);
    bwa_aln::ks_sites_t sites;
    sites.by_contig.assign((size_t)bns->n_seqs, {});
    for (int k = 0; k <= KS_RESCUE_MAX_SITES; ++k) sites.by_contig[0].push_back({100 + k, 0, 1});
    sites.n_sites = KS_RESCUE_MAX_SITES + 1;
    const bwa_aln::ks_rescue_ctx_t ctx = {&sites, bns};
    bwa_aln::ks_site_cap_warned() = false;
    const std::string warning = "more than " + std::to_string(KS_RESCUE_MAX_SITES) + " site alleles";
    // Each call's stderr on its own, so the once-only latch cannot hide which call warned.
    auto call = [&](int64_t end, std::vector<std::pair<int64_t, uint8_t>> *got) -> std::string {
        bwa_tests::StderrCapture capture;
        got->clear();
        bwa_aln::ks_rescue_sites(&ctx, 100, end, got);
        return capture.text();
    };
    std::vector<std::pair<int64_t, uint8_t>> got, expected;
    for (int k = 0; k < KS_RESCUE_MAX_SITES; ++k) expected.emplace_back(100 + k, 1);
    const std::string at_cap = call(100 + KS_RESCUE_MAX_SITES, &got); // exactly the cap
    CAPTURE(at_cap);
    CHECK(got == expected);
    CHECK(at_cap.find(warning) == std::string::npos);
    for (int pass = 0; pass < 2; ++pass) {
        CAPTURE(pass);
        const std::string err = call(200, &got);
        CAPTURE(err);
        CHECK(got == expected);
        const size_t at = err.find(warning);
        if (pass == 0) {
            CHECK(at != std::string::npos); // the first call over the cap warns
            CHECK(err.find(warning, at + 1) == std::string::npos); // once
        } else {
            CHECK(at == std::string::npos); // and later calls do not
        }
    }
    bns_destroy(bns);
}

TEST_CASE("aln_known_snvs: at a multi-allelic site, the other ALT's vote counts against the credited ALT"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    // Site c1:500 with both non-REF bases a1 < a2 as ALTs. The read is c1[484, 516) carrying a2 and
    // nothing else: credited with a2 it has no differences, so every vote's `away` is 0 (the site's
    // own base is never counted), whichever ALT the vote names.
    const char ref = x.c1[499];
    std::string alts;
    for (char c : {'A', 'C', 'G', 'T'})
        if (c != ref) alts += c;
    const char a1 = alts[0], a2 = alts[1];
    std::string read = x.c1.substr(484, 32);
    read[15] = a2;
    const std::string fq = write_fq(dir + "/multi.fq", {{"m", read}});
    const std::string vcf = write_vcf(dir + "/multi.vcf", {row("c1", 500, ref, std::string(1, a1) + "," + a2)});
    const std::string out = dir + "/multi.sam";
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"--known-snvs", vcf, "-f", out, x.prefix, fq}) == 0);
    const auto k = records(slurp(out));
    REQUIRE(k.size() == 1);
    // Forward at its locus, unique: NM 1 and MD against the reference, XM 0 with a2 credited.
    const expect_t e = expect_fwd("m", x.c1, 485, read);
    REQUIRE(e.nm == 1);
    const std::vector<std::string> want = {"m", "0", "c1", "485", "37", "32M", "*", "0", "0", read,
        std::string(32, 'I'), "XT:A:U", e.f[11], "X0:i:1", "X1:i:0", "XM:i:0", "XO:i:0", "XG:i:0", e.f[12],
        std::string("XV:Z:c1:500:") + ref + ">" + a1 + ",O,0,2,NA,NA;c1:500:" + ref + ">" + a2 + ",A,0,2,1,37"};
    CHECK(k[0] == want);
}

TEST_CASE("aln_known_snvs: a plain read is credited exactly when its longest placement fits the ALT window"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsIndex x;
    bwa_tests::TempDir scratch{"ks_case"};
    const std::string dir = scratch.path();
    // A read from c1[420, ...) carrying a transversion ALT at c1:500. A 321-base window guarantees
    // containment of every site-covering placement spanning at most 161 bases (some longer ones
    // also fit). The longest placement is the read length plus a base per allowed gap open and
    // extension. At -o 1 -e 6 (the defaults) a 154-base read fits
    // (154 + 1 + 6 = 161) and is credited (XM 0 with the ALT); at -o 2 -e 6 only 153 bases fit, and
    // a 154-base read, whose two-gap placements could overhang the window, keeps its stock record
    // (XM 1).
    const char ref = x.c1[499];
    const char alt = std::string("CATG")[std::string("ACGT").find(ref)];
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", 500, ref, std::string(1, alt))});
    struct case_t { int len; const char *o; bool credited; };
    for (const case_t c : {case_t{154, "1", true}, case_t{155, "1", false}, case_t{153, "2", true},
                           case_t{154, "2", false}}) {
        CAPTURE(c.len); CAPTURE(c.o);
        std::string read = x.c1.substr(420, c.len);
        read[79] = alt;
        const std::string fq = write_fq(dir + "/r.fq", {{"r", read}});
        const std::string out = dir + "/out.sam";
        bwa_tests::StderrCapture quiet;
        REQUIRE(run({"--known-snvs", vcf, "-o", c.o, "-f", out, x.prefix, fq}) == 0);
        const auto k = records(slurp(out));
        REQUIRE(k.size() == 1);
        CHECK(k[0][2] == "c1"); CHECK(k[0][3] == "421");
        CHECK(tag(k[0], "XM:i:") == (c.credited ? "XM:i:0" : "XM:i:1"));
        CHECK(tag(k[0], "XV:Z:").find(std::string(",A,0,")) != std::string::npos);
    }
}

TEST_CASE("aln_known_snvs: --meth evaluates every ALT of a multi-allelic site"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsMethIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    // An unmethylated read 1 (every C read as T) from c1[q - 10, q + 15), where c1[q] is A or T,
    // with ALTs C and G there. The read carries G, the second ALT, plus two A<->G mismatches: three
    // differences against the reference and with C credited, over a 25-base read's budget
    // of 2; two with G credited.
    int q = 495;
    while (q < 505 && x.c1[q] != 'A' && x.c1[q] != 'T') ++q;
    REQUIRE(q < 505);
    const char ref = x.c1[q];
    const int beg = q - 10;
    std::string read = x.c1.substr(beg, 25);
    read[10] = 'G';
    int n_mm = 0;
    for (int k = 0; k < 25 && n_mm < 2; ++k)
        if (k != 10 && k % 7 == 3 && (read[k] == 'A' || read[k] == 'G')) read[k] = read[k] == 'A' ? 'G' : 'A', ++n_mm;
    REQUIRE(n_mm == 2);
    for (char &c : read)
        if (c == 'C') c = 'T';
    const std::string fq = write_fq(dir + "/mm.fq", {{"g", read}});
    const std::string vcf = write_vcf(dir + "/mm.vcf", {row("c1", q + 1, ref, "C,G")});
    const std::string stock = dir + "/mm.stock.sam", out = dir + "/mm.sam";
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"--meth", "-f", stock, x.prefix, fq}) == 0);
    REQUIRE(run({"--meth", "--known-snvs", vcf, "-f", out, x.prefix, fq}) == 0);
    const auto s = records(slurp(stock)), k = records(slurp(out));
    REQUIRE(s.size() == 1);
    REQUIRE(k.size() == 1);
    CHECK((std::stoi(s[0][1]) & 4) != 0); // stock: unmapped
    CHECK(k[0][1] == "0");
    CHECK(k[0][2] == "c1");
    CHECK(k[0][3] == std::to_string(beg + 1));
    const std::string site = "c1:" + std::to_string(q + 1) + ":" + ref + ">";
    CHECK(k[0][4] == "25"); // two mismatches with G credited, the budget (with C, or no ALT, three)
    // The C vote is another base, two differences away with G credited; the REF twin (two
    // mismatches) lands on the same locus at MAPQ 25.
    CHECK(tag(k[0], "XV:Z:") == "XV:Z:" + site + "C,O,2,2,NA,NA;" + site + "G,A,2,2,1,25");
}

TEST_CASE("aln_known_snvs: ALT-aware mate rescue keeps a trial only if it fits the fragment and is not tied elsewhere"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    // A forward anchor at [1000, 1030): under --short-insert its reverse mate must start at or
    // after 1000 and end at or after 1030.
    ba::bwa_seq_t anchor;
    memset(&anchor, 0, sizeof anchor);
    anchor.pos = 1000, anchor.len = 30, anchor.strand = 0;
    ba::pe_opt_t *popt = ba::bwa_init_pe_opt();
    ba::bwa_cigar_t m30 = __cigar_create(FROM_M, 30);
    auto trial = [&](int64_t beg, int score) { return ba::pe_rescue_trial_t{&m30, 1, 0, beg, score, -1, 0}; };
    // a trial whose window's best score ties at two loci: no alignment, only that score
    auto tied = [&](int score) { return ba::pe_rescue_trial_t{nullptr, 0, 0, 0, 0, -1, score}; };
    for (int short_insert : {0, 1}) {
        CAPTURE(short_insert);
        popt->short_insert = short_insert;
        // the reference trial fits; a better ALT trial starts before the anchor
        std::vector<ba::pe_rescue_trial_t> t = {trial(1010, 20), trial(990, 25)};
        CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == (short_insert ? 0 : 1));
        // nothing fits
        t = {trial(990, 20), trial(995, 25)};
        CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == (short_insert ? -1 : 1));
    }
    popt->short_insert = 0;
    // equal best at overlapping loci: the first stands (the same placement found again)
    std::vector<ba::pe_rescue_trial_t> t = {trial(1010, 20), trial(1010, 20), trial(1015, 20)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == 0);
    // trial order, not position, picks among them: a later trial that starts earlier does not win
    t = {trial(1015, 20), trial(1010, 20)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == 0);
    // equal best at loci that do not overlap: ambiguous, as one window's equal best is
    t = {trial(1010, 20), trial(1100, 20)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == -1);
    t = {trial(1010, 18), trial(1100, 20), trial(1200, 20)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == -1);
    // Each later interval overlaps the first, but the later intervals are disjoint.
    t = {trial(100, 20), trial(75, 20), trial(125, 20)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == -1);
    // a better trial clears an earlier tie
    t = {trial(1010, 20), trial(1100, 20), trial(1200, 22)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == 2);
    // trials without an alignment are skipped
    t = {{nullptr, 0, 0, 0, 0, -1, 0}, trial(1100, 20)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == 1);
    // a trial tied in its own window at the pick's score or above leaves the mate ambiguous, in
    // either order (the reference window tied and an ALT one unique, or the reverse)
    t = {tied(20), trial(1100, 20)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == -1);
    t = {trial(1100, 20), tied(20)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == -1);
    t = {trial(1100, 20), tied(25)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == -1);
    // a uniquely better trial stands
    t = {tied(20), trial(1100, 21)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == 1);
    // and a tie alone rescues nothing
    t = {tied(20)};
    CHECK(ba::aln_rescue_pick(t.data(), (int)t.size(), &anchor, popt) == -1);
    free(popt);
}

namespace {

// Two sites 5 bases apart on c1, at positions p1 and p1 + 5 (0-based) whose REF is A, G or T,
// for --meth read 1 (C->T): no conversion explains REF or ALT there.
struct TwoSites {
    int p1 = -1, p2 = -1;
    char r1 = 0, r2 = 0;
    std::string not_c(char ref) const // the bases other than ref and C, in order
    {
        std::string s;
        for (char c : {'A', 'G', 'T'})
            if (c != ref) s += c;
        return s;
    }
    explicit TwoSites(const std::string &c1)
    {
        for (int i = 460; i < 520 && p1 < 0; ++i)
            if (c1[i] != 'C' && c1[i + 5] != 'C') p1 = i;
        REQUIRE(p1 >= 0);
        p2 = p1 + 5, r1 = c1[p1], r2 = c1[p2];
    }
};

std::string conv_ct(std::string s)
{
    for (char &c : s)
        if (c == 'C') c = 'T';
    return s;
}

std::string site_id(int p0, char ref, char alt)
{
    return "c1:" + std::to_string(p0 + 1) + ":" + ref + ">" + alt;
}

} // namespace

TEST_CASE("aln_known_snvs: --meth credits one site allele at a time, the other sites at REF"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsMethIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    const TwoSites t(x.c1);
    const char a1 = t.not_c(t.r1)[0], a2 = t.not_c(t.r2)[0];
    // 25-base unmethylated read 1 from c1[p1 - 10, p1 + 15): site 1 is base 10, site 2 base 15.
    const int beg = t.p1 - 10;
    auto read = [&](char b1, char b2) {
        std::string r = x.c1.substr(beg, 25);
        r[10] = b1, r[15] = b2;
        return conv_ct(r);
    };
    const std::string fq = write_fq(dir + "/two.fq", {{"rr", read(t.r1, t.r2)}, {"ar", read(a1, t.r2)},
                                                        {"ra", read(t.r1, a2)}, {"aa", read(a1, a2)}});
    const std::string vcf = write_vcf(dir + "/two.vcf", {row("c1", t.p1 + 1, t.r1, std::string(1, a1)),
                                                           row("c1", t.p2 + 1, t.r2, std::string(1, a2))});
    const std::string out = dir + "/two.sam";
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"--meth", "--known-snvs", vcf, "-f", out, x.prefix, fq}) == 0);
    const auto k = records(slurp(out));
    REQUIRE(k.size() == 4);
    const std::string s1 = site_id(t.p1, t.r1, a1), s2 = site_id(t.p2, t.r2, a2);
    for (const auto &r : k) {
        CAPTURE(r[0]);
        CHECK(r[1] == "0");
        CHECK(r[2] == "c1");
        CHECK(r[3] == std::to_string(beg + 1));
        CHECK(r[4] == "37");
    }
    // REF/REF: no differences; its twin (ALT/REF) lands on the same locus at the same MAPQ.
    CHECK(tag(k[0], "XV:Z:") == "XV:Z:" + s1 + ",R,0,2,1,37;" + s2 + ",R,0,2,NA,NA");
    // ALT/REF and REF/ALT: the one ALT credited, the other site at REF, no differences.
    CHECK(tag(k[1], "XV:Z:") == "XV:Z:" + s1 + ",A,0,2,1,37;" + s2 + ",R,0,2,NA,NA");
    CHECK(tag(k[2], "XV:Z:") == "XV:Z:" + s1 + ",R,0,2,1,37;" + s2 + ",A,0,2,NA,NA");
    // ALT/ALT: credited at one site (the lower position on a tie), one difference: site 2's ALT
    // away from site 1, none away from site 2. Its twin (REF/ALT) is credited at site 2.
    CHECK(tag(k[3], "XV:Z:") == "XV:Z:" + s1 + ",A,1,2,1,37;" + s2 + ",A,0,2,NA,NA");
}

TEST_CASE("aln_known_snvs: --meth credits each ALT of a tri-allelic site with its neighbour at REF"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsMethIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    const TwoSites t(x.c1);
    const std::string alts = t.not_c(t.r1);
    const char a2 = t.not_c(t.r2)[0];
    const int beg = t.p1 - 10;
    auto read = [&](char b1) {
        std::string r = x.c1.substr(beg, 25);
        r[10] = b1;
        return conv_ct(r);
    };
    const std::string fq = write_fq(dir + "/tri.fq", {{"x", read(alts[0])}, {"y", read(alts[1])}});
    const std::string vcf = write_vcf(dir + "/tri.vcf", {row("c1", t.p1 + 1, t.r1, std::string(1, alts[0]) + "," + alts[1]),
                                                           row("c1", t.p2 + 1, t.r2, std::string(1, a2))});
    const std::string out = dir + "/tri.sam";
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"--meth", "--known-snvs", vcf, "-f", out, x.prefix, fq}) == 0);
    const auto k = records(slurp(out));
    REQUIRE(k.size() == 2);
    const std::string sx = site_id(t.p1, t.r1, alts[0]), sy = site_id(t.p1, t.r1, alts[1]), s2 = site_id(t.p2, t.r2, a2);
    for (const auto &r : k) {
        CAPTURE(r[0]);
        CHECK(r[3] == std::to_string(beg + 1));
        CHECK(r[4] == "37");
    }
    CHECK(tag(k[0], "XV:Z:") == "XV:Z:" + sx + ",A,0,2,1,37;" + sy + ",O,0,2,NA,NA;" + s2 + ",R,0,2,NA,NA");
    CHECK(tag(k[1], "XV:Z:") == "XV:Z:" + sx + ",O,0,2,NA,NA;" + sy + ",A,0,2,1,37;" + s2 + ",R,0,2,NA,NA");
}

TEST_CASE("aln_known_snvs: --meth mate rescue credits one site allele with the other site at REF"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsMethIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    const TwoSites t(x.c1);
    const char a1 = t.not_c(t.r1)[0], a2 = t.not_c(t.r2)[0];
    const std::string fq1 = dir + "/mr1.fq", fq2 = dir + "/mr2.fq";
    FILE *f1 = fopen(fq1.c_str(), "w"), *f2 = fopen(fq2.c_str(), "w");
    REQUIRE(f1 != nullptr);
    REQUIRE(f2 != nullptr);
    auto put = [&](const std::string &name, const std::string &r1, const std::string &frag) {
        const std::string r2 = revcomp(conv_ct(frag).substr(frag.size() - 25));
        fprintf(f1, "@%s\n%s\n+\n%s\n", name.c_str(), r1.c_str(), std::string(r1.size(), 'I').c_str());
        fprintf(f2, "@%s\n%s\n+\n%s\n", name.c_str(), r2.c_str(), std::string(25, 'I').c_str());
    };
    for (int p = 400, i = 0; p + 65 <= 600; p += 5, ++i) {
        const std::string frag = x.c1.substr(p, 55 + i % 11);
        put("bg" + std::to_string(i), conv_ct(frag).substr(0, 25), frag);
    }
    // A 23-base read 1 from c1[p1 - 10, p1 + 13): ALT at site 1 (base 10), REF at site 2 (base
    // 15), and its first three bases wrong. Its own search fails (three differences with the ALT
    // credited, over the budget of 2); rescue's local alignment clips the three and scores the
    // other 20 bases, enough to rescue only against the window with site 1's ALT and site 2 REF.
    const int beg = t.p1 - 10;
    const std::string frag = x.c1.substr(beg, 60);
    std::string r1 = frag.substr(0, 23);
    r1[10] = a1;
    for (int q = 0; q < 3; ++q) r1[q] = r1[q] == 'A' ? 'T' : r1[q] == 'G' ? 'T' : r1[q] == 'T' ? 'A' : 'A';
    put("resc", conv_ct(r1), frag);
    REQUIRE(fclose(f1) == 0);
    REQUIRE(fclose(f2) == 0);
    const std::string vcf = write_vcf(dir + "/mr.vcf", {row("c1", t.p1 + 1, t.r1, std::string(1, a1)),
                                                          row("c1", t.p2 + 1, t.r2, std::string(1, a2))});
    const std::string out = dir + "/mr.sam";
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"--meth", "--known-snvs", vcf, "-f", out, x.prefix, fq1, fq2}) == 0);
    const auto k = records(slurp(out));
    std::vector<std::string> names;
    for (int i = 0; i < 28; ++i) names.push_back("bg" + std::to_string(i));
    names.push_back("resc");
    require_records(slurp(out), names, true);
    const auto &r = k[k.size() - 2];
    REQUIRE(r[0] == "resc");
    CHECK((std::stoi(r[1]) & 0x16) == 0x2); // rescued: mapped, forward, in a proper pair
    CHECK(r[3] == std::to_string(beg + 4));
    CHECK(r[5] == "3S20M");
    CHECK(tag(r, "XT:A:") == "XT:A:M"); // placed by rescue, not its own search
    const std::string s1 = site_id(t.p1, t.r1, a1), s2 = site_id(t.p2, t.r2, a2);
    CHECK(tag(r, "XV:Z:").rfind("XV:Z:" + s1 + ",A,0,2,", 0) == 0);
    CHECK(tag(r, "XV:Z:").find(";" + s2 + ",R,0,2,NA,NA") != std::string::npos);
}

TEST_CASE("aln_known_snvs: --meth ALT-window candidates obey the read's difference limit"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsMethIndex x;
    bwa_tests::TempDir scratch{"ks_case"}; // this case's VCF, reads and output, removed when it ends
    const std::string dir = scratch.path();
    // An unmethylated read 1 of 25 bases from c1[beg, beg + 25): the ALT (not C) of a site at base
    // 12, whose REF is not C, plus two A<->G mismatches, so three differences against the
    // reference and two with the ALT credited (the limit is 2).
    int beg = -1, q = 12;
    std::vector<int> mm;
    for (int b = 440; b < 540 && beg < 0; ++b) {
        if (x.c1[b + q] == 'C') continue;
        mm.clear();
        for (int k : {17, 20, 22, 23, 19, 21})
            if (mm.size() < 2 && (x.c1[b + k] == 'A' || x.c1[b + k] == 'G')) mm.push_back(k);
        if (mm.size() == 2) beg = b;
    }
    REQUIRE(beg >= 0);
    const char ref = x.c1[beg + q], alt = TwoSites(x.c1).not_c(ref)[0];
    std::string r = x.c1.substr(beg, 25);
    r[q] = alt;
    for (int k : mm) r[k] = r[k] == 'A' ? 'G' : 'A';
    const std::string fq = write_fq(dir + "/lim.fq", {{"r", conv_ct(r)}});
    const std::string site = row("c1", beg + q + 1, ref, std::string(1, alt));
    // `dense` adds three ALTs at each of bases 0-10: 33 site alleles before the read's, so the
    // read's ALT is past the 32 a candidate window tries.
    std::vector<std::string> dense;
    for (int k = 0; k <= 10; ++k) {
        const char b = x.c1[beg + k];
        std::string alts;
        for (char c : {'A', 'C', 'G', 'T'})
            if (c != b) alts += alts.empty() ? std::string(1, c) : std::string(",") + c;
        dense.push_back(row("c1", beg + k + 1, b, alts));
    }
    dense.push_back(site);
    const std::string one = write_vcf(dir + "/lim.one.vcf", {site}), many = write_vcf(dir + "/lim.dense.vcf", dense);
    bwa_tests::StderrCapture capture;
    const std::string so = dir + "/lim.stock.sam", oo = dir + "/lim.one.sam", dout = dir + "/lim.dense.sam";
    REQUIRE(run({"--meth", "-f", so, x.prefix, fq}) == 0);
    REQUIRE(run({"--meth", "--known-snvs", one, "-f", oo, x.prefix, fq}) == 0);
    REQUIRE(run({"--meth", "--known-snvs", many, "-f", dout, x.prefix, fq}) == 0);
    const auto s = records(slurp(so)), k1 = records(slurp(oo)), kd = records(slurp(dout));
    REQUIRE(s.size() == 1);
    REQUIRE(k1.size() == 1);
    REQUIRE(kd.size() == 1);
    CHECK(s[0][1] == "4"); // stock: three differences, over the limit
    // One site: the ALT credited, two differences, at the limit: MAPQ 25.
    CHECK(k1[0][1] == "0");
    CHECK(k1[0][3] == std::to_string(beg + 1));
    CHECK(k1[0][4] == "25");
    const std::string sid = "c1:" + std::to_string(beg + q + 1) + ":" + ref + ">" + alt;
    CHECK(tag(k1[0], "XV:Z:") == "XV:Z:" + sid + ",A,2,2,1,25");
    // Dense: the read's ALT is never tried, and every allele that is leaves three or more
    // differences, over the limit, so the read stays unmapped as in stock.
    CHECK(kd[0] == s[0]);
}

TEST_CASE("aln_known_snvs: --meth ALT-window placements are scored along their search path"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_meth_narrow"}; const std::string dir = tmp.path();
    // The read is the window's own length, ungapped against REF GAGGTTAGGTATATAAGGGTTAGGA with
    // the ALT (T>G at its base 21) and four mismatches (ATAT read as TATA). A window DP would
    // trade those four mismatches for an insertion and a deletion (9M1I4M1D11M); a row is scored
    // along the path that found it instead, here the ungapped one.
    uint32_t state = 4242;
    const std::string core = "GAGGTTAGGTATATAAGGGTTAGGA", read = "GAGGTTAGGTTATAAAGGGTGAGGA";
    const std::string c1 = aln_test::lcg_dna(state, 300) + core + aln_test::lcg_dna(state, 300);
    const std::string prefix = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", c1}}));
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    build_meth_index(prefix);
    const std::string fq = write_fq(dir + "/r.fq", {{"r", read}});
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", 321, 'T', "G")});
    const std::string sam = dir + "/out.sam";
    bwa_tests::StderrCapture quiet;
    auto one = [&](std::vector<std::string> args) {
        args.insert(args.end(), {"-l", "1024", "-f", sam, prefix, fq});
        REQUIRE(run(args) == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
        return rec[0];
    };
    SUBCASE("over the limits: the ungapped ALT placement is kept") {
        // -n 4 -o 0: the gapped realignment has two gap opens; ungapped, the read has four
        // mismatches with the ALT credited, within -n 4. Stock (no sites) leaves it unmapped.
        CHECK(one({"--meth", "-n", "4", "-o", "0"})[1] == "4");
        const auto r = one({"--meth", "--known-snvs", vcf, "-n", "4", "-o", "0"});
        INFO(slurp(sam));
        CHECK(r[1] == "0"); CHECK(r[2] == "c1"); CHECK(r[3] == "301"); CHECK(r[5] == "25M");
        CHECK(r[4] == "25"); // unique, at its difference limit
        CHECK(tag(r, "NM:i:") == "NM:i:5");
        CHECK(tag(r, "MD:Z:") == "MD:Z:10A0T0A0T6T4");
        // The REF twin has the same four mismatches and no ALT: it places as the genomic search
        // places it, at the same start and its difference limit.
        CHECK(tag(r, "XV:Z:") == "XV:Z:c1:321:T>G,A,4,4,1,25");
    }
    SUBCASE("gaps allowed: the row is still its search path's") {
        // -n 4 -o 2: the gapped alignment (two gap opens, one mismatch) would fit, but the search
        // reaches the window by its cheaper ungapped path, which is the row.
        const auto r = one({"--meth", "--known-snvs", vcf, "-n", "4", "-o", "2"});
        INFO(slurp(sam));
        CHECK(r[1] == "0"); CHECK(r[2] == "c1"); CHECK(r[3] == "301"); CHECK(r[5] == "25M");
        CHECK(r[4] == "25");
        CHECK(tag(r, "NM:i:") == "NM:i:5");
        CHECK(tag(r, "XV:Z:") == "XV:Z:c1:321:T>G,A,4,4,1,25");
    }
}

TEST_CASE("aln_known_snvs: --meth-mapq conversion-blind counts an ALT-window row over -n only by its mirror mismatches"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // Copies A and B of a 40-base segment; the read is A, converted but for one kept C (G on the
    // reverse strand), with one error. B with its site's ALT credited has three strict differences
    // under -n 2: the mirror cell (B's T, or A, under the kept base), the read's error, and a real
    // mismatch or a one-base deletion. Mirror-free it has two, at the limit, and -O 3 puts the
    // deletion within s_mm of A, so collapsed counts B as A's worse locus. B's reference path has
    // three differences on the converted index too, so only the ALT-window search reaches B, and
    // drops it for its mirror mismatch: the cap must still count it.
    bwa_tests::TempDir tmp{"ks_meth_blind_over"}; const std::string dir = tmp.path();
    bwa_tests::StderrCapture quiet;
    for (const bool rev : {false, true})
        for (const bool gap : {false, true}) {
            CAPTURE(rev); CAPTURE(gap);
            uint32_t state = 9182 + 2 * rev + gap;
            std::string a = aln_test::lcg_dna(state, 40);
            // forward (OT): read C over reference T is the mirror cell, read A over G a mismatch;
            // reverse (OB, forward-strand bases): read G over A is the mirror cell, read C over A
            // and read A over C mismatches
            a[5] = 'A'; a[10] = rev ? 'G' : 'C'; a[20] = rev ? 'C' : 'A'; a[30] = 'A';
            std::string b = a;
            b[10] = rev ? 'A' : 'T';
            b[30] = rev ? 'C' : 'G'; // the site: REF here, A's base the ALT
            if (gap) b.insert(15, 1, 'C'); // the read's deletion
            else b[20] = rev ? 'A' : 'G';
            const int site = 30 + gap;
            std::string r = a; // the converted read, in reference orientation
            for (int k = 0; k < (int)r.size(); ++k)
                if (k != 10 && r[k] == (rev ? 'G' : 'C')) r[k] = rev ? 'A' : 'T';
            r[5] = rev ? 'C' : 'G'; // the error
            const std::string c1 = aln_test::lcg_dna(state, 300) + a + aln_test::lcg_dna(state, 300) + b
                + aln_test::lcg_dna(state, 300);
            const std::string prefix = tmp.unique_file(std::string(rev ? ".rev" : ".fwd") + (gap ? ".gap.fa" : ".fa"));
            REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", c1}}));
            REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
            build_meth_index(prefix);
            const std::string fq = write_fq(dir + "/r.fq", {{"r", rev ? revcomp(r) : r}});
            const int bpos = 300 + 40 + 300;
            const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", bpos + site + 1, b[site], std::string(1, a[30]))});
            const std::string sam = dir + "/out.sam";
            auto one = [&](std::vector<std::string> args) {
                args.insert(args.end(), {"--meth", "-n", "2", "-O", "3", "-f", sam, prefix, fq});
                REQUIRE(run(args) == 0);
                const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
                return rec[0];
            };
            const auto scoring = one({"--meth-mapq", "scoring", "--known-snvs", vcf});
            const auto blind = one({"--known-snvs", vcf});
            const auto collapsed = one({"--meth-scoring", "collapsed", "--known-snvs", vcf});
            // the fixture: without the site, neither collapsed nor the cap reaches B
            const auto nosites = one({"--meth-scoring", "collapsed"});
            const auto nosites_blind = one({});
            INFO(slurp(sam));
            CHECK(scoring[1] == (rev ? "16" : "0")); CHECK(scoring[3] == "301"); CHECK(scoring[4] == "37");
            CHECK(nosites[3] == "301"); CHECK(nosites[4] == "37");
            CHECK(nosites_blind[3] == "301"); CHECK(nosites_blind[4] == "37");
            CHECK(tag(nosites_blind, "YQ:i:").empty());
            CHECK(collapsed[1] == scoring[1]); CHECK(collapsed[3] == "301"); CHECK(collapsed[4] == "23");
            // only MAPQ and YQ:i differ from scoring
            CHECK(blind[4] == collapsed[4]);
            CHECK(tag(blind, "YQ:i:") == "YQ:i:37");
            std::vector<std::string> stripped;
            for (size_t i = 0; i < blind.size(); ++i)
                if (i != 4 && blind[i].rfind("YQ:i:", 0) != 0) stripped.push_back(blind[i]);
            std::vector<std::string> want = scoring;
            want.erase(want.begin() + 4);
            CHECK(stripped == want);
        }
}

TEST_CASE("aln_known_snvs: ALT windows forward their lowest mirror-free path even when another row is their hit"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // Dropping the window mirror table at finish, or forwarding only its genomic-selected path,
    // loses D2 below. D1=17M1D33M has two genuine mismatches; D2=18M1D32M has one genuine and
    // one mirror mismatch. Both cost 17 genomically, but D2 costs 14 mirror-free. B costs 15.
    // With -n 3 D1 is the window's hit (CIGAR tie-break); with -n 2 neither row is a hit.
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"ks_lowest_mirror"};
    bwa_tests::StderrCapture quiet;
    uint32_t state = 20261123;
    auto flank = [&]() { return aln_test::lcg_dna(state, 100); };
    auto other_base = [](char c) { return c == 'G' ? 'A' : 'G'; };
    std::string r = aln_test::lcg_dna(state, 50); r.replace(16, 3, "ACA");
    std::string a = r.substr(0, 16) + "ATAA" + r.substr(19);
    a[41] = other_base(r[40]);
    a[31] = other_base(r[30]); // the site's REF; the ALT restores the D1/D2 fixture
    std::string b = r; b.insert(30, std::string(1, other_base(r[30])) + other_base(other_base(r[30])));
    const std::string fa = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(fa, {{"A", flank() + a + flank()}, {"B", flank() + b + flank()}}));
    build_meth_index(fa);
    FMI_search fmi((fa + ".meth").c_str());
    fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t sites; ba::ks_windows_t windows;
    const auto vcf = write_vcf(tmp.file("s.vcf"), {row("A", 132, a[31], std::string(1, r[30]))});
    REQUIRE(ba::ks_load(vcf.c_str(), mr.bns, mr.pac, &sites) == 0);
    REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
    mr.known_snvs = &sites;
    auto *gap = ba::gap_init_opt(); gap->fnr = -1; gap->seed_len = 1024;
    ba::aln_meth_opt_t mo; mo.m.meth_mode = 1;
    mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND; ba::aln_meth_opt_finish(&mo);
    const auto fq = write_fq(tmp.file("r.fq"), {{"r", r}, {"dup", r}});
    auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(input, 2, &n, BWA_MODE_COMPREAD, 0);
    ba::bwa_seq_close(input); REQUIRE(n == 2);
    for (int limit : {3, 2}) {
        CAPTURE(limit);
        gap->max_diff = limit;
        ba::aln_opt_t batch_opt; ba::aln_opt_init(&batch_opt);
        batch_opt.gap = *gap; batch_opt.gap.n_threads = 1; batch_opt.meth = &mo;
        batch_opt.meth_ref = &mr; batch_opt.ks_windows = &windows;
        ba::aln_meth_window_batch_t batch; ba::aln_dup_state_t batch_dup;
        CHECK(ba::ks_meth_window_search(&batch_opt, n, reads, 1, 71, &batch_dup, &batch) == 1);
        REQUIRE(!batch.windows[0].mirror_rows.empty());
        if (limit == 2) CHECK(batch.windows[0].main == -1);
        check_window_storage(batch_opt, reads, 71, {0, 0}, batch);
        for (int i = 0; i < n; ++i) {
            const auto &candidates = batch.candidates(i).rows;
            CHECK(std::any_of(candidates.begin(), candidates.end(), [](const ba::aln_meth_candidate_t &c) {
                return c.blind && c.rid == 0 && c.rb == 100 && c.re == 151 &&
                    c.cig == std::vector<uint32_t>{18u << 4, 1u << 4 | 2, 32u << 4};
            }));
        }
        const auto discovery = exhaustive_opt(*gap);
        ba::aln_meth_read_t wres[2]; ba::aln_dup_state_t dup;
        CHECK(ba::aln_meth_search_batch(windows.bwt, windows.mref, &mo, 2, reads, &discovery, 1, 1, 0,
                                      1, 1000, &dup, wres) == 1);
        CHECK(wres[0].hits.size() == (limit == 3 ? 1 : 0));
        CHECK(wres[1].n_lookups == 0); // even a no-hit representative must retain paths for copies
        for (const auto &window : wres) {
            ba::aln_meth_extra_t extra;
            ba::ks_meth_candidates(&windows, mr.bns, window, &extra);
            const auto d2 = std::find_if(extra.rows.begin(), extra.rows.end(), [](const ba::aln_meth_candidate_t &c) {
                return c.blind && c.rid == 0 && c.rb == 100 && c.cig ==
                    std::vector<uint32_t>{18u << 4, 1u << 4 | 2, 32u << 4};
            });
            REQUIRE(d2 != extra.rows.end());
            ba::aln_meth_extra_t only_d2;
            only_d2.rows = {*d2};
            // Exercise the main-search candidate boundary without a genomic FM search that could
            // independently rediscover the missing path and hide a forwarding regression.
            const int64_t bp = mr.bns->anns[1].offset + 100;
            extra.rows.push_back({1, 0, 1, bp, bp + 52, {30u << 4, 2u << 4 | 2, 20u << 4}});
            ba::aln_meth_group_t group; group.ref = &mr; group.mo = &mo; group.opt = gap;
            group.keep_strata = 1;
            ba::aln_meth_slot_t slot; slot.grp = &group;
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_start(&slot, reads, &result, 0, limit, 0); slot.extra = &extra;
            ba::aln_meth_slot_finish(&slot);
            CHECK(result.flags == 0); CHECK(result.blind_partial == 0);
            CHECK(result.mirror_rows.empty()); // main search consumes the table; windows retain it
            CHECK(result.blind_best == 14); CHECK(result.blind_c1 == 1); CHECK(result.blind_c2 == 1);
            REQUIRE(result.main >= 0); CHECK(result.hits[result.main].rid == 1);
            if (limit == 3) {
                REQUIRE(result.hits.size() == 2);
                const auto &h = result.hits[0];
                CHECK(h.cost == 17);
                CHECK(ba::aln_meth_blind_view(result, h, gap->s_mm).cost == 14);
                const auto *c = ba::aln_meth_hit_cigar(result, h);
                CHECK(std::vector<uint32_t>(c, c + h.n_cig) ==
                      std::vector<uint32_t>{17u << 4, 1u << 4 | 2, 33u << 4});
            } else {
                CHECK(result.hits.size() == 1); // a blind-only row never becomes a genomic locus
                REQUIRE(result.blind_rows.size() == 1); CHECK(result.blind_rows[0].cost == 14);
                // Without B, the main search has no genomic hit, but D2 must still select an
                // end for its mate's collapsed shadow pairing. Windows must retain D2's path
                // until this boundary; only here may the mirror table be consumed.
                ba::aln_meth_read_t unmapped;
                ba::aln_meth_slot_start(&slot, reads, &unmapped, 0, limit, 0);
                slot.extra = &only_d2;
                ba::aln_meth_slot_finish(&slot);
                CHECK(unmapped.main == -1); CHECK(unmapped.hits.empty());
                CHECK(unmapped.c1 == 0); CHECK(unmapped.c2 == 0);
                CHECK(unmapped.flags == 0); CHECK(unmapped.blind_partial == 0);
                CHECK(unmapped.mirror_rows.empty());
                CHECK(unmapped.blind_best == 14);
                CHECK(unmapped.blind_c1 == 1); CHECK(unmapped.blind_c2 == 0);
                CHECK(unmapped.blind_main == 0);
                REQUIRE(unmapped.blind_rows.size() == 1);
                CHECK(unmapped.blind_rows[0].pos == 100);
                CHECK(unmapped.blind_rows[0].cost == 14);
            }
        }
    }
    // A window's mirror-only candidate can lose every mirror mismatch when rescored in the
    // genomic reference/site context. It still contributes to blind strata, never to hits.
    gap->max_diff = 3;
    const int64_t bp = mr.bns->anns[1].offset + 100;
    ba::aln_meth_extra_t extra;
    extra.rows = {
        {0, 0, 1, 100, 151, {17u << 4, 1u << 4 | 2, 33u << 4}},
        {1, 0, 1, bp, bp + 52, {30u << 4, 2u << 4 | 2, 20u << 4}, true}};
    ba::aln_meth_group_t group; group.ref = &mr; group.mo = &mo; group.opt = gap;
    group.keep_strata = 1;
    ba::aln_meth_slot_t slot; slot.grp = &group;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 0); slot.extra = &extra;
    ba::aln_meth_slot_finish(&slot);
    REQUIRE(result.hits.size() == 1);
    CHECK(result.hits[0].rid == 0); CHECK(result.hits[0].cost == 17);
    CHECK(result.c1 == 1); CHECK(result.c2 == 0);
    CHECK(result.n_over_diff == 1); CHECK(result.n_over_seed == 0); // A's uncredited reference row
    CHECK(result.blind_best == 15); CHECK(result.blind_c1 == 1); CHECK(result.blind_c2 == 1);
    REQUIRE(result.blind_rows.size() == 1);
    CHECK(result.blind_rows[0].pos == (bwtint_t)bp); CHECK(result.blind_rows[0].cost == 15);
    CHECK(result.blind_rows[0].n_mm == 0);
    ba::bwa_free_read_seq(2, reads); free(gap);
    ba::ks_windows_free(&windows); ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_known_snvs: the generator ALT-window search gives the conversion-blind strata the exhaustive one gives"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // The ALT-window search runs as a candidate generator with cuts of its own (score cut B_w + M,
    // the -R stop once every row below B_w + M is in), where it used to run exhaustively (no cuts,
    // NONSTOP). The fixture is the one above: D1 = 17M1D33M at A:100 costs 17 genomically; D2 =
    // 18M1D32M at the same locus costs 17 genomically but 14 mirror-free (one mirror mismatch); B at
    // B:100 costs 15. The mirror-free best (14) is reachable only through the window's mirror
    // table, so a generator that dropped D2, or forwarded too few rows, would change the strata.
    // For each -n the main search, fed either window search's candidates, must give the same
    // genomic result and the same strata, blind rows and cap.
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"ks_gen_blind"};
    bwa_tests::StderrCapture quiet;
    uint32_t state = 20261123;
    auto flank = [&]() { return aln_test::lcg_dna(state, 100); };
    auto other_base = [](char c) { return c == 'G' ? 'A' : 'G'; };
    std::string r = aln_test::lcg_dna(state, 50); r.replace(16, 3, "ACA");
    std::string a = r.substr(0, 16) + "ATAA" + r.substr(19);
    a[41] = other_base(r[40]);
    a[31] = other_base(r[30]); // the site's REF; the ALT restores the D1/D2 fixture
    std::string b = r; b.insert(30, std::string(1, other_base(r[30])) + other_base(other_base(r[30])));
    const std::string fa = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(fa, {{"A", flank() + a + flank()}, {"B", flank() + b + flank()}}));
    build_meth_index(fa);
    FMI_search fmi((fa + ".meth").c_str());
    fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t sites; ba::ks_windows_t windows;
    const auto vcf = write_vcf(tmp.file("s.vcf"), {row("A", 132, a[31], std::string(1, r[30]))});
    REQUIRE(ba::ks_load(vcf.c_str(), mr.bns, mr.pac, &sites) == 0);
    REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
    mr.known_snvs = &sites;
    auto *gap = ba::gap_init_opt(); gap->fnr = -1; gap->seed_len = 1024;
    ba::aln_meth_opt_t mo; mo.m.meth_mode = 1;
    mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND; ba::aln_meth_opt_finish(&mo);
    const auto fq = write_fq(tmp.file("r.fq"), {{"r", r}});
    ba::bwase_initialize();
    struct out_t {
        size_t n_blind = 0; int64_t horizon = 0;
        // Full retained-hit identity, including the display CIGAR, counts and credited allele.
        std::vector<std::tuple<int, bwtint_t, int, int, int, int, int, int, int, int, int, int,
                               std::vector<uint32_t>>> hits;
        int flags = 0, c1 = 0, c2 = 0, audit = 0;
        int64_t blind_best = 0; int blind_c1 = 0, blind_c2 = 0, blind_incomplete = 0, blind_partial = 0;
        // Compact mirror-free rows store no CIGAR: compare every semantic field they do store.
        std::vector<std::tuple<int, bwtint_t, int, int, int, int, int, int, int, int, int>> blind_rows;
        int mapq = 0, yq = 0;
        // Each retained hit's conversion-blind view (aln_meth_blind_view): a locus's mirror-free
        // row lives in blind_alt, not blind_rows, once the locus keeps a genomic hit.
        std::vector<std::tuple<int, bwtint_t, int64_t>> hit_blind;
    };
    // seed: the generator's starting best (aln_meth_search_batch_mapped's caps; INT64_MAX: none)
    auto run_one = [&](bool generator, int64_t seed = INT64_MAX) {
        auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
        auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
        ba::bwa_seq_close(input); REQUIRE(n == 1);
        const ba::gap_opt_t discovery = exhaustive_opt(*gap);
        ba::aln_meth_read_t wres;
        ba::aln_meth_search_batch_mapped(windows.bwt, windows.mref, &mo, 1, reads, generator ? gap : &discovery, 1,
                                         1, 0, 1, 1000, nullptr, &wres, nullptr, nullptr, nullptr,
                                         seed == INT64_MAX ? nullptr : &seed);
        ba::aln_meth_extra_t extra;
        ba::ks_meth_candidates(&windows, mr.bns, wres, &extra);
        out_t o;
        o.n_blind = (size_t)std::count_if(extra.rows.begin(), extra.rows.end(),
                                          [](const ba::aln_meth_candidate_t &c) { return c.blind; });
        o.horizon = extra.horizon;
        ba::aln_meth_read_t res;
        ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads, gap, 1, 1, 0, 1, 1000, nullptr, &res, &extra);
        for (const auto &h : res.hits)
            o.hits.emplace_back(h.rid, h.pos, h.cost, (int)h.strand, (int)h.hyp, h.span,
                                (int)h.n_mm, (int)h.n_gapo, (int)h.n_gape, h.n_conv, (int)h.alt, (int)h.n_mirror,
                                std::vector<uint32_t>(ba::aln_meth_hit_cigar(res, h),
                                                      ba::aln_meth_hit_cigar(res, h) + h.n_cig));
        o.flags = res.flags; o.c1 = res.c1; o.c2 = res.c2; o.audit = res.audit;
        o.blind_best = res.blind_best; o.blind_c1 = res.blind_c1; o.blind_c2 = res.blind_c2;
        o.blind_incomplete = res.blind_incomplete; o.blind_partial = res.blind_partial;
        for (const auto &h : res.hits)
            o.hit_blind.emplace_back(h.rid, h.pos, (int64_t)ba::aln_meth_blind_view(res, h, gap->s_mm).cost);
        for (const auto &b : res.blind_rows)
            o.blind_rows.emplace_back(b.rid, b.pos, b.cost, (int)b.strand, (int)b.hyp, (int)b.span,
                                      (int)b.n_mm, (int)b.n_gapo, (int)b.n_gape, (int)b.alt, (int)b.unreached);
        ba::aln_meth_finish_se(&mr, &mo, gap, 3, 1, reads, &res);
        o.mapq = reads[0].mapQ; o.yq = res.yq;
        ba::bwa_free_read_seq(1, reads);
        return o;
    };
    for (int limit : {3, 2}) {
        CAPTURE(limit);
        gap->max_diff = limit;
        const out_t g = run_one(true), x = run_one(false);
        CHECK(x.horizon == INT64_MAX); // the exhaustive search finds every row
        // The generator's own score cut (B_w + M, B_w = 17: D1 and D2 in the window) bounds its
        // horizon; without the cut the horizon would be INT64_MAX like the exhaustive arm's.
        if (limit == 3) CHECK(g.horizon == 17 + gap->s_mm + 1);
        // D2 reaches the main search either way (under its cuts the generator's mirror table keeps
        // a locus's best row per difference count, so it can forward more rows, never fewer loci)
        CHECK(g.n_blind >= 1); CHECK(x.n_blind >= 1);
        CHECK(g.hits == x.hits);
        CHECK(g.flags == 0); CHECK(x.flags == 0);
        CHECK(g.audit == 0);
        CHECK(g.c1 == x.c1); CHECK(g.c2 == x.c2);
        CHECK(g.blind_best == 14); CHECK(x.blind_best == 14);
        CHECK(g.blind_c1 == x.blind_c1); CHECK(g.blind_c2 == x.blind_c2);
        CHECK(g.blind_incomplete == 0); CHECK(x.blind_incomplete == 0);
        CHECK(g.blind_partial == x.blind_partial);
        CHECK(g.blind_rows == x.blind_rows);
        CHECK(g.hit_blind == x.hit_blind);
        if (limit == 3) { // D2 (14 mirror-free) is the A locus's (D1's) mirror-free row, in blind_alt
            const auto d1 = std::find_if(g.hit_blind.begin(), g.hit_blind.end(),
                                         [](const std::tuple<int, bwtint_t, int64_t> &t) { return std::get<0>(t) == 0; });
            REQUIRE(d1 != g.hit_blind.end());
            CHECK(std::get<2>(*d1) == 14);
        }
        CHECK(g.mapq == x.mapq); CHECK(g.yq == x.yq);
        // A seeded generator (the --known-snvs cap, ks_meth_window_seed) at the tightest seed the
        // cap uses, U + M with U the final best (B, 15): the strata need window rows up to
        // B_mf + M = 17 mirror-free, which its cut (U + 2M = 21) and its mirror table keep, and its
        // horizon is past them, so it gives the exhaustive search's result and strata.
        REQUIRE(!x.hits.empty());
        int final_best = INT_MAX;
        for (const auto &h : x.hits) final_best = std::min(final_best, std::get<2>(h));
        CHECK(final_best == 15);
        const out_t s = run_one(true, 15 + 3);
        CHECK(s.horizon != INT64_MAX); // the seed's cut bounds it
        CHECK(s.hits == x.hits); CHECK(s.hit_blind == x.hit_blind);
        CHECK(s.flags == 0); CHECK(s.audit == 0);
        CHECK(s.c1 == x.c1); CHECK(s.c2 == x.c2);
        CHECK(s.blind_best == 14);
        CHECK(s.blind_c1 == x.blind_c1); CHECK(s.blind_c2 == x.blind_c2);
        CHECK(s.blind_incomplete == 0); CHECK(s.blind_partial == x.blind_partial);
        CHECK(s.blind_rows == x.blind_rows);
        CHECK(s.mapq == x.mapq); CHECK(s.yq == x.yq);
        // A seed below the final best (9 + M, cut 15) is no bound: the generator drops D1 (17) and
        // stops at 15, under B + M (18) and B_mf + M (17). Its horizon (16) says so, so the audit
        // leaves the read incomplete and the strata unknown (cap 0) instead of trusting the rows.
        const out_t t = run_one(true, 9 + 3);
        CHECK(t.horizon == 9 + 3 + 3 + 1);
        CHECK(t.audit != 0); CHECK(t.flags != 0);
        CHECK(t.blind_incomplete == 1);
        CHECK(t.mapq == 0);
    }
    free(gap);
    mr.known_snvs = nullptr;
    ba::ks_windows_free(&windows); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: an ALT window's mirror table keeps only rows that cover its site"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // U=50M and G (one deletion in the A run) both start at 100. U ends at 150, before the site; G
    // ends at 151 and covers it, so only G can be forwarded (ks_meth_candidates drops a row that
    // misses its site). U is the cheaper row of the locus, so the genomic hit misses the site: the
    // window forwards a path for that locus only if G holds the mirror table's entry. That holds
    // whether both rows carry a mirror mismatch (read C over reference T at 10) or neither does.
    namespace ba = bwa_aln;
    for (const bool mirror : {true, false}) {
        CAPTURE(mirror);
        bwa_tests::TempDir tmp{"ks_mirror_site"};
        bwa_tests::StderrCapture quiet;
        uint32_t state = 20261127;
        auto flank = [&]() { return aln_test::lcg_dna(state, 100); };
        std::string r = aln_test::lcg_dna(state, 50);
        r[10] = 'C'; r[39] = 'G';
        r.replace(40, 10, std::string(10, 'A'));
        std::string a = r + "G"; // the site's REF at 150; its ALT A extends the A run
        if (mirror) a[10] = 'T';
        const std::string fa = tmp.unique_file();
        REQUIRE(aln_test::write_test_fasta(fa, {{"A", flank() + a + "C" + flank()}}));
        build_meth_index(fa);
        FMI_search fmi((fa + ".meth").c_str());
        fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false);
        ba::aln_meth_ref_t mr;
        REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
        ba::ks_sites_t sites; ba::ks_windows_t windows;
        const auto vcf = write_vcf(tmp.file("s.vcf"), {row("A", 151, 'G', "A")});
        REQUIRE(ba::ks_load(vcf.c_str(), mr.bns, mr.pac, &sites) == 0);
        REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
        mr.known_snvs = &sites;
        auto *gap = ba::gap_init_opt(); gap->fnr = -1; gap->seed_len = 1024; gap->max_diff = 2;
        ba::aln_meth_opt_t mo; mo.m.meth_mode = 1;
        mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND; ba::aln_meth_opt_finish(&mo);
        const auto fq = write_fq(tmp.file("r.fq"), {{"r", r}});
        auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
        auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
        ba::bwa_seq_close(input); REQUIRE(n == 1);
        const auto discovery = exhaustive_opt(*gap);
        ba::aln_meth_read_t wres; ba::aln_dup_state_t dup;
        CHECK(ba::aln_meth_search_batch(windows.bwt, windows.mref, &mo, 1, reads, &discovery, 1, 1, 0,
                                        1, 1000, &dup, &wres) == 0); // no duplicates
        CHECK(wres.blind_partial == 0);
        ba::aln_meth_extra_t extra;
        ba::ks_meth_candidates(&windows, mr.bns, wres, &extra);
        // every retained window row is forwardable
        CHECK(std::count_if(extra.rows.begin(), extra.rows.end(), [](const ba::aln_meth_candidate_t &c) { return c.blind; })
              == (std::ptrdiff_t)wres.mirror_rows.size());
        // U is the window's genomic hit: the forward 50M row at 100, ending before the site. G is the
        // same locus (strand, copy).
        const auto u = std::find_if(wres.hits.begin(), wres.hits.end(), [&](const ba::aln_meth_hit_t &h) {
            const ba::ks_window_t &w = windows.win[h.rid];
            return h.strand == 0 && w.beg + ((int64_t)h.pos - (int64_t)windows.bns->anns[h.rid].offset) == 100;
        });
        REQUIRE(u != wres.hits.end());
        CHECK(u->span == 50);
        REQUIRE(u->n_cig == 1);
        CHECK(*ba::aln_meth_hit_cigar(wres, *u) == (50u << 4));
        // U misses the site, so neither the genomic hit nor its mirror-table entry is forwarded.
        CHECK(std::none_of(extra.rows.begin(), extra.rows.end(), [&](const ba::aln_meth_candidate_t &c) {
            return c.rid == 0 && c.strand == 0 && c.hyp == (int)u->hyp && c.rb == 100 && c.re == 150;
        }));
        const auto g = std::find_if(extra.rows.begin(), extra.rows.end(), [&](const ba::aln_meth_candidate_t &c) {
            return c.blind && c.rid == 0 && c.strand == 0 && c.hyp == (int)u->hyp && c.rb == 100 && c.re == 151;
        });
        REQUIRE(g != extra.rows.end());
        // G's path is 50 read bases over 51 reference bases with its one deletion inside the A run
        // (read offsets 40-49), not merely a row with G's bounds.
        int read_bases = 0, deletions = 0, del_at = -1;
        for (const uint32_t op : g->cig) {
            const int o = op & 15, l = (int)(op >> 4);
            if (o == 0) read_bases += l;
            else if (o == 2) { deletions += l; del_at = read_bases; }
            else FAIL("unexpected CIGAR operation in G's path");
        }
        CHECK(read_bases == 50);
        CHECK(deletions == 1);
        CHECK(del_at >= 40);
        CHECK(del_at <= 50);
        ba::bwa_free_read_seq(1, reads); free(gap);
        ba::ks_windows_free(&windows); ba::aln_meth_ref_free(&mr);
    }
}

TEST_CASE("aln_known_snvs: a CpG same-start covering alternative matches the one-ALT oracle"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // U=50M misses the site: the window's off-span G makes its last T/C free (cost 3), but
    // genomic U costs 6. G=40M1D10M covers the site: with ALT G it costs O+M=4; at REF A
    // its two strict mismatches cost O+2M=7. The source can lose G to U at that start, so
    // assert the actual genomic result, not merely whether source export contains G.
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"ks_cpg_same_start"};
    bwa_tests::StderrCapture quiet;
    uint32_t state = 20261205;
    std::string r = aln_test::lcg_dna(state, 50);
    r[39] = 'G';
    r.replace(40, 10, std::string(8, 'A') + "TT");
    const std::string a = r.substr(0, 40) + std::string(9, 'A') + "CA";
    const std::string fa = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(fa, {{"A", aln_test::lcg_dna(state, 100) + a + aln_test::lcg_dna(state, 100)}}));
    build_meth_index(fa);
    FMI_search fmi((fa + ".meth").c_str());
    fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t sites; ba::ks_windows_t windows;
    const auto vcf = write_vcf(tmp.file("s.vcf"), {row("A", 151, 'A', "G")});
    REQUIRE(ba::ks_load(vcf.c_str(), mr.bns, mr.pac, &sites) == 0);
    REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
    mr.known_snvs = &sites;
    auto *gap = ba::gap_init_opt();
    gap->fnr = -1; gap->seed_len = 1024; gap->max_diff = 2;
    gap->s_gapo = 1; gap->max_gapo = 1; gap->max_gape = 0;
    gap->indel_end_skip = 5; gap->max_top2 = INT_MAX;
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1; mo.m.meth_context = METH_CTX_CPG;
    mo.m.meth_mapq = MEM_METH_MAPQ_SCORING;
    ba::aln_meth_opt_finish(&mo);
    const auto fq = write_fq(tmp.file("r.fq"), {{"r", r}});
    auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    ba::bwa_seq_close(input); REQUIRE(n == 1);
    // Isolate same-start dedup from score-cut/work-limit incompleteness in the source.
    const ba::gap_opt_t discovery = exhaustive_opt(*gap);
    ba::aln_meth_read_t wres;
    ba::aln_meth_search_batch(windows.bwt, windows.mref, &mo, 1, reads, &discovery, 1, 1, 0,
                              1, 1000, nullptr, &wres);
    ba::aln_meth_extra_t extra;
    ba::ks_meth_candidates(&windows, mr.bns, wres, &extra);
    ba::aln_meth_read_t result;
    ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads, gap, 1, 1, 0, 1, 1000, nullptr, &result, &extra);
    CHECK(wres.flags == 0); CHECK(wres.horizon == INT64_MAX);
    CHECK(result.flags == 0); CHECK(result.audit == 0);
    REQUIRE(result.main >= 0);
    const auto &h = result.hits[result.main];
    CHECK(h.rid == 0); CHECK(h.hyp == 1); CHECK(h.strand == 0);
    CHECK(h.pos == 100); CHECK(h.span == 51);
    CHECK(h.cost == gap->s_gapo + gap->s_mm);
    CHECK(h.n_mm == 1); CHECK(h.n_gapo == 1); CHECK(h.n_gape == 0);
    CHECK(h.n_mirror == 0); CHECK(h.n_conv == 1); CHECK(h.alt == 1);
    const auto *cigar = ba::aln_meth_hit_cigar(result, h);
    CHECK(std::vector<uint32_t>(cigar, cigar + h.n_cig) ==
          std::vector<uint32_t>{40u << 4, 1u << 4 | 2u, 10u << 4});
    ba::bwa_free_read_seq(1, reads); free(gap);
    ba::ks_windows_free(&windows); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: an ALT window's mirror table tests a row's site on its displayed span"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // The read is the 50 bases after the site (REF G at 100). With -i 0 the search also reaches
    // the path 1D50M: a deletion of the site base before the read's start. Its raw span [100, 151)
    // holds the site, but its displayed alignment drops the terminal deletion, [101, 151), which
    // misses it. A mirror-table row must cover the site on its displayed span: the span is tested
    // only once the row's CIGARs, and so its displayed start, are built.
    namespace ba = bwa_aln;
    for (const bool mirror : {true, false}) {
        CAPTURE(mirror);
        bwa_tests::TempDir tmp{"ks_mirror_disp"};
        bwa_tests::StderrCapture quiet;
        uint32_t state = 20261201;
        auto flank = [&]() { return aln_test::lcg_dna(state, 100); };
        const std::string f1 = flank(), f2 = flank();
        std::string r = aln_test::lcg_dna(state, 50);
        std::string read = r;
        if (mirror) { r[10] = 'T'; read[10] = 'C'; } // read C over reference T: a mirror mismatch
        const std::string fa = tmp.unique_file();
        REQUIRE(aln_test::write_test_fasta(fa, {{"A", f1 + "G" + r + f2}}));
        build_meth_index(fa);
        FMI_search fmi((fa + ".meth").c_str());
        fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false);
        ba::aln_meth_ref_t mr;
        REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
        ba::ks_sites_t sites; ba::ks_windows_t windows;
        const auto vcf = write_vcf(tmp.file("s.vcf"), {row("A", 101, 'G', "A")});
        REQUIRE(ba::ks_load(vcf.c_str(), mr.bns, mr.pac, &sites) == 0);
        REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
        mr.known_snvs = &sites;
        auto *gap = ba::gap_init_opt(); gap->fnr = -1; gap->seed_len = 1024; gap->max_diff = 2;
        gap->indel_end_skip = 0; // let a deletion sit at the read's start
        ba::aln_meth_opt_t mo; mo.m.meth_mode = 1;
        mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND; ba::aln_meth_opt_finish(&mo);
        REQUIRE(mo.fast.ok); // the bit-parallel scoring path
        const auto fq = write_fq(tmp.file("r.fq"), {{"r", read}});
        auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
        auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
        ba::bwa_seq_close(input); REQUIRE(n == 1);
        const auto discovery = exhaustive_opt(*gap);
        ba::aln_meth_read_t wres; ba::aln_dup_state_t dup;
        CHECK(ba::aln_meth_search_batch(windows.bwt, windows.mref, &mo, 1, reads, &discovery, 1, 1, 0,
                                        1, 1000, &dup, &wres) == 0);
        CHECK(wres.blind_partial == 0);
        CHECK(!wres.hits.empty()); // the read is placed in the window
        // Every mirror-table row covers its window's site on its own displayed span.
        const ba::aln_meth_ref_t &wref = *windows.mref;
        for (const auto &m : wres.mirror_rows) {
            REQUIRE(m.rid >= 0); REQUIRE((size_t)m.rid < wref.window_site.size());
            const int64_t off = m.alignment.rb - (int64_t)wref.bns->anns[m.rid].offset;
            const int64_t site = wref.window_site[m.rid];
            CHECK(site >= off);
            CHECK(site < off + (m.alignment.re - m.alignment.rb));
        }
        // The table holds exactly one row, 1M1D49M at the site (the read's first base, A, over the
        // site's G as a G>A conversion, then the read's own first reference base deleted): it covers
        // the site on its displayed span. 1D50M, of the same cost, is not there.
        REQUIRE(wres.mirror_rows.size() == 1);
        const auto &kept = wres.mirror_rows[0];
        CHECK(kept.alignment.rb - (int64_t)wref.bns->anns[kept.rid].offset == wref.window_site[kept.rid]);
        CHECK(kept.alignment.re - kept.alignment.rb == 51);
        CHECK(kept.strand == 0);
        CHECK(kept.n_mirror == (mirror ? 1 : 0));
        CHECK(kept.alignment.raw_cigar == std::vector<uint32_t>{1u << 4, 1u << 4 | 2u, 49u << 4});
        CHECK(kept.alignment.cigar == kept.alignment.raw_cigar);
        ba::aln_meth_extra_t extra;
        ba::ks_meth_candidates(&windows, mr.bns, wres, &extra);
        // The one blind candidate forwarded is that row, on the main reference: contig A, forward,
        // the row's hypothesis, [100, 151) from the site (f1 is 100 bases), along 1M1D49M.
        std::vector<ba::aln_meth_candidate_t> blind;
        for (const auto &c : extra.rows) if (c.blind) blind.push_back(c);
        REQUIRE(blind.size() == wres.mirror_rows.size());
        const auto &bc = blind[0];
        CHECK(bc.rid == 0);
        CHECK(bc.strand == 0);
        CHECK(bc.hyp == (int)kept.hyp);
        CHECK(bc.rb == 100);
        CHECK(bc.re == 151);
        CHECK(bc.cig == std::vector<uint32_t>{1u << 4, 1u << 4 | 2u, 49u << 4});
        ba::bwa_free_read_seq(1, reads); free(gap);
        ba::ks_windows_free(&windows); ba::aln_meth_ref_free(&mr);
    }
}

TEST_CASE("aln_known_snvs: without ALT windows the mirror table keys a row on its displayed start"
          * doctest::test_suite("unit/aln_known_snvs")) {
    // The main-reference companion of the case above, without sites: the read is the 50 bases
    // after a G at 100, with a mirror mismatch (read C over reference T) at its offset 10. With -i 0
    // and no stock cuts (-N) the conversion-blind mirror table sees three rows with that mismatch:
    // 50M at 101, 1M1D49M at 100 and 1D50M, whose raw window starts at 100 but whose displayed
    // alignment starts at 101 (the terminal deletion is dropped). The table keys each row on its
    // displayed start, so 1D50M competes at 101 with the cheaper 50M, not at 100 with 1M1D49M.
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"mirror_disp_main"};
    bwa_tests::StderrCapture quiet;
    uint32_t state = 20261201;
    auto flank = [&]() { return aln_test::lcg_dna(state, 100); };
    const std::string f1 = flank(), f2 = flank();
    std::string r = aln_test::lcg_dna(state, 50);
    std::string read = r;
    r[10] = 'T'; read[10] = 'C';
    const std::string fa = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(fa, {{"A", f1 + "G" + r + f2}}));
    build_meth_index(fa);
    FMI_search fmi((fa + ".meth").c_str());
    fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *gap = ba::gap_init_opt(); gap->fnr = -1; gap->seed_len = 1024; gap->max_diff = 2;
    gap->indel_end_skip = 0; gap->mode |= BWA_MODE_NONSTOP;
    ba::aln_meth_opt_t mo; mo.m.meth_mode = 1;
    mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND; ba::aln_meth_opt_finish(&mo);
    REQUIRE(mo.fast.ok); // the bit-parallel scoring path, which defers a row's CIGARs
    const auto fq = write_fq(tmp.file("r.fq"), {{"r", read}});
    auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    ba::bwa_seq_close(input); REQUIRE(n == 1);
    ba::aln_meth_read_t res;
    ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads, gap, 1, 1, 0, 1, 1000, nullptr, &res);
    CHECK(res.blind_partial == 0);
    // The genomic hits: 50M at 101 (one mirror mismatch) is the best.
    REQUIRE(!res.hits.empty());
    CHECK(res.hits[0].pos == 101);
    CHECK(res.hits[0].span == 50);
    // The mirror-free strata: best cost 0 at 101 (50M with its mirror mismatch free), and the loci
    // up to s_mm above it. 1M1D49M at 100 is its own locus, kept for the shadow pairing; keyed on
    // its raw start, 1D50M would take that locus and, at its displayed start 101, merge it into 50M's.
    REQUIRE(mr.bns->anns[0].offset == 0);
    CHECK(res.blind_best == 0);
    CHECK(res.blind_c1 == 1);
    CHECK(res.blind_c2 == 3);
    REQUIRE(res.blind_rows.size() == 2);
    const auto &d = res.blind_rows[0];
    CHECK(d.pos == 100); CHECK(d.span == 51); CHECK(d.strand == 0);
    CHECK(d.n_mm == 1); CHECK(d.n_gapo == 1); CHECK(d.cost == 14);
    CHECK(d.rid == 0); CHECK(d.hyp == 1); CHECK(d.n_gape == 0);
    // 2I48M at 103: the read's first two bases inserted, then 48 bases matching r from its offset 2
    // with the mirror mismatch at offset 10 free, so no mismatch; one gap open and one extension,
    // 11 + 4 = 15.
    const auto &e = res.blind_rows[1];
    CHECK(e.pos == 103); CHECK(e.span == 48); CHECK(e.strand == 0);
    CHECK(e.rid == 0); CHECK(e.hyp == d.hyp);
    CHECK(e.n_mm == 0); CHECK(e.n_gapo == 1); CHECK(e.n_gape == 1); CHECK(e.cost == 15);
    ba::bwa_free_read_seq(1, reads); free(gap);
    ba::bwt_destroy(bwt); ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_known_snvs: --meth an ALT-window hit's soft-clipped insertion is scored as its search path"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_meth_retry"}; const std::string dir = tmp.path();
    // The read starts one base before c1, so the ALT-window search's hit soft-clips that base
    // (1S40M). The candidate restores the clip as the search path's leading insertion (1I40M) and
    // the row is scored along it. The read carries the ALT (A>C at c1:30) and a stretch shifted one
    // base right (TACAT read as TTACA): four mismatches, one gap open, within -n 5 -o 1. (A window
    // DP would trade the mismatches for an insertion and a deletion: three gap opens, over -o 1.)
    uint32_t state = 4242;
    const std::string core = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACT";
    const std::string read = "TGCTAAAGACAATTTACAAACATACACGTCCGCACGAAACT";
    const std::string c1 = core + aln_test::lcg_dna(state, 300);
    const std::string prefix = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", c1}}));
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    build_meth_index(prefix);
    const std::string fq = write_fq(dir + "/r.fq", {{"r", read}});
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", 30, 'A', "C")});
    const std::string sam = dir + "/out.sam";
    bwa_tests::StderrCapture quiet;
    auto one = [&](std::vector<std::string> args) {
        args.insert(args.end(), {"-n", "5", "-o", "1", "-i", "0", "-l", "1024", "-f", sam, prefix, fq});
        REQUIRE(run(args) == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
        return rec[0];
    };
    // Stock (no sites): with the REF base the read has five mismatches and a gap open, over -n 5.
    CHECK(one({"--meth"})[1] == "4");
    const auto r = one({"--meth", "--known-snvs", vcf});
    INFO(slurp(sam));
    CHECK(r[1] == "0"); CHECK(r[2] == "c1"); CHECK(r[3] == "1"); CHECK(r[5] == "1S40M");
    CHECK(r[4] == "37");
    CHECK(tag(r, "NM:i:") == "NM:i:5");
    CHECK(tag(r, "MD:Z:") == "MD:Z:13A0C0A0T12A10");
    CHECK(tag(r, "XV:Z:") == "XV:Z:c1:30:A>C,A,5,5,1,37");
}

TEST_CASE("aln_known_snvs: --meth ALT-window candidates without a path are realigned within the window's extent"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"ks_meth_pathless"};
    // The reference, read and site of the soft-clipped insertion case above, searched directly so
    // the genomic search is given the window search's candidates with their paths removed: each
    // is then refined by the window DP. The DP's best realignment trades the four mismatches for an
    // insertion and a deletion: three gap opens with the leading insertion, over -o 1. Retried with
    // its indels held to the window's extent (one inserted base), it is the leading insertion and
    // 40 aligned bases with the four mismatches and the ALT: within -n 5.
    uint32_t state = 4242;
    const std::string core = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACT";
    const std::string bases = "TGCTAAAGACAATTTACAAACATACACGTCCGCACGAAACT";
    const std::string c1 = core + aln_test::lcg_dna(state, 300);
    const std::string prefix = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", c1}}));
    build_meth_index(prefix);
    FMI_search fmi((prefix + ".meth").c_str());
    fmi.load_index(/*load_pac=*/false, 1, /*build_seed_jump=*/false, BWAMEM_HUGETLB_OFF, /*allow_shm=*/false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, prefix.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t sites; ba::ks_windows_t windows;
    const std::string vcf = write_vcf(tmp.file("s.vcf"), {row("c1", 30, 'A', "C")});
    REQUIRE(ba::ks_load(vcf.c_str(), mr.bns, mr.pac, &sites) == 0);
    {
        bwa_tests::StderrCapture quiet;
        REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
    }
    mr.known_snvs = &sites;
    ba::gap_opt_t *g = ba::gap_init_opt();
    ba::gap_opt_t gap = *g; free(g);
    gap.fnr = -1; gap.max_diff = 5; gap.max_gapo = 1; gap.indel_end_skip = 0; gap.seed_len = 1024;
    ba::aln_meth_opt_t mo; meth_cli_t cli = {}; // a bare --meth, as aln parses and finishes it
    REQUIRE(meth_opts_parse_shared(OPT_METH, nullptr, &mo.m, &cli) == 1);
    meth_opts_finalize_shared(&mo.m, &cli);
    ba::aln_meth_opt_finish(&mo);
    const std::string fq = write_fq(tmp.file("r.fq"), {{"r", bases}});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    ba::bwa_seq_close(input);
    REQUIRE(n == 1);
    // The ALT-window search runs as ks_meth_search runs it: with the read's own options, as a
    // candidate generator.
    ba::aln_meth_read_t window;
    ba::aln_meth_search_batch(windows.bwt, windows.mref, &mo, 1, reads, &gap, 1, 1, 0, 1, 1000, nullptr, &window);
    ba::aln_meth_extra_t extra;
    ba::ks_meth_candidates(&windows, mr.bns, window, &extra);
    REQUIRE(!extra.rows.empty());
    for (ba::aln_meth_candidate_t &c : extra.rows) {
        CHECK(c.cig == std::vector<uint32_t>{1u << 4 | 1, 40u << 4}); // the premise: a path ...
        c.cig.clear(); // ... which this test removes
    }
    ba::aln_meth_read_t genomic;
    ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads, &gap, 1, 1, 0, 1, 1000, nullptr, &genomic, &extra);
    REQUIRE(genomic.main >= 0);
    CHECK(genomic.flags == 0);
    CHECK(genomic.c1 == 1); CHECK(genomic.c2 == 0);
    const ba::aln_meth_hit_t &h = genomic.hits[genomic.main];
    CHECK(h.rid == 0); CHECK(h.pos == 0); CHECK(h.strand == 0);
    CHECK(h.n_mm == 4); CHECK(h.n_gapo == 1); CHECK(h.n_gape == 0);
    CHECK(h.alt == 1); // the credited ALT: the first (only) site from the placement
    const uint32_t *cig = ba::aln_meth_hit_cigar(genomic, h);
    // The display alignment, as the soft-clipped insertion case above reports it: 1S40M at c1:1.
    CHECK(std::vector<uint32_t>(cig, cig + h.n_cig) == std::vector<uint32_t>{1u << 4 | 4, 40u << 4});
    CHECK(h.span == 40);
    ba::bwa_free_read_seq(1, reads);
    mr.known_snvs = nullptr;
    ba::ks_windows_free(&windows);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: negative gap-open limits allow ungapped methylation ALT reads only"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsMethIndex x;
    bwa_tests::TempDir tmp{"ks_negative_gap"}; const std::string dir = tmp.path();
    int beg = 440, q = 12;
    while (x.c1[beg + q] == 'C') ++beg;
    const char ref = x.c1[beg + q], alt = TwoSites(x.c1).not_c(ref)[0];
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", beg + q + 1, ref, std::string(1, alt))});
    std::string a = x.c1.substr(beg, 30); a[q] = alt;
    std::string gapped = a; gapped.erase(20, 1);
    const std::string fq = write_fq(dir + "/r.fq", {{"ref", conv_ct(x.c1.substr(beg, 30))},
        {"alt", conv_ct(a)}, {"gap", conv_ct(gapped)}});
    bwa_tests::StderrCapture quiet;
    std::vector<std::vector<std::string>> zero;
    for (const std::string limit : {"0", "-1"}) {
        const std::string sam = dir + "/" + limit + ".sam";
        REQUIRE(run({"--meth", "--known-snvs", vcf, "-n", "0", "-l", "1024", "-o", limit,
                     "-f", sam, x.prefix, fq}) == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 3);
        for (int i = 0; i < 2; ++i) {
            CHECK(rec[i][3] == std::to_string(beg + 1)); CHECK(rec[i][5] == "30M");
        }
        CHECK((std::stoi(rec[2][1]) & 4) != 0);
        if (limit == "0") zero = rec; else CHECK(rec == zero);
    }
    // With one difference available the deletion can fit, but only when gaps are enabled.
    const std::string gapfq = write_fq(dir + "/gap.fq", {{"gap", conv_ct(gapped)}});
    for (const std::string limit : {"1", "0", "-1"}) {
        const std::string sam = dir + "/gap" + limit + ".sam";
        REQUIRE(run({"--meth", "--known-snvs", vcf, "-n", "1", "-l", "1024", "-o", limit,
                     "-f", sam, x.prefix, gapfq}) == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
        if (limit == "1") {
            CHECK((std::stoi(rec[0][1]) & 4) == 0); CHECK(rec[0][5].find('D') != std::string::npos);
        } else CHECK((std::stoi(rec[0][1]) & 4) != 0);
    }
}

TEST_CASE("aln_known_snvs: hidden conversion votes never select twins"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    bntann1_t ann = {}; ann.name = const_cast<char *>("c1"); ann.len = 30;
    bntseq_t bns = {}; bns.n_seqs = 1; bns.anns = &ann; bns.l_pac = 30;
    auto *opt = ba::gap_init_opt();
    uint8_t pac[8] = {};
    for (int hyp : {0, 1}) for (bool cpg : {false, true}) for (bool context : {false, true}) {
        const uint8_t ref = hyp ? 1 : 2, alt = hyp ? 3 : 0;
        std::fill(pac, pac + 8, 0);
        auto put = [&](int pos, int base) { pac[pos >> 2] |= base << ((~pos & 3) << 1); };
        put(10, ref); put(hyp ? 11 : 9, context ? (hyp ? 2 : 1) : (hyp ? 0 : 3));
        ba::ks_sites_t sites; sites.by_contig = {{{10, ref, alt}}};
        uint8_t seq[20] = {}; seq[10] = alt;
        ba::bwa_seq_t s = {}; s.len = 20; s.type = BWA_TYPE_UNIQUE; s.seq = seq;
        std::vector<ba::ks_vote_t> votes;
        const int first = ba::ks_site_votes(&sites, &bns, opt, &s, -1, hyp, &votes, pac, cpg);
        REQUIRE(votes.size() == 1);
        const bool hidden = !cpg || context;
        CHECK(votes[0].allele == (hidden ? 'H' : 'A'));
        CHECK(first == (hidden ? -1 : 0));
        std::string xv; ba::ks_format_xv(&bns, votes, first, -1, 0, &xv);
        CHECK(xv.substr(xv.size() - 5) == "NA,NA");
    }
    free(opt);
}

TEST_CASE("aln_known_snvs: ALT gapped refinement keeps the credited allele and CIGAR"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_indel"}; const std::string dir = tmp.path();
    const std::string ref = "ATGCATCCCATCTCGGCTCTCTGACTCCGG";
    const std::string read = "ATGCATCCCATCTCGATCTCTGACTCCGG";
    const std::string prefix = tmp.unique_file(), fq = dir + "/r.fq", sam = dir + "/out.sam";
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", ref}}));
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    FILE *fp = fopen(fq.c_str(), "w"); REQUIRE(fp != nullptr);
    fprintf(fp, "@r\n%s\n+\n%s\n", read.c_str(), std::string(read.size(), 'I').c_str()); REQUIRE(fclose(fp) == 0);
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", 16, 'G', "A")});
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"--known-snvs", vcf, "-n", "2", "-f", sam, prefix, fq}) == 0);
    const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
    CHECK(rec[0][5] == "16M1D13M");
    CHECK(tag(rec[0], "XV:Z:").find("c1:16:G>A,A,1,2,") != std::string::npos);
    CHECK(tag(rec[0], "NM:i:") == "NM:i:2");
}

TEST_CASE("aln_known_snvs: help excludes credited records from the stock identity guarantee"
          * doctest::test_suite("unit/aln_known_snvs")) {
    FILE *fp = tmpfile(); REQUIRE(fp != nullptr);
    fflush(stdout); const int saved = dup(fileno(stdout)); REQUIRE(saved >= 0);
    REQUIRE(dup2(fileno(fp), fileno(stdout)) >= 0);
    const int status = run({"--help"}); fflush(stdout);
    REQUIRE(dup2(saved, fileno(stdout)) >= 0); close(saved);
    REQUIRE(status == 0); rewind(fp);
    std::string text; char buf[4096]; size_t n;
    while ((n = fread(buf, 1, sizeof buf, fp))) text.append(buf, n);
    fclose(fp);
    CHECK(text.find("--ref-span-insert, --known-snvs or") != std::string::npos);
}

TEST_CASE("aln_known_snvs: collapsed mirror cells are free for away but not biological votes"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    bntann1_t ann = {}; ann.name = const_cast<char *>("c1"); ann.len = 40;
    bntseq_t bns = {}; bns.n_seqs = 1; bns.anns = &ann; bns.l_pac = 40;
    auto *opt = ba::gap_init_opt(); opt->fnr = 0; opt->max_diff = 0;
    for (int hyp : {0, 1}) {
        const uint8_t ref = hyp ? 3 : 0, observed = hyp ? 1 : 2, alt = hyp ? 0 : 3;
        ba::ks_sites_t sites; sites.by_contig = {{{10, ref, alt}}};
        uint8_t seq[20] = {}; seq[10] = observed;
        ba::bwa_seq_t read = {}; read.len = 20; read.type = BWA_TYPE_UNIQUE; read.seq = seq;
        std::vector<ba::ks_vote_t> votes;
        CHECK(ba::ks_site_votes(&sites, &bns, opt, &read, -1, hyp, &votes, nullptr, 0, 1) == -1);
        REQUIRE(votes.size() == 1); CHECK(votes[0].allele == 'O');
        CHECK(votes[0].away == 0); CHECK(votes[0].max_diff == 0);
        CHECK(!(votes[0].away <= votes[0].max_diff - 1));
    }
    free(opt);
}

TEST_CASE("aln_known_snvs: work-limited plain searches keep stock records, with duplicate sharing"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_twin_limit"}; const std::string dir = tmp.path();
    uint32_t state = 177;
    std::string ref = aln_test::lcg_dna(state, 3000);
    const std::string bases = "CAGGGGTTTTAATGAATGTCGGATCCTCAT";
    ref.replace(1000, bases.size(), bases);
    const std::string prefix = tmp.unique_file();
    FILE *fp = fopen(prefix.c_str(), "w"); REQUIRE(fp != nullptr);
    fprintf(fp, ">c1\n%s\n", ref.c_str()); REQUIRE(fclose(fp) == 0);
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", 1011, 'A', "C")});
    const std::string fq = write_fq(dir + "/r.fq", {{"r0", bases}, {"r1", bases}});
    const std::string mate = write_fq(dir + "/mate.fq", {{"r0", revcomp(ref.substr(1040, 30))},
        {"r1", revcomp(ref.substr(1040, 30))}});
    bwa_tests::StderrCapture quiet;
    // At -m 2 the reads' own searches stop: stock leaves them unmapped, and a window hit is not
    // credited against an incomplete search, so they stay unmapped with no vote. At -m 100 every
    // search completes.
    for (const std::string limit : {"2", "100"}) {
        const std::string sam = dir + "/" + limit + ".sam";
        REQUIRE(run({"--known-snvs", vcf, "-n", "2", "-o", "0", "-l", "1024", "-m", limit,
                     "-f", sam, prefix, fq}) == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 2);
        for (const auto &r : rec) {
            if (limit == "2") {
                CHECK(r[1] == "4"); CHECK(r[3] == "0"); CHECK(tag(r, "XV:Z:").empty());
                continue;
            }
            REQUIRE(r[3] == "1001"); REQUIRE(std::stoi(r[4]) > 0);
            CHECK(tag(r, "XV:Z:") == "XV:Z:c1:1011:A>C,R,0,2,1,37");
        }
    }
    // Duplicate search results must own their intervals and retain the representative's cutoff.
    FMI_search fmi(prefix.c_str()); fmi.load_index(true, 1, false);
    bwa_aln::bwt_t *bwt = bwa_aln::bwt_from_fmi(&fmi);
    auto *opt = bwa_aln::gap_init_opt(); opt->fnr = -1; opt->max_diff = 2; opt->max_gapo = 0;
    opt->max_entries = 2; opt->seed_len = INT_MAX;
    std::string swapped = bases; swapped[10] = 'C';
    uint8_t codes[30]; for (int i = 0; i < 30; ++i) codes[i] = std::string("ACGT").find(swapped[29 - i]);
    bwa_aln::bwa_seq_t searches[2] = {};
    for (auto &s : searches) { s.len = 30; s.seq = codes; }
    bwa_aln::aln_dup_state_t dup_state;
    CHECK(bwa_aln::aln_search_batch(bwt, 2, searches, opt, 1, &dup_state) == 1);
    CHECK(searches[0].search_incomplete == 1); CHECK(searches[1].search_incomplete == 1);
    CHECK(searches[0].aln != searches[1].aln);
    for (auto &s : searches) free(s.aln);
    free(opt); bwa_aln::bwt_destroy(bwt);
    // Paired, in either order: the work-limited ends keep stock's records (no window credit).
    for (bool reverse : {false, true}) {
        const std::string sam = dir + "/paired.sam", stock = dir + "/paired.stock.sam";
        const std::string r1 = reverse ? mate : fq, r2 = reverse ? fq : mate;
        REQUIRE(run({"-n", "2", "-o", "0", "-l", "1024", "-m", "2", "-f", stock, prefix, r1, r2}) == 0);
        REQUIRE(run({"--known-snvs", vcf, "-n", "2", "-o", "0", "-l", "1024", "-m", "2", "-f", sam,
                     prefix, r1, r2}) == 0);
        require_records(slurp(sam), {"r0", "r1"}, true);
        CHECK(records(slurp(sam)) == records(slurp(stock)));
    }
}

TEST_CASE("aln_known_snvs: twin spans use the original contig and preserve valid slop"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bntann1_t ann[2] = {}; ann[0].offset = 0; ann[0].len = 100; ann[1].offset = 100; ann[1].len = 100;
    bntseq_t bns = {}; bns.anns = ann; bns.n_seqs = 2; bns.l_pac = 200;
    for (int64_t shift : {-5, 0, 5}) CHECK(bwa_aln::ks_twin_same_contig(&bns, 120 + shift, 20, 120));
    CHECK_FALSE(bwa_aln::ks_twin_same_contig(&bns, 114, 20, 120));
    CHECK_FALSE(bwa_aln::ks_twin_same_contig(&bns, 126, 20, 120));
    CHECK_FALSE(bwa_aln::ks_twin_same_contig(&bns, 99, 20, 100)); // neighboring contig, within slop
    CHECK_FALSE(bwa_aln::ks_twin_same_contig(&bns, 180, 21, 180)); // deletion-derived span past end
    CHECK(bwa_aln::ks_twin_same_contig(&bns, 180, 20, 180));
    CHECK_FALSE(bwa_aln::ks_twin_same_contig(&bns, 120, 0, 120));
}

TEST_CASE("aln_known_snvs: paired twin spans honor search shifts and refined CIGARs"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    bntann1_t ann = {}; ann.len = 100;
    bntseq_t bns = {}; bns.anns = &ann; bns.n_seqs = 1; bns.l_pac = 100;
    ba::bwa_seq_t q = {}; q.len = 25; q.type = BWA_TYPE_UNIQUE;
    q.pos = 75; q.ref_shift = 1;
    CHECK_FALSE(ba::ks_twin_read_same_contig(&bns, &q, q.pos));
    q.pos = 76; q.ref_shift = -1;
    CHECK(ba::ks_twin_read_same_contig(&bns, &q, q.pos));
    ba::bwa_seq_t mate = {}; mate.len = 25; mate.type = BWA_TYPE_UNIQUE; mate.pos = 75; mate.ref_shift = 1;
    CHECK_FALSE(ba::ks_twin_pair_same_contig(&bns, &q, &mate, q.pos));
    CHECK_FALSE(ba::ks_twin_pair_same_contig(&bns, &mate, &q, mate.pos));
    mate.pos = 76; mate.ref_shift = -1;
    CHECK(ba::ks_twin_pair_same_contig(&bns, &q, &mate, q.pos));
    CHECK(ba::ks_twin_pair_same_contig(&bns, &mate, &q, mate.pos));
    mate.type = BWA_TYPE_NO_MATCH; mate.pos = 100; mate.ref_shift = INT_MAX;
    CHECK(ba::ks_twin_pair_same_contig(&bns, &q, &mate, q.pos));
    q.pos = 75; q.ref_shift = 0;
    CHECK(ba::ks_twin_read_same_contig(&bns, &q, q.pos));
    q.ref_shift = -25;
    CHECK_FALSE(ba::ks_twin_read_same_contig(&bns, &q, q.pos));
    q.ref_shift = INT_MIN;
    CHECK_FALSE(ba::ks_twin_read_same_contig(&bns, &q, q.pos));
    q.ref_shift = INT_MAX;
    CHECK_FALSE(ba::ks_twin_read_same_contig(&bns, &q, q.pos));
    ba::bwa_cigar_t cigar = __cigar_create(0, 25); q.cigar = &cigar; q.n_cigar = 1;
    CHECK(ba::ks_twin_read_same_contig(&bns, &q, q.pos)); // CIGAR overrides stale shift
    cigar = __cigar_create(0, 26);
    CHECK_FALSE(ba::ks_twin_read_same_contig(&bns, &q, q.pos));
    cigar = __cigar_create(1, 25);
    CHECK_FALSE(ba::ks_twin_read_same_contig(&bns, &q, q.pos)); // zero reference consumption
}

TEST_CASE("aln_known_snvs: plain twins cannot certify a contig bridge"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_twin_bridge"}; const std::string dir = tmp.path();
    const std::string prefix = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", "GCTA"}, {"c2", std::string(169, 'A') + "C"}}));
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    const std::string fq = write_fq(dir + "/r.fq", {{"r", std::string(169, 'A') + "C"}});
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c2", 170, 'C', "A")});
    const std::string sam = dir + "/out.sam";
    bwa_tests::StderrCapture quiet;
    for (bool paired : {false, true}) {
        std::vector<std::string> args{"--known-snvs", vcf, "-n", "0", "-o", "0", "-l", "1024", "-f", sam, prefix, fq};
        if (paired) args.push_back(fq);
        REQUIRE(run(args) == 0); require_records(slurp(sam), {"r"}, paired);
        const auto rec = records(slurp(sam));
        for (const auto &r : rec) {
            CHECK(r[2] == "c2"); CHECK(r[3] == "1"); CHECK(r[5] == "170M");
            const std::string xv = tag(r, "XV:Z:");
            REQUIRE(xv.find("c2:170:C>A,R,0,0,") != std::string::npos);
            const size_t last = xv.rfind(','), before = xv.rfind(',', last - 1);
            CHECK(xv.substr(before + 1, last - before - 1) == "0");
        }
    }
}

TEST_CASE("aln_known_snvs: a plain paired twin's supporting mate cannot cross a contig end"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_twin_mate_bridge"}; const std::string dir = tmp.path();
    const std::string prefix = tmp.unique_file();
    uint32_t state = 90210;
    const std::string c1 = aln_test::lcg_dna(state, 400), c2 = aln_test::lcg_dna(state, 400);
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", c1}, {"c2", c2}}));
    REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    // Read 1 lies inside c1 over the site (with REF), so its twin (the ALT) lands at the same place
    // inside c1. Read 2, and the twin's copy of it, reads across the c1/c2 junction: the twin is
    // not supported by a placement inside one contig.
    const int site = 220;
    const std::string r1 = c1.substr(200, 50), r2 = revcomp(c1.substr(370) + c2.substr(0, 20));
    const std::string fq1 = write_fq(dir + "/r1.fq", {{"p", r1}}), fq2 = write_fq(dir + "/r2.fq", {{"p", r2}});
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", site + 1, c1[site], std::string(1, other(c1[site])))});
    const std::string sam = dir + "/out.sam";
    bwa_tests::StderrCapture quiet;
    REQUIRE(run({"--known-snvs", vcf, "-n", "2", "-o", "0", "-l", "1024", "-f", sam, prefix, fq1, fq2}) == 0);
    require_records(slurp(sam), {"p"}, true);
    for (const auto &r : records(slurp(sam))) {
        if (!(std::stoi(r[1]) & 64)) continue;
        CHECK(r[2] == "c1"); CHECK(r[3] == "201"); CHECK(r[5] == "50M");
        const std::string xv = tag(r, "XV:Z:");
        REQUIRE(xv.rfind("XV:Z:c1:221:" + std::string(1, c1[site]) + ">", 0) == 0);
        CHECK(xv.find(",R,0,2,") != std::string::npos);
        const size_t last = xv.rfind(','), before = xv.rfind(',', last - 1);
        CHECK(xv.substr(before + 1, last - before - 1) == "0");
    }
}

TEST_CASE("aln_known_snvs: a paired twin's mate moved by pairing is checked with its new hit's span"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x;
    FMI_search fmi(x.prefix.c_str()); fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    const bntseq_t *bns = fmi.idx->bns;
    const int64_t c1_len = (int64_t)x.c1.size();
    std::vector<ba::bwtint_t> rows(x.c1.size(), (ba::bwtint_t)-1);
    for (ba::bwtint_t r = 0; r <= bwt->seq_len; ++r) {
        int strand;
        const auto p = ba::bwa_sa2pos(bns, bwt, r, 50, &strand);
        if (strand == 0 && p < rows.size()) rows[p] = r;
    }
    // The mate (end 0, no hit list) is placed at its best hit, an insertion (ref_shift -1). Its
    // ungapped second hit is c1's last 50 bases, and only that one pairs with the twin (end 1,
    // listed, reverse, inside c2), so pairing moves the mate there without updating ref_shift. As in
    // stock, the forward start comes from the hit's end and the stale span: one base to the right,
    // so the mate's ungapped record (50M) would end one base past c1.
    const int64_t far = 100, near_end = c1_len - 50;
    REQUIRE(rows[far] != (ba::bwtint_t)-1); REQUIRE(rows[near_end] != (ba::bwtint_t)-1);
    std::vector<ba::bwt_aln1_t> aln(2);
    aln[0].k = aln[0].l = rows[far]; aln[0].n_gapo = 1; aln[0].n_ins = 1; aln[0].score = 11;
    aln[1].k = aln[1].l = rows[near_end]; aln[1].n_mm = 4; aln[1].score = 12;
    ba::bwa_seq_t mate = {}, twin = {};
    mate.type = twin.type = BWA_TYPE_UNIQUE;
    mate.full_len = mate.clip_len = mate.len = twin.full_len = twin.clip_len = twin.len = 50;
    mate.aln = aln.data(); mate.n_aln = 2; mate.c1 = 1; mate.c2 = 1;
    mate.pos = far; mate.ref_shift = -1; mate.n_gapo = 1; mate.score = 11;
    mate.mapQ = mate.seQ = twin.mapQ = twin.seQ = 37;
    twin.pos = c1_len + 10; twin.strand = 1; twin.c1 = 1;
    ba::bwa_seq_t *seqs[2] = {&mate, &twin};
    std::vector<ba::pe_hit_t> h[2] = {{}, {{c1_len + 10, 1, 0, 0, 0, 0, 0}}};
    const std::vector<ba::pe_hit_t> *hits[2] = {h, h + 1};
    auto *pe = ba::bwa_init_pe_opt(); auto *gap = ba::gap_init_opt();
    pe->n_multi = pe->N_multi = 0;
    ba::isize_info_t ii = {}; ii.avg = -1;
    int32_t moved[2] = {-2, -2};
    int32_t *moved_span[2] = {moved, moved + 1};
    ba::bwa_pe_pair(bns, bwt, 1, seqs, &ii, pe, gap, hits, moved_span);
    REQUIRE((int64_t)mate.pos == near_end + 1);
    CHECK(mate.ref_shift == -1); // stock leaves the previous hit's
    CHECK(moved[0] == 50);
    CHECK(moved[1] == -1);
    // With the stale shift the mate's span (49) fits inside c1; its hit's span (50) does not.
    CHECK(ba::ks_twin_pair_same_contig(bns, &twin, &mate, twin.pos));
    CHECK_FALSE(ba::ks_twin_pair_same_contig(bns, &twin, &mate, twin.pos, moved[1], moved[0]));
    // An end with a CIGAR (a rescued mate) is checked with its CIGAR, whatever pairing recorded.
    ba::bwa_cigar_t cigar = __cigar_create(FROM_M, 49); mate.cigar = &cigar; mate.n_cigar = 1;
    CHECK(ba::ks_twin_pair_same_contig(bns, &twin, &mate, twin.pos, moved[1], moved[0]));
    ba::bwt_destroy(bwt);
    free(pe); free(gap);
}

TEST_CASE("aln_known_snvs: negative plain twin placements reject moved tied and strand-inverted hits"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x; FMI_search fmi(x.prefix.c_str()); fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    auto *opt = ba::gap_init_opt(); ba::bwt_aln1_t hit = {};
    int strand = 0; ba::bwtint_t pos = (ba::bwtint_t)-1;
    for (ba::bwtint_t row = 0; row < bwt->seq_len; ++row) {
        pos = ba::bwa_sa2pos(fmi.idx->bns, bwt, row, 25, &strand);
        if (pos != (ba::bwtint_t)-1 && pos > 10) { hit.k = hit.l = row; break; }
    }
    REQUIRE(pos != (ba::bwtint_t)-1);
    ba::bwa_seq_t read = {}; read.len = 25; read.n_aln = 1; read.aln = &hit;
    ba::ks_windows_t windows; int mapq = -1;
    CHECK(ba::ks_twin_place(&windows, fmi.idx->bns, bwt, opt, &read, nullptr, 0, false, pos + 6, strand, &mapq) == 0);
    CHECK(mapq > 0);
    CHECK(ba::ks_twin_place(&windows, fmi.idx->bns, bwt, opt, &read, nullptr, 0, false, pos + 5, strand, &mapq) == 1);
    CHECK(ba::ks_twin_place(&windows, fmi.idx->bns, bwt, opt, &read, nullptr, 0, false, pos, 1 - strand, &mapq) == 0);
    hit.l = hit.k + 1;
    CHECK(ba::ks_twin_place(&windows, fmi.idx->bns, bwt, opt, &read, nullptr, 0, false, pos, strand, &mapq) == 0);
    ba::ks_site_t site = {10, 0, 1}; ba::ks_vote_t vote = {}; vote.rid = 0; vote.site = &site; vote.allele = 'A';
    std::string xv; ba::ks_format_xv(fmi.idx->bns, {vote}, 0, 0, 37, &xv);
    CHECK(xv.substr(xv.size() - 5) == ",0,37");
    free(opt); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: credited twin checks the deletion-derived full span"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x; FMI_search fmi(x.prefix.c_str()); fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::bwt_aln1_t hit = {}; bool found = false;
    for (ba::bwtint_t row = 0; row < bwt->seq_len; ++row) {
        int strand;
        if (ba::bwa_sa2pos(fmi.idx->bns, bwt, row, 26, &strand) == 400 && strand == 0) {
            hit.k = hit.l = row; found = true; break;
        }
    }
    REQUIRE(found); hit.n_del = 1; hit.n_gapo = 1; hit.score = 11;
    ba::ks_windows_t windows; windows.bns = fmi.idx->bns; windows.bwt = bwt;
    windows.win.resize(windows.bns->n_seqs);
    windows.win[0].rid = 0; windows.win[0].len = x.c1.size(); windows.win[0].site_pos = 410;
    ba::bwa_seq_t read = {}; read.len = 25;
    auto *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 1;
    int mapq = -1;
    CHECK(ba::ks_twin_place(&windows, fmi.idx->bns, bwt, opt, &read, &hit, 1, false, 400, 0, &mapq) == 1);
    CHECK(mapq > 0);
    // Keep the read's 25 bases inside the contig, but its one deleted base outside it.
    bntann1_t ann = fmi.idx->bns->anns[0]; ann.len = 425;
    bntseq_t shorter = *fmi.idx->bns; shorter.anns = &ann; shorter.n_seqs = 1;
    shorter.l_pac = ann.len; shorter.pos2rid_bucket = nullptr;
    CHECK(ba::ks_twin_place(&windows, &shorter, bwt, opt, &read, &hit, 1, false, 400, 0, &mapq) == 0);
    CHECK(mapq > 0);
    free(opt); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: stock twin placement checks the deletion-derived full span"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    KsIndex x; FMI_search fmi(x.prefix.c_str()); fmi.load_index(true, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::bwt_aln1_t hit = {}; bool found = false;
    for (ba::bwtint_t row = 0; row < bwt->seq_len; ++row) {
        int strand;
        if (ba::bwa_sa2pos(fmi.idx->bns, bwt, row, 26, &strand) == 400 && strand == 0) {
            hit.k = hit.l = row; found = true; break;
        }
    }
    REQUIRE(found); hit.n_del = 1; hit.n_gapo = 1; hit.score = 11;
    // No window hits: the read's own search result (one row with one deletion) is the twin's.
    ba::bwa_seq_t read = {}; read.len = 25; read.n_aln = 1; read.aln = &hit;
    ba::ks_windows_t windows;
    auto *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 1;
    int mapq = -1;
    CHECK(ba::ks_twin_place(&windows, fmi.idx->bns, bwt, opt, &read, nullptr, 0, false, 400, 0, &mapq) == 1);
    CHECK(mapq > 0);
    // c1 ends after the read's 25 bases but before its deleted base (l_pac unchanged, so the
    // hit's position is as before).
    bntann1_t ann[2] = {fmi.idx->bns->anns[0], fmi.idx->bns->anns[0]};
    ann[0].len = 425; ann[1].offset = 425; ann[1].len = fmi.idx->bns->l_pac - 425;
    bntseq_t split = *fmi.idx->bns; split.anns = ann; split.n_seqs = 2; split.pos2rid_bucket = nullptr;
    mapq = -1;
    CHECK(ba::ks_twin_place(&windows, &split, bwt, opt, &read, nullptr, 0, false, 400, 0, &mapq) == 0);
    CHECK(mapq > 0);
    free(opt); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: additional window searches honor duplicate sharing in every mode"
          * doctest::test_suite("unit/aln_known_snvs")) {
    KsMethIndex x;
    bwa_tests::TempDir tmp{"ks_dup"}; const std::string dir = tmp.path();
    const int site = 480;
    const char allele = other(x.c1[site], 'C');
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", site + 1, x.c1[site], std::string(1, allele))});
    const std::string a = dir + "/a.fq", b = dir + "/b.fq";
    for (int j = 0; j < 2; ++j) {
        FILE *fp = fopen((j ? b : a).c_str(), "w"); REQUIRE(fp != nullptr);
        std::string seq = j ? revcomp(x.c1.substr(510, 35)) : x.c1.substr(470, 35);
        if (!j) seq[10] = allele;
        for (int k = 0; k < 12; ++k) fprintf(fp, "@r%d\n%s\n+\n%s\n", k, seq.c_str(), std::string(35, 'I').c_str());
        REQUIRE(fclose(fp) == 0);
    }
    for (bool meth : {false, true}) for (bool paired : {false, true}) {
        std::string want;
        for (bool share : {false, true}) {
            const std::string sam = dir + "/out.sam";
            namespace ba = bwa_aln;
            ba::aln_opt_t o; ba::aln_opt_init(&o); o.share_dup_search = share;
            o.gap.fnr = -1; o.gap.max_diff = 0;
            ba::aln_meth_opt_t mo; mo.m.meth_mode = meth; ba::aln_meth_opt_finish(&mo);
            FMI_search fmi((meth ? x.prefix + ".meth" : x.prefix).c_str()); fmi.load_index(!meth, 1, false);
            ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi); ba::aln_meth_ref_t mr;
            if (meth) { REQUIRE(ba::aln_meth_ref_load(&mr, x.prefix.c_str(), fmi.idx->bns, 1) == 0); o.meth = &mo; o.meth_ref = &mr; }
            const bntseq_t *bns = meth ? mr.bns : fmi.idx->bns;
            const uint8_t *pac = meth ? mr.pac : fmi.idx->pac;
            ba::ks_sites_t sites; REQUIRE(ba::ks_load(vcf.c_str(), bns, pac, &sites) == 0);
            ba::ks_windows_t windows; REQUIRE(ba::ks_windows_build(&sites, bns, pac, 1, meth, &windows) == 0);
            o.known_snvs = &sites; o.ks_windows = &windows;
            if (meth) mr.known_snvs = &sites;
            ba::aln_out_t *out = ba::aln_out_open(sam.c_str(), 0, 0, "", 1); REQUIRE(out != nullptr);
            const int result = meth ? (paired ? ba::aln_run_pe_meth(&o, bwt, a.c_str(), b.c_str(), out) : ba::aln_run_se_meth(&o, bwt, a.c_str(), out))
                                    : (paired ? ba::aln_run_pe(&o, bwt, bns, fmi.idx->pac, a.c_str(), b.c_str(), out) : ba::aln_run_se(&o, bwt, bns, fmi.idx->pac, a.c_str(), out));
            REQUIRE(result == 0); REQUIRE(ba::aln_out_close(out) == 0);
            ba::ks_windows_free(&windows); ba::bwt_destroy(bwt); if (meth) ba::aln_meth_ref_free(&mr);
            std::vector<std::string> names;
            for (int i = 0; i < 12; ++i) names.push_back("r" + std::to_string(i));
            require_records(slurp(sam), names, paired);
            const auto rec = records(slurp(sam));
            for (int i = 0; i < 12; ++i) {
                const auto &r = rec[paired ? i * 2 : i];
                CHECK((std::stoi(r[1]) & 4) == 0); CHECK(r[2] == "c1"); CHECK(r[3] == "471");
                CHECK(r[5] == "35M");
                const std::string sid = "c1:481:" + std::string(1, x.c1[site]) + ">" + allele;
                CHECK(tag(r, "XV:Z:").find("XV:Z:" + sid + ",A,0,0,") == 0);
            }
            if (share) CHECK(body(slurp(sam)) == want); else want = body(slurp(sam));
        }
    }
}

TEST_CASE("aln_known_snvs: exhaustive merged hits retain higher-difference alternatives"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_nonstop"}; const std::string dir = tmp.path();
    uint32_t state = 773; const std::string read = aln_test::lcg_dna(state, 30);
    std::vector<std::pair<std::string, std::string>> contigs;
    for (int j = 0; j < 3; ++j) {
        std::string seq = read;
        if (j == 1) for (int p : {10, 20}) seq[p] = other(seq[p]);
        if (j == 2) for (int p : {7, 15, 23}) seq[p] = other(seq[p]);
        contigs.push_back({"c" + std::to_string(j + 1), aln_test::lcg_dna(state, 100) + seq + aln_test::lcg_dna(state, 100)});
    }
    const std::string prefix = tmp.unique_file(), fq = dir + "/r.fq", sam = dir + "/out.sam";
    REQUIRE(aln_test::write_test_fasta(prefix, contigs)); REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    FILE *fp = fopen(fq.c_str(), "w"); REQUIRE(fp != nullptr); fprintf(fp, "@r\n%s\n+\n%s\n", read.c_str(), std::string(30, 'I').c_str()); REQUIRE(fclose(fp) == 0);
    const auto vcf = write_vcf(dir + "/s.vcf", {row("c2", 111, contigs[1].second[110], std::string(1, read[10]))});
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"--known-snvs", vcf, "-N", "-n", "4", "-o", "0", "--max-xa-hits", "20", "-l", "1024", "-f", sam, prefix, fq}) == 0);
    const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
    INFO(slurp(sam));
    // The primary is the exact copy on c1; the two alternatives are exactly the fixture's other
    // copies: c2 (two mismatches, one of them the credited ALT) and c3 (three mismatches), each
    // forward at 101 with the edit distance against the original reference.
    CHECK(rec[0][2] == "c1"); CHECK(rec[0][3] == "101"); CHECK(rec[0][5] == "30M");
    CHECK(tag(rec[0], "X0:i:") == "X0:i:1");
    CHECK(tag(rec[0], "X1:i:") == "X1:i:2");
    const std::string xa = tag(rec[0], "XA:Z:");
    REQUIRE(xa.rfind("XA:Z:", 0) == 0);
    std::multiset<std::string> alts;
    for (size_t a = 5, b; a < xa.size(); a = b + 1) {
        b = xa.find(';', a);
        REQUIRE(b != std::string::npos);
        alts.insert(xa.substr(a, b - a));
    }
    CHECK(alts == std::multiset<std::string>{"c2,+101,30M,2", "c3,+101,30M,3"});
}

TEST_CASE("aln_known_snvs: extra window copies cannot hide a genomic alternative"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_copies"}; const std::string dir = tmp.path();
    uint32_t state = 478; const std::string read = aln_test::lcg_dna(state, 30);
    std::string a = aln_test::lcg_dna(state, 250) + read + aln_test::lcg_dna(state, 250);
    std::string b = a; b[260] = other(read[10]); b[270] = other(read[20]);
    const std::string prefix = tmp.unique_file(), fq = dir + "/r.fq", sam = dir + "/out.sam";
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", a}, {"c2", b}})); REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    FILE *fp = fopen(fq.c_str(), "w"); REQUIRE(fp != nullptr); fprintf(fp, "@r\n%s\n+\n%s\n", read.c_str(), std::string(30, 'I').c_str()); REQUIRE(fclose(fp) == 0);
    std::vector<std::string> rows = {row("c2", 261, b[260], std::string(1, read[10]))};
    std::string want;
    for (bool many : {false, true}) {
        if (many) for (int p = 150; p < 190; ++p) rows.push_back(row("c1", p + 1, a[p], std::string(1, other(a[p]))));
        const auto vcf = write_vcf(dir + "/s.vcf", rows);
        bwa_tests::StderrCapture capture;
        REQUIRE(run({"--known-snvs", vcf, "-n", "2", "-l", "1024", "-f", sam, prefix, fq}) == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
        CHECK(tag(rec[0], "X1:i:") == "X1:i:1");
        // the c2 copy (one difference once its site is credited) is the one alternative
        const std::string xa = tag(rec[0], "XA:Z:");
        CHECK(xa.find("XA:Z:c2,+251,30M,") == 0);
        if (!many) want = xa; else CHECK(xa == want);
    }
}

TEST_CASE("aln_known_snvs: full-read ALT-window discovery cannot discover over-budget long meth reads"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_long_discovery"}; const std::string dir = tmp.path();
    uint32_t state = 315;
    std::string ref = aln_test::lcg_dna(state, 1000); ref[500] = 'T';
    std::string altref = ref; altref[500] = 'A';
    const std::string fq = write_fq(dir + "/r.fq", {{"r", conv_ct(altref.substr(330, 350))}});
    const std::string shortfq = write_fq(dir + "/short.fq", {{"r", conv_ct(altref.substr(490, 35))}});
    const std::string vcf = write_vcf(dir + "/s.vcf", {row("c1", 501, 'T', "A")});
    std::string prefixes[2] = {tmp.unique_file(), tmp.unique_file(".alt.fa")};
    bwa_tests::StderrCapture quiet;
    for (int i = 0; i < 2; ++i) {
        REQUIRE(aln_test::write_test_fasta(prefixes[i], {{"c1", i ? altref : ref}}));
        build_meth_index(prefixes[i]);
    }
    const std::string sam = dir + "/out.sam";
    auto align = [&](int budget, bool explicit_alt, bool short_read) {
        std::vector<std::string> args{"--meth", "-n", std::to_string(budget), "-o", "0", "-l", "1024", "-f", sam};
        if (!explicit_alt) args.insert(args.end(), {"--known-snvs", vcf});
        args.insert(args.end(), {prefixes[explicit_alt], short_read ? shortfq : fq});
        REQUIRE(run(args) == 0); const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1); return rec[0];
    };
    CHECK((std::stoi(align(0, false, false)[1]) & 4) != 0);
    const auto oracle = align(0, true, false);
    CHECK(oracle[3] == "331"); CHECK(oracle[5] == "350M"); CHECK(std::stoi(oracle[4]) > 0);
    const auto genomic = align(1, false, false);
    CHECK(genomic[3] == oracle[3]); CHECK(genomic[5] == oracle[5]);
    CHECK(tag(genomic, "XV:Z:").find("c1:501:T>A,A,0,1,") != std::string::npos);
    const auto shortrec = align(0, false, true);
    CHECK(shortrec[3] == "491"); CHECK(shortrec[5] == "35M");
}

TEST_CASE("aln_known_snvs: long meth reads retain a credited second locus beyond the window length"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_long"}; const std::string dir = tmp.path();
    uint32_t state = 110; const std::string read = aln_test::lcg_dna(state, 350);
    std::string second = read; std::vector<int> changes;
    for (int p = 30; p < 300 && changes.size() < 2; ++p) if (read[p] != 'C') { changes.push_back(p); second[p] = other(read[p], 'C'); }
    const std::string prefix = tmp.unique_file(), fq = dir + "/r.fq", sam = dir + "/out.sam";
    const std::string flank = aln_test::lcg_dna(state, 100);
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", flank + read + flank}, {"c2", flank + second + flank}}));
    std::string converted = read; for (char &c : converted) if (c == 'C') c = 'T';
    FILE *fp = fopen(fq.c_str(), "w"); REQUIRE(fp != nullptr); fprintf(fp, "@r\n%s\n+\n%s\n", converted.c_str(), std::string(350, 'I').c_str()); REQUIRE(fclose(fp) == 0);
    build_meth_index(prefix);
    const auto vcf = write_vcf(dir + "/s.vcf", {row("c2", 101 + changes[0], second[changes[0]], std::string(1, read[changes[0]]))});
    bwa_tests::StderrCapture capture;
    REQUIRE(run({"--meth", "--known-snvs", vcf, "-n", "2", "-o", "0", "-l", "1024", "-f", sam, prefix, fq}) == 0);
    const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
    CHECK(tag(rec[0], "X1:i:") == "X1:i:1");
    INFO(slurp(sam));
    CHECK(tag(rec[0], "XA:Z:").find("c2,+101,350M,") != std::string::npos);
}

TEST_CASE("aln_known_snvs: incomplete meth window discovery cannot become a confident primary"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"ks_cap"}; const std::string dir = tmp.path();
    uint32_t state = 119; const std::string unit = aln_test::lcg_dna(state, 100);
    std::string reference; std::vector<std::string> rows;
    for (int i = 0; i < 8; ++i) { reference += unit; rows.push_back(row("c1", 100 * i + 41, unit[40], std::string(1, other(unit[40])))); }
    const std::string prefix = tmp.unique_file(), fq = dir + "/r.fq", sam = dir + "/out.sam";
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", reference}}));
    build_meth_index(prefix);
    std::string read = unit.substr(30, 25); read[10] = other(unit[40]);
    for (char &c : read) if (c == 'C') c = 'T';
    FILE *fp = fopen(fq.c_str(), "w"); REQUIRE(fp != nullptr); fprintf(fp, "@r\n%s\n+\n%s\n", read.c_str(), std::string(25, 'I').c_str()); REQUIRE(fclose(fp) == 0);
    FMI_search fmi((prefix + ".meth").c_str()); fmi.load_index(false, 1, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi); ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, prefix.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t sites; const auto vcf = write_vcf(dir + "/s.vcf", rows);
    REQUIRE(ba::ks_load(vcf.c_str(), mr.bns, mr.pac, &sites) == 0);
    ba::ks_windows_t windows; REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
    // the ALT-window search is a candidate generator: it does not try the no-hit proof
    REQUIRE(windows.mref != nullptr);
    CHECK(windows.mref->ks_window == 1);
    mr.known_snvs = &sites;
    ba::aln_opt_t o; ba::aln_opt_init(&o); o.gap.fnr = -1; o.gap.max_diff = 0;
    ba::aln_meth_opt_t mo; mo.m.meth_mode = 1; mo.p_best = 1; mo.p_second = 0; ba::aln_meth_opt_finish(&mo);
    o.meth = &mo; o.meth_ref = &mr; o.known_snvs = &sites; o.ks_windows = &windows;
    for (bool paired : {false, true}) {
        ba::aln_out_t *out = ba::aln_out_open(sam.c_str(), 0, 0, "", 1); REQUIRE(out != nullptr);
        REQUIRE((paired ? ba::aln_run_pe_meth(&o, bwt, fq.c_str(), fq.c_str(), out) : ba::aln_run_se_meth(&o, bwt, fq.c_str(), out)) == 0);
        REQUIRE(ba::aln_out_close(out) == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == (paired ? 2 : 1));
        for (size_t end = 0; end < rec.size(); ++end) {
            const auto &r = rec[end]; INFO(slurp(sam));
            if (end == 0) { // CT end has an exact retained ALT hit; GA mate has no such hit.
                CHECK((std::stoi(r[1]) & 4) == 0); CHECK(r[2] == "c1"); CHECK(r[5] == "25M");
                const int pos = std::stoi(r[3]);
                CHECK(pos >= 31); CHECK(pos <= 731); CHECK((pos - 31) % 100 == 0);
                CHECK(tag(r, "XV:Z:").find("c1:" + std::to_string(pos + 10) + ":") != std::string::npos);
            } else CHECK((std::stoi(r[1]) & 4) != 0);
            CHECK(r[4] == "0"); CHECK(tag(r, "X0:i:").empty());
            CHECK(tag(r, "X1:i:").empty()); CHECK(tag(r, "XA:Z:").empty());
        }
    }
    ba::ks_windows_free(&windows); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: single-end twins tied elsewhere are not same-locus votes"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_twin_tie"}; const std::string dir = tmp.path();
    uint32_t state = 961; const std::string a = aln_test::lcg_dna(state, 500);
    std::string b = a; b[210] = other(a[210], 'C');
    const std::string prefix = tmp.unique_file(), fq = dir + "/r.fq", sam = dir + "/out.sam";
    REQUIRE(aln_test::write_test_fasta(prefix, {{"c1", a}, {"c2", b}}));
    build_meth_index(prefix);
    const auto vcf = write_vcf(dir + "/s.vcf", {row("c1", 211, a[210], std::string(1, b[210]))});
    for (bool meth : {false, true}) {
        std::string read = a.substr(200, 35); if (meth) for (char &c : read) if (c == 'C') c = 'T';
        FILE *fp = fopen(fq.c_str(), "w"); REQUIRE(fp != nullptr); fprintf(fp, "@r\n%s\n+\n%s\n", read.c_str(), std::string(35, 'I').c_str()); REQUIRE(fclose(fp) == 0);
        std::vector<std::string> args = {"--known-snvs", vcf, "-f", sam}; if (meth) args.push_back("--meth"); args.push_back(prefix); args.push_back(fq);
        bwa_tests::StderrCapture capture; REQUIRE(run(args) == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
        INFO(slurp(sam)); CHECK(tag(rec[0], "XV:Z:").find(",R,0,2,0,0") != std::string::npos);
    }
}

TEST_CASE("aln_known_snvs: artificial cross-window matches cannot hide a valid placement"
          * doctest::test_suite("unit/aln_known_snvs")) {
    bwa_tests::TempDir tmp{"ks_junction"}; const std::string dir = tmp.path();
    uint32_t state = 893; const std::string read = aln_test::lcg_dna(state, 30);
    std::vector<std::pair<std::string, std::string>> contigs;
    for (int i = 0; i < 3; ++i) contigs.push_back({"c" + std::to_string(i + 1), aln_test::lcg_dna(state, 700)});
    // Windows centred at200 end at361; the concatenation is read[0:15]+read[15:30].
    contigs[0].second.replace(346, 15, read.substr(0, 15));
    contigs[1].second.replace(40, 15, read.substr(15));
    contigs[2].second.replace(200, 30, read);
    for (int p : {3, 10, 19}) contigs[2].second[200 + p] = other(read[p]);
    const std::string prefix = tmp.unique_file(), fq = dir + "/r.fq", sam = dir + "/out.sam";
    REQUIRE(aln_test::write_test_fasta(prefix, contigs)); REQUIRE(bwa_idx_build(prefix.c_str(), prefix.c_str(), 0, 3) == 0);
    FILE *fp = fopen(fq.c_str(), "w"); REQUIRE(fp != nullptr); fprintf(fp, "@r\n%s\n+\n%s\n", read.c_str(), std::string(30, 'I').c_str()); REQUIRE(fclose(fp) == 0);
    std::vector<std::string> rows = {row("c3", 211, contigs[2].second[210], std::string(1, read[10]))};
    std::string want;
    for (bool joined : {false, true}) {
        if (joined) for (int j = 0; j < 2; ++j) rows.push_back(row(contigs[j].first.c_str(), 201, contigs[j].second[200], std::string(1, other(contigs[j].second[200]))));
        const auto vcf = write_vcf(dir + "/s.vcf", rows);
        bwa_tests::StderrCapture capture;
        REQUIRE(run({"--known-snvs", vcf, "-n", "2", "-o", "0", "-l", "1024", "-f", sam, prefix, fq}) == 0);
        const auto rec = records(slurp(sam)); REQUIRE(rec.size() == 1);
        CHECK(rec[0][2] == "c3"); CHECK(rec[0][3] == "201");
        if (!joined) want = body(slurp(sam)); else CHECK(body(slurp(sam)) == want);
    }
}

// ---- the window reference built in memory ----------------------------------------------------

#include "../../src/aln/aln_known_snvs.h"
#include "../../src/aln/aln_meth.h"
#include "../../src/meth_ref.h"

namespace {

struct KsWinFixture {
    bwa_tests::TempDir tmp_dir{"aln_ks_winref_unit"};
    std::string dir = tmp_dir.path(), ref, fa;
    bntseq_t *bns = nullptr;
    uint8_t *pac = nullptr;
    std::vector<bwa_aln::ks_window_t> win;

    explicit KsWinFixture(const std::vector<std::vector<int64_t>> &sites = {{5, 200, 395}, {2, 450, 897}},
                          const std::string &first_contig = std::string())
    {
        // Basenames from the TempDir's unique leaf: load_index first attaches any index staged in
        // shared memory under the same basename, so a fixed name could load another index.
        const std::string leaf = dir.substr(dir.rfind('/'));
        ref = dir + leaf + ".fa";
        uint32_t st = 7;
        const std::string generated = aln_test::lcg_dna(st, 400), s2 = aln_test::lcg_dna(st, 900);
        const std::string s1 = first_contig.empty() ? generated : first_contig;
        FILE *fp = fopen(ref.c_str(), "w");
        REQUIRE(fp != nullptr);
        fprintf(fp, ">chrA\n%s\n>chrB\n%s\n", s1.c_str(), s2.c_str());
        REQUIRE(fclose(fp) == 0);
        REQUIRE(bwa_idx_build(ref.c_str(), ref.c_str(), 0, 3) == 0);
        REQUIRE(meth_orig_ref_load(ref.c_str(), &bns, &pac, 1) == 0);
        for (int rid = 0; rid < 2; ++rid)
            for (int64_t p : sites[rid]) {
                const int64_t beg = std::max<int64_t>(0, p - KS_WINDOW_HALF);
                const int64_t end = std::min<int64_t>(bns->anns[rid].len, p + KS_WINDOW_HALF + 1);
                const uint8_t refc = (pac[(bns->anns[rid].offset + p) >> 2] >> ((~(bns->anns[rid].offset + p) & 3) << 1)) & 3;
                win.push_back({rid, beg, (int32_t)(end - beg), p, (uint8_t)((refc + 1) & 3)});
            }
        fa = dir + leaf + ".windows.fa";
        fp = fopen(fa.c_str(), "w");
        REQUIRE(fp != nullptr);
        for (size_t i = 0; i < win.size(); ++i) {
            const auto &w = win[i];
            std::string seq((size_t)w.len, 'N');
            for (int32_t j = 0; j < w.len; ++j) {
                const int64_t k = bns->anns[w.rid].offset + w.beg + j;
                seq[(size_t)j] = "ACGT"[(pac[k >> 2] >> ((~k & 3) << 1)) & 3];
            }
            seq[(size_t)(w.site_pos - w.beg)] = "ACGT"[w.alt];
            fprintf(fp, ">w%zu\n%s\n", i, seq.c_str());
        }
        REQUIRE(fclose(fp) == 0);
    }
    ~KsWinFixture() { meth_orig_ref_free(&bns, &pac); }
};

void expect_bns_equal(const bntseq_t *a, const bntseq_t *b, bool check_fp_pac = true)
{
    REQUIRE(a->l_pac == b->l_pac);
    REQUIRE(a->n_seqs == b->n_seqs);
    CHECK(a->seed == b->seed);
    CHECK(a->n_holes == b->n_holes);
    CHECK((a->ambs == nullptr) == (b->ambs == nullptr));
    if (check_fp_pac) CHECK(a->fp_pac == b->fp_pac); // a file-loaded seed index keeps its .pac open
    CHECK((a->pos2rid_bucket == nullptr) == (b->pos2rid_bucket == nullptr));
    if (a->pos2rid_bucket && b->pos2rid_bucket) {
        const int64_t nb = (a->l_pac >> BNS_POS2RID_SHIFT) + 2;
        for (int64_t i = 0; i < nb; ++i) CHECK(a->pos2rid_bucket[i] == b->pos2rid_bucket[i]);
    }
    for (int i = 0; i < a->n_seqs; ++i) {
        CHECK(std::string(a->anns[i].name) == b->anns[i].name);
        CHECK(std::string(a->anns[i].anno) == b->anns[i].anno);
        CHECK(a->anns[i].offset == b->anns[i].offset);
        CHECK(a->anns[i].len == b->anns[i].len);
        CHECK(a->anns[i].n_ambs == b->anns[i].n_ambs);
        CHECK(a->anns[i].gi == b->anns[i].gi);
        CHECK(a->anns[i].is_alt == b->anns[i].is_alt);
    }
}

} // namespace

TEST_CASE("aln_known_snvs: CpG same-start candidates retain a legal two-gap ALT witness"
          * doctest::test_suite("unit/aln_known_snvs"))
{
    // U=50M ends before the site. Its last T/C is free only in the physical ALT window.
    // G=40M2D10M covers the site, costs O+E=1, and is hidden from original-index discovery by
    // its two gap differences plus the G/A site mismatch. A whole-ALT genome is NOT an oracle:
    // it would also grant U the conversion at an ALT that U does not cover.
    namespace ba = bwa_aln;
    bwa_tests::StderrCapture quiet;
    const std::string prefix = "ACGTTAGCATGACCTGATCGTACGATCAGTGCATGACTAG";
    const std::string read = prefix + "GCGTGTGCGT";
    const std::string locus = prefix + "GCGCGTGCGCACG";
    REQUIRE(prefix.size() == 40); REQUIRE(read.size() == 50); REQUIRE(locus.size() == 53);
    const std::vector<uint32_t> witness = {40u << 4, 2u << 4 | 2u, 10u << 4};
    auto count_witness = [&](const std::string &target) {
        int q = 0, t = 0, mm = 0, conversions = 0, opens = 0, extensions = 0;
        for (const uint32_t item : witness) {
            const int op = item & 15, n = item >> 4;
            if (op == 0) {
                for (int k = 0; k < n; ++k, ++q, ++t) {
                    REQUIRE(q < (int)read.size()); REQUIRE(t < (int)target.size());
                    if (read[q] == target[t]) continue;
                    // Independent literal OT/CpG rule, not the producer's matrix or accounting.
                    if (read[q] == 'T' && target[t] == 'C' && t + 1 < (int)target.size() && target[t + 1] == 'G')
                        ++conversions;
                    else ++mm;
                }
            } else {
                REQUIRE(op == 2);
                ++opens; extensions += n - 1; t += n;
            }
        }
        CHECK(q == 50); CHECK(t == 52);
        return std::make_tuple(mm, opens, extensions, conversions, 3 * mm + opens);
    };
    std::string alt_locus = locus;
    REQUIRE(alt_locus[50] == 'A'); alt_locus[50] = 'G';
    CHECK(read[48] == 'G'); CHECK(alt_locus[50] == read[48]);
    CHECK(read[45] == 'T'); CHECK(alt_locus.substr(47, 2) == "CG");
    CHECK(read[49] == 'T'); CHECK(alt_locus.substr(51, 2) == "CG");
    CHECK(count_witness(locus) == std::make_tuple(1, 1, 1, 2, 4)); // three differences: over -n 2
    CHECK(count_witness(alt_locus) == std::make_tuple(0, 1, 1, 2, 1)); // legal two-gap row

    KsWinFixture f({{}, {}}, std::string(100, 'N') + locus + std::string(100, 'N'));
    build_meth_index(f.ref);
    FMI_search fmi((f.ref + ".meth").c_str());
    fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, f.ref.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t sites; ba::ks_windows_t windows;
    const auto vcf = write_vcf(f.dir + "/s.vcf", {row("chrA", 151, 'A', "G")});
    REQUIRE(ba::ks_load(vcf.c_str(), mr.bns, mr.pac, &sites) == 0);
    REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
    mr.known_snvs = &sites;
    auto *gap = ba::gap_init_opt();
    gap->fnr = -1; gap->seed_len = 1024; gap->max_diff = 2;
    gap->s_gapo = 1; gap->s_gape = 0; gap->max_gapo = 1;
    gap->indel_end_skip = 5; gap->mode |= BWA_MODE_NONSTOP; gap->max_top2 = INT_MAX;
    REQUIRE((gap->mode & BWA_MODE_GAPE) != 0);
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1; mo.m.meth_chem = METH_CHEM_TAPS;
    mo.m.meth_scoring = MEM_METH_SCORING_GENOMIC; mo.m.meth_context = METH_CTX_CPG;
    mo.m.meth_mapq = MEM_METH_MAPQ_SCORING;
    ba::aln_meth_opt_finish(&mo);
    const auto fq = write_fq(f.dir + "/r.fq", {{"r", read}});
    auto fresh_read = [&]() {
        auto *input = ba::bwa_seq_open(fq.c_str());
        REQUIRE(input != nullptr);
        int n = 0;
        auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
        CHECK(ba::bwa_seq_close(input) == 0);
        REQUIRE(n == 1);
        return reads;
    };
    auto *reads = fresh_read();
    ba::aln_meth_read_t source;
    ba::aln_meth_search_batch(windows.bwt, windows.mref, &mo, 1, reads, gap, 1, 1, 0, 1, 1000, nullptr, &source);
    ba::bwa_free_read_seq(1, reads);
    REQUIRE(source.flags == 0); REQUIRE(source.horizon == INT64_MAX);
    ba::aln_meth_extra_t extra;
    ba::ks_meth_candidates(&windows, mr.bns, source, &extra);
    auto main_search = [&](const ba::aln_meth_extra_t &candidates) {
        auto *input = fresh_read();
        ba::aln_meth_read_t result;
        ba::aln_meth_search_batch(bwt, &mr, &mo, 1, input, gap, 1, 1, 0, 1, 1000, nullptr, &result, &candidates);
        ba::bwa_free_read_seq(1, input);
        return result;
    };
    ba::aln_meth_extra_t enriched = extra;
    enriched.rows.push_back({0, 0, 1, 100, 152, witness});
    const auto control = main_search(enriched);
    auto check_winner = [&](const ba::aln_meth_read_t &result) {
        CHECK(result.flags == 0); CHECK(result.audit == 0);
        REQUIRE(result.main >= 0);
        CHECK(result.c1 == 1); CHECK(result.c2 == 0);
        REQUIRE(result.hits.size() == 1);
        const auto &h = result.hits[result.main];
        CHECK(h.rid == 0); CHECK(h.pos == 100); CHECK(h.hyp == 1); CHECK(h.strand == 0);
        CHECK(h.span == 52); CHECK(h.cost == 1); CHECK(h.alt == 1);
        CHECK(h.n_mm == 0); CHECK(h.n_gapo == 1); CHECK(h.n_gape == 1);
        CHECK(h.n_mirror == 0); CHECK(h.n_conv == 2);
        const auto *cig = ba::aln_meth_hit_cigar(result, h);
        CHECK(std::vector<uint32_t>(cig, cig + h.n_cig) == witness);
    };
    check_winner(control); // positive control: the independently checked G is accepted genomically
    check_winner(main_search(extra)); // the actual source must not lose that legal winner
    free(gap); ba::ks_windows_free(&windows); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_known_snvs: synthetic CpG window edges retain genomic context across cache reuse"
          * doctest::test_suite("unit/aln_known_snvs"))
{
    namespace ba = bwa_aln;
    bwa_tests::StderrCapture quiet;
    for (bool left : {false, true}) for (int control = 0; control < 4; ++control) {
        CAPTURE(left); CAPTURE(control);
        // The site is 200; its right window edge is 360, with the CpG partner at 361.
        // Reverse-complementing makes the corresponding left-edge G depend on a preceding C.
        std::string genome(400, 'A');
        genome[360] = control == 3 ? 'N' : 'C';
        genome[361] = control == 1 ? 'N' : 'G';
        if (control == 2) genome.resize(361); // a real contig end has no partner
        if (left) genome = revcomp(genome);
        const int site = left ? (int)genome.size() - 1 - 200 : 200;
        KsWinFixture f({{}, {}}, genome);
        ba::ks_sites_t sites;
        sites.by_contig.resize(f.bns->n_seqs);
        sites.by_contig[0].push_back({site, (uint8_t)(left ? 3 : 0), (uint8_t)(left ? 0 : 3)});
        sites.n_sites = 1;
        ba::aln_meth_opt_t mo;
        mo.m.meth_mode = 1; mo.m.meth_context = METH_CTX_CPG;
        mo.m.meth_scoring = MEM_METH_SCORING_GENOMIC;
        ba::aln_meth_opt_finish(&mo);
        const auto cache = f.dir + "/edge.cache";
        for (int load = 0; load < (control == 0 ? 3 : 2); ++load) {
            CAPTURE(load);
            // Change only the base OUTSIDE the indexed text. The same cached FM arrays are
            // valid, but their freshly reconstructed scoring reference must use the new flank.
            if (load == 2) {
                const int64_t flank = left ? (int64_t)genome.size() - 1 - 361 : 361;
                const int shift = (int)((~flank & 3) << 1);
                f.pac[flank >> 2] &= (uint8_t)~(3u << shift); // A, not a CpG partner
            }
            ba::ks_windows_t windows;
            REQUIRE(ba::ks_windows_build(&sites, f.bns, f.pac, 1, 1, &windows, cache.c_str()) == 0);
            REQUIRE(windows.win.size() == 1);
            CHECK(windows.from_cache == (load != 0));
            const auto &ann = windows.bns->anns[0];
            CHECK(ann.len == 321);
            const int64_t rb = ann.offset + (left ? 0 : ann.len - 1);
            std::vector<uint8_t> target;
            ba::aln_meth_fetch_window(*windows.mref, mo, rb, 1, 0, target);
            REQUIRE(target.size() == 1);
            const bool cpg = control == 0 && load != 2;
            const int expected = control == 3 ? METH_N : left ? (cpg ? METH_G6 : METH_G)
                                                                            : (cpg ? METH_C5 : METH_C);
            CHECK((int)target[0] == expected);
            const int8_t *mat = left ? mo.mat7_ob : mo.mat7_ot;
            const int query = left ? METH_A : METH_T;
            // bwa_fill_scmat fixes every ambiguous-base cell at -1, independently of the
            // ordinary mismatch reward -3; meth_fill_mats preserves that row in both hypotheses.
            const int expected_reward = control == 3 ? -1 : cpg ? 1 : -3;
            CHECK((int)mat[target[0] * METH_M + query] == expected_reward);
            ba::ks_windows_free(&windows);
        }
    }
}

TEST_CASE("aln_known_snvs: fitting CpG edge rows survive the generator horizon and genomic seed"
          * doctest::test_suite("unit/aln_known_snvs"))
{
    namespace ba = bwa_aln;
    bwa_tests::StderrCapture quiet;
    bool reverse = false;
    SUBCASE("right OT forward edge") {}
    SUBCASE("left OB reverse edge") { reverse = true; }
    {
        CAPTURE(reverse);
        bwa_tests::TempDir tmp{"ks_cpg_edge_horizon"};
        uint32_t state = 20261205;
        std::string read = aln_test::lcg_dna(state, 159);
        read[0] = 'G'; read[40] = 'G'; read[100] = 'A'; read[158] = 'T';
        read[78] = 'A'; read[79] = 'G'; // distinct from CC: no equivalent shifted deletion
        const std::string exact = read.substr(0, 79) + "CC" + read.substr(79);
        std::string winner = exact, loser = exact;
        winner[40] = 'A';
        loser[0] = 'A'; loser[102] = 'T'; loser[160] = 'C';
        std::string c1 = std::string(200, 'N') + winner + std::string(200, 'N');
        std::string c2 = std::string(200, 'N') + loser + "G" + std::string(200, 'N');
        const int site1 = reverse ? (int)c1.size() - 1 - 240 : 240;
        const int site2 = reverse ? (int)c2.size() - 1 - 200 : 200;
        const int start1 = reverse ? (int)c1.size() - 361 : 200;
        const int start2 = reverse ? (int)c2.size() - 361 : 200;
        if (reverse) { c1 = revcomp(c1); c2 = revcomp(c2); }
        const std::string fa = tmp.unique_file();
        REQUIRE(aln_test::write_test_fasta(fa, {{"c1", c1}, {"c2", c2}}));
        build_meth_index(fa);
        FMI_search fmi((fa + ".meth").c_str());
        fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false);
        ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
        ba::aln_meth_ref_t mr;
        REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
        ba::ks_sites_t sites; ba::ks_windows_t windows;
        const char ref = reverse ? 'T' : 'A', alt = reverse ? 'C' : 'G';
        const auto vcf = write_vcf(tmp.file("s.vcf"), {row("c1", site1 + 1, ref, std::string(1, alt)),
                                                       row("c2", site2 + 1, ref, std::string(1, alt))});
        REQUIRE(ba::ks_load(vcf.c_str(), mr.bns, mr.pac, &sites) == 0);
        REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
        mr.known_snvs = &sites;
        auto *gap = ba::gap_init_opt();
        gap->fnr = -1; gap->max_diff = 3; gap->seed_len = 32; gap->max_seed_diff = 0;
        // Exactly the production -o 1 -e 1 state: extensions do not consume -n, but a
        // two-base deletion is possible. Unlike -e 0 (ignored by the CLI), this is reachable.
        gap->max_gapo = 1; gap->max_gape = 1; gap->mode &= ~BWA_MODE_GAPE;
        gap->indel_end_skip = 5; gap->max_top2 = INT_MAX;
        REQUIRE(ba::ks_fits_window(read.size(), gap)); // 159 + one extension == 160
        REQUIRE(gap->s_mm == 3); REQUIRE(gap->s_gapo == 11); REQUIRE(gap->s_gape == 4);
        ba::aln_meth_opt_t mo;
        mo.m.meth_mode = 1; mo.m.meth_chem = METH_CHEM_TAPS;
        mo.m.meth_scoring = MEM_METH_SCORING_GENOMIC; mo.m.meth_context = METH_CTX_CPG;
        mo.m.meth_mapq = MEM_METH_MAPQ_SCORING;
        ba::aln_meth_opt_finish(&mo);
        const int hyp = reverse ? 0 : 1, strand = reverse ? 1 : 0;
        const std::string query = reverse ? revcomp(read) : read;
        const std::vector<uint32_t> path = reverse
            ? std::vector<uint32_t>{80u << 4, 2u << 4 | 2u, 79u << 4}
            : std::vector<uint32_t>{79u << 4, 2u << 4 | 2u, 80u << 4};
        std::string alt_winner = winner, alt_loser = loser;
        alt_winner[40] = 'G'; alt_loser[0] = 'G';
        if (reverse) { winner = revcomp(winner); loser = revcomp(loser);
                       alt_winner = revcomp(alt_winner); alt_loser = revcomp(alt_loser); }
        // Independent literal accounting, including the off-span genomic CpG partner and
        // the converted seed. No labels, matrices, seed_pos or producer counts are an oracle.
        auto count = [&](const std::string &target, bool genomic_flank) {
            int q = 0, t = 0, mm = 0, conv = 0, opens = 0, extensions = 0, seed_mm = 0, seed_gaps = 0;
            auto seed = [&](int p) { return reverse ? p >= 128 : p < 31; };
            auto converted = [&](char b) { return b == (hyp ? 'C' : 'G') ? (hyp ? 'T' : 'A') : b; };
            for (uint32_t item : path) {
                const int op = item & 15, n = item >> 4;
                if (op == 2) {
                    ++opens; extensions += n - 1; seed_gaps += seed(q); t += n;
                    continue;
                }
                REQUIRE(op == 0);
                for (int k = 0; k < n; ++k, ++q, ++t) {
                    const char prev = t ? target[t - 1] : genomic_flank && reverse ? 'C' : 'N';
                    const char next = t + 1 < (int)target.size() ? target[t + 1]
                                                                          : genomic_flank && !reverse ? 'G' : 'N';
                    const bool converts = hyp ? target[t] == 'C' && query[q] == 'T' && next == 'G'
                                              : target[t] == 'G' && query[q] == 'A' && prev == 'C';
                    if (query[q] != target[t]) { if (converts) ++conv; else ++mm; }
                    if (seed(q)) seed_mm += converted(query[q]) != converted(target[t]);
                }
            }
            CHECK(q == 159); CHECK(t == 161);
            return std::make_tuple(mm, opens, extensions, conv, 3 * mm + 11 * opens + 4 * extensions,
                                   seed_mm, seed_gaps);
        };
        CHECK(count(alt_winner, false) == std::make_tuple(0, 1, 1, 0, 15, 0, 0));
        CHECK(count(alt_loser, true) == std::make_tuple(1, 1, 1, 1, 18, 0, 0));
        CHECK(count(alt_loser, false) == std::make_tuple(2, 1, 1, 0, 21, 0, 0));
        CHECK(count(loser, true) == std::make_tuple(2, 1, 1, 1, 21, 1, 0));
        // Both paths have one gap difference under -e 1. The true competitor has two
        // differences, exactly the best's +1 ceiling, and its site is the seed's only mismatch.
        REQUIRE(windows.win.size() == 2);
        const auto &w = windows.win[1];
        CHECK((reverse ? start2 : start2 + 161) == (reverse ? w.beg : w.beg + w.len));
        CHECK(site2 >= start2); CHECK(site2 < start2 + 161);
        const auto fq = write_fq(tmp.file("r.fq"), {{"r", read}});
        auto fresh_read = [&]() {
            auto *input = ba::bwa_seq_open(fq.c_str()); REQUIRE(input != nullptr);
            int n = 0;
            auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
            CHECK(ba::bwa_seq_close(input) == 0); REQUIRE(n == 1);
            return reads;
        };
        auto *reads = fresh_read();
        ba::aln_meth_read_t source;
        ba::aln_meth_search_batch(windows.bwt, windows.mref, &mo, 1, reads, gap, 1, 1, 0, 1, 1000, nullptr, &source);
        ba::bwa_free_read_seq(1, reads);
        ba::aln_meth_extra_t extra;
        ba::ks_meth_candidates(&windows, mr.bns, source, &extra);
        CHECK(source.flags == 0); CHECK(extra.horizon == 19); // completeness strictly through B+M=18
        auto main_search = [&](const ba::aln_meth_extra_t &candidates) {
            auto *input = fresh_read(); ba::aln_meth_read_t result;
            ba::aln_meth_search_batch(bwt, &mr, &mo, 1, input, gap, 1, 1, 0, 1, 1000, nullptr, &result, &candidates);
            ba::bwa_free_read_seq(1, input);
            return result;
        };
        auto check_result = [&](const ba::aln_meth_read_t &result, const std::string &source_kind) {
            CAPTURE(source_kind);
            CHECK(result.flags == 0); CHECK(result.audit == 0);
            CHECK(result.c1 == 1); CHECK(result.c2 == 1);
            REQUIRE(result.hits.size() == 2);
            REQUIRE(result.main >= 0); REQUIRE((size_t)result.main < result.hits.size());
            const auto &primary = result.hits[result.main];
            CHECK(primary.rid == 0); CHECK(primary.hyp == (unsigned)hyp); CHECK(primary.strand == (unsigned)strand);
            CHECK(primary.pos == (uint64_t)(mr.bns->anns[0].offset + start1));
            CHECK(primary.span == 161); CHECK(primary.cost == 15);
            CHECK(primary.n_mm == 0); CHECK(primary.n_conv == 0); CHECK(primary.n_mirror == 0);
            CHECK(primary.n_gapo == 1); CHECK(primary.n_gape == 1); CHECK(primary.alt == 1);
            const auto *primary_cigar = ba::aln_meth_hit_cigar(result, primary);
            CHECK(std::vector<uint32_t>(primary_cigar, primary_cigar + primary.n_cig) == path);
            const ba::aln_meth_hit_t *competitor = nullptr;
            for (const auto &h : result.hits) if (h.rid == 1) competitor = &h;
            REQUIRE(competitor != nullptr);
            CHECK(competitor->hyp == (unsigned)hyp); CHECK(competitor->strand == (unsigned)strand);
            CHECK(competitor->pos == (uint64_t)(mr.bns->anns[1].offset + start2));
            CHECK(competitor->span == 161); CHECK(competitor->cost == 18);
            CHECK(competitor->n_mm == 1); CHECK(competitor->n_conv == 1); CHECK(competitor->n_mirror == 0);
            CHECK(competitor->n_gapo == 1); CHECK(competitor->n_gape == 1); CHECK(competitor->alt == 1);
            const auto *competitor_cigar = ba::aln_meth_hit_cigar(result, *competitor);
            CHECK(std::vector<uint32_t>(competitor_cigar, competitor_cigar + competitor->n_cig) == path);
        };
        ba::aln_meth_extra_t enriched = extra;
        const int64_t rb = mr.bns->anns[1].offset + start2;
        enriched.rows.push_back({1, strand, hyp, rb, rb + 161, path});
        check_result(main_search(enriched), "injected positive control");
        check_result(main_search(extra), "actual generator");
        free(gap); ba::ks_windows_free(&windows); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
    }
}

TEST_CASE("aln_known_snvs: window reference equals the indexed windows.fa"
          * doctest::test_suite("unit/aln_known_snvs"))
{
    KsWinFixture f;
    REQUIRE(bwa_idx_build(f.fa.c_str(), f.fa.c_str(), 0, 3) == 0);
    bntseq_t *want_bns = nullptr;
    uint8_t *want_pac = nullptr;
    REQUIRE(meth_orig_ref_load(f.fa.c_str(), &want_bns, &want_pac, 1) == 0);
    bntseq_t *bns = nullptr;
    uint8_t *pac = nullptr;
    bwa_aln::ks_windows_ref(f.win, f.bns, f.pac, &bns, &pac);
    expect_bns_equal(want_bns, bns);
    CHECK(bns->n_holes == 0);
    CHECK(memcmp(want_pac, pac, (size_t)(want_bns->l_pac / 4 + 1)) == 0);
    bns_destroy(bns);
    free(pac);
    meth_orig_ref_free(&want_bns, &want_pac);
}

TEST_CASE("aln_known_snvs: --meth window conversion equals index --meth"
          * doctest::test_suite("unit/aln_known_snvs"))
{
    KsWinFixture f;
    std::string a0 = "index", a1 = "--meth", a2 = f.fa;
    char *argv[] = {&a0[0], &a1[0], &a2[0], nullptr};
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optind = 1;
    optreset = 1;
#else
    optind = 0;
#endif
    REQUIRE(bwa_index(3, argv) == 0);
    bntseq_t *want_bns = nullptr;
    uint8_t *want_pac = nullptr;
    REQUIRE(meth_orig_ref_load((f.fa + ".meth").c_str(), &want_bns, &want_pac, 1) == 0);
    bntseq_t *wbns = nullptr, *cbns = nullptr;
    uint8_t *wpac = nullptr, *cpac = nullptr;
    bwa_aln::ks_windows_ref(f.win, f.bns, f.pac, &wbns, &wpac);
    bwa_aln::ks_windows_meth_convert(wbns, wpac, &cbns, &cpac);
    expect_bns_equal(want_bns, cbns);
    CHECK(memcmp(want_pac, cpac, (size_t)(want_bns->l_pac / 4 + 1)) == 0);

    bwa_aln::aln_meth_ref_t ok;
    CHECK(bwa_aln::aln_meth_ref_adopt(&ok, wbns, wpac, cbns) == 0);
    bwa_aln::aln_meth_ref_free(&ok);

    bntseq_t *wbns2 = nullptr, *cbns2 = nullptr;
    uint8_t *wpac2 = nullptr, *cpac2 = nullptr;
    bwa_aln::ks_windows_ref(f.win, f.bns, f.pac, &wbns2, &wpac2);
    bwa_aln::ks_windows_meth_convert(wbns2, wpac2, &cbns2, &cpac2);
    cbns2->anns[3].name[1] = 'X';
    bwa_tests::StderrCapture cap;
    bwa_aln::aln_meth_ref_t bad;
    CHECK(bwa_aln::aln_meth_ref_adopt(&bad, wbns2, wpac2, cbns2) == -1);
    CHECK(bad.bns == nullptr);

    bns_destroy(cbns); free(cpac);
    bns_destroy(cbns2); free(cpac2);
    meth_orig_ref_free(&want_bns, &want_pac);
}

#include "../../src/FMI_search.h"
#include "../../src/aln/aln_bwt.h"

namespace {

// Today's file build path (frozen as the oracle): windows.fa -> bwa_idx_build, or `index --meth`
// then the converted index loaded without its pac and the original windows loaded from the file.
struct FileBuilt {
    FMI_search *fmi = nullptr;
    bwa_aln::aln_meth_ref_t mref;
    ~FileBuilt()
    {
        if (mref.bns) bwa_aln::aln_meth_ref_free(&mref);
        delete fmi;
    }
};

void file_build(const KsWinFixture &f, bool meth, int n_threads, FileBuilt *out)
{
    if (meth) {
        std::string a0 = "index", a1 = "--meth", a2 = f.fa;
        char *argv[] = {&a0[0], &a1[0], &a2[0], nullptr};
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
        optind = 1;
        optreset = 1;
#else
        optind = 0;
#endif
        REQUIRE(bwa_index(3, argv) == 0);
        out->fmi = new FMI_search((f.fa + ".meth").c_str());
        out->fmi->load_index(false, n_threads, /*build_seed_jump=*/false);
        REQUIRE(bwa_aln::aln_meth_ref_load(&out->mref, f.fa.c_str(), out->fmi->idx->bns, n_threads) == 0);
    } else {
        REQUIRE(bwa_idx_build(f.fa.c_str(), f.fa.c_str(), 0, 3) == 0);
        out->fmi = new FMI_search(f.fa.c_str());
        out->fmi->load_index(true, n_threads, /*build_seed_jump=*/false);
    }
}

void expect_fmi_equal(FMI_search *a, FMI_search *b, bool pac)
{
    CHECK(a->reference_seq_len == b->reference_seq_len);
    CHECK(a->sentinel_index == b->sentinel_index);
    CHECK(a->sa_compx == b->sa_compx);
    CHECK(a->sa_compx_mask == b->sa_compx_mask);
    CHECK(memcmp(a->count_data(), b->count_data(), 5 * sizeof(int64_t)) == 0);
    REQUIRE(a->cp_occ_size_bytes() == b->cp_occ_size_bytes());
    CHECK(memcmp(a->cp_occ_data(), b->cp_occ_data(), (size_t)a->cp_occ_size_bytes()) == 0);
    REQUIRE(a->sa_hi_size_bytes() == b->sa_hi_size_bytes());
    CHECK(memcmp(a->sa_hi_data(), b->sa_hi_data(), (size_t)a->sa_hi_size_bytes()) == 0);
    REQUIRE(a->sa_ls_word_size_bytes() == b->sa_ls_word_size_bytes());
    CHECK(memcmp(a->sa_ls_word_data(), b->sa_ls_word_data(), (size_t)a->sa_ls_word_size_bytes()) == 0);
    expect_bns_equal(a->idx->bns, b->idx->bns, pac);
    if (pac) {
        REQUIRE(a->idx->pac != nullptr);
        REQUIRE(b->idx->pac != nullptr);
        CHECK(memcmp(a->idx->pac, b->idx->pac, (size_t)(a->idx->bns->l_pac / 4 + 1)) == 0);
    } else {
        CHECK(a->idx->pac == nullptr);
        CHECK(b->idx->pac == nullptr);
    }
}

} // namespace

TEST_CASE("aln_known_snvs: in-memory window index equals the file-built one"
          * doctest::test_suite("unit/aln_known_snvs"))
{
    struct layout_t { const char *name; std::vector<std::vector<int64_t>> site_pos; };
    const std::vector<layout_t> cases = {{"three sites on each of two contigs", {{5, 200, 395}, {2, 450, 897}}},
                                         {"one site on the second contig", {{}, {300}}}};
    for (const auto &c : cases)
        for (bool meth : {false, true})
            for (int nt : {1, 8}) {
                const std::string name = std::string(c.name) + (meth ? " / --meth" : " / plain") + " / " +
                    std::to_string(nt) + (nt == 1 ? " thread" : " threads");
                SUBCASE(name.c_str()) {
                    KsWinFixture f(c.site_pos);
                    bwa_aln::ks_sites_t sites;
                    sites.by_contig.assign(f.bns->n_seqs, {});
                    for (const auto &w : f.win) {
                        const int64_t k = f.bns->anns[w.rid].offset + w.site_pos;
                        const uint8_t refc = (f.pac[k >> 2] >> ((~k & 3) << 1)) & 3;
                        sites.by_contig[w.rid].push_back({w.site_pos, refc, w.alt});
                        ++sites.n_sites;
                    }
                    FileBuilt want;
                    file_build(f, meth, nt, &want);

                    bwa_aln::ks_windows_t got;
                    REQUIRE(bwa_aln::ks_windows_build(&sites, f.bns, f.pac, nt, meth ? 1 : 0, &got) == 0);
                    REQUIRE(got.win.size() == f.win.size());
                    for (size_t i = 0; i < f.win.size(); ++i) {
                        CHECK(got.win[i].rid == f.win[i].rid);
                        CHECK(got.win[i].beg == f.win[i].beg);
                        CHECK(got.win[i].len == f.win[i].len);
                        CHECK(got.win[i].site_pos == f.win[i].site_pos);
                        CHECK(got.win[i].alt == f.win[i].alt);
                    }
                    expect_fmi_equal(got.fmi, want.fmi, !meth);
                    bwa_aln::bwt_t *bw = bwa_aln::bwt_from_fmi(want.fmi);
                    CHECK(got.bwt->primary == bw->primary);
                    CHECK(got.bwt->seq_len == bw->seq_len);
                    bwa_aln::bwt_destroy(bw);
                    if (meth) {
                        REQUIRE(got.mref != nullptr);
                        REQUIRE(got.bns == got.mref->bns);
                        expect_bns_equal(want.mref.bns, got.mref->bns);
                        CHECK(memcmp(want.mref.pac, got.mref->pac, (size_t)(want.mref.bns->l_pac / 4 + 1)) == 0);
                    } else {
                        CHECK(got.mref == nullptr);
                        CHECK(got.bns == got.fmi->idx->bns);
                        expect_bns_equal(want.fmi->idx->bns, got.bns);
                    }
                    bwa_aln::ks_windows_free(&got);
                }
            }
}

TEST_CASE("aln_known_snvs: incomplete ALT-window discovery cannot claim unique methylation hits"
          * doctest::test_suite("unit/aln_known_snvs"))
{
    bwa_tests::TempDir tmp("ks_meth_incomplete");
    const std::string prefix = tmp.path() + "/" + tmp.path().substr(tmp.path().rfind('/') + 1) + ".fa";
    const std::string read = "ACAGACAGACAGACAGACAGACAGAC";
    uint32_t state = 777;
    std::vector<std::pair<std::string, std::string>> contigs;
    std::vector<std::string> sites;
    for (int i = 0; i < 9; ++i) {
        std::string seq = aln_test::lcg_dna(state, 380);
        std::string center = read;
        if (i > 0 && i < 8) std::replace(center.begin(), center.end(), 'C', 'T');
        if (i == 8) center[12] = 'G';
        seq.replace(177, read.size(), center);
        const std::string name = "decoy" + std::to_string(i);
        contigs.push_back({name, seq});
        if (i > 0 && i < 8)
            for (int j = 40; j < 340; ++j) {
                if (j >= 177 && j < 177 + (int)read.size()) continue;
                for (char alt : std::string("ACGT"))
                    if (alt != seq[j]) sites.push_back(row(name.c_str(), j + 1, seq[j], std::string(1, alt)));
            }
        if (i == 0) sites.push_back(row(name.c_str(), 179, seq[178], "T"));
        if (i == 8) sites.push_back(row(name.c_str(), 190, seq[189], std::string(1, read[12])));
    }
    FILE *fp = fopen(prefix.c_str(), "w");
    REQUIRE(fp != nullptr);
    for (const auto &c : contigs) fprintf(fp, ">%s\n%s\n", c.first.c_str(), c.second.c_str());
    REQUIRE(fclose(fp) == 0);
    std::vector<std::string> args = {"index", "--meth", prefix};
    std::vector<char *> argv;
    for (auto &a : args) argv.push_back(&a[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    const std::string vcf = tmp.path() + "/sites.vcf";
    fp = fopen(vcf.c_str(), "w");
    REQUIRE(fp != nullptr);
    fprintf(fp, "##fileformat=VCFv4.2\n");
    for (const auto &c : contigs) fprintf(fp, "##contig=<ID=%s,length=380>\n", c.first.c_str());
    fprintf(fp, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    for (const auto &s : sites) fprintf(fp, "%s\n", s.c_str());
    REQUIRE(fclose(fp) == 0);
    const auto fq = write_fq(tmp.path() + "/reads.fq", {{"one", read}, {"duplicate", read}});
    const auto mate = write_fq(tmp.path() + "/mate.fq", {{"one", revcomp(read)}, {"duplicate", revcomp(read)}});
    for (bool paired : {false, true}) {
        const auto out = tmp.path() + (paired ? "/pe.sam" : "/se.sam");
        std::vector<std::string> a = {"--meth", "-n", "0", "-o", "0", "-t", "1", "--known-snvs", vcf, "-f", out, prefix, fq};
        if (paired) a.push_back(mate);
        REQUIRE(run(a) == 0);
        const auto rec = records(slurp(out));
        REQUIRE(rec.size() == (paired ? 4 : 2));
        for (size_t i = 0; i < rec.size(); ++i) {
            const auto &r = rec[i];
            REQUIRE(r.size() >= 11);
            CHECK(r[0] == (i < (paired ? 2u : 1u) ? "one" : "duplicate"));
            CHECK(r[1] == (paired ? (i % 2 == 0 ? "97" : "145") : "0"));
            CHECK(r[4] == "0");
            CHECK(r[5] == "26M");
            CHECK(r[2] == "decoy0");
            CHECK(r[3] == "178");
            CHECK(r[9] == read);
            CHECK(r[10] == std::string(read.size(), 'I'));
            CHECK(r[6] == (paired ? "=" : "*"));
            CHECK(r[7] == (paired ? "178" : "0"));
            CHECK(r[8] == (paired ? (i % 2 == 0 ? "26" : "-26") : "0"));
            CHECK(tag(r, "NM:i:") == "NM:i:0");
            CHECK(tag(r, "MD:Z:") == "MD:Z:26");
            CHECK(tag(r, "XT:A:") == "XT:A:R");
            CHECK(tag(r, "XV:Z:") == "XV:Z:decoy0:179:C>T,R,0,0,NA,NA");
            for (const auto &tag : r) {
                CHECK(tag.compare(0, 5, "X0:i:") != 0);
                CHECK(tag.compare(0, 5, "X1:i:") != 0);
                CHECK(tag.compare(0, 5, "XA:Z:") != 0);
            }
        }
    }
}

TEST_CASE("aln_known_snvs: an ALT-window candidate carries its hit's search path, terminal gaps included"
          * doctest::test_suite("unit/aln_known_snvs")) {
    namespace ba = bwa_aln;
    // One 100-base window at genome position 1000 (offset 0 of contig 0), its site at 1050; the
    // window index's contig 0 is that window.
    bntann1_t wann = {}; wann.len = 100;
    bntseq_t wbns = {}; wbns.n_seqs = 1; wbns.anns = &wann; wbns.l_pac = 100;
    bntann1_t ann = {}; ann.len = 5000;
    bntseq_t bns = {}; bns.n_seqs = 1; bns.anns = &ann; bns.l_pac = 5000;
    ba::ks_windows_t w;
    w.win.push_back({0, 1000, 100, 1050, 0});
    w.bns = &wbns;
    auto M = [](uint32_t l) { return l << 4; };
    auto I = [](uint32_t l) { return l << 4 | 1; };
    auto D = [](uint32_t l) { return l << 4 | 2; };
    auto S = [](uint32_t l) { return l << 4 | 4; };
    // A hit as the window search stores it: display CIGAR at window offset off, with the path's
    // gap counts (terminal gaps included).
    auto one = [&](std::vector<uint32_t> display, int64_t off, int span, int gapo, int gape) {
        ba::aln_meth_read_t r;
        ba::aln_meth_hit_t h = {};
        h.rid = 0; h.pos = (bwtint_t)off; h.span = span; h.n_gapo = (uint8_t)gapo; h.n_gape = (uint8_t)gape;
        h.n_cig = (uint32_t)display.size();
        if (display.size() == 1) h.cig = display[0];
        else { h.cig = 0; r.cig = display; }
        r.hits.push_back(h);
        ba::aln_meth_extra_t out;
        ba::ks_meth_candidates(&w, &bns, r, &out);
        REQUIRE(out.rows.size() == 1);
        return out.rows[0];
    };
    SUBCASE("a soft-clipped terminal insertion is the path's insertion") {
        const auto c = one({M(39), S(1)}, 20, 39, 1, 0);
        CHECK(c.cig == std::vector<uint32_t>{M(39), I(1)});
        CHECK(c.rb == 1020); CHECK(c.re == 1059);
    }
    SUBCASE("a dropped leading deletion is restored before the display alignment") {
        const auto c = one({M(40)}, 20, 40, 1, 1);
        CHECK(c.cig == std::vector<uint32_t>{D(2), M(40)});
        CHECK(c.rb == 1018); CHECK(c.re == 1060);
    }
    SUBCASE("at the window's start, a dropped deletion is restored after it") {
        const auto c = one({M(60)}, 0, 60, 1, 0);
        CHECK(c.cig == std::vector<uint32_t>{M(60), D(1)});
        CHECK(c.rb == 1000); CHECK(c.re == 1061);
    }
    SUBCASE("deletions dropped from both ends are restored at both") {
        const auto c = one({M(10), I(1), M(29)}, 20, 39, 3, 2);
        CHECK(c.cig == std::vector<uint32_t>{D(3), M(10), I(1), M(29), D(1)});
        CHECK(c.rb == 1017); CHECK(c.re == 1060);
    }
    SUBCASE("a display alignment without lost gaps is the path") {
        const auto c = one({M(20), D(2), M(20)}, 20, 42, 1, 1);
        CHECK(c.cig == std::vector<uint32_t>{M(20), D(2), M(20)});
        CHECK(c.rb == 1020); CHECK(c.re == 1062);
    }
    SUBCASE("gap counts the display cannot hold give no path (the window DP refines it)") {
        const auto c = one({M(20), D(2), M(20)}, 20, 42, 0, 0);
        CHECK(c.cig.empty());
        CHECK(c.rb == 1020); CHECK(c.re == 1062);
    }
}

TEST_CASE("aln_known_snvs: --known-snvs-cache reads back the same index and rebuilds a stale or damaged one"
          * doctest::test_suite("unit/aln_known_snvs"))
{
    for (bool meth : {false, true}) {
        CAPTURE(meth);
        KsWinFixture f;
        auto sites_of = [&](size_t n_win) {
            bwa_aln::ks_sites_t sites;
            sites.by_contig.assign(f.bns->n_seqs, {});
            for (size_t i = 0; i < n_win; ++i) {
                const auto &w = f.win[i];
                const int64_t k = f.bns->anns[w.rid].offset + w.site_pos;
                const uint8_t refc = (f.pac[k >> 2] >> ((~k & 3) << 1)) & 3;
                sites.by_contig[w.rid].push_back({w.site_pos, refc, w.alt});
                ++sites.n_sites;
            }
            return sites;
        };
        const bwa_aln::ks_sites_t all = sites_of(f.win.size()), fewer = sites_of(f.win.size() - 1);
        const int m = meth ? 1 : 0;
        bwa_aln::ks_windows_t want, want_fewer;
        REQUIRE(bwa_aln::ks_windows_build(&all, f.bns, f.pac, 2, m, &want) == 0);
        REQUIRE(bwa_aln::ks_windows_build(&fewer, f.bns, f.pac, 2, m, &want_fewer) == 0);
        CHECK_FALSE(want.from_cache);
        const std::string cache = f.dir + "/ks.cache";
        auto build = [&](const bwa_aln::ks_sites_t &s, const bwa_aln::ks_windows_t &oracle, const std::string &path,
                         bool expect_loaded) {
            bwa_aln::ks_windows_t got;
            REQUIRE(bwa_aln::ks_windows_build(&s, f.bns, f.pac, 2, m, &got, path.c_str()) == 0);
            CHECK(got.from_cache == expect_loaded);
            expect_fmi_equal(got.fmi, oracle.fmi, !meth);
            CHECK(got.bwt->primary == oracle.bwt->primary);
            CHECK(got.bwt->seq_len == oracle.bwt->seq_len);
            bwa_aln::ks_windows_free(&got);
        };
        build(all, want, cache, false); // no file yet: built and written
        REQUIRE(access(cache.c_str(), R_OK) == 0);
        build(all, want, cache, true);  // read back
        build(fewer, want_fewer, cache, false); // stale: other sites
        build(fewer, want_fewer, cache, true);
        build(all, want, cache, false);
        { // a damaged payload byte
            FILE *fp = fopen(cache.c_str(), "r+b");
            REQUIRE(fp != nullptr);
            REQUIRE(fseek(fp, 200, SEEK_SET) == 0);
            const int c = fgetc(fp);
            REQUIRE(fseek(fp, 200, SEEK_SET) == 0);
            fputc(c ^ 0x10, fp);
            REQUIRE(fclose(fp) == 0);
        }
        build(all, want, cache, false);
        build(all, want, cache, true);
        REQUIRE(truncate(cache.c_str(), 300) == 0); // a truncated file
        build(all, want, cache, false);
        build(all, want, cache, true);
        { // not an index at all
            FILE *fp = fopen(cache.c_str(), "wb");
            REQUIRE(fp != nullptr);
            fputs("not an index\n", fp);
            REQUIRE(fclose(fp) == 0);
        }
        build(all, want, cache, false);
        build(all, want, cache, true);
        { // a rewrite keeps the mode of the file it replaces, not a new file's (0644 under umask 022)
            const mode_t mask = umask(022);
            REQUIRE(chmod(cache.c_str(), 0600) == 0);
            build(fewer, want_fewer, cache, false);
            struct stat st;
            REQUIRE(stat(cache.c_str(), &st) == 0);
            CHECK((st.st_mode & 07777) == 0600);
            umask(mask);
        }
        build(all, want, f.dir + "/no/such/dir/ks.cache", false); // an unwritable path: a warning only
        bwa_aln::ks_windows_free(&want);
        bwa_aln::ks_windows_free(&want_fewer);
    }
}

TEST_CASE("aln_known_snvs: --known-snvs-cache ignores a FIFO without waiting or replacing it"
          * doctest::test_suite("unit/aln_known_snvs"))
{
    const char *child_env = "BWA_TEST_KS_FIFO_CHILD";
    if (!getenv(child_env)) {
        bwa_tests::TempDir tmp{"ks_fifo_child"};
        const std::string err = tmp.path() + "/stderr";
        const std::string executable = doctest::getContextOptions()->binary_name.c_str();
        REQUIRE(setenv(child_env, "1", 1) == 0);
        // Exec avoids inheriting worker TLS; the alarm bounds a blocking cache open.
        const int status = bwa_tests::run_in_child([&] {
            alarm(20);
            execl(executable.c_str(), executable.c_str(),
                  "--test-case=aln_known_snvs: --known-snvs-cache ignores a FIFO without waiting or replacing it",
                  "--no-colors", (char *)nullptr);
            _exit(127);
        }, err.c_str());
        REQUIRE(unsetenv(child_env) == 0);
        INFO(slurp(err));
        INFO("FIFO child signal: ", WIFSIGNALED(status) ? WTERMSIG(status) : 0);
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == 0);
        return;
    }
    for (bool meth : {false, true}) {
        CAPTURE(meth);
        KsWinFixture f;
        const auto &w = f.win.front();
        const int64_t k = f.bns->anns[w.rid].offset + w.site_pos;
        const uint8_t refc = (f.pac[k >> 2] >> ((~k & 3) << 1)) & 3;
        bwa_aln::ks_sites_t sites;
        sites.by_contig.assign(f.bns->n_seqs, {});
        sites.by_contig[w.rid].push_back({w.site_pos, refc, w.alt});
        sites.n_sites = 1;
        bwa_aln::ks_windows_t want, got;
        REQUIRE(bwa_aln::ks_windows_build(&sites, f.bns, f.pac, 1, meth, &want) == 0);
        const std::string fifo = f.dir + "/cache.fifo";
        REQUIRE(mkfifo(fifo.c_str(), 0600) == 0);
        struct stat before, after;
        REQUIRE(lstat(fifo.c_str(), &before) == 0);
        REQUIRE(bwa_aln::ks_windows_build(&sites, f.bns, f.pac, 1, meth, &got, fifo.c_str()) == 0);
        CHECK_FALSE(got.from_cache);
        expect_fmi_equal(got.fmi, want.fmi, !meth);
        REQUIRE(lstat(fifo.c_str(), &after) == 0);
        CHECK(S_ISFIFO(after.st_mode));
        CHECK(after.st_dev == before.st_dev);
        CHECK(after.st_ino == before.st_ino);
        bwa_aln::ks_windows_free(&got);
        bwa_aln::ks_windows_free(&want);
    }
}
