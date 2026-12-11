// `bwa-mem3 aln --known-snvs`: the search's cuts against an oracle. Each case builds a small
// reference with planted loci and known sites, and compares the read's record (placement, MAPQ,
// X0, X1 and XA) with the same aligner run without --known-snvs on the reference with the read's
// ALT allele substituted. For a locus that needs at most one ALT credited, the two must agree,
// whichever search (main or ALT window) proposes the locus and in whichever order.

#include "doctest/doctest.h"

#include "aln_test_ref.h"
#include "../framework/stderr_capture.h"
#include "../framework/temp_dir.h"
#include "../../src/aln/aln_main.h"
#include "../../src/aln/aln_known_snvs.h"
#include "../../src/aln/bwtgap.h"
#include "../../src/bwa.h"

#include <getopt.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

int bwa_index(int argc, char *argv[]); // src/bwtindex.cpp, the `index` command

namespace {

// A random sequence without C: under --meth (read 1, C->T) such a read converts to itself, so its
// costs are the same with and without --meth.
std::string no_c(uint32_t &st, int n)
{
    std::string s = aln_test::lcg_dna(st, n);
    for (char &c : s)
        if (c == 'C') c = "AGT"[(st = st * 1103515245u + 12345u) >> 16 & 1 ? 1 : 0];
    return s;
}

// A reference base that is a mismatch for read base b, with and without --meth: not b and not C
// (a read T over a reference C is a conversion under --meth).
char mm_base(char b) { return b == 'A' ? 'G' : b == 'G' ? 'T' : 'A'; }

// The read with a mismatch planted at each of `at` (read positions).
std::string with_mm(std::string s, const std::vector<int> &at)
{
    for (int i : at) s[i] = mm_base(s[i]);
    return s;
}

struct site_t {
    int pos;           // 0-based on c1
    char ref;          // the reference base
    std::string alts;  // comma-separated, as in the VCF
    char oracle;       // the base the oracle reference holds there (ref: unchanged)
};

/* One case: c1 (the reference), its sites, and the reads. Builds the reference and the oracle
 * reference (c1 with each site's `oracle` base in place), each with a plain and a --meth index. */
struct KsCase {
    bwa_tests::TempDir tmp{"aln_ks_cuts_unit"};
    std::string dir = tmp.path(), ref, oracle, vcf, fq, fq2; // fq2: read 2, for a paired case
    size_t n_reads = 0; // reads r0, r1, ... in order

    KsCase(const std::string &c1, const std::vector<site_t> &sites, const std::vector<std::string> &reads)
    {
        std::string alt = c1;
        for (const site_t &s : sites) {
            REQUIRE(c1[s.pos] == s.ref);
            alt[s.pos] = s.oracle;
        }
        ref = build(tmp.unique_file(".ref.fa"), c1);
        oracle = build(tmp.unique_file(".oracle.fa"), alt);
        vcf = dir + "/sites.vcf";
        FILE *fp = fopen(vcf.c_str(), "w");
        REQUIRE(fp != nullptr);
        fprintf(fp, "##fileformat=VCFv4.2\n##contig=<ID=c1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        std::vector<site_t> sorted = sites;
        std::sort(sorted.begin(), sorted.end(), [](const site_t &a, const site_t &b) { return a.pos < b.pos; });
        for (const site_t &s : sorted) fprintf(fp, "c1\t%d\t.\t%c\t%s\t.\tPASS\t.\n", s.pos + 1, s.ref, s.alts.c_str());
        REQUIRE(fclose(fp) == 0);
        fq = dir + "/r.fq";
        n_reads = reads.size();
        fp = fopen(fq.c_str(), "w");
        REQUIRE(fp != nullptr);
        for (size_t i = 0; i < reads.size(); ++i)
            fprintf(fp, "@r%zu\n%s\n+\n%s\n", i, reads[i].c_str(), std::string(reads[i].size(), 'I').c_str());
        REQUIRE(fclose(fp) == 0);
    }

    // Makes the case paired: mates[i] is read 2 of reads[i].
    void pair_with(const std::vector<std::string> &mates)
    {
        fq2 = dir + "/r2.fq";
        FILE *fp = fopen(fq2.c_str(), "w");
        REQUIRE(fp != nullptr);
        for (size_t i = 0; i < mates.size(); ++i)
            fprintf(fp, "@r%zu\n%s\n+\n%s\n", i, mates[i].c_str(), std::string(mates[i].size(), 'I').c_str());
        REQUIRE(fclose(fp) == 0);
    }

    static std::string build(const std::string &fa, const std::string &c1)
    {
        FILE *fp = fopen(fa.c_str(), "w");
        REQUIRE(fp != nullptr);
        fprintf(fp, ">c1\n");
        for (size_t i = 0; i < c1.size(); i += 60) fprintf(fp, "%s\n", c1.substr(i, 60).c_str());
        REQUIRE(fclose(fp) == 0);
        bwa_tests::StderrCapture quiet;
        REQUIRE(bwa_idx_build(fa.c_str(), fa.c_str(), 0, 3) == 0);
        std::vector<std::string> a = {"index", "--meth", "--force", fa};
        std::vector<char *> argv;
        for (std::string &s : a) argv.push_back(&s[0]);
        argv.push_back(nullptr);
        // BSD getopt resets with optreset; glibc needs optind = 0 for a full reset (a stale parse
        // from an earlier aln call in this process would otherwise leak into this one).
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
        optind = 1;
        optreset = 1;
#else
        optind = 0;
#endif
        REQUIRE(bwa_index((int)a.size(), argv.data()) == 0);
        return fa;
    }

    // aln with `args` on `reference` (the case's reads); the records' fields, header lines skipped
    std::vector<std::vector<std::string>> run(std::vector<std::string> args, const std::string &reference,
                                              const std::string &tag) const
    {
        const std::string out = dir + "/" + tag + ".sam";
        std::vector<std::string> a = {"aln", "-f", out};
        a.insert(a.end(), args.begin(), args.end());
        a.push_back(reference);
        a.push_back(fq);
        if (!fq2.empty()) a.push_back(fq2);
        std::vector<char *> argv;
        for (std::string &s : a) argv.push_back(&s[0]);
        argv.push_back(nullptr);
        bwa_tests::StderrCapture quiet;
        const int rc = main_aln((int)a.size(), argv.data());
        CAPTURE(quiet.text());
        REQUIRE(rc == 0);
        std::vector<std::vector<std::string>> recs;
        FILE *fp = fopen(out.c_str(), "r");
        REQUIRE(fp != nullptr);
        std::string line;
        for (int c; (c = fgetc(fp)) != EOF;) {
            if (c != '\n') { line += (char)c; continue; }
            if (!line.empty() && line[0] != '@') {
                std::vector<std::string> f;
                size_t a0 = 0;
                for (size_t b; (b = line.find('\t', a0)) != std::string::npos; a0 = b + 1) f.push_back(line.substr(a0, b - a0));
                f.push_back(line.substr(a0));
                recs.push_back(f);
            }
            line.clear();
        }
        fclose(fp);
        return recs;
    }
};

std::string tag(const std::vector<std::string> &r, const std::string &key) // e.g. "X1:i"
{
    for (size_t i = 11; i < r.size(); ++i)
        if (r[i].compare(0, key.size() + 1, key + ":") == 0) return r[i].substr(key.size() + 1);
    return "-";
}

// What the cases compare: strand and mapped flags, contig, position, CIGAR, MAPQ, X0, X1 and the
// XA alternatives (without their NM) as a set.
std::string summary(const std::vector<std::string> &r)
{
    std::string xa = tag(r, "XA:Z");
    std::vector<std::string> alts;
    for (size_t a = 0, b; xa != "-" && a < xa.size(); a = b + 1) {
        b = xa.find(';', a);
        if (b == std::string::npos) b = xa.size();
        // contig, strand and position, CIGAR; not NM, which counts the site's ALT as an edit
        // against the reference but not against the oracle
        if (b > a) alts.push_back(xa.substr(a, xa.rfind(',', b - 1) - a));
    }
    std::sort(alts.begin(), alts.end());
    std::string s = std::to_string(std::stoi(r[1]) & 0x14) + " " + r[2] + ":" + r[3] + " " + r[5] + " MAPQ " + r[4] +
                    " X0 " + tag(r, "X0:i") + " X1 " + tag(r, "X1:i") + " XA";
    for (const std::string &a : alts) s += " " + a;
    return s;
}

// The reads' summaries under --known-snvs on the case's reference, and the oracle's (no
// --known-snvs, the oracle reference), with `opts` (plus --meth when meth).
void check_against_oracle(const KsCase &k, bool meth, std::vector<std::string> opts, const std::vector<std::string> &want)
{
    if (meth) opts.insert(opts.begin(), "--meth");
    std::vector<std::string> ks_opts = opts;
    ks_opts.push_back("--known-snvs");
    ks_opts.push_back(k.vcf);
    const auto got = k.run(ks_opts, k.ref, meth ? "ks.meth" : "ks");
    const auto oracle = k.run(opts, k.oracle, meth ? "oracle.meth" : "oracle");
    REQUIRE(got.size() == oracle.size());
    REQUIRE(got.size() == want.size());
    for (size_t i = 0; i < got.size(); ++i) {
        CAPTURE(i);
        CHECK(summary(got[i]) == summary(oracle[i]));
        CHECK(summary(got[i]) == want[i]);
    }
}

std::string pos1(int p) { return std::to_string(p + 1); }

/* The reviewer's case: a 100-base read R with no C, and three loci within -n 5:
 *  A: R with one deleted base (50M1D50M): cost 11, one difference
 *  B: R with four mismatches, one of them a known site whose ALT is R's base: cost 9 with the ALT
 *     (three differences), 12 without
 *  C: R with four mismatches, no site: cost 12, four differences
 * The best is B with the ALT (9, three differences), so stock's ceiling is 4 and A and C are both
 * retained: X0 1, X1 2, MAPQ 20, XA A and C. A search that takes its cuts from A (its own best)
 * sets the ceiling to 2 and never proposes C. copies_of_a: how many copies of A (31 > -R 30). */
struct Repro {
    std::string c1, read;
    int a = 6000, b = 1000, c = 3000, b_site = 0;
    char b_ref = 0;
    explicit Repro(int copies_of_a)
    {
        uint32_t st = 20261112;
        read = no_c(st, 100);
        c1 = aln_test::lcg_dna(st, 6000 + 400 * copies_of_a + 2000);
        // B: mismatches at 50, 60, 70, 80 (outside the 32-base seed); the site is at 60
        const std::string seg_b = with_mm(read, {50, 60, 70, 80});
        c1.replace(b, 100, seg_b);
        b_site = b + 60;
        b_ref = seg_b[60];
        c1.replace(c, 100, with_mm(read, {45, 55, 65, 75}));
        // A: one reference base after read base 49 that neither neighbour equals (no shifted copy)
        char extra = 'A';
        while (extra == read[49] || extra == read[50]) extra = extra == 'A' ? 'G' : 'T';
        const std::string seg_a = read.substr(0, 50) + extra + read.substr(50);
        for (int k = 0; k < copies_of_a; ++k) c1.replace(a + 400 * k, 101, seg_a);
    }
    site_t site() const { return {b_site, b_ref, std::string(1, read[60]), read[60]}; }
    std::string want(int copies_of_a) const
    {
        std::string s = "0 c1:" + pos1(b) + " 100M MAPQ " + (copies_of_a == 1 ? "20" : "8") + " X0 1 X1 " +
                        std::to_string(copies_of_a + 1) + " XA";
        if (copies_of_a == 1) s += " c1,+" + pos1(c) + ",100M c1,+" + pos1(a) + ",50M1D50M"; // as sorted
        return s;
    }
};

void repro_case(int copies_of_a, bool meth)
{
    const Repro r(copies_of_a);
    const KsCase k(r.c1, {r.site()}, {r.read});
    check_against_oracle(k, meth, {"-n", "5"}, {r.want(copies_of_a)});
}

/* The ALT-window search's own best, a gapped ALT row, must not set its ceiling:
 * G: R with a deleted base and, at a site, a mismatch whose ALT is R's base: 11 with the ALT (one
 *    difference), 14 without. It is the ALT-window search's best.
 * H: R with three mismatches, no site: 9, the read's best (ceiling 4, retained cost 12).
 * I: R with five mismatches, one at a site whose ALT is R's base: 12 with the ALT (four
 *    differences), 15 without. Only the ALT-window search can propose it, and only if it does not
 *    cut at its own best's ceiling (2). Under --meth the window search takes no such ceiling; in
 *    plain aln it takes it, and its ceiling below the merged one (4) runs it again: the one
 *    end-to-end case of a window search run again for its ceiling. */
void window_ceiling_case(bool meth)
{
    uint32_t st = 77;
    const std::string read = no_c(st, 100);
    std::string c1 = aln_test::lcg_dna(st, 12000);
    const int g = 1000, h = 4000, i = 7000;
    std::string seg_g = with_mm(read, {70});
    char extra = 'A';
    while (extra == read[49] || extra == read[50]) extra = extra == 'A' ? 'G' : 'T';
    seg_g = seg_g.substr(0, 50) + extra + seg_g.substr(50);
    c1.replace(g, 101, seg_g);
    c1.replace(h, 100, with_mm(read, {45, 60, 75}));
    const std::string seg_i = with_mm(read, {40, 50, 60, 70, 80});
    c1.replace(i, 100, seg_i);
    const int g_site = g + 71, i_site = i + 60; // seg_g's base 71 is read base 70
    const KsCase k(c1, {{g_site, seg_g[71], std::string(1, read[70]), read[70]},
                        {i_site, seg_i[60], std::string(1, read[60]), read[60]}}, {read});
    const std::string want = "0 c1:" + pos1(h) + " 100M MAPQ 20 X0 1 X1 2 XA c1,+" + pos1(g) +
                             ",50M1D50M c1,+" + pos1(i) + ",100M";
    check_against_oracle(k, meth, {"-n", "5"}, {want});
}

/* Overlapping ALT windows count one locus once toward -R:
 * P: R exactly, with 31 sites just before it, so each of their ALT windows holds P with the
 *    reference bases: 31 window rows at cost 0, all one locus.
 * Q: R with two mismatches, one at a site whose ALT is R's base: 3 with the ALT.
 * A window search that counts window rows stops at cost 0 on -R and never proposes Q. */
void window_overlap_case(bool meth)
{
    uint32_t st = 4242;
    const std::string read = no_c(st, 100);
    std::string c1 = aln_test::lcg_dna(st, 8000);
    const int p = 2000, q = 5000;
    c1.replace(p, 100, read);
    const std::string seg_q = with_mm(read, {50, 70});
    c1.replace(q, 100, seg_q);
    std::vector<site_t> sites;
    for (int s = p - 61; s < p; s += 2) sites.push_back({s, c1[s], std::string(1, mm_base(c1[s] == 'C' ? 'A' : c1[s])), c1[s]});
    REQUIRE(sites.size() == 31);
    sites.push_back({q + 50, seg_q[50], std::string(1, read[50]), read[50]});
    const KsCase k(c1, sites, {read});
    const std::string want = "0 c1:" + pos1(p) + " 100M MAPQ 23 X0 1 X1 1 XA c1,+" + pos1(q) + ",100M";
    check_against_oracle(k, meth, {"-n", "5"}, {want});
}

/* A read with no exact-stratum row (no probe row) runs its ALT-window search unbounded:
 * P: R with two mismatches, no site: 6, the read's best.
 * Q: R with four mismatches, one at a site whose ALT is R's base: 9 with the ALT (three
 *    differences), retained (9 = 6 + M, ceiling 3), and proposed only by the ALT-window search.
 * A finite seed for a read with no bound (a seed of M stops at 6) loses Q. */
void no_probe_row_case()
{
    uint32_t st = 1618;
    const std::string read = no_c(st, 100);
    std::string c1 = aln_test::lcg_dna(st, 9000);
    const int p = 2000, q = 6000;
    c1.replace(p, 100, with_mm(read, {45, 75}));
    const std::string seg_q = with_mm(read, {40, 50, 60, 80});
    c1.replace(q, 100, seg_q);
    const KsCase k(c1, {{q + 60, seg_q[60], std::string(1, read[60]), read[60]}}, {read});
    const std::string want = "0 c1:" + pos1(p) + " 100M MAPQ 23 X0 1 X1 1 XA c1,+" + pos1(q) + ",100M";
    check_against_oracle(k, true, {"-n", "5"}, {want});
}

/* A read whose own search stops on -R retains the rows it found and the ALT-window search's
 * candidates, so the window search must reach every row within B + M that a window holds:
 * A1, A2: two best loci for R (more than -R 1). The probe verifies one, at cost U: R exact (U = 0),
 *    or, with c_over_t, R with one C over a reference T (exact once converted; U = M on the
 *    original reference).
 * C: R with U / M + 1 mismatches (B + M), never at R's C. R carries the REF of a site under C, so C
 *    costs U + 2M in that site's ALT window.
 * R's search stops on -R at its best stratum, before C; only the window search proposes C, which it
 * delivers only when it reaches U + 2M: a seed of U, or U taken as the converted score (0), loses
 * it. */
struct RstopCase {
    std::string read, c1;
    int a1 = 1000, a2 = 4000, c = 8000, site = 8060;
};
RstopCase rstop_case(bool c_over_t)
{
    RstopCase r;
    uint32_t st = 2718;
    r.read = no_c(st, 100);
    r.c1 = aln_test::lcg_dna(st, 12000);
    std::string a = r.read;
    if (c_over_t) {
        r.read[30] = 'C';
        a[30] = 'T';
    }
    r.c1.replace(r.a1, 100, a);
    r.c1.replace(r.a2, 100, a);
    r.c1.replace(r.c, 100, c_over_t ? with_mm(r.read, {50, 70}) : with_mm(r.read, {30}));
    return r;
}
// The site under C: its REF is R's base there, its ALT a mismatch.
std::vector<site_t> rstop_sites(const RstopCase &r)
{
    const char ref = r.c1[r.site];
    return {{r.site, ref, std::string(1, mm_base(r.read[r.site - r.c])), ref}};
}

/* The paired form: R's mate lies 300 bases downstream of C, and pairing places R at C, a proper
 * pair with its mate. */
void rstop_pair_case()
{
    const RstopCase r = rstop_case(false);
    const int c = r.c;
    const std::string mate = aln_test::revcomp(r.c1.substr(c + 300, 100));
    KsCase k(r.c1, rstop_sites(r), {r.read});
    k.pair_with({mate});
    const auto got = k.run({"--meth", "-n", "5", "-R", "1", "--known-snvs", k.vcf}, k.ref, "pe");
    REQUIRE(got.size() == 2);
    const int f0 = std::stoi(got[0][1]), f1 = std::stoi(got[1][1]);
    // one record is read 1 and the other read 2, by their flags
    REQUIRE((f0 & 0xC0) != 0);
    REQUIRE((f0 & 0xC0) != 0xC0);
    REQUIRE((f0 & 0xC0) + (f1 & 0xC0) == 0xC0);
    const auto &r1 = (f0 & 0x40) ? got[0] : got[1];
    const auto &r2 = (f0 & 0x40) ? got[1] : got[0];
    CAPTURE(summary(r1));
    CAPTURE(summary(r2));
    const int g1 = std::stoi(r1[1]), g2 = std::stoi(r2[1]);
    // read 1 forward at C, read 2 reverse 300 bases downstream: a proper pair, each naming the other
    CHECK(r1[2] == "c1");
    CHECK(r1[3] == pos1(c));
    CHECK(r1[5] == "100M");
    CHECK((g1 & 0x10) == 0);
    CHECK(r2[2] == "c1");
    CHECK(r2[3] == pos1(c + 300));
    CHECK(r2[5] == "100M");
    CHECK((g2 & 0x10) != 0);
    for (const auto *r : {&r1, &r2}) CHECK((std::stoi((*r)[1]) & 0xF) == 0x3); // paired, proper, both mapped
    CHECK((g1 & 0x20) != 0);
    CHECK((g2 & 0x20) == 0);
    CHECK(r1[6] == "=");
    CHECK(r1[7] == r2[3]);
    CHECK(r2[6] == "=");
    CHECK(r2[7] == r1[3]);
}

} // namespace

TEST_SUITE_BEGIN("unit/aln_ks_cuts");

namespace {
// A record's loci, its primary and its XA alternatives, each as contig, strand and position, and
// CIGAR (no NM, as summary), sorted: which loci a tie reported, whichever is primary.
std::vector<std::string> loci(const std::vector<std::string> &r)
{
    std::vector<std::string> out;
    if (std::stoi(r[1]) & 4) return out;
    out.push_back(r[2] + "," + ((std::stoi(r[1]) & 16) ? "-" : "+") + r[3] + "," + r[5]);
    const std::string xa = tag(r, "XA:Z");
    for (size_t a = 0, b; xa != "-" && a < xa.size(); a = b + 1) {
        b = xa.find(';', a);
        if (b == std::string::npos) b = xa.size();
        if (b > a) out.push_back(xa.substr(a, xa.rfind(',', b - 1) - a));
    }
    std::sort(out.begin(), out.end());
    return out;
}

// "c1,+<1-based pos>,<CIGAR>": a locus as loci() lists it.
std::string locus(int pos0, const std::string &cigar) { return "c1,+" + std::to_string(pos0 + 1) + "," + cigar; }

// Every read's summary under --known-snvs equals the oracle's (no --known-snvs, ALT substituted).
// The oracle's own primary among equal-best loci is a draw, so a tie compares the locus sets
// (primary and XA together) instead of which one is primary. Each run must hold one record per
// read (two, read 1 and read 2, for a paired case), in order. In a paired case each record's mate
// bits must match its order, and when neither mate's primary is a draw (each unmapped or X0 1 in
// the oracle) its whole FLAG and mate fields (RNEXT, PNEXT, TLEN) must equal the oracle's. want_loci,
// when given (single end only), is each read's planted loci, which the oracle must report (so that
// two runs that both miss them cannot agree).
void same_as_oracle(const KsCase &k, std::vector<std::string> opts, const std::string &label,
                    const std::vector<std::vector<std::string>> &want_loci = {})
{
    auto ks_opts = opts;
    ks_opts.insert(ks_opts.end(), {"--known-snvs", k.vcf});
    const auto got = k.run(ks_opts, k.ref, label + ".ks");
    const auto oracle = k.run(opts, k.oracle, label + ".oracle");
    const size_t per = k.fq2.empty() ? 1 : 2; // records per read
    REQUIRE(got.size() == k.n_reads * per);
    REQUIRE(oracle.size() == k.n_reads * per);
    REQUIRE((want_loci.empty() || (per == 1 && want_loci.size() == k.n_reads)));
    for (size_t i = 0; i < got.size(); ++i) {
        CAPTURE(label); CAPTURE(i); CAPTURE(summary(got[i])); CAPTURE(summary(oracle[i]));
        CHECK(got[i][0] == "r" + std::to_string(i / per));
        CHECK(oracle[i][0] == "r" + std::to_string(i / per));
        if (per == 2) {
            // read 1 then read 2 of each pair, in both runs: the QNAMEs alone do not tell them apart
            const int mate = i % 2 == 0 ? 0x40 : 0x80;
            CHECK((std::stoi(got[i][1]) & 0xC1) == (0x1 | mate));
            CHECK((std::stoi(oracle[i][1]) & 0xC1) == (0x1 | mate));
            // A tie on either mate draws its primary, which moves the other record's mate fields and
            // can change the proper-pair bit; without one the pair's placement is fixed.
            auto drawn = [&](const std::vector<std::string> &r) {
                return (std::stoi(r[1]) & 4) == 0 && tag(r, "X0:i") != "1";
            };
            if (!drawn(oracle[i]) && !drawn(oracle[i ^ 1])) {
                CHECK(got[i][1] == oracle[i][1]);
                CHECK(got[i][6] == oracle[i][6]);
                CHECK(got[i][7] == oracle[i][7]);
                CHECK(got[i][8] == oracle[i][8]);
            }
        }
        if (!want_loci.empty()) {
            std::vector<std::string> want = want_loci[i];
            std::sort(want.begin(), want.end());
            CHECK(loci(oracle[i]) == want);
        }
        CHECK((std::stoi(got[i][1]) & 4) == (std::stoi(oracle[i][1]) & 4));
        CHECK(got[i][4] == oracle[i][4]);
        CHECK(tag(got[i], "X0:i") == tag(oracle[i], "X0:i"));
        CHECK(tag(got[i], "X1:i") == tag(oracle[i], "X1:i"));
        if (tag(oracle[i], "X0:i") == "1") CHECK(summary(got[i]) == summary(oracle[i]));
        else CHECK(loci(got[i]) == loci(oracle[i]));
    }
}

/* -R counts loci, not window rows, at a small -R: each of `copies` exact copies P of R has two sites
 * just before it, so two ALT windows hold it with the reference bases: two window rows at cost 0
 * per locus. Q: R with two mismatches, one at a site whose ALT is R's base: 3 with the ALT (one
 * difference). Under -R 1 the window search stops at cost 0 after the first locus's two rows and
 * never proposes Q, which only it holds at 3 (Q costs 6 on the reference, past the main search's
 * score cut). With one copy the merged best stratum is one locus, within -R 1, so Q is retained;
 * with two it is two loci, over -R 1, and only the best stratum is kept. The first window search's
 * rows miss their sites, so without the second search the read would be untouched. `paired` runs
 * the case paired end, with a mate 300 bases past the read's locus. */
void window_overlap_r1_case(int copies, bool paired = false)
{
    uint32_t st = 1357;
    const std::string read = no_c(st, 100);
    std::string c1 = aln_test::lcg_dna(st, 4000 * (copies + 1));
    std::vector<site_t> sites;
    std::vector<int> ps;
    for (int k = 0; k < copies; ++k) {
        const int p = 1000 + 4000 * k;
        ps.push_back(p);
        c1.replace(p, 100, read);
        for (int s : {p - 30, p - 20})
            sites.push_back({s, c1[s], std::string(1, mm_base(c1[s] == 'C' ? 'A' : c1[s])), c1[s]});
    }
    const int q = 1000 + 4000 * copies;
    const std::string seg_q = with_mm(read, {50, 70});
    c1.replace(q, 100, seg_q);
    sites.push_back({q + 50, seg_q[50], std::string(1, read[50]), read[50]});
    KsCase k(c1, sites, {read});
    if (paired) {
        k.pair_with({aln_test::revcomp(c1.substr(ps[0] + 300, 100))});
        same_as_oracle(k, {"-n", "5", "-R", "1"}, "r1pe");
        const auto got = k.run({"-n", "5", "-R", "1", "--known-snvs", k.vcf}, k.ref, "r1pe.check");
        REQUIRE(got.size() == 2);
        const auto &r1 = (std::stoi(got[0][1]) & 0x40) ? got[0] : got[1];
        CHECK(r1[3] == pos1(ps[0]));
        CHECK(tag(r1, "X1:i") == "1");
        CHECK(tag(r1, "XA:Z").find("c1,+" + pos1(q) + ",100M") != std::string::npos);
        return;
    }
    if (copies == 1) {
        const std::string want = "0 c1:" + pos1(ps[0]) + " 100M MAPQ 23 X0 1 X1 1 XA c1,+" + pos1(q) + ",100M";
        check_against_oracle(k, false, {"-n", "5", "-R", "1"}, {want});
        return;
    }
    same_as_oracle(k, {"-n", "5", "-R", "1"}, "r1x" + std::to_string(copies));
    const auto got = k.run({"-n", "5", "-R", "1", "--known-snvs", k.vcf}, k.ref, "r1x.check");
    REQUIRE(got.size() == 1);
    CHECK(tag(got[0], "X0:i") == std::to_string(copies));
    CHECK(tag(got[0], "X1:i") == "-"); // stock prints no X1 when X0 is over -R
    CHECK(tag(got[0], "XA:Z").find("," + pos1(q) + ",") == std::string::npos);
}
} // namespace

TEST_CASE("aln_ks_cuts: a site near reference Ns: window fill cannot hide an equal-cost competitor")
{
    // The ALT windows are cut from the packed reference, whose N runs hold arbitrary fill bases; the
    // main scorer counts an N as a mismatch. Each read has two Ns under it at P (cost 6 on the
    // reference, possibly 0 in its window if the fill happens to match) and a site needing its ALT,
    // plus a competitor Q with two plain mismatches (cost 6, no site). The oracle ties them.
    uint32_t st = 424242;
    std::string c1 = aln_test::lcg_dna(st, 48000);
    std::vector<std::string> reads;
    std::vector<site_t> sites;
    std::vector<std::vector<std::string>> planted;
    for (int v = 0; v < 16; ++v) {
        std::string read = no_c(st, 60);
        const int p = 1000 + v * 2800, q = p + 1400;
        std::string seg_p = with_mm(read, {40});
        seg_p[20] = seg_p[21] = 'N';
        c1.replace(p, 60, seg_p);
        c1.replace(q, 60, with_mm(read, {10, 50}));
        sites.push_back({p + 40, seg_p[40], std::string(1, read[40]), read[40]});
        reads.push_back(read);
        planted.push_back({locus(p, "60M"), locus(q, "60M")});
    }
    const KsCase k(c1, sites, reads);
    same_as_oracle(k, {"--meth", "-n", "3"}, "nfill", planted);
}

TEST_CASE("aln_ks_cuts: a long read with two gaps and a distant site matches the one-ALT oracle")
{
    // 150 bases (within the windows' reach), a site 140 bases in, an insertion and a 2-base
    // deletion (-o 2): three differences with the ALT credited, four on the reference.
    uint32_t st = 515151;
    const std::string read = no_c(st, 150);
    std::string c1 = aln_test::lcg_dna(st, 12000);
    const int p = 3000;
    std::string seg_p = read.substr(0, 50) + read.substr(51, 50) + "GA" + read.substr(101); // ins at 50, del after 100
    const int site_in_seg = 140 - 1 + 2;
    seg_p[site_in_seg] = mm_base(seg_p[site_in_seg]);
    c1.replace(p, seg_p.size(), seg_p);
    const KsCase k(c1, {{p + site_in_seg, seg_p[site_in_seg], std::string(1, read[140]), read[140]}}, {read});
    same_as_oracle(k, {"--meth", "-n", "6", "-o", "2", "-e", "2"}, "long", {{locus(p, "50M1I50M2D49M")}});
}

TEST_CASE("aln_ks_cuts: a terminal gap with a site matches the one-ALT oracle")
{
    // -i 0 lets a gap sit at the read's end; display turns a terminal insertion into a soft clip,
    // while the ALT-window candidate carries that display CIGAR. The locus starts the contig, so no
    // shifted ungapped path with a mismatch instead of the insertion exists.
    uint32_t st = 616161;
    const std::string read = no_c(st, 60);
    std::string c1 = aln_test::lcg_dna(st, 8000);
    const int p = 0;
    std::string seg_p = read.substr(1); // read base 0 is an insertion
    seg_p[30] = mm_base(seg_p[30]);
    c1.replace(p, seg_p.size(), seg_p);
    const KsCase k(c1, {{p + 30, seg_p[30], std::string(1, read[31]), read[31]}}, {read});
    same_as_oracle(k, {"--meth", "-n", "3", "-i", "0"}, "terminal", {{locus(p, "1S59M")}});
}

TEST_CASE("aln_ks_cuts: two sites' windows over one terminal-gap locus each refine it with their own ALT")
{
    // T starts the contig with read base 0 inserted (-i 0), so the ALT-window candidates for it carry
    // a display CIGAR that is not a search path and are refined by the window DP. Its two sites:
    // a (C>T at T's base 10, where the read has T: a conversion on the reference, a match with the
    // ALT, no mismatch either way) and b (at T's base 30, whose ALT is the read's base). T costs 11
    // with b's ALT and 14 on the reference. P (three mismatches, 9) is the read's best, so the main
    // search stops at 12 and never reaches T's reference path: only b's window finds T at 11. a's
    // window finds T at 14 too, over the same span, and must not stand in for b's.
    uint32_t st = 818181;
    std::string read = no_c(st, 60);
    std::string c1 = aln_test::lcg_dna(st, 8000);
    std::string seg_t = read.substr(1); // read base 0 is an insertion
    read[11] = 'T';
    seg_t[10] = 'C';
    seg_t[30] = mm_base(seg_t[30]);
    c1.replace(0, seg_t.size(), seg_t);
    const int p = 4000;
    c1.replace(p, 60, with_mm(read, {15, 35, 50}));
    const KsCase k(c1, {{10, 'C', "T", 'C'}, {30, seg_t[30], std::string(1, read[31]), read[31]}}, {read});
    same_as_oracle(k, {"--meth", "-n", "3", "-i", "0"}, "terminal2",
                   {{locus(p, "60M"), locus(0, "1S59M")}});
}

TEST_CASE("aln_ks_cuts: one ALT needed beside a second site in the same CpG matches the oracle")
{
    // Read CG over reference CA; the site at the A (A>G) makes the CpG the read needs; a second
    // site at the C (C>T) is not needed. Only one ALT is credited, so the contract applies.
    uint32_t st = 717171;
    std::string read = no_c(st, 80);
    read[40] = 'C'; read[41] = 'G';
    std::string c1 = aln_test::lcg_dna(st, 8000);
    const int p = 2500;
    std::string seg_p = read; seg_p[41] = 'A';
    c1.replace(p, 80, seg_p);
    const KsCase k(c1, {{p + 40, 'C', "T", 'C'}, {p + 41, 'A', "G", 'G'}}, {read});
    for (const std::string scoring : {"genomic", "neutral"})
        same_as_oracle(k, {"--meth=taps", "--meth-context", "cpg", "--meth-scoring", scoring, "-n", "3"}, "cpg2." + scoring,
                       {{locus(p, "80M")}});
}

TEST_CASE("aln_ks_cuts: --meth: the ALT-window search does not take a ceiling from its own gapped best")
{
    window_ceiling_case(true);
}

TEST_CASE("aln_ks_cuts: --meth: overlapping ALT windows count one locus once toward -R")
{
    window_overlap_case(true);
}

TEST_CASE("aln_ks_cuts: --meth: a cheaper ALT-window row loosens the ceiling the main search took from its own best")
{
    repro_case(1, true);
}

TEST_CASE("aln_ks_cuts: --meth: -R counts the final best, not the main search's own best stratum")
{
    // 31 copies of A: the main search's own best stratum holds 31 loci, more than -R 30, but the
    // read's best is B (one locus), so stock reports all 32 worse loci.
    repro_case(31, true);
}

TEST_CASE("aln_ks_cuts: a CpG allele preserves an eligible seed at equal whole-read cost")
{
    uint32_t st = 20261114;
    std::string read = no_c(st, 100); read[30] = 'T'; read[31] = 'A';
    std::string c1 = aln_test::lcg_dna(st, 5000);
    const int a = 2000;
    c1.replace(a, read.size(), read); c1[a + 30] = 'C';
    const KsCase k(c1, {{a + 31, 'A', "G", 'G'}}, {read});
    std::vector<std::string> opts = {"--meth=taps", "--meth-context", "cpg", "--meth-scoring", "genomic", "-n", "3", "-l", "32", "-k", "0"};
    auto ksopts = opts; ksopts.insert(ksopts.end(), {"--known-snvs", k.vcf});
    const auto got = k.run(ksopts, k.ref, "cpg.seed.ks");
    const auto oracle = k.run(opts, k.oracle, "cpg.seed.oracle");
    REQUIRE(got.size() == 1); REQUIRE(oracle.size() == 1);
    CAPTURE(summary(got[0])); CAPTURE(summary(oracle[0]));
    REQUIRE((std::stoi(oracle[0][1]) & 0x14) == 0);
    REQUIRE(oracle[0][2] == "c1");
    REQUIRE(oracle[0][3] == "2001");
    REQUIRE(oracle[0][5] == "100M");
    CHECK(summary(got[0]) == summary(oracle[0]));
}

TEST_CASE("aln_ks_cuts: --meth credits an ALT at one site and the reference at another")
{
    // M: R with four mismatches and two sites: at s1 the reference differs from R and the ALT is
    // R's base; at s2 the reference is R's base (the ALT is not). Crediting s1's ALT and keeping
    // s2's reference leaves four mismatches (cost 12, MAPQ 37 under -n 5); neither the reference
    // nor every ALT in place does (five mismatches, MAPQ 25).
    uint32_t st = 31337;
    const std::string read = no_c(st, 100);
    std::string c1 = aln_test::lcg_dna(st, 4000);
    const int m = 1500;
    const std::string seg = with_mm(read, {40, 50, 70, 80, 60});
    c1.replace(m, 100, seg);
    const int s1 = m + 60, s2 = m + 65;
    const KsCase k(c1, {{s1, seg[60], std::string(1, read[60]), read[60]},
                        {s2, seg[65], std::string(1, mm_base(seg[65])), seg[65]}}, {read});
    const std::string want = "0 c1:" + pos1(m) + " 100M MAPQ 37 X0 1 X1 0 XA";
    check_against_oracle(k, true, {"-n", "5"}, {want});
    // XV: neither site counts against the placement (each column matches one of its alleles)
    const auto got = k.run({"--meth", "-n", "5", "--known-snvs", k.vcf}, k.ref, "xv");
    REQUIRE(got.size() == 1);
    const std::string xv = tag(got[0], "XV:Z");
    CAPTURE(xv);
    CHECK(xv.find("c1:" + pos1(s1) + ":" + seg[60] + ">" + read[60] + ",A,4,") != std::string::npos);
    CHECK(xv.find("c1:" + pos1(s2) + ":" + seg[65] + ">" + mm_base(seg[65]) + ",R,4,") != std::string::npos);
}

TEST_CASE("aln_ks_cuts: --meth credits the second ALT of a multi-allelic site")
{
    // R carries the second ALT (in VCF order and in code order) of a two-ALT site, plus four
    // mismatches: five differences against the reference and against the first ALT, four with
    // the second ALT, which -n 4 allows (MAPQ 25: all of -n used).
    uint32_t st = 99;
    std::string read;
    int at = -1;
    while (at < 0) {
        read = no_c(st, 100);
        for (int q = 55; q < 66 && at < 0; ++q)
            if (read[q] == 'T') at = q;
    }
    std::string c1 = aln_test::lcg_dna(st, 4000);
    const int m = 1200;
    std::string seg = with_mm(read, {40, 48, 72, 80});
    seg[at] = 'A'; // the reference: A; the ALTs G and T (R's base)
    c1.replace(m, 100, seg);
    const KsCase k(c1, {{m + at, 'A', "G,T", 'T'}}, {read});
    const std::string want = "0 c1:" + pos1(m) + " 100M MAPQ 25 X0 1 X1 0 XA";
    check_against_oracle(k, true, {"-n", "4"}, {want});
}

TEST_CASE("aln_ks_cuts: plain aln: a cheaper ALT-window hit loosens the ceiling the main search took from its own best")
{
    repro_case(1, false);
}

TEST_CASE("aln_ks_cuts: plain aln: -R counts the final best, not the main search's own best stratum")
{
    repro_case(31, false);
}

TEST_CASE("aln_ks_cuts: plain aln: an ALT-window search whose own gapped best set a tight ceiling runs again")
{
    window_ceiling_case(false);
}

TEST_CASE("aln_ks_cuts: plain aln: with -e, gap extensions are not differences in the merged cuts")
{
    // -e 2 turns gap extensions out of the difference count (stock's ceiling counts n_mm + n_gapo).
    // W: R with a 2-base deletion and, at a site, a mismatch whose ALT is R's base: 15 with the ALT
    //    (one difference: the gap open), the read's best, so stock's ceiling is 2.
    // H: R with a 1-base deletion and two mismatches: 17, three differences: within B + M but over
    //    the ceiling, so the oracle does not retain it. Counting W's extension as a difference
    //    would raise the ceiling to 3 and keep H.
    uint32_t st = 31415;
    const std::string read = no_c(st, 100);
    std::string c1 = aln_test::lcg_dna(st, 9000);
    auto other = [&](std::initializer_list<char> no) {
        for (char b : {'A', 'G', 'T', 'C'})
            if (std::find(no.begin(), no.end(), b) == no.end()) return b;
        return 'A';
    };
    const char x = other({read[49], read[50]}), y = other({read[49], read[50], x});
    const int w = 2000, h = 6000;
    std::string seg_w = with_mm(read, {70});
    seg_w = seg_w.substr(0, 50) + x + y + seg_w.substr(50);
    c1.replace(w, seg_w.size(), seg_w);
    std::string seg_h = with_mm(read, {60, 80});
    seg_h = seg_h.substr(0, 50) + x + seg_h.substr(50);
    c1.replace(h, seg_h.size(), seg_h);
    const int w_site = w + 72; // seg_w's base 72 is read base 70
    const KsCase k(c1, {{w_site, seg_w[72], std::string(1, read[70]), read[70]}}, {read});
    const std::string want = "0 c1:" + pos1(w) + " 50M2D50M MAPQ 37 X0 1 X1 0 XA";
    check_against_oracle(k, false, {"-n", "5", "-e", "2"}, {want});
}

TEST_CASE("aln_ks_cuts: plain aln: overlapping ALT windows count one locus once toward -R")
{
    window_overlap_case(false);
}

TEST_CASE("aln_ks_cuts: plain aln: an ALT-window row across two windows does not cut the window search")
{
    // The window index holds the windows back to back, so a read can match across the end of one
    // window and the start of the next: a row that is in no window alone, so the merge drops it.
    // J: the last 50 bases of site A's window are R's first half with one mismatch, and the first
    //    50 of site B's window R's second half with one: a 6-cost row across the two windows, the
    //    window search's first hit (ceiling 3, score cut 9).
    // L: R with a deleted base and, at site C, a mismatch whose ALT is R's base: 11 with the ALT
    //    (one difference), 14 on the reference (two), the main search's best.
    // L costs 11 with the ALT, past the window search's own score cut (9), so the first window
    // search dropped it; before the second the merged best is L on the reference (14, cap 3), above
    // the window search's own 6, so it runs again and finds L at 11 (cap 2).
    uint32_t st = 8080;
    const std::string read = no_c(st, 100);
    std::string c1 = aln_test::lcg_dna(st, 10000);
    const int a = 2000, b = 4000, l = 7000;
    const std::string r_mm = with_mm(read, {10, 90});
    c1.replace(a + 111, 50, r_mm.substr(0, 50)); // site A's window ends at a + 160
    c1.replace(b - 160, 50, r_mm.substr(50));    // site B's window starts at b - 160
    std::string seg_l = with_mm(read, {70});
    char extra = 'A';
    while (extra == read[49] || extra == read[50]) extra = extra == 'A' ? 'G' : 'T';
    seg_l = seg_l.substr(0, 50) + extra + seg_l.substr(50);
    c1.replace(l, 101, seg_l);
    const int c_site = l + 71; // seg_l's base 71 is read base 70
    auto alt_of = [&](int p) { return std::string(1, mm_base(c1[p] == 'C' ? 'A' : c1[p])); };
    const KsCase k(c1, {{a, c1[a], alt_of(a), c1[a]}, {b, c1[b], alt_of(b), c1[b]},
                        {c_site, seg_l[71], std::string(1, read[70]), read[70]}}, {read});
    const std::string want = "0 c1:" + pos1(l) + " 50M1D50M MAPQ 37 X0 1 X1 0 XA";
    check_against_oracle(k, false, {"-n", "5"}, {want});
    // credited: the mismatch at C is the ALT, so no mismatch is left (XM counts with the ALT credited)
    const auto got = k.run({"-n", "5", "--known-snvs", k.vcf}, k.ref, "junction");
    REQUIRE(got.size() == 1);
    CHECK(tag(got[0], "XM:i") == "0");
    // and the placement credits site C's ALT (a read left untouched would have no such XV entry)
    const std::string xv = tag(got[0], "XV:Z");
    CAPTURE(xv);
    CHECK(xv.find("c1:" + pos1(c_site) + ":" + seg_l[71] + ">" + read[70] + ",A,") != std::string::npos);
}

namespace {
/* A row across two windows is the window search's first hit, below every placement, so the merged
 * cap (from the main search alone) can be tighter than a covering hit needs; the window search is
 * then run again with the read's -n, not that cap.
 * J: the last 50 bases of site X's window are R's first half with one mismatch, and the first
 *    50 of site Y's window R's second half: a 3-cost row (one difference) across the two
 *    windows, the window search's first hit (ceiling 2, score cut 6).
 * A: R with a deleted base: 11, one difference, the main search's best: merged cap 2.
 * B: R with four mismatches, one at site S whose ALT is R's base: 9 with the ALT (three
 *    differences), 12 on the reference (four). It is the read's best, past J's score cut, and
 *    past the merged cap 2: a window search run again with that cap misses it, and the read
 *    keeps its stock placement at A.
 * with_f adds F: R with four mismatches, no site: 12, four differences. The main search took its
 *    ceiling (2) from A and never proposed F. Only once the window search run again has lowered
 *    the merged best to B (cap 4) are the main search's cuts too tight, so the main search is
 *    checked after the window search's second search, and runs again to find F. */
void cross_window_below_case(bool with_f)
{
    uint32_t st = 9090;
    const std::string read = no_c(st, 100);
    std::string c1 = aln_test::lcg_dna(st, 12000);
    const int x = 2000, y = 4000, b = 7000, a = 9500, f = 10500;
    const std::string r_mm = with_mm(read, {10});
    c1.replace(x + 111, 50, r_mm.substr(0, 50)); // site X's window ends at x + 160
    c1.replace(y - 160, 50, r_mm.substr(50));    // site Y's window starts at y - 160
    const std::string seg_b = with_mm(read, {40, 50, 60, 70});
    c1.replace(b, 100, seg_b);
    char extra = 'A';
    while (extra == read[49] || extra == read[50]) extra = extra == 'A' ? 'G' : 'T';
    c1.replace(a, 101, read.substr(0, 50) + extra + read.substr(50));
    if (with_f) c1.replace(f, 100, with_mm(read, {15, 35, 65, 85}));
    const int s_site = b + 60;
    auto alt_of = [&](int p) { return std::string(1, mm_base(c1[p] == 'C' ? 'A' : c1[p])); };
    const KsCase k(c1, {{x, c1[x], alt_of(x), c1[x]}, {y, c1[y], alt_of(y), c1[y]},
                        {s_site, seg_b[60], std::string(1, read[60]), read[60]}}, {read});
    const std::string want = with_f
        ? "0 c1:" + pos1(b) + " 100M MAPQ 20 X0 1 X1 2 XA c1,+" + pos1(f) + ",100M c1,+" + pos1(a) + ",50M1D50M"
        : "0 c1:" + pos1(b) + " 100M MAPQ 23 X0 1 X1 1 XA c1,+" + pos1(a) + ",50M1D50M";
    check_against_oracle(k, false, {"-n", "5"}, {want});
}
} // namespace

TEST_CASE("aln_ks_cuts: plain aln: below a cross-window row the ALT-window search runs again to the read's -n")
{
    cross_window_below_case(false);
}

TEST_CASE("aln_ks_cuts: plain aln: the main search is checked against the cuts the window search run again lowered")
{
    cross_window_below_case(true);
}

TEST_CASE("aln_ks_cuts: plain aln: an ALT-window search stopped on -R by one locus's window rows runs again")
{
    window_overlap_r1_case(1);
}

TEST_CASE("aln_ks_cuts: plain aln: an ALT-window search run again keeps -R on the merged loci")
{
    window_overlap_r1_case(2);
}

TEST_CASE("aln_ks_cuts: plain aln: a paired-end ALT-window search stopped on -R runs again")
{
    window_overlap_r1_case(1, true);
}

TEST_CASE("aln_ks_cuts: neutral conversion ties retain the better one-ALT haplotype")
{
    uint32_t st = 20261113;
    std::string read = no_c(st, 60); read[35] = 'T';
    std::string c1 = aln_test::lcg_dna(st, 6000);
    const int a = 1000, b = 3500;
    c1.replace(a, read.size(), read); c1[a + 35] = 'C';
    c1.replace(b, read.size(), read);
    const KsCase k(c1, {{a + 35, 'C', "T", 'T'}}, {read});
    for (const std::string chem : {"--meth=5base", "--meth=taps"}) {
        const auto got = k.run({chem, "--meth-scoring", "neutral", "-n", "3", "--known-snvs", k.vcf}, k.ref, chem + ".ks");
        const auto oracle = k.run({chem, "--meth-scoring", "neutral", "-n", "3"}, k.oracle, chem + ".oracle");
        REQUIRE(got.size() == 1); REQUIRE(oracle.size() == 1);
        CAPTURE(chem); CAPTURE(summary(got[0])); CAPTURE(summary(oracle[0]));
        CHECK(tag(oracle[0], "X0:i") == "2"); CHECK(oracle[0][4] == "0");
        CHECK(tag(got[0], "X0:i") == tag(oracle[0], "X0:i"));
        CHECK(tag(got[0], "X1:i") == tag(oracle[0], "X1:i"));
        CHECK(got[0][4] == oracle[0][4]);
        // both planted loci, either one primary
        const std::vector<std::string> both = {locus(a, "60M"), locus(b, "60M")};
        CHECK(loci(oracle[0]) == both);
        CHECK(loci(got[0]) == both);
    }
}

TEST_CASE("aln_ks_cuts: --meth: a read with no probe row runs its ALT-window search unbounded")
{
    no_probe_row_case();
}

TEST_CASE("aln_ks_cuts: --meth: the ALT-window seed is U + M for every bounded read")
{
    bwa_aln::gap_opt_t *o = bwa_aln::gap_init_opt();
    const int fits = KS_WINDOW_HALF - (o->max_gapo - 1) - o->max_gape; // the longest read that fits a window
    REQUIRE(bwa_aln::ks_fits_window(fits, o));
    CHECK(bwa_aln::ks_meth_window_seed(4, 100, o) == 4 + o->s_mm);
    CHECK(bwa_aln::ks_meth_window_seed(0, 100, o) == o->s_mm);
    CHECK(bwa_aln::ks_meth_window_seed(INT64_MAX, 100, o) == INT64_MAX); // no probe row
    CHECK(bwa_aln::ks_meth_window_seed(4, fits, o) == 4 + o->s_mm);
    CHECK(bwa_aln::ks_meth_window_seed(4, fits + 1, o) == INT64_MAX);    // past its window
    free(o);
}

TEST_CASE("aln_ks_cuts: --meth: a paired read stopped on -R pairs on a window row at U + 2M")
{
    rstop_pair_case();
}

/* The single-end form of rstop_case: a read whose own search stops on -R prints the other loci it
 * retains as XA. Its best is C over a reference T, so U = M on the original reference while the
 * converted score is 0: C costs 3M = U + 2M in its window, and the record lists all three loci only
 * when the window search is seeded at U + M with U taken on the original reference. */
TEST_CASE("aln_ks_cuts: --meth: a single-end read stopped on -R lists a window row at U + 2M as XA")
{
    const RstopCase r = rstop_case(true);
    const KsCase k(r.c1, rstop_sites(r), {r.read});
    const auto got = k.run({"--meth", "-n", "5", "-R", "1", "--known-snvs", k.vcf}, k.ref, "se");
    REQUIRE(got.size() == 1);
    CAPTURE(summary(got[0]));
    CHECK(tag(got[0], "X0:i") == "2");
    CHECK(got[0][4] == "0");
    // the two best loci, either one primary, and C as an alternative
    std::vector<std::string> all = {locus(r.a1, "100M"), locus(r.a2, "100M"), locus(r.c, "100M")};
    std::sort(all.begin(), all.end());
    CHECK(loci(got[0]) == all);
}

/* The bound cuts the ALT-window search's work, so under a small -m it can finish where an unbounded
 * search runs out of entries: 200 kb of reference with a site every 400 bases, and two reads, each
 * exact (once converted) at one locus, so the probe gives U = 0. At -m 640 the bounded window search
 * finishes and both reads are complete (MAPQ 37); an unbounded one runs out of entries, its horizon
 * fails the finish audit, and both reads come out incomplete (MAPQ 0). At the default -m both
 * searches finish. */
TEST_CASE("aln_ks_cuts: --meth: the bounded ALT-window search finishes within a small -m")
{
    uint32_t st = 31415;
    const std::string c1 = aln_test::lcg_dna(st, 200000);
    std::vector<site_t> sites;
    for (int p = 100; p < 199900; p += 400) {
        const char r = c1[p];
        sites.push_back({p, r, std::string(1, r == 'A' ? 'G' : r == 'G' ? 'T' : r == 'T' ? 'A' : 'G'), r});
    }
    const int at[2] = {79797, 87773};
    std::vector<std::string> reads;
    for (int p : at) {
        std::string r = c1.substr(p, 100);
        for (char &c : r)
            if (c == 'C') c = 'T'; // read 1, every C converted
        reads.push_back(r);
    }
    const KsCase k(c1, sites, reads);
    for (const std::string m : {"640", "2000000"}) {
        CAPTURE(m);
        const auto got = k.run({"--meth", "-n", "5", "-m", m, "--known-snvs", k.vcf}, k.ref, "m" + m);
        REQUIRE(got.size() == 2);
        for (int i = 0; i < 2; ++i) {
            CAPTURE(i);
            CAPTURE(summary(got[i]));
            // read i at its planted locus, forward, 100M, unique, no alternatives
            CHECK(got[i][0] == "r" + std::to_string(i));
            CHECK(got[i][1] == "0");
            CHECK(got[i][2] == "c1");
            CHECK(got[i][3] == pos1(at[i]));
            CHECK(got[i][5] == "100M");
            CHECK(summary(got[i]) == "0 c1:" + pos1(at[i]) + " 100M MAPQ 37 X0 1 X1 0 XA");
        }
    }
}

TEST_SUITE_END();
