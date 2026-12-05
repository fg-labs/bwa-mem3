// Unit tests for `aln --meth`: orientation, chemistry and tags, stock cost ranking,
// bounded candidate discovery, conservative caps, duplicate/thread invariance,
// and stock alignment against a --meth-built index.

#include "doctest/doctest.h"

#include "aln_test_ref.h"
#include "../framework/stderr_capture.h"
#include "../framework/run_in_child.h"
#include "../framework/temp_dir.h"
#include "../../src/aln/aln_known_snvs.h"
#include "../../src/aln/aln_main.h"
#include "../../src/aln/aln_meth.h"
#include "../../src/aln/aln_meth_search.h"
#include "../../src/aln/aln_meth_realign.h"
#include "../../src/aln/bwaseqio.h"
#include "../../src/aln/bwase.h"
#include "../../src/aln/aln_out.h"
#include "../../src/FMI_search.h"
#include "../../src/bwa.h"
#include "../../src/main.h"

#include <getopt.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>
#include <unistd.h>
#include <sys/wait.h>
#include <limits>

namespace {

// A finished read's stored CIGAR, as a vector.
std::vector<uint32_t> cigar_of(const bwa_aln::aln_meth_read_t &r, const bwa_aln::aln_meth_hit_t &h)
{
    const uint32_t *c = bwa_aln::aln_meth_hit_cigar(r, h);
    return std::vector<uint32_t>(c, c + h.n_cig);
}

// Stores hand-built reads' loci as hits, as finishing does. It skips finishing's drop of an
// incomplete read's worse-cost loci: the tests that use it pick each end's loci themselves.
void store_pair(bwa_aln::aln_meth_read_t *r[2])
{
    bwa_aln::aln_meth_store_loci(r[0]); bwa_aln::aln_meth_store_loci(r[1]);
}

// Turns off what slot_start set from the run's options: the stock cuts, and with them the
// certificates and the no-hit proof. For a test that drives a slot's flushes by hand (its slot has
// no job options), as the search without the cuts makes them.
void no_cuts(bwa_aln::aln_meth_slot_t &slot)
{
    slot.cut = slot.cert = slot.prove = 0;
}

std::string conv(std::string s, char from, char to)
{
    for (char &c : s)
        if (c == from) c = to;
    return s;
}

// The reference: c1 and c2 random; c3 holds the -R counterexample's loci (see below).
struct MethRef {
    bwa_tests::TempDir tmp{"aln_meth_unit"}; // removed (with its files) at process exit
    std::string dir, fa, c1, c2, read_r, c3, affine_read;
    std::string c4, read_u, read_v, span_read, span_reference;
    std::string c5,c6,c7,c8,seg_p,frag_m,seg_w,frag_n;
    std::string c10,cap_read;
    int p_pos=0,m_pos=0,w_pos=0,n_pos=0;
    int u_pos = 0, v_pos[2] = {0, 0};
    int x_pos = 0; // 1-based position of the counterexample's true locus in c3

    MethRef()
    {
        dir = tmp.path();
        fa = tmp.unique_file();
        uint32_t st = 1234567;
        c1 = aln_test::lcg_dna(st, 3000);
        c2 = aln_test::lcg_dna(st, 2000);
        c2 += c1.substr(2500, 50); // a copy of a c1 segment: a read from it has an XA hit on another contig
        // The -R counterexample (taps, neutral, read 1 forward, so OT: ref T under read C is a
        // strict mismatch the converted search frees). R is the read. X = R with one A/G
        // substitution: collapsed 1, strict 1. Y (31 copies) = R with two of R's C made T:
        // collapsed 0, strict 2. Z = X with two more of R's C made T: collapsed 1, strict 3.
        // Stock's -R on the collapsed counts would stop on Y's 31 equally best hits; on the
        // rescored counts the read is unique at X.
        std::string r;
        for (;;) {
            r = aln_test::lcg_dna(st, 40);
            int nc = 0;
            for (char c : r) nc += c == 'C';
            if (nc >= 6 && (r[20] == 'A' || r[20] == 'G')) break;
        }
        read_r = r;
        std::vector<int> cpos;
        for (int i = 0; i < 40; ++i)
            if (r[i] == 'C') cpos.push_back(i);
        std::string x = r;
        x[20] = r[20] == 'A' ? 'G' : 'A';
        std::string y = r;
        y[cpos[1]] = 'T'; y[cpos[3]] = 'T';
        std::string z = x;
        z[cpos[2]] = 'T'; z[cpos[4]] = 'T';
        c3 = aln_test::lcg_dna(st, 100);
        x_pos = (int)c3.size() + 1;
        c3 += x + aln_test::lcg_dna(st, 100) + z + aln_test::lcg_dna(st, 100);
        for (int k = 0; k < 31; ++k) c3 += y + aln_test::lcg_dna(st, 60);
        // First locus: two reverse-conversion mismatches, collapsed cost zero, strict cost 12.
        // Second locus: a 5-base read insertion, five user differences but affine cost 5.
        affine_read = aln_test::lcg_dna(st, 60);
        std::string expensive = affine_read;
        int changed = 0;
        for (int i = 10; i < 50 && changed < 2; ++i)
            if (expensive[i] == 'C') { expensive[i] = 'T'; ++changed; }
        REQUIRE(changed == 2);
        std::string cheap = affine_read;
        cheap.erase(28, 5);
        auto with_ts = [&](int n_t) { // a random 40-mer with at least n_t T in [5, 35)
            for (;;) {
                std::string w = aln_test::lcg_dna(st, 40);
                int nt = 0;
                for (int i = 5; i < 35; ++i) nt += w[i] == 'T';
                if (nt >= n_t) return w;
            }
        };
        auto t_to_c = [](std::string w, int nth, int n) { // the nth.. (nth+n-1)th T of [5, 35) made C
            for (int i = 5, k = 0; i < 35 && n > 0; ++i)
                if (w[i] == 'T' && k++ >= nth) w[i] = 'C', --n;
            return w;
        };
        read_u = with_ts(4);
        read_v = with_ts(2);
        c4 = aln_test::lcg_dna(st, 100);
        u_pos = (int)c4.size() + 1;
        c4 += read_u + aln_test::lcg_dna(st, 80) + t_to_c(read_u, 0, 1) + aln_test::lcg_dna(st, 80)
            + t_to_c(read_u, 1, 1) + aln_test::lcg_dna(st, 80) + t_to_c(read_u, 2, 2) + aln_test::lcg_dna(st, 80);
        v_pos[0] = (int)c4.size() + 1;
        c4 += read_v + aln_test::lcg_dna(st, 80);
        v_pos[1] = (int)c4.size() + 1;
        c4 += read_v + aln_test::lcg_dna(st, 80) + t_to_c(read_v, 0, 1) + aln_test::lcg_dna(st, 100);

        span_read=aln_test::lcg_dna(st,20)+"T"+std::string(19,'A');
        span_reference=span_read.substr(0,20)+"CT"+std::string(19,'A');
        seg_p = aln_test::lcg_dna(st, 36);
        frag_m = aln_test::lcg_dna(st, 36);
        seg_w = aln_test::lcg_dna(st, 36);
        frag_n = aln_test::lcg_dna(st, 36);
        c5 = aln_test::lcg_dna(st, 50);
        for (int k = 0; k < 600; ++k) c5 += seg_p + aln_test::lcg_dna(st, 64);
        c8 = aln_test::lcg_dna(st, 50);
        for (int k = 0; k < 600; ++k) {
            std::string w = seg_w;
            if (k >= 300) w[10 + k % 16] = w[10 + k % 16] == 'A' ? 'G' : 'A'; // one substitution
            c8 += w + aln_test::lcg_dna(st, 64);
        }
        c6 = aln_test::lcg_dna(st, 100);
        p_pos = (int)c6.size() + 1;
        c6 += seg_p + aln_test::lcg_dna(st, 150);
        m_pos = (int)c6.size() + 1;
        c6 += frag_m + aln_test::lcg_dna(st, 2000);
        w_pos = (int)c6.size() + 1;
        c6 += seg_w + aln_test::lcg_dna(st, 150);
        n_pos = (int)c6.size() + 1;
        c6 += frag_n + aln_test::lcg_dna(st, 100);
        c7 = aln_test::lcg_dna(st, 100) + frag_m + aln_test::lcg_dna(st, 2000) + frag_n + aln_test::lcg_dna(st, 100);
        cap_read=aln_test::lcg_dna(st,50);cap_read[20]='T';cap_read[21]='G';
        std::string converted_cap=cap_read;converted_cap[20]='C';
        c10=aln_test::lcg_dna(st,250)+converted_cap+aln_test::lcg_dna(st,350)+cap_read+aln_test::lcg_dna(st,100);
        REQUIRE(aln_test::write_test_fasta(fa, {{"c1", c1}, {"c2", c2}, {"c3", c3},
                                              {"c4", c4}, {"c5",c5},{"c6",c6},{"c7",c7},{"c8",c8},{"cap_choice",c10}, {"span",span_reference}, {"affine_expensive", expensive}, {"affine_cheap", cheap}}));
        std::vector<std::string> a = {"index", "--meth", fa};
        std::vector<char *> argv;
        for (std::string &s : a) argv.push_back(&s[0]);
        argv.push_back(nullptr);
        optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
        optreset = 1;
#endif
        REQUIRE(bwa_index((int)a.size(), argv.data()) == 0);
    }
};

MethRef &ref()
{
    static MethRef r;
    return r;
}

// Writes `reads` as FASTQ records r0, r1, ... to dir/name and returns the path.
std::string write_fq_in(const std::string &dir, const std::string &name, const std::vector<std::string> &reads)
{
    std::string path = dir + "/" + name;
    FILE *fp = fopen(path.c_str(), "w");
    REQUIRE(fp != nullptr);
    for (size_t i = 0; i < reads.size(); ++i)
        fprintf(fp, "@r%zu\n%s\n+\n%s\n", i, reads[i].c_str(), std::string(reads[i].size(), 'I').c_str());
    REQUIRE(fclose(fp) == 0);
    return path;
}

std::string write_fq(const std::string &name, const std::vector<std::string> &reads)
{
    return write_fq_in(ref().dir, name, reads);
}

struct Rec {
    std::string name, rname, cigar, seq, qual;
    int flag = 0, pos = 0, mapq = 0, pnext = 0, tlen = 0;
    std::string rnext;
    std::map<std::string, std::string> tag; // "XG:Z" -> "CT"
    std::vector<std::string> raw_tags;
    std::vector<std::string> raw_fields;
};

// The alignment records of a SAM stream.
std::vector<Rec> parse_records(std::istream &in)
{
    std::vector<Rec> v;
    for (std::string l; std::getline(in, l);) {
        if (l.empty() || l[0] == '@') continue;
        std::vector<std::string> f;
        std::stringstream ss(l);
        for (std::string x; std::getline(ss, x, '\t');) f.push_back(x);
        Rec r;
        REQUIRE(f.size() >= 11);
        r.name = f[0]; r.flag = atoi(f[1].c_str()); r.rname = f[2]; r.pos = atoi(f[3].c_str());
        r.mapq = atoi(f[4].c_str()); r.cigar = f[5];
        r.rnext=f[6];r.pnext=atoi(f[7].c_str());r.tlen=atoi(f[8].c_str());
        r.seq = f[9]; r.qual = f[10];
        for (size_t i = 11; i < f.size(); ++i) {
            r.raw_tags.push_back(f[i]);
            REQUIRE(f[i].size() >= 5);
            REQUIRE(f[i][2] == ':');
            REQUIRE(f[i][4] == ':');
            r.tag[f[i].substr(0, 4)] = f[i].substr(5);
        }
        r.raw_fields = std::move(f);
        v.push_back(r);
    }
    return v;
}

// Runs aln and returns its records. The output goes to out_dir/out.sam (default ref().dir).
std::vector<Rec> run_aln(std::vector<std::string> args, const std::vector<std::string> &inputs,
                         const std::string &reference = "", const std::string &out_dir = "")
{
    const std::string out = (out_dir.empty() ? ref().dir : out_dir) + "/out.sam";
    std::vector<std::string> a = {"aln", "-f", out};
    a.insert(a.end(), args.begin(), args.end());
    a.push_back(reference.empty()?ref().fa:reference);
    a.insert(a.end(), inputs.begin(), inputs.end());
    std::vector<char *> argv;
    for (std::string &s : a) argv.push_back(&s[0]);
    argv.push_back(nullptr);
    REQUIRE(main_aln((int)a.size(), argv.data()) == 0);
    std::ifstream in(out);
    return parse_records(in);
}

std::string slurp_out()
{
    std::ifstream in(ref().dir + "/out.sam");
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

bool has_tag(const Rec &r, const char *tag_type) // e.g. "XM:i"
{
    for (const std::string &t : r.raw_tags)
        if (t.compare(0, 4, tag_type) == 0) return true;
    return false;
}

const std::string &tag_value(const Rec &r, const char *key) {
    REQUIRE(r.tag.count(key) == 1);
    return r.tag.at(key);
}

std::string expected_md(const std::string &genome, int start, const std::string &aligned) {
    std::string md;
    int run = 0;
    for (size_t i = 0; i < aligned.size(); ++i) {
        const char base = genome[start + i];
        if (base == aligned[i]) ++run;
        else { md += std::to_string(run) + base; run = 0; }
    }
    return md + std::to_string(run);
}

std::string expected_xm(const std::string &genome, int start, const std::string &aligned, bool top, bool taps) {
    std::string xm(aligned.size(), '.');
    for (size_t i = 0; i < aligned.size(); ++i) {
        const int pos = start + (int)i;
        if (genome[pos] != (top ? 'C' : 'G')) continue;
        const char retained = top ? 'C' : 'G', converted = top ? 'T' : 'A';
        if (aligned[i] != retained && aligned[i] != converted) continue;
        const int step = top ? 1 : -1;
        const char partner = top ? 'G' : 'C';
        auto base_at=[&](int at) { return at<0 || at>=(int)genome.size()?'N':genome[at]; };
        const char first=base_at(pos+step),second=base_at(pos+2*step);
        const char context = first=='N'?'u':first==partner?'z':second=='N'?'u':second==partner?'x':'h';
        const bool methylated = taps ? aligned[i] == converted : aligned[i] == retained;
        xm[i] = methylated ? context - 'a' + 'A' : context;
    }
    return xm;
}

// Separate from ref(): these adversarial repeats must not change the older fixtures' SA order.
struct SaturatedRef {
    bwa_tests::TempDir tmp{"aln_meth_saturated"};
    std::string fa, read[3], genome[3];
    SaturatedRef()
    {
        fa = tmp.unique_file();
        uint32_t st = 411731;
        for (int kind = 0; kind < 3; ++kind) {
            read[kind] = aln_test::lcg_dna(st, 60);
            for (int i = 0; i < 14; ++i) read[kind][i] = 'T';
            read[kind][30] = 'A';
            genome[kind] = aln_test::lcg_dna(st, 100);
            for (int k = 0; k < (kind == 2 ? 256 : 179); ++k) {
                std::string target = read[kind];
                target[30] = 'G'; // one strict mismatch, cost 3, at every planted locus
                const bool winner = k == 0 || (kind == 1 && (k == 89 || k == 178));
                const int conversions = winner ? 1 : 2 + k % 12;
                for (int i = 0; i < conversions; ++i) target[i] = 'C';
                genome[kind] += target + aln_test::lcg_dna(st, 40);
            }
        }
        REQUIRE(aln_test::write_test_fasta(fa, {{"sat-one", genome[0]}, {"sat-three", genome[1]},
                                               {"sat-crowded", genome[2]}}));
        std::vector<std::string> args = {"index", "--meth", fa};
        std::vector<char *> argv;
        for (auto &arg : args) argv.push_back(&arg[0]);
        argv.push_back(nullptr);
        optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
        optreset = 1;
#endif
        REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    }
};

SaturatedRef &saturated_ref()
{
    static SaturatedRef r;
    return r;
}

} // namespace

TEST_SUITE_BEGIN("unit/aln_meth");

TEST_CASE("aln_meth: the window-end prefetch stays inside the packed reference")
{
    namespace ba = bwa_aln;
    // A 200-base ALT-window reference packs into (200 >> 2) + 1 = 51 bytes; a row over [150, 200)
    // would prefetch byte 58 unclamped. The address must not pass the reference's last byte.
    const int64_t l_pac = 200;
    for (int64_t rb = 0; rb + 50 <= l_pac; ++rb) {
        CAPTURE(rb);
        const int64_t end = ba::aln_meth_prefetch_end(rb, 50, l_pac);
        CHECK(end >= (rb + 50 - 1) >> 2); // still covers the window's last byte
        CHECK(end <= (l_pac - 1) >> 2);
    }
    // Far from the end of a long reference it is the window's end byte plus the 8 a block word reads.
    CHECK(ba::aln_meth_prefetch_end(1000, 150, 1000000) == ((1000 + 150) >> 2) + 8);
}

TEST_CASE("aln_meth: SAM parser retains sequence and base qualities")
{
    std::istringstream in{
        "mapped\t0\tref\t1\t37\t4M\t*\t0\t0\tACGT\t!I#J\n"
        "unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tTGCA\tJI!#\n"};
    const auto records = parse_records(in);
    REQUIRE(records.size() == 2);
    CHECK(records[0].seq == "ACGT");
    CHECK(records[0].qual == "!I#J");
    CHECK(records[1].seq == "TGCA");
    CHECK(records[1].qual == "JI!#");
}

TEST_CASE("aln_meth: read 1 on both genome strands: position, strand, XR/XG, NM and MD")
{
    const std::string x = ref().c1.substr(500, 50);
    const std::string fwd = conv(x, 'C', 'T');                       // OT, forward
    const std::string rev = conv(aln_test::revcomp(x), 'C', 'T');    // OB, reverse
    auto v = run_aln({"--meth"}, {write_fq("se.fq", {fwd, rev})});
    REQUIRE(v.size() == 2);
    CHECK(v[0].flag == 0);
    CHECK(v[0].rname == "c1");
    CHECK(v[0].pos == 501);
    CHECK(tag_value(v[0], "XR:Z") == "CT");
    CHECK(tag_value(v[0], "XG:Z") == "CT");
    CHECK(tag_value(v[0], "NM:i") == "0");
    CHECK(tag_value(v[0], "MD:Z") == expected_md(ref().c1, 500, fwd));
    CHECK(tag_value(v[0], "XT:A") == "U");
    CHECK(v[1].flag == 16);
    CHECK(v[1].pos == 501);
    CHECK(tag_value(v[1], "XR:Z") == "CT");
    CHECK(tag_value(v[1], "XG:Z") == "GA");
    CHECK(tag_value(v[1], "NM:i") == "0");
    const std::string aligned_rev = aln_test::revcomp(rev);
    CHECK(tag_value(v[1], "MD:Z") == expected_md(ref().c1, 500, aligned_rev));
    CHECK(tag_value(v[0], "XM:Z") == expected_xm(ref().c1, 500, fwd, true, false));
    CHECK(tag_value(v[1], "XM:Z") == expected_xm(ref().c1, 500, aligned_rev, false, false));
    const auto taps = run_aln({"--meth=taps"}, {write_fq("se-taps.fq", {fwd, rev})});
    REQUIRE(taps.size() == 2);
    for (size_t i = 0; i < taps.size(); ++i) {
        REQUIRE(taps[i].pos == 501);
        CHECK(taps[i].flag == (i ? 16 : 0));
        const std::string aligned = i ? aligned_rev : fwd;
        CHECK(tag_value(taps[i], "MD:Z") == expected_md(ref().c1, 500, aligned));
        CHECK(tag_value(taps[i], "XM:Z") == expected_xm(ref().c1, 500, aligned, i == 0, true));
    }
    for (const Rec &r : v) {
        CHECK_FALSE(has_tag(r, "XM:i"));
        CHECK_FALSE(has_tag(r, "XO:i"));
        CHECK_FALSE(has_tag(r, "XG:i"));
        CHECK(tag_value(r, "XM:Z").size() == 50);
    }
}

TEST_CASE("aln_meth: read 2 converts G->A and pairs on the fragment's genome strand")
{
    const std::string f = ref().c1.substr(1000, 200);
    // OT fragment: read 1 from the top strand, read 2 from its reverse complement
    const std::string r1_ot = conv(f.substr(0, 50), 'C', 'T');
    const std::string r2_ot = conv(aln_test::revcomp(f).substr(0, 50), 'G', 'A');
    // OB fragment: read 1 from the bottom strand
    const std::string r1_ob = conv(aln_test::revcomp(f).substr(0, 50), 'C', 'T');
    const std::string r2_ob = conv(f.substr(0, 50), 'G', 'A');
    auto v = run_aln({"--meth"}, {write_fq("p1.fq", {r1_ot, r1_ob}), write_fq("p2.fq", {r2_ot, r2_ob})});
    REQUIRE(v.size() == 4);
    // pair 0: OT
    CHECK((v[0].flag & 0x10) == 0);
    CHECK((v[1].flag & 0x10) != 0);
    CHECK((v[0].flag & 0x2) != 0);
    CHECK(v[0].tag["XG:Z"] == "CT");
    CHECK(v[1].tag["XG:Z"] == "CT");
    CHECK(v[0].tag["XR:Z"] == "CT");
    CHECK(v[1].tag["XR:Z"] == "GA");
    CHECK(v[0].pos == 1001);
    CHECK(v[1].pos == 1151);
    CHECK(v[0].flag == 99); CHECK(v[1].flag == 147);
    CHECK(v[0].mapq == 60); CHECK(v[1].mapq == 60);
    CHECK(v[0].rnext=="=");CHECK(v[1].rnext=="=");
    CHECK(v[0].pnext==1151);CHECK(v[1].pnext==1001);
    CHECK(v[0].tlen==200);CHECK(v[1].tlen==-200);
    CHECK(v[0].cigar == "50M"); CHECK(v[1].cigar == "50M");
    CHECK(tag_value(v[0],"MD:Z") == expected_md(ref().c1,1000,r1_ot));
    CHECK(tag_value(v[1],"MD:Z") == expected_md(ref().c1,1150,aln_test::revcomp(r2_ot)));
    // pair 1: OB
    CHECK((v[2].flag & 0x10) != 0);
    CHECK((v[3].flag & 0x10) == 0);
    CHECK(v[2].tag["XG:Z"] == "GA");
    CHECK(v[3].tag["XG:Z"] == "GA");
    CHECK(v[3].tag["XR:Z"] == "GA");
    CHECK(v[2].tag["NM:i"] == "0");
    CHECK(v[3].tag["NM:i"] == "0");
}

TEST_CASE("aln_meth: scoring modes: a read C over a reference T counts unless collapsed")
{
    const std::string x = ref().c2.substr(300, 40);
    std::string r = x;
    int t_at = -1, c_at = -1;
    for (int i = 5; i < 35; ++i) {
        if (t_at < 0 && x[i] == 'T') t_at = i;
        if (c_at < 0 && x[i] == 'C') c_at = i;
    }
    REQUIRE(t_at >= 0);
    REQUIRE(c_at >= 0);
    r[t_at] = 'C'; // the reverse direction: read C over reference T (OT)
    r[c_at] = 'T'; // a conversion
    const std::string fq = write_fq("modes.fq", {r});
    auto neutral = run_aln({"--meth=taps"}, {fq});
    auto genomic = run_aln({"--meth=taps", "--meth-scoring", "genomic"}, {fq});
    auto collapsed = run_aln({"--meth=taps", "--meth-scoring", "collapsed"}, {fq});
    REQUIRE(neutral.size() == 1);
    REQUIRE(genomic.size() == 1);
    REQUIRE(collapsed.size() == 1);
    // every mode places the read at the same alignment, so the NM difference is the scoring's
    for (const auto *v : {&neutral, &genomic, &collapsed}) {
        CHECK((*v)[0].flag == 0);
        CHECK((*v)[0].rname == "c2");
        CHECK((*v)[0].pos == 301);
        CHECK((*v)[0].cigar == "40M");
    }
    CHECK(tag_value(neutral[0], "NM:i") == "1");
    CHECK(tag_value(genomic[0], "NM:i") == "1");
    CHECK(tag_value(collapsed[0], "NM:i") == "0");
}

TEST_CASE("aln_meth: --meth-context cpg frees a conversion only at a CpG")
{
    const std::string &c2 = ref().c2;
    int cpg = -1, other = -1;
    for (int i = 820; i < 980; ++i) {
        if (c2[i] != 'C') continue;
        if (c2[i + 1] == 'G' && cpg < 0) cpg = i;
        if (c2[i + 1] != 'G' && other < 0 && i > cpg + 3) other = i;
    }
    REQUIRE(cpg >= 0);
    REQUIRE(other >= 0);
    const int st = (cpg < other ? cpg : other) - 10;
    std::string x = c2.substr(st, 50);
    std::string at_cpg = x, at_other = x;
    at_cpg[cpg - st] = 'T';
    at_other[other - st] = 'T';
    const std::string fq = write_fq("cpg.fq", {at_cpg, at_other});
    auto all = run_aln({"--meth=taps"}, {fq});
    auto ctx = run_aln({"--meth=5base", "--meth-context", "cpg"}, {fq});
    REQUIRE(all.size() == 2);
    REQUIRE(ctx.size() == 2);
    CHECK(all[0].tag["NM:i"] == "0");
    CHECK(all[1].tag["NM:i"] == "0");
    CHECK(ctx[0].tag["NM:i"] == "0");
    CHECK(ctx[1].tag["NM:i"] == "1");
    CHECK(ctx[0].pos == st + 1);
    CHECK(ctx[1].pos == st + 1);
}

TEST_CASE("aln_meth: cpg's partner base beyond the read end still makes a CpG")
{
    // a read ending on the C of a CpG: the G is outside the read, read from the reference (as mem)
    const std::string &c1 = ref().c1;
    int cpg = -1;
    for (int i = 900; i < 1400; ++i)
        if (c1[i] == 'C' && c1[i + 1] == 'G') { cpg = i; break; }
    REQUIRE(cpg >= 0);
    std::string r = c1.substr(cpg - 39, 40); // its last base is the CpG's C
    r[39] = 'T';
    auto v = run_aln({"--meth=taps", "--meth-context", "cpg", "-n", "2", "-l", "1024"}, {write_fq("cpgedge.fq", {r})});
    REQUIRE(v.size() == 1);
    CHECK(v[0].pos == cpg - 38);
    CHECK(v[0].tag["NM:i"] == "0");
}

TEST_CASE("aln_meth: XM call polarity follows the chemistry")
{
    const std::string &c2 = ref().c2;
    int cpg = -1;
    for (int i = 1200; i < 1400; ++i)
        if (c2[i] == 'C' && c2[i + 1] == 'G') { cpg = i; break; }
    REQUIRE(cpg >= 0);
    const int st = cpg - 20;
    const std::string x = c2.substr(st, 45);
    // em-seq: every non-CpG C converts; the CpG C is kept, so it is methylated (Z)
    std::string em = conv(x, 'C', 'T');
    em[cpg - st] = 'C';
    // TAPS: only the methylated CpG C converts (to T), so it is methylated (Z) too
    std::string taps = x;
    taps[cpg - st] = 'T';
    auto e = run_aln({"--meth"}, {write_fq("xm_em.fq", {em})});
    auto t = run_aln({"--meth=taps"}, {write_fq("xm_taps.fq", {taps})});
    REQUIRE(e.size() == 1);
    REQUIRE(t.size() == 1);
    REQUIRE(tag_value(e[0], "XM:Z").size() == x.size());
    REQUIRE(tag_value(t[0], "XM:Z").size() == x.size());
    CHECK(tag_value(e[0], "XM:Z")[cpg - st] == 'Z');
    CHECK(tag_value(t[0], "XM:Z")[cpg - st] == 'Z');
    // the same base read the other way round is unmethylated under each chemistry
    std::string em_u = conv(x, 'C', 'T');
    std::string taps_u = x;
    auto eu = run_aln({"--meth"}, {write_fq("xm_emu.fq", {em_u})});
    auto tu = run_aln({"--meth=taps"}, {write_fq("xm_tapsu.fq", {taps_u})});
    REQUIRE(eu.size() == 1);
    REQUIRE(tu.size() == 1);
    REQUIRE(tag_value(eu[0], "XM:Z").size() == x.size());
    REQUIRE(tag_value(tu[0], "XM:Z").size() == x.size());
    CHECK(tag_value(eu[0], "XM:Z")[cpg - st] == 'z');
    CHECK(tag_value(tu[0], "XM:Z")[cpg - st] == 'z');
}

TEST_CASE("aln_meth: --meth-tags selects the tags; none drops all three")
{
    const std::string fq = write_fq("tags.fq", {conv(ref().c1.substr(700, 40), 'C', 'T')});
    auto none = run_aln({"--meth", "--meth-tags", "none"}, {fq});
    REQUIRE(none.size() == 1);
    CHECK(none[0].tag.count("XR:Z") == 0);
    CHECK(none[0].tag.count("XG:Z") == 0);
    CHECK(none[0].tag.count("XM:Z") == 0);
    auto some = run_aln({"--meth", "--meth-tags", "XR,XG"}, {fq});
    REQUIRE(some.size() == 1);
    CHECK(some[0].tag.count("XR:Z") == 1);
    CHECK(some[0].tag.count("XG:Z") == 1);
    CHECK(some[0].tag.count("XM:Z") == 0);
}

TEST_CASE("aln_meth: converted repeats do not trigger a rescored -R early stop")
{
    const std::string fq = write_fq("rstop.fq", {ref().read_r});
    auto v = run_aln({"--meth=taps", "-n", "2", "-l", "1024"}, {fq});
    REQUIRE(v.size() == 1);
    CHECK(v[0].rname == "c3");
    CHECK(v[0].pos == ref().x_pos);
    CHECK(tag_value(v[0], "XT:A") == "U");
    CHECK(tag_value(v[0], "X0:i") == "1");
    CHECK(tag_value(v[0], "X1:i") == "31"); // actual next reward stratum among generated loci
    CHECK(v[0].mapq == 8); // 23 - round(4.343*ln(31))
    // under collapsed scoring the repeats are exact: a repeat, MAPQ 0
    auto c = run_aln({"--meth=taps", "--meth-scoring", "collapsed", "-n", "2", "-l", "1024"}, {fq});
    REQUIRE(c.size() == 1);
    CHECK(tag_value(c[0], "XT:A") == "R");
    CHECK(c[0].mapq == 0);
}

TEST_CASE("aln_meth: a repeat certificate reports the full X0 and draws its primary uniformly")
{
    // Under collapsed scoring read_r has 31 exact loci. With -R 5 the search ends once the best
    // stratum is complete with more than 5 of them (a repeat certificate): MAPQ 0, X0 the full count
    // (31), no X1. The primary is drawn per read: over 1,240 copies of the read every locus is drawn
    // about 40 times (chi-square, 30 degrees of freedom, p < 0.001 at 59.7).
    const int n = 31 * 40;
    const std::string fq = write_fq("cert-draw.fq", std::vector<std::string>(n, ref().read_r));
    const auto v = run_aln({"--meth=taps", "--meth-scoring", "collapsed", "-n", "2", "-l", "1024", "-R", "5"}, {fq});
    REQUIRE((int)v.size() == n);
    std::map<std::string, int> drawn;
    for (const auto &r : v) {
        CHECK(r.mapq == 0);
        CHECK(tag_value(r, "XT:A") == "R");
        CHECK(tag_value(r, "X0:i") == "31");
        CHECK(r.tag.count("X1:i") == 0);
        CHECK(r.cigar == "40M"); // an exact locus, not merely a uniformly drawn key
        ++drawn[r.rname + ":" + std::to_string(r.pos) + (r.flag & 16 ? "-" : "+")];
    }
    std::set<std::string> expected;
    for (int k = 0; k < 31; ++k) expected.insert("c3:" + std::to_string(381 + 100 * k) + "+");
    std::set<std::string> observed;
    for (const auto &d : drawn) observed.insert(d.first);
    CHECK(observed == expected);
    double chi2 = 0;
    for (const auto &d : drawn) chi2 += (d.second - 40.0) * (d.second - 40.0) / 40.0;
    CAPTURE(chi2);
    CHECK(chi2 < 59.7);
}

TEST_CASE("aln_meth: --meth-cert-budget bounds a certificate read's lookups")
{
    // read_r's 31 collapsed loci certify as a repeat under -R 5 with the default budget (X0 31). With
    // 8 lookups the best stratum cannot close: the read ends incomplete (MAPQ 0, no X0).
    const std::string fq = write_fq("cert-budget-cli.fq", {ref().read_r});
    const std::vector<std::string> opts = {"--meth=taps", "--meth-scoring", "collapsed", "-n", "2", "-l", "1024", "-R", "5"};
    auto with = [&](std::vector<std::string> extra) { auto o = opts; o.insert(o.end(), extra.begin(), extra.end()); return run_aln(o, {fq}); };
    const auto full = with({});
    const int verbose = bwa_verbose;
    std::string log;
    std::vector<Rec> tight;
    {
        bwa_tests::StderrCapture capture;
        tight = with({"--meth-cert-budget", "8", "-v", "4"});
        log = capture.text();
    }
    bwa_verbose = verbose;
    REQUIRE(full.size() == 1); REQUIRE(tight.size() == 1);
    // the one read made at most 8 SA lookups, and ended incomplete
    const auto at = log.find(" SA lookups (");
    REQUIRE(at != std::string::npos);
    const auto from = log.rfind(", ", at) + 2;
    CHECK(std::stol(log.substr(from, at - from)) <= 8);
    CHECK(log.find("; 1 incomplete;") != std::string::npos);
    CHECK(tag_value(full[0], "X0:i") == "31");
    CHECK(tight[0].mapq == 0);
    CHECK(tight[0].tag.count("X0:i") == 0);
    CHECK(tight[0].rname == "c3");
    // the range's ends are accepted; the largest gives the default's certificate here
    const auto widest = with({"--meth-cert-budget", "65536"}), narrowest = with({"--meth-cert-budget", "1"});
    REQUIRE(widest.size() == 1); REQUIRE(narrowest.size() == 1);
    CHECK(tag_value(widest[0], "X0:i") == "31");
    CHECK(narrowest[0].tag.count("X0:i") == 0);
    // the default is the ordinary budget: giving it explicitly changes no record
    const auto ordinary = with({"--meth-cert-budget", "4596"});
    REQUIRE(ordinary.size() == 1);
    CHECK(ordinary[0].raw_fields == full[0].raw_fields);
}

TEST_CASE("aln_meth: a repeat certificate's draws do not depend on the thread count")
{
    // 96 copies of read_r (a repeat certificate under -R 5) from the command line: each copy's drawn
    // primary and X0 must match the single-threaded run. Duplicate sharing (the default) searches
    // the copies once; the per-copy searches split over threads are tested through the library
    // ("... match per-copy searches at any thread count").
    const std::string fq = write_fq("cert-threads.fq", std::vector<std::string>(96, ref().read_r));
    const std::vector<std::string> opts = {"--meth=taps", "--meth-scoring", "collapsed", "-n", "2", "-l", "1024", "-R", "5"};
    auto with = [&](const char *t) { auto o = opts; o.push_back("-t"); o.push_back(t); return run_aln(o, {fq}); };
    const auto one = with("1"), four = with("4");
    REQUIRE(one.size() == 96); REQUIRE(four.size() == one.size());
    for (size_t i = 0; i < one.size(); ++i) {
        CAPTURE(i);
        CHECK(one[i].mapq == 0);
        CHECK(std::make_tuple(one[i].flag, one[i].rname, one[i].pos, one[i].mapq, tag_value(one[i], "X0:i")) ==
              std::make_tuple(four[i].flag, four[i].rname, four[i].pos, four[i].mapq, tag_value(four[i], "X0:i")));
    }
}

TEST_CASE("aln_meth: a gapped best row's ceiling drops equal-cost mismatch loci before any certificate")
{
    // Default penalties (M 3, O 11, E 4): 31 loci where the read has five transversions (cost 15,
    // five differences) and one where it lacks two bases (cost 11 + 4 = 15, two differences). With
    // -R 5 a certificate waits for the cost-15 stratum to be complete, so the gapped row is verified
    // and its top-2 ceiling (three differences) drops the 31 mismatch loci: every copy is a unique
    // hit at the gapped locus, as stock's ceiling gives. A certificate inside the stratum would have
    // counted the mismatch loci (X0 > 5, MAPQ 0).
    bwa_tests::TempDir tmp{"aln_meth_cert_gap"};
    const std::string dir = tmp.path(), fa = dir + "/cert-gap.fa";
    uint32_t st = 2718;
    const std::string read = aln_test::lcg_dna(st, 40);
    auto tv = [](char b) { return b == 'A' ? 'T' : b == 'T' ? 'A' : b == 'C' ? 'G' : 'C'; };
    std::vector<std::pair<std::string, std::string>> contigs;
    for (int i = 0; i < 31; ++i) {
        std::string locus = read;
        for (int k = 0; k < 5; ++k) { const int at = 3 + 8 * k + i % 5; locus[at] = tv(locus[at]); }
        contigs.push_back({"mm" + std::to_string(i), aln_test::lcg_dna(st, 100) + locus + aln_test::lcg_dna(st, 100)});
    }
    contigs.push_back({"gap", aln_test::lcg_dna(st, 100) + read.substr(0, 20) + "GT" + read.substr(20) +
                              aln_test::lcg_dna(st, 100)});
    REQUIRE(aln_test::write_test_fasta(fa, contigs));
    std::vector<std::string> index_args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : index_args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)index_args.size(), argv.data()) == 0);
    const int n = 256; // copies with their own draw seeds: none may draw a dropped locus
    const auto v = run_aln({"--meth", "-n", "5", "-l", "1024", "-R", "5"},
                           {write_fq_in(dir, "cert-gap.fq", std::vector<std::string>(n, read))}, fa, dir);
    REQUIRE((int)v.size() == n);
    for (const auto &r : v) {
        CAPTURE(r.rname);
        CHECK(r.rname == "gap");
        CHECK(tag_value(r, "XT:A") == "U");
        CHECK(tag_value(r, "X0:i") == "1");
        CHECK(r.mapq > 0);
    }
}

TEST_CASE("aln_meth: a certificate counts only the best rows within the top-2 ceiling")
{
    // Default penalties (M 3, O 11, E 4); every locus costs 18. gapA: the read lacks two bases and
    // has a read C over a reference T, invisible in converted space, so it is verified first, in
    // stratum 15, and sets the ceiling at four differences. Six loci with six transversions each
    // (six differences, over the ceiling: the finish drops them) are verified next, then the two
    // copies of gapB (two missing bases and a transversion: three differences), the widest hit. With
    // -R 5, counting the dropped loci would fire a repeat certificate before gapB is verified: X0 1
    // and a unique-looking MAPQ. Counting only the kept rows verifies gapB: three best loci.
    bwa_tests::TempDir tmp{"aln_meth_cert_ceiling"};
    const std::string dir = tmp.path(), fa = dir + "/cert-ceiling.fa";
    uint32_t st = 3141;
    std::string read = aln_test::lcg_dna(st, 40);
    read[30] = 'C';
    auto tv = [](char b) { return b == 'A' ? 'T' : b == 'T' ? 'A' : b == 'C' ? 'G' : 'C'; };
    std::vector<std::pair<std::string, std::string>> contigs;
    for (int i = 0; i < 6; ++i) {
        std::string mm = read;
        for (int at : {1, 7, 13, 19, 25, 33}) mm[at + i] = tv(mm[at + i]);
        contigs.push_back({"mm" + std::to_string(i), aln_test::lcg_dna(st, 100) + mm + aln_test::lcg_dna(st, 100)});
    }
    std::string gap_a = read.substr(0, 20) + "GT" + read.substr(20);
    gap_a[32] = 'T'; // read position 30
    contigs.push_back({"gapA", aln_test::lcg_dna(st, 100) + gap_a + aln_test::lcg_dna(st, 100)});
    std::string gap_b = read;
    gap_b[5] = tv(gap_b[5]);
    gap_b = gap_b.substr(0, 12) + "CA" + gap_b.substr(12);
    for (int k = 0; k < 2; ++k)
        contigs.push_back({"gapB" + std::to_string(k), aln_test::lcg_dna(st, 100) + gap_b + aln_test::lcg_dna(st, 100)});
    REQUIRE(aln_test::write_test_fasta(fa, contigs));
    std::vector<std::string> index_args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : index_args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)index_args.size(), argv.data()) == 0);
    // -v 4 reports the certificates: three best loci within -R 5 must not end the search as a repeat
    // (counting the six dropped loci would, and the finish would then hide it behind the same SAM).
    const int verbose = bwa_verbose;
    std::string log;
    std::vector<Rec> v;
    {
        bwa_tests::StderrCapture capture;
        v = run_aln({"--meth", "-n", "6", "-l", "1024", "-R", "5", "-v", "4"},
                    {write_fq_in(dir, "cert-ceiling.fq", {read})}, fa, dir);
        log = capture.text();
    }
    bwa_verbose = verbose;
    CHECK(log.find("; 0 repeat certificates;") != std::string::npos);
    REQUIRE(v.size() == 1);
    CHECK(v[0].rname.rfind("gap", 0) == 0);
    CHECK(tag_value(v[0], "XT:A") == "R");
    CHECK(tag_value(v[0], "X0:i") == "3");
    CHECK(v[0].mapq == 0);
}

TEST_CASE("aln_meth: a certificate waits for the best stratum to be complete")
{
    // Default penalties (M 3, O 11, E 4); every locus costs 18 and is found in stratum 18. Six
    // distinct loci with six transversions (six differences) are verified first, then one where the
    // read lacks two bases and has a transversion (three differences). The gapped row sets the top-2
    // ceiling at four differences, which drops the six mismatch loci: the read is a unique hit. With
    // -R 5, a repeat certificate taken inside stratum 18, before the gapped row is verified, would
    // count the six mismatch loci against a ceiling that is not final (X0:6, MAPQ 0).
    bwa_tests::TempDir tmp{"aln_meth_cert_stratum"};
    const std::string dir = tmp.path(), fa = dir + "/cert-stratum.fa";
    uint32_t st = 3141;
    const std::string read = aln_test::lcg_dna(st, 40);
    auto tv = [](char b) { return b == 'A' ? 'T' : b == 'T' ? 'A' : b == 'C' ? 'G' : 'C'; };
    std::vector<std::pair<std::string, std::string>> contigs;
    for (int i = 0; i < 6; ++i) {
        std::string mm = read;
        for (int at : {1, 7, 13, 19, 25, 33}) mm[at + i] = tv(mm[at + i]);
        contigs.push_back({"mm" + std::to_string(i), aln_test::lcg_dna(st, 100) + mm + aln_test::lcg_dna(st, 100)});
    }
    std::string gap = read;
    gap[5] = tv(gap[5]);
    gap = gap.substr(0, 12) + "CA" + gap.substr(12);
    contigs.push_back({"gap", aln_test::lcg_dna(st, 100) + gap + aln_test::lcg_dna(st, 100)});
    REQUIRE(aln_test::write_test_fasta(fa, contigs));
    std::vector<std::string> index_args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : index_args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)index_args.size(), argv.data()) == 0);
    const auto v = run_aln({"--meth", "-n", "6", "-l", "1024", "-R", "5"},
                           {write_fq_in(dir, "cert-stratum.fq", {read})}, fa, dir);
    REQUIRE(v.size() == 1);
    CHECK(v[0].rname == "gap");
    CHECK(tag_value(v[0], "XT:A") == "U");
    CHECK(tag_value(v[0], "X0:i") == "1");
    CHECK(v[0].mapq > 0);
}

TEST_CASE("aln_meth: -N preserves best placements while retaining more worse costs")
{
    // reads from c1/c2 with conversions, substitutions and reverse-direction cells
    std::vector<std::string> reads;
    uint32_t st = 99;
    for (int i = 0; i < 150; ++i) {
        const std::string &c = i & 1 ? ref().c2 : ref().c1;
        st = st * 1103515245u + 12345u;
        const int pos = (int)((st >> 8) % (c.size() - 60));
        const int len = 25 + (int)((st >> 4) % 30);
        std::string r = c.substr(pos, len);
        for (char &b : r) {
            st = st * 1103515245u + 12345u;
            const unsigned u = (st >> 16) % 100;
            if (b == 'C' && u < 40) b = 'T';
            else if (b == 'T' && u < 3) b = 'C';
            else if (u >= 98) b = "ACGT"[(st >> 9) & 3];
        }
        if (i % 3 == 0) r = aln_test::revcomp(r);
        reads.push_back(r);
    }
    const std::string fq = write_fq("oracle.fq", reads);
    for (const char *mode : {"--meth", "--meth=taps"}) {
        for (const char *n : {"2", "0.04"}) {
            auto a = run_aln({mode, "-n", n, "-l", "1024", "-o", "2"}, {fq});
            auto b = run_aln({mode, "-n", n, "-l", "1024", "-o", "2", "-N"}, {fq});
            REQUIRE(a.size() == b.size());
            for (size_t i = 0; i < a.size(); ++i) {
                CAPTURE(mode); CAPTURE(n); CAPTURE(i);
                CHECK(a[i].flag == b[i].flag);
                CHECK(a[i].rname == b[i].rname);
                CHECK(a[i].pos == b[i].pos);
                CHECK(a[i].cigar == b[i].cigar);
                CHECK(a[i].mapq >= b[i].mapq);
                REQUIRE(a[i].tag.count("X0:i") == b[i].tag.count("X0:i"));
                if (a[i].tag.count("X0:i")) CHECK(tag_value(a[i], "X0:i") == tag_value(b[i], "X0:i"));
                REQUIRE(a[i].tag.count("XT:A") == b[i].tag.count("XT:A"));
                if (a[i].tag.count("XT:A")) CHECK(tag_value(a[i], "XT:A") == tag_value(b[i], "XT:A"));
                REQUIRE(a[i].tag.count("X1:i") == b[i].tag.count("X1:i"));
                if (a[i].tag.count("X1:i"))
                    CHECK(std::stoi(tag_value(a[i], "X1:i")) <= std::stoi(tag_value(b[i], "X1:i")));
            }
        }
    }
}

TEST_CASE("aln_meth: the records do not depend on the thread count")
{
    // 192 distinct reads: three of the 64-read chunks the search threads claim, so -t 3 has work
    // for every thread
    std::vector<std::string> reads;
    for (int i = 0; i < 192; ++i) reads.push_back(conv(ref().c1.substr(15 * i, 36), 'C', 'T'));
    const std::string fq = write_fq("threads.fq", reads);
    run_aln({"--meth", "-t", "1"}, {fq});
    const std::string one = slurp_out();
    run_aln({"--meth", "-t", "3"}, {fq});
    const std::string three = slurp_out();
    // the @PG lines name the thread count; compare the records
    auto body = [](const std::string &s) {
        std::string b;
        std::stringstream ss(s);
        for (std::string l; std::getline(ss, l);)
            if (l.compare(0, 3, "@PG") != 0) b += l + "\n";
        return b;
    };
    CHECK(body(one) == body(three));
}

TEST_CASE("aln_meth: an index built with --meth still aligns without --meth (stock records)")
{
    const std::string fq = write_fq("stock.fq", {ref().c1.substr(200, 40)});
    auto v = run_aln({}, {fq});
    REQUIRE(v.size() == 1);
    // an exact forward copy of c1[200, 240), unique in the reference: the stock record is known
    CHECK(v[0].flag == 0);
    CHECK(v[0].rname == "c1");
    CHECK(v[0].pos == 201);
    CHECK(v[0].cigar == "40M");
    CHECK(tag_value(v[0], "XT:A") == "U");
    CHECK(tag_value(v[0], "NM:i") == "0");
    CHECK(tag_value(v[0], "MD:Z") == "40");
    CHECK(has_tag(v[0], "XM:i"));
    CHECK(v[0].tag.count("XR:Z") == 0);
    CHECK(v[0].tag.count("XG:Z") == 0);
}

namespace {

// A single-end --meth run through the library, so the test hooks of aln_opt_t can be set. tweak,
// when given, adjusts the options last, before the --meth matrices are built.
std::string run_se_api(const std::string &fq, int share_dup_search, int batch_size, const char *chem_taps,
                       const std::string &mate = "", int barcode_len = 0,
                       const std::function<void(bwa_aln::aln_opt_t &, bwa_aln::aln_meth_opt_t &)> &tweak = {})
{
    namespace ba = bwa_aln;
    ba::aln_opt_t o;
    ba::aln_opt_init(&o);
    o.gap.mode |= barcode_len << 24; // -B, unchecked: the library entry points take any length
    o.share_dup_search = share_dup_search;
    o.batch_size = batch_size;
    o.gap.max_diff = 2;
    o.gap.fnr = -1.0;
    o.gap.seed_len = 1024;
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1;
    mo.m.meth_chem = chem_taps ? 1 : 0;
    mo.m.meth_scoring = chem_taps ? MEM_METH_SCORING_NEUTRAL : MEM_METH_SCORING_COLLAPSED;
    if (tweak) tweak(o, mo);
    ba::aln_meth_opt_finish(&mo);
    const std::string conv = ref().fa + ".meth";
    FMI_search fmi(conv.c_str());
    fmi.load_index(false, 1);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    o.meth = &mo;
    o.meth_ref = &mr;
    const std::string out_path = ref().dir + "/api.sam";
    ba::aln_out_t *out = ba::aln_out_open(out_path.c_str(), 0, 0, "", 1);
    REQUIRE(out != nullptr);
    if (mate.empty()) REQUIRE(ba::aln_run_se_meth(&o, bwt, fq.c_str(), out) == 0);
    else REQUIRE(ba::aln_run_pe_meth(&o, bwt, fq.c_str(), mate.c_str(), out) == 0);
    REQUIRE(ba::aln_out_close(out) == 0);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
    std::ifstream in(out_path);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

} // namespace

TEST_CASE("aln_meth: aln_run_pe_meth bounds the joined barcode to BWA_MAX_BCLEN")
{
    // main_aln limits -B to BWA_MAX_BCLEN / 2 with two read files, but aln_run_pe_meth is a
    // public entry point: two 40-base barcodes join to 80 bases, more than the buffer holds, and
    // the join keeps the first BWA_MAX_BCLEN.
    const int l_bc = 40;
    REQUIRE(2 * l_bc > BWA_MAX_BCLEN);
    std::vector<std::string> one, two;
    for (int i = 0; i < 5; ++i) {
        const int start = 100 + 300 * i;
        one.push_back(conv(ref().c1.substr(start, 90), 'C', 'T'));
        two.push_back(conv(aln_test::revcomp(ref().c1.substr(start + 150, 90)), 'C', 'T'));
    }
    std::stringstream sam(run_se_api(write_fq("bc-one.fq", one), 1, 0x40000, nullptr,
                                     write_fq("bc-two.fq", two), l_bc));
    int n_rec = 0;
    for (std::string l; std::getline(sam, l);) {
        if (l.empty() || l[0] == '@') continue;
        const int pair = n_rec / 2;
        ++n_rec;
        CAPTURE(pair);
        const size_t at = l.find("\tBC:Z:");
        REQUIRE(at != std::string::npos);
        const size_t st = at + 6, en = l.find('\t', st);
        const std::string bc = l.substr(st, en == std::string::npos ? std::string::npos : en - st);
        const std::string want = (one[pair].substr(0, l_bc) + two[pair].substr(0, l_bc)).substr(0, BWA_MAX_BCLEN);
        CHECK(bc == want); // both mates carry the same joined barcode
    }
    CHECK(n_rec == 10);
}

TEST_CASE("aln_meth: a repeat certificate's draws match per-copy searches at any thread count")
{
    // 96 copies of read_r (a repeat certificate under -R 5 and collapsed TAPS scoring). Without
    // duplicate sharing each copy is searched on its own and -t 4 splits them over threads: every
    // copy's primary and X0 must match the single-threaded run, and the shared search, whose first
    // copy makes the other copies' draws, must match both.
    const std::string fq = write_fq("cert-threads-api.fq", std::vector<std::string>(96, ref().read_r));
    auto run = [&](int share, int threads) {
        return run_se_api(fq, share, 0x40000, "taps", "", 0, [&](bwa_aln::aln_opt_t &o, bwa_aln::aln_meth_opt_t &mo) {
            o.gap.n_threads = threads;
            o.gap.max_top2 = 5;
            mo.m.meth_scoring = MEM_METH_SCORING_COLLAPSED;
        });
    };
    const std::string alone1 = run(0, 1);
    int n_rec = 0;
    std::istringstream sam(alone1);
    for (std::string line; std::getline(sam, line);) {
        if (line.empty() || line[0] == '@') continue;
        ++n_rec;
        CHECK(line.find("\tXT:A:R\t") != std::string::npos);
    }
    CHECK(n_rec == 96);
    CHECK(run(0, 4) == alone1);
    CHECK(run(1, 4) == alone1);
}

TEST_CASE("aln_meth: identical reads share a search and still draw their own main hit")
{
    // a batch of mostly duplicated reads, so the duplicate pass runs, with repeats (several best
    // hits) so the draw matters
    std::vector<std::string> reads;
    for (int k = 0; k < 40; ++k) {
        reads.push_back(ref().read_r);                                   // a read with 31 repeat loci
        reads.push_back(ref().read_v); // the neutral conversion split must replay per read
        reads.push_back(conv(ref().c1.substr(37 * (k % 20), 36), 'C', 'T'));
    }
    const std::string fq = write_fq("dups.fq", reads);
    for (const char *chem : {(const char *)nullptr, "taps"}) {
        const std::string shared = run_se_api(fq, 1, 0x40000, chem);
        const std::string alone = run_se_api(fq, 0, 0x40000, chem);
        CHECK(shared == alone);
        // and the result does not depend on the batch boundaries
        const std::string small = run_se_api(fq, 1, 7, chem);
        CHECK(small == alone);
    }
}

TEST_CASE("aln_meth: aln_opt_init clears the --meth and --known-snvs pointers of a reused aln_opt_t")
{
    namespace ba = bwa_aln;
    ba::aln_opt_t o;
    ba::aln_meth_opt_t mo;
    ba::aln_meth_ref_t mr;
    ba::ks_sites_t sites;
    ba::ks_windows_t windows;
    o.meth = &mo;
    o.meth_ref = &mr;
    o.known_snvs = &sites;
    o.ks_windows = &windows;
    ba::aln_opt_init(&o);
    CHECK(o.meth == nullptr);
    CHECK(o.meth_ref == nullptr);
    CHECK(o.known_snvs == nullptr);
    CHECK(o.ks_windows == nullptr);
}

TEST_CASE("aln_meth: a duplicate's search work is counted once, by the read it copies")
{
    // the stats line of a run (-v 4): SA lookups, windows scored, flushes
    auto work = [](const std::string &fq) {
        const int verbose = bwa_verbose;
        bwa_verbose = 4;
        std::string err;
        {
            bwa_tests::StderrCapture cap;
            run_se_api(fq, 1, 0x40000, nullptr);
            err = cap.text();
        }
        bwa_verbose = verbose;
        const size_t at = err.find("[M::aln] --meth read");
        REQUIRE(at != std::string::npos);
        REQUIRE(err.find("[M::aln] --meth read", at + 1) == std::string::npos); // one batch
        int n = 0;
        long lookups = 0, wrong = 0, scored = 0, dropped = 0, flushes = 0;
        REQUIRE(sscanf(err.c_str() + at, "[M::aln] --meth read %*d: %d reads, %ld SA lookups (%ld wrong-copy), "
                       "%ld unique windows scored (%ld dropped as unrepresentable), %ld flushes",
                       &n, &lookups, &wrong, &scored, &dropped, &flushes) == 6);
        return std::vector<long>{lookups, wrong, scored, dropped, flushes};
    };
    const std::string a = ref().read_r, b = conv(ref().c1.substr(500, 36), 'C', 'T');
    std::vector<std::string> dups;
    for (int k = 0; k < 20; ++k) { dups.push_back(a); dups.push_back(b); }
    const std::vector<long> once = work(write_fq("work_once.fq", {a, b}));
    CHECK(once[0] > 0);
    CHECK(work(write_fq("work_dups.fq", dups)) == once);
}

TEST_CASE("aln_meth: XM is built on the record's own contig when XA names another")
{
    std::string x = ref().c1.substr(2500, 50);
    int nc = 0;
    for (char c : x) nc += c == 'C';
    REQUIRE(nc > 3);
    auto v = run_aln({"--meth"}, {write_fq("xa_xm.fq", {conv(x, 'C', 'T')})});
    REQUIRE(v.size() == 1);
    CHECK(v[0].tag.count("XA:Z") == 1);
    const auto cpg=run_aln({"--meth=taps","--meth-context","cpg"},
                           {write_fq("xa-cpg.fq",{x})});
    REQUIRE(cpg.size()==1);
    const std::string &original=cpg[0].rname=="c1"?ref().c1:ref().c2;
    CHECK(tag_value(cpg[0],"XM:Z")==expected_xm(original,cpg[0].pos-1,x,true,true));
    CHECK(cpg[0].tag.count("XA:Z")==1);
    // the full payload, computed on the contig the record names
    REQUIRE(v[0].flag == 0);
    REQUIRE((v[0].rname == "c1" || v[0].rname == "c2"));
    const std::string &own = v[0].rname == "c1" ? ref().c1 : ref().c2;
    CHECK(tag_value(v[0], "XM:Z") == expected_xm(own, v[0].pos - 1, conv(x, 'C', 'T'), true, false));
}

TEST_CASE("aln_meth: jobs never allocate stock hit arrays, including immediate completion")
{
    namespace ba = bwa_aln;
    const std::string conv_prefix = ref().fa + ".meth";
    FMI_search fmi(conv_prefix.c_str());
    fmi.load_index(false, 1);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::gap_pool_t pool;
    ba::gap_init_pool(&pool, 2);
    ba::gap_opt_t *opt = ba::gap_init_opt();
    opt->fnr = -1; opt->max_diff = 0;
    ba::gap_job_t job = {};
    job.opt = *opt;
    job.stack = ba::gap_init_cstack(0, opt->max_gapo, opt->max_gape, opt, &pool);
    const unsigned char ambiguous[] = {4, 4, 4, 4};
    const unsigned char bases[] = {0, 1, 2, 3};
    job.len = 4;
    std::vector<ba::bwt_width_t> width(5);
    job.width = width.data();
    for (int i = 0; i < 100; ++i) {
        job.seq = i % 2 ? bases : ambiguous;
        const int done = ba::gap_job_start_meth(&job, bwt);
        CHECK(done == (i % 2 == 0));
        CHECK(job.aln == nullptr);
        CHECK(job.m_aln == 0);
        CHECK(job.n_aln == 0);
        // Also exercise cleanup of a started but abandoned job, not just normal completion.
        ba::gap_release_cstack(job.stack);
    }
    ba::gap_destroy_cstack(job.stack);
    CHECK(pool.n_alloc <= pool.max_free);
    ba::gap_destroy_pool(&pool);
    free(opt);
    ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: slot reuse handles mapped unmapped and early-complete reads")
{
    // Every read is distinct, so duplicate sharing collapses nothing and each read takes a search
    // slot of its own; mapped, early-complete (all but ten bases N) and mapped reads alternate, so
    // reused slots go from mapped to unmapped and from unmapped to mapped.
    std::vector<std::string> reads;
    for (int k = 0; k < 90; ++k) {
        reads.push_back(conv(ref().c1.substr(500 + k, 50), 'C', 'T'));
        reads.push_back(ref().c1.substr(1500 + k, 10) + std::string(40, 'N'));
        reads.push_back(conv(aln_test::revcomp(ref().c2.substr(600 + k, 50)), 'C', 'T'));
    }
    const std::string fq = write_fq("slot-reuse.fq", reads);
    auto check = [&](const std::vector<Rec> &records) {
        REQUIRE(records.size() == reads.size());
        for (size_t i = 0; i < records.size(); ++i) {
            CAPTURE(i);
            const int k = (int)(i / 3);
            CHECK(records[i].name == "r" + std::to_string(i));
            if (i % 3 == 1) {
                CHECK((records[i].flag & 4) != 0);
                CHECK(records[i].rname == "*");
                CHECK(tag_value(records[i], "XR:Z") == "CT");
                CHECK(records[i].tag.count("XM:Z") == 0);
                CHECK(records[i].tag.count("XG:Z") == 0);
            } else {
                const bool fwd = i % 3 == 0;
                CHECK(records[i].flag == (fwd ? 0 : 16));
                CHECK(records[i].rname == (fwd ? "c1" : "c2"));
                CHECK(records[i].pos == (fwd ? 501 : 601) + k);
                CHECK(records[i].cigar == "50M");
            }
        }
    };
    SUBCASE("three threads") { check(run_aln({"--meth", "-t", "3"}, {fq})); }
    SUBCASE("duplicate sharing off") {
        std::stringstream sam(run_se_api(fq, 0, 0x40000, nullptr));
        check(parse_records(sam));
    }
}

TEST_CASE("aln_meth: stock cost selects a lower reward refined CIGAR")
{
    const std::string fq = write_fq("cost-primary.fq", {ref().affine_read});
    // Independent oracle for the cheap placement: affine_cheap is the read without bases
    // [28, 33), so a 5I CIGAR is aM5I(55-a)M for each a where removing read[a, a+5) gives it.
    // The equivalent placements are equal-cost; the record takes the leftmost (the first a).
    const std::string &read = ref().affine_read;
    const std::string cheap = read.substr(0, 28) + read.substr(33);
    std::vector<std::string> cheap_cigars;
    for (int a = 1; a < 55; ++a)
        if (read.substr(0, a) + read.substr(a + 5) == cheap)
            cheap_cigars.push_back(std::to_string(a) + "M5I" + std::to_string(55 - a) + "M");
    REQUIRE(!cheap_cigars.empty());
    const std::string cheap_cigar = cheap_cigars.front();
    auto placed = [](const Rec &r, const char *contig, const std::string &cigar) {
        CHECK(r.flag == 0);
        CHECK(r.rname == contig);
        CHECK(r.pos == 1);
        CHECK(r.cigar == cigar);
    };
    for (bool nonstop : {false, true}) {
        std::vector<std::string> options = {"--meth=taps", "-n", "6", "-l", "1024",
                                            "-M", "6", "-O", "1", "-E", "1"};
        if (nonstop) options.push_back("-N");
        const auto hits = run_aln(options, {fq});
        REQUIRE(hits.size() == 1);
        placed(hits[0], "affine_cheap", cheap_cigar); // cost 5 vs 12, despite rewards 45 vs 52
        CHECK(tag_value(hits[0], "NM:i") == "5");
        CHECK(tag_value(hits[0], "MD:Z") == "55");
        CHECK(tag_value(hits[0], "X0:i") == "1");
        // Ordinary cost window ends at 11; -N also retains two worse-cost loci, the cost-12
        // mismatch placement and a shifted gapped placement, each scored along its search path.
        CHECK(tag_value(hits[0], "X1:i") == (nonstop ? "2" : "0"));
        CHECK(hits[0].mapq == (nonstop ? 20 : 37));
    }
    for (const auto &penalties : {std::vector<std::string>{"0","1","1"},
                                   std::vector<std::string>{"6","0","0"}}) {
        const auto zero = run_aln({"--meth=taps", "-n", "6", "-l", "1024",
                                   "-M", penalties[0], "-O", penalties[1], "-E", penalties[2]}, {fq});
        REQUIRE(zero.size()==1);
        if (penalties[0]=="0") {
            placed(zero[0], "affine_expensive", "60M");
            CHECK(tag_value(zero[0],"NM:i")=="2");
        } else {
            placed(zero[0], "affine_cheap", cheap_cigar);
            CHECK(tag_value(zero[0],"NM:i")=="5");
        }
        CHECK(zero[0].mapq==37);
    }
    // With expensive gaps the same refined candidates instead prefer two mismatches.
    const auto costly_gap = run_aln({"--meth=taps", "-n", "6", "-l", "1024",
                                    "-M", "3", "-O", "11", "-E", "4"}, {fq});
    REQUIRE(costly_gap.size() == 1);
    placed(costly_gap[0], "affine_expensive", "60M");
    CHECK(tag_value(costly_gap[0], "NM:i") == "2");
    CHECK(costly_gap[0].mapq == 37);
}

TEST_CASE("aln_meth: stock MAPQ mismatch limit unique and tied placements")
{
    const std::string exact = conv(ref().c1.substr(500, 50), 'C', 'T');
    auto unique = run_aln({"--meth", "-n", "2", "-l", "1024"},
                          {write_fq("mapq-unique.fq", {exact})});
    REQUIRE(unique.size() == 1);
    CHECK(tag_value(unique[0], "X0:i") == "1");
    CHECK(tag_value(unique[0], "X1:i") == "0");
    CHECK(unique[0].mapq == 37);
    std::string changed = exact;
    changed[25] = (changed[25] == 'A' ? 'G' : 'A');
    const auto limit = run_aln({"--meth", "-n", "1", "-l", "1024"},
                              {write_fq("mapq-limit.fq", {changed})});
    REQUIRE(limit.size() == 1);
    CHECK(tag_value(limit[0], "NM:i") == "1");
    CHECK(limit[0].mapq == 25);
    const auto tied = run_aln({"--meth", "-n", "2", "-l", "1024"},
                             {write_fq("mapq-tied.fq", {conv(ref().c1.substr(2500,50),'C','T')})});
    REQUIRE(tied.size() == 1);
    CHECK(tag_value(tied[0], "X0:i") == "2");
    CHECK(tied[0].mapq == 0);
}

TEST_CASE("aln_meth: a refined window over the read's -n limit is not a locus")
{
    // The converted search frees a read C over a reference T (read 1, OT), so it proposes windows
    // within -n converted differences whose original-reference alignment has more. Stock aln never
    // reports such a hit, and neither does --meth: the window does not map the read, count toward
    // X0/X1 or set the genomic MAPQ. The conversion-blind cap still counts one that is within -n
    // with the mirror cell free (s, below).
    uint32_t st = 8675309;
    auto flank = [&]() { return aln_test::lcg_dna(st, 100); };
    auto swap_ag = [](char c) { return c == 'A' ? 'G' : 'A'; };
    // r (26 bp; a fractional -n 0.04 allows 2 differences): its only locus has 4 read-C/reference-T
    // mismatches, spread out so that the refinement stays ungapped.
    std::string r = aln_test::lcg_dna(st, 26), r_over;
    for (int i : {4, 10, 16, 22}) r[i] = 'C';
    r_over = r;
    for (int i : {4, 10, 16, 22}) r_over[i] = 'T';
    // s (30 bp): 3 read-C/reference-T mismatches (cost 9) at one locus, a one-base deletion
    // (cost 11, one difference) at another.
    std::string s = aln_test::lcg_dna(st, 30), s_over;
    for (int i : {5, 14, 23}) s[i] = 'C';
    s[15] = 'A';
    s_over = s;
    for (int i : {5, 14, 23}) s_over[i] = 'T';
    const std::string s_gap = s.substr(0, 15) + "G" + s.substr(15);
    // u (30 bp): 2 genuine A/G mismatches (cost 6) at one locus, 3 read-C/reference-T mismatches
    // (cost 9, within the retained best + M) at another.
    std::string u = aln_test::lcg_dna(st, 30), u_near, u_over;
    for (int i : {3, 13, 26}) u[i] = 'C';
    u[8] = 'A'; u[20] = 'G';
    u_near = u; u_near[8] = swap_ag(u[8]); u_near[20] = swap_ag(u[20]);
    u_over = u;
    for (int i : {3, 13, 26}) u_over[i] = 'T';
    bwa_tests::TempDir tmp{"aln_meth_strict_n"}; // this case's index, reads and output
    // a unique basename: shared memory is looked up by basename, which the directory does not isolate
    const std::string dir = tmp.path(), fa = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(fa, {{"r_over", flank() + r_over + flank()},
                                            {"s_over", flank() + s_over + flank()},
                                            {"s_gap", flank() + s_gap + flank()},
                                            {"u_near", flank() + u_near + flank()},
                                            {"u_over", flank() + u_over + flank()}}));
    std::vector<std::string> index_args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : index_args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)index_args.size(), argv.data()) == 0);

    const std::string fq_r = write_fq_in(dir, "strict-n-r.fq", {r});
    // The fractional default (-n 0.04: 2 for 26 bp), an integer -n below 4, and -N: unmapped.
    for (const auto &options : {std::vector<std::string>{"--meth"},
                                std::vector<std::string>{"--meth", "-n", "3"},
                                std::vector<std::string>{"--meth", "-N"}}) {
        const auto v = run_aln(options, {fq_r}, fa, dir);
        REQUIRE(v.size() == 1);
        CHECK((v[0].flag & 4) != 0);
        CHECK(v[0].mapq == 0);
    }
    // Allowed 4 differences, the same window maps the read.
    const auto r4 = run_aln({"--meth", "-n", "4"}, {fq_r}, fa, dir);
    REQUIRE(r4.size() == 1);
    CHECK((r4[0].flag & 4) == 0);
    CHECK(r4[0].rname == "r_over");
    CHECK(r4[0].pos == 101);
    CHECK(r4[0].cigar == "26M");
    CHECK(tag_value(r4[0], "NM:i") == "4");

    // s: under -n 2 the cheaper 3-mismatch locus is dropped, so the gapped one is the unique hit;
    // under -n 3 the 3-mismatch locus is best and the gapped one is a retained competitor.
    const std::string fq_s = write_fq_in(dir, "strict-n-s.fq", {s});
    const auto s2 = run_aln({"--meth", "-n", "2"}, {fq_s}, fa, dir);
    REQUIRE(s2.size() == 1);
    CHECK(s2[0].rname == "s_gap");
    CHECK(s2[0].pos == 101); // the flank's 100 bp, then the planted G between s[14] (C) and s[15] (A)
    CHECK(s2[0].cigar == "15M1D15M");
    CHECK(tag_value(s2[0], "X0:i") == "1");
    CHECK(tag_value(s2[0], "X1:i") == "0");
    // the default --meth-mapq conversion-blind still counts the dropped locus: with the mirror
    // cell free its 3 mismatches cost nothing and it is within -n, so it beats the gapped hit (as
    // under collapsed) and the cap is 0; the genomic MAPQ is kept in YQ:i and under scoring
    CHECK(s2[0].mapq == 0);
    CHECK(tag_value(s2[0], "YQ:i") == "37");
    const auto s2_scoring = run_aln({"--meth", "--meth-mapq", "scoring", "-n", "2"}, {fq_s}, fa, dir);
    REQUIRE(s2_scoring.size() == 1);
    CHECK(s2_scoring[0].rname == "s_gap");
    CHECK(s2_scoring[0].mapq == 37);
    const auto s2_collapsed = run_aln({"--meth", "--meth-scoring", "collapsed", "-n", "2"}, {fq_s}, fa, dir);
    REQUIRE(s2_collapsed.size() == 1);
    CHECK(s2_collapsed[0].rname == "s_over"); // the oracle: collapsed keeps that locus, and prefers it
    const auto s3 = run_aln({"--meth", "-n", "3"}, {fq_s}, fa, dir);
    REQUIRE(s3.size() == 1);
    CHECK(s3[0].rname == "s_over");
    CHECK(tag_value(s3[0], "X0:i") == "1");
    CHECK(tag_value(s3[0], "X1:i") == "1");

    // u: the over-limit locus is within the retained cost window but does not count toward X1.
    const std::string fq_u = write_fq_in(dir, "strict-n-u.fq", {u});
    const auto u2 = run_aln({"--meth", "-n", "2"}, {fq_u}, fa, dir);
    REQUIRE(u2.size() == 1);
    CHECK(u2[0].rname == "u_near");
    CHECK(tag_value(u2[0], "NM:i") == "2");
    CHECK(tag_value(u2[0], "X0:i") == "1");
    CHECK(tag_value(u2[0], "X1:i") == "0");
    const auto u3 = run_aln({"--meth", "-n", "3"}, {fq_u}, fa, dir);
    REQUIRE(u3.size() == 1);
    CHECK(u3[0].rname == "u_near");
    CHECK(tag_value(u3[0], "X1:i") == "1");
}

TEST_CASE("aln_meth: the conversion-blind MAPQ takes each locus at its lowest mirror-free row")
{
    // A locus can hold several rows: search paths with a gap in different places. The genomic
    // search keeps the genomically cheapest (ties: the CIGAR); collapsed scoring, which the
    // conversion-blind cap matches, keeps the cheapest with the mirror cell (read C over reference
    // T) free. Read r (50 bp, read 1, unseeded) has p at offsets 16-18. Locus A is r with q in
    // place of p, one base longer, so deleting q[k] gives row Dk; B is the read's other locus.
    //   tie (p ACA, q ATAA, and a mismatch at offset 40): D1 and D2 cost 17 genomically, D1 with
    //     two mismatches, D2 with one and a mirror mismatch (mirror-free 14). The CIGAR tie-break
    //     keeps D1. B, a two-base deletion, costs 15: genomic MAPQ 23 (A within B + 3). With the
    //     mirror cell free A (14) beats B, so the cap is 0; collapsed places the read at A.
    //   replaced (p CAC, q TCTA): D0 costs 17 (two mismatches) and D3 20 (two mirror mismatches,
    //     mirror-free 14), so D0 replaces D3. B has four mismatches (12): genomic MAPQ 37 (A past
    //     B + 3). With the mirror cell free A (14) is within B + 3: the cap is collapsed's 23. At
    //     D0's mirror-free cost (17) A stays past B + 3 and the cap stays 37.
    // xa: A as the genomic search keeps it, in the scoring record's XA (none: past the cut)
    struct Case { const char *name, *p, *q; int mismatch_at; bool b_gapped; int scoring, blind; const char *at, *xa; };
    for (const Case &k : {Case{"tie", "ACA", "ATAA", 40, true, 23, 0, "A", "A,+101,17M1D33M,3;"},
                          Case{"replaced", "CAC", "TCTA", -1, false, 37, 23, "B", ""}}) {
        const std::string name = k.name;
        CAPTURE(name);
        uint32_t st = 20261123;
        auto flank = [&]() { return aln_test::lcg_dna(st, 100); };
        auto alt = [](char c) { return c == 'G' ? 'A' : 'G'; }; // never T: no mirror cell
        std::string r = aln_test::lcg_dna(st, 50);
        r.replace(16, 3, k.p);
        std::string a = r.substr(0, 16) + k.q + r.substr(19);
        if (k.mismatch_at >= 0) a[k.mismatch_at + 1] = alt(r[k.mismatch_at]); // A is one base longer
        std::string b = r;
        if (k.b_gapped) b.insert(30, std::string(1, alt(r[30])) + alt(alt(r[30])));
        else for (int i : {5, 25, 33, 44}) b[i] = alt(r[i]);
        bwa_tests::TempDir tmp{"aln_meth_blind_row"};
        const std::string dir = tmp.path(), fa = tmp.unique_file();
        REQUIRE(aln_test::write_test_fasta(fa, {{"A", flank() + a + flank()}, {"B", flank() + b + flank()}}));
        std::vector<std::string> index_args = {"index", "--meth", fa};
        std::vector<char *> argv;
        for (auto &arg : index_args) argv.push_back(&arg[0]);
        argv.push_back(nullptr);
        optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
        optreset = 1;
#endif
        REQUIRE(bwa_index((int)index_args.size(), argv.data()) == 0);
        const std::string fq = write_fq_in(dir, "blind-row.fq", {r});
        const std::vector<std::string> base = {"--meth", "-n", "5", "-l", "1024"};
        std::string raw; // the last run's SAM record, every field
        auto run = [&](std::vector<std::string> extra) {
            std::vector<std::string> args = base;
            args.insert(args.end(), extra.begin(), extra.end());
            const auto v = run_aln(args, {fq}, fa, dir);
            REQUIRE(v.size() == 1);
            std::ifstream in(dir + "/out.sam");
            for (std::string line; std::getline(in, line);) if (!line.empty() && line[0] != '@') raw = line;
            return v[0];
        };
        const Rec scoring = run({"--meth-mapq", "scoring"});
        const std::string scoring_raw = raw;
        CHECK(scoring.rname == "B");
        CHECK(scoring.mapq == k.scoring);
        CHECK((scoring.tag.count("XA:Z") ? scoring.tag.at("XA:Z") : std::string()) == k.xa); // D1, not D2
        const Rec blind = run({});
        CHECK(blind.rname == "B"); // placement is the genomic search's
        CHECK(blind.mapq == k.blind);
        CHECK(tag_value(blind, "YQ:i") == std::to_string(k.scoring));
        // the blind record is the scoring record apart from MAPQ and YQ:i: every other field (SEQ,
        // QUAL and the tags, XA included) is compared as written
        auto without_mapq_yq = [](const std::string &line) {
            std::vector<std::string> f;
            std::stringstream ss(line);
            for (std::string x; std::getline(ss, x, '\t');) f.push_back(x);
            REQUIRE(f.size() >= 11);
            f[4].clear();
            f.erase(std::remove_if(f.begin() + 11, f.end(), [](const std::string &t) { return t.compare(0, 5, "YQ:i:") == 0; }), f.end());
            return f;
        };
        CHECK(without_mapq_yq(raw) == without_mapq_yq(scoring_raw));
        const Rec collapsed = run({"--meth-scoring", "collapsed"});
        CHECK(collapsed.rname == k.at);
        CHECK(collapsed.mapq == 23);
    }
}

TEST_CASE("aln_meth: aln_meth_blind_view takes a hit at its moved row, else at its own row mirror-free")
{
    // The single-end cap and the shadow pairing read every hit through aln_meth_blind_view: a hit
    // listed in blind_alt (sorted by position, then strand) is taken at that row whole (cost,
    // mismatches, gaps, span); any other at its own row less its mirror mismatches.
    namespace ba = bwa_aln;
    ba::aln_meth_read_t r;
    auto alt = [](bwtint_t pos, int strand, int32_t span, int32_t cost, int n_mm, int n_gapo, int n_gape) {
        ba::aln_meth_blind_row_t b = ba::aln_meth_blind_row_t();
        b.pos = pos; b.strand = (uint8_t)strand; b.span = (uint16_t)span; b.cost = cost;
        b.n_mm = (uint8_t)n_mm; b.n_gapo = (uint8_t)n_gapo; b.n_gape = (uint8_t)n_gape;
        return b;
    };
    r.blind_alt = {alt(100, 0, 49, 14, 1, 1, 0), alt(100, 1, 52, 26, 1, 1, 1), alt(300, 0, 50, 6, 2, 0, 0)};
    ba::aln_meth_hit_t h = {};
    h.pos = 100; h.strand = 1; h.span = 50; h.cost = 30; h.n_mm = 3; h.n_gapo = 1; h.n_gape = 0; h.n_mirror = 1;
    const ba::aln_meth_blind_row_t moved = ba::aln_meth_blind_view(r, h, 3);
    CHECK(moved.pos == 100); CHECK((int)moved.strand == 1);
    CHECK(moved.span == 52); CHECK(moved.cost == 26);
    CHECK((int)moved.n_mm == 1); CHECK((int)moved.n_gapo == 1); CHECK((int)moved.n_gape == 1);
    h.pos = 200; // not listed: its own row, mirror-free
    const ba::aln_meth_blind_row_t own = ba::aln_meth_blind_view(r, h, 3);
    CHECK(own.pos == 200); CHECK((int)own.strand == 1);
    CHECK(own.span == 50); CHECK(own.cost == 27);
    CHECK((int)own.n_mm == 2); CHECK((int)own.n_gapo == 1); CHECK((int)own.n_gape == 0);
    h.pos = 300; h.strand = 1; // listed only on the other strand
    CHECK(ba::aln_meth_blind_view(r, h, 3).cost == 27);
}

TEST_CASE("aln_meth: default plain-meth locus bound fits the pairing occurrence limit"
          * doctest::test_suite("unit/aln_meth"))
{
    // Plain --meth only: one SA row can give at most 2T+1 starts, with T the gap-base limit.
    // This guards the default relationship, not the proof of that bound or --known-snvs extras.
    namespace ba = bwa_aln;
    const ba::aln_meth_opt_t mo;
    auto *gap = ba::gap_init_opt();
    auto *pe = ba::bwa_init_pe_opt();
    const int64_t lookups = std::max<int64_t>(0, (int64_t)mo.p_best + mo.p_second);
    const int64_t starts = 2 * ((int64_t)gap->max_gapo + gap->max_gape) + 1;
    CHECK(lookups * starts <= pe->max_occ);
    free(pe);
    free(gap);
}

TEST_CASE("aln_meth: the conversion-blind strata are collapsed's selection, locus by locus")
{
    // A property test of the conversion-blind strata: on a seeded synthetic reference, the strata
    // a genomic search builds with the mirror cell freed (blind_best, blind_c1, blind_c2, and each
    // locus within them: a hit at its mirror-free row, aln_meth_blind_view, or a blind_rows row)
    // must be what collapsed scoring, which frees the mirror cell itself, selects: its best, c1,
    // c2, each hit's cost, mismatches, gaps and span, and its main hit (blind_pick, the locus
    // blind_main draws among the mirror-free best loci with the read's seed). Each family is a 50-base
    // segment whose read 1 keeps some Cs; its copies carry mirror cells (a T under a kept C), real
    // mismatches and one-base gaps. Planted families: a one-gap best with a mirror-free best and a locus only
    // the mirror-free cut keeps, three best loci with a gapped mirror locus, and a copy past the
    // genomic cut. Reads where a search stops on -R are skipped: past such a stop the second
    // stratum is partial, as in stock aln. So are reads whose strata the stock cuts may have
    // pruned (blind_incomplete: their cap is 0). The hits compared are those the paired-end shadow
    // pairing keeps (aln_meth_blind_selected: within the mirror-free cut and, under the cuts, the
    // mirror-free ceiling). Every random value is drawn into a local first, so the
    // reference does not depend on the compiler's argument evaluation order.
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"aln_meth_blind_strata"};
    // a unique basename: shared memory is looked up by basename, which the directory does not isolate
    const std::string fa = tmp.unique_file();
    uint32_t st = 3;
    const int len = 50;
    auto rnd = [&](int n) { st = st * 1103515245u + 12345u; return (int)((st >> 8) % (uint32_t)n); };
    auto alt = [](char c) { return c == 'G' ? 'A' : 'G'; }; // never T: cannot match a converted C
    auto convert = [](std::string s, const std::set<int> &keep) {
        for (int i = 0; i < (int)s.size(); ++i)
            if (s[i] == 'C' && !keep.count(i)) s[i] = 'T';
        return s;
    };
    // A copy of seg: a T under each position of mirror, a mismatch against the read at each of
    // real (read is seg converted, so the substitute is never T and never C), then one gap at
    // gap_at (del: the copy lacks a base, so the read has an insertion; ins: the copy has one more).
    auto copy_of = [&](std::string seg, const std::set<int> &mirror, const std::set<int> &real, int gap_at, bool del) {
        const std::string read = convert(seg, {});
        for (int p : mirror) seg[p] = 'T';
        for (int p : real) seg[p] = alt(read[p]);
        if (gap_at >= 0) {
            if (del) seg.erase(gap_at, 1);
            else seg.insert(gap_at, 1, alt(seg[gap_at]));
        }
        return seg;
    };
    // A segment with Cs at the positions of meth (the methylated Cs a read can keep).
    auto segment = [&](const std::set<int> &meth) {
        std::string s = aln_test::lcg_dna(st, len);
        for (int p : meth) s[p] = 'C';
        return s;
    };
    // Distinct positions in [lo, hi) outside avoid.
    auto positions = [&](int n, int lo, int hi, const std::set<int> &avoid) {
        std::set<int> out;
        while ((int)out.size() < n) {
            const int p = lo + rnd(hi - lo);
            if (!avoid.count(p)) out.insert(p);
        }
        return out;
    };
    std::vector<std::pair<std::string, std::string>> contigs;
    std::vector<std::string> reads;
    auto family = [&](const std::vector<std::string> &copies) {
        std::string c = aln_test::lcg_dna(st, 80);
        for (const auto &k : copies) {
            const int spacer = 60 + rnd(60);
            c += k + aln_test::lcg_dna(st, spacer);
        }
        contigs.emplace_back("f" + std::to_string(contigs.size()), c);
    };
    {   // a one-gap best, a mirror-free best (three mismatches and a mirror), and a four-mismatch
        // locus only the mirror-free cut keeps
        const std::set<int> meth = {12};
        const std::string seg = segment(meth);
        const std::set<int> three = positions(3, 0, len, meth);
        const std::set<int> four = positions(4, 0, len, meth);
        family({copy_of(seg, {}, {}, 25, true), copy_of(seg, meth, three, -1, false), copy_of(seg, {}, four, -1, false)});
        reads.push_back(convert(seg, meth));
    }
    {   // three loci at 12, one at genomic 14 / mirror-free 11, one at 14
        const std::set<int> meth = {12};
        const std::string seg = segment(meth);
        std::vector<std::string> copies;
        for (int k = 0; k < 3; ++k) {
            const std::set<int> four = positions(4, 0, len, meth);
            copies.push_back(copy_of(seg, {}, four, -1, false));
        }
        copies.push_back(copy_of(seg, meth, {}, 30, true));
        const std::set<int> one = positions(1, 0, len, meth);
        copies.push_back(copy_of(seg, {}, one, 30, true));
        family(copies);
        reads.push_back(convert(seg, meth));
    }
    {   // a copy past the genomic cut, reached after the best
        const std::set<int> meth = {20};
        const std::string seg = segment(meth);
        const std::set<int> one = positions(1, 0, len, meth);
        family({seg, copy_of(seg, meth, one, -1, false)});
        reads.push_back(convert(seg, meth));
    }
    for (int f = 0; f < 24; ++f) {
        const int n_meth = 1 + rnd(3);
        const std::set<int> meth = positions(n_meth, 5, len - 5, {});
        const std::string seg = segment(meth);
        std::vector<std::string> copies;
        const int n_copies = 2 + rnd(6);
        for (int k = 0; k < n_copies; ++k) {
            std::set<int> mirror;
            for (int p : meth)
                if (rnd(3) == 0) mirror.insert(p);
            const int gap = rnd(10);
            const int n_real = rnd(5);
            const std::set<int> real = positions(n_real, 0, len, meth);
            const int gap_at = gap < 3 ? 15 + rnd(20) : -1;
            copies.push_back(copy_of(seg, mirror, real, gap_at, gap == 0));
        }
        family(copies);
        reads.push_back(convert(seg, meth));
        std::set<int> some;
        for (int p : meth)
            if (rnd(2)) some.insert(p);
        reads.push_back(convert(seg, some));
    }
    REQUIRE(aln_test::write_test_fasta(fa, contigs));
    std::vector<std::string> args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &s : args) argv.push_back(&s[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    FMI_search fmi((fa + ".meth").c_str());
    fmi.load_index(false, 1, true, BWAMEM_HUGETLB_OFF, false);
    auto *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    const auto fq = write_fq_in(tmp.path(), "blind-strata.fq", reads);
    const int n_reads = (int)reads.size();
    auto *opt = ba::gap_init_opt();
    opt->fnr = -1; opt->max_diff = 5;
    // the default penalties; M=1, O=3, E=1, where gaps are cheap against mismatches; and M=5, O=3,
    // E=1, where a mismatch costs more than a gap open
    long compared = 0, with_blind_rows = 0, with_moved_row = 0, with_other_main = 0;
    for (const auto &pen : {std::vector<int>{3, 11, 4}, std::vector<int>{1, 3, 1}, std::vector<int>{5, 3, 1}})
        for (int max_top2 : {30, 2})
            for (int seed_len : {1024, 20}) {
                CAPTURE(pen[0]); CAPTURE(max_top2); CAPTURE(seed_len);
                opt->s_mm = pen[0]; opt->s_gapo = pen[1]; opt->s_gape = pen[2];
                opt->max_top2 = max_top2; opt->seed_len = seed_len;
                // 0: genomic, conversion-blind; 1: collapsed; 2: genomic, scoring
                std::vector<ba::aln_meth_read_t> res[3];
                for (int mode = 0; mode < 3; ++mode) {
                    ba::aln_meth_opt_t mo;
                    mo.m.meth_mode = 1;
                    mo.m.meth_scoring = mode == 1 ? MEM_METH_SCORING_COLLAPSED : MEM_METH_SCORING_GENOMIC;
                    mo.m.meth_mapq = mode == 0 ? MEM_METH_MAPQ_CONVERSION_BLIND : MEM_METH_MAPQ_SCORING;
                    ba::aln_meth_opt_finish(&mo);
                    auto *input = ba::bwa_seq_open(fq.c_str());
                    int n = 0;
                    auto *seqs = ba::bwa_read_seq(input, n_reads, &n, BWA_MODE_COMPREAD, 0);
                    REQUIRE(n == n_reads);
                    res[mode].resize(n);
                    ba::aln_dup_state_t dup;
                    ba::aln_meth_search_batch(bwt, &mr, &mo, n, seqs, opt, 1, 1, 0, 1, 1000, &dup, res[mode].data());
                    ba::bwa_free_read_seq(n, seqs);
                    ba::bwa_seq_close(input);
                }
                for (int i = 0; i < n_reads; ++i) {
                    CAPTURE(i);
                    const ba::aln_meth_read_t &g = res[0][i], &c = res[1][i], &s = res[2][i];
                    // conversion-blind changes no genomic result: the same loci, CIGARs, counts and
                    // flags as --meth-mapq scoring
                    using Hit = std::tuple<int, int, int, bwtint_t, int32_t, int, int, int, int, int,
                                           std::vector<uint32_t>>;
                    auto hits = [](const ba::aln_meth_read_t &r) {
                        std::vector<Hit> v;
                        for (const auto &h : r.hits) {
                            const uint32_t *cig = ba::aln_meth_hit_cigar(r, h);
                            v.emplace_back(h.rid, h.hyp, h.strand, h.pos, h.cost, h.span, h.n_mm, h.n_gapo, h.n_gape,
                                           h.n_mirror, std::vector<uint32_t>(cig, cig + h.n_cig));
                        }
                        return v;
                    };
                    CHECK(hits(g) == hits(s));
                    CHECK(g.c1 == s.c1);
                    CHECK(g.c2 == s.c2);
                    CHECK(g.flags == s.flags);
                    CHECK(g.main == s.main);
                    if (g.flags || c.flags || g.blind_incomplete) continue;
                    if (g.c1 > max_top2 || c.c1 > max_top2 || g.blind_c1 > max_top2) continue;
                    const bool gape = opt->mode & BWA_MODE_GAPE;
                    // each locus: (strand, position) -> (cost, mismatches, gap opens, extensions, span)
                    using Row = std::tuple<int64_t, int, int, int, int>;
                    std::map<std::pair<int, bwtint_t>, Row> cand, want;
                    for (const auto &h : g.hits) {
                        if (!ba::aln_meth_blind_selected(g, h, opt->s_mm, gape)) continue;
                        const ba::aln_meth_blind_row_t m = ba::aln_meth_blind_view(g, h, opt->s_mm);
                        cand[{m.strand, m.pos}] = Row{m.cost, m.n_mm, m.n_gapo, m.n_gape, m.span};
                        with_moved_row += m.cost != (int64_t)h.cost - (int64_t)opt->s_mm * h.n_mirror;
                    }
                    for (const auto &b : g.blind_rows) {
                        CHECK(cand.count({b.strand, b.pos}) == 0); // a hit is never a blind row
                        cand[{b.strand, b.pos}] = Row{b.cost, b.n_mm, b.n_gapo, b.n_gape, b.span};
                    }
                    const std::map<std::pair<int, bwtint_t>, Row> &blind = cand;
                    int64_t c_best = INT64_MAX;
                    for (const auto &h : c.hits) {
                        want[{h.strand, h.pos}] = Row{h.cost, h.n_mm, h.n_gapo, h.n_gape, h.span};
                        c_best = std::min(c_best, (int64_t)h.cost);
                    }
                    CHECK(g.blind_best == c_best);
                    CHECK(g.blind_c1 == c.c1);
                    CHECK(g.blind_c2 == c.c2);
                    CHECK((int64_t)g.blind_c1 + g.blind_c2 == (int64_t)blind.size());
                    CHECK(blind == want);
                    // collapsed's main hit is the conversion-blind draw: the loci at the best
                    // mirror-free cost, in collapsed's order, drawn with the read's seed
                    if (c.main >= 0) {
                        REQUIRE((size_t)c.main < c.hits.size());
                        REQUIRE(g.blind_main >= 0);
                        CHECK(g.blind_main < c.c1);
                        const ba::aln_meth_blind_row_t &bm = g.blind_pick;
                        const ba::aln_meth_hit_t &cm = c.hits[c.main];
                        CHECK(bm.rid == cm.rid);
                        CHECK((int)bm.hyp == (int)cm.hyp);
                        CHECK((int)bm.strand == (int)cm.strand);
                        CHECK(bm.pos == cm.pos);
                        // and the record copied is collapsed's row there, not just its locus
                        CHECK((int64_t)bm.cost == (int64_t)cm.cost);
                        CHECK((int)bm.span == (int)cm.span);
                        CHECK((int)bm.n_mm == (int)cm.n_mm);
                        CHECK((int)bm.n_gapo == (int)cm.n_gapo);
                        CHECK((int)bm.n_gape == (int)cm.n_gape);
                        if (g.main >= 0) {
                            REQUIRE((size_t)g.main < g.hits.size());
                            const auto &gm = g.hits[g.main];
                            with_other_main += bm.pos != gm.pos || bm.strand != gm.strand;
                        } else ++with_other_main;
                    } else CHECK(g.blind_main < 0);
                    ++compared;
                    with_blind_rows += !g.blind_rows.empty();
                }
                for (auto &v : res) v.clear();
            }
    // the test compares most reads, some through rows only the mirror-free strata keep, some
    // through a hit whose lowest mirror-free row is not its genomic row, and some whose collapsed
    // main hit is not the genomic one
    CHECK(compared > 12 * 30);
    CHECK(with_blind_rows > 0);
    CHECK(with_moved_row > 0);
    CHECK(with_other_main > 0); // collapsed draws a main hit the genomic search does not
    free(opt);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
}

// --meth-mapq conversion-blind changes only MAPQ and YQ:i: every other field of each record, mate
// fields and tags included, is the --meth-mapq scoring run's.
static void check_blind_only_mapq(const std::vector<Rec> &blind, const std::vector<Rec> &scoring)
{
    REQUIRE(blind.size() == scoring.size());
    auto tags = [](const Rec &r) {
        std::vector<std::string> v;
        for (const std::string &t : r.raw_tags)
            if (t.compare(0, 5, "YQ:i:") != 0) v.push_back(t);
        return v;
    };
    for (size_t i = 0; i < blind.size(); ++i) {
        CAPTURE(blind[i].name);
        CHECK(blind[i].name == scoring[i].name);
        CHECK(blind[i].flag == scoring[i].flag);
        CHECK(blind[i].rname == scoring[i].rname);
        CHECK(blind[i].pos == scoring[i].pos);
        CHECK(blind[i].cigar == scoring[i].cigar);
        CHECK(blind[i].seq == scoring[i].seq);
        CHECK(blind[i].qual == scoring[i].qual);
        CHECK(blind[i].rnext == scoring[i].rnext);
        CHECK(blind[i].pnext == scoring[i].pnext);
        CHECK(blind[i].tlen == scoring[i].tlen);
        CHECK(tags(blind[i]) == tags(scoring[i]));
    }
}

// --meth-mapq conversion-blind observes collapsed scoring: each mapped record has the lower of the
// scoring and collapsed MAPQs where collapsed places it at the same position and strand, else 0.
// The three runs are of the same input, so their records come in the same order.
static void check_blind_observes_collapsed(const std::vector<Rec> &blind, const std::vector<Rec> &scoring,
                                           const std::vector<Rec> &collapsed)
{
    REQUIRE(blind.size() == scoring.size());
    REQUIRE(blind.size() == collapsed.size());
    // These fixtures have no known sites: only MAPQ and YQ:i may differ, even on unmapped reads.
    auto without_mapq_yq = [](const Rec &r) {
        REQUIRE(r.raw_fields.size() >= 11);
        auto fields = r.raw_fields;
        fields[4].clear();
        fields.erase(std::remove_if(fields.begin() + 11, fields.end(), [](const std::string &tag) {
            return tag.compare(0, 5, "YQ:i:") == 0;
        }), fields.end());
        return fields;
    };
    for (size_t i = 0; i < blind.size(); ++i) {
        const Rec &b = blind[i], &s = scoring[i], &c = collapsed[i];
        CAPTURE(b.name); CAPTURE(b.flag); CAPTURE(s.mapq); CAPTURE(c.rname); CAPTURE(c.pos); CAPTURE(c.mapq);
        CHECK(without_mapq_yq(b) == without_mapq_yq(s));
        REQUIRE(b.name == c.name);
        // the ends of a pair share a QNAME: the collapsed record must be the same end (read 1 / 2)
        REQUIRE((b.flag & 0xC0) == (c.flag & 0xC0));
        if (b.flag & 0x4) continue;
        const bool same = b.rname == c.rname && b.pos == c.pos && (b.flag & 0x10) == (c.flag & 0x10);
        CHECK(b.mapq == (same ? std::min(s.mapq, c.mapq) : 0));
    }
}

TEST_CASE("aln_meth: conversion-blind rows retain collapsed-only placements")
{
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    auto *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    opt->fnr = -1; opt->max_diff = 0; opt->max_gapo = 0;
    opt->seed_len = 1024; opt->max_top2 = 1000;
    const auto fq = write_fq("collapsed-only.fq", {ref().read_r});
    ba::aln_meth_read_t result[2];
    for (int mode = 0; mode < 2; ++mode) {
        ba::aln_meth_opt_t mo;
        mo.m.meth_mode = 1;
        mo.m.meth_scoring = mode ? MEM_METH_SCORING_COLLAPSED : MEM_METH_SCORING_GENOMIC;
        mo.m.meth_mapq = mode ? MEM_METH_MAPQ_SCORING : MEM_METH_MAPQ_CONVERSION_BLIND;
        ba::aln_meth_opt_finish(&mo);
        auto *input = ba::bwa_seq_open(fq.c_str());
        int n = 0;
        auto *seqs = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
        REQUIRE(n == 1);
        ba::aln_dup_state_t dup;
        ba::aln_meth_search_batch(bwt, &mr, &mo, n, seqs, opt, 1, 1, 0, 1, 1000, &dup, &result[mode]);
        ba::bwa_free_read_seq(n, seqs);
        ba::bwa_seq_close(input);
    }
    REQUIRE(result[0].flags == 0);
    REQUIRE(result[1].flags == 0);
    REQUIRE(result[0].hits.empty());
    REQUIRE(result[1].c1 == 31);
    REQUIRE(result[1].main >= 0);
    REQUIRE((size_t)result[1].main < result[1].hits.size());
    CHECK(result[0].blind_partial == 0);
    CHECK(result[0].blind_incomplete == 0);
    CHECK(result[0].blind_best == 0);
    CHECK(result[0].blind_c1 == result[1].c1);
    CHECK(result[0].blind_c2 == result[1].c2);
    using Key = std::tuple<int, int, int, bwtint_t, int64_t, int, int, int, int>;
    std::set<Key> blind, want;
    for (const auto &b : result[0].blind_rows)
        blind.emplace(b.rid, (int)b.hyp, (int)b.strand, b.pos, b.cost, b.n_mm, b.n_gapo, b.n_gape, b.span);
    for (const auto &h : result[1].hits)
        want.emplace(h.rid, (int)h.hyp, (int)h.strand, h.pos, h.cost, h.n_mm, h.n_gapo, h.n_gape, h.span);
    CHECK(blind == want);
    REQUIRE(result[0].blind_main >= 0);
    const auto &picked = result[0].blind_pick;
    const auto &main = result[1].hits[result[1].main];
    CHECK(picked.rid == main.rid);
    CHECK((int)picked.hyp == (int)main.hyp);
    CHECK((int)picked.strand == (int)main.strand);
    CHECK(picked.pos == main.pos);
    free(opt);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: the conversion-blind pair MAPQ is collapsed's pairing's, capped at the genomic one")
{
    // Pairing's MAPQ depends on where the ends start: an end it moves gets at most the pair's MAPQ,
    // an end it leaves can get more (the sum of the ends', or the pair's plus 7 for an end of MAPQ
    // 0), and two moved ends get the pair's less 20. Collapsed scoring starts each end at its own
    // draw among the loci tied with the mirror cell (read 1 C over reference T, read 2 G over A)
    // free, which the genomic draw does not see, so the conversion-blind cap must pair from there.
    // Each pair has a home contig (read 1's segment, read 2's 300 bases on) and copies of a segment
    // on contigs of their own: exact (a genomic tie), or with a T under the read's kept C (one
    // mismatch genomically, none mirror-free). Sixteen copies of each pair draw with sixteen seeds.
    //   tie:  read 2 has an exact and a mirror copy (genomic MAPQ 0, collapsed 0). Where collapsed
    //         starts read 2 off home pairing moves it there: 29, where the genomic pair has 36.
    //   low:  read 2 has a mirror copy (genomic 23, collapsed 0): likewise 29 where the genomic has 60.
    //   both: each read has a mirror copy. Where collapsed starts both off home both move: 9, where
    //         the genomic pair has 46 (pairing from the genomic starts, both ends capped at 0, gave 0).
    // -A: no insert-size estimate (-a bounds the pairs), so no mate rescue either.
    bwa_tests::TempDir tmp{"aln_meth_blind_pair"};
    const std::string dir = tmp.path(), fa = tmp.unique_file();
    uint32_t st = 20261123;
    auto dna = [&](int n) { return aln_test::lcg_dna(st, n); };
    // read 1 keeps the C at offset 12 of its segment, read 2 the C at offset 20 of its segment
    // (read 2 reads the reverse strand: a kept G)
    std::vector<std::pair<std::string, std::string>> contigs;
    std::vector<std::string> r1, r2, names;
    auto add = [&](const std::string &name, bool dup2, bool mirror1, bool mirror2) {
        std::string s1 = dna(40), mid = dna(260), s2 = dna(40);
        s1[12] = 'C'; s2[20] = 'C';
        const std::string head = dna(100), tail = dna(100);
        contigs.emplace_back(name, head + s1 + mid + s2 + tail);
        auto copy = [&](const std::string &suffix, std::string seg, int t_at) {
            if (t_at >= 0) seg[t_at] = 'T';
            const std::string before = dna(100), after = dna(100);
            contigs.emplace_back(name + suffix, before + seg + after);
        };
        if (dup2) copy("_dup2", s2, -1);
        if (mirror1) copy("_mir1", s1, 12);
        if (mirror2) copy("_mir2", s2, 20);
        std::string a = conv(s1, 'C', 'T');
        a[12] = 'C';
        std::string b = conv(aln_test::revcomp(s2), 'G', 'A');
        b[19] = 'G'; // offset 20 of s2, read from the other end
        for (int k = 0; k < 16; ++k) {
            r1.push_back(a); r2.push_back(b);
            names.push_back(name + std::to_string(k));
        }
    };
    add("tie", true, false, true);
    add("low", false, false, true);
    add("both", false, true, true);
    REQUIRE(aln_test::write_test_fasta(fa, contigs));
    std::vector<std::string> index_args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : index_args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)index_args.size(), argv.data()) == 0);
    auto fq = [&](const std::string &file, const std::vector<std::string> &reads) {
        const std::string path = dir + "/" + file;
        std::ofstream out(path);
        for (size_t i = 0; i < reads.size(); ++i)
            out << '@' << names[i] << '\n' << reads[i] << "\n+\n" << std::string(reads[i].size(), 'I') << '\n';
        return path;
    };
    const std::string fq1 = fq("pair1.fq", r1), fq2 = fq("pair2.fq", r2);
    auto run = [&](std::vector<std::string> extra) {
        std::vector<std::string> args = {"--meth", "-A"};
        args.insert(args.end(), extra.begin(), extra.end());
        return run_aln(args, {fq1, fq2}, fa, dir);
    };
    const auto scoring = run({"--meth-mapq", "scoring"});
    const auto blind = run({});
    const auto collapsed = run({"--meth-scoring", "collapsed"});
    REQUIRE(blind.size() == 2 * names.size());
    REQUIRE(blind.size() == scoring.size());
    REQUIRE(blind.size() == collapsed.size());
    check_blind_only_mapq(blind, scoring); // placement is the genomic search's
    check_blind_observes_collapsed(blind, scoring, collapsed);
    // each shape, as (pair, genomic MAPQ, conversion-blind MAPQ) of some record
    std::set<std::tuple<std::string, int, int>> seen;
    for (size_t i = 0; i < blind.size(); ++i)
        seen.emplace(blind[i].name.substr(0, blind[i].name.find_first_of("0123456789")), scoring[i].mapq, blind[i].mapq);
    CHECK(seen.count({"tie", 36, 29}) == 1);
    CHECK(seen.count({"low", 60, 29}) == 1);
    CHECK(seen.count({"both", 46, 9}) == 1);
}

TEST_CASE("aln_meth: the conversion-blind pair MAPQs are collapsed's, capped at the genomic ones, on random families")
{
    // A property test of the paired conversion-blind cap: on a seeded synthetic reference, each
    // record's conversion-blind MAPQ is the lower of its genomic and collapsed MAPQs where collapsed
    // places the end at the same position and strand, else 0 (check_blind_observes_collapsed), and
    // conversion-blind changes nothing else. Each family is a fragment on a home contig: read 1's
    // 40-base segment, a gap, read 2's segment. Its copies, on the same contig past a spacer, are
    // of either segment alone or of the whole fragment with a gap of another length (a suboptimal
    // pair), and carry mirror cells (a T under a C a read keeps), real mismatches or neither, as
    // can read 1's segment at home. Read 2's segment at home can carry two real mismatches, with a
    // mirror copy on a contig of its own (an improper pair under collapsed, which rescues read 2
    // home). Each family gives a few pairs, keeping some of the segments' Cs, some repeated (a
    // duplicate draws with its own seed). Plain pairs on contigs of their own give collapsed an
    // insert size too. Runs with an insert-size estimate
    // (collapsed's own) and mate rescue (collapsed's is rerun for the cap), and with -A. Every
    // random value is drawn into a local first, so the reference does not depend on the compiler's
    // argument evaluation order.
    bwa_tests::TempDir tmp{"aln_meth_blind_pairs"};
    const std::string dir = tmp.path(), fa = tmp.unique_file();
    uint32_t st = 3;
    const int len = 40;
    auto rnd = [&](int n) { st = st * 1103515245u + 12345u; return (int)((st >> 8) % (uint32_t)n); };
    auto alt = [](char c) { return c == 'G' ? 'A' : 'G'; }; // never T: cannot match a converted C
    // Distinct positions in [lo, hi) outside avoid.
    auto positions = [&](int n, int lo, int hi, const std::set<int> &avoid) {
        std::set<int> out;
        while ((int)out.size() < n) {
            const int p = lo + rnd(hi - lo);
            if (!avoid.count(p)) out.insert(p);
        }
        return out;
    };
    // seg with a T under each position of mirror and, at each of real, a base the read cannot match
    auto copy_of = [&](std::string seg, const std::set<int> &meth, const std::set<int> &mirror, const std::set<int> &real) {
        for (int p : mirror) seg[p] = 'T';
        for (int p : real) seg[p] = meth.count(p) ? 'A' : alt(seg[p] == 'C' ? 'T' : seg[p]);
        return seg;
    };
    std::vector<std::pair<std::string, std::string>> contigs;
    std::vector<std::string> r1, r2, names;
    for (int f = 0; f < 30; ++f) {
        // the Cs a read can keep: in read 1's segment (top strand), and in read 2's (a kept G)
        const int n_meth1 = 1 + rnd(2), n_meth2 = 1 + rnd(2);
        const std::set<int> meth1 = positions(n_meth1, 5, len - 5, {});
        const std::set<int> meth2 = positions(n_meth2, 5, len - 5, {});
        std::string s1 = aln_test::lcg_dna(st, len);
        std::string s2 = aln_test::lcg_dna(st, len);
        for (int p : meth1) s1[p] = 'C';
        for (int p : meth2) s2[p] = 'C';
        const int gap = 180 + rnd(120);
        const std::string mid = aln_test::lcg_dna(st, gap);
        // read 1's segment at home: as the read has it, with a T under a kept C, or with two real
        // mismatches (then a copy can be the genomic tie of home that is past collapsed's cut)
        const int home = rnd(3);
        std::string h1 = s1;
        if (home == 1) h1 = copy_of(s1, meth1, {*meth1.begin()}, {});
        else if (home == 2) {
            const std::set<int> two = positions(2, 0, len, meth1);
            h1 = copy_of(s1, meth1, {}, two);
        }
        // read 2's at home: as the read has it, or (in a third of the families) with two real
        // mismatches and a copy on a contig of its own with a T under each C read 2 can keep (its
        // collapsed best, with home past collapsed's cut: an improper pair, whose read 2 collapsed
        // rescues home)
        const int home2 = rnd(3);
        std::string h2 = s2;
        if (home2 == 2) {
            const std::set<int> two = positions(2, 0, len, meth2);
            h2 = copy_of(s2, meth2, {}, two);
            const std::string before = aln_test::lcg_dna(st, 100), after = aln_test::lcg_dna(st, 100);
            contigs.emplace_back("m" + std::to_string(f), before + copy_of(s2, meth2, meth2, {}) + after);
        }
        std::string c = aln_test::lcg_dna(st, 80);
        c += h1 + mid + h2;
        const int n_copies = 1 + rnd(5);
        for (int k = 0; k < n_copies; ++k) {
            const int spacer = 600 + rnd(200);
            c += aln_test::lcg_dna(st, spacer);
            const int kind = rnd(3); // 0: read 1's segment, 1: read 2's, 2: the fragment
            const int n_mirror1 = rnd(3), n_mirror2 = rnd(3), n_real1 = rnd(3), n_real2 = rnd(3);
            std::set<int> mirror1, mirror2;
            for (int p : meth1)
                if ((int)mirror1.size() < n_mirror1) mirror1.insert(p);
            for (int p : meth2)
                if ((int)mirror2.size() < n_mirror2) mirror2.insert(p);
            const std::set<int> real1 = positions(n_real1 == 2 ? 1 : 0, 0, len, meth1);
            const std::set<int> real2 = positions(n_real2 == 2 ? 1 : 0, 0, len, meth2);
            const std::string c1 = copy_of(s1, meth1, mirror1, real1), c2 = copy_of(s2, meth2, mirror2, real2);
            if (kind == 0) c += c1;
            else if (kind == 1) c += c2;
            else {
                const int other_gap = gap + 20 + rnd(60);
                c += c1 + aln_test::lcg_dna(st, other_gap) + c2;
            }
        }
        c += aln_test::lcg_dna(st, 80);
        const std::string name = "f" + std::to_string(f);
        contigs.emplace_back(name, c);
        const int n_pairs = 2 + rnd(3);
        for (int k = 0; k < n_pairs; ++k) {
            std::string a = conv(s1, 'C', 'T'), b = conv(aln_test::revcomp(s2), 'G', 'A');
            for (int p : meth1)
                if (rnd(4)) a[p] = 'C';
            for (int p : meth2)
                if (rnd(4)) b[len - 1 - p] = 'G';
            const int n_dup = 1 + (rnd(3) == 0 ? 2 : 0);
            for (int d = 0; d < n_dup; ++d) {
                r1.push_back(a); r2.push_back(b);
                names.push_back(name + "_" + std::to_string(k) + "_" + std::to_string(d));
            }
        }
    }
    // plain pairs on contigs of their own, at the families' inserts: an insert-size estimate for
    // collapsed (whose own selections are mostly repeats) as for the genomic run, so both rescue
    for (int k = 0; k < 24; ++k) {
        const int gap = 180 + rnd(120);
        const std::string s1 = aln_test::lcg_dna(st, len), mid = aln_test::lcg_dna(st, gap);
        const std::string s2 = aln_test::lcg_dna(st, len), tail = aln_test::lcg_dna(st, 80);
        const std::string head = aln_test::lcg_dna(st, 80);
        contigs.emplace_back("p" + std::to_string(k), head + s1 + mid + s2 + tail);
        r1.push_back(conv(s1, 'C', 'T')); r2.push_back(conv(aln_test::revcomp(s2), 'G', 'A'));
        names.push_back("p" + std::to_string(k));
    }
    REQUIRE(aln_test::write_test_fasta(fa, contigs));
    std::vector<std::string> index_args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : index_args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)index_args.size(), argv.data()) == 0);
    auto fq = [&](const std::string &file, const std::vector<std::string> &reads) {
        const std::string path = dir + "/" + file;
        std::ofstream out(path);
        for (size_t i = 0; i < reads.size(); ++i)
            out << '@' << names[i] << '\n' << reads[i] << "\n+\n" << std::string(reads[i].size(), 'I') << '\n';
        return path;
    };
    const std::string fq1 = fq("pairs1.fq", r1), fq2 = fq("pairs2.fq", r2);
    long moved = 0, lowered = 0, rescued = 0;
    // with the insert-size estimates (collapsed's and the genomic one) and mate rescue; -s drops the
    // rescue, -A both
    for (const std::vector<std::string> &extra :
         {std::vector<std::string>{}, std::vector<std::string>{"-s"}, std::vector<std::string>{"-A"}}) {
        CAPTURE(extra.size());
        auto run = [&](std::vector<std::string> mode) {
            std::vector<std::string> args = {"--meth"};
            args.insert(args.end(), extra.begin(), extra.end());
            args.insert(args.end(), mode.begin(), mode.end());
            return run_aln(args, {fq1, fq2}, fa, dir);
        };
        const auto scoring = run({"--meth-mapq", "scoring"});
        const auto blind = run({});
        const auto collapsed = run({"--meth-scoring", "collapsed"});
        REQUIRE(blind.size() == 2 * names.size());
        REQUIRE(blind.size() == scoring.size());
        REQUIRE(blind.size() == collapsed.size());
        check_blind_only_mapq(blind, scoring); // conversion-blind changes only MAPQ (and YQ:i)
        check_blind_observes_collapsed(blind, scoring, collapsed);
        for (size_t i = 0; i < blind.size(); ++i) {
            CAPTURE(blind[i].name);
            CHECK(blind[i].mapq <= scoring[i].mapq);
            lowered += blind[i].mapq < scoring[i].mapq;
            moved += blind[i].pos != collapsed[i].pos || blind[i].rname != collapsed[i].rname;
            const auto xt = collapsed[i].tag.find("XT:A");
            // collapsed rescues an end of the pair, lowering this end below the genomic MAPQ
            const size_t mate = i ^ 1;
            const auto xt_mate = collapsed[mate].tag.find("XT:A");
            const bool pair_rescued = (xt != collapsed[i].tag.end() && xt->second == "M")
                || (xt_mate != collapsed[mate].tag.end() && xt_mate->second == "M");
            rescued += pair_rescued && blind[i].mapq < scoring[i].mapq;
        }
    }
    // the cap lowers some records, collapsed places some elsewhere, and collapsed's rescue of a pair
    // lowers some
    CHECK(lowered > 0);
    CHECK(moved > 0);
    CHECK(rescued > 0);
}

TEST_CASE("aln_meth: the conversion-blind pair MAPQ follows collapsed's mate rescue")
{
    // Collapsed scoring can leave a pair improper that the genomic run pairs, and then rescue a
    // mate: that lowers the anchor's MAPQ too (to at most its MAPQ less half the mate's, less 8),
    // so the conversion-blind cap must rerun collapsed's mate rescue. The pair's home contig has
    // read 1's segment and, 280 bases on, read 2's with two real mismatches; another contig has a
    // copy of read 2's segment with a T under each of the read's three kept Cs (three mismatches
    // genomically, in the seed, so -k drops it; none mirror-free). Genomically read 2 is home and
    // the pair proper (MAPQ 60). Collapsed places read 2 at the copy (home is past its cut), pairs
    // nothing, and rescues read 2 home from read 1: both ends get 11. A second pair, on contig plain,
    // has no kept C and read 2's segment there has four real mismatches (past -n): both runs leave
    // read 2 unmapped and rescue it, so the cap reruns collapsed's rescue of a pair it places one end
    // of. Pairs on contigs of their own, at inserts from 280 to 349, give both runs an insert size.
    // Also run with --exact-rescue-window and --short-insert, which the rerun rescue takes too.
    bwa_tests::TempDir tmp{"aln_meth_blind_rescue"};
    const std::string dir = tmp.path(), fa = tmp.unique_file();
    uint32_t st = 20261124;
    auto dna = [&](int n) { return aln_test::lcg_dna(st, n); };
    std::vector<std::pair<std::string, std::string>> contigs;
    std::vector<std::string> r1, r2, names;
    for (int k = 0; k < 24; ++k) {
        const std::string head = dna(100), s1 = dna(40), mid = dna(200 + 3 * k), s2 = dna(40), tail = dna(100);
        contigs.emplace_back("bg" + std::to_string(k), head + s1 + mid + s2 + tail);
        r1.push_back(conv(s1, 'C', 'T'));
        r2.push_back(conv(aln_test::revcomp(s2), 'G', 'A'));
        names.push_back("bg" + std::to_string(k));
    }
    std::string s1 = dna(40), s2 = dna(40);
    const int kept[3] = {10, 20, 30};
    for (int p : kept) s2[p] = 'C';
    // two real mismatches at home: a base that is neither the read's nor a conversion of it
    std::string h2 = s2;
    for (int p : {5, 35}) {
        const char read = s2[p] == 'C' ? 'T' : s2[p];
        h2[p] = read == 'G' ? 'A' : 'G';
    }
    std::string copy = s2;
    for (int p : kept) copy[p] = 'T';
    const std::string head = dna(100), mid = dna(240), tail = dna(100);
    contigs.emplace_back("home", head + s1 + mid + h2 + tail);
    const std::string before = dna(100), after = dna(100);
    contigs.emplace_back("copy", before + copy + after);
    std::string b = conv(aln_test::revcomp(s2), 'G', 'A');
    for (int p : kept) b[39 - p] = 'G';
    r1.push_back(conv(s1, 'C', 'T')); r2.push_back(b); names.push_back("target");
    {
        const std::string p1 = dna(40), p2 = dna(40);
        std::string m2 = p2; // four real mismatches, two at each end (local rescue clips them)
        for (int p : {1, 3, 36, 38}) {
            const char read = p2[p] == 'C' ? 'T' : p2[p];
            m2[p] = read == 'G' ? 'A' : 'G';
        }
        const std::string ph = dna(100), pm = dna(240), pt = dna(100);
        contigs.emplace_back("plain", ph + p1 + pm + m2 + pt);
        r1.push_back(conv(p1, 'C', 'T')); r2.push_back(conv(aln_test::revcomp(p2), 'G', 'A'));
        names.push_back("plain");
    }
    REQUIRE(aln_test::write_test_fasta(fa, contigs));
    std::vector<std::string> index_args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : index_args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)index_args.size(), argv.data()) == 0);
    auto fq = [&](const std::string &file, const std::vector<std::string> &reads) {
        const std::string path = dir + "/" + file;
        std::ofstream out(path);
        for (size_t i = 0; i < reads.size(); ++i)
            out << '@' << names[i] << '\n' << reads[i] << "\n+\n" << std::string(reads[i].size(), 'I') << '\n';
        return path;
    };
    const std::string fq1 = fq("rescue1.fq", r1), fq2 = fq("rescue2.fq", r2);
    auto xt = [](const Rec &r) { const auto it = r.tag.find("XT:A"); return it == r.tag.end() ? std::string() : it->second; };
    for (const std::vector<std::string> &extra :
         {std::vector<std::string>{}, std::vector<std::string>{"--exact-rescue-window", "--short-insert"}}) {
        CAPTURE(extra.size());
        auto run = [&](std::vector<std::string> mode) {
            std::vector<std::string> args = {"--meth"};
            args.insert(args.end(), extra.begin(), extra.end());
            args.insert(args.end(), mode.begin(), mode.end());
            return run_aln(args, {fq1, fq2}, fa, dir);
        };
        const auto scoring = run({"--meth-mapq", "scoring"});
        const auto blind = run({});
        const auto collapsed = run({"--meth-scoring", "collapsed"});
        REQUIRE(blind.size() == 2 * names.size());
        REQUIRE(blind.size() == scoring.size());
        REQUIRE(blind.size() == collapsed.size());
        check_blind_only_mapq(blind, scoring); // placement is the genomic search's
        check_blind_observes_collapsed(blind, scoring, collapsed);
        // the target pair, as described: genomic proper at home; collapsed rescues read 2 home,
        // which lowers both ends below the genomic MAPQ
        const size_t t = blind.size() - 4;
        REQUIRE(blind[t].name == "target");
        REQUIRE(xt(collapsed[t + 1]) == "M");
        for (size_t e = t; e < t + 2; ++e) {
            CAPTURE(e - t);
            REQUIRE(scoring[e].rname == "home");
            REQUIRE((scoring[e].flag & 0x2) != 0);
            REQUIRE(collapsed[e].rname == "home");
            REQUIRE(collapsed[e].pos == scoring[e].pos);
            REQUIRE(collapsed[e].mapq < scoring[e].mapq);
            CHECK(blind[e].mapq == collapsed[e].mapq);
            CHECK(tag_value(blind[e], "YQ:i") == std::to_string(scoring[e].mapq));
        }
        if (extra.empty()) { // the shape described above
            CHECK(scoring[t].mapq == 60);
            CHECK(blind[t].mapq == 11);
            CHECK(blind[t + 1].mapq == 11);
        }
        // the plain pair: both runs rescue read 2, and the cap is collapsed's
        const size_t q = blind.size() - 2;
        REQUIRE(blind[q].name == "plain");
        REQUIRE(xt(scoring[q + 1]) == "M");
        REQUIRE(xt(collapsed[q + 1]) == "M");
        for (size_t e = q; e < q + 2; ++e) {
            CAPTURE(e - q);
            CHECK(collapsed[e].pos == scoring[e].pos);
            CHECK(blind[e].mapq == std::min(scoring[e].mapq, collapsed[e].mapq));
        }
    }
}

TEST_CASE("aln_meth: rows are scored along their search path, and -k limits the seed's strict differences"
          * doctest::test_suite("unit/aln_meth"))
{
    // w (40 bp, seeded under -l 20) has two loci. At k_over its reference holds a T under two read
    // Cs inside the seed: invisible to the converted search, two strict seed differences. At k_ok
    // it has three genuine mismatches past the seed. -k applies to strict differences, as -n does,
    // so under -k 1 only k_ok maps the read; under -k 2, or unseeded, k_over (cost 6) beats k_ok
    // (cost 9), which is then a retained competitor.
    uint32_t st = 4242;
    auto flank = [&]() { return aln_test::lcg_dna(st, 100); };
    std::string w = aln_test::lcg_dna(st, 40);
    for (int i : {3, 8}) w[i] = 'C';
    for (int i : {28, 32, 36}) w[i] = 'A';
    std::string k_over = w, k_ok = w;
    for (int i : {3, 8}) k_over[i] = 'T';
    for (int i : {28, 32, 36}) k_ok[i] = 'G';
    // g (40 bp): a one-base deletion at a locus otherwise exact; the row's alignment is the path's.
    std::string g = aln_test::lcg_dna(st, 40);
    g[19] = 'A'; g[20] = 'G'; g[21] = 'T';
    const std::string g_ref = g.substr(0, 20) + "C" + g.substr(20);
    bwa_tests::TempDir tmp{"aln_meth_strict_k"}; // this case's index, reads and output
    const std::string dir = tmp.path(), fa = dir + "/strict-k.fa";
    REQUIRE(aln_test::write_test_fasta(fa, {{"k_over", flank() + k_over + flank()},
                                            {"k_ok", flank() + k_ok + flank()},
                                            {"g_ref", flank() + g_ref + flank()}}));
    std::vector<std::string> index_args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : index_args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)index_args.size(), argv.data()) == 0);
    const std::string fq = write_fq_in(dir, "strict-k.fq", {w});
    const auto k1 = run_aln({"--meth", "-n", "3", "-l", "20", "-k", "1"}, {fq}, fa, dir);
    REQUIRE(k1.size() == 1);
    CHECK(k1[0].rname == "k_ok");
    CHECK(tag_value(k1[0], "NM:i") == "3");
    CHECK(tag_value(k1[0], "X0:i") == "1");
    CHECK(tag_value(k1[0], "X1:i") == "0");
    for (const auto &options : {std::vector<std::string>{"--meth", "-n", "3", "-l", "20", "-k", "2"},
                                std::vector<std::string>{"--meth", "-n", "3", "-l", "1024"}}) {
        const auto v = run_aln(options, {fq}, fa, dir);
        REQUIRE(v.size() == 1);
        CHECK(v[0].rname == "k_over");
        CHECK(tag_value(v[0], "NM:i") == "2");
        CHECK(tag_value(v[0], "X0:i") == "1");
        CHECK(tag_value(v[0], "X1:i") == "1");
    }
    const auto gv = run_aln({"--meth", "-n", "2", "-l", "1024"}, {write_fq_in(dir, "strict-k-g.fq", {g})}, fa, dir);
    REQUIRE(gv.size() == 1);
    CHECK(gv[0].rname == "g_ref");
    CHECK(gv[0].pos == 101);
    CHECK(gv[0].cigar == "20M1D20M"); // the deleted C sits between an A and a G: one placement
    CHECK(tag_value(gv[0], "NM:i") == "1");
}

TEST_CASE("aln_meth: parallel finish preserves nonzero second-stratum MAPQ")
{
    const std::string fq=write_fq("mapq-workers.fq",std::vector<std::string>(160,ref().read_r));
    run_aln({"--meth=taps","-n","2","-l","1024","-t","1"},{fq});
    const std::string serial=slurp_out();
    const auto parallel=run_aln({"--meth=taps","-n","2","-l","1024","-t","4"},{fq});
    CHECK(slurp_out()==serial);
    REQUIRE(parallel.size()==160);
    for(const auto &record:parallel) {
        CHECK(record.mapq==8);
        CHECK(tag_value(record,"X1:i")=="31");
    }
}

TEST_CASE("aln_meth: trim merges existing terminal clips safely for primary and XA")
{
    namespace ba=bwa_aln;
    ba::aln_meth_ref_t mr;
    const std::string prefix=ref().fa+".meth";
    FMI_search fmi(prefix.c_str());fmi.load_index(false,1);
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    ba::gap_opt_t *opt=ba::gap_init_opt();ba::bwase_initialize();
    for(int reverse : {0,1}) {
        ba::bwa_seqio_t *input=ba::bwa_seq_open(write_fq("owned-trim.fq",{std::string(17060,'A')}).c_str());
        int n=0;auto *read=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);
        REQUIRE(n==1);read->len=read->clip_len=60;
        ba::aln_meth_read_t result;result.main=0;result.c1=2;
        for(int strand : {reverse,1-reverse}) {
            ba::aln_meth_occ_t o{};o.rid=0;o.hyp=1;o.strand=strand;
            o.pos=mr.bns->anns[0].offset+500;o.alignment.rb=o.pos;o.alignment.re=o.pos+57;
            o.alignment.cigar=strand ? std::vector<uint32_t>{3u<<4|4,57u<<4}
                                     : std::vector<uint32_t>{57u<<4,3u<<4|4};
            result.occ.push_back(std::move(o));
        }
        ba::aln_meth_store_loci(&result);
        ba::aln_meth_finish_se(&mr,&mo,opt,3,1,read,&result);
        auto span=[](const ba::bwa_cigar_t *c,int count) {
            int total=0;for(int k=0;k<count;++k) if(__cigar_op(c[k])!=2) total+=__cigar_len(c[k]);
            return total;
        };
        CHECK(span(read->cigar,read->n_cigar)==17060);
        REQUIRE(read->n_multi==1);
        CHECK(span(read->multi[0].cigar,read->multi[0].n_cigar)==17060);
        auto text=[](const ba::bwa_cigar_t *c,int count) {
            std::string s;
            for(int k=0;k<count;++k) s+=std::to_string(__cigar_len(c[k]))+"MIDS"[__cigar_op(c[k])];
            return s;
        };
        // The 17000 restored bases follow the read's 3' end: after the forward 3S, before the
        // reverse 3S. The primary is the first locus (strand `reverse`); XA holds the other.
        auto expected=[](int strand) { return std::string(strand ? "17003S57M" : "57M17003S"); };
        CHECK(text(read->cigar,read->n_cigar)==expected(reverse));
        CHECK(text(read->multi[0].cigar,read->multi[0].n_cigar)==expected(1-reverse));
        CHECK((int)read->len==17060);
        ba::bwa_free_read_seq(n,read);ba::bwa_seq_close(input);
    }
    free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: a duplicate copies only the loci it keeps, and trim releases dropped loci")
{
    namespace ba=bwa_aln;
    ba::aln_meth_read_t src;src.main=0;src.c1=6;src.c2=4;src.hyp=1;src.n_lookups=99;
    src.n_wide=2;src.n_wide_rows=300;src.n_wide_cert=1;src.n_wide_done=1;
    // Every locus has 64 CIGAR operations (for the capacity checks), each list its own, so a copy
    // of the wrong locus's CIGAR shows.
    std::vector<std::vector<uint32_t>> input_cigar;
    for(int k=0;k<10;++k) {
        ba::aln_meth_occ_t o;o.rid=0;o.hyp=1;o.strand=k&1;o.pos=100*k;o.cost=k<6 ? 3 : 7;
        std::vector<uint32_t> cigar(64,50u<<4);cigar[k]=(uint32_t)(60+k)<<4;
        input_cigar.push_back(cigar);
        o.alignment.rb=o.pos;o.alignment.re=o.pos+50;o.alignment.cigar=std::move(cigar);
        src.occ.push_back(std::move(o));
    }
    // A finished representative: the search stored its loci as hits (64-op CIGARs in its table).
    ba::aln_meth_store_loci(&src);
    REQUIRE(src.hits.size()==10);REQUIRE(src.cig.size()==640);
    // An independent oracle for the draw: a seeded reservoir sample (splitmix64) over the six
    // best-cost loci (positions 0..500). The first tie is held without a draw; the k-th (k >= 2)
    // replaces the held one when the next draw % k is 0.
    auto oracle=[](uint64_t x) {
        int held=0;
        for(int k=2;k<=6;++k) {
            uint64_t z=(x+=0x9e3779b97f4a7c15ull);
            z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;z=(z^(z>>27))*0x94d049bb133111ebull;z^=z>>31;
            if(z%(uint64_t)k==0) held=k-1;
        }
        return 100*held;
    };
    std::set<int> picked;
    for(uint64_t seed : {1ull,7ull,0x9e3779b97f4a7c15ull}) {
        // The reference behavior: copy everything, redraw, then trim.
        ba::aln_meth_read_t whole=src;ba::aln_meth_redraw_hits(&whole,seed);
        const auto drawn=whole.hits[whole.main].pos;
        CHECK(drawn==oracle(seed));
        picked.insert(oracle(seed));
        ba::aln_meth_trim(&whole,3);
        REQUIRE(whole.hits.size()==1);
        CHECK(whole.hits.capacity()==1);CHECK(whole.cig.size()==64);CHECK(whole.cig.capacity()==64);
        // Compares a locus of read x with whole's main hit, CIGAR included.
        auto same=[&whole](const ba::aln_meth_read_t &x,const ba::aln_meth_hit_t &a) {
            const ba::aln_meth_hit_t &b=whole.hits[0];
            return a.pos==b.pos&&a.strand==b.strand&&a.rid==b.rid&&a.hyp==b.hyp&&a.cost==b.cost
                &&cigar_of(x,a)==cigar_of(whole,b);
        };

        ba::aln_meth_read_t dup;dup.n_lookups=5;
        ba::aln_meth_copy_dup(&dup,&src,seed,0,3);
        REQUIRE(dup.hits.size()==1);
        CHECK(dup.hits.capacity()==1);CHECK(dup.cig.size()==64);CHECK(dup.cig.capacity()==64);
        CHECK(dup.main==0);CHECK(same(dup,dup.hits[0]));CHECK(dup.hits[0].pos==oracle(seed));
        CHECK(cigar_of(dup,dup.hits[0])==input_cigar[oracle(seed)/100]);
        CHECK(dup.c1==6);CHECK(dup.c2==4);CHECK(dup.hyp==1);CHECK(dup.flags==0);
        CHECK(dup.n_lookups==0);
        CHECK(std::make_tuple(dup.n_wide,dup.n_wide_rows,dup.n_wide_cert,dup.n_wide_done)==std::make_tuple(0L,0L,0L,0L));
        CHECK(src.n_wide_rows==300); // the copy's work stays with the representative
        CHECK(src.hits.size()==10);CHECK(src.cig.size()==640);CHECK(src.n_lookups==99); // the representative is untouched

        // Keeping strata, or a list short enough to print as XA, copies every locus.
        ba::aln_meth_copy_dup(&dup,&src,seed,1,3);
        CHECK(dup.hits.size()==10);CHECK(dup.cig.size()==640);CHECK(same(dup,dup.hits[dup.main]));
        ba::aln_meth_copy_dup(&dup,&src,seed,0,9);
        CHECK(dup.hits.size()==10);CHECK(dup.cig.size()==640);CHECK(dup.hits[dup.main].pos==drawn);
        // A negative XA limit (--max-xa-hits -1) prints no XA: only the main hit, as aln_meth_trim.
        for(int limit : {-1,-5}) {
            CAPTURE(limit);
            ba::aln_meth_copy_dup(&dup,&src,seed,0,limit);
            REQUIRE(dup.hits.size()==1);CHECK(same(dup,dup.hits[0]));
            ba::aln_meth_read_t trimmed=src;ba::aln_meth_redraw_hits(&trimmed,seed);ba::aln_meth_trim(&trimmed,limit);
            REQUIRE(trimmed.hits.size()==1);CHECK(same(trimmed,trimmed.hits[0]));
        }
        // An incomplete (flagged) result keeps only its main hit however short the list.
        ba::aln_meth_read_t flagged=src;flagged.flags=ba::ALN_METH_BIND_BEST;
        ba::aln_meth_copy_dup(&dup,&flagged,seed,0,9);
        REQUIRE(dup.hits.size()==1);CHECK(same(dup,dup.hits[0]));
        CHECK(dup.flags==ba::ALN_METH_BIND_BEST);
    }
    CHECK(picked.size()>1); // the seeds select different loci, so a fixed choice cannot pass
    ba::aln_meth_read_t none;
    ba::aln_meth_read_t dup;ba::aln_meth_copy_dup(&dup,&none,1,0,3);
    CHECK(dup.main==-1);CHECK(dup.hits.empty());CHECK(dup.cig.empty());
}

TEST_CASE("aln_meth: duplicate reads under a negative XA limit keep only their main hit")
{
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    ba::bwt_t *bwt=ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    ba::gap_opt_t *opt=ba::gap_init_opt();
    // read_r has many equally good converted loci, so an untrimmed copy would keep all of them.
    const int n=8;
    const std::string fq=write_fq("negative-xa-dups.fq",std::vector<std::string>(n,ref().read_r));
    for(int limit : {-1,3}) {
        CAPTURE(limit);
        ba::bwa_seqio_t *input=ba::bwa_seq_open(fq.c_str());int got=0;
        ba::bwa_seq_t *reads=ba::bwa_read_seq(input,n,&got,BWA_MODE_COMPREAD,0);
        REQUIRE(got==n);
        std::vector<ba::aln_meth_read_t> batch(n);ba::aln_dup_state_t dup;
        REQUIRE(ba::aln_meth_search_batch(bwt,&mr,&mo,n,reads,opt,1,1,0,0,limit,&dup,batch.data())==n-1);
        // Every copy, like its representative, keeps only its main hit: there is no XA to print.
        for(int i=0;i<n;++i) {
            CAPTURE(i);
            REQUIRE(batch[i].main==0);CHECK(batch[i].hits.size()==1u);
            CHECK(batch[i].c1+batch[i].c2>1); // the trim dropped loci the copy would otherwise hold
        }
        ba::bwa_free_read_seq(n,reads);ba::bwa_seq_close(input);
    }
    free(opt);ba::aln_meth_ref_free(&mr);ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: an XA alternative too long for the legacy edit field drops XA, not the primary")
{
    namespace ba=bwa_aln;
    ba::aln_meth_ref_t mr;
    const std::string prefix=ref().fa+".meth";
    FMI_search fmi(prefix.c_str());fmi.load_index(false,1);
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    ba::gap_opt_t *opt=ba::gap_init_opt();ba::bwase_initialize();
    ba::bwa_seqio_t *input=ba::bwa_seq_open(write_fq("xa-edits.fq",{ref().c1.substr(100,400)}).c_str());
    int n=0;auto *read=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);
    REQUIRE(n==1);
    ba::aln_meth_read_t result;result.main=0;result.c1=1;result.c2=1;
    const int64_t c1_off=mr.bns->anns[0].offset;
    ba::aln_meth_occ_t primary{};primary.rid=0;primary.hyp=1;primary.strand=0;
    primary.pos=c1_off+100;primary.alignment.rb=primary.pos;primary.alignment.re=primary.pos+400;
    primary.alignment.cigar={400u<<4};
    result.occ.push_back(std::move(primary));
    // An internal 256-base insertion: one gap open and 255 extensions fit a record, but the
    // alternative's edit distance (at least 256) does not fit XA's 8-bit field.
    ba::aln_meth_occ_t alt{};alt.rid=0;alt.hyp=1;alt.strand=0;alt.cost=1;
    alt.pos=c1_off+1000;alt.alignment.rb=alt.pos;alt.alignment.re=alt.pos+144;
    alt.alignment.cigar={72u<<4,256u<<4|1,72u<<4};
    result.occ.push_back(std::move(alt));
    ba::aln_meth_store_loci(&result);
    ba::aln_meth_finish_se(&mr,&mo,opt,3,1,read,&result);
    CHECK((int)read->type==BWA_TYPE_UNIQUE);
    CHECK((int64_t)read->pos==c1_off+100);
    REQUIRE(read->n_cigar==1);
    CHECK(__cigar_op(read->cigar[0])==0);
    CHECK(__cigar_len(read->cigar[0])==400);
    CHECK((int)read->nm==0);
    CHECK(read->n_multi==0);
    CHECK(read->multi==nullptr);
    ba::bwa_free_read_seq(n,read);ba::bwa_seq_close(input);
    free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: empty conversion-blind strata leave no selected locus"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt = ba::gap_init_opt();
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1;
    mo.m.meth_scoring = MEM_METH_SCORING_GENOMIC;
    mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND;
    ba::aln_meth_group_t group;
    group.opt = opt; group.mo = &mo;
    for (bool nonstop : {false, true}) {
        CAPTURE(nonstop);
        if (nonstop) opt->mode |= BWA_MODE_NONSTOP;
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_t slot;
        slot.grp = &group; slot.res = &result; slot.keep = ba::ALN_METH_KEEP_STRATA;
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.blind_best == INT64_MAX);
        CHECK(result.blind_main == -1);
        CHECK(result.blind_c1 == 0);
        CHECK(result.blind_c2 == 0);
        CHECK(result.blind_rows.empty());
        CHECK(result.blind_alt.empty());
        CHECK(result.blind_ties.empty());
        CHECK(result.main == -1);
        CHECK(result.hits.empty());
        CHECK(result.flags == 0);
    }
    free(opt);
}

TEST_CASE("aln_meth: retained cost window counts all worse strata with wide arithmetic")
{
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt=ba::gap_init_opt();
    opt->s_mm=3;
    ba::aln_meth_group_t group; group.opt=opt;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot; slot.grp=&group; slot.res=&result; slot.keep=1;
    auto populate=[&](int64_t best) {
        result=ba::aln_meth_read_t();
        for(int k=0;k<5;++k) {
            ba::aln_meth_occ_t o{};
            o.rid=0; o.hyp=1; o.strand=0; o.pos=100+k;
            o.cost=best+k;
            o.alignment.reward=100+k; // reward deliberately points in the opposite direction
            result.occ.push_back(std::move(o));
        }
    };
    // the retained loci as (pos, cost) pairs, in position order
    auto kept=[&]() {
        std::vector<std::pair<int64_t,int64_t>> v;
        for(const auto &o : result.hits) v.emplace_back(o.pos,(int64_t)o.cost);
        std::sort(v.begin(),v.end());
        return v;
    };
    auto first=[](int64_t best,int n) {
        std::vector<std::pair<int64_t,int64_t>> v;
        for(int k=0;k<n;++k) v.emplace_back(100+k,best+k);
        return v;
    };
    populate(0);ba::aln_meth_slot_finish(&slot);
    CHECK(result.c1==1); CHECK(result.c2==3);
    CHECK(kept()==first(0,4)); // costs 0..3: the window ends at best + s_mm, cost 4 is beyond it
    CHECK(result.hits[result.main].pos==100);
    opt->mode|=BWA_MODE_NONSTOP;
    populate(0);ba::aln_meth_slot_finish(&slot);
    CHECK(result.c1==1); CHECK(result.c2==4);
    CHECK(kept()==first(0,5));
    opt->mode&=~BWA_MODE_NONSTOP;opt->s_mm=INT_MAX;
    populate(INT_MAX-4);ba::aln_meth_slot_finish(&slot);
    CHECK(result.c1==1); CHECK(result.c2==4);
    CHECK(kept()==first(INT_MAX-4,5));
    free(opt);
}

TEST_CASE("aln_meth: a dropped unrepresentable window that could compete marks the read incomplete")
{
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt=ba::gap_init_opt();
    opt->s_mm=3;
    ba::aln_meth_group_t group; group.opt=opt;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot; slot.grp=&group; slot.res=&result; slot.keep=1;
    // Retained costs 10 and 11, so the retained window ends at 10 + 3. A dropped window inside it
    // could have been a best or retained worse locus; one beyond it could not.
    for(const auto &c : std::vector<std::pair<int64_t,int>>{{9,ba::ALN_METH_BIND_UNREP},{13,ba::ALN_METH_BIND_UNREP},{14,0}}) {
        CAPTURE(c.first);
        result=ba::aln_meth_read_t();
        for(int k=0;k<2;++k) {
            ba::aln_meth_occ_t o{}; o.rid=0; o.hyp=1; o.strand=0; o.pos=100+k; o.cost=10+k;
            result.occ.push_back(std::move(o));
        }
        result.n_unrepresentable=1; slot.unrep_cost=c.first;
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.flags==c.second);
        CHECK(result.c1==1); CHECK(result.c2==1);
    }
    // No dropped window: complete, even under -N's unbounded window.
    opt->mode|=BWA_MODE_NONSTOP;
    result=ba::aln_meth_read_t(); slot.unrep_cost=INT64_MAX;
    ba::aln_meth_occ_t o{}; o.rid=0; o.hyp=1; o.strand=0; o.pos=100; result.occ.push_back(std::move(o));
    ba::aln_meth_slot_finish(&slot);
    CHECK(result.flags==0);
    // Every candidate dropped (e.g. an oversized window was the only one): any of them could have
    // been the best, so the read is incomplete with nothing retained; with none dropped, complete.
    for(const auto &c : std::vector<std::pair<long,int>>{{1,ba::ALN_METH_BIND_UNREP},{0,0}}) {
        CAPTURE(c.first);
        result=ba::aln_meth_read_t();
        result.n_unrepresentable=c.first; slot.unrep_cost=c.first ? 0 : INT64_MAX;
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.flags==c.second);
        CHECK(result.occ.empty()); CHECK(result.c1==0); CHECK(result.c2==0);
    }
    free(opt);
}

TEST_CASE("aln_meth: finished reads store compact loci and drop an incomplete read's worse loci"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt=ba::gap_init_opt();
    opt->s_mm=3;
    ba::aln_meth_group_t group; group.opt=opt; group.max_xa_hits=3;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot; slot.grp=&group; slot.res=&result;
    // Three best-cost loci (pos 100, 102, 104), three worse ones, in a vector with spare capacity
    // as the search leaves it.
    auto populate=[&](int flags) {
        result=ba::aln_meth_read_t();
        result.occ.reserve(1024);
        const int64_t costs[6]={0,3,0,3,0,3};
        for(int k=0;k<6;++k) {
            ba::aln_meth_occ_t o;
            o.rid=0; o.hyp=1; o.strand=0; o.pos=100+k; o.cost=costs[k];
            o.alignment.rb=o.pos; o.alignment.re=o.pos+32;
            o.alignment.raw_cigar={32u<<4};
            o.alignment.cigar={32u<<4};
            result.occ.push_back(std::move(o));
        }
        result.flags=flags;
    };
    auto released=[&]() {
        // The search's loci are freed; the stored ones are sized exactly, one-op CIGARs inline.
        CHECK(result.occ.empty()); CHECK(result.occ.capacity()==0);
        CHECK(result.hits.capacity()==result.hits.size());
        CHECK(result.cig.empty());
        for(const auto &o:result.hits) CHECK(cigar_of(result,o)==std::vector<uint32_t>{32u<<4});
    };
    SUBCASE("paired, complete: every retained locus stays for pairing") {
        slot.keep=ba::ALN_METH_KEEP_STRATA; populate(0); ba::aln_meth_slot_finish(&slot);
        REQUIRE(result.hits.size()==6); CHECK(result.c1==3); CHECK(result.c2==3);
        for(int k=0;k<6;++k) CHECK(result.hits[k].pos==(bwtint_t)(100+k));
        released();
    }
    // Oracle for an incomplete read: the same read finished complete keeps all six loci; its
    // main-hit draw over them is what the incomplete read printed before anything was dropped.
    for (int keep : {(int)ba::ALN_METH_KEEP_COPIES, (int)ba::ALN_METH_KEEP_STRATA}) {
        CAPTURE(keep);
        SUBCASE("paired, incomplete: the same main hit; ties only while duplicate copies need them") {
            slot.keep=keep;
            std::set<bwtint_t> drawn;
            for(uint64_t seed=0;seed<16;++seed) {
                CAPTURE(seed);
                slot.rng=seed;
                populate(0); ba::aln_meth_slot_finish(&slot);
                REQUIRE(result.main>=0);
                const bwtint_t expect=result.hits[result.main].pos;
                populate(ba::ALN_METH_BIND_BEST); ba::aln_meth_slot_finish(&slot);
                CHECK(result.c1==3); CHECK(result.c2==3);
                REQUIRE(result.main>=0);
                CHECK(result.hits[result.main].pos==expect);
                CHECK(result.hits[result.main].cost==0);
                if (keep==ba::ALN_METH_KEEP_COPIES) {
                    // Copies redraw over the best-cost loci, so all of them stay, in order.
                    REQUIRE(result.hits.size()==3);
                    CHECK(result.hits[0].pos==100); CHECK(result.hits[1].pos==102); CHECK(result.hits[2].pos==104);
                    for(const auto &o:result.hits) CHECK(o.cost==0);
                } else {
                    // Kept only for pairing, which never reads an incomplete read past its main hit.
                    REQUIRE(result.hits.size()==1); CHECK(result.main==0);
                }
                drawn.insert(expect);
                released();
            }
            CHECK(drawn.size()==3); // the seeds reach every best-cost locus, so the check discriminates
        }
    }
    SUBCASE("single-end: the trim to the main hit also drops the search's capacity") {
        slot.keep=0; populate(0); ba::aln_meth_slot_finish(&slot);
        REQUIRE(result.hits.size()==1); CHECK(result.hits[0].cost==0);
        released();
    }
    SUBCASE("aln_meth_trim releases capacity on its own") {
        populate(0); result.main=0; ba::aln_meth_trim(&result,1); // 6 loci > max_xa_hits+1
        REQUIRE(result.hits.size()==1); released();
    }
    free(opt);
}

TEST_CASE("aln_meth: stored loci keep multi-op CIGARs in the read's table, through copies and trims"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba = bwa_aln;
    const std::vector<std::vector<uint32_t>> cigars={{50u<<4},{20u<<4,1u<<4|1,29u<<4},{50u<<4},
        {3u<<4|4,47u<<4},{10u<<4,2u<<4|2,40u<<4}};
    ba::aln_meth_read_t result;
    for(int k=0;k<(int)cigars.size();++k) {
        ba::aln_meth_occ_t o;o.rid=k%2;o.hyp=k%2;o.strand=1-k%2;o.pos=1000+100*k;o.cost=3*k;
        o.n_mm=k;o.n_gapo=k%2;o.n_gape=2*k;o.n_conv=7+k;o.n_ins=k;o.n_del=k+1;
        o.alignment.rb=o.pos;o.alignment.re=o.pos+48+k;o.alignment.cigar=cigars[k];
        o.alignment.raw_cigar={9u<<4};
        result.occ.push_back(o);
    }
    result.main=3;
    ba::aln_meth_store_loci(&result);
    CHECK(result.occ.empty());
    REQUIRE(result.hits.size()==cigars.size());
    CHECK(result.cig.size()==3+2+3); // only the multi-op CIGARs are in the table
    for(int k=0;k<(int)cigars.size();++k) {
        CAPTURE(k);
        const auto &h=result.hits[k];
        CHECK(std::make_tuple((int)h.rid,(int)h.hyp,(int)h.strand,h.pos,(int)h.cost,(int)h.span)==
              std::make_tuple(k%2,k%2,1-k%2,(bwtint_t)(1000+100*k),3*k,48+k));
        CHECK(std::make_tuple((int)h.n_mm,(int)h.n_gapo,(int)h.n_gape,(int)h.n_conv)==
              std::make_tuple(k,k%2,2*k,7+k));
        CHECK(cigar_of(result,h)==cigars[k]);
    }
    ba::aln_meth_store_loci(&result); // no-op once finished
    CHECK(result.hits.size()==cigars.size());
    // A copy owns its own table.
    ba::aln_meth_read_t copy(result);
    for(int k=0;k<(int)cigars.size();++k) CHECK(cigar_of(copy,copy.hits[k])==cigars[k]);
    // Trimming to a multi-op main hit keeps exactly its CIGAR in a fresh table.
    ba::aln_meth_trim(&copy,1);
    REQUIRE(copy.hits.size()==1);CHECK(copy.main==0);CHECK(copy.hits.capacity()==1);
    CHECK(copy.hits[0].pos==1300);CHECK(cigar_of(copy,copy.hits[0])==cigars[3]);
    CHECK(copy.cig.size()==2);CHECK(copy.cig.capacity()==2);
    // ... and to a one-op main hit leaves no table at all.
    result.main=2;ba::aln_meth_trim(&result,1);
    REQUIRE(result.hits.size()==1);CHECK(result.hits[0].pos==1200);
    CHECK(cigar_of(result,result.hits[0])==cigars[2]);CHECK(result.cig.capacity()==0);
}

TEST_CASE("aln_meth: trimming an unstored read stores only its main locus"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba = bwa_aln;
    const std::vector<std::vector<uint32_t>> cigars={{20u<<4,1u<<4|1,29u<<4},{},{10u<<4,2u<<4|2,40u<<4},{50u<<4}};
    for(int main_k=0;main_k<(int)cigars.size();++main_k) {
        CAPTURE(main_k);
        ba::aln_meth_read_t result;
        for(int k=0;k<(int)cigars.size();++k) {
            ba::aln_meth_occ_t o;o.rid=0;o.hyp=0;o.strand=0;o.pos=1000+100*k;o.cost=0;
            o.alignment.rb=o.pos;o.alignment.re=o.pos+50;o.alignment.cigar=cigars[k];
            result.occ.push_back(o);
        }
        result.main=main_k;
        ba::aln_meth_trim(&result,1); // 4 loci > max_xa_hits+1
        CHECK(result.occ.empty());
        REQUIRE(result.hits.size()==1);CHECK(result.hits.capacity()==1);CHECK(result.main==0);
        CHECK(result.hits[0].pos==(bwtint_t)(1000+100*main_k));
        CHECK(cigar_of(result,result.hits[0])==cigars[main_k]);
        const size_t table=cigars[main_k].size()>1?cigars[main_k].size():0;
        CHECK(result.cig.size()==table);CHECK(result.cig.capacity()==table);
        if(cigars[main_k].size()!=1) CHECK(result.hits[0].cig==0); // no stale table offset
    }
}

TEST_CASE("aln_meth: a locus that does not fit its stored record is fatal, not truncated"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba = bwa_aln;
    bwa_tests::TempDir dir("aln_meth_fit");
    const std::string err_path=dir.path()+"/stderr";
    // Each case breaks one guard in meth_hit; case 0 fits.
    for(int bad=0;bad<13;++bad) {
        CAPTURE(bad);
        ba::aln_meth_read_t result;
        ba::aln_meth_occ_t o;o.rid=0;o.hyp=0;o.strand=0;o.pos=1000;o.cost=3;
        o.alignment.rb=o.pos;o.alignment.re=o.pos+50;o.alignment.cigar={50u<<4};
        switch(bad) {
            case 1: o.cost=(int64_t)INT_MAX+1; break;
            case 2: o.cost=-1; break;
            case 3: o.n_mm=256; break;
            case 4: o.n_mm=-1; break;
            case 5: o.n_gapo=256; break;
            case 6: o.n_gapo=-1; break;
            case 7: o.n_gape=256; break;
            case 8: o.n_gape=-1; break;
            case 9: o.alignment.re=o.alignment.rb+(int64_t)INT32_MAX+1; break;
            case 10: o.alignment.re=o.alignment.rb+(int64_t)INT32_MIN-1; break;
            case 11: o.alignment.rb=o.pos+1; o.alignment.re=o.alignment.rb+50; break; // pos must be the start
            case 12: o.alignment.rb=o.pos-1; o.alignment.re=o.alignment.rb+50; break;
        }
        result.occ.push_back(o);result.main=0;
        // The guard's own exit status reaches the parent: a forked child's exit() leaves the
        // shared index fixture alone (TempDir removes its directory only in the creating process).
        const int status=bwa_tests::run_in_child([&result] {
            ba::aln_meth_store_loci(&result);
            _exit(result.hits.size()==1 && result.hits[0].cost==3 ? 0 : 2);
        },err_path.c_str());
        std::ifstream in(err_path);
        const std::string err((std::istreambuf_iterator<char>(in)),std::istreambuf_iterator<char>());
        REQUIRE(WIFEXITED(status));
        if(bad==0) { CHECK(WEXITSTATUS(status)==0); CHECK(err.empty()); }
        else {
            CHECK(WEXITSTATUS(status)==1);
            CHECK(err.find("ERROR: --meth locus does not fit its stored record")!=std::string::npos);
        }
    }
}

TEST_CASE("aln_meth: a finished read's redraw draws what the search-time redraw would"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba = bwa_aln;
    for(int moved : {0,1}) {
        CAPTURE(moved);
        ba::aln_meth_read_t search;
        const int costs[7]={3,0,0,6,0,0,0}, convs[7]={0,2,1,0,1,3,1};
        for(int k=0;k<7;++k) {
            ba::aln_meth_occ_t o;o.rid=0;o.hyp=1;o.strand=0;o.pos=100+k;o.cost=costs[k];o.n_conv=convs[k];
            o.alignment.rb=o.pos;o.alignment.re=o.pos+50;o.alignment.cigar={50u<<4};
            search.occ.push_back(o);
        }
        search.main=0;search.n_conv_moved=moved;
        ba::aln_meth_read_t stored(search);ba::aln_meth_store_loci(&stored);
        std::set<int> drawn;
        for(uint64_t seed=0;seed<64;++seed) {
            CAPTURE(seed);
            search.main=stored.main=0;
            ba::aln_meth_redraw(&search,seed);ba::aln_meth_redraw_hits(&stored,seed);
            CHECK(stored.main==search.main);
            drawn.insert(stored.main);
        }
        CHECK(drawn.size()==(moved?3u:5u)); // the draw ranges over every eligible tie
    }
}

TEST_CASE("aln_meth: a certificate read's row budget is the configured lookup budget"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str()); fmi.load_index(false,1);
    auto *bwt=ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    auto *opt=ba::gap_init_opt(); opt->fnr=-1; opt->max_diff=3; opt->max_top2=1000;
    // read_r's certificate-enabled search (flush_cert) finishes in 33 lookups, without a
    // certificate: a caller's budget of 32 (cert_budget left unset) caps it at 32 and binds it
    // incomplete, as the ordinary path would; the default budget does not.
    const auto fq=write_fq("cert-budget.fq",std::vector<std::string>(1,ref().read_r));
    for (int budget : {32, 0}) {
        CAPTURE(budget);
        ba::aln_meth_opt_t mo;
        if (budget) { mo.p_best=budget; mo.p_second=0; }
        mo.m.meth_scoring=MEM_METH_SCORING_COLLAPSED;
        ba::aln_meth_opt_finish(&mo);
        auto *input=ba::bwa_seq_open(fq.c_str()); int got=0;
        auto *reads=ba::bwa_read_seq(input,1,&got,BWA_MODE_COMPREAD,0);
        REQUIRE(got==1);
        ba::aln_meth_read_t res; ba::aln_dup_state_t dup;
        // keep_strata 0: a single-end read, verified with certificates
        ba::aln_meth_search_batch(bwt,&mr,&mo,1,reads,opt,1,1,0,0,3,&dup,&res);
        CHECK(res.flags==(budget ? (int)ba::ALN_METH_BIND_BEST : 0));
        CHECK(res.n_lookups==(budget ? 32 : 33));
        CHECK(res.cert==0);
        ba::bwa_free_read_seq(1,reads); ba::bwa_seq_close(input);
    }
    free(opt); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: capped duplicate copies draw the main hit a search of their own would"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str()); fmi.load_index(false,1);
    auto *bwt=ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    auto *opt=ba::gap_init_opt(); opt->fnr=-1; opt->max_diff=3;
    opt->max_top2=1000; // so that stock's -R stop (more than 30 best loci) does not end it first
    // read_r has 31 equally good converted loci plus worse ones; a small lookup budget caps it.
    const int n=64;
    const auto fq=write_fq("capped-dups.fq",std::vector<std::string>(n,ref().read_r));
    // Budget 32 stops the search after all 31 ties and 1 worse locus. (The read's certified stop
    // completes it at 33 lookups, so a larger budget no longer caps it.)
    for (int keep_strata : {1,0}) for (int budget : {32}) {
        CAPTURE(keep_strata); CAPTURE(budget);
        ba::aln_meth_opt_t mo; mo.p_best=budget; mo.p_second=0; mo.cert_budget=budget;
        // The 31 ties are counted under collapsed scoring (the mirror cell is free too).
        mo.m.meth_scoring=MEM_METH_SCORING_COLLAPSED;
        ba::aln_meth_opt_finish(&mo);
        auto *input=ba::bwa_seq_open(fq.c_str()); int got=0;
        auto *reads=ba::bwa_read_seq(input,n,&got,BWA_MODE_COMPREAD,0);
        REQUIRE(got==n);
        std::vector<ba::aln_meth_read_t> batch(n);
        ba::aln_dup_state_t dup;
        const int n_dups=ba::aln_meth_search_batch(bwt,&mr,&mo,n,reads,opt,2,1,0,keep_strata,3,&dup,batch.data());
        REQUIRE(n_dups==n-1); // every copy took the duplicate path
        REQUIRE(batch[0].flags!=0);
        REQUIRE(batch[0].c1==31); REQUIRE(batch[0].c2>=1); // the draw matters and worse loci were dropped
        CHECK(batch[0].hits.size()==1u); // an incomplete read keeps only its main hit once its copies are drawn
        std::set<bwtint_t> drawn;
        for (int i=0;i<n;++i) {
            CAPTURE(i);
            // Independent reference: the copy searched on its own, at its own ordinal.
            ba::aln_meth_read_t single; ba::aln_dup_state_t single_dup;
            ba::aln_meth_search_batch(bwt,&mr,&mo,1,reads+i,opt,1,1,i,keep_strata,3,&single_dup,&single);
            REQUIRE(batch[i].main>=0); REQUIRE(single.main>=0);
            // The whole stored record: placement, counts, span and CIGAR.
            auto same=[&](const ba::aln_meth_hit_t &x,const ba::aln_meth_hit_t &y) {
                CHECK(std::make_tuple(x.rid,x.hyp,x.strand,x.pos,x.cost,x.span)==
                      std::make_tuple(y.rid,y.hyp,y.strand,y.pos,y.cost,y.span));
                CHECK(std::make_tuple(x.n_mm,x.n_gapo,x.n_gape,x.n_conv)==
                      std::make_tuple(y.n_mm,y.n_gapo,y.n_gape,y.n_conv));
                CHECK(cigar_of(batch[i],x)==cigar_of(single,y));
            };
            const auto &a=batch[i].hits[batch[i].main], &b=single.hits[single.main];
            same(a,b);
            CHECK(batch[i].c1==single.c1); CHECK(batch[i].c2==single.c2);
            REQUIRE(batch[i].hits.size()==single.hits.size());
            CHECK(batch[i].main==single.main);
            for (size_t k=0;k<batch[i].hits.size();++k) {
                const auto &x=batch[i].hits[k], &y=single.hits[k];
                same(x,y);
                CHECK(x.cost==a.cost);
            }
            drawn.insert(a.pos);
        }
        CHECK(drawn.size()>=2); // copies draw different loci, so a shared main would fail
        ba::bwa_free_read_seq(n,reads); ba::bwa_seq_close(input);
    }
    {
        // A complete paired-end copy is neither trimmed nor shrunk, so only a fresh copy frees the
        // buffer a reused result carries over from the previous batch.
        ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
        auto *input=ba::bwa_seq_open(fq.c_str()); int got=0;
        auto *reads=ba::bwa_read_seq(input,n,&got,BWA_MODE_COMPREAD,0);
        REQUIRE(got==n);
        std::vector<ba::aln_meth_read_t> batch(n);
        for (auto &b:batch) b.hits.reserve(256);
        ba::aln_dup_state_t dup;
        REQUIRE(ba::aln_meth_search_batch(bwt,&mr,&mo,n,reads,opt,2,1,0,1,3,&dup,batch.data())==n-1);
        REQUIRE(batch[0].flags==0); REQUIRE(batch[0].hits.size()>1);
        for (int i=1;i<n;++i) {
            CAPTURE(i);
            CHECK(batch[i].hits.size()==batch[0].hits.size());
            CHECK(batch[i].hits.capacity()==batch[i].hits.size());
        }
        ba::bwa_free_read_seq(n,reads); ba::bwa_seq_close(input);
    }
    free(opt); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: identical reads with different --known-snvs candidates do not share a search")
{
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str()); fmi.load_index(false,1);
    auto *bwt=ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    auto *opt=ba::gap_init_opt(); opt->fnr=-1; opt->max_diff=2;
    // A site at c1[q] (A or T) with ALT G. The read, read 1 unmethylated, is c1[q - 10, q + 15) with
    // G at the site and two A<->G mismatches: three differences, over the budget of 2, so its own
    // search finds nothing; the site's window as a candidate places it with G (two).
    int q=1005;
    while (ref().c1[q]!='A' && ref().c1[q]!='T') ++q;
    std::string read=ref().c1.substr(q-10,25);
    read[10]='G';
    int n_mm=0;
    for (int k : {3,17,6,20,2,22,4,18})
        if (n_mm<2 && (read[k]=='A' || read[k]=='G')) read[k]=read[k]=='A'?'G':'A', ++n_mm;
    REQUIRE(n_mm==2);
    read=conv(read,'C','T');
    ba::ks_sites_t sites;
    sites.by_contig.assign(mr.bns->n_seqs,{});
    sites.by_contig[0]={{q,(uint8_t)(ref().c1[q]=='A'?0:3),2}};
    sites.n_sites=1;
    mr.known_snvs=&sites;
    const int n=8;
    const auto fq=write_fq("ks-dups.fq",std::vector<std::string>(n,read));
    // Only the odd copies have the window (as an incomplete window search gives one copy and not another).
    const int64_t rb=mr.bns->anns[0].offset+q-10;
    std::vector<ba::aln_meth_extra_t> extra(n);
    for (int i=1;i<n;i+=2) extra[i].rows={{0,0,1,rb,rb+25,{}}};
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
    auto *input=ba::bwa_seq_open(fq.c_str()); int got=0;
    auto *reads=ba::bwa_read_seq(input,n,&got,BWA_MODE_COMPREAD,0);
    REQUIRE(got==n);
    std::vector<ba::aln_meth_read_t> batch(n);
    ba::aln_dup_state_t dup;
    // every copy but the first of each candidate set shares its search
    CHECK(ba::aln_meth_search_batch(bwt,&mr,&mo,n,reads,opt,1,1,0,0,3,&dup,batch.data(),extra.data())==n-2);
    for (int i=0;i<n;++i) {
        CAPTURE(i);
        ba::aln_meth_read_t single; ba::aln_dup_state_t single_dup;
        ba::aln_meth_search_batch(bwt,&mr,&mo,1,reads+i,opt,1,1,i,0,3,&single_dup,&single,&extra[i]);
        REQUIRE((single.main>=0)==(i%2==1)); // the test's premise: only the candidate places it
        REQUIRE(batch[i].main==single.main);
        CHECK(batch[i].c1==single.c1); CHECK(batch[i].c2==single.c2);
        REQUIRE(batch[i].hits.size()==single.hits.size());
        for (size_t k=0;k<single.hits.size();++k) {
            const auto &x=batch[i].hits[k], &y=single.hits[k];
            CHECK(std::make_tuple(x.rid,x.hyp,x.strand,x.pos,x.cost,x.span,x.alt,
                                  x.n_cig,x.n_conv,x.n_mm,x.n_gapo,x.n_gape)==
                  std::make_tuple(y.rid,y.hyp,y.strand,y.pos,y.cost,y.span,y.alt,
                                  y.n_cig,y.n_conv,y.n_mm,y.n_gapo,y.n_gape));
            if (x.n_cig==y.n_cig) { // the operations, not the cig field (an offset into r.cig)
                const uint32_t *cx=ba::aln_meth_hit_cigar(batch[i],x), *cy=ba::aln_meth_hit_cigar(single,y);
                CHECK(std::vector<uint32_t>(cx,cx+x.n_cig)==std::vector<uint32_t>(cy,cy+y.n_cig));
            }
        }
    }
    ba::bwa_free_read_seq(n,reads); ba::bwa_seq_close(input);
    free(opt); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: certificate counts retain the compact cache footprint")
{
    CHECK(sizeof(bwa_aln::aln_meth_cert_counts_t) <= 64);
}

TEST_CASE("aln_meth: saturated certificates keep exact counts and use stock MAPQ")
{
    namespace ba = bwa_aln;
    // The new kind preserves both internal counts; stock's formula, not a new forcing path, gives MAPQ.
    struct Case { int n, winners, mm, limit, repeat_limit, cert, mapq; };
    for (const Case &c : {Case{178, 1, 1, 2, 5, 0, 1},
                          Case{179, 1, 1, 2, 5, ba::ALN_METH_CERT_SATURATED, 0},
                          Case{179, 3, 1, 2, 5, ba::ALN_METH_CERT_SATURATED, 0},
                          Case{179, 179, 1, 2, 179, ba::ALN_METH_CERT_SATURATED, 0},
                          Case{179, 1, 2, 2, 5, 0, 25},
                          Case{179, 6, 1, 2, 5, ba::ALN_METH_CERT_REPEAT, 0},
                          Case{256, 1, 1, 2, 5, ba::ALN_METH_CERT_CROWDED, 0}}) {
        CAPTURE(c.n); CAPTURE(c.winners); CAPTURE(c.mm); CAPTURE(c.repeat_limit);
        auto *opt = ba::gap_init_opt(); opt->max_diff = c.limit; opt->max_top2 = c.repeat_limit;
        ba::aln_meth_opt_t mo;
        mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
        ba::aln_meth_opt_finish(&mo);
        ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo;
        ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = c.limit; job.score_cut = INT_MAX;
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_t slot;
        slot.grp = &group; slot.job = &job; slot.res = &result;
        slot.best = 3 * c.mm; slot.max_diff = c.limit; slot.cert = slot.cut = slot.keep = 1;
        for (int i = 0; i < c.n; ++i) {
            ba::aln_meth_occ_t o{};
            o.cost = slot.best; o.n_mm = c.mm; o.n_conv = i < c.winners ? 0 : 1;
            o.pos = o.alignment.rb = 100 * i;
            result.occ.push_back(o);
        }
        CHECK(ba::aln_meth_boundary(&slot, (int)slot.best) == 0); // no certificate in an open best stratum
        CHECK(ba::aln_meth_boundary(&slot, (int)slot.best + 1) == (c.cert ? 1 : 0));
        CHECK(result.cert == c.cert);
        CHECK(result.flags == 0);
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.c1 == c.winners);
        CHECK(result.c2 == c.n - c.winners);
        CHECK(result.n_conv_moved == c.n - c.winners);
        ba::bwa_seq_t seq{}; seq.c1 = result.c1; seq.c2 = result.c2; seq.n_mm = c.mm;
        ba::bwase_initialize();
        CHECK(ba::bwa_approx_mapQ(&seq, c.limit) == c.mapq);
        free(opt);
    }
}

TEST_CASE("aln_meth: a read already flagged incomplete is never certified")
{
    namespace ba = bwa_aln;
    // -m (or the CIGAR budget) can flag a read while its pending rows are still flushed; a flush
    // that then reaches a certificate's counts must not also certify it. flag 0 is the control:
    // unflagged, the same rows do certify.
    for (int flag : {0, (int)ba::ALN_METH_BIND_M, (int)ba::ALN_METH_BIND_CIGAR}) {
        for (int n : {256, 179}) { // a crowded and a saturated certificate when unflagged
            CAPTURE(flag); CAPTURE(n);
            auto *opt = ba::gap_init_opt(); opt->max_diff = 2; opt->max_top2 = 5;
            ba::aln_meth_opt_t mo;
            mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
            ba::aln_meth_opt_finish(&mo);
            ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo;
            ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 2; job.score_cut = INT_MAX;
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_t slot;
            slot.grp = &group; slot.job = &job; slot.res = &result;
            slot.best = 3; slot.max_diff = 2; slot.cert = slot.cut = slot.keep = 1;
            for (int i = 0; i < n; ++i) {
                ba::aln_meth_occ_t o{};
                o.cost = slot.best; o.n_mm = 1; o.n_conv = i < 1 ? 0 : 1;
                o.pos = o.alignment.rb = 100 * i;
                result.occ.push_back(o);
            }
            result.flags = flag;
            if (!flag) {
                CHECK(ba::aln_meth_boundary(&slot, (int)slot.best + 1) == 1);
                CHECK(result.cert == (n == 256 ? (int)ba::ALN_METH_CERT_CROWDED : (int)ba::ALN_METH_CERT_SATURATED));
                CHECK(slot.stop != 0);
                CHECK(result.flags == 0);
            } else {
                CHECK(ba::aln_meth_boundary(&slot, (int)slot.best + 1) == 0); // not ended by a certificate
                CHECK(result.cert == 0);
                CHECK(slot.stop == 0);
                CHECK(result.flags == flag);
            }
            free(opt);
        }
    }
}

TEST_CASE("aln_meth: a dropped unrepresentable row that could compete blocks a certificate")
{
    namespace ba = bwa_aln;
    // A window dropped as unrepresentable (unrep_cost its cost bound, 0 for an over-long span)
    // leaves the read incomplete at finish when it is within best + M; such a read is never
    // certified. A dropped row past best + M cannot compete and leaves the certificate.
    for (int64_t unrep : {(int64_t)0, (int64_t)6, (int64_t)7}) {
        for (int n : {256, 179}) { // a crowded and a saturated certificate otherwise
            CAPTURE(unrep); CAPTURE(n);
            auto *opt = ba::gap_init_opt(); opt->max_diff = 2; opt->max_top2 = 5;
            REQUIRE(opt->s_mm == 3); // best + M = 6
            ba::aln_meth_opt_t mo;
            mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
            ba::aln_meth_opt_finish(&mo);
            ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo;
            ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 2; job.score_cut = INT_MAX;
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_t slot;
            slot.grp = &group; slot.job = &job; slot.res = &result;
            slot.best = 3; slot.max_diff = 2; slot.cert = slot.cut = slot.keep = 1;
            for (int i = 0; i < n; ++i) {
                ba::aln_meth_occ_t o{};
                o.cost = slot.best; o.n_mm = 1; o.n_conv = i < 1 ? 0 : 1;
                o.pos = o.alignment.rb = 100 * i;
                result.occ.push_back(o);
            }
            result.n_unrepresentable = 1; slot.unrep_cost = unrep;
            const bool competes = unrep <= 6;
            CHECK(ba::aln_meth_boundary(&slot, (int)slot.best + 1) == (competes ? 0 : 1));
            CHECK(result.cert == (competes ? 0 : n == 256 ? (int)ba::ALN_METH_CERT_CROWDED : (int)ba::ALN_METH_CERT_SATURATED));
            CHECK((slot.stop != 0) == !competes);
            CHECK(result.flags == 0);
            free(opt);
        }
    }
}

TEST_CASE("aln_meth: a repeat draw is placed only where the finish keeps its locus")
{
    namespace ba = bwa_aln;
    auto *opt = ba::gap_init_opt(); opt->max_diff = 3;
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot;
    slot.grp = &group; slot.res = &result; slot.best = 3;
    auto row = [](int64_t rb, int n_mm, int n_gapo, int64_t cost = 3) {
        ba::aln_meth_occ_t o{}; o.cost = cost; o.n_mm = n_mm; o.n_gapo = n_gapo;
        o.pos = o.alignment.rb = rb;
        return o;
    };
    // Verified best loci: one at 100 with one difference (the top-2 ceiling is then 2), and one
    // at 200 whose kept row has three differences (a same-cost path that won its locus on CIGAR
    // order), which the finish drops.
    for (auto o : {row(100, 1, 0), row(200, 1, 2)}) {
        slot.loci.insert(ba::aln_meth_locus_key_t{o.rid, o.hyp, o.strand, o.alignment.rb}, result.occ.size());
        result.occ.push_back(o);
    }
    const int64_t ceiling = 2;
    ba::aln_meth_locus_key_t key{};
    auto p = row(200, 1, 0); // within the ceiling, but its locus keeps the over-ceiling row
    CHECK_FALSE(ba::aln_meth_draw_place(&slot, p, INT_MAX, ceiling, &key));
    CHECK(result.occ.size() == 2);
    p = row(100, 1, 0); // a kept best locus
    CHECK(ba::aln_meth_draw_place(&slot, p, INT_MAX, ceiling, &key));
    CHECK(key.rb == 100);
    CHECK(result.occ.size() == 2);
    p = row(300, 1, 0); // a new best locus: added as drawn
    CHECK(ba::aln_meth_draw_place(&slot, p, INT_MAX, ceiling, &key));
    CHECK(key.rb == 300);
    REQUIRE(result.occ.size() == 3);
    CHECK(result.occ[2].drawn == 1);
    p = row(400, 3, 0); // over the ceiling
    CHECK_FALSE(ba::aln_meth_draw_place(&slot, p, INT_MAX, ceiling, &key));
    p = row(500, 1, 0, 4); // not a best-cost row
    CHECK_FALSE(ba::aln_meth_draw_place(&slot, p, INT_MAX, ceiling, &key));
    CHECK(result.occ.size() == 3);
    free(opt);
}

TEST_CASE("aln_meth: saturated certificates exclude drawn and over-ceiling rows")
{
    namespace ba = bwa_aln;
    auto *opt = ba::gap_init_opt(); opt->max_diff = 3; opt->max_top2 = 5;
    ba::aln_meth_opt_t mo;
    mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo;
    ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 3; job.score_cut = INT_MAX;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot;
    slot.grp = &group; slot.job = &job; slot.res = &result;
    slot.best = 3; slot.max_diff = 3; slot.cert = 1;
    for (int i = 0; i < 178; ++i) {
        ba::aln_meth_occ_t o{}; o.cost = 3; o.n_mm = 1; o.n_conv = i ? 2 : 1;
        result.occ.push_back(o);
    }
    auto outside = result.occ[0]; outside.n_mm = 3; outside.n_conv = 0;
    result.occ.push_back(outside);
    auto drawn = result.occ[0]; drawn.drawn = 1; drawn.n_conv = 0;
    result.occ.push_back(drawn);
    CHECK(ba::aln_meth_boundary(&slot, 4) == 0);
    CHECK(result.cert == 0);
    free(opt);
}

TEST_CASE("aln_meth: a saturated certificate is not a mirror-free R stop")
{
    // The CLI rejects conversion-blind with TAPS/neutral, the only mode taking the new kind.
    // Exercise its low-level observer anyway: real mirror-free stops and a past-window boundary
    // are known, but a high-R stop inside the mirror-free window leaves its worse stratum unknown.
    namespace ba = bwa_aln;
    struct Case { int r, next, mirror, need, mf_stop; };
    for (const Case &c : {Case{5, 4, 0, 0, 1}, Case{179, 4, 0, 1, 0},
                          Case{179, 7, 0, 0, 0}, Case{179, 4, 1, 0, 0}}) {
        CAPTURE(c.r); CAPTURE(c.next); CAPTURE(c.mirror);
        auto *opt = ba::gap_init_opt(); opt->max_diff = 2; opt->max_top2 = c.r;
        ba::aln_meth_opt_t mo;
        mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
        ba::aln_meth_opt_finish(&mo);
        ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo;
        ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 2; job.score_cut = INT_MAX;
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_t slot;
        slot.grp = &group; slot.job = &job; slot.res = &result;
        slot.best = slot.mf_best = 3; slot.max_diff = 2; slot.cert = slot.blind = 1;
        for (int i = 0; i < 179; ++i) {
            ba::aln_meth_occ_t o{}; o.cost = 3; o.n_mm = 1; o.n_conv = i ? 1 : 0;
            o.pos = o.alignment.rb = 100 * i;
            result.occ.push_back(o);
        }
        if (c.mirror) {
            auto row = result.occ[0]; row.n_mirror = 1; row.pos = row.alignment.rb = 50000;
            result.mirror_rows.push_back(row); // mirror-free best 0, its window ends at 3
        }
        CHECK(ba::aln_meth_boundary(&slot, c.next) == 1);
        CHECK(result.cert == ba::ALN_METH_CERT_SATURATED);
        CHECK(result.flags == 0);
        CHECK(slot.blind_need == c.need);
        CHECK(slot.mf_stop == c.mf_stop);
        CHECK(slot.stop == ba::ALN_METH_STOP_CERT);
        free(opt);
    }
}

TEST_CASE("aln_meth: saturated copies keep exact X0 and draw only verified conversion winners")
{
    namespace ba = bwa_aln;
    auto &fixture = saturated_ref();
    FMI_search fmi((fixture.fa + ".meth").c_str()); fmi.load_index(false, 1);
    auto *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fixture.fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    opt->fnr = -1; opt->max_diff = 2; opt->max_top2 = 5; opt->seed_len = 1024;
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1; mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
    mo.m.meth_tags = MEM_METH_TAG_XR | MEM_METH_TAG_XG | MEM_METH_TAG_XM;
    ba::aln_meth_opt_finish(&mo);
    ba::bwase_initialize();
    auto run = [&](int kind, int share, int threads, int n, int repeat_limit) {
        CAPTURE(kind); CAPTURE(share); CAPTURE(threads); CAPTURE(repeat_limit);
        opt->max_top2 = repeat_limit;
        const int winners = kind == 1 ? 3 : 1;
        const int loci = kind == 2 ? 256 : 179;
        const int cert = winners > repeat_limit ? ba::ALN_METH_CERT_REPEAT :
                         kind == 2 ? ba::ALN_METH_CERT_CROWDED : ba::ALN_METH_CERT_SATURATED;
        const bool saturated = cert == ba::ALN_METH_CERT_SATURATED;
        const std::string fq = write_fq_in(fixture.tmp.path(), "copies.fq", std::vector<std::string>(n, fixture.read[kind]));
        auto *input = ba::bwa_seq_open(fq.c_str()); REQUIRE(input != nullptr);
        int got = 0;
        auto *reads = ba::bwa_read_seq(input, n, &got, BWA_MODE_COMPREAD, 0);
        REQUIRE(got == n); REQUIRE(reads != nullptr);
        std::vector<ba::aln_meth_read_t> results(n);
        ba::aln_dup_state_t dup;
        const int verbose = bwa_verbose; bwa_verbose = 4;
        std::string log;
        {
            bwa_tests::StderrCapture capture;
            const int copies = ba::aln_meth_search_batch(bwt, &mr, &mo, n, reads, opt, threads, 1, 0, 0,
                                                        10000, share ? &dup : nullptr, results.data());
            CHECK(copies == (share ? n - 1 : 0));
            log = capture.text();
        }
        bwa_verbose = verbose;
        CHECK(log.find("; 0 incomplete;") != std::string::npos);
        CHECK(log.find("; " + std::to_string(cert == ba::ALN_METH_CERT_REPEAT ? n : 0) +
                       " repeat certificates; " + std::to_string(cert == ba::ALN_METH_CERT_CROWDED ? n : 0) +
                       " crowded certificates; " + std::to_string(saturated ? n : 0) +
                       " saturated certificates;") != std::string::npos);
        for (const auto &r : results) {
            CHECK(r.flags == 0);
            CHECK(r.cert == cert);
            CHECK(r.c1 == winners);
            CHECK(r.c2 >= loci - winners); // kept internally for stock MAPQ, never replaced by zero
            if (cert != ba::ALN_METH_CERT_REPEAT) CHECK(r.copy_draw.empty());
            // a crowded or saturated read can leave worse loci unverified: it keeps only its main hit
            CHECK(r.hits.size() == (cert == ba::ALN_METH_CERT_REPEAT ? (size_t)loci : 1u));
        }
        ba::aln_meth_finish_se(&mr, &mo, opt, 10000, n, reads, results.data());
        kstring_t sam = {0, 0, nullptr};
        for (int i = 0; i < n; ++i) {
            CHECK((int)reads[i].mapQ == 0);
            CHECK((int)reads[i].c1 == winners);
            CHECK((int)reads[i].c2 == results[i].c2);
            ba::aln_meth_print_sam1(&sam, &mr, &mo, reads + i, &results[i], 1, nullptr, BWA_MODE_COMPREAD, repeat_limit);
        }
        const std::string text(sam.s, sam.l); free(sam.s);
        std::istringstream in(text);
        const auto records = parse_records(in);
        REQUIRE((int)records.size() == n);
        for (const auto &r : records) {
            CHECK(r.flag == 0);
            // fatal: the tag oracles below index the fixture at pos - 1 over seq
            REQUIRE(r.rname == (kind == 0 ? "sat-one" : kind == 1 ? "sat-three" : "sat-crowded"));
            REQUIRE((r.pos == 101 || (kind == 1 && (r.pos == 9001 || r.pos == 17901))));
            CHECK(r.mapq == 0);
            CHECK(r.cigar == "60M");
            REQUIRE(r.seq == fixture.read[kind]);
            CHECK(r.qual == std::string(60, 'I'));
            CHECK(tag_value(r, "X0:i") == std::to_string(winners));
            if (cert == ba::ALN_METH_CERT_CROWDED) CHECK(tag_value(r, "X1:i") == "255");
            else CHECK(r.tag.count("X1:i") == 0);
            CHECK(r.tag.count("XA:Z") == (cert == ba::ALN_METH_CERT_REPEAT ? 1u : 0u)); // no partial XA
            if (cert == ba::ALN_METH_CERT_REPEAT && r.tag.count("XA:Z")) {
                // every planted locus but the primary, once each: forward, 60M, NM 1
                std::set<int> want, seen;
                for (int k = 0; k < loci; ++k) if (101 + 100 * k != r.pos) want.insert(101 + 100 * k);
                std::istringstream xa(tag_value(r, "XA:Z"));
                std::string hit;
                int listed = 0;
                while (std::getline(xa, hit, ';')) {
                    if (hit.empty()) continue;
                    ++listed;
                    std::istringstream field(hit);
                    std::string name, pos, cigar, nm;
                    std::getline(field, name, ','); std::getline(field, pos, ',');
                    std::getline(field, cigar, ','); std::getline(field, nm, ',');
                    CHECK(name == "sat-three");
                    REQUIRE(pos.size() > 1);
                    CHECK(pos[0] == '+');
                    CHECK(cigar == "60M");
                    CHECK(nm == "1");
                    seen.insert(std::stoi(pos.substr(1)));
                }
                CHECK(listed == loci - 1);
                CHECK(seen == want);
            }
            CHECK(tag_value(r, "NM:i") == "1");
            CHECK(tag_value(r, "MD:Z") == expected_md(fixture.genome[kind], r.pos - 1, r.seq));
            CHECK(tag_value(r, "XR:Z") == "CT");
            CHECK(tag_value(r, "XG:Z") == "CT");
            CHECK(tag_value(r, "XM:Z") == expected_xm(fixture.genome[kind], r.pos - 1, r.seq, true, true));
        }
        // A later read in a reused slot must not inherit the certificate, counts or copy metadata.
        ba::aln_meth_group_t group; group.ref = &mr; group.mo = &mo; group.opt = opt;
        ba::aln_meth_slot_t slot; slot.grp = &group;
        ba::aln_meth_slot_start(&slot, reads, &results[0], n, 2, 0);
        CHECK(results[0].cert == 0); CHECK(results[0].flags == 0);
        CHECK(results[0].c1 == 0); CHECK(results[0].c2 == 0);
        CHECK(results[0].hits.empty()); CHECK(results[0].copy_draw.empty());
        ba::bwa_free_read_seq(n, reads); CHECK(ba::bwa_seq_close(input) == 0);
        return text;
    };
    run(0, 1, 1, 8, 5); // a single conversion winner: 178 displaced ties give stock MAPQ 0
    const std::string alone = run(1, 0, 1, 96, 5);
    CHECK(run(1, 0, 4, 96, 5) == alone);
    CHECK(run(1, 1, 4, 96, 5) == alone);
    // Ordinary certificates retain their existing large-cap XA contracts and separate counters.
    run(1, 1, 4, 8, 1);
    run(2, 1, 4, 8, 5);
    std::istringstream in(alone);
    std::map<int, int> draws;
    for (const auto &r : parse_records(in)) ++draws[r.pos];
    REQUIRE(draws.size() == 3);
    double chi2 = 0;
    for (int pos : {101, 9001, 17901}) chi2 += (draws[pos] - 32.0) * (draws[pos] - 32.0) / 32.0;
    CAPTURE(chi2);
    CHECK(chi2 < 13.82); // two degrees of freedom, p = 0.001
    ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt); free(opt);
}

TEST_CASE("aln_meth: the work report distinguishes certificates from ordinary repeats")
{
    namespace ba = bwa_aln;
    ba::aln_meth_read_t result[5];
    result[0].c1 = 31; // ordinary repeat, not a certificate
    result[1].cert = ba::ALN_METH_CERT_REPEAT;
    result[2].cert = ba::ALN_METH_CERT_CROWDED;
    result[3].flags = ba::ALN_METH_BIND_BEST;
    result[4].cert = ba::ALN_METH_CERT_SATURATED;
    result[1].n_wide = 2; result[1].n_wide_rows = 300; result[1].n_wide_cert = 1;
    result[4].n_wide = 1; result[4].n_wide_rows = 257; result[4].n_wide_done = 1;
    const int verbose = bwa_verbose;
    bwa_verbose = 4;
    std::string text;
    {
        bwa_tests::StderrCapture capture;
        ba::aln_meth_report(1, 5, result);
        text = capture.text();
    }
    bwa_verbose = verbose;
    CHECK(text.find("; 1 incomplete;") != std::string::npos);
    CHECK(text.find("; 1 repeat certificates; 1 crowded certificates; 1 saturated certificates;") != std::string::npos);
    CHECK(text.find("; 3 wide intervals verified in pseudo-random order (557 SA lookups; 1 ended by a certificate, 1 completed);")
          != std::string::npos);
}

TEST_CASE("aln_meth: the certificate lookup cap is --meth-cert-budget, else the ordinary budget")
{
    namespace ba = bwa_aln;
    ba::aln_meth_opt_t mo;
    CHECK(mo.cert_budget == -1);
    CHECK(ba::aln_meth_cert_cap(&mo) == 4596); // p_best + p_second
    mo.p_best = 40; mo.p_second = 2;
    CHECK(ba::aln_meth_cert_cap(&mo) == 42);
    mo.p_best = -50; // a negative total is no budget at all
    CHECK(ba::aln_meth_cert_cap(&mo) == 0);
    for (int budget : {0, 1, 65536}) {
        CAPTURE(budget);
        mo.cert_budget = budget;
        CHECK(ba::aln_meth_cert_cap(&mo) == budget);
    }
}

TEST_CASE("aln_meth: an open best stratum neither certifies nor gives up on the ordinary budget")
{
    namespace ba = bwa_aln;
    for (bool conversions : {false, true})
        for (int next : {2, 3, 4})
            for (int budget : {0, 4596, 5000})
                for (int lookups : {0, 4595, 4596, 4597, 5000}) {
                    CAPTURE(conversions); CAPTURE(next); CAPTURE(budget); CAPTURE(lookups);
                    auto *opt = ba::gap_init_opt();
                    opt->max_top2 = 30; opt->max_diff = 5;
                    ba::aln_meth_opt_t mo;
                    mo.p_best = budget; mo.p_second = 0;
                    mo.m.meth_chem = conversions ? METH_CHEM_TAPS : METH_CHEM_EMSEQ;
                    mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
                    ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo;
                    ba::gap_job_t job = {}; job.opt = *opt;
                    job.max_diff = 5; job.score_cut = INT_MAX;
                    ba::aln_meth_read_t result; result.n_lookups = lookups;
                    ba::aln_meth_slot_t slot;
                    slot.grp = &group; slot.job = &job; slot.res = &result;
                    slot.best = 3; slot.max_diff = 5; slot.cert = slot.cut = 1;
                    for (int i = 0; i < 32; ++i) {
                        ba::aln_meth_occ_t row{};
                        row.cost = 3; row.n_mm = row.n_conv = 1;
                        row.pos = row.alignment.rb = 100 * i;
                        result.occ.push_back(row);
                    }
                    // Past the ordinary budget or not, a tie-break repeat whose best stratum is still
                    // open (next == 3) goes on: only its lookup budget (flush_cert) can end it.
                    const bool repeat = next > 3;
                    CHECK(ba::aln_meth_boundary(&slot, next) == repeat);
                    CHECK(result.cert == (repeat ? ba::ALN_METH_CERT_REPEAT : 0));
                    CHECK(result.flags == 0);
                    CHECK(slot.stop == (repeat ? ba::ALN_METH_STOP_CERT : 0));
                    CHECK(result.n_lookups == lookups);
                    free(opt);
                }
}

TEST_CASE("aln_meth: a read stopped on CIGAR storage is never certified")
{
    // 32 best loci over -R 30 certify a repeat at the next boundary, but a read whose CIGAR storage
    // already failed (a chunk can reach the cap just before the certificate check) keeps that stop.
    namespace ba = bwa_aln;
    for (const bool stopped : {false, true}) {
        CAPTURE(stopped);
        auto *opt = ba::gap_init_opt();
        opt->max_top2 = 30; opt->max_diff = 5;
        ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
        ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo;
        ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 5; job.score_cut = INT_MAX;
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_t slot;
        slot.grp = &group; slot.job = &job; slot.res = &result;
        slot.best = 3; slot.max_diff = 5; slot.cert = slot.cut = 1;
        for (int i = 0; i < 32; ++i) {
            ba::aln_meth_occ_t row{};
            row.cost = 3; row.n_mm = 1;
            row.pos = row.alignment.rb = 100 * i;
            result.occ.push_back(row);
        }
        if (stopped) { result.flags = ba::ALN_METH_BIND_CIGAR; slot.stop = ba::ALN_METH_STOP_CIGAR; }
        CHECK(ba::aln_meth_boundary(&slot, 4) == 1);
        CHECK(result.cert == (stopped ? 0 : ba::ALN_METH_CERT_REPEAT));
        CHECK(result.flags == (stopped ? ba::ALN_METH_BIND_CIGAR : 0));
        CHECK(slot.stop == (stopped ? ba::ALN_METH_STOP_CIGAR : ba::ALN_METH_STOP_CERT));
        free(opt);
    }
}

TEST_CASE("aln_meth: closed certificate counts follow real stored insertions and replacements")
{
    namespace ba = bwa_aln;
    // 254 one-mismatch loci, one exact best, and a locus first reached with a deletion.
    // Its 1M1D31M path costs 3 (outside best + M); its 32M path costs 1 (inside).
    bwa_tests::TempDir tmp{"aln_meth_cert_store"};
    const std::string fa = tmp.unique_file(), read = "G" + std::string(31, 'A');
    std::string worse = read; worse[16] = 'C';
    std::string outside = worse; outside[20] = 'C';
    std::string genome;
    std::vector<int64_t> positions;
    auto append = [&](const std::string &s) {
        positions.push_back(genome.size());
        genome += s + std::string(32, 'C');
    };
    for (int i = 0; i < 254; ++i) append(worse);
    append(read); // 254: exact best
    append("GC" + std::string(31, 'A')); // 255: replacement target
    append(outside); // 256: insertion outside best + M
    append(worse); // 257: insertion inside best + M
    append(outside); // 258: a found ALT window, resolved only at finish
    REQUIRE(aln_test::write_test_fasta(fa, {{"loci", genome}}));
    std::vector<std::string> args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &s : args) argv.push_back(&s[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    FMI_search fmi((fa + ".meth").c_str()); fmi.load_index(false, 1, true, BWAMEM_HUGETLB_OFF, false); // private index: no shm attach
    auto *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    // Map these forward OT windows to real SA rows once; no injected occurrences or SA cache.
    std::vector<bwtint_t> rows(positions.size(), (bwtint_t)-1);
    bwtint_t deletion_row = (bwtint_t)-1;
    for (bwtint_t k = 0; k <= bwt->seq_len; ++k) {
        int strand = 0;
        const auto sa = ba::bwt_sa(bwt, k);
        const auto del_pos = ba::bwa_pos_from_sa(mr.conv_bns, sa, 33, &strand);
        if (del_pos == (bwtint_t)(mr.conv_bns->anns[1].offset + positions[255]) && !strand)
            deletion_row = k;
        const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, sa, 32, &strand);
        if (pos == (bwtint_t)-1 || strand || bns_pos2rid(mr.conv_bns, pos) != 1) continue;
        const int64_t rb = pos - mr.conv_bns->anns[1].offset;
        const auto at = std::lower_bound(positions.begin(), positions.end(), rb);
        if (at != positions.end() && *at == rb) rows[at - positions.begin()] = k;
    }
    for (auto row : rows) REQUIRE(row != (bwtint_t)-1);
    REQUIRE(deletion_row != (bwtint_t)-1);
    const auto fq = write_fq_in(tmp.path(), "read.fq", {read});
    auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 1);
    auto *opt = ba::gap_init_opt();
    opt->s_mm = 1; opt->s_gapo = 3; opt->s_gape = 1;
    opt->max_diff = 5; opt->max_top2 = 30;
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;
    group.opt = opt; group.mo = &mo; group.ref = &mr; group.bwt = bwt;
    group.n_slots = 1; group.slot.resize(1);
    ba::gap_slot_core_t core = {}; group.cores = &core;
    core.job.opt = *opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
    auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_start(&slot, reads, &result, 0, 5, 0);
    // Populate before closure, without the cuts, so even the cost-3 path is stored.
    slot.cert = slot.cut = 0;
    ba::gap_entry_t exact = {}, deletion = {};
    deletion.n_del = deletion.n_gapo = 1;
    deletion.last_diff_pos = (int)ALN_METH_GAP(30, 1, 1); // deletion after the first query base
    auto flush = [&] {
        core.state = ba::GAP_SLOT_PARKED;
        ba::aln_meth_flush_parked(&group);
    };
    for (int i = 0; i < 255; ++i) ba::aln_meth_hit(&slot, &exact, rows[i], rows[i]);
    ba::aln_meth_hit(&slot, &deletion, deletion_row, deletion_row);
    flush();
    REQUIRE(result.occ.size() == 256);
    REQUIRE(result.occ.back().cost == 3);
    REQUIRE(result.occ.back().n_gapo == 1);
    slot.cert = slot.cut = 1;
    CHECK(ba::aln_meth_boundary(&slot, 1) == 0);
    CHECK(slot.cert_counts.worse == 254);
    CHECK(result.cert == 0);
    // Leave cuts off so the losing path and out-of-window insertion reach real storage.
    slot.cut = 0;
    deletion.last_diff_pos = (int)ALN_METH_GAP(29, 1, 1);
    ba::aln_meth_hit(&slot, &deletion, deletion_row, deletion_row);
    ba::aln_meth_hit(&slot, &exact, rows[256], rows[256]);
    flush();
    CHECK(result.occ.size() == 257);
    CHECK(result.occ[255].cost == 3);
    CHECK(ba::aln_meth_boundary(&slot, 1) == 0);
    CHECK(slot.cert_counts.worse == 254);
    slot.cut = 1;
    SUBCASE("a same-size winning replacement enters the count") {
        ba::aln_meth_hit(&slot, &exact, rows[255], rows[255]);
        flush();
        REQUIRE(result.occ.size() == 257);
        CHECK(result.occ[255].cost == 1);
        CHECK(result.occ[255].n_mm == 1);
        CHECK(result.occ[255].n_gapo == 0);
    }
    SUBCASE("an insertion enters the count") {
        ba::aln_meth_hit(&slot, &exact, rows[257], rows[257]);
        flush();
        CHECK(result.occ.size() == 258);
    }
    CHECK(ba::aln_meth_boundary(&slot, 1) == 1);
    CHECK(slot.cert_counts.worse == 255);
    CHECK(result.cert == ba::ALN_METH_CERT_CROWDED);
    CHECK(result.flags == 0);
    // Finish must still resolve found windows after a certificate: this ALT removes one of
    // the outside locus's two mismatches, so the retained worse count becomes 256.
    ba::ks_sites_t sites;
    sites.by_contig = {{{positions[258] + 20, 1, 0}}};
    sites.n_sites = 1; mr.known_snvs = &sites;
    ba::aln_meth_extra_t extra;
    extra.rows = {{0, 0, 1, positions[258], positions[258] + 32}};
    extra.rows[0].cig = {32u << 4};
    slot.extra = &extra;
    slot.keep = ba::ALN_METH_KEEP_STRATA;
    ba::aln_meth_slot_finish(&slot);
    CHECK_FALSE(slot.cert_counts.ready);
    CHECK(result.c1 == 1);
    CHECK(result.c2 == 256);
    CHECK(result.n_rescored == 261);
    REQUIRE(result.hits.size() == 257);
    CHECK(result.hits.back().pos == positions[258]);
    CHECK(result.hits.back().alt != 0);
    CHECK(result.hits.back().cost == 1);
    CHECK(result.hits.back().n_mm == 1);
    REQUIRE(result.main >= 0);
    CHECK(result.hits[result.main].pos == positions[254]);
    free(opt); ba::bwt_destroy(bwt); ba::aln_meth_ref_free(&mr);
    ba::bwa_free_read_seq(n, reads); ba::bwa_seq_close(input);
}

TEST_CASE("aln_meth: finishing ends the certificate cache lifetime on every return path")
{
    namespace ba = bwa_aln;
    auto *opt = ba::gap_init_opt(); opt->max_diff = 5; opt->max_top2 = 1;
    ba::aln_meth_opt_t mo;
    bntseq_t bns = {};
    ba::aln_meth_ref_t reference; reference.bns = &bns;
    ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo; group.ref = &reference;
    ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 5; job.score_cut = INT_MAX;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot;
    slot.grp = &group; slot.job = &job; slot.res = &result;
    slot.best = 3; slot.max_diff = 5; slot.cert = slot.cut = 1;
    ba::aln_meth_occ_t best{}; best.cost = 3; best.n_mm = 1;
    best.pos = best.alignment.rb = 100; best.alignment.re = 120;
    best.alignment.cigar = {20u << 4};
    auto worse = best; worse.cost = 6; worse.n_mm = 2;
    worse.pos = worse.alignment.rb = 200; worse.alignment.re = 220;
    result.occ = {best, worse};
    bool empty = false, repeat = false;
    SUBCASE("empty early return") { result.occ.clear(); empty = true; }
    SUBCASE("trimmed result") { group.max_xa_hits = 0; }
    SUBCASE("retained strata") { slot.keep = ba::ALN_METH_KEEP_STRATA; }
    SUBCASE("retained duplicate-copy loci") { slot.keep = ba::ALN_METH_KEEP_COPIES; }
    SUBCASE("repeat certificate with verified-locus fallback") {
        result.occ[1] = best;
        result.occ[1].pos = result.occ[1].alignment.rb = 200;
        result.occ[1].alignment.re = 220;
        repeat = true;
    }
    CHECK(ba::aln_meth_boundary(&slot, 4) == (repeat ? 1 : 0));
    REQUIRE(slot.cert_counts.ready);
    ba::aln_meth_slot_finish(&slot);
    CHECK_FALSE(slot.cert_counts.ready);
    CHECK(result.flags == 0);
    CHECK(result.c1 == (empty ? 0 : repeat ? 2 : 1));
    CHECK(result.c2 == (empty || repeat ? 0 : 1));
    if (empty) {
        CHECK(result.main == -1);
        CHECK(result.hits.empty());
    } else {
        REQUIRE(result.main >= 0);
        CHECK(result.hits.size() == (group.max_xa_hits == 0 ? 1 : 2));
        CHECK(result.hits[result.main].cost == 3);
        CHECK(cigar_of(result, result.hits[result.main]) == std::vector<uint32_t>{20u << 4});
    }
    if (slot.keep == ba::ALN_METH_KEEP_COPIES || repeat) {
        ba::aln_meth_read_t copy;
        ba::aln_meth_copy_dup(&copy, &result, 17, 1, 3);
        CHECK(copy.c1 == result.c1);
        CHECK(copy.c2 == result.c2);
        REQUIRE(copy.main >= 0);
        CHECK(copy.hits.size() == 2);
        CHECK(copy.hits[copy.main].cost == 3);
    }
    free(opt);
}

TEST_CASE("aln_meth: a reused slot cannot reuse a previous read's certificate counts")
{
    namespace ba = bwa_aln;
    auto *opt = ba::gap_init_opt(); opt->max_top2 = 1;
    ba::aln_meth_opt_t mo;
    bntseq_t bns = {};
    ba::aln_meth_ref_t reference; reference.bns = &bns;
    ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo; group.ref = &reference;
    ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 5; job.score_cut = INT_MAX;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot;
    slot.grp = &group; slot.job = &job; slot.res = &result;
    slot.best = 3; slot.max_diff = 5; slot.cert = slot.cut = 1;
    ba::aln_meth_occ_t best{}; best.cost = 3; best.n_mm = 1;
    auto worse = best; worse.cost = 6; worse.n_mm = 2;
    result.occ = {best, worse};
    CHECK(ba::aln_meth_boundary(&slot, 4) == 0);
    ubyte_t bases[] = {0};
    ba::bwa_seq_t read = {}; read.len = 1; read.seq = read.rseq = bases;
    ba::aln_meth_slot_start(&slot, &read, &result, 1, 5, 0);
    slot.best = 3;
    result.occ = {best, best}; // same size and best cost as the previous read, different best count
    CHECK(ba::aln_meth_boundary(&slot, 4) == 1);
    CHECK(result.cert == ba::ALN_METH_CERT_REPEAT);
    CHECK(result.flags == 0);
    free(opt);
}

TEST_CASE("aln_meth: a read whose best stratum cannot close within the cap binds after ALN_METH_BIND_ROWS rows")
{
    namespace ba = bwa_aln;
    // Two converted copies, each indexed in both orientations: 64 bases give 257 SA rows.
    bwa_tests::TempDir tmp{"aln_meth_doomed"};
    const std::string fa = tmp.unique_file(), query = "G" + std::string(31, 'A');
    REQUIRE(aln_test::write_test_fasta(fa, {{"locus", query + std::string(32, 'G')}}));
    std::vector<std::string> args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &s : args) argv.push_back(&s[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    FMI_search fmi((fa + ".meth").c_str()); fmi.load_index(false, 1, true, BWAMEM_HUGETLB_OFF, false); // private index: no shm attach
    auto *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    REQUIRE(bwt->seq_len == 256);
    bwtint_t known = (bwtint_t)-1;
    for (bwtint_t k = 0; k <= bwt->seq_len; ++k) {
        int strand = 0;
        const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, ba::bwt_sa(bwt, k), 32, &strand);
        if (pos == (bwtint_t)mr.conv_bns->anns[1].offset && !strand) known = k;
    }
    REQUIRE(known != (bwtint_t)-1);
    auto mismatch = query; mismatch[16] = 'T';
    const auto fq = write_fq_in(tmp.path(), "reads.fq", {query, mismatch, std::string(32, 'N')});
    auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(input, 3, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 3);
    struct Scenario {
        const char *name;
        int ordinary, full, read, score;
        long lookups;
        bool incomplete, cached, repeat;
        int max_diff;
    };
    // Rows cost at least their interval's converted score, so no certificate fires until every
    // uncached row scoring at most max(best, lowest pending score) is verified. When those rows
    // exceed the cap's remainder the read binds as the ordinary path does: ALN_METH_BIND_ROWS more
    // rows, incomplete. The interval holds 257 rows; a known placement costs one lookup first.
    const Scenario cases[] = {
        {"open zero-cost best binds", 40, 100, 0, 0, 1 + ba::ALN_METH_BIND_ROWS, true, false, false, 5},
        {"positive best above the current score binds", 40, 100, 1, 0, 1 + ba::ALN_METH_BIND_ROWS, true, false, false, 5},
        {"positive best in the current stratum binds", 40, 100, 1, 1, 1 + ba::ALN_METH_BIND_ROWS, true, false, false, 5},
        {"the ordinary budget does not move the bind", 0, 100, 0, 0, 1 + ba::ALN_METH_BIND_ROWS, true, false, false, 5},
        {"a cap remainder below the bind rows stops at the cap", 40, 30, 0, 0, 30, true, false, false, 5},
        {"one row over the full remainder binds", 40, 257, 0, 0, 1 + ba::ALN_METH_BIND_ROWS, true, false, false, 5},
        {"width equals the full remainder", 40, 258, 0, 0, 258, false, false, false, 5},
        {"cached interval costs no further lookups", 40, 258, 0, 0, 258, false, true, false, 5},
        {"closed best can still certify", 40, 100, 0, 1, 65, false, false, true, 5},
        {"no best binds as the ordinary search does", 40, 100, 2, 0, ba::ALN_METH_BIND_ROWS, true, false, false, 5},
        {"no best that fits the cap keeps searching", 40, 258, 2, 0, 257, false, false, false, 5},
        // Once the best stratum is closed its counts are final: only a crowded certificate can still
        // become true. Without one (the unique best already has the read's full -n), the read
        // completes only by verifying every pending row, so it binds when they cannot fit.
        {"closed best that cannot certify binds", 40, 100, 1, 2, 1 + ba::ALN_METH_BIND_ROWS, true, false, false, 1},
        // Each row still to verify adds at most one worse locus: with 99 lookups left the unique best
        // cannot reach 255, so it binds as above; with 257 left (all 257 rows) it still could.
        {"closed best that cannot reach the crowded count binds", 40, 100, 1, 2, 1 + ba::ALN_METH_BIND_ROWS, true, false, false, 5},
        {"closed best that may still be crowded keeps searching", 40, 258, 1, 2, 258, false, false, false, 5},
        // Worse loci count only up to best + s_mm: rows scoring above that window can never make the
        // unique best crowded, so the closed read still cannot certify.
        {"closed best past the crowded window binds", 40, 100, 1, 3, 1 + ba::ALN_METH_BIND_ROWS, true, false, false, 5},
    };
    for (const auto &test : cases) {
        CAPTURE(test.name);
        auto *opt = ba::gap_init_opt();
        opt->s_mm = 1; opt->s_gapo = 3; opt->s_gape = 1;
        opt->max_diff = 5; opt->max_top2 = test.repeat ? 0 : 30;
        ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
        mo.p_best = test.ordinary; mo.p_second = 0; mo.cert_budget = test.full;
        ba::aln_meth_group_t group;
        group.opt = opt; group.mo = &mo; group.ref = &mr; group.bwt = bwt;
        group.n_slots = 1; group.slot.resize(1);
        ba::gap_slot_core_t core = {}; group.cores = &core;
        core.job.opt = *opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
        auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_start(&slot, reads + test.read, &result, 0, test.max_diff, 0);
        REQUIRE(slot.cert);
        auto flush = [&] {
            core.state = ba::GAP_SLOT_PARKED;
            ba::aln_meth_flush_parked(&group);
        };
        ba::gap_entry_t entry = {};
        if (test.read != 2) {
            ba::aln_meth_hit(&slot, &entry, known, known);
            flush();
            REQUIRE(result.n_lookups == 1);
            REQUIRE(slot.best == (test.read == 1 ? 1 : 0));
        }
        entry.n_mm = test.score;
        ba::aln_meth_hit(&slot, &entry, 0, bwt->seq_len);
        flush();
        CHECK(result.n_lookups == test.lookups);
        CHECK(result.flags == (test.incomplete ? ba::ALN_METH_BIND_BEST : 0));
        CHECK(result.cert == (test.repeat ? ba::ALN_METH_CERT_REPEAT : 0));
        // The 257-row interval is wide: verified in pseudo-random order unless the read binds
        // (a doomed read takes its rows in the order they were found).
        const auto wide = [&] { return std::make_tuple(result.n_wide, result.n_wide_rows, result.n_wide_cert, result.n_wide_done); };
        const std::string name = test.name;
        if (name == "width equals the full remainder" || name == "no best that fits the cap keeps searching" ||
            name == "cached interval costs no further lookups")
            CHECK(wide() == std::make_tuple(1L, 257L, 0L, 1L));
        if (name == "closed best can still certify") CHECK(wide() == std::make_tuple(1L, 64L, 1L, 0L));
        if (name == "open zero-cost best binds") CHECK(wide() == std::make_tuple(0L, 0L, 0L, 0L));
        if (test.cached) {
            // A different gap path reaches the fully resolved interval, not a duplicate hit.
            entry.n_mm = 0; entry.n_del = entry.n_gapo = 1;
            entry.last_diff_pos = (int)ALN_METH_GAP(30, 1, 1);
            ba::aln_meth_hit(&slot, &entry, 0, bwt->seq_len);
            REQUIRE(slot.pend.size() == 1);
            flush();
            CHECK(result.n_lookups == 258);
            CHECK(result.flags == 0);
            CHECK(wide() == std::make_tuple(1L, 257L, 0L, 1L)); // rows replayed from the cache are not counted
        }
        slot.keep = ba::ALN_METH_KEEP_STRATA;
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.n_lookups == test.lookups);
        CHECK(result.flags == (test.incomplete ? ba::ALN_METH_BIND_BEST : 0));
        if (test.read == 2) {
            CHECK(result.main == -1);
            CHECK(result.hits.empty());
        } else {
            REQUIRE(result.main >= 0);
            CHECK(result.hits[result.main].cost == (test.read == 1 ? 1 : 0));
            CHECK(cigar_of(result, result.hits[result.main]) == std::vector<uint32_t>{32u << 4});
        }
        free(opt);
    }
    // One flush over several pending intervals: (k, l, converted score, gap position or -1).
    struct Pend { bwtint_t k, l; int score, gap; };
    auto run_pend = [&](int read, bool known_first, int full, const std::vector<Pend> &hits,
                        const std::function<void(const ba::aln_meth_slot_t &)> &inspect = nullptr, int flag = 0) {
        auto *opt = ba::gap_init_opt();
        opt->s_mm = 1; opt->s_gapo = 3; opt->s_gape = 1; opt->max_diff = 5; opt->max_top2 = 30;
        ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
        mo.p_best = 40; mo.p_second = 0; mo.cert_budget = full;
        ba::aln_meth_group_t group;
        group.opt = opt; group.mo = &mo; group.ref = &mr; group.bwt = bwt;
        group.n_slots = 1; group.slot.resize(1);
        ba::gap_slot_core_t core = {}; group.cores = &core;
        core.job.opt = *opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
        auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_start(&slot, reads + read, &result, 0, 5, 0);
        REQUIRE(slot.cert);
        auto flush = [&] { core.state = ba::GAP_SLOT_PARKED; ba::aln_meth_flush_parked(&group); };
        if (known_first) {
            ba::gap_entry_t entry = {};
            ba::aln_meth_hit(&slot, &entry, known, known);
            flush();
            REQUIRE(result.n_lookups == 1);
        }
        result.flags |= flag; // -m flags a read whose rows are still flushed
        for (const auto &h : hits) {
            ba::gap_entry_t entry = {};
            if (h.gap >= 0) {
                entry.n_del = entry.n_gapo = 1;
                entry.last_diff_pos = (int)ALN_METH_GAP(h.gap, 1, 1);
            } else entry.n_mm = h.score;
            ba::aln_meth_hit(&slot, &entry, h.k, h.l);
        }
        REQUIRE(slot.pend.size() == hits.size());
        flush();
        if (inspect) inspect(slot);
        const auto out = std::make_pair(result.n_lookups, result.flags);
        slot.keep = ba::ALN_METH_KEEP_STRATA;
        ba::aln_meth_slot_finish(&slot);
        free(opt);
        return out;
    };
    SUBCASE("one interval reached along two gap paths is counted once") {
        // 2 x 257 rows exceed the 258-row cap but 257 fit: the read must not bind.
        // The 257-row interval is wide: its rows are verified in the order k + (a t + b) mod 257,
        // each once (mapped back from their SA values independently of the search). The expected
        // order is rebuilt apart from the search: the slot's permutation seed is recomputed from
        // the read as slot start derives it, a and b are drawn from it by the same rule, and row t
        // is (a t + b) mod 257 by multiplication rather than by stepping.
        std::map<bwtint_t, bwtint_t> row_of;
        for (bwtint_t k = 0; k <= bwt->seq_len; ++k) row_of[ba::bwt_sa(bwt, k)] = k;
        REQUIRE(row_of.size() == 257);
        auto splitmix = [](uint64_t *x) {
            uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            return z ^ (z >> 31);
        };
        const auto r = run_pend(2, false, 258, {{0, bwt->seq_len, 3, 30}, {0, bwt->seq_len, 3, 29}}, [&](const ba::aln_meth_slot_t &s) {
            REQUIRE(s.sa_rows.size() == 257);
            const int len = reads[2].len;
            REQUIRE(s.vseq.size() >= (size_t)len);
            uint64_t h = 0x6a09e667f3bcc909ULL ^ (uint64_t)len;
            for (int i = 0; i < len; ++i) h = (h ^ s.vseq[i]) * 0x100000001b3ULL;
            uint64_t rng = splitmix(&h);
            const uint64_t width = 257;
            uint64_t a = 1 + splitmix(&rng) % (width - 1);
            auto gcd = [](uint64_t u, uint64_t v) { while (v) { const uint64_t t = u % v; u = v; v = t; } return u; };
            while (gcd(a, width) != 1) a = a + 1 == width ? 1 : a + 1;
            const uint64_t b = splitmix(&rng) % width;
            CHECK(rng == s.perm_rng); // exactly one wide interval drew its (a, b); the repeat reused its rows
            std::set<bwtint_t> seen;
            for (uint64_t t = 0; t < width; ++t) {
                const bwtint_t row = row_of.at(s.sa_rows[t]);
                seen.insert(row);
                CHECK_MESSAGE(row == (bwtint_t)((a * t + b) % width), "t=" << t << " a=" << a << " b=" << b);
            }
            CHECK(seen.size() == 257);
        });
        CHECK(r.first == 257);
        CHECK(r.second == 0);
    }
    SUBCASE("an open tie-break best stratum past the ordinary budget goes on to the certificate budget") {
        // TAPS (conversion tie-break) with a known best at converted score 0 and -R 0, then the
        // 257-row interval at score 0: the best stratum stays open, with more best loci than -R,
        // well past the 40-row ordinary budget. Only the 258-row certificate budget ends it, and
        // here every row fits, so it completes rather than ending incomplete after 65 lookups.
        auto *opt = ba::gap_init_opt();
        opt->s_mm = 1; opt->s_gapo = 3; opt->s_gape = 1; opt->max_diff = 5; opt->max_top2 = 0;
        ba::aln_meth_opt_t mo;
        mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
        ba::aln_meth_opt_finish(&mo);
        mo.p_best = 40; mo.p_second = 0; mo.cert_budget = 258;
        ba::aln_meth_group_t group;
        group.opt = opt; group.mo = &mo; group.ref = &mr; group.bwt = bwt;
        group.n_slots = 1; group.slot.resize(1);
        ba::gap_slot_core_t core = {}; group.cores = &core;
        core.job.opt = *opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
        auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_start(&slot, reads, &result, 0, 5, 0);
        REQUIRE(slot.cert);
        auto flush = [&] { core.state = ba::GAP_SLOT_PARKED; ba::aln_meth_flush_parked(&group); };
        ba::gap_entry_t entry = {};
        ba::aln_meth_hit(&slot, &entry, known, known);
        flush();
        REQUIRE(result.n_lookups == 1);
        REQUIRE(slot.best == 0);
        ba::aln_meth_hit(&slot, &entry, 0, bwt->seq_len);
        flush();
        CHECK(result.n_lookups == 258);
        CHECK(result.flags == 0);
        CHECK(result.cert == 0);
        CHECK(slot.stop == 0);
        CHECK(std::make_tuple(result.n_wide, result.n_wide_rows, result.n_wide_cert, result.n_wide_done) ==
              std::make_tuple(1L, 257L, 0L, 1L));
        slot.keep = ba::ALN_METH_KEEP_STRATA;
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.flags == 0);
        // Independent oracle for the finished loci: every ungapped placement of the read on the
        // original 64-base contig, scored directly. A forward placement may read T over a
        // reference C (a TAPS conversion), a reverse one A over G; any other difference is a
        // mismatch. A gap costs at least s_gapo = 3, more than best + s_mm, so gapped placements
        // cannot be retained.
        const std::string contig = query + std::string(32, 'G');
        auto rc = [](std::string q) {
            std::reverse(q.begin(), q.end());
            for (auto &c : q) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
            return q;
        };
        struct Placement { bwtint_t pos; int strand, cost; };
        std::vector<Placement> placements;
        for (int strand = 0; strand < 2; ++strand) {
            const std::string q = strand ? rc(query) : query;
            for (size_t p = 0; p + q.size() <= contig.size(); ++p) {
                int cost = 0;
                for (size_t i = 0; i < q.size(); ++i) {
                    const char r = contig[p + i], c = q[i];
                    cost += c != r && !(strand == 0 && c == 'T' && r == 'C') && !(strand == 1 && c == 'A' && r == 'G');
                }
                placements.push_back({(bwtint_t)p, strand, cost});
            }
        }
        int best = INT_MAX;
        for (const auto &pl : placements) best = std::min(best, pl.cost);
        std::set<std::pair<bwtint_t, int>> want;
        int want_c2 = 0;
        for (const auto &pl : placements) {
            if (pl.cost == best) want.insert({pl.pos, pl.strand});
            want_c2 += pl.cost == best + 1;
        }
        REQUIRE(best == 0);
        REQUIRE(want == std::set<std::pair<bwtint_t, int>>{{0, 0}}); // the fixture's one exact placement
        std::set<std::pair<bwtint_t, int>> got;
        for (const auto &h : result.hits) {
            got.insert({h.pos, (int)h.strand});
            CHECK(h.rid == 0);
            CHECK(h.cost == best);
            CHECK(h.n_mm == 0);
            CHECK(h.n_gapo + h.n_gape == 0);
            CHECK(h.span == (int32_t)query.size());
            CHECK(h.n_cig == 1);
            CHECK(h.cig == ((uint32_t)query.size() << 4)); // one M operation over the read
        }
        CHECK(result.hits.size() == want.size());
        CHECK(got == want);
        CHECK(result.c1 == (int)want.size());
        CHECK(result.c2 == want_c2);
        REQUIRE(result.main >= 0);
        CHECK(result.hits[(size_t)result.main].pos == 0);
        free(opt);
    }
    SUBCASE("distinct required intervals are summed") {
        // 128 + 129 rows each fit the 200-row cap but not together: bind after 64 rows.
        const auto r = run_pend(2, false, 200, {{0, 127, 0, -1}, {128, bwt->seq_len, 0, -1}});
        CHECK(r.first == ba::ALN_METH_BIND_ROWS);
        CHECK(r.second == ba::ALN_METH_BIND_BEST);
    }
    SUBCASE("a doomed read binds on rows in the order its hits were found") {
        // As the ordinary bind does: the wide interval found first takes all ALN_METH_BIND_ROWS rows,
        // so the narrow one found second (which a narrow-first order would resolve whole) is not.
        const auto r = run_pend(2, false, 200, {{64, bwt->seq_len, 0, -1}, {0, 63, 0, -1}}, [&](const ba::aln_meth_slot_t &s) {
            size_t pos;
            CHECK(s.sa_ix.find(ba::aln_meth_kl_key_t{0, 63}, &pos) < 0);
            REQUIRE(s.sa_rows.size() == (size_t)ba::ALN_METH_BIND_ROWS);
            for (int t = 0; t < ba::ALN_METH_BIND_ROWS; ++t) CHECK(s.sa_rows[t] == ba::bwt_sa(bwt, 64 + t));
        });
        CHECK(r.first == ba::ALN_METH_BIND_ROWS);
        CHECK(r.second == ba::ALN_METH_BIND_BEST);
    }
    SUBCASE("the verification order is seeded from the read's bases, not its ordinal") {
        // Identical reads verify the same rows whether duplicate sharing searches them once or not;
        // the ordinal still seeds the primary's draw.
        auto *opt = ba::gap_init_opt();
        ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
        ba::aln_meth_group_t group;
        group.opt = opt; group.mo = &mo; group.ref = &mr; group.bwt = bwt;
        group.n_slots = 1; group.slot.resize(1);
        ba::gap_slot_core_t core = {}; group.cores = &core;
        core.job.opt = *opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
        auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
        ba::aln_meth_read_t result;
        auto seeds = [&](int read, int64_t ord) {
            ba::aln_meth_slot_start(&slot, reads + read, &result, ord, 5, 0);
            return std::make_pair(slot.perm_rng, slot.rng);
        };
        const auto a = seeds(0, 0), b = seeds(0, 12345), c = seeds(1, 0);
        CHECK(a.first == b.first);
        CHECK(a.second != b.second);
        CHECK(a.first != c.first);
        free(opt);
        // The walk itself: flush the whole 257-row interval (wide, so verified in the seeded
        // pseudo-random order) for a read at two ordinals and for a read with other bases, and
        // compare the SA values in the order they were verified.
        auto walk = [&](int read, int64_t ord) {
            auto *wopt = ba::gap_init_opt();
            wopt->s_mm = 1; wopt->s_gapo = 3; wopt->s_gape = 1; wopt->max_diff = 5; wopt->max_top2 = 30;
            ba::aln_meth_opt_t wmo; ba::aln_meth_opt_finish(&wmo);
            wmo.cert_budget = 1000;
            ba::aln_meth_group_t wgroup;
            wgroup.opt = wopt; wgroup.mo = &wmo; wgroup.ref = &mr; wgroup.bwt = bwt;
            wgroup.n_slots = 1; wgroup.slot.resize(1);
            ba::gap_slot_core_t wcore = {}; wgroup.cores = &wcore;
            wcore.job.opt = *wopt; wcore.job.max_diff = 5; wcore.job.score_cut = INT_MAX;
            auto &wslot = wgroup.slot[0]; wslot.grp = &wgroup; wslot.job = &wcore.job;
            ba::aln_meth_read_t wresult;
            ba::aln_meth_slot_start(&wslot, reads + read, &wresult, ord, 5, 0);
            REQUIRE(wslot.cert);
            ba::gap_entry_t entry = {};
            entry.n_mm = 3;
            ba::aln_meth_hit(&wslot, &entry, 0, bwt->seq_len);
            wcore.state = ba::GAP_SLOT_PARKED;
            ba::aln_meth_flush_parked(&wgroup);
            REQUIRE(wresult.n_lookups == 257);
            REQUIRE(wslot.sa_rows.size() == 257u);
            std::vector<bwtint_t> order(wslot.sa_rows.begin(), wslot.sa_rows.end());
            free(wopt);
            return order;
        };
        const auto w0 = walk(0, 0), w1 = walk(0, 12345), w2 = walk(1, 0);
        CHECK(w0 == w1); // identical bases: the same rows in the same order, whatever the ordinal
        CHECK(w0 != w2); // other bases: another order
        // Every row of the interval exactly once, as scalar SA lookups give them.
        std::vector<bwtint_t> want;
        for (bwtint_t k = 0; k <= bwt->seq_len; ++k) want.push_back(ba::bwt_sa(bwt, k));
        std::sort(want.begin(), want.end());
        for (const auto *w : {&w0, &w2}) {
            auto got = *w;
            std::sort(got.begin(), got.end());
            CHECK(got == want);
        }
    }
    SUBCASE("only rows at the lowest pending score are required while the stratum is open") {
        // Best 1 above the lowest pending score 0: a score-0 row could still lower the best below the
        // score-1 interval, so that interval is not required yet and the read keeps searching.
        const auto r = run_pend(1, true, 100, {{0, 0, 0, -1}, {0, bwt->seq_len, 1, -1}});
        CHECK(r.first == 100);
        CHECK(r.second == ba::ALN_METH_BIND_BEST);
    }
    SUBCASE("a read already flagged incomplete binds when its pending rows cannot fit") {
        // No certificate can end a flagged read (aln_meth_certify), so it binds as the ordinary path
        // does: ALN_METH_BIND_ROWS more lookups, not the rest of the cap. Open stratum: the same
        // rows as above, which unflagged keep searching to the cap.
        auto r = run_pend(1, true, 100, {{0, 0, 0, -1}, {0, bwt->seq_len, 1, -1}}, nullptr, ba::ALN_METH_BIND_M);
        CHECK(r.first == 1 + ba::ALN_METH_BIND_ROWS);
        CHECK(r.second == (ba::ALN_METH_BIND_M | ba::ALN_METH_BIND_BEST));
        // Closed stratum (best 1 below both intervals, within best + M) where the crowded certificate
        // is still reachable unflagged: 256 lookups left of the 257 rows.
        r = run_pend(1, true, 257, {{0, 127, 2, -1}, {128, bwt->seq_len, 2, -1}}, nullptr, ba::ALN_METH_BIND_M);
        CHECK(r.first == 1 + ba::ALN_METH_BIND_ROWS);
        CHECK(r.second == (ba::ALN_METH_BIND_M | ba::ALN_METH_BIND_BEST));
        // Rows that fit what is left still resolve in full.
        r = run_pend(1, true, 258, {{0, 127, 2, -1}, {128, bwt->seq_len, 2, -1}}, nullptr, ba::ALN_METH_BIND_M);
        CHECK(r.first == 258);
        CHECK(r.second == ba::ALN_METH_BIND_M);
    }
    SUBCASE("a fresh interval reached along two paths counts its repeat's rows as free") {
        // Closed best 1, every hit at converted score 2 = best + M, one interval reached along two
        // paths (two mismatches; a mismatch and a deletion). Its second path reads the rows the
        // first one cached, at no lookup cost, but only if the first can cache it within what is
        // left of the cap.
        struct Case { const char *name; bwtint_t l; int64_t cap; long lookups; };
        const Case cases[] = {
            // 128 + 129 distinct rows exceed the 200 lookups left; 128 free repeat rows plus 200
            // fresh ones can still reach the crowded count, so the read searches on to the cap.
            {"a repeat the budget can cache is free", 127, 201, 201},
            // The 257-row interval cannot be cached with 128 lookups left, so its repeat never
            // runs: at most 128 worse loci, short of the crowded count, and the read binds.
            {"a repeat the budget cannot cache is not", bwt->seq_len, 129, 1 + ba::ALN_METH_BIND_ROWS},
        };
        for (const auto &test : cases) {
            CAPTURE(test.name);
            auto *opt = ba::gap_init_opt();
            opt->s_mm = 1; opt->s_gapo = 1; opt->s_gape = 1; opt->max_diff = 5; opt->max_top2 = 30;
            ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
            mo.p_best = 40; mo.p_second = 0; mo.cert_budget = test.cap;
            ba::aln_meth_group_t group;
            group.opt = opt; group.mo = &mo; group.ref = &mr; group.bwt = bwt;
            group.n_slots = 1; group.slot.resize(1);
            ba::gap_slot_core_t core = {}; group.cores = &core;
            core.job.opt = *opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
            auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_start(&slot, reads + 1, &result, 0, 5, 0);
            REQUIRE(slot.cert);
            auto flush = [&] { core.state = ba::GAP_SLOT_PARKED; ba::aln_meth_flush_parked(&group); };
            ba::gap_entry_t entry = {};
            ba::aln_meth_hit(&slot, &entry, known, known);
            flush();
            REQUIRE(slot.best == 1);
            entry.n_mm = 2;
            ba::aln_meth_hit(&slot, &entry, 0, test.l);
            if (test.l < bwt->seq_len) ba::aln_meth_hit(&slot, &entry, test.l + 1, bwt->seq_len);
            entry.n_mm = 1; entry.n_del = entry.n_gapo = 1;
            entry.last_diff_pos = (int)ALN_METH_GAP(30, 1, 1);
            ba::aln_meth_hit(&slot, &entry, 0, test.l);
            REQUIRE(slot.pend.size() == (test.l < bwt->seq_len ? 3u : 2u));
            flush();
            CHECK(result.n_lookups == test.lookups);
            CHECK(result.flags == ba::ALN_METH_BIND_BEST);
            free(opt);
        }
    }
    SUBCASE("the crowded preflight credits cached rows only where the walk reaches them") {
        // Closed best 1, both hits at converted score 2 = best + M, 100 lookups left: a fresh
        // 150-row interval and a 160-row interval cached by an earlier flush. The walk verifies the
        // narrower fresh one first and stops when its lookups run out, so the cached rows are never
        // reached: at most 100 worse loci, short of the crowded count, and the read binds after
        // ALN_METH_BIND_ROWS lookups. Crediting the cached rows regardless (100 + 160 >= 255) would
        // let it spend all 100.
        auto *opt = ba::gap_init_opt();
        opt->s_mm = 1; opt->s_gapo = 1; opt->s_gape = 1; opt->max_diff = 5; opt->max_top2 = 30;
        ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
        mo.p_best = 40; mo.p_second = 0; mo.cert_budget = 261;
        ba::aln_meth_group_t group;
        group.opt = opt; group.mo = &mo; group.ref = &mr; group.bwt = bwt;
        group.n_slots = 1; group.slot.resize(1);
        ba::gap_slot_core_t core = {}; group.cores = &core;
        core.job.opt = *opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
        auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_start(&slot, reads + 1, &result, 0, 5, 0);
        REQUIRE(slot.cert);
        auto flush = [&] { core.state = ba::GAP_SLOT_PARKED; ba::aln_meth_flush_parked(&group); };
        ba::gap_entry_t entry = {};
        ba::aln_meth_hit(&slot, &entry, known, known);
        flush();
        REQUIRE(slot.best == 1);
        entry.n_mm = 3; // past best + M: resolves whole without a certificate, and caches it
        ba::aln_meth_hit(&slot, &entry, 0, 159);
        flush();
        REQUIRE(result.n_lookups == 161);
        REQUIRE(slot.stop == 0);
        size_t ix_pos;
        REQUIRE(slot.sa_ix.find(ba::aln_meth_kl_key_t{0, 159}, &ix_pos) >= 0);
        entry = {}; entry.n_mm = 2;
        ba::aln_meth_hit(&slot, &entry, 100, 249);
        entry = {}; entry.n_mm = 1; entry.n_del = entry.n_gapo = 1; // converted score 2, cached rows
        entry.last_diff_pos = (int)ALN_METH_GAP(30, 1, 1);
        ba::aln_meth_hit(&slot, &entry, 0, 159);
        REQUIRE(slot.pend.size() == 2);
        flush();
        CHECK(result.n_lookups == 161 + ba::ALN_METH_BIND_ROWS);
        CHECK(result.flags == ba::ALN_METH_BIND_BEST);
        CHECK(slot.stop == ba::ALN_METH_STOP_LOOKUP);
        free(opt);
    }
    SUBCASE("the crowded preflight counts the rows the walk reaches, and only within best + M") {
        // Closed best 1 (s_mm = s_gapo = s_gape = 1, so best + M = 2), after one known lookup.
        auto run = [&](int64_t cap, const std::function<void(ba::aln_meth_slot_t &, const std::function<void()> &)> &body) {
            auto *opt = ba::gap_init_opt();
            opt->s_mm = 1; opt->s_gapo = 1; opt->s_gape = 1; opt->max_diff = 5; opt->max_top2 = 30;
            ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
            mo.p_best = 40; mo.p_second = 0; mo.cert_budget = (int)cap;
            ba::aln_meth_group_t group;
            group.opt = opt; group.mo = &mo; group.ref = &mr; group.bwt = bwt;
            group.n_slots = 1; group.slot.resize(1);
            ba::gap_slot_core_t core = {}; group.cores = &core;
            core.job.opt = *opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
            auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_start(&slot, reads + 1, &result, 0, 5, 0);
            REQUIRE(slot.cert);
            auto flush = [&] { core.state = ba::GAP_SLOT_PARKED; ba::aln_meth_flush_parked(&group); };
            ba::gap_entry_t entry = {};
            ba::aln_meth_hit(&slot, &entry, known, known);
            flush();
            REQUIRE(slot.best == 1);
            body(slot, flush);
            free(opt);
        };
        // A 200-row interval cached by an earlier flush, then reached again at score 2, comes first
        // in the walk (it is narrower than the 257-row fresh one): 200 free rows plus the 100 the
        // remaining lookups cover of the fresh interval reach 300 >= 255, so the read searches on
        // to the cap instead of binding.
        run(301, [&](ba::aln_meth_slot_t &slot, const std::function<void()> &flush) {
            ba::gap_entry_t entry = {};
            entry.n_mm = 3; // past best + M: resolves whole and caches it
            ba::aln_meth_hit(&slot, &entry, 0, 199);
            flush();
            REQUIRE(slot.res->n_lookups == 201);
            entry = {}; entry.n_mm = 2;
            ba::aln_meth_hit(&slot, &entry, 0, bwt->seq_len);
            entry = {}; entry.n_mm = 1; entry.n_del = entry.n_gapo = 1;
            entry.last_diff_pos = (int)ALN_METH_GAP(30, 1, 1);
            ba::aln_meth_hit(&slot, &entry, 0, 199);
            REQUIRE(slot.pend.size() == 2);
            flush();
            CHECK(slot.res->n_lookups == 301);
            CHECK(slot.res->flags == ba::ALN_METH_BIND_BEST);
        });
        // 100 rows at score 2 and 200 at score 3 with 299 lookups left: only the score-2 rows can
        // add a worse locus (100 < 255), so the read binds although 299 rows would fit the walk.
        run(300, [&](ba::aln_meth_slot_t &slot, const std::function<void()> &flush) {
            ba::gap_entry_t entry = {};
            entry.n_mm = 2;
            ba::aln_meth_hit(&slot, &entry, 0, 99);
            entry.n_mm = 3;
            ba::aln_meth_hit(&slot, &entry, 57, bwt->seq_len);
            REQUIRE(slot.pend.size() == 2);
            flush();
            CHECK(slot.res->n_lookups == 1 + ba::ALN_METH_BIND_ROWS);
            CHECK(slot.res->flags == ba::ALN_METH_BIND_BEST);
        });
    }
    SUBCASE("a CIGAR stop inside a batch still counts every SA value the batch looked up") {
        // The first stored row overflows the CIGAR budget. The batch's SA values were all looked up
        // before scoring, so they are all charged: a certificate read's chunk of ALN_METH_CHUNK
        // rows, or the ordinary path's whole 257-row interval.
        for (const bool cert : {true, false}) {
            CAPTURE(cert);
            auto *opt = ba::gap_init_opt();
            opt->s_mm = 1; opt->s_gapo = 3; opt->s_gape = 1; opt->max_diff = 5; opt->max_top2 = 30;
            ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
            mo.p_best = 300; mo.p_second = 0; mo.cert_budget = 300;
            ba::aln_meth_group_t group;
            group.opt = opt; group.mo = &mo; group.ref = &mr; group.bwt = bwt;
            group.n_slots = 1; group.slot.resize(1);
            ba::gap_slot_core_t core = {}; group.cores = &core;
            core.job.opt = *opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
            auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_start(&slot, reads, &result, 0, 5, 0);
            REQUIRE(slot.cert);
            slot.cert = cert;
            slot.alignment_bytes = (64ULL << 20) - 7;
            ba::gap_entry_t entry = {};
            ba::aln_meth_hit(&slot, &entry, 0, bwt->seq_len);
            core.state = ba::GAP_SLOT_PARKED;
            ba::aln_meth_flush_parked(&group);
            REQUIRE(slot.stop == ba::ALN_METH_STOP_CIGAR);
            CHECK(result.n_lookups == (cert ? (long)ba::ALN_METH_CHUNK : 257L));
            CHECK((result.flags & ba::ALN_METH_BIND_CIGAR) != 0);
            // The wide-interval counters charge the batch as n_lookups does, and a CIGAR stop is
            // neither a certificate nor a whole interval. The ordinary path counts no wide intervals.
            CHECK(std::make_tuple(result.n_wide, result.n_wide_rows, result.n_wide_cert, result.n_wide_done) ==
                  (cert ? std::make_tuple(1L, (long)ba::ALN_METH_CHUNK, 0L, 0L) : std::make_tuple(0L, 0L, 0L, 0L)));
            free(opt);
        }
    }
    SUBCASE("a CIGAR stop in the last batch is not a wide interval verified whole") {
        // The walk takes the 257 rows in five batches, and the last batch holds one row. Seed 36
        // orders the rows so that the last row the walk stores comes in that batch. With CIGAR room
        // for every stored row but that one, the stop comes after all 257 rows were looked up: they
        // are all charged, but the interval was not verified whole.
        auto run = [&](uint64_t room, ba::aln_meth_read_t *result) {
            auto *opt = ba::gap_init_opt();
            opt->s_mm = 1; opt->s_gapo = 3; opt->s_gape = 1; opt->max_diff = 5; opt->max_top2 = 30;
            ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
            mo.p_best = 300; mo.p_second = 0; mo.cert_budget = 300;
            ba::aln_meth_group_t group;
            group.opt = opt; group.mo = &mo; group.ref = &mr; group.bwt = bwt;
            group.n_slots = 1; group.slot.resize(1);
            ba::gap_slot_core_t core = {}; group.cores = &core;
            core.job.opt = *opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
            auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
            ba::aln_meth_slot_start(&slot, reads, result, 0, 5, 0);
            REQUIRE(slot.cert);
            slot.perm_rng = 36;
            slot.alignment_bytes = (64ULL << 20) - room;
            ba::gap_entry_t entry = {};
            ba::aln_meth_hit(&slot, &entry, 0, bwt->seq_len);
            core.state = ba::GAP_SLOT_PARKED;
            ba::aln_meth_flush_parked(&group);
            const auto out = std::make_pair((int)slot.stop, slot.alignment_bytes - ((64ULL << 20) - room));
            free(opt);
            return out;
        };
        ba::aln_meth_read_t full;
        const auto whole = run(64ULL << 20, &full);
        REQUIRE(whole.first == 0);
        REQUIRE(whole.second > 0);
        REQUIRE(std::make_tuple(full.n_wide, full.n_wide_rows, full.n_wide_cert, full.n_wide_done) ==
                std::make_tuple(1L, 257L, 0L, 1L));
        ba::aln_meth_read_t stopped;
        const auto cut_short = run(whole.second - 1, &stopped);
        REQUIRE(cut_short.first == ba::ALN_METH_STOP_CIGAR);
        REQUIRE(stopped.n_lookups == 257); // the stop came in the last batch
        CHECK((stopped.flags & ba::ALN_METH_BIND_CIGAR) != 0);
        CHECK(std::make_tuple(stopped.n_wide, stopped.n_wide_rows, stopped.n_wide_cert, stopped.n_wide_done) ==
              std::make_tuple(1L, 257L, 0L, 0L));
    }
    ba::bwt_destroy(bwt); ba::aln_meth_ref_free(&mr);
    ba::bwa_free_read_seq(n, reads); ba::bwa_seq_close(input);
}

TEST_CASE("aln_meth: a cached interval checks the certificates every ALN_METH_CHUNK rows")
{
    namespace ba = bwa_aln;
    // A second gap path reaches a fully resolved interval; with the crowded counts already met,
    // the first chunk of its cached rows ends the read. The contig is long enough that one full
    // pass of the deletion path meets far more than ALN_METH_CHUNK rows of the wrong converted
    // copy, so scanning the whole cached interval would fail the bound below.
    bwa_tests::TempDir tmp{"aln_meth_cached_chunks"};
    const std::string fa = tmp.unique_file(), query = "G" + std::string(31, 'A');
    std::string filler;
    uint32_t state = 12345;
    for (int i = 0; i < 128; ++i) { state = state * 1103515245u + 12345u; filler += "ACGT"[(state >> 16) & 3]; }
    REQUIRE(aln_test::write_test_fasta(fa, {{"locus", query + filler}}));
    std::vector<std::string> args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &a : args) argv.push_back(&a[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    FMI_search fmi((fa + ".meth").c_str()); fmi.load_index(false, 1, true, BWAMEM_HUGETLB_OFF, false); // private index: no shm attach
    auto *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    REQUIRE(bwt->seq_len == 640);
    bwtint_t known = (bwtint_t)-1;
    for (bwtint_t k = 0; k <= bwt->seq_len; ++k) {
        int strand = 0;
        const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, ba::bwt_sa(bwt, k), 32, &strand);
        if (pos == (bwtint_t)mr.conv_bns->anns[1].offset && !strand) known = k;
    }
    REQUIRE(known != (bwtint_t)-1);
    auto mismatch = query; mismatch[16] = 'T';
    const auto fq = write_fq_in(tmp.path(), "reads.fq", {mismatch});
    auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 1);
    auto *opt = ba::gap_init_opt();
    opt->s_mm = 1; opt->s_gapo = 3; opt->s_gape = 1; opt->max_diff = 5; opt->max_top2 = 30;
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
    mo.p_best = 40; mo.p_second = 0; mo.cert_budget = 1000;
    ba::aln_meth_group_t group;
    group.opt = opt; group.mo = &mo; group.ref = &mr; group.bwt = bwt;
    group.n_slots = 1; group.slot.resize(1);
    ba::gap_slot_core_t core = {}; group.cores = &core;
    core.job.opt = *opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
    auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_start(&slot, reads, &result, 0, 5, 0);
    REQUIRE(slot.cert);
    auto flush = [&] { core.state = ba::GAP_SLOT_PARKED; ba::aln_meth_flush_parked(&group); };
    ba::gap_entry_t entry = {};
    ba::aln_meth_hit(&slot, &entry, known, known);
    flush();
    REQUIRE(slot.best == 1);
    // The control: a deletion path (converted score 3, past best + M) resolves the whole interval
    // without a certificate and caches it.
    auto deletion = [](int at) {
        ba::gap_entry_t e = {};
        e.n_del = e.n_gapo = 1;
        e.last_diff_pos = (int)ALN_METH_GAP(at, 1, 1);
        return e;
    };
    entry = deletion(30);
    ba::aln_meth_hit(&slot, &entry, 0, bwt->seq_len);
    const long before = result.n_wrong_copy;
    flush();
    const long lookups = (long)bwt->seq_len + 2;
    REQUIRE(result.n_lookups == lookups);
    REQUIRE(result.cert == 0);
    REQUIRE(slot.stop == 0);
    // rows of the wrong converted copy in one full pass of a deletion path over the interval
    const long wrong = result.n_wrong_copy, per_pass = wrong - before;
    REQUIRE(per_pass > 2 * ba::ALN_METH_CHUNK);
    for (int i = 0; i < 255; ++i) { // retained worse loci within best + M, away from the contig
        ba::aln_meth_occ_t o{};
        o.cost = 2; o.n_mm = 1;
        o.pos = o.alignment.rb = 1000000 + 100 * i;
        result.occ.push_back(o);
    }
    // Count, independently of resolve_located, the wrong-copy rows among the first ALN_METH_CHUNK
    // cached rows (in the cached verification order): the cached pass must stop exactly after the
    // first chunk, so it adds the chunk's count, which differs from both a check after every row
    // (which stops after the first row, adding at most 1) and a full pass (per_pass).
    size_t ix_pos;
    const int32_t c = slot.sa_ix.find(ba::aln_meth_kl_key_t{0, bwt->seq_len}, &ix_pos);
    REQUIRE(c >= 0);
    const size_t off = slot.sa_ix.val[c];
    REQUIRE(off + ba::ALN_METH_CHUNK <= slot.sa_rows.size());
    const int span = 33; // the 32-base read plus one deleted reference base
    auto wrong_copy = [&](bwtint_t sa) {
        int strand = 0;
        const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, sa, span, &strand);
        if (pos == (bwtint_t)-1) return 0;
        const int crid = bns_pos2rid(mr.conv_bns, pos);
        if (crid < 0) return 0;
        const auto &ca = mr.conv_bns->anns[crid];
        if (pos < (bwtint_t)ca.offset || pos - ca.offset > (bwtint_t)ca.len ||
            (bwtint_t)span > (bwtint_t)ca.len - (pos - ca.offset)) return 0;
        return ((crid & 1) ^ strand) != group.read_no ? 1 : 0;
    };
    long first_chunk = 0;
    for (int t = 0; t < ba::ALN_METH_CHUNK; ++t) first_chunk += wrong_copy(slot.sa_rows[off + t]);
    REQUIRE(first_chunk > 1);
    REQUIRE(first_chunk < per_pass);
    entry = deletion(29); // another deletion path of the same span over the cached interval
    ba::aln_meth_hit(&slot, &entry, 0, bwt->seq_len);
    REQUIRE(slot.pend.size() == 1);
    flush();
    CHECK(result.cert == ba::ALN_METH_CERT_CROWDED);
    CHECK(result.n_lookups == lookups); // cached rows cost no lookups
    CHECK(result.n_wrong_copy - wrong == first_chunk);
    free(opt);
    ba::bwt_destroy(bwt); ba::aln_meth_ref_free(&mr);
    ba::bwa_free_read_seq(n, reads); ba::bwa_seq_close(input);
}

TEST_CASE("aln_meth: 179 conversion ties certify exact X0 without claiming an unfinished X1")
{
    // One conversion winner among 179 cost-3 loci leaves internal c2 at 178, which stock's MAPQ
    // formula needs but which is not a finished worse-locus count: the certificate keeps it
    // internally. That the SAM record prints X0:i:1 and no X1:i is checked end to end, on the same
    // one-winner shape, by "saturated copies keep exact X0 and draw only verified conversion
    // winners".
    namespace ba = bwa_aln;
    auto *opt = ba::gap_init_opt();
    opt->max_diff = 2; opt->max_top2 = 5;
    ba::aln_meth_opt_t mo;
    mo.m.meth_chem = METH_CHEM_TAPS;
    mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo;
    ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 2; job.score_cut = INT_MAX;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot;
    slot.grp = &group; slot.job = &job; slot.res = &result;
    slot.best = 3; slot.max_diff = 2; slot.cert = slot.cut = slot.keep = 1;
    for (int i = 0; i < 179; ++i) {
        ba::aln_meth_occ_t o{};
        o.cost = 3; o.n_mm = 1; o.n_conv = i ? 1 : 0;
        o.pos = o.alignment.rb = 100 * i;
        result.occ.push_back(o);
    }
    CHECK(ba::aln_meth_boundary(&slot, 6) == 1);
    CHECK(result.cert != 0);
    CHECK(result.cert != ba::ALN_METH_CERT_REPEAT);
    CHECK(result.cert != ba::ALN_METH_CERT_CROWDED);
    CHECK(slot.stop == ba::ALN_METH_STOP_CERT);
    ba::aln_meth_slot_finish(&slot);
    CHECK(result.flags == 0);
    CHECK(result.c1 == 1);
    CHECK(result.c2 == 178);
    CHECK(result.hits.size() == 179);
    free(opt);
}

TEST_CASE("aln_meth: an open conversion stratum can change either best count direction")
{
    // The first 179 ties have one winner at conversion count 1. More ties at that floor can
    // exceed -R; a later zero-conversion locus can instead demote several provisional winners.
    namespace ba = bwa_aln;
    struct Case { int initial_best, pending_conv, pending_n, want_c1, want_c2; };
    for (const Case &c : {Case{1, 1, 5, 6, 178}, Case{5, 0, 1, 1, 179}}) {
        CAPTURE(c.initial_best); CAPTURE(c.pending_conv);
        auto *opt = ba::gap_init_opt(); opt->max_diff = 2; opt->max_top2 = 5;
        ba::aln_meth_opt_t mo;
        mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
        ba::aln_meth_opt_finish(&mo);
        ba::aln_meth_group_t group; group.opt = opt; group.mo = &mo;
        ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 2; job.score_cut = INT_MAX;
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_t slot;
        slot.grp = &group; slot.job = &job; slot.res = &result;
        slot.best = 3; slot.max_diff = 2; slot.cert = slot.cut = slot.keep = 1;
        auto add = [&](int conv) {
            ba::aln_meth_occ_t o{};
            o.cost = 3; o.n_mm = 1; o.n_conv = conv;
            o.pos = o.alignment.rb = 100 * result.occ.size();
            result.occ.push_back(o);
        };
        for (int i = 0; i < 179; ++i) add(i < c.initial_best ? 1 : 2);
        CHECK(ba::aln_meth_boundary(&slot, 3) == 0);
        CHECK(result.cert == 0);
        for (int i = 0; i < c.pending_n; ++i) add(c.pending_conv);
        // Finish the whole stratum before its best count can certify.
        CHECK(ba::aln_meth_boundary(&slot, 4) == 1);
        if (c.want_c1 > 5) CHECK(result.cert == ba::ALN_METH_CERT_REPEAT);
        else {
            CHECK(result.cert != 0);
            CHECK(result.cert != ba::ALN_METH_CERT_REPEAT);
            CHECK(result.cert != ba::ALN_METH_CERT_CROWDED);
        }
        // No draw intervals are needed here: the fallback uses the fully verified set.
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.c1 == c.want_c1);
        CHECK(result.c2 == c.want_c2);
        free(opt);
    }
}

TEST_CASE("aln_meth: a repeat draw ignores the conversion floor of dropped rows")
{
    namespace ba = bwa_aln;
    const std::string fq = write_fq("cert-floor.fq", {conv(ref().c1.substr(501, 50), 'C', 'T')});
    auto *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 1); REQUIRE(reads != nullptr);
    FMI_search fmi((ref().fa + ".meth").c_str()); fmi.load_index(false, 1);
    auto *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt(); opt->s_mm = 1; opt->s_gapo = 3; opt->s_gape = 1; opt->max_top2 = 0;
    ba::aln_meth_opt_t mo;
    mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group; group.bwt = bwt; group.ref = &mr; group.opt = opt; group.mo = &mo;
    group.n_slots = 1; group.slot.resize(1);
    ba::gap_slot_core_t core = {}; core.job.opt = *opt; core.job.max_diff = 3;
    group.cores = &core;
    auto &slot = group.slot[0]; slot.grp = &group; slot.job = &core.job;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 1);
    bwtint_t row = (bwtint_t)-1;
    for (bwtint_t k = 0; k <= bwt->seq_len; ++k) {
        int strand = 0;
        const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, ba::bwt_sa(bwt, k), 51, &strand);
        if (pos == (bwtint_t)(mr.conv_bns->anns[1].offset + 500) && strand == 0) { row = k; break; }
    }
    REQUIRE(row != (bwtint_t)-1);
    ba::gap_entry_t leading_del = {};
    leading_del.n_del = leading_del.n_gapo = 1;
    leading_del.last_diff_pos = (int)ALN_METH_GAP(49, 1, 1);
    ba::aln_meth_hit(&slot, &leading_del, row, row);
    core.state = ba::GAP_SLOT_PARKED;
    ba::aln_meth_flush_parked(&group);
    REQUIRE(result.occ.size() == 1);
    REQUIRE(result.occ[0].cost == 3);
    REQUIRE(result.occ[0].n_conv > 0);
    REQUIRE(result.occ[0].n_gapo == 1);
    // Equal cost, but three differences exceeds the gapped best's ceiling of two. Its zero
    // conversions must not make the one real eligible row fail every rejection-sampling attempt.
    auto dropped = result.occ[0];
    dropped.n_gapo = dropped.n_gape = 0; dropped.n_mm = 3; dropped.n_conv = 0;
    dropped.pos = dropped.alignment.rb = 100;
    result.occ.push_back(dropped);
    REQUIRE(ba::aln_meth_boundary(&slot, 4) == 1);
    REQUIRE(result.cert == ba::ALN_METH_CERT_REPEAT);
    const std::vector<int64_t> copies = {1}; slot.copy_ords = &copies;
    ba::aln_meth_slot_finish(&slot);
    CHECK(result.c1 == 1);
    CHECK(result.c2 == 0);
    REQUIRE(result.copy_draw.size() == 1);
    CHECK(result.copy_draw[0].ord == 1);
    CHECK(result.copy_draw[0].rid == 0);
    CHECK(result.copy_draw[0].hyp == 1);
    CHECK(result.copy_draw[0].strand == 0);
    // Display drops the leading deletion, so the alignment starts at genomic offset 501.
    CHECK(result.copy_draw[0].pos == (bwtint_t)(mr.bns->anns[0].offset + 501));
    ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt); free(opt);
    ba::bwa_free_read_seq(n, reads); CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: the -R stop counts only best loci within the final difference ceiling")
{
    // M=1, O=3, E=1: 31 best loci (cost 3) with three strict mismatches each, and one with a single
    // gap open (cost 3, one difference). The best row's differences set the ceiling to 2, which drops
    // the 31 at the finish, so they must not count toward -R: one best locus is not a repeat.
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt = ba::gap_init_opt();
    opt->s_mm = 1; opt->s_gapo = 3; opt->s_gape = 1; opt->max_diff = 3; opt->max_top2 = 30;
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_ref_t mr;
    ba::aln_meth_group_t group; group.ref = &mr; group.mo = &mo; group.opt = opt;
    // Each case starts from a fresh slot with every row stored before the boundary runs, as in
    // production (pending hits are flushed and cost-3 entries expanded before the search reaches 4).
    auto run = [&](int n_gapped) {
        ba::aln_meth_slot_t slot; slot.grp = &group;
        ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 3; job.score_cut = INT_MAX;
        slot.job = &job;
        ba::aln_meth_read_t result; slot.res = &result;
        for (int i = 0; i < 31; ++i) {
            ba::aln_meth_occ_t o{}; o.cost = 3; o.n_mm = 3; o.pos = 1000 * (i + 1);
            result.occ.push_back(o);
        }
        for (int i = 0; i < n_gapped; ++i) { // one-gap rows: cost 3, one difference
            ba::aln_meth_occ_t o{}; o.cost = 3; o.n_gapo = 1; o.pos = 100000 + 1000 * i;
            result.occ.push_back(o);
        }
        slot.best = 3;
        // While the next entry is at the best cost the stratum is incomplete: no ceiling, no -R stop.
        CHECK(ba::aln_meth_boundary(&slot, 3) == 0);
        CHECK(job.max_diff == 3);
        const int stop = ba::aln_meth_boundary(&slot, 4);
        CHECK(job.max_diff == 2);
        return stop;
    };
    CHECK(run(1) == 0);  // one best locus within the ceiling is not a repeat
    CHECK(run(31) == 1); // 31 best loci within the ceiling (> -R 30) are
    free(opt);
}

TEST_CASE("aln_meth: the difference ceiling comes from the stored best rows")
{
    // M=1, O=3, E=1, -n 4. The best locus holds a three-mismatch row at cost 3 (a one-gap row at
    // the same locus and cost may have been resolved and replaced by it). Only stored rows set the
    // ceiling, as at the finish: 3 + 1 = 4, so the search keeps paths a four-mismatch row needs.
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt = ba::gap_init_opt();
    opt->s_mm = 1; opt->s_gapo = 3; opt->s_gape = 1; opt->max_diff = 4;
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_ref_t mr;
    ba::aln_meth_group_t group; group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::aln_meth_slot_t slot; slot.grp = &group;
    ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 4; job.score_cut = INT_MAX;
    slot.job = &job;
    ba::aln_meth_read_t result; slot.res = &result;
    ba::aln_meth_occ_t o{}; o.cost = 3; o.n_mm = 3; o.pos = 1000;
    result.occ.push_back(o);
    slot.best = 3;
    CHECK(ba::aln_meth_boundary(&slot, 4) == 0);
    CHECK(job.max_diff == 4);
    free(opt);
}

TEST_CASE("aln_meth: under conversion-blind the search ceiling is stock's, and a pruned mirror-free row is noted")
{
    // Default penalties (M=3, O=11, E=4), -n 5. The best locus is one gap open (cost 11, one
    // difference), so stock's ceiling is 2, and conversion-blind keeps it: the search is that of
    // --meth-mapq scoring. With the mirror cell free a locus can cost less than 11 with more
    // differences (X: three real mismatches and one mirror, 12, mirror-free 9 with three), and the
    // mirror-free strata then keep rows of up to four differences up to 9 + 3: at next 12 the
    // ceiling can prune one, so the strata are unknown (blind_need). They are complete with X1 in
    // place of X (a gap open and a mirror mismatch: 14, mirror-free 11 with one difference, so
    // the mirror-free ceiling is 2), at next 13 (above 9 + 3), or without X.
    namespace ba = bwa_aln;
    struct Case { int blind, x, next, need; }; // x: 0 none, 1 X, 2 X1
    for (const Case &k : {Case{0, 1, 12, 0}, Case{1, 1, 12, 1}, Case{1, 2, 12, 0}, Case{1, 1, 13, 0}, Case{1, 0, 12, 0}}) {
        CAPTURE(k.blind); CAPTURE(k.x); CAPTURE(k.next);
        ba::gap_opt_t *opt = ba::gap_init_opt();
        opt->max_diff = 5;
        ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
        ba::aln_meth_ref_t mr;
        ba::aln_meth_group_t group; group.ref = &mr; group.mo = &mo; group.opt = opt;
        ba::aln_meth_slot_t slot; slot.grp = &group; slot.blind = k.blind; slot.max_diff = 5;
        ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 5; job.score_cut = INT_MAX;
        slot.job = &job;
        ba::aln_meth_read_t result; slot.res = &result;
        ba::aln_meth_occ_t gapped{}; gapped.cost = 11; gapped.n_gapo = 1; gapped.pos = 1000;
        gapped.alignment.rb = 1000;
        result.occ.push_back(gapped);
        if (k.x) {
            ba::aln_meth_occ_t x{}; x.n_mirror = 1; x.pos = 2000; x.alignment.rb = 2000;
            if (k.x == 1) { x.cost = 12; x.n_mm = 4; }
            else { x.cost = 14; x.n_mm = 1; x.n_gapo = 1; }
            result.occ.push_back(x);
        }
        slot.best = 11;
        CHECK(ba::aln_meth_boundary(&slot, k.next) == 0);
        CHECK(job.max_diff == 2);
        CHECK(slot.blind_need == k.need);
        CHECK(slot.need_next == (k.blind ? k.next : -1));
        // decided once, where the cuts first apply
        CHECK(ba::aln_meth_boundary(&slot, k.next + 1) == 0);
        CHECK(slot.blind_need == k.need);
        free(opt);
    }
}

TEST_CASE("aln_meth: under conversion-blind the -R stop is stock's, and notes unknown mirror-free strata")
{
    // Default penalties, -n 5, -R 30: 31 best loci at cost 12 (four mismatches) are a repeat, and
    // the search stops at next 13 with or without conversion-blind. A locus with one gap open, one
    // mismatch and that mismatch a mirror costs 14 but 11 with the mirror cell free, so the
    // mirror-free best is 11 and unique: its strata run to 14 and the entries from 13 on were not
    // expanded, so they are unknown (blind_need). Without it the mirror-free best loci are the 31,
    // over -R themselves, so a mirror-free run stops there too. Stopping at a later next (15, past
    // 11 + 3) leaves nothing unexpanded.
    namespace ba = bwa_aln;
    for (int blind = 0; blind < 2; ++blind)
        for (int mirror_row = 0; mirror_row < 2; ++mirror_row)
            for (int next : {13, 15}) {
                CAPTURE(blind); CAPTURE(mirror_row); CAPTURE(next);
                ba::gap_opt_t *opt = ba::gap_init_opt();
                opt->max_diff = 5; opt->max_top2 = 30;
                ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
                ba::aln_meth_ref_t mr;
                ba::aln_meth_group_t group; group.ref = &mr; group.mo = &mo; group.opt = opt;
                ba::aln_meth_slot_t slot; slot.grp = &group; slot.blind = blind; slot.max_diff = 5;
                ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 5; job.score_cut = INT_MAX;
                slot.job = &job;
                ba::aln_meth_read_t result; slot.res = &result;
                for (int i = 0; i < 31; ++i) {
                    ba::aln_meth_occ_t o{}; o.cost = 12; o.n_mm = 4; o.pos = 1000 * (i + 1);
                    o.alignment.rb = (int64_t)o.pos;
                    result.occ.push_back(o);
                }
                if (mirror_row) {
                    ba::aln_meth_occ_t o{}; o.cost = 14; o.n_mm = 1; o.n_mirror = 1; o.n_gapo = 1; o.pos = 50000;
                    o.alignment.rb = 50000;
                    result.occ.push_back(o);
                }
                slot.best = 12;
                CHECK(ba::aln_meth_boundary(&slot, next) == 1);
                CHECK(slot.blind_need == (blind && mirror_row && next == 13));
                free(opt);
            }
}

TEST_CASE("aln_meth: under conversion-blind a mirror-free run's own -R stop keeps the rows it resolved")
{
    // Default penalties (M=3), -n 5, -R 1. A is exact (0). The mirror table holds B, two mirror
    // mismatches (6, mirror-free 0) and, with two mirror loci, C (the same). Two loci at mirror-free
    // 0 are over -R, so a mirror-free run stops at its first boundary; this search, with one best
    // locus, goes on and can resolve rows (an ordinary one-mismatch locus at 3, say) a mirror-free
    // run never reaches. The rows resolved there are the mirror-free run's: they are kept
    // (mf_stop, mf_occ, mf_mirror) for the strata, unless next is already past 0 + 3 (no later row
    // enters them) or the search stops there too (it resolves nothing later).
    // With a_cost 3 (A has one mismatch) the mirror-free best (0) is below this search's (3): with
    // B and C over -R the mirror-free run stops at an earlier boundary (pre: next 1), before this
    // search stores any row at 3, and its rows are kept from there whether or not this search stops
    // at its own boundary.
    namespace ba = bwa_aln;
    // pre: an earlier boundary at next 1, where only the mirror-free best stratum is complete;
    // extra_best: a second locus like A (two best loci are over -R: this search stops too)
    struct Case { int a_cost, n_mirror_loci, extra_best, pre, next, stop, keep; };
    for (const Case &k : {Case{0, 1, 0, 0, 1, 0, 1}, Case{0, 1, 0, 0, 4, 0, 0}, Case{0, 0, 0, 0, 1, 0, 0},
                          Case{0, 1, 1, 0, 1, 1, 0}, Case{3, 2, 0, 0, 1, 0, 1}, Case{3, 2, 1, 1, 4, 1, 1},
                          Case{3, 2, 0, 1, 4, 0, 1}, Case{3, 1, 0, 0, 1, 0, 0}, Case{3, 2, 0, 0, 5, 0, 0}}) {
        CAPTURE(k.a_cost); CAPTURE(k.n_mirror_loci); CAPTURE(k.extra_best); CAPTURE(k.pre); CAPTURE(k.next);
        for (int blind = 0; blind < 2; ++blind) {
            CAPTURE(blind);
            ba::gap_opt_t *opt = ba::gap_init_opt();
            opt->max_diff = 5; opt->max_top2 = 1;
            ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
            ba::aln_meth_ref_t mr;
            ba::aln_meth_group_t group; group.ref = &mr; group.mo = &mo; group.opt = opt;
            ba::aln_meth_slot_t slot; slot.grp = &group; slot.blind = blind; slot.max_diff = 5;
            ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 5; job.score_cut = INT_MAX;
            slot.job = &job;
            ba::aln_meth_read_t result; slot.res = &result;
            for (int i = 0; i < 1 + k.extra_best; ++i) {
                ba::aln_meth_occ_t a{}; a.cost = k.a_cost; a.n_mm = k.a_cost / 3; a.pos = 1000 + 1000 * i;
                a.alignment.rb = (int64_t)a.pos;
                result.occ.push_back(a);
            }
            for (int i = 0; blind && i < k.n_mirror_loci; ++i) {
                ba::aln_meth_occ_t b{}; b.cost = 6; b.n_mm = 2; b.n_mirror = 2; b.pos = 5000 + 1000 * i;
                b.alignment.rb = (int64_t)b.pos;
                result.mirror_rows.push_back(b);
                slot.mf_best = 0;
            }
            const size_t n_occ = result.occ.size(), n_mirror = result.mirror_rows.size();
            slot.best = k.a_cost;
            if (k.pre) {
                CHECK(ba::aln_meth_boundary(&slot, 1) == 0);
                CHECK(job.max_diff == 5); // this search's best stratum is not complete: no cut
            }
            CHECK(ba::aln_meth_boundary(&slot, k.next) == k.stop);
            // the strata are known either way (the cap is not 0 for it)
            CHECK(slot.blind_need == 0);
            CHECK(slot.mf_stop == (blind && k.keep));
            if (blind && k.keep) { // the rows as they were; the mirror table stops
                CHECK(slot.mf_occ.size() == n_occ);
                CHECK(slot.mf_mirror.size() == n_mirror);
                CHECK(result.mirror_rows.empty());
            } else {
                CHECK(slot.mf_occ.empty());
                CHECK(result.mirror_rows.size() == n_mirror);
            }
            // decided once, at the mirror-free run's first boundary
            CHECK(slot.top2_next == (blind ? (k.pre ? 1 : k.next) : -1));
            free(opt);
        }
    }
}

TEST_CASE("aln_meth: a mirror-free -R stop at the search's own boundary leaves the need test out")
{
    // Default penalties, -n 5, -R 1. G lacks a base (one gap open: 11, one difference), so the
    // search's ceiling is 2 once its best stratum is complete. The mirror table holds X1 and X2,
    // four mismatches each, one a mirror (12, mirror-free 9 with three differences). The next
    // entry scores 12: both best strata are complete at this one boundary (nothing scored 10 or
    // 11). Two loci at mirror-free 9 are over -R 1, so a mirror-free run stops here, and the
    // search (one best locus) goes on: the strata are the rows resolved here (mf_stop). The need
    // test would read the strata's ceiling (min(-n, 3 + 1) = 4) against the search's (2) and mark
    // them unknown, but a mirror-free run that stops here needs no row past it: they are known.
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt = ba::gap_init_opt();
    opt->max_diff = 5; opt->max_top2 = 1;
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_ref_t mr;
    ba::aln_meth_group_t group; group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::aln_meth_slot_t slot; slot.grp = &group; slot.blind = 1; slot.max_diff = 5;
    ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 5; job.score_cut = INT_MAX;
    slot.job = &job;
    ba::aln_meth_read_t result; slot.res = &result;
    ba::aln_meth_occ_t g{}; g.cost = 11; g.n_gapo = 1; g.pos = 1000; g.alignment.rb = 1000;
    result.occ.push_back(g);
    for (int i = 0; i < 2; ++i) {
        ba::aln_meth_occ_t x{}; x.cost = 12; x.n_mm = 4; x.n_mirror = 1; x.pos = 5000 + 1000 * i;
        x.alignment.rb = (int64_t)x.pos;
        result.mirror_rows.push_back(x);
    }
    slot.mf_best = 9; slot.best = 11;
    CHECK(ba::aln_meth_boundary(&slot, 12) == 0); // one best locus: the search goes on
    CHECK(job.max_diff == 2);
    CHECK(slot.mf_stop == 1);
    CHECK(slot.mf_mirror.size() == 2u);
    CHECK(slot.need_next == 12);
    CHECK(slot.blind_need == 0); // known: the cap is not 0 for it
    free(opt);
}

TEST_CASE("aln_meth: the finish applies the difference ceiling only to a search that takes the cuts")
{
    // M=1, O=3: a one-gap best (cost 3, one difference) and a four-mismatch row (cost 4, within
    // best + M). Under the cuts the ceiling (1 + 1) drops the second; a search without them
    // (--known-snvs, -N, a negative penalty) keeps the cost window alone.
    namespace ba = bwa_aln;
    ba::gap_opt_t *opt = ba::gap_init_opt();
    opt->s_mm = 1; opt->s_gapo = 3; opt->s_gape = 1;
    ba::aln_meth_group_t group; group.opt = opt;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot; slot.grp = &group; slot.res = &result; slot.keep = 1;
    for (int cut = 0; cut < 2; ++cut) {
        CAPTURE(cut);
        result = ba::aln_meth_read_t();
        ba::aln_meth_occ_t gapped{}; gapped.rid = 0; gapped.hyp = 1; gapped.pos = 100; gapped.cost = 3; gapped.n_gapo = 1;
        ba::aln_meth_occ_t mm{}; mm.rid = 0; mm.hyp = 1; mm.pos = 200; mm.cost = 4; mm.n_mm = 4;
        result.occ.push_back(gapped); result.occ.push_back(mm);
        slot.cut = cut;
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.c1 == 1);
        CHECK(result.c2 == (cut ? 0 : 1));
        // the retained loci, as stored for pairing and output: the gapped best, then (without the
        // cuts) the four-mismatch row
        CHECK(result.occ.empty());
        REQUIRE(result.hits.size() == (cut ? 1u : 2u));
        CHECK(result.main == 0);
        for (const auto &h : result.hits) CHECK((h.rid == 0 && h.hyp == 1 && h.strand == 0));
        CHECK(result.hits[0].pos == 100);
        CHECK(result.hits[0].cost == 3);
        CHECK(result.hits[0].n_mm == 0);
        CHECK(result.hits[0].n_gapo == 1);
        if (!cut) {
            CHECK(result.hits[1].pos == 200);
            CHECK(result.hits[1].cost == 4);
            CHECK(result.hits[1].n_mm == 4);
            CHECK(result.hits[1].n_gapo == 0);
        }
    }
    free(opt);
}

TEST_CASE("aln_meth: under conversion-blind a saturation certificate is stock's, and notes unknown mirror-free strata")
{
    // Default penalties (M=3, O=11, E=4), -n 5. A certificate ends a single-end read's row work
    // at the boundary score next, with or without conversion-blind (the search is that of
    // --meth-mapq scoring); the observer then says whether the mirror-free strata are known.
    // - repeat, -R 30: 31 best loci at 12 (four mismatches). They are the mirror-free best too, over
    //   -R: a mirror-free run is a repeat as well, so the strata are known. With a locus of one gap
    //   open and one mirror mismatch (14, mirror-free 11) the mirror-free best is 11 and unique: its
    //   strata run to 14, so at next 13 they are unknown, and at next 15 no row they need is left.
    // - crowded: one exact locus and 255 one-mismatch loci (3). At next 3 rows of mirror-free cost
    //   3 can be left, so the strata are unknown; at next 4 they are complete.
    // - crowded, -R 1, two mirror table loci with two mirror mismatches each (6, mirror-free 0):
    //   three loci at mirror-free 0 are over -R, so a mirror-free run stops at this boundary and
    //   the rows resolved there are its strata (mf_stop), certificate or not.
    // - repeat, -R 0: one best locus is over -R, and so is the one mirror-free best locus: a
    //   mirror-free run stops there too, so the strata are known, as at stock's -R stop.
    namespace ba = bwa_aln;
    enum { REPEAT, REPEAT_MIRROR, CROWDED, CROWDED_MF_STOP, REPEAT_ONE };
    struct Case { int kind, next, cert, need, mf_stop; };
    for (const Case &k : {Case{REPEAT, 13, ba::ALN_METH_CERT_REPEAT, 0, 0},
                          Case{REPEAT_MIRROR, 13, ba::ALN_METH_CERT_REPEAT, 1, 0},
                          Case{REPEAT_MIRROR, 15, ba::ALN_METH_CERT_REPEAT, 0, 0},
                          Case{CROWDED, 3, ba::ALN_METH_CERT_CROWDED, 1, 0},
                          Case{CROWDED, 4, ba::ALN_METH_CERT_CROWDED, 0, 0},
                          Case{CROWDED_MF_STOP, 3, ba::ALN_METH_CERT_CROWDED, 0, 1},
                          Case{REPEAT_ONE, 1, ba::ALN_METH_CERT_REPEAT, 0, 0}}) {
        CAPTURE(k.kind); CAPTURE(k.next);
        int max_diff[2] = {0, 0};
        for (int blind = 0; blind < 2; ++blind) {
            CAPTURE(blind);
            ba::gap_opt_t *opt = ba::gap_init_opt();
            opt->max_diff = 5;
            opt->max_top2 = k.kind == CROWDED_MF_STOP ? 1 : k.kind == REPEAT_ONE ? 0 : 30;
            ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
            ba::aln_meth_ref_t mr;
            ba::aln_meth_group_t group; group.ref = &mr; group.mo = &mo; group.opt = opt;
            ba::aln_meth_slot_t slot; slot.grp = &group; slot.blind = blind; slot.max_diff = 5;
            slot.cert = 1;
            ba::gap_job_t job = {}; job.opt = *opt; job.max_diff = 5; job.score_cut = INT_MAX;
            slot.job = &job;
            ba::aln_meth_read_t result; slot.res = &result;
            auto locus = [&](int64_t cost, int n_mm, int n_gapo, int n_mirror, bwtint_t pos) {
                ba::aln_meth_occ_t o{}; o.cost = cost; o.n_mm = n_mm; o.n_gapo = n_gapo; o.n_mirror = n_mirror;
                o.pos = pos; o.alignment.rb = (int64_t)pos;
                return o;
            };
            if (k.kind == REPEAT || k.kind == REPEAT_MIRROR) {
                for (int i = 0; i < 31; ++i) result.occ.push_back(locus(12, 4, 0, 0, 1000 * (i + 1)));
                if (k.kind == REPEAT_MIRROR) result.occ.push_back(locus(14, 1, 1, 1, 50000));
                slot.best = 12;
            } else {
                result.occ.push_back(locus(0, 0, 0, 0, 1000));
                if (k.kind != REPEAT_ONE)
                    for (int i = 0; i < 255; ++i) result.occ.push_back(locus(3, 1, 0, 0, 10000 + 1000 * i));
                if (k.kind == CROWDED_MF_STOP && blind) {
                    for (int i = 0; i < 2; ++i) result.mirror_rows.push_back(locus(6, 2, 0, 2, 500000 + 1000 * i));
                    slot.mf_best = 0;
                }
                slot.best = 0;
            }
            const size_t n_occ = result.occ.size();
            CHECK(ba::aln_meth_boundary(&slot, k.next) == 1);
            // the search's own state does not depend on the observer
            CHECK(slot.stop == ba::ALN_METH_STOP_CERT);
            CHECK(result.cert == k.cert);
            CHECK(result.flags == 0);
            CHECK(result.occ.size() == n_occ);
            max_diff[blind] = job.max_diff;
            CHECK(slot.blind_need == (blind && k.need));
            CHECK(slot.mf_stop == (blind && k.mf_stop));
            free(opt);
        }
        CHECK(max_diff[0] == max_diff[1]);
    }
}

namespace {
// A finish-only slot (no search) for the conversion-blind finish tests, default penalties.
struct BlindFinish {
    bwa_aln::gap_opt_t *opt = bwa_aln::gap_init_opt();
    bwa_aln::aln_meth_opt_t mo;
    bwa_aln::aln_meth_group_t group;
    bwa_aln::aln_meth_read_t result;
    bwa_aln::aln_meth_slot_t slot;
    explicit BlindFinish(int cut)
    {
        mo.m.meth_mode = 1; mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND;
        bwa_aln::aln_meth_opt_finish(&mo);
        group.opt = opt; group.mo = &mo;
        slot.grp = &group; slot.res = &result; slot.keep = 1; slot.cut = cut; slot.blind = 1;
    }
    ~BlindFinish() { free(opt); }
    void add(bwtint_t pos, int64_t cost, int n_mm, int n_mirror, int n_gapo)
    {
        bwa_aln::aln_meth_occ_t o{};
        o.rid = 0; o.hyp = 1; o.pos = pos; o.cost = cost; o.n_mm = n_mm; o.n_mirror = n_mirror; o.n_gapo = n_gapo;
        o.alignment.rb = (int64_t)pos; o.alignment.re = (int64_t)pos + 40;
        result.occ.push_back(o);
    }
    std::vector<std::pair<bwtint_t, int32_t>> blind_rows() const
    {
        std::vector<std::pair<bwtint_t, int32_t>> v;
        for (const auto &b : result.blind_rows) v.emplace_back(b.pos, b.cost);
        std::sort(v.begin(), v.end());
        return v;
    }
};

// Three off-site loci, scored through the real path scorer without building an index. G is a
// one-deletion row; A trades four ungapped mismatches for one mismatch and a deletion; Q has
// four mismatches, exactly one a mirror. The only known site is outside every candidate span.
struct EligibleRowFixture {
    bwa_aln::gap_opt_t *opt = bwa_aln::gap_init_opt();
    bwa_aln::aln_meth_opt_t mo;
    bntseq_t bns{};
    bntann1_t ann{};
    std::vector<uint8_t> pac;
    bwa_aln::ks_sites_t sites;
    bwa_aln::aln_meth_ref_t reference;
    bwa_aln::aln_meth_group_t group;
    bwa_aln::gap_job_t job{};
    bwa_aln::aln_meth_read_t result;
    bwa_aln::aln_meth_slot_t slot;
    bwa_aln::aln_meth_extra_t empty;
    const std::vector<uint32_t> ungapped{100u << 4};
    const std::vector<uint32_t> gap20{20u << 4, (1u << 4) | 2u, 80u << 4};
    const std::vector<uint32_t> gap40{40u << 4, (1u << 4) | 2u, 60u << 4};

    explicit EligibleRowFixture(bool known = true, bool blind = true)
    {
        std::string read;
        for (int i = 0; i < 20; ++i) read += "AG";
        read += std::string(20, 'T') + std::string(20, 'A') + std::string(20, 'C');
        const std::string g = read.substr(0, 20) + 'C' + read.substr(20);
        std::string a = read; a[20] = 'C'; a.insert(40, 1, 'G');
        std::string q = read; q[10] = q[12] = q[14] = 'C'; q[85] = 'T';
        // Independent base-by-base oracle for both A paths and the mirror-free Q best.
        int g_mm = 0, a_mm = 0, a_gap_mm = 0, q_mm = 0, q_mirror = 0;
        for (size_t i = 0; i < read.size(); ++i) {
            g_mm += read[i] != g[i + (i >= 20)];
            a_mm += read[i] != a[i];
            a_gap_mm += read[i] != a[i + (i >= 40)];
            q_mm += read[i] != q[i];
            q_mirror += read[i] == 'C' && q[i] == 'T';
        }
        REQUIRE(g_mm == 0); REQUIRE(a_mm == 4); REQUIRE(a_gap_mm == 1);
        REQUIRE(q_mm == 4); REQUIRE(q_mirror == 1);
        std::string text(1000, 'A');
        text.replace(100, g.size(), g); text.replace(400, a.size(), a); text.replace(700, q.size(), q);
        pac.assign((text.size() >> 2) + 9, 0);
        for (size_t i = 0; i < text.size(); ++i)
            pac[i >> 2] |= (uint8_t)(std::string("ACGT").find(text[i]) << ((3 - (i & 3)) * 2));
        ann.len = (int)text.size(); bns.anns = &ann; bns.n_seqs = 1; bns.l_pac = text.size();
        reference.bns = &bns; reference.pac = pac.data();
        sites.by_contig = {{{0, 0, 1}}}; sites.n_sites = 1;
        reference.known_snvs = known ? &sites : nullptr;
        opt->fnr = -1; opt->max_diff = 4; opt->max_gapo = 1; opt->seed_len = 1024;
        opt->s_mm = 3; opt->s_gapo = 12;
        mo.m.meth_mode = 1; mo.m.meth_scoring = MEM_METH_SCORING_GENOMIC;
        mo.m.meth_mapq = blind ? MEM_METH_MAPQ_CONVERSION_BLIND : MEM_METH_MAPQ_SCORING;
        bwa_aln::aln_meth_opt_finish(&mo);
        group.ref = &reference; group.mo = &mo; group.opt = opt; group.keep_strata = 1;
        group.max_xa_hits = 1000;
        job.opt = *opt; job.max_diff = 4; job.score_cut = bwa_aln::GAP_SCORE_LIMIT - 1;
        slot.grp = &group; slot.res = &result; slot.job = &job; slot.len = (int)read.size();
        slot.max_diff = 4; slot.cut = 1; slot.blind = blind; slot.keep = bwa_aln::ALN_METH_KEEP_STRATA;
        slot.loci.clear(); slot.windows.clear(); slot.mirror_loci.clear();
        for (char base : read) slot.rd_fwd.push_back((uint8_t)std::string("ACGT").find(base));
        for (auto i = slot.rd_fwd.rbegin(); i != slot.rd_fwd.rend(); ++i) slot.rd_rev.push_back(3 - *i);
        slot.extra = &empty;
    }
    ~EligibleRowFixture() { free(opt); }
    bwa_aln::aln_meth_candidate_t path(int64_t rb, const std::vector<uint32_t> &cigar) const
    {
        int span = 0;
        for (uint32_t op : cigar) if ((op & 15) != 1) span += op >> 4;
        return {0, 0, 1, rb, rb + span, cigar, false};
    }
    void score(std::vector<bwa_aln::aln_meth_candidate_t> rows)
    {
        bwa_aln::aln_meth_extra_t extra; extra.rows = std::move(rows);
        slot.extra = &extra; slot.extras_done = 0;
        bwa_aln::aln_meth_score_extras(&slot);
        slot.extra = &empty;
    }
};
} // namespace

TEST_CASE("aln_meth: a repeated blind-only candidate is scored once and does not claim its window")
{
    // Overlapping ALT windows can forward one blind-only path more than once.
    EligibleRowFixture f;
    auto blind = f.path(400, f.ungapped);
    blind.blind = true;
    f.score({blind});
    // The path was scored: its mirror-free row is in the mirror table.
    REQUIRE(f.result.mirror_rows.size() == 1);
    CHECK(f.result.mirror_rows[0].pos == 400);
    CHECK(f.result.mirror_rows[0].alignment.cigar == f.ungapped);
    const auto first = f.result.mirror_rows[0];
    // Empty the mirror table (its rows, index and byte budget) so that it cannot reject a rescored
    // copy as identical: a row reappears only if the scorer runs on that copy again.
    auto empty_mirror_table = [&f] {
        f.result.mirror_rows.clear(); f.slot.mirror_loci.clear(); f.slot.mirror_bytes = 0;
    };
    empty_mirror_table();
    f.score({blind, blind});
    CHECK(f.slot.blind_keys.size() == 1); // one key for the three copies
    CHECK(f.slot.windows.size() == 0);    // its window is not claimed
    CHECK(f.result.occ.empty());          // a blind-only row is never a genomic row
    CHECK(f.result.mirror_rows.empty());  // the two later copies never reached the scorer
    {
        // Control: with its key forgotten, the same copy is scored again and its row comes back.
        EligibleRowFixture g;
        g.score({blind});
        REQUIRE(g.result.mirror_rows.size() == 1);
        g.result.mirror_rows.clear(); g.slot.mirror_loci.clear(); g.slot.mirror_bytes = 0;
        g.slot.blind_keys.clear();
        g.score({blind});
        REQUIRE(g.result.mirror_rows.size() == 1);
        CHECK(g.result.mirror_rows[0].cost == first.cost);
        CHECK(g.result.mirror_rows[0].n_mm == first.n_mm);
    }
    // A genomic candidate of the same window and path, after the blind copies, is still scored.
    f.score({blind, f.path(400, f.ungapped)});
    CHECK(f.slot.blind_keys.size() == 1);
    CHECK(f.slot.windows.size() == 1);
    bool genomic = false;
    for (const auto &o : f.result.occ)
        genomic |= o.pos == 400 && o.alignment.cigar == f.ungapped;
    CHECK(genomic);
}

TEST_CASE("aln_meth: genomic row selection preserves the live mirror-free canonical alternative")
{
    namespace ba = bwa_aln;
    for (bool frozen : {false, true}) {
        CAPTURE(frozen);
        EligibleRowFixture f;
        f.score({f.path(100, f.gap20), f.path(400, f.ungapped), f.path(700, f.ungapped),
                 f.path(400, f.gap40)});
        REQUIRE(f.result.flags == 0); REQUIRE(f.result.occ.size() == 3);
        const auto canonical = f.result.occ[1];
        REQUIRE(canonical.pos == 400); REQUIRE(canonical.cost == 12); REQUIRE(canonical.n_mm == 4);
        REQUIRE(canonical.n_mirror == 0); REQUIRE(canonical.alignment.cigar == f.ungapped);
        REQUIRE(f.result.genomic_rows.size() == 1);
        REQUIRE(f.result.genomic_rows[0].cost == 15);
        REQUIRE(f.result.genomic_rows[0].n_mm == 1); REQUIRE(f.result.genomic_rows[0].n_gapo == 1);
        REQUIRE(f.result.genomic_rows[0].alignment.cigar == f.gap40);
        // A is still canonical, so only its losing gapped row was observed in the mirror table.
        for (const auto &o : f.result.mirror_rows)
            REQUIRE_FALSE((o.pos == 400 && o.alignment.cigar == f.ungapped));
        if (frozen) {
            // Preloaded rows can precede a mirror-free -R 0 stop at 10, before genomic best 12.
            f.opt->max_top2 = f.job.opt.max_top2 = 0;
            REQUIRE(ba::aln_meth_boundary(&f.slot, 10) == 0);
            REQUIRE(f.slot.mf_stop == 1); REQUIRE_FALSE(f.slot.mf_occ.empty());
        } else {
            REQUIRE(ba::aln_meth_boundary(&f.slot, 16) == 0);
            REQUIRE(f.job.max_diff == 2);
            REQUIRE(f.slot.mf_stop == 0); REQUIRE(f.slot.mf_occ.empty());
        }
        REQUIRE(f.slot.blind_need == 0);
        ba::aln_meth_slot_finish(&f.slot);
        CHECK(f.result.flags == 0); CHECK(f.result.audit == 0); CHECK(f.result.blind_incomplete == 0);
        CHECK(f.result.c1 == 1); CHECK(f.result.c2 == 1); REQUIRE(f.result.hits.size() == 2);
        const auto &g = f.result.hits[0], &a = f.result.hits[1];
        CHECK(g.pos == 100); CHECK(g.cost == 12); CHECK(cigar_of(f.result, g) == f.gap20);
        CHECK(std::make_tuple(a.rid, a.hyp, a.strand, a.pos, a.span, a.cost, a.alt) ==
              std::make_tuple(0, 1, 0, 400, 101, 15, 0));
        CHECK(std::make_tuple(a.n_mm, a.n_gapo, a.n_gape, a.n_conv, a.n_mirror) ==
              std::make_tuple(1, 1, 0, 0, 0));
        CHECK(cigar_of(f.result, a) == f.gap40); // genomic identity must remain the eligible row
        CHECK(f.result.blind_best == 9); CHECK(f.result.blind_cut == 12); CHECK(f.result.blind_ceiling == 4);
        CHECK(f.result.blind_c1 == 1); CHECK(f.result.blind_c2 == 2);
        const auto alt = std::find_if(f.result.blind_alt.begin(), f.result.blind_alt.end(),
                                     [](const ba::aln_meth_blind_row_t &o) { return o.pos == 400; });
        REQUIRE(alt != f.result.blind_alt.end());
        CHECK(std::make_tuple(alt->rid, alt->hyp, (int)alt->strand, alt->pos, alt->span, alt->cost, alt->alt) ==
              std::make_tuple(0, 1, 0, 400, 100, 12, 0));
        CHECK(std::make_tuple(alt->n_mm, alt->n_gapo, alt->n_gape, (int)alt->unreached) ==
              std::make_tuple(4, 0, 0, 0)); // gap-free span 100: the independently checked 100M row
        CHECK(ba::aln_meth_blind_selected(f.result, a, 3, 1));
        REQUIRE(f.result.blind_rows.size() == 1);
        CHECK(f.result.blind_rows[0].pos == 700); CHECK(f.result.blind_rows[0].cost == 9);
    }
}

TEST_CASE("aln_meth: unrelated known sites enable eligible off-site row retention")
{
    namespace ba = bwa_aln;
    for (bool known : {false, true}) {
        CAPTURE(known);
        EligibleRowFixture f(known, false);
        f.score({f.path(100, f.gap20), f.path(400, f.ungapped), f.path(400, f.gap40)});
        REQUIRE(f.sites.n_sites == 1); REQUIRE(f.sites.by_contig[0][0].pos == 0);
        REQUIRE(f.empty.rows.empty()); REQUIRE(f.empty.horizon == INT64_MAX);
        REQUIRE(f.result.occ.size() == 2);
        for (const auto &o : f.result.occ) {
            REQUIRE(o.alignment.rb >= 100); REQUIRE(o.alt == 0); REQUIRE(o.ks_site == -1);
        }
        CHECK(f.result.genomic_rows.size() == (known ? 1u : 0u));
        ba::aln_meth_slot_finish(&f.slot);
        CHECK(f.result.flags == 0); CHECK(f.result.audit == 0);
        CHECK(f.result.c1 == 1); CHECK(f.result.c2 == (known ? 1 : 0));
        REQUIRE(f.result.hits.size() == (known ? 2u : 1u));
        CHECK(f.result.hits[0].pos == 100); CHECK(f.result.hits[0].cost == 12);
        CHECK(cigar_of(f.result, f.result.hits[0]) == f.gap20);
        if (known) {
            const auto &a = f.result.hits[1];
            CHECK(std::make_tuple(a.rid, a.hyp, a.strand, a.pos, a.span, a.cost, a.alt) ==
                  std::make_tuple(0, 1, 0, 400, 101, 15, 0));
            CHECK(std::make_tuple(a.n_mm, a.n_gapo, a.n_gape, a.n_conv, a.n_mirror) ==
                  std::make_tuple(1, 1, 0, 0, 0));
            CHECK(cigar_of(f.result, a) == f.gap40);
        } else CHECK(f.slot.genomic_bytes == 0);
    }
}

TEST_CASE("aln_meth: accepted genomic alternatives cumulatively charge insertions and replacements")
{
    namespace ba = bwa_aln;
    const uint64_t limit = 64ULL << 20;
    const std::vector<uint32_t> gap41{41u << 4, (1u << 4) | 2u, 59u << 4};
    const std::vector<uint32_t> gap42{42u << 4, (1u << 4) | 2u, 58u << 4};
    EligibleRowFixture f(true, false);
    f.opt->mode |= BWA_MODE_NONSTOP; f.job.opt.mode = f.opt->mode;
    f.slot.cut = 0; // -N reaches the cost-18/diff-3 bucket without a best+M cut
    f.score({f.path(400, f.ungapped)});
    REQUIRE(f.slot.genomic_bytes == 0); REQUIRE(f.result.genomic_rows.empty());
    f.score({f.path(400, gap42)});
    REQUIRE(f.result.flags == 0); REQUIRE(f.result.genomic_rows.size() == 1);
    const uint64_t first = f.slot.genomic_bytes;
    REQUIRE(first > 0); REQUIRE(first < limit);
    CHECK(f.result.genomic_rows[0].cost == 18); CHECK(f.result.genomic_rows[0].n_mm == 2);
    CHECK(f.result.genomic_rows[0].n_gapo == 1); CHECK(f.result.genomic_rows[0].alignment.cigar == gap42);
    // Same bucket and same counts: the earlier deletion is the deterministic better CIGAR.
    f.score({f.path(400, gap41)});
    REQUIRE(f.result.genomic_rows.size() == 1);
    CHECK(f.result.genomic_rows[0].alignment.cigar == gap41);
    CHECK(f.slot.genomic_loci.size() == 1);
    REQUIRE(f.slot.genomic_bytes > first);
    const uint64_t replacement = f.slot.genomic_bytes - first;
    REQUIRE(replacement < limit - first);
    f.score({f.path(400, f.gap40)});
    REQUIRE(f.result.genomic_rows.size() == 2);
    CHECK(f.slot.genomic_bytes > first + replacement); CHECK(f.result.flags == 0);

    EligibleRowFixture bounded(true, false);
    bounded.opt->mode |= BWA_MODE_NONSTOP; bounded.job.opt.mode = bounded.opt->mode;
    bounded.slot.cut = 0;
    bounded.score({bounded.path(400, bounded.ungapped)});
    bounded.slot.genomic_bytes = limit - first - replacement + 1;
    const uint64_t seeded = bounded.slot.genomic_bytes;
    bounded.score({bounded.path(400, gap42)});
    REQUIRE(bounded.result.flags == 0); REQUIRE(bounded.result.genomic_rows.size() == 1);
    REQUIRE(bounded.slot.genomic_bytes == seeded + first); // accepted work really spends the budget
    bounded.score({bounded.path(400, gap41)});
    CHECK((bounded.result.flags & ba::ALN_METH_BIND_CIGAR) != 0);
    CHECK(bounded.slot.stop == ba::ALN_METH_STOP_CIGAR); CHECK(bounded.slot.blind_need == 1);
    CHECK(bounded.slot.genomic_bytes == seeded + first); // rejected replacement is not installed
    REQUIRE(bounded.result.genomic_rows.size() == 1);
    CHECK(bounded.result.genomic_rows[0].alignment.cigar == gap42);
}

TEST_CASE("aln_meth: a locus the finish's ceiling drops is a conversion-blind row")
{
    // Default penalties. G: one gap open (cost 11, one difference). X: four mismatches, one a
    // mirror (12, mirror-free 9 with three). X2: four mismatches (12). Under the cuts stock keeps
    // G alone (ceiling 2); the mirror-free strata are X (best), then G and X2 (within 9 + 3, and
    // four differences within X's 3 + 1). X and X2 are within the genomic cost window but over
    // its ceiling, so they are neither hits nor counted genomically: the shadow pairing can see
    // them only as blind rows. Without the cuts all three are hits.
    for (int cut = 0; cut < 2; ++cut) {
        CAPTURE(cut);
        BlindFinish f(cut);
        f.add(100, 11, 0, 0, 1);
        f.add(200, 12, 4, 1, 0);
        f.add(300, 12, 4, 0, 0);
        bwa_aln::aln_meth_slot_finish(&f.slot);
        CHECK(f.result.c1 == 1);
        CHECK(f.result.c2 == (cut ? 0 : 2));
        CHECK(f.result.hits.size() == (cut ? 1u : 3u));
        CHECK(f.result.blind_best == 9);
        CHECK(f.result.blind_c1 == 1);
        CHECK(f.result.blind_c2 == 2);
        using Rows = std::vector<std::pair<bwtint_t, int32_t>>;
        CHECK(f.blind_rows() == (cut ? Rows{{200, 9}, {300, 12}} : Rows{}));
    }
}

TEST_CASE("aln_meth: after a mirror-free -R stop the conversion-blind strata are the rows resolved there")
{
    // Default penalties, under the cuts. A is exact (0); the mirror table holds B and C, two mirror
    // mismatches each (6, mirror-free 0). Three loci at mirror-free 0 are over -R 2, so a
    // mirror-free run stops where it has resolved A, B and C (mf_stop: the rows kept as they were
    // there), while this search, with one best locus, goes on to D, one mismatch (3), within the
    // mirror-free strata's cut (0 + 3) and ceiling (0 + 1). The strata are the mirror-free run's:
    // three loci at 0 and nothing above, B and C as rows; D, a hit the run never reaches, is not
    // in its selection (unreached), and the strata are known (not blind_incomplete). Taken from
    // every row instead (no stop kept), D would be a second-stratum locus.
    for (int kept = 0; kept < 2; ++kept) {
        CAPTURE(kept);
        BlindFinish f(1);
        f.add(1000, 0, 0, 0, 0);
        auto row = [](bwtint_t pos) {
            bwa_aln::aln_meth_occ_t o{};
            o.rid = 0; o.hyp = 1; o.pos = pos; o.cost = 6; o.n_mm = 2; o.n_mirror = 2;
            o.alignment.rb = (int64_t)pos; o.alignment.re = (int64_t)pos + 40;
            return o;
        };
        if (kept) {
            f.slot.mf_stop = 1;
            f.slot.mf_occ = f.result.occ;
            f.slot.mf_mirror = {row(5000), row(6000)};
        } else f.result.mirror_rows = {row(5000), row(6000)};
        f.add(2000, 3, 1, 0, 0); // D, resolved after the mirror-free stop
        bwa_aln::aln_meth_slot_finish(&f.slot);
        // the genomic result is the same either way
        CHECK(f.result.c1 == 1);
        CHECK(f.result.c2 == 1);
        REQUIRE(f.result.hits.size() == 2u);
        CHECK(f.result.blind_incomplete == 0);
        CHECK(f.result.blind_best == 0);
        CHECK(f.result.blind_c1 == 3);
        CHECK(f.result.blind_c2 == (kept ? 0 : 1));
        using Rows = std::vector<std::pair<bwtint_t, int32_t>>;
        CHECK(f.blind_rows() == (Rows{{5000, 0}, {6000, 0}}));
        for (const auto &h : f.result.hits) {
            CAPTURE(h.pos);
            const bool sel = bwa_aln::aln_meth_blind_selected(f.result, h, f.opt->s_mm, 1);
            CHECK(sel == (h.pos == 1000 || !kept));
        }
        CHECK(f.slot.mf_occ.empty()); // released with the read
    }
}

TEST_CASE("aln_meth: a mirror-free -R stop before the genomic best leaves that best out of the conversion-blind selection")
{
    // Default penalties, under the cuts. The mirror table holds B and C, two mirror mismatches
    // each (6, mirror-free 0): over -R 1, a mirror-free run stops at its first boundary (next 1),
    // before this search stores A, its best, with one mismatch (3). A mirror-free run never
    // reaches A: it is not in the selection, so the single-end cap is 0 (meth_blind_se_cap's
    // first test). Taken from every row instead, A would be a second-stratum locus.
    for (int kept = 0; kept < 2; ++kept) {
        CAPTURE(kept);
        BlindFinish f(1);
        auto row = [](bwtint_t pos) {
            bwa_aln::aln_meth_occ_t o{};
            o.rid = 0; o.hyp = 1; o.pos = pos; o.cost = 6; o.n_mm = 2; o.n_mirror = 2;
            o.alignment.rb = (int64_t)pos; o.alignment.re = (int64_t)pos + 40;
            return o;
        };
        if (kept) {
            f.slot.mf_stop = 1;
            f.slot.mf_mirror = {row(5000), row(6000)}; // mf_occ empty: no genomic row yet
        } else f.result.mirror_rows = {row(5000), row(6000)};
        f.add(1000, 3, 1, 0, 0); // A
        bwa_aln::aln_meth_slot_finish(&f.slot);
        REQUIRE(f.result.hits.size() == 1u);
        REQUIRE(f.result.main == 0);
        CHECK(f.result.blind_incomplete == 0);
        CHECK(f.result.blind_best == 0);
        CHECK(f.result.blind_c1 == 2);
        CHECK(f.result.blind_c2 == (kept ? 0 : 1));
        using Rows = std::vector<std::pair<bwtint_t, int32_t>>;
        CHECK(f.blind_rows() == (Rows{{5000, 0}, {6000, 0}}));
        const auto &h = f.result.hits[f.result.main];
        CHECK(bwa_aln::aln_meth_blind_selected(f.result, h, f.opt->s_mm, 1) == !kept);
        CHECK(bwa_aln::aln_meth_blind_view(f.result, h, f.opt->s_mm).unreached == kept);
    }
}

TEST_CASE("aln_meth: a read with no locus past a mirror-free -R stop and a dropped candidate has unknown strata")
{
    // Default penalties, under the cuts. A mirror-free run stopped on -R at B and C (mirror rows,
    // 6, mirror-free 0), and every genomic candidate was dropped as unrepresentable, so occ is
    // empty. The dropped candidate leaves the read incomplete (ALN_METH_BIND_UNREP); the strata
    // must see that flag, as the nonempty branch's do, and be unknown (blind_incomplete).
    BlindFinish f(1);
    auto row = [](bwtint_t pos) {
        bwa_aln::aln_meth_occ_t o{};
        o.rid = 0; o.hyp = 1; o.pos = pos; o.cost = 6; o.n_mm = 2; o.n_mirror = 2;
        o.alignment.rb = (int64_t)pos; o.alignment.re = (int64_t)pos + 40;
        return o;
    };
    f.slot.mf_stop = 1;
    f.slot.mf_mirror = {row(5000), row(6000)};
    f.result.n_unrepresentable = 1;
    f.slot.unrep_cost = 0;
    bwa_aln::aln_meth_slot_finish(&f.slot);
    CHECK(f.result.hits.empty());
    CHECK((f.result.flags & bwa_aln::ALN_METH_BIND_UNREP) != 0);
    CHECK(f.result.blind_incomplete == 1);
}

TEST_CASE("aln_meth: after a mirror-free -R stop a locus whose occ row changed keeps the row it had there")
{
    // Default penalties, under the cuts. At the mirror-free stop A's locus holds a row with one
    // mismatch that is a mirror (3, mirror-free 0); B and C are mirror rows (6, mirror-free 0).
    // Later the search replaces A's occ row with one ordinary mismatch (3, mirror-free 3) at the
    // same locus. The strata take A at the row it had at the stop: a hit at mirror-free 0, not
    // unreached, one of three best loci.
    BlindFinish f(1);
    auto row = [](bwtint_t pos, int64_t cost, int n_mm, int n_mirror) {
        bwa_aln::aln_meth_occ_t o{};
        o.rid = 0; o.hyp = 1; o.pos = pos; o.cost = cost; o.n_mm = n_mm; o.n_mirror = n_mirror;
        o.alignment.rb = (int64_t)pos; o.alignment.re = (int64_t)pos + 40;
        o.alignment.cigar = {40u << 4};
        return o;
    };
    f.slot.mf_stop = 1;
    f.slot.mf_occ = {row(1000, 3, 1, 1)};
    f.slot.mf_mirror = {row(5000, 6, 2, 2), row(6000, 6, 2, 2)};
    f.result.occ.push_back(row(1000, 3, 1, 0)); // A's row now, a different CIGAR
    f.result.occ.back().alignment.cigar = {39u << 4, 1u << 4};
    bwa_aln::aln_meth_slot_finish(&f.slot);
    REQUIRE(f.result.hits.size() == 1u);
    REQUIRE(f.result.main == 0);
    const auto &h = f.result.hits[f.result.main];
    const bwa_aln::aln_meth_blind_row_t m = bwa_aln::aln_meth_blind_view(f.result, h, f.opt->s_mm);
    CHECK(m.unreached == 0);
    CHECK(m.cost == 0);
    CHECK(m.n_mm == 0);
    CHECK(bwa_aln::aln_meth_blind_selected(f.result, h, f.opt->s_mm, 1));
    CHECK(f.result.blind_best == 0);
    CHECK(f.result.blind_c1 == 3);
    CHECK(f.result.blind_c2 == 0);
}

TEST_CASE("aln_meth: after a mirror-free -R stop a locus over the ceiling keeps its lowest row")
{
    // -M 3 -O 1 -E 1, under the cuts. O is exact (0, the best; ceiling 0 + 1). Locus L holds X,
    // one gap open and one extension (2, two differences), and Y, one mismatch (3, one). A
    // mirror-free run that goes on past its best stratum applies the ceiling before it reaches a
    // costlier row, so the strata hold L at Y (within the ceiling). One that stops on -R at its
    // first boundary has resolved both and keeps L at X, its lowest row, which the ceiling drops.
    for (int kept = 0; kept < 2; ++kept) {
        CAPTURE(kept);
        BlindFinish f(1);
        f.opt->s_mm = 3; f.opt->s_gapo = 1; f.opt->s_gape = 1;
        auto row = [](bwtint_t pos, int64_t cost, int n_mm, int n_gapo, int n_gape) {
            bwa_aln::aln_meth_occ_t o{};
            o.rid = 0; o.hyp = 1; o.pos = pos; o.cost = cost; o.n_mm = n_mm; o.n_gapo = n_gapo; o.n_gape = n_gape;
            o.alignment.rb = (int64_t)pos; o.alignment.re = (int64_t)pos + 40;
            return o;
        };
        f.result.occ = {row(1000, 0, 0, 0, 0), row(2000, 2, 0, 1, 1)}; // O, L at X
        const bwa_aln::aln_meth_occ_t y = row(2000, 3, 1, 0, 0);
        if (kept) {
            f.slot.mf_stop = 1;
            f.slot.mf_occ = f.result.occ;
            f.slot.mf_mirror = {y};
        } else f.result.mirror_rows = {y};
        bwa_aln::aln_meth_slot_finish(&f.slot);
        CHECK(f.result.blind_best == 0);
        CHECK(f.result.blind_c1 == 1);
        CHECK(f.result.blind_c2 == (kept ? 0 : 1));
        if (kept) {
            CHECK(f.result.blind_rows.empty());
        } else { // the packed competitor is L at Y, not X (2000 too, but cost 2 with one gap)
            REQUIRE(f.result.blind_rows.size() == 1u);
            const bwa_aln::aln_meth_blind_row_t &r = f.result.blind_rows[0];
            CHECK(r.pos == (bwtint_t)2000);
            CHECK(r.cost == 3);
            CHECK(r.n_mm == 1);
            CHECK(r.n_gapo == 0);
            CHECK(r.n_gape == 0);
        }
    }
}

TEST_CASE("aln_meth: a read left incomplete past a mirror-free -R stop has unknown conversion-blind strata")
{
    // As above (A exact, B and C mirror rows over -R): the search goes on past the mirror-free stop
    // and then binds -m. A mirror-free run is complete at its stop and would pair the read, so
    // the strata are unknown (both ends' caps 0); without the stop the flags alone leave them be.
    for (int kept = 0; kept < 2; ++kept) {
        CAPTURE(kept);
        BlindFinish f(1);
        f.add(1000, 0, 0, 0, 0);
        bwa_aln::aln_meth_occ_t b{};
        b.rid = 0; b.hyp = 1; b.pos = 5000; b.cost = 6; b.n_mm = 2; b.n_mirror = 2;
        b.alignment.rb = 5000; b.alignment.re = 5040;
        if (kept) {
            f.slot.mf_stop = 1;
            f.slot.mf_occ = f.result.occ;
            f.slot.mf_mirror = {b};
        } else f.result.mirror_rows = {b};
        f.result.flags |= bwa_aln::ALN_METH_BIND_M;
        bwa_aln::aln_meth_slot_finish(&f.slot);
        CHECK(f.result.blind_incomplete == kept);
    }
}

TEST_CASE("aln_meth: equal mirror-free costs prefer fewer differences before CIGAR")
{
    namespace ba = bwa_aln;
    // Default penalties: 4D + two mirrors costs 29 genomic, 23 mirror-free; 1D + four
    // ordinary mismatches costs 23 in both views. With extensions counted, genomic differences
    // prefer 1D (five versus six), but mirror-free differences prefer 4D (four versus five).
    // Keep the zero-mirror/CIGAR control; without extensions the 4D ceiling is two, not five,
    // and without cuts the six-difference competitor must survive in the mirror-free strata.
    const std::vector<uint32_t> four_del = {20u << 4, 4u << 4 | 2, 20u << 4};
    const std::vector<uint32_t> one_del = {10u << 4, 1u << 4 | 2, 30u << 4};
    for (bool gape : {false, true}) for (int cut : {0, 1}) for (int mirrors : {0, 2}) {
        CAPTURE(gape); CAPTURE(cut); CAPTURE(mirrors);
        BlindFinish f(cut);
        if (!gape) f.opt->mode &= ~BWA_MODE_GAPE;
        f.opt->max_diff = f.slot.max_diff = 6;
        f.add(100, 23 + 3 * mirrors, mirrors, mirrors, 1);
        auto &best = f.result.occ.back();
        best.n_gape = 3; best.n_del = 4;
        best.alignment.re = 144;
        best.alignment.cigar = best.alignment.raw_cigar = four_del;
        ba::aln_meth_occ_t loser = best;
        loser.cost = 23; loser.n_mm = 4; loser.n_mirror = 0;
        loser.n_gape = 0; loser.n_del = 1;
        loser.alignment.re = 141;
        loser.alignment.cigar = loser.alignment.raw_cigar = one_del;
        // occ holds the genomic winner, not the more expensive mirror-free winner.
        if (mirrors) {
            f.result.mirror_rows.push_back(best);
            best = loser;
        } else f.result.mirror_rows.push_back(loser); // its CIGAR sorts first
        f.add(200, 26, 5, 0, 1); // six differences: within B + M, outside the correct ceiling
        auto &competitor = f.result.occ.back();
        competitor.n_del = 1; competitor.alignment.re = 241;
        competitor.alignment.cigar = competitor.alignment.raw_cigar = one_del;
        ba::aln_meth_slot_finish(&f.slot);
        CHECK(f.result.flags == 0);
        CHECK(f.result.blind_best == 23);
        CHECK(f.result.blind_cut == 26);
        CHECK(f.result.blind_ceiling == (cut ? (gape ? 5 : 2) : INT64_MAX));
        CHECK(f.result.blind_c1 == 1);
        CHECK(f.result.blind_c2 == (cut ? 0 : 1));
        CHECK(f.result.blind_rows.empty());
        CHECK(f.result.c1 == 1);
        CHECK(f.result.c2 == (mirrors || !cut ? 1 : 0));
        REQUIRE(f.result.main == 0);
        REQUIRE(f.result.hits.size() == (mirrors || !cut ? 2u : 1u));
        const auto &hit = f.result.hits[0];
        CHECK(hit.pos == 100); CHECK(hit.rid == 0); CHECK(hit.hyp == 1); CHECK(hit.strand == 0);
        CHECK(hit.span == (mirrors ? 41 : 44)); CHECK(hit.cost == 23);
        CHECK(hit.n_mm == (mirrors ? 4 : 0)); CHECK(hit.n_mirror == 0);
        CHECK(hit.n_gapo == 1); CHECK(hit.n_gape == (mirrors ? 0 : 3));
        const std::vector<uint32_t> cigar(ba::aln_meth_hit_cigar(f.result, hit),
                                          ba::aln_meth_hit_cigar(f.result, hit) + hit.n_cig);
        CHECK(cigar == (mirrors ? one_del : four_del));
        const auto selected = ba::aln_meth_blind_view(f.result, hit, f.opt->s_mm);
        CHECK(selected.pos == 100); CHECK(selected.rid == 0);
        CHECK(selected.hyp == 1); CHECK(selected.strand == 0); CHECK(selected.unreached == 0);
        CHECK(selected.span == 44); CHECK(selected.cost == 23); CHECK(selected.n_mm == 0);
        CHECK(selected.n_gapo == 1); CHECK(selected.n_gape == 3);
        CHECK(ba::aln_meth_blind_selected(f.result, hit, f.opt->s_mm, gape));
        if (mirrors || !cut) {
            const auto &other = f.result.hits[1];
            CHECK(other.pos == 200); CHECK(other.rid == 0); CHECK(other.hyp == 1); CHECK(other.strand == 0);
            CHECK(other.span == 41); CHECK(other.cost == 26); CHECK(other.n_mm == 5);
            CHECK(other.n_mirror == 0); CHECK(other.n_gapo == 1); CHECK(other.n_gape == 0);
            const std::vector<uint32_t> other_cigar(ba::aln_meth_hit_cigar(f.result, other),
                                                  ba::aln_meth_hit_cigar(f.result, other) + other.n_cig);
            CHECK(other_cigar == one_del);
            CHECK(ba::aln_meth_blind_selected(f.result, other, f.opt->s_mm, gape) == !cut);
        }
    }
}

TEST_CASE("aln_meth: under the cuts the conversion-blind strata take the mirror-free ceiling")
{
    // Default penalties. G: one gap open (cost 11, one difference); Y: four mismatches (12). Under
    // the cuts stock's ceiling (2) drops Y, and so does collapsed's, which has the same rows: the
    // mirror-free strata are stock's selection on mirror-free costs, so Y is not counted there
    // either. Without the cuts both keep the cost window alone and count Y.
    for (int cut = 0; cut < 2; ++cut) {
        CAPTURE(cut);
        BlindFinish f(cut);
        f.add(100, 11, 0, 0, 1);
        f.add(200, 12, 4, 0, 0);
        bwa_aln::aln_meth_slot_finish(&f.slot);
        CHECK(f.result.c1 == 1);
        CHECK(f.result.c2 == (cut ? 0 : 1));
        CHECK(f.result.blind_best == 11);
        CHECK(f.result.blind_c1 == 1);
        CHECK(f.result.blind_c2 == (cut ? 0 : 1));
        CHECK(f.result.blind_rows.empty());
    }
}

TEST_CASE("aln_meth: under the cuts the conversion-blind strata are collapsed's selection")
{
    // A property test of the conversion-blind cuts: on a seeded synthetic reference, the strata a
    // genomic search builds with the mirror cell freed (blind_best, blind_c1, blind_c2, and the
    // loci: the hits within them plus blind_rows) must be what collapsed scoring, which frees the
    // mirror cell itself, selects (its best, c1, c2 and hits). Each family is a 50-base segment
    // whose read 1 keeps some Cs; its copies carry mirror cells (a T under a kept C), real
    // mismatches and one-base gaps. Planted families: the gapped-best triple (a one-gap best, a
    // mirror-free best with three mismatches and a mirror, a four-mismatch locus only the
    // mirror-free ceiling keeps), the -R case (three best loci at 12, a gapped mirror locus at
    // mirror-free 11, and a locus at 14 past the stop), a copy past the genomic cut that the
    // search reaches after the best, and a -R stop on the mirror-free side alone. Reads whose
    // strata the cuts may have pruned (blind_incomplete, cap 0) are skipped, and counted. Every
    // other read is compared, a collapsed -R stop included: where this search stops at the same
    // boundary the two have resolved the same rows, and where it goes on the strata are taken from
    // the rows resolved at the mirror-free stop (counted apart: mirror-free side alone).
    // The loci compared are the ones the paired-end shadow pairing consumes: the hits it keeps
    // (aln_meth_blind_selected) and blind_rows. conversion-blind must leave the genomic search as
    // --meth-mapq scoring runs it: loci, counts, flags, the main hit, and the search's own work
    // (lookups, flushes, rows scored), including where -m binds.
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"aln_meth_blind_property"};
    // a unique basename: the index is looked up by basename, which the directory does not isolate
    const std::string fa = tmp.unique_file();
    uint32_t st = 20261123;
    const int len = 50;
    auto rnd = [&](int n) { st = st * 1103515245u + 12345u; return (int)((st >> 8) % (uint32_t)n); };
    auto alt = [](char c) { return c == 'G' ? 'A' : 'G'; }; // never T: cannot match a converted C
    auto convert = [](std::string s, const std::set<int> &keep) {
        for (int i = 0; i < (int)s.size(); ++i)
            if (s[i] == 'C' && !keep.count(i)) s[i] = 'T';
        return s;
    };
    // A copy of seg: a T under each position of mirror, a mismatch against the read at each of
    // real (read is seg converted, so the substitute is never T and never C), then one gap at
    // gap_at (del: the copy lacks a base, so the read has an insertion; ins: the copy has one more).
    auto copy_of = [&](std::string seg, const std::set<int> &mirror, const std::set<int> &real, int gap_at, bool del) {
        const std::string read = convert(seg, {});
        for (int p : mirror) seg[p] = 'T';
        for (int p : real) seg[p] = alt(read[p]);
        if (gap_at >= 0) {
            if (del) seg.erase(gap_at, 1);
            else seg.insert(gap_at, 1, alt(seg[gap_at]));
        }
        return seg;
    };
    // A segment with Cs at the positions of meth (the methylated Cs a read can keep).
    auto segment = [&](const std::set<int> &meth) {
        std::string s = aln_test::lcg_dna(st, len);
        for (int p : meth) s[p] = 'C';
        return s;
    };
    // Distinct positions in [lo, hi) outside avoid.
    auto positions = [&](int n, int lo, int hi, const std::set<int> &avoid) {
        std::set<int> out;
        while ((int)out.size() < n) {
            const int p = lo + rnd(hi - lo);
            if (!avoid.count(p)) out.insert(p);
        }
        return out;
    };
    std::vector<std::pair<std::string, std::string>> contigs;
    std::vector<std::string> reads;
    auto family = [&](const std::vector<std::string> &copies) {
        std::string c = aln_test::lcg_dna(st, 80);
        for (const auto &k : copies) c += k + aln_test::lcg_dna(st, 60 + rnd(60));
        contigs.emplace_back("f" + std::to_string(contigs.size()), c);
    };
    {   // the gapped-best triple
        const std::set<int> meth = {12};
        const std::string seg = segment(meth);
        family({copy_of(seg, {}, {}, 25, true), copy_of(seg, meth, positions(3, 0, len, meth), -1, false),
                copy_of(seg, {}, positions(4, 0, len, meth), -1, false)});
        reads.push_back(convert(seg, meth));
    }
    {   // -R: three loci at 12, one at genomic 14 / mirror-free 11, one at 14 past the stop
        const std::set<int> meth = {12};
        const std::string seg = segment(meth);
        std::vector<std::string> copies;
        for (int k = 0; k < 3; ++k) copies.push_back(copy_of(seg, {}, positions(4, 0, len, meth), -1, false));
        copies.push_back(copy_of(seg, meth, {}, 30, true));
        copies.push_back(copy_of(seg, {}, positions(1, 0, len, meth), 30, true));
        family(copies);
        reads.push_back(convert(seg, meth));
    }
    {   // a copy past the genomic cut, reached after the best
        const std::set<int> meth = {20};
        const std::string seg = segment(meth);
        family({seg, copy_of(seg, meth, positions(1, 0, len, meth), -1, false)});
        reads.push_back(convert(seg, meth));
    }
    {   // -R on the mirror-free side alone: one exact copy (0) and two with a T under the kept C
        // (3, mirror-free 0) are three mirror-free best loci, over -R 2, so a mirror-free run stops
        // at its first boundary; this search has one best locus and goes on to a one-mismatch copy
        // (3), which a mirror-free run never reaches: under -R 2 the strata leave it out
        const std::set<int> meth = {25};
        const std::string seg = segment(meth);
        family({seg, copy_of(seg, meth, {}, -1, false), copy_of(seg, meth, {}, -1, false),
                copy_of(seg, {}, positions(1, 0, len, meth), -1, false)});
        reads.push_back(convert(seg, meth));
    }
    for (int f = 0; f < 80; ++f) {
        const std::set<int> meth = positions(1 + rnd(3), 5, len - 5, {});
        const std::string seg = segment(meth);
        std::vector<std::string> copies;
        const int n_copies = 2 + rnd(6);
        for (int k = 0; k < n_copies; ++k) {
            std::set<int> mirror;
            for (int p : meth)
                if (rnd(3) == 0) mirror.insert(p);
            // every random value into a local first: the reference must not depend on the
            // compiler's argument evaluation order
            const int gap = rnd(10);
            const int n_real = rnd(5);
            const std::set<int> real = positions(n_real, 0, len, meth);
            const int gap_at = gap < 3 ? 15 + rnd(20) : -1;
            copies.push_back(copy_of(seg, mirror, real, gap_at, gap == 0));
        }
        family(copies);
        reads.push_back(convert(seg, meth));
        std::set<int> some;
        for (int p : meth)
            if (rnd(2)) some.insert(p);
        reads.push_back(convert(seg, some));
    }
    REQUIRE(aln_test::write_test_fasta(fa, contigs));
    std::vector<std::string> args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &s : args) argv.push_back(&s[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    FMI_search fmi((fa + ".meth").c_str());
    fmi.load_index(false, 1, true, BWAMEM_HUGETLB_OFF, false);
    auto *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    const auto fq = write_fq_in(tmp.path(), "blind-property.fq", reads);
    const int n_reads = (int)reads.size();
    auto *opt = ba::gap_init_opt();
    opt->fnr = -1; opt->max_diff = 5;
    // the planted cases' arithmetic is at the default penalties; the random families also run at
    // M=1, O=3, E=1, where gaps are cheap against mismatches, at M=5, O=3, E=1, where a gap open
    // costs less than a mismatch, and at -e 3 -E 1 (extensions not counted as differences); each
    // also (once per penalty set) with a -m queue limit that binds on some reads
    // contig, hypothesis, strand, position, mirror-free cost, counts, reference span
    // (--ref-span-insert reads it); shadow pairing passes the hypothesis on to mate rescue
    using Key = std::tuple<int, int, int, bwtint_t, int64_t, int, int, int, int>;
    long compared = 0, with_blind_rows = 0, incomplete = 0, se_zero = 0, bound = 0, top2 = 0, top2_mf = 0;
    const int max_entries0 = opt->max_entries, max_gape0 = opt->max_gape, mode0 = opt->mode;
    for (const auto &pen : {std::vector<int>{3, 11, 4, 0}, std::vector<int>{1, 3, 1, 0}, std::vector<int>{5, 3, 1, 0},
                            std::vector<int>{3, 11, 1, 3}})
        for (int max_top2 : {30, 2})
            for (int seed_len : {1024, 20})
            for (int max_entries : {max_entries0, 200}) {
                // the binding -m once per penalty set, to keep the test short
                if (max_entries != max_entries0 && (max_top2 != 30 || seed_len != 1024)) continue;
                CAPTURE(pen[0]); CAPTURE(pen[2]); CAPTURE(pen[3]); CAPTURE(max_top2); CAPTURE(seed_len); CAPTURE(max_entries);
                opt->s_mm = pen[0]; opt->s_gapo = pen[1]; opt->s_gape = pen[2];
                opt->max_gape = pen[3] ? pen[3] : max_gape0;
                opt->mode = pen[3] ? (mode0 & ~BWA_MODE_GAPE) : mode0;
                opt->max_top2 = max_top2; opt->seed_len = seed_len; opt->max_entries = max_entries;
                // 0: genomic, conversion-blind; 1: collapsed; 2: genomic, scoring
                std::vector<ba::aln_meth_read_t> res[3];
                for (int mode = 0; mode < 3; ++mode) {
                    ba::aln_meth_opt_t mo;
                    mo.m.meth_mode = 1;
                    mo.m.meth_scoring = mode == 1 ? MEM_METH_SCORING_COLLAPSED : MEM_METH_SCORING_GENOMIC;
                    mo.m.meth_mapq = mode == 0 ? MEM_METH_MAPQ_CONVERSION_BLIND : MEM_METH_MAPQ_SCORING;
                    ba::aln_meth_opt_finish(&mo);
                    auto *input = ba::bwa_seq_open(fq.c_str());
                    int n = 0;
                    auto *seqs = ba::bwa_read_seq(input, n_reads, &n, BWA_MODE_COMPREAD, 0);
                    REQUIRE(n == n_reads);
                    res[mode].resize(n);
                    ba::aln_dup_state_t dup;
                    ba::aln_meth_search_batch(bwt, &mr, &mo, n, seqs, opt, 1, 1, 0, 1, 1000, &dup, res[mode].data());
                    ba::bwa_free_read_seq(n, seqs);
                    ba::bwa_seq_close(input);
                }
                for (int i = 0; i < n_reads; ++i) {
                    CAPTURE(i);
                    const ba::aln_meth_read_t &g = res[0][i], &c = res[1][i], &s = res[2][i];
                    // conversion-blind changes no genomic result: the same loci, counts and flags
                    // as --meth-mapq scoring
                    using Hit = std::tuple<int, int, int, bwtint_t, int32_t, int, int, int, int, int>;
                    auto hits = [](const ba::aln_meth_read_t &r) {
                        std::vector<Hit> v;
                        for (const auto &h : r.hits)
                            v.emplace_back(h.rid, h.hyp, h.strand, h.pos, h.cost, h.span, h.n_mm, h.n_gapo, h.n_gape, h.n_mirror);
                        return v;
                    };
                    CHECK(hits(g) == hits(s));
                    CHECK(g.c1 == s.c1);
                    CHECK(g.c2 == s.c2);
                    CHECK(g.flags == s.flags);
                    CHECK(g.main == s.main);
                    CHECK(g.n_lookups == s.n_lookups);
                    CHECK(g.n_flushes == s.n_flushes);
                    CHECK(g.n_rescored == s.n_rescored);
                    bound += (s.flags & ba::ALN_METH_BIND_M) != 0;
                    if (g.flags || c.flags) continue;
                    const bool gape = opt->mode & BWA_MODE_GAPE;
                    if (g.blind_incomplete) {
                        // Counted: whether the single-end MAPQ is 0 without that rule too (the
                        // genomic one, more than one best locus; or the cap, the main hit not
                        // alone at the mirror-free best within its ceiling). Not guaranteed: the
                        // main locus's mirror-free row can be a moved row with more differences.
                        ++incomplete;
                        if (g.main >= 0) {
                            REQUIRE((size_t)g.main < g.hits.size());
                            const ba::aln_meth_hit_t &h = g.hits[g.main];
                            const ba::aln_meth_blind_row_t m = ba::aln_meth_blind_view(g, h, opt->s_mm);
                            se_zero += g.c1 > 1 || !ba::aln_meth_blind_selected(g, h, opt->s_mm, gape)
                                || m.cost > g.blind_best || g.blind_c1 > 1;
                        }
                        continue;
                    }
                    // collapsed stopped on -R; this search with it, or (mirror-free side alone) it
                    // went on
                    top2 += c.c1 > max_top2;
                    top2_mf += c.c1 > max_top2 && g.c1 <= max_top2;
                    // the loci the shadow pairing consumes
                    std::set<Key> blind, want;
                    for (const auto &h : g.hits) {
                        if (!ba::aln_meth_blind_selected(g, h, opt->s_mm, gape)) continue;
                        const ba::aln_meth_blind_row_t m = ba::aln_meth_blind_view(g, h, opt->s_mm);
                        blind.emplace(m.rid, m.hyp, m.strand, m.pos, m.cost, m.n_mm, m.n_gapo, m.n_gape, m.span);
                    }
                    for (const auto &b : g.blind_rows) {
                        CHECK(blind.count(Key{b.rid, b.hyp, b.strand, b.pos, b.cost, b.n_mm, b.n_gapo, b.n_gape, b.span}) == 0);
                        blind.emplace(b.rid, b.hyp, b.strand, b.pos, b.cost, b.n_mm, b.n_gapo, b.n_gape, b.span);
                    }
                    int64_t c_best = INT64_MAX;
                    for (const auto &h : c.hits) {
                        want.emplace(h.rid, h.hyp, h.strand, h.pos, h.cost, h.n_mm, h.n_gapo, h.n_gape, h.span);
                        c_best = std::min(c_best, (int64_t)h.cost);
                    }
                    CHECK(g.blind_best == c_best);
                    CHECK(g.blind_c1 == c.c1);
                    CHECK(g.blind_c2 == c.c2);
                    CHECK(blind == want);
                    ++compared;
                    with_blind_rows += !g.blind_rows.empty();
                }
                for (auto &v : res) v.clear();
            }
    // the test compares most reads, some of them through rows only the mirror-free strata keep,
    // and -m binds on some
    CHECK(compared > 24 * 100);
    CHECK(with_blind_rows > 0);
    CHECK(bound > 0);
    CHECK(incomplete > 0); // the need test runs end to end
    CHECK(top2_mf > 0);    // and the strata kept at a mirror-free -R stop
    MESSAGE("compared " << compared << " (collapsed stopped on -R: " << top2 << ", mirror-free side alone: "
            << top2_mf << "), incomplete " << incomplete
            << " (single-end MAPQ 0 regardless: " << se_zero << "), -m bound " << bound);
    free(opt);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: the flush that binds the lookup budget resolves only a few more rows")
{
    namespace ba = bwa_aln;
    const std::string fq = write_fq("bind.fq", {conv(ref().c1.substr(500,50),'C','T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n=0;ba::bwa_seq_t *reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);
    REQUIRE(n==1);REQUIRE(reads!=nullptr);
    const std::string prefix=ref().fa+".meth";
    FMI_search fmi(prefix.c_str());fmi.load_index(false,1);
    ba::bwt_t *bwt=ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    // The budget's binding flush is the search's without stock cuts (its slot has no job options),
    // so each slot_start below turns the stock cuts off.
    ba::gap_opt_t *opt=ba::gap_init_opt();
    ba::aln_meth_opt_t mo;
    ba::aln_meth_group_t group;group.bwt=bwt;group.ref=&mr;group.mo=&mo;group.opt=opt;
    group.n_slots=1;group.slot.resize(1);
    ba::gap_slot_core_t core={};group.cores=&core;
    auto &slot=group.slot[0];slot.grp=&group;slot.job=&core.job;
    ba::aln_meth_read_t result;
    const ba::gap_entry_t exact={};
    // Each flush holds the intervals [k, k + width) of its widths, consecutive over the SA rows;
    // the rows' windows are whatever they are (the lookup count does not depend on them).
    REQUIRE(bwt->seq_len>4000);
    auto run=[&](int budget,const std::vector<std::vector<int>> &flushes) {
        mo.p_best=budget;mo.p_second=0;ba::aln_meth_opt_finish(&mo);
        mo.cert_budget=1; // a read without certificates ignores --meth-cert-budget
        ba::aln_meth_slot_start(&slot,reads,&result,0,3,0);no_cuts(slot);
        REQUIRE(!slot.cert);
        std::vector<long> lookups;bwtint_t k=0;
        for (const auto &widths : flushes) {
            for (int w : widths) { ba::aln_meth_hit(&slot,&exact,k,k+w-1); k+=w; }
            core.state=ba::GAP_SLOT_PARKED;ba::aln_meth_flush_parked(&group);
            lookups.push_back(result.n_lookups);
        }
        return lookups;
    };
    SUBCASE("flushes within the budget resolve every row") {
        CHECK(run(1000,{{100,200},{300}})==std::vector<long>{300,600});
        CHECK(result.flags==0);
    }
    SUBCASE("a flush that fills the budget exactly does not bind it") {
        CHECK(run(1000,{{400},{600}})==std::vector<long>{400,1000});
        CHECK(result.flags==0);
    }
    SUBCASE("the binding flush resolves ALN_METH_BIND_ROWS more rows and marks the read") {
        CHECK(run(1000,{{100},{50,2000,10}})==std::vector<long>{100,100+ba::ALN_METH_BIND_ROWS});
        CHECK((result.flags&ba::ALN_METH_BIND_BEST)!=0);
    }
    SUBCASE("the binding rows are spread over the pending intervals in order") {
        // The windows of the rows that were looked up, and the rows that were a wrong copy:
        // together they tell which SA rows the flush resolved. An ungapped row's window key is kept
        // only under --known-snvs (resolve_located), so give the reference an empty site set.
        ba::ks_sites_t no_sites;
        no_sites.by_contig.assign(mr.bns->n_seqs,{});
        struct restore_t { ba::aln_meth_ref_t &r; ~restore_t() { r.known_snvs=nullptr; } } restore{mr};
        mr.known_snvs=&no_sites;
        using seen_t=std::pair<decltype(slot.windows.key),long>;
        // as sets: a flush may resolve a batch's rows in any order
        auto same=[](const seen_t &a,const seen_t &b) {
            return a.second==b.second && a.first.size()==b.first.size() &&
                   std::is_permutation(a.first.begin(),a.first.end(),b.first.begin());
        };
        auto rows_of=[&](int budget,const std::vector<std::pair<bwtint_t,int>> &intervals) {
            mo.p_best=budget;mo.p_second=0;ba::aln_meth_opt_finish(&mo);
            ba::aln_meth_slot_start(&slot,reads,&result,0,3,0);
            for (const auto &iv : intervals) ba::aln_meth_hit(&slot,&exact,iv.first,iv.first+iv.second-1);
            core.state=ba::GAP_SLOT_PARKED;ba::aln_meth_flush_parked(&group);
            return seen_t{slot.windows.key,result.n_wrong_copy};
        };
        // The oracles resolve their rows in full, within the budget: the first 40 rows plus 24
        // of the second interval (discovery order), and the third interval plus 24 of the second
        // (the reverse).
        const seen_t in_order=rows_of(1000,{{0,40},{40,24}}), reversed=rows_of(1000,{{80,40},{40,24}});
        REQUIRE(!same(in_order,reversed)); // the windows tell the two orders apart
        CHECK(run(100,{{40,40,40}})==std::vector<long>{ba::ALN_METH_BIND_ROWS});
        CHECK((result.flags&ba::ALN_METH_BIND_BEST)!=0);
        CHECK(same(seen_t{slot.windows.key,result.n_wrong_copy},in_order));
    }
    SUBCASE("an interval two paths reach counts once toward the budget") {
        // A one-base insertion's path (gap word: S index 25, length 1) to the same interval as the
        // exact one: its rows reuse the first path's SA rows, so 100 new rows fit the 150 left.
        mo.p_best=1000;mo.p_second=0;ba::aln_meth_opt_finish(&mo);
        ba::aln_meth_slot_start(&slot,reads,&result,0,3,0);
        ba::aln_meth_hit(&slot,&exact,0,849);
        core.state=ba::GAP_SLOT_PARKED;ba::aln_meth_flush_parked(&group);
        REQUIRE(result.n_lookups==850);
        ba::gap_entry_t ins={};ins.n_gapo=1;ins.n_ins=1;ins.last_diff_pos=25|(1u<<16);
        ba::aln_meth_hit(&slot,&exact,850,949);ba::aln_meth_hit(&slot,&ins,850,949);
        core.state=ba::GAP_SLOT_PARKED;ba::aln_meth_flush_parked(&group);
        CHECK(result.n_lookups==950);
        CHECK(result.flags==0);
    }
    SUBCASE("the binding flush never resolves past the budget") {
        CHECK(run(1000,{{980},{30}})==std::vector<long>{980,1000});
        CHECK((result.flags&ba::ALN_METH_BIND_BEST)!=0);
    }
    SUBCASE("a binding first flush") {
        CHECK(run(1000,{{1001}})==std::vector<long>{ba::ALN_METH_BIND_ROWS});
        CHECK((result.flags&ba::ALN_METH_BIND_BEST)!=0);
    }
    ba::aln_meth_slot_finish(&slot);
    ba::bwa_free_read_seq(n,reads);ba::bwa_seq_close(input);
    ba::aln_meth_ref_free(&mr);ba::bwt_destroy(bwt);free(opt);
}

TEST_CASE("aln_meth: window cache scores spans once and caps cannot claim unique strata")
{
    namespace ba = bwa_aln;
    const std::string fq = write_fq("cache.fq", {conv(ref().c1.substr(500,50),'C','T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n=0;ba::bwa_seq_t *reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);
    REQUIRE(n==1);REQUIRE(reads!=nullptr);
    const std::string prefix=ref().fa+".meth";
    FMI_search fmi(prefix.c_str());fmi.load_index(false,1);
    ba::bwt_t *bwt=ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    // The flushes here are the search's without stock cuts (the slot has no job options), so each
    // slot_start below turns the stock cuts off.
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    ba::gap_opt_t *opt=ba::gap_init_opt();
    ba::aln_meth_group_t group;group.bwt=bwt;group.ref=&mr;group.mo=&mo;group.opt=opt;
    group.n_slots=1;group.slot.resize(1);
    ba::gap_slot_core_t core={};group.cores=&core;
    auto &slot=group.slot[0];slot.grp=&group;slot.job=&core.job;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_start(&slot,reads,&result,0,3,1);no_cuts(slot);
    int strand=0; bwtint_t row=(bwtint_t)-1;
    // Find a row for the forward C->T copy at c1 offset 500; independent of search hit order.
    for(bwtint_t k=0;k<=bwt->seq_len;++k) {
        auto pos=ba::bwa_pos_from_sa(mr.conv_bns,ba::bwt_sa(bwt,k),50,&strand);
        if(pos!=(bwtint_t)-1 && strand==0 && bns_pos2rid(mr.conv_bns,pos)==1 &&
           pos==(bwtint_t)(mr.conv_bns->anns[1].offset+500)){row=k;break;}
    }
    REQUIRE(row!=(bwtint_t)-1);
    // A path with a deletion before the read's first base (strand 0: the window's first base), as
    // its gap event records it (ALN_METH_GAP: the complemented read's last index, 49).
    ba::gap_entry_t exact={},longer={};longer.n_del=1;longer.n_gapo=1;longer.last_diff_pos=(int)ALN_METH_GAP(49,1,1);
    for(int duplicate=0;duplicate<601;++duplicate) ba::aln_meth_hit(&slot,&exact,row,row);
    ba::aln_meth_hit(&slot,&longer,row,row);
    REQUIRE(slot.pend.size()==2);
    core.state=ba::GAP_SLOT_PARKED;ba::aln_meth_flush_parked(&group);
    // Only the gapped row's window key is kept: an ungapped row's window cannot repeat (resolve_located).
    CHECK(result.n_rescored==2);CHECK(slot.windows.size()==1);
    // The two spans have the same normalized start; their minimum-cost alignment wins.
    REQUIRE(result.occ.size()==1);
    CHECK(result.occ[0].pos==500);CHECK(result.occ[0].strand==0); // the row's own locus
    CHECK(result.occ[0].cost==0);
    CHECK(result.occ[0].n_mm==0);
    CHECK(result.occ[0].n_gapo==0);
    CHECK(result.occ[0].n_gape==0);
    CHECK(result.occ[0].n_conv==(int)std::count(ref().c1.begin()+500,ref().c1.begin()+550,'C'));
    ba::aln_meth_hit(&slot,&exact,row,row); // repeated interval across flushes
    CHECK(slot.pend.empty());
    ba::aln_meth_slot_finish(&slot);
    REQUIRE(result.hits.size()==1);CHECK(result.c1==1);
    // A terminal deletion is charged on the raw CIGAR even though display removes it.
    for (int penalty : {0, 11, INT_MAX}) {
        opt->s_gapo=penalty;
        ba::aln_meth_slot_start(&slot,reads,&result,3,3,1);no_cuts(slot);
        ba::aln_meth_hit(&slot,&longer,row,row);
        core.state=ba::GAP_SLOT_PARKED;ba::aln_meth_flush_parked(&group);
        REQUIRE(result.occ.size()==1);
        CHECK(result.occ[0].n_mm==0);
        CHECK(result.occ[0].n_gapo==1);
        CHECK(result.occ[0].n_gape==0);
        CHECK(result.occ[0].n_del==1);
        CHECK(result.occ[0].cost==penalty);
        CHECK(((result.occ[0].alignment.raw_cigar.front()&15)==2 ||
               (result.occ[0].alignment.raw_cigar.back()&15)==2));
        CHECK(result.occ[0].alignment.cigar.size()==1);
        CHECK(result.occ[0].alignment.cigar[0]==(50u<<4));
    }
    opt->s_gapo=11;
    // Metadata, not the independently random-filled original/converted PACs, owns ambiguity.
    const int old_holes=mr.bns->n_holes;
    bntamb1_t *old_ambs=mr.bns->ambs;
    bntamb1_t ambiguous={}; ambiguous.offset=mr.bns->anns[0].offset+520; ambiguous.len=1;
    mr.bns->n_holes=1; mr.bns->ambs=&ambiguous;
    for (int context : {METH_CTX_ALL, METH_CTX_CPG}) {
        mo.m.meth_context=context; ba::aln_meth_opt_finish(&mo);
        // The read is converted at every C, so under cpg its non-CpG conversions are strict
        // mismatches, more than -n 3 allows: a limit of its length keeps the window to inspect.
        ba::aln_meth_slot_start(&slot,reads,&result,0,50,1);no_cuts(slot);
        ba::aln_meth_hit(&slot,&exact,row,row); core.state=ba::GAP_SLOT_PARKED;
        ba::aln_meth_flush_parked(&group);
        REQUIRE(result.occ.size()==1);
        int expected_mm=1;
        if (context==METH_CTX_CPG)
            for (int k=0;k<50;++k)
                if (k!=20 && ref().c1[500+k]=='C' &&
                    (ref().c1[501+k]!='G' || k==19)) ++expected_mm;
        CHECK(result.occ[0].n_mm==expected_mm);
        CHECK(result.occ[0].cost==expected_mm*opt->s_mm);
    }
    mo.m.meth_context=METH_CTX_ALL; ba::aln_meth_opt_finish(&mo);
    mr.bns->n_holes=old_holes; mr.bns->ambs=old_ambs;
    mo.p_best=0;mo.p_second=0;
    ba::aln_meth_slot_start(&slot,reads,&result,1,3,1);no_cuts(slot);
    ba::aln_meth_hit(&slot,&exact,row,row);core.state=ba::GAP_SLOT_PARKED;
    ba::aln_meth_flush_parked(&group);ba::aln_meth_slot_finish(&slot);
    CHECK(result.flags!=0);CHECK(result.main==-1);CHECK(result.c1==0);
    mo.p_best=1;mo.p_second=0;
    // An interval reached again along a path with other gaps reuses its SA rows: no lookup, so it
    // cannot bind the budget.
    ba::aln_meth_slot_start(&slot,reads,&result,2,3,1);no_cuts(slot);
    ba::aln_meth_hit(&slot,&longer,row,row);
    ba::aln_meth_hit(&slot,&exact,row,row);
    core.state=ba::GAP_SLOT_PARKED;
    ba::aln_meth_flush_parked(&group);
    CHECK(result.n_lookups==1);CHECK(result.flags==0);
    REQUIRE(result.occ.size()==1);CHECK(result.occ[0].cost==0);
    ba::aln_meth_slot_finish(&slot);
    ba::aln_meth_slot_start(&slot,reads,&result,2,3,1);no_cuts(slot);
    ba::aln_meth_hit(&slot,&longer,row,row); // the costlier path evaluated first
    ba::aln_meth_hit(&slot,&exact,row+1,row+1); // another interval hidden behind the cap
    core.state=ba::GAP_SLOT_PARKED;
    ba::aln_meth_flush_parked(&group);
    REQUIRE(result.occ.size()==1);CHECK(result.occ[0].cost==opt->s_gapo); // the gapped path's row
    ba::aln_meth_slot_finish(&slot);
    REQUIRE(result.main>=0);CHECK(result.flags!=0);CHECK(result.n_rescored==1);
    ba::bwase_initialize(); // standalone caller, before any finish workers
    mr.bns->n_holes=1; mr.bns->ambs=&ambiguous;
    ba::aln_meth_finish_se(&mr,&mo,opt,3,1,reads,&result);
    CHECK((int)reads[0].nm==1);
    CHECK(std::string(reads[0].md).find('N')!=std::string::npos);
    CHECK((int)reads[0].type==BWA_TYPE_REPEAT);CHECK((int)reads[0].mapQ==0);
    CHECK((int)reads[0].c1==0);CHECK((int)reads[0].c2==0);CHECK(reads[0].n_multi==0);
    kstring_t text={0,0,nullptr};
    ba::aln_meth_print_sam1(&text,&mr,&mo,reads,&result,1,nullptr,BWA_MODE_COMPREAD,30);
    std::string record(text.s,text.l);free(text.s);
    CHECK(record.find("X0:i:")==std::string::npos);
    CHECK(record.find("X1:i:")==std::string::npos);
    CHECK(record.find("XA:Z:")==std::string::npos);
    mr.bns->n_holes=old_holes; mr.bns->ambs=old_ambs;
    ba::aln_meth_ref_free(&mr);ba::bwt_destroy(bwt);free(opt);
    ba::bwa_free_read_seq(n,reads);CHECK(ba::bwa_seq_close(input)==0);
}

TEST_CASE("aln_meth: an ALT-window candidate's path counts its seed gaps toward -k")
{
    // A 51-base read: c1[500, 550) with one extra base inserted near one end or the other. The
    // candidate gives that insertion as its path. Under -k 0 a seeded read drops the row whose
    // insertion is in the seed and keeps the other; an unseeded read keeps both.
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    opt->max_seed_diff = 0;
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;
    group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::gap_slot_core_t core = {};
    ba::bwt_width_t seed_width = {};
    const int64_t rb = mr.bns->anns[0].offset + 500;
    const std::string window = ref().c1.substr(500, 50);
    for (bool seeded : {false, true}) {
        long dropped = 0;
        for (int at : {3, 47}) {
            CAPTURE(seeded); CAPTURE(at);
            std::string read = window.substr(0, at) + "A" + window.substr(at);
            const std::string fq = write_fq("seed-gap.fq", {conv(read, 'C', 'T')});
            ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
            int n = 0;
            ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
            REQUIRE(n == 1);
            ba::aln_meth_slot_t slot;
            slot.grp = &group;
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 0);
            slot.job = &core.job;
            core.job.seed_width = seeded ? &seed_width : nullptr;
            core.job.c.seed_off = (int)reads->len - 32;
            ba::aln_meth_extra_t extra;
            extra.rows = {{0, 0, 1, rb, rb + 50, {(uint32_t)at << 4, 1u << 4 | 1, (uint32_t)(50 - at) << 4}}};
            slot.extra = &extra;
            ba::aln_meth_score_extras(&slot);
            // only the seeded read's insertion at 3, in its seed (the read's first 32 bases), is
            // dropped; the one at 47 is kept, at its locus
            const bool drop = seeded && at == 3;
            CHECK(result.n_over_seed == (drop ? 1 : 0));
            REQUIRE(result.occ.size() == (drop ? 0u : 1u));
            if (!drop) {
                CHECK(result.occ[0].alignment.rb == rb);
                CHECK(result.occ[0].n_gapo == 1);
            }
            dropped += result.n_over_seed;
            slot.extra = nullptr;
            slot.job = nullptr;
            ba::bwa_free_read_seq(n, reads);
            CHECK(ba::bwa_seq_close(input) == 0);
        }
        CHECK(dropped == (seeded ? 1 : 0));
    }
    free(opt);
    ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: an ALT-window candidate realigned without a path counts its seed mismatches toward -k")
{
    // A 50-base read: c1[500, 550) with one transversion (never a conversion) near one end or the
    // other, or c1[500, 551) with one base deleted there (a 51-base window). The candidate has no
    // path (no CIGAR), so the window DP realigns it. Under -k 0 a seeded read drops the alignment
    // whose difference is in the seed and keeps the other; an unseeded read keeps both, as does
    // any read under -k 1.
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;
    group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::gap_slot_core_t core = {};
    ba::bwt_width_t seed_width = {};
    const int64_t rb = mr.bns->anns[0].offset + 500;
    auto transversion = [](char b) { return b == 'A' ? 'C' : b == 'C' ? 'A' : b == 'G' ? 'T' : 'G'; };
    for (bool gap : {false, true}) for (int k : {0, 1}) for (bool seeded : {false, true}) {
        opt->max_seed_diff = k;
        const int span = gap ? 51 : 50;
        const std::string window = ref().c1.substr(500, span);
        long dropped = 0;
        for (int at : {3, 46}) {
            CAPTURE(gap); CAPTURE(k); CAPTURE(seeded); CAPTURE(at);
            std::string read = window;
            if (gap) read.erase(at, 1);
            else read[at] = transversion(read[at]);
            const std::string fq = write_fq("seed-dp.fq", {conv(read, 'C', 'T')});
            ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
            int n = 0;
            ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
            REQUIRE(n == 1);
            ba::aln_meth_slot_t slot;
            slot.grp = &group;
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 0);
            slot.job = &core.job;
            core.job.seed_width = seeded ? &seed_width : nullptr;
            core.job.c.seed_off = (int)reads->len - 32;
            ba::aln_meth_extra_t extra;
            extra.rows = {{0, 0, 1, rb, rb + span, {}}}; // no path: realigned by the window DP
            slot.extra = &extra;
            ba::aln_meth_score_extras(&slot);
            CHECK(result.n_over_seed + (long)result.occ.size() == 1);
            for (const auto &o : result.occ) {
                CHECK(o.alignment.rb == rb); CHECK(o.alignment.re == rb + span);
                CHECK(o.n_mm == (gap ? 0 : 1)); CHECK(o.n_gapo == (gap ? 1 : 0)); CHECK(o.n_del == (gap ? 1 : 0));
            }
            // stock aln's seed is the read's first -l (32) bases: only the difference at 3 is in it
            if (result.n_over_seed) CHECK(at == 3);
            dropped += result.n_over_seed;
            slot.extra = nullptr;
            slot.job = nullptr;
            ba::bwa_free_read_seq(n, reads);
            CHECK(ba::bwa_seq_close(input) == 0);
        }
        CHECK(dropped == (seeded && k == 0 ? 1 : 0));
    }
    free(opt);
    ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: pathless ALT-window seed mirrors obey mirror-free -k"
          * doctest::test_suite("unit/aln_meth"))
{
    // Feed the same 50M candidate with and without its recovered path. A single mirror mismatch
    // costs one strict seed difference but none mirror-free; a transversion is never freed.
    // Hand-counted expectations, not just path/DP equality, pin both filters and the retained row.
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    opt->max_seed_diff = 0;
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1;
    mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;
    group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::gap_slot_core_t core = {};
    ba::bwt_width_t seed_width = {};
    int start = 500;
    std::string window;
    for (; start + 50 <= (int)ref().c1.size(); ++start) {
        window = ref().c1.substr(start, 50);
        if (window.find('A', 2) < 13 && window.find('A', 38) < 48 &&
            window.find('T', 2) < 13 && window.find('T', 38) < 48) break;
    }
    REQUIRE(start + 50 <= (int)ref().c1.size());
    const int64_t rb = mr.bns->anns[0].offset + start;
    const std::vector<uint32_t> path = {50u << 4};
    for (int hyp : {0, 1}) for (int strand : {0, 1}) for (bool seeded : {false, true})
        for (bool inside : {false, true}) for (bool mirror : {false, true}) {
            const char target = hyp ? 'T' : 'A';
            const bool late = inside == (strand != 0);
            const int at = (int)window.find(target, late ? 38 : 2);
            REQUIRE(at >= (late ? 38 : 2));
            REQUIRE(at < (late ? 48 : 13));
            std::string query = window;
            query[at] = mirror ? (hyp ? 'C' : 'G') : (hyp ? 'A' : 'C');
            const std::string fq = write_fq("seed-mirror-dp.fq", {strand ? aln_test::revcomp(query) : query});
            ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
            REQUIRE(input != nullptr);
            int n = 0;
            ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
            REQUIRE(n == 1);
            group.read_no = hyp ^ strand; // only the read end's compatible hypothesis is scored
            for (bool recovered : {false, true}) {
                CAPTURE(hyp); CAPTURE(strand); CAPTURE(seeded); CAPTURE(inside); CAPTURE(mirror); CAPTURE(recovered);
                ba::aln_meth_slot_t slot;
                slot.grp = &group;
                ba::aln_meth_read_t result;
                ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 0);
                slot.job = &core.job;
                core.job.seed_width = seeded ? &seed_width : nullptr;
                core.job.c.seed_off = (int)reads->len - 32;
                ba::aln_meth_extra_t extra;
                extra.rows = {{0, strand, hyp, rb, rb + 50, recovered ? path : std::vector<uint32_t>{}}};
                slot.extra = &extra;
                ba::aln_meth_score_extras(&slot);
                const bool strict_drop = seeded && inside;
                CHECK(result.flags == 0);
                CHECK(result.blind_partial == 0);
                CHECK(result.n_over_diff == 0);
                CHECK(result.n_over_seed == (strict_drop ? 1 : 0));
                CHECK(result.occ.size() == (strict_drop ? 0u : 1u));
                CHECK(result.mirror_rows.size() == (mirror ? 1u : 0u));
                auto check_row = [&](const ba::aln_meth_occ_t &o) {
                    CHECK(o.rid == 0); CHECK(o.hyp == hyp); CHECK(o.strand == strand);
                    CHECK(o.pos == (bwtint_t)rb);
                    CHECK(o.alignment.rb == rb); CHECK(o.alignment.re == rb + 50);
                    CHECK(o.alignment.raw_cigar == path); CHECK(o.alignment.cigar == path);
                    CHECK(o.cost == opt->s_mm); CHECK(o.n_mm == 1); CHECK(o.n_mirror == (mirror ? 1 : 0));
                    CHECK(o.n_conv == 0); CHECK(o.n_gapo == 0); CHECK(o.n_gape == 0);
                    CHECK(o.n_ins == 0); CHECK(o.n_del == 0);
                    CHECK(o.ks_site == -1); CHECK(o.alt == 0);
                };
                for (const auto &o : result.occ) check_row(o);
                for (const auto &o : result.mirror_rows) check_row(o);
                slot.extra = nullptr;
                slot.job = nullptr;
            }
            ba::bwa_free_read_seq(n, reads);
            CHECK(ba::bwa_seq_close(input) == 0);
        }
    // A mirror outside the seed cannot cancel an ordinary mismatch inside it. Whole-read mirror
    // counts would pass all single-mismatch cases above but admit this ineligible seeded row.
    for (int hyp : {0, 1}) for (int strand : {0, 1}) for (bool seeded : {false, true}) {
        const char target = hyp ? 'T' : 'A';
        const int seed_at = (int)window.find(target, strand ? 38 : 2);
        const int mirror_at = (int)window.find(target, strand ? 2 : 38);
        REQUIRE(seed_at >= 0); REQUIRE(mirror_at >= 0); REQUIRE(seed_at != mirror_at);
        std::string query = window;
        query[seed_at] = hyp ? 'A' : 'C';
        query[mirror_at] = hyp ? 'C' : 'G';
        const std::string fq = write_fq("seed-mirror-mixed.fq", {strand ? aln_test::revcomp(query) : query});
        auto *input = ba::bwa_seq_open(fq.c_str()); REQUIRE(input != nullptr);
        int n = 0;
        auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0); REQUIRE(n == 1);
        group.read_no = hyp ^ strand;
        for (bool recovered : {false, true}) {
            CAPTURE(hyp); CAPTURE(strand); CAPTURE(seeded); CAPTURE(recovered);
            ba::aln_meth_slot_t slot; slot.grp = &group;
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 0);
            slot.job = &core.job;
            core.job.seed_width = seeded ? &seed_width : nullptr;
            core.job.c.seed_off = (int)reads->len - 32;
            ba::aln_meth_extra_t extra;
            extra.rows = {{0, strand, hyp, rb, rb + 50, recovered ? path : std::vector<uint32_t>{}}};
            slot.extra = &extra;
            ba::aln_meth_score_extras(&slot);
            CHECK(result.flags == 0); CHECK(result.blind_partial == 0);
            CHECK(result.n_over_seed == (seeded ? 1 : 0));
            CHECK(result.occ.size() == (seeded ? 0u : 1u));
            CHECK(result.mirror_rows.size() == (seeded ? 0u : 1u));
            for (const auto *rows : {&result.occ, &result.mirror_rows}) for (const auto &o : *rows) {
                CHECK(o.rid == 0); CHECK(o.hyp == hyp); CHECK(o.strand == strand);
                CHECK(o.pos == (bwtint_t)rb); CHECK(o.alignment.rb == rb); CHECK(o.alignment.re == rb + 50);
                CHECK(o.alignment.raw_cigar == path); CHECK(o.alignment.cigar == path);
                CHECK(o.cost == 2 * opt->s_mm); CHECK(o.n_mm == 2); CHECK(o.n_mirror == 1);
                CHECK(o.n_conv == 0); CHECK(o.n_gapo == 0); CHECK(o.n_gape == 0);
                CHECK(o.n_ins == 0); CHECK(o.n_del == 0); CHECK(o.ks_site == -1); CHECK(o.alt == 0);
            }
            slot.extra = nullptr; slot.job = nullptr;
        }
        ba::bwa_free_read_seq(n, reads);
        CHECK(ba::bwa_seq_close(input) == 0);
    }
    free(opt);
    ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: stopped searches still score known-SNV extra windows unless CIGAR-capped"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba = bwa_aln;
    const std::string fq = write_fq("stopped-extra.fq", {conv(ref().c1.substr(500, 50), 'C', 'T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 1);
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;
    group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::aln_meth_slot_t slot;
    slot.grp = &group;
    const int64_t rb = mr.bns->anns[0].offset + 500;
    // One known SNV inside the window, so it is scored as the reference and as that site's ALT.
    const int ref_code = (int)std::string("ACGT").find(ref().c1[520]);
    REQUIRE(ref_code >= 0);
    ba::ks_sites_t sites;
    sites.by_contig.assign(mr.bns->n_seqs, {});
    sites.by_contig[0] = {{520, (uint8_t)ref_code, (uint8_t)((ref_code + 1) & 3)}};
    sites.n_sites = 1;
    mr.known_snvs = &sites;
    for (bool path : {false, true}) for (int flags : std::vector<int>{0, ba::ALN_METH_BIND_BEST,
        ba::ALN_METH_BIND_CIGAR, ba::ALN_METH_BIND_CIGAR | ba::ALN_METH_BIND_BEST}) {
        CAPTURE(path); CAPTURE(flags);
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 1);
        ba::aln_meth_extra_t extra;
        extra.rows = {{0, 0, 1, rb, rb + 50, {}}};
        if (path) extra.rows[0].cig = {50u << 4};
        slot.extra = &extra;
        slot.stop = 1; // lookup budget, certificate or search-cut stop is not a CIGAR cap
        result.flags = flags;
        ba::aln_meth_slot_finish(&slot);
        const bool capped = flags & ba::ALN_METH_BIND_CIGAR;
        CHECK(result.flags == flags);
        CHECK(result.n_rescored == (capped ? 0 : 2)); // the reference and the site allele must still be considered
        if (capped) {
            CHECK(result.main == -1);
            CHECK(result.hits.empty());
        } else {
            REQUIRE(result.main >= 0);
            CHECK(result.hits[result.main].pos == (bwtint_t)rb);
            CHECK(result.hits[result.main].cost == 0);
        }
        slot.extra = nullptr;
    }
    { // A read carrying the site's ALT: the site allele's row is cheaper than the reference's (one
      // mismatch there), so the hit credits it, which only scoring that allele can do.
        std::string alt_read = ref().c1.substr(500, 50);
        alt_read[20] = "ACGT"[(ref_code + 1) & 3];
        const std::string alt_fq = write_fq("stopped-extra-alt.fq", {conv(alt_read, 'C', 'T')});
        ba::bwa_seqio_t *alt_input = ba::bwa_seq_open(alt_fq.c_str());
        REQUIRE(alt_input != nullptr);
        int n_alt = 0;
        ba::bwa_seq_t *alt_reads = ba::bwa_read_seq(alt_input, 1, &n_alt, BWA_MODE_COMPREAD, 0);
        REQUIRE(n_alt == 1);
        for (bool path : {false, true}) {
            CAPTURE(path);
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_start(&slot, alt_reads, &result, 0, 3, 1);
            ba::aln_meth_extra_t extra;
            extra.rows = {{0, 0, 1, rb, rb + 50, {}}};
            if (path) extra.rows[0].cig = {50u << 4};
            slot.extra = &extra;
            slot.stop = 1;
            ba::aln_meth_slot_finish(&slot);
            CHECK(result.n_rescored == 2);
            REQUIRE(result.main >= 0);
            const auto &h = result.hits[result.main];
            CHECK(h.pos == (bwtint_t)rb);
            CHECK(h.alt == 1); // the window's first (only) site allele
            CHECK(h.cost == 0);
            CHECK(h.n_mm == 0);
            REQUIRE(h.n_cig == 1);
            CHECK(ba::aln_meth_hit_cigar(result, h)[0] == (50u << 4));
            slot.extra = nullptr;
        }
        ba::bwa_free_read_seq(n_alt, alt_reads);
        CHECK(ba::bwa_seq_close(alt_input) == 0);
    }
    free(opt);
    mr.known_snvs = nullptr;
    ba::aln_meth_ref_free(&mr);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: past the mirror table's CIGAR budget the conversion-blind cap is 0")
{
    // The read is c1[500, 550) converted, with a C kept over one of its Ts (a mirror mismatch):
    // genomically one mismatch at a unique locus, MAPQ 37. The mirror table keeps that row with
    // its CIGARs (8 bytes: one raw and one display operation) under a 64 MiB budget of its own.
    // Seeding the table's counter rather than allocating 64 MiB: with room for the row the cap
    // leaves 37; without it the mirror-free strata are unknown, so the cap is 0, and the genomic
    // result is unchanged.
    namespace ba = bwa_aln;
    const std::string seg = ref().c1.substr(500, 50);
    std::string read = conv(seg, 'C', 'T');
    int at = -1;
    for (int i = 10; i < 40 && at < 0; ++i)
        if (seg[i] == 'T') at = i;
    REQUIRE(at >= 0);
    read[at] = 'C';
    const std::string fq = write_fq("mirror-budget.fq", {read});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(reads != nullptr);
    REQUIRE(n == 1);
    const std::string prefix = ref().fa + ".meth";
    FMI_search fmi(prefix.c_str());
    fmi.load_index(false, 1);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1;
    mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND;
    ba::aln_meth_opt_finish(&mo);
    ba::gap_opt_t *opt = ba::gap_init_opt();
    ba::aln_meth_group_t group;
    group.bwt = bwt; group.ref = &mr; group.mo = &mo; group.opt = opt;
    group.n_slots = 1; group.slot.resize(1);
    ba::gap_slot_core_t core = {};
    group.cores = &core;
    auto &slot = group.slot[0];
    slot.grp = &group; slot.job = &core.job;
    bwtint_t row = (bwtint_t)-1;
    for (bwtint_t k = 0; k <= bwt->seq_len; ++k) {
        int strand = 0;
        const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, ba::bwt_sa(bwt, k), 50, &strand);
        if (pos != (bwtint_t)-1 && strand == 0 && bns_pos2rid(mr.conv_bns, pos) == 1 &&
            pos == (bwtint_t)(mr.conv_bns->anns[1].offset + 500)) { row = k; break; }
    }
    REQUIRE(row < bwt->seq_len);
    uint64_t remaining = 8;
    SUBCASE("room for the row") { remaining = 8; }
    SUBCASE("one byte short") { remaining = 7; }
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 0);
    slot.mirror_bytes = (64ULL << 20) - remaining;
    ba::gap_entry_t exact = {};
    ba::aln_meth_hit(&slot, &exact, row, row);
    core.state = ba::GAP_SLOT_PARKED;
    ba::aln_meth_flush_parked(&group);
    ba::aln_meth_slot_finish(&slot);
    const bool over = remaining < 8;
    CHECK(result.blind_partial == (over ? 1 : 0));
    CHECK(result.mirror_rows.empty()); // released at the finish either way
    REQUIRE(result.main >= 0);
    CHECK(result.flags == 0); // the genomic result does not see the table's budget
    REQUIRE(result.hits.size() == 1);
    CHECK(result.hits[0].pos == 500);
    CHECK(result.hits[0].n_mm == 1);
    CHECK(result.hits[0].n_mirror == 1);
    ba::bwase_initialize();
    ba::aln_meth_finish_se(&mr, &mo, opt, 3, 1, reads, &result);
    CHECK((int)reads[0].type == BWA_TYPE_UNIQUE);
    CHECK((int)reads[0].mapQ == (over ? 0 : 37));
    CHECK(result.yq == (over ? 37 : -1));
    free(opt);
    ba::bwt_destroy(bwt);
    ba::aln_meth_ref_free(&mr);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: an ALT-window search's mirror-only partial state splits duplicate searches without changing genomic hits")
{
    // Ignoring the extras' partial state, sharing across unequal states, or indexing compacted
    // metadata by the compacted ordinal instead of its source all give a confident partial read.
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str()); fmi.load_index(false, 1);
    auto *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    const auto a = conv(ref().c1.substr(500, 50), 'C', 'T');
    const auto b = conv(ref().c1.substr(700, 50), 'C', 'T');
    const auto fq = write_fq("incoming-blind-partial.fq", {a, a, b, a, b, a});
    auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(input, 6, &n, BWA_MODE_COMPREAD, 0); REQUIRE(n == 6);
    ba::bwa_seq_close(input);
    const int partial[] = {0, 1, 1, 1, 0, 0};
    const int positions[] = {500, 500, 700, 500, 700, 500};
    ba::aln_meth_opt_t mo; mo.m.meth_mode = 1;
    mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND; ba::aln_meth_opt_finish(&mo);
    auto *gap = ba::gap_init_opt();
    ba::aln_meth_read_t result[6]; ba::aln_dup_state_t dup;
    // the ALT-window search's state reaches each read through its extras (no candidate rows here)
    ba::aln_meth_extra_t extra[6];
    for (int i = 0; i < 6; ++i) extra[i].blind_partial = partial[i];
    CHECK(ba::aln_meth_search_batch(bwt, &mr, &mo, n, reads, gap, 1, 1, 0, 1, 1000, &dup,
                                  result, extra) == 2);
    for (int i = 0; i < n; ++i) {
        CAPTURE(i);
        CHECK(result[i].blind_partial == partial[i]);
        CHECK(result[i].flags == 0); CHECK(result[i].c1 == 1); CHECK(result[i].c2 == 0);
        REQUIRE(result[i].hits.size() == 1);
        CHECK(result[i].hits[0].pos == (bwtint_t)positions[i]);
        CHECK(result[i].hits[0].cost == 0); CHECK(result[i].hits[0].n_mm == 0);
        CHECK((result[i].n_lookups > 0) == (i != 3 && i != 5));
    }
    ba::bwase_initialize(); ba::aln_meth_finish_se(&mr, &mo, gap, 3, n, reads, result);
    for (int i = 0; i < n; ++i) {
        CAPTURE(i);
        CHECK((int)reads[i].mapQ == (partial[i] ? 0 : 37));
        CHECK(result[i].yq == (partial[i] ? 37 : -1));
    }
    // Optional metadata must reset, not retain, the preceding batch's partial state.
    ba::aln_meth_search_batch(bwt, &mr, &mo, n, reads, gap, 1, 1, 0, 1, 1000, nullptr, result);
    for (const auto &r : result) CHECK(r.blind_partial == 0);
    ba::bwa_free_read_seq(n, reads); free(gap); ba::bwt_destroy(bwt); ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: retained ALT-window boundary rows require the full genomic and mirror-free horizon")
{
    namespace ba = bwa_aln;
    for (int stop : {2, 3}) for (bool mirror_stop : {false, true}) for (int horizon : {3, 4}) {
        CAPTURE(stop); CAPTURE(mirror_stop); CAPTURE(horizon);
        BlindFinish f(1);
        ba::aln_meth_ref_t reference;
        ba::ks_sites_t sites;
        reference.known_snvs = &sites;
        f.group.ref = &reference;
        f.opt->max_top2 = 0;
        f.slot.max_diff = 3;
        f.slot.r_stop = 1;
        f.add(100, 0, 0, 0, 0);
        f.add(200, 3, 1, 0, 0);
        for (auto &o : f.result.occ)
            o.alignment.cigar = o.alignment.raw_cigar = {40u << 4};
        if (mirror_stop) {
            f.slot.mf_stop = true; f.slot.top2_next = stop;
            f.slot.mf_occ = f.result.occ;
        }
        ba::aln_meth_extra_t extra;
        extra.horizon = horizon; extra.flags = ba::ALN_METH_BIND_BEST;
        f.slot.extra = &extra; f.slot.extras_done = 1; // the preloaded rows above are already scored
        ba::aln_meth_slot_finish(&f.slot);
        const bool incomplete = horizon <= 3;
        CHECK(f.result.audit == (incomplete ? ba::ALN_METH_AUDIT_HORIZON : 0));
        CHECK(f.result.flags == (incomplete ? ba::ALN_METH_BIND_BEST : 0));
        CHECK(f.result.blind_incomplete == incomplete);
        CHECK(f.result.c1 == 1); CHECK(f.result.c2 == 1);
        CHECK(f.result.blind_best == 0);
        // Normal incomplete-read cleanup keeps only best-cost hits; the pre-trim counts above
        // still prove the boundary candidate was retained before the audit marked it incomplete.
        REQUIRE(f.result.hits.size() == (incomplete ? 1u : 2u));
        for (size_t i = 0; i < f.result.hits.size(); ++i) {
            const auto &h = f.result.hits[i];
            CHECK(h.pos == (i ? 200u : 100u)); CHECK(h.cost == (i ? 3 : 0));
            CHECK(h.rid == 0); CHECK(h.hyp == 1); CHECK(h.strand == 0); CHECK(h.span == 40);
            CHECK(h.n_mm == (i ? 1 : 0)); CHECK(h.n_mirror == 0);
            CHECK(h.n_gapo == 0); CHECK(h.n_gape == 0); CHECK(h.alt == 0);
            REQUIRE(h.n_cig == 1);
            CHECK(*ba::aln_meth_hit_cigar(f.result, h) == (40u << 4));
        }
    }
}

TEST_CASE("aln_meth: the finish audits the cuts a search took on a best that was not final")
{
    namespace ba = bwa_aln;
    const std::string fq = write_fq("audit.fq", {conv(ref().c1.substr(500, 50), 'C', 'T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 1);
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t no_sites; // a --known-snvs run whose sites are elsewhere
    no_sites.by_contig.assign(mr.bns->n_seqs, {});
    auto *opt = ba::gap_init_opt();
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;
    group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::aln_meth_slot_t slot;
    slot.grp = &group;
    const int64_t rb = mr.bns->anns[0].offset + 500;
    // The read's one row (cost 0, no differences) comes from the ALT-window search, which stopped
    // with every window row below `horizon` found; the read retains rows up to 0 + M = 3.
    struct case_t { int64_t horizon; int ceil_applied, r_stop, want, want_flagged; };
    for (const case_t &c : {case_t{INT64_MAX, INT_MAX, 0, 0, 0}, case_t{4, INT_MAX, 0, 0, 0},
                            case_t{3, INT_MAX, 0, ba::ALN_METH_AUDIT_HORIZON, ba::ALN_METH_AUDIT_HORIZON},
                            case_t{4, 0, 0, ba::ALN_METH_AUDIT_CEILING, 0}, // tighter than the final 0 + 1
                            case_t{4, 1, 0, 0, 0},
                            case_t{4, INT_MAX, 1, ba::ALN_METH_AUDIT_REPEAT, 0}}) // -R, yet one best locus
        for (const ba::ks_sites_t *sites : {(const ba::ks_sites_t *)nullptr, (const ba::ks_sites_t *)&no_sites})
        for (const int main_flags : {0, (int)ba::ALN_METH_BIND_M}) {
            CAPTURE(c.horizon); CAPTURE(c.ceil_applied); CAPTURE(c.r_stop); CAPTURE(sites != nullptr);
            CAPTURE(main_flags);
            mr.known_snvs = sites;
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 1);
            ba::aln_meth_extra_t extra;
            extra.rows = {{0, 0, 1, rb, rb + 50, {50u << 4}}};
            extra.horizon = c.horizon;
            extra.flags = c.horizon == INT64_MAX ? 0 : ba::ALN_METH_BIND_BEST;
            slot.extra = &extra;
            slot.ceil_applied = c.ceil_applied; slot.r_stop = c.r_stop;
            ba::aln_meth_score_extras(&slot);
            result.flags = main_flags;
            ba::aln_meth_slot_finish(&slot);
            const int want = main_flags ? c.want_flagged : c.want;
            CHECK(result.audit == want);
            // Incomplete main strata cannot establish an independent ceiling/repeat failure.
            CHECK(result.flags == (main_flags | (want && sites ? ba::ALN_METH_BIND_BEST : 0)));
            REQUIRE(result.main >= 0);
            CHECK(result.hits[result.main].pos == (bwtint_t)rb);
            slot.extra = nullptr;
        }
    // More than -R best loci (here -R 0 and one locus). The window source must be complete through
    // B + M = 3 whether or not the main search took an -R stop: preloaded rows can survive it.
    opt->max_top2 = 0;
    struct stop_t { const char *name; bool cut; int stop_next; int64_t horizon; int want; };
    for (const stop_t &c : {stop_t{"no cuts, horizon at B + M", false, 0, 3, ba::ALN_METH_AUDIT_HORIZON},
                            stop_t{"no cuts, horizon past B + M", false, 0, 4, 0},
                            stop_t{"cuts, no -R stop, horizon at B + M", true, 0, 3, ba::ALN_METH_AUDIT_HORIZON},
                            stop_t{"-R stop at 2, horizon 2", true, 2, 2, ba::ALN_METH_AUDIT_HORIZON},
                            stop_t{"-R stop at 2, horizon 1", true, 2, 1, ba::ALN_METH_AUDIT_HORIZON},
                            stop_t{"-R stop at 5, horizon at B + M", true, 5, 3, ba::ALN_METH_AUDIT_HORIZON},
                            stop_t{"-R stop at 5, horizon past B + M", true, 5, 4, 0}}) {
        const std::string name = c.name;
        CAPTURE(name);
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 1);
        if (!c.cut) no_cuts(slot);
        ba::aln_meth_extra_t extra;
        extra.rows = {{0, 0, 1, rb, rb + 50, {50u << 4}}};
        extra.horizon = c.horizon;
        slot.extra = &extra;
        slot.r_stop = c.stop_next > 0;
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.audit == c.want);
        slot.extra = nullptr;
    }
    opt->max_top2 = 30;
    mr.known_snvs = nullptr;
    free(opt);
    ba::aln_meth_ref_free(&mr);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: under conversion-blind the ALT-window horizon and audit flags leave the mirror-free strata unknown")
{
    // --known-snvs with --meth-mapq conversion-blind. The read's one row (cost 0, no differences, no
    // mirror mismatch) comes from the ALT-window search, which found every window row below
    // `horizon`. The mirror-free strata need every window row through B_mf + M = 3, even after an
    // -R stop (every cost under -N); a horizon at or below that leaves them unknown
    // (blind_incomplete), whatever the genomic audit does. A read flagged by the audit after a
    // mirror-free -R stop is left unknown as a search-flagged one is.
    namespace ba = bwa_aln;
    const std::string fq = write_fq("audit-blind.fq", {conv(ref().c1.substr(500, 50), 'C', 'T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 1);
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t no_sites; // a --known-snvs run whose sites are elsewhere
    no_sites.by_contig.assign(mr.bns->n_seqs, {});
    auto *opt = ba::gap_init_opt();
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1;
    mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;
    group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::aln_meth_slot_t slot;
    slot.grp = &group;
    const int64_t rb = mr.bns->anns[0].offset + 500;
    ba::bwase_initialize();
    // stop_next: the search's own -R stop, at that score (0: none); cut: whether it takes the cuts
    struct case_t { const char *name; int64_t horizon; bool row, nonstop; int max_top2, want; bool cut; int stop_next; };
    for (const case_t &c : {case_t{"complete", INT64_MAX, true, false, 30, 0, true, 0},
                            case_t{"past B_mf + M", 4, true, false, 30, 0, true, 0},
                            case_t{"at B_mf + M", 3, true, false, 30, 1, true, 0},
                            case_t{"-N, any finite horizon", 1000, true, true, 30, 1, true, 0},
                            case_t{"-N, complete", INT64_MAX, true, true, 30, 0, true, 0},
                            // more than -R loci at B_mf but no -R stop: rows up to B_mf + M
                            case_t{"-R 0, no stop: at B_mf + M", 3, true, false, 0, 1, true, 0},
                            case_t{"-R 0, no stop: past B_mf + M", 4, true, false, 0, 0, true, 0},
                            case_t{"-R 0, no cuts: at B_mf + M", 3, true, false, 0, 1, false, 0},
                            // A stop at score 2 does not reduce source coverage through B_mf + M.
                            case_t{"-R 0, stop at 2: horizon 1", 1, true, false, 0, 1, true, 2},
                            case_t{"-R 0, stop at 2: horizon 2", 2, true, false, 0, 1, true, 2},
                            case_t{"no row, complete", INT64_MAX, false, false, 30, 0, true, 0},
                            case_t{"no row, finite horizon", 3, false, false, 30, 1, true, 0}}) {
        const std::string name = c.name;
        CAPTURE(name);
        if (c.nonstop) opt->mode |= BWA_MODE_NONSTOP;
        opt->max_top2 = c.max_top2;
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 1);
        REQUIRE(slot.blind == 1);
        if (!c.cut) no_cuts(slot);
        slot.r_stop = c.stop_next > 0;
        ba::aln_meth_extra_t extra;
        if (c.row) extra.rows = {{0, 0, 1, rb, rb + 50, {50u << 4}}};
        extra.horizon = c.horizon;
        slot.extra = &extra;
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.blind_incomplete == c.want);
        CHECK(result.blind_partial == 0);
        CHECK(result.flags == 0); // without sites the genomic audit only counts
        if (c.row) {
            CHECK(result.blind_best == 0);
            REQUIRE(result.main >= 0);
            CHECK(result.hits[result.main].pos == (bwtint_t)rb);
            if (!c.nonstop && c.max_top2 == 30) {
                // the cap: 0 when the strata are unknown, else the genomic MAPQ (no mirror mismatch).
                // The finish writes the record into its read, so it gets a copy of its own.
                ba::bwa_seqio_t *again = ba::bwa_seq_open(fq.c_str());
                int m = 0;
                ba::bwa_seq_t *rec = ba::bwa_read_seq(again, 1, &m, BWA_MODE_COMPREAD, 0);
                REQUIRE(m == 1);
                ba::aln_meth_finish_se(&mr, &mo, opt, 3, 1, rec, &result);
                CHECK((int)rec[0].mapQ == (c.want ? 0 : 37));
                CHECK(result.yq == (c.want ? 37 : -1));
                ba::bwa_free_read_seq(m, rec);
                CHECK(ba::bwa_seq_close(again) == 0);
            }
        } else {
            CHECK(result.main == -1);
        }
        slot.extra = nullptr;
        opt->mode &= ~BWA_MODE_NONSTOP;
        opt->max_top2 = 30;
    }
    // The genomic audit (here a ceiling tighter than the final one, under --known-snvs) flags the
    // read after the strata were taken: after a mirror-free -R stop that leaves them unknown, as
    // for a read the search flagged (meth_blind_strata's mf_stop rule); without one it does not.
    mr.known_snvs = &no_sites;
    for (const int mf_stop : {0, 1}) {
        CAPTURE(mf_stop);
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 1);
        ba::aln_meth_extra_t extra;
        extra.rows = {{0, 0, 1, rb, rb + 50, {50u << 4}}};
        slot.extra = &extra;
        ba::aln_meth_score_extras(&slot);
        REQUIRE(result.occ.size() == 1);
        if (mf_stop) { // the mirror-free run stopped here, on the rows resolved so far
            slot.mf_stop = 1;
            slot.mf_occ = result.occ;
            slot.mf_mirror = result.mirror_rows;
        }
        slot.ceil_applied = 0;
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.audit == ba::ALN_METH_AUDIT_CEILING);
        CHECK(result.flags == ba::ALN_METH_BIND_BEST);
        CHECK(result.blind_incomplete == mf_stop);
        slot.extra = nullptr;
    }
    mr.known_snvs = nullptr;
    free(opt);
    ba::aln_meth_ref_free(&mr);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: a blind-only ALT-window candidate scored before the search does not hide the search's own row")
{
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"meth_blind_claim"};
    uint32_t state = 79951;
    const std::string genome = aln_test::lcg_dna(state, 250);
    const std::string target = genome.substr(100, 50);
    const std::string query = conv(target, 'C', 'T');
    const int conversions = (int)std::count(target.begin(), target.end(), 'C');
    REQUIRE(conversions > 0);
    const std::vector<uint32_t> cigar{50u << 4};
    const std::string fa = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(fa, {{"claim", genome}}));
    std::vector<std::string> args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    const std::string fq = write_fq_in(tmp.path(), "claim.fq", {query});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 1);
    FMI_search fmi((fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    opt->fnr = -1; opt->max_diff = 1;
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1;
    mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND;
    ba::aln_meth_opt_finish(&mo);
    const int64_t rb = mr.bns->anns[0].offset + 100;
    auto check_hit = [&](const ba::aln_meth_read_t &result) {
        CHECK(result.flags == 0); CHECK(result.audit == 0);
        REQUIRE(result.main == 0);
        REQUIRE(result.hits.size() == 1);
        const auto &hit = result.hits[0];
        CHECK(hit.pos == (bwtint_t)rb); CHECK(hit.rid == 0);
        CHECK(hit.hyp == 1); CHECK(hit.strand == 0); CHECK(hit.span == 50);
        CHECK(hit.cost == 0); CHECK(hit.n_mm == 0);
        CHECK(hit.n_gapo == 0); CHECK(hit.n_gape == 0);
        CHECK(hit.n_conv == conversions); CHECK(hit.n_mirror == 0); CHECK(hit.alt == 0);
        CHECK(cigar_of(result, hit) == cigar);
        CHECK(result.c1 == 1); CHECK(result.c2 == 0);
        CHECK(result.blind_best == 0); CHECK(result.blind_c1 == 1); CHECK(result.blind_c2 == 0);
        CHECK(result.blind_partial == 0); CHECK(result.blind_incomplete == 0);
        CHECK(result.blind_rows.empty()); CHECK(result.blind_alt.empty());
    };
    // No preload: the real FM search must independently discover this precise genomic row.
    ba::aln_meth_read_t baseline;
    REQUIRE(ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads, opt, 1, 1, 0, 1, 1000,
                                     nullptr, &baseline) == 0);
    check_hit(baseline);
    for (const bool blind : {false, true}) {
        CAPTURE(blind);
        ba::aln_meth_extra_t extra;
        extra.rows = {{0, 0, 1, rb, rb + 50, cigar, blind}};
        if (blind) {
            // Score only the preload, with no FM steps. Promotion to a genomic row would let the
            // full-search test pass even if the preload also claimed and hid the FM window.
            ba::aln_meth_group_t group;
            group.ref = &mr; group.mo = &mo; group.opt = opt;
            ba::aln_meth_slot_t slot;
            slot.grp = &group;
            ba::aln_meth_read_t candidate_only;
            ba::aln_meth_slot_start(&slot, reads, &candidate_only, 0, 1, 1);
            REQUIRE(slot.blind == 1);
            slot.extra = &extra;
            ba::aln_meth_score_extras(&slot);
            REQUIRE(slot.extras_done == 1);
            REQUIRE(candidate_only.mirror_rows.size() == 1);
            const auto &mirror = candidate_only.mirror_rows[0];
            CHECK(mirror.pos == (bwtint_t)rb); CHECK(mirror.rid == 0);
            CHECK(mirror.hyp == 1); CHECK(mirror.strand == 0);
            CHECK(mirror.cost == 0); CHECK(mirror.n_mm == 0);
            CHECK(mirror.n_gapo == 0); CHECK(mirror.n_gape == 0);
            CHECK(mirror.n_ins == 0); CHECK(mirror.n_del == 0);
            CHECK(mirror.n_conv == conversions); CHECK(mirror.n_mirror == 0);
            CHECK(mirror.alt == 0); CHECK(mirror.ks_site == -1); CHECK(mirror.drawn == 0);
            CHECK(mirror.alignment.rb == rb); CHECK(mirror.alignment.re == rb + 50);
            CHECK(mirror.alignment.raw_cigar == cigar); CHECK(mirror.alignment.cigar == cigar);
            REQUIRE(candidate_only.occ.empty());
            REQUIRE(candidate_only.hits.empty());
            CHECK(candidate_only.main == -1);
            CHECK(candidate_only.c1 == 0); CHECK(candidate_only.c2 == 0);
            ba::aln_meth_slot_finish(&slot);
            CHECK(candidate_only.flags == 0); CHECK(candidate_only.audit == 0);
            CHECK(candidate_only.hits.empty()); CHECK(candidate_only.main == -1);
            CHECK(candidate_only.c1 == 0); CHECK(candidate_only.c2 == 0);
            CHECK(candidate_only.blind_best == 0);
            CHECK(candidate_only.blind_c1 == 1); CHECK(candidate_only.blind_c2 == 0);
            CHECK(candidate_only.blind_partial == 0); CHECK(candidate_only.blind_incomplete == 0);
            REQUIRE(candidate_only.blind_rows.size() == 1);
            const auto &row = candidate_only.blind_rows[0];
            CHECK(row.pos == (bwtint_t)rb); CHECK(row.rid == 0);
            CHECK(row.hyp == 1); CHECK(row.strand == 0); CHECK(row.unreached == 0);
            CHECK(row.span == 50); CHECK(row.cost == 0); CHECK(row.n_mm == 0);
            CHECK(row.n_gapo == 0); CHECK(row.n_gape == 0); CHECK(row.alt == 0);
        }
        // Both a genomic preload and a blind-only preload must leave exactly the baseline hit.
        ba::aln_meth_read_t result;
        REQUIRE(ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads, opt, 1, 1, 0, 1, 1000,
                                         nullptr, &result, &extra) == 0);
        check_hit(result);
    }
    free(opt);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: the window horizon audit preserves its reason after a main-search stop")
{
    namespace ba = bwa_aln;
    const std::string fq = write_fq("audit-nonstop.fq", {conv(ref().c1.substr(500, 50), 'C', 'T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 1);
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t no_sites; // a --known-snvs run whose sites are elsewhere
    no_sites.by_contig.assign(mr.bns->n_seqs, {});
    auto *opt = ba::gap_init_opt();
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;
    group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::aln_meth_slot_t slot;
    slot.grp = &group;
    const int64_t rb = mr.bns->anns[0].offset + 500;
    // The window search stopped at horizon 4, above the 0 + M = 3 a read with the cuts retains:
    // complete for it, but under -N the read keeps rows at any cost within -n. A read whose window
    // rows were all dropped (here: none handed on) has no best to bound what it could keep.
    struct case_t { bool nonstop, row; int64_t horizon; int want; };
    for (const case_t &c : {case_t{false, true, 4, 0}, case_t{true, true, 4, ba::ALN_METH_AUDIT_HORIZON},
                            case_t{false, true, 3, ba::ALN_METH_AUDIT_HORIZON},
                            case_t{true, true, INT64_MAX, 0}, case_t{false, false, 4, ba::ALN_METH_AUDIT_HORIZON},
                            case_t{false, false, INT64_MAX, 0}})
        for (const ba::ks_sites_t *sites : {(const ba::ks_sites_t *)nullptr, (const ba::ks_sites_t *)&no_sites})
        for (const int main_flags : {0, (int)ba::ALN_METH_BIND_M, (int)ba::ALN_METH_BIND_CIGAR,
                                     (int)ba::ALN_METH_BIND_UNREP})
        for (const int window_flags : {0, (int)ba::ALN_METH_BIND_M, (int)ba::ALN_METH_BIND_BEST}) {
            CAPTURE(c.nonstop); CAPTURE(c.row); CAPTURE(c.horizon); CAPTURE(sites != nullptr);
            CAPTURE(main_flags); CAPTURE(window_flags);
            mr.known_snvs = sites;
            if (c.nonstop) opt->mode |= BWA_MODE_NONSTOP;
            else opt->mode &= ~BWA_MODE_NONSTOP;
            ba::aln_meth_read_t result;
            ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 1);
            ba::aln_meth_extra_t extra;
            if (c.row) extra.rows = {{0, 0, 1, rb, rb + 50, {50u << 4}}};
            extra.horizon = c.horizon;
            extra.flags = window_flags;
            slot.extra = &extra;
            ba::aln_meth_score_extras(&slot);
            result.flags = main_flags;
            ba::aln_meth_slot_finish(&slot);
            CHECK(result.audit == c.want);
            // A source reason is independent of the main stop; sufficient coverage adds no flags.
            const int source_flags = c.want && sites ? (window_flags ? window_flags : ba::ALN_METH_BIND_BEST) : 0;
            CHECK(result.flags == (main_flags | source_flags));
            CHECK((result.main >= 0) == c.row);
            if (c.row) {
                REQUIRE(result.hits.size() == 1);
                REQUIRE(result.main == 0);
                const auto &hit = result.hits[result.main];
                CHECK(hit.pos == (bwtint_t)rb);
                CHECK(hit.rid == 0);
                CHECK((int)hit.hyp == 1);
                CHECK((int)hit.strand == 0);
                CHECK(hit.span == 50);
                CHECK(hit.cost == 0);
                CHECK((int)hit.n_mm == 0);
                CHECK((int)hit.n_gapo == 0);
                CHECK((int)hit.n_gape == 0);
                CHECK((int)hit.n_mirror == 0);
                CHECK((int)hit.alt == 0);
                CHECK(hit.n_conv == (int)std::count(ref().c1.begin() + 500, ref().c1.begin() + 550, 'C'));
                CHECK(cigar_of(result, hit) == std::vector<uint32_t>{50u << 4});
                CHECK(result.c1 == 1);
                CHECK(result.c2 == 0);
            }
            slot.extra = nullptr;
        }
    mr.known_snvs = nullptr;
    free(opt);
    ba::aln_meth_ref_free(&mr);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: a locus keeps its row with the fewest differences among its equal-cost rows")
{
    // At one locus, five mismatches (15, five differences, no conversions) and a 2-base gap
    // (11 + 4 = 15, two differences, three conversions). The locus keeps the gapped row, so the
    // top-2 ceiling, taken from the stored rows, is the fewest differences at the best cost (2, so
    // 3) whichever row the search found first.
    namespace ba = bwa_aln;
    ba::aln_meth_occ_t mm{}, gap{};
    mm.cost = 15; mm.n_mm = 5; mm.alignment.cigar = {50u << 4};
    gap.cost = 15; gap.n_gapo = 1; gap.n_gape = 1; gap.n_conv = 3;
    gap.alignment.cigar = {20u << 4, 2u << 4 | 1, 28u << 4};
    for (bool conv : {false, true}) for (bool gape : {false, true}) {
        CAPTURE(conv); CAPTURE(gape);
        CHECK(ba::aln_meth_row_better(gap, mm, conv, gape));
        CHECK_FALSE(ba::aln_meth_row_better(mm, gap, conv, gape));
    }
    // cost first; equal differences: fewer conversions under the tie-break, else the CIGARs
    ba::aln_meth_occ_t cheaper = mm;
    cheaper.cost = 12;
    CHECK(ba::aln_meth_row_better(cheaper, gap, true, true));
    ba::aln_meth_occ_t gap2 = gap;
    gap2.n_conv = 0; gap2.alignment.cigar = {30u << 4, 2u << 4 | 1, 18u << 4};
    CHECK(ba::aln_meth_row_better(gap2, gap, true, true));
    CHECK(ba::aln_meth_row_better(gap, gap2, false, true)); // 20M before 30M
}

TEST_CASE("aln_meth: known-SNV main discovery retains an explicit-e deletion after an exact preload")
{
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"meth_known_deletion"};
    uint32_t state = 17013;
    const std::string query = conv(aln_test::lcg_dna(state, 40), 'C', 'T');
    char deleted = 0;
    for (char base : std::string("AGT"))
        if (base != query[19] && base != query[20]) { deleted = base; break; }
    REQUIRE(deleted != 0); // distinct converted flanks pin the deletion's position
    const std::string exact_left = aln_test::lcg_dna(state, 100);
    const std::string exact_right = aln_test::lcg_dna(state, 100);
    const std::string exact = exact_left + query + exact_right;
    const std::string target = query.substr(0, 20) + std::string(4, deleted) + query.substr(20);
    const std::string gapped_left = aln_test::lcg_dna(state, 100);
    const std::string gapped_right = aln_test::lcg_dna(state, 100);
    const std::string gapped = gapped_left + target + gapped_right;
    CHECK(target.substr(0, 20) + target.substr(24) == query);
    const std::string fa = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(fa, {{"exact", exact}, {"deletion", gapped}}));
    std::vector<std::string> args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    const std::string fq = write_fq_in(tmp.path(), "r.fq", {query});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 1);
    FMI_search fmi((fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t sites;
    sites.by_contig.resize(2);
    const int site_ref = std::string("ACGT").find(query[10]);
    const int site_alt = std::string("ACGT").find(std::string("CATG")[site_ref]);
    sites.by_contig[0].push_back({110, (uint8_t)site_ref, (uint8_t)site_alt});
    sites.n_sites = 1;
    const int64_t rb = mr.bns->anns[0].offset + 100;
    const bwtint_t deletion_pos = mr.bns->anns[1].offset + 100;
    ba::aln_meth_extra_t extra;
    // A legal window candidate covering the site, not a pre-scored row: job startup scores its
    // reference path at zero before applying any main-search boundary. The other contig has no site.
    extra.rows = {{0, 0, 1, rb, rb + 40, {40u << 4}}};
    extra.horizon = 4; // complete through the retained B + M = 3
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1;
    ba::aln_meth_opt_finish(&mo);
    ba::gap_opt_t *opt = ba::gap_init_opt();
    opt->fnr = -1; opt->max_diff = 4; opt->max_gapo = 1; opt->max_gape = 3;
    opt->max_del_occ = 0; opt->seed_len = 1024;
    opt->s_mm = 3; opt->s_gapo = 2; opt->s_gape = 0;
    const std::vector<uint32_t> deletion_cigar{20u << 4, 4u << 4 | 2u, 20u << 4};
    auto search = [&](bool known, bool exhaustive) {
        mr.known_snvs = known ? &sites : nullptr;
        ba::gap_opt_t gap = *opt;
        if (exhaustive) gap.mode |= BWA_MODE_NONSTOP;
        ba::aln_meth_extra_t source = extra;
        if (exhaustive) source.horizon = INT64_MAX;
        ba::aln_meth_read_t result;
        REQUIRE(ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads, &gap, 1, 1, 0, 1, 1000,
                                         nullptr, &result, known ? &source : nullptr) == 0);
        CHECK(result.flags == 0);
        CHECK(result.audit == 0);
        REQUIRE(result.main >= 0);
        const auto &best = result.hits[result.main];
        CHECK(best.rid == 0); CHECK(best.pos == (bwtint_t)rb); CHECK(best.cost == 0);
        CHECK(best.hyp == 1); CHECK(best.strand == 0); CHECK(best.span == 40);
        CHECK(best.n_mm == 0); CHECK(best.n_gapo == 0); CHECK(best.n_gape == 0);
        CHECK(best.n_conv == 0); CHECK(best.n_mirror == 0); CHECK(best.alt == 0);
        CHECK(cigar_of(result, best) == std::vector<uint32_t>{40u << 4});
        return result;
    };
    auto has_deletion = [&](const ba::aln_meth_read_t &result) {
        for (const auto &hit : result.hits) {
            if (hit.rid != 1 || hit.strand != 0 || hit.pos != deletion_pos ||
                cigar_of(result, hit) != deletion_cigar) continue;
            CHECK(hit.cost == 2); // O + 3E, inside B + M even after the exact preload
            CHECK(hit.n_mm == 0); CHECK(hit.n_gapo == 1); CHECK(hit.n_gape == 3);
            CHECK(hit.hyp == 1); CHECK(hit.strand == 0); CHECK(hit.span == 44);
            CHECK(hit.n_conv == 0); CHECK(hit.n_mirror == 0); CHECK(hit.alt == 0);
            return true;
        }
        return false;
    };
    for (bool gape : {false, true}) {
        CAPTURE(gape);
        if (gape) opt->mode |= BWA_MODE_GAPE;
        else opt->mode &= ~BWA_MODE_GAPE;
        // Both real searches can generate this exact path within the original -n 4 budget.
        // Only explicit -e makes its four deleted bases one retained difference rather than four.
        const auto discovery = search(true, true);
        REQUIRE(has_deletion(discovery));
        const auto ordinary = search(false, false);
        CHECK_FALSE(has_deletion(ordinary)); // ordinary meth keeps its existing stock discovery cuts
        const auto known = search(true, false);
        CHECK(has_deletion(known) == !gape);
        if (!gape) {
            CHECK(known.c1 == 1);
            CHECK(known.c2 == 1);
            CHECK(known.hits.size() == 2);
        }
    }
    mr.known_snvs = nullptr;
    free(opt);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: explicit-e known-SNV discovery records only the difference cuts it actually takes")
{
    namespace ba = bwa_aln;
    // The mirror-free best has three differences at cost 9; at next 12 its desired ceiling is
    // four. A real genomic cut to two makes that view incomplete, but discovery at -n 5 does not.
    struct Case { bool known, gen, cert, null_ref, gape; };
    for (const Case c : {Case{true, false, false, false, false},
                         Case{true, false, false, false, true},
                         Case{false, false, false, false, false},
                         Case{false, false, true, false, false},
                         Case{false, false, false, true, false},
                         Case{false, false, true, true, false},
                         Case{false, true, false, false, false},
                         Case{false, true, false, false, true}}) {
        CAPTURE(c.known); CAPTURE(c.gen); CAPTURE(c.cert); CAPTURE(c.null_ref); CAPTURE(c.gape);
        ba::gap_opt_t *opt = ba::gap_init_opt();
        opt->max_diff = 5;
        if (!c.gape) opt->mode &= ~BWA_MODE_GAPE;
        ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
        ba::ks_sites_t sites;
        ba::aln_meth_ref_t mr;
        mr.known_snvs = c.known ? &sites : nullptr;
        mr.ks_window = c.gen;
        ba::aln_meth_group_t group;
        group.ref = c.null_ref ? nullptr : &mr; group.mo = &mo; group.opt = opt;
        ba::gap_job_t job = {};
        job.opt = *opt; job.max_diff = 5; job.score_cut = INT_MAX;
        ba::aln_meth_slot_t slot;
        slot.grp = &group; slot.job = &job; slot.max_diff = 5;
        slot.blind = 1; slot.gen = c.gen; slot.cert = c.cert; slot.best = 11;
        ba::aln_meth_read_t result;
        slot.res = &result;
        ba::aln_meth_occ_t best{};
        best.cost = 11; best.n_gapo = 1; best.pos = best.alignment.rb = 1000;
        ba::aln_meth_occ_t mirror{};
        mirror.cost = 12; mirror.n_mm = 4; mirror.n_mirror = 1;
        mirror.pos = mirror.alignment.rb = 2000;
        result.occ = {best, mirror};
        CHECK(ba::aln_meth_boundary(&slot, 12) == 0);
        const bool top2_cut = !c.gen && (!c.known || c.gape);
        CHECK(job.max_diff == (c.gen ? (c.gape ? 4 : 5) : top2_cut ? 2 : 5));
        CHECK(slot.ceil_applied == (top2_cut ? 2 : INT_MAX));
        CHECK(job.score_cut == 14);
        CHECK(slot.need_next == (c.gen ? -1 : 12));
        CHECK(slot.blind_need == (top2_cut ? 1 : 0));
        free(opt);
    }
}

TEST_CASE("aln_meth: --known-snvs takes the stock cuts in both searches but no certificates")
{
    namespace ba = bwa_aln;
    const std::string fq = write_fq("ks-cuts.fq", {conv(ref().c1.substr(500, 50), 'C', 'T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 1);
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;
    group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::aln_meth_slot_t slot;
    slot.grp = &group;
    // Only whether the run has sites matters to the slot's search settings.
    ba::ks_sites_t site_set;
    site_set.by_contig.assign(mr.bns->n_seqs, {});
    site_set.by_contig[0].push_back({510, 0, 1});
    site_set.n_sites = 1;
    const ba::ks_sites_t *sites = &site_set;
    struct expect_t { int cut, cert, prove; };
    auto start = [&](const std::string &search, const ba::ks_sites_t *known, int window, int keep_strata, expect_t want) {
        CAPTURE(search); CAPTURE(keep_strata);
        mr.known_snvs = known; mr.ks_window = window;
        group.keep_strata = keep_strata;
        ba::aln_meth_read_t result;
        ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 0);
        CHECK(slot.cut == want.cut);
        CHECK(slot.cert == want.cert);
        CHECK(slot.prove == want.prove);
        CHECK(slot.gen == window); // the ALT-window search is a candidate generator
    };
    for (int keep_strata : {0, 1}) {
        // Without --known-snvs: cuts, single-end certificates and the no-hit proof.
        start("plain", nullptr, 0, keep_strata, {1, !keep_strata, 1});
        // --known-snvs main search: the cuts and the no-hit proof, no certificates (its best is
        // final only through the ALT-window search's horizon, which the finish audits).
        start("known-snvs main", sites, 0, keep_strata, {1, 0, 1});
        // --known-snvs ALT-window search: the cuts, but no certificates and no no-hit proof.
        start("known-snvs window", nullptr, 1, keep_strata, {1, 0, 0});
    }
    // -N and a negative penalty still turn the cuts (and so the certificates and the no-hit proof)
    // off.
    opt->mode |= BWA_MODE_NONSTOP;
    start("-N plain", nullptr, 0, 0, {0, 0, 0});
    start("-N known-snvs main", sites, 0, 0, {0, 0, 0});
    start("-N known-snvs window", nullptr, 1, 0, {0, 0, 0});
    opt->mode &= ~BWA_MODE_NONSTOP;
    opt->s_mm = -1;
    start("negative penalty known-snvs main", sites, 0, 0, {0, 0, 0});
    opt->s_mm = 3;
    // A --known-snvs read takes the cuts only when it fits an ALT window (ks_fits_window):
    // len + max(0, max_gapo - 1) + max(0, max_gape) <= KS_WINDOW_HALF (160). For -o >= 1 that bounds
    // its longest placement (its length plus a deleted base per gap open and extension allowed) at
    // KS_WINDOW_HALF + 1 (161) bases; under -o 0 the rule is one base tighter. The longest fitting
    // read is 154 bases at -o 1 -e 6 (the defaults), 153 at -o 2 -e 6 and 160 at -o 0 -e 0. The
    // ALT-window search keeps its cuts at any length.
    {
        const std::vector<int> lens{153, 154, 155, 160, 161};
        std::vector<std::string> seqs;
        for (int len : lens) seqs.push_back(conv(ref().c1.substr(500, len), 'C', 'T'));
        const std::string long_fq = write_fq("ks-cuts-long.fq", seqs);
        ba::bwa_seqio_t *long_input = ba::bwa_seq_open(long_fq.c_str());
        int n_long = 0;
        ba::bwa_seq_t *long_reads = ba::bwa_read_seq(long_input, (int)lens.size(), &n_long, BWA_MODE_COMPREAD, 0);
        REQUIRE(n_long == (int)lens.size());
        group.keep_strata = 0;
        struct gaps_t { int o, e, longest; };
        for (const gaps_t g : {gaps_t{1, 6, 154}, gaps_t{2, 6, 153}, gaps_t{0, 0, 160}}) {
            opt->max_gapo = g.o; opt->max_gape = g.e;
            for (int i = 0; i < n_long; ++i) {
                CAPTURE(g.o); CAPTURE(g.e); CAPTURE(lens[i]);
                const bool fits = lens[i] <= g.longest;
                CHECK(ba::ks_fits_window(lens[i], opt) == fits);
                ba::aln_meth_read_t result;
                mr.known_snvs = sites; mr.ks_window = 0;
                ba::aln_meth_slot_start(&slot, long_reads + i, &result, 0, 3, 0);
                CHECK(slot.cut == (int)fits);
                mr.known_snvs = nullptr; mr.ks_window = 1;
                ba::aln_meth_slot_start(&slot, long_reads + i, &result, 0, 3, 0);
                CHECK(slot.cut == 1);
                mr.ks_window = 0;
                ba::aln_meth_slot_start(&slot, long_reads + i, &result, 0, 3, 0);
                CHECK(slot.cut == 1); // without --known-snvs: stock's cuts at any length
            }
        }
        opt->max_gapo = 1; opt->max_gape = 6;
        ba::bwa_free_read_seq(n_long, long_reads);
        CHECK(ba::bwa_seq_close(long_input) == 0);
    }
    mr.known_snvs = nullptr; mr.ks_window = 0;
    free(opt);
    ba::aln_meth_ref_free(&mr);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: requested ALT-window fit is independent of the batch discovery gap clamp")
{
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"meth_batch_fit"};
    uint32_t state = 79954;
    const std::string genome = aln_test::lcg_dna(state, 700);
    const std::vector<int> starts{100, 400}, lengths{154, 250};
    std::vector<std::string> queries;
    for (int i = 0; i < 2; ++i) queries.push_back(conv(genome.substr(starts[i], lengths[i]), 'C', 'T'));
    const std::string fa = tmp.unique_file();
    REQUIRE(aln_test::write_test_fasta(fa, {{"fit", genome}}));
    std::vector<std::string> args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    const std::string fq = write_fq_in(tmp.path(), "fit.fq", queries);
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 2, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(n == 2);
    REQUIRE((int)reads[0].len == 154); REQUIRE((int)reads[1].len == 250);
    FMI_search fmi((fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t sites;
    sites.by_contig.resize(1);
    const int site_ref = (int)std::string("ACGT").find(genome[20]);
    sites.by_contig[0].push_back({20, (uint8_t)site_ref, (uint8_t)((site_ref + 1) % 4)});
    sites.n_sites = 1;
    mr.known_snvs = &sites; // a real site outside both placements, so no ALT can change their score
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1;
    mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND;
    ba::aln_meth_opt_finish(&mo);
    auto *opt = ba::gap_init_opt();
    opt->fnr = 0.85; opt->max_gapo = 2;
    REQUIRE(opt->max_gape == 6);
    REQUIRE((opt->mode & BWA_MODE_GAPE) != 0);
    REQUIRE(opt->s_mm == 3);
    // The requested policy, independently of ks_fits_window: 154 + (2 - 1) + 6 = 161 > 160.
    // Discovery may cap gap opens to -n, but that cap must not change ALT-window eligibility.
    REQUIRE(154 + (opt->max_gapo - 1) + opt->max_gape == 161);
    REQUIRE(KS_WINDOW_HALF == 160);
    REQUIRE_FALSE(ba::ks_fits_window(154, opt));
    REQUIRE(ba::bwa_cal_maxdiff(154, BWA_AVG_ERR, opt->fnr) == 1);
    REQUIRE(ba::bwa_cal_maxdiff(250, BWA_AVG_ERR, opt->fnr) >= opt->max_gapo);
    REQUIRE(ba::aln_batch_max_gapo(1, reads, opt) == 1);
    REQUIRE(ba::aln_batch_max_gapo(2, reads, opt) == 2);
    std::vector<ba::aln_meth_read_t> alone(1), together(2);
    REQUIRE(ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads, opt, 1, 1, 0, 1, 1000,
                                     nullptr, alone.data()) == 0);
    REQUIRE(ba::aln_meth_search_batch(bwt, &mr, &mo, 2, reads, opt, 1, 1, 0, 1, 1000,
                                     nullptr, together.data()) == 0);
    auto check_read = [&](const ba::aln_meth_read_t &result, int i) {
        CAPTURE(i);
        CHECK(result.flags == 0); CHECK(result.audit == 0); CHECK(result.cert == 0);
        REQUIRE(result.n_lookups > 0); // neither a preload nor duplicate sharing supplies the row
        REQUIRE(result.main == 0);
        REQUIRE(result.hits.size() == 1);
        const auto &hit = result.hits[0];
        const std::string target = genome.substr(starts[i], lengths[i]);
        const int conversions = (int)std::count(target.begin(), target.end(), 'C');
        REQUIRE(conversions > 0);
        CHECK(hit.rid == 0); CHECK(hit.pos == (bwtint_t)(mr.bns->anns[0].offset + starts[i]));
        CHECK(hit.strand == 0); CHECK(hit.hyp == 1); CHECK(hit.span == lengths[i]);
        CHECK(hit.cost == 0); CHECK(hit.n_mm == 0); CHECK(hit.n_gapo == 0); CHECK(hit.n_gape == 0);
        CHECK(hit.n_conv == conversions); CHECK(hit.n_mirror == 0); CHECK(hit.alt == 0);
        CHECK(cigar_of(result, hit) == std::vector<uint32_t>{(uint32_t)lengths[i] << 4});
        CHECK(result.c1 == 1); CHECK(result.c2 == 0);
        CHECK(result.blind_best == 0); CHECK(result.blind_c1 == 1); CHECK(result.blind_c2 == 0);
        CHECK(result.blind_partial == 0); CHECK(result.blind_incomplete == 0);
        CHECK(result.blind_rows.empty()); CHECK(result.blind_alt.empty());
        CHECK(result.blind_cut == 3);
        // The shadow selection consumes this ceiling: a non-fitting known-SNV read must take no
        // top-2 cuts in either batch. Exact unique hits alone cannot distinguish those policies.
        CHECK(result.blind_ceiling == INT64_MAX);
    };
    check_read(alone[0], 0);
    check_read(together[0], 0);
    check_read(together[1], 1);
    CHECK(alone[0].blind_ceiling == together[0].blind_ceiling);
    mr.known_snvs = nullptr;
    free(opt);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: the ALT-window generator takes only the cuts a lower final best keeps valid")
{
    namespace ba = bwa_aln;
    auto *opt = ba::gap_init_opt(); // M 3, O 11, E 4, -R 30, gap extensions count as differences
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    // 31 windows of nearby sites, each holding genomic position 5000 of contig 0 at its offset 100
    std::vector<ba::ks_window_t> win;
    std::vector<bntann1_t> anns(31);
    for (int k = 0; k < 31; ++k) {
        win.push_back({0, 4900, 321, 4950 - k, 0});
        anns[k] = bntann1_t();
        anns[k].offset = 321 * k; anns[k].len = 321;
    }
    bntseq_t wbns = bntseq_t();
    wbns.n_seqs = 31; wbns.anns = anns.data(); wbns.l_pac = 321 * 31;
    ba::aln_meth_ref_t mr;
    mr.bns = &wbns; mr.ks_window = 1; mr.ks_win = win.data();
    ba::aln_meth_group_t group;
    group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::gap_job_t job = ba::gap_job_t();
    job.opt = *opt;
    ba::aln_meth_slot_t slot;
    slot.grp = &group; slot.job = &job;
    ba::aln_meth_read_t result;
    slot.res = &result;
    auto reset = [&](int64_t best) {
        result = ba::aln_meth_read_t();
        job.max_diff = 5; job.score_cut = ba::GAP_SCORE_LIMIT - 1;
        slot.gen = 1; slot.cut = 1; slot.best = best;
    };
    auto row = [&](int window, int64_t cost) {
        ba::aln_meth_occ_t o{};
        o.rid = window; o.hyp = 1; o.strand = 0; o.cost = cost;
        o.alignment.rb = anns[window].offset + 100;
        result.occ.push_back(o);
    };
    // A gapped best (cost 11, one difference): the score cut 14 and the ceiling it implies,
    // (11 + 3) / 3 = 4, not stock's 2, which a lower final best with more differences loosens.
    reset(11);
    row(0, 11);
    CHECK(ba::aln_meth_boundary(&slot, 12) == 0);
    CHECK(job.score_cut == 14);
    CHECK(job.max_diff == 4);
    // 31 rows at the best, all at one genomic locus: one locus for -R, so no stop.
    reset(0);
    for (int k = 0; k < 31; ++k) row(k, 0);
    CHECK(ba::aln_meth_boundary(&slot, 3) == 0);
    CHECK(job.max_diff == 1);
    CHECK(result.horizon == INT64_MAX);
    CHECK(ba::aln_meth_boundary(&slot, 4) == 0); // past B + M: actually count the overlapping loci
    CHECK(job.max_diff == 1);
    CHECK(job.score_cut == 3);
    CHECK(result.horizon == INT64_MAX);
    // 31 distinct loci: -R stops, but only once every row up to B + M is resolved (a row at B + M is
    // one the read retains), and it records where the window search stopped.
    reset(0);
    for (int k = 0; k < 31; ++k) { row(k, 0); result.occ.back().alignment.rb += k; }
    CHECK(ba::aln_meth_boundary(&slot, 2) == 0);
    CHECK(ba::aln_meth_boundary(&slot, 3) == 0);
    CHECK(result.horizon == INT64_MAX);
    CHECK(ba::aln_meth_boundary(&slot, 4) == 1);
    CHECK(result.horizon == 4);
    // Without each window's place on the genome, each window's row is a locus of its own.
    mr.ks_win = nullptr;
    reset(0);
    for (int k = 0; k < 31; ++k) row(k, 0);
    CHECK(ba::aln_meth_boundary(&slot, 4) == 1);
    mr.ks_win = win.data();
    // Its finish keeps every row within B + M (no top-2 ceiling, no trim, even when it is
    // incomplete) and states how far they are complete.
    for (int bound : {0, 1}) {
        CAPTURE(bound);
        reset(11);
        row(0, 11); row(1, 14); row(2, 15);
        result.occ[1].alignment.rb += 7; result.occ[1].n_mm = 4; // four differences, over stock's 2
        if (bound) { result.flags = ba::ALN_METH_BIND_BEST; result.horizon = 13; }
        for (auto &o : result.occ) o.pos = o.alignment.rb;
        ba::aln_meth_slot_finish(&slot);
        REQUIRE(result.hits.size() == 2);
        CHECK(result.hits[0].cost == 11);
        CHECK(result.hits[1].cost == 14);
        CHECK(result.horizon == (bound ? 13 : 15));
        CHECK(result.flags == (bound ? ba::ALN_METH_BIND_BEST : 0));
    }
    // The -m work bound ends the search between two flushes: complete only below the last
    // boundary it flushed, whatever its score cut.
    reset(11);
    row(0, 11);
    result.flags = ba::ALN_METH_BIND_M;
    slot.flushed_score = 12;
    for (auto &o : result.occ) o.pos = o.alignment.rb;
    ba::aln_meth_slot_finish(&slot);
    CHECK(result.horizon == 12);
    CHECK(result.flags == ba::ALN_METH_BIND_M);
    slot.flushed_score = -1;
    // A window row dropped as unrepresentable within the score cut: complete only below its cost,
    // and the generator is incomplete (its flags reach the main search's audit).
    reset(11);
    row(0, 11);
    result.n_unrepresentable = 1;
    slot.unrep_cost = 13;
    for (auto &o : result.occ) o.pos = o.alignment.rb;
    ba::aln_meth_slot_finish(&slot);
    CHECK(result.horizon == 13);
    CHECK(result.flags == ba::ALN_METH_BIND_UNREP);
    // Past the score cut (14) it leaves the horizon at the cut.
    reset(11);
    row(0, 11);
    result.n_unrepresentable = 1;
    slot.unrep_cost = 20;
    for (auto &o : result.occ) o.pos = o.alignment.rb;
    ba::aln_meth_slot_finish(&slot);
    CHECK(result.horizon == 15);
    CHECK(result.flags == 0);
    slot.unrep_cost = INT64_MAX;
    free(opt);
}

TEST_CASE("aln_meth: an ALT-window generator seeded with an upper bound takes its cuts from the seed")
{
    // The seed is an upper bound on the read's final best known before the generator's search
    // (aln_meth_slot_t::cap_best). The generator starts from it as from a row of its own: its score
    // cut, K(B) and horizon use min(seed, own best), and its boundary runs before it has a row.
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"aln_meth_gen_seed"};
    const std::string fq = write_fq_in(tmp.path(), "gen-seed.fq", {conv(ref().c1.substr(500, 50), 'C', 'T')});
    // Scoped owners, so that a failing REQUIRE still releases the FASTQ handle, the reads, the
    // original reference and the options (each release is null-safe).
    struct input_owner_t { ba::bwa_seqio_t *p; ~input_owner_t() { if (p) ba::bwa_seq_close(p); } } input_owner{ba::bwa_seq_open(fq.c_str())};
    ba::bwa_seqio_t *input = input_owner.p;
    REQUIRE(input != nullptr);
    int n = 0;
    struct reads_owner_t { ba::bwa_seq_t *p; const int &n; ~reads_owner_t() { ba::bwa_free_read_seq(n, p); } } reads_owner{ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0), n};
    ba::bwa_seq_t *reads = reads_owner.p;
    REQUIRE(n == 1);
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    struct ref_owner_t { ba::aln_meth_ref_t *p; ~ref_owner_t() { ba::aln_meth_ref_free(p); } } ref_owner{&mr};
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    std::unique_ptr<ba::gap_opt_t, decltype(&free)> opt_owner(ba::gap_init_opt(), &free);
    auto *opt = opt_owner.get(); // M 3, O 11, E 4, gap extensions count as differences
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;
    group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::gap_job_t job = ba::gap_job_t();
    job.opt = *opt;
    ba::aln_meth_slot_t slot;
    slot.grp = &group; slot.job = &job;
    ba::aln_meth_read_t result;
    // Only a generator takes the seed; any other search starts with no best.
    mr.ks_window = 0;
    ba::aln_meth_slot_start(&slot, reads, &result, 0, 5, 0, 6);
    CHECK(slot.cap_best == INT64_MAX);
    CHECK(slot.best == INT64_MAX);
    mr.ks_window = 1;
    ba::aln_meth_slot_start(&slot, reads, &result, 0, 5, 0);
    CHECK(slot.cap_best == INT64_MAX); // no seed: as before
    CHECK(slot.best == INT64_MAX);
    // A row of 50 bases at offset at of contig 0, reverse strand, its CIGAR 50M (a deletion of
    // `at` bases after the first `at % 7 + 1` matches, so every row's CIGAR is its own).
    const auto cigar_of = [](int at) {
        const uint32_t m1 = (uint32_t)(at % 7 + 1);
        return std::vector<uint32_t>{m1 << 4, (uint32_t)at << 4 | 2, (50 - m1) << 4};
    };
    auto row = [&](int64_t cost, int at) {
        ba::aln_meth_occ_t o{};
        o.rid = 0; o.hyp = 1; o.strand = 1; o.cost = cost; o.n_mm = (int)(cost / 3);
        o.alignment.rb = o.pos = mr.bns->anns[0].offset + at;
        o.alignment.re = o.alignment.rb + 50 + at;
        o.alignment.raw_cigar = o.alignment.cigar = cigar_of(at);
        result.occ.push_back(o);
    };
    for (int own : {0, 1}) { // a seed below the generator's own best; then an own best below the seed
        CAPTURE(own);
        ba::aln_meth_slot_start(&slot, reads, &result, 0, 5, 0, 6);
        CHECK(slot.cap_best == 6);
        CHECK(slot.best == 6);
        job.max_diff = 5; job.score_cut = ba::GAP_SCORE_LIMIT - 1;
        // The first entry is a boundary: the cuts apply before any row, from the seed.
        CHECK(ba::aln_meth_needs_flush(&slot, 0) == 0);
        CHECK(job.score_cut == 9);
        CHECK(job.max_diff == 3); // K(6) = (6 + 3) / 3
        // Two rows at the cheapest kept cost, out of position order, then rows past the cut.
        std::vector<int> kept;
        if (own) { // as store_row records rows below the seed
            slot.best = 3; row(3, 150); row(3, 100); kept = {100, 150};
            row(9, 200);
        } else {
            row(9, 250); row(9, 200); kept = {200, 250};
        }
        row(12, 300);
        ba::aln_meth_slot_finish(&slot);
        // Rows within min(seed, own best) + M are kept, and are complete below one past it.
        const int64_t b = own ? 3 : 6;
        CHECK(result.horizon == b + 3 + 1);
        // 9 is past 3 + 3; 12 is past 6 + 3. Each kept row is its own planted locus, in position
        // order, with its own CIGAR.
        REQUIRE(result.hits.size() == kept.size());
        // c1 counts rows at min(seed, own best): none when the seed is below every row
        CHECK(result.c1 == (own ? (int)kept.size() : 0)); CHECK(result.c2 == (own ? 0 : (int)kept.size()));
        for (size_t i = 0; i < kept.size(); ++i) {
            CAPTURE(i);
            const auto &h = result.hits[i];
            CHECK(h.cost == (own ? 3 : 9));
            CHECK(h.rid == 0);
            CHECK(h.strand == 1);
            CHECK(h.hyp == 1);
            CHECK(h.pos == mr.bns->anns[0].offset + kept[i]);
            const uint32_t *c = ba::aln_meth_hit_cigar(result, h);
            CHECK(std::vector<uint32_t>(c, c + h.n_cig) == cigar_of(kept[i]));
        }
    }
    input_owner.p = nullptr;
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: the --known-snvs probe bounds each read's best by a verified row's cost")
{
    // aln_meth_probe_batch searches the exact stratum (converted score 0) only and returns the cost
    // of its cheapest verified row on the original reference: 0 for a read that matches with free
    // conversions; M for a read C over a reference T (exact once converted, a mismatch on the
    // original); none for a read whose every row needs a difference in converted space. Two exact
    // rows of one read keep the cheaper: the cap_choice read with its C matches one locus exactly
    // and the other C over a reference T (cost M), so its bound is 0 whichever the probe meets first.
    namespace ba = bwa_aln;
    const std::string f = ref().c1.substr(500, 50);
    const std::string exact = conv(f, 'C', 'T');
    int t = -1;
    for (int i = 5; i < 45 && t < 0; ++i) if (f[i] == 'T') t = i;
    REQUIRE(t >= 0);
    std::string c_over_t = exact;
    c_over_t[t] = 'C';
    std::string mism = exact;
    mism[25] = mism[25] == 'A' ? 'G' : 'A';
    const std::string two_rows = ref().c10.substr(250, 50);
    REQUIRE(two_rows == ref().cap_read.substr(0, 20) + "C" + ref().cap_read.substr(21));
    bwa_tests::TempDir tmp{"aln_meth_probe"};
    const std::string fq = write_fq_in(tmp.path(), "probe.fq", {exact, c_over_t, mism, two_rows});
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    // Scoped owners, so that a failing REQUIRE still releases the BWT adapter, the original
    // reference, the options, the FASTQ handle and the reads (each release is null-safe).
    struct bwt_owner_t { ba::bwt_t *p; ~bwt_owner_t() { ba::bwt_destroy(p); } } bwt_owner{ba::bwt_from_fmi(&fmi)};
    auto *bwt = bwt_owner.p;
    ba::aln_meth_ref_t mr;
    struct ref_owner_t { ba::aln_meth_ref_t *p; ~ref_owner_t() { ba::aln_meth_ref_free(p); } } ref_owner{&mr};
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    std::unique_ptr<ba::gap_opt_t, decltype(&free)> opt_owner(ba::gap_init_opt(), &free);
    auto *opt = opt_owner.get(); // M 3
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    struct input_owner_t { ba::bwa_seqio_t *p; ~input_owner_t() { if (p) ba::bwa_seq_close(p); } } input_owner{ba::bwa_seq_open(fq.c_str())};
    ba::bwa_seqio_t *input = input_owner.p;
    REQUIRE(input != nullptr);
    int n = 0;
    struct reads_owner_t { ba::bwa_seq_t *p; const int &n; ~reads_owner_t() { ba::bwa_free_read_seq(n, p); } } reads_owner{ba::bwa_read_seq(input, 4, &n, BWA_MODE_COMPREAD, 0), n};
    ba::bwa_seq_t *reads = reads_owner.p;
    REQUIRE(n == 4);
    std::vector<int64_t> upper(4, -1);
    ba::aln_meth_probe_batch(bwt, &mr, &mo, n, reads, opt, 1, 1, 0, upper.data());
    CHECK(upper[0] == 0);
    CHECK(upper[1] == 3);
    CHECK(upper[2] == INT64_MAX);
    CHECK(upper[3] == 0);
    input_owner.p = nullptr;
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: the CIGAR byte cap retains an incomplete placement and the next read still maps")
{
    namespace ba = bwa_aln;
    const std::string fq = write_fq("cigar-cap.fq", std::vector<std::string>(2, conv(ref().c1.substr(500, 50), 'C', 'T')));
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 2, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(reads != nullptr);
    REQUIRE(n == 2);
    const std::string prefix = ref().fa + ".meth";
    FMI_search fmi(prefix.c_str());
    fmi.load_index(false, 1);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::gap_opt_t *opt = ba::gap_init_opt();
    opt->mode |= BWA_MODE_NONSTOP; // keep the gapped competitor eligible past best + M
    ba::aln_meth_group_t group;
    group.bwt = bwt; group.ref = &mr; group.mo = &mo; group.opt = opt;
    group.n_slots = 1; group.slot.resize(1);
    ba::gap_slot_core_t core = {};
    group.cores = &core;
    auto &slot = group.slot[0];
    slot.grp = &group; slot.job = &core.job;
    ba::aln_meth_read_t results[2];
    ba::aln_meth_slot_start(&slot, reads, results, 0, 3, 1);
    bwtint_t row = (bwtint_t)-1;
    for (bwtint_t k = 0; k <= bwt->seq_len; ++k) {
        int strand = 0;
        const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, ba::bwt_sa(bwt, k), 50, &strand);
        if (pos != (bwtint_t)-1 && strand == 0 && bns_pos2rid(mr.conv_bns, pos) == 1 &&
            pos == (bwtint_t)(mr.conv_bns->anns[1].offset + 500)) { row = k; break; }
    }
    REQUIRE(row < bwt->seq_len);
    // Seed the existing counter rather than allocating 64 MiB. An exact 50M candidate owns
    // one raw and one display operation (8 bytes); these are the adjacent byte boundaries.
    uint64_t remaining = 8;
    SUBCASE("one byte below the cap") { remaining = 9; }
    SUBCASE("exactly at the cap") { remaining = 8; }
    SUBCASE("one byte over the cap, without a retained placement") { remaining = 7; }
    const uint64_t cap = 64ULL << 20;
    slot.alignment_bytes = cap - remaining;
    ba::gap_entry_t exact = {}, longer = {};
    longer.n_del = longer.n_gapo = 1;
    longer.last_diff_pos = (int)ALN_METH_GAP(49, 1, 1); // leading reference deletion
    ba::aln_meth_hit(&slot, &exact, row, row);
    core.state = ba::GAP_SLOT_PARKED;
    ba::aln_meth_flush_parked(&group);
    const bool retained = remaining >= 8;
    if (retained) {
        CHECK(results[0].flags == 0);
        CHECK(slot.stop == 0);
        CHECK(slot.alignment_bytes == cap - remaining + 8);
        REQUIRE(results[0].occ.size() == 1);
        // Overflow on the first row of an interval: do not process its later rows or the
        // next pending interval once the cap binds.
        ba::aln_meth_hit(&slot, &longer, row, row + 1);
        ba::aln_meth_hit(&slot, &longer, row, row);
        core.state = ba::GAP_SLOT_PARKED;
        const size_t windows_before = slot.windows.size();
        const long wrong_before = results[0].n_wrong_copy, rescored_before = results[0].n_rescored;
        ba::aln_meth_flush_parked(&group);
        // Exactly one row was scored after the cap bound, and it is the interval's first (row):
        // its window, at the leading deletion's start (the reference base before 500), is the
        // last one inserted. A later row of the same located group, or the group scored in another
        // order, would add a window or a wrong-copy row, or leave another window last.
        CHECK(slot.windows.size() - windows_before == 1);
        CHECK(results[0].n_wrong_copy == wrong_before);
        CHECK(results[0].n_rescored == rescored_before + 1);
        REQUIRE(slot.windows.size() > 0);
        CHECK(slot.windows.key.back().rb == (int64_t)mr.bns->anns[0].offset + 499);
        CHECK(slot.windows.key.back().re == (int64_t)mr.bns->anns[0].offset + 550);
    }
    CHECK(results[0].flags == ba::ALN_METH_BIND_CIGAR);
    CHECK(slot.stop == ba::ALN_METH_STOP_CIGAR);
    // Both SA values of the overflowing two-row interval were looked up before scoring stopped.
    CHECK(results[0].n_lookups == (retained ? 3 : 1));
    CHECK(slot.pend.empty());
    // A read stopped by the CIGAR budget must not even visit later ALT-window candidates.
    ba::aln_meth_extra_t extra;
    extra.rows = {{0, 0, 1, 600, 600 + ALN_MAX_READ_LEN + 1}};
    slot.extra = &extra;
    ba::aln_meth_slot_finish(&slot);
    CHECK(results[0].n_unrepresentable == 0);
    CHECK((results[0].main >= 0) == retained);
    if (retained) {
        CHECK(results[0].hits[results[0].main].pos == 500);
        CHECK(results[0].hits[results[0].main].strand == 0);
    }
    // Reuse the same slot for a later read: the cap and stop state belong to one read only.
    slot.extra = nullptr;
    ba::aln_meth_slot_start(&slot, reads + 1, results + 1, 1, 3, 1);
    CHECK(slot.stop == 0);
    CHECK(slot.alignment_bytes == 0);
    ba::aln_meth_hit(&slot, &exact, row, row);
    core.state = ba::GAP_SLOT_PARKED;
    ba::aln_meth_flush_parked(&group);
    ba::aln_meth_slot_finish(&slot);
    REQUIRE(results[1].main >= 0);
    CHECK(results[1].flags == 0);
    ba::bwase_initialize();
    ba::aln_meth_finish_se(&mr, &mo, opt, 3, 2, reads, results);
    CHECK((int)reads[0].mapQ == 0);
    CHECK((int)reads[0].c1 == 0);
    CHECK((int)reads[0].c2 == 0);
    CHECK(reads[0].n_multi == 0);
    CHECK((int)reads[1].type == BWA_TYPE_UNIQUE);
    CHECK((int)reads[1].mapQ > 0);
    kstring_t text = {0, 0, nullptr};
    ba::aln_meth_print_sam1(&text, &mr, &mo, reads, results, 1, nullptr, BWA_MODE_COMPREAD, 30);
    const std::string record(text.s, text.l);
    free(text.s);
    CHECK(record.find(retained ? "r0\t0\tc1\t501\t0\t50M\t" : "r0\t4\t*\t0\t0\t*\t") == 0);
    CHECK(record.find("X0:i:") == std::string::npos);
    CHECK(record.find("X1:i:") == std::string::npos);
    CHECK(record.find("XA:Z:") == std::string::npos);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
    free(opt);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: a CIGAR stop survives the lookup budget ending the same flush")
{
    namespace ba = bwa_aln;
    const std::string fq = write_fq("cigar-lookup-cap.fq", {conv(ref().c1.substr(500, 50), 'C', 'T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(reads != nullptr);
    REQUIRE(n == 1);
    const std::string prefix = ref().fa + ".meth";
    FMI_search fmi(prefix.c_str());
    fmi.load_index(false, 1);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    mo.p_best = 1; mo.p_second = 0; // one genomic lookup fits the budget
    ba::gap_opt_t *opt = ba::gap_init_opt();
    ba::aln_meth_group_t group;
    group.bwt = bwt; group.ref = &mr; group.mo = &mo; group.opt = opt;
    group.n_slots = 1; group.slot.resize(1);
    ba::gap_slot_core_t core = {};
    group.cores = &core;
    auto &slot = group.slot[0];
    slot.grp = &group; slot.job = &core.job;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 1);
    slot.cert = 0; // a --known-snvs read (ALT-window candidates) takes no certificates: no cut
    // As under --known-snvs, every row's window key is kept (resolve_located): an empty site set.
    ba::ks_sites_t no_sites;
    no_sites.by_contig.assign(mr.bns->n_seqs, {});
    mr.known_snvs = &no_sites;
    bwtint_t row = (bwtint_t)-1;
    for (bwtint_t k = 0; k <= bwt->seq_len; ++k) {
        int strand = 0;
        const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, ba::bwt_sa(bwt, k), 50, &strand);
        if (pos != (bwtint_t)-1 && strand == 0 && bns_pos2rid(mr.conv_bns, pos) == 1 &&
            pos == (bwtint_t)(mr.conv_bns->anns[1].offset + 500)) { row = k; break; }
    }
    REQUIRE(row < bwt->seq_len);
    // The one looked-up row's 8-byte alignment overflows the CIGAR budget, and the interval's
    // second row is past the lookup budget: both budgets end this flush.
    slot.alignment_bytes = (64ULL << 20) - 7;
    ba::gap_entry_t exact = {};
    ba::aln_meth_hit(&slot, &exact, row, row + 1);
    core.state = ba::GAP_SLOT_PARKED;
    ba::aln_meth_flush_parked(&group);
    CHECK(result.n_lookups == 1);
    CHECK(result.flags == (ba::ALN_METH_BIND_CIGAR | ba::ALN_METH_BIND_BEST));
    // The CIGAR stop is final: the lookup stop must not replace it.
    CHECK(slot.stop == ba::ALN_METH_STOP_CIGAR);
    // So a pending ALT-window candidate is not resolved past the CIGAR budget.
    ba::aln_meth_extra_t extra;
    extra.rows = {{0, 0, 1, 600, 600 + ALN_MAX_READ_LEN + 1}};
    slot.extra = &extra;
    ba::aln_meth_slot_finish(&slot);
    CHECK(result.n_unrepresentable == 0);
    CHECK(slot.windows.size() == 1); // only the looked-up row's window
    CHECK(result.main == -1);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
    free(opt);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: the cross-slot SA plan changes no flush's lookups, stops, rows or draws")
{
    // aln_meth_flush_parked looks up the rows of every parked non-certificate slot in one batch
    // (its plan), then resolves slot by slot as without it. Each case runs the same flushes with the
    // plan on and forced off (aln_meth_flush_plan_enable) and compares every read's state, and checks
    // which hits the plan held and served (entries, rows, hits copied from it, per flush).
    namespace ba = bwa_aln;
    // Two converted copies, each indexed in both orientations: 64 bases give 257 SA rows.
    bwa_tests::TempDir tmp{"aln_meth_flush_plan"};
    const std::string fa = tmp.unique_file(), query = "G" + std::string(31, 'A');
    REQUIRE(aln_test::write_test_fasta(fa, {{"locus", query + std::string(32, 'G')}}));
    std::vector<std::string> args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &s : args) argv.push_back(&s[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    FMI_search fmi((fa + ".meth").c_str()); fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false); // private index: no shm attach, no seed-jump table
    // Scoped owners, so that a failing REQUIRE still releases the BWT adapter, the original
    // reference, the reads and the FASTQ handle (each release is null-safe).
    struct bwt_owner_t { ba::bwt_t *p; ~bwt_owner_t() { ba::bwt_destroy(p); } } bwt_owner{ba::bwt_from_fmi(&fmi)};
    auto *bwt = bwt_owner.p;
    ba::aln_meth_ref_t mr;
    struct ref_owner_t { ba::aln_meth_ref_t *p; ~ref_owner_t() { ba::aln_meth_ref_free(p); } } ref_owner{&mr};
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    REQUIRE(bwt->seq_len == 256);
    bwtint_t known = (bwtint_t)-1;
    for (bwtint_t k = 0; k <= bwt->seq_len; ++k) {
        int strand = 0;
        const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, ba::bwt_sa(bwt, k), 32, &strand);
        if (pos == (bwtint_t)mr.conv_bns->anns[1].offset && !strand) known = k;
    }
    REQUIRE(known != (bwtint_t)-1);
    // The second read deletes one A from the planted forward window G A^31 G (33 bases).
    const std::string gapped_query = "G" + std::string(30, 'A') + "G";
    const auto fq = write_fq_in(tmp.path(), "reads.fq", {query, gapped_query});
    // input_owner closes the FASTQ unless the success path below has closed it and checked the result
    struct input_owner_t { ba::bwa_seqio_t *p; ~input_owner_t() { if (p) ba::bwa_seq_close(p); } } input_owner{ba::bwa_seq_open(fq.c_str())};
    auto *input = input_owner.p; int n = 0;
    REQUIRE(input != nullptr);
    struct reads_owner_t { ba::bwa_seq_t *p; const int &n; ~reads_owner_t() { ba::bwa_free_read_seq(n, p); } } reads_owner{ba::bwa_read_seq(input, 2, &n, BWA_MODE_COMPREAD, 0), n};
    auto *reads = reads_owner.p;
    REQUIRE(reads != nullptr);
    REQUIRE(n == 2);
    // The read slot i searches (the exact query unless a case gives slots different reads).
    std::function<ba::bwa_seq_t *(int)> read_of = [&](int) { return reads; };
    struct restore_t { ~restore_t() { bwa_aln::aln_meth_flush_plan_enable = 1; } } restore;

    // One run's group: n_slots slots over the query read, the ordinary lookup budget, the
    // certificate cap and -R (max_top2) given.
    struct Run {
        ba::gap_opt_t *opt = ba::gap_init_opt();
        ba::aln_meth_opt_t mo;
        ba::aln_meth_group_t group;
        std::vector<ba::gap_slot_core_t> cores;
        std::vector<ba::aln_meth_read_t> res;
        std::vector<std::array<size_t, 3>> plans; // per flush: plan entries, plan rows, hits served
        ~Run() { free(opt); }
    };
    using Plans = std::vector<std::array<size_t, 3>>;
    struct Spec { int ordinary, full, top2, n_slots; };
    // flush(parked, limits): limits[i] is the lookup limit the plan must cache for slot i, -1 for a
    // slot it does not plan (not parked, a certificate slot or a stopped one). With the plan off
    // every slot must read -1.
    using Script = std::function<void(Run &, std::function<void(int, bool)>, std::function<void(int, bwtint_t, bwtint_t, int, bool)>,
                                      std::function<void(std::vector<int>, std::vector<int64_t>)>)>;
    // A copy of each slot's read and search state, owned after Run's slots have been destroyed. The
    // comparison below lists aln_meth_occ_t, aln_meth_read_t and aln_meth_cert_counts_t members by
    // hand: a member added to one of them must be added here too. The read's vectors that only a
    // finished read fills (hits, cig, blind_rows, blind_alt, blind_ties, copy_draw) are compared by
    // size: a flush leaves them empty.
    struct Snap {
        ba::aln_meth_read_t read;
        int stop;
        std::vector<bwtint_t> sa_rows;
        uint64_t perm_rng, rng, alignment_bytes;
        size_t windows;
        ba::aln_meth_cert_counts_t cert_counts;
    };
    auto check_occurrences = [](const std::vector<ba::aln_meth_occ_t> &a, const std::vector<ba::aln_meth_occ_t> &b) {
        REQUIRE(a.size() == b.size());
        for (size_t j = 0; j < a.size(); ++j) {
            CAPTURE(j);
            const auto &x = a[j], &y = b[j];
            CHECK(x.pos == y.pos); CHECK(x.rid == y.rid); CHECK(x.strand == y.strand); CHECK(x.hyp == y.hyp);
            CHECK(x.n_mm == y.n_mm); CHECK(x.n_gapo == y.n_gapo); CHECK(x.n_gape == y.n_gape);
            CHECK(x.n_ins == y.n_ins); CHECK(x.n_del == y.n_del); CHECK(x.n_conv == y.n_conv);
            CHECK(x.n_mirror == y.n_mirror); CHECK(x.alt == y.alt); CHECK(x.ks_site == y.ks_site);
            CHECK(x.drawn == y.drawn); CHECK(x.cost == y.cost);
            CHECK(x.alignment.rb == y.alignment.rb); CHECK(x.alignment.re == y.alignment.re);
            CHECK(x.alignment.reward == y.alignment.reward); CHECK(x.alignment.band == y.alignment.band);
            CHECK(x.alignment.raw_cigar == y.alignment.raw_cigar); CHECK(x.alignment.cigar == y.alignment.cigar);
        }
    };
    auto run = [&](int plan_on, const Spec &spec, const Script &script, Plans *plans) {
        ba::aln_meth_flush_plan_enable = plan_on;
        Run r;
        r.opt->s_mm = 1; r.opt->s_gapo = 3; r.opt->s_gape = 1;
        r.opt->max_diff = 5; r.opt->max_top2 = spec.top2;
        ba::aln_meth_opt_finish(&r.mo);
        r.mo.p_best = spec.ordinary; r.mo.p_second = 0; r.mo.cert_budget = spec.full;
        r.group.opt = r.opt; r.group.mo = &r.mo; r.group.ref = &mr; r.group.bwt = bwt;
        r.group.n_slots = spec.n_slots; r.group.slot.resize(spec.n_slots);
        r.cores.assign(spec.n_slots, ba::gap_slot_core_t{}); r.group.cores = r.cores.data();
        r.res.resize(spec.n_slots);
        auto start = [&](int i, bool cert) {
            auto &core = r.cores[i];
            core.job.opt = *r.opt; core.job.max_diff = 5; core.job.score_cut = INT_MAX;
            auto &slot = r.group.slot[i]; slot.grp = &r.group; slot.job = &core.job;
            ba::aln_meth_slot_start(&slot, read_of(i), &r.res[i], i, 5, 0);
            if (cert) REQUIRE(slot.cert);
            else no_cuts(slot);
        };
        // a hit on rows [k, l] at converted score `score`, along the exact path or a one-base deletion's
        auto hit = [&](int i, bwtint_t k, bwtint_t l, int score, bool gapped) {
            ba::gap_entry_t e = {};
            e.n_mm = score;
            if (gapped) { e.n_del = e.n_gapo = 1; e.last_diff_pos = (int)ALN_METH_GAP(30, 1, 1); }
            ba::aln_meth_hit(&r.group.slot[i], &e, k, l);
        };
        auto flush = [&](std::vector<int> parked, std::vector<int64_t> limits) {
            REQUIRE(limits.size() == (size_t)spec.n_slots);
            for (int i = 0; i < spec.n_slots; ++i) r.cores[i].state = ba::GAP_SLOT_SEARCH;
            for (int i : parked) r.cores[i].state = ba::GAP_SLOT_PARKED;
            const size_t before = r.group.flush_plan_hits;
            ba::aln_meth_flush_parked(&r.group);
            // every core is back in the search before the next flush resets it
            for (int i = 0; i < spec.n_slots; ++i) {
                CAPTURE(i);
                CHECK(r.cores[i].state == ba::GAP_SLOT_SEARCH);
            }
            CHECK(r.group.flush_limits == (plan_on ? limits : std::vector<int64_t>(spec.n_slots, -1)));
            r.plans.push_back({r.group.flush_plan.size(), r.group.flush_rows.size(), r.group.flush_plan_hits - before});
        };
        script(r, start, hit, flush);
        std::vector<Snap> out;
        for (int i = 0; i < spec.n_slots; ++i) {
            const auto &x = r.group.slot[i];
            const auto &q = r.res[i];
            out.push_back({q, x.stop, x.sa_rows, x.perm_rng, x.rng, x.alignment_bytes,
                           x.windows.size(), x.cert_counts});
        }
        *plans = r.plans;
        return out;
    };
    // Runs a case both ways: the same state, a plan only with it on, and the plan held/served as given.
    auto check = [&](const Spec &spec, const Script &script, const Plans &want) {
        Plans on, off;
        const auto a = run(1, spec, script, &on), b = run(0, spec, script, &off);
        REQUIRE(a.size() == b.size());
        for (size_t i = 0; i < a.size(); ++i) {
            CAPTURE(i);
            const auto &x = a[i].read, &y = b[i].read;
            CHECK(x.n_lookups == y.n_lookups); CHECK(x.n_flushes == y.n_flushes);
            CHECK(x.n_wrong_copy == y.n_wrong_copy); CHECK(x.n_rescored == y.n_rescored);
            CHECK(x.n_unrepresentable == y.n_unrepresentable);
            CHECK(x.n_over_diff == y.n_over_diff); CHECK(x.n_over_seed == y.n_over_seed);
            CHECK(x.n_wide == y.n_wide); CHECK(x.n_wide_rows == y.n_wide_rows);
            CHECK(x.n_wide_cert == y.n_wide_cert); CHECK(x.n_wide_done == y.n_wide_done);
            CHECK(x.flags == y.flags); CHECK(x.horizon == y.horizon); CHECK(x.cert == y.cert);
            CHECK(x.main == y.main); CHECK(x.c1 == y.c1); CHECK(x.c2 == y.c2); CHECK(x.hyp == y.hyp);
            CHECK(x.n_conv_moved == y.n_conv_moved); CHECK(x.conv_gap == y.conv_gap); CHECK(x.audit == y.audit);
            CHECK(x.ks_site == y.ks_site); CHECK(x.blind_best == y.blind_best);
            CHECK(x.blind_c1 == y.blind_c1); CHECK(x.blind_c2 == y.blind_c2); CHECK(x.blind_main == y.blind_main);
            CHECK(x.blind_place_pos == y.blind_place_pos); CHECK(x.blind_place_strand == y.blind_place_strand);
            CHECK(x.blind_place_mapq == y.blind_place_mapq); CHECK(x.blind_partial == y.blind_partial);
            CHECK(x.blind_incomplete == y.blind_incomplete); CHECK(x.blind_cut == y.blind_cut);
            CHECK(x.blind_ceiling == y.blind_ceiling); CHECK(x.blind_cap == y.blind_cap); CHECK(x.yq == y.yq);
            CHECK(x.hits.size() == y.hits.size()); CHECK(x.cig == y.cig);
            CHECK(x.blind_rows.size() == y.blind_rows.size()); CHECK(x.blind_alt.size() == y.blind_alt.size());
            CHECK(x.blind_ties.size() == y.blind_ties.size()); CHECK(x.copy_draw.size() == y.copy_draw.size());
            check_occurrences(x.occ, y.occ);
            check_occurrences(x.mirror_rows, y.mirror_rows);
            CHECK(a[i].stop == b[i].stop); CHECK(a[i].sa_rows == b[i].sa_rows);
            CHECK(a[i].perm_rng == b[i].perm_rng); CHECK(a[i].rng == b[i].rng);
            CHECK(a[i].alignment_bytes == b[i].alignment_bytes); CHECK(a[i].windows == b[i].windows);
            const auto &u = a[i].cert_counts, &v = b[i].cert_counts;
            CHECK(u.best == v.best); CHECK(u.ceiling == v.ceiling); CHECK(u.cut == v.cut);
            CHECK(u.c1 == v.c1); CHECK(u.worse == v.worse); CHECK(u.fewest == v.fewest);
            CHECK(u.only_mm == v.only_mm); CHECK(u.n_occ == v.n_occ); CHECK(u.ready == v.ready);
            CHECK(u.gape == v.gape); CHECK(u.nb == v.nb);
        }
        CHECK(on == want);
        CHECK(off == Plans(want.size(), {0, 0, 0}));
        return a;
    };
    using St = std::function<void(int, bool)>;
    using Ht = std::function<void(int, bwtint_t, bwtint_t, int, bool)>;
    using Fl = std::function<void(std::vector<int>, std::vector<int64_t>)>;
    const int64_t bind = ba::ALN_METH_BIND_ROWS;

    SUBCASE("unique reads: one batch serves every slot's rows") {
        const auto s = check({40, 100, 30, 2}, [&](Run &, St start, Ht hit, Fl flush) {
            start(0, false); start(1, false);
            hit(0, known, known, 0, false);
            hit(1, 20, 21, 0, false);
            flush({0, 1}, {40, 40});
        }, {{2, 3, 2}});
        CHECK(s[0].read.n_lookups == 1);
        CHECK(s[1].read.n_lookups == 2);
        CHECK(!s[0].read.occ.empty()); // the read's own placement
    }
    SUBCASE("a planted deletion retains its full occurrence and owned CIGAR beside another read's rows") {
        // Slot 0 searches the gapped read, slot 1 the exact one on other rows: the two slots' plan
        // entries hold different rows, so serving one slot another's entry changes its state.
        read_of = [&](int i) { return i == 0 ? reads + 1 : reads; };
        std::string planted = query + "G";
        planted.erase(1, 1);
        REQUIRE(planted == gapped_query);
        bwtint_t deletion_row = (bwtint_t)-1;
        for (bwtint_t k = 0; k <= bwt->seq_len; ++k) {
            int strand = 0;
            const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, ba::bwt_sa(bwt, k), 33, &strand);
            if (pos == (bwtint_t)mr.conv_bns->anns[1].offset && !strand && bns_pos2rid(mr.conv_bns, pos) == 1)
                deletion_row = k;
        }
        REQUIRE(deletion_row != (bwtint_t)-1);
        const auto s = check({40, 100, 30, 2}, [&](Run &, St start, Ht hit, Fl flush) {
            start(0, false); start(1, false);
            hit(0, deletion_row, deletion_row, 0, true);
            hit(1, 20, 21, 0, false);
            flush({0, 1}, {40, 40});
        }, {{2, 3, 2}});
        CHECK(s[1].read.n_lookups == 2);
        const std::vector<uint32_t> expected_cigar{1u << 4, 1u << 4 | 2u, 31u << 4};
        {
            const auto &slot = s[0];
            REQUIRE(slot.read.occ.size() == 1);
            const auto &o = slot.read.occ.front();
            REQUIRE(o.rid == 0); REQUIRE(o.hyp == 1); REQUIRE(o.strand == 0);
            REQUIRE(o.pos == 0); REQUIRE(o.alignment.rb == 0); REQUIRE(o.alignment.re == 33);
            REQUIRE(o.n_gapo == 1); REQUIRE(o.n_del == 1); REQUIRE(o.n_gape == 0); REQUIRE(o.n_ins == 0);
            REQUIRE(o.n_mm == 0); REQUIRE(o.n_conv == 0); REQUIRE(o.cost == 3);
            REQUIRE(o.alignment.raw_cigar == expected_cigar); REQUIRE(o.alignment.cigar == expected_cigar);
            CHECK(slot.read.n_lookups == 1); CHECK(slot.read.n_rescored == 1);
            CHECK(slot.read.n_unrepresentable == 0); CHECK(slot.read.flags == 0); CHECK(slot.stop == 0);
        }
    }
    SUBCASE("a later flush replays each cached interval's own rows, not an earlier interval's") {
        // Slot 0 searches the gapped read. The first flush caches two intervals; the second flush
        // reaches the deletion's row again along the exact path, so it reads that row from the cache.
        // The oracle caches the same intervals in the other order, so the replayed interval sits at
        // the start of the cache there: a replay that read another interval's rows would differ.
        read_of = [&](int) { return reads + 1; };
        bwtint_t deletion_row = (bwtint_t)-1;
        for (bwtint_t k = 0; k <= bwt->seq_len; ++k) {
            int strand = 0;
            const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, ba::bwt_sa(bwt, k), 33, &strand);
            if (pos == (bwtint_t)mr.conv_bns->anns[1].offset && !strand && bns_pos2rid(mr.conv_bns, pos) == 1)
                deletion_row = k;
        }
        REQUIRE(deletion_row != (bwtint_t)-1);
        const bwtint_t other = deletion_row < 128 ? 200 : 20; // a two-row interval away from it
        auto replay = [&](bool deletion_first) {
            return check({40, 100, 30, 1}, [&](Run &, St start, Ht hit, Fl flush) {
                start(0, false);
                if (!deletion_first) hit(0, other, other + 1, 0, false);
                hit(0, deletion_row, deletion_row, 0, true);
                if (deletion_first) hit(0, other, other + 1, 0, false);
                flush({0}, {40});
                hit(0, deletion_row, deletion_row, 0, false); // cached: no lookup, nothing planned
                flush({0}, {40});
            }, {{2, 3, 2}, {0, 0, 0}});
        };
        const auto a = replay(false), b = replay(true);
        const auto &x = a[0].read, &y = b[0].read;
        CHECK(x.n_lookups == 3); CHECK(y.n_lookups == 3);
        CHECK(x.n_wrong_copy == y.n_wrong_copy); CHECK(x.n_rescored == y.n_rescored);
        CHECK(x.n_unrepresentable == y.n_unrepresentable); CHECK(x.flags == y.flags);
        CHECK(a[0].windows == b[0].windows); CHECK(a[0].stop == b[0].stop);
        auto key = [](const std::vector<ba::aln_meth_occ_t> &v) {
            // the full occurrence record, sorted: the two orders may list the occurrences differently
            std::vector<std::tuple<bwtint_t, int, int, int, std::vector<int64_t>, int64_t, int64_t, int64_t, std::vector<uint32_t>, std::vector<uint32_t>>> out;
            for (const auto &o : v)
                out.emplace_back(o.pos, (int)o.rid, (int)o.strand, (int)o.hyp,
                                 std::vector<int64_t>{o.n_mm, o.n_gapo, o.n_gape, o.n_ins, o.n_del, o.n_conv,
                                                      o.n_mirror, o.alt, o.ks_site, o.drawn, (int64_t)o.alignment.reward},
                                 o.cost, (int64_t)o.alignment.rb, (int64_t)o.alignment.re,
                                 o.alignment.raw_cigar, o.alignment.cigar);
            std::sort(out.begin(), out.end());
            return out;
        };
        CHECK(!x.occ.empty());
        CHECK(key(x.occ) == key(y.occ));
        CHECK(key(x.mirror_rows) == key(y.mirror_rows));
        // Independently of the order, the planted rows themselves. The first flush scores the
        // deletion's row along its gapped path: G A^30 G over the forward window G A^31 G at start
        // 0 (1M1D31M, one gap open, cost 3). The second flush scores the same cached row along the
        // exact path, which places the 32 bases one later: G A^30 G over A^31 G at start 1 (32M,
        // one mismatch, the first base, cost 1). Only the replay of the cached row adds that row,
        // so a replay that skipped the cache hit would leave the deletion alone.
        const std::vector<uint32_t> deletion_cigar{1u << 4, 1u << 4 | 2u, 31u << 4}, exact_cigar{32u << 4};
        for (const auto *r : {&x, &y}) {
            REQUIRE(r->occ.size() == 2);
            auto at = [&](bwtint_t pos) {
                return std::find_if(r->occ.begin(), r->occ.end(), [&](const ba::aln_meth_occ_t &o) {
                    return o.rid == 0 && o.hyp == 1 && o.strand == 0 && o.pos == pos;
                });
            };
            const auto d = at(0), e = at(1);
            REQUIRE(d != r->occ.end());
            CHECK(d->cost == 3); CHECK(d->n_mm == 0); CHECK(d->n_gapo == 1); CHECK(d->n_del == 1);
            CHECK(d->alignment.rb == 0); CHECK(d->alignment.re == 33);
            CHECK(d->alignment.raw_cigar == deletion_cigar); CHECK(d->alignment.cigar == deletion_cigar);
            REQUIRE(e != r->occ.end());
            CHECK(e->cost == 1); CHECK(e->n_mm == 1); CHECK(e->n_gapo == 0); CHECK(e->n_del == 0);
            CHECK(e->alignment.rb == 1); CHECK(e->alignment.re == 33);
            CHECK(e->alignment.raw_cigar == exact_cigar); CHECK(e->alignment.cigar == exact_cigar);
        }
    }
    SUBCASE("two paths to one uncached interval: planned and counted once") {
        const auto s = check({40, 100, 30, 1}, [&](Run &, St start, Ht hit, Fl flush) {
            start(0, false);
            hit(0, 30, 34, 0, false); hit(0, 30, 34, 0, true); hit(0, 40, 44, 0, false);
            flush({0}, {40});
        }, {{2, 10, 2}});
        CHECK(s[0].read.n_lookups == 10);
    }
    SUBCASE("an interval resolved by an earlier flush is not planned") {
        const auto s = check({40, 100, 30, 1}, [&](Run &, St start, Ht hit, Fl flush) {
            start(0, false);
            hit(0, 50, 54, 0, false);
            flush({0}, {40});
            hit(0, 50, 54, 0, true); hit(0, 60, 64, 0, false);
            flush({0}, {40});
        }, {{1, 5, 1}, {1, 5, 1}});
        CHECK(s[0].read.n_lookups == 10);
    }
    SUBCASE("the binding flush plans ALN_METH_BIND_ROWS rows, as it resolves them") {
        const auto s = check({200, 100, 30, 1}, [&](Run &, St start, Ht hit, Fl flush) {
            start(0, false);
            hit(0, 0, 9, 0, false);
            flush({0}, {200});
            hit(0, 20, 29, 0, false); hit(0, 30, 250, 0, false); // 231 rows > the 190 left
            flush({0}, {10 + bind});
        }, {{1, 10, 1}, {2, ba::ALN_METH_BIND_ROWS, 2}});
        CHECK(s[0].read.n_lookups == 10 + ba::ALN_METH_BIND_ROWS);
        CHECK(s[0].read.flags == ba::ALN_METH_BIND_BEST);
        CHECK(s[0].stop == ba::ALN_METH_STOP_LOOKUP);
    }
    SUBCASE("a flush wider than ALN_METH_BIND_ROWS that fits the budget does not bind") {
        // 100 rows fit the 200 left: the limit is the budget, not the binding n_lookups + 64.
        const auto s = check({200, 100, 30, 1}, [&](Run &, St start, Ht hit, Fl flush) {
            start(0, false);
            hit(0, 0, 99, 0, false);
            flush({0}, {200});
        }, {{1, 100, 1}});
        CHECK(s[0].read.n_lookups == 100);
        CHECK(s[0].read.flags == 0);
        CHECK(s[0].stop == 0);
    }
    SUBCASE("no rows left at the limit: nothing planned, the hit binds") {
        const auto s = check({10, 100, 30, 1}, [&](Run &, St start, Ht hit, Fl flush) {
            start(0, false);
            hit(0, 0, 9, 0, false);
            flush({0}, {10}); // fills the budget exactly: no bind
            hit(0, 20, 24, 0, false);
            flush({0}, {10}); // planned, with no rows left: the limit is still cached
        }, {{1, 10, 1}, {0, 0, 0}});
        CHECK(s[0].read.n_lookups == 10);
        CHECK(s[0].read.flags == ba::ALN_METH_BIND_BEST);
    }
    SUBCASE("a CIGAR stop on an early hit: later hits planned, not counted; a stopped slot is not planned") {
        const auto s = check({40, 100, 30, 2}, [&](Run &r, St start, Ht hit, Fl flush) {
            start(0, false); start(1, false);
            // the read's own row overflows the CIGAR budget: the slot stops before its second hit
            r.group.slot[0].alignment_bytes = (64ULL << 20) - 7;
            hit(0, known, known, 0, false); hit(0, 100, 109, 0, false);
            hit(1, 120, 121, 0, false);
            flush({0, 1}, {40, 40});
            hit(0, 130, 134, 0, false); hit(1, 140, 140, 0, false);
            flush({0, 1}, {-1, 40}); // slot 0 stopped: not planned
        }, {{3, 13, 2}, {1, 1, 1}});
        CHECK(s[0].read.n_lookups == 1);
        CHECK(s[0].read.flags == ba::ALN_METH_BIND_CIGAR);
        CHECK(s[0].stop == ba::ALN_METH_STOP_CIGAR);
        CHECK(s[1].read.n_lookups == 3);
    }
    SUBCASE("a certificate slot's wide interval is not planned: its counters and draws are unchanged") {
        // "closed best can still certify": a repeat certificate ends the 257-row interval after 64 rows
        const auto s = check({40, 100, 0, 2}, [&](Run &, St start, Ht hit, Fl flush) {
            start(0, true); start(1, false);
            hit(0, known, known, 0, false); hit(1, 150, 151, 0, false);
            flush({0, 1}, {-1, 40});
            hit(0, 0, bwt->seq_len, 1, false); hit(1, 160, 163, 0, false);
            flush({0, 1}, {-1, 40});
        }, {{1, 2, 1}, {1, 4, 1}});
        CHECK(s[0].read.n_lookups == 65);
        CHECK(s[0].read.n_wide == 1); CHECK(s[0].read.n_wide_rows == 64);
        CHECK(s[0].read.n_wide_cert == 1); CHECK(s[0].read.n_wide_done == 0);
    }
    SUBCASE("a doomed certificate read binds through resolve_in_order without the plan") {
        // "open zero-cost best binds": 257 rows exceed the cap's 99 left, so ALN_METH_BIND_ROWS rows
        const auto s = check({40, 100, 30, 2}, [&](Run &, St start, Ht hit, Fl flush) {
            start(0, true); start(1, false);
            hit(0, known, known, 0, false); hit(1, 170, 172, 0, false);
            flush({0, 1}, {-1, 40});
            hit(0, 0, bwt->seq_len, 0, false); hit(1, 180, 180, 0, false);
            flush({0, 1}, {-1, 40});
        }, {{1, 3, 1}, {1, 1, 1}});
        CHECK(s[0].read.n_lookups == 1 + ba::ALN_METH_BIND_ROWS);
        CHECK(s[0].read.flags == ba::ALN_METH_BIND_BEST);
        CHECK(s[0].read.n_wide == 0); CHECK(s[0].read.n_wide_rows == 0);
        CHECK(s[0].read.n_wide_cert == 0); CHECK(s[0].read.n_wide_done == 0);
    }
    input_owner.p = nullptr;
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: a genomic lookup-budget stop still resolves the ALT-window candidates")
{
    namespace ba = bwa_aln;
    const std::string fq = write_fq("lookup-cap.fq", {conv(ref().c1.substr(500, 50), 'C', 'T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(reads != nullptr);
    REQUIRE(n == 1);
    const std::string prefix = ref().fa + ".meth";
    FMI_search fmi(prefix.c_str());
    fmi.load_index(false, 1);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    mo.p_best = 0; mo.p_second = 0; // no genomic lookup fits the budget
    ba::gap_opt_t *opt = ba::gap_init_opt();
    ba::aln_meth_group_t group;
    group.bwt = bwt; group.ref = &mr; group.mo = &mo; group.opt = opt;
    group.n_slots = 1; group.slot.resize(1);
    ba::gap_slot_core_t core = {};
    group.cores = &core;
    auto &slot = group.slot[0];
    slot.grp = &group; slot.job = &core.job;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_start(&slot, reads, &result, 0, 3, 1);
    slot.cert = 0; // a --known-snvs read (ALT-window candidates) takes no certificates: no cut
    ba::gap_entry_t exact = {};
    ba::aln_meth_hit(&slot, &exact, 0, 0);
    core.state = ba::GAP_SLOT_PARKED;
    ba::aln_meth_flush_parked(&group);
    CHECK(result.flags == ba::ALN_METH_BIND_BEST);
    CHECK(slot.stop == ba::ALN_METH_STOP_LOOKUP);
    CHECK(result.n_lookups == 0);
    CHECK(result.occ.empty());
    // The ALT-window search already found the read's exact window: it is still resolved.
    const int64_t rb = (int64_t)mr.bns->anns[0].offset + 500;
    ba::aln_meth_extra_t extra;
    extra.rows = {{0, 0, 1, rb, rb + 50}};
    slot.extra = &extra;
    ba::aln_meth_slot_finish(&slot);
    CHECK(result.flags == ba::ALN_METH_BIND_BEST);
    REQUIRE(result.main >= 0);
    CHECK(result.hits[result.main].pos == 500);
    CHECK(result.hits[result.main].strand == 0);
    ba::bwase_initialize();
    ba::aln_meth_finish_se(&mr, &mo, opt, 3, 1, reads, &result);
    // Still incomplete: MAPQ 0, no exact X0/X1.
    CHECK((int)reads[0].mapQ == 0);
    CHECK((int)reads[0].c1 == 0);
    CHECK((int)reads[0].c2 == 0);
    kstring_t text = {0, 0, nullptr};
    ba::aln_meth_print_sam1(&text, &mr, &mo, reads, &result, 1, nullptr, BWA_MODE_COMPREAD, 30);
    const std::string record(text.s, text.l);
    free(text.s);
    CHECK(record.find("r0\t0\tc1\t501\t0\t50M\t") == 0);
    CHECK(record.find("X0:i:") == std::string::npos);
    CHECK(record.find("X1:i:") == std::string::npos);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
    free(opt);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}

TEST_CASE("aln_meth: a search without the cut batches pending hits instead of flushing score boundaries")
{
    // Without the stock cuts (-N, a negative penalty, or a --known-snvs read that does not fit an
    // ALT window) the search runs to its -n: it flushes to
    // keep its batch of pending hits bounded, and where the lookup budget binds, never to stop.
    namespace ba=bwa_aln;
    ba::gap_opt_t *opt=ba::gap_init_opt();
    ba::gap_job_t job={}; job.opt=*opt;
    ba::aln_meth_opt_t mo;
    ba::aln_meth_group_t group; group.mo=&mo;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot; slot.grp=&group; slot.job=&job; slot.res=&result;
    REQUIRE(slot.cut==0);
    for (int mode=0;mode<3;++mode) {
        CAPTURE(mode);
        job.opt=*opt; result.flags=0;
        if (mode==1) job.opt.mode|=BWA_MODE_NONSTOP;
        if (mode==2) job.opt.s_gape=-1;
        slot.flushed_score=3;
        slot.pend.clear();
        CHECK_FALSE(ba::aln_meth_needs_flush(&slot,6));
        slot.pend.resize(31);
        CHECK_FALSE(ba::aln_meth_needs_flush(&slot,6));
        slot.pend.resize(32);
        CHECK(ba::aln_meth_needs_flush(&slot,6));
        CHECK(ba::aln_meth_needs_flush(&slot,3));
    }
    // A resumed search without the cut must not apply a boundary, even with a verified best.
    job.opt=*opt; slot.final_flush=slot.stop=0; slot.pend.clear();
    group.opt=opt;
    ba::aln_meth_occ_t best{};
    best.pos=1000; best.rid=0; best.hyp=1; best.strand=0;
    best.alignment.rb=1000; best.alignment.re=1040;
    best.alignment.cigar=best.alignment.raw_cigar={40u<<4};
    result.occ={best}; slot.best=best.cost;
    slot.max_diff=job.max_diff=3;
    job.score_cut=ba::GAP_SCORE_LIMIT-1;
    job.e.info=(uint32_t)opt->s_mm<<21;
    ba::gap_entry_t held={};
    CHECK(ba::aln_meth_resume(&slot,&job,&held)==0);
    CHECK(slot.flushed_score==opt->s_mm);
    CHECK(job.score_cut==ba::GAP_SCORE_LIMIT-1);
    CHECK(job.max_diff==3);
    // Positive control: this same row and boundary really tighten both discovery limits.
    CHECK(ba::aln_meth_boundary(&slot,opt->s_mm)==0);
    CHECK(job.score_cut==opt->s_mm);
    CHECK(job.max_diff==1);
    // An already exhausted lookup budget must be detected at the original boundary,
    // before a later expansion can hit the work cap.
    job.opt.mode|=BWA_MODE_NONSTOP;
    slot.pend.resize(3);
    slot.pend[0].k=10; slot.pend[0].l=11;
    slot.pend[1].k=20; slot.pend[1].l=22;
    slot.pend[2].k=30; slot.pend[2].l=33;
    mo.p_best=9; mo.p_second=0; slot.flushed_score=3;
    CHECK_FALSE(ba::aln_meth_needs_flush(&slot,6));
    result.n_lookups=1; slot.flushed_score=3;
    CHECK(ba::aln_meth_needs_flush(&slot,6));
    CHECK_FALSE(ba::aln_meth_needs_flush(&slot,3));
    result.n_lookups=0; mo.p_best=0; slot.flushed_score=3;
    CHECK(ba::aln_meth_needs_flush(&slot,6));
    free(opt);
}

TEST_CASE("aln_meth: suppressed boundaries do not move lookup-cap detection into a stratum")
{
    namespace ba=bwa_aln;
    auto *opt=ba::gap_init_opt();
    ba::gap_job_t job={}; job.opt=*opt; job.opt.mode|=BWA_MODE_NONSTOP;
    ba::aln_meth_opt_t mo; mo.p_best=1; mo.p_second=0;
    ba::aln_meth_group_t group; group.mo=&mo;
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot; slot.grp=&group; slot.job=&job; slot.res=&result;
    CHECK_FALSE(ba::aln_meth_needs_flush(&slot,0));
    slot.pend.resize(1); slot.pend[0].k=10; slot.pend[0].l=11;
    // The old empty score-zero flush would already have marked this score examined.
    CHECK_FALSE(ba::aln_meth_needs_flush(&slot,0));
    CHECK(ba::aln_meth_needs_flush(&slot,3));
    // The bounded-buffer override remains independent of stratum boundaries.
    slot.pend.resize(32);
    CHECK(ba::aln_meth_needs_flush(&slot,0));
    free(opt);
}

TEST_CASE("aln_meth: mixed seed eligibility and caps survive real slot reuse and final flushing")
{
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str()); fmi.load_index(false,1);
    auto *bwt=ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
    auto *opt=ba::gap_init_opt(); opt->fnr=-1; opt->max_diff=2; opt->seed_len=30;
    std::vector<std::string> queries;
    // Both slot-group sizes (8 and 12) revisit each slot on the opposite side of seed_len.
    for (int i=0;i<40;++i) {
        const int len=(i/4)%2 ? 50 : 20;
        queries.push_back(conv(ref().c1.substr(400+i*3,len),'C','T'));
    }
    const auto fq=write_fq("flush-slot-reuse.fq",queries);
    for (bool nonstop : {false,true}) for (int budget : {1,4596})
        for (int max_entries : {20,2000000}) {
        CAPTURE(nonstop); CAPTURE(budget); CAPTURE(max_entries);
        if (nonstop) opt->mode|=BWA_MODE_NONSTOP;
        else opt->mode&=~BWA_MODE_NONSTOP;
        opt->max_entries=max_entries; mo.p_best=budget; mo.p_second=0;
        auto *input=ba::bwa_seq_open(fq.c_str()); int n=0;
        auto *reads=ba::bwa_read_seq(input,100,&n,BWA_MODE_COMPREAD,0);
        REQUIRE(n==40);
        std::vector<ba::aln_meth_read_t> batch(n);
        ba::aln_dup_state_t dup;
        ba::aln_meth_search_batch(bwt,&mr,&mo,n,reads,opt,1,1,0,1,1000,&dup,batch.data());
        // Fresh single-read groups provide an independent lifecycle reference for reused slots.
        for (int i=0;i<n;++i) {
            ba::aln_meth_read_t single; ba::aln_dup_state_t single_dup;
            ba::aln_meth_search_batch(bwt,&mr,&mo,1,reads+i,opt,1,1,i,1,1000,&single_dup,&single);
            const auto &actual=batch[i];
            CHECK(actual.flags==single.flags);
            CHECK(actual.n_lookups==single.n_lookups);
            CHECK(actual.n_rescored==single.n_rescored);
            CHECK(actual.c1==single.c1); CHECK(actual.c2==single.c2);
            CHECK(actual.main==single.main);
            // Finishing frees the search's loci; the stored ones keep what pairing and output read.
            CHECK(actual.occ.empty()); CHECK(single.occ.empty());
            REQUIRE(actual.hits.size()==single.hits.size());
            for (size_t k=0;k<actual.hits.size();++k) {
                const auto &a=actual.hits[k], &b=single.hits[k];
                CHECK(std::make_tuple(a.rid,a.hyp,a.strand,a.pos,a.cost,a.span)==
                      std::make_tuple(b.rid,b.hyp,b.strand,b.pos,b.cost,b.span));
                CHECK(std::make_tuple(a.n_mm,a.n_gapo,a.n_gape,a.n_conv)==
                      std::make_tuple(b.n_mm,b.n_gapo,b.n_gape,b.n_conv));
                CHECK(cigar_of(actual,a)==cigar_of(single,b));
            }
            if (budget==4596 && max_entries==2000000) {
                CHECK(actual.flags==0);
                CHECK_FALSE(actual.hits.empty()); // Pending exact hits must reach final refinement.
            }
        }
        ba::bwa_free_read_seq(n,reads); ba::bwa_seq_close(input);
    }
    free(opt); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: per-read ALT-window candidates survive duplicate compaction")
{
    namespace ba = bwa_aln;
    auto check_hits = [](const ba::aln_meth_read_t &actual, const ba::aln_meth_read_t &single) {
        REQUIRE(actual.hits.size() == single.hits.size());
        // Compare canonical retained rows, not the primary draw (copies have their own ordinals).
        for (size_t k = 0; k < actual.hits.size(); ++k) {
            CAPTURE(k);
            const auto &a = actual.hits[k], &b = single.hits[k];
            CHECK(std::make_tuple(a.rid, a.hyp, a.strand, a.pos, a.cost, a.span, a.alt) ==
                  std::make_tuple(b.rid, b.hyp, b.strand, b.pos, b.cost, b.span, b.alt));
            CHECK(std::make_tuple(a.n_mm, a.n_gapo, a.n_gape, a.n_conv, a.n_mirror, a.n_cig) ==
                  std::make_tuple(b.n_mm, b.n_gapo, b.n_gape, b.n_conv, b.n_mirror, b.n_cig));
            CHECK(cigar_of(actual, a) == cigar_of(single, b));
        }
    };
    FMI_search fmi((ref().fa + ".meth").c_str()); fmi.load_index(false, 1);
    auto *bwt = ba::bwt_from_fmi(&fmi); ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 2;
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo);
    std::vector<std::string> queries;
    for (int i = 0; i < 36; ++i) queries.push_back(ref().c1.substr(400 + (i % 19) * 3, i % 2 ? 35 : 17));
    queries.push_back(queries[0]); queries.push_back(queries[4]);
    const auto fq = write_fq("extra-compaction.fq", queries);
    for (int read_no : {0, 1}) {
        opt->seed_len = 18; // seeded; the round's unseeded compaction check below sets 1024
        auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
        auto *reads = ba::bwa_read_seq(input, 100, &n, BWA_MODE_COMPREAD, 0); REQUIRE(n == (int)queries.size());
        std::vector<ba::aln_meth_read_t> batch(n); ba::aln_dup_state_t dup;
        // Differing candidates (here, their horizons) prevent sharing. A horizon of 0 fails the
        // finish-time audit under --known-snvs, so each read's own extra decides its flags.
        ba::ks_sites_t no_sites; no_sites.by_contig.resize(mr.bns->n_seqs); mr.known_snvs = &no_sites;
        std::vector<ba::aln_meth_extra_t> extra(n);
        for (int i = 0; i < n; ++i) extra[i].horizon = i;
        CHECK(ba::aln_meth_search_batch(bwt, &mr, &mo, n, reads, opt, 1, read_no, 0, 1, 1000,
                                      &dup, batch.data(), extra.data()) == 0);
        for (int i = 0; i < n; ++i) {
            CAPTURE(i);
            ba::aln_meth_read_t single;
            ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads + i, opt, 1, read_no, i, 1, 1000,
                                      nullptr, &single, &extra[i]);
            CHECK(batch[i].flags == single.flags); CHECK(batch[i].c1 == single.c1); CHECK(batch[i].c2 == single.c2);
            CHECK(batch[i].n_lookups == single.n_lookups);
            check_hits(batch[i], single);
        }
        // A duplicate before later distinct reads makes uniq[k] nonidentity; mixed extras must
        // reach each later read as its own rather than the compacted position's.
        opt->seed_len = 1024;
        const auto swap_read = reads[1]; reads[1] = reads[n - 2]; reads[n - 2] = swap_read;
        std::vector<std::string> bases = queries; std::swap(bases[1], bases[n - 2]);
        for (int i = 0; i < n; ++i) extra[i].horizon = reads[i].len == 17 ? 0 : INT64_MAX;
        // A copy repeats an earlier read's bases and extra; every other read is a representative.
        std::vector<bool> is_copy(n, false); int n_copies = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < i && !is_copy[i]; ++j)
                is_copy[i] = bases[j] == bases[i] && extra[j].horizon == extra[i].horizon;
            n_copies += is_copy[i];
        }
        REQUIRE(n_copies == 2); // the two repeated queries, one now before later distinct reads
        CHECK(is_copy[1]);
        dup = ba::aln_dup_state_t();
        CHECK(ba::aln_meth_search_batch(bwt, &mr, &mo, n, reads, opt, 1, read_no, 0, 1, 1000,
                                      &dup, batch.data(), extra.data()) == n_copies);
        int flagged = 0;
        for (int i = 0; i < n; ++i) {
            CAPTURE(i);
            ba::aln_meth_read_t single;
            ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads + i, opt, 1, read_no, i, 1, 1000,
                                      nullptr, &single, &extra[i]);
            CHECK(batch[i].flags == single.flags); CHECK(batch[i].c1 == single.c1); CHECK(batch[i].c2 == single.c2);
            flagged += batch[i].flags != 0;
            // Duplicate copies intentionally have zero work counters; a representative's are its own.
            CHECK(batch[i].n_lookups == (is_copy[i] ? 0 : single.n_lookups));
            check_hits(batch[i], single);
        }
        CHECK(flagged > 0); CHECK(flagged < n); // the premise: the extras make a difference
        mr.known_snvs = nullptr;
        ba::bwa_free_read_seq(n, reads); ba::bwa_seq_close(input);
        opt->seed_len = 18;
    }
    free(opt); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: the known-site search preserves independent REF plus ALT window strata")
{
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"aln_meth_alt_stop"}; const std::string fa = tmp.path() + "/ref.fa";
    const std::string query = "ACGTCGATCGTA";
    std::vector<std::pair<std::string, std::string>> contigs{{"exact", query}};
    for (int i = 0; i < (int)query.size(); ++i) for (char b : std::string("ACGTN")) {
        std::string target = query; target[i] = b;
        contigs.push_back({"v" + std::to_string(contigs.size()), target});
    }
    // REF cost 2*M exceeds T=M; the single ALT at base zero restores cost M.
    // This competitor must survive even though the genomic search's cuts alone could omit it.
    std::string improved = query; improved.front() = 'C'; improved.back() = 'C';
    contigs.push_back({"alt_beyond_ref_horizon", improved});
    REQUIRE(aln_test::write_test_fasta(fa, contigs));
    std::vector<std::string> args{"index", "--meth", fa}; std::vector<char *> argv;
    for (auto &a : args) argv.push_back(&a[0]); argv.push_back(nullptr); optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    FMI_search fmi((fa + ".meth").c_str()); fmi.load_index(false, 1, true, BWAMEM_HUGETLB_OFF, false);
    auto *bwt = ba::bwt_from_fmi(&fmi); ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::ks_sites_t sites; sites.by_contig.resize(contigs.size());
    for (size_t i = 0; i < contigs.size(); ++i) {
        int p = i == contigs.size() - 1 ? 0 : i % 2 ? 0 : query.size() - 1; // both edges
        if (contigs[i].second[p] == 'N') p = p == 0 ? query.size() - 1 : 0; // sites require ACGT REF
        const char rb = contigs[i].second[p];
        sites.by_contig[i].push_back({p, (uint8_t)std::string("ACGT").find(rb),
                                     (uint8_t)(i == contigs.size() - 1 ? 0 : rb == 'A' ? 2 : 0)});
        ++sites.n_sites;
    }
    mr.known_snvs = &sites;
    ba::ks_windows_t windows; REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
    auto *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 2;
    using Key = std::tuple<int,int,int,int64_t,int64_t>;
    // The single-mismatch contigs put differences inside, outside and exactly at the seed edge.
    for (int seed_len : {1024, 6})
    for (int scoring : {MEM_METH_SCORING_NEUTRAL, MEM_METH_SCORING_COLLAPSED})
    for (int context : {METH_CTX_ALL, METH_CTX_CPG}) for (int read_no : {0, 1}) for (int hyp : {0, 1}) {
        ba::aln_meth_opt_t mo; mo.m.meth_scoring = scoring; mo.m.meth_context = context;
        mo.m.meth_chem = METH_CHEM_TAPS; ba::aln_meth_opt_finish(&mo);
        opt->seed_len = seed_len; CAPTURE(seed_len);
        const int strand = hyp ^ read_no;
        const auto fq = write_fq_in(tmp.path(), "r.fq", {strand ? aln_test::revcomp(query) : query});
        auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
        auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0); REQUIRE(n == 1);
        ba::aln_opt_t o; ba::aln_opt_init(&o); o.gap = *opt; o.gap.n_threads = 1; o.max_xa_hits = 1000;
        o.meth = &mo; o.meth_ref = &mr; o.known_snvs = &sites; o.ks_windows = &windows;
        ba::aln_meth_read_t result;
        ba::ks_meth_search(&o, bwt, 1, reads, read_no, 0, 1, nullptr, nullptr, &result);
        CHECK(result.flags == 0);
        std::set<Key> expected, actual;
        for (int rid = 0; rid < (int)contigs.size(); ++rid) {
            int best = INT_MAX;
            for (bool alt : {false, true}) {
                std::string target = contigs[rid].second;
                if (alt) { const auto &s = sites.by_contig[rid][0]; target[s.pos] = "ACGT"[s.alt]; }
                int mm = 0;
                for (int k = 0; k < (int)query.size(); ++k) {
                    const char r = target[k], q = query[k], from = hyp ? 'C' : 'G', to = hyp ? 'T' : 'A';
                    const bool cpg = hyp ? (r == 'C' && k + 1 < (int)target.size() && target[k + 1] == 'G')
                                         : (r == 'G' && k > 0 && target[k - 1] == 'C');
                    const bool cv = r == from && q == to && (context == METH_CTX_ALL || cpg);
                    const bool mirror = context == METH_CTX_ALL && scoring == MEM_METH_SCORING_COLLAPSED && r == to && q == from;
                    mm += r == 'N' || (r != q && !cv && !mirror);
                }
                best = std::min(best, mm);
            }
            if (best <= 1) expected.emplace(rid, hyp, strand, mr.bns->anns[rid].offset, best * opt->s_mm);
        }
        for (const auto &h : result.hits) {
            INFO("duplicate " << h.rid << " hyp=" << h.hyp << " strand=" << h.strand << " pos=" << h.pos);
            CHECK(actual.emplace(h.rid, h.hyp, h.strand, h.pos, h.cost).second);
        }
        CAPTURE(scoring); CAPTURE(context); CAPTURE(read_no); CAPTURE(hyp);
        for (const auto &k : actual) if (!expected.count(k)) {
            INFO("unexpected " << std::get<0>(k) << " hyp=" << std::get<1>(k) << " strand=" << std::get<2>(k)
                 << " pos=" << std::get<3>(k) << " cost=" << std::get<4>(k)); CHECK(expected.count(k) == 1);
        }
        for (const auto &k : expected) if (!actual.count(k)) {
            INFO("missing " << std::get<0>(k) << " hyp=" << std::get<1>(k) << " strand=" << std::get<2>(k)
                 << " pos=" << std::get<3>(k) << " cost=" << std::get<4>(k)); CHECK(actual.count(k) == 1);
        }
        CHECK(actual == expected);
        int best_count = 0, second_count = 0;
        for (const auto &k : expected) { if (std::get<4>(k) == 0) ++best_count; else ++second_count; }
        CHECK(result.c1 + result.n_conv_moved == best_count);
        CHECK(result.c2 == second_count + result.n_conv_moved);
        ba::bwa_free_read_seq(n, reads); ba::bwa_seq_close(input);
    }
    free(opt); ba::ks_windows_free(&windows); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: seeded known-site searches keep their retained loci")
{
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"aln_meth_seed_alt"};
    const std::string fa=tmp.file(tmp.path().substr(tmp.path().find_last_of('/')+1)+".fa");
    uint32_t state=314159; const std::string query=aln_test::lcg_dna(state,30);
    std::vector<std::pair<std::string,std::string>> contigs{{"exact",query},{"unrelated",std::string(321,'G')}};
    for(int i=0;i<30;++i) {
        auto target=query;
        for(int p:{i,(i+13)%30}) target[p]="CGTA"[std::string("ACGT").find(target[p])];
        contigs.push_back({"two_mm_"+std::to_string(i),target});
    }
    REQUIRE(aln_test::write_test_fasta(fa,contigs));
    std::vector<std::string> args{"index","--meth",fa};std::vector<char *> argv;
    for(auto &arg:args) argv.push_back(&arg[0]);argv.push_back(nullptr);optind=1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset=1;
#endif
    REQUIRE(bwa_index((int)args.size(),argv.data())==0);
    FMI_search fmi((fa+".meth").c_str());fmi.load_index(false,1,true,BWAMEM_HUGETLB_OFF,false);
    auto *bwt=ba::bwt_from_fmi(&fmi);ba::aln_meth_ref_t ref;
    REQUIRE(ba::aln_meth_ref_load(&ref,fa.c_str(),fmi.idx->bns,1)==0);
    ba::ks_sites_t sites;sites.by_contig.resize(contigs.size());
    sites.by_contig[1].push_back({160,2,0});sites.n_sites=1;ref.known_snvs=&sites;
    ba::ks_windows_t windows;REQUIRE(ba::ks_windows_build(&sites,ref.bns,ref.pac,1,1,&windows)==0);
    auto *opt=ba::gap_init_opt();opt->fnr=-1;opt->max_diff=2;opt->seed_len=15;
    using Key=std::tuple<int,int,int,int64_t,int>;
    for(int context:{METH_CTX_ALL,METH_CTX_CPG}) for(int read_no:{0,1}) for(int hyp:{0,1}) {
        ba::aln_meth_opt_t mo;mo.m.meth_context=context;mo.m.meth_chem=METH_CHEM_TAPS;
        mo.m.meth_scoring=MEM_METH_SCORING_NEUTRAL;ba::aln_meth_opt_finish(&mo);
        const int strand=hyp^read_no;
        const auto fq=write_fq_in(tmp.path(),"r.fq",{strand?aln_test::revcomp(query):query});
        auto *input=ba::bwa_seq_open(fq.c_str());int n=0;
        auto *reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);REQUIRE(n==1);
        // The --known-snvs search, and as its control the search without the sites.
        ba::aln_opt_t o;ba::aln_opt_init(&o);o.gap=*opt;o.gap.n_threads=1;o.max_xa_hits=1000;
        o.meth=&mo;o.meth_ref=&ref;o.known_snvs=&sites;o.ks_windows=&windows;
        ba::aln_meth_read_t certified,uncertified;
        ba::ks_meth_search(&o,bwt,1,reads,read_no,0,1,nullptr,nullptr,&certified);
        ref.known_snvs=nullptr;
        ba::aln_meth_search_batch(bwt,&ref,&mo,1,reads,opt,1,read_no,0,1,1000,nullptr,&uncertified);
        ref.known_snvs=&sites;
        CHECK(certified.flags==0);CHECK(uncertified.flags==0);
        std::set<Key> expected{{0,hyp,strand,0,0}},actual,control;
        for(const auto &hit:certified.hits) actual.emplace(hit.rid,hit.hyp,hit.strand,hit.pos,hit.cost);
        for(const auto &hit:uncertified.hits) control.emplace(hit.rid,hit.hyp,hit.strand,hit.pos,hit.cost);
        CHECK(actual==expected);CHECK(control==expected);
        for(const auto *result:{&certified,&uncertified}) {
            REQUIRE(result->hits.size()==1);
            const auto &hit=result->hits.front();
            CHECK(hit.rid==0);CHECK(hit.hyp==hyp);CHECK(hit.strand==strand);
            CHECK(hit.pos==0);CHECK(hit.span==30);CHECK(hit.pos+hit.span==30);
            CHECK(cigar_of(*result,hit)==std::vector<uint32_t>{30u<<4});
            CHECK(hit.n_cig==1);CHECK(hit.cost==0);CHECK(hit.n_mm==0);
            CHECK(hit.n_gapo==0);CHECK(hit.n_gape==0);CHECK(hit.n_conv==0);CHECK(hit.alt==0);
            CHECK(result->c1==1);CHECK(result->c2==0);CHECK(result->n_conv_moved==0);
            CHECK(result->main==0);CHECK(result->flags==0);
        }
        ba::bwa_free_read_seq(n,reads);ba::bwa_seq_close(input);
    }
    free(opt);ba::ks_windows_free(&windows);ba::aln_meth_ref_free(&ref);ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: zero-cost stopping preserves an independently enumerated tiny candidate set")
{
    namespace ba=bwa_aln;
    bwa_tests::TempDir tmp{"aln_meth_zero_bound"}; // this case's index and reads, removed when it ends
    const std::string fa=tmp.path()+"/zero-bound.fa";
    const std::string query="ACGTCGATCGTA";
    std::vector<std::pair<std::string,std::string>> contigs={{"exact",query}};
    for (int i=0;i<(int)query.size();++i) for(char base : std::string("ACGTN")) {
        std::string target=query; target[i]=base;
        contigs.emplace_back("v"+std::to_string(contigs.size()),target);
    }
    REQUIRE(aln_test::write_test_fasta(fa,contigs));
    std::vector<std::string> args={"index","--meth",fa};std::vector<char*> argv;
    for(auto &s:args)argv.push_back(&s[0]);argv.push_back(nullptr);optind=1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset=1;
#endif
    REQUIRE(bwa_index((int)args.size(),argv.data())==0);
    FMI_search fmi((fa+".meth").c_str());fmi.load_index(false,1,true,BWAMEM_HUGETLB_OFF,false);
    auto *bwt=ba::bwt_from_fmi(&fmi);ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,fa.c_str(),fmi.idx->bns,1)==0);
    auto *opt=ba::gap_init_opt();opt->fnr=-1;opt->max_diff=2;
    using Key=std::tuple<int,int,int,int64_t,int64_t>;
    // Unseeded, and seeded (the 12-base read is longer than -l 6): the seeded search stops on
    // the same stratum, since one difference is within the seed's -k 2.
    for(int seed_len : {1024,6})
    for(int scoring : {MEM_METH_SCORING_COLLAPSED,MEM_METH_SCORING_GENOMIC,MEM_METH_SCORING_NEUTRAL})
        for(int context : {METH_CTX_ALL,METH_CTX_CPG}) for(int read_no : {0,1}) for(int hyp : {0,1}) {
            ba::aln_meth_opt_t mo;mo.m.meth_scoring=scoring;mo.m.meth_context=context;
            mo.m.meth_chem=METH_CHEM_TAPS;ba::aln_meth_opt_finish(&mo);
            opt->seed_len=seed_len;CAPTURE(seed_len);
            const int strand=hyp^read_no;
            const std::string input_read=strand?aln_test::revcomp(query):query;
            std::set<Key> expected;
            // Every contig has exactly one full-length window; any gap costs more than the cutoff.
            for(int rid=0;rid<(int)contigs.size();++rid) {
                int mismatches=0;
                const auto &target=contigs[rid].second;
                for(int k=0;k<(int)query.size();++k) {
                    const char r=target[k],q=query[k];
                    const char from=hyp?'C':'G',to=hyp?'T':'A';
                    const bool cpg=hyp?(r=='C' && k+1<(int)target.size() && target[k+1]=='G')
                                      :(r=='G' && k>0 && target[k-1]=='C');
                    const bool conversion=r==from && q==to && (context==METH_CTX_ALL || cpg);
                    const bool mirror=context==METH_CTX_ALL && scoring==MEM_METH_SCORING_COLLAPSED && r==to && q==from;
                    mismatches+=r=='N' || (r!=q && !conversion && !mirror);
                }
                // A source N may have a seed fill mismatch; at most one N still fits discovery.
                if(mismatches<=1) expected.emplace(rid,hyp,strand,mr.bns->anns[rid].offset,mismatches*opt->s_mm);
            }
            std::set<Key> actual;
            const auto fq=write_fq_in(tmp.path(),"zero-bound.fq",{input_read});auto *input=ba::bwa_seq_open(fq.c_str());
            int n=0;auto *reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);REQUIRE(n==1);
            ba::aln_meth_read_t result;ba::aln_dup_state_t dup;
            REQUIRE(ba::aln_meth_search_batch(bwt,&mr,&mo,1,reads,opt,2,read_no,0,1,1000,&dup,&result)==0);
            CHECK(result.flags==0);
            for(const auto &o:result.hits) actual.emplace(o.rid,o.hyp,o.strand,o.pos,o.cost);
            CHECK(actual==expected);
            ba::bwa_free_read_seq(n,reads);ba::bwa_seq_close(input);
        }
    free(opt);ba::aln_meth_ref_free(&mr);ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: nonzero stopping preserves independent candidate strata with custom penalties")
{
    namespace ba=bwa_aln;
    bwa_tests::TempDir tmp{"aln_meth_nonzero_bound"}; // this case's index and reads, removed when it ends
    const std::string fa=tmp.path()+"/nonzero-bound.fa";
    const std::string query="ACGTCGATCGTA";
    std::vector<std::pair<std::string,std::string>> contigs={{"best","C"+query.substr(1)}};
    for (int i=1;i<(int)query.size();++i) for(char base : std::string("ACGTN")) {
        std::string target="C"+query.substr(1); target[i]=base;
        contigs.emplace_back("v"+std::to_string(contigs.size()),target);
    }
    REQUIRE(aln_test::write_test_fasta(fa,contigs));
    std::vector<std::string> args={"index","--meth",fa};std::vector<char*> argv;
    for(auto &s:args)argv.push_back(&s[0]);argv.push_back(nullptr);optind=1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset=1;
#endif
    REQUIRE(bwa_index((int)args.size(),argv.data())==0);
    FMI_search fmi((fa+".meth").c_str());fmi.load_index(false,1,true,BWAMEM_HUGETLB_OFF,false);
    auto *bwt=ba::bwt_from_fmi(&fmi);ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,fa.c_str(),fmi.idx->bns,1)==0);
    auto *opt=ba::gap_init_opt();opt->fnr=-1;opt->max_diff=3;opt->seed_len=1024;
    using Key=std::tuple<int,int,int,int64_t,int64_t>;
    for (const auto &penalties : {std::vector<int>{3,11,4},std::vector<int>{2,7,0},std::vector<int>{4,13,2}})
    for(int scoring : {MEM_METH_SCORING_COLLAPSED,MEM_METH_SCORING_GENOMIC,MEM_METH_SCORING_NEUTRAL})
        for(int context : {METH_CTX_ALL,METH_CTX_CPG}) for(int read_no : {0,1}) for(int hyp : {0,1}) {
            opt->s_mm=penalties[0];opt->s_gapo=penalties[1];opt->s_gape=penalties[2];
            ba::aln_meth_opt_t mo;mo.m.meth_scoring=scoring;mo.m.meth_context=context;
            mo.m.meth_chem=METH_CHEM_TAPS;ba::aln_meth_opt_finish(&mo);
            const int strand=hyp^read_no;
            const std::string input_read=strand?aln_test::revcomp(query):query;
            std::set<Key> expected;
            // Every contig has exactly one full-length window; any gap costs more than the cutoff.
            for(int rid=0;rid<(int)contigs.size();++rid) {
                int mismatches=0;
                const auto &target=contigs[rid].second;
                for(int k=0;k<(int)query.size();++k) {
                    const char r=target[k],q=query[k];
                    const char from=hyp?'C':'G',to=hyp?'T':'A';
                    const bool cpg=hyp?(r=='C' && k+1<(int)target.size() && target[k+1]=='G')
                                      :(r=='G' && k>0 && target[k-1]=='C');
                    const bool conversion=r==from && q==to && (context==METH_CTX_ALL || cpg);
                    const bool mirror=context==METH_CTX_ALL && scoring==MEM_METH_SCORING_COLLAPSED && r==to && q==from;
                    mismatches+=r=='N' || (r!=q && !conversion && !mirror);
                }
                // A source N may have a seed fill mismatch; at most two differences still fit discovery.
                if(mismatches<=2) expected.emplace(rid,hyp,strand,mr.bns->anns[rid].offset,mismatches*opt->s_mm);
            }
            std::set<Key> actual;
            const auto fq=write_fq_in(tmp.path(),"nonzero-bound.fq",{input_read});auto *input=ba::bwa_seq_open(fq.c_str());
            int n=0;auto *reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);REQUIRE(n==1);
            ba::aln_meth_read_t result;ba::aln_dup_state_t dup;
            REQUIRE(ba::aln_meth_search_batch(bwt,&mr,&mo,1,reads,opt,2,read_no,0,1,1000,&dup,&result)==0);
            CHECK(result.flags==0);
            for(const auto &o:result.hits) actual.emplace(o.rid,o.hyp,o.strand,o.pos,o.cost);
            CHECK(actual==expected);
            const int complete_c1=result.c1,complete_c2=result.c2;
            ba::bwa_free_read_seq(n,reads);ba::bwa_seq_close(input);
            // -N disables stopping but must produce exactly the same retained <=best+M strata.
            opt->mode|=BWA_MODE_NONSTOP;
            input=ba::bwa_seq_open(fq.c_str());reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);
            ba::aln_meth_read_t nonstop;ba::aln_dup_state_t dup_nonstop;
            REQUIRE(ba::aln_meth_search_batch(bwt,&mr,&mo,1,reads,opt,2,read_no,0,1,1000,&dup_nonstop,&nonstop)==0);
            CHECK(nonstop.flags==0);actual.clear();int within_c2=0;
            for(const auto &o:nonstop.hits) if(o.cost<=2*opt->s_mm) {
                actual.emplace(o.rid,o.hyp,o.strand,o.pos,o.cost);
                within_c2+=o.cost>opt->s_mm;
            }
            // Neutral conversion-displaced best ties also contribute to X1.
            within_c2+=nonstop.n_conv_moved;
            CHECK(actual==expected);CHECK(nonstop.c1==complete_c1);CHECK(within_c2==complete_c2);
            opt->mode&=~BWA_MODE_NONSTOP;
            ba::bwa_free_read_seq(n,reads);ba::bwa_seq_close(input);
            if(scoring==MEM_METH_SCORING_GENOMIC && context==METH_CTX_ALL && read_no==1 && hyp==1) {
                mo.p_best=1;mo.p_second=0;
                std::set<Key> capped_loci;
                long first_lookups=-1,first_windows=-1;int first_flags=-1;
                for(bool no_stop : {false,true}) {
                    if(no_stop) opt->mode|=BWA_MODE_NONSTOP;
                    input=ba::bwa_seq_open(fq.c_str());reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);
                    ba::aln_meth_read_t capped;ba::aln_dup_state_t capped_dup;
                    REQUIRE(ba::aln_meth_search_batch(bwt,&mr,&mo,1,reads,opt,2,read_no,0,1,1000,&capped_dup,&capped)==0);
                    actual.clear();for(const auto &o:capped.hits)actual.emplace(o.rid,o.hyp,o.strand,o.pos,o.cost);
                    CHECK(capped.flags!=0);
                    if(!no_stop) {
                        capped_loci=actual;first_flags=capped.flags;
                        first_lookups=capped.n_lookups;first_windows=capped.n_rescored;
                    } else {
                        CHECK(actual==capped_loci);CHECK(capped.flags==first_flags);
                        CHECK(capped.n_lookups==first_lookups);CHECK(capped.n_rescored==first_windows);
                    }
                    ba::bwa_free_read_seq(n,reads);ba::bwa_seq_close(input);
                }
                opt->mode&=~BWA_MODE_NONSTOP;
            }
        }
    free(opt);ba::aln_meth_ref_free(&mr);ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: paired-end records do not depend on threads and -N retains competitors")
{
    std::vector<std::string> r1, r2;
    uint32_t st = 5;
    for (int i = 0; i < 60; ++i) {
        st = st * 1103515245u + 12345u;
        const std::string &c = i & 1 ? ref().c2 : ref().c1;
        const int pos = (int)((st >> 8) % (c.size() - 260));
        const std::string f = c.substr(pos, 150 + (int)((st >> 4) % 100));
        if (i % 2 == 0) { // OT
            r1.push_back(conv(f.substr(0, 40), 'C', 'T'));
            r2.push_back(conv(aln_test::revcomp(f).substr(0, 40), 'G', 'A'));
        } else {          // OB
            r1.push_back(conv(aln_test::revcomp(f).substr(0, 40), 'C', 'T'));
            r2.push_back(conv(f.substr(0, 40), 'G', 'A'));
        }
    }
    // Repeat pairs also exercise compaction and independent ordinal draws in both streams.
    const std::vector<std::string> copy1(r1.begin(),r1.begin()+10),copy2(r2.begin(),r2.begin()+10);
    r1.insert(r1.end(),copy1.begin(),copy1.end());
    r2.insert(r2.end(),copy2.begin(),copy2.end());
    const std::string f1 = write_fq("pt1.fq", r1), f2 = write_fq("pt2.fq", r2);
    CHECK(run_se_api(f1,1,0x40000,nullptr,f2)==run_se_api(f1,0,0x40000,nullptr,f2));
    auto body = [](const std::string &s) {
        std::string b;
        std::stringstream ss(s);
        for (std::string l; std::getline(ss, l);)
            if (l.compare(0, 3, "@PG") != 0) b += l + "\n";
        return b;
    };
    // Every pair must be written, in input order, read 1 then read 2: matching truncated output
    // must not pass the comparisons below.
    auto all_pairs = [&](const std::vector<Rec> &recs) {
        REQUIRE(recs.size() == 2 * r1.size());
        for (size_t i = 0; i < r1.size(); ++i) {
            CAPTURE(i);
            CHECK(recs[2 * i].name == "r" + std::to_string(i));
            CHECK(recs[2 * i + 1].name == "r" + std::to_string(i));
            CHECK((recs[2 * i].flag & 0xc1) == 0x41);
            CHECK((recs[2 * i + 1].flag & 0xc1) == 0x81);
        }
    };
    all_pairs(run_aln({"--meth", "-t", "1"}, {f1, f2}));
    const std::string one = body(slurp_out());
    auto v = run_aln({"--meth", "-t", "3"}, {f1, f2});
    all_pairs(v);
    CHECK(one == body(slurp_out()));
    int proper = 0;
    for (size_t i = 0; i + 1 < v.size(); i += 2) {
        CAPTURE(i);
        if (v[i].flag & 0x2) {
            ++proper;
            CHECK(v[i].tag["XG:Z"] == v[i + 1].tag["XG:Z"]); // both ends on the fragment's genome strand
        }
        CHECK(v[i].tag["XR:Z"] == "CT");
        CHECK(v[i + 1].tag["XR:Z"] == "GA");
    }
    CHECK(proper >= 50);
    auto a = run_aln({"--meth", "-n", "2", "-l", "1024"}, {f1, f2});
    auto b = run_aln({"--meth", "-n", "2", "-l", "1024", "-N"}, {f1, f2});
    all_pairs(a);
    all_pairs(b);
    for (size_t i = 0; i < a.size(); ++i) {
        CHECK(a[i].pos == b[i].pos);
        CHECK(a[i].flag == b[i].flag);
        CHECK(a[i].mapq >= b[i].mapq);
    }
}

TEST_CASE("aln_meth: pairing moves to stored second-locus CIGAR and counts atomically")
{
    namespace ba=bwa_aln;
    const std::string prefix=ref().fa+".meth";
    FMI_search fmi(prefix.c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    auto *opt=ba::gap_init_opt();opt->mode|=BWA_MODE_NONSTOP;
    auto *pe=ba::bwa_init_pe_opt();pe->is_sw=0;
    ba::bwase_initialize();
    ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *input[2];int n[2];
    for(int j=0;j<2;++j) {
        input[j]=ba::bwa_seq_open(write_fq(j?"pair-move2.fq":"pair-move1.fq",{std::string(50,'A')}).c_str());
        seqs[j]=ba::bwa_read_seq(input[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);
    }
    ba::aln_meth_read_t result[2];ba::aln_meth_read_t *r[2]={result,result+1};
    const int64_t base=mr.bns->anns[0].offset;
    for(int j=0;j<2;++j) {
        ba::aln_meth_occ_t o{};o.rid=0;o.hyp=1;o.strand=j;o.pos=base+(j?700:100);
        o.alignment.rb=o.pos;o.alignment.re=o.pos+50;
        o.alignment.cigar={50u<<4};result[j].occ.push_back(o);
        result[j].main=0;result[j].c1=1;
    }
    auto alternate=result[0].occ[0];alternate.pos=base+550;alternate.cost=3;
    alternate.n_mm=1;alternate.n_gapo=1;alternate.n_ins=1;
    alternate.alignment.rb=alternate.pos;alternate.alignment.re=alternate.pos+49;
    alternate.alignment.cigar={25u<<4,1u<<4|1,24u<<4};
    result[0].occ.push_back(alternate);result[0].c2=1;
    bool incomplete=false;
    SUBCASE("complete loci may move") {}
    SUBCASE("complete ends beyond 500 move their stored CIGAR") {
        const int rid=4;
        for(int k=0;k<600;++k) {
            auto extra=result[0].occ[0];extra.rid=rid;extra.pos=mr.bns->anns[rid].offset+50+100*k;
            extra.cost=3;extra.n_mm=1;extra.alignment.rb=extra.pos;extra.alignment.re=extra.pos+50;
            result[0].occ.push_back(extra);
        }
        result[0].c2+=600;
    }
    SUBCASE("work-incomplete end is not promoted") {incomplete=true;result[0].flags=ba::ALN_METH_BIND_M;}
    SUBCASE("incomplete end is not promoted") {incomplete=true;result[0].flags=ba::ALN_METH_BIND_BEST;}
    store_pair(r);ba::aln_meth_pe_stage1(opt,1,seqs,r);
    ba::isize_info_t ii={};ii.avg=ii.std=-1;
    uint64_t total[2]={},mapped[2]={};
    ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
    if(incomplete) {
        CHECK(result[0].main==0);CHECK((int)seqs[0]->pos==base+100);
        CHECK((int)seqs[0]->mapQ==0);CHECK((int)seqs[0]->c1==0);
        CHECK((seqs[0]->extra_flag&SAM_FPP)==0);CHECK(seqs[0]->n_multi==0);
    } else {
    CHECK(result[0].main==1);CHECK(result[0].hyp==1);
    CHECK((int)seqs[0]->pos==base+550);CHECK(seqs[0]->score==3);
    CHECK((int)seqs[0]->n_mm==1);CHECK((int)seqs[0]->n_gapo==1);
    REQUIRE(seqs[0]->n_cigar==3); // the stored 25M1I24M, operation by operation
    const int ops[3]={FROM_M,FROM_I,FROM_M},lens[3]={25,1,24};
    for(int k=0;k<3;++k) {
        CAPTURE(k);CHECK(__cigar_op(seqs[0]->cigar[k])==ops[k]);CHECK(__cigar_len(seqs[0]->cigar[k])==lens[k]);
    }
    CHECK((int)seqs[0]->mapQ==29);CHECK((int)seqs[0]->seQ==0);
    CHECK((seqs[0]->extra_flag&SAM_FPP)!=0);
    CHECK(std::string(seqs[0]->md).find('^')==std::string::npos);
    }
    for(int j=0;j<2;++j) {ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(input[j]);}
    free(pe);free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: shadow pairing uses filtered counts independently of genomic counts"
          * doctest::test_suite("unit/aln_meth"))
{
    // Controlled finished search state, not a claim of discovery reachability: only the hit at
    // 100 can pair (outer span 400); the blind-only row at 10 is too far away. The mirror-free
    // cut excludes the other genomic hits. Both mirror-free best loci still count toward -o.
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1;
    mo.m.meth_mapq = MEM_METH_MAPQ_CONVERSION_BLIND;
    ba::aln_meth_opt_finish(&mo);
    auto *opt = ba::gap_init_opt();
    auto *pe = ba::bwa_init_pe_opt();
    pe->is_sw = 0;
    pe->max_occ = 2;
    pe->max_isize = 410;
    bool outer = false, ref_span = false, reverse = false;
    bool partial = false, incomplete = false, empty = false, identity = false, unmapped_partial = false;
    bool nonstop = false, at_cut = false, same_contig = false, second = false;
    int extra_cost = 0, expected_mapq = 36, expected_mate = 37;
    int expected_cap = 36, expected_mate_cap = 37, expected_yq = -1;
    SUBCASE("genomic count fits but the unfiltered shadow estimate does not") {}
    SUBCASE("genomic count exceeds the gate but mirror-free count fits") { outer = true; expected_mapq = 20; }
    SUBCASE("filtered indices also address their reference spans") {
        ref_span = true; pe->max_occ = 3; pe->max_isize = 400;
        expected_mapq = expected_cap = 0; expected_yq = 36;
    }
    SUBCASE("the competitors can be on the reverse strand") { reverse = true; }
    SUBCASE("the second mate can carry the mirror-free competitors") { second = true; }
    SUBCASE("a row exactly at the cut is retained") {
        at_cut = same_contig = true; pe->max_occ = 3;
        expected_cap = 22; expected_mapq = 7;
    }
    SUBCASE("nonstop retains a row above the cut") {
        nonstop = same_contig = true; pe->max_occ = 3;
        expected_cap = 30; expected_mapq = 7;
    }
    SUBCASE("too many mirror-free loci preserve the single-end caps") {
        pe->max_occ = 1; expected_mapq = expected_cap = 0;
    }
    SUBCASE("non-fitting mirror counts preserve the cap before genomic MAPQ promotion") {
        at_cut = true; extra_cost = 3;
        expected_mapq = expected_cap = 20; expected_yq = 36;
    }
    SUBCASE("a partial mirror table zeros both caps") {
        partial = true; expected_mapq = expected_mate = expected_cap = expected_mate_cap = 0;
        expected_yq = 36;
    }
    SUBCASE("an unmapped end with unknown window mirror strata zeros its mate's cap") {
        partial = unmapped_partial = true;
        expected_mapq = expected_mate = expected_cap = expected_mate_cap = 0;
    }
    SUBCASE("an incomplete end skips both pairings") {
        incomplete = true; expected_mapq = 0; expected_cap = 255;
    }
    SUBCASE("an unset best stratum does not overflow the cut") {
        // no mirror-free strata: collapsed leaves the end unmapped, so it is capped at 0
        empty = true; expected_mapq = expected_cap = 0; expected_yq = 36;
    }
    SUBCASE("identical pairings need no shadow cap") {
        // collapsed's state is the genomic pairing's: each end keeps its genomic MAPQ
        identity = true;
    }
    SUBCASE("a blind-only row at the record score limit fits") {
        nonstop = true; pe->max_occ = 3; extra_cost = (1 << 20) - 1;
        // Collapsed starts at single-end MAPQs 20 and 37; unmoved pairing sums them to 57.
        expected_cap = expected_mate_cap = 57;
    }
    SUBCASE("a blind-only row beyond the record score limit zeros both caps") {
        nonstop = true; pe->max_occ = 3; extra_cost = 1 << 20;
        expected_mapq = expected_mate = expected_cap = expected_mate_cap = 0; expected_yq = 36;
    }
    pe->ref_span_insert = ref_span;
    if (nonstop) opt->mode |= BWA_MODE_NONSTOP;
    ba::bwase_initialize();
    ba::bwa_seqio_t *input[2];
    ba::bwa_seq_t *seqs[2];
    for (int j = 0; j < 2; ++j) {
        input[j] = ba::bwa_seq_open(write_fq(j ? "blind-gate2.fq" : "blind-gate1.fq", {std::string(50, 'A')}).c_str());
        int n = 0;
        seqs[j] = ba::bwa_read_seq(input[j], 1, &n, BWA_MODE_COMPREAD, 0);
        REQUIRE(n == 1);
    }
    ba::aln_meth_read_t result[2];
    ba::aln_meth_read_t *r[2] = {result, result + 1};
    // e: the end with the mirror-free competitors; m: its mate
    const int e = second ? 1 : 0, m = 1 - e;
    const bwtint_t base = mr.bns->anns[0].offset;
    auto hit = [&](int pos, int strand, int cost, int mismatches, int mirrors, int rid = 0) {
        ba::aln_meth_occ_t o{};
        o.rid = rid; o.hyp = 1; o.strand = strand; o.pos = mr.bns->anns[rid].offset + pos;
        o.cost = cost; o.n_mm = mismatches; o.n_mirror = mirrors;
        o.alignment.rb = o.pos; o.alignment.re = o.pos + 50;
        o.alignment.cigar = {50u << 4};
        return o;
    };
    const int primary = reverse ? 450 : 100, mate = reverse ? 100 : 450;
    result[e].occ = {hit(primary, reverse, 6, 2, identity ? 0 : 2),
        hit(same_contig ? 400 : 100, reverse, outer ? 9 : 6, outer ? 3 : 2,
            at_cut ? 1 : 0, same_contig ? 0 : 1)};
    if (outer) result[e].occ.push_back(hit(800, reverse, 9, 3, 0, 1));
    result[e].main = 0;
    result[e].c1 = outer ? 1 : 2;
    result[e].c2 = outer ? 2 : 0;
    result[e].blind_best = identity ? 6 : empty ? INT64_MAX : 0;
    result[e].blind_c1 = extra_cost ? 1 : 2;
    result[e].blind_c2 = extra_cost ? 2 : at_cut || nonstop ? 1 : 0;
    result[e].blind_partial = partial;
    if (incomplete) result[e].flags = ba::ALN_METH_BIND_M;
    ba::aln_meth_blind_row_t extra{};
    extra.pos = base + (reverse ? 900 : 10); extra.strand = reverse; extra.span = 50;
    extra.rid = 0; extra.hyp = 1; extra.cost = extra_cost;
    if (!identity && !empty) result[e].blind_rows.push_back(extra);
    result[m].occ = {hit(mate, !reverse, ref_span ? 6 : 0, ref_span ? 2 : 0, 0)};
    result[m].main = 0; result[m].c1 = 1;
    result[m].blind_best = ref_span ? 3 : 0; result[m].blind_c1 = 1;
    if (ref_span) {
        // A lower mirror-free deletion row spans one more reference base. Its insert is 401,
        // just outside max_isize=400; reading the genomic 50-base span would spuriously pair.
        opt->s_gapo = 3;
        ba::aln_meth_blind_row_t moved{};
        moved.pos = base + mate; moved.strand = !reverse; moved.span = 51; moved.cost = 3; moved.n_gapo = 1;
        moved.rid = 0; moved.hyp = 1;
        result[m].blind_alt.push_back(moved);
    }
    if (unmapped_partial) {
        // A window's unknown mirror strata propagate independently of genomic completeness.
        // With no genomic hit, finish leaves no collapsed selection to prove pairing eligibility.
        result[e].occ.clear(); result[e].main = -1;
        result[e].c1 = result[e].c2 = 0;
        result[e].blind_best = INT64_MAX;
        result[e].blind_c1 = result[e].blind_c2 = 0;
        result[e].blind_rows.clear();
    }
    store_pair(r);
    ba::aln_meth_pe_stage1(opt, 1, seqs, r);
    if (unmapped_partial) REQUIRE((int)seqs[e]->type == BWA_TYPE_NO_MATCH);
    else REQUIRE(seqs[e]->pos == base + primary);
    REQUIRE((int)seqs[e]->mapQ == (outer ? 20 : 0));
    // Pin a valid collapsed draw at each genomic start to isolate filtering and occupancy.
    for (const int j : {e, m}) {
        if (result[j].blind_best == INT64_MAX) continue;
        const bool comp = j == e; // the end with the mirror-free competitors
        result[j].blind_main = comp && !identity && !extra_cost && !reverse ? 1 : 0;
        ba::aln_meth_blind_row_t pick{};
        pick.rid = 0; pick.hyp = 1; pick.pos = base + (comp ? primary : mate);
        pick.strand = comp ? reverse : !reverse;
        pick.span = !comp && ref_span ? 51 : 50;
        pick.cost = !comp ? (ref_span ? 3 : 0) : (identity ? 6 : 0);
        pick.n_mm = comp && identity ? 2 : 0;
        pick.n_gapo = !comp && ref_span ? 1 : 0;
        REQUIRE(result[j].blind_main < result[j].blind_c1);
        result[j].blind_ties.resize(result[j].blind_c1);
        result[j].blind_ties[result[j].blind_main] = pick;
        result[j].blind_pick = pick;
    }
    ba::isize_info_t ii{};
    ii.low = 300; ii.avg = ii.std = -1;
    uint64_t total[2] = {}, mapped[2] = {};
    ba::aln_meth_pe_stage2(&mr, &mo, opt, pe, &ii, 1, seqs, r, total, mapped);
    if (!unmapped_partial) CHECK(seqs[e]->pos == base + primary);
    CHECK(seqs[m]->pos == base + mate);
    CHECK((int)seqs[e]->mapQ == expected_mapq);
    CHECK((int)seqs[m]->mapQ == expected_mate);
    // the cap stage2 applies: collapsed's MAPQ where it leaves the end at the end's start and
    // strand (else 0) once its state is known, otherwise the end's own blind_cap
    auto cap = [&](int j) {
        if (result[j].blind_place_mapq < 0) return (int)result[j].blind_cap;
        return result[j].blind_place_pos == seqs[j]->pos && result[j].blind_place_strand == (int)seqs[j]->strand
            ? (int)result[j].blind_place_mapq : 0;
    };
    CHECK(cap(e) == expected_cap);
    CHECK(cap(m) == expected_mate_cap);
    CHECK(result[e].yq == expected_yq);
    CHECK(result[m].yq == (expected_mate == 0 ? 37 : -1)); // the mate's uncapped MAPQ
    CHECK(((seqs[e]->extra_flag & SAM_FPP) != 0) == (!outer && !incomplete && !unmapped_partial && pe->max_occ >= 2));
    for (int j = 0; j < 2; ++j) {
        ba::bwa_free_read_seq(1, seqs[j]);
        ba::bwa_seq_close(input[j]);
    }
    free(pe); free(opt);
    ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: ordinary mate rescue owns its CIGAR and chemistry tags")
{
    std::vector<std::string> one,two;
    for(int i=0;i<45;++i) {
        const int start=100+50*i,span=180+i%21;
        one.push_back(ref().c1.substr(start,50));
        two.push_back(aln_test::revcomp(ref().c1.substr(start+span-50,50)));
    }
    // Search cannot propose the last mate; stock-shaped local rescue can recover it.
    for(int at : {15,25,35}) two.back()[at]=two.back()[at]=='A'?'C':'A';
    const auto v=run_aln({"--meth","-n","0","-l","1024"},
                        {write_fq("rescue-one.fq",one),write_fq("rescue-two.fq",two)});
    REQUIRE(v.size()==90);
    CHECK((v[89].flag&4)==0);CHECK((v[89].flag&2)!=0);
    CHECK(v[89].cigar=="50M");CHECK(v[89].pos==2433);
    CHECK(tag_value(v[89],"XT:A")=="M");
    CHECK(tag_value(v[89],"NM:i")=="2"); // one planted substitution is chemistry-free
    CHECK(tag_value(v[89],"XR:Z")=="GA");CHECK(tag_value(v[89],"XG:Z")=="CT");
    CHECK(tag_value(v[89],"MD:Z")==expected_md(ref().c1,2432,aln_test::revcomp(two.back())));
    CHECK(tag_value(v[89],"XM:Z")==expected_xm(ref().c1,2432,aln_test::revcomp(two.back()),true,false));
    const auto cpg=run_aln({"--meth=taps","--meth-context","cpg","-n","0","-l","1024"},
                          {write_fq("rescue-cpg-one.fq",one),write_fq("rescue-cpg-two.fq",two)});
    REQUIRE(cpg.size()==90);CHECK(tag_value(cpg[89],"XT:A")=="M");
    CHECK(cpg[89].pos==2433);CHECK(cpg[89].cigar=="50M");
    const std::string aligned=aln_test::revcomp(two.back());
    int mismatches=0;
    for(int k=0;k<50;++k) if(aligned[k]!=ref().c1[2432+k]) {
        const bool free=ref().c1[2432+k]=='C'&&aligned[k]=='T'&&ref().c1[2433+k]=='G';
        if(!free) ++mismatches;
    }
    CHECK(tag_value(cpg[89],"NM:i")==std::to_string(mismatches));
    CHECK(tag_value(cpg[89],"MD:Z")==expected_md(ref().c1,2432,aligned));
    CHECK(tag_value(cpg[89],"XM:Z")==expected_xm(ref().c1,2432,aligned,true,true));
}

TEST_CASE("aln_meth: -v 0 silences the paired-end insert-size and rescue reports, not the work")
{
    std::vector<std::string> one,two;
    for(int i=0;i<45;++i) {
        const int start=100+50*i,span=180+i%21;
        one.push_back(ref().c1.substr(start,50));
        two.push_back(aln_test::revcomp(ref().c1.substr(start+span-50,50)));
    }
    for(int at : {15,25,35}) two.back()[at]=two.back()[at]=='A'?'C':'A'; // only rescue places it
    const std::string f1=write_fq("quiet-one.fq",one),f2=write_fq("quiet-two.fq",two);
    // both paired drivers: --meth and plain (stock sampe) aln
    for(const bool meth : {true,false}) {
        CAPTURE(meth);
        const int verbose=bwa_verbose;
        std::vector<Rec> rec[2];std::string err[2];
        for(int quiet=0;quiet<2;++quiet) {
            bwa_tests::StderrCapture capture;
            std::vector<std::string> args={"-n","0","-l","1024","-v",quiet?"0":"3"};
            if(meth) args.insert(args.begin(),"--meth");
            rec[quiet]=run_aln(args,{f1,f2});
            err[quiet]=capture.text();
        }
        bwa_verbose=verbose;
        CHECK(err[0].find("[infer_isize] inferred external isize")!=std::string::npos);
        CHECK(err[0].find("[bwa_paired_sw]")!=std::string::npos);
        CHECK(err[1].find("[infer_isize]")==std::string::npos);
        CHECK(err[1].find("[bwa_paired_sw]")==std::string::npos);
        CHECK(err[1].find("[M::aln]")==std::string::npos);
        // inference and rescue still ran: the rescued mate is placed and the records match
        REQUIRE(rec[1].size()==90);REQUIRE(rec[0].size()==90);
        CHECK(tag_value(rec[1][89],"XT:A")=="M");CHECK((rec[1][89].flag&2)!=0);
        for(size_t i=0;i<rec[0].size();++i) {
            CAPTURE(i);
            CHECK(rec[1][i].flag==rec[0][i].flag);CHECK(rec[1][i].pos==rec[0][i].pos);
            CHECK(rec[1][i].cigar==rec[0][i].cigar);CHECK(rec[1][i].tlen==rec[0][i].tlen);
            CHECK(rec[1][i].mapq==rec[0][i].mapq);
            CHECK(rec[1][i].raw_tags==rec[0][i].raw_tags);
        }
    }
}

TEST_CASE("aln_meth: insert inference counts only same-contig pairs, as --meth pairs them")
{
    // 30 same-contig pairs on c1 near 400 bases, and 30 pairs whose ends straddle the c1/c2
    // boundary with a narrow ~200-base coordinate distance. Stock counts both; --meth, which
    // never pairs across contigs, must estimate from the same-contig pairs alone.
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    const int64_t c2=mr.bns->anns[1].offset;
    REQUIRE(c2==(int64_t)ref().c1.size());
    std::vector<ba::bwa_seq_t> ends[2];ends[0].resize(60);ends[1].resize(60);
    for(int i=0;i<60;++i) for(int j=0;j<2;++j) {
        auto &p=ends[j][i];p.mapQ=37;p.len=p.full_len=50;
        if(i<30) p.pos=j?c2+50+i%7:c2-150-i%5; // straddles: c1 tail, c2 head
        else p.pos=j?100+(i-30)*60+350+(i%9):100+(i-30)*60;
    }
    ba::bwa_seq_t *all[2]={ends[0].data(),ends[1].data()};
    ba::bwa_seq_t *same[2]={ends[0].data()+30,ends[1].data()+30};
    ba::isize_info_t want,stock,meth;
    REQUIRE(ba::infer_isize(30,same,&want,1e-5,mr.bns->l_pac,nullptr,0)==0);
    REQUIRE(ba::infer_isize(60,all,&stock,1e-5,mr.bns->l_pac,nullptr,0)==0);
    REQUIRE(ba::infer_isize(60,all,&meth,1e-5,mr.bns->l_pac,mr.bns,0)==0);
    CHECK(stock.avg<want.avg-50); // not vacuous: the straddling pairs pull stock's estimate down
    CHECK(meth.avg==want.avg);CHECK(meth.std==want.std);
    CHECK(meth.low==want.low);CHECK(meth.high==want.high);CHECK(meth.high_bayesian==want.high_bayesian);
    ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: unknown collapsed spans do not raise the insert-size floor")
{
    namespace ba = bwa_aln;
    int unknown_end = 0, unknown_len = 40;
    bool incomplete = false, unknown = true, excluded_pair = false, ref_span = true, short_insert = false;
    ba::isize_info_t previous{};
    previous.avg = 300; previous.std = 30;
    previous.low = 200; previous.high = 400; previous.high_bayesian = 500;
    previous.ap_prior = 1e-5;
    SUBCASE("unknown read 1, retaining its known mate's span") {}
    SUBCASE("unknown read 2 longer than its reference span") { unknown_end = 1; unknown_len = 50; }
    SUBCASE("incomplete mirror-free strata") { incomplete = true; }
    SUBCASE("no previous estimate") { previous.avg = previous.std = -1; }
    SUBCASE("pair exclusion still excludes both spans") { excluded_pair = true; }
    SUBCASE("ordinary read-length inference is unchanged") { ref_span = false; }
    SUBCASE("ordinary inference retains an unknown end's read length") { ref_span = false; unknown_len = 50; }
    SUBCASE("short inserts keep their own floor") { short_insert = true; }
    SUBCASE("a known long span still invalidates the estimate") { unknown = false; }
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    const int calibration = 30, n = calibration + 1;
    std::vector<ba::bwa_seq_t> ends[2];
    std::vector<ba::aln_meth_read_t> results[2];
    for (int j = 0; j < 2; ++j) {
        ends[j].resize(n); results[j].resize(n);
        for (int i = 0; i < n; ++i) {
            auto &s = ends[j][i];
            s.type = BWA_TYPE_UNIQUE; s.mapQ = s.seQ = 37;
            s.len = s.full_len = 40; s.strand = j;
            s.pos = 100 + 60 * i + (j ? 1 + i % 5 : 0);
            auto &r = results[j][i];
            r.blind_best = 0; r.blind_main = 0; r.blind_c1 = 1;
            r.blind_pick.pos = s.pos; r.blind_pick.strand = j;
            r.blind_pick.rid = 0; r.blind_pick.hyp = 1; r.blind_pick.span = 40;
        }
    }
    // The good observations are 41..45 (upper fence 48). The unknown span 49 must not
    // trigger fallback, but its known mate's span 43 must still set the lower floor.
    for (int j = 0; j < 2; ++j) {
        const int span = j == unknown_end ? 49 : 43;
        auto &s = ends[j][calibration];
        s.len = s.full_len = j == unknown_end ? unknown_len : 40;
        s.ref_shift = span - (int)s.len;
        results[j][calibration].blind_pick.span = span;
    }
    if (unknown) {
        auto &r = results[unknown_end][calibration];
        r.blind_partial = !incomplete; r.blind_incomplete = incomplete;
    }
    std::vector<uint8_t> excluded(n, 0);
    excluded[calibration] = excluded_pair;
    const std::vector<ba::bwa_seq_t> saved[2] = {ends[0], ends[1]};
    ba::bwa_seq_t *seqs[2] = {ends[0].data(), ends[1].data()};
    ba::aln_meth_read_t *res[2] = {results[0].data(), results[1].data()};
    auto *gap = ba::gap_init_opt();
    auto *pe = ba::bwa_init_pe_opt();
    pe->ref_span_insert = ref_span; pe->short_insert = short_insert;
    ba::isize_info_t ii{};
    ba::aln_meth_blind_isize(&mr, gap, pe, n, seqs, res, excluded.data(), &previous, &ii);
    const bool fallback = !unknown || (!ref_span && unknown_len > 48);
    const int expected_low = fallback ? 200 : short_insert ? 38 : !ref_span || excluded_pair ? 40 : 43;
    const int expected_high = fallback ? 400 : 48;
    const double expected_avg = fallback ? 300 : ref_span && !short_insert && !excluded_pair ? 44 : 43;
    CHECK(ii.low == expected_low);
    CHECK(ii.high == expected_high);
    CHECK(ii.avg == doctest::Approx(expected_avg));
    CHECK(ii.std > 0);
    for (int j = 0; j < 2; ++j)
        for (int i = 0; i < n; ++i) {
            CHECK(ends[j][i].pos == saved[j][i].pos);
            CHECK((int)ends[j][i].strand == (int)saved[j][i].strand);
            CHECK((int)ends[j][i].mapQ == (int)saved[j][i].mapQ);
            CHECK((int)ends[j][i].len == (int)saved[j][i].len);
            CHECK(ends[j][i].ref_shift == saved[j][i].ref_shift);
        }
    free(pe); free(gap);
    ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: stock insert inference rejects mixed short overlaps via global max read length")
{
    namespace ba=bwa_aln;
    std::vector<ba::bwa_seq_t> ends[2];ends[0].resize(41);ends[1].resize(41);
    for(int i=0;i<41;++i) for(int j=0;j<2;++j) {
        auto &p=ends[j][i];p.mapQ=37;p.pos=100+i*200+(j?5:0);
        p.len=p.full_len=(i==40?150:20+i%16);
    }
    ba::bwa_seq_t *seqs[2]={ends[0].data(),ends[1].data()};
    ba::isize_info_t ii;
    CHECK(ba::infer_isize(41,seqs,&ii,1e-5,100000)==-1);
    CHECK(ii.avg<0);CHECK(ii.low==150);CHECK(ii.high<150);
    // Removing the unrelated long-read pair permits the same short overlaps.
    CHECK(ba::infer_isize(40,seqs,&ii,1e-5,100000)==0);
    CHECK(ii.avg>20);CHECK(ii.avg<40);
}

TEST_CASE("aln_meth: short-insert restores short overlap calibration in ordinary and meth paired output"
          * doctest::test_suite("unit/aln_meth"))
{
    bool chemistry = false, converted = false, rescue = false;
    SUBCASE("ordinary") {}
    SUBCASE("meth exact") { chemistry = true; }
    SUBCASE("meth converted") { chemistry = converted = true; }
    SUBCASE("ordinary with rescue enabled") { rescue = true; }
    SUBCASE("meth exact with rescue enabled") { chemistry = rescue = true; }
    SUBCASE("meth converted with rescue enabled") { chemistry = converted = rescue = true; }
    std::vector<std::string> one, two;
    for (int i = 0; i < 41; ++i) {
        const int start = 100 + 50 * i, len = i == 40 ? 150 : 30 + i % 16;
        std::string r1 = ref().c1.substr(start, len);
        std::string r2 = aln_test::revcomp(ref().c1.substr(start + 5, len));
        if (converted) { r1 = conv(r1, 'C', 'T'); r2 = conv(r2, 'G', 'A'); }
        one.push_back(r1); two.push_back(r2);
    }
    const std::vector<std::string> inputs = {write_fq("short-one.fq", one), write_fq("short-two.fq", two)};
    std::vector<std::string> args = {"-n", "0", "-l", "1024"};
    if (!rescue) args.push_back("-s");
    if (chemistry) args.push_back("--meth");
    const auto legacy = run_aln(args, inputs);
    REQUIRE(legacy.size() == 82);
    for (const auto &r : legacy) CHECK((r.flag & 2) == 0);
    args.push_back("--short-insert");
    const auto short_insert = run_aln(args, inputs);
    REQUIRE(short_insert.size() == 82);
    for (int i = 0; i < 41; ++i) for (int j = 0; j < 2; ++j) {
        CAPTURE(i); CAPTURE(j);
        const Rec &r = short_insert[2 * i + j];
        const Rec &old = legacy[2 * i + j];
        const int len = i == 40 ? 150 : 30 + i % 16;
        CHECK(r.name == "r" + std::to_string(i));
        const int start = 100 + 50 * i + 5 * j; // the fixture's mate start, 0-based
        CHECK(r.rname == "c1"); CHECK(r.pos == start + 1);
        CHECK(r.rnext == "="); CHECK(r.pnext == 101 + 50 * i + 5 * (1 - j));
        CHECK(r.cigar == std::to_string(len) + "M");
        CHECK(r.tlen == (j ? -1 : 1) * (len + 5));
        CHECK((r.flag & 16) == (j ? 16 : 0));
        CHECK((r.flag & 2) == (i < 40 ? 2 : 0));
        CHECK(old.mapq == 25); // -n 0 has no suboptimal mismatch stratum.
        CHECK(r.mapq == (i < 40 ? 50 : 25));
        CHECK(old.pos == r.pos); CHECK(old.cigar == r.cigar);
        CHECK(old.pnext == r.pnext); CHECK(old.tlen == r.tlen);
        CHECK(tag_value(r, "NM:i") == "0");
        const std::string aligned = j ? aln_test::revcomp(two[i]) : one[i];
        CHECK(tag_value(r, "MD:Z") == expected_md(ref().c1, start, aligned));
        if (chemistry) {
            CHECK(tag_value(r, "XR:Z") == (j ? "GA" : "CT"));
            CHECK(tag_value(r, "XG:Z") == "CT");
            CHECK(tag_value(r, "XM:Z") == expected_xm(ref().c1, start, aligned, true, false));
            CHECK(tag_value(old, "XM:Z") == tag_value(r, "XM:Z"));
        }
    }
    args.push_back("-A");
    const auto forced = run_aln(args, inputs);
    REQUIRE(forced.size() == 82);
    for (const auto &r : forced) CHECK((r.flag & 2) != 0);
}

TEST_CASE("aln_meth: short-insert installs a mate rescued at reference offset 0"
          * doctest::test_suite("unit/aln_meth"))
{
    // c1 is the first contig, so its first base is reference offset 0. The last pair's forward
    // read starts there and its mate covers the same 30 bases; with one strict mismatch the mate
    // is found only by rescue, at offset 0. An unmapped mate also has pos 0, so the rescue must
    // not be mistaken for "no change".
    bool meth = false;
    SUBCASE("ordinary") {}
    SUBCASE("meth") { meth = true; }
    std::vector<std::string> reads[2];
    for (int i = 0; i < 41; ++i) {
        const int start = 100 + 50 * i, len = 30 + i % 16;
        reads[0].push_back(ref().c1.substr(start, len));
        reads[1].push_back(aln_test::revcomp(ref().c1.substr(start + 5, len)));
    }
    reads[0].push_back(ref().c1.substr(0, 30));
    std::string mate = aln_test::revcomp(ref().c1.substr(0, 30));
    mate[15] = mate[15] == 'T' ? 'C' : 'T'; // strict under both ordinary and CT chemistry
    reads[1].push_back(mate);
    const std::vector<std::string> input = {write_fq("offset0-1.fq", reads[0]), write_fq("offset0-2.fq", reads[1])};
    std::vector<std::string> args = {"--short-insert", "-n", "0", "-l", "1024"};
    if (meth) args.push_back("--meth");
    const auto v = run_aln(args, input);
    REQUIRE(v.size() == 84);
    const auto &a = v[82], &b = v[83];
    CHECK(a.rname == "c1"); CHECK(a.pos == 1); CHECK(a.cigar == "30M"); CHECK((a.flag & 4) == 0);
    CHECK(b.rname == "c1"); CHECK(b.pos == 1); CHECK(b.cigar == "30M");
    CHECK((b.flag & 4) == 0); CHECK((b.flag & 16) != 0);
    CHECK(tag_value(b, "XT:A") == "M");
}

TEST_CASE("aln_meth: short-insert successfully rescues a singleton within unchanged rescue geometry"
          * doctest::test_suite("unit/aln_meth"))
{
    bool meth = false, converted = false;
    SUBCASE("ordinary") {}
    SUBCASE("meth exact") { meth = true; }
    SUBCASE("meth converted") { meth = converted = true; }
    std::vector<std::string> reads[2];
    for (int i = 0; i < 42; ++i) {
        const int start = 100 + 50 * i, len = i == 40 ? 150 : 30 + i % 16;
        std::string one = ref().c1.substr(start, i == 41 ? 20 : len);
        std::string two = aln_test::revcomp(ref().c1.substr(start + (i == 41 ? 20 : 5), i == 41 ? 30 : len));
        if (converted) { one = conv(one, 'C', 'T'); two = conv(two, 'G', 'A'); }
        if (i == 41) two[15] = two[15] == 'T' ? 'C' : 'T'; // strict under both ordinary and CT chemistry
        reads[0].push_back(one); reads[1].push_back(two);
    }
    const std::vector<std::string> input = {write_fq("short-rescue1.fq", reads[0]), write_fq("short-rescue2.fq", reads[1])};
    std::vector<std::string> args = {"--short-insert", "-n", "0", "-l", "1024"};
    if (meth) args.push_back("--meth");
    const auto rescued = run_aln(args, input);
    REQUIRE(rescued.size() == 84);
    const auto &a = rescued[82], &b = rescued[83];
    CHECK(a.rname == "c1"); CHECK(a.pos == 2151); CHECK(a.cigar == "20M");
    CHECK(b.rname == "c1"); CHECK(b.pos == 2171); CHECK(b.cigar == "30M");
    CHECK((a.flag & 4) == 0); CHECK((b.flag & 4) == 0);
    CHECK((a.flag & 2) != 0); CHECK((b.flag & 2) != 0); CHECK((b.flag & 16) != 0);
    CHECK(a.rnext == "="); CHECK(b.rnext == "="); CHECK(a.pnext == 2171); CHECK(b.pnext == 2151);
    CHECK(a.tlen == 50); CHECK(b.tlen == -50);
    CHECK(tag_value(b, "XT:A") == "M"); CHECK(tag_value(b, "NM:i") == "1");
    const std::string aligned = aln_test::revcomp(reads[1].back());
    CHECK(tag_value(b, "MD:Z") == expected_md(ref().c1, 2170, aligned));
    if (meth) {
        CHECK(tag_value(b, "XR:Z") == "GA"); CHECK(tag_value(b, "XG:Z") == "CT");
        CHECK(tag_value(b, "XM:Z") == expected_xm(ref().c1, 2170, aligned, true, false));
    }
    args.push_back("-s");
    const auto disabled = run_aln(args, input);
    REQUIRE(disabled.size() == 84);
    CHECK((disabled[83].flag & 4) != 0); CHECK((disabled[83].flag & 2) == 0);
    CHECK(disabled[83].cigar == "*"); CHECK(disabled[83].mapq == 0);
}

TEST_CASE("aln_meth: short-insert rescues a reverse mate whose overhang runs past the reference end"
          * doctest::test_suite("unit/aln_meth"))
{
    // The reverse-mate counterpart of the 5' overhang case: the last pair's fragment is the final
    // 35 bases of the reference (one contig, so its end is the reference end), and read 2 starts
    // with adapter, so in reference orientation its overhang runs past that end. Read 1 anchors
    // there; the rescue window from the anchor holds only the 35 fragment bases, fewer than read 2,
    // and local alignment clips the adapter.
    bool meth = false;
    SUBCASE("ordinary") {}
    SUBCASE("meth") { meth = true; }
    bwa_tests::TempDir tmp{"aln_meth_ref_end"};
    const std::string fa = tmp.unique_file();
    uint32_t seed = 752;
    const std::string contig = aln_test::lcg_dna(seed, 3000);
    REQUIRE(aln_test::write_test_fasta(fa, {{"end", contig}}));
    {
        std::vector<std::string> cmd = {"index", "--meth", fa};
        std::vector<char *> argv;
        for (auto &x : cmd) argv.push_back(&x[0]);
        argv.push_back(nullptr);
        optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
        optreset = 1;
#endif
        REQUIRE(bwa_index((int)cmd.size(), argv.data()) == 0);
    }
    const std::string adapter = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"; // 33 bases
    const int frag = 35, pos = (int)contig.size() - frag + 1;
    std::vector<std::string> reads[2];
    for (int i = 0; i < 40; ++i) {
        const std::string insert = contig.substr(100 + 60 * i, 30 + i % 11);
        reads[0].push_back(insert); reads[1].push_back(aln_test::revcomp(insert));
    }
    const std::string fragment = contig.substr(pos - 1, frag);
    reads[0].push_back(fragment);
    reads[1].push_back(adapter + aln_test::revcomp(fragment)); // 68 bases
    const std::vector<std::string> input = {write_fq_in(tmp.path(), "refend1.fq", reads[0]),
                                            write_fq_in(tmp.path(), "refend2.fq", reads[1])};
    std::vector<std::string> args = {"-n", "0", "-l", "1024"};
    if (meth) args.push_back("--meth");
    const auto stock = run_aln(args, input, fa, tmp.path());
    REQUIRE(stock.size() == 82);
    CHECK((stock[81].flag & 4) != 0); // read 2 of the end pair stays unmapped without the option
    args.push_back("--short-insert");
    const auto rescued = run_aln(args, input, fa, tmp.path());
    REQUIRE(rescued.size() == 82);
    const auto &a = rescued[80], &b = rescued[81];
    CHECK(a.rname == "end"); CHECK(a.pos == pos); CHECK(a.cigar == std::to_string(frag) + "M");
    CHECK((b.flag & 4) == 0); CHECK((b.flag & 16) != 0);
    CHECK(b.rname == "end"); CHECK(b.pos == pos);
    CHECK(b.cigar == std::to_string(frag) + "M" + std::to_string(adapter.size()) + "S");
    CHECK((a.flag & 2) != 0); CHECK((b.flag & 2) != 0);
    CHECK(tag_value(b, "XT:A") == "M");
    // Mate fields: both start at pos and span the fragment, so the insert is frag.
    CHECK(a.rnext == "="); CHECK(b.rnext == "="); CHECK(a.pnext == pos); CHECK(b.pnext == pos);
    CHECK(a.tlen == frag); CHECK(b.tlen == -frag);
    CHECK(a.mapq > 0); CHECK(b.mapq > 0); // a unique fragment: the rescue keeps both ends confident
    // Tags: the aligned bases match the reference, so NM is 0 and MD/XM follow from the reference.
    CHECK(tag_value(a, "NM:i") == "0"); CHECK(tag_value(b, "NM:i") == "0");
    CHECK(tag_value(a, "MD:Z") == expected_md(contig, pos - 1, fragment));
    CHECK(tag_value(b, "MD:Z") == expected_md(contig, pos - 1, fragment));
    if (meth) {
        CHECK(tag_value(a, "XR:Z") == "CT"); CHECK(tag_value(a, "XG:Z") == "CT");
        CHECK(tag_value(b, "XR:Z") == "GA"); CHECK(tag_value(b, "XG:Z") == "CT");
        CHECK(tag_value(a, "XM:Z") == expected_xm(contig, pos - 1, fragment, true, false));
        const std::string xm_b = tag_value(b, "XM:Z"); // the clipped adapter makes no calls
        REQUIRE(xm_b.size() == fragment.size() + adapter.size());
        CHECK(xm_b.substr(0, fragment.size()) == expected_xm(contig, pos - 1, fragment, true, false));
        CHECK(xm_b.substr(fragment.size()) == std::string(adapter.size(), '.'));
    }
}

TEST_CASE("aln_meth: short-insert rescues a mate whose 5' overhang runs past its anchor"
          * doctest::test_suite("unit/aln_meth"))
{
    // Read 1 starts with adapter and then covers the whole fragment, which read 2 also covers.
    // End-to-end search cannot place read 1; rescue can, once its window may cover the anchor's
    // own span, and the clipped adapter leaves the alignment inside the fragment.
    bool meth = false, converted = false;
    SUBCASE("ordinary") {}
    SUBCASE("meth exact") { meth = true; }
    SUBCASE("meth converted") { meth = converted = true; }
    const std::string adapter = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT";
    std::vector<std::string> reads[2];
    for (int i = 0; i < 41; ++i) {
        const int start = 100 + 50 * i, len = 30 + i % 11;
        std::string insert = ref().c1.substr(start, len);
        std::string one = converted ? conv(insert, 'C', 'T') : insert;
        std::string two = aln_test::revcomp(insert);
        if (converted) two = conv(two, 'G', 'A');
        if (i == 40) one = adapter + one;
        reads[0].push_back(one); reads[1].push_back(two);
    }
    const std::vector<std::string> input = {write_fq("overhang1.fq", reads[0]), write_fq("overhang2.fq", reads[1])};
    std::vector<std::string> args = {"-n", "0", "-l", "1024"};
    if (meth) args.push_back("--meth");
    const auto stock = run_aln(args, input);
    REQUIRE(stock.size() == 82);
    CHECK((stock[80].flag & 4) != 0); // read 1 of the adapter pair stays unmapped without the option
    args.push_back("--short-insert");
    const auto rescued = run_aln(args, input);
    REQUIRE(rescued.size() == 82);
    const auto &a = rescued[80], &b = rescued[81];
    const int pos = 100 + 50 * 40 + 1, len = 30 + 40 % 11;
    CHECK(b.rname == "c1"); CHECK(b.pos == pos); CHECK(b.cigar == std::to_string(len) + "M");
    CHECK((a.flag & 4) == 0); CHECK(a.rname == "c1"); CHECK(a.pos == pos);
    CHECK(a.cigar == std::to_string(adapter.size()) + "S" + std::to_string(len) + "M");
    CHECK((a.flag & 2) != 0); CHECK((b.flag & 2) != 0);
    CHECK(tag_value(a, "XT:A") == "M");
    // Mate fields: both start at pos and span len reference bases, so the insert is len.
    CHECK(a.rnext == "="); CHECK(b.rnext == "="); CHECK(a.pnext == pos); CHECK(b.pnext == pos);
    CHECK(a.tlen == len); CHECK(b.tlen == -len);
    CHECK(a.mapq > 0); CHECK(b.mapq > 0); // a unique fragment: the rescue keeps both ends confident
    // Tags: the aligned bases match the reference (conversions are free under --meth), so NM is 0
    // and MD/XM follow from the reference and the aligned segment of each read.
    const std::string aligned_a = reads[0].back().substr(adapter.size()), aligned_b = aln_test::revcomp(reads[1].back());
    CHECK(tag_value(a, "NM:i") == "0"); CHECK(tag_value(b, "NM:i") == "0");
    CHECK(tag_value(a, "MD:Z") == expected_md(ref().c1, pos - 1, aligned_a));
    CHECK(tag_value(b, "MD:Z") == expected_md(ref().c1, pos - 1, aligned_b));
    if (meth) {
        CHECK(tag_value(a, "XR:Z") == "CT"); CHECK(tag_value(a, "XG:Z") == "CT");
        CHECK(tag_value(b, "XR:Z") == "GA"); CHECK(tag_value(b, "XG:Z") == "CT");
        CHECK(tag_value(b, "XM:Z") == expected_xm(ref().c1, pos - 1, aligned_b, true, false));
        const std::string xm_a = tag_value(a, "XM:Z"); // the clipped adapter makes no calls
        REQUIRE(xm_a.size() == adapter.size() + aligned_a.size());
        CHECK(xm_a.substr(0, adapter.size()) == std::string(adapter.size(), '.'));
        CHECK(xm_a.substr(adapter.size()) == expected_xm(ref().c1, pos - 1, aligned_a, true, false));
    }
    for (int i = 0; i < 40; ++i) { // the coincident starts of the other pairs are proper too
        CHECK((rescued[2 * i].flag & 2) != 0); CHECK((rescued[2 * i + 1].flag & 2) != 0);
    }
}

TEST_CASE("aln_meth: short-insert cap rescue skips nonrepresentable likelihoods without losing the batch"
          * doctest::test_suite("unit/aln_meth"))
{
    // Narrow calibration plus a lookup-capped 70bp mate outside its likelihood support. The mate
    // is poly-T, so a 4,700-base poly-A run gives it more placements than the default --meth lookup
    // budget (p_best + p_second = 4,596 rows) while the genome stays a few kilobases.
    // The control calibrates on 90-91bp inserts instead, so the same anchor and capped mate form a
    // pair with a finite penalty: cap rescue must then install the mate, which shows the rejected
    // case evaluates the candidate rather than skipping it.
    bool finite = false;
    SUBCASE("unrepresentable likelihood") {}
    SUBCASE("finite-penalty control") { finite = true; }
    bwa_tests::TempDir tmp{"aln_meth_short_cap"}; // this case's index, reads and output, removed when it ends
    const std::string fa = tmp.path() + "/short-cap.fa";
    uint32_t state = 77;
    std::string genome = aln_test::lcg_dna(state, 5000);
    const std::string repeat(70, 'A');
    genome.replace(120, 70, repeat);
    genome += std::string(4700, 'A') + aln_test::lcg_dna(state, 30);
    REQUIRE(aln_test::write_test_fasta(fa, {{"cap", genome}}));
    std::vector<std::string> index_args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : index_args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)index_args.size(), argv.data()) == 0);
    std::vector<std::string> reads[2];
    for (int i = 0; i < 22; ++i) {
        std::string one, two;
        if (i < 20) {
            const int start = 1000 + 200 * i;
            const int shift = (finite ? 40 : 5) + i % 2;
            one = genome.substr(start, 50); two = aln_test::revcomp(genome.substr(start + shift, 50));
        } else if (i == 20) { one = genome.substr(100, 20); two = aln_test::revcomp(repeat); }
        else one = two = std::string(150, 'N');
        reads[0].push_back(one); reads[1].push_back(two);
    }
    const std::vector<std::string> input = {write_fq_in(tmp.path(), "short-cap1.fq", reads[0]),
                                            write_fq_in(tmp.path(), "short-cap2.fq", reads[1])};
    const auto output = run_aln({"--meth", "--short-insert", "-n", "0", "-l", "1024"}, input, fa, tmp.path());
    REQUIRE(output.size() == 44);
    for (int i = 0; i < 20; ++i) for (int j = 0; j < 2; ++j) {
        const auto &r = output[2*i+j];
        CHECK(r.rname == "cap"); CHECK(r.pos == 1001 + 200*i + (j ? (finite ? 40 : 5)+i%2 : 0));
        CHECK(r.cigar == "50M"); CHECK((r.flag & 2) != 0);
    }
    const auto &anchor = output[40], &mate = output[41];
    CHECK(anchor.pos == 101); CHECK(anchor.cigar == "20M"); CHECK((anchor.flag & 2) == 0);
    CHECK((mate.flag & 2) == 0); CHECK(mate.mapq == 0);
    if (finite) {
        // The poly-A run at offset 120 is the only exact placement inside the fragment.
        CHECK(tag_value(mate, "XT:A") == "M");
        CHECK(mate.rname == "cap"); CHECK(mate.pos == 121);
        CHECK(mate.cigar == "70M"); CHECK((mate.flag & 16) != 0);
    } else {
        CHECK((mate.tag.count("XT:A") == 0 || mate.tag.at("XT:A") != "M"));
    }
    CHECK((output[42].flag & 4) != 0); CHECK((output[43].flag & 4) != 0);
}

TEST_CASE("aln_meth: short-insert active estimates retain neutral ceilings and incomplete restrictions"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str()); fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::aln_meth_opt_t mo;
    mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
    ba::aln_meth_opt_finish(&mo);
    auto *gap = ba::gap_init_opt(); auto *pe = ba::bwa_init_pe_opt();
    pe->short_insert = 1;
    ba::bwase_initialize();
    ba::bwa_seq_t calibration[2][41] = {};
    for (int j = 0; j < 2; ++j) for (int i = 0; i < 41; ++i) {
        auto &p = calibration[j][i]; p.mapQ = 37;
        p.len = p.full_len = i == 40 ? 150 : 30 + i % 16;
        p.pos = 100 + 50 * i + j * 5;
    }
    ba::bwa_seq_t *cal[2] = {calibration[0], calibration[1]};
    ba::isize_info_t ii = {}, none = {}; none.avg = -1;
    ba::bwa_pe_isize_ref(mr.bns->l_pac, 41, cal, &ii, pe, &none);
    REQUIRE(ii.avg > 0); REQUIRE(ii.high > 0); REQUIRE(ii.high_bayesian > 45);
    for (int incomplete : {0, (int)ba::ALN_METH_BIND_M, (int)ba::ALN_METH_BIND_BEST}) {
        CAPTURE(incomplete);
        ba::bwa_seq_t *seqs[2]; ba::bwa_seqio_t *input[2]; int n[2];
        for (int j = 0; j < 2; ++j) {
            const std::string read = j ? aln_test::revcomp(ref().c1.substr(105, 35)) : ref().c1.substr(100, 35);
            input[j] = ba::bwa_seq_open(write_fq(j ? "short-guard2.fq" : "short-guard1.fq", {read}).c_str());
            seqs[j] = ba::bwa_read_seq(input[j], 1, &n[j], BWA_MODE_COMPREAD, 0);
            REQUIRE(n[j] == 1);
        }
        ba::aln_meth_read_t result[2]; ba::aln_meth_read_t *r[2] = {result, result + 1};
        for (int j = 0; j < 2; ++j) {
            ba::aln_meth_occ_t o; o.rid = 0; o.hyp = 1; o.strand = j; o.pos = 100 + j * 5;
            o.alignment.rb = o.pos; o.alignment.re = o.pos + 35; o.alignment.cigar = {35u << 4};
            result[j].occ.push_back(o); result[j].main = 0; result[j].c1 = 1;
        }
        result[0].flags = incomplete;
        store_pair(r); ba::aln_meth_pe_stage1(gap, 1, seqs, r);
        // A neutral conversion-selected main locus must not gain independent evidence from its mate.
        result[0].n_conv_moved = 1; result[0].conv_gap = 2;
        if (!incomplete) seqs[0]->mapQ = 12;
        uint64_t total[2] = {}, mapped[2] = {};
        ba::aln_meth_pe_stage2(&mr, &mo, gap, pe, &ii, 1, seqs, r, total, mapped);
        CHECK(seqs[0]->pos == 100); CHECK(seqs[1]->pos == 105);
        CHECK(result[0].main == 0); CHECK(result[0].hyp == 1); CHECK(result[1].hyp == 1);
        if (incomplete) {
            CHECK((int)seqs[0]->mapQ == 0); CHECK((int)seqs[0]->c1 == 0);
            CHECK((seqs[0]->extra_flag & SAM_FPP) == 0);
            CHECK((seqs[1]->extra_flag & SAM_FPP) == 0);
            // Cap rescue may now search the overlapping mate's span and re-place a best-capped end
            // there, still at MAPQ 0 and unpaired; an end capped by -m is never rescued.
            CHECK(((int)seqs[0]->type == BWA_TYPE_MATESW) == (incomplete == (int)ba::ALN_METH_BIND_BEST));
        } else {
            CHECK((int)seqs[0]->mapQ == 12);
            CHECK((seqs[0]->extra_flag & SAM_FPP) != 0);
            CHECK((seqs[1]->extra_flag & SAM_FPP) != 0);
        }
        for (int j = 0; j < 2; ++j) { ba::bwa_free_read_seq(1, seqs[j]); ba::bwa_seq_close(input[j]); }
    }
    free(gap); free(pe); ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: rescue windows belong to the anchor contig at both boundaries")
{
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    auto *opt=ba::gap_init_opt();auto *pe=ba::bwa_init_pe_opt();ba::bwase_initialize();
    bool conversion_guard=false,cap_bound=false,rescued_moved=false;
    SUBCASE("ordinary anchors") {}
    SUBCASE("cap-bound no-hit ends use bounded rescue without proper-pair claims") {cap_bound=true;}
    SUBCASE("conversion-selected anchors retain their ceiling") {conversion_guard=true;}
    SUBCASE("a rescued end leaves its conversion-selected locus and ceiling") {rescued_moved=true;}
    struct Case {int rid,strand,anchor,target_rid,target;bool rescued;};
    const Case cases[]={{0,0,2920,1,70,false},{1,1,110,1,10,true},
                        {1,0,50,1,180,true},{0,1,2900,0,2800,true},
                        {0,0,2950,1,70,false},{1,1,0,0,2900,false},
                        {0,1,150,0,0,true}}; // the unmapped mate's pos is 0 too
    for(const auto &c:cases) {
        CAPTURE(c.rid);CAPTURE(c.strand);CAPTURE(c.anchor);
        const std::string &genome=c.target_rid?ref().c2:ref().c1;
        std::string mate=genome.substr(c.target,50);
        if(!c.strand) mate=aln_test::revcomp(mate);
        ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *inputs[2];int n[2];
        for(int j=0;j<2;++j) {
            inputs[j]=ba::bwa_seq_open(write_fq(j?"boundary2.fq":"boundary1.fq",{j?mate:std::string(50,'A')}).c_str());
            seqs[j]=ba::bwa_read_seq(inputs[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);
        }
        ba::aln_meth_read_t result[2];ba::aln_meth_read_t *r[2]={result,result+1};
        ba::aln_meth_occ_t o{};o.rid=c.rid;o.strand=c.strand;o.hyp=1-c.strand;
        o.pos=mr.bns->anns[c.rid].offset+c.anchor;o.alignment.rb=o.pos;o.alignment.re=o.pos+50;
        o.alignment.cigar={50u<<4};result[0].occ.push_back(o);result[0].main=0;result[0].c1=1;
        if(cap_bound) {
            result[1].flags=ba::ALN_METH_BIND_BEST;
            result[1].hits.reserve(64); // spare capacity
        }
        if(conversion_guard) {result[0].n_conv_moved=1;result[0].conv_gap=3;result[0].c2=1;}
        if(rescued_moved) {
            // The mate's own conversion-selected locus (ceiling min(60,6*1) = 6) is unpaired:
            // same strand as the anchor, well away from the rescue window.
            ba::aln_meth_occ_t m=o;m.rid=0;m.pos=mr.bns->anns[0].offset+1500;
            m.alignment.rb=m.pos;m.alignment.re=m.pos+50;
            result[1].occ.push_back(m);result[1].main=0;result[1].c1=1;result[1].c2=1;
            result[1].n_conv_moved=1;result[1].conv_gap=1;
        }
        store_pair(r);ba::aln_meth_pe_stage1(opt,1,seqs,r);
        if(conversion_guard) CHECK((int)seqs[0]->mapQ==18);
        if(rescued_moved) {CHECK((int)seqs[0]->mapQ==37);CHECK((int)seqs[1]->mapQ==6);}
        ba::isize_info_t ii={};ii.avg=190;ii.std=10;ii.ap_prior=1e-5;ii.low=100;ii.high=250;ii.high_bayesian=250;
        uint64_t total[2]={},mapped[2]={};ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
        if(c.rescued) {
            CHECK((int)seqs[1]->type==BWA_TYPE_MATESW);
            CHECK(seqs[1]->pos==(bwtint_t)(mr.bns->anns[c.rid].offset+c.target));
            CHECK(((seqs[1]->extra_flag&SAM_FPP)!=0)==!cap_bound);
            CHECK(result[1].hyp==o.hyp);
            if(cap_bound) {
                CHECK((int)seqs[1]->mapQ==0);CHECK((int)seqs[1]->c1==0);CHECK((int)seqs[1]->c2==0);
                CHECK((int)seqs[0]->mapQ==37);CHECK((seqs[0]->extra_flag&SAM_FPP)==0);
                REQUIRE(result[1].hits.size()==1);CHECK(result[1].hits[0].cost==0);
                CHECK(result[1].hits.capacity()==1); // the rescue releases the old capacity
                CHECK(cigar_of(result[1],result[1].hits[0])==std::vector<uint32_t>{50u<<4});
            }
            if(conversion_guard) {CHECK((int)seqs[0]->mapQ==10);CHECK((int)seqs[1]->mapQ==10);}
            // Rescue moved the mate off that locus, so its MAPQ is the pair's, 37 - 6/2 - 8 = 26,
            // not the old locus's ceiling of 6.
            if(rescued_moved) {CHECK((int)seqs[0]->mapQ==26);CHECK((int)seqs[1]->mapQ==26);}
            if(seqs[1]->md) CHECK(std::string(seqs[1]->md)=="50");
            else CHECK(seqs[1]->md!=nullptr);
        } else if(!rescued_moved) {
            CHECK((int)seqs[1]->type==BWA_TYPE_NO_MATCH);
            CHECK((seqs[0]->extra_flag&SAM_FPP)==0);CHECK((seqs[1]->extra_flag&SAM_FPP)==0);
        } else {
            CHECK((int)seqs[1]->type!=BWA_TYPE_MATESW);CHECK((int)seqs[1]->mapQ<=6);
        }
        for(int j=0;j<2;++j){ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(inputs[j]);}
    }
    free(pe);free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: an incomplete end's worse-cost loci never reach paired SAM output"
          * doctest::test_suite("unit/aln_meth"))
{
    // An incomplete end kept for pairing keeps only its main hit (and, while duplicate copies are
    // left to draw, its other best-cost loci). The records must be the same as when every locus was
    // kept: pairing, mate rescue, cap rescue and XA must never read past the main hit. The worse
    // locus shares the anchor's hypothesis at a proper-pair distance, so pairing takes it when the
    // end is complete (the positive control below). Cap rescue reads only the end's main-hit cost
    // as a bound and searches the window, where the mate aligns at 1010, not at 940.
    namespace ba=bwa_aln;
    bwa_tests::TempDir tmp{"aln_meth_worse_loci"}; // this case's reads, removed when it ends
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    auto *opt=ba::gap_init_opt();auto *pe=ba::bwa_init_pe_opt();ba::bwase_initialize();
    // Read 1 anchors on c2 (reverse, at 1110). Read 2 is c2[1010, 1060), forward: its true
    // locus, which cap rescue finds. The worse locus at c2+940 is also a proper-pair distance
    // away, but not where the read aligns, so only a reader of the dropped locus can report it.
    const std::string mate=ref().c2.substr(1010,50);
    const int64_t c1_off=mr.bns->anns[0].offset,c2_off=mr.bns->anns[1].offset;
    auto locus=[](int rid,int strand,int64_t pos,int64_t cost) {
        ba::aln_meth_occ_t o;o.rid=rid;o.strand=strand;o.hyp=1-strand;o.pos=pos;o.cost=cost;
        o.alignment.rb=pos;o.alignment.re=pos+50;o.alignment.cigar={50u<<4};
        o.n_mm=(int)(cost/3);
        return o;
    };
    for(int flags:{(int)ba::ALN_METH_BIND_BEST,(int)ba::ALN_METH_BIND_M,
                  (int)(ba::ALN_METH_BIND_M|ba::ALN_METH_BIND_BEST)}) for(int drawn:{0,1}) {
        CAPTURE(flags);CAPTURE(drawn);
        // filtered: 0 keeps every locus, 1 only the best-cost ones (a read with duplicate copies
        // left to draw), 2 only the main hit (what pairing gets).
        std::string sam[3];
        for(int filtered=0;filtered<3;++filtered) {
            ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *inputs[2];int n[2];
            for(int j=0;j<2;++j) {
                inputs[j]=ba::bwa_seq_open(write_fq_in(tmp.path(),j?"worse2.fq":"worse1.fq",{j?mate:std::string(50,'A')}).c_str());
                seqs[j]=ba::bwa_read_seq(inputs[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);
            }
            ba::aln_meth_read_t result[2];ba::aln_meth_read_t *r[2]={result,result+1};
            result[0].occ.push_back(locus(1,1,c2_off+1110,0));result[0].main=0;result[0].c1=1;
            // The incomplete end, in canonical order: two best-cost loci on c1 and, unless
            // filtered, a worse one on c2 beside the anchor. c1/c2 count all three either way.
            auto &rm=result[1];
            if(filtered<2 || !drawn) rm.occ.push_back(locus(0,0,c1_off+100,0));
            if(filtered<2 || drawn) rm.occ.push_back(locus(0,0,c1_off+600,0));
            if(!filtered) rm.occ.push_back(locus(1,0,c2_off+940,3));
            for(auto &o:rm.occ) o.hyp=result[0].occ[0].hyp; // pairable with the anchor
            rm.main=filtered==2?0:drawn;rm.c1=2;rm.c2=1;rm.flags=flags;
            store_pair(r);ba::aln_meth_pe_stage1(opt,1,seqs,r);
            ba::isize_info_t ii={};ii.avg=190;ii.std=10;ii.ap_prior=1e-5;ii.low=100;ii.high=250;ii.high_bayesian=250;
            uint64_t total[2]={},mapped[2]={};ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
            kstring_t text={0,0,nullptr};
            ba::aln_meth_print_sam1(&text,&mr,&mo,seqs[0],result,1,seqs[1],BWA_MODE_COMPREAD,30);
            ba::aln_meth_print_sam1(&text,&mr,&mo,seqs[1],result+1,0,seqs[0],BWA_MODE_COMPREAD,30);
            sam[filtered].assign(text.s,text.l);free(text.s);
            // An incomplete end is never a proper pair, and never placed at the dropped locus.
            CHECK((seqs[1]->extra_flag&SAM_FPP)==0);
            CHECK(seqs[1]->pos!=(bwtint_t)(c2_off+940));
            // The test exercises what it claims: cap rescue places a BIND_BEST end at its true
            // locus, also with an independent BIND_M stop. BIND_M alone keeps its drawn locus.
            if(flags&ba::ALN_METH_BIND_BEST) {
                CHECK(seqs[1]->pos==(bwtint_t)(c2_off+1010));CHECK((int)seqs[1]->type==BWA_TYPE_MATESW);
            } else {
                CHECK(seqs[1]->pos==(bwtint_t)(c1_off+(drawn?600:100)));
            }
            for(int j=0;j<2;++j){ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(inputs[j]);}
        }
        CHECK(sam[0]==sam[1]); CHECK(sam[0]==sam[2]);
        CHECK(sam[0].find("XA:Z:")==std::string::npos);
        // Independent oracle for both records. Read 1 is poly-A placed reverse at c2:1110, so it
        // prints as poly-T; both ends take the anchor's GA genome strand, where a reference G read
        // as A is a conversion, not an edit. A BIND_BEST end is cap-rescued to its true locus
        // (XT:A:M); a BIND_M end keeps its drawn locus as a repeat (XT:A:R). Neither incomplete
        // end has a unique-hit count, so only the anchor carries X0/X1.
        const bool rescued=(flags&ba::ALN_METH_BIND_BEST)!=0;
        const std::string &mate_genome=rescued?ref().c2:ref().c1;
        const int mate_start=rescued?1010:(drawn?600:100);
        const std::string anchor_read(50,'T'),quals(50,'I');
        auto edits=[](const std::string &g,int at,const std::string &a) {
            int nm=0;
            for(size_t i=0;i<a.size();++i) nm+=a[i]!=g[at+i] && !(g[at+i]=='G' && a[i]=='A');
            return std::to_string(nm);
        };
        const std::string mate_rname=rescued?"c2":"c1",anchor_next=rescued?"=":"c1";
        const std::string want=
            "r0\t81\tc2\t1111\t37\t50M\t"+anchor_next+"\t"+std::to_string(mate_start+1)+"\t"+(rescued?"-150":"0")+
            "\t"+anchor_read+"\t"+quals+"\tXT:A:U\tNM:i:"+edits(ref().c2,1110,anchor_read)+
            "\tSM:i:37\tAM:i:0\tX0:i:1\tX1:i:0\tMD:Z:"+expected_md(ref().c2,1110,anchor_read)+
            "\tXR:Z:CT\tXG:Z:GA\tXM:Z:"+expected_xm(ref().c2,1110,anchor_read,false,false)+"\n"+
            "r0\t161\t"+mate_rname+"\t"+std::to_string(mate_start+1)+"\t0\t50M\t"+(rescued?"=":"c2")+"\t1111\t"+
            (rescued?"150":"0")+"\t"+mate+"\t"+quals+"\tXT:A:"+(rescued?"M":"R")+
            "\tNM:i:"+edits(mate_genome,mate_start,mate)+"\tSM:i:0\tAM:i:0\tMD:Z:"+
            expected_md(mate_genome,mate_start,mate)+"\tXR:Z:GA\tXG:Z:GA\tXM:Z:"+
            expected_xm(mate_genome,mate_start,mate,false,false)+"\n";
        CHECK(sam[0]==want);
    }
    {
        // Positive control: the same end, complete, with every locus kept, pairs at the worse locus,
        // so the incomplete cases above would report it if anything read past the main hit.
        ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *inputs[2];int n[2];
        for(int j=0;j<2;++j) {
            inputs[j]=ba::bwa_seq_open(write_fq_in(tmp.path(),j?"worse2.fq":"worse1.fq",{j?mate:std::string(50,'A')}).c_str());
            seqs[j]=ba::bwa_read_seq(inputs[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);
        }
        ba::aln_meth_read_t result[2];ba::aln_meth_read_t *r[2]={result,result+1};
        result[0].occ.push_back(locus(1,1,c2_off+1110,0));result[0].main=0;result[0].c1=1;
        auto &rm=result[1];
        rm.occ.push_back(locus(0,0,c1_off+100,0));
        rm.occ.push_back(locus(0,0,c1_off+600,0));
        rm.occ.push_back(locus(1,0,c2_off+940,3));
        for(auto &o:rm.occ) o.hyp=result[0].occ[0].hyp;
        rm.main=0;rm.c1=2;rm.c2=1;rm.flags=0;
        store_pair(r);ba::aln_meth_pe_stage1(opt,1,seqs,r);
        ba::isize_info_t ii={};ii.avg=190;ii.std=10;ii.ap_prior=1e-5;ii.low=100;ii.high=250;ii.high_bayesian=250;
        uint64_t total[2]={},mapped[2]={};ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
        CAPTURE(seqs[1]->pos-c2_off);
        CHECK(seqs[1]->pos==(bwtint_t)(c2_off+940));
        CHECK((seqs[1]->extra_flag&SAM_FPP)!=0);
        for(int j=0;j<2;++j){ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(inputs[j]);}
    }
    // Cap rescue bounds the candidate by the main hit's cost, not the first locus's. The mate now
    // has one edit that is no conversion on either strand (a reference A or T read as C), so its
    // window candidate at c2:1010 costs one mismatch. With a cost-0 main hit after a cost-3 locus
    // that candidate is worse than the bound and must be rejected; with the main hit at the
    // candidate's own cost (the control) it is installed, which pins the candidate's cost.
    std::string edited=mate;
    const size_t edit=edited.find_first_of("AT",10);
    REQUIRE(edit!=std::string::npos);edited[edit]='C';
    for(bool control:{false,true}) {
        CAPTURE(control);
        ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *inputs[2];int n[2];
        for(int j=0;j<2;++j) {
            inputs[j]=ba::bwa_seq_open(write_fq_in(tmp.path(),j?"bound2.fq":"bound1.fq",{j?edited:std::string(50,'A')}).c_str());
            seqs[j]=ba::bwa_read_seq(inputs[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);
        }
        ba::aln_meth_read_t result[2];ba::aln_meth_read_t *r[2]={result,result+1};
        result[0].occ.push_back(locus(1,1,c2_off+1110,0));result[0].main=0;result[0].c1=1;
        auto &rm=result[1];
        if(control) {rm.occ.push_back(locus(0,0,c1_off+100,3));rm.main=0;rm.c1=1;rm.c2=0;}
        else {
            rm.occ.push_back(locus(0,0,c1_off+600,3));rm.occ.push_back(locus(0,0,c1_off+100,0));
            rm.main=1;rm.c1=1;rm.c2=1;
        }
        for(auto &o:rm.occ) o.hyp=result[0].occ[0].hyp;
        rm.flags=ba::ALN_METH_BIND_BEST;
        store_pair(r);ba::aln_meth_pe_stage1(opt,1,seqs,r);
        ba::isize_info_t ii={};ii.avg=190;ii.std=10;ii.ap_prior=1e-5;ii.low=100;ii.high=250;ii.high_bayesian=250;
        uint64_t total[2]={},mapped[2]={};ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
        if(control) {
            CHECK(seqs[1]->pos==(bwtint_t)(c2_off+1010));CHECK((int)seqs[1]->type==BWA_TYPE_MATESW);
            CHECK(seqs[1]->score==3);CHECK((int)seqs[1]->n_mm==1);
        } else {
            CHECK(seqs[1]->pos==(bwtint_t)(c1_off+100));CHECK((int)seqs[1]->type!=BWA_TYPE_MATESW);
        }
        for(int j=0;j<2;++j){ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(inputs[j]);}
    }
    free(pe);free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: eligible pairs aggregate ties across separate contigs")
{
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::bwase_initialize();auto *pe=ba::bwa_init_pe_opt();
    for(int second_cost:{3,6,9}) {
        ba::bwa_seq_t reads[2]={};ba::bwa_seq_t *p[2]={reads,reads+1};
        ba::bwt_aln1_t hits[2][2]={};
        for(int j=0;j<2;++j){p[j]->len=p[j]->full_len=50;p[j]->type=BWA_TYPE_UNIQUE;
            p[j]->mapQ=p[j]->seQ=37;p[j]->aln=hits[j];}
        p[0]->pos=100;p[0]->strand=0;p[1]->pos=3100;p[1]->strand=1;
        hits[1][0].score=3;hits[1][1].score=second_cost;
        std::vector<pair64_t> rows={{100,0},{200,3},{3100,4},{3200,7}};
        for(int k=0;k<600;++k) rows.push_back({(uint64_t)(mr.bns->anns[4].offset+50+100*k),0});
        pair64_v v;v.a=rows.data();v.n=v.m=rows.size();
        ba::isize_info_t ii={};ii.avg=ii.std=-1;
        ba::bwa_pe_pairing_same_contig(mr.bns,p,&v,pe,3,&ii);
        CHECK(p[0]->pos==100);CHECK(p[1]->pos==200);
        CHECK((p[0]->extra_flag&SAM_FPP)!=0);
        // One competing pair on another contig: tie0, score-gap30/2=15, poor competitor23.
        CHECK((int)p[1]->mapQ==(second_cost==3?0:second_cost==6?15:23));
    }
    free(pe);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: a pair whose insert penalty underflows is not scored")
{
    // A very narrow estimate (std sqrt(.2)) puts a 100 bp insert about 222 standard deviations
    // below the mean: erfc underflows to 0 and the penalty is +inf, which cannot be converted to
    // an int. The candidate is skipped, as --meth cap rescue skips it, so the reads stay unpaired.
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::bwase_initialize();auto *pe=ba::bwa_init_pe_opt();
    for(const bool tail:{true,false}) {
        CAPTURE(tail);
        ba::bwa_seq_t reads[2]={};ba::bwa_seq_t *p[2]={reads,reads+1};
        ba::bwt_aln1_t hits[2][1]={};
        for(int j=0;j<2;++j){p[j]->len=p[j]->full_len=50;p[j]->type=BWA_TYPE_UNIQUE;
            p[j]->mapQ=p[j]->seQ=37;p[j]->aln=hits[j];}
        p[0]->pos=100;p[0]->strand=0;p[1]->pos=150;p[1]->strand=1;
        std::vector<pair64_t> rows={{100,0},{150,3}};
        pair64_v v;v.a=rows.data();v.n=v.m=rows.size();
        ba::isize_info_t ii={};ii.avg=tail?199.5:100.0;ii.std=std::sqrt(.2);
        ii.low=1;ii.high=300;ii.high_bayesian=300;
        ba::bwa_pe_pairing_same_contig(mr.bns,p,&v,pe,3,&ii);
        // The control (insert at the mean) pairs, so the skip is what leaves the tail case unpaired.
        CHECK(((p[0]->extra_flag&SAM_FPP)!=0)==!tail);
        CHECK(((p[1]->extra_flag&SAM_FPP)!=0)==!tail);
    }
    free(pe);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: valid same-contig pair wins over cheaper cross-contig placement")
{
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    auto *opt=ba::gap_init_opt();auto *pe=ba::bwa_init_pe_opt();pe->is_sw=0;ba::bwase_initialize();
    bool large=false;
    SUBCASE("ordinary retained strata") {}
    SUBCASE("more than 500 retained distinct loci") {large=true;}
    for(int max_insert:{200,500}) {
        pe->max_isize=max_insert;
        ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *inputs[2];int n[2];
        for(int j=0;j<2;++j){inputs[j]=ba::bwa_seq_open(write_fq(j?"valid2.fq":"valid1.fq",{std::string(50,'A')}).c_str());
            seqs[j]=ba::bwa_read_seq(inputs[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);}
        ba::aln_meth_read_t result[2];ba::aln_meth_read_t *r[2]={result,result+1};
        for(int j=0;j<2;++j){ba::aln_meth_occ_t o{};o.rid=j;o.hyp=1;o.strand=j;o.pos=j?3100:2800;
            o.alignment.rb=o.pos;o.alignment.re=o.pos+50;o.alignment.cigar={50u<<4};
            result[j].occ.push_back(o);result[j].main=0;result[j].c1=1;}
        auto valid=result[1].occ[0];valid.rid=0;valid.pos=2900;valid.cost=3;valid.n_mm=1;
        valid.alignment.rb=2900;valid.alignment.re=2950;result[1].occ.push_back(valid);result[1].c2=1;
        for(int k=0;k<(large?600:0);++k) {
            auto extra=result[0].occ[0];extra.rid=4;extra.pos=mr.bns->anns[4].offset+50+100*k;
            extra.cost=3;extra.n_mm=1;extra.alignment.rb=extra.pos;extra.alignment.re=extra.pos+50;
            result[0].occ.push_back(extra);
        }
        result[0].c2+=large?600:0;
        store_pair(r);ba::aln_meth_pe_stage1(opt,1,seqs,r);ba::isize_info_t ii={};ii.avg=ii.std=-1;
        uint64_t total[2]={},mapped[2]={};ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
        CHECK(result[1].main==1);CHECK(seqs[1]->pos==2900);CHECK(seqs[1]->score==3);
        CHECK((seqs[0]->extra_flag&SAM_FPP)!=0);CHECK((seqs[1]->extra_flag&SAM_FPP)!=0);
        // The large worse stratum makes the unchanged anchor MAPQ 0 under stock accounting.
        CHECK((int)seqs[1]->mapQ==(large?0:29));CHECK(ba::pos_5(seqs[1])-ba::pos_5(seqs[0])==150);
        for(int j=0;j<2;++j){ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(inputs[j]);}
    }
    free(pe);free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: CpG per-base tags and costs follow original reference on both strands")
{
    const int start=500;const std::string window=ref().c1.substr(start,50);
    std::vector<std::string> reads;
    for(int strand=0;strand<2;++strand) {
        std::string aligned=window;bool inside=false,outside=false;
        for(int k=3;k<47;++k) if(window[k]==(strand?'G':'C')) {
            const bool cpg=strand?ref().c1[start+k-1]=='C':ref().c1[start+k+1]=='G';
            if((cpg&&!inside)||(!cpg&&!outside)) {
                aligned[k]=strand?'A':'T';if(cpg) inside=true;else outside=true;
            }
        }
        REQUIRE(inside);REQUIRE(outside);
        reads.push_back(strand?aln_test::revcomp(aligned):aligned);
    }
    const std::string fq=write_fq("cpg-both.fq",reads);
    for(const char *mode:{"genomic","neutral"}) {
        const auto hits=run_aln({"--meth=taps","--meth-context","cpg","--meth-scoring",mode,"-n","20","-l","1024"},{fq});
        REQUIRE(hits.size()==2);
        for(int strand=0;strand<2;++strand) {
            const std::string aligned=strand?aln_test::revcomp(reads[strand]):reads[strand];
            int expected_nm=0;
            for(int k=0;k<50;++k) if(aligned[k]!=window[k]) {
                const int pos=start+k;
                const bool free=strand ? window[k]=='G'&&ref().c1[pos-1]=='C'
                                       : window[k]=='C'&&ref().c1[pos+1]=='G';
                if(!free) ++expected_nm;
            }
            CAPTURE(strand);CAPTURE(mode);
            CHECK(hits[strand].rname=="c1");CHECK(hits[strand].pos==501);
            CHECK(hits[strand].cigar=="50M");
            CHECK(tag_value(hits[strand],"NM:i")==std::to_string(expected_nm));
            CHECK(tag_value(hits[strand],"MD:Z")==expected_md(ref().c1,start,aligned));
            CHECK(tag_value(hits[strand],"XM:Z")==expected_xm(ref().c1,start,aligned,!strand,true));
            CHECK(tag_value(hits[strand],"XG:Z")== (strand?"GA":"CT"));
        }
    }
}

TEST_CASE("aln_meth: CpG indel shifts query tags without shifting reference context")
{
    const int start=700;
    std::string query=ref().c1.substr(start,60);
    for(int k:{12,42}) {
        int at=k;
        while(at<k+12&&!(ref().c1[start+at]=='C'&&ref().c1[start+at+1]=='G')) ++at;
        REQUIRE(at<k+12);query[at]='T';
    }
    const std::string planted=query;
    query.insert(30,"AAA");
    // The full planted alignment, no clipping: aM3IbM with a+b==60, where removing the three bases
    // at a gives back the planted read (a shifted but equivalent insertion is allowed).
    std::set<std::string> expected_cigars;
    for(int a=0;a<=60;++a)
        if(query.substr(0,a)+query.substr(a+3)==planted)
            expected_cigars.insert(std::to_string(a)+"M3I"+std::to_string(60-a)+"M");
    REQUIRE(expected_cigars.count("30M3I30M")==1);
    const auto hits=run_aln({"--meth=taps","--meth-context","cpg","-n","5","-l","1024","-o","1"},
                            {write_fq("cpg-insertion.fq",{query})});
    REQUIRE(hits.size()==1);CHECK(hits[0].rname=="c1");CHECK(hits[0].pos==start+1);
    CAPTURE(hits[0].cigar);
    REQUIRE(expected_cigars.count(hits[0].cigar)==1);
    // Walk the emitted alignment independently; reference context always uses original coordinates.
    int q=0,t=hits[0].pos-1,run=0,nm=0,matches=0;
    std::string xm(query.size(),'.'),md;
    for(char op:hits[0].cigar) {
        if(op>='0'&&op<='9'){run=10*run+op-'0';continue;}
        if(op=='M') for(int k=0;k<run;++k) {
            const char base=ref().c1[t],read=query[q];
            if(base!=read) {
                md+=std::to_string(matches)+base;matches=0;
                if(!(base=='C'&&read=='T'&&ref().c1[t+1]=='G')) ++nm;
            } else ++matches;
            if(base=='C'&&(read=='C'||read=='T')) {
                const char context=ref().c1[t+1]=='G'?'z':ref().c1[t+2]=='G'?'x':'h';
                xm[q]=read=='T'?context-'a'+'A':context;
            }
            ++q;++t;
        }
        else if(op=='I'){q+=run;nm+=run;}
        else if(op=='S')q+=run;
        else {FAIL("unexpected deletion in planted insertion fixture");}
        run=0;
    }
    md+=std::to_string(matches);
    CHECK(q==(int)query.size());CHECK(tag_value(hits[0],"NM:i")==std::to_string(nm));
    CHECK(nm==3);CHECK(tag_value(hits[0],"MD:Z")==md);CHECK(tag_value(hits[0],"XM:Z")==xm);
}

TEST_CASE("aln_meth: CpG edge and original ambiguity tags never borrow neighbor contigs")
{
    bwa_tests::TempDir tmp{"aln_meth_context"}; // this case's reference, index and reads
    const std::string fa=tmp.path()+"/context-boundaries.fa";
    uint32_t seed=514;
    const std::string left=aln_test::lcg_dna(seed,59)+"C";
    const std::string right="G"+aln_test::lcg_dna(seed,59);
    std::string ambiguous=aln_test::lcg_dna(seed,80);ambiguous[29]='C';ambiguous[30]='N';ambiguous[31]='G';
    REQUIRE(aln_test::write_test_fasta(fa,{{"left",left},{"right",right},{"ambiguous",ambiguous}}));
    std::vector<std::string> cmd={"index","--meth",fa};std::vector<char*> argv;
    for(auto &x:cmd)argv.push_back(&x[0]);argv.push_back(nullptr);
    optind=1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset=1;
#endif
    REQUIRE(bwa_index((int)cmd.size(),argv.data())==0);
    std::string l=left;l.back()='T';
    std::string r=right;r[0]='A';r=aln_test::revcomp(r);
    const auto edge=run_aln({"--meth=taps","--meth-context","cpg","-n","2","-l","1024"},
                            {write_fq_in(tmp.path(),"context-boundaries.fq",{l,r})},fa);
    REQUIRE(edge.size()==2);
    CHECK(edge[0].rname=="left");CHECK(edge[1].rname=="right");
    CHECK(tag_value(edge[0],"NM:i")=="1");CHECK(tag_value(edge[1],"NM:i")=="1");
    CHECK(tag_value(edge[0],"MD:Z")=="59C0");CHECK(tag_value(edge[1],"MD:Z")=="0G59");
    CHECK(tag_value(edge[0],"XM:Z").back()=='U');
    CHECK(tag_value(edge[1],"XM:Z").front()=='U');
    const auto n=run_aln({"--meth=taps","--meth-context","cpg","-n","4","-l","1024"},
                         {write_fq_in(tmp.path(),"context-ambiguity.fq",{ambiguous})},fa);
    REQUIRE(n.size()==1);CHECK(n[0].rname=="ambiguous");
    CHECK(tag_value(n[0],"NM:i")=="1");
    const auto &xm=tag_value(n[0],"XM:Z");REQUIRE(xm.size()==80);
    CHECK(xm[29]=='u');CHECK(xm[30]=='.');
    CHECK(xm==expected_xm(ambiguous,0,ambiguous,true,true));
    // Meth MD reports original ambiguity, independently of the index's random PAC fill.
    CHECK(tag_value(n[0],"MD:Z")=="30N49");
    // A deletion over that base also shows it as N, not as the packed fill.
    std::string deleted=ambiguous;deleted.erase(30,1);
    const auto d=run_aln({"--meth=taps","--meth-context","cpg","-n","4","-l","1024"},
                         {write_fq("context-ambiguity-deletion.fq",{deleted})},fa);
    REQUIRE(d.size()==1);CHECK(d[0].rname=="ambiguous");CHECK(d[0].pos==1);
    CHECK(d[0].cigar=="30M1D49M");
    CHECK(tag_value(d[0],"MD:Z")=="30^N49");CHECK(tag_value(d[0],"NM:i")=="1");
}

TEST_CASE("aln_meth: TAPS neutral prefers the locus needing the fewest conversions; MAPQ is capped")
{
    const std::string fq = write_fq("conv.fq", {ref().read_u, ref().read_v});
    for (const char *chem : {"--meth=taps", "--meth=5base"}) {
        auto v = run_aln({chem, "-n", "2", "-l", "1024"}, {fq});
        REQUIRE(v.size() == 2);
        // read_u: the exact locus is unique; the three needing conversions move to the second
        // stratum; one more conversion than the fewest caps MAPQ at 6
        CHECK(v[0].rname == "c4");
        CHECK(v[0].pos == ref().u_pos);
        CHECK(v[0].tag["XT:A"] == "U");
        CHECK(v[0].tag["X0:i"] == "1");
        CHECK(v[0].tag["X1:i"] == "3");
        CHECK(v[0].mapq == 6);
        // read_v: two exact loci stay tied (a repeat, MAPQ 0), and the main hit is one of them
        CHECK(v[1].tag["XT:A"] == "R");
        CHECK(v[1].tag["X0:i"] == "2");
        CHECK(v[1].tag["X1:i"] == "1");
        CHECK(v[1].mapq == 0);
        CHECK((v[1].pos == ref().v_pos[0] || v[1].pos == ref().v_pos[1]));
    }
    const auto repeated=run_aln({"--meth=taps","-n","2","-l","1024","-t","4"},
        {write_fq("conv-primary.fq",std::vector<std::string>(64,ref().read_u))});
    REQUIRE(repeated.size()==64);
    for(const auto &record:repeated) {CHECK(record.pos==ref().u_pos);CHECK(record.mapq==6);}
    // em-seq (any scoring), and TAPS genomic, keep the plain stratum: four (three) tied loci
    for (std::vector<std::string> args : {std::vector<std::string>{"--meth", "--meth-scoring", "neutral"},
                                          std::vector<std::string>{"--meth=taps", "--meth-scoring", "genomic"}}) {
        args.insert(args.end(), {"-n", "2", "-l", "1024"});
        auto v = run_aln(args, {fq});
        REQUIRE(v.size() == 2);
        CHECK(v[0].tag["X0:i"] == "4");
        CHECK(v[0].mapq == 0);
        CHECK(v[1].tag["X0:i"] == "3");
    }
}

TEST_CASE("aln_meth: TAPS neutral's tiebreak in pairs: the end's main hit and MAPQ before pairing")
{
    // read 1 is read_u (forward, OT); read 2 a G->A read from the reverse strand 150 bp on
    const std::string &c4 = ref().c4;
    const int p2 = ref().u_pos - 1 + 150;
    REQUIRE(p2 + 40 <= (int)c4.size());
    const std::string r2 = conv(aln_test::revcomp(c4.substr(p2, 40)), 'G', 'A');
    auto v = run_aln({"--meth=taps", "-n", "2", "-l", "1024"},
                     {write_fq("cp1.fq", {ref().read_u}), write_fq("cp2.fq", {r2})});
    REQUIRE(v.size() == 2);
    CHECK(v[0].pos == ref().u_pos);
    CHECK(v[0].tag["X0:i"] == "1");
    CHECK(v[0].tag["X1:i"] == "3");
    CHECK(v[1].pos == p2 + 1);
    CHECK(v[0].flag == 99); CHECK(v[1].flag == 147);
    CHECK(v[0].mapq == 6); CHECK(v[1].mapq == 43);
    CHECK(v[0].cigar == "40M"); CHECK(v[1].cigar == "40M");
    CHECK(v[0].tlen == 190); CHECK(v[1].tlen == -190);
}


TEST_CASE("aln_meth: audit-flagged window searches undo neutral selection and split duplicate sharing")
{
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str()); fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false);
    auto *bwt = ba::bwt_from_fmi(&fmi); ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 2; opt->seed_len = 1024;
    ba::aln_meth_opt_t mo; mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
    ba::aln_meth_opt_finish(&mo);
    const auto fq = write_fq("incoming-flags.fq", std::vector<std::string>(8, ref().read_u));
    auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(input, 20, &n, BWA_MODE_COMPREAD, 0); REQUIRE(n == 8);
    // Each read's ALT-window search: complete, or stopped with these flags below every cost (a
    // horizon of 0), which the finish-time audit hands on to the read under --known-snvs.
    std::vector<int> flags{0, ba::ALN_METH_BIND_M, 0, ba::ALN_METH_BIND_BEST,
        ba::ALN_METH_BIND_M, ba::ALN_METH_BIND_CIGAR, ba::ALN_METH_BIND_UNREP, 0};
    std::vector<ba::aln_meth_extra_t> extra(n);
    for (int i = 0; i < n; ++i) if (flags[i]) { extra[i].flags = flags[i]; extra[i].horizon = 0; }
    ba::ks_sites_t no_sites; no_sites.by_contig.resize(mr.bns->n_seqs); mr.known_snvs = &no_sites;
    std::vector<ba::aln_meth_read_t> results(n); ba::aln_dup_state_t dup;
    CHECK(ba::aln_meth_search_batch(bwt, &mr, &mo, n, reads, opt, 1, 1, 0, 1, 1000,
          &dup, results.data(), extra.data()) == 3);
    for (int i = 0; i < n; ++i) {
        CAPTURE(i);
        CHECK(results[i].flags == flags[i]);
        // (a duplicate copy ran no search: its audit, like its work counters, stays with its first copy)
        if (results[i].n_lookups) CHECK(results[i].audit == (flags[i] ? ba::ALN_METH_AUDIT_HORIZON : 0));
        if (flags[i]) { CHECK(results[i].n_conv_moved == 0); CHECK(results[i].conv_gap == 0); }
        else CHECK(results[i].n_conv_moved == 3);
        ba::aln_meth_read_t single;
        ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads + i, opt, 1, 1, i, 1, 1000,
            nullptr, &single, &extra[i]);
        CHECK(results[i].main == single.main); CHECK(results[i].c1 == single.c1); CHECK(results[i].c2 == single.c2);
        CHECK(results[i].n_conv_moved == single.n_conv_moved);
    }
    // Reset with no window candidates restores complete-state tie-breaking for every reused result.
    dup = ba::aln_dup_state_t();
    ba::aln_meth_search_batch(bwt, &mr, &mo, n, reads, opt, 1, 1, 0, 1, 1000, &dup, results.data());
    for (const auto &r : results) { CHECK(r.flags == 0); CHECK(r.n_conv_moved == 3); }
    mr.known_snvs = nullptr;
    ba::bwa_free_read_seq(n, reads); ba::bwa_seq_close(input);
    free(opt); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: duplicate reads share a search only with the same candidate paths"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str()); fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false);
    auto *bwt = ba::bwt_from_fmi(&fmi); ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    int c4 = -1;
    for (int i = 0; i < mr.bns->n_seqs; ++i) if (std::strcmp(mr.bns->anns[i].name, "c4") == 0) c4 = i;
    REQUIRE(c4 >= 0);
    auto *opt = ba::gap_init_opt(); opt->fnr = -1; opt->max_diff = 2; opt->seed_len = 1024;
    ba::aln_meth_opt_t mo; mo.m.meth_chem = METH_CHEM_TAPS; ba::aln_meth_opt_finish(&mo);
    const auto fq = write_fq("dup-candidate-paths.fq", std::vector<std::string>(2, ref().read_u));
    auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(input, 2, &n, BWA_MODE_COMPREAD, 0); REQUIRE(n == 2);
    // Both copies have a candidate window at read_u's locus; the second reaches it along another
    // path (an insertion and a deletion, the same span), which scores differently.
    const int len = (int)ref().read_u.size();
    const int64_t rb = mr.bns->anns[c4].offset + ref().u_pos - 1;
    const std::vector<uint32_t> ungapped{(uint32_t)len << 4};
    const std::vector<uint32_t> gapped{10u << 4, 1u << 4 | 1, 10u << 4, 1u << 4 | 2, (uint32_t)(len - 21) << 4};
    // Independently: every c4 window that read_u matches base for base, a read T over a reference C
    // (a TAPS conversion) included, is a tied ungapped locus with nothing to pay. The candidate's
    // (u_pos) is one; its gapped path costs more there and does not replace it.
    std::vector<std::pair<int64_t, int>> expected; // (locus, conversions)
    for (size_t p = 0; p + len <= ref().c4.size(); ++p) {
        int n_conv = 0, k = 0;
        for (; k < len; ++k) {
            const char a = ref().read_u[k], b = ref().c4[p + k];
            if (a == b) continue;
            if (a != 'T' || b != 'C') break;
            ++n_conv;
        }
        if (k == len) expected.emplace_back(mr.bns->anns[c4].offset + (int64_t)p, n_conv);
    }
    REQUIRE(expected.size() == 4u);
    CHECK(expected[0] == std::make_pair(rb, 0));
    for (bool same : {true, false}) {
        CAPTURE(same);
        std::vector<ba::aln_meth_extra_t> extra(2);
        extra[0].rows.push_back({c4, 0, 1, rb, rb + len, ungapped});
        extra[1].rows.push_back({c4, 0, 1, rb, rb + len, same ? ungapped : gapped});
        std::vector<ba::aln_meth_read_t> results(n); ba::aln_dup_state_t dup;
        CHECK(ba::aln_meth_search_batch(bwt, &mr, &mo, n, reads, opt, 1, 1, 0, 1, 1000, &dup, results.data(),
                                        extra.data()) == (same ? 1 : 0));
        for (int i = 0; i < n; ++i) {
            CAPTURE(i);
            // The read searched alone, with no duplicate to share: what a shared or unshared
            // result must equal.
            ba::aln_meth_read_t single; ba::aln_dup_state_t single_dup;
            ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads + i, opt, 1, 1, i, 1, 1000, &single_dup, &single,
                                      &extra[i]);
            const ba::aln_meth_read_t &r = results[i];
            CHECK(r.flags == single.flags);
            CHECK(r.c1 == single.c1); CHECK(r.c2 == single.c2);
            REQUIRE(r.main == single.main);
            REQUIRE(r.hits.size() == single.hits.size());
            for (size_t k = 0; k < r.hits.size(); ++k) {
                const auto &x = r.hits[k], &y = single.hits[k];
                CHECK(std::make_tuple(x.rid, x.hyp, x.strand, x.pos, x.cost, x.span, x.alt) ==
                      std::make_tuple(y.rid, y.hyp, y.strand, y.pos, y.cost, y.span, y.alt));
                CHECK(std::make_tuple(x.n_mm, x.n_gapo, x.n_gape, x.n_conv) ==
                      std::make_tuple(y.n_mm, y.n_gapo, y.n_gape, y.n_conv));
                CHECK(cigar_of(r, x) == cigar_of(single, y));
            }
            // Independently: the expected loci, each ungapped with nothing to pay.
            CHECK(r.c1 == (int)expected.size()); CHECK(r.c2 == 0); CHECK(r.flags == 0);
            REQUIRE(r.hits.size() == expected.size());
            for (size_t k = 0; k < expected.size(); ++k) {
                CAPTURE(k);
                const auto &h = r.hits[k];
                CHECK(h.rid == c4); CHECK(h.strand == 0); CHECK(h.span == len);
                CHECK(h.pos == (bwtint_t)expected[k].first); CHECK(h.n_conv == expected[k].second);
                CHECK(h.cost == 0); CHECK(h.n_mm == 0); CHECK(h.n_gapo == 0); CHECK(h.n_gape == 0);
                CHECK(cigar_of(r, h) == ungapped);
            }
            CHECK((r.main >= 0 && (size_t)r.main < r.hits.size()));
        }
    }
    ba::bwa_free_read_seq(n, reads); ba::bwa_seq_close(input);
    free(opt); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: ks_meth_search undoes the neutral tie-break of a read its audit flags")
{
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str()); fmi.load_index(false, 1, false, BWAMEM_HUGETLB_OFF, false);
    auto *bwt = ba::bwt_from_fmi(&fmi); ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    int c4 = -1;
    for (int i = 0; i < mr.bns->n_seqs; ++i) if (std::strcmp(mr.bns->anns[i].name, "c4") == 0) c4 = i;
    REQUIRE(c4 >= 0);
    // Eight sites just past read_u's exact locus, none under the read: every site's ALT window
    // holds the read (and its first one-conversion copy), so the window search has more rows to
    // look up than the genomic search.
    ba::ks_sites_t sites; sites.by_contig.resize(mr.bns->n_seqs);
    const int read_end = ref().u_pos - 1 + (int)ref().read_u.size();
    for (int k = 0; k < 8; ++k) {
        const int p = read_end + 10 + 5 * k;
        const uint8_t code = (uint8_t)std::string("ACGT").find(ref().c4[p]);
        REQUIRE(code < 4);
        sites.by_contig[c4].push_back({p, code, (uint8_t)(code ^ 1)}); // a transversion
        ++sites.n_sites;
    }
    mr.known_snvs = &sites;
    ba::ks_windows_t windows;
    {
        bwa_tests::StderrCapture quiet;
        REQUIRE(ba::ks_windows_build(&sites, mr.bns, mr.pac, 1, 1, &windows) == 0);
    }
    ba::aln_opt_t o; ba::aln_opt_init(&o);
    o.gap.fnr = -1; o.gap.max_diff = 2; o.gap.seed_len = 1024; o.gap.n_threads = 1;
    ba::aln_meth_opt_t mo; mo.m.meth_chem = METH_CHEM_TAPS; mo.m.meth_scoring = MEM_METH_SCORING_NEUTRAL;
    ba::aln_meth_opt_finish(&mo);
    o.meth = &mo; o.meth_ref = &mr; o.known_snvs = &sites; o.ks_windows = &windows;
    const auto fq = write_fq("ks-incoming-flags.fq", {ref().read_u});
    auto *input = ba::bwa_seq_open(fq.c_str()); int n = 0;
    auto *reads = ba::bwa_read_seq(input, 1, &n, BWA_MODE_COMPREAD, 0); REQUIRE(n == 1);
    auto window_search = [&]() {
        ba::aln_meth_read_t w;
        ba::aln_meth_search_batch(windows.bwt, windows.mref, &mo, 1, reads, &o.gap, 1, 1, 0, 1, o.max_xa_hits,
                                  nullptr, &w);
        return w;
    };
    // The genomic search given the window search's candidates as complete (no flags, no horizon):
    // what the read would get if the window flags were only OR-ed into the result afterwards.
    auto genomic_without_flags = [&](const ba::aln_meth_read_t &w) {
        ba::aln_meth_extra_t extra; ba::ks_meth_candidates(&windows, mr.bns, w, &extra);
        extra.flags = 0; extra.horizon = INT64_MAX;
        ba::aln_meth_read_t r;
        ba::aln_meth_search_batch(bwt, &mr, &mo, 1, reads, &o.gap, 1, 1, 0, 0, o.max_xa_hits, nullptr, &r, &extra);
        return r;
    };
    // Calibrate: with the budget set to the rows the genomic search needs, the window search (more
    // rows) is bound while the genomic search alone completes.
    const auto full_window = window_search();
    REQUIRE(full_window.flags == 0);
    const auto full_genomic = genomic_without_flags(full_window);
    REQUIRE(full_genomic.flags == 0);
    REQUIRE(full_window.n_lookups > full_genomic.n_lookups);
    mo.p_best = (int)full_genomic.n_lookups; mo.p_second = 0;
    const auto bound_window = window_search();
    REQUIRE(bound_window.flags == ba::ALN_METH_BIND_BEST);
    REQUIRE(bound_window.horizon == 0); // bound in the read's best stratum
    // Flags OR-ed in after the search would leave neutral scoring's conversion tie-break in place.
    const auto or_after = genomic_without_flags(bound_window);
    REQUIRE(or_after.flags == 0); REQUIRE(or_after.n_conv_moved == 3);
    // ks_meth_search's audit finds the window search stopped below the read's costs: the read is
    // incomplete, so the tie-break (which assumes every equal-cost locus was seen) is undone.
    ba::aln_meth_read_t res;
    ba::ks_meth_search(&o, bwt, 1, reads, 1, 0, 0, nullptr, nullptr, &res);
    CHECK(res.flags == ba::ALN_METH_BIND_BEST);
    CHECK(res.audit == ba::ALN_METH_AUDIT_HORIZON);
    CHECK(res.n_conv_moved == 0); CHECK(res.conv_gap == 0);
    ba::bwa_free_read_seq(n, reads); ba::bwa_seq_close(input);
    mr.known_snvs = nullptr; ba::ks_windows_free(&windows); ba::aln_meth_ref_free(&mr); ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: neutral lexicographic strata honor stock cost and incomplete state")
{
    namespace ba=bwa_aln;
    auto *opt=ba::gap_init_opt(); opt->s_mm=6;opt->s_gapo=6;opt->s_gape=0;
    ba::aln_meth_opt_t mo;mo.m.meth_chem=METH_CHEM_TAPS;
    mo.m.meth_scoring=MEM_METH_SCORING_NEUTRAL;ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;group.mo=&mo;group.opt=opt;
    for(int gap : {1,2,9,10}) for(bool incomplete : {false,true}) {
        ba::aln_meth_read_t result;
        for(int k=0;k<4;++k) {
            ba::aln_meth_occ_t o{};o.rid=0;o.hyp=1;o.strand=0;o.pos=100+100*k;
            o.cost=k==3?12:6;o.n_conv=k==0?2:k==1?2+gap:1;
            o.n_mm=k==0?1:0;o.n_gapo=k==1?1:0;
            o.alignment.rb=o.pos;o.alignment.re=o.pos+40;
            o.alignment.cigar={40u<<4};o.alignment.raw_cigar=o.alignment.cigar;
            result.occ.push_back(o);
        }
        result.flags=incomplete?ba::ALN_METH_BIND_M:0;
        ba::aln_meth_slot_t slot;slot.grp=&group;slot.res=&result;slot.keep=1;
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.hits[result.main].cost==6);
        if(incomplete) { CHECK(result.n_conv_moved==0);CHECK(result.conv_gap==0); }
        else {
            // The third cost-6 locus has fewer conversions than both other compositions.
            CHECK(result.hits[result.main].pos==300);
            CHECK(result.c1==1); CHECK(result.c2==3);
            CHECK(result.n_conv_moved==2); CHECK(result.conv_gap==1);
            for(int ordinal=0;ordinal<40;++ordinal) {
                ba::aln_meth_redraw_hits(&result,ordinal);
                CHECK(result.hits[result.main].pos==300);
            }
        }
    }
    free(opt);
}

TEST_CASE("aln_meth: conversion-only unchanged pairs retain both guards while moved loci use pair evidence")
{
    namespace ba=bwa_aln;
    const std::string prefix=ref().fa+".meth";
    FMI_search fmi(prefix.c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo;mo.m.meth_chem=METH_CHEM_TAPS;
    mo.m.meth_scoring=MEM_METH_SCORING_NEUTRAL;ba::aln_meth_opt_finish(&mo);
    auto *opt=ba::gap_init_opt();auto *pe=ba::bwa_init_pe_opt();pe->is_sw=0;
    ba::bwase_initialize();
    bool zero_initial=false,large=false;
    SUBCASE("nonzero single-end confidence") {}
    SUBCASE("unchanged zero single-end confidence still retains conversion cap") {zero_initial=true;}
    SUBCASE("more than 500 retained loci preserve conversion guards") {large=true;}
    for(bool moved : {false,true}) {
        ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *input[2];int n[2];
        ba::aln_meth_read_t result[2];ba::aln_meth_read_t *r[2]={result,result+1};
        for(int j=0;j<2;++j) {
            input[j]=ba::bwa_seq_open(write_fq(j?"guard2.fq":"guard1.fq",{std::string(40,'A')}).c_str());
            seqs[j]=ba::bwa_read_seq(input[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);
            ba::aln_meth_occ_t o{};o.rid=0;o.hyp=1;o.strand=j;o.pos=j?500:350;
            o.alignment.rb=o.pos;o.alignment.re=o.pos+40;o.alignment.cigar={40u<<4};
            result[j].occ.push_back(o);result[j].main=0;result[j].c1=1;result[j].c2=1;
            result[j].n_conv_moved=1;result[j].conv_gap=j?2:1;
            if(j==0 && moved) {
                auto &moved_from=result[j].occ[0];
                moved_from.pos=20;moved_from.alignment.rb=20;moved_from.alignment.re=20+40;
                auto alternate=o;alternate.n_conv=1;alternate.n_mm=1;alternate.cost=3;
                alternate.alignment.cigar={20u<<4,1u<<4|1,19u<<4};alternate.n_ins=1;alternate.n_gapo=1;
                alternate.alignment.re=alternate.pos+39;result[j].occ.push_back(alternate);
            }
        }
        if(large) for(int k=0;k<600;++k) {
            auto extra=result[0].occ[0];extra.rid=4;extra.pos=mr.bns->anns[4].offset+50+100*k;
            extra.cost=3;extra.n_mm=1;extra.alignment.rb=extra.pos;extra.alignment.re=extra.pos+40;
            result[0].occ.push_back(extra);
        }
        if(large) result[0].c2+=600;
        if(zero_initial) result[0].c2=300;
        store_pair(r);ba::aln_meth_pe_stage1(opt,1,seqs,r);
        CHECK((int)seqs[0]->mapQ==((large||zero_initial)?0:6));CHECK((int)seqs[1]->mapQ==12);
        ba::isize_info_t ii={};ii.avg=ii.std=-1;
        uint64_t total[2]={},mapped[2]={};
        ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
        CHECK((int)seqs[0]->pos==350);CHECK((int)seqs[1]->pos==500);
        CHECK((seqs[0]->extra_flag&SAM_FPP)!=0);CHECK((seqs[1]->extra_flag&SAM_FPP)!=0);
        if(moved) {
            CHECK(result[0].main==1);CHECK((int)seqs[0]->mapQ==12);CHECK((int)seqs[0]->seQ==0);
            REQUIRE(seqs[0]->n_cigar==3);CHECK(__cigar_op(seqs[0]->cigar[1])==1);
            CHECK((int)seqs[0]->n_mm==1);CHECK((int)seqs[0]->n_gapo==1);
        } else {
            CHECK(result[0].main==0);CHECK((int)seqs[0]->mapQ==6);
            CHECK((int)seqs[0]->seQ==((large||zero_initial)?0:6));
        }
        CHECK((int)seqs[1]->mapQ==12);
        for(int j=0;j<2;++j) {ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(input[j]);}
    }
    free(pe);free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: neutral conversion advantage applies the original six-per-conversion ceiling")
{
    namespace ba=bwa_aln;
    const std::string prefix=ref().fa+".meth";
    FMI_search fmi(prefix.c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo;mo.m.meth_chem=METH_CHEM_TAPS;
    mo.m.meth_scoring=MEM_METH_SCORING_NEUTRAL;ba::aln_meth_opt_finish(&mo);
    auto *opt=ba::gap_init_opt();opt->max_diff=5;opt->fnr=-1;
    ba::aln_meth_group_t group;group.mo=&mo;group.opt=opt;ba::bwase_initialize();
    for(int gap : {1,2,3,4,10}) for(bool incomplete : {false,true}) {
        auto *input=ba::bwa_seq_open(write_fq("cap.fq",{ref().read_u}).c_str());int n=0;
        auto *reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);REQUIRE(n==1);
        ba::aln_meth_read_t result;
        for(int k=0;k<2;++k) {
            ba::aln_meth_occ_t o{};o.rid=3;o.hyp=1;o.strand=0;
            o.pos=mr.bns->anns[3].offset+ref().u_pos-1+120*k;o.n_conv=k?gap:0;
            o.alignment.rb=o.pos;o.alignment.re=o.pos+40;
            o.alignment.cigar={40u<<4};o.alignment.raw_cigar=o.alignment.cigar;
            result.occ.push_back(o);
        }
        result.flags=incomplete?ba::ALN_METH_BIND_BEST:0;
        ba::aln_meth_slot_t slot;slot.grp=&group;slot.res=&result;slot.keep=1;
        ba::aln_meth_slot_finish(&slot);
        ba::aln_meth_finish_se(&mr,&mo,opt,3,1,reads,&result);
        CHECK((int)reads->mapQ==(incomplete?0:std::min(23,6*gap)));
        CHECK((int)reads->seQ==(int)reads->mapQ);
        CHECK((int)reads->c1==(incomplete?0:1));CHECK((int)reads->c2==(incomplete?0:1));
        CHECK((int)reads->n_multi==(incomplete?0:1));
        ba::bwa_free_read_seq(1,reads);ba::bwa_seq_close(input);
    }
    free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: equal-cost same-locus windows retain the fewest-conversion raw CIGAR atomically")
{
    namespace ba=bwa_aln;
    const std::string prefix=ref().fa+".meth";
    FMI_search fmi(prefix.c_str());fmi.load_index(false,1);auto *bwt=ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    int rid=-1;for(int k=0;k<mr.bns->n_seqs;++k) if(std::string(mr.bns->anns[k].name)=="span") rid=k;
    REQUIRE(rid>=0);
    for(bool neutral : {false,true}) for(bool reverse_order : {false,true}) {
        auto *input=ba::bwa_seq_open(write_fq("span.fq",{ref().span_read}).c_str());int n=0;
        auto *reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);REQUIRE(n==1);
        ba::aln_meth_opt_t mo;mo.m.meth_chem=METH_CHEM_TAPS;
        mo.m.meth_scoring=neutral?MEM_METH_SCORING_NEUTRAL:MEM_METH_SCORING_GENOMIC;
        ba::aln_meth_opt_finish(&mo);
        auto *opt=ba::gap_init_opt();opt->s_mm=opt->s_gapo=3;opt->s_gape=0;
        ba::aln_meth_group_t group;group.bwt=bwt;group.ref=&mr;group.mo=&mo;group.opt=opt;
        group.read_no=1;group.n_slots=1;group.slot.resize(1);
        ba::gap_slot_core_t core={};group.cores=&core;
        auto &slot=group.slot[0];slot.grp=&group;slot.job=&core.job;
        ba::aln_meth_read_t result;ba::aln_meth_slot_start(&slot,reads,&result,0,3,1);
        for(int iteration=0;iteration<2;++iteration) {
            const int delta=(iteration^(int)reverse_order);
            const int span=40+delta;int strand=0;bwtint_t row=(bwtint_t)-1;
            for(bwtint_t k=0;k<=bwt->seq_len;++k) {
                auto pos=ba::bwa_pos_from_sa(mr.conv_bns,ba::bwt_sa(bwt,k),span,&strand);
                if(pos==(bwtint_t)mr.conv_bns->anns[2*rid+1].offset && strand==0) {row=k;break;}
            }
            REQUIRE(row!=(bwtint_t)-1);
            // The span-41 path: a deletion after query base 20 (strand 0: the complemented read's
            // index 19 is the base the deletion follows).
            ba::gap_entry_t entry={};entry.n_del=delta;
            if(delta) {entry.n_gapo=1;entry.last_diff_pos=(int)ALN_METH_GAP(19,1,1);}
            ba::aln_meth_hit(&slot,&entry,row,row);core.state=ba::GAP_SLOT_PARKED;
            ba::aln_meth_flush_parked(&group);
        }
        REQUIRE(result.occ.size()==1);
        const auto &o=result.occ[0];
        CHECK(o.cost==3);
        if(neutral) {
            CHECK(o.n_conv==0);CHECK(o.n_mm==0);CHECK(o.n_gapo==1);CHECK(o.n_del==1);
            CHECK(o.alignment.raw_cigar==std::vector<uint32_t>{20u<<4,1u<<4|2,20u<<4});
            CHECK(o.alignment.cigar==o.alignment.raw_cigar);
            CHECK(o.alignment.re-o.alignment.rb==41);
        }
        ba::bwa_free_read_seq(1,reads);ba::bwa_seq_close(input);free(opt);
    }
    ba::aln_meth_ref_free(&mr);ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: an end with more than 500 loci still pairs when its strata are complete")
{
    // read 1 has 601 equally good loci, read 2 two; only c6 holds a proper pair. Mate rescue has no
    // anchor (both ends MAPQ 0), so only pairing on all 601 loci finds it.
    const std::string r1 = conv(ref().seg_p, 'C', 'T');
    const std::string r2 = conv(aln_test::revcomp(ref().frag_m), 'G', 'A');
    auto v = run_aln({"--meth"}, {write_fq("big1.fq", {r1}), write_fq("big2.fq", {r2})});
    REQUIRE(v.size() == 2);
    CHECK((v[0].flag & 0x2) != 0);
    CHECK(v[0].rname == "c6");
    CHECK(v[0].pos == ref().p_pos);
    CHECK(v[0].tag["X0:i"] == "601");
    CHECK(v[1].rname == "c6");
    CHECK(v[1].pos == ref().m_pos);
}


TEST_CASE("aln_meth: resolved distinct loci obey max-occ and incomplete lookup eligibility")
{
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    auto *bwt=ba::bwt_from_fmi(&fmi);ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    auto *opt=ba::gap_init_opt();opt->seed_len=1024;opt->fnr=-1;opt->max_diff=2;
    auto *pe=ba::bwa_init_pe_opt();pe->is_sw=0;ba::bwase_initialize();
    for(bool neutral : {false,true}) for(int budget : {500,4596}) for(int limit : {600,601}) {
        CAPTURE(neutral);CAPTURE(budget);CAPTURE(limit);
        ba::aln_meth_opt_t mo;mo.m.meth_chem=neutral?METH_CHEM_TAPS:METH_CHEM_EMSEQ;
        mo.m.meth_scoring=neutral?MEM_METH_SCORING_NEUTRAL:MEM_METH_SCORING_COLLAPSED;
        mo.p_best=budget;mo.p_second=0;ba::aln_meth_opt_finish(&mo);pe->max_occ=limit;
        ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *input[2];int n[2];
        ba::aln_meth_read_t result[2];ba::aln_meth_read_t *res[2]={result,result+1};
        for(int j=0;j<2;++j) {
            const auto read=j?conv(aln_test::revcomp(ref().frag_m),'G','A'):conv(ref().seg_p,'C','T');
            input[j]=ba::bwa_seq_open(write_fq(j?"resolved2.fq":"resolved1.fq",{read}).c_str());
            seqs[j]=ba::bwa_read_seq(input[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);
            ba::aln_dup_state_t dup;
            REQUIRE(ba::aln_meth_search_batch(bwt,&mr,&mo,1,seqs[j],opt,2,1-j,0,1,3,&dup,res[j])==0);
        }
        std::set<std::tuple<int,int,int,bwtint_t>> keys;
        for(const auto &o:result[0].hits) keys.emplace(o.rid,o.hyp,o.strand,o.pos);
        CHECK(keys.size()==result[0].hits.size());
        const bool complete=budget==4596;
        if(complete) {CHECK(result[0].flags==0);CHECK(result[0].hits.size()==601);CHECK(result[0].c1==601);}
        else {CHECK(result[0].flags!=0);CHECK(result[0].hits.size()<=500);}
        // Force both single-end choices away from the sole compatible pair.
        for(int j=0;j<2;++j) for(size_t k=0;k<result[j].hits.size();++k) {
            const auto &o=result[j].hits[k];
            if(std::string(mr.bns->anns[o.rid].name)==(j?"c7":"c5")) {result[j].main=(int)k;break;}
        }
        ba::aln_meth_pe_stage1(opt,1,seqs,res);
        ba::isize_info_t ii={};ii.avg=ii.std=-1;uint64_t total[2]={},mapped[2]={};
        ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,res,total,mapped);
        if(complete && limit==601) {
            CHECK((seqs[0]->extra_flag&SAM_FPP)!=0);CHECK((seqs[1]->extra_flag&SAM_FPP)!=0);
            CHECK(seqs[0]->pos==(bwtint_t)(mr.bns->anns[5].offset+ref().p_pos-1));
            CHECK(seqs[1]->pos==(bwtint_t)(mr.bns->anns[5].offset+ref().m_pos-1));
            CHECK((int)seqs[0]->mapQ==9);CHECK((int)seqs[1]->mapQ==9);
            CHECK((int)seqs[0]->seQ==0);CHECK((int)seqs[1]->seQ==0);
            CHECK(result[0].hits[result[0].main].pos==seqs[0]->pos);
            CHECK(seqs[0]->n_cigar==1);CHECK(__cigar_len(seqs[0]->cigar[0])==36);
        } else {
            CHECK((seqs[0]->extra_flag&SAM_FPP)==0);CHECK((seqs[1]->extra_flag&SAM_FPP)==0);
            CHECK((int)seqs[0]->mapQ==0);CHECK((int)seqs[1]->mapQ==0);
            CHECK((int)seqs[0]->type==BWA_TYPE_REPEAT);
            if(!complete) {
                CHECK((int)seqs[0]->c1==0);CHECK((int)seqs[0]->c2==0);CHECK(seqs[0]->n_multi==0);
                kstring_t text={0,0,nullptr};
                ba::aln_meth_print_sam1(&text,&mr,&mo,seqs[0],result,1,seqs[1],BWA_MODE_COMPREAD,30);
                const std::string record(text.s,text.l);free(text.s);
                CHECK(record.find("X0:i:")==std::string::npos);CHECK(record.find("X1:i:")==std::string::npos);
            }
        }
        for(int j=0;j<2;++j){ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(input[j]);}
    }
    free(pe);free(opt);ba::aln_meth_ref_free(&mr);ba::bwt_destroy(bwt);
}

TEST_CASE("aln_meth: resolved worse-cost loci beyond 255 pair without obsolete survivor stops")
{
    const std::string r1=conv(ref().seg_w,'C','T');
    const std::string r2=conv(aln_test::revcomp(ref().frag_n),'G','A');
    const auto hits=run_aln({"--meth","-n","1","-o","0","-l","1024","-R","1000","--max-occ","601"},
        {write_fq("second601-1.fq",{r1}),write_fq("second601-2.fq",{r2})});
    REQUIRE(hits.size()==2);
    CHECK(hits[0].rname=="c6");CHECK(hits[0].pos==ref().w_pos);
    CHECK(hits[1].rname=="c6");CHECK(hits[1].pos==ref().n_pos);
    CHECK(hits[0].flag==99);CHECK(hits[1].flag==147);
    CHECK(tag_value(hits[0],"X0:i")=="301");CHECK(tag_value(hits[0],"X1:i")=="300");
}

TEST_CASE("aln_meth: CIGAR-capped mates retain their placement even when the lookup cap also binds")
{
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str());
    fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    auto *pe = ba::bwa_init_pe_opt();
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::bwase_initialize();
    for (int end : {0, 1}) for (bool retained : {false, true})
        for (int flags : std::vector<int>{ba::ALN_METH_BIND_CIGAR, ba::ALN_METH_BIND_CIGAR | ba::ALN_METH_BIND_BEST,
                                         ba::ALN_METH_BIND_BEST}) {
            CAPTURE(end); CAPTURE(retained); CAPTURE(flags);
            ba::bwa_seq_t *seqs[2];
            ba::bwa_seqio_t *inputs[2];
            for (int j = 0; j < 2; ++j) {
                const std::string read = j ? aln_test::revcomp(ref().c1.substr(700, 50)) : ref().c1.substr(550, 50);
                inputs[j] = ba::bwa_seq_open(write_fq(j ? "cigar-pe-2.fq" : "cigar-pe-1.fq", {read}).c_str());
                REQUIRE(inputs[j] != nullptr);
                int n = 0;
                seqs[j] = ba::bwa_read_seq(inputs[j], 1, &n, BWA_MODE_COMPREAD, 0);
                REQUIRE(n == 1);
            }
            ba::aln_meth_read_t result[2];
            ba::aln_meth_read_t *r[2] = {result, result + 1};
            for (int j = 0; j < 2; ++j) {
                if (j == end && !retained) continue;
                ba::aln_meth_occ_t o{};
                o.rid = 0; o.hyp = 1; o.strand = j;
                o.pos = j == end ? 900 : (j ? 700 : 550);
                o.alignment.rb = o.pos; o.alignment.re = o.pos + 50;
                o.alignment.cigar = {50u << 4};
                result[j].occ.push_back(o);
                result[j].main = 0; result[j].c1 = 1;
            }
            result[end].flags = flags;
            store_pair(r);
            ba::aln_meth_pe_stage1(opt, 1, seqs, r);
            ba::isize_info_t ii = {};
            ii.avg = 200; ii.std = 20; ii.ap_prior = 1e-5;
            uint64_t total[2] = {}, mapped[2] = {};
            ba::aln_meth_pe_stage2(&mr, &mo, opt, pe, &ii, 1, seqs, r, total, mapped);
            if (flags & ba::ALN_METH_BIND_CIGAR) {
                CHECK((int)seqs[end]->type == (retained ? BWA_TYPE_REPEAT : BWA_TYPE_NO_MATCH));
                CHECK(result[end].main == (retained ? 0 : -1));
                if (retained) CHECK(seqs[end]->pos == 900);
            } else {
                CHECK((int)seqs[end]->type == BWA_TYPE_MATESW);
                CHECK(seqs[end]->pos == (end ? 700 : 550));
            }
            CHECK(result[end].flags == flags);
            CHECK((int)seqs[end]->mapQ == 0);
            CHECK((int)seqs[end]->c1 == 0);
            CHECK((int)seqs[end]->c2 == 0);
            CHECK(seqs[end]->n_multi == 0);
            CHECK((seqs[end]->extra_flag & SAM_FPP) == 0);
            kstring_t text = {0, 0, nullptr};
            ba::aln_meth_print_sam1(&text, &mr, &mo, seqs[end], r[end], end == 0,
                                   seqs[1 - end], BWA_MODE_COMPREAD, 30);
            const std::string record(text.s, text.l);
            free(text.s);
            CHECK(record.find("\tX0:i:") == std::string::npos);
            CHECK(record.find("\tX1:i:") == std::string::npos);
            CHECK(record.find("\tXA:Z:") == std::string::npos);
            for (int j = 0; j < 2; ++j) {
                ba::bwa_free_read_seq(1, seqs[j]);
                CHECK(ba::bwa_seq_close(inputs[j]) == 0);
            }
        }
    free(pe); free(opt); ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: cap rescue skips nonfinite insert penalties without losing safe placements")
{
    namespace ba = bwa_aln;
    FMI_search fmi((ref().fa + ".meth").c_str()); fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    auto *pe = ba::bwa_init_pe_opt();
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo); ba::bwase_initialize();
    for (bool extreme : {false, true}) for (bool safe_anchor : {false, true}) {
        CAPTURE(extreme); CAPTURE(safe_anchor);
        ba::bwa_seq_t *seqs[2]; ba::bwa_seqio_t *inputs[2];
        for (int j = 0; j < 2; ++j) {
            const auto read = j ? aln_test::revcomp(ref().c1.substr(700, 50)) : ref().c1.substr(575, 50);
            inputs[j] = ba::bwa_seq_open(write_fq(j ? "penalty2.fq" : "penalty1.fq", {read}).c_str());
            REQUIRE(inputs[j] != nullptr);
            int n = 0; seqs[j] = ba::bwa_read_seq(inputs[j], 1, &n, BWA_MODE_COMPREAD, 0);
            REQUIRE(n == 1);
        }
        ba::aln_meth_read_t result[2]; ba::aln_meth_read_t *r[2] = {result, result + 1};
        for (int pos : safe_anchor ? std::vector<int>{575, 550} : std::vector<int>{575}) {
            ba::aln_meth_occ_t a{}; a.rid = 0; a.hyp = 1; a.pos = pos;
            a.alignment.rb = pos; a.alignment.re = pos + 50; a.alignment.cigar = {50u << 4};
            result[0].occ.push_back(a);
        }
        result[0].main = 0; result[0].c1 = result[0].occ.size();
        ba::aln_meth_occ_t retained{}; retained.rid = 0; retained.hyp = 1; retained.strand = 1;
        retained.pos = 900; retained.alignment.rb = 900; retained.alignment.re = 950;
        retained.alignment.cigar = {50u << 4};
        result[1].occ.push_back(retained); result[1].main = 0; result[1].flags = ba::ALN_METH_BIND_BEST;
        store_pair(r);
        ba::aln_meth_pe_stage1(opt, 1, seqs, r);
        ba::isize_info_t ii{};
        ii.avg = extreme ? 200 : 199.5;
        ii.std = extreme ? std::numeric_limits<double>::min() : std::sqrt(.2);
        ii.high = 202; ii.ap_prior = 1e-5;
        // The 175-base candidate underflows the Gaussian tail; the 200-base pair is safe.
        uint64_t total[2] = {}, mapped[2] = {};
        ba::aln_meth_pe_stage2(&mr, &mo, opt, pe, &ii, 1, seqs, r, total, mapped);
        REQUIRE(result[1].hits.size() == 1);
        CHECK(seqs[1]->pos == (safe_anchor ? 700 : 900));
        CHECK(result[1].hits[0].pos == seqs[1]->pos);
        CHECK(cigar_of(result[1], result[1].hits[0]) == std::vector<uint32_t>{50u << 4});
        CHECK(result[1].hits[0].cost == 0);
        REQUIRE(seqs[1]->n_cigar == 1);
        CHECK(__cigar_op(seqs[1]->cigar[0]) == 0); CHECK(__cigar_len(seqs[1]->cigar[0]) == 50);
        CHECK((int)seqs[1]->type == (safe_anchor ? BWA_TYPE_MATESW : BWA_TYPE_REPEAT));
        CHECK(result[0].main == (safe_anchor ? 1 : 0));
        CHECK(result[1].flags == ba::ALN_METH_BIND_BEST);
        CHECK((int)seqs[1]->mapQ == 0); CHECK((int)seqs[1]->seQ == 0);
        CHECK((int)seqs[1]->c1 == 0); CHECK((int)seqs[1]->c2 == 0);
        CHECK(seqs[1]->n_multi == 0); CHECK((seqs[1]->extra_flag & SAM_FPP) == 0);
        for (int j = 0; j < 2; ++j) {
            ba::bwa_free_read_seq(1, seqs[j]); CHECK(ba::bwa_seq_close(inputs[j]) == 0);
        }
    }
    free(pe); free(opt); ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: cap rescue accounts all bounded anchors and preserves unique neutral confidence")
{
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    auto *opt=ba::gap_init_opt();opt->s_mm=6;opt->s_gapo=5;opt->s_gape=1;
    auto *pe=ba::bwa_init_pe_opt();ba::bwase_initialize();
    int bad_range=0;bool changed_identity=false;
    SUBCASE("valid bounded insert model") {}
    SUBCASE("same-position different-hypothesis owned anchor is a moved selection") {changed_identity=true;}
    SUBCASE("nonfinite insert model is fatal") {bad_range=1;}
    SUBCASE("oversized bounded window is fatal") {bad_range=2;}
    SUBCASE("anchor outside its contig is fatal") {bad_range=3;}
    for(int anchors:{1,2,255,256}) for(bool cpg:{false,true}) {
        CAPTURE(anchors);CAPTURE(cpg);
        ba::aln_meth_opt_t mo;mo.m.meth_chem=METH_CHEM_TAPS;
        mo.m.meth_scoring=MEM_METH_SCORING_NEUTRAL;mo.m.meth_context=cpg?METH_CTX_CPG:METH_CTX_ALL;
        ba::aln_meth_opt_finish(&mo);
        ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *inputs[2];int n[2];
        const std::string mate=aln_test::revcomp(ref().c1.substr(700,50));
        for(int j=0;j<2;++j) {
            inputs[j]=ba::bwa_seq_open(write_fq(j?"anchors2.fq":"anchors1.fq",{j?mate:ref().c1.substr(550,50)}).c_str());
            seqs[j]=ba::bwa_read_seq(inputs[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);
        }
        ba::aln_meth_read_t result[2];ba::aln_meth_read_t *r[2]={result,result+1};
        for(int k=0;k<anchors;++k) {
            ba::aln_meth_occ_t a{};a.rid=0;a.hyp=1;a.strand=0;a.pos=550+k;
            a.alignment.rb=a.pos;a.alignment.re=a.pos+50;a.alignment.cigar={50u<<4};
            result[0].occ.push_back(a);
        }
        result[0].main=anchors-1;result[0].c1=anchors;
        if(anchors==1) {result[0].c2=1;result[0].n_conv_moved=1;result[0].conv_gap=3;}
        if(changed_identity && anchors==1) {
            auto alternate=result[0].occ[0];alternate.hyp=0;
            alternate.alignment.cigar={25u<<4,1u<<4|1,24u<<4};alternate.alignment.re=alternate.pos+49;
            result[0].occ.insert(result[0].occ.begin(),alternate);result[0].main=1;
        }
        result[1].flags=ba::ALN_METH_BIND_BEST;
        store_pair(r);ba::aln_meth_pe_stage1(opt,1,seqs,r);
        ba::isize_info_t ii={};ii.avg=200;ii.std=20;ii.high=0;ii.ap_prior=1e-5;
        if(bad_range && anchors<=255) {
            if(bad_range==1) ii.std=std::numeric_limits<double>::infinity();
            if(bad_range==2) ii.std=1000000;
            if(bad_range==3) result[0].hits[0].span=(int32_t)(mr.bns->anns[0].len+1-(int64_t)result[0].hits[0].pos);
            // The fatal path must exit 1; returning ends the child with 0 and fails the check.
            bwa_tests::TempDir err_dir{"aln_meth_cap_fatal"};
            const std::string err=err_dir.path()+"/stderr";
            const int status=bwa_tests::run_in_child([&] {
                // A window clipped to its contig exceeds 65535 bases only on a contig longer than
                // that: lengthen the anchors' contig (c1) in this child alone. The window size
                // check exits before the window is fetched.
                if(bad_range==2) mr.bns->anns[0].len=1<<20;
                uint64_t total[2]={},mapped[2]={};
                ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
            },err.c_str());
            CHECK(WIFEXITED(status));CHECK(WEXITSTATUS(status)==1);
            const char *expected[]={"","ERROR: --meth invalid cap-rescue insert-size range",
                                    "ERROR: --meth rescue window exceeds allocation budget",
                                    "ERROR: --meth cap-rescue anchor leaves contig"};
            std::ifstream in(err);std::stringstream text;text<<in.rdbuf();
            CHECK(text.str()==std::string(expected[bad_range])+"\n");
            for(int j=0;j<2;++j){ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(inputs[j]);}
            continue;
        }
        uint64_t total[2]={},mapped[2]={};ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
        if(anchors<=255) {
            CHECK((int)seqs[1]->type==BWA_TYPE_MATESW);CHECK(seqs[1]->pos==700);
            CHECK((int)seqs[1]->mapQ==0);CHECK((int)seqs[1]->seQ==0);
            CHECK((int)seqs[1]->c1==0);CHECK((int)seqs[1]->c2==0);CHECK(seqs[1]->n_multi==0);
            CHECK((seqs[0]->extra_flag&SAM_FPP)==0);CHECK((seqs[1]->extra_flag&SAM_FPP)==0);
            CHECK(result[0].main==0);CHECK(seqs[0]->pos==550);
            CHECK((int)seqs[0]->mapQ==(anchors==1 && !changed_identity?18:0));
            if(changed_identity && anchors==1) {
                CHECK(result[0].hyp==0);REQUIRE(seqs[0]->n_cigar==3);
                CHECK(__cigar_op(seqs[0]->cigar[1])==1);
            }
            REQUIRE(result[1].hits.size()==1);CHECK(result[1].hits[0].cost==0);
            CHECK(result[1].hits[0].n_conv==0);CHECK(result[1].hits[0].n_mm==0);
        } else {
            CHECK((int)seqs[1]->type==BWA_TYPE_NO_MATCH);CHECK(result[1].main==-1);
            CHECK(result[0].main==255);CHECK((int)seqs[0]->mapQ==0);
        }
        for(int j=0;j<2;++j){ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(inputs[j]);}
    }
    free(pe);free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: cap rescue ranks raw chemistry cost then neutral conversions independent of anchor order")
{
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    int rid=-1;for(int k=0;k<mr.bns->n_seqs;++k) if(std::string(mr.bns->anns[k].name)=="cap_choice") rid=k;
    REQUIRE(rid>=0);const int64_t base=mr.bns->anns[rid].offset;
    auto *opt=ba::gap_init_opt();opt->s_mm=6;opt->s_gapo=5;opt->s_gape=1;
    auto *pe=ba::bwa_init_pe_opt();ba::bwase_initialize();
    for(bool neutral:{false,true}) for(bool order:{false,true}) for(bool cpg:{false,true}) {
        ba::aln_meth_opt_t mo;mo.m.meth_chem=METH_CHEM_TAPS;
        mo.m.meth_scoring=neutral?MEM_METH_SCORING_NEUTRAL:MEM_METH_SCORING_GENOMIC;
        mo.m.meth_context=cpg?METH_CTX_CPG:METH_CTX_ALL;ba::aln_meth_opt_finish(&mo);
        ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *input[2];int n[2];
        for(int j=0;j<2;++j) {
            const auto seq=j?aln_test::revcomp(ref().cap_read):ref().c10.substr(100,50);
            input[j]=ba::bwa_seq_open(write_fq(j?"cap-choice2.fq":"cap-choice1.fq",{seq}).c_str());
            seqs[j]=ba::bwa_read_seq(input[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);
        }
        ba::aln_meth_read_t result[2];ba::aln_meth_read_t *r[2]={result,result+1};
        for(int k=0;k<2;++k) {
            ba::aln_meth_occ_t a{};a.rid=rid;a.hyp=1;a.strand=0;a.pos=base+100+400*(k^(int)order);
            a.alignment.rb=a.pos;a.alignment.re=a.pos+50;a.alignment.cigar={50u<<4};result[0].occ.push_back(a);
        }
        result[0].main=0;result[0].c1=2;result[1].flags=ba::ALN_METH_BIND_BEST;
        // Existing best-known cost zero still accepts neutral conversions at zero cost.
        ba::aln_meth_occ_t known{};known.rid=rid;known.hyp=1;known.strand=1;known.pos=base;
        known.alignment.rb=base;known.alignment.re=base+50;known.alignment.cigar={50u<<4};
        result[1].occ.push_back(known);result[1].main=0;
        store_pair(r);ba::aln_meth_pe_stage1(opt,1,seqs,r);
        ba::isize_info_t ii={};ii.avg=200;ii.std=5;ii.ap_prior=1e-5;
        uint64_t total[2]={},mapped[2]={};ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
        REQUIRE(result[1].hits.size()==1);const auto &o=result[1].hits[0];
        CHECK(o.pos==(bwtint_t)(base+(neutral?650:250)));
        CHECK(o.n_conv==(neutral?0:1));CHECK(o.n_mm==0);CHECK(o.cost==0);
        CHECK(cigar_of(result[1],o)==std::vector<uint32_t>{50u<<4});
        CHECK(seqs[0]->pos==(bwtint_t)(base+(neutral?500:100)));
        CHECK((int)seqs[1]->type==BWA_TYPE_MATESW);CHECK((int)seqs[1]->mapQ==0);
        CHECK((int)seqs[0]->mapQ==0);CHECK((seqs[0]->extra_flag&SAM_FPP)==0);
        for(int j=0;j<2;++j){ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(input[j]);}
    }
    free(pe);free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: a refined window whose counts overflow a record is dropped, not fatal")
{
    // Read 1 C->T converts a poly-C read to poly-T, which hits a homopolymer T run in the converted
    // index with few differences. Refined against the original reference (where read C over
    // reference T is not free for TAPS/5-base), the best global alignment needs more than 255 gap
    // extensions: it cannot be stored in a record, so it must not compete, and must not abort.
    // Beside the shared MethRef index (ref().fa), under a name of its own.
    const std::string fa = ref().tmp.unique_file("_homopolymer.fa");
    uint32_t st = 424242;
    const std::string left = aln_test::lcg_dna(st, 2000), right = aln_test::lcg_dna(st, 2000);
    REQUIRE(aln_test::write_test_fasta(fa, {{"poly", left + std::string(400, 'T') + right}}));
    std::vector<std::string> args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &s : args) argv.push_back(&s[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    const std::string polyc(150, 'C');
    const std::string adapter = "GAAGAGCACACGTCTGAACTCCAGTCACATGTAAGTATCTAGTGTGTCGTCTTTTTTTTT";
    for (const char *mode : {"--meth=taps", "--meth=5base"}) {
        CAPTURE(mode);
        // Single-end: no representable candidate, so the read is unmapped.
        auto se = run_aln({mode}, {write_fq("polyc.fq", {polyc})}, fa);
        REQUIRE(se.size() == 1);
        CHECK((se[0].flag & 4) != 0);
        // Paired: both mates are reported, neither aborts the run. One pair cannot infer an
        // insert size, so mate rescue does not run here (see the next case for rescue).
        auto pe = run_aln({mode}, {write_fq("polyc_1.fq", {adapter}), write_fq("polyc_2.fq", {std::string(150, 'G')})}, fa);
        REQUIRE(pe.size() == 2);
    }
    // EM-seq frees read C over reference T after conversion, so the same read still places.
    auto em = run_aln({"--meth=emseq", "--meth-scoring", "collapsed"}, {write_fq("polyc_em.fq", {polyc})}, fa);
    REQUIRE(em.size() == 1);
    CHECK((em[0].flag & 4) == 0);
}

TEST_CASE("aln_meth: mate rescue drops a candidate whose counts overflow a record, not fatal")
{
    // Mate rescue with a valid insert size and a unique anchor: the mate is 800 bases of c1 with
    // a read insertion. A 200-base insertion is rescued (the rescue path runs); a 260-base one
    // needs 259 gap extensions, more than a record holds, so the mate stays unmapped.
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    auto *opt=ba::gap_init_opt();auto *pe=ba::bwa_init_pe_opt();ba::bwase_initialize();
    const int anchor=100,start=600,span=800;
    uint32_t st=97531;
    for(int insertion : {200,260}) {
        CAPTURE(insertion);
        const std::string seg=ref().c1.substr(start,span);
        const std::string mate=aln_test::revcomp(seg.substr(0,400)+aln_test::lcg_dna(st,insertion)+seg.substr(400));
        ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *inputs[2];int n[2];
        for(int j=0;j<2;++j) {
            inputs[j]=ba::bwa_seq_open(write_fq(j?"overflow-rescue2.fq":"overflow-rescue1.fq",{j?mate:std::string(50,'A')}).c_str());
            seqs[j]=ba::bwa_read_seq(inputs[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);
        }
        ba::aln_meth_read_t result[2];ba::aln_meth_read_t *r[2]={result,result+1};
        ba::aln_meth_occ_t o{};o.rid=0;o.strand=0;o.hyp=1;
        o.pos=mr.bns->anns[0].offset+anchor;o.alignment.rb=o.pos;o.alignment.re=o.pos+50;
        o.alignment.cigar={50u<<4};result[0].occ.push_back(o);result[0].main=0;result[0].c1=1;
        store_pair(r);ba::aln_meth_pe_stage1(opt,1,seqs,r);
        REQUIRE((int)seqs[0]->mapQ>=17);REQUIRE((int)seqs[1]->type==BWA_TYPE_NO_MATCH);
        ba::isize_info_t ii={};ii.avg=start+span-anchor;ii.std=10;ii.ap_prior=1e-5;
        ii.low=100;ii.high=2000;ii.high_bayesian=2000;
        uint64_t total[2]={},mapped[2]={};ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
        CHECK(total[1]==1); // the singleton was offered to mate rescue
        if(insertion==200) {
            CHECK(mapped[1]==1);
            REQUIRE((int)seqs[1]->type==BWA_TYPE_MATESW);
            CHECK(seqs[1]->pos==(bwtint_t)(mr.bns->anns[0].offset+start));
            CHECK((int)seqs[1]->strand==1);
            CHECK((int)seqs[1]->n_gapo==1);CHECK((int)seqs[1]->n_gape==insertion-1);
            REQUIRE(seqs[1]->n_cigar==3);
            CHECK(__cigar_op(seqs[1]->cigar[0])==FROM_M);CHECK(__cigar_op(seqs[1]->cigar[2])==FROM_M);
            CHECK(__cigar_op(seqs[1]->cigar[1])==FROM_I);CHECK(__cigar_len(seqs[1]->cigar[1])==insertion);
            CHECK(__cigar_len(seqs[1]->cigar[0])+__cigar_len(seqs[1]->cigar[2])==span);
            CHECK((seqs[1]->extra_flag&SAM_FPP)!=0);
        } else {
            CHECK(mapped[1]==0);
            CHECK((int)seqs[1]->type==BWA_TYPE_NO_MATCH);CHECK(seqs[1]->cigar==nullptr);
            CHECK((seqs[0]->extra_flag&SAM_FPP)==0);CHECK((seqs[1]->extra_flag&SAM_FPP)==0);
        }
        for(int j=0;j<2;++j){ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(inputs[j]);}
    }
    free(pe);free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: mate rescue ignores -k, as stock rescue does")
{
    // Mate rescue with a valid insert size and a unique anchor, under -k 0: the mate is 50 bases of
    // c1 with two transversions (never conversions), one in each end's 32-base seed, so its seed
    // holds a difference in either orientation. Stock rescue ignores -k, so the mate is rescued, with
    // and without a known SNV in the rescue window (the site-aware rescue's trials). In the site arm
    // the mate carries the site's ALT as well, so only the ALT trial gives the two-mismatch
    // placement: a rescue that rejected ALT trials under -k 0 would keep the REF trial's three.
    namespace ba=bwa_aln;
    FMI_search fmi((ref().fa+".meth").c_str());fmi.load_index(false,1);
    ba::aln_meth_ref_t mr;REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    auto *opt=ba::gap_init_opt();opt->max_seed_diff=0;
    auto *pe=ba::bwa_init_pe_opt();ba::bwase_initialize();
    const int anchor=100,start=600,span=50;
    auto transversion=[](char b){return b=='A'?'C':b=='C'?'A':b=='G'?'T':'G';};
    std::string seg=ref().c1.substr(start,span);
    seg[10]=transversion(seg[10]);seg[39]=transversion(seg[39]);
    const int ref_code=(int)std::string("ACGT").find(ref().c1[start+25]);
    REQUIRE(ref_code>=0);
    const int alt_code=(ref_code+1)&3; // A>C, C>G, G>T, T>A: never a conversion on either strand
    std::string alt_seg=seg;alt_seg[25]="ACGT"[alt_code];
    ba::ks_sites_t sites;
    sites.by_contig.assign(mr.bns->n_seqs,{});
    sites.by_contig[0]={{(int64_t)start+25,(uint8_t)ref_code,(uint8_t)alt_code}};
    sites.n_sites=1;
    for(bool site : {false,true}) {
        CAPTURE(site);
        mr.known_snvs=site?&sites:nullptr;
        const std::string mate=aln_test::revcomp(site?alt_seg:seg);
        ba::bwa_seq_t *seqs[2];ba::bwa_seqio_t *inputs[2];int n[2];
        for(int j=0;j<2;++j) {
            inputs[j]=ba::bwa_seq_open(write_fq(j?"seed-rescue2.fq":"seed-rescue1.fq",{j?mate:std::string(50,'A')}).c_str());
            seqs[j]=ba::bwa_read_seq(inputs[j],1,&n[j],BWA_MODE_COMPREAD,0);REQUIRE(n[j]==1);
        }
        ba::aln_meth_read_t result[2];ba::aln_meth_read_t *r[2]={result,result+1};
        ba::aln_meth_occ_t o{};o.rid=0;o.strand=0;o.hyp=1;
        o.pos=mr.bns->anns[0].offset+anchor;o.alignment.rb=o.pos;o.alignment.re=o.pos+50;
        o.alignment.cigar={50u<<4};result[0].occ.push_back(o);result[0].main=0;result[0].c1=1;
        store_pair(r);ba::aln_meth_pe_stage1(opt,1,seqs,r);
        REQUIRE((int)seqs[0]->mapQ>=17);REQUIRE((int)seqs[1]->type==BWA_TYPE_NO_MATCH);
        ba::isize_info_t ii={};ii.avg=start+span-anchor;ii.std=10;ii.ap_prior=1e-5;
        ii.low=100;ii.high=2000;ii.high_bayesian=2000;
        uint64_t total[2]={},mapped[2]={};ba::aln_meth_pe_stage2(&mr,&mo,opt,pe,&ii,1,seqs,r,total,mapped);
        CHECK(total[1]==1);CHECK(mapped[1]==1);
        REQUIRE((int)seqs[1]->type==BWA_TYPE_MATESW);
        CHECK(seqs[1]->pos==(bwtint_t)(mr.bns->anns[0].offset+start));
        CHECK((int)seqs[1]->strand==1);
        CHECK((int)seqs[1]->n_mm==2);CHECK((int)seqs[1]->n_gapo==0);CHECK((int)seqs[1]->n_gape==0);
        REQUIRE(seqs[1]->n_cigar==1);
        CHECK(__cigar_op(seqs[1]->cigar[0])==FROM_M);CHECK(__cigar_len(seqs[1]->cigar[0])==span);
        // the site arm's rescue credits the site's ALT (the aln_site_key of position and allele)
        const int64_t site_key=((int64_t)(mr.bns->anns[0].offset+start+25)<<2)|alt_code;
        CHECK(result[1].ks_site==(site?site_key:-1));
        for(int j=0;j<2;++j){ba::bwa_free_read_seq(1,seqs[j]);ba::bwa_seq_close(inputs[j]);}
    }
    mr.known_snvs=nullptr;
    free(pe);free(opt);ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: a read with a '-' base places on both strands instead of stopping the run")
{
    // aln reads '-' as base code 5 (bwa's own table), which the search accepts as an ambiguous
    // base. The refinement must take it as N on both strands, not reject the window and stop.
    const std::string x = ref().c1.substr(800, 50);
    std::string fwd = conv(x, 'C', 'T');
    std::string rev = conv(aln_test::revcomp(x), 'C', 'T');
    fwd[25] = '-';
    rev[25] = '-';
    const auto v = run_aln({"--meth"}, {write_fq("dash.fq", {fwd, rev})});
    REQUIRE(v.size() == 2);
    CHECK(v[0].flag == 0);
    CHECK(v[0].rname == "c1");
    CHECK(v[0].pos == 801);
    CHECK(v[0].cigar == "50M");
    CHECK(v[1].flag == 16);
    CHECK(v[1].rname == "c1");
    CHECK(v[1].pos == 801);
    CHECK(v[1].cigar == "50M");
    // SEQ prints the '-' as N (stock aln prints a NUL byte), on both strands.
    const std::string sam = slurp_out();
    CHECK(sam.find('\0') == std::string::npos);
    std::vector<std::string> seqs;
    std::stringstream ss(sam);
    for (std::string l; std::getline(ss, l);) {
        if (l.empty() || l[0] == '@') continue;
        std::stringstream fs(l);
        std::string f;
        for (int k = 0; k < 10 && std::getline(fs, f, '\t'); ++k) {}
        seqs.push_back(f);
    }
    REQUIRE(seqs.size() == 2);
    std::string want_fwd = fwd, want_rev = aln_test::revcomp(rev.substr(0, 25) + "N" + rev.substr(26));
    want_fwd[25] = 'N';
    CHECK(seqs[0] == want_fwd);
    CHECK(seqs[1] == want_rev);
}

TEST_CASE("aln_meth: a window longer than the realigner accepts is dropped, not fatal")
{
    // A 65535-base read (the longest aln accepts) with one deleted base spans 65536 reference
    // bases, one more than the realigner evaluates. That candidate cannot be scored: the read is
    // reported without it (unmapped here, as it is the only candidate) and the next read still maps.
    bwa_tests::TempDir tmp{"aln_meth_long"}; // this case's index and reads, removed when it ends
    const std::string fa = tmp.unique_file();
    uint32_t st = 777;
    const std::string contig = aln_test::lcg_dna(st, 70000);
    REQUIRE(aln_test::write_test_fasta(fa, {{"long", contig}}));
    std::vector<std::string> args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &s : args) argv.push_back(&s[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)args.size(), argv.data()) == 0);
    std::string longest = contig.substr(1000, 65536);
    longest.erase(30000, 1); // one deletion in the read: 65535 bases over 65536
    REQUIRE(longest.size() == 65535);
    const std::string next = contig.substr(200, 50);
    const std::string out = tmp.path() + "/long.sam", fq = tmp.path() + "/long.fq";
    {
        std::ofstream reads(fq);
        const std::string rs[2] = {conv(longest, 'C', 'T'), conv(next, 'C', 'T')};
        for (int i = 0; i < 2; ++i)
            reads << "@r" << i << "\n" << rs[i] << "\n+\n" << std::string(rs[i].size(), 'I') << "\n";
        REQUIRE(reads.good());
    }
    std::vector<std::string> a = {"aln", "-f", out, "--meth", "-n", "1", fa, fq};
    std::vector<char *> v;
    for (auto &s : a) v.push_back(&s[0]);
    v.push_back(nullptr);
    REQUIRE(main_aln((int)a.size(), v.data()) == 0);
    std::ifstream in(out);
    const auto recs = parse_records(in);
    REQUIRE(recs.size() == 2);
    CHECK((recs[0].flag & 4) != 0);
    CHECK(recs[1].flag == 0);
    CHECK(recs[1].rname == "long");
    CHECK(recs[1].pos == 201);
    CHECK(recs[1].cigar == "50M");
}

TEST_CASE("aln_meth: mate rescue takes a read '-' base as N instead of stopping the run")
{
    std::vector<std::string> one,two;
    for(int i=0;i<45;++i) {
        const int start=100+50*i,span=180+i%21;
        one.push_back(ref().c1.substr(start,50));
        two.push_back(aln_test::revcomp(ref().c1.substr(start+span-50,50)));
    }
    // As in the rescue test above, search cannot propose the last mate; a '-' (code 5) in it
    // must reach the local rescue and the realigner as N.
    for(int at : {15,25,35}) two.back()[at]=two.back()[at]=='A'?'C':'A';
    two.back()[5]='-';
    const auto v=run_aln({"--meth","-n","0","-l","1024"},
                        {write_fq("rescue-dash-one.fq",one),write_fq("rescue-dash-two.fq",two)});
    REQUIRE(v.size()==90);
    CHECK((v[89].flag&4)==0);CHECK((v[89].flag&2)!=0);
    CHECK(v[89].pos==2433);CHECK(v[89].cigar=="50M");
    CHECK(tag_value(v[89],"XT:A")=="M");
    const std::string sam=slurp_out();
    CHECK(sam.find('\0')==std::string::npos);
}

namespace {
// Read 2 of a planted pair: the reverse complement of the fragment's last reference bases, with
// `shift` bases deleted from the read (shift > 0, so it spans 50 + shift reference bases) or
// -shift bases inserted (it spans 50 + shift), always 50 bases long. The fragment, from read 1's
// start to read 2's reference end, is `frag` bases.
std::string gapped_read2(const std::string &genome, int start, int frag, int shift)
{
    const int span = 50 + shift;
    std::string g = genome.substr(start + frag - span, span);
    if (shift > 0) g.erase(25, shift);
    else g.insert(23, std::string("GATTACA").substr(0, -shift));
    REQUIRE(g.size() == 50);
    return aln_test::revcomp(g);
}

// The mean the "[infer_isize] inferred external isize" report prints (3 decimals), or -1.
double reported_isize(const std::string &err)
{
    const std::string key = "inferred external isize from ";
    const size_t at = err.find(key);
    if (at == std::string::npos) return -1;
    const size_t colon = err.find(": ", at);
    return colon == std::string::npos ? -1 : std::strtod(err.c_str() + colon + 2, nullptr);
}
} // namespace

TEST_CASE("aln_meth: ref-span-insert holds a gapped mate's reference span, not its read length, to -a"
          * doctest::test_suite("unit/aln_meth"))
{
    // With -A -a 200, a pair is proper when its insert is at most 200. Read 2 of pair 0 has a
    // 4-base deletion: its insert is 202 by reference span, 198 by read length. Read 2 of pair 1
    // has a 4-base insertion: 198 by span, 202 by read length. TLEN is from the CIGAR either way.
    bool meth = false, converted = false;
    SUBCASE("ordinary") {}
    SUBCASE("meth exact") { meth = true; }
    SUBCASE("meth converted") { meth = converted = true; }
    const int start[2] = {500, 1500}, frag[2] = {202, 198}, shift[2] = {4, -4};
    std::vector<std::string> reads[2];
    for (int i = 0; i < 2; ++i) {
        std::string one = ref().c1.substr(start[i], 50), two = gapped_read2(ref().c1, start[i], frag[i], shift[i]);
        if (converted) { one = conv(one, 'C', 'T'); two = conv(two, 'G', 'A'); }
        reads[0].push_back(one); reads[1].push_back(two);
    }
    const std::vector<std::string> input = {write_fq("span-a1.fq", reads[0]), write_fq("span-a2.fq", reads[1])};
    std::vector<std::string> args = {"-A", "-a", "200", "-n", "3", "-e", "10", "-l", "1024"};
    if (meth) args.push_back("--meth");
    for (bool option : {false, true}) {
        CAPTURE(option);
        std::vector<std::string> a = args;
        if (option) a.push_back("--ref-span-insert");
        const auto out = run_aln(a, input);
        REQUIRE(out.size() == 4);
        for (int i = 0; i < 2; ++i) {
            CAPTURE(i);
            const Rec &r1 = out[2 * i], &r2 = out[2 * i + 1];
            const bool proper = option ? frag[i] <= 200 : frag[i] - shift[i] <= 200;
            CHECK(r1.flag == (proper ? 99 : 97)); CHECK(r2.flag == (proper ? 147 : 145));
            CHECK(r1.rname == "c1"); CHECK(r2.rname == "c1");
            CHECK(r1.pos == start[i] + 1); CHECK(r1.cigar == "50M");
            CHECK(r2.pos == start[i] + frag[i] - (50 + shift[i]) + 1);
            // The whole CIGAR is one indel between two matches, at a placement that turns the planted
            // read back into the reference: the aligner may pick any of several equally scored ones,
            // and under --meth a C/T difference on this strand is a free conversion.
            auto fold = [&](std::string x) { return meth ? conv(x, 'C', 'T') : x; };
            const std::string window = fold(ref().c1.substr(start[i] + frag[i] - (50 + shift[i]), 50 + shift[i]));
            const std::string planted = fold(aln_test::revcomp(gapped_read2(ref().c1, start[i], frag[i], shift[i])));
            const char op = shift[i] > 0 ? 'D' : 'I';
            int left = -1, right = -1;
            CHECK(std::sscanf(r2.cigar.c_str(), shift[i] > 0 ? "%dM4D%dM" : "%dM4I%dM", &left, &right) == 2);
            CHECK(r2.cigar == std::to_string(left) + "M4" + op + std::to_string(right) + "M");
            REQUIRE(left > 0); REQUIRE(right > 0); REQUIRE(left + right == 50 - (shift[i] > 0 ? 0 : 4));
            if (shift[i] > 0) CHECK(window.substr(0, left) + window.substr(left + 4) == planted);
            else CHECK(planted.substr(0, left) + planted.substr(left + 4) == window);
            CHECK(r1.tlen == frag[i]); CHECK(r2.tlen == -frag[i]);
        }
    }
}

TEST_CASE("aln_meth: ref-span-insert estimates the insert size from gapped mates' reference spans"
          * doctest::test_suite("unit/aln_meth"))
{
    // 30 planted pairs whose read 2 has a 4-base deletion: each fragment (read 1's start to read
    // 2's reference end) is 4 bases longer than the read-length measurement of it.
    bool meth = false, converted = false;
    SUBCASE("ordinary") {}
    SUBCASE("meth exact") { meth = true; }
    SUBCASE("meth converted") { meth = converted = true; }
    std::vector<std::string> reads[2];
    double sum = 0;
    for (int i = 0; i < 30; ++i) {
        const int start = 100 + 80 * i, frag = 180 + i % 21;
        std::string one = ref().c1.substr(start, 50), two = gapped_read2(ref().c1, start, frag, 4);
        if (converted) { one = conv(one, 'C', 'T'); two = conv(two, 'G', 'A'); }
        reads[0].push_back(one); reads[1].push_back(two);
        sum += frag;
    }
    const std::vector<std::string> input = {write_fq("span-ii1.fq", reads[0]), write_fq("span-ii2.fq", reads[1])};
    std::vector<std::string> args = {"-n", "2", "-e", "10", "-l", "1024"};
    if (meth) args.push_back("--meth");
    const int verbose = bwa_verbose;
    for (bool option : {false, true}) {
        CAPTURE(option);
        std::vector<std::string> a = args;
        if (option) a.push_back("--ref-span-insert");
        std::string err;
        {
            bwa_tests::StderrCapture capture;
            const auto out = run_aln(a, input);
            err = capture.text();
            REQUIRE(out.size() == 60);
            for (const auto &r : out) CHECK((r.flag & 2) != 0);
        }
        bwa_verbose = verbose;
        CHECK(reported_isize(err) == doctest::Approx(sum / 30 - (option ? 0 : 4)).epsilon(1e-5));
    }
}

TEST_CASE("aln_meth: exact-rescue-window rescues a mate at the stated window's end; plain aln keeps sampe's window"
          * doctest::test_suite("unit/aln_meth"))
{
    // 40 calibration pairs of 30 bp reads (inserts 96-104), then a singleton whose reverse mate,
    // which carries a transversion so -n 0 cannot place it, ends at the last base of the stated
    // window (avg + 3 std + 15 past the anchor's start, rounded out). sampe's window ends one or
    // two bases short, so stock rescue clips the mate there; the exact window holds all of it.
    namespace ba = bwa_aln;
    bool meth = false;
    SUBCASE("ordinary") {}
    SUBCASE("meth") { meth = true; }
    const int len = 30, n_cal = 40, anchor = 2300;
    std::vector<std::string> reads[2];
    ba::bwa_seq_t ends[2][n_cal] = {};
    for (int i = 0; i < n_cal; ++i) {
        const int start = 100 + 50 * i, insert = 100 + i % 9 - 4;
        reads[0].push_back(ref().c1.substr(start, len));
        reads[1].push_back(aln_test::revcomp(ref().c1.substr(start + insert - len, len)));
        ends[0][i].pos = start; ends[1][i].pos = start + insert - len; ends[1][i].strand = 1;
        ends[0][i].len = ends[1][i].len = len; ends[0][i].mapQ = ends[1][i].mapQ = 25;
    }
    ba::bwa_seq_t *seqs[2] = {ends[0], ends[1]};
    ba::isize_info_t ii = {};
    REQUIRE(ba::infer_isize(n_cal, seqs, &ii, 1e-5, 100000, nullptr, 0) == 0);
    int64_t sb, se, eb, ee;
    ba::aln_rescue_window(anchor, true, len, &ii, false, &sb, &se);
    ba::aln_rescue_window(anchor, true, len, &ii, true, &eb, &ee);
    // Independently of aln_rescue_window: the calibration inserts' mean, the stated window's end
    // (avg + 3 std + len/2 past the anchor, rounded up) and sampe's truncated end.
    double mean = 0;
    for (int i = 0; i < n_cal; ++i) mean += 100 + i % 9 - 4;
    mean /= n_cal;
    CHECK(ii.avg == doctest::Approx(mean));
    CHECK(ee == anchor + (int64_t)std::ceil(ii.avg + 3 * ii.std + len * 0.5));
    CHECK(se == (int64_t)((double)(int64_t)(anchor + ii.avg - 3 * ii.std - len * 1.5) + 6 * ii.std + 2 * len));
    const int lost = (int)(ee - se);
    REQUIRE(lost >= 1); REQUIRE(lost <= 2); REQUIRE(sb == eb);
    std::string mate = ref().c1.substr(ee - len, len);
    const char tv[] = {'C', 'A', 'T', 'G'}; // A>C, C>A, G>T, T>G: never a conversion
    mate[10] = tv[std::string("ACGT").find(mate[10])];
    reads[0].push_back(ref().c1.substr(anchor, len));
    reads[1].push_back(aln_test::revcomp(mate));
    const std::vector<std::string> input = {write_fq("exact-window1.fq", reads[0]), write_fq("exact-window2.fq", reads[1])};
    auto run = [&](std::vector<std::string> extra) {
        std::vector<std::string> args = {"-n", "0", "-l", "1024"};
        if (meth) args.push_back("--meth");
        args.insert(args.end(), extra.begin(), extra.end());
        const auto recs = run_aln(args, input);
        REQUIRE(recs.size() == 2 * (n_cal + 1));
        std::stringstream in(slurp_out()); // the records' text, without the header (@PG has the flags)
        std::string body;
        for (std::string l; std::getline(in, l);) if (l.empty() || l[0] != '@') body += l + "\n";
        return std::make_pair(recs, body);
    };
    const auto by_default = run({}), off = run({"--no-exact-rescue-window"}), on = run({"--exact-rescue-window"});
    const auto &stock = off.first[2 * n_cal + 1], &exact = on.first[2 * n_cal + 1];
    CHECK((stock.flag & 4) == 0); CHECK((exact.flag & 4) == 0);
    CHECK(stock.pos == ee - len + 1); CHECK(exact.pos == ee - len + 1);
    CHECK(stock.cigar == std::to_string(len - lost) + "M" + std::to_string(lost) + "S");
    CHECK(exact.cigar == std::to_string(len) + "M");
    CHECK(tag_value(exact, "NM:i") == "1");
    // Plain aln keeps sampe's window unless asked; --meth takes the exact one unless told not to.
    CHECK(by_default.second == (meth ? on.second : off.second));
    // The calibration pairs are proper and need no rescue: every field of their records, tags
    // included, is the same in both modes.
    std::stringstream off_body(off.second), on_body(on.second);
    for (int i = 0; i < 2 * n_cal; ++i) {
        CAPTURE(i);
        std::string off_line, on_line;
        REQUIRE(static_cast<bool>(std::getline(off_body, off_line)));
        REQUIRE(static_cast<bool>(std::getline(on_body, on_line)));
        CHECK(off_line == on_line);
    }
}

TEST_CASE("aln_meth: cap rescue takes a reverse anchor's end as mate rescue does")
{
    // A reverse anchor with a one-base deletion: 50 read bases over 51 reference bases. Mate rescue
    // places a forward mate's window from the anchor's read-length end (pos + len), or its reference
    // end under --ref-span-insert, and the cap-rescue window, exact or not, must start at the same
    // base. The window's offset is an integer here, so both modes start it at the same base. The
    // lookup-capped mate lies exactly at that start: from the read-length end its first base is in
    // the window and it is placed end to end; from the reference end the window starts a base
    // later, so the only candidate clips the first base and the mate keeps its retained locus.
    namespace ba = bwa_aln;
    bool ref_span = false, exact = true;
    SUBCASE("read-length end") {}
    SUBCASE("no-exact-rescue-window: read-length end") { exact = false; }
    SUBCASE("ref-span-insert: reference end") { ref_span = true; }
    FMI_search fmi((ref().fa + ".meth").c_str()); fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    auto *pe = ba::bwa_init_pe_opt();
    pe->exact_rescue_window = exact ? 1 : 0; pe->ref_span_insert = ref_span ? 1 : 0;
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo); ba::bwase_initialize();
    const int len = 50, anchor = 1500, retained_pos = 400;
    ba::isize_info_t ii{};
    ii.avg = 200; ii.std = 10; ii.high = 300; ii.ap_prior = 1e-5;
    // The window's start from the read-length end: floor(-avg - 3 std - len / 2) before it.
    const int mate = anchor + len + (int)std::floor(-ii.avg - 3 * ii.std - len * 0.5);
    REQUIRE(mate == anchor - 205);
    ba::bwa_seq_t *seqs[2]; ba::bwa_seqio_t *inputs[2];
    for (int j = 0; j < 2; ++j) {
        const auto read = j ? aln_test::revcomp(ref().c1.substr(anchor, 25) + ref().c1.substr(anchor + 26, 25))
                            : ref().c1.substr(mate, len);
        inputs[j] = ba::bwa_seq_open(write_fq(j ? "gapped-anchor2.fq" : "gapped-anchor1.fq", {read}).c_str());
        REQUIRE(inputs[j] != nullptr);
        int n = 0; seqs[j] = ba::bwa_read_seq(inputs[j], 1, &n, BWA_MODE_COMPREAD, 0);
        REQUIRE(n == 1);
    }
    ba::aln_meth_read_t result[2]; ba::aln_meth_read_t *r[2] = {result, result + 1};
    ba::aln_meth_occ_t retained{}; retained.rid = 0; retained.hyp = 1;
    retained.pos = retained_pos; retained.alignment.rb = retained_pos; retained.alignment.re = retained_pos + len;
    retained.alignment.cigar = {(uint32_t)len << 4};
    result[0].occ.push_back(retained); result[0].main = 0; result[0].flags = ba::ALN_METH_BIND_BEST;
    ba::aln_meth_occ_t a{}; a.rid = 0; a.hyp = 1; a.strand = 1; a.pos = anchor;
    a.alignment.rb = anchor; a.alignment.re = anchor + len + 1;
    a.alignment.cigar = {25u << 4, 1u << 4 | 2, 25u << 4};
    result[1].occ.push_back(a); result[1].main = 0; result[1].c1 = 1;
    store_pair(r);
    ba::aln_meth_pe_stage1(opt, 1, seqs, r);
    uint64_t total[2] = {}, mapped[2] = {};
    ba::aln_meth_pe_stage2(&mr, &mo, opt, pe, &ii, 1, seqs, r, total, mapped);
    REQUIRE(result[0].hits.size() == 1);
    CHECK(seqs[0]->pos == (ref_span ? retained_pos : mate));
    CHECK(result[0].hits[0].pos == seqs[0]->pos);
    CHECK(cigar_of(result[0], result[0].hits[0]) == std::vector<uint32_t>{(uint32_t)len << 4});
    CHECK((int)seqs[0]->type == (ref_span ? BWA_TYPE_REPEAT : BWA_TYPE_MATESW));
    CHECK(seqs[1]->pos == (uint64_t)anchor); // the anchor stays where it was
    for (int j = 0; j < 2; ++j) {
        ba::bwa_free_read_seq(1, seqs[j]); CHECK(ba::bwa_seq_close(inputs[j]) == 0);
    }
    free(pe); free(opt); ba::aln_meth_ref_free(&mr);
}

TEST_CASE("aln_meth: cap rescue floors a forward anchor's mate at the anchor's end as mate rescue does")
{
    // A forward anchor with a one-base deletion: 50 read bases over 51 reference bases. Without
    // --short-insert, mate rescue starts a reverse mate's window no earlier than the anchor's end:
    // its read-length end (pos + len), or its reference end under --ref-span-insert. The capped
    // mate starts at pos + len, a base before the reference end: from the read-length floor it is
    // placed end to end, in either window mode; from the reference-end floor its first base lies
    // outside the window, so the only candidate clips it and the mate keeps its retained locus.
    namespace ba = bwa_aln;
    bool ref_span = false, exact = true;
    SUBCASE("read-length floor") {}
    SUBCASE("no-exact-rescue-window: read-length floor") { exact = false; }
    SUBCASE("ref-span-insert: reference-end floor") { ref_span = true; }
    FMI_search fmi((ref().fa + ".meth").c_str()); fmi.load_index(false, 1);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    auto *opt = ba::gap_init_opt();
    auto *pe = ba::bwa_init_pe_opt();
    pe->exact_rescue_window = exact ? 1 : 0; pe->ref_span_insert = ref_span ? 1 : 0;
    ba::aln_meth_opt_t mo; ba::aln_meth_opt_finish(&mo); ba::bwase_initialize();
    const int len = 50, anchor = 1500, retained_pos = 2400, mate = anchor + len;
    ba::isize_info_t ii{};
    ii.avg = 100; ii.std = 10; ii.high = 200; ii.ap_prior = 1e-5;
    ba::bwa_seq_t *seqs[2]; ba::bwa_seqio_t *inputs[2];
    for (int j = 0; j < 2; ++j) {
        const auto read = j ? aln_test::revcomp(ref().c1.substr(mate, len))
                            : ref().c1.substr(anchor, 25) + ref().c1.substr(anchor + 26, 25);
        inputs[j] = ba::bwa_seq_open(write_fq(j ? "floor-anchor2.fq" : "floor-anchor1.fq", {read}).c_str());
        REQUIRE(inputs[j] != nullptr);
        int n = 0; seqs[j] = ba::bwa_read_seq(inputs[j], 1, &n, BWA_MODE_COMPREAD, 0);
        REQUIRE(n == 1);
    }
    ba::aln_meth_read_t result[2]; ba::aln_meth_read_t *r[2] = {result, result + 1};
    ba::aln_meth_occ_t a{}; a.rid = 0; a.hyp = 1; a.pos = anchor;
    a.alignment.rb = anchor; a.alignment.re = anchor + len + 1;
    a.alignment.cigar = {25u << 4, 1u << 4 | 2, 25u << 4};
    result[0].occ.push_back(a); result[0].main = 0; result[0].c1 = 1;
    ba::aln_meth_occ_t retained{}; retained.rid = 0; retained.hyp = 1; retained.strand = 1;
    retained.pos = retained_pos; retained.alignment.rb = retained_pos; retained.alignment.re = retained_pos + len;
    retained.alignment.cigar = {(uint32_t)len << 4};
    result[1].occ.push_back(retained); result[1].main = 0; result[1].flags = ba::ALN_METH_BIND_BEST;
    store_pair(r);
    ba::aln_meth_pe_stage1(opt, 1, seqs, r);
    uint64_t total[2] = {}, mapped[2] = {};
    ba::aln_meth_pe_stage2(&mr, &mo, opt, pe, &ii, 1, seqs, r, total, mapped);
    REQUIRE(result[1].hits.size() == 1);
    CHECK(seqs[1]->pos == (uint64_t)(ref_span ? retained_pos : mate));
    CHECK(result[1].hits[0].pos == seqs[1]->pos);
    CHECK(cigar_of(result[1], result[1].hits[0]) == std::vector<uint32_t>{(uint32_t)len << 4});
    CHECK((int)seqs[1]->type == (ref_span ? BWA_TYPE_REPEAT : BWA_TYPE_MATESW));
    CHECK(seqs[0]->pos == (uint64_t)anchor); // the anchor stays where it was
    for (int j = 0; j < 2; ++j) {
        ba::bwa_free_read_seq(1, seqs[j]); CHECK(ba::bwa_seq_close(inputs[j]) == 0);
    }
    free(pe); free(opt); ba::aln_meth_ref_free(&mr);
}

// ACGT bases as the complemented 2-bit codes a search job holds (A 3, C 2, G 1, T 0)
static std::vector<ubyte_t> complemented_codes(const std::string &bases)
{
    std::vector<ubyte_t> seq(bases.size());
    for (size_t b = 0; b < bases.size(); ++b) {
        const char c = bases[b];
        seq[b] = (ubyte_t)(3 - (c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3));
    }
    return seq;
}

TEST_CASE("aln_meth: the search tries the no-hit proof only under the stock cuts, without a positive -e, from -n 3")
{
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"aln_meth_prove_gate"}; // the read's FASTQ, removed when the case ends
    const std::string fq = write_fq_in(tmp.path(), "prove_gate.fq", {conv(ref().c1.substr(500,50),'C','T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n=0;ba::bwa_seq_t *reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);
    REQUIRE(n==1);REQUIRE(reads!=nullptr);
    const std::string prefix=ref().fa+".meth";
    FMI_search fmi(prefix.c_str());fmi.load_index(false,1);
    ba::bwt_t *bwt=ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::gap_opt_t *opt=ba::gap_init_opt();
    REQUIRE((opt->mode&BWA_MODE_GAPE)!=0);
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;group.bwt=bwt;group.ref=&mr;group.mo=&mo;group.opt=opt;
    group.n_slots=1;group.slot.resize(1);
    ba::gap_slot_core_t core={};group.cores=&core;
    auto &slot=group.slot[0];slot.grp=&group;slot.job=&core.job;
    ba::aln_meth_read_t result;
    auto prove=[&](int max_diff) { ba::aln_meth_slot_start(&slot,reads,&result,0,max_diff,0); return slot.prove; };
    CHECK(prove(ba::ALN_METH_PH_MIN_DIFF)==1);
    CHECK(slot.cut==1);
    CHECK(prove(ba::ALN_METH_PH_MIN_DIFF-1)==0);
    // without the stock cuts: -N, a negative penalty. The search reaches the proof only under the
    // cuts (see "the no-hit proof runs at the first score boundary above 0 under the cuts, ...").
    const int s_mm=opt->s_mm;
    for (int no_cut=0;no_cut<2;++no_cut) {
        CAPTURE(no_cut);
        if (no_cut==0) opt->mode|=BWA_MODE_NONSTOP;
        if (no_cut==1) opt->s_mm=-1;
        CHECK(prove(3)==0);
        CHECK(slot.cut==0);
        opt->mode&=~BWA_MODE_NONSTOP;opt->s_mm=s_mm;
    }
    // --known-snvs with an SNV: the main search takes the cuts for a read that fits an ALT window,
    // and with them the proof; the ALT-window search (a candidate generator) takes the cuts but
    // never the proof
    ba::ks_sites_t sites;
    sites.by_contig.assign(mr.bns->n_seqs,{});
    sites.by_contig[0]={{520,0,1}};
    sites.n_sites=1;
    mr.known_snvs=&sites;
    CHECK(prove(3)==1);
    CHECK(slot.cut==1);
    mr.known_snvs=nullptr;mr.ks_window=1;
    CHECK(prove(3)==0);
    CHECK(slot.cut==1);
    CHECK(slot.gen==1);
    mr.ks_window=0;
    // a positive -e: gap extensions are not differences
    opt->mode&=~BWA_MODE_GAPE;
    CHECK(prove(3)==0);
    opt->mode|=BWA_MODE_GAPE;
    // the unit-test switch
    ba::aln_meth_prove_enable=0;
    const int off=prove(3);
    ba::aln_meth_prove_enable=1;
    CHECK(off==0);
    CHECK(prove(3)==1);
    ba::aln_meth_slot_finish(&slot);
    ba::bwa_free_read_seq(n,reads);ba::bwa_seq_close(input);
    ba::aln_meth_ref_free(&mr);ba::bwt_destroy(bwt);free(opt);
}

TEST_CASE("aln_meth: the search tries the no-hit proof only at 1 to 2 spare differences, or 1 below -n 5")
{
    // aln_meth_prove_nohit's gate on the root's spare differences (max_diff less width[len - 1].bid):
    // tried at 1 to ALN_METH_PH_SPARE from ALN_METH_PH_LONG_DIFF up, at 1 to ALN_METH_PH_SPARE_SHORT
    // below it. A tried proof always sets ph.why; one not tried leaves it as it was. The read is
    // random bases, so the proof completes when tried; the root bound is set by hand.
    namespace ba = bwa_aln;
    static_assert(ba::ALN_METH_PH_LONG_DIFF == 5 && ba::ALN_METH_PH_SPARE == 2 && ba::ALN_METH_PH_SPARE_SHORT == 1,
                  "the cases below pin these values");
    bwa_tests::TempDir tmp{"aln_meth_prove_spare"}; // the read's FASTQ, removed when the case ends
    const std::string fq = write_fq_in(tmp.path(), "prove_spare.fq", {conv(ref().c1.substr(500,50),'C','T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n=0;ba::bwa_seq_t *reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);
    REQUIRE(n==1);REQUIRE(reads!=nullptr);
    const std::string prefix=ref().fa+".meth";
    FMI_search fmi(prefix.c_str());fmi.load_index(false,1);
    ba::bwt_t *bwt=ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::gap_opt_t *opt=ba::gap_init_opt();
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;group.bwt=bwt;group.ref=&mr;group.mo=&mo;group.opt=opt;
    group.n_slots=1;group.slot.resize(1);
    ba::gap_slot_core_t core={};group.cores=&core;
    auto &slot=group.slot[0];slot.grp=&group;slot.job=&core.job;
    ba::aln_meth_read_t result;
    uint32_t st=20261201;
    std::vector<ubyte_t> seq=complemented_codes(aln_test::lcg_dna(st,100));
    std::vector<ba::bwt_width_t> width(seq.size()+1);
    ba::gap_job_t job={};
    job.seq=seq.data();job.len=(int)seq.size();job.width=width.data();
    // whether the proof is tried for a read allowed max_diff with `spare` differences to spare
    auto tried=[&](int max_diff,int spare) {
        ba::aln_meth_slot_start(&slot,reads,&result,0,max_diff,0);
        REQUIRE(slot.intervals.size()==0);
        job.max_diff=max_diff;
        width[job.len-1].bid=max_diff-spare;
        slot.ph.why=ba::ALN_METH_PH_NONE;
        const int proven=ba::aln_meth_prove_nohit(&slot,&job);
        const bool t=slot.ph.why!=ba::ALN_METH_PH_NONE;
        if (t) CHECK(proven==1); // random bases: no hit
        else CHECK(proven==0);
        return t;
    };
    for (int max_diff : {3, 4}) {
        CAPTURE(max_diff);
        CHECK(!tried(max_diff,-1));
        CHECK(!tried(max_diff,0));
        CHECK(tried(max_diff,1));
        CHECK(!tried(max_diff,2));
    }
    for (int max_diff : {5, 6, 9}) {
        CAPTURE(max_diff);
        CHECK(!tried(max_diff,-1));
        CHECK(!tried(max_diff,0));
        CHECK(tried(max_diff,1));
        CHECK(tried(max_diff,2));
        CHECK(!tried(max_diff,3));
    }
    // an empty read is not tried (and its width is not read)
    job.len=0;
    ba::aln_meth_slot_start(&slot,reads,&result,0,5,0);
    slot.ph.why=ba::ALN_METH_PH_NONE;
    CHECK(ba::aln_meth_prove_nohit(&slot,&job)==0);
    CHECK(slot.ph.why==ba::ALN_METH_PH_NONE);
    ba::aln_meth_slot_finish(&slot);
    ba::bwa_free_read_seq(n,reads);ba::bwa_seq_close(input);
    ba::aln_meth_ref_free(&mr);ba::bwt_destroy(bwt);free(opt);
}

TEST_CASE("aln_meth: the no-hit proof runs at the first score boundary above 0 under the cuts, and a proven read stops as PROVEN")
{
    // The proof's call site: aln_meth_needs_flush's once-per-stratum branch calls aln_meth_boundary
    // for a read with no row while prove is set, and the boundary tries the proof at the first score
    // above 0. A proven read asks for a flush with stop ALN_METH_STOP_PROVEN; the parked flush
    // resolves nothing for it (no n_flushes, flushed stays 0) and aln_meth_resume ends the search,
    // clearing the stop. The read is random bases (no hit); the root bound is set by hand. A second
    // slot, parked in the same flush with one pending row, is flushed as usual.
    namespace ba = bwa_aln;
    bwa_tests::TempDir tmp{"aln_meth_prove_boundary"}; // the read's FASTQ, removed when the case ends
    const std::string fq = write_fq_in(tmp.path(), "prove_boundary.fq", {conv(ref().c1.substr(500,50),'C','T')});
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n=0;ba::bwa_seq_t *reads=ba::bwa_read_seq(input,1,&n,BWA_MODE_COMPREAD,0);
    REQUIRE(n==1);REQUIRE(reads!=nullptr);
    const std::string prefix=ref().fa+".meth";
    FMI_search fmi(prefix.c_str());fmi.load_index(false,1);
    ba::bwt_t *bwt=ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr,ref().fa.c_str(),fmi.idx->bns,1)==0);
    ba::gap_opt_t *opt=ba::gap_init_opt();
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_group_t group;group.bwt=bwt;group.ref=&mr;group.mo=&mo;group.opt=opt;
    group.n_slots=2;group.slot.resize(2);
    ba::gap_slot_core_t cores[2]={};group.cores=cores;
    ba::gap_slot_core_t &core=cores[0];
    auto &slot=group.slot[0];slot.grp=&group;slot.job=&core.job;
    auto &other=group.slot[1];other.grp=&group;other.job=&cores[1].job;
    ba::aln_meth_read_t result,other_result;
    uint32_t st=20261201;
    std::vector<ubyte_t> seq=complemented_codes(aln_test::lcg_dna(st,100));
    std::vector<ba::bwt_width_t> width(seq.size()+1);
    ba::gap_job_t &job=core.job;
    job.seq=seq.data();job.len=(int)seq.size();job.width=width.data();
    // a read allowed 5 differences with `spare` to spare at the root
    auto start=[&](int spare) {
        ba::aln_meth_slot_start(&slot,reads,&result,0,5,0);
        job.max_diff=5;
        width[job.len-1].bid=5-spare;
        slot.ph.why=ba::ALN_METH_PH_NONE;
    };
    for (int keep_strata : {0, 1}) { // a certificate read, and an ordinary one
        CAPTURE(keep_strata);
        group.keep_strata=keep_strata;
        start(1);
        REQUIRE(slot.cut==1);
        REQUIRE(slot.cert==!keep_strata);
        REQUIRE(slot.prove==1);
        // the exact stratum: not tried yet
        CHECK(ba::aln_meth_needs_flush(&slot,0)==0);
        CHECK(slot.prove==1);
        CHECK(slot.ph.why==ba::ALN_METH_PH_NONE);
        // the first boundary above 0: proven, the search asks to stop through a flush
        CHECK(ba::aln_meth_needs_flush(&slot,1)==1);
        CHECK(slot.prove==0);
        CHECK(slot.ph.why==ba::ALN_METH_PH_PROVEN);
        CHECK(slot.stop==ba::ALN_METH_STOP_PROVEN);
        // the parked flush resolves nothing for it and unparks it; the slot after it, parked with
        // one pending row, is still flushed
        ba::aln_meth_slot_start(&other,reads,&other_result,0,5,0);
        ba::gap_entry_t row{};
        ba::aln_meth_hit(&other,&row,bwt->seq_len/2,bwt->seq_len/2);
        REQUIRE(other.pend.size()==1);
        core.state=cores[1].state=ba::GAP_SLOT_PARKED;group.n_parked=2;
        ba::aln_meth_flush_parked(&group);
        CHECK(core.state==ba::GAP_SLOT_SEARCH);
        CHECK(group.n_parked==0);
        CHECK(result.n_flushes==0);
        CHECK(slot.flushed==0);
        CHECK(result.n_lookups==0);
        CHECK(result.flags==0);
        CHECK(cores[1].state==ba::GAP_SLOT_SEARCH);
        CHECK(other_result.n_flushes==1);
        CHECK(other.pend.empty());
        ba::aln_meth_slot_finish(&other);
        // the search ends there, with stop 0, as one that runs out of entries with no hit
        ba::gap_entry_t e{};
        CHECK(ba::aln_meth_resume(&slot,&job,&e)==1);
        CHECK(slot.stop==0);
        CHECK(slot.intervals.size()==0);
        CHECK(result.occ.empty());
        ba::aln_meth_slot_finish(&slot);
        CHECK(result.flags==0);
    }
    group.keep_strata=0;
    // outside the spare gate: the boundary clears prove without trying, and the search goes on
    start(3);
    CHECK(ba::aln_meth_needs_flush(&slot,0)==0);
    CHECK(ba::aln_meth_needs_flush(&slot,1)==0);
    CHECK(slot.prove==0);
    CHECK(slot.ph.why==ba::ALN_METH_PH_NONE);
    CHECK(slot.stop==0);
    ba::aln_meth_slot_finish(&slot);
    // without the stock cuts (-N, a negative penalty), and in the --known-snvs ALT-window search
    // (a candidate generator, which takes the cuts), the proof is never tried, whatever the read's
    // spare differences
    const int s_mm=opt->s_mm;
    for (int no_cut=0;no_cut<3;++no_cut) {
        CAPTURE(no_cut);
        if (no_cut==0) opt->mode|=BWA_MODE_NONSTOP;
        if (no_cut==1) opt->s_mm=-1;
        if (no_cut==2) mr.ks_window=1;
        start(1);
        REQUIRE(slot.cut==(no_cut==2));
        CHECK(slot.prove==0);
        for (int score : {0, 1, 2, 3}) {
            CAPTURE(score);
            ba::aln_meth_needs_flush(&slot,score);
            CHECK(slot.ph.why==ba::ALN_METH_PH_NONE);
            CHECK(slot.stop==0);
        }
        opt->mode&=~BWA_MODE_NONSTOP;opt->s_mm=s_mm;mr.ks_window=0;
    }
    ba::aln_meth_slot_finish(&slot);
    ba::bwa_free_read_seq(n,reads);ba::bwa_seq_close(input);
    ba::aln_meth_ref_free(&mr);ba::bwt_destroy(bwt);free(opt);
}

TEST_CASE("aln_meth: a no-hit end proven complete before the -m bound is placed by mate rescue, within the spare gate")
{
    // Two kinds of target pair, read 2 being its fragment's last 100 bases with seven substitutions
    // and no alignment within -n 6. Near targets: two runs of substitutions (four and three, two
    // bases apart), which leave 2 differences to spare at the root; far targets: one run of seven,
    // which leaves 3 or 4. Either way the search has differences to spare and runs long: at -m 400
    // it stops incomplete, and sampe does not rescue an incomplete end. The proof is tried on the
    // near targets only (2 spare at -n 6 is inside the gate, 3 is not): it ends their search
    // first, with no hit and complete, so mate rescue places them at their fragments, exactly as the
    // search without the proof does under the default -m. A far target's search still stops at -m
    // 400, and its end is left incomplete and unrescued, as without the proof. Two thirds of the
    // background pairs have an end with two or three substitutions: no exact hit, so the proof is
    // tried on some of them and must fail. The baselines run with the proof off
    // (aln_meth_prove_enable = 0).
    auto substitute = [](char b) { return b == 'A' ? 'C' : b == 'C' ? 'G' : b == 'G' ? 'T' : 'G'; }; // never C to T
    bwa_tests::TempDir tmp{"aln_meth_nohit_proof"};
    const std::string dir = tmp.path(), fa = tmp.unique_file();
    uint32_t st = 20261130;
    const std::string g = aln_test::lcg_dna(st, 6000);
    REQUIRE(aln_test::write_test_fasta(fa, {{"c1", g}}));
    std::vector<std::string> index_args = {"index", "--meth", fa};
    std::vector<char *> argv;
    for (auto &arg : index_args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    optind = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    optreset = 1;
#endif
    REQUIRE(bwa_index((int)index_args.size(), argv.data()) == 0);
    std::vector<std::string> r1, r2, names;
    for (int i = 0; i < 30; ++i) { // background pairs, inserts 300 to 318, for the insert size
        const std::string f = g.substr(100 + 180 * i, 300 + (i % 7) * 3);
        std::string e1 = f.substr(0, 100), e2 = f.substr(f.size() - 100);
        if (i % 3 == 1) for (int k : {20, 60}) e1[k] = substitute(e1[k]);
        if (i % 3 == 2) for (int k : {15, 50, 85}) e2[k] = substitute(e2[k]);
        r1.push_back(conv(e1, 'C', 'T'));
        r2.push_back(conv(aln_test::revcomp(e2), 'G', 'A'));
        names.push_back("b" + std::to_string(i));
    }
    const size_t n_b = names.size();
    // {fragment start, first substitution of the first run, of the second run (-1: one run of seven)}
    const int targets[][3] = {{4000, 10, 50}, {200, 10, 50}, {2700, 10, 50}, {3037, 20, 60}, {1537, 20, 60},
                              {2037, 20, 60}, {4437, 20, 60}, {537, 20, 60},
                              {3000, 75, -1}, {1500, 50, -1}, {2000, 40, -1}, {4400, 20, -1}, {500, 10, -1},
                              {2500, 60, -1}, {3500, 30, -1}, {1000, 5, -1}};
    const size_t n_t = sizeof(targets) / sizeof(targets[0]);
    auto near = [&](size_t t) { return targets[t][2] >= 0; };
    for (const auto &t : targets) {
        const std::string f = g.substr(t[0], 300);
        std::string end = f.substr(200);
        std::vector<int> at;
        if (t[2] < 0) for (int k = 0; k < 7; ++k) at.push_back(t[1] + 2 * k);
        else at = {t[1], t[1] + 2, t[1] + 4, t[1] + 6, t[2], t[2] + 2, t[2] + 4};
        for (int k : at) end[k] = substitute(end[k]); // never C to T: that is a conversion, not a difference
        r1.push_back(conv(f.substr(0, 100), 'C', 'T'));
        r2.push_back(conv(aln_test::revcomp(end), 'G', 'A'));
        names.push_back(std::string(t[2] < 0 ? "f" : "n") + std::to_string(t[0]));
    }
    auto fq = [&](const std::string &file, const std::vector<std::string> &reads) {
        const std::string path = dir + "/" + file;
        std::ofstream out(path);
        for (size_t i = 0; i < reads.size(); ++i)
            out << '@' << names[i] << '\n' << reads[i] << "\n+\n" << std::string(reads[i].size(), 'I') << '\n';
        return path;
    };
    const std::string fq1 = fq("nohit1.fq", r1), fq2 = fq("nohit2.fq", r2);
    // read 2's "; N incomplete;" from the -v 4 report
    auto incomplete2 = [](const std::string &log) {
        const size_t at = log.find("--meth read 2:");
        REQUIRE(at != std::string::npos);
        const size_t semi = log.find(" incomplete;", at);
        REQUIRE(semi != std::string::npos);
        const size_t num = log.rfind("; ", semi);
        REQUIRE(num != std::string::npos);
        return atoi(log.c_str() + num + 2);
    };
    const int verbose = bwa_verbose;
    auto run = [&](std::vector<std::string> extra, bool prove, std::string *log) {
        std::vector<std::string> args = {"--meth", "-n", "6", "-v", "4"};
        args.insert(args.end(), extra.begin(), extra.end());
        std::vector<Rec> v;
        {
            struct restore_t { ~restore_t() { bwa_aln::aln_meth_prove_enable = 1; } } restore;
            bwa_aln::aln_meth_prove_enable = prove;
            bwa_tests::StderrCapture capture;
            v = run_aln(args, {fq1, fq2}, fa, dir);
            *log = capture.text();
        }
        bwa_verbose = verbose;
        return v;
    };
    std::string full_log, bound_log, off_log, off_bound_log;
    const auto full = run({}, true, &full_log);
    const auto bound = run({"-m", "400"}, true, &bound_log);
    const auto off = run({}, false, &off_log);
    const auto off_bound = run({"-m", "400"}, false, &off_bound_log);
    REQUIRE(off.size() == 2 * names.size());
    REQUIRE(full.size() == off.size());
    REQUIRE(bound.size() == off.size());
    REQUIRE(off_bound.size() == off.size());
    // every run emits each input pair in order, read 1 then read 2: its name and mate bit, checked
    // against the input rather than another run
    auto identity = [&](const std::vector<Rec> &v) {
        REQUIRE(v.size() == 2 * names.size());
        for (size_t i = 0; i < v.size(); ++i) {
            CAPTURE(i);
            CHECK(v[i].name == names[i / 2]);
            CHECK((v[i].flag & 0xc1) == (i % 2 ? 0x81 : 0x41));
        }
    };
    identity(full);
    identity(bound);
    identity(off);
    identity(off_bound);
    // the proof changes nothing where -m does not bind
    CHECK(incomplete2(off_log) == 0);
    for (size_t i = 0; i < off.size(); ++i) {
        CAPTURE(i);
        CHECK(full[i].raw_fields == off[i].raw_fields);
    }
    // the background pairs are placed (their ends with substitutions included)
    for (size_t i = 0; i < 2 * n_b; ++i) {
        CAPTURE(i);
        CHECK((off[i].flag & 0x4) == 0);
    }
    // at -m 400, a near target pair is the search's without the proof at the default -m, byte for
    // byte; every other record is the search's without the proof at -m 400
    for (size_t i = 0; i < off.size(); ++i) {
        CAPTURE(i);
        const bool n_pair = i >= 2 * n_b && near((i - 2 * n_b) / 2);
        CHECK(bound[i].raw_fields == (n_pair ? off : off_bound)[i].raw_fields);
    }
    int far_unplaced = 0;
    for (size_t t = 0; t < n_t; ++t) {
        const size_t e = 2 * (n_b + t) + 1; // the target's read 2
        CAPTURE(names[e / 2]);
        REQUIRE(bound[e].name == names[e / 2]);
        REQUIRE(off_bound[e].name == names[e / 2]);
        if (!near(t)) { far_unplaced += (bound[e].flag & 0x4) != 0; continue; }
        // without the proof the bound binds: the end is incomplete and not rescued
        CHECK((off_bound[e].flag & 0x4) != 0);
        // placed by mate rescue within its own fragment's end (the local alignment may clip the
        // substitutions near one end)
        CHECK((bound[e].flag & 0x4) == 0);
        CHECK(bound[e].rname == "c1");
        CHECK(tag_value(bound[e], "XT:A") == "M");
        int span = 0;
        for (size_t c = 0, k = 0; c < bound[e].cigar.size(); ++c) {
            const char op = bound[e].cigar[c];
            if (op >= '0' && op <= '9') { k = k * 10 + (size_t)(op - '0'); continue; }
            if (op == 'M' || op == 'D') span += (int)k;
            k = 0;
        }
        CHECK(span >= 50);
        CHECK(bound[e].pos >= targets[t][0] + 201);
        CHECK(bound[e].pos + span - 1 <= targets[t][0] + 300);
    }
    // the far targets the bound leaves unplaced are its only incomplete ends with the proof; without
    // it the near targets are incomplete too
    CHECK(far_unplaced >= 4);
    CHECK(incomplete2(bound_log) == far_unplaced);
    int n_near = 0;
    for (size_t t = 0; t < n_t; ++t) n_near += near(t);
    CHECK(incomplete2(off_bound_log) == far_unplaced + n_near);
    // -N takes no stock cuts, so the proof is not tried: at -m 400 the near targets stay incomplete
    // and unplaced, and every record is the search's without the proof
    std::string nonstop_log, nonstop_off_log;
    const auto nonstop = run({"-N", "-m", "400"}, true, &nonstop_log);
    const auto nonstop_off = run({"-N", "-m", "400"}, false, &nonstop_off_log);
    REQUIRE(nonstop.size() == off.size());
    REQUIRE(nonstop_off.size() == off.size());
    identity(nonstop);
    identity(nonstop_off);
    for (size_t t = 0; t < n_t; ++t) {
        const size_t e = 2 * (n_b + t) + 1;
        CAPTURE(names[e / 2]);
        if (near(t)) CHECK((nonstop_off[e].flag & 0x4) != 0);
    }
    CHECK(incomplete2(nonstop_off_log) >= n_near);
    CHECK(incomplete2(nonstop_log) == incomplete2(nonstop_off_log));
    for (size_t i = 0; i < off.size(); ++i) {
        CAPTURE(i);
        CHECK(nonstop[i].raw_fields == nonstop_off[i].raw_fields);
    }
}

TEST_CASE("aln_meth: a path's seed gap differences are the same from its gap events and from its layout")
{
    namespace ba = bwa_aln;
    uint32_t st = 4242;
    auto next = [&](int n) { st = st * 1103515245u + 12345u; return (int)((st >> 8) % (uint32_t)n); };
    int checked = 0;
    for (int trial = 0; trial < 2000; ++trial) {
        const int len = 20 + next(140), n_gapo = 1 + next(ba::ALN_METH_MAX_GAPS);
        uint32_t gap[ba::ALN_METH_MAX_GAPS];
        for (int g = 0; g < n_gapo; ++g) {
            const int del = next(2), gl = 1 + next(4);
            // an insertion's S index i covers S bases [i - gl + 1, i]; a deletion follows S base i
            const int i = del ? next(len - 1) : gl - 1 + next(len - gl + 1);
            gap[g] = ALN_METH_GAP(i, gl, del);
        }
        const int seed_off = next(len);
        for (int strand = 0; strand < 2; ++strand)
            for (int gape = 0; gape < 2; ++gape) {
                CAPTURE(trial); CAPTURE(strand); CAPTURE(gape);
                CHECK(ba::aln_meth_layout_seed_diffs(gap, n_gapo, len, strand, seed_off, gape) ==
                      ba::aln_meth_seed_gap_diffs(gap, n_gapo, seed_off, gape));
                ++checked;
            }
    }
    CHECK(checked == 8000);
    // Hand-counted cases at the seed boundary (seed_off 10: an S index above 10 is in the seed), from
    // the rule itself: a gap's open counts at its first S index i; a deletion's extensions step at i
    // too, and an insertion's at i - 1, i - 2, ...; extensions count only when gap extensions are
    // differences (gape). Both helpers must give these counts, not only agree with each other.
    struct hand_t { const char *name; std::vector<uint32_t> gap; int gape, want; };
    for (const hand_t &h : {hand_t{"insertion of 3 at 12: open and one extension in the seed", {ALN_METH_GAP(12, 3, 0)}, 1, 2},
                            hand_t{"insertion of 3 at 11: open only", {ALN_METH_GAP(11, 3, 0)}, 1, 1},
                            hand_t{"insertion of 2 at 10: on the boundary, none", {ALN_METH_GAP(10, 2, 0)}, 1, 0},
                            hand_t{"deletion of 3 at 11: open and two extensions", {ALN_METH_GAP(11, 3, 1)}, 1, 3},
                            hand_t{"deletion of 3 at 10: on the boundary, none", {ALN_METH_GAP(10, 3, 1)}, 1, 0},
                            hand_t{"insertion of 3 at 12, no gape: open only", {ALN_METH_GAP(12, 3, 0)}, 0, 1},
                            hand_t{"deletion of 3 at 11, no gape: open only", {ALN_METH_GAP(11, 3, 1)}, 0, 1},
                            hand_t{"insertion of 2 at 15 and deletion of 2 at 5", {ALN_METH_GAP(15, 2, 0), ALN_METH_GAP(5, 2, 1)}, 1, 2}}) {
        const std::string name = h.name;
        CAPTURE(name);
        const int n_gapo = (int)h.gap.size();
        CHECK(ba::aln_meth_seed_gap_diffs(h.gap.data(), n_gapo, 10, h.gape) == h.want);
        for (int strand = 0; strand < 2; ++strand) {
            CAPTURE(strand);
            CHECK(ba::aln_meth_layout_seed_diffs(h.gap.data(), n_gapo, 40, strand, 10, h.gape) == h.want);
        }
    }
}

TEST_CASE("aln_meth: -R counts only the best rows the finish retains, within the ceiling it applies")
{
    namespace ba = bwa_aln;
    auto *opt = ba::gap_init_opt(); // M 3, O 11, E 4, -R 30, gap extensions count as differences
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_ref_t mr;
    ba::aln_meth_group_t group;
    group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::gap_job_t job = ba::gap_job_t();
    job.opt = *opt;
    ba::aln_meth_slot_t slot;
    slot.grp = &group; slot.job = &job;
    ba::aln_meth_read_t result;
    slot.res = &result;
    // At cost 15: a two-base gap (11 + 4, two differences) and five mismatches (5 x 3, five
    // differences). The ceiling is 3, so the finish retains only the gap rows at the best.
    auto run = [&](int n_gap_rows, int n_mm_rows) {
        result = ba::aln_meth_read_t();
        job.max_diff = 5; job.score_cut = ba::GAP_SCORE_LIMIT - 1;
        slot.gen = 0; slot.cut = 1; slot.cert = 0; slot.r_stop = 0; slot.ceil_applied = INT_MAX;
        slot.best = 15; // the ceiling comes from the stored rows: the gap rows, so 3
        for (int k = 0; k < n_gap_rows + n_mm_rows; ++k) {
            ba::aln_meth_occ_t o{};
            o.rid = 0; o.hyp = 1; o.strand = 0; o.cost = 15; o.pos = 1000 * k;
            o.alignment.rb = o.pos;
            if (k < n_gap_rows) {
                o.n_gapo = 1; o.n_gape = 1; o.n_del = 2;
                o.alignment.re = o.alignment.rb + 52;
                o.alignment.raw_cigar = {25u << 4, (2u << 4) | 2u, 25u << 4};
            } else {
                o.n_mm = 5;
                o.alignment.re = o.alignment.rb + 50;
                o.alignment.raw_cigar = {50u << 4};
            }
            o.alignment.cigar = o.alignment.raw_cigar;
            result.occ.push_back(o);
        }
        // store_row deduplicates by this key before any rows reach the boundary.
        std::set<std::tuple<int, int, int, int64_t>> loci;
        for (const auto &o : result.occ)
            REQUIRE(loci.emplace(o.rid, o.hyp, o.strand, o.alignment.rb).second);
        return ba::aln_meth_boundary(&slot, 16);
    };
    // 1 retained locus and 31 over the ceiling: not more than -R, so no stop
    CHECK(run(1, 31) == 0);
    CHECK(slot.r_stop == 0);
    CHECK(job.max_diff == 3);
    // 31 retained loci: stock's -R stop
    CHECK(run(31, 0) == 1);
    CHECK(slot.r_stop == 1);
    free(opt);
}

TEST_SUITE_END;

TEST_CASE("aln_meth: startup releases the queued root when preloaded alleles exhaust CIGAR storage"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba = bwa_aln;
    // The reference has three Cs, all converted in the read; the three A->G alleles each add
    // one strict mismatch. Every evaluation owns two 50M operations (8 bytes), even when its
    // locus loses to the reference. No index, file I/O or search step is needed for startup.
    std::vector<uint8_t> bases(96, 0), pac(33, 0);
    bases[26] = bases[36] = bases[46] = 1;
    for (size_t i = 0; i < bases.size(); ++i)
        pac[i >> 2] |= bases[i] << ((3 - (i & 3)) * 2);
    bntann1_t ann = {};
    ann.len = 96;
    bntseq_t bns = {};
    bns.anns = &ann; bns.n_seqs = 1; bns.l_pac = 96;
    ba::ks_sites_t sites;
    sites.by_contig = {{{21, 0, 2}, {31, 0, 2}, {41, 0, 2}}};
    sites.n_sites = 3;
    ba::aln_meth_ref_t mr;
    mr.bns = &bns; mr.pac = pac.data(); mr.known_snvs = &sites;
    ba::aln_meth_opt_t mo;
    mo.m.meth_mode = 1; mo.m.meth_scoring = MEM_METH_SCORING_GENOMIC;
    mo.m.meth_mapq = MEM_METH_MAPQ_SCORING;
    ba::aln_meth_opt_finish(&mo);
    auto *opt = ba::gap_init_opt();
    opt->fnr = -1; opt->max_diff = 1; opt->seed_len = INT_MAX;
    // Startup only uses the BWT's length to queue the root; it never reads its Occ/SA data.
    ba::bwt_t bwt = {};
    bwt.seq_len = 384;
    ba::aln_meth_group_t group;
    group.bwt = &bwt; group.ref = &mr; group.mo = &mo; group.opt = opt;
    ba::gap_job_t job = {};
    ba::gap_pool_t pool;
    ba::gap_init_pool(&pool, 1);
    job.stack = ba::gap_init_cstack(1, opt->max_gapo, opt->max_gape, opt, &pool);
    std::vector<ba::bwt_width_t> width(51);
    std::vector<ubyte_t> seq(50), rseq(50), cseq(50);
    ba::bwa_seq_t read = {};
    read.len = 50; read.seq = seq.data(); read.rseq = rseq.data();
    ba::aln_meth_extra_t extra;
    extra.rows = {{0, 0, 1, 16, 66, {50u << 4}}};
    ba::aln_meth_read_t result;
    ba::aln_meth_slot_t slot;
    slot.grp = &group; slot.job = &job; slot.extra = &extra;
    const uint64_t cap = 64ULL << 20;
    struct startup_t {
        const char *name;
        uint64_t remaining, charged;
        int ambiguous, rescored, over_diff, capped, retained, done, entries;
    };
    const startup_t cases[] = {
        {"reference overflows without a placement", 7, 0, 0, 1, 0, 1, 0, 1, 0},
        {"first ALT overflows after retaining reference", 15, 8, 0, 2, 0, 1, 1, 1, 0},
        {"second ALT overflows after retaining reference", 23, 16, 0, 3, 0, 1, 1, 1, 0},
        {"all alleles fit exactly after capped reads", 32, 32, 0, 4, 0, 0, 1, 0, 1},
        {"too many Ns release the previous root", 32, 0, 1, 0, 4, 0, 0, 1, 0},
        {"normal startup after immediate completion", 32, 32, 0, 4, 0, 0, 1, 0, 1},
    };
    for (bool nonstop : {false, true}) {
        if (nonstop) opt->mode |= BWA_MODE_NONSTOP;
        else opt->mode &= ~BWA_MODE_NONSTOP;
        for (const auto &c : cases) {
            CAPTURE(nonstop); CAPTURE(c.name);
            for (int i = 0; i < 50; ++i) {
                const ubyte_t code = c.ambiguous ? 4 : bases[16 + i] == 1 ? 3 : 0;
                seq[49 - i] = code;
                rseq[49 - i] = code > 3 ? 4 : 3 - code;
            }
            ba::aln_meth_slot_start(&slot, &read, &result, 0, 1, 0);
            CHECK(slot.stop == 0);
            CHECK(slot.alignment_bytes == 0);
            CHECK(result.flags == 0);
            CHECK(slot.extras_done == 0);
            job.opt = *opt; job.len = 50; job.width = width.data(); job.seed_width = nullptr;
            for (int i = 0; i < 50; ++i) cseq[i] = slot.vseq[i] > 3 ? 4 : 3 - slot.vseq[i];
            job.seq = cseq.data();
            slot.alignment_bytes = cap - c.remaining;
            const int done = ba::aln_meth_job_start(&slot, &bwt);
            // These are the behavioral regression assertions: old startup returns stale done=0
            // and leaves its root/chunk live after scoring has set STOP_CIGAR.
            CHECK(done == c.done);
            CHECK(job.stack->n_entries == c.entries);
            CHECK(pool.n_free == (c.entries ? 0 : 1));
            CHECK(pool.n_alloc == 1);
            CHECK(slot.extras_done == 1);
            CHECK(result.n_rescored == c.rescored);
            CHECK(result.n_over_diff == c.over_diff);
            CHECK(result.n_over_seed == 0);
            CHECK(result.n_lookups == 0);
            CHECK(result.n_unrepresentable == 0);
            CHECK(result.flags == (c.capped ? ba::ALN_METH_BIND_CIGAR : 0));
            CHECK(slot.stop == (c.capped ? ba::ALN_METH_STOP_CIGAR : 0));
            CHECK(slot.alignment_bytes == cap - c.remaining + c.charged);
            CHECK(result.occ.size() == (c.retained ? 1u : 0u));
            if (c.retained) {
                REQUIRE(result.occ.size() == 1);
                const auto &o = result.occ[0];
                CHECK(o.alignment.rb == 16); CHECK(o.alignment.re == 66);
                CHECK(o.alignment.raw_cigar == std::vector<uint32_t>{50u << 4});
                CHECK(o.alignment.cigar == std::vector<uint32_t>{50u << 4});
                CHECK(o.ks_site == -1); CHECK(o.n_ins == 0); CHECK(o.n_del == 0);
            }
            ba::aln_meth_slot_finish(&slot);
            CHECK(result.n_rescored == c.rescored); // finish must not score the extras again
            CHECK(result.flags == (c.capped ? ba::ALN_METH_BIND_CIGAR : 0));
            CHECK(slot.stop == (c.capped ? ba::ALN_METH_STOP_CIGAR : 0));
            CHECK(result.main == (c.retained ? 0 : -1));
            CHECK(result.hits.size() == (c.retained ? 1u : 0u));
            CHECK(result.c1 == c.retained); CHECK(result.c2 == 0);
            if (c.retained) {
                REQUIRE(result.hits.size() == 1);
                const auto &h = result.hits[0];
                CHECK(std::make_tuple(h.pos, h.span, h.cost, h.rid, h.strand, h.hyp, h.alt) ==
                      std::make_tuple(16, 50, 0, 0, 0, 1, 0));
                CHECK(std::make_tuple(h.n_mm, h.n_gapo, h.n_gape, h.n_conv, h.n_mirror) ==
                      std::make_tuple(0, 0, 0, 3, 0));
                CHECK(h.n_cig == 1);
                CHECK(cigar_of(result, h) == std::vector<uint32_t>{50u << 4});
                CHECK(result.cig.empty());
            }
        }
    }
    ba::gap_destroy_cstack(job.stack);
    CHECK(pool.n_alloc == pool.n_free);
    CHECK(pool.n_free == 1);
    ba::gap_destroy_pool(&pool); // checked cleanup rejects any chunk still owned by a stack
    CHECK(pool.n_alloc == 0);
    free(opt);
}

TEST_CASE("aln_meth: known alleles stop at the CIGAR cap and the next read resets"
          * doctest::test_suite("unit/aln_meth"))
{
    namespace ba = bwa_aln;
    const std::string fq = write_fq("cigar-cap.fq", std::vector<std::string>(2, conv(ref().c1.substr(500, 50), 'C', 'T')));
    ba::bwa_seqio_t *input = ba::bwa_seq_open(fq.c_str());
    REQUIRE(input != nullptr);
    int n = 0;
    ba::bwa_seq_t *reads = ba::bwa_read_seq(input, 2, &n, BWA_MODE_COMPREAD, 0);
    REQUIRE(reads != nullptr);
    REQUIRE(n == 2);
    const std::string prefix = ref().fa + ".meth";
    FMI_search fmi(prefix.c_str());
    fmi.load_index(false, 1);
    ba::bwt_t *bwt = ba::bwt_from_fmi(&fmi);
    ba::aln_meth_ref_t mr;
    REQUIRE(ba::aln_meth_ref_load(&mr, ref().fa.c_str(), fmi.idx->bns, 1) == 0);
    ba::aln_meth_opt_t mo;
    ba::aln_meth_opt_finish(&mo);
    ba::gap_opt_t *opt = ba::gap_init_opt();
    ba::aln_meth_group_t group;
    group.bwt = bwt; group.ref = &mr; group.mo = &mo; group.opt = opt;
    group.n_slots = 1; group.slot.resize(1);
    ba::gap_slot_core_t core = {};
    group.cores = &core;
    auto &slot = group.slot[0];
    slot.grp = &group; slot.job = &core.job;
    ba::aln_meth_read_t results[2];
    ba::aln_meth_slot_start(&slot, reads, results, 0, 3, 1);
    slot.cert = 0; // the lookup-budget flush: a repeat certificate would end this read's row work
    bwtint_t row = (bwtint_t)-1;
    for (bwtint_t k = 0; k <= bwt->seq_len; ++k) {
        int strand = 0;
        const auto pos = ba::bwa_pos_from_sa(mr.conv_bns, ba::bwt_sa(bwt, k), 50, &strand);
        if (pos != (bwtint_t)-1 && strand == 0 && bns_pos2rid(mr.conv_bns, pos) == 1 &&
            pos == (bwtint_t)(mr.conv_bns->anns[1].offset + 500)) { row = k; break; }
    }
    REQUIRE(row < bwt->seq_len);

    ba::gap_entry_t exact = {};
    auto flush = [&]() {
        ba::aln_meth_hit(&slot, &exact, row, row);
        core.state = ba::GAP_SLOT_PARKED;
        ba::aln_meth_flush_parked(&group);
    };
    flush();
    REQUIRE(results[0].occ.size() == 1);
    const auto before = results[0].occ[0];
    ba::ks_sites_t sites;
    sites.by_contig.assign(mr.bns->n_seqs, {});
    for (int p=505; p<545 && sites.n_sites<3; ++p) {
        if (ref().c1[p]!='A') continue;
        sites.by_contig[0].push_back({p,0,2});
        ++sites.n_sites;
    }
    REQUIRE(sites.n_sites == 3);
    mr.known_snvs = &sites;
    uint64_t remaining = 7;
    int expected = 1;
    SUBCASE("reference evaluation binds") { remaining = 7; expected = 1; }
    SUBCASE("first ALT evaluation binds") { remaining = 15; expected = 2; }
    SUBCASE("second ALT evaluation binds") { remaining = 23; expected = 3; }
    slot.alignment_bytes = (64ULL << 20) - remaining;
    slot.windows.clear(); slot.intervals.clear(); // re-evaluate the same locus with the seeded counter
    const auto rescored = results[0].n_rescored;
    flush();
    CHECK(results[0].n_rescored - rescored == expected);
    CHECK(results[0].flags == ba::ALN_METH_BIND_CIGAR);
    CHECK(slot.stop == 1);
    CHECK(slot.alignment_bytes == (64ULL << 20) - remaining + 8 * (expected - 1));
    CHECK(slot.pend.empty());
    REQUIRE(results[0].occ.size() == 1);
    const auto &after = results[0].occ[0];
    CHECK(std::make_tuple(after.pos, after.rid, after.hyp, after.strand, after.cost, after.ks_site,
                          after.alt, after.n_mm, after.n_gapo, after.n_gape, after.n_conv, after.n_ins, after.n_del,
                          after.alignment.rb, after.alignment.re, after.alignment.reward, after.alignment.band) ==
          std::make_tuple(before.pos, before.rid, before.hyp, before.strand, before.cost, before.ks_site,
                          before.alt, before.n_mm, before.n_gapo, before.n_gape, before.n_conv, before.n_ins, before.n_del,
                          before.alignment.rb, before.alignment.re, before.alignment.reward, before.alignment.band));
    CHECK(after.alignment.raw_cigar == before.alignment.raw_cigar);
    CHECK(after.alignment.cigar == before.alignment.cigar);
    ba::aln_meth_slot_finish(&slot);
    REQUIRE(results[0].main >= 0);
    CHECK(results[0].hits[results[0].main].pos == 500);
    ba::aln_meth_slot_start(&slot, reads+1, results+1, 1, 3, 1);
    CHECK(slot.stop == 0);
    CHECK(slot.alignment_bytes == 0);
    flush();
    CHECK(results[1].n_rescored == 4);
    CHECK(results[1].flags == 0);
    ba::aln_meth_slot_finish(&slot);
    REQUIRE(results[1].main >= 0);
    CHECK(results[1].hits[results[1].main].pos == 500);
    ba::aln_meth_ref_free(&mr);
    ba::bwt_destroy(bwt);
    free(opt);
    ba::bwa_free_read_seq(n, reads);
    CHECK(ba::bwa_seq_close(input) == 0);
}
