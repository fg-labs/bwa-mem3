// test/unit/test_dist_fingerprint.cpp
//
// What the processes of a split run compare before they start
// (src/dist_fingerprint.h): two processes started alike agree, and a
// difference in any one field is reported by that field's name, with both
// values. The MPI driver sends rank 0's fingerprint to every rank encoded as
// bytes, so the encoding must round-trip and reject malformed input.

#include "doctest/doctest.h"
#include "../../src/cohort_border.h"
#include "../../src/dist_fingerprint.h"

#include <cerrno>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

namespace {

// A process's inputs, with argv kept alive by the struct.
struct proc_t {
    std::vector<std::string> args{"bwa-mem3.mpi", "mem", "-t", "8", "-o", "out.sam", "ref.fa", "r1.fq", "r2.fq"};
    std::vector<char *> argv;
    dist_fingerprint_in_t in;

    proc_t()
    {
        in.version = "1.2.3";
        in.task_size = 80000000;
        in.flag = 0x40;
        in.n_threads = 8;
        in.insert_size = "none";
        in.header_len = 1234;
        in.header_hash = 0x1122334455667788ULL;
        in.index_hash = 0x0102030405060708ULL;
        in.seed_index_sample = 0x0a0b0c0d0e0f1011ULL;
        sync();
    }
    void sync()
    {
        argv.clear();
        for (std::string &a : args) argv.push_back(&a[0]);
        in.argc = (int)argv.size();
        in.argv = argv.data();
    }
    // Both parts, in the order the driver compares them.
    dist_fingerprint_t fp()
    {
        dist_fingerprint_t f = dist_fingerprint_make_start(in);
        const dist_fingerprint_t r = dist_fingerprint_make_run(in);
        f.fields.insert(f.fields.end(), r.fields.begin(), r.fields.end());
        return f;
    }
};

bool starts_with(const std::string &s, const std::string &p) { return s.compare(0, p.size(), p) == 0; }

}  // namespace

namespace {
struct fake_sa_t {
    std::vector<int64_t> sa;
    std::vector<int64_t> asked;
};
int64_t fake_sa_at(void *ctx, int64_t row)
{
    fake_sa_t *f = static_cast<fake_sa_t *>(ctx);
    f->asked.push_back(row);
    return f->sa[(size_t)row];
}
}  // namespace

TEST_SUITE("unit/dist_fingerprint")
{

TEST_CASE("dist_fingerprint: processes started alike agree") {
    proc_t a, b;
    CHECK(dist_fingerprint_diff(a.fp(), b.fp()) == "");
    CHECK(dist_fingerprint_diff(a.fp(), a.fp()) == "");
}

TEST_CASE("dist_fingerprint: the fields of each part, in the order they are compared") {
    proc_t a;
    const dist_fingerprint_t s = dist_fingerprint_make_start(a.in), r = dist_fingerprint_make_run(a.in);
    const char *start[] = {"version", "argv", "long_size", "byte_order", "environment"};
    const char *run[] = {"task_size", "flag", "threads", "insert_size", "header_length", "header_hash",
                         "index_hash", "seed_index_sample"};
    REQUIRE(s.fields.size() == sizeof(start) / sizeof(start[0]));
    REQUIRE(r.fields.size() == sizeof(run) / sizeof(run[0]));
    for (size_t i = 0; i < s.fields.size(); ++i) CHECK(s.fields[i].first == start[i]);
    for (size_t i = 0; i < r.fields.size(); ++i) CHECK(r.fields[i].first == run[i]);
    CHECK(s.fields[4].second == "");
    CHECK(r.fields[0].second == "80000000");
    CHECK(r.fields[1].second == "0x40");
    CHECK(r.fields[3].second == "none");
    CHECK(r.fields[5].second == "1122334455667788");
    CHECK(r.fields[6].second == "0102030405060708");
    CHECK(r.fields[7].second == "0a0b0c0d0e0f1011");
}

TEST_CASE("dist_fingerprint: a difference in each field is reported by name, with both values") {
    struct change_t {
        const char *field;
        void (*apply)(proc_t &);
        const char *mine, *root;
    };
    const change_t changes[] = {
        {"version", [](proc_t &p) { p.in.version = "1.2.4"; }, "1.2.4", "1.2.3"},
        {"argv", [](proc_t &p) { p.args[3] = "16"; p.sync(); }, "16", "8"},
        {"task_size", [](proc_t &p) { p.in.task_size = 100000; }, "100000", "80000000"},
        {"flag", [](proc_t &p) { p.in.flag = 0x41; }, "0x41", "0x40"},
        {"threads", [](proc_t &p) { p.in.n_threads = 4; }, "4", "8"},
        {"insert_size", [](proc_t &p) { p.in.insert_size = "0:1-2:3:4"; }, "0:1-2:3:4", "none"},
        {"header_length", [](proc_t &p) { p.in.header_len = 1235; }, "1235", "1234"},
        {"header_hash", [](proc_t &p) { p.in.header_hash ^= 1; }, "1122334455667789", "1122334455667788"},
        {"index_hash", [](proc_t &p) { p.in.index_hash ^= 1; }, "0102030405060709", "0102030405060708"},
        {"seed_index_sample", [](proc_t &p) { p.in.seed_index_sample ^= 1; }, "0a0b0c0d0e0f1010",
         "0a0b0c0d0e0f1011"},
        {"environment", [](proc_t &p) { p.in.environment = {"BWA_MEM3_CHUNK_CAP=100000"}; },
         "BWA_MEM3_CHUNK_CAP=100000", "nothing"},
    };
    for (const change_t &c : changes) {
        CAPTURE(c.field);
        proc_t mine, root;
        c.apply(mine);
        const std::string d = dist_fingerprint_diff(mine.fp(), root.fp());
        CHECK(starts_with(d, std::string(c.field) + ": "));
        CHECK(d.find("this process has ") != std::string::npos);
        CHECK(d.find(c.mine, d.find("this process has ")) != std::string::npos);
        CHECK(d.find(std::string("rank 0 has ")) != std::string::npos);
        CHECK(d.find(c.root, d.find("rank 0 has ")) != std::string::npos);
        // And from the other side.
        CHECK(starts_with(dist_fingerprint_diff(root.fp(), mine.fp()), std::string(c.field) + ":"));
    }
}

TEST_CASE("dist_fingerprint: argv and the environment are compared item by item") {
    proc_t mine, root;
    mine.args[3] = "16";
    mine.sync();
    CHECK(dist_fingerprint_diff(mine.fp(), root.fp()) == "argv: item 4: this process has 16, rank 0 has 8");
    // An argument only one side has.
    mine = proc_t();
    mine.args.push_back("extra.fq");
    mine.sync();
    CHECK(dist_fingerprint_diff(mine.fp(), root.fp()) == "argv: item 10: this process has extra.fq, rank 0 has nothing");
    // The environment's order does not matter; its values do.
    mine = proc_t();
    mine.in.environment = {"BWA3_X=1", "BWAMEM3_Y=2"};
    root.in.environment = {"BWAMEM3_Y=2", "BWA3_X=1"};
    CHECK(dist_fingerprint_diff(mine.fp(), root.fp()) == "");
    root.in.environment = {"BWAMEM3_Y=3", "BWA3_X=1"};
    CHECK(dist_fingerprint_diff(mine.fp(), root.fp()) ==
          "environment: item 2: this process has BWAMEM3_Y=2, rank 0 has BWAMEM3_Y=3");
    root.in.environment = {"BWA3_X=1"};
    CHECK(dist_fingerprint_diff(mine.fp(), root.fp()) ==
          "environment: item 2: this process has BWAMEM3_Y=2, rank 0 has nothing");
}

TEST_CASE("dist_fingerprint: a long value is shown from near its first difference") {
    proc_t mine, root;
    const std::string common(300, 'v'), mv = common + "-mine", rv = common + "-root";
    mine.in.version = mv.c_str();
    root.in.version = rv.c_str();
    const std::string d = dist_fingerprint_diff(mine.fp(), root.fp());
    CHECK(starts_with(d, "version: this process has ..."));
    CHECK(d.find("-mine") != std::string::npos);
    CHECK(d.find("-root") != std::string::npos);
    CHECK(d.size() < 300);
    // An argument far into a long command line is shown whole, as its item.
    proc_t a, b;
    a.args.insert(a.args.begin() + 1, std::string(400, 'p'));
    b.args.insert(b.args.begin() + 1, std::string(400, 'p'));
    a.args.back() = "r2-mine.fq";
    a.sync();
    b.sync();
    CHECK(dist_fingerprint_diff(a.fp(), b.fp()) == "argv: item 10: this process has r2-mine.fq, rank 0 has r2.fq");
}

TEST_CASE("dist_fingerprint: the differing byte is shown on both sides, however long or escaped the text before it") {
    // Two long -H arguments that differ only near their ends: the argument is
    // shown from near the difference, not from its start.
    proc_t a, b;
    const std::string stem = "-H/" + std::string(200, 'd') + "/header.";
    a.args.push_back(stem + "mine.txt");
    b.args.push_back(stem + "root.txt");
    a.sync();
    b.sync();
    const std::string d = dist_fingerprint_diff(a.fp(), b.fp());
    CHECK(starts_with(d, "argv: item 10: this process has ..."));
    CHECK(d.find("mine.txt") != std::string::npos);
    CHECK(d.find("root.txt") != std::string::npos);
    CHECK(d.size() < DIST_DIFF_MAX);
    // A scalar whose shared prefix is escaped (four characters a byte): the
    // context before the difference is counted in shown characters.
    proc_t m, r;
    const std::string esc(100, '\x01'), mv = esc + "M", rv = esc + "R";
    m.in.version = mv.c_str();
    r.in.version = rv.c_str();
    const std::string s = dist_fingerprint_diff(m.fp(), r.fp());
    CHECK(s.find("\\x01M") != std::string::npos);
    CHECK(s.find("\\x01R") != std::string::npos);
    CHECK(s.size() < DIST_DIFF_MAX);
}

TEST_CASE("dist_fingerprint: word size and byte order are compared too") {
    proc_t a;
    dist_fingerprint_t mine = a.fp(), root = a.fp();
    mine.fields[2].second = "4";
    CHECK(starts_with(dist_fingerprint_diff(mine, root), "long_size: this process has 4, rank 0 has "));
    mine = a.fp();
    mine.fields[3].second = mine.fields[3].second == "little" ? "big" : "little";
    CHECK(starts_with(dist_fingerprint_diff(mine, root), "byte_order: "));
}

TEST_CASE("dist_fingerprint: every value of a given insert-size distribution is in its text") {
    CHECK(dist_insert_size_text(NULL) == "none");
    mem_pestat_t a[4];
    memset(a, 0, sizeof(a));
    for (int r = 0; r < 4; ++r) a[r].failed = r != 1;
    a[1].low = 100;
    a[1].high = 500;
    a[1].avg = 300.1;
    a[1].std = 40;
    const std::string s = dist_insert_size_text(a);
    CHECK(s == dist_insert_size_text(a));
    for (int k = 0; k < 5; ++k) {
        CAPTURE(k);
        mem_pestat_t b[4];
        memcpy(b, a, sizeof(b));
        if (k == 0) b[3].failed = 0;
        if (k == 1) b[1].low++;
        if (k == 2) b[1].high++;
        if (k == 3) b[1].avg += 1e-9;
        if (k == 4) b[1].std += 1e-9;
        CHECK(dist_insert_size_text(b) != s);
    }
}

TEST_CASE("dist_fingerprint: the first difference is the one reported") {
    proc_t mine, root;
    mine.in.task_size = 1;
    mine.in.n_threads = 1;
    CHECK(starts_with(dist_fingerprint_diff(mine.fp(), root.fp()), "task_size: "));
    mine.in.environment = {"BWA3_X=1"};
    CHECK(starts_with(dist_fingerprint_diff(mine.fp(), root.fp()), "environment: "));
}

TEST_CASE("dist_fingerprint: a field one side lacks, or another field in its place") {
    proc_t a;
    dist_fingerprint_t mine = a.fp(), root = a.fp();
    mine.fields.pop_back();
    mine.fields.pop_back();
    mine.fields.pop_back();   // header_hash, index_hash and seed_index_sample
    CHECK(dist_fingerprint_diff(mine, root) == "header_hash: this process has no such field, rank 0 has " +
                                                   root.fields[10].second);
    CHECK(starts_with(dist_fingerprint_diff(root, mine), "header_hash: this process has "));
    CHECK(dist_fingerprint_diff(root, mine).find("rank 0 has no such field") != std::string::npos);
    mine = a.fp();
    mine.fields[5].first = "chunk";
    CHECK(dist_fingerprint_diff(mine, root) == "fields differ: this process has chunk where rank 0 has task_size");
}

TEST_CASE("dist_fingerprint: values are shown printable and cut short") {
    proc_t mine, root;
    mine.args.push_back(std::string("a\tb\\c\x7f"));
    mine.sync();
    const std::string d = dist_fingerprint_diff(mine.fp(), root.fp());
    CHECK(d.find("a\\x09b\\x5cc\\x7f") != std::string::npos);
    CHECK(d.find('\t') == std::string::npos);
    CHECK(d.find(std::string(1, '\0')) == std::string::npos);
    mine = proc_t();
    mine.args.push_back(std::string(1000, 'x'));
    mine.sync();
    const std::string l = dist_fingerprint_diff(mine.fp(), root.fp());
    CHECK(l.find("...") != std::string::npos);
    CHECK(l.size() < DIST_DIFF_MAX);
}

TEST_CASE("dist_fingerprint: a difference fits DIST_DIFF_MAX however its values are escaped") {
    // Bytes outside printable ASCII take four characters each, so a bound on
    // the bytes shown alone would let two long values pass DIST_DIFF_MAX.
    proc_t mine, root;
    mine.args.push_back(std::string(1000, '\xc3'));
    root.args.push_back(std::string(1000, '\x01'));
    mine.sync();
    root.sync();
    const std::string d = dist_fingerprint_diff(mine.fp(), root.fp());
    CHECK(d.size() < DIST_DIFF_MAX);
    CHECK(starts_with(d, "argv: item 10: this process has \\xc3"));
    CHECK(d.find(", rank 0 has \\x01") != std::string::npos);
    // A field with a long name and long values is cut to fit too.
    dist_fingerprint_t a, b;
    a.add(std::string(300, 'n').c_str(), std::string(500, '\x80'));
    b.add(std::string(300, 'n').c_str(), std::string(500, '\x81'));
    CHECK(dist_fingerprint_diff(a, b).size() < DIST_DIFF_MAX);
}

TEST_CASE("dist_fingerprint: the encoding round-trips, NUL bytes and empty values included") {
    proc_t a;
    dist_fingerprint_t f = a.fp();
    f.add("empty", "");
    f.add("", "no name");
    f.add("binary", std::string("x\0y\n:12", 7));
    const std::string e = dist_fingerprint_encode(f);
    dist_fingerprint_t g;
    REQUIRE(dist_fingerprint_decode(e.data(), e.size(), &g) == 0);
    REQUIRE(g.fields.size() == f.fields.size());
    for (size_t i = 0; i < f.fields.size(); ++i) {
        CHECK(g.fields[i].first == f.fields[i].first);
        CHECK(g.fields[i].second == f.fields[i].second);
    }
    CHECK(dist_fingerprint_diff(g, f) == "");
    dist_fingerprint_t none;
    REQUIRE(dist_fingerprint_decode("", 0, &none) == 0);
    CHECK(none.fields.empty());
}

TEST_CASE("dist_fingerprint: malformed encodings are rejected") {
    proc_t a;
    const std::string e = dist_fingerprint_encode(a.fp());
    const std::vector<std::string> bad = {
        "x",                       // no length
        "3:abc",                   // a name with no value
        "3:abc5:ab",               // a value shorter than its length
        "3:ab",                    // a name shorter than its length
        "3abc1:x",                 // no colon
        "-1:a1:b",                 // a sign
        "99999999999999999999:a",  // a length past the input
        e.substr(0, e.size() - 1), // cut short
        e + "1",                   // trailing bytes
    };
    for (const std::string &b : bad) {
        CAPTURE(b);
        dist_fingerprint_t f;
        f.add("left", "over");
        CHECK(dist_fingerprint_decode(b.data(), b.size(), &f) == -1);
        CHECK(f.fields.empty());
    }
}

TEST_CASE("dist_fingerprint: the header hash is FNV-1a, continued across pieces") {
    const char *s = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n";
    const size_t n = strlen(s);
    const uint64_t whole = cohort_fnv1a(COHORT_FNV_OFFSET, s, n);
    uint64_t pieces = COHORT_FNV_OFFSET;
    pieces = cohort_fnv1a(pieces, s, 5);
    pieces = cohort_fnv1a(pieces, s + 5, n - 5);
    CHECK(whole == pieces);
    CHECK(whole == cohort_name_hash(s, n));
    CHECK(cohort_fnv1a(COHORT_FNV_OFFSET, "", 0) == COHORT_FNV_OFFSET);
    CHECK(cohort_fnv1a(COHORT_FNV_OFFSET, "a", 1) == 0xaf63dc4c8601ec8cULL);   // the published FNV-1a 64 of "a"
}

TEST_CASE("dist_fingerprint: the content hash sees every byte, at every length and alignment") {
    std::vector<unsigned char> buf(200);
    for (size_t i = 0; i < buf.size(); ++i) buf[i] = (unsigned char)(i * 37 + 11);
    for (size_t len : {0, 1, 7, 8, 9, 31, 32, 33, 64, 100, 199}) {
        for (size_t at : {0, 1, 3}) {
            if (at + len > buf.size()) continue;
            CAPTURE(len);
            CAPTURE(at);
            const uint64_t h = dist_content_hash(0, buf.data() + at, len);
            CHECK(h == dist_content_hash(0, buf.data() + at, len));
            CHECK(h != dist_content_hash(1, buf.data() + at, len));
            if (len > 0 && at + len < buf.size()) CHECK(h != dist_content_hash(0, buf.data() + at, len + 1));
            for (size_t k = 0; k < len; ++k) {
                std::vector<unsigned char> c(buf.begin() + at, buf.begin() + at + len);
                c[k] ^= 0x04;   // one base of a packed sequence
                if (dist_content_hash(0, c.data(), len) == h) FAIL_CHECK("byte " << k << " is not hashed");
            }
        }
    }
}

TEST_CASE("dist_fingerprint: the index hash sees the sequence, the contigs and the ambiguous runs") {
    bntann1_t anns[2] = {};
    anns[0].offset = 0;
    anns[0].len = 60;
    anns[1].offset = 60;
    anns[1].len = 40;
    bntamb1_t ambs[1] = {};
    ambs[0].offset = 10;
    ambs[0].len = 5;
    ambs[0].amb = 'N';
    bntseq_t bns = {};
    bns.l_pac = 100;
    bns.n_seqs = 2;
    bns.anns = anns;
    bns.n_holes = 1;
    bns.ambs = ambs;
    std::vector<uint8_t> pac(100 / 4 + 1, 0x1b);
    const uint64_t h = dist_index_hash(&bns, pac.data(), NULL);
    CHECK(h == dist_index_hash(&bns, pac.data(), NULL));
    pac[7] ^= 0x01;   // one base substituted: same names, lengths and header
    CHECK(dist_index_hash(&bns, pac.data(), NULL) != h);
    pac[7] ^= 0x01;
    ambs[0].len = 6;   // another run of Ns
    CHECK(dist_index_hash(&bns, pac.data(), NULL) != h);
    ambs[0].len = 5;
    anns[0].len = 59;   // another contig border
    anns[1].offset = 59;
    anns[1].len = 41;
    CHECK(dist_index_hash(&bns, pac.data(), NULL) != h);
    anns[0].len = 60;
    anns[1].offset = 60;
    anns[1].len = 40;
    CHECK(dist_index_hash(&bns, pac.data(), NULL) == h);
    CHECK(dist_index_hash(&bns, NULL, NULL) != h);   // without the sequence
}

TEST_CASE("dist_fingerprint: loaded contig metadata does not depend on the rendered header") {
    bntann1_t ann = {};
    ann.len = 20;
    char name[] = "chrA", other_name[] = "chrB", annotation[] = "annotation_A", other_annotation[] = "annotation_B";
    ann.name = name;
    ann.anno = annotation;
    bntseq_t bns = {};
    bns.l_pac = ann.len;
    bns.n_seqs = 1;
    bns.anns = &ann;
    uint8_t pac[6] = {};
    const uint64_t h = dist_index_hash(&bns, pac, NULL);
    ann.name = other_name;
    CHECK(dist_index_hash(&bns, pac, NULL) != h);
    ann.name = name;
    ann.anno = other_annotation;
    CHECK(dist_index_hash(&bns, pac, NULL) != h);
    ann.anno = annotation;
    bns.seed = 12;   // bntseq's own scalar and per-contig fields
    CHECK(dist_index_hash(&bns, pac, NULL) != h);
    bns.seed = 0;
    ann.gi = 7;
    CHECK(dist_index_hash(&bns, pac, NULL) != h);
    ann.gi = 0;
    ann.n_ambs = 1;
    CHECK(dist_index_hash(&bns, pac, NULL) != h);
    ann.n_ambs = 0;
    ann.is_alt = 1;
    CHECK(dist_index_hash(&bns, pac, NULL) != h);
    ann.is_alt = 0;
    CHECK(dist_index_hash(&bns, pac, NULL) == h);
    // Field boundaries, not concatenation: names+annotations must not alias.
    char a[] = "a", ab[] = "ab", bc[] = "bc", c[] = "c";
    ann.name = a; ann.anno = bc;
    const uint64_t framed = dist_index_hash(&bns, pac, NULL);
    ann.name = ab; ann.anno = c;
    CHECK(dist_index_hash(&bns, pac, NULL) != framed);
    ann.anno = NULL;
    const uint64_t empty = dist_index_hash(&bns, pac, NULL);
    char blank[] = "";
    ann.anno = blank;
    CHECK(dist_index_hash(&bns, pac, NULL) == empty);
}

TEST_CASE("dist_fingerprint: effective ALT mappings and exclusions are content-addressed") {
    bntann1_t anns[3] = {};
    for (int i = 0; i < 3; ++i) { anns[i].offset = i * 40; anns[i].len = 40; }
    bntseq_t bns = {};
    bns.l_pac = 120; bns.n_seqs = 3; bns.anns = anns;
    uint8_t pac[31] = {};
    alt_lift1_t entries[3] = {};
    for (auto &a : entries) a.trid = -1;
    uint32_t cigar[3] = {10u << 4, (2u << 4) | 1u, 28u << 4};
    int64_t qoff[4] = {0, 10, 12, 40}, roff[4] = {0, 10, 10, 38};
    alt_lift1_t &a = entries[2];
    a.trid = 0; a.tlen = 40; a.qlen = 40; a.n_cigar = 3;
    a.cigar = cigar; a.qoff = qoff; a.roff = roff;
    alt_lift_t lift = {};
    lift.n_seqs = 3; lift.n_lift = 1; lift.a = entries;
    const uint64_t h = dist_index_hash(&bns, pac, &lift);
    CHECK(h != dist_index_hash(&bns, pac, NULL));
    a.trid = 1; CHECK(dist_index_hash(&bns, pac, &lift) != h); a.trid = 0;
    a.rev = 1; CHECK(dist_index_hash(&bns, pac, &lift) != h); a.rev = 0;
    a.tpos = 1; CHECK(dist_index_hash(&bns, pac, &lift) != h); a.tpos = 0;
    a.tlen = 41; CHECK(dist_index_hash(&bns, pac, &lift) != h); a.tlen = 40;
    a.qlen = 41; CHECK(dist_index_hash(&bns, pac, &lift) != h); a.qlen = 40;
    a.n_cigar = 2; CHECK(dist_index_hash(&bns, pac, &lift) != h); a.n_cigar = 3;
    cigar[1] ^= 1u; CHECK(dist_index_hash(&bns, pac, &lift) != h); cigar[1] ^= 1u;
    // Restricted loading removes this effective entry, not merely a BED path.
    a.trid = -1; CHECK(dist_index_hash(&bns, pac, &lift) != h); a.trid = 0;
    uint32_t other_cigar[3];
    memcpy(other_cigar, cigar, sizeof(cigar));
    a.cigar = other_cigar;
    CHECK(dist_index_hash(&bns, pac, &lift) == h);
    lift.skip.bad = 100; lift.skip.no_target = 200; lift.n_lift = 99;
    CHECK(dist_index_hash(&bns, pac, &lift) == h);  // diagnostic counts are not semantics
}

TEST_CASE("dist_fingerprint: equal-sum byte and word permutations differ") {
    for (size_t len : {3, 7, 8, 9, 31, 32, 33, 40, 64, 65, 100, 199}) {
        std::vector<uint8_t> bytes(len);
        for (size_t i = 0; i < len; ++i) bytes[i] = (uint8_t)(i * 37 + 11);
        const uint64_t h = dist_content_hash(0, bytes.data(), len);
        bntann1_t ann = {};
        ann.len = (int)(4 * (len - 1));
        bntseq_t bns = {};
        bns.l_pac = ann.len;
        bns.n_seqs = 1;
        bns.anns = &ann;
        const uint64_t index_h = dist_index_hash(&bns, bytes.data(), NULL);
        for (size_t at = 1; at < len; ++at) {
            CAPTURE(len);
            CAPTURE(at);
            auto swapped = bytes;
            std::swap(swapped[0], swapped[at]);
            CHECK(dist_content_hash(0, swapped.data(), len) != h);
            CHECK(dist_index_hash(&bns, swapped.data(), NULL) != index_h);
        }
        for (size_t at : {8, 16, 24, 32, 40}) {
            if (at + 8 > len) continue;
            CAPTURE(len);
            CAPTURE(at);
            auto swapped = bytes;
            for (size_t k = 0; k < 8; ++k) std::swap(swapped[k], swapped[at + k]);
            CHECK(dist_content_hash(0, swapped.data(), len) != h);
            CHECK(dist_index_hash(&bns, swapped.data(), NULL) != index_h);
        }
    }
}

TEST_CASE("dist_fingerprint: equal content at different alignments agrees") {
    for (size_t len : {0, 1, 7, 8, 9, 31, 32, 33, 64, 100, 199}) {
        std::vector<uint8_t> bytes(len);
        for (size_t i = 0; i < len; ++i) bytes[i] = (uint8_t)(i * 37 + 11);
        const uint64_t h = dist_content_hash(0, bytes.data(), len);
        alignas(32) uint8_t storage[240] = {};
        for (size_t offset = 0; offset < 32; ++offset) {
            if (len > 0) memcpy(storage + offset, bytes.data(), len);
            CHECK(dist_content_hash(0, storage + offset, len) == h);
        }
    }
}

TEST_CASE("dist_fingerprint: the seed index sample reads fixed rows and catches another index of the same size") {
    // Two suffix arrays of the same length: one reference's, and another's
    // (neighbouring rows swapped, so row 0 agrees).
    const int64_t n = 1000;
    fake_sa_t a, b;
    for (int64_t i = 0; i < n; ++i) a.sa.push_back((i * 7) % n);
    b.sa = a.sa;
    for (int64_t i = 1; i + 1 < n; i += 2) std::swap(b.sa[(size_t)i], b.sa[(size_t)i + 1]);
    const uint64_t ha = dist_seed_index_sample(n, 0, fake_sa_at, &a);
    CHECK(ha == dist_seed_index_sample(n, 0, fake_sa_at, &a));
    REQUIRE(a.asked.size() == 2 * DIST_SEED_SAMPLE_ROWS);
    CHECK(a.asked.front() == 0);
    CHECK(a.asked[DIST_SEED_SAMPLE_ROWS - 1] == n - 1);   // both ends
    for (size_t k = 1; k < (size_t)DIST_SEED_SAMPLE_ROWS; ++k) CHECK(a.asked[k] > a.asked[k - 1]);
    CHECK(dist_seed_index_sample(n, 0, fake_sa_at, &b) != ha);
    CHECK(dist_seed_index_sample(n, 1, fake_sa_at, &a) != ha);   // the sentinel row
    a.sa.push_back(0);
    CHECK(dist_seed_index_sample(n + 1, 0, fake_sa_at, &a) != ha);   // the row count
    // Fewer rows than the sample: each row once.
    fake_sa_t small;
    small.sa = {2, 0, 1};
    dist_seed_index_sample(3, 1, fake_sa_at, &small);
    CHECK(small.asked == std::vector<int64_t>{0, 1, 2});
    small.asked.clear();
    dist_seed_index_sample(0, 0, fake_sa_at, &small);
    CHECK(small.asked.empty());
}

TEST_CASE("dist_fingerprint: every sampled SA value and nucleotide count contributes") {
    const int64_t n = 1000;
    fake_sa_t a;
    for (int64_t i = 0; i < n; ++i) a.sa.push_back(i);
    int64_t counts[5] = {1, 251, 501, 751, 1001};
    const uint64_t h = dist_seed_index_sample(n, 0, fake_sa_at, &a, counts);
    std::vector<int64_t> rows;
    for (int64_t k = 0; k < DIST_SEED_SAMPLE_ROWS; ++k)
        rows.push_back(k * (n - 1) / (DIST_SEED_SAMPLE_ROWS - 1));
    CHECK(a.asked == rows);
    for (int64_t row : rows) {
        CAPTURE(row);
        ++a.sa[(size_t)row];
        CHECK(dist_seed_index_sample(n, 0, fake_sa_at, &a, counts) != h);
        --a.sa[(size_t)row];
    }
    // Identical suffix ordering does not imply identical nucleotide content.
    for (int k = 0; k < 5; ++k) {
        CAPTURE(k);
        ++counts[k];
        CHECK(dist_seed_index_sample(n, 0, fake_sa_at, &a, counts) != h);
        --counts[k];
    }
}

TEST_CASE("dist_fingerprint: validation LF walks stop on cycles and invalid rows") {
    struct walk_t { int calls = 0; int64_t next = 0; };
    auto loop = [](void *ctx, int64_t, int64_t *value, int64_t *offset) -> int64_t {
        walk_t *w = static_cast<walk_t *>(ctx);
        ++w->calls;
        ++*offset;
        *value = w->next;
        // A test double must terminate even if the guard regresses.
        return w->calls == 1000 ? 1 : 0;
    };
    int64_t value = -1;
    walk_t w;
    CHECK(dist_seed_sa_resolve(100, 0, loop, &w, &value) == ELOOP);
    CHECK(w.calls <= 100);
    w = {};
    w.next = 100;
    CHECK(dist_seed_sa_resolve(100, 0, loop, &w, &value) == EINVAL);
    CHECK(w.calls == 1);
    w = {};
    CHECK(dist_seed_sa_resolve(100, -1, loop, &w, &value) == EINVAL);
    CHECK(w.calls == 0);
    auto chain = [](void *, int64_t row, int64_t *out, int64_t *offset) -> int64_t {
        if (row == 99) { *out = *offset; return 1; }
        *out = row + 1;
        ++*offset;
        return 0;
    };
    CHECK(dist_seed_sa_resolve(100, 0, chain, NULL, &value) == 0);
    CHECK(value == 99); // a valid walk may traverse every row
    CHECK(dist_seed_sa_resolve(0, 0, loop, &w, &value) == EINVAL);
    CHECK(dist_seed_sa_resolve(100, 100, loop, &w, &value) == EINVAL);
    for (int mode = 0; mode < 4; ++mode) {
        CAPTURE(mode);
        auto invalid = [](void *ctx, int64_t, int64_t *out, int64_t *offset) -> int64_t {
            const int mode = *static_cast<int *>(ctx);
            *out = mode == 0 ? -1 : mode == 1 ? 100 : 0;
            *offset = mode == 2 ? -1 : 0;
            return mode == 3 ? -1 : 1;
        };
        CHECK(dist_seed_sa_resolve(100, 0, invalid, &mode, &value) == EINVAL);
    }
    struct cycle_t { int calls = 0; } cycle;
    auto two_cycle = [](void *ctx, int64_t row, int64_t *out, int64_t *offset) -> int64_t {
        ++static_cast<cycle_t *>(ctx)->calls;
        ++*offset;
        *out = row == 3 ? 2 : row + 1;
        return 0;
    };
    CHECK(dist_seed_sa_resolve(100, 0, two_cycle, &cycle, &value) == ELOOP);
    CHECK(cycle.calls < 100);
}

}  // TEST_SUITE
