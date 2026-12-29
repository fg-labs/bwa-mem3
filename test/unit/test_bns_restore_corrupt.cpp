// Unit tests for bns_restore_core's handling of malformed .ann/.amb headers and
// of long .ann comment lines, for its checks of the contig table and holes, for the ALT
// names bns_restore flags from the .alt file, for bns_alt_path, the .alt path it reads, and
// for the contigs bns_fasta2bntseq refuses.
//
// The counts and lengths in the .ann ("l_pac n_seqs seed") and .amb ("l_pac
// n_seqs n_holes") headers come straight from files on disk, so a value out of
// range, or two headers that disagree, is a corrupt index rather than a program
// bug: it has to fail with an error in every build, including one compiled with
// -DNDEBUG, rather than reach calloc as a huge size or wrap to a small count.
// Conversely, a comment line that fills the read buffer is valid input that is
// loaded whole, and a longer one is truncated with a warning.
//
// Each case runs bns_restore_core in a forked child (run_in_child.h), because
// err_fatal ends the process. A child that loads the index and passes its
// checks exits 0; err_fatal exits with EXIT_FAILURE; an assert or xassert
// aborts on SIGABRT. The parse-error path (badread) also exits with
// EXIT_FAILURE, so a rejection is identified by its message on the child's
// stderr, not by the status alone.
//
// The .alt cases that load successfully call bns_restore in the test process
// itself; only those that read the warning or the error on stderr fork.

#include "doctest/doctest.h"
#include "run_in_child.h"
#include "temp_dir.h"

#include "bntseq.h"

#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

namespace {

/* A temporary index prefix holding the given .ann and .amb contents and an
 * empty .pac, plus a file for the child's stderr. Removed on destruction. */
struct IndexFixture {
    bwa_tests::TempDir dir{"bns_restore_corrupt"};
    std::string ann, amb, pac, err;

    IndexFixture(const std::string &ann_body, const std::string &amb_body)
        : ann(dir.file("ref.ann")), amb(dir.file("ref.amb")), pac(dir.file("ref.pac")),
          err(dir.file("stderr.txt")) {
        dir.write("ref.ann", ann_body);
        dir.write("ref.amb", amb_body);
        dir.write("ref.pac", "");
    }

    /* What the last load wrote to stderr. */
    std::string child_stderr() const {
        std::ifstream in(err);
        std::ostringstream text;
        text << in.rdbuf();
        return text.str();
    }

    /* Load the index in a forked child and return its wait status. The child
     * exits with check(bns) after a successful load. */
    int load(int (*check)(const bntseq_t *)) const {
        return bwa_tests::run_in_child([this, check] {
            bntseq_t *bns = bns_restore_core(ann.c_str(), amb.c_str(), pac.c_str());
            const int rc = check(bns);
            bns_destroy(bns);
            _exit(rc);
        }, err.c_str());
    }
};

/* Owns a loaded index, so a failed REQUIRE still releases it. */
struct BnsFree {
    void operator()(bntseq_t *b) const { bns_destroy(b); }
};
using BnsPtr = std::unique_ptr<bntseq_t, BnsFree>;

int never_reached(const bntseq_t *) { return 3; }

/* Whatever the comment's length, the anno keeps at most the first 8191 of its
 * characters (the 8192-byte read limit less the leading space), and the record
 * after it parses. */
int one_contig_8191_char_anno(const bntseq_t *bns) {
    if (bns == NULL || bns->n_seqs != 1) return 4;
    if (strcmp(bns->anns[0].name, "chr1") != 0) return 5;
    if (strlen(bns->anns[0].anno) != 8191) return 6;
    if (bns->anns[0].len != 10 || bns->anns[0].offset != 0) return 7;
    return 0;
}

std::string ann_with_comment(size_t comment_len) {
    return "10 1 11\n0 chr1 " + std::string(comment_len, 'x') + "\n0 10 0\n";
}

}  // namespace

TEST_SUITE("unit/bns_restore") {

TEST_CASE("bns_restore_core rejects an out-of-range or inconsistent header") {
    struct Case {
        const char *what, *ann, *amb;
        bool in_amb;               // which file the error names
        const char *message;       // follows "corrupt index <file>: "
    };
    const Case cases[] = {
        {"negative reference length", "-10 0 11\n", "-10 0 0\n", false,
         "reference length -10 is negative"},
        {"negative sequence count", "0 -1 11\n", "0 -1 0\n", false,
         "sequence count -1 is out of range"},
        {"sequence count above INT_MAX", "0 2147483648 11\n", "0 2147483648 0\n", false,
         "sequence count 2147483648 is out of range"},
        {"negative hole count", "0 0 11\n", "0 0 -1\n", true,
         "hole count -1 is out of range"},
        {"hole count above INT_MAX", "0 0 11\n", "0 0 4294967296\n", true,
         "hole count 4294967296 is out of range"},
        {"headers disagree on the reference length", "0 0 11\n", "5 0 0\n", true,
         "header (5 0) does not match the .ann header (0 0)"},
        {"headers disagree on the sequence count", "10 1 11\n0 chr1 (null)\n0 10 0\n",
         "10 2 0\n", true, "header (10 2) does not match the .ann header (10 1)"},
    };
    for (const Case &c : cases) {
        CAPTURE(c.what);
        IndexFixture fx(c.ann, c.amb);
        const int status = fx.load(never_reached);
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        const std::string expected =
            "corrupt index " + (c.in_amb ? fx.amb : fx.ann) + ": " + c.message;
        CHECK(fx.child_stderr().find(expected) != std::string::npos);
    }
}

TEST_CASE("bns_restore_core rejects a contig table that does not describe one reference") {
    // Names must be unique (each is one SAM @SQ line), and the contigs must tile
    // [0, l_pac) in order: a moved offset used to change records with exit 0.
    struct Case {
        const char *what, *ann, *amb;
        bool in_amb;
        const char *message;  // follows "corrupt index <file>: "
    };
    const Case cases[] = {
        {"repeated name", "20 2 11\n0 c (null)\n0 10 0\n0 c (null)\n10 10 0\n", "20 2 0\n", false,
         "contig name 'c' appears more than once"},
        {"first offset not 0", "20 2 11\n0 a (null)\n10 10 0\n0 b (null)\n10 10 0\n", "20 2 0\n", false,
         "contig 'a' has offset 10 and length 10, but the contigs before it end at 0"},
        {"gap between contigs", "30 2 11\n0 a (null)\n0 10 0\n0 b (null)\n20 10 0\n", "30 2 0\n", false,
         "contig 'b' has offset 20 and length 10, but the contigs before it end at 10"},
        {"negative length", "0 2 11\n0 a (null)\n0 -10 0\n0 b (null)\n-10 10 0\n", "0 2 0\n", false,
         "contig 'a' has a negative length (-10)"},
        {"lengths short of l_pac", "25 2 11\n0 a (null)\n0 10 0\n0 b (null)\n10 10 0\n", "25 2 0\n", false,
         "the contig lengths add up to 20, not the reference length 25"},
        {"hole past the end", "20 1 11\n0 a (null)\n0 20 1\n", "20 1 1\n18 5 N\n", true,
         "hole 0 (offset 18, length 5) is empty or outside the reference (20 bases)"},
        {"hole at a negative offset", "20 1 11\n0 a (null)\n0 20 1\n", "20 1 1\n-1 1 N\n", true,
         "hole 0 (offset -1, length 1) is empty or outside the reference (20 bases)"},
        {"empty hole", "20 1 11\n0 a (null)\n0 20 1\n", "20 1 1\n5 0 N\n", true,
         "hole 0 (offset 5, length 0) is empty or outside the reference (20 bases)"},
        {"hole of negative length", "20 1 11\n0 a (null)\n0 20 1\n", "20 1 1\n5 -3 N\n", true,
         "hole 0 (offset 5, length -3) is empty or outside the reference (20 bases)"},
        {"holes out of order", "20 1 11\n0 a (null)\n0 20 2\n", "20 1 2\n9 2 N\n3 2 N\n", true,
         "hole 1 (offset 3, length 2) starts before the end of hole 0 (11)"},
        {"overlapping holes", "20 1 11\n0 a (null)\n0 20 2\n", "20 1 2\n3 5 N\n7 2 R\n", true,
         "hole 1 (offset 7, length 2) starts before the end of hole 0 (8)"},
    };
    for (const Case &c : cases) {
        SUBCASE(c.what) {
            IndexFixture fx(c.ann, c.amb);
            const int status = fx.load(never_reached);
            REQUIRE(WIFEXITED(status));
            CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
            const std::string expected = "corrupt index " + (c.in_amb ? fx.amb : fx.ann) + ": " + c.message +
                                         ". Rebuild it from the FASTA with `bwa-mem3 index --force`";
            CHECK(fx.child_stderr().find(expected) != std::string::npos);
        }
    }
}

TEST_CASE("bns_restore_core loads an empty contig and holes that touch the ends and each other") {
    // An older build indexed an empty record, and such an index must still load.
    IndexFixture fx("20 3 11\n0 a (null)\n0 10 2\n0 e (null)\n10 0 0\n0 b (null)\n10 10 1\n",
                    "20 3 3\n0 3 N\n3 1 R\n19 1 N\n");
    const int status = fx.load([](const bntseq_t *bns) {
        return bns->n_seqs == 3 && bns->anns[1].len == 0 && bns->anns[2].offset == 10 && bns->n_holes == 3 ? 0 : 4;
    });
    CAPTURE(fx.child_stderr());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);
}

TEST_CASE("a repeated name in a --meth seed index is reported as the seed's") {
    IndexFixture fx("", "");  // only its directory and stderr file are used
    fx.dir.write("ref.meth.ann", "20 2 11\n0 rx (null)\n0 10 0\n0 rx (null)\n10 10 0\n");
    fx.dir.write("ref.meth.amb", "20 2 0\n");
    const std::string prefix = fx.dir.file("ref.meth");
    const int status = bwa_tests::run_in_child([&prefix] { bns_restore_metadata(prefix.c_str()); }, fx.err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    const std::string text = fx.child_stderr();
    CHECK(text.find("contig name 'rx' appears more than once") != std::string::npos);
    CHECK(text.find("twice, with an r and an f before its name") != std::string::npos);
}

TEST_CASE("bns_fasta2bntseq refuses an empty contig and a repeated contig name") {
    // Either gives a SAM header samtools refuses (LN:0, or two @SQ lines with one SN). Names
    // are compared as a load reads them back, or the index would build and then never load: an
    // empty name comes back as (null), and one longer than BNS_MAX_NAME loses the rest. The
    // message names the contig as the index would, so `> e1` is 'e1'.
    const std::string longest(BNS_MAX_NAME, 'n');
    const struct {
        const char *what;
        std::string fasta, message;
    } cases[] = {
        {"empty contig", ">a\nACGT\n>e0\n>b\nACGT\n", "contig 'e0' has no bases"},
        {"empty contig, blank after >", ">a\nACGT\n> e1 x\n>b\nACGT\n", "contig 'e1' has no bases"},
        {"empty contig, no name", ">a\nACGT\n>\n>b\nACGT\n", "contig '(null)' has no bases"},
        {"contig of only whitespace", ">a\nACGT\n>w\n \t \n\r\n>b\nACGT\n", "contig 'w' has no bases"},
        {"repeated name", ">c\nACGT\n>c\nACGT\n", "contig name 'c' appears more than once"},
        {"repeated name, blank after >", ">c\nACGT\n> c\nACGT\n", "contig name 'c' appears more than once"},
        {"no name and (null)", ">\nACGT\n>(null)\nACGT\n", "contig name '(null)' appears more than once"},
        {"names alike in the characters kept", ">" + longest + "a\nACGT\n>" + longest + "b\nACGT\n",
         "contig name '" + longest + "' appears more than once"},
    };
    for (const auto &c : cases) {
        SUBCASE(c.what) {
            IndexFixture fx("", "");  // only its directory and stderr file are used
            fx.dir.write("new.fa", c.fasta);
            const std::string fa = fx.dir.file("new.fa"), prefix = fx.dir.file("new");
            const int status = bwa_tests::run_in_child([&fa, &prefix] {
                bns_fasta2bntseq(gzopen(fa.c_str(), "r"), prefix.c_str());
            }, fx.err.c_str());
            REQUIRE(WIFEXITED(status));
            CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
            CHECK(fx.child_stderr().find("ERROR: " + c.message) != std::string::npos);
            for (const char *suffix : {".pac", ".ann", ".amb"})
                CHECK(access((prefix + suffix).c_str(), F_OK) != 0);
        }
    }
}

TEST_CASE("bns_fasta2bntseq packs contigs whose names differ only in the last character kept") {
    const std::string stem(BNS_MAX_NAME - 1, 'n');
    IndexFixture fx("", "");  // only its directory and stderr file are used
    fx.dir.write("new.fa", ">" + stem + "a\nACGT\n>" + stem + "b\nACGT\n");
    const std::string fa = fx.dir.file("new.fa"), prefix = fx.dir.file("new");
    const int status = bwa_tests::run_in_child([&] {
        bns_fasta2bntseq(gzopen(fa.c_str(), "r"), prefix.c_str());
        bntseq_t *bns = bns_restore(prefix.c_str());
        _exit(bns->n_seqs == 2 && bns->anns[0].name == stem + "a" && bns->anns[1].name == stem + "b" ? 0 : 3);
    }, fx.err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);
}

TEST_CASE("bns_restore_core loads an .ann comment that exactly fills the read buffer") {
    IndexFixture fx(ann_with_comment(8191), "10 1 0\n");
    const int status = fx.load(one_contig_8191_char_anno);
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);
    CHECK(fx.child_stderr().find("truncated") == std::string::npos);
}

TEST_CASE("bns_restore_core truncates a longer .ann comment and warns") {
    IndexFixture fx(ann_with_comment(9000), "10 1 0\n");
    const int status = fx.load(one_contig_8191_char_anno);
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);
    CHECK(fx.child_stderr().find(fx.ann + ": the comment of 'chr1' is longer than 8191 "
                                 "characters and was truncated") != std::string::npos);
}

TEST_CASE("an unparsable .amb names the index --force repair, an unparsable .ann does not") {
    // An index built before whitespace was dropped at index time holds a hole whose
    // character is a space ("4 1  "): %8192s skips it, so the hole line cannot parse.
    const std::string ann = "10 1 11\n0 chr1 (null)\n0 10 1\n";
    const std::string repair = "; if its FASTA has spaces or tabs inside sequence lines, "
                               "rebuild it with `bwa-mem3 index --force` (add `--meth` for a "
                               "`--meth` index)\n";
    {
        IndexFixture fx(ann, "10 1 1\n4 1  \n");
        const int status = fx.load(never_reached);
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        CHECK(fx.child_stderr().find("Parse error reading " + fx.amb + repair) != std::string::npos);
    }
    {   // The hole line is missing: the end-of-file report carries the same advice.
        IndexFixture fx(ann, "10 1 1\n");
        const int status = fx.load(never_reached);
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        CHECK(fx.child_stderr().find("Error reading " + fx.amb + " : Unexpected end of file" + repair) !=
              std::string::npos);
    }
    {
        IndexFixture fx("10 1 11\n0 chr1 (null)\n0 x 0\n", "10 1 0\n");
        const int status = fx.load(never_reached);
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        CHECK(fx.child_stderr().find("Parse error reading " + fx.ann + "\n") != std::string::npos);
        CHECK(fx.child_stderr().find("index --force") == std::string::npos);
    }
}

TEST_CASE("metadata-only restore preserves ALT metadata and defers the position lookup") {
    IndexFixture fx("10 1 11\n0 chr1 (null)\n0 10 0\n", "10 1 0\n");
    fx.dir.write("ref.alt", "chr1\n");
    bntseq_t *metadata = bns_restore_metadata(fx.dir.file("ref").c_str());
    REQUIRE(metadata != nullptr);
    CHECK(metadata->l_pac == 10);
    CHECK(metadata->n_seqs == 1);
    CHECK(metadata->seed == 11);
    CHECK(metadata->anns[0].is_alt == 1);
    CHECK(std::string(metadata->anns[0].name) == "chr1");
    CHECK(metadata->fp_pac != nullptr);
    CHECK(metadata->pos2rid_bucket == nullptr);
    bns_build_pos2rid(metadata);
    CHECK(metadata->pos2rid_bucket != nullptr);
    CHECK(bns_pos2rid(metadata, 9) == 0);
    bns_destroy(metadata);
    bntseq_t *ordinary = bns_restore(fx.dir.file("ref").c_str());
    REQUIRE(ordinary != nullptr);
    CHECK(ordinary->pos2rid_bucket != nullptr);
    CHECK(ordinary->anns[0].is_alt == 1);
    bns_destroy(ordinary);
}

TEST_CASE("bns_restore_metadata_fp reads the streams it is given and opens no file") {
    // The staged-index check opens the files itself so that one it cannot open
    // is skipped rather than ending the run: the reader must read those
    // streams, leave them open, and open nothing by name, not even the .pac.
    IndexFixture fx("10 2 11\n0 chr1 (null)\n0 6 0\n0 chr2 (null)\n6 4 0\n", "10 2 0\n");
    fx.dir.write("ref.alt", "chr2\n");
    FILE *ann = std::fopen(fx.ann.c_str(), "r");
    FILE *amb = std::fopen(fx.amb.c_str(), "r");
    FILE *alt = std::fopen(fx.dir.file("ref.alt").c_str(), "r");
    REQUIRE(ann != nullptr);
    REQUIRE(amb != nullptr);
    REQUIRE(alt != nullptr);
    // The names label messages only: none of these exists.
    const std::string gone = fx.dir.file("gone");
    REQUIRE(std::remove(fx.pac.c_str()) == 0);
    bntseq_t *bns = bns_restore_metadata_fp((gone + ".ann").c_str(), ann,
                                            (gone + ".amb").c_str(), amb,
                                            (gone + ".alt").c_str(), alt);
    REQUIRE(bns != nullptr);
    CHECK(bns->l_pac == 10);
    CHECK(bns->n_seqs == 2);
    CHECK(bns->seed == 11);
    CHECK(std::string(bns->anns[1].name) == "chr2");
    CHECK(bns->anns[1].offset == 6);
    CHECK(bns->anns[0].is_alt == 0);
    CHECK(bns->anns[1].is_alt == 1);
    CHECK(bns->fp_pac == nullptr);
    CHECK(bns->pos2rid_bucket == nullptr);
    bns_destroy(bns);
    // Still open: the caller closes them.
    CHECK(std::fclose(ann) == 0);
    CHECK(std::fclose(amb) == 0);
    CHECK(std::fclose(alt) == 0);

    // No .alt stream flags no contig.
    ann = std::fopen(fx.ann.c_str(), "r");
    amb = std::fopen(fx.amb.c_str(), "r");
    REQUIRE(ann != nullptr);
    REQUIRE(amb != nullptr);
    bns = bns_restore_metadata_fp(fx.ann.c_str(), ann, fx.amb.c_str(), amb, nullptr, nullptr);
    REQUIRE(bns != nullptr);
    CHECK(bns->anns[1].is_alt == 0);
    bns_destroy(bns);
    std::fclose(ann);
    std::fclose(amb);
}

TEST_CASE("bns_restore flags every .alt name an index contig can carry") {
    // The .ann reader keeps names of up to 8192 characters and the --alt-project
    // lift loader reads .alt names whole, so the ALT flags must cover the same
    // names. A longer .alt name cannot match a contig and flags nothing.
    const std::string at_1024(1024, 'a'), at_8192(8192, 'b'), longer(8193, 'b');
    IndexFixture fx("30 3 11\n0 chr1 (null)\n0 10 0\n0 " + at_1024 + " (null)\n10 10 0\n0 "
                        + at_8192 + " (null)\n20 10 0\n",
                    "30 3 0\n");
    fx.dir.write("ref.alt", at_1024 + "\t0\tchr1\t1\t60\t10M\n" + at_8192 + "\n");
    BnsPtr bns(bns_restore(fx.dir.file("ref").c_str()));
    REQUIRE(bns != nullptr);
    REQUIRE(bns->n_seqs == 3);
    CHECK(bns->anns[0].is_alt == 0);
    CHECK(bns->anns[1].is_alt == 1);
    CHECK(bns->anns[2].is_alt == 1);

    // An overlong name matches nothing, and the entry after it is still read.
    fx.dir.write("ref.alt", longer + "\n" + at_1024 + "\n");
    bns.reset(bns_restore(fx.dir.file("ref").c_str()));
    REQUIRE(bns != nullptr);
    REQUIRE(bns->n_seqs == 3);
    CHECK(bns->anns[2].is_alt == 0); // an 8192-character prefix is not a match
    CHECK(bns->anns[1].is_alt == 1);
}

TEST_CASE("bns_restore flags the last .alt name when the file has no final newline") {
    // End of file ends a pending name as a newline does, so a .alt that lists
    // bare names and stops without a final newline still flags its last one.
    // bwa 0.7.19 and bwa-mem2 v2.2.1 drop that name.
    // A contig named like a header line pins that header lines are skipped.
    const std::string at_8192(8192, 'b'), longer(8193, 'b');
    IndexFixture fx("40 4 11\n0 chr1 (null)\n0 10 0\n0 chr2 (null)\n10 10 0\n0 " + at_8192
                        + " (null)\n20 10 0\n0 @CO (null)\n30 10 0\n",
                    "40 4 0\n");
    auto load = [&fx](const std::string &alt) {
        fx.dir.write("ref.alt", alt);
        BnsPtr bns(bns_restore(fx.dir.file("ref").c_str()));
        REQUIRE(bns != nullptr);
        REQUIRE(bns->n_seqs == 4);
        REQUIRE(std::string(bns->anns[3].name) == "@CO");
        return bns;
    };

    SUBCASE("a bare name after a newline-ended one") {
        auto bns = load("chr1\nchr2");
        CHECK(bns->anns[0].is_alt == 1);
        CHECK(bns->anns[1].is_alt == 1);
        CHECK(bns->anns[2].is_alt == 0);
    }
    SUBCASE("a bare name after a header line") {
        auto bns = load("@HD\tVN:1.6\nchr2");
        CHECK(bns->anns[0].is_alt == 0);
        CHECK(bns->anns[1].is_alt == 1);
    }
    SUBCASE("a header line at the end of the file flags nothing") {
        auto bns = load("chr1\n@CO\tchr2");
        CHECK(bns->anns[0].is_alt == 1);
        CHECK(bns->anns[1].is_alt == 0);
    }
    SUBCASE("a header name ended by the end of the file flags nothing") {
        auto bns = load("chr1\n@CO");
        CHECK(bns->anns[0].is_alt == 1);
        CHECK(bns->anns[3].is_alt == 0); // "@CO" is a header line, not a name
    }
    SUBCASE("header lines with tabs do not make the file SAM records") {
        auto bns = load("@HD\tVN:1.6\n@CO\tx\nchr2");
        CHECK(bns->anns[1].is_alt == 1);
    }
    SUBCASE("a name of the longest length a contig can carry") {
        auto bns = load("chr1\n" + at_8192);
        CHECK(bns->anns[0].is_alt == 1);
        CHECK(bns->anns[2].is_alt == 1);
    }
    SUBCASE("an overlong name at the end of the file matches nothing") {
        auto bns = load("chr1\n" + longer);
        CHECK(bns->anns[0].is_alt == 1);
        CHECK(bns->anns[2].is_alt == 0); // an 8192-character prefix is not a match
    }
    SUBCASE("an empty file flags nothing") {
        auto bns = load("");
        for (int i = 0; i < 4; ++i) CHECK(bns->anns[i].is_alt == 0);
    }
}

TEST_CASE("bns_restore reads a SAM .alt cut off inside its last QNAME as truncated") {
    // In a .alt of SAM records, a last line with no tab and no final newline is
    // a record cut off inside its QNAME. Its prefix ("chr1" of a lost
    // "chr1_alt" record here) names a primary contig, which must stay primary,
    // and the cut is reported. The complete record before it still counts.
    IndexFixture fx("20 2 11\n0 chr1 (null)\n0 10 0\n0 chr2 (null)\n10 10 0\n", "20 2 0\n");
    fx.dir.write("ref.alt", "chr2\t0\tchr1\t1\t60\t10M\t*\t0\t0\t*\t*\nchr1");
    const std::string prefix = fx.dir.file("ref");
    const int status = bwa_tests::run_in_child([&prefix] {
        bntseq_t *bns = bns_restore(prefix.c_str());
        const int rc = bns == NULL ? 4 : bns->anns[0].is_alt != 0 ? 5 : bns->anns[1].is_alt != 1 ? 6 : 0;
        bns_destroy(bns);
        _exit(rc);
    }, fx.err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);
    CHECK(fx.child_stderr().find("[W::bns_restore] " + fx.dir.file("ref.alt")
                                 + ": the last line has no tab and no final newline")
          != std::string::npos);
}

TEST_CASE("bns_restore does not warn on a SAM .alt whose last line is whole") {
    // The truncation warning is for a last line with no tab only: a complete
    // record with no final newline ends its name at a tab, and a header line
    // is never a name, so neither warns or loses the record's flag.
    IndexFixture fx("20 2 11\n0 chr1 (null)\n0 10 0\n0 chr2 (null)\n10 10 0\n", "20 2 0\n");
    const std::string record = "chr2\t0\tchr1\t1\t60\t10M\t*\t0\t0\t*\t*";
    const std::string prefix = fx.dir.file("ref");
    for (const std::string &alt : {record, record + "\n@CO"}) {
        CAPTURE(alt);
        fx.dir.write("ref.alt", alt);
        const int status = bwa_tests::run_in_child([&prefix] {
            bntseq_t *bns = bns_restore(prefix.c_str());
            const int rc = bns == NULL ? 4 : bns->anns[0].is_alt != 0 ? 5 : bns->anns[1].is_alt != 1 ? 6 : 0;
            bns_destroy(bns);
            _exit(rc);
        }, fx.err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == 0);
        CHECK(fx.child_stderr().find("[W::bns_restore]") == std::string::npos);
    }
}

TEST_CASE("bns_restore fails on a .alt it cannot read") {
    // A read error is not an end of file: the partial name is not looked up
    // and the load fails, as alt_lift_load fails on the same file. A directory
    // in place of the .alt opens but fails its first read (EISDIR).
    IndexFixture fx("20 2 11\n0 chr1 (null)\n0 10 0\n0 chr2 (null)\n10 10 0\n", "20 2 0\n");
    const std::string alt = fx.dir.file("ref.alt"), prefix = fx.dir.file("ref");
    REQUIRE(mkdir(alt.c_str(), 0700) == 0);
    const int status = bwa_tests::run_in_child([&prefix] {
        bntseq_t *bns = bns_restore(prefix.c_str());
        bns_destroy(bns);
        _exit(3);
    }, fx.err.c_str());
    CHECK(rmdir(alt.c_str()) == 0); // TempDir removes regular files only
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    CHECK(fx.child_stderr().find("[bns_restore] Error reading " + alt + ": ") != std::string::npos);
}

TEST_CASE("bns_alt_path: the .alt path bns_restore and --alt-project both read") {
    // bns_restore reads the ALT names from this path and main_mem loads the lift
    // table from it, so the two cannot name different files.
    char out[64];
    bns_alt_path(out, sizeof(out), "idx/ref.fa");
    CHECK(std::string(out) == "idx/ref.fa.alt");
}

}  // TEST_SUITE
