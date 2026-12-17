// Unit tests for bns_restore_core's handling of malformed .ann/.amb headers and
// of long .ann comment lines, and for bns_alt_path, the .alt path it reads.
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
                               "rebuild it with `bwa-mem3 index --force`\n";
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
                                            (gone + ".amb").c_str(), amb, alt);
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
    bns = bns_restore_metadata_fp(fx.ann.c_str(), ann, fx.amb.c_str(), amb, nullptr);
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
    // Own each load, so a failed REQUIRE still releases it.
    struct BnsFree {
        void operator()(bntseq_t *b) const { bns_destroy(b); }
    };
    std::unique_ptr<bntseq_t, BnsFree> bns(bns_restore(fx.dir.file("ref").c_str()));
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

TEST_CASE("bns_alt_path: the .alt path bns_restore and --alt-project both read") {
    // bns_restore reads the ALT names from this path and main_mem loads the lift
    // table from it, so the two cannot name different files.
    char out[64];
    bns_alt_path(out, sizeof(out), "idx/ref.fa");
    CHECK(std::string(out) == "idx/ref.fa.alt");
}

}  // TEST_SUITE
