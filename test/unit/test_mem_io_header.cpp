// test/unit/test_mem_io_header.cpp
//
// The edges of the -R read-group line (mem_opt_set_rg), the index header sidecar
// lookup (bwa_load_hdr_from_index) and the order of the SAM text header
// (bwa_print_sam_hdr2) that the end-to-end scripts do not reach. The common
// cases are covered elsewhere: -R with literal TABs end to end by
// test/meth_rg_header_test.sh, the escape expansion by
// test/header_insert_test.cpp, ref.fa -> ref.dict and .hdr over .dict by
// test/regression/header_parity.sh and test/index_alt_sidecar_warn_test.sh,
// and the @HD/@SQ precedence rules by test_sam_hdr_emit.cpp.
//
//   - mem_opt_set_rg (bwa_rg_parse): the line must start with "@RG" and carry
//     "\tID:"; the ID (up to the next TAB or newline, 1 to 255 characters)
//     becomes the options' rg_id, the RG:Z value of every record written with
//     them; a bad line returns NULL, clears the ID (bwa's model) and prints the
//     reason under the [E::bwa_set_rg] prefix -R has always used.
//   - bwa_load_hdr_from_index (src/bwa.cpp header comment): "<prefix>.hdr" if it
//     exists, else "<baseprefix>.dict", where baseprefix drops a trailing ".gz"
//     and then the basename's last dotted suffix; a leading UTF-8 byte-order
//     mark skipped and carriage returns removed, then lines that do not start
//     with "@" dropped and trailing newlines removed; NULL when no line starts
//     with "@" (an empty file included), and a .hdr that gives NULL still
//     hides the .dict. Dropped comment and blank lines are silent; one warning
//     per file names a dropped line that starts with "@" after leading spaces,
//     tabs or byte-order-mark bytes, and a non-blank .hdr with no "@" line that
//     hides an existing .dict; a read error warns and gives NULL. An @HD is
//     kept from a .hdr and dropped from a .dict.
//   - bwa_print_sam_hdr2: @HD, the @SQ block, the sidecar's other lines, the
//     -H/-R lines, then @PG; a failed write of the header is fatal and names
//     the output (out_name, "-" when NULL), as a failed record write does,
//     also when the write returned its full length but left the stream's
//     error flag set.

#include "doctest/doctest.h"
#include "run_in_child.h"
#include "stderr_capture.h"
#include "temp_dir.h"

#include "bwa.h"
#include "bwamem.h"

#include <algorithm>
#include <cerrno>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <sys/stat.h>
#include <unistd.h>

// The @PG line main() builds (src/bwa.cpp defines it; bwa.h does not declare it).
extern char *bwa_pg;

namespace {

// Restores the process globals these functions read or write.
struct GlobalsGuard {
    int verbose;
    char *pg;
    GlobalsGuard() : verbose(bwa_verbose), pg(bwa_pg) {}
    ~GlobalsGuard() {
        bwa_verbose = verbose;
        bwa_pg = pg;
    }
};

// mem_opt_set_rg's returned line ("<null>" for NULL) and the ID it left on opt.
std::string set_rg(mem_opt_t *opt, const std::string &arg, std::string *id) {
    bwa_tests::QuietStderr quiet;  // a refused line is reported on stderr
    char *line = mem_opt_set_rg(opt, arg.c_str());
    std::string out = line ? line : "<null>";
    free(line);
    *id = opt->rg_id;
    return out;
}

std::string load_sidecar(const std::string &prefix) {
    char *s = bwa_load_hdr_from_index(prefix.c_str());
    std::string out = s ? s : "<null>";
    free(s);
    return out;
}

// load_sidecar, also returning what the loader wrote to stderr in *err.
std::string load_sidecar(const std::string &prefix, std::string *err) {
    bwa_tests::StderrCapture cap;
    std::string out = load_sidecar(prefix);
    *err = cap.text();
    return out;
}

}  // namespace

TEST_CASE("mem_io header: -R sets the read-group line and the RG:Z ID"
          * doctest::test_suite("unit/mem_io")) {
    GlobalsGuard guard;
    mem_opt_t *opt = mem_opt_init();
    std::string id;

    SUBCASE("ID is not the first field, and ends at the line's end") {
        CHECK(set_rg(opt, "@RG\\tSM:s\\tID:last", &id) == "@RG\tSM:s\tID:last");
        CHECK(id == "last");
    }
    SUBCASE("a 255-character ID is accepted, 256 is refused") {
        const std::string id255(255, 'x');
        CHECK(set_rg(opt, "@RG\tID:" + id255, &id) == "@RG\tID:" + id255);
        CHECK(id == id255);
        CHECK(set_rg(opt, "@RG\tID:" + id255 + "y", &id) == "<null>");
        CHECK(id == "");
    }
    SUBCASE("refused lines clear the previous ID") {
        REQUIRE(set_rg(opt, "@RG\tID:keep", &id) == "@RG\tID:keep");
        CHECK(set_rg(opt, "RG\tID:x", &id) == "<null>");
        CHECK(id == "");
        REQUIRE(set_rg(opt, "@RG\tID:keep", &id) == "@RG\tID:keep");
        CHECK(set_rg(opt, "@RG\tSM:no_id", &id) == "<null>");
        CHECK(id == "");
        REQUIRE(set_rg(opt, "@RG\tID:keep", &id) == "@RG\tID:keep");
        CHECK(set_rg(opt, "@CO\tID:x", &id) == "<null>");
        CHECK(id == "");
    }
    SUBCASE("a one-character ID is accepted") {
        CHECK(set_rg(opt, "@RG\tID:a", &id) == "@RG\tID:a");
        CHECK(id == "a");
    }
    SUBCASE("only the first ID is checked: a later @RG line with an empty ID is kept") {
        CHECK(set_rg(opt, "@RG\\tID:a\\n@RG\\tID:\\tSM:y", &id) == "@RG\tID:a\n@RG\tID:\tSM:y");
        CHECK(id == "a");
    }
    SUBCASE("an empty ID is refused, before a TAB, a newline or the end") {
        bwa_verbose = 1;  // the refusal is reported at -v 1 and above
        for (const char *arg : {"@RG\\tID:\\tSM:x", "@RG\tSM:x\tID:", "@RG\tID:\n@CO\tx"}) {
            CAPTURE(arg);
            REQUIRE(set_rg(opt, "@RG\tID:keep", &id) == "@RG\tID:keep");
            // Captured here rather than through set_rg(), whose QuietStderr
            // would hide which refusal fired.
            bwa_tests::StderrCapture cap;
            char *line = mem_opt_set_rg(opt, arg);
            const std::string err = cap.text();
            CHECK(line == nullptr);
            free(line);
            CHECK(std::string(opt->rg_id) == "");
            CHECK(err == "[E::bwa_set_rg] empty ID at the read group line -- give -R a "
                         "non-empty ID, e.g. '@RG\\tID:sample1'\n");
        }
    }
    SUBCASE("a refused line prints -R's message") {
        bwa_verbose = 1;  // reported at -v 1 and above
        const struct { const char *arg, *msg; } cases[] = {
            {"RG\tID:x", "[E::bwa_set_rg] the read group line is not started with @RG\n"},
            {"@RG\tSM:no_id", "[E::bwa_set_rg] no ID at the read group line\n"},
        };
        for (const auto &c : cases) {
            CAPTURE(c.arg);
            bwa_tests::StderrCapture cap;
            char *line = mem_opt_set_rg(opt, c.arg);
            const std::string err = cap.text();
            CHECK(line == nullptr);
            free(line);
            CHECK(err == c.msg);
        }
        const std::string id256(256, 'x');
        bwa_tests::StderrCapture cap;
        char *long_line = mem_opt_set_rg(opt, ("@RG\tID:" + id256).c_str());
        CHECK(long_line == nullptr);
        free(long_line);
        CHECK(cap.text() == "[E::bwa_set_rg] @RG:ID is longer than 255 characters\n");
    }
    SUBCASE("bwa_rg_parse prints nothing and names the reason") {
        bwa_verbose = 3;
        char rid[BWA_RG_ID_SIZE];
        const char *why = "unset";
        bwa_tests::StderrCapture cap;
        char *line = bwa_rg_parse("@RG\\tID:a\\tSM:b", rid, &why);
        CHECK(std::string(line ? line : "<null>") == "@RG\tID:a\tSM:b");
        free(line);
        CHECK(std::string(rid) == "a");
        CHECK(why == nullptr);
        CHECK(bwa_rg_parse("@RG\tSM:b", rid, &why) == nullptr);
        CHECK(std::string(rid) == "");
        CHECK(std::string(why) == "no ID at the read group line");
        CHECK(cap.text() == "");
    }
    free(opt);
}

TEST_CASE("mem_io header: the index sidecar is <prefix>.hdr or else <baseprefix>.dict"
          * doctest::test_suite("unit/mem_io")) {
    GlobalsGuard guard;
    bwa_verbose = 3;  // the default, at which the loader's warnings print
    bwa_tests::TempDir dir;
    const std::string d = dir.path() + "/";
    const std::string warn = "[W::bwa_load_hdr_from_index]";
    std::string err;

    SUBCASE(".hdr: CRs and trailing newlines removed") {
        dir.write("ref.fa.hdr", "@HD\tVN:1.6\r\n@SQ\tSN:a\tLN:5\r\n@CO\tc\n\n\n");
        CHECK(load_sidecar(d + "ref.fa") == "@HD\tVN:1.6\n@SQ\tSN:a\tLN:5\n@CO\tc");
    }
    SUBCASE(".dict when there is no .hdr: a trailing .gz, then the last suffix, replaced") {
        dir.write("ref.dict", "@SQ\tSN:d\tLN:9\n");
        CHECK(load_sidecar(d + "ref.fasta.gz") == "@SQ\tSN:d\tLN:9");
        // A basename with no suffix keeps it whole: ref -> ref.dict.
        CHECK(load_sidecar(d + "ref") == "@SQ\tSN:d\tLN:9");
    }
    SUBCASE("an @HD is kept from a .hdr and dropped from a .dict, wherever it sits") {
        const std::string sq = "@SQ\tSN:a\tLN:5\tM5:x\n@SQ\tSN:b\tLN:6";
        for (const std::string &text :
             {"@HD\tVN:1.6\n" + sq + "\n", sq + "\n@HD\tVN:1.6\tSO:unsorted\n",
              "@HD\tVN:1.6\n" + sq + "\n@HD\tVN:1.5\tGO:query\n",
              std::string("@SQ\tSN:a\tLN:5\tM5:x\n@HD\tVN:1.6\r\n@SQ\tSN:b\tLN:6")}) {
            CAPTURE(text);
            dir.write("ref.dict", text);
            CHECK(load_sidecar(d + "ref.fa", &err) == sq);
            CHECK(err == "");
        }
        // The control: the same @HD in a .hdr is the caller's to place.
        dir.write("ref.fa.hdr", "@HD\tVN:1.6\n" + sq + "\n");
        CHECK(load_sidecar(d + "ref.fa", &err) == "@HD\tVN:1.6\n" + sq);
        CHECK(err == "");
    }
    SUBCASE("only the @HD record type goes from a .dict") {
        dir.write("ref.dict", "@HD\tVN:1.6\n@HDX\tVN:1.6\n@CO\t@HD\tVN:1.6\n");
        CHECK(load_sidecar(d + "ref.fa") == "@HDX\tVN:1.6\n@CO\t@HD\tVN:1.6");
    }
    SUBCASE("a .dict with nothing but an @HD is none") {
        dir.write("ref.dict", "@HD\tVN:1.6\n");
        CHECK(load_sidecar(d + "ref.fa", &err) == "<null>");
        CHECK(err == "");
    }
    SUBCASE("only the last dotted suffix goes") {
        dir.write("GRCh38.dict", "@CO\tG");
        CHECK(load_sidecar(d + "GRCh38.p14") == "@CO\tG");
        CHECK(load_sidecar(d + "GRCh38.p14.fa") == "<null>");  // GRCh38.p14.dict
    }
    SUBCASE("a line that does not start with @ is dropped, silently") {
        dir.write("ref.fa.hdr", "# made by a tool\n@SQ\tSN:a\tLN:5\n\n #@CO x\n@CO\tc\ntail");
        CHECK(load_sidecar(d + "ref.fa", &err) == "@SQ\tSN:a\tLN:5\n@CO\tc");
        CHECK(err == "");
    }
    SUBCASE("CRs are removed before the @ test: a CR-led line is kept") {
        dir.write("ref.fa.hdr", "\r@CO\tx\r\n@SQ\tSN:a\tLN:5\r\n");
        CHECK(load_sidecar(d + "ref.fa") == "@CO\tx\n@SQ\tSN:a\tLN:5");
    }
    SUBCASE("a UTF-8 byte-order mark at the start is skipped") {
        dir.write("ref.fa.hdr", "\xEF\xBB\xBF@HD\tVN:1.6\n@SQ\tSN:a\tLN:5\n");
        CHECK(load_sidecar(d + "ref.fa", &err) == "@HD\tVN:1.6\n@SQ\tSN:a\tLN:5");
        CHECK(err == "");
        // Only there: a BOM is no part of a sidecar made of just the BOM.
        dir.write("ref.fa.hdr", "\xEF\xBB\xBF");
        CHECK(load_sidecar(d + "ref.fa", &err) == "<null>");
        CHECK(err == "");
    }
    SUBCASE("a dropped line that starts with @ after leading blanks warns, once per file") {
        dir.write("ref.fa.hdr",
                  "# c\n@SQ\tSN:a\tLN:5\n  @SQ\tSN:b\tLN:6\n\t@CO\tx\n\xEF\xBB\xBF@CO\ty\n@CO\tz\n");
        CHECK(load_sidecar(d + "ref.fa", &err) == "@SQ\tSN:a\tLN:5\n@CO\tz");
        CHECK(err.find(warn + " dropped 3 line(s) of the index header sidecar '" + d + "ref.fa.hdr'")
              != std::string::npos);
        CHECK(err.find("(first: line 3)") != std::string::npos);
        CHECK(std::count(err.begin(), err.end(), '\n') == 1);
        // Not below the default verbosity's warning level.
        bwa_verbose = 1;
        CHECK(load_sidecar(d + "ref.fa", &err) == "@SQ\tSN:a\tLN:5\n@CO\tz");
        CHECK(err == "");
    }
    SUBCASE("an empty sidecar is none") {
        dir.write("ref.fa.hdr", "\n\n");
        CHECK(load_sidecar(d + "ref.fa", &err) == "<null>");
        CHECK(err == "");
    }
    SUBCASE("a sidecar with no @ line is none") {
        dir.write("ref.fa.hdr", "# c\n");
        CHECK(load_sidecar(d + "ref.fa", &err) == "<null>");
        CHECK(err == "");  // nothing is hidden: there is no .dict
        // Such a .hdr still hides the .dict, as an empty one does, and says so.
        dir.write("ref.dict", "@SQ\tSN:d\tLN:9\n");
        CHECK(load_sidecar(d + "ref.fa", &err) == "<null>");
        CHECK(err.find(warn + " the index header sidecar '" + d + "ref.fa.hdr' has no line") != std::string::npos);
        CHECK(err.find("'" + d + "ref.dict' is not read") != std::string::npos);
        // An empty one hides it silently, as before.
        dir.write("ref.fa.hdr", "\n\n");
        CHECK(load_sidecar(d + "ref.fa", &err) == "<null>");
        CHECK(err == "");
        // The control: with the .hdr gone, the same prefix reads the .dict.
        REQUIRE(unlink(dir.file("ref.fa.hdr").c_str()) == 0);
        CHECK(load_sidecar(d + "ref.fa") == "@SQ\tSN:d\tLN:9");
        // A .dict with no @ line names no other file to hide.
        dir.write("ref.dict", "# c\n");
        CHECK(load_sidecar(d + "ref.fa", &err) == "<null>");
        CHECK(err == "");
        // A .hdr made only of malformed records warns about them and about the
        // .dict it hides.
        dir.write("ref.dict", "@SQ\tSN:d\tLN:9\n");
        dir.write("ref.fa.hdr", "  @SQ\tSN:a\tLN:5\n");
        CHECK(load_sidecar(d + "ref.fa", &err) == "<null>");
        CHECK(err.find(warn + " dropped 1 line(s) of the index header sidecar") != std::string::npos);
        CHECK(err.find("'" + d + "ref.dict' is not read") != std::string::npos);
        CHECK(std::count(err.begin(), err.end(), '\n') == 2);
    }
    SUBCASE("a file shorter than a byte-order mark is read whole") {
        dir.write("ref.fa.hdr", "@");
        CHECK(load_sidecar(d + "ref.fa", &err) == "@");
        CHECK(err == "");
        dir.write("ref.fa.hdr", "@\n");
        CHECK(load_sidecar(d + "ref.fa", &err) == "@");
        dir.write("ref.fa.hdr", "\xEF\xBB");  // a truncated mark: a blank line
        CHECK(load_sidecar(d + "ref.fa", &err) == "<null>");
        CHECK(err == "");
    }
    SUBCASE("a read error warns and gives none, not a partial sidecar") {
        // fopen succeeds on a directory and the first read fails (EISDIR).
        REQUIRE(mkdir(dir.file("ref.fa.hdr").c_str(), 0700) == 0);
        CHECK(load_sidecar(d + "ref.fa", &err) == "<null>");
        CHECK(err.find(warn + " error reading the index header sidecar '" + d + "ref.fa.hdr'")
              != std::string::npos);
        CHECK(rmdir(dir.file("ref.fa.hdr").c_str()) == 0);
    }
}

TEST_CASE("mem_io header: the SAM header orders sidecar lines, then -H/-R lines, then @PG"
          * doctest::test_suite("unit/mem_io")) {
    GlobalsGuard guard;
    bntann1_t anns[2];
    memset(anns, 0, sizeof(anns));
    anns[0].len = 1000;
    anns[0].name = const_cast<char *>("chrA");
    anns[0].anno = const_cast<char *>("");
    anns[1].offset = 1000;
    anns[1].len = 500;
    anns[1].name = const_cast<char *>("chrB");
    anns[1].anno = const_cast<char *>("");
    bntseq_t bns;
    memset(&bns, 0, sizeof(bns));
    bns.l_pac = 1500;
    bns.n_seqs = 2;
    bns.anns = anns;

    std::string pg = "@PG\tID:bwa-mem3\tPN:bwa-mem3\tVN:test\n";
    bwa_pg = const_cast<char *>(pg.c_str());
    // -H '@CO\tone' -H '@CO\ttwo' -R '@RG\tID:g\tSM:s', joined as main_mem does.
    char *hdr = bwa_insert_header("@CO\\tone", NULL);
    hdr = bwa_insert_header("@CO\ttwo", hdr);
    hdr = bwa_insert_header("@RG\tID:g\tSM:s", hdr);
    REQUIRE(hdr != NULL);

    auto emit = [&](const char *sidecar) -> std::string {
        char *buf = NULL;
        size_t len = 0;
        FILE *fp = open_memstream(&buf, &len);
        REQUIRE(fp != NULL);
        bwa_print_sam_hdr2(&bns, sidecar, hdr, fp, NULL, NULL);
        REQUIRE(fclose(fp) == 0);
        std::string text(buf, len);
        free(buf);
        return text;
    };
    // A sidecar with @SQ and another record: its @SQ replace the generated
    // block, its other records follow, before the user's lines.
    CHECK(emit("@SQ\tSN:chrA\tLN:1000\tM5:aa\n@SQ\tSN:chrB\tLN:500\n@CO\tsidecar")
          == "@HD\tVN:1.5\tSO:unsorted\tGO:query\n@SQ\tSN:chrA\tLN:1000\tM5:aa\n@SQ\tSN:chrB\tLN:500\n"
             "@CO\tsidecar\n@CO\tone\n@CO\ttwo\n@RG\tID:g\tSM:s\n" + pg);
    free(hdr);
}

TEST_CASE("mem_io header: a failed header write is fatal and names the output"
          * doctest::test_suite("unit/mem_io")) {
    // A header larger than the output's 4096-byte buffer reaches the
    // descriptor from bwa_print_sam_hdr2 itself, before any record (with
    // BWA_MEM3_OUT_BUFFER=4096, for instance). Portable, unlike /dev/full: a
    // pipe whose reader has gone fails that write with EPIPE once SIGPIPE is
    // ignored.
    GlobalsGuard guard;
    bntann1_t ann;
    memset(&ann, 0, sizeof(ann));
    ann.len = 1000;
    ann.name = const_cast<char *>("chrA");
    ann.anno = const_cast<char *>("");
    bntseq_t bns;
    memset(&bns, 0, sizeof(bns));
    bns.l_pac = 1000;
    bns.n_seqs = 1;
    bns.anns = &ann;
    std::string pg = "@PG\tID:bwa-mem3\tPN:bwa-mem3\tVN:test\n";
    bwa_pg = const_cast<char *>(pg.c_str());
    const std::string co = "@CO\t" + std::string(8192, 'x');

    bwa_tests::TempDir dir;
    const std::string err = dir.file("err.txt");
    auto write_hdr_in_child = [&](const char *out_name) {
        return bwa_tests::run_in_child([&] {
            signal(SIGPIPE, SIG_IGN);
            sigset_t pipe_only;
            sigemptyset(&pipe_only);
            sigaddset(&pipe_only, SIGPIPE);
            if (sigprocmask(SIG_UNBLOCK, &pipe_only, nullptr) != 0) _exit(8);
            int fds[2];
            if (pipe(fds) != 0) _exit(4);
            close(fds[0]);
            FILE *fp = fdopen(fds[1], "w");
            if (fp == NULL) _exit(5);
            if (setvbuf(fp, NULL, _IOFBF, 4096) != 0) _exit(6);
            bwa_print_sam_hdr2(&bns, NULL, co.c_str(), fp, NULL, out_name);
            _exit(9);  // reached only when the header write was not reported
        }, err.c_str());
    };
    auto err_text = [&] {
        FILE *fp = fopen(err.c_str(), "rb");
        REQUIRE(fp != NULL);
        fclose(fp);
        return dir.read("err.txt");
    };
    SUBCASE("an -o path is named") {
        const int st = write_hdr_in_child("out.sam");
        REQUIRE(WIFEXITED(st));
        CHECK(WEXITSTATUS(st) == EXIT_FAILURE);
        CHECK(err_text() == std::string("[bwa_print_sam_hdr2] failed to write SAM output 'out.sam': ")
                                + strerror(EPIPE) + "\n");
    }
    SUBCASE("stdout (NULL) is named \"-\"") {
        const int st = write_hdr_in_child(NULL);
        REQUIRE(WIFEXITED(st));
        CHECK(WEXITSTATUS(st) == EXIT_FAILURE);
        CHECK(err_text() == std::string("[bwa_print_sam_hdr2] failed to write SAM output '-': ")
                                + strerror(EPIPE) + "\n");
    }
    SUBCASE("a write that returns its full length but sets the stream's error flag") {
        // glibc's line-buffered fwrite can take every byte while its flush
        // fails (EFBIG past RLIMIT_FSIZE), leaving only the error flag set;
        // the later flush and close then succeed. Here the flag is set first
        // (a read from a write-only stream) and the header fits the buffer,
        // so fwrite returns the full length and only ferror shows the error.
        const int st = bwa_tests::run_in_child([&] {
            FILE *fp = fopen(dir.file("flag.sam").c_str(), "w");
            if (fp == NULL) _exit(5);
            if (fgetc(fp) != EOF || !ferror(fp)) _exit(6);
            bwa_print_sam_hdr2(&bns, NULL, NULL, fp, NULL, "flag.sam");
            _exit(9);  // reached only when the stream error was not reported
        }, err.c_str());
        REQUIRE(WIFEXITED(st));
        CHECK(WEXITSTATUS(st) == EXIT_FAILURE);
        const std::string want = "[bwa_print_sam_hdr2] failed to write SAM output 'flag.sam': ";
        CHECK(err_text().compare(0, want.size(), want) == 0);
    }
}
