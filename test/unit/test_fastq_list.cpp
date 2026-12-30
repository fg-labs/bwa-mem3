// test/unit/test_fastq_list.cpp
//
// The --fastq-list manifest reader (src/fastq_list.cpp). The rows, @RG lines
// and messages expected below are written out by hand from the format's rules;
// the header is also compared with what -R's own code makes of the same text.

#include "doctest/doctest.h"
#include "../../src/bwa.h"
#include "../../src/bwamem.h"
#include "../../src/fastq_list.h"
#include "stderr_capture.h"
#include "temp_dir.h"

#include <signal.h>
#include <stdlib.h>
#include <string>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <vector>

namespace {

typedef std::vector<std::string> strings;

// What fastq_list_read made of a manifest. `err` has the manifest's own path
// cut from its front, so "" is success and ":2: ..." an error on line 2.
struct result {
    bool ok;
    fastq_list_t list;
    std::string err;
};

// Content that a read replaces on success and leaves alone on an error.
fastq_list_t old_list()
{
    fastq_list_t list;
    list.rows.push_back(fastq_list_row_t{7, "old.fq", "", "old"});
    list.rg_lines.push_back("@RG\tID:old");
    list.n_samples = -1;
    return list;
}

result read_path(const std::string &path)
{
    result r;
    r.list = old_list();
    r.ok = fastq_list_read(path.c_str(), &r.list, &r.err);
    if (!r.ok) {
        REQUIRE(r.err.compare(0, path.size(), path) == 0);
        r.err.erase(0, path.size());
    }
    return r;
}

result read_text(const std::string &text)
{
    const bwa_tests::TempDir dir;
    dir.write("m.csv", text);
    return read_path(dir.file("m.csv"));
}

// Reads `text`, which must fail with exactly `err` and leave the list alone.
void check_error(const std::string &text, const std::string &err)
{
    CAPTURE(text);
    const result r = read_text(text);
    CHECK_FALSE(r.ok);
    CHECK(r.err == err);
    REQUIRE(r.list.rows.size() == 1);
    CHECK(r.list.rows[0].read1 == "old.fq");
    CHECK(r.list.rg_lines == strings{"@RG\tID:old"});
    CHECK(r.list.n_samples == -1);
}

void check_row(const fastq_list_row_t &row, int line, const std::string &read1, const std::string &read2,
               const std::string &rg_id)
{
    CHECK(row.line == line);
    CHECK(row.read1 == read1);
    CHECK(row.read2 == read2);
    CHECK(row.rg_id == rg_id);
}

}  // namespace

TEST_SUITE("unit/fastq_list") {

TEST_CASE("fastq_list: ReadGroup rows, one file or two") {
    const result r = read_text("ReadGroup,Read1File,Read2File\n"
                               "@RG\\tID:a\\tSM:s1,a_1.fq.gz,a_2.fq.gz\n"
                               "@RG\tID:b\tSM:s2\\tLB:l,/data/b 1.fq,\n"
                               "@RG\\tID:c,c.fq,\n");
    REQUIRE(r.err == "");
    REQUIRE(r.list.rows.size() == 3);
    check_row(r.list.rows[0], 2, "a_1.fq.gz", "a_2.fq.gz", "a");
    check_row(r.list.rows[1], 3, "/data/b 1.fq", "", "b");
    check_row(r.list.rows[2], 4, "c.fq", "", "c");
    CHECK(r.list.rg_lines == strings{"@RG\tID:a\tSM:s1", "@RG\tID:b\tSM:s2\tLB:l", "@RG\tID:c"});
    CHECK(r.list.n_samples == 2);
}

TEST_CASE("fastq_list: the example in the DRAGEN documentation, with its spaces") {
    const result r = read_text("RGID,RGSM,RGLB,Lane,Read1File,Read2File\n"
                               "CACACTGA.1,RDSR181520,UnknownLibrary,1,/staging/RDSR181520_S1_L001_R1_001.fastq, "
                               "/staging/RDSR181520_S1_L001_R2_001.fastq\n"
                               "AGAACGGA.1,RDSR181521,UnknownLibrary,1,/staging/RDSR181521_S2_L001_R1_001.fastq, "
                               "/staging/RDSR181521_S2_L001_R2_001.fastq\n");
    REQUIRE(r.err == "");
    REQUIRE(r.list.rows.size() == 2);
    check_row(r.list.rows[0], 2, "/staging/RDSR181520_S1_L001_R1_001.fastq",
              "/staging/RDSR181520_S1_L001_R2_001.fastq", "CACACTGA.1");
    check_row(r.list.rows[1], 3, "/staging/RDSR181521_S2_L001_R1_001.fastq",
              "/staging/RDSR181521_S2_L001_R2_001.fastq", "AGAACGGA.1");
    CHECK(r.list.rg_lines == strings{"@RG\tID:CACACTGA.1\tSM:RDSR181520\tLB:UnknownLibrary",
                                     "@RG\tID:AGAACGGA.1\tSM:RDSR181521\tLB:UnknownLibrary"});
    CHECK(r.list.n_samples == 2);
}

TEST_CASE("fastq_list: RG<tag> columns put ID first, then file order, and skip empty cells") {
    const result r = read_text("RGsm,RGXY,RGID,Read1File,RGz1\n"
                               "s,x,a,a.fq,z\n"
                               ",x,b,b.fq,\n");
    REQUIRE(r.err == "");
    REQUIRE(r.list.rows.size() == 2);
    check_row(r.list.rows[0], 2, "a.fq", "", "a");
    check_row(r.list.rows[1], 3, "b.fq", "", "b");
    CHECK(r.list.rg_lines == strings{"@RG\tID:a\tsm:s\tXY:x\tz1:z", "@RG\tID:b\tXY:x"});
}

TEST_CASE("fastq_list: other columns are ignored, repeated or unnamed") {
    const result r = read_text("Lane,Read1File,,Lane,RGID,,my Read,R1\n1,a.fq,2,3,a,4,5,6\n");
    REQUIRE(r.err == "");
    REQUIRE(r.list.rows.size() == 1);
    check_row(r.list.rows[0], 2, "a.fq", "", "a");
    CHECK(r.list.rg_lines == strings{"@RG\tID:a"});
}

TEST_CASE("fastq_list: byte-order mark, CRLF, blank lines and no final newline") {
    const result r = read_text("\xef\xbb\xbf\r\n"
                               "Read1File,RGID\r\n"
                               "\r\n"
                               "a.fq,\"a\"\r\n"
                               " \t\n"
                               "\xef\xbb\xbf_b.fq,b");   // a mark is one only at the start of the file
    REQUIRE(r.err == "");
    REQUIRE(r.list.rows.size() == 2);
    check_row(r.list.rows[0], 4, "a.fq", "", "a");
    check_row(r.list.rows[1], 6, "\xef\xbb\xbf_b.fq", "", "b");
    CHECK(read_text("\xef\xbb\xbfRead1File,RGID\na.fq,a\n").err == "");
}

TEST_CASE("fastq_list: blanks are trimmed around a field but not in quotes") {
    const result r = read_text(" Read1File\t, \"Read2File\" , RGID,\"RGDS\"\n"
                               " a 1.fq ,\t\" a,2.fq \" , a , \"say \"\"hi\"\"\"\n"
                               "b\"1\".fq,   ,b,\"\"\n");
    REQUIRE(r.err == "");
    REQUIRE(r.list.rows.size() == 2);
    check_row(r.list.rows[0], 2, "a 1.fq", " a,2.fq ", "a");
    check_row(r.list.rows[1], 3, "b\"1\".fq", "", "b");
    CHECK(r.list.rg_lines == strings{"@RG\tID:a\tDS:say \"hi\"", "@RG\tID:b"});
}

TEST_CASE("fastq_list: rows of one read group share its line, placed at its first row") {
    const result r = read_text("ReadGroup,Read1File\n"
                               "@RG\\tID:a\\tSM:s,a1.fq\n"
                               "@RG\\tID:b\\tSM:s,b.fq\n"
                               "@RG\\tID:a\\tSM:s,a2.fq\n");
    REQUIRE(r.err == "");
    REQUIRE(r.list.rows.size() == 3);
    check_row(r.list.rows[2], 4, "a2.fq", "", "a");
    CHECK(r.list.rg_lines == strings{"@RG\tID:a\tSM:s", "@RG\tID:b\tSM:s"});
}

TEST_CASE("fastq_list: n_samples counts distinct SM values and not read groups without one") {
    CHECK(read_text("Read1File,RGID,RGSM\na,1,x\nb,2,y\nc,3,x\nd,4,\n").list.n_samples == 2);
    CHECK(read_text("Read1File,ReadGroup\na,@RG\\tID:1\\tSM:\\tLB:x\n").list.n_samples == 0);
    CHECK(read_text("Read1File,ReadGroup\na,@RG\\tID:1\\tDS:xSM:y\n").list.n_samples == 0);
}

TEST_CASE("fastq_list: a ReadGroup gives the ID and the header that -R gives") {
    const struct { const char *text, *id, *header; } cases[] = {
        {"@RG\\tID:a b\\tSM:s", "a b", "@RG\tID:a b\tSM:s"},
        {"@RG\\tID:run\\1\\tSM:s", "run", "@RG\tID:run\tSM:s"},   // an unknown escape is dropped
        {"@RG\\tID:a\\tID:b\\tjunk", "a", "@RG\tID:a\tID:b\tjunk"},
    };
    for (const auto &c : cases) {
        CAPTURE(c.text);
        const result r = read_text("ReadGroup,Read1File\n" + std::string(c.text) + ",a.fq\n");
        REQUIRE(r.err == "");
        REQUIRE(r.list.rg_lines.size() == 1);
        CHECK(r.list.rows[0].rg_id == c.id);
        CHECK(r.list.rg_lines[0] == c.header);   // bwa_insert_header leaves it as it is
        char *hdr = bwa_insert_header(r.list.rg_lines[0].c_str(), NULL);
        CHECK(std::string(hdr) == c.header);

        mem_opt_t *opt = mem_opt_init();
        char *rg_line = mem_opt_set_rg(opt, c.text);
        REQUIRE(rg_line != NULL);
        char *opt_hdr = bwa_insert_header(rg_line, NULL);
        CHECK(r.list.rows[0].rg_id == opt->rg_id);
        CHECK(std::string(hdr) == opt_hdr);
        free(opt_hdr);
        free(rg_line);
        free(opt);
        free(hdr);
    }
}

TEST_CASE("fastq_list: a FASTQ is not opened, so a FIFO or a missing file is accepted") {
    const bwa_tests::TempDir dir;
    const std::string fifo = dir.file("r.fifo");
    REQUIRE(mkfifo(fifo.c_str(), 0600) == 0);
    dir.write("m.csv", "Read1File,Read2File,RGID\n" + fifo + ",/dev/fd/63,a\nd/x://y,a:b//c,b\n");
    const result r = read_path(dir.file("m.csv"));   // opening the FIFO would block here
    REQUIRE(r.err == "");
    REQUIRE(r.list.rows.size() == 2);
    check_row(r.list.rows[0], 2, fifo, "/dev/fd/63", "a");
    check_row(r.list.rows[1], 3, "d/x://y", "a:b//c", "b");   // paths, though they look a little like URLs
}

// The text is in the pipe and the write end closed before the read, so a reader
// that opened or read it a second time would fail here rather than hang.
TEST_CASE("fastq_list: the manifest itself may be a pipe") {
    const std::string text = "Read1File,RGID\na.fq,a\n";
    int fds[2];
    REQUIRE(pipe(fds) == 0);
    const ssize_t written = write(fds[1], text.data(), text.size());
    close(fds[1]);
    const result r = read_path("/dev/fd/" + std::to_string(fds[0]));
    close(fds[0]);
    REQUIRE(written == (ssize_t) text.size());
    REQUIRE(r.err == "");
    REQUIRE(r.list.rows.size() == 1);
    check_row(r.list.rows[0], 2, "a.fq", "", "a");
}

// A FASTQ given by mistake must not be read to its end. The writer can finish
// only if the reader takes in far more than any pipe or stdio buffer; when the
// reader stops early, closing the read end ends the write.
TEST_CASE("fastq_list: a bad first line is reported without reading the rest") {
    const std::string text = "@read1\n" + std::string(4 << 20, 'A');
    int fds[2];
    REQUIRE(pipe(fds) == 0);
    void (*const on_sigpipe)(int) = signal(SIGPIPE, SIG_IGN);
    bool wrote_all = false;
    std::thread writer([&] {
        wrote_all = write(fds[1], text.data(), text.size()) == (ssize_t) text.size();
        close(fds[1]);
    });
    fastq_list_t list;
    std::string err;
    const std::string path = "/dev/fd/" + std::to_string(fds[0]);
    fastq_list_read(path.c_str(), &list, &err);
    close(fds[0]);
    writer.join();   // before any check that can throw
    signal(SIGPIPE, on_sigpipe);
    CHECK(err == path + ":1: no Read1File column");
    CHECK_FALSE(wrote_all);
}

TEST_CASE("fastq_list: prints nothing") {
    bwa_tests::StderrCapture capture;
    const bool good = read_text("Read1File,RGID\na.fq,a\n").ok;
    const bool bad_row = read_text("Read1File,RGID\na.fq\n").ok;
    const bool bad_read_group = read_text("Read1File,ReadGroup\na.fq,ID:a\n").ok;
    CHECK(capture.text() == "");
    CHECK(good);
    CHECK_FALSE(bad_row);
    CHECK_FALSE(bad_read_group);
}

TEST_CASE("fastq_list: errors in the file as a whole") {
    const bwa_tests::TempDir dir;
    CHECK(read_path(dir.file("none.csv")).err == ": cannot open the file: No such file or directory");
    CHECK(read_path(dir.path()).err == ": cannot read the file: Is a directory");
    for (const char *text : {"", "\n \r\n", "\xef\xbb\xbf"}) check_error(text, ": no line of column names");
    check_error("Read1File,RGID\n\n", ": no rows after the column names");
}

TEST_CASE("fastq_list: errors in a line's fields") {
    const std::string head = "Read1File,RGID\n";
    check_error(head + std::string("a\0b,a\n", 6), ":2: the line has a NUL byte");
    for (const char *line : {"a.fq,\"a\n", "\"a\nb.fq\",a\n", "a.fq,\"", "a.fq,\"a\"\""})
        check_error(head + line, ":2: a quoted field is not closed on its line");
    check_error(head + "\"a\" b,a\n", ":2: text after a closing quote; write a quote as \"\"");
    check_error(head + "a.fq\n", ":2: the row has 1 fields and the header has 2");
    check_error(head + "a.fq,a\nb.fq,b,\n", ":3: the row has 3 fields and the header has 2");
}

TEST_CASE("fastq_list: errors in the column names") {
    check_error("\nRGID,Lane\n", ":2: no Read1File column");
    for (const char *name : {"Read1File", "Read2File", "RGID", "RGSM"})
        check_error("Read1File,Read2File,RGID,RGSM," + std::string(name) + "\n",
                    ":1: column '" + std::string(name) + "' appears twice");
    check_error("Read1File,ReadGroup, ReadGroup\n", ":1: column 'ReadGroup' appears twice");
    for (const char *names : {"Read1File\n", "Read1File,RGSM\n", "Read1File,ReadGroup,RGID\n",
                              "Read1File,ReadGroup,RGSM\n"})
        check_error(names, ":1: give the read group in a ReadGroup column, or in RGID and other RG columns, and not "
                           "in both");
    // The last is quoted, so its space is part of the name.
    for (const char *name : {"read2file", "Read2file", "Read3File", "Reads", "RG", "RGIDX", "RG1a", "RGa-", "rgSM",
                             " Read2File"})
        check_error("Read1File,RGID,\"" + std::string(name) + "\"\n",
                    ":1: unknown column '" + std::string(name) + "'; use Read1File, Read2File, ReadGroup, or RG and a "
                    "two-character tag (RGID, RGSM), or rename it");
}

TEST_CASE("fastq_list: errors in a row's files") {
    const std::string head = "RGID,Read1File,Read2File\n";
    check_error(head + ",,\n", ":2: Read1File is empty");
    for (const char *path : {"-", "<cat a.fq", "http://h/a.fq", "https://h/a.fq", "S3://b/a.fq"}) {
        const std::string why = "File '" + std::string(path)
                                + "' is standard input, a '<command' or a URL; give the path of a file";
        check_error(head + "a, " + path + ",\n", ":2: Read1" + why);
        check_error(head + "a,a.fq," + path + "\n", ":2: Read2" + why);
    }
    check_error(head + "a,a.fq, a.fq\n", ":2: Read2File 'a.fq' is already used on line 2");
    check_error(head + "a,1.fq,2.fq\nb,3.fq,\nc,2.fq,\n", ":4: Read1File '2.fq' is already used on line 2");
    check_error(head + "a,1.fq,2.fq\nb,3.fq,2.fq\n", ":3: Read2File '2.fq' is already used on line 2");
    check_error(head + "a,1.fq,2.fq\nb,3.fq,1.fq\n", ":3: Read2File '1.fq' is already used on line 2");
}

TEST_CASE("fastq_list: errors in a read group") {
    const std::string head = "Read1File,ReadGroup\na.fq,";
    check_error(head + "\n", ":2: ReadGroup '': the read group line is not started with @RG");
    check_error(head + "@RG\\tSM:a\n", ":2: ReadGroup '@RG\\tSM:a': no ID at the read group line");
    check_error(head + "@RG\\tID:\\tSM:a\n", ":2: ReadGroup '@RG\\tID:\\tSM:a': empty ID at the read group line");
    // In turn: \\1, \\n, \n with a second @RG, \r, and a carriage return.
    for (const char *cell : {"@RG\\tID:run\\\\1", "@RG\\tID:a\\tSM:s\\\\n", "@RG\\tID:a\\n@RG\\tID:b",
                             "@RG\\tID:a\\tSM:s\\r", "@RG\\tID:a\rb"})
        check_error(head + cell + "\n", ":2: ReadGroup '" + std::string(cell)
                                            + "' has a line break, or a backslash left after unescaping; remove it");

    const std::string tags = "Read1File,RGID,RGSM\na.fq,";
    check_error(tags + ",s\n", ":2: RGID is empty");
    for (const char *value : {"a\tb", "a\rb", "a\\tb", "C:\\x"}) {
        const std::string why = " '" + std::string(value) + "' has a tab, a carriage return or a backslash; remove it";
        check_error(tags + value + ",s\n", ":2: RGID" + why);
        check_error(tags + "a," + value + "\n", ":2: RGSM" + why);
    }

    const std::string longest(255, 'x'), too_long(256, 'x');
    const result r = read_text(tags + longest + ",s\n");
    REQUIRE(r.err == "");
    CHECK(r.list.rows[0].rg_id == longest);
    check_error(tags + too_long + ",s\n", ":2: RGID '" + too_long + "': @RG:ID is longer than 255 characters");
}

TEST_CASE("fastq_list: one ID with two read groups is an error") {
    const std::string why = " whose read group is written differently; make them the same or change one ID";
    check_error("Read1File,RGID,RGSM\na.fq,a,s\nb.fq,b,s\nc.fq,a,t\n",
                ":4: read group ID 'a' is also that of line 2," + why);
    // -R drops an escape it does not know, so both IDs become "run".
    check_error("Read1File,ReadGroup\na.fq,@RG\\tID:run\\1\nb.fq,@RG\\tID:run\\2\n",
                ":3: read group ID 'run' is also that of line 2," + why);
}

}  // TEST_SUITE("unit/fastq_list")
