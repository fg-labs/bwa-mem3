// test/unit/test_aln_input.cpp
//
// aln_input_format (src/aln_input.h): which first bytes mem refuses as SAM, BAM
// or CRAM. The accepting cases matter most: valid FASTQ and FASTA whose first
// line is, on its own, a well-formed SAM header line.

#include "doctest/doctest.h"
#include "../../src/aln_input.h"

#include <string>

static std::string detect(const std::string &s, int at_end = 1) {
    const char *f = aln_input_format((const unsigned char *)s.data(), s.size(), at_end);
    return f ? f : "";
}

static const std::string kAln = "r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII";

TEST_CASE("aln_input_format: BAM and CRAM magic" * doctest::test_suite("unit/aln_input")) {
    CHECK(detect(std::string("BAM\1\0\0\0\0", 8)) == "BAM");
    CHECK(detect(std::string("CRAM\3\0", 6)) == "CRAM");
    CHECK(detect("BAM") == "");
    CHECK(detect("BAM reads\n@r1\nACGT\n+\nIIII\n") == "");
    CHECK(detect("CRAM reads\n@r1\nACGT\n+\nIIII\n") == "");
}

TEST_CASE("aln_input_format: SAM" * doctest::test_suite("unit/aln_input")) {
    CHECK(detect("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c\tLN:9\n") == "SAM");
    CHECK(detect("@HD\tVN:1.6\r\n@CO\tfree text\r\n") == "SAM");
    CHECK(detect("@CO\tfree text\n" + kAln + "\n") == "SAM");
    CHECK(detect("@PG\tID:x\n" + kAln + "\tRG:Z:x\n", 0) == "SAM");
    CHECK(detect("@HD\tVN:1.6\n") == "SAM");          // header only
    CHECK(detect("@HD\tVN:1.6") == "SAM");
    CHECK(detect(kAln + "\n") == "SAM");              // no header
    CHECK(detect(kAln + "\tNM:i:0\n@x\n") == "SAM");
}

// The buffer ends inside an alignment line longer than it (long reads).
TEST_CASE("aln_input_format: an alignment line cut by the buffer" * doctest::test_suite("unit/aln_input")) {
    const std::string fixed = "r1\t0\tc\t1\t60\t", hdr = "@PG\tID:x\n";
    const std::string in_cigar = fixed + "10M1I10M";
    const std::string in_tlen = fixed + "4M\t=\t9\t-3";
    const std::string in_seq = fixed + "4M\t=\t9\t-350\tACGT";
    for (const std::string &pre : {std::string(), hdr}) {
        for (const std::string &cut : {fixed, in_cigar, in_tlen, in_seq, in_seq + "\t", in_seq + "\tII"}) {
            CAPTURE(pre + cut);
            CHECK(detect(pre + cut, 0) == "SAM");
        }
        CAPTURE(pre);
        // Too few fields for a whole line; cut before MAPQ is complete; not one.
        CHECK(detect(pre + in_seq, 1) == "");
        CHECK(detect(pre + in_seq + "\n", 0) == "");
        CHECK(detect(pre + "r1\t0\tc\t1\t60", 0) == "");
        CHECK(detect(pre + "r1\t0\tc\t1\tx\t4M", 0) == "");
        CHECK(detect(pre + "r1\t0\t\t1\t60\t4M", 0) == "");
    }
    // FASTQ and FASTA with a long read, or a long name line, cut the same way.
    const std::string seq(20000, 'A');
    CHECK(detect("@HD\tVN:1.6\n" + seq, 0) == "");
    CHECK(detect("@RG\tID:x\t4\tc\t1\t60\t" + seq, 0) == "");
    CHECK(detect("@r1\t0\tc\t1\t60\t" + seq, 0) == "");
    CHECK(detect(">r1\t0\tc\t1\t60\t" + seq, 0) == "");
}

TEST_CASE("aln_input_format: FASTQ and FASTA that look like SAM" * doctest::test_suite("unit/aln_input")) {
    for (const char *t : {"HD", "SQ", "RG", "PG", "CO"}) {
        CAPTURE(t);
        const std::string name = std::string("@") + t;
        for (const char *comment : {"", " c", "\tBC:Z:ACGT", "\tVN:1.6\tSO:unsorted", "0\tID:x", ":1:2"}) {
            CAPTURE(comment);
            const std::string head = name + comment + "\n";
            CHECK(detect(head + "ACGT\n+\nIIII\n") == "");
            CHECK(detect(head + "ACGT\n+\nIIII\n", 0) == "");
            CHECK(detect(head + "\n+\n\n") == "");    // a read of no bases
            CHECK(detect(head + "ACGT") == "");       // '@'-headed FASTA
        }
    }
    CHECK(detect(">HD\tVN:1.6\nACGT\n") == "");
}

TEST_CASE("aln_input_format: undecided input is accepted" * doctest::test_suite("unit/aln_input")) {
    CHECK(detect("") == "");
    CHECK(detect("\n") == "");
    CHECK(detect("@") == "");
    CHECK(detect("@HD") == "");
    CHECK(detect("@HD\t") == "");
    // The buffer ends before the second line does, or before it starts.
    CHECK(detect("@HD\tVN:1.6", 0) == "");
    CHECK(detect("@HD\tVN:1.6\n", 0) == "");
    CHECK(detect("@HD\tVN:1.6\n@S", 0) == "");
    // Not header fields; not a header line second; not an alignment line.
    CHECK(detect("@HD\tversion 1\n@SQ\tSN:c\n") == "");
    CHECK(detect("@HD\tVN:1.6\n@r2\tx\n") == "");
    CHECK(detect("@HD\tVN:1.6\na\tb\n") == "");
    CHECK(detect("r1\tx\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n") == "");
    CHECK(detect("r1\t4\t*\tx\t0\t*\t*\t0\t0\tACGT\tIIII\n") == "");
    CHECK(detect("r1\t4\t*\t0\tx\t*\t*\t0\t0\tACGT\tIIII\n") == "");
    CHECK(detect("r1\t4\t\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n") == "");
    CHECK(detect("r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\n") == "");
}
