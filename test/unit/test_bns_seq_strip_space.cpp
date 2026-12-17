// Unit tests for bns_seq_strip_space, the rule every index-time reader of the
// reference FASTA applies to a record's sequence: bns_fasta2bntseq before
// packing, and under --meth the preflight base count and the seed FASTA writer.
// A whitespace byte inside a sequence is not a base, so it is dropped; every
// other byte, including N, IUPAC codes, lowercase and '-', is kept in order.

#include "doctest/doctest.h"

#include "bntseq.h"

#include <string>
#include <vector>

namespace {

/* Strip a copy of `in` in a buffer one byte longer, as a kseq buffer is, filled
 * with a sentinel so a missing terminator shows. */
std::string strip(const std::string &in, size_t *len_out = nullptr) {
    std::vector<char> buf(in.size() + 1, '#');
    in.copy(buf.data(), in.size());
    const size_t n = bns_seq_strip_space(buf.data(), in.size());
    if (len_out) *len_out = n;
    REQUIRE(n <= in.size());
    CHECK(buf[n] == '\0');
    return std::string(buf.data(), n);
}

}  // namespace

TEST_SUITE("unit/bns_seq_strip_space") {

TEST_CASE("a sequence without whitespace is unchanged") {
    size_t n = 0;
    CHECK(strip("ACGTNacgtnRYKM-", &n) == "ACGTNacgtnRYKM-");
    CHECK(n == 15);
}

TEST_CASE("every isspace byte is dropped and the bases keep their order") {
    // The lone '\r' of a blank CRLF line, a space, a tab, and the rarer \v \f \n.
    CHECK(strip("\rACG T\tAC\vG\fT\nN N") == "ACGTACGTNN");
    // An N run split by whitespace becomes one contiguous run.
    CHECK(strip("AC N\tNGT") == "ACNNGT");
}

TEST_CASE("a sequence of only whitespace, or none, strips to length 0") {
    size_t n = 1;
    CHECK(strip("  \t\r ", &n).empty());
    CHECK(n == 0);
    CHECK(strip("", &n).empty());
    CHECK(n == 0);
}

TEST_CASE("bytes above 0x7f are kept, not classified by a signed char") {
    CHECK(strip(std::string("A\xa0" "C\xff", 4)) == std::string("A\xa0" "C\xff", 4));
}

}  // TEST_SUITE
