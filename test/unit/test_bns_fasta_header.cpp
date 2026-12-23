// Unit tests for bns_fasta_header: the contig name and annotation `index` stores for one FASTA
// record, from kseq's name and comment. kseq ends the name at the first blank, so `> chr1 desc`
// reaches it as an empty name and the comment `chr1 desc`; the stored name must be `chr1`, the
// name the --meth seed writer also uses, or every mem --meth refuses the index.

#include "doctest/doctest.h"

#include "bntseq.h"

#include <cstring>
#include <string>

namespace {

struct Split {
    std::string name, anno;
};

Split split(const std::string &name, const char *comment)
{
    const size_t comment_len = comment ? strlen(comment) : 0;
    const bns_fasta_header_t h = bns_fasta_header(name.c_str(), name.size(), comment, comment_len);
    return {std::string(h.name, h.name_len), std::string(h.anno, h.anno_len)};
}

} // namespace

TEST_SUITE_BEGIN("unit/bns_fasta_header");

TEST_CASE("bns_fasta_header: a non-empty name and its comment are kept as kseq gave them")
{
    Split s = split("chr1", "desc  more");
    CHECK(s.name == "chr1");
    CHECK(s.anno == "desc  more");
    s = split("chr1", " leading");
    CHECK(s.name == "chr1");
    CHECK(s.anno == " leading");
    // `>chr1 \r\n`: kseq does not strip a lone '\r', so it stays the annotation, as before. The
    // blank-led `> chr1 \r\n` reaches the helper as `chr1 ` (below) and has none.
    s = split("chr1", "\r");
    CHECK(s.name == "chr1");
    CHECK(s.anno == "\r");
    s = split("chr1", nullptr);
    CHECK(s.name == "chr1");
    CHECK(s.anno.empty());
}

TEST_CASE("bns_fasta_header: an empty name takes the comment's first word")
{
    // `> chr1 desc`
    Split s = split("", "chr1 desc");
    CHECK(s.name == "chr1");
    CHECK(s.anno == "desc");
    // `>\tchr1`, `>  chr1` and `> chr1 ` (a blank after the name)
    for (const char *c : {"chr1", " chr1", "chr1 ", "\tchr1\t"}) {
        s = split("", c);
        CHECK(s.name == "chr1");
        CHECK(s.anno.empty());
    }
    // Only the one blank that ends the name goes, as kseq drops the one that ends `>chr1  desc`'s
    // name: `> chr1  desc` keeps the annotation ` desc` that `>chr1  desc` has.
    s = split("", "chr1  desc");
    CHECK(s.name == "chr1");
    CHECK(s.anno == " desc");
    CHECK(split("chr1", " desc").anno == s.anno);
    s = split("", "\t chr1 \t a  b ");
    CHECK(s.name == "chr1");
    CHECK(s.anno == "\t a  b ");
    s = split("", "chr1\t\tdesc");
    CHECK(s.anno == "\tdesc");
    // Every isspace() character is a blank, as for kseq and the .ann reader.
    s = split("", "\v\fchr1\rx");
    CHECK(s.name == "chr1");
    CHECK(s.anno == "x");
}

TEST_CASE("bns_fasta_header: a header with no word keeps the empty name of a bare '>'")
{
    // `>`, and kseq's comment for `>   ` and for `> \r\n` (a lone '\r' is not stripped)
    for (const char *c : {(const char *)nullptr, "", "  ", "\r", " \t "}) {
        const Split s = split("", c);
        CHECK(s.name.empty());
        CHECK(s.anno.empty());
    }
}

TEST_CASE("bns_fasta_header: only comment_len bytes of the comment are read")
{
    // kseq resets comment.l, not comment.s, for a header without a comment.
    const char *stale = "chr9 stale";
    const bns_fasta_header_t h = bns_fasta_header("", 0, stale, 0);
    CHECK(h.name_len == 0);
    CHECK(h.anno_len == 0);
    const bns_fasta_header_t w = bns_fasta_header("", 0, stale, 4);
    CHECK(std::string(w.name, w.name_len) == "chr9");
    CHECK(w.anno_len == 0);
    // A stale buffer that starts with blanks: the leading-blank loop must stop at comment_len
    // too, or it would run on into `chrX` and take it as the name.
    for (size_t len : {0, 1, 2}) {
        const bns_fasta_header_t b = bns_fasta_header("", 0, "  chrX", len);
        CHECK(b.name_len == 0);
        CHECK(b.anno_len == 0);
    }
    // A stale word with no blank after its first comment_len bytes: the word loop must stop there.
    const bns_fasta_header_t x = bns_fasta_header("", 0, "chr9stale", 4);
    CHECK(std::string(x.name, x.name_len) == "chr9");
    CHECK(x.anno_len == 0);
}

TEST_CASE("bns_fasta_header: a NUL byte ends the name and an empty name's comment")
{
    // `> \0chr1 desc` (the NUL is the comment's first byte): strndup() would store an empty name
    // under a name_len of 5, and .ann would read `desc` back as the name. It is a bare '>' instead.
    static const char nul_led[] = "\0chr1 desc";
    bns_fasta_header_t h = bns_fasta_header("", 0, nul_led, sizeof(nul_led) - 1);
    CHECK(h.name_len == 0);
    CHECK(h.anno_len == 0);
    // `> chr1\0x desc`: the name is what strndup() keeps.
    static const char nul_mid[] = "chr1\0x desc";
    h = bns_fasta_header("", 0, nul_mid, sizeof(nul_mid) - 1);
    CHECK(std::string(h.name, h.name_len) == "chr1");
    CHECK(h.anno_len == 0);
    // `>\0chr1 desc` (the NUL is the name's first byte): the name is empty, so the comment names it.
    static const char nul_name[] = "\0chr1";
    h = bns_fasta_header(nul_name, sizeof(nul_name) - 1, "desc", 4);
    CHECK(std::string(h.name, h.name_len) == "desc");
    CHECK(h.anno_len == 0);
    // `>chr1\0x`: the name is `chr1`, as strdup() stored it, and the comment is kept as it is.
    static const char nul_tail[] = "chr1\0x";
    h = bns_fasta_header(nul_tail, sizeof(nul_tail) - 1, "de\0sc", 5);
    CHECK(std::string(h.name, h.name_len) == "chr1");
    CHECK(h.anno_len == 5);
}

TEST_SUITE_END();
