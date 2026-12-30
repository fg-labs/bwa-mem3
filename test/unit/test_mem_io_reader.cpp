// test/unit/test_mem_io_reader.cpp
//
// The two FASTA/FASTQ batch readers of `bwa-mem3 mem` at the level `mem`
// calls them: the default one (fast_reader -> fr_fastq -> bseq_read_fast) and
// --legacy-reader's (kseq over zlib's gzFile, bseq_read_orig), on plain, gzip
// (one member and several) and BGZF files written by the test; and
// bseq_classify, the -p smart-pairing split.
//
// The legacy reader has no other test. The default reader's parser is held to
// kseq on plain input, with tiny buffers, by test/fr_fastq_diff_test.c; its
// codec layer by test/fast_reader_selftest.c; its -C comment gate and
// read-number trimming by test/bseq_read_comment_copy_test.c; and a gzip
// stream cut mid-member by test/bseq_read_truncated_gzip_test.c. What this
// file adds is the batch layer above the parser, for both readers: the records
// each bseq_read_* returns, worked out by hand from the FASTA/FASTQ grammar
// kseq.h and src/fr_fastq.h document, through each codec:
//
//   - outside a record, the reader skips to the next '>' or '@'; text before
//     the first header and blank lines are skipped;
//   - a '>' or '@' that is the last byte of the input starts no record; with
//     any byte after it, even '\n', it starts a record, empty name included
//     (after a record with a '+' line, an '@' there is a cut record instead,
//     as below);
//   - the name runs to the first whitespace; the comment is the rest of that
//     line, absent when empty, with a trailing '\r' removed only when the line
//     is longer than it (kseq's rule), so a comment that is just '\r' is "\r";
//   - a record that ends after its sequence (EOF, or the next header, before a
//     '+' line) has no quality, as a FASTA record, except as below;
//   - the sequence is every line up to the next header or '+', newlines (and
//     CRLF) removed, bases kept as given (case, IUPAC);
//   - FASTQ quality lines are read until they reach the sequence length, so a
//     quality line may start with '@' or '+';
//   - bwa's trim_readno drops a trailing "/<digit>" from a name longer than two
//     characters;
//   - a batch stops once its bases reach the chunk size AND it holds an even
//     number of records; paired files are read in lockstep, interleaved (end 1,
//     end 2, ...);
//   - under -p (smart pairing) a batch instead stops after the first template
//     that brings its bases to the chunk size, a template being a pair or a
//     lone read as bseq_classify finds them over the whole input, so the
//     batches classify read for read as the whole input does;
//   - a quality string of the wrong length, in either file of a pair, is a
//     fatal error, and so, once the file has given a record with a '+' line,
//     is an '@' record that reaches end of input before its own '+' line (a
//     FASTQ cut inside a header or sequence line; kseq itself returns it as a
//     record with no quality, so --legacy-reader applies this rule on top of
//     kseq_read); each is reported by its number in its own file;
//   - so is a gzip or BGZF stream cut at a member or block
//     boundary: the default reader fails as it reads; the legacy one, since
//     zlib's gzread reports the cut as end of file, fails on a single input
//     when `mem` closes it (err_gzclose), and on either file of a pair when
//     that file ends, or when a record runs into the cut, which it then
//     does not return;
//   - paired files with different read counts are a fatal error in both
//     readers, as they read, naming the file that ran short and the records
//     it holds, also when it ends at a batch boundary.
//
// The two readers differ in two documented ways: the default reader keeps a
// record's comment only when asked to (copy_comment, set by -C), since `mem`
// drops comments otherwise, while the legacy reader always keeps it; and for
// a decode error the legacy reader names the record the cut falls in, while
// the default reader names the record its parser had reached, which can be
// earlier.
//
// Also here, in suite unit/utils (no unit file covers src/utils.cpp): the
// checked writer's close, err_fclose, is fatal when fclose fails. A buffered
// stream on a pipe whose reader is gone fails at fclose's flush with EPIPE,
// portably (unlike /dev/full), once SIGPIPE is ignored; the controls show the
// open-reader close succeeds and that SIGPIPE at its default kills the write
// instead, also when the runner starts with SIGPIPE blocked.
#include "doctest/doctest.h"
#include "run_in_child.h"
#include "scoped_env.h"
#include "stderr_capture.h"
#include "temp_dir.h"

#include "../gz_test_util.h"

#include "bseq_pairing.h"
#include "bwa.h"
#include "fast_reader.h"
#include "fast_reader_bseq.h"
#include "fr_fastq.h"
#include "kseq.h"
#include "read_arena.h"
#include "utils.h"

#include <fcntl.h>
#include <csignal>
#include <sys/wait.h>
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <vector>

KSEQ_DECLARE(gzFile)

namespace {

// One parsed record, NULL fields shown as "<null>".
struct Rec {
    std::string name, comment, seq, qual;
    int l_seq, id;
};

std::string show(const Rec &r) {
    return r.name + "|" + r.comment + "|" + r.seq + "|" + r.qual + "|" + std::to_string(r.l_seq)
           + "|" + std::to_string(r.id);
}

std::string show(const std::vector<std::vector<Rec> > &batches) {
    std::string out;
    for (size_t b = 0; b < batches.size(); ++b) {
        out += "[batch " + std::to_string(b) + "]\n";
        for (const Rec &r : batches[b]) out += "  " + show(r) + "\n";
    }
    return out;
}

const char *kNull = "<null>";

// Sets FR_FASTQ_TEST_BUFSZ, the size of the default reader's parser buffer
// (read when a parser is made), for its scope; the prior value (or its
// absence) comes back on any exit from it, a failed REQUIRE's throw included,
// so no later case inherits it and a suite-wide setting survives the case.
struct ParserBufferSize : bwa_tests::ScopedEnv {
    explicit ParserBufferSize(const char *bytes) : ScopedEnv("FR_FASTQ_TEST_BUFSZ", bytes) {}
};

Rec rec(const char *name, const char *comment, const char *seq, const char *qual, int id) {
    Rec r;
    r.name = name;
    r.comment = comment ? comment : kNull;
    r.seq = seq;
    r.qual = qual ? qual : kNull;
    r.l_seq = (int)strlen(seq);
    r.id = id;
    return r;
}

// Takes a batch apart into Recs and frees it (comments are per-read heap
// strings; name/seq/qual live in the batch's arena).
std::vector<Rec> drain(bseq1_t *seqs, int n, read_arena_t *arena) {
    std::vector<Rec> out;
    for (int i = 0; i < n; ++i) {
        Rec r;
        r.name = seqs[i].name;
        r.comment = seqs[i].comment ? seqs[i].comment : kNull;
        r.seq = seqs[i].seq;
        r.qual = seqs[i].qual ? seqs[i].qual : kNull;
        r.l_seq = seqs[i].l_seq;
        r.id = seqs[i].id;
        CHECK(strlen(seqs[i].seq) == (size_t)seqs[i].l_seq);
        if (seqs[i].qual) CHECK(strlen(seqs[i].qual) == (size_t)seqs[i].l_seq);
        CHECK(seqs[i].sam == NULL);
        CHECK(seqs[i].meth_base_ot == -1);
        free(seqs[i].comment);
        out.push_back(r);
    }
    free(seqs);
    if (arena) read_arena_destroy(arena);
    return out;
}

// Every batch of the --legacy-reader path (kseq over zlib's gzFile), until EOF.
// This reader always keeps the comment (mem frees it afterwards unless -C).
std::vector<std::vector<Rec> > read_legacy(const std::string &f1, const std::string &f2,
                                           int64_t chunk, int smart_pair = 0) {
    gzFile g1 = gzopen(f1.c_str(), "r");
    REQUIRE(g1 != NULL);
    gzFile g2 = f2.empty() ? NULL : gzopen(f2.c_str(), "r");
    if (!f2.empty()) REQUIRE(g2 != NULL);
    kseq_t *k1 = kseq_init(g1), *k2 = g2 ? kseq_init(g2) : NULL;
    std::vector<std::vector<Rec> > batches;
    int held = 0;  // the reader's -p state for k1, kept across the calls
    for (int guard = 0; guard < 1000; ++guard) {
        int n = 0;
        int64_t size = 0;
        read_arena_t *arena = NULL;
        bseq1_t *seqs = bseq_read_orig(chunk, &n, k1, k2, &size, &arena, smart_pair, &held);
        if (n == 0) {
            CHECK(seqs == NULL);
            CHECK(arena == NULL);
            break;
        }
        int64_t bases = 0;
        for (int i = 0; i < n; ++i) bases += seqs[i].l_seq;
        CHECK(size == bases);
        batches.push_back(drain(seqs, n, arena));
    }
    kseq_destroy(k1);
    if (k2) kseq_destroy(k2);
    gzclose(g1);
    if (g2) gzclose(g2);
    return batches;
}

// Each member a complete gzip stream (test/gz_test_util.h's gz_member);
// concatenated they are one file.
std::string gzip_bytes(const std::vector<std::string> &members) {
    std::string out;
    for (const std::string &m : members) {
        std::vector<unsigned char> buf(compressBound((uLong)m.size()) + 64);
        const size_t len = gz_member((const unsigned char *)m.data(), m.size(), buf.data(), buf.size());
        out.append((const char *)buf.data(), len);
    }
    return out;
}

// BGZF (SAM spec section 4.1): gzip members of at most 64 KiB, each with a
// "BC" extra subfield holding the member's size - 1, then an empty member as
// the end-of-file marker. Written here with zlib's raw deflate in blocks of
// `step` input bytes, small by default so the file has several and records
// straddle them (37 bytes; 30000 for a text over 4 KiB, which keeps the
// long-record case fast while its record still spans many blocks).
std::string bgzf_block(const std::string &data) {
    z_stream z;
    memset(&z, 0, sizeof(z));
    REQUIRE(deflateInit2(&z, 6, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY) == Z_OK);
    std::vector<unsigned char> body(compressBound((uLong)data.size()) + 16);
    z.next_in = (Bytef *)data.data();
    z.avail_in = (uInt)data.size();
    z.next_out = body.data();
    z.avail_out = (uInt)body.size();
    REQUIRE(deflate(&z, Z_FINISH) == Z_STREAM_END);
    const size_t clen = body.size() - z.avail_out;
    deflateEnd(&z);
    const size_t bsize = 18 + clen + 8;  // header, deflate data, CRC32 + ISIZE
    REQUIRE(bsize <= 65536);
    const unsigned char hdr[18] = {0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 'B', 'C', 2, 0,
                                   (unsigned char)((bsize - 1) & 0xff),
                                   (unsigned char)((bsize - 1) >> 8)};
    const uLong crc = crc32(crc32(0L, Z_NULL, 0), (const Bytef *)data.data(), (uInt)data.size());
    std::string out((const char *)hdr, sizeof(hdr));
    out.append((const char *)body.data(), clen);
    for (int k = 0; k < 4; ++k) out += (char)((crc >> (8 * k)) & 0xff);
    for (int k = 0; k < 4; ++k) out += (char)((data.size() >> (8 * k)) & 0xff);
    return out;
}

std::string bgzf_bytes(const std::string &text, size_t step = 0) {
    if (step == 0) step = text.size() > 4096 ? 30000 : 37;
    std::string out;
    for (size_t i = 0; i < text.size(); i += step) out += bgzf_block(text.substr(i, step));
    return out + bgzf_block("");  // the end-of-file marker
}

// Every batch of the default reader (fast_reader_dopen -> fast_kseq_init ->
// bseq_read_fast_ex, unpacked), until EOF.
std::vector<std::vector<Rec> > read_fast(const std::string &f1, const std::string &f2, int64_t chunk,
                                         int copy_comment, int smart_pair = 0) {
    const char *err = NULL;
    fast_reader_t *r1 = fast_reader_dopen(open(f1.c_str(), O_RDONLY), &err);
    CAPTURE(std::string(err ? err : ""));
    REQUIRE(r1 != NULL);
    fast_reader_t *r2 = NULL;
    if (!f2.empty()) {
        r2 = fast_reader_dopen(open(f2.c_str(), O_RDONLY), &err);
        CAPTURE(std::string(err ? err : ""));
        REQUIRE(r2 != NULL);
    }
    void *k1 = fast_kseq_init(r1), *k2 = r2 ? fast_kseq_init(r2) : NULL;
    std::vector<std::vector<Rec> > batches;
    for (int guard = 0; guard < 1000; ++guard) {
        int n = 0;
        int64_t size = 0;
        read_arena_t *arena = NULL;
        bseq1_t *seqs = bseq_read_fast_ex(chunk, &n, k1, k2, &size, &arena, copy_comment, 0, smart_pair);
        if (n == 0) {
            CHECK(seqs == NULL);
            CHECK(arena == NULL);
            break;
        }
        int64_t bases = 0;
        for (int i = 0; i < n; ++i) bases += seqs[i].l_seq;
        CHECK(size == bases);
        batches.push_back(drain(seqs, n, arena));
    }
    fast_kseq_destroy(k1);
    fast_reader_close(r1);
    if (r2) {
        fast_kseq_destroy(k2);
        fast_reader_close(r2);
    }
    return batches;
}

// `batches` with every comment removed: what the default reader gives
// without copy_comment.
std::vector<std::vector<Rec> > without_comments(std::vector<std::vector<Rec> > batches) {
    for (size_t b = 0; b < batches.size(); ++b)
        for (size_t i = 0; i < batches[b].size(); ++i) batches[b][i].comment = kNull;
    return batches;
}

// Both readers must give `expected` for one file; the default reader with and
// without copy_comment.
void check_readers(const std::string &file, int64_t chunk, const std::vector<std::vector<Rec> > &expected,
                   int smart_pair = 0) {
    CAPTURE(file);
    const std::string want = show(expected);
    CHECK(show(read_legacy(file, "", chunk, smart_pair)) == want);
    CHECK(show(read_fast(file, "", chunk, 1, smart_pair)) == want);
    CHECK(show(read_fast(file, "", chunk, 0, smart_pair)) == show(without_comments(expected)));
}

// check_readers on `text` written as plain, gzip (one member and split into
// three) and BGZF.
void check_all_codecs(const std::string &text, int64_t chunk,
                      const std::vector<std::vector<Rec> > &expected) {
    bwa_tests::TempDir dir;
    dir.write("in.fq", text);
    dir.write("in.fq.gz", gzip_bytes({text}));
    const size_t a = text.size() / 3, b = 2 * text.size() / 3;
    dir.write("multi.fq.gz", gzip_bytes({text.substr(0, a), text.substr(a, b - a), text.substr(b)}));
    dir.write("in.fq.bgz", bgzf_bytes(text));
    const char *files[] = {"in.fq", "in.fq.gz", "multi.fq.gz", "in.fq.bgz"};
    for (const char *f : files) check_readers(dir.file(f), chunk, expected);
}

const int64_t kWholeFile = 1 << 30;

// One FASTQ record of (n - 7) / 2 bases, padded with newlines to `n` bytes.
std::string record_of(size_t n) {
    const size_t bases = (n - 7) / 2;
    std::string s = "@r\n" + std::string(bases, 'A') + "\n+\n" + std::string(bases, 'I');
    s.resize(n, '\n');
    return s;
}

}  // namespace

// kseq_peek and fr_fastq_peek (mem_check_inputs reads them) around the size of
// each parser's first buffer: the input's first bytes, *at_end only when they
// are all of it, and the parse that follows is that of an input not peeked.
TEST_CASE("peek: the first buffer, at_end, and the records after it" * doctest::test_suite("unit/mem_io")) {
    const size_t legacy = KSEQ_BUF_SIZE, fast = 1u << 20;
    bwa_tests::TempDir dir;
    for (size_t n : {size_t(100), legacy - 1, legacy, legacy + 1, fast - 1, fast, fast + 1, size_t(0)}) {
        CAPTURE(n);
        const std::string text = n ? record_of(n) : "";
        dir.write("in.fq", text);
        dir.write("in.fq.gz", gzip_bytes({text}));
        for (const char *name : {"in.fq", "in.fq.gz"}) {
            CAPTURE(name);
            const std::string file = dir.file(name);
            const unsigned char *buf = NULL;
            int at_end = -1;

            gzFile g = gzopen(file.c_str(), "r");
            REQUIRE(g != NULL);
            kseq_t *ks = kseq_init(g);
            int64_t got = kseq_peek(ks, &buf, &at_end);
            CHECK((size_t)got == std::min(n, legacy));
            CHECK(text.compare(0, (size_t)got, (const char *)buf, (size_t)got) == 0);
            CHECK(at_end == (n < legacy));  // exactly one buffer: the end is not yet seen
            CHECK((kseq_read(ks) >= 0) == (n > 0));
            CHECK(ks->seq.l == (n ? (n - 7) / 2 : 0));
            CHECK(ks->qual.l == ks->seq.l);
            CHECK(kseq_read(ks) == -1);
            kseq_destroy(ks);
            gzclose(g);

            const char *err = NULL;
            fast_reader_t *fr = fast_reader_dopen(open(file.c_str(), O_RDONLY), &err);
            REQUIRE(fr != NULL);
            fr_fastq_t *p = fr_fastq_init(fr);
            at_end = -1;
            got = fr_fastq_peek(p, &buf, &at_end);
            CHECK((size_t)got == std::min(n, fast));
            CHECK(text.compare(0, (size_t)got, (const char *)buf, (size_t)got) == 0);
            CHECK(at_end == (n < fast));
            fr_fastq_rec_t rec;
            CHECK(fr_fastq_next(p, &rec) == (n > 0));
            if (n) {
                CHECK(rec.seq_l == (n - 7) / 2);
                CHECK(rec.qual_l == rec.seq_l);
                CHECK(fr_fastq_next(p, &rec) == 0);
            }
            fr_fastq_destroy(p);
            fast_reader_close(fr);
        }
    }
}

TEST_CASE("mem_io reader: FASTQ names and comments and read-number trimming"
          * doctest::test_suite("unit/mem_io")) {
    const std::string text =
        "@r1/1 BC:Z:AC\tXX:i:1\nACGTN\n+\nIIIII\n"  // trimmed; comment keeps its TAB
        "@r2/12\nacgtRYKM\n+r2/12\n!!##$$%%\n"     // "/12": not a /<digit> suffix
        "@r3/a\nAC\n+\nII\n"                       // "/a": not trimmed
        "@/1\nA\n+\nI\n"                           // two characters: not trimmed
        "@x/2 \nAC\n+\nII\n"                       // empty comment is no comment
        "@tab\tc1 c2\nGG\n+\n#$\n";                // TAB ends the name too
    const std::vector<std::vector<Rec> > with_comments{{
        rec("r1", "BC:Z:AC\tXX:i:1", "ACGTN", "IIIII", 0),
        rec("r2/12", NULL, "acgtRYKM", "!!##$$%%", 1),
        rec("r3/a", NULL, "AC", "II", 2),
        rec("/1", NULL, "A", "I", 3),
        rec("x", NULL, "AC", "II", 4),
        rec("tab", "c1 c2", "GG", "#$", 5),
    }};
    check_all_codecs(text, kWholeFile, with_comments);
}

TEST_CASE("mem_io reader: FASTA and multi-line records and CRLF and blank lines"
          * doctest::test_suite("unit/mem_io")) {
    SUBCASE("multi-line FASTA, no quality") {
        check_all_codecs(">c1 first desc\nACGT\nAC\n\n>c2\nGG\nT\n", kWholeFile,
                         {{rec("c1", "first desc", "ACGTAC", NULL, 0), rec("c2", NULL, "GGT", NULL, 1)}});
    }
    SUBCASE("multi-line FASTQ sequence and quality") {
        check_all_codecs("@q1\nACGT\nAC\n+\nIIII\nJJ\n@q2\nT\n+\n5\n", kWholeFile,
                         {{rec("q1", NULL, "ACGTAC", "IIIIJJ", 0), rec("q2", NULL, "T", "5", 1)}});
    }
    SUBCASE("quality lines that start with @ or +") {
        check_all_codecs("@a\nACGT\n+\n@III\n@b\nAC\n+\n+I\n@c\nG\n+\n@\n", kWholeFile,
                         {{rec("a", NULL, "ACGT", "@III", 0), rec("b", NULL, "AC", "+I", 1),
                           rec("c", NULL, "G", "@", 2)}});
    }
    SUBCASE("CRLF line endings") {
        check_all_codecs("@c1 cm\r\nACGT\r\n+\r\nIIII\r\n@c2\r\nGG\r\nTT\r\n+\r\nABCD\r\n",
                         kWholeFile,
                         {{rec("c1", "cm", "ACGT", "IIII", 0), rec("c2", NULL, "GGTT", "ABCD", 1)}});
        // A comment that is only the CR keeps it (kseq strips a CR only from a
        // line longer than one byte).
        check_all_codecs("@b \r\nA\r\n+\r\nI\r\n", kWholeFile, {{rec("b", "\r", "A", "I", 0)}});
    }
    SUBCASE("text before the first record and blank lines between records") {
        check_all_codecs("\n\njunk line\n@a\nAC\n+\nII\n\n\n@b\nGT\n+\nJJ", kWholeFile,
                         {{rec("a", NULL, "AC", "II", 0), rec("b", NULL, "GT", "JJ", 1)}});
    }
    SUBCASE("a record that ends after its sequence has no quality") {
        check_all_codecs("@a\nAC\n+\nII\n@b\nACGT\n>c\n", kWholeFile,
                         {{rec("a", NULL, "AC", "II", 0), rec("b", NULL, "ACGT", NULL, 1),
                           rec("c", NULL, "", NULL, 2)}});
    }
    SUBCASE("a record-start byte as the last byte of the input is no record") {
        // kseq finds no name after it and stops; with any byte after it, even
        // just a newline, the record is read, empty name included. (A lone '@'
        // after a FASTQ record is a cut record instead: see the fatal cases.)
        const char *const tails[] = {"@", ">"};
        for (const char *t : tails) {
            CAPTURE(std::string(t));
            check_all_codecs(std::string(">a\nAC\n") + t, kWholeFile,
                             {{rec("a", NULL, "AC", NULL, 0)}});
            check_all_codecs(std::string(">a\nAC\n") + t + "\n", kWholeFile,
                             {{rec("a", NULL, "AC", NULL, 0), rec("", NULL, "", NULL, 1)}});
            check_all_codecs(t, kWholeFile, {});
        }
        check_all_codecs("@a\nAC\n+\nII\n>", kWholeFile, {{rec("a", NULL, "AC", "II", 0)}});
    }
    SUBCASE("'@' records with no '+' line before them are read as FASTA") {
        // FASTA content under FASTQ headers, with and without a final newline,
        // multi-line, and ending in a lone '@'.
        check_all_codecs("@s1 d\nACGT\nAC\n@s2\nGG", kWholeFile,
                         {{rec("s1", "d", "ACGTAC", NULL, 0), rec("s2", NULL, "GG", NULL, 1)}});
        check_all_codecs("@s1\nACGT\n@s2\nGG\n@", kWholeFile,
                         {{rec("s1", NULL, "ACGT", NULL, 0), rec("s2", NULL, "GG", NULL, 1)}});
        // A FASTQ whose only record is cut cannot be told from that, so it is
        // read the same way.
        check_all_codecs("@a x\nACGT", kWholeFile, {{rec("a", "x", "ACGT", NULL, 0)}});
        // After a FASTQ record, an '@' record with no '+' line that the next
        // header ends, not the end of input, is not cut.
        check_all_codecs("@a\nAC\n+\nII\n@b\nAC\n@c\nGT\n+\nJJ\n", kWholeFile,
                         {{rec("a", NULL, "AC", "II", 0), rec("b", NULL, "AC", NULL, 1),
                           rec("c", NULL, "GT", "JJ", 2)}});
    }
    SUBCASE("a long record") {
        std::string seq, qual;
        for (int i = 0; i < 300000; ++i) {
            seq += "ACGT"[(i * 7 + i / 13) % 4];
            qual += (char)('!' + i % 41);
        }
        check_all_codecs("@long\n" + seq + "\n+\n" + qual + "\n@s\nA\n+\nI\n", kWholeFile,
                         {{rec("long", NULL, seq.c_str(), qual.c_str(), 0), rec("s", NULL, "A", "I", 1)}});
    }
    SUBCASE("an empty file") { check_all_codecs("", kWholeFile, {}); }
}

TEST_CASE("mem_io reader: the plain entry points read as the readers they wrap"
          * doctest::test_suite("unit/mem_io")) {
    // bseq_read_fast is bseq_read_fast_ex with -p off and no prefetch, and
    // bseq_read_one_fasta_file is bseq_read_orig over one file: both give the
    // records read_fast and read_legacy give, in one batch.
    bwa_tests::TempDir dir;
    const std::string text = "@a c1\nACGT\n+\nIIII\n@b\nGG\n+\n##\n@c\nT\n+\nI\n";
    dir.write("in.fq", text);
    const std::vector<std::vector<Rec> > expected{{
        rec("a", "c1", "ACGT", "IIII", 0),
        rec("b", NULL, "GG", "##", 1),
        rec("c", NULL, "T", "I", 2),
    }};

    const char *err = NULL;
    fast_reader_t *r = fast_reader_dopen(open(dir.file("in.fq").c_str(), O_RDONLY), &err);
    CAPTURE(std::string(err ? err : ""));
    REQUIRE(r != NULL);
    void *k = fast_kseq_init(r);
    int n = 0;
    int64_t size = 0;
    read_arena_t *arena = NULL;
    bseq1_t *seqs = bseq_read_fast(1 << 20, &n, k, NULL, &size, &arena, 1);
    CHECK(size == 7);
    const std::vector<std::vector<Rec> > fast{drain(seqs, n, arena)};
    fast_kseq_destroy(k);
    fast_reader_close(r);
    CHECK_MESSAGE(show(fast) == show(expected), show(fast));

    gzFile g = gzopen(dir.file("in.fq").c_str(), "r");
    REQUIRE(g != NULL);
    n = 0;
    size = 0;
    arena = NULL;
    seqs = bseq_read_one_fasta_file(1 << 20, &n, g, &size, &arena);
    gzclose(g);
    CHECK(size == 7);
    const std::vector<std::vector<Rec> > legacy{drain(seqs, n, arena)};
    CHECK_MESSAGE(show(legacy) == show(expected), show(legacy));
}

TEST_CASE("mem_io reader: batches end at the chunk size on an even record count"
          * doctest::test_suite("unit/mem_io")) {
    // Batching sits above the codec, so plain input is enough.
    bwa_tests::TempDir dir;
    std::string text;
    std::vector<Rec> all;
    for (int i = 0; i < 7; ++i) {
        const std::string name = "r" + std::to_string(i);
        const std::string seq = std::string(10, "ACGT"[i % 4]);
        text += "@" + name + "\n" + seq + "\n+\n" + std::string(10, (char)('A' + i)) + "\n";
        all.push_back(rec(name.c_str(), NULL, seq.c_str(), std::string(10, (char)('A' + i)).c_str(), 0));
    }
    // chunk 25: after r0..r2 the batch holds 30 bases but an odd 3 records, so
    // r3 joins (40 bases, 4 records); the rest (r4..r6) is the next batch. ids
    // count from 0 in each batch.
    std::vector<std::vector<Rec> > b25(2);
    for (int i = 0; i < 7; ++i) {
        Rec r = all[(size_t)i];
        r.id = i < 4 ? i : i - 4;
        b25[i < 4 ? 0 : 1].push_back(r);
    }
    dir.write("in.fq", text);
    check_readers(dir.file("in.fq"), 25, b25);
    // chunk 20: 2 records reach it exactly -> batches of 2, 2, 2, 1.
    std::vector<std::vector<Rec> > b20(4);
    for (int i = 0; i < 7; ++i) {
        Rec r = all[(size_t)i];
        r.id = i % 2;
        b20[(size_t)(i / 2)].push_back(r);
    }
    check_readers(dir.file("in.fq"), 20, b20);
}

namespace {

// What bseq_classify makes of each read of `recs`, in input order: 'S' for a
// single-end read, '1' and '2' for the two reads of a pair.
std::string classify_roles(const std::vector<Rec> &recs) {
    const int n = (int)recs.size();
    std::vector<bseq1_t> seqs((size_t)n);
    for (int i = 0; i < n; ++i) {
        memset(&seqs[(size_t)i], 0, sizeof(bseq1_t));
        seqs[(size_t)i].name = const_cast<char *>(recs[(size_t)i].name.c_str());
        seqs[(size_t)i].id = i;
    }
    int m[2] = {0, 0};
    bseq1_t *sep[2] = {NULL, NULL};
    bseq_classify(n, seqs.data(), m, sep);
    std::string roles((size_t)n, '?');
    for (int i = 0; i < m[0]; ++i) roles[(size_t)sep[0][i].id] = 'S';
    for (int i = 0; i < m[1]; ++i) roles[(size_t)sep[1][i].id] = (i & 1) ? '2' : '1';
    free(sep[0]);
    free(sep[1]);
    return roles;
}

std::vector<Rec> concat(const std::vector<std::vector<Rec> > &batches) {
    std::vector<Rec> all;
    for (const std::vector<Rec> &b : batches) all.insert(all.end(), b.begin(), b.end());
    return all;
}

// name|seq of every read, in order: the reads themselves, without the
// per-batch ids.
std::string reads_of(const std::vector<Rec> &recs) {
    std::string out;
    for (const Rec &r : recs) out += r.name + "|" + r.seq + "\n";
    return out;
}

// Interleaved FASTQ of `n_templates` random templates with reads of 1 to 9
// bases: a pair (name/1, name/2), a lone read, three reads of one name, or
// two pairs of one name in a row. `lone_per_8` of 8 templates are not a plain
// pair (0: pairs only).
std::string random_interleaved(unsigned seed, int n_templates, int lone_per_8) {
    std::mt19937 rng(seed);
    std::string text;
    int serial = 0;
    const auto read = [&](const std::string &name) {
        const size_t len = 1 + rng() % 9;
        std::string seq;
        for (size_t i = 0; i < len; ++i) seq += "ACGT"[rng() % 4];
        text += "@" + name + "\n" + seq + "\n+\n" + std::string(len, 'I') + "\n";
    };
    for (int t = 0; t < n_templates; ++t) {
        const std::string name = "r" + std::to_string(serial++);
        const unsigned kind = (int)(rng() % 8) < lone_per_8 ? 1 + rng() % 3 : 0;
        if (kind == 1) {
            read(name);  // a lone read
        } else {
            read(name + "/1");
            read(name + "/2");
            if (kind == 2) read(name + "/3");  // the third read of a name
            if (kind == 3) {                    // the same name again, as a pair
                read(name + "/1");
                read(name + "/2");
            }
        }
    }
    return text;
}

// Runs a reader over a file, or a pair of files, in a forked child (stderr to
// `err_path`, no core file) and closes the input as `mem` does, and returns the
// child's wait status: a reader that rejects the input, or an input whose
// close reports an error (err_gzclose, for the legacy reader), exits with
// EXIT_FAILURE. Each batch the reader returns is logged to stderr as
// "batch of N records", before any error. `chunk` is the batch size in bases.
// With first_batch_only the child instead exits with kFirstBatchReturned as
// soon as a call returns a batch.
const int kFirstBatchReturned = 9;
int read_in_child(bool legacy, const std::string &f1, const std::string &f2 = "", int64_t chunk = 1 << 20,
                  int smart_pair = 0, bool first_batch_only = false, const char *err_path = "/dev/null") {
    return bwa_tests::run_in_child([&] {
        int n = 0;
        int64_t size = 0;
        read_arena_t *arena = NULL;
        if (legacy) {
            gzFile g1 = gzopen(f1.c_str(), "r"), g2 = f2.empty() ? NULL : gzopen(f2.c_str(), "r");
            if (g1 == NULL || (!f2.empty() && g2 == NULL)) _exit(4);
            kseq_t *k1 = kseq_init(g1), *k2 = g2 ? kseq_init(g2) : NULL;
            int held = 0;
            while (bseq_read_orig(chunk, &n, k1, k2, &size, &arena, smart_pair, &held) != NULL && n > 0) {
                if (first_batch_only) _exit(kFirstBatchReturned);
                fprintf(stderr, "batch of %d records\n", n);
                arena = NULL;
            }
            kseq_destroy(k1);
            err_gzclose(g1);
            if (k2) {
                kseq_destroy(k2);
                err_gzclose(g2);
            }
        } else {
            fast_reader_t *r1 = fast_reader_dopen(open(f1.c_str(), O_RDONLY), NULL);
            fast_reader_t *r2 = f2.empty() ? NULL : fast_reader_dopen(open(f2.c_str(), O_RDONLY), NULL);
            if (r1 == NULL || (!f2.empty() && r2 == NULL)) _exit(4);
            void *k1 = fast_kseq_init(r1), *k2 = r2 ? fast_kseq_init(r2) : NULL;
            while (bseq_read_fast_ex(chunk, &n, k1, k2, &size, &arena, 1, 0, smart_pair) != NULL && n > 0) {
                if (first_batch_only) _exit(kFirstBatchReturned);
                fprintf(stderr, "batch of %d records\n", n);
                arena = NULL;
            }
        }
    }, err_path);
}

// read_in_child with the child's stderr kept: its wait status and its stderr.
struct ChildRun {
    int status;
    std::string err;
};
// Runs `child(err_path)`, which forks a child with its stderr sent to
// err_path and returns its wait status, and returns that status and the
// child's stderr.
template <class Child>
ChildRun child_status_and_err(bwa_tests::TempDir &dir, Child child) {
    const std::string path = dir.file("child_err.txt");
    // The child's redirect creates the file: remove the last child's, then
    // require it, so an empty read is not vacuous on any call.
    unlink(path.c_str());
    ChildRun r;
    r.status = child(path.c_str());
    FILE *fp = fopen(path.c_str(), "rb");
    REQUIRE(fp != NULL);
    fclose(fp);
    r.err = dir.read("child_err.txt");
    return r;
}

ChildRun read_in_child_err(bwa_tests::TempDir &dir, bool legacy, const std::string &f1, const std::string &f2,
                           int64_t chunk = 1 << 20) {
    return child_status_and_err(dir, [&](const char *err_path) {
        return read_in_child(legacy, f1, f2, chunk, 0, false, err_path);
    });
}

// The record number in a reader's input error ("... (record N)"), or -1 when
// there is none or it is not a number.
long record_number(const std::string &err) {
    const size_t at = err.rfind("(record ");
    if (at == std::string::npos) return -1;
    const char *digits = err.c_str() + at + 8;
    if (*digits < '0' || *digits > '9') return -1;
    char *end = NULL;
    const long n = strtol(digits, &end, 10);
    return *end == ')' ? n : -1;
}

}  // namespace

TEST_CASE("mem_io reader: -p cuts a batch only between templates"
          * doctest::test_suite("unit/mem_io")) {
    // 2-base reads. Under -p a batch ends after the template that fills it: a
    // pair, or a lone read, which the reader recognizes by the record after it.
    bwa_tests::TempDir dir;
    std::string text;
    const char *names[] = {"s", "a/1", "a/2", "b/1", "b/2", "w", "x", "y", "z"};
    for (const char *nm : names) text += std::string("@") + nm + "\nAC\n+\nII\n";
    dir.write("in.fq", text);
    // Chunk 4: the even-count cut would end the first batch between a/1 and
    // a/2; here it ends after a/2 (odd count), then after b/2. w..z are lone
    // reads: each batch ends with the read that fills it, at the chunk size.
    const std::vector<std::vector<Rec> > by_template{
        {rec("s", NULL, "AC", "II", 0), rec("a", NULL, "AC", "II", 1), rec("a", NULL, "AC", "II", 2)},
        {rec("b", NULL, "AC", "II", 0), rec("b", NULL, "AC", "II", 1)},
        {rec("w", NULL, "AC", "II", 0), rec("x", NULL, "AC", "II", 1)},
        {rec("y", NULL, "AC", "II", 0), rec("z", NULL, "AC", "II", 1)}};
    CHECK(show(read_legacy(dir.file("in.fq"), "", 4, 1)) == show(by_template));
    CHECK(show(read_fast(dir.file("in.fq"), "", 4, 1, 1)) == show(by_template));

    // Chunk 1, below one read's length, after a lone read: one template per
    // batch, and no pair is split (cutting at an even count, or after a fixed
    // number of further reads, splits every pair here).
    const std::vector<std::vector<Rec> > one_template_each{
        {rec("s", NULL, "AC", "II", 0)},
        {rec("a", NULL, "AC", "II", 0), rec("a", NULL, "AC", "II", 1)},
        {rec("b", NULL, "AC", "II", 0), rec("b", NULL, "AC", "II", 1)},
        {rec("w", NULL, "AC", "II", 0)},
        {rec("x", NULL, "AC", "II", 0)},
        {rec("y", NULL, "AC", "II", 0)},
        {rec("z", NULL, "AC", "II", 0)}};
    CHECK(show(read_legacy(dir.file("in.fq"), "", 1, 1)) == show(one_template_each));
    CHECK(show(read_fast(dir.file("in.fq"), "", 1, 1, 1)) == show(one_template_each));

    // Chunk 6 on c/1 c/2 c/3 d/1 d/2: the pair c/1 c/2 does not fill the
    // batch, c/3 does and is a lone read (d/1 follows), so the batch ends there.
    dir.write("tri.fq", "@c/1\nAC\n+\nII\n@c/2\nAC\n+\nII\n@c/3\nAC\n+\nII\n"
                        "@d/1\nAC\n+\nII\n@d/2\nAC\n+\nII\n");
    const std::vector<std::vector<Rec> > tri{
        {rec("c", NULL, "AC", "II", 0), rec("c", NULL, "AC", "II", 1), rec("c", NULL, "AC", "II", 2)},
        {rec("d", NULL, "AC", "II", 0), rec("d", NULL, "AC", "II", 1)}};
    CHECK(show(read_legacy(dir.file("tri.fq"), "", 6, 1)) == show(tri));
    CHECK(show(read_fast(dir.file("tri.fq"), "", 6, 1, 1)) == show(tri));

    // A record left for the next batch keeps its name as first read: only one
    // "/<digit>" is removed from a/1/2, so it still pairs with a/1/1.
    dir.write("suffix.fq", "@q\nAC\n+\nII\n@a/1/2\nAC\n+\nII\n@a/1/1\nAC\n+\nII\n");
    const std::vector<std::vector<Rec> > suffix{
        {rec("q", NULL, "AC", "II", 0)},
        {rec("a/1", NULL, "AC", "II", 0), rec("a/1", NULL, "AC", "II", 1)}};
    CHECK(show(read_legacy(dir.file("suffix.fq"), "", 1, 1)) == show(suffix));
    CHECK(show(read_fast(dir.file("suffix.fq"), "", 1, 1, 1)) == show(suffix));
}

TEST_CASE("mem_io reader: -p batches classify as the whole input does, at any chunk size"
          * doctest::test_suite("unit/mem_io")) {
    // The property the -p cut exists for: bseq_classify sees one batch at a
    // time, so a read's role (single-end, first or second of a pair) must be
    // the same batch by batch as over the whole input. Random input with lone
    // reads, triples and repeated pairs; chunk sizes from below one read to
    // above the input; both readers.
    bwa_tests::TempDir dir;
    const int64_t chunks[] = {1, 2, 3, 5, 8, 9, 10, 13, 21, 34, 100, kWholeFile};
    for (unsigned seed = 1; seed <= 6; ++seed) {
        const int lone_per_8 = seed == 6 ? 8 : (int)seed;  // seed 6: no plain pair at all
        dir.write("mixed.fq", random_interleaved(seed, 120, lone_per_8));
        const std::vector<Rec> whole = concat(read_fast(dir.file("mixed.fq"), "", kWholeFile, 0, 1));
        const std::string whole_roles = classify_roles(whole);
        REQUIRE(whole.size() >= 120);
        for (const int64_t chunk : chunks) {
            CAPTURE(seed);
            CAPTURE(chunk);
            const std::vector<std::vector<Rec> > fast = read_fast(dir.file("mixed.fq"), "", chunk, 0, 1);
            const std::vector<std::vector<Rec> > legacy =
                without_comments(read_legacy(dir.file("mixed.fq"), "", chunk, 1));
            // The two readers cut at the same reads.
            CHECK(show(legacy) == show(fast));
            // So does the default reader when its parser's buffer is smaller
            // than a record, a few records, or a batch: a record given back
            // was then read across refills, which move the buffer under it.
            // Two inputs and three chunk sizes (a record given back at every
            // read, at some reads, at none) keep this within the unit budget.
            if (seed <= 2 && (chunk == 1 || chunk == 13 || chunk == kWholeFile)) {
                for (const char *bufsz : {"7", "64", "300"}) {
                    CAPTURE(std::string(bufsz));
                    const ParserBufferSize small(bufsz);
                    CHECK(show(read_fast(dir.file("mixed.fq"), "", chunk, 0, 1)) == show(fast));
                }
            }
            // No read is lost, repeated or moved by the cut.
            CHECK(reads_of(concat(fast)) == reads_of(whole));
            // Batch by batch, every read has the role it has in the whole input.
            std::string roles;
            for (const std::vector<Rec> &b : fast) roles += classify_roles(b);
            CHECK(roles == whole_roles);
            // A batch is no larger than it must be: every batch but the last
            // reaches the chunk size, and none does without its last template.
            size_t at = 0;
            REQUIRE(roles.size() == whole_roles.size());
            for (size_t b = 0; b < fast.size(); ++b) {
                REQUIRE(!fast[b].empty());
                int64_t bases = 0, last_template = 0;
                for (size_t i = 0; i < fast[b].size(); ++i) bases += fast[b][i].l_seq;
                const size_t last = fast[b].size() - 1;
                last_template = fast[b][last].l_seq;
                // last > 0: a batch that starts with the second read of a pair
                // (a split pair) fails the roles check above, not this index.
                if (last > 0 && whole_roles[at + last] == '2') last_template += fast[b][last - 1].l_seq;
                if (b + 1 < fast.size()) CHECK(bases >= chunk);
                CHECK(bases - last_template < chunk);
                at += fast[b].size();
            }
        }
    }
    // Input with only pairs is cut where the even-count rule cuts it.
    dir.write("pairs.fq", random_interleaved(7, 120, 0));
    for (const int64_t chunk : chunks) {
        CAPTURE(chunk);
        const std::string even_count = show(read_fast(dir.file("pairs.fq"), "", chunk, 0, 0));
        CHECK(show(read_fast(dir.file("pairs.fq"), "", chunk, 0, 1)) == even_count);
        CHECK(show(without_comments(read_legacy(dir.file("pairs.fq"), "", chunk, 1))) == even_count);
        CHECK(show(without_comments(read_legacy(dir.file("pairs.fq"), "", chunk, 0))) == even_count);
    }
}

TEST_CASE("mem_io reader: a record's name is compared with a stored name as strcmp compares stored names"
          * doctest::test_suite("unit/mem_io")) {
    // bseq_name_is_stored takes the record's name by length (no NUL after it).
    CHECK(bseq_name_is_stored("abc", "abcXYZ", 3));
    CHECK_FALSE(bseq_name_is_stored("abc", "abcXYZ", 4));  // the stored name is a prefix
    CHECK_FALSE(bseq_name_is_stored("abc", "abcXYZ", 2));  // the record's name is a prefix
    CHECK_FALSE(bseq_name_is_stored("abc", "abd", 3));
    CHECK(bseq_name_is_stored("", "x", 0));
    CHECK_FALSE(bseq_name_is_stored("", "x", 1));
    // A name with a NUL byte is stored, and compared, up to that byte.
    const char with_nul[] = {'a', 'b', '\0', 'c', 'd'};
    CHECK(bseq_name_is_stored("ab", with_nul, sizeof(with_nul)));
    CHECK_FALSE(bseq_name_is_stored("ab\0cd", "abc", 3));
    CHECK_FALSE(bseq_name_is_stored("a", with_nul, sizeof(with_nul)));
}

TEST_CASE("mem_io reader: the shared -p rules: the read-number trim and bseq_classify's state"
          * doctest::test_suite("unit/mem_io")) {
    // One "/<digit>" comes off a name longer than two bytes, and nothing else.
    CHECK(bseq_trim_readno_len("ab/1", 4) == 2);
    CHECK(bseq_trim_readno_len("a/1/2", 5) == 3);
    CHECK(bseq_trim_readno_len("/1", 2) == 2);
    CHECK(bseq_trim_readno_len("a/x", 3) == 3);
    CHECK(bseq_trim_readno_len("a1", 2) == 2);
    CHECK(bseq_trim_readno_len("", 0) == 0);
    // bseq_pair_waits follows bseq_classify read by read: the reads it leaves
    // waiting when the next read has another name (or there is none) are the
    // single-end ones. Four reads of one name are two pairs; three are a pair
    // and a single read.
    const char *names[] = {"a", "a", "b", "c", "c", "c", "d", "d", "d", "d", "e"};
    const int n = 11;
    std::vector<Rec> recs;
    std::vector<bseq1_t> seqs((size_t)n);
    for (int i = 0; i < n; ++i) {
        recs.push_back(rec(names[i], NULL, "A", "I", i));
        memset(&seqs[(size_t)i], 0, sizeof(bseq1_t));
        seqs[(size_t)i].name = const_cast<char *>(names[i]);
    }
    std::string roles;
    int waits = 0;
    for (int i = 0; i < n; ++i) {
        const int before = waits;
        waits = bseq_pair_waits(waits, seqs.data(), i + 1);
        if (before && waits) roles[roles.size() - 1] = 'S';  // the read before had no mate
        roles += waits ? '1' : '2';
    }
    if (waits) roles[roles.size() - 1] = 'S';
    CHECK(roles == "12S12S1212S");
    CHECK(roles == classify_roles(recs));
}

TEST_CASE("mem_io reader: fr_fastq_unget gives back one record, once"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::TempDir dir;
    // Three records of 400 bases, longer than the largest buffer below. The
    // second record's sequence and quality span two lines, so its slices are
    // in the parser's scratch when it is given back.
    const std::string sa(400, 'A'), sb1(250, 'C'), sb2(150, 'G'), sc(400, 'T');
    const std::string qa(400, 'I'), qb1(250, 'J'), qb2(150, 'K'), qc(400, 'L');
    dir.write("in.fq", "@a x\n" + sa + "\n+\n" + qa + "\n@b\n" + sb1 + "\n" + sb2 + "\n+\n" + qb1 + "\n" + qb2
                           + "\n@c\n" + sc + "\n+\n" + qc + "\n");
    const std::string a = "a|x|" + sa + "|" + qa, b = "b||" + sb1 + sb2 + "|" + qb1 + qb2, c = "c||" + sc + "|" + qc;
    const auto text = [](const fr_fastq_rec_t &x) {
        return std::string(x.name, x.name_l) + "|" + std::string(x.comment, x.comment_l) + "|"
               + std::string(x.seq, x.seq_l) + "|" + std::string(x.qual, x.qual_l);
    };
    // At the default buffer the file is read at once. With a buffer of 7, 64
    // or 300 bytes (the parser reads the size at init) every record is scanned
    // across refills, which move the bytes already read: the record given
    // back must be found where they moved to.
    for (const char *bufsz : {"", "7", "64", "300"}) {
        CAPTURE(std::string(bufsz));
        const char *err = NULL;
        fast_reader_t *fr = fast_reader_dopen(open(dir.file("in.fq").c_str(), O_RDONLY), &err);
        REQUIRE(fr != NULL);
        // The guard only has to cover the init, where the size is read.
        std::unique_ptr<ParserBufferSize> small(*bufsz ? new ParserBufferSize(bufsz) : nullptr);
        fr_fastq_t *p = fr_fastq_init(fr);
        small.reset();
        fr_fastq_rec_t r;
        CHECK(fr_fastq_unget(p) == 0);  // nothing read yet
        REQUIRE(fr_fastq_next(p, &r) == 1);
        CHECK(text(r) == a);
        CHECK(fr_fastq_unget(p) == 1);
        CHECK(fr_fastq_unget(p) == 0);  // one level: already given back
        REQUIRE(fr_fastq_next(p, &r) == 1);
        CHECK(text(r) == a);
        REQUIRE(fr_fastq_next(p, &r) == 1);
        CHECK(text(r) == b);
        CHECK(fr_fastq_unget(p) == 1);
        REQUIRE(fr_fastq_next(p, &r) == 1);
        CHECK(text(r) == b);
        REQUIRE(fr_fastq_next(p, &r) == 1);
        CHECK(text(r) == c);
        CHECK(fr_fastq_unget(p) == 1);  // the last record of the input
        REQUIRE(fr_fastq_next(p, &r) == 1);
        CHECK(text(r) == c);
        CHECK(fr_fastq_next(p, &r) == 0);
        CHECK(fr_fastq_unget(p) == 0);  // the last call returned no record
        CHECK(fr_fastq_next(p, &r) == 0);
        fr_fastq_destroy(p);
        fast_reader_close(fr);
    }
}

TEST_CASE("mem_io reader: two files are read in lockstep and interleaved"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::TempDir dir;
    dir.write("r1.fq", "@p1/1 x\nAAAA\n+\nIIII\n@p2/1\nCCCC\n+\nJJJJ\n@p3/1\nGG\n+\nKK\n");
    dir.write("r2.fq", "@p1/2 y\nTTTT\n+\n5555\n@p2/2\nGGGG\n+\n6666\n@p3/2\nTT\n+\n77\n");
    const std::vector<std::vector<Rec> > pairs{{
        rec("p1", "x", "AAAA", "IIII", 0), rec("p1", "y", "TTTT", "5555", 1),
        rec("p2", NULL, "CCCC", "JJJJ", 2), rec("p2", NULL, "GGGG", "6666", 3),
        rec("p3", NULL, "GG", "KK", 4), rec("p3", NULL, "TT", "77", 5),
    }};
    CHECK(show(read_legacy(dir.file("r1.fq"), dir.file("r2.fq"), kWholeFile)) == show(pairs));
    CHECK(show(read_fast(dir.file("r1.fq"), dir.file("r2.fq"), kWholeFile, 1)) == show(pairs));

    // Chunk 5: the first pair holds 8 bases, so each batch is one pair.
    std::vector<std::vector<Rec> > one_pair_each(3);
    for (size_t i = 0; i < 6; ++i) {
        Rec r = pairs[0][i];
        r.id = (int)(i % 2);
        one_pair_each[i / 2].push_back(r);
    }
    CHECK(show(read_legacy(dir.file("r1.fq"), dir.file("r2.fq"), 5)) == show(one_pair_each));
    CHECK(show(read_fast(dir.file("r1.fq"), dir.file("r2.fq"), 5, 1)) == show(one_pair_each));

    // A file of the pair that ends in a lone '>' (its last byte) has no extra
    // record, so the files stay the same length: both readers give every pair
    // and print nothing on stderr (no "fewer sequences" error). The check is
    // on the whole of stderr, not warning_lines, which also returns 0 for
    // empty text. A lone '@' there follows FASTQ records, so it is a record
    // cut before its '+' line: both readers fail, in either file of the pair
    // and in an interleaved file.
    const char *const tails[] = {"@", ">"};
    for (const char *t : tails) {
        const bool cut = t[0] == '@';
        dir.write("r1_tail.fq", "@p1/1 x\nAAAA\n+\nIIII\n@p2/1\nCCCC\n+\nJJJJ\n@p3/1\nGG\n+\nKK\n" + std::string(t));
        dir.write("r2_tail.fq", "@p1/2 y\nTTTT\n+\n5555\n@p2/2\nGGGG\n+\n6666\n@p3/2\nTT\n+\n77\n" + std::string(t));
        const char *const files[][2] = {{"r1.fq", "r2_tail.fq"}, {"r1_tail.fq", "r2.fq"}};
        for (const auto &f : files) {
            CAPTURE(std::string(t));
            CAPTURE(std::string(f[0]));
            CAPTURE(std::string(f[1]));
            if (cut) {
                for (bool leg : {false, true}) {
                    CAPTURE(leg);
                    const int st = read_in_child(leg, dir.file(f[0]), dir.file(f[1]));
                    CHECK(WIFEXITED(st));
                    CHECK(WEXITSTATUS(st) == EXIT_FAILURE);
                }
                continue;
            }
            {
                bwa_tests::StderrCapture err;
                const std::string got = show(read_legacy(dir.file(f[0]), dir.file(f[1]), kWholeFile));
                CHECK(err.text() == "");
                CHECK(got == show(pairs));
            }
            {
                bwa_tests::StderrCapture err;
                const std::string got = show(read_fast(dir.file(f[0]), dir.file(f[1]), kWholeFile, 1));
                CHECK(err.text() == "");
                CHECK(got == show(pairs));
            }
        }
        // -p: the pairs interleaved in one file, then the lone header char.
        dir.write("inter_tail.fq", "@p1/1 x\nAAAA\n+\nIIII\n@p1/2 y\nTTTT\n+\n5555\n"
                                   "@p2/1\nCCCC\n+\nJJJJ\n@p2/2\nGGGG\n+\n6666\n"
                                   "@p3/1\nGG\n+\nKK\n@p3/2\nTT\n+\n77\n" + std::string(t));
        if (cut) {
            for (bool leg : {false, true}) {
                CAPTURE(leg);
                const int st = read_in_child(leg, dir.file("inter_tail.fq"), "", 1 << 20, 1);
                CHECK(WIFEXITED(st));
                CHECK(WEXITSTATUS(st) == EXIT_FAILURE);
            }
        } else {
            check_readers(dir.file("inter_tail.fq"), kWholeFile, pairs, 1);
        }
    }
}

TEST_CASE("mem_io reader: a wrong-length quality string, a cut gzip or BGZF stream or uneven mate files are fatal"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::TempDir dir;
    const std::string good = "@a\nAC\n+\nII\n@b\nACGT\n+\nIIII\n";
    dir.write("good.fq", good);
    // A quality shorter than its sequence at the end of input, a '+' line with
    // nothing after it, and a quality longer than its sequence.
    dir.write("short_qual.fq", "@a\nACGT\n+\nII\n");
    dir.write("no_qual.fq", "@a\nAC\n+\nII\n@b\nACGT\n+");
    dir.write("long_qual.fq", "@a\nAC\n+\nIIII\n");
    // After a record with a '+' line, input that ends in an '@' record before
    // its '+' line: inside the sequence line, at its end, after the header
    // line, inside the header, and at the '@' itself; and the cut inside the
    // sequence through gzip and BGZF.
    const std::string cut_seq = "@a\nAC\n+\nII\n@b\nAC";
    dir.write("cut_seq.fq", cut_seq);
    dir.write("cut_seq_nl.fq", "@a\nAC\n+\nII\n@b\nAC\n");
    dir.write("cut_header_line.fq", "@a\nAC\n+\nII\n@b x\n");
    dir.write("cut_header.fq", "@a\nAC\n+\nII\n@b");
    dir.write("cut_at.fq", "@a\nAC\n+\nII\n@");
    dir.write("cut_seq.fq.gz", gzip_bytes({cut_seq}));
    dir.write("cut_seq.fq.bgz", bgzf_bytes(cut_seq));
    // Streams cut right after a complete member or block, so what does decode
    // is whole records: only the cut itself can fail the read. The gzip file
    // is a member of 400 records and the 10-byte header of a second one; the
    // BGZF file is one block of the same records and the 18-byte header of the
    // next, with no end-of-file block.
    std::string many;
    for (int i = 0; i < 400; ++i) many += good;
    dir.write("whole.fq.gz", gzip_bytes({many, many}));
    dir.write("cut.fq.gz", gzip_bytes({many}) + gzip_bytes({many}).substr(0, 10));
    dir.write("whole.fq.bgz", bgzf_bytes(many + many, many.size()));
    dir.write("cut.fq.bgz", bgzf_block(many) + bgzf_block(many).substr(0, 18));
    dir.write("many.fq", many);
    // A stream cut inside a record: a member of the 800 records, then one of
    // the first bytes of record 800, "@c\nACG", whose 8-byte trailer is cut
    // off. Its deflate data is whole, so "@c\nACG" decodes before the cut is
    // found. many801.fq is the mate with that record whole.
    const std::string part = gzip_bytes({"@c\nACG"});
    dir.write("cut_mid.fq.gz", gzip_bytes({many}) + part.substr(0, part.size() - 8));
    // The same cut in a '>' record, which the rule for '@' records cut before
    // their '+' line does not reject.
    const std::string part_fa = gzip_bytes({">c\nACG"});
    dir.write("cut_mid_fa.fq.gz", gzip_bytes({many}) + part_fa.substr(0, part_fa.size() - 8));
    dir.write("many801.fq", many + "@c\nACGT\n+\nIIII\n");
    const char *bad[] = {"short_qual.fq", "no_qual.fq",         "long_qual.fq",  "cut_seq.fq",
                         "cut_seq_nl.fq", "cut_header_line.fq", "cut_header.fq", "cut_at.fq",
                         "cut_seq.fq.gz", "cut_seq.fq.bgz",     "cut.fq.gz",     "cut.fq.bgz"};
    // '@' records with no '+' line anywhere ('@'-headed FASTA), and a FASTQ
    // whose only record is cut, which cannot be told from it.
    dir.write("at_fasta.fq", "@s1\nACGT\n@s2\nGG");
    dir.write("at_fasta.fq.gz", gzip_bytes({"@s1\nACGT\n@s2\nGG"}));
    dir.write("one_cut.fq", "@a\nAC");
    const char *ok_files[] = {"good.fq", "whole.fq.gz", "whole.fq.bgz", "at_fasta.fq", "at_fasta.fq.gz", "one_cut.fq"};
    const bool legacy[] = {false, true};
    for (bool leg : legacy) {
        CAPTURE(leg);
        for (const char *f : bad) {
            CAPTURE(std::string(f));
            const int st = read_in_child(leg, dir.file(f));
            CHECK(WIFEXITED(st));
            CHECK(WEXITSTATUS(st) == EXIT_FAILURE);
        }
        // The same faults in the second file of a pair: at its last record,
        // and after the first file has ended (the reader drains the second).
        // Mismatched read counts are fatal too, so each check pins the
        // message: only the fault under test may end the read.
        const std::string fn = leg ? "[bseq_read_orig] " : "[bseq_read_fast] ";
        dir.write("one.fq", "@a\nAC\n+\nII\n");
        struct BadMate {
            const char *f1, *f2;  // f1 holds as many records as f2, the bad one included
            int record;           // the bad record, counted from 0 in f2
        };
        const BadMate bad_mates[] = {{"one.fq", "short_qual.fq", 0},  {"one.fq", "long_qual.fq", 0},
                                     {"good.fq", "cut_seq.fq", 1},    {"good.fq", "cut_seq_nl.fq", 1},
                                     {"good.fq", "cut_header_line.fq", 1}, {"good.fq", "cut_header.fq", 1},
                                     {"good.fq", "cut_at.fq", 1},     {"good.fq", "cut_seq.fq.gz", 1}};
        for (const BadMate &m : bad_mates) {
            CAPTURE(std::string(m.f2));
            const ChildRun r = read_in_child_err(dir, leg, dir.file(m.f1), dir.file(m.f2));
            CHECK(WIFEXITED(r.status));
            CHECK(WEXITSTATUS(r.status) == EXIT_FAILURE);
            CHECK(r.err == fn + "malformed FASTQ record or read/decode error in the 2nd input (record " +
                               std::to_string(m.record) + ")\n");
        }
        // The drained 2nd file holds a record more than the 1st by design. Both
        // readers name the record.
        dir.write("good_then_bad.fq", "@a\nAC\n+\nII\n@b\nACGT\n+\nII\n");
        const ChildRun drained = read_in_child_err(dir, leg, dir.file("one.fq"), dir.file("good_then_bad.fq"));
        CHECK(WIFEXITED(drained.status));
        CHECK(WEXITSTATUS(drained.status) == EXIT_FAILURE);
        CHECK(drained.err == fn + "malformed FASTQ record or read/decode error in the 2nd input (record 1)\n");
        // A second file cut before a '+' line, read while draining it.
        const ChildRun drained_cut = read_in_child_err(dir, leg, dir.file("one.fq"), dir.file("cut_seq.fq"));
        CHECK(WIFEXITED(drained_cut.status));
        CHECK(WEXITSTATUS(drained_cut.status) == EXIT_FAILURE);
        CHECK(drained_cut.err == fn + "malformed FASTQ record or read/decode error in the 2nd input (record 1)\n");
        // The same cut in a single input names the record too.
        const ChildRun single_cut = read_in_child_err(dir, leg, dir.file("cut_seq.fq"), "");
        CHECK(WIFEXITED(single_cut.status));
        CHECK(WEXITSTATUS(single_cut.status) == EXIT_FAILURE);
        CHECK(single_cut.err == fn + "malformed FASTQ record or read/decode error in the 1st input (record 1)\n");
        // Mate files with different read counts, either way round: in one
        // batch, and with a 4-base chunk, which ends the first batch after
        // the first pair, so the shorter file ends at a batch boundary and
        // the error follows that batch.
        struct Uneven {
            const char *f1, *f2, *which;
            int64_t chunk;
            const char *before;
        };
        const Uneven uneven[] = {{"good.fq", "one.fq", "2nd", 1 << 20, ""},
                                 {"one.fq", "good.fq", "1st", 1 << 20, ""},
                                 {"good.fq", "one.fq", "2nd", 4, "batch of 2 records\n"},
                                 {"one.fq", "good.fq", "1st", 4, "batch of 2 records\n"}};
        for (const Uneven &u : uneven) {
            CAPTURE(std::string(u.f1));
            CAPTURE(u.chunk);
            const ChildRun r = read_in_child_err(dir, leg, dir.file(u.f1), dir.file(u.f2), u.chunk);
            CHECK(WIFEXITED(r.status));
            CHECK(WEXITSTATUS(r.status) == EXIT_FAILURE);
            // The shorter file holds one record.
            CHECK(r.err == std::string(u.before) + fn + "the " + u.which + " file has fewer sequences: it holds 1" +
                               BSEQ_UNEVEN_HINT + "\n");
        }
        // A cut stream's decode error, in the 1st input, in the 2nd, or in
        // both (cut after the same whole member, so every record decodes, both
        // end together and the read counts match: the 1st input's error is
        // reported, not left to a close error that does not name the input).
        // Nothing from the cut record is returned. The legacy reader names
        // the record the cut falls in; the default reader names the record
        // its parser was on when its decoder failed, at most that one (here
        // record 0, as the read that fails is the stream's first).
        struct Cut {
            const char *f1, *f2, *which;
            long record;
        };
        const Cut cuts[] = {{"cut.fq.gz", "cut.fq.gz", "1st", 800},
                            {"many.fq", "cut.fq.gz", "2nd", 800},
                            {"cut_mid.fq.gz", "many801.fq", "1st", 800},
                            {"many801.fq", "cut_mid.fq.gz", "2nd", 800},
                             {"cut_mid_fa.fq.gz", "many801.fq", "1st", 800},
                             {"many801.fq", "cut_mid_fa.fq.gz", "2nd", 800}};
        const std::string decode_err = "malformed FASTQ record or read/decode error in the ";
        for (const Cut &c : cuts) {
            CAPTURE(std::string(c.f1));
            CAPTURE(std::string(c.f2));
            // The whole file, and a chunk the 801st pair fills: 4800 bases in
            // the 800 pairs before it, and 4807 with it.
            const int64_t chunks[] = {1 << 20, 4801};
            for (int64_t chunk : chunks) {
                CAPTURE(chunk);
                const ChildRun r = read_in_child_err(dir, leg, dir.file(c.f1), dir.file(c.f2), chunk);
                CHECK(WIFEXITED(r.status));
                CHECK(WEXITSTATUS(r.status) == EXIT_FAILURE);
                const std::string head = fn + decode_err + c.which + " input (record ";
                CHECK(r.err.compare(0, head.size(), head) == 0);  // no batch before it
                const long rec_no = record_number(r.err);
                if (leg)
                    CHECK(rec_no == c.record);
                else
                    CHECK((rec_no >= 0 && rec_no <= c.record));
            }
        }
        // The 1st file ends first and the 2nd has a whole record there. One read
        // buffers all of the 2nd file and meets its cut, but the cut is past
        // that record: the legacy reader reports the shorter file. The default
        // reader's decoder fails before it hands over a record.
        dir.write("empty.fq", "");
        const char *const shorter[][2] = {{"empty.fq", "0"}, {"one.fq", "1"}};
        for (const auto &f : shorter) {
            CAPTURE(std::string(f[0]));
            const ChildRun r = read_in_child_err(dir, leg, dir.file(f[0]), dir.file("cut.fq.gz"), 1 << 20);
            CHECK(WIFEXITED(r.status));
            CHECK(WEXITSTATUS(r.status) == EXIT_FAILURE);
            if (leg)
                CHECK(r.err == fn + "the 1st file has fewer sequences: it holds " + f[1] + BSEQ_UNEVEN_HINT + "\n");
            else
                CHECK(r.err == fn + decode_err + "2nd input (record 0)\n");
        }
        // The record number counts from the start of its file, not of the
        // batch: with a 4-base chunk each pair is a batch of its own, and a
        // malformed 3rd record in either file is record 2, in the 3rd batch.
        {
            dir.write("three.fq", "@a\nAC\n+\nII\n@b\nGA\n+\nJJ\n@c\nTT\n+\nKK\n");
            dir.write("third_bad.fq", "@a\nAC\n+\nII\n@b\nGA\n+\nJJ\n@c\nACGT\n+\nII\n");
            const char *which[] = {"1st", "2nd"};
            for (int side = 0; side < 2; ++side) {
                CAPTURE(side);
                const std::string f1 = dir.file(side ? "three.fq" : "third_bad.fq");
                const std::string f2 = dir.file(side ? "third_bad.fq" : "three.fq");
                const ChildRun r = read_in_child_err(dir, leg, f1, f2, 4);
                CHECK(WIFEXITED(r.status));
                CHECK(WEXITSTATUS(r.status) == EXIT_FAILURE);
                CHECK(r.err == std::string("batch of 2 records\nbatch of 2 records\n") + fn +
                                   "malformed FASTQ record or read/decode error in the " + which[side] +
                                   " input (record 2)\n");
            }
        }
        // The controls: well-formed files read to the end and exit 0.
        for (const char *f : ok_files) {
            CAPTURE(std::string(f));
            const int ok = read_in_child(leg, dir.file(f));
            CHECK(WIFEXITED(ok));
            CHECK(WEXITSTATUS(ok) == 0);
        }
        const int pair_ok = read_in_child(leg, dir.file("good.fq"), dir.file("good.fq"));
        CHECK(WIFEXITED(pair_ok));
        CHECK(WEXITSTATUS(pair_ok) == 0);
        // Under -p at chunk 1, s fills its batch and waits, so the reader looks
        // at the next record to settle it. That record is malformed: the
        // error is fatal there, before the batch with s is returned (it is not
        // put off to the next call). With a good second record the first
        // batch is returned.
        dir.write("lookahead_bad.fq", "@s\nAC\n+\nII\n@t\nACGT\n+\nII\n");
        dir.write("lookahead_ok.fq", "@s\nAC\n+\nII\n@t\nACGT\n+\nIIII\n");
        const int ahead_bad = read_in_child(leg, dir.file("lookahead_bad.fq"), "", 1, 1, true);
        CHECK(WIFEXITED(ahead_bad));
        CHECK(WEXITSTATUS(ahead_bad) == EXIT_FAILURE);  // not kFirstBatchReturned
        const int ahead_ok = read_in_child(leg, dir.file("lookahead_ok.fq"), "", 1, 1, true);
        CHECK(WIFEXITED(ahead_ok));
        CHECK(WEXITSTATUS(ahead_ok) == kFirstBatchReturned);
        // A record given back for the next batch is not counted twice: at
        // chunk 1, t settles s as a lone read and is given back (or held), so
        // the first batch is s alone; the next starts with t, and the
        // malformed u after it is record 2.
        dir.write("lookahead_later_bad.fq", "@s\nAC\n+\nII\n@t\nGA\n+\nJJ\n@u\nACGT\n+\nII\n");
        const ChildRun later = child_status_and_err(dir, [&](const char *err_path) {
            return read_in_child(leg, dir.file("lookahead_later_bad.fq"), "", 1, 1, false, err_path);
        });
        CHECK(WIFEXITED(later.status));
        CHECK(WEXITSTATUS(later.status) == EXIT_FAILURE);
        CHECK(later.err == "batch of 1 records\n" + fn +
                               "malformed FASTQ record or read/decode error in the 1st input (record 2)\n");
    }
}

TEST_CASE("mem_io reader: bseq_classify pairs adjacent equal names (-p)"
          * doctest::test_suite("unit/mem_io")) {
    // bwa's smart pairing: a record whose name equals the previous one's forms
    // a pair with it; everything else is single-end. Both lists keep input
    // order and the records' ids.
    const char *names[] = {"a", "a", "b", "c", "c", "d", "e", "e", "e", "f"};
    const int n = 10;
    std::vector<bseq1_t> seqs((size_t)n);
    for (int i = 0; i < n; ++i) {
        memset(&seqs[(size_t)i], 0, sizeof(bseq1_t));
        seqs[(size_t)i].name = const_cast<char *>(names[i]);
        seqs[(size_t)i].id = i;
    }
    int m[2] = {-1, -1};
    bseq1_t *sep[2] = {NULL, NULL};
    bseq_classify(n, seqs.data(), m, sep);
    REQUIRE(m[0] == 4);
    REQUIRE(m[1] == 6);
    std::string singles, pairs;
    for (int i = 0; i < m[0]; ++i) singles += std::string(sep[0][i].name) + std::to_string(sep[0][i].id) + " ";
    for (int i = 0; i < m[1]; ++i) pairs += std::string(sep[1][i].name) + std::to_string(sep[1][i].id) + " ";
    // e e e: the first two pair, the third is single.
    CHECK(singles == "b2 d5 e8 f9 ");
    CHECK(pairs == "a0 a1 c3 c4 e6 e7 ");
    free(sep[0]);
    free(sep[1]);
}

namespace {

// Writes `text` through a buffered stdio stream on the write end of a pipe and
// closes it with err_fclose, in a forked child whose stderr goes to
// `err_path`. With `reader_open` false the read end is closed first, so the
// write itself (made by fclose's flush: the text stays in the stream's
// buffer until then) fails with EPIPE; SIGPIPE is ignored unless
// `default_sigpipe`, so that failure reaches err_fclose as fclose's return.
int fclose_pipe_in_child(bool reader_open, bool default_sigpipe, const std::string &err_path) {
    return bwa_tests::run_in_child([&] {
        // Pin both the disposition and the mask: run_in_child unblocks only
        // doctest's crash signals, and a blocked SIGPIPE survives the fork.
        signal(SIGPIPE, default_sigpipe ? SIG_DFL : SIG_IGN);
        sigset_t pipe_only;
        sigemptyset(&pipe_only);
        sigaddset(&pipe_only, SIGPIPE);
        if (sigprocmask(SIG_UNBLOCK, &pipe_only, nullptr) != 0) _exit(8);
        int fds[2];
        if (pipe(fds) != 0) _exit(4);
        if (!reader_open) close(fds[0]);
        FILE *fp = fdopen(fds[1], "w");
        if (fp == NULL) _exit(5);
        if (setvbuf(fp, NULL, _IOFBF, 4096) != 0) _exit(6);
        if (fputs("@a\nAC\n+\nII\n", fp) == EOF) _exit(7);  // buffered, not yet written
        err_fclose(fp);
        // reached only when fclose succeeded
    }, err_path.c_str());
}

}  // namespace

TEST_CASE("err_fclose: a failed close of a checked writer is fatal"
          * doctest::test_suite("unit/utils")) {
    // Portable, unlike /dev/full: a pipe whose reader has gone makes the flush
    // inside fclose fail with EPIPE on every POSIX host.
    bwa_tests::TempDir dir;
    const std::string err = dir.file("err.txt");
    // err.txt is created by the child's stderr redirect; read it only once the
    // child has run, and require it to exist so an empty read is not vacuous.
    auto err_text = [&] {
        FILE *fp = fopen(err.c_str(), "rb");
        REQUIRE(fp != NULL);
        fclose(fp);
        return dir.read("err.txt");
    };
    SUBCASE("reader gone, SIGPIPE ignored: err_fclose exits EXIT_FAILURE naming fclose") {
        const int st = fclose_pipe_in_child(false, false, err);
        REQUIRE(WIFEXITED(st));
        CHECK(WEXITSTATUS(st) == EXIT_FAILURE);
        CHECK(err_text() == std::string("[fclose] ") + strerror(EPIPE) + "\n");
    }
    SUBCASE("control: the reader still open, the close succeeds") {
        const int st = fclose_pipe_in_child(true, false, err);
        REQUIRE(WIFEXITED(st));
        CHECK(WEXITSTATUS(st) == 0);
        CHECK(err_text().empty());
    }
    SUBCASE("control: with SIGPIPE at its default the write is killed, not reported") {
        // Shows the failure above is the close's own EPIPE path, reached only
        // because SIGPIPE was ignored.
        const int st = fclose_pipe_in_child(false, true, err);
        REQUIRE(WIFSIGNALED(st));
        CHECK(WTERMSIG(st) == SIGPIPE);
    }
    SUBCASE("the default-SIGPIPE control holds when the runner starts with SIGPIPE blocked") {
        // A blocked mask is inherited across fork; the child must unblock it.
        sigset_t pipe_only, saved;
        sigemptyset(&pipe_only);
        sigaddset(&pipe_only, SIGPIPE);
        REQUIRE(sigprocmask(SIG_BLOCK, &pipe_only, &saved) == 0);
        const int st = fclose_pipe_in_child(false, true, err);
        REQUIRE(sigprocmask(SIG_SETMASK, &saved, nullptr) == 0);
        REQUIRE(WIFSIGNALED(st));
        CHECK(WTERMSIG(st) == SIGPIPE);
    }
}
