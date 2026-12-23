// test/unit/test_mem_stream.cpp
//
// mem's input streams (mem_stream_init, mem_stream_open, mem_stream_close in
// src/fastmap.cpp). A stream's layout comes from the run's options and its own
// files, and opening it reads and writes no options. The case that matters:
// two two-file inputs made from the same options must both read their R2. An
// opener that marked the shared options paired after opening the first input
// (MEM_F_PE) and took that mark for -p on the next would open the second
// input's R1 only and read it as interleaved.

#include "doctest/doctest.h"
#include "../../src/bwa.h"
#include "../../src/fastmap.h"
#include "../../src/fast_reader_bseq.h"
#include "../../src/read_arena.h"
#include "temp_dir.h"

#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <string>
#include <unistd.h>

namespace {

// One FASTQ record named `name` with bases `seq`.
std::string fq(const char *name, const char *seq)
{
    return std::string("@") + name + "\n" + seq + "\n+\n" + std::string(strlen(seq), 'I') + "\n";
}

// mem_opt_init's options, freed on destruction. Not copyable: a copy would
// free them twice.
struct opts {
    mem_opt_t *opt;
    opts() : opt(mem_opt_init()) {}
    ~opts() { free(opt); }
    opts(const opts &) = delete;
    opts &operator=(const opts &) = delete;
};

// The number of open file descriptors: a reader left open, on either file,
// shows up as one more than before the open.
int open_fds()
{
    int n = 0;
    for (int fd = 0; fd < 1024; ++fd)
        if (fcntl(fd, F_GETFD) != -1) ++n;
    return n;
}

std::string join(const bseq1_t *seqs, int n)
{
    std::string out;
    for (int i = 0; i < n; ++i) {
        if (i) out += ',';
        out.append(seqs[i].seq, (size_t) seqs[i].l_seq);
    }
    return out;
}

// Read the stream's first batch through the reader the stream was opened with
// (the call kt_read_step makes) and return its sequences in order (R1, R2 for
// a two-file stream).
std::string read_bases(mem_stream_t *s)
{
    int n = 0;
    int64_t sz = 0;
    read_arena_t *arena = NULL;
    bseq1_t *seqs = s->fp != NULL
        ? bseq_read_orig(1000, &n, s->ks, s->ks2, &sz, &arena, 0, &s->legacy_held)
        : bseq_read_fast_ex(1000, &n, s->frks, s->frks2, &sz, &arena, 0, 0, 0);
    const std::string out = join(seqs, n);
    free(seqs);
    read_arena_destroy(arena);
    return out;
}

// A file whose first bytes are zstd's magic: the fast reader refuses it as an
// unsupported compression format.
const std::string zstd_magic("\x28\xb5\x2f\xfd\0\0\0\0\0\0\0\0\0\0\0\0\0\0\0\0", 20);

} // namespace

TEST_CASE("mem_stream_init: the layout comes from -p and the files, and the options are a copy"
          * doctest::test_suite("unit/mem_stream")) {
    opts base;
    const int flag0 = base.opt->flag;
    mem_stream_t s;

    mem_stream_init(&s, base.opt, "r1.fq", NULL);
    CHECK(s.layout == MEM_LAYOUT_SE);
    CHECK(s.fn2 == NULL);
    CHECK(s.pe_ignored == 0);
    CHECK((s.opt.flag & (MEM_F_PE | MEM_F_SMARTPE)) == 0);

    mem_stream_init(&s, base.opt, "r1.fq", "r2.fq");
    CHECK(s.layout == MEM_LAYOUT_PE2);
    CHECK(strcmp(s.fn2, "r2.fq") == 0);
    CHECK(s.pe_ignored == 0);
    CHECK((s.opt.flag & (MEM_F_PE | MEM_F_SMARTPE)) == MEM_F_PE);
    CHECK(base.opt->flag == flag0);

    base.opt->flag |= MEM_F_PE | MEM_F_SMARTPE;   // -p
    mem_stream_init(&s, base.opt, "il.fq", NULL);
    CHECK(s.layout == MEM_LAYOUT_INTERLEAVED);
    CHECK(s.pe_ignored == 0);
    CHECK((s.opt.flag & (MEM_F_PE | MEM_F_SMARTPE)) == (MEM_F_PE | MEM_F_SMARTPE));
    mem_stream_init(&s, base.opt, "il.fq", "r2.fq");
    CHECK(s.layout == MEM_LAYOUT_INTERLEAVED);
    CHECK(s.fn2 == NULL);                       // -p ignores the second file
    CHECK(s.pe_ignored == 1);
}

TEST_CASE("mem_stream_open: a second two-file input still reads its R2"
          * doctest::test_suite("unit/mem_stream")) {
    opts base;
    const int flag0 = base.opt->flag;
    bwa_tests::TempDir d("mem_stream");
    d.write("a1", fq("a", "ACGTACGTAC"));
    d.write("a2", fq("a", "GGGGCCCCAA"));
    d.write("b1", fq("b", "TTTTAAAACC"));
    d.write("b2", fq("b", "CACACACACA"));
    // mem_stream_init keeps the path pointers, so the strings outlive the streams.
    const std::string a1 = d.file("a1"), a2 = d.file("a2"), b1 = d.file("b1"), b2 = d.file("b2");
    const int fds0 = open_fds();

    mem_stream_t sa, sb;
    mem_stream_init(&sa, base.opt, a1.c_str(), a2.c_str());
    const char *why = NULL;
    REQUIRE(mem_stream_open(&sa, /*legacy_reader=*/0, &why) == MEM_IN_OK);
    CHECK(base.opt->flag == flag0);   // the opener writes no options
    CHECK(sa.opt.flag == (flag0 | MEM_F_PE));

    mem_stream_init(&sb, base.opt, b1.c_str(), b2.c_str());
    REQUIRE(mem_stream_open(&sb, /*legacy_reader=*/0, &why) == MEM_IN_OK);
    CHECK(sb.layout == MEM_LAYOUT_PE2);
    CHECK(sb.pe_ignored == 0);
    REQUIRE(sb.fr2 != NULL);
    CHECK(read_bases(&sb) == "TTTTAAAACC,CACACACACA");
    CHECK(read_bases(&sa) == "ACGTACGTAC,GGGGCCCCAA");

    CHECK(open_fds() == fds0 + 4);   // both files of both inputs

    int rc1 = -1, rc2 = -1;
    mem_stream_close(&sa, &rc1, &rc2);
    CHECK(rc1 == 0);
    CHECK(rc2 == 0);
    CHECK(sa.ko == NULL);
    CHECK(sa.fr1 == NULL);
    CHECK(sa.fr2 == NULL);
    CHECK(open_fds() == fds0 + 2);
    mem_stream_close(&sa, &rc1, &rc2);   // closing twice is a no-op
    CHECK(rc1 == 0);
    mem_stream_close(&sb, NULL, NULL);
    CHECK(open_fds() == fds0);       // every file closed, R1 and R2
}

TEST_CASE("mem_stream_open: the legacy reader opens both files of each two-file input"
          * doctest::test_suite("unit/mem_stream")) {
    opts base;
    bwa_tests::TempDir d("mem_stream");
    d.write("a1", fq("a", "ACGT"));
    d.write("a2", fq("a", "TTGG"));
    d.write("b1", fq("b", "CCAA"));
    d.write("b2", fq("b", "GTGT"));
    const std::string a1 = d.file("a1"), a2 = d.file("a2"), b1 = d.file("b1"), b2 = d.file("b2");
    const int fds0 = open_fds();
    mem_stream_t sa, sb;
    mem_stream_init(&sa, base.opt, a1.c_str(), a2.c_str());
    mem_stream_init(&sb, base.opt, b1.c_str(), b2.c_str());
    REQUIRE(mem_stream_open(&sa, /*legacy_reader=*/1, NULL) == MEM_IN_OK);
    REQUIRE(mem_stream_open(&sb, /*legacy_reader=*/1, NULL) == MEM_IN_OK);
    REQUIRE(sa.ks2 != NULL);
    REQUIRE(sb.ks2 != NULL);
    // Each input reads its own R1 and R2, through kseq.
    CHECK(read_bases(&sb) == "CCAA,GTGT");
    CHECK(read_bases(&sa) == "ACGT,TTGG");
    CHECK(open_fds() == fds0 + 4);
    mem_stream_close(&sa, NULL, NULL);
    mem_stream_close(&sb, NULL, NULL);
    CHECK(sb.ks == NULL);
    CHECK(sb.ks2 == NULL);
    CHECK(open_fds() == fds0);
}

TEST_CASE("mem_stream_open: a missing R2 fails as MEM_IN_OPEN2 and leaves nothing open"
          * doctest::test_suite("unit/mem_stream")) {
    opts base;
    bwa_tests::TempDir d("mem_stream");
    d.write("a1", fq("a", "ACGT"));
    const std::string a1 = d.file("a1"), missing = d.file("missing");   // never written
    for (int legacy = 0; legacy <= 1; ++legacy) {
        CAPTURE(legacy);
        const int fds0 = open_fds();
        mem_stream_t s;
        mem_stream_init(&s, base.opt, a1.c_str(), missing.c_str());
        CHECK(mem_stream_open(&s, legacy, NULL) == MEM_IN_OPEN2);
        CHECK(s.ko == NULL);
        CHECK(s.ko2 == NULL);
        CHECK(s.fr1 == NULL);
        CHECK(s.frks == NULL);
        CHECK(s.fp == NULL);
        CHECK(s.ks == NULL);
        CHECK(open_fds() == fds0);       // R1 closed again
        mem_stream_close(&s, NULL, NULL);   // nothing to close
    }
}

TEST_CASE("mem_stream_open: a file the fast reader refuses fails as MEM_IN_READER1/2 with its reason"
          * doctest::test_suite("unit/mem_stream")) {
    opts base;
    bwa_tests::TempDir d("mem_stream");
    d.write("ok", fq("a", "ACGT"));
    d.write("zst", zstd_magic);
    const std::string ok = d.file("ok"), zst = d.file("zst");
    struct { const char *r1, *r2; int want; } cases[] = {
        {zst.c_str(), ok.c_str(), MEM_IN_READER1},
        {ok.c_str(), zst.c_str(), MEM_IN_READER2},
    };
    for (const auto &c : cases) {
        CAPTURE(c.want);
        const int fds0 = open_fds();
        mem_stream_t s;
        mem_stream_init(&s, base.opt, c.r1, c.r2);
        const char *why = NULL;
        CHECK(mem_stream_open(&s, /*legacy_reader=*/0, &why) == c.want);
        REQUIRE(why != NULL);
        CHECK(strstr(why, "unsupported compression format") != NULL);
        CHECK(s.ko == NULL);
        CHECK(s.ko2 == NULL);
        CHECK(s.fr1 == NULL);
        CHECK(s.fr2 == NULL);
        CHECK(open_fds() == fds0);       // whatever was opened is closed again
        mem_stream_close(&s, NULL, NULL);
    }
}
