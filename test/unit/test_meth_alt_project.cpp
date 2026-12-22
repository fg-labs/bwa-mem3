// SPDX-License-Identifier: MIT
// htslib first: its kstring guard is shared with the aligner's.
#include "htslib/sam.h"
#include "htslib/kstring.h"

#include "doctest/doctest.h"
#include "mem_record_fixture.h"
#include "meth_orig_ref_fixture.h"
#include "temp_dir.h"
#include "bam_writer.h"
#include "meth_bam.h"

#include <memory>
#include <string>
#include <vector>

namespace {
struct PrimaryMode {
    int saved = bwa_hdr_primary_only;
    explicit PrimaryMode(int mode) { bwa_hdr_primary_only = mode; }
    ~PrimaryMode() { bwa_hdr_primary_only = saved; }
};

struct Ref : bwa_tests::RecordRef {
    std::vector<uint8_t> pac;
    Ref() {
        names = {"primaryA", "altA", "primaryB", "altU"};
        annos = {"", "", "original primary B", ""};
        rebuild();
        anns[1].is_alt = anns[3].is_alt = 1;
        // Each original RID has different context; compact TID 1 must NOT be
        // used for XM. primaryB: CpG, CHG, CHH, with one converted CpG.
        const std::string seqs[] = {"AAAAAAAAAA", "CCCCCCCCCC", "CGCAGCAATG", "GGGGGGGGGG"};
        std::string genome;
        for (int i = 0; i < 4; ++i)
            genome += seqs[i] + std::string((size_t)anns[i].len - seqs[i].size(), 'A');
        pac.assign((genome.size() + 3) / 4, 0);
        meth_test::pack_into(genome, pac.data());
    }
};

struct Read : bwa_tests::RecordRead {
    explicit Read(const std::string &seq = "TGCAGCAATG") : RecordRead("projected", seq, "IIIIIIIIII") {
        s.meth_orig_seq = const_cast<char *>(bases.c_str());
        s.meth_base_ot = 1;
    }
};
using Bam = std::unique_ptr<bam1_t, decltype(&bam_destroy1)>;
Bam record(const Ref &ref, const Read &read, const mem_opt_t *opt,
           const mem_aln_t &a, const mem_aln_t *mate = NULL) {
    Bam b(bam_init1(), bam_destroy1);
    REQUIRE(b.get() != nullptr);
    REQUIRE(meth_mem_aln_to_bam(b.get(), opt, &ref.bns, ref.pac.data(), &read.s, 1, &a, 0, mate) == 0);
    return b;
}
std::string tag(bam1_t *b, const char *key) {
    uint8_t *v = bam_aux_get(b, key);
    if (!v) return "";
    const char *s = bam_aux2Z(v);
    REQUIRE(s != NULL);
    return s;
}
struct Decoded {
    std::string header;
    std::vector<std::string> records;
    std::vector<int32_t> tids, mtids;
};
Decoded decode(const std::string &path, int binary) {
    htsFile *in = hts_open(path.c_str(), "r");
    REQUIRE(in != NULL);
    CHECK(hts_get_format(in)->format == (binary ? bam : sam));
    sam_hdr_t *hdr = sam_hdr_read(in);
    REQUIRE(hdr != NULL);
    Decoded out;
    out.header = sam_hdr_str(hdr);
    Bam b(bam_init1(), bam_destroy1);
    kstring_t line = {0, 0, NULL};
    int rc;
    while ((rc = sam_read1(in, hdr, b.get())) >= 0) {
        line.l = 0;
        REQUIRE(sam_format1(hdr, b.get(), &line) >= 0);
        out.records.emplace_back(line.s, line.l);
        out.tids.push_back(b->core.tid);
        out.mtids.push_back(b->core.mtid);
    }
    CHECK(rc == -1);
    free(line.s);
    sam_hdr_destroy(hdr);
    CHECK(hts_close(in) == 0);
    return out;
}
mem_aln_t mapped(bwa_tests::RecordAlns &alns, int rid = 2) {
    mem_aln_t a = alns.make(rid, 0, false, "10M", "0C9", 0, 37, 23, 11);
    a.meth_hypothesis = 1;
    return a;
}
mem_aln_t unmapped() {
    mem_aln_t a{};
    a.rid = -1;
    a.pos = -1;
    a.score = a.sub = 0;
    a.HN = a.meth_hypothesis = -1;
    return a;
}
const char *pg = "@PG\tID:bwa-mem3\tPN:bwa-mem3\tVN:test\n";
} // namespace

TEST_CASE("meth projection: generated dictionaries and original-reference records"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::TempDir dir;
    Ref ref;
    Read read;
    bwa_tests::OptGuard opt;
    opt.opt->meth_tags = MEM_METH_TAG_XM | MEM_METH_TAG_XG;
    opt.opt->meth_chimera_qc = 0;
    bwa_tests::RecordAlns alns;
    mem_aln_t a = mapped(alns), unm = unmapped();
    a.alt_source_rid_plus1 = 2;
    char oa[] = "altU,8,-,10M,0,1;";
    unm.OA = oa;
    // Even an unmapped end with borrowed coordinates must not acquire XL/XM.
    unm.alt_source_rid_plus1 = 4;
    for (int primary : {0, 1}) {
        PrimaryMode mode(primary);
        for (int binary : {0, 1}) {
            CAPTURE(primary);
            CAPTURE(binary);
            const std::string path = dir.file("records" + std::to_string(primary) + std::to_string(binary));
            meth_bam_writer_t *w = meth_bam_writer_open(path.c_str(), &ref.bns, pg, "chemistry --meth", NULL, NULL, binary, 1, 0);
            REQUIRE(w != NULL);
            auto b = record(ref, read, opt.opt, a, &a);
            CHECK(b->core.tid == 2);
            CHECK(b->core.mtid == 2);
            CHECK(tag(b.get(), "XM") == "z.X..H....");
            CHECK(tag(b.get(), "XL") == "altA");
            CHECK(bam_aux_get(b.get(), "OA") == NULL);
            REQUIRE(meth_bam_writer_write(w, b.get()) == 0);
            CHECK(b->core.tid == (primary ? 1 : 2));
            CHECK(b->core.mtid == (primary ? 1 : 2));
            b = record(ref, read, opt.opt, unm, &a);
            CHECK(b->core.tid == 2);
            CHECK(b->core.mtid == 2);
            CHECK(tag(b.get(), "OA") == oa);
            CHECK(bam_aux_get(b.get(), "XL") == NULL);
            CHECK(bam_aux_get(b.get(), "XM") == NULL);
            CHECK(bam_aux_get(b.get(), "XG") == NULL);
            REQUIRE(meth_bam_writer_write(w, b.get()) == 0);
            b = record(ref, read, opt.opt, a, &unm);
            REQUIRE(meth_bam_writer_write(w, b.get()) == 0);
            b = record(ref, read, opt.opt, unm, &unm);
            REQUIRE(meth_bam_writer_write(w, b.get()) == 0);
            REQUIRE(meth_bam_writer_close(w) == 0);
            const Decoded d = decode(path, binary);
            CHECK((d.header.find("SN:altA") == std::string::npos) == (primary != 0));
            CHECK((d.header.find("SN:altU") == std::string::npos) == (primary != 0));
            CHECK(d.header.find("ID:bwa-mem3-meth") != std::string::npos);
            CHECK(d.header.find("CL:chemistry --meth") != std::string::npos);
            REQUIRE(d.records.size() == 4);
            CHECK(d.tids == std::vector<int32_t>{primary ? 1 : 2, primary ? 1 : 2, primary ? 1 : 2, -1});
            CHECK(d.mtids == d.tids);
            CHECK(d.records[0] == "projected\t1\tprimaryB\t1\t37\t10M\t=\t1\t0\tTGCAGCAATG\tIIIIIIIIII"
                  "\tNM:i:0\tMD:Z:0C9\tMC:Z:10M\tMQ:i:37\tAS:i:23\tXS:i:11\tXL:Z:altA\tXG:Z:CT\tXM:Z:z.X..H....");
            CHECK(d.records[0].find("\tNM:i:0\tMD:Z:0C9") != std::string::npos);
            CHECK(d.records[0].find("\tAS:i:23\tXS:i:11") != std::string::npos);
            CHECK(d.records[0].find("\tXM:Z:z.X..H....") != std::string::npos);
            CHECK(d.records[0].find("\tXL:Z:altA") != std::string::npos);
            CHECK(d.records[1].find("\tOA:Z:altU,8,-,10M,0,1;") != std::string::npos);
            CHECK(d.records[3].find("\t*\t0\t0\t*\t*\t0\t0\t") != std::string::npos);
        }
    }
}

TEST_CASE("meth projection: native header enrichment and user ALT filtering"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::TempDir dir;
    Ref ref;
    const char *sidecar = "@HD\tVN:1.0\tSO:coordinate\n"
        "@SQ\tSN:altA\tLN:500\tM5:alt\n"
        "@SQ\tSN:primaryB\tLN:500\tM5:bb\tUR:original.fa\tAS:build\tSP:human\tAH:ignored\n"
        "@SQ\tSN:primaryA\tLN:999\tM5:stale\n@SQ\tSN:foreign\tLN:99\n"
        "@RG\tID:g\tSM:sidecar\n@PG\tID:p\tPN:sidecar\n@CO\tsidecar chemistry\n";
    const char *user = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:altA\tLN:500\n@SQ\tSN:altU\tLN:500\n"
        "@RG\tID:g\tSM:user\n@PG\tID:p\tPN:user\n@CO\tuser chemistry\n";
    PrimaryMode mode(1);
    for (int binary : {0, 1}) {
        const std::string path = dir.file("header" + std::to_string(binary));
        meth_bam_writer_t *w = meth_bam_writer_open(path.c_str(), &ref.bns, pg, NULL, user, sidecar, binary, 1, 0);
        REQUIRE(w != NULL);
        REQUIRE(meth_bam_writer_close(w) == 0);
        const Decoded d = decode(path, binary);
        CHECK(d.header.find("@SQ\tSN:primaryA\tLN:1000\n@SQ\tSN:primaryB\tLN:500\tM5:bb\tUR:original.fa\tAS:build\tSP:human\n") != std::string::npos);
        CHECK(d.header.find("altA") == std::string::npos);
        CHECK(d.header.find("altU") == std::string::npos);
        CHECK(d.header.find("foreign") == std::string::npos);
        CHECK(d.header.find("stale") == std::string::npos);
        CHECK(d.header.find("AH:") == std::string::npos);
        CHECK(d.header.find("@HD\tVN:1.6\tSO:unsorted\n") == 0);
        CHECK(d.header.find("SM:sidecar") == std::string::npos);
        CHECK(d.header.find("PN:sidecar") == std::string::npos);
        CHECK(d.header.find("@RG\tID:g\tSM:user\n") != std::string::npos);
        CHECK(d.header.find("@PG\tID:p\tPN:user\n") != std::string::npos);
        CHECK(d.header.find("@CO\tsidecar chemistry\n@") != std::string::npos);
        CHECK(d.header.find("@CO\tuser chemistry\n") != std::string::npos);
    }
}

TEST_CASE("meth projection: user primary SQ conflicts remain errors"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::TempDir dir;
    Ref ref;
    for (int primary : {0, 1}) {
        PrimaryMode mode(primary);
        meth_bam_writer_t *w = meth_bam_writer_open(dir.file("conflict").c_str(), &ref.bns, NULL, NULL,
            "@SQ\tSN:primaryB\tLN:501\n", NULL, 0, 0, 0);
        CHECK(w == NULL);
        if (w) meth_bam_writer_close(w);
    }
}

TEST_CASE("meth projection: omitted record and mate references fail before serialization"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::TempDir dir;
    PrimaryMode mode(1);
    Ref ref;
    Read read;
    bwa_tests::OptGuard opt;
    bwa_tests::RecordAlns alns;
    mem_aln_t a = mapped(alns), alt = mapped(alns, 1), unm = unmapped();
    for (int binary : {0, 1}) {
        const std::string path = dir.file("reject" + std::to_string(binary));
        meth_bam_writer_t *w = meth_bam_writer_open(path.c_str(), &ref.bns, NULL, NULL, NULL, NULL, binary, 0, 0);
        REQUIRE(w != NULL);
        for (int kind = 0; kind < 4; ++kind) {
            CAPTURE(binary);
            CAPTURE(kind);
            const mem_aln_t &p = kind == 0 ? alt : kind == 2 ? unm : a;
            const mem_aln_t *m = kind == 0 ? NULL : &alt;
            auto b = record(ref, read, opt.opt, p, m);
            if (kind == 3) b->core.mtid = 3;
            const int32_t tid = b->core.tid, mtid = b->core.mtid;
            CHECK(meth_bam_writer_write(w, b.get()) == -1);
            CHECK(b->core.tid == tid);
            CHECK(b->core.mtid == mtid);
        }
        REQUIRE(meth_bam_writer_close(w) == 0);
        CHECK(decode(path, binary).records.empty());
    }
}

TEST_CASE("meth projection: provenance conditions match ordinary writer"
          * doctest::test_suite("unit/mem_io")) {
    Ref ref;
    Read read;
    bwa_tests::OptGuard opt;
    bwa_tests::RecordAlns alns;
    for (int kind = 0; kind < 4; ++kind) {
        mem_aln_t a = kind == 3 ? unmapped() : mapped(alns);
        if (kind) a.alt_source_rid_plus1 = 2;
        char oa[] = "altA,1,+,10M,3,0;";
        if (kind == 2 || kind == 3) a.OA = oa;
        auto b = record(ref, read, opt.opt, a);
        Bam ordinary(bam_init1(), bam_destroy1);
        REQUIRE(mem_aln_to_bam(ordinary.get(), opt.opt, &ref.bns, &read.s, 1, &a, 0, NULL) == 0);
        CHECK(tag(b.get(), "XL") == (kind && kind != 3 ? "altA" : ""));
        CHECK(tag(b.get(), "OA") == (kind >= 2 ? oa : ""));
        CHECK(tag(b.get(), "XL") == tag(ordinary.get(), "XL"));
        CHECK(tag(b.get(), "OA") == tag(ordinary.get(), "OA"));
        // tag() gives "" for a missing tag and for an empty one: check presence too.
        const bool want_xl = kind && kind != 3, want_oa = kind >= 2;
        CHECK((bam_aux_get(b.get(), "XL") != NULL) == want_xl);
        CHECK((bam_aux_get(ordinary.get(), "XL") != NULL) == want_xl);
        CHECK((bam_aux_get(b.get(), "OA") != NULL) == want_oa);
        CHECK((bam_aux_get(ordinary.get(), "OA") != NULL) == want_oa);
    }
}

TEST_CASE("meth projection: invalid original IDs are rejected atomically"
          * doctest::test_suite("unit/mem_io")) {
    PrimaryMode mode(1);
    Ref ref;
    Read read;
    bwa_tests::OptGuard opt;
    bwa_tests::RecordAlns alns;
    const mem_aln_t a = mapped(alns);
    sam_hdr_t *hdr = sam_hdr_parse(0, "@SQ\tSN:primaryA\tLN:1000\n@SQ\tSN:primaryB\tLN:500\n");
    REQUIRE(hdr != NULL);
    int32_t *map = NULL;
    REQUIRE(bam_writer_build_tid_map(hdr, &ref.bns, &map) == 0);
    REQUIRE(map != NULL);
    CHECK(std::vector<int32_t>(map, map + 4) == std::vector<int32_t>{0, -1, 1, -1});
    auto placed = record(ref, read, opt.opt, a, &a);
    REQUIRE(bam_writer_apply_tid_map(placed.get(), map, 4) == 0);
    CHECK(placed->core.tid == 1);
    CHECK(placed->core.mtid == 1);
    for (int invalid : {-2, 4, 1000000}) {
        for (int mate : {0, 1}) {
            auto b = record(ref, read, opt.opt, a, &a);
            (mate ? b->core.mtid : b->core.tid) = invalid;
            const int32_t tid = b->core.tid, mtid = b->core.mtid;
            CHECK(bam_writer_apply_tid_map(b.get(), map, 4) == -1);
            CHECK(b->core.tid == tid);
            CHECK(b->core.mtid == mtid);
        }
    }
    free(map);
    sam_hdr_destroy(hdr);
    // Off/keep-alt returns NULL: no per-record reference scan or mutation.
    bwa_hdr_primary_only = 0;
    hdr = sam_hdr_parse(0, ref.header_text().c_str());
    REQUIRE(hdr != NULL);
    map = NULL;
    REQUIRE(bam_writer_build_tid_map(hdr, &ref.bns, &map) == 0);
    CHECK(map == NULL);
    auto b = record(ref, read, opt.opt, a, &a);
    CHECK(bam_writer_apply_tid_map(b.get(), map, 4) == 0);
    CHECK(b->core.tid == 2);
    CHECK(b->core.mtid == 2);
    free(map);
    sam_hdr_destroy(hdr);
}

TEST_CASE("meth projection: reverse bottom-strand XM and generic annotation use original RID"
          * doctest::test_suite("unit/mem_io")) {
    bwa_tests::TempDir dir;
    PrimaryMode mode(1);
    Ref ref;
    // Restored emitted SEQ is CACAGCAATG (G at position 2 converted to A).
    Read read(meth_test::revcomp("CACAGCAATG"));
    read.s.meth_base_ot = 0;
    bwa_tests::OptGuard opt;
    opt.opt->meth_tags = MEM_METH_TAG_XM | MEM_METH_TAG_XG;
    opt.opt->flag |= MEM_F_REF_HDR;
    bwa_tests::RecordAlns alns;
    mem_aln_t a = mapped(alns);
    a.is_rev = 1;
    a.meth_hypothesis = 0;
    a.alt_source_rid_plus1 = 4;
    for (int binary : {0, 1}) {
        auto b = record(ref, read, opt.opt, a);
        CHECK(tag(b.get(), "XM") == ".z..X....H");
        CHECK(tag(b.get(), "XG") == "GA");
        CHECK(tag(b.get(), "XR") == "original primary B");
        CHECK(tag(b.get(), "XL") == "altU");
        const std::string path = dir.file("bottom" + std::to_string(binary));
        meth_bam_writer_t *w = meth_bam_writer_open(path.c_str(), &ref.bns, NULL, NULL, NULL, NULL, binary, 0, 0);
        REQUIRE(w != NULL);
        REQUIRE(meth_bam_writer_write(w, b.get()) == 0);
        CHECK(b->core.tid == 1);
        REQUIRE(meth_bam_writer_close(w) == 0);
        const Decoded d = decode(path, binary);
        REQUIRE(d.records.size() == 1);
        CHECK(d.records[0].find("\tprimaryB\t1\t37\t10M\t") != std::string::npos);
        CHECK(d.records[0].find("\tXM:Z:.z..X....H") != std::string::npos);
        CHECK(d.records[0].find("\tXR:Z:original primary B") != std::string::npos);
    }
}

TEST_CASE("meth SEQ restore: without meth_orig_seq SEQ comes from s->seq, IUPAC as N"
          * doctest::test_suite("unit/mem_io")) {
    // Ingest sets meth_orig_seq for every --meth read; without it the writer
    // falls back to the ASCII seeding buffer s->seq, through the same
    // nst_nt4_table mapping as the meth_orig_seq source: case folded, every
    // non-ACGT byte written as N, reverse-complemented on the reverse strand.
    Ref ref;
    Read read;
    std::string ascii = "TGCRgcAATG";
    read.s.seq = &ascii[0];
    read.s.meth_orig_seq = NULL;
    bwa_tests::OptGuard opt;
    opt.opt->meth_chimera_qc = 0;
    bwa_tests::RecordAlns alns;
    for (int rev : {0, 1}) {
        CAPTURE(rev);
        mem_aln_t a = mapped(alns);
        a.is_rev = rev;
        auto b = record(ref, read, opt.opt, a);
        std::string seq;
        const uint8_t *packed = bam_get_seq(b.get());
        for (int i = 0; i < b->core.l_qseq; ++i) seq += seq_nt16_str[bam_seqi(packed, i)];
        CHECK(seq == (rev ? "CATTGCNGCA" : "TGCNGCAATG"));
    }
}
