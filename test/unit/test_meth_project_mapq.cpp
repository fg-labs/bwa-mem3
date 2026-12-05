// Hand-scored source-space oracles: projection must not reprice against the
// destination sequence, lose real grouping losers, or match by vector index.
#include "htslib/sam.h"
#include "doctest/doctest.h"
#include "meth_bam.h"
#include "fastmap.h"
#include <memory>
#include "bwamem.h"
#include "alt_lift.h"
#include "meth_model.h"
#include "meth_opts.h"
#include "ksw.h"
#include "meth_orig_ref_fixture.h"
#include "temp_path.h"
#include "run_in_child.h"
#include "stderr_capture.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unistd.h>
#include <vector>

// Internal pipeline entry: drive its real growth/slice/fused path without CLI
// validation or an external index (zero-base reads take the existing no-seed path).
ktp_data_t *kt_pipeline(void *, int, void *, mem_opt_t *, worker_t &);

namespace {
struct ProjectFixture {
    mem_opt_t *opt = mem_opt_init();
    meth_test::OrigRefFixture ref;
    bntann1_t anns[3]{};
    alt_lift_t *lift = nullptr;
    std::string query = std::string(150, 'C');
    bseq1_t read{};
    const uint8_t *saved_pac = g_meth_orig_pac;

    static std::string sequence() {
        std::string s(1300, 'C');
        s[75] = s[475] = 'T';
        return s;
    }
    explicit ProjectFixture(bool reverse = false) : ref(sequence()) {
        const char *names[] = {"primary", "alt1", "alt2"};
        for (int i = 0; i < 3; ++i) {
            anns[i].name = const_cast<char *>(names[i]);
            anns[i].anno = const_cast<char *>("");
            anns[i].offset = i == 0 ? 0 : 1000 + (i - 1) * 150;
            anns[i].len = i == 0 ? 1000 : 150;
            anns[i].is_alt = i != 0;
        }
        ref.bns.n_seqs = 3;
        ref.bns.anns = anns;
        char path[4096];
        const int fd = bwa_test_mkstemp(path, sizeof(path), "meth_project");
        REQUIRE(fd >= 0);
        FILE *fp = fdopen(fd, "w");
        REQUIRE(fp != nullptr);
        fprintf(fp, "alt1\t%d\tprimary\t1\t60\t150M\t*\t0\t0\t*\t*\n", reverse ? 16 : 0);
        fputs("alt2\t0\tprimary\t1\t60\t150M\t*\t0\t0\t*\t*\n", fp);
        REQUIRE(fclose(fp) == 0);
        lift = alt_lift_load(path, &ref.bns);
        unlink(path);
        REQUIRE(lift != nullptr);
        meth_cli_t cli{};
        cli.mapq_supported = 1;
        REQUIRE(meth_opts_parse(OPT_METH, nullptr, opt, &cli) == 1);
        meth_opts_finalize(opt, &cli);
        meth_model_fill_mats(opt);
        opt->alt_lift = lift;
        read.name = const_cast<char *>("meth-project");
        read.l_seq = 150;
        read.seq = &query[0];
        read.meth_orig_seq = &query[0];
        g_meth_orig_pac = ref.pac.data();
    }
    void clear_records() {
        free(read.sam); read.sam = nullptr;
        for (int i = 0; i < read.n_bams; ++i) bam_destroy1((bam1_t *) read.bams[i]);
        free(read.bams); read.bams = nullptr; read.n_bams = read.cap_bams = 0;
    }
    ~ProjectFixture() {
        clear_records(); g_meth_orig_pac = saved_pac;
        alt_lift_destroy(lift); free(opt);
    }
    void base(int64_t pos, char c) {
        ref.pac[pos >> 2] &= (uint8_t) ~(3u << ((~pos & 3) << 1));
        meth_test::pac_pack_set(ref.pac.data(), pos, meth_test::base_to_2bit(c));
    }
    mem_alnreg_t region(int rid, int start, int score, int qb = 0, int qe = 150) {
        mem_alnreg_t a{};
        a.rid = rid;
        a.rb = anns[rid].offset + start;
        a.re = a.rb + qe - qb;
        a.qb = qb; a.qe = qe;
        a.score = a.truesc = score;
        a.w = opt->w;
        a.seedcov = qe - qb;
        a.secondary = a.secondary_all = -1;
        a.is_alt = rid != 0;
        a.meth_hypothesis = a.meth_strand_hyp = 1;
        return a;
    }
    std::vector<mem_alnreg_t> shadow(std::vector<mem_alnreg_t> &source, int capped_w = 0) {
        mem_alnreg_v snapshot{source.size(), source.size(), source.data(), capped_w};
        std::vector<mem_alnreg_t> out;
        mem_meth_project_regions(opt, &ref.bns, ref.pac.data(), &read, &snapshot, &out);
        return out;
    }
    std::vector<mem_alnreg_t> real(std::vector<mem_alnreg_t> source) {
        source.resize(mem_alt_project(opt, &ref.bns, (int) source.size(), source.data()));
        if (opt->alt_project_primary) {
            mem_alnreg_t oa{};
            source.resize(mem_alt_drop_unlifted(opt, (int) source.size(), source.data(), &oa));
        }
        mem_mark_primary_se(opt, (int) source.size(), source.data(), 17);
        return source;
    }
    std::vector<int> caps(std::vector<mem_alnreg_t> &source, std::vector<mem_alnreg_t> &real, int capped_w = 0) {
        mem_alnreg_v snapshot{source.size(), source.size(), source.data(), capped_w};
        mem_alnreg_v v{real.size(), real.size(), real.data(), 0};
        std::vector<int> cap(real.size(), 255);
        CHECK(mem_meth_project_se_caps(opt, &ref.bns, ref.pac.data(), &read, &v, &snapshot, 17, cap.data()) == 1);
        return cap;
    }
};
// A fresh process isolates the cached trace flag without changing the parent
// environment or adding a production test hook. This also runs in plain make test.
bool accounting_trace_child(const char *test_case = "unmatched diagnostics use final uncapped emitted MAPQ",
                            bool enabled = true) {
    if (getenv("BWA_TEST_METH_PROJECT_ACCOUNTING_CHILD")) return true;
    const std::string binary = doctest::getContextOptions()->binary_name.c_str();
    const int status = bwa_tests::run_in_child([&] {
        if (enabled) setenv("BWAMEM3_ALT_PROJECT_TRACE", "meth-project", 1);
        else unsetenv("BWAMEM3_ALT_PROJECT_TRACE");
        setenv("BWA_TEST_METH_PROJECT_ACCOUNTING_CHILD", "1", 1);
        execl(binary.c_str(), binary.c_str(), "--test-suite=unit/meth_project_mapq",
              (std::string("--test-case=") + test_case).c_str(), (char *) nullptr);
        _exit(127);
    });
    CHECK(WIFEXITED(status));
    if (WIFEXITED(status)) CHECK(WEXITSTATUS(status) == 0);
    return false;
}

size_t unmatched_count() {
    bwa_tests::StderrCapture capture;
    mem_meth_project_trace_stats();
    const std::string text = capture.text(), key = "\tunmatched=";
    const auto at = text.find(key);
    REQUIRE(at != std::string::npos);
    return (size_t) std::stoull(text.substr(at + key.size()));
}

struct ProjectPairFixture : ProjectFixture {
    bseq1_t reads[2]{};
    std::string mate = std::string(150, 'C');
    mem_pestat_t pes[4]{};
    std::unique_ptr<mem_cache> cache{new mem_cache{}};
    std::vector<mem_alnreg_t> source[2], real_regs[2];
    mem_alnreg_v sources[2]{}, regs[2]{};
    int32_t gcnt = 0;
    ProjectPairFixture() {
        opt->flag |= MEM_F_NO_RESCUE;
        reads[0] = reads[1] = read;
        reads[1].seq = reads[1].meth_orig_seq = &mate[0];
        for (auto &p : pes) p.failed = 1;
        // Same-strand model: two 150-base placements, starts 300 apart.
        pes[0].failed = 0; pes[0].avg = 300; pes[0].std = 30;
        pes[0].low = 180; pes[0].high = 420;
    }
    void setup() {
        for (int e = 0; e < 2; ++e) {
            real_regs[e] = real(source[e]);
            free(regs[e].a);
            regs[e] = {real_regs[e].size(), real_regs[e].size(), nullptr, 0};
            if (regs[e].n) {
                regs[e].a = (mem_alnreg_t *) malloc(regs[e].n * sizeof(mem_alnreg_t));
                REQUIRE(regs[e].a != nullptr);
                memcpy(regs[e].a, real_regs[e].data(), regs[e].n * sizeof(mem_alnreg_t));
            }
            bool alt = false;
            for (auto &r : source[e]) alt |= r.is_alt != 0;
            sources[e] = alt ? mem_alnreg_v{source[e].size(), source[e].size(), source[e].data(), 0}
                             : mem_alnreg_v{};
        }
    }
    void emit() {
        mem_sam_pe_batch_post(opt, &ref.bns, ref.pac.data(), pes, 17, reads, regs,
                              nullptr, cache.get(), gcnt, 0, nullptr, sources);
    }
    mem_meth_blind_pe_t resolve() {
        mem_meth_blind_pe_t b{};
        int n[2], z[2], q[2], flags, paired;
        mem_pair_resolve_batch_post(opt, &ref.bns, ref.pac.data(), pes, 17, reads, regs,
                                    nullptr, cache.get(), gcnt, 0, n, z, q, &flags, &paired, &b, sources);
        return b;
    }
    ~ProjectPairFixture() {
        for (auto &v : regs) free(v.a);
        for (auto &s : reads) {
            for (int j = 0; j < s.n_bams; ++j) bam_destroy1((bam1_t *) s.bams[j]);
            free(s.bams); free(s.sam);
        }
    }
};

}

TEST_SUITE("unit/meth_project_mapq") {

TEST_CASE("PE source150 versus145 becomes a blind tie without changing either real placement") {
    ProjectPairFixture f;
    f.source[0] = {f.region(1, 0, 150), f.region(0, 400, 145)};
    f.source[1] = {f.region(0, 300, 150), f.region(0, 700, 150)};
    f.setup();
    const auto source0 = f.source[0], source1 = f.source[1];
    f.emit();
    for (int e = 0; e < 2; ++e) {
        REQUIRE(f.reads[e].n_bams == 1);
        const auto *b = (bam1_t *) f.reads[e].bams[0];
        CHECK(b->core.pos == (e ? 300 : 0));
        CHECK(b->core.qual == 0);
        CHECK((b->core.flag & BAM_FPROPER_PAIR) != 0);
        REQUIRE(bam_aux_get(b, "AS") != nullptr);
        CHECK(bam_aux2i(bam_aux_get(b, "AS")) == 150);
    }
    CHECK(memcmp(f.source[0].data(), source0.data(), source0.size() * sizeof(mem_alnreg_t)) == 0);
    CHECK(memcmp(f.source[1].data(), source1.data(), source1.size() * sizeof(mem_alnreg_t)) == 0);
}

TEST_CASE("PE shadow can switch same-locus haplotype without an index mismatch cap") {
    ProjectPairFixture f;
    f.base(1075, 'A'); f.base(1224, 'T'); f.base(1225, 'T');
    f.source[0] = {f.region(1, 0, 145), f.region(2, 0, 140)};
    f.source[1] = {f.region(0, 300, 150)};
    f.setup();
    auto b = f.resolve();
    REQUIRE(b.on == 1);
    REQUIRE(b.a[0].n == 1);
    CHECK(b.a[0].a[0].alt_source_rid == 2);
    CHECK(b.a[0].a[0].score == 150);
    CHECK(f.regs[0].a[0].alt_source_rid == 1);
    CHECK(f.regs[0].a[0].score == 145);
    CHECK(mem_meth_blind_pe_cap(f.opt, &b, 0, &f.regs[0].a[0]) == 60);
}

TEST_CASE("PE mixed ALT-free entry competitor is source-repriced too") {
    ProjectPairFixture f;
    f.source[0] = {f.region(1, 0, 150)};
    // R2 has no source snapshot, but C/T at475 frees its competitor:145->150.
    f.source[1] = {f.region(0, 700, 150), f.region(0, 400, 145)};
    f.setup();
    REQUIRE(f.sources[1].a == nullptr);
    auto b = f.resolve();
    REQUIRE(b.on == 1);
    bool found = false;
    for (size_t k = 0; k < b.a[1].n; ++k)
        if (b.a[1].a[k].rb == 400) { CHECK(b.a[1].a[k].score == 150); found = true; }
    CHECK(found);
}


TEST_CASE("PE each emitted end matches its own locus, not its mate or index") {
    ProjectPairFixture f;
    f.base(1075, 'A');
    for (int p = 470; p < 474; ++p) f.base(p, 'T');
    f.source[0] = {f.region(1, 0, 145), f.region(0, 400, 125)};
    f.source[1] = {f.region(0, 700, 150)};
    f.pes[0].high = 1000; f.pes[0].low = 1;
    f.pes[0].avg = 500; f.pes[0].std = 10000;
    f.setup();
    auto b = f.resolve();
    REQUIRE(b.on == 1);
    REQUIRE(b.paired == 1);
    CHECK(b.a[0].a[b.z[0]].rb == 400);
    CHECK(mem_meth_blind_pe_cap(f.opt, &b, 0, &f.regs[0].a[0]) == 0);
    CHECK(mem_meth_blind_pe_cap(f.opt, &b, 1, &f.regs[1].a[0]) > 0);
    auto absent = f.regs[1].a[0]; absent.rb = 900; absent.re = 1000;
    CHECK(mem_meth_blind_pe_cap(f.opt, &b, 1, &absent) == 0);
    CHECK(mem_meth_blind_pe_cap(f.opt, &b, 1, &absent, false) == 0);
}

TEST_CASE("PE real fallback consumes a paired shadow and supplementary SE caps") {
    ProjectPairFixture f;
    f.source[0] = {f.region(1, 60, 90, 60, 150), f.region(0, 800, 60, 0, 60)};
    f.source[1] = {f.region(0, 300, 150)};
    f.setup();
    const auto shadow = f.resolve();
    REQUIRE(shadow.on == 1);
    REQUIRE(shadow.paired == 1); // real's disjoint split becomes shadow-secondary after source extension.
    CHECK(mem_meth_blind_pe_cap(f.opt, &shadow, 0, &f.regs[0].a[0]) > 0);
    f.setup(); f.emit();
    REQUIRE(f.reads[0].n_bams == 2);
    const auto *primary = (bam1_t *) f.reads[0].bams[0];
    const auto *supp = (bam1_t *) f.reads[0].bams[1];
    CHECK(primary->core.pos == 60);
    CHECK(supp->core.pos == 800);
    CHECK((supp->core.flag & BAM_FSUPPLEMENTARY) != 0);
    CHECK(supp->core.qual == 0);
    REQUIRE(bam_aux_get(supp, "YQ") != nullptr);
    CHECK(bam_aux2i(bam_aux_get(supp, "AS")) == 60);
}

TEST_CASE("PE projection eligibility is whole-pair and all-zero emissions may skip") {
    ProjectPairFixture f;
    f.source[0] = {f.region(1, 0, 150)};
    f.source[1] = {f.region(0, 300, 150)};
    f.setup();
    f.opt->meth_mapq_max_len = 149;
    CHECK(f.resolve().on == 0);
    f.opt->meth_mapq_max_len = 150;
    f.mate.assign(151, 'C'); f.reads[1].l_seq = 151;
    f.reads[1].seq = f.reads[1].meth_orig_seq = &f.mate[0];
    CHECK(f.resolve().on == 1); // either eligible end enables BOTH ends.
    f.mate.assign(150, 'C'); f.reads[1].l_seq = 150;
    f.reads[1].seq = f.reads[1].meth_orig_seq = &f.mate[0];
    f.opt->meth_mapq_max_len = 0;
    for (auto &v : f.regs) v.a[0].frac_rep = 1;
    CHECK(f.resolve().on == 0);
    // Reset source slots and arrays across reuse: no stale selected mate.
    f.source[0].clear(); f.source[1].clear(); f.setup();
    CHECK(f.resolve().on == 0);
    f.emit();
    for (auto &r : f.reads) {
        REQUIRE(r.n_bams == 1);
        CHECK((((bam1_t *)r.bams[0])->core.flag & BAM_FUNMAP) != 0);
    }
}

TEST_CASE("PE rescued real dedup loser can become the independent shadow representative") {
    ProjectPairFixture f;
    for (int p = 0; p < 1000; ++p) f.base(p, 'T');
    for (int p = 600; p < 650; ++p) f.base(p, 'G');
    for (int p = 650; p < 750; ++p) f.base(p, 'A');
    for (int p = 800; p < 900; ++p) f.base(p, 'A');
    f.mate.assign(150, 'G'); f.reads[1].seq = f.reads[1].meth_orig_seq = &f.mate[0];
    f.source[0] = {f.region(1, 0, 150)};
    auto entry = f.region(0, 600, 50, 2, 52);
    entry.meth_hypothesis = entry.meth_strand_hyp = 0;
    entry.chain_n_hits = 7;
    f.source[1] = {entry}; f.setup();
    f.opt->flag &= ~MEM_F_NO_RESCUE;
    f.pes[0].low = 601; f.pes[0].high = 800; f.pes[0].avg = 700;
    int32_t gar[16]; std::fill(gar, gar + 16, -1);
    f.cache->seqPairArrayAux[0] = (SeqPair *)gar;
    auto b = f.resolve();
    REQUIRE(f.regs[1].n == 1);
    CHECK(f.regs[1].a[0].score == 50);
    CHECK(f.regs[1].a[0].chain_n_hits == 7); // real discarded the 49-base rescue.
    REQUIRE(b.on == 1);
    REQUIRE(b.a[1].n == 1);
    CHECK(b.a[1].a[0].score == 149); // entry extends to148; copied rescue extends to149.
    CHECK(b.a[1].a[0].chain_n_hits == 1); // copied rescue, not the entry region.
    CHECK(b.a[1].a[0].csub == 149); // freed best ends beyond the GENOMIC best's exclusion zone.
}

TEST_CASE("PE diagnostics count final positive actual emissions once") {
    if (!accounting_trace_child("PE diagnostics count final positive actual emissions once")) return;
    ProjectPairFixture f;
    bool fallback = false, zero = false;
    SUBCASE("direct pair") {}
    SUBCASE("anchored fallback") { fallback = true; }
    SUBCASE("zero uncapped pair does not count") { zero = true; }
    SUBCASE("matched zero-cap tie does not count") {
        f.source[0] = {f.region(1, 0, 150)};
        f.source[1] = {f.region(0, 300, 150)};
        f.setup();
        f.source[0][0].csub = 150; // zero cap at the same selected locus, not absence.
        const size_t before = unmatched_count();
        f.emit();
        CHECK(unmatched_count() == before);
        return;
    }
    f.source[0] = {f.region(1, 0, 150)};
    f.source[1] = {f.region(0, 300, 150)};
    f.setup();
    // Hand source/shadow census with a genuinely absent emitted primary locus.
    f.source[0][0] = f.region(2, 0, 150);
    f.lift->a[2].tpos = 400;
    for (int i = 0; i <= f.lift->a[2].n_cigar; ++i) f.lift->a[2].roff[i] += 400;
    if (fallback) f.opt->flag |= MEM_F_NOPAIRING;
    if (zero) for (auto &v : f.regs) v.a[0].frac_rep = 1;
    const size_t before = unmatched_count();
    f.emit();
    CHECK(unmatched_count() - before == (zero ? 0 : 1));
    for (int e = 0; e < 2; ++e) {
        REQUIRE(f.reads[e].n_bams == 1);
        const auto *b = (bam1_t *) f.reads[e].bams[0];
        CHECK(b->core.pos == (e ? 300 : 0));
        CHECK(bam_aux2i(bam_aux_get(b, "AS")) == 150);
    }
}

TEST_CASE("PE ALT supplementary cap and diagnostics use final hard-cap ceiling") {
    if (!accounting_trace_child("PE ALT supplementary cap and diagnostics use final hard-cap ceiling")) return;
    ProjectPairFixture f;
    bool hard = false;
    SUBCASE("unmatched positive ALT emission counts once") {}
    SUBCASE("hard-capped ALT emission neither counts nor writes YQ") { hard = true; }
    f.lift->a[2].trid = -1;
    f.base(1075, 'A');
    auto alt = f.region(2, 0, 150); alt.chain_n_hits = 2;
    f.source[0] = {f.region(1, 0, 145), alt};
    f.source[1] = {f.region(0, 300, 150)};
    f.setup();
    if (hard) f.opt->supp_rep_hard_cap = 2;
    f.sources[0].n = 1; // shadow has no surviving placement for the emitted ALT.
    const auto count = unmatched_count();
    f.emit();
    REQUIRE(f.reads[0].n_bams == 2);
    const auto *supp = (bam1_t *)f.reads[0].bams[1];
    CHECK(supp->core.tid == 2);
    CHECK(supp->core.qual == 0);
    CHECK((supp->core.flag & BAM_FSUPPLEMENTARY) != 0);
    CHECK(unmatched_count() - count == (hard ? 0 : 1));
    CHECK((bam_aux_get(supp, "YQ") != nullptr) == !hard);
    CHECK(bam_aux2i(bam_aux_get(supp, "AS")) == 150);
}

TEST_CASE("PE one unmapped end emits without a spurious placement cap") {
    ProjectPairFixture f;
    f.source[0] = {f.region(1, 0, 150)}; f.setup(); f.emit();
    REQUIRE(f.reads[0].n_bams == 1);
    REQUIRE(f.reads[1].n_bams == 1);
    const auto *mapped = (bam1_t *)f.reads[0].bams[0];
    const auto *unmapped = (bam1_t *)f.reads[1].bams[0];
    CHECK(mapped->core.pos == 0);
    CHECK(mapped->core.qual == 60);
    CHECK((mapped->core.flag & BAM_FMUNMAP) != 0);
    CHECK((unmapped->core.flag & BAM_FUNMAP) != 0);
    CHECK(bam_aux_get(mapped, "YQ") == nullptr);
}

TEST_CASE("PE no snapshots is byte-identical to projection-off under the same insert model") {
    ProjectPairFixture f;
    // Genomic 150 versus 145; freeing the competitor's C/T cell makes a tie.
    f.base(75, 'C');
    f.source[0] = {f.region(0, 0, 150), f.region(0, 400, 145)};
    f.source[1] = {f.region(0, 300, 150), f.region(0, 700, 150)};
    for (bool scoring : {true, false}) {
        f.opt->meth_mapq = scoring ? MEM_METH_MAPQ_SCORING : MEM_METH_MAPQ_CONVERSION_BLIND;
        std::vector<bam1_core_t> cores;
        std::vector<std::vector<uint8_t>> payloads;
        for (int projection = 0; projection < 2; ++projection) {
            CAPTURE(scoring);
            CAPTURE(projection);
            f.opt->alt_lift = projection ? f.lift : nullptr;
            f.setup();
            for (const auto &src : f.sources) {
                REQUIRE(src.a == nullptr);
                CHECK(src.n == 0);
                CHECK(src.m == 0);
            }
            f.emit();
            for (int e = 0; e < 2; ++e) {
                auto &s = f.reads[e];
                REQUIRE(s.n_bams == 1);
                const auto *b = (bam1_t *)s.bams[0];
                CHECK(b->core.tid == 0);
                CHECK(b->core.pos == (e ? 300 : 0));
                CHECK((b->core.flag & BAM_FPROPER_PAIR) != 0);
                CHECK(b->core.qual == (scoring ? 27 : 0));
                REQUIRE(bam_aux_get(b, "MQ") != nullptr);
                CHECK(bam_aux2i(bam_aux_get(b, "MQ")) == (scoring ? 27 : 0));
                if (scoring) CHECK(bam_aux_get(b, "YQ") == nullptr);
                else {
                    REQUIRE(bam_aux_get(b, "YQ") != nullptr);
                    CHECK(bam_aux2i(bam_aux_get(b, "YQ")) == 27);
                    CHECK(b->core.qual < bam_aux2i(bam_aux_get(b, "YQ")));
                }
                if (!projection) {
                    cores.push_back(b->core); payloads.emplace_back(b->data, b->data + b->l_data);
                } else {
                    CHECK(memcmp(&b->core, &cores[e], sizeof(b->core)) == 0);
                    CHECK(std::vector<uint8_t>(b->data, b->data + b->l_data) == payloads[e]);
                }
                bam_destroy1((bam1_t *)s.bams[0]); free(s.bams);
                s.bams = nullptr; s.n_bams = s.cap_bams = 0;
            }
        }
    }
}

TEST_CASE("PE worker emission consumes adjacent snapshots and releases both pair slots") {
    ProjectPairFixture f;
    f.source[0] = {f.region(1, 0, 150), f.region(0, 400, 145)};
    f.setup();
    f.opt->flag |= MEM_F_PE | MEM_F_NOPAIRING;
    bwa_tests::QuietStderr quiet;
    std::unique_ptr<worker_t> w(new worker_t{});
    worker_alloc(f.opt, *w, 2, 1);
    w->meth_orig_bns = &f.ref.bns; w->meth_orig_pac = f.ref.pac.data();
    for (int e = 0; e < 2; ++e) {
        w->regs[e] = f.regs[e]; f.regs[e] = {};
        if (f.sources[e].a) mem_meth_project_capture(&f.sources[e], &w->alt_src[e]);
    }
    mem_pair_and_emit_cohort(f.opt, 34, 2, f.reads, nullptr, *w);
    REQUIRE(f.reads[0].n_bams == 1);
    const auto *b = (bam1_t *)f.reads[0].bams[0];
    CHECK(b->core.pos == 0);
    CHECK(b->core.qual == 0);
    REQUIRE(bam_aux_get(b, "YQ") != nullptr);
    for (int e = 0; e < 2; ++e) {
        CHECK(w->alt_src[e].a == nullptr);
        CHECK(w->alt_src[e].n == 0);
        w->regs[e] = {}; // the shipped worker already freed each real vector.
    }
    worker_free(*w, 1);
}

TEST_CASE("PE fused cohort growth restores adjacent source slice offsets") {
    ProjectPairFixture f;
    f.opt->flag |= MEM_F_PE;
    bwa_tests::QuietStderr quiet;
    std::unique_ptr<worker_t> w(new worker_t{});
    worker_alloc(f.opt, *w, 2, 1);
    w->opt = f.opt; w->meth_orig_bns = &f.ref.bns; w->meth_orig_pac = f.ref.pac.data();
    std::vector<uint8_t> original(2600, 1); w->meth_orig_ref_string = original.data();
    auto r = f.region(1, 0, 150);
    mem_alnreg_v source{1, 1, &r, 19};
    mem_meth_project_capture(&source, &w->alt_src[0]);
    auto *saved = w->alt_src[0].a;
    ktp_aux_t aux{}; aux.opt = f.opt; aux.pes0 = f.pes;
    aux.cohort_n = aux.cohort_cap = 2;
    aux.cohort_seqs = (bseq1_t *)calloc(2, sizeof(bseq1_t)); REQUIRE(aux.cohort_seqs != nullptr);
    for (int slice = 1; slice <= 2; ++slice) {
        ktp_data_t item{}; item.n_seqs = 2;
        item.seqs = (bseq1_t *)calloc(2, sizeof(bseq1_t)); REQUIRE(item.seqs != nullptr);
        for (int e = 0; e < 2; ++e) {
            item.seqs[e].name = const_cast<char *>("empty-pair");
            item.seqs[e].seq = item.seqs[e].meth_orig_seq = const_cast<char *>("");
        }
        REQUIRE(kt_pipeline(&aux, 1, &item, f.opt, *w) == &item);
        CHECK(w->nreads == 2 + 2 * slice);
        CHECK(w->alt_src[0].a == saved);
        CHECK(w->alt_src[0].capped_w == 19);
        CHECK(memcmp(saved, &r, sizeof(r)) == 0);
        for (int e = 2 * slice; e < 2 * slice + 2; ++e) {
            CHECK(w->alt_src[e].a == nullptr);
            REQUIRE(aux.cohort_seqs[e].n_bams == 1);
            const auto *b = (bam1_t *)aux.cohort_seqs[e].bams[0];
            CHECK((b->core.flag & (BAM_FPAIRED | BAM_FUNMAP)) == (BAM_FPAIRED | BAM_FUNMAP));
        }
    }
    for (int i = 2; i < aux.cohort_n; ++i) {
        auto &s = aux.cohort_seqs[i];
        for (int j = 0; j < s.n_bams; ++j) bam_destroy1((bam1_t *)s.bams[j]);
        free(s.bams);
    }
    free(aux.cohort_seqs); worker_free(*w, 1);
}

TEST_CASE("PE shadow preserves complete real selection and all nonconfidence BAM bytes") {
    ProjectPairFixture f;
    f.source[0] = {f.region(1, 0, 150), f.region(0, 400, 145)};
    f.source[1] = {f.region(0, 300, 150), f.region(0, 700, 150)};
    const auto model = std::vector<mem_pestat_t>(f.pes, f.pes + 4);
    std::vector<mem_alnreg_t> selected[2];
    std::vector<bam1_core_t> cores;
    std::vector<std::vector<uint8_t>> payloads;
    for (int scoring = 0; scoring < 2; ++scoring) {
        f.opt->meth_mapq = scoring ? MEM_METH_MAPQ_SCORING : MEM_METH_MAPQ_CONVERSION_BLIND;
        f.setup(); f.emit();
        CHECK(memcmp(f.pes, model.data(), sizeof(f.pes)) == 0);
        CHECK(f.gcnt == 0);
        for (int e = 0; e < 2; ++e) {
            auto &v = f.regs[e]; auto &s = f.reads[e];
            if (!scoring) selected[e].assign(v.a, v.a + v.n);
            else {
                REQUIRE(v.n == selected[e].size());
                CHECK(memcmp(v.a, selected[e].data(), v.n * sizeof(mem_alnreg_t)) == 0);
            }
            REQUIRE(s.n_bams == 1);
            auto *copy = bam_dup1((bam1_t *)s.bams[0]); REQUIRE(copy != nullptr);
            for (const char *tag : {"YQ", "MQ"}) {
                auto *p = bam_aux_get(copy, tag);
                if (p) REQUIRE(bam_aux_del(copy, p) == 0);
            }
            copy->core.qual = 0;
            if (!scoring) {
                cores.push_back(copy->core); payloads.emplace_back(copy->data, copy->data + copy->l_data);
            } else {
                CHECK(memcmp(&copy->core, &cores[e], sizeof(copy->core)) == 0);
                CHECK(std::vector<uint8_t>(copy->data, copy->data + copy->l_data) == payloads[e]);
            }
            bam_destroy1(copy); bam_destroy1((bam1_t *)s.bams[0]); free(s.bams);
            s.bams = nullptr; s.n_bams = s.cap_bams = 0;
        }
    }
}

TEST_CASE("PE keep-alt rescued copy is already on its final path and must not lift again") {
    ProjectPairFixture f;
    // Anchor straddles a clipped .alt segment and cannot lift; its rescued mate
    // lies entirely in M and WOULD lift if the shadow projected rescues again.
    char path[4096];
    const int fd = bwa_test_mkstemp(path, sizeof(path), "meth_project_rescue");
    REQUIRE(fd >= 0);
    FILE *fp = fdopen(fd, "w"); REQUIRE(fp != nullptr);
    fputs("alt1\t0\tprimary\t1\t60\t30S120M\t*\t0\t0\t*\t*\n", fp);
    REQUIRE(fclose(fp) == 0);
    auto *lift = alt_lift_load(path, &f.ref.bns); unlink(path); REQUIRE(lift != nullptr);
    alt_lift_destroy(f.lift); f.lift = lift; f.opt->alt_lift = lift;
    for (int p = 1060; p < 1120; ++p) f.base(p, 'G');
    f.reads[0].l_seq = f.reads[1].l_seq = 60;
    f.mate.assign(60, 'G'); f.reads[1].seq = f.reads[1].meth_orig_seq = &f.mate[0];
    f.source[0] = {f.region(1, 0, 60, 0, 60)};
    f.setup();
    REQUIRE(f.regs[0].n == 1);
    REQUIRE((int)f.regs[0].a[0].is_alt == 1);
    f.opt->flag &= ~MEM_F_NO_RESCUE;
    f.pes[0].low = 30; f.pes[0].high = 90; f.pes[0].avg = 60;
    int32_t gar[8]; std::fill(gar, gar + 8, -1);
    f.cache->seqPairArrayAux[0] = (SeqPair *)gar;
    auto b = f.resolve();
    REQUIRE(b.on == 1);
    REQUIRE(b.a[1].n == 1);
    CHECK(b.a[1].a[0].rid == 1);
    CHECK(b.a[1].a[0].rb == 1060);
    CHECK((int)b.a[1].a[0].is_alt == 1);
    REQUIRE(f.regs[1].n == 1);
    CHECK(mem_meth_blind_pe_cap(f.opt, &b, 1, &f.regs[1].a[0], false) == 60);
}

TEST_CASE("PE rescue-kmer csub uses the recorded band rather than the full genomic window") {
    ProjectPairFixture f;
    for (int p = 0; p < 1000; ++p) f.base(p, 'T');
    for (int p = 180; p < 240; ++p) f.base(p, 'A'); // blind-only competitor OUTSIDE the K-mer band.
    for (int p = 600; p < 650; ++p) f.base(p, 'G');
    f.mate.assign(150, 'G'); f.reads[1].seq = f.reads[1].meth_orig_seq = &f.mate[0];
    f.source[0] = {f.region(1, 0, 50, 0, 50)}; f.setup();
    f.opt->flag &= ~MEM_F_NO_RESCUE; f.opt->rescue_kmer = 6;
    f.pes[0].high = 600;
    int32_t gar[8]; std::fill(gar, gar + 8, -1); gar[0] = 0;
    f.cache->seqPairArrayAux[0] = (SeqPair *)gar;
    mem_cache::rescue_narrow_t narrow{420, 150}; // full [180,750), band [600,750).
    f.cache->rescue_narrow[0] = &narrow;
    std::vector<uint8_t> target(150, 3), query(150, 2);
    std::fill(target.begin(), target.begin() + 50, 2);
    int m = 5;
    const int8_t *mat = meth_model_mat(f.opt, 0, &m);
    kswr_t result = ksw_align2(150, query.data(), 150, target.data(), m, mat,
                               f.opt->o_del, f.opt->e_del, f.opt->o_ins, f.opt->e_ins,
                               KSW_XSUBO | KSW_XSTART | 19, nullptr);
    REQUIRE(result.score == 50);
    kswr_t *results = &result;
    mem_meth_blind_pe_t b{};
    int n[2], z[2], q[2], flags, paired;
    mem_pair_resolve_batch_post(f.opt, &f.ref.bns, f.ref.pac.data(), f.pes, 17, f.reads, f.regs,
                                &results, f.cache.get(), f.gcnt, 0, n, z, q, &flags, &paired, &b, f.sources);
    REQUIRE(b.on == 1);
    REQUIRE(b.a[1].n == 1);
    CHECK(b.a[1].a[0].rb == 600);
    CHECK(b.a[1].a[0].csub == -1);
    CHECK(f.regs[1].a[0].csub == -1);
}

TEST_CASE("PE zero-bound source anchor does not suppress rescue csub repricing") {
    ProjectPairFixture f;
    for (int p = 0; p < 1000; ++p) f.base(p, 'T');
    for (int p = 180; p < 240; ++p) f.base(p, 'A');
    for (int p = 600; p < 650; ++p) f.base(p, 'G');
    f.mate.assign(50, 'G'); f.reads[1].l_seq = 50;
    f.reads[1].seq = f.reads[1].meth_orig_seq = &f.mate[0];
    f.query.assign(150, 'A'); f.reads[0].seq = f.reads[0].meth_orig_seq = &f.query[0];
    for (int p = 1000; p < 1150; ++p) f.base(p, 'A');
    f.source[0] = {f.region(1, 0, 150)}; f.setup();
    f.opt->flag &= ~MEM_F_NO_RESCUE; f.pes[0].high = 650;
    int32_t gar[8]; std::fill(gar, gar + 8, -1);
    f.cache->seqPairArrayAux[0] = (SeqPair *)gar;
    auto b = f.resolve();
    REQUIRE(b.on == 1);
    REQUIRE(b.a[1].n == 1);
    REQUIRE(f.regs[1].n == 1);
    std::vector<int> pc, pg; std::vector<uint8_t> query;
    mem_meth_blind_prefix(f.reads[0].meth_orig_seq, 150, &pc, &pg, &query);
    CHECK(mem_meth_blind_bound(f.opt, &f.ref.bns, pc, pg, &f.source[0][0]) == 0);
    CHECK(b.a[1].a[0].score == 50);
    CHECK(b.a[1].a[0].csub == 50);
    CHECK(f.regs[1].a[0].csub == -1);
}

TEST_CASE("PE rescue resource trace counts accepted copies per snapshotted pair and resets") {
    if (!accounting_trace_child("PE rescue resource trace counts accepted copies per snapshotted pair and resets")) return;
    auto stats = [] {
        bwa_tests::StderrCapture capture;
        mem_meth_project_trace_stats();
        return capture.text();
    };
    auto value = [](const std::string &text, const std::string &key) {
        const auto at = text.find("\t" + key + "=");
        REQUIRE(at != std::string::npos);
        return std::stoull(text.substr(at + key.size() + 2));
    };
    const auto before = stats();
    ProjectPairFixture f;
    for (int p = 0; p < 1000; ++p) f.base(p, 'T');
    for (int p = 180; p < 240; ++p) f.base(p, 'A');
    for (int p = 600; p < 650; ++p) f.base(p, 'G');
    f.mate.assign(150, 'G'); f.reads[1].seq = f.reads[1].meth_orig_seq = &f.mate[0];
    f.source[0] = {f.region(1, 0, 50, 0, 50), f.region(0, 80, 49, 0, 50)};
    f.setup(); f.opt->flag &= ~MEM_F_NO_RESCUE; f.pes[0].high = 500;
    int32_t gar[16]; std::fill(gar, gar + 16, -1);
    f.cache->seqPairArrayAux[0] = (SeqPair *)gar;
    REQUIRE(f.resolve().on == 1);
    const auto after = stats();
    CHECK(value(after, "snapshotted_pairs") - value(before, "snapshotted_pairs") == 1);
    CHECK(value(after, "rescue_copies") - value(before, "rescue_copies") == 2);
    // Same thread, new pair with a snapshot but no rescue: no stale copies.
    f.opt->flag |= MEM_F_NO_RESCUE;
    f.source[0] = {f.region(1, 0, 50, 0, 50)}; f.source[1].clear(); f.setup();
    auto b = f.resolve();
    REQUIRE(b.on == 1);
    CHECK(b.a[1].n == 0);
    const auto reused = stats();
    CHECK(value(reused, "snapshotted_pairs") - value(after, "snapshotted_pairs") == 1);
    CHECK(value(reused, "rescue_copies") == value(after, "rescue_copies"));
    CHECK(reused.find("\trescue_copies_per_pair=1.000000") != std::string::npos);
    // Capture is length-independent: an ineligible snapshotted pair contributes
    // zero rescue copies, but still belongs in the resource denominator.
    f.opt->meth_mapq_max_len = 1;
    CHECK(f.resolve().on == 0);
    const auto ineligible = stats();
    CHECK(value(ineligible, "snapshotted_pairs") - value(reused, "snapshotted_pairs") == 1);
    CHECK(value(ineligible, "rescue_copies") == value(reused, "rescue_copies"));
    // An ordinary ALT-free pair must neither copy rescues nor count a snapshot pair.
    f.opt->meth_mapq_max_len = 0;
    f.source[0] = {f.region(0, 300, 50, 0, 50)}; f.setup(); f.resolve();
    CHECK(value(stats(), "snapshotted_pairs") == value(ineligible, "snapshotted_pairs"));
}

TEST_CASE("PE rescue copies retain their own window csub before shared dedup") {
    ProjectPairFixture f;
    int anchors = 2;
    SUBCASE("first window alone gains an outside-zone competitor") { anchors = 1; }
    SUBCASE("second equal-span copy survives dedup with its own empty competitor window") {}
    for (int p = 0; p < 1000; ++p) f.base(p, 'T');
    for (int p = 180; p < 240; ++p) f.base(p, 'A');
    for (int p = 600; p < 650; ++p) f.base(p, 'G');
    f.mate.assign(150, 'G');
    f.reads[1].seq = f.reads[1].meth_orig_seq = &f.mate[0];
    f.source[0] = {f.region(1, 0, 50, 0, 50)};
    if (anchors == 2) f.source[0].push_back(f.region(0, 80, 49, 0, 50));
    f.setup();
    f.opt->flag &= ~MEM_F_NO_RESCUE;
    f.pes[0].high = 500; // windows [180,650) and [260,730), not the same csub domain.
    // Use the real scalar rescue path, not fabricated accepted regions.
    int32_t gar[16]; std::fill(gar, gar + 16, -1);
    f.cache->seqPairArrayAux[0] = (SeqPair *) gar;
    auto b = f.resolve();
    REQUIRE(b.on == 1);
    REQUIRE(b.a[1].n == 1);
    CHECK(b.a[1].a[0].rb == 600);
    CHECK(b.a[1].a[0].re == 650);
    CHECK(b.a[1].a[0].score == 50);
    CHECK(b.a[1].a[0].seedcov == 25);
    CHECK(b.a[1].a[0].chain_n_hits == 1);
    CHECK(b.a[1].a[0].csub == (anchors == 1 ? 60 : -1));
    REQUIRE(f.regs[1].n == 1);
    CHECK(f.regs[1].a[0].csub == -1); // ksw's absent second-best sentinel.
    CHECK(f.gcnt == anchors * 4);
    // Rescue grows the real kvec; free only its current buffer, not vector storage.
    free(f.regs[1].a); f.regs[1] = {};
}

TEST_CASE("PE missing eligible source snapshot fails instead of scoring a lifted destination") {
    ProjectFixture f;
    SUBCASE("lifted destination") {}
    SUBCASE("unlifted ALT also requires its source snapshot") { f.lift->a[1].trid = -1; }
    f.opt->flag |= MEM_F_NO_RESCUE;
    auto real = f.real({f.region(1, 0, 150)});
    mem_alnreg_v regs[2] = {{real.size(), real.size(), real.data(), 0}, {}};
    bseq1_t reads[2] = {f.read, f.read};
    std::unique_ptr<mem_cache> cache(new mem_cache{});
    mem_pestat_t pes[4]{};
    for (auto &p : pes) p.failed = 1;
    int32_t gcnt = 0;
    const int status = bwa_tests::run_in_child([&] {
        mem_sam_pe_batch_post(f.opt, &f.ref.bns, f.ref.pac.data(), pes, 17,
                              reads, regs, nullptr, cache.get(), gcnt, 0);
    });
    CHECK(WIFSIGNALED(status));
    if (WIFSIGNALED(status)) CHECK(WTERMSIG(status) == SIGABRT);
}

TEST_CASE("source-perfect ALT remains 150, mirror competitor becomes 150, never hybrid 155") {
    ProjectFixture f;
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150), f.region(0, 400, 145)};
    const auto before = source;
    const long demoted = mem_alt_primary_demoted();
    auto out = f.shadow(source);
    REQUIRE(out.size() == 2);
    CHECK(out[0].score == 150);
    CHECK(out[1].score == 150);
    CHECK(out[0].truesc == 150);
    CHECK(out[1].truesc == 150);
    CHECK(memcmp(source.data(), before.data(), source.size() * sizeof(source[0])) == 0);
    CHECK(mem_alt_primary_demoted() == demoted);
    auto real = f.real(source);
    const auto real_before = real;
    auto cap = f.caps(source, real);
    REQUIRE(real.size() == 2);
    REQUIRE(real[0].secondary < 0);
    CHECK(mem_approx_mapq_se(f.opt, &real[0]) > 0);
    CHECK(cap[0] == 0);
    CHECK(memcmp(real.data(), real_before.data(), real.size() * sizeof(real[0])) == 0);
}

TEST_CASE("a transversion advantage is not unconditionally zeroed") {
    ProjectFixture f;
    f.base(475, 'A'); // C/A is still penalized in the blind model.
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150), f.region(0, 400, 145)};
    auto out = f.shadow(source);
    REQUIRE(out.size() == 2);
    CHECK(out[0].score == 150);
    CHECK(out[1].score == 145);
    auto real = f.real(source);
    auto cap = f.caps(source, real);
    CHECK(cap[0] > 0);
    CHECK(cap[0] < 255);
}

TEST_CASE("real grouping loser becomes shadow representative at the same locus") {
    ProjectFixture f;
    f.base(1075, 'A'); // alt1: one transversion, 145 in either model.
    f.base(1224, 'T'); f.base(1225, 'T'); // alt2: 140 -> 150.
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 145), f.region(2, 0, 140)};
    auto real = f.real(source);
    REQUIRE(real.size() == 1);
    CHECK(real[0].alt_source_rid == 1);
    auto out = f.shadow(source);
    REQUIRE(out.size() == 1);
    CHECK(out[0].score == 150);
    CHECK(out[0].alt_source_rid == 2);
    auto cap = f.caps(source, real);
    CHECK(cap[0] == 60); // new haplotype at the SAME primary locus, not a competitor.
}

TEST_CASE("different shadow winner caps the real locus rather than the same array index") {
    ProjectFixture f;
    // Five mirror mismatches at a distinct primary locus: 125 -> 150.
    for (int p = 470; p < 474; ++p) f.base(p, 'T');
    f.base(1075, 'A');
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 145), f.region(0, 400, 125)};
    auto real = f.real(source);
    REQUIRE(real.size() == 2);
    CHECK(real[0].rb == 0);
    auto cap = f.caps(source, real);
    CHECK(cap[0] == 0); // matching shadow region is secondary to the OTHER locus.
}

TEST_CASE("capture owns all source candidates and capped weight, ALT-free capture stays empty") {
    ProjectFixture f;
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150), f.region(0, 400, 145)};
    mem_alnreg_v v{source.size(), source.size(), source.data(), 37}, snapshot{};
    mem_meth_project_capture(&v, &snapshot);
    REQUIRE(snapshot.a != nullptr);
    CHECK(snapshot.a != v.a);
    CHECK(snapshot.n == 2);
    CHECK(snapshot.m == 2);
    CHECK(snapshot.capped_w == 37);
    source[0].score = 1;
    CHECK(snapshot.a[0].score == 150);
    mem_meth_project_release(&snapshot);
    snapshot = {};
    source.erase(source.begin());
    v = {source.size(), source.size(), source.data(), 37};
    mem_meth_project_capture(&v, &snapshot);
    CHECK(snapshot.a == nullptr);
    CHECK(snapshot.n == 0);
    CHECK(snapshot.capped_w == 0);
}

TEST_CASE("source extension precedes lifting and primary-only filtering") {
    ProjectFixture f;
    for (int p = 1000; p < 1020; ++p) f.base(p, 'T'); // genomic left extension loses; blind extension gains.
    f.base(1075, 'T');
    auto source = std::vector<mem_alnreg_t>{f.region(1, 20, 125, 20, 150)};
    auto out = f.shadow(source);
    REQUIRE(out.size() == 1);
    CHECK(out[0].score == 150);
    CHECK(out[0].qb == 0);
    CHECK(out[0].qe == 150);
    CHECK(out[0].rb == 0);
    CHECK(out[0].re == 150);
    f.opt->alt_project_min_gap = 1;
    source.push_back(f.region(0, 400, 145));
    out = f.shadow(source);
    REQUIRE(out.size() == 2);
    const auto refused = std::find_if(out.begin(), out.end(), [](const mem_alnreg_t &r) { return r.is_alt != 0; });
    REQUIRE(refused != out.end()); // blind tie refuses the lift.
    CHECK(refused->rb == 1000);
    f.opt->alt_project_primary = 1;
    out = f.shadow(source);
    REQUIRE(out.size() == 1);
    CHECK(out[0].rid == 0);
    CHECK(out[0].rb == 400);
    CHECK(out[0].score == 150);
}

TEST_CASE("reverse lift transforms source hypothesis only after source repricing") {
    ProjectFixture f(true);
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150)};
    auto out = f.shadow(source);
    REQUIRE(out.size() == 1);
    CHECK(out[0].score == 150);
    CHECK(out[0].rb == 2450); // 2*1300 - 150.
    CHECK(out[0].re == 2600);
    CHECK((int) out[0].meth_hypothesis == 0);
    CHECK((int) out[0].meth_strand_hyp == 1);
}

// Emission route: these fail if mem_reg2sam ignores source snapshots or silently
// falls back when a real lifted hit has lost its provenance.
TEST_CASE("SE emission uses the source shadow, preserves scores and conditionally writes YQ") {
    ProjectFixture f;
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150), f.region(0, 400, 145)};
    auto real = f.real(source);
    const auto before = real;
    mem_alnreg_v v{real.size(), real.size(), real.data(), 0};
    mem_alnreg_v snapshot{source.size(), source.size(), source.data(), 0};
    mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &v, 0, nullptr, nullptr, 17, &snapshot);
    REQUIRE(f.read.n_bams == 1);
    const bam1_t *b = (bam1_t *) f.read.bams[0];
    CHECK(b->core.tid == 0);
    CHECK(b->core.pos == 0);
    CHECK(b->core.qual == 0);
    REQUIRE(b->core.n_cigar == 1);
    CHECK(bam_get_cigar(b)[0] == (150u << 4));
    REQUIRE(bam_aux_get(b, "AS") != nullptr);
    REQUIRE(bam_aux_get(b, "XS") != nullptr);
    CHECK(bam_aux2i(bam_aux_get(b, "AS")) == 150);
    CHECK(bam_aux2i(bam_aux_get(b, "XS")) == 145);
    CHECK(bam_aux_get(b, "YQ") != nullptr);
    CHECK(memcmp(real.data(), before.data(), real.size() * sizeof(real[0])) == 0);
    f.clear_records();
    f.opt->meth_mapq = MEM_METH_MAPQ_SCORING;
    mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &v, 0, nullptr, nullptr, 17, &snapshot);
    REQUIRE(f.read.n_bams == 1);
    CHECK(bam_aux_get((bam1_t *) f.read.bams[0], "YQ") == nullptr);
}

TEST_CASE("missing eligible source snapshot fails rather than repricing a lifted destination") {
    ProjectFixture f;
    auto real = f.real({f.region(1, 0, 150)});
    mem_alnreg_v v{real.size(), real.size(), real.data(), 0};
    const int status = bwa_tests::run_in_child([&] {
        mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &v, 0, nullptr, nullptr, 17);
    });
    CHECK(WIFSIGNALED(status));
    if (WIFSIGNALED(status)) CHECK(WTERMSIG(status) == SIGABRT);
}

TEST_CASE("capture is length-independent but cap consumers respect exact max-len boundary") {
    ProjectFixture f;
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150), f.region(0, 400, 145)};
    auto real = f.real(source);
    mem_alnreg_v v{real.size(), real.size(), real.data(), 0};
    mem_alnreg_v src{source.size(), source.size(), source.data(), 0}, snapshot{};
    f.opt->meth_mapq_max_len = 149;
    mem_meth_project_capture(&src, &snapshot);
    REQUIRE(snapshot.a != nullptr);
    for (int max_len : {149, 150, 151, 0}) {
        CAPTURE(max_len);
        f.opt->meth_mapq_max_len = max_len;
        int cap[2] = {255, 255};
        const int active = mem_meth_project_se_caps(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read,
                                                    &v, &snapshot, 17, cap);
        CHECK(active == (max_len != 149));
        CHECK(cap[0] == (max_len == 149 ? 255 : 0));
    }
    mem_meth_project_release(&snapshot);
}

TEST_CASE("no ALT candidate retains the ordinary SE conversion-blind cap") {
    ProjectFixture f;
    f.base(75, 'C'); // primary is 150; the mirror-T competitor is 145, then blind 150.
    for (bool scoring : {true, false}) {
        f.opt->meth_mapq = scoring ? MEM_METH_MAPQ_SCORING : MEM_METH_MAPQ_CONVERSION_BLIND;
        bam1_core_t core{};
        std::vector<uint8_t> payload;
        for (int projection = 0; projection < 2; ++projection) {
            CAPTURE(scoring);
            CAPTURE(projection);
            f.opt->alt_lift = projection ? f.lift : nullptr;
            auto real = f.real({f.region(0, 0, 150), f.region(0, 400, 145)});
            mem_alnreg_v v{real.size(), real.size(), real.data(), 0}, snapshot{};
            mem_meth_project_capture(&v, &snapshot);
            REQUIRE(snapshot.a == nullptr);
            CHECK(snapshot.n == 0);
            CHECK(snapshot.m == 0);
            mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &v, 0, nullptr, nullptr, 17, &snapshot);
            REQUIRE(f.read.n_bams == 1);
            const auto *b = (bam1_t *)f.read.bams[0];
            CHECK(b->core.tid == 0);
            CHECK(b->core.pos == 0);
            CHECK(b->core.qual == (scoring ? 8 : 0));
            if (scoring) CHECK(bam_aux_get(b, "YQ") == nullptr);
            else {
                REQUIRE(bam_aux_get(b, "YQ") != nullptr);
                CHECK(bam_aux2i(bam_aux_get(b, "YQ")) == 8);
                CHECK(b->core.qual < bam_aux2i(bam_aux_get(b, "YQ")));
            }
            if (!projection) {
                core = b->core; payload.assign(b->data, b->data + b->l_data);
            } else {
                CHECK(memcmp(&b->core, &core, sizeof(core)) == 0);
                CHECK(std::vector<uint8_t>(b->data, b->data + b->l_data) == payload);
            }
            f.clear_records();
        }
    }
}

TEST_CASE("source bound zero stays unchanged and all ALT drops are a valid snapshot") {
    ProjectFixture f;
    f.query.assign(150, 'A');
    f.read.seq = f.read.meth_orig_seq = &f.query[0];
    for (int p = 1000; p < 1150; ++p) f.base(p, 'A');
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150)};
    auto out = f.shadow(source);
    REQUIRE(out.size() == 1);
    CHECK(out[0].score == 150);
    CHECK(out[0].truesc == 150);
    f.lift->a[1].trid = -1; // no usable mapping for this ALT: primary policy drops it.
    f.opt->alt_project_primary = 1;
    out = f.shadow(source);
    CHECK(out.empty());
    std::vector<mem_alnreg_t> empty;
    auto cap = f.caps(source, empty);
    CHECK(cap.empty());
    mem_alnreg_v real{}, snapshot{source.size(), source.size(), source.data(), 0};
    mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &real, 0, nullptr, nullptr, 17, &snapshot);
    REQUIRE(f.read.n_bams == 1);
    CHECK((((bam1_t *) f.read.bams[0])->core.flag & BAM_FUNMAP) != 0);
}

TEST_CASE("absent, opposite strand, and disjoint split segments do not match the real placement") {
    ProjectFixture f;
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150)};
    auto real = f.real(source);
    REQUIRE(real.size() == 1);
    SUBCASE("absent primary locus") { real[0].rb += 400; real[0].re += 400; }
    SUBCASE("opposite strand") { real[0].rb = 2450; real[0].re = 2600; }
    SUBCASE("disjoint query segment") { source[0].qe = 60; source[0].re = 1060;
        source[0].score = source[0].truesc = 60;
        // Non-mirror read: prevent a permitted source extension from removing the split.
        f.query.assign(150, 'A'); f.read.meth_orig_seq = &f.query[0];
        real[0].qb = 90;
    }
    auto cap = f.caps(source, real);
    CHECK(cap[0] == 0);
}

TEST_CASE("multiple shadow split placements use the conservative minimum, not first or last match") {
    ProjectFixture f;
    f.query.assign(150, 'A'); f.read.meth_orig_seq = &f.query[0];
    // No mirror-able C in the query: zero source bound preserves the supplied
    // source spans. These two 60-base placements are disjoint on the read.
    auto source = std::vector<mem_alnreg_t>{f.region(0, 0, 60, 0, 60), f.region(0, 90, 60, 90, 150)};
    source[1].frac_rep = 0.5f; // independently known caps 60 and 30.
    auto real = std::vector<mem_alnreg_t>{f.region(0, 0, 150)};
    auto cap = f.caps(source, real);
    CHECK(cap[0] == 30);
    std::reverse(source.begin(), source.end());
    cap = f.caps(source, real);
    CHECK(cap[0] == 30);
}

TEST_CASE("SHADOW suppresses OA and real trace while preserving primary filtering") {
    if (!accounting_trace_child("SHADOW suppresses OA and real trace while preserving primary filtering")) return;
    ProjectFixture f;
    f.opt->alt_project_primary = 1;
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150)};
    mem_alnreg_t oa = f.region(0, 700, 83);
    const auto before = oa;
    bwa_tests::StderrCapture capture;
    const long demoted = mem_alt_primary_demoted();
    int n = 0;
    for (int i = 0; i < 128; ++i) {
        source[0] = f.region(1, 0, 150);
        n = mem_alt_project(f.opt, &f.ref.bns, 1, source.data(), f.read.name, 9, MEM_ALT_PASS_SHADOW);
        CHECK(n == 1);
    }
    // Force an unliftable region for the independent filtering pass.
    source[0] = f.region(2, 0, 150);
    n = mem_alt_drop_unlifted(f.opt, 1, source.data(), &oa, MEM_ALT_PASS_SHADOW);
    CHECK(n == 0);
    CHECK(memcmp(&oa, &before, sizeof(oa)) == 0);
    CHECK(mem_alt_primary_demoted() == demoted);
    CHECK(capture.text().empty());
    bwa_tests::StderrCapture control;
    source[0] = f.region(1, 0, 150);
    mem_alt_project(f.opt, &f.ref.bns, 1, source.data(), f.read.name, 9);
    CHECK(control.text().find("\tbegin\t") != std::string::npos); // shadow did not consume the real call budget.
}

TEST_CASE("snapshot release clears slots for reuse and frees independent region copies") {
    ProjectFixture f;
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150), f.region(0, 400, 145)};
    mem_alnreg_v src{source.size(), source.size(), source.data(), 37}, snapshot{};
    for (int i = 0; i < 3; ++i) {
        mem_meth_project_capture(&src, &snapshot);
        REQUIRE(snapshot.a != nullptr);
        mem_meth_project_release(&snapshot);
        CHECK(snapshot.a == nullptr);
        CHECK(snapshot.n == 0);
        CHECK(snapshot.m == 0);
        CHECK(snapshot.capped_w == 0);
    }
    source.erase(source.begin());
    src = {source.size(), source.size(), source.data(), 37};
    mem_meth_project_capture(&src, &snapshot);
    CHECK(snapshot.a == nullptr);
    mem_meth_project_release(&snapshot);
}

TEST_CASE("worker source slots allocate only for effective projection-blind and close with live copies") {
    ProjectFixture f;
    bwa_tests::QuietStderr quiet;
    for (int mode = 0; mode < 4; ++mode) {
        CAPTURE(mode);
        f.opt->meth_mode = mode != 1;
        f.opt->meth_mapq = mode == 2 ? MEM_METH_MAPQ_SCORING : MEM_METH_MAPQ_CONVERSION_BLIND;
        f.opt->alt_lift = mode == 3 ? nullptr : f.lift;
        std::unique_ptr<worker_t> w(new worker_t{});
        worker_alloc(f.opt, *w, 3, 1);
        CHECK(w->nreads == 3);
        if (mode == 0) {
            REQUIRE(w->alt_src != nullptr);
            for (int i = 0; i < 3; ++i) CHECK(w->alt_src[i].a == nullptr);
            auto r = f.region(1, 0, 150);
            mem_alnreg_v source{1, 1, &r, 19};
            mem_meth_project_capture(&source, &w->alt_src[2]);
            REQUIRE(w->alt_src[2].a != nullptr);
        } else CHECK(w->alt_src == nullptr);
        worker_free(*w, 1); // also frees an unconsumed copy on the close/error path.
        CHECK(w->alt_src == nullptr);
    }
}

TEST_CASE("kernel capture retains original candidates after dedup stamping and before projection") {
    ProjectFixture f;
    bwa_tests::QuietStderr quiet;
    std::unique_ptr<worker_t> w(new worker_t{});
    worker_alloc(f.opt, *w, 1, 1);
    std::vector<uint8_t> original(2600);
    const auto bases = ProjectFixture::sequence();
    for (int i = 0; i < 1300; ++i) {
        original[i] = meth_test::base_to_2bit(bases[i]);
        original[2599 - i] = 3 - original[i];
    }
    for (int repeat = 0; repeat < 2; ++repeat) {
        mem_seed_t seeds[2];
        seeds[0].rbeg = 1000; seeds[0].len = seeds[0].score = 150;
        seeds[1].rbeg = 400; seeds[1].len = seeds[1].score = 75;
        mem_chain_v chains{};
        chains.n = chains.m = 2;
        chains.capped_w = 37;
        chains.a = (mem_chain_t *) calloc(2, sizeof(mem_chain_t));
        REQUIRE(chains.a != nullptr);
        for (int i = 0; i < 2; ++i) {
            auto &c = chains.a[i];
            c.n = c.m = 1;
            c.rid = i == 0 ? 1 : 0;
            c.is_alt = i == 0;
            c.meth_hypothesis = 1;
            c.seeds = &seeds[i];
        }
        // Capture cannot consult length eligibility, including inside the kernel.
        f.opt->meth_mapq_max_len = 149;
        REQUIRE(mem_kernel2_core(nullptr, f.opt, &f.read, w->regs, 1, &chains, &w->mmc,
                                   original.data(), 0, &f.ref.bns, f.ref.pac.data(), nullptr, w->alt_src) == 1);
        REQUIRE(w->alt_src[0].a != nullptr);
        REQUIRE(w->alt_src[0].n == 2);
        CHECK(w->alt_src[0].capped_w == 37);
        CHECK(w->alt_src[0].a[0].rid == 1);
        CHECK(w->alt_src[0].a[0].rb == 1000);
        CHECK((int) w->alt_src[0].a[0].is_alt == 1);
        CHECK(w->alt_src[0].a[0].score == 150);
        CHECK(w->alt_src[0].a[1].rid == 0);
        CHECK(w->alt_src[0].a[1].score == 145);
        REQUIRE(w->regs[0].n == 2);
        CHECK(w->regs[0].a[0].rid == 0);
        CHECK(w->regs[0].a[0].rb == 0);
        CHECK((int) w->regs[0].a[0].alt_bw > 0);
        CHECK(w->regs[0].a != w->alt_src[0].a);
        free(w->regs[0].a); w->regs[0] = {};
        mem_meth_project_release(&w->alt_src[0]);
    }
    worker_free(*w, 1);
}

TEST_CASE("trace resource accounting returns to zero after copies and side-array capacity close") {
    if (!accounting_trace_child("trace resource accounting returns to zero after copies and side-array capacity close")) return;
    auto stats = [] {
        bwa_tests::StderrCapture capture;
        mem_meth_project_trace_stats();
        return capture.text();
    };
    auto value = [](const std::string &text, const std::string &key) {
        const auto at = text.find("\t" + key + "=");
        REQUIRE(at != std::string::npos);
        return std::stoull(text.substr(at + key.size() + 2));
    };
    ProjectFixture f;
    auto r = f.region(1, 0, 150);
    mem_alnreg_v src{1, 1, &r, 0}, snapshot{};
    CHECK(value(stats(), "live_bytes") == 0);
    mem_meth_project_account_slots(0, 2);
    CHECK(value(stats(), "live_bytes") == 2 * sizeof(mem_alnreg_v));
    mem_meth_project_capture(&src, &snapshot);
    REQUIRE(snapshot.a != nullptr);
    const size_t allocated = 2 * sizeof(mem_alnreg_v) + sizeof(mem_alnreg_t);
    const auto live = stats();
    CHECK(value(live, "live_bytes") == allocated);
    CHECK(value(live, "peak_live_bytes") == allocated);
    CHECK(value(live, "reads") == 1);
    CHECK(value(live, "snapshots") == 1);
    mem_meth_project_release(&snapshot);
    CHECK(value(stats(), "live_bytes") == 2 * sizeof(mem_alnreg_v));
    mem_meth_project_account_slots(2, 0);
    const auto closed = stats();
    CHECK(value(closed, "live_bytes") == 0);
    CHECK(value(closed, "peak_live_bytes") == allocated);
    CHECK(value(closed, "unmatched") == 0);
}

TEST_CASE("inactive trace stays silent for shadow projection and resource accounting") {
    if (!accounting_trace_child("inactive trace stays silent for shadow projection and resource accounting", false)) return;
    ProjectFixture f;
    auto r = f.region(1, 0, 150);
    mem_alnreg_v src{1, 1, &r, 0}, snapshot{};
    bwa_tests::StderrCapture capture;
    CHECK(mem_alt_project(f.opt, &f.ref.bns, 1, &r, f.read.name, 9, MEM_ALT_PASS_SHADOW) == 1);
    r = f.region(1, 0, 150);
    CHECK(mem_alt_project(f.opt, &f.ref.bns, 1, &r, f.read.name, 9) == 1);
    r = f.region(1, 0, 150);
    mem_meth_project_account_slots(0, 2);
    mem_meth_project_capture(&src, &snapshot);
    REQUIRE(snapshot.a != nullptr);
    mem_meth_project_release(&snapshot);
    mem_meth_project_account_slots(2, 0);
    mem_meth_project_trace_stats();
    CHECK(capture.text().empty());
}

TEST_CASE("independent selection carries the source capped weight") {
    ProjectFixture f;
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150)};
    auto real = f.real(source);
    auto cap = f.caps(source, real, 149);
    // score 150, source seeded sub 149, identity 1, (3/ln150)^2=.35847:
    // round(6.02*1*.35847) = 2. Real source-free MAPQ is 60.
    CHECK(cap[0] == 2);
    CHECK(mem_approx_mapq_se(f.opt, &real[0]) == 60);
}

TEST_CASE("PRIMARY5 supplementary emission keeps placement caps and SA MAPQ consistent") {
    ProjectFixture f;
    for (int p = 350; p < 400; ++p) f.base(p, 'A'); // no mirror-free left extension of the competitor.
    f.opt->flag |= MEM_F_PRIMARY5;
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 100, 50, 150),
                                            f.region(0, 400, 95, 50, 150),
                                            f.region(0, 960, 40, 0, 40)};
    auto real = f.real(source);
    mem_alnreg_v v{real.size(), real.size(), real.data(), 0};
    mem_reorder_primary5(f.opt->T, &v);
    REQUIRE(real[0].qb == 0);
    mem_alnreg_v snapshot{source.size(), source.size(), source.data(), 0};
    const auto before = real;
    mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &v, 0, nullptr, nullptr, 17, &snapshot);
    REQUIRE(f.read.n_bams == 2);
    const bam1_t *primary = (bam1_t *) f.read.bams[0];
    const bam1_t *supp = (bam1_t *) f.read.bams[1];
    CHECK(primary->core.pos == 960);
    CHECK(primary->core.qual == 60);
    CHECK((primary->core.flag & BAM_FSUPPLEMENTARY) == 0);
    CHECK(supp->core.pos == 0);
    CHECK(supp->core.qual == 0);
    CHECK((supp->core.flag & BAM_FSUPPLEMENTARY) != 0);
    REQUIRE(bam_aux_get(primary, "SA") != nullptr);
    const std::string sa = bam_aux2Z(bam_aux_get(primary, "SA"));
    CHECK(sa.find(",0,") != std::string::npos);
    CHECK(bam_aux_get(primary, "YQ") == nullptr);
    REQUIRE(bam_aux_get(supp, "YQ") != nullptr);
    CHECK(bam_aux2i(bam_aux_get(supp, "YQ")) > 0);
    CHECK(memcmp(real.data(), before.data(), real.size() * sizeof(real[0])) == 0);
}

TEST_CASE("cohort growth preserves live source slots and fused slices restore source offsets") {
    ProjectFixture f;
    bwa_tests::QuietStderr quiet;
    std::unique_ptr<worker_t> w(new worker_t{});
    worker_alloc(f.opt, *w, 1, 1);
    w->opt = f.opt;
    w->meth_orig_bns = &f.ref.bns;
    w->meth_orig_pac = f.ref.pac.data();
    std::vector<uint8_t> original(2600, 1);
    w->meth_orig_ref_string = original.data();
    auto r = f.region(1, 0, 150);
    mem_alnreg_v source{1, 1, &r, 19};
    mem_meth_project_capture(&source, &w->alt_src[0]);
    const auto saved = w->alt_src[0];
    w->regs[0].n = w->regs[0].m = 1;
    w->regs[0].a = (mem_alnreg_t *) malloc(sizeof(r));
    REQUIRE(w->regs[0].a != nullptr);
    w->regs[0].a[0] = r;
    ktp_aux_t aux{};
    aux.opt = f.opt;
    aux.cohort_n = aux.cohort_cap = 1;
    aux.cohort_seqs = (bseq1_t *) calloc(1, sizeof(bseq1_t));
    REQUIRE(aux.cohort_seqs != nullptr);
    for (int slice = 1; slice <= 2; ++slice) {
        ktp_data_t item{};
        item.n_seqs = 1;
        item.seqs = (bseq1_t *) calloc(1, sizeof(bseq1_t));
        REQUIRE(item.seqs != nullptr);
        item.seqs[0].name = const_cast<char *>("empty-slice");
        item.seqs[0].seq = item.seqs[0].meth_orig_seq = const_cast<char *>("");
        REQUIRE(kt_pipeline(&aux, 1, &item, f.opt, *w) == &item);
        CHECK(w->nreads == slice + 1);
        CHECK(aux.cohort_n == slice + 1);
        CHECK(item.n_seqs == 0);
        CHECK(item.seqs == nullptr);
        CHECK(w->alt_src[0].a == saved.a);
        CHECK(w->alt_src[0].capped_w == 19);
        CHECK(memcmp(w->alt_src[0].a, &r, sizeof(r)) == 0);
        CHECK(memcmp(w->regs[0].a, &r, sizeof(r)) == 0);
        CHECK(w->alt_src[slice].a == nullptr);
        CHECK(w->alt_src[slice].n == 0);
        REQUIRE(aux.cohort_seqs[slice].n_bams == 1); // fused SE emission really ran.
        const auto *b = (bam1_t *) aux.cohort_seqs[slice].bams[0];
        CHECK((b->core.flag & BAM_FUNMAP) != 0);
    }
    for (int i = 1; i < aux.cohort_n; ++i) {
        auto &s = aux.cohort_seqs[i];
        for (int j = 0; j < s.n_bams; ++j) bam_destroy1((bam1_t *) s.bams[j]);
        free(s.bams);
    }
    free(aux.cohort_seqs);
    free(w->regs[0].a); w->regs[0] = {};
    worker_free(*w, 1);
}

TEST_CASE("unmatched diagnostics use final uncapped emitted MAPQ") {
    if (!accounting_trace_child()) return;
    ProjectFixture f;
    bool zero_primary = false, hard_cap = false, primary_only = false;
    bool secondary_supp = false, forced_secondary = false;
    SUBCASE("zero primary ceiling suppresses the unmatched supplementary count") { zero_primary = true; }
    SUBCASE("supp_rep_hard_cap suppresses the unmatched supplementary count") { hard_cap = true; }
    SUBCASE("a positive unmatched primary counts once") { primary_only = true; }
    SUBCASE("a positive unmatched supplementary counts once") {}
    SUBCASE("M-flagged supplementary records are secondary and do not count") { secondary_supp = true; }
    SUBCASE("extra-flagged secondary records do not count") { primary_only = forced_secondary = true; }
    if (secondary_supp) f.opt->flag |= MEM_F_NO_MULTI;
    const int extra_flag = forced_secondary ? 0x100 : 0;
    f.opt->flag |= MEM_F_PRIMARY5;
    f.lift->a[2].tpos = 400;
    for (int i = 0; i <= f.lift->a[2].n_cigar; ++i) f.lift->a[2].roff[i] += 400;
    auto real = primary_only ? f.real({f.region(1, 0, 150)})
                             : f.real({f.region(1, 0, 100, 50, 150), f.region(0, 960, 40, 0, 40)});
    auto source = primary_only ? std::vector<mem_alnreg_t>{f.region(2, 0, 150)}
                              : std::vector<mem_alnreg_t>{f.region(2, 0, 100, 50, 150), f.region(0, 960, 40, 0, 40)};
    mem_alnreg_v v{real.size(), real.size(), real.data(), 0};
    mem_reorder_primary5(f.opt->T, &v);
    if (zero_primary) real[0].csub = real[0].score;
    if (hard_cap) {
        f.opt->supp_rep_hard_cap = 2;
        real[1].chain_n_hits = 2;
    }
    REQUIRE(mem_approx_mapq_se(f.opt, &real[primary_only ? 0 : 1]) == 60);
    const auto before = real, source_before = source;
    mem_alnreg_v snapshot{source.size(), source.size(), source.data(), 0};
    const size_t count = unmatched_count();
    mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &v, extra_flag, nullptr, nullptr, 17, &snapshot);
    CHECK(unmatched_count() - count == (zero_primary || hard_cap || secondary_supp || forced_secondary ? 0 : 1));
    REQUIRE(f.read.n_bams == (primary_only ? 1 : 2));
    const auto *unmatched = (bam1_t *) f.read.bams[primary_only ? 0 : 1];
    CHECK(unmatched->core.pos == 0);
    CHECK(unmatched->core.qual == 0);
    CHECK(((unmatched->core.flag & BAM_FSUPPLEMENTARY) != 0) == (!primary_only && !secondary_supp));
    CHECK(((unmatched->core.flag & BAM_FSECONDARY) != 0) == (secondary_supp || forced_secondary));
    const auto *yq = bam_aux_get(unmatched, "YQ");
    if (zero_primary || hard_cap) CHECK(yq == nullptr);
    else {
        REQUIRE(yq != nullptr);
        CHECK(bam_aux2i(yq) == 60);
    }
    REQUIRE(bam_aux_get(unmatched, "AS") != nullptr);
    CHECK(bam_aux2i(bam_aux_get(unmatched, "AS")) == (primary_only ? 150 : 100));
    CHECK(memcmp(real.data(), before.data(), real.size() * sizeof(real[0])) == 0);
    CHECK(memcmp(source.data(), source_before.data(), source.size() * sizeof(source[0])) == 0);

    // Compare the complete emitted payload against the unchanged pointwise-cap
    // route: diagnostic provenance must not change flags, placement, AS/XS or YQ.
    std::vector<bam1_core_t> cores;
    std::vector<std::vector<uint8_t>> payloads;
    for (int i = 0; i < f.read.n_bams; ++i) {
        const auto *b = (bam1_t *) f.read.bams[i];
        cores.push_back(b->core);
        payloads.emplace_back(b->data, b->data + b->l_data);
    }
    f.clear_records();
    const int cap[2] = {primary_only ? 0 : 60, 0};
    const size_t count_before_old_route = unmatched_count();
    mem_reg2sam_anchored(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &v, extra_flag, nullptr,
                         -1, nullptr, nullptr, cap);
    CHECK(unmatched_count() == count_before_old_route);
    REQUIRE((size_t) f.read.n_bams == cores.size());
    for (int i = 0; i < f.read.n_bams; ++i) {
        const auto *b = (bam1_t *) f.read.bams[i];
        CHECK(memcmp(&b->core, &cores[i], sizeof(b->core)) == 0);
        CHECK(std::vector<uint8_t>(b->data, b->data + b->l_data) == payloads[i]);
    }
    const size_t count_before_helper = unmatched_count();
    f.caps(source, real);
    CHECK(unmatched_count() == count_before_helper); // cap helpers never count emissions.
}

}
