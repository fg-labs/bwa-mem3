// Hand-scored source-space oracles: projection must not reprice against the
// destination sequence, lose real grouping losers, or match by vector index.
#include "htslib/sam.h"
#include "doctest/doctest.h"
#include "capped_list.h"
#include "meth_bam.h"
#include "fastmap.h"
#include <memory>
#include "bwamem.h"
#include "alt_lift.h"
#include "meth_model.h"
#include "meth_opts.h"
#include "ksw.h"
#include "meth_orig_ref_fixture.h"
#include "temp_dir.h"
#include "run_in_child.h"
#include "stderr_capture.h"
#include "temp_index.h"

#include <algorithm>
#include <functional>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <stdexcept>
#include <unistd.h>
#include <utility>
#include <vector>
#if defined(__APPLE__)
#include <mach-o/dyld.h>
#endif

// Internal pipeline entry: drive its real growth/slice/fused path without CLI
// validation (zero-base reads take the existing no-seed path; the read-id test
// aligns against a small TempIndex).
ktp_data_t *kt_pipeline(void *, int, void *, worker_t &);

namespace {
// The integer value of aux tag `tag`, failing the test (rather than decoding a
// null pointer or a mistyped value) when the tag is absent or not an integer.
int64_t aux_int(const bam1_t *b, const char *tag) {
    INFO("aux tag " << std::string(tag));
    const uint8_t *p = bam_aux_get(b, tag);
    REQUIRE(p != nullptr);
    REQUIRE((*p != 0 && std::strchr("cCsSiI", *p) != nullptr));
    return bam_aux2i(p);
}
// The string value of aux tag `tag`; absent or non-Z tags fail the test.
std::string aux_str(const bam1_t *b, const char *tag) {
    INFO("aux tag " << std::string(tag));
    const uint8_t *p = bam_aux_get(b, tag);
    REQUIRE(p != nullptr);
    REQUIRE(*p == 'Z');
    return bam_aux2Z(p);
}

// Owns captured slots even when a failed assertion unwinds or capture
// unexpectedly allocates for an ALT-free control. Release clears the slot.
struct SnapshotGuard {
    mem_alnreg_v &slot;
    explicit SnapshotGuard(mem_alnreg_v &v) : slot(v) {}
    SnapshotGuard(const SnapshotGuard &) = delete;
    SnapshotGuard &operator=(const SnapshotGuard &) = delete;
    ~SnapshotGuard() { mem_meth_project_release(&slot); }
};

struct ProjectFixture {
    // Owners, so a setup REQUIRE that throws out of the constructor (which skips
    // the destructor) still frees both.
    struct FreeOpt { void operator()(mem_opt_t *p) const { free(p); } };
    struct DestroyLift { void operator()(alt_lift_t *p) const { alt_lift_destroy(p); } };
    std::unique_ptr<mem_opt_t, FreeOpt> opt_owner{mem_opt_init()};
    mem_opt_t *opt = opt_owner.get();
    meth_test::OrigRefFixture ref;
    bntann1_t anns[3]{};
    std::unique_ptr<alt_lift_t, DestroyLift> lift;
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
        {
            bwa_tests::TempDir dir{"meth_project"};
            dir.write("ref.alt", std::string("alt1\t") + (reverse ? "16" : "0")
                                     + "\tprimary\t1\t60\t150M\t*\t0\t0\t*\t*\n"
                                       "alt2\t0\tprimary\t1\t60\t150M\t*\t0\t0\t*\t*\n");
            lift.reset(alt_lift_load(dir.file("ref.alt").c_str(), &ref.bns));
        }
        REQUIRE(lift != nullptr);
        meth_cli_t cli{};
        cli.mapq_supported = 1;
        REQUIRE(meth_opts_parse(OPT_METH, nullptr, opt, &cli) == 1);
        meth_opts_finalize(opt, &cli);
        meth_model_fill_mats(opt);
        opt->alt_lift = lift.get();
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
    std::vector<mem_alnreg_t> shadow(std::vector<mem_alnreg_t> &source) {
        mem_alnreg_v snapshot{source.size(), source.size(), source.data(), nullptr};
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
    std::vector<int> caps(std::vector<mem_alnreg_t> &source, std::vector<mem_alnreg_t> &real,
                          bwa_tests::CappedList capped = bwa_tests::CappedList({})) {
        mem_alnreg_v snapshot{source.size(), source.size(), source.data(), capped.get()};
        mem_alnreg_v v{real.size(), real.size(), real.data(), 0};
        std::vector<int> cap(real.size(), 255);
        CHECK(mem_meth_project_se_caps(opt, &ref.bns, ref.pac.data(), &read, &v, &snapshot, 17, cap.data()) == 1);
        return cap;
    }
};
// Owns a worker_alloc'd worker_t and calls worker_free on scope exit, including
// when a failed REQUIRE unwinds the test, so its scratch and any live source
// snapshots are released. free_now() frees it early for tests that check the
// state worker_free leaves.
struct OwnedWorker {
    std::unique_ptr<worker_t> w{new worker_t{}};
    int nthreads;
    bool live = false;
    OwnedWorker(const mem_opt_t *opt, int nreads, int nthreads_) : nthreads(nthreads_) {
        worker_alloc(opt, *w, nreads, nthreads);
        live = true;
    }
    OwnedWorker(const OwnedWorker &) = delete;
    OwnedWorker &operator=(const OwnedWorker &) = delete;
    ~OwnedWorker() { free_now(); }
    void free_now() {
        if (live) worker_free(*w, nthreads);
        live = false;
    }
    worker_t &operator*() const { return *w; }
    worker_t *operator->() const { return w.get(); }
};

// Owns the real regions, and their dropped-chain lists, in a worker's first `n`
// regs slots. worker_free frees the slot array but not these buffers; the SAM pass
// frees them and clears the slots. So whatever is still there when the test ends,
// by a failed REQUIRE too, is freed here. Declare it after the OwnedWorker, so it
// runs first.
struct WorkerRegsGuard {
    worker_t &w;
    int n;
    WorkerRegsGuard(OwnedWorker &owner, int n_) : w(*owner), n(n_) {}
    WorkerRegsGuard(const WorkerRegsGuard &) = delete;
    WorkerRegsGuard &operator=(const WorkerRegsGuard &) = delete;
    ~WorkerRegsGuard() {
        for (int i = 0; i < n; ++i) mem_alnreg_v_free(&w.regs[i]);
    }
};

// Owns mem_stream_t::cohort_seqs and the BAM records in it. It reads the pointer
// and count at teardown, so it follows reallocations made by the pipeline and
// releases them even when a failed REQUIRE ends the test early.
struct CohortGuard {
    mem_stream_t &st;
    explicit CohortGuard(mem_stream_t &a) : st(a) {}
    CohortGuard(const CohortGuard &) = delete;
    CohortGuard &operator=(const CohortGuard &) = delete;
    ~CohortGuard() {
        for (int i = 0; st.cohort_seqs != nullptr && i < st.cohort_n && i < st.cohort_cap; ++i) {
            bseq1_t &s = st.cohort_seqs[i];
            for (int j = 0; s.bams != nullptr && j < s.n_bams && j < s.cap_bams; ++j)
                bam_destroy1((bam1_t *) s.bams[j]);
            free(s.bams);
        }
        free(st.cohort_seqs);
        st.cohort_seqs = nullptr;
        st.cohort_n = st.cohort_cap = 0;
    }
};

// The pipeline frees and clears a consumed slice; own any unconsumed array if
// a failed growth assertion unwinds before that handoff.
struct SliceGuard {
    ktp_data_t &item;
    ~SliceGuard() { free(item.seqs); }
};

// Resolve in the parent, from the OS rather than argv[0] or PATH.
std::string running_executable() {
#if defined(__APPLE__)
    uint32_t size = 0;
    _NSGetExecutablePath(nullptr, &size);
    REQUIRE(size > 0);
    std::vector<char> path(size);
    REQUIRE(_NSGetExecutablePath(path.data(), &size) == 0);
    std::unique_ptr<char, decltype(&free)> absolute(realpath(path.data(), nullptr), &free);
    REQUIRE(absolute != nullptr);
    return absolute.get();
#elif defined(__linux__)
    std::vector<char> path(1024);
    for (;;) {
        const ssize_t size = readlink("/proc/self/exe", path.data(), path.size());
        REQUIRE(size >= 0);
        if ((size_t)size < path.size()) return std::string(path.data(), (size_t)size);
        REQUIRE(path.size() <= path.max_size() / 2);
        path.resize(path.size() * 2); // readlink does not terminate or report truncation.
    }
#else
#error "traced-child tests need an OS executable-path implementation"
#endif
}

std::string trace_case_marker(const char *test_case) {
    return std::string("BWA_TEST_METH_PROJECT_ACCOUNTING_CASE: ") + test_case + "\n";
}

struct TraceChildResult {
    int status;
    std::string output;
    bool succeeded(const char *test_case) const {
        const std::string marker = trace_case_marker(test_case);
        const auto at = output.find(marker);
        return WIFEXITED(status) && WEXITSTATUS(status) == 0
            && at != std::string::npos && (at == 0 || output[at - 1] == '\n');
    }
};

// Also used with deliberately wrong executables/selections to test the gate.
TraceChildResult run_accounting_case(const std::string &binary, const char *test_case, bool enabled = true) {
    bwa_tests::TempDir scratch("bwa_mem3_trace_child");
    const std::string log = scratch.file("child.log");
    std::vector<std::string> args = {binary, "--test-suite=unit/meth_project_mapq",
                                     std::string("--test-case=") + test_case};
    std::vector<char *> argv;
    for (std::string &arg : args) argv.push_back(&arg[0]);
    argv.push_back(nullptr);
    const int status = bwa_tests::run_in_child([&] {
        if (enabled) {
            if (setenv("BWAMEM3_ALT_PROJECT_TRACE", "meth-project", 1) != 0) _exit(126);
        } else if (unsetenv("BWAMEM3_ALT_PROJECT_TRACE") != 0) _exit(126);
        if (setenv("BWA_TEST_METH_PROJECT_ACCOUNTING_CHILD", test_case, 1) != 0) _exit(126);
        if (dup2(STDERR_FILENO, STDOUT_FILENO) < 0) _exit(126);
        execv(binary.c_str(), argv.data());
        _exit(127);
    }, log.c_str());
    return {status, scratch.read("child.log")};
}

// A fresh process isolates the cached trace flag without changing the parent
// environment or adding a production test hook. This also runs in plain make test.
// The child re-runs only `test_case`, which therefore has no subcases: each
// traced scenario is a test case of its own, so doctest's own case filters
// select it in both processes. The child's console report and stderr go to a
// scratch file rather than the parent's stdout (which a --reporters=junit run
// may have redirected to its report), and are shown only when the child fails.
bool accounting_trace_child(const char *test_case, bool enabled = true) {
    if (const char *expected = getenv("BWA_TEST_METH_PROJECT_ACCOUNTING_CHILD")) {
        REQUIRE(std::string(expected) == test_case);
        std::fputs(trace_case_marker(test_case).c_str(), stderr);
        return true;
    }
    const auto result = run_accounting_case(running_executable(), test_case, enabled);
    const bool ok = result.succeeded(test_case);
    if (!ok) {
        INFO("traced child for '" << std::string(test_case) << "' (wait status " << result.status << ") printed:\n" << result.output);
        CHECK(ok);
    }
    return false;
}

// A test case that runs `call` in a traced child of its own (see
// accounting_trace_child), named once for both processes.
#define TRACED_CASE(name, call)                        \
    TEST_CASE(name) {                                  \
        if (!accounting_trace_child(name)) return;     \
        call;                                          \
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
                              nullptr, cache.get(), gcnt, 0, nullptr, nullptr, sources);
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

TRACED_CASE("traced-child confirmation scenario", CHECK(true))

TEST_CASE("traced-child reexecution ignores a misleading bare argv0 and PATH") {
    bwa_tests::TempDir scratch("bwa_mem3_self_exec");
    const std::string binary = running_executable(), decoy = scratch.file("tool");
    // An existing executable also works when TMPDIR is mounted noexec.
    REQUIRE(symlink("/usr/bin/true", decoy.c_str()) == 0);
    const auto wrong = run_accounting_case(decoy, "traced-child confirmation scenario");
    REQUIRE(WIFEXITED(wrong.status));
    REQUIRE(WEXITSTATUS(wrong.status) == 0);
    CHECK_FALSE(wrong.succeeded("traced-child confirmation scenario"));
    const std::string log = scratch.file("misleading.log"), path = scratch.path();
    const int status = bwa_tests::run_in_child([&] {
        if (setenv("PATH", path.c_str(), 1) != 0) _exit(126);
        if (unsetenv("BWA_TEST_METH_PROJECT_ACCOUNTING_CHILD") != 0) _exit(126);
        if (dup2(STDERR_FILENO, STDOUT_FILENO) < 0) _exit(126);
        execl(binary.c_str(), "tool", "--test-suite=unit/meth_project_mapq",
              "--test-case=traced-child confirmation scenario", (char *)nullptr);
        _exit(127);
    }, log.c_str());
    INFO(scratch.read("misleading.log"));
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);
}

TEST_CASE("traced-child gate rejects missing cases and incomplete or wrong markers") {
    const auto missing = run_accounting_case(running_executable(), "missing traced-child scenario");
    REQUIRE(WIFEXITED(missing.status));
    REQUIRE(WEXITSTATUS(missing.status) == 0); // doctest permits an empty selection.
    CHECK_FALSE(missing.succeeded("missing traced-child scenario"));
    const char *name = "traced-child confirmation scenario";
    CHECK_FALSE((TraceChildResult{0, ""}).succeeded(name));
    CHECK_FALSE((TraceChildResult{0, "prefix" + trace_case_marker(name)}).succeeded(name));
    CHECK_FALSE((TraceChildResult{0, trace_case_marker(name) + "suffix"}).succeeded("other scenario"));
    auto incomplete = trace_case_marker(name);
    incomplete.pop_back();
    CHECK_FALSE((TraceChildResult{0, incomplete}).succeeded(name));
    CHECK_FALSE((TraceChildResult{1 << 8, trace_case_marker(name)}).succeeded(name));
    CHECK((TraceChildResult{0, "before\n" + trace_case_marker(name) + "after\n"}).succeeded(name));
    // A wildcard selects the real case but does not name it exactly. The child
    // must reject the environment/case mismatch before it emits any marker.
    const auto wrong_case = run_accounting_case(running_executable(), "traced-child confirmation scenari?");
    REQUIRE(WIFEXITED(wrong_case.status));
    CHECK(WEXITSTATUS(wrong_case.status) != 0);
    CHECK(wrong_case.output.find(trace_case_marker(name)) == std::string::npos);
}

TEST_CASE("pooled cohort emission consumes and releases both ALT source slots") {
    ProjectPairFixture f;
    bwa_tests::QuietStderr quiet;
    f.opt->flag |= MEM_F_PE;
    f.source[0] = {f.region(1, 0, 150), f.region(0, 400, 145)};
    // R2 has a distinct source haplotype, projected locus and terminal base.
    // Each end's 150/145 source scores become 150/150 under mirror-free repricing.
    f.mate[149] = 'A';
    f.reads[1].seq = f.reads[1].meth_orig_seq = &f.mate[0];
    f.base(1299, 'A'); f.base(449, 'A'); f.base(849, 'A');
    f.base(775, 'T');
    f.lift->a[2].tpos = 300;
    for (int k = 0; k <= f.lift->a[2].n_cigar; ++k) f.lift->a[2].roff[k] += 300;
    f.source[1] = {f.region(2, 0, 150), f.region(0, 700, 145)};
    f.setup();
    OwnedWorker w(f.opt, 2, 1);
    REQUIRE(w->alt_src != nullptr);
    WorkerRegsGuard live_regs(w, 2);
    w->meth_orig_bns = &f.ref.bns;
    w->meth_orig_pac = f.ref.pac.data();
    for (int end = 0; end < 2; ++end) {
        w->regs[end] = f.regs[end];
        f.regs[end] = {};
        mem_meth_project_capture(&f.sources[end], &w->alt_src[end]);
        REQUIRE(w->alt_src[end].a != nullptr);
    }
    // An inferred-model cohort reaches worker_sam_pe_round through the pooled SAM pass.
    mem_pair_and_emit_cohort(f.opt, 0, 2, f.reads, nullptr, *w);
    for (int i = 0; i < 2; ++i) CHECK(w->regs[i].a == nullptr); // freed by the pooled SAM pass.
    REQUIRE(w->alt_src != nullptr);
    for (int end = 0; end < 2; ++end) {
        REQUIRE(f.reads[end].n_bams == 1);
        const auto *record = (bam1_t *) f.reads[end].bams[0];
        CHECK(record->core.tid == 0);
        CHECK(record->core.pos == (end ? 300 : 0));
        // No inferred pair model from one pair: mapped, forward, paired input,
        // but not proper-pair, secondary, supplementary or mate-unmapped.
        CHECK(record->core.flag == (BAM_FPAIRED | (end ? BAM_FREAD2 : BAM_FREAD1)));
        CHECK(record->core.mtid == 0);
        CHECK(record->core.mpos == (end ? 0 : 300));
        // This same-strand pair's five-prime coordinates are 300 bases apart.
        CHECK(record->core.isize == (end ? -301 : 301));
        CHECK(aux_int(record, "MQ") == 0);
        CHECK(aux_str(record, "MC") == "150M");
        REQUIRE(record->core.l_qseq == 150);
        const std::string &expected_sequence = end ? f.mate : f.query;
        for (int q = 0; q < record->core.l_qseq; ++q)
            CHECK(seq_nt16_str[bam_seqi(bam_get_seq(record), q)] == expected_sequence[q]);
        REQUIRE(record->core.n_cigar == 1);
        CHECK(bam_get_cigar(record)[0] == bam_cigar_gen(150, BAM_CMATCH));
        CHECK(record->core.qual == 0); // source-space 150/145 becomes a 150/150 tie.
        CHECK(aux_int(record, "AS") == 150);
        CHECK(w->alt_src[end].a == nullptr);
        CHECK(w->alt_src[end].n == 0);
    }
}

TEST_CASE("projection rescue column maxima agree with exhaustive affine paths") {
    ProjectFixture f;
    f.opt->a = 3;
    f.opt->min_seed_len = 1;
    int hidden = 0, tied = 0, gapped = 0;
    struct path_t { int score, qb, tb, qe, te; bool gap; };
    for (int gaps = 0; gaps < 2; ++gaps) {
        f.opt->o_del = gaps ? 2 : 0; f.opt->e_del = 1;
        f.opt->o_ins = gaps ? 0 : 1; f.opt->e_ins = 1;
        for (int bits = 0; bits < 128; ++bits) {
            std::vector<uint8_t> query(3), ref(4);
            for (int q = 0; q < 3; ++q) query[q] = (bits >> q & 1) ? 2 : 0;
            for (int r = 0; r < 4; ++r) ref[r] = (bits >> (r + 3) & 1) ? 2 : 0;
            if (bits % 7 == 0) ref[2] = 4; // ambiguous reference and query cells
            if (bits % 11 == 0) query[1] = 4;
            int8_t mat[25];
            for (int r = 0; r < 5; ++r)
                for (int q = 0; q < 5; ++q)
                    mat[r * 5 + q] = r == 4 || q == 4 ? -1 : r == q ? 3 : -4;
            mat[0 * 5 + 2] = 3; // asymmetric mirror-free cell
            std::vector<path_t> all;
            // Enumerate complete monotone paths, not a DP recurrence or the production matcher.
            std::function<void(int,int,int,int,int,int,bool)> walk;
            walk = [&](int q, int r, int qb, int tb, int score, int gap, bool used_gap) {
                if (score > 0) all.push_back({score, qb, tb, q, r, used_gap});
                if (q < 3 && r < 4) {
                    const int next = score + mat[ref[r] * 5 + query[q]];
                    if (next > 0) walk(q + 1, r + 1, qb, tb, next, 0, used_gap);
                }
                if (score <= 0) return; // leading/zero-prefix gaps do not define a local alignment
                if (q < 3) {
                    const int next = score - f.opt->e_ins - (gap == 1 ? 0 : f.opt->o_ins);
                    if (next > 0) walk(q + 1, r, qb, tb, next, 1, true);
                }
                if (r < 4) {
                    const int next = score - f.opt->e_del - (gap == 2 ? 0 : f.opt->o_del);
                    if (next > 0) walk(q, r + 1, qb, tb, next, 2, true);
                }
            };
            for (int qb = 0; qb < 3; ++qb)
                for (int tb = 0; tb < 4; ++tb) walk(qb, tb, qb, tb, 0, 0, false);
            std::vector<path_t> columns(4, {0, 0, 0, 0, 0, false});
            auto before = [](const path_t &a, const path_t &b) {
                if (a.score != b.score) return a.score > b.score;
                if (a.qb != b.qb) return a.qb < b.qb;
                if (a.tb != b.tb) return a.tb < b.tb;
                return a.qe < b.qe;
            };
            for (const auto &a : all)
                if (a.te > 0 && before(a, columns[a.te - 1])) columns[a.te - 1] = a;
            for (const auto &a : all) {
                if (a.te == 0) continue;
                const auto &winner = columns[a.te - 1];
                tied += a.score == winner.score && (a.qb != winner.qb || a.tb != winner.tb);
            }
            for (const auto &a : columns) gapped += a.gap;
            for (bool reverse : {false, true}) {
                mem_alnreg_t placement{};
                placement.rid = 0; placement.csub = -1;
                placement.rb = reverse ? 200 - 13 : 11;
                placement.re = reverse ? 200 - 11 : 13;
                placement.qb = reverse ? 1 : 0; placement.qe = reverse ? 3 : 2;
                auto distinct = [&](const path_t &a) {
                    const int64_t rb = reverse ? 200 - (10 + a.te) : 10 + a.tb;
                    const int64_t re = reverse ? 200 - (10 + a.tb) : 10 + a.te;
                    const int qb = reverse ? 3 - a.qe : a.qb;
                    const int qe = reverse ? 3 - a.qb : a.qe;
                    const int64_t ov = std::min(re, placement.re) - std::max(rb, placement.rb);
                    const int64_t span = std::min(re - rb, placement.re - placement.rb);
                    const int qo = std::min(qe, placement.qe) - std::max(qb, placement.qb);
                    const int qs = std::min(qe - qb, placement.qe - placement.qb);
                    return !(ov > 0 && ov > f.opt->mask_level_redun * span && qo > 0 && 2 * qo > qs);
                };
                for (int te : {-100, 1}) {
                    int expected = -1, exhaustive = -1;
                    auto eligible = [&](const path_t &a) {
                        return a.score >= 3 && (a.te - 1 < te - 1 || a.te - 1 > te + 1)
                               && distinct(a);
                    };
                    for (const auto &a : columns) if (eligible(a)) expected = std::max(expected, a.score);
                    for (const auto &a : all) if (eligible(a)) exhaustive = std::max(exhaustive, a.score);
                    hidden += exhaustive > expected;
                    CAPTURE(bits); CAPTURE(gaps); CAPTURE(reverse);
                    CAPTURE(te); CAPTURE(expected); CAPTURE(exhaustive);
                    CHECK(mem_meth_project_rescue_csub(f.opt, &placement, 3, query.data(), 4,
                                                        ref.data(), mat, 10, 100, reverse, 3, te) == expected);
                }
            }
        }
    }
    CHECK(hidden > 0); // deliberately preserve column-max, not exhaustive distinct-start semantics
    CHECK(tied > 0);
    CHECK(gapped > 0);
}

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
        CHECK(aux_int(b, "AS") == 150);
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
    CHECK(aux_int(supp, "YQ") == 60); // the supplementary record's uncapped MAPQ
    CHECK(aux_int(supp, "AS") == 60);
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
    CHECK(b.a[1].a[0].csub == 100); // the distinct A[800,900) placement, not its own extension.
    const auto &real = f.regs[1].a[0];
    const auto &rescored = b.a[1].a[0];
    CHECK(real.rid == 0);
    CHECK(real.rb == 600); CHECK(real.re == 650);
    CHECK(real.qb == 2); CHECK(real.qe == 52);
    CHECK(real.rb < f.ref.bns.l_pac);
    // The copied rescue begins at the recorded window's 601, not the entry's
    // 600, and extends to 750 only in the independently repriced shadow.
    CHECK(rescored.rid == 0);
    CHECK(rescored.rb == 601); CHECK(rescored.re == 750);
    CHECK(rescored.qb == 0); CHECK(rescored.qe == 149);
    CHECK(rescored.rb < f.ref.bns.l_pac);
}

TEST_CASE("PE rescue repricing excludes its own prefixes on both rescue strands") {
    ProjectPairFixture f;
    // Each subcase runs its own scenario, so a filtered run asserts only what it selected.
    const auto scenario = [&](bool reverse, bool competitor, bool overlapping) {
        for (int p = 0; p < 1000; ++p) f.base(p, reverse ? 'A' : 'T');
        for (int p = 600; p < 650; ++p) f.base(p, reverse ? 'C' : 'G');
        for (int p = 650; p < 750; ++p) f.base(p, reverse ? 'T' : 'A');
        if (competitor) {
            // Reverse rescue searches [451,800), forward searches [601,950).
            // The separate reverse control's barrier costs more than the remaining
            // read can earn, so a gap cannot beat its independent competitor score.
            const int begin = overlapping ? 500 : reverse ? 451 : 800;
            const int length = overlapping ? 100 : reverse ? 29 : 100;
            for (int p = begin; p < begin + length; ++p) f.base(p, reverse ? 'T' : 'A');
        }
        f.mate.assign(150, 'G');
        f.reads[1].seq = f.reads[1].meth_orig_seq = &f.mate[0];
        f.source[0] = {f.region(1, 0, 150)};
        f.setup();
        f.opt->flag &= ~MEM_F_NO_RESCUE;
        for (auto &p : f.pes) p.failed = 1;
        auto &model = f.pes[reverse ? 1 : 0];
        model.failed = 0; model.low = 601; model.high = 800; model.avg = 700; model.std = 30;
        int32_t gar[16]; std::fill(gar, gar + 16, -1);
        f.cache->seqPairArrayAux[0] = (SeqPair *)gar;
        const auto shadow = f.resolve();
        REQUIRE(shadow.on == 1);
        REQUIRE(f.regs[1].n == 1);
        REQUIRE(shadow.a[1].n == 1);
        const auto &real = f.regs[1].a[0];
        const auto &rescored = shadow.a[1].a[0];
        CHECK(real.rid == 0);
        CHECK(real.rb == (reverse ? 1950 : 601));
        CHECK(real.re == (reverse ? 2000 : 650));
        CHECK(real.qb == (reverse ? 100 : 0));
        CHECK(real.qe == (reverse ? 150 : 49));
        CHECK((real.rb >= f.ref.bns.l_pac) == reverse);
        // In doubled-reference coordinates reverse [600,750) is [1850,2000).
        // The shadow legitimately extends the original 49/50-base real rescue.
        CHECK(rescored.rid == 0);
        CHECK(rescored.rb == (reverse ? 1850 : 601));
        CHECK(rescored.re == (reverse ? 2000 : 750));
        CHECK(rescored.qb == 0);
        CHECK(rescored.qe == (reverse ? 150 : 149));
        CHECK((rescored.rb >= f.ref.bns.l_pac) == reverse);
        CHECK(rescored.score == (reverse ? 150 : 149));
        // The overlapping control has a second 150-base placement beginning at 500;
        // after the original genomic end zone it still overlaps <95% of this rescue.
        const int competitor_score = overlapping ? 150 : reverse ? 29 : 100;
        CHECK(rescored.csub == (competitor ? competitor_score : real.csub));
    };
    SUBCASE("forward without competitor") { scenario(false, false, false); }
    SUBCASE("forward with competitor") { scenario(false, true, false); }
    SUBCASE("reverse without competitor") { scenario(true, false, false); }
    SUBCASE("reverse with competitor") { scenario(true, true, false); }
    SUBCASE("reverse with an overlapping distinct competitor") { scenario(true, true, true); }
}

// The traced scenarios are separate test cases, not subcases: each re-runs
// itself alone in a child (accounting_trace_child).
enum class PeDiag { direct_pair, anchored_fallback, zero_uncapped, matched_zero_cap_tie };
void pe_diagnostics_case(PeDiag mode) {
    ProjectPairFixture f;
    const bool fallback = mode == PeDiag::anchored_fallback, zero = mode == PeDiag::zero_uncapped;
    if (mode == PeDiag::matched_zero_cap_tie) {
        f.source[0] = {f.region(1, 0, 150)};
        f.source[1] = {f.region(0, 300, 150)};
        f.setup();
        f.source[0][0].csub = 150; // zero cap at the same selected locus, not absence.
        const size_t before = unmatched_count();
        f.emit();
        CHECK(unmatched_count() == before);
        // The matched R1 is still written, at its lifted primary locus with MAPQ 0:
        // dropping it would also leave `unmatched` unchanged.
        REQUIRE(f.reads[0].n_bams == 1);
        const auto *r1 = (bam1_t *) f.reads[0].bams[0];
        CHECK((r1->core.flag & (BAM_FUNMAP | BAM_FREAD1)) == BAM_FREAD1);
        CHECK(r1->core.tid == 0);
        CHECK(r1->core.pos == 0);
        CHECK(r1->core.qual == 0);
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
        CHECK(b->core.tid == 0);
        CHECK(b->core.pos == (e ? 300 : 0));
        CHECK(aux_int(b, "AS") == 150);
        // The counted R1 is emitted at its retained locus with MAPQ 0, as the
        // zero cap of an absent source locus requires.
        if (e == 0 && !zero) CHECK(b->core.qual == 0);
    }
}

TRACED_CASE("PE diagnostics count final positive actual emissions once: direct pair",
            pe_diagnostics_case(PeDiag::direct_pair))

TRACED_CASE("PE diagnostics count final positive actual emissions once: anchored fallback",
            pe_diagnostics_case(PeDiag::anchored_fallback))

TRACED_CASE("PE diagnostics count final positive actual emissions once: zero uncapped pair does not count",
            pe_diagnostics_case(PeDiag::zero_uncapped))

TRACED_CASE("PE diagnostics count final positive actual emissions once: matched zero-cap tie does not count",
            pe_diagnostics_case(PeDiag::matched_zero_cap_tie))

// R1 has a primary-reference hit and an ALT hit whose lift entry has no
// primary-reference target; the ALT hit is emitted as a supplementary.
void setup_pe_alt_supplementary(ProjectPairFixture &f) {
    f.lift->a[2].trid = -1;
    f.base(1075, 'A');
    auto alt = f.region(2, 0, 150); alt.chain_n_hits = 2;
    f.source[0] = {f.region(1, 0, 145), alt};
    f.source[1] = {f.region(0, 300, 150)};
    f.setup();
    f.sources[0].n = 1; // shadow has no surviving placement for the emitted ALT.
}

void pe_alt_supplementary_cap_case(bool hard) {
    ProjectPairFixture f;
    setup_pe_alt_supplementary(f);
    if (hard) f.opt->supp_rep_hard_cap = 2;
    const auto count = unmatched_count();
    f.emit();
    REQUIRE(f.reads[0].n_bams == 2);
    const auto *supp = (bam1_t *)f.reads[0].bams[1];
    CHECK(supp->core.tid == 2);
    CHECK(supp->core.qual == 0);
    CHECK((supp->core.flag & BAM_FSUPPLEMENTARY) != 0);
    CHECK(unmatched_count() - count == (hard ? 0 : 1));
    CHECK(aux_int(supp, "AS") == 150);
    if (hard) {
        CHECK(bam_aux_get(supp, "YQ") == nullptr);
        return;
    }
    // YQ is the record's MAPQ without the conversion-blind cap: the MAPQ the same
    // ALT supplementary gets under the scoring policy.
    const int64_t yq = aux_int(supp, "YQ");
    ProjectPairFixture g;
    setup_pe_alt_supplementary(g);
    g.opt->meth_mapq = MEM_METH_MAPQ_SCORING;
    g.emit();
    REQUIRE(g.reads[0].n_bams == 2);
    const auto *scored = (bam1_t *)g.reads[0].bams[1];
    REQUIRE(scored->core.tid == 2);
    REQUIRE((scored->core.flag & BAM_FSUPPLEMENTARY) != 0);
    CHECK(scored->core.qual > 0);
    CHECK(yq == scored->core.qual);
}

TRACED_CASE("PE ALT supplementary cap and diagnostics use final hard-cap ceiling: unmatched positive ALT emission counts once",
            pe_alt_supplementary_cap_case(false))

TRACED_CASE("PE ALT supplementary cap and diagnostics use final hard-cap ceiling: hard-capped ALT emission neither counts nor writes YQ",
            pe_alt_supplementary_cap_case(true))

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
            f.opt->alt_lift = projection ? f.lift.get() : nullptr;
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
                CHECK(aux_int(b, "MQ") == (scoring ? 27 : 0));
                if (scoring) CHECK(bam_aux_get(b, "YQ") == nullptr);
                else {
                    CHECK(aux_int(b, "YQ") == 27);
                    CHECK(b->core.qual < aux_int(b, "YQ"));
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
    // Emits R1 through the pooled worker under `policy`; returns its MAPQ and YQ (-1 when absent).
    auto run = [](int policy, bool check_release) {
        ProjectPairFixture f;
        f.source[0] = {f.region(1, 0, 150), f.region(0, 400, 145)};
        f.setup();
        f.opt->flag |= MEM_F_PE | MEM_F_NOPAIRING;
        f.opt->meth_mapq = policy;
        bwa_tests::QuietStderr quiet;
        OwnedWorker w(f.opt, 2, 1);
        if (policy == MEM_METH_MAPQ_CONVERSION_BLIND) REQUIRE(w->alt_src != nullptr);
        else REQUIRE(w->alt_src == nullptr);
        WorkerRegsGuard live_regs(w, 2);
        w->meth_orig_bns = &f.ref.bns; w->meth_orig_pac = f.ref.pac.data();
        for (int e = 0; e < 2; ++e) {
            w->regs[e] = f.regs[e]; f.regs[e] = {};
            // The scoring policy allocates no ALT source slots: it never projects.
            if (f.sources[e].a && w->alt_src) mem_meth_project_capture(&f.sources[e], &w->alt_src[e]);
        }
        mem_pair_and_emit_cohort(f.opt, 34, 2, f.reads, nullptr, *w);
        for (int i = 0; i < 2; ++i) CHECK(w->regs[i].a == nullptr); // freed by the shipped worker.
        REQUIRE(f.reads[0].n_bams == 1);
        const auto *b = (bam1_t *)f.reads[0].bams[0];
        CHECK(b->core.pos == 0);
        if (check_release) {
            REQUIRE(w->alt_src != nullptr);
            for (int e = 0; e < 2; ++e) {
                CHECK(w->alt_src[e].a == nullptr);
                CHECK(w->alt_src[e].n == 0);
            }
        }
        const uint8_t *yq = bam_aux_get(b, "YQ");
        return std::make_pair((int) b->core.qual, yq ? (int) aux_int(b, "YQ") : -1);
    };
    const auto blind = run(MEM_METH_MAPQ_CONVERSION_BLIND, true);
    CHECK(blind.first == 0);
    REQUIRE(blind.second != -1);
    // YQ carries the MAPQ the scoring policy emits for the same record.
    const auto scored = run(MEM_METH_MAPQ_SCORING, false);
    CHECK(scored.second == -1);
    CHECK(scored.first > 0);
    CHECK(blind.second == scored.first);
}

TEST_CASE("PE fused cohort growth restores adjacent source slice offsets") {
    ProjectPairFixture f;
    f.opt->flag |= MEM_F_PE;
    bwa_tests::QuietStderr quiet;
    OwnedWorker w(f.opt, 2, 1);
    REQUIRE(w->alt_src != nullptr);
    w->opt = f.opt; w->meth_orig_bns = &f.ref.bns; w->meth_orig_pac = f.ref.pac.data();
    std::vector<uint8_t> original(2600, 1); w->meth_orig_ref_string = original.data();
    auto r = f.region(1, 0, 150);
    auto dropped = bwa_tests::capped_150(19);
    mem_alnreg_v source{1, 1, &r, dropped.get()};
    mem_meth_project_capture(&source, &w->alt_src[0]);
    auto *saved = w->alt_src[0].a;
    // A null capture would make the growth checks below compare nothing.
    REQUIRE(saved != nullptr);
    // A live slot 1 too: rebasing alt_src one slot early would capture into it.
    auto r1 = f.region(1, 0, 150); r1.score = 149; // ALT, so capture keeps it; distinct bytes from r.
    auto dropped1 = bwa_tests::capped_150(23);
    mem_alnreg_v source1{1, 1, &r1, dropped1.get()};
    mem_meth_project_capture(&source1, &w->alt_src[1]);
    auto *saved1 = w->alt_src[1].a;
    REQUIRE(saved1 != nullptr);
    ktp_aux_t aux{}; aux.base_opt = f.opt; aux.pes0 = f.pes;
    mem_stream_t st{}; st.opt = *f.opt; aux.streams = &st; aux.n_streams = 1;
    st.cohort_n = st.cohort_cap = 2;
    st.cohort_seqs = (bseq1_t *)calloc(2, sizeof(bseq1_t)); REQUIRE(st.cohort_seqs != nullptr);
    CohortGuard cohort(st);
    for (int slice = 1; slice <= 2; ++slice) {
        ktp_data_t item{}; item.n_seqs = 2; item.stream = &st;
        SliceGuard slice_guard{item};
        item.seqs = (bseq1_t *)calloc(2, sizeof(bseq1_t)); REQUIRE(item.seqs != nullptr);
        for (int e = 0; e < 2; ++e) {
            item.seqs[e].name = const_cast<char *>("empty-pair");
            item.seqs[e].seq = item.seqs[e].meth_orig_seq = const_cast<char *>("");
        }
        REQUIRE(kt_pipeline(&aux, 1, &item, *w) == &item);
        REQUIRE(w->alt_src != nullptr);
        REQUIRE(w->nreads == 2 + 2 * slice);
        REQUIRE(st.cohort_n == 2 + 2 * slice);
        REQUIRE(st.cohort_cap >= st.cohort_n);
        REQUIRE(st.cohort_seqs != nullptr);
        CHECK(item.n_seqs == 0);
        CHECK(item.seqs == nullptr);
        // Stop before reading bytes through a snapshot growth may have dropped.
        REQUIRE(w->alt_src[0].a == saved);
        CHECK(bwa_tests::capped_entries(w->alt_src[0].capped) == bwa_tests::capped_entries_150(19));
        CHECK(memcmp(saved, &r, sizeof(r)) == 0);
        REQUIRE(w->alt_src[1].a == saved1);
        CHECK(bwa_tests::capped_entries(w->alt_src[1].capped) == bwa_tests::capped_entries_150(23));
        CHECK(memcmp(saved1, &r1, sizeof(r1)) == 0);
        for (int e = 2 * slice; e < 2 * slice + 2; ++e) {
            CHECK(w->alt_src[e].a == nullptr);
            REQUIRE(st.cohort_seqs[e].n_bams == 1);
            REQUIRE(st.cohort_seqs[e].cap_bams >= 1);
            REQUIRE(st.cohort_seqs[e].bams != nullptr);
            const auto *b = (bam1_t *)st.cohort_seqs[e].bams[0];
            REQUIRE(b != nullptr);
            CHECK((b->core.flag & (BAM_FPAIRED | BAM_FUNMAP)) == (BAM_FPAIRED | BAM_FUNMAP));
        }
    }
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
            // Owned, so a failed REQUIRE or a throwing allocation below still frees it.
            std::unique_ptr<bam1_t, decltype(&bam_destroy1)> owner(bam_dup1((bam1_t *)s.bams[0]),
                                                                   &bam_destroy1);
            bam1_t *copy = owner.get();
            REQUIRE(copy != nullptr);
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
            owner.reset(); bam_destroy1((bam1_t *)s.bams[0]); free(s.bams);
            s.bams = nullptr; s.n_bams = s.cap_bams = 0;
        }
    }
}

TEST_CASE("PE keep-alt rescued copy is already on its final path and must not lift again") {
    ProjectPairFixture f;
    // Anchor straddles a clipped .alt segment and cannot lift; its rescued mate
    // lies entirely in M and WOULD lift if the shadow projected rescues again.
    alt_lift_t *lift;
    {
        bwa_tests::TempDir dir{"meth_project_rescue"};
        dir.write("ref.alt", "alt1\t0\tprimary\t1\t60\t30S120M\t*\t0\t0\t*\t*\n");
        lift = alt_lift_load(dir.file("ref.alt").c_str(), &f.ref.bns);
    }
    REQUIRE(lift != nullptr);
    f.lift.reset(lift); f.opt->alt_lift = lift;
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

TEST_CASE("PE without ALT sources reprices a rescue from its recorded band on the original-index route") {
    ProjectPairFixture f;
    // Each subcase runs its own scenario, so a filtered run asserts only what it selected.
    const auto scenario = [&](bool inside) {
        for (int p = 0; p < 1000; ++p) f.base(p, 'T');
        if (inside) for (int p = 700; p < 740; ++p) f.base(p, 'A'); // blind-only competitor INSIDE the band.
        else for (int p = 180; p < 240; ++p) f.base(p, 'A'); // blind-only competitor OUTSIDE the K-mer band.
        for (int p = 600; p < 650; ++p) f.base(p, 'G');
        f.mate.assign(150, 'G'); f.reads[1].seq = f.reads[1].meth_orig_seq = &f.mate[0];
        f.source[0] = {f.region(0, 0, 50, 0, 50)}; f.setup();
        REQUIRE(f.sources[0].a == nullptr);
        REQUIRE(f.sources[1].a == nullptr); // no snapshot: the ordinary conversion-blind pair shadow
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
        CHECK(b.placement_matching == 0);
        REQUIRE(f.regs[1].n == 1);
        CHECK(f.regs[1].a[0].rb == 600);
        REQUIRE(b.a[1].n == 1);
        CHECK(f.regs[1].a[0].csub == -1); // the real rescue is not repriced
        // Repriced from the band the rescue SW ran on: only a competitor inside it is seen.
        if (inside) CHECK(b.a[1].a[0].csub == 40); // the 40-base A run inside the band.
        else CHECK(b.a[1].a[0].csub == -1);
    };
    SUBCASE("a competitor outside the band stays unseen") { scenario(false); }
    SUBCASE("a competitor inside the band is seen") { scenario(true); }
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
    // Each subcase runs its own scenario, so a filtered run asserts only what it selected.
    const auto scenario = [&](int anchors) {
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
    };
    SUBCASE("first window alone gains an outside-zone competitor") { scenario(1); }
    SUBCASE("second equal-span copy survives dedup with its own empty competitor window") { scenario(2); }
}

TEST_CASE("PE missing eligible source snapshot fails instead of scoring a lifted destination") {
    ProjectFixture f;
    // Each subcase runs its own scenario, so a filtered run asserts only what it selected.
    const auto scenario = [&](bool unlifted) {
        if (unlifted) f.lift->a[1].trid = -1;
        f.opt->flag |= MEM_F_NO_RESCUE;
        auto real = f.real({f.region(1, 0, 150)});
        mem_alnreg_v regs[2] = {{real.size(), real.size(), real.data(), 0}, {}};
        bseq1_t reads[2] = {f.read, f.read};
        std::unique_ptr<mem_cache> cache(new mem_cache{});
        mem_pestat_t pes[4]{};
        for (auto &p : pes) p.failed = 1;
        int32_t gcnt = 0;
        mem_alnreg_v sources[2]{};
        bwa_tests::TempDir diagnostic("bwa_mem3_missing_snapshot");
        const std::string error_path = diagnostic.file("stderr");
        const int status = bwa_tests::run_in_child([&] {
            mem_sam_pe_batch_post(f.opt, &f.ref.bns, f.ref.pac.data(), pes, 17,
                                  reads, regs, nullptr, cache.get(), gcnt, 0, nullptr, nullptr, sources);
        }, error_path.c_str());
        CHECK(WIFSIGNALED(status));
        if (WIFSIGNALED(status)) CHECK(WTERMSIG(status) == SIGABRT);
        CHECK(diagnostic.read("stderr").find("eligible ALT pair is missing its source snapshot")
              != std::string::npos);
    };
    SUBCASE("lifted destination") { scenario(false); }
    SUBCASE("unlifted ALT also requires its source snapshot") { scenario(true); }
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

TEST_CASE("snapshot scope cleanup releases captured regions during exception unwinding") {
    ProjectFixture f;
    auto r = f.region(1, 0, 150);
    auto dropped = bwa_tests::capped_150(19);
    mem_alnreg_v source{1, 1, &r, dropped.get()}, snapshot{};
    const auto capture_and_unwind = [&] {
        SnapshotGuard guard(snapshot);
        mem_meth_project_capture(&source, &snapshot);
        REQUIRE(snapshot.a != nullptr);
        throw std::runtime_error("snapshot cleanup control");
    };
    CHECK_THROWS_AS(capture_and_unwind(), std::runtime_error);
    CHECK(snapshot.a == nullptr);
    CHECK(snapshot.n == 0);
    CHECK(snapshot.m == 0);
    CHECK(snapshot.capped == nullptr);
    mem_meth_project_release(&snapshot); // also cleans up a failed guard mutation.
}

TEST_CASE("capture owns all source candidates and dropped chains, ALT-free capture stays empty") {
    ProjectFixture f;
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150), f.region(0, 400, 145)};
    auto dropped = bwa_tests::capped_150(37);
    mem_alnreg_v v{source.size(), source.size(), source.data(), dropped.get()}, snapshot{};
    SnapshotGuard snapshot_guard(snapshot);
    mem_meth_project_capture(&v, &snapshot);
    REQUIRE(snapshot.a != nullptr);
    CHECK(snapshot.a != v.a);
    CHECK(snapshot.capped != v.capped);
    CHECK(snapshot.n == 2);
    CHECK(snapshot.m == 2);
    CHECK(bwa_tests::capped_entries(snapshot.capped) == bwa_tests::capped_entries_150(37));
    source[0].score = 1;
    CHECK(snapshot.a[0].score == 150);
    mem_meth_project_release(&snapshot);
    snapshot = {};
    source.erase(source.begin());
    v = {source.size(), source.size(), source.data(), dropped.get()};
    mem_meth_project_capture(&v, &snapshot);
    CHECK(snapshot.a == nullptr);
    CHECK(snapshot.n == 0);
    CHECK(snapshot.capped == nullptr);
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
    CHECK(aux_int(b, "AS") == 150);
    CHECK(aux_int(b, "XS") == 145);
    const int64_t yq = aux_int(b, "YQ");
    CHECK(memcmp(real.data(), before.data(), real.size() * sizeof(real[0])) == 0);
    f.clear_records();
    f.opt->meth_mapq = MEM_METH_MAPQ_SCORING;
    mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &v, 0, nullptr, nullptr, 17, &snapshot);
    REQUIRE(f.read.n_bams == 1);
    const auto *scored = (bam1_t *) f.read.bams[0];
    CHECK(bam_aux_get(scored, "YQ") == nullptr);
    // YQ carried the MAPQ the scoring policy emits for the same record.
    CHECK(scored->core.qual > 0);
    CHECK(yq == scored->core.qual);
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
    SnapshotGuard snapshot_guard(snapshot);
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
            f.opt->alt_lift = projection ? f.lift.get() : nullptr;
            auto real = f.real({f.region(0, 0, 150), f.region(0, 400, 145)});
            mem_alnreg_v v{real.size(), real.size(), real.data(), 0}, snapshot{};
            SnapshotGuard snapshot_guard(snapshot);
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
                CHECK(aux_int(b, "YQ") == 8);
                CHECK(b->core.qual < aux_int(b, "YQ"));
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
    // Checked inside each subcase, so a run that selects none of them asserts nothing.
    const auto check_zero_cap = [&] {
        auto cap = f.caps(source, real);
        REQUIRE(cap.size() == 1);
        CHECK(cap[0] == 0);
    };
    SUBCASE("absent primary locus") {
        real[0].rb += 400; real[0].re += 400;
        check_zero_cap();
    }
    SUBCASE("opposite strand") {
        real[0].rb = 2450; real[0].re = 2600;
        check_zero_cap();
    }
    SUBCASE("disjoint query segment") {
        source[0].qe = 60; source[0].re = 1060;
        source[0].score = source[0].truesc = 60;
        // Non-mirror read: prevent a permitted source extension from removing the split.
        f.query.assign(150, 'A'); f.read.meth_orig_seq = &f.query[0];
        real[0].qb = 90;
        check_zero_cap();
    }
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

TEST_CASE("a shadow supplementary match caps at the MAPQ the shadow would emit there") {
    ProjectFixture f;
    f.query.assign(150, 'A'); f.read.meth_orig_seq = &f.query[0];
    // Zero source bound keeps the spans. The shadow's first record (q 0..60) has MAPQ 30; the
    // disjoint second (q 90..150), the real primary's locus, is a supplementary record whose
    // single-end MAPQ (60) the SE emitter lowers to the first record's.
    auto source = std::vector<mem_alnreg_t>{f.region(0, 0, 60, 0, 60), f.region(0, 90, 59, 90, 150)};
    source[0].frac_rep = 0.5f;
    auto real = std::vector<mem_alnreg_t>{f.region(0, 90, 59, 90, 150)};
    REQUIRE(mem_approx_mapq_se(f.opt, &source[0]) == 30);
    REQUIRE(mem_approx_mapq_se(f.opt, &source[1]) == 60);
    SUBCASE("lowered") {
        CHECK(f.caps(source, real)[0] == 30);
    }
    SUBCASE("-q keeps the supplementary MAPQ") {
        f.opt->flag |= MEM_F_KEEP_SUPP_MAPQ;
        CHECK(f.caps(source, real)[0] == 60);
    }
    SUBCASE("--supp-rep-hard-cap zeroes a repetitive supplementary") {
        source[1].chain_n_hits = 5;
        f.opt->supp_rep_hard_cap = 5;
        CHECK(f.caps(source, real)[0] == 0);
    }
}

TEST_CASE("PE unpaired shadow caps a supplementary match at its emitted MAPQ") {
    ProjectPairFixture f;
    for (auto &p : f.pes) p.failed = 1; // neither the real nor the shadow decision pairs
    f.query.assign(150, 'A');
    f.reads[0].seq = f.reads[0].meth_orig_seq = &f.query[0];
    f.source[0] = {f.region(0, 0, 60, 0, 60), f.region(0, 90, 59, 90, 150)};
    f.source[0][0].frac_rep = 0.5f;
    f.source[1] = {f.region(1, 0, 150)}; // the ALT end routes the pair through the projection shadow
    f.setup();
    const auto shadow = f.resolve();
    REQUIRE(shadow.on == 1);
    REQUIRE(shadow.placement_matching == 1);
    REQUIRE(shadow.paired == 0);
    const auto locus = f.region(0, 90, 59, 90, 150);
    REQUIRE(mem_approx_mapq_se(f.opt, &f.source[0][1]) == 60);
    CHECK(mem_meth_blind_pe_cap(f.opt, &shadow, 0, &locus, false) == 30);
    CHECK(mem_meth_blind_pe_cap(f.opt, &shadow, 0, &locus, true) == 30);
}

TEST_CASE("PE paired shadow caps only the ALT slot it actually emits") {
    ProjectFixture f;
    std::vector<mem_alnreg_t> regs = {
        f.region(0, 0, 150), f.region(1, 0, 150), f.region(2, 0, 150)};
    mem_meth_blind_pe_t b{};
    b.on = b.placement_matching = 1;
    b.paired = 1;
    b.n_pri[0] = 1;
    b.z[0] = 0;
    b.a[0] = {regs.size(), regs.size(), regs.data(), 0};
    REQUIRE(mem_pe_alt_slot(f.opt, &b.a[0], b.n_pri[0]) == 1);
    REQUIRE(mem_approx_mapq_se(f.opt, &regs[2]) == 60);
    CHECK(mem_meth_blind_pe_cap(f.opt, &b, 0, &regs[1], false) == 60);
    CHECK(mem_meth_blind_pe_cap(f.opt, &b, 0, &regs[2], false) == 0);
    b.paired = 0;
    CHECK(mem_meth_blind_pe_cap(f.opt, &b, 0, &regs[2], false) == 60);
}

TEST_CASE("PE paired shadow zeroes a repetitive ALT match under the hard cap") {
    ProjectFixture f;
    std::vector<mem_alnreg_t> regs = {f.region(0, 0, 150), f.region(1, 0, 150)};
    regs[1].chain_n_hits = 5;
    mem_meth_blind_pe_t b{};
    b.on = b.paired = b.placement_matching = 1;
    b.n_pri[0] = 1;
    b.z[0] = 0;
    b.q[0] = 37; // below every single-end MAPQ here, so the paired value is distinguishable
    b.a[0].n = b.a[0].m = regs.size();
    b.a[0].a = regs.data();
    const auto alt = f.region(1, 0, 150);
    const auto primary = f.region(0, 0, 150);
    REQUIRE(mem_approx_mapq_se(f.opt, &regs[1]) > 0);
    const int se = mem_approx_mapq_se(f.opt, &regs[1]);
    REQUIRE(mem_approx_mapq_se(f.opt, &regs[0]) > b.q[0]);
    SUBCASE("without the hard cap the ALT match keeps its single-end MAPQ") {
        CHECK(mem_meth_blind_pe_cap(f.opt, &b, 0, &alt, false) == se);
    }
    SUBCASE("a repetitive ALT match is written at zero") {
        f.opt->supp_rep_hard_cap = 5;
        CHECK(mem_meth_blind_pe_cap(f.opt, &b, 0, &alt, false) == 0);
        regs[0].chain_n_hits = 5; // the shadow-selected end is not an ALT record: no hard cap
        // The paired emitter writes the primary at the paired MAPQ (pair=true), not its SE MAPQ.
        CHECK(mem_meth_blind_pe_cap(f.opt, &b, 0, &primary) == b.q[0]);
    }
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
    auto dropped = bwa_tests::capped_150(37);
    mem_alnreg_v src{source.size(), source.size(), source.data(), dropped.get()}, snapshot{};
    SnapshotGuard snapshot_guard(snapshot);
    for (int i = 0; i < 3; ++i) {
        mem_meth_project_capture(&src, &snapshot);
        REQUIRE(snapshot.a != nullptr);
        mem_meth_project_release(&snapshot);
        CHECK(snapshot.a == nullptr);
        CHECK(snapshot.n == 0);
        CHECK(snapshot.m == 0);
        CHECK(snapshot.capped == nullptr);
    }
    source.erase(source.begin());
    src = {source.size(), source.size(), source.data(), dropped.get()};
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
        f.opt->alt_lift = mode == 3 ? nullptr : f.lift.get();
        OwnedWorker w(f.opt, 3, 1);
        REQUIRE(w->nreads == 3);
        if (mode == 0) {
            REQUIRE(w->alt_src != nullptr);
            for (int i = 0; i < 3; ++i) CHECK(w->alt_src[i].a == nullptr);
            auto r = f.region(1, 0, 150);
            auto dropped = bwa_tests::capped_150(19);
            mem_alnreg_v source{1, 1, &r, dropped.get()};
            mem_meth_project_capture(&source, &w->alt_src[2]);
            REQUIRE(w->alt_src[2].a != nullptr);
        } else CHECK(w->alt_src == nullptr);
        w.free_now(); // also frees an unconsumed copy on the close/error path.
        CHECK(w->alt_src == nullptr);
    }
}

TEST_CASE("kernel capture retains original candidates after dedup stamping and before projection") {
    ProjectFixture f;
    bwa_tests::QuietStderr quiet;
    OwnedWorker w(f.opt, 1, 1);
    REQUIRE(w->alt_src != nullptr);
    std::vector<uint8_t> original(2600);
    const auto bases = ProjectFixture::sequence();
    for (int i = 0; i < 1300; ++i) {
        original[i] = meth_test::base_to_2bit(bases[i]);
        original[2599 - i] = 3 - original[i];
    }
    for (int repeat = 0; repeat < 2; ++repeat) {
        WorkerRegsGuard live_regs(w, 1); // the kernel's real regions, freed each repeat.
        mem_seed_t seeds[2];
        seeds[0].rbeg = 1000; seeds[0].len = seeds[0].score = 150;
        seeds[1].rbeg = 400; seeds[1].len = seeds[1].score = 75;
        mem_chain_v chains{};
        chains.n = chains.m = 2;
        // One dropped chain whose seeds cover the whole read. It overlaps every region, so the
        // kernel lists it unmeasured.
        mem_dropped_t *d = (mem_dropped_t *) malloc(sizeof(mem_dropped_t));
        REQUIRE(d != nullptr);
        *d = {37, 0, 150, 1, 400, 550};
        chains.dropped = {1, 1, d};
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
        REQUIRE(w->alt_src != nullptr);
        REQUIRE(w->alt_src[0].a != nullptr);
        REQUIRE(w->alt_src[0].n == 2);
        const auto unmeasured = bwa_tests::capped_entries(bwa_tests::CappedList({{37, 0, 0}}).get());
        CHECK(bwa_tests::capped_entries(w->alt_src[0].capped) == unmeasured);
        CHECK(w->alt_src[0].a[0].rid == 1);
        CHECK(w->alt_src[0].a[0].rb == 1000);
        CHECK((int) w->alt_src[0].a[0].is_alt == 1);
        CHECK(w->alt_src[0].a[0].score == 150);
        CHECK(w->alt_src[0].a[1].rid == 0);
        CHECK(w->alt_src[0].a[1].score == 145);
        CHECK(chains.dropped.a == nullptr);
        CHECK(bwa_tests::capped_entries(w->regs[0].capped) == unmeasured);
        CHECK(w->regs[0].capped != w->alt_src[0].capped);
        REQUIRE(w->regs[0].n == 2);
        CHECK(w->regs[0].a[0].rid == 0);
        CHECK(w->regs[0].a[0].rb == 0);
        CHECK((int) w->regs[0].a[0].alt_bw > 0);
        CHECK(w->regs[0].a != w->alt_src[0].a);
        mem_meth_project_release(&w->alt_src[0]);
    }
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
    SnapshotGuard snapshot_guard(snapshot);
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
    SnapshotGuard snapshot_guard(snapshot);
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

TEST_CASE("independent selection charges a dropped chain only on its part of the read") {
    ProjectFixture f;
    // alt1 and the primary under it match the all-C read on its first 100 bases only, so
    // the region stays on [0, 100): mirror-free extension cannot grow it over the rest.
    for (int p = 100; p < 150; ++p) f.base(p, 'A'), f.base(1000 + p, 'A');
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 100, 0, 100)};
    auto real = f.real(source);
    REQUIRE(f.shadow(source).size() == 1);
    REQUIRE(f.shadow(source)[0].qe == 100);
    const int alone = f.caps(source, real)[0];
    REQUIRE(alone == 60);
    CHECK(f.caps(source, real, bwa_tests::CappedList({{50, 100, 150}, {99, 90, 150}}))[0] == alone);
    // On its own bases: sub 99, (int)(6.02 * (100 - 99) * (3 / ln 100)^2 + .499) = 3.
    CHECK(f.caps(source, real, bwa_tests::CappedList({{50, 100, 150}, {99, 0, 100}}))[0] == 3);
}

TEST_CASE("PE source shadow charges a dropped chain only on its part of the read") {
    ProjectPairFixture f;
    for (int p = 100; p < 150; ++p) f.base(p, 'A'), f.base(1000 + p, 'A');
    f.source[0] = {f.region(1, 0, 100, 0, 100)};
    f.source[1] = {f.region(0, 300, 150)};
    bwa_tests::CappedList other({{99, 100, 150}}), same({{99, 0, 100}});
    for (auto *dropped : {&other, &same}) {
        f.setup();
        f.sources[0].capped = dropped->get();
        const auto b = f.resolve();
        REQUIRE(b.on == 1);
        REQUIRE(b.a[0].n == 1);
        REQUIRE(b.a[0].a[0].qe == 100);
        CHECK(b.a[0].a[0].sub == (dropped == &same ? 99 : 0));
    }
}

TEST_CASE("PE source shadow charges the ALT-free end its dropped chain") {
    ProjectPairFixture f;
    f.source[0] = {f.region(1, 0, 150)};
    f.source[1] = {f.region(0, 300, 150)};
    f.setup();
    REQUIRE(f.sources[1].a == nullptr);
    auto dropped = bwa_tests::capped_150(99);
    f.regs[1].capped = dropped.get();
    const auto b = f.resolve();
    REQUIRE(b.on == 1);
    REQUIRE(b.a[1].n == 1);
    CHECK(b.a[1].a[0].sub == 99);
}

// Without --alt-project, the conversion-blind shadow repeats the decision on the read's own
// regions, so it must charge them the same dropped chains. Real: 100 at primary:0 and 80 at
// primary:300, whose mismatches are three mirror Ts (:320, :340, :360) and an A (:380), so the
// shadow reprices it to 95. The dropped chain then decides the shadow's runner-up.
TEST_CASE("the ordinary conversion-blind shadow charges dropped chains, SE and PE") {
    auto reference = [](ProjectFixture &f) {
        f.base(75, 'C');                // the fixture's own mirror T
        for (int p : {320, 340, 360}) f.base(p, 'T');
        f.base(380, 'A');
        for (int p = 100; p < 150; ++p) f.base(p, 'A'), f.base(300 + p, 'A');
        f.opt->alt_lift = nullptr;
    };
    auto regions = [](ProjectFixture &f) {
        return std::vector<mem_alnreg_t>{f.region(0, 0, 100, 0, 100), f.region(0, 300, 80, 0, 100)};
    };
    bwa_tests::CappedList other({{99, 100, 150}}), same({{99, 0, 100}});
    SUBCASE("SE") {
        ProjectFixture f;
        reference(f);
        auto emitted = [&](mem_capped_t *dropped) {
            auto regs = regions(f);
            mem_alnreg_v v{regs.size(), regs.size(), regs.data(), dropped};
            mem_mark_primary_se(f.opt, (int) v.n, v.a, 17);
            // The real regions are not charged, so only the shadow's charge can lower MAPQ.
            mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &v, 0, nullptr, nullptr, 17);
            REQUIRE(f.read.n_bams == 1);
            const auto *b = (bam1_t *) f.read.bams[0];
            CHECK(b->core.pos == 0);
            const int q = b->core.qual;
            f.clear_records();
            return q;
        };
        const int alone = emitted(nullptr);
        CHECK(emitted(other.get()) == alone);
        // sub 95: (int)(6.02 * 5 * (3 / ln 100)^2 + .499) = 13, less (int)(4.343 ln 2 + .499) = 3
        // for the one runner-up this close. sub 99: 3, less the same 3.
        CHECK(alone == 10);
        CHECK(emitted(same.get()) == 0);
    }
    SUBCASE("PE") {
        ProjectPairFixture f;
        reference(f);
        f.source[0] = regions(f);
        f.source[1] = {f.region(0, 600, 150)};
        for (auto *dropped : {&other, &same}) {
            f.setup();
            REQUIRE(f.sources[0].a == nullptr);
            f.regs[0].capped = dropped->get();
            const auto b = f.resolve();
            REQUIRE(b.on == 1);
            REQUIRE(b.a[0].n == 2);
            REQUIRE(b.a[0].a[0].rb == 0);
            CHECK(b.a[0].a[0].sub == (dropped == &same ? 99 : 95));
        }
    }
}

TEST_CASE("independent selection carries the source dropped chain") {
    ProjectFixture f;
    auto source = std::vector<mem_alnreg_t>{f.region(1, 0, 150)};
    auto real = f.real(source);
    auto cap = f.caps(source, real, bwa_tests::capped_150(149));
    // score 150, source seeded sub 149, identity 1, (3/ln150)^2=.35847:
    // round(6.02*1*.35847) = 2. Real source-free MAPQ is 60.
    CHECK(cap[0] == 2);
    CHECK(mem_approx_mapq_se(f.opt, &real[0]) == 60);
}

// The SA:Z entry a record is listed under in its other split pieces:
// "rname,pos,strand,CIGAR,mapQ,NM;", with clipping always written as S.
std::string sa_entry_for(const bntseq_t *bns, const bam1_t *b) {
    std::string cigar;
    const uint32_t *ops = bam_get_cigar(b);
    for (uint32_t k = 0; k < b->core.n_cigar; ++k) {
        const int op = bam_cigar_op(ops[k]);
        cigar += std::to_string(bam_cigar_oplen(ops[k]));
        cigar += op == BAM_CHARD_CLIP ? 'S' : bam_cigar_opchr(op);
    }
    // A mapped record with a CIGAR must carry NM, even NM:i:0: aux_int fails on a missing tag.
    const int64_t nm = aux_int(b, "NM");
    return std::string(bns->anns[b->core.tid].name) + "," + std::to_string(b->core.pos + 1) + ","
           + ((b->core.flag & BAM_FREVERSE) ? "-" : "+") + "," + cigar + ","
           + std::to_string(b->core.qual) + "," + std::to_string(nm) + ";";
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
    // Both pieces are on the primary contig 0, whose name the SA oracle reads.
    REQUIRE(primary->core.tid == 0);
    REQUIRE(supp->core.tid == 0);
    CHECK(primary->core.pos == 960);
    CHECK(primary->core.qual == 60);
    CHECK((primary->core.flag & BAM_FSUPPLEMENTARY) == 0);
    CHECK(supp->core.pos == 0);
    CHECK(supp->core.qual == 0);
    CHECK((supp->core.flag & BAM_FSUPPLEMENTARY) != 0);
    // Each piece's SA lists the other, as it was emitted: reference, position,
    // strand, CIGAR, the capped MAPQ 0 on the supplementary, and NM.
    CHECK(aux_str(primary, "SA") == sa_entry_for(&f.ref.bns, supp));
    CHECK(aux_str(supp, "SA") == sa_entry_for(&f.ref.bns, primary));
    CHECK(bam_aux_get(primary, "YQ") == nullptr);
    const int64_t yq = aux_int(supp, "YQ");
    CHECK(memcmp(real.data(), before.data(), real.size() * sizeof(real[0])) == 0);
    // YQ carries the MAPQ the scoring policy emits for the same supplementary.
    f.clear_records();
    f.opt->meth_mapq = MEM_METH_MAPQ_SCORING;
    mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &v, 0, nullptr, nullptr, 17, &snapshot);
    REQUIRE(f.read.n_bams == 2);
    const bam1_t *scored = (bam1_t *) f.read.bams[1];
    REQUIRE(scored->core.pos == 0);
    REQUIRE((scored->core.flag & BAM_FSUPPLEMENTARY) != 0);
    CHECK(scored->core.qual > 0);
    CHECK(yq == scored->core.qual);
}

TEST_CASE("cohort growth preserves live source slots and fused slices restore source offsets") {
    ProjectFixture f;
    bwa_tests::QuietStderr quiet;
    OwnedWorker w(f.opt, 1, 1);
    REQUIRE(w->alt_src != nullptr);
    WorkerRegsGuard live_regs(w, 1);
    w->opt = f.opt;
    w->meth_orig_bns = &f.ref.bns;
    w->meth_orig_pac = f.ref.pac.data();
    std::vector<uint8_t> original(2600, 1);
    w->meth_orig_ref_string = original.data();
    auto r = f.region(1, 0, 150);
    auto dropped = bwa_tests::capped_150(19);
    mem_alnreg_v source{1, 1, &r, dropped.get()};
    mem_meth_project_capture(&source, &w->alt_src[0]);
    const auto saved = w->alt_src[0];
    // A null capture would make the growth checks below compare nothing.
    REQUIRE(saved.a != nullptr);
    w->regs[0].n = w->regs[0].m = 1;
    w->regs[0].a = (mem_alnreg_t *) malloc(sizeof(r));
    REQUIRE(w->regs[0].a != nullptr);
    w->regs[0].a[0] = r;
    ktp_aux_t aux{};
    aux.base_opt = f.opt;
    mem_stream_t st{};
    st.opt = *f.opt;
    aux.streams = &st;
    aux.n_streams = 1;
    st.cohort_n = st.cohort_cap = 1;
    st.cohort_seqs = (bseq1_t *) calloc(1, sizeof(bseq1_t));
    REQUIRE(st.cohort_seqs != nullptr);
    CohortGuard cohort(st);
    for (int slice = 1; slice <= 2; ++slice) {
        ktp_data_t item{};
        SliceGuard slice_guard{item};
        item.stream = &st;
        item.n_seqs = 1;
        item.seqs = (bseq1_t *) calloc(1, sizeof(bseq1_t));
        REQUIRE(item.seqs != nullptr);
        item.seqs[0].name = const_cast<char *>("empty-slice");
        item.seqs[0].seq = item.seqs[0].meth_orig_seq = const_cast<char *>("");
        REQUIRE(kt_pipeline(&aux, 1, &item, *w) == &item);
        REQUIRE(w->alt_src != nullptr);
        REQUIRE(w->nreads == slice + 1);
        REQUIRE(st.cohort_n == slice + 1);
        REQUIRE(st.cohort_cap >= st.cohort_n);
        REQUIRE(st.cohort_seqs != nullptr);
        CHECK(item.n_seqs == 0);
        CHECK(item.seqs == nullptr);
        // Growth must keep both live slots; stop before reading bytes through a lost pointer.
        REQUIRE(w->alt_src[0].a == saved.a);
        CHECK(bwa_tests::capped_entries(w->alt_src[0].capped) == bwa_tests::capped_entries_150(19));
        CHECK(memcmp(w->alt_src[0].a, &r, sizeof(r)) == 0);
        REQUIRE(w->regs[0].a != nullptr);
        REQUIRE(w->regs[0].n == 1);
        CHECK(memcmp(w->regs[0].a, &r, sizeof(r)) == 0);
        CHECK(w->alt_src[slice].a == nullptr);
        CHECK(w->alt_src[slice].n == 0);
        REQUIRE(st.cohort_seqs[slice].n_bams == 1); // fused SE emission really ran.
        REQUIRE(st.cohort_seqs[slice].cap_bams >= 1);
        REQUIRE(st.cohort_seqs[slice].bams != nullptr);
        const auto *b = (bam1_t *) st.cohort_seqs[slice].bams[0];
        REQUIRE(b != nullptr);
        CHECK((b->core.flag & BAM_FUNMAP) != 0);
    }
}

TEST_CASE("the process step keeps an item's cohort, read ids and options on the item's own stream") {
    // Two inputs: a decoy first stream (paired options, its own counters) and
    // the stream the items come from (single-end, read ids from 1000). The
    // process step must take the cohort, the read-id base and the options from
    // item.stream, never from aux->streams[0].
    ProjectFixture f;
    bwa_tests::QuietStderr quiet;
    OwnedWorker w(f.opt, 1, 1);
    REQUIRE(w->alt_src != nullptr);
    w->opt = f.opt;
    w->meth_orig_bns = &f.ref.bns;
    w->meth_orig_pac = f.ref.pac.data();
    std::vector<uint8_t> original(2600, 1);
    w->meth_orig_ref_string = original.data();
    ktp_aux_t aux{};
    aux.base_opt = f.opt;
    mem_stream_t two[2]{};
    two[0].opt = *f.opt;
    two[0].opt.flag |= MEM_F_PE;
    const int decoy_flag = two[0].opt.flag;
    two[0].n_processed = 777;
    two[0].cohort_first_id = 555;
    two[1].opt = *f.opt;
    two[1].opt.flag &= ~(MEM_F_PE | MEM_F_SMARTPE);
    two[1].n_processed = 1000;
    aux.streams = two;
    aux.n_streams = 2;
    aux.cur_read = 1;
    mem_stream_t &st = two[1];
    CohortGuard cohort(st);
    CohortGuard decoy(two[0]);
    for (int slice = 1; slice <= 2; ++slice) {
        ktp_data_t item{};
        SliceGuard slice_guard{item};
        item.stream = &st;
        item.n_seqs = 1;
        item.seqs = (bseq1_t *) calloc(1, sizeof(bseq1_t));
        REQUIRE(item.seqs != nullptr);
        item.seqs[0].name = const_cast<char *>("empty-slice");
        item.seqs[0].seq = item.seqs[0].meth_orig_seq = const_cast<char *>("");
        REQUIRE(kt_pipeline(&aux, 1, &item, *w) == &item);
        // The cohort grows on the item's stream, numbered from its read count.
        REQUIRE(st.cohort_n == slice);
        REQUIRE(st.cohort_seqs != nullptr);
        CHECK(st.cohort_first_id == 1000);
        CHECK(st.n_processed == 1000);   // a partial cohort takes no read ids yet
        REQUIRE(st.cohort_seqs[slice - 1].n_bams == 1);
        REQUIRE(st.cohort_seqs[slice - 1].bams != nullptr);
        const auto *b = (bam1_t *) st.cohort_seqs[slice - 1].bams[0];
        REQUIRE(b != nullptr);
        // Emitted with the item's single-end options, not the decoy's paired ones.
        CHECK((b->core.flag & BAM_FPAIRED) == 0);
        CHECK((b->core.flag & BAM_FUNMAP) != 0);
        // The other input is untouched.
        CHECK(two[0].cohort_n == 0);
        CHECK(two[0].cohort_seqs == nullptr);
        CHECK(two[0].n_processed == 777);
        CHECK(two[0].cohort_first_id == 555);
        CHECK(two[0].opt.flag == decoy_flag);
    }
}

TEST_CASE("the process step aligns an item's reads with the read-id base of the item's own stream") {
    // A read with two equal-score placements: which one is primary follows the
    // read id (the tie-break hashes it), so the record shows the base the
    // alignment was given. The decoy stream's two counters are ids whose
    // placement differs from the item stream's, so taking either of them
    // instead of the item stream's base moves the primary record.
    std::mt19937 rng(1041u);
    std::string ref(2000, 'A');
    for (char &c : ref) c = "ACGT"[rng() % 4];
    ref.replace(1300, 200, ref.substr(300, 200));   // two exact copies of a 200 bp unit
    bwa_tests::TempIndex idx({{"chrT", ref}});
    struct FreeOpt { void operator()(mem_opt_t *p) const { free(p); } };
    std::unique_ptr<mem_opt_t, FreeOpt> opt_owner{mem_opt_init()};
    mem_opt_t *opt = opt_owner.get();
    opt->n_threads = 1;
    bwa_tests::QuietStderr quiet;
    OwnedWorker w(opt, 4, 1);
    w->opt = opt;
    w->fmi = idx.fmi();
    const std::string unit = ref.substr(350, 100);
    // The POS of the primary record of the read aligned as read id `id`.
    auto pos_for = [&](int64_t id) {
        std::string seq = unit;
        bseq1_t b{};
        b.name = const_cast<char *>("tie");
        b.l_seq = (int) seq.size();
        b.seq = &seq[0];
        b.meth_base_ot = -1;
        mem_alnreg_v *regs = w->regs;
        mem_align_cohort_slice(opt, id, 1, &b, regs, nullptr, *w);
        regs[0] = mem_alnreg_v{};   // worker_sam freed the regions with the record
        REQUIRE(b.sam != nullptr);
        const std::string sam = b.sam;
        free(b.sam);
        size_t t = 0;
        for (int k = 0; k < 3; ++k) t = sam.find('\t', t) + 1;
        return std::stol(sam.substr(t, sam.find('\t', t) - t));
    };
    // Ids 0..63 cover both placements; pick a decoy pair with one and a base
    // with the other.
    std::vector<long> pos(64);
    for (int id = 0; id < 64; ++id) {
        pos[id] = pos_for(id);
        REQUIRE((pos[id] == 351 || pos[id] == 1351));
    }
    int d1 = -1, d2 = -1, base = -1;
    for (int a = 0; a < 64 && d2 < 0; ++a)
        for (int b = a + 1; b < 64 && d2 < 0; ++b)
            if (pos[a] == pos[b]) { d1 = a; d2 = b; }
    REQUIRE(d2 >= 0);
    for (int c = 0; c < 64 && base < 0; ++c)
        if (pos[c] != pos[d1]) base = c;
    REQUIRE(base >= 0);

    ktp_aux_t aux{};
    aux.base_opt = opt;
    mem_stream_t two[2]{};
    two[0].opt = *opt;
    two[0].opt.flag |= MEM_F_PE;
    two[0].n_processed = d1;
    two[0].cohort_first_id = d2;
    two[1].opt = *opt;
    two[1].n_processed = base;
    aux.streams = two;
    aux.n_streams = 2;
    aux.cur_read = 1;
    mem_stream_t &st = two[1];
    CohortGuard cohort(st);
    CohortGuard decoy(two[0]);
    std::string seq = unit;
    ktp_data_t item{};
    SliceGuard slice_guard{item};
    item.stream = &st;
    item.n_seqs = 1;
    item.seqs = (bseq1_t *) calloc(1, sizeof(bseq1_t));
    REQUIRE(item.seqs != nullptr);
    item.seqs[0].name = const_cast<char *>("tie");
    item.seqs[0].l_seq = (int) seq.size();
    item.seqs[0].seq = &seq[0];
    item.seqs[0].meth_base_ot = -1;
    REQUIRE(kt_pipeline(&aux, 1, &item, *w) == &item);
    REQUIRE(st.cohort_n == 1);
    REQUIRE(st.cohort_seqs != nullptr);
    CHECK(st.cohort_first_id == base);
    REQUIRE(st.cohort_seqs[0].sam != nullptr);
    const std::string sam = st.cohort_seqs[0].sam;
    free(st.cohort_seqs[0].sam);
    st.cohort_seqs[0].sam = nullptr;
    size_t t = 0;
    for (int k = 0; k < 3; ++k) t = sam.find('\t', t) + 1;
    INFO("item base " << base << ", decoy ids " << d1 << " and " << d2 << ": " << sam);
    CHECK(std::stol(sam.substr(t, sam.find('\t', t) - t)) == pos[base]);
    CHECK(two[0].cohort_n == 0);
    CHECK(two[0].n_processed == d1);
    CHECK(two[0].cohort_first_id == d2);
}

enum class Unmatched { zero_primary, hard_cap, primary, supplementary, secondary_supp, forced_secondary };
void unmatched_diagnostics_case(Unmatched mode) {
    ProjectFixture f;
    const bool zero_primary = mode == Unmatched::zero_primary, hard_cap = mode == Unmatched::hard_cap;
    const bool forced_secondary = mode == Unmatched::forced_secondary;
    const bool primary_only = mode == Unmatched::primary || forced_secondary;
    const bool secondary_supp = mode == Unmatched::secondary_supp;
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
        CHECK(aux_int(unmatched, "YQ") == 60);
    }
    CHECK(aux_int(unmatched, "AS") == (primary_only ? 150 : 100));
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

TRACED_CASE("unmatched diagnostics use final uncapped emitted MAPQ: zero primary ceiling suppresses the unmatched supplementary count",
            unmatched_diagnostics_case(Unmatched::zero_primary))

TRACED_CASE("unmatched diagnostics use final uncapped emitted MAPQ: supp_rep_hard_cap suppresses the unmatched supplementary count",
            unmatched_diagnostics_case(Unmatched::hard_cap))

TRACED_CASE("unmatched diagnostics use final uncapped emitted MAPQ: a positive unmatched primary counts once",
            unmatched_diagnostics_case(Unmatched::primary))

TRACED_CASE("unmatched diagnostics use final uncapped emitted MAPQ: a positive unmatched supplementary counts once",
            unmatched_diagnostics_case(Unmatched::supplementary))

TRACED_CASE("unmatched diagnostics use final uncapped emitted MAPQ: M-flagged supplementary records are secondary and do not count",
            unmatched_diagnostics_case(Unmatched::secondary_supp))

TRACED_CASE("unmatched diagnostics use final uncapped emitted MAPQ: extra-flagged secondary records do not count",
            unmatched_diagnostics_case(Unmatched::forced_secondary))

// Non-projection conversion-blind caps: a real primary whose region the shadow emits as a
// supplementary record is capped at that record's lowered MAPQ, not its raw single-end MAPQ.
TEST_CASE("SE conversion-blind cap uses the MAPQ the shadow writes for a supplementary region") {
    ProjectFixture f;
    // P: read [0,70) on primary:100, only A/G, an exact match (score 70, MAPQ 60). F: read
    // [70,150) on primary:500, A/G except three read Cs over reference Ts (mirror cells): 65 under
    // genomic scoring, 80 conversion-blind, so the shadow sorts F first and emits P supplementary.
    std::string q(150, 'A');
    for (int i = 0; i < 150; ++i) q[i] = (i * 7 % 3) ? 'A' : 'G';
    for (int i = 0; i < 70; ++i) f.base(100 + i, q[i]);
    for (int i = 70; i < 150; ++i) f.base(430 + i, q[i]);
    for (int i : {90, 110, 130}) { q[i] = 'C'; f.base(430 + i, 'T'); }
    f.query = q;
    f.read.seq = f.read.meth_orig_seq = &f.query[0];
    auto p = f.region(0, 100, 70, 0, 70);
    auto x = f.region(0, 500, 65, 70, 150);
    x.frac_rep = 0.5f; // the shadow's first record then has MAPQ 30
    std::vector<mem_alnreg_t> real = {p, x};
    REQUIRE(mem_approx_mapq_se(f.opt, &real[0]) == 60);
    mem_alnreg_v v{real.size(), real.size(), real.data(), 0};
    int want = 30;
    SUBCASE("lowered to the shadow's first record") {}
    SUBCASE("-q keeps the supplementary MAPQ") { want = 60; f.opt->flag |= MEM_F_KEEP_SUPP_MAPQ; }
    SUBCASE("--supp-rep-hard-cap zeroes a repetitive supplementary") {
        want = 0; // the real first record is never hard-capped; the shadow's supplementary is
        f.opt->supp_rep_hard_cap = 3;
        real[0].chain_n_hits = p.chain_n_hits = 3;
    }
    mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &v, 0, nullptr, nullptr, 17);
    REQUIRE(f.read.n_bams == 2);
    const bam1_t *b = (bam1_t *) f.read.bams[0];
    CHECK(b->core.pos == 100);
    CHECK((b->core.flag & BAM_FSUPPLEMENTARY) == 0);
    CHECK(b->core.qual == want);
    CHECK((bam_aux_get(b, "YQ") != nullptr) == (want != 60));
    // Oracle: the ordinary emitter on the mirror-free scores (F at 80, sorted first) writes P's
    // record at the same MAPQ.
    f.clear_records();
    f.opt->meth_mapq = MEM_METH_MAPQ_SCORING;
    auto freed = x;
    freed.score = freed.truesc = 80;
    std::vector<mem_alnreg_t> blind = {freed, p};
    mem_alnreg_v bv{blind.size(), blind.size(), blind.data(), 0};
    mem_reg2sam(f.opt, &f.ref.bns, f.ref.pac.data(), &f.read, &bv, 0, nullptr, nullptr, 17);
    REQUIRE(f.read.n_bams == 2);
    CHECK(((bam1_t *) f.read.bams[0])->core.pos == 500);
    const bam1_t *o = (bam1_t *) f.read.bams[1];
    REQUIRE(o->core.pos == 100);
    CHECK((o->core.flag & BAM_FSUPPLEMENTARY) != 0);
    CHECK(o->core.qual == want);
}

}
