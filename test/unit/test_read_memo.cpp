// Unit tests for read_memo (--dedup-reads whole-read-pair memoization).
//
// Covers the pieces of logic that carry correctness weight:
//   (1) the pre-pass fingerprint + full-byte VERIFY grouping -- in particular
//       that two pairs which collide on the ends-only fingerprint but differ in
//       the middle are NOT grouped (the verify memcmp must catch them), that
//       both mates must match, and that mate ORDER matters;
//   (2) --dedup-reads / BWAMEM3_DEDUP_READS mode resolution precedence; and
//   (3) read_memo_convert_non_reps, the armed path's 2-bit conversion: DUPs
//       converted, REPs left to kernel1, each read exactly once;
//   (4) two pre-passes in flight at once each get their own chunk's answer
//       (the module scratch is locked); and
//   (5) the one eligibility gate both of those callers share; and
//   (6) under --meth, the key covers the original bases and the read number,
//       not just the projected bases kernel1 seeds on, and the fingerprint
//       hashes every original base, so pairs differing only inside the read
//       do not all share one chain.
//
// Phase 1 does not consume role[]/rep_pair[] in the aligner, so these tests pin
// the pre-pass semantics directly rather than through end-to-end output.

#include "doctest/doctest.h"

#include "read_memo.h"      // read_memo_prepass, read_memo_state, mode API
#include "bwa.h"            // bseq1_t
#include "bntseq.h"         // nst_nt4_decode
#include "bwamem.h"         // mem_read_memo_prepass_eligible, mem_opt_t

#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <thread>
#include <vector>

namespace {

// A set of read-pairs whose bases stay alive for the pre-pass. seqs[] points
// into the owned strings; role/rep_pair come back from the module.
struct PairSet {
    std::vector<std::string> bases;   // 2 per pair (interleaved r1,r2)
    std::vector<bseq1_t>     seqs;

    void add(const std::string &r1, const std::string &r2) {
        bases.push_back(r1);
        bases.push_back(r2);
    }
    // Finalize: build the bseq1_t array pointing at the owned strings. The
    // pointers are mutable (&s[0], not c_str()): read_memo_convert_non_reps
    // writes through them.
    // reset = false leaves the module's state alone: the concurrent case resets
    // once before its threads start, since a reset in the loop would write the
    // skip counter while the other thread's pre-pass reads it.
    read_memo_result run(read_memo_state *st, bool reset = true) {
        seqs.assign(bases.size(), bseq1_t{});
        for (size_t i = 0; i < bases.size(); ++i) {
            memset(&seqs[i], 0, sizeof(bseq1_t));
            seqs[i].seq   = &bases[i][0];
            seqs[i].l_seq = (int)bases[i].size();
        }
        // Under auto, a duplicate-free set from an earlier case arms the
        // pre-pass skip; clear it so each case groups its own pairs.
        if (reset) read_memo_reset_for_testing();
        return read_memo_prepass(nullptr, seqs.data(), (int)seqs.size(), st);
    }
};

// A 150bp read whose 32-byte ends are all `end` and whose middle is `mid`.
// Two reads sharing `end` collide on the ends-only fingerprint regardless of
// their middles -- exactly the case the VERIFY memcmp must separate.
std::string longread(char end, char mid) {
    return std::string(40, end) + std::string(70, mid) + std::string(40, end);
}

read_memo_state fresh_state() { return read_memo_state{ 0, nullptr, nullptr, 0 }; }

// Owns a read_memo_state for one test case and frees its buffers on exit, also
// when a REQUIRE ends the case early, so the unit binary runs clean under
// LeakSanitizer. read_memo_state_free tolerates a second call.
struct OwnedState {
    read_memo_state st = fresh_state();
    OwnedState() = default;
    OwnedState(const OwnedState &) = delete;
    OwnedState &operator=(const OwnedState &) = delete;
    ~OwnedState() { read_memo_state_free(&st); }
};

} // namespace

TEST_CASE("identical pairs are grouped; distinct pairs are not"
          * doctest::test_suite("unit/read_memo")) {
    PairSet ps;
    ps.add("AAAACCCC", "GGGGTTTT");   // pair 0
    ps.add("AAAACCCC", "GGGGTTTT");   // pair 1 == pair 0
    ps.add("AAAACCCC", "GGGGTTTA");   // pair 2: r2 differs -> distinct
    OwnedState owned_st;
    read_memo_state &st = owned_st.st;
    read_memo_result r = ps.run(&st);

    CHECK(r.pairs == 3);
    CHECK(r.dup_pairs == 1);
    CHECK(st.role[0] == 1);            // REP
    CHECK(st.role[1] == 2);            // DUP
    CHECK(st.rep_pair[1] == 0);        // of pair 0
    CHECK(st.role[2] == 1);            // REP (distinct)
}

// kernel1's in-place conversion of the reads it seeds (mem_kernel1_core).
static void kernel1_convert(bseq1_t *s)
{
    for (int i = 0; i < s->l_seq; ++i)
        s->seq[i] = (char) nst_nt4_decode((unsigned char) s->seq[i], 4);
}

static std::string bytes_of(const bseq1_t &s) { return std::string(s.seq, (size_t) s.l_seq); }

TEST_CASE("convert_non_reps converts DUPs once and leaves REPs to kernel1"
          * doctest::test_suite("unit/read_memo")) {
    // '-' and lowercase exercise the table; '-' encodes as N (4) like any non-ACGT byte.
    PairSet ps;
    ps.add("ACGT-Nac", "TTGG-CCA");   // pair 0: REP
    ps.add("GGGGCCCC", "AAAA-TTT");   // pair 1: REP (distinct)
    ps.add("ACGT-Nac", "TTGG-CCA");   // pair 2: DUP of pair 0
    OwnedState owned_st;
    read_memo_state &st = owned_st.st;
    ps.run(&st);
    REQUIRE(st.role[0] == READ_MEMO_ROLE_REP);
    REQUIRE(st.role[1] == READ_MEMO_ROLE_REP);
    REQUIRE(st.role[2] == READ_MEMO_ROLE_DUP);
    const std::vector<std::string> ascii = ps.bases;  // seqs alias ps.bases: snapshot

    read_memo_convert_non_reps(&st, ps.seqs.data(), 0, 6);

    // REPs are untouched (still ASCII): kernel1 converts them.
    for (int l = 0; l < 4; ++l) CHECK(bytes_of(ps.seqs[l]) == ascii[l]);
    // DUPs are 2-bit, '-' encoded as N.
    CHECK(bytes_of(ps.seqs[4]) == std::string("\x00\x01\x02\x03\x04\x04\x00\x01", 8));
    CHECK(bytes_of(ps.seqs[5]) == std::string("\x03\x03\x02\x02\x04\x01\x01\x00", 8));

    // After kernel1 converts the REPs, each REP read equals its DUP read byte
    // for byte -- exactly what --dedup-reads off gives both.
    for (int l = 0; l < 4; ++l) kernel1_convert(&ps.seqs[l]);
    CHECK(bytes_of(ps.seqs[0]) == bytes_of(ps.seqs[4]));
    CHECK(bytes_of(ps.seqs[1]) == bytes_of(ps.seqs[5]));
    read_memo_state_free(&st);
}

TEST_CASE("convert_non_reps indexes roles by the work item's global read index"
          * doctest::test_suite("unit/read_memo")) {
    PairSet ps;
    ps.add("ACGT-Nac", "TTGG-CCA");   // pair 0: REP (outside the work item)
    ps.add("GGGGCCCC", "AAAA-TTT");   // pair 1: REP
    ps.add("ACGT-Nac", "TTGG-CCA");   // pair 2: DUP of pair 0
    OwnedState owned_st;
    read_memo_state &st = owned_st.st;
    ps.run(&st);
    const std::vector<std::string> ascii = ps.bases;  // seqs alias ps.bases: snapshot

    // Work item = reads [2, 6): pairs 1 and 2.
    read_memo_convert_non_reps(&st, ps.seqs.data() + 2, 2, 4);

    for (int l = 0; l < 4; ++l) CHECK(bytes_of(ps.seqs[l]) == ascii[l]);  // pair 0 outside, pair 1 REP
    CHECK(bytes_of(ps.seqs[4]) == std::string("\x00\x01\x02\x03\x04\x04\x00\x01", 8));
    CHECK(bytes_of(ps.seqs[5]) == std::string("\x03\x03\x02\x02\x04\x01\x01\x00", 8));
    read_memo_state_free(&st);
}

TEST_CASE("ends-only fingerprint collision is caught by the byte verify"
          * doctest::test_suite("unit/read_memo")) {
    // Both pairs share identical 32-byte ends on both mates but differ only in
    // the middle -> same fingerprint, must NOT be grouped.
    PairSet ps;
    ps.add(longread('A', 'C'), longread('G', 'T'));
    ps.add(longread('A', 'X'), longread('G', 'T'));   // r1 middle differs
    OwnedState owned_st;
    read_memo_state &st = owned_st.st;
    read_memo_result r = ps.run(&st);

    CHECK(r.dup_pairs == 0);
    CHECK(st.role[0] == 1);
    CHECK(st.role[1] == 1);            // distinct despite fingerprint collision
}

TEST_CASE("both mates must match, and mate order matters"
          * doctest::test_suite("unit/read_memo")) {
    PairSet ps;
    ps.add("AAAA", "CCCC");            // pair 0
    ps.add("AAAA", "GGGG");            // r2 differs -> distinct
    ps.add("CCCC", "AAAA");            // swapped order -> distinct from pair 0
    ps.add("AAAA", "CCCC");            // == pair 0
    OwnedState owned_st;
    read_memo_state &st = owned_st.st;
    read_memo_result r = ps.run(&st);

    CHECK(r.dup_pairs == 1);
    CHECK(st.role[1] == 1);
    CHECK(st.role[2] == 1);
    CHECK(st.role[3] == 2);
    CHECK(st.rep_pair[3] == 0);
}

TEST_CASE("length mismatch is not a duplicate"
          * doctest::test_suite("unit/read_memo")) {
    PairSet ps;
    ps.add("AAAACCCC", "GGGG");
    ps.add("AAAACCCC", "GGGGG");       // r2 one base longer
    OwnedState owned_st;
    read_memo_state &st = owned_st.st;
    read_memo_result r = ps.run(&st);
    CHECK(r.dup_pairs == 0);
}

TEST_CASE("three-way duplicate set collapses to one representative"
          * doctest::test_suite("unit/read_memo")) {
    PairSet ps;
    for (int i = 0; i < 3; ++i) ps.add("ACGTACGT", "TTGGCCAA");
    OwnedState owned_st;
    read_memo_state &st = owned_st.st;
    read_memo_result r = ps.run(&st);
    CHECK(r.dup_pairs == 2);
    CHECK(st.role[0] == 1);
    CHECK(st.role[1] == 2);
    CHECK(st.role[2] == 2);
    CHECK(st.rep_pair[1] == 0);
    CHECK(st.rep_pair[2] == 0);
}

TEST_CASE("mode resolution: CLI value wins"
          * doctest::test_suite("unit/read_memo")) {
    mem_dedup_reads_configure("off");  CHECK(read_memo_mode() == READMEMO_OFF);
    mem_dedup_reads_configure("on");   CHECK(read_memo_mode() == READMEMO_ON);
    mem_dedup_reads_configure("auto"); CHECK(read_memo_mode() == READMEMO_AUTO);
    mem_dedup_reads_configure("2");    CHECK(read_memo_mode() == READMEMO_AUTO);
    mem_dedup_reads_configure("0");    CHECK(read_memo_mode() == READMEMO_OFF);
}

TEST_CASE("mode resolution: env used when no CLI value, CLI overrides env"
          * doctest::test_suite("unit/read_memo")) {
    // Save the inherited value so this test does not clobber a runner-provided
    // BWAMEM3_DEDUP_READS for later tests (test-order independence).
    const char *prev = getenv("BWAMEM3_DEDUP_READS");
    const std::string saved = prev ? prev : "";
    const bool had_prev = prev != nullptr;

    setenv("BWAMEM3_DEDUP_READS", "on", 1);
    mem_dedup_reads_configure(nullptr);  CHECK(read_memo_mode() == READMEMO_ON);   // env
    mem_dedup_reads_configure("off");    CHECK(read_memo_mode() == READMEMO_OFF);  // CLI beats env

    if (had_prev) setenv("BWAMEM3_DEDUP_READS", saved.c_str(), 1);
    else unsetenv("BWAMEM3_DEDUP_READS");
}

// A/B controller: feed alternating armed/unarmed per-pair-cost samples and check
// it latches on the MEASURED difference of the two means. `armed` samples carry a
// copy_ns that the controller adds to their cost; `unarmed` samples are the full
// align. Small variations give the z-test nonzero variance.
TEST_CASE("controller latches auto ON when the armed chunk is measurably cheaper"
          * doctest::test_suite("unit/read_memo")) {
    read_memo_reset_for_testing();
    mem_dedup_reads_configure("auto");
    REQUIRE(read_memo_mode() == READMEMO_AUTO);
    // Expensive reads: armed (REP-only) align is ~half the full align, so even
    // with the copy overhead the armed per-pair cost is far lower -> latch ON.
    const uint64_t armed_align[3] = { 500000, 520000, 490000 };
    const uint64_t full_align[3]  = { 1000000, 1050000, 980000 };
    for (int i = 0; i < 3; ++i) {
        read_memo_result ra{ /*pairs*/ 1000, /*dup*/ 500, /*probe_ns*/ 1000 };
        read_memo_controller_observe(ra, armed_align[i], /*copy_ns*/ 3000, /*armed*/ true);
        read_memo_result ro{ 1000, 500, 1000 };
        read_memo_controller_observe(ro, full_align[i], /*copy_ns*/ 0, /*armed*/ false);
    }
    CHECK(read_memo_active() == READMEMO_ON);
    mem_dedup_reads_configure("off");
    CHECK(read_memo_active() == READMEMO_OFF);  // explicit off overrides the latch
}

TEST_CASE("should_arm: mode gating, dup-free skip, and auto alternation"
          * doctest::test_suite("unit/read_memo")) {
    read_memo_reset_for_testing();
    mem_dedup_reads_configure("off");
    CHECK(read_memo_should_arm(500) == 0);            // off never arms
    mem_dedup_reads_configure("on");
    CHECK(read_memo_should_arm(500) == 1);            // on arms when dups present
    CHECK(read_memo_should_arm(0) == 0);              // ... never without duplicates
    read_memo_reset_for_testing();
    mem_dedup_reads_configure("auto");
    CHECK(read_memo_should_arm(0) == 0);              // dup-free chunk: unarmed, no alt advance
    const int a0 = read_memo_should_arm(500);
    const int a1 = read_memo_should_arm(500);
    CHECK((a0 + a1) == 1);                            // measuring alternates: exactly one armed
    CHECK(a0 != a1);
}

TEST_CASE("auto floor: a chunk under 5 per mille duplicates never arms or feeds the A/B"
          * doctest::test_suite("unit/read_memo")) {
    read_memo_reset_for_testing();
    mem_dedup_reads_configure("auto");
    CHECK(read_memo_should_arm(4, 1000) == 0);        // 4 per mille: below the floor
    CHECK(read_memo_should_arm(4, 1000) == 0);        // ... and no alternation advance
    const int a0 = read_memo_should_arm(5, 1000);     // 5 per mille: measured as before
    const int a1 = read_memo_should_arm(5, 1000);
    CHECK(a0 != a1);
    mem_dedup_reads_configure("on");
    CHECK(read_memo_should_arm(1, 1000) == 1);        // forced on ignores the floor
    // Sub-floor chunks with a huge armed saving must not latch auto ON.
    read_memo_reset_for_testing();
    mem_dedup_reads_configure("auto");
    for (int i = 0; i < 8; ++i) {
        read_memo_result r{ 100000, 10, 1000 };
        read_memo_controller_observe(r, 100000 + (uint64_t)i, 0, /*armed*/ true);
        read_memo_controller_observe(r, 900000 + (uint64_t)i, 0, /*armed*/ false);
    }
    CHECK(read_memo_active() == READMEMO_OFF);
}

TEST_CASE("controller latches auto OFF when the memo overhead exceeds the saving"
          * doctest::test_suite("unit/read_memo")) {
    read_memo_reset_for_testing();
    mem_dedup_reads_configure("auto");
    // Cheap reads: skipping the duplicates barely shrinks the align phase
    // (armed align ~= full align), but the copy pass adds real overhead, so the
    // armed per-pair cost is HIGHER -> latch OFF despite a high (50%) dup rate.
    // This is the case the naive benefit model got wrong.
    const uint64_t armed_align[3] = { 480000, 500000, 470000 };
    const uint64_t full_align[3]  = { 505000, 520000, 495000 };
    for (int i = 0; i < 3; ++i) {
        read_memo_result ra{ 1000, 500, 1000 };
        read_memo_controller_observe(ra, armed_align[i], /*copy_ns*/ 120000, /*armed*/ true);
        read_memo_result ro{ 1000, 500, 1000 };
        read_memo_controller_observe(ro, full_align[i], /*copy_ns*/ 0, /*armed*/ false);
    }
    CHECK(read_memo_active() == READMEMO_OFF);
}

namespace {

// `pairs` read-pairs drawn from a small pool of distinct pairs, so the chunk has
// many duplicate sets (and many fingerprint-map hits) for the pre-pass to build.
PairSet pooled_pairs(int pairs, int pool, unsigned seed)
{
    std::mt19937 rng(seed);
    std::vector<std::pair<std::string, std::string>> distinct;
    for (int i = 0; i < pool; ++i) {
        std::string r1(100, 'A'), r2(100, 'A');
        for (auto &c : r1) c = "ACGT"[rng() % 4];
        for (auto &c : r2) c = "ACGT"[rng() % 4];
        distinct.emplace_back(r1, r2);
    }
    PairSet ps;
    for (int i = 0; i < pairs; ++i) {
        const auto &d = distinct[rng() % pool];
        ps.add(d.first, d.second);
    }
    return ps;
}

} // namespace

TEST_CASE("concurrent pre-passes on different chunks each get their own answer"
          * doctest::test_suite("unit/read_memo")) {
    // read_memo_prepass may be called from two threads at once (the pipeline's
    // read step and mem_process_seqs both call it; in the pipeline they do not
    // overlap, but the API allows it). They share the module's fingerprint map
    // and chain scratch, so this needs the module lock: without it one pass
    // clears or overwrites the map under the other.
    PairSet a = pooled_pairs(6000, 700, 1), b = pooled_pairs(9000, 50, 2);
    read_memo_state ea = fresh_state(), eb = fresh_state();
    const read_memo_result ra = a.run(&ea), rb = b.run(&eb);
    REQUIRE(ra.dup_pairs > 0);
    REQUIRE(rb.dup_pairs > 0);

    int bad_a = 0, bad_b = 0;
    auto loop = [](PairSet *ps, const read_memo_state *expect, int64_t dups, int *bad) {
        OwnedState owned_st;
        read_memo_state &st = owned_st.st;
        for (int it = 0; it < 25; ++it) {
            // No reset here: both sets are above the auto floor, so neither
            // arms the skip, and a.run / b.run above reset the module once.
            const read_memo_result r = ps->run(&st, false);
            if (r.dup_pairs != dups || st.npairs != expect->npairs
                || memcmp(st.role, expect->role, (size_t)st.npairs) != 0
                || memcmp(st.rep_pair, expect->rep_pair, (size_t)st.npairs * sizeof(int32_t)) != 0)
                ++*bad;
        }
        read_memo_state_free(&st);
    };
    std::thread ta(loop, &a, &ea, ra.dup_pairs, &bad_a);
    std::thread tb(loop, &b, &eb, rb.dup_pairs, &bad_b);
    ta.join();
    tb.join();
    CHECK(bad_a == 0);
    CHECK(bad_b == 0);
    read_memo_state_free(&ea);
    read_memo_state_free(&eb);
}

TEST_CASE("pre-pass eligibility: PE (--meth included), even n > 0, dedup not off"
          * doctest::test_suite("unit/read_memo")) {
    // The read step runs the pre-pass early only where mem_process_seqs would
    // use it, through this one gate; a chunk it wrongly admitted would be
    // handed a pre-pass mem_process_seqs never asked for, and one it wrongly
    // refused would just fall back to the serial pre-pass.
    mem_opt_t *opt = mem_opt_init();
    REQUIRE(opt != NULL);
    opt->flag |= MEM_F_PE;
    mem_dedup_reads_configure("on");
    CHECK(mem_read_memo_prepass_eligible(opt, 2) == 1);
    CHECK(mem_read_memo_prepass_eligible(opt, 1000000) == 1);
    CHECK(mem_read_memo_prepass_eligible(opt, 0) == 0);
    CHECK(mem_read_memo_prepass_eligible(opt, 7) == 0);
    mem_dedup_reads_configure("auto");
    CHECK(mem_read_memo_prepass_eligible(opt, 2) == 1);
    opt->meth.meth_mode = 1;   // --meth keys on the original bases (see the --meth case)
    CHECK(mem_read_memo_prepass_eligible(opt, 2) == 1);
    opt->meth.meth_mode = 0;
    opt->flag &= ~MEM_F_PE;
    CHECK(mem_read_memo_prepass_eligible(opt, 2) == 0);
    opt->flag |= MEM_F_PE;
    if (!read_memo_verify()) {   // VERIFY forces the pre-pass even when off
        mem_dedup_reads_configure("off");
        CHECK(mem_read_memo_prepass_eligible(opt, 2) == 0);
    }
    mem_dedup_reads_configure("auto");
    free(opt);
}

TEST_CASE("--meth: pairs alike in projected bases but not in original ones are not grouped"
          * doctest::test_suite("unit/read_memo")) {
    // Extension scores meth_orig_seq, so a pair whose projected bases match a
    // representative's but whose original bases differ (an unconverted C on R1
    // that projects to the same T) can align differently and must stay a REP.
    // Same original bases and read number: grouped.
    const std::string p1 = longread('A', 'T'), p2 = longread('A', 'G');   // projected
    std::vector<std::string> orig = {
        longread('A', 'T'), p2,                                           // pair 0
        longread('A', 'T'), p2,                                           // pair 1: same as 0
        longread('A', 'C'), p2,                                           // pair 2: R1 C, projects to p1
        longread('A', 'T'), p2,                                           // pair 3: R2 read number differs
    };
    PairSet ps;
    for (int i = 0; i < 4; ++i) ps.add(p1, p2);
    ps.seqs.assign(ps.bases.size(), bseq1_t{});
    for (size_t i = 0; i < ps.bases.size(); ++i) {
        memset(&ps.seqs[i], 0, sizeof(bseq1_t));
        ps.seqs[i].seq           = &ps.bases[i][0];
        ps.seqs[i].l_seq         = (int)ps.bases[i].size();
        ps.seqs[i].meth_orig_seq = &orig[i][0];
        ps.seqs[i].meth_base_ot  = (i & 1) ? 0 : 1;
    }
    ps.seqs[7].meth_base_ot = 1;
    OwnedState o;
    read_memo_reset_for_testing();   // no pre-pass skip carried from an earlier case
    read_memo_result r = read_memo_prepass(nullptr, ps.seqs.data(), (int)ps.seqs.size(), &o.st);
    CHECK(r.dup_pairs == 1);
    CHECK(o.st.role[0] == READ_MEMO_ROLE_REP);
    CHECK(o.st.role[1] == READ_MEMO_ROLE_DUP);
    CHECK(o.st.rep_pair[1] == 0);
    CHECK(o.st.role[2] == READ_MEMO_ROLE_REP);
    CHECK(o.st.role[3] == READ_MEMO_ROLE_REP);
}

TEST_CASE("--meth: pairs differing only inside the read do not share one fingerprint chain"
          * doctest::test_suite("unit/read_memo")) {
    // Amplicon EM-seq pairs share their ends and differ at internal C/T sites.
    // Were the fingerprint to cover only the read ends, every such pair would
    // land in one chain and the pre-pass would byte-compare each new pair with
    // every earlier one: quadratic in the chunk. The fingerprint covers every
    // original base, so distinct pairs rarely meet in a chain.
    const int npairs = 512;
    std::mt19937 rng(866);
    std::vector<std::string> orig;
    PairSet ps;
    for (int i = 0; i < npairs; ++i) {
        std::string r1 = longread('A', 'C');
        for (int k = 40; k < 110; ++k) if (rng() & 1) r1[k] = 'T';   // internal C/T calls
        orig.push_back(r1);
        orig.push_back(longread('G', 'A'));
        ps.add(longread('A', 'T'), longread('G', 'A'));               // projected (C->T on R1)
    }
    ps.seqs.assign(ps.bases.size(), bseq1_t{});
    for (size_t i = 0; i < ps.bases.size(); ++i) {
        memset(&ps.seqs[i], 0, sizeof(bseq1_t));
        ps.seqs[i].seq           = &ps.bases[i][0];
        ps.seqs[i].l_seq         = (int)ps.bases[i].size();
        ps.seqs[i].meth_orig_seq = &orig[i][0];
        ps.seqs[i].meth_base_ot  = (i & 1) ? 0 : 1;
    }
    OwnedState o;
    read_memo_reset_for_testing();
    read_memo_result r = read_memo_prepass(nullptr, ps.seqs.data(), (int)ps.seqs.size(), &o.st);
    CHECK(r.dup_pairs == 0);                                          // 2^70 patterns: no repeats
    // Ends-only hashing would compare npairs*(npairs-1)/2 = 130816 times.
    CHECK(read_memo_last_compares_for_testing() < (uint64_t)npairs);
}

TEST_CASE("--meth: pairs differing only in each word's high byte do not share one fingerprint chain"
          * doctest::test_suite("unit/read_memo")) {
    // 240-base EM-seq reads whose C/T sites fall at 47 + 8k: the last byte of
    // each 8-byte word the fingerprint reads. A hash that only carries bits
    // upward (xor, then multiply) keeps every such difference in its top 8 bits,
    // so 4096 distinct pairs would share at most 256 fingerprints and the
    // pre-pass would byte-compare each new pair with ~1/256 of the earlier ones.
    const int npairs = 4096, len = 240;
    std::vector<std::string> orig;
    PairSet ps;
    const std::string mate(len, 'G');
    for (int i = 0; i < npairs; ++i) {
        std::string r1(len, 'A');
        for (int k = 0; k < 20; ++k) r1[47 + 8 * k] = ((i >> (k % 12)) & 1) ? 'T' : 'C';
        orig.push_back(r1);
        orig.push_back(mate);
        ps.add(std::string(len, 'T'), mate);                      // projected (C->T on R1)
    }
    ps.seqs.assign(ps.bases.size(), bseq1_t{});
    for (size_t i = 0; i < ps.bases.size(); ++i) {
        memset(&ps.seqs[i], 0, sizeof(bseq1_t));
        ps.seqs[i].seq           = &ps.bases[i][0];
        ps.seqs[i].l_seq         = (int)ps.bases[i].size();
        ps.seqs[i].meth_orig_seq = &orig[i][0];
        ps.seqs[i].meth_base_ot  = (i & 1) ? 0 : 1;
    }
    OwnedState o;
    read_memo_reset_for_testing();
    read_memo_result r = read_memo_prepass(nullptr, ps.seqs.data(), (int)ps.seqs.size(), &o.st);
    CHECK(r.dup_pairs == 0);                                          // 2^12 distinct patterns
    // Top-byte-only fingerprints would compare about npairs^2 / 512 = 32768 times.
    CHECK(read_memo_last_compares_for_testing() < (uint64_t)npairs);
    read_memo_reset_for_testing();
}

TEST_CASE("--meth auto: arm on a 2% duplicate rate; skip the pre-pass after a near-duplicate-free chunk"
          * doctest::test_suite("unit/read_memo")) {
    if (read_memo_verify()) {   // VERIFY keeps the full pre-pass on every chunk
        MESSAGE("skipped: BWAMEM3_DEDUP_READS_VERIFY is set, so auto never skips the pre-pass");
        return;
    }
    mem_opt_t *opt = mem_opt_init();
    REQUIRE(opt != NULL);
    opt->flag |= MEM_F_PE;
    opt->meth.meth_mode = 1;
    mem_dedup_reads_configure("auto");
    read_memo_reset_for_testing();
    CHECK(read_memo_meth_auto(opt) == 1);

    // Arm threshold: 2 duplicates in 100 pairs arms, 1 does not.
    CHECK(read_memo_meth_should_arm(read_memo_result{ 100, 2, 0 }) == 1);
    CHECK(read_memo_meth_should_arm(read_memo_result{ 100, 1, 0 }) == 0);
    CHECK(read_memo_meth_should_arm(read_memo_result{ 0, 0, 0 }) == 0);

    // 400 distinct pairs (0 duplicates, < 0.5%): the next chunk's pre-pass is
    // skipped, so its duplicates are not counted and every pair is a REP.
    auto make = [](PairSet &ps, int distinct, int copies) {
        for (int i = 0; i < distinct; ++i)
            for (int c = 0; c < copies; ++c) {
                std::string r1 = longread('A', 'C'), r2 = longread('G', 'T');
                for (int b = 0; b < 12; ++b) { r1[40 + b] = "ACGT"[(i >> (2 * (b % 6))) & 3]; r2[40 + b] = "ACGT"[(i >> b) & 3]; }
                ps.add(r1, r2);
            }
    };
    auto run_meth = [&](PairSet &ps, read_memo_state *st) {
        ps.seqs.assign(ps.bases.size(), bseq1_t{});
        for (size_t i = 0; i < ps.bases.size(); ++i) {
            memset(&ps.seqs[i], 0, sizeof(bseq1_t));
            ps.seqs[i].seq = &ps.bases[i][0];
            ps.seqs[i].l_seq = (int)ps.bases[i].size();
            ps.seqs[i].meth_orig_seq = &ps.bases[i][0];
            ps.seqs[i].meth_base_ot = (i & 1) ? 0 : 1;
        }
        return read_memo_prepass(opt, ps.seqs.data(), (int)ps.seqs.size(), st);
    };
    PairSet uniq, dups;
    make(uniq, 400, 1);
    make(dups, 50, 4);
    OwnedState a, b, c;
    CHECK(run_meth(uniq, &a.st).dup_pairs == 0);
    read_memo_result rs = run_meth(dups, &b.st);
    CHECK(rs.pairs == 200);
    CHECK(rs.dup_pairs == 0);
    for (int i = 0; i < 200; ++i) CHECK(b.st.role[i] == READ_MEMO_ROLE_REP);
    // After a reset the same chunk is counted: 150 duplicates of 200 pairs.
    read_memo_reset_for_testing();
    CHECK(run_meth(dups, &c.st).dup_pairs == 150);
    // Non-meth input never takes the --meth rule.
    opt->meth.meth_mode = 0;
    CHECK(read_memo_meth_auto(opt) == 0);
    read_memo_reset_for_testing();
    free(opt);
}

TEST_CASE("auto: a skipped pre-pass reports zero byte-compares"
          * doctest::test_suite("unit/read_memo")) {
    if (read_memo_verify()) {   // VERIFY keeps the full pre-pass on every chunk
        MESSAGE("skipped: BWAMEM3_DEDUP_READS_VERIFY is set, so auto never skips the pre-pass");
        return;
    }
    mem_dedup_reads_configure("auto");
    // 400 distinct pairs plus one copy of pair 0: one duplicate in 401 pairs is
    // below 5 per mille, so the probe compares at least once and schedules a skip.
    auto make = [](PairSet &ps, int distinct) {
        for (int i = 0; i < distinct; ++i) {
            std::string r1 = longread('A', 'C'), r2 = longread('G', 'T');
            for (int b = 0; b < 12; ++b) { r1[40 + b] = "ACGT"[(i >> (2 * (b % 6))) & 3]; r2[40 + b] = "ACGT"[(i >> b) & 3]; }
            ps.add(r1, r2);
        }
    };
    PairSet probe, next;
    make(probe, 400);
    probe.add(probe.bases[0], probe.bases[1]);
    make(next, 32);
    make(next, 32);   // 32 duplicates a full pre-pass would compare against
    OwnedState a, b;
    read_memo_result rp = probe.run(&a.st);
    REQUIRE(rp.dup_pairs == 1);
    REQUIRE(read_memo_last_compares_for_testing() > 0);
    // The skipped chunk groups nothing and compares nothing, so the count of
    // the last pre-pass is 0.
    read_memo_result rn = next.run(&b.st, /*reset=*/false);
    CHECK(rn.pairs == 64);
    CHECK(rn.dup_pairs == 0);
    CHECK(read_memo_last_compares_for_testing() == 0);
    read_memo_reset_for_testing();
}
