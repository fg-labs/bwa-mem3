// test/unit/test_kswv_mixed_qlen.cpp
//
// kswv::getScores8 vs scalar ksw_align2 on MIXED-QUERY-LENGTH batches.
//
// kswvBatchWrapper8 pads each lane's query with the query pad code up to that lane's own
// 16-base quantum, then fills every column from there to the group's widest
// quantum with 0xFF -- the same high-bit sentinel used for reference rows past
// len1. The kernel must therefore zero the DP diagonal term wherever bit 7 is
// set in the reference base OR the query base.
//
// The NEON and AVX-512BW 8-bit kernels had hoisted that test to the reference
// base alone, on the incorrect premise that a query byte never carries bit 7.
// On a group whose queries straddle a quantum boundary the short lanes' 0xFF
// columns were then left unmasked, carried a diagonal forward, and inflated
// that lane's per-row maximum -- surfacing as a phantom second-best score,
// which mem_matesw_batch_post stores as mem_alnreg_t::csub and the SAM writer
// emits as XS.
//
// test_kswv_correctness.cpp already batches mixed query lengths (50-128), so
// layout alone does not reproduce this: it takes content too. gen_random_pair
// makes ref and query independent, so the DP never rises far enough for a
// spurious row to clear minsc. The tandem-repeat generator used here produces
// a high primary score plus many near-threshold secondary maxima, which is what
// turns an unmasked padding column into an observable score2.
//
// A uniform-length batch cannot expose this IN PHASE 0 -- every lane's quantum
// equals the group's, so no 0xFF query column exists. The lengths below
// alternate per lane so that ANY group width (16, 32 or 64) sees both. Note
// this does NOT make a fixed-length library safe: production phase 1 sets
// len2 = qe + 1 per pair (bwamem_pair.cpp:875), so phase-1 groups have ragged
// quanta whatever the input lengths were. Both phases are checked below.
//
// The --meth cases at the bottom cover the HasFreed=true instantiation, which
// pre-fix was hit far harder than the symmetric one and only on NEON: that
// kernel applied the hoisted rowboundary to BOTH instantiations, where
// AVX-512BW gated it and so kept meth correct, and active_frread's old 0xFF
// marker additionally aliased the 0xFF pad so the freed blend fired on every
// padded column. Symmetric pre-fix loses only score2/te2; meth pre-fix loses
// score, qe/te and phase 1's tb/qb as well.
//
// The pair count is deliberately odd, not a multiple of 64: being odd makes it
// coprime to every 8-bit group width (16/32/64) and every 16-bit one (8/16/32),
// so the final group is always partial. Only a partial group reaches the
// kswvBatchWrapper* prologue that synthesizes len1=len2=0 dummy lanes out to
// roundNumPairs -- exactly the writes BatchBuffers sizes its MAX_SIMD_WIDTH8
// tail padding to absorb. A dummy lane also has query_quantum8(0) == 0, which
// pulls the group's jsplit to 0 and forces the per-cell boundary mask across
// every column, rather than the hoisted per-row form a uniform group takes.
//
// getScores16 carries the identical contract (0xFFFF past query_quantum16) and
// is covered too, so the invariant is locked everywhere it can drift rather
// than only in the two kernels that happened to be wrong. It needs match=14:
// that puts min_seed_len*match = 266 >= 250, so default_xtra_flags drops
// KSW_XBYTE and BOTH sides run word mode. Comparing the 16-bit kernel against
// a byte-mode scalar oracle instead would report spurious score2 differences --
// scalar ksw_u8 is striped and takes its row max before the lazy-F fix-up, so
// the two precisions legitimately collect different b[] entries.

#include <random>
#include <set>
#include <vector>

#include "doctest/doctest.h"

#include "ksw_runner.h"
#include "kswr_cmp.h"
#include "scoped_env.h"
#include "kswv_runner.h"  // BWA_TESTS_HAVE_KSWV
#include "meth_scoring.h"
#include "scoring.h"
#include "seqpair_batch.h"
#include "seqpair_gen.h"

#if BWA_TESTS_HAVE_KSWV

#include "bwa.h"            // bwa_fill_scmat
#include "bwamem.h"         // mem_opt_init, mem_opt_fill_meth_mat, MEM_METH_SCORING_*
#include "kswv.h"
#include "simd_dispatch.h"  // make_kswv

namespace {

// Typical mate-rescue reference window (mem_matesw fetches pes.high-ish bp).
constexpr int kRefLen = 460;

// Whether the RUNNING tier has a batched kswv kernel at all. Only AVX2,
// AVX-512BW and NEON do; the sse41/sse42/avx classes are exit() stubs
// (kswv.cpp:3749). These tests reach the kernel through make_kswv, which
// honors BWAMEM3_FORCE_TIER, so a tier sweep down to SSE would otherwise
// take the whole test binary down with it mid-suite rather than skip.
bool batched_kswv_available() {
    bwamem3_simd_init();
    const int tier = bwamem3_simd_tier();
    return tier == BWAMEM3_TIER_AVX2 || tier == BWAMEM3_TIER_AVX512BW ||
           tier == BWAMEM3_TIER_NEON;
}

// Score one batch on the batched kernel and require every forward-pass kswr_t
// field to match the scalar ksw_align2 oracle at the same matrix.
//
// `kernel_mat` is what make_kswv installs: nullptr selects the 9-arg overload
// (symmetric, HasFreed=false); a bisulfite mat25 selects the mat-aware overload
// and, with it, the HasFreed=true kernel instantiation. `mat` is the matrix the
// scalar oracle uses and MUST be the same one, or the comparison is meaningless.
//
// Uses make_kswv() rather than the framework's run_kswv_batch(): make_kswv
// installs `kernel_mat` (run_kswv_batch has no matrix argument), dispatches on
// the RUNTIME tier and honors BWAMEM3_FORCE_TIER, so this test reaches the
// AVX-512BW kernel -- one of the two that regressed -- on a capable host, and
// can be swept across tiers.
// Both phases run: phase 0 for score/score2/te/qe/te2, then phase 1 for tb/qb.
// test_kswv_correctness.cpp also drives both, but only through run_kswv_batch's
// symmetric-matrix, independent-ref-and-query configuration,
// which is why neither phase's exposure to the padding contract showed up there.
void compare_batch(uint64_t seed, const std::vector<bwa_tests::TestPair> &pairs,
                   const bwa_tests::ScoringMatrix &mat, const int8_t *kernel_mat,
                   bool use16, int max_qlen) {
    const int xtra = bwa_tests::default_xtra_flags(static_cast<int>(mat[0]));

    std::vector<kswr_t> scalar_aln;
    scalar_aln.reserve(pairs.size());
    for (const auto &p : pairs) {
        scalar_aln.push_back(bwa_tests::run_scalar_ksw(p, mat));
    }

    bwa_tests::BatchBuffers bb(pairs, xtra);
    auto pwsw = kernel_mat
        ? make_kswv(bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                    bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                    mat[0], mat[1], 1, kRefLen, max_qlen, kernel_mat)
        : make_kswv(bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                    bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                    mat[0], mat[1], 1, kRefLen, max_qlen);
    REQUIRE(pwsw->needsScalar() == false);
    if (use16) {
        pwsw->getScores16(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), bb.n(), 1, 0);
    } else {
        pwsw->getScores8(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), bb.n(), 1, 0);
    }

    // Per-pair CHECKs only on mismatch: at 129 pairs x 5 fields the passing
    // assertions would otherwise bury the signal (matching the convention in
    // test_kswv_correctness.cpp).
    for (int i = 0; i < bb.n(); i++) {
        const kswr_t &want = scalar_aln[i];
        const kswr_t &got  = bb.aln()[bb.pairs()[i].regid];
        CAPTURE(seed);
        CAPTURE(i);
        CAPTURE(use16);
        CAPTURE(bb.pairs()[i].len2);
        if (!bwa_tests::kswr_score_eq(want, got))  CHECK(want.score  == got.score);
        if (!bwa_tests::kswr_score2_eq(want, got)) CHECK(want.score2 == got.score2);
        if (want.te != got.te)                     CHECK(want.te  == got.te);
        if (want.qe != got.qe)                     CHECK(want.qe  == got.qe);
        if (want.te2 != got.te2)                   CHECK(want.te2 == got.te2);
    }

    // Phase 1 (tb/qb recovery) has its own exposure to the padding contract,
    // and a worse-behaved one: production sets len2 = qe + 1 per pair
    // (bwamem_pair.cpp:875), so a phase-1 group's quanta are ragged even when
    // every input read was the same length. A uniform-length library is
    // therefore NOT immune -- phase 0 may be uniform while phase 1 never is.
    //
    // The failure mode differs too. kswv.cpp:887 only writes tb/qb when the
    // phase-1 score reproduces the phase-0 score exactly; a padding-inflated
    // score fails that equality, tb/qb keep the -1 the caller pre-seeded
    // (bwamem_pair.cpp:942), and the `aln.qb >= 0` guard at bwamem_pair.cpp:281
    // then discards the rescue outright. So here the symptom is a SILENTLY
    // DROPPED mate rescue, not a mis-scored one.
    // Guard against a vacuous phase-1 leg: prepare_phase1 keeps only pairs that
    // clear the KSW_XSTART/KSW_XSUBO gate, and a batch that cleared none would
    // run the loop below zero times and still report green.
    const int survivors = bb.prepare_phase1();
    REQUIRE(survivors > 0);
    // survivors > 0 alone is vacuous for the ragged-quantum contract: if every
    // survivor shares one query length, the short/long lanes never coexist in a
    // phase-1 group and the padding-column exposure this test exists to cover is
    // untested. Require each distinct input query length to have cleared the
    // KSW_XSTART/KSW_XSUBO gate so both lengths reach the tb/qb checks below.
    std::set<size_t> requested_qlens;
    for (const auto &p : pairs) requested_qlens.insert(p.qry.size());
    std::set<size_t> survivor_qlens;
    for (int i = 0; i < survivors; i++) {
        survivor_qlens.insert(pairs[bb.pairs()[i].regid].qry.size());
    }
    for (const size_t qlen : requested_qlens) {
        CAPTURE(qlen);
        REQUIRE(survivor_qlens.count(qlen) > 0);
    }
    if (use16) {
        pwsw->getScores16(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), survivors, 1, 1);
    } else {
        pwsw->getScores8(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), survivors, 1, 1);
    }
    for (int i = 0; i < survivors; i++) {
        const int regid = bb.pairs()[i].regid;
        const kswr_t &want = scalar_aln[regid];
        const kswr_t &got  = bb.aln()[regid];
        CAPTURE(seed);
        CAPTURE(regid);
        CAPTURE(use16);
        CAPTURE(bb.pairs()[i].len2);
        if (want.tb != got.tb) CHECK(want.tb == got.tb);
        if (want.qb != got.qb) CHECK(want.qb == got.qb);
    }
}

// Alternating-length tandem-repeat batch: the layout that puts a 0xFF query
// column on the short lanes and the content that makes it observable.
std::vector<bwa_tests::TestPair> mixed_len_batch(std::mt19937 &rng, int n_pairs,
                                                 int len_a, int len_b) {
    std::vector<bwa_tests::TestPair> pairs;
    pairs.reserve(n_pairs);
    for (int i = 0; i < n_pairs; i++) {
        pairs.push_back(bwa_tests::gen_tandem_repeat_pair(
            rng, (i % 2 == 0) ? len_a : len_b, kRefLen));
    }
    return pairs;
}

void check_batch_matches_scalar(uint64_t seed, int n_pairs, int len_a, int len_b,
                                bool use16 = false) {
    // match=1 keeps KSW_XBYTE set (byte mode, both sides); match=14 drops it
    // (word mode, both sides). See the header note.
    const bwa_tests::ScoringMatrix mat =
        use16 ? bwa_tests::build_scoring_matrix(14, 8, 1)
              : bwa_tests::default_scoring_matrix();
    if (!batched_kswv_available()) {
        MESSAGE("tier has no batched kswv kernel; skipping");
        return;
    }
    std::mt19937 rng(static_cast<unsigned>(seed));
    const auto pairs = mixed_len_batch(rng, n_pairs, len_a, len_b);
    compare_batch(seed, pairs, mat, /*kernel_mat=*/nullptr, use16,
                  len_a > len_b ? len_a : len_b);
}

// ---------------------------------------------------------------------------
// Bisulfite (--meth) variants: the HasFreed=true kernel instantiations.
// ---------------------------------------------------------------------------

// The production OT/OB matrix for `scoring` (bwa_tests::meth_scoring_matrix: the
// same two calls the CLI makes, bwa_fill_scmat then mem_opt_fill_meth_mat).
bwa_tests::ScoringMatrix meth_matrix(int scoring, bool ot, int match, int mismatch) {
    return bwa_tests::meth_scoring_matrix(scoring, ot, match, mismatch);
}

// Apply the read-side conversion the matrix frees, so the freed cell actually
// fires: OT frees mat[ref C][read T], OB frees mat[ref G][read A]. Converting
// most (not all) sites mimics a real bisulfite library and leaves both freed
// and unfreed cells in the DP -- converting none would leave HasFreed nominally
// on but never exercised, and converting all would erase the base from the read.
void convert_query_bisulfite(std::mt19937 &rng, bwa_tests::TestPair &p, bool ot) {
    std::uniform_int_distribution<int> pct(0, 99);
    const uint8_t from = ot ? 1 : 2;   // nt4: C=1 (OT), G=2 (OB)
    const uint8_t to   = ot ? 3 : 0;   //      T=3      , A=0
    for (auto &b : p.qry) {
        if (b == from && pct(rng) < 80) b = to;
    }
}

// Returns false (and reports) when the running tier has no freed-cell kernel --
// sse41/sse42/avx report needsScalar() for any freed matrix, and production
// gates the batched meth path off the same property
// (bwamem_pair.cpp: meth_freed_cell_tier_supported).
bool freed_kernel_available(const bwa_tests::ScoringMatrix &mat) {
    auto probe = make_kswv(bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                           bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                           mat[0], mat[1], 1, kRefLen, 256, mat.data());
    return !probe->needsScalar();
}

void check_meth_batch_matches_scalar(uint64_t seed, int n_pairs, int len_a, int len_b,
                                     int scoring, bool ot, bool use16 = false) {
    // Same byte-vs-word split as the symmetric case: match=14 puts
    // min_seed_len*match over 250 so default_xtra_flags drops KSW_XBYTE and
    // both sides run word mode.
    const bwa_tests::ScoringMatrix mat =
        use16 ? meth_matrix(scoring, ot, 14, 8) : meth_matrix(scoring, ot, 1, 4);
    // Guard against a vacuous meth leg. If mem_opt_fill_meth_mat ever stopped
    // freeing the conversion cell, the matrix would be symmetric, the mat-aware
    // make_kswv would select HasFreed=false, and every case below would quietly
    // re-run the non-meth path while still reporting green. mat[0*5+1] (ref A x
    // read C) is a real mismatch under both OT and OB, so the freed conversion
    // cell must differ from it in all three scoring modes (+a, or 0 for NEUTRAL).
    const int conv_idx = ot ? (1 * 5 + 3)   // OT: ref C x read T
                            : (2 * 5 + 0);  // OB: ref G x read A
    REQUIRE(mat[conv_idx] != mat[0 * 5 + 1]);

    if (!batched_kswv_available()) {
        MESSAGE("tier has no batched kswv kernel; skipping");
        return;
    }
    if (!freed_kernel_available(mat)) {
        MESSAGE("tier has no freed-cell kswv kernel (needsScalar); skipping");
        return;
    }

    std::mt19937 rng(static_cast<unsigned>(seed));
    auto pairs = mixed_len_batch(rng, n_pairs, len_a, len_b);
    for (auto &p : pairs) convert_query_bisulfite(rng, p, ot);

    compare_batch(seed, pairs, mat, mat.data(), use16,
                  len_a > len_b ? len_a : len_b);
}

using bwa_tests::ScopedEnv;   // scoped_env.h

// Run one freed-cell (mat-aware, HasFreed) batch through make_kswv and return
// one kswr_t per input pair, in input order. Mirrors compare_batch's kernel
// plumbing but keeps the results for an A/B toggle comparison instead of
// checking against scalar.
std::vector<kswr_t> run_freed_config(const std::vector<bwa_tests::TestPair> &pairs,
                                     const bwa_tests::ScoringMatrix &mat,
                                     bool use16, int max_qlen) {
    const int xtra = bwa_tests::default_xtra_flags(static_cast<int>(mat[0]));
    bwa_tests::BatchBuffers bb(pairs, xtra);
    auto pwsw = make_kswv(bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                          bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                          mat[0], mat[1], 1, kRefLen, max_qlen, mat.data());
    REQUIRE(pwsw->needsScalar() == false);
    // Drive BOTH phases, exactly as compare_batch does. Phase 0 writes
    // score/score2/te/qe/te2 for every pair; phase 1 recovers tb/qb, but only
    // for the survivors that clear the KSW_XSTART/KSW_XSUBO gate. Skipping phase
    // 1 leaves tb/qb at their g_defr pre-seed (-1) in every config, so the
    // caller's all-field parity check compares -1 == -1 and can never observe a
    // ROWPAIR/LAZYQE regression in the phase-1 recovery -- the very path this
    // helper exists to A/B.
    if (use16) pwsw->getScores16(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), bb.n(), 1, 0);
    else       pwsw->getScores8 (bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), bb.n(), 1, 0);
    const int survivors = bb.prepare_phase1();
    REQUIRE(survivors > 0);   // else the phase-1 tb/qb comparison would be vacuous
    // survivors > 0 alone is vacuous for the ragged-quantum contract: if every
    // survivor shares one query length, the short/long lanes never coexist in a
    // phase-1 group and the padding-column exposure this A/B helper exists to
    // cover goes untested. Require each distinct input query length to have
    // cleared the KSW_XSTART/KSW_XSUBO gate so both lengths reach the phase-1
    // recovery below (mirrors compare_batch's survivor-length guard).
    {
        std::set<size_t> requested_qlens;
        for (const auto &p : pairs) requested_qlens.insert(p.qry.size());
        std::set<size_t> survivor_qlens;
        for (int i = 0; i < survivors; i++) {
            survivor_qlens.insert(pairs[bb.pairs()[i].regid].qry.size());
        }
        for (const size_t qlen : requested_qlens) {
            CAPTURE(qlen);
            REQUIRE(survivor_qlens.count(qlen) > 0);
        }
    }
    if (use16) pwsw->getScores16(bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), survivors, 1, 1);
    else       pwsw->getScores8 (bb.pairs(), bb.ref_buf(), bb.qer_buf(), bb.aln(), survivors, 1, 1);
    // aln() is indexed by each pair's retained regid, which BatchBuffers assigns
    // equal to the original input index; prepare_phase1 compacts pairs() but
    // leaves aln() indexed by regid, so read the full records back in input order
    // directly -- do NOT index through the now-compacted pairs() array.
    std::vector<kswr_t> out;
    out.reserve(bb.n());
    for (int i = 0; i < bb.n(); i++) out.push_back(bb.aln()[i]);
    return out;
}

} // namespace

// The regression itself. 143 -> quantum 144 and 151 -> quantum 160, so the
// short lanes carry 16 padded query columns; 75 -> quantum 80 widens that to 80.
TEST_CASE("kswv::getScores8 matches scalar on mixed-query-length batches"
          * doctest::test_suite("unit/kswv")) {
    for (uint64_t seed = 1; seed <= 32; ++seed) {
        check_batch_matches_scalar(seed, 129, 143, 151);   // adjacent quanta
        check_batch_matches_scalar(seed, 129, 75, 151);    // wide spread
    }
}

// Same contract on the 16-bit kernels. These were never wrong, so this does not
// fail on origin/main -- it exists so the hoist cannot be introduced there
// later. 143/151 straddle a multiple of 8 as well as of 16.
TEST_CASE("kswv::getScores16 matches scalar on mixed-query-length batches"
          * doctest::test_suite("unit/kswv")) {
    for (uint64_t seed = 1; seed <= 32; ++seed) {
        check_batch_matches_scalar(seed, 129, 143, 151, /*use16=*/true);
        check_batch_matches_scalar(seed, 129, 75, 151, /*use16=*/true);
    }
}

// Control: uniform lengths leave no 0xFF query column on any lane whose result
// is compared, so this passed even before the fix -- the tail group's dummy
// lanes are padded to 0xFF from column 0, but their outputs are never read and
// lanes do not interact. It guards the common production path against a
// regression in the other direction.
TEST_CASE("kswv matches scalar on uniform-query-length batches"
          * doctest::test_suite("unit/kswv")) {
    for (uint64_t seed = 101; seed <= 104; ++seed) {
        check_batch_matches_scalar(seed, 129, 151, 151);
        check_batch_matches_scalar(seed, 129, 151, 151, /*use16=*/true);
    }
}

// The tightened u8 mate-rescue admission bound (matesw_use_u8) routes 250 bp
// mates (match=1: 250 + shift 4 == 254) to the u8 kernel, which the historical
// `l_ms*a < 250` bound sent to the 2x-slower 16-bit tier. That is only sound if
// the u8 kernel is byte-identical to the exact alignment at those lengths, and
// if the kernel's saturation guard bounds on the REAL max query length rather
// than the padded quantum8. This case runs getScores8 across the 240..250
// region and compares every field against the scalar oracle:
//   - 241..249: query_quantum8 rounds these up to 256, so origin/main's
//     ncol-based assert (256*1 + 4 = 260 >= 256) ABORTS the process on these
//     perfectly safe mates. Running them clean here is the B1 regression gate.
//   - 250: the newly-admitted length. Byte-identity vs the oracle is the proof
//     that flipping its tier does not change output.
// 251 is deliberately absent: 251 + 4 = 255 genuinely saturates the u8 DP, the
// admission bound rejects it, and the guard would (correctly) fire if it ran.
TEST_CASE("kswv::getScores8 u8 tier is byte-identical across the 240-250 admission boundary"
          * doctest::test_suite("unit/kswv")) {
    // A minimal representative boundary set, sized to stay within the ~100 ms
    // unit-test budget. All four lengths that matter are covered -- 240 (the
    // control just below the quantum step, rounds to 240), 241 and 249 (the ends
    // of the 241..249 range that round up to 256 and tripped origin/main's abort),
    // and 250 (the newly-admitted length) -- each with two seeds where the padded
    // content interaction is subtle. The uniform SUBCASE anchors the 240 control
    // and the 250 admission; the ragged SUBCASE carries 241 and 249 in groups
    // whose quantum8 still rounds to 256, so it exercises the same abort gate.
    // The exhaustive seed/length sweep lives in the standalone kernel
    // byte-identity harness, not in this unit test.
    SUBCASE("uniform query lengths at the boundary") {
        for (uint64_t seed = 1; seed <= 2; ++seed)
            for (int len : {240, 250})
                check_batch_matches_scalar(seed, 129, len, len);   // uniform at the boundary
    }
    SUBCASE("ragged query lengths straddling a quantum") {
        for (uint64_t seed = 1; seed <= 2; ++seed) {
            check_batch_matches_scalar(seed, 129, 241, 250);       // 241 rounds to 256
            check_batch_matches_scalar(seed, 129, 249, 250);       // 249 rounds to 256
        }
    }
}

// The same contract under --meth, i.e. the HasFreed=true instantiation. This is
// the production bisulfite mate-rescue path (bwamem_pair.cpp:963, default ON via
// BWAMEM3_METH_BATCHED_RESCUE), and pre-fix it was worse off than the symmetric
// one on NEON: that kernel applied the hoisted rowboundary to BOTH
// instantiations, while AVX-512BW gated it (`cmp = HasFreed ? per-cell :
// rowboundary512`) and so kept meth correct. On NEON the two defects compounded
// -- active_frread's old 0xFF sentinel aliased the 0xFF query pad, so the freed
// blend fired on every padded column AND the hoisted mask failed to zero it.
// That is what FREED_INACTIVE8 and the restored per-cell test jointly fix, and
// nothing in-repo covered it: every other asymmetric-matrix test targets
// BandedPairWiseSW, not kswv.
//
// All three --meth-scoring modes, both strands: GENOMIC and NEUTRAL free one
// cell (to +a and to 0 respectively), COLLAPSED frees the mirror pair too, and
// the kernel folds all of them into one per-row active_frread target -- so each
// mode is a different fr_val/fr_ref2 configuration through the same blend.
TEST_CASE("kswv::getScores8 matches scalar on mixed-length --meth batches"
          * doctest::test_suite("unit/kswv")) {
    const int modes[] = {MEM_METH_SCORING_GENOMIC, MEM_METH_SCORING_NEUTRAL,
                         MEM_METH_SCORING_COLLAPSED};
    for (int scoring : modes) {
        for (bool ot : {true, false}) {
            for (uint64_t seed = 1; seed <= 8; ++seed) {
                check_meth_batch_matches_scalar(seed, 129, 143, 151, scoring, ot);
                check_meth_batch_matches_scalar(seed, 129, 75, 151, scoring, ot);
            }
        }
    }
}

// The NEON and AVX2 u8 kernels score every --meth 5-code matrix through the
// additive code (kswv_freed_add_code: one add and one lookup per cell, no
// freed-cell blend) unless BWA3_RESCUE_ADDC=0, so the --meth cases above run that
// body there; the AVX-512BW u8 kernel does where BWA3_RESCUE_ADDC512 says so (the
// cases below run each switch both ways). A freed cell no --meth mode makes (ref T x read C) has no
// additive code; it keeps the blend, and must still match scalar.
TEST_CASE("kswv: --meth matrices take the additive-code u8 body; others keep the blend"
          * doctest::test_suite("unit/kswv")) {
    if (!batched_kswv_available()) {
        MESSAGE("no batched kswv kernel on this tier; skipping");
        return;
    }
    auto add_code = [](const bwa_tests::ScoringMatrix &mat) {
        auto k = make_kswv(bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                           bwa_tests::DEFAULT_GAP_OPEN, bwa_tests::DEFAULT_GAP_EXTEND,
                           mat[0], mat[1], 1, kRefLen, 256, mat.data());
        // Through the interface: on x86 make_kswv returns a per-tier class (kswv_avx2, ...)
        // or, at the AVX-512BW tier, a KswvSmallNarrow, none of which is this TU's kswv.
        REQUIRE(k != nullptr);
        REQUIRE_FALSE(k->needsScalar());
        return k->freedAddCode();
    };
    const int modes[] = {MEM_METH_SCORING_GENOMIC, MEM_METH_SCORING_NEUTRAL,
                         MEM_METH_SCORING_COLLAPSED};
    for (int scoring : modes)
        for (bool ot : {true, false})
            for (int a : {1, 2}) {
                CAPTURE(scoring); CAPTURE(ot); CAPTURE(a);
                CHECK(add_code(meth_matrix(scoring, ot, a, 4 * a)));
            }

    bwa_tests::ScoringMatrix mat = bwa_tests::default_scoring_matrix();
    mat[3 * 5 + 1] = mat[0];             // free ref T x read C to a match
    CHECK_FALSE(add_code(mat));
    for (uint64_t seed = 1; seed <= 4; ++seed) {
        std::mt19937 rng(static_cast<unsigned>(seed));
        auto pairs = mixed_len_batch(rng, 129, 143, 151);
        compare_batch(seed, pairs, mat, mat.data(), false, 151);
    }
}

// BWA3_RESCUE_ADDC=0 sends a --meth matrix through the xor lookup and the
// freed-cell blend in the NEON and AVX2 u8 kernels (the identity scripts'
// reference leg runs that body), so run both bodies on every tier with a batched
// kernel; at the AVX-512BW tier the switch reaches the small calls the AVX2
// kernel takes (KswvSmallNarrow), and BWA3_RESCUE_ADDC512 is set with it so both
// kernels run each body. Its batches carry N in the reference and the read
// (3 % of bases), which reach the code's reference-N row and read-N slots that
// N-free batches never touch, at match 1 and 2 (at 2 on mates of at most 100 bp,
// whose best score stays in u8 range, as production's u8 gate requires). The
// additive code is checked against scalar (every field, both phases,
// compare_batch); the blend must then return the same records field for field.
TEST_CASE("kswv --meth u8: BWA3_RESCUE_ADDC off and on match scalar, with N and at -A 2"
          * doctest::test_suite("unit/kswv")) {
    if (!batched_kswv_available()) {
        MESSAGE("no batched kswv kernel on this tier; skipping");
        return;
    }
    // ADDC reaches the NEON and AVX2 u8 kernels, ADDC512 the AVX-512BW one, so the
    // two settings run both bodies of every kernel a tier has.
    const std::pair<const char *, const char *> settings[] = {{"1", "1"}, {"0", "0"}};
    struct Shape { int n, len_a, len_b, a, n_pct; };
    // N-bearing batches only: a pair's other bases still run every non-N slot, and
    // the N-free mixed-length --meth cases above already run the default body.
    // The 7-pair batch is a small call (KswvSmallNarrow at the AVX-512BW tier).
    const Shape shapes[] = {{129, 143, 151, 1, 3}, {7, 75, 151, 1, 3}, {129, 60, 100, 2, 3}};
    const int modes[] = {MEM_METH_SCORING_GENOMIC, MEM_METH_SCORING_NEUTRAL,
                         MEM_METH_SCORING_COLLAPSED};
    const uint64_t seed = 1;
    int n_batches = 0, n_pairs_with_n = 0;
    for (int scoring : modes)
        for (bool ot : {true, false})
            for (const Shape &sh : shapes) {
                const bwa_tests::ScoringMatrix mat = meth_matrix(scoring, ot, sh.a, 4 * sh.a);
                if (!freed_kernel_available(mat)) {
                    MESSAGE("tier has no freed-cell kswv kernel (needsScalar); skipping");
                    return;
                }
                std::mt19937 rng(static_cast<unsigned>(seed * 131 + sh.len_a));
                auto pairs = mixed_len_batch(rng, sh.n, sh.len_a, sh.len_b);
                std::uniform_int_distribution<int> pct(0, 99);
                for (auto &p : pairs) {
                    convert_query_bisulfite(rng, p, ot);
                    bool any = false;
                    for (auto &b : p.qry) if (pct(rng) < sh.n_pct) { b = 4; any = true; }
                    for (auto &b : p.ref) if (pct(rng) < sh.n_pct) { b = 4; any = true; }
                    n_pairs_with_n += any;
                }
                CAPTURE(scoring); CAPTURE(ot); CAPTURE(sh.n); CAPTURE(sh.len_a); CAPTURE(sh.a);
                const int max_qlen = sh.len_a > sh.len_b ? sh.len_a : sh.len_b;
                std::vector<kswr_t> first;
                for (const auto &st : settings) {
                    ScopedEnv ac("BWA3_RESCUE_ADDC", st.first);
                    ScopedEnv ac5("BWA3_RESCUE_ADDC512", st.second);
                    CAPTURE(st.first);
                    if (first.empty()) {
                        compare_batch(seed, pairs, mat, mat.data(), false, max_qlen);
                        first = run_freed_config(pairs, mat, false, max_qlen);
                        continue;
                    }
                    const std::vector<kswr_t> got = run_freed_config(pairs, mat, false, max_qlen);
                    REQUIRE(got.size() == first.size());
                    for (size_t i = 0; i < got.size(); i++) {
                        if (bwa_tests::kswr_all_fields_eq(first[i], got[i])) continue;
                        CAPTURE(i);
                        CHECK(bwa_tests::kswr_all_fields_eq(first[i], got[i]));
                    }
                }
                ++n_batches;
            }
    // The N batches must actually carry N (else the N slots would go unexercised).
    CHECK(n_pairs_with_n > 0);
    MESSAGE("BWA3_RESCUE_ADDC / ADDC512 at 1 and at 0 x " << n_batches
            << " batches; pairs with N: " << n_pairs_with_n);
}

// The AVX-512BW u8 kernel takes the additive code only where BWA3_RESCUE_ADDC512
// says so, by default on AMD Zen 4 and Zen 5 only, so the --meth cases above run one of its two
// bodies, depending on the host. Run both against scalar on any AVX-512BW host.
TEST_CASE("kswv --meth u8 at AVX-512BW: BWA3_RESCUE_ADDC512 off and on match scalar"
          * doctest::test_suite("unit/kswv")) {
    bwamem3_simd_init();
    if (bwamem3_simd_tier() != BWAMEM3_TIER_AVX512BW) {
        MESSAGE("skipped: BWA3_RESCUE_ADDC512 reaches the AVX-512BW u8 kernel only");
        return;
    }
    const int modes[] = {MEM_METH_SCORING_GENOMIC, MEM_METH_SCORING_NEUTRAL,
                         MEM_METH_SCORING_COLLAPSED};
    for (const char *addc : {"0", "1"}) {
        ScopedEnv ac("BWA3_RESCUE_ADDC512", addc);
        for (int scoring : modes)
            for (bool ot : {true, false})
                for (uint64_t seed = 1; seed <= 4; ++seed) {
                    CAPTURE(addc);
                    check_meth_batch_matches_scalar(seed, 129, 143, 151, scoring, ot);
                    check_meth_batch_matches_scalar(seed, 129, 75, 151, scoring, ot);
                }
    }
}

// 16-bit counterpart. Never wrong here either -- the u16 sentinel 0x7FFF never
// aliased the 0xFFFF pad and all three 16-bit kernels kept the per-cell test --
// so this locks the invariant rather than reproducing a failure.
TEST_CASE("kswv::getScores16 matches scalar on mixed-length --meth batches"
          * doctest::test_suite("unit/kswv")) {
    const int modes[] = {MEM_METH_SCORING_GENOMIC, MEM_METH_SCORING_NEUTRAL,
                         MEM_METH_SCORING_COLLAPSED};
    for (int scoring : modes) {
        for (bool ot : {true, false}) {
            for (uint64_t seed = 1; seed <= 8; ++seed) {
                check_meth_batch_matches_scalar(seed, 129, 143, 151, scoring, ot,
                                                /*use16=*/true);
                check_meth_batch_matches_scalar(seed, 129, 75, 151, scoring, ot,
                                                /*use16=*/true);
            }
        }
    }
}

// The freed-cell (--meth, HasFreed=true) instantiation carries the same two-row
// sweep and lazy query-end recovery as the symmetric kernel, but no toggle-
// parity case exercised it: run_kswv_batch (test_kswv_correctness.cpp) builds
// only a symmetric matrix, so the ROWPAIR/LAZYQE A/B there never reaches
// HasFreed. Drive a bisulfite-converted batch through the freed kernel in each
// of the three configurations -- one-row, two-row inline, two-row lazy -- and
// require strict all-field equality. 143 -> quantum 144 and 151 -> quantum 160
// give ragged, odd partial blocks, so the two-row sweep's odd-tail branch fires.
// The u8 legs run both FScan bodies, signed (BWA3_RESCUE_USQADD on) and biased
// (off). On AVX-512BW only the u8 FScan body sweeps two rows and LAZYQE is
// NEON-only, so there the case runs the u8 legs as one-row vs two-row.
TEST_CASE("kswv --meth freed cell: ROWPAIR/LAZYQE configurations agree"
          * doctest::test_suite("unit/kswv")) {
    auto run_meth_toggle_parity = [](int scoring, bool ot, bool use16) {
        bwamem3_simd_init();
        const int tier = bwamem3_simd_tier();
        const bool neon = tier == BWAMEM3_TIER_NEON;
        if (!neon && (tier != BWAMEM3_TIER_AVX512BW || use16)) {
            MESSAGE("skipped: ROWPAIR reaches the NEON kswv bodies and the AVX-512BW "
                    "u8 FScan body only");
            return;
        }
        const bwa_tests::ScoringMatrix mat =
            use16 ? meth_matrix(scoring, ot, 14, 8) : meth_matrix(scoring, ot, 1, 4);
        // Guard against a vacuous meth leg: the matrix must actually free a cell,
        // else make_kswv would pick HasFreed=false and re-run the symmetric path.
        const int conv_idx = ot ? (1 * 5 + 3) : (2 * 5 + 0);
        REQUIRE(mat[conv_idx] != mat[0 * 5 + 1]);
        if (!batched_kswv_available() || !freed_kernel_available(mat)) {
            MESSAGE("tier has no freed-cell kswv kernel; skipping a leg");
            return;
        }
        std::mt19937 rng(97531u + static_cast<unsigned>(scoring) * 7
                         + (ot ? 1u : 0u) + (use16 ? 100u : 0u));
        auto pairs = mixed_len_batch(rng, 129, 143, 151);
        for (auto &p : pairs) convert_query_bisulfite(rng, p, ot);
        const int max_qlen = 151;

        // Count the pairs where `other` differs from `one_row` on any field.
        auto drift_vs = [&](const std::vector<kswr_t> &one_row,
                            const std::vector<kswr_t> &other, const char *usq,
                            const char *what) {
            REQUIRE(one_row.size() == other.size());
            int drift = 0;
            for (size_t i = 0; i < one_row.size(); i++) {
                if (!bwa_tests::kswr_all_fields_eq(one_row[i], other[i])) {
                    ++drift;
                    CAPTURE(i); CAPTURE(scoring); CAPTURE(ot); CAPTURE(use16);
                    CAPTURE(std::string(usq)); CAPTURE(std::string(what));
                    CHECK(bwa_tests::kswr_all_fields_eq(one_row[i], other[i]));
                }
            }
            MESSAGE("meth freed toggle scoring=" << scoring << " ot=" << ot << " use16="
                    << use16 << " usqadd=" << std::string(usq) << ": " << std::string(what) << " drift=" << drift
                    << " over " << one_row.size() << " pairs");
            return drift;
        };

        // BWA3_RESCUE_USQADD=0 runs the biased u8 FScan body, which has its own
        // freed-cell pair (the freed value biased by +shift); u16 has no such
        // switch, so it runs the default only.
        for (const char *usq : use16 ? std::vector<const char *>{"1"}
                                     : std::vector<const char *>{"1", "0"}) {
            ScopedEnv uq("BWA3_RESCUE_USQADD", usq);
            std::vector<kswr_t> one_row, pair_inline, pair_lazy;
            {
                ScopedEnv rp("BWA3_RESCUE_ROWPAIR", "0");
                ScopedEnv lq("BWA3_RESCUE_LAZYQE", "1");
                // Anchor the one-row leg to the scalar oracle so this case is not a
                // pure self-consistency check: config parity alone cannot detect a
                // defect shared by every configuration. compare_batch drives the
                // freed kernel through both phases and compares every field
                // (score/score2/te/qe/te2/tb/qb) against the scalar reference; the
                // kswr_all_fields_eq parity checks below then pin the other configs
                // to this independently-verified one.
                compare_batch(0, pairs, mat, mat.data(), use16, max_qlen);
                one_row = run_freed_config(pairs, mat, use16, max_qlen);
            }
            {
                ScopedEnv rp("BWA3_RESCUE_ROWPAIR", "1");
                if (neon) {   // LAZYQE reaches only the NEON two-row sweep
                    ScopedEnv lq("BWA3_RESCUE_LAZYQE", "0");
                    pair_inline = run_freed_config(pairs, mat, use16, max_qlen);
                }
                {
                    ScopedEnv lq("BWA3_RESCUE_LAZYQE", "1");
                    pair_lazy = run_freed_config(pairs, mat, use16, max_qlen);
                }
            }
            if (neon) CHECK(drift_vs(one_row, pair_inline, usq, "two-row inline") == 0);
            CHECK(drift_vs(one_row, pair_lazy, usq, "two-row lazy") == 0);
        }
    };

    // One SUBCASE per (scoring, strand, width) variant so a REQUIRE tripping in
    // one configuration does not abort the remaining eleven -- matching the flat-
    // SUBCASE convention used elsewhere in the kswv suite
    // (test_kswv_correctness.cpp).
    SUBCASE("GENOMIC OT u8")    { run_meth_toggle_parity(MEM_METH_SCORING_GENOMIC,   true,  false); }
    SUBCASE("GENOMIC OT u16")   { run_meth_toggle_parity(MEM_METH_SCORING_GENOMIC,   true,  true);  }
    SUBCASE("GENOMIC OB u8")    { run_meth_toggle_parity(MEM_METH_SCORING_GENOMIC,   false, false); }
    SUBCASE("GENOMIC OB u16")   { run_meth_toggle_parity(MEM_METH_SCORING_GENOMIC,   false, true);  }
    SUBCASE("NEUTRAL OT u8")    { run_meth_toggle_parity(MEM_METH_SCORING_NEUTRAL,   true,  false); }
    SUBCASE("NEUTRAL OT u16")   { run_meth_toggle_parity(MEM_METH_SCORING_NEUTRAL,   true,  true);  }
    SUBCASE("NEUTRAL OB u8")    { run_meth_toggle_parity(MEM_METH_SCORING_NEUTRAL,   false, false); }
    SUBCASE("NEUTRAL OB u16")   { run_meth_toggle_parity(MEM_METH_SCORING_NEUTRAL,   false, true);  }
    SUBCASE("COLLAPSED OT u8")  { run_meth_toggle_parity(MEM_METH_SCORING_COLLAPSED, true,  false); }
    SUBCASE("COLLAPSED OT u16") { run_meth_toggle_parity(MEM_METH_SCORING_COLLAPSED, true,  true);  }
    SUBCASE("COLLAPSED OB u8")  { run_meth_toggle_parity(MEM_METH_SCORING_COLLAPSED, false, false); }
    SUBCASE("COLLAPSED OB u16") { run_meth_toggle_parity(MEM_METH_SCORING_COLLAPSED, false, true);  }
}


// BWA3_RESCUE_FSCAN under --meth. The G-based cell ships in every HasFreed=true
// body too -- the freed-cell blend only rewrites m11, and both FSCAN arguments
// hold for any m11 -- but the FSCAN cases in test_kswv_correctness.cpp build
// symmetric matrices only, and the case above never sets the flag. Drive a
// bisulfite-converted batch through the freed kernel with FSCAN off and on in
// every configuration the flag reaches and require strict all-field equality;
// the FSCAN arm of the production configuration also goes through
// compare_batch against the scalar oracle. Ragged query lengths (75 / 151) and
// ragged reference lengths (200-460) put pad columns and pad rows in the
// groups, the two places the FSCAN cell's boundary handling differs.
TEST_CASE("kswv --meth freed cell: BWA3_RESCUE_FSCAN off == on, and FSCAN matches scalar"
          * doctest::test_suite("unit/kswv")) {
    auto run_meth_fscan_parity = [](int scoring, bool ot, bool use16) {
        const bwa_tests::ScoringMatrix mat =
            use16 ? meth_matrix(scoring, ot, 14, 8) : meth_matrix(scoring, ot, 1, 4);
        // Guard against a vacuous meth leg (see the case above).
        const int conv_idx = ot ? (1 * 5 + 3) : (2 * 5 + 0);
        REQUIRE(mat[conv_idx] != mat[0 * 5 + 1]);
        if (!batched_kswv_available() || !freed_kernel_available(mat)) {
            MESSAGE("tier has no freed-cell kswv kernel; skipping a leg");
            return;
        }
        std::mt19937 rng(86420u + static_cast<unsigned>(scoring) * 7
                         + (ot ? 1u : 0u) + (use16 ? 100u : 0u));
        std::uniform_int_distribution<int> rlen_d(200, kRefLen);
        std::vector<bwa_tests::TestPair> pairs;
        for (int i = 0; i < 49; i++) {
            pairs.push_back(bwa_tests::gen_tandem_repeat_pair(rng, (i % 2 == 0) ? 75 : 151,
                                                              rlen_d(rng)));
            convert_query_bisulfite(rng, pairs.back(), ot);
        }
        const int max_qlen = 151;

        // x86_u8: the config differs from the default only on the AVX2 and
        // AVX-512BW u8 bodies, so elsewhere it would re-run the same kernel.
        struct Config { const char *name, *rowpair, *lazyqe; bool oracle, x86_u8; };
        const Config configs[] = {
#if defined(__ARM_NEON) || defined(__aarch64__)
            {"one-row",        "0", "1", false, false},
            {"two-row inline", "1", "0", false, false},
            {"two-row lazy",   "1", "1", true,  false},   // the production default
#else
            // ROWPAIR reaches the AVX2 and AVX-512BW u8 FScan bodies only (the AVX2
            // default is per CPU, so both sweeps are pinned); LAZYQE is NEON-only.
            {"x86 one-row",    "0", "1", false, true},
            {"x86 two-row",    "1", "1", true,  false},   // the AVX-512BW default
#endif
        };
        const int tier = bwamem3_simd_tier();
        const bool x86_u8 = !use16 && (tier == BWAMEM3_TIER_AVX2 || tier == BWAMEM3_TIER_AVX512BW);
        for (const Config &c : configs) {
            if (c.x86_u8 && !x86_u8) continue;
            ScopedEnv rp("BWA3_RESCUE_ROWPAIR", c.rowpair);
            ScopedEnv lq("BWA3_RESCUE_LAZYQE", c.lazyqe);
            std::vector<kswr_t> off, on;
            {
                ScopedEnv fs("BWA3_RESCUE_FSCAN", "0");
                off = run_freed_config(pairs, mat, use16, max_qlen);
            }
            {
                ScopedEnv fs("BWA3_RESCUE_FSCAN", "1");
                on = run_freed_config(pairs, mat, use16, max_qlen);
                if (c.oracle) compare_batch(0, pairs, mat, mat.data(), use16, max_qlen);
            }
            REQUIRE(off.size() == on.size());
            int drift = 0;
            for (size_t i = 0; i < off.size(); i++) {
                if (!bwa_tests::kswr_all_fields_eq(off[i], on[i])) {
                    ++drift;
                    CAPTURE(i); CAPTURE(scoring); CAPTURE(ot); CAPTURE(use16);
                    CAPTURE(std::string(c.name));
                    CHECK(bwa_tests::kswr_all_fields_eq(off[i], on[i]));
                }
            }
            MESSAGE("meth freed fscan off-vs-on scoring=" << scoring << " ot=" << ot
                    << " use16=" << use16 << " (" << std::string(c.name) << "): drift=" << drift
                    << " over " << off.size() << " pairs");
            CHECK(drift == 0);
        }
    };

    SUBCASE("GENOMIC OT u8")    { run_meth_fscan_parity(MEM_METH_SCORING_GENOMIC,   true,  false); }
    SUBCASE("GENOMIC OT u16")   { run_meth_fscan_parity(MEM_METH_SCORING_GENOMIC,   true,  true);  }
    SUBCASE("GENOMIC OB u8")    { run_meth_fscan_parity(MEM_METH_SCORING_GENOMIC,   false, false); }
    SUBCASE("GENOMIC OB u16")   { run_meth_fscan_parity(MEM_METH_SCORING_GENOMIC,   false, true);  }
    SUBCASE("NEUTRAL OT u8")    { run_meth_fscan_parity(MEM_METH_SCORING_NEUTRAL,   true,  false); }
    SUBCASE("NEUTRAL OT u16")   { run_meth_fscan_parity(MEM_METH_SCORING_NEUTRAL,   true,  true);  }
    SUBCASE("NEUTRAL OB u8")    { run_meth_fscan_parity(MEM_METH_SCORING_NEUTRAL,   false, false); }
    SUBCASE("NEUTRAL OB u16")   { run_meth_fscan_parity(MEM_METH_SCORING_NEUTRAL,   false, true);  }
    SUBCASE("COLLAPSED OT u8")  { run_meth_fscan_parity(MEM_METH_SCORING_COLLAPSED, true,  false); }
    SUBCASE("COLLAPSED OT u16") { run_meth_fscan_parity(MEM_METH_SCORING_COLLAPSED, true,  true);  }
    SUBCASE("COLLAPSED OB u8")  { run_meth_fscan_parity(MEM_METH_SCORING_COLLAPSED, false, false); }
    SUBCASE("COLLAPSED OB u16") { run_meth_fscan_parity(MEM_METH_SCORING_COLLAPSED, false, true);  }
}

#endif // BWA_TESTS_HAVE_KSWV
