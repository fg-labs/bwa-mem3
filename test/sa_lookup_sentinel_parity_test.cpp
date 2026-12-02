/* Parity gate for the prefetch SA-lookup pipeline vs the scalar compressed lookup.
 *
 * get_sa_entries_prefetch() drives call_one_step() in a software-pipelined batch;
 * get_sa_entry_compressed() is the straight-line scalar walk the rest of the code
 * already trusts. For every suffix-array row both must return the SAME reference
 * coordinate.
 *
 * The one row where they used to disagree is the sentinel ($) row: the scalar walk
 * returns the accumulated LF `offset` when it lands on the sentinel, but
 * call_one_step() dropped it (set sa_entry = 0), so any suffix whose LF walk
 * reaches the sentinel before hitting a sampled position was reported up to
 * `offset` bases too far left -- i.e. hits within the first few bases of the
 * concatenated reference. This sweeps EVERY row, so it catches that row on any
 * index (phix included) and is byte-identical everywhere else.
 *
 * A single SMEM spanning the whole BWT interval [0, reference_seq_len) with
 * max_occ == reference_seq_len makes the prefetch enumerator stage every row at
 * step 1, so coordArray[i] is the prefetch pipeline's coordinate for row i.
 *
 * Contract: coordArray[i] == get_sa_entry_compressed(i) for all i.
 *   Fails (RED) on the pre-fix build for the sentinel-reaching rows; passes (GREEN)
 *   after. All accessors are public members of FMI_search. A third witness runs the
 *   same sweep with drop_sentinel_offset = 1 (what --compat=bwa-mem2 selects) and
 *   requires it to differ from the oracle on exactly the sentinel-reaching rows, so
 *   the bwa-mem2 arm is pinned to bwa-mem2's behaviour rather than silently fixed.
 *   A fourth resolves one SA-tagged unique SMEM per row in both arms, with the (k, s)
 *   dedup staging pass off and on: real tags must read the walk's coordinate on every
 *   row, the dropped sentinel-reaching rows included, and tags planted one base off
 *   must come back wherever a tag is used (drop 1: from the compat floor up) and
 *   nowhere else. A fifth checks the floor's sample scan at small sample counts.
 *
 * On the oracle: get_sa_entry_compressed is a separate, straight-line implementation
 * of the same lookup (not a rearrangement of call_one_step), and it does NOT share
 * the bug -- it already returns `offset` at the sentinel -- so the cross-path parity
 * genuinely diverges pre-fix rather than being a self-consistency check that passes
 * against the bug. This mirrors the repo's other parity gates (bwtseed/smem lockstep).
 * As a second, implementation-independent witness the test also calls call_one_step
 * directly on the sentinel row and asserts it returns the accumulated offset -- that
 * bakes the fails-before condition in so a fixture change cannot silently disarm it.
 *
 * Usage: sa_lookup_sentinel_parity_test <bwa-mem3 index prefix>   (e.g. fixtures/phix.fa)
 */
#include "FMI_search.h"
#include "bwa.h"

#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <memory>
#include <vector>

int main(int argc, char *argv[]) {
    if (argc != 2) {
        fprintf(stderr, "Usage: %s <bwa-mem3 index prefix>\n", argv[0]);
        return 2;
    }

    std::unique_ptr<FMI_search> fmi(new FMI_search(argv[1]));
    fmi->set_compact_occ(FMI_search::compact_occ_env());   // the compact-layout test legs
    fmi->load_index();
    /* The layout this run loaded, which test/run_unit_tests.sh checks against BWA3_COMPACT_OCC. */
    fprintf(stderr, "occurrence checkpoint layout: %s\n", fmi->compact_occ() ? "compact" : "default");

    const int64_t ref_len = fmi->reference_seq_len;
    fprintf(stderr, "sa_lookup_sentinel_parity_test: reference_seq_len=%lld sentinel_index=%lld\n",
            (long long)ref_len, (long long)fmi->sentinel_index);
    if (ref_len <= 0) { fprintf(stderr, "FAIL: empty index\n"); return 1; }

    // Witness 1 (implementation-independent, fixture-robust): drive the fixed branch
    // directly. At the sentinel ($) row (no bit-plane set) call_one_step takes its
    // sentinel branch; with a nonzero accumulated offset it must return that offset
    // (the fix), not 0 (the bug).
    // The branch is only reachable when the sentinel row is not itself SA-sampled
    // (otherwise call_one_step takes the direct-read fast path and never sees it),
    // so a sampled sentinel is a loud failure -- pick a fixture whose sentinel row is
    // non-sampled -- never a silent skip that would let the whole gate go vacuous.
    // Classify with the loaded index's mask (fmi->sa_compx_mask), not the compile-time
    // default SA_COMPX_MASK: an index built with a non-default -u samples at another rate.
    if ((fmi->sentinel_index & fmi->sa_compx_mask) == 0) {
        fprintf(stderr, "FAIL: sentinel_index %lld is SA-sampled, so call_one_step's "
                "sentinel offset branch is unreachable here; use a fixture whose sentinel row "
                "is non-sampled\n", (long long)fmi->sentinel_index);
        return 1;
    }
    {
        const int64_t seed_offset = 7;
        int64_t sa = -1, off = seed_offset;
        const int64_t quit = fmi->call_one_step(fmi->sentinel_index, sa, off);
        if (quit != 1 || sa != seed_offset) {
            fprintf(stderr, "FAIL: sentinel-offset branch: call_one_step(sentinel) returned "
                    "quit=%lld sa=%lld, want 1/%lld (the fix returns the accumulated offset)\n",
                    (long long)quit, (long long)sa, (long long)seed_offset);
            return 1;
        }
        // The --compat=bwa-mem2 arm (drop_sentinel_offset = 1) must reproduce
        // bwa-mem2's coordinate on the same row: 0, the walk dropped.
        sa = -1; off = seed_offset;
        const int64_t quit2 = fmi->call_one_step(fmi->sentinel_index, sa, off, /*drop*/ 1);
        if (quit2 != 1 || sa != 0) {
            fprintf(stderr, "FAIL: sentinel-offset branch under drop_sentinel_offset=1 returned "
                    "quit=%lld sa=%lld, want 1/0 (bwa-mem2's dropped walk)\n",
                    (long long)quit2, (long long)sa);
            return 1;
        }
    }

    // Witness 1b (the deferred sample read): an LF step that lands on a sampled row
    // does not read the sample; it returns the row as a continuation (quit 0, offset
    // advanced by one), and the next call resolves it as sample + the walked offset.
    // Pin both halves directly, so a regression in either is caught here and not
    // only through the whole-pipeline sweep below.
    {
        int64_t found = -1;
        for (int64_t i = 0; i < ref_len && found < 0; i++) {
            if ((i & fmi->sa_compx_mask) == 0 || i == fmi->sentinel_index) continue;
            int64_t next = -1, off = 0;
            if (fmi->call_one_step(i, next, off) == 0 && (next & fmi->sa_compx_mask) == 0) {
                found = i;
                if (off != 1) {
                    fprintf(stderr, "FAIL: deferred step from row %lld advanced offset to %lld, "
                            "want 1\n", (long long)i, (long long)off);
                    return 1;
                }
                int64_t sa = -1;
                const int64_t quit = fmi->call_one_step(next, sa, off);
                const int64_t want = fmi->get_sa_entry_compressed(i);
                if (quit != 1 || sa != want) {
                    fprintf(stderr, "FAIL: deferred sampled row %lld (from row %lld) returned "
                            "quit=%lld sa=%lld, want 1/%lld\n", (long long)next, (long long)i,
                            (long long)quit, (long long)sa, (long long)want);
                    return 1;
                }
            }
        }
        if (found < 0) {
            fprintf(stderr, "FAIL: no row whose LF step lands on a sampled row; the "
                    "deferred-read branch is unexercised on this fixture\n");
            return 1;
        }
    }

    // Witness 2 (whole-pipeline parity): sweep every row through get_sa_entries_prefetch
    // and compare against the scalar get_sa_entry_compressed oracle.
    // One SMEM covering every row; a max_occ >= s forces step 1 (enumerate all rows).
    // Use INT32_MAX rather than a narrowed (int32_t)ref_len: it exceeds ref_len for
    // any fixture up to a 2-gigarow index, so step stays 1 without a narrowing cast.
    SMEM smem = {};
    smem.k_rid = smem_k_rid(0, 0); smem.m = 0; smem.n = 0; smem.l = 0; smem.s = ref_len;

    std::vector<int64_t> coordArray((size_t)ref_len, -1);
    int64_t coordCount = 0;   // get_sa_entries_prefetch accumulates the count into [0]
    int64_t id_ = 0;

    fmi->get_sa_entries_prefetch(&smem, coordArray.data(), &coordCount, /*count*/ 1,
                                 /*max_occ*/ INT32_MAX, /*tid*/ 0, id_);

    if (coordCount != ref_len) {
        fprintf(stderr, "FAIL: staged %lld rows, expected %lld\n",
                (long long)coordCount, (long long)ref_len);
        return 1;
    }

    int64_t mismatches = 0;
    for (int64_t i = 0; i < ref_len; i++) {
        const int64_t want = fmi->get_sa_entry_compressed(i);
        if (coordArray[i] != want) {
            if (mismatches < 5)
                fprintf(stderr, "  row %lld: prefetch=%lld compressed=%lld\n",
                        (long long)i, (long long)coordArray[i], (long long)want);
            mismatches++;
        }
    }

    if (mismatches != 0) {
        fprintf(stderr, "FAIL: %lld/%lld rows disagree with get_sa_entry_compressed\n",
                (long long)mismatches, (long long)ref_len);
        return 1;
    }

    // Witness 3 (the --compat=bwa-mem2 arm): the same sweep with the walk dropped at
    // the sentinel must differ from the oracle on EXACTLY the sentinel-reaching rows
    // (reported as 0 where the oracle is the walk offset), and on at least one row,
    // so the fixture is known to exercise the branch through the whole pipeline.
    std::vector<int64_t> coordArrayDrop((size_t)ref_len, -1);
    int64_t coordCountDrop = 0, idDrop = 0;
    fmi->get_sa_entries_prefetch(&smem, coordArrayDrop.data(), &coordCountDrop, /*count*/ 1,
                                 /*max_occ*/ INT32_MAX, /*tid*/ 0, idDrop, /*drop*/ 1);
    if (coordCountDrop != ref_len) {
        fprintf(stderr, "FAIL: drop arm staged %lld rows, expected %lld\n",
                (long long)coordCountDrop, (long long)ref_len);
        return 1;
    }
    int64_t dropped_rows = 0, bad_drop_rows = 0;
    for (int64_t i = 0; i < ref_len; i++) {
        if (coordArrayDrop[i] == coordArray[i]) continue;
        // A differing row must be a sentinel-reaching row: bwa-mem2 says 0, the
        // correct coordinate is a positive walk offset. Anything else is a bug in
        // the arm, not bwa-mem2's behaviour.
        if (coordArrayDrop[i] == 0 && coordArray[i] > 0) dropped_rows++;
        else {
            if (bad_drop_rows < 5)
                fprintf(stderr, "  row %lld: drop arm=%lld fixed=%lld (not a sentinel drop)\n",
                        (long long)i, (long long)coordArrayDrop[i], (long long)coordArray[i]);
            bad_drop_rows++;
        }
    }
    if (bad_drop_rows != 0 || dropped_rows == 0) {
        fprintf(stderr, "FAIL: drop arm: %lld sentinel drops, %lld other differences "
                "(want >= 1 and 0)\n", (long long)dropped_rows, (long long)bad_drop_rows);
        return 1;
    }

    // Witness 4 (SA tags under the --compat=bwa-mem2 arm). The floor: a walk from the
    // row of text position q stops at a sampled row before the sentinel row whenever
    // some sampled row holds an SA value in [1, q], so a tag q is what the drop arm's
    // walk reports from the least such value up. floor_all restates that rule over every
    // sampled row, read through get_sa_entry_compressed (which for a sampled row reads
    // the same sample arrays as the resolver; Witness 5 checks the resolver's own scan).
    const int64_t stride = fmi->sa_compx_mask + 1;
    int64_t floor_all = INT64_MAX;
    if ((fmi->sentinel_index & fmi->sa_compx_mask) == 0) floor_all = 0;
    else
        for (int64_t r = 0; r < ref_len; r += stride) {
            const int64_t v = fmi->get_sa_entry_compressed(r);
            if (v >= 1 && v < floor_all) floor_all = v;
        }
    // One tagged unique SMEM per row, resolved with trust_s1_tag, in both sentinel arms
    // and with the (k, s) dedup staging pass off and on (the two places a tag is
    // written). (a) Real tags (the row's exact coordinate, what the seeding walk
    // records): each must read exactly what the untagged walk reads, the dropped
    // sentinel-reaching rows included, where a tag that was always trusted would report
    // their offset. (b) Planted tags one base off: the planted value must come back
    // wherever the tag is used (every row at drop 0; at drop 1 from floor_all up) and
    // the walk elsewhere, and at drop 1 some planted tag must be used, so the test
    // shows tags being used, not only never misused.
    for (const char *mode : {"off", "on"}) {
        ks_dedup_configure(mode);
        for (int drop = 0; drop <= 1; drop++) {
            const std::vector<int64_t> &walk = drop ? coordArrayDrop : coordArray;
            for (int planted = 0; planted <= 1; planted++) {
                std::vector<SMEM> tagged((size_t)ref_len);
                std::vector<int64_t> want((size_t)ref_len);
                int64_t n_used = 0;
                for (int64_t i = 0; i < ref_len; i++) {
                    const int64_t real = coordArray[(size_t)i];
                    const int64_t tag = !planted ? real : real + 1 < ref_len ? real + 1 : real - 1;
                    SMEM t = {};
                    t.k_rid = smem_k_rid(i, 0); t.m = 0; t.n = 0; t.s = 1;
                    t.l = (int64_t)(SMEM_SA_TAG | ((uint64_t)tag & ~SMEM_SA_TAG));
                    tagged[(size_t)i] = t;
                    const bool used = drop == 0 || tag >= floor_all;
                    want[(size_t)i] = used ? tag : walk[(size_t)i];
                    n_used += used && planted && drop;
                }
                std::vector<int64_t> got((size_t)ref_len, -1);
                int64_t n_got = 0, id_t = 0;
                fmi->get_sa_entries_prefetch(tagged.data(), got.data(), &n_got, ref_len,
                                             /*max_occ*/ 500, /*tid*/ 0, id_t, drop,
                                             /*trust_s1_tag*/ true);
                int64_t bad = 0;
                for (int64_t i = 0; i < ref_len; i++) {
                    if (got[(size_t)i] == want[(size_t)i]) continue;
                    if (bad < 5)
                        fprintf(stderr, "  dedup %s drop=%d %s row %lld: got %lld want %lld\n", mode,
                                drop, planted ? "planted" : "real", (long long)i,
                                (long long)got[(size_t)i], (long long)want[(size_t)i]);
                    bad++;
                }
                if (n_got != ref_len || bad != 0 || (planted && drop && n_used == 0)) {
                    fprintf(stderr, "FAIL: %s tags (dedup %s, drop=%d, floor %lld): %lld resolved, "
                            "%lld rows differ (want %lld and 0), %lld planted tags used at drop 1\n",
                            planted ? "planted" : "real", mode, drop, (long long)floor_all,
                            (long long)n_got, (long long)bad, (long long)ref_len, (long long)n_used);
                    return 1;
                }
            }
        }
    }
    ks_dedup_configure(NULL);   // back to the environment's mode

    // Witness 5 (the resolver's floor scan): compat_tag_floor_scan(n) must be the least
    // SA value >= 1 among the first n row samples (rows 0, stride, 2 * stride, ...), at
    // n = 1, 2, 3, 8, every sample and past the end, so its sample count and row index
    // are pinned below the 2^20 cap the aligner uses (a reference large enough to reach
    // the cap does not fit a unit test; a prefix floor is at or above floor_all, which
    // is safe, and Witness 4 checks the aligner's floor end to end).
    {
        const int64_t n_samples = (ref_len >> fmi->sa_compx) + 1;
        if ((fmi->sentinel_index & fmi->sa_compx_mask) == 0) {
            fprintf(stderr, "FAIL: Witness 5 needs an unsampled sentinel row\n");
            return 1;
        }
        for (const int64_t n : {(int64_t)1, (int64_t)2, (int64_t)3, (int64_t)8, n_samples,
                                n_samples + 10}) {
            int64_t want = INT64_MAX;
            for (int64_t i = 0; i < n && i < n_samples; i++) {
                const int64_t r = i << fmi->sa_compx;
                if (r >= ref_len) break;
                const int64_t v = fmi->get_sa_entry_compressed(r);
                if (v >= 1 && v < want) want = v;
            }
            const int64_t got = fmi->compat_tag_floor_scan(n);
            if (got != want) {
                fprintf(stderr, "FAIL: compat_tag_floor_scan(%lld) = %lld, want %lld\n",
                        (long long)n, (long long)got, (long long)want);
                return 1;
            }
        }
        if (fmi->compat_tag_floor_scan(n_samples) != floor_all) {
            fprintf(stderr, "FAIL: compat_tag_floor_scan over every sample is %lld, floor_all %lld\n",
                    (long long)fmi->compat_tag_floor_scan(n_samples), (long long)floor_all);
            return 1;
        }
    }

    fprintf(stderr, "PASS: sentinel-offset branch returns the accumulated offset, all "
            "%lld rows byte-identical (get_sa_entries_prefetch == get_sa_entry_compressed), "
            "the --compat=bwa-mem2 arm drops exactly the %lld sentinel-reaching rows, "
            "SA tags are used where they equal the walk and only there (both arms, dedup off "
            "and on), and the floor scan holds\n",
            (long long)ref_len, (long long)dropped_rows);
    return 0;
}
