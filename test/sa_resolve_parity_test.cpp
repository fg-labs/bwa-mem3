/* Isolated parity gate for the pipelined compressed-SA resolver
 * (FMI_search::get_sa_entries_prefetch, whose lanes take call_one_step's LF
 * step, sa_lf_step_one, under either lane schedule) against a scalar LF walk
 * computed straight from the checkpoint blocks. That step selects the BWT
 * symbol from all four plane bits at once on both arms (NEON: a ternary over
 * them; x86: the lowest set bit of a 4-bit plane mask), and the reference
 * below tests the planes one at a time, so it is an independent oracle on
 * every architecture and the gate runs everywhere.
 *
 * Every SA row that is not a sampled row (row & SA_COMPX_MASK != 0) is
 * resolved by walking LF until a sampled row is reached:
 *   b        = the one-hot BWT symbol at row sp (bit CP_MASK - (sp & CP_MASK))
 *   occ(b,p) = cp_count[b] + popcount(one_hot_bwt_str[b] & mask[p & CP_MASK])
 *   sp'      = count[b] + occ(b, sp),   offset' = offset + 1
 * and the answer is sa[sp] + offset. A row with no symbol set is the sentinel
 * row: its suffix-array value is 0 and the walk took `offset` LF steps to reach
 * it, so the resolver reports 0 + offset (the accumulated offset). That is the
 * production contract call_one_step and get_sa_entry_compressed share; the
 * --compat=bwa-mem2 arm (drop_sentinel_offset) instead reports 0.
 *
 * The sweep runs every row of the fixture through the pipeline as an s = 1
 * interval, then as strided multi-occurrence intervals (s > max_occ, so the
 * staging loop's stride and cap are exercised), and compares every returned
 * coordinate with the scalar walk. The reference popcount is the compiler
 * builtin on a GPR value, independent of any SIMD lowering.
 *
 * Usage: sa_resolve_parity_test <bwa-mem3 index prefix>
 */

#define private public
#include "FMI_search.h"
#undef private
#include "bwa.h"

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <vector>
#include "cp_file_oracle.h"

/* The reference reads the file's own checkpoints and SA samples (cp_file_oracle.h), not the
 * in-memory forms the resolver reads (the converted checkpoints, the packed SA high parts). */
static std::vector<CP_OCC> g_cp;
static std::vector<int8_t> g_sa_ms;
static std::vector<uint32_t> g_sa_ls;

/* Scalar LF walk with the pipeline's contract. Returns the resolved text
 * position; at the sentinel row that is the accumulated LF `offset` (sa value 0
 * plus the walk), matching call_one_step's default branch (sets *hit_sentinel). */
static int64_t ref_resolve(const FMI_search *fmi, int64_t pos, int *hit_sentinel,
                           int64_t sym_steps[4]) {
    int64_t sp = pos, offset = 0;
    *hit_sentinel = 0;
    while ((sp & fmi->sa_compx_mask) != 0) {
        const int b = cp_file_base(g_cp, sp);
        if (b == 4) { *hit_sentinel = 1; return offset; }
        sym_steps[b]++;
        const int64_t occ = cp_file_occ(g_cp, b, sp);
        sp = fmi->count[b] + occ;
        offset++;
    }
    const size_t k = (size_t) (sp >> fmi->sa_compx);
    int64_t sa = g_sa_ms[k];
    sa = (sa << 32) + g_sa_ls[k];
    return sa + offset;
}

/* The read id every SMEM here carries: the largest, so the resolver must take k
 * from the low bits of k_rid (smem_k) with every rid bit set above it. */
static const uint32_t kRid = SMEM_RID_MAX;

/* A batch of intervals: the SMEMs the resolver reads, and beside them the row
 * each interval starts at as the test chose it. The reference walks start from
 * that stored row, not from smem_k() of the record, so a decoder bug that moved
 * the resolver's rows would not move the expected rows with them. */
struct Batch {
    std::vector<SMEM> smems;
    std::vector<int64_t> starts;
    void add(int64_t k, int64_t s) {
        SMEM m = {}; m.k_rid = smem_k_rid(k, kRid); m.s = s;
        smems.push_back(m); starts.push_back(k);
    }
};

/* Run one batch of intervals through the pipeline and check every coordinate
 * against the scalar walk, mirroring the staging rule (stride s / max_occ,
 * at most max_occ entries per interval). */
static void check_batch(FMI_search *fmi, Batch &batch, int32_t max_occ,
                        int64_t &checked, int64_t &mismatches, int64_t &sentinel_walks,
                        int64_t sym_steps[4]) {
    std::vector<SMEM> &smems = batch.smems;
    int64_t total = 0;
    for (size_t i = 0; i < smems.size(); i++)
        total += smems[i].s > max_occ ? max_occ : smems[i].s;
    std::vector<int64_t> coords((size_t) total + 1, -1);
    int64_t coord_count = 0, id = 0;
    fmi->get_sa_entries_prefetch(smems.data(), coords.data(), &coord_count,
                                 (int64_t) smems.size(), max_occ, 0, id);
    if (coord_count != total || id != total) {
        fprintf(stderr, "  staging count mismatch: expected %lld, coord_count=%lld id=%lld\n",
                (long long) total, (long long) coord_count, (long long) id);
        mismatches++;
        return;
    }
    int64_t c = 0;
    for (size_t i = 0; i < smems.size(); i++) {
        const SMEM &m = smems[i];
        const int64_t step = m.s > max_occ ? m.s / max_occ : 1;
        int32_t n = 0;
        const int64_t k = batch.starts[i];
        for (int64_t j = k; j < k + m.s && n < max_occ; j += step, n++, c++) {
            int hit = 0;
            const int64_t expect = ref_resolve(fmi, j, &hit, sym_steps);
            sentinel_walks += hit;
            checked++;
            if (coords[(size_t) c] != expect) {
                if (mismatches < 10)
                    fprintf(stderr, "  MISMATCH row=%lld got=%lld expected=%lld\n",
                            (long long) j, (long long) coords[(size_t) c], (long long) expect);
                mismatches++;
            }
        }
    }
}

int main(int argc, char *argv[]) {
    if (argc != 2) {
        fprintf(stderr, "Usage: %s <bwa-mem3 index prefix>\n", argv[0]);
        return 2;
    }
    /* Force the cross-read (k,s) dedup path ON for the whole sweep so the
     * duplicate-interval scatter (memcpy of a rep's resolved slot-run into a
     * duplicate's) is deterministically exercised and validated against the
     * scalar oracle below, independent of the 'auto' controller's latch state.
     * Byte-identity means every batch still matches ref_resolve either way. */
    setenv("BWA3_KS_DEDUP", "on", 1);
    /* Enable the (k,s) dedup position counters so section 4 can assert the
     * dedup staging path actually ran. The coordinate oracle cannot: the plain
     * and dedup paths return identical coordinates, so a silently-ignored
     * BWA3_KS_DEDUP=on would still pass. The counters (read via
     * ks_dedup_position_counts) only accumulate while this env is set. */
    setenv("BWA3_KS_DEDUP_STATS", "1", 1);

    FMI_search *fmi = new FMI_search(argv[1]);
    fmi->set_compact_occ(FMI_search::compact_occ_env());   // the compact-layout test legs
    fmi->load_index();
    /* The layout this run loaded, which test/run_unit_tests.sh checks against BWA3_COMPACT_OCC. */
    fprintf(stderr, "occurrence checkpoint layout: %s\n", fmi->compact_occ() ? "compact" : "default");
    g_cp = cp_file_records(argv[1], fmi->reference_seq_len);
    sa_file_samples(argv[1], fmi->reference_seq_len, fmi->sa_compx, g_sa_ms, g_sa_ls);

    const int64_t ref_len = fmi->reference_seq_len;
    fprintf(stderr, "sa_resolve_parity_test: reference_seq_len=%lld sentinel_index=%lld SA_COMPX=%d\n",
            (long long) ref_len, (long long) fmi->sentinel_index, (int) SA_COMPX);

    int64_t checked = 0, mismatches = 0, sentinel_walks = 0;
    /* LF steps the reference walk took per symbol (A, C, G, T): every arm of
     * the symbol select must be reached, not only the sentinel branch. */
    int64_t sym_steps[4] = {0, 0, 0, 0};

    /* 1. Every row as its own s = 1 interval: exercises every residue mod the
     * SA sampling, every in-block offset, and every walk length. */
    {
        Batch b;
        for (int64_t k = 0; k < ref_len; k++) b.add(k, 1);
        check_batch(fmi, b, 500, checked, mismatches, sentinel_walks, sym_steps);
    }

    /* 2. Strided multi-occurrence intervals (s > max_occ): the staging loop's
     * stride and cap, with several caps so the stride takes different values,
     * plus intervals that end exactly at the last row. */
    {
        const int32_t caps[] = {1, 2, 7, 20, 64, 500};
        for (size_t ci = 0; ci < sizeof(caps) / sizeof(caps[0]); ci++) {
            Batch b;
            const int64_t sizes[] = {1, 2, 3, 19, 20, 21, 64, 65, 1000, ref_len / 3, ref_len - 1};
            for (size_t si = 0; si < sizeof(sizes) / sizeof(sizes[0]); si++) {
                for (int64_t k0 = 0; k0 + sizes[si] <= ref_len; k0 += (ref_len / 7) + 1) {
                    b.add(k0, sizes[si]);
                }
                b.add(ref_len - sizes[si], sizes[si]);
            }
            check_batch(fmi, b, caps[ci], checked, mismatches, sentinel_walks, sym_steps);
        }
    }

    /* 3. A small batch and an empty one: fewer intervals than pipeline lanes,
     * and no work at all. */
    {
        Batch b;
        b.add(ref_len / 2 + 1, 3);
        check_batch(fmi, b, 500, checked, mismatches, sentinel_walks, sym_steps);
        Batch none;
        check_batch(fmi, none, 500, checked, mismatches, sentinel_walks, sym_steps);
    }

    /* 3b. With the refilling lane schedule (BWA3_SA_LANE_REFILL, the x86
     * default): only sampled rows, so no row takes a lane and every result goes
     * through the pending sample queue, which overflows (and is read out a
     * half at a time) many times over. Then only the unsampled rows: every
     * row takes a lane, and the lanes retire one by one at the end while the
     * queue still holds rows to read out. The other schedule (the arm64
     * default) has no queue; there these are two more batches of rows. */
    {
        Batch sampled, unsampled;
        for (int64_t k = 0; k < ref_len; k++)
            ((k & fmi->sa_compx_mask) == 0 ? sampled : unsampled).add(k, 1);
        check_batch(fmi, sampled, 500, checked, mismatches, sentinel_walks, sym_steps);
        check_batch(fmi, unsampled, 500, checked, mismatches, sentinel_walks, sym_steps);
    }

    /* 4. Cross-read (k,s) duplicates: the same interval appears several times in
     * one batch, so the dedup path resolves it once (the "rep") and replicates
     * the resolved slot-run into every duplicate via memcpy. Interleave exact
     * duplicates with distinct intervals, and include both an s <= max_occ
     * duplicate (unit-stride, copy length s) and an s > max_occ duplicate
     * (strided, copy length max_occ), so the scatter's length arithmetic and the
     * rep/dup destination remap are both exercised. Every copied coordinate is
     * still validated against the scalar walk, so a wrong rep-base, copy length,
     * or ks_dst remap surfaces as a mismatch. */
    if (ref_len > 500) {
        const int32_t max_occ = 7;
        const int64_t kA = ref_len / 4, kB = ref_len / 2, kC = ref_len / 3;
        Batch smems;
        auto push = [&](int64_t k, int64_t s) { smems.add(k, s); };
        push(kA, 3);      /* rep A (s <= max_occ)            */
        push(kB, 100);    /* rep B (s > max_occ, strided)    */
        push(kA, 3);      /* dup of A -> memcpy, length 3    */
        push(kC, 5);      /* rep C (distinct)                */
        push(kB, 100);    /* dup of B -> memcpy, length 7    */
        push(kA, 3);      /* 2nd dup of A                    */
        push(kB, 100);    /* 2nd dup of B                    */
        uint64_t t0 = 0, d0 = 0, t1 = 0, d1 = 0;
        ks_dedup_position_counts(&t0, &d0);
        check_batch(fmi, smems, max_occ, checked, mismatches, sentinel_walks, sym_steps);
        ks_dedup_position_counts(&t1, &d1);

        /* Prove the dedup staging path actually ran and collapsed the duplicates
         * above -- the coordinate oracle can't, since the plain path returns the
         * same coordinates. `total` counts every staged position; `distinct`
         * leaves out the copied ones. The counters are cumulative and also count
         * an SMEM copied from the SMEM before it, so read this batch's own deltas:
         * of its 35 rows (3 + 7 + 3 + 5 + 7 + 3 + 7 at max_occ 7), exactly the 20
         * of the four duplicates are copies (none lies inside the SMEM before it:
         * each A follows a strided B, and C lies outside A). If BWA3_KS_DEDUP=on
         * were silently ignored, the deltas would be zero. check_batch resolves
         * the batch in one call, which adds to the counters once, so the deltas
         * are exact: +35 total, +15 distinct. */
        if (!(t1 - t0 == 35 && d1 - d0 == 15)) {
            fprintf(stderr, "  ks-dedup path did not copy the duplicates: total_pos +%llu "
                    "distinct_pos +%llu, expected +35 and +15 (20 rows copied)\n",
                    (unsigned long long) (t1 - t0), (unsigned long long) (d1 - d0));
            mismatches++;
        }
    }

    /* 5. SMEMs whose rows lie inside the rows of the SMEM before them: the
     * resolver walks none of their rows and copies them from that SMEM's
     * slot-run (as it does for two matches of a read that start at the same
     * read base). Every copied coordinate is checked against the scalar walk,
     * with (k,s) dedup on and off (the two staging passes). The cases: inside
     * at an offset; equal to the SMEM before; inside an SMEM several back,
     * past others copied from it; overlapping but sticking out (walked, and
     * then the one later SMEMs copy from); inside a strided SMEM's row range
     * (walked: a strided SMEM's slots skip rows); an SMEM at exactly max_occ
     * rows; an empty SMEM; and an SMEM inside a (k,s) duplicate: with dedup
     * on, the duplicate's slots are themselves filled by a copy job, so this
     * one's rows are right only if the jobs run in staging order (with dedup
     * off the duplicate is walked). */
    if (ref_len > 500) {
        const int32_t max_occ = 7;
        const int64_t k0 = ref_len / 5;
        Batch smems;
        int64_t rows = 0, copied = 0;
        auto push = [&](int64_t k, int64_t s, bool copy) {
            smems.add(k, s);
            const int64_t w = s > max_occ ? max_occ : s;
            rows += w;
            if (copy) copied += w;
        };
        push(k0, 6, false);         /* walked: rows k0 .. k0 + 5                 */
        push(k0 + 2, 3, true);      /* inside it, from offset 2                  */
        push(k0 + 2, 3, true);      /* equal to the one before, inside the first */
        push(k0 + 3, 1, true);      /* inside the first, three SMEMs back        */
        push(k0 + 4, 5, false);     /* sticks out past row k0 + 5: walked        */
        push(k0 + 5, 4, true);      /* inside that one, ending where it ends     */
        push(k0 + 20, 100, false);  /* strided: walked                           */
        push(k0 + 20, 3, false);    /* in a strided SMEM's row range: walked     */
        push(k0 + 21, 2, true);     /* inside the unstrided one before it        */
        push(k0 + 40, 7, false);    /* exactly max_occ rows, unstrided: walked   */
        push(k0 + 40, 7, true);     /* equal to it                               */
        push(k0 + 41, 6, true);     /* inside it                                 */
        push(k0 + 41, 0, true);     /* empty: no rows either way                 */
        push(k0 + 60, 5, false);    /* walked                                    */
        push(k0 + 80, 3, false);    /* walked, apart from the one before         */
        push(k0 + 60, 5, true);     /* (k,s) duplicate of the SMEM two back      */
        push(k0 + 61, 3, true);     /* inside that duplicate (see below)         */
        uint64_t t0 = 0, d0 = 0, t1 = 0, d1 = 0;
        ks_dedup_position_counts(&t0, &d0);
        check_batch(fmi, smems, max_occ, checked, mismatches, sentinel_walks, sym_steps);
        ks_dedup_position_counts(&t1, &d1);
        /* The counters (dedup staging only) show the copies were made, which
         * the coordinates cannot: `distinct` leaves out exactly the copied
         * rows. check_batch resolves the batch in one call, which adds to the
         * counters once, so the deltas are exact. */
        if (!(t1 - t0 == (uint64_t) rows && d1 - d0 == (uint64_t) (rows - copied))) {
            fprintf(stderr, "  rows inside the SMEM before them were not all copied: total_pos +%llu "
                    "distinct_pos +%llu, expected +%lld and +%lld (%lld rows copied)\n",
                    (unsigned long long) (t1 - t0), (unsigned long long) (d1 - d0),
                    (long long) rows, (long long) (rows - copied), (long long) copied);
            mismatches++;
        }
        ks_dedup_configure("off");
        check_batch(fmi, smems, max_occ, checked, mismatches, sentinel_walks, sym_steps);
        ks_dedup_configure("on");
    }

    fprintf(stderr, "sa_resolve_parity_test: checked=%lld mismatches=%lld sentinel_walks=%lld "
            "sym_steps=%lld/%lld/%lld/%lld\n",
            (long long) checked, (long long) mismatches, (long long) sentinel_walks,
            (long long) sym_steps[0], (long long) sym_steps[1], (long long) sym_steps[2],
            (long long) sym_steps[3]);
    delete fmi;
    if (mismatches != 0) {
        printf("SA resolve PARITY FAIL (%lld mismatches)\n", (long long) mismatches);
        return 1;
    }
    /* The sentinel-row branch is the one real branch left in the step on
     * either arm; the fixture must reach it (phix does, from three rows) or
     * the sweep is not covering it. Likewise every symbol the select can
     * return must be taken at least once. */
    if (sentinel_walks == 0) {
        printf("SA resolve PARITY FAIL (sentinel branch never exercised)\n");
        return 1;
    }
    for (int b = 0; b < 4; b++) {
        if (sym_steps[b] == 0) {
            printf("SA resolve PARITY FAIL (symbol %d never exercised)\n", b);
            return 1;
        }
    }
    printf("SA resolve PARITY PASS (%lld coordinates)\n", (long long) checked);
    return 0;
}
