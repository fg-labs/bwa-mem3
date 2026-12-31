// Unit tests for the two in-memory layouts of the occurrence checkpoints.
//
// The index file stores one 64-byte record per 64 BWT rows: four 64-bit counts
// and one one-hot word per base. The default layout reads those records as they
// are; the opt-in compact layout (--compact-occ) converts each to a 32-byte
// CP_OCC_PLANES record (32-bit counts and two bit planes), where the sentinel row
// reads as an A. These tests check every query the aligner makes against the
// file's own records (test/cp_file_oracle.h), at every row of an index:
//   - compact: occ_at / occ4_at for every base, the sentinel's block included,
//     and row ref_seq_len; the base at every row (the sentinel tested by index,
//     as callers do);
//   - both layouts: backwardExt, backwardExt_konly and forwardExt on intervals
//     that start at, end at and contain the sentinel row, and on every one-row
//     interval (the sentinel-row guards);
//   - both layouts: the SA resolver (get_sa_entry_compressed and call_one_step)
//     at every row, the sentinel's own row included, equal across layouts;
//   - the span-relative ("wide") counts a reference needs when some base
//     occurs 2^32 times or more, forced on this small index with a 512-row span.

#define private public
#include "FMI_search.h"
#undef private

#include "doctest/doctest.h"
#include "scoped_env.h"
#include "temp_index.h"
#include "lockstep_width.h"
#include "run_in_child.h"
#include "temp_dir.h"
#include "../cp_file_oracle.h"
#include "fm_index_writer.h"
#include "bwa_shm.h"      /* BWA_SHM_CP_LAYOUT_* */
#include "main.h"         /* bwa_index, main_tsa16 */
#include "stderr_capture.h"
#include <getopt.h>        /* optind, optreset */
#include <fstream>
#include <sstream>
#include <fcntl.h>        /* open */
#include <sys/stat.h>     /* fstat */
#include <sys/mman.h>     /* mmap: the shm attach */
#include <array>

#include <climits>
#include <unistd.h>   /* truncate */
#include <cstdio>
#include <algorithm>
#include <cstring>
#include <memory>
#include <tuple>
#include <random>
#include <string>
#include <vector>

namespace {

// Every occurrence query against the file's records; returns the number of
// checks made.
long check_all_rows(FMI_search &f, const std::vector<CP_OCC> &cp) {
    const int64_t L = f.reference_seq_len;
    long checks = 0;
    for (int64_t p = 0; p <= L; p++) {
        const CP_OCC_PLANES &blk = f.cp_planes[p >> CP_SHIFT];
        int64_t o4[4];
        f.occ4_at(blk, p, o4);
        for (int c = 0; c < 4; c++) {
            const int64_t want = cp_file_occ(cp, c, p);
            REQUIRE(f.occ_at(blk, p, c) == want);
            REQUIRE(o4[c] == want);
            checks += 2;
        }
        if (p < L) {
            const int b = cp_file_base(cp, p);
            if (p == f.sentinel_index) {
                REQUIRE(b == 4);
            } else {
                REQUIRE(FMI_search::cp_base_at(blk, p) == b);
            }
            checks++;
        }
    }
    return checks;
}

// backwardExt and backwardExt_konly against the oracle formula.
long check_backward(FMI_search &f, const std::vector<CP_OCC> &cp, int64_t sp, int64_t s) {
    const int64_t ep = sp + s, sent = f.sentinel_index;
    long checks = 0;
    for (uint8_t a = 0; a < 4; a++) {
        SmemIntv in{};
        in.k = sp; in.l = 1000; in.s = s;
        const int64_t occ_s = cp_file_occ(cp, a, sp);
        const int64_t want_k = f.count[a] + occ_s;
        const int64_t want_s = cp_file_occ(cp, a, ep) - occ_s;
        int64_t want_l = in.l + ((sp <= sent && ep > sent) ? 1 : 0);
        for (int b = a + 1; b < 4; b++) want_l += cp_file_occ(cp, b, ep) - cp_file_occ(cp, b, sp);
        const SmemIntv got = f.backwardExt(in, a);
        REQUIRE(got.k == want_k);
        REQUIRE(got.s == want_s);
        REQUIRE(got.l == want_l);
        const SmemIntv ko = f.backwardExt_konly(in, a);
        REQUIRE(ko.s == want_s);
        if (want_s > 0) REQUIRE(ko.k == want_k);   // k is left stale on s' == 0
        // The bwtSeed walk's right-to-left step: the same contract, but its
        // own code (it takes the base from the read, with no per-base copy).
        // (layout 2 on a paired index, 1 on a compact one, 0 on the default one)
        const SmemIntv ws = f.cp_pair        ? f.bwd_step_konly_t<2>(in, a)
                          : f.compact_occ() ? f.bwd_step_konly_t<1>(in, a)
                                            : f.bwd_step_konly_t<0>(in, a);
        REQUIRE(ws.s == want_s);
        if (want_s > 0) REQUIRE(ws.k == want_k);
        checks += 2;
        // forwardExt reads the interval at l: it must equal swapping k and l
        // around backwardExt by the complement, whose oracle is checked above.
        SmemIntv fw{};
        fw.k = 2000; fw.l = sp; fw.s = s;
        SmemIntv sw = fw;
        sw.k = fw.l; sw.l = fw.k;
        const SmemIntv b = f.backwardExt(sw, (uint8_t) (3 - a));
        const SmemIntv got_f = f.forwardExt(fw, a);
        REQUIRE(got_f.k == b.l);
        REQUIRE(got_f.l == b.k);
        REQUIRE(got_f.s == b.s);
        checks += 8;
    }
    return checks;
}

void check_index(FMI_search &f, const std::vector<CP_OCC> &cp) {
    const int64_t L = f.reference_seq_len, sent = f.sentinel_index;
    REQUIRE(sent >= 0);
    REQUIRE(sent < L);
    // occ_at / occ4_at / cp_base_at read the compact layout's records
    long checks = f.compact_occ() ? check_all_rows(f, cp) : 0;
    // every one-row interval (the konly one-row path reads the row's base)
    for (int64_t sp = 0; sp < L; sp++) checks += check_backward(f, cp, sp, 1);
    // intervals that start at, end at, or straddle the sentinel row, in and
    // across its block
    for (int64_t s : {2, 3, 7, 63, 64, 65, 130}) {
        for (int64_t d = -s; d <= 1; d++) {
            const int64_t sp = sent + d;
            if (sp < 0 || sp + s > L) continue;
            checks += check_backward(f, cp, sp, s);
        }
    }
    // multi-row intervals away from the sentinel too: s = 2 at every row, the
    // whole BWT, and a few hundred random intervals (sp = 0 and ep = L included)
    for (int64_t sp = 0; sp + 2 <= L; sp++) checks += check_backward(f, cp, sp, 2);
    checks += check_backward(f, cp, 0, L);
    std::mt19937_64 r((uint64_t)L * 1000003u + (uint64_t)sent);
    const int64_t smax = std::min<int64_t>(L, 300);
    for (int i = 0; i < 300; i++) {
        const int64_t s = 2 + (int64_t)(r() % (uint64_t)std::max<int64_t>(smax - 1, 1));
        if (s > L) continue;
        const int64_t sp = i == 0 ? 0 : i == 1 ? L - s : (int64_t)(r() % (uint64_t)(L - s + 1));
        checks += check_backward(f, cp, sp, s);
    }
    MESSAGE("L=" << L << " sentinel=" << sent << " checks=" << checks);
}

std::unique_ptr<FMI_search> load_layout(const std::string &prefix, bool compact) {
    std::unique_ptr<FMI_search> f(new FMI_search(prefix.c_str()));
    f->set_compact_occ(compact);
    f->load_index(/*load_pac=*/false, /*n_threads=*/2, /*build_seed_jump=*/false);
    REQUIRE(f->compact_occ() == compact);
    REQUIRE((f->cp_occ != NULL) == !compact);
    REQUIRE((f->cp_planes != NULL) == compact);
    return f;
}

// A compact load with 512-row spans and span-relative ("wide") counts forced on
// (FMI_search::set_cp_layout_for_test). The override is process-wide, so a guard
// undoes it on every exit, a failed REQUIRE's throw included: it must not stay on
// for the later tests in this binary.
struct ForcedWideLayout {
    ForcedWideLayout() { FMI_search::set_cp_layout_for_test(/*span_shift=*/9, /*force_wide=*/true); }
    ~ForcedWideLayout() { FMI_search::set_cp_layout_for_test(0, false); }
    ForcedWideLayout(const ForcedWideLayout &) = delete;
    ForcedWideLayout &operator=(const ForcedWideLayout &) = delete;
};
std::unique_ptr<FMI_search> load_forced_wide(const std::string &prefix) {
    ForcedWideLayout forced;
    return load_layout(prefix, /*compact=*/true);
}

// The SA resolver walks LF from every row to a sampled row (or the sentinel):
// the two layouts must resolve every row alike, under both sentinel contracts.
void check_sa_parity(FMI_search &dflt, FMI_search &cmp) {
    const int64_t L = dflt.reference_seq_len;
    REQUIRE(cmp.reference_seq_len == L);
    REQUIRE(cmp.sentinel_index == dflt.sentinel_index);
    for (int64_t r = 0; r < L; r++) {
        REQUIRE(cmp.get_sa_entry_compressed(r) == dflt.get_sa_entry_compressed(r));
        for (int drop = 0; drop <= 1; drop++) {
            int64_t a = 0, b = 0, oa = 0, ob = 0;
            const int64_t qa = dflt.call_one_step(r, a, oa, drop);
            const int64_t qb = cmp.call_one_step(r, b, ob, drop);
            REQUIRE(qa == qb);
            REQUIRE(a == b);
            REQUIRE(oa == ob);
        }
    }
    // the sentinel row itself resolves to the walk offset (0 from a fresh walk)
    int64_t v = -1, off = 3;
    if ((dflt.sentinel_index & dflt.sa_compx_mask) != 0) {
        REQUIRE(cmp.call_one_step(cmp.sentinel_index, v, off, 0) == 1);
        REQUIRE(v == 3);
        off = 3;
        REQUIRE(cmp.call_one_step(cmp.sentinel_index, v, off, 1) == 1);
        REQUIRE(v == 0);
    }
}

}  // namespace

TEST_CASE("CP_OCC_PLANES: every occurrence query matches the file's checkpoints"
          * doctest::test_suite("unit/fmi")) {
    std::mt19937 rng(20261116);
    // Several contigs, so the sentinel lands mid-block, and enough rows for a
    // few hundred blocks.
    bwa_tests::TempIndex base({{"c1", bwa_tests::random_acgt(rng, 3001)},
                               {"c2", bwa_tests::random_acgt(rng, 1517)},
                               {"c3", bwa_tests::random_acgt(rng, 2203)}});
    const std::vector<CP_OCC> cp = cp_file_records(base.prefix().c_str(), base.fmi()->reference_seq_len);
    std::unique_ptr<FMI_search> f = load_layout(base.prefix(), /*compact=*/true);
    CHECK_FALSE(f->cp_wide);
    check_index(*f, cp);
}

TEST_CASE("occurrence checkpoints: the default layout passes the same step and sentinel checks"
          * doctest::test_suite("unit/fmi")) {
    std::mt19937 rng(20261118);
    bwa_tests::TempIndex base({{"d1", bwa_tests::random_acgt(rng, 2901)},
                               {"d2", bwa_tests::random_acgt(rng, 1777)}});
    const std::vector<CP_OCC> cp = cp_file_records(base.prefix().c_str(), base.fmi()->reference_seq_len);
    std::unique_ptr<FMI_search> f = load_layout(base.prefix(), /*compact=*/false);
    check_index(*f, cp);
}

TEST_CASE("occurrence checkpoints: both layouts resolve every SA row alike"
          * doctest::test_suite("unit/fmi")) {
    std::mt19937 rng(20261119);
    bwa_tests::TempIndex base({{"s1", bwa_tests::random_acgt(rng, 2311)},
                               {"s2", bwa_tests::random_acgt(rng, 1409)},
                               {"s3", bwa_tests::random_acgt(rng, 997)}});
    std::unique_ptr<FMI_search> dflt = load_layout(base.prefix(), /*compact=*/false);
    std::unique_ptr<FMI_search> cmp  = load_layout(base.prefix(), /*compact=*/true);
    check_sa_parity(*dflt, *cmp);
}

namespace {

// The paired compact layout (--low-memory's counts, over the row samples).
std::unique_ptr<FMI_search> load_paired(const std::string &prefix) {
    std::unique_ptr<FMI_search> f(new FMI_search(prefix.c_str()));
    f->set_compact_occ(true);
    f->set_paired_counts(true);
    f->load_index(/*load_pac=*/false, /*n_threads=*/2, /*build_seed_jump=*/false);
    REQUIRE(f->compact_occ());
    REQUIRE(f->cp_pair);
    return f;
}

// The text-sampled SA (paired compact layout, tsa_build): every row resolves to
// the row samples' value, through the plain walk and through call_one_step's
// steps, and through the batch resolver under both sentinel contracts.
void check_tsa(FMI_search &dflt, FMI_search &cmp) {
    const int64_t L = dflt.reference_seq_len;
    REQUIRE(cmp.tsa_build(2) == ((L - 1) >> TSA_SHIFT) + 1);
    REQUIRE(cmp.tsa_active());
    CHECK(cmp.tsa_verify(2) == 0);
    for (int64_t r = 0; r < L; r++) {
        const int64_t want = dflt.get_sa_entry_compressed(r);
        REQUIRE(cmp.get_sa_entry_compressed(r) == want);
        int64_t pos = r, v = 0, off = 0;
        int steps = 0;
        while (cmp.call_one_step(pos, v, off, 0) == 0) {
            pos = v;
            REQUIRE(++steps < (1 << TSA_SHIFT));   // the walk ends within 15 LF steps
        }
        REQUIRE(v == want);
        // the public call_one_step keeps --compat=bwa-mem2's contract (drop 1) too
        int64_t pd = r, vd = 0, od = 0, pw = r, vw = 0, ow = 0;
        while (cmp.call_one_step(pd, vd, od, 1) == 0) pd = vd;
        while (dflt.call_one_step(pw, vw, ow, 1) == 0) pw = vw;
        REQUIRE(vd == vw);
    }
    // the --compat=bwa-mem2 threshold for each row-sample stride is the least SA value
    // of a row that is a multiple of 2^c, and the index's own is its stride's
    for (int c = 0; c < 7; c++) {
        int64_t least = INT64_MAX;
        for (int64_t r = 0; r < L; r += (int64_t)1 << c) least = std::min(least, dflt.get_sa_entry_compressed(r));
        CAPTURE(c);
        CHECK(cmp.tsa_vmin_all[c] == least);
    }
    CHECK(cmp.tsa_vmin == cmp.tsa_vmin_all[cmp.sa_compx]);
    // tsa_verify is not vacuous: a wrong value is found (then put back)
    {
        int64_t marked = -1;
        for (int64_t r = 0; r < L && marked < 0; r++)
            if (cmp.tsa_marked(r) && r != cmp.sentinel_index) marked = r;
        REQUIRE(marked >= 0);
        uint32_t &val = cmp.tsa_val[cmp.tsa_rank(marked)];
        const uint32_t keep = val;
        val = keep ^ 1u;
        CHECK(cmp.tsa_verify(2) > 0);
        val = keep;
        CHECK(cmp.tsa_verify(2) == 0);
    }
    // --compat=bwa-mem2 (drop 1) reports 0 exactly where the row-sampled walk
    // reaches the sentinel row
    std::vector<int64_t> rows((size_t)L), dst((size_t)L), got((size_t)L);
    for (int64_t r = 0; r < L; r++) rows[(size_t)r] = dst[(size_t)r] = r;
    for (int drop = 0; drop <= 1; drop++) {
        std::fill(got.begin(), got.end(), -7);   // each run must write every destination itself
        cmp.tsa_resolve_batch(rows.data(), dst.data(), L, got.data(), drop);
        for (int64_t r = 0; r < L; r++) {
            int64_t pos = r, v = 0, off = 0;
            while (dflt.call_one_step(pos, v, off, drop) == 0) pos = v;
            REQUIRE(got[(size_t)r] == v);
        }
    }
}

std::string tsa_file(const std::string &prefix) {
    char path[PATH_MAX];
    REQUIRE(FMI_search::tsa_path(path, sizeof(path), prefix.c_str()));
    return path;
}

void copy_file(const std::string &from, const std::string &to) {
    FILE *in = fopen(from.c_str(), "rb");
    REQUIRE(in != NULL);
    FILE *out = fopen(to.c_str(), "wb");
    REQUIRE(out != NULL);
    char buf[1 << 16];
    size_t got;
    while ((got = fread(buf, 1, sizeof(buf), in)) > 0) REQUIRE(fwrite(buf, 1, got, out) == got);
    fclose(in);
    REQUIRE(fclose(out) == 0);
}

// tsa_open_checked of `<prefix>.tsa16` against the index at prefix (no load, no exit):
// the descriptor (closed here) or -1, and *why.
int open_checked(const std::string &prefix, const char **why) {
    const std::string cp = prefix + ".bwt.2bit.64";
    const int cfd = open(cp.c_str(), O_RDONLY);
    REQUIRE(cfd >= 0);
    int64_t hdr[6], sent = -1;
    REQUIRE(pread(cfd, hdr, sizeof hdr, 0) == (ssize_t)sizeof hdr);
    struct stat st;
    REQUIRE(fstat(cfd, &st) == 0);
    const int64_t len = hdr[0];
    const int compx = (int)detect_sa_compx(cfd, (int64_t)st.st_size, len, 3);
    REQUIRE(compx >= 0);
    REQUIRE(pread(cfd, &sent, sizeof sent, (off_t)fmi_bwt2bit_layout(len, compx).off_sentinel) == (ssize_t)sizeof sent);
    int64_t n_marked = 0;
    const int fd = FMI_search::tsa_open_checked(prefix.c_str(), cfd, (int64_t)st.st_size, len, sent, &n_marked, why);
    close(cfd);
    if (fd >= 0) close(fd);
    return fd;
}

// N-free contigs that start and end in telomere-like repeats, so their order changes
// the text but not its size or base counts.
std::vector<bwa_tests::Contig> telomere_contigs(std::mt19937 &rng, const std::vector<int> &order) {
    std::string head, tail;
    for (int i = 0; i < 50; i++) { head += "CCCTAA"; tail += "TTAGGG"; }
    std::vector<std::string> body;
    for (int c = 0; c < 3; c++) body.push_back(head + bwa_tests::random_acgt(rng, 2000 + 300 * (size_t)c) + tail);
    std::vector<bwa_tests::Contig> out;
    for (int c : order) out.push_back({"c" + std::to_string(c + 1), body[(size_t)c]});
    return out;
}

}  // namespace

TEST_CASE("paired counts (--low-memory): every occurrence query matches the file's checkpoints"
          * doctest::test_suite("unit/fmi")) {
    std::mt19937 rng(20261122);
    bwa_tests::TempIndex base({{"p1", bwa_tests::random_acgt(rng, 3001)},
                               {"p2", bwa_tests::random_acgt(rng, 1517)},
                               {"p3", bwa_tests::random_acgt(rng, 2203)}});
    const std::vector<CP_OCC> cp = cp_file_records(base.prefix().c_str(), base.fmi()->reference_seq_len);
    std::unique_ptr<FMI_search> f = load_paired(base.prefix());
    check_index(*f, cp);
    // An odd number of the file's records: the paired table holds one more, the last
    // pair's zeroed second record, and its size counts it.
    REQUIRE(cp.size() % 2 == 1);
    CHECK(f->cp_occ_size_bytes() == (int64_t)(cp.size() + 1) * (int64_t)sizeof(CP_OCC_PLANES));
    CHECK(f->cp_occ_size_bytes() == 2 * FMI_search::tsa_pairs_for(f->reference_seq_len) * (int64_t)sizeof(CP_OCC_PLANES));
    std::unique_ptr<FMI_search> dflt = load_layout(base.prefix(), /*compact=*/false);
    check_sa_parity(*dflt, *f);
}

namespace {

// The paired load's stored middle counts, checked against a brute-force count of the
// BWT itself. Each pair's first record b must hold the counts at row 64 * (b + 1): the
// file's count of each base in the rows before it (the file's counts leave the sentinel
// out), plus, as the planes read record b, the sentinel as an A when it is in b and the
// padding rows past the last one as A. The oracle counts the rows one by one from the
// file's one-hot bits (cp_file_base) and never reads a stored count, so it is
// independent of the converter's popcount arithmetic. Where the pair has a second
// record, the oracle without b's sentinel must also equal that record's file
// checkpoint, which checks the oracle itself. Then every count, step and SA resolution
// against the file's checkpoints. Returns the sentinel's record.
int64_t check_paired_mid_counts(const std::string &prefix, int64_t sent, const std::vector<CP_OCC> &cp) {
    std::unique_ptr<FMI_search> f = load_paired(prefix);
    const int64_t L = f->reference_seq_len;
    REQUIRE(f->sentinel_index == sent);
    int64_t brute[4] = {0, 0, 0, 0};   // the rows so far, the sentinel left out
    for (size_t b = 0; b < cp.size(); b++) {
        for (int64_t r = (int64_t)b * CP_BLOCK_SIZE; r < (int64_t)(b + 1) * CP_BLOCK_SIZE; r++) {
            if (r == sent) continue;
            const int base = r >= L ? 0 : cp_file_base(cp, r);   // padding: A
            REQUIRE(base < 4);
            brute[base]++;
        }
        if (b & 1) continue;
        CAPTURE(b);
        if (b + 1 < cp.size())
            for (int k = 0; k < 4; k++) REQUIRE(brute[k] == cp[b + 1].cp_count[k]);
        const int64_t sent_here = (sent >> CP_SHIFT) == (int64_t)b ? 1 : 0;
        const CP_OCC_PLANES &e = f->cp_planes[b];
        for (int k = 0; k < 4; k++) REQUIRE((int64_t)e.cp_count[k] == brute[k] + (k == 0 ? sent_here : 0));
    }
    check_index(*f, cp);
    std::unique_ptr<FMI_search> dflt = load_layout(prefix, /*compact=*/false);
    check_sa_parity(*dflt, *f);
    return sent >> CP_SHIFT;
}

}  // namespace

TEST_CASE("paired counts (--low-memory): each pair holds its middle row's counts, and every row's count "
          "matches the file's checkpoints with the sentinel in either half of its pair"
          * doctest::test_suite("unit/fmi")) {
    // A count at a row in a pair's first record subtracts that record's rows from the
    // row on; one in the second adds the rows before it (FMI_search::cp_mid_mask). The
    // sentinel reads as an A in the planes, so the pair holding it is checked with the
    // sentinel in each record, and on indexes with an odd record count (the last pair
    // has no second record) and an even one. The sentinel's half is drawn at random;
    // the record count's parity is set by the lengths (reference_seq_len is
    // 2 * (n1 + n2) + 1, and 32 more bases are one more record), alternating per try.
    std::mt19937 rng(20261215);
    bool seen_half[2] = {false, false}, seen_parity[2] = {false, false};
    for (int tries = 0; tries < 64 && !(seen_half[0] && seen_half[1] && seen_parity[0] && seen_parity[1]);
         tries++) {
        const size_t n1 = 900 + rng() % 2500;
        size_t n2 = 300 + rng() % 1500;
        const int want_odd = tries & 1;
        if (((((2 * (n1 + n2) + 1) >> CP_SHIFT) + 1) & 1) != (size_t)want_odd) n2 += CP_BLOCK_SIZE / 2;
        bwa_tests::TempIndex base({{"m1", bwa_tests::random_acgt(rng, n1)},
                                   {"m2", bwa_tests::random_acgt(rng, n2)}});
        const int64_t sent = base.fmi()->sentinel_index;
        const int half = (int)((sent >> CP_SHIFT) & 1);
        const std::vector<CP_OCC> cp = cp_file_records(base.prefix().c_str(), base.fmi()->reference_seq_len);
        const int odd = (int)(cp.size() & 1);
        if (seen_half[half] && seen_parity[odd]) continue;
        seen_half[half] = true;
        seen_parity[odd] = true;
        CAPTURE(sent);
        CAPTURE(half);
        CAPTURE(cp.size());
        check_paired_mid_counts(base.prefix(), sent, cp);
    }
    REQUIRE(seen_half[0]);
    REQUIRE(seen_half[1]);
    REQUIRE(seen_parity[0]);
    REQUIRE(seen_parity[1]);
}

TEST_CASE("paired counts (--low-memory): the sentinel in the index's final pair, its trailing unpaired "
          "record included" * doctest::test_suite("unit/fmi")) {
    // The sentinel's row is the rank of the whole text among its suffixes. A text that
    // opens with a run of T longer than any other is the greatest suffix, so the
    // sentinel is the last row, L - 1, in the last record (L = 2 * (n1 + n2) + 1 is odd,
    // so that record holds rows). With an odd record count that record is the lone,
    // trailing one, whose middle counts the converter sums from its planes over the
    // padding; with an even count it is the final pair's second record. A run of
    // 40 + d T's elsewhere puts d greater suffixes above the text (and one more if its
    // T^40 tail sorts above the text's), and with L = 64k + 1, k odd, the last record
    // holds only row L - 1, so the sentinel is in the final pair's first record.
    std::mt19937 rng(20261216);
    const std::string lead(40, 'T');
    struct Placement { size_t n1, n2; bool inner_run; int64_t back; bool odd; };
    // back: the sentinel's record counted from the last (0: the last record)
    const Placement cases[] = {
        {1200, 670, false, 0, true},    // L = 3741: 59 records, the sentinel in the lone last one
        {1200, 703, false, 0, false},   // L = 3807: 60 records, the sentinel in the final pair's second
        {1100, 788, true, 1, false},    // L = 3777 = 64 * 59 + 1: 60 records, in the final pair's first
    };
    for (const Placement &pc : cases) {
        std::string c1 = lead + bwa_tests::random_acgt(rng, pc.n1 - lead.size());
        std::string c2 = bwa_tests::random_acgt(rng, pc.n2);
        if (pc.inner_run) c2.replace(pc.n2 / 2, 50, std::string(50, 'T'));
        bwa_tests::TempIndex base({{"f1", c1}, {"f2", c2}});
        const int64_t L = base.fmi()->reference_seq_len, sent = base.fmi()->sentinel_index;
        const std::vector<CP_OCC> cp = cp_file_records(base.prefix().c_str(), L);
        CAPTURE(L);
        CAPTURE(sent);
        CAPTURE(cp.size());
        REQUIRE((int64_t)cp.size() == (L >> CP_SHIFT) + 1);
        REQUIRE((cp.size() & 1) == (pc.odd ? 1u : 0u));
        const int64_t rec = check_paired_mid_counts(base.prefix(), sent, cp);
        REQUIRE(rec == (int64_t)cp.size() - 1 - pc.back);
        if (!pc.inner_run) REQUIRE(sent == L - 1);
    }
}

TEST_CASE("text-sampled SA: every row resolves as the row samples do, and loads back from <prefix>.tsa16"
          * doctest::test_suite("unit/fmi")) {
    std::mt19937 rng(20261120);
    bwa_tests::TempIndex base({{"t1", bwa_tests::random_acgt(rng, 2711)},
                               {"t2", bwa_tests::random_acgt(rng, 1303)},
                               {"t3", bwa_tests::random_acgt(rng, 1001)}});
    std::unique_ptr<FMI_search> dflt = load_layout(base.prefix(), /*compact=*/false);
    {
        std::unique_ptr<FMI_search> cmp = load_paired(base.prefix());
        check_tsa(*dflt, *cmp);
        REQUIRE(cmp->tsa_write(tsa_file(base.prefix()).c_str()) == 0);
    }
    {
        // --low-memory: from the file, the row samples not loaded at all
        std::unique_ptr<FMI_search> f(new FMI_search(base.prefix().c_str()));
        f->set_low_memory(true);
        REQUIRE(f->compact_occ());
        f->load_index(/*load_pac=*/false, /*n_threads=*/2, /*build_seed_jump=*/false);
        REQUIRE(f->tsa_active());
        REQUIRE(f->cp_pair);
        REQUIRE(f->sa_ls_word == NULL);
        for (int64_t r = 0; r < dflt->reference_seq_len; r++)
            REQUIRE(f->get_sa_entry_compressed(r) == dflt->get_sa_entry_compressed(r));
    }
    {
        // --compact-occ alone keeps the 64-row counts and the row samples, file or not
        std::unique_ptr<FMI_search> c = load_layout(base.prefix(), /*compact=*/true);
        CHECK_FALSE(c->cp_pair);
        CHECK_FALSE(c->tsa_active());
        CHECK(c->sa_ls_word != NULL);
    }
}

TEST_CASE("text-sampled SA: the per-stride sentinel threshold at another row-sample rate"
          * doctest::test_suite("unit/fmi")) {
    // A row sample every 32 rows (sa_compx 5): the --compat=bwa-mem2 threshold the
    // resolvers use is that stride's, and both call_one_step and the batch resolver
    // match the default layout's walk under drop 0 and 1.
    std::mt19937 rng(20261128);
    bwa_tests::TempIndex base({{"u1", bwa_tests::random_acgt(rng, 2203)},
                               {"u2", bwa_tests::random_acgt(rng, 1709)}}, /*sa_compx=*/5);
    std::unique_ptr<FMI_search> dflt = load_layout(base.prefix(), /*compact=*/false);
    REQUIRE(dflt->sa_compx == 5);
    std::unique_ptr<FMI_search> cmp = load_paired(base.prefix());
    check_tsa(*dflt, *cmp);
}

TEST_CASE("text-sampled SA: a sidecar of another reference text is refused"
          * doctest::test_suite("unit/fmi")) {
    // The file is bound to the text (the .pac hash), not only to a sample of the BWT's
    // checkpoints. Without a fork or an exit: tsa_open_checked's reason is checked.
    std::mt19937 rng(20261129);
    std::mt19937 rng_b = rng;   // the same contigs, for the reordered index
    bwa_tests::TempIndex a(telomere_contigs(rng, {0, 1, 2}));
    {
        std::unique_ptr<FMI_search> b = load_paired(a.prefix());
        REQUIRE(b->tsa_build(2) > 0);
        REQUIRE(b->tsa_write(tsa_file(a.prefix()).c_str()) == 0);
    }
    const char *why = NULL;
    REQUIRE(open_checked(a.prefix(), &why) >= 0);

    // (1) The same index files with one byte of the reference text changed: the
    // checkpoints (and so the old fingerprint) are untouched, only the .pac differs.
    bwa_tests::TempDir dir{"tsa16_text"};
    const std::string c = dir.file("copy.fa");
    for (const char *e : {".amb", ".ann", ".bwt.2bit.64", ".pac", ".tsa16"}) copy_file(a.prefix() + e, c + e);
    REQUIRE(open_checked(c, &why) >= 0);   // an exact copy is accepted
    {
        FILE *fp = fopen((c + ".pac").c_str(), "r+b");
        REQUIRE(fp != NULL);
        REQUIRE(fseek(fp, 100, SEEK_SET) == 0);
        const int b = fgetc(fp);
        REQUIRE(b != EOF);
        REQUIRE(fseek(fp, 100, SEEK_SET) == 0);
        REQUIRE(fputc(b ^ 0x5a, fp) != EOF);
        REQUIRE(fclose(fp) == 0);
    }
    why = NULL;
    CHECK(open_checked(c, &why) < 0);
    REQUIRE(why != NULL);
    CHECK(std::string(why).find("another reference text") != std::string::npos);

    // (2) Another index of the same contigs in another order: same size and base
    // counts, another text. Its own sidecar is accepted, the first index's is not (on
    // indexes this small the checkpoint fingerprint or the sentinel row already tells
    // them apart; case (1) is the one only the .pac hash catches).
    bwa_tests::TempIndex r(telomere_contigs(rng_b, {0, 2, 1}));
    CHECK(r.fmi()->reference_seq_len == a.fmi()->reference_seq_len);
    for (int k = 0; k < 5; k++) CHECK(r.fmi()->count[k] == a.fmi()->count[k]);
    {
        std::unique_ptr<FMI_search> b = load_paired(r.prefix());
        REQUIRE(b->tsa_build(2) > 0);
        REQUIRE(b->tsa_write(tsa_file(r.prefix()).c_str()) == 0);
    }
    REQUIRE(open_checked(r.prefix(), &why) >= 0);
    copy_file(tsa_file(a.prefix()), tsa_file(r.prefix()));
    why = NULL;
    CHECK(open_checked(r.prefix(), &why) < 0);
    REQUIRE(why != NULL);
    CAPTURE(why);
    CHECK((std::string(why).find("stale") != std::string::npos ||
           std::string(why).find("another index") != std::string::npos));

    // (3) The index's .pac missing: the index is incomplete, not the sidecar.
    std::remove((c + ".pac").c_str());
    why = NULL;
    CHECK(open_checked(c, &why) < 0);
    CHECK(why == FMI_search::kTsaWhyPacUnreadable);
}

namespace {
// Open, check and read `<prefix>.tsa16` into scratch buffers, as a load would: true
// when every check passes (*why names the open's refusal; a read refusal prints).
// bump_vmin >= 0: the read is handed that threshold changed (vmin[bump_vmin] ^ 1),
// as if the header had changed between the open's read of it and the payload check.
bool read_checked(const FMI_search &f, const std::string &prefix, const char **why, int bump_vmin = -1) {
    const std::string cp = prefix + ".bwt.2bit.64";
    const int cfd = open(cp.c_str(), O_RDONLY);
    REQUIRE(cfd >= 0);
    struct stat st;
    REQUIRE(fstat(cfd, &st) == 0);
    int64_t n_marked = 0, vmin[7] = {0};
    uint64_t payload = 0;
    const int tfd = FMI_search::tsa_open_checked(prefix.c_str(), cfd, (int64_t)st.st_size, f.reference_seq_len,
                                                 f.sentinel_index, &n_marked, why, vmin, 2, &payload);
    close(cfd);
    if (tfd < 0) return false;
    if (bump_vmin >= 0) vmin[bump_vmin] ^= 1;
    const int64_t n_pairs = FMI_search::tsa_pairs_for(f.reference_seq_len);
    // CP_OCC_PLANES is 32-byte aligned, which std::vector does not honour under
    // C++14 (no aligned operator new): gcc fills its records with aligned 32-byte
    // stores, which fault on a buffer 16 bytes off. Allocate it as load_index does.
    struct MmFree { void operator()(void *p) const { _mm_free(p); } };
    const size_t n_rec = (size_t)(2 * n_pairs);
    std::unique_ptr<CP_OCC_PLANES, MmFree> planes((CP_OCC_PLANES *)_mm_malloc(n_rec * sizeof(CP_OCC_PLANES), 64));
    REQUIRE(planes != nullptr);
    memset(planes.get(), 0, n_rec * sizeof(CP_OCC_PLANES));
    std::vector<uint32_t> rank_dir((size_t)n_pairs), val((size_t)n_marked);
    const bool ok = FMI_search::tsa_read_into(tfd, prefix.c_str(), planes.get(), rank_dir.data(), val.data(),
                                              n_pairs, n_marked, vmin, 2, payload);
    close(tfd);
    return ok;
}

// Overwrite `n` bytes at `off` of `path` (off < 0: from the end).
void poke(const std::string &path, long off, const void *bytes, size_t n) {
    FILE *fp = fopen(path.c_str(), "r+b");
    REQUIRE(fp != NULL);
    REQUIRE(fseek(fp, off, off < 0 ? SEEK_END : SEEK_SET) == 0);
    REQUIRE(fwrite(bytes, 1, n, fp) == n);
    REQUIRE(fclose(fp) == 0);
}
void peek(const std::string &path, long off, void *bytes, size_t n) {
    FILE *fp = fopen(path.c_str(), "rb");
    REQUIRE(fp != NULL);
    REQUIRE(fseek(fp, off, off < 0 ? SEEK_END : SEEK_SET) == 0);
    REQUIRE(fread(bytes, 1, n, fp) == n);
    fclose(fp);
}
}  // namespace

TEST_CASE("text-sampled SA: a corrupted sidecar is refused when it is read"
          * doctest::test_suite("unit/fmi")) {
    // Every refusal here is a returned reason or a false read (no load, no exit). The
    // header and sizes still match in each case, so it is the read that must refuse.
    std::mt19937 rng(20261201);
    bwa_tests::TempIndex a({{"v1", bwa_tests::random_acgt(rng, 2411)}, {"v2", bwa_tests::random_acgt(rng, 1607)}});
    const std::string tsa = tsa_file(a.prefix());
    int64_t n_marked = 0;
    auto rebuild = [&] {
        std::unique_ptr<FMI_search> b = load_paired(a.prefix());
        n_marked = b->tsa_build(2);
        REQUIRE(n_marked > 1);
        REQUIRE(b->tsa_write(tsa.c_str()) == 0);
    };
    const char *why = NULL;
    rebuild();
    REQUIRE(read_checked(*a.fmi(), a.prefix(), &why));

    // a value at the first out-of-range value (n_marked): refused by the range check
    const uint32_t edge = (uint32_t)n_marked;
    poke(tsa, -4, &edge, 4);
    CHECK_FALSE(read_checked(*a.fmi(), a.prefix(), &why));
    rebuild();
    // a value moved to another value in range: only the payload hash can tell
    uint32_t v = 0;
    peek(tsa, -4, &v, 4);
    const uint32_t other = v == 0 ? 1u : v - 1;
    poke(tsa, -4, &other, 4);
    CHECK_FALSE(read_checked(*a.fmi(), a.prefix(), &why));
    rebuild();
    // two mark bits moved within a word (same count): the payload hash again
    uint64_t w = 0;
    peek(tsa, 128, &w, 8);
    REQUIRE(w != 0);
    const int hi = 63 - __builtin_clzll(w);
    uint64_t moved = w;
    for (int b = 0; b < 64; b++)
        if (!((w >> b) & 1)) { moved = (w & ~(1ull << hi)) | (1ull << b); break; }
    REQUIRE(moved != w);
    poke(tsa, 128, &moved, 8);
    CHECK_FALSE(read_checked(*a.fmi(), a.prefix(), &why));
    rebuild();
    // a --compat=bwa-mem2 threshold (vmin[c], header bytes 64 + 8c) moved to another
    // in-range value: the range check passes, so only the payload hash can tell
    for (int c = 0; c < 7; c++) {
        int64_t vm = 0;
        peek(tsa, 64 + 8 * c, &vm, 8);
        const int64_t moved_vm = vm == 0 ? 1 : vm - 1;
        poke(tsa, 64 + 8 * c, &moved_vm, 8);
        CAPTURE(c);
        CHECK_FALSE(read_checked(*a.fmi(), a.prefix(), &why));
        poke(tsa, 64 + 8 * c, &vm, 8);
        REQUIRE(read_checked(*a.fmi(), a.prefix(), &why));
        // the threshold the reader installs is the one the payload hash covers: one that
        // differs from the file's (a header rewritten between the open and the read) is
        // refused, rather than the hash being taken over a second read of the header
        CHECK_FALSE(read_checked(*a.fmi(), a.prefix(), &why, c));
    }
    // a header fingerprint of 0 against a .bwt.2bit.64 that cannot be read (the
    // fingerprint's failure value is 0): refused, not taken as a match
    {
        const uint64_t zero = 0;
        poke(tsa, 48, &zero, 8);   // the header's fingerprint field
        int64_t n_marked2 = 0;
        why = NULL;
        const int fd = FMI_search::tsa_open_checked(a.prefix().c_str(), /*cp_fd=*/-1, /*cp_file_size=*/1 << 20,
                                                    a.fmi()->reference_seq_len, a.fmi()->sentinel_index,
                                                    &n_marked2, &why, NULL, 1, NULL, /*check_text=*/false);
        if (fd >= 0) close(fd);
        CHECK(fd < 0);
        REQUIRE(why != NULL);
        CHECK(std::string(why).find("could not be read") != std::string::npos);
    }
    rebuild();
    // a file of an earlier format version (1, 2 or 3) is refused as unsupported
    for (uint32_t version : {1u, 2u, 3u}) {
        poke(tsa, 8, &version, 4);
        why = NULL;
        CHECK_FALSE(read_checked(*a.fmi(), a.prefix(), &why));
        REQUIRE(why != NULL);
        CHECK(std::string(why).find("version is not supported") != std::string::npos);
    }
}

TEST_CASE("text-sampled SA: a sidecar is not published for index files that changed while it was built"
          * doctest::test_suite("unit/fmi")) {
    // tsa16 takes the index files' identity before the load and passes it to
    // tsa_write, which checks the files again before the rename: a rebuild in
    // between (here one byte of the .pac) must leave no sidecar behind.
    std::mt19937 rng(20261203);
    bwa_tests::TempIndex a({{"x1", bwa_tests::random_acgt(rng, 2003)}, {"x2", bwa_tests::random_acgt(rng, 1409)}});
    bwa_tests::TempDir dir{"tsa16_changed"};
    const std::string c = dir.file("copy.fa");
    for (const char *e : {".amb", ".ann", ".bwt.2bit.64", ".pac"}) copy_file(a.prefix() + e, c + e);
    uint64_t fp = 0, ph = 0;
    REQUIRE(FMI_search::tsa_index_identity(c.c_str(), 2, &fp, &ph));
    CHECK(fp != 0);
    CHECK(ph != 0);
    std::unique_ptr<FMI_search> b = load_paired(c);
    REQUIRE(b->tsa_build(2) > 0);
    const std::string tsa = tsa_file(c);
    // unchanged files: published with that identity
    REQUIRE(b->tsa_write(tsa.c_str(), 2, fp, ph) == 0);
    const char *why = NULL;
    CHECK(open_checked(c, &why) >= 0);
    std::remove(tsa.c_str());
    // the .pac changed after the identity was taken: nothing published
    uint8_t byte = 0;
    peek(c + ".pac", 100, &byte, 1);
    byte ^= 0x5a;
    poke(c + ".pac", 100, &byte, 1);
    CHECK(b->tsa_write(tsa.c_str(), 2, fp, ph) == -2);
    struct stat st;
    CHECK(stat(tsa.c_str(), &st) != 0);
}

TEST_CASE("text-sampled SA: samples built from damaged row samples are not published"
          * doctest::test_suite("unit/fmi")) {
    // Every row a row sample (sa_compx 0): one sample of a multiple of 16 stored one
    // higher leaves that value's row unmarked, so the build has one mark too few, which
    // every read refuses. tsa_write must refuse it before writing, leaving the existing
    // (good) sidecar as it was.
    std::mt19937 rng(20261205);
    bwa_tests::TempIndex a({{"z1", bwa_tests::random_acgt(rng, 1709)}, {"z2", bwa_tests::random_acgt(rng, 1103)}},
                           /*sa_compx=*/0);
    const std::string tsa = tsa_file(a.prefix());
    {
        std::unique_ptr<FMI_search> b = load_paired(a.prefix());
        REQUIRE(b->tsa_build(2) > 0);
        REQUIRE(b->tsa_write(tsa.c_str()) == 0);
    }
    const auto slurp = [](const std::string &path) {
        FILE *fp = fopen(path.c_str(), "rb");
        REQUIRE(fp != NULL);
        std::string bytes;
        char buf[1 << 14];
        size_t got;
        while ((got = fread(buf, 1, sizeof buf, fp)) > 0) bytes.append(buf, got);
        fclose(fp);
        return bytes;
    };
    const std::string good = slurp(tsa);
    std::unique_ptr<FMI_search> d = load_paired(a.prefix());
    REQUIRE(d->sa_compx == 0);
    int64_t row = -1;
    // every row is a sample, and the values are below 2^32: the low words are the values
    for (int64_t r = 0; r < d->reference_seq_len && row < 0; r++)
        if (d->sa_ls_word[r] == 32) row = r;
    REQUIRE(row >= 0);
    REQUIRE(d->get_sa_entry_compressed(row) == 32);
    d->sa_ls_word[row] += 1;   // 32 -> 33
    REQUIRE(d->get_sa_entry_compressed(row) == 33);
    const int64_t want = ((d->reference_seq_len - 1) >> TSA_SHIFT) + 1;
    REQUIRE(d->tsa_build(2) == want - 1);
    CHECK(d->tsa_write(tsa.c_str()) == -3);
    CHECK(slurp(tsa) == good);
    const char *why = NULL;
    CHECK(open_checked(a.prefix(), &why) >= 0);
    // the same sample stored as 16: the row of 16 is marked twice over, the row of 32
    // not at all, so the mark count, the sentinel and the value range all pass, and
    // only the repeated value (a value set that is not 0 .. marks - 1) tells
    {
        std::unique_ptr<FMI_search> e = load_paired(a.prefix());
        e->sa_ls_word[row] = 16;   // 32 -> 16
        REQUIRE(e->get_sa_entry_compressed(row) == 16);
        REQUIRE(e->tsa_build(2) == want);
        CHECK(e->tsa_write(tsa.c_str()) == -3);
        CHECK(slurp(tsa) == good);
    }
    // the sentinel's sample stored as 1: nothing marks the sentinel row, so a walk
    // reaching it would never end; tsa_verify refuses before walking, and its walks
    // stop after 15 steps
    {
        std::unique_ptr<FMI_search> e = load_paired(a.prefix());
        const int64_t sent = e->sentinel_index;
        REQUIRE(e->sa_ls_word[sent] == 0);
        e->sa_ls_word[sent] = 1;
        REQUIRE(e->tsa_build(2) == want - 1);
        CHECK(e->tsa_verify(2) > 0);
        CHECK(e->tsa_write(tsa.c_str()) == -3);
        CHECK(slurp(tsa) == good);
    }
    // the smallest index (one base and its complement, rows $, AT$, T$): with the
    // sentinel's sample stored as 1 there is no mark at all, and LF from the sentinel
    // row stays on it, so an unbounded walk from it never ends
    {
        bwa_tests::TempIndex one({{"one", "A"}}, /*sa_compx=*/0);
        std::unique_ptr<FMI_search> e = load_paired(one.prefix());
        REQUIRE(e->reference_seq_len == 3);
        const int64_t sent = e->sentinel_index;
        REQUIRE(e->sa_ls_word[sent] == 0);
        e->sa_ls_word[sent] = 1;
        REQUIRE(e->tsa_build(2) == 0);
        CHECK(e->tsa_verify(2) > 0);
    }
}

TEST_CASE("--low-memory: a sidecar cut short after its check fails the read without exiting"
          * doctest::test_suite("unit/fmi")) {
    // The shm stager rolls a partly written segment back only when tsa_read_into
    // returns false, so a failed read of the values must return, not exit the process.
    // In a child: a regression would end it (exit status 1) rather than return false.
    std::mt19937 rng(20261204);
    bwa_tests::TempIndex a({{"y1", bwa_tests::random_acgt(rng, 2309)}, {"y2", bwa_tests::random_acgt(rng, 1201)}});
    const std::string tsa = tsa_file(a.prefix());
    {
        std::unique_ptr<FMI_search> b = load_paired(a.prefix());
        REQUIRE(b->tsa_build(2) > 0);
        REQUIRE(b->tsa_write(tsa.c_str()) == 0);
    }
    bwa_tests::TempDir dir{"tsa16_short"};
    const std::string err = dir.file("err");
    const FMI_search &f = *a.fmi();
    const std::string prefix = a.prefix();
    const int status = bwa_tests::run_in_child(
        [&] {
            const std::string cp = prefix + ".bwt.2bit.64";
            const int cfd = open(cp.c_str(), O_RDONLY);
            struct stat st;
            if (cfd < 0 || fstat(cfd, &st) != 0) _exit(20);
            int64_t n_marked = 0, vmin[7] = {0};
            uint64_t payload = 0;
            const char *why = NULL;
            const int tfd = FMI_search::tsa_open_checked(prefix.c_str(), cfd, (int64_t)st.st_size,
                                                         f.reference_seq_len, f.sentinel_index, &n_marked, &why,
                                                         vmin, 2, &payload);
            close(cfd);
            if (tfd < 0) _exit(21);
            // the values cut short after the open's size check: the header, the marks
            // and one value left, so the marks read (and match the header) and the
            // values read fails
            const int64_t n_pairs = FMI_search::tsa_pairs_for(f.reference_seq_len);
            if (truncate(tsa.c_str(), (off_t)(128 + n_pairs * 16 + 4)) != 0) _exit(22);
            const size_t n_rec = (size_t)(2 * n_pairs);
            CP_OCC_PLANES *planes = (CP_OCC_PLANES *)_mm_malloc(n_rec * sizeof(CP_OCC_PLANES), 64);
            if (planes == NULL) _exit(23);
            memset(planes, 0, n_rec * sizeof(CP_OCC_PLANES));
            std::vector<uint32_t> rank_dir((size_t)n_pairs), val((size_t)n_marked);
            const bool ok = FMI_search::tsa_read_into(tfd, prefix.c_str(), planes, rank_dir.data(), val.data(),
                                                      n_pairs, n_marked, vmin, 2, payload);
            _exit(ok ? 30 : 31);
        },
        err.c_str());
    CHECK(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 31);
    CHECK(dir.read("err").find("ERROR") != std::string::npos);
}

TEST_CASE("text-sampled SA: tsa_index_ok reads the index's limits from its header"
          * doctest::test_suite("unit/fmi")) {
    bwa_tests::TempDir dir{"tsa_ok"};
    auto header = [&](const std::string &name, int64_t len, std::array<int64_t, 5> raw) {
        const std::string p = dir.file(name);
        FILE *fp = fopen((p + ".bwt.2bit.64").c_str(), "wb");
        REQUIRE(fp != NULL);
        REQUIRE(fwrite(&len, 8, 1, fp) == 1);
        REQUIRE(fwrite(raw.data(), 8, 5, fp) == 5);
        REQUIRE(fclose(fp) == 0);
        return p;
    };
    const char *why = NULL;
    const int64_t big = (int64_t)5 << 32;   // a base 2^32 times or more: span-relative counts
    CHECK(FMI_search::tsa_index_ok(header("narrow", 1000, {0, 250, 500, 750, 999}).c_str(), &why) == 0);
    CHECK(FMI_search::tsa_index_ok(header("wide", 2 * big, {0, big + 10, big + 20, big + 30, 2 * big - 1}).c_str(),
                                   &why) == 1);
    CHECK(std::string(why).find("2^32") != std::string::npos);
    const int64_t rows = ((int64_t)1 << 36) + 64;
    CHECK(FMI_search::tsa_index_ok(header("rows", rows, {0, 1, 2, 3, rows - 1}).c_str(), &why) == 1);
    CHECK(std::string(why).find("2^36") != std::string::npos);
    // corrupt counts (decreasing, or past the row count) are a corrupt header, not "too large"
    CHECK(FMI_search::tsa_index_ok(header("bad", 1000, {0, 500, 400, 750, 999}).c_str(), &why) == -1);
    CHECK(FMI_search::tsa_index_ok(header("past", 1000, {0, 1, 2, 3, INT64_MAX}).c_str(), &why) == -1);
    CHECK(std::string(why).find("corrupt") != std::string::npos);
    // in bounds and non-decreasing, but the last count short of len - 1: load_index
    // refuses it (count[4] != reference_seq_len - 1), so it is corrupt here too
    why = NULL;
    CHECK(FMI_search::tsa_index_ok(header("short", 1000, {0, 25, 50, 75, 998}).c_str(), &why) == -1);
    REQUIRE(why != NULL);
    CHECK(std::string(why).find("corrupt") != std::string::npos);
    CHECK(FMI_search::tsa_index_ok(dir.file("none").c_str(), &why) == -1);
}

namespace {

// Runs `bwa-mem3 <cmd> <args>` in this process (cmd_main is bwa_index or main_tsa16)
// and returns its status, with what it wrote to stderr in *err. getopt keeps its state
// across calls, so it is reset first.
int run_cli(int (*cmd_main)(int, char **), std::vector<std::string> args, std::string *err) {
    std::vector<char *> argv;
    for (auto &a : args) argv.push_back(&a[0]);
    argv.push_back(nullptr);
#if defined(__GLIBC__)
    optind = 0;
#else
    optreset = 1;
    optind = 1;
#endif
    bwa_tests::StderrCapture cap;
    const int rc = cmd_main((int)args.size(), argv.data());
    fflush(stderr);
    *err = cap.text();
    return rc;
}

// Whether `err` tells the user to resample the index at `prefix` to one row in 16.
bool advises_resample(const std::string &err, const std::string &prefix) {
    return err.find("`bwa-mem3 re-sa -u 4 " + prefix + "`") != std::string::npos;
}

// Checks a refusal's advice for the index at `prefix`, whose rate (shift sa_compx) the
// command could read: --compact-occ, with the resample command only for an index denser
// than one row in 16, and that index's own rate named otherwise.
void check_advice(const std::string &err, const std::string &prefix, int sa_compx) {
    CAPTURE(err);
    CHECK(err.find("--compact-occ") != std::string::npos);
    CHECK(advises_resample(err, prefix) == (sa_compx < 4));
    CHECK((err.find("already sampled 1 row in " + std::to_string(1 << sa_compx)) != std::string::npos) ==
          (sa_compx >= 4));
    CHECK(err.find("(if its suffix array") == std::string::npos);   // the unknown-rate wording
}

}  // namespace

TEST_CASE("text-sampled SA: a refusal for a base occurring 2^32 times or more says what to use instead"
          * doctest::test_suite("unit/fmi")) {
    // --low-memory cannot hold an index where a base occurs 2^32 times or more (a
    // human-scale --meth seed index; forced here on a small one). Every command that
    // refuses it for that reason names what saves memory there: --compact-occ, over
    // row samples resampled to one row in 16 with `re-sa -u 4 <the index's prefix>`.
    // An index already sampled that coarsely is told that resampling would not shrink
    // it. An index refused for its row count gets the same advice.
    std::mt19937 rng(20261230);
    const std::vector<bwa_tests::Contig> contigs = {{"a1", bwa_tests::random_acgt(rng, 2503)},
                                                    {"a2", bwa_tests::random_acgt(rng, 1301)}};
    for (const int sa_compx : {3, 4, 5}) {
        CAPTURE(sa_compx);
        bwa_tests::TempIndex t(contigs, sa_compx, /*build_seed_jump=*/false);
        const std::string prefix = t.prefix();
        ForcedWideLayout wide;

        // mem --low-memory: load_index exits
        const std::string log = prefix + ".refusal.log";
        const int status = bwa_tests::run_in_child([&]() {
            FMI_search f(prefix.c_str());
            f.set_compact_occ(true);
            f.set_paired_counts(true);
            f.load_index(/*load_pac=*/false, /*n_threads=*/1, /*build_seed_jump=*/false);
        }, log.c_str());
        CHECK(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        std::string err;
        {
            std::ifstream in(log);
            std::ostringstream text;
            text << in.rdbuf();
            err = text.str();
        }
        CHECK(err.find("--low-memory needs an index where no base occurs 2^32 times or more") != std::string::npos);
        check_advice(err, prefix, sa_compx);

        // shm --low-memory: bwa_shm_compute fails before anything is staged
        {
            bwa_shm_layout_t layout;
            bwa_tests::StderrCapture cap;
            const int computed = bwa_shm_compute(prefix.c_str(), &layout, /*bns_only=*/false, /*target_sa_compx=*/-1,
                                                 /*n_threads=*/1, /*compact=*/true, /*low_memory=*/true);
            err = cap.text();
            CHECK(computed == -1);
            if (computed == 0) bwa_shm_layout_free(&layout);
        }
        CHECK(err.find("stage it without --low-memory") != std::string::npos);
        check_advice(err, prefix, sa_compx);

        // tsa16: refused before the index is loaded
        CHECK(run_cli(main_tsa16, {"tsa16", "-t", "1", prefix}, &err) == 1);
        CHECK(err.find("cannot have a text-sampled suffix array") != std::string::npos);
        check_advice(err, prefix, sa_compx);
    }

    // index --meth --low-memory: the build succeeds, and the warning for each FM-index
    // names that index's own prefix (the seed index's is <prefix>.meth)
    {
        bwa_tests::TempDir dir{"wide_meth"};
        const std::string &path = dir.path();
        const std::string fasta = dir.file(path.substr(path.rfind('/') + 1) + ".fa");   // a basename no staged index has
        dir.write(fasta.substr(fasta.rfind('/') + 1), bwa_tests::fasta_text(contigs));
        ForcedWideLayout wide;
        std::string err;
        REQUIRE(run_cli(bwa_index, {"index", "-t", "1", "--meth", "--low-memory", fasta}, &err) == 0);
        CHECK(err.find("not writing " + fasta + ".meth.tsa16") != std::string::npos);
        CHECK(advises_resample(err, fasta + ".meth"));
        CHECK(advises_resample(err, fasta));
        CHECK(err.find("(if its suffix array") == std::string::npos);
        CHECK(err.find("--compact-occ` are not affected") != std::string::npos);
    }

    // more than 2^36 rows: such an index also has a base 2^32 times or more, so the same
    // advice applies (a header alone here, read as the default rate)
    {
        bwa_tests::TempDir dir{"tsa_rows"};
        const std::string path = dir.path();
        const std::string prefix = dir.file(path.substr(path.rfind('/') + 1));
        const int64_t rows = ((int64_t)1 << 36) + 64;
        const int64_t header[6] = {rows, 0, 1, 2, 3, rows - 1};
        FILE *fp = fopen((prefix + ".bwt.2bit.64").c_str(), "wb");
        REQUIRE(fp != NULL);
        REQUIRE(fwrite(header, 8, 6, fp) == 6);
        REQUIRE(fclose(fp) == 0);
        std::string err;
        CHECK(run_cli(main_tsa16, {"tsa16", "-t", "1", prefix}, &err) == 1);
        CHECK(err.find("2^36") != std::string::npos);
        check_advice(err, prefix, 3);
    }
}

TEST_CASE("SA sample rate: a tag that cannot be read is an error, never the default rate"
          * doctest::test_suite("unit/fmi")) {
    // detect_sa_compx exits, so a non-default index is never loaded at the wrong rate;
    // try_detect_sa_compx reports the same two failures to a caller that only words a
    // message with the rate, which then gives the command with its condition.
    bwa_tests::TempDir dir{"sa_rate_read"};
    dir.write("short", "too short to hold what its caller says");
    const int file = open(dir.file("short").c_str(), O_RDONLY);
    REQUIRE(file >= 0);
    int ends[2];
    REQUIRE(pipe(ends) == 0);

    struct { int fd; int64_t code; const char *message; } const cases[] = {
        {ends[0], -1, "pread failed reading SA-rate tag"},      // pread cannot seek in a pipe
        {file, -2, "unexpected EOF reading SA-rate tag"},       // the size given is past the end
    };
    for (const auto &c : cases) {
        CAPTURE(c.message);
        CHECK(try_detect_sa_compx(c.fd, /*file_size=*/4096, /*ref_seq_len=*/1001, SA_COMPX) == c.code);
        const std::string log = dir.file("exit.log");
        const int status = bwa_tests::run_in_child([&]() { detect_sa_compx(c.fd, 4096, 1001, SA_COMPX); }, log.c_str());
        CHECK(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        std::ifstream in(log);
        std::ostringstream text;
        text << in.rdbuf();
        CHECK(text.str().find(c.message) != std::string::npos);
    }
    close(file);
    close(ends[0]);
    close(ends[1]);

    const std::string advice = FMI_search::wide_low_memory_advice("ref.fa.meth", /*sa_compx=*/-1);
    CHECK(advises_resample(advice, "ref.fa.meth"));
    CHECK(advice.find("(if its suffix array is sampled more densely than 1 row in 16)") != std::string::npos);
    CHECK(advice.find("--compact-occ") != std::string::npos);
}

TEST_CASE("text-sampled SA: the low-memory shm pack, its 64-byte alignment and attach"
          * doctest::test_suite("unit/fmi")) {
    // shm --low-memory's pack (bwa_shm_compute + bwa_shm_pack_into) into memory: a
    // destination 32 bytes off a 64-byte boundary is refused before any write (the
    // paired counts find a record's pair by masking its address), an aligned one packs
    // the LOWMEM layout, and an attach of it resolves every row as the default disk load.
    std::mt19937 rng(20261202);
    bwa_tests::TempIndex t({{"w1", bwa_tests::random_acgt(rng, 2207)}, {"w2", bwa_tests::random_acgt(rng, 1303)}});
    {
        std::unique_ptr<FMI_search> b = load_paired(t.prefix());
        REQUIRE(b->tsa_build(2) > 0);
        REQUIRE(b->tsa_write(tsa_file(t.prefix()).c_str()) == 0);
    }
    bwa_shm_layout_t l;
    REQUIRE(bwa_shm_compute(t.prefix().c_str(), &l, /*bns_only=*/false, /*target_sa_compx=*/-1, /*n_threads=*/2,
                            /*compact=*/true, /*low_memory=*/true) == 0);
    CHECK(l.tsa);
    const uint64_t len = l.total_size;
    uint8_t *storage = NULL;
    REQUIRE(posix_memalign((void **)&storage, 64, len + 64) == 0);
    // refused before any write: the whole allocation still holds its canary
    std::memset(storage, 0xa5, (size_t)len + 64);
    CHECK(bwa_shm_pack_into(&l, storage + 32) == -1);   // 32 mod 64: refused
    CHECK(std::all_of(storage, storage + len + 64, [](uint8_t b) { return b == 0xa5; }));
    REQUIRE(bwa_shm_pack_into(&l, storage) == 0);
    bwa_shm_layout_free(&l);
    CHECK(bwa_shm_segment_layout(storage) == BWA_SHM_CP_LAYOUT_LOWMEM);
    void *m = mmap(NULL, (size_t)len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    REQUIRE(m != MAP_FAILED);
    std::memcpy(m, storage, (size_t)len);
    free(storage);
    std::unique_ptr<FMI_search> dflt = load_layout(t.prefix(), /*compact=*/false);
    FMI_search att(t.prefix().c_str());   // unmaps m when it goes
    att.set_low_memory(true);
    att.load_index_from_shm((uint8_t *)m, (size_t)len, (size_t)len);
    REQUIRE(att.tsa_active());
    CHECK(att.sa_ls_word == NULL);
    for (int64_t r = 0; r < dflt->reference_seq_len; r++)
        REQUIRE(att.get_sa_entry_compressed(r) == dflt->get_sa_entry_compressed(r));
}

TEST_CASE("text-sampled SA: a .pac replaced between the low-memory stage's check and its pack is refused"
          * doctest::test_suite("unit/fmi")) {
    // bwa_shm_compute checks <prefix>.tsa16 against the .pac's hash; bwa_shm_pack_into
    // copies the .pac later. A same-length .pac swapped in between must not be
    // published beside samples of the old text: the pack hashes what it copied.
    std::mt19937 rng(20261206);
    bwa_tests::TempIndex t({{"s1", bwa_tests::random_acgt(rng, 2111)}, {"s2", bwa_tests::random_acgt(rng, 1409)}});
    bwa_tests::TempDir dir{"tsa16_pac_swap"};
    const std::string c = dir.file("copy.fa");
    for (const char *e : {".amb", ".ann", ".bwt.2bit.64", ".pac"}) copy_file(t.prefix() + e, c + e);
    {
        std::unique_ptr<FMI_search> b = load_paired(c);
        REQUIRE(b->tsa_build(2) > 0);
        REQUIRE(b->tsa_write(tsa_file(c).c_str()) == 0);
    }
    auto pack = [&](bool swap) {
        bwa_shm_layout_t l;
        REQUIRE(bwa_shm_compute(c.c_str(), &l, /*bns_only=*/false, /*target_sa_compx=*/-1, /*n_threads=*/2,
                                /*compact=*/true, /*low_memory=*/true) == 0);
        if (swap) {   // one byte of the text, the file's length unchanged
            uint8_t byte = 0;
            peek(c + ".pac", 100, &byte, 1);
            byte ^= 0x5a;
            poke(c + ".pac", 100, &byte, 1);
        }
        uint8_t *storage = NULL;
        REQUIRE(posix_memalign((void **)&storage, 64, l.total_size) == 0);
        const int rc = bwa_shm_pack_into(&l, storage);
        free(storage);
        bwa_shm_layout_free(&l);
        return rc;
    };
    CHECK(pack(/*swap=*/false) == 0);
    CHECK(pack(/*swap=*/true) == -1);
}

TEST_CASE("--low-memory: the layout setters keep one valid state"
          * doctest::test_suite("unit/fmi")) {
    // The paired counts and the text-sampled SA exist only on the compact layout.
    FMI_search f("unused-prefix");
    f.set_low_memory(true);
    CHECK((f.compact_occ() && f.cp_pair && f.low_memory()));
    f.set_compact_occ(false);   // the default layout: nothing of --low-memory is left
    CHECK_FALSE(f.compact_occ());
    CHECK_FALSE(f.cp_pair);
    CHECK_FALSE(f.low_memory());
    f.set_paired_counts(true);  // the paired form is a compact form
    CHECK(f.compact_occ());
    CHECK(f.cp_pair);
    CHECK_FALSE(f.low_memory());
    f.set_low_memory(true);
    f.set_paired_counts(false); // the text-sampled SA needs the paired counts
    CHECK_FALSE(f.cp_pair);
    CHECK_FALSE(f.low_memory());
    CHECK(f.compact_occ());
    for (unsigned l : {BWA_SHM_CP_LAYOUT_DEFAULT, BWA_SHM_CP_LAYOUT_COMPACT, BWA_SHM_CP_LAYOUT_LOWMEM}) {
        f.set_staged_layout(l);
        CAPTURE(l);
        CHECK(f.cp_layout_wanted() == l);
    }
}

TEST_CASE("--low-memory: a missing or stale <prefix>.tsa16 fails the load and names the fix"
          * doctest::test_suite("unit/fmi")) {
    std::mt19937 rng(20261123);
    bwa_tests::TempIndex base({{"m1", bwa_tests::random_acgt(rng, 1801)}});
    bwa_tests::TempDir dir{"tsa16"};
    const std::string err = dir.file("err");
    const std::string tsa = tsa_file(base.prefix());
    auto load_low = [&] {
        FMI_search f(base.prefix().c_str());
        f.set_low_memory(true);
        f.load_index(/*load_pac=*/false, /*n_threads=*/2, /*build_seed_jump=*/false);
    };
    // missing
    std::remove(tsa.c_str());
    int status = bwa_tests::run_in_child(load_low, err.c_str());
    CHECK((WIFEXITED(status) && WEXITSTATUS(status) != 0));
    std::string msg = dir.read("err");
    CHECK(msg.find("it is missing") != std::string::npos);
    CHECK(msg.find("bwa-mem3 tsa16 " + base.prefix()) != std::string::npos);
    // a valid file loads
    {
        std::unique_ptr<FMI_search> b = load_paired(base.prefix());
        REQUIRE(b->tsa_build(2) > 0);
        REQUIRE(b->tsa_write(tsa.c_str()) == 0);
    }
    status = bwa_tests::run_in_child(load_low, err.c_str());
    CHECK((WIFEXITED(status) && WEXITSTATUS(status) == 0));
    // stale: a fingerprint that is not the index's (as after a rebuild)
    {
        FILE *fp = fopen(tsa.c_str(), "r+b");
        REQUIRE(fp != NULL);
        const long fp_off = 8 + 4 + 4 + 8 * 4;   /* magic, version, shift, 4 int64 fields */
        uint64_t x = 0;
        REQUIRE(fseek(fp, fp_off, SEEK_SET) == 0);
        REQUIRE(fread(&x, sizeof x, 1, fp) == 1);
        x ^= 0x5a5a5a5a5a5a5a5aULL;
        REQUIRE(fseek(fp, fp_off, SEEK_SET) == 0);
        REQUIRE(fwrite(&x, sizeof x, 1, fp) == 1);
        REQUIRE(fclose(fp) == 0);
    }
    status = bwa_tests::run_in_child(load_low, err.c_str());
    CHECK((WIFEXITED(status) && WEXITSTATUS(status) != 0));
    msg = dir.read("err");
    CHECK(msg.find("stale") != std::string::npos);
    CHECK(msg.find("bwa-mem3 tsa16") != std::string::npos);
    // truncated: the 128-byte header intact, the marks cut short (the size check
    // comes before the fingerprint's)
    REQUIRE(truncate(tsa.c_str(), 128 + 8) == 0);
    status = bwa_tests::run_in_child(load_low, err.c_str());
    CHECK((WIFEXITED(status) && WEXITSTATUS(status) != 0));
    msg = dir.read("err");
    CHECK(msg.find("it is truncated") != std::string::npos);
    CHECK(msg.find("bwa-mem3 tsa16") != std::string::npos);
    // shorter than its header
    REQUIRE(truncate(tsa.c_str(), 100) == 0);
    status = bwa_tests::run_in_child(load_low, err.c_str());
    CHECK((WIFEXITED(status) && WEXITSTATUS(status) != 0));
    msg = dir.read("err");
    CHECK(msg.find("it is not a text-sampled SA file") != std::string::npos);
}

TEST_CASE("--low-memory: the caller picks it; BWA3_LOW_MEMORY is read only on request"
          * doctest::test_suite("unit/fmi")) {
    struct Case { const char *val; bool on; bool set; };
    /* compact_occ_env's rule: on only for a leading '1'; "yes" is reported and ignored. */
    const Case cases[] = {{NULL, false, false}, {"", false, false}, {"0", false, true},
                          {"1", true, true}, {"yes", false, false}};
    bwa_tests::TempDir dir{"low_env"};
    const std::string err = dir.file("err");
    for (const Case &c : cases) {
        const bwa_tests::ScopedEnv env("BWA3_LOW_MEMORY", c.val);
        CAPTURE(c.val ? c.val : "(unset)");
        // In a child: the malformed-value warning is printed once per process.
        const int status = bwa_tests::run_in_child(
            [&] {
                bool set = !c.set;
                const bool on = FMI_search::low_memory_env(&set);
                _exit((on ? 41 : 40) + (set ? 2 : 0));
            },
            err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == (c.on ? 41 : 40) + (c.set ? 2 : 0));
        const bool warned = dir.read("err").find("[W::low_memory_env] ignoring BWA3_LOW_MEMORY=\"yes\" (not 0 or 1)")
                            != std::string::npos;
        CHECK(warned == (c.val != NULL && std::string(c.val) == "yes"));
        // The library never reads the variable: a new object starts in the default layout.
        FMI_search f("unused-prefix");
        CHECK_FALSE(f.low_memory());
        CHECK_FALSE(f.compact_occ());
        f.set_low_memory(true);   // the mem option, before load; it implies the compact layout
        CHECK(f.low_memory());
        CHECK(f.compact_occ());
        f.set_low_memory(false);
        CHECK_FALSE(f.low_memory());
    }
}

TEST_CASE("--low-memory: set_low_memory after load_index is refused"
          * doctest::test_suite("unit/fmi")) {
    std::mt19937 rng(20261127);
    bwa_tests::TempIndex base({{"g2", bwa_tests::random_acgt(rng, 701)}});
    bwa_tests::TempDir dir{"low_guard"};
    const std::string err = dir.file("err");
    for (bool compact : {false, true}) {
        CAPTURE(compact);
        const int status = bwa_tests::run_in_child(
            [&] {
                FMI_search f(base.prefix().c_str());
                f.set_compact_occ(compact);
                f.load_index(/*load_pac=*/false, /*n_threads=*/1, /*build_seed_jump=*/false);
                f.set_low_memory(true);
                _exit(0);
            },
            err.c_str());
        CHECK_FALSE((WIFEXITED(status) && WEXITSTATUS(status) == 0));
        CHECK(dir.read("err").find("set_low_memory called after load_index") != std::string::npos);
    }
}

TEST_CASE("CP_OCC_PLANES: span-relative counts (wide layout) match the file's checkpoints"
          * doctest::test_suite("unit/fmi")) {
    std::mt19937 rng(20261117);
    bwa_tests::TempIndex base({{"w1", bwa_tests::random_acgt(rng, 4099)},
                               {"w2", bwa_tests::random_acgt(rng, 2050)}});
    std::unique_ptr<FMI_search> f = load_forced_wide(base.prefix());
    REQUIRE(f->cp_wide);
    REQUIRE(f->cp_span_shift == 9);
    REQUIRE(f->cp_n_spans == (f->reference_seq_len >> 9) + 1);
    const std::vector<CP_OCC> cp = cp_file_records(base.prefix().c_str(), f->reference_seq_len);
    // the stored counts really are span-relative (else this test proves nothing)
    bool rebased = false;
    for (int64_t b = 0; b < (int64_t) cp.size() && !rebased; b++)
        for (int c = 0; c < 4; c++)
            if ((int64_t) f->cp_planes[b].cp_count[c] != cp[(size_t) b].cp_count[c]) rebased = true;
    REQUIRE(rebased);
    check_index(*f, cp);
    std::unique_ptr<FMI_search> dflt = load_layout(base.prefix(), /*compact=*/false);
    check_sa_parity(*dflt, *f);
}

TEST_CASE("occurrence checkpoints: the caller picks the layout; BWA3_COMPACT_OCC is read only on request"
          * doctest::test_suite("unit/fmi")) {
    struct Case { const char *val; bool compact; };
    /* An opt-in switch: on only for a leading '1'; "yes" is reported and ignored. */
    const Case cases[] = {{NULL, false}, {"", false}, {"0", false}, {"1", true}, {"yes", false}};
    bwa_tests::TempDir dir{"cp_env"};
    const std::string err = dir.file("err");
    for (const Case &c : cases) {
        // Restored (or unset again) at the end of each iteration, even when a check throws: the
        // whole unit suite also runs under BWA3_COMPACT_OCC=1.
        const bwa_tests::ScopedEnv env("BWA3_COMPACT_OCC", c.val);
        CAPTURE(c.val ? c.val : "(unset)");
        // In a child: the malformed-value warning is printed once per process.
        const int status = bwa_tests::run_in_child(
            [&] { _exit(FMI_search::compact_occ_env() ? 41 : 40); }, err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == (c.compact ? 41 : 40));
        const bool warned = dir.read("err").find("[W::compact_occ_env] ignoring BWA3_COMPACT_OCC=\"yes\" (not 0 or 1)")
                            != std::string::npos;
        CHECK(warned == (c.val != NULL && std::string(c.val) == "yes"));
        // The library never reads the variable: a new object starts in the default layout.
        FMI_search f("unused-prefix");
        CHECK_FALSE(f.compact_occ());
        f.set_compact_occ(true);   // the mem option, before load
        CHECK(f.compact_occ());
    }
}

TEST_CASE("occurrence checkpoints: set_compact_occ after load_index is refused"
          * doctest::test_suite("unit/fmi")) {
    std::mt19937 rng(20261126);
    bwa_tests::TempIndex base({{"g1", bwa_tests::random_acgt(rng, 701)}});
    bwa_tests::TempDir dir{"cp_guard"};
    const std::string err = dir.file("err");
    for (bool compact : {false, true}) {
        CAPTURE(compact);
        const int status = bwa_tests::run_in_child(
            [&] {
                FMI_search f(base.prefix().c_str());
                f.set_compact_occ(compact);
                f.load_index(/*load_pac=*/false, /*n_threads=*/1, /*build_seed_jump=*/false);
                f.set_compact_occ(!compact);
                _exit(0);
            },
            err.c_str());
        REQUIRE(WIFSIGNALED(status));
        CHECK(WTERMSIG(status) == SIGABRT);
        CHECK(dir.read("err").find("set_compact_occ called after load_index") != std::string::npos);
    }
}

TEST_CASE("CP_OCC_PLANES: cp_is_wide switches at a base count of 2^32"
          * doctest::test_suite("unit/fmi")) {
    for (int b = 0; b < 4; b++) {
        for (int64_t tot : {((int64_t)1 << 32) - 1, (int64_t)1 << 32}) {
            CAPTURE(b);
            CAPTURE(tot);
            int64_t raw[5] = {0, 0, 0, 0, 0};
            for (int i = 0; i < 4; i++) raw[i + 1] = raw[i] + (i == b ? tot : 1000);
            CHECK(FMI_search::cp_is_wide(raw) == (tot >= ((int64_t)1 << 32)));
        }
    }
}

TEST_CASE("CP_OCC_PLANES: the compact load refuses a corrupt count[]"
          * doctest::test_suite("unit/fmi")) {
    // The compact load picks its count width from count[b + 1] - count[b]
    // (cp_is_wide), which a corrupt count[] can overflow, so count[] must be
    // validated first. count[] follows reference_seq_len at the head of the
    // .bwt.2bit.64 file; these values each fail the raw bounds check.
    std::mt19937 rng(20261120);
    bwa_tests::TempIndex base({{"k1", bwa_tests::random_acgt(rng, 1201)}});
    const std::string bwt = base.prefix() + ".bwt.2bit.64";
    bwa_tests::TempDir dir{"cp_count"};
    const std::string err = dir.file("err");
    const int64_t bad[][2] = {{INT64_MIN, INT64_MAX}, {0, (int64_t)1 << 40}, {-1, 0}};
    for (const auto &b : bad) {
        CAPTURE(b[0]);
        CAPTURE(b[1]);
        const int status = bwa_tests::run_in_child(
            [&] {
                FILE *fp = fopen(bwt.c_str(), "r+b");
                if (fp == NULL || fseek(fp, (long)sizeof(int64_t), SEEK_SET) != 0
                    || fwrite(b, sizeof(int64_t), 2, fp) != 2 || fclose(fp) != 0)
                    _exit(90);
                FMI_search f(base.prefix().c_str());
                f.set_compact_occ(true);
                f.load_index(/*load_pac=*/false, /*n_threads=*/2, /*build_seed_jump=*/false);
            },
            err.c_str());
        REQUIRE(WIFSIGNALED(status));
        CHECK(WTERMSIG(status) == SIGABRT);
        CHECK(dir.read("err").find("count[] out of bounds") != std::string::npos);
    }
}

TEST_CASE("CP_OCC_PLANES: the compact load refuses corrupt checkpoint records"
          * doctest::test_suite("unit/fmi")) {
    // Each case corrupts one record of the .bwt.2bit.64 in place, loads it in the
    // compact layout in a child, and restores the bytes. Record i is at
    // FMI_BWT2BIT_HDR_BYTES + 64 i: cp_count[4] (int64), then one_hot[4] (uint64).
    std::mt19937 rng(20261127);
    bwa_tests::TempIndex base({{"x1", bwa_tests::random_acgt(rng, 1301)},
                               {"x2", bwa_tests::random_acgt(rng, 777)}});
    const int64_t L = base.fmi()->reference_seq_len, S = base.fmi()->sentinel_index;
    const std::vector<CP_OCC> cp = cp_file_records(base.prefix().c_str(), L);
    const std::string bwt = base.prefix() + ".bwt.2bit.64";
    // a row away from the sentinel, its block, its bit and its base's plane
    const int64_t row = (S + L / 2) % L == S ? (S + 1) % L : (S + L / 2) % L;
    REQUIRE(row != S);
    const int64_t blk = row >> CP_SHIFT;
    const uint64_t bit = 1ULL << (63 - (row & 63));
    const int c = cp_file_base(cp, row);
    REQUIRE(c < 4);
    const long rec = (long)FMI_BWT2BIT_HDR_BYTES + (long)blk * (long)sizeof(CP_OCC);
    struct Case { const char *what; long off; uint64_t val; const char *msg; };
    const Case cases[] = {
        {"two bases in one row", rec + 32 + 8 * ((c + 1) & 3),
         cp[(size_t)blk].one_hot_bwt_str[(c + 1) & 3] | bit, "not one-hot or out of range"},
        {"a non-sentinel row with no base", rec + 32 + 8 * c,
         cp[(size_t)blk].one_hot_bwt_str[c] & ~bit, "not one-hot or out of range"},
        {"a negative count", rec, (uint64_t)(int64_t)-1, "not one-hot or out of range"},
        {"a count past 32 bits on a narrow index", rec + 8, ((uint64_t)1 << 32) + 5, "not one-hot or out of range"},
    };
    bwa_tests::TempDir dir{"cp_records"};
    const std::string err = dir.file("err");
    for (const Case &k : cases) {
        CAPTURE(k.what);
        uint64_t orig = 0;
        FILE *fp = fopen(bwt.c_str(), "r+b");
        REQUIRE(fp != NULL);
        REQUIRE(fseek(fp, k.off, SEEK_SET) == 0);
        REQUIRE(fread(&orig, sizeof orig, 1, fp) == 1);
        REQUIRE(fseek(fp, k.off, SEEK_SET) == 0);
        REQUIRE(fwrite(&k.val, sizeof k.val, 1, fp) == 1);
        REQUIRE(fclose(fp) == 0);
        const int status = bwa_tests::run_in_child(
            [&] {
                FMI_search f(base.prefix().c_str());
                f.set_compact_occ(true);
                f.load_index(/*load_pac=*/false, /*n_threads=*/2, /*build_seed_jump=*/false);
                _exit(0);
            },
            err.c_str());
        fp = fopen(bwt.c_str(), "r+b");
        REQUIRE(fp != NULL);
        REQUIRE(fseek(fp, k.off, SEEK_SET) == 0);
        REQUIRE(fwrite(&orig, sizeof orig, 1, fp) == 1);
        REQUIRE(fclose(fp) == 0);
        REQUIRE(WIFSIGNALED(status));
        CHECK(WTERMSIG(status) == SIGABRT);
        CHECK(dir.read("err").find(k.msg) != std::string::npos);
    }
    // a record area cut short: the file-size check refuses it before the read
    {
        const std::string cut = dir.file("cut");
        bwa_tests::TempIndex t({{"x3", bwa_tests::random_acgt(rng, 1301)}});
        const std::string tb = t.prefix() + ".bwt.2bit.64";
        REQUIRE(truncate(tb.c_str(), (off_t)FMI_BWT2BIT_HDR_BYTES + 3 * (off_t)sizeof(CP_OCC) + 10) == 0);
        const int status = bwa_tests::run_in_child(
            [&] {
                FMI_search f(t.prefix().c_str());
                f.set_compact_occ(true);
                f.load_index(/*load_pac=*/false, /*n_threads=*/2, /*build_seed_jump=*/false);
                _exit(0);
            },
            cut.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        CHECK(dir.read("cut").find("has an invalid size, header or SA-rate tag") != std::string::npos);
    }
}

TEST_CASE("CP_OCC_PLANES: the compact load refuses counts that are not running totals"
          * doctest::test_suite("unit/fmi")) {
    // A record's count of base c is the c's in the rows before its block: zero
    // for the first, the previous record's plus its one-hot popcount for the
    // rest. The loader's workers each check their own range, slice to slice,
    // and the loader checks where one worker's range meets the next, and the
    // last record against the header's base totals. A
    // synthetic record area long enough for three workers, written out and read
    // back through cp_load_from_file (which returns false, so nothing aborts),
    // has its counts put out of step in turn. The shifted cases also break the
    // final totals; the middle-worker, whole-slice and single-record cases
    // leave them intact, so only the cross-worker, slice-to-slice or
    // within-slice check can catch those.
    const int64_t per_worker = (int64_t)(FMI_PREAD_MIN_CHUNK / sizeof(CP_OCC));
    const int64_t n = 3 * per_worker + 5;
    const int T = fmi_pread_worker_count((size_t)n * sizeof(CP_OCC), /*nthreads=*/4);
    REQUIRE(T == 3);
    const int64_t L = n * CP_BLOCK_SIZE - 10;   // a partial last block
    REQUIRE((L >> CP_SHIFT) + 1 == n);
    const int64_t sentinel = L / 3 + 7;
    std::mt19937_64 rng(20261127);
    std::vector<CP_OCC> recs((size_t)n);
    int64_t run[4] = {0, 0, 0, 0};
    for (int64_t b = 0; b < n; b++) {
        CP_OCC &r = recs[(size_t)b];
        const uint64_t hi = rng(), lo = rng();
        uint64_t live = ~0ULL;
        if (L - b * CP_BLOCK_SIZE < CP_BLOCK_SIZE) live = ~0ULL << (CP_BLOCK_SIZE - (L - b * CP_BLOCK_SIZE));
        if (b == sentinel >> CP_SHIFT) live &= ~(1ULL << (63 - (sentinel & 63)));
        r.one_hot_bwt_str[0] = ~hi & ~lo & live;
        r.one_hot_bwt_str[1] = ~hi & lo & live;
        r.one_hot_bwt_str[2] = hi & ~lo & live;
        r.one_hot_bwt_str[3] = hi & lo & live;
        for (int c = 0; c < 4; c++) {
            r.cp_count[c] = run[c];
            run[c] += __builtin_popcountll(r.one_hot_bwt_str[c]);
        }
    }
    // the header's raw C[] array: cumulative base counts, L - 1 in all (every
    // row but the sentinel's)
    const int64_t raw_count[5] = {0, run[0], run[0] + run[1], run[0] + run[1] + run[2],
                                  run[0] + run[1] + run[2] + run[3]};
    REQUIRE(raw_count[4] == L - 1);
    // the first record of each worker, as cp_load_from_file splits the area
    const int64_t worker1 = n / T + (0 < n % T ? 1 : 0);
    bwa_tests::TempDir dir{"cp_running"};
    const std::string path = dir.file("records");
    // CP_OCC_PLANES is 32-byte aligned, which std::vector does not honour
    // under C++14 (no aligned operator new): its buffer can sit 16 bytes off,
    // and code that stores whole records with aligned 32-byte moves (as gcc
    // emits for AVX2) then faults. Allocate it as load_index does.
    struct MmFree { void operator()(void *p) const { _mm_free(p); } };
    std::unique_ptr<CP_OCC_PLANES, MmFree> dst(
        (CP_OCC_PLANES *)_mm_malloc((size_t)n * sizeof(CP_OCC_PLANES), 64));
    REQUIRE(dst != nullptr);
    // Write `v` and load it in the compact layout's narrow form.
    auto load = [&](const std::vector<CP_OCC> &v, int64_t *empty_row) {
        FILE *fp = fopen(path.c_str(), "wb");
        REQUIRE(fp != NULL);
        REQUIRE(fwrite(v.data(), sizeof(CP_OCC), v.size(), fp) == v.size());
        REQUIRE(fclose(fp) == 0);
        FILE *in = fopen(path.c_str(), "rb");
        REQUIRE(in != NULL);
        const bool ok = FMI_search::cp_load_from_file(fileno(in), path.c_str(), 0, n, L, raw_count, dst.get(),
                                                      /*base=*/NULL, /*span_shift=*/32, /*wide=*/false,
                                                      /*nthreads=*/4, empty_row);
        fclose(in);
        return ok;
    };
    int64_t empty_row = -1;
    REQUIRE(load(recs, &empty_row));
    CHECK(empty_row == sentinel);
    // Add 1 to base c's count of every record from `from` on.
    auto shifted = [&](int64_t from, int c) {
        std::vector<CP_OCC> v = recs;
        for (int64_t b = from; b < n; b++) v[(size_t)b].cp_count[c] += 1;
        return v;
    };
    struct Case { const char *what; int64_t from; int c; };
    const Case cases[] = {
        {"the first record's counts are not zero", 0, 1},
        {"a record inside a worker's first slice", 100, 2},
        {"the first record of a worker's second slice", 16384, 0},
        {"the last record", n - 1, 1},
    };
    for (const Case &k : cases) {
        const std::string what = k.what;
        CAPTURE(what);
        CHECK_FALSE(load(shifted(k.from, k.c), &empty_row));
    }
    // Only the second worker's records, [worker1, 2 * worker1): each worker's
    // own range stays consistent and the last record's totals still match, so
    // only the cross-worker checks at its two boundaries can reject this file.
    std::vector<CP_OCC> middle = recs;
    for (int64_t b = worker1; b < 2 * worker1; b++) middle[(size_t)b].cp_count[3] += 1;
    CHECK_FALSE(load(middle, &empty_row));
    // Every record of the first worker's second slice, [16384, 32768): the
    // slice stays consistent within itself and the final totals still match,
    // so only the running totals carried from slice to slice can reject it.
    const int64_t slice_len = 16384;   // cp_load_worker's slice, in records
    REQUIRE(2 * slice_len < worker1);
    std::vector<CP_OCC> slice = recs;
    for (int64_t b = slice_len; b < 2 * slice_len; b++) slice[(size_t)b].cp_count[0] += 1;
    CHECK_FALSE(load(slice, &empty_row));
    // a single record off by one, inside the third worker's range
    std::vector<CP_OCC> one = recs;
    one[(size_t)(2 * worker1 + 999)].cp_count[2] -= 1;
    CHECK_FALSE(load(one, &empty_row));
    // A row of the last record changed to another base: still one-hot, and no
    // record follows to disagree, so only the base totals can catch it.
    std::vector<CP_OCC> last = recs;
    CP_OCC &lr = last[(size_t)(n - 1)];
    int from_base = 0;
    while (lr.one_hot_bwt_str[from_base] == 0) from_base++;
    const uint64_t bit = lr.one_hot_bwt_str[from_base] & (0 - lr.one_hot_bwt_str[from_base]);
    lr.one_hot_bwt_str[from_base] &= ~bit;
    lr.one_hot_bwt_str[(from_base + 1) & 3] |= bit;
    CHECK_FALSE(load(last, &empty_row));
}

TEST_CASE("CP_OCC_PLANES: the compact conversion returns a read failure to its caller"
          * doctest::test_suite("unit/fmi")) {
    // shm --compact-occ converts through cp_compact_convert after registering
    // its stage, so a short read (here, a .bwt.2bit.64 cut inside its records)
    // must come back as false with the diagnostic in io_err, not exit the
    // process, for the stager to roll back. Both count forms: the narrow one
    // reads only the records; the span-relative one reads the span bases first,
    // and with a one-block span the cut stops those reads too.
    std::mt19937 rng(20261128);
    bwa_tests::TempIndex t({{"x4", bwa_tests::random_acgt(rng, 4001)}});
    const std::string tb = t.prefix() + ".bwt.2bit.64";
    int64_t hdr[6];
    {
        FILE *fp = fopen(tb.c_str(), "rb");
        REQUIRE(fp != NULL);
        REQUIRE(fread(hdr, sizeof(int64_t), 6, fp) == 6);
        fclose(fp);
    }
    const int64_t L = hdr[0];
    const int64_t *raw_count = hdr + 1;
    const int64_t n = (L >> CP_SHIFT) + 1;
    REQUIRE(n > 8);
    REQUIRE(truncate(tb.c_str(), (off_t)FMI_BWT2BIT_HDR_BYTES + 3 * (off_t)sizeof(CP_OCC) + 10) == 0);
    struct MmFree { void operator()(void *p) const { _mm_free(p); } };
    std::unique_ptr<CP_OCC_PLANES, MmFree> dst(
        (CP_OCC_PLANES *)_mm_malloc((size_t)n * sizeof(CP_OCC_PLANES), 64));
    REQUIRE(dst != nullptr);
    for (const bool wide : {false, true}) {
        CAPTURE(wide);
        const FMI_search::CpCompactForm form{wide ? CP_SHIFT : 32, wide};
        FILE *in = fopen(tb.c_str(), "rb");
        REQUIRE(in != NULL);
        int64_t (*base)[4] = (int64_t (*)[4])1;   // must come back NULL
        int64_t n_spans = -1;
        char io_err[256] = "untouched";
        const bool ok = FMI_search::cp_compact_convert(fileno(in), tb.c_str(), L, raw_count,
                                                       /*sentinel_index=*/0, form, dst.get(), &base,
                                                       &n_spans, /*nthreads=*/2, io_err, sizeof io_err);
        fclose(in);
        CHECK_FALSE(ok);
        CHECK(base == NULL);
        CHECK(n_spans == 0);
        CHECK(std::string(io_err).find("unexpected EOF during index load") != std::string::npos);
    }
}

TEST_CASE("TempIndex: seed-jump construction is enabled by default and can be skipped"
          * doctest::test_suite("unit/fmi")) {
    bwa_tests::ScopedEnv env("BWA3_BWTSEED_JUMP", "2");
    std::mt19937 rng(20261127);
    const std::vector<bwa_tests::Contig> ref = {{"jump", bwa_tests::random_acgt(rng, 129)}};
    bwa_tests::TempIndex with_jump(ref);
    bwa_tests::TempIndex without_jump(ref, /*sa_compx=*/3, /*build_seed_jump=*/false);
    REQUIRE(with_jump.fmi()->seed_jump != nullptr);
    CHECK(with_jump.fmi()->seed_jump_depth == 2);
    CHECK(without_jump.fmi()->seed_jump == nullptr);
    CHECK(without_jump.fmi()->seed_jump_depth == 0);
    check_sa_parity(*with_jump.fmi(), *without_jump.fmi());
}

TEST_CASE("seed jump table: the default depth is capped by the index's size; BWA3_BWTSEED_JUMP overrides it"
          * doctest::test_suite("unit/fmi")) {
    // The largest depth D <= 12 with 8 * 4^D <= reference_seq_len (BWT rows),
    // at least 2: one more level each time the index grows four times.
    CHECK(FMI_search::seed_jump_default_depth(0) == 2);
    CHECK(FMI_search::seed_jump_default_depth(511) == 2);
    CHECK(FMI_search::seed_jump_default_depth(512) == 3);
    CHECK(FMI_search::seed_jump_default_depth(10773) == 5);         // phiX
    CHECK(FMI_search::seed_jump_default_depth(9279351) == 10);      // E. coli K-12
    CHECK(FMI_search::seed_jump_default_depth(93419967) == 11);     // chr21
    CHECK(FMI_search::seed_jump_default_depth(134217727) == 11);
    CHECK(FMI_search::seed_jump_default_depth(134217728) == 12);    // 8 * 4^12
    CHECK(FMI_search::seed_jump_default_depth(6434693835LL) == 12); // hg38
    CHECK(FMI_search::seed_jump_default_depth(INT64_MAX) == FMI_search::kSeedJumpDepthMax);

    std::mt19937 rng(20261128);
    const std::vector<bwa_tests::Contig> ref = {{"jump", bwa_tests::random_acgt(rng, 1000)}};
    for (const char *v : {(const char *)nullptr, ""}) {   // unset and empty: the size-capped default
        const bwa_tests::ScopedEnv env("BWA3_BWTSEED_JUMP", v);
        bwa_tests::TempIndex idx(ref);
        CAPTURE(v == nullptr ? "unset" : "empty");
        CHECK(idx.fmi()->seed_jump_depth == FMI_search::seed_jump_default_depth(idx.fmi()->reference_seq_len));
        CHECK(idx.fmi()->seed_jump_depth < FMI_search::kSeedJumpDepthMax);
    }
    {
        const bwa_tests::ScopedEnv explicit_depth("BWA3_BWTSEED_JUMP", "7");   // deeper than this index's default
        bwa_tests::TempIndex idx(ref);
        CHECK(idx.fmi()->seed_jump_depth == 7);
    }
}

TEST_CASE("CP_OCC_PLANES: the sentinel and the reference end at block edges"
          * doctest::test_suite("unit/fmi")) {
    // The sentinel correction covers the rows after the sentinel in its block, and
    // the last block holds L & 63 real rows; random fixtures reach the edges of
    // both only by luck. Build small indexes until each edge has been checked:
    // L < 64 (the sentinel in block 0, which is also the last block), L & 63 ==
    // 63 and == 1 (L = 2n + 1 is odd, so a reference never ends on a block
    // multiple), and the sentinel as the first (S & 63 == 0) and last (== 63) row
    // of its block.
    std::mt19937 rng(20261125);
    bool small = false, l63 = false, l1 = false, s0 = false, s63 = false;
    int built = 0;
    for (int it = 0; it < 800 && !(small && l63 && l1 && s0 && s63); it++) {
        size_t n;
        if (!small) n = 25;                                        // L = 51
        else if (!l63) n = 31 + 32 * (1 + rng() % 4);              // 2n + 1 == 63 mod 64
        else if (!l1) n = 32 * (2 + rng() % 4);                    // 2n + 1 == 1 mod 64
        else n = 90 + rng() % 120;
        bwa_tests::TempIndex base({{"e", bwa_tests::random_acgt(rng, n)}},
                                 /*sa_compx=*/3, /*build_seed_jump=*/false);
        const int64_t L = base.fmi()->reference_seq_len, S = base.fmi()->sentinel_index;
        const bool hit = (L < 64 && !small) || ((L & 63) == 63 && !l63) || ((L & 63) == 1 && !l1)
                         || ((S & 63) == 0 && !s0) || ((S & 63) == 63 && !s63);
        if (!hit) continue;
        small |= L < 64; l63 |= (L & 63) == 63; l1 |= (L & 63) == 1;
        s0 |= (S & 63) == 0; s63 |= (S & 63) == 63;
        CAPTURE(L);
        CAPTURE(S);
        const std::vector<CP_OCC> cp = cp_file_records(base.prefix().c_str(), L);
        std::unique_ptr<FMI_search> f = load_layout(base.prefix(), /*compact=*/true);
        check_index(*f, cp);
        std::unique_ptr<FMI_search> d = load_layout(base.prefix(), /*compact=*/false);
        check_index(*d, cp);
        check_sa_parity(*d, *f);
        built++;
    }
    MESSAGE("edge fixtures checked: " << built);
    CHECK(small);
    CHECK(l63);
    CHECK(l1);
    CHECK(s0);
    CHECK(s63);
}

namespace {

// The seeding drivers' output on one batch: every SMEM's (rid, m, n, k, s),
// sorted. The interval start l is left out: the backward phase leaves it stale
// by design (backwardExt_konly), and nothing downstream reads it.
typedef std::tuple<uint32_t, uint32_t, uint32_t, int64_t, int64_t> SeedKey;

struct SeedBatch {
    std::vector<std::vector<char>> codes;
    std::vector<bseq1_t> seqs;
    std::vector<uint8_t> enc;
    std::vector<int32_t> cum;
    int32_t max_len = 0;
    explicit SeedBatch(const std::vector<std::vector<uint8_t>> &reads) {
        codes.resize(reads.size());
        seqs.resize(reads.size());
        for (size_t i = 0; i < reads.size(); ++i) {
            codes[i].assign(reads[i].begin(), reads[i].end());
            codes[i].push_back(0);
            std::memset(&seqs[i], 0, sizeof(bseq1_t));
            seqs[i].l_seq = (int)reads[i].size();
            seqs[i].seq = codes[i].data();
            cum.push_back((int32_t)enc.size());
            enc.insert(enc.end(), reads[i].begin(), reads[i].end());
            max_len = std::max(max_len, (int32_t)reads[i].size());
        }
        enc.push_back(4);
    }
    int32_t size() const { return (int32_t)seqs.size(); }
};

std::vector<SeedKey> seed_keys(const SMEM *a, int64_t n) {
    std::vector<SeedKey> v;
    for (int64_t i = 0; i < n; ++i) v.emplace_back(smem_rid(&a[i]), a[i].m, a[i].n, smem_k(&a[i]), a[i].s);
    std::sort(v.begin(), v.end());
    return v;
}

// Rounds 1, 2 and 3 of the seeding (getSMEMsAllPosOneThread,
// getSMEMsOnePosOneThread_lockstep at each read's middle with threshold t,
// bwtSeedStrategyAllPosOneThread and its lockstep twin) on `b`.
std::vector<std::vector<SeedKey>> seed_rounds(FMI_search &f, SeedBatch &b, int min_len, int32_t t,
                                              int32_t max_intv) {
    const int32_t nr = b.size();
    const size_t cap = (size_t)nr * (size_t)b.max_len + 1;
    std::vector<std::vector<SeedKey>> out;
    std::vector<int32_t> ones((size_t)nr, 1), rid((size_t)nr), qpos((size_t)nr), tv((size_t)nr, t),
        mi((size_t)nr, max_intv);
    for (int32_t i = 0; i < nr; ++i) {
        rid[(size_t)i] = i;
        qpos[(size_t)i] = b.seqs[(size_t)i].l_seq / 2;
    }
    std::vector<SMEM> buf(cap);
    int64_t n = 0;
    f.getSMEMsAllPosOneThread(b.enc.data(), ones.data(), rid.data(), nr, nr, b.seqs.data(), b.cum.data(),
                              b.max_len, min_len, buf.data(), &n);
    REQUIRE(n <= (int64_t)cap);
    out.push_back(seed_keys(buf.data(), n));
    // The all-position driver compacts rid in place; midpoint inputs are a new round.
    for (int32_t i = 0; i < nr; ++i) rid[(size_t)i] = i;
    n = 0;
    f.getSMEMsOnePosOneThread_lockstep(b.enc.data(), qpos.data(), tv.data(), rid.data(), nr, nr, b.seqs.data(),
                                       b.cum.data(), b.max_len, min_len, buf.data(), &n);
    REQUIRE(n <= (int64_t)cap);
    out.push_back(seed_keys(buf.data(), n));
    n = f.bwtSeedStrategyAllPosOneThread(b.enc.data(), mi.data(), nr, b.seqs.data(), b.cum.data(), min_len,
                                         buf.data());
    REQUIRE(n <= (int64_t)cap);
    out.push_back(seed_keys(buf.data(), n));
    n = f.bwtSeedStrategyAllPosOneThread_lockstep(b.enc.data(), mi.data(), nr, b.seqs.data(), b.cum.data(),
                                                  min_len, buf.data(), b.max_len);
    REQUIRE(n <= (int64_t)cap);
    out.push_back(seed_keys(buf.data(), n));
    return out;
}

// Seeds of the lockstep bwtSeed round, walking forward only and with the walks'
// right-to-left start (g_bwtseed_bwd_start), on `b`: the number of seeds exactly
// min_len long whose l differs between the two runs (the stale l of a walk the
// start ended), or -1 when the runs differ in count. Restores the switch.
int64_t bwd_start_stale_l_seeds(FMI_search &f, SeedBatch &b, int min_len, int32_t max_intv) {
    const int32_t nr = b.size();
    const size_t cap = (size_t)nr * (size_t)b.max_len + 1;
    std::vector<int32_t> mi((size_t)nr, max_intv);
    std::vector<SMEM> fwd(cap), bwd(cap);
    const int32_t saved = g_bwtseed_bwd_start;
    g_bwtseed_bwd_start = 0;
    const int64_t nf = f.bwtSeedStrategyAllPosOneThread_lockstep(b.enc.data(), mi.data(), nr, b.seqs.data(),
                                                                 b.cum.data(), min_len, fwd.data(), b.max_len);
    g_bwtseed_bwd_start = 1;
    const int64_t nb = f.bwtSeedStrategyAllPosOneThread_lockstep(b.enc.data(), mi.data(), nr, b.seqs.data(),
                                                                 b.cum.data(), min_len, bwd.data(), b.max_len);
    g_bwtseed_bwd_start = saved;
    if (nf != nb) return -1;
    int64_t stale = 0;
    for (int64_t i = 0; i < nf; ++i)
        stale += bwd[(size_t)i].n - bwd[(size_t)i].m + 1 == (uint32_t)min_len && bwd[(size_t)i].l != fwd[(size_t)i].l;
    return stale;
}

char mutate_base(std::mt19937 &rng, char c) {
    static const char b[4] = {'A', 'C', 'G', 'T'};
    char d;
    do d = b[rng() & 3]; while (d == c);
    return d;
}

}  // namespace

// The lockstep widths and switch are process-wide: restored on every exit,
// a failed REQUIRE's throw included.
struct LockstepGlobals {
    const int32_t smem = g_smem_lockstep_n, bwt = g_bwtseed_lockstep_n, on = g_bwtseed_lockstep,
                  bwd = g_bwtseed_bwd_start;
    LockstepGlobals() = default;
    ~LockstepGlobals() {
        g_smem_lockstep_n = smem; g_bwtseed_lockstep_n = bwt; g_bwtseed_lockstep = on;
        g_bwtseed_bwd_start = bwd;
    }
    LockstepGlobals(const LockstepGlobals &) = delete;
    LockstepGlobals &operator=(const LockstepGlobals &) = delete;
};

TEST_CASE("occurrence checkpoints: midpoint inputs are independent of all-position compaction"
          * doctest::test_suite("unit/fmi")) {
    std::mt19937 rng(20261126);
    const std::string ref = bwa_tests::random_acgt(rng, 1400);
    bwa_tests::TempIndex base({{"midpoint", ref}});
    SeedBatch b({bwa_tests::nt4("N"),
                 bwa_tests::nt4(ref.substr(100, 95) + "N" + ref.substr(400, 75)),
                 bwa_tests::nt4(ref.substr(700, 35) + "N" + ref.substr(900, 120))});
    auto dflt = load_layout(base.prefix(), false);
    auto narrow = load_layout(base.prefix(), true);
    auto wide = load_forced_wide(base.prefix());
    REQUIRE_FALSE(narrow->cp_wide);
    REQUIRE(wide->cp_wide);
    LockstepGlobals restore;
    size_t seeds_checked = 0;
    for (int32_t width : {1, 5, 16}) {
        g_smem_lockstep_n = width;
        for (FMI_search *f : {dflt.get(), narrow.get(), wide.get()}) {
            CAPTURE(width);
            CAPTURE(f->compact_occ());
            CAPTURE(f->cp_wide);
            const size_t cap = (size_t)b.size() * (size_t)b.max_len + 1;
            std::vector<SMEM> buf(cap);
            std::vector<int32_t> rid{0, 1, 2}, ones(3, 1);
            const std::vector<int32_t> identity = rid;
            int64_t n = 0;
            f->getSMEMsAllPosOneThread(b.enc.data(), ones.data(), rid.data(), b.size(), b.size(),
                                      b.seqs.data(), b.cum.data(), b.max_len, 8, buf.data(), &n);
            REQUIRE(n <= (int64_t)cap);
            REQUIRE(rid != identity);

            // Supply each original (read id, midpoint) independently: no state
            // from the all-position round participates in this oracle.
            std::vector<SeedKey> want;
            for (int32_t id = 0; id < b.size(); ++id) {
                int32_t read_id = id, midpoint = b.seqs[(size_t)id].l_seq / 2, threshold = 1;
                n = 0;
                f->getSMEMsOnePosOneThread_lockstep(b.enc.data(), &midpoint, &threshold, &read_id,
                                                   1, b.size(), b.seqs.data(), b.cum.data(),
                                                   b.max_len, 8, buf.data(), &n);
                REQUIRE(n <= (int64_t)cap);
                const auto keys = seed_keys(buf.data(), n);
                want.insert(want.end(), keys.begin(), keys.end());
            }
            std::sort(want.begin(), want.end());
            REQUIRE_FALSE(want.empty());
            const auto rounds = seed_rounds(*f, b, 8, 1, 20);
            CHECK(rounds[1] == want);
            seeds_checked += want.size();
        }
    }
    MESSAGE("independent midpoint seeds checked: " << seeds_checked);
    CHECK(seeds_checked > 0);
}

TEST_CASE("CP_OCC_PLANES: the seeding drivers give the same seeds on narrow and span-relative counts"
          * doctest::test_suite("unit/fmi")) {
    // The narrow compact layout (every real genome's, hg38 included) and the
    // wide (span-relative) one, each against the default layout.
    // The wide compact layout is only chosen when some base
    // occurs 2^32 times or more, so no fixture reaches it on its own: force it
    // with a 512-row span and run the three seeding rounds through it -- the
    // compact backward steps specialised for it (ls_backward_general<A, true>,
    // backwardExt_konly_ab<A, true>, cp_occ_t<A, true>), the run-time-base
    // single-interval step (ls_backward_one, backwardExt_konly_rt) and the
    // forward / full steps' wide branches -- comparing every seed with the
    // default layout's on the same index. The reference repeats a block with a
    // few diverged copies so that intervals hold many rows (the numPrev > 1
    // loops), and the reads are drawn from both strands with mismatches and Ns.
    // The bwtSeed round runs walking forward only and with its walks'
    // right-to-left start (g_bwtseed_bwd_start), whose k-only step has its
    // own span-relative branch. The start reads the seed jump table, so each
    // index gets a small one (depth 4: min_len 8 and 19 take it, min_len 1
    // cannot), and the test checks that the start ended walks on each layout.
    std::mt19937 rng(20261121);
    const std::string block = bwa_tests::random_acgt(rng, 700);
    std::vector<bwa_tests::Contig> ref;
    for (int c = 0; c < 3; c++) {
        std::string seq = bwa_tests::random_acgt(rng, 900);
        for (int copy = 0; copy < 3; copy++) {
            std::string d = block;
            for (size_t i = (size_t)(37 * (c * 3 + copy)) % 61; i < d.size(); i += 61 + c + copy)
                d[i] = mutate_base(rng, d[i]);
            seq += d + bwa_tests::random_acgt(rng, 150 + (size_t)(rng() % 200));
        }
        ref.push_back({"r" + std::to_string(c), seq});
    }
    std::vector<std::vector<uint8_t>> reads;
    for (int r = 0; r < 120; r++) {
        const std::string &src = ref[(size_t)r % ref.size()].seq;
        const size_t len = 30 + (size_t)(rng() % 171);
        std::string q = src.substr((size_t)(rng() % (src.size() - len)), len);
        const int nmis = (int)(rng() % 5);
        for (int k = 0; k < nmis; k++) {
            const size_t at = (size_t)(rng() % len);
            q[at] = (rng() % 8 == 0) ? 'N' : mutate_base(rng, q[at]);
        }
        if (r & 1) q = bwa_tests::revcomp(q);
        reads.push_back(bwa_tests::nt4(q));
    }
    reads.push_back(bwa_tests::nt4(block.substr(100, 150)));   // a read in every copy of the block

    bwa_tests::TempIndex base(ref);
    std::unique_ptr<FMI_search> dflt = load_layout(base.prefix(), /*compact=*/false);
    std::unique_ptr<FMI_search> wide = load_forced_wide(base.prefix());
    REQUIRE(wide->cp_wide);
    REQUIRE(wide->cp_n_spans > 2);

    std::unique_ptr<FMI_search> narrow = load_layout(base.prefix(), /*compact=*/true);
    REQUIRE_FALSE(narrow->cp_wide);
    {
        const bwa_tests::ScopedEnv jump("BWA3_BWTSEED_JUMP", "4");
        for (FMI_search *f : {dflt.get(), wide.get(), narrow.get()}) {
            f->build_seed_jump_table(2);
            REQUIRE(f->seed_jump_built());
        }
    }

    LockstepGlobals restore;   // a failed REQUIRE must not leak the widths into later tests
    SeedBatch b(reads);
    size_t n_seeds = 0;
    bool multi = false;
    for (int32_t bwd : {0, 1}) {
        for (int32_t width : {1, 5, 16}) {
            g_bwtseed_bwd_start = bwd;
            g_smem_lockstep_n = width;
            g_bwtseed_lockstep_n = width;
            g_bwtseed_lockstep = 1;
            for (int min_len : {1, 8, 19}) {
                CAPTURE(bwd);
                CAPTURE(width);
                CAPTURE(min_len);
                const auto want = seed_rounds(*dflt, b, min_len, /*t=*/3, /*max_intv=*/20);
                const auto got = seed_rounds(*wide, b, min_len, /*t=*/3, /*max_intv=*/20);
                const auto got_n = seed_rounds(*narrow, b, min_len, /*t=*/3, /*max_intv=*/20);
                REQUIRE(want.size() == got.size());
                REQUIRE(want.size() == got_n.size());
                for (size_t round = 0; round < want.size(); round++) {
                    CAPTURE(round);
                    CHECK(got[round] == want[round]);
                    CHECK(got_n[round] == want[round]);
                    n_seeds += want[round].size();
                    for (const SeedKey &k : want[round]) multi |= std::get<4>(k) > 1;
                }
            }
        }
    }
    MESSAGE("seeds compared: " << n_seeds);
    CHECK(n_seeds > 0);
    CHECK(multi);   // some interval spans several rows, so the general loops ran
    // The right-to-left start ran on every layout (else the bwd leg compared
    // forward walks only).
    for (FMI_search *f : {dflt.get(), wide.get(), narrow.get()}) {
        const int64_t stale = bwd_start_stale_l_seeds(*f, b, 19, 20);
        CAPTURE(f->cp_wide);
        CAPTURE(f->compact_occ());
        CHECK(stale > 0);
    }
}

TEST_CASE("paired counts (--low-memory): the seeding drivers give the same seeds"
          * doctest::test_suite("unit/fmi")) {
    // The paired compact layout's drivers (PL = 2: backwardExt_konly_ab<A, CP_PAIRED>,
    // the paired forward and full steps, the paired SA walk) against the default
    // layout's seeds on the same index, as the span-relative test above does: the
    // same repeated-block reference and reads, the bwtSeed round walking forward
    // only and with its walks' right-to-left start, and a depth-4 seed jump table
    // on each index (built through seed_jump_children_t<2> on the paired one), with
    // a check that the start ended walks on both layouts.
    std::mt19937 rng(20261124);
    const std::string block = bwa_tests::random_acgt(rng, 700);
    std::vector<bwa_tests::Contig> ref;
    for (int c = 0; c < 3; c++) {
        std::string seq = bwa_tests::random_acgt(rng, 900);
        for (int copy = 0; copy < 3; copy++) {
            std::string d = block;
            for (size_t i = (size_t)(37 * (c * 3 + copy)) % 61; i < d.size(); i += 61 + c + copy)
                d[i] = mutate_base(rng, d[i]);
            seq += d + bwa_tests::random_acgt(rng, 150 + (size_t)(rng() % 200));
        }
        ref.push_back({"q" + std::to_string(c), seq});
    }
    std::vector<std::vector<uint8_t>> reads;
    for (int r = 0; r < 120; r++) {
        const std::string &src = ref[(size_t)r % ref.size()].seq;
        const size_t len = 30 + (size_t)(rng() % 171);
        std::string q = src.substr((size_t)(rng() % (src.size() - len)), len);
        const int nmis = (int)(rng() % 5);
        for (int k = 0; k < nmis; k++) {
            const size_t at = (size_t)(rng() % len);
            q[at] = (rng() % 8 == 0) ? 'N' : mutate_base(rng, q[at]);
        }
        if (r & 1) q = bwa_tests::revcomp(q);
        reads.push_back(bwa_tests::nt4(q));
    }
    reads.push_back(bwa_tests::nt4(block.substr(100, 150)));   // a read in every copy of the block

    bwa_tests::TempIndex base(ref);
    std::unique_ptr<FMI_search> dflt = load_layout(base.prefix(), /*compact=*/false);
    std::unique_ptr<FMI_search> paired = load_paired(base.prefix());
    REQUIRE(paired->tsa_build(2) > 0);   // the paired SA walk resolves through the text samples
    {
        const bwa_tests::ScopedEnv jump("BWA3_BWTSEED_JUMP", "4");
        for (FMI_search *f : {dflt.get(), paired.get()}) {
            f->build_seed_jump_table(2);
            REQUIRE(f->seed_jump_built());
        }
    }

    LockstepGlobals restore;   // a failed REQUIRE must not leak the widths into later tests
    SeedBatch b(reads);
    size_t n_seeds = 0;
    bool multi = false;
    for (int32_t bwd : {0, 1}) {
        for (int32_t width : {1, 5, 16}) {
            g_bwtseed_bwd_start = bwd;
            g_smem_lockstep_n = width;
            g_bwtseed_lockstep_n = width;
            g_bwtseed_lockstep = 1;
            for (int min_len : {1, 8, 19}) {
                CAPTURE(bwd);
                CAPTURE(width);
                CAPTURE(min_len);
                const auto want = seed_rounds(*dflt, b, min_len, /*t=*/3, /*max_intv=*/20);
                const auto got = seed_rounds(*paired, b, min_len, /*t=*/3, /*max_intv=*/20);
                REQUIRE(want.size() == got.size());
                for (size_t round = 0; round < want.size(); round++) {
                    CAPTURE(round);
                    CHECK(got[round] == want[round]);
                    n_seeds += want[round].size();
                    for (const SeedKey &k : want[round]) multi |= std::get<4>(k) > 1;
                }
            }
        }
    }
    MESSAGE("seeds compared: " << n_seeds);
    CHECK(n_seeds > 0);
    CHECK(multi);   // some interval spans several rows, so the general loops ran
    // The right-to-left start ran on both layouts (else the bwd leg compared
    // forward walks only).
    for (FMI_search *f : {dflt.get(), paired.get()}) {
        const int64_t stale = bwd_start_stale_l_seeds(*f, b, 19, 20);
        CAPTURE(f->compact_occ());
        CHECK(stale > 0);
    }
}
