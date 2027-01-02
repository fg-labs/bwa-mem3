// test/unit/test_mem_pair_pairing.cpp -- pair selection (mem_pair) and the
// paired-end MAPQ and proper-pair decision (mem_pair_resolve_batch_post).
//
// mem_pair picks, among every combination of the two ends' hits, the pair with
// the best pair score, and reports the runner-up score and how many pairs come
// close to it. mem_pair_resolve_batch_post turns that into the records' FLAG 0x2
// and MAPQ. Only the pair score's insert-size term had a test
// (test_mem_pair_negative_score.cpp): a pair-window bound made exclusive, a tie
// broken differently, or a slip in the MAPQ recombination would change output
// on every paired-end run and pass the suite.
//
// mem_pair is checked against a brute-force oracle written from bwa's
// documented model (bwa 0.7.x bwamem_pair.c, mem_pair): every two hits of
// different ends (primary-assembly hits only: each end's first n_pri), ordered
// by forward-strand position, whose orientation (strand of the upstream hit,
// strand of the downstream hit) is fitted and whose
// distance lies inside that orientation's [low, high], scores
// s1 + s2 + .721 * log(2 * erfc(|z| / sqrt 2)) * a + .499, truncated and floored
// at 0, with z = (distance - mean) / std; ties go to the larger
// hash_64((k << 32 | i) ^ id << 8), k < i the two hits' ranks in that position
// order, with id << 8 taken as bwa's compilers compute it: a 32-bit shift, then
// sign extension to 64 bits (oracle_id_bits). hash_64 is bwa's 64-bit integer
// hash (Thomas Wang's mix, bwa utils.h); the oracle carries its own copy
// (wang_hash64.h), so that a change to the library's hash, which would move
// every tie-break in the output, is caught rather than followed. The oracle enumerates all pairs instead of sweeping, so
// a sweep that stops early or skips a hit disagrees with it.
//
// The MAPQ cases are worked by hand from the same model (bwa's mem_sam_pe):
// q_pe = 6.02 * (o - max(sub, s1 + s2 - U)) / a, less 4.343 * ln(n_sub + 1),
// capped at 60 and scaled by 1 - (frac_rep1 + frac_rep2) / 2; each end's MAPQ is
// raised to min(q_pe, its single-end MAPQ + 40) and capped at
// 6.02 * (score - csub) / a; a pair scoring no better than the two ends apart
// (o <= s1 + s2 - U) is not proper; under --meth the margin o - subo is also
// capped at o + 4a minus both ends' second-best scores. When no pair is
// resolved, 0x2 follows the unpaired rule (mem_proper_pair_extra_flag), checked
// at its window edges. Mate rescue is off in these cases
// (MEM_F_NO_RESCUE, i.e. -S), which is what lets them run without an index:
// the resolve then reads only the regions, the insert-size model and the
// contig offsets.

#include "doctest/doctest.h"
#include "capped_list.h"
#include "bwamem.h"
#include "bntseq.h"
#include "wang_hash64.h"
#include "run_in_child.h"
#include "temp_dir.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

namespace {

struct OptGuard {
    mem_opt_t *o;
    OptGuard() : o(mem_opt_init()) {}
    ~OptGuard() { free(o); }
};

// A hand-built bntseq_t: `n` contigs of `len` bases laid end to end. Pairing
// reads only l_pac and each contig's offset.
struct Bns {
    bntseq_t b;
    std::vector<bntann1_t> anns;
    Bns(int n, int64_t len) : anns((size_t)n) {
        memset(&b, 0, sizeof(b));
        for (int i = 0; i < n; ++i) {
            memset(&anns[(size_t)i], 0, sizeof(bntann1_t));
            anns[(size_t)i].offset = (int64_t)i * len;
            anns[(size_t)i].len = (int32_t)len;
        }
        b.l_pac = (int64_t)n * len;
        b.n_seqs = n;
        b.anns = anns.data();
    }
    // A forward region at contig-relative [pos, pos + len), query [qb, qb + len).
    mem_alnreg_t fwd(int rid, int64_t pos, int score, int len = 100, int qb = 0) const {
        mem_alnreg_t a;
        memset(&a, 0, sizeof(a));
        a.rid = rid;
        a.rb = anns[(size_t)rid].offset + pos;
        a.re = a.rb + len;
        a.qb = qb;
        a.qe = qb + len;
        a.score = a.truesc = score;
        a.seedcov = len;
        a.secondary = a.secondary_all = -1;
        return a;
    }
    // A reverse region whose forward-strand span is contig-relative [pos, pos + len).
    mem_alnreg_t rev(int rid, int64_t pos, int score, int len = 100, int qb = 0) const {
        mem_alnreg_t a = fwd(rid, pos, score, len, qb);
        const int64_t fwd_end = anns[(size_t)rid].offset + pos + len;
        a.rb = 2 * b.l_pac - fwd_end;
        a.re = a.rb + len;
        return a;
    }
};

// The -I 300,30 model: FR fitted with mean 300, std 30 and window
// [(int)(300 - 120 + .499), (int)(300 + 120 + .499)] = [180, 420]; the other
// three orientations failed.
void pes_i300(mem_pestat_t pes[4]) {
    memset(pes, 0, 4 * sizeof(mem_pestat_t));
    for (int d = 0; d < 4; ++d) pes[d].failed = 1;
    pes[1].failed = 0;
    pes[1].avg = 300;
    pes[1].std = 30;
    pes[1].low = 180;
    pes[1].high = 420;
}

// ---- mem_pair oracle ---------------------------------------------------------

struct Hit {
    uint64_t x;    // rid << 32 | contig-relative forward position (reverse: last base)
    uint64_t y;    // score << 32 | index << 2 | strand << 1 | end
};

struct PairResult {
    int ret, sub, n_sub;
    int z[2];
};

// The bits `id << 8` contributes to the tie key: the low 32 bits of id * 256,
// sign-extended from bit 31 (what every supported compiler emits for bwa's
// overflowing int shift). Written with a mask and an explicit bit-31 test,
// independently of mem_pair_tie_key's casts. With zero_extend, bit 31 is not
// propagated: the plausible-but-wrong reading the boundary test must reject.
uint64_t oracle_id_bits(int id, bool zero_extend = false) {
    uint64_t v = ((uint64_t)(uint32_t)id * 256u) & 0xffffffffu;
    if (!zero_extend && (v & 0x80000000u)) v |= 0xffffffff00000000ULL;
    return v;
}

// Only each end's first n_pri[r] hits (the primary-assembly ones) can pair.
PairResult oracle_pair(const mem_opt_t *opt, const Bns &B, const mem_pestat_t pes[4],
                       const std::vector<mem_alnreg_t> regs[2], int id, const int n_pri[2],
                       bool zero_extend = false) {
    const int64_t l_pac = B.b.l_pac;
    std::vector<Hit> h;
    for (int r = 0; r < 2; ++r) {
        for (size_t i = 0; i < (size_t)n_pri[r]; ++i) {
            const mem_alnreg_t &e = regs[r][i];
            const bool rev = e.rb >= l_pac;
            const int64_t f = rev ? 2 * l_pac - 1 - e.rb : e.rb;
            Hit t;
            t.x = (uint64_t)e.rid << 32 | (uint64_t)(f - B.anns[(size_t)e.rid].offset);
            t.y = (uint64_t)e.score << 32 | (uint64_t)i << 2 | (uint64_t)rev << 1 | (uint64_t)r;
            h.push_back(t);
        }
    }
    std::sort(h.begin(), h.end(), [](const Hit &p, const Hit &q) {
        return p.x < q.x || (p.x == q.x && p.y < q.y);
    });
    struct Cand {
        uint64_t key;    // q << 32 | tie-break hash
        size_t k, i;
    };
    std::vector<Cand> u;
    for (size_t i = 0; i < h.size(); ++i) {
        for (size_t k = 0; k < i; ++k) {
            if ((h[k].y & 1) == (h[i].y & 1)) continue;  // same end
            const int dir = (int)((h[k].y >> 1 & 1) << 1 | (h[i].y >> 1 & 1));
            if (pes[dir].failed) continue;
            const int64_t dist = (int64_t)(h[i].x - h[k].x);
            if (dist < pes[dir].low || dist > pes[dir].high) continue;
            const double ns = pes[dir].std > 0 ? (dist - pes[dir].avg) / pes[dir].std : 0.;
            // Floored before the cast: far out in the tail erfc underflows to 0
            // and the score is -inf, which no int can hold.
            const double qd = (double)(h[i].y >> 32) + (double)(h[k].y >> 32)
                              + .721 * log(2. * erfc(fabs(ns) * M_SQRT1_2)) * opt->a + .499;
            const int q = qd > 0. ? (int)qd : 0;
            const uint64_t y = (uint64_t)k << 32 | i;
            Cand c;
            c.key = (uint64_t)q << 32 | (bwa_tests::wang_hash64(y ^ oracle_id_bits(id, zero_extend)) & 0xffffffffu);
            c.k = k;
            c.i = i;
            u.push_back(c);
        }
    }
    PairResult res;
    res.z[0] = res.z[1] = -7;
    if (u.empty()) {
        res.ret = res.sub = res.n_sub = 0;
        return res;
    }
    // Equal keys (a 32-bit hash collision) are ordered by (k, i), as the model's
    // (key, k << 32 | i) pairs are, so the order is total.
    std::sort(u.begin(), u.end(), [](const Cand &p, const Cand &q) {
        return p.key < q.key || (p.key == q.key && (p.k < q.k || (p.k == q.k && p.i < q.i)));
    });
    const Cand &best = u.back();
    res.ret = (int)(best.key >> 32);
    res.sub = u.size() > 1 ? (int)(u[u.size() - 2].key >> 32) : 0;
    const int tmp = std::max(opt->a + opt->b,
                             std::max(opt->o_del + opt->e_del, opt->o_ins + opt->e_ins));
    res.n_sub = 0;
    for (size_t j = 0; j + 1 < u.size(); ++j)
        if (res.sub - (int)(u[j].key >> 32) <= tmp) ++res.n_sub;
    res.z[h[best.i].y & 1] = (int)(h[best.i].y >> 2 & 0x3fffffff);
    res.z[h[best.k].y & 1] = (int)(h[best.k].y >> 2 & 0x3fffffff);
    return res;
}

PairResult run_pair(const mem_opt_t *opt, const Bns &B, const mem_pestat_t pes[4],
                    std::vector<mem_alnreg_t> regs[2], int id, const int n_pri_in[2] = NULL) {
    mem_alnreg_v a[2];
    for (int r = 0; r < 2; ++r) {
        a[r].n = a[r].m = regs[r].size();
        a[r].a = regs[r].empty() ? NULL : regs[r].data();
        a[r].capped = NULL;
    }
    bseq1_t s[2];
    memset(s, 0, sizeof(s));
    int n_pri[2] = {(int)regs[0].size(), (int)regs[1].size()};
    if (n_pri_in) n_pri[0] = n_pri_in[0], n_pri[1] = n_pri_in[1];
    PairResult res;
    res.z[0] = res.z[1] = -7;
    res.ret = mem_pair(opt, &B.b, NULL, pes, s, a, id, &res.sub, &res.n_sub, res.z, n_pri);
    return res;
}

void check_pair(const PairResult &got, const PairResult &want) {
    CHECK(got.ret == want.ret);
    CHECK(got.sub == want.sub);
    CHECK(got.n_sub == want.n_sub);
    CHECK(got.z[0] == want.z[0]);
    CHECK(got.z[1] == want.z[1]);
}

// ---- the resolve half ---------------------------------------------------------

struct Resolved {
    int paired, extra_flag;
    int z[2], q_se[2], n_pri[2];
};

// Runs mem_pair_resolve_batch_post with mate rescue off. `regs` is resolved in
// place (mem_mark_primary_se reorders it), so z indexes the reordered vectors.
// capped0, capped1: the chains --extend-csub dropped on each end.
Resolved resolve(mem_opt_t *opt, const Bns &B, const mem_pestat_t pes[4],
                 std::vector<mem_alnreg_t> regs[2], uint64_t id, mem_capped_t *capped0 = NULL,
                 mem_capped_t *capped1 = NULL) {
    opt->flag |= MEM_F_NO_RESCUE;
    mem_alnreg_v a[2];
    for (int r = 0; r < 2; ++r) {
        a[r].n = a[r].m = regs[r].size();
        a[r].a = regs[r].data();
        a[r].capped = r == 0 ? capped0 : capped1;
    }
    bseq1_t s[2];
    memset(s, 0, sizeof(s));
    mem_cache *mmc = (mem_cache *)calloc(1, sizeof(mem_cache));
    REQUIRE(mmc != NULL);
    int32_t gcnt = 0;
    Resolved out;
    memset(&out, 0, sizeof(out));
    out.z[0] = out.z[1] = -7;
    out.q_se[0] = out.q_se[1] = -7;
    mem_pair_resolve_batch_post(opt, &B.b, NULL, pes, id, s, a, NULL, mmc, gcnt, 0, out.n_pri,
                                out.z, out.q_se, &out.extra_flag, &out.paired);
    free(mmc);
    return out;
}

// Every region's secondary_all, in the (reordered) region order: the links
// the XA tag is built from.
std::vector<int> links(const std::vector<mem_alnreg_t> &regs) {
    std::vector<int> v;
    for (const mem_alnreg_t &r : regs) v.push_back(r.secondary_all);
    return v;
}

}  // namespace

TEST_CASE("projection PE caps use corresponding end loci and conservative surviving SE caps"
          * doctest::test_suite("unit/pair")) {
    OptGuard g;
    Bns B(1, 10000);
    mem_meth_blind_pe_t b{};
    std::vector<mem_alnreg_t> shadow[2] = {{B.fwd(0, 100, 100)}, {B.rev(0, 300, 100)}};
    for (int e = 0; e < 2; ++e) b.a[e] = {1, 1, shadow[e].data(), 0};
    b.on = b.paired = b.placement_matching = 1;
    b.q[0] = 17; b.q[1] = 31;
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &shadow[0][0]) == 17);
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 1, &shadow[1][0]) == 31);
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &shadow[1][0]) == 0);
    auto absent = B.fwd(0, 800, 100);
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 1, &absent) == 0);
    b.a[1].n = 0; b.paired = 0;
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 1, &absent) == 0);
    // A broad emitted segment overlaps two independent split survivors.
    shadow[0] = {B.fwd(0, 100, 40, 40, 0), B.fwd(0, 160, 40, 40, 60)};
    shadow[0][1].frac_rep = .5f;
    b.a[0] = {2, 2, shadow[0].data(), 0};
    auto broad = B.fwd(0, 100, 100);
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &broad, false) == 30);
    std::reverse(shadow[0].begin(), shadow[0].end());
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &broad, false) == 30);
    for (auto &r : shadow[0]) r.secondary = 0;
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &broad, false) == 0);
    b.on = 0;
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &broad) == 255);
}

TEST_CASE("original-index PE caps use the MAPQ an unpaired shadow writes for each region"
          * doctest::test_suite("unit/pair")) {
    OptGuard g;
    Bns B(1, 10000);
    // The shadow emits X first (MAPQ 30) and Y, the real end's region, as a supplementary record:
    // the SE emitter lowers Y's single-end MAPQ (60) to X's.
    std::vector<mem_alnreg_t> real = {B.fwd(0, 160, 40, 40, 60), B.fwd(0, 100, 40, 40, 0)};
    std::vector<mem_alnreg_t> shadow = {B.fwd(0, 100, 40, 40, 0), B.fwd(0, 160, 40, 40, 60)};
    shadow[0].frac_rep = .5f;
    shadow[0].dedup_re_rank = 1;
    shadow[1].dedup_re_rank = 0;
    mem_meth_blind_pe_t b{};
    b.on = 1;
    b.a[0] = {2, 2, shadow.data(), 0};
    b.orig[0] = real.data();
    REQUIRE(mem_approx_mapq_se(g.o, &shadow[0]) == 30);
    REQUIRE(mem_approx_mapq_se(g.o, &shadow[1]) == 60);
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[1], false) == 30);
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[0], false) == 30);
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[0], true) == 30);
    g.o->flag |= MEM_F_KEEP_SUPP_MAPQ; // -q: the supplementary keeps its own MAPQ
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[0], false) == 60);
    g.o->flag &= ~MEM_F_KEEP_SUPP_MAPQ;
    g.o->supp_rep_hard_cap = 3;
    shadow[1].chain_n_hits = 3; // a repetitive supplementary is written at 0
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[0], false) == 0);
    // A paired shadow writes its ALT record (pair=false is the ALT record's call) at the
    // single-end MAPQ, not lowered, or 0 once hard-capped; its selected end keeps its own.
    shadow[0].is_alt = shadow[1].is_alt = real[0].is_alt = real[1].is_alt = 1;
    b.paired = 1;
    b.z[0] = 0;
    b.n_pri[0] = 1; // region 1 is the ALT slot the paired shadow writes
    REQUIRE(mem_pe_alt_slot(g.o, &b.a[0], b.n_pri[0]) == 1);
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[0], false) == 0);
    // A hard-capped ALT region that is not the shadow's ALT slot is not written by the shadow:
    // it keeps its single-end MAPQ.
    b.n_pri[0] = 2;
    REQUIRE(mem_pe_alt_slot(g.o, &b.a[0], b.n_pri[0]) == -1);
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[0], false) == 60);
    b.n_pri[0] = 1;
    shadow[0].chain_n_hits = 3;
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[1], false) == 30);
    g.o->supp_rep_hard_cap = 0;
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[0], false) == 60);
    b.paired = 0;
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[0], false) == 60); // an ALT record is not lowered
    shadow[0].is_alt = shadow[1].is_alt = real[0].is_alt = real[1].is_alt = 0;
    // A region the shadow does not write (below -T) keeps its single-end MAPQ: it is not lowered
    // to the first record's.
    g.o->T = 45;
    shadow[0].score = shadow[0].truesc = 50;
    shadow[1].score = shadow[1].truesc = 42;
    const int below = mem_approx_mapq_se(g.o, &shadow[1]);
    REQUIRE(below > mem_approx_mapq_se(g.o, &shadow[0]));
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[0], false) == below);
    shadow[0].score = shadow[0].truesc = shadow[1].score = shadow[1].truesc = 40;
    g.o->T = 30;
    shadow[0].secondary = 0; // a secondary match still caps at 0
    CHECK(mem_meth_blind_pe_cap(g.o, &b, 0, &real[1], false) == 0);
}

TEST_CASE("mem_pair: random hit sets agree with an all-pairs oracle"
          * doctest::test_suite("unit/pair")) {
    OptGuard g;
    Bns B(3, 20000);
    std::mt19937_64 rng(2610);
    int paired = 0, with_sub = 0;
    for (int iter = 0; iter < 400; ++iter) {
        CAPTURE(iter);
        mem_pestat_t pes[4];
        for (int d = 0; d < 4; ++d) {
            pes[d].failed = (int)(rng() % 3 == 0);
            pes[d].avg = 150 + (double)(rng() % 300);
            pes[d].std = (double)(rng() % 60);          // 0 included: the std == 0 guard
            pes[d].low = 1 + (int)(rng() % 150);
            pes[d].high = pes[d].low + (int)(rng() % 500);
        }
        std::vector<mem_alnreg_t> regs[2];
        for (int r = 0; r < 2; ++r) {
            const int n = 1 + (int)(rng() % 6);
            for (int i = 0; i < n; ++i) {
                const int rid = (int)(rng() % 2);
                const int64_t pos = 1000 + (int64_t)(rng() % 900);
                const int score = 30 + (int)(rng() % 90);
                regs[r].push_back(rng() % 2 ? B.rev(rid, pos, score) : B.fwd(rid, pos, score));
            }
        }
        // Now and then the last hits of an end are ALT hits, past n_pri.
        int n_pri[2];
        for (int r = 0; r < 2; ++r) {
            n_pri[r] = (int)regs[r].size();
            if (rng() % 4 == 0) n_pri[r] -= (int)(rng() % regs[r].size());
        }
        const int id = (int)(rng() % 100000);
        const PairResult want = oracle_pair(g.o, B, pes, regs, id, n_pri);
        const PairResult got = run_pair(g.o, B, pes, regs, id, n_pri);
        check_pair(got, want);
        paired += want.ret > 0;
        with_sub += want.sub > 0;
        // Every eighth set again with one end's primary count at zero (no
        // random draws, so the sets above are unchanged): no pair can form.
        if (iter % 8 == 0) {
            int n_pri0[2] = {n_pri[0], n_pri[1]};
            n_pri0[(iter / 8) % 2] = 0;
            const PairResult want0 = oracle_pair(g.o, B, pes, regs, id, n_pri0);
            const PairResult got0 = run_pair(g.o, B, pes, regs, id, n_pri0);
            CHECK(want0.ret == 0);
            check_pair(got0, want0);
        }
    }
    // Both outcomes must be common, or the comparison proves little.
    CHECK(paired > 100);
    CHECK(with_sub > 50);
}

TEST_CASE("mem_pair: equal-score ties at and past id 2^23 follow the sign-extended key"
          * doctest::test_suite("unit/pair")) {
    // Read 1 forward at [1000, 1100); read 2 has two reverse hits whose last
    // bases sit at FR distances 270 and 330: equally far from the -I 300,30 mean
    // and equally scored, so both candidate pairs get the same q and the tie
    // key alone picks the winner. From id 2^23 on, id << 8 reaches bit 31 of an
    // int, so the key depends on how that bit is extended to 64 bits.
    OptGuard g;
    Bns B(1, 100000);
    mem_pestat_t pes[4];
    pes_i300(pes);
    const int ids[] = {(1 << 23) - 1, 1 << 23, (1 << 23) + 1, (1 << 23) + 2, (1 << 23) + 3,
                       (1 << 23) + 4, (1 << 23) + 5, (1 << 23) + 6, (1 << 23) + 7,
                       0x00FFFFFF, 0x01234567, INT32_MAX, -1, INT32_MIN};
    const int n_pri[2] = {1, 2};
    int discriminating = 0;
    for (int id : ids) {
        CAPTURE(id);
        std::vector<mem_alnreg_t> regs[2];
        regs[0].push_back(B.fwd(0, 1000, 100));
        regs[1].push_back(B.rev(0, 1000 + 270 - 99, 100));
        regs[1].push_back(B.rev(0, 1000 + 330 - 99, 100));
        const PairResult want = oracle_pair(g.o, B, pes, regs, id, n_pri);
        const PairResult zext = oracle_pair(g.o, B, pes, regs, id, n_pri, true);
        // Both candidates pair and tie: the runner-up scores the same as the best.
        REQUIRE(want.ret > 0);
        CHECK(want.sub == want.ret);
        check_pair(run_pair(g.o, B, pes, regs, id), want);
        // Below 2^23 bit 31 is clear and the two readings agree.
        if (id >= 0 && id < (1 << 23)) CHECK(zext.z[1] == want.z[1]);
        discriminating += zext.z[1] != want.z[1];
    }
    // At least one id must pick a different pair under the zero-extended key,
    // or this test could not tell the two readings apart.
    CHECK(discriminating > 0);
}

TEST_CASE("mem_pair: the pair window is inclusive at both ends"
          * doctest::test_suite("unit/pair")) {
    // Read 1 forward at [1000, 1100); read 2 reverse with its last base at
    // 1000 + d, so the FR distance is d. The window is [180, 420].
    OptGuard g;
    Bns B(1, 100000);
    mem_pestat_t pes[4];
    pes_i300(pes);
    const struct {
        int64_t d;
        bool pairs;
    } cases[] = {{179, false}, {180, true}, {420, true}, {421, false}};
    for (const auto &c : cases) {
        CAPTURE(c.d);
        std::vector<mem_alnreg_t> regs[2];
        regs[0].push_back(B.fwd(0, 1000, 100));
        regs[1].push_back(B.rev(0, 1000 + c.d - 99, 100));
        const PairResult got = run_pair(g.o, B, pes, regs, 1);
        CHECK((got.ret > 0) == c.pairs);
        if (c.pairs) {
            CHECK(got.z[0] == 0);
            CHECK(got.z[1] == 0);
        }
    }
}

TEST_CASE("mem_pair: many tied hits and batches that reuse or nudge the statistics agree with the oracle"
          * doctest::test_suite("unit/pair")) {
    // mem_pair memoises the insert-size term per thread and batch (PairPenaltyMemo) and picks
    // the best pair in one scan (mem_pair_pick). Here consecutive calls on this thread keep the
    // same statistics (memo hits) or change exactly one field of one orientation (the memo must
    // re-key), and the ends hold many hits whose scores come from a small set, so the
    // candidate list is long and its scores tie heavily: sub and n_sub then depend on every
    // candidate, not just the top two.
    OptGuard g;
    Bns B(2, 50000);
    std::mt19937_64 rng(20261117);
    mem_pestat_t pes[4];
    for (int d = 0; d < 4; ++d) {
        pes[d].failed = d == 0;
        pes[d].avg = 300 + 40 * d;
        pes[d].std = d == 3 ? 0. : 25. + 10 * d;
        pes[d].low = 120;
        pes[d].high = 520 + 30 * d;
    }
    int many = 0, tied = 0;
    for (int iter = 0; iter < 300; ++iter) {
        CAPTURE(iter);
        if (iter % 3 == 2) {   // nudge one field of one orientation; the others keep their slots
            const int d = 1 + (int)(rng() % 3);
            switch (rng() % 4) {
            case 0: pes[d].low = 100 + (int)(rng() % 60); break;
            case 1: pes[d].high = 450 + (int)(rng() % 200); break;
            case 2: pes[d].avg += (double)(rng() % 7) - 3.; break;
            default: pes[d].std = (double)(rng() % 50); break;   // 0 included
            }
        }
        std::vector<mem_alnreg_t> regs[2];
        for (int r = 0; r < 2; ++r) {
            const int n = 8 + (int)(rng() % 40);
            for (int i = 0; i < n; ++i) {
                const int rid = (int)(rng() % 2);
                const int64_t pos = 2000 + (int64_t)(rng() % 1500);
                const int score = 90 + 2 * (int)(rng() % 4);
                regs[r].push_back(rng() % 2 ? B.rev(rid, pos, score) : B.fwd(rid, pos, score));
            }
        }
        const int n_pri[2] = {(int)regs[0].size(), (int)regs[1].size()};
        const int id = (int)(rng() % 1000000);
        const PairResult want = oracle_pair(g.o, B, pes, regs, id, n_pri);
        const PairResult got = run_pair(g.o, B, pes, regs, id, n_pri);
        check_pair(got, want);
        many += want.n_sub >= 10;
        tied += want.ret > 0 && want.sub == want.ret;
    }
    // The long, tied lists must actually occur.
    CHECK(many > 100);
    CHECK(tied > 30);
}

TEST_CASE("mem_proper_pair_extra_flag: the unpaired rule's window is inclusive"
          * doctest::test_suite("unit/pair")) {
    // When no pair is resolved (an end with two primary hits, or no pair in the
    // window), 0x2 is set iff the two ends' emitted regions lie at a distance
    // inside their orientation's window: low <= d <= high (bwa's mem_sam_pe).
    // Read 1 forward at [1000, 1100), read 2 reverse with its last base at
    // 1000 + d: FR at distance d, window [180, 420].
    OptGuard g;
    Bns B(1, 100000);
    mem_pestat_t pes[4];
    pes_i300(pes);
    const struct {
        int64_t d;
        int flag;
    } cases[] = {{179, 0}, {180, 2}, {420, 2}, {421, 0}};
    for (const auto &c : cases) {
        CAPTURE(c.d);
        mem_alnreg_t r0 = B.fwd(0, 1000, 100), r1 = B.rev(0, 1000 + c.d - 99, 100);
        mem_alnreg_v a[2];
        a[0].n = a[0].m = 1;
        a[0].a = &r0;
        a[1].n = a[1].m = 1;
        a[1].a = &r1;
        const int which[2] = {0, 0};
        CHECK(mem_proper_pair_extra_flag(g.o, B.b.l_pac, a, which, pes) == c.flag);
    }
}

TEST_CASE("mem_pair_resolve_batch_post: a repeat end placed by its mate gets min(q_pe, 40)"
          * doctest::test_suite("unit/pair")) {
    // End 0 has three equal 100-point hits, on contigs 0, 1 and 2; its mate is
    // unique on contig 1, 299 bp downstream of the contig-1 copy. Only that copy
    // pairs: o = 200, no runner-up, so subo = 200 - U and q_pe = (int)(6.02 * U +
    // .499): 102 -> 60 at U 17, (int)(24.08 + .499) = 24 at U 4. End 0 alone
    // has MAPQ 0 (an equal second hit), so its MAPQ is min(q_pe, 0 + 40): 40,
    // 24. The mate keeps 60.
    const struct {
        int U, q0;
    } cases[] = {{17, 40}, {4, 24}};
    int switched = 0, kept = 0;
    for (const auto &c : cases) {
        for (uint64_t id = 0; id < 12; ++id) {
            CAPTURE(c.U);
            CAPTURE(id);
            OptGuard g;
            g.o->pen_unpaired = c.U;
            Bns B(3, 100000);
            mem_pestat_t pes[4];
            pes_i300(pes);
            std::vector<mem_alnreg_t> regs[2];
            regs[0].push_back(B.fwd(0, 1000, 100));
            regs[0].push_back(B.fwd(1, 1000, 100));
            regs[0].push_back(B.fwd(2, 1000, 100));
            regs[1].push_back(B.rev(1, 1200, 100));
            const Resolved r = resolve(g.o, B, pes, regs, id);
            REQUIRE(r.paired == 1);
            CHECK(r.extra_flag == 3);
            REQUIRE(r.z[0] >= 0);
            REQUIRE(r.z[0] < 3);
            CHECK(regs[0][(size_t)r.z[0]].rid == 1);
            CHECK(r.q_se[0] == c.q0);
            CHECK(r.q_se[1] == 60);
            // The chosen copy heads the secondary_all tree the XA tag is built
            // from: it has none, and the other two point at it.
            CHECK(regs[0][(size_t)r.z[0]].secondary_all == -1);
            for (int j = 0; j < 3; ++j)
                if (j != r.z[0]) CHECK(regs[0][(size_t)j].secondary_all == r.z[0]);
            // Whether the copy was already the single-end primary depends on the
            // read id's hash; count both so the switch is known to have run.
            if (regs[0][0].rid == 1) ++kept;
            else ++switched;
        }
    }
    CHECK(switched > 0);
    CHECK(kept > 0);
}

TEST_CASE("mem_pair_resolve_batch_post: near runners-up lower q_pe"
          * doctest::test_suite("unit/pair")) {
    // End 0: A at [1000, 1100) scoring 100 and B at [1010, 1110) scoring 96 over
    // the same read bases (B is A's secondary: A.sub = 96, A.sub_n = 1 since
    // 100 - 96 <= 7). The mate at [1200, 1300) reverse pairs with both: A at 299
    // (o = 200), B at 289 (z = -11/30: .721 * ln(2 erfc(.25927)) = .2567,
    // (int)(196.7557) = 196). subo = max(196, 183) = 196; q_pe = (int)(6.02 * 4 +
    // .499) = 24, less (int)(4.343 * ln 2 + .499) = 3 for n_sub = 1: 21.
    // A alone: (int)(6.02 * 4 * (3/ln 100)^2 + .499) = 10, less 3 for sub_n: 7,
    // raised to min(21, 47) = 21. The mate stays at 60.
    OptGuard g;
    Bns B(1, 100000);
    mem_pestat_t pes[4];
    pes_i300(pes);
    std::vector<mem_alnreg_t> regs[2];
    regs[0].push_back(B.fwd(0, 1010, 96));
    regs[0].push_back(B.fwd(0, 1000, 100));
    regs[1].push_back(B.rev(0, 1200, 100));
    const Resolved r = resolve(g.o, B, pes, regs, 5);
    REQUIRE(r.paired == 1);
    CHECK(r.extra_flag == 3);
    CHECK(r.z[0] == 0);
    CHECK(regs[0][0].score == 100);
    CHECK(r.q_se[0] == 21);
    CHECK(r.q_se[1] == 60);
}

TEST_CASE("mem_pair_resolve_batch_post: --extend-csub charges a dropped chain only on its part of the read"
          * doctest::test_suite("unit/pair")) {
    // End 0 is [1000, 1100), read bases [0, 100) of a 200 base read; the mate at
    // [1200, 1300) reverse pairs with it at 299: o = 200, no runner-up, and the
    // ends apart score 183, so q_pe = (int)(6.02 * 17 + .499) -> 60 and both ends
    // get 60. Chains of weight 99 were dropped.
    OptGuard g;
    g.o->extend_csub = 1;
    Bns B(1, 100000);
    mem_pestat_t pes[4];
    pes_i300(pes);
    std::vector<mem_alnreg_t> regs[2];
    regs[0].push_back(B.fwd(0, 1000, 100));
    regs[1].push_back(B.rev(0, 1200, 100));
    SUBCASE("end 0, on the other half of the read: no charge") {
        bwa_tests::CappedList dropped({{99, 100, 200}});
        const Resolved r = resolve(g.o, B, pes, regs, 7, dropped.get());
        REQUIRE(r.paired == 1);
        CHECK(regs[0][0].sub == 0);
        CHECK(r.q_se[0] == 60);
        CHECK(r.q_se[1] == 60);
    }
    SUBCASE("end 0, on the same bases: its sub") {
        // sub = min(99, 100 - 1) = 99; end 0 alone: (int)(6.02 * .424376 + .499) = 3.
        // The estimated pair score is 99 * 100 / 100 = 99, below 183: q_pe stays 60,
        // and end 0 is raised to min(60, 3 + 40) = 43.
        bwa_tests::CappedList dropped({{99, 0, 100}});
        const Resolved r = resolve(g.o, B, pes, regs, 7, dropped.get());
        REQUIRE(r.paired == 1);
        CHECK(regs[0][0].sub == 99);
        CHECK(r.q_se[0] == 43);
        CHECK(r.q_se[1] == 60);
    }
    SUBCASE("both ends, on the same bases: the pair's runner-up too") {
        // The estimated pair score is 99 + 99 = 198, above 183: q_pe = (int)(6.02 * 2 + .499)
        // = 12. Each end alone is 3, so both become min(12, 3 + 40) = 12.
        bwa_tests::CappedList dropped({{99, 0, 100}});
        const Resolved r = resolve(g.o, B, pes, regs, 7, dropped.get(), dropped.get());
        REQUIRE(r.paired == 1);
        CHECK(regs[0][0].sub == 99);
        CHECK(regs[1][0].sub == 99);
        CHECK(r.q_se[0] == 12);
        CHECK(r.q_se[1] == 12);
    }
    SUBCASE("both ends, on the other half of the read: no charge") {
        bwa_tests::CappedList dropped({{99, 100, 200}});
        const Resolved r = resolve(g.o, B, pes, regs, 7, dropped.get(), dropped.get());
        REQUIRE(r.paired == 1);
        CHECK(regs[1][0].sub == 0);
        CHECK(r.q_se[0] == 60);
        CHECK(r.q_se[1] == 60);
    }
}

TEST_CASE("mem_pair_resolve_batch_post: repetitive seeds and a tandem hit scale MAPQ"
          * doctest::test_suite("unit/pair")) {
    OptGuard g;
    Bns B(1, 100000);
    mem_pestat_t pes[4];
    pes_i300(pes);
    SUBCASE("frac_rep 0.5 on end 0") {
        // q_pe = (int)(60 * (1 - .5 * (.5 + 0)) + .499) = 45. End 0 alone:
        // (int)(60 * .5 + .499) = 30, raised to min(45, 70) = 45. Mate: 60.
        std::vector<mem_alnreg_t> regs[2];
        regs[0].push_back(B.fwd(0, 1000, 100));
        regs[0][0].frac_rep = 0.5f;
        regs[1].push_back(B.rev(0, 1200, 100));
        const Resolved r = resolve(g.o, B, pes, regs, 7);
        REQUIRE(r.paired == 1);
        CHECK(r.q_se[0] == 45);
        CHECK(r.q_se[1] == 60);
    }
    SUBCASE("csub 95 on end 0") {
        // End 0 alone: sub = max(19, 95) = 95, (int)(6.02 * 5 * .424376 + .499) =
        // 13, raised to min(60, 53) = 53, then capped at the tandem score
        // (int)(6.02 * (100 - 95) + .499) = 30. Mate: 60.
        std::vector<mem_alnreg_t> regs[2];
        regs[0].push_back(B.fwd(0, 1000, 100));
        regs[0][0].csub = 95;
        regs[1].push_back(B.rev(0, 1200, 100));
        const Resolved r = resolve(g.o, B, pes, regs, 7);
        REQUIRE(r.paired == 1);
        CHECK(r.q_se[0] == 30);
        CHECK(r.q_se[1] == 60);
    }
}

TEST_CASE("mem_pair_resolve_batch_post: a pair no better than its ends apart is not proper"
          * doctest::test_suite("unit/pair")) {
    // The mate's last base is 420 bp past end 0's first (z = 4): o = (int)(200 +
    // .721 * ln(2 erfc(4 / sqrt 2)) + .499) = (int)(194.029) = 194. At U 7 the
    // ends apart score 193 < 194, so the pair is proper (q_pe (int)(6.02 +
    // .499) = 6, below each end's own 60). At U 6 they score 194, equal to o:
    // the pair is preferred only when strictly better, so no 0x2, and both ends
    // keep their own MAPQ (60) at index 0.
    const struct {
        int U, flag;
    } cases[] = {{7, 3}, {6, 1}};
    for (const auto &c : cases) {
        CAPTURE(c.U);
        OptGuard g;
        g.o->pen_unpaired = c.U;
        Bns B(1, 100000);
        mem_pestat_t pes[4];
        pes_i300(pes);
        std::vector<mem_alnreg_t> regs[2];
        regs[0].push_back(B.fwd(0, 1000, 100));
        regs[1].push_back(B.rev(0, 1321, 100));
        const Resolved r = resolve(g.o, B, pes, regs, 9);
        REQUIRE(r.paired == 1);
        CHECK(r.extra_flag == c.flag);
        CHECK(r.z[0] == 0);
        CHECK(r.z[1] == 0);
        CHECK(r.q_se[0] == 60);
        CHECK(r.q_se[1] == 60);
        // Proper or not, nothing moves: each end's one region heads its own
        // (empty) XA tree.
        CHECK(links(regs[0]) == std::vector<int>{-1});
        CHECK(links(regs[1]) == std::vector<int>{-1});
    }
}

TEST_CASE("mem_pair_resolve_batch_post: an end with two primary hits is left unpaired"
          * doctest::test_suite("unit/pair")) {
    // A split read: end 0 is [1000, 1060) for read bases 0-59 (60) and contig 2
    // for bases 60-99 (40 >= -T 30), two primary hits. The pair with the mate
    // exists (o = 160), but an end with two primary hits is left to the
    // single-end path.
    OptGuard g;
    Bns B(3, 100000);
    mem_pestat_t pes[4];
    pes_i300(pes);
    std::vector<mem_alnreg_t> regs[2];
    regs[0].push_back(B.fwd(0, 1000, 60, 60, 0));
    regs[0].push_back(B.fwd(2, 5000, 40, 40, 60));
    regs[1].push_back(B.rev(0, 1200, 100));
    const Resolved r = resolve(g.o, B, pes, regs, 1);
    CHECK(r.n_pri[0] == 2);
    CHECK(r.paired == 0);
    CHECK(r.extra_flag == 1);
    // No pair, so no primary switch: both of end 0's hits (disjoint read
    // bases) stay primaries with no XA owner, in score order, and the mate's
    // one hit too.
    REQUIRE(regs[0].size() == 2);
    CHECK(regs[0][0].score == 60);
    CHECK(regs[0][1].score == 40);
    CHECK(links(regs[0]) == std::vector<int>({-1, -1}));
    CHECK(links(regs[1]) == std::vector<int>{-1});
}

TEST_CASE("mem_pair_resolve_batch_post: --meth caps q_pe by both ends' second hits"
          * doctest::test_suite("unit/pair")) {
    // Each end has a 99-point second hit over the same read bases on contig 2,
    // too far apart to pair; only the contig-0 hits pair (o = 200, subo = 183,
    // q_pe 60). End MAPQ alone: (int)(6.02 * 1 * .424376 + .499) = 3, less 3 for
    // sub_n = 1: 0. Without --meth each end is raised to min(60, 40) = 40. Under
    // --meth the pair margin is capped at o + 4a - (99 + 99) = 6:
    // q_pe = (int)(36.12 + .499) = 36, and each end gets min(36, 40) = 36.
    for (int meth = 0; meth <= 1; ++meth) {
        CAPTURE(meth);
        OptGuard g;
        g.o->meth_mode = meth;
        Bns B(3, 100000);
        mem_pestat_t pes[4];
        pes_i300(pes);
        std::vector<mem_alnreg_t> regs[2];
        regs[0].push_back(B.fwd(0, 1000, 100));
        regs[0].push_back(B.fwd(2, 1000, 99));
        regs[1].push_back(B.rev(0, 1200, 100));
        regs[1].push_back(B.rev(2, 50000, 99));
        const Resolved r = resolve(g.o, B, pes, regs, 4);
        REQUIRE(r.paired == 1);
        CHECK(r.extra_flag == 3);
        CHECK(r.q_se[0] == (meth ? 36 : 40));
        CHECK(r.q_se[1] == (meth ? 36 : 40));
        // The pair is each end's single-end primary, so nothing moves: the
        // contig-0 hit heads, the 99-point hit over the same read bases is its
        // XA hit, on both ends.
        CHECK(r.z[0] == 0);
        CHECK(r.z[1] == 0);
        CHECK(regs[0][0].score == 100);
        CHECK(regs[1][0].score == 100);
        CHECK(links(regs[0]) == std::vector<int>({-1, 0}));
        CHECK(links(regs[1]) == std::vector<int>({-1, 0}));
    }
}

TEST_CASE("mem_pair_resolve_batch_post: refuses a pending rescue score2"
          * doctest::test_suite("unit/pair")) {
    // It has no lazy emit (mem_sam_pe_batch_post's snapshot and mem_pe_lazy_flush),
    // so a region whose csub is still MEM_CSUB_PENDING would read as -1 in the
    // pairing half's MAPQ and XS with nothing to redo the pair. It must abort
    // instead; the same regions with a computed csub resolve as usual.
    bwa_tests::TempDir dir{"resolve_pending"};
    const std::string err = dir.file("err");
    for (int pending = 0; pending <= 1; ++pending) {
        CAPTURE(pending);
        const int status = bwa_tests::run_in_child(
            [pending] {
                OptGuard g;
                Bns B(1, 100000);
                mem_pestat_t pes[4];
                pes_i300(pes);
                std::vector<mem_alnreg_t> regs[2];
                regs[0].push_back(B.fwd(0, 1000, 100));
                regs[1].push_back(B.rev(0, 1200, 100));
                regs[1][0].csub = pending ? MEM_CSUB_PENDING(0) : -1;
                (void)resolve(g.o, B, pes, regs, 1);
            },
            err.c_str());
        if (pending) {
            CHECK_FALSE((WIFEXITED(status) && WEXITSTATUS(status) == 0));
            CHECK(dir.read("err").find("score2 is pending") != std::string::npos);
        } else {
            CHECK(WIFEXITED(status));
            CHECK(WEXITSTATUS(status) == 0);
        }
    }
}
