// test/unit/test_meth_label_vec.cpp
//
// Gate for the branch-free / vector labeller behind meth_label_cpg (src/meth_model.cpp): the new
// form must give the byte-for-byte output of the branchy loop it replaced, on every tier with a
// vector form (NEON; AVX2, which an sse4.1 libbwa reaches as target("avx2") functions). Two levels:
//
//  - the run labeller alone (meth_label_run_test), against the old loop, on random and edge-case
//    runs: lengths 0..300 (every block count and tail length of both widths), codes 0..6 and
//    arbitrary bytes (labels from an earlier call, N, values the aligner never stores), every
//    outside neighbour (none, A, C, G, T);
//  - the whole meth_label_cpg, against a verbatim copy of the old function, on multi-contig
//    references with N runs (ambs), windows of length 0, 1, 2 and up to 300 anywhere in the
//    doubled coordinate space (both strands, straddling contigs, wrong rid), on raw windows and
//    on windows that already carry labels from an earlier, shifted call.
//
// A sabotage control runs the vector form with the C carried across blocks dropped and requires
// the comparison to catch it.

#include <cstdint>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"

#include "bntseq.h"
#include "meth_model.h"
#include "meth_orig_ref_fixture.h"

namespace {

// ---- the old labeller, verbatim (2259f122f) ----

struct old_frame_t {
    int rev;
    int64_t rb, fbase0, len;
};
inline int64_t old_frame_to_fwd(const old_frame_t &f, int64_t k) { return f.rev ? f.fbase0 - k : f.rb + k; }
inline int64_t old_fwd_to_frame(const old_frame_t &f, int64_t p) { return f.rev ? f.fbase0 - p : p - f.rb; }
struct old_unlabel_ctx {
    const old_frame_t *f;
    uint8_t *win;
};
int old_unlabel_amb_visit(int64_t st, int64_t en, void *vctx)
{
    old_unlabel_ctx *c = (old_unlabel_ctx *)vctx;
    const int64_t len = c->f->len;
    for (int64_t p = st; p < en; ++p) {
        int64_t k = old_fwd_to_frame(*c->f, p);
        if (k >= 0 && k < len) c->win[k] = meth_code_base(c->win[k]);
        if (k - 1 >= 0 && k - 1 < len && c->win[k - 1] == METH_C5) c->win[k - 1] = METH_C;
        if (k + 1 >= 0 && k + 1 < len && c->win[k + 1] == METH_G6) c->win[k + 1] = METH_G;
    }
    return 0;
}

void old_label_cpg(uint8_t *win, int64_t len, int64_t rb, int rid, const bntseq_t *bns, const uint8_t *pac)
{
    if (win == NULL || len <= 0 || bns == NULL || pac == NULL) return;
    if (rid < 0 || rid >= bns->n_seqs) return;
    const int64_t l_pac = bns->l_pac;
    old_frame_t f;
    f.rev = rb >= l_pac;
    f.rb = rb;
    f.fbase0 = (l_pac << 1) - 1 - rb;
    f.len = len;
    const int64_t off = bns->anns[rid].offset, end = off + bns->anns[rid].len;
    const int64_t klo = f.rev ? f.fbase0 - end + 1 : off - rb;
    const int64_t khi = f.rev ? f.fbase0 - off + 1 : end - rb;
    const int64_t lo = klo > 0 ? klo : 0, hi = khi < len ? khi : len;
    if (lo >= hi) return;
    auto base_at = [&](int64_t k) -> int {
        if (k < klo || k >= khi) return -1;
        if (k >= 0 && k < len) return meth_code_base(win[k]);
        int b = (int)_get_pac(pac, old_frame_to_fwd(f, k));
        return f.rev ? 3 - b : b;
    };
    int prev = base_at(lo - 1);
    for (int64_t i = lo; i < hi; ++i) {
        const int cur = meth_code_base(win[i]);
        const int next = base_at(i + 1);
        if (cur == METH_C && next == METH_G) win[i] = METH_C5;
        else if (cur == METH_G && prev == METH_C) win[i] = METH_G6;
        prev = cur;
    }
    int64_t k0 = lo - 1 > klo ? lo - 1 : klo;
    int64_t k1 = hi + 1 < khi ? hi + 1 : khi;
    int64_t p0 = old_frame_to_fwd(f, k0), p1 = old_frame_to_fwd(f, k1 - 1);
    if (p0 > p1) { int64_t t = p0; p0 = p1; p1 = t; }
    old_unlabel_ctx ctx = {&f, win};
    bns_iter_ambi(bns, p0, (int)(p1 - p0 + 1), old_unlabel_amb_visit, &ctx);
}

// The old loop on one run, with the outside neighbours given (as old_label_cpg runs it).
void old_run(uint8_t *w, int64_t n, int pb, int nb)
{
    int prev = pb;
    for (int64_t i = 0; i < n; ++i) {
        const int cur = meth_code_base(w[i]);
        const int next = i + 1 < n ? meth_code_base(w[i + 1]) : nb;
        if (cur == METH_C && next == METH_G) w[i] = METH_C5;
        else if (cur == METH_G && prev == METH_C) w[i] = METH_G6;
        prev = cur;
    }
}

std::vector<uint8_t> random_run(std::mt19937_64 &g, int n, int kind)
{
    std::vector<uint8_t> w((size_t)n);
    for (auto &c : w) {
        const uint64_t r = g();
        switch (kind) {
            case 0: c = (uint8_t)(r % 4); break;                            // plain ACGT
            case 1: c = (uint8_t)("\x01\x02\x01\x02\x00\x03"[r % 6]); break; // CpG-rich
            case 2: c = (uint8_t)(r % 7); break;                            // with labels and N
            default: c = (uint8_t)(r & 0xff); break;                        // any byte
        }
    }
    return w;
}

// Runs every path the host has against the old loop; returns the number of mismatching runs per
// path (index 0, 1, 2).
struct RunTally {
    long runs = 0, bad[3] = {0, 0, 0};
    long dispatch_scalar = 0;   // path 1 runs the dispatch took to the scalar form
    bool sab_ran = false;
};

void run_compare(RunTally &t, const std::vector<uint8_t> &in, int pb, int nb)
{
    std::vector<uint8_t> exp = in;
    old_run(exp.data(), (int64_t)exp.size(), pb, nb);
    ++t.runs;
    for (int path = 0; path < 3; ++path) {
        std::vector<uint8_t> got = in;
        const int rc = meth_label_run_test(got.data(), (int64_t)got.size(), pb, nb, path);
        if (rc < 0) continue;
        if (path == 1 && rc == 0) ++t.dispatch_scalar;
        if (path == 2) t.sab_ran = true;
        if (got != exp) ++t.bad[path];
    }
}

// A multi-contig reference with N bases recorded as 1-bp ambs (pac holds a random base there).
struct Ref {
    bntseq_t bns{};
    std::vector<bntann1_t> anns;
    std::vector<bntamb1_t> ambs;
    std::vector<uint8_t> pac;
    explicit Ref(const std::vector<std::string> &contigs, std::mt19937_64 &g)
    {
        std::string all;
        for (const auto &c : contigs) {
            bntann1_t a{};
            a.offset = (int64_t)all.size();
            a.len = (int32_t)c.size();
            a.name = const_cast<char *>("c");
            a.anno = const_cast<char *>("");
            anns.push_back(a);
            all += c;
        }
        bns.l_pac = (int64_t)all.size();
        bns.n_seqs = (int32_t)anns.size();
        bns.anns = anns.data();
        pac.assign((all.size() + 3) / 4, 0);
        for (size_t i = 0; i < all.size(); ++i) {
            uint8_t b = meth_test::base_to_2bit(all[i]);
            if (all[i] == 'N') {
                bntamb1_t a{};
                a.offset = (int64_t)i;
                a.len = 1;
                a.amb = 'N';
                ambs.push_back(a);
                b = (uint8_t)(g() & 3);
            }
            meth_test::pac_pack_set(pac.data(), (int64_t)i, b);
        }
        bns.ambs = ambs.data();
        bns.n_holes = (int32_t)ambs.size();
    }
};

std::vector<uint8_t> fetch(const Ref &r, int64_t rb, int64_t len)
{
    std::vector<uint8_t> w((size_t)len + 1, 0);
    int64_t got = 0;
    if (len > 0) bns_get_seq_into(r.bns.l_pac, r.pac.data(), rb, rb + len, w.data(), &got);
    w.resize((size_t)len);
    return w;
}

}  // namespace

TEST_CASE("meth_label_cpg run labeller: branch-free and vector forms match the old loop"
          * doctest::test_suite("unit/meth_model"))
{
    std::mt19937_64 g(0x6c61626cULL);
    RunTally t;
    const int nbs[5] = {-1, METH_A, METH_C, METH_G, METH_T};
    // every length 0..200 (past three 64-byte blocks) under every outside pair, several code mixes
    for (int n = 0; n <= 200; ++n)
        for (int kind = 0; kind < 4; ++kind)
            for (int pi = 0; pi < 5; ++pi)
                for (int ni = 0; ni < 5; ++ni) run_compare(t, random_run(g, n, kind), nbs[pi], nbs[ni]);
    // adversarial runs: all C, all G, alternating CG / GC, CG pairs across every block edge
    for (int n : {0, 1, 2, 3, 15, 16, 17, 31, 32, 33, 47, 48, 63, 64, 65, 96, 97, 129}) {
        for (int pi = 0; pi < 5; ++pi)
            for (int ni = 0; ni < 5; ++ni) {
                std::vector<uint8_t> a((size_t)n, METH_C), b((size_t)n, METH_G), cg((size_t)n), gc((size_t)n);
                for (int i = 0; i < n; ++i) {
                    cg[(size_t)i] = (uint8_t)(i & 1 ? METH_G : METH_C);
                    gc[(size_t)i] = (uint8_t)(i & 1 ? METH_C : METH_G);
                }
                run_compare(t, a, nbs[pi], nbs[ni]);
                run_compare(t, b, nbs[pi], nbs[ni]);
                run_compare(t, cg, nbs[pi], nbs[ni]);
                run_compare(t, gc, nbs[pi], nbs[ni]);
                for (int e = 0; e + 1 < n; ++e) {   // one CpG at e, e + 1 in a T run
                    std::vector<uint8_t> w((size_t)n, METH_T);
                    w[(size_t)e] = METH_C;
                    w[(size_t)e + 1] = METH_G;
                    run_compare(t, w, nbs[pi], nbs[ni]);
                }
            }
    }
    CAPTURE(t.runs);
    CHECK(t.bad[0] == 0);
    CHECK(t.bad[1] == 0);
    // Sabotage control: dropping the cross-block C must be caught on a host with a vector form.
    // There the dispatched path must be the vector form too, or path 1 would only re-test the
    // scalar one; on a host without one it is the scalar form.
    if (t.sab_ran) {
        CHECK(t.bad[2] > 0);
        CHECK(t.dispatch_scalar == 0);
    } else {
        CHECK(t.dispatch_scalar == t.runs);
        MESSAGE("no vector labeller on this host: sabotage control skipped");
    }
}

TEST_CASE("meth_label_cpg matches the old labeller on multi-contig references with ambs"
          * doctest::test_suite("unit/meth_model"))
{
    std::mt19937_64 g(0x63706731ULL);
    const char alpha[] = "ACGTCGCGNACGT";   // CpG-rich, some N
    long windows = 0, bad = 0;
    for (int rep = 0; rep < 60; ++rep) {
        std::vector<std::string> contigs;
        const int nc = 1 + (int)(g() % 3);
        for (int j = 0; j < nc; ++j) {
            const int n = 1 + (int)(g() % (rep < 20 ? 12 : 180));
            std::string c;
            for (int i = 0; i < n; ++i) {
                // N runs of 1..6 now and then, so ambs merge-adjacent single-bp entries
                if (g() % 40 == 0) { const int k = 1 + (int)(g() % 6); for (int q = 0; q < k && i < n; ++q, ++i) c += 'N'; --i; }
                else c += alpha[g() % 13];
            }
            contigs.push_back(c);
        }
        Ref r(contigs, g);
        const int64_t L = r.bns.l_pac;
        // odd, so the window starts still meet every vector-block phase; 1 on the short references
        const int64_t step = L > 60 ? 13 : 1;
        for (int64_t beg = 0; beg < 2 * L; beg += step) {
            const int64_t half_end = beg < L ? L : 2 * L;
            for (int64_t len : {(int64_t)0, (int64_t)1, (int64_t)2, (int64_t)3, (int64_t)(g() % 40),
                                (int64_t)(g() % 300), half_end - beg}) {
                if (beg + len > half_end) len = half_end - beg;
                const std::vector<uint8_t> raw = fetch(r, beg, len);
                for (int rid = -1; rid <= nc; ++rid) {
                    // raw window, and one already labelled by an earlier call shifted by one base
                    for (int pre = 0; pre < 2; ++pre) {
                        std::vector<uint8_t> in = raw;
                        if (pre && len > 0) {
                            const int64_t sb = beg > 0 && beg != L ? beg - 1 : beg;
                            const int64_t sl = len + (beg - sb);
                            std::vector<uint8_t> wide = fetch(r, sb, sl);
                            old_label_cpg(wide.data(), sl, sb, rid < 0 ? 0 : rid % nc, &r.bns, r.pac.data());
                            in.assign(wide.begin() + (beg - sb), wide.end());
                        }
                        std::vector<uint8_t> exp = in, got = in;
                        old_label_cpg(exp.data(), len, beg, rid, &r.bns, r.pac.data());
                        meth_label_cpg(got.data(), len, beg, rid, &r.bns, r.pac.data());
                        ++windows;
                        if (got != exp) {
                            ++bad;
                            if (bad < 5) { CAPTURE(rep); CAPTURE(beg); CAPTURE(len); CAPTURE(rid); CAPTURE(pre); CHECK(got == exp); }
                        }
                    }
                }
            }
        }
    }
    CAPTURE(windows);
    CHECK(windows > 80000);
    CHECK(bad == 0);
}
