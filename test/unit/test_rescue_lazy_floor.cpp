// Unit tests for lazy rescue score2: the ungapped floor (rb_ungapped_diag_score) and the pending
// csub encoding (MEM_CSUB_PENDING / mem_csub).
//
// The floor is the round-1 threshold of a lazy banded rescue parent, so its one correctness
// requirement is floor <= S, the job's local alignment score: checked against ksw_align2 on random
// jobs (N included). It is also pinned to a brute-force best ungapped local score on the diagonal,
// so the 8-byte mismatch scan is checked against the per-byte definition, edges and N included.

#include "doctest/doctest.h"

#include "bwa.h"
#include "bwamem.h"
#include "ksw.h"
#include "rescue_band.h"
#include "rescue_score2.h"

#include <algorithm>
#include <cstdint>
#include <random>
#include <vector>

namespace {

struct rng {
    std::mt19937 g{0x243F6A88u};
    int below(int n) { return (int)(g() % (uint32_t)n); }
};

/* Best ungapped local score on diagonal d, by the definition: every segment, +a per base match,
 * -max(b, 1) per mismatch or N. */
int brute(const std::vector<uint8_t> &t, const std::vector<uint8_t> &q, int d, int a, int b)
{
    const int pen = std::max(b, 1);
    int best = 0, cur = 0;
    for (int j = 0; j < (int)q.size(); ++j) {
        const int i = j + d;
        if (i < 0 || i >= (int)t.size()) continue;
        const bool m = q[j] < 4 && q[j] == t[i];
        cur = std::max(0, cur + (m ? a : -pen));
        best = std::max(best, cur);
    }
    return best;
}

/* A mate-like query: a mutated copy of a window slice, or random. */
void make_job(rng &r, std::vector<uint8_t> &t, std::vector<uint8_t> &q, int n_pct)
{
    const int len1 = 20 + r.below(400), len2 = 10 + r.below(150);
    t.resize(len1);
    for (auto &c : t) c = r.below(100) < n_pct ? 4 : (uint8_t)r.below(4);
    q.resize(len2);
    const int at = r.below(len1) - len2 / 2;
    for (int j = 0; j < len2; ++j) {
        const int i = at + j;
        q[j] = (i >= 0 && i < len1 && r.below(100) < 90) ? t[i] : (uint8_t)r.below(4);
        if (r.below(100) < n_pct) q[j] = 4;
    }
}

}  // namespace

TEST_SUITE_BEGIN("unit/rescue_lazy");

TEST_CASE("rb_ungapped_diag_score is the best ungapped local score on the diagonal") {
    rng r;
    std::vector<uint8_t> t, q;
    for (int it = 0; it < 3000; ++it) {
        make_job(r, t, q, it % 3 == 0 ? 5 : 0);
        const int a = 1 + r.below(3), b = r.below(6);
        const int len1 = (int)t.size(), len2 = (int)q.size();
        for (int k = 0; k < 6; ++k) {
            const int d = r.below(len1 + len2 + 20) - len2 - 10;   // includes empty overlaps
            CHECK(rb_ungapped_diag_score(t.data(), len1, q.data(), len2, d, a, b) == brute(t, q, d, a, b));
        }
    }
}

TEST_CASE("the ungapped floor never exceeds the local alignment score") {
    rng r;
    std::vector<uint8_t> t, q;
    int8_t mat[25];
    for (int it = 0; it < 500; ++it) {
        make_job(r, t, q, it % 4 == 0 ? 3 : 0);
        const int a = 1, b = 4;
        bwa_fill_scmat(a, b, mat);
        std::vector<uint8_t> tc = t, qc = q;   // ksw_align2 may reverse its inputs in place
        const kswr_t x = ksw_align2((int)qc.size(), qc.data(), (int)tc.size(), tc.data(), 5, mat, 6, 1, 6, 1,
                                    KSW_XSUBO | 1, 0);
        int best = 0, best_d = 0;   // one assertion per job: the best floor over all its diagonals
        for (int d = -(int)q.size(); d < (int)t.size(); ++d) {
            const int f = rb_ungapped_diag_score(t.data(), (int)t.size(), q.data(), (int)q.size(), d, a, b);
            if (f > best) best = f, best_d = d;
        }
        INFO("job " << it << ", diagonal " << best_d);
        REQUIRE(best <= x.score);
    }
}

TEST_CASE("pending csub encoding round-trips and reads as -1") {
    for (int regid : {0, 1, 7, 123456, (1 << 30)}) {
        const int c = MEM_CSUB_PENDING(regid);
        CHECK(c <= -2);
        CHECK(mem_csub_regid(c) == regid);
        mem_alnreg_t a;
        memset(&a, 0, sizeof(a));
        a.csub = c;
        const mem_csub_quiet_scope quiet;   // do not leave a note in this thread's lazy list
        CHECK(mem_csub(&a) == -1);
    }
    mem_alnreg_t a;
    memset(&a, 0, sizeof(a));
    for (int c : {-1, 0, 19, 150}) { a.csub = c; CHECK(mem_csub(&a) == c); }
}

// The kernel a pending score2 is computed with, against ksw_align2's: random jobs with mutated copies
// of the mate planted in the window (repeats, so score2 is often a hit) at several scorings, a free
// insertion open among them, and mates past 240 bases, which take its 16th vector; and the inputs it
// must decline.
TEST_CASE("rescue_score2_wave gives ksw_align2's score2")
{
    static const int sc[][6] = {{1, 4, 6, 1, 6, 1}, {1, 4, 6, 1, 0, 6}, {1, 1, 1, 1, 2, 3}, {2, 3, 0, 1, 5, 2}};
    rng r;
    int hits = 0, none = 0, wide = 0;
    for (int n = 0; n < 1600; ++n) {
        const int *o = sc[n % 4];
        int8_t mat[25];
        bwa_fill_scmat(o[0], o[1], mat);
        const int ql = n % 16 == 0 ? 241 + r.below(10) : 1 + r.below(o[0] == 1 ? 240 : 120), tl = 1 + r.below(900), alpha = n % 7 ? 4 : 2;
        std::vector<uint8_t> q(ql), t(tl);
        for (auto &x : q) x = (uint8_t)r.below(alpha);
        for (auto &x : t) x = (uint8_t)r.below(alpha);
        for (int c = r.below(5); c > 0; --c)
            for (int i = r.below(tl), j = r.below(ql); i < tl && j < ql; ++i, ++j) {
                const int e = r.below(60);
                if (e == 0) i += 1 + r.below(4);
                else if (e == 1) j += 1 + r.below(4);
                if (i < tl && j < ql && e != 2) t[i] = q[j];
            }
        const int minsc = 5 + r.below(20);
        const kswr_t k = ksw_align2(ql, q.data(), tl, t.data(), 5, mat, o[2], o[3], o[4], o[5],
                                    KSW_XBYTE | KSW_XSUBO | minsc, 0);
        if (k.score <= 0) continue;
        CAPTURE(n);
        REQUIRE(rescue_score2_wave(q.data(), ql, t.data(), tl, o[0], o[1], o[2], o[3], o[4], o[5], minsc,
                                   k.score, k.te) == k.score2);
        ++(k.score2 >= 0 ? hits : none);
        wide += ql > 240;
    }
    CHECK(hits > 400);
    CHECK(none > 100);
    CHECK(wide > 50);

    std::vector<uint8_t> q(40, 1), t(90, 1);
    CHECK(rescue_score2_wave(q.data(), 40, t.data(), 90, 1, 4, 6, 1, 6, 1, 19, 40, 39) == 40);
    CHECK(rescue_score2_wave(q.data(), 40, t.data(), 90, 1, 4, 127, 1, 6, 1, 19, 40, 39) == RESCUE_SCORE2_NA);
    const std::vector<uint8_t> q257(257, 1);   // more than 256 columns
    CHECK(rescue_score2_wave(q257.data(), 257, t.data(), 90, 1, 4, 6, 1, 6, 1, 19, 90, 89) == RESCUE_SCORE2_NA);
    t[70] = 4;
    CHECK(rescue_score2_wave(q.data(), 40, t.data(), 90, 1, 4, 6, 1, 6, 1, 19, 40, 39) == RESCUE_SCORE2_NA);
}

TEST_SUITE_END();
