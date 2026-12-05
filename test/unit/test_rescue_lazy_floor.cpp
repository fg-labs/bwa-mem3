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

TEST_SUITE_END();
