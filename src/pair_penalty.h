#ifndef BWA_PAIR_PENALTY_H
#define BWA_PAIR_PENALTY_H
/* mem_pair's insert-size penalty term, memoised per orientation and insert size.
 *
 * mem_pair scores every candidate pairing as
 *     sc_i + sc_k + .721 * log(2 * erfc(|ns| / sqrt 2)) * a + .499,  ns = (dist - avg) / std,
 * and the erfc + log pair is a libm call per candidate. For a fixed orientation the term before
 * the factor a depends only on dist and the orientation's (avg, std), which stay fixed for a whole
 * batch, so each (orientation, dist) needs computing once per batch and thread.
 *
 * The memo stores exactly t = .721 * log(2. * erfc(fabs(ns) * M_SQRT1_2)), computed by the same
 * expression mem_pair used, and mem_pair keeps the rest of its expression (t * a and the sums)
 * inline, so the compiler sees the same operations in the same order at the use site (including
 * any contraction into a fused multiply-add) and q is bit-identical. A slot is NaN until filled;
 * a term that is NaN itself is recomputed every time, which returns the same NaN.
 *
 * Also mem_pair_pick, mem_pair's scan of the scored pairings for the best one and its
 * sub-optimal count, which replaced a sort of them. */
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <vector>
#include "bwamem.h"
#include "utils.h"

struct PairPenaltyMemo {
    /* Insert sizes per orientation the memo covers: [low, low + SPAN). Wider windows compute
     * the remainder directly. */
    static const int SPAN = 1 << 16;

    /* The direct term, as mem_pair wrote it (std == 0 gives ns = 0: see mem_pair). */
    static double direct(const mem_pestat_t &p, int64_t dist)
    {
        const double ns = p.std > 0. ? (dist - p.avg) / p.std : 0.;
        return .721 * log(2. * erfc(fabs(ns) * M_SQRT1_2));
    }

    /* Re-key any orientation whose window or distribution differs from what its slots hold. */
    void reset_for(const mem_pestat_t pes[4])
    {
        for (int d = 0; d < 4; ++d) {
            const Key k = key_of(pes[d]);
            if (live_[d] && memcmp(&k, &key_[d], sizeof k) == 0) continue;
            key_[d] = k;
            live_[d] = true;
            const int64_t span = (int64_t) pes[d].high - pes[d].low + 1;
            vals_[d].assign((size_t) (span < 0 ? 0 : span > SPAN ? SPAN : span), NAN);
        }
    }

    /* The term for orientation dir at insert size dist, which lies in [pes.low, pes.high]. */
    double get(const mem_pestat_t &p, int dir, int64_t dist)
    {
        const uint64_t idx = (uint64_t) (dist - p.low);
        std::vector<double> &v = vals_[dir];
        if (idx < v.size()) {
            double t = v[idx];
            if (!isnan(t)) return t;
            t = direct(p, dist);
            v[idx] = t;
            return t;
        }
        return direct(p, dist);
    }

private:
    struct Key { int64_t low, high; uint64_t avg, std; };
    static Key key_of(const mem_pestat_t &p)
    {
        Key k;
        memset(&k, 0, sizeof k);
        k.low = p.low; k.high = p.high;
        memcpy(&k.avg, &p.avg, sizeof k.avg);
        memcpy(&k.std, &p.std, sizeof k.std);
        return k;
    }
    Key key_[4];
    bool live_[4] = {false, false, false, false};
    std::vector<double> vals_[4];
};

/* mem_pair's pick from its n >= 1 candidate pairings u (pairwise-distinct (x, y) keys, x's top
 * half the pair score): the index of the largest key, sub = the score of the second-largest key
 * (0 when n == 1) and n_sub = how many keys other than the largest score within tmp of sub.
 * These are exactly what mem_pair read off the list sorted ascending (u[n-1], u[n-2] and
 * u[0..n-2]); the second-largest key has the largest x among the rest, and its score is x >> 32. */
static inline size_t mem_pair_pick(const pair64_t *u, size_t n, int tmp, int *sub, int *n_sub)
{
    size_t best = 0;
    for (size_t j = 1; j < n; ++j)
        if (pair64_lt(u[best], u[j])) best = j;
    uint64_t sub_x = 0;
    for (size_t j = 0; j < n; ++j)
        if (j != best && u[j].x > sub_x) sub_x = u[j].x;
    *sub = n > 1 ? (int) (sub_x >> 32) : 0;
    int c = 0;
    for (size_t j = 0; j < n; ++j)
        if (j != best && *sub - (int) (u[j].x >> 32) <= tmp) ++c;
    *n_sub = c;
    return best;
}

#endif
