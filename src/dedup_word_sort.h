/* dedup_word_sort.h -- ascending sort of unsigned integer words (uint64_t or
 * unsigned __int128) with no data-dependent branches in the hot loops, for
 * mem_sort_dedup_patch's packed permutation words (src/bwamem.cpp).
 *
 * Profiles of the dedup sorts under pdqsort put about half their time in the
 * insertion sort pdqsort runs on every partition below 24 elements: one
 * mispredicted branch per element in random data. This sort replaces that
 * leaf with a sorting network (8 or 16 inputs, padded with the all-ones word)
 * whose compare-exchanges compile to conditional moves, and partitions out of
 * place: each element is written both to the low end of the array and to a
 * scratch buffer, and only the two write cursors advance by the comparison, so
 * there is no branch and no store-to-load dependency between iterations.
 *
 * Correct for any input; fast for distinct words. Equal words go right of the
 * pivot, so a run of duplicates partitions badly, and a depth budget of
 * 2*floor(log2(n)) hands any such range to pdqsort, which bounds the worst case
 * at O(n log n). The networks are checked exhaustively on 0-1 inputs (the 0-1
 * principle) in test/unit/test_dedup_word_sort.cpp. */
#ifndef BWA_MEM3_DEDUP_WORD_SORT_H
#define BWA_MEM3_DEDUP_WORD_SORT_H

#include <stddef.h>
#include <string.h>

#include "../ext/pdqsort/pdqsort.h"

namespace dedup_word_sort {

/* Ranges at or below this go to a network; above it they are partitioned. */
enum { SMALL_MAX = 16 };

/* Compare-exchange a[i], a[j] (i < j): the smaller ends at i. Selects, not
 * branches. */
template <typename W>
static inline void cx(W *a, int i, int j)
{
    const W x = a[i], y = a[j];
    const bool s = y < x;
    a[i] = s ? y : x;
    a[j] = s ? x : y;
}

/* 19 compare-exchanges, depth 6 (an optimal 8-input network). */
template <typename W>
static inline void net8(W *a)
{
    cx(a, 0, 2); cx(a, 1, 3); cx(a, 4, 6); cx(a, 5, 7);
    cx(a, 0, 4); cx(a, 1, 5); cx(a, 2, 6); cx(a, 3, 7);
    cx(a, 0, 1); cx(a, 2, 3); cx(a, 4, 5); cx(a, 6, 7);
    cx(a, 2, 4); cx(a, 3, 5);
    cx(a, 1, 4); cx(a, 3, 6);
    cx(a, 1, 2); cx(a, 3, 4); cx(a, 5, 6);
}

/* 60 compare-exchanges, depth 10 (Green's 16-input network). */
template <typename W>
static inline void net16(W *a)
{
    cx(a, 0, 13); cx(a, 1, 12); cx(a, 2, 15); cx(a, 3, 14); cx(a, 4, 8); cx(a, 5, 6); cx(a, 7, 11); cx(a, 9, 10);
    cx(a, 0, 5); cx(a, 1, 7); cx(a, 2, 9); cx(a, 3, 4); cx(a, 6, 13); cx(a, 8, 14); cx(a, 10, 15); cx(a, 11, 12);
    cx(a, 0, 1); cx(a, 2, 3); cx(a, 4, 5); cx(a, 6, 8); cx(a, 7, 9); cx(a, 10, 11); cx(a, 12, 13); cx(a, 14, 15);
    cx(a, 0, 2); cx(a, 1, 3); cx(a, 4, 10); cx(a, 5, 11); cx(a, 6, 7); cx(a, 8, 9); cx(a, 12, 14); cx(a, 13, 15);
    cx(a, 1, 2); cx(a, 3, 12); cx(a, 4, 6); cx(a, 5, 7); cx(a, 8, 10); cx(a, 9, 11); cx(a, 13, 14);
    cx(a, 1, 4); cx(a, 2, 6); cx(a, 5, 8); cx(a, 7, 10); cx(a, 9, 13); cx(a, 11, 14);
    cx(a, 2, 4); cx(a, 3, 6); cx(a, 9, 12); cx(a, 11, 13);
    cx(a, 3, 5); cx(a, 6, 8); cx(a, 7, 9); cx(a, 10, 12);
    cx(a, 3, 4); cx(a, 5, 6); cx(a, 7, 8); cx(a, 9, 10); cx(a, 11, 12);
    cx(a, 6, 7); cx(a, 8, 9);
}

/* Sort a[0, n), n <= SMALL_MAX: pad to 8 or 16 with the largest word (it sorts
 * last, and a real word equal to it is indistinguishable), run the network,
 * copy the first n back. */
template <typename W>
static inline void small_sort(W *a, size_t n)
{
    if (n < 2) return;
    if (n == 2) { cx(a, 0, 1); return; }
    W b[SMALL_MAX];
    memcpy(b, a, n * sizeof(W));
    const size_t m = n <= 8 ? 8 : 16;
    for (size_t i = n; i < m; ++i) b[i] = ~(W)0;
    if (m == 8) net8(b); else net16(b);
    memcpy(a, b, n * sizeof(W));
}

/* The median of three words, branch-free: max(min(x, y), min(max(x, y), z)). */
template <typename W>
static inline W med3(W x, W y, W z)
{
    const bool s = y < x;
    const W lo = s ? y : x, hi = s ? x : y;
    const W m = z < hi ? z : hi;
    return m < lo ? lo : m;
}

/* Sort a[0, n) with `tmp` holding at least n words, `depth` partitions deep
 * before pdqsort takes the range. Recurses into the smaller side and loops on
 * the larger, so the stack depth is O(log n). */
template <typename W>
static void sort_depth(W *a, size_t n, W *tmp, int depth)
{
    while (n > SMALL_MAX) {
        if (depth-- <= 0) { pdqsort_branchless(a, a + n); return; }
        /* Median of 3, or of 3 medians of 3 for large ranges. With distinct
         * words either has a smaller and a larger word in the range, so both
         * sides of the split are non-empty. */
        const size_t h = n / 2;
        const W piv = n > 128
            ? med3(med3(a[0], a[1], a[2]), med3(a[h - 1], a[h], a[h + 1]), med3(a[n - 3], a[n - 2], a[n - 1]))
            : med3(a[0], a[h], a[n - 1]);
        /* Words below the pivot compact to a[0, nl) (the write never passes the
         * read), the rest go to tmp[0, nh); both writes happen every time. */
        size_t nl = 0, nh = 0;
        for (size_t i = 0; i < n; ++i) {
            const W x = a[i];
            const size_t lt = x < piv;
            a[nl] = x;
            tmp[nh] = x;
            nl += lt;
            nh += 1 - lt;
        }
        memcpy(a + nl, tmp, nh * sizeof(W));
        if (nl < nh) { sort_depth(a, nl, tmp, depth); a += nl; n = nh; }
        else         { sort_depth(a + nl, nh, tmp, depth); n = nl; }
    }
    small_sort(a, n);
}

/* Sort a[0, n) ascending; `tmp` holds at least n words. */
template <typename W>
static inline void sort(W *a, size_t n, W *tmp)
{
    int depth = 0;
    for (size_t m = n; m > 1; m >>= 1) depth += 2;
    sort_depth(a, n, tmp, depth);
}

}  // namespace dedup_word_sort

#endif /* BWA_MEM3_DEDUP_WORD_SORT_H */
