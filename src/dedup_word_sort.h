/* dedup_word_sort.h -- ascending sort of unsigned integer words (uint64_t or
 * unsigned __int128) with no data-dependent branches in the hot loops, for
 * mem_sort_dedup_patch's packed permutation words and the primary-marking sorts'
 * (mem_mark_primary_se) packed words, both in src/bwamem.cpp.
 *
 * Profiles of the dedup sorts under pdqsort put about half their time in the
 * insertion sort pdqsort runs on every partition below 24 elements: one
 * mispredicted branch per element in random data. This sort replaces that
 * leaf with a sorting network for the range's exact size (up to 16 inputs)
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

/* Compare-exchange two words held in locals: the smaller ends in x. Selects,
 * not branches. */
#define DWS_CX(x, y)                               \
    do {                                           \
        const bool s_ = (y) < (x);                 \
        const W lo_ = s_ ? (y) : (x);              \
        (y) = s_ ? (x) : (y);                      \
        (x) = lo_;                                 \
    } while (0)

/* One sorting network per size n = 3..16, on the words held in locals (no
 * scratch copy, no padding). Each is the 8-input optimal network (19
 * compare-exchanges, depth 6) for n <= 8, or Green's 16-input network (60,
 * depth 10) above, with the inputs n..7 / n..15 taken as +infinity and every
 * compare-exchange that touches one removed: a compare-exchange with an
 * infinite upper input is a no-op, and one with an infinite lower input only
 * swaps the two, which is folded into which local each output reads. So each
 * sorts exactly what the padded network sorted, with fewer compare-exchanges
 * (n = 9: 26 instead of 60). test/unit/test_dedup_word_sort.cpp checks every
 * size on all 2^n 0-1 inputs (the 0-1 principle). */
/* n = 3: 3 compare-exchanges. */
template <typename W>
static inline void net_3(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2];
    DWS_CX(v0, v2); DWS_CX(v0, v1); DWS_CX(v1, v2);
    a[0] = v0; a[1] = v1; a[2] = v2;
}

/* n = 4: 5 compare-exchanges. */
template <typename W>
static inline void net_4(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3];
    DWS_CX(v0, v2); DWS_CX(v1, v3); DWS_CX(v0, v1); DWS_CX(v2, v3); DWS_CX(v1, v2);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3;
}

/* n = 5: 9 compare-exchanges. */
template <typename W>
static inline void net_5(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4];
    DWS_CX(v0, v2); DWS_CX(v1, v3); DWS_CX(v0, v4); DWS_CX(v0, v1); DWS_CX(v2, v3); DWS_CX(v2, v4); DWS_CX(v1, v4);
    DWS_CX(v1, v2); DWS_CX(v3, v4);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4;
}

/* n = 6: 12 compare-exchanges. */
template <typename W>
static inline void net_6(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4], v5 = a[5];
    DWS_CX(v0, v2); DWS_CX(v1, v3); DWS_CX(v0, v4); DWS_CX(v1, v5); DWS_CX(v0, v1); DWS_CX(v2, v3); DWS_CX(v4, v5);
    DWS_CX(v2, v4); DWS_CX(v3, v5); DWS_CX(v1, v4); DWS_CX(v1, v2); DWS_CX(v3, v4);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4; a[5] = v5;
}

/* n = 7: 16 compare-exchanges. */
template <typename W>
static inline void net_7(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4], v5 = a[5], v6 = a[6];
    DWS_CX(v0, v2); DWS_CX(v1, v3); DWS_CX(v4, v6); DWS_CX(v0, v4); DWS_CX(v1, v5); DWS_CX(v2, v6); DWS_CX(v0, v1);
    DWS_CX(v2, v3); DWS_CX(v4, v5); DWS_CX(v2, v4); DWS_CX(v3, v5); DWS_CX(v1, v4); DWS_CX(v3, v6); DWS_CX(v1, v2);
    DWS_CX(v3, v4); DWS_CX(v5, v6);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4; a[5] = v5; a[6] = v6;
}

/* n = 8: 19 compare-exchanges. */
template <typename W>
static inline void net_8(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4], v5 = a[5], v6 = a[6], v7 = a[7];
    DWS_CX(v0, v2); DWS_CX(v1, v3); DWS_CX(v4, v6); DWS_CX(v5, v7); DWS_CX(v0, v4); DWS_CX(v1, v5); DWS_CX(v2, v6);
    DWS_CX(v3, v7); DWS_CX(v0, v1); DWS_CX(v2, v3); DWS_CX(v4, v5); DWS_CX(v6, v7); DWS_CX(v2, v4); DWS_CX(v3, v5);
    DWS_CX(v1, v4); DWS_CX(v3, v6); DWS_CX(v1, v2); DWS_CX(v3, v4); DWS_CX(v5, v6);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4; a[5] = v5; a[6] = v6; a[7] = v7;
}

/* n = 9: 26 compare-exchanges. */
template <typename W>
static inline void net_9(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4], v5 = a[5], v6 = a[6], v7 = a[7], v8 = a[8];
    DWS_CX(v4, v8); DWS_CX(v5, v6); DWS_CX(v0, v5); DWS_CX(v1, v7); DWS_CX(v3, v4); DWS_CX(v0, v1); DWS_CX(v2, v3);
    DWS_CX(v4, v5); DWS_CX(v6, v8); DWS_CX(v0, v2); DWS_CX(v1, v3); DWS_CX(v6, v7); DWS_CX(v1, v2); DWS_CX(v4, v6);
    DWS_CX(v5, v7); DWS_CX(v1, v4); DWS_CX(v2, v6); DWS_CX(v5, v8); DWS_CX(v2, v4); DWS_CX(v3, v6); DWS_CX(v3, v5);
    DWS_CX(v6, v8); DWS_CX(v3, v4); DWS_CX(v5, v6); DWS_CX(v7, v8); DWS_CX(v6, v7);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4; a[5] = v5; a[6] = v6; a[7] = v7; a[8] = v8;
}

/* n = 10: 31 compare-exchanges. */
template <typename W>
static inline void net_10(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4], v5 = a[5], v6 = a[6], v7 = a[7], v8 = a[8], v9 = a[9];
    DWS_CX(v4, v8); DWS_CX(v5, v6); DWS_CX(v0, v5); DWS_CX(v1, v7); DWS_CX(v2, v9); DWS_CX(v3, v4); DWS_CX(v0, v1);
    DWS_CX(v2, v3); DWS_CX(v4, v5); DWS_CX(v6, v8); DWS_CX(v7, v9); DWS_CX(v0, v2); DWS_CX(v1, v3); DWS_CX(v6, v7);
    DWS_CX(v8, v9); DWS_CX(v1, v2); DWS_CX(v4, v6); DWS_CX(v5, v7); DWS_CX(v1, v4); DWS_CX(v2, v6); DWS_CX(v5, v8);
    DWS_CX(v2, v4); DWS_CX(v3, v6); DWS_CX(v3, v5); DWS_CX(v6, v8); DWS_CX(v7, v9); DWS_CX(v3, v4); DWS_CX(v5, v6);
    DWS_CX(v7, v8); DWS_CX(v6, v7); DWS_CX(v8, v9);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4; a[5] = v5; a[6] = v6; a[7] = v7; a[8] = v8; a[9] = v9;
}

/* n = 11: 36 compare-exchanges. */
template <typename W>
static inline void net_11(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4], v5 = a[5], v6 = a[6], v7 = a[7], v8 = a[8], v9 = a[9], v10 = a[10];
    DWS_CX(v4, v8); DWS_CX(v5, v6); DWS_CX(v9, v10); DWS_CX(v0, v5); DWS_CX(v1, v7); DWS_CX(v2, v9); DWS_CX(v3, v4);
    DWS_CX(v0, v1); DWS_CX(v2, v3); DWS_CX(v4, v5); DWS_CX(v6, v8); DWS_CX(v7, v9); DWS_CX(v0, v2); DWS_CX(v1, v3);
    DWS_CX(v4, v10); DWS_CX(v6, v7); DWS_CX(v8, v9); DWS_CX(v1, v2); DWS_CX(v4, v6); DWS_CX(v5, v7);
    DWS_CX(v8, v10); DWS_CX(v1, v4); DWS_CX(v2, v6); DWS_CX(v5, v8); DWS_CX(v7, v10); DWS_CX(v2, v4);
    DWS_CX(v3, v6); DWS_CX(v3, v5); DWS_CX(v6, v8); DWS_CX(v7, v9); DWS_CX(v3, v4); DWS_CX(v5, v6); DWS_CX(v7, v8);
    DWS_CX(v9, v10); DWS_CX(v6, v7); DWS_CX(v8, v9);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4; a[5] = v5; a[6] = v6; a[7] = v7; a[8] = v8; a[9] = v9;
    a[10] = v10;
}

/* n = 12: 40 compare-exchanges. */
template <typename W>
static inline void net_12(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4], v5 = a[5], v6 = a[6], v7 = a[7], v8 = a[8], v9 = a[9], v10 = a[10], v11 = a[11];
    DWS_CX(v4, v8); DWS_CX(v5, v6); DWS_CX(v7, v11); DWS_CX(v9, v10); DWS_CX(v0, v5); DWS_CX(v1, v7);
    DWS_CX(v2, v9); DWS_CX(v3, v4); DWS_CX(v0, v1); DWS_CX(v2, v3); DWS_CX(v4, v5); DWS_CX(v6, v8); DWS_CX(v7, v9);
    DWS_CX(v10, v11); DWS_CX(v0, v2); DWS_CX(v1, v3); DWS_CX(v4, v10); DWS_CX(v5, v11); DWS_CX(v6, v7);
    DWS_CX(v8, v9); DWS_CX(v1, v2); DWS_CX(v4, v6); DWS_CX(v5, v7); DWS_CX(v8, v10); DWS_CX(v9, v11);
    DWS_CX(v1, v4); DWS_CX(v2, v6); DWS_CX(v5, v8); DWS_CX(v7, v10); DWS_CX(v2, v4); DWS_CX(v3, v6); DWS_CX(v3, v5);
    DWS_CX(v6, v8); DWS_CX(v7, v9); DWS_CX(v3, v4); DWS_CX(v5, v6); DWS_CX(v7, v8); DWS_CX(v9, v10); DWS_CX(v6, v7);
    DWS_CX(v8, v9);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4; a[5] = v5; a[6] = v6; a[7] = v7; a[8] = v8; a[9] = v9;
    a[10] = v10; a[11] = v11;
}

/* n = 13: 46 compare-exchanges. */
template <typename W>
static inline void net_13(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4], v5 = a[5], v6 = a[6], v7 = a[7], v8 = a[8], v9 = a[9], v10 = a[10], v11 = a[11], v12 = a[12];
    DWS_CX(v1, v12); DWS_CX(v4, v8); DWS_CX(v5, v6); DWS_CX(v7, v11); DWS_CX(v9, v10); DWS_CX(v0, v5);
    DWS_CX(v1, v7); DWS_CX(v2, v9); DWS_CX(v3, v4); DWS_CX(v11, v12); DWS_CX(v0, v1); DWS_CX(v2, v3);
    DWS_CX(v4, v5); DWS_CX(v6, v8); DWS_CX(v7, v9); DWS_CX(v10, v11); DWS_CX(v0, v2); DWS_CX(v1, v3);
    DWS_CX(v4, v10); DWS_CX(v5, v11); DWS_CX(v6, v7); DWS_CX(v8, v9); DWS_CX(v1, v2); DWS_CX(v3, v12);
    DWS_CX(v4, v6); DWS_CX(v5, v7); DWS_CX(v8, v10); DWS_CX(v9, v11); DWS_CX(v1, v4); DWS_CX(v2, v6);
    DWS_CX(v5, v8); DWS_CX(v7, v10); DWS_CX(v2, v4); DWS_CX(v3, v6); DWS_CX(v9, v12); DWS_CX(v3, v5);
    DWS_CX(v6, v8); DWS_CX(v7, v9); DWS_CX(v10, v12); DWS_CX(v3, v4); DWS_CX(v5, v6); DWS_CX(v7, v8);
    DWS_CX(v9, v10); DWS_CX(v11, v12); DWS_CX(v6, v7); DWS_CX(v8, v9);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4; a[5] = v5; a[6] = v6; a[7] = v7; a[8] = v8; a[9] = v9;
    a[10] = v10; a[11] = v11; a[12] = v12;
}

/* n = 14: 51 compare-exchanges. */
template <typename W>
static inline void net_14(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4], v5 = a[5], v6 = a[6], v7 = a[7], v8 = a[8], v9 = a[9], v10 = a[10], v11 = a[11], v12 = a[12], v13 = a[13];
    DWS_CX(v0, v13); DWS_CX(v1, v12); DWS_CX(v4, v8); DWS_CX(v5, v6); DWS_CX(v7, v11); DWS_CX(v9, v10);
    DWS_CX(v0, v5); DWS_CX(v1, v7); DWS_CX(v2, v9); DWS_CX(v3, v4); DWS_CX(v6, v13); DWS_CX(v11, v12);
    DWS_CX(v0, v1); DWS_CX(v2, v3); DWS_CX(v4, v5); DWS_CX(v6, v8); DWS_CX(v7, v9); DWS_CX(v10, v11);
    DWS_CX(v12, v13); DWS_CX(v0, v2); DWS_CX(v1, v3); DWS_CX(v4, v10); DWS_CX(v5, v11); DWS_CX(v6, v7);
    DWS_CX(v8, v9); DWS_CX(v1, v2); DWS_CX(v3, v12); DWS_CX(v4, v6); DWS_CX(v5, v7); DWS_CX(v8, v10);
    DWS_CX(v9, v11); DWS_CX(v1, v4); DWS_CX(v2, v6); DWS_CX(v5, v8); DWS_CX(v7, v10); DWS_CX(v9, v13);
    DWS_CX(v2, v4); DWS_CX(v3, v6); DWS_CX(v9, v12); DWS_CX(v11, v13); DWS_CX(v3, v5); DWS_CX(v6, v8);
    DWS_CX(v7, v9); DWS_CX(v10, v12); DWS_CX(v3, v4); DWS_CX(v5, v6); DWS_CX(v7, v8); DWS_CX(v9, v10);
    DWS_CX(v11, v12); DWS_CX(v6, v7); DWS_CX(v8, v9);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4; a[5] = v5; a[6] = v6; a[7] = v7; a[8] = v8; a[9] = v9;
    a[10] = v10; a[11] = v11; a[12] = v12; a[13] = v13;
}

/* n = 15: 56 compare-exchanges. */
template <typename W>
static inline void net_15(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4], v5 = a[5], v6 = a[6], v7 = a[7], v8 = a[8], v9 = a[9], v10 = a[10], v11 = a[11], v12 = a[12], v13 = a[13], v14 = a[14];
    DWS_CX(v0, v13); DWS_CX(v1, v12); DWS_CX(v3, v14); DWS_CX(v4, v8); DWS_CX(v5, v6); DWS_CX(v7, v11);
    DWS_CX(v9, v10); DWS_CX(v0, v5); DWS_CX(v1, v7); DWS_CX(v2, v9); DWS_CX(v3, v4); DWS_CX(v6, v13);
    DWS_CX(v8, v14); DWS_CX(v11, v12); DWS_CX(v0, v1); DWS_CX(v2, v3); DWS_CX(v4, v5); DWS_CX(v6, v8);
    DWS_CX(v7, v9); DWS_CX(v10, v11); DWS_CX(v12, v13); DWS_CX(v0, v2); DWS_CX(v1, v3); DWS_CX(v4, v10);
    DWS_CX(v5, v11); DWS_CX(v6, v7); DWS_CX(v8, v9); DWS_CX(v12, v14); DWS_CX(v1, v2); DWS_CX(v3, v12);
    DWS_CX(v4, v6); DWS_CX(v5, v7); DWS_CX(v8, v10); DWS_CX(v9, v11); DWS_CX(v13, v14); DWS_CX(v1, v4);
    DWS_CX(v2, v6); DWS_CX(v5, v8); DWS_CX(v7, v10); DWS_CX(v9, v13); DWS_CX(v11, v14); DWS_CX(v2, v4);
    DWS_CX(v3, v6); DWS_CX(v9, v12); DWS_CX(v11, v13); DWS_CX(v3, v5); DWS_CX(v6, v8); DWS_CX(v7, v9);
    DWS_CX(v10, v12); DWS_CX(v3, v4); DWS_CX(v5, v6); DWS_CX(v7, v8); DWS_CX(v9, v10); DWS_CX(v11, v12);
    DWS_CX(v6, v7); DWS_CX(v8, v9);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4; a[5] = v5; a[6] = v6; a[7] = v7; a[8] = v8; a[9] = v9;
    a[10] = v10; a[11] = v11; a[12] = v12; a[13] = v13; a[14] = v14;
}

/* n = 16: 60 compare-exchanges. */
template <typename W>
static inline void net_16(W *a)
{
    W v0 = a[0], v1 = a[1], v2 = a[2], v3 = a[3], v4 = a[4], v5 = a[5], v6 = a[6], v7 = a[7], v8 = a[8], v9 = a[9], v10 = a[10], v11 = a[11], v12 = a[12], v13 = a[13], v14 = a[14], v15 = a[15];
    DWS_CX(v0, v13); DWS_CX(v1, v12); DWS_CX(v2, v15); DWS_CX(v3, v14); DWS_CX(v4, v8); DWS_CX(v5, v6);
    DWS_CX(v7, v11); DWS_CX(v9, v10); DWS_CX(v0, v5); DWS_CX(v1, v7); DWS_CX(v2, v9); DWS_CX(v3, v4);
    DWS_CX(v6, v13); DWS_CX(v8, v14); DWS_CX(v10, v15); DWS_CX(v11, v12); DWS_CX(v0, v1); DWS_CX(v2, v3);
    DWS_CX(v4, v5); DWS_CX(v6, v8); DWS_CX(v7, v9); DWS_CX(v10, v11); DWS_CX(v12, v13); DWS_CX(v14, v15);
    DWS_CX(v0, v2); DWS_CX(v1, v3); DWS_CX(v4, v10); DWS_CX(v5, v11); DWS_CX(v6, v7); DWS_CX(v8, v9);
    DWS_CX(v12, v14); DWS_CX(v13, v15); DWS_CX(v1, v2); DWS_CX(v3, v12); DWS_CX(v4, v6); DWS_CX(v5, v7);
    DWS_CX(v8, v10); DWS_CX(v9, v11); DWS_CX(v13, v14); DWS_CX(v1, v4); DWS_CX(v2, v6); DWS_CX(v5, v8);
    DWS_CX(v7, v10); DWS_CX(v9, v13); DWS_CX(v11, v14); DWS_CX(v2, v4); DWS_CX(v3, v6); DWS_CX(v9, v12);
    DWS_CX(v11, v13); DWS_CX(v3, v5); DWS_CX(v6, v8); DWS_CX(v7, v9); DWS_CX(v10, v12); DWS_CX(v3, v4);
    DWS_CX(v5, v6); DWS_CX(v7, v8); DWS_CX(v9, v10); DWS_CX(v11, v12); DWS_CX(v6, v7); DWS_CX(v8, v9);
    a[0] = v0; a[1] = v1; a[2] = v2; a[3] = v3; a[4] = v4; a[5] = v5; a[6] = v6; a[7] = v7; a[8] = v8; a[9] = v9;
    a[10] = v10; a[11] = v11; a[12] = v12; a[13] = v13; a[14] = v14; a[15] = v15;
}
#undef DWS_CX

/* Sort a[0, n), n <= SMALL_MAX, with the network for exactly n inputs. */
template <typename W>
static inline void small_sort(W *a, size_t n)
{
    switch (n) {
    case 0: case 1: return;
    case 2: { const W x = a[0], y = a[1]; const bool s = y < x; a[0] = s ? y : x; a[1] = s ? x : y; return; }
    case 3: net_3(a); return;
    case 4: net_4(a); return;
    case 5: net_5(a); return;
    case 6: net_6(a); return;
    case 7: net_7(a); return;
    case 8: net_8(a); return;
    case 9: net_9(a); return;
    case 10: net_10(a); return;
    case 11: net_11(a); return;
    case 12: net_12(a); return;
    case 13: net_13(a); return;
    case 14: net_14(a); return;
    case 15: net_15(a); return;
    default: net_16(a); return;
    }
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
