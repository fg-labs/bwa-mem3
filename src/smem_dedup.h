#ifndef SMEM_DEDUP_H
#define SMEM_DEDUP_H

#include <stdint.h>
#include "FMI_search.h"   // SMEM

#ifdef __cplusplus
extern "C" {
#endif

/* Compact adjacent key-identical SMEMs in a sorted array; return the new length.
 * An entry is kept only if it differs from the previous kept entry on
 * (rid,m,n,k,s).
 * `l` is deliberately NOT part of the key -- see smem_dedup.cpp for why.
 * Precondition: identical SMEMs are adjacent (true after smem_sort_rid_mn_gather's
 * rid + (m, n) sort in mem_collect_smem).
 * O(n), no allocation. n <= 1 is handled safely (returns n). */
int64_t smem_dedup_inplace(SMEM *a, int64_t n);

#ifdef __cplusplus
}
#endif

#endif /* SMEM_DEDUP_H */
