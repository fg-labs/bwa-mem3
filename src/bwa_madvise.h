/*************************************************************************************
                           The MIT License

   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
   Copyright (C) 2019  Intel Corporation, Heng Li.
*****************************************************************************************/
#ifndef BWA_MADVISE_H
#define BWA_MADVISE_H

#include <stddef.h>
#include <stdint.h>

#if defined(__linux__)
#include <errno.h>
#include <stdio.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>
#endif

extern int bwa_verbose;

// Shrink [p, p + sz) to the largest sub-range whose start and end are both
// multiples of `page` (a power of two): start = round_up(p, page),
// end = round_down(p + sz, page). Stores the start in *start_out and returns the
// length, or returns 0 (leaving *start_out untouched) when no whole page fits,
// `page` is not a power of two, or p + sz overflows.
//
// madvise() rejects a start that is not page-aligned with EINVAL. The index
// arrays come from _mm_malloc with 64-byte alignment, and the pack table from
// calloc; glibc serves such large requests from mmap and returns a pointer just
// past its chunk header, so the start is never page-aligned and the whole hint
// would be dropped. Advising only the aligned interior gives up less than one
// page at each end.
static inline size_t bwamem_page_align_inward(uintptr_t p, size_t sz, size_t page,
                                              uintptr_t *start_out)
{
    if (page == 0 || (page & (page - 1)) != 0) return 0;
    const uintptr_t mask = (uintptr_t)page - 1;
    if (p > UINTPTR_MAX - mask) return 0;   // rounding p up would wrap
    const uintptr_t start = (p + mask) & ~mask;
    // If p + sz wraps, the wrapped end is below p and so below start: empty.
    const uintptr_t end = (p + sz) & ~mask;
    if (end <= start) return 0;
    *start_out = start;
    return (size_t)(end - start);
}

// madvise(advice) on the page-aligned interior of [p, p + sz) (bwamem_page_align_inward), the
// shared body of the two helpers below: a no-op off Linux, on an empty range, or when no whole
// page fits; a failure is reported (as `caller`, naming `advice_name`) only at -v 4.
static inline void bwamem_madvise_inward(void *p, size_t sz, int advice, const char *caller,
                                         const char *advice_name)
{
#if defined(__linux__)
    if (p == NULL || sz == 0) return;
    const long page = sysconf(_SC_PAGESIZE);
    if (page <= 0) return;
    uintptr_t start = 0;
    const size_t len = bwamem_page_align_inward((uintptr_t)p, sz, (size_t)page, &start);
    if (len == 0) return;
    if (madvise((void *)start, len, advice) != 0 && bwa_verbose >= 4) {
        const int e = errno;
        fprintf(stderr, "[M::%s] madvise(%s, %zu bytes) failed: %s\n",
                caller, advice_name, len, strerror(e));
    }
#else
    (void)p; (void)sz; (void)advice; (void)caller; (void)advice_name;
#endif
}

// Request transparent huge pages on a large allocation. The bwa-mem3 hg38
// index runtime working set is ~9.7 GB at the default 1/8 SA sample rate
// (cp_occ ~6.4 GB, the packed SA-sample high parts sa_hi ~0.1 GB, sa_ls_word
// ~3.2 GB) plus an ~800 MB pack table. With 4 KB pages the dTLB
// covers ~256 KB — a rounding error. Promoting to 2 MB THP pages (coverage
// ~128 MB per 64-entry TLB) dramatically cuts TLB pressure in the SMEM
// Occ-lookup, SA expansion, and reference-fetch loops. Best-effort: the
// hint is a no-op on non-Linux builds and on kernels without THP; a failure is
// reported only at -v 4 and never changes output.
static inline void bwamem_madv_hugepage(void *p, size_t sz)
{
#if defined(__linux__) && defined(MADV_HUGEPAGE)
    bwamem_madvise_inward(p, sz, MADV_HUGEPAGE, __func__, "MADV_HUGEPAGE");
#else
    (void)p; (void)sz;
#endif
}

// Ask the kernel NOT to back [p, p + sz) with transparent huge pages, so only
// the 4 KB pages actually touched become resident (bwa_sparse_buf.cpp's
// mappings: buffers sized for a worst case but touched near their start).
// Best-effort, as bwamem_madv_hugepage: a no-op off Linux and on kernels without
// THP; a failure is reported only at -v 4 and never changes output.
static inline void bwamem_madv_nohugepage(void *p, size_t sz)
{
#if defined(__linux__) && defined(MADV_NOHUGEPAGE)
    bwamem_madvise_inward(p, sz, MADV_NOHUGEPAGE, __func__, "MADV_NOHUGEPAGE");
#else
    (void)p; (void)sz;
#endif
}

#endif // BWA_MADVISE_H
