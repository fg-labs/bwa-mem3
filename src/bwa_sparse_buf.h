/* Buffers sized for a worst case but touched only near their start.
 *
 * The banded-SW kernels size their DP scratch slab and 16-bit SoA staging buffers for the
 * longest sequences they accept (MAX_SEQ_LEN8 = 1088 and MAX_SEQ_LEN16 = 32768 positions per
 * lane): a kernel object's slab is about 2.1 MiB on NEON, 4.1 MiB on AVX2 and 8.3 MiB on
 * AVX-512BW, and each 16-bit call's two staging buffers 0.5, 1 or 2 MiB each, while a
 * short-read call touches only their first few KiB. From the heap such a buffer lands in
 * huge-page-backed allocator memory, where touching its first byte makes a whole 2 MiB page
 * resident, and the allocator keeps those pages after the free.
 *
 * bwa_sparse_alloc serves such buffers from private anonymous mappings advised
 * MADV_NOHUGEPAGE, so only the 4 KiB pages actually touched become resident. Freed buffers go
 * back to one process-wide free list and are reused by the next request that fits (best fit),
 * so the steady state makes no system calls and takes no new page faults; nothing is unmapped
 * or released until the process exits, so pages a long call touched stay resident. The
 * contents of a buffer are unspecified, exactly as from malloc.
 *
 * Where mmap is not used (not Linux or macOS), or when a mapping fails, these fall back to
 * posix_memalign (128-byte aligned) / free. Defined in bwa_sparse_buf.cpp, compiled once at
 * the baseline ISA, so every kernel tier shares the one pool. */
#ifndef BWA_SPARSE_BUF_H
#define BWA_SPARSE_BUF_H

#include <stddef.h>

#if defined(__linux__) || defined(__APPLE__)
#define BWA_SPARSE_MMAP 1
#endif

/* A buffer of at least `bytes` bytes, page aligned where it is mapped and 128-byte aligned
 * either way, contents unspecified; NULL only if both the mapping and the heap fallback fail. */
void *bwa_sparse_alloc(size_t bytes);

/* Release a buffer from bwa_sparse_alloc (NULL-safe). */
void bwa_sparse_free(void *p);

/* Whether `p` (from bwa_sparse_alloc, held or freed) is one of the pool's mappings rather than
 * a heap fallback buffer: only a mapping is page aligned and reused by the pool. For tests. */
bool bwa_sparse_is_mapped(const void *p);

#endif  // BWA_SPARSE_BUF_H
