/* bwa_sparse_alloc / bwa_sparse_free: see bwa_sparse_buf.h. A non-kernel object, built once at
 * the baseline ISA and linked into every build, so the kernels of every tier share one pool. */
#include "bwa_sparse_buf.h"

#include <stdint.h>
#include <stdlib.h>
#include <mutex>
#include <new>
#include <vector>

#if defined(BWA_SPARSE_MMAP)
#include <errno.h>
#include <stdio.h>
#include <string.h>
#include <atomic>
#include <sys/mman.h>
#include <unistd.h>
#include "bwa_madvise.h"   /* bwamem_madv_nohugepage, bwa_verbose */
#endif

namespace {

/* posix_memalign's alignment for the heap fallback: a cache line on every host (128 bytes on
 * Apple silicon), so also the 64 bytes the kernels' SIMD loads and stores need. */
const size_t kHeapAlign = 128;

#if defined(BWA_SPARSE_MMAP)
struct Block { void *p; size_t len; bool used; };

struct Pool {
    std::mutex mu; // not static: pool() never frees its Pool
    std::vector<Block> blocks;   // every mapping this process made, used or free
};

Pool &pool()
{
    // Never destroyed: kernel objects may be freed from static destructors or late thread
    // exits, after a function-local static object would have gone.
    static Pool *p = new Pool();
    return *p;
}

/* A failed mapping falls back to the heap (bwa_sparse_buf.h), where the buffer can sit on huge
 * pages again: say so once per process at -v 4, as the madvise helpers report their failures. */
void report_heap_fallback(size_t bytes, int err)
{
    static std::atomic<bool> reported{false};
    if (bwa_verbose >= 4 && !reported.exchange(true))
        fprintf(stderr, "[M::bwa_sparse_alloc] mmap of %zu bytes failed (%s); falling back to the heap\n",
                bytes, strerror(err));
}
#endif

}  // namespace

void *bwa_sparse_alloc(size_t bytes)
{
    if (bytes == 0) bytes = 1;
#if defined(BWA_SPARSE_MMAP)
    Pool &P = pool();
    {
        std::lock_guard<std::mutex> g(P.mu);
        Block *best = NULL;
        for (Block &b : P.blocks)
            if (!b.used && b.len >= bytes && (best == NULL || b.len < best->len)) best = &b;
        if (best != NULL) { best->used = true; return best->p; }
    }
    const long pg = sysconf(_SC_PAGESIZE);
    const size_t page = pg > 0 ? (size_t) pg : 4096;
    if (bytes <= SIZE_MAX - (page - 1)) {
        const size_t len = (bytes + page - 1) / page * page;
        void *p = mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (p != MAP_FAILED) {
            bwamem_madv_nohugepage(p, len);
            try {
                std::lock_guard<std::mutex> g(P.mu);
                P.blocks.push_back(Block{p, len, true});
                return p;
            } catch (const std::bad_alloc &) {
                munmap(p, len);   // not recorded, so not the pool's: try the heap instead
                report_heap_fallback(bytes, ENOMEM);
            }
        } else {
            report_heap_fallback(bytes, errno);
        }
    }
#endif
    void *p = NULL;
    return posix_memalign(&p, kHeapAlign, bytes) == 0 ? p : NULL;
}

void bwa_sparse_free(void *p)
{
    if (p == NULL) return;
#if defined(BWA_SPARSE_MMAP)
    Pool &P = pool();
    {
        std::lock_guard<std::mutex> g(P.mu);
        for (Block &b : P.blocks)
            if (b.p == p) { b.used = false; return; }
    }
#endif
    free(p);   // a heap fallback buffer
}

bool bwa_sparse_is_mapped(const void *p)
{
#if defined(BWA_SPARSE_MMAP)
    if (p == NULL) return false;
    Pool &P = pool();
    std::lock_guard<std::mutex> g(P.mu);
    for (const Block &b : P.blocks)
        if (b.p == p) return true;
#else
    (void) p;
#endif
    return false;
}
