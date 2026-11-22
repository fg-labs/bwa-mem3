// test/unit/test_bwa_sparse_buf.cpp -- bwa_sparse_alloc / bwa_sparse_free (src/bwa_sparse_buf.h),
// the pool the banded-extension kernels take their DP slab and 16-bit SoA buffers from.
//
// The contract checked here: a buffer is at least the size asked for, 128-byte aligned, and page
// aligned where it is one of the pool's mappings (Linux, macOS; bwa_sparse_is_mapped, as a failed
// mapping falls back to the heap), writable over its whole length, never handed to two holders at
// once (also under concurrent use), and a freed mapping is reused by the next request it is the
// smallest fit for; freeing NULL does nothing. The pool is process-wide and other tests in this
// binary free kernel buffers into it, so the reuse cases use sizes that no kernel buffer has (an
// odd number of pages plus a few bytes). The kernels on reused, junk-filled buffers are checked
// in test/integration/test_bwa_sparse_buf_poison.cpp.

#include "doctest/doctest.h"

#include "bwa_sparse_buf.h"

#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <set>
#include <thread>
#include <vector>

#if defined(BWA_SPARSE_MMAP)
#include <unistd.h>
#endif

namespace {

size_t page_bytes()
{
#if defined(BWA_SPARSE_MMAP)
    const long pg = sysconf(_SC_PAGESIZE);
    return pg > 0 ? (size_t) pg : 4096;
#else
    return 4096;
#endif
}

}  // namespace

TEST_CASE("bwa_sparse_alloc: aligned, writable over the size asked for, and freeing NULL is a no-op"
          * doctest::test_suite("unit/bwa_sparse_buf")) {
    const size_t pg = page_bytes();
    int mapped = 0;
    for (size_t bytes : {(size_t) 1, (size_t) 64, pg - 1, pg, 3 * pg + 17}) {
        CAPTURE(bytes);
        auto *p = static_cast<unsigned char *>(bwa_sparse_alloc(bytes));
        REQUIRE(p != nullptr);
        CHECK((uintptr_t) p % 128 == 0);
        if (bwa_sparse_is_mapped(p)) {
            ++mapped;
            CHECK((uintptr_t) p % pg == 0);   // a fresh mapping or a reused one: both start on a page
        }
        memset(p, 0xA5, bytes);
        CHECK(p[0] == 0xA5);
        CHECK(p[bytes - 1] == 0xA5);
        bwa_sparse_free(p);
    }
#if defined(BWA_SPARSE_MMAP)
    // Non-vacuity: where the pool maps, these small buffers are mappings (a counted warning, not a
    // failure, if every one fell back to the heap, which the pool allows)
    WARN(mapped > 0);
#endif
    bwa_sparse_free(nullptr);
    CHECK(!bwa_sparse_is_mapped(nullptr));
    void *h = malloc(64);   // never the pool's
    REQUIRE(h != nullptr);
    CHECK(!bwa_sparse_is_mapped(h));
    free(h);
}

TEST_CASE("bwa_sparse_alloc: a buffer in use is never handed out again; a freed one is reused best fit"
          * doctest::test_suite("unit/bwa_sparse_buf")) {
    const size_t pg = page_bytes();
    // Two live buffers of one size are distinct and do not overlap.
    const size_t s = 37 * pg + 123;
    void *x = bwa_sparse_alloc(s), *y = bwa_sparse_alloc(s);
    REQUIRE(x != nullptr);
    REQUIRE(y != nullptr);
    CHECK(x != y);
    const uintptr_t xa = (uintptr_t) x, ya = (uintptr_t) y;
    CHECK((xa + s <= ya || ya + s <= xa));
    const bool y_mapped = bwa_sparse_is_mapped(y);
    bwa_sparse_free(y);
#if defined(BWA_SPARSE_MMAP)
    // The freed buffer, if a mapping, is the request's only exact fit: it comes back. (A heap
    // fallback buffer goes back to the heap, whose reuse the pool does not control.)
    void *z = bwa_sparse_alloc(s);
    if (y_mapped) CHECK(z == y);
    bwa_sparse_free(z);
    // Best fit: with a larger and a smaller buffer free, a request both fit takes the smaller one,
    // its exact fit, and a second one while the first is held takes the larger one, the only
    // other free buffer that fits. The pool is shared with every test that ran a kernel before
    // this one (its buffers stay mapped, free), so the sizes are page counts no other test frees:
    // a prime number of pages, far past any kernel buffer a unit test sizes (the kernels' SoA
    // buffers are whole multiples of 128 pages; with 152 pages, a buffer of that length an earlier
    // test freed made the exact fit ambiguous in the full x86 suite). Mapped, never touched, so
    // only address space. Where mapping that much fails (an address-space limit, strict
    // overcommit), the pool falls back to the heap, whose reuse it does not control, so the case
    // then checks nothing more.
    const size_t small_pages = 104729, big_pages = small_pages + 60;
    void *big = bwa_sparse_alloc((big_pages - 1) * pg + 1), *small = bwa_sparse_alloc((small_pages - 1) * pg + 1);
    REQUIRE(big != nullptr);
    REQUIRE(small != nullptr);
    const bool mapped = bwa_sparse_is_mapped(big) && bwa_sparse_is_mapped(small);
    bwa_sparse_free(big);
    bwa_sparse_free(small);
    if (mapped) {
        void *c = bwa_sparse_alloc((small_pages - 1) * pg + 1);
        CHECK(c == small);
        void *d = bwa_sparse_alloc((small_pages - 1) * pg + 1);
        CHECK(d == big);
        bwa_sparse_free(c);
        bwa_sparse_free(d);
    } else {
        MESSAGE("bwa_sparse_alloc: the large mappings fell back to the heap; best fit not checked");
    }
#endif
    bwa_sparse_free(x);
}

TEST_CASE("bwa_sparse_alloc: concurrent holders never share a buffer"
          * doctest::test_suite("unit/bwa_sparse_buf")) {
    // Every live buffer is recorded under a lock: a buffer handed to a second holder while the
    // first still has it is caught when it is recorded, however the threads interleave. Each
    // holder also writes its own tag over the buffer and reads it back after yielding.
    const size_t pg = page_bytes();
    std::atomic<int> bad{0}, shared{0};
    std::mutex mu;
    std::set<void *> live;
    std::vector<std::thread> ts;
    for (int t = 0; t < 4; t++)
        ts.emplace_back([t, pg, &bad, &shared, &mu, &live] {
            for (int it = 0; it < 100; it++) {
                const size_t bytes = (1 + (size_t) ((it + t) % 3)) * pg + 5;
                auto *p = static_cast<unsigned char *>(bwa_sparse_alloc(bytes));
                if (p == nullptr) { bad++; return; }
                {
                    std::lock_guard<std::mutex> g(mu);
                    if (!live.insert(p).second) shared++;
                }
                const unsigned char tag = (unsigned char) (16 * t + it % 16);
                memset(p, tag, bytes);
                std::this_thread::yield();   // let another holder run while this one owns the buffer
                if (p[0] != tag || p[bytes / 2] != tag || p[bytes - 1] != tag) bad++;
                {
                    std::lock_guard<std::mutex> g(mu);
                    live.erase(p);   // before the free: the pool may hand it out again at once
                }
                bwa_sparse_free(p);
            }
        });
    for (std::thread &th : ts) th.join();
    CHECK(shared.load() == 0);
    CHECK(bad.load() == 0);
}
