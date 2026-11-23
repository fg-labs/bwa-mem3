// Unit tests for bwa_shm_range_pmd_mapped (src/bwa_shm.cpp): the huge-page
// verdict for one range of a shared mapping, which decides whether an attach
// reads the staged seed jump table in place or copies it. On Linux they map
// shared memory a few PMD blocks long. The cases with huge pages need shmem THP
// on request (shmem_enabled [advise], [always] or [within_size]) and are skipped,
// with a message, where the kernel does not give the pages.

#include "doctest/doctest.h"

#include "bwa_shm.h"
#include "bwa_thp.h"

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string>

#if defined(__linux__)
#include <sys/mman.h>
#include <unistd.h>
#include <fstream>
#include <sstream>
#endif

TEST_CASE("shm range pmd: no range, or not Linux, cannot tell"
          * doctest::test_suite("unit/shm_range_pmd"))
{
    char b[16] = {0};
    CHECK(bwa_shm_range_pmd_mapped(NULL, sizeof b, b, 4) == -1);
    CHECK(bwa_shm_range_pmd_mapped(b, sizeof b, NULL, 4) == -1);
    CHECK(bwa_shm_range_pmd_mapped(b, sizeof b, b, 0) == -1);
    // A range that is not all inside the mapping.
    CHECK(bwa_shm_range_pmd_mapped(b + 4, 8, b, 4) == -1);
    CHECK(bwa_shm_range_pmd_mapped(b, 8, b + 4, 8) == -1);
    CHECK(bwa_shm_range_pmd_mapped(b, 8, b + 9, 1) == -1);
#if !defined(__linux__)
    CHECK(bwa_shm_range_pmd_mapped(b, sizeof b, b, sizeof b) == -1);
#endif
}

#if defined(__linux__)
namespace {

std::string read_text(const char *path)
{
    std::ifstream f(path);
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

size_t pmd_bytes()
{
    const unsigned long long v = std::strtoull(
        read_text("/sys/kernel/mm/transparent_hugepage/hpage_pmd_size").c_str(), NULL, 10);
    return v > 0 ? (size_t)v : (size_t)2 << 20;
}

// Shared anonymous memory (shmem, as a /dev/shm segment is) of len bytes,
// unmapped on the way out.
struct Shared {
    uint8_t *p = NULL;
    size_t len;
    explicit Shared(size_t n) : len(n)
    {
        void *m = mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
        if (m != MAP_FAILED) p = (uint8_t *)m;
    }
    ~Shared() { if (p != NULL) munmap(p, len); }
};

// The oracle: the PMD-mapped kB smaps reports for the whole mapping holding
// addr (the smaps parser alone, not the range check under test); -1 when it
// cannot be read.
int feed_vma(void *p, const char *data, size_t n)
{
    bwa_smaps_vma_feed((bwa_smaps_vma_parser_t *)p, data, n);
    return bwa_smaps_vma_done((const bwa_smaps_vma_parser_t *)p);
}

long long mapping_pmd_kb(const void *addr)
{
    bwa_smaps_vma_parser_t p;
    bwa_smaps_vma_init(&p, (unsigned long long)(uintptr_t)addr);
    if (bwa_proc_read_stream("/proc/self/smaps", feed_vma, &p) != 0) return -1;
    return bwa_smaps_vma_finish(&p) >= 0 ? p.pmd : -1;
}

// Whether shmem_enabled gives shared memory huge pages on request; if not,
// says why the caller is skipped.
bool huge_on_request()
{
    const std::string enabled = read_text("/sys/kernel/mm/transparent_hugepage/shmem_enabled");
    if (enabled.find("[advise]") != std::string::npos || enabled.find("[always]") != std::string::npos ||
        enabled.find("[within_size]") != std::string::npos)
        return true;
    MESSAGE("skipped: shmem_enabled gives shared memory no huge pages on request: " << enabled);
    return false;
}

} // namespace

TEST_CASE("shm range pmd: a mapping on small pages reads 0 for any range of it"
          * doctest::test_suite("unit/shm_range_pmd"))
{
    if (read_text("/sys/kernel/mm/transparent_hugepage/shmem_enabled").find("[force]") != std::string::npos) {
        MESSAGE("skipped: shmem_enabled [force] gives shared memory huge pages whatever its advice");
        return;
    }
    const size_t pmd = pmd_bytes();
    Shared m(3 * pmd);
    REQUIRE(m.p != NULL);
    madvise(m.p, m.len, MADV_NOHUGEPAGE);   // fails harmlessly without THP: small pages anyway
    std::memset(m.p, 1, m.len);
    CHECK(bwa_shm_range_pmd_mapped(m.p, m.len, m.p, m.len) == 0);
    CHECK(bwa_shm_range_pmd_mapped(m.p, m.len, m.p + pmd + 5, 100) == 0);
}

TEST_CASE("shm range pmd: a range on a mapping partly on huge pages reads its own blocks"
          * doctest::test_suite("unit/shm_range_pmd"))
{
    if (!huge_on_request()) return;
    const size_t pmd = pmd_bytes();
    // Three whole blocks and a page past them: the last page is in a block the
    // mapping holds only in part, which is never PMD-mapped.
    const size_t page = (size_t)sysconf(_SC_PAGESIZE);
    Shared m(3 * pmd + page);
    REQUIRE(m.p != NULL);
    if ((uintptr_t)m.p % pmd != 0) {
        MESSAGE("skipped: the kernel did not place the shared mapping on a PMD boundary");
        return;
    }
    // Block 1 on small pages, then blocks 0 and 2 (and the tail page) on huge
    // ones: the advice covers the whole mapping each time, so it stays one VMA,
    // and the pages keep the size they were first written with.
    madvise(m.p, m.len, MADV_NOHUGEPAGE);
    std::memset(m.p + pmd, 1, pmd);
    REQUIRE(madvise(m.p, m.len, MADV_HUGEPAGE) == 0);
    std::memset(m.p, 1, pmd);
    std::memset(m.p + 2 * pmd, 1, pmd + page);
    // Exactly blocks 0 and 2 PMD-mapped, by the oracle.
    if (mapping_pmd_kb(m.p) != (long long)(2 * pmd / 1024)) {
        MESSAGE("skipped: the kernel did not give exactly blocks 0 and 2 huge pages (memory fragmented?)");
        return;
    }
    // The mapping as a whole has PMD-mapped bytes; block 1's range has none.
    CHECK(bwa_shm_range_pmd_mapped(m.p, m.len, m.p + pmd, pmd) == 0);
    CHECK(bwa_shm_range_pmd_mapped(m.p, m.len, m.p + pmd + 64, 64) == 0);
    CHECK(bwa_shm_range_pmd_mapped(m.p, m.len, m.p + pmd - 8, 16) == 0);   // blocks 0 and 1
    CHECK(bwa_shm_range_pmd_mapped(m.p, m.len, m.p, m.len) == 0);
    // Ranges on huge blocks only, the partly held last block not asked for.
    CHECK(bwa_shm_range_pmd_mapped(m.p, m.len, m.p + 2 * pmd + 5, 100) == 1);
    CHECK(bwa_shm_range_pmd_mapped(m.p, m.len, m.p + 2 * pmd, pmd + page) == 1);
    CHECK(bwa_shm_range_pmd_mapped(m.p, m.len, m.p + 3 * pmd, page) == 0);   // no whole block: small pages
}

TEST_CASE("shm range pmd: a mapping wholly on huge pages reads 1 for its whole blocks"
          * doctest::test_suite("unit/shm_range_pmd"))
{
    if (!huge_on_request()) return;
    const size_t pmd = pmd_bytes();
    Shared m(3 * pmd);
    REQUIRE(m.p != NULL);
    if ((uintptr_t)m.p % pmd != 0) {
        MESSAGE("skipped: the kernel did not place the shared mapping on a PMD boundary");
        return;
    }
    REQUIRE(madvise(m.p, m.len, MADV_HUGEPAGE) == 0);
    std::memset(m.p, 1, pmd);   // block 0 resident; blocks 1 and 2 are faulted in by the check
    if (mapping_pmd_kb(m.p) != (long long)(pmd / 1024)) {
        MESSAGE("skipped: the kernel gave block 0 no huge page (memory fragmented?)");
        return;
    }
    CHECK(bwa_shm_range_pmd_mapped(m.p, m.len, m.p + pmd + 5, 2 * pmd - 5) == 1);
    // The check faulted blocks 1 and 2 in, and the oracle agrees they are huge.
    CHECK(mapping_pmd_kb(m.p) == (long long)(3 * pmd / 1024));
    CHECK(bwa_shm_range_pmd_mapped(m.p, m.len, m.p, m.len) == 1);
    // Only part of the mapping given: its whole blocks are those of the part.
    CHECK(bwa_shm_range_pmd_mapped(m.p, 2 * pmd + 8, m.p + pmd, pmd + 8) == 1);
}
#endif
