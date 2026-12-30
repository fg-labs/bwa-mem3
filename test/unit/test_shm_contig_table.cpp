// Unit tests for the contig-table checks of a shared-memory load.
//
// bns_restore refuses an .ann whose names repeat or whose contigs do not tile
// the reference, and an .amb with a hole outside it. A segment staged by a build
// without those checks can hold such a table, so indexEle::bwa_idx_load_ele_from_shm
// makes the same ones. Each case packs a real index into a heap buffer (no shared
// memory object is created), breaks one field and loads it in a forked child,
// because the loader ends the process.

#include "doctest/doctest.h"
#include "run_in_child.h"
#include "stderr_capture.h"
#include "temp_dir.h"
#include "temp_index.h"

#include "bntseq.h"
#include "bwa_shm.h"
#include "read_index_ele.h"

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <string>
#include <sys/wait.h>
#include <unistd.h>

TEST_SUITE_BEGIN("unit/shm_contig_table");

TEST_CASE("a shm load refuses the contig table and holes a disk load refuses") {
    // a: [0, 40), with holes at [10, 15) and [15, 16); b: [40, 80).
    bwa_tests::TempIndex index({{"a", std::string(10, 'A') + std::string(5, 'N') + "R" + std::string(24, 'C')},
                                {"b", std::string(40, 'G')}});
    uint8_t *packed = nullptr;
    uint64_t len = 0;
    {
        bwa_tests::QuietStderr quiet;
        REQUIRE(bwa_shm_pack_from_disk(index.prefix().c_str(), &packed, &len) == 0);
    }
    const std::unique_ptr<uint8_t, decltype(&free)> release(packed, free);
    const auto section = [&](uint32_t kind) {
        uint64_t off = 0, size = 0;
        REQUIRE(bwa_shm_section_find(packed, kind, &off, &size) == 0);
        return packed + off;
    };
    bntann1_t *anns = (bntann1_t *)section(BWA_SHM_SEC_BNS_ANNS);
    bntamb1_t *ambs = (bntamb1_t *)section(BWA_SHM_SEC_BNS_AMBS);
    char *names = (char *)section(BWA_SHM_SEC_BNS_NAMES);  // "a\0" "\0" "b\0" "\0"
    REQUIRE(std::string(names) == "a");
    REQUIRE(std::string(names + 3) == "b");

    bwa_tests::TempDir dir("shm_contig_table");
    const std::string err = dir.file("err");
    const auto load = [&] {
        return bwa_tests::run_in_child([&] {
            indexEle idx;
            idx.bwa_idx_load_ele_from_shm(packed, (size_t)len);
            _exit(idx.idx->bns->n_seqs == 2 ? 0 : 3);
        }, err.c_str());
    };
    int status = load();
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);

    const struct {
        const char *message;
        std::function<void()> corrupt;
    } cases[] = {
        {"contig name 'a' appears more than once", [&] { names[3] = 'a'; }},
        {"contig 'a' has offset 10 and length 40, but the contigs before it end at 0",
         [&] { anns[0].offset = 10; }},
        {"contig 'b' has a negative length (-40)", [&] { anns[1].len = -40; }},
        {"the contig lengths add up to 79, not the reference length 80", [&] { anns[1].len = 39; }},
        {"hole 0 (offset 78, length 5) is empty or outside the reference (80 bases)", [&] { ambs[0].offset = 78; }},
        {"hole 1 (offset 15, length 1) starts before the end of hole 0 (16)", [&] { ambs[0].len = 6; }},
    };
    const std::string good((const char *)packed, (size_t)len);
    for (const auto &c : cases) {
        CAPTURE(c.message);
        c.corrupt();
        status = load();
        std::memcpy(packed, good.data(), good.size());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        CHECK(dir.read("err").find(std::string("the index staged in shared memory is corrupt: ") + c.message) !=
              std::string::npos);
    }
}

TEST_SUITE_END();
