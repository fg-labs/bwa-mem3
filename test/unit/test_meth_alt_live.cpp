// test/unit/test_meth_alt_live.cpp — the trigger of the --meth seed prune's ALT realign.
//
// mem_meth_alt_live answers whether a read's regions hold a live ALT region: one
// on a contig the .alt lists that no primary-assembly region of equal or higher
// score overlaps by at least mask_level of the shorter of the two. A read for
// which it answers 1 is aligned again without the prune, so the rule decides
// which templates keep a pruned alignment. Pinned here on hand-built regions:
// the score comparison is `>=` (an equal primary-assembly hit shadows), the
// overlap is measured on the query against the shorter region at mask_level,
// a region on another marked contig never shadows, every ALT region is checked
// (not only the first or the best), and no marks or no regions answer 0.
//
// Fixtures are built in memory, no data files.

#include <cstdint>
#include <cstdlib>
#include <vector>

#include "doctest/doctest.h"
#include "bwamem.h"

namespace {

struct OptGuard {
    mem_opt_t *opt;
    OptGuard() : opt(mem_opt_init()) {}
    ~OptGuard() { free(opt); }
};

// Contigs 0 and 1 are on the primary assembly; 2 and 3 are listed in the .alt.
const uint8_t kAlt[4] = {0, 0, 1, 1};

mem_alnreg_t region(int rid, int qb, int qe, int score)
{
    mem_alnreg_t r = {};
    r.rid = rid;
    r.qb = qb;
    r.qe = qe;
    r.score = score;
    return r;
}

int live(const mem_opt_t *opt, std::vector<mem_alnreg_t> regions, const uint8_t *marks = kAlt)
{
    mem_alnreg_v v = {};
    v.n = v.m = regions.size();
    v.a = regions.data();
    return mem_meth_alt_live(opt, marks, &v);
}

} // namespace

TEST_SUITE("unit/meth_alt_live") {

TEST_CASE("mem_meth_alt_live: no marks, no regions and no ALT region answer 0")
{
    OptGuard g;
    CHECK(live(g.opt, {region(2, 0, 150, 150)}, nullptr) == 0);
    CHECK(live(g.opt, {}) == 0);
    CHECK(live(g.opt, {region(0, 0, 150, 150), region(1, 0, 150, 120)}) == 0);
}

TEST_CASE("mem_meth_alt_live: an ALT region alone, or with no overlapping primary-assembly region, is live")
{
    OptGuard g;
    CHECK(live(g.opt, {region(2, 0, 150, 150)}) == 1);
    // The primary-assembly region covers the other half of the read.
    CHECK(live(g.opt, {region(2, 0, 75, 75), region(0, 75, 150, 75)}) == 1);
    // A region with no contig (rid -1) is neither an ALT region nor a shadow.
    CHECK(live(g.opt, {region(2, 0, 150, 150), region(-1, 0, 150, 150)}) == 1);
    CHECK(live(g.opt, {region(-1, 0, 150, 150)}) == 0);
}

TEST_CASE("mem_meth_alt_live: an overlapping primary-assembly region shadows at an equal or higher score only")
{
    OptGuard g;
    CHECK(live(g.opt, {region(2, 0, 150, 140), region(0, 0, 150, 141)}) == 0);
    CHECK(live(g.opt, {region(2, 0, 150, 140), region(0, 0, 150, 140)}) == 0);
    CHECK(live(g.opt, {region(2, 0, 150, 140), region(0, 0, 150, 139)}) == 1);
    // Order in the array does not matter.
    CHECK(live(g.opt, {region(0, 0, 150, 139), region(2, 0, 150, 140)}) == 1);
    CHECK(live(g.opt, {region(0, 0, 150, 140), region(2, 0, 150, 140)}) == 0);
}

TEST_CASE("mem_meth_alt_live: the overlap is mask_level of the shorter region's query span")
{
    OptGuard g;
    REQUIRE(g.opt->mask_level == doctest::Approx(0.5));
    // ALT 0..100, primary 50..150: overlap 50 of min length 100, exactly mask_level.
    CHECK(live(g.opt, {region(2, 0, 100, 90), region(0, 50, 150, 95)}) == 0);
    // One base less than mask_level of the shorter one.
    CHECK(live(g.opt, {region(2, 0, 100, 90), region(0, 51, 151, 95)}) == 1);
    // A short primary-assembly region inside a long ALT one: the shorter span counts.
    CHECK(live(g.opt, {region(2, 0, 150, 30), region(0, 60, 90, 30)}) == 0);
    g.opt->mask_level = 0.9f;
    CHECK(live(g.opt, {region(2, 0, 100, 90), region(0, 50, 150, 95)}) == 1);
}

TEST_CASE("mem_meth_alt_live: only a primary-assembly region shadows, and every ALT region is checked")
{
    OptGuard g;
    // A better hit on another ALT contig is not a shadow.
    CHECK(live(g.opt, {region(2, 0, 150, 140), region(3, 0, 150, 150)}) == 1);
    // The first ALT region is shadowed; the second, on the read's other half, is not.
    CHECK(live(g.opt, {region(0, 0, 75, 75), region(2, 0, 75, 70), region(3, 75, 150, 75)}) == 1);
    // Both shadowed, by different primary-assembly regions.
    CHECK(live(g.opt, {region(0, 0, 75, 75), region(2, 0, 75, 70), region(1, 75, 150, 75), region(3, 75, 150, 75)}) == 0);
}

} // TEST_SUITE("unit/meth_alt_live")
