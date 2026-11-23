// test/unit/test_bsw16_probe_skip.cpp — the 16-bit ladder's long-pair split under the certified
// band (bsw16_probe_skip_front_at): a pair whose SHORTER side is at least the cutoff skips the
// narrow rung and moves to the front; every other pair stays on the rung.
//
// Pinned here, on synthetic pairs, because the end-to-end fixture cannot place an extension's
// lengths at the cutoff: at cutoff 160, lengths 159/180 and 180/159 stay on the rung while
// 160/180, 180/160 and 160/160 skip it (a rule on the longer side, or a strict comparison, would
// move a different set); the returned count is the front's size, the front holds exactly the
// skipping pairs and the tail exactly the others, and no pair is lost or duplicated; a cutoff
// of 0 or below moves nothing and leaves the array untouched.

#include <algorithm>
#include <climits>
#include <vector>

#include "doctest/doctest.h"
#include "bandedSWA.h"
#include "bwamem.h"

TEST_CASE("probe clip slack: the ceil numerator does not wrap"
          * doctest::test_suite("unit/bandedswa")) {
    CHECK(mem_probe_clip_slack(INT_MAX, 2) == 1073741824);
    CHECK(mem_probe_clip_slack(INT_MAX, 1) == INT_MAX);
    CHECK(mem_probe_clip_slack(INT_MAX, INT_MAX) == 1);
    CHECK(mem_probe_clip_slack(8, 3) == 3);
    CHECK(mem_probe_clip_slack(0, 2) == 0);
    CHECK(mem_probe_clip_slack(-20, 3) == -6);
    CHECK(mem_probe_clip_slack(8, 0) == ADAPTIVE_BAND_START);
    CHECK(mem_probe_clip_slack(8, -1) == ADAPTIVE_BAND_START);
}

namespace {

struct Lens { int len1, len2; bool skips; };

std::vector<SeqPair> make_pairs(const std::vector<Lens> &lens)
{
    std::vector<SeqPair> pa(lens.size());
    for (size_t i = 0; i < lens.size(); i++) {
        pa[i].id = (int) i;
        pa[i].len1 = lens[i].len1;
        pa[i].len2 = lens[i].len2;
    }
    return pa;
}

}  // namespace

TEST_CASE("bsw16_probe_skip_front_at: the shorter side decides, at the cutoff inclusive"
          * doctest::test_suite("unit/bandedswa")) {
    const std::vector<Lens> lens = {
        {159, 180, false}, {160, 180, true},  {180, 159, false}, {180, 160, true},
        {160, 160, true},  {159, 159, false}, {300, 40, false},  {40, 300, false},
        {161, 400, true},  {0, 500, false},
    };
    std::vector<SeqPair> pa = make_pairs(lens);
    const int n = (int) pa.size();
    const int k = bsw16_probe_skip_front_at(pa.data(), n, 160);
    int want_k = 0;
    for (const Lens &l : lens) want_k += l.skips;
    REQUIRE(want_k == 4);   // non-vacuity: both sides of the boundary are present
    CHECK(k == want_k);
    std::vector<int> seen(n, 0);
    for (int i = 0; i < n; i++) {
        const int id = pa[i].id;
        REQUIRE(id >= 0);
        REQUIRE(id < n);
        seen[id]++;
        INFO("slot " << i << ": pair " << id << " (" << lens[id].len1 << ", " << lens[id].len2 << ")");
        CHECK(pa[i].len1 == lens[id].len1);
        CHECK(pa[i].len2 == lens[id].len2);
        CHECK(lens[id].skips == (i < k));   // front: the skipping pairs; tail: the rung's pairs
    }
    for (int id = 0; id < n; id++) CHECK(seen[id] == 1);
}

TEST_CASE("bsw16_probe_skip_front_at: a cutoff of 0 or below keeps every pair on the rung"
          * doctest::test_suite("unit/bandedswa")) {
    const std::vector<Lens> lens = {{200, 300, false}, {10, 20, false}, {500, 500, false}};
    for (int maxlen : {0, -1}) {
        std::vector<SeqPair> pa = make_pairs(lens);
        INFO("maxlen " << maxlen);
        CHECK(bsw16_probe_skip_front_at(pa.data(), (int) pa.size(), maxlen) == 0);
        for (int i = 0; i < (int) pa.size(); i++) CHECK(pa[i].id == i);
    }
    /* n = 0 at a positive cutoff moves nothing */
    CHECK(bsw16_probe_skip_front_at(nullptr, 0, 160) == 0);
}
