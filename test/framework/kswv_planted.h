// test/framework/kswv_planted.h
//
// Rescue jobs with planted hits, for the kswv window tests
// (test/unit/test_kswv_score2_zone_limit.cpp, test/integration/test_kswv_long_window.cpp):
// a random reference window holding copies of the mate whose last base sits on a chosen row.

#ifndef BWA_TESTS_KSWV_PLANTED_H
#define BWA_TESTS_KSWV_PLANTED_H

#include <cstdint>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"

#include "seqpair.h"

namespace bwa_tests {

// A hit: a copy of the query whose last base is on reference row `end`, with `mism` substitutions
// spread over it (0: exact).
struct PlantedHit { int end; int mism; };

// A random reference of len1 bases holding `hits`, written in order (a later hit overwrites an
// earlier one where they overlap; callers keep them apart).
inline TestPair planted_pair(std::mt19937 &rng, const std::vector<uint8_t> &qry, int len1,
                             const std::vector<PlantedHit> &hits, const std::string &tag) {
    TestPair p;
    p.qry = qry;
    p.ref.resize(len1);
    std::uniform_int_distribution<int> base(0, 3);
    for (auto &b : p.ref) b = (uint8_t)base(rng);
    const int l2 = (int)qry.size();
    for (const PlantedHit &h : hits) {
        REQUIRE(h.end >= l2 - 1);
        REQUIRE(h.end < len1);
        const int start = h.end - l2 + 1;
        for (int k = 0; k < l2; k++) p.ref[start + k] = qry[k];
        for (int m = 0; m < h.mism; m++) {
            const int k = (m + 1) * l2 / (h.mism + 1);
            p.ref[start + k] = (uint8_t)((qry[k] + 1) & 3);
        }
    }
    p.tag = tag;
    return p;
}

// A random query of l2 bases.
inline std::vector<uint8_t> random_query(std::mt19937 &rng, int l2) {
    std::uniform_int_distribution<int> base(0, 3);
    std::vector<uint8_t> qry(l2);
    for (auto &b : qry) b = (uint8_t)base(rng);
    return qry;
}

} // namespace bwa_tests

#endif
