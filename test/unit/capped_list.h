// test/unit/capped_list.h — dropped-chain lists (mem_capped_t) for tests.

#ifndef BWA_MEM3_TEST_UNIT_CAPPED_LIST_H
#define BWA_MEM3_TEST_UNIT_CAPPED_LIST_H

#include <algorithm>
#include <tuple>
#include <vector>

#include "bwamem.h"

namespace bwa_tests {

// A dropped-chain list a mem_alnreg_v can borrow: the given chains, then the end
// entry. Empty gives NULL, as for a read that dropped nothing.
struct CappedList {
    std::vector<mem_capped_t> list;
    CappedList(std::vector<mem_capped_t> chains) : list(std::move(chains)) {
        if (!list.empty()) list.push_back({0, 0, 0});
    }
    mem_capped_t *get() { return list.empty() ? nullptr : list.data(); }
};

// One dropped chain of weight w on a read's whole length, len bases (none if w is 0).
inline CappedList capped_whole(int w, int len) {
    return w > 0 ? CappedList({{w, 0, len}}) : CappedList({});
}
inline CappedList capped_150(int w) { return capped_whole(w, 150); }

// A list's entries as (weight, qb, qe), lightest first: the reverse of mem_capped_list's order.
inline std::vector<std::tuple<int, int, int>> capped_entries(const mem_capped_t *c) {
    std::vector<std::tuple<int, int, int>> v;
    for (; c != nullptr && c->w > 0; ++c) v.emplace_back(c->w, c->qb, c->qe);
    std::sort(v.begin(), v.end());
    return v;
}

// capped_entries of capped_150(w).
inline std::vector<std::tuple<int, int, int>> capped_entries_150(int w) {
    CappedList c = capped_150(w);
    return capped_entries(c.get());
}

}  // namespace bwa_tests

#endif
