// test/framework/seqpair.h
//
// Shared test-only pair type. We deliberately do NOT use src/bandedSWA.h's
// SeqPair here: SeqPair is a flat-buffer descriptor (offsets into seqBufRef
// / seqBufQer) used by the production kernel, while TestPair owns its bytes
// for convenience of parameterization. seqpair_batch.{h,cpp} packs
// TestPairs into the flat SeqPair layout when a kernel needs it.

#ifndef BWA_TESTS_SEQPAIR_H
#define BWA_TESTS_SEQPAIR_H

#include <cstdint>
#include <string>
#include <vector>

namespace bwa_tests {

// A single ref/query pair with a human-readable tag used for diagnostic
// output (CAPTURE / INFO). Sequences are in 2-bit encoding (0=A, 1=C,
// 2=G, 3=T, 4=N), matching what kswv and ksw_align2 consume.
struct TestPair {
    std::vector<uint8_t> ref;
    std::vector<uint8_t> qry;
    std::string          tag;
};

// The longest reference and the longest query of a batch, raw (callers add their own kernel
// capacity slack), for sizing a batched kernel call.
struct PairDims {
    int32_t max_ref = 0;
    int32_t max_qry = 0;
};

inline PairDims max_pair_dims(const std::vector<TestPair> &pairs) {
    PairDims d;
    for (const auto &p : pairs) {
        if ((int32_t)p.ref.size() > d.max_ref) d.max_ref = (int32_t)p.ref.size();
        if ((int32_t)p.qry.size() > d.max_qry) d.max_qry = (int32_t)p.qry.size();
    }
    return d;
}

} // namespace bwa_tests

#endif
