// test/unit/test_kswv_small_narrow_lazy.cpp -- KswvSmallNarrow builds its narrow (AVX2) kernel
// on first use (src/kswv_small_narrow.h). An object that only sees calls too large for one AVX2
// lane group never builds it; the first small call builds it once, and needsScalar() builds it
// too, since its answer must cover both kernels; freedAddCode() does not (the wide kernel's
// answer covers both); an empty call builds and runs nothing. Portable, like the routing tests.

#include "doctest/doctest.h"
#include "kswv_small_narrow.h"

namespace {

class Counter final : public Ikswv {
public:
    Counter(int *calls, bool scalar, bool addc = false)
        : calls_(calls), scalar_(scalar), addc_(addc) {}
    void getScores8(SeqPair *, uint8_t *, uint8_t *, kswr_t *, int32_t, uint16_t, int) override { ++*calls_; }
    void getScores16(SeqPair *, uint8_t *, uint8_t *, kswr_t *, int32_t, uint16_t, int) override { ++*calls_; }
    bool needsScalar() const override { return scalar_; }
    bool freedAddCode() const override { return addc_; }
private:
    int *calls_;
    bool scalar_;
    bool addc_;
};

}  // namespace

TEST_CASE("KswvSmallNarrow: the narrow kernel is built on the first small call, once"
          * doctest::test_suite("unit/kswv")) {
    int wide_calls = 0, narrow_calls = 0, builds = 0;
    KswvSmallNarrow k(new Counter(&wide_calls, false), [&]() -> Ikswv * {
        ++builds;
        return new Counter(&narrow_calls, false);
    }, true);
    SeqPair pairs[64] = {};
    uint8_t ref[1], qer[1];
    kswr_t aln[1];
    k.getScores8(pairs, ref, qer, aln, 33, 1, 0);
    k.getScores16(pairs, ref, qer, aln, 17, 1, 1);
    CHECK(builds == 0);
    CHECK_FALSE(k.narrow_built());
    CHECK(wide_calls == 2);
    k.getScores8(pairs, ref, qer, aln, 3, 1, 0);
    CHECK(builds == 1);
    CHECK(k.narrow_built());
    k.getScores16(pairs, ref, qer, aln, 16, 1, 1);
    k.getScores8(pairs, ref, qer, aln, 32, 1, 1);
    CHECK(builds == 1);
    CHECK(narrow_calls == 3);
    CHECK(wide_calls == 2);
}

TEST_CASE("KswvSmallNarrow: needsScalar() covers a narrow kernel not yet built"
          * doctest::test_suite("unit/kswv")) {
    for (int narrow_scalar = 0; narrow_scalar <= 1; ++narrow_scalar) {
        CAPTURE(narrow_scalar);
        int calls = 0, builds = 0;
        KswvSmallNarrow k(new Counter(&calls, false), [&]() -> Ikswv * {
            ++builds;
            return new Counter(&calls, narrow_scalar != 0);
        }, true);
        CHECK(k.needsScalar() == (narrow_scalar != 0));
        CHECK(builds == 1);
        CHECK(k.needsScalar() == (narrow_scalar != 0));
        CHECK(builds == 1);
    }
}

TEST_CASE("KswvSmallNarrow: an empty call runs no kernel and builds none"
          * doctest::test_suite("unit/kswv")) {
    /* mem_sam_pe_batch_run calls both widths even when one has no pairs: such a call must not build
     * the narrow kernel (or run either), so an object whose real work is all wide never builds it. */
    int wide_calls = 0, narrow_calls = 0, builds = 0;
    KswvSmallNarrow k(new Counter(&wide_calls, false), [&]() -> Ikswv * {
        ++builds;
        return new Counter(&narrow_calls, false);
    }, true);
    SeqPair pairs[64] = {};
    uint8_t ref[1], qer[1];
    kswr_t aln[1];
    k.getScores8(pairs, ref, qer, aln, 0, 1, 0);
    k.getScores16(pairs, ref, qer, aln, 0, 1, 1);
    k.getScores8(pairs, ref, qer, aln, 33, 1, 0);
    CHECK(builds == 0);
    CHECK_FALSE(k.narrow_built());
    CHECK(wide_calls == 1);
    CHECK(narrow_calls == 0);
    k.getScores16(pairs, ref, qer, aln, 1, 1, 1);   // the first nonempty narrow call builds it
    CHECK(builds == 1);
    CHECK(narrow_calls == 1);
}

TEST_CASE("KswvSmallNarrow: freedAddCode() is the wide kernel's and builds no narrow kernel"
          * doctest::test_suite("unit/kswv")) {
    for (int addc = 0; addc <= 1; ++addc) {
        CAPTURE(addc);
        int calls = 0, builds = 0;
        KswvSmallNarrow k(new Counter(&calls, false, addc != 0), [&]() -> Ikswv * {
            ++builds;
            return new Counter(&calls, false, addc == 0);
        }, true);
        CHECK(k.freedAddCode() == (addc != 0));
        CHECK(builds == 0);
        CHECK_FALSE(k.narrow_built());
    }
}
