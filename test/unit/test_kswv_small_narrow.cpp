// test/unit/test_kswv_small_narrow.cpp -- the AVX-512BW tier's small-call routing
// (KswvSmallNarrow, src/kswv_small_narrow.h).
//
// A kswv call that fits one AVX2 lane group (at most 32 8-bit or 16 16-bit
// pairs) runs on the AVX2 kernel, larger calls on the AVX-512BW kernel. The
// wrapper's output equals either kernel's (each pair's result depends only on
// that pair), so no output comparison can see a wrong boundary; it would only
// lose or waste time. These cases pin the boundary itself, at 32/33 and 16/17
// pairs, with recording stand-ins for the two kernels, and that each call is
// forwarded once with its arguments unchanged; and the two 16-bit exceptions that
// stay wide whatever the size (a call mixing pairs with and without a KSW_XSTOP
// target, and gap costs whose int16 arithmetic can wrap). An empty call runs
// neither kernel (test_kswv_small_narrow_lazy.cpp). Portable: the routing is plain
// C++, so it runs on every build, not only on an AVX-512BW host.

#include "doctest/doctest.h"
#include "kswv_small_narrow.h"

#include <vector>

namespace {

struct Call {
    int width;   // 8 or 16
    int32_t numPairs;
    uint16_t numThreads;
    int phase;
    const void *pairs, *ref, *qer, *aln;
};

class Recorder final : public Ikswv {
public:
    Recorder(std::vector<Call> *calls, bool scalar) : calls_(calls), scalar_(scalar) {}
    void getScores8(SeqPair *p, uint8_t *r, uint8_t *q, kswr_t *a, int32_t n, uint16_t t,
                    int phase) override {
        calls_->push_back({8, n, t, phase, p, r, q, a});
    }
    void getScores16(SeqPair *p, uint8_t *r, uint8_t *q, kswr_t *a, int32_t n, uint16_t t,
                     int phase) override {
        calls_->push_back({16, n, t, phase, p, r, q, a});
    }
    bool needsScalar() const override { return scalar_; }
    bool freedAddCode() const override { return false; }
private:
    std::vector<Call> *calls_;
    bool scalar_;
};

}  // namespace

TEST_CASE("KswvSmallNarrow: calls that fit one AVX2 lane group run on the narrow kernel"
          * doctest::test_suite("unit/kswv")) {
    CHECK(KswvSmallNarrow::NARROW_LANES8 == 32);
    CHECK(KswvSmallNarrow::NARROW_LANES16 == 16);
    std::vector<Call> wide, narrow;
    KswvSmallNarrow k(new Recorder(&wide, false), new Recorder(&narrow, false), true);
    SeqPair pairs[64] = {};
    uint8_t ref[1], qer[1];
    kswr_t aln[1];
    struct Case { int width; int32_t n; bool to_narrow; };
    const Case cases[] = {
        {8, 1, true},   {8, 31, true},  {8, 32, true},
        {8, 33, false}, {8, 64, false}, {8, 65, false},
        {16, 1, true},  {16, 15, true}, {16, 16, true},
        {16, 17, false}, {16, 32, false}, {16, 33, false},
    };
    for (const Case &c : cases) {
        CAPTURE(c.width);
        CAPTURE(c.n);
        CHECK((c.width == 8 ? KswvSmallNarrow::narrow8(c.n) : KswvSmallNarrow::narrow16(c.n))
              == c.to_narrow);
        wide.clear();
        narrow.clear();
        const int phase = c.n & 1;
        if (c.width == 8) k.getScores8(pairs, ref, qer, aln, c.n, 3, phase);
        else              k.getScores16(pairs, ref, qer, aln, c.n, 3, phase);
        std::vector<Call> &hit = c.to_narrow ? narrow : wide;
        CHECK((c.to_narrow ? wide : narrow).empty());
        REQUIRE(hit.size() == 1);
        CHECK(hit[0].width == c.width);
        CHECK(hit[0].numPairs == c.n);
        CHECK(hit[0].numThreads == 3);
        CHECK(hit[0].phase == phase);
        CHECK(hit[0].pairs == pairs);
        CHECK(hit[0].ref == ref);
        CHECK(hit[0].qer == qer);
        CHECK(hit[0].aln == aln);
    }
}

TEST_CASE("KswvSmallNarrow: needs the scalar fallback when either kernel does"
          * doctest::test_suite("unit/kswv")) {
    std::vector<Call> sink;
    for (int w = 0; w <= 1; ++w)
        for (int n = 0; n <= 1; ++n) {
            KswvSmallNarrow k(new Recorder(&sink, w != 0), new Recorder(&sink, n != 0), true);
            CHECK(k.needsScalar() == (w != 0 || n != 0));
        }
}

TEST_CASE("KswvSmallNarrow: a 16-bit call mixing KSW_XSTOP targets stays on the wide kernel"
          * doctest::test_suite("unit/kswv")) {
    std::vector<Call> wide, narrow;
    KswvSmallNarrow k(new Recorder(&wide, false), new Recorder(&narrow, false), true);
    SeqPair pairs[16] = {};
    uint8_t ref[1], qer[1];
    kswr_t aln[16];
    struct Case { int with_stop; bool to_narrow; };   // pairs (of 16) with a target
    for (const Case c : {Case{0, true}, Case{16, true}, Case{1, false}, Case{15, false}}) {
        CAPTURE(c.with_stop);
        for (int i = 0; i < 16; i++) pairs[i].h0 = i < c.with_stop ? (KSW_XSTOP | 20) : (KSW_XSUBO | 20);
        CHECK(KswvSmallNarrow::stops_uniform(pairs, 16) == c.to_narrow);
        wide.clear();
        narrow.clear();
        k.getScores16(pairs, ref, qer, aln, 16, 1, 1);
        CHECK(wide.size() == (c.to_narrow ? 0u : 1u));
        CHECK(narrow.size() == (c.to_narrow ? 1u : 0u));
        /* the 8-bit kernels end a call only when every lane is done, so 8-bit routing ignores targets */
        wide.clear();
        narrow.clear();
        k.getScores8(pairs, ref, qer, aln, 16, 1, 1);
        CHECK(narrow.size() == 1u);
        CHECK(wide.empty());
    }
}

TEST_CASE("KswvSmallNarrow: gap costs whose int16 arithmetic can wrap keep 16-bit calls wide"
          * doctest::test_suite("unit/kswv")) {
    /* o + 2e <= INT16_MAX on both gap types */
    CHECK(KswvSmallNarrow::gaps16_fit(6, 1, 6, 1));
    CHECK(KswvSmallNarrow::gaps16_fit(1, 16383, 0, 0));        // 32767
    CHECK_FALSE(KswvSmallNarrow::gaps16_fit(2, 16383, 6, 1));  // 32768 on deletions
    CHECK_FALSE(KswvSmallNarrow::gaps16_fit(6, 1, 0, 16400));  // 32800 on insertions
    CHECK_FALSE(KswvSmallNarrow::gaps16_fit(-1, 1, 6, 1));
    CHECK_FALSE(KswvSmallNarrow::gaps16_fit(6, 1, 6, -1));
    std::vector<Call> wide, narrow;
    KswvSmallNarrow k(new Recorder(&wide, false), new Recorder(&narrow, false), false);
    SeqPair pairs[4] = {};
    uint8_t ref[1], qer[1];
    kswr_t aln[4];
    k.getScores16(pairs, ref, qer, aln, 4, 1, 0);
    CHECK(wide.size() == 1u);
    CHECK(narrow.empty());
    k.getScores8(pairs, ref, qer, aln, 4, 1, 0);   // 8-bit scorings are bounded by a byte: unaffected
    CHECK(narrow.size() == 1u);
}
