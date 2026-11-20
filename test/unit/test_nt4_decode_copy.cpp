// nst_nt4_decode4_copy must write, for every byte, exactly what
// nst_nt4_decode(c, 4) returns: the --meth encodes of the original read
// (chained-seed filter, extension, region dedup, mate rescue) are that per-base
// call replaced by the block form. Every byte value is checked at every offset
// within a vector block, at lengths on both sides of the 16-, 32- and 64-byte
// block sizes, and the bytes outside [0, n) of the destination must be left
// alone.

#include "doctest/doctest.h"

#include "bntseq.h"

#include <cstddef>
#include <vector>

TEST_CASE("nst_nt4_decode4_copy matches nst_nt4_decode on every byte"
          * doctest::test_suite("unit/nt4_decode"))
{
    std::vector<unsigned char> src(256), dst(256, 0xEE);
    for (int c = 0; c < 256; ++c) src[c] = (unsigned char) c;
    nst_nt4_decode4_copy(dst.data(), src.data(), src.size());
    for (int c = 0; c < 256; ++c) {
        CAPTURE(c);
        CHECK(dst[c] == nst_nt4_decode((unsigned char) c, 4));
        CHECK(src[c] == (unsigned char) c);
    }
}

TEST_CASE("nst_nt4_decode4_copy at every length and offset, bounds untouched"
          * doctest::test_suite("unit/nt4_decode"))
{
    const size_t pad = 3;
    for (size_t n = 0; n <= 200; ++n) {
        for (size_t shift = 0; shift < 5; ++shift) {
            std::vector<unsigned char> src(n + 1), dst(pad + n + pad, 0xEE), want(pad + n + pad, 0xEE);
            for (size_t i = 0; i < n; ++i) {
                /* Walks all 256 values; shift moves each value across block lanes. */
                src[i] = (unsigned char) ((i * 37 + shift * 53 + n) & 0xFF);
                want[pad + i] = nst_nt4_decode(src[i], 4);
            }
            nst_nt4_decode4_copy(dst.data() + pad, src.data(), n);
            CAPTURE(n);
            CAPTURE(shift);
            CHECK(dst == want);
        }
    }
}
