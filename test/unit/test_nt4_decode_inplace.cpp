// nst_nt4_decode4_inplace must write, for every byte, exactly what
// nst_nt4_decode(c, 4) returns: the read encode in mem_collect_smem and
// read_memo_convert_non_reps is that per-base call replaced by the block form.
// Every byte value is checked at every offset within a vector block, at
// lengths on both sides of the 16-, 32- and 64-byte block sizes, and the bytes
// outside [0, n) must be left alone.

#include "doctest/doctest.h"

#include "bntseq.h"

#include <cstddef>
#include <vector>

TEST_CASE("nst_nt4_decode4_inplace matches nst_nt4_decode on every byte"
          * doctest::test_suite("unit/nt4_decode"))
{
    std::vector<unsigned char> all(256);
    for (int c = 0; c < 256; ++c) all[c] = (unsigned char) c;
    nst_nt4_decode4_inplace(all.data(), all.size());
    for (int c = 0; c < 256; ++c) {
        CAPTURE(c);
        CHECK(all[c] == nst_nt4_decode((unsigned char) c, 4));
    }
}

TEST_CASE("nst_nt4_decode4_inplace at every length and offset, bounds untouched"
          * doctest::test_suite("unit/nt4_decode"))
{
    const size_t pad = 3;
    for (size_t n = 0; n <= 200; ++n) {
        for (size_t shift = 0; shift < 5; ++shift) {
            std::vector<unsigned char> buf(pad + n + pad), want(pad + n + pad);
            for (size_t i = 0; i < buf.size(); ++i) {
                /* Walks all 256 values; shift moves each value across block lanes. */
                buf[i] = (unsigned char) ((i * 37 + shift * 53 + n) & 0xFF);
                want[i] = buf[i];
            }
            for (size_t i = 0; i < n; ++i) want[pad + i] = nst_nt4_decode(buf[pad + i], 4);
            nst_nt4_decode4_inplace(buf.data() + pad, n);
            CAPTURE(n);
            CAPTURE(shift);
            CHECK(buf == want);
        }
    }
}

TEST_CASE("nst_nt4_decode4_inplace is idempotent on an encoded read"
          * doctest::test_suite("unit/nt4_decode"))
{
    const char *read = "ACGTNacgtnRYKM-*.\t";
    std::vector<unsigned char> once(read, read + 18), twice;
    nst_nt4_decode4_inplace(once.data(), once.size());
    twice = once;
    nst_nt4_decode4_inplace(twice.data(), twice.size());
    CHECK(twice == once);
}
