// test/unit/test_bam_seq_pack.cpp
//
// bam_pack_seq_fwd / bam_pack_seq_rev (src/bam_seq_pack.h) against the bytes
// the BAM writer used to get in two steps: the SAM text of the bases ("ACGTN",
// or "TGCAN" of the reversed read, with a code above 4 read as N), packed two
// letters per byte by htslib's own letter codes (seq_nt16_table, the table
// bam_set1 packs SAM text with, not a copy of the packer's), the last low
// nibble 0 at an odd length. Every length through three vector blocks, so each
// block count meets each scalar remainder, with codes 0..7 and guard bytes on
// both sides of the output.

// htslib headers first: they share the KSTRING_H include guard with
// bwa-mem3's kstring.h.
#include "htslib/hts.h"

#include "doctest/doctest.h"
#include "../../src/bam_seq_pack.h"

#include <cstdint>
#include <cstring>
#include <vector>

namespace {

std::vector<uint8_t> pack_text(const std::vector<char> &text)
{
    std::vector<uint8_t> out((text.size() + 1) / 2, 0);
    for (size_t i = 0; i < text.size(); ++i)
        out[i >> 1] |= (uint8_t)(seq_nt16_table[(unsigned char)text[i]] << ((i & 1) ? 0 : 4));
    return out;
}

}  // namespace

TEST_CASE("bam_pack_seq: the packed bases of the SAM text, forward and reverse-complemented"
          * doctest::test_suite("unit/mem_io")) {
    uint64_t state = 0x9E3779B97F4A7C15ull;
    auto next = [&state]() {
        state ^= state << 13; state ^= state >> 7; state ^= state << 17;
        return state;
    };
    for (size_t n = 0; n <= 70; ++n) {
        for (int rep = 0; rep < 40; ++rep) {
            CAPTURE(n); CAPTURE(rep);
            // exactly n bytes, so a load past either end is out of bounds
            std::vector<uint8_t> src(n);
            for (size_t i = 0; i < n; ++i) src[i] = (uint8_t)(rep < 30 ? next() % 5 : next() % 8);
            std::vector<char> fwd_text(n), rev_text(n);
            for (size_t i = 0; i < n; ++i) {
                fwd_text[i] = "ACGTN"[src[i] <= 4 ? src[i] : 4];
                rev_text[i] = "TGCAN"[src[n - 1 - i] <= 4 ? src[n - 1 - i] : 4];
            }
            const std::vector<uint8_t> want_fwd = pack_text(fwd_text), want_rev = pack_text(rev_text);
            const size_t nb = (n + 1) / 2;
            for (int rev = 0; rev < 2; ++rev) {
                CAPTURE(rev);
                std::vector<uint8_t> dst(nb + 16, 0xA5);
                if (rev) bwamem3::bam_pack_seq_rev(dst.data() + 8, src.data(), n);
                else     bwamem3::bam_pack_seq_fwd(dst.data() + 8, src.data(), n);
                const std::vector<uint8_t> &want = rev ? want_rev : want_fwd;
                CHECK((nb == 0 || std::memcmp(dst.data() + 8, want.data(), nb) == 0));
                for (size_t g = 0; g < 8; ++g) {
                    CHECK(dst[g] == 0xA5);
                    CHECK(dst[8 + nb + g] == 0xA5);
                }
            }
        }
    }
}
