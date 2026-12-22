// test/unit/test_cigar_util_bam.cpp — the BAM CIGAR helpers in cigar_util.h
// must agree with htslib's (fg-labs/bwa-mem3#812).
//
// alt_lift.cpp is part of the alignment core and parses the .alt sidecar's
// CIGARs with these helpers instead of including htslib/sam.h. Including both
// headers here also checks that their names do not collide.

#include "htslib/sam.h"

#include "cigar_util.h"
#include "doctest/doctest.h"

TEST_CASE("cigar_bam_op_from_char matches htslib's bam_cigar_table for every byte"
          * doctest::test_suite("unit/cigar"))
{
    for (int ch = 0; ch < 256; ++ch) {
        CAPTURE(ch);
        int want = bam_cigar_table[ch];
        // 'B' (BAM_CBACK) is htslib-only, not a SAM op; the helper rejects it.
        if (want == BAM_CBACK) want = -1;
        CHECK(cigar_bam_op_from_char((unsigned char) ch) == want);
    }
}

TEST_CASE("CIGAR_BAM_* op codes and consume types match htslib"
          * doctest::test_suite("unit/cigar"))
{
    CHECK(CIGAR_BAM_MATCH == BAM_CMATCH);
    CHECK(CIGAR_BAM_INS == BAM_CINS);
    CHECK(CIGAR_BAM_DEL == BAM_CDEL);
    CHECK(CIGAR_BAM_REF_SKIP == BAM_CREF_SKIP);
    CHECK(CIGAR_BAM_SOFT_CLIP == BAM_CSOFT_CLIP);
    CHECK(CIGAR_BAM_HARD_CLIP == BAM_CHARD_CLIP);
    CHECK(CIGAR_BAM_PAD == BAM_CPAD);
    CHECK(CIGAR_BAM_EQUAL == BAM_CEQUAL);
    CHECK(CIGAR_BAM_DIFF == BAM_CDIFF);
    for (int op = 0; op <= CIGAR_BAM_DIFF; ++op) {
        CAPTURE(op);
        CHECK(cigar_bam_type(op) == bam_cigar_type(op));
    }
}

TEST_CASE("cigar_bam_gen/op/oplen round-trip like htslib's macros"
          * doctest::test_suite("unit/cigar"))
{
    const uint32_t lens[] = { 1u, 15u, 16u, 12345u, (1u << 28) - 1 };
    for (uint32_t len : lens) {
        for (int op = 0; op <= CIGAR_BAM_DIFF; ++op) {
            CAPTURE(len);
            CAPTURE(op);
            const uint32_t c = cigar_bam_gen(len, op);
            CHECK(c == (uint32_t) bam_cigar_gen(len, op));
            CHECK(cigar_bam_op(c) == (int) bam_cigar_op(c));
            CHECK(cigar_bam_oplen(c) == bam_cigar_oplen(c));
            CHECK(cigar_bam_op(c) == op);
            CHECK(cigar_bam_oplen(c) == len);
        }
    }
}
