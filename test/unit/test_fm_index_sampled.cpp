// Suffix-array values of 2^32 and more through convert-index's half of the index
// writer: fmi_split_sa, fmi_join_sa and write_fm_index_sampled.
//
// test/regression/convert_index.sh compares whole indexes, but its references
// are far too short for such a value. The writer does not check its samples
// against the BWT, so a short BWT can carry values of any size here.

#include "fm_index_writer.h"

#include "doctest/doctest.h"
#include "temp_dir.h"

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace {

// A made-up BWT with the sentinel at `primary`; every row goes through base().
struct TestRows final : public BwtRows {
    int64_t primary;
    explicit TestRows(int64_t p) : primary(p) {}
    uint8_t base(int64_t row) const override { return row == primary ? 4 : (uint8_t)(row * 7 % 4); }
    bool bases64(int64_t, uint64_t *) const override { return false; }
};

const int64_t G = (int64_t)1 << 32;
const int64_t kEdges[] = {0, 1, G / 2 - 1, G / 2, G - 1, G, G + 1, 2 * G - 1, 2 * G, 2 * G + 5,
                          6 * G + 0x89abcdefLL, 127 * G, 128 * G - 1};
const int64_t kNumEdges = (int64_t)(sizeof kEdges / sizeof kEdges[0]);

template <typename T>
std::vector<T> read_at(const std::string &path, int64_t offset, int64_t n) {
    std::vector<T> v((size_t)n);
    FILE *fp = fopen(path.c_str(), "rb");
    REQUIRE(fp != nullptr);
    const bool ok = fseeko(fp, (off_t)offset, SEEK_SET) == 0 && fread(v.data(), sizeof(T), v.size(), fp) == v.size();
    fclose(fp);
    REQUIRE(ok);
    return v;
}

}  // namespace

TEST_SUITE_BEGIN("unit/fm_index_sampled");

TEST_CASE("fmi_split_sa and fmi_join_sa keep all bits of a value above 2^32") {
    uint8_t hi = 0;
    uint32_t lo = 0;
    fmi_split_sa(6 * G + 0x89abcdefLL, &hi, &lo);
    CHECK(hi == 6);
    CHECK(lo == 0x89abcdefu);
    for (const int64_t sa : kEdges) {
        CAPTURE(sa);
        fmi_split_sa(sa, &hi, &lo);
        CHECK(fmi_join_sa(hi, lo) == sa);
    }
}

TEST_CASE("write_fm_index_sampled stores values above 2^32 at every rate") {
    const int64_t n_rows = 1000;   // a partial last block
    const TestRows rows(333);
    int64_t count[5] = {0};
    for (int64_t r = 0; r < n_rows; ++r)
        if (r != rows.primary) ++count[rows.base(r) + 1];
    for (int c = 1; c < 5; ++c) count[c] += count[c - 1];

    bwa_tests::TempDir dir("fm_index_sampled");
    for (int sa_compx = 0; sa_compx <= CP_SHIFT; ++sa_compx) {
        for (const int threads : {1, 3}) {
            CAPTURE(sa_compx);
            CAPTURE(threads);
            const Bwt2bitLayout L = fmi_bwt2bit_layout(n_rows, sa_compx);
            const int64_t n_samples = ((n_rows - 1) >> sa_compx) + 1;   // of rows that exist
            std::vector<uint8_t> hi((size_t)L.sa_sample_count, 0);
            std::vector<uint32_t> lo((size_t)L.sa_sample_count, 0);
            for (int64_t s = 0; s < n_samples; ++s)
                fmi_split_sa(kEdges[s % kNumEdges], &hi[(size_t)s], &lo[(size_t)s]);

            const std::string path = dir.file("idx");
            write_fm_index_sampled(path.c_str(), rows, n_rows - 1, count, hi.data(), lo.data(), sa_compx,
                                   threads, 0600);

            const std::vector<uint8_t> got_hi = read_at<uint8_t>(path, L.off_ms_byte, n_samples);
            const std::vector<uint32_t> got_lo = read_at<uint32_t>(path, L.off_ls_word, n_samples);
            int64_t mismatches = 0;
            // Decoded here, not with fmi_join_sa, so that an error in it cannot hide.
            for (int64_t s = 0; s < n_samples; ++s)
                mismatches += (int64_t)got_hi[(size_t)s] * G + got_lo[(size_t)s] != kEdges[s % kNumEdges];
            CHECK(mismatches == 0);
        }
    }
}

TEST_SUITE_END();
