// test/unit/test_pestat_file.cpp
//
// The insert-size file `bwa-mem3 pestat` writes and `mem --insert-size-file`
// reads (src/pestat_file.cpp), and the read-name hash pestat samples by
// (src/pestat_sample.h).
//   - pestat_write_file -> pestat_read_file returns the same distribution, bit
//     for bit, for every orientation, failed ones included, and the mode line.
//   - pestat_mode_name names the chemistry and the scoring mode (5base is TAPS
//     chemistry, so it has no value of its own), and the reader accepts every
//     value it can give.
//   - Each orientation lands at its own index (0 FF, 1 FR, 2 RF, 3 RR).
//   - std 0 (one fragment length) is accepted; a negative std is not.
//   - The format line must be exact and the mode line is required, before the
//     column header.
//   - pestat_read_file refuses each malformed file with a reason naming the
//     problem, and leaves its outputs untouched.
//   - pestat_name_hash / pestat_hash_keeps_fraction are samtools' `view -s` rule:
//     the pinned values were checked against `samtools view -s 0.FRAC` (1.25).

#include "doctest/doctest.h"
#include "../../src/meth_xm.h"
#include "../../src/pestat.h"
#include "../../src/pestat_sample.h"
#include "../framework/temp_path.h"

#include <limits.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>

#include <string>

namespace {

// A scratch file under $TMPDIR holding `text`, removed on scope exit.
struct TempFile {
    std::string path;
    explicit TempFile(const std::string &text) {
        char buf[BWA_TEST_PATH_MAX];
        const int fd = bwa_test_mkstemp(buf, sizeof buf, "pestat_file_test");
        REQUIRE(fd >= 0);
        path = buf;
        REQUIRE(write(fd, text.data(), text.size()) == (ssize_t)text.size());
        close(fd);
    }
    ~TempFile() { unlink(path.c_str()); }
};

const char *const GOOD =
    "# bwa-mem3 pestat format 1\n"
    "# version x; sample n=100000 seed=0\n"
    "mode\tstandard\n"
    "orientation\tlow\thigh\tavg\tstd\tfailed\n"
    "FF\t0\t0\t0\t0\t1\n"
    "FR\t1\t1095\t399.117\t98.24236\t0\n"
    "RF\t0\t0\t0\t0\t1\n"
    "RR\t0\t0\t0\t0\t1\n";

// Parse `text`; return the reason on failure, "" on success. `mode` gets the mode.
std::string parse_error(const std::string &text, mem_pestat_t pes[4], std::string *mode = nullptr) {
    TempFile f(text);
    char err[512] = { 0 };
    const char *m = "unset";
    const int rc = pestat_read_file(f.path.c_str(), pes, &m, err, sizeof(err));
    if (mode != nullptr) *mode = m;
    return rc == 0 ? std::string() : std::string(err);
}

std::string replace(std::string s, const std::string &from, const std::string &to) {
    const size_t at = s.find(from);
    REQUIRE(at != std::string::npos);
    return s.replace(at, from.size(), to);
}

std::string write_to_string(const mem_pestat_t pes[4], const char *mode, const char *provenance) {
    char *buf = NULL;
    size_t len = 0;
    FILE *mem = open_memstream(&buf, &len);
    REQUIRE(mem != NULL);
    REQUIRE(pestat_write_file(mem, pes, mode, provenance) == 0);
    fclose(mem);
    const std::string text(buf, len);
    free(buf);
    return text;
}

}  // namespace

TEST_CASE("pestat file: write then read returns the distribution exactly" * doctest::test_suite("unit/pestat")) {
    mem_pestat_t in[4];
    memset(in, 0, sizeof(in));
    in[0] = { 50, 900, 1, 0., 0. };           // failed, values kept but unused
    in[1] = { 1, 1095, 0, 399.11700000000002, 98.242359999999991 };
    in[2] = { 2000, 6000, 0, 4000.5, 1e-9 };   // a tiny std must not round to 0
    in[3] = { 300, 300, 0, 300., 0. };        // one fragment length: std 0
    const std::string text = write_to_string(in, "meth=taps,scoring=neutral", "version test; sample n=10 seed=0");
    CHECK(text.rfind("# bwa-mem3 pestat format 1\n# version test; sample n=10 seed=0\n"
                     "mode\tmeth=taps,scoring=neutral\n", 0) == 0);

    mem_pestat_t out[4];
    std::string mode;
    REQUIRE(parse_error(text, out, &mode) == "");
    CHECK(mode == "meth=taps,scoring=neutral");
    for (int d = 0; d < 4; ++d) {
        CAPTURE(d);
        CHECK(out[d].failed == in[d].failed);
        CHECK(out[d].low == in[d].low);
        CHECK(out[d].high == in[d].high);
        CHECK(out[d].avg == in[d].avg);   // bit for bit: written with 17 digits
        CHECK(out[d].std == in[d].std);
    }
    CHECK(out[2].std > 0.);
}

TEST_CASE("pestat file: rows in any order land at their own index" * doctest::test_suite("unit/pestat")) {
    mem_pestat_t pes[4];
    const std::string reordered =
        "# bwa-mem3 pestat format 1\r\n"
        "mode\tstandard\r\n"
        "orientation\tlow\thigh\tavg\tstd\tfailed\r\n"
        "# a comment between rows\n"
        "RR\t70\t80\t75\t7.5\t0\n"
        "FR\t30\t40\t35\t3.5\t0\n"
        "\n"
        "RF\t50\t60\t55\t5.5\t0\n"
        "FF\t10\t20\t15\t1.5\t0\n";
    std::string mode;
    REQUIRE(parse_error(reordered, pes, &mode) == "");
    CHECK(mode == "standard");
    const struct { int low, high; double avg, std; } want[4] = {
        { 10, 20, 15., 1.5 },   // 0: FF
        { 30, 40, 35., 3.5 },   // 1: FR
        { 50, 60, 55., 5.5 },   // 2: RF
        { 70, 80, 75., 7.5 },   // 3: RR
    };
    for (int d = 0; d < 4; ++d) {
        CAPTURE(d);
        CHECK(pes[d].failed == 0);
        CHECK(pes[d].low == want[d].low);
        CHECK(pes[d].high == want[d].high);
        CHECK(pes[d].avg == want[d].avg);
        CHECK(pes[d].std == want[d].std);
    }
}

TEST_CASE("pestat file: std 0 is a valid estimate" * doctest::test_suite("unit/pestat")) {
    mem_pestat_t pes[4];
    REQUIRE(parse_error(replace(GOOD, "98.24236", "0"), pes) == "");
    CHECK(pes[1].failed == 0);
    CHECK(pes[1].std == 0.);
}

TEST_CASE("pestat file: malformed files are refused with a reason" * doctest::test_suite("unit/pestat")) {
    struct Case { const char *what; std::string text; const char *reason; };
    const std::string good(GOOD);
    const Case cases[] = {
        { "empty", "", "is empty" },
        { "no format line", replace(good, "# bwa-mem3 pestat format 1\n", ""), "format line" },
        { "other version", replace(good, "format 1", "format 2"), "version 2 is not supported" },
        { "version not a number", replace(good, "format 1", "format one"), "format line" },
        { "version with a leading zero", replace(good, "format 1", "format 01"), "format line" },
        { "version with a sign", replace(good, "format 1", "format +1"), "format line" },
        { "version after two spaces", replace(good, "format 1", "format  1"), "format line" },
        { "format line with trailing text", replace(good, "format 1", "format 1 x"), "format line" },
        { "no mode line", replace(good, "mode\tstandard\n", ""), "no mode line" },
        { "no header", replace(good, "orientation\tlow\thigh\tavg\tstd\tfailed\n", ""), "column header" },
        { "missing row", replace(good, "RR\t0\t0\t0\t0\t1\n", ""),
          "no row for orientation RR (all four are required: give an orientation that was not "
          "estimated as 'RR<TAB>0<TAB>0<TAB>0<TAB>0<TAB>1'" },
        { "duplicate row", good + "FR\t1\t1095\t399.117\t98.24236\t0\n", "FR appears more than once" },
        { "unknown orientation", replace(good, "RR\t", "XX\t"), "unknown orientation 'XX'" },
        { "too few fields", replace(good, "\t98.24236\t0\n", "\t0\n"), "6 tab-separated fields" },
        { "too many fields", replace(good, "\t98.24236\t0\n", "\t98.24236\t0\t7\n"), "6 tab-separated fields" },
        { "low not an integer", replace(good, "FR\t1\t", "FR\t1.5\t"), "must be integers" },
        { "high out of range", replace(good, "\t1095\t", "\t99999999999\t"), "must be integers" },
        { "avg not finite", replace(good, "399.117", "inf"), "finite numbers" },
        { "std not finite", replace(good, "98.24236", "nan"), "finite numbers" },
        { "std trailing junk", replace(good, "98.24236", "98.2x"), "finite numbers" },
        { "failed not 0 or 1", replace(good, "98.24236\t0\n", "98.24236\t2\n"), "must be 0 or 1" },
        { "low zero", replace(good, "FR\t1\t", "FR\t0\t"), "1 <= low <= high" },
        { "low above high", replace(good, "FR\t1\t1095", "FR\t2000\t1095"), "1 <= low <= high" },
        { "std negative", replace(good, "98.24236", "-1"), "std must not be negative" },
        { "all failed", replace(good, "98.24236\t0\n", "98.24236\t1\n"), "every orientation is marked failed" },
        { "unknown mode", replace(good, "mode\tstandard", "mode\tmeth=other"), "unknown mode 'meth=other'" },
        { "mode without the scoring", replace(good, "mode\tstandard", "mode\tmeth=emseq"), "unknown mode 'meth=emseq'" },
        { "a NUL byte in a row", replace(good, "FR\t1\t1095", std::string("FR\t1\0\t1095", 10)), "contains a NUL byte" },
        { "a NUL byte in a comment", replace(good, "sample n", std::string("sample\0n", 8)), "contains a NUL byte" },
        { "two mode lines", replace(good, "mode\tstandard\n", "mode\tstandard\nmode\tstandard\n"),
          "more than one mode line" },
        { "mode after the header", replace(replace(good, "mode\tstandard\n", ""), "FF\t", "mode\tstandard\nFF\t"),
          ":4: the mode line must come before the column header" },
    };
    for (const Case &c : cases) {
        CAPTURE(c.what);
        mem_pestat_t pes[4];
        memset(pes, 0x5a, sizeof(pes));
        mem_pestat_t before[4];
        memcpy(before, pes, sizeof(pes));
        std::string mode;
        const std::string err = parse_error(c.text, pes, &mode);
        CHECK(err.find(c.reason) != std::string::npos);
        CHECK(memcmp(pes, before, sizeof(pes)) == 0);   // outputs untouched on failure
        CHECK(mode == "unset");
    }
    mem_pestat_t pes[4];
    char err[512];
    const char *mode = "unset";
    CHECK(pestat_read_file("/nonexistent/pestat.tsv", pes, &mode, err, sizeof(err)) == -1);
    CHECK(std::string(err).find("cannot open insert-size file") != std::string::npos);
    CHECK(std::string(mode) == "unset");
}

TEST_CASE("pestat file: the mode names the chemistry and the scoring mode" * doctest::test_suite("unit/pestat")) {
    mem_opt_t opt;
    memset(&opt, 0, sizeof(opt));
    // Without --meth the chemistry and scoring fields do not matter.
    opt.meth_chem = METH_CHEM_TAPS;
    opt.meth_scoring = MEM_METH_SCORING_NEUTRAL;
    CHECK(std::string(pestat_mode_name(&opt)) == "standard");
    CHECK(!pestat_mode_is_meth(pestat_mode_name(&opt)));

    opt.meth_mode = 1;
    // --meth=5base is stored as TAPS chemistry (meth_opts_parse), so it reads as taps.
    const struct { int chem; const char *name; } chems[] = { { METH_CHEM_EMSEQ, "emseq" }, { METH_CHEM_TAPS, "taps" } };
    const struct { int scoring; const char *name; } scorings[] = {
        { MEM_METH_SCORING_COLLAPSED, "collapsed" },
        { MEM_METH_SCORING_GENOMIC, "genomic" },
        { MEM_METH_SCORING_NEUTRAL, "neutral" },
    };
    for (const auto &chem : chems) {
        for (const auto &scoring : scorings) {
            opt.meth_chem = chem.chem;
            opt.meth_scoring = scoring.scoring;
            const std::string want = std::string("meth=") + chem.name + ",scoring=" + scoring.name;
            CAPTURE(want);
            const char *name = pestat_mode_name(&opt);
            CHECK(std::string(name) == want);
            CHECK(pestat_mode_is_meth(name));
            // The reader accepts it and hands back the same static string.
            mem_pestat_t pes[4];
            std::string mode;
            REQUIRE(parse_error(replace(GOOD, "mode\tstandard", "mode\t" + want), pes, &mode) == "");
            CHECK(mode == want);
        }
    }
}

TEST_CASE("pestat file: orientation names follow the index" * doctest::test_suite("unit/pestat")) {
    CHECK(std::string(pestat_orientation_name(0)) == "FF");
    CHECK(std::string(pestat_orientation_name(1)) == "FR");
    CHECK(std::string(pestat_orientation_name(2)) == "RF");
    CHECK(std::string(pestat_orientation_name(3)) == "RR");
}

TEST_CASE("pestat hash: samtools view -s rule" * doctest::test_suite("unit/pestat")) {
    // Pinned against samtools 1.25: `samtools view -s 0.FRAC` keeps read1 from
    // 0.76 (not 0.75), A from 0.99 (not 0.98), and the HWI name from 0.69.
    CHECK(pestat_name_hash("read1", 0) == 0xefc14478u);
    CHECK(pestat_name_hash("A", 0) == 0xfffceb8du);
    CHECK(pestat_name_hash("HWI-ST1234:8:1101:1234:5678", 0) == 0xc2b0a204u);
    CHECK(!pestat_hash_keeps_fraction(pestat_name_hash("read1", 0), 0.75));
    CHECK(pestat_hash_keeps_fraction(pestat_name_hash("read1", 0), 0.76));
    CHECK(!pestat_hash_keeps_fraction(pestat_name_hash("A", 0), 0.98));
    CHECK(pestat_hash_keeps_fraction(pestat_name_hash("A", 0), 0.99));
    CHECK(pestat_hash_keeps_fraction(pestat_name_hash("HWI-ST1234:8:1101:1234:5678", 0), 0.69));
    // A nonzero seed is XORed in as given (samtools would first pass it through rand()).
    CHECK(pestat_name_hash("read1", 7) == 0x55a43808u);
    CHECK(pestat_name_hash("read1", 0xffffffffu) == 0x5fa431e8u);
    // Fraction 1 keeps everything.
    CHECK(pestat_hash_keeps_fraction(0xffffffffu, 1.0));
}

TEST_CASE("pestat hash: a byte >= 0x80 hashes as plain char, like samtools" * doctest::test_suite("unit/pestat")) {
    // htslib's X31 reads the name as plain char, so samtools' hash of a non-ASCII
    // name depends on the platform's char signedness; pestat keeps that parity.
#if CHAR_MIN < 0
    CHECK(pestat_name_hash("r\xe9" "ad1", 0) == 0x0bf800f0u);   // signed char: x86-64, Apple arm64
#else
    CHECK(pestat_name_hash("r\xe9" "ad1", 0) == 0x45869c20u);   // unsigned char: Linux aarch64
#endif
}
