// test/unit/test_blockbwt.cpp — the batched suffix sort (src/blockbwt.c) and its
// FM-index writer against the suffix array of libsais.
//
// `index` gives a small reference one thread, so its regression
// (test/regression/index_batched_sort.sh) never runs either in parallel. These
// cases call them directly, with several threads, on texts whose repeats put far
// more suffixes in one 8-mer than a part may hold.

#include <algorithm>
#include <cstdint>
#include <map>
#include <mutex>
#include <random>
#include <string>
#include <vector>

// What src/blockbwt.c includes: it is included in a namespace below.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "blockbwt.h"
#include "doctest/doctest.h"
#include "fm_index_writer.h"
#include "libsais/include/libsais.h"
#include "temp_dir.h"
#include "utils.h"

namespace {

// Allocations of the copy of the sort below. Each block starts with a header.
struct Header {
    size_t size;
    bool   of_batches; // see peak_of_batches
};
constexpr size_t              kHeader = 64;
int64_t                       live_bytes = 0;
std::map<std::string, size_t> largest;              // largest request, by function
std::map<std::string, int>    n_requests;           // by function
int64_t                       live_of_batches = 0;  // by blockbwt_build and sort_bucket: all that grows
int64_t                       peak_of_batches = 0;  // with a batch, but not the fixed scatter buffers
int                           fail_after = -1;      // fail one request, after this many (negative: none)
std::mutex                    alloc_mutex;
uint64_t                      test_seed = 0;        // of the random choices

// Changes the text during a build: its first word becomes Ts at the n-th request of
// `caller`.
struct TextChange {
    uint64_t*   text = nullptr;
    std::string caller;
    int         n = 0;
} text_change;

void* counted_alloc(size_t size, bool zero, const char* caller)
{
    std::lock_guard<std::mutex> lock(alloc_mutex);
    if (fail_after >= 0 && fail_after-- == 0) return nullptr;
    char* c = static_cast<char*>(zero ? calloc(size + kHeader, 1) : malloc(size + kHeader));
    if (!c) return nullptr;
    const std::string name = caller;
    const Header      h    = {size, name == "blockbwt_build" || name == "sort_bucket"};
    memcpy(c, &h, sizeof(h));
    live_bytes += (int64_t)size;
    if (h.of_batches) peak_of_batches = std::max(peak_of_batches, live_of_batches += (int64_t)size);
    // cut_parts comes after the sorts of the samples, which are bounded by the length
    // of the text: from here on, the largest one is that of a part.
    if (name == "cut_parts") largest.erase("sort_bucket");
    largest[name] = std::max(largest[name], size);
    if (++n_requests[name] == text_change.n && name == text_change.caller) text_change.text[0] = ~0ULL;
    return c + kHeader;
}

void counted_free(void* p)
{
    if (!p) return;
    std::lock_guard<std::mutex> lock(alloc_mutex);
    char*  c = static_cast<char*>(p) - kHeader;
    Header h;
    memcpy(&h, c, sizeof(h));
    live_bytes -= (int64_t)h.size;
    if (h.of_batches) live_of_batches -= (int64_t)h.size;
    free(c);
}

// The same code with limits that a small text reaches: parts may be small, and
// are cut at every other random suffix, which makes it try several times; every
// thread scans some of the text; keys are shorter, as for a text over 8.6 Gbases;
// and a difference cover of period 1024, as for a text over 78 Gbases. Its random
// choices follow from test_seed, so that a failure can be repeated.
namespace tiny {
#define MIN_PART 8
#define N_CAND 2
#define SCAN_CHUNK 4
#define MAX_KEY_BIT 22
#define MIN_V_BIT 10
#define SEED(t0) ((void)(t0), hash64(test_seed))
#define malloc(size) counted_alloc(size, false, __func__)
#define calloc(n, size) counted_alloc((n) * (size), true, __func__)
#define free counted_free
#include "../../src/blockbwt.c"
#undef malloc
#undef calloc
#undef free
} // namespace tiny

using Text = std::vector<uint8_t>; // bases, 0 to 3
using Build = int (*)(const uint64_t*, int64_t, int64_t, int, int, int, blockbwt_t*);

std::vector<uint64_t> pack(const Text& text)
{
    std::vector<uint64_t> t(text.size() / 32 + 3);
    for (size_t i = 0; i < text.size(); ++i) t[i / 32] |= (uint64_t)text[i] << (62 - 2 * (i % 32));
    return t;
}

// With the empty suffix first; empty if libsais failed.
std::vector<int32_t> suffix_array(const Text& text)
{
    std::vector<int32_t> sa(text.size() + 1);
    sa[0] = (int32_t)text.size();
    if (libsais(text.data(), sa.data() + 1, (int32_t)text.size(), 0, nullptr) != 0) sa.clear();
    return sa;
}

// Returns what is wrong with the output for `text`, or an empty string.
std::string compare(const Text& text, int64_t batch, int threads, int sa_bit, Build build)
{
    const int64_t len = (int64_t)text.size();
    blockbwt_t b;
    const int rc = build(pack(text).data(), len, batch, sa_bit, threads, 0, &b);
    if (rc != 0) return "failed " + std::to_string(rc);

    const std::vector<int32_t> sa = suffix_array(text);
    if (sa.empty()) return "libsais failed";
    std::string wrong;
    if (b.len != (uint64_t)len) wrong = "len";
    if (b.sa_bit != sa_bit) wrong = "sa_bit";
    for (int64_t row = 0; row <= len && wrong.empty(); ++row) {
        if (row % (1 << sa_bit) == 0 && b.ssa[row >> sa_bit] != (uint64_t)sa[row]) wrong = "ssa";
        if ((sa[row] == 0) != (b.primary == (uint64_t)row)) wrong = "primary";
        if ((b.bwt[row / 32] >> (2 * (row % 32)) & 3) != (sa[row] ? text[sa[row] - 1] : 0)) wrong = "bwt";
    }
    for (int c = 0; c < 5; ++c)
        if (b.acc[c] != std::count_if(text.begin(), text.end(), [c](uint8_t x) { return x < c; })) wrong = "acc";
    void (*const release)(void*) = build == tiny::blockbwt_build ? counted_free : free;
    release(b.bwt);
    release(b.ssa);
    return wrong;
}

Text random_text(int64_t n, unsigned seed)
{
    std::mt19937 rng(seed);
    Text         t((size_t)n);
    for (uint8_t& c : t) c = (uint8_t)(rng() & 3);
    return t;
}

Text repeated(const Text& unit, int64_t n)
{
    Text t((size_t)n);
    for (int64_t i = 0; i < n; ++i) t[(size_t)i] = unit[(size_t)i % unit.size()];
    return t;
}

void append(Text* t, const Text& more) { t->insert(t->end(), more.begin(), more.end()); }

struct Named {
    std::string name;
    Text        text;
};

// Deeper than either difference cover
std::vector<Named> long_repeats()
{
    std::vector<Named> r;
    r.push_back({"one base", Text(10000, 0)});
    r.push_back({"period 513", repeated(random_text(513, 513), 10000)});
    // An A run at residues of 512 that the difference cover does not sample
    Text unit = random_text(512, 1);
    std::fill(unit.begin() + 272, unit.begin() + 500, (uint8_t)0);
    r.push_back({"A runs between samples", repeated(unit, 12000)});
    Text copies = random_text(1000, 2);
    append(&copies, repeated(random_text(2500, 3), 6000));
    append(&copies, random_text(777, 4));
    append(&copies, repeated(random_text(2500, 3), 4000));
    r.push_back({"distant copies", copies});
    return r;
}

std::vector<Named> other_repeats()
{
    std::vector<Named> r;
    r.push_back({"AT", repeated({0, 3}, 10001)});
    for (int period : {3, 31, 171, 511, 512, 1000})
        r.push_back({"period " + std::to_string(period), repeated(random_text(period, (unsigned)period), 10000)});
    Text runs; // of many lengths; the last one ends the text
    for (int k = 0; k < 12; ++k) {
        append(&runs, random_text(50 + k, (unsigned)k));
        append(&runs, Text((size_t)(k * 137 % 1500 + 20), (uint8_t)(k % 3 ? 0 : 3)));
    }
    r.push_back({"runs", runs});
    return r;
}

// Each unit test has to be short, and a build of a small text takes a few ms: more with
// several threads, on a machine that runs other tests at the same time.
void check_texts(const std::vector<Named>& texts, int64_t batch, int threads, int sa_bit, Build build)
{
    for (const Named& r : texts) {
        CAPTURE(r.name);
        ++test_seed;
        CAPTURE(test_seed);
        CHECK(compare(r.text, batch, threads, sa_bit, build) == "");
    }
    if (build == tiny::blockbwt_build) CHECK(live_bytes == 0); // no others are counted
}

// Builds in which one request fails, after n others, for every 4th n.
void check_failures(int first)
{
    const Text  text = repeated({0, 0, 2}, 1500);
    std::string wrong;
    int         n = first;
    test_seed = 1;
    for (;; n += 4) {
        CAPTURE(n);
        fail_after = n;
        wrong = compare(text, 1000, 2, 3, tiny::blockbwt_build);
        CHECK(live_bytes == 0);
        if (fail_after >= 0) break; // there are no more than n
        CHECK(wrong == "failed -1");
    }
    fail_after = -1;
    CHECK(wrong == "");
    CHECK(n > 40);
}

} // namespace

TEST_SUITE("unit/blockbwt") {

TEST_CASE("blockbwt_build: long repeats, in one batch") { check_texts(long_repeats(), 1 << 30, 1, 3, blockbwt_build); }

TEST_CASE("blockbwt_build: other repeats, in one batch") { check_texts(other_repeats(), 1 << 30, 1, 3, blockbwt_build); }

TEST_CASE("blockbwt_build: long repeats, in batches, 3 threads") { check_texts(long_repeats(), 4000, 3, 3, blockbwt_build); }

TEST_CASE("blockbwt_build: long repeats, with tiny parts and a longer difference cover, 1 thread")
{
    test_seed = 0;
    check_texts(long_repeats(), 2500, 1, 0, tiny::blockbwt_build);
}

TEST_CASE("blockbwt_build: other repeats, with tiny parts and a longer difference cover, 1 thread")
{
    test_seed = 0;
    check_texts(other_repeats(), 2500, 1, 0, tiny::blockbwt_build);
}

TEST_CASE("blockbwt_build: long repeats, with tiny parts and a longer difference cover, 3 threads")
{
    test_seed = 10;
    check_texts(long_repeats(), 4000, 3, 0, tiny::blockbwt_build);
}

TEST_CASE("blockbwt_build: the random cuts between parts do not change the output")
{
    // An 8-mer of period 31 has about 100 suffixes here, and is cut into several parts.
    const Text text = repeated(random_text(31, 31), 3000);
    for (test_seed = 0; test_seed < 8; ++test_seed) {
        CAPTURE(test_seed);
        CHECK(compare(text, 700, 1, 1, tiny::blockbwt_build) == "");
    }
    CHECK(live_bytes == 0);
}

TEST_CASE("blockbwt_build: memory is bounded, however many suffixes start with the same 8 bases")
{
    // Long enough that the records of a batch are larger than any array by part.
    const size_t len = 120000, batch = 80000, threads = 2, max_part = batch / threads / 4;
    test_seed = 1;
    largest.clear();
    peak_of_batches = 0;
    CHECK(compare(Text(len, 0), (int64_t)batch, threads, 3, tiny::blockbwt_build) == "");
    CHECK(largest["sort_bucket"] <= max_part * 16); // of each thread
    CHECK(largest["blockbwt_build"] >= batch * 7); // the records, not an array by part (about 525 kB)
    CHECK(largest["blockbwt_build"] <= (batch + max_part) * 8);
    // All that is held at once: three arrays by part, of which there is at least one per
    // 8-mer; the BWT and the sampled suffix array; the records of one batch; and what each
    // thread sorts a part with.
    const size_t n_part = 65536 + 500, fixed = sizeof(tiny::ctx_t) + 3 * n_part * 8 + (len / 32 + 3) * 8 + (len / 8 + 1) * 8;
    CHECK(peak_of_batches <= (int64_t)(fixed + (batch + max_part) * 8 + threads * (max_part * 16 + 16384)));
}

TEST_CASE("blockbwt_build: short texts, around the 32-base words")
{
    for (int len : {1, 2, 7, 8, 9, 30, 31, 32, 33, 34, 63, 64, 65, 127, 128, 129, 130}) {
        CAPTURE(len);
        CHECK(compare(random_text(len, (unsigned)len), 1000, 1, 0, blockbwt_build) == "");
        CHECK(compare(Text((size_t)len, (uint8_t)(len & 3)), 20, 1, 1, blockbwt_build) == "");
    }
}

TEST_CASE("blockbwt_build: a failed allocation is reported, and nothing leaks, requests 0, 4, ...") { check_failures(0); }

TEST_CASE("blockbwt_build: a failed allocation is reported, and nothing leaks, requests 1, 5, ...") { check_failures(1); }

TEST_CASE("blockbwt_build: a failed allocation is reported, and nothing leaks, requests 2, 6, ...") { check_failures(2); }

TEST_CASE("blockbwt_build: a failed allocation is reported, and nothing leaks, requests 3, 7, ...") { check_failures(3); }

TEST_CASE("blockbwt_build: arguments out of range are refused")
{
    const std::vector<uint64_t> t = pack(random_text(100, 1));
    blockbwt_t b;
    CHECK(tiny::blockbwt_build(t.data(), 0, 100, 3, 1, 0, &b) == -2);
    // Too long for the ranks of the sample, then for a record: refused before it reads the text.
    CHECK(tiny::blockbwt_build(t.data(), 700000000000LL, 100, 3, 1, 0, &b) == -2);
    CHECK(tiny::blockbwt_build(t.data(), 1LL << 46, 100, 3, 1, 0, &b) == -2);
    CHECK(tiny::blockbwt_build(t.data(), 100, 0, 3, 1, 0, &b) == -2);
    CHECK(tiny::blockbwt_build(t.data(), 100, -5, 3, 1, 0, &b) == -2);
    CHECK(tiny::blockbwt_build(t.data(), 100, 100, -1, 1, 0, &b) == -2);
    CHECK(tiny::blockbwt_build(t.data(), 100, 100, 63, 1, 0, &b) == -2);
    CHECK(live_bytes == 0);
    CHECK(compare(random_text(100, 1), 100, 0, 3, tiny::blockbwt_build) == ""); // 0 threads: 1
}

TEST_CASE("blockbwt_build: a part that does not get the suffixes counted for it is an error, not an overflow")
{
    // A bug that made the counting and the scattering of suffixes disagree, by changing
    // the text between them: suffixes move to the last 8-mer, whose records are the last.
    for (const char* caller : {"sort_sample", "blockbwt_build"}) {
        CAPTURE(caller);
        std::vector<uint64_t> t = pack(random_text(3000, 5));
        n_requests.clear();
        text_change.text = t.data();
        text_change.caller = caller;
        text_change.n = text_change.caller == "sort_sample" ? 3 : 7; // its request for the records
        blockbwt_t b;
        CHECK(tiny::blockbwt_build(t.data(), 3000, 1 << 20, 3, 2, 0, &b) == -3);
        CHECK(t[0] == ~0ULL);
        CHECK(b.bwt == nullptr);
        CHECK(live_bytes == 0);
        text_change = TextChange();
    }
}

TEST_CASE("write_fm_index_blockbwt: with several stripes, the same file as from a suffix array")
{
    bwa_tests::TempDir dir;
    for (int len : {511, 4097}) // 512 rows are the fewest that make 4 stripes
        for (const Text& text : {random_text(len, 6), Text((size_t)len, 0)})
            for (int sa_bit : {0, 3, 6}) {
                CAPTURE(len);
                CAPTURE((int)text[0]);
                CAPTURE(sa_bit);
                blockbwt_t b;
                REQUIRE(blockbwt_build(pack(text).data(), len, len / 3, sa_bit, 1, 0, &b) == 0);
                int64_t primary = -1, expected_primary = -1;
                write_fm_index_blockbwt(dir.file("batched").c_str(), &b, &primary, 4);

                std::vector<uint8_t> buf(text); // as libsais_build_fm_index has it: 1 to 4, then 0
                for (uint8_t& c : buf) ++c;
                buf.push_back(0);
                const std::vector<int32_t> sa = suffix_array(text);
                REQUIRE(!sa.empty());
                write_fm_index_streaming(dir.file("sa").c_str(), buf.data(), sa.data(), false, len, b.acc,
                                         &expected_primary, sa_bit, 1);
                CHECK(primary == expected_primary);
                CHECK(dir.read("batched") == dir.read("sa"));
                free(b.bwt);
                free(b.ssa);
            }
}

}  // TEST_SUITE("unit/blockbwt")
