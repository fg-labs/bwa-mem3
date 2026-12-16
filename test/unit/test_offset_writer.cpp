// test/unit/test_offset_writer.cpp
//
// out_plan and out_write_range (src/offset_writer.h) and text_chunks_t
// (src/text_chunks.h): the split
// of a batch's output into a head and a tail, written by one root process, and
// a body of whole aligned blocks, written by the batch's owner, so that no file
// block is written by two processes.
//
// The oracles are independent of the code under test: the plan is checked
// against a byte-by-byte enumeration of the aligned blocks inside a batch, the
// blocks two batches share are found by walking the parts block by block, and
// the written file is compared with the header and batch texts concatenated in
// memory.

#include "doctest/doctest.h"
#include "../../src/io_utils.h"
#include "../../src/offset_writer.h"
#include "../../src/text_chunks.h"
#include "run_in_child.h"
#include "temp_dir.h"

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <limits>
#include <map>
#include <random>
#include <string>
#include <signal.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <sys/types.h>
#include <unistd.h>
#include <utility>
#include <vector>

namespace {

// The parts out_plan should give, worked out from the definition by brute
// force: the body is every aligned block [kB, (k+1)B) inside [off, end); with
// no body, the boundary (if any) in [off, end] splits head from tail.
out_plan_t plan_by_enumeration(uint64_t off, uint64_t len, uint64_t block)
{
    const uint64_t end = off + len;
    uint64_t first = 0, n_blocks = 0;
    for (uint64_t start = off / block * block; start + block <= end; start += block) {
        if (start < off) continue;
        if (n_blocks++ == 0) first = start;
    }
    out_plan_t p;
    if (n_blocks > 0) {
        p.head_len = first - off;
        p.body_off = first;
        p.body_len = n_blocks * block;
        p.tail_len = end - (first + p.body_len);
        return p;
    }
    p.body_len = 0;
    p.head_len = len;
    p.tail_len = 0;
    for (uint64_t x = off; x <= end; ++x) {
        if (x % block == 0) {
            p.head_len = x - off;
            p.tail_len = end - x;
            break;
        }
    }
    p.body_off = off + p.head_len;
    return p;
}

void check_plan_shape(uint64_t off, uint64_t len, uint64_t block, const out_plan_t &p)
{
    INFO("off=" << off << " len=" << len << " block=" << block);
    CHECK(p.head_len + p.body_len + p.tail_len == len);
    CHECK(p.body_off == off + p.head_len);
    CHECK(p.body_len % block == 0);
    // The head holds no boundary (so a non-empty head does not start on one),
    // ends on one unless it is the whole batch, and the tail starts on one.
    // With head and tail shorter than a block, this pins the plan.
    if (p.head_len > 0) CHECK((off % block != 0 && (off + p.head_len - 1) / block == off / block));
    if (p.body_len > 0 || p.tail_len > 0) CHECK(p.body_off % block == 0);
    if (p.tail_len > 0) CHECK((p.body_off + p.body_len) % block == 0);
    CHECK(p.head_len < block);
    CHECK(p.tail_len < block);
}

// A text of `len` random bytes, and the same bytes as a text_chunks_t cut into
// buffers of random lengths in [1, max_chunk], with empty appends mixed in.
std::pair<std::string, text_chunks_t> random_text(std::mt19937_64 &rng, size_t len, size_t max_chunk)
{
    std::string s(len, '\0');
    uint64_t word = 0;
    for (size_t i = 0; i < len; ++i, word >>= 8) {
        if (i % 8 == 0) word = rng();
        s[i] = (char)('!' + (word & 0xff) % 90);
    }
    text_chunks_t t;
    size_t at = 0;
    while (at < len) {
        if (rng() % 4 == 0) REQUIRE(t.append_copy(s.data(), 0));
        const size_t n = std::min<size_t>(len - at, 1 + rng() % max_chunk);
        if (rng() % 2) {
            REQUIRE(t.append_copy(s.data() + at, n));
        } else {
            char *p = static_cast<char *>(malloc(n));
            REQUIRE(p != NULL);
            memcpy(p, s.data() + at, n);
            REQUIRE(t.append_owned(p, n));
        }
        at += n;
    }
    return std::make_pair(std::move(s), std::move(t));
}

std::string read_fd(int fd, size_t len)
{
    std::string s(len, '\0');
    REQUIRE(pread_all(fd, &s[0], len, 0));
    return s;
}

} // namespace

TEST_CASE("out_plan matches the aligned blocks inside every small batch"
          * doctest::test_suite("unit/offset_writer"))
{
    // Every (off, len) over a few blocks, for small powers of two: the plan
    // equals the enumeration and has the documented shape.
    for (uint64_t block = 1; block <= 16; block <<= 1) {
        for (uint64_t off = 0; off <= 3 * block; ++off) {
            for (uint64_t len = 0; len <= 4 * block; ++len) {
                const out_plan_t p = out_plan(off, len, block);
                const out_plan_t want = plan_by_enumeration(off, len, block);
                INFO("off=" << off << " len=" << len << " block=" << block);
                CHECK(p.head_len == want.head_len);
                CHECK(p.body_off == want.body_off);
                CHECK(p.body_len == want.body_len);
                CHECK(p.tail_len == want.tail_len);
                check_plan_shape(off, len, block, p);
            }
        }
    }
}

TEST_CASE("out_plan keeps its shape at large offsets and the end of the 64-bit range"
          * doctest::test_suite("unit/offset_writer"))
{
    std::mt19937_64 rng(0x0ff5e7);
    for (int i = 0; i < 20000; ++i) {
        const uint64_t block = (uint64_t)1 << (rng() % 31);
        const uint64_t off = rng() >> (rng() % 64);
        const uint64_t len = std::min<uint64_t>(rng() >> (rng() % 64), UINT64_MAX - off);
        check_plan_shape(off, len, block, out_plan(off, len, block));
    }
    // A batch in the last, partial block of the range: the next boundary would
    // be 2^64, so it is all head.
    const uint64_t block = (uint64_t)1 << 20;
    const out_plan_t p = out_plan(UINT64_MAX - 10, 10, block);
    CHECK(p.head_len == 10);
    CHECK(p.body_len == 0);
    CHECK(p.tail_len == 0);
    CHECK(p.body_off == UINT64_MAX);
    // One ending exactly at 2^64 - 1 from an aligned start: all tail.
    const out_plan_t q = out_plan(UINT64_MAX - (block - 1), block - 1, block);
    CHECK(q.head_len == 0);
    CHECK(q.body_len == 0);
    CHECK(q.tail_len == block - 1);
    // A bodyless batch across a boundary at a large offset: head and tail.
    const out_plan_t r = out_plan(((uint64_t)1 << 40) - 3, 5, 16);
    CHECK(r.head_len == 3);
    CHECK(r.body_len == 0);
    CHECK(r.tail_len == 2);
}

TEST_CASE("out_plan rejects a block size that is not a power of two and an end past 2^64 - 1"
          * doctest::test_suite("unit/offset_writer"))
{
    const int not_pow2 = bwa_tests::run_in_child([] { (void)out_plan(0, 10, 3); });
    CHECK(WIFSIGNALED(not_pow2));
    CHECK(WTERMSIG(not_pow2) == SIGABRT);
    const int zero = bwa_tests::run_in_child([] { (void)out_plan(0, 10, 0); });
    CHECK(WIFSIGNALED(zero));
    CHECK(WTERMSIG(zero) == SIGABRT);
    const int past_end = bwa_tests::run_in_child([] { (void)out_plan(UINT64_MAX - 10, 11, 16); });
    CHECK(WIFSIGNALED(past_end));
    CHECK(WTERMSIG(past_end) == SIGABRT);
}

TEST_CASE("consecutive batches share no block that holds body bytes"
          * doctest::test_suite("unit/offset_writer"))
{
    std::mt19937_64 rng(0xb10c);
    int bodies = 0, bodyless = 0, multiples = 0, empties = 0;
    for (int trial = 0; trial < 300; ++trial) {
        const uint64_t block = (uint64_t)1 << (rng() % 7);   // 1 .. 64
        uint64_t off = rng() % (3 * block);                   // the header's length
        // For each block touched: the batches that put body bytes in it, and
        // all the batches that put any byte in it, the header counting as
        // batch -1.
        std::map<uint64_t, std::vector<int>> body_in, any_in;
        for (uint64_t blk = 0; off > 0 && blk <= (off - 1) / block; ++blk) any_in[blk].push_back(-1);
        const int n_batches = 1 + (int)(rng() % 12);
        for (int b = 0; b < n_batches; ++b) {
            uint64_t len;
            switch (rng() % 4) {
            case 0: len = 0; ++empties; break;
            case 1: len = block * (rng() % 4); ++multiples; break;
            default: len = rng() % (4 * block); break;
            }
            const out_plan_t p = out_plan(off, len, block);
            REQUIRE(p.head_len + p.body_len + p.tail_len == len);
            const uint64_t parts[3][2] = {{off, p.head_len},
                                          {p.body_off, p.body_len},
                                          {p.body_off + p.body_len, p.tail_len}};
            for (int k = 0; k < 3; ++k) {
                if (parts[k][1] == 0) continue;
                const uint64_t first = parts[k][0] / block, last = (parts[k][0] + parts[k][1] - 1) / block;
                for (uint64_t blk = first; blk <= last; ++blk) {
                    std::vector<int> &any = any_in[blk];
                    if (any.empty() || any.back() != b) any.push_back(b);
                    if (k == 1) {
                        std::vector<int> &body = body_in[blk];
                        if (body.empty() || body.back() != b) body.push_back(b);
                    }
                }
            }
            (p.body_len ? bodies : bodyless) += 1;
            off += len;
        }
        for (const auto &kv : body_in) {
            INFO("trial=" << trial << " block=" << block << " block index=" << kv.first);
            CHECK(kv.second.size() == 1);
            CHECK(any_in[kv.first] == kv.second);
        }
    }
    // Both kinds of batch, and the edge lengths, were reached.
    CHECK(bodies > 100);
    CHECK(bodyless > 100);
    CHECK(multiples > 100);
    CHECK(empties > 100);
}

TEST_CASE("text_chunks_t copies and writes every byte range of its text"
          * doctest::test_suite("unit/offset_writer"))
{
    std::mt19937_64 rng(0x7e47);
    const int fd = bwa_tests::anon_temp_fd("offset_writer");
    REQUIRE(fd >= 0);
    for (int trial = 0; trial < 4; ++trial) {
        auto st = random_text(rng, 37, 1 + trial * 3);
        const std::string &s = st.first;
        const text_chunks_t &t = st.second;
        REQUIRE(t.size() == s.size());
        for (size_t i = 0; i < t.n_chunks(); ++i) REQUIRE(t.chunk(i).len > 0);
        // Every range is copied; two per start offset (a random length and the
        // rest of the text) are also written, which is enough to cross every
        // buffer boundary from every byte, and one empty range per trial.
        const uint64_t empty_from = rng() % (s.size() + 1);
        for (uint64_t from = 0; from <= s.size(); ++from) {
            for (uint64_t n = 0; from + n <= s.size(); ++n) {
                INFO("trial=" << trial << " from=" << from << " n=" << n);
                std::string got(n, '\0');
                REQUIRE(t.copy_range(from, n, &got[0]));
                CHECK(got == s.substr(from, n));
            }
            const uint64_t rest = s.size() - from;
            std::vector<uint64_t> lens = {rest ? 1 + rng() % rest : 0, rest};
            if (from == empty_from) lens.push_back(0);
            for (const uint64_t n : lens) {
                INFO("trial=" << trial << " from=" << from << " n=" << n);
                // Write the range after a sentinel byte, and check both.
                REQUIRE(ftruncate(fd, 0) == 0);
                const uint64_t at = 1 + rng() % 5;
                REQUIRE(pwrite(fd, "#", 1, (off_t)(at - 1)) == 1);
                REQUIRE(out_write_range(fd, t, from, n, at) == 0);
                const std::string file = read_fd(fd, at + n);
                CHECK(file[at - 1] == '#');
                CHECK(file.substr(at) == s.substr(from, n));
                struct stat sb;
                REQUIRE(fstat(fd, &sb) == 0);
                CHECK((uint64_t)sb.st_size == at + n);
            }
        }
        // Ranges outside the text are rejected and write nothing.
        char dummy[64];
        CHECK_FALSE(t.copy_range(s.size() + 1, 0, dummy));
        CHECK_FALSE(t.copy_range(1, s.size(), dummy));
        CHECK_FALSE(t.copy_range(2, UINT64_MAX, dummy));
        REQUIRE(ftruncate(fd, 0) == 0);
        CHECK(out_write_range(fd, t, s.size() + 1, 0, 0) == EINVAL);
        CHECK(out_write_range(fd, t, 1, s.size(), 0) == EINVAL);
        CHECK(out_write_range(fd, t, 2, UINT64_MAX, 0) == EINVAL);
        // A file offset past what off_t holds.
        const uint64_t off_max = (uint64_t)std::numeric_limits<off_t>::max();
        CHECK(out_write_range(fd, t, 0, 1, off_max) == EOVERFLOW);
        CHECK(out_write_range(fd, t, 0, 0, off_max + 1) == EOVERFLOW);
        // A range ending exactly at off_max fits (empty, so nothing is written).
        CHECK(out_write_range(fd, t, 0, 0, off_max) == 0);
        CHECK(out_write_range(fd, t, s.size(), 0, off_max) == 0);
        struct stat sb;
        REQUIRE(fstat(fd, &sb) == 0);
        CHECK(sb.st_size == 0);
    }
    close(fd);
}

TEST_CASE("text_chunks_t owns its buffers and moves them"
          * doctest::test_suite("unit/offset_writer"))
{
    text_chunks_t a;
    CHECK(a.size() == 0);
    CHECK(a.n_chunks() == 0);
    char *p = static_cast<char *>(malloc(3));
    REQUIRE(p != NULL);
    memcpy(p, "abc", 3);
    REQUIRE(a.append_owned(p, 3));
    CHECK(a.chunk(0).data == p);   // taken, not copied
    REQUIRE(a.append_owned(static_cast<char *>(malloc(1)), 0));   // freed, not appended
    REQUIRE(a.append_copy("defg", 4));
    // Refused, with nothing changed: a NULL buffer to either append, and a
    // real buffer whose length would take the total past 2^64 - 1, which stays
    // the caller's to free (a free on refusal is a double free under ASan, an
    // append a double free at destruction).
    CHECK_FALSE(a.append_owned(NULL, 5));
    CHECK_FALSE(a.append_copy(NULL, 5));
    char *q = static_cast<char *>(malloc(1));
    REQUIRE(q != NULL);
    const uint64_t too_long = UINT64_MAX - 6;   // 7 + too_long = 2^64
    if (too_long <= SIZE_MAX) {
        CHECK_FALSE(a.append_owned(q, (size_t)too_long));
        CHECK_FALSE(a.append_copy(q, (size_t)too_long));   // refused before allocating
    }
    free(q);
    CHECK(a.size() == 7);
    CHECK(a.n_chunks() == 2);
    CHECK(a.chunk(1).start == 3);
    char across[3] = {0};
    REQUIRE(a.copy_range(2, 2, across));   // the last byte of one buffer and the first of the next
    CHECK(std::string(across) == "cd");
    CHECK_FALSE(a.copy_range(0, 1, NULL));
    CHECK(a.copy_range(0, 0, NULL));
    text_chunks_t b(std::move(a));
    CHECK(a.size() == 0);
    CHECK(a.n_chunks() == 0);
    CHECK(b.size() == 7);
    text_chunks_t c;
    REQUIRE(c.append_copy("x", 1));
    c = std::move(b);
    CHECK(b.size() == 0);
    CHECK(b.n_chunks() == 0);
    // Moving into itself keeps the text.
    text_chunks_t &self = c;
    c = std::move(self);
    CHECK(c.size() == 7);
    CHECK(c.n_chunks() == 2);
    char got[8] = {0};
    REQUIRE(c.copy_range(0, 7, got));
    CHECK(std::string(got) == "abcdefg");
    c.clear();
    CHECK(c.size() == 0);
    CHECK(c.n_chunks() == 0);
}

// Owners write the bodies and a root writes the heads and tails, each through
// its own descriptor on one file, in a shuffled order. The file must be the
// header followed by every batch in order.
static void simulate_owners_and_root(uint64_t block, uint64_t max_len, size_t max_chunk, int n_batches,
                                     uint64_t seed)
{
    std::mt19937_64 rng(seed);
    bwa_tests::TempDir dir("offset_writer");
    const std::string path = dir.file("out.sam");
    const int root_fd = open(path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    REQUIRE(root_fd >= 0);
    const int n_owners = 3;
    int owner_fd[n_owners];
    for (int k = 0; k < n_owners; ++k) {
        owner_fd[k] = open(path.c_str(), O_WRONLY);
        REQUIRE(owner_fd[k] >= 0);
    }

    std::string want;
    auto header = random_text(rng, (size_t)(rng() % (2 * block)), (size_t)block);
    want += header.first;
    std::vector<std::pair<std::string, text_chunks_t>> batches;
    std::vector<uint64_t> offs;
    uint64_t off = header.first.size();
    int bodies = 0, bodyless = 0;
    for (int b = 0; b < n_batches; ++b) {
        uint64_t len;
        switch (b % 4) {
        case 0: len = rng() % block; break;                       // too short for a body
        case 1: len = block * (1 + rng() % (max_len / block)); break;   // a whole number of blocks
        default: len = rng() % (max_len + 1); break;
        }
        if (b == n_batches - 1) len = 0;
        batches.push_back(random_text(rng, (size_t)len, max_chunk));
        offs.push_back(off);
        want += batches.back().first;
        off += len;
    }

    // One write per part: (descriptor, batch, text offset, length, file offset).
    struct op_t { int fd; int batch; uint64_t from, n, file_off; };
    std::vector<op_t> ops;
    ops.push_back(op_t{root_fd, -1, 0, header.second.size(), 0});
    for (int b = 0; b < n_batches; ++b) {
        const uint64_t len = batches[b].second.size();
        const out_plan_t p = out_plan(offs[b], len, block);
        REQUIRE(p.head_len + p.body_len + p.tail_len == len);
        const int owner = owner_fd[rng() % n_owners];
        if (p.head_len) ops.push_back(op_t{root_fd, b, 0, p.head_len, offs[b]});
        if (p.body_len) ops.push_back(op_t{owner, b, p.head_len, p.body_len, p.body_off});
        if (p.tail_len)
            ops.push_back(op_t{root_fd, b, p.head_len + p.body_len, p.tail_len, p.body_off + p.body_len});
        (p.body_len ? bodies : bodyless) += 1;
    }
    std::shuffle(ops.begin(), ops.end(), rng);
    for (const op_t &o : ops) {
        const text_chunks_t &t = o.batch < 0 ? header.second : batches[o.batch].second;
        REQUIRE(out_write_range(o.fd, t, o.from, o.n, o.file_off) == 0);
    }
    for (int k = 0; k < n_owners; ++k) REQUIRE(close(owner_fd[k]) == 0);
    REQUIRE(close(root_fd) == 0);

    CHECK(bodies > 0);
    CHECK(bodyless > 0);
    const std::string got = dir.read("out.sam");
    REQUIRE(got.size() == want.size());
    CHECK(got == want);
}

TEST_CASE("owners and a root writing in any order produce the batches in order"
          * doctest::test_suite("unit/offset_writer"))
{
    SUBCASE("4 KiB blocks")
    {
        for (uint64_t seed = 1; seed <= 8; ++seed)
            simulate_owners_and_root(4096, 3 * 4096, 1500, 12, seed);
    }
    SUBCASE("64 KiB blocks")
    {
        simulate_owners_and_root((uint64_t)1 << 16, (uint64_t)2 << 16, (size_t)40 << 10, 8, 99);
    }
}

TEST_CASE("out_write_range returns a write error"
          * doctest::test_suite("unit/offset_writer"))
{
    text_chunks_t t;
    REQUIRE(t.append_copy("0123456789", 10));
    REQUIRE(t.append_copy("abcdef", 6));

    // A closed descriptor.
    const int fd = bwa_tests::anon_temp_fd("offset_writer");
    REQUIRE(fd >= 0);
    REQUIRE(close(fd) == 0);
    CHECK(out_write_range(fd, t, 0, 16, 0) == EBADF);
    // A descriptor open only for reading, from the second buffer on.
    bwa_tests::TempDir dir("offset_writer");
    dir.write("ro", "");
    const int ro = open(dir.file("ro").c_str(), O_RDONLY);
    REQUIRE(ro >= 0);
    CHECK(out_write_range(ro, t, 12, 3, 0) == EBADF);
    close(ro);
    // A full device, where there is one (Linux).
    const int full = open("/dev/full", O_WRONLY);
    if (full >= 0) {
        CHECK(out_write_range(full, t, 0, 16, 0) == ENOSPC);
        close(full);
    }
}

TEST_CASE("out_write_status maps a pwrite that wrote nothing to EIO"
          * doctest::test_suite("unit/offset_writer"))
{
    // pwrite_all_status returns -1 for a pwrite that wrote nothing, which no
    // descriptor here produces, so the mapping out_write_range applies is
    // checked on its own.
    CHECK(out_write_status(0) == 0);
    CHECK(out_write_status(-1) == EIO);
    CHECK(out_write_status(ENOSPC) == ENOSPC);
    CHECK(out_write_status(EBADF) == EBADF);
}

TEST_CASE("out_write_range returns an error on a buffer after the first"
          * doctest::test_suite("unit/offset_writer"))
{
    // A file size limit of 10 bytes: the first buffer (10 bytes) is written,
    // the second fails with EFBIG. In a child, since the limit is per process.
    text_chunks_t t;
    REQUIRE(t.append_copy("0123456789", 10));
    REQUIRE(t.append_copy("abcdef", 6));
    bwa_tests::TempDir dir("offset_writer");
    const std::string path = dir.file("limited");
    const int fd = open(path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    REQUIRE(fd >= 0);
    const int status = bwa_tests::run_in_child([&] {
        signal(SIGXFSZ, SIG_IGN);
        struct rlimit lim = {10, 10};
        if (setrlimit(RLIMIT_FSIZE, &lim) != 0) _exit(2);
        _exit(out_write_range(fd, t, 0, 16, 0) == EFBIG ? 0 : 1);
    });
    close(fd);
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);
    CHECK(dir.read("limited") == "0123456789");
}
