// test/unit/test_read_pack.cpp
//
// Reads held two bits a base (src/read_pack.h, BWA3_READS_2BIT). The invariants
// output identity rests on:
//   (1) pack -> unpack gives back the exact ASCII bytes and the NUL, at every
//       length across the 4-base byte edges, and two packed reads of one
//       length hold equal bytes exactly when their bases are equal;
//   (2) any byte other than uppercase A/C/G/T, anywhere in the read, refuses
//       the pack (N, lowercase, IUPAC, '-', '.', control and high bytes);
//   (3) the --meth projection on the packed form unpacks to the ASCII
//       projection;
//   (4) the reader with packing on returns every read's bases as the reader
//       without it does: packed reads unpack to them, every other read is the
//       same ASCII bytes, and the arena gives back a refused pack, also
//       when the pack grew a new block and in batches that span blocks;
//   (5) the --dedup-reads pre-pass groups packed reads exactly as it groups
//       their ASCII, N-rich and lowercase reads included.

#include "doctest/doctest.h"
#include "temp_dir.h"

#include "bwa.h"
#include "fast_reader.h"
#include "fast_reader_bseq.h"
#include "read_arena.h"
#include "read_memo.h"
#include "read_pack.h"

#include <fcntl.h>
#include <unistd.h>

#include <cstdint>
#include <cstring>
#include <random>
#include <string>
#include <vector>

namespace {

std::string random_acgt(std::mt19937 &rng, size_t n) {
    static const char b[] = "ACGT";
    std::string s(n, 'A');
    for (auto &c : s) c = b[rng() & 3];
    return s;
}

std::vector<uint8_t> pack(const std::string &s, int *ok) {
    // Garbage-filled, so a byte the pack failed to write would show.
    std::vector<uint8_t> p(read_pack_bytes(s.size()) + 1, 0xA5);
    *ok = read_pack_acgt(s.data(), s.size(), p.data());
    p.pop_back();
    return p;
}

// Independent oracle for the documented layout (read_pack.h): base i in bits
// 2*(i%4) of byte i/4, A=0 C=1 G=2 T=3, unused high bits zero. Scalar, one
// base at a time, so it shares nothing with the vector paths it checks.
std::vector<uint8_t> pack_oracle(const std::string &s) {
    std::vector<uint8_t> p((s.size() + 3) / 4, 0);
    for (size_t i = 0; i < s.size(); ++i) {
        const unsigned code = s[i] == 'A' ? 0u : s[i] == 'C' ? 1u : s[i] == 'G' ? 2u : 3u;
        p[i / 4] = (uint8_t)(p[i / 4] | (code << (2 * (i % 4))));
    }
    return p;
}

std::string unpack(const std::vector<uint8_t> &p, size_t l) {
    std::string out(l + 2, '#');
    read_unpack_acgt(p.data(), l, &out[0]);
    CHECK(out[l] == '\0');
    CHECK(out[l + 1] == '#');  // writes l + 1 bytes, no more
    return out.substr(0, l);
}

} // namespace

TEST_CASE("read_pack: round trip at every length 0..200, equal bases <=> equal bytes" * doctest::test_suite("unit/read_pack")) {
    std::mt19937 rng(17);
    for (size_t n = 0; n <= 200; ++n) {
        const std::string s = random_acgt(rng, n);
        int ok = 0;
        const auto p = pack(s, &ok);
        CAPTURE(n);
        REQUIRE(ok == 1);
        CHECK(p.size() == (n + 3) / 4);
        CHECK(p == pack_oracle(s));   // the bytes, not only the round trip
        CHECK(unpack(pack_oracle(s), n) == s);
        CHECK(unpack(p, n) == s);
        // Unused high bits of the last byte are zero.
        if (n % 4) CHECK((p.back() >> (2 * (n % 4))) == 0);
        // A one-base change changes the packed bytes; the same bases give the same bytes.
        if (n > 0) {
            std::string t = s;
            const size_t at = rng() % n;
            t[at] = t[at] == 'A' ? 'C' : 'A';
            int ok2 = 0, ok3 = 0;
            CHECK(pack(t, &ok2) != p);
            CHECK(pack(s, &ok3) == p);
        }
    }
}

TEST_CASE("read_pack: any byte other than uppercase ACGT refuses the pack" * doctest::test_suite("unit/read_pack")) {
    std::mt19937 rng(23);
    const char bad[] = {'N', 'n', 'a', 'c', 'g', 't', 'R', 'Y', '-', '.', '\0', '\t', '\r', ' ', 'U', '\x80', '\xff'};
    for (size_t n : {1u, 3u, 4u, 5u, 63u, 64u, 65u, 150u}) {
        for (char c : bad) {
            for (size_t at : {(size_t)0, n / 2, n - 1}) {
                std::string s = random_acgt(rng, n);
                s[at] = c;
                int ok = 1;
                pack(s, &ok);
                CAPTURE(n);
                CAPTURE((int)(unsigned char)c);
                CAPTURE(at);
                CHECK(ok == 0);
            }
        }
    }
    // Every byte value: exactly A, C, G and T pack.
    for (int c = 0; c < 256; ++c) {
        const std::string s(9, (char)c);
        int ok = 0;
        pack(s, &ok);
        CHECK(ok == (c == 'A' || c == 'C' || c == 'G' || c == 'T'));
    }
    // The same sweep inside the 16-wide SSSE3 / NEON block, whose code comes
    // from the low nibble alone (bytes such as 'Q', 0xC1 or 0x01 share a
    // base's): 40 of one byte (two blocks and a scalar tail), and the byte in
    // each lane of both blocks amid valid bases, so the vector validity check,
    // not only the scalar table, sees every byte value in every lane.
    for (int c = 0; c < 256; ++c) {
        const bool valid = c == 'A' || c == 'C' || c == 'G' || c == 'T';
        CAPTURE(c);
        int ok = 0;
        pack(std::string(40, (char)c), &ok);
        CHECK(ok == valid);
        for (size_t lane = 0; lane < 32; ++lane) {
            std::string s = random_acgt(rng, 40);
            s[lane] = (char)c;
            int ok2 = 0;
            const auto p = pack(s, &ok2);
            CAPTURE(lane);
            CHECK(ok2 == valid);
            if (valid) CHECK(unpack(p, s.size()) == s);
        }
    }
}

TEST_CASE("read_pack: the --meth projection on packed bases equals the ASCII projection" * doctest::test_suite("unit/read_pack")) {
    std::mt19937 rng(31);
    for (size_t n = 1; n <= 130; ++n) {
        const std::string s = random_acgt(rng, n);
        for (int r2 = 0; r2 < 2; ++r2) {
            const char from = r2 ? 'G' : 'C', to = r2 ? 'A' : 'T';
            std::string want = s;
            for (auto &c : want)
                if (c == from) c = to;
            int ok = 0;
            auto p = pack(s, &ok);
            REQUIRE(ok == 1);
            read_pack_replace(p.data(), n, r2 ? 2u : 1u, r2 ? 0u : 3u);
            CAPTURE(n);
            CHECK(unpack(p, n) == want);
            int ok2 = 0;
            CHECK(p == pack(want, &ok2));  // still a valid, zero-padded pack
        }
    }
}

TEST_CASE("read_arena: a refused pack is given back" * doctest::test_suite("unit/read_pack")) {
    read_arena_t *a = read_arena_create();
    char *x = read_arena_dup(a, "NAME", 4);
    void *p = read_arena_alloc(a, 38);
    read_arena_unalloc_last(a, p, 38);
    char *y = read_arena_dup(a, "ACGN", 4);
    CHECK(y == x + 5);  // carved where the given-back bytes started
    CHECK(std::string(x) == "NAME");
    read_arena_destroy(a);
}

TEST_CASE("read_arena: a refused pack that grew a new block is given back there" * doctest::test_suite("unit/read_pack")) {
    // The reader's sequence for a 40-base read with an N when the head block
    // has 3 bytes left: the 10-byte pack grows a fresh block, is given back
    // (that block is then empty), and the ASCII copy lands at its start.
    read_arena_t *a = read_arena_create();
    char *x = (char *)read_arena_alloc(a, READ_ARENA_BLOCK_SIZE - 3);
    memset(x, 'x', READ_ARENA_BLOCK_SIZE - 3);
    std::string read(40, 'A');
    read[17] = 'N';
    void *p = read_arena_alloc(a, read_pack_bytes(read.size()));
    CHECK((char *)p != x + (READ_ARENA_BLOCK_SIZE - 3));  // not carved from the full block
    CHECK(a->head->used == read_pack_bytes(read.size()));
    std::vector<uint8_t> scratch(read_pack_bytes(read.size()));
    CHECK(read_pack_acgt(read.data(), read.size(), scratch.data()) == 0);
    read_arena_unalloc_last(a, p, read_pack_bytes(read.size()));
    CHECK(a->head->used == 0);
    char *y = read_arena_dup(a, read.data(), read.size());
    CHECK(y == (char *)p);
    CHECK(std::string(y) == read);
    CHECK(y[read.size()] == '\0');
    // The full block is untouched.
    CHECK(std::string(x, READ_ARENA_BLOCK_SIZE - 3) == std::string(READ_ARENA_BLOCK_SIZE - 3, 'x'));
    // A refused pack whose ASCII copy does not fit the block the pack grew
    // either: the copy grows another block, and the bytes are the same.
    std::string big(READ_ARENA_BLOCK_SIZE + 4096, 'C');
    big[big.size() / 2] = 'N';
    (void)read_arena_alloc(a, READ_ARENA_BLOCK_SIZE - (a->head->used + 5));  // leave 5 bytes
    void *q = read_arena_alloc(a, read_pack_bytes(big.size()));
    read_arena_unalloc_last(a, q, read_pack_bytes(big.size()));
    char *z = read_arena_dup(a, big.data(), big.size());
    CHECK(std::memcmp(z, big.data(), big.size()) == 0);
    CHECK(z[big.size()] == '\0');
    CHECK(std::string(y) == read);
    read_arena_destroy(a);
}

namespace {

struct Read {
    std::string name, seq, qual;
    int packed;
};

std::vector<Read> read_all(const std::string &f1, const std::string &f2, int pack_seq) {
    const char *err = NULL;
    fast_reader_t *r1 = fast_reader_dopen(open(f1.c_str(), O_RDONLY), &err);
    REQUIRE(r1 != NULL);
    fast_reader_t *r2 = fast_reader_dopen(open(f2.c_str(), O_RDONLY), &err);
    REQUIRE(r2 != NULL);
    void *k1 = fast_kseq_init(r1), *k2 = fast_kseq_init(r2);
    std::vector<Read> out;
    for (;;) {
        int n = 0;
        int64_t size = 0;
        read_arena_t *arena = NULL;
        bseq1_t *seqs = bseq_read_fast_ex(1 << 20, &n, k1, k2, &size, &arena, 0, pack_seq, 0);
        if (n == 0) break;
        for (int i = 0; i < n; ++i) {
            const bseq1_t &s = seqs[i];
            Read r{s.name, "", s.qual ? std::string(s.qual, (size_t)s.l_seq) : "", s.seq_packed};
            if (s.seq_packed == BSEQ_SEQ_PACKED) {
                std::string a((size_t)s.l_seq + 1, '#');
                read_unpack_acgt((const uint8_t *)s.seq, (size_t)s.l_seq, &a[0]);
                r.seq = a.substr(0, (size_t)s.l_seq);
            } else {
                CHECK(s.seq[s.l_seq] == '\0');
                r.seq.assign(s.seq, (size_t)s.l_seq);
            }
            out.push_back(r);
            free(s.comment);
        }
        free(seqs);
        read_arena_destroy(arena);
    }
    fast_kseq_destroy(k1);
    fast_kseq_destroy(k2);
    fast_reader_close(r1);
    fast_reader_close(r2);
    return out;
}

} // namespace

TEST_CASE("bseq_read_fast_ex: packing returns the same bases; only all-ACGT reads pack" * doctest::test_suite("unit/read_pack")) {
    std::mt19937 rng(41);
    std::string fq[2];
    int total = 0;
    for (int i = 0; i < 400; ++i) {
        for (int m = 0; m < 2; ++m) {
            std::string s = random_acgt(rng, 1 + rng() % 160);
            switch (i % 7) {
                case 0: s[rng() % s.size()] = 'N'; break;              // one N
                case 1: for (auto &c : s) if (rng() % 3 == 0) c = 'N'; break;  // N-rich
                case 2: s[s.size() - 1] = 'a'; break;                  // lowercase
                case 3: s[0] = 'R'; break;                             // IUPAC
                case 4: s.assign(s.size(), 'N'); break;                // all N
                default: break;                                        // ACGT only
            }
            ++total;
            fq[m] += "@r" + std::to_string(i) + "/" + std::to_string(m + 1) + "\n" + s + "\n+\n" +
                     std::string(s.size(), 'I') + "\n";
        }
    }
    bwa_tests::TempDir dir;
    dir.write("r1.fq", fq[0]);
    dir.write("r2.fq", fq[1]);
    const auto off = read_all(dir.file("r1.fq"), dir.file("r2.fq"), 0);
    const auto on = read_all(dir.file("r1.fq"), dir.file("r2.fq"), 1);
    REQUIRE(off.size() == (size_t)total);
    REQUIRE(on.size() == off.size());
    int packed = 0;
    for (size_t i = 0; i < on.size(); ++i) {
        CAPTURE(i);
        CHECK(off[i].packed == BSEQ_SEQ_ASCII);
        CHECK(on[i].name == off[i].name);
        CHECK(on[i].seq == off[i].seq);
        CHECK(on[i].qual == off[i].qual);
        const bool acgt = off[i].seq.find_first_not_of("ACGT") == std::string::npos;
        CHECK((on[i].packed == BSEQ_SEQ_PACKED) == acgt);
        packed += on[i].packed == BSEQ_SEQ_PACKED;
    }
    CHECK(packed > 0);
    CHECK(packed < total);
}

TEST_CASE("bseq_read_fast_ex: packing across arena blocks returns the same bases" * doctest::test_suite("unit/read_pack")) {
    // Every packing case above fits in one 1 MiB arena block. Here a batch
    // spans several blocks: about 1.5 Mbases of 150-base reads, a third with
    // an N, plus reads longer than a block (one all-ACGT, one with an N), so
    // a pack or its refused fallback grows a new block mid-batch.
    std::mt19937 rng(67);
    std::string fq[2];
    int total = 0;
    auto add = [&](int i, int m, std::string s) {
        ++total;
        fq[m] += "@b" + std::to_string(i) + "/" + std::to_string(m + 1) + "\n" + s + "\n+\n" +
                 std::string(s.size(), 'I') + "\n";
    };
    for (int i = 0; i < 5000; ++i) {
        for (int m = 0; m < 2; ++m) {
            std::string s = random_acgt(rng, 150);
            if (rng() % 3 == 0) s[rng() % s.size()] = 'N';
            if (i == 2500) {
                s = random_acgt(rng, READ_ARENA_BLOCK_SIZE + 1000);
                if (m == 1) s[s.size() / 3] = 'N';
            }
            add(i, m, s);
        }
    }
    bwa_tests::TempDir dir;
    dir.write("r1.fq", fq[0]);
    dir.write("r2.fq", fq[1]);
    const auto off = read_all(dir.file("r1.fq"), dir.file("r2.fq"), 0);
    const auto on = read_all(dir.file("r1.fq"), dir.file("r2.fq"), 1);
    REQUIRE(off.size() == (size_t)total);
    REQUIRE(on.size() == off.size());
    int packed = 0, ascii = 0;
    for (size_t i = 0; i < on.size(); ++i) {
        CAPTURE(i);
        CHECK(on[i].name == off[i].name);
        CHECK(on[i].seq == off[i].seq);
        CHECK(on[i].qual == off[i].qual);
        const bool acgt = off[i].seq.find_first_not_of("ACGT") == std::string::npos;
        CHECK((on[i].packed == BSEQ_SEQ_PACKED) == acgt);
        packed += acgt;
        ascii += !acgt;
    }
    CHECK(packed > 0);
    CHECK(ascii > 0);
}

TEST_CASE("read_memo pre-pass: packed reads group exactly as their ASCII does" * doctest::test_suite("unit/read_pack")) {
    std::mt19937 rng(53);
    // Pairs drawn from a small pool so many repeat; some carry N or lowercase,
    // and some differ from a pool read only by an N or by case.
    std::vector<std::string> pool;
    for (int i = 0; i < 12; ++i) pool.push_back(random_acgt(rng, 100 + i % 3));
    std::vector<std::string> bases;
    for (int p = 0; p < 600; ++p) {
        for (int m = 0; m < 2; ++m) {
            std::string s = pool[rng() % pool.size()];
            const unsigned k = rng() % 10;
            if (k == 0) s[50] = 'N';
            else if (k == 1) s[50] = (char)(s[50] | 0x20);
            else if (k == 2) s[99] = 'N';
            bases.push_back(s);
        }
    }
    const int n = (int)bases.size();
    std::vector<bseq1_t> ascii(n), packed(n);
    std::vector<std::vector<uint8_t> > store(n);
    for (int i = 0; i < n; ++i) {
        memset(&ascii[i], 0, sizeof(bseq1_t));
        ascii[i].seq = &bases[i][0];
        ascii[i].l_seq = (int)bases[i].size();
        packed[i] = ascii[i];
        store[i].resize(read_pack_bytes(bases[i].size()));
        if (read_pack_acgt(bases[i].data(), bases[i].size(), store[i].data())) {
            packed[i].seq = (char *)store[i].data();
            packed[i].seq_packed = BSEQ_SEQ_PACKED;
        }
    }
    read_memo_state sa{0, nullptr, nullptr, 0}, sp{0, nullptr, nullptr, 0};
    // Clear auto's pre-pass skip so neither pass inherits an earlier case's.
    read_memo_reset_for_testing();
    const read_memo_result ra = read_memo_prepass(nullptr, ascii.data(), n, &sa);
    read_memo_reset_for_testing();
    const read_memo_result rp = read_memo_prepass(nullptr, packed.data(), n, &sp);
    CHECK(ra.dup_pairs == rp.dup_pairs);
    CHECK(ra.dup_pairs > 0);
    for (int i = 0; i < n / 2; ++i) {
        CAPTURE(i);
        CHECK(sa.role[i] == sp.role[i]);
        CHECK(sa.rep_pair[i] == sp.rep_pair[i]);
    }
    read_memo_state_free(&sa);
    read_memo_state_free(&sp);
}
