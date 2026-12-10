// test/unit/test_mem_seed_oracle.cpp
//
// The FM index and the three seeding rounds of `bwa-mem3 mem`, checked against
// a brute-force suffix array of the text the index searches. The oracle is
// written from the model in the bwa papers and the comments of
// src/FMI_search.h, not from the code under test:
//
//   - The indexed text is the forward strand of every contig as the index
//     stores it (the 2-bit .pac, an N replaced by some base), followed by its
//     reverse complement, with a sentinel `$` that sorts before every base. Row
//     r of the BWT is the r-th suffix of that text in sorted order, so row 0 is
//     the suffix `$`. count[b] (after the loader's +1) is the row where the
//     suffixes starting with base b begin, and the SA interval (k, s) of a
//     string is the run of rows whose suffixes start with it.
//   - Round 1 (getSMEMsAllPosOneThread, min_intv 1) emits every maximal exact
//     match of length >= k: an interval [m, n] of the read that occurs in the
//     text and can be extended neither left nor right without losing every
//     occurrence. With a threshold t in place of 1 (round 2's min_intv = s + 1,
//     getSMEMsOnePosOneThread_lockstep), a call at position x emits the
//     intervals through x that are maximal under "occurs at least t times".
//     The brute force finds, for every start i, the last end R(i) that still
//     occurs t times; [i, R(i)] is maximal when R(i - 1) < R(i). The forward
//     phase records the interval it extends before testing the extension
//     against t, starting with the lone base at x, so with a minimum length of
//     1 a base occurring fewer than t times can be emitted, which the
//     maximal-interval model does not describe; the model holds at minimum
//     length 1 whenever the lone base at x occurs at least t times. The
//     round-2 case therefore uses a minimum length of at least 2 for its
//     oracle comparisons, and at minimum length 1 checks each emitted SMEM
//     only against the brute force's interval for its span, and every
//     lockstep width against width 1. The mem_collect_smem case's -k 1 rows
//     compare the complete emitted set against the oracle: oracle_collect
//     REQUIREs that each re-seed base occurs at least s + 1 times there.
//   - Round 3 (bwtSeedStrategyAllPosOneThread and its lockstep twin) walks x
//     from 0: it extends [x, j] to the right until fewer than max_intv
//     occurrences remain and the length is at least the floor, emits the
//     interval when it still occurs, and restarts after it (also when it no
//     longer occurs: the walk then goes on to the length floor, emits nothing
//     and restarts there); an N restarts the walk past it, and running off the
//     read ends it.
//   - mem_collect_smem runs the three rounds (round 2 inside each round-1 SMEM
//     at least split_len long and occurring at most -s times, at its middle
//     position), sorts the result by read and then by (m, n), and with
//     --smem-dedup drops adjacent duplicates. split_len is k * r rounded to
//     the nearest integer with a half rounded down (bwa's -r); each case below
//     states its value, worked out by hand.
//
// Every SMEM is compared on (rid, m, n, k, s). The reverse-complement interval
// start `l` is excluded: the backward phase leaves it stale by design
// (backwardExt_konly in FMI_search.h) and nothing downstream reads it. The
// order in which a seeding round writes its SMEMs is not asserted, only the
// set: mem_collect_smem sorts them by (rid, m, n) before anyone reads them,
// and two SMEMs equal on (rid, m, n) are equal on (k, s). mem_collect_smem's
// own output is compared in order.
//
// The lockstep drivers interleave reads in slots, so every round is run at a
// spread of lockstep widths up to the compile-time maximum (the scalar-vs-
// lockstep parity tests cover chosen widths without a ground truth). The loaded
// index is checked row by row at every SA stride `index -u` accepts (1 to 64
// rows), and the SA-sample resolver at stride 64 with --ks-dedup off and on and
// both sentinel arms. The reference is a small random text with planted exact, diverged, reverse-
// complement and tandem repeats, an N run and three contigs; the reads are
// slices of it with substitutions, indels, N bases, chimeras and random
// sequence, of lengths 0 to 150, and two identical reads side by side (so
// --smem-dedup meets equal SMEMs of different reads).

#include "doctest/doctest.h"
#include "run_in_child.h"
#include "scoped_env.h"
#include "stderr_capture.h"
#include "temp_dir.h"
#include "temp_index.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <sys/wait.h>
#include <vector>

#include "FMI_search.h"
#include "bntseq.h"
#include "bwamem.h"
#include "lockstep_width.h"

namespace {

using bwa_tests::Contig;

// ---------------------------------------------------------------------------
// The reference and the reads.

char next_base(char c) { return c == 'A' ? 'C' : c == 'C' ? 'G' : c == 'G' ? 'T' : 'A'; }

std::string random_bases(std::mt19937 &rng, size_t n) {
    std::string s(n, 'A');
    for (size_t i = 0; i < n; ++i) s[i] = "ACGT"[rng() % 4];
    return s;
}

// 0-based, half-open coordinates:
//   ctgA 900 bp: X = [100, 220) copied exactly to [600, 720); (AC)x15 at [300, 330).
//   ctgB 700 bp: reverse complement of X at [50, 170); Y = ctgA[400, 500) at
//                [250, 350) with every 12th base changed (11-bp exact windows);
//                12 N at [400, 412); 25 A at [500, 525); Z = ctgA[800, 830) at
//                [560, 590), [600, 630), [640, 670), and its reverse
//                complement at [680, 710).
//   ctgC  60 bp: random, so a read can span the ctgB/ctgC junction.
// So in the indexed text (both strands together) X occurs three times, Z five
// times, and Y once exactly plus once diverged.
std::vector<Contig> oracle_reference() {
    std::mt19937 rng(20261024u);
    std::string a = random_bases(rng, 900), b = random_bases(rng, 700), c = random_bases(rng, 60);
    const std::string X = a.substr(100, 120);
    a.replace(600, X.size(), X);
    for (int i = 0; i < 15; ++i) a.replace((size_t)(300 + 2 * i), 2, "AC");
    b.replace(50, X.size(), bwa_tests::revcomp(X));
    std::string Y = a.substr(400, 100);
    for (size_t i = 11; i < Y.size(); i += 12) Y[i] = next_base(Y[i]);
    b.replace(250, Y.size(), Y);
    b.replace(400, 12, std::string(12, 'N'));
    b.replace(500, 25, std::string(25, 'A'));
    const std::string Z = a.substr(800, 30);
    b.replace(560, 30, Z);
    b.replace(600, 30, Z);
    b.replace(640, 30, Z);
    b.replace(680, 30, bwa_tests::revcomp(Z));
    return {{"ctgA", a}, {"ctgB", b}, {"ctgC", c}};
}

// Reads as text (A C G T N). F is the contigs concatenated, so a slice of it
// can span a contig junction, as a seed in the indexed text can.
std::vector<std::string> oracle_reads(const std::vector<Contig> &ref) {
    std::mt19937 rng(7u);
    std::string F;
    for (const Contig &c : ref) F += c.seq;
    const size_t nF = F.size();
    auto slice = [&](size_t len) { return F.substr(rng() % (nF - len + 1), len); };
    auto mutate = [&](std::string s, int n_sub) -> std::string {
        for (int i = 0; i < n_sub; ++i) {
            const size_t p = rng() % s.size();
            s[p] = next_base(s[p] == 'N' ? 'A' : s[p]);
        }
        return s;
    };
    std::vector<std::string> reads;
    reads.push_back(F.substr(0, 40));               // the first bases of the text (SA value 0)
    reads.push_back(F.substr(nF - 30));             // the last forward bases
    reads.push_back("");                            // an empty read
    for (int i = 0; i < 20; ++i) reads.push_back(slice(30 + rng() % 121));
    for (int i = 0; i < 15; ++i) reads.push_back(bwa_tests::revcomp(slice(30 + rng() % 121)));
    for (int i = 0; i < 20; ++i) {
        // One draw per statement: argument evaluation order is unspecified.
        const std::string s = slice(40 + rng() % 111);
        reads.push_back(mutate(s, 1 + (int)(rng() % 4)));
    }
    for (int i = 0; i < 10; ++i) {                  // an insertion or a deletion of 1-3 bases
        std::string s = slice(60 + rng() % 91);
        const size_t p = 10 + rng() % (s.size() - 20), k = 1 + rng() % 3;
        if (i % 2 == 0) s.erase(p, k);
        else s.insert(p, random_bases(rng, k));
        reads.push_back(i % 4 == 1 ? bwa_tests::revcomp(s) : s);
    }
    for (int i = 0; i < 8; ++i) {                   // chimeras of ctgA and ctgB
        const std::string left = ref[0].seq.substr(rng() % 800, 50);
        reads.push_back(left + ref[1].seq.substr(rng() % 600, 50));
    }
    for (int i = 0; i < 10; ++i) {                  // N bases inside, first or last
        std::string s = slice(30 + rng() % 91);
        const int n = 1 + (int)(rng() % 3);
        for (int j = 0; j < n; ++j) s[rng() % s.size()] = 'N';
        if (i == 0) s[0] = 'N';
        if (i == 1) s[s.size() - 1] = 'N';
        reads.push_back(s);
    }
    reads.push_back(std::string(20, 'N'));
    for (int i = 0; i < 6; ++i) reads.push_back(random_bases(rng, 30 + rng() % 91));
    const int short_lens[] = {1, 2, 3, 5, 8, 13, 18, 19, 20, 24};
    for (int len : short_lens) reads.push_back(slice((size_t)len));
    const std::string &A = ref[0].seq, &B = ref[1].seq;
    reads.push_back(A.substr(120, 80));             // inside X
    reads.push_back(A.substr(80, 60));              // across X's left edge
    reads.push_back(A.substr(690, 60));             // across X's second copy's right edge
    reads.push_back(B.substr(40, 140));             // the reverse-complement copy of X, with flanks
    reads.push_back(A.substr(400, 100));            // Y, which has a diverged copy
    reads.push_back(A.substr(430, 50));
    reads.push_back(A.substr(790, 50));             // Z with flanks
    reads.push_back(B.substr(555, 120));            // three copies of Z
    reads.push_back(A.substr(295, 40));             // the (AC)x15 repeat
    reads.push_back(B.substr(495, 35));             // the poly-A run
    reads.push_back(B.substr(390, 40));             // across the N run
    reads.push_back(B.substr(650, 50) + ref[2].seq.substr(0, 40));  // across the ctgB/ctgC junction
    reads.push_back(mutate(A.substr(120, 90), 2));
    reads.push_back(mutate(B.substr(560, 110), 3));
    // Two identical unique 20-mers: each has one SMEM (offsets 0-19, found by
    // rounds 1 and 3), so after sorting, the first read's last SMEM and the
    // second read's first SMEM are equal in everything but the read.
    reads.push_back(A.substr(30, 20));
    reads.push_back(A.substr(30, 20));
    return reads;
}

// ---------------------------------------------------------------------------
// The brute-force suffix array.

struct SuffixLess {
    const std::vector<uint8_t> *t;
    int64_t n;
    bool operator()(int64_t a, int64_t b) const {
        if (a == b) return false;
        for (;;) {
            const int ca = a < n ? (*t)[(size_t)a] : -1, cb = b < n ? (*t)[(size_t)b] : -1;
            if (ca != cb) return ca < cb;
            ++a, ++b;
        }
    }
};

struct Brute {
    std::vector<uint8_t> fwd;   // forward strand, 2-bit codes, as the .pac holds it
    std::vector<uint8_t> t;     // fwd followed by its reverse complement; `$` follows
    int64_t n = 0;              // t.size()
    std::vector<int64_t> sa;    // n + 1 rows, row 0 = the suffix `$` (position n)
    std::vector<int64_t> rank;  // rank[p] = row of the suffix at position p, p in [0, n]

    // Character d of row's suffix: 0-3, or -1 for `$`.
    int at(int64_t row, int64_t d) const {
        const int64_t p = sa[(size_t)row] + d;
        return p < n ? t[(size_t)p] : -1;
    }

    // [lo, hi) holds the rows whose suffixes start with some string of length
    // d; narrow it to those whose next character is c.
    void narrow(int64_t &lo, int64_t &hi, int64_t d, int c) const {
        int64_t a = lo, b = hi;
        while (a < b) {
            const int64_t m = a + (b - a) / 2;
            if (at(m, d) < c) a = m + 1; else b = m;
        }
        int64_t a2 = a, b2 = hi;
        while (a2 < b2) {
            const int64_t m = a2 + (b2 - a2) / 2;
            if (at(m, d) <= c) a2 = m + 1; else b2 = m;
        }
        lo = a;
        hi = a2;
    }

    // SA interval (k = first row, s = row count) of q[0, len).
    void interval(const uint8_t *q, int len, int64_t &k, int64_t &s) const {
        int64_t lo = 0, hi = n + 1;
        for (int d = 0; d < len && lo < hi; ++d) narrow(lo, hi, d, q[d]);
        k = lo;
        s = hi - lo;
    }
};

Brute brute_of(const uint8_t *pac, int64_t l_pac) {
    Brute b;
    b.fwd.resize((size_t)l_pac);
    for (int64_t i = 0; i < l_pac; ++i) b.fwd[(size_t)i] = (uint8_t)_get_pac(pac, i);
    b.t = b.fwd;
    for (int64_t i = l_pac - 1; i >= 0; --i) b.t.push_back((uint8_t)(3 - b.fwd[(size_t)i]));
    b.n = (int64_t)b.t.size();
    b.sa.resize((size_t)b.n + 1);
    for (int64_t i = 0; i <= b.n; ++i) b.sa[(size_t)i] = i;
    SuffixLess less = {&b.t, b.n};
    std::sort(b.sa.begin(), b.sa.end(), less);
    b.rank.resize((size_t)b.n + 1);
    for (int64_t r = 0; r <= b.n; ++r) b.rank[(size_t)b.sa[(size_t)r]] = r;
    return b;
}

// ---------------------------------------------------------------------------
// Fixtures shared by the cases: the reference, one index per SA stride, the
// brute force, and the reads (built once; the index build is the costly part).
// Each index's files are deleted as soon as it is loaded (drop_files), so the
// case that builds it leaves no scratch files behind; the loaded index stays.

struct Fixture {
    std::vector<Contig> ref;
    std::unique_ptr<bwa_tests::TempIndex> ix[7];   // sa_compx 0..6 (SA stride 1..64)
    Brute bf;
    std::vector<std::vector<uint8_t>> reads;       // 0-4 codes
    // maximal_intervals(reads[rid], t), computed once per (rid, t).
    std::map<std::pair<size_t, int64_t>, std::vector<std::pair<int, int>>> maximal;
};

Fixture &fixture() {
    static std::unique_ptr<Fixture> f;
    if (!f) {
        f.reset(new Fixture);
        f->ref = oracle_reference();
        f->ix[3].reset(new bwa_tests::TempIndex(f->ref, 3));
        f->ix[3]->drop_files();
        f->bf = brute_of(f->ix[3]->pac(), f->ix[3]->bns()->l_pac);
        for (const std::string &r : oracle_reads(f->ref)) f->reads.push_back(bwa_tests::nt4(r));
    }
    return *f;
}

FMI_search *index_at(int sa_compx) {
    Fixture &f = fixture();
    if (!f.ix[sa_compx]) {
        f.ix[sa_compx].reset(new bwa_tests::TempIndex(f.ref, sa_compx));
        f.ix[sa_compx]->drop_files();
    }
    return f.ix[sa_compx]->fmi();
}

// ---------------------------------------------------------------------------
// SMEMs and the three oracles.

struct Smem {
    uint32_t rid, m, n;
    int64_t k, s;
    bool operator<(const Smem &o) const {
        if (rid != o.rid) return rid < o.rid;
        if (m != o.m) return m < o.m;
        if (n != o.n) return n < o.n;
        if (k != o.k) return k < o.k;
        return s < o.s;
    }
    bool operator==(const Smem &o) const {
        return rid == o.rid && m == o.m && n == o.n && k == o.k && s == o.s;
    }
};

std::string show(const std::vector<Smem> &v) {
    std::ostringstream os;
    for (const Smem &x : v) os << "(" << x.rid << "," << x.m << "," << x.n << "," << x.k << "," << x.s << ") ";
    return os.str();
}

// "" when equal, else the first differing position (or the length mismatch).
std::string first_diff(const std::vector<Smem> &got, const std::vector<Smem> &want) {
    if (got == want) return "";
    size_t i = 0;
    while (i < got.size() && i < want.size() && got[i] == want[i]) ++i;
    std::ostringstream os;
    os << "sizes " << got.size() << " vs " << want.size() << "; first difference at " << i << ": got "
       << (i < got.size() ? show(std::vector<Smem>(1, got[i])) : "nothing") << " want "
       << (i < want.size() ? show(std::vector<Smem>(1, want[i])) : "nothing");
    return os.str();
}

std::vector<Smem> observable(const SMEM *a, int64_t n, bool sort_them) {
    std::vector<Smem> v;
    for (int64_t i = 0; i < n; ++i) v.push_back({smem_rid(&a[i]), a[i].m, a[i].n, smem_k(&a[i]), a[i].s});
    if (sort_them) std::sort(v.begin(), v.end());
    return v;
}

Smem make_smem(const Brute &bf, uint32_t rid, const std::vector<uint8_t> &q, int m, int e) {
    Smem x = {rid, (uint32_t)m, (uint32_t)e, 0, 0};
    bf.interval(q.data() + m, e - m + 1, x.k, x.s);
    return x;
}

// For each start i, the last end R[i] such that q[i..R[i]] occurs at least t
// times (i - 1 when even q[i] does not); then the maximal intervals.
std::vector<std::pair<int, int>> maximal_intervals(const Brute &bf, const std::vector<uint8_t> &q, int64_t t) {
    const int len = (int)q.size();
    std::vector<int> R((size_t)len);
    for (int i = 0; i < len; ++i) {
        int e = i - 1;
        int64_t lo = 0, hi = bf.n + 1;
        for (int j = i; j < len && q[(size_t)j] < 4; ++j) {
            bf.narrow(lo, hi, j - i, q[(size_t)j]);
            if (hi - lo < t) break;
            e = j;
        }
        R[(size_t)i] = e;
    }
    std::vector<std::pair<int, int>> out;
    for (int i = 0; i < len; ++i)
        if (R[(size_t)i] >= i && (i == 0 || R[(size_t)i - 1] < R[(size_t)i])) out.push_back({i, R[(size_t)i]});
    return out;
}

const std::vector<std::pair<int, int>> &maximal_of(Fixture &f, size_t rid, int64_t t) {
    const std::pair<size_t, int64_t> key(rid, t);
    std::map<std::pair<size_t, int64_t>, std::vector<std::pair<int, int>>>::iterator it = f.maximal.find(key);
    if (it == f.maximal.end()) it = f.maximal.insert(std::make_pair(key, maximal_intervals(f.bf, f.reads[rid], t))).first;
    return it->second;
}

// Round 1 for read q (number rid), given its maximal intervals at t = 1: every
// maximal exact match of length >= min_len.
std::vector<Smem> round1_of(const Brute &bf, uint32_t rid, const std::vector<uint8_t> &q,
                            const std::vector<std::pair<int, int>> &maximal1, int min_len) {
    std::vector<Smem> out;
    for (const std::pair<int, int> &iv : maximal1)
        if (iv.second - iv.first + 1 >= min_len) out.push_back(make_smem(bf, rid, q, iv.first, iv.second));
    return out;
}

// Round 2 on read q (number rid) at position x, given its maximal intervals at the
// threshold t: the ones through x.
std::vector<Smem> round2_of(const Brute &bf, uint32_t rid, const std::vector<uint8_t> &q,
                            const std::vector<std::pair<int, int>> &maximal_t, int x, int min_len) {
    std::vector<Smem> out;
    for (const std::pair<int, int> &iv : maximal_t)
        if (iv.first <= x && x <= iv.second && iv.second - iv.first + 1 >= min_len)
            out.push_back(make_smem(bf, rid, q, iv.first, iv.second));
    return out;
}

// Round 1 for the fixture's read rid.
std::vector<Smem> oracle_round1(Fixture &f, size_t rid, int min_len) {
    return round1_of(f.bf, (uint32_t)rid, f.reads[rid], maximal_of(f, rid, 1), min_len);
}

// Round 2 on the fixture's read rid at position x with threshold t.
std::vector<Smem> oracle_round2(Fixture &f, size_t rid, int x, int64_t t, int min_len) {
    return round2_of(f.bf, (uint32_t)rid, f.reads[rid], maximal_of(f, rid, t), x, min_len);
}

// Round 3 for one read: the forward walk described in the header.
std::vector<Smem> oracle_round3(const Brute &bf, uint32_t rid, const std::vector<uint8_t> &q, int64_t max_intv,
                                int min_len) {
    std::vector<Smem> out;
    const int len = (int)q.size();
    int x = 0;
    while (x < len) {
        if (q[(size_t)x] > 3) { ++x; continue; }
        int64_t lo = 0, hi = bf.n + 1;
        bf.narrow(lo, hi, 0, q[(size_t)x]);
        int next = len;
        for (int j = x + 1; j < len; ++j) {
            if (q[(size_t)j] > 3) { next = j + 1; break; }
            if (lo < hi) bf.narrow(lo, hi, j - x, q[(size_t)j]);
            if (hi - lo < max_intv && j - x + 1 >= min_len) {
                if (hi > lo) out.push_back({rid, (uint32_t)x, (uint32_t)j, lo, hi - lo});
                next = j + 1;
                break;
            }
        }
        x = next;
    }
    return out;
}

// ---------------------------------------------------------------------------
// Running the code under test.

// A batch of reads in the layout the seeding functions take: the 0-4 codes
// concatenated (enc_qdb), each read's offset into it, and bseq1_t records whose
// `seq` holds the same codes (mem_collect_smem copies them from there).
struct Batch {
    std::vector<std::vector<char>> codes;
    std::vector<bseq1_t> seqs;
    std::vector<uint8_t> enc;
    std::vector<int32_t> cum;
    int32_t max_len = 0;

    explicit Batch(const std::vector<std::vector<uint8_t>> &reads) {
        codes.resize(reads.size());
        seqs.resize(reads.size());
        for (size_t i = 0; i < reads.size(); ++i) {
            codes[i].assign(reads[i].begin(), reads[i].end());
            codes[i].push_back(0);
            std::memset(&seqs[i], 0, sizeof(bseq1_t));
            seqs[i].l_seq = (int)reads[i].size();
            seqs[i].seq = codes[i].data();
            cum.push_back((int32_t)enc.size());
            enc.insert(enc.end(), reads[i].begin(), reads[i].end());
            max_len = std::max(max_len, (int32_t)reads[i].size());
        }
        enc.push_back(4);   // never read; keeps data() valid for an all-empty batch
    }
    int32_t size() const { return (int32_t)seqs.size(); }
};

// Restores the lockstep widths, the third-round switch and its walks'
// right-to-left start on scope exit.
struct LockstepGuard {
    int32_t smem_n = g_smem_lockstep_n, bwt_n = g_bwtseed_lockstep_n, bwt_on = g_bwtseed_lockstep,
            bwd = g_bwtseed_bwd_start;
    ~LockstepGuard() {
        g_smem_lockstep_n = smem_n;
        g_bwtseed_lockstep_n = bwt_n;
        g_bwtseed_lockstep = bwt_on;
        g_bwtseed_bwd_start = bwd;
    }
};

// Lockstep widths to run: every width 1..max when `every` (a lane-mixing fault
// can show at one width only), else a spread of small, odd, power-of-two and
// maximal ones.
std::vector<int32_t> widths(int32_t max_width) {
    std::vector<int32_t> w;
    const int32_t some[] = {1, 2, 3, 5, 8, 13, 16, 24, 31, 32, 33, 47, 63, 64};
    for (int32_t x : some)
        if (x <= max_width) w.push_back(x);
    return w;
}

std::vector<Smem> run_round1(FMI_search *fmi, Batch &b, int min_len) {
    const int32_t nr = b.size();
    std::vector<int32_t> min_intv((size_t)nr, 1), rid((size_t)nr);
    for (int32_t i = 0; i < nr; ++i) rid[(size_t)i] = i;
    // A read has at most one maximal exact match per start position, so
    // nr * max_len bounds the output; the REQUIRE below re-checks it.
    std::vector<SMEM> out((size_t)nr * (size_t)b.max_len + 1);
    int64_t n_out = 0;
    fmi->getSMEMsAllPosOneThread(b.enc.data(), min_intv.data(), rid.data(), nr, nr, b.seqs.data(), b.cum.data(),
                                 b.max_len, min_len, out.data(), &n_out);
    REQUIRE(n_out <= (int64_t)out.size());
    return observable(out.data(), n_out, true);
}

struct Probe {
    int32_t rid, x, t;
};

std::vector<Smem> run_round2(FMI_search *fmi, Batch &b, const std::vector<Probe> &probes, int min_len) {
    const int32_t np = (int32_t)probes.size();
    std::vector<int32_t> qpos, min_intv, rid;
    for (const Probe &p : probes) {
        qpos.push_back(p.x);
        min_intv.push_back(p.t);
        rid.push_back(p.rid);
    }
    std::vector<SMEM> out((size_t)np * (size_t)b.max_len + 1);
    int64_t n_out = 0;
    fmi->getSMEMsOnePosOneThread_lockstep(b.enc.data(), qpos.data(), min_intv.data(), rid.data(), np, np,
                                          b.seqs.data(), b.cum.data(), b.max_len, min_len, out.data(), &n_out);
    REQUIRE(n_out <= (int64_t)out.size());
    return observable(out.data(), n_out, true);
}

std::vector<Smem> run_round3(FMI_search *fmi, Batch &b, int32_t max_intv, int min_len, bool lockstep) {
    const int32_t nr = b.size();
    std::vector<int32_t> mi((size_t)nr, max_intv);
    std::vector<SMEM> out((size_t)nr * (size_t)b.max_len + 1);
    const int64_t n_out =
        lockstep ? fmi->bwtSeedStrategyAllPosOneThread_lockstep(b.enc.data(), mi.data(), nr, b.seqs.data(),
                                                                 b.cum.data(), min_len, out.data(), b.max_len)
                 : fmi->bwtSeedStrategyAllPosOneThread(b.enc.data(), mi.data(), nr, b.seqs.data(), b.cum.data(),
                                                       min_len, out.data());
    REQUIRE(n_out <= (int64_t)out.size());
    return observable(out.data(), n_out, true);
}

// A per-thread seeding cache as fastmap.cpp starts one (every buffer NULL, every
// capacity 0), freed on scope exit by the same mem_seed_scratch_free worker_free calls.
struct SeedCache {
    mem_cache *mmc;
    SeedCache() : mmc((mem_cache *)calloc(1, sizeof(mem_cache))) { REQUIRE(mmc != nullptr); }
    ~SeedCache() {
        mem_seed_scratch_free(mmc, 0);
        free(mmc);
    }
    SeedCache(const SeedCache &) = delete;
    SeedCache &operator=(const SeedCache &) = delete;
};

int64_t total_bases(const Batch &b) {
    int64_t n = 0;
    for (const bseq1_t &s : b.seqs) n += s.l_seq;
    return n;
}

// One block through the seeding stage as mem_kernel1_core runs it on thread 0:
// mem_seed_scratch_reserve sizes the cache for the block, then mem_collect_smem
// runs on the cache's buffers and capacity. Returns the SMEMs in output order.
std::vector<Smem> collect_block(mem_cache *mmc, FMI_search *fmi, Batch &b, const mem_opt_t *opt) {
    const int64_t tot_len = total_bases(b);
    REQUIRE(tot_len > 0);   // mem_kernel1_core returns before seeding an empty block
    mem_seed_scratch_reserve(mmc, 0, b.size(), tot_len);
    int64_t tot = 0;
    SMEM *res = mem_collect_smem(fmi, opt, b.seqs.data(), b.size(), mmc->matchArray[0], mmc->min_intv_ar[0],
                                 mmc->query_pos_ar[0], mmc->enc_qdb[0], mmc->rid[0], mmc->wsize_seed_ar[0], mmc,
                                 tot, 0);
    REQUIRE(res != nullptr);
    return observable(res, tot, false);
}

// mem_collect_smem on one block, on a fresh thread cache sized by the production
// mem_seed_scratch_reserve (exact sizes on a thread's first block, so an overrun is
// an overrun here too and an AddressSanitizer build reports it).
std::vector<Smem> run_collect(FMI_search *fmi, Batch &b, const mem_opt_t *opt) {
    SeedCache cache;
    return collect_block(cache.mmc, fmi, b, opt);
}

// The oracle for mem_collect_smem on reads[]: rounds 1-3 as the header
// describes, sorted by (rid, m, n) (ties are identical), adjacent duplicates
// removed under --smem-dedup. maximal(r, t) gives read r's maximal intervals at
// the threshold t (maximal_intervals, or the fixture's cache of it).
// n_round[] counts what each round contributed, so a case can show that the
// round it varies ran.
template <class Maximal>
std::vector<Smem> oracle_collect_reads(const Brute &bf, const std::vector<std::vector<uint8_t>> &reads,
                                       const mem_opt_t *opt, int split_len, size_t n_round[3], Maximal maximal) {
    std::vector<Smem> all;
    n_round[0] = n_round[1] = n_round[2] = 0;
    for (size_t r = 0; r < reads.size(); ++r) {
        const std::vector<uint8_t> &q = reads[r];
        const std::vector<Smem> r1 = round1_of(bf, (uint32_t)r, q, maximal(r, 1), opt->min_seed_len);
        all.insert(all.end(), r1.begin(), r1.end());
        n_round[0] += r1.size();
        for (const Smem &p : r1) {
            if ((int)(p.n + 1 - p.m) < split_len || p.s > opt->split_width) continue;
            const int x = (int)((p.m + p.n + 1) >> 1);
            // At a minimum length of 1 the maximal-interval model holds only
            // when the lone base at x occurs at least t = s + 1 times (see the
            // header). With -s at most a few dozen and every base frequent in
            // the fixture that always holds; check it, so a -k 1 case cannot
            // compare against a model that does not apply.
            if (opt->min_seed_len <= 1) REQUIRE(make_smem(bf, (uint32_t)r, q, x, x).s >= p.s + 1);
            const std::vector<Smem> r2 = round2_of(bf, (uint32_t)r, q, maximal(r, p.s + 1), x, opt->min_seed_len);
            all.insert(all.end(), r2.begin(), r2.end());
            n_round[1] += r2.size();
        }
        if (opt->max_mem_intv > 0) {
            const std::vector<Smem> r3 =
                oracle_round3(bf, (uint32_t)r, q, (int64_t)opt->max_mem_intv, opt->min_seed_len + 1);
            all.insert(all.end(), r3.begin(), r3.end());
            n_round[2] += r3.size();
        }
    }
    std::sort(all.begin(), all.end());
    if (opt->smem_dedup) all.erase(std::unique(all.begin(), all.end()), all.end());
    return all;
}

// The oracle over the fixture's reads, through its cache of maximal intervals.
std::vector<Smem> oracle_collect(Fixture &f, const mem_opt_t *opt, int split_len, size_t n_round[3]) {
    return oracle_collect_reads(f.bf, f.reads, opt, split_len, n_round,
                                [&f](size_t r, int64_t t) -> const std::vector<std::pair<int, int>> & {
                                    return maximal_of(f, r, t);
                                });
}

// The oracle over any reads (no cache), with the default split length.
std::vector<Smem> oracle_collect_any(const Brute &bf, const std::vector<std::vector<uint8_t>> &reads,
                                     const mem_opt_t *opt, size_t n_round[3]) {
    const int split_len = (int)(opt->min_seed_len * opt->split_factor + .499);
    return oracle_collect_reads(bf, reads, opt, split_len, n_round,
                                [&](size_t r, int64_t t) { return maximal_intervals(bf, reads[r], t); });
}

int64_t count_base(const Brute &bf, int c) {
    int64_t n = 0;
    for (uint8_t x : bf.t) n += (x == c);
    return n;
}

}  // namespace

// ---------------------------------------------------------------------------

TEST_CASE("mem seeding oracle: the planted repeats occur in the indexed text as often as the reference comment says"
          * doctest::test_suite("unit/mem_seed")) {
    // Guards the oracle's inputs: the cases below rely on these counts.
    Fixture &f = fixture();
    const std::string &A = f.ref[0].seq;
    int64_t k, n_occ;
    const std::vector<uint8_t> x = bwa_tests::nt4(A.substr(130, 25)), z = bwa_tests::nt4(A.substr(805, 20)),
                               y = bwa_tests::nt4(A.substr(400, 100)), w = bwa_tests::nt4(A.substr(412, 11));
    f.bf.interval(x.data(), (int)x.size(), k, n_occ);
    REQUIRE(n_occ == 3);
    f.bf.interval(z.data(), (int)z.size(), k, n_occ);
    REQUIRE(n_occ == 5);
    f.bf.interval(y.data(), (int)y.size(), k, n_occ);
    REQUIRE(n_occ == 1);
    f.bf.interval(w.data(), (int)w.size(), k, n_occ);   // an 11-bp window of Y, also in its diverged copy
    REQUIRE(n_occ == 2);
}

TEST_CASE("FMI_search load: count[] and the sentinel row and every SA row match a brute-force suffix array at SA strides 1-64"
          * doctest::test_suite("unit/mem_seed")) {
    Fixture &f = fixture();
    const Brute &bf = f.bf;
    for (int compx = 0; compx <= 6; ++compx) {
        CAPTURE(compx);
        FMI_search *fmi = index_at(compx);
        CHECK(fmi->reference_seq_len == bf.n + 1);
        // count[b] = 1 (the `$` row) + the number of bases of the text below b.
        const int64_t *count = fmi->count_data();
        int64_t below = 0;
        for (int b = 0; b < 4; ++b) {
            CAPTURE(b);
            CHECK(count[b] == 1 + below);
            below += count_base(bf, b);
        }
        CHECK(count[4] == 1 + bf.n);
        // The row whose BWT symbol is `$` is the row of the suffix at position 0.
        CHECK(fmi->sentinel_index == bf.rank[0]);
        // Every row 1..n resolved through the SA-sample pipeline (one interval
        // covering them all, max_occ = n so the stride is 1).
        SMEM all;
        std::memset(&all, 0, sizeof(all));
        all.k_rid = smem_k_rid(1, 0);
        all.s = bf.n;
        std::vector<int64_t> coord((size_t)bf.n);
        int64_t cnt = 0, id = 0;
        fmi->get_sa_entries_prefetch(&all, coord.data(), &cnt, 1, (int32_t)bf.n, 0, id, 0);
        REQUIRE(cnt == bf.n);
        CHECK(id == bf.n);
        int64_t bad = 0;
        for (int64_t r = 1; r <= bf.n; ++r)
            if (coord[(size_t)r - 1] != bf.sa[(size_t)r]) {
                if (bad++ < 5) {
                    CAPTURE(r);
                    CHECK(coord[(size_t)r - 1] == bf.sa[(size_t)r]);
                }
            }
        CHECK(bad == 0);
    }
}

TEST_CASE("get_sa_entries_prefetch: coordinates follow the max_occ stride rule with --ks-dedup off and on and both sentinel arms"
          * doctest::test_suite("unit/mem_seed")) {
    Fixture &f = fixture();
    const Brute &bf = f.bf;

    // Intervals of strings that occur once (including near text position 0,
    // whose LF walks can reach the `$` row), a few times (the planted repeats)
    // and many times (single bases, dinucleotides, the AC repeat). Some are
    // repeated, adjacent and apart, so --ks-dedup has duplicates to collapse.
    std::vector<std::vector<uint8_t>> pats;
    for (int p = 0; p < 16; ++p) pats.push_back(std::vector<uint8_t>(bf.t.begin() + p, bf.t.begin() + p + 12));
    for (int b = 0; b < 4; ++b) pats.push_back(std::vector<uint8_t>(1, (uint8_t)b));
    pats.push_back({0, 1});
    pats.push_back({2, 3, 3});
    pats.push_back(bwa_tests::nt4(f.ref[0].seq.substr(130, 25)));   // X: 3 occurrences in the text
    pats.push_back(bwa_tests::nt4(f.ref[0].seq.substr(805, 20)));   // Z: 5 occurrences
    pats.push_back(bwa_tests::nt4(f.ref[0].seq.substr(300, 12)));   // inside (AC)x15
    pats.push_back(bwa_tests::nt4(f.ref[1].seq.substr(500, 10)));   // inside the poly-A run
    for (int p = 0; p < 30; ++p) {
        const size_t pos = (size_t)(37 * p + 5) % (bf.t.size() - 30);
        pats.push_back(std::vector<uint8_t>(bf.t.begin() + (long)pos, bf.t.begin() + (long)pos + 9 + p % 13));
    }
    // Intervals that start at the same row with different sizes: a string and
    // its extension by the next base of its first row's suffix. (k, s), not k
    // alone, identifies an interval.
    const size_t n_base_pats = pats.size();
    int n_same_k = 0;
    for (size_t i = 0; i < n_base_pats; ++i) {
        std::vector<uint8_t> q = pats[i];
        int64_t k, s;
        bf.interval(q.data(), (int)q.size(), k, s);
        for (int ext = 0; ext < 6 && s > 1; ++ext) {
            const int c = bf.at(k, (int64_t)q.size());
            if (c < 0) break;
            q.push_back((uint8_t)c);
            int64_t k2, s2;
            bf.interval(q.data(), (int)q.size(), k2, s2);
            REQUIRE(k2 == k);
            if (s2 < s) {
                pats.push_back(q);
                ++n_same_k;
            }
            s = s2;
        }
    }
    REQUIRE(n_same_k > 0);
    std::vector<SMEM> smems;
    for (const std::vector<uint8_t> &q : pats) {
        SMEM s;
        std::memset(&s, 0, sizeof(s));
        int64_t k = 0;
        bf.interval(q.data(), (int)q.size(), k, s.s);
        s.k_rid = smem_k_rid(k, 0);
        REQUIRE(s.s >= 1);
        smems.push_back(s);
    }
    const size_t n_distinct = smems.size();
    for (size_t i = 0; i < n_distinct; i += 3) smems.push_back(smems[i]);
    smems.push_back(smems[n_distinct - 1]);
    smems.push_back(smems[n_distinct - 1]);

    // Stride 64, where walks are longest and some reach the `$` row unsampled.
    // (--ks-dedup auto only latches between off and on.)
    const int32_t max_occs[] = {1, 7, 500};
    const char *modes[] = {"off", "on"};
    {
        const int compx = 6;
        FMI_search *fmi = index_at(compx);
        const int64_t mask = (1 << compx) - 1;
        // The resolved coordinate of row r. With drop_sentinel_offset, a walk
        // that reaches the row of position 0 before any sampled row reports 0
        // (bwa-mem2's behaviour, kept for --compat=bwa-mem2); otherwise every
        // row resolves to its suffix-array value.
        int64_t sentinel_rows = 0;
        auto expect_row = [&](int64_t row, int drop) -> int64_t {
            int64_t r = row, p = bf.sa[(size_t)row];
            for (;;) {
                if ((r & mask) == 0) return bf.sa[(size_t)row];
                if (p == 0) return drop ? 0 : bf.sa[(size_t)row];
                --p;
                r = bf.rank[(size_t)p];
            }
        };
        for (int32_t max_occ : max_occs) {
            for (const char *mode : modes) {
                ks_dedup_configure(mode);
                for (int drop = 0; drop <= 1; ++drop) {
                    CAPTURE(compx);
                    CAPTURE(max_occ);
                    CAPTURE(mode);
                    CAPTURE(drop);
                    std::vector<int64_t> want;
                    for (const SMEM &s : smems) {
                        const int64_t step = s.s > max_occ ? s.s / max_occ : 1;
                        int32_t c = 0;
                        for (int64_t j = smem_k(&s); j < smem_k(&s) + s.s && c < max_occ; j += step, ++c) {
                            want.push_back(expect_row(j, drop));
                            if (drop && want.back() != expect_row(j, 0)) ++sentinel_rows;
                        }
                    }
                    std::vector<int64_t> got(want.size() + 8, -7);
                    int64_t cnt = 0, id = 0;
                    fmi->get_sa_entries_prefetch(smems.data(), got.data(), &cnt, (int64_t)smems.size(), max_occ, 0,
                                                 id, drop);
                    CHECK(cnt == (int64_t)want.size());
                    CHECK(id == (int64_t)want.size());
                    for (size_t i = want.size(); i < got.size(); ++i) CHECK(got[i] == -7);   // no overrun
                    got.resize(want.size());
                    CHECK(got == want);
                }
            }
        }
        // Some of the rows near position 0 do reach the `$` row unsampled, so
        // the drop_sentinel_offset arm was exercised.
        CHECK(sentinel_rows > 0);
    }
    ks_dedup_configure(NULL);   // back to the environment / default resolution
}

TEST_CASE("getSMEMsAllPosOneThread: round-1 SMEMs are the maximal exact matches at each lockstep width"
          * doctest::test_suite("unit/mem_seed")) {
    Fixture &f = fixture();
    FMI_search *fmi = index_at(3);
    Batch b(f.reads);
    LockstepGuard guard;
    const int min_lens[] = {2, 19};
    for (int min_len : min_lens) {
        std::vector<Smem> want;
        for (size_t r = 0; r < f.reads.size(); ++r) {
            const std::vector<Smem> v = oracle_round1(f, r, min_len);
            want.insert(want.end(), v.begin(), v.end());
        }
        std::sort(want.begin(), want.end());
        REQUIRE(want.size() > f.reads.size());
        for (int32_t w : widths(SMEM_LOCKSTEP_N_MAX)) {
            CAPTURE(min_len);
            CAPTURE(w);
            g_smem_lockstep_n = w;
            const std::vector<Smem> got = run_round1(fmi, b, min_len);
            if (got != want) {
                CHECK(first_diff(got, want) == "");
                break;
            }
        }
    }
}

TEST_CASE("getSMEMsOnePosOneThread_lockstep: round-2 SMEMs are the maximal intervals through x with min_intv occurrences at each width"
          * doctest::test_suite("unit/mem_seed")) {
    Fixture &f = fixture();
    FMI_search *fmi = index_at(3);
    Batch b(f.reads);
    LockstepGuard guard;
    std::mt19937 rng(11u);
    const int32_t thresholds[] = {1, 2, 3, 4, 5, 6, 7, 12, 40, 200, 5000};
    std::vector<Probe> probes;
    for (int32_t r = 0; r < b.size(); ++r) {
        const int len = (int)f.reads[(size_t)r].size();
        for (int i = 0; len > 0 && i < 2; ++i)
            probes.push_back({r, (int32_t)(rng() % (uint32_t)len), thresholds[rng() % 11]});
    }
    const int min_lens[] = {2, 12, 19};
    for (int min_len : min_lens) {
        std::vector<Smem> want;
        for (const Probe &p : probes) {
            const std::vector<Smem> v = oracle_round2(f, (size_t)p.rid, p.x, p.t, min_len);
            want.insert(want.end(), v.begin(), v.end());
        }
        std::sort(want.begin(), want.end());
        REQUIRE(want.size() > 20);
        for (int32_t w : widths(SMEM_LOCKSTEP_N_MAX)) {
            CAPTURE(min_len);
            CAPTURE(w);
            g_smem_lockstep_n = w;
            const std::vector<Smem> got = run_round2(fmi, b, probes, min_len);
            if (got != want) {
                CHECK(first_diff(got, want) == "");
                break;
            }
        }
    }
    // Minimum length 1, which -k 1 reaches through the re-seed gate (split_len
    // 1). The oracle does not model which intervals are emitted there (see the
    // header), so every width must instead give what width 1 gives; and each
    // SMEM width 1 emits must carry the brute force's (k, s) for its span.
    std::vector<Smem> width1;
    for (int32_t w : widths(SMEM_LOCKSTEP_N_MAX)) {
        CAPTURE(w);
        g_smem_lockstep_n = w;
        const std::vector<Smem> got = run_round2(fmi, b, probes, 1);
        if (w == 1) {
            width1 = got;
            REQUIRE(width1.size() > 20);
            for (const Smem &x : width1) {
                REQUIRE(x.rid < f.reads.size());
                REQUIRE(x.m <= x.n);
                REQUIRE(x.n < f.reads[x.rid].size());
                const Smem want = make_smem(f.bf, x.rid, f.reads[x.rid], (int)x.m, (int)x.n);
                if (!(x == want)) {
                    CHECK(first_diff({x}, {want}) == "");
                    break;
                }
            }
        } else if (got != width1) {
            CHECK(first_diff(got, width1) == "");
            break;
        }
    }
}

TEST_CASE("bwtSeedStrategyAllPosOneThread: round-3 seeds are the forward walk's in the scalar and lockstep drivers at each width"
          * doctest::test_suite("unit/mem_seed")) {
    Fixture &f = fixture();
    FMI_search *fmi = index_at(3);
    Batch b(f.reads);
    LockstepGuard guard;
    struct Case { int32_t max_intv; int min_len; };
    const Case cases[] = {{20, 20}, {5, 13}, {100, 3}, {2, 31}, {1, 20}};
    for (const Case &c : cases) {
        std::vector<Smem> want;
        for (size_t r = 0; r < f.reads.size(); ++r) {
            const std::vector<Smem> v = oracle_round3(f.bf, (uint32_t)r, f.reads[r], c.max_intv, c.min_len);
            want.insert(want.end(), v.begin(), v.end());
        }
        std::sort(want.begin(), want.end());
        if (c.max_intv > 1) REQUIRE(want.size() > 20);
        else REQUIRE(want.empty());   // s < 1 means no occurrence, and an empty interval is never emitted
        CAPTURE(c.max_intv);
        CAPTURE(c.min_len);
        CHECK(first_diff(run_round3(fmi, b, c.max_intv, c.min_len, false), want) == "");
        // The lockstep driver walking forward only and with its walks'
        // right-to-left start (g_bwtseed_bwd_start; the scalar driver ignores it).
        for (int32_t bwd : {0, 1}) {
            CAPTURE(bwd);
            g_bwtseed_bwd_start = bwd;
            for (int32_t w : widths(BWTSEED_LOCKSTEP_N_MAX)) {
                CAPTURE(w);
                g_bwtseed_lockstep_n = w;
                const std::vector<Smem> got = run_round3(fmi, b, c.max_intv, c.min_len, true);
                if (got != want) {
                    CHECK(first_diff(got, want) == "");
                    break;
                }
            }
        }
    }
    // The right-to-left start ran (the fixture's index has a seed jump table): a
    // walk it ends keeps its first base's l, so some minSeedLen seed's l differs
    // from the forward walk's. Otherwise the bwd = 1 leg checked forward walks.
    {
        const int32_t nr = b.size(), min_len = 20;
        std::vector<int32_t> mi((size_t)nr, 20);
        std::vector<SMEM> fwd((size_t)nr * (size_t)b.max_len + 1), bwd(fwd.size());
        g_bwtseed_bwd_start = 0;
        const int64_t nf = fmi->bwtSeedStrategyAllPosOneThread_lockstep(b.enc.data(), mi.data(), nr, b.seqs.data(),
                                                                        b.cum.data(), min_len, fwd.data(), b.max_len);
        g_bwtseed_bwd_start = 1;
        const int64_t nb = fmi->bwtSeedStrategyAllPosOneThread_lockstep(b.enc.data(), mi.data(), nr, b.seqs.data(),
                                                                        b.cum.data(), min_len, bwd.data(), b.max_len);
        REQUIRE(nf == nb);
        int64_t stale = 0;
        for (int64_t i = 0; i < nf; ++i)
            stale += bwd[(size_t)i].n - bwd[(size_t)i].m + 1 == (uint32_t)min_len && bwd[(size_t)i].l != fwd[(size_t)i].l;
        CHECK(stale > 0);
    }
}

TEST_CASE("mem_collect_smem: the three rounds sorted equal the oracle under -k -r -y -s and --smem-dedup"
          * doctest::test_suite("unit/mem_seed")) {
    Fixture &f = fixture();
    // At the depth a genome-scale reference loads by default (12), not the
    // small fixture's size-capped default: this case covers the production
    // table (358 MB) against the oracle. The index is the shared one's twin.
    const bwa_tests::ScopedEnv deep_table("BWA3_BWTSEED_JUMP", "12");
    bwa_tests::TempIndex deep(f.ref, 3);
    deep.drop_files();
    FMI_search *fmi = deep.fmi();
    REQUIRE(fmi->seed_jump_built());
    Batch b(f.reads);
    LockstepGuard guard;
    std::unique_ptr<mem_opt_t, void (*)(void *)> opt(mem_opt_init(), free);
    // The defaults (-k 19 -r 1.5 -y 20 -s 10), then each knob moved. split:
    // the re-seed length k * r, a half rounded down (19 * 1.5 = 28.5 -> 28,
    // 12 * 1.0 = 12, 19 * 10 = 190).
    // want_r2 / want_r3: whether round 2 / round 3 must contribute (1), must
    // not (0), or either (-1), so a case that varies a round shows the round ran.
    struct Case { int k; float r; int split; int y; int s; int dedup; int want_r2; int want_r3; };
    const Case cases[] = {
        {19, 1.5f, 28, 20, 10, 0, 1, 1}, {19, 1.5f, 28, 20, 10, 1, 1, 1}, {12, 1.0f, 12, 20, 10, 0, 1, 1},
        {19, 10.0f, 190, 20, 10, 0, 0, 1}, {19, 1.5f, 28, 0, 10, 0, 1, 0},
        // -s 0: every round-1 SMEM occurs at least once, so none is rare enough
        // to re-seed and round 2 must contribute nothing.
        {19, 1.5f, 28, 20, 0, 0, 0, -1},
        // -k 1: split 1 * 1.5 = 1.5 -> 1, so every round-1 SMEM with s <= -s
        // re-seeds; round 3 runs at minimum length 2. The complete emitted
        // set is compared against the brute force (rounds 1-3 as the header
        // describes), not against another width, with and without
        // --smem-dedup.
        {1, 1.5f, 1, 20, 10, 0, 1, 1}, {1, 1.5f, 1, 20, 10, 1, 1, 1},
    };
    size_t n_dups_removed = 0, n_cross_read_equal = 0;
    for (const Case &c : cases) {
        opt->min_seed_len = c.k;
        opt->split_factor = c.r;
        opt->max_mem_intv = (uint64_t)c.y;
        opt->split_width = c.s;
        opt->smem_dedup = c.dedup;
        CAPTURE(c.k);
        CAPTURE(c.r);
        CAPTURE(c.y);
        CAPTURE(c.s);
        CAPTURE(c.dedup);
        size_t n_round[3];
        const std::vector<Smem> want = oracle_collect(f, opt.get(), c.split, n_round);
        CHECK(n_round[0] > 0);
        if (c.want_r2 >= 0) CHECK((n_round[1] > 0) == (c.want_r2 == 1));
        if (c.want_r3 >= 0) CHECK((n_round[2] > 0) == (c.want_r3 == 1));
        if (c.dedup) {
            n_dups_removed += n_round[0] + n_round[1] + n_round[2] - want.size();
            // Neighbours equal in all but the read, which --smem-dedup must keep.
            for (size_t i = 1; i < want.size(); ++i)
                n_cross_read_equal += want[i].rid != want[i - 1].rid && want[i].m == want[i - 1].m
                                      && want[i].n == want[i - 1].n && want[i].k == want[i - 1].k
                                      && want[i].s == want[i - 1].s;
        }
        g_smem_lockstep_n = guard.smem_n;
        g_bwtseed_lockstep_n = guard.bwt_n;
        g_bwtseed_lockstep = 1;
        for (int32_t bwd : {0, 1}) {   // the lockstep round 3 with and without its right-to-left start
            CAPTURE(bwd);
            g_bwtseed_bwd_start = bwd;
            CHECK(first_diff(run_collect(fmi, b, opt.get()), want) == "");
        }
        g_bwtseed_lockstep = 0;
        CHECK(first_diff(run_collect(fmi, b, opt.get()), want) == "");
    }
    // --smem-dedup had duplicates to remove (round 2 or 3 re-finding an SMEM),
    // and equal SMEMs of different reads to keep.
    CHECK(n_dups_removed > 0);
    CHECK(n_cross_read_equal > 0);
}

// ---------------------------------------------------------------------------
// Seeding scratch capacity across blocks (#837). mem_collect_smem writes the
// per-read int arrays (min_intv_ar, query_pos_ar, rid) at [0, nseq) and at
// [0, pos), pos being the round-2 re-seed count, so they need max(nseq, pos)
// entries in every block; pos is at most the round-1 SMEM count, which is at
// most the block's bases.

namespace {

// Two unique 60-base slices of ctgA joined by an N, so round 1 finds exactly
// the SMEMs [0, 59] and [61, 120], each occurring once: two re-seed positions
// per read under the defaults (length 60 >= split 28, s = 1 <= -s 10).
std::string two_seed_read(const Fixture &f, int r) {
    const std::string &A = f.ref[0].seq;
    return A.substr((size_t)(r % 40), 60) + "N" + A.substr((size_t)(500 + (r * 7) % 40), 60);
}

bool has_smem(const std::vector<Smem> &v, uint32_t rid, uint32_t m, uint32_t n, int64_t max_s) {
    for (const Smem &x : v)
        if (x.rid == rid && x.m == m && x.n == n && x.s <= max_s) return true;
    return false;
}

}  // namespace

TEST_CASE("mem seeding scratch: a later block with more re-seed positions than the first block's bases fits"
          * doctest::test_suite("unit/mem_seed")) {
    Fixture &f = fixture();
    FMI_search *fmi = index_at(3);
    std::unique_ptr<mem_opt_t, void (*)(void *)> opt(mem_opt_init(), free);   // -k 19 -r 1.5 -y 20 -s 10
    SeedCache cache;
    mem_cache *mmc = cache.mmc;

    // Block 1: one 150-base random read and 149 one-base reads (299 bases, 150
    // reads). Round 3's pre-walk grow raises the matchArray capacity to at
    // least nseq * max_readlength = 22,500 SMEMs.
    std::mt19937 rng(837u);
    std::vector<std::vector<uint8_t>> reads1(1, bwa_tests::nt4(random_bases(rng, 150)));
    for (int i = 0; i < 149; ++i) reads1.push_back(bwa_tests::nt4(random_bases(rng, 1)));
    Batch b1(reads1);
    size_t n_round[3];
    CHECK(first_diff(collect_block(mmc, fmi, b1, opt.get()), oracle_collect_any(f.bf, reads1, opt.get(), n_round))
          == "");
    const int64_t cap1 = mmc->wsize_seed_ar[0], wsize_mem1 = mmc->wsize_mem[0];
    CHECK(cap1 == 299);
    CHECK(wsize_mem1 >= 22500);

    // Block 2: 175 reads of 121 bases, two re-seed positions each (350 in all).
    // Fewer bases than the matchArray capacity (so a gate on that capacity
    // would not resize anything) and fewer reads than the first block's int
    // arrays hold, but more re-seed positions than that.
    std::vector<std::vector<uint8_t>> reads2;
    for (int r = 0; r < 175; ++r) reads2.push_back(bwa_tests::nt4(two_seed_read(f, r)));
    for (int r = 0; r < 40; ++r) {   // each slice occurs once in the indexed text (both strands)
        int64_t k, n_occ;
        const std::vector<uint8_t> &q = reads2[(size_t)r];
        f.bf.interval(q.data(), 60, k, n_occ);
        REQUIRE(n_occ == 1);
        f.bf.interval(q.data() + 61, 60, k, n_occ);
        REQUIRE(n_occ == 1);
    }
    Batch b2(reads2);
    const int64_t tot_len2 = total_bases(b2);
    CHECK(tot_len2 == 175 * 121);
    CHECK(tot_len2 < wsize_mem1);
    CHECK((int64_t)b2.size() <= cap1);
    CHECK(350 > cap1);
    const std::vector<Smem> got = collect_block(mmc, fmi, b2, opt.get());
    // The whole block's output, round 2 (which reads the re-seed entries at
    // [cap1, 350)) and round 3 included, equals the oracle.
    CHECK(first_diff(got, oracle_collect_any(f.bf, reads2, opt.get(), n_round)) == "");
    // Both round-1 SMEMs of every read are there and qualify for re-seeding, so
    // the re-seed list reached 350 entries.
    int64_t n_reseed = 0;
    for (uint32_t r = 0; r < 175; ++r) {
        CAPTURE(r);
        const bool left = has_smem(got, r, 0, 59, opt->split_width);
        const bool right = has_smem(got, r, 61, 120, opt->split_width);
        CHECK(left);
        CHECK(right);
        n_reseed += left + right;
    }
    CHECK(n_reseed == 350);
    CHECK(mmc->wsize_seed_ar[0] >= tot_len2);
}

TEST_CASE("mem seeding scratch: a block with more reads than bases (zero-length reads) fits"
          * doctest::test_suite("unit/mem_seed")) {
    Fixture &f = fixture();
    FMI_search *fmi = index_at(3);
    std::unique_ptr<mem_opt_t, void (*)(void *)> opt(mem_opt_init(), free);
    SeedCache cache;
    // One 8-base read and 39 empty ones: 8 bases, 40 reads.
    std::vector<std::vector<uint8_t>> reads(1, bwa_tests::nt4(f.ref[0].seq.substr(0, 8)));
    for (int i = 0; i < 39; ++i) reads.push_back(std::vector<uint8_t>());
    Batch b(reads);
    REQUIRE(total_bases(b) == 8);
    // The one read is shorter than -k 19, so no round emits anything.
    CHECK(collect_block(cache.mmc, fmi, b, opt.get()).empty());
    CHECK(cache.mmc->wsize_seed_ar[0] >= 40);
    CHECK(cache.mmc->wsize_qdb[0] == 8);
}

TEST_CASE("mem seeding scratch: -v 4 traces each grow and each block, and -v 3 prints neither"
          * doctest::test_suite("unit/mem_seed")) {
    Fixture &f = fixture();
    FMI_search *fmi = index_at(3);
    std::unique_ptr<mem_opt_t, void (*)(void *)> opt(mem_opt_init(), free);
    struct Verbose {   // restores bwa_verbose even if a REQUIRE throws
        int saved;
        explicit Verbose(int v) : saved(bwa_verbose) { bwa_verbose = v; }
        ~Verbose() { bwa_verbose = saved; }
    };
    // Four reads of 121 bases with two re-seed positions each: 484 bases, 8 re-seeds.
    std::vector<std::vector<uint8_t>> reads;
    for (int r = 0; r < 4; ++r) reads.push_back(bwa_tests::nt4(two_seed_read(f, r)));
    Batch b(reads);
    REQUIRE(total_bases(b) == 484);

    SeedCache cache;
    std::string text;
    {
        Verbose v(4);
        bwa_tests::StderrCapture cap;
        collect_block(cache.mmc, fmi, b, opt.get());
        text = cap.text();
    }
    // A fresh cache grows all three buffers to the block's bases, and the block line
    // reports the sizes mem_collect_smem saw (smem_cap before the round 2/3 grows).
    // test/regression/seed_scratch_mixed_blocks.sh parses the "seeding block:" fields.
    CHECK(text.find("[0000] Re-allocating enc_qdb: 0 -> 484\n") != std::string::npos);
    CHECK(text.find("[0000] Re-allocating SMEM scratch: 0 -> 484\n") != std::string::npos);
    CHECK(text.find("[0000] Re-allocating seed arrays: 0 -> 484\n") != std::string::npos);
    CHECK(text.find("[0000] seeding block: reads=4 bases=484 smem_cap=484 reseed=8 seed_ar_cap=484\n")
          != std::string::npos);

    // Below -v 4 the same work on a fresh cache prints nothing.
    SeedCache quiet;
    {
        Verbose v(3);
        bwa_tests::StderrCapture cap;
        collect_block(quiet.mmc, fmi, b, opt.get());
        text = cap.text();
    }
    CHECK(text == "");
    CHECK(quiet.mmc->wsize_seed_ar[0] == 484);
}

TEST_CASE("mem_collect_smem: stops with an error when the reads or the round-1 SMEMs exceed the seed arrays"
          * doctest::test_suite("unit/mem_seed")) {
    Fixture &f = fixture();
    FMI_search *fmi = index_at(3);
    std::unique_ptr<mem_opt_t, void (*)(void *)> opt(mem_opt_init(), free);
    // Two reads with two round-1 SMEMs each: 2 reads, 4 round-1 SMEMs.
    std::vector<std::vector<uint8_t>> reads;
    for (int r = 0; r < 2; ++r) reads.push_back(bwa_tests::nt4(two_seed_read(f, r)));
    Batch b(reads);
    bwa_tests::TempDir dir("mem_seed_cap");

    // Every buffer really holds far more than any block here needs, so only the
    // capacity passed in can stop the call: without the checks the child returns.
    auto run = [&](int64_t seed_ar_cap, const std::string &log) {
        return bwa_tests::run_in_child([&] {
            mem_cache *mmc = (mem_cache *)calloc(1, sizeof(mem_cache));
            const int64_t big = 1 << 16;
            mmc->wsize_mem[0] = big;
            mmc->matchArray[0] = (SMEM *)_mm_malloc((size_t)big * sizeof(SMEM), 64);
            std::vector<int32_t> min_intv((size_t)big), qpos((size_t)big), rid((size_t)big);
            std::vector<uint8_t> enc((size_t)big);
            int64_t tot = 0;
            mem_collect_smem(fmi, opt.get(), b.seqs.data(), b.size(), mmc->matchArray[0], min_intv.data(),
                             qpos.data(), enc.data(), rid.data(), seed_ar_cap, mmc, tot, 0);
        }, dir.file(log).c_str());
    };

    int status = run(b.size() - 1, "reads.log");
    CHECK_FALSE((WIFEXITED(status) && WEXITSTATUS(status) == 0));
    CHECK(dir.read("reads.log").find("the block has more reads than the per-thread seed arrays hold")
          != std::string::npos);

    status = run(b.size(), "smems.log");
    CHECK_FALSE((WIFEXITED(status) && WEXITSTATUS(status) == 0));
    CHECK(dir.read("smems.log").find("round 1 emitted more SMEMs than the per-thread seed arrays hold")
          != std::string::npos);
}

TEST_CASE("mem_seed_scratch_reserve: capacities only grow, and a grown buffer holds its whole capacity"
          * doctest::test_suite("unit/mem_seed")) {
    SeedCache cache;
    mem_cache *mmc = cache.mmc;
    // Writes every entry each capacity claims (an AddressSanitizer build reports
    // a capacity raised without a matching allocation).
    auto touch_all = [&] {
        for (int64_t i = 0; i < mmc->wsize_seed_ar[0]; ++i) {
            mmc->min_intv_ar[0][i] = 1;
            mmc->query_pos_ar[0][i] = 2;
            mmc->rid[0][i] = 3;
        }
        std::memset(mmc->enc_qdb[0], 0, (size_t)mmc->wsize_qdb[0]);
        std::memset((void *)mmc->matchArray[0], 0, (size_t)mmc->wsize_mem[0] * sizeof(SMEM));
    };

    mem_seed_scratch_reserve(mmc, 0, 10, 1000);
    CHECK(mmc->wsize_seed_ar[0] == 1000);
    CHECK(mmc->wsize_qdb[0] == 1000);
    CHECK(mmc->wsize_mem[0] == 1000);
    touch_all();

    // More reads than bases: the int arrays follow the read count.
    mem_seed_scratch_reserve(mmc, 0, 3000, 500);
    CHECK(mmc->wsize_seed_ar[0] == 3000);
    CHECK(mmc->wsize_qdb[0] == 1000);
    touch_all();

    // A smaller block changes nothing.
    const int32_t *mi = mmc->min_intv_ar[0], *qp = mmc->query_pos_ar[0], *rd = mmc->rid[0];
    const uint8_t *eq = mmc->enc_qdb[0];
    const SMEM *ma = mmc->matchArray[0];
    mem_seed_scratch_reserve(mmc, 0, 5, 200);
    CHECK(mmc->wsize_seed_ar[0] == 3000);
    CHECK(mmc->wsize_qdb[0] == 1000);
    CHECK(mmc->wsize_mem[0] == 1000);
    CHECK(mmc->min_intv_ar[0] == mi);
    CHECK(mmc->query_pos_ar[0] == qp);
    CHECK(mmc->rid[0] == rd);
    CHECK(mmc->enc_qdb[0] == eq);
    CHECK(mmc->matchArray[0] == ma);

    // The int arrays keep their own capacity when matchArray has grown past the
    // block (as mem_collect_smem grows it): a larger block still grows them.
    mmc->matchArray[0] = (SMEM *)_mm_realloc(mmc->matchArray[0], mmc->wsize_mem[0], 100000, sizeof(SMEM));
    mmc->wsize_mem[0] = 100000;
    mem_seed_scratch_reserve(mmc, 0, 100, 5000);
    CHECK(mmc->wsize_mem[0] == 100000);
    CHECK(mmc->wsize_seed_ar[0] == 5000);
    CHECK(mmc->wsize_qdb[0] == 5000);
    touch_all();
}

TEST_CASE("mem_seed_scratch_reserve: a block whose bases equal the matchArray capacity keeps the buffer silently"
          * doctest::test_suite("unit/mem_seed")) {
    // _mm_realloc to the same size prints "Shringking not supported yet." and returns the
    // buffer; the reserve must not call it when the capacity already fits the block.
    bwa_tests::TempDir dir("mem_seed_reserve_eq");
    const int status = bwa_tests::run_in_child([] {
        // No doctest assertions in the child (SeedCache's REQUIRE included); it exits.
        mem_cache *mmc = (mem_cache *)calloc(1, sizeof(mem_cache));
        if (mmc == nullptr) _exit(3);
        mem_seed_scratch_reserve(mmc, 0, 10, 1000);
        const SMEM *ma = mmc->matchArray[0];
        mem_seed_scratch_reserve(mmc, 0, 10, 1000);
        if (mmc->matchArray[0] != ma || mmc->wsize_mem[0] != 1000) _exit(2);
    }, dir.file("eq.log").c_str());
    CHECK((WIFEXITED(status) && WEXITSTATUS(status) == 0));
    CHECK(dir.read("eq.log").find("Shringking") == std::string::npos);

    // Control: a same-size _mm_realloc does print the message, so the absence check
    // above is not vacuous (it would be if the message were reworded).
    const int control = bwa_tests::run_in_child([] {
        void *p = _mm_realloc(nullptr, 0, 10, sizeof(SMEM));
        if (p == nullptr) _exit(3);
        if (_mm_realloc(p, 10, 10, sizeof(SMEM)) != p) _exit(2);
        _mm_free(p);
    }, dir.file("control.log").c_str());
    CHECK((WIFEXITED(control) && WEXITSTATUS(control) == 0));
    CHECK(dir.read("control.log").find("Shringking") != std::string::npos);
}
