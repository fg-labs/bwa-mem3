// test/unit/test_dropped_spans.cpp
//
// mem_capped_list: what the chains dropped before extension cost a read's alignments, for
// --extend-csub. A dropped chain counts against an alignment's MAPQ unless an extension of the
// chain showed that it aligns to another part of the read. Its seeds are not enough to tell: the
// read's true locus may have mismatches under a clipped region at another locus and seeds only in
// the clipped part. The function measures the heaviest chains that way, a few per read, and lists
// the heaviest of the rest without a span, which counts against every alignment.
//
// Each test plants the read in a small random reference, mutates the reference (so the read
// stays as it was), and works out the expected span from the scores: match 1, mismatch -4, gap
// 6 + length, clip penalty 5.

#include <algorithm>
#include <cstring>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"
#include "bntseq.h"
#include "bwamem.h"
#include "capped_list.h"
#include "meth_model.h"
#include "meth_orig_ref_fixture.h"

namespace {

const int L = 150;          // read length
const int CONTIG = 1000;    // two contigs of this length

typedef std::pair<int, int> Span;
const Span UNMEASURED(0, 0);

// An alignment of the read: its query span, scored one a base, and its contig.
struct Region {
    int qb, qe, rid;
    Region(int qb, int qe, int rid = 1) : qb(qb), qe(qe), rid(rid) {}
};

struct SpanFixture {
    mem_opt_t *opt = mem_opt_init();
    std::string ref = meth_test::random_bases(2 * CONTIG, 20270101), read = ref.substr(300, L);
    bntann1_t anns[2];
    bool alt1 = false;   // contig 1 is an ALT contig

    // The read is contig 0's bases [300, 450) until a test changes either.
    SpanFixture() = default;
    ~SpanFixture() { free(opt); }
    SpanFixture(const SpanFixture &) = delete;
    SpanFixture &operator=(const SpanFixture &) = delete;

    // Delete g bases from the read before its base `at`: the locus holds them. Contig 1 stays
    // where it was, as it does for insertion().
    void deletion(int at, int g) {
        ref.insert(300 + at, meth_test::random_bases(g, 20270102));
        ref.erase(CONTIG, g);
    }
    // Insert g bases into the read, its [at, at + g): the locus lacks them.
    void insertion(int at, int g) {
        ref.erase(300 + at, g);
        ref.insert(CONTIG - g, meth_test::random_bases(g, 20270102));
    }
    // Mismatch the read's bases `at` (read offsets) in the reference.
    void mismatch(std::vector<int> at) { for (int i : at) ref[300 + i] = meth_test::flip(ref[300 + i]); }

    // The read's list, heaviest first and without its end entry: {w, 0, 0} is a chain that was not
    // measured.
    std::vector<mem_capped_t> run(std::vector<mem_dropped_t> d, std::vector<Region> regions) {
        meth_test::OrigRefFixture r(ref);
        memset(anns, 0, sizeof(anns));
        for (int i = 0; i < 2; ++i) {
            anns[i].offset = (int64_t) i * CONTIG;
            anns[i].len = CONTIG;
            anns[i].is_alt = i == 1 && alt1;
            anns[i].name = const_cast<char *>(i ? "c1" : "c0");
            anns[i].anno = const_cast<char *>("");
        }
        r.bns.n_seqs = 2;
        r.bns.anns = anns;
        std::vector<uint8_t> q;
        for (char c : read) q.push_back(meth_test::base_to_2bit(c));
        std::vector<mem_alnreg_t> regs(regions.size());
        for (size_t i = 0; i < regs.size(); ++i) {
            memset(&regs[i], 0, sizeof(regs[i]));
            regs[i].qb = regions[i].qb;
            regs[i].qe = regions[i].qe;
            regs[i].rid = regions[i].rid;
            regs[i].score = (regs[i].qe - regs[i].qb) * opt->a;
        }
        mem_alnreg_v v = {regs.size(), regs.size(), regs.data(), NULL};
        mem_dropped_v dv = {d.size(), d.size(), d.data()};
        mem_capped_t *list = mem_capped_list(opt, &r.bns, r.pac.data(), L, q.data(), &v, &dv);
        std::vector<mem_capped_t> got;
        for (const mem_capped_t *c = list; c != NULL && c->w > 0; ++c) got.push_back(*c);
        free(list);
        return got;
    }
    // The span of the one chain seeded on read [qb, qe) at the read's own locus, beside one region;
    // (0, 0) when it was not measured.
    Span span(int qb, int qe, Region region, int hyp = -1) {
        return span(mem_dropped_t{qe - qb, qb, qe, hyp, 300 + qb, 300 + qe}, region);
    }
    Span span(const mem_dropped_t &d, Region region) {
        const auto got = run({d}, {region});
        REQUIRE(got.size() == 1);
        CHECK(got[0].w == d.w);
        return {got[0].qb, got[0].qe};
    }
};

}  // namespace

TEST_SUITE("unit/dropped_spans") {

TEST_CASE("a full-length locus with mismatches under the region spans the read") {
    SpanFixture f;
    SUBCASE("seeds reach into the region") {
        f.mismatch({16, 33, 50, 65});   // 66 - 4 * 5 = 46 > 0 on the way to the read's start
        CHECK(f.span(66, 150, {0, 90}) == Span(0, 150));
    }
    SUBCASE("seeds wholly outside the region") {
        f.mismatch({10, 25, 40, 55, 70, 79});
        CHECK(f.span(80, 150, {0, 75}) == Span(0, 150));
    }
    SUBCASE("the region is the read's other end") {
        f.mismatch({70, 85, 100, 115, 130, 140});
        CHECK(f.span(0, 70, {75, 150}) == Span(0, 150));
    }
    SUBCASE("through a two-base deletion from the read, charged as a deletion") {
        // 80 - 5 * 4 - (6 + 2) > 0. As an insertion it would cost 40 + 2 * 15 = 70.
        f.opt->o_ins = 40;
        f.opt->e_ins = 15;
        SUBCASE("before the seeds") {
            f.mismatch({10, 25, 70, 79});
            f.deletion(40, 2);
            CHECK(f.span({70, 80, 150, -1, 382, 452}, {0, 75}) == Span(0, 150));
        }
        SUBCASE("after them") {
            f.mismatch({70, 79, 124, 139});
            f.deletion(110, 2);
            CHECK(f.span({70, 0, 70, -1, 300, 370}, {75, 150}) == Span(0, 150));
        }
    }
    SUBCASE("on the reverse strand") {
        // The chain lies on the reverse strand: the read is the reverse complement of the locus.
        f.mismatch({10, 25, 40, 55, 70, 79});
        f.read = meth_test::revcomp(f.read);
        const int64_t rb = 4 * CONTIG - 450;   // of read base 0
        CHECK(f.span({70, 0, 70, -1, rb, rb + 70}, {75, 150}) == Span(0, 150));
    }
}

TEST_CASE("-w limits the net shift of the gaps together") {
    // 12 and 12 bases, each worth crossing: 20 - 18 + 30 - 18 + 30 > 0.
    SpanFixture two, both;
    two.deletion(60, 12);
    two.deletion(30, 12);
    both.deletion(60, 12);
    both.insertion(18, 12);      // the shifts cancel
    const mem_dropped_t d2 = {70, 80, 150, -1, 404, 474}, d1 = {70, 80, 150, -1, 380, 450};
    two.opt->w = both.opt->w = 24;
    CHECK(two.span(d2, {0, 75}) == Span(0, 150));
    two.opt->w = both.opt->w = 20;
    CHECK(two.span(d2, {0, 75}).first > 20);
    CHECK(both.span(d1, {0, 75}) == Span(0, 150));
}

TEST_CASE("the extension crosses any gap up to -w") {
    // The 40 bases beyond the gap all match, and 40 - (6 + g) > 0. Stopping at the gap would leave
    // a span that overlaps the region by 35 of 75 bases, under the mask level.
    for (int g : {2, 11, 12, 25, 30}) {
        CAPTURE(g);
        SpanFixture a, b, c, d;
        a.deletion(40, g);
        CHECK(a.span({70, 80, 150, -1, 380 + g, 450 + g}, {0, 75}) == Span(0, 150));
        b.deletion(110, g);
        CHECK(b.span({70, 0, 70, -1, 300, 370}, {75, 150}) == Span(0, 150));
        c.insertion(40, g);
        CHECK(c.span({70, 80, 150, -1, 380 - g, 450 - g}, {0, 75}) == Span(0, 150));
        d.insertion(110 - g, g);
        CHECK(d.span({70, 0, 70, -1, 300, 370}, {75, 150}) == Span(0, 150));
        // -w g is just enough, -w g - 1 is not.
        a.opt->w = b.opt->w = g;
        CHECK(a.span({70, 80, 150, -1, 380 + g, 450 + g}, {0, 75}) == Span(0, 150));
        CHECK(b.span({70, 0, 70, -1, 300, 370}, {75, 150}) == Span(0, 150));
        a.opt->w = b.opt->w = g - 1;
        CHECK(a.span({70, 80, 150, -1, 380 + g, 450 + g}, {0, 75}).first > 30);
        CHECK(b.span({70, 0, 70, -1, 300, 370}, {75, 150}).second < 120);
    }
}

TEST_CASE("a split read's other piece keeps its own part of the read") {
    SpanFixture f;
    std::vector<int> all;
    for (int i = 0; i < 80; ++i) all.push_back(i);
    f.mismatch(all);                       // nothing of [0, 80) matches at the chain's locus
    CHECK(f.span(80, 150, {0, 80}) == Span(80, 150));
    CHECK(f.span(80, 150, {0, 90}) == Span(80, 150));   // 10 bases of junction homology
}

TEST_CASE("the extension stops where the local score peaks, unless the read end is a clip penalty away") {
    SpanFixture f;
    // From base 79 down: 20 matches, then nothing but mismatches.
    std::vector<int> at;
    for (int i = 0; i < 60; ++i) at.push_back(i);
    f.mismatch(at);
    CHECK(f.span(80, 150, {0, 75}) == Span(60, 150));
    SpanFixture g;
    g.mismatch({0});                       // ends one mismatch, 4 < 5, below its peak
    CHECK(g.span(80, 150, {0, 75}) == Span(0, 150));
    SpanFixture h;
    h.mismatch({0, 1});                    // 8 >= 5 below
    CHECK(h.span(80, 150, {0, 75}) == Span(2, 150));
}

TEST_CASE("the extension stays on the chain's contig and strand") {
    SpanFixture f;
    SUBCASE("contig start") {
        // The read continues across the contig 0 / contig 1 boundary, 30 bases before its seeds.
        f.read = f.ref.substr(CONTIG - 50, L);
        CHECK(f.span({70, 80, 150, -1, CONTIG + 30, CONTIG + 100}, {0, 75}) == Span(50, 150));
    }
    SUBCASE("contig end") {
        f.read = f.ref.substr(CONTIG - 100, L);
        CHECK(f.span({70, 0, 70, -1, CONTIG - 100, CONTIG - 30}, {75, 150}) == Span(0, 100));
    }
    SUBCASE("end of the forward strand") {
        // Past the last base lies the reverse strand's copy of it.
        f.read = f.ref.substr(2 * CONTIG - 100) + meth_test::revcomp(f.ref.substr(2 * CONTIG - 50));
        CHECK(f.span({70, 0, 70, -1, 2 * CONTIG - 100, 2 * CONTIG - 30}, {75, 150}) == Span(0, 100));
    }
    SUBCASE("seeds that start at the first reference base") {
        f.read = f.read.substr(0, 80) + f.ref.substr(0, 70);
        CHECK(f.span({70, 80, 150, -1, 0, 70}, {0, 75}) == Span(80, 150));
    }
}

TEST_CASE("the clip penalty of each end decides whether the span reaches it") {
    SpanFixture f;
    f.opt->pen_clip5 = 3;
    f.opt->pen_clip3 = 5;
    SUBCASE("5': ending one mismatch short costs 4 >= 3") {
        f.mismatch({0});
        CHECK(f.span(80, 150, {0, 75}) == Span(1, 150));
    }
    SUBCASE("3': it costs 4 < 5") {
        f.mismatch({149});
        CHECK(f.span(0, 70, {75, 150}) == Span(0, 150));
    }
}

TEST_CASE("weights are bases and scores are -A times as much") {
    SpanFixture f;
    f.opt->a = 2;
    f.opt->b = 8;
    f.opt->o_del = f.opt->o_ins = 12;
    f.opt->e_del = f.opt->e_ins = 2;
    f.opt->pen_clip5 = f.opt->pen_clip3 = 10;
    bwa_fill_scmat(f.opt->a, f.opt->b, f.opt->mat);
    // 20 seed bases score 40, which three mismatches in a row (24) leave above 0. At 20 they would
    // end the extension. Beside a region of 25 bases, 20 lower its MAPQ.
    f.mismatch({127, 128, 129});
    CHECK(f.span(mem_dropped_t{20, 130, 150, -1, 430, 450}, {0, 25}) == Span(0, 150));
}

TEST_CASE("chains are measured only where that could raise a region's MAPQ") {
    SpanFixture f;   // no mismatch: any extension reaches the read's ends
    // A chain of weight w seeded on read [qb, qe), at the read's locus or on unrelated bases.
    auto at = [&](int w, int qb, int qe) { return mem_dropped_t{w, qb, qe, -1, 300 + qb, 300 + qe}; };
    auto elsewhere = [&](int w) { return mem_dropped_t{w, 100, 140, -1, 1500, 1540}; };
    auto measured = [](const mem_capped_t &c) { return c.qe > 0; };
    SUBCASE("nothing dropped, no list") {
        CHECK(f.run({}, {{0, 75}}).empty());
    }
    SUBCASE("not when the seeds overlap every region") {
        CHECK(f.span(80, 150, {0, 150}) == UNMEASURED);
        CHECK(f.span(80, 150, {75, 150}) == UNMEASURED);
    }
    SUBCASE("when they miss one of several regions") {
        const auto got = f.run({at(70, 80, 150)}, {{75, 150}, {0, 75}});
        REQUIRE(got.size() == 1);
        CHECK(Span(got[0].qb, got[0].qe) == Span(0, 150));
    }
    SUBCASE("not when a better hit covers the region's bases, which makes it secondary") {
        const auto got = f.run({at(70, 80, 150)}, {{0, 150}, {0, 75}});
        REQUIRE(got.size() == 1);
        CHECK(!measured(got[0]));
    }
    SUBCASE("an ALT hit does not compete with a primary-assembly one") {
        const mem_dropped_t d = at(70, 80, 150);
        // Contig 1 holds a second copy of the region's bases.
        CHECK(!measured(f.run({d}, {{0, 75, 0}, {0, 75, 1}})[0]));
        f.alt1 = true;
        CHECK(measured(f.run({d}, {{0, 75, 0}, {0, 75, 1}})[0]));
        CHECK(measured(f.run({d}, {{0, 75, 1}, {0, 75, 0}})[0]));
        // Two ALT hits do compete.
        CHECK(!measured(f.run({d}, {{0, 75, 1}, {0, 75, 1}})[0]));
    }
    SUBCASE("not when a heavier one, measured, counts against the region already") {
        const auto got = f.run({at(70, 80, 150), at(60, 90, 150)}, {{0, 75}});
        REQUIRE(got.size() == 2);
        CHECK(Span(got[0].qb, got[0].qe) == Span(0, 150));
        CHECK(got[1].w == 60);
        CHECK(!measured(got[1]));
    }
    SUBCASE("not when the region keeps its MAPQ beside it") {
        // 75 bases beside a runner-up of 54: 6.02 * 21 * (3 / ln 75)^2 + .499 = 61.5, capped at 60
        // as with none. Beside 55, 58.
        CHECK(f.span(96, 150, {0, 75}) == UNMEASURED);
        CHECK(f.span(95, 150, {0, 75}) == Span(0, 150));
    }
    SUBCASE("the heaviest first, whatever the order they were dropped in") {
        const auto got = f.run({elsewhere(60), elsewhere(61), at(65, 85, 150)}, {{0, 75}});
        REQUIRE(got.size() == 2);
        CHECK(got[0].w == 65);
        CHECK(Span(got[0].qb, got[0].qe) == Span(0, 150));
        CHECK(got[1].w == 61);
        CHECK(!measured(got[1]));
    }
    SUBCASE("at most MEM_DROPPED_EXTEND_MAX; the next one counts against every region") {
        for (int n : {MEM_DROPPED_EXTEND_MAX - 1, MEM_DROPPED_EXTEND_MAX, MEM_DROPPED_EXTEND_MAX + 1}) {
            CAPTURE(n);
            std::vector<mem_dropped_t> d;
            for (int i = 0; i < n; ++i) d.push_back(elsewhere(200 - i));
            d.push_back(at(70, 80, 150));
            const auto got = f.run(d, {{0, 75}});
            REQUIRE(got.size() == (size_t) std::min(n, MEM_DROPPED_EXTEND_MAX) + 1);
            for (size_t i = 0; i + 1 < got.size(); ++i) CHECK(measured(got[i]));
            CHECK(measured(got.back()) == (n < MEM_DROPPED_EXTEND_MAX));
            CHECK(got.back().w == (n > MEM_DROPPED_EXTEND_MAX ? 200 - MEM_DROPPED_EXTEND_MAX : 70));
        }
    }
}

// Past MEM_DROPPED_EXTEND_MAX chains, the next one counts against every alignment, so a chain of the
// same weight need not be measured. The oracle measures each chain within the limit by itself and
// charges an alignment the heaviest that overlaps it, or the first chain past the limit.
TEST_CASE("chains tied with the first one past the limit are not measured, and no charge depends on it") {
    std::mt19937 rng(20270103);
    auto in = [&](int lo, int hi) { return lo + (int) (rng() % (unsigned) (hi - lo + 1)); };
    const size_t limit = MEM_DROPPED_EXTEND_MAX;
    // No chain reaches this region and all of them (36 bases and up) would lower its MAPQ, so each one
    // within the limit is worth measuring.
    const Region region(0, 50);
    auto measured_alone = [&](SpanFixture &f, const mem_dropped_t &c) {
        const auto got = f.run({c}, {region});
        REQUIRE(got.size() == 1);
        REQUIRE(got[0].qe > 0);
        return Span(got[0].qb, got[0].qe);
    };
    auto check = [&](SpanFixture &f, std::vector<mem_dropped_t> d) {
        const auto got = f.run(d, {region});
        std::sort(d.begin(), d.end(), [](const mem_dropped_t &x, const mem_dropped_t &y) { return x.w > y.w; });
        const int next = d.size() > limit ? d[limit].w : 0;
        size_t heavier = 0;
        while (heavier < d.size() && d[heavier].w > next) ++heavier;
        REQUIRE(got.size() == heavier + (next > 0));
        for (size_t i = 0; i < got.size(); ++i) CHECK((got[i].qe > 0) == (i < heavier));
        std::vector<Span> spans;
        for (size_t i = 0; i < std::min(d.size(), limit); ++i) spans.push_back(measured_alone(f, d[i]));
        bwa_tests::CappedList list(got);
        for (int i = 0; i < 40; ++i) {
            const int qb = i ? in(0, L - 30) : region.qb, qe = i ? in(qb + 20, L) : region.qe;
            int want = next;
            for (size_t j = 0; j < spans.size(); ++j)
                if (mem_qspan_overlap(spans[j].first, spans[j].second, qb, qe, f.opt->mask_level))
                    want = std::max(want, (int) d[j].w);
            CHECK(mem_capped_weight(list.get(), qb, qe, f.opt->mask_level) == want);
        }
        return heavier;
    };
    std::vector<int> under;       // nothing of the read's first 60 bases is at the chains' locus
    for (int i = 0; i < 60; ++i) under.push_back(i);
    // A chain of weight w on the read's locus, or off its diagonal on unrelated bases.
    auto chain = [&](int w) {
        const int qb = in(70, 120), shift = in(0, 1) ? 0 : 400;
        return mem_dropped_t{w, qb, in(qb + 20, L), -1, 300 + shift + qb, 0};
    };
    auto sized = [](mem_dropped_t c) { c.re = c.rb + (c.qe - c.qb); return c; };
    SUBCASE("fixed lists: heavier chains of distinct weights, then equal ones") {
        const int cases[][2] = {{0, 20}, {0, 21}, {0, 24}, {1, 19}, {1, 20}, {19, 1}, {19, 2}, {19, 5}, {20, 1}, {20, 4}, {21, 3}};
        for (const auto &c : cases) {
            CAPTURE(c[0]);
            CAPTURE(c[1]);
            SpanFixture f;
            f.mismatch(under);
            std::vector<mem_dropped_t> d;
            for (int i = 0; i < c[0]; ++i) d.push_back(sized(chain(60 - i)));
            for (int i = 0; i < c[1]; ++i) d.push_back(sized(chain(36)));
            check(f, d);
        }
    }
    SUBCASE("random lists") {
        int tied = 0;
        for (int trial = 0; trial < 150; ++trial) {
            CAPTURE(trial);
            SpanFixture f;
            f.mismatch(under);
            f.mismatch({in(80, 99), in(100, 119), in(120, 139)});
            std::vector<mem_dropped_t> d;
            const int levels = in(1, 30);
            for (int i = in(15, 40); i > 0; --i) d.push_back(sized(chain(36 + in(0, levels - 1))));
            const size_t n = d.size();
            tied += check(f, d) < std::min(n, limit);
        }
        CHECK(tied > 50);
    }
}

TEST_CASE("a chain that turns out longer than its seeds does not hide a lighter one") {
    // Regions [0, 60) and [82, 150). The 56-base chain's seeds [31, 87) share 29 bases with the
    // first, over half of its length; its alignment [31, 150) shares 29 of 60, under half. The
    // 50-base chain, seeded on [100, 150), covers the whole read.
    SpanFixture f;
    for (int i = 0; i < 31; ++i) f.ref[1300 + i] = meth_test::flip(f.read[i]);
    f.ref.replace(1331, L - 31, f.read.substr(31));
    const auto got = f.run({{56, 31, 87, -1, 1331, 1387}, {50, 100, 150, -1, 400, 450}}, {{0, 60}, {82, 150}});
    bwa_tests::CappedList list(got);
    CHECK(mem_capped_weight(list.get(), 82, 150, f.opt->mask_level) == 56);
    CHECK(mem_capped_weight(list.get(), 0, 60, f.opt->mask_level) == 50);
}

// The guarantee: an alignment is charged the heaviest dropped chain, whatever part of the read that
// chain covers, unless each chain heavier than its charge was measured and shown to align elsewhere.
// Alignments here are any query span, since mate rescue adds some after the list is made.
TEST_CASE("an alignment is spared only chains shown to align elsewhere on the read") {
    std::mt19937 rng(20270101);
    auto in = [&](int lo, int hi) { return lo + (int) (rng() % (unsigned) (hi - lo + 1)); };
    const float mask_levels[] = {.2f, .5f, .9f, 1.5f};   // at 1.5 no two spans overlap
    int spared = 0, charged = 0, unmeasured = 0;
    for (int trial = 0; trial < 200; ++trial) {
        CAPTURE(trial);
        SpanFixture f;
        f.ref = meth_test::random_bases(2 * CONTIG, trial + 1);
        f.read = f.ref.substr(300, L);
        f.opt->T = in(0, 1) ? 30 : 100;
        f.opt->mask_level = mask_levels[in(0, 3)];
        f.alt1 = in(0, 1);
        if (in(0, 1)) {
            f.opt->meth_mode = 1;
            mem_opt_fill_meth_mat(f.opt);
        }
        const int hyp = f.opt->meth_mode ? in(0, 1) : -1;
        std::vector<int> mm;
        for (int i = in(0, 20); i < L; i += in(6, 30)) mm.push_back(i);
        f.mismatch(mm);
        // Chains of distinct weights, on the read's locus or, off its diagonal, on random bases.
        std::vector<mem_dropped_t> d;
        for (int w = in(20, 150); w > 0 && d.size() < MEM_DROPPED_EXTEND_MAX + 2; w -= in(1, 20)) {
            const int qb = in(0, L - 30), qe = in(qb + 20, L), shift = in(0, 1) ? 0 : in(200, 400);
            d.push_back({w, qb, qe, hyp, 300 + shift + qb, 300 + shift + qe});
        }
        std::shuffle(d.begin(), d.end(), rng);
        std::vector<Span> spans;
        for (int i = 0; i < 12; ++i) {
            const int qb = in(0, L - 30);
            spans.push_back({qb, in(qb + 20, L)});
        }
        std::vector<Region> regions;
        for (int i = in(0, 3); i > 0; --i) regions.push_back({spans[i].first, spans[i].second, in(0, 1)});
        const auto got = f.run(d, regions);
        bwa_tests::CappedList list(got);
        std::map<int, Span> measured;
        for (const mem_capped_t &c : got) {
            if (c.qe > 0) measured[c.w] = Span(c.qb, c.qe);
            else ++unmeasured;
        }
        for (const Span &s : spans) {
            const int w = mem_capped_weight(list.get(), s.first, s.second, f.opt->mask_level);
            bool all = true;
            for (const mem_dropped_t &c : d) {
                if (c.w <= w) continue;
                all = false;
                REQUIRE(measured.count(c.w) == 1);
                const Span m = measured[c.w];
                CHECK(!mem_qspan_overlap(m.first, m.second, s.first, s.second, f.opt->mask_level));
                // The span is this chain's own, whatever else the read dropped.
                const auto alone = f.run({c}, regions);
                CHECK(m == Span(alone[0].qb, alone[0].qe));
            }
            ++(all ? charged : spared);
        }
    }
    CHECK(spared > 100);
    CHECK(charged > 100);
    CHECK(unmeasured > 50);
}

TEST_CASE("--meth extends with the chain's conversion matrix") {
    SpanFixture f;
    f.opt->meth_mode = 1;
    mem_opt_fill_meth_mat(f.opt);
    // A conversion every fourth base before the read's seeds. As mismatches they cost more than
    // the matches between them gain, so the extension stops before the first, at base 77.
    auto convert = [&](char from, char to) {
        for (int i = 4; i < 80; i += 4) {
            f.ref[300 + i] = from;
            f.ref[300 + i + 1] = 'A';      // never a CpG
            f.ref[300 + i - 1] = 'A';
            f.read.replace(i - 1, 3, std::string("A") + to + "A");
        }
    };
    SUBCASE("C to T, OT") {
        convert('C', 'T');
        CHECK(f.span(80, 150, {0, 75}, 1) == Span(0, 150));
        CHECK(f.span(80, 150, {0, 75}, 0) == Span(77, 150));
    }
    SUBCASE("G to A, OB") {
        convert('G', 'A');
        CHECK(f.span(80, 150, {0, 75}, 0) == Span(0, 150));
        CHECK(f.span(80, 150, {0, 75}, 1) == Span(77, 150));
    }
    SUBCASE("a reverse-strand chain frees the other conversion") {
        // The hypothesis names a conversion on the forward strand. A reverse-strand chain is
        // scored in the read's orientation, where that reads as the complement, so OB (G to A)
        // frees C to T here.
        convert('C', 'T');
        f.ref = meth_test::revcomp(f.ref);
        const int64_t rb = 2 * CONTIG + 300;
        CHECK(f.span({70, 80, 150, 0, rb + 80, rb + 150}, {0, 75}) == Span(0, 150));
        CHECK(f.span({70, 80, 150, 1, rb + 80, rb + 150}, {0, 75}) == Span(77, 150));
    }
    SUBCASE("--meth-context cpg frees C to T in a CpG only") {
        f.opt->meth_context = METH_CTX_CPG;
        mem_opt_fill_meth_mat(f.opt);
        convert('C', 'T');
        CHECK(f.span(80, 150, {0, 75}, 1) == Span(77, 150));
        for (int i = 4; i < 80; i += 4) f.ref[300 + i + 1] = f.read[i + 1] = 'G';
        CHECK(f.span(80, 150, {0, 75}, 1) == Span(0, 150));
    }
}

}
