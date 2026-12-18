// test/unit/test_global_cert_band.cpp
//
// Gate for bwa_global_cert_band (src/cigar_cert.cpp): ksw_global2 must return the same
// score and CIGAR at the certified band kc as at any wider band, and for two
// equal-length sequences at kc == 0 the result must be the ungapped alignment.
// That is what lets bwa_gen_cigar3 run the CIGAR DP at min(w, kc) (or skip it at
// 0), and, for unequal lengths, at min(w, max(kc, |tlen - qlen| + 3)). The first
// three cases below cover equal lengths; the next four cover unequal ones (band
// equivalence, the bwa_gen_cigar3 integration on both strands, exact values, and
// the int32 wavefront kernel at a narrowed band); the last four cover the
// certified diagonal (bwa_global_diag_certified, below).
//
// Pairs are equal-length targets and queries built from a random target with
// substitutions, N bases and balanced indel pairs (a deletion and an insertion
// elsewhere, so the lengths stay equal and gapped alignments do occur), scored
// with the default, random symmetric and random asymmetric matrices (an
// off-diagonal cell raised to the match score, as --meth does, or above it, so
// the bound must use the matrix's largest entry, not the match score) and random,
// independently drawn (so asymmetric) gap penalties. Each pair is aligned at
// several bands w, up to the full width; the result at every w must stay within
// kc of the diagonal and score at least the ungapped alignment, and whenever
// kc < w the result at kc (both the dispatched kernel and the scalar reference)
// must equal the result at w. The test also checks that it reaches certified
// bands below w, bands of 1 and 2 (below the wavefront kernels' floor), kc == 0,
// gapped optimal alignments at a narrowed band, and (on tiers that have one) the
// SIMD wavefront kernel at a narrowed band. A second case runs bwa_gen_cigar3
// itself on a packed reference, on both strands, against ksw_global2 at the band
// it computed before the certificate, checking score, CIGAR, NM and MD. A third
// pins the certificate's exact values and the scorings it declines.
//
// The unequal-length cases build the query from the reference with indels whose
// net length change is d = tlen - qlen (one run or two of the same kind, plus
// sometimes a balanced pair, so optima that leave the corridor between the two
// diagonals occur), under the same scorings. The result at every band must stay
// within kc - |d| of the corridor, and the result at max(kc, |d| + 3) (and, on the
// scalar reference, at kc itself) must equal the result at any wider band. The
// integration case checks bwa_gen_cigar3 on both strands for both gap kinds,
// including, through its -v 4 trace, that it really ran at the narrowed band.
// Exact values cover asymmetric gap opens and gaps at either end, and a case
// with a large match score drives the int32 wavefront kernel at a narrowed band.
//
// The certified diagonal: at equal lengths and kc > 0, bwa_gen_cigar3 (and
// bwa_gen_cigar4 at m = 7) still emits the ungapped alignment with no DP when
// bwa_global_diag_certified proves no path beats the diagonal (the tie bound, or
// the excursion scan for kc <= 16). Its cases check every certified pair against
// ksw_global2 and the scalar reference at bands of 1, a random width and the full
// length, on the 5-letter alphabet and on CpG-labelled references with the
// 7-letter matrices (conversion cells at, and above, the match score), with
// floors on how many pairs only the scan certified; pin a gapped path that only
// ties the diagonal (certified, and ksw_global2 keeps the diagonal at the scalar
// banded path, the int16 wavefront and the full width) and one that beats it by a
// point per gap open (not certified); pin the scan's own boundary (a scan-decided
// pair a gapped path beats by exactly 1 is declined, an exact tie is certified)
// and check short scan-decided pairs against an exhaustive gapped DP; pin the
// 2^20 gap-cost guard and the scan's cut-over at a band of 16. The second case
// above observes, from the -v 4 trace, that bwa_gen_cigar3 skips the DP for
// certified diagonals, and floors that path on both strands.

#include <algorithm>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <unistd.h>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"
#include "cigar_band_trace.h"
#include "stderr_capture.h"
#include "temp_dir.h"

#include "bntseq.h"   // _set_pac
#include "bwa.h"
#include "ksw.h"

namespace {

using bwa_tests::BandTrace;

struct G2 {
    int score = 0, n_cigar = 0;
    std::vector<uint32_t> cigar;
    bool operator==(const G2 &o) const { return score == o.score && n_cigar == o.n_cigar && cigar == o.cigar; }
};

extern "C" {
using Ksw2Fn = int (*)(int, const uint8_t *, int, const uint8_t *, int, const int8_t *, int, int,
                       int, int, int, int *, uint32_t **);
}

G2 run(Ksw2Fn fn, const std::vector<uint8_t> &q, const std::vector<uint8_t> &t, const int8_t *mat,
       int o_del, int e_del, int o_ins, int e_ins, int w, int m = 5)
{
    G2 r;
    uint32_t *cig = nullptr;
    r.score = fn((int) q.size(), q.data(), (int) t.size(), t.data(), m, mat, o_del, e_del, o_ins, e_ins,
                 w, &r.n_cigar, &cig);
    r.cigar.assign(cig, cig + r.n_cigar);
    free(cig);
    return r;
}

// Largest distance from the diagonal of any cell on the CIGAR's path.
int max_offset(const G2 &r)
{
    int off = 0, mx = 0;
    for (uint32_t c : r.cigar) {
        const int op = c & 0xf, len = (int) (c >> 4);
        if (op == 1) off += len; else if (op == 2) off -= len;
        mx = std::max(mx, std::abs(off));
    }
    return mx;
}

int ungapped_score(const int8_t *mat, const std::vector<uint8_t> &q, const std::vector<uint8_t> &t)
{
    int su = 0;
    for (size_t i = 0; i < q.size(); ++i) su += mat[t[i] * 5 + q[i]];
    return su;
}

// NM and MD of a CIGAR over the query and reference as bwa_gen_cigar3 sees them (after its
// reverse-strand reversal), following its documented contract: MD lists every literal
// mismatch, NM counts those (or, with nm_from_mat, those the matrix penalises) plus the gap
// lengths, and a deletion at either end is neither listed nor counted.
void nm_md(const G2 &r, const std::vector<uint8_t> &q, const std::vector<uint8_t> &t, bool rev,
           const int8_t *mat, int nm_from_mat, int *nm, std::string *md)
{
    const char *base = rev ? "TGCAN" : "ACGTN";
    int x = 0, y = 0, u = 0, n_mm = 0, n_gap = 0;
    md->clear();
    for (int k = 0; k < r.n_cigar; ++k) {
        const int op = r.cigar[k] & 0xf, len = (int) (r.cigar[k] >> 4);
        if (op == 0) {
            for (int i = 0; i < len; ++i) {
                if (q[x + i] != t[y + i]) {
                    *md += std::to_string(u) + base[t[y + i]];
                    u = 0;
                    n_mm += nm_from_mat ? (mat[t[y + i] * 5 + q[x + i]] < 0) : 1;
                } else ++u;
            }
            x += len; y += len;
        } else if (op == 2) {
            if (k > 0 && k < r.n_cigar - 1) {
                *md += std::to_string(u) + "^";
                for (int i = 0; i < len; ++i) *md += base[t[y + i]];
                u = 0; n_gap += len;
            }
            y += len;
        } else if (op == 1) x += len, n_gap += len;
    }
    *md += std::to_string(u);
    *nm = n_mm + n_gap;
}

} // namespace

TEST_CASE("bwa_global_cert_band: ksw_global2 at the certified band equals the wide band"
          * doctest::test_suite("unit/cigar")) {
    std::mt19937_64 g(0xC1A5B4ull);
    auto below = [&](int n) { return (int) (g() % (uint64_t) n); };
    auto unif = [&]() { return (g() >> 11) * (1.0 / 9007199254740992.0); };
    long checked = 0, narrowed = 0, k0 = 0, k12 = 0, gapped = 0, ungapped_dp = 0;
    unsigned long wave_narrow = 0, wave16_narrow = 0;   // wavefront-kernel runs at a narrowed band
    for (int it = 0; it < 2000; ++it) {
        // scoring
        int a = 1, b = 4, o_del = 6, e_del = 1, o_ins = 6, e_ins = 1;
        const int mode = it % 3;
        if (mode > 0) {
            a = 1 + below(3); b = 1 + below(6);
            o_del = below(9); e_del = 1 + below(3); o_ins = below(9); e_ins = 1 + below(3);
        }
        int8_t mat[25];
        bwa_fill_scmat(a, b, mat);
        if (mode == 2) {   // an off-diagonal cell at the match score, or above it
            const int r = below(4), c = (r + 1 + below(3)) & 3;
            mat[r * 5 + c] = (int8_t) (a + (it % 2 ? 0 : 1 + below(2)));
        }
        // an equal-length pair
        const int n = 20 + below(180);
        std::vector<uint8_t> t(n), q;
        for (auto &c : t) c = unif() < 0.02 ? 4 : (uint8_t) below(4);
        const double sub = unif() * 0.12;
        for (int i = 0; i < n; ++i) q.push_back(unif() < sub ? (uint8_t) ((t[i] + 1 + below(3)) & 3) : t[i]);
        for (auto &c : q) if (unif() < 0.01) c = 4;   // N in the query too
        const int npairs = below(3);
        for (int k = 0; k < npairs; ++k) {   // delete a run, insert a run of the same length elsewhere
            const int len = 1 + below(4), p = below(n - len), s = below(n - len);
            q.erase(q.begin() + p, q.begin() + p + len);
            for (int x = 0; x < len; ++x) q.insert(q.begin() + s, (uint8_t) below(4));
        }
        REQUIRE((int) q.size() == n);
        const int kc = bwa_global_cert_band(mat, o_del, e_del, o_ins, e_ins, n, q.data(), n, t.data());
        REQUIRE(kc >= 0);
        const int su = ungapped_score(mat, q, t);
        for (int w : {3, 1 + below(12), 8 + below(40), n}) {   // n: the full width
            const G2 wide = run(ksw_global2, q, t, mat, o_del, e_del, o_ins, e_ins, w);
            ++checked;
            // the certificate itself: the result at any band stays within kc of the diagonal
            CHECK(wide.score >= su);
            CHECK(max_offset(wide) <= kc);
            if (kc >= w) continue;
            ++narrowed;
            if (kc == 0) {
                ++k0;
                CHECK(wide.score == su);
                REQUIRE(wide.n_cigar == 1);
                CHECK(wide.cigar[0] == ((uint32_t) n << 4 | 0));
                continue;
            }
            if (kc < 3) ++k12;
            if (wide.n_cigar == 1) ++ungapped_dp; else ++gapped;
            const unsigned long wv = ksw_g2_wave_exec_count(), wv16 = ksw_g2_wave16_exec_count();
            const G2 cert = run(ksw_global2, q, t, mat, o_del, e_del, o_ins, e_ins, kc);
            wave_narrow += ksw_g2_wave_exec_count() - wv;
            wave16_narrow += ksw_g2_wave16_exec_count() - wv16;
            const G2 cert_ref = run(ksw_global2_scalar_ref, q, t, mat, o_del, e_del, o_ins, e_ins, kc);
            CHECK(cert == wide);
            CHECK(cert_ref == wide);
        }
    }
    MESSAGE("checked=" << checked << " narrowed=" << narrowed << " k0=" << k0 << " k12=" << k12
            << " gapped=" << gapped << " ungapped_dp=" << ungapped_dp
            << " wave_at_narrowed_band=" << wave_narrow << " wave16_at_narrowed_band=" << wave16_narrow);
    // the cases the test is for all occur
    CHECK(narrowed > checked / 4);
    CHECK(k0 > 100);
    CHECK(k12 > 100);           // bands below the wavefront kernels' floor, scalar only
    CHECK(gapped > 100);        // gapped optima compared at a narrowed band
    CHECK(ungapped_dp > 100);   // ungapped optima that still needed a band > 0
    if (ksw_g2_wave_wmin() > 0 || ksw_g2_wave16_wmin() > 0) CHECK(wave_narrow > 0);
    if (ksw_g2_wave16_wmin() > 0) CHECK(wave16_narrow > 0);
}

TEST_CASE("bwa_global_cert_band: bwa_gen_cigar3 matches ksw_global2 at its uncertified band"
          * doctest::test_suite("unit/cigar")) {
    // The integration: bwa_gen_cigar3 fetches the region from a packed reference (both
    // strands), applies the certificate (or the no-DP path at kc == 0, or at a band above 0
    // when bwa_global_diag_certified holds; each path is floored below) and must return the
    // score and CIGAR ksw_global2 gives at the band bwa_gen_cigar3 used before the
    // certificate, and the NM and MD those imply. Also exercised: --meth-like asymmetric
    // matrices with nm_from_mat, N bases in the read, a zero band (w_ == 0) and the
    // score-only call (n_cigar == NULL) the hit-merge test makes.
    std::mt19937_64 g(0x5EEDC16ull);
    BandTrace trace;
    auto below = [&](int n) { return (int) (g() % (uint64_t) n); };
    const int L = 20000;
    std::vector<uint8_t> ref(L), pac(L / 4 + 64, 0);
    for (int i = 0; i < L; ++i) { ref[i] = (uint8_t) below(4); _set_pac(pac.data(), i, ref[i]); }
    long checked = 0, k0[2] = {0, 0}, narrowed[2] = {0, 0}, diag_kc[2] = {0, 0};
    for (int it = 0; it < 2000; ++it) {
        int a = 1, b = 4, o_del = 6, e_del = 1, o_ins = 6, e_ins = 1;
        const int mode = it % 3;
        if (mode > 0) { a = 1 + below(3); b = 1 + below(6); o_del = below(9); e_del = 1 + below(3); o_ins = below(9); e_ins = 1 + below(3); }
        int8_t mat[25];
        bwa_fill_scmat(a, b, mat);
        int nm_from_mat = 0;
        if (mode == 2) {   // a --meth-like conversion cell (scored as a match, or 0), NM from the matrix
            const int r = below(4), c = (r + 1 + below(3)) & 3;
            mat[r * 5 + c] = (int8_t) (below(2) ? a : 0);
            nm_from_mat = 1;
        }
        const int n = 30 + below(170), rb = below(L - n - 1);
        // Forward strand: the read matches the region. Reverse strand (rb >= l_pac): it matches
        // the reverse complement; bwa_gen_cigar3 fetches that and reverses both sequences, so
        // ksw_global2 sees the reversed read against the complemented forward region.
        const bool rev = it % 2;
        std::vector<uint8_t> q(ref.begin() + rb, ref.begin() + rb + n);
        if (rev) {
            std::reverse(q.begin(), q.end());
            for (auto &c : q) c = (uint8_t) (3 - c);
        }
        for (int k = 0, nm = below(12); k < nm; ++k) q[below(n)] = (uint8_t) below(4);
        for (int k = 0, nn = below(3); k < nn; ++k) q[below(n)] = 4;   // N in the read
        if (below(2)) {   // a balanced indel pair
            const int len = 1 + below(3), p = below(n - len), s = below(n - len);
            q.erase(q.begin() + p, q.begin() + p + len);
            for (int x = 0; x < len; ++x) q.insert(q.begin() + s, (uint8_t) below(4));
        }
        const int w_ = it % 50 == 7 ? 0 : 1 + below(100);
        // The band bwa_gen_cigar3 computes before the certificate (its formula in bwa.cpp, at
        // equal lengths; keep in sync).
        int max_ins = (int) ((double) (((n + 1) >> 1) * mat[0] - o_ins) / e_ins + 1.);
        int max_del = (int) ((double) (((n + 1) >> 1) * mat[0] - o_del) / e_del + 1.);
        int max_gap = max_ins > max_del ? max_ins : max_del;
        max_gap = max_gap > 1 ? max_gap : 1;
        int w = (max_gap + 1) >> 1;
        w = w < w_ ? w : w_;
        w = w > 3 ? w : 3;
        std::vector<uint8_t> tw(ref.begin() + rb, ref.begin() + rb + n), qw = q, qb = q;
        if (rev) {
            for (auto &c : tw) c = (uint8_t) (3 - c);
            std::reverse(qw.begin(), qw.end());
        }
        G2 want;
        if (w_ == 0) {   // a zero band is emitted ungapped with no DP, as before the certificate
            want.score = ungapped_score(mat, qw, tw);
            want.n_cigar = 1;
            want.cigar.assign(1, (uint32_t) n << 4 | 0);
        } else {
            want = run(ksw_global2, qw, tw, mat, o_del, e_del, o_ins, e_ins, w);
        }
        int want_nm = 0;
        std::string want_md;
        nm_md(want, qw, tw, rev, mat, nm_from_mat, &want_nm, &want_md);

        int score = 0, n_cigar = 0, NM = 0;
        const int64_t qrb = rev ? 2 * (int64_t) L - (rb + n) : rb;
        // the path bwa_gen_cigar3 should take: no DP at a zero band, a zero certified band or a
        // certified diagonal, else the DP at the certified band when narrower. (Recomputed with
        // the functions under test; got == want below, with want from the wider pre-certificate
        // band, is the independent check.)
        const int kc = bwa_global_cert_band(mat, o_del, e_del, o_ins, e_ins, n, qw.data(), n, tw.data());
        const bool diag = w_ > 0 && kc > 0 && bwa_global_diag_certified(mat, 5, o_del, e_del, o_ins, e_ins, n, qw.data(), tw.data());
        const bool no_dp = w_ == 0 || kc == 0 || diag;
        uint32_t *cig = nullptr;
        auto call = [&] {
            cig = bwa_gen_cigar3(mat, o_del, e_del, o_ins, e_ins, w_, L, pac.data(), n, qb.data(),
                                 qrb, qrb + n, &score, &n_cigar, &NM, nm_from_mat);
        };
        // the path it took, from its -v 4 trace: every certified diagonal and one call in four
        // otherwise (the trace costs file I/O per call)
        const bool observe = diag || it % 4 == 0;
        int used = -2;
        if (observe) used = trace.band(call); else call();
        CAPTURE(it); CAPTURE(rev); CAPTURE(kc); CAPTURE(w);
        REQUIRE(cig != nullptr);
        if (observe) CHECK(used == (no_dp ? -1 : kc > 0 && kc < w ? kc : w));
        G2 got;
        got.score = score; got.n_cigar = n_cigar; got.cigar.assign(cig, cig + n_cigar);
        const std::string got_md((const char *) (cig + n_cigar));
        free(cig);
        CHECK(got == want);
        CHECK(NM == want_nm);
        CHECK(got_md == want_md);
        CHECK(qb == q);   // the read is restored after the reverse-strand reversal

        // the score-only call (mem_patch_reg's shape): same score, no CIGAR
        int score_only = 0;
        uint32_t *none = bwa_gen_cigar3(mat, o_del, e_del, o_ins, e_ins, w_, L, pac.data(), n, qb.data(),
                                        qrb, qrb + n, &score_only, nullptr, nullptr, nm_from_mat);
        CHECK(none == nullptr);
        CHECK(score_only == want.score);

        ++checked;
        if (w_ > 0) { if (kc == 0) ++k0[rev]; else if (kc > 0 && kc < w) ++narrowed[rev]; }
        if (w_ > 0 && kc > 0 && used == -1) ++diag_kc[rev];   // what bwa_gen_cigar3 did, not the hook
    }
    MESSAGE("checked=" << checked << " k0(fwd,rev)=" << k0[0] << "," << k0[1]
            << " narrowed(fwd,rev)=" << narrowed[0] << "," << narrowed[1]
            << " diag_certified_kc>0(fwd,rev)=" << diag_kc[0] << "," << diag_kc[1]);
    for (int s = 0; s < 2; ++s) {   // both strands reach the zero and the narrowed band
        CHECK(k0[s] > 50);
        CHECK(narrowed[s] > 50);
        CHECK(diag_kc[s] > 100);    // and the certified diagonal at a band above 0
    }
}

// BandTrace itself: the band from a dump, -1 with no dump, and a failed test (not -1) when the DP
// ran but skipped its dump, which would otherwise pass for the no-DP path.
TEST_CASE("BandTrace: reads the dumped band, and -1 when nothing is dumped"
          * doctest::test_suite("unit/cigar"))
{
    BandTrace trace;
    CHECK(trace.band([] { fprintf(stderr, "* Global bandwidth: 17\n* Global ref:   ACGT\n"); }) == 17);
    CHECK(trace.band([] {}) == -1);
}

TEST_CASE("BandTrace: a skipped dump fails the observation"
          * doctest::test_suite("unit/cigar") * doctest::should_fail())
{
    BandTrace trace;
    trace.band([] { fprintf(stderr, "* Global alignment dump skipped: out of memory\n"); });
}

TEST_CASE("bwa_global_cert_band: exact values, and the scorings it declines"
          * doctest::test_suite("unit/cigar")) {
    int8_t mat[25];
    bwa_fill_scmat(1, 4, mat);   // a = 1, b = 4
    const int n = 100;
    std::vector<uint8_t> t(n), q;
    for (int i = 0; i < n; ++i) t[i] = (uint8_t) (i * 7 % 4);
    // With -O 6 -E 1 on both sides the slope is a + e_ins + e_del = 3 and the numerator is
    // a*n - 12 - su = 5*mm - 12 for mm mismatches, so kc = floor((5*mm - 12) / 3), or 0.
    const int expect[] = {0, 0, 0, 1, 2, 4, 6, 7, 9};
    for (int mm = 0; mm <= 8; ++mm) {
        q = t;
        for (int k = 0; k < mm; ++k) q[k * 11] = (uint8_t) ((t[k * 11] + 1) & 3);
        CHECK(bwa_global_cert_band(mat, 6, 1, 6, 1, n, q.data(), n, t.data()) == expect[mm]);
    }
    q = t;
    // a negative gap open: the bound does not hold, so no certificate
    CHECK(bwa_global_cert_band(mat, -1, 1, 6, 1, n, q.data(), n, t.data()) == -1);
    CHECK(bwa_global_cert_band(mat, 6, 1, -1, 1, n, q.data(), n, t.data()) == -1);
    // amax + e_ins + e_del <= 0
    CHECK(bwa_global_cert_band(mat, 6, -1, 6, 0, n, q.data(), n, t.data()) == -1);
    int8_t neg[25];
    for (auto &v : neg) v = -1;
    CHECK(bwa_global_cert_band(neg, 6, 0, 6, 1, n, q.data(), n, t.data()) == -1);
    // zero opens are fine
    CHECK(bwa_global_cert_band(mat, 0, 1, 0, 1, n, q.data(), n, t.data()) == 0);
}

namespace {

// The band bwa_gen_cigar3 computes before the certificate (its formula in bwa.cpp; keep in
// sync), for a query of length n and a reference region of length m.
int pre_cert_band(const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins, int n, int m, int w_)
{
    const int dl = std::abs(m - n);
    int max_ins = (int) ((double) (((n + 1) >> 1) * mat[0] - o_ins) / e_ins + 1.);
    int max_del = (int) ((double) (((n + 1) >> 1) * mat[0] - o_del) / e_del + 1.);
    int max_gap = max_ins > max_del ? max_ins : max_del;
    max_gap = max_gap > 1 ? max_gap : 1;
    int w = (max_gap + dl + 1) >> 1;
    w = w < w_ ? w : w_;
    return w > dl + 3 ? w : dl + 3;
}

// A random edit of t: substitutions, N bases, and indels whose net length change is dl (an
// extra balanced pair sometimes, so alignments with both an insertion and a deletion occur).
std::vector<uint8_t> edit_unequal(std::mt19937_64 &g, const std::vector<uint8_t> &t, int dl, double sub)
{
    auto below = [&](int n) { return (int) (g() % (uint64_t) n); };
    auto unif = [&]() { return (g() >> 11) * (1.0 / 9007199254740992.0); };
    const int n = (int) t.size();
    std::vector<uint8_t> q;
    for (int i = 0; i < n; ++i) q.push_back(unif() < sub ? (uint8_t) ((t[i] + 1 + below(3)) & 3) : t[i]);
    for (auto &c : q) if (unif() < 0.01) c = 4;
    // the net change: one run, or split into two runs of the same kind
    const int runs = std::abs(dl) > 1 && below(3) == 0 ? 2 : 1;
    for (int r = 0, left = std::abs(dl); r < runs; ++r) {
        const int len = r + 1 == runs ? left : 1 + below(left - 1);
        left -= len;
        if (dl > 0) {   // the reference is longer: delete from the query
            const int p = below((int) q.size() - len);
            q.erase(q.begin() + p, q.begin() + p + len);
        } else {
            const int p = below((int) q.size() + 1);   // at the end too
            for (int x = 0; x < len; ++x) q.insert(q.begin() + p, (uint8_t) below(4));
        }
    }
    if (below(3) == 0) {   // a balanced indel pair on top
        const int len = 1 + below(3), p = below((int) q.size() - len), s = below((int) q.size() - len);
        q.erase(q.begin() + p, q.begin() + p + len);
        for (int x = 0; x < len; ++x) q.insert(q.begin() + s, (uint8_t) below(4));
    }
    return q;
}

// Largest excursion of a CIGAR's path beyond the corridor between the diagonal and the end
// diagonal (offsets query - reference in [min(0,-dl), max(0,-dl)], dl = tlen - qlen).
int corridor_excursion(const G2 &r, int dl)
{
    const int lo = std::min(0, -dl), hi = std::max(0, -dl);
    int off = 0, mx = 0;
    for (uint32_t c : r.cigar) {
        const int op = c & 0xf, len = (int) (c >> 4);
        if (op == 1) off += len; else if (op == 2) off -= len;
        mx = std::max(mx, std::max(lo - off, off - hi));
    }
    return mx;
}

} // namespace

TEST_CASE("bwa_global_cert_band: unequal lengths, ksw_global2 at the certified band equals the wide band"
          * doctest::test_suite("unit/cigar")) {
    std::mt19937_64 g(0xD17A5Cull);
    auto below = [&](int n) { return (int) (g() % (uint64_t) n); };
    auto unif = [&]() { return (g() >> 11) * (1.0 / 9007199254740992.0); };
    long checked = 0, narrowed[2] = {0, 0}, both_kinds = 0, tight = 0;
    unsigned long wave_narrow = 0, wave16_narrow = 0;
    for (int it = 0; it < 1000; ++it) {
        int a = 1, b = 4, o_del = 6, e_del = 1, o_ins = 6, e_ins = 1;
        const int mode = it % 3;
        if (mode > 0) {
            a = 1 + below(3); b = 1 + below(6);
            o_del = below(9); e_del = 1 + below(3); o_ins = below(9); e_ins = 1 + below(3);
        }
        int8_t mat[25];
        bwa_fill_scmat(a, b, mat);
        if (mode == 2) {   // an off-diagonal cell at the match score, or above it
            const int r = below(4), c = (r + 1 + below(3)) & 3;
            mat[r * 5 + c] = (int8_t) (a + (it % 2 ? 0 : 1 + below(2)));
        }
        const int m = 30 + below(170);
        int dl = std::min(1 + (below(4) == 0 ? below(30) : below(6)), m - 20);   // query >= 20 bases
        if (it % 2) dl = -dl;   // dl = tlen - qlen: > 0 the reference is longer, < 0 the query
        std::vector<uint8_t> t(m);
        for (auto &c : t) c = unif() < 0.02 ? 4 : (uint8_t) below(4);
        const std::vector<uint8_t> q = edit_unequal(g, t, dl, unif() * 0.12);
        const int n = (int) q.size();
        REQUIRE(m - n == dl);
        const int kc = bwa_global_cert_band(mat, o_del, e_del, o_ins, e_ins, n, q.data(), m, t.data());
        REQUIRE(kc >= std::abs(dl));
        // Independent of the implementation: the best single-gap alignment by brute force over
        // every gap position, and kc from the proof's U0 and slope.
        int amax = mat[0];
        for (int k = 1; k < 25; ++k) amax = std::max(amax, (int) mat[k]);
        const int L = std::min(n, m), ad = std::abs(dl);
        long s_lb = -(1L << 60);
        for (int p = 0; p <= L; ++p) {
            long s = 0;
            for (int k = 0; k < L; ++k)
                s += k < p ? mat[t[k] * 5 + q[k]] : dl > 0 ? mat[t[k + ad] * 5 + q[k]] : mat[t[k] * 5 + q[k + ad]];
            s_lb = std::max(s_lb, s);
        }
        s_lb -= dl > 0 ? o_del + (long) e_del * ad : o_ins + (long) e_ins * ad;
        const long U0 = (long) amax * L - o_ins - o_del - (long) e_ins * std::max(0, -dl) - (long) e_del * std::max(0, dl);
        CHECK(kc == ad + (U0 < s_lb ? 0 : (U0 - s_lb) / (amax + e_ins + e_del)));
        const int floor_w = std::abs(dl) + 3, kw = std::max(kc, floor_w);
        for (int w : {floor_w, floor_w + below(12), floor_w + 8 + below(40), std::max(n, m)}) {
            const G2 wide = run(ksw_global2, q, t, mat, o_del, e_del, o_ins, e_ins, w);
            ++checked;
            CHECK(wide.score >= s_lb);   // the lower bound is a real alignment inside every band
            // the certificate: the result at any band stays within kc - |dl| of the corridor
            CHECK(corridor_excursion(wide, dl) <= kc - std::abs(dl));
            if (corridor_excursion(wide, dl) > 0) ++both_kinds;
            if (kw >= w) continue;
            ++narrowed[dl > 0];
            const unsigned long wv = ksw_g2_wave_exec_count(), wv16 = ksw_g2_wave16_exec_count();
            const G2 cert = run(ksw_global2, q, t, mat, o_del, e_del, o_ins, e_ins, kw);
            wave_narrow += ksw_g2_wave_exec_count() - wv;
            wave16_narrow += ksw_g2_wave16_exec_count() - wv16;
            CHECK(cert == wide);
            CHECK(run(ksw_global2_scalar_ref, q, t, mat, o_del, e_del, o_ins, e_ins, kw) == wide);
            if (kc < floor_w) {   // below the floor (scalar only; production keeps the floor)
                ++tight;
                CHECK(run(ksw_global2_scalar_ref, q, t, mat, o_del, e_del, o_ins, e_ins, kc) == wide);
            }
        }
    }
    MESSAGE("checked=" << checked << " narrowed(ins,del)=" << narrowed[0] << "," << narrowed[1]
            << " off_corridor=" << both_kinds << " below_floor=" << tight
            << " wave_at_narrowed_band=" << wave_narrow << " wave16_at_narrowed_band=" << wave16_narrow);
    for (int s = 0; s < 2; ++s) CHECK(narrowed[s] > checked / 8);   // both gap kinds narrow
    CHECK(both_kinds > 100);   // optima that leave the corridor (an insertion and a deletion)
    CHECK(tight > 100);
    if (ksw_g2_wave_wmin() > 0 || ksw_g2_wave16_wmin() > 0) CHECK(wave_narrow > 0);
    if (ksw_g2_wave16_wmin() > 0) CHECK(wave16_narrow > 0);
}

TEST_CASE("bwa_global_cert_band: unequal lengths, bwa_gen_cigar3 matches ksw_global2 at its uncertified band"
          * doctest::test_suite("unit/cigar")) {
    // As the equal-length integration case, with reference regions longer or shorter than
    // the read: both strands, --meth-like matrices with nm_from_mat, N in the read, and the
    // score-only call.
    std::mt19937_64 g(0xA11C16ull);
    BandTrace trace;
    auto below = [&](int n) { return (int) (g() % (uint64_t) n); };
    const int L = 20000;
    std::vector<uint8_t> ref(L), pac(L / 4 + 64, 0);
    for (int i = 0; i < L; ++i) { ref[i] = (uint8_t) below(4); _set_pac(pac.data(), i, ref[i]); }
    long checked = 0, narrowed[2][2] = {{0, 0}, {0, 0}};   // [strand][reference longer]
    for (int it = 0; it < 1000; ++it) {
        int a = 1, b = 4, o_del = 6, e_del = 1, o_ins = 6, e_ins = 1;
        const int mode = it % 3;
        if (mode > 0) { a = 1 + below(3); b = 1 + below(6); o_del = below(9); e_del = 1 + below(3); o_ins = below(9); e_ins = 1 + below(3); }
        int8_t mat[25];
        bwa_fill_scmat(a, b, mat);
        int nm_from_mat = 0;
        if (mode == 2) {
            const int r = below(4), c = (r + 1 + below(3)) & 3;
            mat[r * 5 + c] = (int8_t) (below(2) ? a : 0);
            nm_from_mat = 1;
        }
        const int m = 30 + below(170), rb = below(L - m - 1);
        int dl = 1 + (below(4) == 0 ? below(20) : below(5));
        if ((it >> 1) % 2) dl = -dl;
        const bool rev = it % 2;
        // the read, as sequenced: edits of the region (forward) or of its reverse complement
        std::vector<uint8_t> tw(ref.begin() + rb, ref.begin() + rb + m);
        std::vector<uint8_t> src = tw;
        if (rev) {
            std::reverse(src.begin(), src.end());
            for (auto &c : src) c = (uint8_t) (3 - c);
        }
        const std::vector<uint8_t> q = edit_unequal(g, src, dl, (g() % 1000) * 0.00008);
        const int n = (int) q.size();
        const int w_ = 1 + below(100);
        // what ksw_global2 sees: on the reverse strand both sequences reversed
        std::vector<uint8_t> qw = q, qb = q;
        if (rev) {
            for (auto &c : tw) c = (uint8_t) (3 - c);
            std::reverse(qw.begin(), qw.end());
        }
        const int w = pre_cert_band(mat, o_del, e_del, o_ins, e_ins, n, m, w_);
        const G2 want = run(ksw_global2, qw, tw, mat, o_del, e_del, o_ins, e_ins, w);
        int want_nm = 0;
        std::string want_md;
        nm_md(want, qw, tw, rev, mat, nm_from_mat, &want_nm, &want_md);

        int score = 0, n_cigar = 0, NM = 0;
        const int64_t qrb = rev ? 2 * (int64_t) L - (rb + m) : rb;
        uint32_t *cig = nullptr;
        const int used = trace.band([&] {
            cig = bwa_gen_cigar3(mat, o_del, e_del, o_ins, e_ins, w_, L, pac.data(), n, qb.data(),
                                 qrb, qrb + m, &score, &n_cigar, &NM, nm_from_mat);
        });
        REQUIRE(cig != nullptr);
        // the band it ran at: the certified one (never below the |dl| + 3 floor) when narrower.
        // (Recomputed with the function under test; got == want below, with want from the
        // wider pre-certificate band, is the independent check.)
        const int kc = bwa_global_cert_band(mat, o_del, e_del, o_ins, e_ins, n, qw.data(), m, tw.data());
        const int kw = std::max(kc, std::abs(dl) + 3);
        CHECK(used == (kc >= 0 && kw < w ? kw : w));
        if (used < w) ++narrowed[rev][dl > 0];
        G2 got;
        got.score = score; got.n_cigar = n_cigar; got.cigar.assign(cig, cig + n_cigar);
        const std::string got_md((const char *) (cig + n_cigar));
        free(cig);
        CHECK(got == want);
        CHECK(NM == want_nm);
        CHECK(got_md == want_md);
        CHECK(qb == q);

        int score_only = 0;
        uint32_t *none = bwa_gen_cigar3(mat, o_del, e_del, o_ins, e_ins, w_, L, pac.data(), n, qb.data(),
                                        qrb, qrb + m, &score_only, nullptr, nullptr, nm_from_mat);
        CHECK(none == nullptr);
        CHECK(score_only == want.score);
        ++checked;
    }
    MESSAGE("checked=" << checked << " narrowed[fwd](ins,del)=" << narrowed[0][0] << "," << narrowed[0][1]
            << " narrowed[rev](ins,del)=" << narrowed[1][0] << "," << narrowed[1][1]);
    for (int s = 0; s < 2; ++s)
        for (int k = 0; k < 2; ++k) CHECK(narrowed[s][k] > 50);   // both strands, both gap kinds
}

TEST_CASE("bwa_global_cert_band: unequal lengths, exact values"
          * doctest::test_suite("unit/cigar")) {
    int8_t mat[25];
    bwa_fill_scmat(1, 4, mat);   // a = 1, b = 4
    const int n = 100;
    std::vector<uint8_t> t(n);
    for (int i = 0; i < n; ++i) t[i] = (uint8_t) (i * 7 % 4);   // shifted by 1-3 it mismatches everywhere
    // mm mismatches away from the indel, then a 2-base deletion from the read (reference
    // longer, dl = 2) or a 2-base insertion into it (dl = -2), at position 50. The best
    // single-gap alignment is the true one, with L - 5*mm column score (L = min length), so
    // U0 - s_lb = 5*mm - o_other: the open of the gap kind the lower bound does not use.
    auto read = [&](int mm, int dl) {
        std::vector<uint8_t> q = t;
        for (int k = 0; k < mm; ++k) q[1 + k * 11] = (uint8_t) ((t[1 + k * 11] + 1) & 3);
        if (dl > 0) q.erase(q.begin() + 50, q.begin() + 52);
        else q.insert(q.begin() + 50, {(uint8_t) ((t[48] + 1) & 3), (uint8_t) ((t[49] + 1) & 3)});
        return q;
    };
    for (int mm = 0; mm <= 6; ++mm) {
        // -O 6 -E 1 both sides: slope 3, kc = 2 + max(0, floor((5*mm - 6) / 3))
        const int sym[] = {2, 2, 3, 5, 6, 8, 10};
        // -O 3,6 (o_del 3, o_ins 6): a deletion's bound subtracts o_ins = 6, an insertion's o_del = 3
        const int ins_asym[] = {2, 2, 4, 6, 7, 9, 11};
        std::vector<uint8_t> qd = read(mm, 2), qi = read(mm, -2);
        CHECK(bwa_global_cert_band(mat, 6, 1, 6, 1, (int) qd.size(), qd.data(), n, t.data()) == sym[mm]);
        CHECK(bwa_global_cert_band(mat, 6, 1, 6, 1, (int) qi.size(), qi.data(), n, t.data()) == sym[mm]);
        CHECK(bwa_global_cert_band(mat, 3, 1, 6, 1, (int) qd.size(), qd.data(), n, t.data()) == sym[mm]);
        CHECK(bwa_global_cert_band(mat, 3, 1, 6, 1, (int) qi.size(), qi.data(), n, t.data()) == ins_asym[mm]);
    }
    // the gap at either end: the lower bound places it there too
    std::vector<uint8_t> head(t.begin() + 3, t.end()), tail(t.begin(), t.end() - 3);
    CHECK(bwa_global_cert_band(mat, 6, 1, 6, 1, (int) head.size(), head.data(), n, t.data()) == 3);
    CHECK(bwa_global_cert_band(mat, 6, 1, 6, 1, (int) tail.size(), tail.data(), n, t.data()) == 3);
    CHECK(bwa_global_cert_band(mat, 6, 1, 6, 1, n, t.data(), (int) head.size(), head.data()) == 3);
    CHECK(bwa_global_cert_band(mat, 6, 1, 6, 1, n, t.data(), (int) tail.size(), tail.data()) == 3);
    // a matrix entry above the match score (2, in a row t never uses, so the columns score as
    // before): amax = 2, slope 4, and U0 - s_lb = 2*98 - (98 - 5*mm) - 6 = 92 + 5*mm
    int8_t hi[25];
    std::copy(mat, mat + 25, hi);
    hi[4 * 5 + 0] = 2;
    const std::vector<uint8_t> qd0 = read(0, 2), qd2 = read(2, 2);
    CHECK(bwa_global_cert_band(hi, 6, 1, 6, 1, (int) qd0.size(), qd0.data(), n, t.data()) == 2 + 23);
    CHECK(bwa_global_cert_band(hi, 6, 1, 6, 1, (int) qd2.size(), qd2.data(), n, t.data()) == 2 + 25);
    // an empty sequence: no certificate
    CHECK(bwa_global_cert_band(mat, 6, 1, 6, 1, 0, t.data(), n, t.data()) == -1);
    CHECK(bwa_global_cert_band(mat, 6, 1, 6, 1, n, t.data(), 0, t.data()) == -1);
}

TEST_CASE("bwa_global_cert_band: unequal lengths, the int32 wavefront kernel at a narrowed band"
          * doctest::test_suite("unit/cigar")) {
    // A large match score puts qlen*a beyond int16, so on tiers with wavefront kernels a band
    // at or above the int32 kernel's minimum width runs it rather than the int16 one. The
    // certified bands here (|dl| = 60 plus a few) clear every tier's minimum.
    std::mt19937_64 g(0x1E32ull);
    auto below = [&](int n) { return (int) (g() % (uint64_t) n); };
    int8_t mat[25];
    bwa_fill_scmat(40, 60, mat);
    const int o_del = 60, e_del = 10, o_ins = 70, e_ins = 10;
    long narrowed = 0;
    unsigned long wave32_narrow = 0;
    for (int it = 0; it < 10; ++it) {
        const int m = 900 + below(200);
        std::vector<uint8_t> t(m);
        for (auto &c : t) c = (uint8_t) below(4);
        const int dl = it % 2 ? -60 : 60;
        std::vector<uint8_t> q = t;
        for (int k = 0, nm = below(5); k < nm; ++k) { const int p = below(m); q[p] = (uint8_t) ((q[p] + 1) & 3); }
        const int p = 100 + below(m - 300);
        if (dl > 0) q.erase(q.begin() + p, q.begin() + p + dl);
        else for (int x = 0; x < -dl; ++x) q.insert(q.begin() + p, (uint8_t) below(4));
        const int n = (int) q.size();
        const int kc = bwa_global_cert_band(mat, o_del, e_del, o_ins, e_ins, n, q.data(), m, t.data());
        REQUIRE(kc >= 60);
        // ksw_g2_wave16_safe declines int16 when qlen*a + a > 32767 - 64 (its SLACK); the
        // int32 kernel's minimum width is at most 52 on every tier, below kw
        REQUIRE((long) n * 40 + 40 > 32767 - 64);
        const int kw = std::max(kc, 63);
        const G2 wide = run(ksw_global2_scalar_ref, q, t, mat, o_del, e_del, o_ins, e_ins, std::max(n, m));
        const unsigned long wv = ksw_g2_wave_exec_count(), wv16 = ksw_g2_wave16_exec_count();
        const G2 cert = run(ksw_global2, q, t, mat, o_del, e_del, o_ins, e_ins, kw);
        wave32_narrow += (ksw_g2_wave_exec_count() - wv) - (ksw_g2_wave16_exec_count() - wv16);
        ++narrowed;
        CHECK(cert == wide);
        CHECK(run(ksw_global2_scalar_ref, q, t, mat, o_del, e_del, o_ins, e_ins, kw) == wide);
        CHECK(run(ksw_global2, q, t, mat, o_del, e_del, o_ins, e_ins, kw + 40) == wide);
    }
    MESSAGE("narrowed=" << narrowed << " wave32_at_narrowed_band=" << wave32_narrow);
    if (ksw_g2_wave_wmin() > 0) CHECK(wave32_narrow == (unsigned long) narrowed);
}

namespace {

// The certified-diagonal cases' query edits: up to 15 substitutions (N included), then, one time
// in four, a balanced indel pair so that some pairs really are gapped. Draws in a fixed order.
template <class Below> void substitute_and_indel(Below &below, std::vector<uint8_t> &q)
{
    const int n = (int) q.size();
    for (int k = 0, mm = below(16); k < mm; ++k) {
        const int at = below(n);
        q[at] = (uint8_t) below(5);
    }
    if (below(4) == 0) {
        const int len = 1 + below(3), p = below(n - len), s2 = below(n - len);
        q.erase(q.begin() + p, q.begin() + p + len);
        for (int x = 0; x < len; ++x) q.insert(q.begin() + s2, (uint8_t) below(4));
    }
}

// The oracle for a certified diagonal: at every band in ws, ksw_global2 and the scalar reference
// return the ungapped score su and one M run.
void expect_diagonal(const std::vector<uint8_t> &q, const std::vector<uint8_t> &t, const int8_t *mat, int o_del,
                     int e_del, int o_ins, int e_ins, int m, int su, std::initializer_list<int> ws)
{
    const int n = (int) q.size();
    for (int w : ws) {
        for (Ksw2Fn fn : {(Ksw2Fn) ksw_global2, (Ksw2Fn) ksw_global2_scalar_ref}) {
            CAPTURE(w);
            const G2 r = run(fn, q, t, mat, o_del, e_del, o_ins, e_ins, w, m);
            CHECK(r.score == su);
            REQUIRE(r.n_cigar == 1);
            CHECK(r.cigar[0] == ((uint32_t) n << 4 | 0));
        }
    }
}

// The best score of a global alignment of q against t (equal lengths) that uses at least one gap:
// an exhaustive affine DP (a gap of length l costs o + e * l; I and D may be adjacent), with the
// gap-free paths, which only the main diagonal holds, kept in a layer of their own. Independent
// of ksw_global2 and of the certificate.
int best_gapped(const std::vector<uint8_t> &q, const std::vector<uint8_t> &t, const int8_t *mat, int m, int o_del,
                int e_del, int o_ins, int e_ins)
{
    const int n = (int) q.size(), NEG = INT32_MIN / 4;
    std::vector<int> h0(n + 1, NEG), h1((n + 1) * (n + 1), NEG), e((n + 1) * (n + 1), NEG), f((n + 1) * (n + 1), NEG);
    auto at = [n](int i, int j) { return i * (n + 1) + j; };
    h0[0] = 0;
    for (int i = 0; i <= n; ++i) {
        for (int j = 0; j <= n; ++j) {
            if (i == 0 && j == 0) continue;
            auto h = [&](int a, int b) { return std::max(a == b ? h0[a] : NEG, h1[at(a, b)]); };
            if (j > 0) e[at(i, j)] = std::max(h(i, j - 1) - o_del - e_del, e[at(i, j - 1)] - e_del);   // deletion
            if (i > 0) f[at(i, j)] = std::max(h(i - 1, j) - o_ins - e_ins, f[at(i - 1, j)] - e_ins);   // insertion
            int best = std::max(e[at(i, j)], f[at(i, j)]);
            if (i > 0 && j > 0) {
                const int s = mat[t[j - 1] * m + q[i - 1]];
                if (i == j) h0[i] = h0[i - 1] + s;
                if (h1[at(i - 1, j - 1)] > NEG) best = std::max(best, h1[at(i - 1, j - 1)] + s);
            }
            h1[at(i, j)] = best;
        }
    }
    return h1[at(n, n)];
}

// Bases written as ACGT, as codes 0-3.
std::vector<uint8_t> codes(const char *s)
{
    static const char *const B = "ACGT";
    std::vector<uint8_t> v;
    for (; *s; ++s) v.push_back((uint8_t) (strchr(B, *s) - B));
    return v;
}

} // namespace

TEST_CASE("bwa_global_diag_certified: a certified diagonal is ksw_global2's result at every band"
          * doctest::test_suite("unit/cigar")) {
    // Equal lengths, mismatch-heavy and repetitive (periodic) sequences, where a shifted path can
    // gain or tie: whenever the diagonal is certified, ksw_global2 at any band >= 1 must return the
    // ungapped score and a single M run, as must the scalar reference.
    std::mt19937_64 g(0xD1A6C3ull);
    auto below = [&](int n) { return (int) (g() % (uint64_t) n); };
    long certified = 0, declined = 0, beyond_tie = 0;
    // 2000 cases certify about 1200 and leave every floor below with margin, inside the unit
    // budget on slower x86 runners (3000 ran near it, for no case the floors need).
    for (int it = 0; it < 2000; ++it) {
        int a = 1, b = 4, o_del = 6, e_del = 1, o_ins = 6, e_ins = 1;
        if (it % 2) { a = 1 + below(3); b = 1 + below(6); o_del = below(9); e_del = 1 + below(3); o_ins = below(9); e_ins = 1 + below(3); }
        int8_t mat[25];
        bwa_fill_scmat(a, b, mat);
        const int n = 20 + below(160);
        std::vector<uint8_t> t(n), q;
        const int period = below(3) == 0 ? 1 + below(6) : 0;   // tandem repeats: shifts align
        for (int i = 0; i < n; ++i) t[i] = period && i >= period ? t[i - period] : (uint8_t) below(4);
        q = t;
        substitute_and_indel(below, q);
        const int kc = bwa_global_cert_band(mat, o_del, e_del, o_ins, e_ins, n, q.data(), n, t.data());
        if (!bwa_global_diag_certified(mat, 5, o_del, e_del, o_ins, e_ins, n, q.data(), t.data())) { ++declined; continue; }
        ++certified;
        if (kc > 1) ++beyond_tie;
        const int su = ungapped_score(mat, q, t);
        expect_diagonal(q, t, mat, o_del, e_del, o_ins, e_ins, 5, su, {1, 1 + below(16), n});
    }
    MESSAGE("certified=" << certified << " declined=" << declined << " beyond_tie=" << beyond_tie);
    CHECK(certified > 800);
    CHECK(declined > 500);
    CHECK(beyond_tie > 300);   // the excursion scan, not just the tie bound, certified these
}

TEST_CASE("bwa_global_diag_certified: a certified diagonal on the m = 7 CpG alphabet is ksw_global2's result"
          * doctest::test_suite("unit/cigar")) {
    // --meth-context cpg certifies its CIGARs through the same code over a 7-letter alphabet: the
    // reference carries CpG labels (C before G -> 5, G after C -> 6), the query codes 0-4, and the
    // matrix (built like meth_model_fill_mats) copies C/G into rows and columns 5/6 and sets the OT
    // (ref C5 / read T) or OB (ref G6 / read A) conversion cell to 0 or the match score. A variant
    // raises that cell above the match score, so the bound must use the matrix's largest entry.
    // Whenever the diagonal is certified, ksw_global2 (m = 7) and its scalar reference must return
    // the ungapped score and one M run at every band, an oracle independent of the certificate.
    constexpr int M = 7;
    std::mt19937_64 g(0xC9D1A7ull);
    auto below = [&](int n) { return (int) (g() % (uint64_t) n); };
    auto code_base = [](int c) { return c == 5 ? 1 : c == 6 ? 2 : c; };
    long certified = 0, declined = 0, beyond_tie = 0, conv_cells = 0;
    for (int it = 0; it < 2000; ++it) {   // 2000 keep the floors below with margin in the unit budget
        int a = 1, b = 4, o_del = 6, e_del = 1, o_ins = 6, e_ins = 1;
        if (it % 2) { a = 1 + below(3); b = 1 + below(6); o_del = below(9); e_del = 1 + below(3); o_ins = below(9); e_ins = 1 + below(3); }
        int8_t m5[25];
        bwa_fill_scmat(a, b, m5);
        const bool ot = below(2);
        const int8_t conv = (int8_t) (it % 4 == 3 ? a + 1 + below(2) : below(2) ? a : 0);
        int8_t mat[M * M];
        for (int r = 0; r < M; ++r)
            for (int c = 0; c < M; ++c) mat[r * M + c] = m5[code_base(r) * 5 + code_base(c)];
        if (ot) mat[5 * M + 3] = conv; else mat[6 * M + 0] = conv;
        int amax = mat[0];   // the oracle's own maximum, independent of the certificate's
        for (int k = 1; k < M * M; ++k) amax = std::max(amax, (int) mat[k]);

        const int n = 20 + below(160);
        std::vector<uint8_t> t(n), q;
        const int period = below(3) == 0 ? 1 + below(6) : 0;   // tandem repeats: shifts align
        const bool cpg_rich = below(2);
        for (int i = 0; i < n; ++i) {
            if (period && i >= period) t[i] = t[i - period];
            else if (cpg_rich && i + 1 < n && below(3) == 0) { t[i] = 1; t[++i] = 2; }
            else t[i] = (uint8_t) below(4);
        }
        q.resize(n);
        for (int i = 0; i < n; ++i) {
            uint8_t c = t[i];
            if (ot && c == 1 && below(2)) c = 3;        // a converted C reads as T
            if (!ot && c == 2 && below(2)) c = 0;       // a converted G reads as A
            q[i] = c;
        }
        for (int i = 0; i < n; ++i) {                   // label the reference's CpGs
            if (t[i] == 1 && i + 1 < n && t[i + 1] == 2) t[i] = 5;
            else if (t[i] == 2 && i > 0 && (t[i - 1] == 1 || t[i - 1] == 5)) t[i] = 6;
        }
        substitute_and_indel(below, q);
        if (!bwa_global_diag_certified(mat, M, o_del, e_del, o_ins, e_ins, n, q.data(), t.data())) { ++declined; continue; }
        ++certified;
        int su = 0;
        for (int i = 0; i < n; ++i) {
            su += mat[t[i] * M + q[i]];
            if ((t[i] == 5 && q[i] == 3) || (t[i] == 6 && q[i] == 0)) ++conv_cells;
        }
        // the band bound (equivalence.md): a band above 1 means the excursion scan, not the tie
        // bound, certified the diagonal
        const long num = (long) amax * n - su - o_ins - o_del;
        if (num > 0 && num / (amax + e_ins + e_del) > 1) ++beyond_tie;
        CAPTURE(it);
        expect_diagonal(q, t, mat, o_del, e_del, o_ins, e_ins, M, su, {1, 1 + below(16), n});
    }
    MESSAGE("certified=" << certified << " declined=" << declined << " beyond_tie=" << beyond_tie
                         << " conversion_cells=" << conv_cells);
    CHECK(certified > 400);
    CHECK(declined > 900);
    CHECK(beyond_tie > 300);   // the excursion scan, not just the tie bound, certified these
    CHECK(conv_cells > 2000);  // certified pairs read the CpG conversion cells
}

TEST_CASE("bwa_global_diag_certified: a gapped path that only ties the diagonal, and one that beats it"
          * doctest::test_suite("unit/cigar")) {
    // Shifting the middle by one turns its 3 mismatches into matches and pays exactly the 14 of
    // the two gaps, so a gapped path ties the diagonal's score of 2; ksw_global2 still walks the
    // diagonal. One less per gap open and the gapped path wins: no certificate then.
    const std::vector<uint8_t> q = codes("TTAAACCCCGGGGTTCA"), t = codes("TTAAAACCCCGGGGTCA");
    const int n = (int) q.size();
    int8_t mat[25];
    bwa_fill_scmat(1, 4, mat);
    CHECK(bwa_global_cert_band(mat, 6, 1, 6, 1, n, q.data(), n, t.data()) == 1);   // band bound alone: tie not excluded
    CHECK(bwa_global_diag_certified(mat, 5, 6, 1, 6, 1, n, q.data(), t.data()) == 1);
    CHECK(best_gapped(q, t, mat, 5, 6, 1, 6, 1) == 2);   // a gapped path does tie it
    // the tie resolves to the diagonal on the kernels this host runs at these bands: the scalar
    // banded path (w < 4), the int16 wavefront (from w = 5) and the full width, dispatched and
    // the scalar reference
    expect_diagonal(q, t, mat, 6, 1, 6, 1, 5, 2, {1, 3, 5, 9, n});
    CHECK(bwa_global_diag_certified(mat, 5, 5, 1, 5, 1, n, q.data(), t.data()) == 0);
    for (int w : {1, 3, 5, 9, n}) {
        for (Ksw2Fn fn : {(Ksw2Fn) ksw_global2, (Ksw2Fn) ksw_global2_scalar_ref}) {
            CAPTURE(w);
            const G2 r = run(fn, q, t, mat, 5, 1, 5, 1, w);
            CHECK(r.score == 4);
            CHECK(r.n_cigar > 1);   // the gapped path wins
        }
    }
}

TEST_CASE("bwa_global_diag_certified: the excursion scan's boundary, a gapped path one point better or tying"
          * doctest::test_suite("unit/cigar")) {
    // Pairs the band bound leaves to the scan (num > slope, so kc >= 1 without the tie case).
    // num = amax * n - S - o_ins - o_del, slope = amax + e_ins + e_del: the band bound's terms.
    auto num_of = [](const std::vector<uint8_t> &q, const std::vector<uint8_t> &t, const int8_t *mat, int o) {
        return (int) q.size() - ungapped_score(mat, q, t) - 2 * o;   // amax 1
    };
    int8_t mat[25];
    {   // a gapped path beats the diagonal by exactly 1: declined
        bwa_fill_scmat(1, 3, mat);
        const std::vector<uint8_t> t = codes("CGCGCCCCT"), q = codes("CGCGCCTCC");
        const int n = (int) q.size(), S = ungapped_score(mat, q, t);
        CHECK(num_of(q, t, mat, 2) > 1 + 2);
        CHECK(bwa_global_cert_band(mat, 2, 1, 2, 1, n, q.data(), n, t.data()) == 1);
        CHECK(best_gapped(q, t, mat, 5, 2, 1, 2, 1) == S + 1);
        CHECK(bwa_global_diag_certified(mat, 5, 2, 1, 2, 1, n, q.data(), t.data()) == 0);
        const G2 r = run(ksw_global2, q, t, mat, 2, 1, 2, 1, n);
        CHECK(r.score == S + 1);
        CHECK(r.n_cigar > 1);
    }
    {   // a gapped path ties the diagonal exactly: certified, and ksw_global2 keeps the diagonal
        bwa_fill_scmat(1, 3, mat);
        const std::vector<uint8_t> t = codes("CACACCCCCACACACACA"), q = codes("CACACCCACACACAGCCA");
        const int n = (int) q.size(), S = ungapped_score(mat, q, t);
        CHECK(num_of(q, t, mat, 3) > 1 + 2);
        CHECK(bwa_global_cert_band(mat, 3, 1, 3, 1, n, q.data(), n, t.data()) == 2);
        CHECK(best_gapped(q, t, mat, 5, 3, 1, 3, 1) == S);
        CHECK(bwa_global_diag_certified(mat, 5, 3, 1, 3, 1, n, q.data(), t.data()) == 1);
        expect_diagonal(q, t, mat, 3, 1, 3, 1, 5, S, {1, 3, 5, 9, n});
    }
    // Short pairs near the boundary, against the exhaustive DP: a certified diagonal must have
    // no gapped path above it. Short tandem-repeat references with 1-3 substitutions and gap opens
    // 0-3 put many scan-decided pairs within a point of a gapped path, on both sides.
    std::mt19937_64 g(0xB0DA27ull);
    auto below = [&](int n) { return (int) (g() % (uint64_t) n); };
    long scanned = 0, beat1 = 0, tie_cert = 0, cert = 0;
    for (int it = 0; it < 6000; ++it) {
        const int n = 8 + below(17), b = 2 + below(3), o = below(4);
        bwa_fill_scmat(1, b, mat);
        std::vector<uint8_t> t(n), q;
        const int per = 1 + below(3);
        for (int i = 0; i < n; ++i) {
            const bool rep = i >= per && below(4) != 0;
            t[i] = rep ? t[i - per] : (uint8_t) below(4);
        }
        q = t;
        for (int k = 0, mm = 1 + below(3); k < mm; ++k) {
            const int at = below(n);
            q[at] = (uint8_t) below(4);
        }
        const int kc = bwa_global_cert_band(mat, o, 1, o, 1, n, q.data(), n, t.data());
        if (kc <= 0 || kc > 16 || num_of(q, t, mat, o) <= 1 + 2) continue;   // only the scan decides
        ++scanned;
        const int S = ungapped_score(mat, q, t), B = best_gapped(q, t, mat, 5, o, 1, o, 1);
        const bool c = bwa_global_diag_certified(mat, 5, o, 1, o, 1, n, q.data(), t.data());
        CAPTURE(it);
        if (c) {   // no gapped path above it, and a tie still resolves to the diagonal
            CHECK(B <= S);
            expect_diagonal(q, t, mat, o, 1, o, 1, 5, S, {1, 3, 5, 9, n});
        }
        cert += c;
        beat1 += B == S + 1;
        tie_cert += c && B == S;
    }
    MESSAGE("scan_decided=" << scanned << " certified=" << cert << " gapped_by_one=" << beat1
                            << " ties_certified=" << tie_cert);
    CHECK(beat1 > 200);      // gapped paths one point above the diagonal, all declined
    CHECK(tie_cert > 50);    // exact ties the scan certifies
}

TEST_CASE("bwa_global_diag_certified: gap costs above 2^20 keep the DP"
          * doctest::test_suite("unit/cigar")) {
    // The scan runs only while o_min and e_ins + e_del are at most 2^20 (its int arithmetic stays
    // far from overflow there). A read of N against a reference, scmat(127, 1): every base scores
    // -1 and no shifted pair gains (an N scores -1 against every base), so the scan certifies
    // whenever it runs. The extension side: 9000 bases, gap opens 0, num = 128 * 9000 = 1152000
    // exceeds the slope (about 2^20), so the tie case does not apply and kc = 1; the scan certifies
    // at e_ins = e_del = 2^19 and the guard declines at 2^19 + 1. The open side: 20000 bases,
    // e = 150000, num = 2560000 - 2 * o_min against a slope of 300127, so kc = 1; the scan
    // certifies at o_min = 2^20 and the guard declines at 2^20 + 1.
    int8_t mat[25];
    bwa_fill_scmat(127, 1, mat);
    const int n = 9000;
    std::mt19937 rng(20261217);
    std::vector<uint8_t> t(n), q(n, 4);
    for (auto &c : t) c = (uint8_t) (rng() % 4);
    for (int e : {1 << 19, (1 << 19) + 1}) {
        CAPTURE(e);
        CHECK(bwa_global_cert_band(mat, 0, e, 0, e, n, q.data(), n, t.data()) == 1);
        CHECK(bwa_global_diag_certified(mat, 5, 0, e, 0, e, n, q.data(), t.data()) == (e == 1 << 19 ? 1 : 0));
    }
    const int n2 = 20000;
    std::vector<uint8_t> t2(n2), q2(n2, 4);
    for (auto &c : t2) c = (uint8_t) (rng() % 4);
    for (int o : {1 << 20, (1 << 20) + 1}) {
        CAPTURE(o);
        CHECK(bwa_global_cert_band(mat, o, 150000, o, 150000, n2, q2.data(), n2, t2.data()) == 1);
        CHECK(bwa_global_diag_certified(mat, 5, o, 150000, o, 150000, n2, q2.data(), t2.data()) == (o == 1 << 20 ? 1 : 0));
    }
}

TEST_CASE("bwa_global_diag_certified: the excursion scan runs up to a band of 16 and no further"
          * doctest::test_suite("unit/cigar")) {
    // The scan keeps one lane per diagonal for bands up to 16 (BWA_EXC_MAX_V), so a pair whose
    // band bound is 16 is scanned and one whose bound is 17 is declined, even when no gapped path
    // could gain. Isolated mismatches 25 bases apart cannot pay for a gap pair (scmat(1, 4),
    // gaps 6+1): each costs 5 against the diagonal, so 12 of them give num = 60 - 12 = 48 and a
    // bound of 48 / 3 = 16, and 13 give 53 and 17. ksw_global2 at the full width walks the
    // diagonal in both cases, so only the cut-over separates them.
    int8_t mat[25];
    bwa_fill_scmat(1, 4, mat);
    const int n = 400;
    std::mt19937 rng(20261205);
    std::vector<uint8_t> t(n);
    for (auto &c : t) c = (uint8_t) (rng() % 4);
    for (int mm : {12, 13}) {
        CAPTURE(mm);
        std::vector<uint8_t> q = t;
        for (int i = 0; i < mm; ++i) {
            const int p = 15 + 25 * i;
            q[p] = (uint8_t) ((t[p] + 1 + i % 3) % 4);
        }
        const int kc = bwa_global_cert_band(mat, 6, 1, 6, 1, n, q.data(), n, t.data());
        CHECK(kc == (mm == 12 ? 16 : 17));
        // the scan itself finds no gain over 16 diagonals either way
        CHECK(bwa_diag_excursions_test(mat, 5, 6, 2, 16, n, q.data(), t.data(), 0) == 1);
        CHECK(bwa_global_diag_certified(mat, 5, 6, 1, 6, 1, n, q.data(), t.data()) == (mm == 12 ? 1 : 0));
        const G2 r = run(ksw_global2, q, t, mat, 6, 1, 6, 1, n);
        CHECK(r.score == n - mm - 4 * mm);
        REQUIRE(r.n_cigar == 1);
        CHECK(r.cigar[0] == ((uint32_t) n << 4 | 0));
    }
}
