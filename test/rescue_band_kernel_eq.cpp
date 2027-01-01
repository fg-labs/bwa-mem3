/* Kernel-level differential test for the banded rescue kernels (src/rescue_band.cpp).
 *
 *   rescue_band_kernel_eq <nconfigs> <seed>         exit 1 on any mismatch
 *   rescue_band_kernel_eq time <nconfigs> <seed>    x86: AVX2 vs AVX-512BW kernel throughput
 *                                                   (the AVX2 kernel alone below the AVX-512BW tier)
 *
 * RB_NEGATIVE_CONTROL=1 shifts kernel 2's te in lane 0 of the first config after it runs, and
 * RB_NEGATIVE_CONTROL_QE=1 shifts kernel 2's query end in the first lane the query-end check compares,
 * so a working comparison must report MISMATCHES=1 and exit 1 under either (CI runs both first, as
 * self-tests).
 *
 * Runs the two-row kernel rb_dp_wave2 (kernel 2, the default) and the one-row fused kernel
 * rb_dp_core<true> (kernel 1) on the same synthetic lane groups (RB_L lanes: 16 on NEON, 32 on the
 * AVX2 kernels, whose query pad code is RB_QPAD and which compute in signed bytes) and compares
 * every per-lane output both produce: the best score (gmax), its first row (te), every row maximum
 * (R, which feeds the suboptimal score), and the query end's band index. Kernel 2 reads the query
 * end directly (kb_chunk / kb_off); kernel 1 snapshots the row and takes the largest index holding
 * gmax. The two must name the same cell for every lane with gmax > 0; in early mode only for the
 * lanes at their target, since kernel 2 records the query end only for those (the others fail
 * run_pass1's guard and rerun through kswv). Early targets are, for 7 lanes in 8, the lane's best
 * score without the early exit (kernel 1 run once more), so most early lanes reach theirs; the rest
 * are random. Kernel 2 reads the query end only for lanes whose best reaches their threshold (thr:
 * the target in early mode, as run_jobs' pass 1; otherwise 0, or in one config in 4 a random one per
 * lane, as pass 0's minsc), so only those are compared; the 64-lane check below draws thresholds the
 * same way.
 *
 * The groups vary the band width (1-96, and one config in 16 at 200-600, so the query end spans
 * several 255-index chunks), the row count (1-260, and one config in 8 at 256-855, half of them with
 * the query placed near the last rows, so te reaches its high byte, up to 3), each lane's query
 * offset, quantum and length (so lanes pad from different columns and the masked / unmasked split
 * falls anywhere, including at the last steps of a row pair), N bases, and the early-exit targets,
 * in all three scoring forms
 * (RB_SC_DFLT, RB_SC_SYM, RB_SC_GEN with random tables and gap costs). rescue_band_harness checks
 * end results against kswv; this checks the kernels' intermediate per-row output against each
 * other, which the end results do not always expose.
 *
 * On NEON it also checks the row maxima of lanes run without their pad columns (check_pads).
 *
 * On x86, when the process runs at the AVX-512BW tier, it also checks the 64-lane AVX-512BW kernel
 * (rescue_band_avx512.cpp, rb_dp_wave2 at 64 lanes) against the AVX2 one: each 64-lane group, one
 * in four with only its first nl lanes live (the rest empty, as run_jobs leaves a short last
 * group), runs once at 64 lanes and once as two 32-lane AVX2 groups with the 64-lane group's row
 * range, and every lane's gmax, te, query end (as above) and, without the early exit, every row
 * maximum must agree. Early targets are the lane's best score for 7 lanes in 8 and above it for the
 * rest (never reached, as a lane that fails run_pass1's guard): a target below the best would let
 * the two widths stop at different rows, which production cannot do (a pass-1 lane's best is at
 * most its target). RB_NEGATIVE_CONTROL_512=1 shifts the AVX-512BW te of lane 0 in the first
 * group, and RB_NEGATIVE_CONTROL_QE_512=1 its query end in the first lane compared, so this check
 * must then fail; it also fails if it compared no query end or drew no partial group.
 * RB_LARGE_GAPS_512=1 draws the GEN / SYM groups' gap open-plus-extend sums at 64-127, the top of
 * the x86 kernels' signed-byte domain (rb_scoring::valid). Under BWAMEM3_FORCE_TIER=avx2, or on a host without
 * AVX-512BW, it is a SKIP. `time` runs the same groups through both kernels (no early exit) and
 * prints their cell rates; below the AVX-512BW tier it times the AVX2 kernel alone. */
#include "../src/rescue_band.cpp"

#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <random>
#if defined(RB_X86)
#include "../src/rescue_band_avx512.h"
#endif

#if defined(__aarch64__) || defined(RB_X86)
namespace {

constexpr int L = RB_L;   // lanes per group

/* The random scoring table of the GEN / SYM forms: NEON reads it as is; the AVX2 kernels read it
 * signed too, in both 128-bit halves (rb_set_scoring's form). */
void set_table(rb_work &w, const int8_t *t)
{
#if defined(RB_X86)
    for (int h = 0; h < 32; h += 16) memcpy(w.tbl + h, t, 16);
#else
    memcpy(w.tbl, t, 16);
#endif
}

struct group_cfg {
    int W, NR;
    int o[L], quanta[L], len2[L];
};

/* One group's shape at `lanes` lanes: the band width W (1-96, one in 16 at 200-600), the row count
 * NR (1-260, one in 8 at 256-855, half of those with the query near the last rows), and each lane's
 * query offset o, quantum and length. mid() runs between the group-wide draws and the per-lane
 * ones (the 64-lane check draws its live-lane count there), so each caller keeps its draw order. */
template <class Mid>
void draw_shape(std::mt19937 &rng, int lanes, int &W, int &NR, int *o, int *quanta, int *len2, Mid mid)
{
    W = rng() % 16 == 0 ? 200 + rng() % 401 : 1 + rng() % 96;
    const bool long_rows = rng() % 8 == 0;
    NR = long_rows ? 256 + rng() % 600 : 1 + rng() % 260;
    const int q0 = 16 * (1 + rng() % 12);
    /* fill_soa() copies query column j to row j + W/2 - o, so the alignment ends near row
     * len2 + W/2 - o: half of the long configs take o so that it lands in the last rows. */
    const int o0 = long_rows && (rng() & 1) ? W / 2 + q0 - NR + (int)(rng() % 16) : (int)(rng() % (W + 8)) - 4;
    mid();
    for (int l = 0; l < lanes; l++) {
        quanta[l] = std::max(16, q0 - 16 * (int)(rng() % 2));
        len2[l] = quanta[l] - (int)(rng() % 16);
        o[l] = o0 - (int)(rng() % std::min(4, W));
    }
}

/* One group's SoA inputs at `lanes` lanes (A: Pp positions, REF: NRp rows, both lane-major), of
 * which the first nl are live: a random reference per lane and a query copied from it with mutpct %
 * substitutions, N bases, and the pad / out-of-band sentinel codes the planner writes. A dead lane
 * keeps the query pad 0xC0 and inactive reference rows (0x80), as run_jobs leaves a short last group. */
void fill_soa(uint8_t *A, uint8_t *REF, int lanes, int nl, int W, int NR, const int *o, const int *quanta,
              const int *len2, std::mt19937 &rng, int mutpct)
{
    const int C = W - 1, P = NR + W - 1;
    const int Pp = (P + 15) & ~15, NRp = (NR + 15) & ~15;
    std::vector<uint8_t> ref((size_t)NRp * lanes);
    for (auto &x : ref) x = rng() & 3;
    for (int r = 0; r < NRp; r++)
        for (int l = 0; l < lanes; l++) REF[(size_t)r * lanes + l] = r < NR && l < nl ? ref[(size_t)r * lanes + l] : 0x80;
    for (int p = 0; p < Pp; p++)
        for (int l = 0; l < lanes; l++) {
            const int j = p - C + o[l];
            uint8_t v = 0xC0;
            if (l < nl && j >= 0 && j < len2[l]) {
                const int r = j + W / 2 - o[l];
                v = (r >= 0 && r < NR && (int)(rng() % 100) >= mutpct) ? ref[(size_t)r * lanes + l] : (rng() & 3);
                if (rng() % 200 == 0) v = 8;   // N
            } else if (l < nl && j >= len2[l] && j < quanta[l]) {
                v = RB_QPAD;
            }
            A[(size_t)p * lanes + l] = v;
        }
}

/* Fill w's inputs for one group (fill_soa at L lanes, all live) and its query-code row QL. */
void build(rb_work &w, const group_cfg &c, std::mt19937 &rng, int mutpct)
{
    const int W = c.W, NR = c.NR, P = NR + W - 1;
    const int Pp = (P + 15) & ~15, NRp = (NR + 15) & ~15;
    rb_work::fit(w.A, (size_t)Pp * L);
    rb_work::fit(w.QL, (size_t)Pp * L);
    rb_work::fit(w.REF, (size_t)NRp * L);
    rb_work::fit(w.H, (size_t)W * RB_RING * L);   // kernel 2's H ring
    rb_work::fit(w.E, (size_t)(W + 2) * L);
    rb_work::fit(w.R, (size_t)NRp * L);
    rb_work::fit(w.SNAP, (size_t)W * L);
#if defined(__aarch64__)
    rb_work::fit(w.LC, (size_t)(NRp + 16) * L);   // kernel 2's last-column rows
    w.olast = INT_MIN / 2;
#endif
    fill_soa(w.A.data(), w.REF.data(), L, L, W, NR, c.o, c.quanta, c.len2, rng, mutpct);
    rb_build_ql(w.A.data(), w.QL.data(), Pp);
}

void bounds(const group_cfg &c, int &omax, int &ominq, int &omaskq)
{
    omax = INT_MIN; ominq = INT_MAX; omaskq = INT_MIN;
    for (int l = 0; l < L; l++) {
        omax = std::max(omax, c.o[l]);
        ominq = std::min(ominq, c.o[l] - c.quanta[l] + 1);
        omaskq = std::max(omaskq, c.o[l] - c.quanta[l] + 1);
    }
}

template <int SC>
void run(int kern, rb_work &w, const group_cfg &c, bool early)
{
    int omax, ominq, omaskq;
    bounds(c, omax, ominq, omaskq);
    if (kern == 2) rb_dp_wave2<SC>(w, c.W, c.NR, omax, ominq, omaskq, early);
    else rb_dp_core<true, SC>(w, c.W, c.NR, omax, ominq, omaskq, early);
}

void run_form(int form, int kern, rb_work &w, const group_cfg &c, bool early)
{
    if (form == 0) run<RB_SC_DFLT>(kern, w, c, early);
    else if (form == 1) run<RB_SC_SYM>(kern, w, c, early);
    else run<RB_SC_GEN>(kern, w, c, early);
}

#if defined(__aarch64__)
/* The pad columns' stand-in (rb_pad_rows): on n groups whose band holds every cell, kernel 2 without
 * the pad columns plus rb_pad_rows must give the best score, its row, the query end and every row
 * maximum of kernel 2 with them. The lanes with pads share a length and an offset, as run_jobs
 * requires; one lane in four has another length and offset and no pads, so its row maxima must come
 * through untouched. Returns the mismatching groups. */
long check_pads(long n, uint32_t seed)
{
    std::mt19937 rng(seed);
    long bad = 0;
    for (long t = 0; t < n; t++) {
        group_cfg c;
        const int quanta = 16 * (1 + (int)(rng() % 12)), pads = 1 + (int)(rng() % 15), extra = (int)(rng() % 8);
        c.NR = 1 + (int)(rng() % 500);
        c.W = c.NR + 200;   // r - j + o <= W - 1 on every row: no lane loses a cell
        rb_work w, x;
        for (int l = 0; l < L; l++) {
            const bool p = l == 0 || rng() % 4;
            c.quanta[l] = p ? quanta : 16 * (1 + (int)(rng() % 12));
            c.len2[l] = p ? quanta - pads : c.quanta[l];
            c.o[l] = c.len2[l] - 1 + (p ? extra : (int)(rng() % 8));
            x.padm[l] = p ? 0xFF : 0;
        }
        const uint32_t s = rng();
        const int mutpct = (int)(rng() % 30), form = (int)(t % 3);
        int8_t tbl[16] = {0};
        for (int i = 0; i < 16; i++) tbl[i] = (int8_t)((int)(rng() % 13) - 8);
        tbl[0] = (int8_t)(1 + rng() % 6);
        for (rb_work *k : {&w, &x}) {
            std::mt19937 r(s);
            build(*k, c, r, mutpct);
            set_table(*k, tbl);
            memset(k->target, 0, sizeof k->target); memset(k->thr, 0, sizeof k->thr);
            memset(k->kb_chunk, 0, sizeof k->kb_chunk); memset(k->kb_off, 0, sizeof k->kb_off);
        }
        w.oe_del = (uint8_t)(2 + rng() % 12); w.e_del = (uint8_t)(1 + rng() % 4);
        w.oe_ins = form == 1 ? w.oe_del : (uint8_t)(2 + rng() % 12);
        w.e_ins = form == 1 ? w.e_del : (uint8_t)(1 + rng() % 4);
        x.oe_del = w.oe_del; x.e_del = w.e_del; x.oe_ins = w.oe_ins; x.e_ins = w.e_ins;
        run_form(form, 2, w, c, false);
        for (auto &v : x.A) if (v == RB_QPAD) v = 0xC0;
        const int P = (c.NR + c.W - 1 + 15) & ~15;
        rb_build_ql(x.A.data(), x.QL.data(), P);
        for (int l = 0; l < L; l++) c.quanta[l] = c.len2[l];
        x.olast = extra;   // o - len2 + 1 of the lanes with pads
        run_form(form, 2, x, c, false);
        rb_pad_rows(x.R.data(), x.LC.data() + 16 * L, c.NR, pads, vld1q_u8(x.padm));
        if (memcmp(w.gmax, x.gmax, L) || memcmp(w.te, x.te, sizeof w.te) || memcmp(w.kb_chunk, x.kb_chunk, L)
            || memcmp(w.kb_off, x.kb_off, L) || memcmp(w.R.data(), x.R.data(), (size_t)c.NR * L)) {
            if (bad < 5) fprintf(stderr, "MISMATCH pads group %ld form %d NR=%d quanta=%d pads=%d\n", t, form, c.NR, quanta, pads);
            bad++;
        }
    }
    return bad;
}
#endif

}   // namespace

#endif

#if defined(RB_X86)
namespace {

constexpr int L5 = RB512_L;

/* One 64-lane group: its shape, scoring and SoA inputs (A: P positions, REF: NRp rows). */
struct group512 {
    int W, NR, nl, form, mutpct, omax, ominq, omaskq;
    int o[L5], quanta[L5], len2[L5];
    int8_t tbl[16];
    uint8_t oe_del, e_del, oe_ins, e_ins;
    std::vector<uint8_t> A, REF;
};

/* RB_LARGE_GAPS_512=1: the GEN / SYM groups take gap open-plus-extend sums of 64-127 (the top of
 * the x86 kernels' signed-byte domain, rb_scoring::valid) with extends of 1-32, instead of 2-13
 * and 1-4. */
bool large_gaps512()
{
    static const bool on = rescue_env_opt_in("RB_LARGE_GAPS_512");
    return on;
}

/* Draw a group as main() draws one (draw_shape, fill_soa), at 64 lanes; lanes past nl are empty
 * (query 0xC0, reference rows inactive). */
void draw512(group512 &c, std::mt19937 &rng, long t)
{
    draw_shape(rng, L5, c.W, c.NR, c.o, c.quanta, c.len2,
               [&] { c.nl = rng() % 4 == 0 ? 1 + (int)(rng() % L5) : L5; });
    c.form = (int)(t % 3);
    c.mutpct = (int)(rng() % 30);
    memset(c.tbl, 0, sizeof c.tbl);
    c.oe_del = c.oe_ins = 7; c.e_del = c.e_ins = 1;
    if (c.form != 0) {
        for (int i = 0; i < 16; i++) c.tbl[i] = (int8_t)((int)(rng() % 13) - 8);
        c.tbl[0] = (int8_t)(1 + rng() % 6);
        if (large_gaps512()) {
            c.oe_del = (uint8_t)(64 + rng() % 64); c.e_del = (uint8_t)(1 + rng() % 32);
            c.oe_ins = (uint8_t)(64 + rng() % 64); c.e_ins = (uint8_t)(1 + rng() % 32);
        } else {
            c.oe_del = (uint8_t)(2 + rng() % 12); c.e_del = (uint8_t)(1 + rng() % 4);
            c.oe_ins = (uint8_t)(2 + rng() % 12); c.e_ins = (uint8_t)(1 + rng() % 4);
        }
        if (c.form == 1) { c.oe_del = c.oe_ins; c.e_del = c.e_ins; }
    }
    const int P = c.NR + c.W - 1;
    const int Pp = (P + 15) & ~15, NRp = (c.NR + 15) & ~15;
    c.A.resize((size_t)Pp * L5);
    c.REF.resize((size_t)NRp * L5);
    fill_soa(c.A.data(), c.REF.data(), L5, c.nl, c.W, c.NR, c.o, c.quanta, c.len2, rng, c.mutpct);
    /* run_jobs' row range: over the live lanes */
    c.omax = INT_MIN; c.ominq = INT_MAX; c.omaskq = INT_MIN;
    for (int l = 0; l < c.nl; l++) {
        c.omax = std::max(c.omax, c.o[l]);
        c.ominq = std::min(c.ominq, c.o[l] - c.quanta[l] + 1);
        c.omaskq = std::max(c.omaskq, c.o[l] - c.quanta[l] + 1);
    }
}

/* Half h (lanes 32h .. 32h + 31) of the group as an AVX2 rb_work. */
void half_work(rb_work &w, const group512 &c, int h)
{
    const int W = c.W, NR = c.NR, P = NR + W - 1;
    const int Pp = (P + 15) & ~15, NRp = (NR + 15) & ~15;
    rb_work::fit(w.A, (size_t)Pp * L); rb_work::fit(w.QL, (size_t)Pp * L);
    rb_work::fit(w.REF, (size_t)NRp * L); rb_work::fit(w.H, (size_t)W * RB_RING * L);   // kernel 2's H ring
    rb_work::fit(w.E, (size_t)(W + 2) * L); rb_work::fit(w.R, (size_t)NRp * L);
    rb_work::fit(w.SNAP, (size_t)W * L);
    for (int p = 0; p < Pp; p++) memcpy(&w.A[(size_t)p * L], &c.A[(size_t)p * L5 + h * L], L);
    for (int r = 0; r < NRp; r++) memcpy(&w.REF[(size_t)r * L], &c.REF[(size_t)r * L5 + h * L], L);
    rb_build_ql(w.A.data(), w.QL.data(), Pp);
    static const int8_t dflt[16] = {1, -4, -4, -4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1};
    set_table(w, c.form != 0 ? c.tbl : dflt);   // RB_SC_DFLT reads neither; set for io_init's copy
    w.oe_del = c.oe_del; w.e_del = c.e_del; w.oe_ins = c.oe_ins; w.e_ins = c.e_ins;
    memset(w.kb_chunk, 0, sizeof w.kb_chunk); memset(w.kb_off, 0, sizeof w.kb_off);
    memset(w.thr, 0, sizeof w.thr);
}

long avx2_run(rb_work &w, const group512 &c, bool early)
{
    if (c.form == 0) return rb_dp_wave2<RB_SC_DFLT>(w, c.W, c.NR, c.omax, c.ominq, c.omaskq, early);
    if (c.form == 1) return rb_dp_wave2<RB_SC_SYM>(w, c.W, c.NR, c.omax, c.ominq, c.omaskq, early);
    return rb_dp_wave2<RB_SC_GEN>(w, c.W, c.NR, c.omax, c.ominq, c.omaskq, early);
}

void io_init(rb512_kernel_io &io, const group512 &c, const rb_work &w, uint8_t *R, bool early)
{
    io.A = c.A.data(); io.REF = c.REF.data();
    io.W = c.W; io.NR = c.NR; io.omax = c.omax; io.ominq = c.ominq; io.omaskq = c.omaskq;
    io.early = early;
    memcpy(io.sc.tbl, w.tbl, 16);
    io.sc.oe_del = w.oe_del; io.sc.e_del = w.e_del; io.sc.oe_ins = w.oe_ins; io.sc.e_ins = w.e_ins;
    io.sc.form = c.form;
    io.R = R;
}

bool have512()
{
    bwamem3_simd_init();
    return bwamem3_simd_tier() == BWAMEM3_TIER_AVX512BW;
}

/* The 64-lane kernel against the AVX2 one on n groups; returns the mismatching groups. */
long check512(long n, uint32_t seed, long *qe_lanes, long *partial)
{
    std::mt19937 rng(seed);
    const bool nc = rescue_env_opt_in("RB_NEGATIVE_CONTROL_512");
    bool qe_control = rescue_env_opt_in("RB_NEGATIVE_CONTROL_QE_512");   // cleared once injected
    long bad = 0;
    group512 c;
    rb_work h[2];
    std::vector<uint8_t> R5;
    alignas(64) static rb512_kernel_io io;
    for (long t = 0; t < n; t++) {
        draw512(c, rng, t);
        if (c.nl < L5) (*partial)++;
        const bool early = rng() & 1;
        for (int k = 0; k < 2; k++) {
            half_work(h[k], c, k);
            memset(h[k].target, 0, sizeof h[k].target);
        }
        uint8_t tgt[L5] = {0}, thr[L5] = {0};
        if (early) {   // the lane's best without the early exit (7 in 8), or above it
            for (int k = 0; k < 2; k++) avx2_run(h[k], c, false);
            for (int l = 0; l < c.nl; l++) {
                const int best = h[l / L].gmax[l % L];
                tgt[l] = (uint8_t)(rng() % 8 ? best : std::min(255, best + 1 + (int)(rng() % 8)));
            }
            for (int k = 0; k < 2; k++) {
                half_work(h[k], c, k);
                memcpy(h[k].target, tgt + k * L, L);
            }
        }
        /* qe thresholds: the target in early mode, else a random one per lane (0 in half the groups) */
        const bool thr_rand = rng() & 1;
        for (int l = 0; l < L5; l++) thr[l] = early ? tgt[l] : thr_rand ? (uint8_t)(rng() % 40) : 0;
        for (int k = 0; k < 2; k++) memcpy(h[k].thr, thr + k * L, L);
        for (int k = 0; k < 2; k++) avx2_run(h[k], c, early);
        R5.assign((size_t)c.NR * L5, 0);
        io_init(io, c, h[0], R5.data(), early);
        memcpy(io.target, tgt, L5);
        memcpy(io.thr, thr, L5);
        rescue_band_kernel512(io);
        if (nc && t == 0) io.te[0]++;   // injected disagreement
        bool g_ok = true, te_ok = true, r_ok = true;
        int qe_bad = -1;
        for (int l = 0; l < L5; l++) {
            const rb_work &w = h[l / L];
            const int m = l % L;
            if (io.gmax[l] != w.gmax[m]) g_ok = false;
            if (io.te[l] != w.te[m]) te_ok = false;
            if (w.gmax[m] == 0 || (early && w.gmax[m] != w.target[m]) || w.gmax[m] < thr[l]) continue;
            (*qe_lanes)++;
            if (qe_control) { io.kq[l]++; qe_control = false; }   // injected disagreement
            if (qe_bad < 0 && io.kq[l] != (int)w.kb_chunk[m] * 255 + (int)w.kb_off[m] - 1) qe_bad = l;
        }
        if (!early)
            for (int r = 0; r < c.NR && r_ok; r++)
                for (int k = 0; k < 2; k++)
                    if (memcmp(&R5[(size_t)r * L5 + k * L], &h[k].R[(size_t)r * L], L)) r_ok = false;
        if (!(g_ok && te_ok && r_ok && qe_bad < 0)) {
            if (bad < 5)
                fprintf(stderr, "MISMATCH 512 group %ld form %d W=%d NR=%d nl=%d early=%d:%s%s%s%s (qe lane %d)\n", t,
                        c.form, c.W, c.NR, c.nl, early, g_ok ? "" : " gmax", te_ok ? "" : " te", r_ok ? "" : " R",
                        qe_bad < 0 ? "" : " qe", qe_bad);
            bad++;
        }
    }
    return bad;
}

/* `time`: the same groups through both kernels without the early exit, reps times each; below the
 * AVX-512BW tier (with512 false), through the AVX2 kernel only. */
int time512(long n, uint32_t seed, bool with512)
{
    std::mt19937 rng(seed);
    std::vector<group512> gs((size_t)n);
    for (long t = 0; t < n; t++) draw512(gs[(size_t)t], rng, t);
    rb_work h[2];
    std::vector<uint8_t> R5;
    alignas(64) static rb512_kernel_io io;
    double t2 = 0, t5 = 0;
    long cells = 0;
    using clk = std::chrono::steady_clock;
    for (int rep = 0; rep < 3; rep++)
        for (long t = 0; t < n; t++) {
            const group512 &c = gs[(size_t)t];
            for (int k = 0; k < 2; k++) { half_work(h[k], c, k); memset(h[k].target, 0, sizeof h[k].target); }
            R5.assign((size_t)c.NR * L5, 0);
            for (int k = 0; k < 2; k++) memset(h[k].thr, 0, sizeof h[k].thr);
            io_init(io, c, h[0], R5.data(), false);
            memset(io.target, 0, L5);
            memset(io.thr, 0, L5);
            const auto a = clk::now();
            const long cp = avx2_run(h[0], c, false) + avx2_run(h[1], c, false);
            const auto b = clk::now();
            const long c5 = with512 ? rescue_band_kernel512(io) : cp / 2;
            const auto d = clk::now();
            t2 += std::chrono::duration<double>(b - a).count();
            t5 += std::chrono::duration<double>(d - b).count();
            cells += (long)L5 * c5;
            if (cp != 2 * c5) { fprintf(stderr, "time: computed cells differ (%ld vs %ld)\n", cp, 2 * c5); return 1; }
        }
    printf("rescue_band_kernel_eq time: %ld groups x 3, %.0f Mcells (64 lanes x cells per lane)\n", n, cells / 1e6);
    if (!with512) {
        printf("  AVX2 2x32 lanes: %.3f s, %.1f Mc/s\n", t2, cells / t2 / 1e6);
        return 0;
    }
    printf("  AVX2 2x32 lanes: %.3f s, %.1f Mc/s\n  AVX-512BW 64 lanes: %.3f s, %.1f Mc/s (%.2fx)\n", t2, cells / t2 / 1e6, t5,
           cells / t5 / 1e6, t2 / t5);
    return 0;
}

}   // namespace
#endif

/* A positive count (configurations to draw): the whole argument must be a decimal number in
 * 1..LONG_MAX, else 0 (refused by the caller: a count of 0 times nothing and prints no rate, and a
 * negative one would size a vector). */
#if defined(__aarch64__) || defined(RB_X86)
static long parse_count(const char *arg)
{
    char *end = nullptr;
    errno = 0;
    const long n = strtol(arg, &end, 10);
    return (end == arg || *end != '\0' || errno == ERANGE || n <= 0) ? 0 : n;
}
#endif

int main(int argc, char **argv)
{
#if !defined(__aarch64__) && !defined(RB_X86)
    (void) argc; (void) argv;
    printf("SKIP: rescue_band_kernel_eq compares the NEON and AVX2 band kernels; this build has neither\n");
    return 0;
#else
    if (argc == 4 && !strcmp(argv[1], "time")) {
#if defined(RB_X86)
        const long n = parse_count(argv[2]);
        if (n == 0) {
            fprintf(stderr, "time: <nconfigs> must be a positive integer, not '%s'\n", argv[2]);
            return 2;
        }
        return time512(n, (uint32_t)strtoul(argv[3], nullptr, 10), have512());
#else
        printf("SKIP: time compares the x86 band kernels\n");
        return 0;
#endif
    }
    if (argc != 3) {
        fprintf(stderr, "usage: %s <nconfigs> <seed> | time <nconfigs> <seed>\n", argv[0]);
        return 2;
    }
    const long n = parse_count(argv[1]);
    if (n == 0) {
        fprintf(stderr, "<nconfigs> must be a positive integer, not '%s'\n", argv[1]);
        return 2;
    }
    std::mt19937 rng((uint32_t)strtoul(argv[2], nullptr, 10));
    const bool negative_control = rescue_env_opt_in("RB_NEGATIVE_CONTROL");
    bool qe_control = rescue_env_opt_in("RB_NEGATIVE_CONTROL_QE");   // cleared once injected
    long bad = 0, per_form[3] = {0, 0, 0}, qe_lanes = 0;
    for (long t = 0; t < n; t++) {
        group_cfg c;
        draw_shape(rng, L, c.W, c.NR, c.o, c.quanta, c.len2, [] {});
        const bool early = rng() & 1;
        const int form = (int)(t % 3);
        const uint32_t seed = rng();
        const int mutpct = (int)(rng() % 30);
        rb_work w2, w1;
        int8_t tbl[16] = {0};
        {
            std::mt19937 r(seed);
            build(w2, c, r, mutpct);
        }
        w1.A = w2.A; w1.QL = w2.QL; w1.REF = w2.REF;
        rb_work::fit(w1.H, w2.H.size()); rb_work::fit(w1.E, w2.E.size());
        rb_work::fit(w1.R, w2.R.size()); rb_work::fit(w1.SNAP, w2.SNAP.size());
        memset(w2.kb_chunk, 0, sizeof w2.kb_chunk); memset(w2.kb_off, 0, sizeof w2.kb_off);
        if (form != 0) {   // a random table and gap costs; SYM shares one pair for both gap types
            for (int i = 0; i < 16; i++) tbl[i] = (int8_t)((int)(rng() % 13) - 8);
            tbl[0] = (int8_t)(1 + rng() % 6);
            set_table(w2, tbl);
            w2.oe_del = (uint8_t)(2 + rng() % 12); w2.e_del = (uint8_t)(1 + rng() % 4);
            w2.oe_ins = (uint8_t)(2 + rng() % 12); w2.e_ins = (uint8_t)(1 + rng() % 4);
            if (form == 1) { w2.oe_del = w2.oe_ins; w2.e_del = w2.e_ins; }
            set_table(w1, tbl);
            w1.oe_del = w2.oe_del; w1.e_del = w2.e_del; w1.oe_ins = w2.oe_ins; w1.e_ins = w2.e_ins;
        }
        if (early) {   // 7 lanes in 8: the lane's best score without the early exit
            rb_work w0;
            w0.A = w1.A; w0.QL = w1.QL; w0.REF = w1.REF;
            rb_work::fit(w0.H, w1.H.size()); rb_work::fit(w0.E, w1.E.size());
            rb_work::fit(w0.R, w1.R.size()); rb_work::fit(w0.SNAP, w1.SNAP.size());
            if (form != 0) set_table(w0, tbl);
            w0.oe_del = w2.oe_del; w0.e_del = w2.e_del; w0.oe_ins = w2.oe_ins; w0.e_ins = w2.e_ins;
            memset(w0.target, 0, sizeof w0.target);
            run_form(form, 1, w0, c, false);
            for (int l = 0; l < L; l++) w2.target[l] = rng() % 8 ? w0.gmax[l] : (uint8_t)(rng() % 120);
        } else {
            memset(w2.target, 0, sizeof w2.target);
        }
        memcpy(w1.target, w2.target, sizeof w2.target);
        /* Kernel 2's qe threshold: the target in early mode (run_jobs' pass 1); otherwise 0 (every
         * lane) in 3 configs in 4, else a random one per lane (pass 0's minsc), so the lanes below it
         * skip the qe scan and are not compared. */
        const bool thr_rand = !early && rng() % 4 == 0;
        for (int l = 0; l < L; l++) w2.thr[l] = early ? w2.target[l] : thr_rand ? (uint8_t)(rng() % 60) : 0;
        {   // stale H, as run_jobs' reused buffers hold: kernel 2 may read only ring cells it wrote or zeroed
            std::mt19937 r(seed ^ 0x9e3779b9u);
            for (auto &x : w2.H) x = (uint8_t)r();
        }
        run_form(form, 2, w2, c, early);
        run_form(form, 1, w1, c, early);
        if (negative_control && t == 0) w2.te[0]++;   // injected disagreement
        const int NRp = (c.NR + 15) & ~15;
        int qe_bad = -1, compared = 0;
        for (int l = 0; l < L && qe_bad < 0; l++) {
            if (w1.gmax[l] == 0 || (early && w1.gmax[l] != w1.target[l]) || w1.gmax[l] < w2.thr[l]) continue;
            compared++;
            if (qe_control) { w2.kb_off[l] ^= 1; qe_control = false; }   // injected disagreement
            int k1 = -1;
            for (int k = c.W - 1; k >= 0; k--)
                if (w1.SNAP[k * L + l] == w1.gmax[l]) { k1 = k; break; }
            // a compared lane always has its gmax in the row (k1 >= 0), and kernel 2 must name that cell
            if (k1 < 0 || k1 != (int)w2.kb_chunk[l] * 255 + (int)w2.kb_off[l] - 1) qe_bad = l;
        }
        qe_lanes += compared;
        const bool g_ok = !memcmp(w2.gmax, w1.gmax, L), te_ok = !memcmp(w2.te, w1.te, sizeof w2.te);
        const bool r_ok = !memcmp(w2.R.data(), w1.R.data(), (size_t)NRp * L);
        if (!(g_ok && te_ok && r_ok && qe_bad < 0)) {
            if (bad < 5)
                fprintf(stderr, "MISMATCH config %ld form %d W=%d NR=%d early=%d:%s%s%s%s (qe lane %d)\n", t, form,
                        c.W, c.NR, early, g_ok ? "" : " gmax", te_ok ? "" : " te", r_ok ? "" : " R",
                        qe_bad < 0 ? "" : " qe", qe_bad);
            bad++;
            per_form[form]++;
        }
    }
    printf("rescue_band_kernel_eq: %ld configs, MISMATCHES=%ld (DFLT %ld, SYM %ld, GEN %ld), query ends compared %ld\n",
           n, bad, per_form[0], per_form[1], per_form[2], qe_lanes);
#if defined(__aarch64__)
    const long bad_pads = check_pads(n, (uint32_t)strtoul(argv[2], nullptr, 10) ^ 0x9ad5u);
    printf("rescue_band_kernel_eq pads: %ld groups, MISMATCHES=%ld\n", n, bad_pads);
    bad += bad_pads;
#endif
#if defined(RB_X86)
    if (have512()) {
        long qe5 = 0, part = 0;
        const long bad5 = check512(n, (uint32_t)strtoul(argv[2], nullptr, 10) ^ 0x5125u, &qe5, &part);
        printf("rescue_band_kernel_eq 512: %ld groups (%ld partial), MISMATCHES=%ld, query ends compared %ld\n", n, part,
               bad5, qe5);
        bad += bad5;
        /* A run that compared no query end, or drew no partial group, checked less than it names. */
        if (n > 0 && (qe5 == 0 || part == 0)) {
            fprintf(stderr, "FAIL 512: %s\n", qe5 == 0 ? "no query end compared" : "no partial group drawn");
            bad++;
        }
    } else {
        printf("SKIP 512: this process is not at the AVX-512BW tier\n");
    }
#endif
    return bad != 0;
#endif
}
