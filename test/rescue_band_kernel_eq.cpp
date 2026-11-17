/* Kernel-level differential test for the banded rescue kernels (src/rescue_band.cpp).
 *
 *   rescue_band_kernel_eq <nconfigs> <seed>     exit 1 on any mismatch
 *
 * RB_NEGATIVE_CONTROL=1 shifts kernel 2's te in lane 0 of the first config after it runs, and
 * RB_NEGATIVE_CONTROL_QE=1 shifts kernel 2's query end in the first lane the query-end check compares,
 * so a working comparison must report MISMATCHES=1 and exit 1 under either (CI runs both first, as
 * self-tests).
 *
 * Runs the two-row kernel rb_dp_wave2 (kernel 2, the default) and the one-row fused kernel
 * rb_dp_core<true> (kernel 1) on the same synthetic lane groups (RB_L lanes: 16 on NEON, 32 on the
 * AVX2 kernels, whose query pad code is RB_QPAD and whose table is biased) and compares every per-lane
 * output both produce: the best score (gmax), its first row (te), every row maximum (R, which feeds
 * the suboptimal score), and the query end's band index. Kernel 2 reads the query end directly
 * (kb_chunk / kb_off); kernel 1 snapshots the row and takes the largest index holding gmax. The two
 * must name the same cell for every lane with gmax > 0; in early mode only for the lanes at their
 * target, since kernel 2 records the query end only for those (the others fail run_pass1's guard and
 * rerun through kswv). Early targets are, for 7 lanes in 8, the lane's best score without the early
 * exit (kernel 1 run once more), so most early lanes reach theirs; the rest are random.
 *
 * The groups vary the band width (1-96, and one config in 16 at 200-600, so the query end spans
 * several 255-index chunks), the row count (1-260, and one config in 8 at 256-855, half of them with
 * the query placed near the last rows, so te reaches its high byte, up to 3), each lane's query
 * offset, quantum and length (so lanes pad from different columns and the masked / unmasked split
 * falls anywhere, including at the last steps of a row pair), N bases, and the early-exit targets,
 * in all three scoring forms
 * (RB_SC_DFLT, RB_SC_SYM, RB_SC_GEN with random tables and gap costs). rescue_band_harness checks
 * end results against kswv; this checks the kernels' intermediate per-row output against each
 * other, which the end results do not always expose. */
#include "../src/rescue_band.cpp"

#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>

#if defined(__aarch64__) || defined(RB_X86)
namespace {

constexpr int L = RB_L;   // lanes per group

/* The random scoring table of the GEN / SYM forms: NEON reads it as is; the AVX2 kernels read it
 * biased by a shift that makes every entry non-negative (rb_set_scoring's form), in both halves. */
void set_table(rb_work &w, const int8_t *t)
{
#if defined(RB_X86)
    int mn = 0;
    for (int i = 0; i < 16; i++) mn = std::min(mn, (int)t[i]);
    const int sh = std::max(1, -mn);
    for (int h = 0; h < 32; h += 16)
        for (int i = 0; i < 16; i++) w.tblb[h + i] = (uint8_t)(t[i] + sh);
    w.shift = (uint8_t)sh;
#else
    memcpy(w.tbl, t, 16);
#endif
}

struct group_cfg {
    int W, NR;
    int o[L], quanta[L], len2[L];
};

/* Fill w's inputs for one group: a random reference per lane and a query copied from it with
 * mutpct % substitutions, N bases, and the pad / out-of-band sentinel codes the planner writes. */
void build(rb_work &w, const group_cfg &c, std::mt19937 &rng, int mutpct)
{
    const int W = c.W, NR = c.NR, C = W - 1, P = NR + W - 1;
    const int Pp = (P + 15) & ~15, NRp = (NR + 15) & ~15;
    rb_work::fit(w.A, (size_t)Pp * L);
    rb_work::fit(w.QL, (size_t)Pp * L);
    rb_work::fit(w.REF, (size_t)NRp * L);
    rb_work::fit(w.H, (size_t)W * 3 * L);
    rb_work::fit(w.E, (size_t)(W + 2) * L);
    rb_work::fit(w.R, (size_t)NRp * L);
    rb_work::fit(w.SNAP, (size_t)W * L);
    std::vector<uint8_t> ref((size_t)NRp * L);
    for (auto &x : ref) x = rng() & 3;
    for (int r = 0; r < NRp; r++)
        for (int l = 0; l < L; l++) w.REF[r * L + l] = r < NR ? ref[r * L + l] : 0x80;
    for (int p = 0; p < Pp; p++)
        for (int l = 0; l < L; l++) {
            const int j = p - C + c.o[l];
            uint8_t v = 0xC0;
            if (j >= 0 && j < c.len2[l]) {
                const int r = j + W / 2 - c.o[l];
                v = (r >= 0 && r < NR && (int)(rng() % 100) >= mutpct) ? ref[r * L + l] : (rng() & 3);
                if (rng() % 200 == 0) v = 8;   // N
            } else if (j >= c.len2[l] && j < c.quanta[l]) {
                v = RB_QPAD;
            }
            w.A[p * L + l] = v;
        }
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

}   // namespace

#endif

int main(int argc, char **argv)
{
#if !defined(__aarch64__) && !defined(RB_X86)
    (void) argc; (void) argv;
    printf("SKIP: rescue_band_kernel_eq compares the NEON and AVX2 band kernels; this build has neither\n");
    return 0;
#else
    if (argc != 3) {
        fprintf(stderr, "usage: %s <nconfigs> <seed>\n", argv[0]);
        return 2;
    }
    const long n = atol(argv[1]);
    std::mt19937 rng((uint32_t)strtoul(argv[2], nullptr, 10));
    const bool negative_control = rescue_env_opt_in("RB_NEGATIVE_CONTROL");
    bool qe_control = rescue_env_opt_in("RB_NEGATIVE_CONTROL_QE");   // cleared once injected
    long bad = 0, per_form[3] = {0, 0, 0}, qe_lanes = 0;
    for (long t = 0; t < n; t++) {
        group_cfg c;
        c.W = rng() % 16 == 0 ? 200 + rng() % 401 : 1 + rng() % 96;
        const bool long_rows = rng() % 8 == 0;
        c.NR = long_rows ? 256 + rng() % 600 : 1 + rng() % 260;
        const int q0 = 16 * (1 + rng() % 12);
        /* build() copies query column j to row j + W/2 - o, so the alignment ends near row
         * len2 + W/2 - o: half of the long configs take o so that it lands in the last rows. */
        const int o0 = long_rows && (rng() & 1) ? c.W / 2 + q0 - c.NR + (int)(rng() % 16)
                                                 : (int)(rng() % (c.W + 8)) - 4;
        for (int l = 0; l < L; l++) {
            c.quanta[l] = std::max(16, q0 - 16 * (int)(rng() % 2));
            c.len2[l] = c.quanta[l] - (int)(rng() % 16);
            c.o[l] = o0 - (int)(rng() % std::min(4, c.W));
        }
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
        run_form(form, 2, w2, c, early);
        run_form(form, 1, w1, c, early);
        if (negative_control && t == 0) w2.te[0]++;   // injected disagreement
        const int NRp = (c.NR + 15) & ~15;
        int qe_bad = -1, compared = 0;
        for (int l = 0; l < L && qe_bad < 0; l++) {
            if (w1.gmax[l] == 0 || (early && w1.gmax[l] != w1.target[l])) continue;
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
    return bad != 0;
#endif
}
