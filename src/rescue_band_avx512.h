/* The AVX-512BW banded rescue kernel: one lane group of 64 band jobs (rescue_band_avx512.cpp).
 *
 * The AVX2 kernel (rescue_band_kernel_x86.h) runs 32 lanes per group; this one runs the same
 * two-row kernel (rb_dp_wave2) on 64. rescue_band.cpp is compiled once, at the build's AVX2 floor,
 * so the 64-lane code lives in a TU of its own built with the AVX-512BW tier's flags, and
 * RescueBandBatch::run_jobs calls it per group when the process runs at the AVX-512BW tier
 * (rescue_band.cpp, rb_band512_on). Everything on either side of the call (grouping, band shift,
 * the per-parent merge) is run_jobs' own, so only the SoA build, the kernel and the transpose of
 * the row maxima back to lane-major are here.
 *
 * Overview and gates: docs/src/developer-guide/rescue-banding.md.
 *
 * Byte-identical to the AVX2 kernel: the kernel is lane-parallel (every value a lane reads is its
 * own, apart from the group's row range and the early stop, which both widths handle the same
 * way), uses the AVX2 kernel's encodings (query pad 0x80, the signed domain H - 128 with the
 * signed score table, the same gap bound, which rescue_band.cpp checks before a job is banded), and
 * a lane's results do not depend on the group it runs in (rescue_band.h). Gate:
 * rescue_band_kernel_eq, which compares this
 * kernel's per-lane outputs with the AVX2 kernel's on the same lanes, and rescue_band_harness,
 * which checks the whole pipeline against kswv at the native tier.
 *
 * No standard-library templates are instantiated in the AVX-512BW TU, so no out-of-line copy of
 * one compiled with AVX-512 can be the copy the linker keeps for the rest of the binary. */
#ifndef BWA_MEM3_RESCUE_BAND_AVX512_H
#define BWA_MEM3_RESCUE_BAND_AVX512_H

#include <stdint.h>

#if defined(__x86_64__) || defined(__i386__)

static const int RB512_L = 64;
/* The scoring forms, rescue_band.h's RB_SC_DFLT / RB_SC_SYM / RB_SC_GEN (rescue_band.cpp checks they
 * agree); repeated here so the AVX-512BW TU needs nothing of rescue_band.h. */
enum { RB512_SC_DFLT = 0, RB512_SC_SYM = 1, RB512_SC_GEN = 2 };

/* The batch scoring as the AVX2 kernel holds it (rb_work after rb_set_scoring): the signed table
 * (16 entries), the byte gap constants (each at most 127), and the form (RB512_SC_*). */
struct rb512_scoring {
    int8_t tbl[16];
    uint8_t oe_del, e_del, oe_ins, e_ins;
    int form;
};

/* One lane: its query, its reference from row r0 (ref + r0), lengths, its query offset after the
 * band shift (run_jobs' oe), its early-exit target (pass 1; 0 otherwise) and its qe threshold
 * (rb_work::thr). The 64-lane kernel does not read thr: it computes kq for every lane whose gmax
 * is above 0 (in early mode, every lane that reaches its target). run_jobs reads a lane's qe
 * wherever its gmax is above 0, but uses it only where gmax reaches thr: pass 0's merge also
 * compares a lower lane's qe to break a tie, but that parent scores below minsc and its qe has
 * no consumer, and a pass-1 lane below its target is rerun through kswv. */
struct rb512_lane {
    const uint8_t *qry, *ref;
    int32_t len2, quanta, nrows, oe;
    uint8_t target, thr;
};

/* One group: inputs as run_jobs computes them for its lanes [0, nl), outputs per lane. kq is the
 * band index of the lane's query-end cell (run_jobs' kb_chunk * 255 + kb_off - 1); te, the row
 * within the group's rows. When rows is set, RL holds each lane's row maxima lane-major at
 * RL + l * rls, zero past the lane's nrows up to rls (the AVX2 path's rb_rows_to_lane_major
 * contract); RL stays valid until this state's next call. */
struct rb512_group {
    int nl, W, NR, omax, ominq, omaskq;
    bool early, asym, rows;
    rb512_scoring sc;
    rb512_lane lane[RB512_L];
    uint8_t gmax[RB512_L];
    uint16_t te[RB512_L];
    int32_t kq[RB512_L];
    const uint8_t *RL;
    int32_t rls;
};

/* The kernel's scratch and one group's arguments, owned by a RescueBandBatch (see s512_ there for
 * why it is not a thread_local). new allocates nothing else; free takes NULL. */
struct rb512_state;
rb512_state *rescue_band_state512_new();
void rescue_band_state512_free(rb512_state *s);
rb512_group &rescue_band_state512_group(rb512_state *s);

/* Run the state's group (rb_dp_wave2 at 64 lanes); returns the cells computed per lane, as the
 * AVX2 kernels do. Call only at the AVX-512BW tier. */
long rescue_band_group512(rb512_state *s);

/* Kernel-level entry point for rescue_band_kernel_eq: run the 64-lane rb_dp_wave2 on an SoA group
 * already built (A: P positions x 64 query codes with the AVX2 kernel's pad codes, REF: NR rows x
 * 64 reference codes; both readable to a multiple of 16 rows). Fills gmax, te, kq (for every lane
 * whose gmax is above 0; thr is not read, and a caller compares kq only where gmax reaches it) and
 * R (NR rows x 64 row maxima, position-major). Uses its own state (single-threaded test use only). */
struct rb512_kernel_io {
    const uint8_t *A, *REF;
    int W, NR, omax, ominq, omaskq;
    bool early;
    rb512_scoring sc;
    uint8_t target[RB512_L];
    uint8_t thr[RB512_L];
    uint8_t gmax[RB512_L];
    uint16_t te[RB512_L];
    int32_t kq[RB512_L];
    uint8_t *R;
};
long rescue_band_kernel512(rb512_kernel_io &io);

#endif
#endif
