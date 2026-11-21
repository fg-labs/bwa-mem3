// test/framework/ext_result.h
//
// The six result fields of one seed extension -- what scalarBandedSWA and
// ksw_extend2 return through their out-parameters and what getScores8 /
// getScores16 write back into a SeqPair. Shared by the extension-ladder model,
// the batch scorer and the bandedSWA kernel tests that hold a scalar oracle
// per pair.

#ifndef BWA_TESTS_EXT_RESULT_H
#define BWA_TESTS_EXT_RESULT_H

namespace bwa_tests {

struct ExtResult {
    int score, qle, tle, gtle, gscore, max_off;
    bool operator==(const ExtResult &o) const {
        return score == o.score && qle == o.qle && tle == o.tle && gtle == o.gtle &&
               gscore == o.gscore && max_off == o.max_off;
    }
};

/* Whether the extension callers clip a result (bwamem.cpp: the ladder and probe-rung finalizers and
 * band_cert_accept): they read gscore only through "gscore <= 0 || gscore <= score - pen_clip" and gtle
 * only when that test fails, with pen_clip the kernel object's end bonus (or the smaller of the two
 * directions', which is no larger). */
inline bool clipped_for_caller(const ExtResult &r, int pen_clip) {
    return r.gscore <= 0 || r.gscore <= r.score - pen_clip;
}

/* Two results the callers cannot tell apart: score, qle, tle and max_off equal, and gscore and gtle equal
 * unless both are clipped. The 8-bit lane-compaction drivers stop a lane once its final gscore is bound to
 * be clipped (the exact lane stop's arm 2, see bsw8_exact_stop_neon), so on such a lane gscore and gtle
 * are the query-end capture at the stop, not the full run's; every other field is exact. */
inline bool same_for_caller(const ExtResult &a, const ExtResult &b, int pen_clip) {
    if (a.score != b.score || a.qle != b.qle || a.tle != b.tle || a.max_off != b.max_off) return false;
    if (clipped_for_caller(a, pen_clip) && clipped_for_caller(b, pen_clip)) return true;
    return a.gscore == b.gscore && a.gtle == b.gtle;
}

/* Whether the clip-bound stop may have moved a clipped lane's gscore / gtle: the 8-bit call may have
 * stopped lanes (`lane_stops`, bsw8_may_stop in bsw_may_stop.h: the exact lane stop is on and the
 * call ran an 8-bit compaction driver) and the end bonus is at most 255. Above 255 arm 2 is off (no
 * 8-bit maxScore minus it is nonnegative), so those calls are held to every field, which is where
 * arm 1 alone is checked exactly. The one place that rule lives: every relaxed comparison asks it. */
inline bool clip_stop_may_move(bool lane_stops, int pen_clip) {
    return lane_stops && pen_clip <= 255;
}

/* The comparison a kernel test holds a result to: same_for_caller where clip_stop_may_move, every
 * field exactly everywhere else: the stop off, the plain wrapper (compaction off, a call the driver
 * does not take, the x86 128-bit tiers) and the 16-bit kernels (arm 1 only). */
inline bool same_result(const ExtResult &a, const ExtResult &b, int pen_clip, bool lane_stops) {
    return clip_stop_may_move(lane_stops, pen_clip) ? same_for_caller(a, b, pen_clip) : a == b;
}

/* The six result fields of anything that carries them under these names (a SeqPair after a kernel
 * call), so tests need not copy them field by field. */
template <class P>
inline ExtResult ext_result_of(const P &p) {
    ExtResult r;
    r.score = p.score; r.qle = p.qle; r.tle = p.tle; r.gtle = p.gtle; r.gscore = p.gscore; r.max_off = p.max_off;
    return r;
}

} // namespace bwa_tests

#endif
