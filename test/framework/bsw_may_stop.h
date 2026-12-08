// test/framework/bsw_may_stop.h
//
// Whether a banded-SW kernel call may have stopped a lane on the clip bound, which
// decides how a kernel test compares its results (bwa_tests::same_result in
// ext_result.h). Its own header, needing only the kernel interface and the stop's
// switch, so the standalone kernel tests can share it without bsw_batch.h's
// dependencies.

#ifndef BWA_TESTS_BSW_MAY_STOP_H
#define BWA_TESTS_BSW_MAY_STOP_H

#include "bandedSWA.h"
#include "bsw_compact.h"   // bsw_exact_stop_enabled

namespace bwa_tests {

/// Whether the last `width`-bit call on `bsw` may have stopped a lane on the clip bound: an 8-bit
/// call, with the exact lane stop on, that ran an 8-bit compaction driver (lane_compaction8_ran;
/// the plain wrapper has no exact stop). Read it after the call it describes, before the next one.
/// The exact-stop counter (lane_compaction_counts().xstops) cannot tell: the AVX2 driver's
/// one-group and narrow-band runs stop lanes without counting them. The 16-bit kernels have no
/// arm 2.
inline bool bsw8_may_stop(const IBandedPairWiseSW &bsw, int width = 8)
{
    return width == 8 && bsw_exact_stop_enabled() && bsw.lane_compaction8_ran();
}

} // namespace bwa_tests

#endif
