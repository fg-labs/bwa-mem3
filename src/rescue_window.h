/* --max-rescue-window: the cap on a mate-rescue job's reference window.
 *
 * Mate rescue searches, for each anchor and each usable pair orientation r, the reference window
 * where the insert-size bounds [pes[r].low, pes[r].high] put the mate: [rb + low, rb + high +
 * l_mate) or [rb - high - l_mate, rb - low) around the anchor's rb (mem_matesw_batch_pre and
 * mem_matesw_batch_post in bwamem_pair.cpp). Either way the window is high - low + l_mate bases
 * long before it is clipped to the reference, whatever the anchor's position, so the cap is a
 * function of the orientation's bounds and the mate's length only: every anchor of a batch (the
 * bounds are inferred per batch) drops the same orientations for a given mate length, and the two
 * halves of the rescue, which each work out the window again, always agree on it.
 *
 * The length is taken before clipping, not after, so an anchor near a contig end, whose window the
 * clip shortens, is not rescued where the same anchor elsewhere would not be; and before
 * --rescue-kmer narrowing, which needs the window fetched and scanned (the work the cap exists to
 * avoid) and which is data-dependent. Overview and gate: docs/src/developer-guide/rescue.md. */
#ifndef BWA_MEM3_RESCUE_WINDOW_H
#define BWA_MEM3_RESCUE_WINDOW_H

#include <stdint.h>

/* The reference window [*rb, *re) mate rescue searches for orientation r (0..3) around an anchor
 * starting at anchor_rb, with insert-size bounds [low, high] and a mate of l_mate bases, before
 * it is clipped to the reference. r>>1 != (r&1) means the mate is reverse-complemented, and
 * !(r>>1) that it lies at the larger coordinate. Both halves of the rescue (mem_matesw_batch_pre
 * and mem_matesw_batch_post) compute their windows here, and mem_rescue_window_dropped measures
 * the same window, so the cap and the windows cannot drift apart. */
static inline void mem_rescue_window_bounds(int r, int64_t anchor_rb, int low, int high, int l_mate,
                                            int64_t *rb, int64_t *re)
{
    const int is_rev = (r >> 1) != (r & 1), is_larger = !(r >> 1);
    if (!is_rev) {
        *rb = is_larger ? anchor_rb + low : anchor_rb - high;
        // on the same strand, the end leaves room for the mate
        *re = (is_larger ? anchor_rb + high : anchor_rb - low) + l_mate;
    } else {
        *rb = (is_larger ? anchor_rb + low : anchor_rb - high) - l_mate; // likewise, opposite strands
        *re = is_larger ? anchor_rb + high : anchor_rb - low;
    }
}

/* Whether --max-rescue-window drops a mate-rescue job: max_window > 0 and the job's window
 * (mem_rescue_window_bounds, high - low + l_mate bases in every orientation and at any anchor),
 * is longer than max_window. A window exactly max_window long is kept. max_window 0 (the default)
 * drops nothing. The arithmetic is 64-bit, so no int bounds can overflow it. */
static inline bool mem_rescue_window_dropped(int max_window, int pes_low, int pes_high, int l_mate)
{
    if (max_window <= 0) return false;
    int64_t rb, re;
    mem_rescue_window_bounds(0, 0, pes_low, pes_high, l_mate, &rb, &re);
    return re - rb > (int64_t)max_window;
}

#endif /* BWA_MEM3_RESCUE_WINDOW_H */
