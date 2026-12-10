/* SPDX-License-Identifier: MIT */
#ifndef BWAMEM3_BAM_THREADS_DEFAULT_H
#define BWAMEM3_BAM_THREADS_DEFAULT_H

/* Resolve --bam-threads, the BGZF deflate pool for --bam output, from the final
 * option values. `user_value` is the parsed --bam-threads, or -1 when it was not
 * given; an explicit value, 0 included, is always returned as is.
 *
 * Unset, the pool is sized from the compression level and -t:
 *   - level 0:    0 (stored blocks, nothing to deflate);
 *   - levels 1-3: max(2, n_threads / 8);
 *   - levels 4-9: max(4, n_threads / 4).
 *
 * Deflate work per output is fixed while alignment gets faster with -t, and it
 * grows with the level, so the pool scales with both. The floors keep the
 * deflate off the critical path at low -t: on real chr21 read pairs at -t 8
 * (Zen 4 and Graviton4, clang 19), one deflate thread left --bam=6 at 5.9x the
 * wall of SAM output (65 s vs 11 s), and 4 threads brought it to 1.6x; see
 * docs/src/whats-different/features.md. The pool's threads only deflate; the
 * records and their order are the same for every pool size (htslib's ordered
 * thread pool). */
static inline int bam_threads_resolve(int user_value, int bam_level, int n_threads)
{
    if (user_value >= 0) return user_value;
    if (bam_level <= 0) return 0;
    if (bam_level <= 3) return n_threads / 8 > 2 ? n_threads / 8 : 2;
    return n_threads / 4 > 4 ? n_threads / 4 : 4;
}

#endif /* BWAMEM3_BAM_THREADS_DEFAULT_H */
