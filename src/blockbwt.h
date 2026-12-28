#ifndef BLOCKBWT_H
#define BLOCKBWT_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* BWT and sampled suffix array of a 2-bit text, without its suffix array.
 *
 * Rows are 0..len: row 0 is the empty suffix, as in a BWT with one sentinel.
 */
typedef struct blockbwt_s {
	uint64_t len, primary; // primary: the row of the sentinel, which is 0 in bwt[]
	int sa_bit;     // the sampling of ssa[]
	int64_t acc[5]; // acc[c]: how many bases are smaller than c
	uint64_t *bwt;  // malloc'ed; row i is bits 2*(i%32) and 2*(i%32)+1 of bwt[i/32]
	uint64_t *ssa;  // malloc'ed; ssa[i] is the suffix at row i<<sa_bit; ssa[0] is len
} blockbwt_t;

/* text: base i is bits 63-2*(i%32) and 62-2*(i%32) of text[i/32]; it needs
 * len/32+3 words, zero past the end. batch: about how many suffixes to sort at
 * once, at least 1; there are at most len/batch passes over the text, rounded up,
 * after one or more that count. Whatever the text, the peak is text[], ssa[], 0.5
 * bytes per base, 14 bytes per suffix of a batch (of at least 16384 per thread) and
 * 9 MB per thread; or, if more, text[] and 1.6 bytes per base.
 *
 * Returns 0, or
 *  -1 when out of memory;
 *  -2 when batch or sa_bit is out of range, or the text empty or too long (over
 *     600 Gbases);
 *  -3 when a part did not get as many suffixes as were counted for it: a bug, or
 *     text[] changed during the build. */
int blockbwt_build(const uint64_t *text, int64_t len, int64_t batch, int sa_bit, int n_thread, int verbose, blockbwt_t *out);

#ifdef __cplusplus
}
#endif

#endif
