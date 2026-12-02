/* seed_jump_pack.h -- the read-side arithmetic of a seed jump-table lookup:
 * the 2-bit code of a run of read bases, and whether a run holds a base that
 * is not A, C, G or T.
 * A read base is one byte, 0..3 for ACGT and 4 or more otherwise.
 *
 * Both take the run a word at a time when it is at least eight bases long:
 * a walk packs seed_jump_depth (12 by default on hg38) bases at every start,
 * and the byte-at-a-time loop was a load, a shift and a branch per base. Only
 * bytes inside [q, q + n) are read: a run that is not a multiple of eight ends
 * with a word that overlaps the one before it. */

#ifndef BWA_MEM3_SEED_JUMP_PACK_H
#define BWA_MEM3_SEED_JUMP_PACK_H

#include <stdint.h>
#include <string.h>

namespace seed_jump_pack_detail {

/* Bit 2 and up of every byte: set in a word iff one of its bases is >= 4. */
static const uint64_t NON_ACGT = 0xFCFCFCFCFCFCFCFCULL;

#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
#define SEED_JUMP_PACK_WORDS 1
static inline uint64_t load8(const uint8_t *q)
{
    uint64_t w;
    memcpy(&w, q, 8);
    return w;
}

/* The 16-bit code of the eight bases in w (the word loaded from their
 * address), first base most significant, each base taken as its low two bits.
 * After the byte swap the first base is the top byte; three shift-and-merge
 * steps then close the six-bit gaps between the 2-bit fields, pairing bytes,
 * then pairs, then halves. */
static inline uint32_t pack8(uint64_t w)
{
    uint64_t x = __builtin_bswap64(w) & 0x0303030303030303ULL;
    x = (x | (x >> 6)) & 0x000F000F000F000FULL;
    x = (x | (x >> 12)) & 0x000000FF000000FFULL;
    return (uint32_t)((x | (x >> 24)) & 0xFFFFu);
}
#else
#define SEED_JUMP_PACK_WORDS 0
#endif

} // namespace seed_jump_pack_detail

/* The 2-bit code of q[0..n), first base most significant, each base taken as
 * its low two bits, for 0 <= n <= 16. *any is >= 4 iff one of the n bases is
 * >= 4 (its value is otherwise unspecified: callers only compare it with 4). */
static inline uint32_t seed_jump_pack(const uint8_t *q, int32_t n, uint32_t *any)
{
#if SEED_JUMP_PACK_WORDS
    if (n >= 8 && n <= 16) {
        using namespace seed_jump_pack_detail;
        /* q[0..8) and q[n - 8..n): the second word's last n - 8 bases are the
         * run's last n - 8, so they are the code's low 2 * (n - 8) bits. */
        const uint64_t w0 = load8(q), w1 = load8(q + n - 8);
        const int sh = 2 * (n - 8);
        *any = ((w0 | w1) & NON_ACGT) != 0 ? 4u : 0u;
        return (pack8(w0) << sh) | (pack8(w1) & ((1u << sh) - 1u));
    }
#endif
    uint32_t code = 0, a = 0;
    for (int32_t i = 0; i < n; i++) {
        code = (code << 2) | (q[i] & 3u);
        a |= q[i];
    }
    *any = a;
    return code;
}

/* >= 4 iff one of q[0..n) is >= 4 (n <= 0: no base, so 0). The value is
 * otherwise unspecified. */
static inline uint32_t seed_run_non_acgt(const uint8_t *q, int32_t n)
{
#if SEED_JUMP_PACK_WORDS
    if (n >= 8) {
        using namespace seed_jump_pack_detail;
        uint64_t w = load8(q + n - 8);
        /* Unsigned, so i + 8 cannot overflow for n near INT32_MAX: i < n, so
         * i + 8 < 2^31 + 8. (A signed i + 8 would; i < n - 8 is also safe but
         * changes the release code of the jump planner.) */
        for (uint32_t i = 0; i + 8 < (uint32_t)n; i += 8) w |= load8(q + i);
        return (w & NON_ACGT) != 0 ? 4u : 0u;
    }
#endif
    uint32_t a = 0;
    for (int32_t i = 0; i < n; i++) a |= q[i];
    return a;
}

#endif // BWA_MEM3_SEED_JUMP_PACK_H
