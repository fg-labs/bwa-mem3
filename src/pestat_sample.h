/* The read-name hash `bwa-mem3 pestat` samples pairs by: the one
 * `samtools view -s` subsamples by. */
#ifndef BWA_MEM3_PESTAT_SAMPLE_H
#define BWA_MEM3_PESTAT_SAMPLE_H

#include <stdint.h>
#include "khash.h"

/* Wang(X31(name) ^ seed), on the name with any /1 or /2 suffix already removed
 * (the reader strips it, as the name in a SAM record is stripped), XORed with the
 * seed taken modulo 2^32. At seed 0 this is exactly samtools' hash. samtools
 * replaces a nonzero seed with the C library's rand() after srand(seed), which
 * differs between platforms, so a nonzero seed is used here as given.
 *
 * X31 hashes the name's bytes as plain `char`, as samtools (htslib's khash) does,
 * so pestat keeps samtools' selection on every platform. For a name with a byte
 * >= 0x80 the hash then depends on whether `char` is signed (x86-64, Apple
 * arm64) or unsigned (Linux aarch64), as samtools' does; ASCII names hash the
 * same everywhere. */
static inline uint32_t pestat_name_hash(const char *name, uint32_t seed)
{
    return (uint32_t) __ac_Wang_hash((khint_t)(__ac_X31_hash_string(name) ^ seed));
}

/* Whether `samtools view -s` keeps, at fraction `frac`, a read whose name hashes
 * to `h`. */
static inline int pestat_hash_keeps_fraction(uint32_t h, double frac)
{
    return (double)(h & 0xffffff) / 0x1000000 < frac;
}

#endif
