/* SPDX-License-Identifier: MIT */
#ifndef BWAMEM3_CIGAR_UTIL_H
#define BWAMEM3_CIGAR_UTIL_H

#include <stdint.h>

/* BAM CIGAR encoding (SAM spec section 4.2): len << 4 | op, with ops
 * 0=M 1=I 2=D 3=N 4=S 5=H 6=P 7== 8=X; htslib's B (9) is not a SAM op. These
 * stand in for htslib's BAM_C* macros and bam_cigar_* helpers so alignment-core
 * code can use BAM CIGAR encoding without htslib headers; the names differ from
 * htslib's so both can be included in one file. The cigar_bam_* helpers apply to
 * BAM-encoded CIGARs only, not to bwa-mem3's own encoding above. */
enum {
    CIGAR_BAM_MATCH = 0, CIGAR_BAM_INS = 1, CIGAR_BAM_DEL = 2, CIGAR_BAM_REF_SKIP = 3,
    CIGAR_BAM_SOFT_CLIP = 4, CIGAR_BAM_HARD_CLIP = 5, CIGAR_BAM_PAD = 6,
    CIGAR_BAM_EQUAL = 7, CIGAR_BAM_DIFF = 8
};

/* bwa-mem3 CIGAR op encoding is 0=M, 1=I, 2=D, 3=S, 4=H.
 * BAM's is 0=M, 1=I, 2=D, 3=N, 4=S, 5=H. Remap on emit. */
static const uint32_t BAM_OP_FROM_MEM[5] = { CIGAR_BAM_MATCH, CIGAR_BAM_INS, CIGAR_BAM_DEL,
                                             CIGAR_BAM_SOFT_CLIP, CIGAR_BAM_HARD_CLIP };

/* Reference length on a bwa-mem3-encoded CIGAR (op 0=M consumes ref + matches;
 * op 2=D consumes ref only). bwa-mem3 never emits =/X so only op 0 and 2 count. */
static inline int64_t cigar_ref_len_mem(const uint32_t *cigar, int n)
{
    int64_t l = 0;
    for (int i = 0; i < n; ++i) {
        int op = cigar[i] & 0xf;
        if (op == 0 || op == 2) l += cigar[i] >> 4;
    }
    return l;
}

/* Query length on a bwa-mem3-encoded CIGAR: every op but 2=D. Op 4 is H here
 * (not BAM's S), and it is counted on purpose, so a CIGAR whose clips cover
 * the whole read gives the read's length. Unlike htslib's bam_cigar2qlen,
 * which takes BAM op codes and leaves H out. */
static inline int cigar_query_len_mem(const uint32_t *cigar, int n)
{
    int l = 0;
    for (int i = 0; i < n; ++i)
        if ((cigar[i] & 0xf) != 2) l += (int)(cigar[i] >> 4);
    return l;
}

/* Longest M-run on a bwa-mem3-encoded CIGAR. */
static inline int cigar_longest_m_mem(const uint32_t *cigar, int n)
{
    int longest = 0;
    for (int i = 0; i < n; ++i) {
        if ((cigar[i] & 0xf) == 0 && (int)(cigar[i] >> 4) > longest)
            longest = (int)(cigar[i] >> 4);
    }
    return longest;
}

static inline int cigar_bam_op(uint32_t c) { return (int) (c & 0xf); }
static inline uint32_t cigar_bam_oplen(uint32_t c) { return c >> 4; }
/* len must be in [1, 2^28): longer lengths lose their high bits, and SAM
 * forbids zero-length ops. */
static inline uint32_t cigar_bam_gen(uint32_t len, int op) { return len << 4 | (uint32_t) op; }

/* Bit 0: the op consumes query; bit 1: it consumes reference (htslib's
 * bam_cigar_type). M, = and X are 3; I and S are 1; D and N are 2; H and P are 0.
 * op must be in 0..15, as cigar_bam_op returns. */
static inline int cigar_bam_type(int op) { return (int) ((0x3C1A7u >> (op << 1)) & 3); }

/* The op code of a SAM CIGAR op character, or -1 for any other byte. */
static inline int cigar_bam_op_from_char(unsigned char ch)
{
    switch (ch) {
    case 'M': return CIGAR_BAM_MATCH;
    case 'I': return CIGAR_BAM_INS;
    case 'D': return CIGAR_BAM_DEL;
    case 'N': return CIGAR_BAM_REF_SKIP;
    case 'S': return CIGAR_BAM_SOFT_CLIP;
    case 'H': return CIGAR_BAM_HARD_CLIP;
    case 'P': return CIGAR_BAM_PAD;
    case '=': return CIGAR_BAM_EQUAL;
    case 'X': return CIGAR_BAM_DIFF;
    default:  return -1;
    }
}

#endif
