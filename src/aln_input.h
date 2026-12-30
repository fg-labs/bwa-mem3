/* aln_input.h: tell a SAM, BAM or CRAM file from FASTQ/FASTA by the start of
 * its decompressed bytes.
 *
 * The FASTQ parsers skip to the first '@' or '>' and take what follows as a
 * record, so an alignment file reads as junk records and a clean end of
 * input. mem and pestat call this once per input file, before the first record
 * is parsed.
 *
 * It must never name a valid FASTQ or FASTA, so whatever it cannot tell for
 * certain is not an alignment file. Those formats start with '@' or '>':
 *   - BAM is "BAM\1" and CRAM is "CRAM" then a binary major version, neither of
 *     which starts with '@' or '>'.
 *   - SAM without a header starts with an alignment line: 11 or more
 *     tab-separated fields, the 2nd (FLAG), 4th (POS) and 5th (MAPQ) numeric.
 *     One whose first read name starts with '>' is not recognized.
 *     The bytes may end inside a long read's line, even in its CIGAR (the 6th
 *     field), so a line cut there needs only its first five fields.
 *   - SAM with a header is not decided by its first line: "@RG\tID:x" is also
 *     the name line of a FASTQ read called "RG" whose comment is a tag (as -C
 *     passes on). The next line decides. In a FASTQ or FASTA it is sequence, so
 *     it is not another header line, not an alignment line, and not missing.
 */
#ifndef ALN_INPUT_H
#define ALN_INPUT_H

#include <ctype.h>
#include <stddef.h>
#include <string.h>

/* The SAM header line types. */
static inline int aln_input_sam_type(const char *s)
{
    return !memcmp(s, "HD", 2) || !memcmp(s, "SQ", 2) || !memcmp(s, "RG", 2) ||
           !memcmp(s, "PG", 2) || !memcmp(s, "CO", 2);
}

/* 1 if the line s[0, n) is a SAM header line: '@', a type, a tab, and (except
 * for @CO, whose text is free) tab-separated "XX:value" fields. */
static inline int aln_input_sam_header_line(const char *s, size_t n)
{
    if (n < 4 || s[0] != '@' || !aln_input_sam_type(s + 1) || s[3] != '\t') return 0;
    if (s[1] == 'C') return 1;
    for (size_t i = 3; i < n; ) {   /* s[i] is the tab before a field */
        if (n - i < 4 || !isalpha((unsigned char)s[i + 1]) ||
            !isalnum((unsigned char)s[i + 2]) || s[i + 3] != ':') return 0;
        const char *t = (const char *)memchr(s + i + 1, '\t', n - i - 1);
        i = t ? (size_t)(t - s) : n;
    }
    return 1;
}

/* 1 if the line s[0, n) is a SAM alignment line (its fields as above). cut: the
 * line goes on after s[n - 1], in input not seen here. */
static inline int aln_input_sam_record_line(const char *s, size_t n, int cut)
{
    int field = 1;
    size_t start = 0;
    for (size_t i = 0; i <= n; ++i) {
        if (i < n && s[i] != '\t') {
            if ((field == 2 || field == 4 || field == 5) && !isdigit((unsigned char)s[i])) return 0;
            continue;
        }
        if (i == n && cut) return field >= 6;   /* FLAG, POS and MAPQ are whole and numeric */
        if (i == start) return 0;   /* no SAM field is empty */
        if (field == 11) return 1;
        ++field;
        start = i + 1;
    }
    return 0;
}

/* "BAM", "CRAM" or "SAM" if an input that starts with the n bytes at p is one,
 * else NULL. at_end: the input holds nothing after them. */
static inline const char *aln_input_format(const unsigned char *p, size_t n, int at_end)
{
    const char *s = (const char *)p;
    if (n >= 4 && !memcmp(s, "BAM\1", 4)) return "BAM";
    if (n >= 5 && !memcmp(s, "CRAM", 4) && p[4] >= 1 && p[4] <= 8) return "CRAM";
    if (n == 0 || s[0] == '>') return NULL;

    const char *nl = (const char *)memchr(s, '\n', n);
    const size_t line = nl ? (size_t)(nl - s) : n;
    if (s[0] != '@') return aln_input_sam_record_line(s, line, !nl && !at_end) ? "SAM" : NULL;
    if ((nl == NULL && !at_end) || !aln_input_sam_header_line(s, line)) return NULL;

    const size_t next = nl ? line + 1 : n;
    if (next == n) return at_end ? "SAM" : NULL;   /* a header and no reads */
    const char *nl2 = (const char *)memchr(s + next, '\n', n - next);
    const size_t line2 = nl2 ? (size_t)(nl2 - s) - next : n - next;
    if (line2 >= 4 && s[next] == '@')
        return aln_input_sam_type(s + next + 1) && s[next + 3] == '\t' ? "SAM" : NULL;
    return aln_input_sam_record_line(s + next, line2, !nl2 && !at_end) ? "SAM" : NULL;
}

/* The file extension of a format aln_input_format returned. */
static inline const char *aln_input_ext(const char *fmt)
{
    return fmt[0] == 'B' ? "bam" : fmt[0] == 'C' ? "cram" : "sam";
}

#endif /* ALN_INPUT_H */
