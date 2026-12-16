/* The FASTQ/FASTA parser corpus shared by fr_fastq_diff_test.c (fr_fastq
 * against kseq) and fr_fastq_src_test.c (a caller-supplied byte source against
 * a fast_reader): adversarial hand-written cases (single- and multi-line FASTQ
 * and FASTA, comments, CRLF, blank lines, a missing final newline, leading junk,
 * a truncated quality, a header byte as the last byte, a last record cut before
 * its '+' line) and a deterministic random payload. Header-only; each
 * test includes it once. */
#ifndef FR_FASTQ_CORPUS_H
#define FR_FASTQ_CORPUS_H

#include <stddef.h>

typedef struct { const char *name; const char *payload; size_t len; } case_t;

#define LIT(name, lit) { (name), (lit), sizeof(lit) - 1 }

static const case_t CASES[] = {
    LIT("basic single-line FASTQ",
        "@r1\nACGTACGT\n+\nIIIIIIII\n"
        "@r2\nTTTTGGGG\n+\nFFFFFFFF\n"
        "@r3\nCCCCAAAA\n+\n########\n"),
    LIT("readno suffixes /1 /2",
        "@read1/1\nACGT\n+\nIIII\n@read1/2\nTTGG\n+\nFFFF\n"),
    LIT("with comment",
        "@r1 here is a comment\nACGT\n+\nIIII\n@r2 1:N:0:ACGT\nTTGG\n+\nFFFF\n"),
    LIT("multiple spaces before comment", "@r1   spaced comment\nACGT\n+\nIIII\n"),
    LIT("tab before comment",             "@r1\tfield2\tfield3\nACGT\n+\nIIII\n"),
    LIT("empty comment (trailing space)", "@r1 \nACGT\n+\nIIII\n"),
    LIT("FASTA single-line",              ">s1\nACGTACGT\n>s2\nTTTTGGGG\n"),
    LIT("FASTA multi-line seq",           ">s1 desc\nACGT\nTTGG\nCCAA\n>s2\nGGGG\nTTTT\n"),
    LIT("multi-line FASTQ seq and qual",  "@r1\nACGT\nTTGG\n+\nIIII\nFFFF\n@r2\nCCCC\n+\nHHHH\n"),
    LIT("CRLF line endings",              "@r1\r\nACGT\r\n+\r\nIIII\r\n@r2\r\nTTGG\r\n+\r\nFFFF\r\n"),
    LIT("multi-line seq and qual with CRLF", "@r1\r\nACGT\r\nTTGG\r\n+\r\nIIII\r\nFFFF\r\n@r2\r\nCCCC\r\n+\r\nHHHH\r\n"),
    LIT("blank lines between records",    "@r1\nACGT\n+\nIIII\n\n@r2\nTTGG\n+\nFFFF\n"),
    LIT("no trailing newline",            "@r1\nACGT\n+\nIIII\n@r2\nTTGG\n+\nFFFF"),
    LIT("leading junk before first header", "; comment line\n# another\n@r1\nACGT\n+\nIIII\n"),
    LIT("lowercase and N in seq",         "@r1\nacgtNNNNACGT\n+\nIIIIIIIIIIII\n"),
    LIT("qual chars include @ and +",     "@r1\nACGTACGT\n+\n@@++!!~~\n@r2\nTTTTGGGG\n+\n++++@@@@\n"),
    LIT("plus line with trailing text",   "@r1\nACGT\n+r1 same name\nIIII\n"),
    LIT("truncated final qual (kseq -2)", "@r1\nACGT\n+\nIIII\n@r2\nACGTACGT\n+\nIIII\n"),
    LIT("single record, no comment, exact", "@only\nA\n+\nI\n"),
    /* A record-start byte as the very last byte of the input: kseq's name read
     * finds nothing and stops cleanly. With any byte after it (even only a
     * newline) kseq emits a record, empty name included. After a FASTQ record,
     * an '@' there (alone, or with a newline) is a record cut before its '+'
     * line: malformed. */
    LIT("lone @ only",                     "@"),
    LIT("lone > only",                     ">"),
    LIT("lone @ newline only",             "@\n"),
    LIT("lone > newline only",             ">\n"),
    LIT("FASTQ then lone @ at EOF",        "@a\nAC\n+\nII\n@"),
    LIT("FASTQ then lone > at EOF",        "@a\nAC\n+\nII\n>"),
    LIT("FASTQ then lone @ newline",       "@a\nAC\n+\nII\n@\n"),
    LIT("FASTQ then lone > newline",       "@a\nAC\n+\nII\n>\n"),
    LIT("FASTA then lone > at EOF",        ">a\nAC\n>"),
    LIT("FASTA then lone @ at EOF",        ">a\nAC\n@"),
    LIT("FASTA then lone > newline",       ">a\nAC\n>\n"),
    LIT("FASTA then lone @ newline",       ">a\nAC\n@\n"),
    LIT("FASTA '>' inside the last sequence line", ">a\nAC>"),
    LIT("FASTQ then @ space at EOF",       "@a\nAC\n+\nII\n@ "),
    LIT("FASTA then > CR at EOF",          ">a\nAC\n>\r"),
    LIT("junk then lone @ at EOF",         "junk\n@"),
    LIT("FASTQ then junk then lone @",     "@a\nAC\n+\nII\njunk\n@"),
    /* An '@' record that reaches end of input before its '+' line, after a
     * record with one: cut inside its header or sequence, malformed. */
    LIT("cut: in sequence, no newline",    "@a\nAC\n+\nII\n@b\nAC"),
    LIT("cut: end of sequence line",       "@a\nAC\n+\nII\n@b\nAC\n"),
    LIT("cut: after header line",          "@a\nAC\n+\nII\n@b x\n"),
    LIT("cut: inside header",              "@a\nAC\n+\nII\n@b"),
    LIT("cut: inside comment",             "@a\nAC\n+\nII\n@b x"),
    LIT("cut: multi-line sequence",        "@a\nAC\n+\nII\n@b\nAC\nGT"),
    LIT("cut: CRLF",                       "@a\r\nAC\r\n+\r\nII\r\n@b\r\nAC\r\n"),
    LIT("cut: after blank lines",          "@a\nAC\n+\nII\n\n\n@b\nAC"),
    LIT("cut: after an empty FASTQ record", "@a\n\n+\n\n@b\nAC"),
    LIT("cut: after FASTA then FASTQ",     ">f\nAC\n@a\nAC\n+\nII\n@b\nAC"),
    LIT("cut: after FASTQ then FASTA",     "@a\nAC\n+\nII\n>f\nAC\n@b\nAC"),
    LIT("cut: lone @ after FASTQ then FASTA", "@a\nAC\n+\nII\n>f\nAC\n@"),
    /* Not cuts: read as kseq reads them. */
    LIT("FASTQ then > record at EOF",      "@a\nAC\n+\nII\n>b\nAC"),
    LIT("FASTQ, @ record with no + mid-file", "@a\nAC\n+\nII\n@b\nAC\n@c\nGT\n+\nJJ\n"),
    LIT("single FASTQ record cut (no + yet)", "@a\nACGT"),
    LIT("@-headed FASTA",                  "@s1\nACGT\n@s2\nGGTT\n"),
    LIT("@-headed FASTA, no final newline", "@s1\nACGT\n@s2\nGG"),
    LIT("@-headed FASTA, multi-line",      "@s1 d\nAC\nGT\n@s2\nTT\nAA"),
    LIT("@-headed FASTA, then lone @",     "@s1\nACGT\n@"),
    LIT("FASTA then @-headed record at EOF", ">s1\nACGT\n@s2\nGG"),
};

/* Deterministic LCG so the fuzz corpus is reproducible across runs. */
static unsigned long g_rng = 0x9e3779b97f4a7c15UL;
static unsigned rnd(unsigned mod) { g_rng = g_rng * 6364136223846793005UL + 1; return (unsigned)((g_rng >> 33) % mod); }

/* Build a payload of random-but-valid FASTQ/FASTA records: varied name, seq and
 * qual lengths (qual always matches seq), optional comments, occasional FASTA
 * records. Exercises every field-length boundary against kseq. */
static size_t make_fuzz_payload(char *out, size_t cap)
{
    static const char BASES[] = "ACGTNacgtn";
    static const char QUALS[] = "!#$%&()*+,-./0123456789:;<=>?@ABCDEFGHIIIII";
    size_t n = 0;
    while (n + 1024 < cap) {
        int fasta = (rnd(5) == 0);
        out[n++] = fasta ? '>' : '@';
        int namelen = 1 + (int)rnd(20);
        for (int j = 0; j < namelen; j++) out[n++] = (char)('a' + rnd(26));
        if (rnd(2)) { out[n++] = '/'; out[n++] = (char)('1' + rnd(2)); } /* sometimes /1 or /2 */
        if (rnd(3) == 0) { out[n++] = ' '; int cl = (int)rnd(15); for (int j = 0; j < cl; j++) out[n++] = (char)('A' + rnd(40)); }
        out[n++] = '\n';
        int seqlen = (int)rnd(40);
        for (int j = 0; j < seqlen; j++) out[n++] = BASES[rnd(sizeof BASES - 1)];
        out[n++] = '\n';
        if (!fasta) {
            out[n++] = '+'; out[n++] = '\n';
            for (int j = 0; j < seqlen; j++) out[n++] = QUALS[rnd(sizeof QUALS - 1)];
            out[n++] = '\n';
        }
    }
    return n;
}

#endif /* FR_FASTQ_CORPUS_H */
