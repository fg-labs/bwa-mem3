/* Differential test: fr_fastq must parse byte-identically to kseq.
 *
 * kseq is the oracle. For each payload in a deliberately adversarial corpus
 * (single/multi-line FASTQ and FASTA, comments, CRLF, blank lines, missing
 * trailing newline, leading junk, truncated quality, and a '>' or '@' as the
 * last byte of the input, which starts no record, while with any byte after
 * it, even '\n', a record with an empty name is read), we parse the same bytes
 * through kseq and through fr_fastq and assert that every record's
 * name/comment/seq/qual (length AND bytes) matches, that both stop after the
 * same number of records, and that both stop the same way (end of input, or
 * malformed: kseq_read < -1, fr_fastq_next -2). Each parser's own record count
 * (ks->n_rec, fr_fastq_nrec), which input errors report, must equal the records
 * it returned.
 *
 * One deliberate difference, which --legacy-reader shares: once kseq has
 * returned a record with a '+' line, an '@' record that reaches end of input
 * before its own '+' line was cut off inside its header or sequence. Where
 * kseq returns such a record with no quality, or stops at a lone '@' as the
 * input's last byte, fr_fastq must return every record before it and then -2.
 * The oracle reads through kseq_read_reads (src/kseq_reads.h), the same code
 * --legacy-reader runs, which applies that rule on top of kseq_read; so the
 * corpus, the truncation sweep and the fuzz compare fr_fastq with the legacy
 * reader's parse, byte for byte and stop for stop.
 *
 * fr_fastq is parsed twice: straight through, and giving every record back
 * once (fr_fastq_unget) and reading it again, which must change nothing. Run
 * at the tiny buffer sizes below, that covers a record given back after the
 * refills that read it moved the buffer.
 *
 * One thing kseq is no oracle for is checked by itself: a read or decode error
 * in the first buffer ends the parse with -2, also after fr_fastq_peek.
 *
 * Build (standalone — only fr_fastq + fast_reader, no bwa-mem3 link):
 *   make fr_fastq_diff_test   (supplies the zlib-ng include and link flags)
 */
#include "fast_reader.h"
#include "fr_fastq.h"
#include "kseq.h"
#include "kseq_reads.h"
#include "framework/temp_path.h"
#include "gz_test_util.h"
#include "fr_fastq_corpus.h"

#include <assert.h>
#include <fcntl.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

KSEQ_INIT(fast_reader_t *, fast_reader_read)
KSEQ_READS_INIT(static)

#include "reader_link_stubs.h"   /* stage_prof stubs for fast_reader.c */

static int g_fail = 0;

/* A field copied out of a parser (both kseq and fr_fastq reuse their buffers
 * across records, so each record's bytes must be snapshotted immediately). */
typedef struct { char *s; size_t l; int present; } field_t;
typedef struct { field_t name, comment, seq, qual; } rec_t;

/* How a parse ended: at end of input, or on a malformed record. */
enum { END_EOF = 0, END_MALFORMED = 1 };

static field_t dup_field(const char *s, size_t l, int present)
{
    field_t f;
    f.l = l; f.present = present;
    f.s = (char *)malloc(l + 1);
    assert(f.s != NULL);
    if (l) memcpy(f.s, s, l);
    f.s[l] = '\0';
    return f;
}

static void free_rec(rec_t *r)
{
    free(r->name.s); free(r->comment.s); free(r->seq.s); free(r->qual.s);
}

/* Double the record array with overflow- and realloc-failure checks. Both
 * parsers grow `recs` identically, so this keeps the growth path safe in one
 * place: a doubling that wraps int, or a byte count that exceeds SIZE_MAX, or a
 * realloc that fails, all abort rather than under-allocate or leak the original. */
static rec_t *grow_recs(rec_t *recs, int *cap)
{
    int next = (*cap == 0) ? 16 : (*cap * 2);
    if (next <= *cap) abort();                            /* int overflow */
    if ((size_t)next > SIZE_MAX / sizeof(*recs)) abort(); /* size overflow */
    rec_t *tmp = (rec_t *)realloc(recs, (size_t)next * sizeof(*recs));
    if (!tmp) abort();                                    /* realloc failure */
    *cap = next;
    return tmp;
}

/* Parse via kseq_read_reads (kseq plus the cut-record rule, as --legacy-reader
 * reads). *end_out is how it ended, which is how fr_fastq must end. */
static rec_t *parse_kseq(const char *path, int *n_out, int *end_out)
{
    int fd = open(path, O_RDONLY);
    assert(fd >= 0);
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fd, &err);
    assert(fr != NULL);
    kseq_t *ks = kseq_init(fr);

    int cap = 16, n = 0;
    rec_t *recs = (rec_t *)malloc((size_t)cap * sizeof(*recs));
    assert(recs != NULL);
    int64_t r;
    while ((r = kseq_read_reads(ks)) >= 0) {
        if (n == cap) recs = grow_recs(recs, &cap);
        recs[n].name    = dup_field(ks->name.s, ks->name.l, 1);
        recs[n].comment = dup_field(ks->comment.s ? ks->comment.s : "", ks->comment.l, ks->comment.l > 0);
        recs[n].seq     = dup_field(ks->seq.s, ks->seq.l, 1);
        recs[n].qual    = dup_field(ks->qual.s ? ks->qual.s : "", ks->qual.l, ks->qual.l > 0);
        n++;
    }
    /* The record number an input error reports: the records returned. */
    if (ks->n_rec != n) { fprintf(stderr, "    kseq n_rec %lld after %d records\n", (long long)ks->n_rec, n); g_fail = 1; }
    kseq_destroy(ks);
    fast_reader_close(fr);
    *n_out = n;
    *end_out = r < -1 ? END_MALFORMED : END_EOF;
    return recs;
}

/* Parse via fr_fastq. Mirrors the same stop (next() != 1). With `unget`, every
 * record is given back once and read again before it is kept: fr_fastq_unget
 * must accept it once only, and the record read again is the one compared. */
static rec_t *parse_fr(const char *path, int *n_out, int *end_out, int unget)
{
    int fd = open(path, O_RDONLY);
    assert(fd >= 0);
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fd, &err);
    assert(fr != NULL);
    fr_fastq_t *p = fr_fastq_init(fr);

    int cap = 16, n = 0;
    rec_t *recs = (rec_t *)malloc((size_t)cap * sizeof(*recs));
    assert(recs != NULL);
    fr_fastq_rec_t rec;
    if (unget && fr_fastq_unget(p) != 0) { fprintf(stderr, "    unget before any record was accepted\n"); g_fail = 1; }
    int r;
    while ((r = fr_fastq_next(p, &rec)) == 1) {
        if (unget) {
            int gave = fr_fastq_unget(p), again = fr_fastq_unget(p);
            if (gave != 1 || again != 0 || fr_fastq_next(p, &rec) != 1) {
                fprintf(stderr, "    rec %d: unget=%d, second unget=%d, or the record was not returned again\n",
                        n, gave, again);
                g_fail = 1;
                break;
            }
        }
        if (n == cap) recs = grow_recs(recs, &cap);
        recs[n].name    = dup_field(rec.name, rec.name_l, 1);
        recs[n].comment = dup_field(rec.comment ? rec.comment : "", rec.comment_l, rec.comment_l > 0);
        recs[n].seq     = dup_field(rec.seq, rec.seq_l, 1);
        recs[n].qual    = dup_field(rec.qual ? rec.qual : "", rec.qual_l, rec.qual_l > 0);
        n++;
    }
    /* The call that ended the loop returned no record: nothing to give back. */
    if (unget && fr_fastq_unget(p) != 0) { fprintf(stderr, "    unget after the last record was accepted\n"); g_fail = 1; }
    if (fr_fastq_nrec(p) != n) { fprintf(stderr, "    fr_fastq_nrec %lld after %d records\n", (long long)fr_fastq_nrec(p), n); g_fail = 1; }
    fr_fastq_destroy(p);
    fast_reader_close(fr);
    *n_out = n;
    *end_out = r < 0 ? END_MALFORMED : END_EOF;
    return recs;
}

static int field_eq(const field_t *a, const field_t *b)
{
    /* Only length + bytes matter for byte-identical bseq1_t: a 0-length field
     * and an absent field both produce a NULL bseq1 pointer downstream. */
    if (a->l != b->l) return 0;
    return memcmp(a->s, b->s, a->l) == 0;
}

static void report_field(const char *which, int rec, const field_t *k, const field_t *f)
{
    if (field_eq(k, f)) return;
    fprintf(stderr, "    rec %d %-7s MISMATCH: kseq(l=%zu)='%s'  fr(l=%zu)='%s'\n",
            rec, which, k->l, k->s, f->l, f->s);
}

static void run_case(const char *name, const char *payload, size_t len)
{
    char path[BWA_TEST_PATH_MAX];
    int fd = bwa_test_mkstemp(path, sizeof path, "fr_fastq_diff");
    assert(fd >= 0);
    if (bwa_test_write_all(fd, payload, len) != 0) abort();
    close(fd);

    int nk = 0, ek = END_EOF;
    rec_t *k = parse_kseq(path, &nk, &ek);
    static const char *const END_NAME[] = { "end of input", "malformed" };
    int ok = 1;
    /* Pass 0 reads straight through; pass 1 gives every record back once. */
    for (int unget = 0; unget <= 1; unget++) {
        int nf = 0, ef = END_EOF;
        rec_t *f = parse_fr(path, &nf, &ef, unget);
        const char *how = unget ? " (unget)" : "";
        if (nk != nf) { ok = 0; fprintf(stderr, "    record count%s: kseq=%d fr=%d\n", how, nk, nf); }
        if (ek != ef) { ok = 0; fprintf(stderr, "    stop%s: kseq=%s fr=%s\n", how, END_NAME[ek], END_NAME[ef]); }
        int n = nk < nf ? nk : nf;
        for (int i = 0; i < n; i++) {
            int rec_ok = field_eq(&k[i].name, &f[i].name) && field_eq(&k[i].comment, &f[i].comment)
                      && field_eq(&k[i].seq, &f[i].seq) && field_eq(&k[i].qual, &f[i].qual);
            if (!rec_ok) {
                ok = 0;
                if (unget) fprintf(stderr, "    with every record given back once:\n");
                report_field("name", i, &k[i].name, &f[i].name);
                report_field("comment", i, &k[i].comment, &f[i].comment);
                report_field("seq", i, &k[i].seq, &f[i].seq);
                report_field("qual", i, &k[i].qual, &f[i].qual);
            }
        }
        for (int i = 0; i < nf; i++) free_rec(&f[i]);
        free(f);
    }
    fprintf(stderr, "%s: %s (%d records, %s)\n", ok ? "ok  " : "FAIL", name, nk, END_NAME[ek]);
    if (!ok) g_fail = 1;

    for (int i = 0; i < nk; i++) free_rec(&k[i]);
    free(k);
    unlink(path);
}

/* Open, optionally peek, then parse a source whose first buffer fails: every
 * fr_fastq_next must return -2 either way, though the source would not fail a
 * second time. `writer` (>= 0) is the pipe end to close once the failure
 * has been met. */
static void check_first_read_error(const char *name, int fd, int writer, int peek)
{
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fd, &err);
    assert(fr != NULL);
    fr_fastq_t *p = fr_fastq_init(fr);
    fr_fastq_rec_t rec;
    int64_t n = -1;
    int r = -2;
    if (peek) {
        const unsigned char *b;
        int at_end;
        n = fr_fastq_peek(p, &b, &at_end);
        if (writer >= 0) close(writer);
        r = fr_fastq_next(p, &rec);
    } else {
        r = fr_fastq_next(p, &rec);
        if (writer >= 0) close(writer);
    }
    const int ok = n == -1 && r == -2 && fr_fastq_next(p, &rec) == -2;
    fprintf(stderr, "%s: %s, %s fr_fastq_peek (peek %lld, next %d)\n", ok ? "ok  " : "FAIL", name,
            peek ? "after" : "without", (long long)n, r);
    if (!ok) g_fail = 1;
    fr_fastq_destroy(p);
    fast_reader_close(fr);
}

/* kseq has no error return to compare with, so these are not run_case's. */
static void run_first_read_errors(void)
{
    static const char FQ[] = "@read1 a comment\nACGTACGT\n+\nIIIIIIII\n";
    const size_t len = sizeof FQ - 1;
    unsetenv("FR_FASTQ_TEST_BUFSZ");   /* with a tiny buffer the first fill succeeds */
    for (int peek = 0; peek <= 1; peek++) {
        /* An empty but open pipe, read without blocking: read() fails once
         * (EAGAIN), and gives end of input after the writer closes. */
        int fd[2];
        int rc = pipe(fd);
        assert(rc == 0);
        ssize_t w = write(fd[1], FQ, len);
        assert(w == (ssize_t)len);
        rc = fcntl(fd[0], F_SETFL, O_NONBLOCK);
        assert(rc == 0);
        check_first_read_error("one failed read", fd[0], fd[1], peek);

        /* A gzip member with a wrong length trailer: the decoder has taken all
         * its input, so another read gives end of input. */
        unsigned char gz[512];
        const size_t gn = gz_member((const unsigned char *)FQ, len, gz, sizeof gz);
        gz[gn - 1] ^= 0xff;
        rc = pipe(fd);
        assert(rc == 0);
        w = write(fd[1], gz, gn);
        assert(w == (ssize_t)gn);
        close(fd[1]);
        check_first_read_error("wrong gzip length", fd[0], -1, peek);
        (void)rc; (void)w;
    }
}

int main(void)
{
    const int NCASES = (int)(sizeof(CASES) / sizeof(CASES[0]));

    /* A moderate payload spanning many records, used to stress buffer refills
     * (small enough to stay fast even at a 1-byte buffer). */
    size_t big_cap = 200u << 10;
    char *big = (char *)malloc(big_cap);
    assert(big != NULL);
    size_t big_n = 0;
    for (int i = 0; big_n + 256 < big_cap; i++)
        big_n += (size_t)snprintf(big + big_n, big_cap - big_n,
            "@read%d/1 comment %d here\nACGTACGTNNNNacgtACGT\n+\nIIIIIIIIIIIIIIIIIIII\n", i, i);

    /* Run the whole corpus at the default buffer, then at a ladder of tiny
     * buffer sizes (via the FR_FASTQ_TEST_BUFSZ hook) so every record straddles
     * the buffer end and the underrun/compact/grow path is exercised at every
     * byte alignment. */
    const long bufszs[] = { 0, 1, 2, 3, 5, 7, 16, 64, 4096 };
    for (size_t bi = 0; bi < sizeof(bufszs) / sizeof(bufszs[0]); bi++) {
        char val[32];
        if (bufszs[bi] == 0) unsetenv("FR_FASTQ_TEST_BUFSZ");
        else { snprintf(val, sizeof val, "%ld", bufszs[bi]); setenv("FR_FASTQ_TEST_BUFSZ", val, 1); }
        fprintf(stderr, "--- buffer size: %s ---\n", bufszs[bi] ? val : "default(1MiB)");
        for (int i = 0; i < NCASES; i++)
            run_case(CASES[i].name, CASES[i].payload, CASES[i].len);
        run_case("refill-stress payload", big, big_n);
    }

    free(big);

    /* Name-split sweep: the name ends at the first isspace() byte, found a
     * word at a time. Every name length around the 8-byte word, every kind of
     * terminator, and a byte the word test marks but isspace() rejects (a
     * control byte, DEL's neighbours, a top-bit byte) at every position of
     * the name. */
    {
        static const char TERMS[] = { ' ', '\t', '\v', '\f', '\r', '\n' };
        static const unsigned char ODD[] = { 0x01, 0x08, 0x0e, 0x1f, 0x21, 0x7f, 0x80, 0x85, 0xa0, 0xff };
        size_t scap = 1u << 20, sn = 0;
        char *sw = (char *)malloc(scap);
        assert(sw != NULL);
        for (int len = 1; len <= 26; len++)
            for (size_t t = 0; t < sizeof TERMS; t++)
                for (size_t o = 0; o <= sizeof ODD; o++)
                    for (int at = 0; at < (o < sizeof ODD ? len : 1); at++) {
                        assert(sn + (size_t)len + 64 < scap);
                        sw[sn++] = '@';
                        for (int j = 0; j < len; j++) sw[sn++] = (char)('a' + j);
                        if (o < sizeof ODD) sw[sn - (size_t)len + (size_t)at] = (char)ODD[o];
                        sw[sn++] = TERMS[t];
                        if (TERMS[t] != '\n') { memcpy(sw + sn, "cm x\n", 5); sn += 5; }
                        memcpy(sw + sn, "ACGT\n+\nIIII\n", 12); sn += 12;
                    }
        const long sbufs[] = { 0, 7, 64 };
        for (size_t bi = 0; bi < sizeof(sbufs) / sizeof(sbufs[0]); bi++) {
            char val[32];
            if (sbufs[bi] == 0) unsetenv("FR_FASTQ_TEST_BUFSZ");
            else { snprintf(val, sizeof val, "%ld", sbufs[bi]); setenv("FR_FASTQ_TEST_BUFSZ", val, 1); }
            fprintf(stderr, "--- name split @ buffer %s ---\n", sbufs[bi] ? val : "default");
            run_case("name-split sweep", sw, sn);
        }
        free(sw);
    }

    /* Truncation sweep: a payload mixing FASTQ, FASTA and '@'-headed records
     * with no '+' line, cut at every byte, so the input ends at every point
     * of every kind of record, at the default buffer and two tiny ones. */
    {
        static const char TRUNC[] =
            "@r1 c1\nACGT\n+\nIIII\n>f1 d\nAC\nGT\n@r2\r\nAC\r\n+\r\nII\r\n"
            "@n1\nGGA\n@r3\nACG\nT\n+\nII\nII\n\n@r4\nA\n+\nI\n";
        const long tbufs[] = { 0, 1, 3 };
        for (size_t bi = 0; bi < sizeof(tbufs) / sizeof(tbufs[0]); bi++) {
            char val[32];
            if (tbufs[bi] == 0) unsetenv("FR_FASTQ_TEST_BUFSZ");
            else { snprintf(val, sizeof val, "%ld", tbufs[bi]); setenv("FR_FASTQ_TEST_BUFSZ", val, 1); }
            fprintf(stderr, "--- truncation sweep @ buffer %s ---\n", tbufs[bi] ? val : "default");
            for (size_t len = 0; len < sizeof(TRUNC); len++) {
                char label[64];
                snprintf(label, sizeof label, "truncation sweep, %zu bytes", len);
                run_case(label, TRUNC, len);
            }
        }
    }

    /* Deterministic fuzz: many randomly-sized records, diffed at the default
     * buffer and a couple of tiny ones so field-length boundaries land at every
     * offset relative to a refill. */
    {
        size_t fcap = 256u << 10;
        char *fz = (char *)malloc(fcap);
        assert(fz != NULL);
        size_t fn = make_fuzz_payload(fz, fcap);
        const long fbufs[] = { 0, 1, 3, 7, 64 };
        for (size_t bi = 0; bi < sizeof(fbufs) / sizeof(fbufs[0]); bi++) {
            char val[32];
            if (fbufs[bi] == 0) unsetenv("FR_FASTQ_TEST_BUFSZ");
            else { snprintf(val, sizeof val, "%ld", fbufs[bi]); setenv("FR_FASTQ_TEST_BUFSZ", val, 1); }
            fprintf(stderr, "--- fuzz @ buffer %s ---\n", fbufs[bi] ? val : "default");
            run_case("fuzz corpus", fz, fn);
        }
        free(fz);
    }

    run_first_read_errors();

    fprintf(stderr, "\n%s\n", g_fail ? "DIFFERENTIAL TEST FAILED" : "ALL CASES IDENTICAL");
    return g_fail ? 1 : 0;
}
