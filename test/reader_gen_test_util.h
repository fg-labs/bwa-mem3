/* Helpers shared by the batch-reader tests (cohort_border_test.c and
 * read_source_test.c): a growable text buffer, a generator of random
 * FASTQ/FASTA inputs, a parser over a plain file, and the inputs both tests
 * run (a corpus of one or two input files, and drivers that build one from
 * text, from the generator, or from the shared parser corpus and hand it to
 * the test's own run_corpus). Header-only; each test includes it once. The
 * generator draws from fr_fastq_corpus.h's rnd. */
#ifndef READER_GEN_TEST_UTIL_H
#define READER_GEN_TEST_UTIL_H

#include "fast_reader.h"
#include "fr_fastq.h"
#include "fr_fastq_corpus.h"
#include "test_alloc_util.h"

#include <assert.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>


/* ---- text building ---------------------------------------------------------------- */

typedef struct { char *buf; size_t len, cap; } sb_t;

static void sb_put(sb_t *b, const char *s, size_t n)
{
    if (b->len + n + 1 > b->cap) {
        size_t c = b->cap ? b->cap : 4096;
        while (c < b->len + n + 1) c *= 2;
        b->buf = (char *)xrealloc(b->buf, c);
        b->cap = c;
    }
    memcpy(b->buf + b->len, s, n);
    b->len += n;
    b->buf[b->len] = '\0';
}

static void sb_puts(sb_t *b, const char *s) { sb_put(b, s, strlen(s)); }

/* `len` characters from `alphabet`, wrapped at `wrap` (0: one line), each line
 * ended with `eol`. An empty run is one empty line. */
static void put_wrapped(sb_t *b, const char *alphabet, size_t len, size_t wrap, const char *eol)
{
    const size_t na = strlen(alphabet);
    size_t done = 0;
    do {
        size_t line = (wrap == 0 || len - done < wrap) ? len - done : wrap;
        for (size_t i = 0; i < line; i++) { char c = alphabet[rnd((unsigned)na)]; sb_put(b, &c, 1); }
        sb_puts(b, eol);
        done += line;
    } while (done < len);
}

typedef struct {
    int junk;        /* lines before the first header */
    int no_final_nl; /* drop the last line ending */
    int mate;        /* 0: plain names; 1 or 2: "/1" or "/2" on most names; 3: templates of one
                      * read (lone), two (a pair) or three adjacent reads of one name (-p) */
} gen_opts_t;

/* The option sets both tests generate inputs with. */
#define GEN_PLAIN ((gen_opts_t){ 0, 0, 0 })
#define GEN_JUNKY ((gen_opts_t){ 1, 1, 0 })   /* junk before the first header, no final newline */
#define GEN_M1    ((gen_opts_t){ 0, 0, 1 })   /* mate 1 */
#define GEN_M2    ((gen_opts_t){ 0, 0, 2 })   /* mate 2 */
#define GEN_M1J   ((gen_opts_t){ 1, 0, 1 })   /* mate 1, junk before the first header */
#define GEN_SMART ((gen_opts_t){ 0, 0, 3 })   /* pairs, lone reads and names seen three times (-p) */
#define GEN_M2N   ((gen_opts_t){ 0, 1, 2 })   /* mate 2, no final newline */

/* `nrec` random records: mostly FASTQ, some
 * FASTA and some empty FASTA records; most reads 1-200 bases, about one in fifty
 * 1-30 kb; occasional comments, CRLF, wrapped lines and blank lines. */
static void gen_input(sb_t *b, int nrec, const gen_opts_t *o)
{
    static const char BASES[] = "ACGTNacgt";
    static const char QUALS[] = "!#$%&()*+,-./0123456789:;<=>?@ABCDEFGHIJ";
    int tmpl = 0, left = 0;   /* mate 3: the template's number, and its reads still to come */
    if (o->junk) sb_puts(b, "; leading junk\n# more\n\n");
    for (int i = 0; i < nrec; i++) {
        const int empty = rnd(40) == 0;
        const int fasta = empty || rnd(8) == 0;
        const char *eol = rnd(10) == 0 ? "\r\n" : "\n";
        size_t len = empty ? 0 : (rnd(50) == 0 ? 1000 + rnd(29001) : 1 + rnd(200));
        size_t wrap = rnd(4) == 0 ? 1 + rnd(80) : 0;
        char name[64];
        if (o->mate == 3) {
            if (left == 0) { tmpl++; left = rnd(3) == 0 ? 1 : rnd(6) == 0 ? 3 : 2; }
            snprintf(name, sizeof name, "t%d/%d", tmpl, 1 + (left & 1));
            left--;
        } else if (o->mate && rnd(5) != 0) snprintf(name, sizeof name, "%c%d/%d", o->mate == 2 && rnd(3) == 0 ? 'q' : 'r', i, o->mate);
        else snprintf(name, sizeof name, "%c%d", o->mate == 2 ? 'q' : 'r', i);
        sb_puts(b, fasta ? ">" : "@");
        sb_puts(b, name);
        if (rnd(4) == 0) sb_puts(b, " some comment 1:N:0");
        sb_puts(b, eol);
        if (fasta) {
            if (len > 0) put_wrapped(b, BASES, len, wrap, eol);
        } else {
            put_wrapped(b, BASES, len, wrap, eol);
            sb_puts(b, "+");
            sb_puts(b, eol);
            put_wrapped(b, QUALS, len, rnd(2) ? wrap : 0, eol);
        }
        if (rnd(25) == 0) sb_puts(b, eol);
    }
    if (o->no_final_nl) {
        while (b->len > 0 && (b->buf[b->len - 1] == '\n' || b->buf[b->len - 1] == '\r')) b->len--;
        b->buf[b->len] = '\0';
    }
}

/* ---- parsers ----------------------------------------------------------------------- */

typedef struct { fast_reader_t *fr; fr_fastq_t *fp; } fd_parser_t;

/* A parser over the plain file at `path`, read through a fast_reader. */
static void fdp_open(fd_parser_t *p, const char *path)
{
    int fd = open(path, O_RDONLY);
    assert(fd >= 0);
    const char *err = NULL;
    p->fr = fast_reader_dopen(fd, &err);
    assert(p->fr != NULL);
    p->fp = fr_fastq_init(p->fr);
}

static void fdp_close(fd_parser_t *p)
{
    if (p->fp) fr_fastq_destroy(p->fp);
    if (p->fr) fast_reader_close(p->fr);
    memset(p, 0, sizeof(*p));
}

/* ---- inputs ------------------------------------------------------------------------ */

typedef struct {
    const char *buf; size_t len;
    char *path;   /* a temp file holding it, while the test runs it */
    int fd;       /* open on path, for a test that reads it with pread */
    int gaps;     /* has bytes other than blank lines between records, which the reader skips */
} input_t;

/* One input file, or a pair; `in` borrows the text. */
typedef struct {
    const char *name;
    input_t in[2];
    int paired;
    int smart;    /* read the one input as -p does; set by the test's run_corpus */
} corpus_t;

/* A test's run over one corpus. */
typedef void (*run_corpus_f)(corpus_t *c);

/* Run `t1` (and `t2`, when not NULL: a pair) through `run`. */
static void run_text_with(run_corpus_f run, const char *name, const char *t1, size_t l1, const char *t2, size_t l2,
                          int gaps)
{
    corpus_t c;
    memset(&c, 0, sizeof c);
    c.name = name;
    c.in[0].buf = t1; c.in[0].len = l1; c.in[0].gaps = gaps;
    if (t2) { c.paired = 1; c.in[1].buf = t2; c.in[1].len = l2; c.in[1].gaps = gaps; }
    run(&c);
}

/* Run a generated input of `n1` records (and, when paired, a 2nd of `n2`) through `run`. */
static void run_generated_with(run_corpus_f run, const char *name, int n1, int n2, int paired, gen_opts_t o1,
                               gen_opts_t o2)
{
    sb_t a = { 0 }, b = { 0 };
    gen_input(&a, n1, &o1);
    if (paired) gen_input(&b, n2, &o2);
    run_text_with(run, name, a.buf, a.len, paired ? b.buf : NULL, paired ? b.len : 0, 0);
    free(a.buf); free(b.buf);
}

/* The shared parser corpus (fr_fastq_corpus.h's CASES; its last case is
 * malformed), single-end and paired with itself, then the fuzz payload
 * single-end, through `run`. */
static void run_shared_cases(run_corpus_f run)
{
    for (size_t i = 0; i < sizeof CASES / sizeof CASES[0]; i++) {
        run_text_with(run, CASES[i].name, CASES[i].payload, CASES[i].len, NULL, 0, 0);
        char nm[128];
        snprintf(nm, sizeof nm, "%s (paired with itself)", CASES[i].name);
        run_text_with(run, nm, CASES[i].payload, CASES[i].len, CASES[i].payload, CASES[i].len, 0);
    }
    static char fuzz[64 * 1024];
    const size_t n = make_fuzz_payload(fuzz, sizeof fuzz);
    run_text_with(run, "fuzz payload", fuzz, n, NULL, 0, 0);
}

#endif /* READER_GEN_TEST_UTIL_H */
