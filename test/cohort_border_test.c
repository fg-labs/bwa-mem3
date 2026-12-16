/* cohort_scan_next (src/cohort_border.c) against bseq_read_fast, the reader it
 * must agree with.
 *
 * For each input (the shared parser corpus, single-end; generated single-end
 * inputs with odd and even record counts; generated paired inputs with equal
 * record counts and with either file shorter; read lengths from 0 to 30 kb, in
 * FASTQ and FASTA, single- and multi-line, CRLF, comments, junk before the
 * first header, a missing final newline), each batch size in a spread (1, the
 * mean read length, primes, the bases of an exact even prefix of the input, and
 * sizes around and past the whole input) and each parser buffer size, a scan
 * and a reader run side by side over the same files, one batch at a time:
 *
 *   - the scan's (n_reads, n_bases) is the reader's (n, size), and both end
 *     together (the scan returns 0 where the reader returns no reads);
 *   - a record the reader rejects, or two files with different record counts
 *     (err_fatal_reader), is a -2 from the scan, with the same text;
 *   - single-end inputs are also read as -p does (smart_pair): batches of whole
 *     templates, some ending in a lone read;
 *   - index counts from 0, and first_read and first_template are the running
 *     read and template counts;
 *   - the name hashes are those of the batch's first and last read names, as
 *     stored (names with a trailing "/<digit>" at the edges of the trim rule,
 *     and names with a NUL byte inside, are in the inputs);
 *   - ubeg is the previous uend, every uend is a record end of the input (or
 *     its length) or, under -p, the start of the next record, and the text in
 *     [ubeg, uend) of each input, parsed alone, yields the batch's reads;
 *   - last is set exactly when the reader's batch ended at the end of an input
 *     rather than at a cut, and a batch marked last is followed
 *     by the end of the input;
 *   - a scan started on parsers already past some records starts its first batch
 *     there, and a scan given a NULL err agrees with the reader too.
 *
 * The reader's warnings go to stderr, which is redirected to a file once for
 * the whole run; each call reads what was appended. Failures are printed on
 * the real stderr.
 *
 * Build: `make cohort_border_test` (reader TUs only, no bwa-mem3 link).
 */
#include "bwa.h"
#include "bseq_pairing.h"
#include "cohort_border.h"
#include "fast_reader.h"
#include "fast_reader_bseq.h"
#include "fr_fastq.h"
#include "framework/temp_path.h"
#include "fr_fastq_corpus.h"
#include "read_arena.h"

#include <assert.h>
#include <fcntl.h>
#include <limits.h>
#include <setjmp.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* stage_prof stubs so the reader TUs link without the bwa-mem3 object graph.
 * err_fatal_reader is this test's own (src/fatal_exit.c is not linked): it keeps its message and jumps back to the
 * test, which compares the text with the scan's error. */
#include "reader_link_stubs.h"

static jmp_buf g_fatal_jmp;
static char    g_fatal_msg[512];

void err_fatal_reader(const char *header, const char *fmt, ...)
{
    (void)header;
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(g_fatal_msg, sizeof g_fatal_msg, fmt, ap);
    va_end(ap);
    longjmp(g_fatal_jmp, 1);
}

static int g_fail = 0;
static long g_checks = 0;
static FILE *g_err;   /* the real stderr; fd 2 goes to the capture file while the test runs */

#define CHECK(cond, ...) do {                                         \
        g_checks++;                                                   \
        if (!(cond)) {                                                \
            g_fail = 1;                                               \
            fprintf(g_err, "FAIL %s:%d: ", __FILE__, __LINE__);       \
            fprintf(g_err, __VA_ARGS__);                              \
            fprintf(g_err, "\n");                                     \
        }                                                             \
    } while (0)

static void *xmalloc(size_t n) { void *p = malloc(n ? n : 1); if (!p) abort(); return p; }
static void *xrealloc(void *p, size_t n) { void *q = realloc(p, n ? n : 1); if (!q) abort(); return q; }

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

/* ---- files and parsers ------------------------------------------------------------ */

typedef struct {
    const char *buf; size_t len; char *path;
    int gaps;   /* has bytes other than blank lines between records, which the reader skips */
} input_t;

typedef struct { fast_reader_t *fr; fr_fastq_t *fp; } fd_parser_t;

static void fdp_open(fd_parser_t *p, const input_t *in)
{
    int fd = open(in->path, O_RDONLY);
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

/* Every record end of an input (fr_fastq_tell after each record), plus its
 * length (at, sorted; n entries), and the bases of the first k records (bases[k],
 * k = 0 .. n - 1): the records the reader sees, up to an error. */
typedef struct { uint64_t *at; int64_t *bases; int n; } ends_t;

static void record_ends(const input_t *in, ends_t *e)
{
    fd_parser_t p;
    fdp_open(&p, in);
    int cap = 64;
    e->at = (uint64_t *)xmalloc((size_t)cap * sizeof(uint64_t));
    e->bases = (int64_t *)xmalloc((size_t)cap * sizeof(int64_t));
    e->n = 0;
    e->bases[0] = 0;
    fr_fastq_rec_t r;
    while (fr_fastq_next(p.fp, &r) == 1) {
        if (e->n + 2 >= cap) {
            cap *= 2;
            e->at = (uint64_t *)xrealloc(e->at, (size_t)cap * sizeof(uint64_t));
            e->bases = (int64_t *)xrealloc(e->bases, (size_t)cap * sizeof(int64_t));
        }
        e->at[e->n] = fr_fastq_tell(p.fp);
        e->bases[e->n + 1] = e->bases[e->n] + (int64_t)r.seq_l;
        e->n++;
    }
    /* A lone header byte that ends the input is no record, and is not consumed. */
    e->at[e->n++] = fr_fastq_tell(p.fp) + 1 == in->len ? fr_fastq_tell(p.fp) : in->len;
    fdp_close(&p);
}

static int is_end(const ends_t *e, uint64_t at)
{
    for (int i = 0; i < e->n; i++) if (e->at[i] == at) return 1;
    return 0;
}

/* Under -p a border can also be where the next record starts: the last record end
 * before it, then blank lines (or, with in->gaps, other lines the reader skips). */
static int is_start(const input_t *in, const ends_t *e, uint64_t at)
{
    uint64_t end = 0;
    if (at >= in->len || (in->buf[at] != '@' && in->buf[at] != '>')) return 0;
    for (int i = 0; i < e->n; i++) if (e->at[i] <= at && e->at[i] > end) end = e->at[i];
    if (end == 0) return 0;
    for (; end < at && !in->gaps; end++) if (in->buf[end] != '\n' && in->buf[end] != '\r') return 0;
    return 1;
}

/* A source over one block of memory that returns FR_SRC_BREAK at each offset in
 * brk (ascending, relative to buf), as a layer handing the parser cut-up input
 * would. A break at offset 0 comes before the first byte, which has the parser
 * check that the first segment starts at a record (fr_fastq.h). */
typedef struct {
    const char *buf; size_t len, off;
    const uint64_t *brk; int nbrk, ibrk;
} mem_src_t;

static int mem_src_read(void *ctx, void *buf, int len)
{
    mem_src_t *m = (mem_src_t *)ctx;
    if (m->ibrk < m->nbrk && m->brk[m->ibrk] == m->off) { m->ibrk++; return FR_SRC_BREAK; }
    size_t n = m->len - m->off;
    if (m->ibrk < m->nbrk && m->brk[m->ibrk] - m->off < n) n = (size_t)(m->brk[m->ibrk] - m->off);
    if (n > (size_t)len) n = (size_t)len;
    memcpy(buf, m->buf + m->off, n);
    m->off += n;
    return (int)n;
}

static long g_seg_shift = 0;   /* borders shifted by a byte that the parser rejected */
static long g_seg_breaks = 0;  /* borders served as breaks in a whole-input parse */
static long g_gap_rejects = 0; /* ranges starting with bytes between records, rejected after a break */

/* Parse [beg, end) of an input alone and check its records against reads
 * first, first + step, ... of the batch: names (as the reader stores them),
 * sequences and qualities. A range that does not start the input is served
 * after a break, as a separate aligner would be served it, so the parser checks
 * that it starts at a record: a border the scan reports must meet that check.
 * A range short of the input's end is followed by a break too: a last '@' record
 * with no '+' line is accepted there and rejected at the end of the input.
 * The exception is input with other bytes between records (in->gaps), which the
 * reader skips: a range that starts with such bytes must be rejected (-2), not
 * parsed, and its records are then checked without the break. As a control,
 * the same range shifted one byte past a border that is followed by neither a
 * header nor a blank line must fail it. Returns the number of records. */
static int check_range(const input_t *in, uint64_t beg, uint64_t end, const bseq1_t *seqs,
                       int first, int step, int n_expect, const char *what)
{
    const uint64_t lead = 0, brk[2] = { 0, end - beg };
    fr_fastq_t *fp;
    fr_fastq_rec_t r;
    int k = 0, rc, lead_ok = 1;
    if (beg > 0 && in->gaps) {
        uint64_t i = beg;
        while (i < end && (in->buf[i] == '\n' || in->buf[i] == '\r')) i++;
        lead_ok = i == end || in->buf[i] == '@' || in->buf[i] == '>';
    }
    if (!lead_ok) {
        mem_src_t g = { in->buf + beg, (size_t)(end - beg), 0, &lead, 1, 0 };
        fp = fr_fastq_init_src(mem_src_read, &g);
        while ((rc = fr_fastq_next(fp, &r)) == 1) {}
        CHECK(rc == -2, "%s: range [%llu, %llu) starts with bytes between records but parsed after a break (%d)",
              what, (unsigned long long)beg, (unsigned long long)end, rc);
        fr_fastq_destroy(fp);
        g_gap_rejects++;
    }
    const int lead_brk = beg > 0 && lead_ok, tail_brk = end < in->len;
    mem_src_t m = { in->buf + beg, (size_t)(end - beg), 0, lead_brk ? brk : brk + 1, lead_brk + tail_brk, 0 };
    fp = fr_fastq_init_src(mem_src_read, &m);
    while ((rc = fr_fastq_next(fp, &r)) == 1) {
        if (k < n_expect) {
            const bseq1_t *s = &seqs[first + k * step];
            /* The stored name, worked out here independently of bseq_trim_readno_len
             * on purpose, so an edit to the shared trim rule is caught: a
             * trailing '/' and digit removed from a name of three or more bytes,
             * then read as a C string (up to a NUL). */
            size_t nl = r.name_l;
            if (nl > 2 && r.name[nl - 2] == '/' && r.name[nl - 1] >= '0' && r.name[nl - 1] <= '9') nl -= 2;
            for (size_t i = 0; i < nl; i++) if (r.name[i] == '\0') { nl = i; break; }
            int ok = strlen(s->name) == nl && memcmp(s->name, r.name, nl) == 0
                  && (size_t)s->l_seq == r.seq_l && (r.seq_l == 0 || memcmp(s->seq, r.seq, r.seq_l) == 0)
                  && (!s->qual) == (r.qual_l == 0) && (r.qual_l == 0 || memcmp(s->qual, r.qual, r.qual_l) == 0);
            CHECK(ok, "%s: record %d of the range is not read %d of the batch", what, k, first + k * step);
        }
        k++;
    }
    CHECK(rc == 0, "%s: range [%llu, %llu) parse ended with %d", what, (unsigned long long)beg,
          (unsigned long long)end, rc);
    fr_fastq_destroy(fp);

    if (beg > 0 && beg + 1 < end) {
        const char c = in->buf[beg + 1];
        if (c != '@' && c != '>' && c != '\n' && c != '\r') {
            mem_src_t sh = { in->buf + beg + 1, (size_t)(end - beg - 1), 0, &lead, 1, 0 };
            fp = fr_fastq_init_src(mem_src_read, &sh);
            while ((rc = fr_fastq_next(fp, &r)) == 1) {}
            CHECK(rc == -2, "%s: a segment starting one byte past the border %llu parsed (%d)", what,
                  (unsigned long long)beg, rc);
            fr_fastq_destroy(fp);
            g_seg_shift++;
        }
    }
    return k;
}

/* Serve a whole input through one parser with a break at every border the scan
 * reported (brk, ascending) and check that it parses to the same records, with
 * the same offsets, as the file does: every record end and no -2. */
static void check_breaks(const input_t *in, const ends_t *e, const uint64_t *brk, int nbrk, const char *what)
{
    mem_src_t m = { in->buf, in->len, 0, brk, nbrk, 0 };
    fr_fastq_t *fp = fr_fastq_init_src(mem_src_read, &m);
    fr_fastq_rec_t r;
    int k = 0, rc;
    while ((rc = fr_fastq_next(fp, &r)) == 1) {
        CHECK(k < e->n - 1 && fr_fastq_tell(fp) == e->at[k], "%s: record %d ends at %llu with breaks at the borders",
              what, k, (unsigned long long)fr_fastq_tell(fp));
        k++;
    }
    CHECK(rc == 0 && k == e->n - 1, "%s: with breaks at the %d borders, %d records and status %d; want %d and 0",
          what, nbrk, k, rc, e->n - 1);
    CHECK(m.ibrk == nbrk, "%s: %d of %d breaks served", what, m.ibrk, nbrk);
    fr_fastq_destroy(fp);
}

/* ---- the reader, with its stderr and err_fatal_reader captured ----------------------------- */

/* fd 2 is a dup of g_cap_fd for the whole run, so the two share one file offset:
 * what the reader prints in a call is the bytes appended to the file meanwhile. */
static int g_cap_fd = -1;
static char *g_cap_path = NULL;

typedef struct {
    bseq1_t *seqs; int n; int64_t size; read_arena_t *arena;
    int fatal;           /* err_fatal_reader was called; message in g_fatal_msg */
    char warn[512];      /* what it printed to stderr */
} reader_call_t;

static void reader_call(int64_t chunk, void *k1, void *k2, int smart, reader_call_t *c)
{
    memset(c, 0, sizeof(*c));
    fflush(stderr);
    const off_t b0 = lseek(g_cap_fd, 0, SEEK_END);
    if (b0 < 0) abort();
    g_fatal_msg[0] = '\0';
    if (setjmp(g_fatal_jmp) == 0) {
        c->seqs = bseq_read_fast_ex(chunk, &c->n, k1, k2, &c->size, &c->arena, 0, 0, smart);
    } else {
        /* The reader's partial batch is abandoned, as at a real abort: the
         * longjmp skips its cleanup, so its record array and arena leak until
         * the test exits (one partial batch per call that aborts). Accepted
         * rather than install a bseq_diag_t sink, which would route BSEQ_FATAL
         * away from err_fatal_reader and stop this from testing the abort path. */
        c->fatal = 1;
        c->seqs = NULL; c->n = 0; c->arena = NULL;
    }
    fflush(stderr);
    const off_t sz = lseek(g_cap_fd, 0, SEEK_END);
    size_t want = sz > b0 ? (size_t)(sz - b0) : 0;
    if (want >= sizeof c->warn) want = sizeof c->warn - 1;
    ssize_t got = want ? pread(g_cap_fd, c->warn, want, b0) : 0;
    c->warn[got > 0 ? got : 0] = '\0';
}

/* reader_call passes copy_comment = 0, so no read has a comment to free. */
static void reader_free(reader_call_t *c)
{
    free(c->seqs);
    if (c->arena) read_arena_destroy(c->arena);
}

/* ---- one run ------------------------------------------------------------------------ */

typedef struct {
    const char *name;
    input_t in[2];
    int paired;
    ends_t ends[2];
} corpus_t;

static long g_batches = 0, g_runs = 0, g_errors = 0, g_cut_mid = 0, g_last = 0;
/* Reader errors: a bad record in the 1st or the 2nd input, and the 1st or the 2nd file
 * running out first, in a call that had read records of the 1st input or not. */
static const char *const ERR_KIND[4] = { "the 1st input", "the 2nd input", "the 1st file has", "the 2nd file has" };
static long g_err_kind[4][2];
/* -p batches: those that end in a lone read at a cut, and all of them. */
static long g_smart_lone = 0, g_smart_batches = 0;
static long g_skip_runs = 0;   /* runs whose scan started past the first record */

/* Read `k` records (pairs, when paired) from each parser of a scan and of a
 * reader. Returns 0 when an input has fewer, or an error. */
static int advance(fd_parser_t *a, fd_parser_t *b, int k)
{
    fr_fastq_rec_t r;
    for (int i = 0; i < k; i++)
        if (fr_fastq_next(a->fp, &r) != 1 || (b->fp && fr_fastq_next(b->fp, &r) != 1)) return 0;
    return 1;
}

/* One scan and one reader, batch by batch. With skip > 0 both start after the
 * first `skip` records (pairs) of the input, and the scan is given a NULL err.
 * `smart`: read one input as -p does. */
static void run_one(const corpus_t *c, int64_t task, int bufsz, int skip, int smart)
{
    char what[256];
    fd_parser_t s1, s2, r1, r2;
    memset(&s2, 0, sizeof s2); memset(&r2, 0, sizeof r2);
    fdp_open(&s1, &c->in[0]); fdp_open(&r1, &c->in[0]);
    if (c->paired) { fdp_open(&s2, &c->in[1]); fdp_open(&r2, &c->in[1]); }
    if (skip > 0 && !(advance(&s1, &s2, skip) && advance(&r1, &r2, skip))) {
        fdp_close(&s1); fdp_close(&s2); fdp_close(&r1); fdp_close(&r2);
        return;
    }
    const int nullp = skip > 0;
    uint64_t prev_end[2] = { fr_fastq_tell(s1.fp), c->paired ? fr_fastq_tell(s2.fp) : 0 };
    CHECK(fr_fastq_tell(r1.fp) == prev_end[0] && (!c->paired || fr_fastq_tell(r2.fp) == prev_end[1]),
          "%s: skip %d left the scan's and the reader's parsers apart", c->name, skip);
    cohort_scan_t *scan = cohort_scan_new(s1.fp, c->paired ? s2.fp : NULL, smart);
    g_runs++;
    if (skip > 0) g_skip_runs++;

    int64_t reads = 0, templates = 0;
    int prev_last = 0, fatal = 0;
    /* The borders inside each input (each batch's ubeg and uend, when past 0 and short of the end). */
    uint64_t *brk[2] = { NULL, NULL };
    int nbrk[2] = { 0, 0 }, cbrk[2] = { 0, 0 };
    for (int64_t batch = 0;; batch++) {
        snprintf(what, sizeof what, "%s, task %lld, bufsz %d, skip %d%s, batch %lld", c->name, (long long)task,
                 bufsz, skip, smart ? ", -p" : "", (long long)batch);
        cohort_desc_t d;
        memset(&d, 0xa5, sizeof d);
        const char *err = (const char *)1;
        int rs = cohort_scan_next(scan, task, &d, nullp ? NULL : &err);
        reader_call_t rc;
        reader_call(task, r1.fp, c->paired ? r2.fp : NULL, smart, &rc);

        /* Status and error. */
        if (rc.fatal) {
            g_errors++;
            /* Records of the 1st input were left at the start of this call. */
            const ends_t *e = &c->ends[0];
            const int had_reads = e->n > 1 && prev_end[0] < e->at[e->n - 2];
            for (int k = 0; k < 4; k++)
                if (strstr(g_fatal_msg, ERR_KIND[k]) != NULL) g_err_kind[k][had_reads]++;
            fatal = 1;
            CHECK(rs == -2, "%s: the reader aborted (\"%s\"), the scan returned %d", what, g_fatal_msg, rs);
            CHECK(nullp || rs != -2 || (err && strcmp(err, g_fatal_msg) == 0), "%s: scan error \"%s\", reader \"%s\"",
                  what, err ? err : "(null)", g_fatal_msg);
            reader_free(&rc);
            break;
        }
        CHECK(rs != -2, "%s: the scan failed (\"%s\"), the reader did not", what, nullp || !err ? "(null)" : err);
        CHECK(nullp || rs == -2 || err == NULL, "%s: err set without an error", what);
        CHECK(rc.warn[0] == '\0', "%s: the reader printed \"%s\", which the scan does not report", what, rc.warn);
        if (rc.n == 0) {
            CHECK(rs == 0, "%s: the reader ended, the scan returned %d", what, rs);
            reader_free(&rc);
            break;
        }
        CHECK(rs == 1, "%s: the reader returned %d reads, the scan returned %d", what, rc.n, rs);
        CHECK(!prev_last, "%s: the previous batch was marked last", what);
        if (rs != 1) { reader_free(&rc); break; }

        /* The batch. */
        g_batches++;
        CHECK(d.n_reads == rc.n && d.n_bases == rc.size, "%s: scan %d reads/%lld bases, reader %d/%lld", what,
              d.n_reads, (long long)d.n_bases, rc.n, (long long)rc.size);
        CHECK(d.index == batch, "%s: index %lld", what, (long long)d.index);
        CHECK(d.first_read == reads, "%s: first_read %lld, want %lld", what, (long long)d.first_read,
              (long long)reads);
        CHECK(d.first_template == templates, "%s: first_template %lld, want %lld", what, (long long)d.first_template,
              (long long)templates);
        /* The batch's templates, and whether its last read has no mate next to it. */
        int waits = 0, pairs = 0;
        for (int64_t i = 1; smart && i <= rc.n; i++) {
            const int w = bseq_pair_waits(waits, rc.seqs, i);
            pairs += waits && !w;
            waits = w;
        }
        templates += c->paired ? rc.n / 2 : rc.n - pairs;
        CHECK(d.first_name_hash == cohort_name_hash(rc.seqs[0].name, strlen(rc.seqs[0].name)),
              "%s: first name hash", what);
        CHECK(d.last_name_hash == cohort_name_hash(rc.seqs[rc.n - 1].name, strlen(rc.seqs[rc.n - 1].name)),
              "%s: last name hash", what);
        /* The reader's loop ends a batch either at the size-and-parity cut or at the
         * end of an input, and the final (size, n) tells which: it tests the cut after
         * every record (or pair), so a batch whose final size and count meet the cut
         * ended there. So last is set exactly when the reader's batch does not. */
        int met_cut = rc.size >= task && (smart ? !waits : (rc.n & 1) == 0);
        /* Under -p a full batch whose last read has no mate ended at a cut if a record
         * follows it (which the reader looked at), and at the end of the input if not. */
        if (smart && waits && rc.size >= task) {
            met_cut = c->ends[0].n > 1 && d.uend[0] < c->ends[0].at[c->ends[0].n - 2];
            g_smart_lone += met_cut;
        }
        g_smart_batches += smart;
        CHECK(d.last == !met_cut, "%s: last %d, but the reader's batch (%d reads, %lld bases) %s the cut",
              what, d.last, rc.n, (long long)rc.size, met_cut ? "meets" : "does not meet");
        if (d.last) g_last++; else g_cut_mid++;
        const int n_inputs = c->paired ? 2 : 1;
        for (int f = 0; f < n_inputs; f++) {
            CHECK(d.ubeg[f] == prev_end[f], "%s: ubeg[%d] %llu, want %llu", what, f,
                  (unsigned long long)d.ubeg[f], (unsigned long long)prev_end[f]);
            CHECK(d.uend[f] >= d.ubeg[f] && d.uend[f] <= c->in[f].len && (is_end(&c->ends[f], d.uend[f])
                      || (smart && is_start(&c->in[f], &c->ends[f], d.uend[f]))),
                  "%s: uend[%d] %llu is not a record end", what, f, (unsigned long long)d.uend[f]);
        }
        if (!c->paired) CHECK(d.ubeg[1] == 0 && d.uend[1] == 0, "%s: a range for a 2nd input", what);
        if (d.uend[0] >= d.ubeg[0] && d.uend[0] <= c->in[0].len && (!c->paired || (d.uend[1] >= d.ubeg[1] && d.uend[1] <= c->in[1].len))) {
            const int per = c->paired ? rc.n / 2 : rc.n;
            char w2[300];
            snprintf(w2, sizeof w2, "%s, input 1", what);
            int k1 = check_range(&c->in[0], d.ubeg[0], d.uend[0], rc.seqs, 0, c->paired ? 2 : 1, per, w2);
            CHECK(k1 == per, "%s: %d records, want %d", w2, k1, per);
            if (c->paired) {
                snprintf(w2, sizeof w2, "%s, input 2", what);
                int k2 = check_range(&c->in[1], d.ubeg[1], d.uend[1], rc.seqs, 1, 2, per, w2);
                CHECK(k2 == per, "%s: %d records, want %d", w2, k2, per);
            }
        }
        for (int f = 0; f < n_inputs; f++) {
            for (int which = 0; which < 2; which++) {
                const uint64_t b = which ? d.uend[f] : d.ubeg[f];
                if (b == 0 || b >= c->in[f].len || (nbrk[f] > 0 && brk[f][nbrk[f] - 1] >= b)) continue;
                if (nbrk[f] == cbrk[f]) {
                    cbrk[f] = cbrk[f] ? 2 * cbrk[f] : 16;
                    brk[f] = (uint64_t *)xrealloc(brk[f], (size_t)cbrk[f] * sizeof(uint64_t));
                }
                brk[f][nbrk[f]++] = b;
            }
        }
        prev_end[0] = d.uend[0]; prev_end[1] = d.uend[1];
        reads += rc.n;
        prev_last = d.last;
        reader_free(&rc);
    }
    /* Served whole with a break at every border, each input parses as the file does. */
    for (int f = 0; f < (c->paired ? 2 : 1); f++) {
        if (!fatal && !c->in[f].gaps) {
            char w2[300];
            snprintf(w2, sizeof w2, "%s, task %lld, bufsz %d, skip %d%s, input %d", c->name, (long long)task, bufsz,
                     skip, smart ? ", -p" : "", f + 1);
            check_breaks(&c->in[f], &c->ends[f], brk[f], nbrk[f], w2);
            g_seg_breaks += nbrk[f];
        }
        free(brk[f]);
    }
    cohort_scan_free(scan);
    fdp_close(&s1); fdp_close(&s2); fdp_close(&r1); fdp_close(&r2);
}

static void add_task(int64_t *t, int *nt, int64_t v)
{
    if (v < 1) return;
    for (int i = 0; i < *nt; i++) if (t[i] == v) return;
    t[(*nt)++] = v;
}

static void run_corpus(corpus_t *c)
{
    for (int f = 0; f < (c->paired ? 2 : 1); f++) {
        c->in[f].path = bwa_test_write_temp("cohort_border", c->in[f].buf, c->in[f].len);
        record_ends(&c->in[f], &c->ends[f]);
    }
    /* Record counts and bases, as the reader sees them (an error ends the count). */
    const ends_t *e1 = &c->ends[0], *e2 = &c->ends[1];
    const int n1 = e1->n - 1, n2 = c->paired ? e2->n - 1 : 0;
    const int64_t total = e1->bases[n1] + (c->paired ? e2->bases[n2] : 0), nrec = n1 + n2;
    /* Bases of the first k pairs (or 2k reads): a batch size the input meets
     * exactly at an even record boundary in the middle. */
    int64_t exact_q = 0, exact_h = 0;
    const int min_n = c->paired ? (n1 < n2 ? n1 : n2) : n1;
    if (c->paired) {
        exact_q = e1->bases[min_n / 4] + e2->bases[min_n / 4];
        exact_h = e1->bases[min_n / 2] + e2->bases[min_n / 2];
    } else {
        exact_q = e1->bases[(min_n / 8) * 2];
        exact_h = e1->bases[(min_n / 4) * 2];
    }
    int64_t tasks[32];
    int nt = 0;
    add_task(tasks, &nt, 1);
    add_task(tasks, &nt, nrec ? total / nrec : 1);
    add_task(tasks, &nt, 7);
    add_task(tasks, &nt, 101);
    add_task(tasks, &nt, 997);
    add_task(tasks, &nt, 7919);
    add_task(tasks, &nt, 104729);
    add_task(tasks, &nt, exact_q);
    add_task(tasks, &nt, exact_h);
    add_task(tasks, &nt, total - 1);
    add_task(tasks, &nt, total);
    add_task(tasks, &nt, total + 1);
    add_task(tasks, &nt, 4 * total + 1);
    static const int BUFSZ[] = { 0, 16, 4099 };
    for (size_t b = 0; b < sizeof BUFSZ / sizeof BUFSZ[0]; b++) {
        if (BUFSZ[b] == 0) unsetenv("FR_FASTQ_TEST_BUFSZ");
        else { char v[32]; snprintf(v, sizeof v, "%d", BUFSZ[b]); setenv("FR_FASTQ_TEST_BUFSZ", v, 1); }
        for (int smart = 0; smart <= !c->paired; smart++)
            for (int t = 0; t < nt; t++) run_one(c, tasks[t], BUFSZ[b], 0, smart);
    }
    unsetenv("FR_FASTQ_TEST_BUFSZ");
    /* Scans that start past the first record, or half of the input, with a NULL err. */
    const int skips[2] = { 1, min_n / 2 };
    for (int k = 0; k < 2; k++) {
        if (skips[k] < 1 || (k == 1 && skips[1] == skips[0])) continue;
        for (int smart = 0; smart <= !c->paired; smart++) {
            run_one(c, 1, 0, skips[k], smart);
            run_one(c, tasks[1], 0, skips[k], smart);
            run_one(c, exact_h > 0 ? exact_h : 7, 0, skips[k], smart);
        }
    }
    for (int f = 0; f < (c->paired ? 2 : 1); f++) {
        unlink(c->in[f].path); free(c->in[f].path); c->in[f].path = NULL;
        free(c->ends[f].at); free(c->ends[f].bases);
    }
}

static void run_text_gaps(const char *name, const char *t1, size_t l1, const char *t2, size_t l2, int gaps)
{
    corpus_t c;
    memset(&c, 0, sizeof c);
    c.name = name;
    c.in[0].buf = t1; c.in[0].len = l1; c.in[0].gaps = gaps;
    if (t2) { c.paired = 1; c.in[1].buf = t2; c.in[1].len = l2; c.in[1].gaps = gaps; }
    run_corpus(&c);
}

static void run_text(const char *name, const char *t1, size_t l1, const char *t2, size_t l2)
{
    run_text_gaps(name, t1, l1, t2, l2, 0);
}

static void run_generated(const char *name, int n1, int n2, int paired, gen_opts_t o1, gen_opts_t o2)
{
    sb_t a = { 0 }, b = { 0 };
    gen_input(&a, n1, &o1);
    if (paired) gen_input(&b, n2, &o2);
    run_text(name, a.buf, a.len, paired ? b.buf : NULL, paired ? b.len : 0);
    free(a.buf); free(b.buf);
}

int main(void)
{
    g_err = stderr;
    char cap_tmpl[BWA_TEST_PATH_MAX];
    g_cap_fd = bwa_test_mkstemp(cap_tmpl, sizeof cap_tmpl, "cohort_border_stderr");
    if (g_cap_fd < 0) return 2;
    g_cap_path = cap_tmpl;
    /* Send fd 2 to the capture file for the run, and failures to the real stderr. */
    fflush(stderr);
    const int real_err = dup(2);
    if (real_err < 0 || dup2(g_cap_fd, 2) < 0) return 2;
    g_err = fdopen(real_err, "w");
    if (g_err == NULL) return 2;
    setvbuf(g_err, NULL, _IOLBF, 0);

    /* FNV-1a reference values. */
    CHECK(cohort_name_hash("", 0) == 0xcbf29ce484222325ULL, "FNV-1a of the empty name");
    CHECK(cohort_name_hash("a", 1) == 0xaf63dc4c8601ec8cULL, "FNV-1a of \"a\"");
    CHECK(cohort_name_hash("foobar", 6) == 0x85944171f73967e8ULL, "FNV-1a of \"foobar\"");

    /* The trim rule at its edges (bseq_trim_readno_len, shared by the reader and the scan). */
    {
        static const struct { const char *name; size_t keep; } T[] = {
            { "", 0 }, { "/", 1 }, { "a", 1 }, { "/1", 2 }, { "a/", 2 }, { "ab", 2 }, { "a/1", 1 },
            { "a/0", 1 }, { "a/9", 1 }, { "a/x", 3 }, { "a/:", 3 }, { "//1", 1 }, { "r/12", 4 }, { "r1/", 3 },
        };
        for (size_t i = 0; i < sizeof T / sizeof T[0]; i++)
            CHECK(bseq_trim_readno_len(T[i].name, strlen(T[i].name)) == T[i].keep, "trim of \"%s\" keeps %zu, want %zu",
                  T[i].name, bseq_trim_readno_len(T[i].name, strlen(T[i].name)), T[i].keep);
    }

    /* The shared corpus, single-end, and each case as both files of a pair. */
    for (size_t i = 0; i < sizeof CASES / sizeof CASES[0]; i++) {
        run_text(CASES[i].name, CASES[i].payload, CASES[i].len, NULL, 0);
        char nm[128];
        snprintf(nm, sizeof nm, "%s (paired with itself)", CASES[i].name);
        run_text(nm, CASES[i].payload, CASES[i].len, CASES[i].payload, CASES[i].len);
    }
    {
        static char fuzz[64 * 1024];
        size_t n = make_fuzz_payload(fuzz, sizeof fuzz);
        run_text("fuzz payload", fuzz, n, NULL, 0);
    }

    /* Generated inputs. */
    const gen_opts_t plain = { 0, 0, 0 }, junky = { 1, 1, 0 };
    const gen_opts_t m1 = { 0, 0, 1 }, m2 = { 0, 0, 2 }, m1j = { 1, 0, 1 }, m2n = { 0, 1, 2 };
    const gen_opts_t smart = { 0, 0, 3 };
    run_generated("single-end, odd count", 301, 0, 0, plain, plain);
    run_generated("single-end, even count, junk, no final newline", 300, 0, 0, junky, junky);
    run_generated("interleaved", 400, 0, 0, m1, m1);
    run_generated("mixed -p", 400, 0, 0, smart, smart);
    run_generated("paired, equal", 300, 300, 1, m1, m2);
    run_generated("paired, equal, junk and no final newline", 250, 250, 1, m1j, m2n);
    run_generated("paired, 1st shorter by 1", 200, 201, 1, m1, m2);
    run_generated("paired, 1st shorter by 9", 200, 209, 1, m1, m2);
    run_generated("paired, 2nd shorter by 1", 201, 200, 1, m1, m2);
    run_generated("paired, 2nd shorter by 9", 209, 200, 1, m1, m2);
    {
        /* Both files end in empty records and the 2nd is longer: a batch of
         * empty pairs, with no bases, reaches the end of the 1st file. */
        static const char E1[] = "@a\nACGT\n+\nIIII\n>e1\n>e2\n";
        static const char E2[] = "@a\nACGT\n+\nIIII\n>f1\n>f2 c\n@x\nAC\n+\nII\n>y\nA\n";
        run_text("paired, empty records at the end, 2nd longer", E1, sizeof E1 - 1, E2, sizeof E2 - 1);
    }

    {
        /* A line the reader skips between FASTQ records: the border before it is a
         * record end, but a range starting there fails the parser's segment check
         * when served after a break (cohort_border.h). */
        static const char J[] = "@a\nACGT\n+\nIIII\nskipped\n@b\nACGT\n+\nIIII\n\n@c\nAC\n+\nII\n@d\nA\n+\nI\n";
        run_text_gaps("bytes between records", J, sizeof J - 1, NULL, 0, 1);
        run_text_gaps("bytes between records (paired with itself)", J, sizeof J - 1, J, sizeof J - 1, 1);
    }

    {
        /* Names at the edges of the trim rule: kept whole ("/1", "a/", "r/x", "/"),
         * trimmed ("r/3", "r/0", "//1" to "/"), and names with a NUL byte inside,
         * which the stored name (a C string) ends at: "a\0b/1" reads as "a",
         * "r/1\0x" as "r/1" (the trim does not apply), "\0/2" as "". */
        static const char T[] =
            "@/1\nAC\n+\nII\n@r/3\nAC\n+\nII\n@r/x\nAC\n+\nII\n@r/0\nA\n+\nI\n@a/\nA\n+\nI\n"
            "@//1\nAC\n+\nII\n@/\nA\n+\nI\n@ab\nAC\n+\nII\n";
        static const char Z[] =
            "@a\0b/1\nACGT\n+\nIIII\n@r/1\0x\nAC\n+\nII\n@\0/2\nA\n+\nI\n@c\nAC\n+\nII\n"
            "@d\0\nAC\n+\nII\n@e\0e/1 cm\nAC\n+\nII\n";
        run_text("names at the edges of the trim rule", T, sizeof T - 1, NULL, 0);
        run_text("names at the edges of the trim rule (paired with itself)", T, sizeof T - 1, T, sizeof T - 1);
        run_text("names with a NUL byte", Z, sizeof Z - 1, NULL, 0);
        run_text("names with a NUL byte (paired with itself)", Z, sizeof Z - 1, Z, sizeof Z - 1);
    }

    /* A record the reader rejects, in each place it can be met. */
    static const char GOOD[] = "@a\nACGT\n+\nIIII\n@b\nACGT\n+\nIIII\n";
    static const char BAD[] = "@a\nACGT\n+\nIIII\n@b\nACGTACGT\n+\nIIII\n";
    static const char ONE[] = "@a\nACGT\n+\nIIII\n";
    run_text("malformed 1st input", BAD, sizeof BAD - 1, GOOD, sizeof GOOD - 1);
    run_text("malformed 2nd input", GOOD, sizeof GOOD - 1, BAD, sizeof BAD - 1);
    run_text("malformed 2nd input after the 1st ended", ONE, sizeof ONE - 1, BAD, sizeof BAD - 1);
    {
        /* The 1st input ends on empty records: a call that has read them (no bases)
         * checks that the 2nd input ends too, and its next record is malformed. */
        static const char E1[] = "@a\nACGT\n+\nIIII\n>e1\n>e2\n";
        static const char E2[] = "@a\nACGT\n+\nIIII\n>f1\n>f2\n@x\nACGTACGT\n+\nII\n";
        run_text("malformed 2nd input after the 1st ended on empty records", E1, sizeof E1 - 1, E2, sizeof E2 - 1);
    }

    /* Every path the comparison is meant to cover was reached. */
    for (int k = 0; k < 4; k++)
        CHECK(g_err_kind[k][1] > 0 && (k == 0 || k == 3 || g_err_kind[k][0] > 0),
              "reader errors (\"%s\"): %ld after reading records, %ld before any", ERR_KIND[k],
              g_err_kind[k][1], g_err_kind[k][0]);
    CHECK(g_smart_lone > 0 && g_smart_batches > g_smart_lone, "-p batches ending in a lone read at a cut: %ld of %ld",
          g_smart_lone, g_smart_batches);
    CHECK(g_skip_runs > 0, "no scan started past the first record");
    CHECK(g_cut_mid > 0, "no batch ended at a size-and-parity cut");
    CHECK(g_last > 0, "no batch was marked last");
    CHECK(g_seg_breaks > 0 && g_seg_shift > 0 && g_gap_rejects > 0,
          "borders served as breaks %ld times, shifted %ld times, before skipped bytes %ld times",
          g_seg_breaks, g_seg_shift, g_gap_rejects);

    fflush(stderr);
    dup2(real_err, 2);
    close(g_cap_fd);
    unlink(g_cap_path);
    if (g_fail) {
        fprintf(g_err, "cohort_border_test: FAILED (%ld checks)\n", g_checks);
        fclose(g_err);
        return 1;
    }
    fclose(g_err);
    printf("cohort_border_test: PASS (%ld checks, %ld runs (%ld started mid-input), %ld batches (%ld -p, %ld ending in a lone "
           "read), %ld reader errors, %ld borders served as breaks, %ld shifted borders rejected)\n",
           g_checks, g_runs, g_skip_runs, g_batches, g_smart_batches, g_smart_lone, g_errors, g_seg_breaks, g_seg_shift);
    return 0;
}
