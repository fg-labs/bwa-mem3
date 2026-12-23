/* read_source (src/read_source.c): a byte source that serves a queue of
 * segments to the FASTQ parser.
 *
 * The main check: take the batches of an input from cohort_scan_next, serve a
 * subset of them, in some order, as memory segments, plain-file segments or a
 * mix, through one read_source per input file into bseq_read_fast (with the
 * same batch size), and compare every batch it returns, read for read (name,
 * comment, sequence, quality), against the batch the
 * reader returns at that index when it reads the whole input. The inputs: the
 * shared parser corpus, single-end and paired with itself; generated
 * single-end, interleaved, mixed and paired inputs (each single file also read as
 * -p does), with either file of a pair shorter (its batches before the error), junk before the first header and no final newline; at several batch
 * sizes and parser buffer sizes. Subsets: every batch in order and every batch
 * in reverse (in each segment kind), and, with mixed segments, each of the
 * first seven batches and the last alone, and random subsets in random
 * orders. Two orders are fixed by the contract: the first batch is served first (it may
 * hold junk before its first header, which only the start of a stream may),
 * and a batch marked last is served last (the reader ends it at the end of the
 * input, not at a cut); the server marks them input_start and input_end.
 *
 * Also: the next segment is not asked for while the reader is still reading
 * the batch before it (the callback may block), every memory segment's buffer
 * is released once, and the source's own contract (breaks, RS_SEG_END, errors:
 * a failed callback, a truncated file, a failed read, malformed or unfilled
 * segments, a file range past off_t (and one just inside it), a zero-byte or
 * negative request, a segment after one marked input_end; none calls the
 * callback again), and a checked segment (check_crc): served whole when its
 * bytes match, and failed at its last read, without those bytes, when they do
 * not, for memory, file and empty segments, and through the reader; and
 * read_source_finish, which hashes the rest of a checked segment read only in
 * part and fails on a mismatch, and leaves a whole, unchecked or absent
 * segment as it is.
 *
 * The harness (CHECK, the stderr capture, reader_call) is
 * reader_call_test_util.h's, and the inputs and their drivers
 * reader_gen_test_util.h's, shared with cohort_border_test.c.
 *
 * Build: `make read_source_test` (reader TUs only, no bwa-mem3 link).
 */
#include "bwa.h"
#include "cohort_border.h"
#include "fast_reader.h"
#include "fast_reader_bseq.h"
#include "fr_fastq.h"
#include "framework/temp_path.h"
#include "fr_fastq_corpus.h"
#include "reader_call_test_util.h"   /* also the reader link stubs, and this test's err_fatal */
#include "reader_gen_test_util.h"
#include "read_arena.h"
#include "read_source.h"

#include <assert.h>
#include <fcntl.h>
#include <libdeflate.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static char *write_temp(const char *payload, size_t len) { return bwa_test_write_temp("read_source", payload, len); }

static int same_opt(const char *a, const char *b) { return (!a && !b) || (a && b && strcmp(a, b) == 0); }

/* The reads of two batches are the same, field by field. */
static int same_batch(const reader_call_t *a, const reader_call_t *b, char *why, size_t nwhy)
{
    if (a->n != b->n || a->size != b->size) {
        snprintf(why, nwhy, "%d reads/%lld bases, want %d/%lld", a->n, (long long)a->size, b->n, (long long)b->size);
        return 0;
    }
    for (int i = 0; i < a->n; i++) {
        const bseq1_t *x = &a->seqs[i], *y = &b->seqs[i];
        const char *f = NULL;
        if (strcmp(x->name, y->name) != 0) f = "name";
        else if (!same_opt(x->comment, y->comment)) f = "comment";
        else if (x->l_seq != y->l_seq || memcmp(x->seq, y->seq, (size_t)x->l_seq) != 0) f = "sequence";
        else if ((!x->qual) != (!y->qual) || (x->qual && memcmp(x->qual, y->qual, (size_t)x->l_seq) != 0)) f = "quality";
        if (f) {
            snprintf(why, nwhy, "read %d (%s, want %s): %s differs", i, x->name, y->name, f);
            return 0;
        }
    }
    return 1;
}

/* ---- serving batches ---------------------------------------------------------------- */

enum { MODE_MEM, MODE_FILE, MODE_MIX, N_MODES };
static const char *const MODE_NAME[N_MODES] = { "memory", "file", "mixed" };

typedef struct {
    const input_t *in;
    const cohort_desc_t *desc;   /* every batch of the input */
    const int *order;            /* the batches to serve, in order */
    int n_order;
    int f;                       /* which input of the batch: 0 or 1 */
    int mode;
    int next_i;                  /* the next entry of order to serve */
    int calls;                   /* calls of the callback */
    int ended;                   /* RS_SEG_END was given */
    int n_alloc, n_freed;        /* memory segment buffers */
    int after_end;               /* calls after RS_SEG_END */
} server_t;

static void free_counted(void *ctx)
{
    void **pair = (void **)ctx;   /* [0] the buffer, [1] the server */
    server_t *sv = (server_t *)pair[1];
    sv->n_freed++;
    free(pair[0]);
    free(pair);
}

static int serve_next(void *ctx, rs_segment_t *seg)
{
    server_t *sv = (server_t *)ctx;
    sv->calls++;
    if (sv->ended) sv->after_end++;
    if (sv->next_i >= sv->n_order) {
        sv->ended = 1;
        seg->kind = RS_SEG_END;
        return 0;
    }
    const int i = sv->next_i++;
    const cohort_desc_t *d = &sv->desc[sv->order[i]];
    const uint64_t beg = d->ubeg[sv->f], len = d->uend[sv->f] - d->ubeg[sv->f];
    int mem = sv->mode == MODE_MEM || (sv->mode == MODE_MIX && rnd(2) == 0);
    seg->input_start = d->index == 0;
    seg->input_end = d->last;   /* constrain() serves it last, which the source checks */
    seg->len = (size_t)len;
    if (mem) {
        seg->kind = RS_SEG_MEM;
        unsigned char *copy = (unsigned char *)xmalloc((size_t)len);
        memcpy(copy, sv->in->buf + beg, (size_t)len);
        void **pair = (void **)xmalloc(2 * sizeof(void *));
        pair[0] = copy; pair[1] = sv;
        seg->buf = copy;
        seg->free_buf = free_counted;
        seg->buf_ctx = pair;
        sv->n_alloc++;
    } else {
        seg->kind = RS_SEG_FILE_PLAIN;
        seg->fd = sv->in->fd;
        seg->offset = beg;
    }
    return 0;
}

/* ---- one input ---------------------------------------------------------------------- */

static long g_served_batches = 0, g_trials = 0, g_last_served = 0, g_junk_first = 0, g_smart_served = 0;
static long g_fasta_tail = 0;   /* served batches whose 1st input's range ends in a FASTA record */

/* The batches of one input at one batch size: from the scan, and from the reader
 * over the whole input. Returns the number of batches both agree on (a reader
 * error ends them); the two must also agree on where the batches end, and how
 * (the scan's -2 exactly where the reader aborts), or the input's later batches
 * would silently be served by no trial. */
static int reference(const corpus_t *c, int64_t task, cohort_desc_t **descs, reader_call_t **ref)
{
    fd_parser_t s1, s2, r1, r2;
    memset(&s2, 0, sizeof s2); memset(&r2, 0, sizeof r2);
    fdp_open(&s1, c->in[0].path); fdp_open(&r1, c->in[0].path);
    if (c->paired) { fdp_open(&s2, c->in[1].path); fdp_open(&r2, c->in[1].path); }
    cohort_scan_t *scan = cohort_scan_new(s1.fp, c->paired ? s2.fp : NULL, c->smart);
    int n = 0, cap = 16;
    *descs = (cohort_desc_t *)xmalloc((size_t)cap * sizeof(cohort_desc_t));
    *ref = (reader_call_t *)xmalloc((size_t)cap * sizeof(reader_call_t));
    for (;;) {
        if (n == cap) {
            cap *= 2;
            *descs = (cohort_desc_t *)xrealloc(*descs, (size_t)cap * sizeof(cohort_desc_t));
            *ref = (reader_call_t *)xrealloc(*ref, (size_t)cap * sizeof(reader_call_t));
        }
        int rs = cohort_scan_next(scan, task, &(*descs)[n], NULL);
        reader_call_ex(task, r1.fp, c->paired ? r2.fp : NULL, 1, c->smart, &(*ref)[n]);
        reader_call_t *rc = &(*ref)[n];
        if (rs != 1 || rc->fatal || rc->n == 0) {
            CHECK((rs == 1) == (!rc->fatal && rc->n > 0) && (rs == -2) == (rc->fatal != 0),
                  "%s, task %lld: at batch %d the scan returned %d, the reader %d reads (fatal %d)", c->name,
                  (long long)task, n, rs, rc->n, rc->fatal);
            reader_free(rc);
            break;
        }
        CHECK(rc->n == (*descs)[n].n_reads, "%s: scan and reader disagree on batch %d", c->name, n);
        n++;
    }
    cohort_scan_free(scan);
    fdp_close(&s1); fdp_close(&s2); fdp_close(&r1); fdp_close(&r2);
    return n;
}

/* A source over one block of memory, then the end. */
typedef struct { const char *buf; size_t len, off; } span_t;

static int span_read(void *ctx, void *buf, int len)
{
    span_t *m = (span_t *)ctx;
    size_t n = m->len - m->off;
    if (n > (size_t)len) n = (size_t)len;
    memcpy(buf, m->buf + m->off, n);
    m->off += n;
    return (int)n;
}

/* 1 when [beg, end) of `in`, parsed, ends in a FASTA record with a sequence (no
 * quality; a FASTQ record with a sequence always has one). An empty record,
 * which may be either, or a range that does not parse, gives 0. */
static int ends_with_fasta(const input_t *in, uint64_t beg, uint64_t end)
{
    span_t m = { in->buf + beg, (size_t)(end - beg), 0 };
    fr_fastq_t *fp = fr_fastq_init_src(span_read, &m);
    fr_fastq_rec_t r;
    int rc, fasta = 0;
    while ((rc = fr_fastq_next(fp, &r)) == 1) fasta = r.qual_l == 0 && r.seq_l > 0;
    fr_fastq_destroy(fp);
    return rc == 0 && fasta;
}

/* Serve `order` (indexes into descs) through read_sources and compare each batch
 * with the reference. */
static void serve(const corpus_t *c, int64_t task, int bufsz, const cohort_desc_t *descs, reader_call_t *ref,
                  const unsigned char *fasta_tail, const int *order, int n_order, int mode, const char *label)
{
    char what[512];
    snprintf(what, sizeof what, "%s%s, task %lld, bufsz %d, %s, %s segments", c->name, c->smart ? " (-p)" : "", (long long)task, bufsz,
             label, MODE_NAME[mode]);
    g_trials++;
    server_t sv[2];
    read_source_t *src[2] = { NULL, NULL };
    void *ks[2] = { NULL, NULL };
    const int n_in = c->paired ? 2 : 1;
    for (int f = 0; f < n_in; f++) {
        memset(&sv[f], 0, sizeof sv[f]);
        sv[f].in = &c->in[f]; sv[f].desc = descs; sv[f].order = order; sv[f].n_order = n_order;
        sv[f].f = f; sv[f].mode = mode;
        src[f] = read_source_new(serve_next, &sv[f]);
        ks[f] = fast_kseq_init_src(read_source_read, src[f]);
    }
    for (int k = 0; k < n_order; k++) {
        const int b = order[k];
        reader_call_t got;
        reader_call_ex(task, ks[0], ks[1], 1, c->smart, &got);
        char why[256];
        if (got.fatal) {
            CHECK(0, "%s: batch %d (served %d): the reader aborted: %s", what, b, k, got.fatal_msg);
            reader_free(&got);
            break;
        }
        CHECK(same_batch(&got, &ref[b], why, sizeof why), "%s: batch %d (served %d): %s", what, b, k, why);
        CHECK(got.warn[0] == '\0', "%s: batch %d (served %d): the reader printed \"%s\"", what, b, k, got.warn);
        g_served_batches++;
        g_smart_served += c->smart;
        if (descs[b].last) g_last_served++;
        if (b == 0 && c->in[0].len > 0 && c->in[0].buf[0] != '@' && c->in[0].buf[0] != '>') g_junk_first++;
        if (fasta_tail && fasta_tail[b]) g_fasta_tail++;
        reader_free(&got);
        /* Segment k + 1 is asked for only by the reader call for batch k + 1: a
         * reader still finishing batch k must not wait on the callback. */
        for (int f = 0; f < n_in; f++)
            if (k + 1 < n_order)
                CHECK(sv[f].next_i <= k + 1, "%s: input %d's segment %d was asked for while reading batch %d",
                      what, f + 1, k + 1, b);
    }
    /* Then the end: no reads, and nothing on stderr. */
    reader_call_t end;
    reader_call_ex(task, ks[0], ks[1], 1, c->smart, &end);
    CHECK(!end.fatal && end.n == 0, "%s: after the served batches the reader returned %d reads (fatal %d: %s)",
          what, end.n, end.fatal, end.fatal_msg);
    CHECK(end.warn[0] == '\0', "%s: after the served batches the reader printed \"%s\"", what, end.warn);
    reader_free(&end);
    for (int f = 0; f < n_in; f++) {
        CHECK(sv[f].ended && sv[f].after_end == 0, "%s: input %d: RS_SEG_END given %d, callback called %d times after it",
              what, f + 1, sv[f].ended, sv[f].after_end);
        fast_kseq_destroy(ks[f]);
        read_source_free(src[f]);
        CHECK(sv[f].n_alloc == sv[f].n_freed, "%s: input %d: %d buffers given, %d released", what, f + 1,
              sv[f].n_alloc, sv[f].n_freed);
    }
}

/* Put batch 0 first and a batch marked last at the end, keeping the rest in order. */
static void constrain(int *order, int n, const cohort_desc_t *descs)
{
    for (int i = 0; i < n; i++)
        if (order[i] == 0 && i > 0) { memmove(order + 1, order, (size_t)i * sizeof(int)); order[0] = 0; break; }
    for (int i = 0; i < n; i++)
        if (descs[order[i]].last && i < n - 1) {
            const int t = order[i];
            memmove(order + i, order + i + 1, (size_t)(n - 1 - i) * sizeof(int));
            order[n - 1] = t;
            break;
        }
}

static void run_one(const corpus_t *c, int64_t task, int bufsz)
{
    cohort_desc_t *descs;
    reader_call_t *ref;
    /* No batches is an empty input (reference() checks that the reader has none either). */
    const int nb = reference(c, task, &descs, &ref);
    if (nb > 0) {
        /* The batches whose 1st input's range ends in a FASTA record before the
         * end of the input: the parser must finish that record at the break. */
        unsigned char *fasta_tail = (unsigned char *)xmalloc((size_t)nb);
        for (int b = 0; b < nb; b++)
            fasta_tail[b] = descs[b].uend[0] < c->in[0].len
                         && ends_with_fasta(&c->in[0], descs[b].ubeg[0], descs[b].uend[0]);
        int *order = (int *)xmalloc((size_t)nb * sizeof(int));
        for (int mode = 0; mode < N_MODES; mode++) {
            for (int i = 0; i < nb; i++) order[i] = i;
            serve(c, task, bufsz, descs, ref, fasta_tail, order, nb, mode, "all in order");
            for (int i = 0; i < nb; i++) order[i] = nb - 1 - i;
            constrain(order, nb, descs);
            serve(c, task, bufsz, descs, ref, fasta_tail, order, nb, mode, "reversed");
            /* The single batches and random subsets only with mixed segments, which
             * pick memory or file at random per segment (the full orders above
             * cover each kind alone): they are most of the trials. */
            if (mode != MODE_MIX) continue;
            for (int i = 0; i < nb && i < 8; i++) {
                const int one = i == 7 ? nb - 1 : i;
                char lab[64];
                snprintf(lab, sizeof lab, "batch %d alone", one);
                serve(c, task, bufsz, descs, ref, fasta_tail, &one, 1, mode, lab);
            }
            for (int t = 0; t < 4; t++) {
                int n = 0;
                for (int i = 0; i < nb; i++) if (rnd(2)) order[n++] = i;
                for (int i = n - 1; i > 0; i--) { int j = (int)rnd((unsigned)i + 1), x = order[i]; order[i] = order[j]; order[j] = x; }
                if (n == 0) continue;
                constrain(order, n, descs);
                serve(c, task, bufsz, descs, ref, fasta_tail, order, n, mode, "random subset");
            }
        }
        free(order);
        free(fasta_tail);
    }
    for (int i = 0; i < nb; i++) reader_free(&ref[i]);
    free(ref);
    free(descs);
}

static void run_corpus(corpus_t *c)
{
    const int n_in = c->paired ? 2 : 1;
    int64_t bases = 0;
    for (int f = 0; f < n_in; f++) {
        c->in[f].path = write_temp(c->in[f].buf, c->in[f].len);
        c->in[f].fd = open(c->in[f].path, O_RDONLY);
        assert(c->in[f].fd >= 0);
        bases += (int64_t)c->in[f].len;   /* an upper bound on the bases */
    }
    const int64_t tasks[] = { 1, 101, 997, 7919, bases / 7 + 1, bases + 1 };
    static const int BUFSZ[] = { 0, 16 };
    for (size_t b = 0; b < sizeof BUFSZ / sizeof BUFSZ[0]; b++) {
        if (BUFSZ[b] == 0) unsetenv("FR_FASTQ_TEST_BUFSZ");
        else { char v[32]; snprintf(v, sizeof v, "%d", BUFSZ[b]); setenv("FR_FASTQ_TEST_BUFSZ", v, 1); }
        for (c->smart = 0; c->smart <= !c->paired; c->smart++)
            for (size_t t = 0; t < sizeof tasks / sizeof tasks[0]; t++) run_one(c, tasks[t], BUFSZ[b]);
        c->smart = 0;
    }
    unsetenv("FR_FASTQ_TEST_BUFSZ");
    for (int f = 0; f < n_in; f++) {
        close(c->in[f].fd);
        unlink(c->in[f].path); free(c->in[f].path); c->in[f].path = NULL;
    }
}

/* ---- input with lines between records ---------------------------------------------- */

static long g_junk_rejected = 0, g_junk_clean = 0;

/* FASTQ with a non-record line after some records, which the reader skips. A
 * batch whose range starts with such a line, served after a break, is rejected
 * with read_source's message; every other batch is served as usual. */
static void run_lines_between(void)
{
    sb_t a = { 0 };
    for (int i = 0; i < 200; i++) {
        char rec[128];
        snprintf(rec, sizeof rec, "@r%d\nACGTAC\n+\nIIIIII\n", i);
        sb_puts(&a, rec);
        if (rnd(3) == 0) sb_puts(&a, rnd(2) ? "; a note\n" : "\n# another\n");
    }
    corpus_t c;
    memset(&c, 0, sizeof c);
    c.name = "lines between records";
    c.in[0].buf = a.buf; c.in[0].len = a.len;
    c.in[0].path = write_temp(a.buf, a.len);
    c.in[0].fd = open(c.in[0].path, O_RDONLY);
    assert(c.in[0].fd >= 0);
    static const int64_t tasks[] = { 1, 13, 60, 97 };
    for (size_t t = 0; t < sizeof tasks / sizeof tasks[0]; t++) {
        cohort_desc_t *descs;
        reader_call_t *ref;
        const int nb = reference(&c, tasks[t], &descs, &ref);
        for (int b = 1; b < nb; b++) {
            uint64_t i = descs[b].ubeg[0];
            while (i < c.in[0].len && fr_segment_head_byte((unsigned char)a.buf[i]) == 0) i++;
            const int junk = i < c.in[0].len && fr_segment_head_byte((unsigned char)a.buf[i]) < 0;
            for (int mode = MODE_MEM; mode <= MODE_FILE; mode++) {
                if (!junk) {
                    serve(&c, tasks[t], 0, descs, ref, NULL, &b, 1, mode, "a batch alone");
                    g_junk_clean++;
                    continue;
                }
                server_t sv;
                memset(&sv, 0, sizeof sv);
                sv.in = &c.in[0]; sv.desc = descs; sv.order = &b; sv.n_order = 1; sv.mode = mode;
                read_source_t *src = read_source_new(serve_next, &sv);
                void *ks = fast_kseq_init_src(read_source_read, src);
                reader_call_t got;
                reader_call_ex(tasks[t], ks, NULL, 1, 0, &got);
                CHECK(got.fatal && strstr(got.warn, "does not start at a record") != NULL,
                      "lines between records, task %lld, batch %d, %s: fatal %d, stderr \"%s\"",
                      (long long)tasks[t], b, MODE_NAME[mode], got.fatal, got.warn);
                CHECK(sv.calls == 1, "the callback was called %d times, want 1", sv.calls);
                reader_free(&got);
                fast_kseq_destroy(ks);
                read_source_free(src);
                CHECK(sv.n_alloc == sv.n_freed, "%d buffers given, %d released", sv.n_alloc, sv.n_freed);
                g_junk_rejected++;
            }
        }
        for (int i = 0; i < nb; i++) reader_free(&ref[i]);
        free(ref);
        free(descs);
    }
    close(c.in[0].fd);
    unlink(c.in[0].path);
    free(c.in[0].path);
    free(a.buf);
}

/* ---- the source's own contract ------------------------------------------------------ */

typedef struct {
    rs_segment_t segs[8];
    int n, i, calls, fail_at;    /* fail_at: the call (from 1) that returns -1; 0 never */
} list_t;

static int list_next(void *ctx, rs_segment_t *seg)
{
    list_t *l = (list_t *)ctx;
    l->calls++;
    if (l->fail_at && l->calls == l->fail_at) return -1;
    if (l->i >= l->n) { seg->kind = RS_SEG_END; return 0; }
    *seg = l->segs[l->i++];
    return 0;
}

static rs_segment_t mem_seg(const char *s, int start)
{
    rs_segment_t g;
    memset(&g, 0, sizeof g);
    g.kind = RS_SEG_MEM; g.buf = (const unsigned char *)s; g.len = strlen(s); g.input_start = start;
    return g;
}

static int g_freed = 0;
static void count_free(void *ctx) { (void)ctx; g_freed++; }

/* Drive read_source_read with `len`-byte requests and record what it returns:
 * bytes as themselves, a break as '|', the end as '$', an error as '!'. Stops
 * after the end or an error (calling once more to see it stays put). */
static void drive(read_source_t *s, int len, char *out, size_t cap)
{
    size_t o = 0;
    char buf[64];
    for (int guard = 0; guard < 200 && o + 2 < cap; guard++) {
        const int r = read_source_read(s, buf, len);
        if (r > 0) { memcpy(out + o, buf, (size_t)r); o += (size_t)r; continue; }
        out[o++] = r == FR_SRC_BREAK ? '|' : r == 0 ? '$' : '!';
        if (r == 0 || r == -1) {
            const int again = read_source_read(s, buf, len);
            if (again != r) out[o++] = '?';
            break;
        }
    }
    out[o] = '\0';
}

static void contract_tests(void)
{
    char out[256];
    /* Breaks: none before an input_start first segment, one before any other
     * first segment, one at the end of each segment (an empty one too), then
     * the end, after which the callback is not called. */
    {
        list_t l = { .n = 3 };
        l.segs[0] = mem_seg("@a\nAC\n+\nII\n", 1);
        l.segs[1] = mem_seg("", 0);
        l.segs[2] = mem_seg(">b\nGT\n", 0);
        read_source_t *s = read_source_new(list_next, &l);
        drive(s, 5, out, sizeof out);
        CHECK(strcmp(out, "@a\nAC\n+\nII\n||>b\nGT\n|$") == 0, "input_start first segment: got \"%s\"", out);
        CHECK(l.calls == 4, "the callback was called %d times, want 4 (3 segments and the end)", l.calls);
        read_source_free(s);
    }
    {
        list_t l = { .n = 2 };
        l.segs[0] = mem_seg(">b\nGT\n", 0);
        l.segs[1] = mem_seg("@c\nA\n+\nI\n", 0);
        read_source_t *s = read_source_new(list_next, &l);
        drive(s, 64, out, sizeof out);
        CHECK(strcmp(out, "|>b\nGT\n|@c\nA\n+\nI\n|$") == 0, "first segment not at the start: got \"%s\"", out);
        read_source_free(s);
    }
    {
        list_t l = { .n = 0 };
        read_source_t *s = read_source_new(list_next, &l);
        drive(s, 8, out, sizeof out);
        CHECK(strcmp(out, "$") == 0 && l.calls == 1, "no segments: got \"%s\", %d calls", out, l.calls);
        read_source_free(s);
    }
    /* A segment after a break may start with blank lines, but must then start
     * a header; one that starts with any other byte is rejected. */
    {
        list_t l = { .n = 2 };
        l.segs[0] = mem_seg("\n\r\n>b\nGT\n", 0);
        l.segs[1] = mem_seg("\n; a note\n@c\nA\n+\nI\n", 0);
        read_source_t *s = read_source_new(list_next, &l);
        const off_t mark = capture_mark();
        drive(s, 3, out, sizeof out);
        char err[512];
        captured_since(mark, err, sizeof err);
        /* the message names the segment, its length, and the byte and where it is */
        CHECK(strcmp(out, "|\n\r\n>b\nGT\n|!") == 0 && l.calls == 2
                  && strstr(err, "memory segment 2 (19 bytes) does not start at a record "
                                 "(byte 0x3b at its offset 1") != NULL,
              "a segment starting with a non-record line: got \"%s\", %d calls, stderr \"%s\"", out, l.calls, err);
        read_source_free(s);
    }
    {
        list_t l = { .n = 1 };
        l.segs[0] = mem_seg("; a note\n@c\nA\n+\nI\n", 1);
        read_source_t *s = read_source_new(list_next, &l);
        drive(s, 64, out, sizeof out);
        CHECK(strcmp(out, "; a note\n@c\nA\n+\nI\n|$") == 0, "junk at the start of the input: got \"%s\"", out);
        read_source_free(s);
    }
    /* A segment marked input_end must be the last one: the callback's next answer
     * must be RS_SEG_END, and a segment instead is an error (released once), not
     * read on into the same batch. Unmarked, the order is not checked. */
    {
        list_t l = { .n = 1 };
        l.segs[0] = mem_seg("@a\nAC\n+\nII\n", 1); l.segs[0].input_end = 1;
        read_source_t *s = read_source_new(list_next, &l);
        drive(s, 64, out, sizeof out);
        CHECK(strcmp(out, "@a\nAC\n+\nII\n|$") == 0 && l.calls == 2, "input_end, then the end: got \"%s\", %d calls",
              out, l.calls);
        read_source_free(s);
    }
    {
        g_freed = 0;
        list_t l = { .n = 3 };
        l.segs[0] = mem_seg(">a\nGT\n", 0);
        l.segs[1] = mem_seg(">b\nGT\n", 0); l.segs[1].input_end = 1;
        l.segs[2] = mem_seg(">c\nGT\n", 0); l.segs[2].free_buf = count_free;
        read_source_t *s = read_source_new(list_next, &l);
        const off_t mark = capture_mark();
        drive(s, 64, out, sizeof out);
        char err[256];
        captured_since(mark, err, sizeof err);
        CHECK(strcmp(out, "|>a\nGT\n|>b\nGT\n|!") == 0 && l.calls == 3
                  && strstr(err, "memory segment 3 (6 bytes) was served after segment 2, which was marked as the end")
                         != NULL,
              "a segment after input_end: got \"%s\", %d calls, stderr \"%s\"", out, l.calls, err);
        read_source_free(s);
        CHECK(g_freed == 1, "a segment after input_end: %d buffers released, want 1", g_freed);
    }
    {
        /* through the reader: a last batch with a batch after it is a reader error,
         * not one batch holding both */
        list_t l = { .n = 2 };
        l.segs[0] = mem_seg("@a\nAC\n+\nII\n", 1); l.segs[0].input_end = 1;
        l.segs[1] = mem_seg("@b\nAC\n+\nII\n", 0);
        read_source_t *s = read_source_new(list_next, &l);
        void *ks = fast_kseq_init_src(read_source_read, s);
        reader_call_t rc;
        reader_call_ex(1000, ks, NULL, 1, 0, &rc);
        CHECK(rc.fatal && strstr(rc.warn, "which was marked as the end of the input") != NULL,
              "a segment after input_end through the reader: fatal %d, %d reads, stderr \"%s\"", rc.fatal, rc.n,
              rc.warn);
        reader_free(&rc);
        fast_kseq_destroy(ks);
        read_source_free(s);
    }

    /* Errors, each sticky and without another call of the callback. */
    {
        list_t l = { .n = 2, .fail_at = 2 };
        l.segs[0] = mem_seg(">b\nGT\n", 1);
        l.segs[1] = mem_seg(">c\nGT\n", 0);
        read_source_t *s = read_source_new(list_next, &l);
        drive(s, 64, out, sizeof out);
        CHECK(strcmp(out, ">b\nGT\n|!") == 0 && l.calls == 2, "a failed callback: got \"%s\", %d calls", out, l.calls);
        read_source_free(s);
    }
    {
        /* the rejected segment is still released, once, by read_source_free */
        g_freed = 0;
        list_t l = { .n = 2 };
        l.segs[0] = mem_seg(">b\nGT\n", 0); l.segs[0].free_buf = count_free;
        l.segs[1] = mem_seg(">c\nGT\n", 1); l.segs[1].free_buf = count_free;
        read_source_t *s = read_source_new(list_next, &l);
        drive(s, 64, out, sizeof out);
        CHECK(strcmp(out, "|>b\nGT\n|!") == 0 && l.calls == 2, "input_start on a later segment: got \"%s\", %d calls",
              out, l.calls);
        read_source_free(s);
        CHECK(g_freed == 2, "input_start on a later segment: %d buffers released, want 2", g_freed);
    }
    {
        /* a callback that returns 0 without filling the segment: kind 0 */
        list_t l = { .n = 1 };
        memset(&l.segs[0], 0, sizeof l.segs[0]);
        read_source_t *s = read_source_new(list_next, &l);
        const off_t mark = capture_mark();
        drive(s, 64, out, sizeof out);
        char err[256];
        captured_since(mark, err, sizeof err);
        CHECK(strcmp(out, "!") == 0 && l.calls == 1 && strstr(err, "unknown kind") != NULL,
              "an unfilled segment: got \"%s\", %d calls, stderr \"%s\"", out, l.calls, err);
        read_source_free(s);
    }
    {
        /* a request for no bytes, or fewer, is an error, and sticky; also after the end */
        static const int LENS[] = { 0, -1, INT_MIN };
        for (size_t i = 0; i < sizeof LENS / sizeof LENS[0]; i++) {
            for (int after_end = 0; after_end < 2; after_end++) {
                list_t l = { .n = 1 };
                l.segs[0] = mem_seg(">b\nGT\n", 1);
                read_source_t *s = read_source_new(list_next, &l);
                char buf[8];
                int calls = 0;
                if (after_end) {   /* read the segment and the end first */
                    while (read_source_read(s, buf, 8) != 0 && calls < 10) calls++;
                }
                const off_t mark = capture_mark();
                const int r0 = read_source_read(s, buf, LENS[i]);
                const int r1 = read_source_read(s, buf, 8);
                char err[256];
                captured_since(mark, err, sizeof err);
                CHECK(r0 == -1 && r1 == -1 && l.calls == (after_end ? 2 : 0)
                          && strstr(err, "non-positive number of bytes") != NULL,
                      "a request for %d bytes%s: %d then %d, %d calls, stderr \"%s\"", LENS[i],
                      after_end ? " after the end" : "", r0, r1, l.calls, err);
                read_source_free(s);
            }
        }
    }
    {
        list_t l = { .n = 1 };
        l.segs[0] = mem_seg("", 0);
        l.segs[0].buf = NULL; l.segs[0].len = 4;   /* a length but no buffer */
        read_source_t *s = read_source_new(list_next, &l);
        const off_t mark = capture_mark();
        drive(s, 64, out, sizeof out);
        char err[256];
        captured_since(mark, err, sizeof err);
        CHECK(strcmp(out, "!") == 0 && l.calls == 1
                  && strstr(err, "memory segment 1 (4 bytes) has a length but no buffer") != NULL,
              "a NULL buffer with a length: got \"%s\", stderr \"%s\"", out, err);
        read_source_free(s);
    }
    {
        /* a NULL buffer without a length is an empty segment, not an error */
        list_t l = { .n = 1 };
        l.segs[0] = mem_seg("", 0);
        l.segs[0].buf = NULL;
        read_source_t *s = read_source_new(list_next, &l);
        drive(s, 64, out, sizeof out);
        CHECK(strcmp(out, "||$") == 0 && l.calls == 2, "a NULL buffer with no length: got \"%s\", %d calls", out,
              l.calls);
        read_source_free(s);
    }
    {
        /* a zero-length file range reads nothing, so it is not checked against the file */
        list_t l = { .n = 1 };
        memset(&l.segs[0], 0, sizeof l.segs[0]);
        l.segs[0].kind = RS_SEG_FILE_PLAIN; l.segs[0].fd = 0; l.segs[0].offset = 1000000; l.segs[0].len = 0;
        read_source_t *s = read_source_new(list_next, &l);
        drive(s, 64, out, sizeof out);
        CHECK(strcmp(out, "||$") == 0 && l.calls == 2, "a zero-length file range: got \"%s\", %d calls", out, l.calls);
        read_source_free(s);
    }
    {
        list_t l = { .n = 1 };
        memset(&l.segs[0], 0, sizeof l.segs[0]);
        l.segs[0].kind = (rs_seg_kind_t)77;
        read_source_t *s = read_source_new(list_next, &l);
        const off_t mark = capture_mark();
        drive(s, 64, out, sizeof out);
        char err[256];
        captured_since(mark, err, sizeof err);
        CHECK(strcmp(out, "!") == 0 && l.calls == 1 && strstr(err, "segment 1 has an unknown kind (77)") != NULL,
              "an unknown kind: got \"%s\", %d calls, stderr \"%s\"", out, l.calls, err);
        read_source_free(s);
    }
    {
        list_t l = { .n = 1 };
        memset(&l.segs[0], 0, sizeof l.segs[0]);
        l.segs[0].kind = RS_SEG_FILE_PLAIN; l.segs[0].fd = -1; l.segs[0].len = 3;
        read_source_t *s = read_source_new(list_next, &l);
        const off_t mark = capture_mark();
        drive(s, 64, out, sizeof out);
        char err[256];
        captured_since(mark, err, sizeof err);
        CHECK(strcmp(out, "!") == 0 && l.calls == 1
                  && strstr(err, "file segment 1 (3 bytes at offset 0) has a negative descriptor (-1)") != NULL,
              "a negative descriptor: got \"%s\", %d calls, stderr \"%s\"", out, l.calls, err);
        read_source_free(s);
    }
    /* A file range must end at or before 2^63 - 1 (offset + len fits in an off_t).
     * One that does not is rejected when its segment is taken, before any byte or
     * break: past 2^64, past 2^63 - 1, ending at 2^63 exactly, and a length past
     * 2^63 - 1 on its own. One that ends at 2^63 - 1 exactly is taken (and its
     * read then fails: the file is far shorter, or the system rejects the
     * offset). */
    {
        static const struct { uint64_t offset; uint64_t len; int fits; } RANGES[] = {
            { UINT64_MAX - 1, 4, 0 },
            { (uint64_t)INT64_MAX - 1, 4, 0 },
            { (uint64_t)INT64_MAX - 3, 4, 0 },               /* ends at 2^63 */
            { 0, (uint64_t)INT64_MAX + 1, 0 },               /* the length alone is too long */
            { 1, (uint64_t)INT64_MAX, 0 },                   /* ends at 2^63 */
            { (uint64_t)INT64_MAX - 4, 4, 1 },               /* ends at 2^63 - 1 */
            { (uint64_t)1 << 41, 4, 1 },                     /* in range, past 1 TiB */
        };
        static const char TXT[] = "@r\nAC\n+\nII\n";
        char *path = write_temp(TXT, sizeof TXT - 1);
        const int fd = open(path, O_RDONLY);
        assert(fd >= 0);
        for (size_t i = 0; i < sizeof RANGES / sizeof RANGES[0]; i++) {
            list_t l = { .n = 1 };
            memset(&l.segs[0], 0, sizeof l.segs[0]);
            l.segs[0].kind = RS_SEG_FILE_PLAIN; l.segs[0].fd = fd;
            l.segs[0].offset = RANGES[i].offset; l.segs[0].len = (size_t)RANGES[i].len;
            read_source_t *s = read_source_new(list_next, &l);
            const off_t mark = capture_mark();
            drive(s, 64, out, sizeof out);
            char err[256];
            captured_since(mark, err, sizeof err);
            const int rejected = strstr(err, "does not fit in off_t") != NULL;
            CHECK(strcmp(out, RANGES[i].fits ? "|!" : "!") == 0 && l.calls == 1 && rejected == !RANGES[i].fits,
                  "a file range of %llu bytes at offset %llu: got \"%s\", %d calls, stderr \"%s\"",
                  (unsigned long long)RANGES[i].len, (unsigned long long)RANGES[i].offset, out, l.calls, err);
            read_source_free(s);
        }
        close(fd);
        unlink(path);
        free(path);
    }
    /* A failed pread (a closed descriptor) is an error, with errno's message. */
    {
        const int fd = open("/dev/null", O_RDONLY);
        assert(fd >= 0);
        close(fd);   /* fd is now a closed descriptor: pread fails with EBADF */
        list_t l = { .n = 1 };
        memset(&l.segs[0], 0, sizeof l.segs[0]);
        l.segs[0].kind = RS_SEG_FILE_PLAIN; l.segs[0].fd = fd; l.segs[0].offset = 7; l.segs[0].len = 4;
        read_source_t *s = read_source_new(list_next, &l);
        const off_t mark = capture_mark();
        drive(s, 64, out, sizeof out);
        char err[256];
        captured_since(mark, err, sizeof err);
        CHECK(strcmp(out, "|!") == 0 && l.calls == 1
                  && strstr(err, "reading 4 bytes at offset 7 of file segment 1 (4 bytes at offset 7)") != NULL,
              "a failed pread: got \"%s\", %d calls, stderr \"%s\"", out, l.calls, err);
        read_source_free(s);
    }
    /* File segments: a range is read with pread (at any position of the
     * descriptor), and a range past the end of the file is an error. */
    {
        static const char TXT[] = "0123456789@r\nAC\n+\nII\n";
        char *path = write_temp(TXT, sizeof TXT - 1);
        int fd = open(path, O_RDONLY);
        assert(fd >= 0);
        list_t l = { .n = 2 };
        memset(l.segs, 0, sizeof l.segs);
        l.segs[0].kind = RS_SEG_FILE_PLAIN; l.segs[0].fd = fd; l.segs[0].offset = 10; l.segs[0].len = 11;
        l.segs[1].kind = RS_SEG_FILE_PLAIN; l.segs[1].fd = fd; l.segs[1].offset = 10; l.segs[1].len = 12;
        read_source_t *s = read_source_new(list_next, &l);
        drive(s, 4, out, sizeof out);
        /* (4-byte requests: the last one meets the end of the file, and fails whole) */
        CHECK(strcmp(out, "|@r\nAC\n+\nII\n|@r\nAC\n+\n!") == 0, "file segments, the 2nd past the end: got \"%s\"",
              out);
        read_source_free(s);
        /* Through the reader, a truncated file is a reader error. */
        list_t l2 = { .n = 1 };
        memset(l2.segs, 0, sizeof l2.segs);
        l2.segs[0].kind = RS_SEG_FILE_PLAIN; l2.segs[0].fd = fd; l2.segs[0].offset = 10; l2.segs[0].len = 40;
        read_source_t *s2 = read_source_new(list_next, &l2);
        void *ks = fast_kseq_init_src(read_source_read, s2);
        reader_call_t rc;
        reader_call_ex(1000, ks, NULL, 1, 0, &rc);
        CHECK(rc.fatal && strstr(rc.warn, "ERROR: read_source: the file ends at offset 21, inside file segment 1")
                              != NULL,
              "a truncated file through the reader: fatal %d, stderr \"%s\"", rc.fatal, rc.warn);
        reader_free(&rc);
        fast_kseq_destroy(ks);
        read_source_free(s2);
        close(fd);
        unlink(path);
        free(path);
    }
    /* A checked segment (check_crc): its bytes pass when their CRC-32 is the
     * segment's crc; otherwise the read that reaches its end fails, and its
     * bytes are not returned, so a parser cannot finish the last record. */
    {
        static const char REC[] = "@a\nAC\n+\nII\n";
        const uint32_t good = (uint32_t)libdeflate_crc32(0, REC, sizeof REC - 1);
        list_t l = { .n = 2 };
        l.segs[0] = mem_seg(REC, 1); l.segs[0].check_crc = 1; l.segs[0].crc = good;
        l.segs[1] = mem_seg("", 0); l.segs[1].check_crc = 1; l.segs[1].crc = 0;
        read_source_t *s = read_source_new(list_next, &l);
        drive(s, 5, out, sizeof out);
        CHECK(strcmp(out, "@a\nAC\n+\nII\n||$") == 0, "checked segments that match: got \"%s\"", out);
        read_source_free(s);

        list_t l2 = { .n = 2 };
        l2.segs[0] = mem_seg(REC, 1); l2.segs[0].check_crc = 1; l2.segs[0].crc = good ^ 1u;
        l2.segs[1] = mem_seg(">b\nGT\n", 0);
        read_source_t *s2 = read_source_new(list_next, &l2);
        const off_t mark = capture_mark();
        drive(s2, 5, out, sizeof out);
        char err[512];
        captured_since(mark, err, sizeof err);
        /* 5-byte requests: the first two (10 bytes) are served, the third (the last byte) fails */
        CHECK(strcmp(out, "@a\nAC\n+\nII!") == 0 && l2.calls == 1
                  && strstr(err, "ERROR: read_source: the bytes of memory segment 1 (11 bytes) are not the ones it "
                                 "was made from (CRC-32 ") != NULL,
              "a checked segment that does not match: got \"%s\", %d calls, stderr \"%s\"", out, l2.calls, err);
        read_source_free(s2);

        list_t l3 = { .n = 1 };
        l3.segs[0] = mem_seg("", 1); l3.segs[0].check_crc = 1; l3.segs[0].crc = 7;
        read_source_t *s3 = read_source_new(list_next, &l3);
        const off_t mark3 = capture_mark();
        drive(s3, 5, out, sizeof out);
        captured_since(mark3, err, sizeof err);
        CHECK(strcmp(out, "!") == 0 && strstr(err, "memory segment 1 (0 bytes) is empty, but its checksum is 00000007")
                                           != NULL,
              "an empty checked segment with a non-zero crc: got \"%s\", stderr \"%s\"", out, err);
        read_source_free(s3);

        /* read_source_finish: a checked segment read only in part is hashed to
         * its end (its rest is not served), and compared then; one read to its
         * end, an unchecked one, and no segment pass as they are; a failed
         * source stays failed. */
        for (int match = 0; match < 2; match++) {
            list_t lp = { .n = 1 };
            lp.segs[0] = mem_seg(REC, 1); lp.segs[0].check_crc = 1; lp.segs[0].crc = match ? good : good ^ 1u;
            read_source_t *sp = read_source_new(list_next, &lp);
            char part[4];
            CHECK(read_source_read(sp, part, 4) == 4, "a partial read of a checked segment");
            const off_t markp = capture_mark();
            const int fin = read_source_finish(sp);
            captured_since(markp, err, sizeof err);
            if (match)
                CHECK(fin == 0 && err[0] == '\0', "finish, matching rest: %d, stderr \"%s\"", fin, err);
            else
                CHECK(fin == -1 && strstr(err, "ERROR: read_source: the bytes of memory segment 1 (11 bytes) are not the "
                                               "ones it was made from (CRC-32 ") != NULL,
                      "finish, other bytes: %d, stderr \"%s\"", fin, err);
            CHECK(read_source_read(sp, part, 4) == (match ? FR_SRC_BREAK : -1),
                  "after finish the segment is used up (or the source failed)");
            read_source_free(sp);
        }
        {
            list_t lu = { .n = 1 };
            lu.segs[0] = mem_seg(REC, 1); lu.segs[0].crc = good ^ 1u;   /* not checked: crc unused */
            read_source_t *su = read_source_new(list_next, &lu);
            char part[4];
            CHECK(read_source_read(su, part, 4) == 4, "a partial read of an unchecked segment");
            CHECK(read_source_finish(su) == 0, "finish leaves an unchecked segment alone");
            read_source_free(su);
            read_source_t *sn = read_source_new(list_next, &lu);
            CHECK(read_source_finish(sn) == 0, "finish with no segment taken");
            CHECK(read_source_finish(NULL) == 0, "finish of NULL");
            read_source_free(sn);
            list_t lw = { .n = 1 };
            lw.segs[0] = mem_seg(REC, 1); lw.segs[0].check_crc = 1; lw.segs[0].crc = good ^ 1u;
            read_source_t *sw = read_source_new(list_next, &lw);
            const off_t markw = capture_mark();
            drive(sw, 64, out, sizeof out);   /* fails at the end of the segment */
            CHECK(read_source_finish(sw) == -1, "finish of a source that failed");
            captured_since(markw, err, sizeof err);
            read_source_free(sw);
        }

        /* A file segment, through the reader: the file the crc was taken from
         * reads; a file of the same size with other bases is a reader error. */
        static const char GOOD[] = "@r\nACGT\n+\nIIII\n";
        static const char OTHER[] = "@r\nACGA\n+\nIIII\n";
        for (int k = 0; k < 2; k++) {
            char *path = write_temp(k == 0 ? GOOD : OTHER, sizeof GOOD - 1);
            int fd = open(path, O_RDONLY);
            assert(fd >= 0);
            list_t lf = { .n = 1 };
            memset(lf.segs, 0, sizeof lf.segs);
            lf.segs[0].kind = RS_SEG_FILE_PLAIN; lf.segs[0].fd = fd; lf.segs[0].len = sizeof GOOD - 1;
            lf.segs[0].input_start = 1; lf.segs[0].check_crc = 1;
            lf.segs[0].crc = (uint32_t)libdeflate_crc32(0, GOOD, sizeof GOOD - 1);
            read_source_t *sf = read_source_new(list_next, &lf);
            void *ks = fast_kseq_init_src(read_source_read, sf);
            reader_call_t rc;
            reader_call_ex(1000, ks, NULL, 1, 0, &rc);
            if (k == 0)
                CHECK(!rc.fatal && rc.n == 1 && strcmp(rc.seqs[0].seq, "ACGT") == 0,
                      "a checked file segment that matches: fatal %d, %d reads", rc.fatal, rc.n);
            else
                CHECK(rc.fatal && strstr(rc.warn, "ERROR: read_source: the bytes of file segment 1 (15 bytes at offset "
                                                  "0) are not the ones it was made from") != NULL,
                      "a checked file segment of the same size with other bases: fatal %d, stderr \"%s\"", rc.fatal,
                      rc.warn);
            reader_free(&rc);
            fast_kseq_destroy(ks);
            read_source_free(sf);
            close(fd);
            unlink(path);
            free(path);
        }
    }
    /* Through the reader, a failed callback is a reader error. */
    {
        list_t l = { .n = 1, .fail_at = 2 };
        l.segs[0] = mem_seg("@a\nAC\n+\nII\n", 1);
        read_source_t *s = read_source_new(list_next, &l);
        void *ks = fast_kseq_init_src(read_source_read, s);
        reader_call_t rc;
        reader_call_ex(1000, ks, NULL, 1, 0, &rc);
        CHECK(rc.fatal && strstr(rc.warn, "ERROR: read_source: the next-segment callback failed") != NULL,
              "a failed callback through the reader: fatal %d, stderr \"%s\"", rc.fatal, rc.warn);
        reader_free(&rc);
        fast_kseq_destroy(ks);
        read_source_free(s);
    }
    /* Buffers: released when used up, or by read_source_free when not. */
    {
        g_freed = 0;
        list_t l = { .n = 2 };
        l.segs[0] = mem_seg(">b\nGT\n", 1); l.segs[0].free_buf = count_free;
        l.segs[1] = mem_seg(">c\nGT\n", 0); l.segs[1].free_buf = count_free;
        read_source_t *s = read_source_new(list_next, &l);
        char buf[64];
        int r = read_source_read(s, buf, 64);
        CHECK(r == 6 && g_freed == 0, "first read %d, %d released", r, g_freed);
        r = read_source_read(s, buf, 64);
        CHECK(r == FR_SRC_BREAK && g_freed == 1, "end of the 1st segment: %d, %d released", r, g_freed);
        r = read_source_read(s, buf, 2);
        CHECK(r == 2 && g_freed == 1, "start of the 2nd segment: %d, %d released", r, g_freed);
        read_source_free(s);
        CHECK(g_freed == 2, "read_source_free released %d buffers, want 2", g_freed);
        read_source_free(NULL);
    }
}

int main(void)
{
    if (capture_begin("read_source_stderr") != 0) return 2;

    contract_tests();

    /* The shared corpus (the last case is malformed: only its batches before the
     * error are served), single-end and paired with itself, and the fuzz payload. */
    run_shared_cases(run_corpus);
    run_generated_with(run_corpus, "single-end, odd count", 151, 0, 0, GEN_PLAIN, GEN_PLAIN);
    run_generated_with(run_corpus, "single-end, junk, no final newline", 150, 0, 0, GEN_JUNKY, GEN_JUNKY);
    run_generated_with(run_corpus, "interleaved", 200, 0, 0, GEN_M1, GEN_M1);
    run_generated_with(run_corpus, "mixed -p", 200, 0, 0, GEN_SMART, GEN_SMART);
    run_generated_with(run_corpus, "paired, equal, junk and no final newline", 150, 150, 1, GEN_M1J, GEN_M2N);
    run_generated_with(run_corpus, "paired, 1st shorter by 3", 120, 123, 1, GEN_M1, GEN_M2);
    run_generated_with(run_corpus, "paired, 2nd shorter by 3", 123, 120, 1, GEN_M1, GEN_M2);
    run_lines_between();

    /* Every path the comparison is meant to cover was reached. */
    CHECK(g_last_served > 0, "no batch marked last was served");
    CHECK(g_junk_first > 0, "no first batch with junk before its first header was served");
    CHECK(g_smart_served > 0, "no -p batch was served");
    CHECK(g_junk_rejected > 0 && g_junk_clean > 0, "lines between records: %ld batches rejected, %ld served",
          g_junk_rejected, g_junk_clean);
    CHECK(g_fasta_tail > 0, "no served batch ended in a FASTA record before the end of the input");

    capture_end();
    if (g_fail) {
        fprintf(g_out, "read_source_test: FAILED (%ld checks)\n", g_checks);
        return 1;
    }
    printf("read_source_test: PASS (%ld checks, %ld trials, %ld batches served, %ld last, %ld -p, "
           "%ld FASTA tails)\n", g_checks, g_trials, g_served_batches, g_last_served, g_smart_served, g_fasta_tail);
    return 0;
}
