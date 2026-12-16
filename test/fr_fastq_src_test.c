/* fr_fastq over a caller-supplied byte source (fr_fastq_init_src).
 *
 * The oracle is the same parser over a fast_reader on a file, which
 * fr_fastq_diff_test.c holds to kseq. Over the shared corpus
 * (fr_fastq_corpus.h, plus a few shapes only this test needs), at a ladder of
 * parser buffer sizes (FR_FASTQ_TEST_BUFSZ) and source chunk sizes, it checks:
 *
 *   1. a source-fed parse returns the records, the final status and the
 *      fr_fastq_tell offsets of the fd-fed parse;
 *   2. fr_fastq_tell after each record is a record end: the input cut there
 *      parses to exactly the records returned so far, and the full input's
 *      length is reported at the end;
 *   3. segments: cut the input at a random subset of record ends, serve the
 *      pieces in a shuffled order (the input's first piece first) with
 *      FR_SRC_BREAK after each, and every
 *      piece yields exactly the records it held in the whole input, with
 *      fr_fastq_tell counting the bytes served;
 *   4. a record is returned before the source serves any byte of a later
 *      segment, which matters for FASTA, whose records end only at the next
 *      header;
 *   5. bseq_read_fast over sources (single-end and paired, mate 2 a distinct
 *      input: mate 1 with its letters' case swapped) returns the same batches
 *      as over files, with breaks at random record ends;
 *   6. a source error surfaces as -2 (whatever negative value it returns,
 *      at any point of the stream, including after records and breaks), as
 *      does a source that claims more bytes than it was asked for; the
 *      records before the error are the input's first records (a whole
 *      record the source served before failing among them), and the parser
 *      does not call the source again; an over-count is reported on stderr
 *      once, even when the bytes before it are rejected first; a NULL source
 *      aborts at init;
 *   7. a break off a record end (anywhere but an fr_fastq_tell offset) is
 *      either harmless (the same records) or reported as -2, never a silent
 *      change of the records; and a segment that does not start at a record
 *      is reported as -2 even as the first one, when a break comes first;
 *   8. a source that returns one byte a call is read on until the parser's
 *      buffer is full or the source returns 0, an error or a break, not
 *      rescanned after every byte (fr_fastq_test_refills, built with
 *      -DFR_TEST_SCAN_COUNTS), and its records and break are kept;
 *   9. under -p, a full batch whose last read waits for a mate ends at the
 *      segment's end without the source being asked for the next segment, and
 *      that read does not pair with a read of its name in the next one, while
 *      inside a segment the read after it still decides;
 *  10. fr_fastq_peek over a source shows the first segment and says the input
 *      ends there only when it does.
 *
 * Build: `make fr_fastq_src_test` (reader TUs only, no bwa-mem3 link).
 */
#include "bwa.h"
#include "fast_reader.h"
#include "fast_reader_bseq.h"
#include "fr_fastq.h"
#include "kvec.h"
#include "framework/temp_path.h"
#include "fr_fastq_corpus.h"

#include <assert.h>
#include <ctype.h>
#include <fcntl.h>
#include <limits.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "reader_link_stubs.h"   /* stage_prof stubs; the error exit is src/fatal_exit.c */

static int g_fail = 0;
static int g_checks = 0;

#define CHECK(cond, ...) do {                                         \
        g_checks++;                                                   \
        if (!(cond)) {                                                \
            g_fail = 1;                                               \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);      \
            fprintf(stderr, __VA_ARGS__);                             \
            fprintf(stderr, "\n");                                    \
        }                                                             \
    } while (0)

static void *xmalloc(size_t n) { void *p = malloc(n ? n : 1); if (!p) abort(); return p; }

/* ---- parsed records ------------------------------------------------------ */

typedef struct { char *s; size_t l; } field_t;
typedef struct { field_t name, comment, seq, qual; } rec_t;

/* A whole parse: the records, the fr_fastq_tell after each, the status that
 * ended it (0 or -2) and fr_fastq_tell after that status. */
typedef struct {
    kvec_t(rec_t) r;              /* the records */
    kvec_t(uint64_t) tell;        /* fr_fastq_tell after each */
    int rc; uint64_t end_tell;
} parse_t;

#define NREC(p) ((int)(p)->r.n)

static field_t dup_field(const char *s, size_t l)
{
    field_t f; f.l = l; f.s = (char *)xmalloc(l + 1);
    if (l) memcpy(f.s, s, l);
    f.s[l] = '\0';
    return f;
}

static void parse_push(parse_t *p, const fr_fastq_rec_t *rec, uint64_t tell)
{
    rec_t *r = kv_pushp(rec_t, p->r);
    r->name = dup_field(rec->name, rec->name_l);
    r->comment = dup_field(rec->comment_l ? rec->comment : "", rec->comment_l);
    r->seq = dup_field(rec->seq_l ? rec->seq : "", rec->seq_l);
    r->qual = dup_field(rec->qual_l ? rec->qual : "", rec->qual_l);
    kv_push(uint64_t, p->tell, tell);
}

static void parse_free(parse_t *p)
{
    for (int i = 0; i < NREC(p); i++) {
        rec_t *r = &p->r.a[i];
        free(r->name.s); free(r->comment.s); free(r->seq.s); free(r->qual.s);
    }
    kv_destroy(p->r); kv_destroy(p->tell);
    memset(p, 0, sizeof(*p));
}

static int field_eq(const field_t *a, const field_t *b)
{
    return a->l == b->l && memcmp(a->s, b->s, a->l) == 0;
}

static int rec_eq(const rec_t *a, const rec_t *b)
{
    return field_eq(&a->name, &b->name) && field_eq(&a->comment, &b->comment)
        && field_eq(&a->seq, &b->seq) && field_eq(&a->qual, &b->qual);
}

/* Drain a parser into *out. */
static void drain(fr_fastq_t *fp, parse_t *out)
{
    fr_fastq_rec_t rec;
    int r;
    while ((r = fr_fastq_next(fp, &rec)) == 1) parse_push(out, &rec, fr_fastq_tell(fp));
    out->rc = r;
    out->end_tell = fr_fastq_tell(fp);
}

/* The oracle: fr_fastq over a fast_reader on a file holding the payload. */
static void parse_fd(const char *path, parse_t *out)
{
    int fd = open(path, O_RDONLY);
    assert(fd >= 0);
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fd, &err);
    assert(fr != NULL);
    fr_fastq_t *fp = fr_fastq_init(fr);
    drain(fp, out);
    fr_fastq_destroy(fp);
    fast_reader_close(fr);
}

/* ---- an in-memory source --------------------------------------------------- */

typedef struct { const char *buf; size_t len; } seg_t;

enum { CHUNK_FULL, CHUNK_ONE, CHUNK_RANDOM, N_CHUNK };
static const char *const CHUNK_NAME[N_CHUNK] = { "full", "1-byte", "random" };

typedef struct {
    const seg_t *segs; int nseg;    /* in the order they are served */
    int breaks;                     /* FR_SRC_BREAK after every segment */
    int chunk;                      /* CHUNK_* */
    int cur; size_t off; int brk_sent;
    int served;                     /* index of the last segment a byte came from, or -1 */
    int lead_break;                 /* FR_SRC_BREAK before the first byte */
    int fail_at;                    /* fail from this call on (1-based), or 0 */
    int fail_brk;                   /* fail from the first call after this many breaks, or 0 */
    int fail_val;                   /* the failing return value (-1 if 0) */
    int calls, nbrk;
} msrc_t;

static void msrc_init(msrc_t *m, const seg_t *segs, int nseg, int breaks, int chunk)
{
    memset(m, 0, sizeof(*m));
    m->segs = segs; m->nseg = nseg; m->breaks = breaks; m->chunk = chunk; m->served = -1;
}

static int msrc_read(void *ctx, void *buf, int len)
{
    msrc_t *m = (msrc_t *)ctx;
    m->calls++;
    if ((m->fail_at && m->calls >= m->fail_at) || (m->fail_brk && m->nbrk >= m->fail_brk))
        return m->fail_val ? m->fail_val : -1;
    assert(len > 0);
    if (m->lead_break) { m->lead_break = 0; m->nbrk++; return FR_SRC_BREAK; }
    for (;;) {
        if (m->cur >= m->nseg) return 0;
        const seg_t *s = &m->segs[m->cur];
        if (m->off < s->len) {
            size_t n = s->len - m->off;
            if (n > (size_t)len) n = (size_t)len;
            if (m->chunk == CHUNK_ONE) n = 1;
            else if (m->chunk == CHUNK_RANDOM) n = 1 + rnd((unsigned)n);
            memcpy(buf, s->buf + m->off, n);
            m->off += n;
            m->served = m->cur;
            return (int)n;
        }
        if (m->breaks && !m->brk_sent) { m->brk_sent = 1; m->nbrk++; return FR_SRC_BREAK; }
        m->cur++; m->off = 0; m->brk_sent = 0;
    }
}

static void parse_src(const seg_t *segs, int nseg, int breaks, int chunk, parse_t *out)
{
    msrc_t m;
    msrc_init(&m, segs, nseg, breaks, chunk);
    fr_fastq_t *fp = fr_fastq_init_src(msrc_read, &m);
    drain(fp, out);
    fr_fastq_destroy(fp);
}

/* ---- corpus -------------------------------------------------------------------- */

/* Shapes the segment checks need beyond the shared corpus: FASTA records end
 * only at the next header, so cuts between them are the interesting case. */
static const case_t EXTRA[] = {
    LIT("FASTA, last record without a newline", ">a\nACGT\n>b desc\nGG\nTT"),
    LIT("FASTA, empty records",                 ">a\n>b\nAC\n>c\n"),
    LIT("FASTA, blank lines inside and between", ">a\nAC\n\nGT\n\n>b\nTT\n\n"),
    LIT("FASTA and FASTQ mixed",                ">a\nACGT\n@b\nGG\n+\nII\n>c\nT\n@d x\nA\n+\nI\n"),
    LIT("FASTQ, multi-line, CRLF, blank lines", "@a\r\nAC\r\nGT\r\n+\r\nII\r\nII\r\n\r\n@b\nG\n+\nI\n\n"),
    LIT("empty FASTQ records",                  "@a\n\n+\n\n@b\nA\n+\nI\n@c\n+\n\n"),
    LIT("junk only",                            "; nothing here\n\n"),
    LIT("empty input",                          ""),
};

/* An input, and a file holding it (written once, read by every fd-fed parse). */
typedef struct { const char *name; char *buf; size_t len; char *path; } input_t;

static kvec_t(input_t) g_inputs;

static void add_input(const char *name, const char *buf, size_t len)
{
    input_t *in = kv_pushp(input_t, g_inputs);
    in->name = name;
    in->buf = (char *)xmalloc(len);
    if (len) memcpy(in->buf, buf, len);
    in->len = len;
    in->path = bwa_test_write_temp("fr_fastq_src", in->buf, len);
}

static void build_inputs(void)
{
    for (size_t i = 0; i < sizeof(CASES) / sizeof(CASES[0]); i++)
        add_input(CASES[i].name, CASES[i].payload, CASES[i].len);
    for (size_t i = 0; i < sizeof(EXTRA) / sizeof(EXTRA[0]); i++)
        add_input(EXTRA[i].name, EXTRA[i].payload, EXTRA[i].len);
    size_t cap = 24u << 10;
    char *fz = (char *)xmalloc(cap);
    size_t n = make_fuzz_payload(fz, cap);
    add_input("fuzz corpus", fz, n);
    free(fz);
}

static void set_bufsz(long v)
{
    char val[32];
    if (v == 0) { unsetenv("FR_FASTQ_TEST_BUFSZ"); return; }
    snprintf(val, sizeof val, "%ld", v);
    setenv("FR_FASTQ_TEST_BUFSZ", val, 1);
}

/* ---- 1 and 2: whole-input source parse, and tell ------------------------------ */

static void cmp_parse(const char *what, const parse_t *want, const parse_t *got)
{
    CHECK(NREC(want) == NREC(got), "%s: %d records, want %d", what, NREC(got), NREC(want));
    CHECK(want->rc == got->rc, "%s: status %d, want %d", what, got->rc, want->rc);
    CHECK(want->end_tell == got->end_tell, "%s: end tell %llu, want %llu", what,
          (unsigned long long)got->end_tell, (unsigned long long)want->end_tell);
    int n = NREC(want) < NREC(got) ? NREC(want) : NREC(got);
    for (int i = 0; i < n; i++) {
        CHECK(rec_eq(&want->r.a[i], &got->r.a[i]), "%s: record %d differs ('%s' vs '%s')", what, i,
              got->r.a[i].name.s, want->r.a[i].name.s);
        CHECK(want->tell.a[i] == got->tell.a[i], "%s: tell after record %d is %llu, want %llu", what, i,
              (unsigned long long)got->tell.a[i], (unsigned long long)want->tell.a[i]);
    }
}

/* Where a parse of the whole input ends: its length, less a header byte that is
 * its last byte and starts no record (fr_fastq_tell does not count it). */
static uint64_t input_end(const input_t *in, const parse_t *oracle)
{
    const uint64_t t = oracle->end_tell;
    return t + 1 == in->len && (in->buf[t] == '@' || in->buf[t] == '>') ? t : in->len;
}

static long g_cut_at_break = 0;   /* '@' records accepted at a break, not at the end of the input */

static void test_whole(const input_t *in, const parse_t *oracle)
{
    char what[256];
    for (int chunk = 0; chunk < N_CHUNK; chunk++) {
        for (int breaks = 0; breaks <= 1; breaks++) {
            seg_t seg = { in->buf, in->len };
            parse_t got = { 0 };
            parse_src(&seg, 1, breaks, chunk, &got);
            snprintf(what, sizeof what, "[1] %s, %s chunks%s", in->name, CHUNK_NAME[chunk],
                     breaks ? ", trailing break" : "");
            if (breaks && oracle->rc == -2 && got.rc == 0) {
                /* A last '@' record cut before its '+' line: rejected at the end of the
                 * input, but not at a break, which can't tell that the input ends too
                 * (fr_src_read_f). It is returned with no quality; the rest is equal. */
                CHECK(NREC(&got) == NREC(oracle) + 1 && got.r.a[NREC(&got) - 1].qual.l == 0,
                      "%s: status 0 with %d records, want -2 with %d", what, NREC(&got), NREC(oracle));
                for (int i = 0; i < NREC(oracle) && i < NREC(&got); i++)
                    CHECK(rec_eq(&oracle->r.a[i], &got.r.a[i]), "%s: record %d differs", what, i);
                g_cut_at_break++;
            } else if (breaks && oracle->rc == 0 && input_end(in, oracle) < in->len) {
                /* A break right after a header byte cut that record off. */
                CHECK(got.rc == -2 && NREC(&got) == NREC(oracle), "%s: status %d with %d records, want -2 with %d",
                      what, got.rc, NREC(&got), NREC(oracle));
            } else {
                cmp_parse(what, oracle, &got);
            }
            parse_free(&got);
        }
    }
}

/* Every record end the oracle reported is a record boundary. A large input
 * checks a sample (every 37th record and the last two) to stay fast. */
static void test_tell(const input_t *in, const parse_t *oracle)
{
    if (oracle->rc == 0)
        CHECK(oracle->end_tell == input_end(in, oracle), "[2] %s: tell at end of input %llu, want %llu", in->name,
              (unsigned long long)oracle->end_tell, (unsigned long long)input_end(in, oracle));
    uint64_t prev = 0;
    for (int i = 0; i < NREC(oracle); i++) {
        uint64_t t = oracle->tell.a[i];
        CHECK(t > prev && t <= in->len, "[2] %s: tell %llu after record %d not past %llu", in->name,
              (unsigned long long)t, i, (unsigned long long)prev);
        prev = t;
        if (t == 0 || t > in->len) continue;
        /* A FASTQ record ends with its quality line's newline; a FASTA one
         * where the next header starts. */
        CHECK(t == in->len || in->buf[t - 1] == '\n' || in->buf[t] == '>' || in->buf[t] == '@',
              "[2] %s: tell %llu after record %d is inside a line", in->name, (unsigned long long)t, i);
        if (NREC(oracle) > 64 && i % 37 != 0 && i < NREC(oracle) - 2) continue;
        seg_t seg = { in->buf, (size_t)t };
        parse_t pre = { 0 };
        parse_src(&seg, 1, 1, CHUNK_FULL, &pre);
        CHECK(pre.rc == 0 && NREC(&pre) == i + 1, "[2] %s: input cut at tell %llu (record %d) parses to %d records, status %d",
              in->name, (unsigned long long)t, i, NREC(&pre), pre.rc);
        for (int j = 0; j < NREC(&pre) && j <= i; j++)
            CHECK(rec_eq(&pre.r.a[j], &oracle->r.a[j]), "[2] %s: cut at record %d: record %d differs", in->name, i, j);
        parse_free(&pre);
    }
}

/* ---- 3 and 4: segments in a shuffled order ------------------------------------ */

static void test_segments(const input_t *in, const parse_t *oracle, int trial)
{
    /* Cutting needs offsets inside the input; test_tell reports bad ones. */
    for (int i = 0; i < NREC(oracle); i++)
        if (oracle->tell.a[i] > in->len || (i > 0 && oracle->tell.a[i] <= oracle->tell.a[i - 1])) return;
    /* Cut points: 0, a random subset of the record ends (each repeated now and
     * then, for an empty segment), and the input's end (input_end: a batch's
     * range is cut at fr_fastq_tell offsets). */
    const uint64_t end = input_end(in, oracle);
    int ncut = 0;
    uint64_t *cut = (uint64_t *)xmalloc((size_t)(2 * NREC(oracle) + 2) * sizeof(*cut));
    cut[ncut++] = 0;
    for (int i = 0; i < NREC(oracle); i++) {
        if (trial == 0 || rnd(3) == 0) {
            cut[ncut++] = oracle->tell.a[i];
            if (rnd(11) == 0) cut[ncut++] = oracle->tell.a[i];
        }
    }
    if (cut[ncut - 1] != end || ncut == 1) cut[ncut++] = end;
    int nseg = ncut - 1;

    /* Records each segment holds, in input order: those that end inside it. */
    int *first = (int *)xmalloc((size_t)nseg * sizeof(int));
    int *count = (int *)xmalloc((size_t)nseg * sizeof(int));
    for (int s = 0, i = 0; s < nseg; s++) {
        first[s] = i;
        while (i < NREC(oracle) && oracle->tell.a[i] <= cut[s + 1]) i++;
        count[s] = i - first[s];
    }

    /* A shuffled serving order, except that the segment holding the start of
     * the input comes first: it may hold junk before the first header, which
     * the parser rejects after a break (see test_cut_start). */
    int *order = (int *)xmalloc((size_t)nseg * sizeof(int));
    for (int s = 0; s < nseg; s++) order[s] = s;
    for (int s = nseg - 1; s > 1; s--) { int j = 1 + (int)rnd((unsigned)s); int t = order[s]; order[s] = order[j]; order[j] = t; }
    seg_t *segs = (seg_t *)xmalloc((size_t)nseg * sizeof(seg_t));
    for (int k = 0; k < nseg; k++) {
        int s = order[k];
        segs[k].buf = in->buf + cut[s];
        segs[k].len = (size_t)(cut[s + 1] - cut[s]);
    }

    for (int chunk = 0; chunk < N_CHUNK; chunk++) {
        msrc_t m;
        msrc_init(&m, segs, nseg, 1, chunk);
        fr_fastq_t *fp = fr_fastq_init_src(msrc_read, &m);
        fr_fastq_rec_t rec;
        int k = 0, j = 0, r, bad = 0;
        uint64_t served_before = 0;   /* bytes of the segments served before segs[k] */
        while ((r = fr_fastq_next(fp, &rec)) == 1 && !bad) {
            while (k < nseg && j >= count[order[k]]) { served_before += segs[k].len; k++; j = 0; }
            if (k >= nseg) { bad = 1; CHECK(0, "[3] %s: an extra record '%.*s'", in->name, (int)rec.name_l, rec.name); break; }
            int s = order[k], i = first[s] + j;
            parse_t one = { 0 };
            parse_push(&one, &rec, fr_fastq_tell(fp));
            if (!rec_eq(&one.r.a[0], &oracle->r.a[i])) {
                bad = 1;
                CHECK(0, "[3] %s, %s chunks: segment %d (served %d of %d) record %d is '%s', want '%s'", in->name,
                      CHUNK_NAME[chunk], s, k, nseg, j, one.r.a[0].name.s, oracle->r.a[i].name.s);
            }
            uint64_t want_tell = served_before + (oracle->tell.a[i] - cut[s]);
            if (one.tell.a[0] != want_tell) {
                bad = 1;
                CHECK(0, "[3] %s: tell %llu after segment %d record %d, want %llu", in->name,
                      (unsigned long long)one.tell.a[0], s, j, (unsigned long long)want_tell);
            }
            /* 4: the record came back before any byte of a later segment was served. */
            if (m.served > k) {
                bad = 1;
                CHECK(0, "[4] %s, %s chunks: segment %d record %d returned only after the source served segment %d",
                      in->name, CHUNK_NAME[chunk], k, j, m.served);
            }
            parse_free(&one);
            j++;
        }
        if (!bad) {
            while (k < nseg && j >= count[order[k]]) { k++; j = 0; }
            CHECK(k == nseg, "[3] %s, %s chunks, %d segments: parse stopped (status %d) in served segment %d",
                  in->name, CHUNK_NAME[chunk], nseg, r, k);
            CHECK(r == 0, "[3] %s: final status %d", in->name, r);
            CHECK(fr_fastq_tell(fp) == end, "[3] %s: end tell %llu, want %llu", in->name,
                  (unsigned long long)fr_fastq_tell(fp), (unsigned long long)end);
        }
        fr_fastq_destroy(fp);
    }
    free(cut); free(first); free(count); free(order); free(segs);
}

/* 4, spelled out: two FASTA records in two segments. The first must come back
 * after the source has served only the first segment and its break. */
static void test_fasta_break(void)
{
    static const char A[] = ">a\nACGT\n", B[] = ">b\nGG\n";
    seg_t segs[2] = { { A, sizeof A - 1 }, { B, sizeof B - 1 } };
    msrc_t m;
    msrc_init(&m, segs, 2, 1, CHUNK_FULL);
    fr_fastq_t *fp = fr_fastq_init_src(msrc_read, &m);
    fr_fastq_rec_t rec;
    CHECK(fr_fastq_next(fp, &rec) == 1 && rec.name_l == 1 && rec.name[0] == 'a' && rec.seq_l == 4,
          "[4] FASTA break: first record");
    CHECK(m.calls == 2 && m.served == 0, "[4] FASTA break: source called %d times (want 2: bytes, break), served segment %d",
          m.calls, m.served);
    CHECK(fr_fastq_tell(fp) == sizeof A - 1, "[4] FASTA break: tell %llu", (unsigned long long)fr_fastq_tell(fp));
    CHECK(fr_fastq_next(fp, &rec) == 1 && rec.name[0] == 'b' && rec.seq_l == 2, "[4] FASTA break: second record");
    CHECK(fr_fastq_next(fp, &rec) == 0, "[4] FASTA break: end of input");
    fr_fastq_destroy(fp);
}

/* ---- 5: bseq_read_fast over sources ---------------------------------------------- */

static void free_batch(bseq1_t *s, int n, read_arena_t *arena)
{
    for (int i = 0; i < n; i++) free(s[i].comment);
    free(s);
    if (arena) read_arena_destroy(arena);
}

static int bseq_eq(const bseq1_t *a, const bseq1_t *b)
{
    if (a->l_seq != b->l_seq || a->id != b->id) return 0;
    if (strcmp(a->name, b->name) != 0 || memcmp(a->seq, b->seq, (size_t)a->l_seq) != 0) return 0;
    if (!a->qual != !b->qual || (a->qual && memcmp(a->qual, b->qual, (size_t)a->l_seq) != 0)) return 0;
    if (!a->comment != !b->comment || (a->comment && strcmp(a->comment, b->comment) != 0)) return 0;
    return 1;
}

/* Cut one input at a random subset of its record ends. */
static int random_segments(const input_t *in, const parse_t *oracle, seg_t *segs)
{
    int nseg = 0; uint64_t at = 0;
    for (int i = 0; i < NREC(oracle); i++) {
        if (rnd(5) != 0) continue;
        segs[nseg].buf = in->buf + at; segs[nseg].len = (size_t)(oracle->tell.a[i] - at); nseg++;
        at = oracle->tell.a[i];
    }
    segs[nseg].buf = in->buf + at; segs[nseg].len = (size_t)(input_end(in, oracle) - at); nseg++;
    return nseg;
}

/* Mate 2 of an input: its letters with their case swapped. Every byte the
 * parser splits records on ('@', '>', '+', whitespace) is kept, so its records
 * end at the input's offsets, but their names and sequences differ from mate
 * 1's: a source path that swapped the mates would not read the same pairs. */
static int make_mate2(const input_t *in, input_t *m2)
{
    m2->name = in->name; m2->len = in->len;
    m2->buf = (char *)xmalloc(in->len);
    int differs = 0;
    for (size_t i = 0; i < in->len; i++) {
        const unsigned char c = (unsigned char)in->buf[i];
        m2->buf[i] = (char)(isupper(c) ? tolower(c) : islower(c) ? toupper(c) : c);
        differs |= m2->buf[i] != in->buf[i];
    }
    m2->path = bwa_test_write_temp("fr_fastq_src_mate2", m2->buf, m2->len);
    return differs;
}

static void test_bseq(const input_t *in, const parse_t *oracle)
{
    for (int i = 0; i < NREC(oracle); i++)
        if (oracle->tell.a[i] > in->len || (i > 0 && oracle->tell.a[i] <= oracle->tell.a[i - 1])) return;
    const int64_t chunks[] = { 1, 37, 400, 5000, INT_MAX };
    input_t mate2;
    const int mates_differ = make_mate2(in, &mate2);
    int letters = 0;   /* an input with none (a lone header line) has no other mate 2 */
    for (size_t i = 0; i < in->len; i++) letters |= isalpha((unsigned char)in->buf[i]) != 0;
    CHECK(mates_differ || !letters, "[5] %s: mate 2 equals mate 1, so a mate swap would go unseen", in->name);
    seg_t *segs1 = (seg_t *)xmalloc((size_t)(NREC(oracle) + 1) * sizeof(seg_t));
    seg_t *segs2 = (seg_t *)xmalloc((size_t)(NREC(oracle) + 1) * sizeof(seg_t));
    for (int paired = 0; paired <= 1; paired++) {
        for (size_t c = 0; c < sizeof chunks / sizeof chunks[0]; c++) {
            int fd1 = open(in->path, O_RDONLY), fd2 = paired ? open(mate2.path, O_RDONLY) : -1;
            const char *err = NULL;
            fast_reader_t *fr1 = fast_reader_dopen(fd1, &err), *fr2 = paired ? fast_reader_dopen(fd2, &err) : NULL;
            void *k1 = fast_kseq_init(fr1), *k2 = paired ? fast_kseq_init(fr2) : NULL;
            msrc_t m1, m2;
            msrc_init(&m1, segs1, random_segments(in, oracle, segs1), 1, CHUNK_RANDOM);
            msrc_init(&m2, segs2, random_segments(&mate2, oracle, segs2), 1, CHUNK_RANDOM);
            void *s1 = fast_kseq_init_src(msrc_read, &m1), *s2 = paired ? fast_kseq_init_src(msrc_read, &m2) : NULL;
            int batch = 0;
            for (;;) {
                int na = 0, nb = 0; int64_t sa = 0, sb = 0;
                read_arena_t *aa = NULL, *ab = NULL;
                bseq1_t *a = bseq_read_fast(chunks[c], &na, k1, k2, &sa, &aa, 1);
                bseq1_t *b = bseq_read_fast(chunks[c], &nb, s1, s2, &sb, &ab, 1);
                CHECK(na == nb && sa == sb, "[5] %s, %s, chunk %lld, batch %d: %d reads/%lld bases, want %d/%lld",
                      in->name, paired ? "paired" : "single", (long long)chunks[c], batch, nb, (long long)sb, na, (long long)sa);
                for (int i = 0; i < na && i < nb; i++)
                    CHECK(bseq_eq(&a[i], &b[i]), "[5] %s, chunk %lld, batch %d: read %d differs", in->name,
                          (long long)chunks[c], batch, i);
                /* Pairs interleave mate 1, mate 2: the file path's are distinct
                 * reads, so the comparison above would catch a swap. */
                if (paired && na >= 2)
                    CHECK(!bseq_eq(&a[0], &a[1]), "[5] %s, chunk %lld, batch %d: the mates of pair 0 are equal",
                          in->name, (long long)chunks[c], batch);
                free_batch(a, na, aa); free_batch(b, nb, ab);
                if (na == 0 || nb == 0) break;
                batch++;
            }
            fast_kseq_destroy(k1); fast_kseq_destroy(k2); fast_kseq_destroy(s1); fast_kseq_destroy(s2);
            fast_reader_close(fr1); if (fr2) fast_reader_close(fr2);
        }
    }
    free(segs1); free(segs2);
    unlink(mate2.path);
    free(mate2.path); free(mate2.buf);
}

/* ---- 6: source errors ------------------------------------------------------------- */

/* The values a failing source returns: -1 and any other negative value except
 * FR_SRC_BREAK. */
static const int FAIL_VALS[] = { -1, -2, INT_MIN };
#define N_FAIL_VALS ((int)(sizeof FAIL_VALS / sizeof FAIL_VALS[0]))

/* Records of the input that end at or before input offset `at`. */
static int recs_within(const parse_t *oracle, uint64_t at)
{
    int n = 0;
    while (n < NREC(oracle) && oracle->tell.a[n] <= at) n++;
    return n;
}

/* A parse that a source error ended: status -2; the records before it are the
 * input's first records (exactly want_n of them, when want_n >= 0); and a
 * further fr_fastq_next returns -2 without calling the source. */
static void check_failed(const char *what, fr_fastq_t *fp, const msrc_t *m, const parse_t *got,
                         const parse_t *oracle, int want_n)
{
    CHECK(got->rc == -2, "%s: status %d, want -2", what, got->rc);
    CHECK(NREC(got) <= NREC(oracle), "%s: %d records before the error, the input has %d", what,
          NREC(got), NREC(oracle));
    if (want_n >= 0)
        CHECK(NREC(got) == want_n, "%s: %d records before the error, want %d", what, NREC(got), want_n);
    for (int i = 0; i < NREC(got) && i < NREC(oracle); i++)
        CHECK(rec_eq(&got->r.a[i], &oracle->r.a[i]), "%s: record %d before the error differs", what, i);
    const int calls = m->calls;
    fr_fastq_rec_t rec;
    const int r = fr_fastq_next(fp, &rec);
    CHECK(r == -2 && m->calls == calls, "%s: read again after the error: status %d, %d more source calls",
          what, r, m->calls - calls);
}

static void test_errors(const input_t *in, const parse_t *oracle)
{
    char what[256];
    /* One segment in 1-byte chunks, no breaks: the parse makes len + 1 calls.
     * Fail at the start, spread over the stream (after records, and after the
     * parser has compacted and grown its buffer), and on the call that would
     * have returned 0. A record is returned only once its bytes are in, so at
     * most the records within the bytes served before the failing call. */
    const int ncalls = (int)in->len + 1;
    const int at[] = { 1, 2, 3, ncalls / 4, ncalls / 2, ncalls - 1, ncalls };
    for (size_t a = 0; a < sizeof at / sizeof at[0]; a++) {
        if (at[a] < 1) continue;
        for (int v = 0; v < N_FAIL_VALS; v++) {
            seg_t seg = { in->buf, in->len };
            msrc_t m;
            msrc_init(&m, &seg, 1, 0, CHUNK_ONE);
            m.fail_at = at[a]; m.fail_val = FAIL_VALS[v];
            fr_fastq_t *fp = fr_fastq_init_src(msrc_read, &m);
            parse_t got = { 0 };
            drain(fp, &got);
            snprintf(what, sizeof what, "[6] %s: source returns %d on call %d of %d", in->name, FAIL_VALS[v], at[a], ncalls);
            check_failed(what, fp, &m, &got, oracle, -1);
            const int within = recs_within(oracle, (uint64_t)(at[a] - 1));
            CHECK(NREC(&got) <= within, "%s: %d records, but only %d are within the %d bytes served", what,
                  NREC(&got), within, at[a] - 1);
            parse_free(&got);
            fr_fastq_destroy(fp);
        }
    }

    /* Segments cut at record ends, served in order with a break after each;
     * the source fails on the first call after the k-th break. Every record of
     * a segment is returned before the source is asked for more, so exactly the
     * records of the first k segments come back. */
    if (oracle->rc != 0) return;
    seg_t *segs = (seg_t *)xmalloc((size_t)(NREC(oracle) + 1) * sizeof(seg_t));
    uint64_t *end = (uint64_t *)xmalloc((size_t)(NREC(oracle) + 1) * sizeof(uint64_t));
    int nseg = 0; uint64_t from = 0;
    for (int i = 0; i < NREC(oracle); i++) {
        if (i != 0 && rnd(3) != 0) continue;
        segs[nseg].buf = in->buf + from; segs[nseg].len = (size_t)(oracle->tell.a[i] - from);
        end[nseg++] = from = oracle->tell.a[i];
    }
    segs[nseg].buf = in->buf + from; segs[nseg].len = in->len - (size_t)from; end[nseg++] = in->len;
    for (int k = 1; k <= nseg; k++) {
        for (int chunk = 0; chunk < N_CHUNK; chunk++) {
            if (chunk == CHUNK_ONE) continue;
            msrc_t m;
            msrc_init(&m, segs, nseg, 1, chunk);
            m.fail_brk = k; m.fail_val = FAIL_VALS[(k + chunk) % N_FAIL_VALS];
            fr_fastq_t *fp = fr_fastq_init_src(msrc_read, &m);
            parse_t got = { 0 };
            drain(fp, &got);
            snprintf(what, sizeof what, "[6] %s, %s chunks: source returns %d after break %d of %d", in->name,
                     CHUNK_NAME[chunk], m.fail_val, k, nseg);
            check_failed(what, fp, &m, &got, oracle, recs_within(oracle, end[k - 1]));
            parse_free(&got);
            fr_fastq_destroy(fp);
        }
    }
    free(segs); free(end);
}

/* A source that serves `pre` (in one call), then a break if `pre` is not
 * empty and `brk` is set, then fills the buffer but claims one byte more than
 * it was asked for. Taking that count would put the parser's end past its
 * buffer; it must be reported as an error instead, after the records of `pre`.
 * Without the break the over-count comes in the same refill as `pre`, so the
 * parser holds it until it has parsed those bytes. */
typedef struct { const char *pre; int brk; int calls; } oc_t;

static int overcount_read(void *ctx, void *buf, int len)
{
    oc_t *o = (oc_t *)ctx;
    int step = o->calls++ + (*o->pre ? 0 : 2);
    if (step == 1 && !o->brk) step = 2;
    if (step == 0) { assert((size_t)len >= strlen(o->pre)); memcpy(buf, o->pre, strlen(o->pre)); return (int)strlen(o->pre); }
    if (step == 1) return FR_SRC_BREAK;
    if (step == 2) { memset(buf, '\n', (size_t)len); return len + 1; }
    return 0;
}

static void test_overcount(const char *pre, int brk, int want_n)
{
    oc_t o = { pre, brk, 0 };
    fr_fastq_t *fp = fr_fastq_init_src(overcount_read, &o);
    fr_fastq_rec_t rec;
    int n = 0, r;
    while ((r = fr_fastq_next(fp, &rec)) == 1) n++;
    const int want_calls = *pre ? (brk ? 3 : 2) : 1;
    CHECK(r == -2 && n == want_n && o.calls == want_calls,
          "[6] over-count source after '%s'%s: status %d after %d records and %d calls, want -2 after %d and %d",
          pre, brk ? " and a break" : "", r, n, o.calls, want_n, want_calls);
    r = fr_fastq_next(fp, &rec);
    CHECK(r == -2 && o.calls == want_calls, "[6] over-count source after '%s'%s: read again gives %d after %d calls",
          pre, brk ? " and a break" : "", r, o.calls);
    fr_fastq_destroy(fp);
}

/* Run fn(arg) with stderr sent to a temporary file; return how many times
 * `needle` occurs in what it wrote. */
static int count_stderr(void (*fn)(void *), void *arg, const char *needle)
{
    fflush(stderr);
    FILE *t = tmpfile();
    assert(t != NULL);
    /* The redirections run outside assert, so they happen in every build. */
    const int saved = dup(2);
    const int redirected = saved >= 0 ? dup2(fileno(t), 2) : -1;
    if (redirected < 0) { perror("count_stderr: redirecting stderr"); exit(1); }
    fn(arg);
    fflush(stderr);
    if (dup2(saved, 2) < 0) { perror("count_stderr: restoring stderr"); exit(1); }
    close(saved);
    char text[4096];
    rewind(t);
    const size_t n = fread(text, 1, sizeof text - 1, t);
    text[n] = '\0';
    fclose(t);
    int hits = 0;
    for (const char *q = text; (q = strstr(q, needle)) != NULL; q += strlen(needle)) hits++;
    return hits;
}

/* A source that serves its parts in order, a NULL part as FR_SRC_BREAK, then
 * fills the buffer but claims one byte more than it was asked for, then 0. */
typedef struct { const char *const *parts; int nparts; int calls; int recs; int r1, r2; } ocparts_t;

static int ocparts_read(void *ctx, void *buf, int len)
{
    ocparts_t *o = (ocparts_t *)ctx;
    const int i = o->calls++;
    if (i < o->nparts) {
        if (o->parts[i] == NULL) return FR_SRC_BREAK;
        const size_t l = strlen(o->parts[i]);
        assert((size_t)len >= l);
        memcpy(buf, o->parts[i], l);
        return (int)l;
    }
    if (i == o->nparts) { memset(buf, '\n', (size_t)len); return len + 1; }
    return 0;
}

static void ocparts_run(void *arg)
{
    ocparts_t *o = (ocparts_t *)arg;
    fr_fastq_t *fp = fr_fastq_init_src(ocparts_read, o);
    fr_fastq_rec_t rec;
    int r;
    o->recs = 0;
    while ((r = fr_fastq_next(fp, &rec)) == 1) o->recs++;
    o->r1 = r;
    o->r2 = fr_fastq_next(fp, &rec);   /* sticky, and nothing reported twice */
    fr_fastq_destroy(fp);
}

/* An over-count that comes in the same refill as bytes the parse rejects
 * first (a quality line longer than its sequence; a segment that does not
 * start at a record) is still reported on stderr, once. */
static void test_overcount_reported(const char *what, const char *const *parts, int nparts, int want_recs)
{
    ocparts_t o = { parts, nparts, 0, 0, 0, 0 };
    const int hits = count_stderr(ocparts_run, &o, "more than the");
    CHECK(o.r1 == -2 && o.r2 == -2 && o.recs == want_recs && o.calls == nparts + 1,
          "[6] over-count after %s: status %d then %d after %d records and %d calls, want -2, -2 after %d and %d",
          what, o.r1, o.r2, o.recs, o.calls, want_recs, nparts + 1);
    CHECK(hits == 1, "[6] over-count after %s: reported %d times on stderr, want once", what, hits);
}

/* A one-byte source that serves a whole FASTQ record and then fails, all in
 * one refill (the buffer holds the record): the record comes back before the
 * error, and no call follows it. */
static void test_error_after_record(long bufsz)
{
    static const char REC[] = "@only\nA\n+\nI\n";
    set_bufsz(bufsz);
    for (int v = 0; v < N_FAIL_VALS; v++) {
        seg_t seg = { REC, sizeof REC - 1 };
        msrc_t m;
        msrc_init(&m, &seg, 1, 0, CHUNK_ONE);
        m.fail_at = (int)(sizeof REC - 1) + 1; m.fail_val = FAIL_VALS[v];
        fr_fastq_t *fp = fr_fastq_init_src(msrc_read, &m);
        fr_fastq_rec_t rec;
        int r = fr_fastq_next(fp, &rec);
        CHECK(r == 1 && rec.name_l == 4 && memcmp(rec.name, "only", 4) == 0 && rec.seq_l == 1 && rec.seq[0] == 'A',
              "[6] buffer %ld, one-byte source fails with %d after a whole record: first read gives %d, want the record",
              bufsz, FAIL_VALS[v], r);
        r = fr_fastq_next(fp, &rec);
        const int calls = m.calls;
        CHECK(r == -2 && calls == m.fail_at, "[6] buffer %ld, fail %d: then %d after %d calls, want -2 after %d",
              bufsz, FAIL_VALS[v], r, calls, m.fail_at);
        r = fr_fastq_next(fp, &rec);
        CHECK(r == -2 && m.calls == calls, "[6] buffer %ld, fail %d: read again gives %d, %d more calls",
              bufsz, FAIL_VALS[v], r, m.calls - calls);
        fr_fastq_destroy(fp);
    }
    set_bufsz(0);
}

/* fr_fastq_init_src(NULL, ...) aborts (with a message) rather than return a
 * parser that would read a NULL fast_reader. Run in a forked child. */
static void test_null_source(void)
{
    fflush(stderr);
    const pid_t pid = fork();
    assert(pid >= 0);
    if (pid == 0) {
        if (freopen("/dev/null", "w", stderr) == NULL) _exit(3);
        fr_fastq_init_src(NULL, NULL);
        _exit(0);
    }
    int st = 0;
    CHECK(waitpid(pid, &st, 0) == pid && WIFSIGNALED(st) && WTERMSIG(st) == SIGABRT,
          "[6] fr_fastq_init_src(NULL): child status %#x, want death by SIGABRT", st);
}

/* ---- 7: breaks off a record end --------------------------------------------------- */

/* The same records and status. (Offsets may differ: a cut just before a
 * record's final newline ends that record a byte early.) */
static int parse_same(const parse_t *a, const parse_t *b)
{
    if (NREC(a) != NREC(b) || a->rc != b->rc) return 0;
    for (int i = 0; i < NREC(a); i++)
        if (!rec_eq(&a->r.a[i], &b->r.a[i])) return 0;
    return 1;
}

/* Cut the input in two at every byte (a sample of them for a large input) and
 * serve the halves in order with a break after each. A cut at a record end is
 * one the parser accepts; a cut anywhere else must either change nothing (a cut
 * before a blank line, say) or be reported: -2, after the records before the
 * cut (the last of which may be the cut record, finished short). A silent
 * change of the records is a failure. */
static void test_cut_anywhere(const input_t *in, const parse_t *oracle)
{
    const size_t step = in->len > 512 ? 97 : 1;
    for (size_t c = 1; c < in->len; c += step) {
        for (int chunk = 0; chunk < N_CHUNK; chunk++) {
            if (chunk == CHUNK_RANDOM || (chunk == CHUNK_ONE && step != 1)) continue;
            seg_t segs[2] = { { in->buf, c }, { in->buf + c, in->len - c } };
            msrc_t m;
            msrc_init(&m, segs, 2, 1, chunk);
            fr_fastq_t *fp = fr_fastq_init_src(msrc_read, &m);
            parse_t got = { 0 };
            drain(fp, &got);
            if (got.rc == -2) {
                CHECK(NREC(&got) <= NREC(oracle), "[7] %s, cut at %zu: %d records before -2, the input has %d",
                      in->name, c, NREC(&got), NREC(oracle));
                for (int i = 0; i + 1 < NREC(&got) && i < NREC(oracle); i++)
                    CHECK(rec_eq(&got.r.a[i], &oracle->r.a[i]), "[7] %s, cut at %zu: record %d differs", in->name, c, i);
            } else {
                CHECK(parse_same(&got, oracle), "[7] %s, %s chunks, cut at %zu: status %d with %d records, which differ "
                      "from the input's %d (a silent change)", in->name, CHUNK_NAME[chunk], c, got.rc, NREC(&got),
                      NREC(oracle));
            }
            parse_free(&got);
            fr_fastq_destroy(fp);
        }
    }
}

/* One case for test_cut_start: segments served with a break after each (and
 * before the first, if lead), the names of the records wanted, and the status. */
static void cut_case(const char *what, const char *const *seg, int nseg, int lead, const char *want, int want_rc)
{
    seg_t segs[8];
    assert(nseg <= 8);
    for (int i = 0; i < nseg; i++) { segs[i].buf = seg[i]; segs[i].len = strlen(seg[i]); }
    for (int chunk = 0; chunk < N_CHUNK; chunk++) {
        msrc_t m;
        msrc_init(&m, segs, nseg, 1, chunk);
        m.lead_break = lead;
        fr_fastq_t *fp = fr_fastq_init_src(msrc_read, &m);
        fr_fastq_rec_t rec;
        char names[64] = "";
        int r;
        while ((r = fr_fastq_next(fp, &rec)) == 1 && strlen(names) + rec.name_l + 2 < sizeof names) {
            if (*names) strcat(names, ",");
            strncat(names, rec.name, rec.name_l);
        }
        CHECK(r == want_rc && strcmp(names, want) == 0, "[7] %s, %s chunks: records '%s' then status %d, want '%s' then %d",
              what, CHUNK_NAME[chunk], names, r, want, want_rc);
        if (want_rc == -2) {
            const int calls = m.calls;
            r = fr_fastq_next(fp, &rec);
            CHECK(r == -2 && m.calls == calls, "[7] %s: read again after -2 gives %d, %d more source calls", what, r,
                  m.calls - calls);
        }
        fr_fastq_destroy(fp);
    }
}

static void test_cut_start(void)
{
    /* The shapes that, without the check, came back silently changed. */
    { const char *s[] = { "@r1\nACGT\n", "+\nIIII\n@r2\nGG\n+\nII\n" };
      cut_case("FASTQ cut before its '+' line", s, 2, 0, "r1", -2); }
    { const char *s[] = { "@a\nAC", "GT\n+\nI@II\n@b\nA\n+\nI\n" };
      cut_case("FASTQ cut in its sequence, '@' in the quality", s, 2, 0, "a", -2); }
    { const char *s[] = { "@r1 com", "ment\nACGT\n+\nIIII\n" };
      cut_case("FASTQ cut in its comment", s, 2, 0, "r1", -2); }
    { const char *s[] = { ">a\nACGT\n", "TTGG\n>b\nCC\n" };
      cut_case("FASTA cut between sequence lines", s, 2, 0, "a", -2); }
    /* A break before the first byte: the first segment is checked too. */
    { const char *s[] = { "+\nII\n@b\nA\n+\nI\n" };
      cut_case("leading break, segment starts mid-record", s, 1, 1, "", -2); }
    { const char *s[] = { "\r\n\n@b\nA\n+\nI\n" };
      cut_case("leading break, segment starts with blank lines", s, 1, 1, "b", 0); }
    /* Without one, the first segment may start with junk (the input's start). */
    { const char *s[] = { "; junk\n@a\nA\n+\nI\n", "@b\nC\n+\nI\n" };
      cut_case("junk before the first header, first segment", s, 2, 0, "a,b", 0); }
    { const char *s[] = { "@b\nC\n+\nI\n", "; junk\n@a\nA\n+\nI\n" };
      cut_case("junk before the first header, after a break", s, 2, 0, "b", -2); }
    /* Empty segments, and blank lines at a segment's start, are fine. */
    { const char *s[] = { "@a\nA\n+\nI\n", "", "", "\n\r\n@b\nC\n+\nI\n", ">c\nG\n" };
      cut_case("empty segments and blank lines", s, 5, 0, "a,b,c", 0); }
}

/* ---- 8: a source that returns a byte a call ------------------------------------- */

/* A source that returns one byte a call must not have the record in hand
 * rescanned after every byte (quadratic in the record's length): the parser
 * reads on until its buffer is full, or the source ends input or a segment,
 * before it scans again. One FASTA record with a 64 KiB sequence, then a
 * break and a second record, served a byte at a time, takes a handful of
 * refills (a byte-per-refill parser would take ~64K). The records and the
 * break still come out as from the whole input. */
typedef struct { const char *s; size_t len, off; int brk_at, brk_sent; } byte_src_t;

static int byte_read(void *ctx, void *buf, int len)
{
    byte_src_t *b = (byte_src_t *)ctx;
    assert(len > 0);
    if (b->off == (size_t)b->brk_at && !b->brk_sent) { b->brk_sent = 1; return FR_SRC_BREAK; }
    if (b->off >= b->len) return 0;
    *(char *)buf = b->s[b->off++];
    return 1;
}

static void test_byte_source(void)
{
    const size_t n = (size_t)1 << 16;
    const char *tail = ">b\nCC\n";
    char *s = (char *)xmalloc(n + 16);
    memcpy(s, ">a\n", 3);
    memset(s + 3, 'A', n);
    s[3 + n] = '\n';
    const int brk = (int)(n + 4);
    memcpy(s + brk, tail, strlen(tail));
    byte_src_t b = { s, (size_t)brk + strlen(tail), 0, brk, 0 };
    fr_fastq_t *fp = fr_fastq_init_src(byte_read, &b);
    fr_fastq_rec_t rec;
    int r = fr_fastq_next(fp, &rec);
    CHECK(r == 1 && rec.seq_l == n && fr_fastq_tell(fp) == (uint64_t)brk,
          "[8] byte source: first record status %d, %zu bases, tell %llu; want 1, %zu, %d",
          r, r == 1 ? rec.seq_l : 0, (unsigned long long)fr_fastq_tell(fp), n, brk);
    r = fr_fastq_next(fp, &rec);
    CHECK(r == 1 && rec.name_l == 1 && rec.name[0] == 'b' && rec.seq_l == 2,
          "[8] byte source: second record status %d", r);
    r = fr_fastq_next(fp, &rec);
    CHECK(r == 0, "[8] byte source: end status %d, want 0", r);
    const size_t refills = fr_fastq_test_refills(fp);
    CHECK(refills <= 8, "[8] byte source: %zu refills for %zu bytes served a byte a call, want at most 8",
          refills, b.len);
    fr_fastq_destroy(fp);
    free(s);
}

static const char SMART_A[] = "@a\nAC\n+\nII\n@a\nGT\n+\nII\n@b\nAC\n+\nII\n\n";
static const char SMART_B[] = "@b\nTT\n+\nII\n@c\nAC\n+\nII\n@c\nGG\n+\nII\n";

static void test_smart_segment_end(void)
{
    const seg_t segs[2] = { { SMART_A, sizeof SMART_A - 1 }, { SMART_B, sizeof SMART_B - 1 } };
    for (int chunk = 0; chunk < N_CHUNK; chunk++) {
        msrc_t m;
        msrc_init(&m, segs, 2, 1, chunk);
        void *ks = fast_kseq_init_src(msrc_read, &m);
        int n = 0; int64_t sz = 0; read_arena_t *ar = NULL;
        /* 5 bases: full at read b, 6 bases. */
        bseq1_t *s = bseq_read_fast_ex(5, &n, ks, NULL, &sz, &ar, 0, 0, 1);
        CHECK(n == 3 && sz == 6 && strcmp(s[2].name, "b") == 0, "[9] %s chunks: first batch %d reads", CHUNK_NAME[chunk], n);
        CHECK(m.served == 0 && m.nbrk == 1, "[9] %s chunks: the next segment was asked for (served %d, %d breaks)",
              CHUNK_NAME[chunk], m.served, m.nbrk);
        free_batch(s, n, ar);
        ar = NULL;
        s = bseq_read_fast_ex(6, &n, ks, NULL, &sz, &ar, 0, 0, 1);
        CHECK(n == 3 && strcmp(s[0].name, "b") == 0 && strcmp(s[2].name, "c") == 0,
              "[9] %s chunks: second batch %d reads", CHUNK_NAME[chunk], n);
        free_batch(s, n, ar);
        fast_kseq_destroy(ks);
        /* The same text in one segment: b pairs with the b after it. */
        char *all = (char *)xmalloc(segs[0].len + segs[1].len);
        memcpy(all, SMART_A, segs[0].len);
        memcpy(all + segs[0].len, SMART_B, segs[1].len);
        const seg_t one = { all, segs[0].len + segs[1].len };
        msrc_init(&m, &one, 1, 1, chunk);
        ks = fast_kseq_init_src(msrc_read, &m);
        ar = NULL;
        s = bseq_read_fast_ex(5, &n, ks, NULL, &sz, &ar, 0, 0, 1);
        CHECK(n == 4 && strcmp(s[3].name, "b") == 0, "[9] %s chunks: one segment: %d reads", CHUNK_NAME[chunk], n);
        free_batch(s, n, ar);
        fast_kseq_destroy(ks);
        free(all);
    }
}

static void test_peek_source(void)
{
    const seg_t segs[2] = { { SMART_A, sizeof SMART_A - 1 }, { SMART_B, sizeof SMART_B - 1 } };
    for (int nseg = 1; nseg <= 2; nseg++)
        for (int breaks = 0; breaks <= 1; breaks++) {
            msrc_t m;
            msrc_init(&m, segs, nseg, breaks, CHUNK_RANDOM);
            fr_fastq_t *fp = fr_fastq_init_src(msrc_read, &m);
            const unsigned char *b = NULL;
            int at_end = -1;
            const size_t want = breaks || nseg == 1 ? segs[0].len : segs[0].len + segs[1].len;
            const int64_t n = fr_fastq_peek(fp, &b, &at_end);
            CHECK(n == (int64_t)want && memcmp(b, SMART_A, segs[0].len) == 0, "[10] peek: %lld bytes, want %zu",
                  (long long)n, want);
            CHECK(at_end == !breaks, "[10] peek with%s breaks: at_end %d", breaks ? "" : "out", at_end);
            CHECK(fr_fastq_tell(fp) == 0, "[10] peek consumed input");
            fr_fastq_rec_t rec;
            CHECK(fr_fastq_next(fp, &rec) == 1 && rec.name_l == 1 && rec.name[0] == 'a', "[10] first record after a peek");
            fr_fastq_destroy(fp);
        }
}

int main(void)
{
    build_inputs();
    const long bufszs[] = { 0, 1, 2, 3, 7, 64 };
    for (size_t bi = 0; bi < sizeof bufszs / sizeof bufszs[0]; bi++) {
        const long bufsz = bufszs[bi];
        set_bufsz(bufsz);
        int before = g_fail;
        for (int c = 0; c < (int)g_inputs.n; c++) {
            const input_t *in = &g_inputs.a[c];
            parse_t oracle = { 0 };
            parse_fd(in->path, &oracle);
            test_whole(in, &oracle);
            test_tell(in, &oracle);
            if (oracle.rc == 0)
                for (int trial = 0; trial < (NREC(&oracle) > 64 ? 3 : 12); trial++) test_segments(in, &oracle, trial);
            if (oracle.rc == 0 && NREC(&oracle) > 0 && (bufsz == 0 || bufsz == 7)) test_bseq(in, &oracle);
            if (NREC(&oracle) > 0 && (bufsz == 3 || bufsz == 64)) test_errors(in, &oracle);
            if (oracle.rc == 0 && NREC(&oracle) > 0 && (bufsz == 0 || bufsz == 3)) test_cut_anywhere(in, &oracle);
            parse_free(&oracle);
        }
        if (bufsz) fprintf(stderr, "%s: parser buffer %ld bytes\n", g_fail == before ? "ok  " : "FAIL", bufsz);
        else       fprintf(stderr, "%s: parser buffer default (1 MiB)\n", g_fail == before ? "ok  " : "FAIL");
    }
    test_fasta_break();
    test_cut_start();
    fprintf(stderr, "(the three over-count ERROR lines that follow are expected)\n");
    set_bufsz(8);
    test_overcount("", 1, 0);
    set_bufsz(0);
    test_overcount("@a\nAC\n+\nII\n>b\nGT\n", 1, 2);
    /* No break: the FASTA record b could go on, so only a is returned. */
    test_overcount("@a\nAC\n+\nII\n>b\nGT\n", 0, 1);
    {
        static const char *const QUAL_LONG[] = { "@r\nA\n+\nII\n" };
        static const char *const BAD_START[] = { "@a\nA\n+\nI\n", NULL, "junk\n" };
        test_overcount_reported("a quality line longer than its sequence", QUAL_LONG, 1, 0);
        test_overcount_reported("a segment that does not start at a record", BAD_START, 3, 1);
    }
    test_error_after_record(64);
    test_error_after_record(0);
    test_null_source();
    test_byte_source();
    test_smart_segment_end();
    test_peek_source();
    CHECK(g_cut_at_break > 0, "[1] no input ended in an '@' record cut before its '+' line");
    for (int c = 0; c < (int)g_inputs.n; c++) {
        unlink(g_inputs.a[c].path);
        free(g_inputs.a[c].path); free(g_inputs.a[c].buf);
    }
    kv_destroy(g_inputs);
    fprintf(stderr, "\n%s (%d checks)\n", g_fail ? "FR_FASTQ SOURCE TEST FAILED" : "ALL SOURCE CHECKS PASSED", g_checks);
    return g_fail ? 1 : 0;
}
