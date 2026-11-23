/* Standalone correctness self-test for fast_reader.
 *
 * Generates plain, gzip, multi-member gzip, and BGZF encodings of a known
 * payload (programmatically — no committed fixtures), reads each back through
 * fast_reader, and asserts the decoded bytes equal the original. Also checks
 * fr_detect classification and the unsupported-codec path.
 *
 * Build (standalone, no bwa-mem3 link needed):
 *   cc -I src -I/opt/homebrew/include test/fast_reader_selftest.c src/fast_reader.c \
 *      -L/opt/homebrew/lib -lz -ldeflate -pthread -o fast_reader_selftest
 */
#include "fast_reader.h"
#include "gz_test_util.h"   /* gz_member(), GZ_TRUNCATE_TAIL_DROP */
#include "framework/temp_path.h"

#include <zlib.h>
#include <libdeflate.h>

#include <assert.h>
#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* fast_reader.c is instrumented with stage_prof hooks, but they are compiled
 * out by default (no -DSTAGE_PROF): stage_prof.h then provides no-op inlines, so
 * fast_reader.c is self-contained and this standalone test needs no sp_* stubs. */

static int g_fail = 0;
#define CHECK(cond, msg) do { \
    if (!(cond)) { fprintf(stderr, "FAIL: %s\n", (msg)); g_fail = 1; } \
    else         { fprintf(stderr, "ok:   %s\n", (msg)); } \
} while (0)

/* Allocate or abort the self-test: every buffer is dereferenced immediately, so
 * an unchecked malloc would crash on OOM instead of failing controllably. */
#define XMALLOC(ptr, n) do { (ptr) = malloc((n)); assert((ptr) != NULL); } while (0)

/* Build a multi-record FASTQ-ish payload large enough to span buffer refills. */
static unsigned char *make_payload(size_t *out_n)
{
    size_t cap = 4u << 20;          /* 4 MiB */
    unsigned char *buf;
    XMALLOC(buf, cap);
    size_t n = 0;
    for (int i = 0; n + 256 < cap; i++) {
        n += (size_t)snprintf((char *)buf + n, cap - n,
            "@read%d/1 some comment %d\n"
            "ACGTACGTNNNNacgtACGT%d\n"
            "+\n"
            "IIIIIIIIIIIIIIIIIIII\n", i, i, i);
    }
    *out_n = n;
    return buf;
}

static void write_file(const char *path, const unsigned char *p, size_t n)
{
    int fd = open(path, O_WRONLY | O_CREAT | O_TRUNC, 0644);
    assert(fd >= 0);
    size_t off = 0;
    while (off < n) { ssize_t w = write(fd, p + off, n - off); assert(w > 0); off += (size_t)w; }
    close(fd);
}

/* One BGZF block (n <= 65536). Returns block length written to out. */
static size_t bgzf_block(struct libdeflate_compressor *c,
                         const unsigned char *in, size_t n, unsigned char *out)
{
    size_t bound = libdeflate_deflate_compress_bound(c, n);
    unsigned char *cbuf;
    XMALLOC(cbuf, bound);
    size_t clen = libdeflate_deflate_compress(c, in, n, cbuf, bound);
    assert(clen > 0 || n == 0);
    if (clen == 0) {                 /* empty input: emit an empty stored block */
        cbuf[0] = 0x03; cbuf[1] = 0x00; clen = 2;
    }
    size_t block_len = 12 + 6 + clen + 8;
    uint16_t bsize = (uint16_t)(block_len - 1);
    unsigned char *p = out;
    p[0]=0x1f; p[1]=0x8b; p[2]=0x08; p[3]=0x04;
    p[4]=p[5]=p[6]=p[7]=0; p[8]=0; p[9]=0xff;
    p[10]=6; p[11]=0;                          /* XLEN = 6 */
    p[12]='B'; p[13]='C'; p[14]=2; p[15]=0;
    p[16]=bsize & 0xff; p[17]=(bsize >> 8) & 0xff;
    memcpy(p + 18, cbuf, clen);
    uint32_t crc = libdeflate_crc32(0, in, n);
    uint32_t isize = (uint32_t)n;
    unsigned char *t = p + 18 + clen;
    t[0]=crc&0xff; t[1]=(crc>>8)&0xff; t[2]=(crc>>16)&0xff; t[3]=(crc>>24)&0xff;
    t[4]=isize&0xff; t[5]=(isize>>8)&0xff; t[6]=(isize>>16)&0xff; t[7]=(isize>>24)&0xff;
    free(cbuf);
    return block_len;
}

/* Read a whole file through fast_reader and compare to expected. */
static int roundtrip(const char *path, const unsigned char *expect, size_t n,
                     fr_format_t expect_fmt)
{
    int fd = open(path, O_RDONLY); assert(fd >= 0);
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fd, &err);
    if (!fr) { fprintf(stderr, "  dopen failed: %s\n", err ? err : "?"); return 0; }
    if (fast_reader_format(fr) != expect_fmt) { fprintf(stderr, "  wrong format\n"); fast_reader_close(fr); return 0; }
    /* Each fast_reader_read may write up to 65536 bytes at got + total before
     * the overrun guard runs, so the buffer must hold n plus one full chunk
     * of slack past the expected length (otherwise a final over-length read
     * heap-overflows before the guard can catch it). */
    unsigned char *got;
    XMALLOC(got, n + 65536);
    size_t total = 0; int ok = 1;
    for (;;) {
        int r = fast_reader_read(fr, got + total, 65536);
        if (r < 0) { fprintf(stderr, "  read error\n"); ok = 0; break; }
        if (r == 0) break;
        total += (size_t)r;
        if (total > n + 65536) { fprintf(stderr, "  overrun\n"); ok = 0; break; }
    }
    if (ok && (total != n || memcmp(got, expect, n) != 0)) {
        fprintf(stderr, "  mismatch: got %zu vs %zu bytes\n", total, n);
        ok = 0;
    }
    free(got);
    fast_reader_close(fr);
    return ok;
}

/* Read a whole file through fast_reader and report whether a decode error
 * (fast_reader_read < 0) was observed before clean EOF. This is the contract a
 * truncated compressed stream must honor: fast_reader.h promises "-1 on a decode
 * error", never a short read that looks like clean EOF. */
static int reports_read_error(const char *path)
{
    int fd = open(path, O_RDONLY); assert(fd >= 0);
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fd, &err);
    if (!fr) return 0;   /* header intact: failure must surface at read time (dopen already closed fd) */
    unsigned char buf[65536];
    int saw_error = 0;
    for (;;) {
        int r = fast_reader_read(fr, buf, sizeof buf);
        if (r < 0) { saw_error = 1; break; }
        if (r == 0) break;               /* clean EOF */
    }
    fast_reader_close(fr);
    return saw_error;
}

/* The scratch directory main() creates. scratch_write() writes p[0..n) to the
 * file `name` in it and leaves that file's path in `out`. */
static char g_dir[BWA_TEST_PATH_MAX];
static void scratch_write(char out[BWA_TEST_PATH_MAX], const char *name, const unsigned char *p, size_t n)
{
    if (snprintf(out, BWA_TEST_PATH_MAX, "%s/%s", g_dir, name) >= BWA_TEST_PATH_MAX) abort();
    write_file(out, p, n);
}


/* roundtrip() with `threads` BGZF decode workers. */
static int roundtrip_threads(const char *path, const unsigned char *expect, size_t n, int threads)
{
    int fd = open(path, O_RDONLY); assert(fd >= 0);
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fd, &err);
    if (!fr) return 0;
    if (fast_reader_set_threads(fr, threads) != threads) { fast_reader_close(fr); return 0; }
    unsigned char *got;
    XMALLOC(got, n + 65536);
    size_t total = 0; int ok = 1;
    for (;;) {
        int r = fast_reader_read(fr, got + total, 65536);
        if (r < 0) { ok = 0; break; }
        if (r == 0) break;
        total += (size_t)r;
        if (total > n) { ok = 0; break; }
    }
    ok = ok && total == n && memcmp(got, expect, n) == 0;
    free(got);
    fast_reader_close(fr);
    return ok;
}

/* ---- parallel BGZF decode (fast_reader_set_threads) ---------------------
 *
 * The parallel path must be indistinguishable from the serial one: the same
 * return value from every fast_reader_read call, with the same bytes, for any
 * sequence of request sizes, including the call on which an error surfaces.
 * read_trace() records that sequence; the tests compare it between the serial
 * reader and readers with 1..8 workers. */

typedef struct {
    int     *ret;      /* each call's return value */
    size_t   n, cap;
    unsigned char *bytes;   /* concatenated output */
    size_t   nbytes, bcap;
    int      overrun;  /* a call returned more than asked or than max_bytes allows */
} trace_t;

static void trace_free(trace_t *t) { free(t->ret); free(t->bytes); }

/* Request sizes cycle through `lens`; stop at EOF, at an error, after
 * max_calls, or at the first call that returns more than it asked for or
 * would take the output past max_bytes (the most the fixture can yield):
 * that call's return is recorded, its bytes are not, and t->overrun is set,
 * so a reader that repeats a block fails the comparison instead of growing
 * the trace without bound. threads < 0 opens the serial reader. */
static int read_trace(const char *path, int threads, const int *lens, int nlens,
                      size_t max_bytes, trace_t *t, int *started)
{
    memset(t, 0, sizeof *t);
    int fd = open(path, O_RDONLY); assert(fd >= 0);
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fd, &err);
    if (!fr) return 0;
    *started = threads > 0 ? fast_reader_set_threads(fr, threads) : 0;
    const int bgzf = fast_reader_format(fr) == FR_BGZF;
    int maxlen = 0;
    for (int i = 0; i < nlens; i++) if (lens[i] > maxlen) maxlen = lens[i];
    unsigned char *buf;
    XMALLOC(buf, (size_t)maxlen);
    for (size_t call = 0; call < 1000000; call++) {
        int want = lens[call % (size_t)nlens];
        int r = fast_reader_read(fr, buf, want);
        if (t->n == t->cap) {
            t->cap = t->cap ? 2 * t->cap : 64;
            t->ret = realloc(t->ret, t->cap * sizeof *t->ret); assert(t->ret);
        }
        t->ret[t->n++] = r;
        if (r > want || (r > 0 && (size_t)r > max_bytes - t->nbytes)) {
            t->overrun = 1;
            break;
        }
        if (r > 0) {
            if (t->nbytes + (size_t)r > t->bcap) {
                t->bcap = (t->nbytes + (size_t)r) * 2;
                t->bytes = realloc(t->bytes, t->bcap); assert(t->bytes);
            }
            memcpy(t->bytes + t->nbytes, buf, (size_t)r);
            t->nbytes += (size_t)r;
        }
        if (r <= 0) {
            /* One more call after the end: on BGZF input (the promise in
             * fast_reader.h) EOF stays EOF, and an error stays an error, on
             * the serial path and the parallel one. */
            int r2 = fast_reader_read(fr, buf, want);
            if (bgzf)
                CHECK((r < 0 && r2 < 0) || (r == 0 && r2 == 0),
                      threads > 0 ? "parallel: end of stream is sticky" : "serial: end of stream is sticky");
            break;
        }
    }
    free(buf);
    fast_reader_close(fr);
    return 1;
}

static int traces_equal(const trace_t *a, const trace_t *b)
{
    if (a->overrun || b->overrun) return 0;
    if (a->n != b->n || a->nbytes != b->nbytes) return 0;
    if (memcmp(a->ret, b->ret, a->n * sizeof *a->ret) != 0) return 0;
    return a->nbytes == 0 || memcmp(a->bytes, b->bytes, a->nbytes) == 0;
}

/* Compare the serial trace of `path` with 1, 2, 3, 4 and 8 workers, over
 * several request-size schedules. expect_started: whether set_threads should
 * start workers for this input (only BGZF). The serial trace is also checked
 * against the payload, an oracle independent of the parser both paths share.
 * With exact == 1 it must end in a clean EOF after exactly expect[0..expect_n).
 * Otherwise (an error leg) it must end in -1 on every schedule, and its bytes
 * must be a prefix of expect[0..expect_n), the bytes before the damaged point:
 * with exact == 0 all of them except the part of the failing request, so
 * fewer than the schedule's largest request short of expect_n (the serial
 * reader drops only the request on which the error surfaces); with
 * exact == -1 (the damaged point is not known in payload bytes) any prefix. */
static int g_last_ret;   /* the serial reader's final return value, first schedule */

static void check_parallel_same(const char *path, const char *what, int expect_started,
                                const unsigned char *expect, size_t expect_n, int exact)
{
    g_last_ret = 1;
    static const int sched_a[] = { 65536 };
    static const int sched_b[] = { 1 << 20 };
    static const int sched_c[] = { 1, 7, 4096, 65535, 65537, 100000, 3 };
    static const int sched_d[] = { 65535 };
    /* Requests smaller than a block, so the lower bound on an error leg's
     * bytes is within one request of the damaged block. */
    static const int sched_e[] = { 4096 };
    const struct { const int *l; int n; } scheds[] = {
        { sched_a, 1 }, { sched_b, 1 }, { sched_c, 7 }, { sched_d, 1 }, { sched_e, 1 },
    };
    static const int nthreads[] = { 1, 2, 3, 4, 8 };
    int all_ok = 1;
    for (size_t s = 0; s < sizeof scheds / sizeof scheds[0]; s++) {
        trace_t ref; int st0 = 0;
        if (!read_trace(path, -1, scheds[s].l, scheds[s].n, expect_n, &ref, &st0)) { all_ok = 0; continue; }
        if (ref.overrun) {
            fprintf(stderr, "  %s: serial call %zu returned %d: more than asked or past the %zu payload bytes (sched %zu)\n",
                    what, ref.n - 1, ref.ret[ref.n - 1], expect_n, s);
            all_ok = 0;
            trace_free(&ref);
            continue;
        }
        if (s == 0) g_last_ret = ref.n ? ref.ret[ref.n - 1] : 1;
        const int last = ref.n ? ref.ret[ref.n - 1] : 1;
        int maxreq = 0;
        for (int j = 0; j < scheds[s].n; j++) if (scheds[s].l[j] > maxreq) maxreq = scheds[s].l[j];
        if (exact == 1 ? (last != 0 || ref.nbytes != expect_n)
                       : (last >= 0 || ref.nbytes > expect_n
                          || (exact == 0 && ref.nbytes + (size_t)maxreq <= expect_n))) {
            if (exact == 1)
                fprintf(stderr, "  %s: serial read %zu bytes ending in %d (sched %zu), expected a clean EOF after %zu payload bytes\n",
                        what, ref.nbytes, last, s, expect_n);
            else
                fprintf(stderr, "  %s: serial read %zu bytes ending in %d (sched %zu), expected -1 after %s%zu payload bytes\n",
                        what, ref.nbytes, last, s,
                        exact == 0 ? "fewer than one request short of " : "at most ", expect_n);
            all_ok = 0;
        } else if (ref.nbytes > 0 && memcmp(ref.bytes, expect, ref.nbytes) != 0) {
            fprintf(stderr, "  %s: serial bytes differ from the payload (sched %zu)\n", what, s);
            all_ok = 0;
        }
        for (size_t k = 0; k < sizeof nthreads / sizeof nthreads[0]; k++) {
            trace_t got; int st = 0;
            if (!read_trace(path, nthreads[k], scheds[s].l, scheds[s].n, expect_n, &got, &st)) { all_ok = 0; continue; }
            if (got.overrun)
                fprintf(stderr, "  %s: %d threads: call %zu returned %d: more than asked or past the %zu payload bytes (sched %zu)\n",
                        what, nthreads[k], got.n - 1, got.ret[got.n - 1], expect_n, s);
            if ((st > 0) != (expect_started != 0)) {
                fprintf(stderr, "  %s: set_threads(%d) started %d\n", what, nthreads[k], st);
                all_ok = 0;
            }
            if (!traces_equal(&ref, &got)) {
                fprintf(stderr, "  %s: trace differs (sched %zu, %d threads): calls %zu vs %zu, bytes %zu vs %zu, last %d vs %d\n",
                        what, s, nthreads[k], ref.n, got.n, ref.nbytes, got.nbytes,
                        ref.n ? ref.ret[ref.n - 1] : 0, got.n ? got.ret[got.n - 1] : 0);
                all_ok = 0;
            }
            trace_free(&got);
        }
        trace_free(&ref);
    }
    char msg[256];
    snprintf(msg, sizeof msg, "parallel == serial: %s", what);
    CHECK(all_ok, msg);
}

/* Build a BGZF stream of `pay` cut at the given block sizes (cycled), with an
 * empty block after every `empty_every`-th block (0: none) and an EOF marker.
 * Records each block's start offset in starts[] (up to max_starts). */
static size_t build_bgzf(const unsigned char *pay, size_t n, const size_t *sizes, int nsizes,
                         int empty_every, unsigned char *out, size_t *starts, size_t max_starts,
                         size_t *nstarts)
{
    struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
    size_t off = 0, src = 0; int k = 0; size_t ns = 0;
    while (src < n) {
        size_t chunk = sizes[k % nsizes];
        if (chunk > n - src) chunk = n - src;
        if (ns < max_starts) starts[ns++] = off;
        off += bgzf_block(c, pay + src, chunk, out + off);
        src += chunk; k++;
        if (empty_every && k % empty_every == 0) {
            if (ns < max_starts) starts[ns++] = off;
            off += bgzf_block(c, NULL, 0, out + off);
        }
    }
    off += bgzf_block(c, NULL, 0, out + off);                       /* EOF marker */
    libdeflate_free_compressor(c);
    if (nstarts) *nstarts = ns;
    return off;
}

static void test_parallel(const unsigned char *pay, size_t n)
{
    size_t cap = n + (n >> 1) + (1u << 20);
    unsigned char *bgz;
    XMALLOC(bgz, cap);
    size_t starts[4096], ns = 0;
    char path[BWA_TEST_PATH_MAX];

    /* Block boundaries: full 64 KiB blocks, odd sizes, 1-byte blocks, and
     * empty blocks in the middle of the stream. */
    {
        static const size_t full[] = { 65536 };
        size_t l = build_bgzf(pay, n, full, 1, 0, bgz, starts, 4096, &ns);
        scratch_write(path, "par_full.bgzf", bgz, l);
        check_parallel_same(path, "bgzf, 64 KiB blocks", 1, pay, n, 1);
        CHECK(roundtrip_threads(path, pay, n, 4), "parallel roundtrip: bgzf 64 KiB blocks, 4 threads");
    }
    {
        static const size_t odd[] = { 60000, 1, 65535, 12345, 2, 65536, 333 };
        size_t l = build_bgzf(pay, n, odd, 7, 5, bgz, starts, 4096, &ns);
        scratch_write(path, "par_odd.bgzf", bgz, l);
        check_parallel_same(path, "bgzf, odd blocks + empty blocks", 1, pay, n, 1);
    }
    {
        /* A short stream: fewer blocks than workers or ring slots. */
        static const size_t tiny[] = { 100 };
        size_t l = build_bgzf(pay, 250, tiny, 1, 0, bgz, starts, 4096, &ns);
        scratch_write(path, "par_tiny.bgzf", bgz, l);
        check_parallel_same(path, "bgzf, 3 short blocks", 1, pay, 250, 1);
    }
    /* Empty BGZF: only the EOF marker; and only empty blocks. */
    {
        struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
        size_t l = bgzf_block(c, NULL, 0, bgz);
        scratch_write(path, "par_empty.bgzf", bgz, l);
        check_parallel_same(path, "bgzf, EOF marker only", 1, pay, 0, 1);
        l += bgzf_block(c, NULL, 0, bgz + l);
        l += bgzf_block(c, NULL, 0, bgz + l);
        scratch_write(path, "par_empties.bgzf", bgz, l);
        check_parallel_same(path, "bgzf, three empty blocks", 1, pay, 0, 1);
        libdeflate_free_compressor(c);
    }

    /* Errors at a position in the stream: each must surface on the same call,
     * after the same bytes, as on the serial path. */
    static const size_t blk[] = { 50000 };
    size_t l = build_bgzf(pay, n, blk, 1, 0, bgz, starts, 4096, &ns);
    assert(ns > 40);
    unsigned char *bad;
    XMALLOC(bad, l + 65536);
    /* The EOF marker's length, as bgzf_block writes it (an empty deflate
     * stream's size depends on the compressor), so the last block's end is
     * found exactly and its CRC and ISIZE legs damage that block, not the
     * marker. */
    size_t eof_len;
    {
        struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
        eof_len = bgzf_block(c, NULL, 0, bad);
        libdeflate_free_compressor(c);
    }
    const size_t at[] = { 0, 1, 17, 33, ns - 1 };           /* block indices to break */
    for (size_t i = 0; i < sizeof at / sizeof at[0]; i++) {
        size_t b0 = starts[at[i]];
        size_t b1 = at[i] + 1 < ns ? starts[at[i] + 1] : l - eof_len;
        const size_t before = at[i] * blk[0];   /* payload bytes ahead of block at[i] */
        char what[128];

        /* CRC mismatch: flip a CRC byte (decode succeeds, check fails). */
        memcpy(bad, bgz, l); bad[b1 - 8] ^= 0x5a;
        scratch_write(path, "par_badcrc.bgzf", bad, l);
        snprintf(what, sizeof what, "bad CRC in block %zu", at[i]);
        check_parallel_same(path, what, 1, pay, before, 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");

        /* Corrupt deflate payload. */
        memcpy(bad, bgz, l);
        for (size_t j = b0 + 18; j < b0 + 40 && j < b1 - 8; j++) bad[j] ^= 0xff;
        scratch_write(path, "par_baddeflate.bgzf", bad, l);
        snprintf(what, sizeof what, "corrupt deflate data in block %zu", at[i]);
        check_parallel_same(path, what, 1, pay, before, 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");

        /* ISIZE larger than 64 KiB. */
        memcpy(bad, bgz, l); bad[b1 - 2] = 0x01;
        scratch_write(path, "par_bigisize.bgzf", bad, l);
        snprintf(what, sizeof what, "ISIZE > 64 KiB in block %zu", at[i]);
        check_parallel_same(path, what, 1, pay, before, 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");

        if (at[i] == 0) continue;   /* header damage in block 0 changes fr_detect */

        /* Bad magic in a later block's header. */
        memcpy(bad, bgz, l); bad[b0] = 0x00;
        scratch_write(path, "par_badmagic.bgzf", bad, l);
        snprintf(what, sizeof what, "bad magic at block %zu", at[i]);
        check_parallel_same(path, what, 1, pay, before, 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");

        /* A later block without the BC subfield (a plain gzip member). */
        memcpy(bad, bgz, l); bad[b0 + 12] = 'X';
        scratch_write(path, "par_nobc.bgzf", bad, l);
        snprintf(what, sizeof what, "no BC subfield at block %zu", at[i]);
        check_parallel_same(path, what, 1, pay, before, 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");

        /* Truncated inside the block, and inside its header. */
        scratch_write(path, "par_trunc.bgzf", bgz, b0 + (b1 - b0) / 2);
        snprintf(what, sizeof what, "truncated inside block %zu", at[i]);
        check_parallel_same(path, what, 1, pay, before, 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");
        scratch_write(path, "par_trunchdr.bgzf", bgz, b0 + 10);
        snprintf(what, sizeof what, "truncated inside header of block %zu", at[i]);
        check_parallel_same(path, what, 1, pay, before, 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");

        /* Truncated at a block boundary (no EOF marker): clean EOF, as serial. */
        scratch_write(path, "par_truncblk.bgzf", bgz, b0);
        snprintf(what, sizeof what, "cut at the start of block %zu", at[i]);
        check_parallel_same(path, what, 1, pay, before, 1);
        CHECK(g_last_ret == 0, "  ... a clean EOF on the serial reader too");
    }

    /* fast_reader_set_threads after reads (fast_reader.h): after a read that
     * ended on a block boundary it starts the workers, which decode from the
     * next block on; after one that ended inside a block, or after an error,
     * it starts none and the reader goes on as before. */
    {
        scratch_write(path, "par_late.bgzf", bgz, l);
        static const int first[] = { 50000, 1000 };   /* one whole block; inside one */
        for (int f = 0; f < 2; f++) {
            int fd = open(path, O_RDONLY); assert(fd >= 0);
            const char *err = NULL;
            fast_reader_t *fr = fast_reader_dopen(fd, &err);
            assert(fr);
            unsigned char *got;
            XMALLOC(got, n + 65536);
            size_t total = 0; int ok = 1;
            int r = fast_reader_read(fr, got, first[f]);
            ok = r == first[f];
            total = r > 0 ? (size_t)r : 0;
            int st = fast_reader_set_threads(fr, 2);
            CHECK(f == 0 ? st == 2 : st == 0,
                  f == 0 ? "set_threads after a read that ended on a block boundary starts the workers"
                         : "set_threads after a read that ended inside a block starts none");
            while (ok) {
                r = fast_reader_read(fr, got + total, 65536);
                if (r < 0) { ok = 0; break; }
                if (r == 0) break;
                total += (size_t)r;
                if (total > n) { ok = 0; break; }
            }
            CHECK(ok && total == n && memcmp(got, pay, n) == 0,
                  f == 0 ? "  ... and the rest of the payload is read byte-exact"
                         : "  ... and the rest of the payload is read byte-exact (serial)");
            free(got);
            fast_reader_close(fr);
        }
        /* A damaged stream read to its error: no workers, and it stays -1. */
        memcpy(bad, bgz, l); bad[starts[2] - 8] ^= 0x5a;   /* block 1's CRC */
        scratch_write(path, "par_late_bad.bgzf", bad, l);
        int fd = open(path, O_RDONLY); assert(fd >= 0);
        const char *err = NULL;
        fast_reader_t *fr = fast_reader_dopen(fd, &err);
        assert(fr);
        unsigned char *buf;
        XMALLOC(buf, 65536);
        int r;
        while ((r = fast_reader_read(fr, buf, 65536)) > 0) {}
        CHECK(r == -1, "set_threads after an error: the damaged stream ends in -1");
        CHECK(fast_reader_set_threads(fr, 2) == 0, "set_threads after an error starts no workers");
        CHECK(fast_reader_read(fr, buf, 65536) == -1, "  ... and the next read still returns -1");
        free(buf);
        fast_reader_close(fr);
    }
    free(bad);
    free(bgz);
}

int main(void)
{
    /* --- fr_detect --- */
    unsigned char gz[18]  = {0x1f,0x8b,0x08,0x00};
    unsigned char bg[18]  = {0x1f,0x8b,0x08,0x04,0,0,0,0,0,0xff,6,0,'B','C',2,0,0x12,0};
    unsigned char bz[2]   = {0x42,0x5a};
    unsigned char zs4[4]  = {0x28,0xb5,0x2f,0xfd};
    CHECK(fr_detect((unsigned char*)"",0) == FR_PLAIN,        "fr_detect: empty -> plain");
    CHECK(fr_detect((unsigned char*)"@SEQ",4) == FR_PLAIN,    "fr_detect: text -> plain");
    CHECK(fr_detect(gz,18) == FR_GZIP,                        "fr_detect: gzip");
    CHECK(fr_detect(bg,18) == FR_BGZF,                        "fr_detect: bgzf");
    CHECK(fr_detect(bz,2) == FR_UNSUPPORTED,                  "fr_detect: bzip2 -> unsupported");
    CHECK(fr_detect(zs4,4) == FR_UNSUPPORTED,                 "fr_detect: zstd -> unsupported");
    unsigned char xz[6]   = {0xfd,0x37,0x7a,0x58,0x5a,0x00};
    CHECK(fr_detect(xz,6) == FR_UNSUPPORTED,                  "fr_detect: xz -> unsupported");
    /* FEXTRA whose first subfield is not BC is plain gzip, not BGZF. */
    unsigned char gx[18];
    memcpy(gx, bg, sizeof gx);
    gx[12] = 'X';
    CHECK(fr_detect(gx,18) == FR_GZIP,                        "fr_detect: FEXTRA without BC -> gzip");
    /* Documented boundary: the BGZF-vs-gzip distinction needs the full 18 bytes,
     * so a short buffer that starts with the gzip magic still classifies GZIP;
     * a lone 0x1f (1 byte, below the n>=2 magic check) is PLAIN. */
    unsigned char gz2[2] = {0x1f,0x8b};
    unsigned char one[1] = {0x1f};
    CHECK(fr_detect(gz2,2) == FR_GZIP,                        "fr_detect: 2-byte gzip magic -> gzip");
    CHECK(fr_detect(bg,17) == FR_GZIP,                        "fr_detect: BGZF header 1 byte short -> gzip");
    CHECK(fr_detect(one,1) == FR_PLAIN,                       "fr_detect: 1-byte 0x1f -> plain");

    if (bwa_test_mkdtemp(g_dir, sizeof g_dir, "fast_reader_selftest") != 0) return 1;

    size_t n; unsigned char *pay = make_payload(&n);
    fprintf(stderr, "payload: %zu bytes\n", n);

    /* --- plain --- */
    char plain_fq[BWA_TEST_PATH_MAX];
    scratch_write(plain_fq, "fr_plain.fq", pay, n);
    CHECK(roundtrip(plain_fq, pay, n, FR_PLAIN), "roundtrip: plain");

    /* --- single-member gzip --- */
    {
        size_t cap = n + (n >> 1) + 4096;
        unsigned char *gzb;
        XMALLOC(gzb, cap);
        size_t gl = gz_member(pay, n, gzb, cap);
        char one_gz[BWA_TEST_PATH_MAX];
        scratch_write(one_gz, "fr_one.fq.gz", gzb, gl);
        CHECK(roundtrip(one_gz, pay, n, FR_GZIP), "roundtrip: single-member gzip");

        /* Truncated single-member gzip: dropping the tail (final deflate block
         * bytes + the 8-byte CRC32/ISIZE trailer) means the member never reaches
         * Z_STREAM_END. fast_reader_read must surface -1, not a short clean read
         * that the FASTQ layer above would mistake for end-of-file. */
        assert(gl > 64);
        char trunc_gz[BWA_TEST_PATH_MAX];
        scratch_write(trunc_gz, "fr_trunc.fq.gz", gzb, gl - GZ_TRUNCATE_TAIL_DROP);
        CHECK(reports_read_error(trunc_gz),
              "truncated gzip -> fast_reader_read returns -1");
        free(gzb);
    }

    /* --- BGZF truncated INSIDE a block: fr_next_bgzf_block's `avail < block_len`
     * check must surface -1. NOTE this only covers mid-block truncation; a BGZF
     * stream truncated at a whole-block boundary (missing the trailing empty
     * EOF-marker block) is currently accepted as clean EOF, since the codec does
     * not require the marker -- a separate, known gap tracked outside this
     * change, not exercised here. --- */
    {
        struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
        size_t cap = n + (n >> 1) + 65536;
        unsigned char *bgz;
        XMALLOC(bgz, cap);
        size_t chunk = n > 60000 ? 60000 : n;
        size_t bl = bgzf_block(c, pay, chunk, bgz);
        assert(bl > 16);
        char trunc_bgzf[BWA_TEST_PATH_MAX];
        scratch_write(trunc_bgzf, "fr_trunc.bgzf.gz", bgz, bl - 8);   /* cut inside the block */
        CHECK(reports_read_error(trunc_bgzf),
              "mid-block-truncated bgzf -> fast_reader_read returns -1");
        libdeflate_free_compressor(c);
        free(bgz);
    }

    /* --- multi-member gzip (cat a.gz b.gz) --- */
    {
        size_t half = n / 2;
        size_t cap = n + (n >> 1) + 8192;
        unsigned char *a, *b;
        XMALLOC(a, cap);
        XMALLOC(b, cap);
        size_t la = gz_member(pay, half, a, cap);
        size_t lb = gz_member(pay + half, n - half, b, cap);
        unsigned char *cat;
        XMALLOC(cat, la + lb);
        memcpy(cat, a, la); memcpy(cat + la, b, lb);
        char multi_gz[BWA_TEST_PATH_MAX];
        scratch_write(multi_gz, "fr_multi.fq.gz", cat, la + lb);
        CHECK(roundtrip(multi_gz, pay, n, FR_GZIP), "roundtrip: multi-member gzip");
        free(a); free(b); free(cat);
    }

    /* --- BGZF (multiple blocks + EOF marker) --- */
    {
        struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
        size_t cap = n + (n >> 1) + 65536;
        unsigned char *bgz;
        XMALLOC(bgz, cap);
        size_t off = 0, src = 0;
        while (src < n) {
            size_t chunk = n - src; if (chunk > 60000) chunk = 60000;   /* < 64 KiB */
            off += bgzf_block(c, pay + src, chunk, bgz + off);
            src += chunk;
        }
        off += bgzf_block(c, NULL, 0, bgz + off);                       /* EOF marker */
        char bgzf_gz[BWA_TEST_PATH_MAX];
        scratch_write(bgzf_gz, "fr_bgzf.fq.gz", bgz, off);
        CHECK(roundtrip(bgzf_gz, pay, n, FR_BGZF), "roundtrip: bgzf");
        libdeflate_free_compressor(c);
        free(bgz);
    }

    /* --- unsupported codec through fast_reader_dopen: reject, set err, close
     * fd. fr_detect classification is unit-tested above; this drives the dopen
     * plumbing around it (the FR_DOPEN_FAIL path). --- */
    {
        unsigned char bz2[8] = {0x42,0x5a,0x68,0x39,0x31,0x41,0x59,0x26};   /* "BZh91AY&" */
        char bz2_path[BWA_TEST_PATH_MAX];
        scratch_write(bz2_path, "fr_unsupported.bz2", bz2, sizeof bz2);
        int ufd = open(bz2_path, O_RDONLY); assert(ufd >= 0);
        const char *uerr = NULL;
        fast_reader_t *ufr = fast_reader_dopen(ufd, &uerr);
        CHECK(ufr == NULL && uerr != NULL, "dopen: unsupported codec -> NULL + err set");
        if (ufr) fast_reader_close(ufr);   /* only if the reject regressed */
    }

    /* --- parallel BGZF decode --- */
    test_parallel(pay, n);

    /* set_threads is a no-op on plain, empty and gzip input (incl. multi-member):
     * the reader stays serial and reads the same bytes. */
    {
        check_parallel_same(plain_fq, "plain FASTQ (stays serial)", 0, pay, n, 1);
        char empty[BWA_TEST_PATH_MAX];
        scratch_write(empty, "fr_empty.fq", pay, 0);
        check_parallel_same(empty, "empty file (stays serial)", 0, pay, 0, 1);
        size_t half = n / 2;
        size_t cap = n + (n >> 1) + 8192;
        unsigned char *a, *b, *cat;
        XMALLOC(a, cap); XMALLOC(b, cap);
        size_t la = gz_member(pay, half, a, cap);
        size_t lb = gz_member(pay + half, n - half, b, cap);
        XMALLOC(cat, la + lb);
        memcpy(cat, a, la); memcpy(cat + la, b, lb);
        char mg[BWA_TEST_PATH_MAX];
        scratch_write(mg, "fr_multi2.fq.gz", cat, la + lb);
        check_parallel_same(mg, "multi-member gzip (stays serial)", 0, pay, n, 1);
        scratch_write(mg, "fr_multi2_trunc.fq.gz", cat, la + lb - GZ_TRUNCATE_TAIL_DROP);
        /* Where a cut inside a deflate stream lands in the payload is not
         * known here: any prefix, ending in -1. */
        check_parallel_same(mg, "truncated multi-member gzip (stays serial)", 0, pay, n, -1);
        free(a); free(b); free(cat);
    }

    free(pay);
    if (bwa_test_remove_flat_dir(g_dir) != 0) fprintf(stderr, "warning: could not remove %s\n", g_dir);
    fprintf(stderr, g_fail ? "\nSELFTEST FAILED\n" : "\nSELFTEST PASSED\n");
    return g_fail;
}
