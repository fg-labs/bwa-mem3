/* Standalone correctness self-test for fast_reader.
 *
 * Generates plain, gzip, multi-member gzip, and BGZF encodings of a known
 * payload (programmatically — no committed fixtures), reads each back through
 * fast_reader, and asserts the decoded bytes equal the original. Also checks
 * fr_detect classification and the unsupported-codec path.
 *
 * Build (standalone, no bwa-mem3 link needed):
 *   make fast_reader_selftest   (supplies the zlib-ng include and link flags)
 */
#include "fast_reader.h"
#include "gz_test_util.h"   /* gz_member(), GZ_TRUNCATE_TAIL_DROP */
#include "framework/temp_path.h"

#include <zlib.h>
#include <libdeflate.h>

#include <assert.h>
#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <signal.h>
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


/* bgzf_block() with `pad` bytes of another extra subfield ("XP") ahead of BC,
 * so the header runs well past the usual 18 bytes. */
static size_t bgzf_block_padded(struct libdeflate_compressor *c, const unsigned char *in,
                                size_t n, unsigned pad, unsigned char *out)
{
    unsigned char *tmp;
    XMALLOC(tmp, 65536 + 64);
    size_t bl = bgzf_block(c, in, n, tmp);          /* 12 + 6 (BC) + cdata + 8 */
    unsigned xlen = 4 + pad + 6;
    memcpy(out, tmp, 10);
    out[10] = xlen & 0xff; out[11] = (xlen >> 8) & 0xff;
    out[12] = 'X'; out[13] = 'P'; out[14] = pad & 0xff; out[15] = (pad >> 8) & 0xff;
    memset(out + 16, 0xab, pad);
    memcpy(out + 16 + pad, tmp + 12, 6);            /* BC subfield */
    size_t rest = bl - 18;                          /* cdata + trailer */
    memcpy(out + 16 + pad + 6, tmp + 18, rest);
    size_t total = 12 + xlen + rest;
    unsigned bsize = (unsigned)(total - 1);
    assert(bsize <= 0xffff);
    out[16 + pad + 4] = bsize & 0xff; out[16 + pad + 5] = (bsize >> 8) & 0xff;
    free(tmp);
    return total;
}

/* bgzf_block() with FNAME set and the name "G.fq" between the extra field
 * and the deflate data, BSIZE covering it: a valid gzip member with a BC
 * subfield, whose deflate data does not start right after the extra field. */
static size_t bgzf_block_fname(struct libdeflate_compressor *c, const unsigned char *in,
                               size_t n, unsigned char *out)
{
    static const char name[] = "G.fq";              /* 5 bytes with the NUL */
    unsigned char *tmp;
    XMALLOC(tmp, 65536 + 64);
    size_t bl = bgzf_block(c, in, n, tmp);
    memcpy(out, tmp, 18);
    out[3] = 0x04 | 0x08;                           /* FEXTRA | FNAME */
    memcpy(out + 18, name, sizeof name);
    memcpy(out + 18 + sizeof name, tmp + 18, bl - 18);
    size_t total = bl + sizeof name;
    unsigned bsize = (unsigned)(total - 1);
    assert(bsize <= 0xffff);
    out[16] = bsize & 0xff; out[17] = (bsize >> 8) & 0xff;
    free(tmp);
    return total;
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
     * the overrun guard runs, so the buffer holds n plus one full chunk of
     * slack, and the guard stops the loop as soon as total passes n, before a
     * request that could write past that slack. */
    unsigned char *got;
    XMALLOC(got, n + 65536);
    size_t total = 0; int ok = 1;
    for (;;) {
        int r = fast_reader_read(fr, got + total, 65536);
        if (r < 0) { fprintf(stderr, "  read error\n"); ok = 0; break; }
        if (r == 0) break;
        total += (size_t)r;
        if (total > n) { fprintf(stderr, "  overrun\n"); ok = 0; break; }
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
 * With exact == 1 it must end in a clean EOF after exactly expect[0..expect_n),
 * each request returning in full or all that is left.
 * Otherwise (an error leg) it must end in -1 on every schedule, and its bytes
 * must be a prefix of expect[0..expect_n), the bytes before the damaged point:
 * with exact == 0 every request that fits in those bytes returns in full and
 * the first request that crosses the damaged point returns -1 (the serial
 * reader drops only the request on which the error surfaces); with
 * exact == -1 (the damaged point is not known in payload bytes) any prefix. */
static int g_last_ret;   /* the serial reader's final return value, first schedule */
static size_t g_small_nbytes; /* the serial reader's bytes on 4096-byte requests */

static void check_parallel_same(const char *path, const char *what, int expect_started,
                                const unsigned char *expect, size_t expect_n, int exact)
{
    g_last_ret = 1;
    g_small_nbytes = 0;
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
        if (scheds[s].l == sched_e) g_small_nbytes = ref.nbytes;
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
        } else if (exact == 1) {
            /* A clean stream: walk the schedule on its own. Every request
             * returns in full, or all that is left, until a request with
             * nothing left returns 0. A reader that stops short inside the
             * stream (at an empty block, say) fails here even when its total
             * bytes and its trace on every thread count agree. */
            size_t pos = 0, call = 0;
            int sched_ok = 1;
            for (;; call++) {
                const int want = scheds[s].l[call % (size_t)scheds[s].n];
                const size_t left = expect_n - pos;
                const int expect_r = left < (size_t)want ? (int)left : want;
                if (call >= ref.n || ref.ret[call] != expect_r) {
                    fprintf(stderr, "  %s: serial call %zu returned %d, expected %d (sched %zu)\n",
                            what, call, call < ref.n ? ref.ret[call] : 0, expect_r, s);
                    sched_ok = 0;
                    break;
                }
                if (expect_r == 0) break;
                pos += (size_t)expect_r;
            }
            if (sched_ok && call + 1 != ref.n) {
                fprintf(stderr, "  %s: serial made %zu calls, expected %zu (sched %zu)\n",
                        what, ref.n, call + 1, s);
                sched_ok = 0;
            }
            if (!sched_ok) all_ok = 0;
        } else if (exact == 0) {
            /* The good prefix is known: walk the schedule on its own. Every
             * request that fits in the prefix returns in full, and the first
             * one that crosses the damaged point returns -1. */
            size_t pos = 0, call = 0;
            int sched_ok = 1;
            for (;; call++) {
                const int want = scheds[s].l[call % (size_t)scheds[s].n];
                const int expect_r = pos + (size_t)want <= expect_n ? want : -1;
                if (call >= ref.n || ref.ret[call] != expect_r) {
                    fprintf(stderr, "  %s: serial call %zu returned %d, expected %d (sched %zu)\n",
                            what, call, call < ref.n ? ref.ret[call] : 0, expect_r, s);
                    sched_ok = 0;
                    break;
                }
                if (expect_r < 0) break;
                pos += (size_t)want;
            }
            if (sched_ok && call + 1 != ref.n) {
                fprintf(stderr, "  %s: serial made %zu calls, expected %zu (sched %zu)\n",
                        what, ref.n, call + 1, s);
                sched_ok = 0;
            }
            if (!sched_ok) all_ok = 0;
        }
        for (size_t k = 0; k < sizeof nthreads / sizeof nthreads[0]; k++) {
            trace_t got; int st = 0;
            if (!read_trace(path, nthreads[k], scheds[s].l, scheds[s].n, expect_n, &got, &st)) { all_ok = 0; continue; }
            if (got.overrun)
                fprintf(stderr, "  %s: %d threads: call %zu returned %d: more than asked or past the %zu payload bytes (sched %zu)\n",
                        what, nthreads[k], got.n - 1, got.ret[got.n - 1], expect_n, s);
            /* Every worker asked for, or none: a capped or failed start must
             * not pass as the 8-worker trace. */
            if (st != (expect_started ? nthreads[k] : 0)) {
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
        /* The workers inflate blocks. Every check above also passes when the
         * reading thread inflates each block itself (fr_pool_take does when no
         * worker has picked the head up), so make the reader leave each head
         * to a worker (a selftest-only switch) and count the workers' blocks.
         * The bytes are checked against the payload. */
        int fd = open(path, O_RDONLY); assert(fd >= 0);
        const char *err = NULL;
        fast_reader_t *fr = fast_reader_dopen(fd, &err);
        assert(fr != NULL);
        const int started = fast_reader_set_threads(fr, 2);
        CHECK(started == 2, "worker-first: two decode workers start");
        size_t got = 0, worker_blocks = 0;
        int ok = started == 2;
        if (ok) {
            fast_reader_test_worker_first(fr, 1);
            unsigned char *buf;
            XMALLOC(buf, (size_t)65536);
            for (;;) {
                const int r = fast_reader_read(fr, buf, 65536);
                if (r < 0 || (r > 0 && (got + (size_t)r > n || memcmp(buf, pay + got, (size_t)r) != 0))) { ok = 0; break; }
                if (r == 0) break;
                got += (size_t)r;
            }
            worker_blocks = fast_reader_test_worker_blocks(fr);
            free(buf);
        }
        fast_reader_close(fr);
        CHECK(ok && got == n, "worker-first: the payload, read in full");
        CHECK(worker_blocks >= 1, "worker-first: a decode worker inflated a block");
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
    {
        /* Headers longer than 18 bytes (a 20000-byte subfield ahead of BC) on
         * every block after the first, so headers and blocks straddle the
         * 256 KiB input buffer's refills at many offsets. */
        struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
        size_t off = 0, src = 0; int k = 0;
        size_t cstart[4096], pstart[4096], nb = 0;   /* each block's offsets */
        while (src < n) {
            size_t chunk = n - src; if (chunk > 30000) chunk = 30000;
            assert(nb < 4096);
            cstart[nb] = off; pstart[nb++] = src;
            if (k++ == 0) off += bgzf_block(c, pay + src, chunk, bgz + off);
            else          off += bgzf_block_padded(c, pay + src, chunk, 20000 + (unsigned)(k % 7) * 1111, bgz + off);
            src += chunk;
        }
        off += bgzf_block(c, NULL, 0, bgz + off);
        libdeflate_free_compressor(c);
        scratch_write(path, "par_padded.bgzf", bgz, off);
        check_parallel_same(path, "bgzf, 20 KiB extra fields", 1, pay, n, 1);
        CHECK(roundtrip(path, pay, n, FR_BGZF), "roundtrip: bgzf with 20 KiB extra fields (serial)");
        CHECK(roundtrip_threads(path, pay, n, 3), "parallel roundtrip: bgzf with 20 KiB extra fields, 3 threads");
        /* Cut inside a long header: an error, as on the serial reader, after
         * the payload of every block that ends before the cut. */
        size_t cut_blk = 0;
        while (cut_blk + 1 < nb && cstart[cut_blk + 1] <= off / 2) cut_blk++;
        scratch_write(path, "par_padded_trunc.bgzf", bgz, off / 2);
        check_parallel_same(path, "bgzf, cut inside a 20 KiB extra field or block", 1, pay, pstart[cut_blk], 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");
    }
    {
        /* Another subfield ahead of BC in the first block too: still BGZF
         * (the format allows it), so the workers start. The open reads 18
         * bytes only; the first read finds BC. */
        struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
        size_t off = 0, src = 0; unsigned k = 0;
        while (src < n) {
            size_t chunk = n - src; if (chunk > 30000) chunk = 30000;
            off += bgzf_block_padded(c, pay + src, chunk, 4 + (k++ % 3) * 9000, bgz + off);
            src += chunk;
        }
        off += bgzf_block(c, NULL, 0, bgz + off);
        libdeflate_free_compressor(c);
        scratch_write(path, "par_padded_first.bgzf", bgz, off);
        check_parallel_same(path, "bgzf, a subfield ahead of BC in every block", 1, pay, n, 1);
        CHECK(roundtrip(path, pay, n, FR_BGZF), "roundtrip: bgzf with a subfield ahead of BC in the first block");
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
        /* Data blocks with long runs of empty members between them: a pool
         * fill stops skipping empties once a block is queued, and picks the
         * run up again on the next fill. */
        l = 0;
        for (size_t src = 0, k = 0; src < n; k++) {
            size_t chunk = n - src; if (chunk > 20000) chunk = 20000;
            l += bgzf_block(c, pay + src, chunk, bgz + l);
            src += chunk;
            for (int e = 0; e < (k % 2 ? 300 : 7); e++) l += bgzf_block(c, NULL, 0, bgz + l);
        }
        scratch_write(path, "par_empty_runs.bgzf", bgz, l);
        check_parallel_same(path, "bgzf, runs of up to 300 empty blocks between data blocks", 1, pay, n, 1);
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

        /* ISIZE 0 on a block whose payload is not empty: an EOF marker or an
         * empty block must inflate to nothing, so this is an error, not a block
         * to skip. */
        memcpy(bad, bgz, l); memset(bad + b1 - 4, 0, 4);
        scratch_write(path, "par_zeroisize.bgzf", bad, l);
        snprintf(what, sizeof what, "ISIZE 0 on a non-empty block %zu", at[i]);
        check_parallel_same(path, what, 1, pay, before, 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");

        if (at[i] == 0) continue;   /* header damage in block 0 changes fr_detect */

        /* Bad magic in a later block's header. */
        memcpy(bad, bgz, l); bad[b0] = 0x00;
        scratch_write(path, "par_badmagic.bgzf", bad, l);
        snprintf(what, sizeof what, "bad magic at block %zu", at[i]);
        check_parallel_same(path, what, 1, pay, before, 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");

        /* A later block without the BC subfield is a plain gzip member, not
         * damage: the gzip decoder reads it and the blocks after it, and the
         * whole payload comes out. */
        memcpy(bad, bgz, l); bad[b0 + 12] = 'X';
        scratch_write(path, "par_nobc.bgzf", bad, l);
        snprintf(what, sizeof what, "no BC subfield at block %zu (a gzip member)", at[i]);
        check_parallel_same(path, what, 1, pay, n, 1);
        CHECK(g_last_ret == 0, "  ... and the serial reader reads to a clean EOF");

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

/* ---- parallel BGZF decode on a pipe ---------------------------------------
 *
 * The writer sends whole blocks and part of the next, then waits until the
 * reader has returned the first block before it writes the rest. The serial
 * reader returns that block from its buffer; the parallel one must too, and not
 * wait in a read for input the caller does not yet need. */
typedef struct {
    int fd;
    const unsigned char *p;
    size_t n1, n;
    pthread_mutex_t mu;
    pthread_cond_t  cv;
    int go;
} pipe_writer_t;

static void pipe_write_all(int fd, const unsigned char *p, size_t n)
{
    while (n > 0) {
        ssize_t w = write(fd, p, n);
        if (w < 0) { assert(errno == EINTR); continue; }
        p += w; n -= (size_t)w;
    }
}

static void *pipe_writer(void *arg)
{
    pipe_writer_t *w = (pipe_writer_t *)arg;
    pipe_write_all(w->fd, w->p, w->n1);
    pthread_mutex_lock(&w->mu);
    while (!w->go) pthread_cond_wait(&w->cv, &w->mu);
    pthread_mutex_unlock(&w->mu);
    pipe_write_all(w->fd, w->p + w->n1, w->n - w->n1);
    close(w->fd);
    return NULL;
}

static void pipe_stall_alarm(int sig)
{
    (void)sig;
    static const char m[] = "FAIL: parallel BGZF pipe reader or shutdown stalled\n";
    ssize_t r = write(2, m, sizeof m - 1);
    (void)r;
    _exit(1);
}

static void test_parallel_pipe(int many_subfields)
{
    /* Incompressible blocks leave a complete header but an incomplete payload
     * after the first 256 KiB refill. The padded variant has 5001 short extra
     * subfields ahead of BC, so rescanning it is substantial redundant work. */
    enum { NBLK = 24, BLK = 27000, INCAP = 1 << 18, PAD = 20000 };
    unsigned char *pay, *bgz;
    XMALLOC(pay, (size_t)NBLK * BLK);
    XMALLOC(bgz, (size_t)NBLK * 65600 + 64);
    uint32_t x = 12345u;
    for (size_t i = 0; i < (size_t)NBLK * BLK; i++) { x = x * 1664525u + 1013904223u; pay[i] = (unsigned char)(x >> 24); }
    struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
    size_t starts[NBLK + 1], off = 0;
    for (int b = 0; b < NBLK; b++) {
        starts[b] = off;
        if (many_subfields) {
            off += bgzf_block_padded(c, pay + (size_t)b * BLK, BLK, PAD, bgz + off);
            for (size_t j = 12; j < 16 + PAD; j += 4) {
                unsigned char *h = bgz + starts[b] + j;
                h[0] = 'X'; h[1] = 'P'; h[2] = h[3] = 0;
            }
        } else {
            off += bgzf_block(c, pay + (size_t)b * BLK, BLK, bgz + off);
        }
    }
    starts[NBLK] = off;
    off += bgzf_block(c, NULL, 0, bgz + off);
    libdeflate_free_compressor(c);
    size_t queued = 0;
    while (queued < NBLK && starts[queued + 1] <= INCAP) ++queued;
    assert(queued > 1 && queued + 2 < NBLK);
    assert(starts[queued] + (many_subfields ? 22 + PAD : 18) < INCAP);
    assert(INCAP < starts[queued + 1]);

    int fds[2];
    int pr = pipe(fds);
    assert(pr == 0);
    pipe_writer_t w;
    w.fd = fds[1]; w.p = bgz; w.n1 = INCAP + 100; w.n = off; w.go = 0;
    const int mu_ok = pthread_mutex_init(&w.mu, NULL) == 0;
    const int cv_ok = mu_ok && pthread_cond_init(&w.cv, NULL) == 0;
    if (!cv_ok) {
        if (mu_ok) pthread_mutex_destroy(&w.mu);
        close(fds[0]); close(fds[1]);
        free(bgz); free(pay);
        CHECK(0, "pipe: set up the writer's mutex and condition variable");
        return;
    }
    pthread_t tid;
    pr = pthread_create(&tid, NULL, pipe_writer, &w);
    assert(pr == 0);

    void (*old)(int) = signal(SIGALRM, pipe_stall_alarm);
    alarm(30);
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fds[0], &err);
    assert(fr);
    CHECK(fast_reader_set_threads(fr, 2) == 2, "pipe: set_threads starts the workers");
    unsigned char *got;
    XMALLOC(got, (size_t)NBLK * BLK + 65536);
    int r = fast_reader_read(fr, got, BLK);
    CHECK(r == BLK, "pipe: the first block is returned before the writer sends the rest");
    size_t total = r > 0 ? (size_t)r : 0;
    const size_t scans = fast_reader_test_bgzf_scans(fr);
    for (size_t i = 1; i < queued; ++i) {
        r = fast_reader_read(fr, got + total, BLK);
        CHECK(r == BLK, "pipe: every buffered block is delivered before the next refill");
        if (r > 0) total += (size_t)r;
        CHECK(fast_reader_test_bgzf_scans(fr) == scans,
              "pipe: an unchanged incomplete header/payload is not rescanned");
    }
    pthread_mutex_lock(&w.mu);
    w.go = 1;
    pthread_cond_signal(&w.cv);
    pthread_mutex_unlock(&w.mu);
    r = fast_reader_read(fr, got + total, BLK);
    CHECK(r == BLK, "pipe: a refill invalidates the blocked-buffer cache");
    if (r > 0) total += (size_t)r;
    const size_t refilled_scans = fast_reader_test_bgzf_scans(fr);
    CHECK(refilled_scans > scans, "pipe: new input is parsed after the queue drains");
    r = fast_reader_read(fr, got + total, BLK);
    CHECK(r == BLK, "pipe: lookahead resumes after the refill");
    if (r > 0) total += (size_t)r;
    CHECK(fast_reader_test_bgzf_scans(fr) == refilled_scans,
          "pipe: newly buffered blocks are queued before the next take");
    while ((r = fast_reader_read(fr, got + total, 65536)) > 0) {
        total += (size_t)r;
        if (total > (size_t)NBLK * BLK) break;
    }
    CHECK(r == 0 && total == (size_t)NBLK * BLK && memcmp(got, pay, total) == 0,
          "pipe: the rest of the payload is read byte-exact");
    fast_reader_close(fr);
    pthread_join(tid, NULL);
    alarm(0);
    signal(SIGALRM, old);
    pthread_mutex_destroy(&w.mu);
    pthread_cond_destroy(&w.cv);
    free(got); free(bgz); free(pay);
}

/* ---- BGZF and plain gzip members in one stream ----------------------------
 *
 * BGZF is multi-member gzip, so `cat a.bgzf.gz b.fastq.gz` is a valid gzip
 * stream, and the reader must give the bytes a gzip decoder gives: blocks up
 * to the first member that is not a BGZF block, the gzip decoder from there. */

/* gz_member() with a `pad`-byte extra subfield ("XP", not BC) in its header. */
static size_t gz_member_extra(const unsigned char *in, size_t n, unsigned pad,
                              unsigned char *out, size_t cap)
{
    unsigned char *tmp;
    XMALLOC(tmp, cap);
    size_t l = gz_member(in, n, tmp, cap);
    assert(l > 10 && tmp[3] == 0 && l + 6 + pad <= cap && 4 + pad <= 0xffff);
    memcpy(out, tmp, 10);
    out[3] = 0x04;                                   /* FEXTRA */
    out[10] = (4 + pad) & 0xff; out[11] = ((4 + pad) >> 8) & 0xff;
    out[12] = 'X'; out[13] = 'P'; out[14] = pad & 0xff; out[15] = (pad >> 8) & 0xff;
    memset(out + 16, 0xab, pad);
    memcpy(out + 16 + pad, tmp + 10, l - 10);
    free(tmp);
    return l + 6 + pad;
}

/* Read `path` with zlib's gzread, which the legacy reader (mem --legacy-reader)
 * sits on, in 64 KiB calls until one returns 0 or -1 or more than n bytes are
 * in. Returns the bytes (the caller frees them), their count in *total and the
 * last gzread return in *last; NULL if gzopen fails. */
static unsigned char *gzread_all(const char *path, size_t n, size_t *total, int *last)
{
    gzFile g = gzopen(path, "rb");
    if (!g) return NULL;
    unsigned char *got;
    XMALLOC(got, n + 65536);
    *total = 0;
    while ((*last = gzread(g, got + *total, 65536)) > 0) {
        *total += (size_t)*last;
        if (*total > n) break;
    }
    gzclose(g);
    return got;
}

/* Whether gzread reads exactly expect[0..n) from `path`, then a clean EOF. */
static int gzread_matches(const char *path, const unsigned char *expect, size_t n)
{
    size_t total; int r;
    unsigned char *got = gzread_all(path, n, &total, &r);
    if (!got) return 0;
    int ok = r == 0 && total == n && memcmp(got, expect, n) == 0;
    free(got);
    return ok;
}

/* Whether gzread rejects `path`: its last call returns -1, after at most n
 * bytes, all of them expect[0..n). A clean EOF, a short read that ends in 0,
 * or other bytes do not count, so this is not !gzread_matches(). */
static int gzread_rejects(const char *path, const unsigned char *expect, size_t n)
{
    size_t total; int r;
    unsigned char *got = gzread_all(path, n, &total, &r);
    if (!got) return 0;
    int ok = r < 0 && total <= n && memcmp(got, expect, total) == 0;
    free(got);
    return ok;
}

/* Open `path` with fast_reader_dopen; asserts that it opens. */
static fast_reader_t *open_reader(const char *path)
{
    int fd = open(path, O_RDONLY); assert(fd >= 0);
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fd, &err);
    assert(fr);
    return fr;
}

/* The format a reader of `path` reports at open, and after one 1-byte read
 * (FR_UNSUPPORTED if that read fails, so a regression fails a CHECK). */
static void formats_of(const char *path, fr_format_t *at_open, fr_format_t *after_read)
{
    fast_reader_t *fr = open_reader(path);
    *at_open = fast_reader_format(fr);
    unsigned char c;
    int r = fast_reader_read(fr, &c, 1);
    *after_read = r == 1 ? fast_reader_format(fr) : FR_UNSUPPORTED;
    fast_reader_close(fr);
}

/* The format a reader of `path` reports after reading it to its end, with
 * `threads` workers (0: serial). FR_UNSUPPORTED if the read fails. */
static fr_format_t format_at_eof(const char *path, int threads)
{
    fast_reader_t *fr = open_reader(path);
    if (threads > 0 && fast_reader_set_threads(fr, threads) != threads) {
        fast_reader_close(fr);
        return FR_UNSUPPORTED;
    }
    unsigned char *buf;
    XMALLOC(buf, 65536);
    int r;
    while ((r = fast_reader_read(fr, buf, 65536)) > 0) {}
    const fr_format_t f = r == 0 ? fast_reader_format(fr) : FR_UNSUPPORTED;
    free(buf);
    fast_reader_close(fr);
    return f;
}

/* A BGZF block of pay[0..q), then a member of pay[q..2q) whose extra field is
 * damaged, then (tail) two more BGZF blocks of pay[2q..4q) and an EOF marker.
 * The damaged member is bgzf_block_padded() with a 4-byte XP subfield, XLEN
 * 14, its BSIZE still right:
 *   damage 0: XP declares 11 bytes, past XLEN (before BC);
 *   damage 1: BC declares 3 bytes, past XLEN (BC itself);
 *   damage 2: BC first, then XP declaring 5 bytes, past XLEN;
 *   damage 3, 4: BC first, then XP declaring 3 or 2 bytes, leaving 1 or 2
 *   bytes, a partial subfield header.
 * Returns the stream's length; *first_len and *second_len, unless NULL, get
 * the lengths of the valid block and of the damaged member. */
static size_t malformed_extra_stream(struct libdeflate_compressor *c, const unsigned char *pay,
                                     size_t q, int damage, int tail, unsigned char *out,
                                     size_t *first_len, size_t *second_len)
{
    const size_t first = bgzf_block(c, pay, q, out);
    const size_t second = bgzf_block_padded(c, pay + q, q, 4, out + first);
    if (first_len) *first_len = first;
    if (second_len) *second_len = second;
    unsigned char *h = out + first;
    if (damage < 2) {
        h[damage == 0 ? 14 : 22] = damage == 0 ? 11 : 3;
    } else {
        unsigned char xp[8];
        memcpy(xp, h + 12, sizeof xp);
        memmove(h + 12, h + 20, 6);
        memcpy(h + 18, xp, sizeof xp);
        h[20] = damage == 2 ? 5 : (unsigned char)(6 - damage);
    }
    size_t len = first + second;
    if (tail) {
        len += bgzf_block(c, pay + 2 * q, q, out + len);
        len += bgzf_block(c, pay + 3 * q, q, out + len);
        len += bgzf_block(c, NULL, 0, out + len);
    }
    return len;
}

static void test_mixed(const unsigned char *pay, size_t n)
{
    const size_t cap = 2 * n + (1u << 20);
    unsigned char *buf;
    XMALLOC(buf, cap);
    char path[BWA_TEST_PATH_MAX];
    struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
    const size_t a = n / 3, b = 2 * (n / 3);        /* payload split points */

    /* layout 0: BC-first blocks; 1: another subfield ahead of BC in every
     * block, the first included. Then one plain gzip member, then (tail 1)
     * BC-first blocks again, which the gzip decoder reads as members. */
    for (int layout = 0; layout < 2; layout++) {
        for (int tail = 0; tail < 2; tail++) {
            size_t off = 0, src = 0; unsigned k = 0;
            while (src < a) {
                size_t chunk = a - src; if (chunk > 30000) chunk = 30000;
                off += layout ? bgzf_block_padded(c, pay + src, chunk, 4 + (k++ % 3) * 9000, buf + off)
                              : bgzf_block(c, pay + src, chunk, buf + off);
                src += chunk;
            }
            const size_t gz_at = off;
            const size_t gz_end = tail ? b : n;
            off += gz_member(pay + a, gz_end - a, buf + off, cap - off);
            for (src = gz_end; src < n; ) {
                size_t chunk = n - src; if (chunk > 30000) chunk = 30000;
                off += bgzf_block(c, pay + src, chunk, buf + off);
                src += chunk;
            }
            if (tail) off += bgzf_block(c, NULL, 0, buf + off);
            char what[128];
            snprintf(what, sizeof what, "%s BGZF blocks, then a gzip member%s",
                     layout ? "BC-after-another-subfield" : "BC-first", tail ? ", then BGZF blocks" : "");
            scratch_write(path, "mixed.gz", buf, off);
            check_parallel_same(path, what, 1, pay, n, 1);
            CHECK(g_last_ret == 0, "  ... read to a clean EOF");
            CHECK(roundtrip(path, pay, n, FR_BGZF), "  ... opens as BGZF and reads the whole payload");
            CHECK(roundtrip_threads(path, pay, n, 3), "  ... and with 3 threads");
            CHECK(gzread_matches(path, pay, n), "  ... the bytes zlib's gzread gives");

            if (tail) continue;
            /* Cut inside the gzip member: -1, on the same call with workers as
             * without, and it stays -1 (read_trace checks that). */
            scratch_write(path, "mixed_trunc.gz", buf, gz_at + (off - gz_at) / 2);
            snprintf(what, sizeof what, "%s BGZF blocks, then a truncated gzip member",
                     layout ? "BC-after-another-subfield" : "BC-first");
            check_parallel_same(path, what, 1, pay, n, -1);
            CHECK(g_last_ret == -1, "  ... and the serial reader reports it");
        }
    }

    /* A member with a BC subfield and an original file name (FNAME): its
     * deflate data follows the name, not the extra field, so it is left to the
     * gzip decoder. First as the whole file (gzip from the open, no workers),
     * then after BC-first blocks (the stream goes to the gzip decoder there). */
    {
        const size_t f = a > 30000 ? 30000 : a;
        size_t l = bgzf_block_fname(c, pay, f, buf);
        for (size_t src = f; src < n; ) {
            size_t chunk = n - src; if (chunk > 30000) chunk = 30000;
            l += bgzf_block(c, pay + src, chunk, buf + l);
            src += chunk;
        }
        scratch_write(path, "fname_first.gz", buf, l);
        check_parallel_same(path, "BC member with FNAME, then BGZF blocks (gzip, stays serial)", 0, pay, n, 1);
        CHECK(g_last_ret == 0, "  ... read to a clean EOF");
        CHECK(gzread_matches(path, pay, n), "  ... the bytes zlib's gzread gives");

        l = 0;
        for (size_t src = 0; src < a; ) {
            size_t chunk = a - src; if (chunk > 30000) chunk = 30000;
            l += bgzf_block(c, pay + src, chunk, buf + l);
            src += chunk;
        }
        l += bgzf_block_fname(c, pay + a, n - a > 30000 ? 30000 : n - a, buf + l);
        const size_t m = a + (n - a > 30000 ? 30000 : n - a);
        scratch_write(path, "fname_mid.gz", buf, l);
        check_parallel_same(path, "BGZF blocks, then a BC member with FNAME", 1, pay, m, 1);
        CHECK(g_last_ret == 0, "  ... read to a clean EOF");
        CHECK(gzread_matches(path, pay, m), "  ... the bytes zlib's gzread gives");
    }

    /* A BSIZE that spans two members with the same payload: the second
     * member's trailer matches the first one's data. The deflate data must end
     * where BSIZE says it does, so this is an error, not one copy of the
     * payload and a clean EOF. */
    {
        const size_t q = 1000;
        size_t l1 = bgzf_block(c, pay, q, buf);
        size_t l2 = bgzf_block(c, pay, q, buf + l1);
        unsigned bsize = (unsigned)(l1 + l2 - 1);
        buf[16] = bsize & 0xff; buf[17] = (bsize >> 8) & 0xff;
        size_t l = l1 + l2 + bgzf_block(c, NULL, 0, buf + l1 + l2);
        scratch_write(path, "bsize_span.bgzf", buf, l);
        check_parallel_same(path, "a BSIZE spanning two members with the same payload", 1, pay, 0, 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");
    }

    /* A plain gzip file whose header has a long extra field without BC: the
     * 18 sniffed bytes cannot rule BGZF out, so it opens on the BGZF path
     * (workers start) and the first read hands it to the gzip decoder. One
     * whose extra field ends within the 18 bytes is gzip from the open. */
    {
        size_t l = gz_member_extra(pay, n, 300, buf, cap);
        l += gz_member(pay, a, buf + l, cap - l);    /* and a second member */
        unsigned char *exp;
        XMALLOC(exp, n + a);
        memcpy(exp, pay, n); memcpy(exp + n, pay, a);
        scratch_write(path, "gz_longextra.gz", buf, l);
        check_parallel_same(path, "gzip with a long extra field and no BC", 1, exp, n + a, 1);
        fr_format_t f0, f1;
        formats_of(path, &f0, &f1);
        CHECK(f0 == FR_BGZF && f1 == FR_GZIP, "  ... undecided at open, gzip after the first read");
        CHECK(gzread_matches(path, exp, n + a), "  ... the bytes zlib's gzread gives");
        free(exp);

        l = gz_member_extra(pay, n, 2, buf, cap);    /* 12 + XLEN = 18 */
        scratch_write(path, "gz_shortextra.gz", buf, l);
        check_parallel_same(path, "gzip with a 6-byte extra field and no BC (stays serial)", 0, pay, n, 1);
        formats_of(path, &f0, &f1);
        CHECK(f0 == FR_GZIP && f1 == FR_GZIP, "  ... gzip from the open");
    }
    /* A member whose extra field does not parse as subfields (a partial
     * subfield header, or a subfield running past XLEN) is not a BGZF block,
     * wherever the damage is: before BC, in BC itself, or after BC. zlib skips
     * the whole XLEN bytes, so it is a valid gzip member, and the stream goes
     * to the gzip decoder there. A valid block first ensures both readers
     * enter the block parser; tail 1 adds BGZF blocks after the damaged
     * member, which the gzip decoder reads as members. */
    for (int damage = 0; damage < 5; damage++) {
        for (int tail = 0; tail < 2; tail++) {
            /* Several 4096-byte requests per member, so a reader that fails
             * at the damaged member's header (after pay[0..q)) does not pass
             * for one that fails at its trailer (after pay[0..2q)). */
            const size_t q = 30000;
            size_t first, second;
            const size_t len = malformed_extra_stream(c, pay, q, damage, tail, buf, &first, &second);
            const size_t want = tail ? 4 * q : 2 * q;
            char what[128];
            snprintf(what, sizeof what, "malformed extra field (damage %d, %s BC)%s", damage,
                     damage < 2 ? "before/in" : "after", tail ? ", then BGZF blocks" : "");
            scratch_write(path, "malformed_extra.bgzf", buf, len);
            check_parallel_same(path, what, 1, pay, want, 1);
            CHECK(g_last_ret == 0, "  ... read to a clean EOF");
            fr_format_t f0, f1;
            formats_of(path, &f0, &f1);
            CHECK(f0 == FR_BGZF && f1 == FR_BGZF, "  ... BGZF at open and through the first block");
            CHECK(format_at_eof(path, 0) == FR_GZIP && format_at_eof(path, 2) == FR_GZIP,
                  "  ... gzip at the end, serial and with workers");
            CHECK(gzread_matches(path, pay, want), "  ... the bytes zlib's gzread gives");

            if (!tail) {
                /* The damaged member alone, as the whole file: its first 18
                 * bytes hold BC (damage 2-4) or end inside the extra field
                 * (damage 0, 1), so it opens as BGZF, and the first read hands
                 * it to the gzip decoder. */
                snprintf(what, sizeof what, "malformed extra field (damage %d) as the first member", damage);
                scratch_write(path, "malformed_extra_first.bgzf", buf + first, len - first);
                check_parallel_same(path, what, 1, pay + q, q, 1);
                CHECK(g_last_ret == 0, "  ... read to a clean EOF");
                formats_of(path, &f0, &f1);
                CHECK(f0 == FR_BGZF && f1 == FR_GZIP, "  ... BGZF at open, gzip after the first read");
                CHECK(gzread_matches(path, pay + q, q), "  ... the bytes zlib's gzread gives");
            }

            /* The same member with a bad CRC32 (tail 0) or ISIZE (tail 1):
             * the gzip decoder inflates the whole member, then checks the
             * trailer, so every request within pay[0..2q) returns in full and
             * the one that crosses it returns -1, and stays -1, serial and
             * with workers. zlib's gzread rejects it too. */
            unsigned char *trailer = buf + first + second - 8;
            trailer[tail ? 4 : 0] ^= 0x5a;
            snprintf(what, sizeof what, "malformed extra field (damage %d) with a bad %s",
                     damage, tail ? "ISIZE" : "CRC32");
            scratch_write(path, "malformed_extra_badtrailer.bgzf", buf, len);
            check_parallel_same(path, what, 1, pay, 2 * q, 0);
            CHECK(g_last_ret == -1, "  ... and the serial reader reports it");
            CHECK(gzread_rejects(path, pay, 2 * q), "  ... as zlib's gzread does");
            trailer[tail ? 4 : 0] ^= 0x5a;

            /* The same member with damaged deflate data. Tail 0: its first
             * deflate block header has the reserved block type 3, so the gzip
             * decoder fails before any of its bytes, after pay[0..q). Tail 1:
             * the file ends halfway through it, so the decoder fails
             * somewhere in pay[q..2q): on 4096-byte requests the serial
             * reader returns all of pay[0..q) and some of the damaged member
             * before -1, which a reader that fails at the member's header
             * does not. Either way the error stays. */
            const size_t deflate_at = first + 12 + 14;      /* XLEN 14 */
            const size_t mid = first + second / 2;
            if (!tail) buf[deflate_at] = 0x07;              /* BFINAL 1, BTYPE 3 */
            snprintf(what, sizeof what, "malformed extra field (damage %d) with %s deflate data",
                     damage, tail ? "truncated" : "corrupted");
            scratch_write(path, "malformed_extra_baddeflate.bgzf", buf, tail ? mid : len);
            check_parallel_same(path, what, 1, pay, tail ? 2 * q : q, tail ? -1 : 0);
            CHECK(g_last_ret == -1, "  ... and the serial reader reports it");
            if (tail) {
                CHECK(g_small_nbytes > q, "  ... after pay[0..q) and part of the damaged member");
                /* Oracle: zlib's gzread decodes the same prefix of pay before
                 * it stops at the cut; the serial reader returns all of it but
                 * the 4096-byte request that crosses the cut. */
                size_t gz_n; int gz_r;
                unsigned char *gz = gzread_all(path, 2 * q, &gz_n, &gz_r);
                CHECK(gz && gz_n > q && memcmp(gz, pay, gz_n) == 0
                      && g_small_nbytes <= gz_n && gz_n < g_small_nbytes + 4096,
                      "  ... within one request of the prefix zlib's gzread decodes");
                free(gz);
            }
            /* gzread ends a truncated stream with 0, not -1 (gzerror alone
             * reports it), so only the corrupted leg is compared with it. */
            if (!tail) CHECK(gzread_rejects(path, pay, q), "  ... as zlib's gzread does");
        }
    }

    /* A member with BC after another subfield, whose extra field is well
     * formed, is a BGZF block and held to the block rules, even as the first
     * member (which a sniff of 18 bytes cannot tell from gzip): (a) a BSIZE
     * too small to hold the header and trailer, (b) an ISIZE over 64 KiB
     * (the member itself is valid gzip). Either is -1, and stays -1, alone or
     * after a valid BC-first block, serial and with workers. */
    for (int bad = 0; bad < 2; bad++) {
        for (int after = 0; after < 2; after++) {
            const size_t q = 1000, big = 70000;               /* big: > 64 KiB, compresses below it */
            const size_t lead = after ? bgzf_block(c, pay, q, buf) : 0;
            size_t l = bgzf_block_padded(c, pay, bad ? big : q, 40, buf + lead);
            unsigned char *h = buf + lead;
            assert(h[56] == 'B' && h[57] == 'C');           /* 12 + 4 + 40: BC after XP */
            if (!bad) {
                const unsigned bsize = 12 + 50 + 8 - 2;     /* XLEN 50: block_len below 12 + XLEN + 8 */
                h[60] = bsize & 0xff; h[61] = (bsize >> 8) & 0xff;
            }
            char what[128];
            snprintf(what, sizeof what, "BC after XP, %s, %s", bad ? "ISIZE over 64 KiB" : "BSIZE too small",
                     after ? "after a valid block" : "as the first member");
            scratch_write(path, "bc_late_bad.bgzf", buf, lead + l);
            check_parallel_same(path, what, 1, pay, after ? q : 0, 0);
            CHECK(g_last_ret == -1, "  ... and the serial reader reports it");
        }
    }

    /* A block with a reserved FLG bit set is not a BGZF block (fr_bgzf_flg)
     * and goes to the gzip decoder, which rejects the reserved bit (RFC 1952,
     * section 2.3.1.2), as zlib's gzread does: -1 after the valid block. */
    {
        const size_t q = 1000;
        size_t l = bgzf_block(c, pay, q, buf);
        size_t l2 = bgzf_block(c, pay + q, q, buf + l);
        buf[l + 3] |= 0x20;                                /* a reserved FLG bit */
        scratch_write(path, "reserved_flg.bgzf", buf, l + l2);
        check_parallel_same(path, "a block with a reserved FLG bit after a valid block", 1, pay, q, 0);
        CHECK(g_last_ret == -1, "  ... and the serial reader reports it");
        CHECK(gzread_rejects(path, pay, q), "  ... as zlib's gzread does");
    }

    /* A whole file whose only member has XLEN 7 and an XP subfield that
     * declares 4 bytes and holds 3, no BC: the extra field runs past the 18
     * sniffed bytes, so it opens on the BGZF path (workers start), and the
     * first read hands it to the gzip decoder. Unlike the damaged members
     * above, the extra field ends one byte past the sniff (the smallest
     * XLEN that opens on the BGZF path), and the member is the whole payload,
     * so the gzip decoder it is handed to refills its buffer many times. */
    {
        size_t l = gz_member_extra(pay, n, 3, buf, cap);   /* 12 + XLEN = 19 */
        buf[14] = 4;                                       /* XP SLEN 4 > 3 left */
        scratch_write(path, "gz_xp_overrun.gz", buf, l);
        check_parallel_same(path, "a lone member whose XP subfield overruns XLEN 7", 1, pay, n, 1);
        CHECK(g_last_ret == 0, "  ... read to a clean EOF");
        fr_format_t f0, f1;
        formats_of(path, &f0, &f1);
        CHECK(f0 == FR_BGZF && f1 == FR_GZIP, "  ... undecided at open, gzip after the first read");
        CHECK(gzread_matches(path, pay, n), "  ... the bytes zlib's gzread gives");
    }
    libdeflate_free_compressor(c);
    free(buf);
}

/* The open must not wait for more than the 18-byte header: a writer that has
 * sent those and no more (the rest of a long extra field still to come) must
 * not hold up the caller's next open or error. The read end is non-blocking
 * during the open, so an open that asks for more fails here instead of
 * hanging. BC after another subfield is still found, on the first read. */
static void test_pipe_open(void)
{
    enum { NBLK = 3, BLK = 1000 };
    unsigned char pay[NBLK * BLK], bgz[NBLK * (BLK + 512) + 64], got[NBLK * BLK + 1];
    for (size_t i = 0; i < sizeof pay; i++) pay[i] = (unsigned char)("ACGT"[(i * 7 + i / 5) % 4]);
    struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
    size_t off = 0;
    for (int b = 0; b < NBLK; b++) off += bgzf_block_padded(c, pay + (size_t)b * BLK, BLK, 40, bgz + off);
    off += bgzf_block(c, NULL, 0, bgz + off);
    libdeflate_free_compressor(c);

    int fds[2];
    int pr = pipe(fds);
    assert(pr == 0);
    pipe_write_all(fds[1], bgz, 18);
    int fl = fcntl(fds[0], F_GETFL);
    assert(fl >= 0);
    pr = fcntl(fds[0], F_SETFL, fl | O_NONBLOCK);
    assert(pr == 0);
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fds[0], &err);
    CHECK(fr != NULL, "pipe: the open returns after the 18-byte header");
    if (!fr) { close(fds[1]); return; }              /* dopen closed fds[0] */
    pr = fcntl(fds[0], F_SETFL, fl);
    assert(pr == 0);
    CHECK(fast_reader_format(fr) == FR_BGZF && fast_reader_set_threads(fr, 2) == 2,
          "pipe: BC may follow another subfield, so the workers start");
    pipe_write_all(fds[1], bgz + 18, off - 18);      /* far below the pipe's capacity */
    close(fds[1]);
    size_t total = 0; int r = -1;
    while (total < sizeof got && (r = fast_reader_read(fr, got + total, (int)(sizeof got - total))) > 0)
        total += (size_t)r;
    CHECK(r == 0 && total == sizeof pay && memcmp(got, pay, sizeof pay) == 0 && fast_reader_format(fr) == FR_BGZF,
          "pipe: BC after another subfield is read as BGZF, byte-exact, to clean EOF");
    fast_reader_close(fr);
}

/* Writes p[0..n) to fd, then closes it. */
typedef struct { int fd; const unsigned char *p; size_t n; } pipe_dump_t;
static void *pipe_dump(void *arg)
{
    pipe_dump_t *d = (pipe_dump_t *)arg;
    pipe_write_all(d->fd, d->p, d->n);
    close(d->fd);
    return NULL;
}

/* The malformed-extra-field streams of test_mixed, read from a pipe. With
 * workers, the first fill reads the whole stream (a fill reads to the cap or
 * the end), the valid first block is queued, and the damaged member is then
 * parsed from the buffer alone, the pipe's own path through the pool. That
 * path, too, hands the stream to the gzip decoder, with every byte. */
static void test_pipe_malformed_extra(const unsigned char *pay)
{
    enum { Q = 1000 };
    unsigned char *bgz, *got;
    XMALLOC(bgz, 8 * (Q + 512) + 64);
    XMALLOC(got, 4 * Q + 65536);
    struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
    void (*old)(int) = signal(SIGALRM, pipe_stall_alarm);
    int all_ok = 1;
    for (int damage = 0; damage < 5; damage++) {
        for (int tail = 0; tail < 2; tail++) {
            const size_t len = malformed_extra_stream(c, pay, Q, damage, tail, bgz, NULL, NULL);
            const size_t want = tail ? 4 * Q : 2 * Q;
            for (int threads = 0; threads <= 2; threads += 2) {
                int fds[2];
                int pr = pipe(fds);
                assert(pr == 0);
                pipe_dump_t d = { fds[1], bgz, len };
                pthread_t tid;
                pr = pthread_create(&tid, NULL, pipe_dump, &d);
                assert(pr == 0);
                alarm(30);
                const char *err = NULL;
                fast_reader_t *fr = fast_reader_dopen(fds[0], &err);
                assert(fr);
                const int started = threads ? fast_reader_set_threads(fr, threads) : 0;
                size_t total = 0; int r;
                while ((r = fast_reader_read(fr, got + total, 4096)) > 0) {
                    total += (size_t)r;
                    if (total > want) break;
                }
                const int ok = started == threads && r == 0 && total == want &&
                               memcmp(got, pay, want) == 0 && fast_reader_format(fr) == FR_GZIP;
                if (!ok) {
                    fprintf(stderr, "  pipe, damage %d, tail %d, %d threads: started %d, read %zu of %zu bytes ending in %d\n",
                            damage, tail, threads, started, total, want, r);
                    all_ok = 0;
                }
                fast_reader_close(fr);
                pthread_join(tid, NULL);
                alarm(0);
            }
        }
    }
    signal(SIGALRM, old);
    CHECK(all_ok, "pipe: a malformed extra field goes to the gzip decoder, serial and with workers, byte-exact");
    libdeflate_free_compressor(c);
    free(got); free(bgz);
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
    /* BC after another subfield is still BGZF, once the whole extra field is
     * in the bytes given. */
    unsigned char bx[24] = {0x1f,0x8b,0x08,0x04,0,0,0,0,0,0xff,12,0,'X','P',2,0,0xab,0xab,'B','C',2,0,0x12,0};
    CHECK(fr_detect(bx,24) == FR_BGZF,                        "fr_detect: BC after another subfield -> bgzf");
    CHECK(fr_detect(bx,23) == FR_GZIP,                        "fr_detect: BC after another subfield, cut short -> gzip");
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
    test_parallel_pipe(0);
    test_parallel_pipe(1);
    test_mixed(pay, n);
    test_pipe_open();
    test_pipe_malformed_extra(pay);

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
