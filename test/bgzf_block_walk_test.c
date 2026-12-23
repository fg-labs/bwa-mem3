/* bgzf_block_walk (src/bgzf_block_walk.c) and read_source's BGZF segments
 * (src/read_source.c): entering a BGZF file at a block and reading on from
 * there gives the bytes of the whole stream.
 *
 * The main check is differential. BGZF files are written here, block by block
 * (deflated with libdeflate, or stored), so the test knows each block's
 * compressed and decompressed offset: blocks of 1 byte to 64 KiB, empty blocks
 * among them, the EOF marker, blocks with another extra subfield before BC or
 * after it, and long extra fields. For sorted random decompressed offsets (and
 * every block border, one byte either side, and the end of the stream),
 * bgzf_walk_locate must give the last block at or before the offset (every
 * block is one a reader can be opened at, also one with a subfield before BC)
 * and the skip to the offset, also when the walk has gone on past the offset
 * (as the scanner keeps it, ahead of the bytes it has read); a read_source
 * BGZF segment entered there must give the stream's bytes from the offset. A
 * file with a plain gzip member appended: the walk stops where the member
 * starts, and an offset there or past it has no block.
 * The walk stops where a reader of the whole stream leaves block decoding, for
 * the same member (both ask fr_bgzf_header): at a member with a file name, a
 * header CRC, an extra field that is not whole subfields or one with no BC
 * subfield, which the reader hands to its gzip decoder and reads on from, so a
 * segment entered before it reads across it; and at one with a reserved flag
 * or a compression method other than deflate, which the reader rejects, so the
 * reader and such a segment fail there. fr_open_format, the format a reader
 * starts a file in, is checked directly: BGZF for a first header whose BC
 * subfield is past the bytes sniffed at open, and provisionally for one whose
 * long extra field has no BC, which the first read hands to the gzip decoder. It also stops (and
 * does not fail) at bytes that are not a gzip member, a file cut inside a
 * block or a header, a BSIZE too small for its block and an ISIZE over 64 KiB;
 * an empty file ends at once. Errors: an offset past the end of the stream,
 * offsets that go back. read_source's BGZF errors: an offset that is not a
 * block start, a plain gzip member, a plain file, a skip or a range past the
 * end of the stream, a CRC error while skipping or serving bytes, an offset
 * beyond off_t, a negative, closed or non-seekable descriptor; and a
 * zero-length segment opens nothing.
 *
 * Build: `make bgzf_block_walk_test` (reader TUs only, no bwa-mem3 link).
 */
#include "bgzf_block_walk.h"
#include "fast_reader.h"
#include "fr_fastq.h"
#include "framework/temp_path.h"
#include "read_source.h"
#include "reader_link_stubs.h"

#include <fcntl.h>
#include <libdeflate.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* Count only the walker's allocation requests, not the generated file or the
 * reader. Including its source keeps this seam out of the public API. */
static size_t g_walk_peak_realloc = 0;

static void *walk_test_realloc(void *p, size_t n)
{
    if (n > g_walk_peak_realloc) g_walk_peak_realloc = n;
    return realloc(p, n);
}

#define realloc(p, n) walk_test_realloc((p), (n))
#include "../src/bgzf_block_walk.c"
#undef realloc

/* ---- harness ------------------------------------------------------------------- */

static int g_fail = 0;
static long g_checks = 0, g_located = 0, g_bc_later_entry = 0, g_nonfirst_entry = 0;
static FILE *g_out = NULL;   /* the real stderr; fd 2 goes to the capture file */

#define CHECK(cond, ...) do {                                         \
        g_checks++;                                                   \
        if (!(cond)) {                                                \
            g_fail = 1;                                               \
            fprintf(g_out, "FAIL %s:%d: ", __FILE__, __LINE__);       \
            fprintf(g_out, __VA_ARGS__);                              \
            fprintf(g_out, "\n");                                     \
        }                                                             \
    } while (0)

static int g_cap_fd = -1;
static char g_cap_path[BWA_TEST_PATH_MAX];

static int capture_begin(void)
{
    g_cap_fd = bwa_test_mkstemp(g_cap_path, sizeof g_cap_path, "bgzf_walk_stderr");
    if (g_cap_fd < 0) return -1;
    const int out = dup(2);
    g_out = out < 0 ? NULL : fdopen(out, "w");
    if (g_out != NULL) {
        setvbuf(g_out, NULL, _IONBF, 0);
        fflush(stderr);
        if (dup2(g_cap_fd, 2) >= 0) return 0;
    }
    /* Setup failed: release what it took, and the capture file. */
    if (g_out != NULL) fclose(g_out);
    else if (out >= 0) close(out);
    g_out = NULL;
    close(g_cap_fd);
    g_cap_fd = -1;
    unlink(g_cap_path);
    return -1;
}

static void capture_end(void)
{
    fflush(stderr);
    dup2(fileno(g_out), 2);
    close(g_cap_fd);
    unlink(g_cap_path);
}

/* What was written to stderr since the capture file was `from` bytes long. */
static off_t capture_mark(void)
{
    fflush(stderr);
    return lseek(g_cap_fd, 0, SEEK_END);
}

static void captured_since(off_t from, char *out, size_t cap)
{
    fflush(stderr);
    const off_t sz = lseek(g_cap_fd, 0, SEEK_END);
    size_t want = sz < from ? 0 : (size_t)(sz - from);
    if (want >= cap) want = cap - 1;
    const ssize_t got = want ? pread(g_cap_fd, out, want, from) : 0;
    out[got > 0 ? got : 0] = '\0';
}

static uint64_t g_rng = 0x9e3779b97f4a7c15ull;
static uint64_t rnd(void)
{
    g_rng ^= g_rng << 13;
    g_rng ^= g_rng >> 7;
    g_rng ^= g_rng << 17;
    return g_rng;
}

/* ---- a BGZF writer ------------------------------------------------------------- */

typedef struct {
    unsigned char *b;
    size_t n, cap;
} buf_t;

static void put(buf_t *o, const void *p, size_t n)
{
    if (n == 0) return;   /* p and o->b may be NULL: memcpy needs valid pointers even for 0 bytes */
    if (o->n + n > o->cap) {
        size_t c = o->cap ? o->cap : 1 << 16;
        while (c < o->n + n) c *= 2;
        o->b = (unsigned char *)realloc(o->b, c);
        if (o->b == NULL) abort();
        o->cap = c;
    }
    memcpy(o->b + o->n, p, n);
    o->n += n;
}
/* Whether the n bytes at a equal those at base + off. An empty range is equal
 * without forming base + off or calling memcmp: base may be NULL. */
static int same_at(const void *a, const unsigned char *base, size_t off, size_t n)
{
    return n == 0 || memcmp(a, base + off, n) == 0;
}
static void put8(buf_t *o, unsigned v) { unsigned char c = (unsigned char)v; put(o, &c, 1); }
static void put16(buf_t *o, unsigned v) { put8(o, v & 0xff); put8(o, (v >> 8) & 0xff); }
static void put32(buf_t *o, uint32_t v) { put16(o, v & 0xffff); put16(o, v >> 16); }

/* How a block's extra field is laid out. */
enum { X_BC = 0,        /* BC alone, as htslib writes it */
       X_BEFORE,        /* another subfield before BC: BC is past the bytes a reader sniffs at open */
       X_AFTER,         /* BC first, another subfield after it */
       X_LONG_BEFORE,   /* a 300-byte subfield before BC */
       X_LONG_AFTER,    /* BC first, then a 300-byte subfield */
       X_TRAIL };       /* BC, then 2 bytes that are not a whole subfield: not a block, a gzip member */

typedef struct {
    uint64_t coff, uoff;
    uint32_t isize;
    int bc_later;   /* BC is not the first subfield */
} blk_t;

typedef struct {
    buf_t file;         /* the compressed bytes */
    buf_t data;         /* the decompressed stream (of the BGZF blocks) */
    blk_t *blk;
    size_t n_blk, cap_blk;
    struct libdeflate_compressor *ld;
} bgzf_t;

static void subfield(buf_t *o, size_t len)
{
    put8(o, 'X');
    put8(o, 'Y');
    put16(o, (unsigned)len);
    for (size_t i = 0; i < len; i++) put8(o, (unsigned)(i * 7));
}

/* Append a block holding `n` bytes of `p` (n <= 65536), deflated or stored. */
static void add_block(bgzf_t *z, const unsigned char *p, size_t n, int xmode, int stored)
{
    unsigned char *cdata = (unsigned char *)malloc(n + 64);
    size_t clen;
    if (n == 0) {
        cdata[0] = 0x03;   /* an empty fixed-Huffman block, as htslib's EOF marker has */
        cdata[1] = 0x00;
        clen = 2;
    } else if (stored) {
        if (n > 65000) abort();
        cdata[0] = 0x01;   /* final, stored */
        cdata[1] = n & 0xff;
        cdata[2] = (n >> 8) & 0xff;
        cdata[3] = ~n & 0xff;
        cdata[4] = (~n >> 8) & 0xff;
        memcpy(cdata + 5, p, n);
        clen = n + 5;
    } else {
        clen = libdeflate_deflate_compress(z->ld, p, n, cdata, n + 64);
        if (clen == 0) abort();
    }
    buf_t x = {0};
    if (xmode == X_BEFORE) subfield(&x, 3);
    if (xmode == X_LONG_BEFORE) subfield(&x, 300);
    const size_t bc_at = x.n;
    put8(&x, 'B');
    put8(&x, 'C');
    put16(&x, 2);
    put16(&x, 0);   /* BSIZE, below */
    if (xmode == X_AFTER) subfield(&x, 5);
    if (xmode == X_LONG_AFTER) subfield(&x, 300);
    if (xmode == X_TRAIL) {
        put8(&x, 'Q');
        put8(&x, 'Q');
    }
    const size_t bsize = 12 + x.n + clen + 8 - 1;
    if (bsize > 65535) abort();
    x.b[bc_at + 4] = bsize & 0xff;
    x.b[bc_at + 5] = (bsize >> 8) & 0xff;

    if (z->n_blk == z->cap_blk) {
        z->cap_blk = z->cap_blk ? z->cap_blk * 2 : 64;
        z->blk = (blk_t *)realloc(z->blk, z->cap_blk * sizeof(*z->blk));
        if (z->blk == NULL) abort();
    }
    blk_t *b = &z->blk[z->n_blk++];
    b->coff = z->file.n;
    b->uoff = z->data.n;
    b->isize = (uint32_t)n;
    b->bc_later = xmode == X_BEFORE || xmode == X_LONG_BEFORE;

    static const unsigned char head[10] = {0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff};
    put(&z->file, head, sizeof head);
    put16(&z->file, (unsigned)x.n);
    put(&z->file, x.b, x.n);
    put(&z->file, cdata, clen);
    put32(&z->file, libdeflate_crc32(0, p, n));
    put32(&z->file, (uint32_t)n);
    put(&z->data, p, n);
    free(x.b);
    free(cdata);
}

/* FASTQ-like text: bases and qualities, which deflate well. */
static void fill_text(unsigned char *p, size_t n)
{
    static const char ACGT[] = "ACGT";
    for (size_t i = 0; i < n; i++) {
        const uint64_t r = rnd();
        p[i] = (i % 61 == 60) ? '\n' : (r % 5 == 0) ? (unsigned char)('!' + r % 40) : (unsigned char)ACGT[(r >> 8) & 3];
    }
}

static void add_text_block(bgzf_t *z, size_t n, int xmode, int stored)
{
    unsigned char *p = (unsigned char *)malloc(n > 0 ? n : 1);
    fill_text(p, n);
    add_block(z, p, n, xmode, stored);
    free(p);
}

/* The varied blocks of the main file: sizes from 1 byte to 64 KiB, empty
 * blocks among them, and every extra-field layout. */
static void add_varied_blocks(bgzf_t *z, int n_rand)
{
    static const size_t SIZES[] = {1, 2, 7, 100, 4096, 65536, 65280, 0, 0, 33, 65535, 9000, 0, 1};
    for (size_t i = 0; i < sizeof SIZES / sizeof *SIZES; i++)
        add_text_block(z, SIZES[i], (int)(i % 5), SIZES[i] <= 65000 && i % 3 == 0);
    for (int i = 0; i < n_rand; i++) {
        const uint64_t r = rnd();
        size_t n = r % 8 == 0 ? 0 : r % 8 == 1 ? 1 + r % 64 : 1 + (r >> 8) % 65536;
        const int xmode = (r >> 40) % 7 < 4 ? X_BC : (int)((r >> 40) % 7 - 3);
        add_text_block(z, n, xmode, n <= 65000 && (r >> 50) % 4 == 0);
    }
}

static void add_eof_marker(bgzf_t *z) { add_block(z, NULL, 0, X_BC, 0); }

static void bgzf_init(bgzf_t *z)
{
    memset(z, 0, sizeof(*z));
    z->ld = libdeflate_alloc_compressor(6);
    if (z->ld == NULL) abort();
}

static void bgzf_free(bgzf_t *z)
{
    libdeflate_free_compressor(z->ld);
    free(z->file.b);
    free(z->data.b);
    free(z->blk);
}

static int open_temp(const buf_t *f, char **path)
{
    *path = bwa_test_write_temp("bgzf_walk", f->n ? f->b : (const unsigned char *)"", f->n);
    const int fd = open(*path, O_RDONLY);
    if (fd < 0) abort();
    return fd;
}

/* ---- reading through read_source ------------------------------------------------- */

typedef struct {
    rs_segment_t seg[4];
    int n, i, calls;
} list_t;

static int list_next(void *ctx, rs_segment_t *seg)
{
    list_t *l = (list_t *)ctx;
    l->calls++;
    if (l->i < l->n) *seg = l->seg[l->i++];
    else seg->kind = RS_SEG_END;
    return 0;
}

/* The lowest free descriptor number (probed through a duplicate of `ref`, a
 * descriptor known to be open): a segment that leaks its reader's descriptor
 * moves it. */
static int lowest_free_fd(int ref)
{
    const int d = dup(ref);
    if (d >= 0) close(d);
    return d;
}

static rs_segment_t bgzf_seg(int fd, uint64_t coff, uint64_t skip, size_t len)
{
    rs_segment_t s;
    memset(&s, 0, sizeof s);
    s.kind = RS_SEG_FILE_BGZF;
    s.fd = fd;
    s.offset = coff;
    s.skip = skip;
    s.len = len;
    s.input_start = 1;   /* no record check: these ranges start anywhere */
    return s;
}

/* Read one segment through a fresh source into out (cap bytes). Returns the
 * bytes read, or -1 if the source failed; err gets what it printed. */
static long read_one(rs_segment_t seg, unsigned char *out, size_t cap, char *err, size_t nerr)
{
    list_t l;
    memset(&l, 0, sizeof l);
    l.seg[0] = seg;
    l.n = 1;
    read_source_t *s = read_source_new(list_next, &l);
    const off_t mark = capture_mark();
    size_t got = 0;
    long rc = 0;
    for (;;) {
        const int want = cap - got > 7777 ? 7777 : (int)(cap - got);   /* not a block multiple */
        /* At cap, a byte more is asked for into a scratch byte: a source that
         * returns one fails the check below without writing past out. */
        unsigned char extra;
        const int r = read_source_read(s, got < cap ? (void *)(out + got) : (void *)&extra, want > 0 ? want : 1);
        if (r == FR_SRC_BREAK) continue;
        if (r < 0) {
            unsigned char byte;
            const int calls = l.calls;
            CHECK(read_source_read(s, &byte, 1) == -1 && l.calls == calls,
                  "a failed source resumed reading or requested another segment");
            rc = -1;
            break;
        }
        if (r == 0) break;
        if (got + (size_t)r > cap) { rc = -1; break; }
        got += (size_t)r;
    }
    read_source_free(s);
    captured_since(mark, err, nerr);
    return rc < 0 ? -1 : (long)got;
}

/* ---- the differential check ------------------------------------------------------ */

/* The entry point the walk must give for `u`: the last block whose start is at
 * or before u (among empty blocks that start where the next block does, any
 * would do; the walk takes the last). A reader can be opened at every block.
 * -1 if there is none. */
static long want_entry(const bgzf_t *z, uint64_t u)
{
    long w = -1;
    for (size_t k = 0; k < z->n_blk && z->blk[k].uoff <= u; k++) w = (long)k;
    return w;
}

static int cmp_u64(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return x < y ? -1 : x > y;
}

/* Locate every offset of `offs` (sorted) in a fresh walk of `fd`: offsets
 * below the end of the BGZF blocks must give the right entry point; offsets at
 * or past it must have no block when `stopped`, and be an error when they are
 * past the end. About `max_reads` of the located offsets, spread over the
 * stream, are also read through a read_source BGZF segment: a few to the end
 * of the stream, the rest for up to three blocks' worth, which crosses block
 * borders without inflating megabytes per offset (the cost of the test). */
static void check_offsets(const char *what, const bgzf_t *z, int fd, uint64_t *offs, size_t n_offs, int stopped,
                          size_t max_reads)
{
    const size_t stride = max_reads > 0 ? n_offs / max_reads + 1 : 0;
    size_t n_reads = 0;
    const uint64_t total = z->data.n;
    qsort(offs, n_offs, sizeof *offs, cmp_u64);
    bgzf_walk_t *w = bgzf_walk_new(fd);
    unsigned char *out = (unsigned char *)malloc(total + 2);
    for (size_t i = 0; i < n_offs; i++) {
        const uint64_t u = offs[i];
        uint64_t coff = UINT64_MAX, skip = UINT64_MAX;
        /* Mostly with the walk ahead of the offset, as a reader's caller keeps
         * it (walked past the bytes it has read), so the walk holds entry
         * points past the offset too. */
        if (rnd() % 4 != 0) CHECK(bgzf_walk_to(w, u + rnd() % 300000) == 0, "%s: walk_to failed", what);
        const int rc = bgzf_walk_locate(w, u, &coff, &skip);
        if (u > total || (stopped && u == total)) {
            CHECK(rc == (stopped ? 1 : -1), "%s: offset %llu past the blocks (%llu): locate gave %d", what,
                  (unsigned long long)u, (unsigned long long)total, rc);
            continue;
        }
        const long k = want_entry(z, u);
        if (k < 0) {
            CHECK(rc == -1, "%s: offset %llu has no block to enter at, but locate gave %d", what,
                  (unsigned long long)u, rc);
            continue;
        }
        g_located++;
        CHECK(rc == 0 && coff == z->blk[k].coff && skip == u - z->blk[k].uoff,
              "%s: offset %llu: locate gave %d, block at %llu + %llu, want block %ld at %llu + %llu", what,
              (unsigned long long)u, rc, (unsigned long long)coff, (unsigned long long)skip, k,
              (unsigned long long)z->blk[k].coff, (unsigned long long)(u - z->blk[k].uoff));
        if (rc != 0) continue;
        if (z->blk[k].bc_later) g_bc_later_entry++;
        if (k > 0) g_nonfirst_entry++;
        if (stride == 0 || (i % stride != 0 && i + 1 != n_offs)) continue;
        /* Read some of the stream from u: to its end now and then, else a
         * random length of up to three full blocks. */
        const uint64_t left = total - u;
        const uint64_t window = (uint64_t)3 * 65536;
        const size_t len = (size_t)(n_reads++ % 8 == 0 ? left : rnd() % ((left < window ? left : window) + 1));
        char err[512];
        const long got = read_one(bgzf_seg(fd, coff, skip, len), out, total + 1, err, sizeof err);
        CHECK(got == (long)len && same_at(out, z->data.b, u, len),
              "%s: %zu bytes from offset %llu (block at %llu + %llu): read %ld, %s; stderr \"%s\"", what, len,
              (unsigned long long)u, (unsigned long long)coff, (unsigned long long)skip, got,
              got == (long)len ? "different bytes" : "a different length", err);
    }
    free(out);
    bgzf_walk_free(w);
}

/* The offsets to try: every block border, a byte either side, the end, and
 * random ones. */
static size_t pick_offsets(const bgzf_t *z, uint64_t *offs, size_t cap, uint64_t past)
{
    size_t n = 0;
    for (size_t k = 0; k < z->n_blk && n + 3 <= cap; k++) {
        const uint64_t u = z->blk[k].uoff;
        offs[n++] = u;
        if (u > 0) offs[n++] = u - 1;
        offs[n++] = u + 1;
    }
    while (n < cap - 2) offs[n++] = rnd() % (z->data.n + 1);
    offs[n++] = z->data.n;
    offs[n++] = z->data.n + past;
    return n;
}

static void walk_matches_file(const char *what, const bgzf_t *z, int fd, bgzf_walk_state_t want_state,
                              uint64_t want_u, uint64_t want_c, const char *want_why)
{
    bgzf_walk_t *w = bgzf_walk_new(fd);
    CHECK(bgzf_walk_to(w, UINT64_MAX) == 0, "%s: walk_to failed: %s", what, bgzf_walk_error(w));
    uint64_t u = 0, c = 0;
    const char *why = NULL;
    const bgzf_walk_state_t st = bgzf_walk_state(w, &u, &c, &why);
    CHECK(st == want_state && u == want_u && c == want_c &&
              (want_why == NULL ? why == NULL : (why != NULL && strcmp(why, want_why) == 0)),
          "%s: the walk ended in state %d at %llu/%llu (%s), want %d at %llu/%llu (%s)", what, (int)st,
          (unsigned long long)u, (unsigned long long)c, why ? why : "-", (int)want_state,
          (unsigned long long)want_u, (unsigned long long)want_c, want_why ? want_why : "-");
    bgzf_walk_free(w);
    (void)z;
}

static void main_files(void)
{
    for (int round = 0; round < 3; round++) {
        bgzf_t z;
        bgzf_init(&z);
        add_varied_blocks(&z, 30 + 20 * round);
        add_eof_marker(&z);
        char *path;
        int fd = open_temp(&z.file, &path);

        /* The whole stream through a reader opened at the start (the writer is right). */
        {
            const int rfd = open(path, O_RDONLY);
            fast_reader_t *fr = fast_reader_dopen(rfd, NULL);
            unsigned char *all = (unsigned char *)malloc(z.data.n + 1);
            size_t got = 0;
            int r;
            while ((r = fast_reader_read(fr, all + got, (int)(z.data.n + 1 - got))) > 0) got += (size_t)r;
            CHECK(r == 0 && fast_reader_format(fr) == FR_BGZF && got == z.data.n && same_at(all, z.data.b, 0, got),
                  "round %d: the written file does not read back (%zu of %zu bytes, final read %d)",
                  round, got, z.data.n, r);
            fast_reader_close(fr);
            free(all);
        }

        static uint64_t offs[700];
        const size_t n = pick_offsets(&z, offs, sizeof offs / sizeof *offs, 1 + rnd() % 100);
        char what[64];
        snprintf(what, sizeof what, "round %d (%zu blocks)", round, z.n_blk);
        check_offsets(what, &z, fd, offs, n, 0, 160);
        walk_matches_file(what, &z, fd, BGZF_WALK_EOF, z.data.n, z.file.n, NULL);

        /* A plain gzip member appended: the walk stops where it starts. */
        {
            bgzf_t g = z;   /* shares the block list; only the file grows */
            buf_t file = {0};
            put(&file, z.file.b, z.file.n);
            unsigned char tail[5000], gz[6000];
            fill_text(tail, sizeof tail);
            const size_t gn = libdeflate_gzip_compress(z.ld, tail, sizeof tail, gz, sizeof gz);
            put(&file, gz, gn);
            g.file = file;
            char *gpath;
            const int gfd = open_temp(&file, &gpath);
            snprintf(what, sizeof what, "round %d + gzip member", round);
            check_offsets(what, &g, gfd, offs, n, 1, 8);   /* the locate results are what differ here */
            walk_matches_file(what, &g, gfd, BGZF_WALK_STOP, z.data.n, z.file.n, "a gzip member that is not a BGZF block");
            close(gfd);
            unlink(gpath);
            free(gpath);
            free(file.b);
        }
        close(fd);
        unlink(path);
        free(path);
        bgzf_free(&z);
    }
}

/* ---- where the walk ends ------------------------------------------------------------- */

static void walk_ends(void)
{
    bgzf_t z;
    bgzf_init(&z);
    add_text_block(&z, 1000, X_BC, 0);
    add_text_block(&z, 0, X_BC, 0);
    add_text_block(&z, 3000, X_LONG_AFTER, 0);
    add_text_block(&z, 500, X_BC, 0);
    const uint64_t last_c = z.blk[3].coff, last_u = z.blk[3].uoff;
    const size_t n = z.file.n;
    char *path;
    int fd;

    /* Empty file: the end at once, and no block for offset 0. */
    {
        buf_t e = {0};
        fd = open_temp(&e, &path);
        walk_matches_file("empty file", &z, fd, BGZF_WALK_EOF, 0, 0, NULL);
        bgzf_walk_t *w = bgzf_walk_new(fd);
        uint64_t c, s;
        CHECK(bgzf_walk_locate(w, 0, &c, &s) == -1, "empty file: offset 0 was located");
        bgzf_walk_free(w);
        close(fd); unlink(path); free(path);
    }
    /* Cut inside the last block, inside its header, and after 1 byte of it. */
    const size_t cuts[] = {n - 1, n - 10, last_c + 13, last_c + 1};
    const char *const cut_why[] = {"the file ends inside a block", "the file ends inside a block",
                                   "the file ends inside a block header", "the file ends inside a block header"};
    for (int i = 0; i < 4; i++) {
        buf_t t = {0};
        put(&t, z.file.b, cuts[i]);
        fd = open_temp(&t, &path);
        char what[64];
        snprintf(what, sizeof what, "file cut at %zu of %zu", cuts[i], n);
        walk_matches_file(what, &z, fd, BGZF_WALK_STOP, last_u, last_c, cut_why[i]);
        close(fd); unlink(path); free(path); free(t.b);
    }
    /* Bytes that are not a gzip member after the blocks. */
    {
        buf_t t = {0};
        put(&t, z.file.b, n);
        put(&t, "@read\nACGT\n+\nIIII\n0123456789", 28);
        fd = open_temp(&t, &path);
        walk_matches_file("trailing text", &z, fd, BGZF_WALK_STOP, z.data.n, n, "bytes that are not a gzip member");
        close(fd); unlink(path); free(path); free(t.b);
    }
    /* The last block's BSIZE too small for its header and trailer. */
    {
        buf_t t = {0};
        put(&t, z.file.b, n);
        /* X_BC: BC's payload (BSIZE) is at offset 16 of the block. */
        t.b[last_c + 16] = 10;
        t.b[last_c + 17] = 0;
        fd = open_temp(&t, &path);
        walk_matches_file("BSIZE too small", &z, fd, BGZF_WALK_STOP, last_u, last_c,
                          "a BGZF block whose size does not cover its header and trailer");
        close(fd); unlink(path); free(path); free(t.b);
    }
    /* The last block's ISIZE over 64 KiB. */
    {
        buf_t t = {0};
        put(&t, z.file.b, n);
        t.b[n - 2] = 0x01;   /* ISIZE + 65536 */
        fd = open_temp(&t, &path);
        walk_matches_file("ISIZE over 64 KiB", &z, fd, BGZF_WALK_STOP, last_u, last_c, "a block of more than 64 KiB");
        close(fd); unlink(path); free(path); free(t.b);
    }
    /* The last block with FNAME set as well as FEXTRA. */
    {
        buf_t t = {0};
        put(&t, z.file.b, n);
        t.b[last_c + 3] = 0x0c;
        fd = open_temp(&t, &path);
        walk_matches_file("FNAME set", &z, fd, BGZF_WALK_STOP, last_u, last_c,
                          "a gzip member with header flags other than FEXTRA");
        close(fd); unlink(path); free(path); free(t.b);
    }
    /* An extra field whose subfield after BC runs past XLEN. */
    {
        bgzf_t y;
        bgzf_init(&y);
        add_text_block(&y, 700, X_BC, 0);
        add_text_block(&y, 600, X_AFTER, 0);
        y.file.b[y.blk[1].coff + 20] = 6;   /* X_AFTER: BC at 12, then XY with SLEN 5 at 18 */
        fd = open_temp(&y.file, &path);
        walk_matches_file("a subfield past XLEN", &y, fd, BGZF_WALK_STOP, 700, y.blk[1].coff,
                          "a gzip member whose extra field is not a list of whole subfields");
        close(fd); unlink(path); free(path);
        bgzf_free(&y);
    }
    /* A first block with another subfield before BC, which is past the bytes
     * a reader sniffs at open: the reader opens there as BGZF all the same, so
     * the block is an entry point like any other. */
    {
        bgzf_t y;
        bgzf_init(&y);
        add_text_block(&y, 800, X_BEFORE, 0);
        add_text_block(&y, 900, X_BC, 0);
        fd = open_temp(&y.file, &path);
        bgzf_walk_t *w = bgzf_walk_new(fd);
        uint64_t c = 99, s = 99;
        CHECK(bgzf_walk_locate(w, 0, &c, &s) == 0 && c == 0 && s == 0,
              "a first block with a subfield before BC: offset 0 not located at it (%s)",
              bgzf_walk_error(w) ? bgzf_walk_error(w) : "-");
        c = s = 99;
        CHECK(bgzf_walk_locate(w, 799, &c, &s) == 0 && c == 0 && s == 799,
              "a first block with a subfield before BC: offset 799 not located in it");
        CHECK(bgzf_walk_locate(w, 850, &c, &s) == 0 && c == y.blk[1].coff && s == 50,
              "a first block with a subfield before BC: offset 850 not located in the next block");
        bgzf_walk_free(w);
        unsigned char out[2000];
        char err[512];
        const long got = read_one(bgzf_seg(fd, 0, 700, 300), out, sizeof out, err, sizeof err);
        CHECK(got == 300 && memcmp(out, y.data.b + 700, 300) == 0,
              "a first block with a subfield before BC: entering at it read %ld, stderr \"%s\"", got, err);
        close(fd); unlink(path); free(path);
        bgzf_free(&y);
    }
    /* Offsets that go back, and one past the end. */
    {
        fd = open_temp(&z.file, &path);
        bgzf_walk_t *w = bgzf_walk_new(fd);
        uint64_t c, s;
        CHECK(bgzf_walk_locate(w, 2000, &c, &s) == 0, "offset 2000 not located");
        CHECK(bgzf_walk_locate(w, 1999, &c, &s) == -1 && strstr(bgzf_walk_error(w), "below") != NULL,
              "an offset below an earlier one was located");
        bgzf_walk_free(w);
        w = bgzf_walk_new(fd);
        CHECK(bgzf_walk_locate(w, z.data.n, &c, &s) == 0 && c == last_c && s == 500,
              "the end of the stream: not the last block + its size");
        CHECK(bgzf_walk_locate(w, z.data.n + 1, &c, &s) == -1 && strstr(bgzf_walk_error(w), "past the end") != NULL,
              "an offset past the end of the stream was located");
        bgzf_walk_free(w);
        /* A failed read: a descriptor that is not open. */
        w = bgzf_walk_new(-1);
        CHECK(bgzf_walk_locate(w, 0, &c, &s) == -1 && bgzf_walk_state(w, NULL, NULL, NULL) == BGZF_WALK_ERROR,
              "a walk of a closed descriptor did not fail");
        CHECK(bgzf_walk_to(w, 0) == -1, "a failed walk did not stay failed");
        bgzf_walk_free(w);
        /* A later walk_to of a failed walk reports the read that failed, not
         * the error of a call in between. */
        w = bgzf_walk_new(-1);
        CHECK(bgzf_walk_locate(w, 1, &c, &s) == -1, "a walk of a closed descriptor located an offset");
        const char *const read_err = bgzf_walk_error(w);
        CHECK(read_err != NULL && strstr(read_err, "below") == NULL, "a failed read gave no read error");
        CHECK(bgzf_walk_locate(w, 0, &c, &s) == -1 && strstr(bgzf_walk_error(w), "below") != NULL,
              "a descending offset was not refused as such");
        CHECK(bgzf_walk_to(w, 1) == -1 && bgzf_walk_error(w) == read_err,
              "walk_to after a descending offset: \"%s\", not the read's \"%s\"", bgzf_walk_error(w),
              read_err != NULL ? read_err : "(null)");
        bgzf_walk_free(w);
        close(fd); unlink(path); free(path);
    }
    bgzf_free(&z);
}

/* ---- members where the reader leaves block decoding ------------------------------ */

/* The stream of `path` through a reader opened at its start, into a buffer of
 * z's size + 1: *got is the bytes read before the reader ended or failed.
 * Returns the last read's result (0: the end, -1: an error), or -2 if the
 * bytes read are not z's. *fmt is the reader's format at the end. */
static int reads_back(const char *path, const bgzf_t *z, size_t *got, fr_format_t *fmt)
{
    const int rfd = open(path, O_RDONLY);
    fast_reader_t *fr = fast_reader_dopen(rfd, NULL);
    *got = 0;
    if (fr == NULL) return -2;
    unsigned char *all = (unsigned char *)malloc(z->data.n + 1);
    int r;
    while ((r = fast_reader_read(fr, all + *got, (int)(z->data.n + 1 - *got))) > 0) *got += (size_t)r;
    if (*got > z->data.n || !same_at(all, z->data.b, 0, *got)) r = -2;
    *fmt = fast_reader_format(fr);
    fast_reader_close(fr);
    free(all);
    return r;
}

/* Give block k of z a file name (flg FNAME, 0x08) or a header CRC (flg FHCRC,
 * 0x02) after its extra field, as a gzip member has them. BSIZE is left as it
 * was: the member is no longer a block, and a gzip decoder does not read it. */
static void add_header_field(bgzf_t *z, size_t k, unsigned flg)
{
    const size_t at = z->blk[k].coff;
    const size_t hdr_end = at + 12 + ((size_t)z->file.b[at + 10] | ((size_t)z->file.b[at + 11] << 8));
    z->file.b[at + 3] |= (unsigned char)flg;
    unsigned char field[8];
    size_t n;
    if (flg == 0x08) {
        memcpy(field, "r.fq", 5);   /* with its NUL */
        n = 5;
    } else {
        const uint32_t crc = libdeflate_crc32(0, z->file.b + at, hdr_end - at);
        field[0] = crc & 0xff;
        field[1] = (crc >> 8) & 0xff;
        n = 2;
    }
    buf_t f = {0};
    put(&f, z->file.b, hdr_end);
    put(&f, field, n);
    put(&f, z->file.b + hdr_end, z->file.n - hdr_end);
    free(z->file.b);
    z->file = f;
    for (size_t j = k + 1; j < z->n_blk; j++) z->blk[j].coff += n;
}

/* A middle member that is not a BGZF block: the walk stops at it, with the
 * reason for its kind, where a reader of the whole stream hands the stream to
 * its gzip decoder or fails. With a file name, a header CRC, bytes after BC
 * that are not a whole subfield, or an extra field with no BC subfield, the
 * gzip decoder reads the member and the rest, so the whole stream reads back
 * and a segment entered in the first block reads on across the stop, as a
 * rank's reader does for a batch that starts before it (rank 0 feeds the
 * batches after it). With a reserved FLG bit the gzip decoder rejects the
 * member, and with a compression method other than deflate the block parser
 * does: the reader fails there, and so does a segment that crosses it, while
 * one that ends at the stop is read. */
static void walk_stops_where_reader_leaves_blocks(void)
{
    static const char FLAGS[] = "a gzip member with header flags other than FEXTRA";
    static const struct {
        const char *what, *why;
        int xmode;
        unsigned flg;       /* a header field to add (add_header_field), or 0 */
        unsigned char bit;  /* a FLG bit to set and nothing else, or 0 */
        int decodes;        /* the gzip decoder reads the member */
        size_t poke_at;     /* a header byte to overwrite, or 0 */
        unsigned char poke; /* its new value */
    } KIND[] = {
        {"a reserved FLG bit", FLAGS, X_BC, 0, 0x20, 0, 0, 0},
        {"bytes after BC", "a gzip member whose extra field is not a list of whole subfields", X_TRAIL, 0, 0, 1, 0, 0},
        {"a file name", FLAGS, X_BC, 0x08, 0, 1, 0, 0},
        {"a header CRC", FLAGS, X_BC, 0x02, 0, 1, 0, 0},
        /* BC's subfield ID made XC: an extra field with no BC subfield. */
        {"no BC subfield", "a gzip member that is not a BGZF block", X_BC, 0, 0, 1, 12, 'X'},
        /* CM 7, a reserved compression method. */
        {"a method other than deflate", "a gzip member whose compression method is not deflate", X_BC, 0, 0, 0, 2, 7},
    };
    for (size_t kind = 0; kind < sizeof KIND / sizeof *KIND; kind++) {
        bgzf_t z;
        bgzf_init(&z);
        add_text_block(&z, 3000, X_BC, 0);
        add_text_block(&z, 2000, KIND[kind].xmode, 0);
        add_text_block(&z, 1000, X_BC, 1);
        add_eof_marker(&z);
        if (KIND[kind].flg) add_header_field(&z, 1, KIND[kind].flg);
        z.file.b[z.blk[1].coff + 3] |= KIND[kind].bit;
        if (KIND[kind].poke_at != 0) z.file.b[z.blk[1].coff + KIND[kind].poke_at] = KIND[kind].poke;
        char *path;
        const int fd = open_temp(&z.file, &path);
        const char *what = KIND[kind].what;
        size_t back = 0;
        fr_format_t fmt = FR_PLAIN;
        const int r = reads_back(path, &z, &back, &fmt);
        if (KIND[kind].decodes)
            CHECK(r == 0 && back == z.data.n && fmt == FR_GZIP,
                  "%s: the reader does not read the whole stream back through its gzip decoder (%zu of %zu bytes, "
                  "last read %d, format %d)", what, back, z.data.n, r, (int)fmt);
        else
            /* The read that reaches the member fails whole, so the first
             * block's bytes may not have been returned. */
            CHECK(r == -1 && back <= z.blk[1].uoff,
                  "%s: the reader does not fail at the member (%zu bytes read, last read %d)", what, back, r);
        walk_matches_file(what, &z, fd, BGZF_WALK_STOP, z.blk[1].uoff, z.blk[1].coff, KIND[kind].why);
        /* An offset in the first block is entered there; one at the stop has no block. */
        bgzf_walk_t *w = bgzf_walk_new(fd);
        uint64_t c = 0, sk = 0;
        CHECK(bgzf_walk_locate(w, 2500, &c, &sk) == 0 && c == 0 && sk == 2500, "%s: offset 2500 not in block 0", what);
        CHECK(bgzf_walk_locate(w, z.blk[1].uoff, &c, &sk) == 1, "%s: an offset at the stop was given a block", what);
        bgzf_walk_free(w);
        unsigned char out[6000];
        char err[512];
        long got = read_one(bgzf_seg(fd, 0, 2500, 500), out, sizeof out, err, sizeof err);
        CHECK(got == 500 && memcmp(out, z.data.b + 2500, 500) == 0, "%s: reading up to the stop: %ld, \"%s\"", what,
              got, err);
        got = read_one(bgzf_seg(fd, 0, 2500, 3000), out, sizeof out, err, sizeof err);
        if (KIND[kind].decodes)
            CHECK(got == 3000 && memcmp(out, z.data.b + 2500, 3000) == 0, "%s: reading on past the stop: %ld, \"%s\"",
                  what, got, err);
        else
            CHECK(got == -1 && strstr(err, "decoding the BGZF stream") != NULL,
                  "%s: reading on past the stop did not fail as the reader does: %ld, \"%s\"", what, got, err);
        close(fd);
        unlink(path);
        free(path);
        bgzf_free(&z);
    }
}

/* fr_open_format, the format a reader opened on a file's first FR_HDR_PEEK
 * bytes starts in: fr_detect's answer, except that a header with only FEXTRA
 * set whose extra field runs past those bytes, with no BC subfield in them, is
 * provisionally BGZF (BC may follow another subfield). The first read settles
 * it: a block reads as BGZF, and a member with no BC subfield is handed to the
 * gzip decoder. */
static void open_format_rule(void)
{
    static const struct {
        const char *what;
        int xmode;
        size_t poke_at;      /* a header byte of the first member to overwrite, or 0 */
        unsigned char poke;
        fr_format_t detect;  /* fr_detect on the first FR_HDR_PEEK bytes */
        fr_format_t open;    /* fr_open_format on them */
        fr_format_t read;    /* fast_reader_format once the file is read */
        int reads;           /* the reader reads the stream back */
    } CASE[] = {
        {"BC alone", X_BC, 0, 0, FR_BGZF, FR_BGZF, FR_BGZF, 1},
        {"BC after a short subfield, past the peek", X_BEFORE, 0, 0, FR_GZIP, FR_BGZF, FR_BGZF, 1},
        {"BC after a long subfield", X_LONG_BEFORE, 0, 0, FR_GZIP, FR_BGZF, FR_BGZF, 1},
        /* BC's ID made XC (it follows the 304-byte subfield): no BC at all. */
        {"a long extra field with no BC", X_LONG_BEFORE, 12 + 304, 'X', FR_GZIP, FR_BGZF, FR_GZIP, 1},
        {"BC first, then a long subfield", X_LONG_AFTER, 0, 0, FR_BGZF, FR_BGZF, FR_BGZF, 1},
        /* XLEN 6 and no BC: the extra field ends at the peek, so it is settled. */
        {"a 6-byte extra field with no BC", X_BC, 12, 'X', FR_GZIP, FR_GZIP, FR_GZIP, 1},
        /* Not deflate: never provisional; the reader fails. */
        {"a long extra field, not deflate", X_LONG_BEFORE, 2, 7, FR_GZIP, FR_GZIP, FR_GZIP, 0},
    };
    for (size_t k = 0; k < sizeof CASE / sizeof *CASE; k++) {
        const char *what = CASE[k].what;
        bgzf_t z;
        bgzf_init(&z);
        add_text_block(&z, 3000, CASE[k].xmode, 0);
        add_text_block(&z, 1000, X_BC, 0);
        add_eof_marker(&z);
        if (CASE[k].poke_at != 0) z.file.b[CASE[k].poke_at] = CASE[k].poke;
        const unsigned char *h = z.file.b;
        CHECK(fr_detect(h, FR_HDR_PEEK) == CASE[k].detect, "%s: fr_detect gives %d, not %d", what,
              (int)fr_detect(h, FR_HDR_PEEK), (int)CASE[k].detect);
        CHECK(fr_open_format(h, FR_HDR_PEEK) == CASE[k].open, "%s: fr_open_format gives %d, not %d", what,
              (int)fr_open_format(h, FR_HDR_PEEK), (int)CASE[k].open);
        /* Fewer bytes than the peek: never provisional. */
        CHECK(fr_open_format(h, FR_HDR_PEEK - 1) == fr_detect(h, FR_HDR_PEEK - 1),
              "%s: fr_open_format on %d bytes is not fr_detect's answer", what, FR_HDR_PEEK - 1);
        char *path;
        const int fd = open_temp(&z.file, &path);
        size_t back = 0;
        fr_format_t fmt = FR_PLAIN;
        const int r = reads_back(path, &z, &back, &fmt);
        if (CASE[k].reads)
            CHECK(r == 0 && back == z.data.n && fmt == CASE[k].read,
                  "%s: the reader reads %zu of %zu bytes (last read %d) as format %d, not %d", what, back, z.data.n,
                  r, (int)fmt, (int)CASE[k].read);
        else
            CHECK(r == -1, "%s: the reader does not fail (%zu bytes read, last read %d)", what, back, r);
        close(fd);
        unlink(path);
        free(path);
        bgzf_free(&z);
    }
    /* A gzip header with another flag than FEXTRA, and one with none. */
    unsigned char g[FR_HDR_PEEK] = {0x1f, 0x8b, 0x08, 0x0c, 0, 0, 0, 0, 0, 0xff, 30, 0};
    CHECK(fr_open_format(g, sizeof g) == FR_GZIP, "FEXTRA with FNAME is not plain gzip");
    g[3] = 0;
    CHECK(fr_open_format(g, sizeof g) == FR_GZIP, "a header with no extra field is not plain gzip");
    CHECK(fr_open_format((const unsigned char *)"@r1\nACGTACGTACGTAC", FR_HDR_PEEK) == FR_PLAIN,
          "FASTQ text is not plain");
}

/* Empty blocks do not advance the decompressed offset. Even before the first
 * locate, long runs must not grow the map in proportion to their block count. */
static void empty_block_runs(void)
{
    for (int empty_only = 0; empty_only <= 1; empty_only++) {
        bgzf_t z;
        bgzf_init(&z);
        for (int run = 0; run < (empty_only ? 1 : 3); run++) {
            for (int i = 0; i < 4096; i++) add_text_block(&z, 0, i % 5, 0);
            if (!empty_only && run < 2) add_text_block(&z, run == 0 ? 7 : 11, X_LONG_BEFORE, 0);
        }
        const char *what = empty_only ? "only empty blocks" : "leading/interior/trailing empty blocks";
        char *path;
        const int fd = open_temp(&z.file, &path);
        bgzf_walk_t *w = bgzf_walk_new(fd);
        g_walk_peak_realloc = 0;
        CHECK(bgzf_walk_to(w, 0) == 0, "%s: walk_to(0) failed", what);
        /* Room for a small map, but not one entry per empty block. */
        CHECK(g_walk_peak_realloc <= 4096, "%s: walk_to(0) requested %zu bytes of bookkeeping", what,
              g_walk_peak_realloc);
        CHECK(bgzf_walk_to(w, UINT64_MAX) == 0, "%s: read-ahead failed", what);
        CHECK(g_walk_peak_realloc <= 4096, "%s: read-ahead requested %zu bytes of bookkeeping", what,
              g_walk_peak_realloc);
        uint64_t c = UINT64_MAX, sk = UINT64_MAX;
        const long first = want_entry(&z, 0);
        CHECK(bgzf_walk_locate(w, 0, &c, &sk) == 0 && c == z.blk[first].coff && sk == 0,
              "%s: read-ahead lost the latest entry at offset 0", what);
        bgzf_walk_free(w);
        walk_matches_file(what, &z, fd, BGZF_WALK_EOF, z.data.n, z.file.n, NULL);

        uint64_t mixed_offs[] = {0, 0, 1, 6, 7, 7, 8, 17, 18, 18, 19};
        uint64_t empty_offs[] = {0, 0, 1};
        uint64_t *offs = empty_only ? empty_offs : mixed_offs;
        const size_t n_offs = empty_only ? sizeof empty_offs / sizeof *empty_offs : sizeof mixed_offs / sizeof *mixed_offs;
        check_offsets(what, &z, fd, offs, n_offs, 0, n_offs);
        size_t got = 0;
        fr_format_t fmt = FR_PLAIN;
        const int r = reads_back(path, &z, &got, &fmt);
        CHECK(r == 0 && got == z.data.n && fmt == FR_BGZF,
              "%s: whole-stream decode failed (%zu bytes, last read %d)", what, got, r);
        close(fd); unlink(path); free(path);

        /* A non-block after trailing empties is still a STOP, not EOF. */
        const size_t stop_c = z.file.n;
        put(&z.file, "@read\nACGT\n+\nIIII\n0123456789", 28);
        const int sfd = open_temp(&z.file, &path);
        walk_matches_file(what, &z, sfd, BGZF_WALK_STOP, z.data.n, stop_c, "bytes that are not a gzip member");
        check_offsets(what, &z, sfd, offs, n_offs, 1, 0);
        close(sfd); unlink(path); free(path);
        bgzf_free(&z);
    }
}

/* ---- read_source's BGZF errors ---------------------------------------------------------- */

static void source_errors(void)
{
    bgzf_t z;
    bgzf_init(&z);
    add_text_block(&z, 1000, X_BC, 0);
    add_text_block(&z, 2000, X_BEFORE, 0);
    add_text_block(&z, 3000, X_BC, 1);
    add_eof_marker(&z);
    char *path;
    const int fd = open_temp(&z.file, &path);
    unsigned char out[8192];
    char err[512];
    long got;

    got = read_one(bgzf_seg(fd, z.blk[0].coff + 1, 0, 10), out, sizeof out, err, sizeof err);
    CHECK(got == -1 && strstr(err, "BGZF segment 1") != NULL && strstr(err, "not a BGZF block") != NULL,
          "an offset inside a block: read %ld, stderr \"%s\"", got, err);
    /* A block with another subfield before BC is one to enter at. */
    got = read_one(bgzf_seg(fd, z.blk[1].coff, 0, 10), out, sizeof out, err, sizeof err);
    CHECK(got == 10 && memcmp(out, z.data.b + z.blk[1].uoff, 10) == 0 && err[0] == '\0',
          "a block with a subfield before BC: read %ld, stderr \"%s\"", got, err);
    /* A plain gzip member (after a block) is not: a reader opened at it is a
     * gzip reader. */
    {
        buf_t g = {0};
        put(&g, z.file.b, z.blk[1].coff);
        unsigned char gz[256];
        const size_t gn = libdeflate_gzip_compress(z.ld, "@r\nACGT\n+\nIIII\n", 15, gz, sizeof gz);
        if (gn == 0) abort();
        put(&g, gz, gn);
        char *gpath;
        const int gfd = open_temp(&g, &gpath);
        got = read_one(bgzf_seg(gfd, z.blk[1].coff, 0, 10), out, sizeof out, err, sizeof err);
        CHECK(got == -1 && strstr(err, "BGZF segment 1") != NULL && strstr(err, "not a BGZF block") != NULL,
              "a plain gzip member: read %ld, stderr \"%s\"", got, err);
        close(gfd);
        unlink(gpath);
        free(gpath);
        free(g.b);
    }
    got = read_one(bgzf_seg(fd, z.blk[2].coff, 2999, 2), out, sizeof out, err, sizeof err);
    CHECK(got == -1 && strstr(err, "ends inside") != NULL && strstr(err, "its bytes") != NULL,
          "a range past the end of the stream: read %ld, stderr \"%s\"", got, err);
    got = read_one(bgzf_seg(fd, z.blk[2].coff, 3001, 1), out, sizeof out, err, sizeof err);
    CHECK(got == -1 && strstr(err, "ends inside") != NULL && strstr(err, "its skip") != NULL,
          "a skip past the end of the stream: read %ld, stderr \"%s\"", got, err);
    got = read_one(bgzf_seg(-3, 0, 0, 10), out, sizeof out, err, sizeof err);
    CHECK(got == -1 && strstr(err, "negative descriptor") != NULL, "a negative descriptor: read %ld, stderr \"%s\"",
          got, err);
    got = read_one(bgzf_seg(fd, UINT64_MAX, 0, 10), out, sizeof out, err, sizeof err);
    CHECK(got == -1 && strstr(err, "offset that does not fit in off_t") != NULL,
          "an offset beyond off_t: read %ld, stderr \"%s\"", got, err);
    got = read_one(bgzf_seg(fd, 123456789, 77, 0), out, sizeof out, err, sizeof err);
    CHECK(got == 0 && err[0] == '\0', "a zero-length segment: read %ld, stderr \"%s\"", got, err);
    /* Decode errors must propagate both while discarding the skip and while
     * serving the segment. Change only the first block's CRC. */
    {
        buf_t bad = {0};
        put(&bad, z.file.b, z.file.n);
        bad.b[z.blk[1].coff - 8] ^= 1;
        char *bad_path;
        const int bad_fd = open_temp(&bad, &bad_path);
        for (int skip = 0; skip <= 1; skip++) {
            const int free0 = lowest_free_fd(bad_fd);
            got = read_one(bgzf_seg(bad_fd, 0, (uint64_t)skip, 10), out, sizeof out, err, sizeof err);
            CHECK(got == -1 && strstr(err, "decoding the BGZF stream of BGZF segment 1") != NULL &&
                      strstr(err, skip ? "(its skip) failed" : "(its bytes) failed") != NULL,
                  "a CRC error in %s: read %ld, stderr \"%s\"", skip ? "the skip" : "the bytes", got, err);
            CHECK(fcntl(bad_fd, F_GETFD) != -1, "a decode error closed the borrowed descriptor");
            CHECK(lowest_free_fd(bad_fd) == free0, "a failed segment left its reader's descriptor open");
        }
        close(bad_fd);
        unlink(bad_path);
        free(bad_path);
        free(bad.b);
    }
    /* A closed borrowed descriptor fails before opening a reader. */
    {
        const int closed_fd = dup(fd);
        if (closed_fd < 0) abort();
        close(closed_fd);
        got = read_one(bgzf_seg(closed_fd, 0, 0, 10), out, sizeof out, err, sizeof err);
        CHECK(got == -1 && strstr(err, "duplicating descriptor") != NULL,
              "a closed descriptor: read %ld, stderr \"%s\"", got, err);
    }
    /* A pipe cannot be positioned at a block; the borrowed end stays open. */
    {
        int pipe_fd[2];
        if (pipe(pipe_fd) != 0) abort();
        got = read_one(bgzf_seg(pipe_fd[0], 0, 0, 10), out, sizeof out, err, sizeof err);
        CHECK(got == -1 && strstr(err, "seeking to its block failed") != NULL,
              "a non-seekable descriptor: read %ld, stderr \"%s\"", got, err);
        CHECK(fcntl(pipe_fd[0], F_GETFD) != -1, "a seek error closed the borrowed descriptor");
        close(pipe_fd[0]);
        close(pipe_fd[1]);
    }
    /* The skip crosses a block with a subfield before BC. */
    got = read_one(bgzf_seg(fd, 0, 1500, 2000), out, sizeof out, err, sizeof err);
    CHECK(got == 2000 && memcmp(out, z.data.b + 1500, 2000) == 0, "a skip across blocks: read %ld, stderr \"%s\"",
          got, err);
    /* A plain file. */
    {
        char *ppath = bwa_test_write_temp("bgzf_walk_plain", "@r\nACGT\n+\nIIII\n", 15);
        const int pfd = open(ppath, O_RDONLY);
        got = read_one(bgzf_seg(pfd, 0, 0, 5), out, sizeof out, err, sizeof err);
        CHECK(got == -1 && strstr(err, "not a BGZF block") != NULL, "a plain file: read %ld, stderr \"%s\"", got, err);
        close(pfd);
        unlink(ppath);
        free(ppath);
    }
    /* Two segments of one source, the second at an earlier block: each opens
     * a reader of its own, with a break between them, and the borrowed
     * descriptor stays open. */
    {
        bgzf_t y;
        bgzf_init(&y);
        add_block(&y, (const unsigned char *)"@a\nAC\n+\nII\n", 12, X_BC, 0);
        add_block(&y, (const unsigned char *)"@b\nGT\n+\nII\n", 12, X_BC, 1);
        char *ypath;
        const int yfd = open_temp(&y.file, &ypath);
        list_t l;
        memset(&l, 0, sizeof l);
        l.seg[0] = bgzf_seg(yfd, y.blk[1].coff, 0, 12);
        l.seg[1] = bgzf_seg(yfd, y.blk[0].coff, 0, 12);
        l.seg[1].input_start = 0;
        for (int i = 0; i < 2; i++) {
            l.seg[i].check_crc = 1;
            l.seg[i].crc = libdeflate_crc32(0, y.data.b + (1 - i) * 12, 12);
        }
        l.n = 2;
        const int free0 = lowest_free_fd(yfd);
        read_source_t *s = read_source_new(list_next, &l);
        char b1[64] = {0}, b2[64] = {0};
        const int r1 = read_source_read(s, b1, 63);
        CHECK(lowest_free_fd(yfd) != free0, "a BGZF segment being read holds no descriptor of its own");
        const int r2 = read_source_read(s, b2, 63);
        CHECK(lowest_free_fd(yfd) == free0, "the first segment's reader was not closed when it was used up");
        const int r3 = read_source_read(s, b2, 63);
        const int r4 = read_source_read(s, b2, 63);
        CHECK(lowest_free_fd(yfd) == free0, "the second segment's reader was not closed when it was used up");
        const int r5 = read_source_read(s, b2, 63);
        read_source_free(s);
        CHECK(lowest_free_fd(yfd) == free0, "the source left a descriptor open");
        CHECK(r1 == 12 && strcmp(b1, "@b\nGT\n+\nII\n") == 0 && r2 == FR_SRC_BREAK && r3 == 12 &&
                  strcmp(b2, "@a\nAC\n+\nII\n") == 0 && r4 == FR_SRC_BREAK && r5 == 0,
              "two segments: %d \"%s\" %d %d \"%s\" %d %d", r1, b1, r2, r3, b2, r4, r5);
        CHECK(fcntl(yfd, F_GETFD) != -1, "the borrowed descriptor was closed");
        close(yfd);
        unlink(ypath);
        free(ypath);
        bgzf_free(&y);
    }
    close(fd);
    unlink(path);
    free(path);
    bgzf_free(&z);
}

/* The batch checksum covers only the served decompressed range, not the
 * skipped prefix or the compressed bytes. Its final bytes never reach the
 * caller on a mismatch, even when earlier reads of the range succeeded. */
static void source_checksums(void)
{
    bgzf_t z;
    bgzf_init(&z);
    add_text_block(&z, 1000, X_BC, 0);
    add_text_block(&z, 2000, X_BC, 1);
    add_eof_marker(&z);
    char *path;
    const int fd = open_temp(&z.file, &path);
    const size_t skip = 733, len = 1800;
    const uint32_t crc = libdeflate_crc32(0, z.data.b + skip, len);
    for (int bad = 0; bad <= 1; bad++) {
        list_t l = {0};
        l.n = 1;
        l.seg[0] = bgzf_seg(fd, 0, skip, len);
        l.seg[0].check_crc = 1;
        l.seg[0].crc = crc ^ (uint32_t)bad;
        read_source_t *s = read_source_new(list_next, &l);
        unsigned char out[1800];
        const off_t mark = capture_mark();
        const int first = read_source_read(s, out, 701);
        const int last = read_source_read(s, out + 701, 1099);
        CHECK(first == 701 && memcmp(out, z.data.b + skip, 701) == 0,
              "a checked BGZF range did not return its prefix");
        if (bad) {
            char err[512];
            captured_since(mark, err, sizeof err);
            CHECK(last == -1 && strstr(err, "the bytes of BGZF segment 1") != NULL &&
                      strstr(err, "are not the ones it was made from (CRC-32") != NULL,
                  "a wrong batch checksum returned its last bytes (%d), stderr \"%s\"", last, err);
            CHECK(read_source_read(s, out, 1) == -1 && l.calls == 1,
                  "a BGZF checksum mismatch did not stay failed");
        } else {
            CHECK(last == 1099 && same_at(out, z.data.b, skip, len),
                  "a matching batch checksum did not return the exact range");
            CHECK(read_source_read(s, out, 1) == FR_SRC_BREAK && read_source_read(s, out, 1) == 0,
                  "a checked BGZF range did not end with a break and EOF");
        }
        read_source_free(s);
        CHECK(fcntl(fd, F_GETFD) != -1, "checking a BGZF range closed the borrowed descriptor");
    }
    /* Empty ranges must still validate CRC-32(empty), without opening a reader. */
    for (int bad = 0; bad <= 1; bad++) {
        rs_segment_t seg = bgzf_seg(fd, 123456789, 77, 0);
        seg.check_crc = 1;
        seg.crc = (uint32_t)bad;
        unsigned char out[1];
        char err[512];
        const long got = read_one(seg, out, sizeof out, err, sizeof err);
        CHECK(bad ? got == -1 && strstr(err, "is empty, but its checksum") != NULL : got == 0 && err[0] == '\0',
              "an empty checked BGZF range: checksum %d, read %ld, stderr \"%s\"", bad, got, err);
    }
    close(fd);
    unlink(path);
    free(path);
    bgzf_free(&z);
}

int main(int argc, char **argv)
{
    const int source_only = argc == 2 && strcmp(argv[1], "--source-only") == 0;
    if (argc != 1 && !source_only) {
        fprintf(stderr, "usage: %s [--source-only]\n", argv[0]);
        return 2;
    }
    if (capture_begin() != 0) return 2;
    if (!source_only) {
        main_files();
        empty_block_runs();
        walk_ends();
        walk_stops_where_reader_leaves_blocks();
        open_format_rule();
    }
    source_errors();
    source_checksums();
    if (!source_only) {
        CHECK(g_bc_later_entry > 0, "no offset was entered at a block with a subfield before BC");
        CHECK(g_nonfirst_entry > 0, "no offset was entered at a block after the first");
    }
    capture_end();
    if (g_fail) {
        fprintf(g_out, "bgzf_block_walk_test: FAILED (%ld checks)\n", g_checks);
        return 1;
    }
    printf("bgzf_block_walk_test: PASS (%ld checks, %ld offsets located, %ld at a block with a subfield before BC)\n",
           g_checks, g_located, g_bc_later_entry);
    return 0;
}
