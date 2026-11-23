#include "fast_reader.h"
#include "stage_prof.h"

/* zlib-ng (native zng_* API) for the streaming plain-gzip inflate path: its
 * SIMD inflate is ~2x zlib's, and it keeps the streaming inflate() model that a
 * FASTQ-scale reader needs (the decompressed stream is far larger than RAM, so a
 * one-shot decompressor like libdeflate cannot be used here). The native API is
 * used (not --zlib-compat) so these symbols never collide with the system zlib
 * that htslib and the legacy gzFile reader still use. libdeflate stays on the
 * bounded, independent BGZF blocks below. */
#include <zlib-ng.h>
#include <libdeflate.h>

#include <errno.h>
#include <pthread.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#define FR_CIN_CAP   (1u << 18)   /* 256 KiB compressed/raw input buffer      */
#define FR_BOUT_CAP  (1u << 16)   /* 64 KiB: max BGZF block uncompressed size */
#define FR_HDR_PEEK  18           /* bytes needed to reach BGZF BSIZE         */

typedef struct fr_pool fr_pool_t;

struct fast_reader {
    int          fd;
    fr_format_t  fmt;

    /* Compressed/raw input buffer; [cin_pos, cin_len) is valid, unconsumed. */
    unsigned char *cin;
    size_t         cin_len, cin_pos, cin_cap;
    int            eof_in;

    /* gzip */
    zng_stream zs;
    int      zs_active;
    int      gz_member_open;   /* a gzip member is mid-decode (set on Z_OK, cleared at Z_STREAM_END) */

    /* bgzf */
    struct libdeflate_decompressor *ld;
    unsigned char *bout;                 /* one decompressed block */
    size_t         bout_len, bout_pos, bout_cap;
    int            done;                 /* bgzf stream exhausted */
    int            err;                  /* bgzf: a read returned -1; every later one does too */

    /* bgzf, parallel: NULL unless fast_reader_set_threads started workers. */
    fr_pool_t     *pool;
};

/* --------------------------------------------------------------------- */

fr_format_t fr_detect(const unsigned char *h, size_t n)
{
    if (n < 2) return FR_PLAIN;                      /* empty / tiny -> plain */
    if (h[0] == 0x1f && h[1] == 0x8b) {              /* gzip family */
        if (n >= FR_HDR_PEEK && h[2] == 0x08 && (h[3] & 0x04)) {  /* deflate + FEXTRA */
            unsigned xlen = (unsigned)h[10] | ((unsigned)h[11] << 8);
            /* BGZF: BC subfield (htslib always writes it first, at offset 12) */
            if (xlen >= 6 && h[12] == 'B' && h[13] == 'C') return FR_BGZF;
        }
        return FR_GZIP;
    }
    if (h[0] == 0x42 && h[1] == 0x5a) return FR_UNSUPPORTED;        /* bzip2 "BZ" */
    if (n >= 4 && h[0] == 0x28 && h[1] == 0xb5 && h[2] == 0x2f && h[3] == 0xfd)
        return FR_UNSUPPORTED;                                     /* zstd */
    if (n >= 6 && h[0] == 0xfd && h[1] == 0x37 && h[2] == 0x7a && h[3] == 0x58 && h[4] == 0x5a)
        return FR_UNSUPPORTED;                                     /* xz */
    return FR_PLAIN;
}

/* Refill the input buffer from fd, preserving unconsumed bytes at the front.
 * Returns 0 on success, -1 on read error. */
static int fr_fill(fast_reader_t *fr)
{
    if (fr->cin_pos > 0) {
        size_t keep = fr->cin_len - fr->cin_pos;
        if (keep > 0) memmove(fr->cin, fr->cin + fr->cin_pos, keep);
        fr->cin_len = keep;
        fr->cin_pos = 0;
    }
    double _t0 = sp_enabled() ? sp_wall() : 0.0;
    while (fr->cin_len < fr->cin_cap && !fr->eof_in) {
        ssize_t r = read(fr->fd, fr->cin + fr->cin_len, fr->cin_cap - fr->cin_len);
        if (r < 0) { if (errno == EINTR) continue; if (sp_enabled()) sp_read_add(SP_READ_DISKWAIT, sp_wall()-_t0); return -1; }
        if (r == 0) { fr->eof_in = 1; break; }
        fr->cin_len += (size_t)r;
        if (sp_enabled()) sp_read_bytes((long)r, 0);   /* fd (on-disk) bytes */
    }
    if (sp_enabled()) sp_read_add(SP_READ_DISKWAIT, sp_wall() - _t0);
    return 0;
}

/* --------------------------------------------------------------------- */

fast_reader_t *fast_reader_dopen(int fd, const char **err)
{
    /* Ownership of fd transfers to the reader at open time (see fast_reader.h),
     * so every error path must close it -- otherwise non-legacy callers leak the
     * descriptor when open fails. */
#define FR_DOPEN_FAIL(msg) do { if (err) *err = (msg); if (fd >= 0) close(fd); return NULL; } while (0)
    unsigned char hdr[FR_HDR_PEEK];
    size_t got = 0;
    while (got < sizeof hdr) {
        ssize_t r = read(fd, hdr + got, sizeof hdr - got);
        if (r < 0) { if (errno == EINTR) continue; FR_DOPEN_FAIL("read failed"); }
        if (r == 0) break;
        got += (size_t)r;
    }

    fr_format_t fmt = fr_detect(hdr, got);
    if (fmt == FR_UNSUPPORTED) {
        FR_DOPEN_FAIL("unsupported compression format; bwa-mem3 supports plain, gzip, and BGZF");
    }

    fast_reader_t *fr = (fast_reader_t *)calloc(1, sizeof *fr);
    if (!fr) FR_DOPEN_FAIL("out of memory");
    fr->fd = fd;
    fr->fmt = fmt;
    fr->cin_cap = FR_CIN_CAP;
    fr->cin = (unsigned char *)malloc(fr->cin_cap);
    if (!fr->cin) { free(fr); FR_DOPEN_FAIL("out of memory"); }

    /* Prime the sniffed header bytes so nothing is lost on non-seekable fds. */
    memcpy(fr->cin, hdr, got);
    fr->cin_len = got;
    fr->cin_pos = 0;

    if (fmt == FR_GZIP) {
        fr->zs.zalloc = Z_NULL; fr->zs.zfree = Z_NULL; fr->zs.opaque = Z_NULL;
        fr->zs.next_in = Z_NULL; fr->zs.avail_in = 0;
        if (zng_inflateInit2(&fr->zs, 15 + 16) != Z_OK) {   /* 15+16 = gzip wrapper */
            free(fr->cin); free(fr); FR_DOPEN_FAIL("inflateInit2 failed");
        }
        fr->zs_active = 1;
    } else if (fmt == FR_BGZF) {
        fr->ld = libdeflate_alloc_decompressor();
        fr->bout_cap = FR_BOUT_CAP;
        fr->bout = (unsigned char *)malloc(fr->bout_cap);
        if (!fr->ld || !fr->bout) {
            if (fr->ld) libdeflate_free_decompressor(fr->ld);
            free(fr->bout); free(fr->cin); free(fr);
            FR_DOPEN_FAIL("out of memory");
        }
    }
#undef FR_DOPEN_FAIL
    return fr;
}

/* --------------------------------------------------------------------- */

static int fr_read_plain(fast_reader_t *fr, unsigned char *buf, int len)
{
    int out = 0;
    if (fr->cin_pos < fr->cin_len) {              /* serve primed/buffered bytes */
        size_t avail = fr->cin_len - fr->cin_pos;
        int take = avail < (size_t)len ? (int)avail : len;
        memcpy(buf, fr->cin + fr->cin_pos, (size_t)take);
        fr->cin_pos += (size_t)take;
        out += take;
    }
    double _t0 = sp_enabled() ? sp_wall() : 0.0;
    while (out < len && !fr->eof_in) {
        ssize_t r = read(fr->fd, buf + out, len - out);
        if (r < 0) { if (errno == EINTR) continue; if (sp_enabled()) sp_read_add(SP_READ_DISKWAIT, sp_wall()-_t0); return -1; }
        if (r == 0) { fr->eof_in = 1; break; }
        out += (int)r;
        if (sp_enabled()) sp_read_bytes((long)r, 0);   /* fd (on-disk) bytes */
    }
    if (sp_enabled()) sp_read_add(SP_READ_DISKWAIT, sp_wall() - _t0);
    return out;
}

static int fr_read_gzip(fast_reader_t *fr, unsigned char *buf, int len)
{
    fr->zs.next_out = buf;
    fr->zs.avail_out = (uInt)len;
    while (fr->zs.avail_out > 0) {
        if (fr->zs.avail_in == 0) {
            if (fr_fill(fr) < 0) return -1;
            if (fr->cin_len - fr->cin_pos == 0) {           /* no more input */
                if (fr->gz_member_open) return -1;          /* member truncated mid-stream */
                break;
            }
            fr->zs.next_in = fr->cin + fr->cin_pos;
            fr->zs.avail_in = (uInt)(fr->cin_len - fr->cin_pos);
        }
        double _td = sp_enabled() ? sp_wall() : 0.0;
        int ret = zng_inflate(&fr->zs, Z_NO_FLUSH);
        if (sp_enabled()) sp_read_add(SP_READ_DECOMPRESS, sp_wall() - _td);
        fr->cin_pos = fr->cin_len - fr->zs.avail_in;       /* track consumed */
        if (ret == Z_STREAM_END) {                          /* member done */
            fr->gz_member_open = 0;
            if (zng_inflateReset(&fr->zs) != Z_OK) return -1;
            if (fr->zs.avail_in == 0 && fr->eof_in) break;  /* nothing follows */
            continue;                                       /* next member */
        }
        if (ret == Z_BUF_ERROR) {                           /* needs more input */
            if (fr->eof_in && fr->zs.avail_in == 0) {
                if (fr->gz_member_open) return -1;              /* truncated: EOF mid-member */
                break;
            }
            continue;
        }
        if (ret != Z_OK) return -1;                         /* hard error */
        fr->gz_member_open = 1;                              /* Z_OK: member mid-decode */
    }
    return len - (int)fr->zs.avail_out;
}

/* Parse the next BGZF block header out of the input buffer, refilling it as
 * needed, and consume the block. Empty (EOF-marker) blocks are returned like
 * any other (isize 0); the caller skips them. Returns 1 with *b filled (the
 * payload pointer is valid until the next fr_fill), 0 at clean EOF, or -1 on a
 * read or format error. */
typedef struct {
    const unsigned char *cdata;
    size_t   cdata_len;
    uint32_t crc, isize;
} fr_bgzf_blk_t;

static int fr_parse_bgzf_block(fast_reader_t *fr, fr_bgzf_blk_t *b)
{
    if (fr_fill(fr) < 0) return -1;
    size_t avail = fr->cin_len - fr->cin_pos;
    if (avail == 0) return 0;                            /* clean EOF */
    if (avail < FR_HDR_PEEK) return -1;                  /* truncated header */

    const unsigned char *p = fr->cin + fr->cin_pos;
    if (!(p[0] == 0x1f && p[1] == 0x8b && p[2] == 0x08 && (p[3] & 0x04))) return -1;

    unsigned xlen = (unsigned)p[10] | ((unsigned)p[11] << 8);
    unsigned end = 12 + xlen;
    /* xlen is attacker-controlled (up to 65535); the extra field must lie
     * entirely within the bytes actually read, or the scan below could
     * over-read past `avail` into uninitialized / out-of-bounds memory. */
    if (end > avail) return -1;                          /* extra field overruns input */
    unsigned bsize = 0; int found = 0;
    unsigned off = 12;
    while (off + 4 <= end) {                             /* scan extra for BC */
        unsigned slen = (unsigned)p[off + 2] | ((unsigned)p[off + 3] << 8);
        /* The BC subfield carries a 2-byte payload at p[off+4..off+5];
         * confirm those bytes are within the extra field before reading. */
        if (p[off] == 'B' && p[off + 1] == 'C' && slen == 2 && off + 6 <= end) {
            bsize = (unsigned)p[off + 4] | ((unsigned)p[off + 5] << 8);
            found = 1; break;
        }
        off += 4 + slen;
    }
    if (!found) return -1;

    size_t block_len = (size_t)bsize + 1;
    if (block_len < (size_t)(12 + xlen + 8)) return -1;  /* malformed */
    if (avail < block_len) return -1;                    /* truncated block */

    size_t cdata_off = 12 + xlen;
    b->cdata     = p + cdata_off;
    b->cdata_len = block_len - cdata_off - 8;
    b->crc   = (uint32_t)p[block_len - 8]        | ((uint32_t)p[block_len - 7] << 8) |
               ((uint32_t)p[block_len - 6] << 16) | ((uint32_t)p[block_len - 5] << 24);
    b->isize = (uint32_t)p[block_len - 4]        | ((uint32_t)p[block_len - 3] << 8) |
               ((uint32_t)p[block_len - 2] << 16) | ((uint32_t)p[block_len - 1] << 24);

    fr->cin_pos += block_len;                            /* consume the block */
    return 1;
}

/* Inflate one BGZF payload into `to` (isize bytes) and check its CRC. Returns
 * 0 on success, -1 on a decode error or a size or CRC mismatch. */
static int fr_inflate_block(struct libdeflate_decompressor *ld, const unsigned char *cdata,
                            size_t cdata_len, unsigned char *to, uint32_t isize, uint32_t crc)
{
    size_t actual = 0;
    enum libdeflate_result r =
        libdeflate_deflate_decompress(ld, cdata, cdata_len, to, isize, &actual);
    if (r != LIBDEFLATE_SUCCESS || actual != isize) return -1;
    if (libdeflate_crc32(0, to, isize) != crc) return -1;
    return 0;
}

/* Decode the next BGZF block, skipping empty (EOF-marker) blocks and stopping
 * at clean EOF. A block that fits in the caller's remaining space (dst_cap
 * bytes at dst) is decoded straight into it, and *direct is set to its size;
 * any other block is decoded into fr->bout, for fr_read_bgzf to copy out in
 * pieces, and *direct stays 0. Either way the block is the same bytes, checked
 * against the same CRC. Returns 0 on success/EOF (fr->done set on EOF), -1 on a
 * decode/format error. */
static int fr_next_bgzf_block(fast_reader_t *fr, unsigned char *dst, size_t dst_cap, size_t *direct)
{
    *direct = 0;
    for (;;) {
        fr->bout_len = fr->bout_pos = 0;
        fr_bgzf_blk_t b;
        int pr = fr_parse_bgzf_block(fr, &b);
        if (pr < 0) return -1;
        if (pr == 0) { fr->done = 1; return 0; }             /* clean EOF */

        if (b.isize == 0) continue;                          /* EOF marker / empty block */
        if (b.isize > fr->bout_cap) return -1;               /* >64 KiB: not BGZF */

        unsigned char *to = b.isize <= dst_cap ? dst : fr->bout;
        double _td = sp_enabled() ? sp_wall() : 0.0;
        int dr = fr_inflate_block(fr->ld, b.cdata, b.cdata_len, to, b.isize, b.crc);
        if (sp_enabled()) sp_read_add(SP_READ_DECOMPRESS, sp_wall() - _td);
        if (dr < 0) return -1;

        if (to == dst) *direct = b.isize;     /* fr->bout stays empty */
        else           fr->bout_len = b.isize;
        fr->bout_pos = 0;
        if (sp_enabled()) sp_read_bytes(0, 1);   /* one decoded BGZF block */
        return 0;
    }
}

/* ---------------------------------------------------------------------
 * Parallel BGZF decode.
 *
 * BGZF blocks are independent deflate streams, so they can be inflated in any
 * order as long as they are handed out in file order. The thread that calls
 * fast_reader_read stays the only one that touches the fd and the input
 * buffer: it parses block headers, copies each block's payload into the next
 * free slot of a fixed ring, and takes decoded blocks back from the ring's head
 * in order. Worker threads inflate the queued slots between them. When the
 * head slot has not been picked up yet, the reading thread inflates it itself
 * rather than wait.
 *
 * Output and errors match the serial path exactly. The bytes are the same
 * blocks, inflated by the same libdeflate call and checked against the same
 * CRC, copied out in order. An error belongs to a position in the stream: a
 * header, read or format error ends the queue after the blocks before it, and a
 * decode or CRC error marks its own slot, so fast_reader_read returns -1 on the
 * same call the serial path would, after the same bytes. Errors are sticky
 * on both paths: every later call returns -1 too (fr->err).
 *
 * Memory is bounded by the ring: nslots x (64 KiB payload + 64 KiB output).
 *
 * --profile: bgzf_blocks counts a block when it is handed out (made current),
 * as the serial path counts it when decoded, so a block queued but never
 * delivered (after an error) is not counted. read_decompress is the reading
 * thread's own inflate plus its wait for a worker; the workers' inflate time
 * runs beside the read and is not counted.
 *
 * htslib's multi-threaded BGZF reader (bgzf_mt, already linked for the BAM
 * writer) is not used here, for three reasons. fast_reader has already read
 * the sniffed header bytes from the fd, and a pipe cannot be re-read, so
 * htslib would need a stream that replays them first. Its errors surface at
 * its own buffering's position, not on the call the serial reader returns -1,
 * which this pool matches exactly. And it returns bytes through its own
 * buffer, one more copy than decoding into the slot the caller copies from.
 *
 * htslib's general thread pool (hts_tpool, with an ordered result queue) is
 * not used either. The reader is built and tested without htslib: the
 * standalone reader tests (fast_reader_selftest, fr_fastq_diff_test, the
 * bseq_read_*_test programs) link zlib, zlib-ng and libdeflate only. And the
 * pool has the reading thread inflate the head block itself while it waits,
 * which a submit-and-collect queue does not express. Whether hts_tpool would
 * match this pool's throughput and its error position was not measured.
 * ------------------------------------------------------------------- */

enum { FR_SLOT_QUEUED = 0, FR_SLOT_BUSY, FR_SLOT_DONE, FR_SLOT_FAILED };

typedef struct {
    unsigned char *cbuf;      /* deflate payload, cdata_len <= 64 KiB  */
    unsigned char *obuf;      /* inflated block, isize <= 64 KiB       */
    size_t         clen;
    uint32_t       isize, crc;
    int            state;     /* FR_SLOT_*; guarded by the pool mutex  */
} fr_slot_t;

struct fr_pool {
    pthread_mutex_t mu;
    pthread_cond_t  work_cv;  /* workers: a slot was queued, or stop    */
    pthread_cond_t  done_cv;  /* reader: a slot finished                */
    fr_slot_t      *slots;
    unsigned        nslots;
    /* Sequence numbers (slot = seq % nslots). [head, claim) are being or
     * have been inflated; [claim, tail) are queued. Only the reading thread
     * moves head and tail; claim moves under the mutex. */
    uint64_t        head, claim, tail;
    int             end;      /* the queue is closed after tail: 1 EOF, -1 error */
    int             stop;
    int             idle;     /* workers blocked on work_cv              */
    int             waiting;  /* the reader is blocked on done_cv        */
    int             nworkers;
    pthread_t      *tids;
    struct libdeflate_decompressor **lds;   /* one per worker */
    /* The head block being copied out; cur_pos/cur_len into its obuf. */
    int             cur_live;
    size_t          cur_pos, cur_len;
};

/* Inflate a slot's block. Returns its new state, FR_SLOT_DONE or
 * FR_SLOT_FAILED, for the caller to store (under the mutex where a worker
 * could be reading it). */
static int fr_slot_inflate(struct libdeflate_decompressor *ld, const fr_slot_t *sl)
{
    return fr_inflate_block(ld, sl->cbuf, sl->clen, sl->obuf, sl->isize, sl->crc) == 0
               ? FR_SLOT_DONE : FR_SLOT_FAILED;
}

typedef struct { fr_pool_t *pool; int id; } fr_worker_arg_t;

static void *fr_pool_worker(void *arg_)
{
    fr_worker_arg_t *arg = (fr_worker_arg_t *)arg_;
    fr_pool_t *pl = arg->pool;
    struct libdeflate_decompressor *ld = pl->lds[arg->id];
    free(arg);
    pthread_mutex_lock(&pl->mu);
    for (;;) {
        while (!pl->stop && pl->claim == pl->tail) {
            pl->idle++;
            pthread_cond_wait(&pl->work_cv, &pl->mu);
            pl->idle--;
        }
        if (pl->stop) break;
        fr_slot_t *sl = &pl->slots[pl->claim % pl->nslots];
        pl->claim++;
        sl->state = FR_SLOT_BUSY;
        pthread_mutex_unlock(&pl->mu);
        int st = fr_slot_inflate(ld, sl);
        pthread_mutex_lock(&pl->mu);
        sl->state = st;
        if (pl->waiting) pthread_cond_signal(&pl->done_cv);
    }
    pthread_mutex_unlock(&pl->mu);
    return NULL;
}

static void fr_pool_free(fr_pool_t *pl)
{
    if (!pl) return;
    if (pl->tids) {
        pthread_mutex_lock(&pl->mu);
        pl->stop = 1;
        pthread_cond_broadcast(&pl->work_cv);
        pthread_mutex_unlock(&pl->mu);
        for (int i = 0; i < pl->nworkers; i++) pthread_join(pl->tids[i], NULL);
    }
    if (pl->lds)
        for (int i = 0; i < pl->nworkers; i++)
            if (pl->lds[i]) libdeflate_free_decompressor(pl->lds[i]);
    if (pl->slots)
        for (unsigned i = 0; i < pl->nslots; i++) { free(pl->slots[i].cbuf); free(pl->slots[i].obuf); }
    pthread_cond_destroy(&pl->work_cv);
    pthread_cond_destroy(&pl->done_cv);
    pthread_mutex_destroy(&pl->mu);
    free(pl->slots); free(pl->lds); free(pl->tids);
    free(pl);
}

/* Make the blocks parsed since the last call visible to the workers, waking
 * as many idle ones as there are new blocks. */
static void fr_pool_publish(fr_pool_t *pl, uint64_t new_tail, int end)
{
    pthread_mutex_lock(&pl->mu);
    uint64_t added = new_tail - pl->tail;
    pl->tail = new_tail;
    if (end) pl->end = end;
    if (added >= (uint64_t)pl->idle) {
        if (pl->idle > 0) pthread_cond_broadcast(&pl->work_cv);
    } else {
        for (uint64_t i = 0; i < added; i++) pthread_cond_signal(&pl->work_cv);
    }
    pthread_mutex_unlock(&pl->mu);
}

/* Queue blocks until the ring is full or the stream ends. Runs on the reading
 * thread only. Blocks are published in groups of up to 8 (one lock round
 * trip each), so the workers start on the first ones while later ones are
 * still being parsed. */
static void fr_pool_fill(fast_reader_t *fr)
{
    fr_pool_t *pl = fr->pool;
    if (pl->end) return;
    uint64_t tail = pl->tail;                           /* only this thread moves tail */
    unsigned batch = 0;
    while (tail - pl->head < pl->nslots) {
        fr_bgzf_blk_t b;
        int pr = fr_parse_bgzf_block(fr, &b);
        int end = 0;
        if (pr < 0) end = -1;
        else if (pr == 0) end = 1;                      /* clean EOF */
        else if (b.isize == 0) continue;                /* EOF marker / empty block */
        else if (b.isize > FR_BOUT_CAP) end = -1;       /* >64 KiB: not BGZF */
        if (end) { fr_pool_publish(pl, tail, end); return; }
        fr_slot_t *sl = &pl->slots[tail % pl->nslots];
        /* cdata_len < block_len <= 65536 = the slot's payload capacity. The
         * slot is free (consumed, past head), so no worker can be reading it. */
        memcpy(sl->cbuf, b.cdata, b.cdata_len);
        sl->clen  = b.cdata_len;
        sl->isize = b.isize;
        sl->crc   = b.crc;
        sl->state = FR_SLOT_QUEUED;
        tail++;
        if (++batch == 8) { fr_pool_publish(pl, tail, 0); batch = 0; }
    }
    if (batch) fr_pool_publish(pl, tail, 0);
}

/* Make the head slot's block current: inflate it here if no worker has taken
 * it, else wait for it. Returns 1 with the block current, 0 at clean EOF, -1
 * on an error at this point of the stream. */
static int fr_pool_take(fast_reader_t *fr)
{
    fr_pool_t *pl = fr->pool;
    fr_pool_fill(fr);
    pthread_mutex_lock(&pl->mu);
    if (pl->head == pl->tail) {
        int end = pl->end;
        pthread_mutex_unlock(&pl->mu);
        return end < 0 ? -1 : 0;
    }
    fr_slot_t *sl = &pl->slots[pl->head % pl->nslots];
    double _td = sp_enabled() ? sp_wall() : 0.0;
    if (pl->claim == pl->head) {                        /* not picked up yet */
        pl->claim++;
        sl->state = FR_SLOT_BUSY;
        pthread_mutex_unlock(&pl->mu);
        sl->state = fr_slot_inflate(fr->ld, sl);
    } else {
        /* A worker has it. Rather than wait, inflate the next queued block,
         * if there is one; wait only when every queued block is taken. */
        while (sl->state == FR_SLOT_BUSY) {
            if (pl->claim < pl->tail) {
                fr_slot_t *o = &pl->slots[pl->claim % pl->nslots];
                pl->claim++;
                o->state = FR_SLOT_BUSY;
                pthread_mutex_unlock(&pl->mu);
                int st = fr_slot_inflate(fr->ld, o);
                pthread_mutex_lock(&pl->mu);
                o->state = st;
                continue;
            }
            pl->waiting = 1;
            pthread_cond_wait(&pl->done_cv, &pl->mu);
            pl->waiting = 0;
        }
        pthread_mutex_unlock(&pl->mu);
    }
    if (sp_enabled()) sp_read_add(SP_READ_DECOMPRESS, sp_wall() - _td);
    if (sl->state != FR_SLOT_DONE) return -1;
    if (sp_enabled()) sp_read_bytes(0, 1);              /* one BGZF block handed out */
    pl->cur_live = 1;
    pl->cur_pos  = 0;
    pl->cur_len  = sl->isize;
    return 1;
}

static int fr_read_bgzf_mt(fast_reader_t *fr, unsigned char *buf, int len)
{
    fr_pool_t *pl = fr->pool;
    if (fr->err) return -1;
    int out = 0;
    while (out < len) {
        if (pl->cur_live) {
            fr_slot_t *sl = &pl->slots[pl->head % pl->nslots];
            size_t avail = pl->cur_len - pl->cur_pos;
            int take = avail < (size_t)(len - out) ? (int)avail : (len - out);
            memcpy(buf + out, sl->obuf + pl->cur_pos, (size_t)take);
            pl->cur_pos += (size_t)take;
            out += take;
            if (pl->cur_pos == pl->cur_len) { pl->cur_live = 0; pl->head++; }   /* free the slot */
            continue;
        }
        int r = fr_pool_take(fr);
        if (r < 0) { fr->err = 1; return -1; }
        if (r == 0) break;
    }
    return out;
}

static int fr_read_bgzf(fast_reader_t *fr, unsigned char *buf, int len)
{
    if (fr->err) return -1;
    int out = 0;
    while (out < len) {
        if (fr->bout_pos < fr->bout_len) {
            size_t avail = fr->bout_len - fr->bout_pos;
            int take = avail < (size_t)(len - out) ? (int)avail : (len - out);
            memcpy(buf + out, fr->bout + fr->bout_pos, (size_t)take);
            fr->bout_pos += (size_t)take;
            out += take;
            continue;
        }
        if (fr->done) break;
        size_t direct = 0;
        if (fr_next_bgzf_block(fr, buf + out, (size_t)(len - out), &direct) < 0) { fr->err = 1; return -1; }
        out += (int)direct;   /* a block decoded in place; else it waits in fr->bout */
        if (fr->bout_len == 0 && fr->done) break;
    }
    return out;
}

int fast_reader_read(fast_reader_t *fr, void *buf, int len)
{
    if (len <= 0) return 0;
    switch (fr->fmt) {
        case FR_PLAIN: return fr_read_plain(fr, (unsigned char *)buf, len);
        case FR_GZIP:  return fr_read_gzip(fr, (unsigned char *)buf, len);
        case FR_BGZF:  return fr->pool ? fr_read_bgzf_mt(fr, (unsigned char *)buf, len)
                                       : fr_read_bgzf(fr, (unsigned char *)buf, len);
        default:       return -1;
    }
}

fr_format_t fast_reader_format(const fast_reader_t *fr) { return fr->fmt; }

int fast_reader_set_threads(fast_reader_t *fr, int n)
{
    if (fr->fmt != FR_BGZF || fr->pool || n <= 0) return 0;
    /* At the end of the stream, after an error, or with a block partly
     * delivered, stay serial (fast_reader.h). */
    if (fr->done || fr->err || fr->bout_pos < fr->bout_len) return 0;
    if (n > FAST_READER_MAX_THREADS) n = FAST_READER_MAX_THREADS;
    fr_pool_t *pl = (fr_pool_t *)calloc(1, sizeof *pl);
    if (!pl) return 0;
    pthread_mutex_init(&pl->mu, NULL);
    pthread_cond_init(&pl->work_cv, NULL);
    pthread_cond_init(&pl->done_cv, NULL);
    /* Enough queued blocks to keep every worker busy while the reader parses
     * the bytes of one fr_fastq refill (up to 1 MiB, 16 blocks) between calls. */
    pl->nslots = (unsigned)(8 * n < 32 ? 32 : 8 * n);
    if (pl->nslots > 256) pl->nslots = 256;
    pl->slots = (fr_slot_t *)calloc(pl->nslots, sizeof *pl->slots);
    pl->lds   = (struct libdeflate_decompressor **)calloc((size_t)n, sizeof *pl->lds);
    pl->tids  = NULL;
    int ok = pl->slots && pl->lds;
    for (unsigned i = 0; ok && i < pl->nslots; i++) {
        pl->slots[i].cbuf = (unsigned char *)malloc(FR_BOUT_CAP);
        pl->slots[i].obuf = (unsigned char *)malloc(FR_BOUT_CAP);
        ok = pl->slots[i].cbuf && pl->slots[i].obuf;
    }
    pl->nworkers = n;
    for (int i = 0; ok && i < n; i++) ok = (pl->lds[i] = libdeflate_alloc_decompressor()) != NULL;
    if (ok) ok = (pl->tids = (pthread_t *)calloc((size_t)n, sizeof *pl->tids)) != NULL;
    if (!ok) { fr_pool_free(pl); return 0; }
    int started = 0;
    for (; started < n; started++) {
        fr_worker_arg_t *a = (fr_worker_arg_t *)malloc(sizeof *a);
        if (!a) break;
        a->pool = pl; a->id = started;
        if (pthread_create(&pl->tids[started], NULL, fr_pool_worker, a) != 0) { free(a); break; }
    }
    if (started == 0) {                 /* no thread: stay on the serial path */
        free(pl->tids); pl->tids = NULL;
        fr_pool_free(pl);
        return 0;
    }
    /* Free the decompressors of workers that never started; join only those that did. */
    for (int i = started; i < n; i++) { libdeflate_free_decompressor(pl->lds[i]); pl->lds[i] = NULL; }
    pl->nworkers = started;
    fr->pool = pl;
    return started;
}

void fast_reader_close(fast_reader_t *fr)
{
    if (!fr) return;
    fr_pool_free(fr->pool);
    if (fr->zs_active) zng_inflateEnd(&fr->zs);
    if (fr->ld) libdeflate_free_decompressor(fr->ld);
    free(fr->bout);
    free(fr->cin);
    if (fr->fd >= 0) close(fr->fd);
    free(fr);
}
