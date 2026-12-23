/* bgzf_block_walk: map decompressed offsets of a BGZF file to blocks. See
 * bgzf_block_walk.h for the contract. */
#include "bgzf_block_walk.h"

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "fast_reader.h"

#define BW_HDR      FR_HDR_PEEK         /* bytes a reader sniffs at open, and the shortest block header */
#define BW_XLEN_MAX 65535u
#define BW_ISIZE_MAX FR_BGZF_ISIZE_MAX  /* a larger block is not BGZF to the reader */

_Static_assert(sizeof(off_t) == sizeof(int64_t), "bgzf_block_walk needs a 64-bit off_t");

typedef struct {
    uint64_t coff, uoff;
} bw_entry_t;

struct bgzf_walk {
    int fd;
    bgzf_walk_state_t state;
    const char *why;          /* STOP, ERROR: the reason */
    const char *err;          /* the reason for the last -1 */
    uint64_t coff, uoff;      /* the next block to walk */
    /* The first bytes of the block at coff, read with the previous block's
     * trailer (have_hdr), so a block usually costs one pread. */
    unsigned char hdr[BW_HDR];
    size_t hdr_n;
    int have_hdr;
    unsigned char *xbuf;      /* a header with a long extra field */
    /* Entry points walked and not yet left behind by a locate: [head, n). */
    bw_entry_t *ent;
    size_t head, n, cap;
    uint64_t last_q;          /* the last offset located */
    int queried;
};

bgzf_walk_t *bgzf_walk_new(int fd)
{
    bgzf_walk_t *w = (bgzf_walk_t *)calloc(1, sizeof(*w));
    if (w == NULL) {
        fprintf(stderr, "ERROR: bgzf_walk_new: out of memory\n");
        abort();
    }
    w->fd = fd;
    w->state = BGZF_WALK_MORE;
    return w;
}

void bgzf_walk_free(bgzf_walk_t *w)
{
    if (w == NULL) return;
    free(w->xbuf);
    free(w->ent);
    free(w);
}

/* pread until `n` bytes or the end of the file. Returns the bytes read, or -1
 * (errno set) on an error. */
static ssize_t bw_pread(int fd, unsigned char *buf, size_t n, uint64_t off)
{
    size_t done = 0;
    while (done < n) {
        if (off + done > (uint64_t)INT64_MAX) {
            errno = EOVERFLOW;
            return -1;
        }
        const ssize_t got = pread(fd, buf + done, n - done, (off_t)(off + done));
        if (got < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        if (got == 0) break;
        done += (size_t)got;
    }
    return (ssize_t)done;
}

static void bw_stop(bgzf_walk_t *w, const char *why)
{
    w->state = BGZF_WALK_STOP;
    w->why = why;
}

static void bw_error(bgzf_walk_t *w)
{
    w->state = BGZF_WALK_ERROR;
    w->why = strerror(errno);
    w->err = w->why;
}

static void bw_push(bgzf_walk_t *w, uint64_t coff, uint64_t uoff)
{
    /* Only the last block at a decompressed offset can be selected by locate. */
    if (w->n > w->head && w->ent[w->n - 1].uoff == uoff) {
        w->ent[w->n - 1].coff = coff;
        return;
    }
    if (w->head > 0 && w->head * 2 >= w->n) {   /* drop the entries left behind */
        memmove(w->ent, w->ent + w->head, (w->n - w->head) * sizeof(*w->ent));
        w->n -= w->head;
        w->head = 0;
    }
    if (w->n == w->cap) {
        const size_t c = w->cap > 0 ? w->cap * 2 : 64;
        bw_entry_t *e = (bw_entry_t *)realloc(w->ent, c * sizeof(*e));
        if (e == NULL) {
            fprintf(stderr, "ERROR: bgzf_walk: out of memory\n");
            abort();
        }
        w->ent = e;
        w->cap = c;
    }
    w->ent[w->n].coff = coff;
    w->ent[w->n].uoff = uoff;
    w->n++;
}

/* Why the walk stops at a member fr_bgzf_header does not take for a block. */
static const char *bw_why(fr_bgzf_hdr_t h)
{
    switch (h) {
    case FR_BH_NOT_GZIP: return "bytes that are not a gzip member";
    case FR_BH_NOT_DEFLATE: return "a gzip member whose compression method is not deflate";
    case FR_BH_FLAGS: return "a gzip member with header flags other than FEXTRA";
    case FR_BH_SUBFIELDS: return "a gzip member whose extra field is not a list of whole subfields";
    case FR_BH_BSIZE: return "a BGZF block whose size does not cover its header and trailer";
    default: return "a gzip member that is not a BGZF block";   /* no extra field or BC subfield */
    }
}

/* Walk the block at w->coff. Whether the member there is a block is
 * fr_bgzf_header's answer, the one the reader's block parser acts on
 * (fr_try_bgzf_block in fast_reader.c), so the walk stops exactly where a
 * reader hands the stream to its gzip decoder or fails. The checks made here
 * are the ones that need the file: the block lies in it, and its ISIZE is one
 * the reader decodes. */
static void bw_step(bgzf_walk_t *w)
{
    if (!w->have_hdr) {
        const ssize_t got = bw_pread(w->fd, w->hdr, BW_HDR, w->coff);
        if (got < 0) {
            bw_error(w);
            return;
        }
        w->hdr_n = (size_t)got;
    }
    w->have_hdr = 0;
    if (w->hdr_n == 0) {
        w->state = BGZF_WALK_EOF;
        return;
    }
    if (w->hdr_n < BW_HDR) {
        bw_stop(w, "the file ends inside a block header");
        return;
    }
    const unsigned char *p = w->hdr;
    unsigned xlen = 0, bsize = 0;
    fr_bgzf_hdr_t h = fr_bgzf_header(p, BW_HDR, &xlen, &bsize);
    if (h == FR_BH_SHORT) {   /* the extra field runs past the bytes read */
        const unsigned end = 12 + xlen;
        if (w->xbuf == NULL) {
            w->xbuf = (unsigned char *)malloc(12 + BW_XLEN_MAX);
            if (w->xbuf == NULL) {
                fprintf(stderr, "ERROR: bgzf_walk: out of memory\n");
                abort();
            }
        }
        memcpy(w->xbuf, w->hdr, BW_HDR);
        const ssize_t got = bw_pread(w->fd, w->xbuf + BW_HDR, end - BW_HDR, w->coff + BW_HDR);
        if (got < 0) {
            bw_error(w);
            return;
        }
        if ((size_t)got < end - BW_HDR) {
            bw_stop(w, "the file ends inside a block header");
            return;
        }
        p = w->xbuf;
        h = fr_bgzf_header(p, end, &xlen, &bsize);
    }
    if (h != FR_BH_BLOCK) {
        bw_stop(w, bw_why(h));
        return;
    }
    const uint64_t block_len = (uint64_t)bsize + 1;
    /* The block's ISIZE (its last 4 bytes) and the next block's header. */
    unsigned char tail[4 + BW_HDR];
    const ssize_t got = bw_pread(w->fd, tail, sizeof(tail), w->coff + block_len - 4);
    if (got < 0) {
        bw_error(w);
        return;
    }
    if (got < 4) {
        bw_stop(w, "the file ends inside a block");
        return;
    }
    const uint32_t isize = (uint32_t)tail[0] | ((uint32_t)tail[1] << 8) | ((uint32_t)tail[2] << 16) |
                           ((uint32_t)tail[3] << 24);
    if (isize > BW_ISIZE_MAX) {
        bw_stop(w, "a block of more than 64 KiB");
        return;
    }
    /* An entry point when a reader opened here starts as BGZF, which
     * fr_open_format says of every block's first BW_HDR bytes. */
    if (fr_open_format(w->hdr, BW_HDR) == FR_BGZF) bw_push(w, w->coff, w->uoff);
    w->coff += block_len;
    w->uoff += isize;
    memcpy(w->hdr, tail + 4, (size_t)got - 4);
    w->hdr_n = (size_t)got - 4;
    w->have_hdr = 1;
}

int bgzf_walk_to(bgzf_walk_t *w, uint64_t uoff)
{
    while (w->state == BGZF_WALK_MORE && w->uoff <= uoff) bw_step(w);
    if (w->state != BGZF_WALK_ERROR) return 0;
    w->err = w->why;   /* the read that failed, not a later call's own error */
    return -1;
}

bgzf_walk_state_t bgzf_walk_state(const bgzf_walk_t *w, uint64_t *uoff, uint64_t *coff, const char **why)
{
    if (uoff != NULL) *uoff = w->uoff;
    if (coff != NULL) *coff = w->coff;
    if (why != NULL) *why = (w->state == BGZF_WALK_STOP || w->state == BGZF_WALK_ERROR) ? w->why : NULL;
    return w->state;
}

const char *bgzf_walk_error(const bgzf_walk_t *w)
{
    return w->err;
}

int bgzf_walk_locate(bgzf_walk_t *w, uint64_t uoff, uint64_t *coff, uint64_t *skip)
{
    if (w->queried && uoff < w->last_q) {
        w->err = "an offset below an earlier one";
        return -1;
    }
    w->queried = 1;
    w->last_q = uoff;
    if (bgzf_walk_to(w, uoff) != 0) return -1;
    if (w->state == BGZF_WALK_STOP && uoff >= w->uoff) return 1;
    if (w->state == BGZF_WALK_EOF && uoff > w->uoff) {
        w->err = "an offset past the end of the stream";
        return -1;
    }
    while (w->n - w->head >= 2 && w->ent[w->head + 1].uoff <= uoff) w->head++;
    if (w->n == w->head || w->ent[w->head].uoff > uoff) {
        w->err = "no block at or before the offset that a reader can be opened at";
        return -1;
    }
    *coff = w->ent[w->head].coff;
    *skip = uoff - w->ent[w->head].uoff;
    return 0;
}
