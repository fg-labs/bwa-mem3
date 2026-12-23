/* read_source: an fr_src_read_f that serves a queue of segments. See
 * read_source.h for the contract. */
#include "read_source.h"

#include <errno.h>
#include <libdeflate.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* Largest single pread: a copy of IO_MAX_ONCE in io_utils.h (keep the two in
 * step), which is C++ and so not usable here. macOS rejects a pread of more
 * than INT_MAX bytes outright; the parser asks for at most 1 MiB at a time, so
 * this clamp is defence in depth for a larger request, not a bound the offset
 * arithmetic relies on (rs_take bounds that). */
#define RS_IO_MAX_ONCE ((size_t)1 << 30)

/* A file range is checked against INT64_MAX when its segment is taken, which
 * is the largest off_t only if off_t has 64 bits. */
_Static_assert(sizeof(off_t) == sizeof(int64_t), "read_source needs a 64-bit off_t");

struct read_source {
    rs_next_f next;
    void *ctx;
    rs_segment_t seg;   /* the current segment, when have_seg */
    uint64_t pos;       /* bytes of it served so far */
    uint32_t crc;       /* CRC-32 of those bytes, when the segment is checked */
    uint64_t nseg;      /* segments taken (RS_SEG_END not counted): the current one's number, from 1 */
    uint64_t end_seg;   /* the number of the segment marked input_end once it is taken, else 0 */
    int have_seg;
    int at_head;        /* the segment follows a break and no byte but '\n' or '\r' of it
                         * has been served yet: its first other byte must start a header */
    int started;        /* a segment other than RS_SEG_END has been taken */
    int ended;          /* next gave RS_SEG_END */
    int failed;         /* sticky error */
};

read_source_t *read_source_new(rs_next_f next, void *ctx)
{
    if (next == NULL) {
        fprintf(stderr, "ERROR: read_source_new: the next-segment callback is NULL\n");
        abort();
    }
    read_source_t *s = (read_source_t *)calloc(1, sizeof(*s));
    if (s == NULL) {
        fprintf(stderr, "ERROR: read_source_new: out of memory\n");
        abort();
    }
    s->next = next;
    s->ctx = ctx;
    return s;
}

static void rs_release(read_source_t *s)
{
    if (s->have_seg && s->seg.kind == RS_SEG_MEM && s->seg.free_buf != NULL) s->seg.free_buf(s->seg.buf_ctx);
    s->have_seg = 0;
}

static int rs_fail(read_source_t *s, const char *fmt, ...) __attribute__((format(printf, 2, 3)));
static int rs_fail(read_source_t *s, const char *fmt, ...)
{
    char msg[512];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    fprintf(stderr, "ERROR: read_source: %s\n", msg);
    s->failed = 1;
    return -1;
}

/* The current segment, for a message: its number, kind and range. */
static const char *rs_where(const read_source_t *s, char *out, size_t cap)
{
    if (s->seg.kind == RS_SEG_FILE_PLAIN)
        snprintf(out, cap, "file segment %llu (%llu bytes at offset %llu)", (unsigned long long)s->nseg,
                 (unsigned long long)s->seg.len, (unsigned long long)s->seg.offset);
    else
        snprintf(out, cap, "memory segment %llu (%llu bytes)", (unsigned long long)s->nseg,
                 (unsigned long long)s->seg.len);
    return out;
}

/* Take the next segment from the callback and check it. Returns 1 with a new
 * current segment, 0 at RS_SEG_END, or -1 (failed). A malformed segment is
 * still taken, so that read_source_free releases its buffer when it is a
 * memory segment (free_buf belongs to RS_SEG_MEM only). */
static int rs_take(read_source_t *s)
{
    rs_segment_t seg;
    memset(&seg, 0, sizeof seg);
    if (s->next(s->ctx, &seg) != 0)
        return rs_fail(s, "the next-segment callback failed (asked for segment %llu)",
                       (unsigned long long)s->nseg + 1);
    if (seg.kind == RS_SEG_END) {
        s->ended = 1;
        return 0;
    }
    s->seg = seg;
    s->have_seg = 1;
    s->pos = 0;
    s->nseg++;
    char where[128];
    if (seg.kind == RS_SEG_MEM) {
        if (seg.buf == NULL && seg.len > 0)
            return rs_fail(s, "%s has a length but no buffer", rs_where(s, where, sizeof where));
    } else if (seg.kind == RS_SEG_FILE_PLAIN) {
        if (seg.fd < 0)
            return rs_fail(s, "%s has a negative descriptor (%d)", rs_where(s, where, sizeof where), seg.fd);
        if ((uint64_t)seg.len > (uint64_t)INT64_MAX || seg.offset > (uint64_t)INT64_MAX - (uint64_t)seg.len)
            return rs_fail(s, "%s has a range that does not fit in off_t", rs_where(s, where, sizeof where));
    } else {
        return rs_fail(s, "segment %llu has an unknown kind (%d)", (unsigned long long)s->nseg, (int)seg.kind);
    }
    if (seg.input_start && s->started)
        return rs_fail(s, "%s is marked as the start of the input, but %llu segment(s) came before it",
                       rs_where(s, where, sizeof where), (unsigned long long)s->nseg - 1);
    if (s->end_seg != 0)
        return rs_fail(s, "%s was served after segment %llu, which was marked as the end of the input",
                       rs_where(s, where, sizeof where), (unsigned long long)s->end_seg);
    if (seg.input_end) s->end_seg = s->nseg;
    s->crc = 0;
    if (seg.check_crc && seg.len == 0 && seg.crc != 0)   /* nothing to read, so checked here */
        return rs_fail(s, "%s is empty, but its checksum is %08x, not 0 (the CRC-32 of no bytes)",
                       rs_where(s, where, sizeof where), (unsigned)seg.crc);
    return 1;
}

/* Copy n (> 0) bytes of the current segment, from s->pos, into buf. Returns 0
 * or -1 (failed). */
static int rs_copy(read_source_t *s, unsigned char *buf, size_t n)
{
    if (s->seg.kind == RS_SEG_MEM) {
        memcpy(buf, s->seg.buf + s->pos, n);
        return 0;
    }
    size_t done = 0;
    while (done < n) {
        size_t want = n - done;
        if (want > RS_IO_MAX_ONCE) want = RS_IO_MAX_ONCE;
        const uint64_t at = s->seg.offset + s->pos + done;   /* < offset + len <= INT64_MAX (rs_take) */
        const ssize_t got = pread(s->seg.fd, buf + done, want, (off_t)at);
        if (got < 0) {
            if (errno == EINTR) continue;
            char where[128];
            return rs_fail(s, "reading %zu bytes at offset %llu of %s: %s", want, (unsigned long long)at,
                           rs_where(s, where, sizeof where), strerror(errno));
        }
        if (got == 0) {
            char where[128];
            return rs_fail(s, "the file ends at offset %llu, inside %s, which ends at offset %llu",
                           (unsigned long long)at, rs_where(s, where, sizeof where),
                           (unsigned long long)(s->seg.offset + s->seg.len));
        }
        done += (size_t)got;
    }
    return 0;
}

/* The start of a segment that follows a break, checked with the parser's own
 * rule (fr_segment_head_byte, which fr_segment_start uses): its bytes before
 * the first header may only be blank lines. Anything else is either a border
 * inside a record or input with other lines between records (which a single
 * reader skips), and the source cannot tell the two apart, so it rejects both.
 * The parser would reject the segment too, but silently (-2): the check is
 * here, before the parser sees the bytes, so the message can name the cause
 * and the segment. */
static int rs_check_head(read_source_t *s, const unsigned char *b, size_t n)
{
    for (size_t i = 0; i < n; i++) {
        const int h = fr_segment_head_byte(b[i]);
        if (h == 0) continue;
        s->at_head = 0;
        if (h > 0) return 0;
        char where[128];
        return rs_fail(s,
                       "%s does not start at a record (byte 0x%02x at its offset %llu, before its first header): "
                       "it was cut inside a record, or the input has lines between records that are not "
                       "records, where it cannot be split",
                       rs_where(s, where, sizeof where), b[i], (unsigned long long)(s->pos + i));
    }
    return 0;
}

/* A checked segment whose bytes, all of them hashed, differ from its crc. */
static int rs_crc_fail(read_source_t *s)
{
    char where[128];
    return rs_fail(s,
                   "the bytes of %s are not the ones it was made from (CRC-32 %08x, expected %08x): "
                   "the file differs from the one the batch was found in",
                   rs_where(s, where, sizeof where), (unsigned)s->crc, (unsigned)s->seg.crc);
}

int read_source_read(void *src, void *buf, int len)
{
    read_source_t *s = (read_source_t *)src;
    if (s->failed) return -1;
    if (len <= 0) return rs_fail(s, "asked for a non-positive number of bytes (%d)", len);
    if (s->ended) return 0;
    if (!s->have_seg) {
        const int r = rs_take(s);
        if (r <= 0) return r;
        const int first = !s->started;
        s->started = 1;
        /* A segment that is not the start of the input follows a break, even the
         * first one: the parser then checks that it starts at a record. */
        s->at_head = !(first && s->seg.input_start);
        if (first && !s->seg.input_start) return FR_SRC_BREAK;
    }
    const uint64_t left = (uint64_t)s->seg.len - s->pos;
    if (left == 0) {
        rs_release(s);
        return FR_SRC_BREAK;   /* the end of the segment; the next call takes another */
    }
    size_t n = (size_t)len;
    if ((uint64_t)n > left) n = (size_t)left;
    if (rs_copy(s, (unsigned char *)buf, n) != 0) return -1;
    if (s->at_head && rs_check_head(s, (const unsigned char *)buf, n) != 0) return -1;
    if (s->seg.check_crc) {
        s->crc = libdeflate_crc32(s->crc, buf, n);
        if (s->pos + n == (uint64_t)s->seg.len && s->crc != s->seg.crc) return rs_crc_fail(s);
    }
    s->pos += n;
    return (int)n;
}

int read_source_finish(read_source_t *s)
{
    if (s == NULL) return 0;
    if (s->failed) return -1;
    if (!s->have_seg || !s->seg.check_crc || s->pos == (uint64_t)s->seg.len) return 0;
    const size_t cap = (size_t)1 << 16;
    unsigned char *buf = (unsigned char *)malloc(cap);
    if (buf == NULL) return rs_fail(s, "out of memory checking the rest of a segment");
    while (s->pos < (uint64_t)s->seg.len) {
        const uint64_t left = (uint64_t)s->seg.len - s->pos;
        const size_t n = left < (uint64_t)cap ? (size_t)left : cap;
        if (rs_copy(s, buf, n) != 0) {
            free(buf);
            return -1;
        }
        s->crc = libdeflate_crc32(s->crc, buf, n);
        s->pos += n;
    }
    free(buf);
    return s->crc == s->seg.crc ? 0 : rs_crc_fail(s);
}

void read_source_free(read_source_t *s)
{
    if (s == NULL) return;
    rs_release(s);
    free(s);
}
