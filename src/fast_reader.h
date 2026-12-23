/* fast_reader: content-detecting, gzread-compatible FASTQ byte source.
 *
 * Sniffs the input codec by magic bytes and serves decompressed bytes via a
 * gzread-style API, so the existing kseq parser can sit on top unchanged:
 *
 *   - plain  : raw passthrough
 *   - gzip   : zlib streaming inflate, spanning concatenated members
 *   - bgzf   : libdeflate, one block at a time, or spread over worker
 *              threads (fast_reader_set_threads)
 *
 * BGZF is multi-member gzip with a block size in each header, so the two
 * decoders give the same bytes for a BGZF stream, and block decode is only the
 * faster way through one. A stream that starts as BGZF and goes on with a gzip
 * member that is not a BGZF block (`cat reads.bgzf.gz more.fastq.gz`) is read
 * block by block up to that member and by the gzip decoder from there on. A
 * member is a BGZF block only if its extra field parses as subfields, one of
 * them BC; a member whose extra field is malformed is left to the gzip
 * decoder, which still checks its deflate data, CRC32 and ISIZE.
 *
 * libdeflate's decompress API is one-shot (no streaming), so it is used only
 * for the bounded <=64 KB BGZF blocks; vanilla gzip stays on zlib's streaming
 * inflate. See docs/design for the rationale and the per-arch measurements.
 */
#ifndef FAST_READER_H
#define FAST_READER_H

#include <assert.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    FR_PLAIN       =  0,
    FR_GZIP        =  1,
    FR_BGZF        =  2,
    FR_UNSUPPORTED = -1  /* recognized but unsupported: bzip2 / xz / zstd */
} fr_format_t;

/* Classify an input by its leading bytes. Up to 18 bytes are needed to
 * distinguish BGZF from plain gzip (the BC extra subfield carrying BSIZE),
 * or 12 + XLEN bytes when other extra subfields precede BC (the subfields
 * within the n bytes given are scanned); fewer bytes is fine. FR_BGZF means
 * a BC subfield was found; it does not check the subfields after BC, so it is
 * provisional: the reader still hands a member whose extra field turns out
 * malformed to the gzip decoder on its first read (fast_reader_format). A gzip
 * header with FNAME, FCOMMENT, FHCRC or a reserved FLG bit set is FR_GZIP even
 * with a BC subfield: the BGZF path reads the deflate data right after the
 * extra field. Input that does not begin with a known magic classifies
 * as FR_PLAIN, but a short buffer that starts with the gzip magic (1f 8b) yet
 * is shorter than 18 bytes classifies as FR_GZIP (the BGZF distinction is what
 * needs the full 18 bytes), and empty/1-byte input is FR_PLAIN. */
fr_format_t fr_detect(const unsigned char *hdr, size_t n);

/* The header bytes fr_detect reads to tell BGZF from gzip (up to BSIZE), and
 * the largest decompressed size of a BGZF block the reader decodes. Shared
 * with bgzf_block_walk.c, which must accept exactly the blocks the reader does. */
#define FR_HDR_PEEK       18
#define FR_BGZF_ISIZE_MAX (1u << 16)

/* The format a reader opened on these leading bytes starts in: what
 * fast_reader_dopen decides from the n (<= FR_HDR_PEEK) bytes it sniffs.
 * fr_detect's answer, except that a gzip header with only FEXTRA set whose
 * extra field runs past the FR_HDR_PEEK bytes, with no BC subfield in them, is
 * FR_BGZF: BC may follow another subfield, and the first read settles it
 * (fast_reader_format). */
fr_format_t fr_open_format(const unsigned char *hdr, size_t n);

/* The FLG byte of a gzip member that can be a BGZF block: FEXTRA, and no
 * FNAME, FCOMMENT, FHCRC or reserved bit (FTEXT changes nothing). The block
 * parser reads the deflate data right after the extra field, so a member
 * with any of those header fields between them is left to the gzip decoder,
 * which skips them. */
static inline int fr_bgzf_flg(unsigned char flg) { return (flg & 0xfe) == 0x04; }

/* What the header of a gzip member says about it as a BGZF block
 * (fr_bgzf_header). The reader's block parser and bgzf_block_walk.c both
 * decide with this, so they take the same members for blocks. */
typedef enum {
    FR_BH_BLOCK = 0,    /* a BGZF block: *xlen and *bsize are set */
    FR_BH_SHORT,        /* the extra field runs past the bytes given: 12 + *xlen are needed */
    /* Not a block, and not for the gzip decoder either: the reader fails. */
    FR_BH_NOT_GZIP,     /* no gzip magic */
    FR_BH_NOT_DEFLATE,  /* a compression method other than deflate */
    FR_BH_BSIZE,        /* a BC subfield whose BSIZE does not cover the header and trailer */
    /* A gzip member that is not a block: the reader hands the stream to its
     * gzip decoder here. */
    FR_BH_NO_EXTRA,     /* no extra field */
    FR_BH_FLAGS,        /* FNAME, FCOMMENT, FHCRC or a reserved FLG bit besides FEXTRA */
    FR_BH_SUBFIELDS,    /* an extra field that is not a list of whole subfields */
    FR_BH_NO_BC         /* no BC subfield of length 2 */
} fr_bgzf_hdr_t;

/* 1 if the reader goes on with its gzip decoder at a member classified h, 0
 * if it fails there (or, for FR_BH_BLOCK and FR_BH_SHORT, which are not
 * asked about, reads a block or more bytes). A class not listed fails, so a
 * new one is not handed to the gzip decoder by accident. */
static inline int fr_bh_is_gzip(fr_bgzf_hdr_t h)
{
    switch (h) {
    case FR_BH_NO_EXTRA:
    case FR_BH_FLAGS:
    case FR_BH_SUBFIELDS:
    case FR_BH_NO_BC:
        return 1;
    default:
        return 0;
    }
}

/* Classify the gzip member that starts at p, of which n >= FR_HDR_PEEK bytes
 * are given. The caller must give at least that many (asserted): the fixed
 * header and XLEN are read before n is looked at.
 *
 * A BGZF block is a gzip member whose extra field is a well-formed list of
 * subfields, one of them a BC subfield (SLEN 2), first or not (SAM
 * specification, section 4.1), and that has no other optional header field
 * (fr_bgzf_flg). A member with such a BC subfield is held to the block rules:
 * its BSIZE must cover the header, the extra field and the trailer. A deflate
 * gzip member with no extra field, none with a BC subfield, an extra field
 * that does not parse as subfields (a partial subfield header, or a subfield
 * running past XLEN, before or after BC), or a file name, comment or header
 * CRC, is not a block. The whole extra field must be in the n bytes before any
 * subfield is looked at, so the answer never rests on part of it:
 * FR_BH_SHORT, with *xlen set, says how much that is. The first BC subfield
 * gives *bsize; the block is *bsize + 1 bytes, and its deflate data starts at
 * 12 + *xlen. Whether the block lies in the input, and its ISIZE, are the
 * caller's to check. */
static inline fr_bgzf_hdr_t fr_bgzf_header(const unsigned char *p, size_t n, unsigned *xlen, unsigned *bsize)
{
    assert(n >= FR_HDR_PEEK);
    if (!(p[0] == 0x1f && p[1] == 0x8b)) return FR_BH_NOT_GZIP;
    if (p[2] != 0x08) return FR_BH_NOT_DEFLATE;
    if (!fr_bgzf_flg(p[3])) return (p[3] & 0x04) ? FR_BH_FLAGS : FR_BH_NO_EXTRA;

    const unsigned xl = (unsigned)p[10] | ((unsigned)p[11] << 8);
    const unsigned end = 12 + xl;
    *xlen = xl;
    /* xlen is attacker-controlled (up to 65535); the extra field must lie
     * entirely within the bytes given, or the scan below could over-read. */
    if (end > n) return FR_BH_SHORT;
    unsigned bs = 0, off = 12;
    int found = 0;
    while (off < end) {                                  /* check all subfields, even after BC */
        if (end - off < 4) return FR_BH_SUBFIELDS;       /* partial subfield header */
        const unsigned slen = (unsigned)p[off + 2] | ((unsigned)p[off + 3] << 8);
        if (slen > end - off - 4) return FR_BH_SUBFIELDS; /* subfield overruns XLEN */
        if (!found && p[off] == 'B' && p[off + 1] == 'C' && slen == 2) {
            bs = (unsigned)p[off + 4] | ((unsigned)p[off + 5] << 8);
            found = 1;
        }
        off += 4 + slen;
    }
    if (!found) return FR_BH_NO_BC;
    if ((size_t)bs + 1 < (size_t)end + 8) return FR_BH_BSIZE;
    *bsize = bs;
    return FR_BH_BLOCK;
}

typedef struct fast_reader fast_reader_t;

/* Open a reader over an already-open file descriptor. Takes ownership of fd
 * (closed by fast_reader_close). Sniffs the codec and primes the consumed
 * header bytes internally, so non-seekable inputs (pipes/stdin) work without
 * seeking. The sniff reads 18 bytes and no more, so on a pipe the open waits
 * for those only. On error returns NULL and, if err != NULL, sets *err to a
 * static message (e.g. an unsupported codec). */
fast_reader_t *fast_reader_dopen(int fd, const char **err);

/* gzread-compatible: read up to len decompressed bytes into buf. Returns the
 * number of bytes produced (0 at clean EOF) or -1 on a decode error. A count
 * below len means the input has ended.
 * Transparently spans concatenated gzip members and BGZF blocks, in any mix.
 * On input that began as BGZF a -1 is sticky: every later call with len > 0
 * returns -1 too. */
int fast_reader_read(fast_reader_t *fr, void *buf, int len);

/* The decoder in use. FR_BGZF becomes FR_GZIP when a read reaches a gzip
 * member that is not a BGZF block. That can be the first member: a gzip header
 * whose extra field runs past the 18 sniffed bytes with no BC subfield in them
 * opens as FR_BGZF, since BC may follow another subfield, as does one with BC
 * in them whose extra field turns out malformed past them; the first read
 * settles it. */
fr_format_t fast_reader_format(const fast_reader_t *fr);

/* The most BGZF decode workers fast_reader_set_threads starts. */
#define FAST_READER_MAX_THREADS 64

/* Inflate BGZF blocks on n worker threads (capped at FAST_READER_MAX_THREADS)
 * instead of on the thread that calls fast_reader_read. Output, and the call
 * on which a decode error is reported, are those of the serial decoder. Has
 * no effect unless the reader is currently classified FR_BGZF (possibly
 * provisionally: before BC is found in a long extra field, or before the
 * first read checks the extra field after BC), n > 0, the stream
 * has not ended or failed, and no decoded
 * block is partly read out (a call that ends inside a block leaves the rest
 * for the next one). Call it before the first fast_reader_read; a call after
 * reads that ended on a block boundary also works, and decodes from the next
 * block on. The reader must then be read from one thread at a time, as
 * before. Returns the number of new workers started (0: none started). A call
 * when a pool already exists leaves it running without reconfiguring it.
 * The workers are joined by fast_reader_close, or earlier, by the read that
 * reaches a gzip member that is not a BGZF block (the gzip decoder is serial). */
int fast_reader_set_threads(fast_reader_t *fr, int n);

#ifdef FR_TEST_SCAN_COUNTS
/* Compiled only into the standalone selftest (-DFR_TEST_SCAN_COUNTS); the
 * aligner's build has none of these. The number of block-parser attempts. */
size_t fast_reader_test_bgzf_scans(const fast_reader_t *fr);
/* on != 0: a read that needs a new block leaves it to a worker, waiting
 * until one has claimed it, rather than inflating it on the reading thread.
 * It has no effect on a reader with no workers (it never waits there). Each
 * wait is bounded at 10 s; when one runs out the switch is dropped and that
 * read, and every later one, inflates as usual. */
void fast_reader_test_worker_first(fast_reader_t *fr, int on);
/* Blocks the workers have inflated so far (0 with no workers running). */
size_t fast_reader_test_worker_blocks(const fast_reader_t *fr);
#endif

/* Close the reader and the underlying fd, and free all buffers. */
void fast_reader_close(fast_reader_t *fr);

#ifdef __cplusplus
}
#endif

#endif /* FAST_READER_H */
