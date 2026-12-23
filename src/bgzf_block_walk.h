/* bgzf_block_walk: map decompressed offsets of a BGZF file to the blocks that
 * hold them, from the blocks' headers and trailers alone (nothing is inflated).
 *
 * A BGZF file is a run of gzip members ("blocks"), each with a BC subfield in
 * its extra field giving its compressed size (BSIZE + 1) and a trailer whose
 * ISIZE is its decompressed size. Walking the headers gives, for every block,
 * where it starts in the file (its compressed offset) and in the decompressed
 * stream (the sum of the ISIZEs before it). A reader opened at a block start
 * (fast_reader_dopen on a descriptor positioned there) reads the stream from
 * that block on, so a decompressed offset is reached by entering at the block
 * that holds it and discarding the bytes before it (the skip).
 *
 * A member is a block when the reader's own classifier says so
 * (fr_bgzf_header in fast_reader.h, which the reader's block parser calls
 * too): gzip magic, deflate, FEXTRA and no other optional header field (FTEXT
 * aside); an extra field that parses as whole subfields, one of them a BC
 * subfield of length 2, anywhere in it; a BSIZE that covers the header, the
 * extra field and the trailer. The walk adds the checks that need the file:
 * the block lies in it, and its ISIZE is at most 64 KiB. Empty blocks (ISIZE
 * 0, the EOF marker among them) are blocks like any other. The deflate data
 * and its CRC are not checked: the reader that inflates the block does that.
 *
 * The walk ends at the end of the file (after a whole block), or stops at the
 * first member that is not a block. That is where a reader of the whole stream
 * leaves block decoding too: at a gzip member that is not a BGZF block (a
 * plain gzip file appended to a BGZF one, or a member with a file name, a
 * comment, a header CRC, a reserved flag or an extra field that is not whole
 * subfields) it hands the rest of the stream to its gzip decoder, and at
 * anything malformed or cut short it fails. Each has its own static reason
 * (bgzf_walk_state). No block start is known past that point, as a plain gzip
 * member's size is found only by inflating it, so a caller reads the rest of
 * the stream some other way (or, for a malformed member, gets the reader's
 * own error there).
 *
 * Every block is an entry point: a reader opened at one starts as BGZF
 * (fr_open_format), also when another subfield precedes BC in its extra
 * field. The walk asks fr_open_format of each block all the same, so an
 * offset is never located at a block a reader would not open as BGZF.
 *
 * The walk is lazy: it reads headers only as far as a call needs, with pread
 * on a descriptor it borrows (it never moves the file offset). It keeps the
 * entry points it has passed but a locate call has not yet left behind, keeping
 * only the last block at each decompressed offset (empty blocks share offsets).
 * Locate calls must come in non-decreasing order of offset. C, and it needs
 * no object of bwa-mem3 but fast_reader.o (fr_open_format).
 */
#ifndef BGZF_BLOCK_WALK_H
#define BGZF_BLOCK_WALK_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    BGZF_WALK_MORE = 0,   /* more blocks may follow */
    BGZF_WALK_EOF,        /* the file ends after the last block walked */
    BGZF_WALK_STOP,       /* a member that is not a BGZF block (see the top of this file) */
    BGZF_WALK_ERROR       /* a read of the file failed */
} bgzf_walk_state_t;

typedef struct bgzf_walk bgzf_walk_t;

/* A walk of the BGZF file open as `fd` (borrowed: never closed, read with
 * pread only), from its start. Nothing is read until a call needs it. Aborts
 * on OOM. */
bgzf_walk_t *bgzf_walk_new(int fd);

void bgzf_walk_free(bgzf_walk_t *w);

/* Walk on until every block that starts at or before decompressed offset
 * `uoff` has been walked (the next block starts past it), or the walk ends.
 * Returns 0, or -1 if a read of the file failed (BGZF_WALK_ERROR, with the
 * reason in bgzf_walk_state's *why, and then on every later call). Reaching the end of the file or a member
 * that is not a block is not an error: see bgzf_walk_state. */
int bgzf_walk_to(bgzf_walk_t *w, uint64_t uoff);

/* Where the walk is: *uoff and *coff (either may be NULL) are the decompressed
 * and compressed offsets of the next block to walk, which for BGZF_WALK_EOF and
 * BGZF_WALK_STOP are where the blocks end (the length of the decompressed
 * stream, and the file's size, at EOF; where the member that is not a block
 * starts, at STOP). *why (may be NULL) is a static message for STOP and ERROR,
 * NULL otherwise. */
bgzf_walk_state_t bgzf_walk_state(const bgzf_walk_t *w, uint64_t *uoff, uint64_t *coff, const char **why);

/* The entry point for decompressed offset `uoff`: walks as far as needed, then
 * sets *coff to the start of the block to open a reader at, and *skip to the
 * decompressed bytes to discard there to reach `uoff`, and returns 0. Returns
 * 1, setting neither, when `uoff` is at or past where the walk stopped
 * (BGZF_WALK_STOP): no block holds it. Returns -1 when a read fails, when
 * `uoff` is past the end of the stream (at EOF), or when `uoff` is below an
 * earlier call's (calls must not go back). The offset at the end of the stream
 * is located like any other (the bytes from there are none) when a block
 * precedes it, an empty BGZF block included; in a file with no block at all
 * (zero bytes), offset 0 is the end but has no block to open: -1. */
int bgzf_walk_locate(bgzf_walk_t *w, uint64_t uoff, uint64_t *coff, uint64_t *skip);

/* A static message for the last -1 bgzf_walk_to or bgzf_walk_locate returned
 * (NULL before any). */
const char *bgzf_walk_error(const bgzf_walk_t *w);

#ifdef __cplusplus
}
#endif

#endif /* BGZF_BLOCK_WALK_H */
