/* Adapter: fr_fastq parser over a fast_reader, producing bseq1_t chunks with
 * the exact contract of bseq_read_orig (same chunking, parity, trim, field
 * contents and NUL termination) — byte-identical to the former kseq path. The
 * handle names below are kept for the pipeline call sites; the opaque handle is
 * an fr_fastq_t*. */
#ifndef FAST_READER_BSEQ_H
#define FAST_READER_BSEQ_H

#include "bwa.h"
#include "fast_reader.h"
#include "fr_fastq.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Create a parser bound to an already-open fast_reader, returned as an opaque
 * handle. `fr` must be non-NULL and outlive the returned handle (the parser
 * borrows it; it does not take ownership and fast_kseq_destroy does NOT close
 * the underlying fast_reader). Never returns NULL on the caller-visible path
 * (it aborts on allocation failure). */
void *fast_kseq_init(fast_reader_t *fr);

/* As fast_kseq_init, but the parser reads from a caller-supplied byte source
 * (see fr_src_read_f in fr_fastq.h) instead of a fast_reader. `read_fn` must be
 * non-NULL (aborts with a message otherwise); `ctx` is borrowed and must
 * outlive the handle. bseq_read_fast reads from the handle exactly as
 * from one made by fast_kseq_init; an FR_SRC_BREAK ends the record in hand, not
 * the batch. Release it with fast_kseq_destroy. */
void *fast_kseq_init_src(fr_src_read_f read_fn, void *ctx);

/* Destroy a handle from fast_kseq_init or fast_kseq_init_src. `p` may be NULL
 * (no-op). Frees only the parser buffers; the caller still owns and must close
 * the fast_reader (or source) the handle was bound to. */
void  fast_kseq_destroy(void *p);

/* Mirror of bseq_read_orig, reading from fr_fastq handles (fast_kseq_init or
 * fast_kseq_init_src).
 * Reads up to ~chunk_size bytes of sequence (cut on an even record boundary)
 * and returns a malloc'd bseq1_t array of *n_ records. The caller owns the
 * array and each record's heap-allocated `comment` (free() per read); `name`,
 * `seq` and `qual` are carved from the arena returned in *arena_out and must
 * NOT be freed individually — release them only via read_arena_destroy() (see
 * below). `ks1_` is required and must be non-NULL; `ks2_` is the second mate
 * handle and may be NULL for single-end / interleaved input. `arena_out` must
 * be non-NULL: *arena_out is read (NULL means "create a fresh arena", non-NULL
 * means "keep carving from this one") and written. At EOF the function sets
 * *n_ = 0 and *s = 0; the returned pointer is then NULL (no records were
 * allocated). Mismatched record counts between the two files are reported to
 * stderr and truncate the batch; a record the parser rejects as malformed, a
 * stream decode error (e.g. a truncated .gz), or, for a source handle, a source
 * error or a segment that does not start at a record, terminates the process
 * via err_fatal. (A final plain-text record cut off after the sequence line is
 * accepted with a null quality, matching the legacy kseq reader; only errors the
 * parser flags terminate.)
 *
 * On success *arena_out receives the per-chunk bump arena backing the returned
 * reads' name/seq/qual fields; the caller owns it and must read_arena_destroy()
 * it after the chunk is fully consumed. At EOF (*n_ == 0, return NULL) an arena
 * this call created is destroyed and *arena_out is set to NULL; a carried arena
 * (non-NULL on entry) is left intact and returned unchanged, since it still
 * backs the earlier slices of an in-flight cohort. See read_arena.h for the
 * ownership contract. */
bseq1_t *bseq_read_fast(int64_t chunk_size, int *n_, void *ks1_, void *ks2_, int64_t *s,
                        read_arena_t **arena_out, int copy_comment);

/* bseq_read_fast, plus pack_seq: when nonzero, a read whose bases are all
 * uppercase A/C/G/T is returned two bits a base (seq_packed ==
 * BSEQ_SEQ_PACKED, see bwa.h); every other read is returned as ASCII,
 * exactly as bseq_read_fast returns it. Only mem's pipeline passes 1: it
 * unpacks a batch's reads before aligning them. A packed read must not reach
 * any other consumer of bseq1_t.seq: mem_process_seqs and the rest of libbwa
 * read seq as ASCII and do not unpack it. bseq_read_fast is pack_seq 0. */
bseq1_t *bseq_read_fast_ex(int64_t chunk_size, int *n_, void *ks1_, void *ks2_, int64_t *s,
                           read_arena_t **arena_out, int copy_comment, int pack_seq);

/* Held-back stderr, a per-thread sink that is not reader-specific: it was made
 * for a read that runs ahead of its turn (mem's first slice, read while the
 * index loads: preread_main in fastmap.cpp), and main_mem also holds its own
 * settings notes in one (the BWA_MEM3_CHUNK_CAP and BWA_MEM3_COHORT_* warnings,
 * replayed after the SAM header), as does the pipeline's read step for its
 * read_chunk lines. Only the BSEQ_FATAL hook is the reader's. While a
 * thread has one installed, bseq_read_fast appends its warnings to it instead
 * of printing them, and on a malformed-input error records the message and
 * returns no reads (*n_ = 0, NULL) instead of calling err_fatal; the caller
 * then abandons the read. bseq_diag_printf does the same for the caller's own
 * stderr lines. The owner replays it later with bseq_diag_replay, which prints
 * the held text and then, for a held error, calls err_fatal with the same
 * header and message: the same stderr in the same order and the same exit, at
 * the point the read would have run. With none installed, every one of these
 * prints, or exits, at once, exactly as before. Allocation failures still call
 * err_fatal at once. */
typedef struct {
    char  *text;              /* held stderr text, in order */
    size_t len, cap;
    int    fatal;             /* a malformed-input error ended the read */
    char   fatal_where[64];   /* its err_fatal header */
    char   fatal_msg[512];
} bseq_diag_t;

void bseq_diag_install(bseq_diag_t *d);      /* this thread's sink; NULL removes it */
void bseq_diag_printf(const char *fmt, ...); /* to the thread's sink, or stderr */
void bseq_diag_replay(const bseq_diag_t *d); /* print the held text; err_fatal on a held error */
void bseq_diag_free(bseq_diag_t *d);
/* The name bseq_read_fast's warnings and errors carry ("[W::bseq_read_fast]
 * ...", and err_fatal's "[bseq_read_fast] ..."). A driver that reports the
 * reader's warning or error for it (src/mpi_mem.cpp, src/mem_dist_local.cpp)
 * prints the same prefix. */
#define BSEQ_READ_FAST_TAG "bseq_read_fast"


#ifdef __cplusplus
}
#endif

#endif /* FAST_READER_BSEQ_H */
