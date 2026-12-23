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

/* fr_fastq_peek (fr_fastq.h) on a handle from fast_kseq_init or
 * fast_kseq_init_src. */
int64_t fast_kseq_peek(void *p, const unsigned char **buf, int *at_end);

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
 * allocated). A record the parser rejects as malformed, a stream decode error
 * (e.g. a truncated .gz), two files with different record counts, or, for a
 * source handle, a source error or a segment that does not start at a record,
 * terminates the process via err_fatal_reader (utils.h; or is held back, see bseq_diag_t below), with
 * the messages bwa.h defines (BSEQ_INPUT_ERR_FMT, BSEQ_UNEVEN_FMT). A decode
 * error's record number is the record the parser was on, which can be short
 * of the record the cut falls in (fr_fastq_nrec). (A final plain-text '@'
 * record cut before its '+' line is malformed only after a record with a '+'
 * line; before one it is accepted with a null quality, as under
 * --legacy-reader. See fr_fastq_next.)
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
 * read seq as ASCII and do not unpack it. bseq_read_fast is pack_seq 0.
 * smart_pair (-p, one interleaved input that may hold unpaired reads): the
 * batch is cut between templates instead of at an even record count. A
 * template is what bseq_classify makes of the input read from its start
 * (bseq_pairing.h): reads pair left to right, two adjacent reads of one name
 * at a time, and a read left without a mate next to it is a lone read (the
 * third of three adjacent reads of one name; a fourth would pair with it). The cut
 * falls after the first template that brings the batch to chunk_size, so every
 * batch holds whole templates, bseq_classify gives each read the same role
 * batch by batch as over the whole input, and a pair is never split, at any
 * chunk_size. To tell that a full batch's last read is a lone read, the
 * reader parses the record after it and gives it back to the parser
 * (fr_fastq_unget): the next call on the same handle returns it first. Input
 * with only pairs is cut exactly where the even-count rule cuts it. Since the
 * reader looks one record ahead to settle a waiting read, a malformed record
 * right after a full batch is fatal before that batch is returned. Over a
 * caller-supplied source (fast_kseq_init_src) it does not look past a
 * FR_SRC_BREAK: a full batch whose waiting read ends a segment ends there, so
 * the segments must be cut where the batches of the whole input end. Ignored
 * with a second input (ks2_ != NULL). bseq_read_fast is smart_pair 0. */
bseq1_t *bseq_read_fast_ex(int64_t chunk_size, int *n_, void *ks1_, void *ks2_, int64_t *s,
                           read_arena_t **arena_out, int copy_comment, int pack_seq, int smart_pair);

/* Held-back stderr, a per-thread sink that is not reader-specific: it was made
 * for a read that runs ahead of its turn (mem's first slice, read while the
 * index loads: preread_main in fastmap.cpp), and main_mem also holds its own
 * settings notes in one (the BWA_MEM3_CHUNK_CAP and BWA_MEM3_COHORT_* warnings,
 * replayed after the SAM header), as does the pipeline's read step for its
 * read_chunk lines. Only the BSEQ_FATAL hook is the reader's: bseq_read_fast
 * prints no warnings of its own. While a thread has one installed, on an input
 * error (a malformed record, a decode error, or paired files with different
 * read counts) bseq_read_fast records the message and returns no reads
 * (*n_ = 0, NULL) instead of exiting; the caller then abandons the
 * read. bseq_diag_printf holds the caller's own stderr lines the same way.
 * The owner replays it later with bseq_diag_replay, which prints
 * the held text and then, for a held error, calls err_fatal_reader with the same
 * header and message: the same stderr in the same order and the same exit, at
 * the point the read would have run. With none installed, every one of these
 * prints, or exits, at once, exactly as before. Allocation failures still exit
 * at once. */
typedef struct {
    char  *text;              /* held stderr text, in order */
    size_t len, cap;
    int    fatal;             /* an input error ended the read */
    char   fatal_where[64];   /* its error's [header] */
    char   fatal_msg[4096 + 512];   /* room for a path (mem_check_inputs) */
} bseq_diag_t;

void bseq_diag_install(bseq_diag_t *d);      /* this thread's sink; NULL removes it */
void bseq_diag_printf(const char *fmt, ...); /* to the thread's sink, or stderr */
/* An input error found outside bseq_read_fast: err_fatal_reader(where, "%s",
 * msg), or, with a sink installed, held on it (d->fatal), and the call returns. */
void bseq_diag_fatal(const char *where, const char *msg);
void bseq_diag_replay(const bseq_diag_t *d); /* print the held text; exit 1 on a held error */
void bseq_diag_free(bseq_diag_t *d);
/* The name bseq_read_fast's errors carry ("[bseq_read_fast] ..."). A driver
 * that reports the reader's error for it (src/mpi_mem.cpp) prints the same
 * prefix. */
#define BSEQ_READ_FAST_TAG "bseq_read_fast"


#ifdef __cplusplus
}
#endif

#endif /* FAST_READER_BSEQ_H */
