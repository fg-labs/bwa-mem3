/* src/cohort_sink.h -- capture a run's SAM text in memory, one batch at a time.
 *
 * When the batches of one run are aligned by several processes, each process
 * must hold the SAM text of a finished batch until it knows where in the
 * output the batch goes. A cohort sink is a write-only FILE (fopencookie on
 * glibc and musl, funopen on macOS and the BSDs) that the write step can use as
 * its output stream unchanged: what is written to it is appended to buffers in
 * memory, and cohort_sink_cut hands over everything written since the last cut
 * as a text_chunks_t (src/text_chunks.h).
 *
 * An allocation failure in the stream's write callback is returned to stdio as
 * a short count with errno ENOMEM, as a full disk would be. glibc and macOS
 * then report it at the fwrite, fputs, fflush or fclose that passed the bytes
 * on. musl sets no error for a short count from a cookie stream, so there only
 * fclose reports it. From then on every write fails and every cut returns
 * ENOMEM, whatever stdio reported: the cut is the report to rely on, and a text
 * with a hole in it is never handed over.
 */
#ifndef BWA_COHORT_SINK_H
#define BWA_COHORT_SINK_H

#include <cstddef>
#include <cstdio>

#include "text_chunks.h"

struct cohort_sink_t;

/* The default size of the buffers a sink appends to. */
#define COHORT_SINK_CHUNK_DEFAULT ((size_t)16 << 20)

/* A new sink and its stream. `chunk_bytes` (> 0) is the size of each buffer the
 * text is appended to; a cut shrinks the last, partly filled one to its length
 * (or hands it over at full size if realloc fails). Returns NULL with errno set
 * when the sink cannot be made: EINVAL for chunk_bytes == 0, the error of
 * opening the stream, or ENOMEM (also for an open that failed setting no
 * errno). */
cohort_sink_t *cohort_sink_new(size_t chunk_bytes = COHORT_SINK_CHUNK_DEFAULT);

/* The sink's write-only stream: the same FILE on every call until it is
 * closed, NULL after. It cannot be read or seeked, and fileno() on it fails. It
 * has stdio's default buffer (1 KiB on macOS); a caller writing many small
 * records can give it a larger one with setvbuf before the first write.
 *
 * One thread at a time may write to it. A cut may run on another thread: it
 * holds the stream's lock from its flush to the handover, so it waits for a
 * write in progress and no write lands in between. The write step does not
 * need this (it cuts after an item's last write and before the next item
 * writes, src/fastmap.h item_written); the lock keeps the sink correct without
 * relying on that order. fclose must not run while another thread cuts: close
 * the stream on the thread that cuts, or after the writer has been joined. */
FILE *cohort_sink_stream(cohort_sink_t *s);

/* Flush the stream and move everything written since the last cut (or since
 * the sink was made) into *out, replacing what *out held. Nothing written:
 * *out is left empty. Returns 0, or an errno value: ENOMEM if a write since the
 * sink was made failed to allocate, or if this or an earlier cut had no memory
 * to list its last buffer, or the error of the flush itself if it failed for
 * another reason. Then *out is left empty, the text not yet cut is freed, and
 * every later write and cut fails the same way. The stream may already be
 * closed: the bytes fclose flushed are then the last ones. */
int cohort_sink_cut(cohort_sink_t *s, text_chunks_t *out);

/* Free the sink and any text not yet cut. Close the stream with fclose first;
 * if it is still open, this closes it, and the FILE must not be used again.
 * NULL is allowed. */
void cohort_sink_free(cohort_sink_t *s);

/* Test-only fault injection; the aligner never calls these. Each allocation
 * the sink makes is a site, and a test can make the attempts at a site fail.
 * The settings are global: change them only while no sink is in use on
 * another thread. */
enum cohort_sink_site_t {
    COHORT_SINK_SITE_SINK,     /* the sink itself, in cohort_sink_new */
    COHORT_SINK_SITE_STREAM,   /* its stream, in cohort_sink_new (fails leaving errno 0) */
    COHORT_SINK_SITE_CHUNK,    /* a buffer the text is copied into */
    COHORT_SINK_SITE_LIST,     /* room in the text_chunks_t list for a full or cut buffer */
    COHORT_SINK_SITE_SHRINK,   /* the realloc that shrinks a cut's last buffer */
    COHORT_SINK_N_SITES
};
/* Let the next `n_ok` attempts at `site` succeed and fail every one after;
 * n_ok < 0 lets every attempt succeed (the default). Also restarts the site's
 * attempt count. */
void cohort_sink_test_fail_after(cohort_sink_site_t site, int n_ok);
/* Attempts at `site` since it was last set with cohort_sink_test_fail_after. */
int cohort_sink_test_attempts(cohort_sink_site_t site);
/* Sink streams in the process that are open: made and not yet closed. */
int cohort_sink_test_open_streams(void);

#endif
