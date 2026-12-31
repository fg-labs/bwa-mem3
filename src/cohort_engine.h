/* src/cohort_engine.h -- the rank side of a run split over several processes:
 * the pipeline aligns the batches this process is given, numbers their reads
 * as the whole input would, and hands each batch's SAM text on whole.
 *
 * The engine sits between a driver (src/mem_dist.h), which knows which
 * batches this process gets and what to do with their text, and the
 * unchanged pipeline of fastmap.cpp:
 *
 *   - Input. One read_source (src/read_source.h) per input file feeds the
 *     reader (fast_kseq_init_src). When the 1st input's parser needs a new
 *     segment, the engine asks the driver for the next batch (next_batch),
 *     and queues the batch's descriptor and its 2nd-input segment, which the
 *     2nd input's parser takes when it needs one (bseq_read_fast reads a
 *     batch's 1st-input record before its 2nd-input one, so the 1st input
 *     always asks first).
 *   - Read numbering. Tie-breaks hash each read's global index, which the
 *     process step takes from its stream's n_processed (under -p, each
 *     template's, from n_templates). The item_begin hook sets them to the
 *     batch's cohort_desc_t.first_read and first_template on the batch's
 *     first item that carries reads, and counts reads to find where each batch ends: a batch
 *     can reach the process step as several items (slices), and the item
 *     that only flushes a sliced batch carries none and is not a batch start.
 *     An item holding more reads than its batch has left, or a first or last
 *     read whose name does not hash to the descriptor's, means the reader and
 *     the border search disagree: the run stops rather than write output
 *     numbered wrongly.
 *   - Output. aux->fp is a cohort sink (src/cohort_sink.h). The pipeline
 *     writes a batch's records on the item that completes it, and the
 *     item_written hook reports the batch's read count there (0 on a partial
 *     slice); every byte in the sink is then that batch's, so the engine cuts
 *     it and passes the text to the driver (batch_done). Single-end input is
 *     the exception: the read step writes each slice of a sliced batch as a
 *     complete item, so the engine adds up the items' counts and cuts the
 *     text after the batch's last one. A paired count other than the batch's
 *     (or single-end items that overshoot it) means the reader ended a batch
 *     (a task_size cohort) where the border search did not, for example
 *     because the two used different task_size values: the pairing
 *     statistics would then come from part of the batch, so the run stops.
 *
 * Progress. A coordinator that holds a rank's next batch back until that
 * rank's earlier batch is written (src/cohort_coord.h) needs each rank to
 * finish every batch it was given without being given another. The engine
 * ensures that: a segment ends with FR_SRC_BREAK (read_source), so the reader
 * ends a batch's last record without asking for the next segment; a batch
 * that ended at a cut is returned as soon as that cut is read (under -p a
 * full batch whose last read has no mate ends at the segment's end, not at
 * the next record: fr_fastq_segment_ended); and after a batch with cohort_desc_t.last the engine ends the input
 * itself, without calling next_batch, so the reader reaches the end of that
 * batch (which ended because the input did) without an answer from the
 * driver. The pipeline's read step may already be waiting in next_batch for
 * the following batch while the batch before is aligned and written: the
 * pipeline runs an item's later steps on other workers, and a worker in the
 * read step of a later item does not hold back an earlier one. With one
 * pipeline worker an item's steps all run before the next read, so a batch
 * is complete before next_batch is called again. batch_done runs on the
 * write step, after the batch's last record and before the next item can
 * write, and needs nothing from the read step.
 *
 * The driver must also act on the coordinator's requests to place or send a
 * batch while next_batch is waiting (the second rule in cohort_coord.h): the
 * engine calls next_batch on the pipeline's read thread, so a driver that
 * waits there must leave the messages to another thread.
 *
 * Failures. The installed hooks end the process through err_fatal_quick
 * when a check fails, and a failed next_batch ends it through the reader's read
 * error: neither returns to the driver (src/mem_dist.h, "Failures").
 *
 * No MPI, no I/O of its own beyond the sink. Not used by an ordinary run.
 */
#ifndef BWA_COHORT_ENGINE_H
#define BWA_COHORT_ENGINE_H

#include <cstdio>
#include <deque>
#include <mutex>
#include <string>

#include "cohort_border.h"
#include "cohort_sink.h"
#include "fastmap.h"
#include "mem_dist.h"
#include "read_source.h"
#include "text_chunks.h"

/* What the engine needs from the driver. Both callbacks run on pipeline
 * threads: next_batch on the read step, batch_done on the write step. */
struct cohort_client_t {
    void *ctx;
    /* The next batch for this process, in increasing order of index, and
     * the segments that hold its bytes: seg[0] for the 1st input, seg[1] for
     * the 2nd (ignored with one input). May block. Returns 1 with *d and the
     * segments filled, 0 when there are no more, or -1 on failure (the run
     * then stops; say why on stderr). The engine sets each segment's
     * input_start (for batch 0) and input_end (for a batch with d->last). Not
     * called again after it returned 0 or -1, or after a batch with d->last:
     * a driver whose coordinator expects a request after the last batch (to
     * answer it with "no more") makes that request itself. Called on the
     * pipeline's read thread while earlier batches are still aligned and
     * written, so a driver that waits here for a coordinator must carry out
     * the coordinator's placements on another thread meanwhile (the second
     * rule in cohort_coord.h). */
    int (*next_batch)(void *ctx, cohort_desc_t *d, rs_segment_t seg[2]);
    /* Batch *d's SAM text is complete: `text` is all of it (moved from; the
     * callee owns it). Called once per batch, in the order the batches were
     * given. Must not wait for this process to read another batch. Returns 0,
     * or -1 to stop the run (say why on stderr). */
    int (*batch_done)(void *ctx, const cohort_desc_t *d, text_chunks_t &&text);
};

class cohort_engine {
  public:
    /* An engine for `client`, with its sink. ok() says whether the sink could
     * be made. */
    explicit cohort_engine(const cohort_client_t &client);
    ~cohort_engine();
    cohort_engine(const cohort_engine &) = delete;
    cohort_engine &operator=(const cohort_engine &) = delete;

    bool ok() const { return sink_ != NULL; }

    /* The sink's stream, for aux->fp (NULL once closed by close_stream). */
    FILE *stream();
    /* Cut what was written to the stream since the last cut (the header,
     * before the first batch): 0, or an errno value (cohort_sink_cut). */
    int cut(text_chunks_t *out);
    /* fclose the stream: 0, or the errno value of a failed close. */
    int close_stream();

    /* Set the frks (and frks2 when paired_files) of aux's one stream to
     * readers over this engine's sources, and aux->item_hooks to its hooks. */
    void install(ktp_aux_t *aux, bool paired_files);
    /* Undo install: free the readers and clear the fields. */
    void uninstall(ktp_aux_t *aux);

    /* What a driver's run does with the engine (mem_dist_ops_t.run): install
     * into r->aux (two inputs when r->fn2 is set), call r->run_pipeline, and
     * check_drained(); when it drained, check the rest of any checked segment
     * the parser stopped short of (read_source_finish), which fails the run on
     * a mismatch; uninstall, and return 0 or -1. Runs on the calling thread. */
    int run_batches(mem_dist_run_t *r);

    /* After the pipeline: every batch that was begun was aligned and handed
     * on, the input reached its end, and nothing failed. 0, or -1 with
     * error() saying what is wrong. */
    int check_drained();

    /* The hooks' bodies (ktp_item_hooks_t, src/fastmap.h), which the installed
     * hooks call and end the run on -1 (err_fatal_quick with error()). */
    int item_begin(const bseq1_t *seqs, int n_seqs, int64_t *n_processed, int64_t *n_templates);
    int item_written(int n_seqs);
    /* The sources' segment callback (rs_next_f) for input 0 or 1. -1 on
     * failure, with the reason on stderr. */
    int next_segment(int input, rs_segment_t *seg);

    const std::string &error() const { return error_; }
    /* Batches given by next_batch, and batches handed on by batch_done. */
    int64_t batches_given() const { return n_given_; }
    int64_t batches_done() const { return n_done_; }

  private:
    struct pending_t {
        bool end;           /* no more input: answer RS_SEG_END */
        rs_segment_t seg;
    };
    int fail(const std::string &why);
    static void release(rs_segment_t *seg);

    cohort_client_t client_;
    cohort_sink_t *sink_ = NULL;
    char *stream_buf_ = NULL;       /* the stream's stdio buffer; freed after the stream */
    read_source_t *src_[2] = {NULL, NULL};
    void *frks_[2] = {NULL, NULL};
    ktp_item_hooks_t hooks_;
    bool paired_ = false;           /* two input files */
    bool slices_are_items_ = false; /* each slice is a whole item (single-end; mem_slices_are_items) */

    /* Read step only. */
    bool ended_ = false;            /* next_batch will not be called again */
    int64_t last_index_ = -1;       /* index of the last batch given */
    int64_t n_given_ = 0;

    std::mutex mu_;                 /* guards everything below */ // not static
    std::deque<pending_t> seg2_;    /* 2nd-input segments not yet taken */
    std::deque<cohort_desc_t> to_begin_;    /* batches whose first item has not begun */
    std::deque<cohort_desc_t> to_write_;    /* batches not yet handed on */
    cohort_desc_t cur_begin_;       /* the batch item_begin is counting */
    int64_t left_to_begin_ = 0;     /* its reads not yet seen by item_begin */
    int64_t written_front_ = 0;     /* reads of to_write_.front() written so far (single-end) */
    int64_t n_done_ = 0;
    std::string error_;
};

#endif
