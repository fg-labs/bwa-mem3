/* src/cohort_coord.h -- the coordinator of a run whose batches are aligned by
 * several processes ("ranks"): which rank aligns which batch, and where each
 * batch's output goes.
 *
 * One process (the root) scans the input into batches (cohort_scan_next,
 * src/cohort_border.h) and hands them out; every rank, the root included,
 * aligns the batches it is given and reports the length of each batch's SAM
 * text. A batch's place in the output is the header's length plus the lengths
 * of every earlier batch, so the output is the single-process output whatever
 * order the ranks finish in.
 *
 * cohort_coord is that logic and nothing else: a state machine that takes
 * events (a batch found, the scan's end, a rank's request, a batch's length,
 * a batch written) and queues actions for the caller to carry out (assign a
 * batch, tell a rank there is no more, place a batch at an offset, ...). It
 * does no I/O, sends no message, starts no thread and takes no lock: the caller
 * feeds it events from one thread, in the order they happen, and carries out
 * the actions pop_action returns, in order.
 *
 * The output is a regular file (file mode) or a stream (stream mode: stdout, a
 * FIFO). In file mode each batch is placed (CA_PLACE) once the lengths of the
 * batch and of every earlier batch are known, and its owner writes it there
 * (with the root writing the partial blocks at its ends; out_plan,
 * src/offset_writer.h). In stream mode the root writes every batch itself, in
 * order, asking each batch's owner for its text (CA_SEND_TEXT) one batch at a
 * time. Either way a rank holds a finished batch's text until it is written,
 * so the coordinator stops assigning batches when `window` batches, from the
 * lowest one not yet written, have been assigned.
 *
 * File offsets. Lengths and offsets here are uint64_t, not a promise that
 * every file range fits the writer's off_t. The driver must check each file
 * range before writing it (out_write_range does so for its requested range)
 * and abort the run on a range or write error, without reporting on_written
 * for the failed batch or successful completion. Other ranges may already
 * have been written; cleanup and publication belong to the driver.
 *
 * Progress. The window can hold back a rank's next batch until the lowest
 * batch not yet written is written, and that batch may be the rank's own. So a
 * run finishes only if the caller guarantees two things: a rank finishes every
 * batch it was given (on_done) without being given another, so its aligner
 * must not need the next batch's bytes, or the answer to its request, to end
 * the current one; and a rank carries out CA_PLACE and CA_SEND_TEXT (and the
 * root writes the text and fragments and reports on_written) whether or not
 * that rank has a request pending, including after CA_NO_MORE. Then the lowest
 * unwritten batch can always be finished, placed or sent, and written, which
 * moves the window on.
 *
 * Every rank asks for batches until it is told there are no more, and the
 * batches it is given come in increasing order of index. Batch 0 is the first
 * batch assigned, so it is the first its rank reads, and nothing is assigned
 * after a batch with cohort_desc_t.last set, so that batch is the last its rank
 * reads: the order a rank's byte source (src/read_source.h) requires of the
 * batch marked input_start and of the one marked input_end.
 */
#ifndef BWA_COHORT_COORD_H
#define BWA_COHORT_COORD_H

#include <cstdint>
#include <deque>
#include <string>
#include <vector>

#include "cohort_border.h"

/* What the caller is to do. `rank` names the rank the action is for; the root
 * carries out CA_WARN, CA_FAIL and CA_FINISH, which have rank -1. */
enum coord_action_kind {
    CA_ASSIGN,     /* give batch `d` to `rank`, the answer to its pending request */
    CA_NO_MORE,    /* tell `rank` there are no more batches, the answer to its pending request */
    CA_PLACE,      /* file mode: `rank` writes batch `index` (`len` bytes) at file offset `offset` */
    CA_SEND_TEXT,  /* stream mode: `rank` sends batch `index` (`len` bytes) to the root, which
                    * writes it to the stream; the batch's bytes start at stream offset `offset` */
    CA_WARN,       /* report `message` once on the root as the reader's warning
                    * ("[W::<reader>] <message>"); see on_batch_found for duplicate rank warnings */
    CA_FAIL,       /* the scan failed: report `message` as the reader's error and end the run
                    * with a failure; no other action follows */
    CA_FINISH      /* when queued, every batch is written and every rank has had CA_NO_MORE;
                    * the last action, but a later event returning -1 still fails the run */
};

struct coord_action_t {
    coord_action_kind kind;
    int rank;              /* the rank the action is for, or -1 */
    cohort_desc_t d;       /* CA_ASSIGN: the batch; zero otherwise */
    int64_t index;         /* CA_ASSIGN (where it equals d.index), CA_PLACE, CA_SEND_TEXT:
                            * the batch's index; else -1 */
    uint64_t offset;       /* CA_PLACE, CA_SEND_TEXT: where the batch's bytes start; else 0 */
    uint64_t len;          /* CA_PLACE, CA_SEND_TEXT: the batch's length, as reported; else 0 */
    std::string message;   /* CA_WARN, CA_FAIL: the reader's text, without a prefix */
};

/* The rank-0 logic of a distributed run. Event methods return 0, or -1 when the
 * event is impossible in a correct run (a batch reported twice, an index no
 * batch has, a rank reporting a batch it was not given, ...): error() then
 * says what was wrong, and the caller must end the run with a failure. After
 * -1, or after CA_FAIL, every event returns -1 and no action is queued; actions
 * queued before stay queued (the event that returns -1 queues none). A later
 * -1 takes precedence over an already queued CA_FINISH: the caller must abort.
 * Allocation failures end the process (std::bad_alloc is not caught). */
class cohort_coord {
  public:
    /* A coordinator for `n_ranks` ranks (>= 1), an output whose header is
     * `header_len` bytes (the first batch starts there), in file mode or stream
     * mode, and an assignment window of `window` batches (>= 1), or 0 for the
     * default, default_window(n_ranks). A bad argument is a caller bug: fatal
     * (xassert). */
    cohort_coord(int n_ranks, uint64_t header_len, bool file_mode, int window = 0);

    /* The default window for n_ranks >= 1 ranks: 2 * n_ranks + 2 (so 4 for one
     * rank), at most INT_MAX, so every rank can hold a batch it is writing and
     * one it is aligning, with two to spare for the read-ahead of the slowest. */
    static int default_window(int n_ranks);

    /* The scanner found batch `d` (cohort_scan_next returned 1). Batches must
     * come in input order: d.index is the number of batches found before it,
     * d.first_read the reads of all of them, d.n_reads > 0, d.uend >= d.ubeg,
     * each input's d.ubeg is the previous batch's uend (batch 0's is where the
     * scan started, which is not checked), and no batch follows one with
     * d.last set or the scan's end. cohort_scan_next guarantees all of this;
     * the checks catch a caller that feeds the coordinator wrongly. `warn` is
     * the warning cohort_scan_next returned with it, or NULL: it is queued as
     * CA_WARN at once, before the CA_ASSIGN this batch may answer, as a single
     * process prints it when it reads the batch. If the second input ran out
     * within this nonempty batch, its rank's reader repeats the warning
     * (read_source.h). The driver must report this warning once on the root:
     * if it prints CA_WARN, suppress only the matching rank-reader duplicate
     * for this batch, preserving unrelated diagnostics. */
    int on_batch_found(const cohort_desc_t &d, const char *warn);

    /* The scan ended: cohort_scan_next returned `status`, 0 (the end of the
     * input; `msg` is its warning, or NULL) or -2 (a malformed record or a read
     * error; `msg` is its error text, which cohort_scan_next always sets, or NULL
     * for a generic one). A warning is queued as CA_WARN, before the answers
     * the scan's end allows; an error as CA_FAIL and nothing else (a pending
     * request stays unanswered), which ends the run as the single process's
     * err_fatal does. Once the scan has ended, a request that finds no batch
     * left is answered with CA_NO_MORE. Any other status is -1.
     *
     * The scan's warning and error go through the action queue, although the
     * root has the text already, so that the root reports them in the same
     * place and order as everything else it does, and so that after CA_FAIL
     * the coordinator rejects every later event: a rank's late report cannot
     * queue a placement after the error. These scan-end warnings are reported
     * by the root, not reproduced by a rank's reader: their bytes are outside
     * the assigned ranges (read_source.h). */
    int on_scan_end(int status, const char *msg);

    /* `rank` asks for its next batch. It is answered with CA_ASSIGN as soon
     * as a batch has been found and the window allows, or with CA_NO_MORE once
     * the scan has ended and every batch has been assigned. A rank asks again
     * only after the answer; asking while a request is pending, or after
     * CA_NO_MORE, is -1. Requests are answered in the order they came. */
    int on_request(int rank);

    /* `rank` finished batch `index`, which it was assigned, and its SAM text is
     * `len` bytes (0 is allowed). A batch is reported done once. */
    int on_done(int rank, int64_t index, uint64_t len);

    /* Batch `index`'s bytes are in the output: in file mode its owner
     * (`rank`) wrote its part after CA_PLACE and the root wrote the partial
     * blocks at its ends; in stream mode the root wrote the text its owner
     * (`rank`) sent after CA_SEND_TEXT. Only after that action, and once. */
    int on_written(int rank, int64_t index);

    /* The next action, in the order they were queued: true and *a filled, or
     * false when there is none. Of the actions one event queues, a warning
     * comes before any answer to a request, CA_FAIL comes alone, CA_FINISH
     * comes last, and the answers to requests follow the order the requests
     * came in; no other order between them is promised. */
    bool pop_action(coord_action_t *a);

    /* CA_FINISH has been queued: at that point every batch was written, the
     * scan ended without an error, and every rank had been told there are no
     * more. This stays true after a later -1; failed() takes precedence and
     * the caller must abort even if CA_FINISH is still queued. */
    bool finished() const { return finish_queued_; }
    /* CA_FAIL has been queued, or an event returned -1. */
    bool failed() const { return stopped_; }
    /* Why an event returned -1 (empty if none did). */
    const std::string &error() const { return error_; }

    /* header_len plus the lengths of every batch reported done so far: the
     * output's whole length once finished(). */
    uint64_t total_len() const { return total_len_; }
    /* The window in use. */
    int window() const { return window_; }

  private:
    enum batch_state { B_FOUND, B_ASSIGNED, B_DONE, B_ISSUED, B_WRITTEN };
    struct batch_t {
        cohort_desc_t d;
        batch_state state;
        int owner;
        uint64_t len;
    };

    int fail(const std::string &why);
    int check_live(const char *event);
    int check_rank(int rank, const char *event);
    int64_t n_found() const { return base_ + (int64_t)batches_.size(); }
    batch_t *find_batch(int64_t index);
    void push(coord_action_kind kind, int rank, const batch_t *b, uint64_t offset,
              const char *message);
    void assign_waiting();
    void issue_writes();
    void maybe_finish();

    const int n_ranks_;
    const bool file_mode_;
    const int window_;

    /* Batches from the lowest one not yet written (index base_) to the last
     * found; written ones are dropped from the front. */
    std::deque<batch_t> batches_;
    int64_t base_ = 0;          /* lowest index not yet written */
    int64_t next_assign_ = 0;   /* lowest index not yet assigned */
    /* Lowest index not yet placed (file) or sent for (stream). In stream mode
     * each batch is sent for only once the one before is written, so a text is
     * asked for and not yet written exactly when base_ < next_issue_. */
    int64_t next_issue_ = 0;
    uint64_t issue_off_;        /* where batch next_issue_ starts */
    int64_t reads_found_ = 0;   /* reads in the batches found: the next batch's first_read */
    uint64_t prev_uend_[2] = {0, 0};
    bool last_found_ = false;   /* a batch with d.last set was found */
    bool scan_ended_ = false;
    uint64_t total_len_;

    std::deque<int> waiting_;   /* ranks with a pending request, in the order they asked */
    std::vector<char> no_more_; /* per rank: CA_NO_MORE was queued for it */

    std::deque<coord_action_t> actions_;
    bool finish_queued_ = false;
    bool stopped_ = false;
    std::string error_;
};

#endif
