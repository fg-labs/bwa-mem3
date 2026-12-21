/* src/cohort_coord.cpp -- the coordinator's state machine (see cohort_coord.h). */
#include "cohort_coord.h"

#include <algorithm>
#include <climits>
#include <cstring>
#include <utility>

#include "utils.h"

int cohort_coord::default_window(int n_ranks)
{
    const int64_t w = 2 * (int64_t)n_ranks + 2;
    return w > INT_MAX ? INT_MAX : (int)w;
}

cohort_coord::cohort_coord(int n_ranks, uint64_t header_len, bool file_mode, int window)
    : n_ranks_(n_ranks), file_mode_(file_mode),
      window_(window == 0 ? default_window(n_ranks) : window), issue_off_(header_len),
      total_len_(header_len)
{
    xassert(n_ranks >= 1, "cohort_coord: n_ranks must be at least 1");
    xassert(window >= 0, "cohort_coord: window must be at least 1, or 0 for the default");
    no_more_.assign((size_t)n_ranks, 0);
}

int cohort_coord::fail(const std::string &why)
{
    if (error_.empty()) error_ = why;
    stopped_ = true;
    return -1;
}

int cohort_coord::check_live(const char *event)
{
    if (!stopped_) return 0;
    if (error_.empty()) return fail(std::string(event) + " after the scan failed");
    return -1;
}

int cohort_coord::check_rank(int rank, const char *event)
{
    if (rank >= 0 && rank < n_ranks_) return 0;
    return fail(std::string(event) + ": rank " + std::to_string(rank) + " is not one of the " +
                std::to_string(n_ranks_) + " ranks");
}

cohort_coord::batch_t *cohort_coord::find_batch(int64_t index)
{
    if (index < base_ || index >= n_found()) return NULL;
    return &batches_[(size_t)(index - base_)];
}

void cohort_coord::push(coord_action_kind kind, int rank, const batch_t *b, uint64_t offset,
                        const char *message)
{
    coord_action_t a;
    a.kind = kind;
    a.rank = rank;
    memset(&a.d, 0, sizeof(a.d));
    a.index = -1;
    a.offset = offset;
    a.len = 0;
    if (b != NULL) {
        if (kind == CA_ASSIGN) a.d = b->d;
        a.index = b->d.index;
        if (kind != CA_ASSIGN) a.len = b->len;
    }
    if (message != NULL) a.message = message;
    actions_.push_back(std::move(a));
}

/* Answer pending requests, in the order they came: with the next batch while
 * one has been found and the window allows, or with CA_NO_MORE once the scan
 * has ended and every batch is assigned. */
void cohort_coord::assign_waiting()
{
    while (!waiting_.empty()) {
        const int rank = waiting_.front();
        if (next_assign_ < n_found()) {
            /* The window counts the batches assigned from the lowest one not
             * yet written: each may hold its text in a rank's memory. */
            if (next_assign_ - base_ >= (int64_t)window_) return;
            batch_t *b = find_batch(next_assign_);
            b->state = B_ASSIGNED;
            b->owner = rank;
            ++next_assign_;
            push(CA_ASSIGN, rank, b, 0, NULL);
        } else if (scan_ended_) {
            no_more_[(size_t)rank] = 1;
            push(CA_NO_MORE, rank, NULL, 0, NULL);
        } else {
            return;
        }
        waiting_.pop_front();
    }
}

/* File mode: place every batch whose length, and every earlier one's, is
 * known. Stream mode: ask for the text of the next batch in order once it is
 * done and the one before it is written. */
void cohort_coord::issue_writes()
{
    for (;;) {
        batch_t *b = find_batch(next_issue_);
        if (b == NULL || b->state != B_DONE) return;
        if (!file_mode_ && base_ < next_issue_) return;   /* a text is asked for, not yet written */
        b->state = B_ISSUED;
        push(file_mode_ ? CA_PLACE : CA_SEND_TEXT, b->owner, b, issue_off_, NULL);
        issue_off_ += b->len;
        ++next_issue_;
    }
}

void cohort_coord::maybe_finish()
{
    if (finish_queued_ || stopped_ || !scan_ended_) return;
    if (base_ != n_found() || std::count(no_more_.begin(), no_more_.end(), 1) != n_ranks_) return;
    finish_queued_ = true;
    push(CA_FINISH, -1, NULL, 0, NULL);
}

int cohort_coord::on_batch_found(const cohort_desc_t &d, const char *warn)
{
    if (check_live("a batch found") != 0) return -1;
    /* The error text is built only when an event is rejected. */
    const auto what = [&d] { return "batch " + std::to_string(d.index) + " found"; };
    if (scan_ended_) return fail(what() + " after the scan ended");
    if (last_found_) return fail(what() + " after the batch that ended the input");
    if (d.index != n_found())
        return fail(what() + " where batch " + std::to_string(n_found()) + " was due");
    if (d.n_reads <= 0) return fail(what() + " with no reads");
    if (d.first_read != reads_found_)
        return fail(what() + " starting at read " + std::to_string(d.first_read) + ", not " +
                    std::to_string(reads_found_));
    /* Batch 0 starts wherever the scan started (cohort_border.h). */
    if (d.index > 0 && (d.ubeg[0] != prev_uend_[0] || d.ubeg[1] != prev_uend_[1]))
        return fail(what() + " not starting where the previous batch ended");
    if (d.uend[0] < d.ubeg[0] || d.uend[1] < d.ubeg[1])
        return fail(what() + " ending before it starts");
    /* Unreachable from a real scan (n_reads is 32-bit, so it takes over 2^32
     * batches), but the sum below must not overflow. */
    if (d.n_reads > INT64_MAX - reads_found_)
        return fail(what() + " with a read count that overflows the run's total");

    batch_t b;
    b.d = d;
    b.state = B_FOUND;
    b.owner = -1;
    b.len = 0;
    batches_.push_back(b);
    reads_found_ += d.n_reads;
    prev_uend_[0] = d.uend[0];
    prev_uend_[1] = d.uend[1];
    last_found_ = d.last != 0;
    if (warn != NULL) push(CA_WARN, -1, NULL, 0, warn);
    assign_waiting();
    return 0;
}

int cohort_coord::on_scan_end(int status, const char *msg)
{
    if (check_live("the scan's end") != 0) return -1;
    if (scan_ended_) return fail("the scan ended twice");
    if (status != 0 && status != -2)
        return fail("the scan ended with status " + std::to_string(status) + ", not 0 or -2");
    scan_ended_ = true;
    if (status == -2) {
        push(CA_FAIL, -1, NULL, 0, msg != NULL ? msg : "malformed record or read error in the input");
        /* Nothing follows: a single process ends here (err_fatal). error() stays
         * empty, as no event was wrong. */
        stopped_ = true;
        return 0;
    }
    if (msg != NULL) push(CA_WARN, -1, NULL, 0, msg);
    assign_waiting();
    maybe_finish();
    return 0;
}

int cohort_coord::on_request(int rank)
{
    if (check_live("a request") != 0 || check_rank(rank, "a request") != 0) return -1;
    const auto who = [rank] { return "rank " + std::to_string(rank); };
    if (std::find(waiting_.begin(), waiting_.end(), rank) != waiting_.end())
        return fail(who() + " asked for a batch while its last request was pending");
    if (no_more_[(size_t)rank])
        return fail(who() + " asked for a batch after it was told there are no more");
    waiting_.push_back(rank);
    assign_waiting();
    maybe_finish();
    return 0;
}

int cohort_coord::on_done(int rank, int64_t index, uint64_t len)
{
    if (check_live("a batch done") != 0 || check_rank(rank, "a batch done") != 0) return -1;
    const auto what = [rank, index] {
        return "rank " + std::to_string(rank) + " reported batch " + std::to_string(index) + " done";
    };
    if (index < 0 || index >= n_found()) return fail(what() + ", but no batch has that index");
    batch_t *b = find_batch(index);   /* NULL: written and dropped */
    if (b == NULL || b->state > B_ASSIGNED) return fail(what() + " a second time");
    if (b->state == B_FOUND) return fail(what() + ", but it was not assigned yet");
    if (b->owner != rank)
        return fail(what() + ", but it was assigned to rank " + std::to_string(b->owner));
    if (len > UINT64_MAX - total_len_) return fail(what() + " with a length that overflows the output");
    b->state = B_DONE;
    b->len = len;
    total_len_ += len;
    issue_writes();
    return 0;
}

int cohort_coord::on_written(int rank, int64_t index)
{
    if (check_live("a batch written") != 0 || check_rank(rank, "a batch written") != 0) return -1;
    const auto what = [rank, index] {
        return "rank " + std::to_string(rank) + " reported batch " + std::to_string(index) + " written";
    };
    if (index < 0 || index >= n_found()) return fail(what() + ", but no batch has that index");
    batch_t *b = find_batch(index);   /* NULL: written and dropped */
    if (b == NULL || b->state == B_WRITTEN) return fail(what() + " a second time");
    if (b->state != B_ISSUED)
        return fail(what() + ", but it was not " + (file_mode_ ? "placed" : "sent for"));
    if (b->owner != rank)
        return fail(what() + ", but it was assigned to rank " + std::to_string(b->owner));
    b->state = B_WRITTEN;
    while (!batches_.empty() && batches_.front().state == B_WRITTEN) {
        batches_.pop_front();
        ++base_;
    }
    /* The window may have room now, and in stream mode the next batch can go. */
    assign_waiting();
    issue_writes();
    maybe_finish();
    return 0;
}

bool cohort_coord::pop_action(coord_action_t *a)
{
    if (actions_.empty()) return false;
    *a = std::move(actions_.front());
    actions_.pop_front();
    return true;
}
