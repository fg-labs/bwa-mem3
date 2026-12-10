// test/unit/test_cohort_coord.cpp
//
// The coordinator of a distributed run (src/cohort_coord.h): which rank aligns
// which batch, where each batch's output goes, and when the run is over.
//
// Most of this file is a simulator. Ranks ask for batches, align them for a
// random time (in or out of order), report lengths, and carry out placements;
// the scanner finds batches faster or slower than the ranks align them. A
// rank's request and its done report reach the coordinator at once; the
// root's actions for a rank, and a rank's fragments, written reports and text
// for the root, are delivered at random times, in order between any two
// processes (as MPI delivers them) and in any order across them. Delivering
// requests and done reports at once only lets them overtake a rank's earlier
// written report, which explores more orders than MPI allows, not fewer.
// The oracle is independent of the code under test: the expected output
// is the header followed by every batch's text in batch order, built in
// memory, and each action is checked against what the simulator itself knows
// (which lengths have been reported, which batches are written, which ranks
// are waiting) at the moment the action is popped, and after every event that
// nothing the coordinator could already do (an answer, a placement) is held back.

#include "doctest/doctest.h"
#include "../../src/cohort_coord.h"
#include "../../src/offset_writer.h"
#include "run_in_child.h"
#include "temp_dir.h"

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstring>
#include <deque>
#include <random>
#include <signal.h>
#include <string>
#include <sys/wait.h>
#include <vector>

namespace {

const char *const WARN_R2_SHORT = "the 2nd file has fewer sequences.";
const char *const WARN_R1_SHORT = "the 1st file has fewer sequences.";
const char *const SCAN_ERROR = "malformed FASTQ record or read/decode error in the 1st input (record 7)";

// The bytes of batch `index`'s text (or of the header, index -1): a function of
// the index and the position, so a batch placed at a wrong offset or written
// from the wrong batch shows up in the output.
char text_byte(int64_t index, uint64_t pos)
{
    uint64_t x = (uint64_t)(index + 2) * 0x9e3779b97f4a7c15ULL + pos * 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 31;
    return (char)(' ' + x % 94);
}

std::string make_text(int64_t index, uint64_t len)
{
    std::string s((size_t)len, '\0');
    for (uint64_t i = 0; i < len; ++i) s[(size_t)i] = text_byte(index, i);
    return s;
}

// A batch descriptor as cohort_scan_next would give it, for batches that hold
// n_reads[k] reads; two inputs or one.
std::vector<cohort_desc_t> make_batches(const std::vector<int32_t> &n_reads, bool two_inputs,
                                        bool last_flag, std::mt19937_64 &rng)
{
    std::vector<cohort_desc_t> v;
    int64_t first = 0;
    uint64_t at[2] = {0, 0};
    for (size_t k = 0; k < n_reads.size(); ++k) {
        cohort_desc_t d;
        memset(&d, 0, sizeof d);
        d.index = (int64_t)k;
        d.first_read = first;
        d.n_reads = n_reads[k];
        d.n_bases = (int64_t)n_reads[k] * 150;
        for (int i = 0; i < (two_inputs ? 2 : 1); ++i) {
            d.ubeg[i] = at[i];
            at[i] += 1 + rng() % 5000;
            d.uend[i] = at[i];
        }
        d.first_name_hash = rng();
        d.last_name_hash = rng();
        d.last = (last_flag && k + 1 == n_reads.size()) ? 1 : 0;
        first += n_reads[k];
        v.push_back(d);
    }
    return v;
}

bool same_desc(const cohort_desc_t &a, const cohort_desc_t &b)
{
    return a.index == b.index && a.first_read == b.first_read && a.n_reads == b.n_reads &&
           a.n_bases == b.n_bases && a.ubeg[0] == b.ubeg[0] && a.ubeg[1] == b.ubeg[1] &&
           a.uend[0] == b.uend[0] && a.uend[1] == b.uend[1] &&
           a.first_name_hash == b.first_name_hash && a.last_name_hash == b.last_name_hash &&
           a.last == b.last;
}

cohort_desc_t zero_desc()
{
    cohort_desc_t d;
    memset(&d, 0, sizeof d);
    return d;
}

// The action kinds sent to a rank (the others are for the root, rank -1).
bool for_a_rank(coord_action_kind k)
{
    return k == CA_ASSIGN || k == CA_NO_MORE || k == CA_PLACE || k == CA_SEND_TEXT;
}

// The fields cohort_coord.h documents as unused by an action's kind hold their
// defaults: rank -1 for the root's actions, index -1, offset and len 0, d zero,
// message empty. The text of the first field that does not, or empty.
std::string bad_defaults(const coord_action_t &a)
{
    const bool has_index = a.kind == CA_ASSIGN || a.kind == CA_PLACE || a.kind == CA_SEND_TEXT;
    const bool has_place = a.kind == CA_PLACE || a.kind == CA_SEND_TEXT;
    const bool has_message = a.kind == CA_WARN || a.kind == CA_FAIL;
    const std::string kind = "action kind " + std::to_string((int)a.kind);
    if (!for_a_rank(a.kind) && a.rank != -1) return kind + ": rank is not -1";
    if (!has_index && a.index != -1) return kind + ": index is not -1";
    if (!has_place && (a.offset != 0 || a.len != 0)) return kind + ": offset or len is not 0";
    if (a.kind != CA_ASSIGN && !same_desc(a.d, zero_desc())) return kind + ": d is not zero";
    if (has_message == a.message.empty()) return kind + ": message is " + (has_message ? "empty" : "set");
    return std::string();
}

// One run to simulate.
struct scenario_t {
    int n_ranks = 1;
    bool file_mode = true;
    int window = 0;                    // 0: the default
    uint64_t header_len = 0;
    uint64_t block = 16;               // out_plan block size for file mode
    std::vector<cohort_desc_t> batches;
    std::vector<std::string> batch_warn;   // per batch; empty for none
    int end_status = 0;                // 0 or -2
    std::string end_msg;               // empty for NULL
    std::vector<uint64_t> lens;        // each batch's SAM text length
    int scan_weight = 5;
    std::vector<int> rank_weight, rank_depth;
    bool any_order = false;            // a rank may finish its batches out of order
};

// A message from a rank to the root. (A message from the root to a rank is
// the action itself.)
struct msg_t {
    enum kind_t { M_FRAGMENT, M_WRITTEN, M_TEXT } kind;
    int from;
    int64_t index;
    uint64_t offset, len;    // M_FRAGMENT: file range; M_TEXT: stream offset and length
};

msg_t rank_msg(msg_t::kind_t kind, int from, int64_t index, uint64_t offset, uint64_t len)
{
    msg_t m;
    m.kind = kind;
    m.from = from;
    m.index = index;
    m.offset = offset;
    m.len = len;
    return m;
}

struct sim_result_t {
    bool terminated = false;   // the event loop ran out of events within the step bound
    bool finish_seen = false;
    bool fail_seen = false;
    std::string fail_msg;
    std::vector<std::string> warns;
    std::string output;        // the file (file mode) or the stream (stream mode)
    int n_violations = 0;      // oracle checks that failed (each also reported by CHECK)
    // What the run exercised, so the random cases can show they are not vacuous.
    int n_out_of_order = 0;    // batches reported done before an earlier batch was
    int n_window_waits = 0;    // requests left waiting by the window with a batch found
    int n_zero_len = 0;        // batches with no text, placed or sent
    int n_idle_ranks = 0;      // ranks that were given no batch
    bool last_rule = false;    // a batch with `last` set was assigned
};

#define EXPECT(cond, what) do { if (!(cond)) violation(what); } while (0)

// The simulator. Every oracle check is a CHECK, counted in n_violations so the
// caller can stop at the first bad seed.
class simulator {
  public:
    explicit simulator(const scenario_t &s, uint64_t seed)
        : s_(s), rng_(seed), coord_(s.n_ranks, s.header_len, s.file_mode, s.window),
          ranks_((size_t)s.n_ranks), to_root_((size_t)s.n_ranks), no_more_sent_((size_t)s.n_ranks, 0)
    {
        const size_t nb = s.batches.size();
        assigned_.assign(nb, 0);
        owner_.assign(nb, -1);
        done_.assign(nb, false);
        issued_.assign(nb, 0);
        written_.assign(nb, false);
        expected_ = make_text(-1, s.header_len);
        offsets_.resize(nb);
        for (size_t k = 0; k < nb; ++k) {
            offsets_[k] = expected_.size();
            expected_ += make_text((int64_t)k, s.lens[k]);
        }
        file_.assign(expected_.size(), '\0');
        file_writer_.assign(expected_.size(), -2);   // -2: not written; -1: root; else rank
        file_body_.assign(expected_.size(), false);
        // The root writes the header before any batch.
        for (uint64_t i = 0; i < s.header_len; ++i) put_byte(i, expected_[(size_t)i], -1, false);
        if (!s.file_mode) stream_ = expected_.substr(0, (size_t)s.header_len);
        for (size_t k = 0; k < nb; ++k)
            if (!s.batch_warn[k].empty()) expected_warns_.push_back(s.batch_warn[k]);
        if (s.end_status == 0 && !s.end_msg.empty()) expected_warns_.push_back(s.end_msg);
    }

    sim_result_t run()
    {
        const long max_steps = 200000;
        long steps = 0;
        // Stop at the first failed check: later events would build on a wrong state.
        for (; steps < max_steps && !aborted_ && r_.n_violations == 0; ++steps) {
            if (!step()) break;
        }
        // No livelock: the run stops (no event can happen) within the bound.
        r_.terminated = steps < max_steps || r_.n_violations > 0;
        if (!r_.terminated) violation("the run did not stop within " + std::to_string(max_steps) + " events");
        if (r_.n_violations == 0) finish_checks();
        return r_;
    }

  private:
    struct rank_sim_t {
        bool requesting = false;     // this rank sent a request and has had no answer
        bool no_more = false;        // it received CA_NO_MORE
        std::vector<int64_t> inflight;   // assigned, not finished
        std::deque<coord_action_t> inbox;   // from the root, in order
        std::vector<int64_t> got;    // indices assigned to it, in order received
    };

    // Record a failed oracle check (EXPECT builds the message only on failure).
    void violation(const std::string &what)
    {
        ++r_.n_violations;
        FAIL_CHECK(what);
    }

    void put_byte(uint64_t pos, char c, int writer, bool body)
    {
        if (pos >= file_.size()) {
            EXPECT(false, "a write past the end of the output, at " + std::to_string(pos));
            return;
        }
        EXPECT(file_writer_[(size_t)pos] == -2, "byte " + std::to_string(pos) + " written twice");
        file_[(size_t)pos] = c;
        file_writer_[(size_t)pos] = writer;
        file_body_[(size_t)pos] = body;
    }

    // Check an event was accepted and route the actions it queued. A rejected
    // event ends the run, as the driver would abort it.
    void call(int rc, const char *event)
    {
        if (rc != 0) {
            violation(std::string(event) + " returned -1: " + coord_.error());
            aborted_ = true;
            return;
        }
        const bool finished_before_drain = coord_.finished();
        uint64_t total = s_.header_len;
        for (size_t k = 0; k < done_.size(); ++k)
            if (done_[k]) total += s_.lens[k];
        EXPECT(coord_.total_len() == total, "total_len() differs from the accepted done reports");
        EXPECT(coord_.failed() == (scan_ended_ && s_.end_status == -2), "failed() wrong after the event");
        EXPECT(coord_.error().empty(), "error() set after a legal event");
        drain_actions();
        EXPECT(finished_before_drain == r_.finish_seen, "finished() wrong before the action drain");
        EXPECT(coord_.finished() == finished_before_drain, "draining actions changed finished()");
        if (!r_.fail_seen && r_.n_violations == 0) check_prompt();
    }

    // Once an event's actions are drained, nothing the coordinator could do now
    // is left undone: no rank waits while a found batch is unassigned and inside
    // the window, or once the scan has ended with every batch assigned; and the
    // lowest batch not yet placed or sent is not one whose own and earlier
    // lengths are all known (in stream mode, while no text is asked for).
    void check_prompt()
    {
        const int64_t nb = (int64_t)s_.batches.size();
        const bool can_assign = n_assigned_ < n_found_ && n_assigned_ - lowest_unwritten() < effective_window();
        const bool can_end = scan_ended_ && n_assigned_ == nb;
        EXPECT(!(!waiting_.empty() && (can_assign || can_end)),
               "rank " + std::to_string(waiting_.empty() ? -1 : waiting_.front()) +
                   " left waiting with an answer due");
        int64_t k = 0;
        while (k < nb && issued_[(size_t)k]) ++k;
        if (k == nb || (!s_.file_mode && send_busy_)) return;
        bool known = true;
        for (int64_t j = 0; j <= k && known; ++j) known = done_[(size_t)j];
        EXPECT(!known, "batch " + std::to_string(k) + " not placed or sent although it could be");
    }

    // Lowest batch index not yet written, by the simulator's own count.
    int64_t lowest_unwritten() const
    {
        int64_t k = 0;
        while (k < (int64_t)written_.size() && written_[(size_t)k]) ++k;
        return k;
    }

    // The window, by the rule (2 * ranks + 2), not by asking the coordinator.
    int64_t effective_window() const
    {
        return s_.window == 0 ? 2 * (int64_t)s_.n_ranks + 2 : s_.window;
    }

    bool is_waiting(int rank) const
    {
        return std::find(waiting_.begin(), waiting_.end(), rank) != waiting_.end();
    }

    // An answer (CA_ASSIGN or CA_NO_MORE) goes to the rank that has waited
    // longest: requests are answered in the order they came.
    void answered(int rank, const char *what)
    {
        EXPECT(!waiting_.empty() && waiting_.front() == rank,
               std::string(what) + " to rank " + std::to_string(rank) + ", which is not the longest waiting");
        const auto it = std::find(waiting_.begin(), waiting_.end(), rank);
        if (it != waiting_.end()) waiting_.erase(it);
    }

    // Check every queued action against the oracle and route it. An action
    // that fails a check is not delivered: the seed stops there, so a wrong
    // index, offset or length never reaches a rank or the root's copy of the
    // text (where it would be used to index the expected bytes).
    void drain_actions()
    {
        // One event can answer each rank, place every batch, warn once and end once.
        const size_t max_actions = (size_t)s_.n_ranks + s_.batches.size() + 2;
        size_t n_actions = 0;
        coord_action_t a;
        while (coord_.pop_action(&a)) {
            if (n_actions++ == max_actions) {
                violation("action drain exceeded scenario bound of " + std::to_string(max_actions));
                aborted_ = true;
                return;
            }
            const int before = r_.n_violations;
            EXPECT(!r_.fail_seen && !r_.finish_seen, "an action after CA_FAIL or CA_FINISH");
            const std::string defaults = bad_defaults(a);
            EXPECT(defaults.empty(), defaults);
            if (for_a_rank(a.kind) && (a.rank < 0 || a.rank >= s_.n_ranks)) {
                EXPECT(false, "an action for rank " + std::to_string(a.rank) + ", which does not exist");
                aborted_ = true;
                return;
            }
            switch (a.kind) {
            case CA_ASSIGN: {
                const int64_t k = a.index;
                EXPECT(k == a.d.index, "CA_ASSIGN index differs from its descriptor's");
                EXPECT(k == n_assigned_, "batch " + std::to_string(k) + " assigned out of order");
                EXPECT(k >= 0 && k < n_found_, "batch " + std::to_string(k) + " assigned before it was found");
                if (k < 0 || k >= (int64_t)s_.batches.size()) break;
                EXPECT(same_desc(a.d, s_.batches[(size_t)k]), "CA_ASSIGN descriptor differs");
                EXPECT(assigned_[(size_t)k] == 0, "batch " + std::to_string(k) + " assigned twice");
                ++assigned_[(size_t)k];
                ++n_assigned_;
                owner_[(size_t)k] = a.rank;
                answered(a.rank, "CA_ASSIGN");
                EXPECT(k - lowest_unwritten() < effective_window(), "the window was exceeded");
                deliver(before, a);
                break;
            }
            case CA_NO_MORE:
                answered(a.rank, "CA_NO_MORE");
                EXPECT(scan_ended_, "CA_NO_MORE before the scan ended");
                EXPECT(n_assigned_ == (int64_t)s_.batches.size(), "CA_NO_MORE with batches unassigned");
                EXPECT(no_more_sent_[(size_t)a.rank] == 0, "CA_NO_MORE twice to one rank");
                ++no_more_sent_[(size_t)a.rank];
                deliver(before, a);
                break;
            case CA_PLACE:
            case CA_SEND_TEXT: {
                const int64_t k = a.index;
                EXPECT((a.kind == CA_PLACE) == s_.file_mode, "CA_PLACE in stream mode or CA_SEND_TEXT in file mode");
                if (k < 0 || k >= (int64_t)s_.batches.size()) {
                    EXPECT(false, "placement of an unknown batch");
                    aborted_ = true;
                    return;
                }
                for (int64_t j = 0; j <= k; ++j)
                    EXPECT(done_[(size_t)j], "batch " + std::to_string(k) + " placed before the length of batch " +
                                                 std::to_string(j) + " was known");
                EXPECT(a.offset == offsets_[(size_t)k], "batch " + std::to_string(k) + " placed at " +
                                                            std::to_string(a.offset) + ", not " +
                                                            std::to_string(offsets_[(size_t)k]));
                EXPECT(a.len == s_.lens[(size_t)k], "placement carries a wrong length");
                EXPECT(a.rank == owner_[(size_t)k], "placement sent to a rank that does not own the batch");
                EXPECT(issued_[(size_t)k] == 0, "batch placed twice");
                ++issued_[(size_t)k];
                if (a.len == 0) ++r_.n_zero_len;
                if (!s_.file_mode) {
                    EXPECT(!send_busy_, "two batches asked for at once in stream mode");
                    send_busy_ = true;
                }
                deliver(before, a);
                break;
            }
            case CA_WARN:
                r_.warns.push_back(a.message);
                break;
            case CA_FAIL:
                r_.fail_seen = true;
                r_.fail_msg = a.message;
                aborted_ = true;   // the driver ends the run here
                break;
            case CA_FINISH: {
                EXPECT(!r_.finish_seen, "CA_FINISH twice");
                r_.finish_seen = true;
                EXPECT(lowest_unwritten() == (int64_t)s_.batches.size(), "CA_FINISH before every batch was written");
                for (int r = 0; r < s_.n_ranks; ++r)
                    EXPECT(no_more_sent_[(size_t)r] == 1,
                           "CA_FINISH before rank " + std::to_string(r) + " was told no more");
                break;
            }
            }
            if (r_.n_violations != before) {
                aborted_ = true;
                return;
            }
        }
    }

    // Queue action `a` for its rank, unless a check on it failed (the
    // violation count moved past `before`): then stop the seed instead.
    void deliver(int before, const coord_action_t &a)
    {
        if (r_.n_violations != before) {
            aborted_ = true;
            return;
        }
        ranks_[(size_t)a.rank].inbox.push_back(a);
    }

    // One event, chosen at random among those that can happen now. False when
    // none can.
    bool step()
    {
        struct ev_t { int kind; int rank; int weight; };
        std::vector<ev_t> ev;
        if (!scan_ended_) ev.push_back({0, -1, s_.scan_weight});
        for (int r = 0; r < s_.n_ranks; ++r) {
            const rank_sim_t &rk = ranks_[(size_t)r];
            if (!rk.requesting && !rk.no_more && (int)rk.inflight.size() < s_.rank_depth[r])
                ev.push_back({1, r, 4});
            if (!rk.inflight.empty()) ev.push_back({2, r, s_.rank_weight[r]});
            if (!rk.inbox.empty()) ev.push_back({3, r, 6});
            if (!to_root_[(size_t)r].empty()) ev.push_back({4, r, 6});
        }
        if (ev.empty()) return false;
        int total = 0;
        for (const ev_t &e : ev) total += e.weight;
        int pick = (int)(rng_() % (uint64_t)total);
        size_t i = 0;
        while (pick >= ev[i].weight) pick -= ev[i++].weight;
        const ev_t e = ev[i];
        switch (e.kind) {
        case 0: scan_step(); break;
        case 1:
            ranks_[(size_t)e.rank].requesting = true;
            waiting_.push_back(e.rank);
            call(coord_.on_request(e.rank), "on_request");
            if (is_waiting(e.rank) && n_found_ > n_assigned_) ++r_.n_window_waits;
            break;
        case 2: finish_batch(e.rank); break;
        case 3: rank_receive(e.rank); break;
        case 4: root_receive(e.rank); break;
        }
        return true;
    }

    void scan_step()
    {
        const size_t k = (size_t)n_found_;
        if (k < s_.batches.size()) {
            ++n_found_;
            const std::string &w = s_.batch_warn[k];
            call(coord_.on_batch_found(s_.batches[k], w.empty() ? NULL : w.c_str()), "on_batch_found");
            return;
        }
        scan_ended_ = true;
        const int rc = coord_.on_scan_end(s_.end_status, s_.end_msg.empty() ? NULL : s_.end_msg.c_str());
        call(rc, "on_scan_end");
    }

    void finish_batch(int r)
    {
        rank_sim_t &rk = ranks_[(size_t)r];
        const size_t i = s_.any_order ? (size_t)(rng_() % rk.inflight.size()) : 0;
        const int64_t k = rk.inflight[i];
        rk.inflight.erase(rk.inflight.begin() + (long)i);
        for (int64_t j = 0; j < k; ++j)
            if (!done_[(size_t)j]) {
                ++r_.n_out_of_order;
                break;
            }
        done_[(size_t)k] = true;
        call(coord_.on_done(r, k, s_.lens[(size_t)k]), "on_done");
    }

    // Rank r handles the next message from the root.
    void rank_receive(int r)
    {
        rank_sim_t &rk = ranks_[(size_t)r];
        const coord_action_t a = rk.inbox.front();
        rk.inbox.pop_front();
        switch (a.kind) {
        case CA_ASSIGN:
            EXPECT(rk.requesting, "a rank received a batch it did not ask for");
            EXPECT(!rk.no_more, "a batch received after CA_NO_MORE");
            // read_source's order: batch 0 (input_start) is a rank's first, and
            // a batch with `last` set (input_end) its last.
            if (a.index == 0) EXPECT(rk.got.empty(), "batch 0 is not its rank's first");
            if (!rk.got.empty()) {
                EXPECT(rk.got.back() < a.index, "a rank's batches out of order");
                EXPECT(!s_.batches[(size_t)rk.got.back()].last, "a batch after the last batch on its rank");
            }
            rk.got.push_back(a.index);
            if (s_.batches[(size_t)a.index].last) r_.last_rule = true;
            rk.requesting = false;
            rk.inflight.push_back(a.index);
            break;
        case CA_NO_MORE:
            EXPECT(rk.requesting, "CA_NO_MORE without a request");
            rk.requesting = false;
            rk.no_more = true;
            break;
        case CA_PLACE: {
            EXPECT(done_[(size_t)a.index], "a rank placed a batch it has not finished");
            const std::string text = make_text(a.index, a.len);
            const out_plan_t p = out_plan(a.offset, a.len, s_.block);
            // The owner writes the body; the head and the tail, each when it is
            // not empty, go to the root, followed by the WRITTEN report.
            for (uint64_t i = 0; i < p.body_len; ++i)
                put_byte(p.body_off + i, text[(size_t)(p.head_len + i)], r, true);
            if (p.head_len > 0) to_root_[(size_t)r].push_back(rank_msg(msg_t::M_FRAGMENT, r, a.index, a.offset, p.head_len));
            if (p.tail_len > 0)
                to_root_[(size_t)r].push_back(
                    rank_msg(msg_t::M_FRAGMENT, r, a.index, p.body_off + p.body_len, p.tail_len));
            to_root_[(size_t)r].push_back(rank_msg(msg_t::M_WRITTEN, r, a.index, 0, 0));
            break;
        }
        case CA_SEND_TEXT:
            EXPECT(done_[(size_t)a.index], "a rank sent the text of a batch it has not finished");
            to_root_[(size_t)r].push_back(rank_msg(msg_t::M_TEXT, r, a.index, a.offset, a.len));
            break;
        default:
            EXPECT(false, "a rank received an action meant for the root");
        }
    }

    // The root handles the next message from rank `from`.
    void root_receive(int from)
    {
        const msg_t m = to_root_[(size_t)from].front();
        to_root_[(size_t)from].pop_front();
        switch (m.kind) {
        case msg_t::M_FRAGMENT: {
            const std::string text = make_text(m.index, s_.lens[(size_t)m.index]);
            const uint64_t at = m.offset - offsets_[(size_t)m.index];
            for (uint64_t i = 0; i < m.len; ++i) put_byte(m.offset + i, text[(size_t)(at + i)], -1, false);
            break;
        }
        case msg_t::M_WRITTEN:
            written_[(size_t)m.index] = true;
            call(coord_.on_written(from, m.index), "on_written");
            break;
        case msg_t::M_TEXT:
            EXPECT(m.offset == stream_.size(), "stream text out of order");
            stream_ += make_text(m.index, m.len);
            written_[(size_t)m.index] = true;
            send_busy_ = false;
            call(coord_.on_written(from, m.index), "on_written");
            break;
        }
    }

    void finish_checks()
    {
        const size_t nb = s_.batches.size();
        if (s_.end_status == -2) {
            EXPECT(r_.fail_seen, "a scan error was not reported");
            EXPECT(r_.fail_msg == (s_.end_msg.empty() ? std::string("malformed record or read error in the input")
                                                      : s_.end_msg),
                   "the scan error's text changed: " + r_.fail_msg);
            EXPECT(!r_.finish_seen, "CA_FINISH after a scan error");
            EXPECT(coord_.failed(), "failed() is false after CA_FAIL");
            const uint64_t total = coord_.total_len();
            EXPECT(coord_.on_request(0) == -1, "an event after CA_FAIL was accepted");
            EXPECT(coord_.total_len() == total, "total_len() changed after rejection");
            EXPECT(coord_.error() == "a request after the scan failed", "wrong diagnostic after rejection");
            EXPECT(coord_.failed() && !coord_.finished(), "wrong status after rejection");
            // Warnings found before the error were all forwarded, in order.
            std::vector<std::string> want;
            for (size_t k = 0; k < nb; ++k)
                if (!s_.batch_warn[k].empty()) want.push_back(s_.batch_warn[k]);
            EXPECT(r_.warns == want, "warnings before the scan error differ");
            return;
        }
        EXPECT(r_.finish_seen, "the run did not finish");
        EXPECT(coord_.finished() && !coord_.failed(), "finished() / failed() wrong at the end");
        EXPECT(r_.warns == expected_warns_, "the warnings forwarded differ from the scan's");
        for (size_t k = 0; k < nb; ++k) {
            EXPECT(assigned_[k] == 1, "batch " + std::to_string(k) + " assigned " + std::to_string(assigned_[k]) + " times");
            EXPECT(issued_[k] == 1, "batch " + std::to_string(k) + " placed " + std::to_string(issued_[k]) + " times");
        }
        for (int r = 0; r < s_.n_ranks; ++r) {
            const rank_sim_t &rk = ranks_[(size_t)r];
            EXPECT(rk.no_more && rk.inbox.empty() && to_root_[(size_t)r].empty() && rk.inflight.empty(),
                   "rank " + std::to_string(r) + " left with work or messages");
            if (rk.got.empty()) ++r_.n_idle_ranks;
        }
        EXPECT(coord_.total_len() == expected_.size(), "total_len() is not the output's length");
        coord_action_t a;
        EXPECT(!coord_.pop_action(&a), "an action left after CA_FINISH");
        if (s_.file_mode) {
            r_.output = file_;
            for (size_t i = 0; i < file_writer_.size(); ++i)
                if (file_writer_[i] == -2) {
                    EXPECT(false, "a hole in the output at " + std::to_string(i));
                    break;
                }
            // No block that holds body bytes is written by two processes.
            for (uint64_t b0 = 0; b0 < file_.size(); b0 += s_.block) {
                const uint64_t b1 = std::min<uint64_t>(b0 + s_.block, file_.size());
                bool body = false;
                int w = file_writer_[(size_t)b0];
                bool mixed = false;
                for (uint64_t i = b0; i < b1; ++i) {
                    body = body || file_body_[(size_t)i];
                    mixed = mixed || file_writer_[(size_t)i] != w;
                }
                EXPECT(!(body && mixed), "a block with body bytes written by two processes");
            }
        } else {
            r_.output = stream_;
        }
        EXPECT(r_.output == expected_, "the output is not the header and the batches in order");
    }

    const scenario_t &s_;
    std::mt19937_64 rng_;
    cohort_coord coord_;
    std::vector<rank_sim_t> ranks_;
    std::vector<std::deque<msg_t>> to_root_;
    std::deque<int> waiting_;          // ranks the coordinator owes an answer, in the order they asked
    std::vector<int> no_more_sent_;    // per rank: CA_NO_MORE received
    std::vector<int> assigned_, issued_;
    std::vector<int> owner_;
    std::vector<bool> done_, written_;
    std::vector<uint64_t> offsets_;
    std::string expected_, file_, stream_;
    std::vector<int> file_writer_;
    std::vector<bool> file_body_;
    std::vector<std::string> expected_warns_;
    int64_t n_found_ = 0, n_assigned_ = 0;
    bool scan_ended_ = false, send_busy_ = false, aborted_ = false;
    sim_result_t r_;
};

// A random scenario for `n_ranks` ranks in the given output mode.
scenario_t random_scenario(std::mt19937_64 &rng, bool file_mode, int n_ranks)
{
    scenario_t s;
    s.n_ranks = n_ranks;
    s.file_mode = file_mode;
    s.window = rng() % 4 == 0 ? (int)(1 + rng() % 3) : 0;
    s.header_len = rng() % 5 == 0 ? 0 : rng() % 300;
    static const uint64_t blocks[] = {1, 16, 64, 512};
    s.block = blocks[rng() % 4];
    const size_t nb = rng() % 8 == 0 ? 0 : 1 + rng() % 30;
    std::vector<int32_t> n_reads;
    for (size_t k = 0; k < nb; ++k) n_reads.push_back((int32_t)(1 + rng() % 40));
    const bool last_flag = rng() % 2 == 0;
    s.batches = make_batches(n_reads, rng() % 2 == 0, last_flag, rng);
    s.batch_warn.assign(nb, std::string());
    if (nb > 0 && last_flag && rng() % 2 == 0) s.batch_warn[nb - 1] = WARN_R2_SHORT;
    const int end = (int)(rng() % 10);
    if (end == 0) {
        s.end_status = -2;
        s.end_msg = rng() % 2 == 0 ? SCAN_ERROR : "";
    } else if (end <= 3) {
        s.end_msg = WARN_R1_SHORT;
    }
    for (size_t k = 0; k < nb; ++k) {
        const int shape = (int)(rng() % 10);
        uint64_t len;
        if (shape == 0) len = 0;
        else if (shape == 1) len = s.block * (1 + rng() % 4);
        else if (shape == 2) len = 1 + rng() % 8;
        else len = rng() % 1500;
        s.lens.push_back(len);
    }
    s.scan_weight = (int)(1 + rng() % 30);
    for (int r = 0; r < n_ranks; ++r) {
        // Some ranks are much slower than others, so fast ones finish early.
        s.rank_weight.push_back(rng() % 4 == 0 ? 1 : (int)(2 + rng() % 12));
        s.rank_depth.push_back((int)(1 + rng() % 3));
    }
    s.any_order = rng() % 2 == 0;
    return s;
}

// Run `n_seeds` random scenarios; stop at the first that breaks an invariant.
// Then check that the scenarios reached every case the simulator is for.
void run_random(bool file_mode, uint64_t seed0, int n_seeds)
{
    int out_of_order = 0, window_waits = 0, zero_len = 0, idle_ranks = 0, last_rule = 0;
    int failed = 0, finished = 0, empty_runs = 0, warned = 0, multi_rank = 0;
    for (int i = 0; i < n_seeds; ++i) {
        const uint64_t seed = seed0 + (uint64_t)i;
        std::mt19937_64 rng(seed);
        const int n_ranks = 1 + (int)(rng() % 8);
        const scenario_t s = random_scenario(rng, file_mode, n_ranks);
        INFO("seed=" << seed << " ranks=" << s.n_ranks << " batches=" << s.batches.size()
                     << " window=" << s.window << " block=" << s.block << " end=" << s.end_status);
        simulator sim(s, seed * 7919 + 1);
        const sim_result_t r = sim.run();
        if (r.n_violations > 0) return;
        out_of_order += r.n_out_of_order;
        window_waits += r.n_window_waits;
        zero_len += r.n_zero_len;
        idle_ranks += r.n_idle_ranks;
        last_rule += r.last_rule;
        failed += r.fail_seen;
        finished += r.finish_seen;
        empty_runs += s.batches.empty();
        warned += !r.warns.empty();
        multi_rank += s.n_ranks > 1;
    }
    CHECK(out_of_order > 0);
    CHECK(window_waits > 0);
    CHECK(zero_len > 0);
    CHECK(idle_ranks > 0);
    CHECK(last_rule > 0);
    CHECK(failed > 0);
    CHECK(finished > 0);
    CHECK(empty_runs > 0);
    CHECK(warned > 0);
    CHECK(multi_rank > 0);
}

// Run `n` one-rank scenarios from `seed0`, with the scan much slower or much
// faster than the rank.
void run_one_rank(uint64_t seed0, int n)
{
    for (uint64_t seed = seed0; seed < seed0 + (uint64_t)n; ++seed) {
        std::mt19937_64 rng(seed);
        scenario_t s = random_scenario(rng, seed % 2 == 0, 1);
        s.scan_weight = seed % 3 == 0 ? 1 : 60;
        INFO("seed=" << seed);
        simulator sim(s, seed);
        if (sim.run().n_violations > 0) break;
    }
}

// Pop exactly the independently expected actions, failing without an unbounded drain.
std::vector<coord_action_t> pop_all(cohort_coord &c, size_t expected_count)
{
    std::vector<coord_action_t> v;
    coord_action_t a;
    for (size_t i = 0; i < expected_count; ++i) {
        REQUIRE(c.pop_action(&a));
        v.push_back(a);
    }
    REQUIRE_FALSE(c.pop_action(&a));
    return v;
}

std::vector<cohort_desc_t> simple_batches(size_t n, bool last_flag = false)
{
    std::mt19937_64 rng(n);
    return make_batches(std::vector<int32_t>(n, 4), true, last_flag, rng);
}

// A differential check of the event rules. Random events, most legal and some
// not, are fed to the coordinator, and an independent model of the rules
// decides whether each must be accepted and what it must queue. The simulator
// above makes legal events only; this reaches every rejection, in every batch
// state and in both modes, and checks that after one nothing is accepted.
struct model_result_t {
    std::string mismatch;   // the first disagreement with the model, or empty
    int n_rejected = 0;     // runs that ended with a rejected event
    int n_failed = 0;       // runs that ended with a scan error
    int n_finished = 0;     // runs that ended with CA_FINISH
};

enum model_state { MS_FOUND, MS_ASSIGNED, MS_DONE, MS_ISSUED, MS_WRITTEN };

model_result_t model_run(uint64_t seed)
{
    std::mt19937_64 rng(seed);
    model_result_t res;
    const int n_ranks = 1 + (int)(rng() % 4);
    const bool file_mode = rng() % 2 == 0;
    const int window_arg = rng() % 3 == 0 ? (int)(1 + rng() % 3) : 0;
    const int64_t window = window_arg != 0 ? window_arg : 2 * (int64_t)n_ranks + 2;
    const uint64_t header_len = rng() % 50;
    cohort_coord c(n_ranks, header_len, file_mode, window_arg);

    // The model: per batch found, its state, owner and length; the ranks
    // waiting, in the order they asked; the ranks told there are no more.
    std::vector<int> state, owner;
    std::vector<uint64_t> len;
    std::vector<cohort_desc_t> descs;
    std::deque<int> waiting;
    std::vector<char> no_more((size_t)n_ranks, 0);
    bool scan_ended = false, last_found = false, finished = false;
    int64_t reads = 0;
    uint64_t at = 0;
    // The lowest batch whose state is below `s` (the number of batches found if none).
    const auto lowest_below = [&](int s) {
        int64_t k = 0;
        while (k < (int64_t)state.size() && state[(size_t)k] >= s) ++k;
        return k;
    };
    const auto next_desc = [&] {
        cohort_desc_t d = zero_desc();
        d.index = (int64_t)state.size();
        d.first_read = reads;
        d.n_reads = 2;
        d.ubeg[0] = at;
        d.uend[0] = at + 10;
        d.last = rng() % 6 == 0;
        return d;
    };
    const auto pick = [&](int s) {   // a random batch in state s, or -1
        std::vector<int64_t> v;
        for (size_t k = 0; k < state.size(); ++k)
            if (state[k] == s) v.push_back((int64_t)k);
        return v.empty() ? (int64_t)-1 : v[(size_t)(rng() % v.size())];
    };
    const auto free_rank = [&] {     // a rank that may ask, or -1
        std::vector<int> v;
        for (int r = 0; r < n_ranks; ++r)
            if (!no_more[(size_t)r] && std::find(waiting.begin(), waiting.end(), r) == waiting.end())
                v.push_back(r);
        return v.empty() ? -1 : v[(size_t)(rng() % v.size())];
    };
    // Once stopped, every event the model would accept now is rejected and
    // queues nothing.
    const auto check_stopped = [&](const char *after) {
        std::string first = c.error();
        const uint64_t total = c.total_len();
        const auto tried = [&](const char *event, int rc) {
            if (rc != -1) res.mismatch = std::string(event) + " accepted after " + after;
            if (first.empty()) first = std::string(event) + " after the scan failed";
            if (c.error() != first) res.mismatch = std::string("diagnostic changed after ") + after;
            if (c.total_len() != total) res.mismatch = std::string("total_len() changed after ") + after;
            if (!c.failed()) res.mismatch = std::string("failed() is false after ") + after;
            if (c.finished()) res.mismatch = std::string("finished() is true after ") + after;
            coord_action_t a;
            if (c.pop_action(&a)) res.mismatch = std::string("an action queued after ") + after;
        };
        const int r = free_rank();
        if (r >= 0) tried("a request", c.on_request(r));
        const int64_t k_done = pick(MS_ASSIGNED);
        if (k_done >= 0) tried("a batch done", c.on_done(owner[(size_t)k_done], k_done, 1));
        const int64_t k_written = pick(MS_ISSUED);
        if (k_written >= 0) tried("a batch written", c.on_written(owner[(size_t)k_written], k_written));
        if (!scan_ended && !last_found) tried("a batch found", c.on_batch_found(next_desc(), NULL));
        if (!scan_ended) tried("the scan's end", c.on_scan_end(0, NULL));
    };

    for (int step = 0; step < 300 && !finished && res.mismatch.empty(); ++step) {
        const int64_t n = (int64_t)state.size();
        const bool want_legal = rng() % 24 != 0;
        const int ev = (int)(rng() % 5);
        const auto any_rank = [&] { return (int)(rng() % (uint64_t)(n_ranks + 2)) - 1; };   // -1 .. n_ranks
        int rc = 0, status = 0, event_rank = 0;
        bool legal = false;
        if (ev == 0) {   // a batch found
            if (want_legal && (scan_ended || last_found)) continue;
            cohort_desc_t d = next_desc();
            if (!want_legal) {
                if (rng() % 2 == 0) d.index += 1;
                else d.first_read += 1;
            }
            legal = !scan_ended && !last_found && d.index == n && d.first_read == reads;
            rc = c.on_batch_found(d, NULL);
            if (rc == 0 && legal) {
                state.push_back(MS_FOUND);
                descs.push_back(d);
                owner.push_back(-1);
                len.push_back(0);
                reads += d.n_reads;
                at = d.uend[0];
                last_found = d.last != 0;
            }
        } else if (ev == 1) {   // the scan's end
            if (want_legal && (scan_ended || rng() % 4 != 0)) continue;
            status = want_legal ? (rng() % 6 == 0 ? -2 : 0) : (rng() % 2 == 0 ? 0 : 1);
            legal = !scan_ended && status != 1;
            rc = c.on_scan_end(status, status == -2 ? SCAN_ERROR : NULL);
            if (rc == 0 && legal) scan_ended = true;
        } else if (ev == 2) {   // a request
            const int rank = want_legal ? free_rank() : any_rank();
            event_rank = rank;
            if (want_legal && rank < 0) continue;
            legal = rank >= 0 && rank < n_ranks && !no_more[(size_t)rank] &&
                    std::find(waiting.begin(), waiting.end(), rank) == waiting.end();
            rc = c.on_request(rank);
            if (rc == 0 && legal) waiting.push_back(rank);
        } else {   // a batch done (3) or written (4)
            const int need = ev == 3 ? MS_ASSIGNED : MS_ISSUED;
            int64_t k;
            int rank;
            if (want_legal) {
                k = pick(need);
                if (k < 0) continue;
                rank = owner[(size_t)k];
            } else {
                // Mostly the owner, so the event is wrong only in the batch's state.
                k = (int64_t)(rng() % (uint64_t)(n + 2)) - 1;
                rank = k >= 0 && k < n && owner[(size_t)k] >= 0 && rng() % 4 != 0 ? owner[(size_t)k] : any_rank();
            }
            legal = rank >= 0 && rank < n_ranks && k >= 0 && k < n && state[(size_t)k] == need &&
                    owner[(size_t)k] == rank;
            const uint64_t l = rng() % 20;
            event_rank = rank;
            rc = ev == 3 ? c.on_done(rank, k, l) : c.on_written(rank, k);
            if (rc == 0 && legal) {
                state[(size_t)k] = ev == 3 ? MS_DONE : MS_WRITTEN;
                if (ev == 3) len[(size_t)k] = l;
            }
        }
        const std::string at_step = "step " + std::to_string(step) + ", event " + std::to_string(ev) + ": ";
        const int64_t nb = (int64_t)state.size();   // with a batch this event found
        // Accepted done reports count even if their text cannot be placed or sent yet.
        uint64_t total = header_len;
        for (const uint64_t l : len) total += l;
        if (c.total_len() != total) {
            res.mismatch = at_step + "total_len() differs from the accepted done reports";
            break;
        }
        // An event returns 0 or exactly -1 (src/cohort_coord.h).
        if (rc != (legal ? 0 : -1)) {
            res.mismatch = at_step + (legal ? "a legal event rejected: " + c.error()
                                      : rc == 0 ? std::string("an impossible event accepted")
                                                : "an impossible event returned " + std::to_string(rc) + ", not -1");
            break;
        }
        if (rc != 0) {
            if (c.error().empty() || ((ev == 2 || ev == 3 || ev == 4) && event_rank < 0 &&
                                     c.error().find("rank " + std::to_string(event_rank) + " ") == std::string::npos)) {
                res.mismatch = at_step + "the first rejection has no diagnostic identifying its cause";
                break;
            }
            if (!c.failed() || c.finished()) {
                res.mismatch = at_step + "wrong status immediately after rejection";
                break;
            }
            ++res.n_rejected;
            check_stopped("-1");
            break;
        }
        if (!c.error().empty() || c.failed() != (status == -2)) {
            res.mismatch = at_step + "wrong error or failed() immediately after an accepted event";
            break;
        }
        const bool finished_before_drain = c.finished();
        if (status == -2) {
            if (finished_before_drain) {
                res.mismatch = at_step + "finished() true immediately after scan error";
                break;
            }
            coord_action_t a;
            if (!c.pop_action(&a) || a.kind != CA_FAIL || a.message != SCAN_ERROR || !bad_defaults(a).empty())
                res.mismatch = at_step + "the scan error did not queue CA_FAIL first";
            ++res.n_failed;
            check_stopped("CA_FAIL");
            break;
        }
        coord_action_t a;
        while (res.mismatch.empty() && c.pop_action(&a)) {
            const std::string bad = bad_defaults(a);
            if (!bad.empty()) {
                res.mismatch = at_step + bad;
                break;
            }
            if (finished) res.mismatch = at_step + "an action after CA_FINISH";
            if (for_a_rank(a.kind) && (a.rank < 0 || a.rank >= n_ranks)) {
                res.mismatch = at_step + "an action for a rank that does not exist";
                break;
            }
            const int64_t k = a.index;
            switch (a.kind) {
            case CA_ASSIGN:
                if (waiting.empty() || waiting.front() != a.rank) res.mismatch = at_step + "CA_ASSIGN not to the longest waiting";
                else if (k != lowest_below(MS_ASSIGNED) || k >= nb || !same_desc(a.d, descs[(size_t)k]))
                    res.mismatch = at_step + "CA_ASSIGN out of order";
                else if (k - lowest_below(MS_WRITTEN) >= window) res.mismatch = at_step + "the window was exceeded";
                else {
                    state[(size_t)k] = MS_ASSIGNED;
                    owner[(size_t)k] = a.rank;
                    waiting.pop_front();
                }
                break;
            case CA_NO_MORE:
                if (waiting.empty() || waiting.front() != a.rank || !scan_ended || lowest_below(MS_ASSIGNED) != nb)
                    res.mismatch = at_step + "CA_NO_MORE not due";
                no_more[(size_t)a.rank] = 1;
                if (!waiting.empty()) waiting.pop_front();
                break;
            case CA_PLACE:
            case CA_SEND_TEXT: {
                uint64_t off = header_len;
                for (int64_t j = 0; j < k && j < nb; ++j) off += len[(size_t)j];
                // File mode: any batch whose own and earlier lengths are known,
                // in any order (pop_action promises none between placements).
                // Stream mode: the lowest unwritten batch, one at a time.
                const bool due = k >= 0 && k < nb && state[(size_t)k] == MS_DONE &&
                                 (file_mode ? k < lowest_below(MS_DONE)
                                            : k == lowest_below(MS_ISSUED) && lowest_below(MS_WRITTEN) == k);
                if ((a.kind == CA_PLACE) != file_mode || !due || a.rank != owner[(size_t)k] ||
                    a.len != len[(size_t)k] || a.offset != off)
                    res.mismatch = at_step + "a wrong CA_PLACE or CA_SEND_TEXT";
                else state[(size_t)k] = MS_ISSUED;
                break;
            }
            case CA_FINISH:
                if (!scan_ended || lowest_below(MS_WRITTEN) != nb ||
                    std::count(no_more.begin(), no_more.end(), 1) != n_ranks)
                    res.mismatch = at_step + "CA_FINISH not due";
                finished = true;
                ++res.n_finished;
                break;
            default:
                res.mismatch = at_step + "an unexpected action";
            }
        }
        if (!res.mismatch.empty()) break;
        // finished() turns true in the event that queues CA_FINISH, not
        // before (say, while text is still pending) and not after.
        if (finished_before_drain != finished || c.finished() != finished) {
            res.mismatch = at_step + "finished() differs from expected completion before or after the drain";
            break;
        }
        // Nothing due is held back: an answer, a placement, CA_FINISH.
        const int64_t na = lowest_below(MS_ASSIGNED), ni = lowest_below(MS_ISSUED), nw = lowest_below(MS_WRITTEN);
        if (!waiting.empty() && ((na < nb && na - nw < window) || (na == nb && scan_ended)))
            res.mismatch = at_step + "a request left unanswered";
        else if (ni < nb && state[(size_t)ni] == MS_DONE && (file_mode || nw == ni))
            res.mismatch = at_step + "a batch left unplaced";
        else if (!finished && scan_ended && nw == nb && std::count(no_more.begin(), no_more.end(), 1) == n_ranks)
            res.mismatch = at_step + "CA_FINISH held back";
    }
    return res;
}

// Run `n_seeds` model runs; stop at the first disagreement, then check the
// runs reached a rejection, a scan error and a finish.
void run_model(uint64_t seed0, int n_seeds)
{
    model_result_t all;
    for (int i = 0; i < n_seeds; ++i) {
        const model_result_t r = model_run(seed0 + (uint64_t)i);
        if (!r.mismatch.empty()) {
            FAIL_CHECK("seed " << seed0 + (uint64_t)i << ": " << r.mismatch);
            return;
        }
        all.n_rejected += r.n_rejected;
        all.n_failed += r.n_failed;
        all.n_finished += r.n_finished;
    }
    CHECK(all.n_rejected > 0);
    CHECK(all.n_failed > 0);
    CHECK(all.n_finished > 0);
}

#undef EXPECT

} // namespace

TEST_SUITE("unit/cohort_coord")
{

// Each random case runs few enough seeds to stay within the unit-test time
// budget in the slower builds (-O0, sanitizers) too.
TEST_CASE("random runs in file mode write the header and every batch in order, each once (1)")
{
    run_random(true, 1000, 63);
}

TEST_CASE("random runs in file mode write the header and every batch in order, each once (2)")
{
    run_random(true, 1063, 62);
}

TEST_CASE("random runs in file mode write the header and every batch in order, each once (3)")
{
    run_random(true, 2000, 63);
}

TEST_CASE("random runs in file mode write the header and every batch in order, each once (4)")
{
    run_random(true, 2063, 62);
}

TEST_CASE("random runs in stream mode write the header and every batch in order, one at a time (1)")
{
    run_random(false, 5000, 63);
}

TEST_CASE("random runs in stream mode write the header and every batch in order, one at a time (2)")
{
    run_random(false, 5063, 62);
}

TEST_CASE("random runs in stream mode write the header and every batch in order, one at a time (3)")
{
    run_random(false, 6000, 63);
}

TEST_CASE("random runs in stream mode write the header and every batch in order, one at a time (4)")
{
    run_random(false, 6063, 62);
}

TEST_CASE("random runs on one rank, with the scan slower and faster than the rank (1)")
{
    run_one_rank(9000, 60);
}

TEST_CASE("random runs on one rank, with the scan slower and faster than the rank (2)")
{
    run_one_rank(9060, 60);
}

TEST_CASE("a batch is placed only once its length and every earlier one are known")
{
    cohort_coord c(2, 100, true);
    const std::vector<cohort_desc_t> b = simple_batches(3, true);
    for (const cohort_desc_t &d : b) REQUIRE(c.on_batch_found(d, NULL) == 0);
    REQUIRE(c.on_scan_end(0, NULL) == 0);
    REQUIRE(c.on_request(0) == 0);
    REQUIRE(c.on_request(1) == 0);
    std::vector<coord_action_t> a = pop_all(c, 2);
    REQUIRE(a.size() == 2);
    CHECK((a[0].kind == CA_ASSIGN && a[0].rank == 0 && a[0].index == 0));
    CHECK((a[1].kind == CA_ASSIGN && a[1].rank == 1 && a[1].index == 1));
    REQUIRE(c.on_request(1) == 0);   // rank 1 reads ahead
    a = pop_all(c, 1);
    REQUIRE(a.size() == 1);
    CHECK((a[0].kind == CA_ASSIGN && a[0].rank == 1 && a[0].index == 2 && a[0].d.last == 1));

    // Batch 1 finishes first: nothing can be placed until batch 0's length is known.
    REQUIRE(c.on_done(1, 1, 40) == 0);
    // The length counts every batch reported done, placed or not, before any pop.
    CHECK(c.total_len() == 140);
    CHECK(pop_all(c, 0).empty());
    REQUIRE(c.on_done(0, 0, 25) == 0);
    CHECK(c.total_len() == 165);
    a = pop_all(c, 2);
    REQUIRE(a.size() == 2);
    // Both are due; pop_action promises no order between them, so check them by batch.
    std::sort(a.begin(), a.end(), [](const coord_action_t &x, const coord_action_t &y) { return x.index < y.index; });
    CHECK((a[0].kind == CA_PLACE && a[0].rank == 0 && a[0].index == 0 && a[0].offset == 100 && a[0].len == 25));
    CHECK((a[1].kind == CA_PLACE && a[1].rank == 1 && a[1].index == 1 && a[1].offset == 125 && a[1].len == 40));
    REQUIRE(c.on_done(1, 2, 0) == 0);   // a batch with no text is placed too
    CHECK(c.total_len() == 165);
    a = pop_all(c, 1);
    REQUIRE(a.size() == 1);
    CHECK((a[0].kind == CA_PLACE && a[0].index == 2 && a[0].offset == 165 && a[0].len == 0));
    CHECK(c.total_len() == 165);

    // The ranks ask again: there is nothing left.
    REQUIRE(c.on_request(0) == 0);
    REQUIRE(c.on_request(1) == 0);
    a = pop_all(c, 2);
    REQUIRE(a.size() == 2);
    CHECK((a[0].kind == CA_NO_MORE && a[0].rank == 0));
    CHECK((a[1].kind == CA_NO_MORE && a[1].rank == 1));
    // Not finished until every batch is written.
    REQUIRE(c.on_written(1, 1) == 0);
    CHECK_FALSE(c.finished());
    REQUIRE(c.on_written(1, 2) == 0);
    CHECK_FALSE(c.finished());
    CHECK(pop_all(c, 0).empty());
    REQUIRE(c.on_written(0, 0) == 0);
    CHECK(c.finished()); // completion starts when CA_FINISH is queued, before it is popped
    a = pop_all(c, 1);
    REQUIRE(a.size() == 1);
    CHECK(a[0].kind == CA_FINISH);
    CHECK(c.finished());
    CHECK_FALSE(c.failed());
}

TEST_CASE("random legal and illegal events agree with an independent model of the rules (1)")
{
    run_model(1, 2000);
}

TEST_CASE("random legal and illegal events agree with an independent model of the rules (2)")
{
    run_model(2001, 2000);
}

TEST_CASE("random legal and illegal events agree with an independent model of the rules (3)")
{
    run_model(100001, 2000);
}

TEST_CASE("random legal and illegal events agree with an independent model of the rules (4)")
{
    run_model(102001, 2000);
}

TEST_CASE("stream mode asks for one batch's text at a time, in order")
{
    cohort_coord c(2, 10, false);
    const std::vector<cohort_desc_t> b = simple_batches(2);
    for (const cohort_desc_t &d : b) REQUIRE(c.on_batch_found(d, NULL) == 0);
    REQUIRE(c.on_request(0) == 0);
    REQUIRE(c.on_request(1) == 0);
    std::vector<coord_action_t> a = pop_all(c, 2);
    REQUIRE(a.size() == 2);
    CHECK((a[0].kind == CA_ASSIGN && a[0].rank == 0 && a[0].index == 0));
    CHECK((a[1].kind == CA_ASSIGN && a[1].rank == 1 && a[1].index == 1));
    REQUIRE(c.on_done(1, 1, 7) == 0);
    CHECK(c.total_len() == 17);
    CHECK(pop_all(c, 0).empty());
    REQUIRE(c.on_done(0, 0, 3) == 0);
    CHECK(c.total_len() == 20);
    CHECK_FALSE(c.finished());
    a = pop_all(c, 1);
    REQUIRE(a.size() == 1);
    CHECK((a[0].kind == CA_SEND_TEXT && a[0].rank == 0 && a[0].index == 0 && a[0].offset == 10 && a[0].len == 3));
    REQUIRE(c.on_written(0, 0) == 0);
    CHECK(c.total_len() == 20);
    CHECK_FALSE(c.finished());
    a = pop_all(c, 1);
    REQUIRE(a.size() == 1);
    CHECK((a[0].kind == CA_SEND_TEXT && a[0].rank == 1 && a[0].index == 1 && a[0].offset == 13 && a[0].len == 7));
}

TEST_CASE("no batch is assigned past the window")
{
    cohort_coord c(1, 0, true, 2);
    CHECK(c.window() == 2);
    const std::vector<cohort_desc_t> b = simple_batches(4);
    for (const cohort_desc_t &d : b) REQUIRE(c.on_batch_found(d, NULL) == 0);
    REQUIRE(c.on_request(0) == 0);
    std::vector<coord_action_t> a = pop_all(c, 1);
    REQUIRE(a.size() == 1);
    CHECK((a[0].kind == CA_ASSIGN && a[0].index == 0));
    REQUIRE(c.on_request(0) == 0);
    a = pop_all(c, 1);
    REQUIRE(a.size() == 1);
    CHECK((a[0].kind == CA_ASSIGN && a[0].index == 1));
    REQUIRE(c.on_request(0) == 0);   // batches 0 and 1 are out: the window is full
    CHECK(pop_all(c, 0).empty());
    REQUIRE(c.on_done(0, 0, 5) == 0);
    a = pop_all(c, 1);                  // placed, but not yet written
    REQUIRE(a.size() == 1);
    CHECK((a[0].kind == CA_PLACE && a[0].index == 0));
    REQUIRE(c.on_written(0, 0) == 0);
    a = pop_all(c, 1);
    REQUIRE(a.size() == 1);
    CHECK((a[0].kind == CA_ASSIGN && a[0].index == 2));
}

TEST_CASE("the default window is 2 * ranks + 2")
{
    CHECK(cohort_coord::default_window(1) == 4);
    CHECK(cohort_coord::default_window(2) == 6);
    CHECK(cohort_coord::default_window(8) == 18);
    CHECK(cohort_coord::default_window(INT_MAX) == INT_MAX);
    CHECK(cohort_coord(3, 0, true).window() == 8);
}

TEST_CASE("a run with no batches tells every rank there are none and finishes")
{
    for (int order = 0; order < 2; ++order) SUBCASE(order == 0 ? "scan first / file output" : "requests first / stream output") {
        cohort_coord c(3, 50, order == 0);
        if (order == 0) REQUIRE(c.on_scan_end(0, NULL) == 0);
        for (int r = 0; r < 3; ++r) REQUIRE(c.on_request(r) == 0);
        if (order == 1) {
            CHECK_FALSE(c.finished());
            CHECK(pop_all(c, 0).empty());   // requests wait for the scan
            REQUIRE(c.on_scan_end(0, NULL) == 0);
        }
        CHECK(c.finished());
        CHECK(c.total_len() == 50);
        const std::vector<coord_action_t> a = pop_all(c, 4);
        REQUIRE(a.size() == 4);
        for (int r = 0; r < 3; ++r) CHECK((a[(size_t)r].kind == CA_NO_MORE && a[(size_t)r].rank == r));
        CHECK(a[3].kind == CA_FINISH);
        CHECK(c.total_len() == 50);
    }
}

TEST_CASE("a rejected event preserves queued completion")
{
    for (int mode = 0; mode < 2; ++mode) SUBCASE(mode == 0 ? "file output" : "stream output") {
        for (int order = 0; order < 2; ++order) SUBCASE(order == 0 ? "scan first" : "requests first") {
            for (int n_ranks : {1, 3}) SUBCASE(n_ranks == 1 ? "one rank" : "three ranks") {
                CAPTURE(mode);
                CAPTURE(order);
                CAPTURE(n_ranks);
                cohort_coord c(n_ranks, 50, mode == 0);
                if (order == 0) REQUIRE(c.on_scan_end(0, NULL) == 0);
                for (int rank = 0; rank < n_ranks; ++rank) REQUIRE(c.on_request(rank) == 0);
                if (order == 1) REQUIRE(c.on_scan_end(0, NULL) == 0);
                CHECK(c.finished());
                CHECK_FALSE(c.failed());
                CHECK(c.error().empty());
                CHECK(c.total_len() == 50);

                REQUIRE(c.on_request(n_ranks - 1) == -1);
                CHECK(c.failed());
                CHECK(c.finished());
                CHECK(c.total_len() == 50);
                const std::string why = "rank " + std::to_string(n_ranks - 1) +
                    " asked for a batch after it was told there are no more";
                CHECK(c.error() == why);
                const std::vector<coord_action_t> a = pop_all(c, (size_t)n_ranks + 1);
                for (int rank = 0; rank < n_ranks; ++rank) {
                    CHECK(a[(size_t)rank].kind == CA_NO_MORE);
                    CHECK(a[(size_t)rank].rank == rank);
                    CHECK(bad_defaults(a[(size_t)rank]).empty());
                }
                CHECK(a.back().kind == CA_FINISH);
                CHECK(bad_defaults(a.back()).empty());
                CHECK(c.failed());
                CHECK(c.finished());
                CHECK(c.error() == why);
                CHECK(c.total_len() == 50);
            }
        }
    }
}

TEST_CASE("requests are answered in the order they came, not by rank")
{
    const std::vector<cohort_desc_t> b = simple_batches(3);
    cohort_coord c(3, 0, true);
    for (const int r : {2, 0, 1}) REQUIRE(c.on_request(r) == 0);
    CHECK(pop_all(c, 0).empty());
    for (int k = 0; k < 3; ++k) {
        REQUIRE(c.on_batch_found(b[(size_t)k], NULL) == 0);
        const std::vector<coord_action_t> a = pop_all(c, 1);
        REQUIRE(a.size() == 1);
        CHECK((a[0].kind == CA_ASSIGN && a[0].index == k && a[0].rank == (k == 0 ? 2 : k == 1 ? 0 : 1)));
    }

    cohort_coord e(3, 0, false);
    for (const int r : {1, 2, 0}) REQUIRE(e.on_request(r) == 0);
    REQUIRE(e.on_scan_end(0, NULL) == 0);
    CHECK(e.finished());
    const std::vector<coord_action_t> a = pop_all(e, 4);
    REQUIRE(a.size() == 4);
    CHECK((a[0].kind == CA_NO_MORE && a[0].rank == 1));
    CHECK((a[1].kind == CA_NO_MORE && a[1].rank == 2));
    CHECK((a[2].kind == CA_NO_MORE && a[2].rank == 0));
    CHECK(a[3].kind == CA_FINISH);
}

TEST_CASE("the first batch may start anywhere; the others where the previous ended")
{
    const uint64_t shifts[][2] = {
        {7, 9},
        {(uint64_t)UINT32_MAX + 7, 2 * (uint64_t)UINT32_MAX + 9},
    };
    for (int large = 0; large < 2; ++large) SUBCASE(large ? "input ranges above 4 GiB" : "small input ranges") {
        std::vector<cohort_desc_t> b = simple_batches(2);
        // Each input starts independently; later batches must retain both 64-bit ranges.
        for (cohort_desc_t &d : b)
            for (int i = 0; i < 2; ++i) {
                d.ubeg[i] += shifts[large][i];
                d.uend[i] += shifts[large][i];
            }
        for (int mode = 0; mode < 2; ++mode) SUBCASE(mode == 0 ? "file output" : "stream output") {
            cohort_coord c(1, 0, mode == 0);
            REQUIRE(c.on_batch_found(b[0], NULL) == 0);
            REQUIRE(c.on_batch_found(b[1], NULL) == 0);
            REQUIRE(c.on_request(0) == 0);
            REQUIRE(c.on_request(0) == 0);
            const std::vector<coord_action_t> a = pop_all(c, 2);
            for (size_t k = 0; k < a.size(); ++k) {
                CHECK(a[k].kind == CA_ASSIGN);
                CHECK(a[k].rank == 0);
                CHECK(a[k].index == (int64_t)k);
                CHECK(same_desc(a[k].d, b[k]));
                CHECK(bad_defaults(a[k]).empty());
            }
            CHECK_FALSE(c.failed());
            CHECK_FALSE(c.finished());
            CHECK(c.error().empty());
            CHECK(c.total_len() == 0);
        }
    }
}

TEST_CASE("a 4 GiB gap in either input is rejected without changing queued actions")
{
    const std::vector<cohort_desc_t> b = simple_batches(2);
    for (int input = 0; input < 2; ++input) SUBCASE(input == 0 ? "1st input gap" : "2nd input gap") {
        cohort_desc_t gap = b[1];
        gap.ubeg[input] += 1ULL << 32;
        gap.uend[input] += 1ULL << 32;
        for (int mode = 0; mode < 2; ++mode) SUBCASE(mode == 0 ? "file output" : "stream output") {
            cohort_coord c(1, 100, mode == 0);
            REQUIRE(c.on_batch_found(b[0], NULL) == 0);
            REQUIRE(c.on_request(0) == 0);
            REQUIRE(c.total_len() == 100);
            CHECK(c.on_batch_found(gap, WARN_R2_SHORT) == -1);
            CHECK(c.total_len() == 100);
            CHECK(c.failed());
            CHECK_FALSE(c.finished());
            CHECK(c.error() == "batch 1 found not starting where the previous batch ended");
            const std::string first = c.error();
            const std::vector<coord_action_t> a = pop_all(c, 1);
            CHECK(a[0].kind == CA_ASSIGN);
            CHECK(a[0].rank == 0);
            CHECK(a[0].index == 0);
            CHECK(same_desc(a[0].d, b[0]));
            CHECK(bad_defaults(a[0]).empty());
            CHECK(c.on_request(0) == -1);
            CHECK(c.error() == first);
            CHECK(c.total_len() == 100);
            CHECK(c.failed());
            CHECK_FALSE(c.finished());
            CHECK(pop_all(c, 0).empty());
        }
    }
}

TEST_CASE("a 4 GiB header retains its full length and first output offset")
{
    const uint64_t header = 1ULL << 32;
    const std::vector<cohort_desc_t> b = simple_batches(1);
    // Metadata only: neither the header nor the batch's output is allocated.
    for (int mode = 0; mode < 2; ++mode) SUBCASE(mode == 0 ? "file output" : "stream output") {
        cohort_coord c(1, header, mode == 0);
        CHECK(c.total_len() == header);
        CHECK_FALSE(c.failed());
        CHECK_FALSE(c.finished());
        CHECK(c.error().empty());
        REQUIRE(c.on_batch_found(b[0], NULL) == 0);
        REQUIRE(c.on_request(0) == 0);
        std::vector<coord_action_t> a = pop_all(c, 1);
        CHECK(a[0].kind == CA_ASSIGN);
        CHECK(a[0].rank == 0);
        CHECK(a[0].index == 0);
        CHECK(same_desc(a[0].d, b[0]));
        CHECK(bad_defaults(a[0]).empty());
        CHECK(c.total_len() == header);
        REQUIRE(c.on_done(0, 0, 1) == 0);
        CHECK(c.total_len() == header + 1);
        CHECK_FALSE(c.failed());
        CHECK_FALSE(c.finished());
        CHECK(c.error().empty());
        a = pop_all(c, 1);
        CHECK(a[0].kind == (mode == 0 ? CA_PLACE : CA_SEND_TEXT));
        CHECK(a[0].rank == 0);
        CHECK(a[0].index == 0);
        CHECK(a[0].offset == header);
        CHECK(a[0].len == 1);
        CHECK(bad_defaults(a[0]).empty());
        CHECK(c.total_len() == header + 1);
    }
}

TEST_CASE("a length that just fits the output is accepted")
{
    const std::vector<cohort_desc_t> b = simple_batches(3);
    for (int mode = 0; mode < 2; ++mode) SUBCASE(mode == 0 ? "file output" : "stream output") {
        INFO((mode == 0 ? "file mode" : "stream mode"));
        const coord_action_kind write = mode == 0 ? CA_PLACE : CA_SEND_TEXT;
        cohort_coord c(3, 100, mode == 0);
        for (const cohort_desc_t &d : b) REQUIRE(c.on_batch_found(d, NULL) == 0);
        REQUIRE(c.on_request(0) == 0);
        REQUIRE(c.on_request(1) == 0);
        REQUIRE(c.on_request(2) == 0);
        std::vector<coord_action_t> a = pop_all(c, 3);
        REQUIRE(a.size() == 3);
        for (size_t k = 0; k < a.size(); ++k) {
            CHECK((a[k].kind == CA_ASSIGN && a[k].rank == (int)k && a[k].index == (int64_t)k));
            CHECK(same_desc(a[k].d, b[k]));
            CHECK(bad_defaults(a[k]).empty());
        }
        REQUIRE(c.on_done(0, 0, UINT64_MAX - 200) == 0);
        CHECK(c.total_len() == UINT64_MAX - 100);
        CHECK_FALSE(c.failed());
        a = pop_all(c, 1);
        REQUIRE(a.size() == 1);
        CHECK(a[0].kind == write);
        CHECK(a[0].rank == 0);
        CHECK(a[0].index == 0);
        CHECK(a[0].offset == 100);
        CHECK(a[0].len == UINT64_MAX - 200); // the action itself must retain all 64 bits
        CHECK(bad_defaults(a[0]).empty());

        REQUIRE(c.on_done(1, 1, 100) == 0);   // the header is 100 bytes
        CHECK(c.total_len() == UINT64_MAX);
        CHECK_FALSE(c.failed());
        if (mode == 1) {
            // The next stream batch waits until the previous text is written.
            CHECK(pop_all(c, 0).empty());
            REQUIRE(c.on_written(0, 0) == 0);
            CHECK(c.total_len() == UINT64_MAX);
            CHECK_FALSE(c.failed());
        }
        // The batch that reaches the end of the output is placed or sent too.
        a = pop_all(c, 1);
        REQUIRE(a.size() == 1);
        CHECK(a[0].kind == write);
        CHECK(a[0].rank == 1);
        CHECK(a[0].index == 1);
        CHECK(a[0].offset == UINT64_MAX - 100);
        CHECK(a[0].len == 100);
        CHECK(bad_defaults(a[0]).empty());

        // Zero still fits after the total reaches the 64-bit boundary.
        REQUIRE(c.on_done(2, 2, 0) == 0);
        CHECK(c.total_len() == UINT64_MAX);
        CHECK_FALSE(c.failed());
        if (mode == 1) {
            // Batch 1 is still sending; zero-length text must not bypass it.
            CHECK(pop_all(c, 0).empty());
            REQUIRE(c.on_written(1, 1) == 0);
            CHECK(c.total_len() == UINT64_MAX);
            CHECK_FALSE(c.failed());
        }
        a = pop_all(c, 1);
        REQUIRE(a.size() == 1);
        CHECK(a[0].kind == write);
        CHECK(a[0].rank == 2);
        CHECK(a[0].index == 2);
        CHECK(a[0].offset == UINT64_MAX);
        CHECK(a[0].len == 0);
        CHECK(bad_defaults(a[0]).empty());
    }
}

TEST_CASE("an unissued done report counts toward the output overflow limit")
{
    const std::vector<cohort_desc_t> b = simple_batches(2);
    for (int mode = 0; mode < 2; ++mode) SUBCASE(mode == 0 ? "file output" : "stream output") {
        INFO((mode == 0 ? "file mode" : "stream mode"));
        cohort_coord c(2, 100, mode == 0);
        for (const cohort_desc_t &d : b) REQUIRE(c.on_batch_found(d, NULL) == 0);
        REQUIRE(c.on_request(0) == 0);
        REQUIRE(c.on_request(1) == 0);
        const std::vector<coord_action_t> assigned = pop_all(c, 2);
        REQUIRE(assigned.size() == 2);
        for (size_t k = 0; k < assigned.size(); ++k) {
            CHECK((assigned[k].kind == CA_ASSIGN && assigned[k].rank == (int)k && assigned[k].index == (int64_t)k));
            CHECK(same_desc(assigned[k].d, b[k]));
            CHECK(bad_defaults(assigned[k]).empty());
        }
        // Batch 1's accepted length counts before batch 0's length is known.
        REQUIRE(c.on_done(1, 1, UINT64_MAX - 200) == 0);
        CHECK(c.total_len() == UINT64_MAX - 100);
        CHECK_FALSE(c.failed());
        CHECK(pop_all(c, 0).empty());
        CHECK(c.on_done(0, 0, 101) == -1); // only 100 more bytes fit
        CHECK(c.total_len() == UINT64_MAX - 100);
        CHECK(c.failed());
        CHECK_FALSE(c.finished());
        CHECK_MESSAGE(c.error().find("overflows the output") != std::string::npos, c.error());
        CHECK(pop_all(c, 0).empty());
    }
}

TEST_CASE("the scan's warnings are queued when they come, and its error ends the run")
{
    const std::vector<cohort_desc_t> b = simple_batches(2, true);
    std::vector<coord_action_t> a;
    for (int mode = 0; mode < 2; ++mode) SUBCASE(mode == 0 ? "file output" : "stream output") {
        INFO((mode == 0 ? "file mode" : "stream mode"));
        // A warning follows earlier events' actions, but precedes replies
        // allowed by its own event: a single process prints it as it reads.
        cohort_coord c(1, 0, mode == 0);
        REQUIRE(c.on_batch_found(b[0], NULL) == 0);
        REQUIRE(c.on_request(0) == 0);   // leave batch 0's assignment queued
        REQUIRE(c.on_request(0) == 0);   // waits for batch 1
        REQUIRE(c.on_batch_found(b[1], WARN_R2_SHORT) == 0);
        a = pop_all(c, 3);
        REQUIRE(a.size() == 3);
        CHECK((a[0].kind == CA_ASSIGN && a[0].rank == 0 && a[0].index == 0));
        CHECK(same_desc(a[0].d, b[0]));
        CHECK((a[1].kind == CA_WARN && a[1].rank == -1 && a[1].message == WARN_R2_SHORT));
        CHECK((a[2].kind == CA_ASSIGN && a[2].rank == 0 && a[2].index == 1));
        CHECK(same_desc(a[2].d, b[1]));
        for (const coord_action_t &action : a) CHECK(bad_defaults(action).empty());
        REQUIRE(c.on_request(0) == 0);   // waits for the scan's end
        REQUIRE(c.on_scan_end(0, WARN_R1_SHORT) == 0);
        a = pop_all(c, 2);
        REQUIRE(a.size() == 2);
        CHECK((a[0].kind == CA_WARN && a[0].rank == -1 && a[0].message == WARN_R1_SHORT));
        CHECK((a[1].kind == CA_NO_MORE && a[1].rank == 0));
        for (const coord_action_t &action : a) CHECK(bad_defaults(action).empty());

        // The scan-end path must preserve a pre-existing prefix too.
        cohort_coord end(1, 0, mode == 0);
        REQUIRE(end.on_batch_found(b[0], NULL) == 0);
        REQUIRE(end.on_request(0) == 0); // leave the assignment queued
        REQUIRE(end.on_request(0) == 0);
        REQUIRE(end.on_scan_end(0, WARN_R1_SHORT) == 0);
        a = pop_all(end, 3);
        REQUIRE(a.size() == 3);
        CHECK((a[0].kind == CA_ASSIGN && a[0].rank == 0 && a[0].index == 0));
        CHECK(same_desc(a[0].d, b[0]));
        CHECK((a[1].kind == CA_WARN && a[1].rank == -1 && a[1].message == WARN_R1_SHORT));
        CHECK((a[2].kind == CA_NO_MORE && a[2].rank == 0));
        for (const coord_action_t &action : a) CHECK(bad_defaults(action).empty());

        // With no request pending, each warning still belongs to its event.
        cohort_coord w(1, 0, mode == 0);
        REQUIRE(w.on_batch_found(b[0], WARN_R2_SHORT) == 0);
        a = pop_all(w, 1);
        REQUIRE(a.size() == 1);
        CHECK((a[0].kind == CA_WARN && a[0].rank == -1 && a[0].message == WARN_R2_SHORT));
        REQUIRE(w.on_batch_found(b[1], NULL) == 0);
        CHECK(pop_all(w, 0).empty());
        REQUIRE(w.on_scan_end(0, WARN_R1_SHORT) == 0);
        a = pop_all(w, 1);
        REQUIRE(a.size() == 1);
        CHECK((a[0].kind == CA_WARN && a[0].rank == -1 && a[0].message == WARN_R1_SHORT));

        // A pending request cannot consume another batch while the window is
        // full, but its warning still belongs to this event's drain.
        cohort_coord full(1, 0, mode == 0, 1);
        REQUIRE(full.on_batch_found(b[0], NULL) == 0);
        REQUIRE(full.on_request(0) == 0);
        a = pop_all(full, 1);
        REQUIRE(a.size() == 1);
        REQUIRE(a[0].kind == CA_ASSIGN);
        REQUIRE(same_desc(a[0].d, b[0]));
        REQUIRE(full.on_request(0) == 0);
        REQUIRE(pop_all(full, 0).empty());
        REQUIRE(full.on_batch_found(b[1], WARN_R2_SHORT) == 0);
        a = pop_all(full, 1);
        REQUIRE(a.size() == 1); // no assignment or reply while batch 0 is out
        CHECK((a[0].kind == CA_WARN && a[0].rank == -1 && a[0].message == WARN_R2_SHORT));
        REQUIRE(full.on_scan_end(0, WARN_R1_SHORT) == 0);
        a = pop_all(full, 1);
        REQUIRE(a.size() == 1); // the scan end cannot answer the window-blocked request either
        CHECK((a[0].kind == CA_WARN && a[0].rank == -1 && a[0].message == WARN_R1_SHORT));
        CHECK(bad_defaults(a[0]).empty());

        // The request stays pending and is answered when batch 0 frees the window.
        REQUIRE(full.on_done(0, 0, 5) == 0);
        a = pop_all(full, 1);
        REQUIRE(a.size() == 1);
        CHECK(a[0].kind == (mode == 0 ? CA_PLACE : CA_SEND_TEXT));
        CHECK((a[0].rank == 0 && a[0].index == 0 && a[0].offset == 0 && a[0].len == 5));
        CHECK(bad_defaults(a[0]).empty());
        REQUIRE(full.on_written(0, 0) == 0);
        a = pop_all(full, 1);
        REQUIRE(a.size() == 1);
        CHECK((a[0].kind == CA_ASSIGN && a[0].rank == 0 && a[0].index == 1));
        CHECK(same_desc(a[0].d, b[1]));
        CHECK(bad_defaults(a[0]).empty());

        // The error preserves the queued assignment's complete descriptor and
        // adds only CA_FAIL, even when it must supply a default error message.
        const char *messages[] = {SCAN_ERROR, NULL};
        for (const char *message : messages) SUBCASE(message == NULL ? "default scan error" : "explicit scan error") {
            CAPTURE(message == NULL);
            cohort_coord e(2, 0, mode == 0);
            REQUIRE(e.on_batch_found(b[0], NULL) == 0);
            REQUIRE(e.on_request(0) == 0);
            REQUIRE(e.on_request(1) == 0);
            REQUIRE(e.on_scan_end(-2, message) == 0);
            CHECK(e.failed());
            CHECK_FALSE(e.finished());
            CHECK(e.error().empty()); // no event was wrong
            a = pop_all(e, 2);
            REQUIRE(a.size() == 2);
            CHECK((a[0].kind == CA_ASSIGN && a[0].rank == 0 && a[0].index == 0));
            CHECK(same_desc(a[0].d, b[0]));
            CHECK((a[1].kind == CA_FAIL && a[1].rank == -1));
            CHECK_FALSE(a[1].message.empty());
            if (message != NULL) CHECK(a[1].message == message);
            CHECK(e.failed());
            CHECK_FALSE(e.finished());
            CHECK(e.error().empty()); // no event was wrong
        }
    }

    for (int mode = 0; mode < 2; ++mode) SUBCASE(mode == 0 ? "file output" : "stream output") {
        for (bool pending : {false, true}) SUBCASE(pending ? "request pending" : "no request pending") {
            for (const char *message : {SCAN_ERROR, static_cast<const char *>(NULL)}) SUBCASE(message == NULL ? "default scan error" : "explicit scan error") {
                CAPTURE(mode);
                CAPTURE(pending);
                CAPTURE(message == NULL);
                cohort_coord g(1, 0, mode == 0);
                if (pending) REQUIRE(g.on_request(0) == 0);
                REQUIRE(pop_all(g, 0).empty());
                REQUIRE(g.on_scan_end(-2, message) == 0);
                CHECK(g.failed());
                CHECK_FALSE(g.finished());
                CHECK(g.error().empty());
                CHECK(g.total_len() == 0);
                a = pop_all(g, 1);
                REQUIRE(a.size() == 1);
                CHECK(a[0].kind == CA_FAIL);
                CHECK(a[0].rank == -1);
                CHECK_FALSE(a[0].message.empty());
                if (message != NULL) CHECK(a[0].message == message);
                CHECK(bad_defaults(a[0]).empty());
            }
        }
    }
}

TEST_CASE("a scan failure preserves queued batch warnings")
{
    const std::vector<cohort_desc_t> b = simple_batches(1);
    for (int mode = 0; mode < 2; ++mode) SUBCASE(mode == 0 ? "file output" : "stream output") {
        for (bool pending : {false, true}) SUBCASE(pending ? "request pending" : "no request pending") {
            cohort_coord c(1, 0, mode == 0);
            if (pending) REQUIRE(c.on_request(0) == 0);
            REQUIRE(c.on_batch_found(b[0], WARN_R2_SHORT) == 0);
            REQUIRE(c.on_scan_end(-2, SCAN_ERROR) == 0);
            CHECK(c.failed());
            CHECK_FALSE(c.finished());
            CHECK(c.error().empty());
            CHECK(c.total_len() == 0);
            const std::vector<coord_action_t> a = pop_all(c, pending ? 3 : 2);
            CHECK(a[0].kind == CA_WARN);
            CHECK(a[0].message == WARN_R2_SHORT);
            CHECK(bad_defaults(a[0]).empty());
            if (pending) {
                CHECK(a[1].kind == CA_ASSIGN);
                CHECK(a[1].rank == 0);
                CHECK(a[1].index == 0);
                CHECK(same_desc(a[1].d, b[0]));
                CHECK(bad_defaults(a[1]).empty());
            }
            CHECK(a.back().kind == CA_FAIL);
            CHECK(a.back().message == SCAN_ERROR);
            CHECK(bad_defaults(a.back()).empty());
            CHECK(c.failed());
            CHECK_FALSE(c.finished());
            CHECK(c.error().empty());
            CHECK(c.total_len() == 0);
        }
    }
}

TEST_CASE("equal warning text from separate events is not deduplicated")
{
    const std::vector<cohort_desc_t> b = simple_batches(1);
    for (int mode = 0; mode < 2; ++mode) SUBCASE(mode == 0 ? "file output" : "stream output") {
        for (bool drain_first : {false, true}) SUBCASE(drain_first ? "first warning drained" : "first warning queued") {
            CAPTURE(mode);
            CAPTURE(drain_first);
            cohort_coord c(1, 0, mode == 0);
            REQUIRE(c.on_batch_found(b[0], WARN_R2_SHORT) == 0);
            if (drain_first) {
                const std::vector<coord_action_t> first = pop_all(c, 1);
                CHECK(first[0].kind == CA_WARN);
                CHECK(first[0].message == WARN_R2_SHORT);
                CHECK(bad_defaults(first[0]).empty());
            }
            REQUIRE(c.on_scan_end(0, WARN_R2_SHORT) == 0);
            const std::vector<coord_action_t> a = pop_all(c, drain_first ? 1 : 2);
            for (const coord_action_t &warning : a) {
                CHECK(warning.kind == CA_WARN);
                CHECK(warning.message == WARN_R2_SHORT);
                CHECK(bad_defaults(warning).empty());
            }
            CHECK_FALSE(c.failed());
            CHECK_FALSE(c.finished());
            CHECK(c.error().empty());
            CHECK(c.total_len() == 0);
        }
    }
}

TEST_CASE("after -1 or CA_FAIL, every event is rejected and queues nothing")
{
    const std::vector<cohort_desc_t> b = simple_batches(3);
    // Each event is legal in the state `prepared` leaves: batch 0 placed or
    // sent for, batch 1 assigned, batch 2 not yet found, the scan not ended.
    struct event_t {
        const char *name;   // as check_live names it
        const char *variant;   // distinct labels for the two scan-end statuses
        int (*call)(cohort_coord &, const std::vector<cohort_desc_t> &);
    };
    const event_t events[] = {
        {"a batch found", "a batch found", [](cohort_coord &c, const std::vector<cohort_desc_t> &v) { return c.on_batch_found(v[2], WARN_R2_SHORT); }},
        {"the scan's end", "successful scan end", [](cohort_coord &c, const std::vector<cohort_desc_t> &) { return c.on_scan_end(0, WARN_R1_SHORT); }},
        {"the scan's end", "scan error", [](cohort_coord &c, const std::vector<cohort_desc_t> &) { return c.on_scan_end(-2, SCAN_ERROR); }},
        {"a request", "a request", [](cohort_coord &c, const std::vector<cohort_desc_t> &) { return c.on_request(0); }},
        {"a batch done", "a batch done", [](cohort_coord &c, const std::vector<cohort_desc_t> &) { return c.on_done(1, 1, 5); }},
        {"a batch written", "a batch written", [](cohort_coord &c, const std::vector<cohort_desc_t> &) { return c.on_written(0, 0); }},
    };
    // Every field of two queues, in order.
    const auto same_queue = [](const std::vector<coord_action_t> &x, const std::vector<coord_action_t> &y) {
        if (x.size() != y.size()) return false;
        for (size_t i = 0; i < x.size(); ++i)
            if (x[i].kind != y[i].kind || x[i].rank != y[i].rank || x[i].index != y[i].index ||
                x[i].offset != y[i].offset || x[i].len != y[i].len || x[i].message != y[i].message ||
                !same_desc(x[i].d, y[i].d))
                return false;
        return true;
    };
    for (int mode = 0; mode < 2; ++mode) SUBCASE(mode == 0 ? "file output" : "stream output") {
        // Leaves its actions queued: two assignments and batch 0's placement
        // or send.
        const auto prepared = [&b](cohort_coord &c) {
            REQUIRE(c.on_batch_found(b[0], NULL) == 0);
            REQUIRE(c.on_batch_found(b[1], NULL) == 0);
            REQUIRE(c.on_request(0) == 0);
            REQUIRE(c.on_request(1) == 0);
            REQUIRE(c.on_done(0, 0, 5) == 0);
        };
        for (const event_t &ev : events) SUBCASE(ev.variant) {
            const std::string where = std::string(mode == 0 ? "file mode: " : "stream mode: ") + ev.variant;
            INFO(where);
            // Without the stop, the event is accepted.
            SUBCASE("live event control") {
                cohort_coord c(2, 100, mode == 0);
                prepared(c);
                const std::vector<coord_action_t> a = pop_all(c, 3);
                REQUIRE(a.size() == 3);
                CHECK(a[2].kind == (mode == 0 ? CA_PLACE : CA_SEND_TEXT));
                CHECK(ev.call(c, b) == 0);
            }
            // The expected queue comes from BEFORE the stop, so corruption by
            // the first stop cannot also corrupt the oracle. Drain copies only
            // until the later event has tested preservation of the live queue.
            SUBCASE("after protocol rejection") {
                cohort_coord c(2, 100, mode == 0);
                prepared(c);
                cohort_coord before = c;
                const std::vector<coord_action_t> want = pop_all(before, 3);
                REQUIRE(want.size() == 3);
                const uint64_t total_before = c.total_len();
                REQUIRE(total_before == 105); // header plus the accepted five-byte batch
                REQUIRE(c.on_request(7) == -1);
                const std::string first = c.error();
                CHECK(first == "a request: rank 7 is not one of the 2 ranks");
                CHECK(c.total_len() == total_before);
                CHECK(c.failed());
                CHECK_FALSE(c.finished());
                cohort_coord stopped = c;
                CHECK(same_queue(pop_all(stopped, 3), want));
                CHECK(ev.call(c, b) == -1);
                CHECK(c.total_len() == total_before);
                CHECK(c.error() == first);
                CHECK(c.failed());
                CHECK_FALSE(c.finished());
                CHECK(same_queue(pop_all(c, 3), want));
            }
            // A scan error adds only an independently expected CA_FAIL; every
            // field of every earlier action must survive both stop events.
            SUBCASE("after scan failure") {
                cohort_coord c(2, 100, mode == 0);
                prepared(c);
                cohort_coord before = c;
                std::vector<coord_action_t> want = pop_all(before, 3);
                REQUIRE(want.size() == 3);
                coord_action_t failure{};
                failure.kind = CA_FAIL;
                failure.rank = -1;
                failure.index = -1;
                failure.message = SCAN_ERROR;
                want.push_back(failure);
                const uint64_t total_before = c.total_len();
                REQUIRE(total_before == 105);
                REQUIRE(c.on_scan_end(-2, SCAN_ERROR) == 0);
                CHECK(c.total_len() == total_before);
                CHECK(c.error().empty());
                CHECK(c.failed());
                CHECK_FALSE(c.finished());
                cohort_coord stopped = c;
                CHECK(same_queue(pop_all(stopped, 4), want));
                CHECK(ev.call(c, b) == -1);
                CHECK(c.total_len() == total_before);
                CHECK(c.error() == std::string(ev.name) + " after the scan failed");
                CHECK(c.failed());
                CHECK_FALSE(c.finished());
                CHECK(same_queue(pop_all(c, 4), want));
            }
        }
    }
}

TEST_CASE("impossible events are rejected and stop the coordinator")
{
    const std::vector<cohort_desc_t> b = simple_batches(3, true);
    typedef const std::vector<cohort_desc_t> &batches_t;
    enum { FILE_MODE = 1, STREAM_MODE = 2, BOTH = 3 };
    struct case_t {
        const char *name;
        int modes;   // the output modes the case runs in
        size_t expected_actions;   // two assignments plus writes/replies from setup
        // Legal events that set the case up: each must be accepted.
        std::vector<int> (*setup)(cohort_coord &, batches_t);
        // The impossible event.
        int (*bad)(cohort_coord &, batches_t);
        // Text error() must contain: the case was rejected for its own reason.
        const char *why;
        const char *why_stream;   // in stream mode, if it differs
    };
    // The batch after b[2] (whose `last` is set), for the case that finds one.
    static auto after_last = [](batches_t v) {
        cohort_desc_t d = v[2];
        d.index = 3;
        d.first_read += d.n_reads;
        d.ubeg[0] = d.uend[0];
        d.ubeg[1] = d.uend[1];
        d.last = 0;
        return d;
    };
    // Batch 2, with one field wrong.
    static auto altered = [](batches_t v, int what) {
        cohort_desc_t d = v[2];
        switch (what) {
        case 0: d.first_read += 1; break;
        case 1: d.ubeg[0] += 1; break;
        case 2: d.ubeg[1] += 1; break;
        case 3: d.n_reads = 0; break;
        case 4: d.uend[0] = d.ubeg[0] - 1; break;
        default: d.uend[1] = d.ubeg[1] - 1; break;   // ubeg[1] > 0: batch 2 is not the first
        }
        return d;
    };
    typedef std::vector<int> none_t;
    // Each starts from: batches 0 and 1 found, rank 0 holding batch 0, rank 1 batch 1.
    const case_t cases[] = {
        {"a batch done twice", BOTH, 3, [](cohort_coord &c, batches_t) { return none_t{c.on_done(0, 0, 5)}; },
         [](cohort_coord &c, batches_t) { return c.on_done(0, 0, 5); }, "a second time", NULL},
        {"a batch done twice while an earlier length is unknown", BOTH, 2,
         [](cohort_coord &c, batches_t) { return none_t{c.on_done(1, 1, 5)}; },
         [](cohort_coord &c, batches_t) { return c.on_done(1, 1, 7); }, "a second time", NULL},
        {"a batch done after it was written", BOTH, 3,
         [](cohort_coord &c, batches_t) { return none_t{c.on_done(0, 0, 5), c.on_written(0, 0)}; },
         [](cohort_coord &c, batches_t) { return c.on_done(0, 0, 5); }, "a second time", NULL},
        {"a batch done by a rank not given it", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t) { return c.on_done(1, 0, 5); }, "it was assigned to rank 0", NULL},
        {"an unknown batch done", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t) { return c.on_done(0, 9, 5); }, "no batch has that index", NULL},
        {"a negative index done", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t) { return c.on_done(0, -1, 5); }, "no batch has that index", NULL},
        {"a batch done by a rank out of range", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t) { return c.on_done(2, 0, 5); }, "is not one of the 2 ranks", NULL},
        {"a found batch not yet assigned, done", BOTH, 2,
         [](cohort_coord &c, batches_t v) { return none_t{c.on_batch_found(v[2], NULL)}; },
         [](cohort_coord &c, batches_t) { return c.on_done(0, 2, 5); }, "it was not assigned yet", NULL},
        {"a batch written before it was done", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t) { return c.on_written(0, 0); }, "it was not placed", "it was not sent for"},
        {"a batch written before it was placed or sent for",
         // Neither: batch 0's length is unknown.
         BOTH, 2, [](cohort_coord &c, batches_t) { return none_t{c.on_done(1, 1, 5)}; },
         [](cohort_coord &c, batches_t) { return c.on_written(1, 1); }, "it was not placed", "it was not sent for"},
        {"a batch written while an earlier batch's text is asked for", STREAM_MODE, 3,
         [](cohort_coord &c, batches_t) { return none_t{c.on_done(0, 0, 5), c.on_done(1, 1, 5)}; },
         [](cohort_coord &c, batches_t) { return c.on_written(1, 1); }, "it was not sent for", NULL},
        {"a found batch not yet assigned, written", BOTH, 2,
         [](cohort_coord &c, batches_t v) { return none_t{c.on_batch_found(v[2], NULL)}; },
         [](cohort_coord &c, batches_t) { return c.on_written(0, 2); }, "it was not placed", "it was not sent for"},
        {"a batch written twice", BOTH, 3,
         [](cohort_coord &c, batches_t) { return none_t{c.on_done(0, 0, 5), c.on_written(0, 0)}; },
         [](cohort_coord &c, batches_t) { return c.on_written(0, 0); }, "a second time", NULL},
        {"a batch written twice while an earlier one is unwritten", FILE_MODE, 4,
         [](cohort_coord &c, batches_t) { return none_t{c.on_done(0, 0, 5), c.on_done(1, 1, 5), c.on_written(1, 1)}; },
         [](cohort_coord &c, batches_t) { return c.on_written(1, 1); }, "a second time", NULL},
        {"a batch written by a rank that does not own it", BOTH, 3,
         [](cohort_coord &c, batches_t) { return none_t{c.on_done(0, 0, 5)}; },
         [](cohort_coord &c, batches_t) { return c.on_written(1, 0); }, "it was assigned to rank 0", NULL},
        {"an unknown batch written", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t) { return c.on_written(0, 9); }, "no batch has that index", NULL},
        {"a negative index written", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t) { return c.on_written(0, -1); }, "no batch has that index", NULL},
        {"a batch written by a rank out of range", BOTH, 3,
         [](cohort_coord &c, batches_t) { return none_t{c.on_done(0, 0, 5)}; },
         [](cohort_coord &c, batches_t) { return c.on_written(-1, 0); }, "is not one of the 2 ranks", NULL},
        {"a request while one is pending", BOTH, 2,
         // Nothing to give: it waits.
         [](cohort_coord &c, batches_t) { return none_t{c.on_request(0)}; },
         [](cohort_coord &c, batches_t) { return c.on_request(0); }, "while its last request was pending", NULL},
        {"a request after no more", BOTH, 4,
         [](cohort_coord &c, batches_t v) {
             return none_t{c.on_batch_found(v[2], NULL), c.on_scan_end(0, NULL),
                           c.on_request(0),    // batch 2
                           c.on_request(0)};   // no more
         },
         [](cohort_coord &c, batches_t) { return c.on_request(0); }, "after it was told there are no more", NULL},
        {"a negative rank", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t) { return c.on_request(-1); }, "rank -1", NULL},
        {"a rank out of range", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t) { return c.on_request(2); }, "is not one of the 2 ranks", NULL},
        {"a batch found out of order", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t v) { return c.on_batch_found(v[1], WARN_R2_SHORT); }, "where batch 2 was due", NULL},
        {"a batch found after the scan ended", BOTH, 2,
         [](cohort_coord &c, batches_t) { return none_t{c.on_scan_end(0, NULL)}; },
         [](cohort_coord &c, batches_t v) { return c.on_batch_found(v[2], WARN_R2_SHORT); }, "after the scan ended", NULL},
        {"a batch found after the last batch", BOTH, 2,
         // v[2].last is set.
         [](cohort_coord &c, batches_t v) { return none_t{c.on_batch_found(v[2], NULL)}; },
         [](cohort_coord &c, batches_t v) { return c.on_batch_found(after_last(v), WARN_R2_SHORT); },
         "after the batch that ended the input", NULL},
        {"a batch whose first read is not the running count", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t v) { return c.on_batch_found(altered(v, 0), WARN_R2_SHORT); }, "starting at read", NULL},
        {"a batch that does not start where the previous ended, 1st input", BOTH, 2,
         [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t v) { return c.on_batch_found(altered(v, 1), WARN_R2_SHORT); },
         "not starting where the previous batch ended", NULL},
        {"a batch that does not start where the previous ended, 2nd input", BOTH, 2,
         [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t v) { return c.on_batch_found(altered(v, 2), WARN_R2_SHORT); },
         "not starting where the previous batch ended", NULL},
        {"a batch with no reads", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t v) { return c.on_batch_found(altered(v, 3), WARN_R2_SHORT); }, "with no reads", NULL},
        {"a batch with a negative read count", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t v) {
             cohort_desc_t d = v[2];
             d.n_reads = -1;
             return c.on_batch_found(d, WARN_R2_SHORT);
         }, "with no reads", NULL},
        {"a batch that ends before it starts, 1st input", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t v) { return c.on_batch_found(altered(v, 4), WARN_R2_SHORT); }, "ending before it starts",
         NULL},
        {"a batch that ends before it starts, 2nd input", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t v) { return c.on_batch_found(altered(v, 5), WARN_R2_SHORT); }, "ending before it starts",
         NULL},
        {"the scan ended twice", BOTH, 2, [](cohort_coord &c, batches_t) { return none_t{c.on_scan_end(0, NULL)}; },
         [](cohort_coord &c, batches_t) { return c.on_scan_end(0, WARN_R1_SHORT); }, "the scan ended twice", NULL},
        {"a scan error after the scan ended", BOTH, 2,
         [](cohort_coord &c, batches_t) { return none_t{c.on_scan_end(0, NULL)}; },
         [](cohort_coord &c, batches_t) { return c.on_scan_end(-2, SCAN_ERROR); }, "the scan ended twice", NULL},
        {"a scan status of 1", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t) { return c.on_scan_end(1, WARN_R1_SHORT); }, "with status 1,", NULL},
        {"a scan status of -1", BOTH, 2, [](cohort_coord &, batches_t) { return none_t{}; },
         [](cohort_coord &c, batches_t) { return c.on_scan_end(-1, WARN_R1_SHORT); }, "with status -1,", NULL},
        {"a maximum length that overflows the header", BOTH, 2,
         [](cohort_coord &c, batches_t) {
             CHECK(c.total_len() == 100);
             return none_t{};
         },
         [](cohort_coord &c, batches_t) { return c.on_done(0, 0, UINT64_MAX); }, "overflows the output", NULL},
        {"a length that overflows the output by one byte", BOTH, 3,
         [](cohort_coord &c, batches_t) { return none_t{c.on_done(0, 0, UINT64_MAX - 200)}; },
         // The header is 100 bytes: 100 more would just fit.
         [](cohort_coord &c, batches_t) { return c.on_done(1, 1, 101); }, "overflows the output", NULL},
    };
    for (const case_t &t : cases) SUBCASE(t.name) {
        for (int mode = 0; mode < 2; ++mode) if (t.modes & (mode == 0 ? FILE_MODE : STREAM_MODE))
            SUBCASE(mode == 0 ? "file output" : "stream output") {
            INFO((mode == 0 ? "file mode: " : "stream mode: ") << t.name);
            // c gets the impossible event; ref, set up the same way, does not.
            cohort_coord c(2, 100, mode == 0), ref(2, 100, mode == 0);
            for (cohort_coord *x : {&c, &ref}) {
                REQUIRE(x->on_batch_found(b[0], NULL) == 0);
                REQUIRE(x->on_batch_found(b[1], NULL) == 0);
                REQUIRE(x->on_request(0) == 0);
                REQUIRE(x->on_request(1) == 0);
                for (const int rc : t.setup(*x, b)) REQUIRE(rc == 0);
            }
            // A rejected event changes no state: an on_done() that added the
            // length before failing could wrap total_len() past UINT64_MAX.
            const uint64_t total_before = c.total_len();
            CHECK(t.bad(c, b) == -1);
            CHECK(c.total_len() == total_before);
            CHECK(c.total_len() == ref.total_len());
            CHECK(c.failed());
            const char *why = mode == 1 && t.why_stream != NULL ? t.why_stream : t.why;
            CHECK_MESSAGE(c.error().find(why) != std::string::npos, c.error());
            const std::string first = c.error();
            CHECK_FALSE(c.finished());
            // The actions queued before stay queued, and the rejected event
            // queues none.
            const std::vector<coord_action_t> got = pop_all(c, t.expected_actions), want = pop_all(ref, t.expected_actions);
            REQUIRE(got.size() == want.size());
            for (size_t i = 0; i < got.size(); ++i)
                CHECK((got[i].kind == want[i].kind && got[i].rank == want[i].rank && got[i].index == want[i].index &&
                       got[i].offset == want[i].offset && got[i].len == want[i].len &&
                       same_desc(got[i].d, want[i].d) && got[i].message == want[i].message));
            // Check each later rejection before a drain or another event can
            // hide a changed subtotal or replace the first diagnostic.
            for (int event = 0; event < 2; ++event) {
                CHECK((event == 0 ? c.on_request(0) : c.on_scan_end(0, WARN_R1_SHORT)) == -1);
                CHECK(c.total_len() == total_before);
                CHECK(c.error() == first);
                CHECK(c.failed());
                CHECK_FALSE(c.finished());
                CHECK(pop_all(c, 0).empty());
            }
        }
    }
}

TEST_CASE("a bad rank count or window is a caller bug")
{
    bwa_tests::TempDir dir("cohort_coord");
    const std::string no_ranks_path = dir.file("no-ranks.stderr");
    const int no_ranks = bwa_tests::run_in_child([] { cohort_coord c(0, 0, true); }, no_ranks_path.c_str());
    REQUIRE(WIFSIGNALED(no_ranks));
    CHECK(WTERMSIG(no_ranks) == SIGABRT);
    const std::string no_ranks_error = dir.read("no-ranks.stderr");
    CHECK_MESSAGE(no_ranks_error.find("n_ranks must be at least 1") != std::string::npos, no_ranks_error);

    const std::string bad_window_path = dir.file("bad-window.stderr");
    const int bad_window = bwa_tests::run_in_child([] { cohort_coord c(2, 0, true, -1); }, bad_window_path.c_str());
    REQUIRE(WIFSIGNALED(bad_window));
    CHECK(WTERMSIG(bad_window) == SIGABRT);
    const std::string bad_window_error = dir.read("bad-window.stderr");
    CHECK_MESSAGE(bad_window_error.find("window must be at least 1, or 0 for the default") != std::string::npos,
                  bad_window_error);
}

} // TEST_SUITE
