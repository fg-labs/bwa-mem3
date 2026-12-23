/* src/cohort_engine.cpp -- the rank side of a split run (see cohort_engine.h). */
#include "cohort_engine.h"

#include <cerrno>
#include <cinttypes>
#include <cstdlib>
#include <cstring>
#include <utility>

#include "fast_reader_bseq.h"
#include "utils.h"

/* The sink stream's stdio buffer: large enough that the write step's many
 * small records reach the sink in few calls (the stdio default is 1 KiB on
 * macOS). The engine allocates it: glibc's setvbuf ignores the size when it is
 * given no buffer. */
static const size_t engine_stream_buffer = (size_t)1 << 20;

namespace {

int src_next0(void *ctx, rs_segment_t *seg) { return ((cohort_engine *)ctx)->next_segment(0, seg); }
int src_next1(void *ctx, rs_segment_t *seg) { return ((cohort_engine *)ctx)->next_segment(1, seg); }

void hook_item_begin(void *ctx, const bseq1_t *seqs, int n_seqs, int64_t *n_processed, int64_t *n_templates)
{
    cohort_engine *e = (cohort_engine *)ctx;
    if (e->item_begin(seqs, n_seqs, n_processed, n_templates) != 0)
        err_fatal_quick("cohort_engine", "%s", e->error().c_str());
}

void hook_item_written(void *ctx, int n_seqs)
{
    cohort_engine *e = (cohort_engine *)ctx;
    if (e->item_written(n_seqs) != 0)
        err_fatal_quick("cohort_engine", "%s", e->error().c_str());
}

/* The hash cohort_desc_t holds for a stored read name. */
uint64_t name_hash(const char *name) { return cohort_name_hash(name, strlen(name)); }

std::string batch_name(const cohort_desc_t &d)
{
    char b[96];
    snprintf(b, sizeof(b), "batch %" PRId64 " (reads %" PRId64 "..%" PRId64 ")", d.index, d.first_read,
             d.first_read + (int64_t)d.n_reads - 1);
    return b;
}

}  // namespace

cohort_engine::cohort_engine(const cohort_client_t &client) : client_(client)
{
    memset(&hooks_, 0, sizeof(hooks_));
    memset(&cur_begin_, 0, sizeof(cur_begin_));
    sink_ = cohort_sink_new();
    /* Without the buffer, or if setvbuf fails, stdio keeps its own, which is
     * only slower. */
    if (sink_ != NULL) {
        stream_buf_ = (char *)malloc(engine_stream_buffer);
        if (stream_buf_ != NULL &&
            setvbuf(cohort_sink_stream(sink_), stream_buf_, _IOFBF, engine_stream_buffer) != 0) {
            free(stream_buf_);
            stream_buf_ = NULL;
        }
    }
}

cohort_engine::~cohort_engine()
{
    for (int i = 0; i < 2; ++i) {
        fast_kseq_destroy(frks_[i]);
        read_source_free(src_[i]);
    }
    for (pending_t &p : seg2_) release(&p.seg);
    cohort_sink_free(sink_);   /* closes the stream if close_stream did not */
    free(stream_buf_);
}

void cohort_engine::release(rs_segment_t *seg)
{
    if (seg->kind == RS_SEG_MEM && seg->free_buf != NULL) seg->free_buf(seg->buf_ctx);
    seg->free_buf = NULL;
}

int cohort_engine::fail(const std::string &why)
{
    if (error_.empty()) error_ = why;
    return -1;
}

FILE *cohort_engine::stream() { return sink_ != NULL ? cohort_sink_stream(sink_) : NULL; }

int cohort_engine::cut(text_chunks_t *out) { return cohort_sink_cut(sink_, out); }

int cohort_engine::close_stream()
{
    FILE *fp = stream();
    if (fp == NULL) return 0;
    errno = 0;
    return fclose(fp) == 0 ? 0 : (errno != 0 ? errno : EIO);
}

void cohort_engine::install(ktp_aux_t *aux, bool paired_files)
{
    xassert(src_[0] == NULL, "cohort_engine: installed twice");
    paired_ = paired_files;
    xassert(aux->n_streams == 1, "cohort_engine: a split run reads one input stream");
    mem_stream_t *st = &aux->streams[0];
    slices_are_items_ = mem_slices_are_items(&st->opt) != 0;   /* the read step's rule */
    src_[0] = read_source_new(src_next0, this);
    frks_[0] = fast_kseq_init_src(read_source_read, src_[0]);
    if (paired_) {
        src_[1] = read_source_new(src_next1, this);
        frks_[1] = fast_kseq_init_src(read_source_read, src_[1]);
    }
    st->frks = frks_[0];
    st->frks2 = frks_[1];
    st->inputs_checked = 1;   /* the first bytes served need not be the input's: the driver checks */
    hooks_.ctx = this;
    hooks_.item_begin = hook_item_begin;
    hooks_.item_written = hook_item_written;
    aux->item_hooks = &hooks_;
}

void cohort_engine::uninstall(ktp_aux_t *aux)
{
    aux->streams[0].frks = aux->streams[0].frks2 = NULL;
    aux->item_hooks = NULL;
    for (int i = 0; i < 2; ++i) {
        fast_kseq_destroy(frks_[i]);
        frks_[i] = NULL;
        read_source_free(src_[i]);
        src_[i] = NULL;
    }
}

int cohort_engine::run_batches(mem_dist_run_t *r)
{
    install(r->aux, r->fn2 != NULL);
    r->run_pipeline(r->aux, r->pipe_workers);
    int rc = check_drained();
    /* A drained run: a checked segment the parser stopped short of (the
     * reader can stop before the end of the last batch's 2nd-input range) is
     * hashed to its end here, so its bytes are checked like every other
     * segment's. */
    bool unchecked = false;
    for (int i = 0; rc == 0 && i < 2; ++i)
        if (read_source_finish(src_[i]) != 0) unchecked = true;
    uninstall(r->aux);
    if (unchecked) {
        std::lock_guard<std::mutex> lk(mu_);
        rc = fail("the input's bytes differ from the ones a batch was found in");
    }
    return rc;
}

int cohort_engine::next_segment(int input, rs_segment_t *seg)
{
    if (input == 1) {
        std::lock_guard<std::mutex> lk(mu_);
        if (seg2_.empty()) {
            fail("the 2nd input's reader asked for a segment before the 1st input's did");
            fprintf(stderr, "[E::cohort_engine] %s\n", error_.c_str());
            return -1;
        }
        pending_t p = seg2_.front();
        seg2_.pop_front();
        if (p.end)
            seg->kind = RS_SEG_END;
        else
            *seg = p.seg;
        return 0;
    }
    /* After a batch with d.last (or the driver's "no more"), the input ends
     * here: the reader must reach the end of that batch without waiting for
     * the driver (see "Progress" in cohort_engine.h). */
    if (ended_) {
        seg->kind = RS_SEG_END;
        return 0;
    }
    cohort_desc_t d;
    memset(&d, 0, sizeof(d));
    rs_segment_t s[2];
    memset(s, 0, sizeof(s));
    const int rc = client_.next_batch(client_.ctx, &d, s);
    std::string why;
    if (rc == 1) {
        if (d.index <= last_index_)
            why = "the driver gave " + batch_name(d) + " after batch " + std::to_string(last_index_);
        else if (d.n_reads <= 0)
            why = "the driver gave " + batch_name(d) + " with no reads";
        else if (d.first_read < 0)
            why = "the driver gave " + batch_name(d) + " with a negative first read";
        else if (d.first_template < 0 || d.first_template > d.first_read)
            why = "the driver gave " + batch_name(d) + " with first template " + std::to_string(d.first_template);
        else if (s[0].kind != RS_SEG_MEM && s[0].kind != RS_SEG_FILE_PLAIN)
            why = "the driver gave " + batch_name(d) + " without a segment for the 1st input";
        else if (paired_ && s[1].kind != RS_SEG_MEM && s[1].kind != RS_SEG_FILE_PLAIN)
            why = "the driver gave " + batch_name(d) + " without a segment for the 2nd input";
    } else if (rc != 0) {
        why = rc < 0 ? "the driver could not give the next batch" : "next_batch returned an unknown status";
    }
    if (!why.empty()) {
        if (rc == 1)
            for (int i = 0; i < 2; ++i) release(&s[i]);
        ended_ = true;
        std::lock_guard<std::mutex> lk(mu_);
        fail(why);
        fprintf(stderr, "[E::cohort_engine] %s\n", why.c_str());
        return -1;
    }
    std::lock_guard<std::mutex> lk(mu_);
    if (rc == 0) {
        ended_ = true;
        if (paired_) seg2_.push_back(pending_t{true, rs_segment_t()});
        seg->kind = RS_SEG_END;
        return 0;
    }
    /* Batch 0 is the start of the input: its reader may skip junk before the
     * first header, as a single reader does. A batch with d.last is the end of
     * the input, and must be the last segment its source serves. */
    for (int i = 0; i < 2; ++i) {
        s[i].input_start = d.index == 0;
        s[i].input_end = d.last != 0;
    }
    if (paired_) {
        seg2_.push_back(pending_t{false, s[1]});
        if (d.last) seg2_.push_back(pending_t{true, rs_segment_t()});
    } else {
        release(&s[1]);
    }
    to_begin_.push_back(d);
    to_write_.push_back(d);
    last_index_ = d.index;
    ++n_given_;
    if (d.last) ended_ = true;
    *seg = s[0];
    return 0;
}

int cohort_engine::item_begin(const bseq1_t *seqs, int n_seqs, int64_t *n_processed, int64_t *n_templates)
{
    /* The read-less item that flushes a sliced batch begins nothing: the
     * batch's earlier items carried all its reads. */
    if (n_seqs <= 0) return 0;
    std::lock_guard<std::mutex> lk(mu_);
    if (!error_.empty()) return -1;
    if (left_to_begin_ == 0) {
        if (to_begin_.empty())
            return fail("an item of " + std::to_string(n_seqs) + " reads arrived with no batch begun");
        cur_begin_ = to_begin_.front();
        to_begin_.pop_front();
        left_to_begin_ = cur_begin_.n_reads;
        if (name_hash(seqs[0].name) != cur_begin_.first_name_hash)
            return fail(batch_name(cur_begin_) + " starts with read " + seqs[0].name +
                        ", not the read the border search found there");
        *n_processed = cur_begin_.first_read;
        *n_templates = cur_begin_.first_template;
    }
    if (n_seqs > left_to_begin_)
        return fail("an item of " + std::to_string(n_seqs) + " reads ran past the end of " +
                    batch_name(cur_begin_) + ", which had " + std::to_string(left_to_begin_) +
                    " left: the reader and the border search disagree");
    left_to_begin_ -= n_seqs;
    if (left_to_begin_ == 0 && name_hash(seqs[n_seqs - 1].name) != cur_begin_.last_name_hash)
        return fail(batch_name(cur_begin_) + " ends with read " + seqs[n_seqs - 1].name +
                    ", not the read the border search found there");
    return 0;
}

int cohort_engine::item_written(int n_seqs)
{
    if (n_seqs <= 0) return 0;   /* a partial slice: its batch writes on its last item */
    cohort_desc_t d;
    {
        std::lock_guard<std::mutex> lk(mu_);
        if (!error_.empty()) return -1;
        if (to_write_.empty())
            return fail("an item wrote " + std::to_string(n_seqs) + " reads with no batch begun");
        d = to_write_.front();
        /* Paired: the completing item reports the whole cohort the reader read.
         * Fewer reads than the batch: the reader ended a cohort inside it (a
         * smaller task_size than the border search's), so each part was paired
         * on its own; more: it ran past the batch's end. Single-end: the read
         * step writes each slice of a sliced batch as a whole item of its own
         * (nothing about a single-end read depends on its batch), so the
         * batch's items add up to it, and its text is cut after the last. */
        const int64_t seen = written_front_ + n_seqs;
        if (slices_are_items_ && seen < (int64_t)d.n_reads) {
            written_front_ = seen;
            return 0;
        }
        if (seen != (int64_t)d.n_reads)
            return fail("an item completed a batch of " + std::to_string(seen) + " reads, but " +
                        batch_name(d) + " has " + std::to_string(d.n_reads) +
                        ": the reader and the border search cut batches differently (is task_size the same?)");
        written_front_ = 0;
        to_write_.pop_front();
    }
    /* Every record of batch d is in the sink, and no later item has written:
     * the next one may only once this hook returns. */
    text_chunks_t text;
    const int err = cohort_sink_cut(sink_, &text);
    if (err != 0) {
        std::lock_guard<std::mutex> lk(mu_);
        return fail("capturing the SAM text of " + batch_name(d) + " failed: " + strerror(err));
    }
    if (client_.batch_done(client_.ctx, &d, std::move(text)) != 0) {
        std::lock_guard<std::mutex> lk(mu_);
        return fail("handing on the SAM text of " + batch_name(d) + " failed");
    }
    std::lock_guard<std::mutex> lk(mu_);
    ++n_done_;
    return 0;
}

int cohort_engine::check_drained()
{
    std::lock_guard<std::mutex> lk(mu_);
    if (!error_.empty()) return -1;
    if (!to_begin_.empty() || left_to_begin_ != 0)
        return fail("the pipeline ended before every read of " +
                    batch_name(left_to_begin_ != 0 ? cur_begin_ : to_begin_.front()) + " was aligned");
    if (!to_write_.empty())
        return fail("the pipeline ended before the SAM text of " + batch_name(to_write_.front()) +
                    " was complete");
    if (!ended_) return fail("the pipeline ended before the input did");
    for (const pending_t &p : seg2_)
        if (!p.end) return fail("the 2nd input's reader ended before its last segment");
    return 0;
}
