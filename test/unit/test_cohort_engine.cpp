// test/unit/test_cohort_engine.cpp
//
// The rank side of a split run (src/cohort_engine.h): its sources hand the
// driver's batches to the reader, its item hooks number each batch's reads
// from the batch's place in the whole input and cut its SAM text whole, and
// it reaches the end of a batch without asking the driver for the next one.
//
// The oracle is the test's own model of the batches: it makes the reads, the
// descriptors (first read, read count, name hashes) and the text written for
// each batch itself, and checks the engine's rebases, cuts and calls against
// them. The reader is the production one (bseq_read_fast over the engine's
// sources), checked read for read against the batches the test served.

#include "doctest/doctest.h"
#include "../../src/bwamem.h"
#include "../../src/cohort_engine.h"
#include "../../src/fast_reader_bseq.h"
#include "../../src/mem_dist.h"
#include "../../src/read_arena.h"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

// From libdeflate, which the unit tests link but whose header is not on their
// include path: the CRC-32 read_source compares.
extern "C" uint32_t libdeflate_crc32(uint32_t crc, const void *buffer, size_t len);

namespace {

// A batch the test serves: its descriptor, its 1st- and 2nd-input text, and
// its reads' names in the order the reader returns them.
struct batch_t {
    cohort_desc_t d;
    std::string text[2];
    std::vector<std::string> names;
};

// What the fake driver saw.
struct client_t {
    std::vector<batch_t> serve;           // in order
    size_t next = 0;
    int calls = 0;                        // next_batch calls
    std::vector<int64_t> done_index;      // batch_done, in order
    std::vector<std::string> done_text;
    int fail_next = 0;                    // next_batch returns -1
    int status = 1;                       // what next_batch returns with a batch
    int fail_done = 0;                    // batch_done returns -1
    int no_seg1 = 0;                      // next_batch gives no 1st-input segment
    int no_seg2 = 0;                      // next_batch gives no 2nd-input segment
    std::string pad1;                     // appended to every 1st-input segment
    int check1 = 0;                       // 1st-input segments are checked against crc1
    uint32_t crc1 = 0;
    int seg_kind = 0;                     // non-zero: the segments are of this kind instead (no buffer)
    size_t seg_len[2] = {0, 0};           // with seg_kind: each input's segment length, as given
};

void free_buf(void *p) { free(p); }

rs_segment_t mem_segment(const std::string &s)
{
    rs_segment_t seg;
    memset(&seg, 0, sizeof(seg));
    seg.kind = RS_SEG_MEM;
    char *b = s.empty() ? NULL : (char *)malloc(s.size());
    if (b != NULL) memcpy(b, s.data(), s.size());
    seg.buf = (const unsigned char *)b;
    seg.len = s.size();
    seg.free_buf = free_buf;
    seg.buf_ctx = b;
    return seg;
}

int next_batch(void *ctx, cohort_desc_t *d, rs_segment_t seg[2])
{
    client_t *c = (client_t *)ctx;
    ++c->calls;
    if (c->fail_next) return -1;
    if (c->next >= c->serve.size()) return 0;
    const batch_t &b = c->serve[c->next++];
    *d = b.d;
    // Segments are handed over with status 1 only: the engine releases them
    // for no other status, so an injected one returns before allocating.
    if (c->status != 1) return c->status;
    if (!c->no_seg1) {
        seg[0] = mem_segment(b.text[0] + c->pad1);
        seg[0].check_crc = c->check1;
        seg[0].crc = c->crc1;
    }
    if (!c->no_seg2) seg[1] = mem_segment(b.text[1]);
    if (c->seg_kind != 0) {
        for (int i = 0; i < 2; ++i) {
            if (seg[i].free_buf != NULL) seg[i].free_buf(seg[i].buf_ctx);
            const size_t len = seg[i].len;
            memset(&seg[i], 0, sizeof(seg[i]));
            seg[i].kind = (rs_seg_kind_t)c->seg_kind;
            seg[i].fd = 7 + 2 * i;   // never read: the engine only hands the segment on
            seg[i].len = len + 5 * (size_t)i;   // distinct per input, so a copied field is seen
            // Distinct, nonzero range metadata per input, so a handoff that
            // drops or swaps any of it is seen (seg_range_of below).
            seg[i].offset = 4096 + 1000 * (uint64_t)i + 3;
            seg[i].skip = 11 + (uint64_t)i;
            seg[i].check_crc = 1;
            seg[i].crc = 0x9e3779b9u + (uint32_t)i;
            c->seg_len[i] = seg[i].len;
        }
    }
    return 1;
}

int batch_done(void *ctx, const cohort_desc_t *d, text_chunks_t &&text)
{
    client_t *c = (client_t *)ctx;
    if (c->fail_done) return -1;
    std::string s(text.size(), '\0');
    REQUIRE(text.copy_range(0, text.size(), &s[0]));
    c->done_index.push_back(d->index);
    c->done_text.push_back(s);
    return 0;
}

cohort_client_t make_client(client_t *c) { return cohort_client_t{c, next_batch, batch_done}; }

uint64_t hash(const std::string &name) { return cohort_name_hash(name.data(), name.size()); }

// Batch `index` of a paired input whose batches hold `pairs` pairs each: reads
// are named r<global pair number>, 10 bases each, so a batch of `pairs` pairs
// is cut exactly at its end with task_size = 20 * pairs.
batch_t make_batch(int64_t index, int pairs, int64_t first_pair, bool last, bool paired)
{
    batch_t b;
    memset(&b.d, 0, sizeof(b.d));
    b.d.index = index;
    b.d.first_read = paired ? 2 * first_pair : first_pair;
    b.d.first_template = first_pair;
    b.d.n_reads = paired ? 2 * pairs : pairs;
    b.d.n_bases = (int64_t)b.d.n_reads * 10;
    b.d.last = last;
    for (int i = 0; i < pairs; ++i) {
        const std::string name = "r" + std::to_string(first_pair + i);
        for (int m = 0; m < (paired ? 2 : 1); ++m) {
            b.text[m] += "@" + name + "/" + std::to_string(m + 1) + "\nACGTACGTAC\n+\nIIIIIIIIII\n";
            b.names.push_back(name);
        }
    }
    b.d.first_name_hash = hash(b.names.front());
    b.d.last_name_hash = hash(b.names.back());
    return b;
}

// Reads with the given names, for the hooks.
struct reads_t {
    std::vector<std::string> names;
    std::vector<bseq1_t> seqs;
    explicit reads_t(const std::vector<std::string> &n) : names(n), seqs(n.size())
    {
        memset(seqs.data(), 0, seqs.size() * sizeof(bseq1_t));
        for (size_t i = 0; i < n.size(); ++i) seqs[i].name = (char *)names[i].c_str();
    }
};

// Names [from, from + n) of batch b.
std::vector<std::string> slice(const batch_t &b, size_t from, size_t n)
{
    return std::vector<std::string>(b.names.begin() + from, b.names.begin() + from + n);
}

// A zeroed pipeline state of one input for an engine to install into, the input's options saying
// whether the reads are paired (MEM_F_PE), as main_mem leaves them.
void bind_opt(ktp_aux_t *aux, mem_stream_t *st, bool pe)
{
    memset(st, 0, sizeof(*st));
    st->opt.flag = pe ? MEM_F_PE : 0;
    memset(aux, 0, sizeof(*aux));
    aux->base_opt = &st->opt;
    aux->streams = st;
    aux->n_streams = 1;
}

// The template base item_begin gave last (the n_templates the process step
// numbers -p reads from).
int64_t g_templates = 0;

// An engine installed into a pipeline state of its own, as a run installs it.
struct rig_t {
    client_t c;
    mem_stream_t st;
    ktp_aux_t aux;
    cohort_engine *e = NULL;
    rig_t() { bind_opt(&aux, &st, false); }
    // `paired`: two inputs; `pe`: paired reads (MEM_F_PE), which -p gives
    // from one input.
    cohort_engine &start(bool paired, bool pe)
    {
        st.opt.flag = pe ? MEM_F_PE : 0;
        e = new cohort_engine(make_client(&c));
        REQUIRE(e->ok());
        e->install(&aux, paired);
        return *e;
    }
    cohort_engine &start(bool paired) { return start(paired, paired); }
    ~rig_t() { delete e; }
};

// Take batch `b` into the engine as the reader would: the 1st input asks,
// then (paired) the 2nd. Checks that each segment is marked as the start of
// the input only for batch 0 and as its end only for a batch with `last` (a
// split run's reader may skip junk before the first record of batch 0 only,
// as a single reader does). The memory segments are released.
void take(cohort_engine &e, const batch_t &b, bool paired)
{
    for (int i = 0; i < (paired ? 2 : 1); ++i) {
        CAPTURE(i);
        rs_segment_t s;
        memset(&s, 0, sizeof(s));
        REQUIRE(e.next_segment(i, &s) == 0);
        REQUIRE(s.kind == RS_SEG_MEM);
        CHECK(s.input_start == (b.d.index == 0 ? 1 : 0));
        CHECK(s.input_end == (b.d.last ? 1 : 0));
        if (s.free_buf) s.free_buf(s.buf_ctx);
    }
}

// One pipeline item: item_begin with `names`, then `text` to the stream, then
// item_written(n_written). Returns the n_processed the process step would use.
int64_t item(cohort_engine &e, const std::vector<std::string> &names, const std::string &text, int n_written,
             int64_t n_processed)
{
    reads_t r(names);
    REQUIRE(e.item_begin(names.empty() ? NULL : r.seqs.data(), (int)names.size(), &n_processed, &g_templates) == 0);
    REQUIRE(fwrite(text.data(), 1, text.size(), e.stream()) == text.size());
    REQUIRE(e.item_written(n_written) == 0);
    return n_processed;
}

}  // namespace

TEST_CASE("cohort_engine: each batch's first item is numbered from the batch's first read, and its text is cut whole" *
          doctest::test_suite("unit/cohort_engine"))
{
    // Batches 1, 4 and 6 of an input of 3-pair batches, as one rank gets them.
    client_t c;
    c.serve.push_back(make_batch(1, 3, 3, false, true));
    c.serve.push_back(make_batch(4, 3, 12, false, true));
    c.serve.push_back(make_batch(6, 2, 18, true, true));
    cohort_engine e(make_client(&c));
    REQUIRE(e.ok());
    mem_stream_t st;
    ktp_aux_t aux;
    bind_opt(&aux, &st, true);
    e.install(&aux, true);
    REQUIRE(st.frks != NULL);
    REQUIRE(st.frks2 != NULL);
    REQUIRE(aux.item_hooks != NULL);

    // The header goes before any batch and is cut on its own.
    fputs("@HD\tVN:1.5\n", e.stream());
    text_chunks_t h;
    REQUIRE(e.cut(&h) == 0);
    CHECK(h.size() == 11);

    int64_t np = 0;
    // Batch 1, one item. The process step adds the batch's reads after it.
    take(e, c.serve[0], true);
    CHECK(item(e, c.serve[0].names, "b1\n", 6, np) == 6);
    CHECK(g_templates == 3);
    np = 6 + 6;
    // Batch 4: two partial slices and the completing one, which writes it.
    take(e, c.serve[1], true);
    const batch_t &b4 = c.serve[1];
    CHECK(item(e, slice(b4, 0, 2), "", 0, np) == 24);
    CHECK(g_templates == 12);
    // A later slice keeps the batch's base: the engine does not write it.
    CHECK(item(e, slice(b4, 2, 2), "", 0, 777) == 777);
    CHECK(item(e, slice(b4, 4, 2), "b4 all\n", 6, 777) == 777);
    // Batch 6 (the last): a slice, then the read-less item that flushes it.
    take(e, c.serve[2], true);
    const batch_t &b6 = c.serve[2];
    CHECK(item(e, slice(b6, 0, 4), "", 0, 0) == 36);
    CHECK(item(e, std::vector<std::string>(), "b6\n", 4, 5) == 5);

    REQUIRE(c.done_index == std::vector<int64_t>({1, 4, 6}));
    CHECK(c.done_text == std::vector<std::string>({"b1\n", "b4 all\n", "b6\n"}));
    CHECK(e.batches_given() == 3);
    CHECK(e.batches_done() == 3);
    // After the last batch the input ends without asking the driver again.
    rs_segment_t s;
    memset(&s, 0, sizeof(s));
    REQUIRE(e.next_segment(0, &s) == 0);
    CHECK(s.kind == RS_SEG_END);
    memset(&s, 0, sizeof(s));
    REQUIRE(e.next_segment(1, &s) == 0);
    CHECK(s.kind == RS_SEG_END);
    CHECK(c.calls == 3);
    CHECK(e.check_drained() == 0);
    e.uninstall(&aux);
    CHECK(st.frks == NULL);
    CHECK(st.frks2 == NULL);
    CHECK(aux.item_hooks == NULL);
    CHECK(e.close_stream() == 0);
}

// The pipeline's read step runs ahead of its process and write steps, so the
// engine is usually given a batch before the one before it is written. Each
// batch must still be begun and handed on in the order it was given: two
// batches of the same size are queued at once, so a mix-up of their order
// shows only in the rebases, the names checked, and which batch a text is
// handed on as. Batch 0 is read in two slices, as the read step writes them:
// paired, a partial slice that writes nothing and the item that completes the
// batch; single-end, two whole items that each report their own reads, with
// the last batch taken between them, so taking a batch must not disturb the
// count of the batch being written.
static void queued_batches(bool paired)
{
    rig_t g;
    client_t &c = g.c;
    // Batches 0, 3 and 5 (the last) of an input of 3-pair batches.
    c.serve.push_back(make_batch(0, 3, 0, false, paired));
    c.serve.push_back(make_batch(3, 3, 9, false, paired));
    c.serve.push_back(make_batch(5, 2, 15, true, paired));
    const int64_t n0 = c.serve[0].d.n_reads, n3 = c.serve[1].d.n_reads, n5 = c.serve[2].d.n_reads;
    cohort_engine &e = g.start(paired);
    // Batches 0 and 3 are both read before batch 0 is aligned.
    take(e, c.serve[0], paired);
    take(e, c.serve[1], paired);
    CHECK(e.batches_given() == 2);
    // Batch 0 in two slices, handed on after the second.
    const batch_t &b0 = c.serve[0];
    if (paired) {
        int64_t np = item(e, slice(b0, 0, 2), "", 0, 0);
        CHECK(np == 0);
        CHECK(item(e, slice(b0, 2, b0.names.size() - 2), "batch 0\n", (int)n0, np) == 0);
        REQUIRE(c.done_index == std::vector<int64_t>({0}));
        // Batch 5 is read while batch 3 is still to be aligned.
        take(e, c.serve[2], paired);
    } else {
        CHECK(item(e, slice(b0, 0, 2), "batch ", 2, 0) == 0);
        CHECK(c.done_index.empty());
        // Batch 5 is read while batch 0 is still being written.
        take(e, c.serve[2], paired);
        CHECK(item(e, slice(b0, 2, b0.names.size() - 2), "0\n", (int)n0 - 2, 2) == 2);
        REQUIRE(c.done_index == std::vector<int64_t>({0}));
    }
    CHECK(item(e, c.serve[1].names, "batch 3\n", (int)n3, n0) == c.serve[1].d.first_read);
    CHECK(item(e, c.serve[2].names, "batch 5\n", (int)n5, 0) == c.serve[2].d.first_read);
    REQUIRE(c.done_index == std::vector<int64_t>({0, 3, 5}));
    CHECK(c.done_text == std::vector<std::string>({"batch 0\n", "batch 3\n", "batch 5\n"}));
    CHECK(c.calls == 3);
    CHECK(e.check_drained() == 0);
}

TEST_CASE("cohort_engine: batches queued ahead of the write step are begun and handed on in order" *
          doctest::test_suite("unit/cohort_engine"))
{
    SUBCASE("paired") { queued_batches(true); }
    SUBCASE("single-end") { queued_batches(false); }
}

// The completing item of a batch reports every read the reader put in that
// cohort. A count that differs from the batch's means the reader cut its
// cohorts somewhere else than the border search did (for example with a
// smaller task_size): each part would be paired with its own insert-size
// statistics, so the run stops rather than write different output.
TEST_CASE("cohort_engine: a batch completed with another read count than the border search found stops the run" *
          doctest::test_suite("unit/cohort_engine"))
{
    SUBCASE("the reader ends a cohort inside the batch")
    {
        // Interleaved paired reads (-p): one input, but a cohort ended
        // inside the batch would pair part of it on its own.
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(0, 5, 0, false, false));
        cohort_engine &e = g.start(false, true);
        take(e, c.serve[0], false);
        // Two complete cohorts of 2 and 3 reads, each begun and written.
        const batch_t &b0 = c.serve[0];
        reads_t r(b0.names);
        int64_t np = 0;
        REQUIRE(e.item_begin(r.seqs.data(), 2, &np, &g_templates) == 0);
        CHECK(e.item_written(2) == -1);
        CHECK(e.error().find("completed a batch of 2 reads, but batch 0 (reads 0..4) has 5") != std::string::npos);
        CHECK(e.error().find("task_size") != std::string::npos);
        CHECK(c.done_index.empty());
        CHECK(e.check_drained() == -1);
    }
    SUBCASE("more reads written than the batch has")
    {
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(0, 2, 0, true, true));
        cohort_engine &e = g.start(true);
        take(e, c.serve[0], true);
        CHECK(e.item_written(5) == -1);
        CHECK(e.error().find("completed a batch of 5 reads, but batch 0") != std::string::npos);
        CHECK(c.done_index.empty());
    }
    SUBCASE("single-end items that run past the batch")
    {
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(0, 5, 0, true, false));
        cohort_engine &e = g.start(false);
        take(e, c.serve[0], false);
        CHECK(e.item_written(3) == 0);
        CHECK(e.item_written(3) == -1);
        CHECK(e.error().find("completed a batch of 6 reads, but batch 0 (reads 0..4) has 5") != std::string::npos);
        CHECK(c.done_index.empty());
    }
}

TEST_CASE("cohort_engine: a single-end batch written as several whole items is cut after its last" *
          doctest::test_suite("unit/cohort_engine"))
{
    // The read step writes each slice of a sliced single-end batch as an item
    // of its own: the batch's text is the items' text, handed on once.
    rig_t g;
    client_t &c = g.c;
    c.serve.push_back(make_batch(0, 5, 0, false, false));
    c.serve.push_back(make_batch(1, 2, 5, true, false));
    cohort_engine &e = g.start(false);
    take(e, c.serve[0], false);
    const batch_t &b0 = c.serve[0];
    CHECK(item(e, slice(b0, 0, 2), "s1\n", 2, 0) == 0);
    CHECK(c.done_index.empty());
    CHECK(item(e, slice(b0, 2, 3), "s2\n", 3, 2) == 2);
    take(e, c.serve[1], false);
    CHECK(item(e, c.serve[1].names, "b1\n", 2, 0) == 5);
    REQUIRE(c.done_index == std::vector<int64_t>({0, 1}));
    CHECK(c.done_text == std::vector<std::string>({"s1\ns2\n", "b1\n"}));
    rs_segment_t s;
    memset(&s, 0, sizeof(s));
    REQUIRE(e.next_segment(0, &s) == 0);
    CHECK(s.kind == RS_SEG_END);
    CHECK(e.check_drained() == 0);
}

TEST_CASE("cohort_engine: a reader that disagrees with the border search stops the run" *
          doctest::test_suite("unit/cohort_engine"))
{
    SUBCASE("an item with more reads than its batch has left")
    {
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(0, 2, 0, false, true));
        c.serve.push_back(make_batch(1, 2, 2, false, true));
        cohort_engine &e = g.start(true);
        take(e, c.serve[0], true);
        take(e, c.serve[1], true);
        std::vector<std::string> names = c.serve[0].names;
        names.push_back(c.serve[1].names[0]);
        reads_t r(names);
        int64_t np = 0;
        CHECK(e.item_begin(r.seqs.data(), (int)names.size(), &np, &g_templates) == -1);
        CHECK(e.error().find("disagree") != std::string::npos);
        // Once failed, the hooks keep failing.
        CHECK(e.item_written(4) == -1);
        CHECK(e.check_drained() == -1);
    }
    SUBCASE("a first read the border search did not find there")
    {
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(3, 2, 6, false, true));
        cohort_engine &e = g.start(true);
        take(e, c.serve[0], true);
        std::vector<std::string> names = c.serve[0].names;
        names[0] = "r99";
        reads_t r(names);
        int64_t np = 0;
        CHECK(e.item_begin(r.seqs.data(), (int)names.size(), &np, &g_templates) == -1);
        CHECK(np == 0);
        CHECK(e.error().find("starts with read r99") != std::string::npos);
    }
    SUBCASE("a last read the border search did not find there")
    {
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(3, 2, 6, false, true));
        cohort_engine &e = g.start(true);
        take(e, c.serve[0], true);
        std::vector<std::string> names = c.serve[0].names;
        names[3] = "r99";
        reads_t r(names);
        int64_t np = 0;
        CHECK(e.item_begin(r.seqs.data(), 2, &np, &g_templates) == 0);
        CHECK(e.item_begin(r.seqs.data() + 2, 2, &np, &g_templates) == -1);
        CHECK(e.error().find("ends with read r99") != std::string::npos);
    }
    SUBCASE("an item with reads and no batch begun")
    {
        rig_t g;
        client_t &c = g.c;
        cohort_engine &e = g.start(true);
        reads_t r({"r0"});
        int64_t np = 0;
        CHECK(e.item_begin(r.seqs.data(), 1, &np, &g_templates) == -1);
        CHECK(e.error().find("with no batch begun") != std::string::npos);
        CHECK(e.item_written(1) == -1);
        CHECK(c.calls == 0);
    }
    SUBCASE("the 2nd input asks before the 1st")
    {
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(0, 2, 0, false, true));
        cohort_engine &e = g.start(true);
        rs_segment_t s;
        memset(&s, 0, sizeof(s));
        CHECK(e.next_segment(1, &s) == -1);
        CHECK(e.error().find("before the 1st input's did") != std::string::npos);
        CHECK(c.calls == 0);
    }
    SUBCASE("the driver fails")
    {
        rig_t g;
        client_t &c = g.c;
        c.fail_next = 1;
        cohort_engine &e = g.start(true);
        rs_segment_t s;
        memset(&s, 0, sizeof(s));
        CHECK(e.next_segment(0, &s) == -1);
        CHECK(e.error().find("could not give the next batch") != std::string::npos);
        CHECK(e.check_drained() == -1);
        // The driver is not asked again once it failed.
        CHECK(e.next_segment(0, &s) == 0);
        CHECK(s.kind == RS_SEG_END);
        CHECK(c.calls == 1);
    }
    SUBCASE("the driver answers with an unknown status")
    {
        rig_t g;
        client_t &c = g.c;
        c.status = 2;
        c.serve.push_back(make_batch(0, 2, 0, false, true));
        cohort_engine &e = g.start(true);
        rs_segment_t s;
        memset(&s, 0, sizeof(s));
        CHECK(e.next_segment(0, &s) == -1);
        CHECK(e.error().find("unknown status") != std::string::npos);
        CHECK(e.batches_given() == 0);
    }
    SUBCASE("batches given out of order")
    {
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(2, 2, 4, false, true));
        c.serve.push_back(make_batch(2, 2, 4, false, true));
        cohort_engine &e = g.start(true);
        take(e, c.serve[0], true);
        rs_segment_t s;
        memset(&s, 0, sizeof(s));
        CHECK(e.next_segment(0, &s) == -1);
        CHECK(e.error().find("after batch 2") != std::string::npos);
        CHECK(e.batches_given() == 1);
    }
    SUBCASE("a batch with no reads")
    {
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(0, 2, 0, false, true));
        c.serve[0].d.n_reads = 0;
        cohort_engine &e = g.start(true);
        rs_segment_t s;
        memset(&s, 0, sizeof(s));
        CHECK(e.next_segment(0, &s) == -1);
        CHECK(e.error().find("with no reads") != std::string::npos);
        CHECK(e.batches_given() == 0);
    }
    SUBCASE("a batch whose first read is negative")
    {
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(0, 2, 0, false, true));
        c.serve[0].d.first_read = -1;
        cohort_engine &e = g.start(true);
        rs_segment_t s;
        memset(&s, 0, sizeof(s));
        CHECK(e.next_segment(0, &s) == -1);
        CHECK(e.error().find("with a negative first read") != std::string::npos);
        CHECK(e.batches_given() == 0);
    }
    SUBCASE("a batch without a 1st-input segment")
    {
        rig_t g;
        client_t &c = g.c;
        c.no_seg1 = 1;
        c.serve.push_back(make_batch(0, 2, 0, false, true));
        cohort_engine &e = g.start(true);
        rs_segment_t s;
        memset(&s, 0, sizeof(s));
        CHECK(e.next_segment(0, &s) == -1);
        CHECK(e.error().find("without a segment for the 1st input") != std::string::npos);
        CHECK(e.batches_given() == 0);
    }
    SUBCASE("a paired batch without a 2nd-input segment")
    {
        rig_t g;
        client_t &c = g.c;
        c.no_seg2 = 1;
        c.serve.push_back(make_batch(0, 2, 0, false, true));
        cohort_engine &e = g.start(true);
        rs_segment_t s;
        memset(&s, 0, sizeof(s));
        CHECK(e.next_segment(0, &s) == -1);
        CHECK(e.error().find("without a segment for the 2nd input") != std::string::npos);
        CHECK(e.batches_given() == 0);
    }
    SUBCASE("file segments, plain and BGZF, are handed on as the driver gave them")
    {
        for (const int kind : {(int)RS_SEG_FILE_PLAIN, (int)RS_SEG_FILE_BGZF}) {
            CAPTURE(kind);
            rig_t g;
            client_t &c = g.c;
            c.seg_kind = kind;
            c.serve.push_back(make_batch(0, 2, 0, false, true));
            cohort_engine &e = g.start(true);
            for (int i = 0; i < 2; ++i) {
                rs_segment_t s;
                memset(&s, 0, sizeof(s));
                REQUIRE(e.next_segment(i, &s) == 0);
                CHECK(s.kind == kind);
                CHECK(s.fd == 7 + 2 * i);
                CHECK(s.offset == 4096 + 1000 * (uint64_t)i + 3);
                CHECK(s.skip == 11 + (uint64_t)i);
                CHECK(s.len == c.seg_len[i]);
                CHECK(s.len > 0);
                CHECK(s.check_crc == 1);
                CHECK(s.crc == 0x9e3779b9u + (uint32_t)i);
            }
            CHECK(e.error().empty());
        }
    }
    SUBCASE("RS_SEG_END given as a batch's segment")
    {
        rig_t g;
        client_t &c = g.c;
        c.seg_kind = RS_SEG_END;
        c.serve.push_back(make_batch(0, 2, 0, false, true));
        cohort_engine &e = g.start(true);
        rs_segment_t s;
        memset(&s, 0, sizeof(s));
        CHECK(e.next_segment(0, &s) == -1);
        CHECK(e.error().find("without a segment for the 1st input") != std::string::npos);
        CHECK(e.batches_given() == 0);
    }
    SUBCASE("the driver cannot take a batch's text")
    {
        rig_t g;
        client_t &c = g.c;
        c.fail_done = 1;
        c.serve.push_back(make_batch(0, 2, 0, true, true));
        cohort_engine &e = g.start(true);
        take(e, c.serve[0], true);
        reads_t r(c.serve[0].names);
        int64_t np = 0;
        CHECK(e.item_begin(r.seqs.data(), 4, &np, &g_templates) == 0);
        CHECK(e.item_written(4) == -1);
        CHECK(e.error().find("handing on the SAM text of batch 0") != std::string::npos);
        CHECK(e.batches_done() == 0);
        CHECK(e.check_drained() == -1);
    }
}

TEST_CASE("cohort_engine: a pipeline that stops early is not drained" * doctest::test_suite("unit/cohort_engine"))
{
    SUBCASE("inside a batch's reads")
    {
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(0, 2, 0, true, true));
        cohort_engine &e = g.start(true);
        take(e, c.serve[0], true);
        reads_t r(c.serve[0].names);
        int64_t np = 0;
        CHECK(e.item_begin(r.seqs.data(), 2, &np, &g_templates) == 0);
        CHECK(e.check_drained() == -1);
        CHECK(e.error().find("before every read") != std::string::npos);
    }
    SUBCASE("after a batch's reads were aligned but before its text was complete")
    {
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(0, 2, 0, true, true));
        cohort_engine &e = g.start(true);
        take(e, c.serve[0], true);
        reads_t r(c.serve[0].names);
        int64_t np = 0;
        CHECK(e.item_begin(r.seqs.data(), 4, &np, &g_templates) == 0);
        CHECK(e.check_drained() == -1);
        CHECK(e.error().find("before the SAM text of batch 0") != std::string::npos);
    }
    SUBCASE("before the input ended")
    {
        // Every batch given is written, but the driver was not asked again
        // and the last batch was not the input's last.
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(0, 2, 0, false, true));
        cohort_engine &e = g.start(true);
        take(e, c.serve[0], true);
        item(e, c.serve[0].names, "b0\n", 4, 0);
        REQUIRE(c.done_index == std::vector<int64_t>({0}));
        CHECK(e.check_drained() == -1);
        CHECK(e.error().find("before the input did") != std::string::npos);
    }
    SUBCASE("before the 2nd input's reader took its last segment")
    {
        // The input's last batch, but only the 1st input asked for it.
        rig_t g;
        client_t &c = g.c;
        c.serve.push_back(make_batch(0, 2, 0, true, true));
        cohort_engine &e = g.start(true);
        rs_segment_t s;
        memset(&s, 0, sizeof(s));
        REQUIRE(e.next_segment(0, &s) == 0);
        if (s.free_buf) s.free_buf(s.buf_ctx);
        item(e, c.serve[0].names, "b0\n", 4, 0);
        CHECK(e.check_drained() == -1);
        CHECK(e.error().find("2nd input's reader ended before its last segment") != std::string::npos);
    }
}

// What a driver's run calls: the engine installs itself, runs the pipeline it
// is given, and leaves the pipeline state with no reader or hook of its own
// whether or not the pipeline drained it.
namespace {
struct fake_pipeline_t {
    static client_t *c;
    static bool drain;
    static int runs;
    static bool installed;
    static int run(ktp_aux_t *aux, int pipe_workers)
    {
        ++runs;
        CHECK(pipe_workers == 3);
        installed = aux->streams[0].frks != NULL && aux->streams[0].frks2 == NULL && aux->item_hooks != NULL &&
                    aux->streams[0].inputs_checked;
        if (!drain) return 0;
        // One single-end batch read and written whole, as the pipeline would.
        int n = 0;
        int64_t sz = 0, np = 0, nt = 0;
        read_arena_t *arena = NULL;
        bseq1_t *seqs = bseq_read_fast(1 << 20, &n, aux->streams[0].frks, aux->streams[0].frks2, &sz, &arena, 0);
        REQUIRE(n == c->serve[0].d.n_reads);
        aux->item_hooks->item_begin(aux->item_hooks->ctx, seqs, n, &np, &nt);
        CHECK(np == c->serve[0].d.first_read);
        CHECK(nt == c->serve[0].d.first_template);
        fputs("whole\n", ((cohort_engine *)aux->item_hooks->ctx)->stream());
        aux->item_hooks->item_written(aux->item_hooks->ctx, n);
        free(seqs);
        if (arena != NULL) read_arena_destroy(arena);
        return 0;
    }
};
client_t *fake_pipeline_t::c = NULL;
bool fake_pipeline_t::drain = false;
int fake_pipeline_t::runs = 0;
bool fake_pipeline_t::installed = false;
}  // namespace

TEST_CASE("cohort_engine: run_batches installs, runs the pipeline, uninstalls and checks it drained" *
          doctest::test_suite("unit/cohort_engine"))
{
    for (int drain = 0; drain < 2; ++drain) {
        CAPTURE(drain);
        client_t c;
        c.serve.push_back(make_batch(4, 3, 12, true, false));
        cohort_engine e(make_client(&c));
        REQUIRE(e.ok());
        mem_stream_t st;
        ktp_aux_t aux;
        bind_opt(&aux, &st, false);
        fake_pipeline_t::c = &c;
        fake_pipeline_t::drain = drain != 0;
        fake_pipeline_t::runs = 0;
        fake_pipeline_t::installed = false;
        mem_dist_run_t r = {&aux, "r1.fq", NULL, 3, fake_pipeline_t::run};
        CHECK(e.run_batches(&r) == (drain ? 0 : -1));
        CHECK(fake_pipeline_t::runs == 1);
        CHECK(fake_pipeline_t::installed);
        CHECK(st.frks == NULL);
        CHECK(st.frks2 == NULL);
        CHECK(aux.item_hooks == NULL);
        if (drain)
            CHECK(c.done_text == std::vector<std::string>({"whole\n"}));
        else
            CHECK(e.error().find("before the input did") != std::string::npos);
    }
}

// A pipeline that reads only the first batch's reads (asking for its bases,
// not the reader's 1 MiB default), so a longer segment is left partly unread,
// and writes them whole.
namespace {
struct short_pipeline_t {
    static client_t *c;
    static int run(ktp_aux_t *aux, int)
    {
        int n = 0;
        int64_t sz = 0, np = 0;
        read_arena_t *arena = NULL;
        // The reader stops at the first even read count holding as many bases
        // as asked for: the batch's, when it has an even number of reads.
        bseq1_t *seqs = bseq_read_fast(c->serve[0].d.n_bases, &n, aux->streams[0].frks, aux->streams[0].frks2, &sz, &arena, 0);
        REQUIRE(n == c->serve[0].d.n_reads);
        aux->item_hooks->item_begin(aux->item_hooks->ctx, seqs, n, &np, &g_templates);
        fputs("short\n", ((cohort_engine *)aux->item_hooks->ctx)->stream());
        aux->item_hooks->item_written(aux->item_hooks->ctx, n);
        free(seqs);
        if (arena != NULL) read_arena_destroy(arena);
        return 0;
    }
};
client_t *short_pipeline_t::c = NULL;
}  // namespace

TEST_CASE("cohort_engine: a checked segment the reader stopped short of is checked to its end" *
          doctest::test_suite("unit/cohort_engine"))
{
    // 2 MiB of records after the batch's, past the parser's 1 MiB buffer, so
    // the read that would reach the segment's end (and compare its CRC-32)
    // never happens.
    std::string pad;
    for (int i = 0; pad.size() < ((size_t)2 << 20); ++i)
        pad += "@pad" + std::to_string(i) + "\nACGTACGTAC\n+\nIIIIIIIIII\n";
    const batch_t b = make_batch(4, 4, 12, true, false);   // 4 reads: an even count
    const std::string whole = b.text[0] + pad;
    const uint32_t right = libdeflate_crc32(0, whole.data(), whole.size());
    for (int match = 0; match < 2; ++match) {
        CAPTURE(match);
        client_t c;
        c.serve.push_back(b);
        c.pad1 = pad;
        c.check1 = 1;
        c.crc1 = match ? right : right ^ 1u;
        cohort_engine e(make_client(&c));
        REQUIRE(e.ok());
        mem_stream_t st;
        ktp_aux_t aux;
        bind_opt(&aux, &st, false);
        short_pipeline_t::c = &c;
        mem_dist_run_t r = {&aux, "r1.fq", NULL, 3, short_pipeline_t::run};
        if (!match) fprintf(stderr, "[expected] a read_source CRC-32 ERROR line follows\n");
        CHECK(e.run_batches(&r) == (match ? 0 : -1));
        CHECK(st.frks == NULL);
        CHECK(c.done_text == std::vector<std::string>({"short\n"}));
        if (!match) CHECK(e.error().find("bytes differ from the ones a batch was found in") != std::string::npos);
    }
}

TEST_CASE("cohort_engine: indexed-gzip owners are released on unused, queued and rejected input" *
          doctest::test_suite("unit/cohort_engine"))
{
    for (int mode = 0; mode < 3; ++mode) {
        CAPTURE(mode);
        struct owner_client_t {
            int released[2] = {0, 0};  // each owner's own count: one call each
            bool paired;
            bool reject;
        } owner;
        owner.paired = mode != 0;
        owner.reject = mode == 2;
        cohort_client_t client = {};
        client.ctx = &owner;
        client.next_batch = [](void *ctx, cohort_desc_t *d, rs_segment_t seg[2]) -> int {
            auto *c = static_cast<owner_client_t *>(ctx);
            const batch_t b = make_batch(0, 1, 0, true, c->paired);
            *d = b.d;
            seg[0] = mem_segment(b.text[0]);
            seg[1].kind = RS_SEG_FILE_GZIP;
            seg[1].len = 1;
            seg[1].buf_ctx = &c->released[1];
            seg[1].free_buf = [](void *p) { ++*static_cast<int *>(p); };
            if (c->reject) {
                // A returned batch the engine rejects (no reads): it owns
                // both segments then, and must release each owner once.
                seg[0].free_buf(seg[0].buf_ctx);
                seg[0] = seg[1];
                seg[0].buf_ctx = &c->released[0];
                d->n_reads = 0;
            }
            // No inflater is opened: these owners are discarded before any
            // read, so no real checkpoint/descriptor is needed for this test.
            return 1;
        };
        client.batch_done = [](void *, const cohort_desc_t *, text_chunks_t &&) -> int { return 0; };
        {
            cohort_engine engine(client);
            REQUIRE(engine.ok());
            mem_stream_t st;
            ktp_aux_t aux;
            bind_opt(&aux, &st, owner.paired);
            engine.install(&aux, owner.paired);
            rs_segment_t first = {};
            if (owner.reject) {
                CHECK(engine.next_segment(0, &first) == -1);
                CHECK(owner.released[0] == 1);
                CHECK(owner.released[1] == 1);
            } else {
                REQUIRE(engine.next_segment(0, &first) == 0);
                REQUIRE(first.kind == RS_SEG_MEM);
                if (first.free_buf != NULL) first.free_buf(first.buf_ctx);
                CHECK(owner.released[0] == 0);
                CHECK(owner.released[1] == (owner.paired ? 0 : 1));
            }
            engine.uninstall(&aux);
        }
        CHECK(owner.released[0] == (owner.reject ? 1 : 0));
        CHECK(owner.released[1] == 1);
    }
}

// The policy main_mem's split-run check applies (src/mem_dist.h).
TEST_CASE("mem_dist: the modes a split run refuses, and when it carries the insert-size estimate" *
          doctest::test_suite("unit/cohort_engine"))
{
    mem_opt_t *opt = mem_opt_init();
    REQUIRE(opt != NULL);
    CHECK(mem_dist_unsupported(opt, 0, 0, 0) == NULL);
    CHECK(std::string(mem_dist_unsupported(opt, 1, 0, 0)) == "--legacy-reader cannot be split over several processes");
    CHECK(std::string(mem_dist_unsupported(opt, 0, 1, 0)) == "--profile cannot be split over several processes");
    CHECK(std::string(mem_dist_unsupported(opt, 0, 0, 1)) == "--fastq-list cannot be split over several processes");
    opt->bam_mode = 1;
    CHECK(std::string(mem_dist_unsupported(opt, 0, 0, 0)) == "--bam cannot be split over several processes");
    opt->bam_mode = 0;
    opt->meth_mode = 1;
    CHECK(std::string(mem_dist_unsupported(opt, 0, 0, 0)) == "--meth cannot be split over several processes");
    opt->meth_mode = 0;
    // A negative window other than auto (-1) is a window the chain cap takes
    // from the estimate, but -I does not publish it early and the warning
    // does not cover it, so it is refused rather than run with another window.
    opt->mate_concordant_window = -2;
    const char *why = mem_dist_unsupported(opt, 0, 0, 0);
    REQUIRE(why != NULL);
    CHECK(std::string(why) == "--extend-mate-concordant with a negative window other than -1 (auto) cannot be split over several processes");
    opt->mate_concordant_window = -1;
    CHECK(mem_dist_unsupported(opt, 0, 0, 0) == NULL);
    opt->mate_concordant_window = 0;

    // The estimate is read only by the mate-concordant chain cap, with the
    // window taken from it (-1), on two files of mates (-p does not carry it);
    // -I fixes it.
    for (int window : {0, -1, 500})
        for (int chains : {0, 20})
            for (int paired = 0; paired < 2; ++paired)
                for (int fixed = 0; fixed < 2; ++fixed) {
                    CAPTURE(window);
                    CAPTURE(chains);
                    CAPTURE(paired);
                    CAPTURE(fixed);
                    opt->mate_concordant_window = window;
                    opt->max_extend_chains = chains;
                    const int want = window == -1 && chains > 0 && paired && !fixed;
                    CHECK(mem_dist_carries_insert_estimate(opt, paired, fixed) == want);
                }
    free(opt);
}

// The reader over the engine's sources: every batch read is the batch served,
// read for read, and the driver is asked for a batch only after the reader
// has returned the one before (it finishes a batch without being given
// another).
static void read_through(bool paired, bool last_flag)
{
    const int pairs = 4;
    const int64_t task = (paired ? 2 : 1) * pairs * 10;
    client_t c;
    // Batches 0, 3 and 5 of an input whose batches hold 4 pairs, the last a
    // short one when it is the input's last.
    c.serve.push_back(make_batch(0, pairs, 0, false, paired));
    c.serve.push_back(make_batch(3, pairs, 12, false, paired));
    if (last_flag)
        c.serve.push_back(make_batch(5, 3, 20, true, paired));
    else
        c.serve.push_back(make_batch(5, pairs, 20, false, paired));
    cohort_engine e(make_client(&c));
    REQUIRE(e.ok());
    mem_stream_t st;
    ktp_aux_t aux;
    bind_opt(&aux, &st, paired);
    e.install(&aux, paired);
    for (size_t k = 0; k <= c.serve.size(); ++k) {
        int n = 0;
        int64_t sz = 0;
        read_arena_t *arena = NULL;
        bseq1_t *seqs = bseq_read_fast(task, &n, st.frks, st.frks2, &sz, &arena, 0);
        if (k == c.serve.size()) {
            CHECK(n == 0);
        } else {
            const batch_t &b = c.serve[k];
            REQUIRE(n == b.d.n_reads);
            CHECK(sz == b.d.n_bases);
            for (int i = 0; i < n; ++i) CHECK(std::string(seqs[i].name) == b.names[i]);
            // Reading batch k asked for batches 0..k and no further.
            CHECK(c.calls == (int)k + 1);
        }
        free(seqs);
        if (arena != NULL) read_arena_destroy(arena);
    }
    // A last batch ends the input without the driver; otherwise its "no more".
    CHECK(c.calls == (int)c.serve.size() + (last_flag ? 0 : 1));
    e.uninstall(&aux);
    CHECK(e.batches_given() == (int64_t)c.serve.size());
}

TEST_CASE("cohort_engine: the reader reads each served batch whole and asks for the next only after it" *
          doctest::test_suite("unit/cohort_engine"))
{
    for (int paired = 0; paired < 2; ++paired)
        for (int last = 0; last < 2; ++last) {
            CAPTURE(paired);
            CAPTURE(last);
            read_through(paired != 0, last != 0);
        }
}
