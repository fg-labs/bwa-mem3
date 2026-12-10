/* src/mem_dist_local.cpp -- test-only (TESTING_BUILD=1): a driver for the seam
 * in src/mem_dist.h that runs one process as rank r of R, with no MPI, so the
 * seam, the rank-side engine (src/cohort_engine.h) and the offset writer
 * (src/offset_writer.h) can be tested by an ordinary build
 * (test/regression/dist_subset_identity.sh).
 *
 *   BWAMEM3_TESTING_DIST=<r>/<R>        play rank r (0-based) of R
 *   BWAMEM3_TESTING_DIST_INPUT=file|mem serve each batch as a byte range of the
 *                                       input file (default) or as a copy in
 *                                       memory
 *   BWAMEM3_TESTING_DIST_LENGTHS=<path> pass 2 (below); unset or empty: pass 1
 *   BWAMEM3_TESTING_DIST_BLOCK=<bytes>  pass 2's block size, a power of two
 *                                       (default 4096)
 *   BWAMEM3_TESTING_DIST_HOLD=<seconds> hold each next_batch until every batch
 *                                       given so far has been handed on, as a
 *                                       coordinator may (src/cohort_coord.h);
 *                                       give up with an error after that many
 *                                       seconds (1 to 600; unset: no hold)
 *
 * The process scans the inputs itself (cohort_scan_next) and aligns the
 * batches whose index is r modulo R, in order, reading their segments from
 * the files it scanned (a file renamed over an input after the scan is not
 * read). It needs -o <path> and plain (uncompressed) regular input files, and
 * refuses to write a file of its own (below) that is one of the inputs. Each
 * number is a decimal integer with no sign or space.
 *
 * Pass 1 (the lengths are not known yet): the text of its batches goes to
 * <path>.r<r>, in order, and one line "<index>\t<length>" per batch to
 * <path>.r<r>.lengths; rank 0 also writes the header to <path>.header and a
 * line "header\t<length>" to its lengths file. <path> itself is not written.
 *
 * Pass 2: given the lengths files of every rank, concatenated, each batch is
 * written into <path> (which must exist; it is not truncated, so all R
 * processes can run at once) at the offset the header and the earlier
 * batches give, split by out_plan: there is no root to send the head and tail
 * to, so this process writes them too, but the body is whole aligned blocks
 * as a rank writes it. Rank 0 writes the header and sets the file's length.
 * Each batch's text must have the length the table gives it.
 */
#include "mem_dist.h"

#ifdef BWAMEM3_TESTING

#include <cerrno>
#include <chrono>
#include <cinttypes>
#include <cstdarg>
#include <cstdio>
#include <condition_variable>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <limits>
#include <mutex>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include "cohort_border.h"
#include "cohort_engine.h"
#include "fast_reader.h"
#include "fast_reader_bseq.h"
#include "fr_fastq.h"
#include "io_utils.h"
#include "offset_writer.h"
#include "rescue_env.h"
#include "utils.h"

namespace {

struct local_t {
    int rank = 0, n_ranks = 1;
    bool mem_input = false;
    std::string lengths_path;          /* empty: pass 1 */
    uint64_t block = 4096;

    cohort_engine *engine = NULL;
    std::string out;
    bool failed = false;

    /* pass 1 */
    FILE *text_fp = NULL, *len_fp = NULL;
    /* pass 2 */
    int out_fd = -1;
    std::vector<int64_t> table_len;    /* by batch index; -1 where the table has none */
    int64_t table_header_len = -1;
    std::vector<uint64_t> offset;      /* by batch index */
    uint64_t total = 0;

    uint64_t header_len = 0;
    /* The read inputs as named on the command line (empty: none), so
     * open_output can refuse an output file that is one of them. */
    std::string in_name[2];
    /* The inputs as scan_inputs opened them: the segments are read from these
     * descriptors, so a file put in place of an input after the scan is not
     * read. */
    int in_fd[2] = {-1, -1};
    std::vector<cohort_desc_t> mine;   /* this rank's batches, in order */
    size_t next = 0;
    int64_t n_batches = 0;

    /* BWAMEM3_TESTING_DIST_HOLD: next_batch (read step) waits until
     * batch_done (write step) has handed on every batch given so far. */
    int hold_s = 0;                    /* 0: no hold */
    std::mutex hold_mu;
    std::condition_variable hold_cv;
    size_t n_handed = 0;               /* batches handed on (batch_done) */
    int64_t n_held = 0;                /* next_batch calls that had to wait */
};

/* Never destroyed: a pipeline thread that fails ends the process with exit()
 * while the read thread may still be in next_batch, and exit runs static
 * destructors (src/mem_dist.h, "Failures"). */
local_t &g_local = *new local_t;

/* "[E::mem_dist_local] <message>" and its newline in one write, since the
 * other ranks' processes may share this stderr; -1, so `return LOCAL_ERR(...)`. */
__attribute__((format(printf, 1, 2))) int local_err(const char *fmt, ...)
{
    char line[4096];
    const int pre = snprintf(line, sizeof(line), "[E::mem_dist_local] ");
    va_list ap;
    va_start(ap, fmt);
    const int got = vsnprintf(line + pre, sizeof(line) - (size_t)pre - 1, fmt, ap);
    va_end(ap);
    size_t n = (size_t)pre + (got < 0 ? 0 : (size_t)got);
    if (n > sizeof(line) - 2) n = sizeof(line) - 2;
    line[n++] = '\n';
    fwrite(line, 1, n, stderr);
    return -1;
}
#define LOCAL_ERR(...) local_err(__VA_ARGS__)

bool pass2(const local_t &l) { return !l.lengths_path.empty(); }

/* `s` as a decimal integer in [lo, hi], digit first, nothing after: 0, or -1. */
int parse_strict(const char *s, long long lo, long long hi, long long *out)
{
    bool bad = false;
    const long long v = bwa3_env_int_strict(s, lo, hi, lo - 1, &bad);
    if (bad || v < lo) return -1;
    *out = v;
    return 0;
}

/* Hold mode: wait until every batch given so far has been handed on. */
int hold(local_t *l)
{
    std::unique_lock<std::mutex> lk(l->hold_mu);
    if (l->n_handed == l->next) return 0;
    ++l->n_held;
    if (!l->hold_cv.wait_for(lk, std::chrono::seconds(l->hold_s), [l] { return l->n_handed == l->next; }))
        return LOCAL_ERR("next_batch waited %d s for batch %" PRId64 " to be handed on", l->hold_s,
                         l->mine[l->n_handed].index);
    return 0;
}

int next_batch(void *ctx, cohort_desc_t *d, rs_segment_t seg[2])
{
    local_t *l = (local_t *)ctx;
    if (l->hold_s > 0 && hold(l) != 0) return -1;
    if (l->next >= l->mine.size()) return 0;
    *d = l->mine[l->next++];
    for (int i = 0; i < 2 && l->in_fd[i] >= 0; ++i) {
        const uint64_t len = d->uend[i] - d->ubeg[i];
        if (!l->mem_input) {
            seg[i].kind = RS_SEG_FILE_PLAIN;
            seg[i].fd = l->in_fd[i];
            seg[i].offset = d->ubeg[i];
            seg[i].len = (size_t)len;
            continue;
        }
        unsigned char *buf = len > 0 ? (unsigned char *)malloc((size_t)len) : NULL;
        if (len > 0 && (buf == NULL || !pread_all(l->in_fd[i], buf, (size_t)len, (off_t)d->ubeg[i]))) {
            const int err = errno;
            free(buf);
            if (i == 1) free((void *)seg[0].buf);
            return LOCAL_ERR("reading batch %" PRId64 " of input %d failed: %s", d->index, i + 1,
                             err != 0 ? strerror(err) : "end of file");
        }
        seg[i].kind = RS_SEG_MEM;
        seg[i].buf = buf;
        seg[i].len = (size_t)len;
        seg[i].free_buf = free;
        seg[i].buf_ctx = buf;
    }
    return 1;
}

int write_all(FILE *fp, const text_chunks_t &t)
{
    return t.for_each_piece(0, t.size(), [fp](const char *p, size_t n) {
        return fwrite(p, 1, n, fp) == n ? 0 : -1;
    });
}

/* Batch *d is handed on: release a next_batch held for it. */
int handed_on(local_t *l)
{
    {
        std::lock_guard<std::mutex> lk(l->hold_mu);
        ++l->n_handed;
    }
    l->hold_cv.notify_one();
    return 0;
}

int batch_done(void *ctx, const cohort_desc_t *d, text_chunks_t &&text)
{
    local_t *l = (local_t *)ctx;
    if (!pass2(*l)) {
        if (write_all(l->text_fp, text) != 0 ||
            fprintf(l->len_fp, "%" PRId64 "\t%" PRIu64 "\n", d->index, text.size()) < 0)
            return LOCAL_ERR("writing batch %" PRId64 " to %s.r%d failed: %s", d->index, l->out.c_str(),
                             l->rank, strerror(errno));
        return handed_on(l);
    }
    if ((uint64_t)l->table_len[d->index] != text.size())
        return LOCAL_ERR("batch %" PRId64 " is %" PRIu64 " bytes, the lengths table says %" PRId64, d->index,
                         text.size(), l->table_len[d->index]);
    const uint64_t off = l->offset[d->index], len = text.size();
    const out_plan_t p = out_plan(off, len, l->block);
    /* The body as its owner writes it, then the head and the tail as the root
     * would. */
    int err = out_write_range(l->out_fd, text, p.head_len, p.body_len, p.body_off);
    if (err == 0) err = out_write_range(l->out_fd, text, 0, p.head_len, off);
    if (err == 0) err = out_write_range(l->out_fd, text, p.head_len + p.body_len, p.tail_len, p.body_off + p.body_len);
    if (err != 0)
        return LOCAL_ERR("writing batch %" PRId64 " to %s failed: %s", d->index, l->out.c_str(), strerror(err));
    return handed_on(l);
}

/* Parse the concatenated lengths files of pass 1: lines "<index>\t<length>",
 * and one "header\t<length>". A repeated index or header line (a stale or
 * doubled file) is an error. */
int read_table(local_t *l)
{
    FILE *fp = fopen(l->lengths_path.c_str(), "r");
    if (fp == NULL) return LOCAL_ERR("cannot open %s: %s", l->lengths_path.c_str(), strerror(errno));
    char line[128];
    int rc = 0;
    while (rc == 0 && fgets(line, sizeof(line), fp) != NULL) {
        char *nl = strchr(line, '\n'), *tab = strchr(line, '\t');
        long long k = -1, len = -1;
        if (nl == NULL || tab == NULL) {
            rc = LOCAL_ERR("%s: malformed line", l->lengths_path.c_str());
            break;
        }
        *nl = *tab = '\0';
        if (parse_strict(tab + 1, 0, INT64_MAX, &len) != 0) {
            rc = LOCAL_ERR("%s: bad length %s", l->lengths_path.c_str(), tab + 1);
            break;
        }
        if (strcmp(line, "header") == 0) {
            if (l->table_header_len >= 0)
                rc = LOCAL_ERR("%s: more than one header line", l->lengths_path.c_str());
            l->table_header_len = (int64_t)len;
            continue;
        }
        if (parse_strict(line, 0, 1 << 24, &k) != 0) {
            rc = LOCAL_ERR("%s: bad batch index %s", l->lengths_path.c_str(), line);
            break;
        }
        if ((size_t)k >= l->table_len.size()) l->table_len.resize((size_t)k + 1, -1);
        if (l->table_len[(size_t)k] >= 0) {
            rc = LOCAL_ERR("%s: batch %lld is listed more than once", l->lengths_path.c_str(), k);
            break;
        }
        l->table_len[(size_t)k] = (int64_t)len;
    }
    if (rc == 0 && ferror(fp)) rc = LOCAL_ERR("reading %s failed", l->lengths_path.c_str());
    fclose(fp);
    if (rc == 0 && l->table_header_len < 0) rc = LOCAL_ERR("%s: no header length", l->lengths_path.c_str());
    return rc;
}

/* -1, with an error, when `path` exists and is one of the read inputs as
 * they are now (same device and inode, so a hard or symbolic link counts): a
 * driver output opened on it would truncate or overwrite the input. */
int refuse_input_alias(const local_t &l, const std::string &path)
{
    struct stat st, in;
    if (stat(path.c_str(), &st) != 0) return 0;
    for (int i = 0; i < 2; ++i)
        if (!l.in_name[i].empty() && stat(l.in_name[i].c_str(), &in) == 0 && st.st_dev == in.st_dev &&
            st.st_ino == in.st_ino)
            return LOCAL_ERR("%s is read input %d; refusing to write to it", path.c_str(), i + 1);
    return 0;
}

FILE *open_output(void *ctx, const char *out_path)
{
    local_t *l = (local_t *)ctx;
    if (out_path == NULL) {   /* refused already by mem_dist_local_from_env */
        LOCAL_ERR("BWAMEM3_TESTING_DIST needs -o <path>");
        return NULL;
    }
    l->out = out_path;
    /* Every file this process writes, checked before any is opened. */
    {
        std::vector<std::string> outs;
        if (!pass2(*l)) {
            const std::string base = l->out + ".r" + std::to_string(l->rank);
            outs.push_back(base);
            outs.push_back(base + ".lengths");
            if (l->rank == 0) outs.push_back(l->out + ".header");
        } else {
            outs.push_back(l->out);
        }
        for (const std::string &o : outs)
            if (refuse_input_alias(*l, o) != 0) return NULL;
    }
    static const cohort_client_t client = {&g_local, next_batch, batch_done};
    l->engine = new cohort_engine(client);
    if (!l->engine->ok()) {
        LOCAL_ERR("cannot make the SAM text sink: %s", strerror(errno));
        return NULL;
    }
    if (!pass2(*l)) {
        const std::string base = l->out + ".r" + std::to_string(l->rank);
        l->text_fp = fopen(base.c_str(), "w");
        l->len_fp = fopen((base + ".lengths").c_str(), "w");
        if (l->text_fp == NULL || l->len_fp == NULL) {
            LOCAL_ERR("cannot open %s or its .lengths: %s", base.c_str(), strerror(errno));
            return NULL;
        }
    } else {
        if (read_table(l) != 0) return NULL;
        l->out_fd = open(out_path, O_WRONLY);
        if (l->out_fd < 0) {
            LOCAL_ERR("cannot open %s (pass 2 writes into an existing file): %s", out_path, strerror(errno));
            return NULL;
        }
    }
    return l->engine->stream();
}

int header_done(void *ctx)
{
    local_t *l = (local_t *)ctx;
    text_chunks_t h;
    const int err = l->engine->cut(&h);
    if (err != 0) return LOCAL_ERR("capturing the header failed: %s", strerror(err));
    l->header_len = h.size();
    if (!pass2(*l)) {
        if (l->rank != 0) return 0;
        FILE *fp = fopen((l->out + ".header").c_str(), "w");
        const int bad = fp == NULL || write_all(fp, h) != 0;
        if ((fp != NULL && fclose(fp) != 0) || bad ||
            fprintf(l->len_fp, "header\t%" PRIu64 "\n", h.size()) < 0)
            return LOCAL_ERR("writing %s.header failed", l->out.c_str());
        return 0;
    }
    if ((uint64_t)l->table_header_len != h.size())
        return LOCAL_ERR("the header is %" PRIu64 " bytes, the lengths table says %" PRId64, h.size(),
                         l->table_header_len);
    if (l->rank == 0) {
        const int werr = out_write_range(l->out_fd, h, 0, h.size(), 0);
        if (werr != 0) return LOCAL_ERR("writing the header to %s failed: %s", l->out.c_str(), strerror(werr));
    }
    return 0;
}

/* Find every batch of the inputs as a single process would read them. */
int scan_inputs(local_t *l, const mem_dist_run_t *r, std::vector<cohort_desc_t> *all)
{
    const char *fn[2] = {r->fn1, r->fn2};
    fast_reader_t *fr[2] = {NULL, NULL};
    fr_fastq_t *p[2] = {NULL, NULL};
    int rc = 0;
    for (int i = 0; i < 2 && fn[i] != NULL && rc == 0; ++i) {
        struct stat st;
        const int fd = open(fn[i], O_RDONLY);
        if (fd < 0 || fstat(fd, &st) != 0) {
            rc = LOCAL_ERR("cannot open %s: %s", fn[i], strerror(errno));
            if (fd >= 0) close(fd);
            break;
        }
        if (!S_ISREG(st.st_mode)) {
            close(fd);
            rc = LOCAL_ERR("%s: BWAMEM3_TESTING_DIST needs regular input files", fn[i]);
            break;
        }
        /* The segments are read from this file, the one scanned (run). */
        l->in_fd[i] = dup(fd);
        if (l->in_fd[i] < 0) {
            rc = LOCAL_ERR("cannot keep a descriptor of %s: %s", fn[i], strerror(errno));
            close(fd);
            break;
        }
        const char *err = NULL;
        fr[i] = fast_reader_dopen(fd, &err);
        if (fr[i] == NULL) {
            rc = LOCAL_ERR("%s: %s", fn[i], err ? err : "cannot open");
            break;
        }
        p[i] = fr_fastq_init(fr[i]);
    }
    if (rc == 0) {
        cohort_scan_t *s = cohort_scan_new(p[0], p[1]);
        for (;;) {
            cohort_desc_t d;
            const char *err = NULL, *warn = NULL;
            const int got = cohort_scan_next(s, r->aux->task_size, &d, &err, &warn);
            /* A warning that comes with a batch is printed by the reader of
             * the rank that reads it; one after the last batch (a 2nd input
             * longer than the 1st) is read by no rank, so rank 0 says it. */
            if (warn != NULL && got == 0 && l->rank == 0)
                fprintf(stderr, "[W::" BSEQ_READ_FAST_TAG "] %s\n", warn);
            if (got == 1) {
                all->push_back(d);
                continue;
            }
            if (got < 0) rc = LOCAL_ERR("%s", err ? err : "scanning the input failed");
            break;
        }
        cohort_scan_free(s);
        for (int i = 0; i < 2 && rc == 0; ++i)
            if (fr[i] != NULL && fast_reader_format(fr[i]) != FR_PLAIN)
                rc = LOCAL_ERR("%s: BWAMEM3_TESTING_DIST needs uncompressed input", fn[i]);
    }
    for (int i = 0; i < 2; ++i) {
        if (p[i] != NULL) fr_fastq_destroy(p[i]);
        if (fr[i] != NULL) fast_reader_close(fr[i]);
    }
    return rc;
}

int run(void *ctx, mem_dist_run_t *r)
{
    local_t *l = (local_t *)ctx;
    std::vector<cohort_desc_t> all;
    if (scan_inputs(l, r, &all) != 0) return -1;
    l->n_batches = (int64_t)all.size();
    for (const cohort_desc_t &d : all)
        if (d.index % l->n_ranks == l->rank) l->mine.push_back(d);
    if (pass2(*l)) {
        if ((int64_t)l->table_len.size() != l->n_batches)
            return LOCAL_ERR("the lengths table has %zu batches, the input %" PRId64, l->table_len.size(),
                             l->n_batches);
        /* Every offset and the end are checked against the largest file
         * offset here, before any rank writes: a wrapped sum would place a
         * later batch, whose own length is right, over the header. */
        const uint64_t off_max = (uint64_t)std::numeric_limits<off_t>::max();
        uint64_t at = l->header_len;
        for (int64_t k = 0; k < l->n_batches; ++k) {
            if (l->table_len[k] < 0) return LOCAL_ERR("the lengths table has no batch %" PRId64, k);
            if (at > off_max || (uint64_t)l->table_len[k] > off_max - at)
                return LOCAL_ERR("the lengths table's batches run past the largest file offset at batch %" PRId64, k);
            l->offset.push_back(at);
            at += (uint64_t)l->table_len[k];
        }
        l->total = at;
    }
    /* The segments come from the descriptors scan_inputs opened, not from a
     * second open of the names. */
    if (l->engine->run_batches(r) != 0) return LOCAL_ERR("%s", l->engine->error().c_str());
    /* A drained engine was asked until the driver had no more (every batch
     * given) or given the input's last batch (the last of whichever rank's
     * list holds it), and handed on every batch it was given. */
    xassert(l->engine->batches_done() == (int64_t)l->mine.size(), "a drained engine left batches unwritten");
    if (bwa_verbose >= 4) {
        fprintf(stderr, "[M::mem_dist_local] rank %d of %d (%s segments, pass %d): aligned %zu of %" PRId64
                        " batches\n", l->rank, l->n_ranks, l->mem_input ? "memory" : "file", pass2(*l) ? 2 : 1,
                l->mine.size(), l->n_batches);
        if (l->hold_s > 0)
            fprintf(stderr, "[M::mem_dist_local] rank %d: next_batch waited for an earlier batch %" PRId64
                            " times\n", l->rank, l->n_held);
    }
    return 0;
}

int finish(void *ctx)
{
    local_t *l = (local_t *)ctx;
    int rc = 0;
    if (l->engine != NULL) {
        const int err = l->engine->close_stream();
        if (err != 0) rc = LOCAL_ERR("closing the SAM text sink failed: %s", strerror(err));
        delete l->engine;
        l->engine = NULL;
    }
    if (l->text_fp != NULL && fclose(l->text_fp) != 0) rc = LOCAL_ERR("closing %s.r%d failed", l->out.c_str(), l->rank);
    if (l->len_fp != NULL && fclose(l->len_fp) != 0) rc = LOCAL_ERR("closing the lengths file failed");
    l->text_fp = l->len_fp = NULL;
    if (l->out_fd >= 0) {
        /* Every byte up to the total is some rank's, so this never cuts
         * another rank's bytes; it drops anything the file held past them. */
        if (l->rank == 0 && l->total > 0 && ftruncate(l->out_fd, (off_t)l->total) != 0)
            rc = LOCAL_ERR("setting the length of %s failed: %s", l->out.c_str(), strerror(errno));
        if (close(l->out_fd) != 0) rc = LOCAL_ERR("closing %s failed: %s", l->out.c_str(), strerror(errno));
        l->out_fd = -1;
    }
    for (int i = 0; i < 2; ++i)
        if (l->in_fd[i] >= 0) close(l->in_fd[i]);
    return rc != 0;
}

/* rank and n_ranks are set by mem_dist_local_from_env. */
mem_dist_ops_t g_local_ops = {&g_local, 1, 0, open_output, header_done, run, finish};

}  // namespace

int mem_dist_local_from_env(const char *out_path, const char *fn1, const char *fn2, const mem_dist_ops_t **out)
{
    *out = NULL;
    const char *dist = getenv("BWAMEM3_TESTING_DIST");
    if (dist == NULL || *dist == '\0') return 0;
    const char *slash = strchr(dist, '/');
    long long r = -1, n = -1;
    if (slash == NULL || parse_strict(slash + 1, 1, 64, &n) != 0 ||
        parse_strict(std::string(dist, (size_t)(slash - dist)).c_str(), 0, n - 1, &r) != 0) {
        fprintf(stderr, "ERROR: BWAMEM3_TESTING_DIST=%s is not <rank>/<ranks> with 0 <= rank < ranks <= 64\n", dist);
        return -1;
    }
    if (out_path == NULL) {
        fprintf(stderr, "ERROR: BWAMEM3_TESTING_DIST needs -o <path>\n");
        return -1;
    }
    local_t &l = g_local;
    l.in_name[0] = fn1 != NULL ? fn1 : "";
    l.in_name[1] = fn2 != NULL ? fn2 : "";
    l.rank = (int)r;
    l.n_ranks = (int)n;
    const char *in = getenv("BWAMEM3_TESTING_DIST_INPUT");
    if (in != NULL && *in != '\0' && strcmp(in, "file") != 0 && strcmp(in, "mem") != 0) {
        fprintf(stderr, "ERROR: BWAMEM3_TESTING_DIST_INPUT=%s is not file or mem\n", in);
        return -1;
    }
    l.mem_input = in != NULL && strcmp(in, "mem") == 0;
    const char *lengths = getenv("BWAMEM3_TESTING_DIST_LENGTHS");
    l.lengths_path = lengths != NULL ? lengths : "";
    const char *block = getenv("BWAMEM3_TESTING_DIST_BLOCK");
    if (block != NULL && *block != '\0') {
        long long b = 0;
        if (parse_strict(block, 1, 1LL << 30, &b) != 0 || (b & (b - 1)) != 0) {
            fprintf(stderr, "ERROR: BWAMEM3_TESTING_DIST_BLOCK=%s is not a power of two up to 2^30\n", block);
            return -1;
        }
        l.block = (uint64_t)b;
    }
    const char *hold_s = getenv("BWAMEM3_TESTING_DIST_HOLD");
    if (hold_s != NULL && *hold_s != '\0') {
        long long h = 0;
        if (parse_strict(hold_s, 1, 600, &h) != 0) {
            fprintf(stderr, "ERROR: BWAMEM3_TESTING_DIST_HOLD=%s is not a number of seconds from 1 to 600\n", hold_s);
            return -1;
        }
        l.hold_s = (int)h;
    }
    g_local_ops.n_ranks = l.n_ranks;
    g_local_ops.rank = l.rank;
    *out = &g_local_ops;
    return 0;
}

#endif /* BWAMEM3_TESTING */
