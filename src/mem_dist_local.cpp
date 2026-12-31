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
 *                                       coordinator may (src/cohort_coord.h),
 *                                       and, with two or more pipeline
 *                                       workers, hand on a rank's first batch
 *                                       only once the next request has been
 *                                       made, so that request is held (one
 *                                       worker reads the next batch only after
 *                                       this one is written); give up with
 *                                       an error after that many seconds (1 to
 *                                       600; unset: no hold)
 *
 * The process scans the inputs itself (cohort_scan_next) and aligns the
 * batches whose index is r modulo R, in order, reading their segments from
 * the files it scanned (a file renamed over an input after the scan is not
 * read). It needs -o <path> and plain (uncompressed) regular input files (a
 * FIFO is refused without waiting for a writer), and refuses to write a file
 * of its own (below) that is one of the inputs: the inputs are opened first,
 * and each output is opened without truncating and compared with them by
 * device and inode before it is truncated or written. Each number is a
 * decimal integer with no sign or space.
 *
 * The input is split where a batch's last record ends, so text between two
 * records that the ordinary reader would skip (a line that does not start a
 * record) must not fall at a batch boundary: the next batch's segment would
 * start with it, which the segment reader refuses. The scan refuses such an
 * input before any batch is given (check_batch_start), and one that reaches
 * a batch index past the lengths table's bound (LOCAL_MAX_INDEX).
 *
 * Pass 1 (the lengths are not known yet): the text of its batches goes to
 * <path>.r<r>, in order, and one line "<index>\t<length>" per batch to
 * <path>.r<r>.lengths; rank 0 also writes the header to <path>.header and a
 * line "header\t<length>" to its lengths file. <path> itself is not written,
 * and a run with one of these files that is another of them, another rank's
 * (or rank 0's header), or an existing <path> (through a hard or symbolic
 * link), is refused before any is truncated.
 * These files are truncated when they are opened, before the scan, so a run
 * refused afterwards (an input check_batch_start refuses, say) leaves them
 * empty or partial: a set from an earlier run with the same <path> is not
 * kept, and a caller that still needs one must use another <path>.
 *
 * Pass 2: given the lengths files of every rank, concatenated, each batch is
 * written into <path> (which must exist; it is not truncated, so all R
 * processes can run at once) at the offset the header and the earlier
 * batches give, split by out_plan: there is no root to send the head and tail
 * to, so this process writes them too, but the body is whole aligned blocks
 * as a rank writes it. <path> must not be one of pass 1's files, of any
 * rank (through a link): that is refused before it is written. Rank 0
 * writes the header, once the whole table has been checked against the
 * input, and sets the file's length.
 * Each batch's text must have the length the table gives it.
 */
#include "mem_dist.h"

#ifdef BWAMEM3_TESTING

#include <algorithm>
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
    int header_fd = -1;                /* rank 0: <path>.header */
    /* pass 2 */
    int out_fd = -1;
    std::vector<int64_t> table_len;    /* by batch index; -1 where the table has none */
    int64_t table_header_len = -1;
    std::vector<uint64_t> offset;      /* by batch index */
    uint64_t total = 0;
    text_chunks_t header;              /* rank 0: written once the table is checked */

    uint64_t header_len = 0;
    /* The read inputs as named on the command line (empty: none). */
    std::string in_name[2];
    /* The inputs as open_output opened them, before any output: the scan and
     * the segments read these descriptors, so a file put in place of an input
     * afterwards is not read, and each output is compared with in_st (device
     * and inode) through its own descriptor before it is truncated. */
    int in_fd[2] = {-1, -1};
    struct stat in_st[2];
    struct stat table_st;              /* pass 2: the lengths table read (have_table) */
    bool have_table = false;
    std::vector<cohort_desc_t> mine;   /* this rank's batches, in order */
    size_t next = 0;
    int64_t n_batches = 0;

    /* BWAMEM3_TESTING_DIST_HOLD: next_batch (read step) waits until
     * batch_done (write step) has handed on every batch given so far. */
    int hold_s = 0;                    /* 0: no hold */
    std::mutex hold_mu; // not static
    std::condition_variable hold_cv; // not static
    size_t n_handed = 0;               /* batches handed on (batch_done) */
    size_t n_asked = 0;                /* next_batch calls */
    int pipe_workers = 1;              /* the pipeline's (run) */
    std::condition_variable asked_cv;  /* n_asked grew */ // not static
    int64_t n_held = 0;                /* next_batch calls that had to wait */
};

/* Never destroyed: a pipeline thread that fails ends the process with exit()
 * while the read thread may still be in next_batch, and exit runs static
 * destructors (src/mem_dist.h, "Failures"). */
local_t &g_local = *new local_t;

/* The largest batch index the lengths table takes: pass 1 refuses a scan that
 * reaches past it, so pass 2 can read every table pass 1 writes. */
#define LOCAL_MAX_INDEX (1LL << 24)

/* "[E::mem_dist_local] <message>" and its newline in one write, since the
 * other ranks' processes may share this stderr; -1, so `return LOCAL_ERR(...)`.
 * The whole message, however long (a long path must not push out the reason
 * that follows it); if it cannot be sized or allocated, the format string
 * itself stands in. */
__attribute__((format(printf, 1, 2))) int local_err(const char *fmt, ...)
{
    static const char pre[] = "[E::mem_dist_local] ";
    const size_t pre_len = sizeof(pre) - 1;
    va_list ap, ap2;
    va_start(ap, fmt);
    va_copy(ap2, ap);
    const int need = vsnprintf(NULL, 0, fmt, ap);
    va_end(ap);
    char *line = need >= 0 ? (char *)malloc(pre_len + (size_t)need + 2) : NULL;
    if (line != NULL) {
        memcpy(line, pre, pre_len);
        vsnprintf(line + pre_len, (size_t)need + 1, fmt, ap2);
        line[pre_len + (size_t)need] = '\n';
        fwrite(line, 1, pre_len + (size_t)need + 1, stderr);
        free(line);
    } else {
        fprintf(stderr, "%s%s\n", pre, fmt);
    }
    va_end(ap2);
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
    ++l->n_asked;
    l->asked_cv.notify_all();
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

/* Hold mode: before the rank's first batch is handed on, wait until the read
 * step has asked for the next one, so that request is held (hold) whatever the
 * threads' timing. After a batch with `last` the engine asks for no more, and
 * a pipeline of one worker reads the next batch only after this one is
 * written, so then there is nothing to wait for. */
int await_next_request(local_t *l, const cohort_desc_t *d)
{
    std::unique_lock<std::mutex> lk(l->hold_mu);
    if (l->n_handed != 0 || d->last || l->pipe_workers < 2) return 0;
    if (!l->asked_cv.wait_for(lk, std::chrono::seconds(l->hold_s), [l] { return l->n_asked >= 2; }))
        return LOCAL_ERR("batch %" PRId64 " waited %d s for the request after it", d->index, l->hold_s);
    return 0;
}

int batch_done(void *ctx, const cohort_desc_t *d, text_chunks_t &&text)
{
    local_t *l = (local_t *)ctx;
    if (l->hold_s > 0 && await_next_request(l, d) != 0) return -1;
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
    /* Its identity, so the pass-2 output cannot be this file (open_unaliased):
     * writing into it would leave a later rank, or a retry, no table. */
    if (fstat(fileno(fp), &l->table_st) != 0) {
        const int err = errno;
        fclose(fp);
        return LOCAL_ERR("cannot stat %s: %s", l->lengths_path.c_str(), strerror(err));
    }
    l->have_table = true;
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
        if (parse_strict(line, 0, LOCAL_MAX_INDEX, &k) != 0) {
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

/* The read input that `st` is (same device and inode, so a hard or symbolic
 * link counts), 1 or 2, or 0. */
int input_alias(const local_t &l, const struct stat &st)
{
    for (int i = 0; i < 2; ++i)
        if (l.in_fd[i] >= 0 && st.st_dev == l.in_st[i].st_dev && st.st_ino == l.in_st[i].st_ino) return i + 1;
    return 0;
}

/* -1, with an error, when `path` exists and is one of the read inputs: a
 * driver output opened on it would truncate or overwrite the input. Checked
 * for every output before any is opened, so a refused run creates none. */
int refuse_input_alias(const local_t &l, const std::string &path)
{
    struct stat st;
    if (stat(path.c_str(), &st) != 0) return 0;
    const int k = input_alias(l, st);
    return k != 0 ? LOCAL_ERR("%s is read input %d; refusing to write to it", path.c_str(), k) : 0;
}

/* Open `path` for writing without truncating it, and refuse (-1) the file
 * it opened if that is one of the read inputs: the check is on the
 * descriptor that is then truncated and written, so a path changed after
 * refuse_input_alias cannot redirect the writes to an input. */
int open_unaliased(const local_t &l, const std::string &path, int flags, const char *note)
{
    const int fd = open(path.c_str(), O_WRONLY | flags, 0666);
    if (fd < 0) {
        LOCAL_ERR("cannot open %s%s: %s", path.c_str(), note, strerror(errno));
        return -1;
    }
    struct stat st;
    if (fstat(fd, &st) != 0) {
        LOCAL_ERR("cannot stat %s: %s", path.c_str(), strerror(errno));
        close(fd);
        return -1;
    }
    const int k = input_alias(l, st);
    if (k != 0) {
        LOCAL_ERR("%s is read input %d; refusing to write to it", path.c_str(), k);
        close(fd);
        return -1;
    }
    if (l.have_table && st.st_dev == l.table_st.st_dev && st.st_ino == l.table_st.st_ino) {
        LOCAL_ERR("%s is the lengths table %s; refusing to write to it", path.c_str(), l.lengths_path.c_str());
        close(fd);
        return -1;
    }
    return fd;
}

/* Open the read inputs, before any output, without waiting for a writer on
 * a FIFO (which is refused, as is anything but a regular file). */
int pin_inputs(local_t *l)
{
    for (int i = 0; i < 2; ++i) {
        if (l->in_name[i].empty()) continue;
        const char *fn = l->in_name[i].c_str();
        const int fd = open(fn, O_RDONLY | O_NONBLOCK);
        if (fd < 0 || fstat(fd, &l->in_st[i]) != 0) {
            const int err = errno;
            if (fd >= 0) close(fd);
            return LOCAL_ERR("cannot open %s: %s", fn, strerror(err));
        }
        if (!S_ISREG(l->in_st[i].st_mode)) {
            close(fd);
            return LOCAL_ERR("%s: BWAMEM3_TESTING_DIST needs regular input files", fn);
        }
        const int fl = fcntl(fd, F_GETFL);
        if (fl < 0 || fcntl(fd, F_SETFL, fl & ~O_NONBLOCK) != 0) {
            const int err = errno;
            close(fd);
            return LOCAL_ERR("cannot set %s to blocking reads: %s", fn, strerror(err));
        }
        l->in_fd[i] = fd;
    }
    return 0;
}

FILE *open_output(void *ctx, const char *out_path)
{
    local_t *l = (local_t *)ctx;
    if (out_path == NULL) {   /* refused already by mem_dist_select */
        LOCAL_ERR("BWAMEM3_TESTING_DIST needs -o <path>");
        return NULL;
    }
    l->out = out_path;
    if (pin_inputs(l) != 0) return NULL;
    /* Every file this process writes, checked before any is opened. */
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
    static const cohort_client_t client = {&g_local, next_batch, batch_done};
    l->engine = new cohort_engine(client);
    if (!l->engine->ok()) {
        LOCAL_ERR("cannot make the SAM text sink: %s", strerror(errno));
        return NULL;
    }
    if (!pass2(*l)) {
        /* All opened and checked, then all truncated. Each must also be a
         * file of its own: two of these names for one file (a hard or
         * symbolic link) would have the rank text, its lengths and the
         * header overwrite each other in a run that succeeds, one that is
         * an existing file of another rank's (or rank 0's header) would
         * truncate what that rank wrote, and one that is an existing <path>
         * would truncate the file pass 1 leaves as it was. */
        std::vector<std::string> others;   /* the other ranks' files */
        for (int q = 0; q < l->n_ranks; ++q) {
            if (q == l->rank) continue;
            others.push_back(l->out + ".r" + std::to_string(q));
            others.push_back(others.back() + ".lengths");
        }
        if (l->rank != 0) others.push_back(l->out + ".header");
        int fd[3] = {-1, -1, -1};
        struct stat fst[3], out_st;
        bool ok = true;
        for (size_t k = 0; k < outs.size() && ok; ++k) {
            ok = (fd[k] = open_unaliased(*l, outs[k], O_CREAT, "")) >= 0;
            if (ok && fstat(fd[k], &fst[k]) != 0) {
                LOCAL_ERR("cannot stat %s: %s", outs[k].c_str(), strerror(errno));
                ok = false;
            }
            for (size_t j = 0; ok && j < k; ++j)
                if (fst[j].st_dev == fst[k].st_dev && fst[j].st_ino == fst[k].st_ino) {
                    LOCAL_ERR("%s is %s; refusing to write both to one file", outs[k].c_str(), outs[j].c_str());
                    ok = false;
                }
            for (size_t j = 0; ok && j < others.size(); ++j) {
                struct stat ost;
                if (stat(others[j].c_str(), &ost) == 0 && ost.st_dev == fst[k].st_dev && ost.st_ino == fst[k].st_ino) {
                    LOCAL_ERR("%s is %s; refusing to write both to one file", outs[k].c_str(), others[j].c_str());
                    ok = false;
                }
            }
        }
        /* <path> is looked up once all are created, so a name that only
         * resolves once they exist (a dangling symbolic link to one) is
         * seen too. */
        const bool have_out = ok && stat(l->out.c_str(), &out_st) == 0;
        for (size_t k = 0; k < outs.size() && have_out && ok; ++k)
            if (out_st.st_dev == fst[k].st_dev && out_st.st_ino == fst[k].st_ino) {
                LOCAL_ERR("%s is %s, which pass 1 does not write; refusing to write to it", outs[k].c_str(),
                          l->out.c_str());
                ok = false;
            }
        for (size_t k = 0; k < outs.size() && ok; ++k)
            if (ftruncate(fd[k], 0) != 0) {
                LOCAL_ERR("cannot truncate %s: %s", outs[k].c_str(), strerror(errno));
                ok = false;
            }
        if (ok) {
            l->text_fp = fdopen(fd[0], "w");
            if (l->text_fp != NULL) fd[0] = -1;
            l->len_fp = fdopen(fd[1], "w");
            if (l->len_fp != NULL) fd[1] = -1;
            if (l->text_fp == NULL || l->len_fp == NULL) {
                LOCAL_ERR("cannot open %s or its .lengths: %s", outs[0].c_str(), strerror(errno));
                ok = false;
            }
            l->header_fd = fd[2];
            fd[2] = -1;
        }
        for (int &f : fd)
            if (f >= 0) close(f);
        if (!ok) return NULL;
    } else {
        if (read_table(l) != 0) return NULL;
        l->out_fd = open_unaliased(*l, l->out, 0, " (pass 2 writes into an existing file)");
        if (l->out_fd < 0) return NULL;
        /* Nor may it be one of pass 1's files, of any rank: writing the
         * output there would overwrite them. */
        struct stat st;
        if (fstat(l->out_fd, &st) != 0) {
            LOCAL_ERR("cannot stat %s: %s", l->out.c_str(), strerror(errno));
            close(l->out_fd);
            l->out_fd = -1;
            return NULL;
        }
        std::vector<std::string> pass1{l->out + ".header"};
        for (int q = 0; q < l->n_ranks; ++q) {
            pass1.push_back(l->out + ".r" + std::to_string(q));
            pass1.push_back(pass1.back() + ".lengths");
        }
        for (const std::string &p : pass1) {
            struct stat pst;
            if (stat(p.c_str(), &pst) == 0 && pst.st_dev == st.st_dev && pst.st_ino == st.st_ino) {
                LOCAL_ERR("%s is %s; refusing to write both to one file", l->out.c_str(), p.c_str());
                close(l->out_fd);
                l->out_fd = -1;
                return NULL;
            }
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
        FILE *fp = fdopen(l->header_fd, "w");
        if (fp != NULL) l->header_fd = -1;
        const int bad = fp == NULL || write_all(fp, h) != 0;
        if ((fp != NULL && fclose(fp) != 0) || bad ||
            fprintf(l->len_fp, "header\t%" PRIu64 "\n", h.size()) < 0)
            return LOCAL_ERR("writing %s.header failed", l->out.c_str());
        return 0;
    }
    if ((uint64_t)l->table_header_len != h.size())
        return LOCAL_ERR("the header is %" PRIu64 " bytes, the lengths table says %" PRId64, h.size(),
                         l->table_header_len);
    /* Written by run, once the whole table has been checked, so a table
     * refused there leaves the output as it was. */
    if (l->rank == 0) l->header = std::move(h);
    return 0;
}

/* Find every batch of the inputs as a single process would read them. */
/* Refuse a batch whose range of an input starts with text that does not
 * start a record (blank lines aside), as the segment reader would refuse it
 * mid-run: here, before any batch is given. 0, or -1 having said why. The
 * start of an input is exempt: text before its first record is skipped there,
 * as the ordinary reader and the engine's input_start segment skip it. */
int check_batch_start(const local_t *l, const char *const fn[2], const cohort_desc_t &d)
{
    for (int i = 0; i < 2 && fn[i] != NULL; ++i) {
        if (d.ubeg[i] == 0) continue;
        unsigned char b[256];
        for (uint64_t at = d.ubeg[i]; at < d.uend[i];) {
            const size_t want = (size_t)std::min<uint64_t>(sizeof(b), d.uend[i] - at);
            const ssize_t got = pread(l->in_fd[i], b, want, (off_t)at);
            if (got <= 0)
                return LOCAL_ERR("%s: cannot read byte %llu: %s", fn[i], (unsigned long long)at,
                                 got < 0 ? strerror(errno) : "the file is shorter than its scan");
            ssize_t k = 0;
            while (k < got && fr_segment_head_byte(b[k]) == 0) ++k;
            if (k < got) {
                if (fr_segment_head_byte(b[k]) > 0) break;
                return LOCAL_ERR("%s: batch %lld would start at byte %llu with a line that is not a record "
                                 "(0x%02x); BWAMEM3_TESTING_DIST cannot split this input there",
                                 fn[i], (long long)d.index, (unsigned long long)(at + (uint64_t)k), b[k]);
            }
            at += (uint64_t)got;
        }
    }
    return 0;
}

int scan_inputs(local_t *l, const mem_dist_run_t *r, std::vector<cohort_desc_t> *all)
{
    const char *fn[2] = {r->fn1, r->fn2};
    fast_reader_t *fr[2] = {NULL, NULL};
    fr_fastq_t *p[2] = {NULL, NULL};
    int rc = 0;
    for (int i = 0; i < 2 && fn[i] != NULL && rc == 0; ++i) {
        /* The segments are read from in_fd, the file scanned here (run); the
         * reader takes a duplicate, whose offset the segments' preads ignore. */
        const int fd = l->in_fd[i] >= 0 ? dup(l->in_fd[i]) : -1;
        if (fd < 0) {
            rc = LOCAL_ERR("cannot keep a descriptor of %s: %s", fn[i], strerror(errno));
            break;
        }
        const char *err = NULL;
        fr[i] = fast_reader_dopen(fd, &err);
        if (fr[i] == NULL) {
            rc = LOCAL_ERR("%s: %s", fn[i], err ? err : "cannot open");
            break;
        }
        /* Refused before any record is read: the format is known at open (a
         * compressed input stays compressed; only gzip and BGZF trade). */
        if (fast_reader_format(fr[i]) != FR_PLAIN) {
            rc = LOCAL_ERR("%s: BWAMEM3_TESTING_DIST needs uncompressed input", fn[i]);
            break;
        }
        p[i] = fr_fastq_init(fr[i]);
        /* The ranks' readers do not look (mem_dist.h, run). */
        const unsigned char *buf = NULL;
        int at_end = 0;
        char msg[MEM_INPUT_REFUSED_MSG];
        const int64_t n = fr_fastq_peek(p[i], &buf, &at_end);
        if (mem_input_refused(fn[i], buf, n, at_end, msg, sizeof msg)) rc = LOCAL_ERR("%s", msg);
    }
    if (rc == 0) {
        cohort_scan_t *s = cohort_scan_new(p[0], p[1], (r->aux->streams[0].opt.flag & MEM_F_SMARTPE) != 0);
        for (;;) {
            cohort_desc_t d;
            const char *err = NULL;
            const int got = cohort_scan_next(s, r->aux->task_size, &d, &err);
            if (got == 1) {
                if (d.index > LOCAL_MAX_INDEX) {
                    rc = LOCAL_ERR("batch %lld: more batches than the lengths table takes (%lld); use larger "
                                   "batches (-K)", (long long)d.index, LOCAL_MAX_INDEX + 1);
                    break;
                }
                if ((rc = check_batch_start(l, fn, d)) != 0) break;
                all->push_back(d);
                continue;
            }
            if (got < 0) rc = LOCAL_ERR("%s", err ? err : "scanning the input failed");
            break;
        }
        cohort_scan_free(s);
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
        if (l->rank == 0) {
            const int werr = out_write_range(l->out_fd, l->header, 0, l->header.size(), 0);
            if (werr != 0) return LOCAL_ERR("writing the header to %s failed: %s", l->out.c_str(), strerror(werr));
            l->header.clear();
        }
    }
    /* The segments come from the descriptors open_output opened, not from a
     * second open of the names. */
    {
        std::lock_guard<std::mutex> lk(l->hold_mu);
        l->pipe_workers = r->pipe_workers;
    }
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
    if (l->header_fd >= 0) close(l->header_fd);
    l->header_fd = -1;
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
    (void)out_path;   /* -o is required by mem_dist_select, once the driver will run */
    local_t &l = g_local;
    l.in_name[0] = fn1 != NULL ? fn1 : "";
    l.in_name[1] = fn2 != NULL ? fn2 : "";
    l.rank = (int)r;
    l.n_ranks = (int)n;
    g_local_ops.n_ranks = l.n_ranks;
    g_local_ops.rank = l.rank;
    *out = &g_local_ops;
    return 0;
}

int mem_dist_local_settings_from_env(void)
{
    local_t &l = g_local;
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
    return 0;
}

#endif /* BWAMEM3_TESTING */
