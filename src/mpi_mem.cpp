/* src/mpi_mem.cpp -- the MPI driver of a split `mem` run (see mpi_mem.h and
 * src/mem_dist.h). Compiled only for bwa-mem3.mpi; the only file that includes
 * <mpi.h>.
 *
 * Roles. Every rank loads the index and runs the unchanged pipeline on the
 * batches it is given (cohort_engine), on a thread of its own. Rank 0 also
 * scans the input into batches (cohort_scan_next, on a scanner thread, reading
 * every input format the reader does: plain, gzip, BGZF, standard input, a
 * `<cmd`), and coordinates (cohort_coord): it hands each batch to the rank that
 * asks next, and turns the lengths of the batches' SAM text into output
 * offsets.
 *
 * Input. Each input is read one of two ways, which rank 0 decides at the start
 * (setup_inputs). Direct: a regular plain, BGZF or indexed gzip file, which every rank
 * opens itself; a batch is handed over as its byte range and the CRC-32 of
 * its decompressed bytes from rank 0's file. Every rank checks that CRC in
 * read_source before returning the segment's final bytes. The rank reads
 * the range itself: with pread for plain text, and for BGZF with a reader of
 * its own opened at the BGZF block that holds the range's start (the entry
 * point rank 0 sends with the batch: the block's file offset and the bytes to
 * skip in it, from a walk of the block headers, src/bgzf_block_walk.h);
 * indexed gzip restarts at the selected deflate checkpoint with its residual
 * bits and used dictionary bytes. Fed: anything else (unindexed gzip,
 * standard input, a `<cmd`, a URL, or
 * BWA_MEM3_MPI_INPUT=fed); rank 0 keeps the text it scans and sends each
 * batch's text with the batch. A BGZF file that goes on with a gzip member
 * that is not a BGZF block, which the reader hands to its gzip decoder for
 * the rest of the stream (the block walk stops at the same member: both ask
 * fr_bgzf_header), is read directly up to that member and fed from the first
 * batch that starts at or past it (mpi_input_spool_t); rank 0 warns once for
 * each such input. A member the reader cannot decode stops the run with the
 * reader's error, as it stops a single process.
 *
 * Threads and MPI. Only the main thread calls MPI (MPI_THREAD_FUNNELED). The
 * pipeline, the scanner and the writer thread post events to the main thread's
 * inbox; the main thread answers the pipeline's requests for batches through a
 * slot the pipeline waits on. The main thread polls (MPI_Iprobe, then a short
 * wait on the inbox) rather than blocking in MPI_Recv, which some MPIs spin in,
 * taking a core from the aligner. Every message that carries data is sent with
 * MPI_Isend and the main loop tests them, so no two ranks can block sending to
 * each other; the data of one message (batch text, a fragment) follows its
 * header as MPI_BYTE pieces of at most 16 MiB, which the receiver takes at once
 * with blocking receives (the sender has posted them all).
 *
 * Output. A regular -o file (or a path that does not exist yet) is written in
 * file mode: rank 0 creates a temporary file next to it, every rank writes the
 * whole aligned blocks of its batches there with pwrite and sends the partial
 * blocks at each end to rank 0 (out_plan, src/offset_writer.h), and rank 0
 * renames the file to its name once every rank has closed it without error.
 * Anything else (standard output, a FIFO, a device, a symbolic link) is written
 * in stream mode: rank 0 asks each batch's owner for its text in order and
 * writes it.
 *
 * Failures. A rank that fails ends the job: err_fatal, err_fatal_quick and every check here exit
 * the process, and a handler registered both with atexit and with
 * err_fatal_quick_cleanup (for the pipeline threads' _exit) calls MPI_Abort
 * (src/mem_dist.h, "Failures"), which the launcher turns into the end of every rank; when the
 * failing thread is not the main one, the rank exits at once without
 * finalizing, which the launcher also treats as a failed rank (see
 * on_exit_before_finalize). Rank 0 removes its temporary output when it fails
 * or is sent SIGTERM, but a launcher may end it with SIGKILL instead (MPICH's
 * Hydra does), so a peer that verified it shares that file removes it too
 * when it fails, before ending the job, up to its own successful close of the
 * file (remove_tmp_output). Cleanup retains a descriptor and checks the file
 * identity before unlinking (mpi_tmp_remove). Both temporary-name forms carry
 * a fresh 256-bit random run nonce, making reuse by cooperating jobs negligibly
 * likely even with equal PIDs across hosts. stat/unlink is not atomic and does
 * not protect against arbitrary external replacement of a known name. The
 * state the threads share is allocated once and never freed, so no static destructor
 * runs under a thread that is still using it.
 */
#include "mpi_mem.h"

#include <mpi.h>

#include <atomic>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cinttypes>
#include <climits>
#include <condition_variable>
#include <csignal>
#include <cstdarg>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <fcntl.h>
#include <libdeflate.h>
#include <map>
#include <memory>
#include <mutex>
#include <pthread.h>
#include <sched.h>
#include <string>
#include <sys/stat.h>
#ifdef __linux__
#include <sys/xattr.h>
#endif
#include <thread>
#include <unistd.h>
#include <vector>

#include "bgzf_block_walk.h"
#include "bwa.h"
#include "cohort_border.h"
#include "cohort_coord.h"
#include "cohort_engine.h"
#include "dist_fingerprint.h"
#include "fast_reader.h"
#include "fast_reader_bseq.h"
#include "fastmap.h"
#include "fr_fastq.h"
#include "gzip_index.h"
#include "io_utils.h"
#include "mem_dist.h"
#include "mpi_mem_util.h"
#include "offset_writer.h"
#include "rescue_env.h"
#include "utils.h"
#include "version.h"

extern char **environ;

namespace {

/* ---- Messages -------------------------------------------------------------
 * Control messages are the structs below as MPI_BYTE (every rank is the same
 * build on the same byte order and word size: the fingerprint checks it).
 *
 *   rank -> 0   T_REQUEST    the next batch, please (empty)
 *   0 -> rank   T_ASSIGN     m_assign_t, then for each input in order:
 *                            indexed gzip dictionary_length bytes of T_DATA,
 *                            then len[i] fed-text bytes (0 for direct input).
 *                            in[i] says how/where to restart; crc[i] checks
 *                            the decompressed batch, never compressed bytes.
 *   0 -> rank   T_NO_MORE    no more batches (empty)
 *   rank -> 0   T_DONE       m_batch_t: batch `index`'s text is `len` bytes
 *   0 -> rank   T_PLACE      m_batch_t: write batch `index` at `offset` (file mode)
 *   rank -> 0   T_FRAGMENT   m_batch_t, then `len` bytes of T_DATA to write at `offset`
 *   rank -> 0   T_WRITTEN    m_batch_t: the body of batch `index` is written
 *   0 -> rank   T_SEND_TEXT  m_batch_t: send batch `index`'s text (stream mode)
 *   rank -> 0   T_TEXT       m_batch_t, then `len` bytes of T_DATA
 *   rank -> 0   T_CLOSED     m_closed_t: the rank closed its output (in finish)
 */
enum tag_t {
    T_REQUEST = 1, T_ASSIGN, T_NO_MORE, T_DONE, T_PLACE, T_FRAGMENT, T_WRITTEN, T_SEND_TEXT, T_TEXT,
    T_CLOSED, T_DATA
};

const uint64_t DATA_PIECE = (uint64_t)16 << 20;

/* How a batch's range of an input is read (mpi_mem_util.h). */
const int IN_FED = MPI_IN_FED, IN_PLAIN = MPI_IN_PLAIN, IN_BGZF = MPI_IN_BGZF, IN_GZIP = MPI_IN_GZIP;
const char *const IN_HOW_NAME[] = {"fed by rank 0", "read directly (plain)", "read directly (BGZF)",
                                   "read directly (indexed gzip)"};
typedef mpi_in_entry_t in_entry_t;

struct m_assign_t {
    cohort_desc_t d;
    uint64_t len[2];
    uint32_t crc[2];      /* direct input: CRC-32 of rank 0's decompressed range */
    in_entry_t in[2];
};
static_assert(sizeof(m_assign_t) <= 4096, "assignment metadata must stay a small control message");
struct m_batch_t {
    int64_t index;
    uint64_t offset;
    uint64_t len;
};
struct m_closed_t {
    int32_t status;       /* 0: this rank's part of the output is complete */
    int32_t pad;
    int64_t batches;      /* batches aligned */
    uint64_t direct;      /* bytes this rank wrote to the output itself */
    uint64_t via_root;    /* bytes it sent to rank 0 to write */
    uint64_t max_fragment; /* largest individual T_FRAGMENT payload sent */
};

/* ---- Events for the main thread -------------------------------------------- */
enum ev_kind { EV_REQUEST, EV_BATCH_DONE, EV_PIPE_END, EV_WRITE_DONE, EV_SCAN_BATCH, EV_SCAN_END };
enum job_kind { J_OWN, J_FRAGMENT, J_STREAM };

/* Every member has an initializer: the inbox moves events whole, so a member
 * the event's kind does not use must still hold a value. */
struct event_t {
    ev_kind kind = EV_REQUEST;
    cohort_desc_t d = {};                     /* EV_BATCH_DONE, EV_SCAN_BATCH */
    std::shared_ptr<text_chunks_t> text;      /* EV_BATCH_DONE */
    int rc = 0;                               /* EV_PIPE_END, EV_SCAN_END; EV_WRITE_DONE: errno */
    job_kind job = J_OWN;                     /* EV_WRITE_DONE */
    int64_t index = -1;
    int owner = 0;
    char *buf[2] = {NULL, NULL};              /* EV_SCAN_BATCH */
    uint64_t len[2] = {0, 0};
    uint32_t crc[2] = {0, 0};                 /* EV_SCAN_BATCH: a direct input's range */
    in_entry_t in[2] = {};
    std::shared_ptr<gzip_checkpoint_t> gzip[2];
    bool has_msg = false;                     /* EV_SCAN_END: an error, its text in msg */
    std::string msg;
};

/* A write for the writer thread: ranges of `text` at file offsets, or (stream)
 * all of `text`, appended to the stream. */
struct write_job_t {
    job_kind kind = J_OWN;
    int64_t index = -1;
    int owner = 0;
    std::shared_ptr<text_chunks_t> text;
    int n_ranges = 0;                         /* the ranges past it hold zeros */
    uint64_t from[3] = {0, 0, 0}, n[3] = {0, 0, 0}, off[3] = {0, 0, 0};
};

/* A batch's text from the scanner, until it is assigned (rank 0), and how each
 * input's range is read. A range read directly has no text (NULL, 0). */
struct scanned_t {
    char *buf[2];
    uint64_t len[2];
    uint32_t crc[2];
    in_entry_t in[2];
    std::shared_ptr<gzip_checkpoint_t> gzip[2];
};

void free_bufs(scanned_t *s)
{
    free(s->buf[0]);
    free(s->buf[1]);
    delete s;
}

/* One input of the scanner (rank 0): its reader, and the bytes read from it
 * and not yet handed out (only counted, not kept, for a direct input). */
struct spool_t {
    fast_reader_t *fr = NULL;
    mpi_input_spool_t in;      /* what is held and where batches are read (mpi_mem_util.h) */
    int walk_fd = -1;          /* direct BGZF: the descriptor in.walk reads with pread */
    int input = 0;
    const char *name = "";
    bool warned = false;       /* the block map's end was reported (tee_read) */
};

struct mpi_t {
    int rank = 0, n_ranks = 1;
    int argc = 0;
    char **argv = NULL;                       /* a copy, for the fingerprint */

    /* Output, as rank 0 decided it (open_output). Nothing is opened until
     * run() has compared the ranks (open_out). OUT_TEMP: a regular -o file,
     * written under tmp_path and renamed at the end; by every rank at its
     * batches' offsets (file_mode), or by rank 0 alone when another rank
     * cannot open tmp_path. OUT_PATH: any other -o target, opened as a single
     * process opens it and written by rank 0 alone. OUT_STDOUT: standard
     * output, written by rank 0 alone. */
    enum { OUT_STDOUT, OUT_TEMP, OUT_PATH } out_kind = OUT_STDOUT;
    bool file_mode = false;
    uint64_t block = (uint64_t)1 << 20;
    int window = 0;
    bool fsync_out = false;
    std::string out_path, tmp_path;
    mode_t publish_mode = 0644;               /* OUT_TEMP: the mode out_path ends with (rank 0) */
    gid_t publish_gid = (gid_t)-1;            /* OUT_TEMP: an existing out_path's group, or -1 (rank 0) */
    bool publish_replaces = false;            /* OUT_TEMP: out_path is an existing regular file (rank 0) */
    int out_fd = -1;
    bool own_out_fd = false;                  /* out_fd was opened here (not standard output) */

    text_chunks_t header;                     /* rank 0: the SAM header, until open_out writes it */
    /* Input, as rank 0 decided it (setup_inputs). in_mode[i]: how input i is
     * read (mpi_in_how_t); IN_PLAIN and IN_BGZF from in_fd[i], this rank's
     * descriptor of the file (for IN_BGZF its own open file description, as
     * read_source moves its offset). Rank 0 opens every input for its scanner
     * (ko, fr), and walks the blocks of a BGZF input (walk, through walk_fd),
     * both of which the scanner takes over. */
    int in_mode[2] = {IN_FED, IN_FED};
    int in_fd[2] = {-1, -1};
    int hash_fd[2] = {-1, -1};                /* rank 0 BGZF: independent offset, hasher only */
    uint64_t in_size[2] = {0, 0}, in_usize[2] = {0, 0};
    gzip_index_t *gzip_index[2] = {NULL, NULL}; /* rank 0 only; immutable until threads end */
    std::string gzip_path[2];
    struct stat gzip_stamp[2] = {};           /* rank 0 source identity at index validation */
    bool fed_only = false;                    /* rank 0: BWA_MEM3_MPI_INPUT=fed */

    /* Rank 0, with a direct input: the hasher thread's queue, which the
     * scanner's events pass through (hasher_main). */
    bool hashing = false;
    std::mutex hmu; // not static
    std::condition_variable hcv; // not static
    std::deque<event_t> hq;
    std::thread hasher;

    uint64_t header_len = 0, header_hash = 0;
    cohort_engine *engine = NULL;
    mem_dist_run_t *run = NULL;
    bool ran_ok = false;

    pthread_t pipe_thread;
    bool pipe_joined = false;
    std::thread writer, scanner;

    /* The main thread's inbox. */
    std::mutex mu; // not static
    std::condition_variable cv; // not static
    std::deque<event_t> inbox;

    /* The answer to the pipeline's request for a batch (next_batch). */
    std::mutex amu; // not static
    std::condition_variable acv; // not static
    int ans_state = 0;                        /* 0 none yet, 1 a batch, 2 no more */
    cohort_desc_t ans_d;
    rs_segment_t ans_seg[2];

    /* The writer thread's queue. */
    std::mutex wmu; // not static
    std::condition_variable wcv; // not static
    std::deque<write_job_t> wq;
    bool wstop = false;

    /* Scanner back-pressure (rank 0): batches found and not yet assigned. */
    std::mutex smu; // not static
    std::condition_variable scv; // not static
    int64_t unassigned = 0;
    int scan_limit = 1;
    uint64_t scan_reads = 0;
    int64_t scan_batches = 0;
    double scan_secs = 0;

    /* Sends in flight, and what each keeps alive. */
    std::vector<MPI_Request> reqs;
    std::vector<std::shared_ptr<void>> keeps;
    std::vector<int> done_idx;                /* test_sends' scratch, kept to reqs' size */

    /* Main thread only. */
    cohort_coord *coord = NULL;
    std::map<int64_t, std::shared_ptr<text_chunks_t>> held;   /* own batches, aligned, not yet written */
    std::map<int64_t, scanned_t *> scanned;                   /* rank 0: found, not yet assigned */
    std::map<int64_t, std::pair<int, int>> pending;           /* rank 0: owner and parts left to write */
    int jobs_out = 0;                                         /* write jobs not yet done */
    bool request_out = false, final_request = false, got_no_more = false;
    int64_t n_given = 0, n_finished = 0;
    /* Rank 0: every rank's first request precedes every repeat request. Once
     * that startup round ends, requests go directly to the coordinator. */
    mpi_startup_requests startup;
    std::vector<int> closed_seen;                             /* rank 0: T_CLOSED received */
    std::vector<m_closed_t> closed;

    /* Statistics. */
    int64_t batches = 0;
    uint64_t direct = 0, via_root = 0, max_fragment = 0;
    uint64_t input_sent = 0;                  /* rank 0: bytes of input text sent to other ranks */
};

/* Never destroyed (see the top of this file); g_ops.ctx is the mpi_t. */
mem_dist_ops_t g_ops;

/* State the atexit and signal handlers read: plain data, no locks. */
std::atomic<int> g_initialized{0}, g_finalized{0}, g_dumped{0};
/* g_aborting: MPI_Abort has been called (an exit() inside it must not call it
 * again). */
std::atomic<int> g_aborting{0};
/* g_reported: this rank's failure is one every rank agreed on and rank 0
 * reported (a refusal, or rank 0 could not open the output), so the rank
 * prints nothing of its own and the job ends without MPI_Abort. */
std::atomic<int> g_reported{0};
pthread_t g_main_thread;
int g_rank = 0;
/* The process umask, read in mpi_mem_begin before MPI starts any thread
 * (reading it means setting it, which another thread creating a file would
 * see). */
mode_t g_umask = 022;
int g_cap_fd = -1;                /* ranks other than 0: the file stderr goes to */
int g_err_fd = -1;                /* ... and the real stderr */
char g_prefix[32];
size_t g_prefix_len = 0;
/* Rank 0 is between creating its temporary output and arming its cleanup
 * (mpi_tmp_arm): a termination signal then, on any thread, is held in
 * g_term_pending and raised once cleanup is armed, so the handler can remove
 * the file. */
std::atomic<int> g_tmp_creating{0}, g_term_pending{0};

#define MPI_COMM MPI_COMM_WORLD

/* The driver's messages: "ERROR: ..." when the run was started wrongly and
 * refused, as main_mem refuses what cannot be split; a single process's own
 * text where the driver reports what a single process would (an output it
 * cannot open, a reader's warning or error, a failed `<cmd` input); and
 * "[E::mpi] ..." for every other failure, through fatal(). */
struct scan_in_t;
void close_scan_inputs(scan_in_t *in);
/* Rank 0's inputs while setup_inputs opens them: fatal() releases them, so a
 * `<cmd` producer it started does not outlive a refusal made there. Set and
 * read on the main thread only, before the scanner starts. */
scan_in_t *g_setup_in = NULL;

[[noreturn]] void fatal(const char *fmt, ...)
{
    /* One write, as put_line's: on rank 0 another rank's printed lines share
     * this stderr. A message longer than the buffer is cut. */
    char msg[4096];
    va_list ap;
    va_start(ap, fmt);
    const int got = vsnprintf(msg, sizeof(msg), fmt, ap);
    va_end(ap);
    const size_t n = got < 0 ? 0 : (size_t)got < sizeof(msg) ? (size_t)got : sizeof(msg) - 1;
    static const char prefix[] = "[E::mpi] ";
    char line[sizeof(msg) + sizeof(prefix)];
    mpi_put_line(STDERR_FILENO, prefix, sizeof(prefix) - 1, msg, n, line, sizeof(line));
    if (g_setup_in != NULL) {
        scan_in_t *in = g_setup_in;
        g_setup_in = NULL;
        close_scan_inputs(in);
    }
    exit(EXIT_FAILURE);
}

/* ---- stderr of ranks other than 0 -------------------------------------------
 * Rank 0's stderr is the run's: banner, progress, warnings and errors, as a
 * single process prints them. Every other rank's goes to a private unlinked
 * file, and only the lines that are errors are printed, prefixed with the rank:
 * when the rank ends (mpi_mem_end), when it exits early (the atexit handler),
 * or on a fatal signal. Everything here is async-signal-safe (pread, write). */

char g_dump_buf[1 << 16];
/* A printed line: the prefix, a line of up to the whole of g_dump_buf, and its
 * newline. Only dump_captured prints, once (g_dumped), so one buffer serves. */
char g_line_buf[sizeof(g_prefix) + sizeof(g_dump_buf) + 1];

/* One line in one write (mpi_put_line): rank 0 prints to the same stderr at
 * the same time, and a prefix written on its own took rank 0's next line. */
void put_line(const char *s, size_t n)
{
    mpi_put_line(g_err_fd, g_prefix, g_prefix_len, s, n, g_line_buf, sizeof(g_line_buf));
}

/* Print the captured error lines (mpi_error_line), each with the lines that
 * continue it when `failing`; when `failing` and there are none, print the
 * last lines instead, so an unexpected end always says something. */
void dump_captured(bool failing)
{
    if (g_cap_fd < 0 || g_err_fd < 0 || g_dumped.exchange(1) != 0) return;
    char *buf = g_dump_buf;
    const size_t cap = sizeof(g_dump_buf);
    off_t off = 0;
    size_t have = 0;
    int matched = 0;
    int more = 0;            /* continuation lines still to print */
    bool skipping = false;   /* in the rest of a line longer than the buffer */
    auto judge = [&](const char *s, size_t n) {
        if (mpi_error_line(s, n, failing)) {
            put_line(s, n);
            ++matched;
            more = failing ? MPI_ERROR_CONTINUATION : 0;
        } else if (more > 0 && mpi_error_continuation(s, n)) {
            put_line(s, n);
            --more;
        } else {
            more = 0;
        }
    };
    for (;;) {
        const ssize_t got = pread(g_cap_fd, buf + have, cap - have, off);
        if (got < 0 && errno == EINTR) continue;
        if (got <= 0) break;
        off += got;
        have += (size_t)got;
        size_t start = 0;
        for (size_t i = 0; i < have; ++i) {
            if (buf[i] != '\n') continue;
            if (skipping) skipping = false;
            else judge(buf + start, i - start);
            start = i + 1;
        }
        if (start == 0 && have == cap) {   /* a line longer than the buffer: judge it by its start */
            if (!skipping) judge(buf, have);
            skipping = true;
            have = 0;
        } else {
            memmove(buf, buf + start, have - start);
            have -= start;
        }
    }
    if (have > 0 && !skipping) judge(buf, have);
    if (!failing || matched > 0) return;
    const off_t end = off, from = end > 2048 ? end - 2048 : 0;
    ssize_t got;
    do {
        got = pread(g_cap_fd, buf, (size_t)(end - from), from);
    } while (got < 0 && errno == EINTR);
    if (got <= 0) return;
    size_t start = 0;
    if (from > 0) {   /* start at a line, when the window holds a line break */
        while (start < (size_t)got && buf[start] != '\n') ++start;
        start = start < (size_t)got ? start + 1 : 0;
    }
    for (size_t i = start; i < (size_t)got; ++i) {
        if (buf[i] != '\n') continue;
        put_line(buf + start, i - start);
        start = i + 1;
    }
    if (start < (size_t)got) put_line(buf + start, (size_t)got - start);
}

void abort_job(int rc);

void capture_stderr(int rank)
{
    /* $TMPDIR, then /tmp. With neither, this rank's banner and progress
     * would reach the launcher unprefixed: stop the run before any of it is
     * printed, with this rank's error. */
    const char *env = getenv("TMPDIR");
    std::vector<std::string> dirs;
    if (env != NULL && *env != '\0') dirs.emplace_back(env);
    if (dirs.empty() || dirs[0] != "/tmp") dirs.emplace_back("/tmp");
    int fd = -1, err = 0;
    for (const std::string &dir : dirs) {
        const std::string path = dir + "/bwa-mem3-mpi-stderr.XXXXXX";
        std::vector<char> tmpl(path.begin(), path.end());
        tmpl.push_back('\0');
        fd = mkstemp(tmpl.data());
        if (fd >= 0) {
            unlink(tmpl.data());
            break;
        }
        err = errno;
    }
    if (fd < 0) {
        fprintf(stderr, "[rank %d] [E::mpi] cannot make a file for this rank's standard error in %s: %s\n", rank,
                env != NULL && *env != '\0' ? "$TMPDIR or /tmp" : "/tmp", strerror(err));
        abort_job(1);
        exit(EXIT_FAILURE);
    }
    /* A rank that cannot capture its stderr would print its banner and
     * progress unprefixed into the run's: end the job, as for mkstemp. */
    int saved = -1;
    err = mpi_redirect_stderr(fd, &saved);
    if (err != 0) {
        close(fd);
        fprintf(stderr, "[rank %d] [E::mpi] cannot redirect this rank's standard error to a file: %s\n", rank,
                strerror(err));
        abort_job(1);
        exit(EXIT_FAILURE);
    }
    g_cap_fd = fd;
    g_err_fd = saved;
    snprintf(g_prefix, sizeof(g_prefix), "[rank %d] ", rank);
    g_prefix_len = strlen(g_prefix);
}

/* A failure: remove the temporary output, if this rank is armed to (rank 0
 * from creating it until the rename; a peer from verifying that it shares it
 * until its own close succeeded; a peer in the fallback where rank 0 writes
 * everything never is), with a descriptor identity check (mpi_tmp_remove).
 * Run nonces avoid cooperating jobs reusing the name; stat/unlink is not an
 * atomic check-and-delete. Rank 0 and a peer may both get here: the second
 * finds the file gone. 0 or MPI_TMP_REMOVED, else an errno (the name stays in
 * mpi_tmp_path, to report). Safe in a signal or exit handler, which ignore
 * the result. */
int remove_tmp_output(void)
{
    return mpi_tmp_remove();
}

/* remove_tmp_output on a normal path (not a handler), saying so when the file
 * could not be removed. */
void cleanup_tmp_output(void)
{
    const int err = remove_tmp_output();
    if (err > 0)
        fprintf(stderr, "[E::mpi] could not remove the temporary output %s: %s; remove it by hand\n", mpi_tmp_path(),
                strerror(err));
}

/* End the job, from the main thread, once. The launcher forwards each rank's
 * output after the fact, and MPI_Abort can end the job before it has
 * forwarded the lines printed just before (seen with Open MPI under load: a
 * refusal ended with rank 0's ERROR line missing). So give it a moment, and
 * give rank 0, whose stderr is the run's, a head start over the others.
 * (Nothing to flush: stderr is unbuffered, and output goes through file
 * descriptors; flushing would take a stdio lock another thread may hold, which
 * src/mem_dist.h rules out here.) */
void abort_job(int rc)
{
    if (g_aborting.exchange(1) != 0) return;
    const struct timespec ts = g_rank == 0 ? timespec{0, 300 * 1000 * 1000} : timespec{2, 0};
    nanosleep(&ts, NULL);
    MPI_Abort(MPI_COMM, rc);
}

/* An exit before MPI_Finalize: a failure on this rank. End the job: on the main
 * thread with MPI_Abort (after abort_job's short, bounded delay); on another
 * thread, which MPI_THREAD_FUNNELED does not let call MPI, by returning true,
 * for the caller to exit at once without finalizing, which the launcher treats
 * as a failed rank and ends the job. The rank's error lines are already written. Nothing here waits for the
 * main thread: it may be blocked in a receive. */
bool end_failed_rank(void)
{
    if (g_initialized.load() == 0 || g_finalized.load() != 0 || g_aborting.load() != 0) return false;
    remove_tmp_output();
    if (g_rank != 0) dump_captured(true);
    if (!pthread_equal(pthread_self(), g_main_thread)) return true;
    abort_job(1);
    return false;
}

/* The atexit handler. */
void on_exit_before_finalize(void)
{
    if (end_failed_rank()) _exit(1);
}

/* The err_fatal_quick_cleanup function: err_fatal_quick, which the pipeline's
 * threads fail through, runs no atexit handler, and calls _exit itself once
 * this returns. */
void on_quick_exit(void)
{
    (void)end_failed_rank();
}

void on_fatal_signal(int sig)
{
    remove_tmp_output();
    if (g_rank != 0) dump_captured(true);
    signal(sig, SIG_DFL);
    raise(sig);
}

#ifdef BWAMEM3_TESTING
/* Tests only: BWAMEM3_TESTING_MPI_KEEP_TMP_ON_TERM=1 makes rank 0's SIGTERM
 * handler leave the temporary output, as a launcher's SIGKILL would (read
 * once when the handlers are installed: getenv is not safe in a handler). */
int g_test_keep_tmp_on_term = 0;
#endif

/* SIGTERM and the like: how the launcher ends a rank when another one failed.
 * Not this rank's error, so nothing is printed; the temporary file is
 * removed (by rank 0, or by a peer that shares it). */
void on_term_signal(int sig)
{
    if (g_tmp_creating.load() != 0) {   /* open_out raises it once cleanup is armed */
        g_term_pending.store(sig);
        return;
    }
#ifdef BWAMEM3_TESTING
    if (!(g_rank == 0 && g_test_keep_tmp_on_term))
#endif
        remove_tmp_output();
    signal(sig, SIG_DFL);
    raise(sig);
}

void install_signal_handlers(void)
{
#ifdef BWAMEM3_TESTING
    const char *keep = getenv("BWAMEM3_TESTING_MPI_KEEP_TMP_ON_TERM");
    g_test_keep_tmp_on_term = keep != NULL && strcmp(keep, "1") == 0;
#endif
    struct sigaction sa;
    memset(&sa, 0, sizeof(sa));
    sigemptyset(&sa.sa_mask);
    sa.sa_handler = on_fatal_signal;
    for (int sig : {SIGABRT, SIGSEGV, SIGBUS, SIGFPE, SIGILL}) sigaction(sig, &sa, NULL);
    sa.sa_handler = on_term_signal;
    for (int sig : {SIGTERM, SIGINT, SIGHUP}) sigaction(sig, &sa, NULL);
}

/* ---- Inbox, slot and writer ------------------------------------------------- */

void post(mpi_t *m, event_t &&e)
{
    {
        std::lock_guard<std::mutex> lk(m->mu);
        m->inbox.push_back(std::move(e));
    }
    m->cv.notify_one();
}

/* cohort_client_t.next_batch, on the pipeline's read thread: ask the main
 * thread and wait for its answer. */
int cb_next_batch(void *ctx, cohort_desc_t *d, rs_segment_t seg[2])
{
    mpi_t *m = (mpi_t *)ctx;
    event_t e;
    e.kind = EV_REQUEST;
    post(m, std::move(e));
    std::unique_lock<std::mutex> lk(m->amu);
    m->acv.wait(lk, [m] { return m->ans_state != 0; });
    const int st = m->ans_state;
    m->ans_state = 0;
    if (st == 2) return 0;
    *d = m->ans_d;
    seg[0] = m->ans_seg[0];
    seg[1] = m->ans_seg[1];
    return 1;
}

/* cohort_client_t.batch_done, on the write step: hand the text over. */
int cb_batch_done(void *ctx, const cohort_desc_t *d, text_chunks_t &&text)
{
    mpi_t *m = (mpi_t *)ctx;
    event_t e;
    e.kind = EV_BATCH_DONE;
    e.d = *d;
    e.text = std::make_shared<text_chunks_t>(std::move(text));
    post(m, std::move(e));
    return 0;
}

const cohort_client_t g_client = {NULL, cb_next_batch, cb_batch_done};

int write_fd_all(int fd, const char *p, size_t n)
{
    while (n > 0) {
        const ssize_t w = write(fd, p, io_request_size(n, IO_MAX_ONCE));
        if (w < 0 && errno == EINTR) continue;
        if (w < 0) return errno;
        if (w == 0) return EIO;
        p += w;
        n -= (size_t)w;
    }
    return 0;
}

int write_text(int fd, const text_chunks_t &t)
{
    int err = 0;
    t.for_each_piece(0, t.size(), [fd, &err](const char *p, size_t n) {
        err = write_fd_all(fd, p, n);
        return err;
    });
    return err;
}

void writer_main(mpi_t *m)
{
    for (;;) {
        write_job_t j;
        {
            std::unique_lock<std::mutex> lk(m->wmu);
            m->wcv.wait(lk, [m] { return m->wstop || !m->wq.empty(); });
            if (m->wq.empty()) return;
            j = std::move(m->wq.front());
            m->wq.pop_front();
        }
        int err = 0;
        if (j.kind == J_STREAM) {
            err = write_text(m->out_fd, *j.text);
        } else {
            for (int k = 0; k < j.n_ranges && err == 0; ++k)
                err = out_write_range(m->out_fd, *j.text, j.from[k], j.n[k], j.off[k]);
        }
        event_t e;
        e.kind = EV_WRITE_DONE;
        e.job = j.kind;
        e.index = j.index;
        e.owner = j.owner;
        e.rc = err;
        j.text.reset();
        post(m, std::move(e));
    }
}

void enqueue_write(mpi_t *m, write_job_t &&j)
{
    ++m->jobs_out;
    {
        std::lock_guard<std::mutex> lk(m->wmu);
        m->wq.push_back(std::move(j));
    }
    m->wcv.notify_one();
}

/* ---- Sending ------------------------------------------------------------------ */

void isend(mpi_t *m, const void *p, uint64_t n, int dest, int tag, const std::shared_ptr<void> &keep)
{
    MPI_Request r;
    MPI_Isend(const_cast<void *>(p), (int)n, MPI_BYTE, dest, tag, MPI_COMM, &r);
    m->reqs.push_back(r);
    m->keeps.push_back(keep);
}

template <class T> void isend_ctrl(mpi_t *m, const T &msg, int dest, int tag)
{
    std::shared_ptr<T> p = std::make_shared<T>(msg);
    isend(m, p.get(), sizeof(T), dest, tag, p);
}

void isend_empty(mpi_t *m, int dest, int tag)
{
    isend(m, NULL, 0, dest, tag, std::shared_ptr<void>());
}

void isend_data(mpi_t *m, const char *p, uint64_t n, int dest, const std::shared_ptr<void> &keep)
{
    while (n > 0) {
        const uint64_t k = n < DATA_PIECE ? n : DATA_PIECE;
        isend(m, p, k, dest, T_DATA, keep);
        p += k;
        n -= k;
    }
}

void isend_text(mpi_t *m, const std::shared_ptr<text_chunks_t> &t, uint64_t from, uint64_t n, int dest)
{
    t->for_each_piece(from, n, [m, &t, dest](const char *p, size_t k) {
        isend_data(m, p, k, dest, t);
        return 0;
    });
}

/* Forget the sends that completed. */
bool test_sends(mpi_t *m)
{
    if (m->reqs.empty()) return false;
    int outcount = 0;
    if (m->done_idx.size() < m->reqs.size()) m->done_idx.resize(m->reqs.size());
    MPI_Testsome((int)m->reqs.size(), m->reqs.data(), &outcount, m->done_idx.data(), MPI_STATUSES_IGNORE);
    if (outcount == MPI_UNDEFINED || outcount == 0) return false;
    size_t w = 0;
    for (size_t i = 0; i < m->reqs.size(); ++i) {
        if (m->reqs[i] == MPI_REQUEST_NULL) continue;
        m->reqs[w] = m->reqs[i];
        m->keeps[w] = std::move(m->keeps[i]);
        ++w;
    }
    m->reqs.resize(w);
    m->keeps.resize(w);
    return true;
}

/* The `len` bytes of T_DATA from `src` that follow a header, into `dst`. */
void recv_data(int src, char *dst, uint64_t len)
{
    uint64_t got = 0;
    while (got < len) {
        MPI_Status st;
        MPI_Probe(src, T_DATA, MPI_COMM, &st);
        int c = 0;
        MPI_Get_count(&st, MPI_BYTE, &c);
        if (c <= 0 || (uint64_t)c > len - got)
            fatal("rank %d sent %d bytes where %" PRIu64 " were left of a message", src, c, len - got);
        MPI_Recv(dst + got, c, MPI_BYTE, src, T_DATA, MPI_COMM, MPI_STATUS_IGNORE);
        got += (uint64_t)c;
    }
}

/* A text of `len` bytes received from `src`, as one buffer. */
std::shared_ptr<text_chunks_t> recv_text(int src, uint64_t len)
{
    std::shared_ptr<text_chunks_t> t = std::make_shared<text_chunks_t>();
    if (len == 0) return t;
    if (len > SIZE_MAX) fatal("a text of %" PRIu64 " bytes does not fit in memory", len);
    char *b = (char *)malloc((size_t)len);
    if (b == NULL) fatal("out of memory receiving %" PRIu64 " bytes from rank %d", len, src);
    recv_data(src, b, len);
    if (!t->append_owned(b, (size_t)len)) fatal("out of memory receiving %" PRIu64 " bytes", len);
    return t;
}

template <class T> T recv_ctrl(int src, int tag)
{
    T v;
    MPI_Recv(&v, sizeof(T), MPI_BYTE, src, tag, MPI_COMM, MPI_STATUS_IGNORE);
    return v;
}

void recv_empty(int src, int tag)
{
    MPI_Recv(NULL, 0, MPI_BYTE, src, tag, MPI_COMM, MPI_STATUS_IGNORE);
}

/* ---- The main thread's work ------------------------------------------------------- */

/* What this process writes the output to, for messages. */
const char *out_name(const mpi_t *m)
{
    switch (m->out_kind) {
    case mpi_t::OUT_TEMP: return m->tmp_path.c_str();
    case mpi_t::OUT_PATH: return m->out_path.c_str();
    default: return "standard output";
    }
}

void coord_check(mpi_t *m, int rc)
{
    if (rc != 0) fatal("coordinator: %s", m->coord->error().c_str());
}

/* Every rank checks a received entry (mpi_in_entry_error) before it takes
 * the entry's dictionary off the wire or opens a source for it. */
void check_input_entry(const mpi_t *m, const cohort_desc_t &d, const in_entry_t &entry, int input)
{
    const char *why = mpi_in_entry_error(entry, d.ubeg[input], d.uend[input], m->in_size[input], m->in_usize[input]);
    if (why != NULL) fatal("batch %" PRId64 " input %d came with %s", d.index, input + 1, why);
}

/* Answer this process's pipeline: batch `d`, with its text (taken) for a range
 * that is fed and where to read it in the file for one read directly (`in`),
 * checked against crc[i], or no more. */
void answer(mpi_t *m, const cohort_desc_t *d, char *buf[2], const uint64_t len[2], const uint32_t crc[2],
            const in_entry_t in[2], const std::shared_ptr<gzip_checkpoint_t> gzip[2])
{
    m->request_out = false;
    if (d == NULL) {
        m->got_no_more = true;
        if (m->final_request) {   /* the request the engine does not make (see finish_requests) */
            m->final_request = false;
            return;
        }
    } else if (m->final_request) {
        fatal("rank 0 assigned batch %" PRId64 " to rank %d after its last batch", d->index, m->rank);
    }
    const bool paired = m->run->fn2 != NULL;
    {
        std::lock_guard<std::mutex> lk(m->amu);
        if (d == NULL) {
            m->ans_state = 2;
        } else {
            m->ans_state = 1;
            m->ans_d = *d;
            memset(m->ans_seg, 0, sizeof(m->ans_seg));
            for (int i = 0; i < (paired ? 2 : 1); ++i) {
                if (in[i].how == IN_GZIP) {
                    /* Rank 0 copied this checkpoint from its index; a peer
                     * built it from an entry it checked before receiving the
                     * dictionary (on_message), and gzip_range_open checks it
                     * again before any read. */
                    if (gzip == NULL || !gzip[i]) fatal("batch %" PRId64 " input %d has no gzip checkpoint", d->index, i + 1);
                    auto *owner = new std::shared_ptr<gzip_checkpoint_t>(gzip[i]);
                    m->ans_seg[i].kind = RS_SEG_FILE_GZIP;
                    m->ans_seg[i].fd = m->in_fd[i];
                    m->ans_seg[i].offset = d->ubeg[i];
                    m->ans_seg[i].len = (size_t)(d->uend[i] - d->ubeg[i]);
                    m->ans_seg[i].gzip_checkpoint = owner->get();
                    m->ans_seg[i].gzip_compressed_size = m->in_size[i];
                    m->ans_seg[i].gzip_uncompressed_size = m->in_usize[i];
                    m->ans_seg[i].free_buf = [](void *p) { delete static_cast<std::shared_ptr<gzip_checkpoint_t> *>(p); };
                    m->ans_seg[i].buf_ctx = owner;
                    m->ans_seg[i].check_crc = 1;
                    m->ans_seg[i].crc = crc[i];
                    continue;
                }
                if (in[i].how == IN_PLAIN) {
                    m->ans_seg[i].kind = RS_SEG_FILE_PLAIN;
                    m->ans_seg[i].fd = m->in_fd[i];
                    m->ans_seg[i].offset = d->ubeg[i];
                    m->ans_seg[i].len = (size_t)(d->uend[i] - d->ubeg[i]);
                    m->ans_seg[i].check_crc = 1;
                    m->ans_seg[i].crc = crc[i];
                    continue;
                }
                if (in[i].how == IN_BGZF) {
                    m->ans_seg[i].kind = RS_SEG_FILE_BGZF;
                    m->ans_seg[i].fd = m->in_fd[i];
                    m->ans_seg[i].offset = in[i].coff;
                    m->ans_seg[i].skip = in[i].skip;
                    m->ans_seg[i].len = (size_t)(d->uend[i] - d->ubeg[i]);
                    m->ans_seg[i].check_crc = 1;
                    m->ans_seg[i].crc = crc[i];
                    continue;
                }
                m->ans_seg[i].kind = RS_SEG_MEM;
                m->ans_seg[i].buf = (const unsigned char *)buf[i];
                m->ans_seg[i].len = (size_t)len[i];
                m->ans_seg[i].free_buf = free;
                m->ans_seg[i].buf_ctx = buf[i];
                buf[i] = NULL;
            }
            ++m->n_given;
        }
    }
    m->acv.notify_one();
}

void forward_request(void *ctx, int rank)
{
    mpi_t *m = (mpi_t *)ctx;
    coord_check(m, m->coord->on_request(rank));
}

void request_rank(mpi_t *m, int rank)
{
    const char *error = m->startup.request(rank, forward_request, m);
    if (error != NULL) fatal("rank %d %s", rank, error);
}

/* This process's pipeline asked for a batch (or, after its last batch, the
 * final request the coordinator needs to tell it there are no more). */
void request(mpi_t *m)
{
    if (m->request_out) fatal("a second request for a batch while one is pending");
    m->request_out = true;
    if (m->rank != 0) {
        isend_empty(m, 0, T_REQUEST);
        return;
    }
    request_rank(m, 0);
}

/* Write own batch `index` (`len` bytes) at `offset` (file mode): the body
 * here, and the head and tail through rank 0 (rank 0 writes all three). */
void place_own(mpi_t *m, int64_t index, uint64_t offset, uint64_t len)
{
    auto it = m->held.find(index);
    if (it == m->held.end()) fatal("asked to place batch %" PRId64 ", which this rank does not hold", index);
    std::shared_ptr<text_chunks_t> t = it->second;
    m->held.erase(it);
    if (t->size() != len)
        fatal("batch %" PRId64 " is %" PRIu64 " bytes, but was placed as %" PRIu64, index, t->size(), len);
    const out_plan_t p = out_plan(offset, len, m->block);
    write_job_t j;
    j.kind = J_OWN;
    j.index = index;
    j.owner = m->rank;
    j.text = t;
    auto add = [&j](uint64_t from, uint64_t n, uint64_t off) {
        if (n == 0) return;
        j.from[j.n_ranges] = from;
        j.n[j.n_ranges] = n;
        j.off[j.n_ranges] = off;
        ++j.n_ranges;
    };
    const uint64_t tail_from = p.head_len + p.body_len, tail_off = p.body_off + p.body_len;
    if (m->rank == 0) {
        add(0, p.head_len, offset);
        add(p.head_len, p.body_len, p.body_off);
        add(tail_from, p.tail_len, tail_off);
        m->direct += len;
    } else {
        if (p.head_len > 0) {
            if (p.head_len > m->max_fragment) m->max_fragment = p.head_len;
            isend_ctrl(m, m_batch_t{index, offset, p.head_len}, 0, T_FRAGMENT);
            isend_text(m, t, 0, p.head_len, 0);
        }
        if (p.tail_len > 0) {
            if (p.tail_len > m->max_fragment) m->max_fragment = p.tail_len;
            isend_ctrl(m, m_batch_t{index, tail_off, p.tail_len}, 0, T_FRAGMENT);
            isend_text(m, t, tail_from, p.tail_len, 0);
        }
        add(p.head_len, p.body_len, p.body_off);
        m->direct += p.body_len;
        m->via_root += p.head_len + p.tail_len;
    }
    enqueue_write(m, std::move(j));
}

/* Stream mode: own batch `index` goes to the stream (rank 0) or to rank 0. */
void send_own_text(mpi_t *m, int64_t index, uint64_t len)
{
    auto it = m->held.find(index);
    if (it == m->held.end()) fatal("asked for batch %" PRId64 ", which this rank does not hold", index);
    std::shared_ptr<text_chunks_t> t = it->second;
    m->held.erase(it);
    if (t->size() != len)
        fatal("batch %" PRId64 " is %" PRIu64 " bytes, but was asked for as %" PRIu64, index, t->size(), len);
    if (m->rank == 0) {
        write_job_t j;
        j.kind = J_STREAM;
        j.index = index;
        j.owner = 0;
        j.text = t;
        enqueue_write(m, std::move(j));
        m->direct += len;
        return;
    }
    isend_ctrl(m, m_batch_t{index, 0, len}, 0, T_TEXT);
    isend_text(m, t, 0, len, 0);
    m->via_root += len;
    ++m->n_finished;
}

/* Rank 0: one part of batch `index` (written by another rank) is in the file. */
void part_written(mpi_t *m, int64_t index)
{
    auto it = m->pending.find(index);
    if (it == m->pending.end()) fatal("a write of batch %" PRId64 ", which no rank was placing", index);
    if (--it->second.second > 0) return;
    const int owner = it->second.first;
    m->pending.erase(it);
    coord_check(m, m->coord->on_written(owner, index));
}

void drain_actions(mpi_t *m)
{
    coord_action_t a;
    while (m->coord->pop_action(&a)) {
        if (a.kind == CA_ASSIGN || a.kind == CA_NO_MORE) m->startup.answered(a.rank, a.kind == CA_NO_MORE);
        switch (a.kind) {
        case CA_ASSIGN: {
            auto it = m->scanned.find(a.index);
            if (it == m->scanned.end()) fatal("coordinator assigned batch %" PRId64 ", which has no text", a.index);
            scanned_t *s = it->second;
            m->scanned.erase(it);
            {
                std::lock_guard<std::mutex> lk(m->smu);
                --m->unassigned;
            }
            m->scv.notify_one();
            if (a.rank == 0) {
                answer(m, &a.d, s->buf, s->len, s->crc, s->in, s->gzip);
                free_bufs(s);
            } else {
                std::shared_ptr<void> keep(s, [](void *p) { free_bufs((scanned_t *)p); });
                m->input_sent += s->len[0] + s->len[1];
                isend_ctrl(m, m_assign_t{a.d, {s->len[0], s->len[1]}, {s->crc[0], s->crc[1]}, {s->in[0], s->in[1]}}, a.rank, T_ASSIGN);
                for (int i = 0; i < 2; ++i) {
                    if (s->in[i].how == IN_GZIP) {
                        if (!s->gzip[i]) fatal("batch %" PRId64 " has no gzip dictionary for input %d", a.index, i + 1);
                        isend_data(m, reinterpret_cast<const char *>(s->gzip[i]->dictionary),
                                   s->in[i].dictionary_length, a.rank, keep);
                    }
                    isend_data(m, s->buf[i], s->len[i], a.rank, keep);
                }
            }
            break;
        }
        case CA_NO_MORE:
            if (a.rank == 0) answer(m, NULL, NULL, NULL, NULL, NULL, NULL);
            else isend_empty(m, a.rank, T_NO_MORE);
            break;
        case CA_PLACE:
            if (a.rank == 0) {
                place_own(m, a.index, a.offset, a.len);
            } else {
                const out_plan_t p = out_plan(a.offset, a.len, m->block);
                m->pending[a.index] = std::make_pair(a.rank, 1 + (p.head_len > 0) + (p.tail_len > 0));
                isend_ctrl(m, m_batch_t{a.index, a.offset, a.len}, a.rank, T_PLACE);
            }
            break;
        case CA_SEND_TEXT:
            if (a.rank == 0) send_own_text(m, a.index, a.len);
            else isend_ctrl(m, m_batch_t{a.index, a.offset, a.len}, a.rank, T_SEND_TEXT);
            break;
        case CA_WARN:
            fprintf(stderr, "[W::" BSEQ_READ_FAST_TAG "] %s\n", a.message.c_str());
            break;
        case CA_FAIL:
            /* As a single process ends on the same record (err_fatal). */
            fprintf(stderr, "[" BSEQ_READ_FAST_TAG "] %s\n", a.message.c_str());
            exit(EXIT_FAILURE);
        case CA_FINISH:
            break;
        }
    }
}

void on_event(mpi_t *m, event_t &e)
{
    switch (e.kind) {
    case EV_REQUEST:
        request(m);
        break;
    case EV_BATCH_DONE: {
        const int64_t idx = e.d.index;
        const uint64_t len = e.text->size();
        if (!m->held.emplace(idx, e.text).second) fatal("batch %" PRId64 " was aligned twice", idx);
        ++m->batches;
        if (m->rank == 0) coord_check(m, m->coord->on_done(0, idx, len));
        else isend_ctrl(m, m_batch_t{idx, 0, len}, 0, T_DONE);
        break;
    }
    case EV_PIPE_END:
        pthread_join(m->pipe_thread, NULL);
        m->pipe_joined = true;
        if (e.rc != 0) fatal("%s", m->engine->error().c_str());
        /* The engine stops asking after a batch marked last; the coordinator
         * tells every rank there are no more, so ask once more. */
        if (!m->got_no_more) {
            m->final_request = true;
            request(m);
        }
        break;
    case EV_WRITE_DONE:
        --m->jobs_out;
        if (e.rc != 0)
            fatal("writing batch %" PRId64 " to %s failed: %s", e.index,
                  out_name(m),
                  strerror(e.rc));
        if (e.job == J_FRAGMENT) {
            part_written(m, e.index);
        } else if (e.job == J_STREAM) {
            if (e.owner == 0) ++m->n_finished;
            coord_check(m, m->coord->on_written(e.owner, e.index));
        } else if (m->rank == 0) {
            ++m->n_finished;
            coord_check(m, m->coord->on_written(0, e.index));
        } else {
            ++m->n_finished;
            isend_ctrl(m, m_batch_t{e.index, 0, 0}, 0, T_WRITTEN);
        }
        break;
    case EV_SCAN_BATCH: {
        scanned_t *s = new scanned_t{{e.buf[0], e.buf[1]}, {e.len[0], e.len[1]}, {e.crc[0], e.crc[1]},
                                     {e.in[0], e.in[1]}, {e.gzip[0], e.gzip[1]}};
        m->scanned[e.d.index] = s;
        m->scan_reads += (uint64_t)e.d.n_reads;
        ++m->scan_batches;
        coord_check(m, m->coord->on_batch_found(e.d, NULL));
        break;
    }
    case EV_SCAN_END:
        m->scanner.join();
        if (m->hashing) m->hasher.join();   /* it passed this event on last */
        coord_check(m, m->coord->on_scan_end(e.rc, e.has_msg ? e.msg.c_str() : NULL));
        break;
    }
    if (m->rank == 0) drain_actions(m);
}

/* Messages from other ranks. */
void on_message(mpi_t *m, int src, int tag)
{
    if (m->rank != 0) {
        if (src != 0) fatal("a message (tag %d) from rank %d, not rank 0", tag, src);
        switch (tag) {
        case T_ASSIGN: {
            m_assign_t a = recv_ctrl<m_assign_t>(src, T_ASSIGN);
            char *buf[2] = {NULL, NULL};
            std::shared_ptr<gzip_checkpoint_t> gzip[2];
            for (int i = 0; i < 2; ++i) {
                /* A BGZF input's batches past its blocks are fed. */
                const int32_t how = a.in[i].how;
                const bool how_ok = how == m->in_mode[i] || (how == IN_FED && m->in_mode[i] == IN_BGZF);
                if (a.d.uend[i] < a.d.ubeg[i]) fatal("batch %" PRId64 " input %d has a reversed range", a.d.index, i + 1);
                const uint64_t range = a.d.uend[i] - a.d.ubeg[i];
                if (!how_ok || a.len[i] != (how == IN_FED ? range : 0))
                    fatal("rank 0 assigned input %d of batch %" PRId64 " as %s with %" PRIu64 " bytes of text, "
                          "but this rank reads that input %s, so it expects %s",
                          i + 1, a.d.index, how >= IN_FED && how <= IN_GZIP ? IN_HOW_NAME[how] : "read in an unknown way",
                          a.len[i], m->in_mode[i] == IN_FED ? "as rank 0 feeds it" : "itself",
                          m->in_mode[i] == IN_FED ? "the whole range as text"
                                                  : "no text, or the whole range for a BGZF batch past its block map");
                check_input_entry(m, a.d, a.in[i], i);
                if (how == IN_GZIP) {
                    gzip[i] = std::make_shared<gzip_checkpoint_t>();
                    gzip[i]->compressed_offset = a.in[i].coff;
                    gzip[i]->uncompressed_offset = a.d.ubeg[i] - a.in[i].skip;
                    gzip[i]->member_bytes = a.in[i].member_bytes;
                    gzip[i]->member_crc32 = a.in[i].member_crc32;
                    gzip[i]->dictionary_length = a.in[i].dictionary_length;
                    gzip[i]->bits = a.in[i].bits;
                    recv_data(0, reinterpret_cast<char *>(gzip[i]->dictionary), a.in[i].dictionary_length);
                }
                if (a.len[i] == 0) continue;
                if (a.len[i] > SIZE_MAX) fatal("batch %" PRId64 " does not fit in memory", a.d.index);
                buf[i] = (char *)malloc((size_t)a.len[i]);
                if (buf[i] == NULL) fatal("out of memory for batch %" PRId64 " (%" PRIu64 " bytes)", a.d.index, a.len[i]);
                recv_data(0, buf[i], a.len[i]);
            }
            answer(m, &a.d, buf, a.len, a.crc, a.in, gzip);
            free(buf[0]);   /* NULL unless the batch had a segment the reader does not read */
            free(buf[1]);
            break;
        }
        case T_NO_MORE:
            recv_empty(0, T_NO_MORE);
            answer(m, NULL, NULL, NULL, NULL, NULL, NULL);
            break;
        case T_PLACE: {
            const m_batch_t b = recv_ctrl<m_batch_t>(0, T_PLACE);
            place_own(m, b.index, b.offset, b.len);
            break;
        }
        case T_SEND_TEXT: {
            const m_batch_t b = recv_ctrl<m_batch_t>(0, T_SEND_TEXT);
            send_own_text(m, b.index, b.len);
            break;
        }
        default:
            fatal("an unexpected message (tag %d) from rank 0", tag);
        }
        return;
    }
    switch (tag) {
    case T_REQUEST:
        recv_empty(src, T_REQUEST);
        request_rank(m, src);
        break;
    case T_DONE: {
        const m_batch_t b = recv_ctrl<m_batch_t>(src, T_DONE);
        coord_check(m, m->coord->on_done(src, b.index, b.len));
        break;
    }
    case T_FRAGMENT: {
        const m_batch_t b = recv_ctrl<m_batch_t>(src, T_FRAGMENT);
        write_job_t j;
        j.kind = J_FRAGMENT;
        j.index = b.index;
        j.owner = src;
        j.text = recv_text(src, b.len);
        j.n_ranges = 1;
        j.from[0] = 0;
        j.n[0] = b.len;
        j.off[0] = b.offset;
        enqueue_write(m, std::move(j));
        break;
    }
    case T_WRITTEN: {
        const m_batch_t b = recv_ctrl<m_batch_t>(src, T_WRITTEN);
        part_written(m, b.index);
        break;
    }
    case T_TEXT: {
        const m_batch_t b = recv_ctrl<m_batch_t>(src, T_TEXT);
        write_job_t j;
        j.kind = J_STREAM;
        j.index = b.index;
        j.owner = src;
        j.text = recv_text(src, b.len);
        enqueue_write(m, std::move(j));
        break;
    }
    case T_CLOSED: {
        const m_closed_t c = recv_ctrl<m_closed_t>(src, T_CLOSED);
        if (m->closed_seen[src]) fatal("rank %d closed its output twice", src);
        m->closed_seen[src] = 1;
        m->closed[src] = c;
        break;
    }
    default:
        fatal("an unexpected message (tag %d) from rank %d", tag, src);
    }
    drain_actions(m);
}

bool poll_mpi(mpi_t *m)
{
    bool any = false;
    for (;;) {
        int flag = 0;
        MPI_Status st;
        MPI_Iprobe(MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM, &flag, &st);
        if (!flag) return any;
        any = true;
        on_message(m, st.MPI_SOURCE, st.MPI_TAG);
    }
}

bool drain_inbox(mpi_t *m)
{
    std::deque<event_t> evs;
    {
        std::lock_guard<std::mutex> lk(m->mu);
        evs.swap(m->inbox);
    }
    for (event_t &e : evs) on_event(m, e);
    return !evs.empty();
}

bool run_done(const mpi_t *m)
{
    if (!m->pipe_joined || !m->got_no_more || m->jobs_out != 0 || !m->reqs.empty()) return false;
    if (m->rank == 0) return m->coord->finished();
    return m->n_finished == m->n_given && m->held.empty();
}

void main_loop(mpi_t *m)
{
    while (!run_done(m)) {
        bool any = poll_mpi(m);
        any = drain_inbox(m) || any;
        any = test_sends(m) || any;
        if (!any) {
            std::unique_lock<std::mutex> lk(m->mu);
            m->cv.wait_for(lk, std::chrono::microseconds(500), [m] { return !m->inbox.empty(); });
        }
    }
}

/* ---- The scanner (rank 0) --------------------------------------------------------
 * Reads every input with the production reader and tokenizer
 * (cohort_scan_next), keeping the decompressed bytes it reads of a batch that
 * is fed (the spool), and hands each batch's byte range of each input to the
 * main thread, with where a rank enters a BGZF input to read it. */

int tee_read(void *ctx, void *dst, int n)
{
    spool_t *s = (spool_t *)ctx;
    const int got = fast_reader_read(s->fr, dst, n);
    if (got <= 0) return got;
    mpi_walk_stop_t stop;
    std::string err;
    const int rc = mpi_input_spool_add(&s->in, dst, (size_t)got, &stop, &err);
    if (rc < 0) fatal("input %d (`%s'): %s", s->input + 1, s->name, err.c_str());
    if (rc == 1) {
        /* Once per input, at any verbosity: from here on the run is as slow
         * as a fed one, which nothing else says, and each input that needs
         * recompressing is named. Where and why the map ends is detail. */
        if (!s->warned) {
            s->warned = true;
            fprintf(stderr, "[W::mpi] input %d (%s): the ranks read only its first %" PRIu64 " bytes of text "
                            "themselves, up to where its BGZF blocks end; rank 0 decompresses and sends the rest, "
                            "which can limit the speed of the run (recompress the file with bgzip to avoid that)\n",
                    s->input + 1, s->name, stop.text_offset);
            if (bwa_verbose >= 4)
                fprintf(stderr, "[M::mpi] input %d (%s): its BGZF block map ends at byte %" PRIu64 " of the file (%s), "
                                "%" PRIu64 " bytes into its text; rank 0 feeds the batches that start from there on, "
                                "and the reader reads on through its gzip decoder, so the run stops there only if "
                                "that cannot read the member\n",
                        s->input + 1, s->name, stop.file_offset, stop.why != NULL ? stop.why : "", stop.text_offset);
        }
    }
    return got;
}

/* The next batch's range [ubeg, uend) of the input: its text when it is fed
 * (*in IN_FED), else NULL with *in saying where its rank reads it; for an
 * indexed gzip range, *gzip gets the checkpoint copied from the index (it is
 * reset otherwise). */
char *spool_take(spool_t *s, uint64_t ubeg, uint64_t uend, in_entry_t *in,
                 std::shared_ptr<gzip_checkpoint_t> *gzip)
{
    char *out = NULL;
    std::string err;
    gzip->reset();
    if (s->in.gzip != NULL) *gzip = std::make_shared<gzip_checkpoint_t>();
    if (mpi_input_spool_take(&s->in, ubeg, uend, in, &out, &err, gzip->get()) != 0)
        fatal("input %d (`%s'): %s", s->input + 1, s->name, err.c_str());
    if (in->how != IN_GZIP) gzip->reset();
    return out;
}

/* The inputs rank 0 opened for its scanner (setup_inputs), which it hands to
 * the scanner thread. */
struct scan_in_t {
    int n_in = 1;
    std::string fn[2];
    void *ko[2] = {NULL, NULL};
    fast_reader_t *fr[2] = {NULL, NULL};
    bgzf_walk_t *walk[2] = {NULL, NULL};
    int walk_fd[2] = {-1, -1};
};

/* The scanner's events go to the main thread, through the hasher when an
 * input is read directly. The scanner increments unassigned before enqueueing
 * and waits at scan_limit; only assignment releases that credit. The hasher
 * queue and the main-thread scan inbox share that bound, plus one end event. */
void scan_emit(mpi_t *m, event_t &&e)
{
    if (!m->hashing) {
        post(m, std::move(e));
        return;
    }
    {
        std::lock_guard<std::mutex> lk(m->hmu);
        m->hq.push_back(std::move(e));
    }
    m->hcv.notify_one();
}

/* The CRC-32 of the bytes [beg, end) of input `input`'s file, read with
 * pread into `buf`. */
uint32_t crc_range(int fd, uint64_t beg, uint64_t end, int input, std::vector<unsigned char> &buf)
{
    uint32_t crc = 0;
    for (uint64_t at = beg; at < end;) {
        const size_t want = end - at < buf.size() ? (size_t)(end - at) : buf.size();
        const ssize_t got = pread(fd, buf.data(), want, (off_t)at);
        if (got < 0 && errno == EINTR) continue;
        if (got <= 0)
            fatal("reading bytes %" PRIu64 " to %" PRIu64 " of input %d to checksum them: %s", at, end, input + 1,
                  got < 0 ? strerror(errno) : "the file ends before them");
        crc = libdeflate_crc32(crc, buf.data(), (size_t)got);
        at += (uint64_t)got;
    }
    return crc;
}

/* Hash a BGZF range through the same bounded source the ranks read it with,
 * on hash_fd, an open file description of rank 0's own (mpi_crc_bgzf_range). */
uint32_t crc_bgzf_range(int fd, const in_entry_t &entry, uint64_t len, int input)
{
    uint32_t crc = 0;
    if (mpi_crc_bgzf_range(fd, entry.coff, entry.skip, len, &crc) != 0)
        fatal("input %d: reading its decompressed BGZF range to checksum it failed", input + 1);
    return crc;
}

/* Rank 0's indexed gzip source must stay the file it validated the index
 * against (gzip_index_same_source: content identity, not metadata). */
void check_gzip_source(const mpi_t *m, int input)
{
    struct stat now;
    if (fstat(m->in_fd[input], &now) != 0 || !gzip_index_same_source(&m->gzip_stamp[input], &now))
        fatal("input %d: the gzip file changed after its index was validated; keep inputs unchanged during alignment",
              input + 1);
}

/* Hash an indexed gzip batch from the restart rank 0 chose for it (pread on
 * in_fd, which no reader seeks). This inflates the batch again, including
 * the part of the member between the restart and the batch's start. */
uint32_t crc_gzip_range(mpi_t *m, const cohort_desc_t &d, const std::shared_ptr<gzip_checkpoint_t> &point, int input)
{
    check_gzip_source(m, input);
    if (!point) fatal("input %d: no indexed gzip checkpoint for its checksum range", input + 1);
    rs_segment_t seg = {};
    seg.kind = RS_SEG_FILE_GZIP;
    seg.fd = m->in_fd[input];
    seg.offset = d.ubeg[input];
    seg.len = (size_t)(d.uend[input] - d.ubeg[input]);
    seg.gzip_checkpoint = point.get();
    seg.gzip_compressed_size = m->in_size[input];
    seg.gzip_uncompressed_size = m->in_usize[input];
    uint32_t crc = 0;
    if (mpi_crc_segment(seg, &crc) != 0)
        fatal("input %d: reading its decompressed indexed gzip range to checksum it failed", input + 1);
    check_gzip_source(m, input);
    return crc;
}

/* Rank 0, with a direct input: take the CRC-32 of each batch's range of each
 * direct input, from rank 0's own file (its page cache, as the scanner has
 * just read it), and pass the scanner's events on in order. A thread of its
 * own with the same bounded batch window. BGZF/gzip ranges are decompressed
 * again here (including their skipped prefixes); moving that work off the
 * scanner does not eliminate its CPU or I/O cost. */
void hasher_main(mpi_t *m)
{
    std::vector<unsigned char> buf((size_t)1 << 20);
    for (;;) {
        event_t e;
        {
            std::unique_lock<std::mutex> lk(m->hmu);
            m->hcv.wait(lk, [m] { return !m->hq.empty(); });
            e = std::move(m->hq.front());
            m->hq.pop_front();
        }
        if (e.kind == EV_SCAN_BATCH) {
            for (int i = 0; i < 2; ++i) {
                if (e.in[i].how == IN_PLAIN)
                    e.crc[i] = crc_range(m->in_fd[i], e.d.ubeg[i], e.d.uend[i], i, buf);
                else if (e.in[i].how == IN_BGZF)
                    e.crc[i] = crc_bgzf_range(m->hash_fd[i], e.in[i], e.d.uend[i] - e.d.ubeg[i], i);
                else if (e.in[i].how == IN_GZIP)
                    e.crc[i] = crc_gzip_range(m, e.d, e.gzip[i], i);
            }
        }
        const bool end = e.kind == EV_SCAN_END;
        post(m, std::move(e));
        if (end) return;
    }
}

/* Reads the inputs rank 0 opened (setup_inputs). */
void scanner_main(mpi_t *m, scan_in_t in, int64_t task_size, int smart_pair)
{
    const double t0 = realtime();
    const int n_in = in.n_in;
    spool_t sp[2];
    fr_fastq_t *p[2] = {NULL, NULL};
    for (int i = 0; i < n_in; ++i) {
        sp[i].fr = in.fr[i];
        sp[i].in.walk = in.walk[i];
        sp[i].in.gzip = m->gzip_index[i];
        sp[i].walk_fd = in.walk_fd[i];
        sp[i].in.keep_from = m->in_mode[i] == IN_FED ? 0 : UINT64_MAX;
        sp[i].input = i;
        sp[i].name = in.fn[i].c_str();
        p[i] = fr_fastq_init_src(tee_read, &sp[i]);
    }
    cohort_scan_t *s = cohort_scan_new(p[0], p[1], smart_pair);
    /* SAM, BAM or CRAM input is refused here, before the first batch: the
     * ranks' readers start inside the input and do not look (mem_dist.h, run).
     * Not in setup_inputs, which must not wait for a pipe's first bytes before
     * the output is opened. */
    std::string refused;
    for (int i = 0; i < n_in && refused.empty(); ++i) {
        const unsigned char *buf = NULL;
        int at_end = 0;
        char why[MEM_INPUT_REFUSED_MSG];
        const int64_t n = fr_fastq_peek(p[i], &buf, &at_end);
        if (mem_input_refused(in.fn[i].c_str(), buf, n, at_end, why, sizeof(why))) refused = why;
    }
    double busy = realtime() - t0;   /* time spent reading, not waiting for ranks to ask */
    for (;;) {
        {
            std::unique_lock<std::mutex> lk(m->smu);
            m->scv.wait(lk, [m] { return m->unassigned < m->scan_limit; });
        }
        cohort_desc_t d;
        const char *err = refused.empty() ? NULL : refused.c_str();
        const double t1 = realtime();
        const int got = refused.empty() ? cohort_scan_next(s, task_size, &d, &err) : -2;
        busy += realtime() - t1;
        event_t e;
        if (got == 1) {
            e.kind = EV_SCAN_BATCH;
            e.d = d;
            for (int i = 0; i < n_in; ++i) {
                e.buf[i] = spool_take(&sp[i], d.ubeg[i], d.uend[i], &e.in[i], &e.gzip[i]);
                e.len[i] = e.in[i].how == IN_FED ? d.uend[i] - d.ubeg[i] : 0;
            }
            {
                std::lock_guard<std::mutex> lk(m->smu);
                ++m->unassigned;
            }
            scan_emit(m, std::move(e));
            continue;
        }
        e.kind = EV_SCAN_END;
        e.rc = got == 0 ? 0 : -2;
        if (got != 0 && err != NULL) {
            e.has_msg = true;
            e.msg = err;
        }
        cohort_scan_free(s);
        for (int i = 0; i < n_in; ++i) {
            fr_fastq_destroy(p[i]);
            fast_reader_close(sp[i].fr);
            mpi_input_spool_free(&sp[i].in);
            bgzf_walk_free(sp[i].in.walk);
            if (sp[i].walk_fd >= 0) close(sp[i].walk_fd);
            /* A `<cmd` input: its producer's status, in main_mem's words.
             * A single process still writes what it read and then exits 1;
             * here the run ends at once and discards a temporary output (the
             * other ranks may still be aligning). Streams may be partial. */
            const int rc = kclose(in.ko[i]);
            if (rc != 0 && got == 0) {
                fprintf(stderr, "ERROR: input command `%s' exited with status %d\n", in.fn[i].c_str(), rc);
                exit(EXIT_FAILURE);
            }
        }
        m->scan_secs = busy;
        scan_emit(m, std::move(e));
        return;
    }
}

void *pipe_main(void *arg)
{
    mpi_t *m = (mpi_t *)arg;
    event_t e;
    e.kind = EV_PIPE_END;
    e.rc = m->engine->run_batches(m->run);
    post(m, std::move(e));
    return NULL;
}

/* ---- The driver (mem_dist_ops_t) ---------------------------------------------- */

/* A BWA_MEM3_MPI_* knob, read on rank 0 (which sends the values to the
 * others, so a launcher that does not forward the environment cannot make the
 * ranks disagree): unset or empty gives `dflt`; a bad value is reported and
 * gives `dflt`, as for the other BWA_MEM3_* variables. */
long long knob(const char *name, long long lo, long long hi, long long dflt, bool pow2, const char *what)
{
    const char *e = getenv(name);
    long long v = dflt;
    if (mpi_knob_value(e, lo, hi, dflt, pow2, &v) != 0)
        fprintf(stderr, "[W::mpi] %s=%s is not %s; using the default\n", name, e, what);
    return v;
}

/* A BWA_MEM3_MPI_* setting that names one of `choices` (n of them), read on
 * rank 0 like knob(): unset or empty gives 0 (the first, the default); any
 * other name is reported and gives 0. */
int knob_choice(const char *name, const char *const *choices, int n, const char *what)
{
    const char *e = getenv(name);
    int k = 0;
    if (mpi_knob_choice(e, choices, n, &k) != 0)
        fprintf(stderr, "[W::mpi] %s=%s is not %s; using the default\n", name, e, what);
    return k;
}

struct out_cfg_t {
    int32_t ok, kind, fsync_out, window;
    uint64_t block;
    uint64_t path_len;
};

/* Decide where the output goes, on rank 0, and tell every rank. Nothing is
 * opened or written here: a run the ranks then refuse (check_ranks) must
 * leave an existing output as it was, so open_out opens it in run(). */
FILE *open_output(void *ctx, const char *out_path)
{
    mpi_t *m = (mpi_t *)ctx;
    out_cfg_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    std::string path;
    if (m->rank == 0) {
        cfg.ok = 1;
        cfg.kind = mpi_t::OUT_STDOUT;
        cfg.block = (uint64_t)knob("BWA_MEM3_MPI_OUT_BLOCK", 65536, 64LL << 20, 1LL << 20, true,
                                   "a power of two from 65536 to 67108864");
        cfg.window = (int32_t)knob("BWA_MEM3_MPI_WINDOW", 1, 1 << 20, 0, false, "a number of batches from 1 to 1048576");
        cfg.fsync_out = (int32_t)knob("BWA_MEM3_MPI_FSYNC", 0, 1, 0, false, "0 or 1");
        static const char *const input_modes[] = {"auto", "fed"};
        m->fed_only = knob_choice("BWA_MEM3_MPI_INPUT", input_modes, 2, "auto or fed") == 1;
        if (out_path != NULL) {
            struct stat st;
            const int lst = out_path[0] != '\0' ? lstat(out_path, &st) : -1;
            const bool absent = out_path[0] != '\0' && lst != 0 && errno == ENOENT;
            const bool regular = lst == 0 && S_ISREG(st.st_mode);
            const std::string dir = mpi_dir_of(out_path);
            const bool dir_ok = access(dir.c_str(), W_OK | X_OK) == 0;
            if (out_path[0] == '\0' || (regular && access(out_path, W_OK) != 0) || (absent && !dir_ok)) {
                /* As a single process, which cannot open it for writing
                 * either (a rename would replace a read-only file regardless). */
                fprintf(stderr, MEM_OUT_OPEN_ERROR, out_path);
                cfg.ok = 0;
            } else if ((absent || regular) && dir_ok) {
                /* A long destination name must not turn a failure-atomic file
                 * into a stream. Try a compact name in the same directory; an
                 * existing candidate will still be refused by O_EXCL. */
                mpi_output_cookie_t nonce;
                const int nerr = mpi_output_cookie_generate(&nonce);
                if (nerr != 0) {
                    fprintf(stderr, "[E::mpi] cannot generate a temporary output nonce: %s\n", strerror(nerr));
                    cfg.ok = 0;
                } else if (!mpi_output_tmp_name(out_path, (long)getpid(), nonce, pathconf(dir.c_str(), _PC_NAME_MAX),
                                         PATH_MAX, &path)) {
                    fprintf(stderr, "[E::mpi] cannot form a temporary output name beside %s within file-system limits\n",
                            out_path);
                    cfg.ok = 0;
                } else {
                    cfg.kind = mpi_t::OUT_TEMP;
                    /* What a single process leaves: an existing file keeps
                     * its mode (it is truncated, not replaced), a new one
                     * gets the umask's. The temporary file is owner-only
                     * until it is renamed, so a private output is never
                     * readable by others on the way. An existing file's
                     * group is given to the new one when this user may
                     * (finish); its ACLs are not carried over. */
                    if (regular) {
                        m->publish_mode = st.st_mode & 07777;
                        m->publish_gid = st.st_gid;
                        m->publish_replaces = true;
                    } else {
                        m->publish_mode = 0666 & ~g_umask;
                    }
                }
            } else {
                /* A FIFO, a device, a link, or a file in a directory this
                 * process may not write: opened as `-o` opens it in a single
                 * process, and written by rank 0. */
                path.clear();
                cfg.kind = mpi_t::OUT_PATH;
            }
        }
        cfg.path_len = path.size();
    }
    MPI_Bcast(&cfg, sizeof(cfg), MPI_BYTE, 0, MPI_COMM);
    path.resize((size_t)cfg.path_len);
    if (cfg.path_len > 0) MPI_Bcast(&path[0], (int)cfg.path_len, MPI_BYTE, 0, MPI_COMM);
    if (!cfg.ok) {
        g_reported.store(1);
        return NULL;
    }
    m->out_kind = (decltype(m->out_kind))cfg.kind;
    m->file_mode = m->out_kind == mpi_t::OUT_TEMP;
    m->block = cfg.block;
    m->window = cfg.window;
    m->fsync_out = cfg.fsync_out != 0;
    m->out_path = out_path != NULL ? out_path : "";
    m->tmp_path = path;
    cohort_client_t client = g_client;
    client.ctx = m;
    m->engine = new cohort_engine(client);
    if (!m->engine->ok()) {
        fprintf(stderr, "[E::mpi] cannot make the SAM text sink: %s\n", strerror(errno));
        return NULL;
    }
    return m->engine->stream();
}

int header_done(void *ctx)
{
    mpi_t *m = (mpi_t *)ctx;
    const int err = m->engine->cut(&m->header);
    if (err != 0) {
        fprintf(stderr, "[E::mpi] capturing the SAM header failed: %s\n", strerror(err));
        return -1;
    }
    m->header_len = m->header.size();
    uint64_t hash = COHORT_FNV_OFFSET;
    m->header.for_each_piece(0, m->header.size(), [&hash](const char *p, size_t n) {
        hash = cohort_fnv1a(hash, p, n);
        return 0;
    });
    m->header_hash = hash;
    if (m->rank != 0) m->header.clear();   /* rank 0 writes it, in open_out */
    return 0;
}

/* The CPUs this process may run on, or 0 when unknown. */
int usable_cpus(void)
{
#ifdef __linux__
    cpu_set_t set;
    CPU_ZERO(&set);
    if (sched_getaffinity(0, sizeof(set), &set) == 0) return CPU_COUNT(&set);
#endif
    return 0;
}

/* Every rank compares `mine` with rank 0's (dist_fingerprint.h); rank 0
 * prints each difference. With `threads` > 0 rank 0 also warns when a rank
 * may run on fewer CPUs than that. Returns the number of ranks that differ,
 * the same on every rank. Only typed and character data crosses ranks, so a
 * rank with another word size or byte order is still told apart. */
int compare_ranks(mpi_t *m, const dist_fingerprint_t &mine, int threads)
{
    std::string enc = dist_fingerprint_encode(mine);
    uint64_t n = enc.size();
    MPI_Bcast(&n, 1, MPI_UINT64_T, 0, MPI_COMM);
    if (n > INT_MAX) fatal("rank 0's settings are too long to send");
    std::string root(m->rank == 0 ? enc : std::string((size_t)n, '\0'));
    if (n > 0) MPI_Bcast(&root[0], (int)n, MPI_CHAR, 0, MPI_COMM);
    dist_fingerprint_t rootf;
    const std::string diff = dist_fingerprint_decode(root.data(), root.size(), &rootf) != 0
                                 ? "rank 0's settings arrived malformed"
                                 : dist_fingerprint_diff(mine, rootf);
    int32_t mine_st[2] = {!diff.empty(), usable_cpus()};
    char msg[DIST_DIFF_MAX];
    memset(msg, 0, sizeof(msg));
    snprintf(msg, sizeof(msg), "%s", diff.c_str());
    const size_t k = m->rank == 0 ? (size_t)m->n_ranks : 1;
    std::vector<int32_t> st(2 * k);
    std::vector<char> msgs(DIST_DIFF_MAX * k);
    MPI_Gather(mine_st, 2, MPI_INT32_T, st.data(), 2, MPI_INT32_T, 0, MPI_COMM);
    MPI_Gather(msg, (int)DIST_DIFF_MAX, MPI_CHAR, msgs.data(), (int)DIST_DIFF_MAX, MPI_CHAR, 0, MPI_COMM);
    int32_t n_bad = 0;
    if (m->rank == 0) {
        int few = 0, few_rank = -1, few_cpus = 0;
        for (int r = 0; r < m->n_ranks; ++r) {
            if (st[2 * r] != 0) {
                msgs[DIST_DIFF_MAX * r + DIST_DIFF_MAX - 1] = '\0';
                fprintf(stderr, "ERROR: rank %d was not started as rank 0 was, so its batches could be aligned "
                                "differently: %s\n", r, &msgs[DIST_DIFF_MAX * r]);
                ++n_bad;
            }
            const int cpus = st[2 * r + 1];
            if (threads > 0 && cpus > 0 && cpus < threads && few++ == 0) {
                few_rank = r;
                few_cpus = cpus;
            }
        }
        if (few > 0)
            fprintf(stderr, "[W::mpi] %d of %d ranks may run on fewer CPUs than -t %d (rank %d on %d): the "
                            "launcher binds them; launch with --bind-to none (Open MPI, MPICH), or give each "
                            "rank its CPUs (Slurm: --cpus-per-task)\n",
                    few, m->n_ranks, threads, few_rank, few_cpus);
    }
    MPI_Bcast(&n_bad, 1, MPI_INT32_T, 0, MPI_COMM);
    if (n_bad != 0) g_reported.store(1);
    return n_bad;
}

/* What every rank must agree on before its first batch: the settings that
 * decide the batches and how they are aligned, and the reference
 * (dist_fingerprint.h). The rest was compared at the start. */
int check_ranks(mpi_t *m, const mem_dist_run_t *r)
{
    dist_fingerprint_in_t in;
    in.task_size = r->aux->task_size;
    const mem_opt_t *opt = &r->aux->streams[0].opt;   /* the options the reads are aligned with */
    in.flag = opt->flag;
    in.n_threads = opt->n_threads;
    in.insert_size = dist_insert_size_text(r->aux->pes0);
    in.header_len = m->header_len;
    in.header_hash = m->header_hash;
    const bwaidx_fm_t *idx = r->aux->fmi->idx;
    in.index_hash = dist_index_hash(idx->bns, idx->pac, opt->alt_lift);
    FMI_search *fmi = r->aux->fmi;
    in.seed_index_sample = dist_seed_index_sample(
        fmi->reference_seq_len, fmi->sentinel_index,
        [](void *ctx, int64_t row) -> int64_t {
            FMI_search *index = static_cast<FMI_search *>(ctx);
            int64_t value = 0;
            const int err = dist_seed_sa_resolve(index->reference_seq_len, row,
                [](void *opaque, int64_t pos, int64_t *out, int64_t *offset) -> int64_t {
                    return static_cast<FMI_search *>(opaque)->call_one_step(pos, *out, *offset);
                }, index, &value);
            if (err != 0) fatal("invalid seed index at sampled row %" PRId64 ": %s", row,
                                err == ELOOP ? "cyclic LF walk" : "out-of-range LF row or suffix-array value");
            return value;
        }, fmi, fmi->count_data());
    return compare_ranks(m, dist_fingerprint_make_run(in), opt->n_threads) == 0 ? 0 : -1;
}

/* How long a peer waits for rank 0's temporary output, and then for its
 * marker, to appear on its host (a network file system may show either
 * late) before the output goes through rank 0 instead, and how often it looks. */
const double TEMP_VISIBLE_WAIT_S = 10.0, TEMP_VISIBLE_POLL_S = 0.05;

/* Give rank 0's temporary output the group of the output it replaces
 * (publish_gid), before its mode is set: false, with an error, if that
 * fails. EPERM (this user is not in that group) leaves the file the group it
 * was created with, as a new output would have, unless the mode would then
 * give that other group access the old output gave only its own. */
bool publish_group(mpi_t *m)
{
    if (m->publish_gid == (gid_t)-1 || chown(m->tmp_path.c_str(), (uid_t)-1, m->publish_gid) == 0) return true;
    if (errno != EPERM) {
        fprintf(stderr, "[E::mpi] setting the group of %s failed: %s\n", m->tmp_path.c_str(), strerror(errno));
        return false;
    }
    struct stat st;
    if (stat(m->tmp_path.c_str(), &st) != 0) {
        fprintf(stderr, "[E::mpi] cannot stat %s: %s\n", m->tmp_path.c_str(), strerror(errno));
        return false;
    }
    if (mpi_publish_group_safe((unsigned)m->publish_gid, (unsigned)st.st_gid, (unsigned)m->publish_mode)) return true;
    fprintf(stderr, "[E::mpi] %s belongs to group %u, which this user cannot give its replacement; its mode %04o "
                    "would give group %u that access instead, so it is left as it was\n",
            m->out_path.c_str(), (unsigned)m->publish_gid, (unsigned)m->publish_mode, (unsigned)st.st_gid);
    return false;
}

/* Open only after agreement. Peers retain a regular descriptor without writing
 * it. After every peer has opened, rank 0 writes and fsyncs a fresh marker,
 * and each peer reads it through that descriptor, revalidating the file by a
 * fresh open while it is not visible yet (mpi_output_cookie_await). A
 * pathname or header alone does not identify a shared file. The marker stays
 * until every check is done; then rank 0 removes it and writes the SAM
 * header. A peer that cannot verify never writes. */
int open_out(mpi_t *m)
{
    int32_t ok = 1;
    if (m->rank == 0) {
        if (m->out_kind == mpi_t::OUT_STDOUT) {
            m->out_fd = STDOUT_FILENO;
        } else if (m->out_kind == mpi_t::OUT_TEMP) {
            /* Owner-only, whatever the umask: the peers, which run as this
             * user, open it read-write; finish() gives it its final mode
             * just before the rename. */
            /* A termination signal from the create until cleanup is armed
             * is held (on_term_signal), so the handler that then runs
             * removes the file. Cleanup is armed only once O_EXCL has made
             * the file this run's: a name that collides is not ours. */
            g_tmp_creating.store(1);
            m->out_fd = open(m->tmp_path.c_str(), O_RDWR | O_CREAT | O_EXCL | O_CLOEXEC, 0600);
            const int open_errno = errno;
            int aerr = 0, rerr = 0;
            if (m->out_fd >= 0 && (aerr = mpi_tmp_arm(m->tmp_path.c_str(), m->out_fd)) != 0)
                /* Without its own descriptor of the file, rank 0 could not
                 * remove it safely on a later failure: give it up now. */
                rerr = mpi_tmp_remove_if_same(m->tmp_path.c_str(), m->out_fd);
            g_tmp_creating.store(0);
            if (const int sig = g_term_pending.exchange(0)) raise(sig);
            if (m->out_fd < 0) {
                fprintf(stderr, "[E::mpi] cannot create %s: %s\n", m->tmp_path.c_str(), strerror(open_errno));
                ok = 0;
            } else if (aerr != 0) {
                fprintf(stderr, "[E::mpi] cannot keep a descriptor of %s: %s\n", m->tmp_path.c_str(), strerror(aerr));
                if (rerr > 0)   /* removed, or already gone: nothing more to say */
                    fprintf(stderr, "[E::mpi] could not remove the temporary output %s: %s; remove it by hand\n",
                            m->tmp_path.c_str(), strerror(rerr));
                ok = 0;
            } else {
                if (fchmod(m->out_fd, 0600) != 0) {
                    fprintf(stderr, "[E::mpi] cannot set the mode of %s: %s\n", m->tmp_path.c_str(), strerror(errno));
                    ok = 0;
                }
            }
        } else {
            m->out_fd = open(m->out_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0666);
            if (m->out_fd < 0) {
                fprintf(stderr, MEM_OUT_OPEN_ERROR, m->out_path.c_str());
                ok = 0;
            }
        }
        /* Ours once opened, also when a later step failed: close_output
         * closes it. */
        m->own_out_fd = m->out_fd >= 0 && m->out_kind != mpi_t::OUT_STDOUT;
    }
    MPI_Bcast(&ok, 1, MPI_INT32_T, 0, MPI_COMM);
    if (!ok) { g_reported.store(1); return -1; }
    if (m->out_kind == mpi_t::OUT_TEMP && m->n_ranks > 1) {
        int32_t mine[3] = {1, 0, 0};  // verified, result (errno or MPI_ID_*), phase (open/type/marker)
        if (m->rank != 0) {
            int phase = 0;
            const int rc = mpi_output_peer_open(m->tmp_path.c_str(), TEMP_VISIBLE_WAIT_S, TEMP_VISIBLE_POLL_S, &m->out_fd,
                                                 &phase);
            if (m->out_fd >= 0) m->own_out_fd = true;   // closed below on any failure
            if (rc != 0) { mine[0] = 0; mine[1] = rc; mine[2] = phase; }
        }
        // All peer opens precede the marker; all checks precede its removal.
        MPI_Barrier(MPI_COMM);
        mpi_output_cookie_t cookie = {};
        int32_t marker_err = 0;
        if (m->rank == 0) {
            marker_err = mpi_output_cookie_generate(&cookie);
            if (marker_err == 0) marker_err = mpi_output_cookie_write(m->out_fd, cookie);
            // Push the marker to a network file system's server before any peer looks.
            if (marker_err == 0 && fsync(m->out_fd) != 0) marker_err = errno;
        }
        MPI_Bcast(&marker_err, 1, MPI_INT32_T, 0, MPI_COMM);
        MPI_Bcast(cookie.bytes, sizeof(cookie.bytes), MPI_BYTE, 0, MPI_COMM);
        if (mine[0] && marker_err == 0) {
            const int rc = mpi_output_cookie_await(m->out_fd, m->tmp_path.c_str(), cookie, TEMP_VISIBLE_WAIT_S,
                                                   TEMP_VISIBLE_POLL_S);
            if (rc != 0) { mine[0] = 0; mine[1] = rc; mine[2] = MPI_ID_PHASE_MARKER; }
        }
        const size_t k = m->rank == 0 ? (size_t)m->n_ranks : 1;
        std::vector<int32_t> all(3 * k);
        MPI_Gather(mine, 3, MPI_INT32_T, all.data(), 3, MPI_INT32_T, 0, MPI_COMM);
        int32_t all_see = marker_err == 0;
        if (m->rank == 0) {
            int blind = 0, first = -1;
            for (int r = 0; r < m->n_ranks; ++r) {
                if (all[3 * r] == 0 && blind++ == 0) first = r;
            }
            if (marker_err != 0) {
                fprintf(stderr, "[W::mpi] cannot write the output identity marker to %s: %s; "
                                "rank 0 writes the whole output\n", m->tmp_path.c_str(), strerror(marker_err));
            } else if (blind > 0) {
                all_see = 0;
                fprintf(stderr, "[W::mpi] %d of %d ranks could not verify the shared output file %s "
                                "(rank %d: %s); rank 0 writes the whole output\n",
                        blind, m->n_ranks, m->tmp_path.c_str(), first,
                        mpi_identity_reason(all[3 * first + 2], all[3 * first + 1]).c_str());
            }
        }
        MPI_Bcast(&all_see, 1, MPI_INT32_T, 0, MPI_COMM);
        if (all_see && m->rank != 0) {
            /* Every rank shares the file: arm this peer's part of removing
             * it on a failure. A peer that cannot (no descriptor left) leaves
             * that to rank 0, as in the fallback; it is not an error of the
             * run, so it prints nothing (a peer prints only its errors). */
            (void)mpi_tmp_arm(m->tmp_path.c_str(), m->out_fd);
        }
        if (!all_see) {
            m->file_mode = false;
            if (m->rank != 0) {
                if (m->out_fd >= 0) close(m->out_fd);
                m->out_fd = -1;
                m->own_out_fd = false;
            }
        }
    }
    if (m->rank == 0) {
        // Remove the marker. ftruncate leaves the offset alone; the marker's
        // pwrite left it at 0 too, but the header and, in the fallback, every
        // batch rank 0 writes in sequence must start at 0 whatever came before.
        if (m->out_kind == mpi_t::OUT_TEMP &&
            (ftruncate(m->out_fd, 0) != 0 || lseek(m->out_fd, 0, SEEK_SET) < 0)) {
            fprintf(stderr, "[E::mpi] initializing %s failed: %s\n", out_name(m), strerror(errno));
            ok = 0;
        }
        const int err = ok ? write_text(m->out_fd, m->header) : 0;
        if (err != 0) {
            fprintf(stderr, "[E::mpi] writing the SAM header to %s failed: %s\n", out_name(m), strerror(err));
            ok = 0;
        }
        m->header.clear();
    }
    MPI_Bcast(&ok, 1, MPI_INT32_T, 0, MPI_COMM);
    if (!ok) { g_reported.store(1); return -1; }
    return 0;
}

/* Rank 0, at -v 3 and above: how this run writes its output. */
void print_settings(const mpi_t *m)
{
    if (m->rank != 0 || bwa_verbose < 3) return;
    std::string how;
    if (m->out_kind == mpi_t::OUT_TEMP)
        how = std::string(m->file_mode ? "every rank writes its batches to " : "rank 0 writes every batch to ") +
              m->tmp_path + ", renamed to " + m->out_path + " at the end";
    else
        how = std::string("rank 0 writes every batch to ") + out_name(m);
    fprintf(stderr, "[M::mpi] %d ranks; %s; window %d batches; output block %" PRIu64 " bytes; fsync %s\n",
            m->n_ranks, how.c_str(), m->coord->window(), m->block, m->fsync_out ? "on" : "off");
}

/* Rank 0's descriptors of BGZF input `i` (path `fn`), which its scanner
 * reads through `fd` (stat `st`): in_fd[i] for the batches rank 0 aligns and
 * hash_fd[i] for the hasher, each the path opened again with an open file
 * description of its own (mpi_reopen_independent: their readers move their
 * offsets), and walk_fd[i], a duplicate of `fd` the block walk reads with
 * pread. Returns NULL, or why the input is fed instead.
 * The reader's BGZF is provisional for a gzip member whose extra field runs
 * past its 18-byte sniff (fr_open_format: BC may follow another subfield), and
 * such a member without BC is read by its gzip decoder. setup_inputs settles
 * that from the member's whole header first (first_member_format), so it is
 * ordinary gzip by then; the walk's check of the first member here is a
 * backstop that keeps a file whose first member is not a BGZF block off the
 * BGZF path, before every rank is asked to read the file itself. */
const char *open_bgzf_root(mpi_t *m, scan_in_t *in, int i, const char *fn, int fd, const struct stat *st)
{
    const int w = fcntl(fd, F_DUPFD_CLOEXEC, 0);
    if (w < 0) return "its descriptor cannot be duplicated";
    bgzf_walk_t *walk = bgzf_walk_new(w);
    uint64_t coff = 0;
    const bgzf_walk_state_t ws =
        bgzf_walk_to(walk, 0) == 0 ? bgzf_walk_state(walk, NULL, &coff, NULL) : BGZF_WALK_ERROR;
    const char *why = NULL;
    if (ws == BGZF_WALK_ERROR) why = "its BGZF block headers cannot be read";
    else if (ws == BGZF_WALK_STOP && coff == 0) why = "gzip, not BGZF";
    int f = -1, h = -1;
    if (why == NULL && (f = mpi_reopen_independent(fn, fd, st, &why)) >= 0 &&
        (h = mpi_reopen_independent(fn, fd, st, &why)) < 0) {
        close(f);
        f = -1;
    }
    if (why != NULL || f < 0) {
        bgzf_walk_free(walk);
        close(w);
        return why;
    }
    m->in_fd[i] = f;
    m->hash_fd[i] = h;
    in->walk_fd[i] = w;
    in->walk[i] = walk;
    return NULL;
}

static const char *const GZIP_INDEX_KNOB[2] = {"BWA_MEM3_MPI_GZIP_INDEX1", "BWA_MEM3_MPI_GZIP_INDEX2"};

/* What a reader opened on fd, a regular file read from its start, reads it
 * as, when fast_reader_dopen said FR_BGZF. That answer rests on the first
 * FR_HDR_PEEK bytes: a first member whose extra field runs past them with no
 * BC subfield in them starts as BGZF only provisionally (fr_open_format), and
 * the reader's first read hands an ordinary gzip file with a long extra field
 * and no BC subfield (dictzip's, say) to its gzip decoder. Decided here as that
 * read decides, from the member's whole header (fr_bgzf_header): FR_BGZF for a
 * BGZF block, FR_GZIP for a member the reader hands to its gzip decoder. A
 * header that cannot be read whole, or one the reader fails on, stays FR_BGZF,
 * whose path leaves the reader's own error to stop the run, as it stops one
 * process. pread leaves the descriptor's offset where the reader has it. */
fr_format_t first_member_format(int fd)
{
    std::vector<unsigned char> h(12 + 65535);
    size_t need = FR_HDR_PEEK, got = 0;
    for (;;) {
        while (got < need) {
            const ssize_t r = pread(fd, h.data() + got, need - got, (off_t)got);
            if (r < 0 && errno == EINTR) continue;
            if (r <= 0) return FR_BGZF;
            got += (size_t)r;
        }
        unsigned xlen = 0, bsize = 0;
        const fr_bgzf_hdr_t c = fr_bgzf_header(h.data(), got, &xlen, &bsize);
        if (c == FR_BH_SHORT && need < 12 + (size_t)xlen) {
            need = 12 + (size_t)xlen;
            continue;
        }
        if (c == FR_BH_BLOCK) return FR_BGZF;
        return fr_bh_is_gzip(c) ? FR_GZIP : FR_BGZF;
    }
}

/* Only root loads an index. A default sidecar that does not exist (or whose
 * name is too long to exist) means the input is fed; an explicit sidecar, or
 * a default one that exists but cannot be read or is invalid, stops the run
 * instead of silently changing modes. */
const char *open_gzip_root(mpi_t *m, int input, const char *name, int fd, const struct stat &st, const char *override_path)
{
    if (override_path != NULL && override_path[0] == '\0')
        fatal("%s must name a non-empty index path; unset it or set BWA_MEM3_MPI_INPUT=fed", GZIP_INDEX_KNOB[input]);
    m->gzip_path[input] = override_path != NULL ? override_path : std::string(name) + GZIP_INDEX_SUFFIX;
    struct stat sidecar;
    if (lstat(m->gzip_path[input].c_str(), &sidecar) != 0) {
        if ((errno == ENOENT || errno == ENAMETOOLONG) && override_path == NULL)
            return "gzip has no checkpoint index; build one with bwa-mem3 gzip-index";
        fatal("input %d (`%s'): cannot access gzip index `%s'%s%s: %s; build it with bwa-mem3 gzip-index or set "
              "BWA_MEM3_MPI_INPUT=fed", input + 1, name, m->gzip_path[input].c_str(),
              override_path != NULL ? " selected by " : "", override_path != NULL ? GZIP_INDEX_KNOB[input] : "", strerror(errno));
    }
    gzip_index_error_t error;
    m->gzip_index[input] = gzip_index_load(fd, m->gzip_path[input].c_str(), &error);
    if (m->gzip_index[input] == NULL)
        fatal("input %d (`%s'): gzip index `%s' is invalid or stale: %s; rebuild it with bwa-mem3 gzip-index or set "
              "BWA_MEM3_MPI_INPUT=fed", input + 1, name, m->gzip_path[input].c_str(), error.message);
    m->in_fd[input] = fcntl(fd, F_DUPFD_CLOEXEC, 0);
    if (m->in_fd[input] < 0)
        fatal("input %d (`%s'): cannot duplicate its descriptor for indexed gzip reads: %s; set BWA_MEM3_MPI_INPUT=fed",
              input + 1, name, strerror(errno));
    m->gzip_stamp[input] = st;
    check_gzip_source(m, input);
    return NULL;
}

struct in_cfg_t {
    int32_t mode[2];   /* mpi_in_how_t */
    uint64_t size[2];
    uint64_t usize[2]; /* indexed gzip: source size in decompressed bytes */
};

/* Decide, with every rank, how each input is read (see the top of this file).
 * Rank 0 opens the inputs for its scanner (into *in) and picks direct for a
 * file named by a path that is a regular file opened at its start and that its
 * reader reads as plain text, BGZF or ordinary gzip with a checkpoint index
 * (loaded on rank 0 only; a missing default index means fed), unless
 * BWA_MEM3_MPI_INPUT=fed. Every rank then opens each direct input itself
 * (rank 0 keeps a duplicate for plain and indexed gzip input, or reopens BGZF
 * as the same file with descriptions of its own) and checks it is a regular
 * file of the size rank 0 found; when any rank cannot, the run stops with
 * every input each rank failed on, naming BWA_MEM3_MPI_INPUT=fed. (The content
 * is checked batch by batch: see the top of this file.) A failure to open an
 * input on rank 0 ends the run as main_mem would. */
int setup_inputs(mpi_t *m, const mem_dist_run_t *r, scan_in_t *in)
{
    g_setup_in = in;   /* fatal() below releases what is opened */
    const char *fn[2] = {r->fn1, r->fn2};
    const int n_in = r->fn2 != NULL ? 2 : 1;
    in_cfg_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    const char *why[2] = {NULL, NULL};
    if (m->rank == 0) {
        const char *index_path[2] = {NULL, NULL};
        if (!m->fed_only) {
            for (int i = 0; i < 2; ++i) index_path[i] = getenv(GZIP_INDEX_KNOB[i]);
            if (n_in == 1 && index_path[1] != NULL)
                fatal("%s was set but there is no second input file; unset it or set BWA_MEM3_MPI_INPUT=fed", GZIP_INDEX_KNOB[1]);
        }
        in->n_in = n_in;
        for (int i = 0; i < n_in; ++i) {
            in->fn[i] = fn[i];
            /* Reject an inapplicable override before opening a FIFO/stream:
             * waiting for its producer just to reject the selector can hang. */
            if (index_path[i] != NULL) {
                struct stat named;
                if (!kopen_is_local_path(fn[i]) ||
                    (stat(fn[i], &named) == 0 && !S_ISREG(named.st_mode)))
                    fatal("%s was set for input %d (`%s'), but an index override requires an ordinary gzip file "
                          "(not a stream); unset it or set BWA_MEM3_MPI_INPUT=fed", GZIP_INDEX_KNOB[i], i + 1, fn[i]);
            }
            int fd = -1;
            in->ko[i] = kopen(fn[i], &fd);
            if (in->ko[i] == NULL) fatal("fail to open file `%s'.", fn[i]);
            struct stat st;
            memset(&st, 0, sizeof(st));
            const bool local = kopen_is_local_path(fn[i]) != 0;
            const bool regular = local && fstat(fd, &st) == 0 && S_ISREG(st.st_mode);
            /* Ranges are offsets from where the reader starts, which is the
             * file's offset 0 only for a file opened at its start (not, say,
             * /dev/stdin on a file read part-way). Before the reader reads. */
            const bool at_start = regular && lseek(fd, 0, SEEK_CUR) == 0;
            const char *err = NULL;
            in->fr[i] = fast_reader_dopen(fd, &err);
            if (in->fr[i] == NULL) fatal("%s: %s", fn[i], err != NULL ? err : "failed to open input");
            fr_format_t fmt = fast_reader_format(in->fr[i]);
            if (fmt == FR_BGZF && regular && at_start) fmt = first_member_format(fd);
            if (index_path[i] != NULL && (!local || !regular || !at_start || fmt != FR_GZIP))
                fatal("%s was set for input %d (`%s'), but an index override requires an ordinary gzip file read from "
                      "its start (not plain, BGZF or a stream); unset it or set BWA_MEM3_MPI_INPUT=fed",
                      GZIP_INDEX_KNOB[i], i + 1, fn[i]);
            if (m->fed_only) why[i] = "BWA_MEM3_MPI_INPUT=fed";
            else if (!local) why[i] = "not a file";
            else if (!regular) why[i] = "not a regular file";
            else if (!at_start) why[i] = "not read from its start";
            else if (fmt == FR_GZIP) why[i] = open_gzip_root(m, i, fn[i], fd, st, index_path[i]);
            else if (fmt == FR_PLAIN) {
                if ((m->in_fd[i] = fcntl(fd, F_DUPFD_CLOEXEC, 0)) < 0) why[i] = "its descriptor cannot be duplicated";
            } else {
                why[i] = open_bgzf_root(m, in, i, fn[i], fd, &st);
            }
            cfg.mode[i] = why[i] != NULL ? IN_FED : fmt == FR_PLAIN ? IN_PLAIN : fmt == FR_BGZF ? IN_BGZF : IN_GZIP;
            cfg.size[i] = cfg.mode[i] != IN_FED ? (uint64_t)st.st_size : 0;
            cfg.usize[i] = cfg.mode[i] == IN_GZIP ? gzip_index_uncompressed_size(m->gzip_index[i]) : 0;
        }
    }
    MPI_Bcast(&cfg, sizeof(cfg), MPI_BYTE, 0, MPI_COMM);
    std::string bad;
    for (int i = 0; i < n_in; ++i) {
        if (cfg.mode[i] < IN_FED || cfg.mode[i] > IN_GZIP || cfg.size[i] > INT64_MAX ||
            (cfg.mode[i] != IN_GZIP && cfg.usize[i] != 0))
            fatal("input %d has invalid shared input configuration", i + 1);
        m->in_mode[i] = cfg.mode[i];
        m->in_size[i] = cfg.size[i];
        m->in_usize[i] = cfg.usize[i];
        if (m->in_mode[i] == IN_FED || m->rank == 0) continue;
        const std::string w = mpi_open_direct(fn[i], cfg.size[i], &m->in_fd[i]);
        if (!w.empty())
            bad += std::string(bad.empty() ? "" : "; ") + "input " + std::to_string(i + 1) + " (`" + fn[i] + "'): " + w;
    }
    const int32_t failed = !bad.empty();
    char msg[DIST_DIFF_MAX] = {};
    snprintf(msg, sizeof(msg), "%s", bad.c_str());
    const size_t count = m->rank == 0 ? (size_t)m->n_ranks : 1;
    std::vector<int32_t> failures(count);
    std::vector<char> messages(DIST_DIFF_MAX * count);
    MPI_Gather(&failed, 1, MPI_INT32_T, failures.data(), 1, MPI_INT32_T, 0, MPI_COMM);
    MPI_Gather(msg, (int)DIST_DIFF_MAX, MPI_CHAR, messages.data(), (int)DIST_DIFF_MAX, MPI_CHAR, 0, MPI_COMM);
    int32_t n_bad = 0;
    if (m->rank == 0) {
        for (int k = 0; k < m->n_ranks; ++k) {
            if (!failures[(size_t)k]) continue;
            fprintf(stderr, "ERROR: rank %d cannot read its batches of the input itself: %s; set "
                            "BWA_MEM3_MPI_INPUT=fed to have rank 0 send them\n", k, messages.data() + DIST_DIFF_MAX * (size_t)k);
            ++n_bad;
        }
        if (n_bad == 0 && bwa_verbose >= 3) {
            for (int i = 0; i < n_in; ++i) {
                if (m->in_mode[i] == IN_PLAIN)
                    fprintf(stderr, "[M::mpi] input %d (%s): read directly by every rank\n", i + 1, fn[i]);
                else if (m->in_mode[i] == IN_BGZF)
                    fprintf(stderr, "[M::mpi] input %d (%s): read directly by every rank (BGZF)\n", i + 1, fn[i]);
                else if (m->in_mode[i] == IN_GZIP) {
                    fprintf(stderr, "[M::mpi] input %d (%s): read directly by every rank (indexed gzip)\n", i + 1, fn[i]);
                    fprintf(stderr, "[M::mpi] gzip index for input %d: %s\n", i + 1, m->gzip_path[i].c_str());
                } else fprintf(stderr, "[M::mpi] input %d (%s): fed by rank 0 (%s)\n", i + 1, fn[i], why[i]);
            }
        }
    }
    MPI_Bcast(&n_bad, 1, MPI_INT32_T, 0, MPI_COMM);
    if (n_bad != 0) g_reported.store(1);
    g_setup_in = NULL;
    return n_bad == 0 ? 0 : -1;
}

void close_inputs(mpi_t *m)
{
    for (int i = 0; i < 2; ++i) {
        if (m->in_fd[i] >= 0) close(m->in_fd[i]);
        if (m->hash_fd[i] >= 0) close(m->hash_fd[i]);
        m->in_fd[i] = m->hash_fd[i] = -1;
        gzip_index_free(m->gzip_index[i]);
        m->gzip_index[i] = NULL;
    }
}

void close_scan_inputs(scan_in_t *in)
{
    for (int i = 0; i < 2; ++i) {
        if (in->fr[i] != NULL) fast_reader_close(in->fr[i]);
        in->fr[i] = NULL;
        bgzf_walk_free(in->walk[i]);
        in->walk[i] = NULL;
        if (in->walk_fd[i] >= 0) close(in->walk_fd[i]);
        in->walk_fd[i] = -1;
        if (in->ko[i] != NULL) kclose(in->ko[i]);
        in->ko[i] = NULL;
    }
}

/* A run refused after setup_inputs (by setup_inputs itself or by open_out):
 * release what rank 0 opened for its scanner, which never starts. The reader
 * is closed before kclose, so a `<cmd` producer still writing gets EPIPE, and
 * kclose ends one that keeps running; without this it would outlive the run. */
void abandon_inputs(mpi_t *m, scan_in_t *in)
{
    close_scan_inputs(in);
    close_inputs(m);
}

int run(void *ctx, mem_dist_run_t *r)
{
    mpi_t *m = (mpi_t *)ctx;
    m->run = r;
    if (check_ranks(m, r) != 0) return -1;
    /* Inputs before the output, as a single process opens them, so a
     * producer that writes an input FIFO before it opens the output FIFO is
     * served (rank 0's open of a FIFO waits for its writer). */
    scan_in_t in;
    /* Scanner inputs, root indices and descriptors are released here when
     * either startup step fails: the scanner thread that would own them has
     * not started. */
    if (setup_inputs(m, r, &in) != 0 || open_out(m) != 0) {
        abandon_inputs(m, &in);
        return -1;
    }
    if (m->rank == 0) {
        m->coord = new cohort_coord(m->n_ranks, m->header_len, m->file_mode, m->window);
        m->scan_limit = m->coord->window();
        m->closed_seen.assign((size_t)m->n_ranks, 0);
        m->closed.assign((size_t)m->n_ranks, m_closed_t());
        m->startup.init((size_t)m->n_ranks);
        print_settings(m);
    }
    m->writer = std::thread(writer_main, m);
    if (m->rank == 0) {
        m->hashing = m->in_mode[0] != IN_FED || m->in_mode[1] != IN_FED;
        if (m->hashing) m->hasher = std::thread(hasher_main, m);
        m->scanner = std::thread(scanner_main, m, in, r->aux->task_size,
                                 (r->aux->streams[0].opt.flag & MEM_F_SMARTPE) != 0);
    }
    /* The pipeline gets a main thread's stack: macOS gives other threads
     * 512 KiB. */
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, (size_t)8 << 20);
    const int prc = pthread_create(&m->pipe_thread, &attr, pipe_main, m);
    pthread_attr_destroy(&attr);
    if (prc != 0) fatal("cannot start the pipeline thread: %s", strerror(prc));
    main_loop(m);
    {
        std::lock_guard<std::mutex> lk(m->wmu);
        m->wstop = true;
    }
    m->wcv.notify_one();
    m->writer.join();
    close_inputs(m);   /* the pipeline, which reads them, has ended */
    m->ran_ok = true;
    return 0;
}

int close_output(mpi_t *m)
{
    const mpi_output_close_t result = mpi_output_close(m->own_out_fd ? m->out_fd : -1,
                                                       m->fsync_out && m->ran_ok, m->rank != 0);
    if (result.flush_error != 0)
        fprintf(stderr, "[E::mpi] flushing %s to storage failed: %s\n", out_name(m), strerror(result.flush_error));
    if (result.close_error != 0)
        fprintf(stderr, "[E::mpi] closing %s failed: %s\n", out_name(m), strerror(result.close_error));
    m->out_fd = -1;
    m->own_out_fd = false;
    return result.ok() ? 0 : 1;
}

/* Rank 0, replacing an existing output: drop the access ACL the temporary
 * file inherited from its directory's default ACL. Created owner-only, its
 * ACL mask grants a named user nothing; the chmod to the old file's mode
 * would set that mask from the group bits (Linux POSIX ACLs) and so give a
 * named user access the old file may not have given. The new file has the old
 * one's mode and none of its ACLs (as documented). A new output keeps what
 * it inherits, as a single process's would. False, having said why, when the
 * ACL is there and cannot be removed. Elsewhere the mode does not widen
 * inherited ACL entries, so there is nothing to drop. */
bool drop_inherited_acl(const mpi_t *m)
{
#ifdef __linux__
    if (!m->publish_replaces) return true;
    if (removexattr(m->tmp_path.c_str(), "system.posix_acl_access") == 0) return true;
    if (errno == ENODATA || errno == ENOTSUP || errno == EOPNOTSUPP) return true;   /* none, or no ACLs here */
    fprintf(stderr, "[E::mpi] cannot remove the ACL %s inherited from its directory: %s; leaving %s as it was\n",
            m->tmp_path.c_str(), strerror(errno), m->out_path.c_str());
    return false;
#else
    (void)m;
    return true;
#endif
}

/* Rank 0: wait for every other rank's T_CLOSED. */
void collect_closed(mpi_t *m)
{
    for (;;) {
        bool all = true;
        for (int k = 1; k < m->n_ranks; ++k) all = all && m->closed_seen[k];
        if (all) return;
        int flag = 0;
        MPI_Status st;
        MPI_Iprobe(MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM, &flag, &st);
        if (!flag) {
            usleep(1000);
            continue;
        }
        if (st.MPI_TAG != T_CLOSED) fatal("an unexpected message (tag %d) from rank %d at the end", st.MPI_TAG, st.MPI_SOURCE);
        on_message(m, st.MPI_SOURCE, st.MPI_TAG);
    }
}

/* BWA_MEM3_MPI_FSYNC=1: make the rename durable. The output is complete and
 * in place by now, so a failure is a warning, not a failed run. */
void fsync_dir_of(const std::string &path)
{
    const std::string dir = mpi_dir_of(path);
    const int fd = open(dir.c_str(), O_RDONLY);
    if (fd < 0 || fsync(fd) != 0)
        fprintf(stderr, "[W::mpi] could not flush directory %s after renaming the output into it: %s\n", dir.c_str(),
                strerror(errno));
    if (fd >= 0) close(fd);
}

int finish(void *ctx)
{
    mpi_t *m = (mpi_t *)ctx;
    int rc = 0;
    if (m->engine != NULL) {
        const int err = m->engine->close_stream();
        if (err != 0) {
            fprintf(stderr, "[E::mpi] closing the SAM text sink failed: %s\n", strerror(err));
            rc = 1;
        }
        delete m->engine;
        m->engine = NULL;
    }
    if (!m->ran_ok) {
        /* Something failed before or in run on this rank: end now (main_mem
         * returns 1 and mpi_mem_end ends the job). */
        cleanup_tmp_output();
        close_output(m);
        return 1;
    }
    rc |= close_output(m);
    if (m->rank != 0) {
        m_closed_t c;
        memset(&c, 0, sizeof(c));
        c.status = rc;
        c.batches = m->batches;
        c.direct = m->direct;
        c.via_root = m->via_root;
        c.max_fragment = m->max_fragment;
        MPI_Send(&c, sizeof(c), MPI_BYTE, 0, T_CLOSED, MPI_COMM);
        return rc;
    }
    collect_closed(m);
    m->closed[0].status = rc;
    m->closed[0].batches = m->batches;
    m->closed[0].direct = m->direct;
    m->closed[0].via_root = m->via_root;
    m->closed[0].max_fragment = m->max_fragment;
    for (int k = 1; k < m->n_ranks; ++k) {
        if (m->closed[k].status != 0) {
            fprintf(stderr, "[E::mpi] rank %d could not close its part of the output\n", k);
            rc = 1;
        }
    }
    if (m->out_kind == mpi_t::OUT_TEMP && rc == 0) {
        /* The size through a fresh open: on NFS, opening revalidates the
         * attributes, where stat() by name may answer from a cache that has
         * not seen the other hosts' writes. */
        struct stat st;
        /* Write-only, without O_TRUNC: the size needs no read permission. */
        const int sfd = open(m->tmp_path.c_str(), O_WRONLY | O_CLOEXEC);
        const bool sized = sfd >= 0 && fstat(sfd, &st) == 0;
        if (sfd >= 0) close(sfd);
        if (!sized || (uint64_t)st.st_size != m->coord->total_len()) {
            fprintf(stderr, "[E::mpi] %s is not the %" PRIu64 " bytes written to it\n", m->tmp_path.c_str(),
                    m->coord->total_len());
            rc = 1;
        } else if (!publish_group(m)) {
            rc = 1;
        } else if (!drop_inherited_acl(m)) {
            rc = 1;
        } else if (chmod(m->tmp_path.c_str(), m->publish_mode) != 0) {
            fprintf(stderr, "[E::mpi] setting the mode of %s failed: %s\n", m->tmp_path.c_str(), strerror(errno));
            rc = 1;
        } else if (rename(m->tmp_path.c_str(), m->out_path.c_str()) != 0) {
            fprintf(stderr, "[E::mpi] renaming %s to %s failed: %s\n", m->tmp_path.c_str(), m->out_path.c_str(),
                    strerror(errno));
            rc = 1;
        } else {
            mpi_tmp_disarm();   /* the file has its name: nothing to remove */
            if (m->fsync_out) fsync_dir_of(m->out_path);
        }
    }
    if (rc != 0) cleanup_tmp_output();
    if (bwa_verbose >= 3) {
        /* The scan's own time, without the waits for ranks to take its
         * batches: one thread per run reads and tokenizes every input, which
         * bounds how fast the ranks together can align. */
        fprintf(stderr, "[M::mpi] rank 0 scanned %" PRIu64 " reads in %" PRId64 " batches in %.2f s of reading (%.0f reads/s)\n",
                m->scan_reads, m->scan_batches, m->scan_secs,
                m->scan_secs > 0 ? (double)m->scan_reads / m->scan_secs : 0.0);
        fprintf(stderr, "[M::mpi] rank 0 sent %" PRIu64 " bytes of input text to the other ranks\n", m->input_sent);
        for (int k = 0; k < m->n_ranks; ++k) {
            fprintf(stderr, "[M::mpi] rank %d of %d aligned %" PRId64 " batches; wrote %" PRIu64
                            " bytes itself and %" PRIu64 " through rank 0\n",
                    k, m->n_ranks, m->closed[k].batches, m->closed[k].direct, m->closed[k].via_root);
            if (bwa_verbose >= 4)   // the largest piece sent to rank 0, for the regression
                fprintf(stderr, "[M::mpi] rank %d largest fragment %" PRIu64 " bytes\n", k, m->closed[k].max_fragment);
        }
    }
    return rc;
}

/* At the start, before the index is loaded: the settings that need no index
 * (dist_fingerprint_make_start), so a rank started wrongly is refused at
 * once. -1 on every rank when one differs. */
int check_start(mpi_t *m)
{
    dist_fingerprint_in_t in;
    in.version = PACKAGE_VERSION;
    in.argc = m->argc;
    in.argv = m->argv;
    in.environment = mpi_bwa_environment(environ);
    return compare_ranks(m, dist_fingerprint_make_start(in), 0) == 0 ? 0 : -1;
}

}  // namespace

int mpi_mem_begin(int *argc, char ***argv)
{
    int provided = 0;
    g_umask = umask(0);
    umask(g_umask);
    if (MPI_Init_thread(argc, argv, MPI_THREAD_FUNNELED, &provided) != MPI_SUCCESS) {
        fprintf(stderr, "[E::mpi] MPI_Init_thread failed\n");
        return 1;
    }
    mpi_t *m = new mpi_t;
    MPI_Comm_rank(MPI_COMM, &m->rank);
    MPI_Comm_size(MPI_COMM, &m->n_ranks);
    std::string size_var, size_val;
    if (m->n_ranks == 1 && mpi_launcher_size_above_one(environ, &size_var, &size_val)) {
        /* Every process of such a launch is a rank 0 of 1 and would write the
         * whole output by itself: stop each before it opens anything. */
        fprintf(stderr,
                "ERROR: the launcher started %s processes (%s=%s), but the MPI library sees this one alone: the "
                "launcher does not match the MPI library bwa-mem3.mpi was built with (`bwa-mem3.mpi version` names "
                "it); launch it with that library's mpirun or mpiexec\n",
                size_val.c_str(), size_var.c_str(), size_val.c_str());
        delete m;
        MPI_Finalize();
        return 1;
    }
    g_rank = m->rank;
    g_main_thread = pthread_self();
    g_initialized.store(1);
    atexit(on_exit_before_finalize);
    err_fatal_quick_cleanup(on_quick_exit);
    if (provided < MPI_THREAD_FUNNELED) {
        if (m->rank == 0) fprintf(stderr, "[E::mpi] this MPI library does not support MPI_THREAD_FUNNELED\n");
        abort_job(1);
    }
    m->argc = *argc;
    m->argv = (char **)calloc((size_t)*argc + 1, sizeof(char *));
    if (m->argv == NULL) fatal("out of memory");
    for (int i = 0; i < *argc; ++i) {
        m->argv[i] = strdup((*argv)[i]);
        if (m->argv[i] == NULL) fatal("out of memory");
    }
    if (m->rank != 0) capture_stderr(m->rank);
    install_signal_handlers();
    if (m->n_ranks > 1 && check_start(m) != 0) {
        /* Every rank knows, and rank 0 said why: end without MPI_Abort. */
        MPI_Finalize();
        g_finalized.store(1);
        return 1;
    }
    g_ops.ctx = m;
    g_ops.n_ranks = m->n_ranks;
    g_ops.rank = m->rank;
    g_ops.open_output = open_output;
    g_ops.header_done = header_done;
    g_ops.run = run;
    g_ops.finish = finish;
    g_mem_dist = &g_ops;
    return 0;
}

int mpi_mem_end(int rc)
{
    /* A mode main_mem refused on every rank (rank 0 said why). */
    if (g_mem_dist_refused) g_reported.store(1);
    if (rc != 0 && g_reported.load() == 0) {
        /* This rank's own failure: print it, and end every rank. */
        cleanup_tmp_output();   /* before the dump: a peer's report is replayed with it */
        if (g_rank != 0) dump_captured(true);
        abort_job(rc);
    }
    /* A success, or a failure every rank agreed on (a refusal, or an output
     * rank 0 could not open), which rank 0 has reported: every rank gets
     * here, so the job ends normally, with status rc. */
    if (g_rank != 0) dump_captured(false);
    MPI_Finalize();
    g_finalized.store(1);
    return rc;
}

void mpi_mem_print_library_version(FILE *fp)
{
    char buf[MPI_MAX_LIBRARY_VERSION_STRING];
    int len = 0;
    MPI_Get_library_version(buf, &len);
    if (len < 0) len = 0;
    if (len >= (int)sizeof(buf)) len = (int)sizeof(buf) - 1;
    buf[len] = '\0';
    char *nl = strchr(buf, '\n');
    if (nl != NULL) *nl = '\0';
    fprintf(fp, "MPI: %s\n", buf);
}
