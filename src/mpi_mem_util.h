/* src/mpi_mem_util.h -- the parts of the MPI driver (src/mpi_mem.cpp) that
 * need no MPI: which lines of a rank's stderr are printed, which variables
 * the ranks compare, the BWA_MEM3_MPI_* values, the temporary output name and
 * identity marker, the startup order of batch requests, the launcher's process
 * count, the spool of input bytes the scanner keeps and how each batch's range
 * is read (where a BGZF input's block map ends), the checksum of a BGZF range,
 * and the reopening of a BGZF input for readers of their own. Implemented in mpi_mem_util.cpp and the decoder-free mpi_tmp_util.cpp;
 * both are in libbwa.a so that the unit tests reach them (test/unit/test_mpi_mem_util.cpp);
 * only bwa-mem3.mpi calls them.
 */
#ifndef BWA_MPI_MEM_UTIL_H
#define BWA_MPI_MEM_UTIL_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <sys/stat.h>
#include <vector>

#include "bgzf_block_walk.h"
#include "gzip_index.h"
#include "read_source.h"

/* ---- A rank's stderr ----------------------------------------------------------
 * Ranks other than 0 keep their stderr and print only its error lines. The
 * functions here are async-signal-safe (they are called from signal
 * handlers). */

/* Whether the `n` bytes at `s` (one line, without its newline) are an error:
 * "[E::...", "ERROR...", "Error...", "error...", "FATAL...", "Fatal...", the
 * text of an abort, an uncaught exception or a failed assertion; and, when
 * `failing` (the rank is ending with a failure), err_fatal's "[<function>]
 * ..." (a name, no "::", so not "[M::" or "[W::", and not a "[0000]"
 * counter). Without `failing` that last shape is not an error: err_fatal
 * always ends the process, and a rank that finished prints such lines only as
 * warnings or statistics ("[dedup] ...", "[xbatch] ..."). */
bool mpi_error_line(const char *s, size_t n, bool failing);

/* Whether a line that follows an error line continues it (a hint on the next
 * line, as "ERROR! Unable to open the file" has): not empty, and not starting
 * with '[', '*' or a space-free "Executing". At most MPI_ERROR_CONTINUATION
 * such lines are printed after an error line. */
bool mpi_error_continuation(const char *s, size_t n);
constexpr int MPI_ERROR_CONTINUATION = 4;

/* Writes all `n` bytes at `p` to `fd`, continuing a short write and one
 * interrupted by a signal (EINTR); stops at any other error. */
void mpi_write_all(int fd, const char *p, size_t n);

/* Prints one line, `prefix` then the `n` bytes at `s` then a newline, to `fd`
 * as ONE write (continued only if the write is short), so another process
 * writing to the same stderr cannot land inside it: a "[rank 1] " prefix
 * written on its own let rank 0's line land after it and read as rank 1's.
 * The line is built in `buf` (`cap` bytes); a line that does not fit is cut
 * to fit, still with its newline. To a pipe or FIFO, POSIX makes the write
 * atomic only up to PIPE_BUF bytes (4096 on Linux, 512 on macOS): a longer
 * line is still one write, but the kernel may interleave another writer's
 * bytes into it. */
void mpi_put_line(int fd, const char *prefix, size_t prefix_len, const char *s, size_t n, char *buf, size_t cap);

/* Tests only: when set, called after each write(2) of mpi_write_all (so after
 * each piece of a line), so a test can write between the pieces as another
 * process would. NULL (the default) in production. */
extern void (*mpi_write_hook)(int fd, void *ctx);
extern void *mpi_write_hook_ctx;

/* ---- What the ranks compare ------------------------------------------------- */

/* The bwa-mem3 variables (BWA_MEM3_*, BWAMEM3_*, BWA3_*) among the NAME=VALUE
 * strings of `env` (an environ-style array, NULL-terminated), as NAME=VALUE:
 * a launcher need not forward them to other nodes, and some change what is
 * aligned. Not BWA_MEM3_MPI_*, which rank 0 reads and sends: gzip index
 * paths (BWA_MEM3_MPI_GZIP_INDEX1/2) are read on rank 0 only, and peers get
 * its validated restart metadata and dictionaries, not paths. Also
 * "POSIXLY_CORRECT", by name only, when it is set (to any value): it makes
 * getopt stop at the first operand, so the same argv can set different
 * options on two ranks. */
std::vector<std::string> mpi_bwa_environment(char *const *env);

/* Whether rank 0 may publish its temporary output with `mode` when the file
 * has group `have` and the output it replaces had group `want` (chown to it
 * failed, as for a user not in that group): yes when the groups match, or
 * when `mode` gives the group nothing it does not give everyone else;
 * otherwise the mode would grant a different group access the old output
 * gave only its own. */
bool mpi_publish_group_safe(unsigned want, unsigned have, unsigned mode);

/* ---- The launch ---------------------------------------------------------------- */

/* Whether the launcher says it started more than one process: the first of
 * PMI_SIZE (Hydra, the launcher of MPICH and Intel MPI), OMPI_COMM_WORLD_SIZE
 * (Open MPI) and MV2_COMM_WORLD_SIZE (an MPICH-derived library) among the
 * NAME=VALUE strings of `env` (environ-style, NULL-terminated) whose value is
 * a decimal number above 1, given in *name and *value. A missing, malformed, 0 or 1 value says
 * nothing. When MPI sees one rank but this is true, the launcher and the MPI
 * library do not match, and each process would run the whole job alone. */
bool mpi_launcher_size_above_one(char *const *env, std::string *name, std::string *value);

/* ---- BWA_MEM3_MPI_* ---------------------------------------------------------- */

/* The value of a BWA_MEM3_MPI_* setting `value` (getenv; NULL or empty gives
 * `dflt`): a decimal integer in [lo, hi], and when `pow2` a power of two.
 * Returns 0 with *out set, or -1 with *out = dflt when the value is malformed
 * (the caller warns). */
int mpi_knob_value(const char *value, long long lo, long long hi, long long dflt, bool pow2, long long *out);

/* The index in `choices` (n of them) of a BWA_MEM3_MPI_* setting `value`
 * (getenv) that names one: NULL or empty gives 0 (the first, the default).
 * Returns 0 with *out set, or -1 with *out = 0 for any other name (the caller
 * warns). */
int mpi_knob_choice(const char *value, const char *const *choices, int n, int *out);

/* ---- Inputs ---------------------------------------------------------------------- */

/* Open `fn`, a direct input, on a rank other than 0 (into *fd, -1 when the
 * open fails; the caller closes it) and check it: "" when it is a regular
 * file of `size` bytes, left with a blocking descriptor, else why not. The
 * open does not block on a FIFO (which is reported as not a regular file). */
std::string mpi_open_direct(const char *fn, uint64_t size, int *fd);

/* ---- The output ----------------------------------------------------------------- */

/* The directory of `path`: "." for a bare name, "/" for "/name". */
std::string mpi_dir_of(const std::string &path);

/* BWA_MEM3_MPI_FSYNC=1 on output descriptor `fd` at close: fsync a regular
 * file, skip a confirmed non-regular one (a pipe, a terminal, a FIFO or a
 * device has nothing to flush, and fsync fails on some: a pipe on Linux and
 * macOS, a terminal on Linux). 0, or the errno of the fsync or of
 * the fstat that could not tell the file's type (a failed check is not a
 * licence to skip the flush). */
int mpi_out_fsync(int fd);

/* Tests only: the fsync mpi_out_fsync calls (fsync by default), so a test can
 * count the calls and make one fail. */
extern int (*mpi_fsync_fn)(int fd);

/* Close an owned output descriptor (negative: none), optionally flushing it
 * first. Always attempt close after a failed flush; never retry close. A peer
 * disarms temporary cleanup only when both operations succeed; rank 0 keeps
 * it armed until publication. The caller forgets its writer descriptor even
 * on error; the separately retained cleanup descriptor stays valid. */
struct mpi_output_close_t {
    int flush_error = 0, close_error = 0;
    bool ok() const { return flush_error == 0 && close_error == 0; }
};
mpi_output_close_t mpi_output_close(int fd, bool flush, bool peer);

/* Tests only: the close mpi_output_close calls (close by default). */
extern int (*mpi_close_fn)(int fd);

/* Point standard error at `fd`, keeping the old one: 0, with a descriptor of
 * the old standard error in *saved; or the errno of the dup or dup2 that
 * failed, with standard error as it was and no descriptor left open by the
 * call (`fd` stays open either way). */
int mpi_redirect_stderr(int fd, int *saved);

struct mpi_output_cookie_t { unsigned char bytes[32]; };

/* The temporary name of output `out`: `out` + ".mpi-tmp.<pid>.<nonce>",
 * with all 256 nonce bits in hex. Generate a fresh nonce per run with
 * mpi_output_cookie_generate, retain it for the compact fallback, and share
 * the resulting name with every rank. false when the last component exceeds
 * `name_max` (0: unknown), or the whole exceeds `path_max` - 1. */
bool mpi_tmp_name(const std::string &out, long pid, const mpi_output_cookie_t &nonce,
                  long name_max, size_t path_max, std::string *tmp);

/* Try mpi_tmp_name first, then "bwa-mem3.mpi-tmp.<pid>.<nonce>" in the
 * same directory. false when neither fits. The same nonce is used in both.
 * Creation must still use O_EXCL: a name that fits need not be available. */
bool mpi_output_tmp_name(const std::string &out, long pid, const mpi_output_cookie_t &nonce,
                         long name_max, size_t path_max, std::string *tmp);

/* ---- Shared-output identity -------------------------------------------------------
 * Whether every peer's output descriptor is rank 0's temporary file. A fresh
 * marker detects accidental same-name/different-file setups; it does not
 * authenticate hostile nodes. Only rank 0 writes the marker (and flushes it);
 * peers check it through the descriptor they keep, before any of them writes.
 * The marker must stay until all have checked.
 *
 * Results: 0, a positive errno from the system, or one of these, which have
 * no errno text: the descriptor is not a regular file, or it does not hold
 * this run's marker (another file of the same name, or not visible yet). */
enum { MPI_ID_NOT_REGULAR = -1, MPI_ID_MISMATCH = -2 };
/* Where a peer's check stopped: opening the path, its file type, the marker. */
enum { MPI_ID_PHASE_OPEN = 1, MPI_ID_PHASE_TYPE = 2, MPI_ID_PHASE_MARKER = 3 };

/* 0 for a regular file, MPI_ID_NOT_REGULAR, or fstat's errno. */
int mpi_regular_fd(int fd);

/* A peer's descriptor for `path`: opened read-write, not following a link
 * and not becoming a controlling terminal; a path that is missing (ENOENT,
 * ESTALE) is retried every `poll_s` seconds for up to `wait_s`; any other
 * error is returned at once. 0 with *fd open and *phase 0. Otherwise *phase
 * is MPI_ID_PHASE_OPEN (the open failed, ELOOP for a link; *fd is -1) or
 * MPI_ID_PHASE_TYPE (not a regular file, or fstat failed; *fd stays open for
 * the caller to close), and the result says why. */
int mpi_output_peer_open(const char *path, double wait_s, double poll_s, int *fd, int *phase);

/* Tests only: when set, called after each attempt of mpi_output_peer_open or
 * mpi_output_cookie_await that will be retried, before the wait, so a test can
 * make the fixture appear only once the first attempt has failed. NULL (the
 * default) in production. */
extern void (*mpi_retry_hook)(void *ctx);
extern void *mpi_retry_hook_ctx;

/* A fresh marker from `entropy` (getentropy's contract), or from
 * /dev/urandom when that fails: 0 or the device's errno.
 * mpi_output_cookie_generate uses the system's getentropy. */
int mpi_output_cookie_generate_from(mpi_output_cookie_t *cookie, int (*entropy)(void *buf, size_t len));
int mpi_output_cookie_generate(mpi_output_cookie_t *cookie);
int mpi_output_cookie_write(int fd, const mpi_output_cookie_t &cookie);  /* pwrite at 0; offset unchanged */
/* Read the marker through `fd`: 0, MPI_ID_NOT_REGULAR, MPI_ID_MISMATCH, or
 * the read's errno. While what is read may be the marker not yet visible
 * (its first bytes, if any, then zeros or the end of the file), as on a
 * network file system that caches the file's size and pages, retry every
 * `poll_s` seconds for up to `wait_s` (0: read once). Before each retry a fresh
 * open of `path` makes such a client revalidate the file; it must be the
 * same file (device and inode) as `fd`, or the result is MPI_ID_MISMATCH at
 * once. Other bytes are another file: MPI_ID_MISMATCH without waiting. */
int mpi_output_cookie_await(int fd, const char *path, const mpi_output_cookie_t &cookie, double wait_s,
                            double poll_s);

/* What mpi_tmp_remove_if_same and mpi_tmp_remove return when they unlinked
 * the file (negative, so no errno, EPERM's 1 included, can be taken for it). */
constexpr int MPI_TMP_REMOVED = -1;

/* Check that `path` names the file open on `fd` (same device and inode),
 * then unlink it. This is NOT an atomic compare-and-unlink: replacement
 * between stat and unlink is not protected against. Cooperating runs use
 * fresh unpredictable names rather than reselecting a previous run's name.
 * MPI_TMP_REMOVED when it unlinked the file; 0 when there was nothing to do
 * (`path` empty, `fd` negative, the file already gone, or another file at
 * that name); otherwise the errno of the failed fstat, stat or unlink. errno
 * is preserved. Only fstat, stat and unlink: safe in a signal handler and in
 * an exit handler. */
int mpi_tmp_remove_if_same(const char *path, int fd);

/* ---- Removing the temporary output on a failure ----------------------------------
 * A rank that may remove rank 0's temporary output when the run fails holds
 * the right to, from mpi_tmp_arm to mpi_tmp_disarm: rank 0 from creating the
 * file until it is renamed to its name, a peer from verifying that it shares
 * the file until its own flush and close of it succeeded (a failed one leaves
 * it armed, so its failure removes the file even when rank 0 cannot). The
 * right is a descriptor of its own of that file: it prevents inode reuse,
 * and the identity check rejects a replacement already present at stat.
 * Each run's 256-bit random nonce (normal and compact names alike) makes
 * name reuse by cooperating jobs negligibly likely, including equal PIDs
 * on different hosts. stat + unlink is not atomic and does not defend
 * against arbitrary external renames/replacements of a known path. One file
 * per process. All entropy and name construction precede arming; removal
 * allocates nothing, takes no locks, and performs no waits. */

/* Arm: remember `path` and a descriptor of its own (close-on-exec) of the file
 * open on `fd`, which the caller may close. 0, ENAMETOOLONG when the path does
 * not fit, or the errno of the failed dup (then not armed). Not for a signal
 * handler. */
int mpi_tmp_arm(const char *path, int fd);

/* Give up the right (the file was renamed to its name, or this peer's part of
 * it is closed): nothing for mpi_tmp_remove to do. Not for a signal handler. */
void mpi_tmp_disarm(void);

/* On a failure: when armed, disarm, check identity and then unlink the path
 * (mpi_tmp_remove_if_same, non-atomically); its result, or 0 when not armed. A failure
 * (a positive errno) leaves the file, and its name in mpi_tmp_path for the
 * caller to report. Safe in a signal handler and an exit handler, and at most
 * once per arming: a second call, or one racing it, finds nothing to do. */
int mpi_tmp_remove(void);

/* The path last armed ("" before any), which a failed mpi_tmp_remove left. */
const char *mpi_tmp_path(void);

/* Why a peer could not verify the shared output file, for rank 0's warning:
 * plain words for the MPI_ID_* results and a refused link, the system's text
 * (after what failed) for any other errno. */
std::string mpi_identity_reason(int phase, int rc);

/* ---- Startup request admission ---------------------------------------------------
 * Forward each rank's first request before any repeat. The driver calls answered
 * for every CA_ASSIGN/CA_NO_MORE; after startup it does nothing. Callback and state are
 * main-thread-only. After startup, requests go straight through to the callback;
 * the coordinator then owns pending/no-more validation as usual. */
class mpi_startup_requests {
public:
    typedef void (*forward_t)(void *ctx, int rank);
    void init(size_t n_ranks);
    bool active() const { return n_first_ < states_.size(); }
    /* NULL on success (forwarded or deferred), otherwise a static diagnostic.
     * At most one deferred request per rank; init reserves all queue storage. */
    const char *request(int rank, forward_t forward, void *ctx);
    void answered(int rank, bool no_more);
private:
    enum { UNSEEN, ANSWERED, PENDING, NO_MORE };
    std::vector<char> states_;
    size_t n_first_ = 0;
    std::vector<int> deferred_;
};

/* ---- The scanner's spool ----------------------------------------------------------
 * The bytes of one input the scanner has read and not yet handed out: every
 * byte the reader reads is appended, and each batch's range is taken off the
 * front, as batch ranges tile the input. The held bytes start at buf + head:
 * a take copies only its batch and advances head, and an append moves the
 * held bytes to the front only when it needs the room, so many small batches
 * out of one large read do not copy the rest of the read each time. */
struct mpi_spool_t {
    char *buf = NULL;
    size_t head = 0;     /* the held bytes are buf[head, head + len) */
    size_t len = 0, cap = 0;
    uint64_t base = 0;   /* input offset of buf[head] */
};

/* Append `n` bytes. 0, or ENOMEM. */
int mpi_spool_append(mpi_spool_t *s, const void *p, size_t n);

/* Take the bytes [ubeg, uend) off the front into *out (malloc'd, the caller
 * frees it; NULL for an empty range). 0; -1 when the range is not the next
 * bytes held (ubeg is not the spool's base, or it ends past them); ENOMEM. */
int mpi_spool_take(mpi_spool_t *s, uint64_t ubeg, uint64_t uend, char **out);

/* Drop the bytes [ubeg, uend) off the front, as mpi_spool_take would take
 * them, without copying them: allocates nothing. 0; -1 when the range is not
 * the next bytes held. */
int mpi_spool_discard(mpi_spool_t *s, uint64_t ubeg, uint64_t uend);

/* Free what the spool holds. */
void mpi_spool_free(mpi_spool_t *s);

/* ---- How a batch's range of an input is read ----------------------------------- */

/* Fed: rank 0 sends the text. Plain: the rank preads [ubeg, uend) itself.
 * BGZF: the rank opens a reader at block `coff` and skips `skip` bytes.
 * Indexed gzip: the rank restarts raw deflate at compressed offset `coff`
 * (a checkpoint at decompressed offset ubeg - skip) with the member prefix
 * (member_bytes, member_crc32), residual `bits`, and dictionary_length
 * dictionary bytes that travel separately, after this entry. The gzip fields,
 * `pad` and `reserved` are 0 for every other mode. */
enum mpi_in_how_t { MPI_IN_FED = 0, MPI_IN_PLAIN = 1, MPI_IN_BGZF = 2, MPI_IN_GZIP = 3 };
struct mpi_in_entry_t {
    int32_t how;
    int32_t pad;
    uint64_t coff;
    uint64_t skip;
    uint64_t member_bytes;
    uint32_t member_crc32;
    uint32_t dictionary_length;
    uint32_t bits;
    uint32_t reserved;
};

/* NULL when entry `e` is well formed for the batch range [ubeg, uend) of an
 * input of `compressed` bytes (and, for MPI_IN_GZIP, `uncompressed`
 * decompressed bytes), else what is wrong. A rank checks this before it
 * receives the entry's dictionary (dictionary_length bytes into a
 * GZIP_INDEX_WINDOW buffer: the length must equal min(member_bytes,
 * GZIP_INDEX_WINDOW)) or opens a source. */
const char *mpi_in_entry_error(const mpi_in_entry_t &e, uint64_t ubeg, uint64_t uend, uint64_t compressed,
                               uint64_t uncompressed);

/* ---- The scanner's view of one input -----------------------------------------------
 * Rank 0's scanner reads every input once. Of a fed input it holds every byte
 * until its batch is handed out; of a direct one it holds none, only counting
 * the bytes so that each batch's range can be checked. A direct BGZF input is
 * read directly as far as its block map goes (the blocks bgzf_block_walk takes
 * as BGZF blocks); from where the map ends, if the reader still reads on (a
 * gzip member that is not a BGZF block, from which the reader's gzip decoder
 * takes the rest of the stream), its bytes
 * are held and the batches that start there are fed. A batch that starts
 * before that point and ends past it is still read directly: the rank's reader
 * reads on past it as the scanner's does. */
struct mpi_input_spool_t {
    bgzf_walk_t *walk = NULL;   /* direct BGZF: the block map (borrowed), kept ahead of the bytes read */
    const gzip_index_t *gzip = NULL;  /* direct indexed gzip: the checkpoint table (borrowed) */
    /* Input offsets from keep_from on are held (held.base is then keep_from):
     * 0 for a fed input, UINT64_MAX for a direct one, and for direct BGZF where
     * its block map ends once the walk finds that. */
    uint64_t keep_from = 0;
    mpi_spool_t held;
    uint64_t base = 0;          /* input offset of the next batch's first byte */
    uint64_t end = 0;           /* input offset after the last byte read */
};

/* Where a direct BGZF input's block map ends. */
struct mpi_walk_stop_t {
    uint64_t text_offset = 0;   /* in the decompressed text: keep_from */
    uint64_t file_offset = 0;   /* of the member the walk did not take */
    const char *why = NULL;     /* bgzf_walk_state's static reason */
};

/* Account for the `n` bytes at `p` that the reader just returned (input
 * offsets [end, end + n)): walk a direct BGZF input's blocks past them, hold
 * what is at or past keep_from. Returns 0; 1 when this call found where the
 * block map ends (*stop filled, keep_from set there); -1 with *err on an error:
 * no memory, a failed read of the block headers, or a reader that read past
 * the end of a block map that ends with the file. */
int mpi_input_spool_add(mpi_input_spool_t *s, const void *p, size_t n, mpi_walk_stop_t *stop, std::string *err);

/* The next batch's range [ubeg, uend) (batch ranges tile the input): 0 with
 * *in saying how it is read and *out its text when fed (malloc'd, NULL for an
 * empty range or a direct one); -1 with *err when the range is not the next
 * one read, the held bytes are not where they should be, no BGZF block or
 * gzip checkpoint holds its start, or on no memory. For an indexed gzip input
 * (s->gzip), *point (required then) gets the checkpoint copied from the
 * index, whose metadata *in repeats. */
int mpi_input_spool_take(mpi_input_spool_t *s, uint64_t ubeg, uint64_t uend, mpi_in_entry_t *in, char **out,
                         std::string *err, gzip_checkpoint_t *point = NULL);

/* Free the held bytes (not the walk). */
void mpi_input_spool_free(mpi_input_spool_t *s);

/* The CRC-32 of one segment's decompressed bytes, read through read_source as
 * a rank serves its batch (bytes only: no record-head check). 0, or -1 (the
 * source printed why). */
int mpi_crc_segment(const rs_segment_t &seg, uint32_t *crc);

/* The CRC-32 of the `len` decompressed bytes that follow the first `skip` of
 * the stream read from BGZF block `coff` of `fd`, which must have an open file
 * description of its own (its offset is moved). 0, or -1 (the source printed
 * why). */
int mpi_crc_bgzf_range(int fd, uint64_t coff, uint64_t skip, uint64_t len, uint32_t *crc);

/* Open `path` again for a reader of its own, where the scanner reads it through
 * `scanner_fd` (whose fstat is `st`, and which has read past offset 0): the
 * new descriptor must name the same regular file (device and inode) and have
 * an open file description of its own, so that moving its offset cannot move
 * the scanner's. Reopening /dev/stdin or /dev/fd/N gives a description shared
 * with the scanner's on macOS and BSD, so a new description is checked by its
 * offset: 0, while the scanner's is past the header it has read. The
 * descriptor is made blocking. Returns it, or -1 with *why (static) when the
 * input must be fed instead. */
int mpi_reopen_independent(const char *path, int scanner_fd, const struct stat *st, const char **why);

#endif
