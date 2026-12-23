/* src/mpi_mem_util.cpp -- see mpi_mem_util.h. */
#include "mpi_mem_util.h"

#include <cctype>
#include <cinttypes>
#include <climits>
#include <cstdarg>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sys/stat.h>
#include <fcntl.h>
#include <time.h>
#include <unistd.h>
/* getentropy: <sys/random.h> on macOS and on glibc 2.25 or later, which is
 * where it exists (system_entropy reports ENOSYS on older glibc). */
#if defined(__APPLE__)
#include <sys/random.h>
#elif defined(__GLIBC__)
#if __GLIBC_PREREQ(2, 25)
#include <sys/random.h>
#endif
#endif

#include "gzip_index.h"
#include "rescue_env.h"
#include "io_utils.h"
#include "read_source.h"

#include <libdeflate.h>

namespace {

bool starts(const char *s, size_t n, const char *p)
{
    const size_t k = strlen(p);
    return n >= k && memcmp(s, p, k) == 0;
}

bool contains(const char *s, size_t n, const char *p)
{
    const size_t k = strlen(p);
    for (size_t i = 0; i + k <= n; ++i)
        if (memcmp(s + i, p, k) == 0) return true;
    return false;
}

}  // namespace

bool mpi_error_line(const char *s, size_t n, bool failing)
{
    if (starts(s, n, "[E::") || starts(s, n, "ERROR") || starts(s, n, "Error") || starts(s, n, "error") ||
        starts(s, n, "FATAL") || starts(s, n, "Fatal"))
        return true;
    if (failing && n > 2 && s[0] == '[' && (isalpha((unsigned char)s[1]) || s[1] == '_')) {
        size_t j = 1;
        while (j < n && (isalnum((unsigned char)s[j]) || s[j] == '_')) ++j;
        if (j + 1 < n && s[j] == ']' && s[j + 1] == ' ') return true;
    }
    return contains(s, n, "Abort!") || contains(s, n, "terminate called") || contains(s, n, "Assertion");
}

bool mpi_error_continuation(const char *s, size_t n)
{
    return n > 0 && s[0] != '[' && s[0] != '*' && !starts(s, n, "Executing");
}

void (*mpi_write_hook)(int fd, void *ctx) = NULL;
void *mpi_write_hook_ctx = NULL;

void mpi_write_all(int fd, const char *p, size_t n)
{
    while (n > 0) {
        const ssize_t w = write(fd, p, n);
        if (w < 0 && errno == EINTR) continue;
        if (w <= 0) return;
        if (mpi_write_hook != NULL) mpi_write_hook(fd, mpi_write_hook_ctx);
        p += w;
        n -= (size_t)w;
    }
}

void mpi_put_line(int fd, const char *prefix, size_t prefix_len, const char *s, size_t n, char *buf, size_t cap)
{
    if (cap == 0) return;
    size_t len = prefix_len < cap - 1 ? prefix_len : cap - 1;
    memcpy(buf, prefix, len);
    const size_t take = n < cap - 1 - len ? n : cap - 1 - len;
    memcpy(buf + len, s, take);
    len += take;
    buf[len++] = '\n';
    mpi_write_all(fd, buf, len);
}

std::vector<std::string> mpi_bwa_environment(char *const *env)
{
    std::vector<std::string> out;
    for (char *const *e = env; e != NULL && *e != NULL; ++e) {
        const char *v = *e;
        if (strncmp(v, "BWA_MEM3_MPI_", 13) == 0) continue;
        if (strncmp(v, "BWA_MEM3_", 9) == 0 || strncmp(v, "BWAMEM3_", 8) == 0 || strncmp(v, "BWA3_", 5) == 0)
            out.emplace_back(v);
        else if (strncmp(v, "POSIXLY_CORRECT=", 16) == 0)
            out.emplace_back("POSIXLY_CORRECT");   // its presence, not its value, changes parsing
    }
    return out;
}

bool mpi_publish_group_safe(unsigned want, unsigned have, unsigned mode)
{
    if (want == have) return true;
    const unsigned group = (mode >> 3) & 7, other = mode & 7;
    return (group & ~other) == 0;
}

bool mpi_launcher_size_above_one(char *const *env, std::string *name, std::string *value)
{
    static const char *const vars[] = {"PMI_SIZE", "OMPI_COMM_WORLD_SIZE", "MV2_COMM_WORLD_SIZE"};
    for (const char *var : vars) {
        const size_t len = strlen(var);
        for (char *const *e = env; e != NULL && *e != NULL; ++e) {
            if (strncmp(*e, var, len) != 0 || (*e)[len] != '=') continue;
            const char *v = *e + len + 1;
            /* A plain decimal number, at most 9 digits: anything else says nothing. */
            size_t n = 0;
            while (v[n] >= '0' && v[n] <= '9') ++n;
            if (n == 0 || n > 9 || v[n] != '\0') break;
            if (strtol(v, NULL, 10) > 1) {
                *name = var;
                *value = v;
                return true;
            }
            break;
        }
    }
    return false;
}

int mpi_knob_value(const char *value, long long lo, long long hi, long long dflt, bool pow2, long long *out)
{
    bool bad = false;
    const long long v = bwa3_env_int_strict(value, lo, hi, dflt, &bad);
    if (bad || (pow2 && v > 0 && (v & (v - 1)) != 0)) {
        *out = dflt;
        return -1;
    }
    *out = v;
    return 0;
}

int mpi_knob_choice(const char *value, const char *const *choices, int n, int *out)
{
    *out = 0;
    if (value == NULL || *value == '\0') return 0;
    for (int k = 0; k < n; ++k) {
        if (strcmp(value, choices[k]) == 0) {
            *out = k;
            return 0;
        }
    }
    return -1;
}

std::string mpi_open_direct(const char *fn, uint64_t size, int *fd)
{
    /* O_NONBLOCK: the path may be a FIFO here, whose open would wait for a
     * writer (it is rejected below as not a regular file). */
    *fd = open(fn, O_RDONLY | O_NONBLOCK | O_CLOEXEC);
    struct stat st;
    if (*fd < 0 || fstat(*fd, &st) != 0) return strerror(errno);
    if (!S_ISREG(st.st_mode)) return "not a regular file here";
    if ((uint64_t)st.st_size != size) {
        char b[96];
        snprintf(b, sizeof(b), "%" PRIu64 " bytes here, %" PRIu64 " on rank 0", (uint64_t)st.st_size, size);
        return b;
    }
    /* Read as rank 0 reads, through a blocking descriptor. */
    const int fl = fcntl(*fd, F_GETFL);
    if (fl < 0 || fcntl(*fd, F_SETFL, fl & ~O_NONBLOCK) != 0)
        return std::string("cannot make its descriptor blocking: ") + strerror(errno);
    return "";
}

int (*mpi_fsync_fn)(int fd) = fsync;

int mpi_out_fsync(int fd)
{
    const int regular = mpi_regular_fd(fd);
    if (regular == MPI_ID_NOT_REGULAR) return 0;
    if (regular != 0) return regular;
    return mpi_fsync_fn(fd) == 0 ? 0 : errno;
}

int mpi_redirect_stderr(int fd, int *saved)
{
    const int old = dup(STDERR_FILENO);
    if (old < 0) return errno;
    fflush(stderr);
    if (dup2(fd, STDERR_FILENO) < 0) {
        const int err = errno;
        close(old);
        return err;
    }
    *saved = old;
    return 0;
}

void (*mpi_retry_hook)(void *ctx) = NULL;
void *mpi_retry_hook_ctx = NULL;

namespace {

void sleep_s(double s)
{
    if (s > 0) usleep((useconds_t)(s * 1e6));
}

double monotonic_s()
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + (double)t.tv_nsec / 1e9;
}

/* One read of the marker. *retry: the bytes may simply not be visible yet,
 * as opposed to another file's bytes: whatever was read is the start of the
 * marker, followed only by zeros or the end of the file (a client that has
 * part of the marker's page, or none of it). */
int cookie_read(int fd, const mpi_output_cookie_t &cookie, bool *retry)
{
    *retry = false;
    const int regular = mpi_regular_fd(fd);
    if (regular != 0) return regular;
    mpi_output_cookie_t got = {};   /* bytes past the end of the file stay 0 */
    const bool whole = pread_all(fd, got.bytes, sizeof(got.bytes), 0);
    if (!whole && errno != 0) return errno;
    /* Only a whole marker verifies: a short file's missing bytes read as 0
     * here, and a marker may end in 0. */
    if (whole && memcmp(got.bytes, cookie.bytes, sizeof(got.bytes)) == 0) return 0;
    size_t k = 0;
    while (k < sizeof(got.bytes) && got.bytes[k] == cookie.bytes[k]) ++k;
    *retry = true;
    for (; k < sizeof(got.bytes); ++k) *retry = *retry && got.bytes[k] == 0;
    return MPI_ID_MISMATCH;
}

/* Fill `buf` from /dev/urandom: 0 or errno. */
int urandom_bytes(unsigned char *buf, size_t len)
{
    const int fd = open("/dev/urandom", O_RDONLY | O_CLOEXEC);
    if (fd < 0) return errno;
    size_t n = 0;
    int err = 0;
    while (n < len) {
        const ssize_t got = read(fd, buf + n, len - n);
        if (got < 0 && errno == EINTR) continue;
        if (got <= 0) { err = got < 0 ? errno : EIO; break; }
        n += (size_t)got;
    }
    if (close(fd) != 0 && err == 0) err = errno;
    return err;
}

/* getentropy(3), or ENOSYS where the C library has none (glibc before
 * 2.25, as in older packaging sysroots). */
int system_entropy(void *buf, size_t len)
{
#if defined(__GLIBC__)
#if !__GLIBC_PREREQ(2, 25)
#define MPI_NO_GETENTROPY 1
#endif
#endif
#if defined(MPI_NO_GETENTROPY)
    (void)buf;
    (void)len;
    errno = ENOSYS;
    return -1;
#else
    return getentropy(buf, len);
#endif
}

}  // namespace

int mpi_regular_fd(int fd)
{
    struct stat st;
    if (fstat(fd, &st) != 0) return errno;
    return S_ISREG(st.st_mode) ? 0 : MPI_ID_NOT_REGULAR;
}

int mpi_output_peer_open(const char *path, double wait_s, double poll_s, int *fd, int *phase)
{
    const double t0 = monotonic_s();
    for (;;) {
        *fd = open(path, O_RDWR | O_NONBLOCK | O_CLOEXEC | O_NOFOLLOW | O_NOCTTY);
        if (*fd >= 0) break;
        const int err = errno;
        if ((err != ENOENT && err != ESTALE) || monotonic_s() - t0 >= wait_s) {
            *phase = MPI_ID_PHASE_OPEN;
            return err;
        }
        if (mpi_retry_hook != NULL) mpi_retry_hook(mpi_retry_hook_ctx);
        sleep_s(poll_s);
    }
    const int regular = mpi_regular_fd(*fd);
    *phase = regular == 0 ? 0 : MPI_ID_PHASE_TYPE;
    return regular;
}

int mpi_output_cookie_generate_from(mpi_output_cookie_t *cookie, int (*entropy)(void *buf, size_t len))
{
    /* An old kernel (ENOSYS) or a seccomp filter (EPERM) can refuse the
     * system call; the device then serves on every platform. */
    if (entropy(cookie->bytes, sizeof(cookie->bytes)) == 0) return 0;
    return urandom_bytes(cookie->bytes, sizeof(cookie->bytes));
}

int mpi_output_cookie_generate(mpi_output_cookie_t *cookie)
{
    return mpi_output_cookie_generate_from(cookie, system_entropy);
}

int mpi_output_cookie_write(int fd, const mpi_output_cookie_t &cookie)
{
    const int err = pwrite_all_status(fd, cookie.bytes, sizeof(cookie.bytes), 0);
    return err < 0 ? EIO : err;
}

int (*mpi_close_fn)(int fd) = close;

mpi_output_close_t mpi_output_close(int fd, bool flush, bool peer)
{
    mpi_output_close_t result;
    if (fd >= 0) {
        if (flush) result.flush_error = mpi_out_fsync(fd);
        if (mpi_close_fn(fd) != 0) result.close_error = errno;
    }
    if (peer && result.ok()) mpi_tmp_disarm();
    return result;
}

int mpi_output_cookie_await(int fd, const char *path, const mpi_output_cookie_t &cookie, double wait_s,
                            double poll_s)
{
    const double t0 = monotonic_s();
    struct stat mine;
    if (fstat(fd, &mine) != 0) return errno;
    for (;;) {
        bool retry = false;
        const int rc = cookie_read(fd, cookie, &retry);
        if (rc != MPI_ID_MISMATCH || !retry || monotonic_s() - t0 >= wait_s) return rc;
        if (mpi_retry_hook != NULL) mpi_retry_hook(mpi_retry_hook_ctx);
        sleep_s(poll_s);
        /* Close-to-open: opening the path makes a caching client fetch the
         * file's current size before the next read through `fd`. */
        const int fresh = open(path, O_RDONLY | O_NONBLOCK | O_CLOEXEC | O_NOFOLLOW | O_NOCTTY);
        if (fresh < 0) continue;   /* not visible here yet; read again */
        struct stat now;
        const bool same = fstat(fresh, &now) == 0 && now.st_dev == mine.st_dev && now.st_ino == mine.st_ino;
        close(fresh);
        if (!same) return MPI_ID_MISMATCH;
    }
}

std::string mpi_identity_reason(int phase, int rc)
{
    if (rc == MPI_ID_NOT_REGULAR) return "not a regular file";
    if (rc == MPI_ID_MISMATCH) return "a different file with the same name, or not yet visible";
    if (phase == MPI_ID_PHASE_OPEN && rc == ELOOP) return "the path is a symbolic link";   /* O_NOFOLLOW */
    const char *what = phase == MPI_ID_PHASE_OPEN ? "cannot open it" :
                       phase == MPI_ID_PHASE_TYPE ? "cannot check its type" : "cannot read the marker";
    return std::string(what) + ": " + strerror(rc);
}

void mpi_startup_requests::init(size_t n_ranks)
{
    states_.assign(n_ranks, UNSEEN);
    n_first_ = 0;
    deferred_.clear();
    deferred_.reserve(n_ranks);
}

const char *mpi_startup_requests::request(int rank, forward_t forward, void *ctx)
{
    if (rank < 0 || (size_t)rank >= states_.size()) return "asked for a batch with an invalid rank";
    if (!active()) {
        forward(ctx, rank);
        return NULL;
    }
    const char state = states_[rank];
    if (state == PENDING) return "asked for a batch while its last request was pending";
    if (state == NO_MORE) return "asked for a batch after it was told there are no more";
    states_[rank] = PENDING;
    if (state == ANSWERED) {
        deferred_.push_back(rank);
        return NULL;
    }
    ++n_first_;
    forward(ctx, rank);
    if (!active()) {
        for (int deferred : deferred_) forward(ctx, deferred);
        deferred_.clear();
    }
    return NULL;
}

void mpi_startup_requests::answered(int rank, bool no_more)
{
    if (active()) states_[rank] = no_more ? NO_MORE : ANSWERED;
}

int mpi_spool_append(mpi_spool_t *s, const void *p, size_t n)
{
    if (s->head + s->len + n > s->cap) {
        /* Move the held bytes to the front first; grow only if that is not
         * room enough. */
        if (s->head > 0) {
            if (s->len > 0) memmove(s->buf, s->buf + s->head, s->len);
            s->head = 0;
        }
        if (s->len + n > s->cap) {
            size_t c = s->cap > 0 ? s->cap : (size_t)1 << 20;
            while (c < s->len + n) c *= 2;
            char *b = (char *)realloc(s->buf, c);
            if (b == NULL) return ENOMEM;
            s->buf = b;
            s->cap = c;
        }
    }
    if (n > 0) memcpy(s->buf + s->head + s->len, p, n);
    s->len += n;
    return 0;
}

int mpi_spool_take(mpi_spool_t *s, uint64_t ubeg, uint64_t uend, char **out)
{
    *out = NULL;
    if (ubeg != s->base || uend < ubeg || uend - ubeg > s->len) return -1;
    const size_t n = (size_t)(uend - ubeg);
    if (n == 0) return 0;
    char *taken = (char *)malloc(n);
    if (taken == NULL) return ENOMEM;
    memcpy(taken, s->buf + s->head, n);
    (void)mpi_spool_discard(s, ubeg, uend);   // checked above
    *out = taken;
    return 0;
}

int mpi_spool_discard(mpi_spool_t *s, uint64_t ubeg, uint64_t uend)
{
    if (ubeg != s->base || uend < ubeg || uend - ubeg > s->len) return -1;
    const size_t n = (size_t)(uend - ubeg);
    s->head += n;
    s->len -= n;
    if (s->len == 0) s->head = 0;
    s->base = uend;
    return 0;
}

void mpi_spool_free(mpi_spool_t *s)
{
    free(s->buf);
    s->buf = NULL;
    s->head = s->len = s->cap = 0;
}

/* ---- The scanner's view of one input ------------------------------------------- */

static std::string fmt_err(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
static std::string fmt_err(const char *fmt, ...)
{
    char b[512];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(b, sizeof(b), fmt, ap);
    va_end(ap);
    return b;
}

int mpi_input_spool_add(mpi_input_spool_t *s, const void *p, size_t n, mpi_walk_stop_t *stop, std::string *err)
{
    if (n == 0) return 0;
    const uint64_t at = s->end;
    s->end += (uint64_t)n;
    int found = 0;
    if (s->walk != NULL && s->keep_from == UINT64_MAX) {
        /* Walk every block that starts at or before the last byte just read,
         * so where the map ends is known before a byte past it is handed out. */
        const uint64_t upto = s->end - 1;
        if (bgzf_walk_to(s->walk, upto) != 0) {
            *err = std::string("reading its BGZF block headers failed: ") + bgzf_walk_error(s->walk);
            return -1;
        }
        uint64_t u = 0, c = 0;
        const char *why = NULL;
        const bgzf_walk_state_t st = bgzf_walk_state(s->walk, &u, &c, &why);
        if (st == BGZF_WALK_EOF && u <= upto) {
            *err = fmt_err("the reader read past the end of its BGZF block map (%llu bytes of text): the file "
                           "changed while it was read, or the block map disagrees with the reader",
                           (unsigned long long)u);
            return -1;
        }
        if (st == BGZF_WALK_STOP) {
            /* Every earlier call walked all its bytes, so u is at or past `at`. */
            s->keep_from = u;
            s->held.base = u;   /* nothing was held: keep_from was UINT64_MAX */
            stop->text_offset = u;
            stop->file_offset = c;
            stop->why = why;
            found = 1;
        }
    }
    if (s->end <= s->keep_from) return found;   /* counted only */
    const uint64_t from = at > s->keep_from ? at : s->keep_from;
    if (mpi_spool_append(&s->held, (const char *)p + (from - at), (size_t)(s->end - from)) != 0) {
        *err = fmt_err("out of memory reading the input (%zu bytes held)", s->held.len);
        return -1;
    }
    return found;
}

int mpi_input_spool_take(mpi_input_spool_t *s, uint64_t ubeg, uint64_t uend, mpi_in_entry_t *in, char **out,
                         std::string *err, gzip_checkpoint_t *point)
{
    *out = NULL;
    memset(in, 0, sizeof(*in));
    if (ubeg != s->base || uend < ubeg || uend > s->end) {
        *err = fmt_err("batch range [%llu, %llu) is not within the %llu bytes read from %llu",
                       (unsigned long long)ubeg, (unsigned long long)uend,
                       (unsigned long long)(s->end - s->base), (unsigned long long)s->base);
        return -1;
    }
    s->base = uend;
    if (ubeg >= s->keep_from) {
        in->how = MPI_IN_FED;
        const int rc = mpi_spool_take(&s->held, ubeg, uend, out);
        if (rc == ENOMEM) *err = "out of memory reading the input";
        else if (rc != 0)
            *err = fmt_err("the fed batch [%llu, %llu) is not the next %zu bytes held from %llu",
                           (unsigned long long)ubeg, (unsigned long long)uend, s->held.len,
                           (unsigned long long)s->held.base);
        return rc == 0 ? 0 : -1;
    }
    if (uend > s->keep_from) {   /* direct BGZF, reading on past the block map: drop what it covers */
        if (mpi_spool_discard(&s->held, s->held.base, uend) != 0) {
            *err = "the held bytes do not start where its BGZF block map ends";
            return -1;
        }
    }
    if (s->gzip != NULL) {
        if (point == NULL || uend > gzip_index_uncompressed_size(s->gzip) || gzip_index_find(s->gzip, ubeg, point) != 0) {
            *err = fmt_err("no gzip checkpoint for its batch range [%llu, %llu)", (unsigned long long)ubeg,
                           (unsigned long long)uend);
            return -1;
        }
        in->how = MPI_IN_GZIP;
        in->coff = point->compressed_offset;
        in->skip = ubeg - point->uncompressed_offset;
        in->member_bytes = point->member_bytes;
        in->member_crc32 = point->member_crc32;
        in->dictionary_length = point->dictionary_length;
        in->bits = point->bits;
        return 0;
    }
    if (s->walk == NULL) {
        in->how = MPI_IN_PLAIN;
        return 0;
    }
    in->how = MPI_IN_BGZF;
    const int rc = bgzf_walk_locate(s->walk, ubeg, &in->coff, &in->skip);
    if (rc != 0) {
        *err = fmt_err("no BGZF block to start reading byte %llu of its text at: %s", (unsigned long long)ubeg,
                       rc < 0 ? bgzf_walk_error(s->walk) : "its block map ends before it");
        return -1;
    }
    return 0;
}

void mpi_input_spool_free(mpi_input_spool_t *s)
{
    mpi_spool_free(&s->held);
}

namespace {
struct one_segment_t {
    rs_segment_t seg;
    bool given;
};
int give_one_segment(void *ctx, rs_segment_t *out)
{
    one_segment_t *o = static_cast<one_segment_t *>(ctx);
    if (o->given) {
        out->kind = RS_SEG_END;
        return 0;
    }
    *out = o->seg;
    o->given = true;
    return 0;
}
}  // namespace

int mpi_crc_bgzf_range(int fd, uint64_t coff, uint64_t skip, uint64_t len, uint32_t *crc)
{
    if (len > SIZE_MAX) return -1;
    rs_segment_t seg;
    memset(&seg, 0, sizeof(seg));
    seg.kind = RS_SEG_FILE_BGZF;
    seg.fd = fd;
    seg.offset = coff;
    seg.skip = skip;
    seg.len = (size_t)len;
    return mpi_crc_segment(seg, crc);
}

int mpi_crc_segment(const rs_segment_t &seg, uint32_t *crc)
{
    one_segment_t one;
    memset(&one, 0, sizeof(one));
    one.seg = seg;
    one.seg.input_start = 1;   /* bytes only: no record-head check */
    read_source_t *source = read_source_new(give_one_segment, &one);
    std::vector<unsigned char> buf((size_t)1 << 20);
    uint32_t c = 0;
    int got, rc = 0;
    while ((got = read_source_read(source, buf.data(), (int)buf.size())) != 0) {
        if (got == FR_SRC_BREAK) continue;
        if (got < 0) {
            rc = -1;
            break;
        }
        c = libdeflate_crc32(c, buf.data(), (size_t)got);
    }
    read_source_free(source);
    if (rc == 0) *crc = c;
    return rc;
}

int mpi_reopen_independent(const char *path, int scanner_fd, const struct stat *st, const char **why)
{
    const int f = open(path, O_RDONLY | O_NONBLOCK | O_CLOEXEC);
    struct stat again;
    if (f < 0 || fstat(f, &again) != 0 || !S_ISREG(again.st_mode) || again.st_dev != st->st_dev ||
        again.st_ino != st->st_ino) {
        if (f >= 0) close(f);
        *why = "its path no longer names the file opened";
        return -1;
    }
    const off_t scanner_at = lseek(scanner_fd, 0, SEEK_CUR);
    if (scanner_at <= 0) {
        close(f);
        *why = "its reader's position in it cannot be read";
        return -1;
    }
    if (lseek(f, 0, SEEK_CUR) != 0) {   /* the scanner's own open file description */
        close(f);
        *why = "its path opens the descriptor the input was read through, not the file (as /dev/stdin may)";
        return -1;
    }
    const int fl = fcntl(f, F_GETFL);
    if (fl < 0 || fcntl(f, F_SETFL, fl & ~O_NONBLOCK) != 0) {
        close(f);
        *why = "its descriptor cannot be made blocking";
        return -1;
    }
    return f;
}

const char *mpi_in_entry_error(const mpi_in_entry_t &e, uint64_t ubeg, uint64_t uend, uint64_t compressed,
                               uint64_t uncompressed)
{
    if (e.how < MPI_IN_FED || e.how > MPI_IN_GZIP) return "an unknown input mode";
    if (e.pad != 0 || e.reserved != 0) return "nonzero reserved input metadata";
    if (e.how != MPI_IN_GZIP) {
        if (e.member_bytes != 0 || e.member_crc32 != 0 || e.dictionary_length != 0 || e.bits != 0)
            return "gzip restart metadata for another input mode";
        return NULL;
    }
    if (uend < ubeg || uend > uncompressed || uend - ubeg > SIZE_MAX) return "an indexed gzip range outside the input";
    if (e.skip > ubeg || e.coff == 0 || e.coff >= compressed || e.bits > 7) return "an invalid indexed gzip restart";
    const uint64_t at = ubeg - e.skip;
    const uint32_t dictionary = e.member_bytes < GZIP_INDEX_WINDOW ? (uint32_t)e.member_bytes : GZIP_INDEX_WINDOW;
    if (e.member_bytes > at || e.dictionary_length != dictionary ||
        (e.member_bytes == 0 && (e.member_crc32 != 0 || e.bits != 0)))
        return "an invalid indexed gzip dictionary or member prefix";
    return NULL;
}
