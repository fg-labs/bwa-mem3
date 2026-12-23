// test/unit/test_mpi_mem_util.cpp
//
// The MPI driver's MPI-free parts (src/mpi_mem_util.h): which lines of a
// rank's stderr are printed, which variables the ranks compare, the
// BWA_MEM3_MPI_* values, the launcher's process count, the temporary output
// name and identity marker, the startup order of batch requests, the batch
// entry a rank receives, and the scanner's spool.

#include "doctest/doctest.h"
#include "../../src/mpi_mem_util.h"
#include "../../src/gzip_index.h"
#include "temp_dir.h"

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <dirent.h>
#include <fcntl.h>
#include <signal.h>
#include <functional>
#include <string>
#include <vector>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

namespace {

bool err(const std::string &s, bool failing) { return mpi_error_line(s.data(), s.size(), failing); }
bool cont(const std::string &s) { return mpi_error_continuation(s.data(), s.size()); }
void note_request(void *ctx, int rank) { static_cast<std::vector<int> *>(ctx)->push_back(rank); }
// Scratch files go under $TMPDIR, or /tmp: never into the source checkout.
// Production polls every 50 ms; tests poll every millisecond to stay fast.
const double POLL_S = 0.001;
// The longest a case lets the code wait. A retry that is expected happens on
// the first poll (the fixture appears from the retry hook), and an error that
// must not be retried is checked by counting retries, not by timing, so a
// regression fails within this bound instead of stalling the suite.
const double WAIT_S = 0.05;
std::string scratch_dir()
{
    const char *dir = getenv("TMPDIR");
    return dir != NULL && *dir != '\0' ? dir : "/tmp";
}
double now_s()
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + (double)t.tv_nsec / 1e9;
}
// Runs `f` after the first failed attempt of mpi_output_peer_open or
// mpi_output_cookie_await, and never again: the fixture appears only once the
// code under test has seen it missing, so code that checks once fails.
struct after_first_retry {
    std::function<void()> f;
    int calls = 0;
    explicit after_first_retry(std::function<void()> fn) : f(std::move(fn))
    {
        mpi_retry_hook = [](void *ctx) {
            auto *self = static_cast<after_first_retry *>(ctx);
            if (self->calls++ == 0) self->f();
        };
        mpi_retry_hook_ctx = this;
    }
    ~after_first_retry()
    {
        mpi_retry_hook = NULL;
        mpi_retry_hook_ctx = NULL;
    }
};
// One read of the marker: mpi_output_cookie_await with no time to wait.
int read_once(int fd, const mpi_output_cookie_t &cookie) { return mpi_output_cookie_await(fd, "", cookie, 0.0, POLL_S); }
int failing_errno = ENOSYS, failing_calls = 0;
int failing_entropy(void *, size_t)
{
    ++failing_calls;
    errno = failing_errno;
    return -1;
}
// Write a fixture file: true when it was written whole.
bool put(const std::string &path, const void *data, size_t n)
{
    const int fd = open(path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
    if (fd < 0) return false;
    const bool ok = write(fd, data, n) == (ssize_t)n;
    return close(fd) == 0 && ok;
}


// A bitwise CRC-32 (zlib's): an oracle independent of the library's.
uint32_t crc32_ref(const unsigned char *p, size_t n)
{
    uint32_t c = 0xffffffffu;
    for (size_t i = 0; i < n; ++i) {
        c ^= p[i];
        for (int k = 0; k < 8; ++k) c = (c >> 1) ^ (0xedb88320u & (0u - (c & 1u)));
    }
    return ~c;
}

// A BGZF file written block by block (stored deflate), recording each block's
// file and text offsets. flags_extra adds header flags to a block's FLG.
struct bgzf_file_t {
    std::string file, text;
    std::vector<uint64_t> coff, uoff;
    void block(const std::string &t, unsigned flags_extra = 0)
    {
        coff.push_back(file.size());
        uoff.push_back(text.size());
        const size_t n = t.size();
        std::string cdata;
        cdata += (char)0x01;   // final, stored
        cdata += (char)(n & 0xff);
        cdata += (char)((n >> 8) & 0xff);
        cdata += (char)(~n & 0xff);
        cdata += (char)((~n >> 8) & 0xff);
        cdata += t;
        const size_t bsize = 12 + 6 + cdata.size() + 8 - 1;
        const unsigned char head[] = {0x1f, 0x8b, 0x08, (unsigned char)(0x04 | flags_extra), 0, 0, 0, 0, 0, 0xff,
                                      6, 0, 'B', 'C', 2, 0, (unsigned char)(bsize & 0xff),
                                      (unsigned char)(bsize >> 8)};
        file.append((const char *)head, sizeof(head));
        file += cdata;
        const uint32_t crc = crc32_ref((const unsigned char *)t.data(), n);
        for (int k = 0; k < 4; ++k) file += (char)((crc >> (8 * k)) & 0xff);
        for (int k = 0; k < 4; ++k) file += (char)((n >> (8 * k)) & 0xff);
        text += t;
    }
};

std::string text_of(size_t n, char seed)
{
    std::string t(n, 'A');
    for (size_t i = 0; i < n; ++i) t[i] = "ACGT\n"[(i * 7 + (size_t)seed) % 5];
    return t;
}

// A descriptor closed when the case ends, however it ends (a failed REQUIRE
// included).
struct owned_fd_t {
    int fd;
    explicit owned_fd_t(int f) : fd(f) {}
    ~owned_fd_t()
    {
        if (fd >= 0) close(fd);
    }
    owned_fd_t(const owned_fd_t &) = delete;
    owned_fd_t &operator=(const owned_fd_t &) = delete;
};

// The file `name` in `dir` (which removes it when the case ends), holding
// `bytes`, open for reading.
int temp_fd(const bwa_tests::TempDir &dir, const std::string &name, const std::string &bytes)
{
    dir.write(name, bytes);
    const int fd = open(dir.file(name).c_str(), O_RDONLY | O_CLOEXEC);
    REQUIRE(fd >= 0);
    return fd;
}
}  // namespace

TEST_SUITE("unit/mpi_mem_util")
{

namespace {
// A descriptor closed however the case ends (a failed REQUIRE included).
struct scoped_fd {
    int fd;
    explicit scoped_fd(int f = -1) : fd(f) {}
    ~scoped_fd() { reset(); }
    scoped_fd(const scoped_fd &) = delete;
    scoped_fd &operator=(const scoped_fd &) = delete;
    void reset(int f = -1)
    {
        if (fd >= 0) close(fd);
        fd = f;
    }
    operator int() const { return fd; }
};
// Both ends of a pipe, closed however the case ends.
struct scoped_pipe {
    scoped_fd r, w;
    bool open()
    {
        int p[2];
        if (pipe(p) != 0) return false;
        r.reset(p[0]);
        w.reset(p[1]);
        return true;
    }
};
// Children reaped however the case ends; one still running is killed first.
// A child the case reaped itself is set to -1.
struct scoped_children {
    std::vector<pid_t> pids;
    ~scoped_children()
    {
        for (pid_t p : pids) {
            if (p <= 0) continue;
            int st = 0;
            if (waitpid(p, &st, WNOHANG) == 0) {
                kill(p, SIGKILL);
                waitpid(p, &st, 0);
            }
        }
    }
};
// A directory removed however the case ends: its write permission restored,
// its entries removed, then the directory (TempDir removes only its own
// entries, not a directory's).
struct scoped_dir {
    std::string path;
    ~scoped_dir()
    {
        chmod(path.c_str(), 0700);
        if (DIR *d = opendir(path.c_str())) {
            while (struct dirent *e = readdir(d)) {
                const std::string n = e->d_name;
                if (n != "." && n != "..") unlink((path + "/" + n).c_str());
            }
            closedir(d);
        }
        rmdir(path.c_str());
    }
};
}  // namespace

TEST_CASE("mpi_mem_util: error lines, failing or not") {
    for (const char *s : {"[E::bwa_idx_load] fail", "ERROR! Unable to open the file: x.bwt", "Error: can't open x",
                          "error while reading", "FATAL: x", "Fatal: x", "x.cpp:12: f: Assertion `a' failed.",
                          "terminate called after throwing an instance of 'std::bad_alloc'", "[x] Abort!"}) {
        CAPTURE(s);
        CHECK(err(s, true));
        CHECK(err(s, false));
    }
    // err_fatal's "[<function>] ..." ends the process: an error only when the
    // rank is failing. A finished rank prints that shape only as a warning or
    // a statistic.
    for (const char *s : {"[bseq_read_fast] malformed FASTQ record", "[main_mem] fail to open file `x'.",
                          "[dedup] mode '2' was removed; using 'auto'", "[xbatch] align item 3"}) {
        CAPTURE(s);
        CHECK(err(s, true));
        CHECK_FALSE(err(s, false));
    }
    for (const char *s : {"[M::mem_process_seqs] Processed 10 reads", "[W::mpi] x", "[0000] 12 reads", "[] x",
                          "[name]x", "Executing in AVX2 mode!!", "* Entering FMI_search", "", "["}) {
        CAPTURE(s);
        CHECK_FALSE(err(s, true));
        CHECK_FALSE(err(s, false));
    }
}

TEST_CASE("mpi_mem_util: the lines that continue an error line") {
    CHECK(cont("The index may be incomplete. Copy the complete index again"));
    CHECK(cont("This may be a --meth-only index"));
    CHECK(cont("  at line 3"));
    CHECK_FALSE(cont(""));
    CHECK_FALSE(cont("[M::mem_process_seqs] Processed 10 reads"));
    CHECK_FALSE(cont("* Entering FMI_search"));
    CHECK_FALSE(cont("Executing in AVX2 mode!!"));
    CHECK(MPI_ERROR_CONTINUATION > 0);
}

namespace {

// Everything readable from `fd` until end of file.
std::string drain(int fd) {
    std::string all;
    char b[4096];
    for (;;) {
        const ssize_t got = read(fd, b, sizeof(b));
        if (got < 0 && errno == EINTR) continue;
        if (got <= 0) break;
        all.append(b, (size_t)got);
    }
    return all;
}

std::vector<std::string> split_lines(const std::string &all) {
    std::vector<std::string> lines;
    size_t start = 0;
    for (size_t i = 0; i < all.size(); ++i) {
        if (all[i] != '\n') continue;
        lines.push_back(all.substr(start, i - start));
        start = i + 1;
    }
    if (start < all.size()) lines.push_back(all.substr(start));   // an unterminated tail
    return lines;
}

// Rank 0's line, written straight to the pipe after each write of a printed
// line, as rank 0 printing at the same moment would land.
const char INTRUDER[] = "ERROR: rank 0's own line\n";
struct intruder_t { int calls = 0; };
void intrude(int fd, void *ctx) {
    ++static_cast<intruder_t *>(ctx)->calls;
    const ssize_t w = write(fd, INTRUDER, sizeof(INTRUDER) - 1);
    (void)w;
}

}  // namespace

TEST_CASE("mpi_mem_util: a printed line is one write, so another writer cannot land inside it") {
    scoped_pipe fds;
    REQUIRE(fds.open());
    intruder_t in;
    mpi_write_hook = intrude;
    mpi_write_hook_ctx = &in;
    char buf[256];
    const std::string texts[] = {"[E::x] first", "ERROR: second", "a hint after it"};
    for (const std::string &t : texts) mpi_put_line(fds.w, "[rank 1] ", 9, t.data(), t.size(), buf, sizeof(buf));
    mpi_write_hook = NULL;
    mpi_write_hook_ctx = NULL;
    fds.w.reset();
    const std::vector<std::string> lines = split_lines(drain(fds.r));
    CHECK(in.calls == 3);   // one write per line
    REQUIRE(lines.size() == 6);
    for (size_t i = 0; i < 3; ++i) {
        CHECK(lines[2 * i] == "[rank 1] " + texts[i]);
        CHECK(lines[2 * i + 1] == "ERROR: rank 0's own line");
    }
}

TEST_CASE("mpi_mem_util: a printed line longer than the buffer is cut, and keeps its newline") {
    scoped_pipe fds;
    REQUIRE(fds.open());
    char buf[16];
    const std::string t(40, 'x');
    mpi_put_line(fds.w, "[rank 2] ", 9, t.data(), t.size(), buf, sizeof(buf));
    mpi_put_line(fds.w, "[rank 2] ", 9, "", 0, buf, sizeof(buf));
    fds.w.reset();
    const std::string all = drain(fds.r);
    CHECK(all == "[rank 2] xxxxxx\n[rank 2] \n");
}

TEST_CASE("mpi_mem_util: two processes printing to one pipe never split each other's lines") {
    // Declared before the pipe, so a failed fork closes the parent's ends
    // (unblocking a child writing to it) before the children are reaped.
    scoped_children kids;
    scoped_pipe fds;
    REQUIRE(fds.open());
    const int N = 300;
    for (int k = 0; k < 2; ++k) {
        const pid_t kid = fork();
        REQUIRE(kid >= 0);
        if (kid == 0) {
            close(fds.r);
            char prefix[16], buf[256];
            const std::string t(100, (char)('a' + k));
            snprintf(prefix, sizeof(prefix), "[rank %d] ", k + 1);
            for (int i = 0; i < N; ++i) mpi_put_line(fds.w, prefix, strlen(prefix), t.data(), t.size(), buf, sizeof(buf));
            _exit(0);
        }
        kids.pids.push_back(kid);
    }
    fds.w.reset();
    const std::vector<std::string> lines = split_lines(drain(fds.r));
    for (pid_t &kid : kids.pids) {
        int st = 0;
        REQUIRE(waitpid(kid, &st, 0) == kid);
        kid = -1;
        CHECK((WIFEXITED(st) && WEXITSTATUS(st) == 0));
    }
    const std::string a = "[rank 1] " + std::string(100, 'a'), b = "[rank 2] " + std::string(100, 'b');
    int na = 0, nb = 0, other = 0;
    for (const std::string &l : lines) {
        if (l == a) ++na;
        else if (l == b) ++nb;
        else ++other;
    }
    CHECK(na == N);
    CHECK(nb == N);
    CHECK(other == 0);
}

TEST_CASE("mpi_mem_util: the bwa-mem3 variables the ranks compare") {
    std::vector<std::string> vars = {"PATH=/bin", "BWA_MEM3_CHUNK_CAP=1", "BWAMEM3_FORCE_TIER=avx2", "BWA3_X=",
                                     "BWA_MEM3_MPI_WINDOW=3", "BWA_MEM3_MPI_GZIP_INDEX1=only.gzi",
                                     "BWA_MEM3=x", "BWA3", "XBWA3_Y=1", "bwa3_z=1"};
    std::vector<char *> env;
    for (std::string &v : vars) env.push_back(&v[0]);
    env.push_back(NULL);
    const std::vector<std::string> got = mpi_bwa_environment(env.data());
    const std::vector<std::string> want = {"BWA_MEM3_CHUNK_CAP=1", "BWAMEM3_FORCE_TIER=avx2", "BWA3_X="};
    CHECK(got == want);
    CHECK(mpi_bwa_environment(NULL).empty());
    // POSIXLY_CORRECT by name, whatever its value (getopt reads only that it
    // is set), so a rank with it and one without differ; not a prefix match.
    for (const char *value : {"POSIXLY_CORRECT=", "POSIXLY_CORRECT=1"}) {
        std::vector<std::string> with = {"PATH=/bin", value, "POSIXLY_CORRECTX=1", "BWA3_X="};
        std::vector<char *> e;
        for (std::string &v : with) e.push_back(&v[0]);
        e.push_back(NULL);
        CHECK(mpi_bwa_environment(e.data()) == std::vector<std::string>{"POSIXLY_CORRECT", "BWA3_X="});
    }
}

TEST_CASE("mpi_mem_util: publishing under another group only when the mode gives that group nothing extra") {
    CHECK(mpi_publish_group_safe(100, 100, 0640));   // the old group kept
    CHECK(mpi_publish_group_safe(100, 200, 0600));   // the group gets nothing
    CHECK(mpi_publish_group_safe(100, 200, 0644));   // nothing everyone else lacks
    CHECK(mpi_publish_group_safe(100, 200, 0666));
    CHECK(!mpi_publish_group_safe(100, 200, 0640));  // read for the new group only
    CHECK(!mpi_publish_group_safe(100, 200, 0660));
    CHECK(!mpi_publish_group_safe(100, 200, 0664));  // write for the new group only
    CHECK(!mpi_publish_group_safe(100, 200, 0610));
}

TEST_CASE("mpi_mem_util: a launcher that says it started more than one process") {
    auto check = [](std::vector<const char *> vars, bool want, const char *want_name, const char *want_value) {
        std::vector<char *> env;
        for (const char *v : vars) env.push_back(const_cast<char *>(v));
        env.push_back(NULL);
        std::string name = "unset", value = "unset";
        CAPTURE(vars.size());
        CHECK(mpi_launcher_size_above_one(env.data(), &name, &value) == want);
        CHECK(name == want_name);
        CHECK(value == want_value);
    };
    check({"PMI_SIZE=2"}, true, "PMI_SIZE", "2");
    check({"HOME=/x", "OMPI_COMM_WORLD_SIZE=16"}, true, "OMPI_COMM_WORLD_SIZE", "16");
    check({"MV2_COMM_WORLD_SIZE=3"}, true, "MV2_COMM_WORLD_SIZE", "3");
    // PMI_SIZE is looked at first, whatever the order of the environment.
    check({"OMPI_COMM_WORLD_SIZE=4", "PMI_SIZE=2"}, true, "PMI_SIZE", "2");
    // One process, or nothing a launcher set: no claim.
    check({}, false, "unset", "unset");
    check({"PMI_SIZE=1", "OMPI_COMM_WORLD_SIZE=1"}, false, "unset", "unset");
    check({"PMI_SIZE=0"}, false, "unset", "unset");
    // Malformed values say nothing, and do not hide a later variable.
    for (const char *bad : {"PMI_SIZE=", "PMI_SIZE=2x", "PMI_SIZE=-2", "PMI_SIZE= 2", "PMI_SIZE=1234567890"}) {
        CAPTURE(bad);
        check({bad}, false, "unset", "unset");
        check({bad, "OMPI_COMM_WORLD_SIZE=2"}, true, "OMPI_COMM_WORLD_SIZE", "2");
    }
    // Only the exact name: a longer one, or a local size, is not the world size.
    check({"PMI_SIZE_X=2", "XPMI_SIZE=2", "PMI_LOCAL_SIZE=2", "SLURM_NTASKS=4"}, false, "unset", "unset");
    // A NULL environment says nothing.
    std::string name, value;
    CHECK_FALSE(mpi_launcher_size_above_one(NULL, &name, &value));
}

TEST_CASE("mpi_mem_util: BWA_MEM3_MPI_* values") {
    long long v = 0;
    CHECK(mpi_knob_value(NULL, 65536, 1 << 26, 1 << 20, true, &v) == 0);
    CHECK(v == 1 << 20);
    CHECK(mpi_knob_value("", 65536, 1 << 26, 1 << 20, true, &v) == 0);
    CHECK(v == 1 << 20);
    CHECK(mpi_knob_value("65536", 65536, 1 << 26, 1 << 20, true, &v) == 0);
    CHECK(v == 65536);
    // In range but not a power of two; out of range; malformed.
    for (const char *bad : {"100000", "1000", "134217728", "64k", "-65536", " 65536", "0x10000"}) {
        CAPTURE(bad);
        v = 0;
        CHECK(mpi_knob_value(bad, 65536, 1 << 26, 1 << 20, true, &v) == -1);
        CHECK(v == 1 << 20);
    }
    CHECK(mpi_knob_value("3", 1, 1 << 20, 0, false, &v) == 0);
    CHECK(v == 3);
    CHECK(mpi_knob_value("0", 1, 1 << 20, 0, false, &v) == -1);
    CHECK(mpi_knob_value("2", 0, 1, 0, false, &v) == -1);
    CHECK(v == 0);
}

TEST_CASE("mpi_mem_util: BWA_MEM3_MPI_INPUT names one of its choices") {
    static const char *const modes[] = {"auto", "fed"};
    int k = -1;
    CHECK(mpi_knob_choice(NULL, modes, 2, &k) == 0);
    CHECK(k == 0);
    CHECK(mpi_knob_choice("", modes, 2, &k) == 0);
    CHECK(k == 0);
    CHECK(mpi_knob_choice("auto", modes, 2, &k) == 0);
    CHECK(k == 0);
    CHECK(mpi_knob_choice("fed", modes, 2, &k) == 0);
    CHECK(k == 1);
    // Exact names only: case, spaces, prefixes and other words are not choices.
    for (const char *bad : {"FED", "fed ", " fed", "fe", "feed", "direct", "1"}) {
        CAPTURE(bad);
        k = -1;
        CHECK(mpi_knob_choice(bad, modes, 2, &k) == -1);
        CHECK(k == 0);
    }
}

TEST_CASE("mpi_mem_util: a direct input is a regular file of rank 0's size, read through a blocking descriptor") {
    bwa_tests::TempDir dir("mpi-direct");
    const std::string plain = dir.file("r1.fq");
    {
        const int w = open(plain.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0600);
        REQUIRE(w >= 0);
        REQUIRE(write(w, "@r\nACGT\n+\nIIII\n", 16) == 16);
        close(w);
    }
    int fd = -1;
    CHECK(mpi_open_direct(plain.c_str(), 16, &fd) == "");
    REQUIRE(fd >= 0);
    const int fl = fcntl(fd, F_GETFL);
    CHECK(fl >= 0);
    CHECK((fl & O_NONBLOCK) == 0);   // opened nonblocking, then made blocking
    close(fd);

    fd = -1;
    CHECK(mpi_open_direct(plain.c_str(), 17, &fd) == "16 bytes here, 17 on rank 0");
    if (fd >= 0) close(fd);

    fd = -1;
    CHECK(mpi_open_direct(dir.file("absent.fq").c_str(), 16, &fd) == strerror(ENOENT));
    CHECK(fd < 0);

    // A FIFO with no writer: the open returns at once, and it is refused.
    // Run in a child under a deadline, so an open that waits for a writer
    // fails the case instead of hanging it (adding a writer would hide that).
    const std::string fifo = dir.file("fifo.fq");
    REQUIRE(mkfifo(fifo.c_str(), 0600) == 0);
    {
        scoped_children kids;
        const pid_t child = fork();
        REQUIRE(child >= 0);
        if (child == 0) {
            int cfd = -1;
            const bool refused = mpi_open_direct(fifo.c_str(), 16, &cfd) == "not a regular file here";
            _exit(refused ? 0 : 1);   // the process exit closes cfd
        }
        kids.pids.push_back(child);
        int st = 0;
        pid_t done = 0;
        for (int i = 0; i < 500 && (done = waitpid(child, &st, WNOHANG)) == 0; ++i) usleep(10000);
        CHECK_MESSAGE(done == child, "the open of a writerless FIFO waited for a writer");
        if (done == child) {
            kids.pids[0] = -1;
            CHECK(WIFEXITED(st));
            CHECK(WEXITSTATUS(st) == 0);
        }
    }

    // A directory is not a regular file either.
    fd = -1;
    CHECK(mpi_open_direct(dir.path().c_str(), 16, &fd) == "not a regular file here");
    if (fd >= 0) close(fd);
}

TEST_CASE("mpi_mem_util: the output's directory and temporary name") {
    CHECK(mpi_dir_of("out.sam") == ".");
    CHECK(mpi_dir_of("/out.sam") == "/");
    CHECK(mpi_dir_of("a/b/out.sam") == "a/b");
    CHECK(mpi_dir_of("/a/out.sam") == "/a");
    const mpi_output_cookie_t nonce = {};
    const std::string suffix = "." + std::string(64, '0');
    std::string t;
    REQUIRE(mpi_tmp_name("a/out.sam", 123, nonce, 255, 4096, &t));
    CHECK(t == "a/out.sam.mpi-tmp.123" + suffix);
    // A last component a single process accepts, which the suffix pushes past
    // NAME_MAX; and a path past PATH_MAX.
    const std::string longname(250, 'n');
    t = "unchanged";
    CHECK_FALSE(mpi_tmp_name("dir/" + longname, 12345, nonce, 255, 4096, &t));
    CHECK(t == "unchanged");
    CHECK(mpi_tmp_name("dir/" + longname, 12345, nonce, 0, 4096, &t));   // no NAME_MAX known
    CHECK_FALSE(mpi_tmp_name(std::string(4090, 'p'), 1, nonce, 255, 4096, &t));
    CHECK(mpi_tmp_name(std::string(200, 'd') + "/" + longname.substr(0, 170), 1, nonce, 255, 4096, &t));
    REQUIRE(mpi_output_tmp_name("dir/out.sam", 12345, nonce, 255, 4096, &t));
    CHECK(t == "dir/out.sam.mpi-tmp.12345" + suffix);
    REQUIRE(mpi_output_tmp_name("dir/" + longname, 12345, nonce, 255, 4096, &t));
    CHECK(t == "dir/bwa-mem3.mpi-tmp.12345" + suffix);
    t = "unchanged";
    CHECK_FALSE(mpi_output_tmp_name("dir/x", 12345, nonce, 10, 4096, &t));
    CHECK(t == "unchanged");
    CHECK_FALSE(mpi_output_tmp_name(std::string(4090, 'd') + "/x", 12345, nonce, 255, 4096, &t));
    CHECK(t == "unchanged");
    // Pin the full token, not just uniqueness that fewer entropy bits could pass.
    mpi_output_cookie_t pattern;
    for (size_t k = 0; k < sizeof(pattern.bytes); ++k) pattern.bytes[k] = (unsigned char)(0x80 + k);
    for (const std::string &out : {std::string("dir/out.sam"), "dir/" + longname}) {
        REQUIRE(mpi_output_tmp_name(out, 12345, pattern, 255, 4096, &t));
        CHECK(t.substr(t.size() - 64) == "808182838485868788898a8b8c8d8e8f909192939495969798999a9b9c9d9e9f");
    }
}

TEST_CASE("mpi_mem_util: different runs with the same output and PID do not reuse temporary names") {
    for (const std::string &out : {std::string("dir/out.sam"), "dir/" + std::string(250, 'n')}) {
        INFO(out);
        mpi_output_cookie_t nonce, next_nonce;
        REQUIRE(mpi_output_cookie_generate(&nonce) == 0);
        REQUIRE(mpi_output_cookie_generate(&next_nonce) == 0);
        CHECK(memcmp(nonce.bytes, next_nonce.bytes, sizeof(nonce.bytes)) != 0);
        std::string first, next, retained;
        REQUIRE(mpi_output_tmp_name(out, 12345, nonce, 255, 4096, &first));
        REQUIRE(mpi_output_tmp_name(out, 12345, next_nonce, 255, 4096, &next));
        CHECK(first != next);
        REQUIRE(mpi_output_tmp_name(out, 12345, nonce, 255, 4096, &retained));
        CHECK(first == retained);   // all ranks retain rank 0's chosen name
        CHECK(first.substr(first.size() - 64) != next.substr(next.size() - 64));
    }
}

TEST_CASE("mpi_mem_util: exclusive creation preserves files and links at both nonce name variants") {
    bwa_tests::TempDir dir("mpi-nonce-collision");
    mpi_output_cookie_t nonce;
    REQUIRE(mpi_output_cookie_generate(&nonce) == 0);
    const std::string target = dir.file("foreign");
    const int foreign = open(target.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600);
    REQUIRE(foreign >= 0);
    REQUIRE(write(foreign, "keep", 4) == 4);
    for (const std::string &out : {dir.file("out.sam"), dir.file(std::string(250, 'n'))}) {
        std::string path;
        REQUIRE(mpi_output_tmp_name(out, 12345, nonce, 255, PATH_MAX, &path));
        for (bool link : {false, true}) {
            INFO(path << ": link=" << link);
            if (link) REQUIRE(symlink(target.c_str(), path.c_str()) == 0);
            else REQUIRE(linkat(AT_FDCWD, target.c_str(), AT_FDCWD, path.c_str(), 0) == 0);
            struct stat before, after;
            REQUIRE(lstat(path.c_str(), &before) == 0);
            CHECK(open(path.c_str(), O_RDWR | O_CREAT | O_EXCL | O_CLOEXEC, 0600) == -1);
            CHECK(errno == EEXIST);
            CHECK(mpi_tmp_remove() == 0);   // failed creation never acquired ownership
            REQUIRE(lstat(path.c_str(), &after) == 0);
            CHECK(before.st_dev == after.st_dev);
            CHECK(before.st_ino == after.st_ino);
            CHECK(before.st_mode == after.st_mode);
            char bytes[4];
            REQUIRE(pread(foreign, bytes, sizeof(bytes), 0) == 4);
            CHECK(std::string(bytes, sizeof(bytes)) == "keep");
            REQUIRE(unlink(path.c_str()) == 0);
        }
    }
    REQUIRE(close(foreign) == 0);
}

TEST_CASE("mpi_mem_util: BWA_MEM3_MPI_FSYNC flushes a regular file, skips a pipe or device, and fails an unknown type") {
    bwa_tests::TempDir dir("mpi-fsync");
    scoped_fd fd(open(dir.file("out.sam").c_str(), O_RDWR | O_CREAT | O_EXCL, 0600));
    REQUIRE(fd >= 0);
    CHECK(mpi_out_fsync(fd) == 0);   // a regular file is flushed
    fd.reset();
    scoped_pipe p;
    REQUIRE(p.open());
    CHECK(mpi_out_fsync(p.w) == 0);   // a pipe is skipped
    const int closed = p.w;
    p.r.reset();
    p.w.reset();
    scoped_fd dn(open("/dev/null", O_WRONLY));
    REQUIRE(dn >= 0);
    CHECK(mpi_out_fsync(dn) == 0);   // so is a device
    dn.reset();
    // fstat fails: the type is unknown, so the flush cannot be skipped.
    CHECK(mpi_out_fsync(closed) == EBADF);
    CHECK(mpi_out_fsync(-1) == EBADF);
}

namespace {
int g_fsync_calls = 0;
int g_fsync_errno = 0;
int counting_fsync(int)
{
    ++g_fsync_calls;
    if (g_fsync_errno == 0) return 0;
    errno = g_fsync_errno;
    return -1;
}
struct fsync_seam {
    fsync_seam(int err)
    {
        g_fsync_calls = 0;
        g_fsync_errno = err;
        mpi_fsync_fn = counting_fsync;
    }
    ~fsync_seam() { mpi_fsync_fn = fsync; }
};
}  // namespace

TEST_CASE("mpi_mem_util: BWA_MEM3_MPI_FSYNC reaches fsync for a regular file only, and reports its failure") {
    bwa_tests::TempDir dir("mpi-fsync-seam");
    scoped_fd fd(open(dir.file("out.sam").c_str(), O_RDWR | O_CREAT | O_EXCL, 0600));
    REQUIRE(fd >= 0);
    scoped_pipe pp;
    REQUIRE(pp.open());
    const int p[2] = {pp.r, pp.w};
    scoped_fd dn(open("/dev/null", O_WRONLY));
    REQUIRE(dn >= 0);
    {
        fsync_seam seam(0);
        CHECK(mpi_out_fsync(fd) == 0);
        CHECK(g_fsync_calls == 1);   // the regular file is flushed
        CHECK(mpi_out_fsync(p[1]) == 0);
        CHECK(mpi_out_fsync(dn) == 0);
        CHECK(g_fsync_calls == 1);   // a pipe and a device are not
        CHECK(mpi_out_fsync(-1) == EBADF);
        CHECK(g_fsync_calls == 1);   // nor is a descriptor that cannot be checked
    }
    {
        fsync_seam seam(EIO);
        CHECK(mpi_out_fsync(fd) == EIO);   // the flush's failure is the result
        CHECK(g_fsync_calls == 1);
        CHECK(mpi_out_fsync(p[1]) == 0);   // and a skipped one never fails
        CHECK(g_fsync_calls == 1);
    }
}

namespace {
// Same open file as standard error now?
bool stderr_is(int fd)
{
    struct stat a, b;
    return fstat(STDERR_FILENO, &a) == 0 && fstat(fd, &b) == 0 && a.st_dev == b.st_dev && a.st_ino == b.st_ino;
}
}  // namespace

TEST_CASE("mpi_mem_util: redirecting standard error reports a failed dup or dup2 and changes nothing") {
    // In a child: the cases fill the descriptor table and move standard error.
    bwa_tests::TempDir dir("mpi-redirect");
    const std::string file = dir.file("cap");
    const pid_t pid = fork();
    REQUIRE(pid >= 0);
    if (pid == 0) {
        int code = 0;
        const int fd = open(file.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600);
        const int before = dup(STDERR_FILENO);   // the original standard error
        if (fd < 0 || before < 0) _exit(10);
        // dup2 fails (a bad descriptor): standard error unchanged, its copy closed.
        int saved = -1;
        const int next = dup(0);
        close(next);   // the descriptor dup would give the copy
        if (mpi_redirect_stderr(-1, &saved) != EBADF) code |= 1;
        if (!stderr_is(before)) code |= 2;
        if (fcntl(next, F_GETFD) != -1) code |= 4;   // the copy was not left open
        // dup fails (no descriptor left): standard error unchanged. A low
        // limit first, so filling the table stays quick.
        struct rlimit lim;
        if (getrlimit(RLIMIT_NOFILE, &lim) == 0 && (lim.rlim_cur == RLIM_INFINITY || lim.rlim_cur > 256)) {
            lim.rlim_cur = 256;
            setrlimit(RLIMIT_NOFILE, &lim);
        }
        std::vector<int> filler;
        for (int k; (k = dup(0)) >= 0;) filler.push_back(k);
        if (errno != EMFILE) code |= 8;
        if (mpi_redirect_stderr(fd, &saved) != EMFILE) code |= 16;
        if (!stderr_is(before)) code |= 32;
        for (int k : filler) close(k);
        // Success: standard error is the file, and *saved the old one.
        saved = -1;
        if (mpi_redirect_stderr(fd, &saved) != 0) code |= 64;
        if (!stderr_is(fd) || saved < 0 || !(dup2(saved, STDERR_FILENO) >= 0 && stderr_is(before))) code |= 128;
        _exit(code);
    }
    int status = 0;
    REQUIRE(waitpid(pid, &status, 0) == pid);
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);   // bits: see the child's checks
}

TEST_CASE("mpi_mem_util: a failed removal of the temporary output leaves its name to report") {
    bwa_tests::TempDir dir("mpi-tmp-remove");
    const std::string sub = dir.file("d");
    REQUIRE(mkdir(sub.c_str(), 0700) == 0);
    scoped_dir sub_cleanup{sub};   // before TempDir's own cleanup, however the case ends
    const std::string file = sub + "/out.sam.mpi-tmp.1";

    mpi_tmp_disarm();
    CHECK(mpi_tmp_remove() == 0);   // nothing armed: no file was made

    scoped_fd fd(open(file.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600));
    REQUIRE(fd >= 0);
    if (geteuid() != 0) {   // root may unlink in a read-only directory
        REQUIRE(mpi_tmp_arm(file.c_str(), fd) == 0);
        REQUIRE(chmod(sub.c_str(), 0500) == 0);
        errno = ENOSPC;
        CHECK(mpi_tmp_remove() == EACCES);
        CHECK(errno == ENOSPC);                                // errno is preserved
        CHECK(std::string(mpi_tmp_path()) == file);            // the name is left, to report
        CHECK(access(file.c_str(), F_OK) == 0);
        CHECK(mpi_tmp_remove() == 0);                          // disarmed: reported once
        REQUIRE(chmod(sub.c_str(), 0700) == 0);
    }
    REQUIRE(mpi_tmp_arm(file.c_str(), fd) == 0);
    errno = ENOSPC;
    CHECK(mpi_tmp_remove() == MPI_TMP_REMOVED);
    CHECK(errno == ENOSPC);
    CHECK(access(file.c_str(), F_OK) != 0);
    REQUIRE(mpi_tmp_arm(file.c_str(), fd) == 0);
    CHECK(mpi_tmp_remove() == 0);                     // already gone is not a failure
    REQUIRE(rmdir(sub.c_str()) == 0);
}

TEST_CASE("mpi_mem_util: output identity is checked through a retained regular descriptor") {
    bwa_tests::TempDir dir("mpi-cookie");   // removes the files however the case ends
    const std::string path = dir.file("out.tmp");
    scoped_fd root(open(path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600));
    REQUIRE(root >= 0);
    scoped_fd peer(open(path.c_str(), O_RDWR | O_NONBLOCK | O_CLOEXEC));
    REQUIRE(peer >= 0);
    unlink(path.c_str());
    mpi_output_cookie_t cookie = {};
    REQUIRE(mpi_output_cookie_generate(&cookie) == 0);
    errno = ENOSPC;  // EOF is a mismatch, not an unrelated stale errno.
    CHECK(read_once(peer, cookie) == MPI_ID_MISMATCH);
    REQUIRE(mpi_output_cookie_write(root, cookie) == 0);
    CHECK(lseek(root, 0, SEEK_CUR) == 0);  // positioned write, not a shifted SAM header
    CHECK(read_once(peer, cookie) == 0);
    mpi_output_cookie_t next = {};
    REQUIRE(mpi_output_cookie_generate(&next) == 0);
    CHECK(memcmp(cookie.bytes, next.bytes, sizeof(cookie.bytes)) != 0);
    CHECK(read_once(peer, next) == MPI_ID_MISMATCH);
    CHECK(read_once(peer, cookie) == 0);
    CHECK(mpi_output_cookie_write(-1, cookie) == EBADF);
    CHECK(read_once(-1, cookie) == EBADF);
    auto different = cookie;
    different.bytes[17] ^= 1;
    CHECK(read_once(peer, different) == MPI_ID_MISMATCH);
    // Only a whole marker verifies: a marker that ends in 0, of which the file
    // holds all but the last byte, is still to come, not verified.
    auto ends_in_zero = cookie;
    ends_in_zero.bytes[31] = 0;
    REQUIRE(ftruncate(root, 0) == 0);
    REQUIRE(pwrite(root, ends_in_zero.bytes, 31, 0) == 31);
    CHECK(read_once(peer, ends_in_zero) == MPI_ID_MISMATCH);
    REQUIRE(mpi_output_cookie_write(root, ends_in_zero) == 0);
    CHECK(read_once(peer, ends_in_zero) == 0);
    REQUIRE(mpi_output_cookie_write(root, cookie) == 0);
    scoped_fd unrelated(open(dir.file("unrelated.tmp").c_str(), O_RDWR | O_CREAT | O_EXCL, 0600));
    REQUIRE(unrelated >= 0);
    unlink(dir.file("unrelated.tmp").c_str());
    const char header[] = "@SQ\tSN:matching-header\tLN:1234\nforeign file\n";
    REQUIRE(write(unrelated, header, sizeof(header)) == (ssize_t)sizeof(header));
    CHECK(read_once(unrelated, cookie) == MPI_ID_MISMATCH);
    char after[sizeof(header)] = {};
    REQUIRE(pread(unrelated, after, sizeof(after), 0) == (ssize_t)sizeof(after));
    CHECK(memcmp(header, after, sizeof(header)) == 0);
    scoped_pipe p;
    REQUIRE(p.open());
    CHECK(read_once(p.r, cookie) == MPI_ID_NOT_REGULAR);
    scoped_fd device(open("/dev/null", O_RDONLY | O_NONBLOCK));
    REQUIRE(device >= 0);
    CHECK(read_once(device, cookie) == MPI_ID_NOT_REGULAR);
}

TEST_CASE("mpi_mem_util: the marker falls back to /dev/urandom when the system call fails") {
    for (int err : {ENOSYS, EPERM}) {
        CAPTURE(err);
        failing_errno = err;
        failing_calls = 0;
        mpi_output_cookie_t a = {}, b = {};
        REQUIRE(mpi_output_cookie_generate_from(&a, failing_entropy) == 0);
        REQUIRE(mpi_output_cookie_generate_from(&b, failing_entropy) == 0);
        CHECK(failing_calls == 2);   // the system call was tried first
        CHECK(memcmp(a.bytes, b.bytes, sizeof(a.bytes)) != 0);
    }
}

TEST_CASE("mpi_mem_util: a peer opens only a regular file, retrying only a missing path") {
    bwa_tests::TempDir dir("mpi-peer");   // removes the files, FIFO and links however the case ends
    const std::string regular = dir.file("out.tmp"), missing = dir.file("missing.tmp"), fifo = dir.file("fifo.tmp"),
                      null_link = dir.file("null-link.tmp"), link = dir.file("link.tmp"), late = dir.file("late.tmp"),
                      under_file = regular + "/x";
    REQUIRE(put(regular, "x", 1));
    int fd = -1, phase = -1;
    CHECK(mpi_output_peer_open(regular.c_str(), 0.0, POLL_S, &fd, &phase) == 0);
    CHECK(phase == 0);
    REQUIRE(fd >= 0);
    CHECK(mpi_regular_fd(fd) == 0);
    close(fd);
    double t0 = now_s();
    CHECK(mpi_output_peer_open(missing.c_str(), 0.02, POLL_S, &fd, &phase) == ENOENT);
    CHECK(now_s() - t0 >= 0.02);   // a path not yet visible is retried, then reported
    CHECK(phase == 1);
    CHECK(fd == -1);
    // A path that appears while the peer waits is opened: it appears only
    // after the first attempt found it missing.
    {
        bool wrote = false;
        after_first_retry appear([&] { wrote = put(late, "x", 1); });
        CHECK(mpi_output_peer_open(late.c_str(), WAIT_S, POLL_S, &fd, &phase) == 0);
        CHECK(appear.calls == 1);
        CHECK(wrote);
    }
    CHECK(phase == 0);
    if (fd >= 0) close(fd);
    REQUIRE(mkfifo(fifo.c_str(), 0600) == 0);
    {
        after_first_retry none([] {});
        CHECK(mpi_output_peer_open(fifo.c_str(), WAIT_S, POLL_S, &fd, &phase) == MPI_ID_NOT_REGULAR);
        CHECK(none.calls == 0);   // not retried
    }
    CHECK(phase == 2);
    CHECK(fd >= 0);   // the caller closes it, as for every failed check
    if (fd >= 0) close(fd);
    // A real device reaches the type check (no root needed for /dev/null).
    {
        after_first_retry none([] {});
        CHECK(mpi_output_peer_open("/dev/null", WAIT_S, POLL_S, &fd, &phase) == MPI_ID_NOT_REGULAR);
        CHECK(none.calls == 0);
    }
    CHECK(phase == 2);
    if (fd >= 0) close(fd);
    // A link, even to /dev/null or to a regular file, is refused, never opened;
    // like any error but a missing path, at once.
    REQUIRE(symlink("/dev/null", null_link.c_str()) == 0);
    REQUIRE(symlink(regular.c_str(), link.c_str()) == 0);
    for (const std::string &l : {null_link, link}) {
        CAPTURE(l);
        after_first_retry none([] {});
        CHECK(mpi_output_peer_open(l.c_str(), WAIT_S, POLL_S, &fd, &phase) == ELOOP);
        CHECK(none.calls == 0);
        CHECK(phase == 1);
        CHECK(fd == -1);
    }
    {
        after_first_retry none([] {});
        CHECK(mpi_output_peer_open(under_file.c_str(), WAIT_S, POLL_S, &fd, &phase) == ENOTDIR);
        CHECK(none.calls == 0);
    }
    CHECK(phase == 1);
    scoped_pipe p;
    REQUIRE(p.open());
    CHECK(mpi_regular_fd(p.r) == MPI_ID_NOT_REGULAR);
    CHECK(mpi_regular_fd(-1) == EBADF);
}

TEST_CASE("mpi_mem_util: the warning's reason for each phase and result") {
    const auto with = [](const char *what, int err) { return std::string(what) + ": " + strerror(err); };
    CHECK(mpi_identity_reason(MPI_ID_PHASE_OPEN, ENOENT) == with("cannot open it", ENOENT));
    CHECK(mpi_identity_reason(MPI_ID_PHASE_OPEN, EACCES) == with("cannot open it", EACCES));
    CHECK(mpi_identity_reason(MPI_ID_PHASE_OPEN, ELOOP) == "the path is a symbolic link");
    CHECK(mpi_identity_reason(MPI_ID_PHASE_TYPE, MPI_ID_NOT_REGULAR) == "not a regular file");
    CHECK(mpi_identity_reason(MPI_ID_PHASE_TYPE, EIO) == with("cannot check its type", EIO));
    CHECK(mpi_identity_reason(MPI_ID_PHASE_MARKER, MPI_ID_MISMATCH) ==
          "a different file with the same name, or not yet visible");
    CHECK(mpi_identity_reason(MPI_ID_PHASE_MARKER, MPI_ID_NOT_REGULAR) == "not a regular file");
    CHECK(mpi_identity_reason(MPI_ID_PHASE_MARKER, EACCES) == with("cannot read the marker", EACCES));
}

TEST_CASE("mpi_mem_util: a peer waits for the marker to become visible, but not for another file") {
    bwa_tests::TempDir dir("mpi-marker");   // removes the file however the case ends
    const std::string path = dir.file("out.tmp");
    scoped_fd root(open(path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600));
    REQUIRE(root >= 0);
    int peer_fd = -1, phase = -1;
    const int opened = mpi_output_peer_open(path.c_str(), 0.0, POLL_S, &peer_fd, &phase);
    scoped_fd peer(peer_fd);
    REQUIRE(opened == 0);
    mpi_output_cookie_t cookie = {};
    REQUIRE(mpi_output_cookie_generate(&cookie) == 0);
    // Written after the peer's first read found nothing: read through the
    // retained descriptor.
    {
        int wrote = -1;
        after_first_retry late([&] { wrote = mpi_output_cookie_write(root, cookie); });
        CHECK(mpi_output_cookie_await(peer, path.c_str(), cookie, WAIT_S, POLL_S) == 0);
        CHECK(late.calls == 1);
        CHECK(wrote == 0);
    }
    double t0 = 0;
    // Zero bytes, the marker's first bytes then zeros, or the marker's first
    // bytes then the end of the file may be pages not yet visible: wait for
    // the whole marker over them.
    const unsigned char zero[32] = {};
    unsigned char head_zero[32] = {};
    memcpy(head_zero, cookie.bytes, 16);
    struct shape { const char *what; const unsigned char *bytes; size_t n; };
    for (const shape &sh : {shape{"zeros", zero, sizeof(zero)}, shape{"head then zeros", head_zero, sizeof(head_zero)},
                            shape{"head then end of file", cookie.bytes, 16}}) {
        const std::string what = sh.what;
        CAPTURE(what);
        REQUIRE(ftruncate(root, 0) == 0);
        REQUIRE(pwrite(root, sh.bytes, sh.n, 0) == (ssize_t)sh.n);
        int wrote = -1;
        after_first_retry over([&] { wrote = mpi_output_cookie_write(root, cookie); });
        CHECK(mpi_output_cookie_await(peer, path.c_str(), cookie, WAIT_S, POLL_S) == 0);
        CHECK(over.calls == 1);
        CHECK(wrote == 0);
    }
    // Other bytes are another file, also when it is shorter than the marker: no wait.
    const char header[] = "@SQ\tSN:matching-header\tLN:1234\nforeign file\n";
    for (size_t n : {sizeof(header), (size_t)5}) {
        CAPTURE(n);
        REQUIRE(ftruncate(root, 0) == 0);
        REQUIRE(pwrite(root, header, n, 0) == (ssize_t)n);
        after_first_retry none([] {});
        CHECK(mpi_output_cookie_await(peer, path.c_str(), cookie, WAIT_S, POLL_S) == MPI_ID_MISMATCH);
        CHECK(none.calls == 0);
    }
    // Nothing ever appears: reported once the wait ends.
    REQUIRE(ftruncate(root, 0) == 0);
    t0 = now_s();
    CHECK(mpi_output_cookie_await(peer, path.c_str(), cookie, 0.02, POLL_S) == MPI_ID_MISMATCH);
    CHECK(now_s() - t0 >= 0.02);
    // The path now names a different file holding this run's marker: the
    // retained descriptor is not that file, so it fails at the first re-check
    // of the path (one retry of the empty read), not once the wait ends.
    REQUIRE(unlink(path.c_str()) == 0);
    REQUIRE(put(path, cookie.bytes, sizeof(cookie.bytes)));
    {
        after_first_retry once([] {});
        CHECK(mpi_output_cookie_await(peer, path.c_str(), cookie, WAIT_S, POLL_S) == MPI_ID_MISMATCH);
        CHECK(once.calls == 1);
    }
}

TEST_CASE("mpi_mem_util: non-root repeats wait for every first, including delayed root") {
    mpi_startup_requests startup;
    startup.init(4);
    std::vector<int> forwarded;
    REQUIRE(startup.request(1, note_request, &forwarded) == NULL);
    startup.answered(1, false);
    REQUIRE(startup.request(1, note_request, &forwarded) == NULL);
    CHECK(forwarded == std::vector<int>({1}));
    REQUIRE(startup.request(2, note_request, &forwarded) == NULL);
    startup.answered(2, false);
    REQUIRE(startup.request(2, note_request, &forwarded) == NULL);
    CHECK(forwarded == std::vector<int>({1, 2}));
    REQUIRE(startup.request(3, note_request, &forwarded) == NULL);
    startup.answered(3, false);
    CHECK(forwarded == std::vector<int>({1, 2, 3}));
    CHECK(startup.active());
    REQUIRE(startup.request(0, note_request, &forwarded) == NULL);
    CHECK(forwarded == std::vector<int>({1, 2, 3, 0, 1, 2}));
    CHECK_FALSE(startup.active());
    // Once all firsts passed, the coordinator alone decides when to answer.
    REQUIRE(startup.request(3, note_request, &forwarded) == NULL);
    REQUIRE(startup.request(0, note_request, &forwarded) == NULL);
    CHECK(forwarded == std::vector<int>({1, 2, 3, 0, 1, 2, 3, 0}));
}

TEST_CASE("mpi_mem_util: root and peer deferred repeats flush in FIFO order") {
    mpi_startup_requests startup;
    startup.init(4);
    std::vector<int> forwarded;
    for (int rank : {0, 1}) {
        REQUIRE(startup.request(rank, note_request, &forwarded) == NULL);
        startup.answered(rank, false);
    }
    for (int rank : {1, 0}) REQUIRE(startup.request(rank, note_request, &forwarded) == NULL);
    REQUIRE(startup.request(2, note_request, &forwarded) == NULL);
    startup.answered(2, false);
    REQUIRE(startup.request(2, note_request, &forwarded) == NULL);
    CHECK(forwarded == std::vector<int>({0, 1, 2}));
    REQUIRE(startup.request(3, note_request, &forwarded) == NULL);
    CHECK(forwarded == std::vector<int>({0, 1, 2, 3, 1, 0, 2}));
    REQUIRE(startup.request(2, note_request, &forwarded) == NULL);
    CHECK(forwarded.back() == 2);
}

TEST_CASE("mpi_mem_util: startup rejects duplicate pending and no-more requests") {
    mpi_startup_requests startup;
    startup.init(3);
    std::vector<int> forwarded;
    REQUIRE(startup.request(1, note_request, &forwarded) == NULL);
    const char *error = startup.request(1, note_request, &forwarded);
    REQUIRE(error != NULL);
    CHECK(std::string(error) == "asked for a batch while its last request was pending");
    startup.answered(1, true);
    error = startup.request(1, note_request, &forwarded);
    REQUIRE(error != NULL);
    CHECK(std::string(error) == "asked for a batch after it was told there are no more");
    REQUIRE(startup.request(0, note_request, &forwarded) == NULL);
    startup.answered(0, false);
    REQUIRE(startup.request(0, note_request, &forwarded) == NULL);
    error = startup.request(0, note_request, &forwarded);
    REQUIRE(error != NULL);
    CHECK(std::string(error) == "asked for a batch while its last request was pending");
    CHECK(forwarded == std::vector<int>({1, 0}));
    CHECK(startup.active());
}

TEST_CASE("mpi_mem_util: empty input needs no repeat; one rank has no startup gate") {
    for (size_t ranks : {1, 4}) {
        mpi_startup_requests startup;
        startup.init(ranks);
        std::vector<int> forwarded, expected;
        for (int rank = (int)ranks - 1; rank >= 0; --rank) {
            REQUIRE(startup.request(rank, note_request, &forwarded) == NULL);
            startup.answered(rank, true);
            expected.push_back(rank);
            CHECK(forwarded == expected);
        }
        CHECK_FALSE(startup.active());
        REQUIRE(startup.request(0, note_request, &forwarded) == NULL);
        expected.push_back(0);  // Steady-state protocol errors belong to coordinator.
        CHECK(forwarded == expected);
        CHECK(startup.request(-1, note_request, &forwarded) != NULL);
        CHECK(startup.request((int)ranks, note_request, &forwarded) != NULL);
        CHECK(forwarded == expected);
    }
}

TEST_CASE("mpi_mem_util: the spool hands out the input's bytes in order") {
    mpi_spool_t s;
    const std::string in = "@r1\nACGT\n+\nIIII\n@r2\nTTTT\n+\nIIII\n";
    // Read in pieces that do not follow the records.
    REQUIRE(mpi_spool_append(&s, in.data(), 5) == 0);
    REQUIRE(mpi_spool_append(&s, in.data() + 5, 20) == 0);
    REQUIRE(mpi_spool_append(&s, in.data() + 25, in.size() - 25) == 0);
    char *out = (char *)1;
    // An empty batch range.
    REQUIRE(mpi_spool_take(&s, 0, 0, &out) == 0);
    CHECK(out == NULL);
    // The first record, then the second.
    REQUIRE(mpi_spool_take(&s, 0, 16, &out) == 0);
    REQUIRE(out != NULL);
    CHECK(std::string(out, 16) == in.substr(0, 16));
    free(out);
    CHECK(s.base == 16);
    // A range that does not start at what is held, or runs past it.
    CHECK(mpi_spool_take(&s, 0, 16, &out) == -1);
    CHECK(mpi_spool_take(&s, 17, 20, &out) == -1);
    CHECK(mpi_spool_take(&s, 16, in.size() + 1, &out) == -1);
    CHECK(mpi_spool_take(&s, 20, 16, &out) == -1);
    REQUIRE(mpi_spool_take(&s, 16, in.size(), &out) == 0);
    CHECK(std::string(out, in.size() - 16) == in.substr(16));
    free(out);
    CHECK(s.len == 0);
    // Bytes read after a take go on from there.
    REQUIRE(mpi_spool_append(&s, "@r3\n", 4) == 0);
    REQUIRE(mpi_spool_take(&s, in.size(), in.size() + 4, &out) == 0);
    CHECK(std::string(out, 4) == "@r3\n");
    free(out);
    mpi_spool_free(&s);
    CHECK(s.buf == NULL);
}

TEST_CASE("mpi_mem_util: a discard drops the next bytes in place, as a take would") {
    mpi_spool_t s;
    const std::string in = "@r1\nACGT\n+\nIIII\n@r2\nTTTT\n+\nIIII\n";
    REQUIRE(mpi_spool_append(&s, in.data(), in.size()) == 0);
    const char *const buf = s.buf;
    // Only the next bytes held: not another start, nor past what is held.
    CHECK(mpi_spool_discard(&s, 1, 16) == -1);
    CHECK(mpi_spool_discard(&s, 0, in.size() + 1) == -1);
    CHECK(mpi_spool_discard(&s, 16, 0) == -1);
    CHECK(s.base == 0);
    CHECK(s.len == in.size());
    REQUIRE(mpi_spool_discard(&s, 0, 0) == 0);
    REQUIRE(mpi_spool_discard(&s, 0, 16) == 0);
    CHECK(s.buf == buf);   // nothing moved or allocated
    CHECK(s.base == 16);
    CHECK(s.len == in.size() - 16);
    // A take goes on from there.
    char *out = NULL;
    REQUIRE(mpi_spool_take(&s, 16, in.size(), &out) == 0);
    REQUIRE(out != NULL);
    CHECK(std::string(out, in.size() - 16) == in.substr(16));
    free(out);
    CHECK(s.len == 0);
    mpi_spool_free(&s);
}

TEST_CASE("mpi_mem_util: a take copies its batch only, and appends reuse the room taken") {
    mpi_spool_t s;
    // One large read, then many small batches off its front: the held bytes
    // stay where they are (no copy of the rest per batch).
    std::string in;
    for (int i = 0; i < 5000; ++i) in += "@r" + std::to_string(i) + "\nACGT\n+\nIIII\n";
    REQUIRE(mpi_spool_append(&s, in.data(), in.size()) == 0);
    const char *const buf = s.buf;
    const size_t cap = s.cap;
    uint64_t at = 0;
    char *out = NULL;
    for (int i = 0; i < 100; ++i) {
        const size_t rec = in.find('@', (size_t)at + 1) - (size_t)at;
        REQUIRE(mpi_spool_take(&s, at, at + rec, &out) == 0);
        CHECK(std::string(out, rec) == in.substr((size_t)at, rec));
        free(out);
        at += rec;
    }
    CHECK(s.buf == buf);
    CHECK(s.buf + s.head == buf + at);   // the rest was not moved
    CHECK(s.base == at);
    CHECK(s.len == in.size() - at);
    // Appending past the end moves what is held to the front, in order,
    // before it grows the buffer.
    const std::string more(cap - s.len, 'x');
    REQUIRE(mpi_spool_append(&s, more.data(), more.size()) == 0);
    CHECK(s.cap == cap);
    CHECK(s.len == cap);
    REQUIRE(mpi_spool_take(&s, at, at + (in.size() - at) + more.size(), &out) == 0);
    CHECK(std::string(out, in.size() - at) == in.substr((size_t)at));
    CHECK(std::string(out + (in.size() - at), more.size()) == more);
    free(out);
    CHECK(s.len == 0);
    mpi_spool_free(&s);
}

TEST_CASE("mpi_mem_util: a direct BGZF input is read directly up to where its block map ends, then fed") {
    // Blocks 0 and 1 are entry points; member 2 has FNAME set as well as
    // FEXTRA, so the reader leaves it to its gzip decoder and the walk stops
    // there; another member follows it. Only the walk reads this file.
    bgzf_file_t z;
    z.block(text_of(1000, 1));
    z.block(text_of(900, 2));
    z.block(text_of(800, 3), 0x08);
    z.block(text_of(700, 4));
    const uint64_t U = z.uoff[2];
    bwa_tests::TempDir dir("mpi-bgzf");   // removes the file however the case ends
    const owned_fd_t file(temp_fd(dir, "in.gz", z.file));
    const int fd = file.fd;
    bgzf_walk_t *w = bgzf_walk_new(fd);
    mpi_input_spool_t s;
    s.walk = w;
    s.keep_from = UINT64_MAX;
    mpi_walk_stop_t stop;
    std::string e;
    // Reads in pieces that cross block borders, as the parser asks for them.
    // keep_from is found in the read that reaches past the stop, mid-read.
    REQUIRE(mpi_input_spool_add(&s, z.text.data(), 600, &stop, &e) == 0);
    REQUIRE(mpi_input_spool_add(&s, z.text.data() + 600, (size_t)(U - 5 - 600), &stop, &e) == 0);
    CHECK(s.keep_from == UINT64_MAX);
    CHECK(s.held.len == 0);
    REQUIRE(mpi_input_spool_add(&s, z.text.data() + U - 5, 30, &stop, &e) == 1);
    CHECK(s.keep_from == U);
    CHECK(stop.text_offset == U);
    CHECK(stop.file_offset == z.coff[2]);
    REQUIRE(stop.why != nullptr);
    CHECK(std::string(stop.why) == "a gzip member with header flags other than FEXTRA");
    CHECK(s.held.base == U);
    CHECK(s.held.len == 25);   // the bytes of that read at and past U
    REQUIRE(mpi_input_spool_add(&s, z.text.data() + U + 25, z.text.size() - (size_t)(U + 25), &stop, &e) == 0);
    CHECK(s.held.len == z.text.size() - U);

    mpi_in_entry_t in;
    char *out = nullptr;
    // A batch inside block 1 is entered at block 1.
    REQUIRE(mpi_input_spool_take(&s, 0, 1200, &in, &out, &e) == 0);
    CHECK(in.how == MPI_IN_BGZF);
    CHECK(in.coff == z.coff[0]);
    CHECK(in.skip == 0);
    CHECK(out == nullptr);
    // A batch that starts before U and ends past it is still read directly
    // (from block 1), and the held bytes it covers are dropped.
    REQUIRE(mpi_input_spool_take(&s, 1200, U + 100, &in, &out, &e) == 0);
    CHECK(in.how == MPI_IN_BGZF);
    CHECK(in.coff == z.coff[1]);
    CHECK(in.skip == 200);
    CHECK(out == nullptr);
    CHECK(s.held.base == U + 100);
    // The batches from there on are fed, with exactly their text.
    REQUIRE(mpi_input_spool_take(&s, U + 100, U + 400, &in, &out, &e) == 0);
    CHECK(in.how == MPI_IN_FED);
    REQUIRE(out != nullptr);
    CHECK(std::string(out, 300) == z.text.substr((size_t)U + 100, 300));
    free(out);
    // Not the next range: refused, with a message.
    CHECK(mpi_input_spool_take(&s, U + 401, U + 500, &in, &out, &e) == -1);
    CHECK(e.find("is not within the") != std::string::npos);
    mpi_input_spool_free(&s);
    bgzf_walk_free(w);
}

TEST_CASE("mpi_mem_util: a fed batch that starts exactly where the block map ends") {
    bgzf_file_t z;
    z.block(text_of(500, 1));
    z.block(text_of(400, 2), 0x08);
    const uint64_t U = z.uoff[1];
    bwa_tests::TempDir dir("mpi-bgzf");   // removes the file however the case ends
    const owned_fd_t file(temp_fd(dir, "in.gz", z.file));
    const int fd = file.fd;
    bgzf_walk_t *w = bgzf_walk_new(fd);
    mpi_input_spool_t s;
    s.walk = w;
    s.keep_from = UINT64_MAX;
    mpi_walk_stop_t stop;
    std::string e;
    REQUIRE(mpi_input_spool_add(&s, z.text.data(), z.text.size(), &stop, &e) == 1);
    CHECK(s.keep_from == U);
    mpi_in_entry_t in;
    char *out = nullptr;
    REQUIRE(mpi_input_spool_take(&s, 0, U, &in, &out, &e) == 0);
    CHECK(in.how == MPI_IN_BGZF);
    CHECK(s.held.base == U);   // nothing dropped: the range ends where the map does
    REQUIRE(mpi_input_spool_take(&s, U, z.text.size(), &in, &out, &e) == 0);
    CHECK(in.how == MPI_IN_FED);
    REQUIRE(out != nullptr);
    CHECK(std::string(out, z.text.size() - U) == z.text.substr((size_t)U));
    free(out);
    mpi_input_spool_free(&s);
    bgzf_walk_free(w);
}

TEST_CASE("mpi_mem_util: fed and plain direct inputs, and a reader that reads past the block map") {
    std::string e;
    mpi_walk_stop_t stop;
    mpi_in_entry_t in;
    char *out = nullptr;
    // Fed: every byte held and handed out.
    mpi_input_spool_t fed;
    REQUIRE(mpi_input_spool_add(&fed, "@r\nAC\n+\nII\n", 11, &stop, &e) == 0);
    REQUIRE(mpi_input_spool_take(&fed, 0, 11, &in, &out, &e) == 0);
    CHECK(in.how == MPI_IN_FED);
    REQUIRE(out != nullptr);
    CHECK(std::string(out, 11) == "@r\nAC\n+\nII\n");
    free(out);
    mpi_input_spool_free(&fed);
    // Plain direct: nothing held, ranges checked.
    mpi_input_spool_t plain;
    plain.keep_from = UINT64_MAX;
    REQUIRE(mpi_input_spool_add(&plain, "0123456789", 10, &stop, &e) == 0);
    CHECK(plain.held.len == 0);
    REQUIRE(mpi_input_spool_take(&plain, 0, 4, &in, &out, &e) == 0);
    CHECK(in.how == MPI_IN_PLAIN);
    CHECK(out == nullptr);
    CHECK(mpi_input_spool_take(&plain, 4, 11, &in, &out, &e) == -1);
    mpi_input_spool_free(&plain);
    // More bytes than the BGZF blocks hold: the reader and the map disagree.
    bgzf_file_t z;
    z.block(text_of(300, 1));
    bwa_tests::TempDir dir("mpi-bgzf");   // removes the file however the case ends
    const owned_fd_t file(temp_fd(dir, "in.gz", z.file));
    const int fd = file.fd;
    bgzf_walk_t *w = bgzf_walk_new(fd);
    mpi_input_spool_t s;
    s.walk = w;
    s.keep_from = UINT64_MAX;
    std::string more = z.text + "extra";
    CHECK(mpi_input_spool_add(&s, more.data(), more.size(), &stop, &e) == -1);
    CHECK(e.find("read past the end of its BGZF block map") != std::string::npos);
    mpi_input_spool_free(&s);
    bgzf_walk_free(w);
}

TEST_CASE("mpi_mem_util: the CRC-32 of a BGZF range is of its decompressed bytes only") {
    bgzf_file_t z;
    z.block(text_of(1000, 1));
    z.block(text_of(900, 2));
    bwa_tests::TempDir dir("mpi-bgzf");   // removes the file however the case ends
    const owned_fd_t file(temp_fd(dir, "in.gz", z.file));
    const int fd = file.fd;
    uint32_t crc = 0;
    REQUIRE(mpi_crc_bgzf_range(fd, z.coff[0], 700, 800, &crc) == 0);
    CHECK(crc == crc32_ref((const unsigned char *)z.text.data() + 700, 800));
    REQUIRE(mpi_crc_bgzf_range(fd, z.coff[1], 0, 0, &crc) == 0);
    CHECK(crc == 0);
    CHECK(mpi_crc_bgzf_range(fd, z.coff[0] + 1, 0, 10, &crc) == -1);   // not a block start
}

TEST_CASE("mpi_mem_util: a reopened BGZF input needs an open file description of its own") {
    bgzf_file_t z;
    z.block(text_of(1000, 1));
    bwa_tests::TempDir dir("mpi-reopen");   // removes the files however the case ends
    const std::string path = dir.file("in.gz");
    const owned_fd_t scanner_fd(temp_fd(dir, "in.gz", z.file));
    const int scanner = scanner_fd.fd;
    char hdr[18];
    REQUIRE(read(scanner, hdr, sizeof(hdr)) == (ssize_t)sizeof(hdr));   // as fast_reader_dopen has
    struct stat st;
    REQUIRE(fstat(scanner, &st) == 0);
    const char *why = nullptr;
    // The path: a description of its own, at 0, blocking.
    const owned_fd_t f_fd(mpi_reopen_independent(path.c_str(), scanner, &st, &why));
    const int f = f_fd.fd;
    REQUIRE(f >= 0);
    CHECK(lseek(f, 0, SEEK_CUR) == 0);
    CHECK((fcntl(f, F_GETFL) & O_NONBLOCK) == 0);
    REQUIRE(lseek(f, 500, SEEK_SET) == 500);
    CHECK(lseek(scanner, 0, SEEK_CUR) == 18);
    // /dev/fd/N: on macOS and BSD the scanner's own description, which must be
    // refused; where it is a new description (Linux), it must be independent.
    const std::string devfd = "/dev/fd/" + std::to_string(scanner);
    const owned_fd_t g_fd(mpi_reopen_independent(devfd.c_str(), scanner, &st, &why));
    const int g = g_fd.fd;
#if defined(__APPLE__) || defined(__FreeBSD__)
    CHECK(g == -1);
    REQUIRE(why != nullptr);
    CHECK(std::string(why).find("not the file") != std::string::npos);
#endif
    if (g >= 0) {
        REQUIRE(lseek(g, 700, SEEK_SET) == 700);
        CHECK(lseek(scanner, 0, SEEK_CUR) == 18);
    }
    // Another file at the path: refused by the identity check alone (other
    // has read its header, as the scanner had, so its position is no reason).
    const owned_fd_t other_fd(temp_fd(dir, "other.gz", z.file));
    const int other = other_fd.fd;
    REQUIRE(read(other, hdr, sizeof(hdr)) == (ssize_t)sizeof(hdr));
    struct stat ost;
    REQUIRE(fstat(other, &ost) == 0);
    why = nullptr;
    CHECK(mpi_reopen_independent(path.c_str(), other, &ost, &why) == -1);
    REQUIRE(why != nullptr);
    CHECK(std::string(why) == "its path no longer names the file opened");
}
TEST_CASE("mpi_mem_util: temporary cleanup rejects a different file already present at its identity check") {
    bwa_tests::TempDir dir("mpi-peer-rm");
    const std::string path = dir.file("out.mpi-tmp.1");
    auto exists = [&] { struct stat st; return stat(path.c_str(), &st) == 0; };

    // Nothing to do: no path, or no descriptor (a peer that never verified
    // the shared file, as in the fallback where rank 0 writes everything).
    CHECK(mpi_tmp_remove_if_same("", 0) == 0);
    CHECK(mpi_tmp_remove_if_same(NULL, 0) == 0);
    {
        const int fd = open(path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600);
        REQUIRE(fd >= 0);
        CHECK(mpi_tmp_remove_if_same(path.c_str(), -1) == 0);
        CHECK(exists());
        // The name is the open file: removed; again, it is gone (rank 0 or
        // another peer removed it first): nothing to do.
        CHECK(mpi_tmp_remove_if_same(path.c_str(), fd) == MPI_TMP_REMOVED);
        CHECK_FALSE(exists());
        CHECK(mpi_tmp_remove_if_same(path.c_str(), fd) == 0);
        close(fd);
    }
    // Another file now has that name (the open one was renamed away and a
    // new file took its name): left alone.
    {
        const int fd = open(path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600);
        REQUIRE(fd >= 0);
        const std::string moved = dir.file("out.sam");
        REQUIRE(rename(path.c_str(), moved.c_str()) == 0);
        const int other = open(path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600);
        REQUIRE(other >= 0);
        CHECK(mpi_tmp_remove_if_same(path.c_str(), fd) == 0);
        CHECK(exists());
        struct stat st;
        CHECK(stat(moved.c_str(), &st) == 0);
        close(other);
        close(fd);
        unlink(path.c_str());
        unlink(moved.c_str());
    }
}

TEST_CASE("mpi_mem_util: an armed rank removes once and rejects replacements present before its check") {
    bwa_tests::TempDir dir("mpi-tmp-arm");
    const std::string path = dir.file("out.mpi-tmp.1");
    auto exists = [&] { struct stat st; return stat(path.c_str(), &st) == 0; };
    auto create = [&] {
        const int fd = open(path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600);
        REQUIRE(fd >= 0);
        return fd;
    };

    // Not armed (never, or disarmed after the rename or a peer's successful
    // close): nothing is removed.
    mpi_tmp_disarm();
    CHECK(mpi_tmp_remove() == 0);
    {
        const int fd = create();
        REQUIRE(mpi_tmp_arm(path.c_str(), fd) == 0);
        mpi_tmp_disarm();
        CHECK(mpi_tmp_remove() == 0);
        CHECK(exists());
        close(fd);
        unlink(path.c_str());
    }
    // The cleanup descriptor outlives the writer descriptor. Close failures
    // and the production disarming decision are tested with mpi_output_close.
    {
        const int fd = create();
        REQUIRE(mpi_tmp_arm(path.c_str(), fd) == 0);
        REQUIRE(close(fd) == 0);
        CHECK(mpi_tmp_remove() == MPI_TMP_REMOVED);
        CHECK_FALSE(exists());
        CHECK(mpi_tmp_remove() == 0);
    }
    // A replacement present before stat is rejected by the identity check.
    // The separate interleaving probe covers replacement after that check.
    {
        const int fd = create();
        REQUIRE(mpi_tmp_arm(path.c_str(), fd) == 0);
        REQUIRE(close(fd) == 0);
        REQUIRE(unlink(path.c_str()) == 0);
        const int other = create();
        CHECK(mpi_tmp_remove() == 0);
        CHECK(exists());
        close(other);
        unlink(path.c_str());
    }
    // Armed and renamed away, a new file at the old name: left alone too.
    {
        const int fd = create();
        REQUIRE(mpi_tmp_arm(path.c_str(), fd) == 0);
        const std::string moved = dir.file("out.sam");
        REQUIRE(rename(path.c_str(), moved.c_str()) == 0);
        const int other = create();
        CHECK(mpi_tmp_remove() == 0);
        CHECK(exists());
        struct stat st;
        CHECK(stat(moved.c_str(), &st) == 0);
        close(other);
        close(fd);
        unlink(path.c_str());
        unlink(moved.c_str());
    }
    // A path too long to keep: not armed.
    {
        const int fd = create();
        const std::string longp(PATH_MAX + 1, 'x');
        CHECK(mpi_tmp_arm(longp.c_str(), fd) == ENAMETOOLONG);
        CHECK(mpi_tmp_remove() == 0);
        CHECK(exists());
        close(fd);
        unlink(path.c_str());
    }
}

namespace {
int g_close_errno = 0, g_close_calls = 0;
int failing_close(int fd)
{
    ++g_close_calls;
    // A failed close may have released the descriptor: never retry it.
    const int rc = close(fd);
    if (g_close_errno == 0) return rc;
    errno = g_close_errno;
    return -1;
}
struct close_seam {
    explicit close_seam(int err) { g_close_errno = err; g_close_calls = 0; mpi_close_fn = failing_close; }
    ~close_seam() { mpi_close_fn = close; }
};
}  // namespace

TEST_CASE("mpi_mem_util: production output close retains cleanup on peer errors and until rank 0 publishes") {
    bwa_tests::TempDir dir("mpi-close-output");
    const std::string path = dir.file("out.tmp");
    for (bool peer : {false, true}) {
        for (int flush_error : {0, EIO}) {
            for (int close_error : {0, ENOSPC}) {
                INFO(peer << ": fsync=" << flush_error << ", close=" << close_error);
                const int fd = open(path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600);
                REQUIRE(fd >= 0);
                REQUIRE(mpi_tmp_arm(path.c_str(), fd) == 0);
                fsync_seam flush(flush_error);
                close_seam closing(close_error);
                const mpi_output_close_t result = mpi_output_close(fd, true, peer);
                CHECK(result.flush_error == flush_error);
                CHECK(result.close_error == close_error);
                CHECK(result.ok() == (flush_error == 0 && close_error == 0));
                CHECK(g_fsync_calls == 1);
                CHECK(g_close_calls == 1);   // also after a failed fsync; no close retry
                CHECK(fcntl(fd, F_GETFD) == -1);
                CHECK(errno == EBADF);
                const bool armed = !peer || !result.ok();
                CHECK(mpi_tmp_remove() == (armed ? MPI_TMP_REMOVED : 0));
                CHECK((access(path.c_str(), F_OK) == 0) == !armed);
                CHECK(mpi_tmp_remove() == 0);
                // Keep later injections independent even if a CHECK failed.
                if (access(path.c_str(), F_OK) == 0) REQUIRE(unlink(path.c_str()) == 0);
            }
        }
    }
}

TEST_CASE("mpi_mem_util: production output close skips disabled flushes and absent descriptors") {
    bwa_tests::TempDir dir("mpi-close-skip");
    const std::string path = dir.file("out.tmp");
    const int fd = open(path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600);
    REQUIRE(fd >= 0);
    REQUIRE(mpi_tmp_arm(path.c_str(), fd) == 0);
    fsync_seam flush(EIO);
    close_seam closing(0);
    CHECK(mpi_output_close(fd, false, true).ok());
    CHECK(g_fsync_calls == 0);
    CHECK(g_close_calls == 1);
    CHECK(mpi_tmp_remove() == 0);   // successful peer close disarmed
    CHECK(access(path.c_str(), F_OK) == 0);
    CHECK(mpi_output_close(-1, true, true).ok());
    CHECK(g_fsync_calls == 0);
    CHECK(g_close_calls == 1);
}

}  // TEST_SUITE

TEST_CASE("mpi_mem_util: a received batch entry is checked before its dictionary is taken" *
          doctest::test_suite("unit/mpi_mem_util")) {
    // An indexed gzip batch [ubeg, uend) of an input of 10000 compressed and
    // 200000 decompressed bytes, restarting 50000 bytes into a member whose
    // dictionary is full.
    const uint64_t csize = 10000, usize = 200000, ubeg = 120000, uend = 130000;
    mpi_in_entry_t good = {};
    good.how = MPI_IN_GZIP;
    good.coff = 4000;
    good.skip = 20000;  // restart at 100000
    good.member_bytes = 50000;
    good.member_crc32 = 0x12345678;
    good.dictionary_length = GZIP_INDEX_WINDOW;
    good.bits = 3;
    CHECK(mpi_in_entry_error(good, ubeg, uend, csize, usize) == NULL);
    mpi_in_entry_t start = good;  // a member start: empty prefix, no dictionary
    start.member_bytes = 0;
    start.member_crc32 = 0;
    start.dictionary_length = 0;
    start.bits = 0;
    CHECK(mpi_in_entry_error(start, ubeg, uend, csize, usize) == NULL);
    mpi_in_entry_t plain = {};
    plain.how = MPI_IN_PLAIN;
    CHECK(mpi_in_entry_error(plain, ubeg, uend, csize, 0) == NULL);

    struct bad_t {
        const char *what;
        void (*edit)(mpi_in_entry_t &);
        uint64_t ubeg, uend;
    };
    const bad_t bad[] = {
        {"unknown mode", [](mpi_in_entry_t &e) { e.how = 4; }, ubeg, uend},
        {"pad", [](mpi_in_entry_t &e) { e.pad = 1; }, ubeg, uend},
        {"reserved", [](mpi_in_entry_t &e) { e.reserved = 1; }, ubeg, uend},
        {"reversed range", [](mpi_in_entry_t &) {}, uend, ubeg},
        {"range past the input", [](mpi_in_entry_t &) {}, ubeg, usize + 1},
        {"skip past the batch", [](mpi_in_entry_t &e) { e.skip = ubeg + 1; }, ubeg, uend},
        {"no compressed offset", [](mpi_in_entry_t &e) { e.coff = 0; }, ubeg, uend},
        {"compressed offset at the end", [](mpi_in_entry_t &e) { e.coff = csize; }, ubeg, uend},
        {"eight residual bits", [](mpi_in_entry_t &e) { e.bits = 8; }, ubeg, uend},
        {"dictionary over the window", [](mpi_in_entry_t &e) { e.dictionary_length = GZIP_INDEX_WINDOW + 1; }, ubeg, uend},
        {"dictionary under the prefix", [](mpi_in_entry_t &e) { e.dictionary_length = GZIP_INDEX_WINDOW - 1; }, ubeg, uend},
        {"short prefix, full dictionary", [](mpi_in_entry_t &e) { e.member_bytes = 100; }, ubeg, uend},
        {"prefix before the input start", [](mpi_in_entry_t &e) { e.member_bytes = 100001; }, ubeg, uend},
        {"empty prefix with a CRC", [](mpi_in_entry_t &e) {
             e.member_bytes = 0; e.dictionary_length = 0; e.bits = 0; e.member_crc32 = 1; }, ubeg, uend},
        {"empty prefix with bits", [](mpi_in_entry_t &e) {
             e.member_bytes = 0; e.dictionary_length = 0; e.member_crc32 = 0; e.bits = 1; }, ubeg, uend},
    };
    for (const bad_t &b : bad) {
        const std::string what = b.what;
        CAPTURE(what);
        mpi_in_entry_t e = good;
        b.edit(e);
        CHECK(mpi_in_entry_error(e, b.ubeg, b.uend, csize, usize) != NULL);
    }
    // Gzip restart fields on an entry of another mode.
    for (int field = 0; field < 4; ++field) {
        CAPTURE(field);
        mpi_in_entry_t e = plain;
        if (field == 0) e.member_bytes = 1;
        if (field == 1) e.member_crc32 = 1;
        if (field == 2) e.dictionary_length = 1;
        if (field == 3) e.bits = 1;
        const char *why = mpi_in_entry_error(e, ubeg, uend, csize, 0);
        REQUIRE(why != NULL);
        CHECK(std::string(why) == "gzip restart metadata for another input mode");
    }
}
