// Unit tests for the refusal of a contig longer than an index can hold.
//
// The .ann stores a contig's length as int32_t, so a contig of more than
// INT32_MAX bases used to be packed with a negative length (and wrong offsets
// for the contigs after it) by an index build that exited 0. Both readers of
// the reference FASTA at index time ask bns_contig_too_long: add1, inside
// bns_fasta2bntseq, and the `index --meth` preflight (fasta_count_bases),
// which must refuse before an existing index is removed under --force.
//
// unit/bns_contig_len lowers the limit through bns_set_max_contig_len_for_test,
// so each caller is reached with a FASTA of a few bases, and checks the real
// limit on the helper alone. unit/bns_large_contig feeds 2^31-base contigs
// through a pipe and runs only with BWA_TEST_LARGE_CONTIG=1 (see TESTING.md).

#include "doctest/doctest.h"
#include "run_in_child.h"
#include "temp_dir.h"

#include "bntseq.h"
#include "main.h"

#include <algorithm>
#include <climits>
#include <csignal>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <getopt.h>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>
#include <vector>
#include <zlib.h>

namespace {

std::string read_file(const std::string &path) {
    std::ifstream in(path);
    std::ostringstream text;
    text << in.rdbuf();
    return text.str();
}

bool exists(const std::string &path) {
    struct stat st;
    return stat(path.c_str(), &st) == 0;
}

/* Run `bwa-mem3 index <args>` in this process. getopt keeps its state across
 * calls, so reset it first. */
int run_index(std::vector<std::string> args) {
    args.insert(args.begin(), "index");
    std::vector<char *> argv;
    for (auto &a : args) argv.push_back(&a[0]);
    argv.push_back(nullptr);
#if defined(__GLIBC__)
    optind = 0;
#else
    optreset = 1;
    optind = 1;
#endif
    return bwa_index((int)args.size(), argv.data());
}

/* The index files an `index --meth --force` may replace, each holding its own
 * name, so a test can tell they were left as they were. */
const char *const kIndexSuffixes[] = {".amb", ".ann", ".pac", ".bwt.2bit.64"};

struct ExistingIndex {
    bwa_tests::TempDir dir{"bns_contig_len"};
    std::string prefix = dir.file("ref"), fa = dir.file("new.fa"), err = dir.file("stderr.txt");

    ExistingIndex() {
        for (const char *suffix : kIndexSuffixes) dir.write(std::string("ref") + suffix, suffix);
    }
    bool untouched() const {
        for (const char *suffix : kIndexSuffixes)
            if (read_file(prefix + suffix) != suffix) return false;
        return true;
    }
    /* Run `index <args>` in a child with the limit lowered to `limit`, and return
     * its wait status. exit(), not _exit(), so the index's own cleanup runs. */
    int index(int64_t limit, const std::vector<std::string> &args) const {
        return bwa_tests::run_in_child([&] {
            bns_set_max_contig_len_for_test(limit);
            exit(run_index(args));
        }, err.c_str());
    }
};

/* Write `len` bases to `fd` as one FASTA record named `name`, then close it. */
void write_contig(int fd, const char *name, int64_t len) {
    const std::string bases(1 << 20, 'A');
    const std::string header = std::string(">") + name + "\n";
    bool ok = write(fd, header.data(), header.size()) == (ssize_t)header.size();
    for (int64_t left = len; ok && left > 0; left -= (int64_t)bases.size()) {
        const size_t n = (size_t)std::min<int64_t>(left, (int64_t)bases.size());
        ok = write(fd, bases.data(), n) == (ssize_t)n;
    }
    close(fd);
}

bool large_contig_opted_in() {
    const char *opt_in = getenv("BWA_TEST_LARGE_CONTIG");
    if (opt_in != nullptr && strcmp(opt_in, "1") == 0) return true;
    MESSAGE("SKIP: no 2^31-base contig is read (set BWA_TEST_LARGE_CONTIG=1; "
            "each case peaks near 2.2 GB of memory)");
    return false;
}

}  // namespace

TEST_SUITE("unit/bns_contig_len") {

TEST_CASE("bns_contig_too_long accepts INT32_MAX bases and refuses one more") {
    bwa_tests::TempDir dir{"bns_contig_len"};
    const std::string err = dir.file("stderr.txt");
    const int status = bwa_tests::run_in_child([] {
        if (bns_contig_too_long("max", (size_t)INT32_MAX)) _exit(3);
        if (!bns_contig_too_long("big", (size_t)INT32_MAX + 1)) _exit(4);
    }, err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);
    const std::string text = read_file(err);
    CHECK(text.find("'max'") == std::string::npos);
    CHECK(text.find("contig 'big' has 2147483648 bases") != std::string::npos);
    CHECK(text.find("at most 2147483647") != std::string::npos);
}

TEST_CASE("bns_fasta2bntseq packs a contig at the limit and refuses one past it") {
    bwa_tests::TempDir dir{"bns_contig_len"};
    const std::string prefix = dir.file("ref"), err = dir.file("stderr.txt");
    const auto pack = [&](const char *fasta) {
        dir.write("ref.fa", fasta);
        const std::string fa = dir.file("ref.fa");
        return bwa_tests::run_in_child([&] {
            bns_set_max_contig_len_for_test(8);
            gzFile fp = gzopen(fa.c_str(), "r");
            if (!fp) _exit(10);
            _exit(bns_fasta2bntseq(fp, prefix.c_str(), 1) == 12 ? 0 : 11);
        }, err.c_str());
    };

    int status = pack(">a\nACGT\n>ok\nACGTACGT\n");
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);
    CHECK(exists(prefix + ".pac"));
    for (const char *suffix : {".pac", ".ann", ".amb"}) unlink((prefix + suffix).c_str());

    status = pack(">a\nACG\n>big\nACGTACGTA\n");
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    CHECK(read_file(err).find("contig 'big' has 9 bases") != std::string::npos);
    // The .pac is opened only once every contig is read, so the refusal leaves none.
    CHECK_FALSE(exists(prefix + ".pac"));
}

TEST_CASE("index --meth --force refuses a too-long contig before it removes the existing index") {
    ExistingIndex ix;
    ix.dir.write("new.fa", ">a\nACGT\n>big\nACGTACGTA\n");
    // --meth refuses from its preflight (exit 2); a plain index from add1, while
    // it packs into its staging directory (exit 1).
    const struct {
        std::vector<std::string> args;
        int exit_status;
    } runs[] = {
        {{"--meth", "--force", "-p", ix.prefix, ix.fa}, 2},
        {{"--meth", "--meth-only", "--force", "-p", ix.prefix, ix.fa}, 2},
        {{"--force", "-p", ix.prefix, ix.fa}, EXIT_FAILURE},
    };
    for (const auto &run : runs) {
        std::string command = "index";
        for (const auto &a : run.args) command += " " + a;
        CAPTURE(command);
        const int status = ix.index(8, run.args);
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == run.exit_status);
        const std::string text = read_file(ix.err);
        CHECK(text.find("contig 'big' has 9 bases") != std::string::npos);
        CHECK(text.find("cannot read a nonempty reference") == std::string::npos);
        CHECK(ix.untouched());
    }
}

}  // TEST_SUITE("unit/bns_contig_len")

TEST_SUITE("unit/bns_large_contig") {

TEST_CASE("bns_fasta2bntseq refuses a contig of 2^31 bases") {
    if (!large_contig_opted_in()) return;
    bwa_tests::TempDir dir{"bns_large_contig"};
    const std::string prefix = dir.file("ref"), err = dir.file("stderr.txt");
    const int status = bwa_tests::run_in_child([&prefix] {
        signal(SIGPIPE, SIG_IGN);
        int fds[2];
        if (pipe(fds) != 0) _exit(10);
        const int fd = fds[1];
        std::thread([fd] { write_contig(fd, "big", (int64_t)INT32_MAX + 1); }).detach();
        gzFile fp = gzdopen(fds[0], "r");
        if (!fp) _exit(11);
        bns_fasta2bntseq(fp, prefix.c_str(), 1);
    }, err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    CHECK(read_file(err).find("contig 'big' has 2147483648 bases") != std::string::npos);
    CHECK_FALSE(exists(prefix + ".pac"));
}

TEST_CASE("index --meth --force refuses a contig of 2^31 bases before it removes the existing index") {
    // The preflight once kept kseq_read's int64_t length in an int, which made a
    // contig of 2^31 bases a read error, one of 2^32-1 an early end of file, and
    // a longer one pass.
    if (!large_contig_opted_in()) return;
    ExistingIndex ix;
    REQUIRE(mkfifo(ix.fa.c_str(), 0600) == 0);
    const int status = bwa_tests::run_in_child([&ix] {
        signal(SIGPIPE, SIG_IGN);
        const std::string fa = ix.fa;
        std::thread([fa] {
            const int fd = open(fa.c_str(), O_WRONLY);
            if (fd >= 0) write_contig(fd, "big", (int64_t)INT32_MAX + 1);
        }).detach();
        exit(run_index({"--meth", "--force", "-p", ix.prefix, ix.fa}));
    }, ix.err.c_str());
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 2);
    CHECK(read_file(ix.err).find("contig 'big' has 2147483648 bases") != std::string::npos);
    CHECK(ix.untouched());
}

}  // TEST_SUITE("unit/bns_large_contig")
