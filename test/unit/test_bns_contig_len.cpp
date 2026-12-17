// Unit tests for the refusal of a contig longer than an index can hold.
//
// The .ann stores a contig's length as int32_t, so a contig of more than
// INT32_MAX bases used to be packed with a negative length (and wrong offsets
// for the contigs after it) by an index build that exited 0. Every reader of
// the reference FASTA at index time asks bns_contig_too_long: add1, inside
// bns_fasta2bntseq, and the two `index --meth` readers that run before an
// existing index is removed under --force: the preflight (fasta_count_bases)
// and the seed FASTA writer (meth_write_seed_fasta).
//
// These cases lower the limit through bns_set_max_contig_len_for_test, so each
// caller is reached with a FASTA of a few bases, and check the real limit on
// the helper alone. integration/bns_large_contig feeds real 2^31-base contigs
// (see TESTING.md).

#include "doctest/doctest.h"
#include "run_in_child.h"
#include "temp_dir.h"

#include "bntseq.h"
#include "main.h"

#include <climits>
#include <cstdint>
#include <cstdlib>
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
     * its wait status. exit(), not _exit(), so the index's own cleanup runs.
     * `before`, if given, runs first in the child. */
    template <typename Before = void (*)()>
    int index(int64_t limit, const std::vector<std::string> &args, Before before = [] {}) const {
        return bwa_tests::run_in_child([&] {
            before();
            bns_set_max_contig_len_for_test(limit);
            exit(run_index(args));
        }, err.c_str());
    }
};

bool write_all(int fd, const std::string &text) {
    return write(fd, text.data(), text.size()) == (ssize_t)text.size();
}

/* A file whose first open reads `first` and every later open reads `later`,
 * as a FASTA rewritten between two reads would: `path` is a symlink to a FIFO,
 * and serve() (run in the process that reads `path`) starts a thread that,
 * once the first reader has opened the FIFO and before it writes `first`,
 * repoints `path` at a regular file holding `later`. The handoff needs no
 * timing: the repoint happens while the first reader is still reading, so a
 * reader that opens `path` after the first has finished cannot reach the FIFO.
 * If the handoff itself fails, the thread ends the process with status 99:
 * otherwise `path` would still name the FIFO, and the second open would wait
 * forever for a writer. The link targets are file names, not `p`-based paths,
 * so the links also resolve when the temporary directory is a relative path. */
struct SwappingFile {
    std::string path, fifo, later_file, next;

    explicit SwappingFile(const std::string &p)
        : path(p), fifo(p + ".fifo"), later_file(p + ".later"), next(p + ".next") {}
    static std::string name_of(const std::string &p) { return p.substr(p.find_last_of('/') + 1); }
    bool make(const std::string &later) const {
        std::ofstream(later_file) << later;
        return mkfifo(fifo.c_str(), 0600) == 0 && symlink(name_of(fifo).c_str(), path.c_str()) == 0;
    }
    void serve(const std::string &first) const {
        const SwappingFile self = *this;
        std::thread([self, first] {
            const int fd = open(self.fifo.c_str(), O_WRONLY);  // blocks until the first reader opens
            if (fd < 0 || symlink(name_of(self.later_file).c_str(), self.next.c_str()) != 0 ||
                rename(self.next.c_str(), self.path.c_str()) != 0)
                _exit(99);
            write_all(fd, first);
            close(fd);
        }).detach();
    }
};

}  // namespace

TEST_SUITE("unit/bns_contig_len") {

TEST_CASE("bns_contig_too_long accepts INT32_MAX bases and refuses one more") {
    bwa_tests::TempDir dir{"bns_contig_len"};
    const std::string err = dir.file("stderr.txt");
    const int status = bwa_tests::run_in_child([] {
        if (bns_contig_too_long(bns_fasta_header("max", 3, NULL, 0), (size_t)INT32_MAX)) _exit(3);
        if (!bns_contig_too_long(bns_fasta_header("big", 3, NULL, 0), (size_t)INT32_MAX + 1)) _exit(4);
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
            _exit(bns_fasta2bntseq(fp, prefix.c_str()) == 12 ? 0 : 11);
        }, err.c_str());
    };

    int status = pack(">a\nACGT\n>ok\nACGTACGT\n");
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);
    CHECK(exists(prefix + ".pac"));
    for (const char *suffix : {".pac", ".ann", ".amb"}) unlink((prefix + suffix).c_str());

    status = pack(">a\nACG\n> big desc\nACGTACGTA\n");
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
    CHECK(read_file(err).find("contig 'big' has 9 bases") != std::string::npos);
    // The .pac is opened only once every contig is read, so the refusal leaves none.
    CHECK_FALSE(exists(prefix + ".pac"));
}

TEST_CASE("bns_fasta2bntseq refuses a malformed record or truncated gzip instead of packing the contigs before it") {
    // kseq_read returns -2 for a FASTQ record whose quality string is missing or
    // of the wrong length, and zlib reports a truncated gzip stream through
    // gzerror only. Either used to end the read as if at end of file, so the
    // contigs read so far were packed and the build exited 0.
    bwa_tests::TempDir dir{"bns_contig_len"};
    const std::string prefix = dir.file("ref"), err = dir.file("stderr.txt");
    const std::string fa = dir.file("ref.fa"), gz = dir.file("ref.fa.gz");

    std::string big;  // incompressible enough that a truncation cuts into the stream
    for (uint32_t i = 0, x = 1; i < 20000; ++i) {
        x = x * 1103515245u + 12345u;
        big += "ACGT"[(x >> 16) & 3];
    }
    {
        gzFile out = gzopen(gz.c_str(), "wb");
        REQUIRE(out != nullptr);
        const std::string text = ">a\nACGT\n>b\n" + big + "\n";
        REQUIRE(gzwrite(out, text.data(), (unsigned)text.size()) == (int)text.size());
        REQUIRE(gzclose(out) == Z_OK);
        struct stat st;
        REQUIRE(stat(gz.c_str(), &st) == 0);
        REQUIRE(truncate(gz.c_str(), st.st_size / 2) == 0);
    }

    for (const std::string input : {"malformed", "truncated"}) {
        CAPTURE(input);
        const bool malformed = input == "malformed";
        if (malformed) dir.write("ref.fa", ">a\nACGT\n@b\nACGT\n+\nAC\n");
        const std::string path = malformed ? fa : gz;
        const int status = bwa_tests::run_in_child([&] {
            gzFile fp = gzopen(path.c_str(), "r");
            if (!fp) _exit(10);
            bns_fasta2bntseq(fp, prefix.c_str());
            _exit(0);
        }, err.c_str());
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == EXIT_FAILURE);
        CHECK(read_file(err).find("cannot read the reference FASTA") != std::string::npos);
        CHECK_FALSE(exists(prefix + ".pac"));
    }
}

TEST_CASE("index --meth --force refuses a too-long contig before it removes the existing index") {
    ExistingIndex ix;
    // A blank-led header: the message has the name the index would store.
    ix.dir.write("new.fa", ">a\nACGT\n> big desc\nACGTACGTA\n");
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

TEST_CASE("index --meth --force refuses a contig that grows past the limit after the preflight") {
    // The seed FASTA writer reads the reference again, after the preflight. If
    // the file changed in between to hold a too-long contig, the writer must
    // refuse it too, still before the existing index is removed: otherwise the
    // build removed it and only then refused, in the original or seed pack.
    for (const bool meth_only : {false, true}) {
        CAPTURE(meth_only);
        ExistingIndex ix;
        const SwappingFile fa{ix.fa};
        REQUIRE(fa.make(">a\nACGT\n> big desc\nACGTACGTA\n"));
        std::vector<std::string> args = {"--meth", "--force", "-p", ix.prefix, ix.fa};
        if (meth_only) args.insert(args.begin() + 1, "--meth-only");
        const int status = ix.index(8, args, [&fa] { fa.serve(">a\nACGT\n"); });
        REQUIRE(WIFEXITED(status));
        CHECK(WEXITSTATUS(status) == 2);
        const std::string text = read_file(ix.err);
        // The refusal came from the seed writer, after the preflight passed.
        const size_t seed = text.find("writing fresh seed FASTA");
        const size_t refusal = text.find("contig 'big' has 9 bases");
        REQUIRE(seed != std::string::npos);
        CHECK(refusal != std::string::npos);
        CHECK(refusal > seed);
        CHECK(text.find("failed reading or writing methylation conversion") == std::string::npos);
        CHECK(ix.untouched());
    }
}

}  // TEST_SUITE("unit/bns_contig_len")
