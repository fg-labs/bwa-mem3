#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <getopt.h>
#include <memory>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include "FMI_search.h"        // CP_SHIFT, CP_FILENAME_SUFFIX, SA_COMPX
#include "bntseq.h"
#include "bwa_shm.h"
#include "fm_index_writer.h"   // BwtRows, fmi_bwt2bit_layout, fmi_split_sa, write_fm_index_sampled
#include "main.h"
#include "packed_text.h"
#include "system.h"
#include "utils.h"

namespace {

const char *const kCmd = "convert-index";
const char *const kRecover = "Copy the complete bwa index again, or build from the original FASTA with "
                             "`bwa-mem3 index --force`.";

// A read-only mapping of a whole file, unmapped on destruction.
class MappedFile {
public:
    MappedFile() = default;
    ~MappedFile() { if (data_ != nullptr) munmap(const_cast<uint8_t *>(data_), size_); }
    MappedFile(const MappedFile &) = delete;
    MappedFile &operator=(const MappedFile &) = delete;

    // False (with a diagnostic) if `path` cannot be mapped or is under `min_bytes`.
    bool open_path(const std::string &path, size_t min_bytes) {
        const int fd = open(path.c_str(), O_RDONLY | O_CLOEXEC);
        if (fd < 0) {
            fprintf(stderr, "[E::%s] cannot open '%s': %s\n", kCmd, path.c_str(), strerror(errno));
            return false;
        }
        if (fstat(fd, &st_) != 0 || !S_ISREG(st_.st_mode)) {
            fprintf(stderr, "[E::%s] '%s' is not a readable regular file\n", kCmd, path.c_str());
            close(fd);
            return false;
        }
        if ((uint64_t)st_.st_size < min_bytes) {
            fprintf(stderr, "[E::%s] '%s' is truncated (%lld bytes)\n", kCmd, path.c_str(),
                    (long long)st_.st_size);
            close(fd);
            return false;
        }
        void *map = mmap(nullptr, (size_t)st_.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
        const int err = errno;
        close(fd);
        if (map == MAP_FAILED) {
            fprintf(stderr, "[E::%s] cannot map '%s': %s\n", kCmd, path.c_str(), strerror(err));
            return false;
        }
        // Every byte is needed, and the walks read in random order: start reading now.
        (void)posix_madvise(map, (size_t)st_.st_size, POSIX_MADV_WILLNEED);
        data_ = (const uint8_t *)map;
        size_ = (size_t)st_.st_size;
        return true;
    }
    const uint8_t *data() const { return data_; }
    int64_t size() const { return (int64_t)size_; }
    mode_t mode() const { return st_.st_mode & 07777; }

private:
    const uint8_t *data_ = nullptr;
    size_t size_ = 0;
    struct stat st_ = {};
};

// bwa's on-disk FM-index (bwt_dump_bwt and bwt_dump_sa in bwa's bwt.c).
//   .bwt: primary, L2[1..4] (uint64 each), then per 128 bases 4 uint64 counts
//         followed by 8 uint32 of bases (16 per word, first base highest), and a
//         final set of counts.
//   .sa:  primary, L2[1..4], sample interval, text length, then the suffix-array
//         value of rows interval, 2*interval, ... (row 0's is implied).
// Rows are 0..n with row 0 the empty suffix, as in .bwt.2bit.64; the row whose
// BWT symbol is the sentinel (`primary`) is left out of the stored bases.
const int64_t kBwtHeaderBytes = 5 * 8;
const int64_t kSaHeaderBytes  = 7 * 8;
const int64_t kOccBases = 128;
const int64_t kOccWords = 16;     // uint32 per 128 bases: 8 of counts, 8 of bases

class BwaIndex final : public BwtRows {
public:
    int64_t n = 0;                // text length: twice the packed reference
    int64_t primary = 0;
    int64_t l2[5] = {0};
    int64_t interval = 0;         // a power of two
    int64_t n_samples = 0;        // rows 0, interval, 2*interval, ... <= n

    bool open_prefix(const std::string &prefix);
    mode_t mode() const { return bwt_file_.mode(); }

    // The position in the stored bases of `row`'s symbol. `row` != primary.
    int64_t stored_pos(int64_t row) const { return row - (row > primary); }

    int base_at(int64_t pos) const { return (int)(word(pos) >> ((~pos & 15) << 1) & 3); }

    // For the shared writer: a row's base, and 64 rows' bases at once.
    uint8_t base(int64_t row) const override { return row == primary ? 4 : (uint8_t)base_at(stored_pos(row)); }
    bool bases64(int64_t row, uint64_t w[2]) const override {
        // A fifth word is read whether or not the bases start inside a word, so
        // it must exist; base() serves the few rows at the end.
        if (row + 80 > n || (primary >= row && primary < row + 64)) return false;
        const int64_t pos = stored_pos(row);
        const int s = (int)(pos & 15) << 1;
        const uint64_t a = word(pos) << 32 | word(pos + 16), b = word(pos + 32) << 32 | word(pos + 48);
        w[0] = a << s | b >> 1 >> (63 - s);
        w[1] = b << s | word(pos + 64) << 31 >> (63 - s);
        return true;
    }

    // The number of bases `c` before `pos`, for `pos` in [0, n]. The block's
    // words are read in pairs; at most the final counts follow the last base, so
    // a pair never runs past the file.
    int64_t occ(int64_t pos, int c) const {
        const uint32_t *p = blocks_ + (pos >> 7) * kOccWords;
        int64_t count;
        memcpy(&count, p + 2 * c, sizeof count);
        p += 8;
        const uint64_t ones = 0x5555555555555555ULL;
        const uint64_t flip_lo = (c & 1) ? 0 : ones, flip_hi = (c & 2) ? 0 : ones;
        for (int left = (int)(pos & 127); left > 0; left -= 32, p += 2) {
            const uint64_t w = (uint64_t)p[0] << 32 | p[1];
            uint64_t match = (w ^ flip_lo) & ((w >> 1) ^ flip_hi) & ones;
            if (left < 32) match &= ~0ULL << (64 - 2 * left);
            count += __builtin_popcountll(match);
        }
        return count;
    }

    // Both halves: the header puts a block 40 bytes into a cache line, so its
    // counts and its bases are mostly on different 64-byte lines.
    void prefetch(int64_t row) const {
        const uint32_t *p = blocks_ + (stored_pos(row) >> 7) * kOccWords;
        __builtin_prefetch(p);
        __builtin_prefetch(p + 8);
    }

    // The counts closing the file, and those of the last block that holds bases,
    // agree with the header's totals.
    bool end_counts_ok() const {
        int64_t closing[4];
        memcpy(closing, bwt_file_.data() + bwt_file_.size() - (int64_t)sizeof closing, sizeof closing);
        for (int c = 0; c < 4; ++c) {
            const int64_t total = l2[c + 1] - l2[c];
            if (closing[c] != total || occ(n, c) != total) return false;
        }
        return true;
    }

    // The suffix-array value of row `s * interval`.
    int64_t sample(int64_t s) const {
        if (s == 0) return n;
        int64_t v;
        memcpy(&v, sa_file_.data() + kSaHeaderBytes + (s - 1) * 8, sizeof v);
        return v;
    }

private:
    // The 16 bases that hold `pos`, the first in the top two bits of the low half.
    uint64_t word(int64_t pos) const { return blocks_[(pos >> 7) * kOccWords + 8 + ((pos & 127) >> 4)]; }

    MappedFile bwt_file_, sa_file_;
    const uint32_t *blocks_ = nullptr;
};

bool BwaIndex::open_prefix(const std::string &prefix) {
    const std::string bwt_path = prefix + ".bwt", sa_path = prefix + ".sa";
    if (!bwt_file_.open_path(bwt_path, (size_t)kBwtHeaderBytes)) return false;
    if (!sa_file_.open_path(sa_path, (size_t)kSaHeaderBytes)) return false;

    int64_t h[5], s[7];
    memcpy(h, bwt_file_.data(), sizeof h);
    memcpy(s, sa_file_.data(), sizeof s);
    primary = h[0];
    std::copy(h + 1, h + 5, l2 + 1);
    n = l2[4];
    // .bwt.2bit.64 holds a suffix-array value in 40 bits, the top byte signed.
    bool ok = n > 0 && n < ((int64_t)1 << 39) && primary > 0 && primary <= n;
    for (int c = 0; c < 4; ++c) ok = ok && l2[c] <= l2[c + 1];
    if (ok) {
        const int64_t n_counts = (n + kOccBases - 1) / kOccBases + 1;
        ok = bwt_file_.size() == kBwtHeaderBytes + n_counts * 32 + (n + 15) / 16 * 4;
    }
    if (!ok) {
        fprintf(stderr, "[E::%s] '%s' is not a complete `bwa index` BWT: its header and size (%lld bytes) "
                "do not agree\n", kCmd, bwt_path.c_str(), (long long)bwt_file_.size());
        return false;
    }
    if (memcmp(h, s, sizeof h) != 0 || s[6] != n) {
        fprintf(stderr, "[E::%s] '%s' and '%s' are not from the same index\n", kCmd, bwt_path.c_str(),
                sa_path.c_str());
        return false;
    }
    interval = s[5];
    ok = interval > 0 && interval <= ((int64_t)1 << 30) && (interval & (interval - 1)) == 0;
    if (ok) {
        n_samples = n / interval + 1;
        ok = sa_file_.size() == kSaHeaderBytes + (n_samples - 1) * 8;
    }
    if (!ok) {
        fprintf(stderr, "[E::%s] '%s' is not a complete `bwa index` suffix array: its sample interval (%lld) "
                "and size (%lld bytes) do not agree\n", kCmd, sa_path.c_str(), (long long)interval,
                (long long)sa_file_.size());
        return false;
    }
    blocks_ = (const uint32_t *)(bwt_file_.data() + kBwtHeaderBytes);
    return true;
}

// Recount the bases against every count stored in the .bwt: the counts of each
// 128-base block plus its bases must give the next block's, from zero up to the
// header's totals (end_counts_ok, which also covers a last partial block).
// fill_samples trusts them: a wrong count in any block would send it to a row
// that does not exist. False (with a diagnostic) on a wrong count.
bool check_counts(const BwaIndex &in, const char *prefix, int n_threads) {
    const int64_t n_full = in.n / kOccBases;
    bool bad = !in.end_counts_ok();
    for (int c = 0; c < 4; ++c) bad = bad || in.occ(0, c) != 0;
#ifdef _OPENMP
    #pragma omp parallel for num_threads(n_threads) schedule(static) reduction(||: bad)
#else
    (void)n_threads;
#endif
    for (int64_t block = 0; block < n_full; ++block) {
        const int64_t last = block * kOccBases + kOccBases - 1;   // occ recounts up to 127 bases
        for (int c = 0; c < 4; ++c)
            if (in.occ(last, c) + (in.base_at(last) == c) != in.occ(last + 1, c)) bad = true;
    }
    if (bad)
        fprintf(stderr, "[E::%s] '%s.bwt' is damaged: its stored base counts do not match its bases. %s\n",
                kCmd, prefix, kRecover);
    return !bad;
}

// Fill the suffix-array samples of every row that is a multiple of 1 << sa_compx.
//
// Each LF step from a row goes to the row of the suffix one base longer, so a
// walk from each row bwa sampled to the next such row it meets (or to the
// sentinel row, whose suffix is the whole text) crosses every row once: n steps
// in all, whatever the output rate. The walks are independent. Each thread
// advances kLanes of them in turn, so that the cache misses of their occurrence
// lookups overlap.
//
// check_counts must have passed first: with the counts verified, LF is a
// permutation of the rows and every row it returns is in range. The step also
// compares the base with the reference, and the walk's end with the .sa. A walk
// that agrees throughout and `n` steps in total leave no row unchecked.
bool fill_samples(const BwaIndex &in, const char *prefix, const DoubledText &text, int sa_compx,
                  int n_threads, uint8_t *hi, uint32_t *lo) {
    const int kLanes = 32;
    const int64_t kBatch = 4096;
    const int64_t out_mask = ((int64_t)1 << sa_compx) - 1, in_mask = in.interval - 1;
    const int in_shift = __builtin_ctzll((unsigned long long)in.interval);
    std::atomic<int64_t> next{0}, total_steps{0};
    std::atomic<bool> bad{false};
#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads)
#else
    (void)n_threads;
#endif
    {
        struct Lane { int64_t row, sa; };
        Lane lanes[kLanes];
        int n_lanes = 0;
        int64_t s = 0, s_end = 0, steps = 0;

        auto store = [&](const Lane &l) {
            if ((l.row & out_mask) != 0) return;
            fmi_split_sa(l.sa, &hi[l.row >> sa_compx], &lo[l.row >> sa_compx]);
        };
        // Start the lane at the next sampled row; false when none is left.
        auto start = [&](Lane &l) {
            if (s == s_end) {
                if (bad) return false;
                s = next.fetch_add(kBatch);
                s_end = std::min(in.n_samples, s + kBatch);
                if (s >= in.n_samples) { s = s_end = 0; return false; }
            }
            l.row = s << in_shift;
            l.sa = in.sample(s);
            ++s;
            if (l.sa < 0 || l.sa > in.n) { bad = true; return false; }
            store(l);
            in.prefetch(l.row);
            return true;
        };
        // One LF step; false when the walk has ended.
        auto step = [&](Lane &l) {
            if (l.row == in.primary || l.sa == 0) {
                if (l.row != in.primary || l.sa != 0) bad = true;
                return false;
            }
            const int64_t pos = in.stored_pos(l.row);
            const int c = in.base_at(pos);
            --l.sa;
            ++steps;
            if (text.get_base(l.sa) != c) { bad = true; return false; }
            l.row = in.l2[c] + 1 + in.occ(pos, c);
            if ((l.row & in_mask) == 0) {
                if (in.sample(l.row >> in_shift) != l.sa) bad = true;
                return false;
            }
            store(l);
            in.prefetch(l.row);
            return true;
        };

        while (n_lanes < kLanes && start(lanes[n_lanes])) ++n_lanes;
        while (n_lanes > 0) {
            for (int i = 0; i < n_lanes;) {
                if (step(lanes[i]) || start(lanes[i])) ++i;
                else lanes[i] = lanes[--n_lanes];
            }
        }
        total_steps += steps;
    }
    if (!bad && total_steps == in.n) return true;
    fprintf(stderr, "[E::%s] the .bwt, .sa and .pac at '%s' do not describe the same reference, or one is "
            "damaged. %s\n", kCmd, prefix, kRecover);
    return false;
}

void convert_usage() {
    fprintf(stderr, "Usage: bwa-mem3 convert-index [-u INT] [-t INT] [--force] <idxbase>\n");
    fprintf(stderr, "\n"
            "Write <idxbase>.bwt.2bit.64 from an index built by the original `bwa index`\n"
            "(<idxbase>.bwt and <idxbase>.sa), without the FASTA and without rebuilding.\n"
            "The .pac, .ann and .amb files are shared by both indexes and are not changed,\n"
            "and `bwa` can still use its own index. The result is byte-identical to\n"
            "`bwa-mem3 index` over the same packed reference; the whole BWT is checked\n"
            "against the .sa and .pac before anything is published.\n\n"
            "  -u INT             SA sample rate 1/(1<<INT), in [0,6] [3]\n"
            "  -t, --threads INT  worker threads [auto: detected cores, cgroup-aware]\n"
            "      --force        replace an existing <idxbase>.bwt.2bit.64\n"
            "  -h, --help         print this help message and exit\n\n"
            "The write is atomic (temp file + rename).\n");
}

// Parse all of `arg` as an integer in [lo, hi].
bool parse_int(const char *arg, long lo, long hi, int *out) {
    char *end = nullptr;
    errno = 0;
    const long v = strtol(arg, &end, 10);
    if (errno != 0 || end == arg || *end != '\0' || v < lo || v > hi) return false;
    *out = (int)v;
    return true;
}

// Write <prefix>.bwt.2bit.64 from the FM-index `bwa index` built at the same
// prefix (<prefix>.bwt and <prefix>.sa), without sorting any suffixes. The two
// tools hold the same BWT over the same text (the packed reference followed by
// its reverse complement), so this only re-lays-out the BWT and fills in the
// suffix-array samples bwa does not store. <prefix>.pac/.ann/.amb are read, and
// shared by both indexes.
//
// Every check below runs before anything is written. Together they prove that
// the result is the index of <prefix>.pac, i.e. the file `index -u sa_compx`
// writes for that packed reference:
//   - each occurrence count stored in the .bwt equals a recount of its bases;
//   - an LF walk over all rows spells the text of <prefix>.pac backwards,
//     visits every text position exactly once, and meets every stored
//     suffix-array sample at the position the .sa gives it.
//
// The writer `index` uses then lays the file out, in a temporary sibling that it
// renames into place, so a failed run leaves no partial index and an existing
// one untouched. An existing output is refused unless `force`. Returns 0 on
// success, 1 on any other failure (with a diagnostic); an unreadable
// .ann, .amb or .pac, or a failed write, exits the process with one.
// `sa_compx` is in [0, CP_SHIFT]; `n_threads` >= 1.
int bwa_index_convert(const char *prefix, int sa_compx, int n_threads, bool force) {
    const double t0 = realtime();
    const std::string base(prefix), out_path = base + CP_FILENAME_SUFFIX;
    struct stat st;
    bool replacing = false;
    if (lstat(out_path.c_str(), &st) == 0) {
        if (!S_ISREG(st.st_mode)) {
            fprintf(stderr, "[E::%s] '%s' exists and is not a regular file\n", kCmd, out_path.c_str());
            return 1;
        }
        if (!force) {
            fprintf(stderr, "[E::%s] '%s' exists; use --force to replace it\n", kCmd, out_path.c_str());
            return 1;
        }
        replacing = true;
        // rename() would leave an input that is a symbolic link to the output
        // naming the new index, its own data gone. A hard link keeps its data.
        const std::unique_ptr<char, decltype(&free)> out_real(realpath(out_path.c_str(), nullptr), &free);
        for (const char *ext : {".bwt", ".sa", ".pac", ".ann", ".amb"}) {
            const std::string in_path = base + ext;
            const std::unique_ptr<char, decltype(&free)> in_real(realpath(in_path.c_str(), nullptr), &free);
            if (out_real && in_real && strcmp(out_real.get(), in_real.get()) == 0) {
                fprintf(stderr, "[E::%s] '%s' is a symbolic link to the output, '%s': replacing that would "
                        "destroy it\n", kCmd, in_path.c_str(), out_path.c_str());
                return 1;
            }
        }
    } else if (errno != ENOENT) {
        fprintf(stderr, "[E::%s] cannot inspect '%s': %s\n", kCmd, out_path.c_str(), strerror(errno));
        return 1;
    }
    // The writer creates its file only after the checks, which take minutes on a
    // human genome: find a directory it cannot write to now.
    const size_t slash = out_path.rfind('/');
    const std::string dir = slash == std::string::npos ? "." : out_path.substr(0, slash + 1);
    if (access(dir.c_str(), W_OK | X_OK) != 0) {
        fprintf(stderr, "[E::%s] cannot write to '%s': %s\n", kCmd, dir.c_str(), strerror(errno));
        return 1;
    }

    BwaIndex in;
    if (!in.open_prefix(base)) return 1;
    const std::string pac_path = base + ".pac";
    int64_t l_pac = 0;
    {
        bntseq_t *bns = bns_restore_core((base + ".ann").c_str(), (base + ".amb").c_str(), pac_path.c_str());
        l_pac = bns->l_pac;
        const bool ok = bns_pac_fp_size_ok(kCmd, pac_path.c_str(), bns->fp_pac, l_pac) != 0;
        bns_destroy(bns);
        if (!ok) return 1;
    }
    if (l_pac <= 0 || in.n != 2 * l_pac) {
        fprintf(stderr, "[E::%s] '%s.bwt' indexes %lld bases, but '%s.ann' describes a reference of %lld "
                "(expected twice that)\n", kCmd, prefix, (long long)in.n, prefix, (long long)l_pac);
        return 1;
    }
    const PackedText pac(pac_path, l_pac);
    // PackedText expects a linear scan; the walks read it in random order.
    (void)posix_madvise(const_cast<uint8_t *>(pac.data()), (size_t)((l_pac + 3) / 4), POSIX_MADV_NORMAL);
    (void)posix_madvise(const_cast<uint8_t *>(pac.data()), (size_t)((l_pac + 3) / 4), POSIX_MADV_WILLNEED);
    const DoubledText text(pac);

    const int64_t n_rows = in.n + 1;
    const int64_t n_out = fmi_bwt2bit_layout(n_rows, sa_compx).sa_sample_count;
    // 5 bytes per output sample.
    std::unique_ptr<uint8_t, decltype(&free)> hi((uint8_t *)calloc((size_t)n_out, 1), &free);
    std::unique_ptr<uint32_t, decltype(&free)> lo((uint32_t *)calloc((size_t)n_out, 4), &free);
    if (!hi || !lo) {
        fprintf(stderr, "[E::%s] out of memory: %lld bytes for the suffix-array samples; a larger -u needs less\n",
                kCmd, (long long)n_out * 5);
        return 1;
    }

    fprintf(stderr, "[M::%s] converting %s.bwt and %s.sa (%lld rows, SA rate 1/%lld -> 1/%d) with %d thread%s\n",
            kCmd, prefix, prefix, (long long)n_rows, (long long)in.interval, 1 << sa_compx, n_threads,
            n_threads == 1 ? "" : "s");
    if (!check_counts(in, prefix, n_threads)) return 1;
    fprintf(stderr, "[M::%s] stored base counts checked in %.1f s\n", kCmd, realtime() - t0);
    const double t1 = realtime();
    if (!fill_samples(in, prefix, text, sa_compx, n_threads, hi.get(), lo.get())) return 1;
    fprintf(stderr, "[M::%s] suffix-array samples filled and index checked in %.1f s\n", kCmd, realtime() - t1);

    // A replaced index keeps its mode, as under re-sa; a new one is as private as
    // the .bwt it comes from.
    const mode_t mode = replacing ? (st.st_mode & 07777) : (in.mode() | S_IRUSR | S_IWUSR);
    write_fm_index_sampled(out_path.c_str(), in, in.n, in.l2, hi.get(), lo.get(), sa_compx, n_threads, (int)mode);
    fprintf(stderr, "[M::%s] wrote %s in %.1f s\n", kCmd, out_path.c_str(), realtime() - t0);
    return 0;
}

} // namespace

int main_convert_index(int argc, char *argv[]) // the "convert-index" command
{
    int c, sa_compx = SA_COMPX;
    const int n_cpu = bwa::detect_cpu_count();
    int n_threads = n_cpu > 0 ? n_cpu : 1;
    bool force = false;
    static struct option long_opts[] = {
        {"threads", required_argument, 0, 't'},
        {"force",   no_argument,       0, 1000},
        {"help",    no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };
    while ((c = getopt_long(argc, argv, "u:t:h", long_opts, NULL)) >= 0) {
        if (c == 'u') {
            if (!parse_int(optarg, 0, CP_SHIFT, &sa_compx)) {
                fprintf(stderr, "[E::%s] -u must be an integer in [0,%d], got '%s'\n", kCmd, CP_SHIFT, optarg);
                return 1;
            }
        } else if (c == 't') {
            if (!parse_int(optarg, 1, 4096, &n_threads)) {
                fprintf(stderr, "[E::%s] -t must be an integer in [1,4096], got '%s'\n", kCmd, optarg);
                return 1;
            }
        } else if (c == 1000) {
            force = true;
        } else if (c == 'h') {
            convert_usage();
            return 0;
        } else {
            convert_usage();
            return 1;
        }
    }
    if (optind + 1 != argc) {
        convert_usage();
        return 1;
    }
    const char *prefix = argv[optind];
    const int rc = bwa_index_convert(prefix, sa_compx, n_threads, force);
    if (rc == 0 && bwa_shm_test(prefix) == 1)
        fprintf(stderr, "[W::%s] an index of this name is staged in shared memory and was not changed; run "
                "`bwa-mem3 shm -d` and stage again to use the new file\n", kCmd);
    return rc;
}
