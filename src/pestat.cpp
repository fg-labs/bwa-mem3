/* `bwa-mem3 pestat`: estimate the paired-end insert-size distribution once, from a
 * read-name-hash sample of the whole input, and write it for `mem
 * --insert-size-file`. See pestat.h for the file format. */

#include "pestat.h"

#include <errno.h>
#include <fcntl.h>
#include <getopt.h>
#include <limits.h>
#include <math.h>
#include <signal.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "FMI_search.h"
#include "aln_input.h"
#include "bntseq.h"
#include "bwa_shm.h"
#include "fast_reader.h"
#include "fast_reader_bseq.h"
#include "fastmap.h"
#include "kthread.h"
#include "macro.h"
#include "main.h"
#include "meth_opts.h"
#include "pestat_sample.h"
#include "read_arena.h"
#include "strict_parse.h"
#include "version.h"

static void pestat_usage(void)
{
    fprintf(stderr,
            "Usage: bwa-mem3 pestat [options] <idxbase> <in1.fq> <in2.fq>\n"
            "\n"
            "Estimate the paired-end insert-size distribution once, from a sample of the\n"
            "whole input, and write it for `bwa-mem3 mem --insert-size-file`. mem otherwise\n"
            "estimates it per batch, so its estimate can depend on -K, -t and input order.\n"
            "\n"
            "Pairs are chosen by the read-name hash `samtools view -s` uses, so the sample\n"
            "does not depend on input order. The sampled pairs are aligned with mem's\n"
            "default settings, and mem's estimator runs once over all of them.\n"
            "\n"
            "Options:\n"
            "  -n INT          sample the INT pairs with the lowest name hash, 1 to\n"
            "                  1073741823 [100000]\n"
            "  -s FLOAT        sample the fraction FLOAT of pairs, in (0, 1], by the\n"
            "                  `samtools view -s` rule; every sampled pair (names and\n"
            "                  bases) is held in memory. Not with -n\n"
            "  --seed INT      hash seed, -2147483648 to 4294967295, taken modulo 2^32 [0].\n"
            "                  At 0, -s keeps exactly the pairs `samtools view -s 0.FRAC`\n"
            "                  keeps; samtools replaces any other seed with the C library's\n"
            "                  rand(), which differs by platform\n"
            "  --meth[=MODE]   align the sample as `mem --meth[=MODE]` does (the <idxbase>.meth\n"
            "                  index, the read conversion and the --meth scoring defaults),\n"
            "                  for `mem --meth --insert-size-file`. MODE: emseq (default), taps\n"
            "                  or 5base\n"
            "  -t INT          number of threads for the alignment, 1 to %d; the input is\n"
            "                  read and sampled on one thread [1]\n"
            "  -o FILE         write the insert-size file to FILE; - for stdout [stdout]\n"
            "  -h, --help      print this help message and exit\n"
            "\n"
            "The output lists all four orientations (FF, FR, RF, RR) with their proper-pair\n"
            "bounds, mean, standard deviation and whether too few pairs were found. The\n"
            "equivalent FR-only `-I` option is printed to stderr. Inputs are read once, in\n"
            "one pass, so a pipe or stdin works; the two files must list the same pairs in\n"
            "the same order.\n"
            "\n"
            "-o FILE is written to a temporary file beside it (beside the file a symlink\n"
            "points to, for a symlink) and renamed over it, so a run that fails, even\n"
            "while writing, leaves an existing FILE as it was. The replaced file keeps its\n"
            "permission bits, not its owner, group, ACLs or other hard links. A device, a\n"
            "FIFO or a path in /dev or /proc such as /dev/stdout is opened for writing as\n"
            "mem -o opens its output. A FILE whose directory refuses a temporary file is\n"
            "an error, as is a FILE that is an input (stdin included), the reference, an\n"
            "index file or the shared-memory segment a staged index is in. FILE is assumed\n"
            "not to be changed by anything else during the run.\n", MAX_THREADS);
}

/* One sampled read pair. Only what alignment reads is kept: the name (for the
 * hash and order) and both mates' bases. */
struct PestatPair {
    uint32_t    hash;
    std::string name, seq1, seq2;
};

/* The sampled pair for mates r1 and r2. The bases are copied by length: l_seq,
 * not a terminator, is a read's length (the reader keeps a sequence line's NUL
 * byte), so pestat aligns the bases mem aligns. */
static PestatPair pestat_pair_from_mates(uint32_t hash, const bseq1_t *r1, const bseq1_t *r2)
{
    return PestatPair{ hash, r1->name, std::string(r1->seq, (size_t)r1->l_seq),
                       std::string(r2->seq, (size_t)r2->l_seq) };
}

/* A total order on pairs: hash, then name, then bases. The sample and its order
 * are therefore the same however the input is ordered. */
static bool pestat_pair_less(const PestatPair &a, const PestatPair &b)
{
    if (a.hash != b.hash) return a.hash < b.hash;
    int c = a.name.compare(b.name);
    if (c != 0) return c < 0;
    c = a.seq1.compare(b.seq1);
    if (c != 0) return c < 0;
    return a.seq2 < b.seq2;
}

typedef struct {
    int64_t  n_pairs;   /* -n; 0 when -s is used */
    double   frac;      /* -s; 0 when -n is used */
    uint32_t seed;
} pestat_sample_opt_t;

/* The aligner counts reads in an int, so one run aligns at most this many pairs. */
static const size_t PESTAT_MAX_PAIRS = (size_t)(INT_MAX / 2);

/* kopen `fn`, or print why it could not be opened and return NULL. kopen sets
 * errno reliably only for a local path; a URL or `<cmd` gets a hint instead. */
static void *pestat_kopen(const char *fn, int *fd)
{
    const bool local = kopen_is_local_path(fn) || strcmp(fn, "-") == 0;
    errno = 0;
    void *ko = kopen(fn, fd);
    if (ko != NULL) return ko;
    if (local && errno != 0)
        fprintf(stderr, "ERROR: cannot open '%s': %s\n", fn, strerror(errno));
    else
        fprintf(stderr, "ERROR: cannot open '%s'%s\n", fn, local ? "" : " (check the URL or command)");
    return NULL;
}

/* 0, or -1 after printing an ERROR: line if either input is SAM, BAM or CRAM,
 * by the rule mem uses (aln_input.h) on the parser's first buffer. Call it
 * before the first record is read. A decode error is left to that read. */
static int pestat_refuse_alignments(const char *fn1, void *ks1, const char *fn2, void *ks2)
{
    const char *const fn[2] = { fn1, fn2 };
    void *const ks[2] = { ks1, ks2 };
    for (int k = 0; k < 2; ++k) {
        const unsigned char *buf = NULL;
        int at_end = 0;
        const int64_t n = fast_kseq_peek(ks[k], &buf, &at_end);
        if (n < 0) return 0;
        const char *fmt = aln_input_format(buf, (size_t)n, at_end);
        if (fmt == NULL) continue;
        fprintf(stderr, "ERROR: input '%s' is %s, not FASTQ or FASTA. Convert it with samtools: "
                        "'samtools fastq -1 R1.fq -2 R2.fq -0 /dev/null -s /dev/null in.%s' "
                        "(run 'samtools collate' first if mates are not adjacent)\n",
                fn[k], fmt, aln_input_ext(fmt));
        return -1;
    }
    return 0;
}

/* Read both inputs once and return the sample, sorted by pestat_pair_less.
 * Returns 0, or -1 after printing an ERROR: line. *n_read gets the pairs read,
 * and ids[0..1] the fstat of what each mate's descriptor reads (zeroed when it
 * cannot be had), so -o is compared with the files read, not with what their
 * paths named at the start. */
static int pestat_sample_inputs(const char *fn1, const char *fn2, const pestat_sample_opt_t *so,
                                std::vector<PestatPair> *sample, int64_t *n_read,
                                struct stat ids[2])
{
    int fd1 = -1, fd2 = -1, rc = 0;
    const char *fr_err = NULL;
    memset(ids, 0, 2 * sizeof(ids[0]));
    void *ko1 = pestat_kopen(fn1, &fd1);
    if (ko1 == NULL) return -1;
    if (fd1 >= 0 && fstat(fd1, &ids[0]) != 0) memset(&ids[0], 0, sizeof(ids[0]));
    fast_reader_t *fr1 = fast_reader_dopen(fd1, &fr_err);
    if (fr1 == NULL) {
        fprintf(stderr, "ERROR: '%s': %s\n", fn1, fr_err ? fr_err : "cannot read");
        kclose(ko1);
        return -1;
    }
    void *ko2 = pestat_kopen(fn2, &fd2);
    if (ko2 == NULL) {
        fast_reader_close(fr1);
        kclose(ko1);
        return -1;
    }
    if (fd2 >= 0 && fstat(fd2, &ids[1]) != 0) memset(&ids[1], 0, sizeof(ids[1]));
    fast_reader_t *fr2 = fast_reader_dopen(fd2, &fr_err);
    if (fr2 == NULL) {
        fprintf(stderr, "ERROR: '%s': %s\n", fn2, fr_err ? fr_err : "cannot read");
        fast_reader_close(fr1);
        kclose(ko1);
        kclose(ko2);
        return -1;
    }
    void *ks1 = fast_kseq_init(fr1), *ks2 = fast_kseq_init(fr2);

    /* -n: *sample is a max-heap (std::push_heap) of the n_pairs smallest pairs
     * seen so far; its top, front(), is the largest of them. */
    /* Hold the reader's input errors (a malformed record, or files that hold
     * different numbers of reads), so the inputs can be closed before they are
     * reported; they fail the run as in mem. */
    bseq_diag_t diag;
    memset(&diag, 0, sizeof(diag));
    bseq_diag_install(&diag);
    *n_read = 0;
    rc = pestat_refuse_alignments(fn1, ks1, fn2, ks2);
    while (rc == 0) {
        int n = 0;
        int64_t bases = 0;
        read_arena_t *arena = NULL;
        bseq1_t *seqs = bseq_read_fast(10000000, &n, ks1, ks2, &bases, &arena, 0);
        if (diag.fatal) {
            /* Print what bseq_diag_replay would, without its exit: the inputs
             * are closed below, which stops and reaps a `<cmd` producer that
             * closed its output but is still running. */
            if (diag.len > 0) fwrite(diag.text, 1, diag.len, stderr);
            fprintf(stderr, "[%s] %s\n", diag.fatal_where, diag.fatal_msg);
            rc = -1;
        }
        for (int i = 0; i + 1 < n; i += 2) {
            const bseq1_t *r1 = &seqs[i], *r2 = &seqs[i + 1];
            if (rc == 0 && strcmp(r1->name, r2->name) != 0) {
                fprintf(stderr, "ERROR: pair %lld has different read names in the two files "
                                "('%s' and '%s'); the files must list the same pairs in the "
                                "same order\n", (long long)(*n_read + 1), r1->name, r2->name);
                rc = -1;
            }
            if (rc != 0) break;
            ++*n_read;
            const uint32_t h = pestat_name_hash(r1->name, so->seed);
            if (so->frac > 0.) {
                if (pestat_hash_keeps_fraction(h, so->frac)) {
                    if (sample->size() >= PESTAT_MAX_PAIRS) {
                        fprintf(stderr, "ERROR: more than %zu pairs were sampled, more than one "
                                        "run can align; lower -s or use -n\n", PESTAT_MAX_PAIRS);
                        rc = -1;
                        break;
                    }
                    sample->push_back(pestat_pair_from_mates(h, r1, r2));
                }
            } else if ((int64_t)sample->size() < so->n_pairs) {
                sample->push_back(pestat_pair_from_mates(h, r1, r2));
                std::push_heap(sample->begin(), sample->end(), pestat_pair_less);
            } else if (h <= sample->front().hash) {   /* cheap reject before building strings */
                PestatPair p = pestat_pair_from_mates(h, r1, r2);
                if (pestat_pair_less(p, sample->front())) {
                    std::pop_heap(sample->begin(), sample->end(), pestat_pair_less);
                    sample->back() = std::move(p);
                    std::push_heap(sample->begin(), sample->end(), pestat_pair_less);
                }
            }
        }
        for (int i = 0; i < n; ++i) free(seqs[i].comment);
        free(seqs);
        if (arena != NULL) read_arena_destroy(arena);
        if (n == 0) break;
    }
    bseq_diag_install(NULL);
    bseq_diag_free(&diag);
    fast_kseq_destroy(ks1);
    fast_kseq_destroy(ks2);
    fast_reader_close(fr1);
    fast_reader_close(fr2);
    /* kclose reaps a `<cmd` producer and returns its exit status. */
    const int st1 = kclose(ko1), st2 = kclose(ko2);
    if (rc == 0 && st1 != 0) {
        fprintf(stderr, "ERROR: input command `%s' exited with status %d\n", fn1, st1);
        rc = -1;
    }
    if (rc == 0 && st2 != 0) {
        fprintf(stderr, "ERROR: input command `%s' exited with status %d\n", fn2, st2);
        rc = -1;
    }
    if (rc != 0) return -1;
    std::sort(sample->begin(), sample->end(), pestat_pair_less);
    return 0;
}

/* The index prefixes: the FM index aligned against and, under --meth, the
 * original reference beside it (mem's rule: <idxbase>.meth is the seed index,
 * <idxbase> the original; an <idxbase> ending in .meth names the seed index). */
typedef struct pestat_index_t {
    std::string seed;   /* the FM index */
    std::string orig;   /* --meth only: the original reference; empty otherwise */
    bool staged = false;   /* staged with `bwa-mem3 shm`: no disk file is read */
} pestat_index_t;

/* Align the sample as mem aligns a batch, with the finished options `opt`, and
 * run mem's estimator once over it. Returns 0, or -1 after printing an error. */
static int pestat_estimate(const pestat_index_t *ix, mem_opt_t *opt, std::vector<PestatPair> &sample,
                           mem_pestat_t pes[4])
{
    const int n_threads = opt->n_threads;
    FMI_search *fmi = mem_fmi_open(ix->seed.c_str(), false, false, __func__);
    /* As main_mem: under --meth the seed index's pac is never read. */
    fmi->load_index(/*load_pac=*/!opt->meth_mode, n_threads, /*build_seed_jump=*/true,
                    BWAMEM_HUGETLB_OFF);
    mem_init_lockstep(fmi, n_threads, __func__);
    bntseq_t *orig_bns = NULL;
    uint8_t *orig_pac = NULL;
    if (opt->meth_mode &&
        mem_meth_attach_orig_ref(fmi, ix->orig.c_str(), ix->seed.c_str(), n_threads, &orig_bns,
                                 &orig_pac, __func__) != 0) {
        delete fmi;
        return -1;
    }

    /* As main_mem: the --meth seed prune's ALT realign needs the .alt marks,
     * kept until the estimate is done. */
    std::unique_ptr<uint8_t[]> meth_prune_alt = mem_meth_prune_alt_marks(opt, orig_bns);
    opt->meth_prune_alt = meth_prune_alt.get();

    const int n = (int)(sample.size() * 2);
    std::vector<bseq1_t> seqs((size_t)n);
    /* --meth: the original bases of each projected read (mem_meth_project_read). */
    read_arena_t *orig_arena = opt->meth_mode ? read_arena_create() : NULL;
    for (int i = 0; i < n; ++i) {
        PestatPair &p = sample[(size_t)(i >> 1)];
        std::string &s = (i & 1) ? p.seq2 : p.seq1;
        bseq1_t *b = &seqs[(size_t)i];
        memset(b, 0, sizeof(*b));
        b->id = i;
        b->l_seq = (int)s.size();
        /* &str[0]: the string's own buffer, writable, size() bytes and a
         * terminator, and valid for an empty string too. */
        b->name = &p.name[0];
        b->seq = &s[0];
        b->meth_base_ot = -1;
        if (opt->meth_mode) mem_meth_project_read(b, i & 1, orig_arena);
    }

    /* As mem: the worker is sized by the FM index's reference, and under --meth
     * the estimator measures inserts on the original reference. */
    const int64_t seed_l_pac = fmi->idx->bns->l_pac;
    const int64_t l_pac = opt->meth_mode ? orig_bns->l_pac : seed_l_pac;
    /* worker_t holds per-thread arrays; it is a plain struct, zeroed on the heap. */
    worker_t *w = (worker_t *)calloc(1, sizeof(worker_t));
    xassert(w != NULL, "out of memory: worker_t");
    worker_alloc_ref(opt, *w, n, n_threads, seed_l_pac);
    w->fmi = fmi;
    w->ref_string = NULL;   /* reference bases come from .pac on demand, as in mem */
    w->mmc.ref_string = NULL;
    w->meth_orig_bns = orig_bns;
    w->meth_orig_pac = orig_pac;
    w->meth_orig_ref_string = NULL;

    /* Align in slices of mem's batch size, which bounds the aligner's per-slice
     * scratch. The reads and their regions are held for the whole sample (the
     * estimator runs over all of them), so memory still grows with the sample.
     * Each read is aligned on its own and its id is its index in the sorted
     * sample, so how the sample is cut does not change the result. */
    const int64_t slice_bases = (int64_t)opt->chunk_size * n_threads;
    std::vector<int> slice_ends;
    for (int end = 0; end < n;) {
        int64_t bases = 0;
        while (end < n && bases < slice_bases) {
            bases += seqs[(size_t)end].l_seq + seqs[(size_t)end + 1].l_seq;
            end += 2;
        }
        slice_ends.push_back(end);
    }
    fprintf(stderr, "[M::%s] aligning %d sampled pairs in %zu slice%s of up to %lld bases\n",
            __func__, n / 2, slice_ends.size(), slice_ends.size() == 1 ? "" : "s",
            (long long)slice_bases);
    for (size_t k = 0, off = 0; k < slice_ends.size(); off = (size_t)slice_ends[k++]) {
        const int end = slice_ends[k];
        mem_align_cohort_slice(opt, (int)off, end - (int)off, seqs.data() + off, w->regs + off,
                               NULL, *w);
    }
    fprintf(stderr, "[M::%s] inferring the insert-size distribution from %d sampled pairs, "
            "l_pac: %lld\n", __func__, n / 2, (long long)l_pac);
    mem_pestat_par(opt, l_pac, n, w->regs, pes, w->nthreads);
    opt->meth_prune_alt = NULL;   /* the marks go with this function */

    for (int i = 0; i < n; ++i) mem_alnreg_v_free(&w->regs[i]);
    worker_free(*w, n_threads);
    free(w);
    kt_pool_destroy();
    if (orig_arena != NULL) read_arena_destroy(orig_arena);
    if (orig_pac != NULL) free(orig_pac);
    if (orig_bns != NULL) bns_destroy(orig_bns);
    delete fmi;
    return 0;
}

/* Whether `prefix` + each of `suffixes` is readable, so a mistyped prefix fails
 * before the input is read rather than after. */
static int pestat_index_present(const std::string &prefix, std::initializer_list<const char *> suffixes,
                                const char *build_cmd)
{
    for (const char *sfx : suffixes) {
        std::string path = prefix + sfx;
        if (access(path.c_str(), R_OK) != 0) {
            fprintf(stderr, "ERROR: cannot read index file '%s': %s (build the index with "
                            "`%s`)\n", path.c_str(), strerror(errno), build_cmd);
            return 0;
        }
    }
    return 1;
}

/* ---- -o ---------------------------------------------------------------------
 * Nothing is created or opened until the estimate exists, so a run that fails,
 * through a handled error or an exit() deep in the reader or the index loader,
 * leaves no empty FILE and an existing one as it was. pestat_out_check refuses,
 * before any work, a FILE that could not be written then. A regular FILE, or
 * one not there yet, is written to a temporary file beside it and renamed over
 * it, so a failed write leaves it as it was too; for a symlink the file it
 * points to (through every link) is the one replaced, beside itself, so the
 * link stays. The new file keeps an existing FILE's permission bits (not its
 * owner, group, ACLs or other hard links), or gets 0666 less the umask.
 * Anything else, a device, a FIFO or a path in /dev or /proc such as
 * /dev/stdout, is opened for writing as mem -o opens its output. As for every
 * other subcommand's output, -o is assumed not to be changed by anything else
 * during the run. */
typedef struct {
    const char *path;       /* -o FILE; NULL for stdout */
    std::string dest;       /* the file the rename replaces or creates: FILE, or a symlink's target */
    bool        by_rename;  /* by a temporary file beside dest; else FILE is opened plainly */
    bool        exists;     /* FILE (through any links) was there at the check: */
    mode_t      mode;       /*   its permission bits */
    dev_t       dev;        /*   its device */
    ino_t       ino;        /*   and inode, for the alias checks */
    bool        is_reg;     /*   and whether it is a regular file */
} pestat_out_t;

/* The directory part of `path` ("." when it has none). */
static std::string pestat_dir_of(const std::string &path)
{
    const size_t slash = path.rfind('/');
    if (slash == std::string::npos) return ".";
    return slash == 0 ? "/" : path.substr(0, slash);
}

/* Whether `path` is in /dev or /proc, where a symlink names an open file
 * (/dev/stdout, /dev/fd/N, /proc/self/fd/N) rather than a place to put one. */
static bool pestat_is_special_path(const std::string &path)
{
    return path.compare(0, 5, "/dev/") == 0 || path.compare(0, 6, "/proc/") == 0;
}

/* For the symlink `path`, the path an open-for-write would reach: the first
 * link target that is not itself a symlink, there or not. *special is set when
 * any link on the way is in /dev or /proc. Returns 0, or -1 with errno set (a
 * loop, an unreadable link). */
static int pestat_symlink_target(std::string path, std::string *target, bool *special)
{
    for (int hop = 0; hop < 40; ++hop) {   /* as deep as the kernel follows */
        char buf[PATH_MAX];
        const ssize_t n = readlink(path.c_str(), buf, sizeof(buf) - 1);
        if (n < 0) return -1;
        buf[n] = '\0';
        if (buf[0] == '/' || path.find('/') == std::string::npos)
            path = buf;   /* absolute, or relative to the current directory as the link is */
        else
            path = pestat_dir_of(path) + "/" + buf;
        if (pestat_is_special_path(path)) *special = true;
        struct stat st;
        if (lstat(path.c_str(), &st) != 0 || !S_ISLNK(st.st_mode)) {
            *target = path;
            return 0;
        }
    }
    errno = ELOOP;
    return -1;
}

/* Check -o before any work, as the write at the end will see it, so a FILE that
 * cannot be written fails first: a directory (or a symlink to one), a FILE or
 * device without write permission, a path in /dev or /proc that names nothing
 * (a closed descriptor), or a regular or new FILE whose directory is missing or
 * does not allow the temporary file. Returns 0, or -1 after printing an ERROR:
 * line. */
static int pestat_out_check(pestat_out_t *o, const char *path)
{
    o->path = (path != NULL && strcmp(path, "-") != 0) ? path : NULL;
    o->dest.clear();
    o->by_rename = false;
    o->exists = false;
    o->mode = 0;
    o->dev = 0;
    o->ino = 0;
    o->is_reg = false;
    if (o->path == NULL) return 0;
    const auto refuse = [&](const char *why) {
        fprintf(stderr, "ERROR: cannot write '%s': %s\n", o->path, why);
        return -1;
    };
    if (o->path[0] == '\0') return refuse("the file name is empty");
    o->dest = o->path;
    bool special = pestat_is_special_path(o->dest);
    struct stat st;
    if (lstat(o->path, &st) == 0) {
        o->exists = true;
        if (S_ISLNK(st.st_mode)) {
            if (pestat_symlink_target(o->path, &o->dest, &special) != 0) return refuse(strerror(errno));
            if (stat(o->path, &st) != 0) {
                if (errno != ENOENT) return refuse(strerror(errno));
                o->exists = false;   /* a dangling link: its target is created */
            }
        }
    } else if (errno != ENOENT) {
        return refuse(strerror(errno));
    }
    if (o->exists) {
        if (S_ISDIR(st.st_mode)) return refuse("is a directory");
        if (access(o->path, W_OK) != 0) return refuse(strerror(errno));
        o->mode = st.st_mode & 07777;
        o->dev = st.st_dev;
        o->ino = st.st_ino;
        o->is_reg = S_ISREG(st.st_mode);
    }
    if (special || (o->exists && !o->is_reg)) {   /* opened plainly */
        if (!o->exists) return refuse(strerror(ENOENT));   /* nothing to create in /dev or /proc */
        return 0;
    }
    o->by_rename = true;
    const std::string dir = pestat_dir_of(o->dest);
    if (access(dir.c_str(), W_OK | X_OK) != 0) {
        if (!o->exists) return refuse(strerror(errno));
        /* An existing FILE is replaced by rename, never truncated in place, so a
         * directory without room for the temporary file is refused. */
        const std::string why = std::string("its directory '") + dir + "' does not allow the "
                                "temporary file it is replaced through (" + strerror(errno) + ")";
        return refuse(why.c_str());
    }
    return 0;
}

/* Write the file to -o (stdout for none), by a temporary file and a rename for a
 * regular or new FILE, else by opening FILE plainly. Returns 0, or -1 after
 * printing an ERROR: line; a temporary file is then removed and an existing
 * FILE left as it was. */
static int pestat_out_finish(const pestat_out_t *o, const mem_pestat_t pes[4], const char *mode,
                             const char *provenance)
{
    /* A write past the file-size limit (ulimit -f) fails with EFBIG rather
     * than killing the process with SIGXFSZ, so the temporary file is removed. */
    signal(SIGXFSZ, SIG_IGN);
    const char *name = o->path != NULL ? o->path : "-";
    std::string tmp;   /* the temporary file, until renamed */
    FILE *fp = stdout;
    if (o->path != NULL && !o->by_rename) {
        if ((fp = fopen(o->path, "w")) == NULL) {
            fprintf(stderr, "ERROR: cannot open '%s' for writing: %s\n", o->path, strerror(errno));
            return -1;
        }
    } else if (o->path != NULL) {
        /* A short name of its own in dest's directory, not dest's name plus a
         * suffix: a dest name near NAME_MAX leaves no room for one. */
        tmp = pestat_dir_of(o->dest) + "/.pestat.XXXXXX";
        const int fd = mkstemp(&tmp[0]);
        if (fd < 0) {
            fprintf(stderr, "ERROR: cannot write '%s': cannot create a temporary file beside "
                            "'%s': %s\n", name, o->dest.c_str(), strerror(errno));
            return -1;
        }
        /* mkstemp creates the file 0600; give it the mode an open-for-write
         * would leave: an existing FILE's own, or 0666 less the umask. */
        mode_t file_mode = o->mode;
        if (!o->exists) {
            const mode_t um = umask(0);   /* the only portable way to read it */
            umask(um);
            file_mode = 0666 & ~um;
        }
        if (fchmod(fd, file_mode) != 0 || (fp = fdopen(fd, "w")) == NULL) {
            fprintf(stderr, "ERROR: cannot write '%s': %s\n", tmp.c_str(), strerror(errno));
            close(fd);
            unlink(tmp.c_str());
            return -1;
        }
    }
    errno = 0;
    int bad = pestat_write_file(fp, pes, mode, provenance) != 0 || fflush(fp) != 0;
    if (fp != stdout && fclose(fp) != 0) bad = 1;
    if (!bad && !tmp.empty() && rename(tmp.c_str(), o->dest.c_str()) != 0) bad = 1;
    if (bad) {
        fprintf(stderr, "ERROR: failed to write the insert-size file '%s': %s\n", name,
                strerror(errno));
        if (!tmp.empty()) unlink(tmp.c_str());
        return -1;
    }
    return 0;
}

/* Whether `st` is the regular -o FILE pestat_out_check found (by device and
 * inode). */
static bool pestat_is_out(const pestat_out_t *o, const struct stat *st)
{
    return o->path != NULL && o->exists && o->is_reg && S_ISREG(st->st_mode) &&
           st->st_dev == o->dev && st->st_ino == o->ino;
}

/* Refuse an -o FILE that is a file this run reads (#875's rule for mem -o): the
 * reference FASTA, an index component or a mate input. FILE is replaced after
 * the input has been read, so `-o $R1` would otherwise destroy R1 and exit 0.
 * Files are compared by device and inode, so a symlink or hard link is refused
 * too. Only an existing regular FILE can be destroyed this way; a FIFO or a
 * device is not replaced. A mate given as "-" is compared by what stdin is
 * (a regular file redirected in is read through it); other names kopen() does
 * not open as local paths (`<cmd`, URLs) are skipped. The index components
 * include .tsa16, which a run with BWA3_LOW_MEMORY=1 reads; for an index
 * staged with `bwa-mem3 shm`, its segment is compared too. The mates are
 * compared again by the files the reader opened (main_pestat). Returns 0, or
 * -1 after printing an ERROR: line. */
static int pestat_out_aliases(const pestat_out_t *o, const pestat_index_t *ix, const char *fn1,
                              const char *fn2)
{
    if (o->path == NULL || !o->exists || !o->is_reg) return 0;
    /* (path, what it is), the mates first. */
    std::vector<std::pair<std::string, const char *>> reads = { { fn1, "input" }, { fn2, "input" } };
    const size_t n_mates = reads.size();
    /* The reference FASTA <idxbase> names (the original under --meth). */
    reads.emplace_back(ix->orig.empty() ? ix->seed : ix->orig, "reference");
    /* .tsa16 is read only under BWA3_LOW_MEMORY=1, but it is the index's either way. */
    for (const char *sfx : { ".bwt.2bit.64", ".ann", ".amb", ".pac", ".alt", ".tsa16" })
        reads.emplace_back(ix->seed + sfx, "index file");
    if (!ix->orig.empty())
        for (const char *sfx : { ".ann", ".amb", ".pac", ".alt" })
            reads.emplace_back(ix->orig + sfx, "index file");
    for (size_t k = 0; k < reads.size(); ++k) {
        const char *fn = reads[k].first.c_str();
        struct stat st;
        if (k < n_mates && strcmp(fn, "-") == 0) {
            /* A mate read from stdin, which may be a regular file redirected in. */
            if (fstat(STDIN_FILENO, &st) != 0) continue;
        } else if (k < n_mates && !kopen_is_local_path(fn)) {
            continue;
        } else if (stat(fn, &st) != 0) {
            continue;
        }
        if (pestat_is_out(o, &st)) {
            fprintf(stderr, "ERROR: the output file '%s' (-o) is the same file as the %s '%s'; "
                            "refusing to overwrite it. Choose another output path.\n",
                    o->path, reads[k].second, fn);
            return -1;
        }
    }
    /* A staged index is read from its shared-memory segment, a file under
     * /dev/shm on Linux that other runs attach too. Checked whether or not this
     * run attaches it (--meth checks its disk files, yet another run may have
     * staged the seed index <idxbase>.meth); no segment, no check. */
    struct stat seg;
    if (bwa_shm_segment_stat(ix->seed.c_str(), &seg) == 0 && pestat_is_out(o, &seg)) {
        fprintf(stderr, "ERROR: the output file '%s' (-o) is the shared-memory segment the index "
                        "'%s' is staged in; refusing to overwrite it. Choose another output "
                        "path.\n", o->path, ix->seed.c_str());
        return -1;
    }
    return 0;
}

int main_pestat(int argc, char *argv[])
{
    pestat_sample_opt_t so = { 0, 0., 0 };
    int n_threads = 1, have_n = 0, have_s = 0, c;
    const char *out_path = NULL;
    std::unique_ptr<mem_opt_t, decltype(&free)> opt_owner(mem_opt_init(), free);
    mem_opt_t *opt = opt_owner.get();
    meth_cli_t meth_cli;
    memset(&meth_cli, 0, sizeof(meth_cli));
    meth_cli.mapq_supported = 1;   /* as mem; MAPQ does not reach the estimate */
    enum { OPT_SEED = 1000 };
    static struct option long_opts[] = {
        { "seed", required_argument, 0, OPT_SEED },
        { "meth", optional_argument, 0, OPT_METH },
        { "help", no_argument,       0, 'h' },
        { 0, 0, 0, 0 }
    };

    optind = 1;
    opterr = 1;
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    extern int optreset;
    optreset = 1;
#endif
    while ((c = getopt_long(argc, argv, "n:s:t:o:h", long_opts, NULL)) >= 0) {
        int64_t v = 0;
        if (c == 'n') {
            if (parse_bounded_i64(optarg, 1, INT_MAX / 2, &v) != 0) {
                fprintf(stderr, "ERROR: -n must be an integer from 1 to %d (got '%s')\n",
                        INT_MAX / 2, optarg);
                return 1;
            }
            so.n_pairs = v;
            have_n = 1;
        } else if (c == 's') {
            double frac = 0.;
            if (parse_full_double(optarg, &frac, false) != 0 || !(frac > 0. && frac <= 1.)) {
                fprintf(stderr, "ERROR: -s must be a fraction in (0, 1] (got '%s')\n", optarg);
                return 1;
            }
            so.frac = frac;
            have_s = 1;
        } else if (c == OPT_SEED) {
            if (parse_bounded_i64(optarg, INT32_MIN, UINT32_MAX, &v) != 0) {
                fprintf(stderr, "ERROR: --seed must be an integer from %d to %u (got '%s')\n",
                        INT32_MIN, UINT32_MAX, optarg);
                return 1;
            }
            so.seed = (uint32_t)v;   /* modulo 2^32 */
        } else if (c == OPT_METH) {
            meth_opts_parse(c, optarg, opt, &meth_cli);   /* a bad MODE exits 1 */
        } else if (c == 't') {
            if (parse_bounded_i64(optarg, 1, MAX_THREADS, &v) != 0) {
                fprintf(stderr, "ERROR: -t must be an integer from 1 to %d (got '%s')\n",
                        MAX_THREADS, optarg);
                return 1;
            }
            n_threads = (int)v;
        } else if (c == 'o') {
            out_path = optarg;
        } else if (c == 'h') {
            pestat_usage();
            return 0;
        } else {
            /* getopt printed the error */
            fprintf(stderr, "Run `bwa-mem3 pestat --help` for the options.\n");
            return 1;
        }
    }
    if (have_n && have_s) {
        fprintf(stderr, "ERROR: -n and -s are mutually exclusive: give a pair count or a fraction\n");
        return 1;
    }
    if (!have_s) {
        if (!have_n) so.n_pairs = 100000;
        so.frac = 0.;
    }
    if (optind + 3 != argc) {
        pestat_usage();
        fprintf(stderr, "\nERROR: expected <idxbase> <in1.fq> <in2.fq>, but got %d argument%s\n",
                argc - optind, argc - optind == 1 ? "" : "s");
        return 1;
    }
    const char *idxbase = argv[optind], *fn1 = argv[optind + 1], *fn2 = argv[optind + 2];

    /* The options mem would align with: its defaults, paired-end, and --meth. */
    opt->n_threads = n_threads;
    opt->flag |= MEM_F_PE;
    if (mem_opt_finalize_defaults(opt, &meth_cli, __func__) != 0) return 1;

    pestat_index_t ix;
    ix.seed = idxbase;
    if (opt->meth_mode) {
        size_t orig_len = 0;
        if (mem_meth_idxbase_is_seed(idxbase, &orig_len)) {
            ix.orig.assign(idxbase, orig_len);
        } else {
            ix.orig = idxbase;
            ix.seed += ".meth";
        }
        if (mem_meth_check_seed_index(ix.seed.c_str(), ix.orig.c_str()) != 0) return 1;
        /* mem_meth_check_seed_index found .bwt.2bit.64; it is listed again for
         * the read check (R_OK), so an unreadable one fails here, not in the loader. */
        if (!pestat_index_present(ix.seed, { ".bwt.2bit.64", ".ann", ".amb" }, "bwa-mem3 index --meth") ||
            !pestat_index_present(ix.orig, { ".ann", ".amb", ".pac" }, "bwa-mem3 index --meth"))
            return 1;
    } else if (bwa_shm_test_complete(ix.seed.c_str()) == 1) {
        /* An index staged with `bwa-mem3 shm` loads without its disk files, as
         * in mem; the loader reports one it cannot attach or read. */
        ix.staged = true;
    } else if (!pestat_index_present(ix.seed, { ".bwt.2bit.64", ".ann", ".amb", ".pac" },
                                     "bwa-mem3 index")) {
        fmi_suggest_convert_index(ix.seed.c_str());
        return 1;
    }
    /* BWA3_LOW_MEMORY=1 makes the loader read the seed index's text-sampled
     * suffix array too (mem_fmi_open), so check it with the others. */
    bool low_env_set = false;
    if (!ix.staged && FMI_search::low_memory_env(&low_env_set) &&
        !pestat_index_present(ix.seed, { ".tsa16" }, ("bwa-mem3 tsa16 " + ix.seed).c_str()))
        return 1;
    /* As mem: a missing input or a directory fails before the index loads. */
    for (const char *fn : { fn1, fn2 }) {
        const int why = mem_input_precheck(fn);
        if (why != 0) {
            fprintf(stderr, "ERROR: cannot read '%s': %s\n", fn, strerror(why));
            return 1;
        }
    }
    pestat_out_t out;
    if (pestat_out_check(&out, out_path) != 0) return 1;
    if (pestat_out_aliases(&out, &ix, fn1, fn2) != 0) return 1;

    std::vector<PestatPair> sample;
    int64_t n_read = 0;
    struct stat mate_ids[2];
    if (pestat_sample_inputs(fn1, fn2, &so, &sample, &n_read, mate_ids) != 0) return 1;
    /* The check above compared the mates' paths; a mate that leads to FILE
     * only when the reader opens it is caught by the file it opened. */
    for (int k = 0; k < 2; ++k) {
        if (!pestat_is_out(&out, &mate_ids[k])) continue;
        fprintf(stderr, "ERROR: the output file '%s' (-o) is the same file as the input '%s' "
                        "that was read; refusing to overwrite it. Choose another output path.\n",
                out.path, k == 0 ? fn1 : fn2);
        return 1;
    }
    fprintf(stderr, "[M::%s] read %lld pairs; sampled %zu\n", __func__, (long long)n_read,
            sample.size());
    if (sample.empty()) {
        fprintf(stderr, "ERROR: no read pairs were sampled%s\n",
                n_read == 0 ? " (the input is empty)" : "; raise -s");
        return 1;
    }

    mem_pestat_t pes[4];
    if (pestat_estimate(&ix, opt, sample, pes) != 0) return 1;
    if (pes[0].failed && pes[1].failed && pes[2].failed && pes[3].failed) {
        fprintf(stderr, "ERROR: no orientation had enough uniquely mapped pairs among the %zu "
                        "sampled to estimate an insert-size distribution; sample more pairs\n",
                sample.size());
        return 1;
    }

    /* -s with 17 significant digits: the fraction used, exactly. */
    char provenance[256];
    if (so.frac > 0.)
        snprintf(provenance, sizeof(provenance), "version %s; sample s=%.17g seed=%u; pairs_read=%lld; "
                 "pairs_sampled=%zu", PACKAGE_VERSION, so.frac, so.seed, (long long)n_read, sample.size());
    else
        snprintf(provenance, sizeof(provenance), "version %s; sample n=%lld seed=%u; pairs_read=%lld; "
                 "pairs_sampled=%zu", PACKAGE_VERSION, (long long)so.n_pairs, so.seed,
                 (long long)n_read, sample.size());
    if (pestat_out_finish(&out, pes, pestat_mode_name(opt), provenance) != 0) return 1;
    if (pes[1].failed)
        fprintf(stderr, "[M::%s] FR was not estimated, so no -I equivalent; use the file\n", __func__);
    else if (!(pes[1].std > 0.))
        /* Every sampled FR pair had the same insert size. The file works; -I does
         * not take a standard deviation of 0. */
        fprintf(stderr, "[M::%s] FR std is 0 (one insert size), which -I does not accept, so no "
                        "-I equivalent; use the file\n", __func__);
    else
        fprintf(stderr, "[M::%s] equivalent FR-only option: -I %.17g,%.17g,%d,%d\n", __func__,
                pes[1].avg, pes[1].std, pes[1].high, pes[1].low);
    return 0;
}
