/* `bwa-mem3 pestat`: estimate the paired-end insert-size distribution once, from a
 * read-name-hash sample of the whole input, and write it for `mem
 * --insert-size-file`. See pestat.h for the file format. */

#include "pestat.h"

#include <errno.h>
#include <getopt.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <memory>
#include <string>
#include <vector>

#include "FMI_search.h"
#include "bntseq.h"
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
            "permission bits, not its owner, group, ACLs or other hard links. A device or\n"
            "FIFO, or a path in /dev or /proc such as /dev/stdout, is written in place. A\n"
            "FILE whose directory refuses a temporary file is an error. FILE is checked\n"
            "again just before the rename: if it has become read-only or not a regular\n"
            "file, or now leads to another file (a symlink retargeted), the run fails and\n"
            "replaces nothing.\n", MAX_THREADS);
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

/* Read both inputs once and return the sample, sorted by pestat_pair_less.
 * Returns 0, or -1 after printing an ERROR: line. *n_read gets the pairs read. */
static int pestat_sample_inputs(const char *fn1, const char *fn2, const pestat_sample_opt_t *so,
                                std::vector<PestatPair> *sample, int64_t *n_read)
{
    int fd1 = -1, fd2 = -1, rc = 0;
    const char *fr_err = NULL;
    void *ko1 = pestat_kopen(fn1, &fd1);
    if (ko1 == NULL) return -1;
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
    /* The reader's two warnings both mean the files hold different numbers of
     * records; hold them so that becomes an error rather than a short sample. */
    bseq_diag_t diag;
    memset(&diag, 0, sizeof(diag));
    bseq_diag_install(&diag);
    *n_read = 0;
    for (;;) {
        int n = 0;
        int64_t bases = 0;
        read_arena_t *arena = NULL;
        bseq1_t *seqs = bseq_read_fast(10000000, &n, ks1, ks2, &bases, &arena, 0);
        if (diag.fatal) {
            bseq_diag_install(NULL);
            bseq_diag_replay(&diag);   /* prints the reader's error and exits */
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
        if (diag.len > 0 && rc == 0) {
            fprintf(stderr, "%.*s", (int)diag.len, diag.text);
            fprintf(stderr, "ERROR: '%s' and '%s' hold different numbers of reads; the files "
                            "must list the same pairs in the same order\n", fn1, fn2);
            rc = -1;
        }
        if (n == 0 || rc != 0) break;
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
typedef struct {
    std::string seed;   /* the FM index */
    std::string orig;   /* --meth only: the original reference; empty otherwise */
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

    for (int i = 0; i < n; ++i) free(w->regs[i].a);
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
 * A run that fails, through a handled error or an exit() deep in the reader or
 * the index loader, must leave neither an empty FILE nor a damaged copy of an
 * existing one, so nothing is created or opened until the estimate exists.
 * pestat_out_check refuses, before any work, a FILE that could not be written
 * then. pestat_out_finish writes a regular (or new) FILE to a temporary file
 * beside it and renames that over FILE, so a failed write leaves FILE as it
 * was; pestat_out_finish checks -o again just before the rename. For a symlink
 * the file it points to (through every link) is the one replaced, beside
 * itself, so the link stays. The rename keeps FILE's
 * permission bits (fchmod), not its owner, group, ACLs or other hard links.
 * Only what a rename would wrongly replace is written in place: a device, a
 * FIFO, or a path in /dev or /proc (/dev/stdout, /proc/self/fd/N), whose link
 * names an open file rather than a place to put one. */
typedef struct {
    const char *path;       /* -o FILE; NULL for stdout */
    std::string dest;       /* the file to replace or create: FILE, or a symlink's target */
    bool        in_place;   /* open FILE itself; else a temporary file beside dest, renamed */
    bool        exists;     /* dest was there at the check */
    mode_t      mode;       /* its permission bits then, when it was */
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
 * device without write permission (an open-for-write refuses it, so pestat does
 * not replace it by rename either), or a FILE whose directory is missing or not
 * writable (the temporary file is made there). Returns 0, or -1 after printing
 * an ERROR: line. */
static int pestat_out_check(pestat_out_t *o, const char *path)
{
    o->path = (path != NULL && strcmp(path, "-") != 0) ? path : NULL;
    o->dest.clear();
    o->in_place = false;
    o->exists = false;
    o->mode = 0;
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
        if (S_ISLNK(st.st_mode)) {
            if (pestat_symlink_target(o->path, &o->dest, &special) != 0) return refuse(strerror(errno));
            if (stat(o->path, &st) != 0) {
                if (errno != ENOENT) return refuse(strerror(errno));
                st.st_mode = 0;   /* a dangling link: its target is created */
            }
        }
        if (S_ISDIR(st.st_mode)) return refuse("is a directory");
        if (st.st_mode != 0) {
            if (access(o->path, W_OK) != 0) return refuse(strerror(errno));
            if (special || !S_ISREG(st.st_mode)) {
                o->in_place = true;
                return 0;
            }
            o->exists = true;
            o->mode = st.st_mode & 07777;
        }
    } else if (errno != ENOENT) {
        return refuse(strerror(errno));
    }
    if (special && !o->exists) {   /* nothing to create in /dev or /proc */
        o->in_place = true;
        return 0;
    }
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

/* Write the file and put it in place. Returns 0, or -1 after printing an ERROR:
 * line (a temporary file is then removed, and an existing FILE left as it was).
 * Before the rename -o is checked again, as pestat_out_check checked it before
 * the estimate: the run fails if FILE has since become unwritable or not a
 * regular file, or if it now leads to another file (a symlink retargeted, or
 * replaced by a file), rather
 * than replace the file the path no longer names. The temporary file takes
 * FILE's permission bits as they are then, not as they were at the start. */
static int pestat_out_finish(const pestat_out_t *o, const mem_pestat_t pes[4], const char *mode,
                             const char *provenance)
{
    const char *name = o->path != NULL ? o->path : "-";
    std::string tmp;   /* the temporary file, until renamed; empty when written in place */
    FILE *fp = stdout;
    if (o->path != NULL && o->in_place) {
        if ((fp = fopen(o->path, "w")) == NULL) {
            fprintf(stderr, "ERROR: cannot open '%s' for writing: %s\n", name, strerror(errno));
            return -1;
        }
    } else if (o->path != NULL) {
        /* A short name of its own in dest's directory, not dest's name plus a
         * suffix: a dest name near NAME_MAX leaves no room for one. */
        tmp = pestat_dir_of(o->dest) + "/.pestat.XXXXXX";
        const int fd = mkstemp(&tmp[0]);
        if (fd < 0) {
            /* No fallback to writing FILE in place: a failed write would then
             * leave it truncated. */
            fprintf(stderr, "ERROR: cannot write '%s': cannot create a temporary file beside "
                            "'%s': %s\n", name, o->dest.c_str(), strerror(errno));
            return -1;
        }
        if ((fp = fdopen(fd, "w")) == NULL) {
            fprintf(stderr, "ERROR: cannot write '%s': %s\n", tmp.c_str(), strerror(errno));
            close(fd);
            unlink(tmp.c_str());
            return -1;
        }
    }
    errno = 0;
    int bad = pestat_write_file(fp, pes, mode, provenance) != 0 || fflush(fp) != 0;
    if (!bad && !tmp.empty()) {
        pestat_out_t now;
        if (pestat_out_check(&now, o->path) != 0) {   /* printed why */
            fclose(fp);
            unlink(tmp.c_str());
            return -1;
        }
        if (now.in_place || now.dest != o->dest) {
            if (now.dest != o->dest)
                fprintf(stderr, "ERROR: cannot write '%s': it leads to '%s' now, not to '%s' as "
                                "when pestat started; not replacing either\n", name,
                        now.dest.c_str(), o->dest.c_str());
            else   /* the same path, now a device, a FIFO or in /dev or /proc */
                fprintf(stderr, "ERROR: cannot write '%s': it is no longer a regular file, as "
                                "when pestat started; not replacing it\n", name);
            fclose(fp);
            unlink(tmp.c_str());
            return -1;
        }
        /* mkstemp creates the file 0600; give it the mode an open-for-write
         * would leave: an existing FILE's own, or 0666 less the umask. */
        mode_t file_mode = now.mode;
        if (!now.exists) {
            const mode_t um = umask(0);   /* the only portable way to read it */
            umask(um);
            file_mode = 0666 & ~um;
        }
        if (fchmod(fileno(fp), file_mode) != 0) bad = 1;
    }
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
            if (parse_full_double(optarg, &frac) != 0 || !(frac > 0. && frac <= 1.)) {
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
    } else if (!pestat_index_present(ix.seed, { ".bwt.2bit.64", ".ann", ".amb", ".pac" },
                                     "bwa-mem3 index")) {
        return 1;
    }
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

    std::vector<PestatPair> sample;
    int64_t n_read = 0;
    if (pestat_sample_inputs(fn1, fn2, &so, &sample, &n_read) != 0) return 1;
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
