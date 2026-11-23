/* Read+parse microbenchmark: kseq path vs fr_fastq path, on a real FASTQ.
 *
 * Isolates exactly what the single-copy parser changed — decompress (identical
 * in both modes) + tokenize + field copy into bseq1-style allocations — with no
 * index load or alignment, so it runs in ~1s/rep and the delta between modes is
 * the parse change alone.
 *
 *   mode kseq    : kseq_read + (trim_readno + per-field copy), then free
 *   mode frfastq : fr_fastq_next + (trim_readno + per-field copy), then free
 *
 * Build:  make fr_fastq_bench   (supplies the zlib-ng include and link flags)
 * Run:    ./fr_fastq_bench {kseq|frfastq} reads.fq.gz [reps]
 * FR_BENCH_THREADS=N gives the fr_* modes N BGZF decode workers
 * (fast_reader_set_threads); unset or 0 keeps the serial reader. N must be a
 * whole number from 0 to FAST_READER_MAX_THREADS (64); any other value ends the
 * run with an error. The kseq mode always reads serially, so leave
 * FR_BENCH_THREADS unset when comparing it with an fr_* mode: with workers the
 * delta includes the decode, not only the parse. Each rep reports the workers
 * that started, and a rep that started fewer than asked for (input not BGZF, or
 * a thread that failed to start) ends the run with an error rather than be
 * timed as a threaded result. A worker run also rejects a switch to serial
 * gzip, including a provisionally detected first member or a mixed stream.
 * A parse error the selected parser reports, or a
 * read or decode error, ends the run with an error too, rather than be timed as
 * a run over the reads before it. Neither parser checks all FASTQ syntax: a
 * last record with no '+' line or qualities, for one, is read as a record.
 */
#include "fast_reader.h"
#include "fr_fastq.h"
#include "kseq.h"

#include <ctype.h>
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

/* This kseq does not stop on a negative read (it would read again forever), so
 * the kseq mode reads through a wrapper that ends the stream on an error and
 * records it, for run_kseq to report. */
static int g_kseq_read_err;
static int kseq_fr_read(fast_reader_t *fr, void *buf, int len)
{
    const int r = fast_reader_read(fr, buf, len);
    if (r < 0) { g_kseq_read_err = 1; return 0; }
    return r;
}
KSEQ_INIT(fast_reader_t *, kseq_fr_read)

int    sp_enabled(void) { return 0; }
double sp_wall(void) { return 0.0; }
void   sp_read_add(int w, double s) { (void)w; (void)s; }
void   sp_read_bytes(long a, long b) { (void)a; (void)b; }

static double now(void)
{
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}

/* Mirror the real per-field copy: malloc(l+1)+memcpy, no strlen. */
static char *dup_field(const char *s, size_t l)
{
    char *d = (char *)malloc(l + 1);
    if (!d) abort();
    memcpy(d, s, l); d[l] = '\0';
    return d;
}
static size_t trim_readno_len(const char *name, size_t l)
{
    if (l > 2 && name[l - 2] == '/' && isdigit((unsigned char)name[l - 1])) return l - 2;
    return l;
}

/* Consume one batch's worth of allocations exactly as the pipeline would: name,
 * comment, seq, qual malloc'd then freed. Returns reads + bases via *nb. */
static long run_kseq(const char *path, long *bases)
{
    int fd = open(path, O_RDONLY);
    if (fd < 0) { perror("open"); exit(2); }
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fd, &err);
    if (!fr) { fprintf(stderr, "open fail: %s\n", err ? err : "?"); exit(2); }
    kseq_t *ks = kseq_init(fr);
    g_kseq_read_err = 0;
    long n = 0, bp = 0;
    long st;
    while ((st = (long)kseq_read(ks)) >= 0) {
        size_t nl = trim_readno_len(ks->name.s, ks->name.l);
        char *name = dup_field(ks->name.s, nl);
        char *comment = ks->comment.l ? dup_field(ks->comment.s, ks->comment.l) : NULL;
        char *seq = dup_field(ks->seq.s, ks->seq.l);
        char *qual = ks->qual.l ? dup_field(ks->qual.s, ks->qual.l) : NULL;
        bp += (long)ks->seq.l; n++;
        free(name); free(comment); free(seq); free(qual);
    }
    kseq_destroy(ks); fast_reader_close(fr);
    if (st != -1 || g_kseq_read_err) {
        fprintf(stderr, "%s: %s error after %ld reads\n", path, g_kseq_read_err ? "read or decode" : "parse", n);
        exit(2);
    }
    *bases = bp; return n;
}

/* malloc(l+1) + free, no memcpy: isolates allocation cost. A single touch
 * keeps the optimizer from eliding the allocation. */
static volatile char g_sink;
static void alloc_field(size_t l)
{
    char *d = (char *)malloc(l + 1);
    if (!d) abort();
    d[0] = (char)l; g_sink = d[0];
    free(d);
}

/* level: 0 = scan only, 1 = scan + alloc (no copy), 2 = scan + alloc + copy. */
static long run_frfastq(const char *path, long *bases, int level, int *workers)
{
    const char *nt = getenv("FR_BENCH_THREADS");
    int want = 0;
    if (nt) {
        char *end = NULL;
        errno = 0;
        const long v = strtol(nt, &end, 10);
        if (errno != 0 || end == nt || *end != '\0' || v < 0 || v > FAST_READER_MAX_THREADS) {
            fprintf(stderr, "FR_BENCH_THREADS=%s: not a whole number from 0 to %d\n", nt, FAST_READER_MAX_THREADS);
            exit(2);
        }
        want = (int)v;
    }
    int fd = open(path, O_RDONLY);
    if (fd < 0) { perror("open"); exit(2); }
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(fd, &err);
    if (!fr) { fprintf(stderr, "open fail: %s\n", err ? err : "?"); exit(2); }
    *workers = want > 0 ? fast_reader_set_threads(fr, want) : 0;
    if (*workers < want) {
        fprintf(stderr, "FR_BENCH_THREADS=%s: started %d of %d BGZF decode workers (is the input BGZF?)\n",
                nt, *workers, want);
        exit(2);
    }
    fr_fastq_t *p = fr_fastq_init(fr);
    long n = 0, bp = 0;
    fr_fastq_rec_t r;
    int st;
    for (;;) {
        st = fr_fastq_next(p, &r);
        /* The 18-byte sniff can only provisionally identify BGZF. A member
         * without BC switches to serial gzip on the first read, or later in a
         * mixed stream; neither is a BGZF-worker measurement. */
        if (want > 0 && fast_reader_format(fr) != FR_BGZF) {
            fprintf(stderr, "%s: BGZF decode workers requested, but input switched to serial gzip\n", path);
            fr_fastq_destroy(p); fast_reader_close(fr);
            exit(2);
        }
        if (st != 1) break;
        size_t nl = trim_readno_len(r.name, r.name_l);
        if (level == 2) {
            char *name = dup_field(r.name, nl);
            char *comment = r.comment_l ? dup_field(r.comment, r.comment_l) : NULL;
            char *seq = dup_field(r.seq, r.seq_l);
            char *qual = r.qual_l ? dup_field(r.qual, r.qual_l) : NULL;
            free(name); free(comment); free(seq); free(qual);
        } else if (level == 1) {
            alloc_field(nl);
            if (r.comment_l) alloc_field(r.comment_l);
            alloc_field(r.seq_l);
            if (r.qual_l) alloc_field(r.qual_l);
        } else {
            g_sink = (char)(nl ^ r.seq_l ^ r.qual_l); /* force the slices to be read */
        }
        bp += (long)r.seq_l; n++;
    }
    fr_fastq_destroy(p); fast_reader_close(fr);
    if (st != 0) { fprintf(stderr, "%s: read or parse error (fr_fastq_next %d) after %ld reads\n", path, st, n); exit(2); }
    *bases = bp; return n;
}

int main(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "usage: %s {kseq|frfastq} reads.fq[.gz] [reps]\n", argv[0]); return 2; }
    const char *mode = argv[1], *path = argv[2];
    int reps = 5;
    if (argc > 3) {
        char *end = NULL;
        long v = strtol(argv[3], &end, 10);
        if (!end || *end != '\0' || v < 1 || v > INT_MAX) {
            fprintf(stderr, "invalid reps: %s\n", argv[3]);
            return 2;
        }
        reps = (int)v;
    }
    /* modes: kseq | frfastq(=copy) | fr_scan | fr_alloc | fr_copy */
    int use_kseq = strcmp(mode, "kseq") == 0;
    int level = 2;
    if (strcmp(mode, "fr_scan") == 0)  level = 0;
    else if (strcmp(mode, "fr_alloc") == 0) level = 1;
    else if (strcmp(mode, "fr_copy") == 0 || strcmp(mode, "frfastq") == 0) level = 2;
    else if (!use_kseq) { fprintf(stderr, "bad mode\n"); return 2; }

    double best = 1e30; long n = 0, bp = 0;
    for (int i = 0; i < reps; i++) {
        double t0 = now();
        int workers = 0;
        n = use_kseq ? run_kseq(path, &bp) : run_frfastq(path, &bp, level, &workers);
        double dt = now() - t0;
        if (dt < best) best = dt;
        fprintf(stderr, "  rep %d: %.4fs  (%.1f Mreads/s)  workers=%d\n", i, dt, n / dt / 1e6, workers);
    }
    fprintf(stdout, "%-8s best=%.4fs  reads=%ld  bp=%ld  %.2f Mreads/s  %.1f MB/s\n",
            mode, best, n, bp, n / best / 1e6, bp / best / 1e6);
    return 0;
}
