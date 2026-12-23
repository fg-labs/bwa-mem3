/*************************************************************************************
                           The MIT License

   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
   Copyright (C) 2019  Intel Corporation, Heng Li.

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.

Authors: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
         Heng Li <hli@jimmy.harvard.edu>
*****************************************************************************************/

#include <iostream>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h> /* strcasecmp(): POSIX declares it here, not in string.h */
#include <sstream>
#include <vector>
#include <getopt.h>
#include <cmath>      /* std::isfinite: reject non-finite -I insert-size values */
#include <cfloat>     /* FLT_MAX: the float ratio options are range-checked before narrowing */
#include <sys/stat.h> /* stat(): the pre-load input existence check */
#include <time.h>     /* monotonic deadline and relative sleep on early-error cleanup */
#include <map>
#include <memory>     /* std::unique_ptr: the --alt-project table */
#include <string>
#include <utility>
#include <vector>
#include <errno.h>    /* errno/ERANGE: strtoll validation of the INT options */
#include <unistd.h>   /* access(): --compat's "you passed a file" diagnostic */
#ifdef BWA_MEM3_DEBUG_RESCUE_STATS
#  include <atomic>
#  include <cstdint>
#endif
#include "fastmap.h"
#include "mem_dist.h"
#include "read_memo.h"
#include "FMI_search.h"
#include "bam_writer.h"
#include "hts_output_errno.h" /* bwa_output_strerror */
#include "bam_threads_default.h"
#include "meth_bam.h"
#include "meth_opts.h"
#include "meth_xm.h"   /* meth_chem_t for --meth=emseq|taps|5base */
#include "meth_model.h" /* meth_cpg_on: --fast keeps --rescue-kmer=6 under --meth-context cpg */
#include "stage_prof.h"
#include "strict_parse.h" /* parse_bounded_i64, parse_full_double */
#include "seed_order.h"
#include "kstring.h"   /* kstring_t/kputs: the --compat divergence-guard flag list */
#include "mimalloc_env.h" /* bwa3_mi_batch_purge_arm / _collect: set by main.cpp in a mimalloc build */
#include "rescue_env.h"    /* bwa3_env_int_strict: BWA3_BATCH_PURGE */
/* Per-batch release of freed heap pages (aarch64 small-reference pooling).
 *
 * `mem` never purges by default (mem_set_mimalloc_defaults in main.cpp): the allocator keeps every
 * page it has freed, so the next batch reuses them without page faults. Under the aarch64
 * small-reference pooling rule (mem_xbatch_arm_smallref) an align item is XBATCH_ARM_SMALLREF_EXT
 * blocks of 1024 reads, and the same live data spreads over more of mimalloc's arena: on chr21
 * pairs peak RSS grew by 0.1-0.35 GB with no more live memory. Returning the freed ranges every
 * BATCH_PURGE_ARM_SMALLREF_EVERY batches gives that back for a little system time (re-faults).
 *
 * mem_batch_purge_setup makes frees mark their ranges for purging with a delay that never expires
 * (under mimalloc's default -1 nothing is marked); mem_batch_purge returns the marked ranges,
 * process-wide, after every Nth write step. An explicit MIMALLOC_PURGE_DELAY or MIMALLOC_RESET_DELAY,
 * in any case, wins, as in main.cpp; so does mimalloc not overriding malloc. BWA3_BATCH_PURGE=N sets N
 * for any input (0: never); an explicit N that does not take effect is reported. Output does not change.
 * The mimalloc calls themselves are in main.cpp, behind the two hooks below, so libbwa.a never
 * references the mimalloc API: test binaries link it without mimalloc (some interpose calloc). */
const char *(*bwa3_mi_batch_purge_arm)(void) = NULL;   /* NULL: not mimalloc, or not overriding malloc */
void (*bwa3_mi_batch_purge_collect)(void) = NULL;
static long g_batch_purge_every = 0;   /* 0: off; N: after every Nth batch */

static void mem_batch_purge_setup(bool pooled)
{
    g_batch_purge_every = 0;   /* off unless armed below: a setup never inherits an earlier one's N */
    const char *e = getenv("BWA3_BATCH_PURGE");
    bool bad = false;   /* strict (rescue_env.h): a digit first, the whole string, no overflow */
    const long every = (long) bwa3_env_int_strict(e, 0, LONG_MAX, pooled ? BATCH_PURGE_ARM_SMALLREF_EVERY : 0,
                                                  &bad);
    if (bad) err_fatal(__func__, "BWA3_BATCH_PURGE must be a non-negative integer, got '%s'", e);
    const bool user = e != NULL && *e != '\0' && every > 0;   /* explicit: say so when it is not applied */
#ifdef USE_MIMALLOC
    /* main.cpp's arm hook returns NULL once frees mark their pages for purging, else why it did
     * not; it stays NULL where mimalloc is linked but not overriding malloc */
    const char *why = every == 0 ? "" : bwa3_mi_batch_purge_arm == NULL ? "mimalloc is not overriding malloc"
        : bwa3_mi_batch_purge_arm();
    if (why != NULL) {
        if (user) fprintf(stderr, "[M::%s] BWA3_BATCH_PURGE=%s not applied: %s\n", __func__, e, why);
        return;
    }
    g_batch_purge_every = every;
    fprintf(stderr, "[M::%s] returning freed heap pages to the OS every %ld batch(es)\n", __func__, every);
#else
    if (user) fprintf(stderr, "[W::%s] BWA3_BATCH_PURGE=%s has no effect: this build does not use mimalloc\n", __func__, e);
#endif
}

static inline void mem_batch_purge(void)
{
#ifdef USE_MIMALLOC
    static long n = 0;   /* write steps run one at a time, in order; armed only with both hooks set */
    if (g_batch_purge_every > 0 && ++n % g_batch_purge_every == 0) bwa3_mi_batch_purge_collect();
#endif
}
#include "version.h"
#include <sys/resource.h>
#include "bwa_shm.h"
#include "bwa_hugepages.h"
#include "fast_reader_bseq.h"
#include "aln_input.h"
#include "bseq_pairing.h"
#include "read_pack.h"   /* reads held two bits a base (BWA3_READS_2BIT) */
#include "rescue_band.h"
#include "simd_dispatch.h" /* bwa3_kswv_set_ref_len: the AVX2 kswv two-row default */
#include "alt_lift.h"   /* --alt-project */
#include "pestat.h"     /* --insert-size-file */
#include "fastq_list.h" /* --fastq-list */

/* --cohort-slices / BWA_MEM3_COHORT_SLICES. Named here rather than repeated at
 * each site because the value is needed in four places -- the ramp's shift
 * clamp, the flag's range check, that check's error message, and the `mem
 * --help` default -- and a help text or a validator that disagrees with the
 * ramp is exactly the drift this consolidates away.
 *
 * MAX is 20 because the ramp shift saturates there (task_size >> 20): a larger
 * value is indistinguishable from 20, so asking for one is a mistake worth
 * naming rather than silently accepting. See the ramp in the read step for how
 * the default is derived. */
#define COHORT_SLICES_DEFAULT 6
#define COHORT_SLICES_MAX     20

/* Ramp SHAPE defaults (--cohort-ramp-first / --cohort-ramp-ratio). At file scope
 * for the same reason as the constants above: usage() is defined before
 * main_mem, so a function-local default cannot be printed in `mem --help` and
 * would have to be duplicated as a literal there. See the derivation at the
 * cohort_ramp_ratio declaration in main_mem.
 *
 * Kept ABOVE the architecture split below, like the constants above: these are
 * read by kt_pipeline, usage() and main_mem on every architecture, so defining
 * them inside the ARM branch would leave them undeclared on x86. */
static const double  cohort_ramp_ratio_default = 1.6;
static const int64_t cohort_ramp_first_default = 16000000;

/* The mem options that were still read with a bare atoi/atol/atof/strtol, so
 * "-m abc" style typos and negatives ran silently (#876). Each prints its
 * ERROR: line and returns -1 on rejection, leaving *out untouched; the caller
 * exits like the options above. `name` is the flag and what it sets, as the
 * sibling messages spell it ("-m mate rescue rounds"). Only garbage, negatives,
 * non-finite values and values the field cannot hold are rejected. */
static int mem_opt_count(const char *name, const char *s, int *out)
{
    int64_t v = 0;
    if (parse_bounded_i64(s, 0, INT_MAX, &v) == 0) {
        *out = (int)v;
        return 0;
    }
    fprintf(stderr, "ERROR: %s must be an integer in 0..%d (got %s)\n", name, INT_MAX, s);
    return -1;
}

/* The ratio fields are float, so the range is checked on the double before it
 * is narrowed: converting a double above FLT_MAX to float is undefined. `max`
 * is FLT_MAX or a tighter bound the field's consumer needs. The single
 * !(d >= 0 && d <= max) test also rejects NaN and both infinities. */
static int mem_opt_ratio(const char *name, const char *s, double max, float *out)
{
    double d = 0.0;
    if (parse_full_double(s, &d, true) == 0 && d >= 0.0 && d <= max) {
        *out = (float)d;
        return 0;
    }
    fprintf(stderr, "ERROR: %s must be a number in 0..%g (got %s)\n", name, max, s);
    return -1;
}

#ifdef BWAMEM3_TESTING
/* Test-only (TESTING_BUILD=1): BWAMEM3_TESTING_WRITE_DELAY_MS, parsed once by
 * main_mem before the pipeline starts (testing_parse_write_delay_ms) and read by
 * both of its users, the write step and the item log's item_written. Strict: a
 * malformed value read as 0 would drop the delay that keeps
 * stream_output_order.sh and item_hooks.sh from passing vacuously. Bounded, so
 * the sleep cannot be mistyped into hours. */
static const int64_t testing_write_delay_ms_max = 60000;
static int64_t testing_write_delay_ms = 0;

static void testing_parse_write_delay_ms()
{
    const char *e = getenv("BWAMEM3_TESTING_WRITE_DELAY_MS");
    int64_t v = 0;
    if (e && *e && parse_bounded_i64(e, 0, testing_write_delay_ms_max, &v) != 0) {
        fprintf(stderr, "ERROR: BWAMEM3_TESTING_WRITE_DELAY_MS=%s is not an integer in 0..%lld\n",
                e, (long long) testing_write_delay_ms_max);
        exit(1);
    }
    testing_write_delay_ms = v;
}

/* Sleep `ms` milliseconds (nanosleep: usleep may reject a second or more). */
static void testing_sleep_ms(int64_t ms)
{
    struct timespec ts;
    ts.tv_sec  = (time_t) (ms / 1000);
    ts.tv_nsec = (long) (ms % 1000) * 1000000L;
    while (nanosleep(&ts, &ts) != 0 && errno == EINTR) {}
}
#endif

/* The separator between the two values of -O, -E, -h and -L. bwa takes any
 * punctuation character there, so 5;10 and 5:10 mean 5,10 and are kept for
 * compatibility. The one exception is '.': bwa documents these options as
 * INT[,INT], and 2.5 reads as a fraction, which bwa would silently run as 2,5. */
static inline bool mem_opt_pair_sep(char c)
{
    return c != '.' && ispunct((unsigned char)c);
}

/* -h and -L: INT, or INT<sep>INT as above, each in 0..max. Writes both fields
 * or neither. Each value goes through parse_bounded_i64; the separator is the
 * first character after the first value's optional leading space, sign and
 * digits, so "+5", "-0" and " 5,3" parse as strtoll reads them, and a second
 * value must start with a digit, so "5,-1" and "5,+3" are refused. */
static int mem_opt_count_pair(const char *name, const char *s, int64_t max, int *a, int *b)
{
    const char *sep = s + strspn(s, " \t\n\v\f\r");
    if (*sep == '+' || *sep == '-') ++sep;
    sep += strspn(sep, "0123456789");
    int64_t x = -1, y = -1;
    bool ok;
    if (mem_opt_pair_sep(*sep) && isdigit((unsigned char)sep[1])) {
        ok = parse_bounded_i64(std::string(s, sep).c_str(), 0, max, &x) == 0 &&
             parse_bounded_i64(sep + 1, 0, max, &y) == 0;
    } else {
        ok = parse_bounded_i64(s, 0, max, &x) == 0;
        y = x;
    }
    if (ok) {
        *a = (int)x, *b = (int)y;
        return 0;
    }
    fprintf(stderr, "ERROR: %s must be INT or INT,INT with each in 0..%lld (got %s)\n", name,
            (long long)max, s);
    return -1;
}

/* -k's upper bound. The rescue threshold (-k times -A, checked in
 * check_effective_scoring) travels in 16 bits, and -A is at least 1, so no -k
 * above it could pass anyway. MEM_SPLIT_FACTOR_MAX below depends on it. */
#define MEM_MIN_SEED_LEN_MAX 0xffff

/* -r is read as split_len = (int)(min_seed_len * split_factor + .499)
 * (bwamem.cpp), and an int conversion of a product past INT_MAX is undefined:
 * -r 1e9 gave split_len INT_MIN on x86, which makes every seed eligible for
 * re-seeding, the opposite of the "never re-seed" a huge factor asks for.
 * With -k at most MEM_MIN_SEED_LEN_MAX, 32768 keeps that product inside int
 * (the static_assert), so any accepted -r and -k pair is defined. 32768 is far
 * beyond any useful factor: at the default -k 19 it re-seeds only seeds longer
 * than 622 kbp, which is the same as off. */
#define MEM_SPLIT_FACTOR_MAX 32768.0
static_assert((double)MEM_MIN_SEED_LEN_MAX * MEM_SPLIT_FACTOR_MAX + 0.499 <= (double)INT_MAX,
              "-k times -r must fit an int for every accepted pair");

/* -L's upper bound. The extension kernels add the clipping penalty to the
 * query's best possible score (qlen times the match score) in int when they
 * size the band (bandedSWA.cpp, ksw.cpp), so an -L near INT_MAX wrapped that
 * sum negative and collapsed the band to 1. 2^29 - 1, the cap on -O plus -E,
 * leaves room for a query score of 2^31 - 2^29, over 12 Mbp at -A 127, and is
 * far above any read's best score, the point past which -L forbids clipping. */
#define MEM_PEN_CLIP_MAX ((INT64_C(1) << 29) - 1)

/* Round an insert-size double the way the -I option's (int) casts do, and
 * reject any value the cast cannot represent -- (int) of an out-of-range (or
 * non-finite) double is undefined behaviour. NaN/inf fail the range comparison
 * as well, so this rejects them too. Returns 0 on success, -1 on rejection. */
static int isize_round_to_int(double v, int *out)
{
    const double r = v + .499;
    if (!(r >= (double)INT_MIN && r <= (double)INT_MAX))
        return -1;
    *out = (int)r;
    return 0;
}

/* The proper-pair bounds -I computes from a mean and standard deviation (mean
 * plus and minus 4 standard deviations, rounded as above; low not yet clamped
 * to 1). Returns 0, or -1 when either bound leaves the int range, a mean and
 * standard deviation -I refuses. */
static int isize_I_bounds(double avg, double std, int *low, int *high)
{
    return isize_round_to_int(avg + 4. * std, high) != 0 ||
           isize_round_to_int(avg - 4. * std, low) != 0 ? -1 : 0;
}

#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
/* ARM/Apple Silicon: platform report via system calls */

#ifdef __APPLE__
#include <sys/sysctl.h>
#endif

/* Get L2 cache size in bytes (for dynamic tuning) */
static int64_t get_l2_cache_size() {
#ifdef __APPLE__
    int64_t l2_size = 0;
    size_t size = sizeof(l2_size);
    if (sysctlbyname("hw.l2cachesize", &l2_size, &size, NULL, 0) == 0) {
        return l2_size;
    }
#endif
    return 4 * 1024 * 1024;  /* Default 4MB */
}

/* Get optimal batch size based on L2 cache */
static int get_dynamic_batch_size() {
    int64_t l2_size = get_l2_cache_size();
    /* Heuristic: ~1KB working set per read pair, use 1/4 of L2 for batching
     * to leave room for other data structures */
    int batch_size = (int)(l2_size / 4 / 1024);
    /* Clamp to reasonable range */
    if (batch_size < 256) batch_size = 256;
    if (batch_size > 4096) batch_size = 4096;
    /* Round down to power of 2 for alignment */
    int pow2 = 256;
    while (pow2 * 2 <= batch_size) pow2 *= 2;
    return pow2;
}

/* Print the platform report: P-/E-core counts, L2 size and the batch size
 * derived from it on Apple Silicon, or the vendor line elsewhere on ARM. */
static void HTStatus()
{
#ifdef __APPLE__
    int pcore_count = 0, ecore_count = 0;
    size_t size = sizeof(int);

    /* Try to get P-core and E-core counts on Apple Silicon */
    if (sysctlbyname("hw.perflevel0.physicalcpu", &pcore_count, &size, NULL, 0) == 0) {
        sysctlbyname("hw.perflevel1.physicalcpu", &ecore_count, &size, NULL, 0);
        fprintf(stderr, "Platform vendor: Apple Silicon.\n");
        fprintf(stderr, "P-cores: %d, E-cores: %d\n", pcore_count, ecore_count);
    } else {
        /* Fallback for older macOS or non-Apple Silicon */
        int total_cores = 0;
        sysctlbyname("hw.physicalcpu", &total_cores, &size, NULL, 0);
        fprintf(stderr, "Platform: ARM64, Physical CPUs: %d\n", total_cores);
    }

    /* Report L2 cache and dynamic batch size */
    int64_t l2_size = get_l2_cache_size();
    int dynamic_batch = get_dynamic_batch_size();
    fprintf(stderr, "L2 Cache: %lld MB, Dynamic batch size: %d (compile-time: %d)\n",
            l2_size / (1024 * 1024), dynamic_batch, BATCH_SIZE);
#else
    fprintf(stderr, "Platform vendor: ARM64.\n");
#endif
}

#endif /* ARM */


/*** Memory pre-allocations ***/
// Core allocation routine, parameterised only on mem_opt_t. Exposed so that
// library consumers which build up a worker_t themselves (e.g. language
// bindings that don't construct a ktp_aux_t) can reuse the exact same
// allocation sequence instead of re-implementing it and drifting out of sync.
void worker_alloc(const mem_opt_t *opt, worker_t &w, int32_t nreads, int32_t nthreads)
{
    worker_alloc_ref(opt, w, nreads, nthreads, 0);
}

void worker_alloc_ref(const mem_opt_t *opt, worker_t &w, int32_t nreads, int32_t nthreads,
                      int64_t l_pac)
{
    /* Exported entry point (library consumers build a worker_t through it),
     * so opt is caller input rather than something this file constructs, and
     * it is dereferenced throughout. Keep the NULL check live in every build.
     * nreads/nthreads stay plain asserts: the code below tolerates both
     * out-of-range values (nthreads is clamped, a non-positive nreads skips
     * the regs allocation), so neither gates a memory access. */
    xassert(opt != NULL, "opt must not be NULL");
    assert(nreads >= 0);
    assert(nthreads > 0);
    /* The assert above compiles out of an EXTRA_CXXFLAGS=-DNDEBUG opt-out
     * build, and the chaining scratch is sized FROM nthreads, not nreads -- so
     * such a build given nthreads <= 0 would allocate a zero-entry scratch that kt_for then
     * writes into, because kt_for makes the same input safe by clamping
     * (`if (n_threads < 1) n_threads = 1`, kthread.cpp) instead of refusing.
     * Clamp identically so the two agree on how many windows exist. */
    if (nthreads < 1) nthreads = 1;

    // Record the thread count on the worker so worker_free can validate the
    // paired call and the per-thread loops can never walk past the slots
    // populated here.
    w.nthreads = nthreads;
    w.nreads = nreads;

    int32_t memSize = nreads;

    /* Mem allocation section for core kernels */
    w.regs = NULL; w.chain_scratch = NULL; w.seed_scratch = NULL;
    w.alt_oa = NULL;  /* --alt-project primary only; grows with regs */
    w.alt_src = NULL; /* projection/blind only; grows with regs */
    w.memo = NULL;   /* [dedup-reads] armed per-chunk by mem_process_seqs when the
                      * controller latches ON; NULL elsewhere (unarmed = no memo) */
    w.emit_prefix = NULL; w.emit_prefix_ctx = NULL;   /* no output streaming
                      * unless the pipeline's process step arms it per item */

    /* regs is genuinely chunk-lifetime, and the only nreads-sized allocation
     * left here: it is filled by the align pass, read by mem_pestat, and
     * consumed (and freed per read) by worker_sam.
     *
     * PIPE-F24: when memSize == 0 the caller is deferring that sizing to the
     * grow-on-demand path in kt_pipeline (step 1), which allocates regs EXACTLY
     * from the parsed read count (ret->n_seqs) and reuses it across chunks.
     * Leaving the pointer NULL here is a valid state: that path free()s it
     * (free(NULL) is a no-op) before its own calloc, and worker_free is
     * NULL-safe too. For memSize > 0 (e.g. language-binding consumers that size
     * regs themselves) the behavior is byte-identical to before. */
    if (memSize > 0) {
        w.regs = (mem_alnreg_v *) calloc(memSize, sizeof(mem_alnreg_v));
        xassert(w.regs != NULL, "out of memory: w.regs");
        /* --alt-project primary: the OA:Z side array, parallel to regs. Not
         * allocated in any other mode, which pays nothing for it. */
        if (opt->alt_project_primary) {
            w.alt_oa = (mem_alnreg_t *) calloc(memSize, sizeof(mem_alnreg_t));
            xassert(w.alt_oa != NULL, "out of memory: w.alt_oa");
        }
        if (opt->alt_lift && meth_mapq_conversion_blind(opt)) {
            w.alt_src = (mem_alnreg_v *) calloc(memSize, sizeof(mem_alnreg_v));
            xassert(w.alt_src != NULL, "out of memory: w.alt_src");
            mem_meth_project_account_slots(0, memSize);
        }
    }

    /* chain_scratch / seed_scratch are PER-THREAD scratch, not per-read arrays.
     * They used to be sized by nreads and indexed by seq_id, because worker_bwt
     * and worker_aln were two separate kt_for passes and the chains + their
     * seeds had to survive the barrier between them. The fused worker_bwt_aln
     * removed that requirement: mem_kernel2_core frees chain->a for every read
     * in the item before returning, so both buffers are dead the moment a work
     * item ends and a thread can reuse its own window for the next item.
     *
     * kt_for dispatches align items of at most xbatch_ext * BATCH_SIZE reads and
     * never hands the same tid to two concurrent invocations, so nthreads windows
     * of xbatch_ext * BATCH_SIZE entries each are exactly sufficient (see below).
     *
     * At -t 64 and the default -K this takes seed_scratch from 13.1 GB to 67 MB
     * and chain_scratch from 204.8 MB to 1.0 MB. The old sizing came off the
     * read-count estimate (chunk_bases / NREADS_ESTIMATE_AVG_BASES, and
     * chunk_bases is -K * -t), so it grew in BOTH -t and -K -- 39.3 GB of
     * seed_scratch alone at -t 192. The new sizing drops the -K dependence
     * entirely and leaves a per-thread constant.
     *
     * Those new figures are for BATCH_SIZE 512; arm64 uses 1024, so double them
     * there (134 MB / 2.1 MB). The old figures do not depend on BATCH_SIZE.
     * Both are sized from nthreads, so PIPE-F24's memSize == 0 deferral does not
     * apply to them: that exists so an nreads-shaped buffer is not sized before
     * the read count is known, and neither of these is nreads-shaped any more.
     * They are allocated unconditionally, and the reallocation in kt_pipeline
     * step 1 correspondingly regrows only regs.
     *
     * Under cross-item extension pooling (XBATCH_MAX in macro.h) an align item
     * is up to xbatch_ext blocks of BATCH_SIZE reads, each seeded into its own
     * BATCH_SIZE seed window, so each thread owns xbatch_ext windows. */
    w.xbatch_ext = mem_xbatch_ext((opt->flag & MEM_F_PE) != 0, l_pac, opt->meth_mode != 0);
    w.xbatch_sam = mem_xbatch_sam_default((opt->flag & MEM_F_PE) != 0, l_pac, opt->meth_mode != 0);
    /* The process-wide batch purge: a run's worker only (memoryAlloc; l_pac 0 is library worker_alloc). */
#if defined(__aarch64__) && defined(__linux__)
    if (l_pac > 0) mem_batch_purge_setup(w.xbatch_ext > 1 && mem_xbatch_arm_smallref((opt->flag & MEM_F_PE) != 0, l_pac, opt->meth_mode != 0));
#else
    if (l_pac > 0) mem_batch_purge_setup(false);
#endif
    if (l_pac > 0) bwa3_kswv_set_ref_len(l_pac); // the AVX2 kswv two-row default depends on it on Intel
    const int64_t scratch_reads = (int64_t) nthreads * BATCH_SIZE * w.xbatch_ext;
    w.chain_scratch = (mem_chain_v*) malloc (scratch_reads * sizeof(mem_chain_v));
    w.seed_scratch  = (mem_seed_t *) calloc(scratch_reads * AVG_SEEDS_PER_READ,
                                            sizeof(mem_seed_t));

    xassert(w.seed_scratch  != NULL, "out of memory: w.seed_scratch");
    xassert(w.chain_scratch != NULL, "out of memory: w.chain_scratch");

    /* Size of ONE seed window (one block of BATCH_SIZE reads). */
    w.seed_scratch_size = BATCH_SIZE * AVG_SEEDS_PER_READ;

    /*** printing ***/
    int64_t scratchMem = scratch_reads * sizeof(mem_chain_v) +
        sizeof(mem_seed_t) * scratch_reads * AVG_SEEDS_PER_READ;
    int64_t allocMem = memSize * sizeof(mem_alnreg_v) + scratchMem;
    fprintf(stderr, "------------------------------------------\n");
    fprintf(stderr, "1. Memory pre-allocation for Chaining: %0.4lf MB\n", allocMem/1e6);
    /* Reported separately from the total because the two scale differently and
     * conflating them hides regressions: regs is legitimately per-read (it
     * tracks -K), whereas the chaining scratch must depend only on the thread
     * count. test/regression/chain_scratch_per_thread.sh asserts this figure is
     * invariant across -K. */
    fprintf(stderr, "   per-thread chaining scratch: %0.4lf MB (%d threads)\n",
            scratchMem/1e6, nthreads);


    /* SWA mem allocation.
     *
     * These are a STARTING size, not a bound: seqBufRef/Qer double on demand
     * (seqbuf_grow_capacity() in mem_chain2aln_across_reads_V2;
     * seqbuf_grow_capacity_to() in the batched mate-rescue path, which may take
     * the last step to INT32_MAX) and the seqPairArrays realloc on demand. So
     * the only thing the initial value buys is avoiding a few early reallocs.
     *
     * It used to start at BATCH_SIZE * SEEDS_PER_READ. SEEDS_PER_READ is 500 --
     * a worst-case seeds-per-read bound -- but these arrays hold extension
     * PAIRS, roughly a couple per chain, not one per seed. The result was
     * ~504 MB per thread reserved up front and, being per-thread, growth linear
     * in -t: 32.2 GB at -t 64 and ~97 GB at -t 192, dwarfing even the index.
     *
     * Start from AVG_SEEDS_PER_READ instead -- the same per-read seed estimate
     * the chaining scratch is sized with -- for an 8x smaller reservation, and
     * let the existing growth paths cover anything heavier. Byte-identical:
     * capacity affects only where the extension data lives, never its
     * contents. */
    int64_t wsize = BATCH_SIZE * AVG_SEEDS_PER_READ;
    for(int l=0; l<nthreads; l++)
    {
        w.mmc.seqBufLeftRef[l*CACHE_LINE]  = (uint8_t *)
            _mm_malloc(wsize * MAX_SEQ_LEN_REF * sizeof(int8_t) + MAX_LINE_LEN, 64);
        w.mmc.seqBufLeftQer[l*CACHE_LINE]  = (uint8_t *)
            _mm_malloc(wsize * MAX_SEQ_LEN_QER * sizeof(int8_t) + MAX_LINE_LEN, 64);
        w.mmc.seqBufRightRef[l*CACHE_LINE] = (uint8_t *)
            _mm_malloc(wsize * MAX_SEQ_LEN_REF * sizeof(int8_t) + MAX_LINE_LEN, 64);
        w.mmc.seqBufRightQer[l*CACHE_LINE] = (uint8_t *)
            _mm_malloc(wsize * MAX_SEQ_LEN_QER * sizeof(int8_t) + MAX_LINE_LEN, 64);

        w.mmc.wsize_buf_ref[l*CACHE_LINE] = wsize * MAX_SEQ_LEN_REF;
        w.mmc.wsize_buf_qer[l*CACHE_LINE] = wsize * MAX_SEQ_LEN_QER;

        xassert(w.mmc.seqBufLeftRef[l*CACHE_LINE]  != NULL, "out of memory: w.mmc.seqBufLeftRef[l*CACHE_LINE]");
        xassert(w.mmc.seqBufLeftQer[l*CACHE_LINE]  != NULL, "out of memory: w.mmc.seqBufLeftQer[l*CACHE_LINE]");
        xassert(w.mmc.seqBufRightRef[l*CACHE_LINE] != NULL, "out of memory: w.mmc.seqBufRightRef[l*CACHE_LINE]");
        xassert(w.mmc.seqBufRightQer[l*CACHE_LINE] != NULL, "out of memory: w.mmc.seqBufRightQer[l*CACHE_LINE]");
    }

    for(int l=0; l<nthreads; l++) {
        w.mmc.seqPairArrayAux[l]      = (SeqPair *) malloc((wsize + MAX_LINE_LEN)* sizeof(SeqPair));
        w.mmc.seqPairArrayLeft128[l]  = (SeqPair *) malloc((wsize + MAX_LINE_LEN)* sizeof(SeqPair));
        w.mmc.seqPairArrayRight128[l] = (SeqPair *) malloc((wsize + MAX_LINE_LEN)* sizeof(SeqPair));
        w.mmc.wsize[l] = wsize;
        w.mmc.rescue_narrow[l] = NULL;   // grown on demand by mem_matesw_batch_pre
        w.mmc.rescue_narrow_cap[l] = 0;
        w.mmc.rescue_meth_narrowed[l] = 0;
        w.mmc.rescue_skip_set[l] = NULL;     // grown on demand by mem_matesw_batch_pre
        w.mmc.rescue_skip_set_cap[l] = 0;
        w.mmc.rescue_band[l] = NULL;         // created on demand by mem_matesw_batch_pre

        xassert(w.mmc.seqPairArrayAux[l] != NULL, "out of memory: w.mmc.seqPairArrayAux[l]");
        xassert(w.mmc.seqPairArrayLeft128[l] != NULL, "out of memory: w.mmc.seqPairArrayLeft128[l]");
        xassert(w.mmc.seqPairArrayRight128[l] != NULL, "out of memory: w.mmc.seqPairArrayRight128[l]");
    }


    allocMem = (wsize * MAX_SEQ_LEN_REF * sizeof(int8_t) + MAX_LINE_LEN) * opt->n_threads * 2+
        (wsize * MAX_SEQ_LEN_QER * sizeof(int8_t) + MAX_LINE_LEN) * opt->n_threads  * 2 +
        wsize * sizeof(SeqPair) * opt->n_threads * 3;
    fprintf(stderr, "2. Memory pre-allocation for BSW: %0.4lf MB\n", allocMem/1e6);

    // SMEM buffers (matchArray / min_intv_ar / query_pos_ar / enc_qdb / rid)
    // are sized per block in mem_kernel1_core (mem_seed_scratch_reserve), with
    // matchArray grown further in mem_collect_smem. They're NULL here and grow
    // on first use. `lim` is still a fixed allocation (BATCH_SIZE *
    // xbatch_ext + 32) because its size does not depend on read length.
    for (int l=0; l<nthreads; l++)
    {
        w.mmc.wsize_mem[l]     = 0;
        w.mmc.wsize_seed_ar[l] = 0;
        w.mmc.wsize_qdb[l]     = 0;
        w.mmc.matchArray[l]    = NULL;
        w.mmc.min_intv_ar[l]   = NULL;
        w.mmc.query_pos_ar[l]  = NULL;
        w.mmc.enc_qdb[l]       = NULL;
        w.mmc.rid[l]           = NULL;
        /* Indexed by the extension's read slot, so sized for a whole align item. */
        w.mmc.lim[l]           = (int32_t *) _mm_malloc(((int64_t) BATCH_SIZE * w.xbatch_ext + 32) * sizeof(int32_t), 64);
        xassert(w.mmc.lim[l] != NULL, "out of memory: w.mmc.lim[l]");

        w.mmc.smem_sort_scratch[l].cnt    = NULL;
        w.mmc.smem_sort_scratch[l].cntCap = 0;
        w.mmc.smem_sort_scratch[l].tmp    = NULL;
        w.mmc.smem_sort_scratch[l].tmpCap = 0;
        w.mmc.smem_sort_scratch[l].pairs    = NULL;
        w.mmc.smem_sort_scratch[l].pairsCap = 0;
    }

    allocMem = nthreads * ((int64_t) BATCH_SIZE * w.xbatch_ext + 32) * sizeof(int32_t);
    fprintf(stderr, "3. Memory pre-allocation for BWT (lazy SMEM buffers, %ld B fixed): %0.4lf MB\n",
            (long) allocMem, allocMem/1e6);
    fprintf(stderr, "------------------------------------------\n");
}

// Release every per-worker scratch buffer allocated by worker_alloc. The
// nthreads argument must match the value passed to the paired worker_alloc
// call so the per-thread loops iterate over exactly the slots that were
// populated.
void worker_free(worker_t &w, int32_t nthreads)
{
    assert(nthreads > 0);
    // Catch mismatched alloc/free pairs before they drive out-of-bounds frees.
    assert(w.nthreads == nthreads);

    free(w.chain_scratch);
    free(w.regs);
    free(w.alt_oa);
    w.alt_oa = NULL;
    if (w.alt_src) {
        for (int i = 0; i < w.nreads; ++i) mem_meth_project_release(&w.alt_src[i]);
        free(w.alt_src);
        w.alt_src = NULL;
        mem_meth_project_account_slots(w.nreads, 0);
        mem_meth_project_trace_stats();
    }
    free(w.seed_scratch);

    for(int l=0; l<nthreads; l++) {
        _mm_free(w.mmc.seqBufLeftRef[l*CACHE_LINE]);
        _mm_free(w.mmc.seqBufRightRef[l*CACHE_LINE]);
        _mm_free(w.mmc.seqBufLeftQer[l*CACHE_LINE]);
        _mm_free(w.mmc.seqBufRightQer[l*CACHE_LINE]);
    }

    for(int l=0; l<nthreads; l++) {
        free(w.mmc.seqPairArrayAux[l]);
        free(w.mmc.rescue_narrow[l]);
        free(w.mmc.rescue_skip_set[l]);
        rescue_band_batch_free(w.mmc.rescue_band[l]);
        free(w.mmc.seqPairArrayLeft128[l]);
        free(w.mmc.seqPairArrayRight128[l]);
    }

    // NULL-safe: SMEM buffers are now allocated lazily on first batch;
    // workers that never ran a batch leave them as NULL. _mm_free / free
    // are both well-defined on NULL.
    for(int l=0; l<nthreads; l++) {
        mem_seed_scratch_free(&w.mmc, l);
        _mm_free(w.mmc.lim[l]);
    }
}

/* The options the run's one worker is sized from (worker_alloc_ref): the first
 * paired input's, else the first input's. A worker sized for paired input also
 * serves a single-end pass (mem_align_item_reads clamps it, as under -p), but
 * not the reverse, so a run sizes for its widest input. The sizing reads only
 * the pairing flag besides run-wide options. */
static const mem_opt_t *mem_streams_sizing_opt(const ktp_aux_t *aux)
{
    for (int i = 0; i < aux->n_streams; ++i)
        if (aux->streams[i].opt.flag & MEM_F_PE) return &aux->streams[i].opt;
    return &aux->streams[0].opt;
}

// Back-compat wrapper used by the bwa-mem3 pipeline.
void memoryAlloc(ktp_aux_t *aux, worker_t &w, int32_t nreads, int32_t nthreads)
{
    worker_alloc_ref(mem_streams_sizing_opt(aux), w, nreads, nthreads, aux->fmi->idx->bns->l_pac);
}

/* Copy the compute step's --profile counters out of the per-thread kt_for
 * accumulator and into this chunk's profile row (see stage_prof.h).
 *
 * Step 1 has two exits -- a whole cohort, and a partial cohort that is still
 * accumulating slices -- and g_ktfor is reset at every step-1 entry, so a path
 * that forgets to harvest does not merely lose detail: that slice's compute CPU
 * is gone. Both exits call this, so adding a third cannot silently drop it.
 *
 * `sp_p0` is the sp_wall() reading taken at step-1 entry.
 */
static void sp_harvest_proc(prof_chunk_t *p, double sp_p0)
{
    p->proc_wall      = sp_wall() - sp_p0;
    p->proc_cpu       = g_ktfor.proc_cpu;
    p->thr_busy_min   = g_ktfor.thr_busy_min;
    p->thr_busy_max   = g_ktfor.thr_busy_max;
    p->thr_busy_mean  = g_ktfor.thr_busy_mean;
    p->thr_busy_stdev = g_ktfor.thr_busy_stdev;
    /* encode = SAM/BAM-build CPU (accurate, summed over compute threads);
     * compute = the rest of the alignment CPU. Same clock, so subtractable.
     * A slice that only seeds and extends never enters mem_aln2sam, so its
     * encode is legitimately 0 and compute is the whole of proc_cpu. */
    p->encode  = g_ktfor.encode;
    p->compute = (g_ktfor.proc_cpu > g_ktfor.encode)
                 ? g_ktfor.proc_cpu - g_ktfor.encode : NAN;
}

/* Free one written record's per-read allocations. PIPE-F6: name/seq/qual are
 * carved from the item's read_arena, which the write step frees once -- do NOT
 * free them here. comment stays heap-owned (see the reader / --meth notes), and
 * sam/bams are allocated during processing. meth_orig_seq (--meth) is carved
 * from the same arena as seq, so it is not freed here either. */
static void release_read_record(bseq1_t *s)
{
    free(s->comment);
    free(s->sam);
    free(s->bams);
}

/* Free what a SAM-text record carries besides its text. meth_mode populates
 * bams[] regardless of writer state; under DISABLE_OUTPUT both writers are
 * forced NULL and the records land on the SAM-text path, so the per-record
 * bam1_t allocations would otherwise leak (only the pointer array is freed, by
 * release_read_record). Profile-build only, but it skews the very Maximum RSS
 * that bench/run.sh records. */
static inline void sam_text_free_bams(bseq1_t *s)
{
    for (int j = 0; j < s->n_bams; ++j)
        bam_writer_free((struct bam1_t *)s->bams[j]);
}

/* A record's length: l_sam, or strlen when the producer did not record it. */
static inline size_t sam_text_len(const bseq1_t *s)
{
    return s->l_sam != 0 ? (size_t) s->l_sam : strlen(s->sam);
}

#ifndef DISABLE_OUTPUT
/* glibc's fwrite_unlocked and ferror_unlocked skip the per-call FILE lock; the
 * caller holds it (flockfile) for the whole range. Elsewhere plain fwrite and
 * ferror under the same lock. */
#ifdef __GLIBC__
#define SAM_TEXT_FWRITE fwrite_unlocked
#define SAM_TEXT_FERROR ferror_unlocked
#else
#define SAM_TEXT_FWRITE fwrite
#define SAM_TEXT_FERROR ferror
#endif

/* The SAM text output's name for write_sam_text_range's error message: the -o
 * path, or "-" for stdout. Set once in main_mem before the first record. */
static const char *g_sam_out_name = "-";
#endif

/* The SAM-text write of reads [st, ed) of seqs, in order, then their release
 * (release_read_record), shared by the write step and stream_emit_prefix so an
 * early-written record goes out exactly the same way. Each record is written
 * with its known length (l_sam) into the FILE buffer, so no record is
 * strlen'd, and the FILE lock is taken once per range rather than once per
 * record. Same bytes in the same order to the same FILE, through the same
 * buffer (mem_set_sam_out_buffer), so output and write(2) sizes are unchanged,
 * for every record without a NUL byte: fputs, which this replaced (as in bwa and
 * bwa-mem2), stopped at one, while a NUL carried from a read's raw QUAL is now
 * written with the rest of its record (docs/src/whats-different/equivalence.md).
 * A failed or short write is fatal, and so is a stream error set by a write
 * that returned its full length (glibc's line-buffered fwrite can report all
 * bytes taken while its flush hit EFBIG, and the later flush and close then
 * succeed): the range is checked with ferror before the lock is released.
 * Returns the bytes written.
 *
 * Writing the records straight from their own buffers (writev) was measured
 * and rejected: it saves the copy into the FILE buffer but the kernel's
 * per-segment cost on ~300-byte records more than doubled system time. */
static long write_sam_text_range(FILE *fp, bseq1_t *seqs, int st, int ed)
{
    long total = 0;
#ifndef DISABLE_OUTPUT
    flockfile(fp);
#else
    (void) fp;
#endif
    for (int i = st; i < ed; ++i) {
        bseq1_t *s = &seqs[i];
        if (s->sam) {
            const size_t l = sam_text_len(s);
#ifndef DISABLE_OUTPUT
            if (SAM_TEXT_FWRITE(s->sam, 1, l, fp) != l) {
                const int e = errno;
                funlockfile(fp);
                err_fatal_quick(__func__, "failed to write SAM output '%s': %s", g_sam_out_name, strerror(e));
            }
#endif
            total += (long) l;
        }
        sam_text_free_bams(s);
        release_read_record(s);
    }
#ifndef DISABLE_OUTPUT
    if (SAM_TEXT_FERROR(fp)) {
        const int e = errno;
        funlockfile(fp);
        err_fatal_quick(__func__, "failed to write SAM output '%s': %s", g_sam_out_name, strerror(e));
    }
    funlockfile(fp);
#endif
    return total;
}

/* SAM text output buffer. Records go out one fwrite per read (write_sam_text_range), from the stream
 * (stream_emit_prefix, on the process-step thread) and from the write step.
 * With the C library's default buffer (st_blksize, 4 KiB for a file or pipe)
 * every 4 KiB is a write(2), and the streamer, a single thread, falls behind
 * the worker_sam pass: the records it has not written by the end of the pass
 * stay in memory until the next write step, which is what sets peak RSS on a
 * short-read run. A larger buffer makes the streamer write the same bytes in
 * fewer system calls, so it keeps up with more of the pass.
 *
 * MEM_SAM_OUT_BUFFER_DEFAULT bytes, or BWA_MEM3_OUT_BUFFER: 0 keeps the C
 * library's buffer, otherwise MEM_SAM_OUT_BUFFER_MIN..MEM_SAM_OUT_BUFFER_MAX
 * bytes. Anything else is reported on stderr and the default kept, as for
 * BWA_MEM3_STREAM_OUTPUT (never a silent clamp). A terminal keeps
 * its line buffering. Output is byte-identical: the same bytes in the same order
 * to the same FILE; only the size of each write(2) changes. Must run before the
 * first write to fp (setvbuf); the buffer lives for the rest of the process,
 * past the fclose of an -o file and the exit-time flush of stdout. */
#ifndef DISABLE_OUTPUT
#define MEM_SAM_OUT_BUFFER_DEFAULT (1L << 20)
#define MEM_SAM_OUT_BUFFER_MIN     4096L
#define MEM_SAM_OUT_BUFFER_MAX     (1L << 28)

/* The buffer size BWA_MEM3_OUT_BUFFER asks for (0: keep the library's own), read and
 * reported once per process. */
static long mem_sam_out_buffer_bytes(void)
{
    static long cached = -1;
    if (cached >= 0) return cached;
    long n = MEM_SAM_OUT_BUFFER_DEFAULT;
    const char *e = getenv("BWA_MEM3_OUT_BUFFER");
    if (e && *e) {
        int64_t v = 0;
        if (parse_bounded_i64(e, 0, MEM_SAM_OUT_BUFFER_MAX, &v) != 0
            || (v != 0 && v < MEM_SAM_OUT_BUFFER_MIN))
            fprintf(stderr, "WARNING: BWA_MEM3_OUT_BUFFER='%s' is not 0 or a byte count in %ld..%ld; "
                            "ignoring it and using %ld\n",
                    e, MEM_SAM_OUT_BUFFER_MIN, MEM_SAM_OUT_BUFFER_MAX, MEM_SAM_OUT_BUFFER_DEFAULT);
        else
            n = (long) v;
    }
    cached = n;
    return n;
}

static void mem_set_sam_out_buffer(FILE *fp)
{
    static char *buf = NULL;   /* reachable for the life of the process */
    const long n = mem_sam_out_buffer_bytes();
    if (n == 0 || buf != NULL || isatty(fileno(fp))) return;
    buf = (char *) malloc((size_t) n);
    if (buf == NULL) return;                /* keep the default buffer */
    if (setvbuf(fp, buf, _IOFBF, (size_t) n) != 0) { free(buf); buf = NULL; }
}
#endif

/* The write step's per-record calls for (non---meth) --bam output, shared with
 * stream_emit_prefix so an early-written record goes through exactly the same
 * calls. */
static void write_bam_records(struct bam_writer_s *bw, bseq1_t *s)
{
    for (int j = 0; j < s->n_bams; ++j) {
#ifndef DISABLE_OUTPUT
        errno = 0;
        if (bam_writer_write(bw, (struct bam1_t *)s->bams[j]) < 0)
            err_fatal_quick(__func__, "failed to write BAM record: %s",
                            bwa_output_errno() ? strerror(bwa_output_errno()) : "write error");
#else
        (void) bw;
#endif
        bam_writer_free((struct bam1_t *)s->bams[j]);
    }
}

/* Output streaming (SAM text: every item; --bam=0: the last item only, see
 * stream_item). Without it an item's records are all written by its write
 * step, after the process step's last kt_for pass (worker_sam) has finished
 * every read. Earlier items' writes overlap the next item's compute, but the
 * last item's write overlaps nothing, so every run ends with one item's worth
 * of single-threaded record writes, paced by whatever reads the output (all of the
 * output, for a one-batch input). With it, the process-step thread -- which
 * otherwise only waits while the pool runs worker_sam -- writes each finished
 * work item's records as soon as that item and every earlier one are done
 * (kt_for_prefix), and the write step writes the rest.
 *
 * Output is byte-identical: the same strings go to the same FILE (the same
 * bam1_t to the same BAM writer) in the same order. Records leave in read order (kt_for_prefix offers items in order and
 * items tile the reads in order); none is written before the previous
 * pipeline item's write step has returned (items_written == seq, an
 * acquire-load of the write step's release-store); the write step resumes at
 * n_streamed. A record is final once its item has returned: worker_sam writes
 * a read's sam only from the item that owns the read, and nothing in the
 * process step after that pass reads or changes sam.
 *
 * When it is not the item's turn yet the callback declines and is asked again
 * after the next work item finishes. One item per call, so once the pass ends
 * the process step is held up by at most one item's write, never by the rest of
 * a slow consumer's backlog: the next item's compute waits on this step.
 *
 * --profile: streamed records are written inside the process step, so their
 * time is part of its wall time (it is time that step spent waiting on the pool
 * before), and the write step's time and bytes cover only what it wrote. */
typedef struct {
    ktp_aux_t  *aux;
    ktp_data_t *ret;
    bseq1_t    *seqs;      /* the array the worker_sam pass runs over */
    int         turn;      /* the previous item's write step has finished */
} stream_ctx_t;

static int stream_emit_prefix(void *ctx_, int st, int ed)
{
    stream_ctx_t *c = (stream_ctx_t *) ctx_;
    if (!c->turn) {
        if (__atomic_load_n(&c->aux->items_written, __ATOMIC_ACQUIRE) != c->ret->seq)
            return 0;
        c->turn = 1;
    }
    xassert(st == c->ret->n_streamed, "stream_emit_prefix: reads offered out of order");
    struct bam_writer_s *const bw = c->aux->bam_writer;
    if (bw != NULL) {
        for (int i = st; i < ed; ++i) {
            write_bam_records(bw, &c->seqs[i]);
            release_read_record(&c->seqs[i]);
        }
    } else {
        write_sam_text_range(c->aux->fp, c->seqs, st, ed);
    }
    c->ret->n_streamed = ed;
    return 1;
}

/* Does this item stream? SAM text: every item (stream_output). --bam=0: only
 * the item whose read hit the end of the run's last input (stream_bam_last,
 * input_ended). */
static inline int stream_item(const ktp_aux_t *aux, const ktp_data_t *ret)
{
    return aux->stream_output || (aux->stream_bam_last && ret->input_ended
                                  && ret->stream == &aux->streams[aux->n_streams - 1]);
}

/* Arm streaming on w for a worker_sam pass over `seqs` (the process step's
 * cohort array, which becomes ret->seqs), or leave it off. */
static void stream_arm(worker_t &w, stream_ctx_t *c, ktp_aux_t *aux, ktp_data_t *ret, bseq1_t *seqs)
{
    if (!stream_item(aux, ret)) return;
    c->aux = aux; c->ret = ret; c->seqs = seqs; c->turn = 0;
    w.emit_prefix = stream_emit_prefix;
    w.emit_prefix_ctx = c;
}

static void stream_disarm(worker_t &w)
{
    w.emit_prefix = NULL;
    w.emit_prefix_ctx = NULL;
}

/* main_mem's opening of one input stream (mem_stream_open), on the
 * first-slice prefetch thread or its own. */
typedef struct {
    mem_stream_t *s;           /* the stream to open (mem_stream_init has run) */
    int         legacy_reader;
    int         err;           /* MEM_IN_*: which step failed */
    const char *fr_err;        /* the fast reader's reason, for MEM_IN_READER1/2 */
    int         bgzf_threads;  /* BGZF decode workers a file (bgzf_decode_threads) */
    int         bgzf_started[2];   /* workers each reader started (-v 4 report) */
} mem_inputs_t;

/* Worker threads, per input file, that inflate BGZF blocks for the fast
 * reader (fast_reader_set_threads). Up to -t 16 the reader keeps up on one
 * thread, so it stays serial; above that each file gets -t/16 divided by the
 * number of files, rounded up (at least 1, since -t/16 is then at least 1),
 * and at most 4 (on Graviton 4, 4 workers read a BGZF file as fast as the same
 * reads as plain text). Pure, declared in fastmap.h for its unit test. */
int bgzf_decode_threads_default(int n_threads, int n_files)
{
    if (n_threads <= 16 || n_files < 1) return 0;
    const int dflt = (n_threads / 16 + n_files - 1) / n_files;
    return dflt > 4 ? 4 : dflt;   /* 4 workers reach plain-text read speed */
}

/* Set out[0], the workers a file for an input of one file, and out[1], for one
 * of two files, for whichever kinds the run has (one_file, two_files); the
 * other stays as it is. bgzf_decode_threads_default, unless
 * BWA_MEM3_BGZF_THREADS=N sets the per-file count instead (0 keeps the serial
 * reader): digits only, from 0 to FAST_READER_MAX_THREADS (bwa3_env_int_strict);
 * any other value is reported on stderr, once, and the defaults kept. Output is
 * the same either way. main_mem calls this before the inputs are opened, so the
 * warning is printed on its thread, not on the prefetch thread. */
static void bgzf_decode_threads(int n_threads, bool one_file, bool two_files, int out[2])
{
    const int dflt[2] = { bgzf_decode_threads_default(n_threads, 1), bgzf_decode_threads_default(n_threads, 2) };
    const char *e = getenv("BWA_MEM3_BGZF_THREADS");
    bool bad = false;
    const int v = (int)bwa3_env_int_strict(e, 0, FAST_READER_MAX_THREADS, -1, &bad);
    if (one_file) out[0] = v >= 0 ? v : dflt[0];
    if (two_files) out[1] = v >= 0 ? v : dflt[1];
    if (!bad) return;
    fprintf(stderr, "WARNING: BWA_MEM3_BGZF_THREADS='%s' is not a number from 0 to %d; ignoring it and using ",
            e, FAST_READER_MAX_THREADS);
    if (one_file && two_files && dflt[0] != dflt[1])
        fprintf(stderr, "%d for one-file rows and %d for two-file rows\n", dflt[0], dflt[1]);
    else
        fprintf(stderr, "%d\n", dflt[one_file ? 0 : 1]);
}

/* Start each fast reader's BGZF decode workers (in->bgzf_threads), once both
 * files are open, so a `<cmd` input's fork never runs beside the workers. */
static void mem_start_bgzf_workers(mem_inputs_t *in)
{
    mem_stream_t *s = in->s;
    if (in->err != MEM_IN_OK || in->legacy_reader || in->bgzf_threads <= 0) return;
    in->bgzf_started[0] = fast_reader_set_threads(s->fr1, in->bgzf_threads);
    if (s->fr2) in->bgzf_started[1] = fast_reader_set_threads(s->fr2, in->bgzf_threads);
}

/* Open the stream's files and readers (mem_stream_open), then start their
 * BGZF decode workers. On a failure err names the step; the caller reports it.
 * The prefetch thread runs the two steps itself while the index loads,
 * publishing the open between them (preread_main), so the error and the -p
 * warning are left to the caller, which prints them after the load, where
 * main_mem always printed them. The prefetch thread opens only local files
 * and stdin (preread_eligible), whose open neither prints nor starts a
 * process. */
static void mem_open_inputs(mem_inputs_t *in)
{
    in->err = mem_stream_open(in->s, in->legacy_reader, &in->fr_err);
    mem_start_bgzf_workers(in);
}

void mem_stream_init(mem_stream_t *s, const mem_opt_t *base, const char *fn1, const char *fn2)
{
    memset(s, 0, sizeof(*s));
    s->fn1 = fn1;
    if (base->flag & MEM_F_SMARTPE) {
        s->layout = MEM_LAYOUT_INTERLEAVED;
        s->pe_ignored = fn2 != NULL;
    } else if (fn2 != NULL) {
        s->layout = MEM_LAYOUT_PE2;
        s->fn2 = fn2;
    } else {
        s->layout = MEM_LAYOUT_SE;
    }
    s->opt = *base;
    s->opt.flag &= ~(MEM_F_PE | MEM_F_SMARTPE);
    if (s->layout == MEM_LAYOUT_PE2) s->opt.flag |= MEM_F_PE;
    else if (s->layout == MEM_LAYOUT_INTERLEAVED) s->opt.flag |= MEM_F_PE | MEM_F_SMARTPE;
}

/* The header of mem_open_error's message, on either thread that reports it. */
static const char k_open_error_hdr[] = "E::main_mem";

/* What to say of an input that mem_open_inputs could not open. */
static std::string mem_open_error(const mem_inputs_t *in)
{
    const mem_stream_t *s = in->s;
    const std::string source = s->opt.source;
    switch (in->err) {
    case MEM_IN_OPEN1: return source + "fail to open file `" + s->fn1 + "'.";
    case MEM_IN_OPEN2: return source + "failed to open file `" + s->fn2 + "'.";
    case MEM_IN_GZ2:   return source + "fail to open file `" + s->fn2 + "'.";
    default:   /* MEM_IN_READER1, MEM_IN_READER2 */
        return source + (in->fr_err ? in->fr_err : "failed to open input");
    }
}

/* On the read step, when an input has no more reads: close it and open the
 * run's next one, or return 0 when it was the last. The last one stays open
 * for main_mem to close, since each of the other pipeline workers reads its
 * end once more. An input that does not open ends the run with
 * err_fatal_quick, since the other steps still run. Closing here loses no exit status: only a `<cmd` input has one,
 * and a --fastq-list may not name one. */
static int mem_next_stream(ktp_aux_t *aux)
{
    if (aux->cur_read + 1 >= aux->n_streams) return 0;
    mem_stream_close(&aux->streams[aux->cur_read], NULL, NULL);
    mem_inputs_t in;
    memset(&in, 0, sizeof(in));
    in.s = &aux->streams[++aux->cur_read];
    in.legacy_reader = aux->legacy_reader;
    in.bgzf_threads = aux->bgzf_threads[in.s->layout == MEM_LAYOUT_PE2];
    mem_open_inputs(&in);
    if (in.err != MEM_IN_OK) err_fatal_quick(k_open_error_hdr, "%s", mem_open_error(&in).c_str());
    return 1;
}

int mem_stream_open(mem_stream_t *s, int legacy_reader, const char **fr_err)
{
    int fd = -1, fd2 = -1;
    const char *why = NULL;
    s->ko = kopen(s->fn1, &fd);
    if (s->ko == 0) return MEM_IN_OPEN1;
    if (legacy_reader) {
        s->fp = gzdopen(fd, "r");
        if (s->fp == NULL) {
            close(fd);   // gzdopen failed, so nothing else owns fd; kclose does not close it
            kclose(s->ko); s->ko = NULL;
            return MEM_IN_OPEN1;
        }
        s->ks = kseq_init(s->fp);
    } else {
        s->fr1 = fast_reader_dopen(fd, &why);
        if (s->fr1 == NULL) {
            kclose(s->ko); s->ko = NULL;
            if (fr_err != NULL) *fr_err = why;
            return MEM_IN_READER1;
        }
        s->frks = fast_kseq_init(s->fr1);
    }

    if (s->layout != MEM_LAYOUT_PE2) return MEM_IN_OK;
    s->ko2 = kopen(s->fn2, &fd2);
    if (s->ko2 == 0) {
        mem_stream_close(s, NULL, NULL);
        return MEM_IN_OPEN2;
    }
    if (legacy_reader) {
        s->fp2 = gzdopen(fd2, "r");
        if (s->fp2 == NULL) {
            close(fd2);   // gzdopen failed, so nothing else owns fd2; kclose does not close it
            mem_stream_close(s, NULL, NULL);
            return MEM_IN_GZ2;
        }
        s->ks2 = kseq_init(s->fp2);
    } else {
        s->fr2 = fast_reader_dopen(fd2, &why);
        if (s->fr2 == NULL) {
            mem_stream_close(s, NULL, NULL);
            if (fr_err != NULL) *fr_err = why;
            return MEM_IN_READER2;
        }
        s->frks2 = fast_kseq_init(s->fr2);
    }
    return MEM_IN_OK;
}

void mem_stream_close(mem_stream_t *s, int *rc1, int *rc2)
{
    int r1 = 0, r2 = 0;
    err_fatal_reader_source(s->opt.source);   /* zlib reports a cut .gz at close (err_gzclose) */
    /* Which reader a file has is read from its handles: --legacy-reader's
     * gzFile (fp), or the fast reader (fr1). A file whose reader did not
     * open has neither. */
    if (s->fp != NULL) { kseq_destroy(s->ks); err_gzclose(s->fp); }
    else if (s->fr1 != NULL) { fast_kseq_destroy(s->frks); fast_reader_close(s->fr1); }
    // kclose reaps a `<cmd` input producer and returns its non-zero exit status.
    if (s->ko != NULL) r1 = kclose(s->ko);
    if (s->fp2 != NULL) { kseq_destroy(s->ks2); err_gzclose(s->fp2); }
    else if (s->fr2 != NULL) { fast_kseq_destroy(s->frks2); fast_reader_close(s->fr2); }
    if (s->ko2 != NULL) r2 = kclose(s->ko2);
    s->ko = s->ko2 = NULL;
    s->fp = s->fp2 = NULL;
    s->ks = s->ks2 = NULL;
    s->fr1 = s->fr2 = NULL;
    s->frks = s->frks2 = NULL;
    if (rc1 != NULL) *rc1 = r1;
    if (rc2 != NULL) *rc2 = r2;
    err_fatal_reader_source(NULL);
}

/* Whether the inputs mem_open_inputs would open can be opened on the
 * prefetch thread: every one is a local path or stdin ("-"). A `<cmd` input's
 * open forks a producer, which then must not outlive a run that fails during
 * the load, and a URL's open prints its own lookup and connect errors; both
 * are opened after the load, as before. The second input counts only when it
 * is opened (MEM_LAYOUT_PE2; not under -p). */
static int preread_eligible(const mem_inputs_t *in)
{
    const mem_stream_t *s = in->s;
    if (!kopen_is_local_path(s->fn1) && strcmp(s->fn1, "-") != 0) return 0;
    if (s->fn2 != NULL && !kopen_is_local_path(s->fn2) && strcmp(s->fn2, "-") != 0) return 0;
    return 1;
}

/* First-slice prefetch. main_mem fixes task_size and the cohort-slice settings
 * before it loads the index, then opens the inputs and runs the first read
 * step on a helper thread (preread_main) while the index loads. Where that
 * read would slow the load or overlap nothing (preread_hold_default: by default
 * an x86-64 host that caps the load at 8 workers, and any host whose index is
 * staged in shared memory), the thread still opens the inputs during the load
 * but holds the read until main_mem says the load is over (preread_go), so the
 * read overlaps the pipeline's set-up instead. After the load
 * it waits only for the open (preread_wait_open), where it used to open the
 * inputs itself, and the pipeline adopts the thread as its worker 0
 * (preread_adopt), so the output checks, the header and the pipeline's set-up
 * do not wait for input any longer than they did. Opening and reading use only
 * the options, the readers and those settings: main_mem sets them before the
 * thread starts, and the thread is the readers' only user until the pipeline
 * adopts it, so the slice is the one the pipeline would have read itself: same
 * request, same boundary, same order. The only option fields main_mem sets
 * after the start are --alt-project's, after the load, and the thread reads
 * none of them: the read-memo eligibility test, which reads alt_lift, waits for
 * preread_take. The pipeline's first read step returns the slice
 * (preread_take). That call is the first step-0 call of the run: worker 0
 * takes step 0 first, and step 0 runs one worker at a time (ktp_worker).
 *
 * Everything else the read step does is put off to preread_take, so that what
 * a run prints, writes and exits with is unchanged:
 *  - its stderr lines (the read step's own) are held back on a bseq_diag_t
 *    and printed there, in order;
 *  - an input error in the first slice (a malformed record, or paired files
 *    with different read counts) does not exit during the index load, before
 *    the SAM header is written: bseq_read_fast holds the error back and
 *    returns no reads, and preread_take raises it with the same message;
 *  - the read-memo pre-pass on a whole first cohort (an input that fits in the
 *    first slice) runs there, on the pipeline thread, as before. Its module map
 *    is a C++ static, and when the index load or a later setup step fails the
 *    main thread calls exit() while this thread may still be running (or
 *    blocked on a quiet stdin; preread_discard); the thread must not touch
 *    anything exit() tears down.
 * Only the fast reader reads ahead, and only from local files and stdin
 * (preread_eligible): --legacy-reader's reader prints and exits on its own, so
 * with it there is no prefetch, and main_mem opens the inputs after the load
 * and the pipeline reads the first slice, as before. */
typedef struct {
    ktp_aux_t    *aux;      /* the run; the read step reads aux->streams[0] */
    mem_inputs_t *in;       /* that stream's opening */
    ktp_data_t   *ret;      /* the first read step's item; NULL at clean EOF */
    bseq_diag_t   diag;     /* its stderr lines and any input error, held back */
    int           memo;     /* the read-memo pre-pass may be due on ret: the
                             * item qualifies by shape, and preread_take
                             * applies the eligibility test */
    int           pending;  /* the read step ran, and ret is not yet handed to
                             * the pipeline; read only after the join */
    pthread_t     tid;
    int           started;  /* the thread runs, or has not been joined yet */
    int           opened;   /* mem_stream_open returned (g_preread_mu) */
    int           workers;  /* and the BGZF decode workers were started, so
                             * in->bgzf_started is final (g_preread_mu) */
    int           done;     /* the read is over (g_preread_mu) */
    /* After the read the thread waits (g_preread_mu) to be adopted as the
     * pipeline's worker 0 (preread_adopt: it then runs adopt_fn(adopt_arg)
     * and the pipeline joins it) or released (preread_join: it returns).
     * Its allocator heap holds the first slice, so it stays alive as a
     * pipeline thread that frees and reuses that memory, as a pipeline
     * reader would; a thread that exits leaves its heap's pages behind. */
    void       *(*adopt_fn)(void *);
    void         *adopt_arg;
    int           release;
    /* The read waits for the index load (preread_hold): the thread opens the
     * inputs at once, then reads only when main_mem says the load is over
     * (preread_go, `go`, g_preread_mu), so the read overlaps the pipeline's
     * set-up and not the load. A release that comes first skips the read. */
    int           hold;
    int           hold_shm; /* the default held it: the index is staged in shm */
    int           go;
} preread_t;

/* ---- Reads held two bits a base (read_pack.h) ------------------------------
 * The reader packs every read of only uppercase A/C/G/T; step 1 unpacks a
 * slice's packed reads into its stream's seq_unpack_arena before anything reads their
 * bases, and frees that arena once the cohort's records are built. So a batch
 * waiting for step 1, and one being written, hold a quarter of a byte a base
 * for those reads instead of a byte.
 *
 * The unpack runs on the step-1 pool in two passes over groups of reads: count
 * each group's bytes, prefix-sum the groups (serial, one entry per group), then
 * unpack each group into its own range of one buffer. */
enum { SEQ_UNPACK_GROUP = 256 };

typedef struct {
    bseq1_t *seqs;
    int      n;
    int64_t *off;     /* per group: bytes, then (after the prefix sum) offset */
    char    *buf;
} seq_unpack_ctx_t;

static void seq_unpack_count(void *data, int g0, int ng, int /*tid*/)
{
    seq_unpack_ctx_t *c = (seq_unpack_ctx_t *) data;
    for (int g = g0; g < g0 + ng; ++g) {
        const int e = (g + 1) * SEQ_UNPACK_GROUP < c->n ? (g + 1) * SEQ_UNPACK_GROUP : c->n;
        int64_t bytes = 0;
        for (int i = g * SEQ_UNPACK_GROUP; i < e; ++i)
            if (c->seqs[i].seq_packed == BSEQ_SEQ_PACKED) bytes += (int64_t) c->seqs[i].l_seq + 1;
        c->off[g] = bytes;
    }
}

static void seq_unpack_fill(void *data, int g0, int ng, int /*tid*/)
{
    seq_unpack_ctx_t *c = (seq_unpack_ctx_t *) data;
    for (int g = g0; g < g0 + ng; ++g) {
        const int e = (g + 1) * SEQ_UNPACK_GROUP < c->n ? (g + 1) * SEQ_UNPACK_GROUP : c->n;
        char *dst = c->buf + c->off[g];
        for (int i = g * SEQ_UNPACK_GROUP; i < e; ++i) {
            bseq1_t *s = &c->seqs[i];
            if (s->seq_packed != BSEQ_SEQ_PACKED) continue;
            read_unpack_acgt((const uint8_t *) s->seq, (size_t) s->l_seq, dst);
            s->seq = dst;
            s->seq_packed = BSEQ_SEQ_UNPACKED;
            dst += (size_t) s->l_seq + 1;
        }
    }
}

/* n_threads: the step-1 pool's size (worker_t.nthreads), so these passes reuse
 * the pool kt_for runs mem_process_seqs on rather than resizing it. */
static void seq_unpack_slice(const ktp_aux_t *aux, mem_stream_t *st, bseq1_t *seqs, int n, int n_threads)
{
    if (!aux->pack_reads || aux->legacy_reader || n <= 0) return;
    const int ng = (n + SEQ_UNPACK_GROUP - 1) / SEQ_UNPACK_GROUP;
    seq_unpack_ctx_t c = { seqs, n, NULL, NULL };
    c.off = (int64_t *) malloc((size_t) ng * sizeof(int64_t));
    if (c.off == NULL) err_fatal_quick(__func__, "failed to allocate %d unpack offsets", ng);
    kt_for_nt_b(seq_unpack_count, &c, ng, n_threads, 8);
    int64_t total = 0;
    for (int g = 0; g < ng; ++g) {
        const int64_t b = c.off[g];
        c.off[g] = total;
        total += b;
    }
    if (total > 0) {
        if (st->seq_unpack_arena == NULL) st->seq_unpack_arena = read_arena_create();
        c.buf = (char *) read_arena_alloc(st->seq_unpack_arena, (size_t) total);
        kt_for_nt_b(seq_unpack_fill, &c, ng, n_threads, 8);
    }
    free(c.off);
}

/* --meth SAM text: format a batch's records on the step-1 pool.
 *
 * The --meth records are bam1_t, which the write step used to hand to htslib
 * one at a time (sam_write1 formats each to text on that one thread). On a
 * 16-thread run that serial formatting outlasted the next batch's compute, so
 * the workers idled about half of the run. Here the batch is cut into the
 * write step's QNAME groups (the same rule: under paired-end input two adjacent
 * reads with one name), and each group's records are formatted to text in
 * parallel (meth_bam_format_group: QC-fail propagation, then sam_format1 +
 * '\n' per record, in record order). The write step then writes the text in
 * read order. Byte-identical: the same records, the same text, the same order;
 * only the thread that formats them changes. */
typedef struct {
    bseq1_t                 *seqs;
    const int               *gst;   /* group g is reads [gst[g], gst[g+1]) */
    const meth_bam_writer_t *bw;
} meth_fmt_ctx_t;

static void meth_fmt_groups(void *data, int g0, int ng, int /*tid*/)
{
    meth_fmt_ctx_t *c = (meth_fmt_ctx_t *) data;
    for (int g = g0; g < g0 + ng; ++g)
        if (meth_bam_format_group(c->bw, &c->seqs[c->gst[g]], c->gst[g + 1] - c->gst[g]) < 0)
            err_fatal_quick(__func__, "failed to format meth SAM record for read \"%s\"",
                            c->seqs[c->gst[g]].name);
}

static void meth_preformat_item(const mem_opt_t *opt, bseq1_t *seqs, int n, int n_threads)
{
    if (n <= 0) return;
    const int pe = (opt->flag & MEM_F_PE) != 0;
    int *gst = (int *) malloc(((size_t) n + 1) * sizeof(int));
    if (gst == NULL) err_fatal_quick(__func__, "failed to allocate %d meth group starts", n + 1);
    int ng = 0;
    for (int i = 0; i < n; ) {
        gst[ng++] = i;
        i += (pe && i + 1 < n && strcmp(seqs[i].name, seqs[i + 1].name) == 0) ? 2 : 1;
    }
    gst[ng] = n;
    meth_fmt_ctx_t c = { seqs, gst, g_meth_bam_writer };
    kt_for_nt_b(meth_fmt_groups, &c, ng, n_threads, 64);
    free(gst);
}

/* Free the cohort's unpacked bases once its records are built. A read marked
 * BSEQ_SEQ_UNPACKED keeps a dangling seq from here on; nothing reads it (the
 * write step reads only sam/bams, see its read_arena_destroy). Not walked to
 * NULL the pointers: that would be one more pass over the cohort, and a pool
 * pass here would also replace mem_process_seqs' as the one --profile's
 * balance stats describe. */
static void seq_unpack_release(mem_stream_t *st)
{
    read_arena_destroy(st->seq_unpack_arena);
    st->seq_unpack_arena = NULL;
}

/* BWA3_READS_2BIT: 1 packs, 0 holds every read as ASCII; unset or empty takes
 * the default, 0 on every architecture. Packing lowers peak RSS by 0.04-0.21
 * GB but costs CPU: 0.1-1.2% on x86, and 0.1-0.2% on Graviton 4 (arm64), where
 * it saved 0.3-0.7% of peak RSS. Any other value is reported and the default
 * kept, so a typo cannot silently pick a path. */
#define MEM_READS_2BIT_DEFAULT 0
static int mem_reads_2bit_enabled(void)
{
    const char *e = getenv("BWA3_READS_2BIT");
    const int pin = bwa3_env_pin01_parse(e);
    if (pin >= 0) return pin;
    if (pin == -2) fprintf(stderr, "[W::bwa-mem3] ignoring BWA3_READS_2BIT=%s (expected 0 or 1)\n", e);
    return MEM_READS_2BIT_DEFAULT;
}

/* --meth: project one read in place for seeding, as bwameth's `c2t` does: C->T
 * on R1 (`is_r2` 0), G->A on R2. Keeps the original bases in s->meth_orig_seq,
 * carved from `orig_arena` (mem passes the batch's read arena, or the cohort's
 * while a cohort is still being sliced), and sets s->meth_base_ot (R1=OT=1,
 * R2=OB=0); a control byte in an ASCII read is first written as N. Shared by
 * mem's read ingest and `pestat`, so both align the same projected reads. */
void mem_meth_project_read(bseq1_t *s, int is_r2, read_arena_t *orig_arena)
{
    char from = is_r2 ? 'G' : 'C';
    char from_lo = is_r2 ? 'g' : 'c';
    char to   = is_r2 ? 'A' : 'T';
    int l = s->l_seq;
    if (s->seq_packed == BSEQ_SEQ_PACKED) {
        /* A packed read (read_pack.h) holds only uppercase
         * A/C/G/T, so the ASCII path below would change no
         * control byte and touch no lowercase base: it would copy
         * the bases to meth_orig_seq and replace `from` by `to`.
         * Do exactly that on the packed form -- unpacking gives
         * the same ASCII copy, and the projected read is still
         * all A/C/G/T, so it stays packed and unpacks in step 1
         * to the bytes the ASCII projection writes. */
        xassert(orig_arena != NULL, "--meth: no read arena for meth_orig_seq");
        s->meth_orig_seq = (char *)read_arena_alloc(orig_arena, (size_t)l + 1);
        read_unpack_acgt((const uint8_t *)s->seq, (size_t)l, s->meth_orig_seq);
        s->meth_base_ot = is_r2 ? 0 : 1;
        read_pack_replace((uint8_t *)s->seq, (size_t)l, is_r2 ? 2u : 1u, is_r2 ? 0u : 3u);
        return;
    }
    /* The fast FASTQ reader keeps a sequence line's full parsed
     * length even when it holds a control byte (0, TAB, CR, ...).
     * Everything below treats s->seq as l_seq ASCII bases, and such
     * a byte would be scored as base code 0-3 by extension while
     * SEQ printed N. Write each as N before any copy is taken, so
     * seeding, extension, SEQ and meth_orig_seq all see one base. */
    for (int j = 0; j < l; ++j)
        if ((unsigned char)s->seq[j] < 0x20) s->seq[j] = 'N';
    /* No carrier comment: XR:Z is derived from meth_base_ot (set
     * below) and the original bases live in meth_orig_seq, so the
     * read's FASTQ comment (copy_comment is forced on under --meth,
     * so -C barcode/UMI tags pass through) is left as the reader
     * produced it. */
    /* Retain the ORIGINAL (unconverted) read bases as a first-class
     * field BEFORE the in-place projection below overwrites s->seq.
     * Same orientation/order as s->seq (original read order, ASCII);
     * downstream consumers must RC it wherever they RC s->seq — see
     * the bseq1_t.meth_orig_seq orientation contract in bwa.h.
     * Copy exactly l_seq bytes rather than strdup: every consumer
     * reads l_seq bytes of this copy, and l_seq, not a terminator,
     * is the read's length (a strdup stopped at an embedded 0 byte
     * before the normalization above existed). Carved from the
     * cohort's read arena like s->seq (released with it by the
     * write step), so it costs no malloc of its own. */
    xassert(orig_arena != NULL, "--meth: no read arena for meth_orig_seq");
    s->meth_orig_seq = (char *)read_arena_alloc(orig_arena, (size_t)l + 1);
    memcpy(s->meth_orig_seq, s->seq, (size_t)l);
    s->meth_orig_seq[l] = '\0';
    /* --meth: read-number chemistry (R1=OT=1, R2=OB=0) for the
     * seed-chemistry filter in meth_seed_to_orig. */
    s->meth_base_ot = is_r2 ? 0 : 1;
    /* Project in place. */
    for (int j = 0; j < l; ++j) {
        char c = s->seq[j];
        if (c == from || c == from_lo) s->seq[j] = to;
    }
}

int mem_input_refused(const char *fn, const unsigned char *buf, int64_t n, int at_end, char *msg, size_t msg_len)
{
    const char *fmt = n < 0 ? NULL : aln_input_format(buf, (size_t)n, at_end);
    if (fmt == NULL) return 0;
    snprintf(msg, msg_len,
             "input `%s' is %s, not FASTQ or FASTA. Convert it with samtools: "
             "`samtools fastq in.%s | bwa-mem3 mem [your options] -p ref.fa -' for paired reads "
             "(run `samtools collate' first if mates are not adjacent), without -p for single-end reads",
             fn, fmt, aln_input_ext(fmt));
    return 1;
}

/* Refuse a SAM, BAM or CRAM input, which the FASTQ parsers would read as
 * junk records (aln_input.h has the rule). Runs once per stream, in its first
 * read step: the bytes looked at are the parser's own first buffer, which it
 * then parses, so nothing is read twice or lost on a pipe. It is not done when
 * the input is opened, which must not wait on a pipe for more than the codec
 * sniff (fast_reader_dopen). The error is raised, or held, as the reader's own.
 * A split run's ranks start inside the input: its driver looks instead. */
static void mem_check_inputs(const mem_stream_t *st, int legacy_reader)
{
    const char *const fn[2] = { st->fn1, st->fn2 };
    void *const ks[2] = { legacy_reader ? (void *)st->ks  : st->frks,
                          legacy_reader ? (void *)st->ks2 : st->frks2 };
    for (int k = 0; k < 2 && ks[k] != NULL; ++k) {
        const unsigned char *buf = NULL;
        int at_end = 0;
        const int64_t n = legacy_reader ? kseq_peek(ks[k], &buf, &at_end)
                                        : fast_kseq_peek(ks[k], &buf, &at_end);
        if (n < 0) return;   /* a decode error: the read that follows reports it */
        char msg[MEM_INPUT_REFUSED_MSG];
        if (!mem_input_refused(fn[k], buf, n, at_end, msg, sizeof msg)) continue;
        bseq_diag_fatal(__func__, msg);
        return;
    }
}

/* The pipeline's read step (step 0): read the next slice, or the next whole
 * cohort, into a new item. With pr (the first-slice prefetch, on its thread,
 * with pr->diag installed), a held-back input error abandons the read (NULL)
 * and the read-memo pre-pass is left to preread_take (pr->memo). Its stderr
 * lines go through bseq_diag_printf, which prints them at once on the
 * pipeline's threads. */
static ktp_data_t *kt_read_step(ktp_aux_t *aux, preread_t *pr)
{
    {
        /* The input being read, and its options: the pairing flags below are
         * the input's, everything else in them is the run's. */
        mem_stream_t *const st = &aux->streams[aux->cur_read];
        const mem_opt_t *const opt = &st->opt;
        ktp_data_t *ret = (ktp_data_t *) calloc(1, sizeof(ktp_data_t));
        xassert(ret != NULL, "out of memory: ret");
        ret->stream = st;
        uint64_t tim = __rdtsc();
        double sp_r0 = 0.0;
        if (sp_enabled()) {
            sp_chunk_init(&ret->prof); sp_read_reset();
            ret->prof.chunk_start = sp_run_elapsed();   /* timeline anchor */
            sp_r0 = sp_wall();
        }

        /* Read "reads" from input file (fread).
         *
         * A cohort is one task_size batch. Normally it is read in a single call
         * and this is exactly the old code path. When slicing is enabled the
         * FIRST cohort is read as a ramp of growing slices: the first is an
         * absolute cohort_ramp_first bases (16 Mbase by default, capped at
         * task/2) and each next is cohort_ramp_ratio times the previous (1.6 by
         * default), for at most cohort_slices slices. Compute therefore starts
         * working while the rest is still being read -- only the first read of a
         * run overlaps nothing, and it is the largest single unhidden cost in
         * the pipeline.
         *
         * The target for every slice is clamped to the bases the cohort still
         * needs. That clamp is load-bearing, not defensive: both readers stop at
         * the first whole-record, even-n boundary at or PAST the requested size,
         * so each slice overshoots independently. Reading T/8 + T/4 + T/2 + T/8
         * without the clamp lands at T + e1+e2+e3+e4, whereas one read of T lands
         * at T + e -- a different last record, hence a different cohort, hence a
         * different mem_pestat. With the clamp, the first even-n boundary at or
         * past (cohort_bases + slice_target) is provably the same record as the
         * first at or past T whenever the slice crosses T, because every earlier
         * boundary sits strictly below it. */
        int64_t slice_target = aux->task_size - st->cohort_bases;
        if (slice_target <= 0) slice_target = aux->task_size;   /* new cohort */
        /* Normally only the first cohort ramps -- later ones are already
         * overlapped by the pipeline. slice_all is a STRESS knob for the
         * identity test: it slices EVERY cohort and drops the efficiency floor,
         * so a short run exercises the accumulator, the cohort-id advance and
         * the boundary clamp at dozens of boundaries instead of one. It is not
         * a performance mode -- tiny slices cost more in kt_for passes and lost
         * SIMD batching than they can ever recover in overlap. */
        if (aux->cohort_slices > 0 &&
            (aux->cohort_slice_all || aux->cohort_index == 0) &&
            st->cohort_slice < aux->cohort_slices) {
            /* How fast the ramp is allowed to grow. Doubling every slice is only
             * free while the reader can deliver slice k+1 inside the time step 1
             * spends on slice k; past that the ramp starves the very pipeline it
             * exists to fill. See cohort_ramp_ratio in fastmap.h. */
            double ratio = aux->cohort_ramp_ratio;
            int64_t ramped;
            if (st->cohort_slice == 0 || st->ramp_prev_target <= 0) {
                /* The first slice is an ABSOLUTE size, not a fraction of the
                 * cohort. Both costs it trades against are absolute -- its own
                 * read overlaps nothing, and every extra slice costs one more
                 * kt_for pass -- so nothing about the right answer scales with
                 * task_size. Sizing it as task_size/ratio^depth made it grow with
                 * -t, which is backwards: task_size is chunk_size * n_threads, so
                 * at -t 128 a 1280 Mbase cohort would open with a 76 Mbase slice
                 * and 0.37 s of pure unhidden fill, against 0.077 s for a fixed
                 * 16 Mbase. The penalty grows linearly with thread count.
                 *
                 * Capped at half the cohort so a small task_size (a short test,
                 * or an explicit -K) still gets at least two slices.
                 *
                 * The stress knob keeps the fractional shape on purpose: it
                 * exists to make a short run cross as many cohort boundaries as
                 * possible, and is explicitly not a performance mode. */
                if (aux->cohort_ramp_first > 0 && !aux->cohort_slice_all) {
                    ramped = aux->cohort_ramp_first;
                    if (ramped > aux->task_size >> 1) ramped = aux->task_size >> 1;
                } else if (ratio == 2.0) {
                    /* Ratio 2 keeps the original integer shift, so pinning the
                     * ratio to 2 with --cohort-ramp-first 0 reproduces the
                     * pre-existing slice sizes exactly rather than approximately
                     * via pow(). That exactness is what makes an A/B against the
                     * old shape meaningful. */
                    int shift = (int)(aux->cohort_slices - st->cohort_slice);
                    if (shift > COHORT_SLICES_MAX) shift = COHORT_SLICES_MAX;
                    ramped = aux->task_size >> shift;
                } else {
                    double denom = pow(ratio, (double)aux->cohort_slices);
                    ramped = (denom > 1.0)
                             ? (int64_t)((double)aux->task_size / denom)
                             : aux->task_size;
                }
            } else {
                /* Saturate in double space, before the narrowing cast. The
                 * ratio is only validated as > 1.0, so a sweep value like 30
                 * or 100 compounds ramp_prev_target past INT64_MAX within a
                 * handful of slices, and converting an out-of-range double to
                 * int64_t is undefined behaviour. Saturating at task_size
                 * costs nothing: slice_target is never above task_size, so a
                 * ramp at or past it already means "the whole cohort", and it
                 * keeps the stored ramp_prev_target from compounding away. */
                const double grown = (double)st->ramp_prev_target * ratio;
                ramped = (grown >= (double)aux->task_size)
                         ? aux->task_size
                         : (int64_t)grown;
            }

            /* A slice must stay large enough for its own SMEM/BSW batching to be
             * efficient; below this the extra kt_for passes cost more than the
             * overlap they buy. The stress knob deliberately bypasses this. */
            int64_t floor_bases = aux->cohort_slice_all ? 1 : 1000000;
            if (ramped < floor_bases) ramped = floor_bases;
            /* Remember the REQUESTED size, not what the reader returns: the ramp
             * shape must not drift with each slice's whole-record overshoot. */
            st->ramp_prev_target = ramped;
            if (ramped < slice_target) slice_target = ramped;
        }

        err_fatal_reader_source(opt->source);
        if (!st->inputs_checked) {
            st->inputs_checked = 1;
            mem_check_inputs(st, aux->legacy_reader);
            if (pr != NULL && pr->diag.fatal) {   /* held back, as below */
                free(ret);
                return NULL;
            }
        }

        int64_t sz = 0;
        /* ONE arena per cohort, not per read call. The accumulator below copies
         * only the bseq1_t structs into the stream's cohort_seqs and shares name/seq/qual
         * BY POINTER -- so those bytes must outlive the slice that carved them and
         * stay alive until the whole cohort has been paired and written. Carrying
         * the cohort's arena into each slice's read gives exactly that: the reader
         * appends to it (see read_arena.h -- blocks are chained and never moved,
         * so earlier pointers stay valid), and the completing slice hands the
         * single arena to the write stage, which destroys it once.
         *
         * Scoping the arena per read call instead is a use-after-free: the write
         * stage destroys every item's arena unconditionally, including the empty
         * items partial slices return, freeing the strings the cohort still
         * references. */
        ret->read_arena = st->cohort_arena;
        const int smart_pair = (opt->flag & MEM_F_SMARTPE) != 0;
        ret->seqs = aux->legacy_reader
            ? bseq_read_orig(slice_target, &ret->n_seqs, st->ks, st->ks2, &sz, &ret->read_arena,
                             smart_pair, &st->legacy_held)
            : bseq_read_fast_ex(slice_target, &ret->n_seqs, st->frks, st->frks2, &sz, &ret->read_arena, aux->copy_comment,
                                aux->pack_reads, smart_pair);
        if (pr != NULL && pr->diag.fatal) {
            /* An input error, held back: preread_take raises it. */
            free(ret);
            return NULL;
        }
        st->cohort_arena = ret->read_arena;

        /* A short read means the input ran out, which ends the cohort early. */
        st->cohort_bases += sz;
        /* Is a cohort mid-accumulation? cohort_slice counts the partial slices of
         * the current cohort and is reset the moment one completes, so a non-zero
         * value means step 1 is holding earlier slices that still have to be
         * paired and emitted. Read from cohort_slice rather than cohort_n because
         * only step 0 touches it: step 0 and step 1 run concurrently on different
         * items, and cohort_n belongs to step 1. Captured before the bookkeeping
         * below resets it. */
        /* Single-end input: a slice of the ramp is a batch of its own. Nothing
         * about a single-end read depends on which reads share its batch (there
         * is no insert-size estimate to make from the whole cohort), so a slice
         * need not wait for the rest: it goes through the process and write
         * steps as a complete batch, on the path every later batch takes
         * (mem_process_seqs, which for single-end builds and writes each work
         * item's records as it is aligned). Held back as part of a cohort, its
         * regions stayed in memory until the cohort's last slice had been
         * aligned, which made the first cohort the run's memory peak. The ramp
         * itself is unchanged: the same slices are read at the same sizes, and
         * the reads reach the output in the same order. */
        const int standalone = mem_slices_are_items(opt);
        const int mid_cohort = (st->cohort_slice > 0) && !standalone;
        /* The input ran out during (or before) this read. Not set when the
         * input ends exactly where a read is satisfied: that read is full, and
         * EOF only shows on the next, empty read. For an unsliced cohort that
         * empty read is dropped, so its last batch is not marked (and, at
         * --bam=0, not streamed); a sliced cohort is flushed by an empty item,
         * which is marked. */
        ret->input_ended = (sz < slice_target) || (ret->seqs == NULL) || (ret->n_seqs == 0);
        const int ramp_done = ret->input_ended || (st->cohort_bases >= aux->task_size);
        ret->cohort_complete = ramp_done || standalone;
        if (ramp_done) {
            st->cohort_bases = 0;
            st->cohort_slice = 0;
            st->ramp_prev_target = 0;
            aux->cohort_index++;
            /* This item carries the cohort's arena to the write stage, which
             * destroys it. Drop our reference so the NEXT cohort starts fresh. */
            st->cohort_arena = NULL;
        } else if (standalone) {
            /* A single-end slice: the ramp goes on (cohort_bases, cohort_slice
             * and ramp_prev_target carry to the next read), but this item is a
             * whole batch and owns its arena, which its write step destroys. */
            st->cohort_slice++;
            st->cohort_arena = NULL;
        } else {
            st->cohort_slice++;
            /* Partial slice: the arena stays with the cohort, not this item. The
             * write stage destroys ret->read_arena unconditionally, so it must
             * not see it here -- the strings are still live. */
            ret->read_arena = NULL;
        }

        tprof[TPROF_READ_IO][0] += __rdtsc() - tim;

        if (sp_enabled()) {
            ret->prof.read_wall = sp_wall() - sp_r0;
            /* Only the fast reader is instrumented; the legacy reader leaves the
             * sub-splits at their NaN init (blank) rather than reporting a fake 0. */
            if (!aux->legacy_reader) {
                sp_read_get(&ret->prof.read_diskwait, &ret->prof.read_decompress, &ret->prof.read_parse);
                sp_read_get_bytes(&ret->prof.read_bytes_in, &ret->prof.bgzf_blocks);
            }
            ret->prof.n_reads = ret->n_seqs;
            ret->prof.n_bp = sz;
        }

        /* `read_chunk` keeps meaning the COHORT (batch) target, as it did before
         * slicing existed. Reporting slice_target here instead would repurpose an
         * existing field rather than add one: the batch size is the thing this
         * change is careful NOT to move -- byte-identity depends on it -- so it is
         * exactly what a reader of this line wants, and
         * test/regression/chunk_cap_optin.sh asserts on it. The slice request is
         * reported as its own field, and only when the cohort is actually being
         * sliced, so the common single-slice line stays character-for-character
         * what it was. `work_chunk_size` is unchanged: bases actually delivered by
         * this read, which for a slice is that slice's real size (the readers stop
         * at the first whole-record boundary at or past the request, so delivered
         * and requested differ). */
        if (slice_target != aux->task_size)
            bseq_diag_printf("[0000] read_chunk: %lld, slice: %lld, work_chunk_size: %lld, nseq: %d%s\n",
                    (long long)aux->task_size, (long long)slice_target,
                    (long long)sz, ret->n_seqs,
                    ret->cohort_complete ? "" : " (cohort slice)");
        else
            bseq_diag_printf("[0000] read_chunk: %lld, work_chunk_size: %lld, nseq: %d%s\n",
                    (long long)aux->task_size, (long long)sz, ret->n_seqs,
                    ret->cohort_complete ? "" : " (cohort slice)");

        /* No reads. Normally that is clean EOF: returning 0 retires this worker.
         * But if a cohort is still accumulating, the input ended exactly ON a
         * slice boundary (the previous slice delivered at least its target, so it
         * did not end the cohort, and there is nothing left to read). Its earlier
         * slices are already aligned and still have to be paired, emitted, and
         * have their arena destroyed. Retiring here dropped them silently --
         * short output, exit status 0. Hand step 1 an empty item instead: the
         * accumulator appends nothing, aligns nothing, and flushes the cohort. */
        if (ret->seqs == 0 && !mid_cohort) {
            free(ret);
            return 0;
        }
        /* The fast reader was told copy_comment and left every comment NULL
         * without it, so only the legacy reader's comments need this pass. */
        if (!aux->copy_comment && aux->legacy_reader){
            for (int i = 0; i < ret->n_seqs; ++i){
                free(ret->seqs[i].comment);
                ret->seqs[i].comment = 0;
            }
        }

        /* Inline bwameth-style c2t conversion on read ingest. Matches
         * `bwameth.py c2t R1.fq R2.fq`: R1 reads get C→T, R2 reads get G→A.
         * The original sequence is kept in meth_orig_seq and the conversion
         * type in meth_base_ot (the YS:Z/YC:Z comment carriers they replaced
         * are no longer written).
         *
         * R1/R2 classification:
         *   - Non-smart-pair PE (two FASTQs): records are strictly
         *     interleaved R1/R2/R1/R2… in ret->seqs, so record parity
         *     (i & 1) identifies R2.
         *   - Smart-pair (-p, single stream): the stream can contain
         *     orphans, so parity mis-tags them. Classify by adjacent-name
         *     pairing (bseq_classify's rule, bseq_pair_waits) — if this
         *     read's name matches the previous unmatched read's name, it is
         *     R2; otherwise it starts a new pair as R1. The batch holds
         *     whole templates (the readers cut -p input only between them),
         *     so a batch never starts with an R2.
         *   - SE: always R1. */
        if (opt->meth_mode) {
            int is_pe    = (opt->flag & MEM_F_PE) != 0;
            int is_smart = (opt->flag & MEM_F_SMARTPE) != 0;
            int prev_is_r1 = 0;
            for (int i = 0; i < ret->n_seqs; ++i) {
                bseq1_t *s = &ret->seqs[i];
                int is_r2;
                if (!is_pe) {
                    is_r2 = 0;
                } else if (!is_smart) {
                    is_r2 = (i & 1);
                } else {
                    prev_is_r1 = bseq_pair_waits(prev_is_r1, ret->seqs, (int64_t)i + 1);
                    is_r2 = !prev_is_r1;
                }
                /* While a cohort is still being sliced, its read arena is held by the
                 * stream (st->cohort_arena), not ret. */
                mem_meth_project_read(s, is_r2, ret->read_arena ? ret->read_arena : st->cohort_arena);
            }
        }
        /* -v 4 only, like cohort_reserve: lets a test tell that the reader
         * packed reads (and kept others as ASCII), which output never shows. */
        if (bwa_verbose >= 4 && aux->pack_reads && !aux->legacy_reader) {
            int n_packed = 0;
            for (int i = 0; i < ret->n_seqs; ++i) n_packed += ret->seqs[i].seq_packed == BSEQ_SEQ_PACKED;
            bseq_diag_printf("[0000] reads_2bit: %d of %d reads packed\n", n_packed, ret->n_seqs);
        }
        {
            /* The fast reader's sz is this sum already (it adds each record's
             * l_seq as it stores it, and nothing above changes l_seq), so only
             * the legacy reader's batch is walked for it. */
            int64_t size = sz;
            if (aux->legacy_reader) {
                size = 0;
                for (int i = 0; i < ret->n_seqs; ++i) size += ret->seqs[i].l_seq;
            }

            /* Named for kt_pipeline, as before the read step became its own
             * function, so the line reads the same. */
            bseq_diag_printf("\t[0000][ M::%s] read %d sequences (%ld bp)...\n",
                             "kt_pipeline", ret->n_seqs, (long)size);
        }

        /* [dedup-reads] Run the read-memo pre-pass here, on the read step, for an
         * item step 1 will hand to mem_process_seqs whole: a complete,
         * single-slice, non-smart-pair cohort, under the same eligibility test
         * mem_process_seqs applies. On the step-1 thread the pre-pass (~25 ms
         * per 1M-read chunk) ran with the whole kt_for pool idle; here it
         * overlaps the previous chunk's alignment instead.
         *
         * Same result: the pre-pass's roles are a function of this item's read bases
         * and their order (a pair's role is "first pair with these exact bases"
         * or "duplicate of pair j"; under auto, whether it runs also reads a
         * process-wide skip counter that only disarms, which never changes
         * output), and nothing changes those bases between here
         * and mem_process_seqs -- the --meth projection above is the only edit,
         * and it runs first (the pre-pass keys --meth reads on meth_orig_seq,
         * which the projection fills).
         *
         * Thread safety: this item is owned by step 0 until it is handed to step
         * 1 through the pipeline's mutex, which orders the writes to ret->memo
         * before step 1 reads it. The pre-pass's module scratch is shared with
         * the step-1 fallback and is locked (read_memo.cpp). The eligibility
         * test reads opt->alt_lift, which main_mem sets on the stream's options
         * after the index load, so the first-slice prefetch (pr != NULL), which
         * can run during the load, does not apply it: it marks the item as a
         * candidate and preread_take applies the test, once the options are
         * final. */
        if (ret->cohort_complete && !mid_cohort && !(opt->flag & MEM_F_SMARTPE)) {
            if (pr != NULL) {
                pr->memo = 1;
            } else if (mem_read_memo_prepass_eligible(opt, ret->n_seqs)) {
                ret->memo.r = read_memo_prepass(opt, ret->seqs, ret->n_seqs, &ret->memo.st);
                ret->has_memo = 1;
                /* read_wall was sampled above; extend it over the pre-pass, which
                 * is now part of the read step's serial time. */
                if (sp_enabled()) ret->prof.read_wall = sp_wall() - sp_r0;
            }
        }

        return ret;
    } // Step 0
}

static preread_t g_preread;
/* Outside g_preread, which is cleared with memset. */
static pthread_mutex_t g_preread_mu = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t  g_preread_cv = PTHREAD_COND_INITIALIZER;

static void *preread_main(void *arg)
{
    preread_t *pr = (preread_t *) arg;
    /* The main thread and the index-load workers run beside this one. */
    err_fatal_reader_quick(1);
    /* Publish the open before starting the BGZF decode workers: their set-up
     * queries the input's metadata (fstat), which can stall on a network
     * mount, and main_mem waits for the open (preread_wait_open) before it
     * opens -o, whose error must not wait for that. The -v 4 workers line
     * waits for `workers` instead (preread_wait_workers). */
    pr->in->err = mem_stream_open(pr->in->s, pr->in->legacy_reader, &pr->in->fr_err);
    pthread_mutex_lock(&g_preread_mu);
    pr->opened = 1;
    pthread_cond_broadcast(&g_preread_cv);
    pthread_mutex_unlock(&g_preread_mu);
    mem_start_bgzf_workers(pr->in);
    pthread_mutex_lock(&g_preread_mu);
    pr->workers = 1;
    pthread_cond_broadcast(&g_preread_cv);
    pthread_mutex_unlock(&g_preread_mu);
    int read_now = (pr->in->err == MEM_IN_OK);
    if (read_now && pr->hold) {
        pthread_mutex_lock(&g_preread_mu);
        while (!pr->go && !pr->release) pthread_cond_wait(&g_preread_cv, &g_preread_mu);
        read_now = pr->go;
        pthread_mutex_unlock(&g_preread_mu);
    }
    if (read_now) {
        bseq_diag_install(&pr->diag);
        pr->ret = kt_read_step(pr->aux, pr);
        bseq_diag_install(NULL);
        pr->pending = 1;
    }
    pthread_mutex_lock(&g_preread_mu);
    pr->done = 1;
    pthread_cond_broadcast(&g_preread_cv);
    while (pr->adopt_fn == NULL && !pr->release) pthread_cond_wait(&g_preread_cv, &g_preread_mu);
    void *(*fn)(void *) = pr->adopt_fn;
    void *fn_arg = pr->adopt_arg;
    pthread_mutex_unlock(&g_preread_mu);
    return fn != NULL ? fn(fn_arg) : NULL;
}

/* Whether the first-slice read waits for the index load to finish.
 *
 * The load's parallel phases run one worker per chunk (index_load_threads, 8
 * by default) and each phase ends with its slowest worker. On an x86-64 host
 * a ninth busy thread during the first phase leaves one worker sharing a
 * core (an SMT sibling) long after the 15-20 ms read is over, so that phase
 * ends 25-100 ms later, more than the read saves. There the thread opens the
 * inputs during the load and reads once the load is over, while main_mem
 * sets the pipeline up (which takes about as long as the read). Elsewhere,
 * and on an x86-64 host whose load is capped below 8 workers (AMD Zen 3: 4),
 * the read runs during the load: the extra thread costs the load nothing
 * there, and holding a slow first read (BGZF) back would only delay it.
 * The rule keys on the host's cap (index_load_threads_host_cap), not on the
 * workers a run's -t or BWA3_LOAD_THREADS leaves the load: it was measured at
 * -t 16, where the two agree. On every host the read is also held when the
 * index is staged in shared memory (`bwa-mem3 shm`, which load_index then
 * attaches): the attach takes next to no time, so a read "during the load"
 * overlaps nothing and only competes with the pipeline's threads as they
 * start (AMD Zen 3, hg38 paired gzip, -t 64: +2.5% wall against the build
 * without the read-ahead when read during the load, -0.6% when held). That
 * was measured on Zen 3 only; it applies on every CPU because the attach is
 * near-instant everywhere, so there is no load for the read to overlap.
 * BWA_MEM3_PREREAD_HOLD=0|1 overrides the default; any other non-empty value
 * is reported on stderr and the default kept. The slice is the same either
 * way. preread_hold_resolve is the pure rule (declared in fastmap.h for its
 * unit test); preread_hold_default applies it to this build, host and index
 * and reports a bad value. */
int preread_hold_resolve(int is_x86_64, int load_cap, int shm_staged, const char *env, int *bad,
                         int *shm_reason)
{
    const int dflt = shm_staged || (is_x86_64 && load_cap >= 8);
    const int pin = bwa3_env_pin01_parse(env);
    if (bad != NULL) *bad = (pin == -2);
    /* The default decides, and the staged index alone makes it hold (the
     * x86-64 cap may agree). */
    if (shm_reason != NULL) *shm_reason = pin < 0 && shm_staged;
    return pin >= 0 ? pin : dflt;
}

static int preread_hold_default(const char *idx_prefix, int *hold_shm)
{
#if defined(__x86_64__) || defined(_M_X64)
    const int is_x86_64 = 1;
#else
    const int is_x86_64 = 0;
#endif
    /* The host's load cap is looked up only where it decides the default.
     * main_mem calls this on its own thread before the prefetch thread starts,
     * so the warning is printed once, before the index load. */
    const int load_cap = is_x86_64 ? index_load_threads_host_cap() : 0;
    /* load_index attaches a staged index only once the prefetch thread runs,
     * so ask the shm registry now whether the index's stage is complete
     * (bwa_shm_test_complete, the check `bwa-mem3 shm` makes for an index
     * already staged: a registry entry for its basename whose segment header
     * is complete; it maps only the header and the seed jump table's tag, and
     * for a 1 GB stage attaches and detaches its segment, touching no page). A
     * stage still in progress, interrupted or unusable does not count, as the
     * attach would not take it. A complete stage the attach still declines (a
     * seed-only `shm --meth` stage for a run that needs the packed reference,
     * say) loads from disk with the read held, as BWA_MEM3_PREREAD_HOLD=1
     * would. */
    const int shm_staged = bwa_shm_test_complete(idx_prefix) == 1;
    const char *e = getenv("BWA_MEM3_PREREAD_HOLD");
    int bad = 0;
    const int hold = preread_hold_resolve(is_x86_64, load_cap, shm_staged, e, &bad, hold_shm);
    /* A bad value keeps the default, which is then `hold`. */
    if (bad)
        fprintf(stderr, "WARNING: BWA_MEM3_PREREAD_HOLD='%s' is not 0 or 1; ignoring it and using %d\n",
                e, hold);
    return hold;
}

/* The index load is over: a held first-slice read starts now. */
static void preread_go(void)
{
    if (!g_preread.started) return;
    pthread_mutex_lock(&g_preread_mu);
    g_preread.go = 1;
    pthread_cond_broadcast(&g_preread_cv);
    pthread_mutex_unlock(&g_preread_mu);
}

/* Wait until the prefetch thread has opened the inputs (in->err is final). An
 * input that blocks on open (a FIFO with no writer yet) blocks here, where the
 * open used to run. */
static void preread_wait_open(void)
{
    pthread_mutex_lock(&g_preread_mu);
    while (!g_preread.opened) pthread_cond_wait(&g_preread_cv, &g_preread_mu);
    pthread_mutex_unlock(&g_preread_mu);
}

/* Wait until the prefetch thread has started the BGZF decode workers (or
 * found none to start), so in->bgzf_started is final. No-op without it. */
static void preread_wait_workers(void)
{
    if (!g_preread.started) return;
    pthread_mutex_lock(&g_preread_mu);
    while (!g_preread.workers) pthread_cond_wait(&g_preread_cv, &g_preread_mu);
    pthread_mutex_unlock(&g_preread_mu);
}

/* Join `tid`, or report the failure as `[who] pthread_join failed` and exit
 * with err_fatal_quick: a failed join can leave the thread running, and exit()
 * would run atexit handlers and static destructors against it. Shared by
 * process() for the pipeline's workers and by preread_join. */
static void join_or_die(pthread_t tid, const char *who)
{
    const int join_ret = pthread_join(tid, NULL);
    if (join_ret != 0) err_fatal_quick(who, "pthread_join failed: %s", strerror(join_ret));
}

/* Release and join the prefetch thread; no-op when it is not running (or the
 * pipeline adopted it, preread_adopt). */
static void preread_join(void)
{
    if (!g_preread.started) return;
    pthread_mutex_lock(&g_preread_mu);
    g_preread.release = 1;
    pthread_cond_broadcast(&g_preread_cv);
    pthread_mutex_unlock(&g_preread_mu);
    join_or_die(g_preread.tid, __func__);
    g_preread.started = 0;
}

/* Hand the prefetch thread to the pipeline as worker 0: once its read is over
 * it runs fn(arg), and the caller joins *tid like a worker it created. Returns
 * 0 (and changes nothing) when no prefetch thread is running. Worker 0 is the
 * pipeline's first reader (ktp_worker), so the first step-0 call, which takes
 * the slice (kt_pipeline), runs on the thread that read it. */
static int preread_adopt(void *(*fn)(void *), void *arg, pthread_t *tid)
{
    if (!g_preread.started) return 0;
    *tid = g_preread.tid;
    pthread_mutex_lock(&g_preread_mu);
    /* Clear `started` before the thread can wake: as worker 0 it reaches the
     * first step-0 call (kt_pipeline), which would otherwise see it set and
     * join itself (EDEADLK). The pipeline joins it now. */
    g_preread.started = 0;
    g_preread.adopt_fn = fn;
    g_preread.adopt_arg = arg;
    pthread_cond_broadcast(&g_preread_cv);
    pthread_mutex_unlock(&g_preread_mu);
    return 1;
}

/* The pipeline's first read step: print what the read held back (and exit
 * there on an input error, as the read itself would have), run the
 * read-memo pre-pass if it is due, and hand over the item. */
static ktp_data_t *preread_take(void)
{
    /* -v 4 only, like cohort_reserve: lets a test tell that the read-ahead
     * ran, which the output and the default stderr never show, and whether
     * the read waited for the index load (preread_hold_default), and whether
     * the default held it because the index is staged in shared memory. */
    if (bwa_verbose >= 4)
        fprintf(stderr, "[0000] first slice read %s the index load%s\n",
                g_preread.hold ? "after" : "during",
                g_preread.hold_shm ? " (held: index staged in shared memory)" : "");
    err_fatal_reader_source(g_preread.in->s->opt.source);   /* a held error names its row */
    bseq_diag_replay(&g_preread.diag);
    ktp_data_t *ret = g_preread.ret;
    /* The read step only marked the item as a candidate (kt_read_step); the
     * options are final now, so apply the eligibility test here. */
    if (g_preread.memo && mem_read_memo_prepass_eligible(&ret->stream->opt, ret->n_seqs)) {
        ret->memo.r = read_memo_prepass(&ret->stream->opt, ret->seqs, ret->n_seqs, &ret->memo.st);
        ret->has_memo = 1;
    }
    bseq_diag_free(&g_preread.diag);
    memset(&g_preread, 0, sizeof(g_preread));
    return ret;
}

/* Drop the prefetch on an early error return in main_mem: join the thread
 * and free the item it read, which will never reach the pipeline. A partial
 * slice leaves its arena with the cohort (its stream's cohort_arena); a
 * cohort-completing one carries it. Give both the open and read one shared
 * monotonic deadline: even a regular file's read or metadata can stall on a
 * network mount, so cleanup never probes the filesystem or waits indefinitely.
 * On timeout the helper still uses the readers, aux and opt, so exit with the
 * status the caller would return (1). The caller has printed its error, and nothing was
 * written to the output. _exit, not exit(): exit() would run atexit
 * handlers and static destructors against the live thread (see
 * err_fatal_quick in utils.h). Not err_fatal_quick itself: the message is
 * already printed, no SAM text has been written to keep whole, and the one
 * other thread, the read-ahead, holds its messages in its diag sink
 * (g_preread.diag) rather than print them. */
static void preread_discard(void)
{
    if (g_preread.started) {
        struct timespec deadline;
        const int clock_ok = clock_gettime(CLOCK_MONOTONIC, &deadline) == 0;
        if (clock_ok) ++deadline.tv_sec;
        pthread_mutex_lock(&g_preread_mu);
        if (g_preread.hold && !g_preread.go) {
            /* A held helper skips its read even if its open has not ended yet. */
            g_preread.release = 1;
            pthread_cond_broadcast(&g_preread_cv);
        }
        while (!g_preread.done && clock_ok) {
            struct timespec now;
            if (clock_gettime(CLOCK_MONOTONIC, &now) != 0 || now.tv_sec > deadline.tv_sec ||
                (now.tv_sec == deadline.tv_sec && now.tv_nsec >= deadline.tv_nsec)) break;
            /* Error-path only. Relative sleeps avoid platform-specific condvar
             * clocks (Darwin lacks pthread_condattr_setclock) and wall-clock
             * jumps. Broadcasts cannot reset the single absolute deadline. */
            const struct timespec pause = {0, 1000000};
            pthread_mutex_unlock(&g_preread_mu);
            const int wait_ret = nanosleep(&pause, NULL);
            const int wait_errno = errno;
            pthread_mutex_lock(&g_preread_mu);
            if (wait_ret != 0 && wait_errno != EINTR) break;
        }
        const int done = g_preread.done;
        pthread_mutex_unlock(&g_preread_mu);
        if (!done) {
            fflush(stdout);
            fflush(stderr);
            _exit(EXIT_FAILURE);
        }
        preread_join();
    }
    ktp_data_t *d = g_preread.pending ? g_preread.ret : NULL;
    /* -v 4 only: lets a test tell that the slice was dropped here, by the
     * teardown that frees it, and not left to an _exit. */
    if (d != NULL && bwa_verbose >= 4) fprintf(stderr, "[0000] first slice dropped after its read\n");
    if (d != NULL) {
        mem_stream_t *st = d->stream;
        for (int i = 0; i < d->n_seqs; ++i) release_read_record(&d->seqs[i]);
        read_arena_destroy(d->read_arena);
        read_arena_destroy(st->cohort_arena);
        st->cohort_arena = NULL;
        free(d->seqs);
        free(d);
    }
    bseq_diag_free(&g_preread.diag);
    memset(&g_preread, 0, sizeof(g_preread));
}

ktp_data_t *kt_pipeline(void *shared, int step, void *data, worker_t &w)
{
    ktp_aux_t *aux = (ktp_aux_t*) shared;
    ktp_data_t *ret = (ktp_data_t*) data;

    if (step == 0) {
        /* The first step-0 call takes the first-slice prefetch's item, so
         * nothing before the pipeline's first read waits for input. process()
         * adopts a running prefetch thread as worker 0 (preread_adopt, which
         * clears `started` before creating any other worker), and worker 0
         * takes step 0 first, so that call runs on the prefetch thread itself,
         * after preread_main set `done`: there is nothing to join or wait for.
         * Later step-0 calls come after it in pipeline order. */
        xassert(!g_preread.started, "kt_pipeline: the first-slice prefetch thread was not adopted");
        ktp_data_t *item = g_preread.pending ? preread_take() : kt_read_step(aux, NULL);
        /* No reads left in this input: go on to the next. */
        while (item == NULL && mem_next_stream(aux)) item = kt_read_step(aux, NULL);
        return item;
    }
    else if (step == 1)  /* Step 2: Main processing-engine */
    {
        static int task = 0;
        /* Everything that carries from batch to batch is the item's input's:
         * its options (the pairing flags, and est_insert_high, which pairing
         * updates for the next batch, except under -p, whose batches are
         * paired on a copy, tmp_opt below, that is then discarded), its read-id
         * counter and its cohort. */
        mem_stream_t *const st = ret->stream;
        mem_opt_t *const opt = &st->opt;
        ret->seq = aux->items_processed++;   /* step 1 runs items in pipeline order */
        /* --profile: the process step's wall and CPU start here, so they
         * include the unpack below (its two pool passes add to proc_cpu); the
         * balance stats are the last pool pass's, mem_process_seqs'. */
        double sp_p0 = 0.0;
        if (sp_enabled()) {
            sp_chunk_init(&g_ktfor);          /* reset balance + encode accumulator */
            g_ktfor.encode = 0.0;             /* accumulate (sp_chunk_init left it NaN) */
            sp_p0 = sp_wall();
        }
        /* Before anything reads this slice's bases (the smart-pair split, the
         * cohort accumulator and mem_process_seqs all copy or read seq): give
         * every packed read its ASCII bytes back. */
        seq_unpack_slice(aux, st, ret->seqs, ret->n_seqs, w.nthreads);
        /* Here, not in step 0: step 0 of the next item runs while this step still
         * reads the input's counters and then advances them, so a rebase from the
         * read step would race with both. */
        if (aux->item_hooks)
            aux->item_hooks->item_begin(aux->item_hooks->ctx, ret->seqs, ret->n_seqs,
                                        &st->n_processed, &st->n_templates);
        stream_ctx_t stream_ctx;
        /* regs must hold the whole COHORT, not just the reads this item carries.
         * A sliced cohort aligns each slice as it arrives and keeps the results
         * until mem_pair_and_emit_cohort consumes them, so growing this array
         * must PRESERVE what the earlier slices already wrote -- hence realloc,
         * not free() + calloc(). The old free()+calloc() sized from this slice's
         * ret->n_seqs alone and discarded every earlier slice of the cohort,
         * which emitted the cohort's leading reads as unmapped.
         *
         * Not zeroed: mem_kernel2_core kv_init()s every entry of the range it is
         * given before writing it (src/bwamem.cpp), so no reader ever observes
         * an entry the align phase has not initialized. That is also why the
         * pre-existing `w.nreads >= n_seqs` case has always been safe without
         * zeroing, and why dropping the whole-array calloc is output-neutral.
         *
         * Only regs is sized by the read count. chain_scratch/seed_scratch are
         * per-thread windows sized by nthreads * BATCH_SIZE * xbatch_ext, unaffected
         * by how many reads a chunk turns out to hold. */
        if (w.alt_src && st->cohort_n == 0)
            mem_meth_project_batch_begin(w.alt_src, (size_t) w.nreads);
        int32_t regs_want = st->cohort_n + ret->n_seqs;
        if (w.nreads < regs_want)
        {
            fprintf(stderr, "[0000] Reallocating initial memory allocations!!\n");
            /* Into a temporary, and err_fatal_quick rather than assert, for the
             * same reason as the seed-scratch check below: assert compiles out of an
             * EXTRA_CXXFLAGS=-DNDEBUG opt-out build, where a failed realloc would
             * null the live pointer, drop the previous allocation, and let the align phase
             * dereference NULL a few lines later. */
            mem_alnreg_v *regs_tmp = (mem_alnreg_v *) realloc(w.regs,
                                              (size_t) regs_want * sizeof(mem_alnreg_v));
            if (regs_tmp == NULL)
                err_fatal_quick(__func__, "failed to grow the cohort's regs array to %d reads",
                                regs_want);
            w.regs = regs_tmp;
            /* --alt-project primary: the OA:Z side array is parallel to regs and
             * grows with it, preserving the earlier slices' entries the same way.
             * NULL (never allocated) in every other mode. */
            if (opt->alt_project_primary) {
                mem_alnreg_t *oa_tmp = (mem_alnreg_t *) realloc(w.alt_oa,
                                              (size_t) regs_want * sizeof(mem_alnreg_t));
                if (oa_tmp == NULL)
                    err_fatal_quick(__func__, "failed to grow the cohort's OA:Z array to %d reads",
                                    regs_want);
                w.alt_oa = oa_tmp;
            }
            if (opt->alt_lift && meth_mapq_conversion_blind(opt)) {
                mem_alnreg_v *src_tmp = (mem_alnreg_v *) realloc(w.alt_src,
                                                (size_t) regs_want * sizeof(mem_alnreg_v));
                xassert(src_tmp != NULL, "out of memory: cohort ALT source slots");
                // Preserve earlier slices and initialize only the newly grown slots.
                memset(src_tmp + w.nreads, 0, (size_t) (regs_want - w.nreads) * sizeof(mem_alnreg_v));
                w.alt_src = src_tmp;
                mem_meth_project_account_slots(w.nreads, regs_want);
            }
            w.nreads = regs_want;
        }

        /* The per-thread chaining scratch must never be resized per chunk: it is
         * sized from nthreads * BATCH_SIZE * xbatch_ext (worker_alloc), indexed by tid, so
         * an nreads-shaped reallocation here would give back the memory this
         * sizing reclaimed, and a SMALLER one would hand two threads overlapping
         * windows.
         *
         * Enforced rather than merely commented because the mistake is invisible
         * downstream: the alignments are byte-identical either way, so every
         * parity and determinism test in the suite would still pass. Deliberately
         * not an assert -- this has to survive NDEBUG, which is exactly the build
         * a memory regression would be noticed in. Costs one comparison per
         * chunk. */
        if (w.seed_scratch_size != (int64_t) BATCH_SIZE * AVG_SEEDS_PER_READ) {
            err_fatal_quick(NULL,
                            "ERROR: per-thread seed scratch was resized per chunk "
                            "(%lld seeds, expected %lld); the chaining scratch must be "
                            "sized only in worker_alloc (src/fastmap.cpp).\n",
                            (long long) w.seed_scratch_size,
                            (long long) BATCH_SIZE * AVG_SEEDS_PER_READ);
        }

        fprintf(stderr, "[0000] Calling mem_process_seqs.., task: %d\n", task++);

        uint64_t tim = __rdtsc();
        if (opt->flag & MEM_F_SMARTPE)
        {
            bseq1_t *sep[2];
            int n_sep[2];
            mem_opt_t tmp_opt = *opt;

            bseq_classify(ret->n_seqs, ret->seqs, n_sep, sep);

            fprintf(stderr, "[M::%s] %d single-end sequences; %d paired-end sequences.....\n",
                    __func__, n_sep[0], n_sep[1]);

            /* Read ids: a template's index in the input, whatever shares its
             * batch (mem_index_id); or, for a --compat target, the upstream's,
             * which number the batch's single reads and then its pairs. */
            const bool by_template = mem_ids_by_template(opt);
            const int64_t se_base = by_template ? st->n_templates : st->n_processed;
            const int64_t pe_base = by_template ? st->n_templates : st->n_processed + n_sep[0];
            st->n_templates += n_sep[0] + n_sep[1] / 2;

            if (n_sep[0]) {
                tmp_opt.flag &= ~MEM_F_PE;
                /* single-end sequences, in the mixture */
                mem_process_seqs(&tmp_opt,
                                 se_base,
                                 n_sep[0],
                                 sep[0],
                                 0,
                                 w);

                for (int i = 0; i < n_sep[0]; ++i) {
                    bseq1_t *dst = &ret->seqs[sep[0][i].id];
                    bseq1_t *src = &sep[0][i];
                    dst->sam      = src->sam;      src->sam      = NULL;
                    dst->l_sam    = src->l_sam;    src->l_sam    = 0;
                    dst->bams     = src->bams;     src->bams     = NULL;
                    dst->n_bams   = src->n_bams;   src->n_bams   = 0;
                    dst->cap_bams = src->cap_bams; src->cap_bams = 0;
                }
            }
            if (n_sep[1]) {
                tmp_opt.flag |= MEM_F_PE;
                /* paired-end sequences, in the mixture */
                mem_process_seqs(&tmp_opt,
                                 pe_base,
                                 n_sep[1],
                                 sep[1],
                                 aux->pes0,
                                 w);

                for (int i = 0; i < n_sep[1]; ++i) {
                    bseq1_t *dst = &ret->seqs[sep[1][i].id];
                    bseq1_t *src = &sep[1][i];
                    dst->sam      = src->sam;      src->sam      = NULL;
                    dst->l_sam    = src->l_sam;    src->l_sam    = 0;
                    dst->bams     = src->bams;     src->bams     = NULL;
                    dst->n_bams   = src->n_bams;   src->n_bams   = 0;
                    dst->cap_bams = src->cap_bams; src->cap_bams = 0;
                }
            }
            free(sep[0]); free(sep[1]);
        }
        else if (ret->cohort_complete && st->cohort_n == 0) {
            /* The common case: this slice IS the whole cohort. Byte-for-byte the
             * pre-slicing code path -- no accumulation, no copy. */
            /* Hand mem_process_seqs step 0's pre-pass (NULL: it runs its own). */
            stream_arm(w, &stream_ctx, aux, ret, ret->seqs);
            mem_process_seqs(opt,
                             st->n_processed,
                             ret->n_seqs,
                             ret->seqs,
                             aux->pes0,
                             w,
                             ret->has_memo ? &ret->memo : NULL);
            stream_disarm(w);
        }
        else {
            /* Multi-slice cohort. Append this slice to the cohort array, align
             * just this slice, and only pair + emit once the cohort is whole.
             *
             * Only the bseq1_t structs are copied; the per-read name/seq/qual
             * allocations are shared by pointer and the slice's own array is
             * freed. The pipeline is one-item-in / one-item-out, so the cohort
             * must be handed to the write step as a single contiguous array. */
            if (st->cohort_n == 0) st->cohort_first_id = st->n_processed;

            if (st->cohort_n + ret->n_seqs > st->cohort_cap) {
                int want = st->cohort_n + ret->n_seqs;
                int cap  = st->cohort_cap ? st->cohort_cap : 1024;
                /* A cohort with more slices still coming: project its final read
                 * count from this slice's mean read length and reserve it in one
                 * go.
                 *
                 * Doubling from 1024 instead takes ~13 reallocs to reach a
                 * default t=64 cohort (task_size = chunk_size * nthreads = 640
                 * Mbase, ~4.27M reads) and lands on the next power of two --
                 * 8388608 slots for 4266668 reads, i.e. ~330 MB of bseq1_t held
                 * and never used. The cohort's size is not a surprise: the ramp
                 * appends slices until it reaches aux->task_size bases, so one
                 * projection is enough.
                 *
                 * Deliberately NOT projected on the cohort's first slice, even
                 * though that is where the reallocs would be saved. On the first
                 * slice "more is coming" is not yet known: a paired-end file
                 * that ends exactly at the slice boundary returns sz ==
                 * slice_target with seqs != NULL, which fails every
                 * cohort_complete test, so the slice looks mid-cohort and EOF
                 * only surfaces on the next read as the empty flush item (see
                 * the memcpy guard below). A single-end slice is a batch of its
                 * own (cohort_complete), so it never accumulates here. Projecting
                 * there would reserve a whole task_size -- ~330 MB for what turns
                 * out to be one ~16 Mbase slice, strictly worse than the doubling
                 * this replaces. Waiting for cohort_n > 0 makes a second slice the
                 * proof that the input did not end, and costs only the first
                 * slice's doublings, which are small and cheap.
                 *
                 * Idempotent across later slices: the projected total is the same
                 * each time and cap only ever moves up, so slices 3+ recompute it
                 * and find nothing to do.
                 *
                 * The doubling below is kept as the fallback: if reads later in
                 * the cohort are shorter than this slice's mean, the projection
                 * undershoots and growth proceeds exactly as before. Capacity
                 * only ever affects allocation, never which reads land in the
                 * cohort, so output is unchanged either way. */
                if (st->cohort_n > 0 && !ret->cohort_complete && ret->n_seqs > 0) {
                    int64_t slice_bases = 0;
                    for (int i = 0; i < ret->n_seqs; ++i)
                        slice_bases += ret->seqs[i].l_seq;
                    if (slice_bases > 0 && aux->task_size > slice_bases) {
                        /* +2 for the rounding slack: both readers stop at the
                         * first whole-record, even-n boundary at or PAST each
                         * request, so the cohort can end a record or two past
                         * task_size. */
                        double projected = (double) ret->n_seqs *
                                           ((double) aux->task_size / (double) slice_bases) + 2.0;
                        if (projected > (double) cap && projected < (double) INT_MAX)
                            cap = (int) projected;
                    }
                }
                while (cap < want) cap <<= 1;
                /* Temporary + err_fatal_quick, not assert -- see the regs growth
                 * in step 1. A release-build realloc failure here would null the
                 * accumulated cohort, leak every slice already copied into it,
                 * and be dereferenced by the memcpy immediately below. */
                bseq1_t *cohort_tmp = (bseq1_t *) realloc(st->cohort_seqs,
                                                       (size_t) cap * sizeof(bseq1_t));
                if (cohort_tmp == NULL)
                    err_fatal_quick(__func__, "failed to grow the cohort buffer to %d reads", cap);
                st->cohort_seqs = cohort_tmp;
                st->cohort_cap = cap;
                /* -v 4 only: capacity has no effect on output, so this exists
                 * purely so a test can tell a projected reservation from a
                 * doubled one. Default verbosity is 3, so ordinary runs and every
                 * stderr-parsing test see exactly what they saw before. */
                if (bwa_verbose >= 4)
                    fprintf(stderr, "[0000] cohort_reserve: cap: %d, held: %d\n",
                            cap, st->cohort_n + ret->n_seqs);
            }
            /* Guarded because the EOF-on-slice-boundary item reaches here with
             * seqs == NULL and n_seqs == 0 -- it exists only to flush the cohort
             * (see step 0). memcpy(dst, NULL, 0) is UB in C/C++ even at zero
             * length, and UBSan's nonnull-attribute check reports it. */
            if (ret->n_seqs > 0)
                memcpy(st->cohort_seqs + st->cohort_n, ret->seqs,
                       (size_t) ret->n_seqs * sizeof(bseq1_t));
            int slice_off = st->cohort_n;
            st->cohort_n += ret->n_seqs;
            free(ret->seqs);            /* structs copied out; strings still owned */
            ret->seqs = NULL; ret->n_seqs = 0;

            /* Re-base ids to the cohort: .id is a read's index in its batch. No
             * output depends on it here (it does under -p, which is never
             * sliced: the copy-back above and mem_index_id), but the
             * --alt-project and band-certificate traces print it. */
            for (int i = 0; i < st->cohort_n - slice_off; ++i)
                st->cohort_seqs[slice_off + i].id = slice_off + i;

            /* regs is sized once per item, at the top of this step, to the whole
             * cohort (cohort_n + this slice's reads) and grown with realloc so
             * the earlier slices' alignments survive -- they are computed as each
             * slice arrives but consumed only by mem_pair_and_emit_cohort once
             * the cohort is whole. Nothing to do here but rely on that.
             *
             * Sizing there rather than here is what makes the invariant hold for
             * BOTH paths: the single-slice fast path above needs the same array
             * and never reaches this branch. */
            assert(w.nreads >= st->cohort_n);

            mem_align_cohort_slice(opt,
                                   st->cohort_first_id + slice_off,
                                   st->cohort_n - slice_off,
                                   st->cohort_seqs + slice_off,
                                   w.regs + slice_off,
                                   aux->pes0,
                                   w);

            if (!ret->cohort_complete) {
                /* Partial cohort: hand the pipeline a non-NULL empty item. NULL
                 * would retire this worker (see ktp_worker's step advance). */
                tprof[TPROF_MEM_PROCESS2][0] += __rdtsc() - tim;
                if (sp_enabled()) sp_harvest_proc(&ret->prof, sp_p0);
                return ret;
            }

            stream_arm(w, &stream_ctx, aux, ret, st->cohort_seqs);
            mem_pair_and_emit_cohort(opt,
                                     st->cohort_first_id,
                                     st->cohort_n,
                                     st->cohort_seqs,
                                     aux->pes0,
                                     w);
            stream_disarm(w);

            /* Hand the cohort to the write step, which frees the array. */
            ret->seqs   = st->cohort_seqs;
            ret->n_seqs = st->cohort_n;
            st->cohort_seqs = NULL; st->cohort_n = 0; st->cohort_cap = 0;
        }
        /* --meth SAM text: format the records here, on the pool, rather than
         * one at a time in the write step (meth_preformat_item). */
        if (aux->meth_preformat) {
            meth_preformat_item(opt, ret->seqs, ret->n_seqs, w.nthreads);
            ret->meth_text = 1;
        }
        /* The cohort is complete and every record is built: its unpacked
         * bases are dead (the write step reads only sam/bams). */
        seq_unpack_release(st);
        tprof[TPROF_MEM_PROCESS2][0] += __rdtsc() - tim;

        /* Release step 0's pre-pass now that mem_process_seqs has finished with
         * it (it is read through w.memo until the last kt_for pass returns). The
         * partial-slice early return above never carries one: step 0 only runs
         * it for complete cohorts. */
        if (ret->has_memo) {
            read_memo_state_free(&ret->memo.st);
            ret->has_memo = 0;
        }

        if (sp_enabled()) sp_harvest_proc(&ret->prof, sp_p0);

        st->n_processed += ret->n_seqs;
        return ret;
    }
    /* Step 3: Write output */
    else if (step == 2)
    {
#ifdef BWAMEM3_TESTING
        /* Test-only (TESTING_BUILD=1): BWAMEM3_TESTING_WRITE_DELAY_MS holds every
         * write step back before it writes, so the next batch's worker_sam pass
         * usually ends before this batch's records are out; a batch that wrote
         * early without its turn would then reorder the output
         * (test/regression/stream_output_order.sh). Parsed by main_mem
         * (testing_parse_write_delay_ms) before the pipeline starts. */
        if (testing_write_delay_ms > 0) testing_sleep_ms(testing_write_delay_ms);
#endif
        uint64_t tim = __rdtsc();
        double sp_w0 = sp_enabled() ? sp_wall() : 0.0;
        long sp_wbytes = 0;

        /* L17: hoist the chunk-constant writer/mode selectors out of the
         * per-record loop. opt->meth_mode and opt->flag never change within a
         * chunk, and neither writer pointer is reassigned during output; the
         * loop body only calls bam_writer_write/free, which touch records, not
         * these. Without this the compiler must reload aux->base_opt->meth_mode (a
         * two-level deref) and the g_meth_bam_writer global after every external
         * write call. Byte-identical (same control flow, same values). The
         * pairing flag is the item's input's. */
        const int   out_meth_mode = aux->base_opt->meth_mode;
        const int   out_flag_pe   = (ret->stream->opt.flag & MEM_F_PE);
        meth_bam_writer_t *const out_meth_bw = g_meth_bam_writer;
        struct bam_writer_s *const out_bam_bw = aux->bam_writer;

        /* Reads before n_streamed were written and released by the process
         * step (stream_emit_prefix); 0 when it did not stream. SAM text (no
         * BAM writer of either kind) goes out as one range; the BAM paths
         * write record by record, pairing --meth mates by QNAME. */
        const bool out_sam_text = !(out_meth_mode && out_meth_bw != NULL) && out_bam_bw == NULL;
        if (out_sam_text)
            sp_wbytes += write_sam_text_range(aux->fp, ret->seqs, ret->n_streamed, ret->n_seqs);
        /* The BAM loop; for SAM text its range is empty (it starts at n_seqs). Kept
         * as one loop rather than an else branch, which changed this function's code. */
        for (int i = out_sam_text ? ret->n_seqs : ret->n_streamed; i < ret->n_seqs; )
        {
            int group_size = 1;
            if (out_meth_mode && out_flag_pe
                && i + 1 < ret->n_seqs
                && strcmp(ret->seqs[i].name, ret->seqs[i+1].name) == 0) {
                group_size = 2;
            }

            if (ret->meth_text) {
                /* Step 1 already formatted the group (meth_preformat_item). */
                for (int k = 0; k < group_size; ++k) {
                    const bseq1_t *r = &ret->seqs[i+k];
                    const char *t = r->sam;
#ifndef DISABLE_OUTPUT
                    errno = 0;
                    if (t != NULL && meth_bam_writer_write_text(out_meth_bw, t, sam_text_len(r)) < 0)
                        err_fatal_quick(__func__, "failed to write the --meth output: %s",
                                        bwa_output_errno() ? strerror(bwa_output_errno()) : "write error");
#else
                    (void) t; (void) r;
#endif
                }
            } else if (out_meth_mode && out_meth_bw != NULL) {
                /* Gather all bam1_t* in the QNAME group, propagate QC fail, emit. */
                int total = 0;
                for (int k = 0; k < group_size; ++k) total += ret->seqs[i+k].n_bams;
                if (total > 0) {
                    struct bam1_t **group = (struct bam1_t **)malloc(total * sizeof(struct bam1_t *));
                    if (group == NULL)
                        err_fatal_quick(__func__, "out of memory gathering meth BAM group of %d", total);
                    int idx = 0;
                    for (int k = 0; k < group_size; ++k) {
                        for (int j = 0; j < ret->seqs[i+k].n_bams; ++j) {
                            group[idx++] = (struct bam1_t *)ret->seqs[i+k].bams[j];
                        }
                    }
                    meth_bam_group_propagate_qcfail(group, total);
                    for (int j = 0; j < total; ++j) {
#ifndef DISABLE_OUTPUT
                        errno = 0;
                        if (meth_bam_writer_write(out_meth_bw, group[j]) < 0)
                            err_fatal_quick(__func__, "failed to write the --meth output: %s",
                                            bwa_output_errno() ? strerror(bwa_output_errno()) : "write error");
#endif
                        bam_writer_free(group[j]);
                    }
                    free(group);
                }
            } else {
                for (int k = 0; k < group_size; ++k)
                    write_bam_records(out_bam_bw, &ret->seqs[i+k]);
            }

            for (int k = 0; k < group_size; ++k)
                release_read_record(&ret->seqs[i+k]);
            i += group_size;
        }
        /* BWA_MEM3_STREAM_STATS=1 only, so a test can tell that streaming
         * engaged: one line per item that was armed to stream (every item for
         * SAM text, the last one at --bam=0); measurement only, stderr only. */
        if (aux->stream_stats && stream_item(aux, ret) && ret->n_seqs > 0)
            fprintf(stderr, "[0000] stream_output: %d of %d reads written early\n",
                    ret->n_streamed, ret->n_seqs);
        /* Before the store below: once it is made, the next item's process step
         * may start writing its records (stream_emit_prefix), so this is the last
         * point at which every record handed to the output belongs to this item
         * or an earlier one.
         * ret->n_seqs is still the count written (ret->seqs is freed below). */
        if (aux->item_hooks)
            aux->item_hooks->item_written(aux->item_hooks->ctx, ret->n_seqs);
        /* Every record of this item is out: let the next item write early. */
        __atomic_store_n(&aux->items_written, ret->seq + 1, __ATOMIC_RELEASE);
        if (sp_enabled()) {
            ret->prof.write_wall = sp_wall() - sp_w0;
            ret->prof.write_bytes = sp_wbytes;
            /* bam_mode, NOT mem_opt_records_are_bam(): this asks whether the
             * write path DEFLATES, and only --bam does. A --meth run without
             * --bam builds bam1_t but htslib serializes them as plain text, so
             * there is no compression stage to fuse — it belongs in `else`. */
            if (aux->base_opt->bam_mode) {       /* htslib fuses compress+diskwrite */
                ret->prof.write_compress = ret->prof.write_wall;   /* diskwrite stays NaN */
            } else {
                ret->prof.write_diskwrite = ret->prof.write_wall;
                ret->prof.write_compress = 0.0;
            }
            static long g_sp_chunk = 0;
            ret->prof.chunk = __sync_fetch_and_add(&g_sp_chunk, 1);
            sp_add_chunk(&ret->prof);
        }
        /* PIPE-F6: every name/seq/qual freed above by the former per-field loop
         * now lives in this one arena; release it once for the whole chunk.
         * All uses are done: output was written above and the seq/qual bytes
         * are never read after the SAM/BAM string was built. NULL-safe. */
        read_arena_destroy(ret->read_arena);
        free(ret->seqs);
        free(ret);
        tprof[TPROF_SAM_IO][0] += __rdtsc() - tim;

        /* Once per batch, on the write step (one batch at a time, in order):
         * warn if THP-eligible memory is on 4 KB pages (or THP is off). Samples
         * batches 1, 2, 4, 8, ... (plus one retry after an incomplete sample);
         * stderr-only, never touches output. See bwa_thp.h. */
        bwa_thp_check_batch(&aux->thp);
        mem_batch_purge();

        return 0;
    } // step 2

    return 0;
}

/* How many items the read step may run ahead of the process step: 1, the item
 * that is read while the one before it is aligned, or 2, a second item read
 * behind that one, which keeps one more batch of reads in memory.
 *
 * The default is 1 for paired-end input and 2 for single-end. A paired-end
 * batch takes several times longer to align than to read, so the second
 * batch of read-ahead never shortens a run and only holds memory. A
 * single-end batch aligns in about the time it takes to read one from
 * compressed input, and there the second batch absorbs the reader's
 * variation: without it single-end wall time rose 1.3% on Graviton 4.
 *
 * BWA_MEM3_READ_AHEAD=1|2 overrides the default for either (digits only,
 * bwa3_env_int_strict, so "01" is 1); any other non-empty value is reported
 * on stderr and the default kept. Output is the same either way:
 * the same reads go through the same steps in the same order; only when a
 * read starts changes. */
static int ktp_read_ahead(int paired)
{
    const int dflt = paired ? 1 : 2;
    const char *e = getenv("BWA_MEM3_READ_AHEAD");
    bool bad = false;
    const int v = (int)bwa3_env_int_strict(e, 1, 2, dflt, &bad);
    if (bad) fprintf(stderr, "WARNING: BWA_MEM3_READ_AHEAD='%s' is not 1 or 2; ignoring it and using %d\n", e, dflt);
    return v;
}

static void *ktp_worker(void *data)
{
    ktp_worker_t *w = (ktp_worker_t*) data;
    ktp_t *p = w->pl;
    /* A read error here is raised beside the other steps and their workers. */
    err_fatal_reader_quick(1);

    while (w->step < p->n_steps) {
        // test whether we can kick off the job with this worker
        double sp_i0 = sp_enabled() ? sp_wall() : 0.0;   // idle = time waiting for our turn
        int pthread_ret = pthread_mutex_lock(&p->mutex);
        assert(pthread_ret == 0);
        for (;;) {
            int i;
            // test whether another worker is doing the same step
            for (i = 0; i < p->n_workers; ++i) {
                if (w == &p->workers[i]) continue; // ignore itself
                if (p->workers[i].step <= w->step && p->workers[i].index < w->index)
                    break;
            }
            /* Read-ahead bound (ktp_read_ahead): with three workers, one item
             * can be in the process step, a second read and waiting for it,
             * and a third being read behind that, so three batches of reads
             * are resident. At read_ahead 1 (the paired-end default) the next
             * read does not start
             * while an item that has been read is still waiting for the
             * process step. That item starts as soon as the step is free,
             * and the read then overlaps its compute as before; only the
             * second batch of read-ahead goes. The waiting item has the
             * smaller index, so it never waits on this worker. */
            if (i == p->n_workers && w->step == 0 && p->read_ahead < 2) {
                for (i = 0; i < p->n_workers; ++i) {
                    if (w == &p->workers[i]) continue;
                    if (p->workers[i].step == 1 && !p->workers[i].running)
                        break;
                }
            }
            if (i == p->n_workers) break; // no workers with smaller indices are doing w->step or the previous steps
            pthread_ret = pthread_cond_wait(&p->cv, &p->mutex);
            assert(pthread_ret == 0);
        }
        w->running = 1;
        /* A worker holding back its read waits for exactly this. */
        if (w->step == 1 && p->read_ahead < 2) {
            pthread_ret = pthread_cond_broadcast(&p->cv);
            assert(pthread_ret == 0);
        }
        pthread_ret = pthread_mutex_unlock(&p->mutex);
        assert(pthread_ret == 0);
        if (sp_enabled()) sp_add_idle(w->step, sp_wall() - sp_i0);   /* idle attributed to next step */

        // working on w->step
        w->data = kt_pipeline(p->shared, w->step, w->step? w->data : 0, *(w->w)); // for the first step, input is NULL

        // update step and let other workers know
        pthread_ret = pthread_mutex_lock(&p->mutex);
        assert(pthread_ret == 0);
        w->running = 0;
        w->step = w->step == p->n_steps - 1 || w->data? (w->step + 1) % p->n_steps : p->n_steps;

        if (w->step == 0) w->index = p->index++;
        pthread_ret = pthread_cond_broadcast(&p->cv);
        assert(pthread_ret == 0);
        pthread_ret = pthread_mutex_unlock(&p->mutex);
        assert(pthread_ret == 0);
    }
    pthread_exit(0);
}

/* Whether any of the run's inputs has the given layout. The run-wide choices
 * that depend on how input pairs (output streaming, the read-ahead bound, the
 * SAM-item override check) are taken over every input; with one input they
 * are that input's. */
static int mem_streams_any_layout(const ktp_aux_t *aux, mem_layout_t layout)
{
    for (int i = 0; i < aux->n_streams; ++i)
        if (aux->streams[i].layout == layout) return 1;
    return 0;
}

static int mem_streams_any_paired(const ktp_aux_t *aux)
{
    return mem_streams_any_layout(aux, MEM_LAYOUT_PE2) || mem_streams_any_layout(aux, MEM_LAYOUT_INTERLEAVED);
}

static int process(void *shared, int pipe_threads)
{
    ktp_aux_t   *aux = (ktp_aux_t*) shared;
    worker_t     w;
    /* The run's options: thread count, output and --meth settings, which are
     * the same on every input's copy. */
    const mem_opt_t *opt = aux->base_opt;
    /* Once per run: the per-item call sites test only aux->item_hooks. */
    xassert(aux->item_hooks == NULL
            || (aux->item_hooks->item_begin != NULL && aux->item_hooks->item_written != NULL),
            "item_hooks set without both callbacks");
    int32_t nthreads = opt->n_threads; // global variable for profiling!
    w.nthreads = opt->n_threads;

    /* Report platform info on ARM (e.g., macOS/Apple Silicon) */
#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
    HTStatus();
#endif

    /* PIPE-F24: do NOT pre-size the read-count-sized scratch from a
     * bytes/NREADS_ESTIMATE_AVG_BASES heuristic. That estimate (chunk_bytes/100
     * + 10) is right only for ~100 bp reads: it OVER-allocates for longer reads
     * (pure waste — the pool is never shrunk) and UNDER-allocates for shorter
     * ones, forcing a free() + large calloc() on the first chunk. Start at 0 and
     * let the grow-on-demand path in kt_pipeline (step 1) size it EXACTLY from
     * the actual parsed read count (ret->n_seqs) and reuse it across chunks.
     * Correctness is unchanged: that path runs BEFORE any read indexes the
     * buffer and guarantees w.nreads >= n_seqs, with identical calloc zero-init.
     *
     * `regs` is the only such buffer now — chain_scratch/seed_scratch are sized
     * from nthreads * BATCH_SIZE in worker_alloc and never depend on nreads, so
     * a 0 here costs them nothing. That is also what retires the worst case this
     * comment was written about: the multi-GB overshoot was seed_scratch's. */
    int32_t nreads = 0;

    /* All memory allocation */
    memoryAlloc(aux, w, nreads, nthreads);
    fprintf(stderr, "* Threads used (compute): %d\n", nthreads);

    /* pipeline using pthreads */
    ktp_t aux_;
    int p_nt = pipe_threads; // 2;
    int n_steps = 3;

    /* Output streaming (stream_emit_prefix). SAM text streams every item;
     * --bam=0 streams only the last item (stream_bam_last); compressed --bam,
     * --meth and -p (whose two passes move the records afterwards; off for the
     * run when any input is interleaved) keep
     * writing in step 2 alone. Needs a second pipeline thread, so -t 1 and
     * single-threaded I/O keep their thread use. BWA_MEM3_STREAM_OUTPUT=0
     * turns it off (A/B runs); the output is the same either way. Only 0 and
     * 1 are accepted: anything else would read as "on" and silently not do
     * what was asked, so it is reported and the default (on) kept. */
    {
        const char *so_env = getenv("BWA_MEM3_STREAM_OUTPUT");
        int so_off = 0;
        if (so_env && *so_env) {
            if (strcmp(so_env, "0") == 0) so_off = 1;
            else if (strcmp(so_env, "1") != 0)
                fprintf(stderr, "WARNING: BWA_MEM3_STREAM_OUTPUT='%s' is not 0 or 1; "
                                "ignoring it and streaming output\n", so_env);
        }
#ifdef DISABLE_OUTPUT
        aux->stream_output = 0;
#else
        aux->stream_output = !so_off && p_nt > 1 && aux->bam_writer == NULL
                             && !opt->meth_mode && !mem_streams_any_layout(aux, MEM_LAYOUT_INTERLEAVED);
#endif
        /* --bam: the last item only (stream_bam_last); earlier items' writes
         * already overlap the next item's compute. Level 0 only (the level,
         * not --bam-threads, gates it):
         * at --bam>=1 the deflate pool is still busy with the previous batch for
         * the whole last pass (m8g.16xlarge -t64 --bam=6: no wall change, 2x
         * involuntary context switches). */
        aux->stream_bam_last = !so_off && p_nt > 1 && aux->bam_writer != NULL
                               && opt->bam_level == 0
                               && !opt->meth_mode && !mem_streams_any_layout(aux, MEM_LAYOUT_INTERLEAVED);
        (void) so_off;
        const char *ss_env = getenv("BWA_MEM3_STREAM_STATS");
        aux->stream_stats = ss_env && *ss_env && strcmp(ss_env, "0") != 0;
        aux->items_processed = 0;
        aux->items_written = 0;
        /* --meth SAM text: format records on the step-1 pool (meth_preformat_item).
         * On by default on aarch64, where the write step's formatting held the
         * pipeline back (Graviton 4 --meth wall -2%); off by default on x86,
         * where it moved no wall time and cost CPU (Zen 4 +1.1..+1.4%,
         * Sapphire Rapids +0.5%).
         * BWA_MEM3_METH_PREFORMAT=1|0 turns it on or off on any host (A/B
         * runs); the output is the same either way. */
#if defined(__aarch64__)
        const int mp_dflt = 1;
#else
        const int mp_dflt = 0;
#endif
        const char *mp_env = getenv("BWA_MEM3_METH_PREFORMAT");
        int mp_on = mp_dflt;
        if (mp_env && *mp_env) {
            if (strcmp(mp_env, "0") == 0) mp_on = 0;
            else if (strcmp(mp_env, "1") == 0) mp_on = 1;
            else
                fprintf(stderr, "WARNING: BWA_MEM3_METH_PREFORMAT='%s' is not 0 or 1; "
                                "ignoring it and keeping the default (%d)\n", mp_env, mp_dflt);
        }
        aux->meth_preformat = mp_on && opt->meth_mode && g_meth_bam_writer != NULL
                              && meth_bam_writer_preformat_ok(g_meth_bam_writer);
        /* Which path the run took, not only what was asked: =1 also needs SAM text that
         * meth_bam_writer_preformat_ok accepts, and meth_sam_output.sh checks this line so
         * its 0-vs-1 comparison cannot pass with both legs on the write-step path. */
        if (opt->meth_mode && bwa_verbose >= 3)
            fprintf(stderr, "[M::%s] --meth record formatting: %s\n", __func__,
                    aux->meth_preformat ? "worker pool" : "write step");
    }

    w.ref_string = aux->ref_string;
    // Mirror into mem_cache so helpers that take only `mmc` (e.g.
    // mem_matesw_batch_pre/post) can call bns_fetch_seq_v2 without
    // threading ref_string through every signature on the way down.
    w.mmc.ref_string = aux->ref_string;
    w.fmi = aux->fmi;
    /* D3 (--meth, PR-3): hand the ORIGINAL bns/pac/.0123 to the worker so the
     * (remapped, original-coord) seeds chain/extend/pair/output against the
     * original reference. NULL outside --meth → mem_aln_* fall back to the seed
     * index and the non-meth path is unchanged. The batched mate-rescue helpers
     * read the ref via w.mmc.ref_string, so point THAT at the original .0123 too
     * in --meth (else mate rescue would fetch SEED bases at original coords). */
    w.meth_orig_bns        = aux->meth_orig_bns;
    w.meth_orig_pac        = aux->meth_orig_pac;
    w.meth_orig_ref_string = aux->meth_orig_ref_string;
    if (opt->meth_mode && aux->meth_orig_ref_string != NULL)
        w.mmc.ref_string = aux->meth_orig_ref_string;
    w.nreads  = nreads;
    // w.memSize = nreads;

    aux_.n_workers = p_nt;
    /* Paired when any input is (the bound is per run). */
    aux_.read_ahead = ktp_read_ahead(mem_streams_any_paired(aux));
    /* -v 4 only, like cohort_reserve: lets a test tell which read-ahead bound
     * is in effect, which the output and the default stderr never show. */
    if (bwa_verbose >= 4)
        fprintf(stderr, "[0000] read_ahead: %d\n", aux_.read_ahead);
    aux_.n_steps = n_steps;
    aux_.shared = aux;
    aux_.index = 0;
    int pthread_ret = pthread_mutex_init(&aux_.mutex, 0);
    if (pthread_ret != 0) err_fatal_quick(__func__, "pthread_mutex_init failed: %s", strerror(pthread_ret));
    pthread_ret = pthread_cond_init(&aux_.cv, 0);
    if (pthread_ret != 0) err_fatal_quick(__func__, "pthread_cond_init failed: %s", strerror(pthread_ret));

    fprintf(stderr, "* No. of pipeline threads: %d\n\n", p_nt);
    aux_.workers = (ktp_worker_t*) malloc(p_nt * sizeof(ktp_worker_t));
    xassert(aux_.workers != NULL, "out of memory: aux_.workers");

    for (int i = 0; i < p_nt; ++i) {
        ktp_worker_t *wr = &aux_.workers[i];
        wr->step = 0; wr->pl = &aux_; wr->data = 0; wr->running = 0;
        wr->index = aux_.index++;
        wr->i = i;
        wr->w = &w;
    }

    pthread_t *ptid = (pthread_t *) calloc(p_nt, sizeof(pthread_t));
    xassert(ptid != NULL, "out of memory: ptid");

    /* A create or join failure can leave workers running, so bail out with
     * err_fatal_quick, not err_fatal: exit() would run atexit handlers and
     * static destructors against live threads. */
    for (int i = 0; i < p_nt; ++i) {
        /* Worker 0 runs on the first-slice prefetch thread when there is one
         * (preread_adopt), so the slice's memory stays with a live thread. */
        if (i == 0 && preread_adopt(ktp_worker, (void*) &aux_.workers[0], &ptid[0])) continue;
        pthread_ret = pthread_create(&ptid[i], 0, ktp_worker, (void*) &aux_.workers[i]);
        if (pthread_ret != 0)
            err_fatal_quick(__func__, "pthread_create failed: %s", strerror(pthread_ret));
    }

    for (int i = 0; i < p_nt; ++i) join_or_die(ptid[i], __func__);

    /* Every worker has been joined and the handles are valid, so a destroy
     * failure (EBUSY, EINVAL) can only be a program bug: assert, not an error. */
    pthread_ret = pthread_mutex_destroy(&aux_.mutex);
    assert(pthread_ret == 0);
    pthread_ret = pthread_cond_destroy(&aux_.cv);
    assert(pthread_ret == 0);

    free(ptid);
    free(aux_.workers);
    /***** pipeline ends ******/

    /* Retire the kt_for() worker pool (created lazily on the first chunk).
     * No kt_for() calls remain past this point. */
    kt_pool_destroy();

    fprintf(stderr, "[0000] Computation ends..\n");

    /* Dealloc per-worker scratch buffers allocated in the header section */
    worker_free(w, nthreads);

    return 0;
}

/* -A scales every score-derived option the command line leaves unset. The
 * products cannot overflow int: -A is held to 1..127 at parse, and only the
 * small built-in defaults are scaled (a user-set value is never multiplied), so
 * the largest product is 127 * 100 (the default -d). Because -A is positive, the
 * scaling cannot change a sign either: gap penalties, z-drop and the unpaired
 * penalty keep the ranges their own parse checks give them. What it can do is
 * push the mismatch penalty above 128, which check_effective_scoring() below
 * rejects. */
static void update_a(mem_opt_t *opt, const mem_opt_t *opt0)
{
    if (opt0->a) { // matching score is changed
        if (!opt0->b) opt->b *= opt->a;
        if (!opt0->T) opt->T *= opt->a;
        if (!opt0->o_del) opt->o_del *= opt->a;
        if (!opt0->e_del) opt->e_del *= opt->a;
        if (!opt0->o_ins) opt->o_ins *= opt->a;
        if (!opt0->e_ins) opt->e_ins *= opt->a;
        if (!opt0->zdrop) opt->zdrop *= opt->a;
        if (!opt0->pen_clip5) opt->pen_clip5 *= opt->a;
        if (!opt0->pen_clip3) opt->pen_clip3 *= opt->a;
        if (!opt0->pen_unpaired) opt->pen_unpaired *= opt->a;
    }
}

/* Reject a scoring the aligner cannot carry, after -A scaling and the -x
 * presets, so that a scaled default is checked exactly like a value the user typed.
 * Run after update_a() and again after the --meth defaults, which scale -B
 * and -U by -A as well.
 * Each message reports the EFFECTIVE value (as the --meth -B check does), since
 * -A can produce it without the user passing the option it names. Returns 0 if
 * the scoring is usable, else prints one ERROR: line and returns -1.
 *   - b: must lie in 0..128. bwa_fill_scmat and the kswv constructor store -b in
 *     int8_t (mat[], w_mismatch), so a larger b wraps. A negative b scores a
 *     mismatch above the match score's floor of zero: the 8-bit admission tests
 *     (bsw8_envelope_ok, matesw_use_u8, the kswv saturation guard) take -A as the
 *     largest per-base score and stop holding, and mem_approx_mapq_se's identity
 *     term divides by a + b and leaves [0, 1]. With a >= 1 (parse) and b >= 0,
 *     that divisor is at least 1.
 *   - o + e: cells outside ksw_global2's band hold MINUS_INF (-2^30), and a gap
 *     state derived from one subtracts o + e twice more before it is discarded,
 *     so -2^30 - 2 * (o + e) must stay in int: o + e <= 2^29 - 1.
 *   - min_seed_len * a: the mate-rescue score threshold, which the rescue
 *     passes to ksw/kswv in the low 16 bits of the xtra word (KSW_XSUBO |
 *     KSW_XSTART | minsc). A larger product spills into the flag bits above it
 *     (0x10000 is KSW_XBYTE) and leaves a different threshold in the low bits,
 *     so it must be at most 0xffff. -k is parsed to 1..0xffff and is not
 *     scaled by -A, but the product still depends on both.
 * The sign constraints need no check here: -O >= 0, -E >= 1, -d >= 0 and
 * -U >= 0 hold at parse, the -x presets and --meth defaults set positive
 * values, and update_a() only multiplies by a positive -A. */
static int check_effective_scoring(const mem_opt_t *opt)
{
    const int64_t oe_max = (INT64_C(1) << 29) - 1;
    if (opt->b < 0 || opt->b > -INT8_MIN) {
        fprintf(stderr, "ERROR: the effective mismatch penalty is %d, outside 0..%d: a negative "
                        "penalty scores a mismatch above zero, which the 8-bit alignment kernels "
                        "and the mapping-quality model do not allow, and the kernels store its "
                        "negation in 8 bits (check -B and -A; -A scales the default -B unless -B "
                        "is given)\n",
                opt->b, -INT8_MIN);
        return -1;
    }
    if ((int64_t)opt->o_del + opt->e_del > oe_max || (int64_t)opt->o_ins + opt->e_ins > oe_max) {
        fprintf(stderr, "ERROR: the effective gap open plus extension penalty is %lld for "
                        "deletions and %lld for insertions; each must be at most %lld so the "
                        "alignment kernels' gap scores stay in range (check -O, -E and -A)\n",
                (long long)opt->o_del + opt->e_del, (long long)opt->o_ins + opt->e_ins,
                (long long)oe_max);
        return -1;
    }
    if ((int64_t)opt->min_seed_len * opt->a > 0xffff) {
        fprintf(stderr, "ERROR: the mate-rescue score threshold (-k times -A) is %lld (-k %d times "
                        "-A %d); it must be at most %d, the largest threshold the alignment kernels "
                        "carry, so at -A %d -k can be at most %d\n",
                (long long)opt->min_seed_len * opt->a, opt->min_seed_len, opt->a, 0xffff, opt->a,
                0xffff / opt->a);
        return -1;
    }
    return 0;
}

/* The tail of mem's option finishing, run once every option is parsed and the
 * first effective-scoring check has passed: the --meth cross-option checks and
 * defaults (and the scoring re-check they need), the scoring matrices and the
 * certified-band envelope. `opt0` holds the options the user set (a default must
 * not override them) and `meth_cli` the --meth family's. main_mem calls it, and
 * `pestat` through mem_opt_finalize_defaults, so both align with options finished
 * by the same code. `who` names the caller in the band-envelope note. Returns 0,
 * or -1 after printing an ERROR: line. */
static int mem_opt_finish_scoring(mem_opt_t *opt, const mem_opt_t *opt0, const meth_cli_t *meth_cli,
                           const char *who)
{
    /* Meth-mode default tuning. bwameth.py runs bwa as
     * `bwa mem -T 40 -B 2 -L 10 -CM`, adding `-U 100 -p` for paired-end. We adopt
     * the soft-clip (-L 10), unpaired (-U 100), output-threshold (-T 40), -M and
     * -C defaults for ALL THREE --meth-scoring modes; the ONLY mode-dependent knob
     * is the mismatch penalty (the leniency gate):
     *   COLLAPSED (bwameth drop-in): -B 2 — bwameth's lenient mismatch. Combined
     *     with the two-cell matrix (C/T and G/A free both ways) this reproduces
     *     bwameth's collapsed-space placement.
     *   GENOMIC (variant-aware): keep bwa's default -B 4 — the full-hg38 variant
     *     A/B with the asymmetric matrix showed b=4 places better and is better
     *     MAPQ-calibrated than b=2 (placement 92.6 vs 92.5, discordant MAPQ
     *     1.8 vs 2.1).
     *   NEUTRAL (variant-aware, the --meth=taps|5base default): also keeps -B 4. It
     *     differs from GENOMIC only in the freed cell's VALUE (0 vs +a), not in
     *     the leniency gate, so the same b=4 argument applies unchanged.
     * pen_unpaired is only consulted for paired-end rescue, so setting it
     * unconditionally is a no-op for single-end. -A/-B always override and reach
     * the matrices (mem_opt_fill_meth_mat below).
     * NB: those constants are quoted at bwameth's match score (a == 1) and are
     * scaled by opt->a inside mem_opt_apply_meth_defaults — see bwamem.h. Before
     * that, they were applied flat and silently discarded -A. */
    /* Cross-option checks and the chemistry defaults (TAPS -> neutral scoring,
     * spec30 seed pruning); runs before the scored defaults below read the
     * resolved scoring mode. */
    meth_opts_finalize(opt, meth_cli);
    if (opt->meth_mode) {
        /* Scored defaults live in mem_opt_apply_meth_defaults so they scale with
         * -A (bwameth's constants assume a==1) and can be unit-tested. */
        mem_opt_apply_meth_defaults(opt, opt0);
        /* The certified adaptive band is a non-meth optimization: --meth extension
         * scores against the original 4-letter reference through per-strand
         * asymmetric matrices, and its reads are short (no band win to reclaim), so
         * keep the exact full-width ladder here rather than reason about the
         * certificate under the meth matrices. (Also avoids the safety-envelope
         * downgrade note firing on every --meth run.) */
        opt->band_cert = 0;
    }

    /* The --meth defaults just applied scale -B (--meth-scoring collapsed: 2 * -A, so -A 65
     * gives 130) and -U by -A as well, so check the effective scoring again
     * now that every score-derived default is final. */
    if (opt->meth_mode && check_effective_scoring(opt) != 0) return -1;

    /* Under --meth, NM is derived from the scoring matrix (an aligned column
     * is an edit iff the matrix penalizes it; indels always count), so a
     * non-positive -B makes every substitution cell non-negative and silently
     * collapses NM to 0 -- hiding real variants, not just conversions. Refuse
     * it rather than emit output that looks clean because scoring is degenerate.
     * check_effective_scoring() has already refused a negative penalty on every
     * path, so only -B 0 reaches this; the bound stays `<= 0` so the guard does
     * not depend on that order (a NEGATIVE -B would reward every substitution,
     * which hides real variants at least as thoroughly as -B 0 does).
     * The message reports the EFFECTIVE penalty, like the other scoring checks.
     * The non-meth path keeps the literal comparison and is unaffected. */
    if (opt->meth_mode && opt->b <= 0) {
        fprintf(stderr, "ERROR: --meth requires a positive mismatch penalty, but the "
                        "effective penalty is %d; a non-positive penalty makes every "
                        "substitution free or rewarded, which collapses NM to zero "
                        "and hides real variants (check -B and -A)\n", opt->b);
        return -1;
    }

    /* Matrix for SWA */
    bwa_fill_scmat(opt->a, opt->b, opt->mat);
    /* D3 (--meth): re-derive the per-hypothesis asymmetric matrices from the matrix
     * we just rebuilt, so -A/-B and the -x presets reach meth scoring (they set
     * opt->a/opt->b above; without this the meth matrices keep init-time defaults). */
    mem_opt_fill_meth_mat(opt);

    /* Certified adaptive band: apply the narrow probe only inside the parameter
     * envelope where the extension kernel's early-termination heuristics are
     * provably quiescent (see mem_band_cert_params_safe). Outside it -- small
     * -d/zdrop, large -L clip penalties, a custom -A/-B matrix scoring above the
     * match reward -- fall back to the exact full-width ladder so output stays
     * byte-identical for any parameters. Default parameters are inside the
     * envelope, so this never fires on a plain run. Checked after the matrices are
     * final because the envelope depends on max(mat). */
    if (opt->band_cert && !mem_band_cert_params_safe(opt)) {
        opt->band_cert = 0;
        fprintf(stderr, "[M::%s] extension parameters (-d/-L/-A/-B/-O/-E) are outside the "
                        "certified-band safety envelope; using exact full-width extension\n",
                who);
    }
    return 0;
}

/* Finish an option set that holds mem_opt_init()'s defaults, plus n_threads (in
 * 1..MAX_THREADS), the paired-end flag and, for --meth, what meth_opts_parse
 * set, the way main_mem finishes the options of a command line that sets
 * nothing else: resolve the dedup modes, update_a and the first
 * effective-scoring check, then mem_opt_finish_scoring, the tail main_mem runs
 * too. For `pestat`, which aligns with mem's defaults.
 *
 * The steps before mem_opt_finish_scoring mirror main_mem's, which are spread
 * through its option handling (the dedup configure calls after getopt, update_a
 * or the -x preset, check_effective_scoring): a default added there that
 * changes which reads align belongs here too. Returns 0, or -1 after printing an
 * ERROR: line. */
int mem_opt_finalize_defaults(mem_opt_t *opt, const meth_cli_t *meth_cli, const char *who)
{
    xassert(opt->n_threads >= 1 && opt->n_threads <= MAX_THREADS, "n_threads out of range");
    mem_dedup_configure(NULL);
    /* The read memo is off: the caller aligns through mem_align_cohort_slice,
     * which never arms it (same regions either way), and has no --dedup-reads
     * option for that path's "has no effect here" note to be about. */
    mem_dedup_reads_configure("off");
    ks_dedup_configure(NULL);
    mem_opt_t opt0;
    memset(&opt0, 0, sizeof(opt0));   /* nothing set by the user */
    update_a(opt, &opt0);
    if (check_effective_scoring(opt) != 0) return -1;
    return mem_opt_finish_scoring(opt, &opt0, meth_cli, who);
}

/* True if `p` names something on disk, or is the base of a bwa index (the
 * <idxbase> argument is a prefix, not a file: "ref.fa" with "ref.fa.amb"
 * alongside it). Used only to decide whether a positional that *looks* like an
 * option value is in fact a real path the user meant. */
static int path_exists(const char *p)
{
    char buf[PATH_MAX];
    if (p == NULL || *p == '\0') return 0;
    if (access(p, F_OK) == 0) return 1;
    /* Probe one index sidecar rather than all of them: .amb is written by every
     * index variant (plain and --meth) and is the smallest. */
    if (snprintf(buf, sizeof(buf), "%s.amb", p) < (int)sizeof(buf)
        && access(buf, F_OK) == 0) return 1;
    return 0;
}

/* If `s` is a value that belongs to one of the --meth family's options rather
 * than a path, return the flag it belongs to; else NULL. Deliberately narrow:
 * every token here is a closed-vocabulary keyword no one would name a reference
 * after, and the caller additionally requires that no such path exists. The
 * match ignores case, so `--meth TAPS` is caught too; when `canon` is non-NULL
 * it receives the vocabulary's own spelling (the parsers are case-sensitive),
 * or NULL for the `^` form, which has none. The --meth family's vocabulary
 * lives in meth_opts.cpp; --rescue-skip's is the only one local to `mem`. */
static const char *stray_option_value_flag(const char *s, const char **canon)
{
    const char *flag = meth_opts_stray_flag(s, canon);
    if (flag != NULL) return flag;
    if (s != NULL && (strcasecmp(s, "true") == 0 || strcasecmp(s, "false") == 0)) {
        if (canon != NULL) *canon = strcasecmp(s, "true") == 0 ? "true" : "false";
        return "--rescue-skip";
    }
    return NULL;
}

/* The corrective spelling for a stray value, tailored to how it got orphaned
 * and naming the value the user meant in the vocabulary's own spelling, so the
 * advice never names a different value (for --meth, a different chemistry and
 * so the opposite call polarity) nor a casing the parser rejects. Formatted
 * advice lives in a static buffer, valid until the next call. */
static const char *stray_option_value_advice(const char *s)
{
    static char buf[256];
    const char *canon = NULL;
    const char *flag = stray_option_value_flag(s, &canon);
    if (flag == NULL) return "";
    if (strcmp(flag, "--meth-tags") == 0)
        return "       --meth-tags takes ONE comma-separated list, not a space-separated one:\n"
               "       write --meth-tags XR,XG (or --meth-tags '^XM'), not --meth-tags XR XG.";
    if (strcmp(flag, "--meth-scoring") == 0 || strcmp(flag, "--meth-context") == 0) {
        snprintf(buf, sizeof(buf), "       Pass it as the argument to that flag: %s %s.", flag, canon);
    } else {
        /* --meth, --meth-seed-prune and --rescue-skip take an OPTIONAL argument. */
        snprintf(buf, sizeof(buf),
                 "       %s takes an OPTIONAL argument, which getopt only binds with '=':\n"
                 "       write %s=%s, not %s %s.", flag, flag, canon, flag, canon);
    }
    return buf;
}

static void usage(const mem_opt_t *opt)
{
    fprintf(stderr, "Usage: bwa-mem3 mem [options] <idxbase> <in1.fq> [in2.fq]\n");
    fprintf(stderr, "       bwa-mem3 mem [options] --fastq-list <list.csv> <idxbase>\n");
    fprintf(stderr, "Options:\n");
    fprintf(stderr, "  Algorithm options:\n");
    fprintf(stderr, "    -o STR        Output file name [stdout]; -o - is stdout too,\n");
    fprintf(stderr, "                  -o ./- writes a file named -\n");
    fprintf(stderr, "    --bam[=N]     Emit BAM instead of SAM text. N=0 (default) = uncompressed;\n");
    fprintf(stderr, "                  1..9 = BGZF deflate levels. Writes to stdout or the -o file.\n");
    fprintf(stderr, "    --bam-threads INT  BGZF compression threads for --bam output [auto: 0 at\n");
    fprintf(stderr, "                  --bam=0, max(2,-t/8) at 1..3, max(4,-t/4) at 4..9]\n");
    fprintf(stderr, "                  (0 = serial on the writer thread; auto scales with the level and -t)\n");
    fprintf(stderr, "    -t INT        number of threads, up to %d; values above %d are\n"
                     "                  clamped to %d [%d]\n",
            MAX_THREADS, MAX_THREADS, MAX_THREADS, opt->n_threads);
    fprintf(stderr, "    -k INT        minimum seed length, 1..%d; -k times -A at most %d [%d]\n",
            MEM_MIN_SEED_LEN_MAX, 0xffff, opt->min_seed_len);
    fprintf(stderr, "    -w INT        band width for banded alignment, 0..%d [%d]\n", INT_MAX >> 2, opt->w);
    fprintf(stderr, "    -d INT        off-diagonal X-dropoff, non-negative [%d]\n", opt->zdrop);
    fprintf(stderr, "    -r FLOAT      look for internal seeds inside a seed longer than {-k} * FLOAT [%g]\n", opt->split_factor);
    fprintf(stderr, "    -y INT        seed occurrence for the 3rd round seeding [%ld]\n", (long)opt->max_mem_intv);
    fprintf(stderr, "    -c INT        skip seeds with more than INT occurrences [%d]\n", opt->max_occ);
    fprintf(stderr, "    --smem-dedup  dedup identical SMEMs before chaining: fewer SA lookups, ~10%% fewer; opt-in, NOT byte-identical (changes XS/secondary on a small fraction of reads) [off]\n");
    fprintf(stderr, "    --dedup STR   extension-DP job dedup: 'off', 'on' (dedup identical jobs within each batch), or 'auto' (measure net benefit at runtime, latch, and periodically re-probe); alignment records byte-identical in every mode (@PG excluded, it embeds argv) [auto]\n");
    fprintf(stderr, "    --dedup-reads STR  whole-read-pair memoization: 'off', 'on', or 'auto' (measure the duplicate rate and net benefit at runtime, latch, and periodically re-probe); aligns once per distinct pair within a chunk and replays the per-read SAM stage, so alignment records are byte-identical in every mode. Benefits amplicon/UMI panels with PCR duplicates; ~no effect on WGS/exome [auto]\n");
    fprintf(stderr, "    --ks-dedup STR  cross-read SA-interval dedup: 'off', 'on' (resolve each distinct (k,s) suffix-array interval once per SA-resolve chunk and copy the coordinates to the reads that repeat it), or 'auto' (measure net benefit at runtime, latch, and periodically re-probe); alignment records byte-identical in every mode [auto]\n");
    fprintf(stderr, "    --huge-pages  put the FM-index occurrence table on 1 GB huge pages from the host's reserved 1 GB pool (6 pages for hg38, about twice that for a --meth index); cuts dTLB page walks in seeding on hosts whose 1 GB pages reach the TLB; Linux 5.14+ only, alignment records byte-identical (only @PG CL differs, recording the flag), falls back to default pages when the pool is missing or too small; a table of 512 MiB or less (a small genome) stays on default pages; no effect on an index attached from shared memory (stage it with `shm --huge-pages` instead) [off]\n");
    fprintf(stderr, "    --low-memory  the smallest-memory index: --compact-occ plus a text-sampled suffix array read from <prefix>.tsa16 (built by `bwa-mem3 tsa16 <prefix>` or `index --low-memory`) in place of the index file's row samples; suffix-array samples of 1.8 GB rather than 3.3 GB on hg38, for more CPU than --compact-occ (a memory/runtime trade-off: measure it on your workload); alignment records byte-identical at the same suffix-array sampling (only @PG CL differs, since it records the flag; BWA3_LOW_MEMORY=1 leaves @PG unchanged; under --compat=bwa-mem2 a denser table staged with `shm -u` can change coordinates); exits with an error if <prefix>.tsa16 is missing or stale; refused for an index where a base occurs 2^32 times or more, which includes a human-scale --meth seed index (otherwise --meth needs its own <prefix>.meth.tsa16); an index staged in shared memory is attached in the layout it was staged with (`shm --low-memory` stages this one; a [W::] line says so when it differs); also set by BWA3_LOW_MEMORY=1, which takes precedence over --compact-occ [off]\n");
    fprintf(stderr, "    --compact-occ  hold the FM-index occurrence checkpoints in a 32-byte compact layout instead of the index file's 64-byte one: half the table's memory (about 3 GB less on hg38), converted while the index loads; alignment records byte-identical for the same suffix-array sampling (only @PG CL differs, since it records the flag; BWA3_COMPACT_OCC=1 leaves @PG unchanged); seeding may be a little slower; an index staged in shared memory is attached in the layout it was staged with (`shm --compact-occ` stages this one; a [W::] line says so when it differs); also set by BWA3_COMPACT_OCC=1 [off]\n");
    fprintf(stderr, "    --keep-contained-ext  opt out of the default contained-seed extension skip and run the reference extension path instead. By default (the staged extension) a seed on the diagonal of an earlier seed of its chain is held back, and on a read longer than 151 bp (BWA3_EXT_WIDE_MINLEN) every seed but its chain's first: the post-extension containment purge discards most of them unextended, and once it is about to keep one, that read's remaining held-back seeds are extended first (on aarch64, a read longer than 151 bp in up to three batches, BWA3_EXT_WAVES; BWA3_EXT_WIDE_MINLEN sets both lengths); the skip is byte-identical to the reference path on all read lengths and scorings, including under --meth and --compat, so this flag only adds extension work. Escape hatch / bit-exact A-B handle against older binaries [%s]\n", opt->skip_contained_ext? "off":"on");
    fprintf(stderr, "    --skip-contained-ext  DEPRECATED, accepted no-op: contained-seed skipping is now the default; pass --keep-contained-ext to opt out\n");
    fprintf(stderr, "    --max-extend-chains INT  cap chains extended per read to the top-INT by weight; ~23%% less alignment CPU, high-confidence placement unaffected; ignored for reads with >4096 chains; opt-in, NOT byte-identical (0 = off) [%d]\n", opt->max_extend_chains);
    fprintf(stderr, "    --adaptive-band  adaptive banded-SW: start tight and expand each pair to its chain-geometry band on long-extension reads; ~1.3x on medium reads (SBX ~240bp), no-op on short reads; kilobase-scale HiFi/ONT are not practical at default settings; opt-in, NOT byte-identical [%s]\n", opt->band_start? "on":"off");
    fprintf(stderr, "    --no-adaptive-band  disable adaptive banded-SW (exact, byte-identical full-width extension; also disables the certified band); overrides --adaptive-band and the --adaptive-band that --fast enables\n");
    fprintf(stderr, "    --no-band-cert  disable the certified adaptive extension band (on by default): run the full-width extension ladder for every pair instead of the narrow-probe-plus-certificate. The certified band is byte-identical to full-width, so on a plain run this only removes the speedup; it has no effect under --fast, --adaptive-band, or --no-adaptive-band (which already disable the certified band). Escape hatch / A-B handle [%s]\n", opt->band_cert? "on":"off");
    fprintf(stderr, "    --extend-mate-concordant[=INT]  when --max-extend-chains caps a PE read, also keep any chain concordant (same contig, FR, within INT bp) with a mate chain; recovers the true pair's low-weight chain the cap would drop (mainly --meth). Bare = auto (window = estimated proper-pair insert high bound); =INT = fixed bp; =0 = off. Opt-in, NOT byte-identical [%s]\n", opt->mate_concordant_window? (opt->mate_concordant_window<0? "auto":"fixed") : "off");
    fprintf(stderr, "    --extend-tie-frac FLOAT  extend a chain (ranked at/after --extend-tie-floor) only if its (integer) weight >= floor(FLOAT * the best chain's weight) -- trims non-competitive tail chains from banded-SW while still extending genuine near-ties. The threshold is truncated to an integer, so e.g. best=19 with FLOAT=0.95 gates at 18, not 18.05. Complements --max-extend-chains (the count cap) and also gates on its own when that cap is off; must be in [0,1]; opt-in, NOT byte-identical (0 = off) [%g]\n", opt->extend_tie_frac);
    fprintf(stderr, "    --extend-csub  when --extend-tie-frac/--max-extend-chains drops chains, seed the primary's competitor score with a calibrated estimate of the best dropped chain so MAPQ is not inflated by the pruning; opt-in, NOT byte-identical [%s]\n", opt->extend_csub? "on":"off");
    fprintf(stderr, "    --extend-tie-floor INT  extend at least the top-INT chains regardless of --extend-tie-frac, but only within --max-extend-chains (the count cap runs first, so a floor above --max-extend-chains still keeps at most --max-extend-chains); 0 = no floor (the fraction gate governs from rank 0, best chain always kept); only meaningful with --extend-tie-frac > 0 [%d]\n", opt->extend_tie_floor);
    fprintf(stderr, "    -D FLOAT      drop chains shorter than FLOAT fraction of the longest overlapping chain [%.2f]\n", opt->drop_ratio);
    fprintf(stderr, "    -W INT        discard a chain if seeded bases shorter than INT [0]\n");
    fprintf(stderr, "    -m INT        perform at most INT rounds of mate rescues for each read [%d]\n", opt->max_matesw);
    fprintf(stderr, "    --rescue-kmer[=K]  band the mate-rescue Smith-Waterman to a K-mer exact-match anchor\n");
    fprintf(stderr, "                  diagonal, falling back to the full insert window when no anchor. K is\n");
    fprintf(stderr, "                  1..%d (bare = %d, =0 = off); the value must be attached with '='.\n",
            MEM_RESCUE_KMER_MAX, MEM_RESCUE_KMER_DEFAULT);
    fprintf(stderr, "                  Opt-in, NOT byte-identical, and turns off exact rescue pruning;\n");
    fprintf(stderr, "                  part of --fast only under --meth-context cpg [off]\n");
    fprintf(stderr, "    --rescue-band INT  half-width (bp) of the band around the anchor diagonal, 1..%d [%d]\n",
            MEM_RESCUE_BAND_MAX, opt->rescue_band);
    fprintf(stderr, "    --rescue-skip[=true|false]  skip the mate-rescue Smith-Waterman outright when\n");
    fprintf(stderr, "                  no K-mer anchor clears the vote floor, instead of falling back to\n");
    fprintf(stderr, "                  the full window. Bare = true; =false is the explicit opt-out; the\n");
    fprintf(stderr, "                  value must be attached with '=' (--rescue-skip false leaves 'false'\n");
    fprintf(stderr, "                  as a positional). When enabled, requires --rescue-kmer. Drops\n");
    fprintf(stderr, "                  rescues rather than shortening them, so it can lose alignments;\n");
    fprintf(stderr, "                  NOT part of --fast [off]\n");
    fprintf(stderr, "    --max-rescue-window INT  skip each mate rescue whose reference window (the\n");
    fprintf(stderr, "                  insert-size range plus the mate's length) is longer than INT bp;\n");
    fprintf(stderr, "                  insert-size inference is unchanged. Drops rescues, so it can lose\n");
    fprintf(stderr, "                  alignments; opt-in, NOT byte-identical, refused by --compat\n");
    fprintf(stderr, "                  (0 = no cap) [%d]\n",
            opt->max_rescue_window);
    fprintf(stderr, "    -S            skip mate rescue\n");
    fprintf(stderr, "    -P            skip pairing; mate rescue performed unless -S also in use\n");
    fprintf(stderr, "    --hic         map Hi-C reads; equivalent to -5SP (note: -P alone still runs\n");
    fprintf(stderr, "                  mate rescue -- use --hic or -5SP to skip it too) [off]\n");
    fprintf(stderr, "    --fast        speed preset: -m 10 -y 0 --min-ext-len 30 --smem-dedup\n");
    fprintf(stderr, "                  --max-extend-chains 20 --adaptive-band\n");
    fprintf(stderr, "                  --extend-mate-concordant --extend-tie-frac 0.95 --extend-tie-floor 1\n");
    fprintf(stderr, "                  --extend-csub (under --meth: --max-extend-chains 10, -s 2; with\n");
    fprintf(stderr, "                  --meth-context cpg also --rescue-kmer=6). Opt-in; explicit\n");
    fprintf(stderr, "                  flags override where applicable; --smem-dedup and\n");
    fprintf(stderr, "                  --adaptive-band are enabled\n");
    fprintf(stderr, "                  (pass --no-adaptive-band to keep exact extension under --fast).\n");
    fprintf(stderr, "                  Also switches the alignment-region dedup sort to a strict\n");
    fprintf(stderr, "                  total order (faster, but resolves equal-end-position ties\n");
    fprintf(stderr, "                  differently from bwa-mem2, which the default reproduces).\n");
    fprintf(stderr, "                  NOT byte-identical to the default (divergence confined to the\n");
    fprintf(stderr, "                  low-confidence tail). Also implies --chunk-cap 256000000.\n");
    fprintf(stderr, "    --compat STR  obtain backwards compatibility: shape output to be byte-identical\n");
    fprintf(stderr, "                  to a reference aligner. Targets: %s\n", compat_target_selectable_list());
    fprintf(stderr, "                  (bwa-mem = bwa 0.7.18+, pinned at 0.7.19; bwa-mem2 = v2.2.1.)\n");
    fprintf(stderr, "                  Each target reproduces its upstream's exact records -- including the\n");
    fprintf(stderr, "                  two records where bwa and bwa-mem2 themselves align differently -- by\n");
    fprintf(stderr, "                  matching that upstream's SAM conventions: both drop the HN:i tag and\n");
    fprintf(stderr, "                  ignore the <prefix>.hdr / <baseprefix>.dict sidecar, so @SQ is emitted\n");
    fprintf(stderr, "                  as bare SN/LN (+AH:* on ALT contigs); bwa-mem2 additionally suppresses\n");
    fprintf(stderr, "                  MQ:i and the default @HD (v2.2.1 forked at bwa 0.7.17, before either\n");
    fprintf(stderr, "                  landed), while bwa-mem keeps both. Mostly shapes output, but\n");
    fprintf(stderr, "                  --compat=bwa-mem2 also resurrects an all-chains-filtered alignment that\n");
    fprintf(stderr, "                  the default and --compat=bwa-mem leave unmapped, and both targets keep\n");
    fprintf(stderr, "                  the upstreams' tie-breaks on -p input that mixes pairs and single\n");
    fprintf(stderr, "                  reads (see --tie-break). @PG still differs (run-specific); exclude it\n");
    fprintf(stderr, "                  when comparing.\n");
    fprintf(stderr, "                  To stay byte-identical, --compat refuses bwa-mem3-only levers that\n");
    fprintf(stderr, "                  change alignments/MAPQ (--smem-dedup, --adaptive-band, --max-extend-chains,\n");
    fprintf(stderr, "                  --min-ext-len, --extend-tie-frac, --rescue-kmer, --max-rescue-window,\n");
    fprintf(stderr, "                  --supp-rep-hard-cap, --seed-order, --chunk-cap, --proper-pair-from-emitted,\n");
    fprintf(stderr, "                  --tie-break name, --alt-project, an --insert-size-file with FF, RF or RR\n");
    fprintf(stderr, "                  estimated, FR std 0 or an FR mean/std -I refuses), --md none (the targets\n");
    fprintf(stderr, "                  always write MD), and -u or a -z other than 0.80 under bwa-mem2 (neither\n");
    fprintf(stderr, "                  exists before bwa 0.7.18); --fast and --meth are always refused.\n");
    fprintf(stderr, "                  Override the forceable ones with --compat-allow-divergent.\n");
    fprintf(stderr, "                  Keeps every byte-identical optimization, the default contained-seed\n");
    fprintf(stderr, "                  extension skip included (--keep-contained-ext still opts out of it).\n");
    fprintf(stderr, "                  [off]\n");
    fprintf(stderr, "    --compat-allow-divergent  downgrade that refusal to a warning: keep the target's\n");
    fprintf(stderr, "                  output conventions while still running a bwa-mem3-only lever. Output is\n");
    fprintf(stderr, "                  then NOT byte-identical to the target. Does not relax --fast/--meth\n");
    fprintf(stderr, "                  (category errors, not divergences). No effect without --compat. [off]\n");
    fprintf(stderr, "Scoring options:\n");
    fprintf(stderr, "   -A INT        score for a sequence match, 1..127, which scales options -TdBOELU unless overridden [%d]\n", opt->a);
    fprintf(stderr, "   -B INT        penalty for a mismatch, 0..128 after -A scaling [%d]\n", opt->b);
    fprintf(stderr, "   -O INT[,INT]  gap open penalties for deletions and insertions [%d,%d]\n", opt->o_del, opt->o_ins);
    fprintf(stderr, "   -E INT[,INT]  gap extension penalty (must be positive); a gap of size k cost '{-O} + {-E}*k' [%d,%d]\n", opt->e_del, opt->e_ins);
    fprintf(stderr, "   -L INT[,INT]  penalty for 5'- and 3'-end clipping [%d,%d]\n", opt->pen_clip5, opt->pen_clip3);
    fprintf(stderr, "   -U INT        penalty for an unpaired read pair, non-negative [%d]\n", opt->pen_unpaired);
//  fprintf(stderr, "   -x STR        read type. Setting -x changes multiple parameters unless overriden [null]\n");
//  fprintf(stderr, "                 pacbio: -k17 -W40 -r10 -A1 -B1 -O1 -E1 -L0  (PacBio reads to ref)\n");
//  fprintf(stderr, "                 ont2d: -k14 -W20 -r10 -A1 -B1 -O1 -E1 -L0  (Oxford Nanopore 2D-reads to ref)\n");
//  fprintf(stderr, "                 intractg: -B9 -O16 -L5  (intra-species contigs to ref)\n");
    fprintf(stderr, "Input/output options:\n");
    fprintf(stderr, "   -p            smart pairing (ignoring in2.fq)\n");
    fprintf(stderr, "   -R STR        read group header line such as '@RG\\tID:foo\\tSM:bar' [null]\n");
    fprintf(stderr, "   --fastq-list FILE\n");
    fprintf(stderr, "                 align every FASTQ (pair) that the CSV file FILE lists, in order, each\n");
    fprintf(stderr, "                 row with its own read group, into one output. Columns: Read1File,\n");
    fprintf(stderr, "                 Read2File (optional), and ReadGroup (an @RG line, as for -R) or RGID,\n");
    fprintf(stderr, "                 RGSM and other RG tags. Paths are relative to the working directory.\n");
    fprintf(stderr, "                 A row's records are those of a run on it alone. Replaces in1.fq,\n");
    fprintf(stderr, "                 in2.fq and -R [null]\n");
    fprintf(stderr, "   -H STR/FILE   insert STR to header if it starts with @; or insert lines in FILE [null]\n");
    fprintf(stderr, "   -j            treat ALT contigs as part of the primary assembly (i.e. ignore <idxbase>.alt file)\n");
    fprintf(stderr, "   -5            for split alignment, take the alignment with the smallest coordinate as primary\n");
    fprintf(stderr, "   -q            don't modify mapQ of supplementary alignments\n");
    fprintf(stderr, "   -K INT        process INT input bases in each batch regardless of nThreads (for reproducibility) []\n");
    fprintf(stderr, "   --chunk-cap INT\n");
    fprintf(stderr, "                 upper bound (bases) on the default nThreads-scaled batch size;\n");
    fprintf(stderr, "                 0 = off. Off by default so batching matches bwa/bwa-mem2 exactly\n");
    fprintf(stderr, "                 at any -t. Capping re-partitions the input and is NOT\n");
    fprintf(stderr, "                 byte-identical. Prefer -K if you want a fixed batch size AND\n");
    fprintf(stderr, "                 reproducibility [0]\n");
    fprintf(stderr, "   --cohort-slices INT\n");
    fprintf(stderr, "                 read the FIRST batch as a ramp of up to INT growing slices, so\n");
    fprintf(stderr, "                 alignment starts before the whole batch has been read. 0 = off\n");
    fprintf(stderr, "                 (single read). The slice SIZES come from --cohort-ramp-first and\n");
    fprintf(stderr, "                 --cohort-ramp-ratio. Later batches are always read whole, since\n");
    fprintf(stderr, "                 their read already overlaps the previous batch's compute. Does NOT\n");
    fprintf(stderr, "                 move the batch boundary, so output is unchanged. Max %d. Overridden\n",
            (int)COHORT_SLICES_MAX);
    fprintf(stderr, "                 by BWA_MEM3_COHORT_SLICES [%d]\n", (int)COHORT_SLICES_DEFAULT);
    fprintf(stderr, "   --cohort-ramp-first INT\n");
    fprintf(stderr, "                 bases in the FIRST ramp slice. An absolute size, not a fraction of\n");
    fprintf(stderr, "                 the batch: this slice's read overlaps nothing and each extra slice\n");
    fprintf(stderr, "                 costs one more pipeline pass, and neither cost scales with the\n");
    fprintf(stderr, "                 batch. Capped at half the batch so a small batch still gets two\n");
    fprintf(stderr, "                 slices. 0 selects the fractional shape (batch / ratio^slices).\n");
    fprintf(stderr, "                 Output-neutral. Overridden by BWA_MEM3_COHORT_RAMP_FIRST [%lld]\n",
            (long long)cohort_ramp_first_default);
    fprintf(stderr, "   --cohort-ramp-ratio FLOAT\n");
    fprintf(stderr, "                 growth factor between consecutive ramp slices. Growing faster than\n");
    fprintf(stderr, "                 the reader can deliver the next slice while the current one is\n");
    fprintf(stderr, "                 being aligned stalls the pipeline, and that ceiling FALLS as -t\n");
    fprintf(stderr, "                 rises because only compute scales with threads. Output-neutral.\n");
    fprintf(stderr, "                 Overridden by BWA_MEM3_COHORT_RAMP_RATIO [%.1f]\n",
            cohort_ramp_ratio_default);
    fprintf(stderr, "   -v INT        verbose level: 1=error, 2=warning, 3=message, 4+=debugging [%d]\n", bwa_verbose);
    fprintf(stderr, "   -T INT        minimum score to output [%d]\n", opt->T);
    fprintf(stderr, "   -h INT[,INT]  if there are <INT hits with score >%.2f%% of the max score, output all in XA [%d,%d]\n",
            opt->XA_drop_ratio * 100.0, opt->max_XA_hits, opt->max_XA_hits_alt);
    fprintf(stderr, "   -z FLOAT      the fraction of the max score to use with -h [%.2f]\n", opt->XA_drop_ratio);
    fprintf(stderr, "   -u            output XB instead of XA; XB is XA with the alignment score and mapping quality added\n");
    fprintf(stderr, "   -a            output all alignments for SE or unpaired PE\n");
    fprintf(stderr, "   -C            append FASTA/FASTQ comment to SAM output\n");
    fprintf(stderr, "   -V            output the reference FASTA header in the XR tag\n");
    fprintf(stderr, "   --md STR      MD:Z on each mapped record: full|short|none [full]\n");
    fprintf(stderr, "                 full lists every reference base the read differs from, so\n");
    fprintf(stderr, "                 CIGAR + SEQ + MD rebuilds the reference (except on secondary\n");
    fprintf(stderr, "                 records, which omit SEQ). short lists only the mismatches NM\n");
    fprintf(stderr, "                 counts: under --meth it leaves out the conversions\n");
    fprintf(stderr, "                 the scoring matrix frees (only CpG ones under --meth-context cpg;\n");
    fprintf(stderr, "                 under --meth-scoring collapsed also the mirror C/T and G/A\n");
    fprintf(stderr, "                 variants). Each column it leaves out reads as a match, so\n");
    fprintf(stderr, "                 CIGAR + SEQ + MD rebuilds the read's base there, which may be\n");
    fprintf(stderr, "                 neither the real nor the converted reference, and samtools calmd\n");
    fprintf(stderr, "                 may disagree with MD; without --meth it equals full. none writes\n");
    fprintf(stderr, "                 no MD tag.\n");
    fprintf(stderr, "   -Y            use soft clipping for supplementary alignments\n");
    fprintf(stderr, "   -M            mark shorter split hits as secondary\n");
    fprintf(stderr, "   -I FLOAT[,FLOAT[,INT[,INT]]]\n");
    fprintf(stderr, "                 specify the mean, standard deviation (10%% of the mean if absent; must be\n");
    fprintf(stderr, "                 positive), max (4 sigma from the mean if absent) and min of the insert size distribution.\n");
    fprintf(stderr, "                 Sets the FR distribution only and skips inference, so FF/RF/RR get none:\n");
    fprintf(stderr, "                 no proper-pair flag or mate rescue there. As in bwa/bwa-mem2. [inferred]\n");
    fprintf(stderr, "   --insert-size-file FILE\n");
    fprintf(stderr, "                 use the insert-size distribution `bwa-mem3 pestat` wrote to FILE (all four\n");
    fprintf(stderr, "                 orientations) for every batch, instead of estimating it per batch, so the\n");
    fprintf(stderr, "                 distribution, proper-pair bounds and rescue windows do not depend on -K,\n");
    fprintf(stderr, "                 -t or input order (equal-score ties still follow input order unless\n");
    fprintf(stderr, "                 --tie-break name). Under --meth, give a file from `pestat --meth`.\n");
    fprintf(stderr, "                 --compat takes a file with only FR estimated, std above 0 (as -I), and\n");
    fprintf(stderr, "                 refuses one with FF, RF or RR estimated, FR std 0 or an FR mean and\n");
    fprintf(stderr, "                 std -I refuses (override with --compat-allow-divergent). Given twice,\n");
    fprintf(stderr, "                 the last file is used (with a warning); unused for single-end input\n");
    fprintf(stderr, "                 (a warning). Not with -I [inferred]\n");
    fprintf(stderr, "Methylation (--meth) options:\n");
    meth_opts_usage_shared(stderr);
    meth_opts_usage_mapq(stderr);
    meth_opts_usage_mem_only(stderr);
    fprintf(stderr, "Supplementary MAPQ rescoring (fg-labs extension):\n");
    fprintf(stderr, "   --supp-rep-hard-cap INT\n");
    fprintf(stderr, "                 force MAPQ=0 for supplementary alignments whose chain contains any seed\n");
    fprintf(stderr, "                 with >=INT genome occurrences (i.e. the supp region is repetitive on its\n");
    fprintf(stderr, "                 own). 0 disables (default). Typical values 5-20; lower = more aggressive.\n");
    fprintf(stderr, "                 Primary MAPQ is unaffected.\n");
    fprintf(stderr, "   --proper-pair-from-emitted\n");
    fprintf(stderr, "                 derive the proper-pair FLAG bit (0x2) from the alignment actually\n");
    fprintf(stderr, "                 emitted rather than the top-scoring one. bwa and bwa-mem2 both use\n");
    fprintf(stderr, "                 the top-scoring one, so this deviates from both; --compat refuses\n");
    fprintf(stderr, "                 it by default (override with --compat-allow-divergent). Has no\n");
    fprintf(stderr, "                 effect unless the index has a .alt sidecar: the two differ only\n");
    fprintf(stderr, "                 for reads with ALT hits [off]\n");
    fprintf(stderr, "Tie-breaking (fg-labs extension):\n");
    fprintf(stderr, "   --tie-break STR\n");
    fprintf(stderr, "                 what seeds the choice among equal-score alignments (which region is\n");
    fprintf(stderr, "                 primary, and which of several equally good pairings is emitted): index\n");
    fprintf(stderr, "                 or name. index uses the read's position in the input, as bwa and\n");
    fprintf(stderr, "                 bwa-mem2 do, so reordered, subset or sharded input can move reads with\n");
    fprintf(stderr, "                 tied alignments. (On -p input that mixes pairs and single reads it\n");
    fprintf(stderr, "                 counts each pair or single read once, where bwa and bwa-mem2 number\n");
    fprintf(stderr, "                 per batch; --compat keeps their numbering.) name hashes the read name\n");
    fprintf(stderr, "                 instead, so a read's choice does not depend on where it sits in the\n");
    fprintf(stderr, "                 input (paired-end output also needs -I; see the docs for the remaining\n");
    fprintf(stderr, "                 caveats). name deviates from both upstreams; --compat refuses it\n");
    fprintf(stderr, "                 (override with --compat-allow-divergent) [index]\n");
    fprintf(stderr, "ALT projection (fg-labs extension):\n");
    fprintf(stderr, "   --alt-project-min-gap INT\n");
    fprintf(stderr, "                 refuse a lift unless it beats every different-locus hit covering\n");
    fprintf(stderr, "                 the same query segment by more than INT times -A. Requires\n");
    fprintf(stderr, "                 --alt-project; 0 disables this experimental ambiguity guard [0]\n");
    fprintf(stderr, "   --alt-project MODE\n");
    fprintf(stderr, "                 let ALT haplotypes decide placement: lift alignments to ALT contigs\n");
    fprintf(stderr, "                 onto the primary assembly through <idxbase>.alt before pairing and\n");
    fprintf(stderr, "                 MAPQ, keep one hit per locus, and write the read on the primary\n");
    fprintf(stderr, "                 assembly (re-aligned there; AS keeps the ALT score). A lifted hit\n");
    fprintf(stderr, "                 replaces a primary hit at its locus only if it outscores it by more\n");
    fprintf(stderr, "                 than -A times the primary hit's read bases it leaves out; a tie\n");
    fprintf(stderr, "                 keeps the primary hit. A hit stays on the ALT if any of it is in a\n");
    fprintf(stderr, "                 .alt clip, it starts or ends in an ALT insertion, less than half of\n");
    fprintf(stderr, "                 it is in aligned bases, or its ALT indels move it off its diagonal\n");
    fprintf(stderr, "                 by more than -w, more than 1022, or more than the re-alignment band\n");
    fprintf(stderr, "                 (capped by the hit's length: about 35 for 150 bp at the default\n");
    fprintf(stderr, "                 -A/-O/-E). MODE keep-alt writes such a hit on its ALT, as without\n");
    fprintf(stderr, "                 projection; MODE primary drops it, so no record, mate, SA or XA\n");
    fprintf(stderr, "                 names an ALT contig and the header has no ALT @SQ: a read left with\n");
    fprintf(stderr, "                 no hit is written unmapped, with OA:Z giving its best ALT hit. Needs\n");
    fprintf(stderr, "                 a .alt sidecar. With --meth, both modes use the original PREFIX.alt\n");
    fprintf(stderr, "                 for PREFIX or PREFIX.meth; conversion-blind MAPQ reprices source\n");
    fprintf(stderr, "                 candidates before independent projection/selection and only lowers\n");
    fprintf(stderr, "                 confidence at the emitted locus. Incompatible with -j; --compat\n");
    fprintf(stderr, "                 refuses it (override with --compat-allow-divergent; not with --meth) [off]\n");
    fprintf(stderr, "   --alt-project-exclude-bed FILE\n");
    fprintf(stderr, "                 with --alt-project, skip each .alt alignment whose primary-assembly\n");
    fprintf(stderr, "                 footprint (the full reference span of its CIGAR: POS through its\n");
    fprintf(stderr, "                 M/D/N/=/X bases) overlaps any FILE interval by at least 1 bp; a\n");
    fprintf(stderr, "                 later usable line for that contig may lift\n");
    fprintf(stderr, "                 instead. FILE is BED (plain or gzip, not stdin) on primary contigs\n");
    fprintf(stderr, "                 named exactly as in the index. ALT contigs stay ALT. Errors if FILE\n");
    fprintf(stderr, "                 excludes nothing or every lift, or with a positive\n");
    fprintf(stderr, "                 --alt-project-min-gap or BWAMEM3_ALT_PROJECT_PAIR_GAP=1 [none]\n");
    fprintf(stderr, "Seed ordering (fg-labs extension):\n");
    fprintf(stderr, "   --seed-order STR\n");
    fprintf(stderr, "                 seed emission order before chaining: off|local-longest [off]\n");
    fprintf(stderr, "                 (advanced modes: global-longest, absorb-count, most-absorb; see docs)\n");
    fprintf(stderr, "Input reader:\n");
    fprintf(stderr, "   --legacy-reader\n");
    fprintf(stderr, "                 use the legacy gzFile/kseq input reader instead of the default\n");
    fprintf(stderr, "                 content-detecting fast reader (escape hatch / A-B baseline).\n");
#ifdef STAGE_PROF
    fprintf(stderr, "Profiling:\n");
    fprintf(stderr, "   --profile FILE\n");
    fprintf(stderr, "                 write per-chunk stage profiling TSV to FILE (off by default).\n");
#endif
    fprintf(stderr, "Help:\n");
    fprintf(stderr, "   --help        print this help message and exit\n");
    fprintf(stderr, "Note: Please read the man page for detailed description of the command line and options.\n");
}

/* D3 (--meth) only: load the ORIGINAL reference's bns + pac (un-converted, real
 * chrom names) from `prefix` as resident handles for the future extension/scoring
 * phase, distinct from the seed FM-index. Mirrors indexEle::bwa_idx_load_ele's
 * disk path (restore metadata, validate, then slurp .pac and build the lookup).
 * On a bns_restore or pac-allocation failure, or a .pac whose size does not
 * match the .ann (bns_pac_fp_size_ok: inconsistent packed-reference length),
 * frees any partial allocation, leaves the out-params NULL, and returns -1.
 * An I/O error or short read during the .pac slurp itself is fatal —
 * pac_slurp_and_close aborts the process, matching the seed-index loader.
 * `pread_workers` is the already-resolved worker count for the parallel .pac
 * slurp (as from index_load_threads); 1 reads serially. */
static int meth_orig_ref_load_handles(const char *prefix, const char *seed_prefix,
                                      const bntseq_t *seed_bns, bool staged,
                                      bntseq_t **bns_out, uint8_t **pac_out,
                                      int pread_workers)
{
    *bns_out = NULL;
    *pac_out = NULL;
    bntseq_t *bns = bns_restore_metadata(prefix);
    if (bns == NULL) {
        fprintf(stderr,
                "ERROR: --meth could not load the original reference bns from "
                "'%s.{amb,ann,pac}'\n", prefix);
        return -1;
    }
    const char *why = bns_meth_seed_mismatch(seed_bns, bns);
    if (why != NULL) {
        fprintf(stderr, "[E::load_index] the --meth seed index %s.* and original reference %s.* "
                "have inconsistent %s. Rebuild both from the original FASTA with "
                "`bwa-mem3 index --meth --force`. %s\n", seed_prefix, prefix, why,
                staged ? "The seed is staged: first run `bwa-mem3 shm -d`, then rebuild and stage again." : "");
        bns_destroy(bns);
        return -1;
    }
    char pac_path[PATH_MAX];
    bns_pac_path(pac_path, sizeof(pac_path), prefix);
    if (!bns_pac_fp_size_ok("load_index", pac_path, bns->fp_pac, bns->l_pac)) {
        bns_destroy(bns);
        return -1;
    }
    const int64_t pac_bytes = bns->l_pac / 4 + 1;
    uint8_t *pac = (uint8_t*)calloc(pac_bytes, 1);
    if (pac == NULL) {
        fprintf(stderr, "ERROR: --meth failed to allocate %lld bytes for the original reference pac\n",
                (long long)pac_bytes);
        bns_destroy(bns);
        return -1;
    }
    pac_slurp_and_close(&bns->fp_pac, pac_path, pac, pac_bytes, pread_workers);
    bns_build_pos2rid(bns);

    *bns_out = bns;
    *pac_out = pac;
    return 0;
}

/* Free the original-reference handles loaded by meth_orig_ref_load_handles and
 * NULL them. Idempotent (NULL-safe) so it can sit on every exit path the seed
 * index is freed on without double-free risk. */
static void meth_orig_ref_free_handles(ktp_aux_t *aux)
{
    if (aux->meth_orig_pac != NULL) { free(aux->meth_orig_pac); aux->meth_orig_pac = NULL; }
    if (aux->meth_orig_bns != NULL) { bns_destroy(aux->meth_orig_bns); aux->meth_orig_bns = NULL; }
    /* D3 (--meth): meth_orig_ref_string is NULL under pac-fetch (the only path
     * now — the original reference is unpacked from `.pac` on demand, never
     * materialized). This NULL-safe free is retained defensively; if it is ever
     * non-NULL it would be an _mm_malloc'd buffer, freed with _mm_free. */
    if (aux->meth_orig_ref_string != NULL) {
        _mm_free(aux->meth_orig_ref_string);
        aux->meth_orig_ref_string = NULL;
    }
}

/* Close the input readers that main_mem set up (or the first-slice prefetch
 * opened), so an early error return does not leak them -- or exit: see below.
 * Mirrors the normal end-of-function teardown; a stream that was never opened,
 * or whose open failed, has nothing to close (mem_stream_close). This runs on
 * the main thread during setup, before any worker threads spawn. It first
 * drops the first-slice prefetch (preread_discard), which does not return --
 * it _exits with status 1 -- if the prefetch is still reading, and otherwise
 * joins it before the streams it wrote are read here, so callers run it after
 * printing their error and before freeing opt, which the thread reads. */
static void mem_drop_inputs_or_exit(ktp_aux_t &aux)
{
    preread_discard();
    for (int i = 0; i < aux.n_streams; ++i)
        mem_stream_close(&aux.streams[i], NULL, NULL);
}

/* BWA3_METH_S1_TEXT: 1 (default) lets --meth seeding compare unique matches
 * with the seed text read through the original pac; 0 steps every walk, as
 * before. Unset or empty keeps the default silently; any other value is
 * reported and the default kept (bwa3_meth_s1_text_parse_env). Both paths
 * give the same seeds. */
static bool meth_s1_text_enabled()
{
    const char *e = getenv("BWA3_METH_S1_TEXT");
    const int32_t v = bwa3_meth_s1_text_parse_env(e);
    if (v == -2)
        fprintf(stderr, "[W::bwa-mem3] ignoring BWA3_METH_S1_TEXT=%s (expected 0 or 1)\n", e);
    return v != 0;
}

#ifdef BWAMEM3_TESTING
/* Test-only (TESTING_BUILD=1) per-item hooks (ktp_item_hooks_t), driven by the
 * environment, for test/regression/item_hooks.sh:
 *
 *   BWAMEM3_TESTING_READ_ID_BASE=N  number the first read of the first item
 *       that carries reads N instead of 0, as a run over the tail of a larger
 *       input must to reproduce that input's tie-breaks. N is at most
 *       INT64_MAX / 2, so adding the run's reads to it cannot overflow. Not
 *       with -p, whose read ids count templates (mem_ids_by_template).
 *   BWAMEM3_TESTING_ITEM_LOG=path   write one line per call to path:
 *       "B\t<n_seqs>\t<*n_processed on entry>\t<first read's name, - if none>"
 *       from item_begin and "W\t<n_seqs>\t<bytes in aux->fp so far>" from
 *       item_written, the byte count measured after an fflush. Needs SAM text
 *       output to a seekable file (-o <file>): with --bam or --meth the records
 *       bypass aux->fp, and stdout or a pipe has no offset, so the run stops at
 *       startup with an ERROR. With BWAMEM3_TESTING_WRITE_DELAY_MS also set,
 *       item_written waits that long between the flush and the measurement (on
 *       top of the write step's own wait), so a hook called after the next item
 *       may write would count that item's bytes. The two callbacks can run at
 *       the same time on different threads (see ktp_item_hooks_t), so B and W
 *       lines interleave in no fixed order; each fprintf takes the FILE's own
 *       lock, so lines do not tear, and only item_begin touches the read id
 *       state.
 *
 * Each malformed or unusable setting is an ERROR at startup (an item log that
 * is the output file included), and a failed item-log write is an ERROR that
 * ends the run; the script checks each one. */
typedef struct {
    int64_t read_id_base;
    int     read_id_pending;   /* the base is still to be applied */
    FILE   *log;               /* NULL: no item log */
    FILE   *out;               /* aux->fp */
} testing_item_hooks_t;

/* A lost log line would leave the script checking a log that silently omits
 * calls while the SAM output (and so main_mem's own checks) stays fine. */
static void testing_item_log_write_failed()
{
    err_fatal_quick(NULL, "ERROR: BWAMEM3_TESTING_ITEM_LOG: writing the item log failed: %s\n",
                    strerror(errno));
}

static void testing_item_begin(void *ctx, const bseq1_t *seqs, int n_seqs, int64_t *n_processed,
                               int64_t * /*n_templates: READ_ID_BASE refuses -p*/)
{
    testing_item_hooks_t *t = (testing_item_hooks_t *) ctx;
    if (t->log != NULL) {
        if (fprintf(t->log, "B\t%d\t%lld\t%s\n", n_seqs, (long long) *n_processed,
                    (seqs != NULL && n_seqs > 0) ? seqs[0].name : "-") < 0
            || fflush(t->log) != 0)
            testing_item_log_write_failed();
    }
    if (t->read_id_pending && n_seqs > 0) {
        *n_processed = t->read_id_base;
        t->read_id_pending = 0;
    }
}

static void testing_item_written(void *ctx, int n_seqs)
{
    testing_item_hooks_t *t = (testing_item_hooks_t *) ctx;
    if (t->log == NULL) return;
    if (fflush(t->out) != 0)
        err_fatal_quick(NULL, "ERROR: BWAMEM3_TESTING_ITEM_LOG: flushing the output failed: %s\n",
                        strerror(errno));
    if (testing_write_delay_ms > 0) testing_sleep_ms(testing_write_delay_ms);
    const off_t at = ftello(t->out);
    if (at < 0)
        err_fatal_quick(NULL, "ERROR: BWAMEM3_TESTING_ITEM_LOG: reading the output offset failed: %s\n",
                        strerror(errno));
    if (fprintf(t->log, "W\t%d\t%lld\n", n_seqs, (long long) at) < 0 || fflush(t->log) != 0)
        testing_item_log_write_failed();
}

/* The hooks the environment asks for, or NULL when it asks for none. */
static const ktp_item_hooks_t *testing_item_hooks(const ktp_aux_t *aux)
{
    static testing_item_hooks_t state;
    static ktp_item_hooks_t hooks;
    const char *base = getenv("BWAMEM3_TESTING_READ_ID_BASE");
    const char *log  = getenv("BWAMEM3_TESTING_ITEM_LOG");
    if (!(base && *base) && !(log && *log)) return NULL;
    memset(&state, 0, sizeof(state));
    state.out = aux->fp;
    if (base && *base) {
        /* Bounded so that adding the run's reads to it cannot overflow
         * n_processed. */
        const int64_t base_max = INT64_MAX / 2;
        int64_t v = 0;
        if (parse_bounded_i64(base, 0, base_max, &v) != 0) {
            fprintf(stderr, "ERROR: BWAMEM3_TESTING_READ_ID_BASE=%s is not an integer in 0..%lld\n",
                    base, (long long) base_max);
            exit(1);
        }
        if (mem_streams_any_layout(aux, MEM_LAYOUT_INTERLEAVED)) {
            fprintf(stderr, "ERROR: BWAMEM3_TESTING_READ_ID_BASE cannot be combined with -p\n");
            exit(1);
        }
        state.read_id_base = v;
        state.read_id_pending = 1;
    }
    if (log && *log) {
        if (aux->bam_writer != NULL || g_meth_bam_writer != NULL) {
            fprintf(stderr, "ERROR: BWAMEM3_TESTING_ITEM_LOG needs SAM text output; "
                            "drop --bam and --meth\n");
            exit(1);
        }
        if (ftello(aux->fp) < 0) {
            fprintf(stderr, "ERROR: BWAMEM3_TESTING_ITEM_LOG needs the output in a seekable "
                            "file (-o <file>), not stdout or a pipe: %s\n", strerror(errno));
            exit(1);
        }
        /* Checked before fopen(..., "w") truncates it: a log that names the
         * output file (by any path) would interleave log lines with the SAM. */
        struct stat log_st, out_st;
        if (stat(log, &log_st) == 0 && fstat(fileno(aux->fp), &out_st) == 0
            && log_st.st_dev == out_st.st_dev && log_st.st_ino == out_st.st_ino) {
            fprintf(stderr, "ERROR: BWAMEM3_TESTING_ITEM_LOG=%s is the output file; "
                            "give the item log its own path\n", log);
            exit(1);
        }
        state.log = fopen(log, "w");
        if (state.log == NULL) {
            fprintf(stderr, "ERROR: BWAMEM3_TESTING_ITEM_LOG: cannot open %s: %s\n", log,
                    strerror(errno));
            exit(1);
        }
    }
    hooks.ctx = &state;
    hooks.item_begin = testing_item_begin;
    hooks.item_written = testing_item_written;
    return &hooks;
}
#endif

/* --meth: whether <idxbase> names the `.meth` seed index itself rather than the
 * original reference beside it. Returns 1 and sets *orig_len to the length of
 * the original prefix (<idxbase> without the suffix, which may be empty) when it
 * does; returns 0 otherwise, when the seed index is <idxbase>.meth and the
 * original prefix <idxbase>. The one rule main_mem and `pestat` both resolve
 * their prefixes by; each keeps its own buffers and errors. */
int mem_meth_idxbase_is_seed(const char *idxbase, size_t *orig_len)
{
    const char *suffix = ".meth";
    const size_t slen = strlen(suffix), alen = strlen(idxbase);
    if (alen < slen || strcmp(idxbase + alen - slen, suffix) != 0) return 0;
    *orig_len = alen - slen;
    return 1;
}

/* --meth: check that the seed index `seed_prefix` is there. Returns 0, or -1
 * after an ERROR: line that tells a never-built index from a stale
 * `.bwameth.c2t` one beside `orig_prefix` (the format changed; the user must
 * re-run `index --meth`). Shared by main_mem and `pestat`. */
int mem_meth_check_seed_index(const char *seed_prefix, const char *orig_prefix)
{
    char probe[PATH_MAX];
    snprintf(probe, sizeof(probe), "%s%s", seed_prefix, ".bwt.2bit.64");
    if (access(probe, F_OK) == 0) return 0;
    char old_probe[PATH_MAX];
    snprintf(old_probe, sizeof(old_probe), "%s.bwameth.c2t.bwt.2bit.64", orig_prefix);
    if (access(old_probe, F_OK) == 0)
        fprintf(stderr,
                "ERROR: --meth found a legacy '.bwameth.c2t' index, but the "
                "format changed. Re-run: bwa-mem3 index --meth %s\n", orig_prefix);
    else
        fprintf(stderr,
                "ERROR: --meth seed index '%s.*' not found. Run: "
                "bwa-mem3 index --meth %s\n", seed_prefix, orig_prefix);
    return -1;
}

/* Whether a read input can be ruled out before the index loads: 0 when `fn` is
 * not a local path (stdin, `<cmd`, a URL) or may be openable, ENOENT or ENOTDIR
 * when it is missing, EISDIR when it is a directory. Any other stat error is
 * left to the open. Shared by main_mem and `pestat`; each prints its own
 * message. */
int mem_input_precheck(const char *fn)
{
    struct stat st;
    if (!kopen_is_local_path(fn)) return 0;
    if (stat(fn, &st) != 0) return (errno == ENOENT || errno == ENOTDIR) ? errno : 0;
    return S_ISDIR(st.st_mode) ? EISDIR : 0;
}

/* Construct the FM index for `prefix` and choose its occurrence layout, before
 * load_index: --low-memory or BWA3_LOW_MEMORY, else --compact-occ or
 * BWA3_COMPACT_OCC, else the default. `who` names the caller in the report lines.
 * Shared by main_mem and `pestat`; the caller runs load_index.
 *
 * Opt-in --compact-occ (or BWA3_COMPACT_OCC) and --low-memory (or
 * BWA3_LOW_MEMORY), read here and nowhere else in the library. --compact-occ
 * holds the occurrence checkpoints in the 32-byte compact layout;
 * --low-memory is that plus the index's text-sampled suffix array,
 * <prefix>.tsa16 (load_index exits with an error naming the command that
 * builds it when the file is missing or stale). Chosen before load_index,
 * for a disk load: an index staged in shared memory is attached in
 * whichever layout it holds (load_index says so when that is not the
 * requested one). Alignment records are byte-identical in all three for the
 * same suffix-array sampling (see FMI_search::set_compact_occ). */
FMI_search *mem_fmi_open(const char *prefix, bool want_low_memory, bool want_compact_occ,
                         const char *who)
{
    fprintf(stderr, "* Ref file: %s\n", prefix);
    FMI_search *fmi = new FMI_search(prefix);
    bool compact_env_set = false, low_env_set = false;
    const bool low_env = FMI_search::low_memory_env(&low_env_set);
    const bool compact_env = FMI_search::compact_occ_env(&compact_env_set);
    if (low_env || want_low_memory) {
        fmi->set_low_memory(true);
        fprintf(stderr, "[M::%s] low-memory index: compact checkpoints + text-sampled suffix array (%s)\n",
                who, want_low_memory ? "--low-memory" : "BWA3_LOW_MEMORY");
    } else if (compact_env || want_compact_occ) {
        fmi->set_compact_occ(true);
        fprintf(stderr, "[M::%s] occurrence checkpoints: compact layout (%s)\n", who,
                want_compact_occ ? "--compact-occ" : "BWA3_COMPACT_OCC");
    }
    fmi->prefer_staged_layout(/*requested=*/want_compact_occ || compact_env_set ||
                              want_low_memory || low_env_set);
    return fmi;
}

/* The --meth seed prune's ALT realign (worker_meth_alt_realign) needs to know
 * which contigs the .alt lists. Shared by main_mem and `pestat`. */
std::unique_ptr<uint8_t[]> mem_meth_prune_alt_marks(const mem_opt_t *opt, const bntseq_t *orig_bns)
{
    std::unique_ptr<uint8_t[]> marks;
    if (!opt->meth_mode || orig_bns == NULL) return marks;
    bool any = false;
    for (int i = 0; i < orig_bns->n_seqs && !any; ++i) any = orig_bns->anns[i].is_alt != 0;
    if (!any) return marks;
    marks.reset(new uint8_t[orig_bns->n_seqs]);
    for (int i = 0; i < orig_bns->n_seqs; ++i) marks[i] = orig_bns->anns[i].is_alt != 0;
    return marks;
}

/* --meth: load the ORIGINAL reference's bns and pac from `orig_prefix` next to
 * the just-loaded seed index `fmi` (from `seed_prefix`), and point seeding's
 * unique-match text compare at them. Shared by main_mem and `pestat`. Returns 0
 * with *bns and *pac set (the caller frees them), or -1 after printing an error. */
int mem_meth_attach_orig_ref(FMI_search *fmi, const char *orig_prefix, const char *seed_prefix,
                             int n_threads, bntseq_t **bns, uint8_t **pac, const char *who)
{
    if (meth_orig_ref_load_handles(orig_prefix, seed_prefix, fmi->idx->bns,
                                   fmi->shm_attached_base() != NULL, bns, pac,
                                   index_load_threads(n_threads)) != 0)
        return -1;
    fprintf(stderr,
            "[bwa-mem3:--meth] original reference bns/pac loaded for "
            "extension (%d contig(s)).\n", (*bns)->n_seqs);
    /* Seeding's unique-match text compare reads the seed text through the
     * original pac (FMI_search::set_meth_s1_text), so the seed pac stays
     * unloaded. BWA3_METH_S1_TEXT=0 steps every walk instead. */
    if (meth_s1_text_enabled()) {
        const char *why = nullptr;
        if (fmi->set_meth_s1_text(*bns, *pac, &why)) {
            if (bwa_verbose >= 4)
                fprintf(stderr, "[M::%s] --meth seed text compare: on (original pac)\n", who);
        } else if (bwa_verbose >= 2) {
            fprintf(stderr, "[W::%s] --meth seed text compare off: %s; every seed walk "
                    "steps the FM index (same output, slower)\n", who, why);
        }
    }
    return 0;
}

/* Resolve the seeding lockstep widths and modes for a just-loaded index, before
 * the seeding workers spawn. Scheduling only, never output. `who` names the
 * caller in the -v 3 report lines. Shared by main_mem and `pestat`. */
void mem_init_lockstep(FMI_search *fmi, int n_threads, const char *who)
{
    (void)fmi; (void)n_threads; (void)who;   /* unused when both lockstep drivers are compiled out */
#if SMEM_LOCKSTEP_N > 1
    /* Resolve the phase-2 SMEM lockstep width once, before the seeding workers
     * spawn: how many reads' FM-index walks the driver keeps in flight. Defaults
     * to the per-CPU host default (lockstep_width.h: 32 on AMD Zen 5, the
     * compile-time SMEM_LOCKSTEP_N on Intel, 12 on other hosts, never below
     * SMEM_LOCKSTEP_N); BWA3_SMEM_LOCKSTEP_N pins an explicit value, and
     * BWA3_SMEM_LOCKSTEP_PROBE opts into a startup memory-level-parallelism
     * probe (floored at 16) that chases the just-loaded cp_occ checkpoint array
     * (opaque here: base, block count, block stride, and the byte offset of a
     * 64-bit word per block). Width changes scheduling only, never output. */
    {
        const bool cpc = fmi->compact_occ();
        const size_t rec = cpc ? sizeof(CP_OCC_PLANES) : sizeof(CP_OCC);
        const size_t woff = cpc ? offsetof(CP_OCC_PLANES, hi) : offsetof(CP_OCC, one_hot_bwt_str);
        bwa3_init_smem_lockstep_width(fmi->cp_occ_data(),
                                      fmi->cp_occ_size_bytes() / (int64_t)rec, rec, woff);
    }
    if (bwa_verbose >= 3)
        fprintf(stderr, "[M::%s] phase-2 SMEM lockstep width: %d (width source: %s)\n",
                who, g_smem_lockstep_n,
                bwa3_lockstep_width_source_name(bwa3_smem_lockstep_n_source()));
#endif

#if BWTSEED_LOCKSTEP_N > 1
    /* Resolve the third-pass bwtseed lockstep on/off once, before the seeding
     * workers spawn (policy: lockstep_width.h). Scheduling only, never output. */
    {
        bwa3_init_bwtseed_lockstep();
        /* Resolve the lockstep WIDTH too (the compile-time or host-tuned default,
         * or a BWA3_BWTSEED_LOCKSTEP_N pin): how many reads' cp_occ misses the driver
         * overlaps. Scheduling only. */
        bwa3_init_bwtseed_lockstep_width();
        /* Whether the lockstep walks find their first minSeedLen bases right to
         * left (a per-CPU and per-layout default, or a BWA3_BWTSEED_BWD_START
         * pin; lockstep_width.h). Same seeds. */
        bwa3_init_bwtseed_bwd_start(fmi->compact_occ() ? 1 : 0);
        if (bwa_verbose >= 3) {
            const int32_t pin = bwa3_bwtseed_lockstep_parse_env(getenv("BWA3_BWTSEED_LOCKSTEP"));
            /* The start is a lockstep-driver feature that reads the seed jump
             * table: say so when neither runs, rather than report a setting that
             * cannot take effect. */
            char bwd[96];
            if (!g_bwtseed_lockstep)
                snprintf(bwd, sizeof bwd, "n/a (scalar driver)");
            else
                snprintf(bwd, sizeof bwd, "%s (%s%s)", g_bwtseed_bwd_start ? "on" : "off",
                         bwa3_bwtseed_bwd_start_pinned() ? "BWA3_BWTSEED_BWD_START" : "host default",
                         g_bwtseed_bwd_start && !fmi->seed_jump_built()
                             ? "; inactive: no seed jump table" : "");
            fprintf(stderr, "[M::%s] third-pass bwtseed lockstep: %s (%s), width %d (width source: %s), threads %d, "
                    "right-to-left start: %s\n",
                    who, g_bwtseed_lockstep ? "on" : "off",
                    (pin == 0 || pin == 1) ? "BWA3_BWTSEED_LOCKSTEP" : "default",
                    g_bwtseed_lockstep_n,
                    bwa3_lockstep_width_source_name(bwa3_bwtseed_lockstep_n_source()),
                    n_threads, bwd);
        }
    }
#endif
}


/* Why the file `path` of a --fastq-list row cannot be read, or "". Only access()
 * and stat(): opening a FIFO here could block or eat its data. *st is zeroed if
 * stat() fails on a file that can be read (EOVERFLOW). */
static std::string fastq_list_check_file(const std::string &path, struct stat *st)
{
    memset(st, 0, sizeof(*st));
    if (access(path.c_str(), R_OK) != 0) return strerror(errno);
    if (stat(path.c_str(), st) == 0 && S_ISDIR(st->st_mode)) return "is a directory";
    return "";
}

/* Read the --fastq-list manifest `fn` into *list and make the checks that need
 * more than the manifest: every file can be read, no regular file or FIFO is
 * named twice (by device and inode, so through a link too), -p (`smart_pair`)
 * has no row of two files, and no @RG line of -H (`hdr`) has a row's ID. Opens nothing but
 * the manifest. Returns false after one ERROR: line. */
static bool fastq_list_load(const char *fn, bool smart_pair, const char *hdr, fastq_list_t *list)
{
    std::string err;
    if (!fastq_list_read(fn, list, &err)) {
        fprintf(stderr, "ERROR: %s\n", err.c_str());
        return false;
    }
    std::map<std::pair<dev_t, ino_t>, std::pair<std::string, int> > seen;   /* file -> path, line */
    for (const fastq_list_row_t &row : list->rows) {
        if (smart_pair && !row.read2.empty()) {
            fprintf(stderr, "ERROR: %s:%d: -p reads both mates from Read1File, so the row can't have a Read2File ('%s')\n",
                    fn, row.line, row.read2.c_str());
            return false;
        }
        /* "Overridden" here is a clash: -H has an @RG line with this ID. */
        const std::string rg = "@RG\tID:" + row.rg_id;
        if (bwa_hdr_record_overridden(rg.data(), rg.size(), hdr)) {
            fprintf(stderr, "ERROR: %s:%d: read group ID '%s' is also that of an @RG line from -H\n",
                    fn, row.line, row.rg_id.c_str());
            return false;
        }
        for (int k = 0; k < (row.read2.empty() ? 1 : 2); ++k) {
            const std::string &path = k == 0 ? row.read1 : row.read2;
            const char *col = k == 0 ? "Read1File" : "Read2File";
            struct stat st;
            const std::string why = fastq_list_check_file(path, &st);
            if (!why.empty()) {
                fprintf(stderr, "ERROR: %s:%d: cannot read %s '%s': %s (paths are relative to the working directory)\n",
                        fn, row.line, col, path.c_str(), why.c_str());
                return false;
            }
            if (!S_ISREG(st.st_mode) && !S_ISFIFO(st.st_mode)) continue;   /* /dev/null may repeat */
            const auto ins = seen.insert({{st.st_dev, st.st_ino}, {path, row.line}});
            if (!ins.second) {
                fprintf(stderr, "ERROR: %s:%d: %s '%s' is the same file as '%s' on line %d\n",
                        fn, row.line, col, path.c_str(), ins.first->second.first.c_str(), ins.first->second.second);
                return false;
            }
        }
    }
    if (bwa_verbose >= 3) {
        for (const fastq_list_row_t &row : list->rows)
            fprintf(stderr, "[M::main_mem] %s:%d: read group %s: %s%s%s\n", fn, row.line, row.rg_id.c_str(),
                    row.read1.c_str(), row.read2.empty() ? "" : " ", row.read2.c_str());
        fprintf(stderr, "[M::main_mem] %s: %d row(s), %d read group(s), %d sample(s) (distinct SM values)\n", fn,
                (int) list->rows.size(), (int) list->rg_lines.size(), list->n_samples);
    }
    return true;
}

/* ---- A run split over several processes (src/mem_dist.h) ------------------
 * None of this runs in an ordinary run: g_mem_dist is NULL, and main_mem only
 * tests it. */
const mem_dist_ops_t *g_mem_dist = NULL;
int g_mem_dist_refused = 0;

const char *mem_dist_unsupported(const mem_opt_t *opt, int legacy_reader, int profile, int fastq_list)
{
#ifdef DISABLE_OUTPUT
    (void)opt; (void)legacy_reader; (void)profile; (void)fastq_list;
    return "a build without output (DISABLE_OUTPUT) cannot split a run over several processes";
#else
    if (opt->meth_mode) return "--meth cannot be split over several processes";
    if (opt->bam_mode) return "--bam cannot be split over several processes";
    if (legacy_reader) return "--legacy-reader cannot be split over several processes";
    if (profile) return "--profile cannot be split over several processes";
    /* Each row is an input of its own (batches, read numbering, read group);
     * the border search reads one. */
    if (fastq_list) return "--fastq-list cannot be split over several processes";
    /* The chain cap takes any negative window from the insert-size estimate,
     * but only -1 (auto) is published early under -I and warned about below,
     * so another negative value could give the ranks other windows. */
    if (opt->mate_concordant_window < -1)
        return "--extend-mate-concordant with a negative window other than -1 (auto) cannot be split over several processes";
    return NULL;
#endif
}

int mem_dist_carries_insert_estimate(const mem_opt_t *opt, int two_files, int fixed_insert)
{
    return two_files && !fixed_insert && opt->mate_concordant_window == -1 && opt->max_extend_chains > 0;
}

/* The driver for this run, in *out: g_mem_dist (or, in a testing build, the
 * single-process driver BWAMEM3_TESTING_DIST selects), or NULL for the
 * ordinary path. A mode the split cannot run is refused on more than one rank
 * (-1; rank 0 says why on stderr) and runs the ordinary path on one. Every
 * refusal is made here, before the index load and before any driver callback,
 * so a refused run leaves nothing for the driver to clean up. out_path is the
 * -o path, or NULL for standard output; fn1 and fn2 (NULL for one input) are
 * the read inputs (both NULL with --fastq-list). */
static int mem_dist_select(const mem_opt_t *opt, int legacy_reader, int profile, int fastq_list,
                           int fixed_insert, const char *out_path, const char *fn1, const char *fn2,
                           const mem_dist_ops_t **out)
{
    const mem_dist_ops_t *dist = g_mem_dist;
    *out = NULL;
#ifdef BWAMEM3_TESTING
    const bool local = dist == NULL;
    if (local && mem_dist_local_from_env(out_path, fn1, fn2, &dist) != 0) return -1;
#else
    (void)out_path;
    (void)fn1;
    (void)fn2;
#endif
    if (dist == NULL) return 0;
    const char *why = mem_dist_unsupported(opt, legacy_reader, profile, fastq_list);
    if (why != NULL) {
        if (dist->n_ranks > 1) {
            /* The options are the same on every rank, so every rank refuses;
             * the root says why, once. */
            if (dist->rank == 0) fprintf(stderr, "ERROR: %s; run it as a single process\n", why);
            g_mem_dist_refused = 1;
            return -1;
        }
        if (bwa_verbose >= 4)
            fprintf(stderr, "[M::main_mem] %s; one process, so running unsplit\n", why);
        return 0;
    }
#ifdef BWAMEM3_TESTING
    /* Only once the driver will run: a mode that falls back to the ordinary
     * path on one rank may write to standard output. */
    if (local && out_path == NULL) {
        fprintf(stderr, "ERROR: BWAMEM3_TESTING_DIST needs -o <path>\n");
        return -1;
    }
    /* Its other settings too: a mode run unsplit never reads them. */
    if (local && mem_dist_local_settings_from_env() != 0) return -1;
    /* The test hooks below main_mem's index load would otherwise exit after
     * open_output, without finish. A malformed delay exits here. */
    testing_parse_write_delay_ms();
    const char *id_base = getenv("BWAMEM3_TESTING_READ_ID_BASE"), *item_log = getenv("BWAMEM3_TESTING_ITEM_LOG");
    if ((id_base != NULL && *id_base != '\0') || (item_log != NULL && *item_log != '\0')) {
        fprintf(stderr, "ERROR: BWAMEM3_TESTING_READ_ID_BASE and BWAMEM3_TESTING_ITEM_LOG cannot be "
                        "combined with a split run (BWAMEM3_TESTING_DIST)\n");
        return -1;
    }
#endif
    if (dist->n_ranks > 1 && dist->rank == 0 && mem_dist_carries_insert_estimate(opt, fn2 != NULL, fixed_insert))
        fprintf(stderr, "[W::main_mem] this run's mate-concordant chain cap (--fast, or "
                        "--extend-mate-concordant without a value) uses an insert-size estimate carried "
                        "from one batch to the next, and each process carries it across its own batches "
                        "only, so the output may differ from a single process's; give -I or "
                        "--insert-size-file to make it the same.\n");
    *out = dist;
    return 0;
}

static int mem_dist_run_pipeline(ktp_aux_t *aux, int pipe_workers)
{
    return process(aux, pipe_workers);
}

int main_mem(int argc, char *argv[])
{
    const double wall_main0 = realtime();   /* for the -v 4 wall line at the end */
    int          i, c, ignore_alt = 0, no_mt_io = 0, alt_project = 0;
    bool         alt_project_gap_set = false;
    const char  *alt_project_exclude_bed = NULL;
    int          fixed_chunk_size          = -1;
    char        *p, *rg_line               = 0, *hdr_line = 0;
    const char  *mode                      = 0;
    int          fast                      = 0;
    int          allow_divergent           = 0;   /* --compat-allow-divergent: downgrade the
                                                    * overridable --compat divergence guard from a
                                                    * hard error to a warning (see the guard below) */
    int          want_huge_pages           = 0;
    int          want_compact_occ          = 0;   /* --compact-occ (or BWA3_COMPACT_OCC) */
    int          want_low_memory           = 0;   /* --low-memory (or BWA3_LOW_MEMORY) */
    /* --chunk-cap: upper bound (bases) on the default `chunk_size * n_threads`
     * batch size. 0 = off, which is the DEFAULT and matches bwa and bwa-mem2
     * exactly (both compute `chunk_size * n_threads` with no cap). Capping
     * re-partitions the input, which changes each batch's mem_pestat cohort and
     * therefore the output, so it must never be on by default -- see the
     * task_size block below. */
    int64_t      chunk_cap                 = 0;
    int          chunk_cap_set             = 0;
    /* --no-adaptive-band: user opted out of adaptive banded-SW extension. Tracked
     * separately so the opt-out beats both an explicit --adaptive-band (either
     * order) and the --adaptive-band that --fast would otherwise turn on. */
    int          no_adaptive_band          = 0;
    /* --cohort-slices: how many geometric slices to read the FIRST batch in, so
     * compute can start before the whole batch has been read. Byte-identical --
     * the batch (pestat cohort) boundary is unchanged, only the physical read
     * granularity inside it. 0 = one slice, i.e. the pre-slicing behaviour.
     *
     * The default was swept, not guessed. This is the ramp's DEPTH only -- an
     * upper bound on how many slices the first cohort is carved into. Their sizes
     * come from cohort_ramp_first and cohort_ramp_ratio below, so the depth binds
     * only until the ramp reaches the cohort or the 1 Mbase slice floor, which is
     * about where 6 lands on ordinary inputs. The measured sweep is in the PR that
     * introduced this option rather than here: it is a wall-clock result for one
     * host, thread count and input, so it dates in a way the shape of the curve
     * does not, and it would read as live justification long after it stopped
     * being one. */
    int64_t      cohort_slices             = COHORT_SLICES_DEFAULT;
    /* --cohort-ramp-first / --cohort-ramp-ratio: the ramp's shape. Output-neutral
     * at any setting -- these change slice SIZES, and the cohort boundary is
     * pinned by the slice-target clamp, not by how the cohort is carved up.
     *
     * A ramp schedule pays exactly three costs, all measured on a 5M-read WGS
     * slice/hg38 (c8g.16xlarge, warm cache, from --profile):
     *
     *   fill      the first slice's read, which by definition overlaps nothing.
     *             Reading is single-threaded and flat at 4.83 ms/Mbase at every -t.
     *   stalls    while step 1 computes slice k the reader must deliver slice k+1,
     *             so growth of r stalls unless r <= (compute s/base)/(read s/base).
     *             Compute is 31.5 / 15.4 / 7.87 ms/Mbase at -t 16 / 32 / 64, so
     *             that ceiling is 6.5 / 3.2 / 1.63 -- it FALLS as threads are
     *             added, because only compute scales.
     *   overhead  every extra slice is one more kt_for pass over the pipeline:
     *             0.0351 / 0.0498 / 0.0689 s per slice at -t 16 / 32 / 64,
     *             measured from Sproc_wall against ramp slice count.
     *
     * Those pull in opposite directions and the third is easy to forget: at low
     * -t stalls are impossible and overhead rules, so few large slices win; at
     * high -t the stall ceiling binds and the ratio must stay under it.
     *
     * A cost model over those three terms suggested r=1.80, and measurement
     * refused it: at -t 64 that is ABOVE the 1.63 ceiling, and the run sat right on
     * the cliff -- mid-run stall 0.109 s on one rep and 0.614 s on the next, with a
     * 0.54 s PROCESS spread. The model under-predicts stalls near the ceiling, so
     * the ratio stays at 1.6, under it.
     *
     * Measured in one binary, three shapes selected by the env knobs, 3 reps
     * interleaved, warm cache, warmup discarded, EVERY arm writing SAM to a real
     * file (head / mid / overhead from --profile; ramp = slice count):
     *
     *    -t   shape                 ramp    head     mid    ovhd    PROCESS
     *    16   fractional, r=2.0        7   0.018   0.000   0.211   86.44
     *    16   fractional, r=1.6        6   0.051   0.000   0.175   86.51
     *    16   absolute 16 Mb, r=1.6    5   0.081   0.000   0.140   86.50
     *    32   fractional, r=2.0        7   0.034   0.000   0.299   44.45
     *    32   fractional, r=1.6        6   0.099   0.000   0.249   44.47
     *    32   absolute 16 Mb, r=1.6    6   0.087   0.000   0.249   44.49
     *    64   fractional, r=2.0        7   0.066   0.416   0.413   23.99
     *    64   fractional, r=1.6        6   0.199   0.000   0.345   23.62
     *    64   absolute 16 Mb, r=1.6    7   0.095   0.018   0.413   23.61
     *
     * The ratio is what buys wall time: at -t 64 it takes the mid-run stall from
     * 0.416 s to zero, -1.5% end to end. It costs 0.06-0.07 s (0.07%) at -t 16/32,
     * where no stall was possible to begin with.
     *
     * The absolute first slice is a WASH on this input at every rung -- -0.005 /
     * -0.012 / -0.017 s in the ramp terms, and inside the run-to-run spread end to
     * end. It is here for what the table shows about how the fractional form
     * SCALES, not for a speedup. Sizing the first slice as task_size/ratio^depth
     * makes it grow with -t, because task_size is chunk_size * n_threads, and the
     * measured head fill tracks that exactly: 0.051 -> 0.099 -> 0.199 s across
     * -t 16 -> 32 -> 64, doubling with every rung. The absolute form is flat at
     * 0.081 -> 0.087 -> 0.095 s. Extending the same arithmetic, -t 128 would open
     * a 1280 Mbase cohort with a 76 Mbase slice and ~0.37 s of wholly unhidden
     * fill. Fill and overhead are both absolute costs, so nothing about the right
     * first slice scales with the cohort; the fractional form only looked free
     * because it was never measured above -t 64.
     *
     * The honest cost of pinning it: at -t 64 the absolute slice needs one extra
     * ramp slice (7 vs 6), and that +0.068 s of kt_for overhead eats most of the
     * 0.104 s of head fill it saves. That trade gets better with -t, since fill
     * would keep doubling while the per-slice cost does not.
     *
     * Deriving the ratio at run time from the ramp's own slices was implemented
     * and rejected. Beyond a sign error, it is not robust: the estimate must come
     * from the small early slices, which under-report compute throughput because
     * fixed kt_for costs dominate, and its outcome at -t 64 flips sign on whether
     * step 1 is one or two slices behind step 0 -- a scheduling artifact, not
     * something a policy can pin. A fixed pair is deterministic and measured
     * better. */
    double       cohort_ramp_ratio         = cohort_ramp_ratio_default;
    int64_t      cohort_ramp_first         = cohort_ramp_first_default;

    mem_opt_t    *opt, opt0;
    mem_pestat_t  pes[4];
    /* -I and --insert-size-file both set pes; which ones were given, so that
     * passing both is refused whatever their order. */
    bool          insert_size_I_given = false;
    const char   *insert_size_file = NULL;
    const char   *insert_size_file_mode = "";   /* its `mode` value (the file requires one) */
    /* Every --insert-size-file read, not only the one used, so the -o check
     * below protects each. */
    std::vector<const char *> insert_size_files_read;
    ktp_aux_t     aux;
    bool          is_o       = 0;
    const char   *fastq_list_path = NULL;   /* --fastq-list */
    const char   *out_path   = NULL;   /* -o/-f path; opened lazily so --bam can claim it */
    bool          out_opened = false;  /* true iff aux.fp is a real fopen()'d FILE* we own */
    uint8_t      *ref_string;

    memset(&aux, 0, sizeof(ktp_aux_t));
    memset(pes, 0, 4 * sizeof(mem_pestat_t));
    for (i = 0; i < 4; ++i) pes[i].failed = 1;

    // opterr = 0;
    aux.fp = stdout;
    aux.base_opt = opt = mem_opt_init();
    memset(&opt0, 0, sizeof(mem_opt_t));
    meth_cli_t meth_cli;
    memset(&meth_cli, 0, sizeof(meth_cli));
    meth_cli.mapq_supported = 1; // mem implements --meth-mapq (METH_LONG_OPTION_MAPQ below)

    /* Parse input arguments */
    // comment: added option '5' in the list
    //
    // Long-only options for bisulfite mode (bwa-mem3 meth fork):
    //   --meth              Enable inline bwameth-style c2t + post-processing. Output
    //                       container is --bam's job, same as without --meth.
    //                       Expects a reference built with `bwa-mem3 index --meth`.
    //   --set-as-failed f|r Flag alignments to this strand as QC-fail (0x200)
    //   --chimera-qc        Enable the bwameth.py-style longest-M <44% chimera heuristic
    //                       (off by default; not part of Bismark)
    enum {
        OPT_BAM = 1000,
        OPT_BAM_THREADS,
        OPT_SUPP_REP_HARD_CAP,
        OPT_PROPER_PAIR_FROM_EMITTED,
        OPT_TIE_BREAK,
        OPT_ALT_PROJECT,
        OPT_ALT_PROJECT_MIN_GAP,
        OPT_ALT_PROJECT_EXCLUDE_BED,
        OPT_MD,
        OPT_LEGACY_READER,
        OPT_MIN_EXT_LEN,
        OPT_MAX_EXTEND_CHAINS,
        OPT_SEED_ORDER,
        OPT_SMEM_DEDUP,
        OPT_FAST,
        OPT_HUGE_PAGES,
        OPT_COMPACT_OCC,
        OPT_LOW_MEMORY,
        OPT_SKIP_CONTAINED_EXT,   /* deprecated no-op (skipping is the default) */
        OPT_KEEP_CONTAINED_EXT,
        OPT_ADAPTIVE_BAND,
        OPT_NO_ADAPTIVE_BAND,
        OPT_NO_BAND_CERT,
        OPT_EXTEND_MATE_CONCORDANT,
        OPT_COMPAT,
        OPT_COMPAT_ALLOW_DIVERGENT,
        OPT_CHUNK_CAP,
        OPT_COHORT_SLICES,
        OPT_RESCUE_KMER,
        OPT_RESCUE_BAND,
        OPT_RESCUE_SKIP,
        OPT_MAX_RESCUE_WINDOW,
        OPT_COHORT_RAMP_RATIO,
        OPT_COHORT_RAMP_FIRST,
        OPT_HIC,
        OPT_EXTEND_TIE_FRAC,
        OPT_EXTEND_TIE_FLOOR,
        OPT_EXTEND_CSUB,
#ifdef STAGE_PROF
        OPT_PROFILE,
#endif
        OPT_DEDUP,
        OPT_DEDUP_READS,
        OPT_KS_DEDUP,
        OPT_INSERT_SIZE_FILE,
        OPT_FASTQ_LIST,
        OPT_HELP,
    };
    static struct option long_opts[] = {
        {"bam",                      optional_argument, 0, OPT_BAM},
        {"bam-threads",              required_argument, 0, OPT_BAM_THREADS},
        {"min-ext-len",              required_argument, 0, OPT_MIN_EXT_LEN},
        {"max-extend-chains",        required_argument, 0, OPT_MAX_EXTEND_CHAINS},
        {"smem-dedup",               no_argument,       0, OPT_SMEM_DEDUP},
        {"dedup",                    required_argument, 0, OPT_DEDUP},
        {"dedup-reads",              required_argument, 0, OPT_DEDUP_READS},
        {"ks-dedup",                 required_argument, 0, OPT_KS_DEDUP},
        {"fast",                     no_argument,       0, OPT_FAST},
        {"huge-pages",               no_argument,       0, OPT_HUGE_PAGES},
        {"compact-occ",              no_argument,       0, OPT_COMPACT_OCC},
        {"low-memory",               no_argument,       0, OPT_LOW_MEMORY},
        {"skip-contained-ext",       no_argument,       0, OPT_SKIP_CONTAINED_EXT},
        {"keep-contained-ext",       no_argument,       0, OPT_KEEP_CONTAINED_EXT},
        {"adaptive-band",            no_argument,       0, OPT_ADAPTIVE_BAND},
        {"no-adaptive-band",         no_argument,       0, OPT_NO_ADAPTIVE_BAND},
        {"no-band-cert",             no_argument,       0, OPT_NO_BAND_CERT},
        {"extend-mate-concordant",   optional_argument, 0, OPT_EXTEND_MATE_CONCORDANT},
        {"chunk-cap",                required_argument, 0, OPT_CHUNK_CAP},
        {"cohort-slices",            required_argument, 0, OPT_COHORT_SLICES},
        {"rescue-kmer",              optional_argument, 0, OPT_RESCUE_KMER},
        {"rescue-band",              required_argument, 0, OPT_RESCUE_BAND},
        {"rescue-skip",              optional_argument, 0, OPT_RESCUE_SKIP},
        {"max-rescue-window",        required_argument, 0, OPT_MAX_RESCUE_WINDOW},
        {"cohort-ramp-ratio",        required_argument, 0, OPT_COHORT_RAMP_RATIO},
        {"cohort-ramp-first",        required_argument, 0, OPT_COHORT_RAMP_FIRST},
        {"extend-tie-frac",          required_argument, 0, OPT_EXTEND_TIE_FRAC},
        {"extend-tie-floor",         required_argument, 0, OPT_EXTEND_TIE_FLOOR},
        {"extend-csub",              no_argument,       0, OPT_EXTEND_CSUB},
        METH_LONG_OPTIONS_SHARED
        METH_LONG_OPTION_MAPQ
        METH_LONG_OPTIONS_MEM_ONLY
        {"supp-rep-hard-cap",        required_argument, 0, OPT_SUPP_REP_HARD_CAP},
        {"proper-pair-from-emitted", no_argument,       0, OPT_PROPER_PAIR_FROM_EMITTED},
        {"tie-break",                required_argument, 0, OPT_TIE_BREAK},
        {"alt-project",              required_argument, 0, OPT_ALT_PROJECT},
        {"alt-project-min-gap",      required_argument, 0, OPT_ALT_PROJECT_MIN_GAP},
        {"alt-project-exclude-bed",  required_argument, 0, OPT_ALT_PROJECT_EXCLUDE_BED},
        {"md",                       required_argument, 0, OPT_MD},
        {"seed-order",               required_argument, 0, OPT_SEED_ORDER},
        {"compat",                   required_argument, 0, OPT_COMPAT},
        {"compat-allow-divergent",   no_argument,       0, OPT_COMPAT_ALLOW_DIVERGENT},
        {"legacy-reader",            no_argument,       0, OPT_LEGACY_READER},
        {"fastq-list",               required_argument, 0, OPT_FASTQ_LIST},
        {"hic",                      no_argument,       0, OPT_HIC},
        {"insert-size-file",         required_argument, 0, OPT_INSERT_SIZE_FILE},
#ifdef STAGE_PROF
        {"profile",                  required_argument, 0, OPT_PROFILE},
#endif
        {"help",                     no_argument,       0, OPT_HELP},
        {0, 0, 0, 0}
    };
#ifdef STAGE_PROF
    const char *profile_path = NULL;   /* --profile <path>: stage_prof TSV output */
#endif
    const char *dedup_mode_arg = NULL; /* --dedup <off|on|auto>; resolved via mem_dedup_configure after getopt */
    const char *dedup_reads_mode_arg = NULL; /* --dedup-reads <off|on|auto>; resolved via mem_dedup_reads_configure after getopt */
    const char *ks_dedup_mode_arg = NULL; /* --ks-dedup <off|on|auto>; resolved via ks_dedup_configure after getopt */
    /* The mem_opt_* parses below exit through this on a rejection, as the
     * options with inline checks do. */
    const auto bad_num_opt = [&]() {
        free(opt);
        if (out_opened) fclose(aux.fp);
        return 1;
    };
    while ((c = getopt_long(argc, argv, "51qpaMCSPVYjuk:c:v:s:r:t:R:A:B:O:E:U:w:L:d:T:Q:D:m:I:N:W:x:G:h:y:K:X:H:o:f:z:",
                            long_opts, NULL)) >= 0)
    {
        if (c == 'k') {
            /* -k is the minimum seed length, and min_seed_len also gates mate
             * rescue (a hit is kept when its score reaches it). atoi() let 0,
             * negatives and garbage through: at -k 0 the rescue kept an empty
             * score-0 hit, which reached mem_reg2aln as a zero-length region
             * and aborted. Reject anything that is not a complete positive
             * integer. The upper bound is the rescue threshold's: -k times -A
             * travels in the low 16 bits of ksw's xtra word, so check
             * effective scoring holds the product to 0xffff, and nothing
             * above MEM_MIN_SEED_LEN_MAX (also 0xffff) passes at any -A. */
            int64_t v;
            if (parse_bounded_i64(optarg, 1, MEM_MIN_SEED_LEN_MAX, &v) != 0) {
                fprintf(stderr, "ERROR: -k minimum seed length must be a positive integer in 1..%d (got %s)\n",
                        MEM_MIN_SEED_LEN_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->min_seed_len = (int)v;
            opt0.min_seed_len = 1;
        }
        else if (c == OPT_MIN_EXT_LEN) {
            /* 0 is off. A negative was a silent no-op that --compat still
             * counted as the option being on. */
            if (mem_opt_count("--min-ext-len minimum extended seed length", optarg, &opt->min_ext_len) != 0)
                return bad_num_opt();
            opt0.min_ext_len = 1;
        }
        else if (c == OPT_MAX_EXTEND_CHAINS) {
            /* 0 is off. A negative was the same as off, but --compat still
             * counted it as the option being on. */
            if (mem_opt_count("--max-extend-chains chain cap", optarg, &opt->max_extend_chains) != 0)
                return bad_num_opt();
            opt0.max_extend_chains = 1;
        }
        else if (c == OPT_EXTEND_TIE_FRAC) {
            /* Validated like the other numeric options rather than via a bare
             * atof, which maps unparseable text to 0 (= off, silently disabling
             * the gate) and accepts "nan"/"inf". The single !(d >= 0 && d <= 1)
             * test rejects NaN (which compares false to everything), +/-inf, and
             * any value outside [0,1] at once -- no <math.h> needed. The field
             * is a float, so a positive value that narrows to 0.0f (1e-300) is
             * refused too: like an underflowing 1e-400, it would read as off. */
            double d = 0.0;
            if (parse_full_double(optarg, &d, false) != 0 || !(d >= 0.0 && d <= 1.0) ||
                (d > 0.0 && (float)d == 0.0f)) {
                fprintf(stderr, "ERROR: --extend-tie-frac requires a number in "
                                "0..1 (0 = off), got '%s'\n", optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->extend_tie_frac = (float)d; opt0.extend_tie_frac = 1;
        }
        else if (c == OPT_EXTEND_CSUB) opt->extend_csub = 1;
        else if (c == OPT_EXTEND_TIE_FLOOR) {
            /* Validated like --extend-tie-frac above: a bare atoi accepted
             * unparseable text and negatives, both of which the consumer then
             * treats as "no floor" -- so a typo silently ran the un-floored gate. */
            int64_t v = 0;
            if (parse_bounded_i64(optarg, 0, INT_MAX, &v) != 0) {
                fprintf(stderr, "ERROR: --extend-tie-floor requires an integer in "
                                "0..%d (0 = no floor), got '%s'\n", INT_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->extend_tie_floor = (int)v; opt0.extend_tie_floor = 1;
        }
        else if (c == '1') no_mt_io = 1;
        else if (c == 'x') mode = optarg;
        else if (c == 'w') {
            /* -w is the extension band width. atoi() accepted a negative band,
             * which turns cal_max_gap's `opt->w << 1` cap negative: -w -1
             * inverts the reference window and aborts in the fetch's range
             * assert, and -w -50 on 100 bp reads lets the banded kernels store
             * past the rows they own (a silent heap overrun that still exits
             * 0). The widest w-scaled int is `opt->w << 2` (mem_patch_reg and
             * the global-alignment widening loop), defined up to INT_MAX >> 2,
             * so that is the top of the range. -w 0 is a valid zero band. */
            int64_t v;
            if (parse_bounded_i64(optarg, 0, INT_MAX >> 2, &v) != 0) {
                fprintf(stderr, "ERROR: -w band width must be an integer in 0..%d (got %s)\n",
                        INT_MAX >> 2, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->w = (int)v;
            opt0.w = 1;
        }
        else if (c == 'A') {
            /* The match score is stored in int8_t by bwa_fill_scmat, the kswv
             * constructor and the --meth matrices, so a larger value wraps: -A 128
             * becomes -128, and -A 256 becomes 0, which zeroes kswv's maximum
             * substitution score and its score2 window divides by it. A zero or
             * negative -A is refused too: no alignment can score above zero, so
             * kswv's score2 window divides by a zero maximum (SIGFPE on x86), and
             * the mapping-quality formula (raw_mapq) divides by the match score,
             * so a zero -A takes the int conversion of an infinity, which is
             * undefined and differs by architecture. The bound also keeps
             * update_a()'s scaled defaults inside int and their signs unchanged. */
            int64_t v;
            if (parse_bounded_i64(optarg, 1, INT8_MAX, &v) != 0) {
                fprintf(stderr, "ERROR: -A match score must be an integer in 1..%d (got %s): "
                                "a score of 0 or less leaves nothing to align, and the alignment "
                                "kernels store it in 8 bits\n",
                        INT8_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->a = (int)v;
            opt0.a = 1;
        }
        else if (c == 'B') {
            /* atoi() maps garbage to 0 and wraps out-of-range tokens; take a
             * complete int here. The 8-bit range is checked on the effective
             * value (check_effective_scoring), because -A scales the default. */
            int64_t v;
            if (parse_bounded_i64(optarg, INT_MIN, INT_MAX, &v) != 0) {
                fprintf(stderr, "ERROR: -B mismatch penalty must be an integer (got %s)\n", optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->b = (int)v;
            opt0.b = 1;
        }
        else if (c == 'T') {
            /* atoi() maps garbage to 0 and wraps out-of-range tokens; take a
             * complete int here. A negative threshold is valid (it disables
             * the output filter), so the full int range is accepted. */
            int64_t v;
            if (parse_bounded_i64(optarg, INT_MIN, INT_MAX, &v) != 0) {
                fprintf(stderr, "ERROR: -T minimum score to output must be an integer in %d..%d (got %s)\n",
                        INT_MIN, INT_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->T = (int)v;
            opt0.T = 1;
        }
        else if (c == 'U') {
            /* Paired-end scoring computes `score - pen_unpaired`
             * (bwamem_pair.cpp), which overflows for a penalty near INT_MIN, and a
             * negative penalty rewards leaving a pair unpaired. */
            int64_t v;
            if (parse_bounded_i64(optarg, 0, INT_MAX, &v) != 0) {
                fprintf(stderr, "ERROR: -U unpaired penalty must be a non-negative integer in 0..%d (got %s)\n",
                        INT_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->pen_unpaired = (int)v;
            opt0.pen_unpaired = 1;
        }
        else if (c == 't') {
            /* atoi() silently maps unparseable input to 0 and ignores
             * trailing garbage (e.g. "-t nope" -> 0, "-t 300oops" -> 300), so
             * a typo would read as a valid-looking thread count with no
             * diagnostic. Reject anything that is not a complete integer; a
             * parseable value that is <= 0 still floors to 1 as before (not
             * an error -- "at least one thread" is the existing contract),
             * and a value above MAX_THREADS is still clamped, with its own
             * warning, after getopt below. */
            int64_t v;
            if (parse_bounded_i64(optarg, INT_MIN, INT_MAX, &v) != 0) {
                fprintf(stderr, "ERROR: -t requires an integer thread count, got '%s'\n", optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->n_threads = (int)(v > 1 ? v : 1);
        }
        else if (c == 'o' || c == 'f')
        {
            /* Capture the path; defer opening until after --bam is parsed so
             * BAM mode can hand the path to htslib instead of truncating it
             * here as a SAM-text FILE*. `-o -` is stdout in every output
             * format (#1010), so it is recorded as no -o at all; both are set
             * on every occurrence, so the last -o wins. */
            is_o = strcmp(optarg, "-") != 0;
            out_path = is_o ? optarg : NULL;
        }
        else if (c == 'P') opt->flag |= MEM_F_NOPAIRING;
        else if (c == 'a') opt->flag |= MEM_F_ALL;
        else if (c == 'p') opt->flag |= MEM_F_PE | MEM_F_SMARTPE;
        else if (c == 'M') opt->flag |= MEM_F_NO_MULTI;
        else if (c == 'S') opt->flag |= MEM_F_NO_RESCUE;
        else if (c == 'Y') opt->flag |= MEM_F_SOFTCLIP;
        else if (c == 'V') opt->flag |= MEM_F_REF_HDR;
        else if (c == '5') opt->flag |= MEM_F_PRIMARY5 | MEM_F_KEEP_SUPP_MAPQ; // always apply MEM_F_KEEP_SUPP_MAPQ with -5
        /* --hic: exactly -5SP, no more. Set here rather than deferred like
         * --fast because there is no opt0 interaction to resolve -- these are
         * plain flag bits, so ORing them at parse time composes with -5/-S/-P
         * in any order, and `--hic -P` stays idempotent.
         *
         * -S is the letter that matters and the one a reader is least likely
         * to infer: mate rescue runs BEFORE the pairing bail-out in mem_sam_pe
         * (bwamem_pair.cpp -- the MEM_F_NO_RESCUE block precedes the
         * MEM_F_NOPAIRING goto), so -P alone skips pairing while leaving the
         * full rescue SW in place. Note minibwa gates rescue inside pairing
         * instead, so its --hic is -5P; the flag letters differ but the
         * intended behavior is the same, which is the point of the alias. */
        else if (c == OPT_HIC) opt->flag |= MEM_F_PRIMARY5 | MEM_F_KEEP_SUPP_MAPQ | MEM_F_NO_RESCUE | MEM_F_NOPAIRING;
        else if (c == 'q') opt->flag |= MEM_F_KEEP_SUPP_MAPQ;
        else if (c == 'u') opt->flag |= MEM_F_XB;
        else if (c == 'c') {
            /* -c is the seed max-occurrence cap. atoi() silently maps garbage
             * and non-positive input to 0/negative, but max_occ is a divisor in
             * the SA-resolve step math (`p->s / opt->max_occ`, both here in the
             * consumer loop and in FMI_search::get_sa_entries_prefetch), so a 0
             * is a hard divide-by-zero and a negative value silently yields no
             * seeds. Reject anything that is not a complete positive integer at
             * the parser -- the single choke point that protects every consumer,
             * shipped SA_COMPRESSION build or not. */
            int64_t v;
            if (parse_bounded_i64(optarg, 1, INT_MAX, &v) != 0) {
                fprintf(stderr, "ERROR: -c max occurrences must be a positive integer in 1..%d (got %s)\n",
                        INT_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->max_occ = (int)v;
            opt0.max_occ = 1;
        }
        else if (c == 'd') {
            /* The 8-bit banded extension asserts zdrop >= 0 (bandedSWA.cpp), live
             * in every build, so a negative -d aborts the run. */
            int64_t v;
            if (parse_bounded_i64(optarg, 0, INT_MAX, &v) != 0) {
                fprintf(stderr, "ERROR: -d z-drop must be a non-negative integer in 0..%d (got %s)\n",
                        INT_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->zdrop = (int)v;
            opt0.zdrop = 1;
        }
        else if (c == 'v') {
            /* Levels are compared with >=, so 0 is the quietest and every
             * level from 4 up is debugging: 0..INT_MAX keeps every level that
             * means something, and a negative was the same as 0. */
            if (mem_opt_count("-v verbose level", optarg, &bwa_verbose) != 0)
                return bad_num_opt();
        }
        else if (c == 'j') ignore_alt = 1;
        else if (c == 'r') {
            if (mem_opt_ratio("-r re-seeding factor", optarg, MEM_SPLIT_FACTOR_MAX, &opt->split_factor) != 0)
                return bad_num_opt();
            opt0.split_factor = 1.;
        }
        else if (c == 'D') {
            if (mem_opt_ratio("-D chain drop fraction", optarg, FLT_MAX, &opt->drop_ratio) != 0)
                return bad_num_opt();
            opt0.drop_ratio = 1.;
        }
        else if (c == 'm') {
            if (mem_opt_count("-m mate rescue rounds", optarg, &opt->max_matesw) != 0)
                return bad_num_opt();
            opt0.max_matesw = 1;
        }
        else if (c == 's') {
            if (mem_opt_count("-s re-seeding occurrence limit", optarg, &opt->split_width) != 0)
                return bad_num_opt();
            opt0.split_width = 1;
        }
        else if (c == 'G') {
            if (mem_opt_count("-G maximum chain gap", optarg, &opt->max_chain_gap) != 0)
                return bad_num_opt();
            opt0.max_chain_gap = 1;
        }
        else if (c == 'N') {
            if (mem_opt_count("-N maximum chain extension", optarg, &opt->max_chain_extend) != 0)
                return bad_num_opt();
            opt0.max_chain_extend = 1;
        }
        else if (c == 'W') {
            if (mem_opt_count("-W minimum seeded bases", optarg, &opt->min_chain_weight) != 0)
                return bad_num_opt();
            opt0.min_chain_weight = 1;
        }
        else if (c == 'y') {
            /* max_mem_intv is 64-bit, but the third seeding round reads it as
             * int32_t (min_intv_ar and the lockstep hint's max_intv in
             * bwamem.cpp), so a larger value wrapped: -y 4294967316 ran as
             * -y 20 and -y 2147483648 as -y 0. */
            static_assert(INT_MAX == INT32_MAX, "-y is held to INT_MAX for its int32_t reader");
            int intv = 0;
            if (mem_opt_count("-y third-round seed occurrence", optarg, &intv) != 0)
                return bad_num_opt();
            opt->max_mem_intv = (uint64_t)intv, opt0.max_mem_intv = 1;
        }
        else if (c == 'C') aux.copy_comment = 1;
        else if (c == 'K') {
            /* 0 keeps the automatic batch size, as a negative did. */
            if (mem_opt_count("-K batch size", optarg, &fixed_chunk_size) != 0)
                return bad_num_opt();
        }
        else if (c == 'X') {
            if (mem_opt_ratio("-X mask level", optarg, FLT_MAX, &opt->mask_level) != 0)
                return bad_num_opt();
        }
        else if (c == 'h')
        {
            if (mem_opt_count_pair("-h XA hit limit", optarg, INT_MAX, &opt->max_XA_hits, &opt->max_XA_hits_alt) != 0)
                return bad_num_opt();
            opt0.max_XA_hits = opt0.max_XA_hits_alt = 1;
        }
        else if (c == 'z') {
            if (mem_opt_ratio("-z XA score fraction", optarg, FLT_MAX, &opt->XA_drop_ratio) != 0)
                return bad_num_opt();
        }
        else if (c == 'Q')
        {
            int len = 0;   /* an integer, stored in a float field */
            if (mem_opt_count("-Q MAPQ coefficient length", optarg, &len) != 0)
                return bad_num_opt();
            opt0.mapQ_coef_len = 1;
            opt->mapQ_coef_len = len;
            opt->mapQ_coef_fac = opt->mapQ_coef_len > 0? log(opt->mapQ_coef_len) : 0;
        }
        else if (c == 'O')
        {
            // A negative gap open makes opening a gap cheaper than extending one
            // (o + e < e). The SIMD Smith-Waterman kernels assume it is not:
            // kswv (mate rescue) returns scores, ends and suboptimal scores that
            // differ from the exact affine-gap DP there, and the striped
            // ksw_u8/ksw_i16 return differing scores on some of the same inputs.
            // So reject it rather than align inexactly.
            // Upstream bwa/bwa-mem2 accept it and return those inexact results.
            // Parse as -E does: each value as a long, the whole token consumed
            // (the old parser silently dropped a non-digit second value, so
            // -O 8,-1 ran with an insertion open of 8), no ERANGE, and at most
            // INT_MAX before narrowing. Zero stays valid, so a first value with
            // no digits ("" or ",1"), which strtol() also returns as 0, is
            // rejected on the parse itself rather than on its value. A '.' is
            // not a separator here or in -E (mem_opt_pair_sep), so -O 6.5 is
            // refused as a fraction rather than run as 6,5.
            opt0.o_del = opt0.o_ins = 1;
            errno = 0;
            long o_del_val = strtol(optarg, &p, 10);
            int o_no_digits = (p == optarg);
            int o_range = (errno == ERANGE);
            long o_ins_val = o_del_val;
            if (mem_opt_pair_sep(*p) && (isdigit(p[1]) || p[1] == '-')) {
                errno = 0;
                o_ins_val = strtol(p + 1, &p, 10);
                o_range = o_range || (errno == ERANGE);
            }
            if (o_no_digits || o_range || *p != 0 || o_del_val < 0 || o_del_val > INT_MAX ||
                o_ins_val < 0 || o_ins_val > INT_MAX) {
                fprintf(stderr, "ERROR: -O gap-open penalty must be a non-negative integer in 0..%d (got %s)\n",
                        INT_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->o_del = (int)o_del_val;
            opt->o_ins = (int)o_ins_val;
        }
        else if (c == 'E')
        {
            // strtol()'s result is narrowed straight into the int e_del/e_ins
            // fields, so an out-of-range token (e.g. -E 4294967297) can wrap to
            // a positive in-range int, pass the >= 1 check, and apply a
            // gap-extension penalty different from the one requested. e_del also
            // feeds cal_max_gap's divide, so a zero (or a value that wraps to
            // zero) is arch-divergent UB, not just a surprising number. Parse
            // each value as a long and reject ERANGE or anything outside
            // 1..INT_MAX before narrowing.
            opt0.e_del = opt0.e_ins = 1;
            errno = 0;
            long e_del_val = strtol(optarg, &p, 10);
            int e_range = (errno == ERANGE);
            long e_ins_val = e_del_val;
            if (mem_opt_pair_sep(*p) && isdigit(p[1])) {
                errno = 0;
                e_ins_val = strtol(p + 1, &p, 10);
                e_range = e_range || (errno == ERANGE);
            }
            // *p != 0 rejects a partial parse (trailing garbage, e.g. -E 5abc or
            // -E 5,3x): the valid prefix must not be applied while the remainder
            // is silently dropped.
            if (e_range || *p != 0 || e_del_val < 1 || e_del_val > INT_MAX ||
                e_ins_val < 1 || e_ins_val > INT_MAX) {
                fprintf(stderr, "ERROR: -E gap-extension penalty must be a positive integer in 1..%d (got %s)\n",
                        INT_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->e_del = (int)e_del_val;
            opt->e_ins = (int)e_ins_val;
        }
        else if (c == 'L')
        {
            if (mem_opt_count_pair("-L clipping penalty", optarg, MEM_PEN_CLIP_MAX, &opt->pen_clip5, &opt->pen_clip3) != 0) {
                /* A negative -L takes the clip decision -L 0 takes (an end-to-end score never
                 * exceeds the best local one) and only narrows the extension band at the read
                 * ends, which drops indels there; point at the value that asks for no penalty.
                 * A value is negative when a '-' before a digit starts it or follows the
                 * separator (an exponent's '-', as in 1e-5, follows a letter). */
                const char *v0 = optarg + strspn(optarg, " \t\n\v\f\r");
                for (const char *p = v0; (p = strchr(p, '-')) != NULL; ++p)
                    if (isdigit((unsigned char)p[1]) && (p == v0 || ispunct((unsigned char)p[-1]))) {
                        fprintf(stderr, "ERROR: a negative -L clips no more than -L 0 and only narrows the extension band at the read ends; use -L 0\n");
                        break;
                    }
                return bad_num_opt();
            }
            opt0.pen_clip5 = opt0.pen_clip3 = 1;
        }
        else if (c == 'R')
        {
            if ((rg_line = mem_opt_set_rg(opt, optarg)) == 0) {
                free(opt);
                if (out_opened)
                    fclose(aux.fp);
                return 1;
            }
        }
        else if (c == 'H')
        {
            if (optarg[0] != '@')
            {
                FILE *fp;
                struct stat hst;
                if ((fp = fopen(optarg, "r")) != 0 && fstat(fileno(fp), &hst) == 0
                    && S_ISDIR(hst.st_mode))
                {
                    // fopen succeeds on a directory and only the first read
                    // fails; report it here, naming the path, rather than as
                    // a read error from bwa_insert_header_file.
                    fclose(fp);
                    fp = 0;
                    errno = EISDIR;
                }
                if (fp != 0)
                {
                    hdr_line = bwa_insert_header_file(fp, hdr_line);
                    fclose(fp);
                }
                else
                {
                    fprintf(stderr, "[E::%s] -H %s: cannot open: %s\n", __func__, optarg, strerror(errno));
                    free(opt);
                    return 1;
                }
            } else hdr_line = bwa_insert_header(optarg, hdr_line);
        }
        else if (c == OPT_BAM) {
            opt->bam_mode = 1;
            opt->bam_level = 0;
            if (optarg != NULL && optarg[0] != '\0') {
                /* A complete integer, so --bam=3x is refused rather than read
                 * as 3. An empty --bam= stays the bare form. */
                int64_t lvl = -1;
                if (parse_bounded_i64(optarg, 0, 9, &lvl) != 0) {
                    fprintf(stderr, "ERROR: --bam level must be 0..9 (got '%s')\n", optarg);
                    return bad_num_opt();
                }
                opt->bam_level = (int)lvl;
                /* The compressed-BAM warning is emitted once after parsing,
                 * from the resolved bam_level -- see below. Warning here would
                 * fire per occurrence and would warn for a level a later
                 * --bam=0 goes on to override. */
            }
        }
        else if (c == OPT_BAM_THREADS) {
            /* Extra BGZF compression threads for the --bam writer. 0 keeps the
             * serial-on-writer-thread behaviour; N>0 attaches an htslib thread
             * pool. Byte-identical either way (ordered tpool). Range-validated
             * via the shared parser (repo convention for numeric options) so a
             * malformed value errors rather than silently falling back to 0;
             * accepted range is [0, MAX_THREADS] (the same ceiling -t honours)
             * and an out-of-range value is rejected, not clamped. */
            int64_t bt = 0;
            if (parse_bounded_i64(optarg, 0, MAX_THREADS, &bt) != 0) {
                fprintf(stderr, "ERROR: --bam-threads must be an integer in [0, %d] (got '%s')\n",
                        MAX_THREADS, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->bam_threads = (int)bt;
        }
#ifdef STAGE_PROF
        else if (c == OPT_PROFILE) {
            profile_path = optarg;
        }
#endif
        else if (meth_opts_parse(c, optarg, opt, &meth_cli)) {
            /* The --meth family: parsed and range-checked in meth_opts.cpp. */
        }
        else if (c == OPT_SUPP_REP_HARD_CAP) {
            char *end = NULL;
            errno = 0;
            long v = strtol(optarg, &end, 10);
            if (end == optarg || end == NULL || *end != '\0' ||
                errno == ERANGE || v < 0 || v > INT_MAX) {
                fprintf(stderr, "ERROR: --supp-rep-hard-cap requires a non-negative integer\n");
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->supp_rep_hard_cap = (int)v;
        }
        else if (c == OPT_LEGACY_READER) aux.legacy_reader = 1;
        else if (c == OPT_COMPAT_ALLOW_DIVERGENT) allow_divergent = 1;
        else if (c == OPT_MD) {
            if (strcmp(optarg, "full") == 0) opt->md_mode = MEM_MD_FULL;
            else if (strcmp(optarg, "short") == 0) opt->md_mode = MEM_MD_SHORT;
            else if (strcmp(optarg, "none") == 0) opt->md_mode = MEM_MD_NONE;
            else {
                fprintf(stderr, "[E::%s] unknown --md '%s' (full|short|none)\n", __func__, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
        }
        else if (c == OPT_SEED_ORDER) {
            opt->seed_emit_order = seed_order_from_str(optarg);
            if ((int)opt->seed_emit_order < 0) {
                fprintf(stderr, "[E::%s] unknown --seed-order '%s' (off|local-longest; "
                        "see docs for advanced modes)\n", __func__, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
        }
        else if (c == OPT_COMPAT) {
            const compat_target_t *t = compat_target_from_name(optarg);
            if (t == NULL) {
                fprintf(stderr, "[E::%s] unknown --compat target '%s' (%s)\n",
                        __func__, optarg, compat_target_selectable_list());
                /* --compat takes a required argument, so a bare `--compat`
                 * silently swallows the next token -- usually the index
                 * prefix. Recognize that shape and say so, rather than leaving
                 * the user staring at their own reference path being called a
                 * compat target. */
                if (access(optarg, R_OK) == 0)
                    fprintf(stderr, "[E::%s] ('%s' is an existing file -- "
                            "--compat requires a target, e.g. --compat=bwa-mem2)\n",
                            __func__, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            /* A recognized-but-unavailable target gets its own diagnostic:
             * "unknown target" would be a lie, and a user asking for bwa-mem
             * deserves the real reason rather than a shrug. The reason travels
             * with the table row, not with this parser. */
            if (t->unavailable_reason != NULL) {
                fprintf(stderr,
                        "[E::%s] compat target '%s' is recognized but not yet selectable: "
                        "%s. Supported: %s\n",
                        __func__, t->name, t->unavailable_reason,
                        compat_target_selectable_list());
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->compat = t;
        }
        else if (c == OPT_SMEM_DEDUP) opt->smem_dedup = 1;
        else if (c == OPT_DEDUP) {
            /* Reject an explicit-but-empty CLI value (`--dedup=` / `--dedup ''`):
             * mem_dedup_configure() treats an empty mode_arg as "no CLI value" and
             * falls back to BWAMEM3_DEDUP, so without this guard a malformed flag
             * would silently inherit the env instead of being fatal. */
            if (!*optarg) {
                fprintf(stderr, "ERROR: --dedup: expected off|on|auto, got empty value\n");
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            dedup_mode_arg = optarg;
        }
        else if (c == OPT_DEDUP_READS) {
            /* Reject an explicit-but-empty CLI value, same as --dedup: an empty
             * mode_arg reads as "no CLI value" in mem_dedup_reads_configure() and
             * would silently inherit BWAMEM3_DEDUP_READS instead of being fatal. */
            if (!*optarg) {
                fprintf(stderr, "ERROR: --dedup-reads: expected off|on|auto, got empty value\n");
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            dedup_reads_mode_arg = optarg;
        }
        else if (c == OPT_KS_DEDUP) {
            /* Reject an explicit-but-empty CLI value, same as --dedup: an empty
             * mode_arg reads as "no CLI value" in ks_dedup_configure() and would
             * silently inherit BWA3_KS_DEDUP instead of being fatal. */
            if (!*optarg) {
                fprintf(stderr, "ERROR: --ks-dedup: expected off|on|auto, got empty value\n");
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            ks_dedup_mode_arg = optarg;
        }
        else if (c == OPT_FAST) fast = 1;
        else if (c == OPT_HUGE_PAGES) want_huge_pages = 1;
        else if (c == OPT_COMPACT_OCC) want_compact_occ = 1;
        else if (c == OPT_LOW_MEMORY) want_low_memory = 1;
        else if (c == OPT_PROPER_PAIR_FROM_EMITTED) opt->proper_pair_from_emitted = 1;
        else if (c == OPT_ALT_PROJECT) {
            /* keep-alt: lifted hits move, unliftable ALT hits stay on their ALT;
             * primary: those are dropped, so the output names no ALT contig. */
            if (alt_project) {
                fprintf(stderr, "[E::%s] --alt-project may be supplied only once\n", __func__);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            if (strcmp(optarg, "keep-alt") == 0) alt_project = 1;
            else if (strcmp(optarg, "primary") == 0) alt_project = 2;
            else {
                fprintf(stderr, "[E::%s] --alt-project takes a mode, keep-alt or primary "
                        "(got '%s'; e.g. --alt-project keep-alt <idxbase> <reads>)\n", __func__, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
        }
        else if (c == OPT_ALT_PROJECT_EXCLUDE_BED) {
            if (alt_project_exclude_bed) {
                fprintf(stderr, "[E::%s] --alt-project-exclude-bed may be supplied only once\n", __func__);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            if (!*optarg || strcmp(optarg, "-") == 0) {
                fprintf(stderr, "[E::%s] --alt-project-exclude-bed requires a named BED file (not stdin)\n", __func__);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            alt_project_exclude_bed = optarg;
        }
        else if (c == OPT_ALT_PROJECT_MIN_GAP) {
            int64_t gap;
            if (parse_bounded_i64(optarg, 0, INT_MAX, &gap) != 0) {
                fprintf(stderr, "[E::%s] --alt-project-min-gap expects an integer in [0, %d]\n", __func__, INT_MAX);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->alt_project_min_gap = (int) gap;
            alt_project_gap_set = true;
        }
        else if (c == OPT_TIE_BREAK) {
            if (strcmp(optarg, "index") == 0) opt->tie_break_mode = MEM_TIE_BREAK_INDEX;
            else if (strcmp(optarg, "name") == 0) opt->tie_break_mode = MEM_TIE_BREAK_NAME;
            else {
                fprintf(stderr, "[E::%s] unknown --tie-break '%s' (index|name)\n", __func__, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
        }
        else if (c == OPT_RESCUE_KMER) {
            /* Validated rather than atoi'd for the same reason as --chunk-cap
             * below: atoi maps every unparseable value to 0, and 0 here means
             * "off" -- so `--rescue-kmer=x` would silently disable the option it
             * was meant to configure. K above the uint32 code
             * width is rejected rather than clamped so `--rescue-kmer=20` cannot
             * masquerade as a distinct setting from K=16. */
            int64_t k = MEM_RESCUE_KMER_DEFAULT;   /* bare --rescue-kmer */
            if (optarg && parse_bounded_i64(optarg, 0, MEM_RESCUE_KMER_MAX, &k) != 0) {
                fprintf(stderr, "ERROR: --rescue-kmer requires an integer in "
                                "0..%d (0 = off), got '%s'\n",
                        MEM_RESCUE_KMER_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->rescue_kmer = (int)k;
            opt0.rescue_kmer = 1;
        }
        else if (c == OPT_RESCUE_BAND) {
            /* Validated like --rescue-kmer above. A bare atoi accepted both
             * unparseable text and negatives, and the kernel's `band > 0 ? band
             * : 50` guard then turned either into the default -- so a typo read
             * as a deliberate band width but silently ran the default one. */
            int64_t band = 0;
            if (parse_bounded_i64(optarg, 1, MEM_RESCUE_BAND_MAX, &band) != 0) {
                fprintf(stderr, "ERROR: --rescue-band requires an integer in "
                                "1..%d bp, got '%s'\n",
                        MEM_RESCUE_BAND_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->rescue_band = (int)band;
            opt0.rescue_band = 1;
        }
        else if (c == OPT_RESCUE_SKIP) {
            /* Optional true|false, mirroring --rescue-kmer[=K]: bare = true (the
             * historical no-argument switch), =false is the explicit opt-out.
             * Today the default is already off and --fast does not enable this,
             * so =false is only load-bearing once a preset turns rescue-skip on
             * -- but it completes the interface and is the escape hatch a future
             * --fast promotion would require, so it is worth having now.
             * Validated AFTER getopt (below), not here: enabling it needs a
             * non-zero rescue_kmer, but --rescue-kmer may not be parsed yet, so
             * an inline check would make the diagnostic depend on flag order.
             * (=false never needs rescue_kmer, and the post-getopt check is
             * guarded on rescue_skip being set.) */
            int v = 1;   /* bare --rescue-skip enables */
            if (optarg) {
                if      (!strcmp(optarg, "true"))  v = 1;
                else if (!strcmp(optarg, "false")) v = 0;
                else {
                    fprintf(stderr, "ERROR: --rescue-skip accepts true|false "
                                    "(bare = true), got '%s'\n", optarg);
                    free(opt);
                    if (out_opened) fclose(aux.fp);
                    return 1;
                }
            }
            opt->rescue_skip = v;
            opt0.rescue_skip = 1;
        }
        else if (c == OPT_MAX_RESCUE_WINDOW) {
            /* Validated like --rescue-band: an atoi would read a typo or a negative as 0, which
             * here means "no cap", so a run meant to drop long rescue windows would silently drop
             * none. 0 is accepted as the explicit off. */
            int64_t w = 0;
            if (parse_bounded_i64(optarg, 0, MEM_MAX_RESCUE_WINDOW_MAX, &w) != 0) {
                fprintf(stderr, "ERROR: --max-rescue-window requires an integer in "
                                "0..%d bp (0 = no cap), got '%s'\n",
                        MEM_MAX_RESCUE_WINDOW_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            opt->max_rescue_window = (int)w;
        }
        else if (c == OPT_CHUNK_CAP) {
            /* Validated the same way as --supp-rep-hard-cap below rather than via
             * a bare atoll, which maps every unparseable value to 0 -- and 0 here
             * means "no cap". A typo would therefore silently change the batch
             * size, which is the exact class of invisible batching change this
             * option exists to make explicit. */
            if (parse_bounded_i64(optarg, 0, INT64_MAX, &chunk_cap) != 0) {
                fprintf(stderr, "ERROR: --chunk-cap requires a non-negative "
                                "integer number of bases (0 = off), got '%s'\n", optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            chunk_cap_set = 1;
        }
        else if (c == OPT_COHORT_SLICES) {
            /* Same validation as --chunk-cap above, for the same reason: a bare
             * atoll maps every unparseable value to 0, and 0 here means "no
             * slicing". `--cohort-slices 3x` would silently disable the feature
             * it was meant to configure. Capped at COHORT_SLICES_MAX because the
             * ramp shift is clamped there anyway, so a larger value is
             * indistinguishable from it and asking for it is a mistake worth
             * naming. */
            if (parse_bounded_i64(optarg, 0, COHORT_SLICES_MAX, &cohort_slices) != 0) {
                fprintf(stderr, "ERROR: --cohort-slices requires an integer in "
                                "0..%d (0 = off), got '%s'\n",
                        (int)COHORT_SLICES_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
        }
        else if (c == OPT_COHORT_RAMP_RATIO) {
            /* Validated like the two above. atof() maps anything unparseable to
             * 0.0, which the `ratio <= 1` guard below then reports as a ratio the
             * user never asked for and silently replaces with the default -- a
             * confusing way to learn you made a typo. Only PARSEABILITY is
             * enforced here; the `<= 1` range check stays where it is, because it
             * is shared with the env override and is a documented fallback rather
             * than an error. */
            if (parse_full_double(optarg, &cohort_ramp_ratio, false) != 0) {
                fprintf(stderr, "ERROR: --cohort-ramp-ratio requires a number, "
                                "got '%s'\n", optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
        }
        else if (c == OPT_COHORT_RAMP_FIRST) {
            /* Validated for the same reason, and this one is the sharpest of the
             * four: atoll("16M") is 16, which is > 0 and therefore accepted as a
             * SIXTEEN-BYTE first slice rather than 16 Mbases. That is a silent
             * ~million-fold error in the option this PR exists to introduce.
             * --chunk-cap already rejects '100M' for exactly this reason. */
            if (parse_bounded_i64(optarg, 0, INT64_MAX, &cohort_ramp_first) != 0) {
                fprintf(stderr, "ERROR: --cohort-ramp-first requires a "
                                "non-negative integer number of bases "
                                "(0 = fraction of the batch), got '%s'\n", optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
        }
        else if (c == OPT_SKIP_CONTAINED_EXT) {
            /* Deprecated, kept so existing command lines still parse. Contained-seed
             * skipping is the mem_opt_init default now, so this is a pure no-op apart
             * from the notice; --keep-contained-ext is the opt-out. */
            fprintf(stderr, "[W::%s] --skip-contained-ext is deprecated: contained-seed skipping "
                    "is now the default; pass --keep-contained-ext to opt out\n", __func__);
        }
        else if (c == OPT_KEEP_CONTAINED_EXT) opt->skip_contained_ext = 0;   /* reference extension
                                                               * path (no contained-seed deferral);
                                                               * byte-identical to the default, only
                                                               * slower. Escape hatch + bit-exact
                                                               * A/B vs older binaries. */
        else if (c == OPT_ADAPTIVE_BAND) { if (!no_adaptive_band) opt->band_start = ADAPTIVE_BAND_START; opt->band_cert = 0; }
        else if (c == OPT_NO_ADAPTIVE_BAND) { no_adaptive_band = 1; opt->band_start = 0; opt->band_cert = 0; }  /* disable adaptive
                                                               * banding entirely: aggressive band off
                                                               * AND certified band off -> exact
                                                               * full-width extension, by construction. */
        else if (c == OPT_NO_BAND_CERT) opt->band_cert = 0;   /* opt out of the certified adaptive
                                                               * band -> full-width exact ladder;
                                                               * output stays byte-identical, only
                                                               * slower. Escape hatch + test A/B. */
        else if (c == OPT_EXTEND_MATE_CONCORDANT) {
            /* bare flag = auto (-1, use the estimated insert-size high bound);
             * =INT = fixed window in bp; =0 = off. */
            if (optarg == NULL) {
                opt->mate_concordant_window = -1;
            } else {
                /* The window is in bp. A negative is refused: -1 is how the
                 * bare flag's auto is stored, and any other negative ran an
                 * auto window that ignored the -I insert-size bound. */
                if (mem_opt_count("--extend-mate-concordant window", optarg, &opt->mate_concordant_window) != 0)
                    return bad_num_opt();
            }
            opt0.mate_concordant_window = 1;
        }
        else if (c == OPT_FASTQ_LIST) {
            if (fastq_list_path != NULL) {
                fprintf(stderr, "ERROR: --fastq-list is given twice ('%s' and '%s'); put every row in one file\n",
                        fastq_list_path, optarg);
                free(opt);
                free(hdr_line);
                free(rg_line);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            fastq_list_path = optarg;
        }
        else if (c == OPT_HELP) {
            usage(opt);
            free(opt);
            free(hdr_line);
            free(rg_line);
            if (out_opened) fclose(aux.fp);
            return 0;
        }
        else if (c == OPT_INSERT_SIZE_FILE) {
            /* The distribution `bwa-mem3 pestat` wrote, all four orientations, used
             * for every batch in place of the per-batch estimate. Read and checked
             * here, before the index load. */
            char err[512];
            /* Given again, the last one wins, as a repeated -I does; say so,
             * since a file names a whole distribution. */
            if (insert_size_file != NULL)
                fprintf(stderr, "[W::%s] --insert-size-file given more than once; using the last, "
                                "%s, not %s\n", __func__, optarg, insert_size_file);
            if (pestat_read_file(optarg, pes, &insert_size_file_mode, err, sizeof(err)) != 0) {
                fprintf(stderr, "ERROR: --insert-size-file: %s\n", err);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            aux.pes0 = pes;
            insert_size_file = optarg;
            insert_size_files_read.push_back(optarg);
        }
        else if (c == 'I')
        {
            insert_size_I_given = true;
            aux.pes0 = pes;
            pes[1].failed = 0;
            pes[1].avg = strtod(optarg, &p);
            // strtod() returns 0 for a token with no digits, so a missing mean
            // (e.g. -I ,50) would run with a mean insert size of 0; require it.
            if (p == optarg) {
                fprintf(stderr, "ERROR: -I expects mean[,std[,max[,min]]] numeric values (got %s)\n", optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            pes[1].std = pes[1].avg * .1;
            if (*p != 0 && ispunct(*p) && isdigit(p[1]))
                pes[1].std = strtod(p+1, &p);
            // A non-finite mean (e.g. -I nan / -I inf) makes the (int) casts
            // below undefined and arch-divergent; reject it before any cast.
            if (!std::isfinite(pes[1].avg)) {
                fprintf(stderr, "ERROR: -I mean insert size must be a finite number (got %g)\n",
                        pes[1].avg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            // A zero/negative/NaN std makes mem_pair divide by zero -> NaN ->
            // pairing silently disabled; a non-finite std (e.g. -I 300,1e400)
            // makes the (int) casts below undefined. Reject either. (The divide
            // is also guarded defensively for the mem_pestat path.)
            if (!(pes[1].std > 0.) || !std::isfinite(pes[1].std)) {
                fprintf(stderr, "ERROR: -I standard deviation must be a positive number (got %g)\n",
                        pes[1].std);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            // A mean/std large enough to push a computed bound past the int
            // range makes the (int) casts UB (e.g. -I 3000000000 rounds to
            // ~4.2e9); reject before casting rather than truncating to a
            // garbage band.
            if (isize_I_bounds(pes[1].avg, pes[1].std, &pes[1].low, &pes[1].high) != 0) {
                fprintf(stderr, "ERROR: -I mean/std imply an insert-size bound outside %d..%d (got %s)\n",
                        INT_MIN, INT_MAX, optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            if (pes[1].low < 1) pes[1].low = 1;
            if (*p != 0 && ispunct(*p) && isdigit(p[1])) {
                double hi = strtod(p+1, &p);
                if (!std::isfinite(hi)) {
                    fprintf(stderr, "ERROR: -I insert-size max must be a finite number (got %g)\n", hi);
                    free(opt);
                    if (out_opened) fclose(aux.fp);
                    return 1;
                }
                if (isize_round_to_int(hi, &pes[1].high) != 0) {
                    fprintf(stderr, "ERROR: -I insert-size max must be in %d..%d (got %g)\n", INT_MIN, INT_MAX, hi);
                    free(opt);
                    if (out_opened) fclose(aux.fp);
                    return 1;
                }
            }
            if (*p != 0 && ispunct(*p) && isdigit(p[1])) {
                double lo = strtod(p+1, &p);
                if (!std::isfinite(lo)) {
                    fprintf(stderr, "ERROR: -I insert-size min must be a finite number (got %g)\n", lo);
                    free(opt);
                    if (out_opened) fclose(aux.fp);
                    return 1;
                }
                if (isize_round_to_int(lo, &pes[1].low) != 0) {
                    fprintf(stderr, "ERROR: -I insert-size min must be in %d..%d (got %g)\n", INT_MIN, INT_MAX, lo);
                    free(opt);
                    if (out_opened) fclose(aux.fp);
                    return 1;
                }
            }
            // Reject trailing garbage after the numeric fields (e.g. -I 300,50xy
            // or -I 300,50,junk): apply all parsed fields or none, never a valid
            // prefix with the remainder silently dropped.
            if (*p != 0) {
                fprintf(stderr, "ERROR: -I expects mean[,std[,max[,min]]] numeric values (got %s)\n", optarg);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
        }
        else {
            free(opt);
            if (out_opened)
                fclose(aux.fp);
            return 1;
        }
    }

    if (insert_size_file != NULL && insert_size_I_given) {
        fprintf(stderr, "ERROR: -I and --insert-size-file both set the insert-size distribution; "
                        "give one of them\n");
        free(opt);
        if (out_opened) fclose(aux.fp);
        return 1;
    }
    if (insert_size_file != NULL && bwa_verbose >= 3) {
        fprintf(stderr, "[M::%s] insert-size distribution from %s:", __func__, insert_size_file);
        for (i = 0; i < 4; ++i) {
            if (pes[i].failed)
                fprintf(stderr, " %s none;", pestat_orientation_name(i));
            else
                fprintf(stderr, " %s mean %.2f std %.2f proper %d-%d;", pestat_orientation_name(i),
                        pes[i].avg, pes[i].std, pes[i].low, pes[i].high);
        }
        fputc('\n', stderr);
    }

    /* Check output file name */
    const bool has_R = rg_line != NULL;
    if (rg_line)
    {
        hdr_line = bwa_insert_header(rg_line, hdr_line);
        free(rg_line);
    }

    if (opt->n_threads < 1) opt->n_threads = 1;
    if (opt->n_threads > MAX_THREADS) {
        /* Per-thread profiling arrays (tprof[][tid], sized to LIM_C >= MAX_THREADS
         * -- see the static_assert in macro.h) are indexed by tid up to
         * n_threads-1, so n_threads must not exceed MAX_THREADS or the write
         * corrupts adjacent globals. Clamp rather than abort, matching how the
         * pipeline already floors n_threads to 1. */
        fprintf(stderr, "[W::%s] -t %d exceeds the %d-thread maximum; clamping to %d.\n",
                __func__, opt->n_threads, MAX_THREADS, MAX_THREADS);
        opt->n_threads = MAX_THREADS;
    }
    /* mem_opt_finalize_defaults (for `pestat`) resolves these three for a command
     * line that sets none of them; keep it in step. */
    mem_dedup_configure(dedup_mode_arg);   /* --dedup CLI (fatal on bad value) > env BWAMEM3_DEDUP (warns on bad value) > default 'auto' */
    mem_dedup_reads_configure(dedup_reads_mode_arg); /* --dedup-reads CLI > env BWAMEM3_DEDUP_READS > default 'auto'; fatal on bad value */
    ks_dedup_configure(ks_dedup_mode_arg);           /* --ks-dedup CLI > env BWA3_KS_DEDUP > default 'auto'; fatal on bad value */
    /* A stray word on the command line slides silently into a positional slot.
     * Two spellings invite it:
     *   --meth taps        (optional argument: getopt_long only binds it with '=')
     *   --meth-tags XR XG  (required argument: 'XR' binds, 'XG' does not)
     * In both cases the orphan lands in <idxbase>, and with a single-end read
     * file the result still has three positionals -- a perfectly well-formed
     * paired-end invocation whose reference happens to be "taps" or "XG". The
     * user then gets a missing-index error naming a token they never meant as a
     * path. Diagnose it here, before any index work, whenever a positional
     * matches a known option-value vocabulary and is not an actual path. */
    for (int pos = optind; pos < argc; ++pos) {
        const char *flag = stray_option_value_flag(argv[pos], NULL);
        if (flag == NULL || path_exists(argv[pos])) continue;
        fprintf(stderr,
                "ERROR: '%s' was taken as a positional argument (%s), but it looks like\n"
                "       the value for %s and no such file exists.\n"
                "%s\n",
                argv[pos], pos == optind ? "the <idxbase> reference" : "a read file",
                flag, stray_option_value_advice(argv[pos]));
        free(opt);
        if (out_opened) fclose(aux.fp);
        return 1;
    }
    /* --fastq-list: read the manifest and check every file it names, before any
     * index work. fastq_list holds the paths the streams point at. */
    fastq_list_t fastq_list;
    if (fastq_list_path != NULL && optind < argc) {
        const char *misuse = optind + 1 != argc ? "names the FASTQ files, so give only <idxbase>, not in1.fq or in2.fq"
                           : has_R ? "gives each row its read group, so -R can't be used with it" : NULL;
        if (misuse != NULL) fprintf(stderr, "ERROR: --fastq-list %s\n", misuse);
        if (misuse != NULL || !fastq_list_load(fastq_list_path, (opt->flag & MEM_F_SMARTPE) != 0, hdr_line, &fastq_list)) {
            free(opt);
            free(hdr_line);
            if (out_opened) fclose(aux.fp);
            return 1;
        }
    } else if (optind + 2 != argc && optind + 3 != argc) {
        usage(opt);
        free(opt);
        if (out_opened)
            fclose(aux.fp);
        return 1;
    }
    if (alt_project_gap_set && !alt_project) {
        fprintf(stderr, "[E::%s] --alt-project-min-gap requires --alt-project\n", __func__);
        free(opt);
        if (out_opened) fclose(aux.fp);
        return 1;
    }
    if (alt_project && ignore_alt) {
        fprintf(stderr, "[E::%s] --alt-project cannot be combined with -j "
                        "(it needs the ALT contigs)\n", __func__);
        free(opt);
        if (out_opened)
            fclose(aux.fp);
        return 1;
    }
    /* --alt-project-exclude-bed: refuse misuse before any index work. The
     * restricted recipe excludes whole .alt alignments only; the experimental
     * ambiguity guards are not part of it. */
    if (alt_project_exclude_bed) {
        const char *pair_gap = getenv("BWAMEM3_ALT_PROJECT_PAIR_GAP");
        const char *conflict = NULL;
        if (!alt_project)
            conflict = "requires --alt-project";
        else if (opt->alt_project_min_gap > 0)
            conflict = "cannot be combined with a positive --alt-project-min-gap (use 0 or omit it)";
        else if (pair_gap && strcmp(pair_gap, "1") == 0)
            conflict = "cannot be combined with BWAMEM3_ALT_PROJECT_PAIR_GAP=1 (unset it)";
        if (!conflict && access(alt_project_exclude_bed, R_OK) != 0) {
            /* A mistyped path fails here, not after the index load. The loader
             * still checks its own open/read, which a race could fail. */
            fprintf(stderr, "[E::%s] --alt-project-exclude-bed %s: cannot read: %s\n", __func__,
                    alt_project_exclude_bed, strerror(errno));
            free(opt);
            if (out_opened) fclose(aux.fp);
            return 1;
        }
        if (conflict) {
            fprintf(stderr, "[E::%s] --alt-project-exclude-bed %s\n", __func__, conflict);
            free(opt);
            if (out_opened) fclose(aux.fp);
            return 1;
        }
    }
    /* In --meth (D3) the canonical UX is "bwa-mem3 mem --meth ref.fa": we
     * auto-append ".meth" to find the converted SEED FM-index built by
     * "bwa-mem3 index --meth" (the original-alphabet index lives at the bare
     * prefix and supplies BNS+PAC via FMI_search::set_meth_ref_prefix below).
     * If the user already passed the ".meth" path directly, use it as-is. */
    char c2t_ref[PATH_MAX];
    char orig_ref_buf[PATH_MAX];
    /* In --meth, the ORIGINAL (un-projected) reference prefix: supplies BNS+PAC
     * for extension/coords (dual-index, set_meth_ref_prefix) and the
     * .hdr/.dict sidecar for @SQ M5/UR enrichment. NULL outside --meth. */
    const char *meth_orig_ref_prefix = NULL;
    const char *ref_prefix = argv[optind];
    const auto resolve_ref_prefix = [&]() {
        if (opt->meth_mode) {
            size_t base = 0;
            if (!mem_meth_idxbase_is_seed(argv[optind], &base)) {
                int n = snprintf(c2t_ref, sizeof(c2t_ref), "%s%s", argv[optind], ".meth");
                if (n <= 0 || (size_t)n >= sizeof(c2t_ref)) {
                    fprintf(stderr, "ERROR: ref path too long for --meth\n");
                    exit(EXIT_FAILURE);
                }
                ref_prefix = c2t_ref;
                meth_orig_ref_prefix = argv[optind];
            } else {
                /* User passed the ".meth" seed-index path directly; recover the
                 * original reference prefix by stripping the suffix so its
                 * sidecar (not the seed index's) supplies @SQ identity tags. */
                if (base < sizeof(orig_ref_buf)) {
                    memcpy(orig_ref_buf, argv[optind], base);
                    orig_ref_buf[base] = '\0';
                    meth_orig_ref_prefix = orig_ref_buf;
                } else {
                    /* Every --meth run loads the original reference's bns and pac
                     * (and --alt-project its .alt), so it cannot run without the
                     * original prefix. */
                    fprintf(stderr, "ERROR: reference path too long to derive the original "
                                    "prefix that %s needs\n", alt_project ? "--alt-project" : "--meth");
                    exit(EXIT_FAILURE);
                }
            }
        }
    };
    // Projection needs the original prefix for preflight; other runs keep the old error order.
    if (alt_project) resolve_ref_prefix();

    /* --alt-project reads <idxbase>.alt after the index loads (it needs the contig
     * names); check that the file is there first so a missing sidecar fails fast. */
    char alt_path[PATH_MAX];
    /* --alt-project primary: both header writers leave out the ALT @SQ, and the
     * demoted-read-end count starts from zero for this run. */
    bwa_hdr_primary_only = alt_project == 2;
    mem_alt_primary_demoted_reset();
    if (alt_project) {
        // Projection and extension share the original namespace, never the doubled seed BNS.
        const char *alt_prefix = opt->meth_mode ? meth_orig_ref_prefix : ref_prefix;
        if (alt_prefix == NULL) {
            fprintf(stderr, "[E::%s] --alt-project requires the original reference prefix\n", __func__);
            free(opt);
            if (out_opened) fclose(aux.fp);
            return 1;
        }
        bns_alt_path(alt_path, sizeof(alt_path), alt_prefix);  /* the path bns_restore reads */
        if (access(alt_path, R_OK) != 0) {
            fprintf(stderr, "[E::%s] --alt-project needs %s.alt: %s (it reads the ALT contigs' "
                    "alignments to the primary assembly from that file, which must sit next to "
                    "the index; drop --alt-project to align without it)\n", __func__, alt_prefix,
                    strerror(errno));
            free(opt);
            if (out_opened)
                fclose(aux.fp);
            return 1;
        }
    }

    /* Resolve --bam-threads (the BGZF deflate pool for --bam output). Done here,
     * after parsing, so n_threads and bam_level are final; the rule is in
     * bam_threads_default.h. An explicit --bam-threads N -- including 0 -- is
     * always honoured; the sentinel -1 means "unset -> auto". */
    const int bam_threads_user_set = (opt->bam_threads >= 0);
    opt->bam_threads = bam_threads_resolve(opt->bam_threads, opt->bam_level, opt->n_threads);
    /* -v 4: the pool the BAM writer is given, so a test can see the default reach it
     * (the records are the same for every pool size). */
    if (bwa_verbose >= 4 && opt->bam_mode)
        fprintf(stderr, "[0000] bam_threads: %d (--bam=%d, -t %d%s)\n", opt->bam_threads,
                opt->bam_level, opt->n_threads, bam_threads_user_set ? ", set by --bam-threads" : ", default");
    /* --bam-threads only shapes the BAM writer; on the SAM text path there is no
     * BGZF writer to attach a pool to, so a user-set positive value is inert.
     * Say so rather than silently ignoring it. */
    if (bam_threads_user_set && !opt->bam_mode && opt->bam_threads > 0)
        fprintf(stderr,
            "WARNING: --bam-threads %d has no effect without --bam (SAM output "
            "is not BGZF-compressed).\n",
            opt->bam_threads);
    /* The only serial-deflate throughput trap left is a user *explicitly*
     * forcing --bam-threads 0 at a compressing level: unset, the pool has at
     * least 2 threads at levels 1-3 and 4 at levels 4-9 (bam_threads_resolve),
     * so only an explicit 0 deflates on the writer thread. Warn once, from
     * the resolved settings, placed after the positional-argument check so a
     * usage error is not preceded by a warning about output it never writes. */
    if (bam_threads_user_set && opt->bam_mode && opt->bam_level > 0 && opt->bam_threads == 0)
        fprintf(stderr,
            "WARNING: --bam=%d with --bam-threads 0 deflates BGZF on the single "
            "writer thread, usually the bottleneck for large compressed outputs. "
            "Drop --bam-threads to size it from the level and -t, or pass a "
            "positive value.\n",
            opt->bam_level);

    /* Further input parsing */
    if (mode)
    {
        fprintf(stderr, "WARNING: bwa-mem3 doesn't work well with long reads or contigs; please use minimap2 instead.\n");
        if (strcmp(mode, "intractg") == 0)
        {
            if (!opt0.o_del) opt->o_del = 16;
            if (!opt0.o_ins) opt->o_ins = 16;
            if (!opt0.b) opt->b = 9;
            if (!opt0.pen_clip5) opt->pen_clip5 = 5;
            if (!opt0.pen_clip3) opt->pen_clip3 = 5;
        }
        else if (strcmp(mode, "pacbio") == 0 || strcmp(mode, "pbref") == 0 || strcmp(mode, "ont2d") == 0)
        {
            if (!opt0.o_del) opt->o_del = 1;
            if (!opt0.e_del) opt->e_del = 1;
            if (!opt0.o_ins) opt->o_ins = 1;
            if (!opt0.e_ins) opt->e_ins = 1;
            if (!opt0.b) opt->b = 1;
            if (opt0.split_factor == 0.) opt->split_factor = 10.;
            if (strcmp(mode, "ont2d") == 0)
            {
                if (!opt0.min_chain_weight) opt->min_chain_weight = 20;
                if (!opt0.min_seed_len) opt->min_seed_len = 14;
                if (!opt0.pen_clip5) opt->pen_clip5 = 0;
                if (!opt0.pen_clip3) opt->pen_clip3 = 0;
            }
            else
            {
                if (!opt0.min_chain_weight) opt->min_chain_weight = 40;
                if (!opt0.min_seed_len) opt->min_seed_len = 17;
                if (!opt0.pen_clip5) opt->pen_clip5 = 0;
                if (!opt0.pen_clip3) opt->pen_clip3 = 0;
            }
        }
        else
        {
            fprintf(stderr, "[E::%s] unknown read type '%s'\n", __func__, mode);
            free(opt);
            if (out_opened)
                fclose(aux.fp);
            return 1;
        }
    } else update_a(opt, &opt0);

    /* Checked here, before the warnings below, which are meant to follow every
     * rejection; --meth re-checks after its own defaults (see there). */
    if (check_effective_scoring(opt) != 0) {
        free(opt);
        if (out_opened) fclose(aux.fp);
        return 1;
    }

    /* --fast: one-flag shorthand for the characterized speed levers
     *   -m 10  -y 0  --min-ext-len 30  --smem-dedup
     *   --max-extend-chains 20  --adaptive-band  --extend-mate-concordant
     *   --extend-tie-frac 0.95  --extend-tie-floor 1  --extend-csub
     *   (under --meth: --max-extend-chains 10 and also adds -s 2; under
     *   --meth-context cpg also --rescue-kmer=6, see the meth_cpg_on check below),
     *   plus the strict-total-order + pdqsort dedup sort (alnreg_sort_fast),
     *   which has no flag of its own -- see the alnreg_sort_fast assignment
     *   below and the comparator commentary in src/bwamem.cpp.
     * Mirrors the -x preset: each lever is applied only when the user did not
     * set it explicitly (opt0), so explicit flags win where applicable. The
     * exceptions are --smem-dedup and the dedup sort, which are plain on/off
     * booleans forced on unconditionally (no opt-out flag exists; the dedup
     * sort has no flag at all).
     * The contained-seed extension skip is NOT a --fast lever: it is the
     * byte-identical default (see mem_opt_init), so --fast neither sets nor
     * reports it, and --fast --keep-contained-ext keeps the user's opt-out.
     * Output is NOT byte-identical to the default; divergence is confined to the
     * low-confidence tail (see docs/best-practices/settings-profiles.md).
     * meth_mode is already resolved here (parsed in the getopt loop above). */
    /* The two guards and the warning below all key on "a target other than
     * `off` is selected" -- --compat=off is exactly equivalent to not passing
     * the flag, so it must trip none of them. */
    const int compat_on = (opt->compat != &COMPAT_TARGET_OFF);
    /* --fast and --compat are mutually exclusive. --compat drops additive
     * output (MQ:i/HN:i, @HD, sidecar @SQ tags) and follows its target where the
     * default departs from it, to reproduce another aligner byte-for-byte, but
     * --fast deliberately CHANGES alignments; combining them would yield a diff-clean-looking stream over genuinely
     * different alignments, defeating the parity-validation purpose of
     * --compat. Reject up front. */
    if (fast && compat_on) {
        fprintf(stderr, "[E::%s] --compat and --fast are mutually exclusive: "
                "--compat targets byte-identical %s output, but --fast changes alignments\n",
                __func__, opt->compat->name);
        free(opt);
        if (out_opened) fclose(aux.fp);
        return 1;
    }
    /* --compat is an output-parity target, but no target has a bisulfite mode,
     * so "byte-identical" is undefined under --meth, which also emits
     * meth-specific tags that no target models. Reject the combination rather
     * than silently half-suppress. */
    if (opt->meth_mode && compat_on) {
        fprintf(stderr, "[E::%s] --compat is not supported with --meth: "
                "--compat reproduces %s output, which has no methylation mode\n",
                __func__, opt->compat->name);
        free(opt);
        if (out_opened) fclose(aux.fp);
        return 1;
    }
    /* Centralized --compat divergence guard.
     *
     * --compat is a byte-identity contract: output must match the named upstream
     * (bwa-mem / bwa-mem2) byte for byte. Any bwa-mem3-only lever the upstream
     * cannot itself express necessarily diverges from it, so pairing one with
     * --compat would emit a diff-clean-looking stream over genuinely different
     * alignments/MAPQ -- defeating the parity-validation purpose of --compat.
     *
     * --fast and --meth are refused UNCONDITIONALLY above: --fast is an opaque
     * multi-flag bundle (not a single knob a user could sanely override), and no
     * target has a bisulfite mode, so "byte-identical to X under --meth" is
     * undefined, not merely violated. Those are category errors, not divergences.
     *
     * The levers below "merely diverge": the target has the same behavioural axis,
     * the bwa-mem3 lever just moves off the compatible point. They are refused by
     * default too, but --compat-allow-divergent downgrades the refusal to a
     * warning for a user who knowingly wants the target's OUTPUT CONVENTIONS with
     * one bwa-mem3 lever engaged (output is then NOT byte-identical, which the
     * @PG CL: record already documents via argv).
     *
     * Every predicate is read HERE, before the --fast preset below applies, so a
     * nonzero/true value reflects only the user's own flag -- the mem_opt_init
     * defaults are all the byte-identical off-state. Compared by value, not opt0:
     * an explicit off-value (e.g. --extend-tie-frac 0) is the byte-identical
     * off-state and must not trip the guard.
     *
     * The contained-seed extension skip (skip_contained_ext, on by default) is
     * deliberately NOT a row: it is byte-identical to the reference extension
     * path by construction (the default staged extension) or, under
     * BWA3_EXT_STAGED=0, by proof inside mem_skip_contained_ext_sound's envelope, so --compat keeps it like every other
     * byte-identical optimization -- there is nothing to refuse and nothing for
     * --compat-allow-divergent to allow. --keep-contained-ext remains the opt-out
     * under --compat too.
     *
     * Riders deliberately NOT listed (each is a no-op unless a lever that IS
     * listed is also engaged, so the listed lever already guards them):
     *  - --extend-csub / --extend-mate-concordant : only bite once a chain is
     *    dropped, which needs --extend-tie-frac>0 or --max-extend-chains!=0.
     *  - --extend-tie-floor : a no-op while --extend-tie-frac is 0.
     *  - --rescue-skip / --rescue-band : no-ops without --rescue-kmer.
     *
     * --chunk-cap is guarded on the explicit opt-in (any nonzero cap), NOT on
     * whether the cap would actually re-partition at the current -t (cap engages
     * only when chunk_size*n_threads > cap; -K pins the size and bypasses it). A
     * cap is -t-fragile -- byte-identical at one thread count, divergent at
     * another -- so the safe direction for a byte-identity contract is to reject
     * any explicit cap outright and let --compat-allow-divergent keep a
     * known-harmless one, rather than silently pass a run that a different -t
     * would break.
     *
     * -u and -z are the rows that are per-target and output-only: they change
     * no alignment, but a target without bwa 0.7.18's -u and -z (bwa-mem2) can
     * write neither XB:Z nor an XA list cut at another ratio, so its stream
     * cannot be byte-identical either. Under --compat=bwa-mem they are the
     * upstream's own flags and pass. The rows look at the option alone, so they
     * also refuse it with -a, which writes no such list.
     *
     * To add a knob: add one row (keep it in sync with the "NOT byte-identical"
     * levers in the help above). */
    if (compat_on) {
        /* Whether an --insert-size-file FR row's mean and std are ones -I takes. */
        int isf_lo = 0, isf_hi = 0;
        const bool isf_fr_I_ok = insert_size_file == NULL ||
            isize_I_bounds(pes[1].avg, pes[1].std, &isf_lo, &isf_hi) == 0;
        const struct { int active; const char *flag; } divergent[] = {
            { opt->extend_tie_frac != 0.0f,           "--extend-tie-frac" },
            { opt->max_extend_chains != 0,            "--max-extend-chains" },
            { opt->min_ext_len != 0,                  "--min-ext-len" },
            { opt->smem_dedup != 0,                   "--smem-dedup" },
            { opt->band_start != 0,                   "--adaptive-band" },
            { opt->rescue_kmer != 0,                  "--rescue-kmer" },
            { opt->max_rescue_window != 0,            "--max-rescue-window" },
            { opt->supp_rep_hard_cap != 0,            "--supp-rep-hard-cap" },
            { opt->seed_emit_order != SEED_ORDER_OFF, "--seed-order" },
            { chunk_cap_set && chunk_cap > 0,         "--chunk-cap" },
            { opt->proper_pair_from_emitted != 0,     "--proper-pair-from-emitted" },
            { opt->tie_break_mode == MEM_TIE_BREAK_NAME, "--tie-break name" },
            { alt_project != 0,                       "--alt-project" },
            /* By value, like the rows above: a file with only FR estimated, with
             * a positive std, is -I with the same four numbers, which both
             * targets take. FF, RF or RR estimated is a distribution their -I
             * cannot set (it sets FR alone and marks the rest failed), so their
             * output cannot match. Nor can FR std 0 (one fragment length): the
             * targets divide by it (a NaN or infinite pair score) where mem_pair
             * counts every in-bounds insert at the mean, and -I refuses it. */
            { insert_size_file != NULL && (!pes[0].failed || !pes[2].failed || !pes[3].failed),
              "--insert-size-file (FF/RF/RR estimated)" },
            { insert_size_file != NULL && !pes[1].failed && !(pes[1].std > 0.),
              "--insert-size-file (FR std 0)" },
            /* Nor an FR mean and std -I refuses (a computed bound outside the
             * int range): no -I gives that distribution. */
            { insert_size_file != NULL && !pes[1].failed && pes[1].std > 0. && !isf_fr_I_ok,
              "--insert-size-file (FR mean/std -I refuses)" },
            /* Output, not alignment: both targets always write MD. --md short
             * needs no row: without --meth (which --compat refuses) it is full. */
            { opt->md_mode == MEM_MD_NONE,            "--md none" },
            /* Per-target and output-only, see above. 0.80 is bwa-mem2's fixed
             * ratio, not bwa-mem3's default, which happens to equal it. */
            { (opt->flag & MEM_F_XB) && !opt->compat->has_bwa_0718_opts, "-u" },
            { opt->XA_drop_ratio != 0.80f && !opt->compat->has_bwa_0718_opts, "-z" },
        };
        /* Build the flag list with a single checked allocation up front: kstring's
         * auto-grow path assigns realloc() straight back onto its buffer and then
         * dereferences it, so an allocation failure there would leak the old buffer
         * and crash on a NULL write. Summing the exact size in the same pass that
         * counts active flags keeps the buffer decoupled from the rows above -- add
         * a row without hand-sizing it -- while giving one clean OOM diagnostic. */
        kstring_t joined = { 0, 0, 0 };
        int n_active = 0;
        size_t need = 1;   /* trailing NUL */
        for (size_t i = 0; i < sizeof(divergent) / sizeof(divergent[0]); ++i) {
            if (!divergent[i].active) continue;
            if (n_active > 0) ++need;   /* ' ' separator */
            need += strlen(divergent[i].flag);
            ++n_active;
        }
        if (n_active > 0) {
            joined.s = (char *)malloc(need);
            if (joined.s == NULL) {
                fprintf(stderr, "[E::%s] out of memory building the --compat "
                        "divergence flag list\n", __func__);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
            joined.m = need;
            /* Buffer is pre-sized, so the unsafe (realloc-free) appenders are safe
             * here; the trailing NUL is written once, below. */
            for (size_t i = 0, written = 0; i < sizeof(divergent) / sizeof(divergent[0]); ++i) {
                if (!divergent[i].active) continue;
                if (written > 0) kputc_u(' ', &joined);
                kputs_u(divergent[i].flag, &joined);
                ++written;
            }
            joined.s[joined.l] = '\0';

            if (allow_divergent) {
                fprintf(stderr, "[W::%s] --compat-allow-divergent: proceeding with %s under "
                        "--compat=%s; output is NOT byte-identical to %s\n",
                        __func__, joined.s, opt->compat->name, opt->compat->name);
            } else {
                fprintf(stderr, "[E::%s] --compat and these levers are mutually "
                        "exclusive: %s. --compat targets byte-identical %s output, but these "
                        "change alignments/MAPQ or emit output it cannot produce. Drop them, or pass --compat-allow-divergent to "
                        "keep --compat=%s's output conventions with them engaged (output will NOT "
                        "be byte-identical)\n",
                        __func__, joined.s, opt->compat->name, opt->compat->name);
                free(joined.s);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
        }
        free(joined.s);   /* NULL when nothing was appended -- free(NULL) is a no-op */
    }
    /* The contained-seed extension skip is kept under --compat. It used to be
     * forced off here ("pin the reference extension path"), but the compat
     * policy is proof-based: a target keeps every optimization that is
     * byte-identical by construction or proven inside a code-enforced envelope,
     * and drops only output shaping. The default staged extension
     * (ext_staged_mode in bwamem.cpp) is byte-identical whatever the scoring.
     * The older two-wave deferral, which runs only under BWA3_EXT_STAGED=0, is
     * proven inside an envelope (mem_skip_contained_ext_sound), and the
     * extension driver falls back to the reference path outside it, so the flag
     * is never load-bearing for soundness. Report that fallback once, so a run
     * record explains why the skip is not in force there. The flag is left set:
     * the driver's own guard (two_wave) is what disables it. Read after every
     * rejection above and before the --fast preset, like the audit lines.
     * -A is now held to 1..127 at parse, so this cannot fire from the command
     * line; it stays as a cheap report should that bound ever loosen. */
    if (opt->skip_contained_ext && !mem_skip_contained_ext_sound(opt))
        fprintf(stderr, "[W::%s] -A %d is negative, outside the scoring the two-wave "
                "contained-seed deferral's byte-identity proof covers: under BWA3_EXT_STAGED=0 "
                "that deferral is off and the reference extension path runs (the default staged "
                "extension does not depend on the scoring; output is unaffected)\n", __func__, opt->a);
    /* --compat with an @HD in -H: WARN, do not reject. Emitted only after every
     * rejection above (--fast, --meth, and the centralized divergence guard), so
     * a run that is about to be refused does not also collect a warning about how its
     * header would have been ordered. A new --compat guard belongs above this
     * comment, not below it.
     *
     * bwa-mem3 hoists the user's first @HD above the @SQ block, wherever it sits
     * in -H, so the header is
     * spec-valid (@HD must come first). Neither target does that: bwa 0.7.19
     * emits -H records after @SQ and only warns (bwa.c:426-428), bwa-mem2 has
     * no @HD logic at all. So the header differs from the target in line ORDER.
     *
     * This is not rejected, unlike --fast and --meth, because it is an explicit
     * and coherent request: "give me a valid SAM header, everything else the
     * same". --fast silently moves alignments and --meth is a different mode --
     * the user cannot see those in their own command line. An @HD they typed
     * themselves, they can. Records are unaffected either way.
     *
     * Every -H @HD diverges: the first is hoisted and any later one is dropped
     * (bwa_build_sam_hdr), so the warning fires for an @HD anywhere in -H. */
    if (compat_on && bwa_hdr_text_has_type(hdr_line, "@HD\t") && bwa_verbose >= 2) {
        fprintf(stderr, "[W::%s] --compat=%s with an @HD from -H: bwa-mem3 emits it before "
                "@SQ (the SAM spec requires @HD first), but %s emits -H records after @SQ, "
                "so the header will differ from %s in line order. Records are unaffected. "
                "Continue anyway.\n",
                __func__, opt->compat->name, opt->compat->name, opt->compat->name);
    }
    if (fast) {
        if (!opt0.max_matesw)   opt->max_matesw   = 10;  /* -m 10 */
        if (!opt0.max_mem_intv) opt->max_mem_intv = 0;   /* -y 0  */
        if (!opt0.min_ext_len)  opt->min_ext_len  = 30;  /* --min-ext-len 30 */
        /* --rescue-kmer is deliberately NOT part of --fast (#1029), except under
         * --meth-context cpg (set after meth_opts_finalize, below). It once was
         * (K=6), measured against unpruned rescue. A non-zero K turns off exact
         * rescue pruning (rescue_prune_applies in bwamem_pair.cpp), and without
         * it --fast rescues as the default does: faster on every measured tier
         * and closer to the default's output. The measurements are in the
         * `--fast` section of docs/src/cli/mem.md. An explicit --rescue-kmer[=K]
         * still opts back in. */
        /* --rescue-skip is deliberately NOT part of --fast. It drops mate
         * rescues rather than shortening them, and on real reads that costs
         * confident alignments: measured against --rescue-kmer alone, 16 losses
         * at MAPQ>=30 per 200k primaries on 125 bp WGBS and 420 per 2M on 75 bp
         * em-seq, because the fixed vote floor is read-length-blind and skips
         * 42%/79% of scans at those lengths. --fast is meant to be a
         * characterized speed preset, not a recall trade. */
        /* --max-extend-chains: 5 for non-meth; 10 under --meth. A 7-point ablation
         * ({0,5,10,20,50,100,1000}) on 1M sim-meth PE pairs (with mate-concordant
         * rescue on, below) shows chr-accuracy flat (0.9908) at every cap but the
         * confident wrong-chromosome rate is U-shaped, minimized at 10 (cap 5: 592
         * MAPQ>=30 mismaps; cap 10: 382; uncapped: 1056), for +0.7s wall (20.2->20.9s,
         * still -6% vs uncapped). Non-meth uses 20 + --extend-mate-concordant
         * (below): the non-meth sweep in #202 shows the plain cap 5 inflates the
         * confident (MAPQ>=1) mis-placement tail 3.8x on sim-wgs-place (3,626 ->
         * 13,921 vs uncapped); cap 20 + mate-concordant lands within +827 of that
         * floor (verified --fast) while keeping ~-20% aligner CPU. */
        if (!opt0.max_extend_chains) opt->max_extend_chains = opt->meth_mode ? 10 : 20;
        opt->smem_dedup = 1;                             /* --smem-dedup (plain on/off) */
        opt->alnreg_sort_fast = 1;                       /* strict-total-order + pdqsort dedup sort
                                                          * (~35-55% faster for n>=9; diverges from
                                                          * bwa-mem2 on equal-`re` ties) */
        if (!no_adaptive_band)
            opt->band_start = ADAPTIVE_BAND_START;        /* --adaptive-band: no-op on short reads
                                                          * (8-bit tier untouched), ~25% faster on
                                                          * long-read (SBX/HiFi/ONT) runs.
                                                          * --no-adaptive-band opts back out, keeping
                                                          * band_start=0 (exact extension) here. */
        opt->band_cert  = 0;                             /* --fast opts out of the certified (byte-identical)
                                                          * band: either the aggressive band_start heuristic
                                                          * above is in force, or --no-adaptive-band opted
                                                          * back out to exact full-width extension. */
        /* --extend-mate-concordant (meth only): the top-5 chain cap regresses
         * bisulfite PE placement. Mechanism (instrumented on 50k sim-meth-place
         * pairs vs truth): NOT chain-dropping -- in 89% of regressions the read's
         * true alignment is still a candidate, but the collapsed 3-letter alphabet
         * flattens chain weights so the read carries many chains, and capping to 5
         * starves PE pairing/mate-rescue of the secondary anchors that let the true
         * concordant pair win; both mates then flip together to a wrong concordant
         * locus (99% proper-pair). Keeping any capped chain that is concordant with
         * a mate chain retains exactly the true pair's low-weight chain while still
         * dropping the far/redundant ones, recovering placement to default parity
         * (97.64% -> 98.08%, == cap-off 98.09%). Non-meth --fast benefits too:
         * the same top-5 cap inflates confident (MAPQ>=1) mismaps 3.8x on
         * sim-wgs-place (3,626 -> 13,921 vs uncapped), for the same reason -- the
         * true chain is low-weight but mate-concordant in 98% of cap-dropped reads.
         * Mate-concordant retention recovers ~60% of that (-> 5,521) at ~neutral
         * CPU, so it is enabled for non-meth --fast as well (fg-labs/bwa-mem3#202).
         * Auto (-1) sizes the concordance window to the estimated proper-pair
         * insert bound so only genuine pair anchors are retained. */
        if (!opt0.mate_concordant_window)
            opt->mate_concordant_window = -1;
        if (opt->meth_mode && !opt0.split_width)
            opt->split_width = 2;                        /* -s 2 (meth only): light Pass-2 reseed.
                                                          * -s 0 (no reseed) inflates MAPQ on bisulfite
                                                          * reads (interior-repeat competitors go unfound);
                                                          * -s 2 reseeds the occurrence-1 SMEMs that inflate,
                                                          * recovering MAPQ+placement at ~the same speed. */
        /* Score-gated chain-extension cap (fg-labs/bwa-mem3#269), applied on top
         * of --max-extend-chains above (incl. meth's cap of 10): extend a capped
         * chain only if its weight is >= 0.95x the best chain's weight
         * (--extend-tie-frac 0.95), always keeping the top-1 chain
         * (--extend-tie-floor 1), and seed the primary's competitor score with the
         * best dropped chain so the pruning does not inflate MAPQ (--extend-csub).
         * Truth-graded placement-neutral on wgs/exome/panel/meth and on a substrate
         * matched to real low-AS panel reads (net-favorable there: reduces confident
         * and total mismapping); -11 to -17% wall on the bulk workloads. The two
         * --extend-tie-* levers honor an explicit user value (opt0); --extend-csub
         * has no opt-out flag and is forced on like --smem-dedup, since it only
         * matters when the cap/gate prunes, which --fast now always does. */
        if (!opt0.extend_tie_frac)  opt->extend_tie_frac  = 0.95;
        if (!opt0.extend_tie_floor) opt->extend_tie_floor = 1;
        opt->extend_csub = 1;
    }

    if (mem_opt_finish_scoring(opt, &opt0, &meth_cli, __func__) != 0) {
        free(opt);
        if (out_opened) fclose(aux.fp);
        return 1;
    }
    /* --fast keeps --rescue-kmer=6 under --meth-context cpg (#1029), the one setup
     * where rescue gets neither exact pruning nor the --meth pass-1 band
     * (rescue_prune_runs, rescue_band_meth_on): there dropping the K-mer band
     * trades its anchor scan for full-window kswv, which on NEON (16 u8 lanes)
     * costs ~2.4x more per cell than at AVX-512BW (64 lanes) and lost 10% CPU on
     * Graviton 4.
     * Output stays tier-independent: the rule keys on the option, not the
     * tier. Set here because meth_opts_finalize (in mem_opt_finish_scoring,
     * above) resolves the context; an explicit --rescue-kmer[=K] still wins. */
    if (fast && !opt0.rescue_kmer && meth_cpg_on(opt)) opt->rescue_kmer = MEM_RESCUE_KMER_DEFAULT;
    if (opt->meth_mode) aux.copy_comment = 1;   /* -C, so FASTQ comment tags pass through */

    /* The file's `mode` line says how pestat aligned the sample; compare it with
     * this run's, now that the --meth scoring mode is resolved. An estimate from
     * standard alignment does not describe a --meth run (bisulfite reads mostly
     * fail to align without the conversion), nor the reverse, so that mismatch
     * is refused. Under --meth the mode names the chemistry and the scoring mode
     * (--meth-scoring, or the chemistry's default), which decide how conversions
     * score; the file still describes the library when either differs, so that
     * warns. Nothing else is recorded: pestat aligns with mem's defaults. */
    if (insert_size_file != NULL) {
        const char *run_mode = pestat_mode_name(opt);
        if (pestat_mode_is_meth(insert_size_file_mode) != (opt->meth_mode != 0)) {
            fprintf(stderr, "ERROR: --insert-size-file %s was estimated with mode %s, but this run "
                            "is %s; run `bwa-mem3 pestat%s` to estimate it for this run\n",
                    insert_size_file, insert_size_file_mode, opt->meth_mode ? "--meth" : "not --meth",
                    opt->meth_mode ? " --meth" : "");
            free(opt);
            if (out_opened) fclose(aux.fp);
            return 1;
        }
        if (strcmp(insert_size_file_mode, run_mode) != 0)
            fprintf(stderr, "[W::%s] --insert-size-file %s was estimated with mode %s; this run is "
                            "%s\n", __func__, insert_size_file, insert_size_file_mode, run_mode);
        /* Single-end input has no pairs to place, so the file is read and checked
         * but changes nothing; say so rather than accept it silently. */
        bool any_pair = optind + 3 == argc || (opt->flag & MEM_F_PE) != 0;
        for (const fastq_list_row_t &row : fastq_list.rows) any_pair = any_pair || !row.read2.empty();
        if (!any_pair)
            fprintf(stderr, "[W::%s] --insert-size-file %s is not used: the input is single-end "
                            "(give %s, or -p for interleaved pairs)\n", __func__, insert_size_file,
                    fastq_list_path != NULL ? "a Read2File" : "<in2.fq>");
    }

    if (!alt_project) resolve_ref_prefix();

    if (opt->seed_emit_order != SEED_ORDER_OFF)
        fprintf(stderr, "[M::%s] seed order: %s\n", __func__, seed_order_to_str(opt->seed_emit_order));
    if (opt->tie_break_mode == MEM_TIE_BREAK_NAME)
        fprintf(stderr, "[M::%s] tie-break: name\n", __func__);
    /* --rescue-skip keys entirely off the --rescue-kmer anchor scan, so without
     * that scan it has nothing to decide on and would silently do nothing. Reject
     * rather than no-op, matching how --rescue-kmer and --rescue-band already
     * reject out-of-range values instead of clamping: a flag that changes which
     * reads get rescued must not be quietly inert.
     *
     * Deliberately placed AFTER getopt and after the --fast block, so the
     * diagnostic does not depend on the order the flags were typed, and BEFORE
     * the --fast audit line, so a rejected run never prints a record that names
     * --rescue-skip as in force. --fast sets neither rescue_kmer (outside
     * --meth-context cpg) nor rescue_skip, so `--fast --rescue-skip` is rejected
     * here like a plain `--rescue-skip`, and `--fast --rescue-kmer=0` passes. The "--fast does not set it" hint is
     * added only when the user left --rescue-kmer unset, so it never blames
     * --fast for an explicit --rescue-kmer=0. */
    const char *fast_kmer_hint = fast && !opt0.rescue_kmer ? " (--fast does not set it)" : "";
    if (opt->rescue_skip && !opt->rescue_kmer) {
        fprintf(stderr, "ERROR: --rescue-skip requires --rescue-kmer (the skip decision "
                        "reuses the k-mer anchor scan), but --rescue-kmer is off%s; "
                        "add --rescue-kmer or --rescue-kmer=K with K > 0\n",
                fast_kmer_hint);
        free(opt);
        if (out_opened) fclose(aux.fp);
        return 1;
    }

    /* --rescue-band only sizes the --rescue-kmer band, so without --rescue-kmer it
     * does nothing. Warn rather than reject: the run is still valid, and a run
     * that set it alongside --fast relied on --fast's old --rescue-kmer=6 (#1029),
     * so this names the silent change instead of failing scripts that pass it. */
    if (opt0.rescue_band && !opt->rescue_kmer)
        fprintf(stderr, "[W::%s] --rescue-band has no effect without --rescue-kmer%s\n",
                __func__, fast_kmer_hint);

    if (fast) {
        /* `alnreg-sort=fast` is deliberately spelled WITHOUT a leading `--`: unlike
         * every other item on this line it is not a flag the user can pass, only a
         * lever --fast turns on. That is also why it must be here: with no flag to
         * grep for, this line is the only record a run leaves of a lever that
         * changes output (see the comparator commentary in src/bwamem.cpp). It is
         * not meth-gated, so it appears on both branches. */
        /* --rescue-kmer reports its RESOLVED K: `=0` (--fast's own setting, rescue
         * with exact pruning), `=6` under --meth-context cpg (see
         * the --fast rule after mem_opt_finish_scoring, above), or the K the user set. It is a --fast lever
         * only under cpg, but it changes MAPQ on rescued reads and turns pruning off,
         * so which way it resolved has to be on the record. It applies under --meth
         * too (the anchor scan collapses to 3 letters there), so it is on both
         * branches. */
        /* Report the RESOLVED adaptive-band state: --no-adaptive-band opts back out
         * (band_start=0), and that off-state is otherwise invisible in the run
         * record, so spell it out on the audit line. */
        const char *adaptive_band_label = opt->band_start ? "--adaptive-band" : "--no-adaptive-band";
        /* --extend-tie-frac prints with %g, not %.2f: a value like 0.004 would
         * truncate to 0.00 and misreport the resolved gate. %g (not %.9g) because
         * the field is a float -- %.9g would surface the double-promotion noise
         * (0.95 -> 0.949999988); %g's 6 significant digits round-trip every
         * realistically-typed fraction cleanly. */
        /* The contained-seed extension skip is the byte-identical default, not a
         * --fast lever, so it is not on the audit line (which records only the
         * output-changing levers --fast turns on). --adaptive-band applies under
         * --meth as well, so it stays on both branches (unless opted out). */
        if (opt->meth_mode)
            fprintf(stderr, "[M::%s] --fast: -m %d -y %ld --min-ext-len %d --smem-dedup --max-extend-chains %d %s -s %d --extend-mate-concordant --extend-tie-frac %g --extend-tie-floor %d%s --rescue-kmer=%d%s alnreg-sort=fast\n",
                    __func__, opt->max_matesw, (long)opt->max_mem_intv, opt->min_ext_len, opt->max_extend_chains, adaptive_band_label, opt->split_width, opt->extend_tie_frac, opt->extend_tie_floor, opt->extend_csub ? " --extend-csub" : "", opt->rescue_kmer, opt->rescue_skip ? " --rescue-skip" : "");
        else
            fprintf(stderr, "[M::%s] --fast: -m %d -y %ld --min-ext-len %d --smem-dedup --max-extend-chains %d %s --extend-mate-concordant --extend-tie-frac %g --extend-tie-floor %d%s --rescue-kmer=%d%s alnreg-sort=fast\n",
                    __func__, opt->max_matesw, (long)opt->max_mem_intv, opt->min_ext_len, opt->max_extend_chains, adaptive_band_label, opt->extend_tie_frac, opt->extend_tie_floor, opt->extend_csub ? " --extend-csub" : "", opt->rescue_kmer, opt->rescue_skip ? " --rescue-skip" : "");
        /* --fast also caps the batch size, which keeps the read/compute/write
         * pipeline overlapped at high -t. It re-partitions the input and so is not
         * byte-identical -- which --fast already is not -- hence it rides here
         * rather than in the default path. An explicit --chunk-cap still wins. */
        if (!chunk_cap_set) chunk_cap = 256000000;
    }

    /* A run split over several processes (src/mem_dist.h); NULL, the ordinary
     * path, unless a driver set g_mem_dist. */
    const mem_dist_ops_t *dist = NULL;
    int want_profile = 0;   /* --profile exists in STAGE_PROF builds only */
#ifdef STAGE_PROF
    want_profile = profile_path != NULL && profile_path[0] != '\0';
#endif
    /* A second positional file is the 2nd input, unless -p (which pairs one
     * interleaved input) is in use: then it is ignored, with a warning. */
    const int read_fn2 = optind + 2 < argc && !(opt->flag & MEM_F_PE);
    if (mem_dist_select(opt, aux.legacy_reader, want_profile, fastq_list_path != NULL,
                        aux.pes0 != NULL, is_o ? out_path : NULL, argv[optind + 1],
                        read_fn2 ? argv[optind + 2] : NULL, &dist) != 0) {
        free(opt);
        if (out_opened) fclose(aux.fp);
        return 1;
    }

    /* Report confirmed missing paths and directories before the index load,
     * which can take minutes on a large reference. Other stat() errors do not
     * establish that open/read will fail (e.g. EOVERFLOW for an unrepresentable
     * inode), so leave them to the real open. Only names kopen() opens as
     * paths are checked: "-", a `<cmd`, http:// and ftp:// are left to it, and
     * under -p the second positional is ignored as before. The check opens
     * nothing -- the real open and the reader's format sniff run on the
     * first-slice prefetch thread alongside the load (preread_main), or after
     * the load without it, so stdin or a FIFO that is slow to start never holds
     * the load up -- and a file that exists but cannot be opened (permissions)
     * is still reported after the load.
     *
     * The messages and exit status are the ones the opens below use, so for a
     * confirmed missing path only the timing changes, and with it which
     * error can appear first: that input error precedes an index error; if
     * R1 exists but cannot be opened and R2 is missing, R2 is reported first;
     * and an input confirmed missing before the load but created while the
     * index loads, which used to be found, is now rejected (one removed while
     * it loads still fails at the open after the load, and one replaced is
     * read as it is at that open). A directory is the exception: it used to
     * fail after the load with the reader's error ("read failed", or
     * "[gzread] Is a directory" under --legacy-reader) and now gets "fail to
     * open file" ("failed to open file" as R2) before it.
     * The files of a --fastq-list were checked by fastq_list_load. In a split
     * run the root checks. */
    if (fastq_list_path == NULL && (dist == NULL || dist->rank == 0)) {
        int n_in = read_fn2 ? 2 : 1;
        for (int k = 1; k <= n_in; ++k) {
            const char *fn = argv[optind + k];
            if (mem_input_precheck(fn) != 0) {
                fprintf(stderr, "[E::%s] %s to open file `%s'.\n", __func__,
                        k == 1 ? "fail" : "failed", fn);
                free(opt);
                if (out_opened) fclose(aux.fp);
                return 1;
            }
        }
    }

    /* Refuse an -o/-f path that is one of the files named on the command line
     * (#875): the reference FASTA (the index prefix argument) or a read file.
     * The output is truncated when it is opened, so `-o $R1` or `-o $REF` in
     * place of `-o $OUT` would destroy that file and exit 0. Files are compared
     * by device and inode, so a symlink or hard link is refused too. Only an
     * existing regular file can be destroyed this way: opening /dev/null, a
     * FIFO or a tty for writing truncates nothing, so those are left alone.
     * Every positional is compared, including a second read file that -p
     * ignores; names kopen() does not open as local paths ("-", `<cmd`, URLs)
     * are skipped. With --fastq-list the manifest and every file it names are
     * compared instead. Every --insert-size-file given is checked too. The
     * index components and the -H file are not checked. `-o -` is stdout in
     * every output format and leaves is_o unset at parse time, so it is never
     * checked as a file named "-". Like the check above this runs before the
     * index load and opens nothing. */
    if (is_o) {
        struct stat out_st;
        if (stat(out_path, &out_st) == 0 && S_ISREG(out_st.st_mode)) {
            std::vector<const char *> named(argv + optind, argv + argc);   /* the reference first */
            if (fastq_list_path != NULL) named.push_back(fastq_list_path);
            for (const fastq_list_row_t &row : fastq_list.rows) {
                named.push_back(row.read1.c_str());
                if (!row.read2.empty()) named.push_back(row.read2.c_str());
            }
            for (size_t k = 0; k < named.size(); ++k) {
                const char *fn = named[k];
                struct stat st;
                if (k > 0 && !kopen_is_local_path(fn)) continue;
                if (stat(fn, &st) != 0) continue;
                if (st.st_dev == out_st.st_dev && st.st_ino == out_st.st_ino) {
                    fprintf(stderr, "ERROR: the output file '%s' (-o/-f) is the same file as "
                                    "the %s '%s'; refusing to overwrite it. Choose another "
                                    "output path.\n",
                            out_path, k == 0 ? "reference" : "input", fn);
                    free(opt);
                    free(hdr_line);
                    if (out_opened) fclose(aux.fp);
                    return 1;
                }
            }
            /* Each --insert-size-file was read during option parsing, the ones
             * a later one overrode too; a later run would find it truncated. */
            for (const char *isf : insert_size_files_read) {
                struct stat st;
                if (stat(isf, &st) == 0 && st.st_dev == out_st.st_dev &&
                    st.st_ino == out_st.st_ino) {
                    fprintf(stderr, "ERROR: the output file '%s' (-o/-f) is the same file as the "
                                    "--insert-size-file '%s'; refusing to overwrite it. Choose "
                                    "another output path.\n", out_path, isf);
                    free(opt);
                    if (out_opened) fclose(aux.fp);
                    return 1;
                }
            }
        }
    }

    /* D3: fail fast with an actionable message if the `.meth` seed index is
     * absent — distinguishing a never-built index from a stale D1 `.bwameth.c2t`
     * index (the format changed; the user must re-run `index --meth`). It runs
     * after the input check above, so a missing input is reported before a
     * missing seed index, as it is before any other index error. */
    if (opt->meth_mode &&
        mem_meth_check_seed_index(ref_prefix, meth_orig_ref_prefix != NULL ? meth_orig_ref_prefix
                                                                           : argv[optind]) != 0) {
        free(opt);
        if (out_opened) fclose(aux.fp);
        return 1;
    }

    /* BWA3_READS_2BIT is read once the options are parsed, so a bad value is
     * reported only where it applies (--legacy-reader never packs, and a usage
     * error stops first), and before the first-slice prefetch below, whose
     * read step packs. */
    if (!aux.legacy_reader) aux.pack_reads = mem_reads_2bit_enabled();

    /* The batch and cohort-slice settings. They depend only on the options, and
     * they are fixed here, before the index load, because the first read step
     * (preread_main) needs them. Their notices and warnings are held back
     * (bseq_diag_printf) and printed where main_mem always printed them, after
     * the output header. */
    bseq_diag_t settings_notes;
    memset(&settings_notes, 0, sizeof(settings_notes));
    /* Freed on every return, including the early error returns below, which
     * leave the notes unprinted as before (bseq_diag_free is idempotent). */
    struct settings_notes_guard {
        bseq_diag_t *d;
        ~settings_notes_guard() { bseq_diag_free(d); }
    } settings_notes_free = { &settings_notes };
    bseq_diag_install(&settings_notes);
    if (fixed_chunk_size > 0) {
        /* -K: the user pinned the batch size (for reproducibility) — honor it
         * exactly, never cap. */
        aux.task_size = fixed_chunk_size;
    } else {
        /* Default batch size is chunk_size (~10M bases) per thread -- byte-for-byte
         * the same formula as bwa (fastmap.c: `opt->chunk_size * opt->n_threads`)
         * and bwa-mem2 v2.2.1 (fastmap.cpp: same), with NO cap.
         *
         * A cap is tempting: at very high -t a single chunk becomes enormous
         * (10M * 192 ~= 1.9G bases), so the input is only ~3-4 chunks and the
         * pipeline starves -- the first chunk's read and the last chunk's write
         * overlap nothing (fill/drain). Measured on c8g.16xlarge / a
         * 5M-read WGS slice, that costs ~1.6s of a 25.8s PROCESS() at -t 64.
         *
         * But capping RE-PARTITIONS THE INPUT, and the partition is not an
         * implementation detail: mem_pestat() infers the insert-size distribution
         * from whatever reads land in a batch (bwamem.cpp), and those percentile
         * bounds feed pairing, mate rescue and MAPQ. Different batches => different
         * pes => different output. Everything else in the aligner is batch-invariant
         * (read ids are counted over the whole input, so the hash_64 tie breaks
         * are stable; --compat, which refuses a cap, is the exception, on -p
         * input that mixes pairs and single reads), which makes mem_pestat the
         * single reason a cap is observable at all -- and it is enough.
         *
         * A default cap of 256M therefore silently broke byte-identity with
         * bwa/bwa-mem2 for every -t >= 26 (10M * 26 > 256M) -- ordinary production
         * settings -- while looking safe because the benchmark aligns at -t 16,
         * where the cap never engaged. So the cap is now OPT-IN:
         *
         *   default            no cap; identical batching to bwa/bwa-mem2 at any -t
         *   --chunk-cap N      cap at N bases (0 = off)
         *   --fast             implies --chunk-cap 256000000 (--fast already does
         *                      not promise byte-identical output)
         *   BWA_MEM3_CHUNK_CAP env override, for sweeps; wins over both
         *
         * If you want a specific batch size AND reproducibility, use -K: it pins
         * the size exactly and is never capped (see the branch above), which also
         * makes output independent of -t. */
        int64_t cap = chunk_cap;
        /* An unset or EMPTY value leaves the CLI/--fast cap alone -- atoll("") is
         * 0, which would otherwise read as "no cap" and silently switch an
         * explicit --chunk-cap off. A malformed value is reported rather than
         * silently treated as 0 for the same reason: this variable changes how
         * the input is partitioned, so a typo in it must not quietly change the
         * output. Reported, not fatal -- unlike the --chunk-cap flag: an
         * unusable sweep value should not stop a run when the documented
         * default is still correct. */
        const char *cap_env = getenv("BWA_MEM3_CHUNK_CAP");
        if (cap_env && *cap_env) {
            if (parse_bounded_i64(cap_env, 0, INT64_MAX, &cap) != 0)
                bseq_diag_printf("WARNING: BWA_MEM3_CHUNK_CAP='%s' is not a "
                                "non-negative integer; ignoring it and using "
                                "chunk cap %lld\n", cap_env, (long long)cap);
        }
        int64_t scaled = (int64_t)opt->chunk_size * (int64_t)opt->n_threads;
        aux.task_size = (cap > 0 && scaled > cap) ? cap : scaled;
        if (cap > 0 && scaled > cap)
            bseq_diag_printf("[M::%s] chunk cap engaged: batch %lld -> %lld bases; "
                    "output is NOT byte-identical to bwa/bwa-mem2 at this -t\n",
                    __func__, (long long)scaled, (long long)cap);
    }
    opt->chunk_size = aux.actual_chunk_size = aux.task_size;

    /* The run's inputs: one stream of the positional files, or one per
     * --fastq-list row with that row's read group. Made here, once the options
     * they copy are set (the --alt-project fields, set after the index load, are
     * copied in there); the read and process steps use a stream's copy, never opt. */
    const size_t n_inputs = fastq_list_path != NULL ? fastq_list.rows.size() : 1;
    std::vector<mem_stream_t> streams(n_inputs);
    std::vector<std::string> sources(n_inputs);   /* what each stream's opt.source points at */
    for (size_t k = 0; k < n_inputs; ++k) {
        mem_stream_t *s = &streams[k];
        if (fastq_list_path == NULL) {
            mem_stream_init(s, opt, argv[optind + 1], (optind + 2 < argc) ? argv[optind + 2] : NULL);
            continue;
        }
        const fastq_list_row_t &row = fastq_list.rows[k];
        mem_stream_init(s, opt, row.read1.c_str(), row.read2.empty() ? NULL : row.read2.c_str());
        snprintf(s->opt.rg_id, sizeof s->opt.rg_id, "%s", row.rg_id.c_str());
        sources[k] = std::string(fastq_list_path) + ":" + std::to_string(row.line) + ": ";
        s->opt.source = sources[k].c_str();
    }
    mem_stream_t &stream0 = streams[0];
    aux.streams = streams.data();
    aux.n_streams = (int) n_inputs;
    aux.cur_read = 0;

    /* READS file operations: the inputs are opened by mem_open_inputs, on the
     * first-slice prefetch thread while the index loads (preread_main), or on
     * this thread after the load. Either way an open failure is reported after
     * the load, where it always was; a missing path or a directory has already
     * been reported above. */
    mem_inputs_t in;
    memset(&in, 0, sizeof(in));
    in.s = &stream0;
    in.legacy_reader = aux.legacy_reader;
    /* -1 overrides both the default and an explicit decode-worker setting. */
    if (!aux.legacy_reader && !no_mt_io) {
        const bool any_pair = mem_streams_any_layout(&aux, MEM_LAYOUT_PE2);
        const bool any_single = mem_streams_any_layout(&aux, MEM_LAYOUT_SE)
                                || mem_streams_any_layout(&aux, MEM_LAYOUT_INTERLEAVED);
        bgzf_decode_threads(opt->n_threads, any_single, any_pair, aux.bgzf_threads);
        in.bgzf_threads = aux.bgzf_threads[stream0.layout == MEM_LAYOUT_PE2];
    }

    /* Cohort slicing. The first batch's read overlaps nothing -- the compute
     * pipeline has nothing to chew on until it lands -- and with the cap now
     * opt-in that first read is `chunk_size * n_threads` bases, the largest
     * single unhidden cost in the run. Reading the FIRST cohort as a geometric
     * ramp lets compute start on the first slice -- cohort_ramp_first bases,
     * 16 Mbase by default, independent of -t -- while the rest is still
     * arriving.
     *
     * This does not move the cohort boundary, so mem_pestat sees exactly the
     * read set it would have seen otherwise and the output is unchanged. See
     * the slice-target clamp in the read step for why the boundary is preserved
     * even though each read overshoots its request.
     *
     * Steady-state cohorts stay single-slice: once the pipeline is full,
     * read(N+1) already overlaps compute(N), so slicing them would only add
     * kt_for passes and shrink the SIMD batches for no overlap gain. */
    {
        int64_t slices = cohort_slices;
        /* Validated like BWA_MEM3_CHUNK_CAP, and non-fatal for the same reason
         * (the documented default still applies): a bare atoll turns a typo into 0,
         * which means "no slicing" -- silently disabling the thing the variable
         * was set to configure. An empty value leaves the CLI/default alone. */
        const char *cs_env = getenv("BWA_MEM3_COHORT_SLICES");
        if (cs_env && *cs_env) {
            if (parse_bounded_i64(cs_env, 0, COHORT_SLICES_MAX, &slices) != 0)
                bseq_diag_printf("WARNING: BWA_MEM3_COHORT_SLICES='%s' is not an "
                                "integer in 0..%d; ignoring it and using %lld\n",
                        cs_env, (int)COHORT_SLICES_MAX, (long long)slices);
        }
        /* -p classifies a whole batch before it aligns any of it: the batch's
         * single-end reads are aligned first and its pairs second, from two
         * separate arrays. The sliced path aligns one array in input order and
         * pairs it whole, so it cannot take a mixed batch. (Neither the cuts
         * nor the default tie-break ids stand in the way: the readers cut -p
         * input only between templates, and mem_index_id counts templates.
         * Under --compat they still do: those ids start the pairs after the
         * whole batch's single-end reads.) Fall back to un-sliced cohorts. */
        if (mem_streams_any_layout(&aux, MEM_LAYOUT_INTERLEAVED)) {
            if (slices > 0)
                bseq_diag_printf("[M::%s] -p (smart pairing) is incompatible with "
                        "cohort slicing; reading each batch in one slice\n", __func__);
            slices = 0;
        }
        aux.cohort_slices = slices > 0 ? slices : 0;
        /* Stress knob for test/regression/cohort_slice_identity.sh: slice every
         * cohort, not just the first, so a small input exercises the accumulator
         * and the boundary clamp many times over. Deliberately env-only -- it
         * trades throughput for coverage and is not a mode users should pick. */
        const char *sa_env = getenv("BWA_MEM3_COHORT_SLICE_ALL");
        aux.cohort_slice_all = (sa_env && *sa_env && strcmp(sa_env, "0") != 0) ? 1 : 0;
        if (aux.cohort_slice_all && aux.cohort_slices > 0)
            bseq_diag_printf("[M::%s] BWA_MEM3_COHORT_SLICE_ALL set: slicing every "
                    "cohort (stress mode; slower)\n", __func__);

        /* Ramp growth ratio. Env override for sweeps, as with the slice count.
         * A ratio at or below 1 would shrink the ramp rather than grow it, so it
         * cannot reach the cohort at all; that is user error, not a mode, and the
         * default is restored rather than reading the input in equal dribbles. */
        double ramp_ratio = cohort_ramp_ratio;
        const char *rr_env = getenv("BWA_MEM3_COHORT_RAMP_RATIO");
        if (rr_env && *rr_env) {
            /* Parsed exactly like --cohort-ramp-ratio, and for the same reason:
             * atof() accepts a prefix, so '1.5x' silently becomes 1.5 and
             * 'abc' becomes 0.0. The 0.0 case would at least surface via the
             * `<= 1` guard below, but as a ratio the user never typed. Only
             * PARSEABILITY is checked here -- the `<= 1` range check stays
             * below, shared with the CLI value, because it is a documented
             * fallback rather than an error. */
            if (parse_full_double(rr_env, &ramp_ratio, false) != 0)
                bseq_diag_printf("WARNING: BWA_MEM3_COHORT_RAMP_RATIO='%s' is not "
                                "a number; ignoring it and using %.2f\n",
                        rr_env, ramp_ratio);
        }
        /* Spelled as the negation of the ACCEPT condition, not `<= 1.0`, so NaN
         * lands here too: strtod("nan") parses cleanly and every comparison
         * against NaN is false, so `<= 1.0` would wave it through as a valid
         * ratio. It would then poison the ramp -- prev * NaN is NaN, which is
         * neither >= task_size nor convertible to int64_t, putting the ramp back
         * on the undefined conversion the saturation in the read step exists to
         * avoid. A ratio that cannot grow the ramp is user error either way. */
        if (!(ramp_ratio > 1.0)) {
            bseq_diag_printf("[M::%s] a cohort ramp ratio of %.3f would never grow "
                    "the ramp to the cohort; using %.2f\n",
                    __func__, ramp_ratio, cohort_ramp_ratio_default);
            ramp_ratio = cohort_ramp_ratio_default;
        }
        aux.cohort_ramp_ratio = ramp_ratio;

        /* First-slice size, also env-overridable for sweeps. 0 selects the old
         * fractional shape (task_size / ratio^depth), which is what makes an
         * exact A/B against the pre-absolute behaviour possible; negative is
         * meaningless, so it is treated as 0 rather than silently clamped. */
        int64_t ramp_first = cohort_ramp_first;
        const char *rf_env = getenv("BWA_MEM3_COHORT_RAMP_FIRST");
        if (rf_env && *rf_env) {
            /* Validated exactly like --cohort-ramp-first. Without this, the env
             * spelling reintroduces the bug the flag's validation exists to
             * prevent: atoll("16M") is 16, a positive value, so
             * BWA_MEM3_COHORT_RAMP_FIRST=16M would silently request a SIXTEEN
             * BYTE first slice instead of 16 Mbases. Non-fatal here, unlike the
             * flag -- the same choice BWA_MEM3_CHUNK_CAP and
             * BWA_MEM3_COHORT_SLICES make above. */
            if (parse_bounded_i64(rf_env, 0, INT64_MAX, &ramp_first) != 0)
                bseq_diag_printf("WARNING: BWA_MEM3_COHORT_RAMP_FIRST='%s' is not "
                                "a non-negative integer number of bases; ignoring "
                                "it and using %lld\n",
                        rf_env, (long long)ramp_first);
        }
        aux.cohort_ramp_first = ramp_first > 0 ? ramp_first : 0;
    }
    bseq_diag_install(NULL);

    /* First-slice prefetch: open the inputs and run the first read step now,
     * on their own thread, so both overlap the index load (preread_main;
     * joined by the pipeline's first read step). Without the thread the inputs
     * are opened after the load and the pipeline reads the first slice itself,
     * as before. It is not used:
     *  - under --legacy-reader, whose reader prints and exits on its own
     *    (preread_t);
     *  - under --profile: the stage profiler is armed after the load, and the
     *    first chunk's read must be timed by it like every other;
     *  - under --huge-pages: mimalloc's 1 GB-page reservation is sized for the
     *    index and is open to every thread's allocations, so read buffers
     *    allocated while the index loads could take pages meant for it.
     *  - when an input is a `<cmd` producer or a URL (preread_eligible): their
     *    open starts a process or prints, so it stays after the load.
     *  - in a split run (dist): its driver supplies the reads and main_mem
     *    opens no input.
     * The invariant: a failed index load calls exit(), which runs static
     * destructors while the thread may still be parsing (or blocked on a
     * quiet input), so the thread must not touch anything exit() tears down. */
    {
        int want_preread = dist == NULL && !aux.legacy_reader && !want_huge_pages && preread_eligible(&in);
#ifdef STAGE_PROF
        if (profile_path && profile_path[0]) want_preread = 0;
#endif
        if (want_preread) {
            memset(&g_preread, 0, sizeof(g_preread));
            g_preread.aux = &aux;
            g_preread.in = &in;
            g_preread.hold = preread_hold_default(ref_prefix, &g_preread.hold_shm);
            g_preread.started = (pthread_create(&g_preread.tid, NULL, preread_main, &g_preread) == 0);
        }
    }

    /* Load bwt2/FMI index */
    uint64_t tim = __rdtsc();
    const double wall_index0 = realtime();

    aux.fmi = mem_fmi_open(ref_prefix, want_low_memory != 0, want_compact_occ != 0, __func__);
    /* D3 dual-index: the FM-index AND its BNS/PAC come from the `.meth` SEED prefix.
     * The seed BNS is required to decode seed positions into (seed contig, local pos,
     * strand): the seed reference has the f/r-doubled contig layout (r0,f0,r1,f1,...).
     * Seed contigs are remapped to ORIGINAL coordinates arithmetically
     * (orig_tid = seed_rid/2; hypothesis = seed_rid & 1; pos preserved). The ORIGINAL
     * reference's BNS/PAC are loaded separately as the remap/extension target in the
     * extension phase (NOT a replacement of the seed BNS). */
    /* D3 --meth: load the SEED index's FM + bns but NOT its pac. The seed pac is
     * never read in --meth (extension/scoring/mate-rescue use meth_orig_pac);
     * skipping it saves ~1.6 GB on hg38. Outside --meth, load the pac as before. */
    /* Opt-in --huge-pages: load_index maps the occurrence table on 1 GB pages
     * from the host's hugetlb pool (the SA samples stay on the default
     * allocation), falling back to the default allocation when it cannot. See
     * bwa_hugepages.{h,cpp}, issue #402. */
    aux.fmi->load_index(/*load_pac=*/!opt->meth_mode, /*n_threads=*/opt->n_threads,
                        /*build_seed_jump=*/true,
                        want_huge_pages ? BWAMEM_HUGETLB_ON : BWAMEM_HUGETLB_OFF);
    preread_go();   /* a first-slice read held for the load starts here */
    aux.shm_base = aux.fmi->shm_attached_base();
    /* Report the LOADED sample rate, not the compile-time SA_COMPX default:
     * a `bwa-mem3 index -u INT`-built index (or one attached from shm) can
     * differ from it, and this is the first point after load_index() where
     * aux.fmi->sa_compx reflects the real value (disk path: tail-detected
     * in load_index; shm path: read from the packed FMI_SCALARS section). */
    #if SA_COMPRESSION
    fprintf(stderr, "* SA compression enabled with xfactor: %d\n", 1 << (int)aux.fmi->sa_compx);
    #endif
    tprof[TPROF_FMI][0] += __rdtsc() - tim;
    const double wall_index1 = realtime();

    mem_init_lockstep(aux.fmi, opt->n_threads, __func__);

    /* D3: load the ORIGINAL reference's bns/pac as resident handles for the
     * (future) extension/scoring phase — distinct from the seed FM-index above.
     * The seed BNS (aux.fmi->idx->bns) is the f/r-doubled converted reference
     * used to decode seed positions; these handles are the un-converted original
     * (real chrom names, N contigs) that extension will score against. No
     * consumer yet (extension is behind the meth-mode checkpoint below); this is
     * a load-only building block. Freed on every exit path the seed index is. */
    if (opt->meth_mode && meth_orig_ref_prefix != NULL) {
        if (mem_meth_attach_orig_ref(aux.fmi, meth_orig_ref_prefix, ref_prefix, opt->n_threads,
                                     &aux.meth_orig_bns, &aux.meth_orig_pac, __func__) != 0) {
            mem_drop_inputs_or_exit(aux);
            delete aux.fmi;
            free(opt);
            if (out_opened) fclose(aux.fp);
            return 1;
        }
    }

    /* D3 (--meth, PR-3): the early-return seeding checkpoint is REMOVED — the
     * pipeline now runs end to end. Seeds generated against the `.meth` seed
     * FM-index are remapped to ORIGINAL coordinates + an OT/OB hypothesis inside
     * mem_chain_seeds (see meth_seed_to_orig), and chaining/extension/pairing/
     * mate-rescue/output all operate against the ORIGINAL bns/pac carried on
     * worker_t::meth_orig_* (the original reference bases are pac-fetched from
     * `.pac` on demand; no unpacked `.0123` is loaded for either the seed or the
     * original — see below).
     * Extension and mate-rescue score the ORIGINAL read against the original
     * reference with the per-hypothesis asymmetric OT/OB matrix (PR-4 + A1: the
     * batched extension partitions a mixed PE batch by hypothesis; mate rescue
     * routes meth pairs through the scalar ksw_align2 path). The projected read is
     * used only for seeding against the `.meth` FM-index. */
    /* pac-fetch: reconstruct the ORIGINAL reference from its `.pac` on demand
     * (bns_get_seq_v2's ref_string==NULL path) instead of loading the unpacked
     * `.0123` (~6.4 GB on hg38). This is the only reference path: `index` no
     * longer builds `.0123` and `mem` never reads it (byte-identical to the
     * historical `.0123` load, verified on plain + --meth incl. batched rescue). */
    if (opt->meth_mode && meth_orig_ref_prefix != NULL) {
        fprintf(stderr,
                "[bwa-mem3:--meth] pac-fetch: original reference unpacked from "
                ".pac on demand (.0123 not loaded).\n");
    }

    // reference bases are pac-fetched from .pac on demand; no .0123 is loaded
    tim = __rdtsc();
    uint64_t timer;
    if (opt->meth_mode) {
        /* D3 --meth: the SEED `.0123` is dead weight (~13 GB on hg38). Every
         * downstream consumer reads the ORIGINAL unpacked reference via
         * mem_aln_ref_string()/mmc.ref_string (= meth_orig_ref_string, loaded
         * above); seeding uses the FM-index, not the unpacked seed `.0123`. So
         * skip loading it entirely and poison aux.ref_string to NULL — any
         * consumer that bypasses the mem_aln_* helpers will then crash loudly
         * rather than silently read seed bases at original coordinates. */
        ref_string             = NULL;
        aux.ref_string         = NULL;
        aux.ref_string_is_shm  = 0;
        timer = __rdtsc();
        fprintf(stderr, "* [--meth] seed reference `.0123` not loaded "
                "(extension uses the original reference)\n");
    } else {
        /* plain pac-fetch: unpack the original reference from `.pac` on demand
         * (bns_get_seq_v2's ref_string==NULL path). idx->pac is resident on both
         * the disk path (load_pac=true) and the shm-attach path (aliases the
         * staged PAC section). aux.ref_string==NULL routes every consumer —
         * extension + batched mate rescue — to pac-fetch (the rescue copies each
         * window into seqBufRef in-iteration, so the single-live-window contract
         * holds). −6.4 GB on hg38, byte-identical. */
        ref_string             = NULL;
        aux.ref_string         = NULL;
        aux.ref_string_is_shm  = 0;
        timer = __rdtsc();
        fprintf(stderr, "* pac-fetch: reference `.0123` not loaded; "
                "unpacking original bases from .pac on demand\n");
    }
    tprof[TPROF_REF_IO][0] += timer - tim;

    if (ignore_alt)
        for (i = 0; i < aux.fmi->idx->bns->n_seqs; ++i)
            aux.fmi->idx->bns->anns[i].is_alt = 0;
    /* --alt-project: load the full .alt alignments (bns only kept the names).
     * alt_lift owns the table and frees it when main_mem returns, on every path;
     * opt->alt_lift only points at it. */
    std::unique_ptr<alt_lift_t, decltype(&alt_lift_destroy)> alt_lift(nullptr, alt_lift_destroy);
    if (alt_project) {
        const bntseq_t *alt_bns = opt->meth_mode ? aux.meth_orig_bns : aux.fmi->idx->bns;
        if (alt_bns == NULL) {
            fprintf(stderr, "[E::%s] --alt-project requires the original reference metadata\n", __func__);
            mem_drop_inputs_or_exit(aux);
            meth_orig_ref_free_handles(&aux);
            delete aux.fmi;
            free(opt);
            if (out_opened) fclose(aux.fp);
            return 1;
        }
        alt_lift_exclude_stats_t exclude_stats = {};
        if (alt_project_exclude_bed) {
            char exclude_error[512];
            alt_lift.reset(alt_lift_load_excluded(alt_path, alt_bns, alt_project_exclude_bed,
                                                  &exclude_stats, exclude_error, sizeof(exclude_error)));
            bool refused = true;
            if (!alt_lift)
                fprintf(stderr, "[E::%s] %s: %s\n", __func__,
                        exclude_stats.failed == ALT_LIFT_INPUT_SIDECAR ? "--alt-project" : "--alt-project-exclude-bed",
                        exclude_error);
            else if (alt_lift->n_lift == 0 && exclude_stats.excluded == 0)
                refused = false;   /* no usable line at all: the established error below, ahead of the
                                  * empty-BED check so that error is not masked */
            else if (exclude_stats.merged_intervals == 0)
                fprintf(stderr, "[E::%s] --alt-project-exclude-bed %s has no nonempty intervals "
                        "(%ld zero-width ignored), so it would exclude nothing; omit the option "
                        "for unrestricted projection\n", __func__, alt_project_exclude_bed,
                        exclude_stats.zero_width_intervals);
            else if (alt_lift->n_lift == 0)
                fprintf(stderr, "[E::%s] --alt-project-exclude-bed %s excludes all %ld usable ALT "
                        "alignments in %s, so nothing would be projected. Omitting --alt-project "
                        "gives ordinary ALT-aware mapping, not primary-only mapping\n", __func__,
                        alt_project_exclude_bed, exclude_stats.excluded, alt_path);
            else if (exclude_stats.excluded == 0)
                fprintf(stderr, "[E::%s] --alt-project-exclude-bed %s excludes no usable ALT "
                        "alignment in %s (no primary footprint overlaps its %ld merged interval(s)); "
                        "omit the option for unrestricted projection\n", __func__,
                        alt_project_exclude_bed, alt_path, exclude_stats.merged_intervals);
            else
                refused = false;
            if (refused) {
                mem_drop_inputs_or_exit(aux);
                meth_orig_ref_free_handles(&aux);
                delete aux.fmi;
                free(opt);
                if (out_opened)
                    fclose(aux.fp);
                return 1;
            }
        } else {
            alt_lift.reset(alt_lift_load(alt_path, alt_bns));
        }
        if (!alt_lift || alt_lift->n_lift == 0) {
            if (!alt_lift)
                fprintf(stderr, "[E::%s] --alt-project: cannot read %s: %s\n", __func__, alt_path, strerror(errno));
            else
                fprintf(stderr, "[E::%s] --alt-project: no ALT contig in %s has a usable alignment "
                        "(see any [W::alt_lift_load] warnings above for the lines it skipped)\n",
                        __func__, alt_path);
            mem_drop_inputs_or_exit(aux);
            meth_orig_ref_free_handles(&aux);
            delete aux.fmi;
            free(opt);
            if (out_opened)
                fclose(aux.fp);
            return 1;
        }
        fprintf(stderr, "[M::%s] alt-project: %d ALT contigs lift onto the primary assembly\n", __func__, alt_lift->n_lift);
        if (alt_project_exclude_bed)
            fprintf(stderr, "[M::%s] alt-project: exclusion BED %s: input=%ld merged=%ld zero_width=%ld "
                    "excluded=%ld retained=%d\n", __func__, alt_project_exclude_bed,
                    exclude_stats.input_intervals, exclude_stats.merged_intervals,
                    exclude_stats.zero_width_intervals, exclude_stats.excluded, alt_lift->n_lift);
        opt->alt_lift = alt_lift.get();
        opt->alt_project_primary = alt_project == 2;
        const char *pair_gap = getenv("BWAMEM3_ALT_PROJECT_PAIR_GAP");
        opt->alt_project_pair_gap = pair_gap && strcmp(pair_gap, "1") == 0;
        if (opt->alt_project_pair_gap)
            fprintf(stderr, "[M::%s] experimental alt-project: paired confidence gap\n", __func__);
    }
    /* Snapshot the --meth .alt marks before -j clears them below: the prune loses
     * the primary-assembly hit of a read from an ALT copy either way. */
    std::unique_ptr<uint8_t[]> meth_prune_alt = mem_meth_prune_alt_marks(opt, aux.meth_orig_bns);
    opt->meth_prune_alt = meth_prune_alt.get();
    /* Every option set since mem_stream_init goes into each input's copy of the
     * options here; one set in *opt alone never reaches that input's batches.
     * These fields only, not a fresh copy: the first-slice prefetch may be
     * reading the copy's other fields, and the copy carries the stream's own
     * pairing flags. The prefetch reads none of these four (preread_t). */
    for (int k = 0; k < aux.n_streams; ++k) {
        mem_opt_t &so = aux.streams[k].opt;
        so.alt_lift             = opt->alt_lift;
        so.alt_project_primary  = opt->alt_project_primary;
        so.alt_project_pair_gap = opt->alt_project_pair_gap;
        so.meth_prune_alt       = opt->meth_prune_alt;
    }
    /* D3 (--meth, PR-3): --ignore-alt clears is_alt on the SEED bns above, but
     * --meth chaining/extension/output read is_alt from the ORIGINAL bns
     * (aux.meth_orig_bns) — mirror the clear there so --ignore-alt takes effect
     * in --meth. (Original genome indexes rarely carry ALT contigs, but keep the
     * two views consistent.) */
    if (ignore_alt && opt->meth_mode && aux.meth_orig_bns != NULL)
        for (i = 0; i < aux.meth_orig_bns->n_seqs; ++i)
            aux.meth_orig_bns->anns[i].is_alt = 0;

    /* READS file operations: open the inputs here, after the index and the
     * --meth original reference have loaded, as main_mem always has, or take
     * them from the prefetch thread, which opened them during the load
     * (mem_open_inputs), and report a failure. A split run opens none (and
     * started no prefetch): its driver gives the pipeline its reads, and
     * in.err stays MEM_IN_OK. */
    if (dist != NULL) { /* nothing to open */ }
    else if (g_preread.started) preread_wait_open();
    else mem_open_inputs(&in);
    if (in.err != MEM_IN_OK) {
        preread_join();   /* the thread returns once the open fails */
        fprintf(stderr, "[%s] %s\n", k_open_error_hdr, mem_open_error(&in).c_str());
        free(opt);
        if (out_opened) fclose(aux.fp);
        delete aux.fmi;
        return 1;
    }
    if (stream0.pe_ignored && (dist == NULL || dist->rank == 0))   /* every rank ignores it; the root says so */
        fprintf(stderr, "[W::%s] when '-p' is in use, the second query file is ignored.\n",
                __func__);

    /* Reject a bad SAM-item override before opening output or aligning ordinary
     * paired input. Smart pairing may classify every read as single-end, so it
     * resolves the override only if a classified PE pass actually needs it.
     * A two-file input's cohort leaves its records to the pairing step
     * (mem_cohort_emits_in_align) exactly when no -I pestat is given. */
    if (aux.pes0 == NULL && mem_streams_any_layout(&aux, MEM_LAYOUT_PE2))
        (void) mem_xbatch_sam_resolve(0);

    /* The rows' @RG lines, after those of -H. Added here, once the error exits
     * above are past, since those do not free hdr_line. */
    for (const std::string &line : fastq_list.rg_lines) hdr_line = bwa_insert_header(line.c_str(), hdr_line);
    /* Look up optional per-index header records (<prefix>.hdr or
     * <baseprefix>.dict) once and route them into both output paths. The
     * SAM text path merges these with user -H per lh3/bwa#348 precedence;
     * the --bam path forwards them to htslib's sam_hdr_add_lines so the
     * rich @SQ (AS/M5/SP/AH/…) also makes it into the BAM header.
     *
     * Skipped entirely under a compat target: the sidecar is a bwa-mem3-only
     * feature (a port of lh3/bwa#348, which lh3 closed unmerged), so neither
     * bwa nor bwa-mem2 has anything to load. Its @SQ block adds M5/AS/UR/SP
     * that no upstream emits, and on the bench hg38 index its @HD as well.
     * Skipping restores the generated bare SN/LN @SQ block -- including the
     * AH:* on ALT contigs that both upstreams emit -- which is exactly the
     * target output. */
    char *idx_hdr_lines = opt->compat->read_sidecar
                        ? bwa_load_hdr_from_index(ref_prefix)
                        : NULL;
    /* A sidecar @SQ block that omits AH on ALT contigs silently strips ALT
     * status from the output. We do not rewrite it (it is authoritative --
     * see the function's comment), but we do say so. Not reached under a
     * compat target: idx_hdr_lines is NULL there and @SQ is regenerated from
     * bns, AH included. Skipped under --alt-project primary, whose header
     * leaves the ALT @SQ out, so their AH does not matter. */
    if (idx_hdr_lines != NULL && !opt->meth_mode && !bwa_hdr_primary_only)
        bwa_warn_sidecar_missing_AH(aux.fmi->idx->bns, idx_hdr_lines, ref_prefix);
    /* --meth only: the original (pre-c2t) reference's .hdr/.dict sidecar, for
     * @SQ M5/UR enrichment and @CO/@PG/@RG pass-through in meth_bam_writer_open
     * (minus any @RG/@PG the user's -R/-H redeclares by ID).
     * NULL outside --meth or when the original has no sidecar.
     *
     * Deliberately NOT gated on opt->compat->read_sidecar, unlike the load
     * above: --compat with --meth is rejected during option validation (see the
     * guard earlier in this function), so this load is unreachable under any
     * compat target. If that exclusion is ever relaxed, this needs the gate. */
    char *meth_orig_hdr_lines = (meth_orig_ref_prefix != NULL)
                                ? bwa_load_hdr_from_index(meth_orig_ref_prefix)
                                : NULL;

    /* Output path. --meth picks the WRITER (it owns the meth @SQ/@PG header and
     * the bam1_t overlay); --bam picks the CONTAINER within whichever writer.
     *  - --meth [--bam]: open meth_bam_writer, which serializes its bam1_t to
     *    BGZF under --bam and to SAM text without it. Honors -o/-f or stdout.
     *  - --bam (no --meth): open generic bam_writer; htslib writes its own
     *    @HD + @SQ + @PG header. Honors -o/-f or stdout.
     *  - SAM text (no --meth, no --bam): open -o/-f path (if any) as a FILE*;
     *    bwa_print_sam_hdr2. Note the meth writer claims -o itself in the first
     *    branch, so this fopen stays unreachable under --meth. */
    bam_writer_t *bam_writer = NULL;
#ifdef DISABLE_OUTPUT
    /* profile-build (-DDISABLE_OUTPUT) skips ALL filesystem-touching output
     * code so wall-clock measurements aren't gated on disk speed. The
     * per-record write sites below are also #ifndef-guarded; this block
     * additionally skips writer open + header emit so a non-writable -o
     * (or read-only fs) doesn't fail before compute begins. */
    aux.bam_writer = NULL;
    g_meth_bam_writer = NULL;
    if (opt->meth_mode) {
        /* D3 (PR-5): output is native original-alphabet. RNAME/POS/XM/XG all
         * derive from the ORIGINAL bns/pac (loaded into aux.meth_orig_bns/pac
         * by PR-1) and the per-alignment hypothesis — no f/r chrom map, no
         * un-converted ref view. The per-record path needs only the original
         * pac global (the original bns reaches it via mem_aln_bns()). With
         * output disabled there is no writer to open, but the global must still
         * be set so meth_mem_aln_to_bam builds correct XM/coords. Mirror the
         * non-DISABLE_OUTPUT guard below: a NULL original bns/pac (e.g. the
         * degenerate "prefix too long" path never loaded the handles) would
         * otherwise let chaining run against a NULL original reference and
         * silently corrupt coordinates. */
        if (aux.meth_orig_bns == NULL || aux.meth_orig_pac == NULL) {
            fprintf(stderr, "ERROR: meth: original reference (bns/pac) not loaded\n");
            mem_drop_inputs_or_exit(aux);
            free(opt);
            delete aux.fmi;
            return 1;
        }
        g_meth_orig_pac = aux.meth_orig_pac;
    }
    (void)is_o;
    (void)hdr_line;
    (void)idx_hdr_lines;
    (void)meth_orig_hdr_lines;
    (void)out_path;
#else
    if (opt->meth_mode) {
        /* D3 (PR-5): native original-alphabet output. The @SQ header is built
         * straight from the ORIGINAL (un-converted) bns (aux.meth_orig_bns),
         * and the per-record path consults the original pac (g_meth_orig_pac)
         * for XM:Z; alignments already carry original rids/coords (PR-3) and the
         * hypothesis (XG strand), so there is no f/r chrom map and no
         * un-converted ref fold. */
        if (aux.meth_orig_bns == NULL || aux.meth_orig_pac == NULL) {
            fprintf(stderr, "ERROR: meth: original reference (bns/pac) not loaded\n");
            mem_drop_inputs_or_exit(aux);
            free(opt);
            delete aux.fmi;
            return 1;
        }
        g_meth_orig_pac = aux.meth_orig_pac;
        const char *meth_out_path = is_o ? out_path : "-";
        extern char *bwa_pg;
        /* meth_orig_hdr_lines is the *original* reference's .hdr/.dict sidecar;
         * the writer enriches each @SQ with its M5/UR tags and forwards
         * @CO/@PG/@RG provenance, except an @RG/@PG that hdr_line redeclares
         * by ID. */
        errno = 0;
        g_meth_bam_writer = meth_bam_writer_open(meth_out_path, aux.meth_orig_bns,
                                                 bwa_pg, NULL,
                                                 hdr_line, meth_orig_hdr_lines,
                                                 opt->bam_mode, opt->bam_level,
                                                 opt->bam_threads);
#ifndef DISABLE_OUTPUT
        /* --meth writes SAM text through htslib, whose output buffer is st_blksize (4 KiB for
         * a file or pipe): one write(2) per 4 KiB on the write step. Give it the plain SAM
         * path's buffer (BWA_MEM3_OUT_BUFFER, above). A BAM container keeps htslib's. */
        if (g_meth_bam_writer != NULL && !opt->bam_mode)
            meth_bam_writer_set_text_buffer(g_meth_bam_writer, mem_sam_out_buffer_bytes());
#endif
        if (g_meth_bam_writer == NULL) {
            /* Opening also writes the header, so a full disk fails here on a small run. */
            fprintf(stderr, "ERROR: meth: failed to open or write the %s output '%s': %s\n",
                    opt->bam_mode ? "BAM" : "SAM", meth_out_path,
                    bwa_output_strerror("unknown error"));
            g_meth_orig_pac = NULL;
            mem_drop_inputs_or_exit(aux);
            free(opt);
            delete aux.fmi;
            return 1;
        }
    } else if (opt->bam_mode) {
        const char *bam_path = is_o ? out_path : "-";
        extern char *bwa_pg;
        /* Same header as the SAM path (bwa_build_sam_hdr), which also
         * applies the -H @SQ precedence over the index sidecar. */
        errno = 0;
        bam_writer = bam_writer_open(bam_path, aux.fmi->idx->bns,
                                     idx_hdr_lines, hdr_line,
                                     bwa_pg, opt->bam_level, opt->compat,
                                     opt->bam_threads);
        if (bam_writer == NULL) {
            /* Opening also writes the header, so a full disk can fail here. */
            fprintf(stderr, "ERROR: failed to open BAM writer at '%s': %s\n", bam_path,
                    bwa_output_strerror("unknown error"));
            mem_drop_inputs_or_exit(aux);
            free(opt);
            delete aux.fmi;
            return 1;
        }
        aux.bam_writer = bam_writer;
    } else {
        aux.bam_writer = NULL;
        if (dist != NULL) {
            /* Every rank writes the header to the driver's stream; the root's
             * is the one written out (header_done). */
            aux.fp = dist->open_output(dist->ctx, is_o ? out_path : NULL);
            if (aux.fp == NULL) {
                (void)dist->finish(dist->ctx);
                free(opt);
                delete aux.fmi;
                return 1;
            }
            if (is_o) g_sam_out_name = out_path;
        } else if (is_o) {   /* unset for -o -, which is stdout as under --bam and --meth */
            aux.fp = fopen(out_path, "w");
            if (aux.fp == NULL) {
                fprintf(stderr, MEM_OUT_OPEN_ERROR, out_path);
                mem_drop_inputs_or_exit(aux);
                free(opt);
                delete aux.fmi;
                return 1;
            }
            out_opened = true;
            g_sam_out_name = out_path;
        }
        /* A split run's stream is the driver's, which sets its own buffer. */
        if (dist == NULL) mem_set_sam_out_buffer(aux.fp);
        bwa_print_sam_hdr2(aux.fmi->idx->bns, idx_hdr_lines, hdr_line, aux.fp,
                           opt->compat, g_sam_out_name);
        /* An error on a pipeline thread ends the SAM text on a whole record
         * (err_fatal_quick); cleared once the pipeline has ended, before the
         * close. Not for a split run: its stream holds the text of batches,
         * which the driver writes only once they are whole. */
        if (dist == NULL) err_fatal_quick_output(aux.fp);
        if (dist != NULL && dist->header_done(dist->ctx) != 0) {
            (void)dist->finish(dist->ctx);
            free(opt);
            delete aux.fmi;
            return 1;
        }
    }
#endif

    /* The batch and cohort-slice notices, held back above. */
    bseq_diag_replay(&settings_notes);
    bseq_diag_free(&settings_notes);

    /* -v 4 only, like cohort_reserve: lets a test tell that the BGZF decode
     * workers started (or not), which the output and the default stderr never
     * show. Printed here, on this thread, after the output is open: the
     * prefetch thread may still be starting them (preread_wait_workers), and
     * an -o error must not wait for that. */
    if (bwa_verbose >= 4 && !aux.legacy_reader) {
        preread_wait_workers();
        if (stream0.fr2 != NULL)
            fprintf(stderr, "[0000] bgzf_threads: %d and %d decode workers started\n",
                    in.bgzf_started[0], in.bgzf_started[1]);
        else
            fprintf(stderr, "[0000] bgzf_threads: %d decode workers started\n", in.bgzf_started[0]);
    }

    /* Pipeline depth. The 3-step pipeline (read / process / write) is gated by
     * how many of those steps can run at once. With 2 workers only 2 of the 3
     * run concurrently, so the single I/O-side worker serialises read(N+1) and
     * write(N-1) around the compute worker; at high thread counts that
     * read+write chain, not compute, binds the wall. A 3rd worker lets
     * read || process || write triple-overlap. It is not oversubscription: the
     * step mutex still admits only one worker into the compute step at a time,
     * so the extra worker only ever does single-threaded I/O. Cost is one more
     * chunk in flight. -1 (no_mt_io) forces single-threaded I/O as before. */
    const int pipe_workers = no_mt_io ? 1 : (opt->n_threads > 2 ? 3 : opt->n_threads);

    double sp_t0 = 0.0;
#ifdef STAGE_PROF
    /* stage_prof: arm per-chunk read/process/write profiling if --profile given */
    if (profile_path && profile_path[0]) {
#if defined(__x86_64__) || defined(_M_X64)
        const char *sp_arch = "x86_64";
#elif defined(__aarch64__) || defined(__arm64__)
        const char *sp_arch = "arm64";
#else
        const char *sp_arch = "unknown";
#endif
        const char *sp_in = fastq_list_path != NULL ? fastq_list_path : argv[optind + 1];
        sp_init(profile_path, "bwa-mem3", PACKAGE_VERSION, sp_arch, opt->n_threads,
                opt->bam_mode ? "bam" : "sam",
                opt->bam_mode ? opt->bam_level : -1, sp_in);
        sp_set_workers(pipe_workers);   /* pipeline depth (process() arg) */
        sp_t0 = sp_wall();
    }
#endif

    tim = __rdtsc();
    const double wall_process0 = realtime();

#ifdef BWAMEM3_TESTING
    testing_parse_write_delay_ms();
    aux.item_hooks = testing_item_hooks(&aux);   /* NULL in a split run (mem_dist_select) */
#endif
    /* Relay process function; a split run's driver runs it on its own
     * batches. */
    int dist_failed = 0;
    if (dist != NULL) {
        mem_dist_run_t dist_run = {&aux, stream0.fn1, stream0.fn2, pipe_workers, mem_dist_run_pipeline};
        dist_failed = dist->run(dist->ctx, &dist_run) != 0;
    } else {
        process(&aux, pipe_workers);
    }
    err_fatal_quick_output(NULL);

    tprof[TPROF_PROCESS][0] += __rdtsc() - tim;
    const double wall_process1 = realtime();

    if (sp_enabled()) {
        struct rusage ru; getrusage(RUSAGE_SELF, &ru);
#ifdef __linux__
        double rss_mb = (double)ru.ru_maxrss / 1024.0;          /* Linux: ru_maxrss is KiB */
#else
        double rss_mb = (double)ru.ru_maxrss / (1024.0*1024.0); /* macOS/BSD: ru_maxrss is bytes */
#endif
        /* mean_cores_busy is computed inside sp_finish from per-chunk proc_cpu */
        sp_finish(sp_wall() - sp_t0, 0.0, rss_mb);
    }

    /* Close meth BAM writer BEFORE free(opt) — opt->meth_mode is checked here. */
    int meth_mode_local = opt->meth_mode;

    // free memory
    int32_t nt = opt->n_threads;
    if (!aux.ref_string_is_shm) {
        _mm_free(ref_string);
    }
    /* When ref_string aliases shm, the segment is owned by the loader
     * process; the kernel reclaims the mapping at process exit. */
    free(hdr_line);
    free(idx_hdr_lines);
    free(meth_orig_hdr_lines);
    free(opt);
    // kclose reaps a `<cmd` input producer and returns its non-zero exit status;
    // capture it so a failed producer can't masquerade as a successful run.
    int ko_close_rc = 0, ko2_close_rc = 0;
    /* Nothing is open in a split run, whose driver closed its readers.
     * A --fastq-list run closed all but its last input as it went (mem_next_stream). */
    const mem_stream_t &last = streams.back();
    mem_stream_close(&streams.back(), &ko_close_rc, &ko2_close_rc);
    for (const mem_stream_t &s : streams) {
        if (fastq_list_path == NULL || s.n_processed != 0 || bwa_verbose < 2) continue;
        if (s.fn2 == NULL)
            fprintf(stderr, "[W::%s] %sno reads in `%s'; the row's read group is still in the header\n",
                    __func__, s.opt.source, s.fn1);
        else
            fprintf(stderr, "[W::%s] %sno read pairs in `%s' and `%s'; the row's read group is still in the header\n",
                    __func__, s.opt.source, s.fn1, s.fn2);
    }

    /* BGZF flush + EOF marker errors surface only on close. Propagate to the
     * exit code so a truncated BAM doesn't masquerade as a successful run. */
    int exit_code = dist_failed;
    // Name the failing input and its status (kclose returns the producer's exit
    // code) so a two-input run tells the user which `<cmd` producer died.
    if (ko_close_rc != 0) {
        fprintf(stderr, "ERROR: input command `%s' exited with status %d\n",
                last.fn1, ko_close_rc);
        exit_code = 1;
    }
    if (ko2_close_rc != 0) {
        fprintf(stderr, "ERROR: input command `%s' exited with status %d\n",
                last.fn2, ko2_close_rc);
        exit_code = 1;
    }
    if (meth_mode_local && g_meth_bam_writer != NULL) {
        /* The last buffered records leave here, so a failure is a failed write. */
        errno = 0;
        if (meth_bam_writer_close(g_meth_bam_writer) != 0) {
            fprintf(stderr, "ERROR: failed to write or close the --meth output '%s': %s\n",
                    is_o ? out_path : "-", bwa_output_strerror("write error"));
            exit_code = 1;
        }
        g_meth_bam_writer = NULL;
    }
    /* D3 (PR-5): the original pac global is a borrowed pointer into
     * aux.meth_orig_pac (freed by meth_orig_ref_free_handles below); just
     * clear it. The retired f/r chrom map and un-converted ref fold no longer
     * exist. */
    g_meth_orig_pac = NULL;
    /* The SAM text's last bytes leave here (whatever the FILE still buffers),
     * so a failure here is a failed write: report it and exit non-zero. */
    if (out_opened) {
        if (fclose(aux.fp) != 0) {
            fprintf(stderr, "ERROR: failed to close the output file '%s': %s\n", out_path, strerror(errno));
            exit_code = 1;
        }
    } else if (fflush(aux.fp) != 0) {
        /* A split run's stream is the driver's, whatever the destination. */
        if (dist != NULL)
            fprintf(stderr, "ERROR: failed to write the output '%s': %s\n", is_o ? out_path : "-",
                    strerror(errno));
        else
            fprintf(stderr, "ERROR: failed to write the output (stdout): %s\n", strerror(errno));
        exit_code = 1;
    }
    if (dist != NULL && dist->finish(dist->ctx) != 0)
        exit_code = 1;

    if (bam_writer != NULL) {
        /* The last buffered blocks and the EOF marker leave here, so a failure
         * is a failed write. */
        errno = 0;
        if (bam_writer_close(bam_writer) != 0) {
            fprintf(stderr, "[bam_writer] ERROR: close returned non-zero (failed to write the BAM output '%s'): %s\n",
                    is_o ? out_path : "-", bwa_output_strerror("write error"));
            exit_code = 1;
        }
        aux.bam_writer = NULL;
    }

    // new bwt/FMI
    /* D3 (--meth, PR-3): free the original-reference handles (bns/pac/.0123)
     * alongside the seed FM-index. NULL/no-op outside --meth; idempotent and
     * NULL-safe. Now reached on every run since the seeding checkpoint is gone. */
    meth_orig_ref_free_handles(&aux);
    delete(aux.fmi);

    /* Release the read-memo module scratch (role[]/rep_pair[]/chain buffers).
     * Reached only after the worker pipeline has joined, so no live thread can
     * touch it; without this the one-shot buffers stay reachable-but-unfreed. */
    mem_readmemo_teardown();

    if (alt_project == 2) {
        /* Read ends, not reads: a pair with both ends demoted counts 2. */
        const long n_demoted = mem_alt_primary_demoted();
        fprintf(stderr, "[M::%s] alt-project primary: %ld read end%s had only unlifted ALT hits "
                "and %s written unmapped with OA:Z\n", __func__, n_demoted,
                n_demoted == 1 ? "" : "s", n_demoted == 1 ? "was" : "were");
    }

    /* Display runtime profiling stats */
    tprof[TPROF_MEM][0] = __rdtsc() - tprof[TPROF_MEM][0];
    display_stats(nt);

#ifdef BWA_MEM3_DEBUG_RESCUE_STATS
    /* How the --rescue-kmer anchor gate resolved over the whole run. A wall-time
     * delta is uninterpretable without these: a vote floor tuned too high drives
     * the narrowing rate toward zero while the scan still costs its full pass,
     * which reads as "the optimization did nothing" rather than "the gate
     * rejected everything". Printed unconditionally under the macro so a run with
     * the knob off shows 0/0/0 rather than nothing at all. */
    {
        extern std::atomic<uint64_t> g_rescue_stat_scans;
        extern std::atomic<uint64_t> g_rescue_stat_narrowed;
        extern std::atomic<uint64_t> g_rescue_stat_skipped;
        uint64_t sc = g_rescue_stat_scans.load(std::memory_order_relaxed);
        uint64_t nw = g_rescue_stat_narrowed.load(std::memory_order_relaxed);
        uint64_t sk = g_rescue_stat_skipped.load(std::memory_order_relaxed);
        fprintf(stderr, "[M::%s] rescue-anchor: scans %llu narrowed %llu (%.2f%%) "
                        "skipped %llu (%.2f%%)\n", __func__,
                (unsigned long long)sc, (unsigned long long)nw,
                sc ? 100.0 * (double)nw / (double)sc : 0.0,
                (unsigned long long)sk,
                sc ? 100.0 * (double)sk / (double)sc : 0.0);
    }
#endif

    /* -v 4 only: where the wall time of the run went outside the alignment
     * itself, next to load_index's own phase line. `teardown` ends here, so it
     * leaves out what the process still does after main_mem returns. */
    if (bwa_verbose >= 4)
        fprintf(stderr, "[M::%s] wall (s): setup=%.3f index=%.3f pre_pipeline=%.3f pipeline=%.3f "
                "teardown=%.3f\n", __func__, wall_index0 - wall_main0, wall_index1 - wall_index0,
                wall_process0 - wall_index1, wall_process1 - wall_process0,
                realtime() - wall_process1);

    return exit_code;
}
