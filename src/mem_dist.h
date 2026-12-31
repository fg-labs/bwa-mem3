/* src/mem_dist.h -- the seam through which `bwa-mem3 mem` runs only some of
 * its input's batches, as one of several processes ("ranks") that share a
 * run.
 *
 * In an ordinary run g_mem_dist is NULL and main_mem reads, aligns and writes
 * everything itself. A driver that splits a run over several processes sets
 * g_mem_dist before main_mem runs; main_mem then leaves the inputs and the
 * output to it:
 *
 *   1. before the index loads, a run whose split output could differ from a
 *      single process's is refused on more than one rank: a mode the split
 *      cannot run (mem_dist_unsupported), which on one rank takes the
 *      ordinary path instead, and a run that carries its insert-size estimate
 *      from batch to batch (mem_dist_carries_insert_estimate), which on one
 *      rank goes through the driver as any other run does;
 *   2. main_mem opens no input: the driver gives the pipeline its reads;
 *   3. open_output gives the stream main_mem writes SAM text to (aux.fp), and
 *      every rank writes the header to it, then calls header_done;
 *   4. run replaces process(): it installs the readers and per-item hooks
 *      (ktp_item_hooks_t, src/fastmap.h) in r->aux, calls r->run_pipeline,
 *      and returns once this process's batches are all aligned and handed on;
 *   5. finish ends the output and gives the run's status.
 *
 * Every rank, root included, loads the index and runs the unchanged pipeline
 * on the batches it is given (src/cohort_engine.h). Each callback is called
 * at most once, on main_mem's thread, in the order above. A failed callback
 * (NULL from open_output, non-zero from the others) makes main_mem exit with
 * status 1 without naming the cause, so the driver says why on stderr.
 *
 * Failures, and when finish runs. Once open_output has been called, every
 * path on which main_mem regains control calls finish: after a failed
 * open_output or header_done it calls finish and returns 1, and once run
 * returns (zero or not) it frees what it holds and then calls finish. A
 * failure in main_mem before open_output (an option, input or index error,
 * or a refusal by mem_dist_select) returns 1 with no callback called, so a
 * driver must not need finish to release anything it took before
 * open_output. A failure inside run's pipeline does not return: the engine's
 * hooks (a reader that disagrees with the border search, a failed
 * batch_done), a failed next_batch (which the reader reports as a read
 * error) and a reader error all end the process through err_fatal_quick or
 * err_fatal_reader (utils.h) on a pipeline thread, as an ordinary run ends on
 * the same errors: _exit(EXIT_FAILURE), which runs no atexit handler and no
 * static destructor. finish is not called then, and run never returns. A
 * driver whose peers must learn that this process failed cannot do it in
 * finish: it registers a function that ends the whole job (for MPI, one that
 * calls MPI_Abort unless MPI_Finalize has completed) both with
 * err_fatal_quick_cleanup, for that exit, and with atexit, for an exit() on
 * another thread. It runs on the failing thread while the other threads still
 * run, so it must not wait for them or take a lock they may hold; exit also
 * runs static destructors while those threads run, so state they use must not
 * be a static object with a destructor. A failed xassert (abort) or a signal
 * ends the process without running the handler; the launcher sees the
 * abnormal exit and ends the job.
 */
#ifndef BWA_MEM_DIST_H
#define BWA_MEM_DIST_H

#include <cstdio>

#include "fastmap.h"

/* What run() is given: the pipeline state main_mem set up, and how to run it. */
struct mem_dist_run_t {
    ktp_aux_t  *aux;
    /* The read inputs as named on the command line: fn2 is NULL when one input
     * is read (single-end, or -p, which ignores a second name). */
    const char *fn1, *fn2;
    /* The pipeline depth main_mem chose, to pass to run_pipeline. */
    int         pipe_workers;
    /* Runs the read/process/write pipeline over r->aux to the end of the
     * input its readers give (process() in fastmap.cpp). Returns 0. */
    int (*run_pipeline)(ktp_aux_t *aux, int pipe_workers);
};

/* A driver. n_ranks >= 1, 0 <= rank < n_ranks; rank 0 is the root. */
struct mem_dist_ops_t {
    void *ctx;
    int   n_ranks, rank;
    /* The stream to use as aux.fp, for SAM text. out_path is the -o (or -f)
     * path, or NULL for standard output. NULL on failure. */
    FILE *(*open_output)(void *ctx, const char *out_path);
    /* Called once the SAM header has been written to that stream, on every
     * rank: the root writes it out (here, or in run once the ranks have been
     * compared), and every rank may use its length (where the first batch
     * starts) or check that it matches the root's. */
    int   (*header_done)(void *ctx);
    /* Install the readers and hooks in r->aux, call r->run_pipeline, and
     * return when this process's batches are all aligned and their text
     * handed on. The readers are those of r->aux's one stream (streams[0],
     * frks and frks2), whose options (streams[0].opt, not base_opt) say how the
     * reads pair up. It must leave them NULL and r->aux with no hooks: main_mem
     * closes no reader for a distributed run. cohort_engine::run_batches does
     * all of this. The driver that reads the input's start also refuses SAM,
     * BAM and CRAM (mem_input_refused, fastmap.h), before any batch is given:
     * the ranks' readers do not look. Non-zero on failure; a
     * failure inside the pipeline does not return (see "Failures" above).
     *
     * The batches' descriptors must come from a border search with this
     * process's aux->task_size and pairing (cohort_scan_new's smart_pair under -p): the reader
     * cuts a batch where that search did only then. The engine stops the run
     * when the reader cuts differently, but a driver whose descriptors come
     * from another process should compare the settings first, so the error
     * names the cause.
     *
     * With a coordinator (src/cohort_coord.h) run must keep both of its
     * progress rules. The engine keeps the first (cohort_engine.h,
     * "Progress"). The second is the driver's: run_pipeline asks for batches
     * (cohort_client_t.next_batch) on the pipeline's read thread and may wait
     * there, so the coordinator's requests to place or send a batch must be
     * carried out on another thread while it waits. And the engine stops
     * asking after a batch with cohort_desc_t.last, so a protocol in which
     * every rank asks until it is told there are no more must send that last
     * request itself. */
    int   (*run)(void *ctx, mem_dist_run_t *r);
    /* Close the output stream and end the run: non-zero if this process's
     * part of the output may be incomplete. Called once open_output has been
     * called, on every path that returns to main_mem, even when open_output
     * or a later step failed; not after a failure inside the pipeline (see
     * "Failures" above). */
    int   (*finish)(void *ctx);
};

/* What main_mem prints when it cannot open the -o file (a printf format with
 * one %s, the path), for a driver that reports the same failure. */
#define MEM_OUT_OPEN_ERROR "Error: can't open %s output file\n"

/* The driver of this process, or NULL in an ordinary run (the default). Set
 * before main_mem is called; main_mem reads it once. */
extern const mem_dist_ops_t *g_mem_dist;

/* Set by main_mem when it refused a split run's mode on more than one rank
 * (mem_dist_select): every rank refuses alike, and rank 0 has said why, so a
 * driver ends the run as a failure all ranks agreed on, with nothing of a
 * rank's own to report. */
extern int g_mem_dist_refused;

/* The policy main_mem's split-run check applies (mem_dist_select in
 * fastmap.cpp), declared here so the unit tests can check it directly. */

/* Why the options in `opt` (and --profile, given as `profile`) cannot be run
 * as a split run whose output equals a single process's, or NULL if they
 * can: SAM text only (no --bam, no --meth), the default reader (no
 * --legacy-reader), no --profile, no --fastq-list (each row is an input of
 * its own), and no mate_concordant_window below -1 (auto), which the option
 * parser does not give either. main_mem refuses these on more than one rank
 * and runs the ordinary path, without the driver, on one. The other run it
 * refuses is mem_dist_carries_insert_estimate's, which one rank runs through
 * the driver. */
const char *mem_dist_unsupported(const mem_opt_t *opt, int legacy_reader, int profile, int fastq_list);

/* Whether the run carries the insert-size estimate from one batch to the next:
 * two files of mates (-p estimates afresh for each batch), without -I or
 * --insert-size-file, with the mate-concordant chain cap on and its window
 * taken from that estimate (mate_concordant_window -1, from --fast or
 * --extend-mate-concordant without a value, and max_extend_chains > 0), the
 * one place opt->est_insert_high is read (mem_kernel1_core in
 * bwamem.cpp). Each rank would carry the estimate across its own batches only,
 * so the output could differ from a single process's: main_mem refuses such a
 * run on more than one rank, and runs it through the driver on one. No other run reads an earlier batch's estimate. */
int mem_dist_carries_insert_estimate(const mem_opt_t *opt, int two_files, int fixed_insert);

#ifdef BWAMEM3_TESTING
/* Test-only (TESTING_BUILD=1): the single-process driver of
 * src/mem_dist_local.cpp, selected by BWAMEM3_TESTING_DIST=<rank>/<ranks>.
 * Sets *out to it, or to NULL when the variable is unset or empty. Returns -1,
 * with an ERROR on stderr, when the variable is malformed; the driver's other
 * settings are read by mem_dist_local_settings_from_env. A run without -o
 * (out_path NULL) is refused by mem_dist_select only once it knows the driver
 * will run, so a mode that runs unsplit on one rank can write to standard
 * output; out_path is not read here. fn1 and fn2 (NULL when there is one
 * input) are the read inputs the run reads, so the driver can refuse an
 * output file of its own that is one of them. */
int mem_dist_local_from_env(const char *out_path, const char *fn1, const char *fn2, const mem_dist_ops_t **out);

/* Test-only: the driver's other settings (BWAMEM3_TESTING_DIST_INPUT,
 * _LENGTHS, _BLOCK, _HOLD), read by mem_dist_select only once it knows the
 * driver will run, so a mode that runs unsplit on one rank ignores them.
 * Returns -1, with an ERROR on stderr, when one is malformed. */
int mem_dist_local_settings_from_env(void);
#endif

#endif
