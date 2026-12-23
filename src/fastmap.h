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

#ifndef FASTMAP_HPP
#define FASTMAP_HPP

#include <ctype.h>
#include <zlib.h>
#include <stdio.h>
#include <unistd.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <ctype.h>
#include <math.h>
#include <fstream>
#include <memory>
#include "bwa.h"
#include "bwamem.h"
#include "kthread.h"
#include "read_memo.h"
#include "stage_prof.h"
#include "kvec.h"
#include "utils.h"
#include "bntseq.h"
#include "kseq.h"
#include "profiling.h"

KSEQ_DECLARE(gzFile)

/* Forward-declared — keeps htslib out of this header. */
struct bam_writer_s;

#include "fast_reader.h"
#include "bwa_thp.h"

/* Optional callbacks around one pipeline item, for a layer that runs only part
 * of an input (a batch, or a slice of one, is an item). NULL in an ordinary run,
 * where each call site costs one load and one not-taken branch per item. When
 * set, both callbacks must be non-NULL (process() asserts it once per run). Both
 * are called on pipeline threads.
 * Each callback is called one item at a time and in item order, so state that
 * only one of them touches needs no lock. The two are not ordered against each
 * other: item_begin of a later item can run on another thread while
 * item_written of an earlier one is still running, so state both touch needs
 * its own synchronization.
 *
 * A batch (a task_size cohort) can reach the process step as several items. A
 * sliced paired batch arrives as its partial slices, then the item that
 * completes it, which at end of input can carry no reads at all (it only
 * flushes the cohort). Each slice of a sliced single-end batch is a whole item
 * of its own (the read step marks it complete), so a single-end batch spans one
 * or more whole items and never has a partial slice or a read-less item. */
typedef struct {
	void *ctx;
	/* Process step, before the item's first use of its input's counters
	 * (mem_stream_t.n_processed and n_templates). seqs/n_seqs are the reads
	 * this item carries (n_seqs 0 and seqs NULL for the item that only
	 * flushes a sliced batch); read-only. On a batch's first item the callee
	 * may set *n_processed to the global index of that batch's first read: the
	 * process step reads it for the batch's tie-break read ids and adds each
	 * complete item's read count to it (a paired batch's whole count once the
	 * batch is complete; a single-end slice's own count), so later batches
	 * number on from it. Set it on a batch's first item only. A later slice of
	 * a paired batch takes its ids from the first item's value, so a write
	 * there leaves the current batch's ids unchanged but becomes the base every
	 * later batch counts on from; a later single-end slice numbers its own
	 * reads from the counter, so a write there renumbers them too. On the same
	 * item it may set *n_templates to the number of templates (pairs and single
	 * reads) before the batch: under -p the read ids count those
	 * (mem_ids_by_template), except with a --compat target, which counts from
	 * *n_processed; for other input n_templates is not used. Called
	 * before the reads are aligned, so only names and lengths are final. */
	void (*item_begin)(void *ctx, const bseq1_t *seqs, int n_seqs, int64_t *n_processed,
	                   int64_t *n_templates);
	/* Write step, after the item's last record has been handed to the output
	 * (written to aux->fp for SAM text; under --bam or --meth, passed to that
	 * writer, which may still buffer it) and before any later item may write.
	 * n_seqs is the number of reads whose records the item wrote in total: a
	 * sliced paired batch reports 0 on its partial slices and its whole count
	 * on the item that completes it, while each slice of a sliced single-end
	 * batch is a whole item that reports its own count. */
	void (*item_written)(void *ctx, int n_seqs);
} ktp_item_hooks_t;

/* mem's input streams, from mem_layout_t to mem_stream_close: internal, not
 * part of the libbwa API. Declared here for ktp_aux_t and the unit tests
 * (test/unit/test_mem_stream.cpp). */

/* How one input's reads pair up: one file of single-end reads, two files of
 * mates (R1 and R2), or one file of interleaved mates (-p). */
typedef enum { MEM_LAYOUT_SE = 0, MEM_LAYOUT_PE2, MEM_LAYOUT_INTERLEAVED } mem_layout_t;

/* Whether the read step writes each slice of a sliced batch as a whole item of
 * its own: for single-end input, where nothing about a read depends on which
 * reads share its batch. A paired batch's slices stay one batch until the item
 * that completes it. The read step and a layer that counts a batch's items
 * (cohort_engine) both decide by this one rule. `opt` is an input stream's
 * options (mem_stream_t.opt). */
static inline int mem_slices_are_items(const mem_opt_t *opt)
{
	return !(opt->flag & MEM_F_PE);
}

/* One input of a run (an input stream; not to be confused with the output
 * streaming of stream_output below): its files, readers, options and every
 * piece of state that carries from one batch to the next. Positional input is
 * a run of one stream, and --fastq-list a run of one stream per row. Each
 * pipeline item points at the stream it was read from (ktp_data_t.stream), and the read and process steps take the options,
 * the read-id counter and the cohort state from there, never from the run, so
 * state cannot leak from one input into the next. What is deliberately per run
 * (cohort_index, the dedup and read-memo controllers, pes0, task_size, the
 * writers, the index) stays on ktp_aux_t.
 *
 * Step 0 owns the readers and the step-0 cohort state, step 1 the accumulator,
 * n_processed and opt.est_insert_high; kt_pipeline serialises each step, so
 * none of it needs a lock. Step 0 also reads opt: the pairing flags and
 * meth_mode, fixed for the run, and alt_lift, which main_mem sets after the
 * index load and the first-slice prefetch therefore does not read (preread_t);
 * never est_insert_high. */
typedef struct {
	/* Identity, fixed by mem_stream_init. */
	const char  *fn1, *fn2;   /* the files; fn2 NULL unless layout is MEM_LAYOUT_PE2 */
	mem_layout_t layout;
	int          pe_ignored;  /* -p was given a second file, which is not read */
	/* The run's options with this input's pairing flags (MEM_F_PE, MEM_F_SMARTPE
	 * from layout), and for a --fastq-list row its rg_id and source. The process
	 * step aligns with it, so the insert-size bound the pairing step estimates (est_insert_high) carries from one batch of
	 * this input to the next, and never to another input. Under -p
	 * (MEM_LAYOUT_INTERLEAVED) it does not carry at all: that process step
	 * pairs each batch on a copy of these options, which it discards. */
	mem_opt_t    opt;
	/* Readers (mem_stream_open). --legacy-reader reads through fp/fp2 and
	 * ks/ks2; the default fast reader through fr1/fr2 and frks/frks2 (kseq_t*
	 * over fast_reader; opaque in this header). */
	void          *ko, *ko2;
	gzFile         fp, fp2;
	kseq_t        *ks, *ks2;
	/* --legacy-reader under -p: bseq_read_orig's state for ks (see its `held`). */
	int            legacy_held;
	fast_reader_t *fr1, *fr2;
	void          *frks, *frks2;
	int            inputs_checked;   /* mem_check_inputs has run, or a split run's driver looks instead */
	/* Reads of this input the process step has taken so far, which is the
	 * index of its next read: the base of the read ids that feed the
	 * tie-break hashes, except where n_templates is. With one input, the
	 * run's read count. */
	int64_t n_processed;
	/* The same count in templates (a pair or a single read), kept under -p
	 * only: the base of the read ids there when mem_ids_by_template holds. */
	int64_t n_templates;
	/* --- pestat cohort slicing (see ktp_aux_t for the run-wide settings) ---
	 * Step 0: the cohort being read. */
	int64_t cohort_bases;       /* bases of the current cohort read so far */
	int     cohort_slice;       /* slice number within the current cohort */
	/* The previous slice's REQUESTED size, in bases, for the ramp to grow
	 * from (ktp_aux_t.cohort_ramp_ratio). */
	int64_t ramp_prev_target;
	/* The in-flight cohort's string arena, carried across its slices. Every slice
	 * carves name/seq/qual from this one arena; the accumulator shares those
	 * bytes by pointer, so they must live until the whole cohort is written. The
	 * completing slice hands it to the write stage (which destroys it) and this
	 * goes back to NULL so the next cohort creates a fresh one. See read_arena.h
	 * for why the cohort, not the read call, is the arena's unit. */
	read_arena_t *cohort_arena;
	/* Step 1: the accumulator for a multi-slice cohort. */
	bseq1_t *cohort_seqs;       /* contiguous reads for the cohort being built */
	int      cohort_n;          /* reads accumulated so far */
	int      cohort_cap;        /* capacity of cohort_seqs, in reads */
	int64_t  cohort_first_id;   /* global id of the cohort's first read */
	/* The process step's unpacked bases for the cohort in flight (read_pack.h):
	 * every packed read of a slice is unpacked here at the top of step 1, and
	 * the arena is destroyed once the cohort's last slice has been aligned,
	 * paired and its records built. NULL between cohorts. */
	read_arena_t *seq_unpack_arena;
} mem_stream_t;

/* mem_stream_open's result: MEM_IN_OPEN1 also covers a gzdopen failure on the
 * first file (--legacy-reader), which gets the same message; MEM_IN_GZ2 is that
 * failure on the second file, whose message differs from MEM_IN_OPEN2's. */
enum { MEM_IN_OK = 0, MEM_IN_OPEN1, MEM_IN_READER1, MEM_IN_OPEN2, MEM_IN_READER2, MEM_IN_GZ2 };

/* Set *s up as an input of fn1 (and fn2, NULL for one file) under the run's
 * options `base`, opening nothing: the layout is interleaved under -p
 * (MEM_F_SMARTPE, and a second file is then ignored: pe_ignored), two-file
 * paired with a second file, and single-end otherwise, and s->opt is *base
 * with the pairing flags that layout implies. `base` is not changed, so every
 * stream made from it gets the same layout for the same files. */
void mem_stream_init(mem_stream_t *s, const mem_opt_t *base, const char *fn1, const char *fn2);

/* Open s's files and readers (the second file only for MEM_LAYOUT_PE2) and
 * return MEM_IN_OK or the MEM_IN_* step that failed, with the fast reader's
 * reason in *fr_err (MEM_IN_READER1/2) when fr_err is not NULL. On a failure
 * everything opened here is closed again. Reads and writes no options; it
 * prints nothing, so it may run on the first-slice prefetch thread. */
int mem_stream_open(mem_stream_t *s, int legacy_reader, const char **fr_err);

/* Close the readers mem_stream_open opened: a no-op on a stream it did not
 * open, or that this already closed. *rc1 and *rc2 (when not NULL) receive
 * kclose's status for each file (a `<cmd` producer's exit status; 0 for a file
 * that was not open). */
void mem_stream_close(mem_stream_t *s, int *rc1, int *rc2);

/* Whether the input `fn`, whose text starts with the n bytes at `buf` (the
 * parser's first buffer: fr_fastq_peek; n < 0 after a decode error, *at_end as
 * it gives it), is SAM, BAM or CRAM, which mem refuses: 1 with why in msg
 * (msg_len bytes; MEM_INPUT_REFUSED_MSG is enough), or 0. */
#define MEM_INPUT_REFUSED_MSG (PATH_MAX + 512)
int mem_input_refused(const char *fn, const unsigned char *buf, int64_t n, int at_end, char *msg, size_t msg_len);

typedef struct {
	/* Fast-path reader (default). When legacy_reader is set, the gzFile/kseq
	 * path (mem_stream_t's ks, ks2, fp) is used; otherwise the fast reader. */
	int legacy_reader;
	/* The run's options. Const: whatever an input needs of its own (pairing
	 * flags, the insert-size bound) lives on its stream (mem_stream_t.opt).
	 * mem_stream_init copies them into each stream, so an option main_mem
	 * sets after that must also be added to main_mem's one loop that copies
	 * them into every stream. */
	const mem_opt_t *base_opt;
	/* The run's inputs, read in order: positional input is one stream, and
	 * --fastq-list has one per row. An input is opened when the one before it
	 * has been read (mem_next_stream), so only one is open at a time. */
	mem_stream_t *streams;
	int           n_streams;
	int           cur_read;   /* the stream step 0 reads from */
	int           bgzf_threads[2];   /* BGZF decode workers a file, for an input of one file and of two */
	mem_pestat_t *pes0;
	int copy_comment;
	int64_t my_ntasks;
	int64_t ntasks;
	int64_t task_size;
	int64_t actual_chunk_size;
	/* --- pestat cohort slicing -------------------------------------------
	 * A "cohort" is one task_size batch: exactly the read set bwa-mem2 would
	 * hand mem_pestat. It may be read as several smaller slices so that the
	 * first read of a run does not stall the compute pipeline, but the cohort
	 * boundary itself is never moved -- that is what keeps output identical.
	 *
	 * These are the run's settings; the state of the cohort being read and
	 * accumulated is the input's (mem_stream_t). Owned by the read step (step
	 * 0), which kt_pipeline serialises, so none of this needs a lock. */
	int64_t cohort_slices;      /* slices for the FIRST cohort; 0 = off (one slice) */
	int     cohort_slice_all;   /* stress knob: slice EVERY cohort (identity testing) */
	/* How many cohorts have been started, over the whole run: only the run's
	 * first cohort ramps. Per run on purpose: a later input starts with the
	 * pipeline already full, so ramping it again would buy no overlap. */
	int64_t cohort_index;
	/* How fast the ramp grows per slice (from mem_stream_t.ramp_prev_target).
	 * The ratio is what decides whether step 1 ever waits: while step 1
	 * computes slice k the reader must deliver slice k+1, so the ramp is only
	 * free while ratio <= (read seconds per base) / (compute seconds per base). */
	double  cohort_ramp_ratio;  /* growth per slice; see --cohort-ramp-ratio */
	int64_t cohort_ramp_first;  /* first slice, in bases; 0 = fraction of task_size */
	/* Reads held two bits a base between ingest and the process step
	 * (read_pack.h; BWA3_READS_2BIT=1, off by default). Set once before the
	 * pipeline starts; the fast reader only (--legacy-reader never packs). */
	int      pack_reads;
	FILE *fp;
	uint8_t *ref_string;
	int      ref_string_is_shm;   /* 1 if ref_string aliases shm pages; do not _mm_free. */
	FMI_search *fmi;
	uint8_t *shm_base;            /* if non-NULL, the active /bwa3idx-<base> mapping */
	/* Generic (non-meth) BAM writer: non-NULL only when opt->bam_mode is set
	 * AND opt->meth_mode is not -- under --meth the meth writer owns output
	 * (g_meth_bam_writer) in both containers, and this stays NULL. */
	struct bam_writer_s *bam_writer;
	/* D3 (--meth) ORIGINAL-reference handles, resident alongside (and distinct
	 * from) the seed FM-index in `fmi`. The seed index (`fmi->idx->bns/pac`) is
	 * the f/r-doubled converted reference used for candidate generation; these
	 * are the un-converted original `.bns`/`.pac` (real chrom names, N contigs)
	 * loaded for the future extension/scoring phase (D3 spec §5.2/§6). Both must
	 * stay resident. NULL outside --meth (and when no original prefix resolved).
	 * Load-only in this step — no consumer yet (extension is behind the
	 * meth-mode checkpoint). */
	bntseq_t *meth_orig_bns;
	uint8_t  *meth_orig_pac;
	/* D3 (--meth, PR-3) ORIGINAL unpacked reference (`<orig>.0123`), the
	 * extension/dedup ref bases for the (original-coord) remapped seeds. Distinct
	 * from `ref_string` above, which is the SEED `.0123`. Always heap-allocated
	 * via _mm_malloc here (never shm) and _mm_free'd on teardown. NULL outside
	 * --meth (or when no original prefix resolved). */
	uint8_t  *meth_orig_ref_string;
	/* THP-fallback stderr check (bwa_thp.h), driven from the write step. */
	bwa_thp_monitor_t thp;
	/* Output streaming (stream_emit_prefix in fastmap.cpp): the process step
	 * writes an item's finished records while its last pass still runs (SAM
	 * text: every item; --bam=0: the last item, see stream_bam_last).
	 * Set once before the pipeline starts; see process() for when it is on. */
	int     stream_output;
	/* --bam=0: stream only the LAST item (one whose read hit the end of the
	 * run's last input), whose write step would otherwise run after every compute pass has ended. Earlier
	 * items' BAM writes already overlap the next item's compute. */
	int     stream_bam_last;
	/* BWA_MEM3_STREAM_STATS: one stderr line per batch armed to stream (every
	 * batch for SAM text, the last batch at --bam=0). */
	int     stream_stats;
	/* --meth SAM text: step 1 formats each batch's records to text on its pool
	 * (meth_preformat_item) so the write step only writes bytes. Set once
	 * before the pipeline starts. */
	int     meth_preformat;
	int64_t items_processed;   /* pipeline order of the next process step; step 1 only */
	/* Write steps finished, in pipeline order. Item k may write early only once
	 * this equals k. Stored by the write step (release), loaded by the process
	 * step's streaming callback (acquire). */
	int64_t items_written;
	/* Per-item callbacks (see ktp_item_hooks_t); NULL in an ordinary run. Set
	 * before the pipeline starts. */
	const ktp_item_hooks_t *item_hooks;
} ktp_aux_t;

typedef struct {
	ktp_aux_t *aux;
	mem_stream_t *stream;   /* the input this item was read from (step 0) */
	int n_seqs;
	bseq1_t *seqs;
	/* PIPE-F6: per-chunk bump arena backing every read's name/seq/qual fields.
	 * Set by the reader in step 0; destroyed once in step 2 after the chunk's
	 * output is written. NULL when the chunk carried no reads (clean EOF). */
	read_arena_t *read_arena;
	prof_chunk_t prof;   /* stage_prof: per-chunk read/process/write timing (--profile) */
	/* Set by the read step when this item is a whole batch for the process
	 * step: a slice that completes a pestat cohort (it reached task_size or
	 * the input ran out), or any single-end slice, which is aligned and
	 * written as a batch of its own. A paired-end slice that does not
	 * complete its cohort leaves it 0: the process step aligns that slice and
	 * returns an empty item, which the pipeline passes through harmlessly --
	 * returning NULL would retire the worker. */
	int cohort_complete;
	/* [dedup-reads] read-memo pre-pass run by step 0 for this item (when
	 * has_memo), consumed and freed by step 1. ktp_data_t is calloc'd, so an
	 * item step 0 did not run it for has has_memo 0 and an empty state. */
	int has_memo;
	struct read_memo_handoff memo;
	/* Output streaming. seq is this item's pipeline order (set by step 1);
	 * n_streamed is how many leading reads of seqs step 1 already wrote and
	 * released, so step 2 starts there. */
	int64_t  seq;
	int      n_streamed;
	/* Set by the read step when its read came back short or empty: the input
	 * ran out, so no later item carries reads (stream_bam_last). Not set on a
	 * full read that happens to end exactly at end of input. */
	int      input_ended;
	/* Step 1 turned this item's --meth records into SAM text (meth_preformat). */
	int      meth_text;
} ktp_data_t;

    
void *kopen(const char *fn, int *_fd);
int kopen_is_local_path(const char *fn);   /* 0 for "-", `<cmd`, http://, ftp:// */
int kclose(void *a);
int main_mem(int argc, char *argv[]);

/* Shared by main_mem and `pestat` (fastmap.cpp has the full contracts). */
struct meth_cli_t;
/* Finish an option set holding mem's defaults (plus -t in 1..MAX_THREADS, the
 * paired-end flag and any --meth family options) as main_mem would; 0, or -1
 * after an ERROR: line. */
int mem_opt_finalize_defaults(mem_opt_t *opt, const meth_cli_t *meth_cli, const char *who);
/* --meth: 1 if <idxbase> ends in ".meth" (it names the seed index; *orig_len is
 * then the original prefix's length), 0 if the seed index is <idxbase>.meth. */
int mem_meth_idxbase_is_seed(const char *idxbase, size_t *orig_len);
/* --meth: 0 if the seed index is there, or -1 after an ERROR: line that tells a
 * missing index from a legacy one beside `orig_prefix`. */
int mem_meth_check_seed_index(const char *seed_prefix, const char *orig_prefix);
/* 0 if the read input `fn` may be openable (or is not a local path), else ENOENT
 * or ENOTDIR (missing) or EISDIR (a directory). */
int mem_input_precheck(const char *fn);
/* Construct the FM index for `prefix` with its occurrence layout chosen from the
 * flags and the environment; the caller runs load_index. */
FMI_search *mem_fmi_open(const char *prefix, bool want_low_memory, bool want_compact_occ,
                         const char *who);
/* --meth: load the original reference's bns and pac beside the seed index;
 * 0, or -1 after an error message. */
int mem_meth_attach_orig_ref(FMI_search *fmi, const char *orig_prefix, const char *seed_prefix,
                             int n_threads, bntseq_t **bns, uint8_t **pac, const char *who);
/* --meth: the contigs of the original reference `orig_bns` that the .alt lists,
 * one byte each, for the seed prune's ALT realign (opt->meth_prune_alt), or
 * NULL when not --meth or it lists none. Call before -j clears is_alt; the
 * caller keeps the marks until the alignment is done. */
std::unique_ptr<uint8_t[]> mem_meth_prune_alt_marks(const mem_opt_t *opt, const bntseq_t *orig_bns);
/* --meth: project one read in place for seeding (C->T on R1, G->A on R2). */
void mem_meth_project_read(bseq1_t *s, int is_r2, read_arena_t *orig_arena);
/* Resolve the seeding lockstep widths and modes for a just-loaded index; `who`
 * names the caller in the -v 3 report lines. Scheduling only, never output. */
void mem_init_lockstep(FMI_search *fmi, int n_threads, const char *who);

// Whether mem's first-slice read-ahead waits for the index load to finish
// before it reads: BWA_MEM3_PREREAD_HOLD's value `env` when it is exactly "0"
// or "1"; otherwise the default, which holds when the index is staged in
// shared memory (`shm_staged`: a complete stage, on any host) or on an x86-64
// build whose host caps the index load at 8 or more workers (`load_cap`,
// index_load_threads_host_cap, whatever -t is), and reads during the load
// everywhere else. NULL or "" takes the default silently; any other value
// takes it with *bad set (when `bad` is not NULL) so the caller can report it.
// *shm_reason (when not NULL) is set to 1 when the default decided and the
// staged index made it hold (the -v 4 line names that reason), else 0.
// Pure, so it is unit-testable on any host. Internal: exposed for unit tests
// (test/unit/test_preread_hold.cpp), not part of the libbwa API.
int preread_hold_resolve(int is_x86_64, int load_cap, int shm_staged, const char *env, int *bad,
                         int *shm_reason);

// Allocate all per-worker scratch buffers (chaining arrays, BSW buffers, BWT
// scratch) on `w`, sized for `nreads` and `nthreads`. Exposed so that
// consumers of libbwa.a that build their own worker_t (e.g. language
// bindings) can reuse the exact same allocation layout as the bwa-mem3
// pipeline and stay in sync across future changes. Records `nthreads` on
// `w.nthreads` so the matching worker_free can validate the pairing. Prints
// a small summary to stderr. Asserts on allocation failure (matching the
// rest of bwa-mem3).
//
// Buffer lifetimes, which callers driving the kernels themselves MUST respect:
//   * `w.regs` is sized by `nreads` and indexed by the read's position in the
//     chunk (`seq_id`). It must stay live from the align pass through pairing
//     and SAM emission.
//   * `w.chain_scratch` and `w.seed_scratch` are PER-THREAD scratch, sized by
//     `nthreads * BATCH_SIZE * w.xbatch_ext` and indexed by `tid`, NOT by
//     `seq_id`. With X = `w.xbatch_ext` (blocks per align item), thread `tid`
//     owns `chain_scratch[tid * BATCH_SIZE * X ..]` and
//     `seed_scratch[tid * X * BATCH_SIZE * AVG_SEEDS_PER_READ ..]` (X seed
//     windows of `BATCH_SIZE * AVG_SEEDS_PER_READ`, one per block) and may reuse
//     that window for every work item it runs, because mem_kernel2_core frees
//     every chain in the item before returning. Indexing either by `seq_id`
//     (as bwa-mem3 did before these buffers were shrunk) now runs off the end
//     of the allocation and corrupts other threads' windows.
void worker_alloc(const mem_opt_t *opt, worker_t &w, int32_t nreads, int32_t nthreads);
// worker_alloc for a reference of `l_pac` bases (bntseq_t::l_pac; 0 if
// unknown, which is what worker_alloc passes). The pooling defaults depend on
// it on AMD Zen 3 and on aarch64 Linux (XBATCH_EXT_DEFAULT and
// XBATCH_ARM_SMALLREF_* in macro.h), and so does the BWA3_BATCH_PURGE default.
// A positive l_pac is also recorded process-wide for the AVX2 kswv two-row
// sweep's Intel default (bwa3_kswv_set_ref_len), which stays off until then, so
// a caller that only uses worker_alloc leaves it off on Intel.
void worker_alloc_ref(const mem_opt_t *opt, worker_t &w, int32_t nreads, int32_t nthreads,
                      int64_t l_pac);

// Release all per-worker scratch buffers previously allocated by
// worker_alloc. `nthreads` must match the value passed to the paired
// worker_alloc call (asserted against `w.nthreads`) so the per-thread loops
// iterate over exactly the slots that were populated. Exposed as the public
// counterpart to worker_alloc so external consumers don't need to duplicate
// the teardown logic.
void worker_free(worker_t &w, int32_t nthreads);

// The default number of BGZF decode workers mem starts per input file
// (BWA_MEM3_BGZF_THREADS overrides it): 0 up to -t 16, then -t/16 divided by
// the number of files (`n_files`, 1 or 2), rounded up, at most 4. Pure.
// Internal: exposed for unit tests (test/unit/test_bgzf_decode_threads.cpp),
// not part of the libbwa API.
int bgzf_decode_threads_default(int n_threads, int n_files);

#endif
