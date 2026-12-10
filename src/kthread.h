/*************************************************************************************
                           The MIT License

   Copyright Attractive Chaos <attractor@live.co.uk>
   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),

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

   Modified Copyright (C) 2019  Intel Corporation, Heng Li.
   Authors: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
         Heng Li <hli@jimmy.harvard.edu>
*****************************************************************************************/

#ifndef KTHREAD_HPP
#define KTHREAD_HPP

#include <stdint.h>
#include "macro.h"
#include "bwamem.h"
#include <pthread.h>

// ----------------
//  kt_pipeline() 
// -------------------

struct ktp_t;
struct mem_opt_t;
struct worker_t;

typedef struct {
	struct ktp_t *pl;
	int64_t index;
	int step;
	void *data;
	worker_t *w;
	mem_opt_t *opt;
	int i;
	int running;	/* inside kt_pipeline() for `step` (guarded by ktp_t.mutex) */
} ktp_worker_t;

typedef struct ktp_t {
	void *shared;
	int64_t index;
	int n_workers, n_steps;
	int read_ahead;	/* items a read may run ahead of the process step (1 or 2) */
	ktp_worker_t *workers;
	pthread_mutex_t mutex;
	pthread_cond_t cv;
} ktp_t;

// ---------------
// kt_for() 
// ---------------

struct kt_for_t;

/* How one kt_for() pass over n reads is cut into work items: items of `batch`
 * reads over [0, full_end), then items of `tail_batch` reads to n. See
 * kt_item_layout() in kthread.cpp for why the tail is cut finer. */
typedef struct {
	long n;           /* reads in the pass */
	long batch;       /* size of a full item (BATCH_SIZE in kt_for) */
	long tail_batch;  /* size of an item in the tail */
	long full_end;    /* reads [0, full_end) are full items; a multiple of batch */
	long n_full;      /* number of full items */
	long n_items;     /* total number of items */
	const long *starts;  /* guided layout (kt_item_layout_guided): item k is [starts[k],
	                      * starts[k + 1]); NULL for the full + tail layout above */
} kt_item_layout_t;

/* Internal to kt_for; exported only for test/unit/test_kt_item_layout.cpp.
 * Fill L for a pass of n reads on n_threads workers with full items of `batch`
 * reads. batch must be a positive multiple of 8 (asserted), so full and tail
 * (batch / 4) items are both even and never split a read pair. */
void kt_item_layout(long n, int n_threads, long batch, kt_item_layout_t *L);
/* Internal to kt_for (see above). Item k -> reads [*st, *ed). Returns 0 (and
 * leaves st/ed untouched) when k is not an item of L. */
int kt_item_range(const kt_item_layout_t *L, long k, int *st, int *ed);
/* Internal to kt_for (exported for test/unit/test_kt_item_layout.cpp). The guided layout: from
 * the front, each item is the reads left over div * n_threads, rounded down to an even count and
 * clamped to [min_batch, max_batch] (the last item takes what is left). Items shrink as the pass
 * drains, so the last items to start are small and the workers finish close together, while the
 * bulk of a long pass keeps full-size items; a larger div starts the shrink earlier. Points
 * L->starts at a malloc'd array of n_items + 1 entries, which the caller frees.
 * max_batch >= min_batch >= 2, both even; div >= 1. */
void kt_item_layout_guided(long n, int n_threads, long max_batch, long min_batch, int div,
                           kt_item_layout_t *L);

/* L27: pad each worker to a full cache line so adjacent workers' steal counter
 * `i` (bumped with __sync_fetch_and_add during the end-of-pass steal phase) do
 * not share a line and false-share. Layout-only: no field is added or reordered
 * that any code reads, so output is byte-identical. The backing array is
 * allocated cache-line-aligned (see kthread.cpp) so the stride actually lands
 * each element on its own line. */
typedef struct {
	struct kt_for_t *t;
	long i;
	double cpu_busy;   /* stage_prof: per-thread CLOCK_THREAD_CPUTIME seconds (--profile) */
	double encode;     /* stage_prof: per-thread SAM/BAM-build CPU seconds */
} __attribute__((aligned(64))) ktf_worker_t;

typedef struct kt_for_t {
	int n_threads;
	kt_item_layout_t layout;   /* this pass's work items (kt_item_layout) */
	ktf_worker_t *w;
	void (*func)(void*, int, int, int);
	void *data;
	/* kt_for_prefix only (NULL otherwise): done[k] is set, with release
	 * ordering, once item k's func has returned. */
	uint8_t *done;
} kt_for_t;


/* Run func over [0, n) on the pool; data must point to a worker_t, whose
 * nthreads sets the pool size. */
void kt_for(void (*func)(void*,int,int,int), void *data, int n);
/* kt_for with the pool size given explicitly, so data can be any caller
 * context. Same pool and item layout as kt_for. */
void kt_for_nt(void (*func)(void*,int,int,int), void *data, int n, int n_threads);
/* Called by kt_for_prefix with reads [st, ed): the next work item, in item
 * order, whose func has returned. Return nonzero once those reads are consumed,
 * or 0 to decline for now: the same item is offered again after the next item
 * of the pass finishes. */
typedef int (*kt_prefix_f)(void *ctx, int st, int ed);
/* kt_for_nt, except that the calling thread, instead of only waiting for the
 * pool, hands on_prefix each finished item at the front of the pass, one item
 * per call and in read order, until the pass ends. It returns once every item
 * has run, as kt_for_nt does; reads not consumed by then are simply not
 * offered. Items still run in any order. */
void kt_for_prefix(void (*func)(void*,int,int,int), void *data, int n, int n_threads,
                   kt_prefix_f on_prefix, void *ctx);
/* kt_for, kt_for_nt and kt_for_prefix with full items of `batch` reads instead
 * of BATCH_SIZE (a positive multiple of 2 * 4, as kt_item_layout requires). A
 * callback that borrows per-tid scratch must size it for `batch` reads. */
void kt_for_b(void (*func)(void*,int,int,int), void *data, int n, long batch);
void kt_for_nt_b(void (*func)(void*,int,int,int), void *data, int n, int n_threads, long batch);
void kt_for_prefix_b(void (*func)(void*,int,int,int), void *data, int n, int n_threads,
                     long batch, kt_prefix_f on_prefix, void *ctx);
/* kt_for_b and kt_for_prefix_b (on_prefix NULL: plain kt_for_b) over the guided layout
 * (kt_item_layout_guided) with items of max_batch down to min_batch reads and divisor div. A callback that borrows
 * per-tid scratch must size it for max_batch reads. */
void kt_for_guided(void (*func)(void*,int,int,int), void *data, int n, int n_threads, long max_batch,
                   long min_batch, int div, kt_prefix_f on_prefix, void *ctx);
/* Tear down the persistent kt_for() worker pool (joins the worker threads).
 * Call once after the last kt_for()/kt_pipeline() of a run; a no-op if the pool
 * was never created. */
void kt_pool_destroy(void);
#endif
