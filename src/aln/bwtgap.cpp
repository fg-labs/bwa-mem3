/* Ported from bwa (https://github.com/lh3/bwa), Apache2 branch, commit a08c7c0.
 * Copyright (c) Heng Li and the bwa contributors; licensed under the Apache License,
 * Version 2.0 (see LICENSE in this directory).
 *
 * MODIFIED from the original: the code is moved into namespace bwa_aln, the
 * extern "C" block and the malloc wrappers are dropped, and the bwa_aln2seq
 * declaration is left out (it is ported with the SAM code). gap_job_start/gap_job_run at the
 * end of the file are new: bwt_match_gap's loop as a resumable job, for interleaved search,
 * with bwt_match_exact_alt's loop (aln_bwt.cpp) run inside the job one base at a time. The job
 * uses a new stack, gap_cstack_t (after gap_pop), whose buckets are chains of pooled chunks;
 * bwt_match_gap keeps upstream's gap_stack_t. gap_cpush builds each entry in a local and stores
 * it whole, where gap_push assigns the slot's fields one by one. The job step keeps the last child
 * of each expansion in registers and, when it is the entry the next pop returns, continues with it
 * without storing or loading it (top-of-stack forwarding), counting it as pushed and popped. The
 * job's stack helpers are forced inline and its rare paths (hits, chunk get/put) kept out of line,
 * and the options it reads are copied into the job (gap_job_const_t) with two expressions precomputed.
 * width_walk_init/width_walk_run (moved here from bwtaln.cpp) and gap_slots_run, the slot loop of
 * the interleaved search with the job and width-walk steps inlined, are new as well. Score bounds
 * saturate at the packed score capacity; actual scores are checked before a stack lookup or
 * packing, in both stacks (gap_cscore for gap_cstack_t), and score arithmetic is widened to avoid
 * integer overflow (gap_score_cut for the job's precomputed stop score). Under AlnMeth a child
 * entry also carries its path's gap events in last_diff_pos (gap_meth_child), which only the stock
 * hit reads. gap_job_hit also honours BWA_MODE_KEEP_DIFF (bwtaln.h), a bwa-mem3 mode bit that
 * bwt_match_gap does not read. */
#include "bwtgap.h"
#include "aln_alloc.h"
#include "aln_meth_search.h"
#include "../utils.h"

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

namespace bwa_aln {

#define STATE_M 0
#define STATE_I 1
#define STATE_D 2

#define aln_score(m,o,e,p) ((int64_t)(m)*(p)->s_mm + (int64_t)(o)*(p)->s_gapo + (int64_t)(e)*(p)->s_gape)

// GAP_SCORE_LIMIT (bwtgap.h) bounds the score packed in info's upper 11 bits.
static const int GAP_LEN_LIMIT = 0xffff; // info's low 16 bits hold the remaining read length

static int gap_stack_bound(int max_mm, int max_gapo, int max_gape, const gap_opt_t *opt)
{
	const int64_t terms[] = {
		((int64_t)max_mm + 1) * opt->s_mm,
		((int64_t)max_gapo + 1) * opt->s_gapo,
		((int64_t)max_gape + 1) * opt->s_gape
	};
	// Account for stock's negative -o values before saturating positive terms.
	// Each product fits int64_t, but the sum of three unrestricted products may not.
	int64_t score = 0;
	for (int64_t term : terms) if (term < 0) score += term;
	for (int64_t term : terms) {
		if (term <= 0) continue;
		if (term >= GAP_SCORE_LIMIT - score) return GAP_SCORE_LIMIT;
		score += term;
	}
	if (score <= 0) _err_fatal_simple_core("aln", "search has no positive score bound");
	return (int)score;
}

// For the interleaved search below: its hot helpers are forced inline into the job step, and the
// rare paths (a found hit, a stack chunk taken from or given back to the pool) are kept out of
// line, so the loop holds fewer live values and the compiler lays the common path out straight.
// GCC/clang only, like the __builtin_expect and __builtin_prefetch calls here.
#define GAP_HOT inline __attribute__((always_inline))
#define GAP_COLD __attribute__((noinline, cold))

gap_stack_t *gap_init_stack2(int max_score)
{
	gap_stack_t *stack;
	stack = (gap_stack_t*)aln_calloc(1, sizeof(gap_stack_t));
	if (max_score <= 0) _err_fatal_simple_core("aln", "search has no positive score bound");
	stack->n_stacks = max_score < GAP_SCORE_LIMIT ? max_score : GAP_SCORE_LIMIT;
	stack->stacks = (gap_stack1_t*)aln_calloc(stack->n_stacks, sizeof(gap_stack1_t));
	return stack;
}

gap_stack_t *gap_init_stack(int max_mm, int max_gapo, int max_gape, const gap_opt_t *opt)
{
	return gap_init_stack2(gap_stack_bound(max_mm, max_gapo, max_gape, opt));
}

void gap_destroy_stack(gap_stack_t *stack)
{
	int i;
	for (i = 0; i != stack->n_stacks; ++i) free(stack->stacks[i].stack);
	free(stack->stacks);
	free(stack);
}

static void gap_reset_stack(gap_stack_t *stack)
{
	int i;
	for (i = 0; i != stack->n_stacks; ++i)
		stack->stacks[i].n_entries = 0;
	stack->best = stack->n_stacks;
	stack->n_entries = 0;
}

// A remaining read length i that an entry cannot hold exits 1. gap_push checks every entry;
// gap_cstack_t is checked where a length enters it (gap_job_start's root entry and
// gap_cstack_push_ext), since a child's length is never more than its parent's.
static inline void gap_check_len(int i)
{
	if (i > GAP_LEN_LIMIT) { // the entry packs the remaining length into info's low 16 bits
		fprintf(stderr, "[E::aln] a read of %d bases cannot be searched (the maximum is %d)\n", i, GAP_LEN_LIMIT);
		exit(1);
	}
}

static inline void gap_push(gap_stack_t *stack, int i, bwtint_t k, bwtint_t l, int n_mm, int n_gapo, int n_gape, int n_ins, int n_del,
							int state, int is_diff, const gap_opt_t *opt)
{
	int score;
	gap_entry_t *p;
	gap_stack1_t *q;
	const int64_t wide_score = aln_score(n_mm, n_gapo, n_gape, opt);
	if (wide_score < 0 || wide_score >= stack->n_stacks || wide_score >= GAP_SCORE_LIMIT) {
		fprintf(stderr, "[E::aln] search score %lld cannot be represented (stack bound %d, maximum packed score %d); lower the search penalties or difference limits\n",
				(long long)wide_score, stack->n_stacks, GAP_SCORE_LIMIT - 1);
		exit(1);
	}
	gap_check_len(i);
	score = (int)wide_score;
	q = stack->stacks + score;
	if (q->n_entries == q->m_entries) {
		q->m_entries = q->m_entries? q->m_entries<<1 : 4;
		q->stack = (gap_entry_t*)aln_realloc(q->stack, sizeof(gap_entry_t) * q->m_entries);
	}
	p = q->stack + q->n_entries;
	p->info = (uint32_t)score<<21 | i; p->k = k; p->l = l;
	p->n_mm = n_mm; p->n_gapo = n_gapo; p->n_gape = n_gape;
	p->n_ins = n_ins; p->n_del = n_del;
	p->state = state; 
	p->last_diff_pos = is_diff? i : 0;
	++(q->n_entries);
	++(stack->n_entries);
	if (stack->best > score) stack->best = score;
}

static inline void gap_pop(gap_stack_t *stack, gap_entry_t *e)
{
	gap_stack1_t *q;
	q = stack->stacks + stack->best;
	*e = q->stack[q->n_entries - 1];
	--(q->n_entries);
	--(stack->n_entries);
	if (q->n_entries == 0 && stack->n_entries) { // reset best
		int i;
		for (i = stack->best + 1; i < stack->n_stacks; ++i)
			if (stack->stacks[i].n_entries != 0) break;
		stack->best = i;
	} else if (stack->n_entries == 0) stack->best = stack->n_stacks;
}

/* ---------------------------------------------------------------------------------------
 * Chunked stack for the interleaved search (new code in bwa-mem3).
 *
 * gap_cstack_t is gap_stack_t with each bucket's array replaced by a chain of chunks of
 * GAP_CHUNK_ENTRIES entries: the bucket's last entries are in `top`, the ones below them in
 * top->prev, and so on, every chunk but `top` full. A push that finds `top` full (or none) takes
 * a chunk from the pool; a pop that empties `top` gives it back. So a stack holds at most one
 * part-full chunk per non-empty bucket on top of the entries in use, and a bucket that drains
 * frees its chunks for the other buckets, the other reads of the thread and later reads. The
 * pool is a per-thread free list rather than a malloc/free per chunk: it takes no lock, and the
 * memory a thread keeps is bounded by max_free whichever allocator the build uses (mimalloc or
 * the system's).
 *
 * Pop order: gap_cpush and gap_cpop are gap_push and gap_pop with q->stack[q->n_entries] read
 * and written through the chunk chain (and gap_cpush stores the entry whole, with n_seed_mm,
 * which nothing reads, set to 0; see gap_cpush). The bucket chosen (stack->best), the per-bucket and
 * total entry counts and the rescan for the next non-empty bucket are the same statements on
 * the same counts, and within a bucket the entry popped is the last one pushed, as in the
 * array. So the two stacks pop the same entries in the same order.
 * --------------------------------------------------------------------------------------- */

void gap_init_pool(gap_pool_t *pool, int max_free)
{
	pool->free_list = 0;
	pool->n_free = 0;
	pool->max_free = max_free;
	pool->n_alloc = 0;
}

void gap_destroy_pool(gap_pool_t *pool)
{
	while (pool->free_list) {
		gap_chunk_t *c = pool->free_list;
		pool->free_list = c->prev;
		free(c);
		--pool->n_alloc;
	}
	pool->n_free = 0;
	xassert(pool->n_alloc == 0, "a stack still holds chunks from this pool");
}

// always inline: each cold chunk helper below keeps its own copy, as it did with a single caller
static GAP_HOT gap_chunk_t *gap_pool_get(gap_pool_t *pool)
{
	gap_chunk_t *c = pool->free_list;
	if (c) {
		pool->free_list = c->prev;
		--pool->n_free;
	} else {
		c = (gap_chunk_t*)aln_malloc(sizeof(gap_chunk_t)); // exits on failure
		++pool->n_alloc;
	}
	return c;
}

static GAP_HOT void gap_pool_put(gap_pool_t *pool, gap_chunk_t *c)
{
	if (pool->n_free < pool->max_free) {
		c->prev = pool->free_list;
		pool->free_list = c;
		++pool->n_free;
	} else {
		free(c);
		--pool->n_alloc;
	}
}

gap_cstack_t *gap_init_cstack(int max_mm, int max_gapo, int max_gape, const gap_opt_t *opt, gap_pool_t *pool)
{
	gap_cstack_t *stack;
	stack = (gap_cstack_t*)aln_calloc(1, sizeof(gap_cstack_t));
	stack->n_stacks = gap_stack_bound(max_mm, max_gapo, max_gape, opt); // saturates as gap_init_stack does
	stack->stacks = (gap_bucket_t*)aln_calloc(stack->n_stacks, sizeof(gap_bucket_t));
	stack->best = stack->n_stacks;
	stack->pool = pool;
	return stack;
}

void gap_release_cstack(gap_cstack_t *stack)
{
	int i;
	for (i = stack->best; i < stack->n_stacks; ++i) { // the buckets below best are empty and hold no chunk
		gap_bucket_t *q = stack->stacks + i;
		while (q->top) {
			gap_chunk_t *c = q->top;
			q->top = c->prev;
			gap_pool_put(stack->pool, c);
		}
		q->top_n = q->n_entries = 0;
	}
	stack->best = stack->n_stacks;
	stack->n_entries = 0;
}

void gap_destroy_cstack(gap_cstack_t *stack)
{
	gap_release_cstack(stack);
	free(stack->stacks);
	free(stack);
}

// The score of a gap_cstack_t entry, checked as gap_push checks it: an actual score outside the
// stack (whose bound saturates at GAP_SCORE_LIMIT) or the packed 11-bit field exits 1.
static GAP_COLD void gap_cscore_fatal(int64_t score, int n_stacks)
{
	fprintf(stderr, "[E::aln] search score %lld cannot be represented (stack bound %d, maximum packed score %d); lower the search penalties or difference limits\n",
			(long long)score, n_stacks, GAP_SCORE_LIMIT - 1);
	exit(1);
}

template <typename Opt> // gap_opt_t or gap_job_const_t
static GAP_HOT int gap_cscore(const gap_cstack_t *stack, int n_mm, int n_gapo, int n_gape, const Opt *opt)
{
	const int64_t score = aln_score(n_mm, n_gapo, n_gape, opt);
	// n_stacks <= GAP_SCORE_LIMIT (gap_init_cstack), so this also rejects scores that cannot be packed
	if (__builtin_expect(score < 0 || score >= stack->n_stacks, 0)) gap_cscore_fatal(score, stack->n_stacks);
	return (int)score;
}

// gap_push's entry for the child (i, k, l, ...), built in a local so that it can be stored whole
// (gap_cstore) or kept in registers (gap_job_step's forwarding). Assigning n_mm, n_gapo, n_gape and
// state to a stack slot's bitfield word one by one makes the compiler load the word to keep its
// other bits (n_seed_mm, which nothing reads), and that load of a slot not yet in cache stalls.
static GAP_HOT void gap_centry(gap_entry_t *t, int score, int i, bwtint_t k, bwtint_t l, int n_mm, int n_gapo, int n_gape,
							  int n_ins, int n_del, int state, int is_diff)
{
	t->info = (uint32_t)score<<21 | i;
	t->n_mm = n_mm; t->n_gapo = n_gapo; t->n_gape = n_gape; t->state = state; t->n_seed_mm = 0;
	t->n_ins = n_ins; t->n_del = n_del;
	t->last_diff_pos = is_diff? i : 0;
	t->k = k; t->l = l;
}

// Both policies use stock-sized search entries; candidate alignments live beside the slots.
static GAP_HOT gap_entry_t &gap_base(gap_entry_t &e) { return e; }
static GAP_HOT const gap_entry_t &gap_base(const gap_entry_t &e) { return e; }
// AlnMeth: child f of parent p takes p's gap events (in last_diff_pos, see ALN_METH_GAP), plus a
// gap opened (INS, DEL) or extended (EXT) at i. Called only under `if constexpr (P::meth)`.
enum { GAP_EV_NONE = 0, GAP_EV_INS = 1, GAP_EV_DEL = 2, GAP_EV_EXT = 3 };
static GAP_HOT void gap_meth_child(aln_meth_slot_t *x, gap_entry_t *f, const gap_entry_t &p, int ev, int i)
{
	if (ev == GAP_EV_NONE) f->last_diff_pos = p.last_diff_pos;
	else if (p.n_gapo == 0) f->last_diff_pos = (int)ALN_METH_GAP(i, 1, ev == GAP_EV_DEL); // a first gap open
	else if (ev == GAP_EV_EXT && p.n_gapo == 1) f->last_diff_pos = (int)((uint32_t)p.last_diff_pos + (1u << 16));
	else f->last_diff_pos = aln_meth_gap_arena(x, p, ev == GAP_EV_EXT, ALN_METH_GAP(i, 1, ev == GAP_EV_DEL));
}
// Bucket q's top chunk is full (or q has none): put a new chunk from the pool on top.
static GAP_COLD void gap_bucket_grow(gap_cstack_t *stack, gap_bucket_t *q)
{
	gap_chunk_t *c = gap_pool_get(stack->pool);
	c->prev = q->top;
	q->top = c;
	q->top_n = 0;
}

// Bucket q's top chunk has just been emptied: give it back to the pool.
template <class E>
static GAP_COLD void gap_bucket_shrink(gap_cstack_t *stack, gap_bucket_t *q)
{
	gap_chunk_t *c = q->top;
	q->top = c->prev;
	q->top_n = q->top? gap_chunk_entries<E>() : 0;
	gap_pool_put(stack->pool, c);
}

// The rest of gap_push: store entry t, whose score is `score`, on top of its bucket. A stack holds
// one entry type throughout (the job's policy's): its chunks are gap_chunk_of<E>.
template <class E>
static GAP_HOT void gap_cstore(gap_cstack_t *stack, int score, const E *t)
{
	gap_bucket_t *q = stack->stacks + score;
	if (__builtin_expect(q->top == 0 || q->top_n == gap_chunk_entries<E>(), 0)) // start a new chunk
		gap_bucket_grow(stack, q);
	((gap_chunk_of<E>*)q->top)->e[q->top_n] = *t;
	++(q->top_n);
	++(q->n_entries);
	++(stack->n_entries);
	if (stack->best > score) stack->best = score;
}

template <class E = gap_entry_t>
static GAP_HOT void gap_cpush(gap_cstack_t *stack, int i, bwtint_t k, bwtint_t l, int n_mm, int n_gapo, int n_gape, int n_ins, int n_del,
							 int state, int is_diff, const gap_opt_t *opt)
{
	int score = gap_cscore(stack, n_mm, n_gapo, n_gape, opt);
	E t;
	gap_centry(&gap_base(t), score, i, k, l, n_mm, n_gapo, n_gape, n_ins, n_del, state, is_diff);
	gap_cstore(stack, score, &t);
}

// Prefetches the entry gap_cpop would return now (the top of the lowest non-empty bucket). Issued at
// every Occ4 hand-off, before the expansion's children are pushed: that entry is the next pop
// unless a child scores at or below it, and it was usually pushed long before, so it is no longer
// in cache. Only the stack's bookkeeping (bucket and chunk pointers) is read; the entry itself is
// prefetched, not loaded, and nothing is changed.
//
// x86-64 only. On x86-64 (Sapphire Rapids) the pop's load was the search's largest stall. On
// Graviton4 (clang 19, hg38 --meth, -t 16) the hint cost 0.8% CPU, 2.6% more instructions with no
// stall saved, so arm64 and other targets do not compile it.
#if defined(__x86_64__) || defined(_M_X64)
constexpr bool GAP_PREFETCH_POP = true;
#else
constexpr bool GAP_PREFETCH_POP = false;
#endif
template <class E>
static inline void gap_prefetch_top(const gap_cstack_t *stack)
{
	if (!stack->n_entries) return;
	const gap_bucket_t *q = stack->stacks + stack->best;
	const E *t = ((const gap_chunk_of<E>*)q->top)->e + (q->top_n - 1);
	__builtin_prefetch(t);
	__builtin_prefetch((const char*)t + sizeof(E) - 1);
}

template <class E = gap_entry_t>
static GAP_HOT void gap_cpop(gap_cstack_t *stack, E *e)
{
	gap_bucket_t *q;
	q = stack->stacks + stack->best;
	*e = ((gap_chunk_of<E>*)q->top)->e[q->top_n - 1];
	if (__builtin_expect(--(q->top_n) == 0, 0)) // the top chunk is empty: give it back
		gap_bucket_shrink<E>(stack, q);
	--(q->n_entries);
	--(stack->n_entries);
	if (q->n_entries == 0 && stack->n_entries) { // reset best
		int i;
		for (i = stack->best + 1; i < stack->n_stacks; ++i)
			if (stack->stacks[i].n_entries != 0) break;
		stack->best = i;
	} else if (stack->n_entries == 0) stack->best = stack->n_stacks;
}

void gap_stack_push_ext(gap_stack_t *stack, int i, bwtint_t k, bwtint_t l, int n_mm, int n_gapo, int n_gape,
						int n_ins, int n_del, int state, int is_diff, const gap_opt_t *opt)
{
	gap_push(stack, i, k, l, n_mm, n_gapo, n_gape, n_ins, n_del, state, is_diff, opt);
}

void gap_stack_pop_ext(gap_stack_t *stack, gap_entry_t *e) { gap_pop(stack, e); }

void gap_stack_reset_ext(gap_stack_t *stack) { gap_reset_stack(stack); }

void gap_cstack_push_ext(gap_cstack_t *stack, int i, bwtint_t k, bwtint_t l, int n_mm, int n_gapo, int n_gape,
						 int n_ins, int n_del, int state, int is_diff, const gap_opt_t *opt)
{
	gap_check_len(i);
	gap_cpush(stack, i, k, l, n_mm, n_gapo, n_gape, n_ins, n_del, state, is_diff, opt);
}

void gap_cstack_pop_ext(gap_cstack_t *stack, gap_entry_t *e) { gap_cpop(stack, e); }

static inline void gap_shadow(int x, int len, bwtint_t max, int last_diff_pos, bwt_width_t *w)
{
	int i, j;
	for (i = j = 0; i < last_diff_pos; ++i) {
		if (w[i].w > x) w[i].w -= x;
		else if (w[i].w == x) {
			w[i].bid = 1;
			w[i].w = max - (++j);
		} // else should not happen
	}
}

static inline int int_log2(uint32_t v)
{
	int c = 0;
	if (v & 0xffff0000u) { v >>= 16; c |= 16; }
	if (v & 0xff00) { v >>= 8; c |= 8; }
	if (v & 0xf0) { v >>= 4; c |= 4; }
	if (v & 0xc) { v >>= 2; c |= 2; }
	if (v & 0x2) c |= 1;
	return c;
}

bwt_aln1_t *bwt_match_gap(bwt_t *const bwt, int len, const ubyte_t *seq, bwt_width_t *width,
						  bwt_width_t *seed_width, const gap_opt_t *opt, int *_n_aln, gap_stack_t *stack)
{ // $seq is the reverse complement of the input read
	int best_score = gap_stack_bound(opt->max_diff, opt->max_gapo, opt->max_gape, opt);
	int best_diff = opt->max_diff == INT_MAX ? INT_MAX : opt->max_diff + 1, max_diff = opt->max_diff;
	int best_cnt = 0;
	int max_entries = 0, j, _j, n_aln, m_aln;
	bwt_aln1_t *aln;

	m_aln = 4; n_aln = 0;
	aln = (bwt_aln1_t*)aln_calloc(m_aln, sizeof(bwt_aln1_t));

	// check whether there are too many N
	for (j = _j = 0; j < len; ++j)
		if (seq[j] > 3) ++_j;
	if (_j > max_diff) {
		*_n_aln = n_aln;
		return aln;
	}

	//for (j = 0; j != len; ++j) printf("#0 %d: [%d,%u]\t[%d,%u]\n", j, w[0][j].bid, w[0][j].w, w[1][j].bid, w[1][j].w);
	gap_reset_stack(stack); // reset stack
	gap_push(stack, len, 0, bwt->seq_len, 0, 0, 0, 0, 0, 0, 0, opt);

	while (stack->n_entries) {
		gap_entry_t e;
		int i, m, m_seed = 0, hit_found, allow_diff, allow_M, tmp;
		bwtint_t k, l, cnt_k[4], cnt_l[4], occ;

		if (max_entries < stack->n_entries) max_entries = stack->n_entries;
		if (stack->n_entries > opt->max_entries) break;
		gap_pop(stack, &e); // get the best entry
		k = e.k; l = e.l; // SA interval
		i = e.info&0xffff; // length
		if (!(opt->mode & BWA_MODE_NONSTOP) && (int64_t)(e.info>>21) > (int64_t)best_score + opt->s_mm) break; // no need to proceed

		m = max_diff - (e.n_mm + e.n_gapo);
		if (opt->mode & BWA_MODE_GAPE) m -= e.n_gape;
		if (m < 0) continue;
		if (seed_width) { // apply seeding
			m_seed = opt->max_seed_diff - (e.n_mm + e.n_gapo);
			if (opt->mode & BWA_MODE_GAPE) m_seed -= e.n_gape;
		}
		//printf("#1\t[%d,%d,%d,%c]\t[%d,%d,%d]\t[%u,%u]\t[%u,%u]\t%d\n", stack->n_entries, a, i, "MID"[e.state], e.n_mm, e.n_gapo, e.n_gape, width[i-1].bid, width[i-1].w, k, l, e.last_diff_pos);
		if (i > 0 && m < width[i-1].bid) continue;

		// check whether a hit is found
		hit_found = 0;
		if (i == 0) hit_found = 1;
		else if (m == 0 && (e.state == STATE_M || (opt->mode&BWA_MODE_GAPE) || e.n_gape == opt->max_gape)) { // no diff allowed
			if (bwt_match_exact_alt(bwt, i, seq, &k, &l)) hit_found = 1;
			else continue; // no hit, skip
		}

		if (hit_found) { // action for found hits
			int score = aln_score(e.n_mm, e.n_gapo, e.n_gape, opt);
			int do_add = 1;
			//printf("#2 hits found: %d:(%u,%u)\n", e.n_mm+e.n_gapo, k, l);
			if (n_aln == 0) {
				best_score = score;
				best_diff = e.n_mm + e.n_gapo;
				if (opt->mode & BWA_MODE_GAPE) best_diff += e.n_gape;
				if (!(opt->mode & BWA_MODE_NONSTOP))
					max_diff = (best_diff + 1 > opt->max_diff)? opt->max_diff : best_diff + 1; // top2 behaviour
			}
			if (score == best_score) best_cnt += l - k + 1;
			else if (best_cnt > opt->max_top2) break; // top2b behaviour
			if (e.n_gapo) { // check whether the hit has been found. this may happen when a gap occurs in a tandem repeat
				for (j = 0; j != n_aln; ++j)
					if (aln[j].k == k && aln[j].l == l) break;
				if (j < n_aln) do_add = 0;
			}
			if (do_add) { // append
				bwt_aln1_t *p;
				gap_shadow(l - k + 1, len, bwt->seq_len, e.last_diff_pos, width);
				if (n_aln == m_aln) {
					m_aln <<= 1;
					aln = (bwt_aln1_t*)aln_realloc(aln, m_aln * sizeof(bwt_aln1_t));
					memset(aln + m_aln/2, 0, m_aln/2*sizeof(bwt_aln1_t));
				}
				p = aln + n_aln;
				p->n_mm = e.n_mm; p->n_gapo = e.n_gapo; p->n_gape = e.n_gape;
				p->n_ins = e.n_ins; p->n_del = e.n_del;
				p->k = k; p->l = l;
				p->score = score;
				//fprintf(stderr, "*** n_mm=%d,n_gapo=%d,n_gape=%d,n_ins=%d,n_del=%d\n", e.n_mm, e.n_gapo, e.n_gape, e.n_ins, e.n_del);
				++n_aln;
			}
			continue;
		}

		--i;
		bwt_2occ4(bwt, k - 1, l, cnt_k, cnt_l); // retrieve Occ values
		occ = l - k + 1;
		// test whether diff is allowed
		allow_diff = allow_M = 1;
		if (i > 0) {
			int ii = i - (len - opt->seed_len);
			if (width[i-1].bid > m-1) allow_diff = 0;
			else if (width[i-1].bid == m-1 && width[i].bid == m-1 && width[i-1].w == width[i].w) allow_M = 0;
			if (seed_width && ii > 0) {
				if (seed_width[ii-1].bid > m_seed-1) allow_diff = 0;
				else if (seed_width[ii-1].bid == m_seed-1 && seed_width[ii].bid == m_seed-1
						 && seed_width[ii-1].w == seed_width[ii].w) allow_M = 0;
			}
		}
		// indels
		tmp = (opt->mode & BWA_MODE_LOGGAP)? int_log2(e.n_gape + e.n_gapo)/2+1 : e.n_gapo + e.n_gape;
		if (allow_diff && i >= opt->indel_end_skip + tmp && len - i >= opt->indel_end_skip + tmp) {
			if (e.state == STATE_M) { // gap open
				if (e.n_gapo < opt->max_gapo) { // gap open is allowed
					// insertion
					gap_push(stack, i, k, l, e.n_mm, e.n_gapo + 1, e.n_gape, e.n_ins + 1, e.n_del, STATE_I, 1, opt);
					// deletion
					for (j = 0; j != 4; ++j) {
						k = bwt->L2[j] + cnt_k[j] + 1;
						l = bwt->L2[j] + cnt_l[j];
						if (k <= l) gap_push(stack, i + 1, k, l, e.n_mm, e.n_gapo + 1, e.n_gape, e.n_ins, e.n_del + 1, STATE_D, 1, opt);
					}
				}
			} else if (e.state == STATE_I) { // extention of an insertion
				if (e.n_gape < opt->max_gape) // gap extention is allowed
					gap_push(stack, i, k, l, e.n_mm, e.n_gapo, e.n_gape + 1, e.n_ins + 1, e.n_del, STATE_I, 1, opt);
			} else if (e.state == STATE_D) { // extention of a deletion
				if (e.n_gape < opt->max_gape) { // gap extention is allowed
					if (e.n_gape + e.n_gapo < max_diff || occ < opt->max_del_occ) {
						for (j = 0; j != 4; ++j) {
							k = bwt->L2[j] + cnt_k[j] + 1;
							l = bwt->L2[j] + cnt_l[j];
							if (k <= l) gap_push(stack, i + 1, k, l, e.n_mm, e.n_gapo, e.n_gape + 1, e.n_ins, e.n_del + 1, STATE_D, 1, opt);
						}
					}
				}
			}
		}
		// mismatches
		if (allow_diff && allow_M) { // mismatch is allowed
			for (j = 1; j <= 4; ++j) {
				int c = (seq[i] + j) & 3;
				int is_mm = (j != 4 || seq[i] > 3);
				k = bwt->L2[c] + cnt_k[c] + 1;
				l = bwt->L2[c] + cnt_l[c];
				if (k <= l) gap_push(stack, i, k, l, e.n_mm + is_mm, e.n_gapo, e.n_gape, e.n_ins, e.n_del, STATE_M, is_mm, opt);
			}
		} else if (seq[i] < 4) { // try exact match only
			int c = seq[i] & 3;
			k = bwt->L2[c] + cnt_k[c] + 1;
			l = bwt->L2[c] + cnt_l[c];
			if (k <= l) gap_push(stack, i, k, l, e.n_mm, e.n_gapo, e.n_gape, e.n_ins, e.n_del, STATE_M, 0, opt);
		}
	}

	*_n_aln = n_aln;
	//fprintf(stderr, "max_entries = %d\n", max_entries);
	return aln;
}


/* ---------------------------------------------------------------------------------------
 * Interleaved search (new code in bwa-mem3, derived from bwt_match_gap above).
 *
 * gap_job_* runs bwt_match_gap's loop for one read as a resumable job. gap_job_run stops
 * before each Occ lookup, after prefetching the Occ blocks that lookup reads, and the next
 * call does the lookup and carries on. There are two kinds of lookup:
 *
 *   JOB_OCC4   the bwt_2occ4 call that expands an entry (pending = JOB_OCC4);
 *   JOB_EXACT  one step of bwt_match_exact_alt, for an entry with no differences left
 *              (pending = JOB_EXACT). The exact-match tail is run here one base per call:
 *              each call does the bwt_2occ pair for base i-1 and updates (k, l) as
 *              bwt_match_exact_alt does, with its early exits (k > l: no hit; its N check is
 *              kept but cannot fire here, see gap_job_exact_yield), and stops again before
 *              the next base. When the last base is done, the hit is
 *              handled as bwt_match_gap handles bwt_match_exact_alt's nonzero return.
 *
 * A driver that rotates among several reads' jobs then has several reads' cache misses in
 * flight at once. Each job owns its stack, widths and options, and its steps are
 * bwt_match_gap's steps in the same order, so a job's hits are exactly bwt_match_gap's for
 * the same read, except under BWA_MODE_KEEP_DIFF (bwtaln.h), which only gap_job_hit reads.
 * --------------------------------------------------------------------------------------- */

template <class P>
static GAP_HOT int gap_job_start_t(gap_job_t *j, const bwt_t *bwt)
{
	const gap_opt_t *opt = &j->opt;
	int jj, _j;
	j->best_score = gap_stack_bound(opt->max_diff, opt->max_gapo, opt->max_gape, opt);
	j->score_cut = (P::meth || (opt->mode & BWA_MODE_NONSTOP))? GAP_SCORE_LIMIT - 1 : gap_score_cut(j->best_score, opt->s_mm);
	j->best_diff = opt->max_diff == INT_MAX ? INT_MAX : opt->max_diff + 1; j->max_diff = opt->max_diff;
	j->c.s_mm = opt->s_mm; j->c.s_gapo = opt->s_gapo; j->c.s_gape = opt->s_gape; j->c.mode = opt->mode;
	j->c.max_entries = opt->max_entries; j->c.max_gapo = opt->max_gapo; j->c.max_gape = opt->max_gape;
	j->c.max_seed_diff = opt->max_seed_diff; j->c.indel_end_skip = opt->indel_end_skip;
	j->c.max_del_occ = opt->max_del_occ; j->c.seed_off = j->len - opt->seed_len;
	j->best_cnt = 0; j->top2b = 0;
	j->max_entries = 0;
	j->m_aln = P::meth ? 0 : 4; j->n_aln = 0;
	// Stock transfers this array to the read. Meth queues hits in its slot's owned vectors,
	// so allocating here would leak on both early completion and every slot reuse.
	j->aln = P::meth ? nullptr : (bwt_aln1_t*)aln_calloc(j->m_aln, sizeof(bwt_aln1_t));
	j->pending = 0;
	j->probe_entry = 0;

	// reset stack (upstream's gap_reset_stack): a no-op after a finished job, which released it.
	// Done before the N check so that a read refused there leaves no chunk on the stack either.
	gap_release_cstack(j->stack);

	// check whether there are too many N
	for (jj = _j = 0; jj < j->len; ++jj)
		if (j->seq[jj] > 3) ++_j;
	if (_j > j->max_diff) return 1;
	gap_check_len(j->len); // before the proof, which would end an over-long read without the error

	// plain aln: a read with no exact occurrence (its width walk restarted) may be proven to have no
	// hit within max_diff unit edits (aln_plain_prove_nohit); it then ends here with none, as its
	// search would. Null aln_plain_prove_ref (--meth, --known-snvs windows, other callers): no proof.
	// Penalties whose scores may not fit the stack (gap_scores_fit) keep the read on the search, so
	// that it still exits on an unrepresentable score as before.
	if (!P::meth && aln_plain_prove_ref && (opt->mode & BWA_MODE_GAPE) && opt->max_diff >= ALN_METH_PH_MIN_DIFF &&
		gap_scores_fit(opt, j->stack->n_stacks) &&
		j->len > 0 && j->width[j->len - 1].bid >= 1 && aln_plain_prove_nohit(j, bwt))
		return 1;

	gap_cpush<typename P::entry_t>(j->stack, j->len, 0, bwt->seq_len, 0, 0, 0, 0, 0, 0, 0, opt);
	return 0;
}

int gap_job_start(gap_job_t *j, const bwt_t *bwt) { return gap_job_start_t<AlnStock>(j, bwt); }

/* bwt_match_gap's action for a found hit (entry e, SA interval [k, l]), except under
 * BWA_MODE_KEEP_DIFF: the first hit leaves max_diff as it is, and a hit past the search's own
 * top-2 ceiling (its first hit's differences + 1) shadows nothing and makes a later gapped hit at
 * its interval a duplicate only if it has no more differences than that hit (below). Returns 1
 * where bwt_match_gap breaks out of its loop (top2b behaviour). */
template <class P>
static GAP_COLD int gap_job_hit(gap_job_t *J, const bwt_t *bwt, const gap_entry_t *e, bwtint_t k, bwtint_t l)
{
	const gap_opt_t *opt = &J->opt;
	int score = aln_score(e->n_mm, e->n_gapo, e->n_gape, opt);
	int do_add = 1, j;
	if (J->n_aln == 0) {
		J->best_score = score;
		if (!(opt->mode & BWA_MODE_NONSTOP)) J->score_cut = gap_score_cut(score, opt->s_mm);
		J->best_diff = e->n_mm + e->n_gapo;
		if (opt->mode & BWA_MODE_GAPE) J->best_diff += e->n_gape;
		// BWA_MODE_KEEP_DIFF (not in upstream, so bwt_match_gap does not read it): under positive -e
		// the budget also bounds a long deletion's extension once its partial match has at least -d
		// occurrences (gap_job_step; -e bounds it too), so a search whose hits are filtered by the
		// ceiling afterwards (the plain --known-snvs ALT-window search without -N; ks_research,
		// which takes no ceiling anyway under NONSTOP) keeps the read's original budget.
		if (!(opt->mode & (BWA_MODE_NONSTOP | BWA_MODE_KEEP_DIFF)))
			J->max_diff = (J->best_diff + 1 > opt->max_diff)? opt->max_diff : J->best_diff + 1; // top2 behaviour
	}
	if (score == J->best_score) J->best_cnt += l - k + 1;
	else if (J->best_cnt > opt->max_top2) { J->top2b = 1; return 1; } // top2b behaviour
	// BWA_MODE_KEEP_DIFF: the caller filters this search's hits by a difference cap afterwards,
	// which can be tighter than the budget the search ran with. Stock's duplicate check and
	// gap_shadow both assume an earlier hit is kept, so a hit that cap drops could hide one it
	// keeps at the same SA interval (gapped rows in a tandem repeat). Under the bit, a hit past the
	// search's own top-2 ceiling (its first hit's differences + 1, which stock's search would never
	// have reported) does not shadow its rows, and makes a later gapped hit a duplicate only if it
	// has no more differences than that hit (any cap that keeps the later hit then keeps it too).
	// A hit within that ceiling keeps stock's rules, so two alignments that end at the same
	// reference base are still reported once when both would pass. That is the whole guarantee:
	// the ceiling is this search's own, not the caller's cap, which this search cannot know (it
	// depends on the other index's hits and on what this search finds later). So where the cap is
	// tighter than this ceiling, a hit between the two, which the first hit can be, still hides
	// what stock's rules let it hide.
	const int keep = opt->mode & BWA_MODE_KEEP_DIFF;
	const int gape = (opt->mode & BWA_MODE_GAPE) != 0;
	const int diffs = e->n_mm + e->n_gapo + (gape ? e->n_gape : 0);
	if (e->n_gapo) { // check whether the hit has been found. this may happen when a gap occurs in a tandem repeat
		for (j = 0; j != J->n_aln; ++j) {
			if (J->aln[j].k != k || J->aln[j].l != l) continue;
			const int prev_diffs = J->aln[j].n_mm + J->aln[j].n_gapo + (gape ? J->aln[j].n_gape : 0);
			if (!keep || prev_diffs <= diffs || prev_diffs <= J->best_diff + 1) break;
		}
		if (j < J->n_aln) do_add = 0;
	}
	if (do_add) { // append
		bwt_aln1_t *p;
		if (!keep || diffs <= J->best_diff + 1)
			gap_shadow(l - k + 1, J->len, bwt->seq_len, e->last_diff_pos, J->width);
		if (J->n_aln == J->m_aln) {
			J->m_aln <<= 1;
			J->aln = (bwt_aln1_t*)aln_realloc(J->aln, J->m_aln * sizeof(bwt_aln1_t));
			memset(J->aln + J->m_aln/2, 0, J->m_aln/2*sizeof(bwt_aln1_t));
		}
		p = J->aln + J->n_aln;
		p->n_mm = e->n_mm; p->n_gapo = e->n_gapo; p->n_gape = e->n_gape;
		p->n_ins = e->n_ins; p->n_del = e->n_del;
		p->k = k; p->l = l;
		p->score = score;
		++J->n_aln;
	}
	return 0;
}

/* bwt_match_exact_alt's next base, seq[i-1], for the entry in J->e: saves (i, k, l), prefetches
 * the two Occ blocks bwt_2occ(k - 1, l) reads and returns 1 (yield). Its N check (return 0, no
 * match) mirrors bwt_match_exact_alt but cannot fire from either call site in gap_job_step. */
static GAP_HOT int gap_job_exact_yield(gap_job_t *J, const bwt_t *bwt, int i, bwtint_t k, bwtint_t l)
{
	// Kept to mirror bwt_match_exact_alt. Unreachable from both call sites: an N in the read
	// forces a width restart, so an entry that reaches the tail with no differences left has
	// no N ahead of it.
	if (J->seq[i - 1] > 3) return 0; // there is an N here. no match
	J->pending = JOB_EXACT;
	J->i = i; J->k = k; J->l = l;
	bwt_prefetch_2occ(bwt, k, l);
	return 1;
}

/* gap_cpush for the children of one expansion in gap_job_step, one behind: the child is built into
 * *f, and the child held there before it (if *f_score >= 0) is stored first. So every child but
 * the last is stored in push order, and the last stays in *f; gap_job_step then stores it or
 * forwards it (see there). Storing each child just before the next push, rather than at its own
 * push, changes nothing another push or the next pop can see: no pop runs in between, and the
 * next push stores after it whatever bucket it goes to. */
template <class E>
static GAP_HOT void gap_cpush_defer(gap_cstack_t *stack, E *f, int *f_score, int i, bwtint_t k, bwtint_t l,
								   int n_mm, int n_gapo, int n_gape, int n_ins, int n_del, int state, int is_diff,
								   const gap_job_const_t *opt)
{
	if (*f_score >= 0) gap_cstore(stack, *f_score, f);
	*f_score = gap_cscore(stack, n_mm, n_gapo, n_gape, opt);
	gap_centry(&gap_base(*f), *f_score, i, k, l, n_mm, n_gapo, n_gape, n_ins, n_del, state, is_diff);
}

/* Top-of-stack forwarding. After an expansion, bwt_match_gap pops the stack's best entry: the last
 * entry of the lowest non-empty bucket. When the expansion's last child went into that bucket (its
 * score is at most stack->best once the other children are stored), that child is the entry the
 * pop returns, and it is still in f, so it is used from there (fwd = 1) and never stored or loaded.
 * The loop top treats it as on the stack: n = stack->n_entries + 1 entries for the "is the stack
 * empty", max_entries and -m tests, exactly the count a push would have made. A push then pop of
 * it would leave the stack as it is now: its bucket's count goes up and back down, the total too,
 * and best, which was min(best, f_score) = f_score in between, goes back by gap_cpop's rescan to
 * the lowest non-empty bucket, which is the current best (best always names the lowest non-empty
 * bucket, or n_stacks for an empty stack). Otherwise (f_score > stack->best) the pop would return
 * an older entry, so f is stored and popped as usual. The forwarded entry is consumed by the very
 * next pass of the loop, before any yield, so nothing about it is kept in the job. */
template <class P>
static GAP_HOT int gap_job_step(gap_job_t *J, const bwt_t *bwt, typename P::ext_t *X)
{
	typedef typename P::entry_t E;
	(void)X;
	const gap_job_const_t *opt = &J->c; // the options it reads, copied by gap_job_start
	gap_cstack_t *stack = J->stack;
	const ubyte_t *seq = J->seq;
	bwt_width_t *width = J->width, *seed_width = J->seed_width;
	const int len = J->len;
	int j;
	E f; // the last child of the last expansion, while f_score >= 0 (gap_cpush_defer)
	int f_score = -1, fwd = 0; // fwd: f is the entry the next pop would return (forwarding, above)

	for (;;) {
		E ee; // the entry popped (AlnMeth: with its gap events)
		gap_entry_t &e = gap_base(ee);
		int i, m, m_seed, allow_diff, allow_M, tmp;
		bwtint_t k, l, cnt_k[4], cnt_l[4], occ;

		if (J->pending == JOB_OCC4) { // resume at the Occ lookup
			J->pending = 0;
			e = J->e; i = J->i; m = J->m; m_seed = J->m_seed; k = J->k; l = J->l;
		} else if (J->pending == JOB_EXACT) { // resume at one step of bwt_match_exact_alt
			bwtint_t ok, ol;
			ubyte_t c;
			J->pending = 0;
			i = J->i; k = J->k; l = J->l;
			c = seq[i - 1];
			bwt_2occ(bwt, k - 1, l, c, &ok, &ol);
			k = bwt->L2[c] + ok + 1;
			l = bwt->L2[c] + ol;
			if (k > l) continue; // no match
			if (--i > 0) {
				if (gap_job_exact_yield(J, bwt, i, k, l)) return 0;
				continue; // an N: no match
			}
			// bwt_match_exact_alt returns l - k + 1 as an int; bwt_match_gap tests it for nonzero
			if ((uint32_t)(l - k + 1) == 0) continue;
			if (P::meth) { // AlnMeth: the hit waits for the next flush
				aln_meth_hit(X, &J->e, k, l);
				continue;
			}
			if (gap_job_hit<P>(J, bwt, &J->e, k, l)) break;
			continue;
		} else {
			if (P::meth && J->pending == JOB_FLUSH) {
				J->pending = 0;
				if (aln_meth_resume(X, J, &ee)) break; // the flush was the last (or a bind ended the search)
				m_seed = 0;
			} else {
				const int n_entries = stack->n_entries + fwd; // with a forwarded entry counted as pushed
				if (!n_entries) break;
				m_seed = 0;
				if (J->max_entries < n_entries) J->max_entries = n_entries;
				if (n_entries > opt->max_entries) {
					if (P::meth) aln_meth_flag(X, ALN_METH_BIND_M);
					break;
				}
				if (fwd) { ee = f; fwd = 0; } // the entry gap_cpop would return
				else gap_cpop<E>(stack, &ee); // get the best entry
				if (P::meth && aln_meth_needs_flush(X, (int)(e.info>>21))) {
					// Candidate buffer is full: hold the next entry while resolving windows.
					J->e = e;
					J->pending = JOB_FLUSH;
					return 0;
				}
			}
			k = e.k; l = e.l; // SA interval
			i = e.info&0xffff; // length
			if ((int)(e.info>>21) > J->score_cut) break; // no need to proceed (score_cut: see gap_score_cut; never under NONSTOP)

			m = J->max_diff - (e.n_mm + e.n_gapo);
			if (opt->mode & BWA_MODE_GAPE) m -= e.n_gape;
			if (m < 0) continue;
			if (seed_width) { // apply seeding
				m_seed = opt->max_seed_diff - (e.n_mm + e.n_gapo);
				if (opt->mode & BWA_MODE_GAPE) m_seed -= e.n_gape;
			}
			if (i > 0 && m < width[i-1].bid) continue;

			// check whether a hit is found
			if (i == 0) { // hit found
				if (P::meth) { // AlnMeth: the hit waits for the next flush
					aln_meth_hit(X, &e, k, l);
					continue;
				}
				if (gap_job_hit<P>(J, bwt, &e, k, l)) break;
				continue;
			} else if (m == 0 && (e.state == STATE_M || (opt->mode&BWA_MODE_GAPE) || e.n_gape == opt->max_gape)) { // no diff allowed
				// bwt_match_exact_alt(bwt, i, seq, &k, &l), one base per call (JOB_EXACT above)
				J->e = e;
				if (gap_job_exact_yield(J, bwt, i, k, l)) return 0;
				continue; // an N: no hit, skip
			}

			--i;
			// yield before the Occ lookup, bwt_2occ4(k - 1, l)
			J->pending = JOB_OCC4;
			J->e = e; J->i = i; J->m = m; J->m_seed = m_seed; J->k = k; J->l = l;
			bwt_prefetch_2occ(bwt, k, l);
			if constexpr (P::meth && GAP_PREFETCH_POP) gap_prefetch_top<E>(stack); // the next pop's entry (x86-64)
			return 0;
		}

		bwt_2occ4(bwt, k - 1, l, cnt_k, cnt_l); // retrieve Occ values
		occ = l - k + 1;
		f_score = -1; // no child held yet
		// test whether diff is allowed
		allow_diff = allow_M = 1;
		if (i > 0) {
			int ii = i - opt->seed_off; // i - (len - seed_len)
			if (width[i-1].bid > m-1) allow_diff = 0;
			else if (width[i-1].bid == m-1 && width[i].bid == m-1 && width[i-1].w == width[i].w) allow_M = 0;
			if (seed_width && ii > 0) {
				if (seed_width[ii-1].bid > m_seed-1) allow_diff = 0;
				else if (seed_width[ii-1].bid == m_seed-1 && seed_width[ii].bid == m_seed-1
						 && seed_width[ii-1].w == seed_width[ii].w) allow_M = 0;
			}
		}
		// indels
		tmp = (opt->mode & BWA_MODE_LOGGAP)? int_log2(e.n_gape + e.n_gapo)/2+1 : e.n_gapo + e.n_gape;
		if (allow_diff && i >= opt->indel_end_skip + tmp && len - i >= opt->indel_end_skip + tmp) {
			if (e.state == STATE_M) { // gap open
				if (e.n_gapo < opt->max_gapo) { // gap open is allowed
					// insertion
					gap_cpush_defer(stack, &f, &f_score, i, k, l, e.n_mm, e.n_gapo + 1, e.n_gape, e.n_ins + 1, e.n_del, STATE_I, 1, opt);
					if constexpr (P::meth) gap_meth_child(X, &f, e, GAP_EV_INS, i);
					// deletion
					for (j = 0; j != 4; ++j) {
						k = bwt->L2[j] + cnt_k[j] + 1;
						l = bwt->L2[j] + cnt_l[j];
						if (k <= l) {
							gap_cpush_defer(stack, &f, &f_score, i + 1, k, l, e.n_mm, e.n_gapo + 1, e.n_gape, e.n_ins, e.n_del + 1, STATE_D, 1, opt);
							if constexpr (P::meth) gap_meth_child(X, &f, e, GAP_EV_DEL, i);
						}
					}
				}
			} else if (e.state == STATE_I) { // extention of an insertion
				if (e.n_gape < opt->max_gape) { // gap extention is allowed
					gap_cpush_defer(stack, &f, &f_score, i, k, l, e.n_mm, e.n_gapo, e.n_gape + 1, e.n_ins + 1, e.n_del, STATE_I, 1, opt);
					if constexpr (P::meth) gap_meth_child(X, &f, e, GAP_EV_EXT, i);
				}
			} else if (e.state == STATE_D) { // extention of a deletion
				if (e.n_gape < opt->max_gape) { // gap extention is allowed
					if (e.n_gape + e.n_gapo < J->max_diff || occ < opt->max_del_occ) {
						for (j = 0; j != 4; ++j) {
							k = bwt->L2[j] + cnt_k[j] + 1;
							l = bwt->L2[j] + cnt_l[j];
							if (k <= l) {
								gap_cpush_defer(stack, &f, &f_score, i + 1, k, l, e.n_mm, e.n_gapo, e.n_gape + 1, e.n_ins, e.n_del + 1, STATE_D, 1, opt);
								if constexpr (P::meth) gap_meth_child(X, &f, e, GAP_EV_EXT, i);
							}
						}
					}
				}
			}
		}
		// mismatches
		if (allow_diff && allow_M) { // mismatch is allowed
			for (j = 1; j <= 4; ++j) {
				int c = (seq[i] + j) & 3;
				int is_mm = (j != 4 || seq[i] > 3);
				k = bwt->L2[c] + cnt_k[c] + 1;
				l = bwt->L2[c] + cnt_l[c];
				if (k <= l) {
					gap_cpush_defer(stack, &f, &f_score, i, k, l, e.n_mm + is_mm, e.n_gapo, e.n_gape, e.n_ins, e.n_del, STATE_M, is_mm, opt);
					if constexpr (P::meth) gap_meth_child(X, &f, e, GAP_EV_NONE, i);
				}
			}
		} else if (seq[i] < 4) { // try exact match only
			int c = seq[i] & 3;
			k = bwt->L2[c] + cnt_k[c] + 1;
			l = bwt->L2[c] + cnt_l[c];
			if (k <= l) {
				gap_cpush_defer(stack, &f, &f_score, i, k, l, e.n_mm, e.n_gapo, e.n_gape, e.n_ins, e.n_del, STATE_M, 0, opt);
				if constexpr (P::meth) gap_meth_child(X, &f, e, GAP_EV_NONE, i);
			}
		}
		if (f_score >= 0) { // the last child: forward it if the next pop would return it, else store it
			if (f_score <= stack->best) fwd = 1;
			else gap_cstore(stack, f_score, &f);
		}
	}
	if (P::meth && aln_meth_has_pending(X)) { // AlnMeth: every way the search ends flushes its hits
		aln_meth_set_final(X);
		J->pending = JOB_FLUSH;
		return 0;
	}
	gap_release_cstack(stack); // the read is done: its stack's chunks go back to the pool
	return 1;
}

// gap_job_step as a call (the driver inlines it through gap_slots_run); for the unit tests.
int gap_job_run(gap_job_t *J, const bwt_t *bwt) { return gap_job_step<AlnStock>(J, bwt, nullptr); }

/* New code: bwt_cal_width (bwtaln.cpp) as a resumable walk, so that a read's widths can be computed
 * interleaved with other reads' work. width_walk_run runs bwt_cal_width's loop until the next base
 * that needs an Occ lookup, prefetches the two Occ blocks that lookup reads (bwt_prefetch_2occ) and
 * returns 0; the next call does the lookup and carries on. It returns 1 once width[0..len] is
 * written, holding exactly what bwt_cal_width writes. */
void width_walk_init(width_walk_t *w, const bwt_t *bwt, int len, const ubyte_t *str, bwt_width_t *width)
{
	w->str = str; w->width = width; w->len = len;
	w->i = 0; w->bid = 0; w->pending = 0;
	w->k = 0; w->l = bwt->seq_len;
}

static GAP_HOT int width_walk_step(width_walk_t *w, const bwt_t *bwt)
{
	bwtint_t k = w->k, l = w->l, ok, ol;
	int i = w->i, bid = w->bid;
	for (; i < w->len; ++i) {
		ubyte_t c = w->str[i];
		if (c < 4) {
			if (!w->pending) { // yield before the lookup
				w->pending = 1;
				w->i = i; w->bid = bid; w->k = k; w->l = l;
				bwt_prefetch_2occ(bwt, k, l);
				return 0;
			}
			w->pending = 0;
			bwt_2occ(bwt, k - 1, l, c, &ok, &ol);
			k = bwt->L2[c] + ok + 1;
			l = bwt->L2[c] + ol;
		}
		if (k > l || c > 3) { // then restart
			k = 0;
			l = bwt->seq_len;
			++bid;
		}
		w->width[i].w = l - k + 1;
		w->width[i].bid = bid;
	}
	w->width[w->len].w = 0;
	w->width[w->len].bid = ++bid;
	w->i = i; w->bid = bid; w->k = k; w->l = l;
	return 1;
}

int width_walk_run(width_walk_t *w, const bwt_t *bwt) { return width_walk_step(w, bwt); }

/* New code: the slot loop of bwa_cal_sa_reg_gap_group (bwtaln.cpp) as one function, with the
 * job and width-walk steps inlined, so a step costs no call and return, and the per-read
 * events (widths done, search done) go back to the caller. Which slot is stepped when changes
 * only the interleaving: each read's own steps run in the same order. */
/* AlnMeth: slot s yielded for a flush. It is parked (skipped until the driver unparks it); returns 1
 * when the driver should flush now: half the group's slots are parked, or every active one. */
static GAP_HOT int gap_slot_park(gap_slot_core_t *, void *, int) { return 0; }
static GAP_HOT int gap_slot_park(gap_slot_core_t *s, aln_meth_slot_t *ext, int i)
{
	aln_meth_group_t *g = ext[i].grp;
	s->state = GAP_SLOT_PARKED;
	++g->n_parked;
	return g->n_parked >= g->k_park || g->n_parked >= g->n_active;
}

// Slot i's policy state: none for AlnStock (ext is null), ext[i] for AlnMeth.
static GAP_HOT void *gap_slot_ext(void *, int) { return nullptr; }
template <class T> static GAP_HOT T *gap_slot_ext(T *ext, int i) { return ext + i; }

template <class P>
static GAP_HOT int gap_slots_run_t(gap_slot_core_t *slots, int n, int *pos, const bwt_t *bwt, typename P::ext_t *ext)
{
	int i = *pos;
	for (;;) {
		if (++i == n) i = 0;
		gap_slot_core_t *s = &slots[i];
		if (s->state == GAP_SLOT_SEARCH) {
			if (gap_job_step<P>(&s->job, bwt, gap_slot_ext(ext, i))) break;
			if (P::meth && s->job.pending == JOB_FLUSH && gap_slot_park(s, ext, i)) break; // AlnMeth: flush the parked slots
		} else if (s->state == GAP_SLOT_WIDTHS) {
			if (!s->widths_done) s->widths_done = width_walk_step(&s->ww, bwt);
			if (!s->seed_done) s->seed_done = width_walk_step(&s->sw, bwt);
			if (s->widths_done && s->seed_done) break;
		}
	}
	*pos = i;
	return i;
}

int gap_slots_run(gap_slot_core_t *slots, int n, int *pos, const bwt_t *bwt)
{
	return gap_slots_run_t<AlnStock>(slots, n, pos, bwt, nullptr);
}

int gap_slots_run_meth(gap_slot_core_t *slots, int n, int *pos, const bwt_t *bwt, aln_meth_slot_t *ext)
{
	return gap_slots_run_t<AlnMeth>(slots, n, pos, bwt, ext);
}

int gap_job_start_meth(gap_job_t *j, const bwt_t *bwt) { return gap_job_start_t<AlnMeth>(j, bwt); }


} // namespace bwa_aln
