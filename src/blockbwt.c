/* BWT construction by sorting suffixes one range of prefixes at a time.
 *
 * Suffixes are scattered by their first 8 bases, a range of 8-mers at a time so
 * that only a batch of them is in memory, and each 8-mer is sorted on its own:
 * by the next bases, kept in the record, then by 32-base words of the text.
 * Suffixes that still agree after V bases are ordered by a difference cover
 * sample (Burkhardt and Karkkainen, 2003): for any two suffixes i and j there is
 * a d < V with i+d and j+d both sampled, and the order of all sampled suffixes
 * is computed first. This is Karkkainen's blockwise suffix sorting (2007). An
 * 8-mer that a repeat makes too large to sort at once is cut into parts at some
 * of its own suffixes, taken at random, so memory does not depend on the text.
 * Every step is exact, so the batch size and thread count do not change the result.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "blockbwt.h"
#include "utils.h" // realtime()

#ifndef MIN_V_BIT
#define MIN_V_BIT 9    // V is at least 512
#endif
#define MAX_V_BIT 15
#define MAX_DC 256     // residues in a difference cover
#ifndef MIN_PART
#define MIN_PART 4096  // the largest part may always have this many suffixes, however small the batch
#endif
#ifndef N_CAND
#define N_CAND 64      // random suffixes per part when cutting an 8-mer
#endif
#ifndef SCAN_CHUNK
#define SCAN_CHUNK 16384 // words of text that a thread scans at a time: a repeat makes some of them slower
#endif
#ifndef MAX_KEY_BIT
#define MAX_KEY_BIT 28
#endif
#ifndef SEED
#define SEED(t0) hash64((uint64_t)((t0) * 1e6)) // hashed: seeds that differ in low bits would draw the same suffixes
#endif
#define N_BUCKET 65536 // 8-mers
#define WC 16          // records buffered per part and thread
#define EQ (1ULL << 63) // sample sort: same first bases as the record before

typedef struct { uint64_t w, r; } pair_t;

typedef struct {
	const uint64_t *t;
	int64_t len;
	int n_thread;
	uint64_t seed; // not the same in each run, or a text could be made to defeat the random choices
	int pos_bit, key_bit; // a record is key_bit bits of key, 0s, 2 bits of preceding base, pos_bit bits of position
	uint64_t pos_mask, low_mask;
	// difference cover sample; rank is 0 while the sample itself is being sorted
	int v_bit, n_dc, dc[MAX_DC];  // V is 1<<v_bit; dc[]: the residues sampled, ascending
	int16_t dc_id[1<<MAX_V_BIT];  // index in dc[], or -1
	uint16_t dc_at[1<<MAX_V_BIT]; // dc_at[d]: some a with a and a+d (mod V) both in dc[]
	uint32_t *rank;               // see slot()
	// parts, sorted one by one: 8-mer b is parts first[b]..first[b+1]-1, only one unless it was cut
	int first[N_BUCKET + 1];
	int64_t *cut; // the first suffix of each part, not set for the first part of an 8-mer
} ctx_t;

static inline uint64_t base_at(const uint64_t *t, int64_t i) { return t[i>>5] >> (62 - ((i&31)<<1)) & 3; }

static inline uint64_t word_at(const uint64_t *t, int64_t i) // 32 bases from i
{
	int s = (i&31) << 1;
	return s? t[i>>5] << s | t[(i>>5)+1] >> (64 - s) : t[i>>5];
}

static inline uint64_t hash64(uint64_t x) // from splitmix64
{
	x = (x ^ x >> 30) * 0xbf58476d1ce4e5b9ULL;
	x = (x ^ x >> 27) * 0x94d049bb133111ebULL;
	return x ^ x >> 31;
}

/*** difference cover ***/

static void dc_init(ctx_t *g) // Colbourn and Ling, 2000
{
	const int v = 1 << g->v_bit;
	int r = 0, i, j, k, x = 0;
	int step[6], num[6];
	while (24*r*r + 36*r + 13 < v) ++r;
	step[0] = 1, num[0] = r; step[1] = r + 1, num[1] = 1; step[2] = 2*r + 1, num[2] = r;
	step[3] = 4*r + 3, num[3] = 2*r + 1; step[4] = 2*r + 2, num[4] = r + 1; step[5] = 1, num[5] = r;
	memset(g->dc_id, -1, sizeof(g->dc_id));
	g->dc_id[0] = g->dc[0] = 0, g->n_dc = 1;
	for (i = 0; i < 6; ++i)
		for (j = 0; j < num[i]; ++j)
			x += step[i], g->dc_id[x] = g->n_dc, g->dc[g->n_dc++] = x;
	for (k = 0; k < v; ++k) { // they cover every k
		for (i = 0; g->dc_id[(g->dc[i] + k) % v] < 0; ++i) {}
		g->dc_at[k] = g->dc[i];
	}
}

static inline int64_t slot(const ctx_t *g, int64_t i) // where the rank of sampled suffix i is: ranks are in text order
{
	return (i >> g->v_bit) * g->n_dc + g->dc_id[i & ((1 << g->v_bit) - 1)];
}

static inline int64_t dc_shift(const ctx_t *g, int64_t i, int64_t j) // a d < V such that i+d and j+d are sampled
{
	const int64_t mask = (1 << g->v_bit) - 1;
	return (g->dc_at[(j - i) & mask] - i) & mask;
}

static inline int dc_less(const ctx_t *g, int64_t i, int64_t j) // i and j agree on V bases
{
	int64_t d = dc_shift(g, i, j);
	return g->rank[slot(g, i + d)] < g->rank[slot(g, j + d)];
}

/*** sorting ***/

static void sort_pair(const ctx_t *g, pair_t *a, int64_t n) // by w; three-way quicksort; n < 1<<32
{
	while (n > 16) {
		int64_t lt = 0, gt = n, i = 0;
		uint64_t h = hash64(n ^ g->seed), x = a[(h >> 32) * n >> 32].w, y = a[n>>1].w, z = a[(uint32_t)h * (uint64_t)n >> 32].w, p;
		pair_t t;
		p = x < y? (y < z? y : x < z? z : x) : (x < z? x : y < z? z : y);
		while (i < gt) {
			if (a[i].w < p) t = a[i], a[i++] = a[lt], a[lt++] = t;
			else if (a[i].w > p) t = a[i], a[i] = a[--gt], a[gt] = t;
			else ++i;
		}
		if (lt < n - gt) sort_pair(g, a, lt), a += gt, n -= gt; // recurse into the smaller side
		else sort_pair(g, a + gt, n - gt), n = lt;
	}
	{
		int64_t i, j;
		for (i = 1; i < n; ++i) {
			pair_t t = a[i];
			for (j = i; j > 0 && a[j-1].w > t.w; --j) a[j] = a[j-1];
			a[j] = t;
		}
	}
}

#define POS(z) ((int64_t)((z).r & g->pos_mask))

static void sort_dc(const ctx_t *g, pair_t *a, int64_t n) // by the sample; quicksort; w is not kept
{
	int64_t i, j;
	uint64_t t;
	while (n > 8) {
		const uint64_t h = hash64(n ^ g->seed);
		int64_t m = 0, x = (h >> 32) * n >> 32, y = n >> 1, z = (uint32_t)h * (uint64_t)n >> 32, p;
		if (dc_less(g, POS(a[y]), POS(a[x]))) i = x, x = y, y = i;
		if (dc_less(g, POS(a[z]), POS(a[y]))) y = dc_less(g, POS(a[z]), POS(a[x]))? x : z;
		t = a[0].r, a[0].r = a[y].r, a[y].r = t;
		p = POS(a[0]);
		for (i = 1; i < n; ++i) {
			if (i + 16 < n) {
				int64_t q = POS(a[i+16]);
				__builtin_prefetch(&g->rank[slot(g, q + dc_shift(g, q, p))]);
			}
			t = a[i].r, a[i].r = a[m+1].r, a[m+1].r = t; // always, to avoid a branch
			m += dc_less(g, (int64_t)(t & g->pos_mask), p);
		}
		t = a[0].r, a[0].r = a[m].r, a[m].r = t;
		if (m < n - m - 1) sort_dc(g, a, m), a += m + 1, n -= m + 1;
		else sort_dc(g, a + m + 1, n - m - 1), n = m;
	}
	for (i = 1; i < n; ++i) {
		t = a[i].r;
		for (j = i; j > 0 && dc_less(g, (int64_t)(t & g->pos_mask), POS(a[j-1])); --j) a[j].r = a[j-1].r;
		a[j].r = t;
	}
}

// Sort suffixes that agree on their first `depth` bases, zeros past the end included.
static void refine(const ctx_t *g, pair_t *a, int64_t n, int64_t depth)
{
	int64_t i, j, e;
	uint64_t diff;
	for (;; depth += 32) { // until they differ
		for (i = e = 0; i < n; ++i) // suffixes that have ended: the shortest first. There are at most 32 or so
			if (POS(a[i]) + depth >= g->len) {
				pair_t t = a[i];
				a[i] = a[e];
				for (j = e++; j > 0 && POS(a[j-1]) < POS(t); --j) a[j] = a[j-1];
				a[j] = t;
			}
		a += e, n -= e;
		if (n < 2) return;
		if (depth >> g->v_bit) {
			if (g->rank) sort_dc(g, a, n);
			else for (i = 1; i < n; ++i) a[i].r |= EQ;
			return;
		}
		for (i = 0, diff = 0; i < n; ++i) {
			if (i + 8 < n) __builtin_prefetch(&g->t[(POS(a[i+8]) + depth) >> 5]);
			a[i].w = word_at(g->t, POS(a[i]) + depth);
			diff |= a[i].w ^ a[0].w;
		}
		if (diff) break;
	}
	if (n == 2) { // most groups
		if (a[0].w > a[1].w) { pair_t t = a[0]; a[0] = a[1], a[1] = t; }
		return;
	}
	sort_pair(g, a, n);
	for (i = 0; i < n; i = j) {
		for (j = i + 1; j < n && a[j].w == a[i].w; ++j) {}
		if (j - i > 1) refine(g, a + i, j - i, depth + 32);
	}
}

typedef struct { pair_t *p; int64_t m; } buf_t;

static int sort_bucket(const ctx_t *g, uint64_t *a, int64_t n, buf_t *b) // n < 1<<32
{
	const int sh = 64 - g->key_bit;
	int64_t i, j, k;
	if (b->m < n) { // the largest bucket comes first: one allocation of 16 bytes per suffix
		free(b->p);
		b->m = n;
		if ((b->p = (pair_t*)malloc(n * sizeof(pair_t))) == 0) { b->m = 0; return -1; }
	}
	if (n <= 64) {
		for (i = 1; i < n; ++i) {
			uint64_t t = a[i];
			for (j = i; j > 0 && a[j-1] > t; --j) a[j] = a[j-1];
			a[j] = t;
		}
	} else { // two or four radix passes, so that the result ends in a[]
		const int n_pass = n < 4096? 4 : 2, bit = (g->key_bit + n_pass - 1) / n_pass, mask = (1<<bit) - 1;
		uint32_t *c;
		uint64_t *x = a, *y;
		int p;
		if ((c = (uint32_t*)calloc((size_t)n_pass << bit, 4)) == 0) return -1;
		for (i = 0; i < n; ++i)
			for (p = 0; p < n_pass; ++p) ++c[(p << bit) + (a[i] >> (sh + p * bit) & mask)];
		for (p = 0, y = (uint64_t*)b->p; p < n_pass; ++p) {
			uint32_t *q = &c[p << bit], s = 0;
			uint64_t *z;
			for (k = 0; k <= mask; ++k) { uint32_t t = q[k]; q[k] = s, s += t; }
			for (i = 0; i < n; ++i) y[q[x[i] >> (sh + p * bit) & mask]++] = x[i];
			z = x, x = y, y = z;
		}
		free(c);
	}
	for (i = 0; i < n; i = j) {
		if (i + 33 < n && a[i+32] >> sh == a[i+33] >> sh) {
			__builtin_prefetch(&g->t[((a[i+32] & g->pos_mask) + 24) >> 5]);
			__builtin_prefetch(&g->t[((a[i+33] & g->pos_mask) + 24) >> 5]);
		}
		for (j = i + 1; j < n && a[j] >> sh == a[i] >> sh; ++j) {}
		if (j - i == 1) { a[i] &= g->low_mask; continue; } // the top key bit is not EQ
		for (k = i; k < j; ++k) b->p[k-i].r = a[k] & g->low_mask;
		refine(g, b->p, j - i, 8 + g->key_bit / 2);
		for (k = i; k < j; ++k) a[k] = b->p[k-i].r; // without the key, with EQ
	}
	return 0;
}

/*** scattering ***/

typedef struct { uint64_t *buf; uint8_t *n; } wc_t; // write-combining buffers

// Append n records to bucket b, rec[st[b]..st[b+1]), of which top[b] is the next free
// one. Records past its end are dropped, but still counted in top[b]: see filled().
static inline void put(uint64_t *rec, int64_t *top, const int64_t *st, int b, const uint64_t *q, int n)
{
	int64_t i = __atomic_fetch_add(&top[b], n, __ATOMIC_RELAXED);
	if (i + n <= st[b+1]) memcpy(&rec[i], q, n * 8);
}

// Did every bucket get as many records as were counted for it? If not, there is a bug.
static int filled(const int64_t *top, const int64_t *st, int n_b)
{
	int b;
	for (b = 0; b < n_b && top[b] == st[b+1]; ++b) {}
	return b == n_b;
}

static inline void wc_push(wc_t *w, uint64_t *rec, int64_t *top, const int64_t *st, int b, uint64_t r)
{
	uint64_t *q = &w->buf[b * WC];
	q[w->n[b]++] = r;
	if (w->n[b] == WC) {
		put(rec, top, st, b, q, WC);
		w->n[b] = 0;
	}
}

static int wc_init(wc_t *w, int n_b) // w->n is 0 when out of memory
{
	w->n = (uint8_t*)calloc(n_b, 1);
	w->buf = (uint64_t*)malloc((size_t)n_b * WC * 8);
	if (w->n && w->buf) return 0;
	free(w->n); free(w->buf);
	w->n = 0, w->buf = 0;
	return -1;
}

static void wc_flush(wc_t *w, uint64_t *rec, int64_t *top, const int64_t *st, int n_b)
{
	int b;
	for (b = 0; b < n_b && w->n; ++b)
		if (w->n[b]) put(rec, top, st, b, &w->buf[b * WC], w->n[b]);
	free(w->n); free(w->buf);
}

static inline uint64_t make_rec(const ctx_t *g, int64_t i, uint64_t x) // x: the 32 bases from i
{
	return x << 16 >> (64 - g->key_bit) << (64 - g->key_bit) | (i? base_at(g->t, i - 1) : 0) << g->pos_bit | (uint64_t)i;
}

typedef struct { int64_t n; int b; } size_id_t;

static int cmp_size(const void *a, const void *b)
{
	int64_t x = ((const size_id_t*)a)->n, y = ((const size_id_t*)b)->n;
	return x < y? 1 : x > y? -1 : 0;
}

// Sort the buckets rec[st[b]..st[b+1]), the largest first; call-back work goes in emit()
typedef void (*emit_f)(void *data, int b, const uint64_t *rec, int64_t n);

static int sort_all(const ctx_t *g, uint64_t *rec, const int64_t *st, int n_b, emit_f emit, void *data)
{
	size_id_t *o = (size_id_t*)malloc(n_b * sizeof(*o));
	int i, n = 0, err = 0;
	if (o == 0) return -1;
	for (i = 0; i < n_b; ++i)
		if (st[i+1] > st[i]) o[n].b = i, o[n++].n = st[i+1] - st[i];
	qsort(o, n, sizeof(*o), cmp_size);
	#pragma omp parallel num_threads(g->n_thread) reduction(+:err)
	{
		buf_t buf;
		memset(&buf, 0, sizeof(buf));
		#pragma omp for schedule(dynamic,1)
		for (i = 0; i < n; ++i) {
			int b = o[i].b;
			err += sort_bucket(g, &rec[st[b]], o[i].n, &buf) != 0;
			if (emit) emit(data, b, &rec[st[b]], o[i].n);
		}
		free(buf.p);
	}
	free(o);
	return err? -1 : 0;
}

/*** parts ***/

// Is suffix i before suffix j? Their first *n_eq words are the same; sets *n_eq to how many are.
static int suf_less(const ctx_t *g, int64_t i, int64_t j, int *n_eq)
{
	int64_t d;
	for (d = (int64_t)*n_eq << 5;; d += 32) {
		uint64_t x, y;
		*n_eq = d >> 5;
		if (i + d >= g->len || j + d >= g->len) return i > j; // the shorter one is a prefix of the other
		if (d >> g->v_bit) return dc_less(g, i, j);
		x = word_at(g->t, i + d), y = word_at(g->t, j + d);
		if (x != y) return x < y;
	}
}

static int search_part(const ctx_t *g, int64_t i, int s, int e, int lo, int hi)
{
	int x = 0, y = 0; // words that suffix i shares with cut[s] and with cut[e]
	if (s < lo) { // most suffixes are in another batch, so look at its ends first
		if (suf_less(g, i, g->cut[lo], &x)) return -1;
		s = lo;
	}
	if (e > hi) {
		if (!suf_less(g, i, g->cut[hi], &y)) return -1;
		e = hi;
	}
	while (e - s > 1) {
		int m = (s + e) >> 1, z = x < y? x : y;
		if (suf_less(g, i, g->cut[m], &z)) e = m, y = z;
		else s = m, x = z;
	}
	return s;
}

// The part of suffix i, or -1 if not in lo..hi-1. Its 8-mer, b, has at least one part there.
static inline int part_of(const ctx_t *g, int64_t i, int b, int lo, int hi)
{
	int s = g->first[b], e = g->first[b+1];
	return e - s == 1? s : search_part(g, i, s, e, lo, hi);
}

static int count_parts(const ctx_t *g, int64_t *n) // n[k]: suffixes in part k
{
	const int n_part = g->first[N_BUCKET];
	int err = 0;
	memset(n, 0, n_part * 8);
	#pragma omp parallel num_threads(g->n_thread) reduction(+:err)
	{
		int64_t i, *h = (int64_t*)calloc(n_part, 8);
		int k;
		if (h == 0) ++err;
		#pragma omp for schedule(dynamic, SCAN_CHUNK * 32)
		for (i = 0; i < g->len; ++i)
			if (h) ++h[part_of(g, i, word_at(g->t, i) >> 48, 0, n_part)];
		#pragma omp critical(blockbwt_count)
		for (k = 0; k < n_part; ++k)
			if (h) n[k] += h[k];
		free(h);
	}
	return err? -1 : 0;
}

// Take m random suffixes, sort them, and cut each 8-mer at every N_CAND-th of its own.
static int cut_parts(ctx_t *g, int64_t m)
{
	int64_t k, *st = (int64_t*)calloc(N_BUCKET + 2, 8);
	uint64_t *rec = (uint64_t*)malloc(m * 8);
	int b, n = 0, rc = -1;
	if (st == 0 || rec == 0) goto end;
	for (k = 0; k < m; ++k) ++st[(word_at(g->t, hash64(k ^ g->seed) % g->len) >> 48) + 2];
	for (b = 0; b < N_BUCKET; ++b) st[b+2] += st[b+1];
	for (k = 0; k < m; ++k) { // st[b+1], the start of bucket b, becomes its end
		int64_t p = hash64(k ^ g->seed) % g->len;
		uint64_t x = word_at(g->t, p);
		rec[st[(x >> 48) + 1]++] = make_rec(g, p, x);
	}
	if (sort_all(g, rec, st, N_BUCKET, 0, 0) != 0) goto end;
	free(g->cut);
	if ((g->cut = (int64_t*)malloc((N_BUCKET + m / N_CAND) * 8)) == 0) goto end;
	for (b = 0; b < N_BUCKET; ++b) {
		g->first[b] = n++;
		for (k = st[b] + N_CAND; k < st[b+1]; k += N_CAND) g->cut[n++] = rec[k] & g->pos_mask;
	}
	g->first[N_BUCKET] = n;
	rc = 0;
end:
	free(st); free(rec);
	return rc;
}

/*** order of the sampled suffixes ***/

// Order the samples with equal names, by prefix doubling (Larsson and Sadakane,
// 2007): names that compare h*V bases give those that compare 2*h*V. A name is 1
// plus the number of smaller samples, so a sample alone in its group has its
// final one. Overwrites rec[]: the groups left in bucket b move to its front.
// Two tied samples agree on h*V bases before the end of the text, so the names
// looked up are those of samples within it.
static int break_ties(const ctx_t *g, uint64_t *rec, const int64_t *st, uint32_t *name)
{
	int64_t *m, h, left = 1;
	int b, err = 0;
	if ((m = (int64_t*)malloc(N_BUCKET * 8)) == 0) return -1;
	for (b = 0; b < N_BUCKET; ++b) m[b] = -1; // not compacted yet
	for (h = 0; left > 0 && !err; h = h? h * 2 : 1) {
		if (h > 0) { // sort each group; no name changes meanwhile
			#pragma omp parallel num_threads(g->n_thread) reduction(+:err)
			{
				pair_t *p = 0;
				int64_t m_p = 0, i, j, k;
				#pragma omp for schedule(dynamic,16)
				for (b = 0; b < N_BUCKET; ++b) {
					uint64_t *a = &rec[st[b]];
					if (m_p < m[b]) {
						free(p);
						m_p = m[b];
						if ((p = (pair_t*)malloc(m_p * sizeof(pair_t))) == 0) { m_p = 0, ++err; continue; }
					}
					for (i = 0; i < m[b]; i = j) {
						for (j = i + 1; j < m[b] && a[j] & EQ; ++j) {}
						for (k = i; k < j; ++k) {
							if (k + 16 < m[b]) __builtin_prefetch(&name[slot(g, (a[k+16] & g->pos_mask) + (h << g->v_bit))]);
							p[k-i].r = a[k] & g->pos_mask;
							p[k-i].w = name[slot(g, p[k-i].r + (h << g->v_bit))];
						}
						sort_pair(g, p, j - i);
						for (k = i; k < j; ++k) a[k] = p[k-i].r | (k > i && p[k-i].w == p[k-i-1].w? EQ : 0);
					}
				}
				free(p);
			}
			if (err) break;
		}
		left = 0;
		#pragma omp parallel for num_threads(g->n_thread) schedule(dynamic,16) reduction(+:left)
		for (b = 0; b < N_BUCKET; ++b) { // rename, and drop the groups of one
			uint64_t *a = &rec[st[b]];
			int64_t i, j, k, n = m[b] < 0? st[b+1] - st[b] : m[b], n_left = 0, old = 0, start = 0;
			for (i = 0; i < n; i = j) {
				for (j = i + 1; j < n && a[j] & EQ; ++j) {}
				if (h > 0) {
					int64_t c = name[slot(g, a[i] & g->pos_mask)];
					if (c != old) old = c, start = i; // first of what was one group
					if (i > start)
						for (k = i; k < j; ++k) name[slot(g, a[k] & g->pos_mask)] = (uint32_t)(old + (i - start));
				}
				if (j - i > 1)
					for (k = i; k < j; ++k) a[n_left++] = a[k];
			}
			m[b] = n_left, left += n_left;
		}
	}
	free(m);
	return err? -1 : 0;
}

static int sort_sample(ctx_t *g, int verbose)
{
	int64_t n_q, n_s, q, *st, *top, n = 0, n_tie = 0;
	uint32_t *name = 0;
	uint64_t *rec = 0;
	int rc = -1, err = 0, b, d;
	double t0 = realtime();

	for (g->v_bit = MIN_V_BIT;; ++g->v_bit) { // the first V for which ranks fit in 32 bits
		dc_init(g);
		n_q = (g->len >> g->v_bit) + 2; // the last one or two of each residue are past the end, and get name 0
		n_s = n_q * g->n_dc;
		if (n_s < UINT32_MAX) break;
		if (g->v_bit == MAX_V_BIT) return -2;
	}
	st = (int64_t*)calloc(N_BUCKET + 1, 8);
	top = (int64_t*)malloc(N_BUCKET * 8);
	if (st == 0 || top == 0) goto end;
	#pragma omp parallel for num_threads(g->n_thread) schedule(static) private(d)
	for (q = 0; q < n_q; ++q)
		for (d = 0; d < g->n_dc; ++d) {
			int64_t p = (q << g->v_bit) + g->dc[d];
			if (p < g->len) __atomic_fetch_add(&st[(word_at(g->t, p) >> 48) + 1], 1, __ATOMIC_RELAXED);
		}
	for (b = 0; b < N_BUCKET; ++b) st[b+1] += st[b], top[b] = st[b];
	n = st[N_BUCKET];
	if ((rec = (uint64_t*)malloc((n + 1) * 8)) == 0) goto end;
	#pragma omp parallel num_threads(g->n_thread) reduction(+:err)
	{
		wc_t w;
		int k;
		int64_t z;
		if (wc_init(&w, N_BUCKET) != 0) ++err;
		#pragma omp for schedule(static)
		for (z = 0; z < n_q; ++z)
			for (k = 0; k < g->n_dc && w.n; ++k) {
				int64_t p = (z << g->v_bit) + g->dc[k];
				uint64_t x;
				if (p >= g->len) continue;
				x = word_at(g->t, p);
				wc_push(&w, rec, top, st, x >> 48, make_rec(g, p, x));
			}
		wc_flush(&w, rec, top, st, N_BUCKET);
	}
	if (err) goto end; // first: a thread out of memory pushes nothing
	if (!filled(top, st, N_BUCKET)) { rc = -3; goto end; }
	if (sort_all(g, rec, st, N_BUCKET, 0, 0) != 0) goto end;
	if ((name = (uint32_t*)calloc(n_s, 4)) == 0) goto end;
	// name each sample by the index of the first one with the same first bases
	#pragma omp parallel for num_threads(g->n_thread) schedule(static) reduction(+:n_tie)
	for (b = 0; b < N_BUCKET; ++b) { // equal samples are in the same bucket
		int64_t j, c = st[b];
		for (j = st[b]; j < st[b+1]; ++j) {
			if (j + 32 < n) __builtin_prefetch(&name[slot(g, rec[j+32] & g->pos_mask)], 1);
			if (rec[j] & EQ) ++n_tie;
			else c = j;
			name[slot(g, rec[j] & g->pos_mask)] = (uint32_t)(c + 1);
		}
	}
	if (n_tie > 0 && break_ties(g, rec, st, name) != 0) goto end;
	g->rank = name, name = 0;
	rc = 0;
	if (verbose) fprintf(stderr, "[M::%s] ordered %ld sampled suffixes, %ld distinct over %d bases, in %.2f s\n", __func__, (long)n, (long)(n - n_tie), 1 << g->v_bit, realtime() - t0);
end:
	free(st); free(top); free(rec); free(name);
	return rc;
}

/*** output ***/

typedef struct {
	const ctx_t *g;
	const int64_t *row; // first row of each part of the batch
	uint64_t *raw, *ssa; // raw: BWT bases by row, little endian
	int sa_bit;
	int64_t primary;
} out_t;

static void emit_bwt(void *data, int b, const uint64_t *rec, int64_t n)
{
	out_t *o = (out_t*)data;
	const uint64_t pos_mask = o->g->pos_mask;
	const int pos_bit = o->g->pos_bit;
	int64_t i, row = o->row[b], smask = (1LL << o->sa_bit) - 1;
	uint64_t x = 0;
	for (i = 0; i < n; ++i, ++row) {
		x |= (rec[i] >> pos_bit & 3) << ((row & 31) << 1);
		if ((row & smask) == 0) o->ssa[row >> o->sa_bit] = rec[i] & pos_mask;
		if ((rec[i] & pos_mask) == 0) __atomic_store_n(&o->primary, row, __ATOMIC_RELAXED);
		if ((row & 31) == 31) { // other buckets may share the first and last word
			__atomic_fetch_or(&o->raw[row >> 5], x, __ATOMIC_RELAXED);
			x = 0;
		}
	}
	if (row & 31) __atomic_fetch_or(&o->raw[row >> 5], x, __ATOMIC_RELAXED);
}

int blockbwt_build(const uint64_t *text, int64_t len, int64_t batch, int sa_bit, int n_thread, int verbose, blockbwt_t *out)
{
	ctx_t *g;
	out_t o;
	int64_t *row = 0, *st = 0, *top = 0, m_rec = 0, max_part, m, n;
	uint64_t *rec = 0;
	int rc = -1, err = 0, k, lo, hi, b_lo, b_hi, n_part, n_batch = 0;
	double t0 = realtime(), t_scan = 0, t_sort = 0;

	memset(out, 0, sizeof(*out));
	memset(&o, 0, sizeof(o));
	if (len <= 0 || batch < 1 || sa_bit < 0 || sa_bit > 62) return -2;
	if (n_thread < 1) n_thread = 1;
	if ((g = (ctx_t*)calloc(1, sizeof(*g))) == 0) return -1;
	g->t = text, g->len = len, g->n_thread = n_thread, g->seed = SEED(t0);
	while (len >> g->pos_bit) ++g->pos_bit;
	g->key_bit = (61 - g->pos_bit) & ~1; // bit 63-key_bit and above; EQ reuses a key bit
	if (g->key_bit > MAX_KEY_BIT) g->key_bit = MAX_KEY_BIT;
	if (g->key_bit < 16) { free(g); return -2; }
	g->pos_mask = (1ULL << g->pos_bit) - 1, g->low_mask = (1ULL << (g->pos_bit + 2)) - 1;
	if ((rc = sort_sample(g, verbose)) != 0) goto end;
	rc = -1;

	// Sorting takes 16 bytes per suffix of the part: at most 4*batch over all threads.
	max_part = batch / n_thread / 4;
	if (max_part < MIN_PART) max_part = MIN_PART;
	if (max_part > INT32_MAX) max_part = INT32_MAX;
	for (m = (len / max_part + 1) * 2 * N_CAND;; m *= 2) { // parts of max_part/2 on average; twice that is unlikely
		if (cut_parts(g, m) != 0) goto end;
		n_part = g->first[N_BUCKET];
		free(row);
		if ((row = (int64_t*)malloc((n_part + 1) * 8)) == 0 || count_parts(g, row + 1) != 0) goto end;
		row[0] = 1; // row 0 is the empty suffix
		for (k = 0, n = 0; k < n_part; ++k) {
			if (n < row[k+1]) n = row[k+1];
			row[k+1] += row[k];
		}
		if (n <= max_part) break;
	}

	st = (int64_t*)malloc((n_part + 1) * 8);
	top = (int64_t*)malloc(n_part * 8);
	o.raw = (uint64_t*)calloc((len >> 5) + 3, 8);
	o.ssa = (uint64_t*)malloc(((len >> sa_bit) + 1) * 8);
	if (!st || !top || !o.raw || !o.ssa) goto end;
	o.g = g, o.sa_bit = sa_bit, o.primary = -1;
	o.raw[0] = base_at(text, len - 1), o.ssa[0] = len;

	for (lo = b_lo = 0; lo < n_part; lo = hi) {
		double t1 = realtime(), t2;
		n = ((row[lo] - 1) / batch + 1) * batch; // end at the first part to reach the next multiple of batch
		for (hi = lo + 1; hi < n_part && row[hi] - 1 < n; ++hi) {}
		n = row[hi] - row[lo];
		if (n == 0) continue;
		while (g->first[b_lo+1] <= lo) ++b_lo; // 8-mers b_lo..b_hi-1 have parts in lo..hi-1
		for (b_hi = b_lo + 1; g->first[b_hi] < hi; ++b_hi) {}
		if (m_rec < n) {
			free(rec);
			if ((rec = (uint64_t*)malloc(n * 8)) == 0) goto end;
			m_rec = n;
		}
		for (k = 0; k <= hi - lo; ++k) st[k] = row[lo + k] - row[lo];
		memcpy(top, st, (hi - lo) * 8);
		#pragma omp parallel num_threads(n_thread) reduction(+:err)
		{
			wc_t w;
			int64_t q;
			if (wc_init(&w, hi - lo) != 0) ++err;
			#pragma omp for schedule(dynamic, SCAN_CHUNK)
			for (q = 0; q < (len + 31) >> 5; ++q) {
				uint64_t x = text[q], y = text[q+1];
				int64_t in[32]; // the suffixes whose 8-mer is in the batch; found without a branch, as they are 1 in 8
				int j, n_in = 0, l = len - (q << 5) < 32? (int)(len - (q << 5)) : 32;
				for (j = 0; j < l; ++j, x = x << 2 | y >> 62, y <<= 2) {
					in[n_in] = q << 5 | j;
					n_in += (uint32_t)(x >> 48) - b_lo < (uint32_t)(b_hi - b_lo);
				}
				for (j = 0; j < n_in && w.n; ++j) {
					int p;
					x = word_at(text, in[j]);
					p = part_of(g, in[j], x >> 48, lo, hi);
					if (p >= 0) wc_push(&w, rec, top, st, p - lo, make_rec(g, in[j], x));
				}
			}
			wc_flush(&w, rec, top, st, hi - lo);
		}
		if (err) goto end; // first: a thread out of memory pushes nothing
		if (!filled(top, st, hi - lo)) { rc = -3; goto end; }
		t2 = realtime(), t_scan += t2 - t1;
		o.row = &row[lo];
		if (sort_all(g, rec, st, hi - lo, emit_bwt, &o) != 0) goto end;
		t_sort += realtime() - t2, ++n_batch;
	}
	out->len = len, out->sa_bit = sa_bit, out->primary = o.primary, out->bwt = o.raw, out->ssa = o.ssa;
	for (k = 0; k < 5; ++k) out->acc[k] = row[g->first[k << 14]] - 1; // each base starts one suffix
	o.raw = o.ssa = 0;
	rc = 0;
	if (verbose) fprintf(stderr, "[M::%s] %d parts in %d batches: scattered in %.2f s, sorted in %.2f s; total %.2f s\n", __func__, n_part, n_batch, t_scan, t_sort, realtime() - t0);
end:
	free(row); free(st); free(top); free(rec); free(o.raw); free(o.ssa);
	free(g->cut); free(g->rank); free(g);
	if (rc != 0) memset(out, 0, sizeof(*out));
	return rc;
}
