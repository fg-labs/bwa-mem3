/* The MIT License

   Copyright (c) 2008 Genome Research Ltd (GRL).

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
*/

/* Contact: Heng Li <lh3@sanger.ac.uk> */

#ifndef LH3_UTILS_H
#define LH3_UTILS_H

#include <stdint.h>
#include <stdio.h>
#include <zlib.h>

#ifdef __GNUC__
// Tell GCC to validate printf format string and args
#define ATTRIBUTE(list) __attribute__ (list)
#else
#define ATTRIBUTE(list)
#endif

#define xopen(fn, mode) err_xopen_core(__func__, fn, mode)
#define xzopen(fn, mode) err_xzopen_core(__func__, fn, mode)

/* Unconditional fatal check -- unlike assert(), it is NOT compiled out under
 * NDEBUG, so it is the right guard for a condition that must be enforced even
 * in an EXTRA_CXXFLAGS=-DNDEBUG build (allocation, corrupt index, sidecar).
 *
 * Wrapped in do/while(0): the bare `if` this expanded to before would bind a
 * trailing `else` to the macro's own `if` rather than to the caller's, so
 * `if (x) xassert(...); else foo();` silently attached `foo()` to the wrong
 * branch. Harmless at the single call site that existed then, not something to
 * leave armed now that the macro is used throughout. */
#define xassert(cond, msg) do { if ((cond) == 0) _err_fatal_simple_core(__func__, msg); } while (0)

#if defined(__GNUC__) && __GNUC__ < 11 && !defined(__clang__)
#if defined(__i386__)
static inline unsigned long long __rdtsc(void)
{
    unsigned long long int x;
    __asm__ volatile (".byte 0x0f, 0x31" : "=A" (x));
    return x;
}
#elif defined(__x86_64__)
static inline unsigned long long __rdtsc(void)
{
    unsigned hi, lo;
    __asm__ __volatile__ ("rdtsc" : "=a"(lo), "=d"(hi));
    return ( (unsigned long long)lo)|( ((unsigned long long)hi)<<32 );
}
#endif
#endif

typedef struct {
	uint64_t x, y;
} pair64_t;

typedef struct { size_t n, m; uint64_t *a; } uint64_v;
typedef struct { size_t n, m; pair64_t *a; } pair64_v;

#ifdef __cplusplus
extern "C" {
#endif

	void err_fatal(const char *header, const char *fmt, ...) ATTRIBUTE((noreturn));
	/* err_fatal for code that can fail while other threads still run (mem's
	 * pipeline steps and the workers they start, the index-load workers):
	 * flushes the C streams, prints "[header] message\n" (or, with a NULL
	 * header, the message as given, with a newline added if it lacks one) and
	 * calls _exit(EXIT_FAILURE), so no atexit handler or static destructor
	 * runs under the other threads. One message per process, the last line on
	 * stderr but for what an err_fatal_quick_cleanup function prints: a second caller waits for the first to exit, and stderr stays
	 * locked until then. The SAM text stream registered with
	 * err_fatal_quick_output stays locked too, so a record written whole by
	 * another thread is not cut short. Don't call it holding a stdio lock,
	 * that stream's included. src/fatal_exit.c.
	 *
	 * The errors that mem's pipeline threads and their workers report go
	 * through it: the readers' (through err_fatal_reader, err_gzread's among
	 * them), the output's, and the workers' (mates with different names, and the
	 * capacity and allocation checks that report rather than assert, the
	 * seeding workers' FMI_search.h assert_not_null among them). The index
	 * load's pread workers use err_fatal_quick_stderr; its table allocations,
	 * on the loading thread with no load worker running, keep exit()
	 * (FMI_search.h assert_not_null_load). What still exits otherwise, on purpose: abort() (xassert,
	 * assert, the klib and reader allocation aborts, an uncaught C++
	 * exception), which runs no exit-time clean-up either and exits 134 to
	 * mark a bug or an allocation the code does not recover from; and the
	 * other errors on the main thread before the pipeline starts (options,
	 * opening the index files, the SAM header), whose exit() can run beside
	 * only the first-slice read-ahead, which touches nothing exit() tears
	 * down. A mutex the workers lock is still never destroyed (built on first
	 * use and never freed: `static std::mutex *m = new std::mutex;` in an
	 * accessor), so an exit() elsewhere cannot abort the run
	 * (test/regression/exit_safe_mutex_lint.sh). */
	void err_fatal_quick(const char *header, const char *fmt, ...)
		ATTRIBUTE((noreturn)) ATTRIBUTE((format(printf, 2, 3)));
	/* err_fatal_quick without the flush of the other C streams and without
	 * the SAM text stream's lock: only stderr is written and flushed. For the
	 * index load's pread failures, which library callers of the seeding facade
	 * reach too and which have no output of their own to keep, so a host's
	 * buffered stream to a pipe nobody drains cannot delay the message or the
	 * exit. The same one message, one exit as err_fatal_quick, shared with it. */
	void err_fatal_quick_stderr(const char *header, const char *fmt, ...)
		ATTRIBUTE((noreturn)) ATTRIBUTE((format(printf, 2, 3)));
	/* The FASTQ readers' and the read arena's fatal exit, by the calling
	 * thread: err_fatal_quick on a thread that turned it on with
	 * err_fatal_reader_quick(1), as mem's pipeline threads and the first-slice
	 * read-ahead do, since other threads run beside them; err_fatal's exit()
	 * on any other (a library caller's bseq_read_one_fasta_file, the index
	 * builders, main_mem before the pipeline starts), so its atexit handlers
	 * run. The message is the same. src/fatal_exit.c. */
	void err_fatal_reader(const char *header, const char *fmt, ...)
		ATTRIBUTE((noreturn)) ATTRIBUTE((format(printf, 2, 3)));
	void err_fatal_reader_quick(int on);
	/* Text the calling thread's err_fatal_reader messages start with, after
	 * the header, so that a run of several inputs names the one at fault:
	 * "<manifest>:<line>: " for a --fastq-list row. NULL or "", the default,
	 * adds nothing. The string is kept, not copied. */
	void err_fatal_reader_source(const char *source);
	/* The SAM text stream (stdout or the -o file) err_fatal_quick locks
	 * before its flush; NULL (the default) for none. Set while the pipeline
	 * runs, cleared before the stream is closed. */
	void err_fatal_quick_output(FILE *fp);
	/* Add a function err_fatal_quick and err_fatal_quick_stderr call once,
	 * after their message and before _exit, for clean-up that reaches beyond
	 * this process: kopen registers the end of its `<cmd` producers, which
	 * exit() runs through atexit, and the MPI driver the end of its job
	 * (src/mpi_mem.cpp). Up to four, the last added called first. It runs beside the other threads, so it may use only
	 * what no thread tears down, and what it prints on stderr follows the
	 * message. */
	void err_fatal_quick_cleanup(void (*fn)(void));
	void _err_fatal_simple(const char *func, const char *msg) ATTRIBUTE((noreturn));
	void _err_fatal_simple_core(const char *func, const char *msg) ATTRIBUTE((noreturn));
	FILE *err_xopen_core(const char *func, const char *fn, const char *mode);
	gzFile err_xzopen_core(const char *func, const char *fn, const char *mode);
	size_t err_fwrite(const void *ptr, size_t size, size_t nmemb, FILE *stream);
	size_t err_fread_noeof(void *ptr, size_t size, size_t nmemb, FILE *stream);

	/* Reports a read or decode error through err_fatal_reader: the legacy
	 * reader's kseq calls it on mem's pipeline threads, and the index builders,
	 * which share that kseq, need exit() for the scratch clean-up their atexit
	 * handlers do. */
	int err_gzread(gzFile file, void *ptr, unsigned int len);
	int err_fprintf(FILE *stream, const char *format, ...)
        ATTRIBUTE((format(printf, 2, 3)));
	char* err_fgets(char *str, int size, FILE *stream);
	int err_fflush(FILE *stream);
	int err_fclose(FILE *stream);
	int err_gzclose(gzFile file);
	/* The start of a kseq_t (over a gzFile) that has parsed nothing yet: fill
	 * its buffer as the first kseq_read would (which then parses these same
	 * bytes), point *buf at it and return the byte count. *at_end is 1 if the
	 * input ends there. */
	int64_t kseq_peek(void *ks, const unsigned char **buf, int *at_end);

	double cputime();
	double realtime();

	void ks_introsort_64 (size_t n, uint64_t *a);
	void ks_introsort_128(size_t n, pair64_t *a);
	/* pdqsort on the same (x, y) order as ks_introsort_128. Only for arrays
	 * whose (x, y) keys are pairwise distinct: the sorted order is then unique
	 * and the two produce the same array (see mem_pair, which guards the
	 * distinctness with pair64_strictly_sorted after each sort). */
	void pdqsort_128(size_t n, pair64_t *a);
	/* The (x, y) order both sorts use, and the same order without
	 * short-circuits for pdqsort_128's branchless partition (keep the two in
	 * step; test/unit/test_pair64_sort.cpp checks they agree). */
#define pair64_lt(a, b) ((a).x < (b).x || ((a).x == (b).x && (a).y < (b).y))
#define pair64_lt_bf(a, b) (((a).x < (b).x) | (((a).x == (b).x) & ((a).y < (b).y)))
	/* 1 if every adjacent pair of a sorted array is strictly ordered, i.e. the
	 * keys were pairwise distinct and the sorted order is unique. */
	static inline int pair64_strictly_sorted(size_t n, const pair64_t *a)
	{
		for (size_t i = 1; i < n; ++i) if (!pair64_lt(a[i - 1], a[i])) return 0;
		return 1;
	}

#ifdef __cplusplus
}
#endif

static inline uint64_t hash_64(uint64_t key)
{
	key += ~(key << 32);
	key ^= (key >> 22);
	key += ~(key << 13);
	key ^= (key >> 8);
	key += (key << 3);
	key ^= (key >> 15);
	key += ~(key << 27);
	key ^= (key >> 31);
	return key;
}

#endif
