#ifndef BWA_LOG_INT_H
#define BWA_LOG_INT_H
/* log((double)n) for an int64_t n, read from a table for 0 <= n < BWA_LOG_INT_N.
 *
 * Several per-read MAPQ terms take the natural log of a small integer count or length
 * (n_sub + 1, sub_n + 1, seedcov, the read length). The table is filled once with the very
 * same libm call, log((double)n), so every value is bit-identical to the call it replaces;
 * values outside the table (and negative n) fall through to the call itself.
 * Count-plus-one callers widen before adding, so INT32_MAX remains defined.
 *
 * The table is one namespace-scope object (bwamem.cpp), filled by its constructor before main,
 * so a lookup is a plain load: a function-local static would cost a thread-safe init-guard check
 * per call, and a copy per including unit. log is not constexpr, so it cannot be a compile-time
 * table. Nothing computes a MAPQ during static initialisation. */
#include <math.h>
#include <stdint.h>

enum { BWA_LOG_INT_N = 1024 };

struct bwa_log_int_tab_t {
    double v[BWA_LOG_INT_N];
    bwa_log_int_tab_t() { for (int i = 0; i < BWA_LOG_INT_N; ++i) v[i] = log((double) i); }
};
extern const bwa_log_int_tab_t bwa_log_int_table;

static inline double bwa_log_int(int64_t n)
{
    return (n >= 0 && n < BWA_LOG_INT_N) ? bwa_log_int_table.v[n] : log((double) n);
}

#endif
