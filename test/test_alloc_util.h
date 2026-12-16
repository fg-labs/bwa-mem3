/* Checked allocation for the standalone C tests: abort on OOM, and never ask
 * for zero bytes (so a zero-length buffer is still a unique, freeable pointer).
 * Header-only and static inline, so a test that uses only one of them builds
 * without an unused-function warning. */
#ifndef TEST_ALLOC_UTIL_H
#define TEST_ALLOC_UTIL_H

#include <stdlib.h>

static inline void *xmalloc(size_t n) { void *p = malloc(n ? n : 1); if (!p) abort(); return p; }
static inline void *xrealloc(void *p, size_t n) { void *q = realloc(p, n ? n : 1); if (!q) abort(); return q; }

#endif /* TEST_ALLOC_UTIL_H */
