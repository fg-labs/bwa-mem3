/* test/mimalloc_free_before_init_test.c -- free(NULL) must be safe before the
 * statically linked mimalloc has made its first allocation (issue #781).
 *
 * On Linux bwa-mem3 links mimalloc as a static malloc override, and mimalloc
 * creates its page map lazily, on the first allocation or in its own
 * constructor. Shared-library constructors run before the executable's, so code
 * in a dependency can reach the override first. glibc 2.44's newlocale() does
 * exactly that: libstdc++'s iostream initialiser calls it, and it calls
 * free(NULL) before anything has been allocated. mimalloc v3 before v3.4.4
 * looked NULL up in the not-yet-created page map and the process died with
 * SIGSEGV before main(). v3.4.4 starts from a static empty page map instead.
 *
 * This test reproduces that ordering without depending on the glibc version:
 * an entry in the executable's .preinit_array runs before every constructor
 * (the shared libraries' and mimalloc's) and calls free(NULL) there. With the
 * bug the process dies before main(); with the fix it reaches main(), which
 * checks that malloc is mimalloc's and still works.
 *
 * The test is only meaningful if mimalloc was still uninitialised when the
 * preinit entry ran. Nothing in this binary allocates before then, but the
 * dynamic loader or an LD_PRELOAD could, so the entry also records mimalloc's
 * internal "process initialised" flag (_mi_process_is_initialized, set by
 * mi_process_init(), which also creates the page map; present in v3.3.0 and
 * v3.4.x) and main() fails if it was already set rather than passing
 * vacuously. A mimalloc bump that renames the flag fails the link here.
 *
 * Needs Linux (ELF .preinit_array) and the static mimalloc override; the
 * Makefile passes -DUSE_MIMALLOC=1 and $(MIMALLOC_LDFLAGS) when USE_MIMALLOC=1.
 * Any other build compiles a stub that reports a skip.
 */
#include <stdio.h>

#if defined(__linux__) && defined(USE_MIMALLOC)
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#include <mimalloc.h> /* mi_is_in_heap_region */

/* volatile so the compiler cannot drop the call as a known no-op. */
static void *volatile null_ptr = NULL;
static volatile int preinit_ran = 0;
static volatile int mi_initialised_at_preinit = 0;

/* mimalloc-internal (hidden visibility, so only resolvable in this static
 * link): true once mi_process_init() has run. */
extern __attribute__((visibility("hidden"))) bool _mi_process_is_initialized;

static void free_null_before_any_allocation(void)
{
    mi_initialised_at_preinit = _mi_process_is_initialized;
    free(null_ptr);
    preinit_ran = 1;
}

__attribute__((used, section(".preinit_array")))
static void (*const preinit_free_null)(void) = free_null_before_any_allocation;

int main(void)
{
    if (!preinit_ran) {
        fprintf(stderr, "FAIL: the .preinit_array entry did not run\n");
        return 1;
    }
    if (mi_initialised_at_preinit) {
        fprintf(stderr, "FAIL: precondition not met: mimalloc was already initialised when the .preinit_array entry ran, so its free(NULL) did not exercise the uninitialised path\n");
        return 1;
    }
    char *p = malloc(64);
    if (p == NULL) {
        fprintf(stderr, "FAIL: malloc returned NULL after the early free(NULL)\n");
        return 1;
    }
    /* Without the override the early free(NULL) went to the C library and
     * proved nothing about mimalloc; same probe as src/mimalloc_env.h. */
    if (!mi_is_in_heap_region(p)) {
        fprintf(stderr, "FAIL: malloc is not routed to mimalloc, so the early free(NULL) did not exercise the override\n");
        free(p);
        return 1;
    }
    memset(p, 0x5a, 64);
    free(p);
    free(null_ptr);
    printf("PASS: free(NULL) before the first allocation is safe\n");
    return 0;
}

#else /* !(__linux__ && USE_MIMALLOC) */

int main(void)
{
    printf("SKIP: needs an ELF .preinit_array and the static mimalloc override (Linux, USE_MIMALLOC=1)\n");
    return 0;
}

#endif /* __linux__ && USE_MIMALLOC */
