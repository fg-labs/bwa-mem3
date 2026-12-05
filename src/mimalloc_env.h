#ifndef BWA_MIMALLOC_ENV_H
#define BWA_MIMALLOC_ENV_H
/* The environment entry ("NAME=value") that mimalloc reads for option NAME, or NULL when there
 * is none. On POSIX mimalloc scans `environ` itself rather than calling getenv(): it matches the
 * name case-insensitively and takes the first matching entry, so `mimalloc_purge_delay=1s` is
 * read (and rejected) just like the upper-case spelling. getenv() would miss it, so mirror the
 * scan. Used by main.cpp (the purge-delay default and its warning, and the batch purge's arm hook,
 * which an explicit purge delay turns off). */
#include <string.h>  /* strlen */
#include <strings.h> /* strncasecmp */
#if defined(__APPLE__)
#include <crt_externs.h> /* _NSGetEnviron */
#else
extern "C" char **environ;
#endif

static inline const char *mimalloc_env_entry(const char *name)
{
#if defined(__APPLE__)
    char **env = *_NSGetEnviron();
#else
    char **env = environ;
#endif
    const size_t len = strlen(name);
    for (; env != NULL && *env != NULL; env++) {
        if (strncasecmp(*env, name, len) == 0 && (*env)[len] == '=') return *env;
    }
    return NULL;
}

/* fastmap.cpp's per-batch purge reaches mimalloc only through these hooks (defined in fastmap.cpp,
 * NULL by default), which main.cpp sets when mimalloc overrides malloc. libbwa.a therefore never
 * references the mimalloc API, and the test binaries that link it without mimalloc still link.
 * arm: NULL once frees mark their pages for purging, else why it did not; collect: return them. */
extern const char *(*bwa3_mi_batch_purge_arm)(void);
extern void (*bwa3_mi_batch_purge_collect)(void);

#ifdef USE_MIMALLOC
#include <stdlib.h>   /* malloc / free */
#include <mimalloc.h> /* mi_is_in_heap_region */
/* Whether mimalloc is actually intercepting the standard allocator, not merely linked.
 * mi_version() resolves as long as libmimalloc is on the link line, so linkage alone is a
 * false-positive signal: a build that links a libmimalloc which exports only the mi_* API (e.g.
 * some distro/conda libmimalloc.so built without the malloc override) still sends every real
 * malloc/free to the system allocator. Probe by allocating through the standard malloc and asking
 * mimalloc whether the pointer lives in one of its heap regions -- true only when malloc was
 * routed to mimalloc. Used by main.cpp (the purge-delay default and the batch purge hooks). */
static inline int mimalloc_overrides_malloc(void)
{
    void *probe = malloc(64);
    int active = (probe != NULL) && mi_is_in_heap_region(probe);
    free(probe);
    return active;
}
#endif

#endif
