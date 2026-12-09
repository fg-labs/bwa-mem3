/* Exercise the real header code with allocation failures local to this TU.
 * Removing the hash-init guard must crash/fail; skipping a failed insertion
 * must report a lost check, not a conclusion based on an incomplete ALT set.
 * The header builder must instead return -1. No process allocator interposition
 * or production allocation seam is needed. */
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unistd.h>
// Every system header bwa.cpp and its project headers include, so none is first
// parsed under the allocator macros below. libstdc++'s <stdlib.h> is a separate
// wrapper from <cstdlib> whose `using std::malloc;` the macros would rewrite.
#include <assert.h>
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <zlib.h>
#include <fstream>
#include <memory>
#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif

namespace {
enum Failure { none, hash_init, first_insert, later_insert, first_name, later_name };
static Failure failure = none;
static bool armed = false;
static int hash_pass = 0, target_pass = 1, flag_allocations = 0, injected = 0;
static void *live[128];
static const void *borrowed[6];
static int borrowed_frees = 0;

static int slot_of(const void *p)
{
    for (int i = 0; i < 128; ++i) if (live[i] == p) return i;
    return -1;
}

static void remember(void *p)
{
    if (p == NULL || !armed) return;
    const int slot = slot_of(NULL);
    if (slot < 0) abort();
    live[slot] = p;
}

static bool reject(bool condition)
{
    if (!armed || injected || !condition) return false;
    ++injected;
    errno = ENOMEM;
    return true;
}

static void *sidecar_calloc(size_t n, size_t size)
{
    if (armed) { ++hash_pass; flag_allocations = 0; }
    if (reject(failure == hash_init && hash_pass == target_pass)) return NULL;
    void *p = calloc(n, size);
    remember(p);
    return p;
}

static void *sidecar_malloc(size_t size)
{
    // The second flags allocation grows a set that already owns three ALT entries.
    if (armed) ++flag_allocations;
    if (reject(hash_pass == target_pass &&
               ((failure == first_insert && flag_allocations == 1) ||
                (failure == later_insert && flag_allocations == 2)))) return NULL;
    void *p = malloc(size);
    remember(p);
    return p;
}

static void *sidecar_realloc(void *old, size_t size)
{
    // These SN lengths cannot be confused with the hash's key/value arrays.
    if (reject((failure == first_name && size == 2) ||
               (failure == later_name && size == 3))) return NULL;
    const int slot = old ? slot_of(old) : -1;
    void *p = realloc(old, size);
    if (p != NULL) {
        if (slot >= 0) live[slot] = p;
        else remember(p);
    }
    return p;
}

static void sidecar_free(void *p)
{
    if (p == NULL) return;
    for (const void *name : borrowed) {
        if (p == name) { ++borrowed_frees; return; }
    }
    const int slot = slot_of(p);
    if (slot >= 0) live[slot] = NULL;
    free(p);
}
}

// Preload standard headers above so only production allocation calls change.
#define calloc sidecar_calloc
#define malloc sidecar_malloc
#define realloc sidecar_realloc
#define free sidecar_free
#include "../src/bwa.cpp"
#undef calloc
#undef malloc
#undef realloc
#undef free

namespace {
static int failures = 0;
static const char *case_name;

static void check(bool ok, const char *message)
{
    if (!ok) {
        fprintf(stderr, "FAIL: %s: %s\n", case_name, message);
        ++failures;
    }
}

struct Fixture {
    char names[6][64] = {"p", "a", "bb", "ccc", "dddd", "long_alt_name"};
    bntann1_t anns[6] = {};
    bntseq_t bns = {};
    std::string header;
    Fixture()
    {
        for (int i = 0; i < 6; ++i) {
            anns[i].name = names[i];
            anns[i].len = 1;
            anns[i].is_alt = i != 0;
            borrowed[i] = names[i];
            header += "@SQ\tSN:" + std::string(names[i]) + "\tLN:1\n";
        }
        bns.n_seqs = 6;
        bns.anns = anns;
    }
    void unchanged() const
    {
        static const char *expected[] = {"p", "a", "bb", "ccc", "dddd", "long_alt_name"};
        for (int i = 0; i < 6; ++i) {
            check(anns[i].name == names[i] && strcmp(names[i], expected[i]) == 0,
                  "borrowed contig name changed");
            check(anns[i].is_alt == (i != 0), "ALT status changed");
        }
    }
};

// Capture libc's stderr without routing its own allocations through the hooks.
struct Capture {
    FILE *file;
    int saved;
    Capture() : file(tmpfile()), saved(dup(STDERR_FILENO))
    {
        if (file == NULL || saved < 0) abort();
        fflush(stderr);
        if (dup2(fileno(file), STDERR_FILENO) < 0) abort();
    }
    std::string finish()
    {
        fflush(stderr);
        if (dup2(saved, STDERR_FILENO) < 0) abort();
        close(saved);
        rewind(file);
        std::string result;
        for (int c; (c = fgetc(file)) != EOF;) result += (char)c;
        fclose(file);
        return result;
    }
};

static size_t occurrences(const std::string &text, const char *needle)
{
    size_t count = 0, pos = 0;
    while ((pos = text.find(needle, pos)) != std::string::npos) {
        ++count;
        pos += strlen(needle);
    }
    return count;
}

static void begin(Failure fail, int pass)
{
    failure = fail;
    target_pass = pass;
    hash_pass = flag_allocations = injected = borrowed_frees = 0;
    armed = true;
}

static void finished(const Fixture &fixture, int expected_injections)
{
    check(injected == expected_injections, "allocation failure was not exercised exactly once");
    check(borrowed_frees == 0, "attempted to free a borrowed name");
    fixture.unchanged();
    for (void *p : live) check(p == NULL, "allocation leaked");
    // Keep a failed cleanup assertion from contaminating subsequent cases.
    for (void *&p : live) { free(p); p = NULL; }
}

static void warning_case(Failure fail, const char *label, int verbose = 2)
{
    case_name = label;
    Fixture fixture;
    Capture capture;
    bwa_verbose = verbose;
    begin(fail, 1);
    bwa_warn_sidecar_missing_AH(&fixture.bns, fixture.header.c_str(), "ref");
    armed = false;
    const std::string err = capture.finish();
    finished(fixture, fail != none && verbose >= 2 ? 1 : 0);
    if (verbose < 2) {
        check(hash_pass == 0, "quiet warning check should return before allocating");
        check(err.empty(), "quiet warning check wrote a diagnostic");
    } else if (fail != none) {
        check(occurrences(err, "[W::bwa_warn_sidecar_missing_AH]") == 1,
              "expected exactly one warning");
        check(err.find("out of memory checking the sidecar for ALT/AH; check skipped.") != std::string::npos,
              "missing OOM/check-skipped diagnostic");
        check(err.find("sidecar supplies @SQ without an AH tag") == std::string::npos,
              "reported a conclusion from an incomplete check");
    } else {
        check(occurrences(err, "sidecar supplies @SQ without an AH tag for 5 of the index's ALT contigs (e.g. a);") == 1,
              "successful check did not report the five ALT contigs and the first offending name");
        check(err.find("out of memory") == std::string::npos, "spurious OOM warning");
    }
}

static void primary_case(Failure fail, int pass, bool user, bool sidecar, const char *label)
{
    case_name = label;
    Fixture fixture;
    Capture capture;
    bwa_verbose = 2;
    bwa_hdr_primary_only = 1;
    kstring_t out = {0, 0, NULL};
    begin(fail, pass);
    const int rc = bwa_build_sam_hdr(&out, &fixture.bns,
                                    sidecar ? fixture.header.c_str() : NULL,
                                    user ? fixture.header.c_str() : NULL, NULL, &COMPAT_TARGET_OFF);
    const std::string header = out.s ? out.s : "";
    sidecar_free(out.s);
    armed = false;
    const std::string err = capture.finish();
    finished(fixture, fail != none ? 1 : 0);
    bwa_hdr_primary_only = 0;
    check(err.empty(), "header-builder failure should propagate, not emit the warning-only diagnostic");
    if (fail != none) {
        check(rc == -1, "primary-only allocation failure must return -1");
        check(header.empty(), "failed primary-only filter emitted a partial header");
    } else {
        check(rc == 0, "successful primary-only filter failed");
        check(header.find("@SQ\tSN:p\tLN:1\n") != std::string::npos, "primary contig lost");
        check(occurrences(header, "@SQ\t") == 1, "ALT contig survived primary-only filtering");
    }
}
}

int main()
{
    const struct { Failure fail; const char *label; } cases[] = {
        {hash_init, "hash init"}, {first_insert, "first insertion"},
        {later_insert, "insertion after set growth"},
        {first_name, "initial name buffer"}, {later_name, "name buffer growth"}
    };
    warning_case(none, "successful warning");
    warning_case(hash_init, "quiet warning", 1);
    for (const auto &c : cases) warning_case(c.fail, c.label);
    primary_case(none, 1, true, true, "successful primary-only header");
    for (int i = 0; i < 3; ++i) {
        primary_case(cases[i].fail, 1, true, false, cases[i].label);
        primary_case(cases[i].fail, 1, false, true, cases[i].label);
        primary_case(cases[i].fail, 2, true, true, cases[i].label);
    }
    if (failures) return 1;
    puts("PASS: sidecar warning OOM degrades once, primary-only OOM fails, allocations and borrowed names preserved");
    return 0;
}
