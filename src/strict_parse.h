/* Strict whole-string number parsers for options, environment overrides and
 * the insert-size file. A header so that every translation unit that parses a
 * number uses the same checks without linking against another's objects. */
#ifndef BWA_MEM3_STRICT_PARSE_H
#define BWA_MEM3_STRICT_PARSE_H

#include <errno.h>
#include <stdint.h>
#include <stdlib.h>

/* Strict parsers shared by mem's batch-shaping options (--chunk-cap,
 * --cohort-slices, --cohort-ramp-ratio, --cohort-ramp-first), each one's
 * BWA_MEM3_* env override, `pestat`'s options and the insert-size file reader.
 *
 * Every one of those options had to reject what atoll()/atof() silently accept:
 * a typo parses as 0, and 0 means "off" or "use the default" for all of them,
 * so an unvalidated parse quietly disables the very thing the option was set to
 * configure -- and atoll("16M") is 16, a SIXTEEN-BYTE first slice rather than
 * 16 Mbases. That made every site carry the same errno/end-pointer/range
 * checks, which is how one site once shipped a bare atoll() while its siblings
 * were already hardened, and how the env spelling of --cohort-slices came to
 * hardcode its upper bound instead of naming COHORT_SLICES_MAX. One
 * implementation each removes both failure modes.
 *
 * Both return 0 on success and -1 on rejection, leaving *out untouched, so the
 * caller keeps its own choice of fatal (the CLI options) versus warn and carry
 * on (the environment variables, where the documented default still applies). */

/* Reject unless `s` is a complete decimal integer within [min, max]. */
static inline int parse_bounded_i64(const char *s, int64_t min, int64_t max, int64_t *out)
{
    char *end = NULL;
    errno = 0;
    const long long v = strtoll(s, &end, 10);
    if (end == s || end == NULL || *end != '\0' || errno == ERANGE ||
        (int64_t)v < min || (int64_t)v > max)
        return -1;
    *out = (int64_t)v;
    return 0;
}

/* Reject unless `s` is a complete floating-point number. Range is deliberately
 * NOT checked: the ramp-ratio sites share a documented `<= 1` fallback that
 * reports and substitutes the default rather than failing, so only parseability
 * belongs here. */
static inline int parse_full_double(const char *s, double *out)
{
    char *end = NULL;
    errno = 0;
    const double v = strtod(s, &end);
    if (end == s || end == NULL || *end != '\0' || errno == ERANGE)
        return -1;
    *out = v;
    return 0;
}

#endif
