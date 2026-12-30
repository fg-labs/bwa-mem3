/* The insert-size file `bwa-mem3 pestat` writes and `mem --insert-size-file`
 * reads: its `mode` values, the writer and the reader. See pestat.h for the
 * format. Apart from the command (pestat.cpp), so mem depends on the file
 * format and not on the command. */

#include "pestat.h"

#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

#include <cmath>

#include "meth_xm.h"   /* meth_chem_t */
#include "strict_parse.h"
#include "utils.h"     /* xassert */

static const char *const PESTAT_ORIENTATION_NAMES[4] = { "FF", "FR", "RF", "RR" };
/* Every `mode` value: "standard", then for each chemistry (meth_chem_t order)
 * each scoring mode (enum mem_meth_scoring order). */
static const char *const PESTAT_MODES[] = {
    "standard",
    "meth=emseq,scoring=collapsed", "meth=emseq,scoring=genomic", "meth=emseq,scoring=neutral",
    "meth=taps,scoring=collapsed",  "meth=taps,scoring=genomic",  "meth=taps,scoring=neutral",
};
static_assert(METH_CHEM_EMSEQ == 0 && METH_CHEM_TAPS == 1, "PESTAT_MODES is indexed by meth_chem_t");
static_assert(MEM_METH_SCORING_COLLAPSED == 0 && MEM_METH_SCORING_GENOMIC == 1 &&
              MEM_METH_SCORING_NEUTRAL == 2, "PESTAT_MODES is indexed by mem_meth_scoring");

const char *pestat_mode_name(const mem_opt_t *opt)
{
    if (!opt->meth_mode) return PESTAT_MODES[0];
    xassert(opt->meth_chem >= 0 && opt->meth_chem <= 1 && opt->meth_scoring >= 0 &&
            opt->meth_scoring <= 2, "pestat_mode_name: --meth chemistry or scoring out of range");
    return PESTAT_MODES[1 + 3 * opt->meth_chem + opt->meth_scoring];
}

int pestat_mode_is_meth(const char *mode) { return strncmp(mode, "meth=", 5) == 0; }

const char *pestat_orientation_name(int d)
{
    xassert(d >= 0 && d < 4, "pestat_orientation_name: orientation out of range");
    return PESTAT_ORIENTATION_NAMES[d];
}

int pestat_write_file(FILE *fp, const mem_pestat_t pes[4], const char *mode,
                      const char *provenance)
{
    xassert(mode != NULL, "pestat_write_file: the mode line is required");
    if (fprintf(fp, "%s%d\n", PESTAT_FILE_MAGIC, PESTAT_FILE_VERSION) < 0) return -1;
    if (provenance != NULL && fprintf(fp, "# %s\n", provenance) < 0) return -1;
    if (fprintf(fp, "mode\t%s\n", mode) < 0) return -1;
    if (fprintf(fp, "%s\n", PESTAT_FILE_HEADER) < 0) return -1;
    for (int d = 0; d < 4; ++d) {
        /* 17 significant digits: mem reads back exactly the doubles the estimator
         * computed (as does -I given the same text), and a small nonzero std does
         * not round to 0. */
        if (fprintf(fp, "%s\t%d\t%d\t%.17g\t%.17g\t%d\n", PESTAT_ORIENTATION_NAMES[d], pes[d].low,
                    pes[d].high, pes[d].avg, pes[d].std, pes[d].failed ? 1 : 0) < 0)
            return -1;
    }
    return 0;
}

/* A complete decimal integer in int range. */
static int pestat_parse_int(const char *s, int *out)
{
    int64_t v = 0;
    if (parse_bounded_i64(s, INT_MIN, INT_MAX, &v) != 0) return -1;
    *out = (int)v;
    return 0;
}

/* The format line's version: a decimal integer with no sign, space or leading
 * zero, so the line is exactly PESTAT_FILE_MAGIC followed by the version. */
static int pestat_parse_version(const char *s, int *out)
{
    if (s[0] < '1' || s[0] > '9') return -1;
    for (const char *p = s; *p != '\0'; ++p)
        if (*p < '0' || *p > '9') return -1;
    return pestat_parse_int(s, out);
}

/* A complete, finite floating-point number. */
static int pestat_parse_double(const char *s, double *out)
{
    double v = 0.;
    if (parse_full_double(s, &v, false) != 0 || !std::isfinite(v)) return -1;
    *out = v;
    return 0;
}

/* Split `line` in place on tabs into at most `max` fields; returns the count, or
 * max + 1 if there are more. */
static int pestat_split_tabs(char *line, char **fields, int max)
{
    int n = 0;
    char *p = line;
    for (;;) {
        if (n == max) return max + 1;
        fields[n++] = p;
        char *tab = strchr(p, '\t');
        if (tab == NULL) return n;
        *tab = '\0';
        p = tab + 1;
    }
}

int pestat_read_file(const char *path, mem_pestat_t pes_out[4], const char **mode_out, char *err,
                     size_t err_len)
{
#define PESTAT_FAIL(...) do { snprintf(err, err_len, __VA_ARGS__); goto fail; } while (0)
    mem_pestat_t pes[4];
    int seen[4] = { 0, 0, 0, 0 };
    int have_header = 0, lineno = 0;
    const char *mode = "";
    char *line = NULL;
    size_t cap = 0;
    ssize_t len;
    FILE *fp = fopen(path, "r");
    memset(pes, 0, sizeof(pes));
    if (fp == NULL) {
        snprintf(err, err_len, "cannot open insert-size file '%s': %s", path, strerror(errno));
        return -1;
    }
    while ((len = getline(&line, &cap, fp)) >= 0) {
        ++lineno;
        while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) line[--len] = '\0';
        if ((size_t)len != strlen(line))
            PESTAT_FAIL("%s:%d: the line contains a NUL byte; not an insert-size file", path, lineno);
        if (lineno == 1) {
            const size_t ml = strlen(PESTAT_FILE_MAGIC);
            int version = 0;
            if (strncmp(line, PESTAT_FILE_MAGIC, ml) != 0 || pestat_parse_version(line + ml, &version) != 0)
                PESTAT_FAIL("%s:1: expected the format line '%s%d' (write the file with "
                            "`bwa-mem3 pestat`)", path, PESTAT_FILE_MAGIC, PESTAT_FILE_VERSION);
            if (version != PESTAT_FILE_VERSION)
                PESTAT_FAIL("%s:1: insert-size file format version %d is not supported "
                            "(this build reads version %d)", path, version, PESTAT_FILE_VERSION);
            continue;
        }
        if (line[0] == '#' || line[0] == '\0') continue;   /* provenance comments, blank lines */
        if (strncmp(line, "mode\t", 5) == 0) {
            if (have_header)
                PESTAT_FAIL("%s:%d: the mode line must come before the column header", path, lineno);
            if (mode[0] != '\0') PESTAT_FAIL("%s:%d: more than one mode line", path, lineno);
            for (const char *m : PESTAT_MODES)
                if (strcmp(line + 5, m) == 0) mode = m;
            if (mode[0] == '\0')
                PESTAT_FAIL("%s:%d: unknown mode '%s' (expected standard, or meth=emseq|taps,"
                            "scoring=collapsed|genomic|neutral)", path, lineno, line + 5);
            continue;
        }
        if (!have_header) {
            if (strcmp(line, PESTAT_FILE_HEADER) != 0)
                PESTAT_FAIL("%s:%d: expected the column header '%s'", path, lineno,
                            "orientation<TAB>low<TAB>high<TAB>avg<TAB>std<TAB>failed");
            have_header = 1;
            continue;
        }
        char *f[6];
        if (pestat_split_tabs(line, f, 6) != 6)
            PESTAT_FAIL("%s:%d: expected 6 tab-separated fields", path, lineno);
        int d = -1;
        for (int k = 0; k < 4; ++k)
            if (strcmp(f[0], PESTAT_ORIENTATION_NAMES[k]) == 0) d = k;
        if (d < 0)
            PESTAT_FAIL("%s:%d: unknown orientation '%s' (expected FF, FR, RF or RR)", path, lineno, f[0]);
        if (seen[d]) PESTAT_FAIL("%s:%d: orientation %s appears more than once", path, lineno, f[0]);
        seen[d] = 1;
        mem_pestat_t *r = &pes[d];
        if (pestat_parse_int(f[1], &r->low) != 0 || pestat_parse_int(f[2], &r->high) != 0)
            PESTAT_FAIL("%s:%d: %s low and high must be integers (got '%s', '%s')", path, lineno,
                        f[0], f[1], f[2]);
        if (pestat_parse_double(f[3], &r->avg) != 0 || pestat_parse_double(f[4], &r->std) != 0)
            PESTAT_FAIL("%s:%d: %s avg and std must be finite numbers (got '%s', '%s')", path,
                        lineno, f[0], f[3], f[4]);
        if (strcmp(f[5], "0") != 0 && strcmp(f[5], "1") != 0)
            PESTAT_FAIL("%s:%d: %s failed must be 0 or 1 (got '%s')", path, lineno, f[0], f[5]);
        r->failed = f[5][0] == '1';
        if (!r->failed) {
            if (r->low < 1 || r->low > r->high)
                PESTAT_FAIL("%s:%d: %s needs 1 <= low <= high (got low %d, high %d)", path, lineno,
                            f[0], r->low, r->high);
            /* std 0 is a library of one fragment length; pairing treats it as
             * every in-bounds insert being at the mean (mem_pair, pair_penalty.h). */
            if (r->std < 0.)
                PESTAT_FAIL("%s:%d: %s std must not be negative (got %s)", path, lineno, f[0], f[4]);
        }
    }
    if (ferror(fp)) PESTAT_FAIL("error reading insert-size file '%s': %s", path, strerror(errno));
    if (lineno == 0)
        PESTAT_FAIL("insert-size file '%s' is empty (write it with `bwa-mem3 pestat`)", path);
    if (mode[0] == '\0')
        PESTAT_FAIL("%s: no mode line (expected 'mode<TAB>standard', or "
                    "'mode<TAB>meth=CHEM,scoring=SCORING' for a --meth estimate, before the "
                    "column header)", path);
    if (!have_header)
        PESTAT_FAIL("%s: no column header line (expected '%s')", path,
                    "orientation<TAB>low<TAB>high<TAB>avg<TAB>std<TAB>failed");
    for (int k = 0; k < 4; ++k)
        if (!seen[k])
            PESTAT_FAIL("%s: no row for orientation %s (all four are required: give an "
                        "orientation that was not estimated as '%s<TAB>0<TAB>0<TAB>0<TAB>0<TAB>1', "
                        "or write the file with `bwa-mem3 pestat`)", path,
                        PESTAT_ORIENTATION_NAMES[k], PESTAT_ORIENTATION_NAMES[k]);
    if (pes[0].failed && pes[1].failed && pes[2].failed && pes[3].failed)
        PESTAT_FAIL("%s: every orientation is marked failed, so it describes no insert-size "
                    "distribution (at least one row needs failed 0, with 1 <= low <= high and "
                    "std >= 0)", path);
    free(line);
    fclose(fp);
    memcpy(pes_out, pes, sizeof(pes));
    *mode_out = mode;
    return 0;
fail:
    free(line);
    fclose(fp);
    return -1;
#undef PESTAT_FAIL
}
