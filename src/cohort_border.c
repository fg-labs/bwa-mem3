/* cohort_border: batch borders of a read input, cut exactly as bseq_read_fast
 * cuts them, without building reads. See cohort_border.h. */
#include "cohort_border.h"

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

struct cohort_scan {
    fr_fastq_t *p1, *p2;
    int64_t next_index;   /* index of the next batch */
    int64_t next_read;    /* global index of the next batch's first read */
    uint64_t pos[2];      /* where the next batch starts in each input */
    /* The trimmed name of the last read consumed: the parser's slices do not
     * outlive the next fr_fastq_next, and the batch can end at a call that
     * returns no record, so the name is kept here and hashed once per batch. */
    char *name;
    size_t name_l, name_cap;
    char err[192];
};

cohort_scan_t *cohort_scan_new(fr_fastq_t *p1, fr_fastq_t *p2)
{
    if (p1 == NULL) {
        fprintf(stderr, "ERROR: cohort_scan_new: the 1st parser is NULL\n");
        abort();
    }
    cohort_scan_t *s = (cohort_scan_t *)calloc(1, sizeof(*s));
    if (s == NULL) abort();
    s->p1 = p1;
    s->p2 = p2;
    s->pos[0] = fr_fastq_tell(p1);
    s->pos[1] = p2 ? fr_fastq_tell(p2) : 0;
    return s;
}

void cohort_scan_free(cohort_scan_t *s)
{
    if (s == NULL) return;
    free(s->name);
    free(s);
}

/* Standard 64-bit FNV-1a (the known-answer values are pinned by
 * test/cohort_border_test.c). mem_tie_break_id (bwamem.cpp) hashes names with
 * the same constants but a different function (to the first NUL, then
 * hash_64), so the two are not shared. */
uint64_t cohort_fnv1a(uint64_t h, const void *data, size_t len)
{
    const unsigned char *p = (const unsigned char *)data;
    for (size_t i = 0; i < len; i++) {
        h ^= p[i];
        h *= 0x100000001b3ULL;
    }
    return h;
}

uint64_t cohort_name_hash(const char *name, size_t len)
{
    return cohort_fnv1a(COHORT_FNV_OFFSET, name, len);
}

/* The hash of a name as the reader stores it: bseq_read_fast copies the name
 * with a trailing "/<digit>" removed (fr_trim_readno_len), and the stored name
 * is a C string with no length (bseq1_t), so whoever reads it sees the bytes
 * before its first NUL. The parser ends a name only at whitespace, so a NUL can
 * be inside one. The trim comes first, as in the reader ("r/1\0x" is stored
 * whole, and reads as "r/1"). */
static uint64_t stored_name_hash(const char *name, size_t trimmed_l)
{
    const char *z = trimmed_l ? (const char *)memchr(name, '\0', trimmed_l) : NULL;
    return cohort_name_hash(name, z ? (size_t)(z - name) : trimmed_l);
}

/* Keep the trimmed name of the last read consumed (see struct cohort_scan). */
static void keep_name(cohort_scan_t *s, const fr_fastq_rec_t *r)
{
    const size_t l = fr_trim_readno_len(r->name, r->name_l);
    if (l > s->name_cap) {
        size_t cap = s->name_cap ? s->name_cap : 64;
        while (cap < l) cap *= 2;
        char *t = (char *)realloc(s->name, cap);
        if (t == NULL) abort();
        s->name = t;
        s->name_cap = cap;
    }
    if (l) memcpy(s->name, r->name, l);
    s->name_l = l;
}

/* The loop below is bseq_read_fast's (fast_reader_bseq.c) with the copies taken
 * out: the same records are consumed in the same order, the batch ends on the
 * same test, and each error and warning is raised where bseq_read_fast raises it.
 * The one addition is the batch-size limit (no more than INT_MAX reads), which
 * the reader does not check. Keep the two in step: an edit to either must be
 * made to both. It is a copy rather than shared code because bseq_read_fast is
 * the aligner's hot read path. */
int cohort_scan_next(cohort_scan_t *s, int64_t task_size, cohort_desc_t *d,
                     const char **err, const char **warn)
{
    fr_fastq_t *p1 = s->p1, *p2 = s->p2;
    const int64_t chunk_size = task_size;
    int64_t size = 0, n = 0;
    uint64_t first_hash = 0;
    int last = 0;
    const char *w = NULL;
    if (err) *err = NULL;
    if (warn) *warn = NULL;
    for (;;) {
        fr_fastq_rec_t r1, r2;
        int g1 = fr_fastq_next(p1, &r1);
        int g2 = (g1 == 1 && p2) ? fr_fastq_next(p2, &r2) : 0;
        if (g1 == -2) {
            snprintf(s->err, sizeof s->err,
                     "malformed FASTQ record or read/decode error in the 1st input (record %ld)", (long)n);
            goto fail;
        }
        if (g1 != 1) { last = 1; break; }               /* clean EOF (g1 == 0) */
        if (p2 && g2 == -2) {
            snprintf(s->err, sizeof s->err,
                     "malformed FASTQ record or read/decode error in the 2nd input (record %ld)", (long)n);
            goto fail;
        }
        if (p2 && g2 != 1) {                             /* 2nd file has fewer (g2 == 0) */
            w = "the 2nd file has fewer sequences.";
            last = 1;
            break;
        }
        if (r1.seq_l > (size_t)INT_MAX) {
            snprintf(s->err, sizeof s->err,
                     "sequence of %zu bases in the 1st input (record %ld) exceeds the supported read length",
                     r1.seq_l, (long)n);
            goto fail;
        }
        if (p2 && r2.seq_l > (size_t)INT_MAX) {
            snprintf(s->err, sizeof s->err,
                     "sequence of %zu bases in the 2nd input (record %ld) exceeds the supported read length",
                     r2.seq_l, (long)n);
            goto fail;
        }
        /* bseq_read_fast returns the count as an int; it cannot describe a
         * larger batch, and neither can n_reads. */
        if (n > (int64_t)INT_MAX - (p2 ? 2 : 1)) {
            snprintf(s->err, sizeof s->err,
                     "a batch would hold more than %d reads, which the reader cannot return; "
                     "use a smaller batch size (-K)", INT_MAX);
            goto fail;
        }
        /* Only the first and last names are hashed: the first here, the last
         * (the 2nd input's, when paired) once the batch has ended. */
        if (n == 0) first_hash = stored_name_hash(r1.name, fr_trim_readno_len(r1.name, r1.name_l));
        keep_name(s, p2 ? &r2 : &r1);
        size += (int64_t)r1.seq_l;
        n++;
        if (p2) {
            size += (int64_t)r2.seq_l;
            n++;
        }
        if (size >= chunk_size && (n & 1) == 0) break;   /* even-parity cut, all modes */
    }
    if (size == 0) {                                      /* 1st file has fewer */
        fr_fastq_rec_t rr;
        int gp = p2 ? fr_fastq_next(p2, &rr) : 0;
        if (gp == -2) {
            snprintf(s->err, sizeof s->err,
                     "malformed FASTQ record or read/decode error in the 2nd input while draining after the 1st input ended");
            goto fail;
        }
        if (gp == 1) w = "the 1st file has fewer sequences.";
    }
    if (warn) *warn = w;

    const uint64_t end0 = fr_fastq_tell(p1), end1 = p2 ? fr_fastq_tell(p2) : 0;
    if (n == 0) {
        s->pos[0] = end0;
        s->pos[1] = end1;
        return 0;
    }
    memset(d, 0, sizeof(*d));
    d->index = s->next_index++;
    d->first_read = s->next_read;
    d->n_reads = (int32_t)n;
    d->n_bases = size;
    d->ubeg[0] = s->pos[0];
    d->ubeg[1] = s->pos[1];
    d->uend[0] = s->pos[0] = end0;
    d->uend[1] = s->pos[1] = end1;
    d->first_name_hash = first_hash;
    d->last_name_hash = stored_name_hash(s->name, s->name_l);
    d->last = last;
    s->next_read += n;
    return 1;

fail:
    if (err) *err = s->err;
    return -2;
}
