#include "fast_reader_bseq.h"

#include <ctype.h>
#include <limits.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bseq_pairing.h"
#include "fr_fastq.h"
#include "utils.h"   /* err_fatal_reader */
#include "stage_prof.h"
#include "read_arena.h"
#include "read_pack.h"

/* This adapter turns fr_fastq record slices into the bseq1_t array the pipeline
 * consumes. fr_fastq replaced the kseq layer (see fr_fastq.c): records are now
 * sliced once out of the reader's own buffer rather than copied through a
 * kstring_t intermediate. The public handle names below are kept for the
 * pipeline's call sites; the opaque handle is now an fr_fastq_t*. */

/* Length-aware field copy: malloc(len+1)+memcpy using the parser-known length,
 * avoiding strdup's internal strlen scan on the hot path. The source slice is
 * not assumed NUL-terminated; we set dst[len] explicitly. Aborts on OOM to
 * match the house style of failing loudly on allocation failure (see the
 * realloc in bseq_read_fast below). */
static inline char *fr_dup_field(const char *src, size_t len)
{
    char *dst = (char *)malloc(len + 1);
    if (dst == NULL)
        err_fatal_reader(__func__, "failed to allocate %zu bytes for a read field", len + 1);
    memcpy(dst, src, len);
    dst[len] = '\0';
    return dst;
}

/* Copy one parsed record into a bseq1_t, producing output identical to the old
 * kseq path: per-field copy with comment/qual==NULL when empty, l_seq from the
 * sequence length, and the readno suffix trimmed from the name.
 *
 * The leading memset is retained on purpose: bseq_read_fast grows `seqs` with
 * realloc, which leaves new entries uninitialized, and the output loop in
 * fastmap.cpp free()s sam/bams unconditionally — so every field must start
 * well-defined. Zeroing the whole struct (rather than hand-listing
 * sam/bams/n_bams/cap_bams) stays correct if a field is ever added to bseq1_t.
 * id is overwritten by the caller. */
static inline void fr_rec_to_bseq1(const fr_fastq_rec_t *r, bseq1_t *s, read_arena_t *arena,
                                   int copy_comment, int pack_seq)
{
    memset(s, 0, sizeof(*s));
    /* Honor the bseq1_t.meth_base_ot -1 sentinel ("non-meth") from bwa.h: the
     * memset above would otherwise leave it 0, which the seed-chemistry filter
     * reads as OB. --meth ingest overwrites it with the read-number 0/1. */
    s->meth_base_ot = -1;
    /* Strip a trailing /<digit> from the name (bseq_trim_readno_len,
     * bseq_pairing.h, shared with cohort_scan_next's name hashes): this just
     * shortens the length we copy out of the (const) record slice. */
    size_t name_l = bseq_trim_readno_len(r->name, r->name_l);
    /* PIPE-F6: name/seq/qual are carved from the per-chunk bump arena instead
     * of individually malloc'd. read_arena_dup does the same length-known
     * malloc+memcpy+NUL as fr_dup_field, so the bytes, lengths, and NUL
     * termination are identical — only the backing allocation changes. comment
     * stays heap-owned (fr_dup_field): --meth (fastmap step 0) frees and
     * reassigns it, and the non-copy_comment path frees it early, so its
     * ownership is not uniform enough to live in the arena. */
    s->name    = read_arena_dup(arena, r->name, name_l);
    /* T6/L7: only dup the comment when the caller will actually pass it through
     * (copy_comment). Without it, fastmap's output stage frees every comment
     * back to 0 anyway, so producing 0 here reaches the identical NULL while
     * skipping a malloc+memcpy per read on the serial read thread. */
    s->comment = (copy_comment && r->comment_l) ? fr_dup_field(r->comment, r->comment_l) : 0;
    if (r->seq_l > (size_t)INT_MAX)
        err_fatal_reader(__func__, "sequence of %zu bases exceeds the supported read length (%d)", r->seq_l, INT_MAX);
    /* pack_seq (mem's pipeline, read_pack.h): a read of only uppercase
     * A/C/G/T is held two bits a base. The pack is tried straight into the
     * arena; a read with any other byte gives those bytes back (they are the
     * newest allocation) and is copied as ASCII exactly as before. Nothing is
     * carved between the two, so the arena ends up as if only the ASCII copy
     * had been made, with one exception: when the pack needed a new arena
     * block and the ASCII copy does not fit in that block either (a read of
     * over about 1 MiB with a base two bits cannot store), the copy grows
     * another block and the first stays unused for the arena's life. That
     * costs memory only, once per such read; the bytes are the same.
     * seq_packed was zeroed by the memset (BSEQ_SEQ_ASCII). */
    if (pack_seq && r->seq_l > 0) {
        const size_t pb = read_pack_bytes(r->seq_l);
        uint8_t *p = (uint8_t *)read_arena_alloc(arena, pb);
        if (read_pack_acgt(r->seq, r->seq_l, p)) {
            s->seq = (char *)p;
            s->seq_packed = BSEQ_SEQ_PACKED;
        } else {
            read_arena_unalloc_last(arena, p, pb);
            s->seq = read_arena_dup(arena, r->seq, r->seq_l);
        }
    } else {
        s->seq = read_arena_dup(arena, r->seq, r->seq_l);
    }
    s->qual    = r->qual_l ? read_arena_dup(arena, r->qual, r->qual_l) : 0;
    /* seq_l is validated (<= INT_MAX) by the caller before this runs, so the
     * narrowing is safe -- see the guard in bseq_read_fast. */
    s->l_seq   = (int)r->seq_l;
}

/* Held-back diagnostics (fast_reader_bseq.h). One sink per thread, so a read
 * running ahead on one thread holds back only its own output. */
static __thread bseq_diag_t *tl_diag;

void bseq_diag_install(bseq_diag_t *d) { tl_diag = d; }

static void diag_vappend(bseq_diag_t *d, const char *fmt, va_list ap)
{
    va_list aq;
    va_copy(aq, ap);
    int need = vsnprintf(NULL, 0, fmt, aq);
    va_end(aq);
    if (need < 0) {
        /* Cannot be sized (an encoding error): print it now, as the unheld
         * path would, rather than drop it. ap is unused so far (aq sized). */
        vfprintf(stderr, fmt, ap);
        return;
    }
    if (d->len + (size_t)need + 1 > d->cap) {
        size_t cap = d->cap ? d->cap : 256;
        while (cap < d->len + (size_t)need + 1) cap <<= 1;
        char *t = (char *)realloc(d->text, cap);
        if (t == NULL) err_fatal_reader(__func__, "failed to hold back %d bytes of stderr text", need);
        d->text = t;
        d->cap = cap;
    }
    vsnprintf(d->text + d->len, d->cap - d->len, fmt, ap);
    d->len += (size_t)need;
}

void bseq_diag_printf(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    if (tl_diag != NULL) diag_vappend(tl_diag, fmt, ap);
    else vfprintf(stderr, fmt, ap);
    va_end(ap);
}

/* Record an input error on the installed sink (BSEQ_FATAL). */
static void diag_hold_fatal(const char *where, const char *fmt, ...)
{
    bseq_diag_t *d = tl_diag;
    if (d == NULL) return;
    va_list ap;
    va_start(ap, fmt);
    d->fatal = 1;
    snprintf(d->fatal_where, sizeof d->fatal_where, "%s", where);
    vsnprintf(d->fatal_msg, sizeof d->fatal_msg, fmt, ap);
    va_end(ap);
}

void bseq_diag_fatal(const char *where, const char *msg)
{
    if (tl_diag == NULL) err_fatal_reader(where, "%s", msg);
    diag_hold_fatal(where, "%s", msg);
}

void bseq_diag_replay(const bseq_diag_t *d)
{
    if (d->len > 0) fwrite(d->text, 1, d->len, stderr);
    if (d->fatal) err_fatal_reader(d->fatal_where, "%s", d->fatal_msg);
}

void bseq_diag_free(bseq_diag_t *d)
{
    free(d->text);
    memset(d, 0, sizeof *d);
}

/* An input error in bseq_read_fast (a malformed record, a decode error, or
 * paired files with different read counts): err_fatal_reader (the quick exit
 * on a pipeline thread, which reads a later batch while the workers still align
 * the one before; exit() for any other caller), unless the thread holds its
 * diagnostics back; then record it and abandon the read (label `held_fatal`). */
#define BSEQ_FATAL(...) do {                                           \
        if (tl_diag == NULL) err_fatal_reader(bseq_fn, __VA_ARGS__);   \
        diag_hold_fatal(bseq_fn, __VA_ARGS__);                         \
        goto held_fatal;                                               \
    } while (0)

void *fast_kseq_init(fast_reader_t *fr) { return fr_fastq_init(fr); }

void *fast_kseq_init_src(fr_src_read_f read_fn, void *ctx) { return fr_fastq_init_src(read_fn, ctx); }

int64_t fast_kseq_peek(void *p, const unsigned char **buf, int *at_end)
{
    return fr_fastq_peek((fr_fastq_t *)p, buf, at_end);
}

void fast_kseq_destroy(void *p) { fr_fastq_destroy((fr_fastq_t *)p); }

bseq1_t *bseq_read_fast(int64_t chunk_size, int *n_, void *ks1_, void *ks2_, int64_t *s,
                        read_arena_t **arena_out, int copy_comment)
{
    return bseq_read_fast_ex(chunk_size, n_, ks1_, ks2_, s, arena_out, copy_comment, 0, 0);
}

bseq1_t *bseq_read_fast_ex(int64_t chunk_size, int *n_, void *ks1_, void *ks2_, int64_t *s,
                           read_arena_t **arena_out, int copy_comment, int pack_seq, int smart_pair)
{
    /* Messages keep the name bseq_read_fast had before pack_seq was added. */
    static const char bseq_fn[] = BSEQ_READ_FAST_TAG;
    fr_fastq_t *p1 = (fr_fastq_t *)ks1_, *p2 = (fr_fastq_t *)ks2_;
    int64_t size = 0, m, n;
    /* -p: the last read of the batch waits for its mate, as in bseq_classify.
     * A second input is never read under -p (main_mem ignores it), and the
     * template cut below is defined for one interleaved input only. */
    const int smart = smart_pair && p2 == NULL;
    int pending = 0;
    bseq1_t *seqs;
    m = n = 0; seqs = 0;
    /* `arena_out` is in/out: NULL in means "create a fresh arena", non-NULL means
     * "keep carving from this one". Cohort slicing reads one batch in several
     * calls but consumes all of its fields together at output, so the arena's
     * lifetime is the COHORT, not the individual read -- carrying it across
     * slices is what keeps that one arena, destroyed once, correct. */
    const int arena_created_here = (*arena_out == NULL);
    read_arena_t *arena = arena_created_here ? read_arena_create() : *arena_out;
    /* cohort_scan_next (cohort_border.c) copies this loop, without the copies of
     * the reads, to find batch borders ahead of the reader: which records are
     * consumed, the cut tests, and where each error is raised. An
     * edit to this loop must be made there too; test/cohort_border_test.c
     * checks the two agree. */
    for (;;) {
        /* -p over a caller-supplied source, with the batch full and its last
         * read still waiting: a segment that ends here was cut as a batch of the
         * whole input, so that read is a lone read. Looking at the next record,
         * as below, would wait for another segment while this batch is held. */
        if (smart && pending && size >= chunk_size && fr_fastq_segment_ended(p1)) break;
        /* Tokenize the next record(s). fr_fastq_next scans record boundaries and
         * pulls bytes through the codec layer, which charges its read()/inflate
         * time to the diskwait/decompress timers from inside this call. Time the
         * whole region and subtract that IO delta so read_parse accounts for the
         * tokenization (boundary scan + any multi-line compaction). The IO
         * interval is strictly nested inside the wall bracket, so the remainder
         * is non-negative. */
        double _tk0 = sp_enabled() ? sp_wall() : 0.0, _io0 = 0.0;
        if (sp_enabled()) { double d, c; sp_read_get(&d, &c, NULL); _io0 = d + c; }
        fr_fastq_rec_t r1, r2;
        int g1 = fr_fastq_next(p1, &r1);
        int g2 = (g1 == 1 && p2) ? fr_fastq_next(p2, &r2) : 0;
        if (sp_enabled()) {
            double d, c; sp_read_get(&d, &c, NULL);
            sp_read_add(SP_READ_PARSE, (sp_wall() - _tk0) - ((d + c) - _io0));
        }
        /* Input errors give a record number counted from 0 in its own file
         * (fr_fastq_nrec: the records parsed from it so far), not the index in
         * the batch, which restarts at 0 on every call and counts both mates.
         * For a malformed record it is the failing record. For a decode error
         * it is the record the parser was on when the decoder failed, which
         * can be short of the record the cut falls in: the codec hands over
         * none of the bytes it decoded in the read that failed. */
        if (g1 == -2)
            BSEQ_FATAL(BSEQ_INPUT_ERR_FMT, "1st", (long)fr_fastq_nrec(p1));
        if (g1 != 1) {                                   /* clean EOF (g1 == 0) */
            /* Check the 2nd file ends too, in this call, so a 1st file that
             * runs out mid-batch fails before its last batch is aligned. */
            fr_fastq_rec_t rr;
            int gp = p2 ? fr_fastq_next(p2, &rr) : 0;
            if (gp == -2)
                BSEQ_FATAL(BSEQ_INPUT_ERR_FMT, "2nd", (long)fr_fastq_nrec(p2));
            if (gp == 1)
                BSEQ_FATAL(BSEQ_UNEVEN_FMT, "1st", (long)fr_fastq_nrec(p1));
            break;
        }
        /* -p, with the batch full and its last read still waiting: this record
         * decides. If it is the mate, it joins the batch and the cut below
         * follows. If not, the last read is a lone read, so the batch ends
         * before this record: give it back to the parser, and the next batch
         * starts with it. Either way a batch holds whole templates (a pair or
         * a lone read) only, and never grows past the template that fills it.
         * Tested before the record is checked or copied: the next call does
         * both. A malformed record here is fatal above, before this batch is
         * returned, as it already was for a record read to reach an even
         * count. */
        if (smart && pending && size >= chunk_size
            && !bseq_name_is_stored(seqs[n - 1].name, r1.name, bseq_trim_readno_len(r1.name, r1.name_l))) {
            if (!fr_fastq_unget(p1))
                err_fatal_reader(bseq_fn, "the parser has no record to give back (record %ld)", (long)n);
            break;
        }
        if (p2 && g2 == -2)
            BSEQ_FATAL(BSEQ_INPUT_ERR_FMT, "2nd", (long)fr_fastq_nrec(p2));
        if (p2 && g2 != 1)                               /* 2nd file has fewer (g2 == 0) */
            BSEQ_FATAL(BSEQ_UNEVEN_FMT, "2nd", (long)fr_fastq_nrec(p2));
        /* Reject a >=2 GiB record before it is copied or narrowed: l_seq is an
         * int and the capacity/chunk-budget math below is all int, so a negative
         * l_seq would corrupt the batch. Validated here -- before fr_rec_to_bseq1
         * carves the sequence into the arena -- with the record number and mate
         * side, matching the other fatal call sites in this file. The record
         * was parsed, so it is the count less one. */
        if (r1.seq_l > (size_t)INT_MAX)
            BSEQ_FATAL("sequence of %zu bases in the 1st input (record %ld) exceeds the supported read length", r1.seq_l, (long)(fr_fastq_nrec(p1) - 1));
        if (p2 && r2.seq_l > (size_t)INT_MAX)
            BSEQ_FATAL("sequence of %zu bases in the 2nd input (record %ld) exceeds the supported read length", r2.seq_l, (long)(fr_fastq_nrec(p2) - 1));
        /* Capacity check for BOTH writes this iteration. In paired-end mode `n`
         * advances by two and the loop writes seqs[n] and seqs[n+1], but the
         * initial estimate below can be odd (an odd chunk_size/seq_l quotient),
         * so a bare `n >= m` lets n reach m-1 and the second write overrun the
         * buffer by one. `p2 && n + 1 >= m` grows one record early so the paired
         * write always fits; single-end (p2 == NULL) is unchanged. */
        if (n >= m || (p2 && n + 1 >= m)) {
            if (m == 0) {
                /* L8: size the buffer once from the chunk's base budget and the
                 * first read length, instead of doubling 256->512->... up to the
                 * final count (~8-10 reallocs + full copies per chunk on the
                 * serial read thread). `size` counts bases across all reads and
                 * the loop stops at size >= chunk_size, so the final record count
                 * is ~chunk_size / l_seq for both SE and PE. Adaptive on the
                 * measured length, so long reads don't over-reserve; the doubling
                 * path below still covers any under-estimate. Capacity only ->
                 * byte-identical. */
                int64_t est = r1.seq_l > 0 ? chunk_size / (int64_t)r1.seq_l : 256;
                est += 256;   /* slack for the even-parity tail + estimate error */
                /* Clamp: a very short first record (e.g. 1 base) would size the
                 * estimate from chunk_size alone and reserve ~chunk_size entries
                 * up front -- orders of magnitude past what the batch holds
                 * (~chunk_size * sizeof(bseq1_t), hundreds of MB at the default
                 * chunk). A realistic batch fits well under 1<<20 records (the
                 * default ~10 Mbase chunk holds ~100k 100 bp reads, ~500k 20 bp
                 * reads), so this only trips on a degenerate short first read; a
                 * genuinely larger batch (a big -K with short reads) still grows
                 * via the doubling path below at the cost of a few reallocs.
                 * Capacity only -> byte-identical. */
                if (est > (1 << 20)) est = 1 << 20;
                m = est < 256 ? 256 : est;
            } else {
                m <<= 1;
            }
            /* Grow via a temp so a failed realloc doesn't leak the old buffer
             * (cppcheck memleakOnRealloc). Exit 1 with a message on OOM
             * (err_fatal_reader) rather than returning a short batch: the
             * pipeline reads n_seqs==0 as clean EOF and would silently truncate
             * the alignment. */
            bseq1_t *tmp = (bseq1_t *)realloc(seqs, m * sizeof(bseq1_t));
            if (tmp == NULL)
                err_fatal_reader(bseq_fn, "failed to grow read buffer to %ld records", (long)m);
            seqs = tmp;
        }
        double _tp = sp_enabled() ? sp_wall() : 0.0;
        fr_rec_to_bseq1(&r1, &seqs[n], arena, copy_comment, pack_seq);
        seqs[n].id = n;
        size += seqs[n++].l_seq;
        if (p2) {
            fr_rec_to_bseq1(&r2, &seqs[n], arena, copy_comment, pack_seq);
            seqs[n].id = n;
            size += seqs[n++].l_seq;
        }
        if (sp_enabled()) sp_read_add(SP_READ_PARSE, sp_wall() - _tp);
        /* bseq_classify's state: a read waits for its mate until the next read
         * has its name; the third read of one name waits again. */
        if (smart) pending = bseq_pair_waits(pending, seqs, n);
        /* Cut once the batch is full: under -p right after a read that completes
         * a pair (a waiting read is settled above, by the record after it),
         * otherwise at an even record count. Input with only pairs cuts at the
         * same reads either way. */
        if (size >= chunk_size && (smart ? !pending : (n & 1) == 0)) break;
    }
    /* PIPE-F6: hand the arena (backing every read's name/seq/qual) to the caller,
     * which destroys it in the write stage once everything it backs is consumed.
     * An empty batch (n == 0 → seqs == NULL, read as clean EOF by the pipeline)
     * carved nothing, so an arena created HERE is freed here and reported as
     * none. A CARRIED arena is never destroyed on this path: it still backs the
     * earlier slices of an in-flight cohort, and it is not ours to free. */
    if (n == 0 && arena_created_here) { read_arena_destroy(arena); arena = NULL; }
    *arena_out = arena;
    *n_ = n;
    *s = size;
    return seqs;

held_fatal:
    /* An input error held back on this thread's sink: no reads. The
     * caller abandons the read, and bseq_diag_replay raises the error later.
     * A carried arena is left to its cohort, as on the EOF path. */
    for (int64_t i = 0; i < n; ++i) free(seqs[i].comment);
    free(seqs);
    if (arena_created_here) { read_arena_destroy(arena); arena = NULL; }
    *arena_out = arena;
    *n_ = 0;
    *s = 0;
    return NULL;
}
