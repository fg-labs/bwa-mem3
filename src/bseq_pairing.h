/* bseq_pairing: the rules -p (smart pairing) shares between its readers, for
 * the code that has to agree with bseq_classify (bwa.cpp) read for read.
 *
 * bseq_classify pairs the reads of one batch from left to right: a read pairs
 * with the read after it when that read has the same stored name and the
 * earlier read is not already the second read of a pair. So of several
 * adjacent reads of one name, the first two are a pair, the next two are a
 * pair, and so on; a read left without a mate next to it is single-end. Each
 * pair or single-end read is one template.
 *
 * The batch readers (bseq_read_fast_ex, bseq_read_orig) cut a -p batch only
 * between templates, and mem's --meth ingest tags read 1 and read 2 by the
 * same rule; they and bseq_classify all take it from bseq_pair_waits below.
 * Two output-side groupings in fastmap.cpp are separate from it: the --meth
 * preformat (meth_preformat_item) and the --meth BAM write loop step through
 * a batch by their own adjacent-name strcmp, two reads at a time. They run
 * after classification, on batches that already hold whole templates. Private to those translation units
 * and their tests: nothing else in libbwa needs it.
 */
#ifndef BSEQ_PAIRING_H
#define BSEQ_PAIRING_H

#include <ctype.h>
#include <stddef.h>
#include <string.h>

#include "bwa.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The length of a record's name once a trailing "/<digit>" is removed, as
 * bwa's trim_readno removes it: only from a name longer than two bytes. Both
 * readers store the name at this length, so names that pair in one reader pair
 * in the other. */
static inline size_t bseq_trim_readno_len(const char *name, size_t l)
{
    if (l > 2 && name[l - 2] == '/' && isdigit((unsigned char)name[l - 1])) return l - 2;
    return l;
}

/* Whether a record's name equals a stored read name, as bseq_classify's
 * strcmp of two stored names decides it. `name` is the record's name after
 * bseq_trim_readno_len: `len` bytes, not necessarily followed by a NUL. A
 * stored name is a C string, so a name holding a NUL byte is stored (and
 * compared) up to that byte, and the same is done to `name` here. The readers
 * use this to pair a record with the last read of the batch before the record
 * is stored. */
static inline int bseq_name_is_stored(const char *stored, const char *name, size_t len)
{
    const char *nul = len ? (const char *)memchr(name, '\0', len) : NULL;
    if (nul) len = (size_t)(nul - name);
    return strncmp(stored, name, len) == 0 && stored[len] == '\0';
}

/* bseq_classify's state after the read seqs[n-1], given its state before it:
 * nonzero when that read still waits for a mate (it starts a template), zero
 * when it is the second read of a pair. `waits` is the state after seqs[n-2],
 * and 0 before the first read; seqs[n-2] is read only when `waits` is nonzero,
 * so n == 1 is fine. */
static inline int bseq_pair_waits(int waits, const bseq1_t *seqs, int64_t n)
{
    return !(waits && strcmp(seqs[n - 1].name, seqs[n - 2].name) == 0);
}

#ifdef __cplusplus
}
#endif

#endif /* BSEQ_PAIRING_H */
