/* SPDX-License-Identifier: MIT */
#include "meth_ref.h"

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>

#include "read_index_ele.h"

/* --meth (mem and aln): load the ORIGINAL reference's bns + pac (un-converted,
 * real contig names) from `prefix` as resident handles, beside the converted seed
 * FM-index: what records are scored, refined and reported against. Mirrors
 * indexEle::bwa_idx_load_ele's disk path (restore metadata, validate, then
 * slurp .pac and build the lookup). On a bns_restore or pac-allocation
 * failure, or a .pac whose size does not match the .ann (bns_pac_fp_size_ok:
 * inconsistent packed-reference length), frees any partial allocation, leaves
 * the out-params NULL, and returns -1. With `seed_bns` non-NULL, an original
 * reference that is not the one the seed index was built from fails the same
 * way, before the .pac is read. An I/O error or short read during the .pac
 * slurp itself is fatal -- pac_slurp_and_close aborts the process, matching the
 * seed-index loader. `pread_workers` is the already-resolved worker count for
 * the parallel .pac slurp (as from index_load_threads); 1 reads serially. */
int meth_orig_ref_load_checked(const char *prefix, const char *seed_prefix,
                               const bntseq_t *seed_bns, bool staged,
                               bntseq_t **bns_out, uint8_t **pac_out, int pread_workers)
{
    *bns_out = NULL;
    *pac_out = NULL;
    bntseq_t *bns = bns_restore_metadata(prefix);
    if (bns == NULL) {
        fprintf(stderr,
                "ERROR: --meth could not load the original reference bns from "
                "'%s.{amb,ann,pac}'\n", prefix);
        return -1;
    }
    const char *why = seed_bns != NULL ? bns_meth_seed_mismatch(seed_bns, bns) : NULL;
    if (why != NULL) {
        fprintf(stderr, "[E::load_index] the --meth seed index %s.* and original reference %s.* "
                "have inconsistent %s. Rebuild both from the original FASTA with "
                "`bwa-mem3 index --meth --force`. %s\n", seed_prefix, prefix, why,
                staged ? "The seed is staged: first run `bwa-mem3 shm -d`, then rebuild and stage again." : "");
        bns_destroy(bns);
        return -1;
    }
    char pac_path[PATH_MAX];
    bns_pac_path(pac_path, sizeof(pac_path), prefix);
    if (!bns_pac_fp_size_ok("load_index", pac_path, bns->fp_pac, bns->l_pac)) {
        bns_destroy(bns);
        return -1;
    }
    const int64_t pac_bytes = bns->l_pac / 4 + 1;
    uint8_t *pac = (uint8_t*)calloc(pac_bytes, 1);
    if (pac == NULL) {
        fprintf(stderr, "ERROR: --meth failed to allocate %lld bytes for the original reference pac\n",
                (long long)pac_bytes);
        bns_destroy(bns);
        return -1;
    }
    pac_slurp_and_close(&bns->fp_pac, pac_path, pac, pac_bytes, pread_workers);
    bns_build_pos2rid(bns);

    *bns_out = bns;
    *pac_out = pac;
    return 0;
}

int meth_orig_ref_load(const char *prefix, bntseq_t **bns_out, uint8_t **pac_out, int pread_workers)
{
    return meth_orig_ref_load_checked(prefix, NULL, NULL, false, bns_out, pac_out, pread_workers);
}

void meth_orig_ref_free(bntseq_t **bns, uint8_t **pac)
{
    if (*pac != NULL) { free(*pac); *pac = NULL; }
    if (*bns != NULL) { bns_destroy(*bns); *bns = NULL; }
}
