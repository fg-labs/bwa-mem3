/* SPDX-License-Identifier: MIT */
#ifndef BWAMEM3_HTS_OUTPUT_ERRNO_H
#define BWAMEM3_HTS_OUTPUT_ERRNO_H

/* The error of a failed htslib output (BAM, or --meth SAM/BAM), for messages.
 * Defined in hts_output.cpp, which records it (see hts_output.h). Kept apart
 * from hts_output.h, which includes htslib/hts.h: callers such as fastmap.cpp
 * cannot include htslib headers (they share the KSTRING_H guard with bwa-mem3's
 * kstring.h). */

#ifdef __cplusplus
extern "C" {
#endif

/* The errno of the last failed write(2), sync (fdatasync) or close(2) on an
 * htslib output, wherever htslib made the call, or errno when none failed. For
 * error messages after a write or close returned an error. */
int bwa_output_errno(void);

/* strerror(bwa_output_errno()), or `fallback` when that is 0. */
const char *bwa_output_strerror(const char *fallback);

#ifdef __cplusplus
}
#endif

#endif /* BWAMEM3_HTS_OUTPUT_ERRNO_H */
