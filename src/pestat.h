/* The insert-size file `bwa-mem3 pestat` writes and `mem --insert-size-file`
 * reads.
 *
 * pestat estimates the paired-end insert-size distribution once, from a sample of
 * the whole input, and writes all four orientations (FF, FR, RF, RR) to a small
 * versioned TSV. `mem --insert-size-file` reads that file and uses it for every
 * batch, in place of the per-batch estimate, so the distribution (and with it the
 * proper-pair bounds and rescue windows) no longer depends on -K, -t or the order
 * of the input.
 *
 * The file format (version 1), tab-separated:
 *
 *   # bwa-mem3 pestat format 1
 *   # <free-text provenance comments, any number>
 *   mode	<standard|meth=CHEM,scoring=SCORING>
 *   orientation	low	high	avg	std	failed
 *   FF	<low>	<high>	<avg>	<std>	<0|1>
 *   FR	...
 *   RF	...
 *   RR	...
 *
 * The format line is exactly `# bwa-mem3 pestat format 1`. The `mode` line is
 * required, once, before the column header: without it a --meth run could not
 * tell a standard estimate from its own, and it is the check that refuses one.
 * `mode` says how the sample was aligned: `standard`, or for `pestat --meth` the
 * chemistry (CHEM: emseq or taps) and the scoring mode it aligned with (SCORING:
 * collapsed, genomic or neutral; mem's --meth-scoring, which defaults by
 * chemistry). mem refuses a file whose mode is meth for a run without --meth,
 * and the reverse, and warns when the chemistry or the scoring mode is not its
 * own. Nothing else about the alignment is recorded: pestat aligns with mem's
 * defaults. low/high are the proper-pair insert-size bounds
 * (integers), avg/std the mean and standard deviation, and failed 1 when the
 * orientation had too few pairs to be estimated (its other fields are then not
 * used). These are the fields of mem_pestat_t; the row order is free but each
 * orientation appears exactly once.
 *
 * The read-name hash pestat samples by is in pestat_sample.h; this header is the
 * file format alone (pestat_file.cpp), which is all mem needs. */
#ifndef BWA_MEM3_PESTAT_H
#define BWA_MEM3_PESTAT_H

#include <stddef.h>
#include <stdio.h>
#include "bwamem.h"

#define PESTAT_FILE_MAGIC   "# bwa-mem3 pestat format "
#define PESTAT_FILE_VERSION 1
#define PESTAT_FILE_HEADER  "orientation\tlow\thigh\tavg\tstd\tfailed"

/* The `mode` value for the alignment the finished options `opt` describe (after
 * mem_opt_finalize_defaults, or main_mem's option finishing, has resolved the
 * --meth scoring mode): "standard", or "meth=CHEM,scoring=SCORING" under --meth
 * (5base is TAPS chemistry). A static string. */
const char *pestat_mode_name(const mem_opt_t *opt);

/* Whether a `mode` value (from pestat_mode_name or pestat_read_file) is a --meth
 * one. */
int pestat_mode_is_meth(const char *mode);

/* The orientation name for index d (0 FF, 1 FR, 2 RF, 3 RR), as the file spells
 * it. A static string. */
const char *pestat_orientation_name(int d);

/* Write pes[0..3] as an insert-size file (format PESTAT_FILE_VERSION). `mode` is
 * the `mode` value (pestat_mode_name; required); `provenance` is one
 * comment line (without the leading "# " or the newline), or NULL for none. avg
 * and std are written with 17 significant digits, so they read back as the same
 * doubles. Returns 0, or -1 if a write failed (errno set by stdio). */
int pestat_write_file(FILE *fp, const mem_pestat_t pes[4], const char *mode,
                      const char *provenance);

/* Parse an insert-size file from `path` into pes[0..3], and point *mode at its
 * `mode` value: one of pestat_mode_name's static strings. Returns 0 on success.
 * On failure returns -1, leaves pes and *mode untouched and writes a one-line
 * reason (no trailing newline, naming the path and line) into err[0..err_len).
 * The checks: the format line exactly, the version, exactly one `mode` line,
 * before the column header, with a known value, the column header, exactly one
 * row for each of the four orientations, integer bounds and finite numbers,
 * failed 0 or 1, and for every orientation that is not failed
 * 1 <= low <= high and std >= 0 (a library of one fragment length has std 0).
 * At least one orientation must not be failed. */
int pestat_read_file(const char *path, mem_pestat_t pes[4], const char **mode, char *err,
                     size_t err_len);

#endif
