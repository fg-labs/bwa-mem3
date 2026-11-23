/* SPDX-License-Identifier: MIT */
#ifndef BWAMEM3_HTS_OUTPUT_H
#define BWAMEM3_HTS_OUTPUT_H

/* Open an htslib output (the --bam writer's, and the --meth SAM and BAM
 * writer's), with or without a forced sync.
 *
 * htslib's descriptor backend makes hflush() call fdatasync(). sam_hdr_write()
 * and hclose() hflush() every output, and htslib's multithreaded BGZF writer
 * also hflush()es every 512 blocks, so a BAM or htslib-written SAM file used to
 * be synced to disk while the run waited: at the end, all of it after the last
 * record with every compute thread idle. On a ~130 MB/s volume that set the
 * run's wall time to the output size over the disk bandwidth. bwa-mem3's plain
 * SAM output (stdio), bwa and bwa-mem2 never sync; htslib-based writers such as
 * samtools fdatasync() a file output at close.
 *
 * hts_open_output(path, mode, 0) opens `path` exactly as hts_open(path,
 * mode) does, then gives the output's hFILE (the BGZF stream's, for a BAM mode)
 * a copy of its backend without a flush hook, so hflush() only writes out what
 * htslib has buffered. No byte changes.
 *
 * Write errors still fail the run: a failed write(2) makes sam_write1() or
 * sam_hdr_write() return -1, and a failed final write or close(2) makes
 * hts_close() return -1. What is no longer reported is an error the kernel hits
 * writing its cache back to disk after the process has exited, as for plain
 * SAM output.
 *
 * Only an hFILE on htslib's descriptor backend is changed, whatever its path
 * looks like: the backend is identified by comparing it with the one hdopen()
 * gives, not by the path. A remote backend's flush is what sends the data, so a
 * URL keeps htslib's.
 *
 * The backend copy also records the errno of a failed write(2), sync or close(2)
 * (bwa_output_errno() in hts_output_errno.h): htslib's multithreaded BGZF writer
 * writes and syncs on its own thread, so errno on the thread that reports the
 * failure does not say what went wrong.
 *
 * This copies htslib's private struct hFILE_backend (hfile_internal.h), so an
 * htslib update that changes that struct must be checked here; the unit tests
 * (test_hts_periodic_sync.cpp) open outputs through this and check the backend
 * that results.
 *
 * Include after the htslib headers (see bam_writer.h). */

#include "htslib/hts.h"

/* --bam levels below this (uncompressed BAM) are written without a forced
 * sync, by the --bam and the --meth --bam writers alike; from it up they are
 * synced as before. Uncompressed output outruns a ~130 MB/s volume; compressed
 * output does not, and measured slower without the syncs. The value 1 means
 * "compressed": docs/src/user-guide/output.md ("--bam=1 and up is synced") and
 * test/regression/bam_writer_fault_injection.sh (--bam=0 unsynced, --bam=6
 * synced) assume it, so a change here must update both. */
#define BAM_SYNC_MIN_LEVEL 1

/* Opens `path` as hts_open(path, mode) does. The output records the errno of a
 * failed write, sync or close (bwa_output_errno()), and with `sync` 0 is written
 * without a forced sync. Returns the htsFile, or NULL as hts_open() does. */
htsFile *hts_open_output(const char *path, const char *mode, int sync);

#endif /* BWAMEM3_HTS_OUTPUT_H */
