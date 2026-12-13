/* src/mpi_mem.h -- the MPI flavour of `bwa-mem3 mem` (bwa-mem3.mpi, built with
 * `make USE_MPI=1`, or by a plain `make` when an MPI compiler wrapper is found):
 * the batches of one run are aligned by several processes (MPI ranks), and the
 * output is what one process writes.
 *
 * This header declares what src/main.cpp's USE_MPI block calls. It does not
 * include <mpi.h>: src/mpi_mem.cpp is the only file that does, and only the
 * MPI flavour compiles it. The default bwa-mem3 links neither.
 *
 * mpi_mem.cpp is a driver for the seam in src/mem_dist.h. Rank 0 finds the
 * batch borders (cohort_scan_next) on a scanner thread, hands each batch to
 * the rank that asks for it (as its byte range of a plain input file, with a
 * checksum, which every rank reads itself, or with its text for any other
 * input), and assigns output offsets (cohort_coord); every rank, rank 0
 * included, aligns its batches with the unchanged pipeline (cohort_engine)
 * and writes them at those offsets. Only
 * the main thread calls MPI (MPI_THREAD_FUNNELED). See
 * docs/src/user-guide/mpi.md for what a user sees.
 */
#ifndef BWA_MPI_MEM_H
#define BWA_MPI_MEM_H

#include <cstdio>

/* Initialise MPI for `mem` and install this process's driver (g_mem_dist).
 * Also registers the handler that ends the whole job when this process exits
 * before mpi_mem_end (an err_fatal on any thread), and on ranks other than 0
 * sends stderr to a private file, of which only errors are printed, prefixed
 * with the rank (rank 0 prints the banner, progress and usage). Then compares
 * the settings every rank must share that need no index (version, command
 * line, bwa-mem3 variables). Returns 0; or non-zero with a message on stderr
 * when MPI cannot be started, or on every rank, with MPI ended, when a rank
 * was started otherwise than rank 0 (rank 0 names the difference). */
int mpi_mem_begin(int *argc, char ***argv);

/* End MPI after main_mem returned `rc`. On a failure of this rank's own,
 * MPI_Abort(rc) (does not return), so a failure on any rank ends every rank.
 * Otherwise (rc 0, or a failure every rank agreed on and rank 0 reported, such
 * as a refused start) MPI_Finalize, and returns rc. */
int mpi_mem_end(int rc);

/* Print "MPI: <the first line of MPI_Get_library_version>" to `fp`. */
void mpi_mem_print_library_version(FILE *fp);

#endif
