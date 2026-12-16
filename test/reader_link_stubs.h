/* Link stubs for the standalone reader tests, which compile the reader sources
 * (fr_fastq.c, fast_reader.c, fast_reader_bseq.c) directly instead of linking
 * the bwa-mem3 object graph. fast_reader.c and fast_reader_bseq.c call the
 * stage_prof hooks: sp_enabled() returning 0 disables every timing path, and
 * profiling builds inline sp_enabled() as a read of sp_g_on, so that disabled
 * flag is supplied too. err_fatal is bwa's abort-loudly helper (utils.c),
 * stubbed to a plain abort so a test can observe it as SIGABRT; a test that
 * needs its own err_fatal defines READER_LINK_STUBS_NO_ERR_FATAL before the
 * include. Defines (not just declares) these symbols: include it in exactly
 * one TU per binary. */
#ifndef READER_LINK_STUBS_H
#define READER_LINK_STUBS_H

#include <stdio.h>
#include <stdlib.h>

int    sp_g_on = 0;
int    sp_enabled(void) { return 0; }
double sp_wall(void) { return 0.0; }
void   sp_read_add(int which, double seconds) { (void)which; (void)seconds; }
void   sp_read_bytes(long fd_bytes, long bgzf_blocks) { (void)fd_bytes; (void)bgzf_blocks; }
void   sp_read_get(double *disk, double *decomp, double *parse)
{ if (disk) *disk = 0; if (decomp) *decomp = 0; if (parse) *parse = 0; }
#ifndef READER_LINK_STUBS_NO_ERR_FATAL
void   err_fatal(const char *header, const char *fmt, ...)
{ (void)header; (void)fmt; fprintf(stderr, "err_fatal\n"); abort(); }
#endif

#endif /* READER_LINK_STUBS_H */
