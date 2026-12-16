/* Link stubs for the standalone reader tests, which compile the reader sources
 * (fr_fastq.c, fast_reader.c, fast_reader_bseq.c) directly instead of linking
 * the bwa-mem3 object graph. fast_reader.c and fast_reader_bseq.c call the
 * stage_prof hooks: sp_enabled() returning 0 disables every timing path, and
 * profiling builds inline sp_enabled() as a read of sp_g_on, so that disabled
 * flag is supplied too. The readers' error exit, err_fatal_reader, is not
 * stubbed: a test that needs it links src/fatal_exit.c. Defines
 * (not just declares) these symbols: include it in exactly one TU per binary. */
#ifndef READER_LINK_STUBS_H
#define READER_LINK_STUBS_H

int    sp_g_on = 0;
int    sp_enabled(void) { return 0; }
double sp_wall(void) { return 0.0; }
void   sp_read_add(int which, double seconds) { (void)which; (void)seconds; }
void   sp_read_bytes(long fd_bytes, long bgzf_blocks) { (void)fd_bytes; (void)bgzf_blocks; }
void   sp_read_get(double *disk, double *decomp, double *parse)
{ if (disk) *disk = 0; if (decomp) *decomp = 0; if (parse) *parse = 0; }

#endif /* READER_LINK_STUBS_H */
