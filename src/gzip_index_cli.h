/* MPI-free command entrypoint for building reusable gzip read indexes. */
#ifndef GZIP_INDEX_CLI_H
#define GZIP_INDEX_CLI_H

#ifdef __cplusplus
extern "C" {
#endif

/* argv[0] is "gzip-index", as for the other main_* command entrypoints.
 * Return 0 for successful build/help, 1 for invalid arguments or I/O/format
 * errors. Diagnostics and help go to stderr; no index bytes go to stdout. */
int main_gzip_index(int argc, char *argv[]);

#ifdef __cplusplus
}
#endif
#endif /* GZIP_INDEX_CLI_H */
