/* Test-only MPI profiling shim: plant an object at the chosen temporary name
 * before rank 0 broadcasts it. No predictable-name override in production. */
#include <mpi.h>
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

static void probe_fail(const char *what, MPI_Comm comm)
{
    fprintf(stderr, "mpi output probe: %s: %s\n", what, strerror(errno));
    MPI_Abort(comm, 97);
    abort();
}

static void plant(const char *name, MPI_Comm comm)
{
    const char *dir = getenv("MPI_TEST_TMP_DIR");
    const char *kind = getenv("MPI_TEST_TMP_KIND");
    char path[PATH_MAX];
    if (dir == NULL || kind == NULL) return;
    const int n = snprintf(path, sizeof(path), "%s/%s", dir, name);
    if (n < 0 || (size_t)n >= sizeof(path)) { errno = ENAMETOOLONG; probe_fail("path", comm); }
    if (strcmp(kind, "link") == 0) {
        if (symlink(getenv("MPI_TEST_TMP_TARGET"), path) != 0) probe_fail("symlink", comm);
    } else if (strcmp(kind, "fifo") == 0) {
        if (mkfifo(path, 0600) != 0) probe_fail("mkfifo", comm);
    } else {
        const int out = open(path, O_WRONLY | O_CREAT | O_EXCL, 0600);
        if (out < 0) probe_fail("create", comm);
        const char *template = getenv("MPI_TEST_TMP_TEMPLATE");
        if (template != NULL) {
            const int in = open(template, O_RDONLY);
            if (in < 0) probe_fail("template", comm);
            char buf[4096];
            ssize_t got;
            while ((got = read(in, buf, sizeof(buf))) > 0)
                if (write(out, buf, (size_t)got) != got) probe_fail("copy", comm);
            if (got < 0 || close(in) != 0) probe_fail("read template", comm);
        } else if (write(out, "keep collision\n", 15) != 15) probe_fail("write", comm);
        if (close(out) != 0) probe_fail("close", comm);
    }
    FILE *candidate = fopen("probe.candidate", "w");
    if (candidate == NULL) probe_fail("candidate", comm);
    if (fprintf(candidate, "%s\n", path) < 0 || fclose(candidate) != 0) probe_fail("candidate write", comm);
}

static int probe_bcast(void *buf, int count, MPI_Datatype type, int root, MPI_Comm comm)
{
    static int planted = 0;
    int rank;
    PMPI_Comm_rank(comm, &rank);
    const char *prefix = getenv("MPI_TEST_TMP_PREFIX");
    if (!planted && rank == root && type == MPI_BYTE && prefix != NULL && count > 0 && count < PATH_MAX) {
        char name[PATH_MAX];
        memcpy(name, buf, (size_t)count);
        name[count] = '\0';
        const size_t len = strlen(prefix);
        if ((size_t)count > len + 9 && memcmp(name, prefix, len) == 0 &&
            memcmp(name + len, ".mpi-tmp.", 9) == 0) {
            plant(name, comm);
            planted = 1;
        }
    }
    return PMPI_Bcast(buf, count, type, root, comm);
}

#ifdef __APPLE__
/* Mach-O uses two-level namespaces: interpose the MPI symbol explicitly. */
__attribute__((used, section("__DATA,__interpose")))
static const struct { const void *replacement, *original; } interpose_bcast = {
    (const void *)probe_bcast, (const void *)MPI_Bcast
};
#else
int MPI_Bcast(void *buf, int count, MPI_Datatype type, int root, MPI_Comm comm)
{
    return probe_bcast(buf, count, type, root, comm);
}
#endif
