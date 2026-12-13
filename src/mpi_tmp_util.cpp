/* Temporary-output names and failure cleanup; declarations in mpi_mem_util.h.
 * Kept independent of input decoders so the cleanup race probe can compile
 * this same implementation without optional compression libraries. */
#include "mpi_mem_util.h"

#include <atomic>
#include <cerrno>
#include <climits>
#include <cstring>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

std::string mpi_dir_of(const std::string &path)
{
    const size_t slash = path.rfind('/');
    return slash == std::string::npos ? "." : (slash == 0 ? "/" : path.substr(0, slash));
}


bool mpi_tmp_name(const std::string &out, long pid, const mpi_output_cookie_t &nonce,
                  long name_max, size_t path_max, std::string *tmp)
{
    static const char hex[] = "0123456789abcdef";
    std::string token;
    token.reserve(2 * sizeof(nonce.bytes));
    for (unsigned char byte : nonce.bytes) {
        token += hex[byte >> 4];
        token += hex[byte & 15];
    }
    const std::string t = out + ".mpi-tmp." + std::to_string(pid) + "." + token;
    const size_t slash = t.rfind('/');
    const size_t base = slash == std::string::npos ? t.size() : t.size() - slash - 1;
    if (name_max > 0 && base > (size_t)name_max) return false;
    if (t.size() >= path_max) return false;
    *tmp = t;
    return true;
}

bool mpi_output_tmp_name(const std::string &out, long pid, const mpi_output_cookie_t &nonce,
                  long name_max, size_t path_max, std::string *tmp)
{
    return mpi_tmp_name(out, pid, nonce, name_max, path_max, tmp) ||
           mpi_tmp_name(mpi_dir_of(out) + "/bwa-mem3", pid, nonce, name_max, path_max, tmp);
}


static int tmp_remove_if_same(const char *path, int fd)
{
    if (path == NULL || path[0] == '\0' || fd < 0) return 0;
    struct stat open_st, path_st;
    if (fstat(fd, &open_st) != 0) return errno;
    if (stat(path, &path_st) != 0) return errno == ENOENT ? 0 : errno;
    if (open_st.st_dev != path_st.st_dev || open_st.st_ino != path_st.st_ino) return 0;
    if (unlink(path) != 0) return errno == ENOENT ? 0 : errno;
    return MPI_TMP_REMOVED;
}

int mpi_tmp_remove_if_same(const char *path, int fd)
{
    const int saved = errno;
    const int rc = tmp_remove_if_same(path, fd);
    errno = saved;
    return rc;
}

namespace {
/* The path is written before the descriptor is published, and read after it
 * is taken, so a handler that takes the descriptor sees the whole path. */
char g_tmp_path[PATH_MAX];
std::atomic<int> g_tmp_fd{-1};
}  // namespace

int mpi_tmp_arm(const char *path, int fd)
{
    mpi_tmp_disarm();
    const size_t n = strlen(path);
    if (n >= sizeof(g_tmp_path)) return ENAMETOOLONG;
    const int own = fcntl(fd, F_DUPFD_CLOEXEC, 0);
    if (own < 0) return errno;
    memcpy(g_tmp_path, path, n + 1);
    g_tmp_fd.store(own);
    return 0;
}

void mpi_tmp_disarm(void)
{
    const int fd = g_tmp_fd.exchange(-1);
    if (fd >= 0) close(fd);
}

int mpi_tmp_remove(void)
{
    const int fd = g_tmp_fd.exchange(-1);
    if (fd < 0) return 0;
    const int saved = errno;
    const int rc = mpi_tmp_remove_if_same(g_tmp_path, fd);
    close(fd);
    errno = saved;
    return rc;
}

const char *mpi_tmp_path(void)
{
    return g_tmp_path;
}
