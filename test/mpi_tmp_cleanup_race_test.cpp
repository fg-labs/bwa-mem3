/* Deterministic stat/unlink interleaving, using the actual cleanup code.
 * Redirect only this translation unit's unlink: production has no race hook. */
#include <cstdio>
#include <cstdlib>
#include <string>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

static bool inject = false;
static int peer_fd = -1, successor_fd = -1;
static std::string successor_path;
static int interleaved_unlink(const char *path);
#define unlink interleaved_unlink
#include "../src/mpi_tmp_util.cpp"
#undef unlink

static void require(bool ok)
{
    if (!ok) { perror("temporary cleanup race probe"); std::exit(1); }
}

static int interleaved_unlink(const char *path)
{
    if (inject) {
        inject = false;
        // Rank A has passed stat. Rank B removes the original, then a
        // successor exclusively creates its own candidate before A resumes.
        require(mpi_tmp_remove_if_same(path, peer_fd) == MPI_TMP_REMOVED);
        successor_fd = open(successor_path.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600);
        require(successor_fd >= 0);
    }
    return ::unlink(path);
}

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    for (bool compact : {false, true}) {
        const std::string out = std::string(argv[1]) + "/" + std::string(compact ? 250 : 3, 'x');
        for (int mode : {0, 1, 2}) {
            const char *label = mode == 0 ? "old PID-only reuse" :
                                mode == 1 ? "cooperating nonce runs" : "external known-path replacement";
            std::string original;
            if (mode == 0) {
                original = (compact ? std::string(argv[1]) + "/bwa-mem3" : out) + ".mpi-tmp.12345";
                successor_path = original;
            } else {
                // Fixed distinct tokens make the schedule and names reproducible;
                // production entropy generation is covered by the utility tests.
                mpi_output_cookie_t a = {}, b = {};
                a.bytes[0] = 0x11;
                b.bytes[0] = 0x22;
                require(mpi_output_tmp_name(out, 12345, a, 255, PATH_MAX, &original));
                require(mpi_output_tmp_name(out, 12345, b, 255, PATH_MAX, &successor_path));
                if (mode == 2) successor_path = original;   // deliberately replace a known name
            }
            const int fd = open(original.c_str(), O_RDWR | O_CREAT | O_EXCL, 0600);
            require(fd >= 0);
            peer_fd = dup(fd);
            require(peer_fd >= 0 && mpi_tmp_arm(original.c_str(), fd) == 0);
            struct stat before, after;
            require(fstat(fd, &before) == 0);
            inject = true;
            const int rc = mpi_tmp_remove();
            require(fstat(successor_fd, &after) == 0);
            const bool survives = access(successor_path.c_str(), F_OK) == 0;
            printf("%s: %s; distinct_names=%d cleanup=%d successor_exists=%d successor_nlink=%lu\n",
                   compact ? "compact" : "normal", label, original != successor_path, rc, survives,
                   (unsigned long)after.st_nlink);
            require(before.st_ino != after.st_ino || before.st_dev != after.st_dev);
            require(survives == (mode == 1));
            require(after.st_nlink == (mode == 1 ? 1 : 0));
            require(rc == (mode == 1 ? 0 : MPI_TMP_REMOVED));
            require(close(fd) == 0 && close(peer_fd) == 0 && close(successor_fd) == 0);
            if (survives) require(::unlink(successor_path.c_str()) == 0);
        }
    }
    puts("PASS: nonce names prevent cooperating reuse, not arbitrary external replacement; stat/unlink remains non-atomic");
}
