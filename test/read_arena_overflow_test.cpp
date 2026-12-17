// test/read_arena_overflow_test.cpp -- read_arena_dup(len == SIZE_MAX) must fail
// closed via err_fatal_quick ("read field length overflows size_t") rather than
// wrap len+1 to 0 and memcpy SIZE_MAX bytes into a zero-length allocation.
//
// The correct behavior is a fatal exit with status 1, so this forks: the child
// triggers the guard and must exit 1 with that message; the parent verifies
// both. A regression to an abort (an xassert prints the same message, then
// exits 134) fails the status check; one that drops the guard
// segfaults on the memcpy, without the message.

#include "read_arena.h"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sys/wait.h>
#include <unistd.h>

// src/fatal_exit.c: nonzero skips the LeakSanitizer check err_fatal_quick runs
// before its _exit on a sanitizer build. The child ends on purpose with the
// arena allocated, and a leak report would replace status 1 with the
// sanitizer's exit code.
extern "C" int err_fatal_quick_skip_leak_check;

int main() {
    int pipefd[2];
    if (pipe(pipefd) != 0) { perror("pipe"); return 1; }
    pid_t pid = fork();
    if (pid < 0) { perror("fork"); return 1; }
    if (pid == 0) {
        dup2(pipefd[1], STDERR_FILENO);
        close(pipefd[0]); close(pipefd[1]);
        err_fatal_reader_quick(1);   // as on mem's pipeline threads
        err_fatal_quick_skip_leak_check = 1;
        read_arena_t *a = read_arena_create();
        char c = 'x';
        (void) read_arena_dup(a, &c, SIZE_MAX);   // must exit 1 through err_fatal_quick
        _exit(0);                                 // reached only if the guard is gone
    }
    close(pipefd[1]);
    char buf[4096]; size_t n = 0; ssize_t r;
    while (n < sizeof(buf) - 1 && (r = read(pipefd[0], buf + n, sizeof(buf) - 1 - n)) > 0)
        n += (size_t)r;
    buf[n] = '\0'; close(pipefd[0]);
    int status = 0; waitpid(pid, &status, 0);
    bool exited_1 = WIFEXITED(status) && WEXITSTATUS(status) == EXIT_FAILURE;
    bool has_msg = strstr(buf, "read field length overflows size_t") != nullptr;
    if (exited_1 && has_msg) { fprintf(stderr, "read_arena_overflow_test OK\n"); return 0; }
    fprintf(stderr, "FAIL: exited_1=%d has_msg=%d wait status 0x%x (guard did not exit 1 as expected)\n"
                    "  child stderr: %s\n", exited_1, has_msg, (unsigned)status, buf);
    return 1;
}
