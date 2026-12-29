/* SPDX-License-Identifier: MIT */

/* test/kopen_pipe_status_test.cpp — contract test for the `<cmd` pipe input
 * path in src/kopen.cpp (kopen / kclose).
 *
 * The byte-identity gate runs only on plain FASTQ files, so it never exercises
 * the pipe opener. This standalone binary pins the properties that decide
 * whether a failed input producer can masquerade as a successful run, and that
 * shutdown cannot hang on a producer that lingers.
 *
 * A `<cmd` input forks `cmd` and reads its stdout (kopen.cpp's pipe branch,
 * bwa's own literal-leading-`<` syntax, NOT bash `<(...)`). kclose must reap
 * the producer and return its exit status: 0 for a clean exit, the exact
 * WEXITSTATUS for a non-zero exit, and non-zero for a crash by a signal it did
 * not itself receive from kclose. A producer that closes its own stdout but
 * keeps running must be terminated, not waited on forever.
 *
 * Coverage notes:
 *  - Exact statuses are asserted (not just non-zero) so a regression that
 *    flattened every failure to a constant is caught.
 *  - Both "empty output + exit 0" and "non-empty output + non-zero exit" cases
 *    exist, so kclose keying off stream-emptiness instead of exit status would
 *    fail here (the three-case confound the first version had is broken).
 *  - Both the direct-execvp branch (need_shell == 0) and the /bin/sh branch
 *    (need_shell == 1, triggered by a shell metacharacter) are exercised, plus
 *    the cmd2argv rejection of a `<`-only / whitespace-only command.
 *  - drain-then-close-then-kclose mirrors main_mem: the reader owns and closes
 *    the fd before kclose runs (kclose's documented precondition).
 *  - A SIGALRM watchdog turns any hang in kclose or in the exit cleanup into a
 *    loud test failure rather than a stuck CI job.
 *  - A `<cmd &` producer backgrounds a descendant and exits itself almost
 *    immediately; kclose must terminate that descendant too (via the shared
 *    process group), not just reap the shell it forked.
 *  - A run that exits without kclose (a fatal reader error) gives producers that
 *    have closed their stdout the same bounded time to finish as kclose, then
 *    kills what is left, with one producer and with two. Not covered: more
 *    producers than kopen has slots for, kclose of one of two live producers,
 *    and a forked child that calls exit().
 *  - A producer starts with SIGCHLD ignored if this process was started that
 *    way, although kopen resets it here.
 *  - A local, unprivileged loopback HTTP server pins that an oversized/
 *    unterminated response header is rejected, not accepted with the unread
 *    tail delivered as body data (http_open parses a port out of the URL).
 *  - A local, unprivileged loopback FTP mock pins two passive-mode properties:
 *    the data connection is opened before RETR (RFC 959 ordering), and the host
 *    advertised in the PASV reply is ignored in favor of the control-connection
 *    peer (FTP-bounce / SSRF guard, CWE-918). ftp_open parses a port out of the
 *    URL, so this too runs against a loopback server rather than requiring a
 *    privileged port-21 host.
 *
 * No committed fixture: the producers are synthetic shell/exec commands built
 * only from `false`, `sleep`, a missing command, /bin/sh builtins and this
 * program itself; the HTTP and FTP
 * cases use same-process loopback servers, no external network access.
 */

#include <cerrno>
#include <cstdio>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <string>
#include <unistd.h>
#include <sys/socket.h>
#include <sys/select.h>
#include <sys/wait.h>
#include <netinet/in.h>
#include <arpa/inet.h>
#ifdef __linux__
#include <sys/prctl.h>
#endif

#include "framework/temp_path.h"

/* Declared in src/fastmap.h; forward-declared here to keep the test lean and
 * free of the aligner headers. Signatures must match src/kopen.cpp. */
void *kopen(const char *fn, int *_fd);
int kclose(void *a);

enum { ANY_NONZERO = -1 };  /* expected-status sentinel: assert rc != 0 */

/* Read the pipe to EOF so the producer runs to completion (or dies) before we
 * reap it, mirroring how the reader drains the stream. */
static void drain_to_eof(int fd)
{
    char buf[4096];
    while (read(fd, buf, sizeof buf) > 0) { /* discard */ }
}

/* Open `spec`, drain it, close the read end (as the reader does before kclose),
 * then check kclose's status. `expect` is the exact rc, or ANY_NONZERO to
 * require only that rc != 0. Returns 0 on the expected outcome, 1 on mismatch. */
static int check(const char *spec, int expect)
{
    int fd = -1;
    void *ko = kopen(spec, &fd);
    if (ko == 0 || fd < 0) {
        /* The pipe is created synchronously; a producer that will fail only
         * surfaces that at kclose, so kopen must still succeed here. */
        fprintf(stderr, "FAIL: %s: kopen returned no handle (ko=%p fd=%d)\n",
                spec, ko, fd);
        return 1;
    }
    drain_to_eof(fd);
    close(fd);  /* honor kclose's precondition: read end closed before reaping */
    int rc = kclose(ko);
    int ok = (expect == ANY_NONZERO) ? (rc != 0) : (rc == expect);
    if (!ok) {
        fprintf(stderr, "FAIL: %s: kclose returned %d (expected %s%d)\n",
                spec, rc, expect == ANY_NONZERO ? "!= " : "== ",
                expect == ANY_NONZERO ? 0 : expect);
        return 1;
    }
    return 0;
}

/* A `<`-only or whitespace-only command has no argv; kopen must reject it
 * (cmd2argv returns NULL) rather than fork a child with a NULL argv[0]. */
static int check_empty_cmd_rejected(const char *spec)
{
    int fd = -1;
    void *ko = kopen(spec, &fd);
    if (ko != 0) {
        fprintf(stderr, "FAIL: %s: kopen should reject an empty command\n", spec);
        kclose(ko);
        return 1;
    }
    return 0;
}

/* `<sleep 30 &` backgrounds a descendant and the shell that spawned it exits
 * almost immediately with status 0 -- orphaning `sleep` before kclose ever
 * runs. kclose only knows the shell's own pid; without also
 * signalling the shell's process group, `sleep` survives kclose entirely.
 * The shell captures the descendant's pid to a temp file (`echo $!`) before
 * it exits so this test can poll for that pid's actual death afterward --
 * proving the descendant was terminated, not just that kclose returned. */
static int check_process_group_cleanup(void)
{
    /* 1 once this process adopts orphans (Linux, prctl succeeded): the killed
     * `sleep` then becomes our child, so the poll can reap it and check how
     * it died. The attribute stays set for the later cases, which fork only
     * direct children and reap them by pid. */
    int subreaper = 0, prctl_failed = 0;
#ifdef __linux__
    if (prctl(PR_SET_CHILD_SUBREAPER, 1) == 0) {
        subreaper = 1;
    } else {
        prctl_failed = 1;
        fprintf(stderr,
                "NOTE: process_group_cleanup: prctl(PR_SET_CHILD_SUBREAPER) failed (%s); "
                "relying on the orphan's new parent to reap it\n",
                strerror(errno));
    }
#endif
    char pidfile[BWA_TEST_PATH_MAX];
    int pf = bwa_test_mkstemp(pidfile, sizeof pidfile, "kopen_pgtest");
    if (pf < 0) {
        fprintf(stderr, "FAIL: process_group_cleanup: mkstemp failed\n");
        return 1;
    }
    close(pf);

    // The backgrounded `sleep` must not inherit the pipe's write end (fd 1):
    // a background job keeps the parent shell's fds by default, so without
    // its own redirect it would hold the pipe open long after the shell
    // itself exits and drain_to_eof below would block on it, not on kclose.
    // The pidfile is single-quoted for sh -c, each quote in it written as
    // '\'' (close, escaped quote, reopen); both buffers are sized for a path
    // made of nothing but quotes.
    char quoted[4 * sizeof pidfile];
    size_t q = 0;
    for (const char *c = pidfile; *c != '\0'; ++c) {
        if (*c == '\'') {
            memcpy(quoted + q, "'\\''", 4);
            q += 4;
        } else {
            quoted[q++] = *c;
        }
    }
    quoted[q] = '\0';
    char spec[sizeof quoted + 64];
    const int spec_len = snprintf(spec, sizeof spec, "<sleep 30 >/dev/null 2>&1 & echo $! > '%s'", quoted);
    if (spec_len < 0 || (size_t)spec_len >= sizeof spec) {
        fprintf(stderr, "FAIL: process_group_cleanup: kopen command does not fit\n");
        unlink(pidfile);
        return 1;
    }

    int fd = -1;
    void *ko = kopen(spec, &fd);
    if (ko == 0 || fd < 0) {
        fprintf(stderr, "FAIL: process_group_cleanup: kopen returned no handle\n");
        unlink(pidfile);
        return 1;
    }
    drain_to_eof(fd);
    close(fd);
    int rc = kclose(ko);
    if (rc != 0) {
        fprintf(stderr, "FAIL: process_group_cleanup: kclose returned %d, expected 0\n", rc);
        unlink(pidfile);
        return 1;
    }

    FILE *fp = fopen(pidfile, "r");
    long bg_pid = -1;
    if (fp) {
        if (fscanf(fp, "%ld", &bg_pid) != 1) bg_pid = -1;
        fclose(fp);
    }
    unlink(pidfile);
    if (bg_pid <= 0) {
        fprintf(stderr, "FAIL: process_group_cleanup: could not read backgrounded pid\n");
        return 1;
    }

    /* The killed `sleep` may take a moment to exit, then stays a zombie (which
     * kill(pid, 0) still finds) until its parent reaps it: this process when
     * it is a subreaper, otherwise whoever adopted the orphan. */
    for (int i = 0;; ++i) {
        if (subreaper) {
            int st = 0;
            pid_t r = waitpid((pid_t)bg_pid, &st, WNOHANG);
            if (r == (pid_t)bg_pid) {
                if (WIFSIGNALED(st)) return 0;  /* killed: PASS */
                fprintf(stderr,
                        "FAIL: process_group_cleanup: backgrounded pid %ld exited with "
                        "status %d instead of being killed by kclose\n",
                        bg_pid, WIFEXITED(st) ? WEXITSTATUS(st) : -1);
                return 1;
            }
            if (r < 0) {
                /* Never adopted: it died before the shell exited, so kclose
                 * had nothing to kill. */
                fprintf(stderr,
                        "FAIL: process_group_cleanup: backgrounded pid %ld was not "
                        "adopted by this process (waitpid: %s)\n",
                        bg_pid, strerror(errno));
                return 1;
            }
        } else if (kill((pid_t)bg_pid, 0) != 0) {
            return 0;  /* gone: PASS */
        }
        if (i == 20) break;  /* ~400 ms, checked once more after the last sleep */
        struct timespec ts = {0, 20 * 1000 * 1000};  /* 20ms */
        nanosleep(&ts, NULL);
    }
    fprintf(stderr,
            "FAIL: process_group_cleanup: backgrounded pid %ld still alive after kclose%s\n",
            bg_pid,
            prctl_failed ? " (or a zombie its new parent has not reaped; see the prctl NOTE above)" : "");
    return 1;
}

/* http_open bounds its header read at bufsz-1 (0x10000) bytes and must reject
 * a response that never sends the terminating "\r\n\r\n" -- otherwise a
 * response that merely fills the buffer is accepted with its unfinished
 * header tail delivered to the caller as body data (corrupted input,
 * silently). http_open parses a port out of the URL (unlike ftp_open's
 * hardcoded port 21 -- see the file header comment), so this can run against
 * an unprivileged loopback server instead of needing a real network. */
static int check_http_oversized_header(void)
{
    int listen_fd = socket(AF_INET, SOCK_STREAM, 0);
    if (listen_fd < 0) {
        fprintf(stderr, "FAIL: http_oversized_header: socket() failed\n");
        return 1;
    }
    int one = 1;
    setsockopt(listen_fd, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);

    struct sockaddr_in addr;
    memset(&addr, 0, sizeof addr);
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = 0;  /* ephemeral port */
    if (bind(listen_fd, (struct sockaddr *)&addr, sizeof addr) != 0) {
        fprintf(stderr, "FAIL: http_oversized_header: bind() failed\n");
        close(listen_fd);
        return 1;
    }
    socklen_t alen = sizeof addr;
    if (getsockname(listen_fd, (struct sockaddr *)&addr, &alen) != 0 ||
        listen(listen_fd, 1) != 0) {
        fprintf(stderr, "FAIL: http_oversized_header: getsockname/listen failed\n");
        close(listen_fd);
        return 1;
    }
    unsigned short port = ntohs(addr.sin_port);

    pid_t server = fork();
    if (server < 0) {
        fprintf(stderr, "FAIL: http_oversized_header: fork() failed\n");
        close(listen_fd);
        return 1;
    }
    if (server == 0) {
        /* Server child: accept one connection, send a status line that looks
         * like a real HTTP response, then bufsz+ bytes of header-shaped
         * filler with NO "\r\n\r\n" anywhere -- the exact case hdr_end
         * guards -- then exit. Bound the accept() wait: if the client never
         * connects (e.g. a bug upstream of this test), the parent's own
         * SIGALRM watchdog still catches the hang, but exiting this child
         * promptly avoids leaking an orphaned listener past the test run. */
        struct timeval accept_tv = {5, 0};
        setsockopt(listen_fd, SOL_SOCKET, SO_RCVTIMEO, &accept_tv, sizeof accept_tv);
        int c = accept(listen_fd, NULL, NULL);
        if (c >= 0) {
            struct timeval tv = {0, 200 * 1000};
            setsockopt(c, SOL_SOCKET, SO_RCVTIMEO, &tv, sizeof tv);
            char discard[4096];
            ssize_t drained = read(c, discard, sizeof discard);  /* best-effort */
            (void)drained;

            static const char status[] = "HTTP/1.1 200 OK\r\n";
            ssize_t written = write(c, status, sizeof(status) - 1);
            (void)written;
            char filler[4096];
            memset(filler, 'a', sizeof filler);  /* no \r or \n anywhere */
            size_t total = 0;
            while (total < 0x10000 + sizeof filler) {
                ssize_t n = write(c, filler, sizeof filler);
                if (n <= 0) break;
                total += (size_t)n;
            }
            close(c);
        }
        close(listen_fd);
        _exit(0);
    }
    close(listen_fd);  /* parent doesn't accept */

    char url[64];
    snprintf(url, sizeof url, "http://127.0.0.1:%u/x", (unsigned)port);
    int fd = -1;
    void *ko = kopen(url, &fd);
    int fail = 0;
    if (ko != 0) {
        fprintf(stderr,
                "FAIL: http_oversized_header: kopen accepted an oversized, "
                "unterminated header (must fail)\n");
        kclose(ko);
        fail = 1;
    }
    int status;
    waitpid(server, &status, 0);
    return fail;
}

/* Read one line (up to and including '\n') from fd into buf, NUL-terminated.
 * The FTP mock uses this to consume one command per handshake step without
 * parsing it; the socket carries a receive timeout so a stalled client cannot
 * wedge the server child past the parent's watchdog. */
static void ftp_mock_read_line(int fd, char *buf, size_t sz)
{
    size_t n = 0;
    while (n + 1 < sz) {
        char c;
        if (read(fd, &c, 1) <= 0) break;
        buf[n++] = c;
        if (c == '\n') break;
    }
    buf[n] = 0;
}

static void ftp_mock_send(int fd, const char *s)
{
    ssize_t n = write(fd, s, strlen(s));
    (void)n;  /* best-effort: a write failure just fails the handshake below */
}

/* ftp_open must open the PASV data connection BEFORE issuing RETR (RFC 959
 * passive mode), and must NOT trust the host advertised in the PASV reply --
 * it reuses the control connection's peer address for the data connection
 * (FTP-bounce / SSRF guard, CWE-918). This same-process loopback mock is an
 * independent oracle for BOTH properties:
 *
 *   - It advertises a DIFFERENT, non-routable host (203.0.113.1, RFC 5737
 *     TEST-NET-3) in the 227 reply while its real data listener is on
 *     127.0.0.1. A client that honored the advertised host would never reach
 *     the listener, so a successful open proves the advertised host was
 *     ignored in favor of the control peer.
 *   - After the 227 reply it watches the data listener and the control channel
 *     together with select(): a correct client connects the data socket before
 *     writing RETR, so the pending data connection is observed before any RETR
 *     byte. If a RETR byte arrives on the control channel with no data
 *     connection pending, the mock reports reversed ordering (child exits 1).
 *
 * ftp_open takes the control port from the URL, so this runs unprivileged with
 * no real network. */
static int check_ftp_pasv_before_retr(void)
{
    int ctrl_listen = socket(AF_INET, SOCK_STREAM, 0);
    if (ctrl_listen < 0) {
        fprintf(stderr, "FAIL: ftp_pasv_before_retr: socket() failed\n");
        return 1;
    }
    int one = 1;
    setsockopt(ctrl_listen, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);
    struct sockaddr_in addr;
    memset(&addr, 0, sizeof addr);
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = 0;  /* ephemeral */
    if (bind(ctrl_listen, (struct sockaddr *)&addr, sizeof addr) != 0) {
        fprintf(stderr, "FAIL: ftp_pasv_before_retr: bind() failed\n");
        close(ctrl_listen);
        return 1;
    }
    socklen_t alen = sizeof addr;
    if (getsockname(ctrl_listen, (struct sockaddr *)&addr, &alen) != 0 ||
        listen(ctrl_listen, 1) != 0) {
        fprintf(stderr, "FAIL: ftp_pasv_before_retr: getsockname/listen failed\n");
        close(ctrl_listen);
        return 1;
    }
    unsigned short ctrl_port = ntohs(addr.sin_port);

    pid_t server = fork();
    if (server < 0) {
        fprintf(stderr, "FAIL: ftp_pasv_before_retr: fork() failed\n");
        close(ctrl_listen);
        return 1;
    }
    if (server == 0) {
        struct timeval to = {5, 0};
        setsockopt(ctrl_listen, SOL_SOCKET, SO_RCVTIMEO, &to, sizeof to);
        int c = accept(ctrl_listen, NULL, NULL);
        close(ctrl_listen);
        if (c < 0) _exit(2);
        setsockopt(c, SOL_SOCKET, SO_RCVTIMEO, &to, sizeof to);

        /* Real data listener on loopback; its port is what the client must use. */
        int data_listen = socket(AF_INET, SOCK_STREAM, 0);
        if (data_listen < 0) { close(c); _exit(2); }
        setsockopt(data_listen, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);
        struct sockaddr_in da;
        memset(&da, 0, sizeof da);
        da.sin_family = AF_INET;
        da.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
        da.sin_port = 0;
        socklen_t dal = sizeof da;
        if (bind(data_listen, (struct sockaddr *)&da, sizeof da) != 0 ||
            getsockname(data_listen, (struct sockaddr *)&da, &dal) != 0 ||
            listen(data_listen, 1) != 0) {
            close(c);
            close(data_listen);
            _exit(2);
        }
        unsigned short data_port = ntohs(da.sin_port);

        char line[256];
        ftp_mock_send(c, "220 mock ready\r\n");
        ftp_mock_read_line(c, line, sizeof line);  /* USER */
        ftp_mock_send(c, "331 need password\r\n");
        ftp_mock_read_line(c, line, sizeof line);  /* PASS */
        ftp_mock_send(c, "230 logged in\r\n");
        ftp_mock_read_line(c, line, sizeof line);  /* TYPE */
        ftp_mock_send(c, "200 type ok\r\n");
        ftp_mock_read_line(c, line, sizeof line);  /* PASV */
        char pasv[128];
        /* Advertise a bogus (non-loopback, non-routable) host; the client must
         * ignore it and reuse the control peer (127.0.0.1) instead. */
        snprintf(pasv, sizeof pasv,
                 "227 Entering Passive Mode (203,0,113,1,%u,%u)\r\n",
                 (unsigned)(data_port >> 8), (unsigned)(data_port & 0xff));
        ftp_mock_send(c, pasv);

        int ordered_ok = 0, data_fd = -1;
        for (;;) {
            fd_set rfds;
            FD_ZERO(&rfds);
            FD_SET(c, &rfds);
            FD_SET(data_listen, &rfds);
            int mx = c > data_listen ? c : data_listen;
            struct timeval tv = {5, 0};
            int s = select(mx + 1, &rfds, NULL, NULL, &tv);
            if (s <= 0) break;  /* timeout/error: ordered_ok stays 0 */
            /* Check the data listener first: if the connection is pending it
             * arrived before (or with) any RETR byte -- correct ordering. */
            if (FD_ISSET(data_listen, &rfds)) {
                data_fd = accept(data_listen, NULL, NULL);
                ordered_ok = 1;
                break;
            }
            if (FD_ISSET(c, &rfds)) break;  /* RETR before any data connection */
        }
        if (ordered_ok) {
            ftp_mock_read_line(c, line, sizeof line);  /* RETR */
            ftp_mock_send(c, "150 opening data\r\n");
            if (data_fd >= 0) {
                ftp_mock_send(data_fd, "X");  /* one byte so the client sees a stream */
                close(data_fd);
            }
            ftp_mock_send(c, "226 transfer complete\r\n");
        }
        if (data_fd >= 0) close(data_fd);
        close(data_listen);
        close(c);
        _exit(ordered_ok ? 0 : 1);
    }
    close(ctrl_listen);  /* parent doesn't accept */

    char url[64];
    snprintf(url, sizeof url, "ftp://127.0.0.1:%u/mock", (unsigned)ctrl_port);
    int fd = -1;
    void *ko = kopen(url, &fd);
    int fail = 0;
    if (ko == 0 || fd < 0) {
        fprintf(stderr,
                "FAIL: ftp_pasv_before_retr: kopen failed -- PASV-before-RETR "
                "ordering or the PASV-host (SSRF) guard regressed\n");
        fail = 1;
    } else {
        drain_to_eof(fd);
        close(fd);
        kclose(ko);
    }
    int status = 0;
    waitpid(server, &status, 0);
    if (!(WIFEXITED(status) && WEXITSTATUS(status) == 0)) {
        fprintf(stderr,
                "FAIL: ftp_pasv_before_retr: mock reported RETR before the data "
                "connection (reversed ordering)\n");
        fail = 1;
    }
    return fail;
}

/* A control reply that is truncated -- the peer closes after the status digits
 * but before the terminating CRLF -- must FAIL the handshake, not be parsed as a
 * valid reply. kftp_get_response reads a byte at a time; on EOF before a
 * complete line it must return failure rather than running strtol() over the
 * partial buffer (which would recover the leading status code from a truncated
 * reply). The final RETR response is the one gate where a parsed-but-truncated
 * code would otherwise be accepted (ftp_open keeps the data fd iff it reads
 * 150), so this mock drives a full handshake, opens the data connection, then
 * sends a truncated "150 opening" with NO CRLF and closes. A correct client
 * rejects it (kopen == NULL); the pre-fix code accepted 150 and returned the fd.
 * This runs unprivileged on loopback with no real network. */
static int check_ftp_truncated_reply(void)
{
    int ctrl_listen = socket(AF_INET, SOCK_STREAM, 0);
    if (ctrl_listen < 0) {
        fprintf(stderr, "FAIL: ftp_truncated_reply: socket() failed\n");
        return 1;
    }
    int one = 1;
    setsockopt(ctrl_listen, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);
    struct sockaddr_in addr;
    memset(&addr, 0, sizeof addr);
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = 0;  /* ephemeral */
    if (bind(ctrl_listen, (struct sockaddr *)&addr, sizeof addr) != 0 ||
        listen(ctrl_listen, 1) != 0) {
        fprintf(stderr, "FAIL: ftp_truncated_reply: bind/listen failed\n");
        close(ctrl_listen);
        return 1;
    }
    socklen_t alen = sizeof addr;
    if (getsockname(ctrl_listen, (struct sockaddr *)&addr, &alen) != 0) {
        fprintf(stderr, "FAIL: ftp_truncated_reply: getsockname failed\n");
        close(ctrl_listen);
        return 1;
    }
    unsigned short ctrl_port = ntohs(addr.sin_port);

    pid_t server = fork();
    if (server < 0) {
        fprintf(stderr, "FAIL: ftp_truncated_reply: fork() failed\n");
        close(ctrl_listen);
        return 1;
    }
    if (server == 0) {
        struct timeval to = {5, 0};
        setsockopt(ctrl_listen, SOL_SOCKET, SO_RCVTIMEO, &to, sizeof to);
        int c = accept(ctrl_listen, NULL, NULL);
        close(ctrl_listen);
        if (c < 0) _exit(2);
        setsockopt(c, SOL_SOCKET, SO_RCVTIMEO, &to, sizeof to);

        /* Real data listener on loopback (advertise its port in the 227). */
        int data_listen = socket(AF_INET, SOCK_STREAM, 0);
        if (data_listen < 0) { close(c); _exit(2); }
        setsockopt(data_listen, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);
        struct sockaddr_in da;
        memset(&da, 0, sizeof da);
        da.sin_family = AF_INET;
        da.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
        da.sin_port = 0;
        socklen_t dal = sizeof da;
        if (bind(data_listen, (struct sockaddr *)&da, sizeof da) != 0 ||
            getsockname(data_listen, (struct sockaddr *)&da, &dal) != 0 ||
            listen(data_listen, 1) != 0) {
            close(c);
            close(data_listen);
            _exit(2);
        }
        unsigned short data_port = ntohs(da.sin_port);
        /* Bound the data accept() too, matching every other wait in this TU:
         * a client that opened control but never the data socket must hit the
         * 5s budget, not wedge until the 60s watchdog. */
        setsockopt(data_listen, SOL_SOCKET, SO_RCVTIMEO, &to, sizeof to);

        char line[256];
        ftp_mock_send(c, "220 mock ready\r\n");
        ftp_mock_read_line(c, line, sizeof line);  /* USER */
        ftp_mock_send(c, "331 need password\r\n");
        ftp_mock_read_line(c, line, sizeof line);  /* PASS */
        ftp_mock_send(c, "230 logged in\r\n");
        ftp_mock_read_line(c, line, sizeof line);  /* TYPE */
        ftp_mock_send(c, "200 type ok\r\n");
        ftp_mock_read_line(c, line, sizeof line);  /* PASV */
        char pasv[128];
        snprintf(pasv, sizeof pasv,
                 "227 Entering Passive Mode (127,0,0,1,%u,%u)\r\n",
                 (unsigned)(data_port >> 8), (unsigned)(data_port & 0xff));
        ftp_mock_send(c, pasv);
        /* ftp_open connects the data socket before sending RETR, so accept the
         * data connection first, then consume RETR. */
        int data_fd = accept(data_listen, NULL, NULL);
        ftp_mock_read_line(c, line, sizeof line);  /* RETR */
        /* Truncated final reply: status digits but no CRLF, then close. */
        ftp_mock_send(c, "150 opening");
        if (data_fd >= 0) close(data_fd);
        close(data_listen);
        close(c);
        _exit(0);
    }
    close(ctrl_listen);  /* parent doesn't accept */

    char url[64];
    snprintf(url, sizeof url, "ftp://127.0.0.1:%u/mock", (unsigned)ctrl_port);
    int fd = -1;
    void *ko = kopen(url, &fd);
    int fail = 0;
    if (ko != 0) {
        fprintf(stderr,
                "FAIL: ftp_truncated_reply: kopen accepted a truncated (no-CRLF) "
                "control reply instead of failing the handshake\n");
        drain_to_eof(fd);
        close(fd);
        kclose(ko);
        fail = 1;
    }
    int status = 0;
    waitpid(server, &status, 0);
    return fail;
}

/* A launcher that ignores SIGCHLD passes that disposition through exec, and
 * then the kernel reaps an exited producer at once: kclose could not read its
 * status, and the exit-time group cleanup could signal a reused process group.
 * kopen must restore the default disposition before it forks a producer, so the
 * exact status still comes back and SIGCHLD is no longer ignored afterwards. */
static int check_sigchld_ignored(void)
{
    signal(SIGCHLD, SIG_IGN);
    int fail = check("<exit 3;", 3);
    struct sigaction sa;
    if (sigaction(SIGCHLD, NULL, &sa) != 0 || sa.sa_handler == SIG_IGN || (sa.sa_flags & SA_NOCLDWAIT)) {
        fprintf(stderr, "FAIL: SIGCHLD is still ignored after kopen of a `<cmd` producer\n");
        fail = 1;
    }
    signal(SIGCHLD, SIG_DFL);
    return fail;
}

/* This program's own path, for the cases that run it again in one of the modes
 * main() handles first. */
static const char *self_path;

/* Open this program as a producer that reports its SIGCHLD disposition, and
 * check the report. The name is looked up on PATH (see main) because a '/' in
 * the command would send it through /bin/sh, which may change the disposition. */
static int check_producer_sigchld(const char *label, const char *expect)
{
    const char *slash = strrchr(self_path, '/');
    const std::string spec = std::string("<") + (slash ? slash + 1 : self_path) + " --report-sigchld";
    int fd = -1;
    void *ko = kopen(spec.c_str(), &fd);
    if (ko == 0 || fd < 0) {
        fprintf(stderr, "FAIL: %s: kopen returned no handle\n", label);
        return 1;
    }
    std::string got;
    char buf[64];
    ssize_t n;
    while ((n = read(fd, buf, sizeof buf)) > 0) got.append(buf, (size_t)n);
    close(fd);
    const int rc = kclose(ko);
    if (rc != 0 || got != expect) {
        fprintf(stderr, "FAIL: %s: the producer reported SIGCHLD '%s' (status %d), expected '%s'\n",
                label, got.c_str(), rc, expect);
        return 1;
    }
    return 0;
}

/* The reset checked above is for this process only: a producer must start with
 * the disposition the launcher supplied, since one that relies on automatic
 * reaping of its own workers would otherwise collect zombies. The second
 * producer is opened after the reset has already happened. */
static int check_producer_keeps_sigchld(void)
{
    signal(SIGCHLD, SIG_IGN);
    int fail = check_producer_sigchld("ignored SIGCHLD, 1st producer", "ignored");
    fail += check_producer_sigchld("ignored SIGCHLD, 2nd producer", "ignored");
    signal(SIGCHLD, SIG_DFL);
    return fail;
}

/* Run this program again to open `spec`, and `spec2` unless it is NULL, read each
 * to EOF or for 64 KiB, and exit without kclose, as a fatal reader error does. A
 * new process, because kopen's exit handlers act only in the process that opened
 * the first producer. Returns 0 if it exited 0. */
static int exit_with_live_producers(const char *spec, const char *spec2)
{
    pid_t pid = fork();
    if (pid < 0) return 1;
    if (pid == 0) {
        /* A NULL spec2 ends the argument list early. */
        execlp(self_path, self_path, "--exit-with-live-producers", spec, spec2, (char *)NULL);
        _exit(127);
    }
    int st = 0;
    while (waitpid(pid, &st, 0) == -1 && errno == EINTR)
        ;
    return !(WIFEXITED(st) && WEXITSTATUS(st) == 0);
}

/* A run that exits without kclose must give a producer that has closed its
 * stdout the time kclose gives it: 100 ms to finish by itself, and 100 ms more
 * after SIGTERM. The 2nd producer writes to the file only at its end, 50 ms in,
 * so a cleanup that waits for or signals only the 1st fails too. A loaded host
 * can delay a producer past its window, or delay the kill of a cleanup that has
 * no window, so each case runs 8 times and must finish in 6. That tolerance is
 * for timing only: a run that does not exit 0 fails the case. */
static int check_exit_grace(void)
{
    static const struct { const char *label, *cmd1, *cmd2; } cases[] = {
        {"finishing by itself", "<exec >&-; true",
         "<exec >&-; sleep 0.05; echo done > \"$KOPEN_TEST_MARK\""},
        {"finishing on SIGTERM", "<exec >&-; exec sleep 15",
         "<trap 'sleep 0.05; echo done > \"$KOPEN_TEST_MARK\"; exit 0' TERM; exec >&-; sleep 15 & wait"},
    };
    int fail = 0;
    for (const auto &c : cases) {
        char mark[BWA_TEST_PATH_MAX];
        int mfd = bwa_test_mkstemp(mark, sizeof mark, "kopen_grace");
        if (mfd < 0) {
            fprintf(stderr, "FAIL: exit_grace: mkstemp failed\n");
            return fail + 1;
        }
        setenv("KOPEN_TEST_MARK", mark, 1);
        int finished = 0;
        bool broken = false;
        for (int i = 0; i < 8 && !broken; ++i) {
            if (ftruncate(mfd, 0) != 0) {
                fprintf(stderr, "FAIL: exit_grace (%s): ftruncate before run %d: %s\n", c.label, i + 1, strerror(errno));
                broken = true;
            } else if (exit_with_live_producers(c.cmd1, c.cmd2) != 0) {
                fprintf(stderr, "FAIL: exit_grace (%s): run %d did not exit 0\n", c.label, i + 1);
                broken = true;
            } else if (lseek(mfd, 0, SEEK_END) > 0) {
                ++finished;
            }
        }
        if (broken) {
            ++fail;
        } else if (finished < 6) {
            fprintf(stderr, "FAIL: exit_grace (%s): the producer finished in %d of 8 runs, killed first in the rest\n",
                    c.label, finished);
            ++fail;
        }
        close(mfd);
        unlink(mark);
    }
    unsetenv("KOPEN_TEST_MARK");
    return fail;
}

/* The window is bounded: soon after the run exits, nothing is left of a producer
 * that lingers and ignores SIGTERM (alone, or as the 2nd of two), of one blocked
 * on a full pipe, or of one that has exited itself but left a descendant. The
 * run's exit closes the full pipe, so that producer ignores SIGPIPE: only the
 * cleanup can end it early. Without the cleanup every case ends by itself after
 * 15 s, past the limit. A pipe whose write end only the producers and their
 * descendants hold reads EOF once they are dead, zombies or not. */
static int check_exit_bounded(void)
{
    static const struct { const char *label, *cmd1, *cmd2; } cases[] = {
        {"ignoring SIGTERM", "<trap '' TERM; exec >&-; exec sleep 15", NULL},
        {"two, ignoring SIGTERM", "<trap '' TERM; exec >&-; exec sleep 15", "<trap '' TERM; exec >&-; exec sleep 15"},
        {"still writing", "<trap '' PIPE; while echo ACGTACGTACGTACGT; do :; done 2>/dev/null; exec sleep 15", NULL},
        {"exited, descendant left", "<sleep 15 >/dev/null 2>&1 &", NULL},
    };
    int fail = 0;
    for (const auto &c : cases) {
        int life[2];
        if (pipe(life) != 0) {
            fprintf(stderr, "FAIL: exit_bounded: pipe() failed\n");
            return fail + 1;
        }
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        const int bad = exit_with_live_producers(c.cmd1, c.cmd2);
        close(life[1]);
        drain_to_eof(life[0]);
        close(life[0]);
        clock_gettime(CLOCK_MONOTONIC, &t1);
        const double sec = (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec);
        if (bad || sec > 10) {
            fprintf(stderr, "FAIL: exit_bounded (%s): %s after %.1f s\n", c.label,
                    bad ? "the run did not exit 0" : "the producer ended only", sec);
            ++fail;
        }
    }
    return fail;
}

/* An exit without kclose reports a producer that has already failed by itself,
 * by exit status or signal, and names it; it reports neither one that succeeded
 * nor one that the cleanup itself ended. */
static int check_exit_reports_failure(void)
{
    static const struct { const char *label, *cmd1, *cmd2, *want; } cases[] = {
        {"exit status", "<true", "<echo hi; exit 3", "ERROR: input command `<echo hi; exit 3' exited with status 3\n"},
        {"signal", "<kill -9 $$;", NULL, "ERROR: input command `<kill -9 $$;' was killed by signal 9\n"},
        {"success", "<echo hi;", NULL, ""},
        {"ended by the cleanup", "<exec >&-; exec sleep 15", NULL, ""},
    };
    int fail = 0;
    for (const auto &c : cases) {
        FILE *cap = tmpfile();
        const int saved = dup(STDERR_FILENO);
        if (cap == NULL || saved < 0) {
            fprintf(stderr, "FAIL: exit_reports_failure: cannot capture stderr\n");
            if (cap) fclose(cap);
            if (saved >= 0) close(saved);
            return fail + 1;
        }
        fflush(stderr);
        dup2(fileno(cap), STDERR_FILENO);
        const int bad = exit_with_live_producers(c.cmd1, c.cmd2);
        dup2(saved, STDERR_FILENO);
        close(saved);
        char got[1024];
        rewind(cap);
        got[fread(got, 1, sizeof got - 1, cap)] = 0;
        fclose(cap);
        if (bad || strcmp(got, c.want) != 0) {
            fprintf(stderr, "FAIL: exit_reports_failure (%s): %s, stderr '%s', expected '%s'\n", c.label,
                    bad ? "the run did not exit 0" : "exited 0", got, c.want);
            ++fail;
        }
    }
    return fail;
}

/* Watchdog: a hang in kclose or in the exit cleanup would otherwise wedge CI.
 * Fire well above the few seconds the whole test takes, and above the 15 s that
 * each case of check_exit_bounded takes to fail. */
static void on_alarm(int sig)
{
    (void)sig;
    static const char m[] = "FAIL: kopen_pipe_status_test timed out (kclose or exit-cleanup hang?)\n";
    ssize_t n = write(STDERR_FILENO, m, sizeof m - 1);
    (void)n;
    _exit(1);
}

int main(int argc, char *argv[])
{
    self_path = argv[0];
    if (argc == 2 && strcmp(argv[1], "--report-sigchld") == 0) {
        struct sigaction sa;
        if (sigaction(SIGCHLD, NULL, &sa) != 0) return 1;
        fputs(sa.sa_handler == SIG_IGN ? "ignored" : "default", stdout);
        return 0;
    }
    if ((argc == 3 || argc == 4) && strcmp(argv[1], "--exit-with-live-producers") == 0) {
        /* Reachable at exit, so that LeakSanitizer does not report the handles
         * this mode never closes; volatile, so that the stores are kept. */
        static void *volatile kept[2];
        for (int i = 0; i + 2 < argc; ++i) {
            int fd = -1;
            kept[i] = kopen(argv[i + 2], &fd);
            if (kept[i] == 0 || fd < 0) return 1;
            char buf[4096];
            ssize_t n;
            for (size_t got = 0; got < 65536 && (n = read(fd, buf, sizeof buf)) > 0; got += (size_t)n) { /* discard */ }
        }
        exit(0);
    }

    /* The cases below assume these defaults, which a launcher may have changed:
     * kopen passes an ignored SIGCHLD on to producers, and sh cannot trap a
     * SIGTERM that was ignored when it started. */
    signal(SIGCHLD, SIG_DFL);
    signal(SIGTERM, SIG_DFL);

    signal(SIGALRM, on_alarm);
    alarm(120);

    /* Let kopen's direct-exec branch find this program by name. */
    if (const char *slash = strrchr(self_path, '/')) {
        const char *path = getenv("PATH");
        setenv("PATH", (std::string(self_path, (size_t)(slash - self_path) + 1) + ":" + (path ? path : "")).c_str(), 1);
    }

    int fails = 0;

    /* Direct-execvp branch (need_shell == 0). */
    fails += check("<false", 1);                                  /* exits 1 */
    fails += check("<no_such_command_kopen_test_4242", 127);      /* exec fails -> _exit(127) */

    /* /bin/sh branch (need_shell == 1, triggered by ';'). Exact statuses, and
     * both output-emptiness polarities so stream-emptiness can't stand in for
     * exit status. */
    fails += check("<echo hi;", 0);        /* non-empty output, exit 0 */
    fails += check("<exit 0;", 0);         /* empty output, exit 0 */
    fails += check("<exit 3;", 3);         /* exact non-zero status propagated */
    fails += check("<kill -9 $$;", ANY_NONZERO);  /* dies by a signal we didn't send */

    /* Empty / whitespace-only command rejected before forking. */
    fails += check_empty_cmd_rejected("<");
    fails += check_empty_cmd_rejected("<   ");

    /* Producer closes its own stdout (reader sees EOF) then lingers: kclose must
     * terminate it and return promptly (rc 0 -- all output was delivered), not
     * block until the sleep ends. The watchdog catches a regression to a hang. */
    fails += check("<echo hi; exec 1>&-; sleep 30", 0);

    /* A backgrounded descendant must not outlive kclose (process-group
     * cleanup), and an oversized/unterminated HTTP header must be rejected
     * outright, not accepted with a truncated body. */
    fails += check_process_group_cleanup();
    fails += check_http_oversized_header();

    /* Before the cases that ignore SIGCHLD: from the first of them on, kopen
     * gives every producer that disposition. */
    fails += check_producer_sigchld("default SIGCHLD", "default");

    /* An inherited SIG_IGN for SIGCHLD must not let the kernel reap the
     * producer before kclose. */
    fails += check_sigchld_ignored();

    /* The producer itself still starts with the launcher's disposition. */
    fails += check_producer_keeps_sigchld();

    /* An exit without kclose gives a producer kclose's bounded time to finish,
     * and no more. */
    fails += check_exit_grace();
    fails += check_exit_bounded();
    fails += check_exit_reports_failure();

    /* FTP passive mode: the data connection is opened before RETR, and the
     * host advertised in the PASV reply is ignored in favor of the control
     * peer (FTP-bounce / SSRF guard). */
    fails += check_ftp_pasv_before_retr();

    /* A control reply truncated by an early peer close (status digits, no CRLF)
     * must fail the handshake, not be parsed as a valid reply. */
    fails += check_ftp_truncated_reply();

    alarm(0);
    if (fails) {
        fprintf(stderr, "kopen_pipe_status_test: %d failure(s)\n", fails);
        return 1;
    }
    printf("PASS: kopen_pipe_status_test\n");
    return 0;
}
