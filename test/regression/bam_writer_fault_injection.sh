#!/usr/bin/env bash
# test/regression/bam_writer_fault_injection.sh
#
# Regression: bwa-mem3 syncs only compressed BAM output, and a failed write or
# sync still fails the run. BAM (--bam), --meth SAM and --meth BAM go through
# htslib, whose descriptor backend fdatasync()s on every flush; bwa-mem3 opens
# --bam=0 and --meth SAM output without that hook (src/hts_output.h), like its
# plain SAM output, bwa and bwa-mem2, and keeps it for --bam=1 and up, with or
# without --meth.
# A test-only LD_PRELOAD library (test/bam_writer_fault_shim.c, never linked
# into bwa-mem3) logs, and can fail, fdatasync() and fsync() on the output
# file, and logs setvbuf() on it. Each leg:
#
#   0. Control: the library's interposition is effective (dd conv=fdatasync
#      on the output is logged), so "no call logged" below is not vacuous.
#   1. No sync: --bam=0, --meth --bam=0 and --meth SAM, via -o and stdout, and
#      --bam=0 and --meth --bam=0 with a --bam-threads 4 pool (htslib's
#      multithreaded writer flushes every 512 blocks on its own thread), with
#      every sync set to fail: exit 0, output written, no sync call logged.
#      Synced: --bam=6 and --meth --bam=6 (multithreaded deflate: fdatasync
#      only) via -o log fdatasync and exit 0; with fdatasync set to fail (EIO)
#      they exit non-zero with the writer's error, naming the EIO (the
#      multithreaded writer syncs on its own thread).
#      The single-threaded writer's periodic sync (hts_periodic_sync.h):
#      --bam=6 --bam-threads 0 and --meth --bam=6 --bam-threads 0, on their own
#      input (below) whose output passes the 32 MiB sync interval, log at least
#      2 fdatasync (the periodic sync and close's), exactly 1 (close's) with
#      BWA_MEM3_BAM_PERIODIC_SYNC=0, and with fdatasync set to fail (EIO) fail
#      at the first, mid-run sync with the writer's write error, not close's.
#   1a. The SAM output buffer is applied: plain SAM via -o and stdout calls
#      setvbuf(_IOFBF) on the output once with 1 MiB, BWA_MEM3_OUT_BUFFER=4096
#      with 4096, =268435456 (the largest) with 268435456, and =0 not at all
#      (the C library's buffer).
#   2. -o /dev/full and stdout to /dev/full (ENOSPC on every write): exit
#      non-zero with the writer's error, for --bam=0, --bam=6, --meth --bam=0,
#      --meth SAM and plain SAM; plain SAM to stdout whose whole output is
#      still in its 1 MiB buffer, failing at the final flush; and plain SAM
#      -o /dev/full whose header (an 8 KiB -H @CO line) is larger than its
#      4096-byte buffer (BWA_MEM3_OUT_BUFFER=4096), failing at the header's
#      own write with an error that names /dev/full.
#   2a. Plain SAM to a line-buffered stdout (stdbuf -oL, BWA_MEM3_OUT_BUFFER=0)
#      capped by a 64 KiB RLIMIT_FSIZE with SIGXFSZ ignored, where glibc's
#      fwrite can return the full length and only set the stream's error flag:
#      exit non-zero with the writer's error.
#   3. A real ENOSPC on a regular file: a size-capped tmpfs (100 MiB), mounted
#      in a user namespace or, where unprivileged user namespaces are refused,
#      with passwordless sudo: --bam=0, --meth SAM and plain SAM (failing on a
#      write during the run), and plain SAM whose whole output is still in its
#      1 MiB buffer on a 256 KiB tmpfs (failing as the file is closed). SKIP:
#      where neither can mount it.
#
# The reads are generated here: exact 250 bp substrings of phiX, ~165 MB of
# --bam=0 output, more than the tmpfs cap; and, for the periodic-sync legs,
# 360,000 more whose qualities come from 4,096 pseudo-random strings, so they
# deflate poorly (~80 MB at --bam=6, ~97 MB under --meth).
#
# A SKIP: line is reported and never counts as a pass of the check it skips;
# with FAULT_INJECTION_REQUIRED=1 (CI) every skip is a failure instead.
#
# Inputs:
#   BWA_MEM3 — path to bwa-mem3 binary (dynamically linked against libc, so
#              LD_PRELOAD can interpose; an ineffective injection fails)
#   FIXTURES — directory containing phix.fa (default: test/fixtures)
#   CC       — C compiler for the injection library (default: cc)
#   FAULT_INJECTION_REQUIRED — 1: a check that cannot run here fails instead
#              of reporting SKIP: (default 0)
#   FAULT_INJECTION_FSIZE — 0 skips (SKIP:) the RLIMIT_FSIZE leg (2a), whose
#              cap would also truncate a gcov-instrumented binary's counter
#              files, written at exit (default 1)
# Linux only (LD_PRELOAD, /dev/full); elsewhere the script reports SKIP:.
set -euo pipefail

trap 'status=$?; echo "FAIL: unexpected setup/check error at line $LINENO (exit $status)" >&2; exit "$status"' ERR

if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
if [[ "$(uname -s)" != Linux ]]; then
    if [[ "${FAULT_INJECTION_REQUIRED:-0}" == 1 ]]; then
        echo "FAIL: output sync/fault injection needs Linux (LD_PRELOAD, /dev/full); FAULT_INJECTION_REQUIRED=1"
        exit 1
    fi
    echo "SKIP: output sync/fault injection needs Linux (LD_PRELOAD, /dev/full)"
    exit 0
fi
FIXTURES="${FIXTURES:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../fixtures" && pwd)}"
src_ref="$FIXTURES/phix.fa"
shim_src="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/bam_writer_fault_shim.c"
[[ -x "$BWA_MEM3" ]] || {
    echo "FAIL: binary not executable: $BWA_MEM3" >&2
    exit 1
}
[[ -s "$src_ref" ]] || {
    echo "FAIL: phix.fa missing: $src_ref" >&2
    exit 1
}
if ! command -v "${CC:-cc}" > /dev/null 2>&1; then
    echo "FAIL: C compiler unavailable: ${CC:-cc}" >&2
    exit 1
fi

# The default-buffer and enabled-sync legs check the defaults, so a caller's
# BWA_MEM3_OUT_BUFFER or BWA_MEM3_BAM_PERIODIC_SYNC must not reach them; the legs
# that test a value set it themselves.
unset BWA_MEM3_OUT_BUFFER BWA_MEM3_BAM_PERIODIC_SYNC

w="$(mktemp -d)"
finished=0
cap_mounted=0 # a tmpfs mounted with sudo on $w/cap (section 3)
cleanup() {
    local status=$?
    if [[ "$finished" -eq 0 ]]; then
        [[ "$status" -ne 0 ]] || status=1
        echo "FAIL: output sync/fault injection did not reach its final verdict (exit $status)" >&2
    fi
    if [[ "$cap_mounted" -eq 1 ]]; then sudo -n umount "$w/cap" || true; fi
    rm -rf "$w" || true
    exit "$status"
}
trap cleanup EXIT

rc=0
"${CC:-cc}" -shared -fPIC -O2 -o "$w/shim.so" "$shim_src" -ldl > "$w/cc.log" 2>&1 || rc=$?
if [[ "$rc" -ne 0 ]]; then
    echo "FAIL: compiling the injection library (exit $rc)"
    cat "$w/cc.log"
    exit 1
fi

ref="$w/phix.fa"
cp "$src_ref" "$ref"
rc=0
"$BWA_MEM3" index --meth "$ref" > "$w/index.log" 2>&1 || rc=$?
if [[ "$rc" -ne 0 ]]; then
    echo "FAIL: index --meth phix.fa (exit $rc)"
    cat "$w/index.log"
    exit 1
fi

# 360,000 exact 250 bp reads at pseudo-random phiX offsets (~90 Mbases).
awk -v n=360000 -v len=250 '
    !/^>/ { g = g $0 }
    END {
        q = ""
        for (i = 0; i < len; i++) q = q "I"
        span = length(g) - len + 1
        x = 12345
        for (i = 1; i <= n; i++) {
            x = (x * 1103515245 + 12345) % 2147483648
            printf "@r%d\n%s\n+\n%s\n", i, substr(g, 1 + x % span, len), q
        }
    }' "$ref" > "$w/reads.fq"

# The periodic-sync legs' reads: 360,000 more, each with one of 4,096
# pseudo-random quality strings, so the output deflates poorly and passes the
# 32 MiB sync interval (the reads above give ~16 MB at --bam=6). A 32-bit LCG,
# whose products stay exact in awk's doubles.
awk -v n=360000 -v len=250 -v pool=4096 '
    !/^>/ { g = g $0 }
    END {
        x = 54321
        for (k = 0; k < pool; k++) {
            q = ""
            for (i = 0; i < len; i++) {
                x = (x * 69069 + 1) % 4294967296
                q = q sprintf("%c", 35 + int(x / 65536) % 40)
            }
            Q[k] = q
        }
        span = length(g) - len + 1
        for (i = 1; i <= n; i++) {
            x = (x * 69069 + 1) % 4294967296
            printf "@s%d\n%s\n+\n%s\n", i, substr(g, 1 + int(x / 256) % span, len), Q[int(x / 65536) % pool]
        }
    }' "$ref" > "$w/reads_serial.fq"

fails=0
skips=0
fail() {
    echo "FAIL: $*"
    fails=$((fails + 1))
}
skip() {
    if [[ "${FAULT_INJECTION_REQUIRED:-0}" == 1 ]]; then
        fail "$* (FAULT_INJECTION_REQUIRED=1: this check must run)"
        return
    fi
    echo "SKIP: $*"
    skips=$((skips + 1))
}
show() { # $1 = stderr file
    echo "      bwa-mem3 exit status $rc; stderr tail:"
    tail -n 5 "$1" | sed 's/^/        /'
}

out="$w/out.bam"
log="$w/calls.log"
threads=4
reads="$w/reads.fq" # the input inject() aligns
# Run mem under the injection library with the output at $out (or stdout to
# $out with -s), logging the output's sync calls to $log. Sets rc.
#   $1 = "o" (-o $out) or "s" (stdout to $out); rest = env assignments, then
#   "--", then extra mem arguments.
inject() {
    local where="$1"
    shift
    local envs=()
    while [[ $# -gt 0 && "$1" != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    rm -f "$out" "$log"
    rc=0
    if [[ "$where" == o ]]; then
        env LD_PRELOAD="$w/shim.so" BWA_FI_TARGET=out.bam BWA_FI_LOG="$log" ${envs[@]+"${envs[@]}"} \
            timeout 600 "$BWA_MEM3" mem -t "$threads" "$@" -o "$out" "$ref" "$reads" \
            > /dev/null 2> "$w/err" || rc=$?
    else
        env LD_PRELOAD="$w/shim.so" BWA_FI_TARGET=out.bam BWA_FI_LOG="$log" ${envs[@]+"${envs[@]}"} \
            timeout 600 "$BWA_MEM3" mem -t "$threads" "$@" "$ref" "$reads" \
            > "$out" 2> "$w/err" || rc=$?
    fi
    touch "$log"
}
# Log line count: "sync <rc> <errno>".
syncs() { grep -c '^sync ' "$log" || true; }

# Expect a failed run whose stderr names the failure.
expect_failure() { # $1 = label, $2 = stderr pattern (ERE)
    if [[ "$rc" -eq 0 ]]; then
        fail "$1: exited 0"
    elif [[ "$rc" -eq 124 ]]; then
        fail "$1: timed out"
    elif [[ "$rc" -gt 128 ]]; then
        fail "$1: killed by signal $((rc - 128))"
        show "$w/err"
    elif ! grep -Eq "$2" "$w/err"; then
        fail "$1: exit $rc but stderr does not match /$2/"
        show "$w/err"
    else
        echo "  ok: $1 (exit $rc)"
    fi
}

# --- 0. control: the interposition is effective ----------------------------------
rm -f "$out" "$log"
env LD_PRELOAD="$w/shim.so" BWA_FI_TARGET=out.bam BWA_FI_LOG="$log" \
    dd if=/dev/zero of="$out" bs=4096 count=1 conv=fdatasync 2> /dev/null
touch "$log"
if [[ "$(syncs)" -lt 1 ]]; then
    fail "control: dd conv=fdatasync on the output was not logged (LD_PRELOAD ineffective?)"
    finished=1
    exit 1
fi
echo "  ok: control: the library logs a sync on the output"

# --- 1. no sync on any output ----------------------------------------------------
no_sync() { # $1 = label, $2 = "o" or "s", rest = mem arguments
    local label="$1" where="$2"
    shift 2
    inject "$where" BWA_FI_SYNC_FAIL=EIO -- "$@"
    if [[ "$rc" -ne 0 ]]; then
        fail "$label: exited $rc"
        show "$w/err"
    elif [[ ! -s "$out" ]]; then
        fail "$label: output is empty"
    elif [[ "$(syncs)" -ne 0 ]]; then
        fail "$label: the output was synced"
        sed 's/^/        /' "$log" | tail -n 5
    else
        echo "  ok: $label: never synced ($(wc -c < "$out" | tr -d ' ') bytes)"
    fi
}
no_sync "--bam=0 -o" o --bam=0
base_bytes=$(wc -c < "$out" | tr -d ' ')
no_sync "--bam=0 stdout" s --bam=0
no_sync "--meth --bam=0 -o" o --meth --bam=0
no_sync "--meth SAM -o" o --meth
no_sync "--meth SAM stdout" s --meth
# htslib's multithreaded writer hflush()es every 512 blocks on its own thread:
# at --bam=0 its backend has no flush hook either.
no_sync "--bam=0 --bam-threads 4 -o" o --bam=0 --bam-threads 4
no_sync "--meth --bam=0 --bam-threads 4 -o" o --meth --bam=0 --bam-threads 4

# The multithreaded writer, which syncs on its own thread.
synced() { # $1 = label, rest = mem arguments
    local label="$1"
    shift
    inject o -- "$@"
    if [[ "$rc" -ne 0 ]]; then
        fail "$label: exited $rc"
        show "$w/err"
    elif [[ "$(syncs)" -lt 1 ]]; then
        fail "$label: expected the close's fdatasync"
        sed 's/^/        /' "$log" | tail -n 5
    else
        echo "  ok: $label: synced ($(syncs) fdatasync)"
    fi
    inject o BWA_FI_SYNC_FAIL=EIO -- "$@"
    # The multithreaded writer syncs on its own thread: its error must still be
    # reported with the errno it hit, not the reporting thread's.
    local pat="failed to write BAM record|close returned non-zero|failed to open BAM writer"
    pat="($pat|failed to (open or )?write).*Input/output error"
    expect_failure "$label, EIO from fdatasync" "$pat"
}
synced "--bam=6 -o" --bam=6
synced "--meth --bam=6 -o" --meth --bam=6

# The single-threaded writer (--bam-threads 0) syncs every 32 MiB of output as
# it writes (hts_periodic_sync) and once more at close. Its own reads, whose
# output passes the interval: at least 2 syncs, exactly 1 (close's) with the
# periodic sync turned off, and a failed periodic sync must fail the run on the
# spot, with the write error (`werr`), not at close.
serial_synced() { # $1 = label, $2 = the writer's write error (ERE), rest = mem arguments
    local label="$1" werr="$2" n first
    shift 2
    inject o -- "$@" --bam-threads 0
    n=$(syncs)
    if [[ "$rc" -ne 0 ]]; then
        fail "$label: exited $rc"
        show "$w/err"
    elif [[ "$n" -lt 2 ]]; then
        fail "$label: $n fdatasync, expected the periodic sync's and close's (>= 2; output $(wc -c < "$out" | tr -d ' ') bytes)"
    else
        echo "  ok: $label: synced ($n fdatasync, $(wc -c < "$out" | tr -d ' ') bytes)"
    fi
    inject o BWA_MEM3_BAM_PERIODIC_SYNC=0 -- "$@" --bam-threads 0
    n=$(syncs)
    if [[ "$rc" -ne 0 ]]; then
        fail "$label, BWA_MEM3_BAM_PERIODIC_SYNC=0: exited $rc"
        show "$w/err"
    elif [[ "$n" -ne 1 ]]; then
        fail "$label, BWA_MEM3_BAM_PERIODIC_SYNC=0: $n fdatasync, expected only close's"
    else
        echo "  ok: $label, BWA_MEM3_BAM_PERIODIC_SYNC=0: close's fdatasync only"
    fi
    inject o BWA_FI_SYNC_FAIL=EIO -- "$@" --bam-threads 0
    first=$(head -n 1 "$log")
    if [[ "$first" != "sync -1 5" ]]; then
        fail "$label, EIO: the first sync logged was '${first:-none}', expected the failed 'sync -1 5'"
    fi
    expect_failure "$label, EIO from the periodic sync" "$werr.*Input/output error"
}
reads="$w/reads_serial.fq"
serial_synced "--bam=6 --bam-threads 0 -o" "failed to write BAM record" --bam=6
serial_synced "--meth --bam=6 --bam-threads 0 -o" "failed to write the --meth output" --meth --bam=6
reads="$w/reads.fq"

# --- 1a. the SAM output buffer is applied ------------------------------------------
head -n 4000 "$w/reads.fq" > "$w/reads_small.fq"
reads="$w/reads_small.fq"
# $1 = label, $2 = "o" or "s", $3 = the expected setvbuf log line ("" for none),
# rest = env assignments
out_buffer() {
    local label="$1" where="$2" want="$3"
    shift 3
    inject "$where" "$@" --
    local got
    got=$(grep '^setvbuf ' "$log" || true)
    if [[ "$rc" -ne 0 ]]; then
        fail "$label: exited $rc"
        show "$w/err"
    elif [[ ! -s "$out" ]]; then
        fail "$label: output is empty"
    elif [[ "$got" != "$want" ]]; then
        fail "$label: setvbuf on the output was '${got:-none}', expected '${want:-none}'"
    else
        echo "  ok: $label: ${want:-no setvbuf}"
    fi
}
# _IOFBF is 0 in glibc; the trailing 0 is setvbuf's return value.
out_buffer "SAM -o, default buffer" o "setvbuf 0 1048576 0"
out_buffer "SAM stdout, default buffer" s "setvbuf 0 1048576 0"
out_buffer "SAM -o, BWA_MEM3_OUT_BUFFER=4096" o "setvbuf 0 4096 0" BWA_MEM3_OUT_BUFFER=4096
out_buffer "SAM -o, BWA_MEM3_OUT_BUFFER=268435456" o "setvbuf 0 268435456 0" BWA_MEM3_OUT_BUFFER=268435456
out_buffer "SAM -o, BWA_MEM3_OUT_BUFFER=0" o "" BWA_MEM3_OUT_BUFFER=0
reads="$w/reads.fq"

# --- 2. ENOSPC on a non-file output ------------------------------------------------
full() { # $1 = label, $2 = stderr pattern, rest = mem arguments
    local label="$1" pat="$2"
    shift 2
    rc=0
    timeout 600 "$BWA_MEM3" mem -t "$threads" "$@" -o /dev/full "$ref" "$w/reads.fq" \
        > /dev/null 2> "$w/err" || rc=$?
    expect_failure "$label -o /dev/full" "$pat"
    rc=0
    timeout 600 "$BWA_MEM3" mem -t "$threads" "$@" "$ref" "$w/reads.fq" \
        > /dev/full 2> "$w/err" || rc=$?
    expect_failure "$label stdout to /dev/full" "$pat"
}
if [[ -w /dev/full ]]; then
    bam_err="(failed to write BAM record|close returned non-zero|failed to open BAM writer).*No space left"
    meth_err="failed to (open or )?write.*No space left"
    full "--bam=0" "$bam_err" --bam=0
    full "--bam=6" "$bam_err" --bam=6
    full "--meth --bam=0" "$meth_err" --meth --bam=0
    full "--meth SAM" "$meth_err" --meth
    full "SAM" "failed to (write SAM output|close the output file|write the output).*No space left"
    # Plain SAM to stdout whose whole output (1,000 reads, ~0.6 MB) is still in
    # its 1 MiB buffer: nothing is written before the final flush, which fails.
    rc=0
    timeout 600 "$BWA_MEM3" mem -t "$threads" "$ref" "$w/reads_small.fq" \
        > /dev/full 2> "$w/err" || rc=$?
    expect_failure "SAM stdout to /dev/full, small output, at the final flush" \
        'failed to write the output \(stdout\).*No space left'
    # A header larger than the output buffer reaches /dev/full at its own
    # write, before any record: that error names the output too.
    big_co="@CO"$'\t'"$(head -c 8192 /dev/zero | tr '\0' x)"
    rc=0
    BWA_MEM3_OUT_BUFFER=4096 timeout 600 "$BWA_MEM3" mem -t "$threads" -H "$big_co" \
        -o /dev/full "$ref" "$w/reads_small.fq" > /dev/null 2> "$w/err" || rc=$?
    expect_failure "SAM -o /dev/full, header larger than the output buffer" \
        "bwa_print_sam_hdr2\] failed to write SAM output '/dev/full': No space left"
else
    skip "/dev/full is not writable"
fi

# --- 2a. a write error that only sets the stream's error flag ---------------------
# glibc's line-buffered fwrite can return the full length while its flush fails
# (EFBIG past RLIMIT_FSIZE), leaving only the stream's error flag set; the later
# flush and close then succeed. Plain SAM to a line-buffered stdout (stdbuf -oL,
# BWA_MEM3_OUT_BUFFER=0 keeps that buffer) capped at 64 KiB, with SIGXFSZ
# ignored, must still exit non-zero with a write error rather than leave a
# truncated file behind an exit 0.
if [[ "${FAULT_INJECTION_FSIZE:-1}" == 0 ]]; then
    skip "line-buffered SAM past RLIMIT_FSIZE: FAULT_INJECTION_FSIZE=0 (a gcov-instrumented binary writes its counters at exit, past the cap)"
elif command -v stdbuf > /dev/null 2>&1; then
    rc=0
    (
        trap '' XFSZ
        ulimit -f 64
        BWA_MEM3_OUT_BUFFER=0 exec timeout 600 stdbuf -oL "$BWA_MEM3" mem -t "$threads" "$ref" "$w/reads_small.fq"
    ) > "$w/fsize.sam" 2> "$w/err" || rc=$?
    expect_failure "SAM stdout, line-buffered, past a 64 KiB RLIMIT_FSIZE" \
        "failed to (write SAM output '-'|write the output \(stdout\))"
else
    skip "line-buffered SAM past RLIMIT_FSIZE: stdbuf is not installed"
fi

# --- 3. a real ENOSPC on a regular file ------------------------------------------
cap_mib=100
# Can this user mount a tmpfs in a new user and mount namespace?
userns_tmpfs() {
    command -v unshare > /dev/null 2>&1 || return 1
    # shellcheck disable=SC2016 # expanded by the inner sh
    unshare --user --map-root-user --mount \
        sh -c 'mount -t tmpfs -o size=1m tmpfs "$1"' sh "$w" > /dev/null 2>&1
}
# How the capped tmpfs is mounted: in a user namespace, or, where those are
# refused (e.g. an AppArmor-restricted runner), with passwordless sudo, owned by
# this user so bwa-mem3 runs unprivileged on it either way.
tmpfs_how=none
if userns_tmpfs; then
    tmpfs_how=userns
elif command -v sudo > /dev/null 2>&1 && sudo -n true > /dev/null 2>&1; then
    tmpfs_how=sudo
fi
# The tmpfs is $cap_size (default ${cap_mib}m) and the reads $cap_reads (default
# reads.fq).
capped() { # $1 = label, $2 = stderr pattern, rest = mem arguments
    local label="$1" pat="$2" size="${cap_size:-${cap_mib}m}"
    shift 2
    rm -rf "$w/cap"
    mkdir "$w/cap"
    rc=0
    if [[ "$tmpfs_how" == userns ]]; then
        # shellcheck disable=SC2016 # expanded by the inner sh
        unshare --user --map-root-user --mount sh -c \
            'mount -t tmpfs -o "size=$1" tmpfs "$2" && shift 2 && exec "$@"' sh "$size" "$w/cap" \
            timeout 600 "$BWA_MEM3" mem -t "$threads" "$@" -o "$w/cap/out" "$ref" "${cap_reads:-$w/reads.fq}" \
            > /dev/null 2> "$w/err" || rc=$?
    else
        if ! sudo -n mount -t tmpfs -o "size=$size,uid=$(id -u),gid=$(id -g),mode=0700" tmpfs "$w/cap"; then
            fail "ENOSPC on a size-capped tmpfs, $label: sudo mount failed"
            return
        fi
        cap_mounted=1
        timeout 600 "$BWA_MEM3" mem -t "$threads" "$@" -o "$w/cap/out" "$ref" "${cap_reads:-$w/reads.fq}" \
            > /dev/null 2> "$w/err" || rc=$?
        sudo -n umount "$w/cap"
        cap_mounted=0
    fi
    expect_failure "ENOSPC on a size-capped tmpfs ($tmpfs_how), $label" "$pat"
}
if [[ "$base_bytes" -le $(((cap_mib + 8) * 1048576)) ]]; then
    fail "tmpfs ENOSPC: --bam=0 output ($base_bytes bytes) does not exceed the ${cap_mib} MiB cap"
elif [[ "$tmpfs_how" == none ]]; then
    skip "tmpfs ENOSPC: cannot mount a tmpfs here (no unprivileged user namespace, no passwordless sudo)"
else
    capped "--bam=0" "(failed to write BAM record|close returned non-zero).*No space left" --bam=0
    capped "--meth SAM" "failed to (write|write or close) the --meth output.*No space left" --meth
    # Plain SAM: a large output fails on a write during the run; a small one, all
    # of it still in the 1 MiB output buffer (1,000 reads, ~0.6 MB, on a 256 KiB
    # tmpfs), only as the file is closed.
    capped "SAM" "failed to write SAM output.*No space left"
    cap_size=256k cap_reads="$w/reads_small.fq" \
        capped "SAM, small output, at close" "failed to close the output file.*No space left"
fi

finished=1
if [[ "$fails" -ne 0 ]]; then
    echo "FAIL: output sync/fault injection ($fails failure(s), $skips skipped)"
    exit 1
fi
if [[ "$skips" -ne 0 ]]; then
    echo "SKIP: output sync/fault injection: $skips check(s) did not run (see SKIP: above) and are not counted as passed"
    echo "PASS: output sync/fault injection, the checks that ran"
else
    echo "PASS: only compressed BAM output is synced; write and sync errors on BAM and --meth output fail the run"
fi
