#!/usr/bin/env bash
# test/regression/bam_writer_fault_injection.sh
#
# Regression: a write or sync failure of --bam output fails the run.
#
# The single-threaded BGZF writer (--bam=0, or --bam-threads 0) fdatasync()s
# its output every 32 MiB (the periodic sync) and bgzf_close() ends with
# fdatasync(); the multithreaded writer fdatasync()s on its own thread. A
# test-only LD_PRELOAD library (test/bam_writer_fault_shim.c, never linked into
# bwa-mem3) logs and fails fdatasync() and fsync() on the output file only.
# Each leg:
#
#   1. Baseline (-o, --bam=0): exit 0, and the output's last sync call is
#      close's fdatasync.
#   2. EIO from fdatasync: exit non-zero with the writer's error, from the
#      periodic sync (--bam=0) and from close's (--bam=0 with the periodic sync
#      off, BWA_MEM3_BAM_PERIODIC_SYNC=0), and under --meth --bam=0 ("failed
#      to write the --meth output"). The same with the multithreaded writer
#      (--bam=1, default pool).
#   3. -o /dev/full and stdout to /dev/full (ENOSPC on a non-file output):
#      exit non-zero.
#   4. A real ENOSPC on a regular file: a size-capped tmpfs (100 MiB) mounted
#      in a user namespace. SKIP: where unprivileged user namespaces are not
#      available.
#   5. --meth SAM text (-o and stdout) is never synced, like plain SAM: exit 0
#      with no fdatasync or fsync call on the output, even with every sync set
#      to fail. Its write errors still fail the run: -o /dev/full and stdout to
#      /dev/full exit non-zero.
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
# Linux only (LD_PRELOAD, /dev/full); elsewhere the script reports SKIP:.
set -euo pipefail

trap 'status=$?; echo "FAIL: unexpected setup/check error at line $LINENO (exit $status)" >&2; exit "$status"' ERR

if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
if [[ "$(uname -s)" != Linux ]]; then
    echo "SKIP: BAM writer fault injection needs Linux (LD_PRELOAD, /dev/full)"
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

w="$(mktemp -d)"
finished=0
cap_mounted=0 # a tmpfs mounted with sudo on $w/cap (section 3)
cleanup() {
    local status=$?
    if [[ "$finished" -eq 0 ]]; then
        [[ "$status" -ne 0 ]] || status=1
        echo "FAIL: BAM writer fault injection did not reach its final verdict (exit $status)" >&2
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
        env LD_PRELOAD="$w/shim.so" BWA_FI_TARGET=out.bam BWA_FI_LOG="$log" "${envs[@]}" \
            timeout 600 "$BWA_MEM3" mem -t "$threads" "$@" -o "$out" "$ref" "$w/reads.fq" \
            > /dev/null 2> "$w/err" || rc=$?
    else
        env LD_PRELOAD="$w/shim.so" BWA_FI_TARGET=out.bam BWA_FI_LOG="$log" "${envs[@]}" \
            timeout 600 "$BWA_MEM3" mem -t "$threads" "$@" "$ref" "$w/reads.fq" \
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

# --- 1. baseline ---------------------------------------------------------------
inject o -- --bam=0
if [[ "$rc" -ne 0 ]]; then
    fail "baseline --bam=0 -o exited $rc"
    show "$w/err"
    finished=1
    exit 1
fi
base_bytes=$(wc -c < "$out" | tr -d ' ')
if [[ "$(syncs)" -lt 1 ]]; then
    fail "baseline: no fdatasync logged on the output ($base_bytes bytes; is the" \
        "LD_PRELOAD interposition effective?)"
    finished=1
    exit 1
fi
if [[ "$(tail -n 1 "$log")" != "sync 0 0" ]]; then
    fail "baseline: the output's last sync call is not close's fdatasync"
    sed 's/^/        /' "$log" | tail -n 5
else
    echo "  ok: baseline: $(syncs) fdatasync calls, the last at close ($base_bytes bytes)"
fi

# --- 2. sync errors are fatal --------------------------------------------------
inject o BWA_FI_SYNC_FAIL=EIO -- --bam=0
expect_failure "EIO from the periodic fdatasync" "failed to write BAM record|close returned non-zero"
inject o BWA_FI_SYNC_FAIL=EIO -- --meth --bam=0
expect_failure "EIO from fdatasync under --meth" "failed to (write|write or close) the --meth output"
inject o BWA_FI_SYNC_FAIL=EIO BWA_MEM3_BAM_PERIODIC_SYNC=0 -- --bam=0
expect_failure "EIO from close's fdatasync" "close returned non-zero"
if [[ "$(tail -n 1 "$log")" != "sync -1 5" ]]; then
    fail "EIO from close's fdatasync: the output's last call was not the failed sync"
fi
inject o BWA_FI_SYNC_FAIL=EIO -- --bam=1
expect_failure "EIO from fdatasync, multithreaded writer" \
    "failed to write BAM record|close returned non-zero"
if [[ "$(syncs)" -lt 1 ]]; then
    fail "multithreaded writer: expected an fdatasync on the output"
fi

# --- 3. ENOSPC on a non-file output --------------------------------------------
if [[ -w /dev/full ]]; then
    rc=0
    timeout 600 "$BWA_MEM3" mem -t "$threads" --bam=0 -o /dev/full "$ref" "$w/reads.fq" \
        > /dev/null 2> "$w/err" || rc=$?
    expect_failure "-o /dev/full" "failed to write BAM record|close returned non-zero"
    rc=0
    timeout 600 "$BWA_MEM3" mem -t "$threads" --bam=0 "$ref" "$w/reads.fq" \
        > /dev/full 2> "$w/err" || rc=$?
    expect_failure "stdout to /dev/full" "failed to write BAM record|close returned non-zero"
else
    skip "/dev/full is not writable"
fi

# --- 4. a real ENOSPC on a regular file ----------------------------------------
cap_mib=100
# Can this user mount a tmpfs in a new user and mount namespace?
userns_tmpfs() {
    command -v unshare > /dev/null 2>&1 || return 1
    # shellcheck disable=SC2016 # expanded by the inner sh
    unshare --user --map-root-user --mount \
        sh -c 'mount -t tmpfs -o size=1m tmpfs "$1"' sh "$w" > /dev/null 2>&1
}
if [[ "$base_bytes" -le $(((cap_mib + 8) * 1048576)) ]]; then
    fail "tmpfs ENOSPC: baseline output ($base_bytes bytes) does not exceed the ${cap_mib} MiB cap"
elif ! userns_tmpfs; then
    skip "tmpfs ENOSPC: cannot mount a tmpfs in a user namespace here"
else
    mkdir "$w/cap"
    rc=0
    # shellcheck disable=SC2016 # expanded by the inner sh
    unshare --user --map-root-user --mount sh -c \
        'mount -t tmpfs -o "size=$1m" tmpfs "$2" && shift 2 && exec "$@"' sh "$cap_mib" "$w/cap" \
        timeout 600 "$BWA_MEM3" mem -t "$threads" --bam=0 -o "$w/cap/out.bam" "$ref" "$w/reads.fq" \
        > /dev/null 2> "$w/err" || rc=$?
    expect_failure "ENOSPC on a size-capped tmpfs" "failed to write BAM record|close returned non-zero"
fi

# --- 5. --meth SAM text: no forced sync, write errors still fatal ---------------
for where in o s; do
    inject "$where" BWA_FI_SYNC_FAIL=EIO -- --meth
    if [[ "$rc" -ne 0 ]]; then
        fail "--meth SAM ($where): exited $rc"
        show "$w/err"
    elif [[ ! -s "$out" ]] || ! grep -q '^r1' "$out"; then
        fail "--meth SAM ($where): output is empty or has no records"
    elif [[ "$(syncs)" -ne 0 ]]; then
        fail "--meth SAM ($where): the output was synced"
        sed 's/^/        /' "$log" | tail -n 5
    else
        echo "  ok: --meth SAM ($where): never synced"
    fi
done
if [[ -w /dev/full ]]; then
    rc=0
    timeout 600 "$BWA_MEM3" mem -t "$threads" --meth -o /dev/full "$ref" "$w/reads.fq" \
        > /dev/null 2> "$w/err" || rc=$?
    expect_failure "--meth SAM -o /dev/full" "failed to (open or )?write.*No space left"
    rc=0
    timeout 600 "$BWA_MEM3" mem -t "$threads" --meth "$ref" "$w/reads.fq" \
        > /dev/full 2> "$w/err" || rc=$?
    expect_failure "--meth SAM stdout to /dev/full" "failed to (open or )?write.*No space left"
else
    skip "--meth SAM: /dev/full is not writable"
fi

finished=1
if [[ "$fails" -ne 0 ]]; then
    echo "FAIL: BAM writer fault injection ($fails failure(s), $skips skipped)"
    exit 1
fi
if [[ "$skips" -ne 0 ]]; then
    echo "PASS: BAM writer fault injection ($skips check(s) skipped; see SKIP: above)"
else
    echo "PASS: --bam write and sync failures fail the run; --meth SAM is never synced and its write errors fail the run"
fi
