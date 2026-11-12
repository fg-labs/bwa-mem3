#!/usr/bin/env bash
# test/regression/host_floor_enforce.sh
#
# Asserts that bwa-mem3 refuses cleanly (exit 2, clear stderr) when the
# host doesn't meet the build's SIMD floor. Uses the BWAMEM3_TESTING_HOST_TIER
# injection hook (only present in builds compiled with -DBWAMEM3_TESTING).
#
# Scenarios:
#   1. 'bwa-mem3 mem ref r1.fq r2.fq' with a below-floor injected tier must
#      exit 2 with a stderr message containing the [E::bwamem3] precheck
#      header AND a "detected: <tier>" clause naming the injected tier.
#   2. 'bwa-mem3 version' with the same injection must exit 0 and emit
#      the [W::bwa-mem3] warning line on stderr (warnings always go to
#      stderr regardless of the version banner's stdout stream).
#   3. 'bwa-mem3 mem -h N ...' must ALSO exit 2: for mem, -h is the XA-hits
#      option (an INT), not a help alias, so it must not bypass the precheck.
#   3b. 'bwa-mem3 aln -h' must exit 2 as well: aln has no -h option (its help
#      is --help), so -h is not a help alias there either.
#   4. On a host that MEETS the floor, a BWAMEM3_FORCE_TIER downgrade to a
#      sub-AVX2 x86 tier (sse41/sse42/avx) must make 'bwa-mem3 mem' exit 2:
#      those tiers have no batched mate-rescue kswv kernel (getScores8/16 are
#      exit() stubs), so the run would otherwise abort mid-alignment.
#   5. The same forced sub-AVX2 tier must NOT block 'bwa-mem3 version' (it
#      never invokes the kernels), so introspection stays available: exit 0,
#      banner reports the forced tier.
#   6. On an AVX2 x86 host, BWAMEM3_TESTING_NO_SCALAR_EXT=1 (the host reports
#      AVX2 but not BMI1/BMI2/LZCNT/MOVBE/POPCNT, as a VM may) must make
#      'bwa-mem3 mem' exit 2 with the dedicated refusal (AVX2 present, the
#      extensions hidden, expose the host CPU's flags), not the generic
#      below-avx2 text; 'bwa-mem3 version' must exit 0 and warn why.
#
# Inputs:
#   BWA_MEM3_TESTING — path to a binary built with `make TESTING_BUILD=1`
#   INJECTED_TIER    — tier name to inject (e.g. "sse41" for an avx2 build)
#   PARITY_FA        — pre-indexed reference fasta (any will do — precheck
#                      fires before the file is opened)

set -euo pipefail

# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
if [[ -z ${BWA_MEM3_TESTING:-} ]]; then
    echo "FAIL: BWA_MEM3_TESTING must be set (a TESTING_BUILD=1 binary)" >&2
    exit 1
fi
if [[ -z ${INJECTED_TIER:-} ]]; then
    echo "FAIL: INJECTED_TIER must be set (e.g. 'sse41')" >&2
    exit 1
fi
if [[ -z ${PARITY_FA:-} ]]; then
    echo "FAIL: PARITY_FA must be set" >&2
    exit 1
fi

OUT_DIR="$(mktemp -d -t bwamem3-enforce-XXXXXX)"
trap 'rm -rf "$OUT_DIR"' EXIT

# --- Scenario 1: bwa-mem3 mem refuses ---
rc=0
BWAMEM3_TESTING_HOST_TIER="$INJECTED_TIER" \
    "$BWA_MEM3_TESTING" mem "$PARITY_FA" /dev/null /dev/null \
    > "$OUT_DIR/mem.stdout" 2> "$OUT_DIR/mem.stderr" || rc=$?

if [[ $rc -ne 2 ]]; then
    echo "FAIL: bwa-mem3 mem exited $rc (expected 2)" >&2
    cat "$OUT_DIR/mem.stderr" >&2
    exit 1
fi

# Match the precheck error header rather than just the tier name. The bare
# tier name also appears in the unrelated "Executing in <tier> mode!!"
# banner that main.cpp prints to stderr — without anchoring on the
# [E::bwamem3] header, a regression that silently disabled the precheck
# would still pass the test by matching the banner.
if ! grep -q '\[E::bwamem3\]' "$OUT_DIR/mem.stderr"; then
    echo "FAIL: stderr does not contain the [E::bwamem3] precheck error header" >&2
    cat "$OUT_DIR/mem.stderr" >&2
    exit 1
fi

if ! grep -qE "detected:[[:space:]]*$INJECTED_TIER" "$OUT_DIR/mem.stderr"; then
    echo "FAIL: stderr does not name the injected host tier in the 'detected:' clause" >&2
    cat "$OUT_DIR/mem.stderr" >&2
    exit 1
fi

if ! grep -q 'BASELINE_ARCH' "$OUT_DIR/mem.stderr"; then
    echo "FAIL: stderr does not mention BASELINE_ARCH remediation" >&2
    cat "$OUT_DIR/mem.stderr" >&2
    exit 1
fi

# --- Scenario 2: bwa-mem3 version warns but exits 0 ---
rc=0
BWAMEM3_TESTING_HOST_TIER="$INJECTED_TIER" \
    "$BWA_MEM3_TESTING" version > "$OUT_DIR/version.stdout" 2> "$OUT_DIR/version.stderr" || rc=$?

if [[ $rc -ne 0 ]]; then
    echo "FAIL: bwa-mem3 version exited $rc (expected 0)" >&2
    cat "$OUT_DIR/version.stdout" "$OUT_DIR/version.stderr" >&2
    exit 1
fi

# Warnings go to stderr by [W::*] convention; the version banner's
# floor/runtime lines go to stdout. CI scripts that grep '^SIMD' on
# stdout must not see the warning.
if ! grep -qE '\[W::bwa-mem3\]' "$OUT_DIR/version.stderr"; then
    echo "FAIL: version stderr does not include [W::bwa-mem3] warning line" >&2
    cat "$OUT_DIR/version.stderr" >&2
    exit 1
fi

if grep -qE '\[W::bwa-mem3\]' "$OUT_DIR/version.stdout"; then
    echo "FAIL: warning leaked to stdout (must go to stderr only)" >&2
    cat "$OUT_DIR/version.stdout" >&2
    exit 1
fi

# --- Scenario 3: 'mem -h N' still runs the precheck (must exit 2) ---
# For `mem`, -h is the XA-hits option (takes an INT), NOT a help alias, so it
# must not bypass the host-floor precheck the way `mem --help` / `index -h` do.
rc=0
BWAMEM3_TESTING_HOST_TIER="$INJECTED_TIER" \
    "$BWA_MEM3_TESTING" mem -h 5 "$PARITY_FA" /dev/null /dev/null \
    > "$OUT_DIR/memh.stdout" 2> "$OUT_DIR/memh.stderr" || rc=$?

if [[ $rc -ne 2 ]]; then
    echo "FAIL: bwa-mem3 mem -h 5 exited $rc (expected 2 — -h must not bypass the precheck)" >&2
    cat "$OUT_DIR/memh.stderr" >&2
    exit 1
fi
if ! grep -q '\[E::bwamem3\]' "$OUT_DIR/memh.stderr"; then
    echo "FAIL: 'mem -h 5' stderr lacks the [E::bwamem3] precheck header (precheck skipped?)" >&2
    cat "$OUT_DIR/memh.stderr" >&2
    exit 1
fi

# --- Scenario 3b: 'aln -h' still runs the precheck (must exit 2) ---
rc=0
BWAMEM3_TESTING_HOST_TIER="$INJECTED_TIER" \
    "$BWA_MEM3_TESTING" aln -h "$PARITY_FA" /dev/null \
    > "$OUT_DIR/alnh.stdout" 2> "$OUT_DIR/alnh.stderr" || rc=$?

if [[ $rc -ne 2 ]]; then
    echo "FAIL: bwa-mem3 aln -h exited $rc (expected 2 — aln has no -h, so it must not bypass the precheck)" >&2
    cat "$OUT_DIR/alnh.stderr" >&2
    exit 1
fi
if ! grep -q '\[E::bwamem3\]' "$OUT_DIR/alnh.stderr"; then
    echo "FAIL: 'aln -h' stderr lacks the [E::bwamem3] precheck header (precheck skipped?)" >&2
    cat "$OUT_DIR/alnh.stderr" >&2
    exit 1
fi

# Scenarios 4 and 5 exercise the forced-sub-AVX2 guard, which is x86-only (the
# sse41/sse42/avx tiers and the guard itself are compiled only on x86; on arm64
# BWAMEM3_FORCE_TIER to an x86 tier is ignored and there is nothing to refuse).
force_tier_msg=""
case "$(uname -m)" in
    x86_64 | i386 | i686 | amd64)
        # --- Scenario 4: forced sub-AVX2 tier on a floor-meeting host refuses mem ---
        # Inject the top x86 tier so the host clears any x86 build floor (avx2 or
        # avx512bw), then force a sub-AVX2 tier. The host-floor precheck passes, but
        # the forced tier has no batched mate-rescue kernel, so mem must refuse.
        FORCED_SUB_AVX2="sse41"
        rc=0
        BWAMEM3_TESTING_HOST_TIER="avx512bw" BWAMEM3_FORCE_TIER="$FORCED_SUB_AVX2" \
            "$BWA_MEM3_TESTING" mem "$PARITY_FA" /dev/null /dev/null \
            > "$OUT_DIR/force.stdout" 2> "$OUT_DIR/force.stderr" || rc=$?

        if [[ $rc -ne 2 ]]; then
            echo "FAIL: forced $FORCED_SUB_AVX2 on a floor-meeting host: mem exited $rc (expected 2)" >&2
            cat "$OUT_DIR/force.stderr" >&2
            exit 1
        fi
        # Must be the FORCE_TIER refusal, not the host-floor refusal (both exit 2).
        if ! grep -q 'no batched mate-rescue kernel' "$OUT_DIR/force.stderr"; then
            echo "FAIL: mem refusal did not cite the missing batched mate-rescue kernel" >&2
            cat "$OUT_DIR/force.stderr" >&2
            exit 1
        fi
        if ! grep -qE "BWAMEM3_FORCE_TIER=$FORCED_SUB_AVX2" "$OUT_DIR/force.stderr"; then
            echo "FAIL: mem refusal did not name the forced tier" >&2
            cat "$OUT_DIR/force.stderr" >&2
            exit 1
        fi

        # --- Scenario 5: forced sub-AVX2 tier does NOT block version ---
        rc=0
        BWAMEM3_TESTING_HOST_TIER="avx512bw" BWAMEM3_FORCE_TIER="$FORCED_SUB_AVX2" \
            "$BWA_MEM3_TESTING" version \
            > "$OUT_DIR/forceversion.stdout" 2> "$OUT_DIR/forceversion.stderr" || rc=$?

        if [[ $rc -ne 0 ]]; then
            echo "FAIL: version with forced $FORCED_SUB_AVX2 exited $rc (expected 0 — version must not refuse)" >&2
            cat "$OUT_DIR/forceversion.stdout" "$OUT_DIR/forceversion.stderr" >&2
            exit 1
        fi
        if ! grep -qE "SIMD runtime: $FORCED_SUB_AVX2 " "$OUT_DIR/forceversion.stdout"; then
            echo "FAIL: version banner did not report the forced $FORCED_SUB_AVX2 runtime tier" >&2
            cat "$OUT_DIR/forceversion.stdout" >&2
            exit 1
        fi
        force_tier_msg="; a forced sub-AVX2 tier refuses mem but not version"

        # --- Scenario 6: AVX2 without the scalar extensions refuses mem ---
        # Needs a real AVX2 host (the hook masks the extensions, not AVX2).
        if grep -qw avx2 /proc/cpuinfo 2> /dev/null; then
            rc=0
            BWAMEM3_TESTING_NO_SCALAR_EXT=1 \
                "$BWA_MEM3_TESTING" mem "$PARITY_FA" /dev/null /dev/null \
                > "$OUT_DIR/noext.stdout" 2> "$OUT_DIR/noext.stderr" || rc=$?
            if [[ $rc -ne 2 ]]; then
                echo "FAIL: AVX2 host without BMI1/BMI2/LZCNT/MOVBE/POPCNT: mem exited $rc (expected 2)" >&2
                cat "$OUT_DIR/noext.stderr" >&2
                exit 1
            fi
            if ! grep -q 'reports AVX2 but hides at least one of BMI1, BMI2, LZCNT, MOVBE and POPCNT' "$OUT_DIR/noext.stderr"; then
                echo "FAIL: the refusal did not say AVX2 is present and name the hidden scalar extensions" >&2
                cat "$OUT_DIR/noext.stderr" >&2
                exit 1
            fi
            if ! grep -q "expose the host CPU's flags to the guest" "$OUT_DIR/noext.stderr"; then
                echo "FAIL: the refusal did not give the remedy (expose the host CPU's flags)" >&2
                cat "$OUT_DIR/noext.stderr" >&2
                exit 1
            fi
            # The generic below-avx2 text would call the host "avx" and unsupported.
            if grep -qE 'cannot run bwa-mem3|detected: avx\)' "$OUT_DIR/noext.stderr"; then
                echo "FAIL: the refusal still prints the generic below-avx2 text" >&2
                cat "$OUT_DIR/noext.stderr" >&2
                exit 1
            fi
            # version stays usable on such a host and says why mem will refuse.
            rc=0
            BWAMEM3_TESTING_NO_SCALAR_EXT=1 "$BWA_MEM3_TESTING" version \
                > "$OUT_DIR/noext-version.stdout" 2> "$OUT_DIR/noext-version.stderr" || rc=$?
            if [[ $rc -ne 0 ]] || ! grep -q 'reports AVX2 but hides at least one of BMI1' "$OUT_DIR/noext-version.stderr"; then
                echo "FAIL: version on an AVX2 host without the scalar extensions: exit $rc, or no explaining warning" >&2
                cat "$OUT_DIR/noext-version.stdout" "$OUT_DIR/noext-version.stderr" >&2
                exit 1
            fi
            force_tier_msg="$force_tier_msg; AVX2 without BMI1/BMI2/LZCNT/MOVBE/POPCNT refuses mem with the expose-the-flags remedy, version explains it"
        else
            echo "SKIP: scenario 6 needs an AVX2 host"
        fi
        ;;
    *)
        echo "SKIP: forced-sub-AVX2 scenarios are x86-only (arch $(uname -m))"
        ;;
esac

echo "PASS: bwa-mem3 mem (and 'mem -h N', 'aln -h') exits 2 on an injected too-old host${force_tier_msg}; bwa-mem3 version warns"
