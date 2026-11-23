#!/usr/bin/env bash
# test/regression/bsw_small_narrow_identity.sh
#
# Regression: at the AVX-512BW tier, sending small banded-extension calls to the
# AVX2 kernel (BWA3_BSW_SMALL_NARROW=1, src/bsw_small_narrow.h) and running every
# call on the AVX-512BW kernel (BWA3_BSW_SMALL_NARROW=0) produce identical SAM.
# The default depends on the CPU (on for AMD family 0x19, off elsewhere), so a
# runner executes only its own side unless both are forced; this forces both on
# every runner whose dispatcher picks avx512bw.
#
# One fixture sliced from phix: 97 bp pairs, each read with a 3 bp deletion so
# it reaches banded SW. Each run arms BWAMEM3_DUMP_PAIRS, which records every
# extension pair with the width it was routed to (8 or 16), and runs both
# widths: as is (8-bit calls; asserted: the dump has 8-bit pairs) and with
# BWAMEM3_DISABLE_BSW8=1 (every pair on the 16-bit kernels; asserted: the dump
# has 16-bit pairs and no 8-bit ones). Each runs at the default -K and at -K 1,
# at -t 1 and -t 4, and the log's batch lines are checked: at the default -K
# the whole fixture is one batch (asserted), so each call carries thousands of
# pairs, far past the routing bounds of 64 8-bit / 32 16-bit pairs, and stays
# on the AVX-512BW kernel; at -K 1 every batch holds one read pair (asserted),
# whose few extension pairs (4 per pair here) put every call under the bounds,
# on the AVX2 kernel. @PG is excluded (its CL: records argv).
#
# Guarded against a vacuous pass: the knob is read only by the AVX-512BW
# extension factory, so a run with an invalid value must print the
# "ignoring BWA3_BSW_SMALL_NARROW" warning (the factory consulted it), and the
# 0 and 1 runs must print none (both values were accepted). On a host whose
# tier is not avx512bw (AVX2-only x86, arm64) the forced legs cannot run: the
# script checks that the knob is inert there (no warning for an invalid value)
# and reports the forced legs SKIP:, unless BSW_NARROW_REQUIRE_TIER=avx512bw is
# set (a runner known to have AVX-512BW), which turns that SKIP into a FAIL.
#
# Inputs:
#   BWA_MEM3             — path to the bwa-mem3 binary under test
#   BSW_NARROW_PHIX_FA   — the committed test/fixtures/phix.fa
#   BSW_NARROW_WORK_DIR  — scratch directory (created); each run works in its
#                          own mktemp -d subdirectory, removed on exit
#   BSW_NARROW_REQUIRE_TIER — optional; avx512bw makes a host without that tier
#                          a FAIL instead of a SKIP
set -euo pipefail
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 BSW_NARROW_PHIX_FA BSW_NARROW_WORK_DIR; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done
HERE="$(cd "$(dirname "$0")" && pwd)"
# shellcheck source=test/framework/simd_tiers.sh
source "$HERE/../framework/simd_tiers.sh"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}
mkdir -p "$BSW_NARROW_WORK_DIR" || fail "create work directory"
W="$(mktemp -d "$BSW_NARROW_WORK_DIR/run.XXXXXX")" || fail "create run directory"
trap 'rm -rf "$W"' EXIT
cp "$BSW_NARROW_PHIX_FA" "$W/phix.fa" || fail "copy reference"
"$BWA_MEM3" index "$W/phix.fa" > /dev/null 2>&1 || fail "index"

# 97 bp pairs, 2400 of them.
npairs=2400
"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/r97" "$npairs" 1 \
    || fail "generate 97 bp fixture"

simd_detect_tier "$BWA_MEM3" || fail "could not read the dispatcher's SIMD tier"
tier="$SIMD_HOST_TIER"

# probe <tag> <value>: one small run with the knob at <value>; its stderr in $W/<tag>.err.
probe() {
    BWA3_BSW_SMALL_NARROW="$2" "$BWA_MEM3" mem -t 1 "$W/phix.fa" "$W/r97_1.fq" "$W/r97_2.fq" \
        > /dev/null 2> "$W/$1.err" || fail "$1: mem run failed"
}
warn='ignoring BWA3_BSW_SMALL_NARROW'
probe probe_bad x
if [[ $tier != avx512bw ]]; then
    if [[ ${BSW_NARROW_REQUIRE_TIER:-} == avx512bw ]]; then
        fail "BSW_NARROW_REQUIRE_TIER=avx512bw, but the dispatcher tier is $tier"
    fi
    if grep -q "$warn" "$W/probe_bad.err"; then
        fail "the dispatcher tier is $tier, yet BWA3_BSW_SMALL_NARROW was read (it gates only the AVX-512BW extension factory)"
    fi
    echo "PASS: BWA3_BSW_SMALL_NARROW is inert at the $tier tier (an invalid value is not read)"
    echo "SKIP: forced BWA3_BSW_SMALL_NARROW=0 vs 1 legs: the dispatcher tier is $tier, not avx512bw"
    exit 0
fi
grep -q "$warn=x (expected 0 or 1)" "$W/probe_bad.err" \
    || fail "BWA3_BSW_SMALL_NARROW=x printed no warning at the avx512bw tier: the extension factory did not read the knob"

# run <tag> <value> <threads> <route> [mem options...]: <route> is 8 (as is) or
# 16 (BWAMEM3_DISABLE_BSW8=1); the extension pairs land in $W/<tag>.pairs.
run() {
    local tag=$1 val=$2 t=$3 route=$4 dis=0
    shift 4
    [[ $route == 16 ]] && dis=1
    BWA3_BSW_SMALL_NARROW="$val" BWAMEM3_DISABLE_BSW8="$dis" BWAMEM3_DUMP_PAIRS="$W/$tag.pairs" \
        "$BWA_MEM3" mem -t "$t" "$@" "$W/phix.fa" "$W/r97_1.fq" "$W/r97_2.fq" \
        2> "$W/$tag.err" | grep -v '^@PG' > "$W/$tag.sam" || fail "$tag: mem run failed"
    [[ "$(grep -cv '^@' "$W/$tag.sam" || true)" -gt 0 ]] || fail "$tag: no alignment records"
    if grep -q "$warn" "$W/$tag.err"; then
        fail "$tag: BWA3_BSW_SMALL_NARROW=$val was not accepted: $(grep "$warn" "$W/$tag.err" | head -1)"
    fi
}
# pairs <tag> <width>: the extension pairs the run routed to <width> (column 5).
pairs() {
    awk -F '\t' -v w="$2" 'NR > 1 && $5 == w { n++ } END { print n + 0 }' "$W/$1.pairs"
}
# check_route <tag> <route>: the run made <route>-bit calls, and no 8-bit ones on the 16-bit route.
check_route() {
    local n8 n16
    n8=$(pairs "$1" 8)
    n16=$(pairs "$1" 16)
    if [[ $2 == 8 ]]; then
        [[ $n8 -gt 0 ]] || fail "$1: no extension pair took the 8-bit kernels"
    else
        [[ $n16 -gt 0 ]] || fail "$1: no extension pair took the 16-bit kernels"
        [[ $n8 -eq 0 ]] || fail "$1: $n8 extension pairs took the 8-bit kernels under BWAMEM3_DISABLE_BSW8=1"
    fi
}
# check_batches <tag> <k>: one batch at the default -K, one read pair per batch at -K 1.
check_batches() {
    local nb
    nb=$(grep -c 'read [0-9]* sequences' "$W/$1.err" || true)
    if [[ $2 == default ]]; then
        [[ $nb -eq 1 ]] || fail "$1: expected the fixture in one batch, got $nb"
    else
        [[ $nb -eq $npairs ]] || fail "$1: expected $npairs one-pair batches at -K 1, got $nb"
        [[ "$(grep -c 'read 2 sequences' "$W/$1.err" || true)" -eq $npairs ]] \
            || fail "$1: a -K 1 batch held more than one read pair"
    fi
}
for route in 8 16; do
    for k in default small; do
        kopt=()
        [[ $k == small ]] && kopt=(-K 1)
        for t in 1 4; do
            id="r${route}_${k}_t${t}"
            run "${id}_off" 0 "$t" "$route" ${kopt[@]+"${kopt[@]}"}
            run "${id}_on" 1 "$t" "$route" ${kopt[@]+"${kopt[@]}"}
            for side in off on; do
                check_route "${id}_$side" "$route"
                check_batches "${id}_$side" "$k"
            done
            if ! cmp -s "$W/${id}_off.sam" "$W/${id}_on.sam"; then
                echo "FAIL: BWA3_BSW_SMALL_NARROW=1 differs from =0 ($route-bit calls, $k -K, -t $t):" >&2
                diff "$W/${id}_off.sam" "$W/${id}_on.sam" | head -20 >&2 || true
                exit 1
            fi
            echo "PASS: BWA3_BSW_SMALL_NARROW=0 == 1 ($route-bit calls: $(pairs "${id}_on" "$route") pairs, $k -K, -t $t, $(grep -cv '^@' "$W/${id}_on.sam" || true) records)"
        done
    done
done
