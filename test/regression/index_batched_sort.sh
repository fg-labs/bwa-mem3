#!/usr/bin/env bash
# `index` sorts the suffixes of a large reference in batches (src/blockbwt.c)
# instead of building a suffix array. The files must be byte-identical either
# way. BWA_INDEX_SA_BLOCK sets the batch size, which forces the batched sort on
# these small references; 0 forces the suffix array.
#
# The references stress what the sort depends on: repeats deeper than the
# difference cover period, runs of N (replaced by a sequence of period 2^19),
# one-base and short-period text, and lengths around the 32- and 64-row words.
#
# `index` uses one thread per 16 Mbases at most, so one here whatever -t is: the
# sort and its writer run in parallel in test/unit/test_blockbwt.cpp.
#
# Environment: BWA_MEM3 is required (the binary under test). No staged inputs.
set -euo pipefail

fail() {
    echo "FAIL: $*" >&2
    exit 1
}
[[ -n ${BWA_MEM3:-} ]] || fail "BWA_MEM3 must be set"
bin=$(command -v "$BWA_MEM3") || fail "BWA_MEM3=$BWA_MEM3 is not executable"
[[ $bin == /* ]] || bin="$PWD/$bin"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"

awk 'BEGIN {
    srand(7); split("A C G T", b, " ")
    unit = rnd(512); tail = rnd(3000)
    out("random", rnd(50001))
    out("repeat", tail rep(unit, 60) rnd(777) rep(unit, 41) substr(unit, 1, 100))
    out("n_runs", rnd(4000) rep("N", 1300000) rnd(900) rep("N", 600000) rnd(5000))
    out("poly", rep("A", 20000)); out("dinuc", rep("AT", 9000))
    out("len1", "G"); out("len31", rnd(31)); out("len32", rnd(32))
    out("len63", rnd(63)); out("len64", rnd(64))
}
function rnd(n, s, i) { s = ""; for (i = 0; i < n; i++) s = s b[int(rand() * 4) + 1]; return s }
function rep(u, n, s) { s = ""; while (n > 0) { if (n % 2) s = s u; u = u u; n = int(n / 2) } return s }
function out(name, s) { printf(">c\n%s\n", s) > (name ".fa"); close(name ".fa") }'

# A malformed batch size is refused, never read as another one ("10M" as 10).
mkdir refused
for block in 10M abc "" -5 99999999999999999999; do
    for flag in "-u 3" "--meth"; do
        read -r -a flags <<< "$flag"
        rc=0
        BWA_INDEX_SA_BLOCK=$block "$bin" index -t 1 "${flags[@]}" -p refused/ref len64.fa > refused.log 2>&1 || rc=$?
        [[ $rc -eq 1 ]] || fail "BWA_INDEX_SA_BLOCK='$block' $flag: exited $rc, expected 1"
        grep -qF "ERROR: invalid BWA_INDEX_SA_BLOCK='$block'" refused.log || fail "BWA_INDEX_SA_BLOCK='$block' $flag: no error"
        [[ -z $(ls -A refused) ]] || fail "BWA_INDEX_SA_BLOCK='$block' $flag: files left behind"
    done
done

# A refusal names a denser -u if that raised the requirement: the batched sort holds
# the samples, but a suffix array costs the same at any rate.
for leg in "3001 1M 1" "0 512K 0"; do
    read -r block budget want <<< "$leg"
    rc=0
    BWA_INDEX_SA_BLOCK=$block "$bin" index -t 1 -u 0 --max-memory "$budget" -p refused/ref random.fa > refused.log 2>&1 || rc=$?
    [[ $rc -eq 3 ]] || fail "batch $block -u 0 --max-memory $budget: exited $rc, expected 3"
    n_note=$(grep -c -- '-u 0 raises the requirement: it is .* at the default -u 3' refused.log || true)
    [[ $n_note == "$want" ]] || fail "batch $block -u 0: $n_note notes about -u, expected $want"
done

# The batched sort of a plain index needs no scratch directory.
mkdir no_scratch
BWA_INDEX_SA_BLOCK=3001 "$bin" index -t 1 --tmp-dir "$work/missing" -p no_scratch/ref random.fa > no_scratch.log 2>&1 \
    || fail "the batched sort used --tmp-dir"

# $1 = batch size, $2 = output directory, $3 = reference, rest = flags
build() {
    local block=$1 dir=$2 ref=$3
    shift 3
    mkdir "$dir"
    BWA_INDEX_SA_BLOCK=$block "$bin" index -t 1 "$@" -p "$dir/ref" "$ref.fa" > "$dir.log" 2>&1 || {
        cat "$dir.log" >&2
        fail "index $ref $* (batch $block) failed"
    }
}

n=0
for ref in random repeat n_runs poly dinuc len1 len31 len32 len63 len64; do
    for flag in "-u 3 --emit-unpacked-ref" "-u 0" "--meth"; do
        read -r -a flags <<< "$flag"
        n_index=1 # each index built logs one batched sort
        [[ $flag == --meth ]] && n_index=2
        build 0 sa "$ref" "${flags[@]}"
        [[ -s sa/ref.bwt.2bit.64 ]] || fail "$ref $flag: no reference index"
        [[ $flag != *--emit-unpacked-ref || -s sa/ref.0123 ]] || fail "$ref $flag: no .0123"
        if grep -q 'batches:' sa.log; then fail "$ref $flag: batch 0 did not build a suffix array"; fi
        for block in 3001 10000000; do
            # 3001 makes one pass over the text per batch: too slow for the long reference
            [[ $ref == n_runs && $block == 3001 ]] && block=500000
            build "$block" batched "$ref" "${flags[@]}"
            [[ $(grep -c 'batches:' batched.log) == "$n_index" ]] || fail "$ref $flag: batch $block did not use the batched sort"
            diff -r sa batched || fail "$ref $flag: batch $block changed the index"
            rm -r batched batched.log
            n=$((n + 1))
        done
        rm -r sa sa.log
    done
done
echo "PASS: index_batched_sort ($n builds byte-identical to the suffix-array build)"
