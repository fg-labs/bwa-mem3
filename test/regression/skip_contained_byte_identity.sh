#!/usr/bin/env bash
# test/regression/skip_contained_byte_identity.sh
#
# Regression: contained-seed extension skipping is ON by default, and it must be
# byte-identical to the reference extension path (`--keep-contained-ext`).
#
# The default two-wave skip defers a seed that is contained (same diagonal) in a
# longer in-chain seed past the main extension batch, then skips its banded-SW
# only when the post-extension containment purge predicate (PE18) confirms it
# against the container's REAL extended alnreg; a seed it does not confirm is
# extended in a second batch. The skip set is therefore a proven subset of the
# post-extension purge and the predicate is scoring-independent, so the default
# output is bit-for-bit the reference path's. This pins that contract in CI —
# the whole justification for making it the default rests on it.
#
# Also asserts the two contract properties the CLI change introduced:
#   - `--keep-contained-ext` opts out to the reference path (== default output).
#   - `--skip-contained-ext` is a deprecated accepted no-op (== default output),
#     and prints a deprecation notice to stderr.
#
# Ordering is contractually deterministic across thread counts, so every
# comparison runs at -t 1 and -t 4. Checked on a dup-rich and a low-dup PE
# fixture and on 2-3 kb SE reads with scattered errors
# (test/fixtures/make_long_reads.awk).
#
# The fixtures must really exercise both halves of the skip, or the byte-identity
# checks are vacuous for the half that never ran. With BWA3_CHAIN_STATS=1, every
# skip run (default and the deprecated flag) must report contained_deferred > 0
# and deferred == purged + extended, every --keep-contained-ext run must defer
# nothing, and over the run set both contained_purged (seeds whose SW was
# skipped) and contained_extended (seeds the guard sent to the second batch)
# must be > 0. The 150 bp PE fixtures purge every deferred seed; only the long
# reads, which mem_flt_chained_seeds rescores, reach the second batch.
# (--meth parity is validated separately on production bisulfite data; a meth CI
# A/B is tracked as a follow-up.)
#
# Fixtures are generated here, not committed (repo convention).
#
# Inputs (env vars):
#   BWA_MEM3                    — path to the bwa-mem3 binary under test
#   SKIP_CONTAINED_PHIX_FA      — phix reference FASTA
#   SKIP_CONTAINED_WORK_DIR     — private scratch directory for this script

set -euo pipefail
# This script pins the two-wave deferral, which the staged extension
# (test/regression/staged_ext_byte_identity.sh) replaces by default: run with it off.
export BWA3_EXT_STAGED=0
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 SKIP_CONTAINED_PHIX_FA SKIP_CONTAINED_WORK_DIR; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done

HERE="$(cd "$(dirname "$0")" && pwd)"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}
ok() { echo "PASS: $*"; }

W="$SKIP_CONTAINED_WORK_DIR"
mkdir -p "$W" || fail "create work directory"
cp "$SKIP_CONTAINED_PHIX_FA" "$W/phix.fa" || fail "copy reference"
"$BWA_MEM3" index "$W/phix.fa" > /dev/null 2>&1 || fail "index"

"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/dup" 600 8 \
    || fail "generate duplicate fixture" # dup-rich (4800 pairs)
"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/uniq" 4800 1 \
    || fail "generate unique fixture" # low-dup  (4800 pairs)
contig=$(awk '/^>/{print substr($1, 2); exit}' "$W/phix.fa")
awk -v NAME="$contig" -v SEED=7 -v NREADS=20 -v LMIN=2000 -v LMAX=3000 \
    -f "$HERE/../fixtures/make_long_reads.awk" "$W/phix.fa" > "$W/long.fq" \
    || fail "generate long-read fixture" # 20 SE reads, 2-3 kb

run() { # run <tag> <threads> <input: dup|uniq|long> [extra flags...]
    local tag=$1 t=$2 in=$3
    shift 3
    local -a reads
    if [[ $in == long ]]; then
        reads=("$W/long.fq")
    else
        reads=("$W/${in}_1.fq" "$W/${in}_2.fq")
    fi
    BWA3_CHAIN_STATS=1 "$BWA_MEM3" mem -t "$t" "$@" "$W/phix.fa" "${reads[@]}" \
        2> "$W/$tag.err" | grep -v '^@PG' > "$W/$tag.sam" \
        || fail "$tag: mem run failed"
    [[ -s "$W/$tag.sam" ]] || fail "$tag: empty output"
}
# counter <err-file> <name>  -> the value of contained_<name> on the [chain-stats] line
counter() {
    local v
    v=$(sed -n 's/.*contained_'"$2"'=\([0-9]*\).*/\1/p' "$1" | tail -n 1)
    [[ -n $v ]] || fail "$1: no contained_$2 counter on the [chain-stats] line"
    echo "$v"
}
# skip_counters <tag>  -> assert the skip ran on <tag>; sets d, pu, ex
# (globals, not a subshell, so the caller can accumulate the totals)
skip_counters() {
    d=$(counter "$W/$1.err" deferred)
    pu=$(counter "$W/$1.err" purged)
    ex=$(counter "$W/$1.err" extended)
    [[ $d -gt 0 ]] || fail "$1: no seed deferred -- fixture does not exercise the skip"
    [[ $((pu + ex)) -eq "$d" ]] || fail "$1: deferred=$d != purged=$pu + extended=$ex"
}

total_purged=0
total_extended=0
for t in 1 4; do
    for p in dup uniq long; do
        run "def_${p}_t${t}" "$t" "$p"                       # default: skip ON
        run "keep_${p}_t${t}" "$t" "$p" --keep-contained-ext # reference path
        run "dep_${p}_t${t}" "$t" "$p" --skip-contained-ext  # deprecated no-op

        cmp "$W/def_${p}_t${t}.sam" "$W/keep_${p}_t${t}.sam" \
            || fail "default(skip) != --keep-contained-ext ($p, -t $t)"
        cmp "$W/def_${p}_t${t}.sam" "$W/dep_${p}_t${t}.sam" \
            || fail "--skip-contained-ext (deprecated) != default ($p, -t $t)"
        skip_counters "dep_${p}_t${t}"
        skip_counters "def_${p}_t${t}"
        total_purged=$((total_purged + pu))
        total_extended=$((total_extended + ex))
        kd=$(counter "$W/keep_${p}_t${t}.err" deferred)
        [[ $kd -eq 0 ]] || fail "keep_${p}_t${t}: --keep-contained-ext deferred $kd seeds (skip not off)"
        ok "byte-identity default == --keep-contained-ext == --skip-contained-ext ($p, -t $t); deferred=$d purged=$pu extended=$ex"
    done
done

[[ $total_purged -gt 0 ]] || fail "no deferred seed was ever purged -- the skip saved nothing"
[[ $total_extended -gt 0 ]] || fail "no deferred seed was ever extended -- the second batch was never run"
ok "skip exercised by default: purged=$total_purged extended=$total_extended"

# The deprecated flag must announce itself (so users learn to migrate).
grep -q 'skip-contained-ext is deprecated' "$W/dep_dup_t1.err" \
    || fail "--skip-contained-ext did not print a deprecation notice"
ok "--skip-contained-ext prints a deprecation notice"

# Record-count sanity: every input pair produced >=2 alignment records.
# grep -vc returns 1 for a header-only SAM and >1 on a real read error; capture
# the status so header-only trips the count guard with a diagnostic while a
# genuine grep error still fails loud.
rc=0
n=$(grep -vc '^@' "$W/def_dup_t1.sam") || rc=$?
[[ "$rc" -gt 1 ]] && fail "def_dup_t1.sam: grep read error (status $rc)"
[[ "$n" -ge 9600 ]] || fail "record count $n < 9600"
ok "record count sanity ($n records)"
