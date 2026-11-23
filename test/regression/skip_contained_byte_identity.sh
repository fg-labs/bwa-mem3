#!/usr/bin/env bash
# test/regression/skip_contained_byte_identity.sh
#
# Regression: contained-seed extension skipping is ON by default, and it must be
# byte-identical to the reference extension path (`--keep-contained-ext`).
#
# Two skips are pinned, each in its own pass over every comparison below:
#   - staged (the default): a seed on the diagonal of an earlier seed of its
#     chain (on a read longer than 151 bp, such as the 2-3 kb reads below,
#     every seed but its chain's first) is held back from the main extension
#     batch; Pass 3, the post-extension containment purge, runs unchanged and
#     discards most held-back seeds unextended; once it is about to keep one,
#     the read's remaining held-back seeds are extended in one second batch
#     first. A seed is skipped only when the purge's own test discards it, so
#     the output is the reference path's by construction.
#   - two-wave (BWA3_EXT_STAGED=0, the deferral the staged extension replaced):
#     a seed contained (same diagonal) in a longer in-chain seed is deferred past
#     the main batch, and its banded-SW skipped only when the purge predicate
#     (PE18) confirms it against the container's REAL extended alnreg; a seed it
#     does not confirm is extended in a second batch.
# Either way the default output must be bit-for-bit the reference path's. This
# pins that contract in CI -- the whole justification for making it the default
# rests on it. test/regression/staged_ext_byte_identity.sh adds the staged
# extension's own switches (BWA3_EXT_WAVES, BWA3_EXT_WIDE_MINLEN,
# BWA3_P3_FORCE_FALLBACK), --compat and --meth legs on the same fixtures, and a
# drifting-deletion fixture.
#
# Also asserts the two contract properties the CLI change introduced:
#   - `--keep-contained-ext` opts out to the reference path (== default output).
#   - `--skip-contained-ext` is a deprecated accepted no-op (== default output),
#     and prints a deprecation notice to stderr.
#
# Ordering is contractually deterministic across thread counts, so every
# comparison runs at -t 1 and -t 4. Checked on a dup-rich and a low-dup PE
# fixture, on 2-3 kb SE reads with scattered errors
# (test/fixtures/make_long_reads.awk) and on 150 bp SE reads whose middle 30 bp
# are substituted (test/fixtures/make_split_reads.awk), whose second seed the
# staged extension extends in its second batch.
#
# The fixtures must really exercise both halves of each skip, or the
# byte-identity checks are vacuous for the half that never ran. With
# BWA3_CHAIN_STATS=1, every skip run (default and the deprecated flag) must hold
# seeds back (staged_deferred, or contained_deferred under two-wave) and account
# for each of them (staged: deferred == purged + late; two-wave: deferred ==
# purged + extended), every --keep-contained-ext run must hold back nothing in
# either mode, and over each mode's run set both halves must be > 0: the seeds
# skipped (staged_purged / contained_purged) and the seeds extended in the second
# batch (staged_late / contained_extended). The 150 bp PE fixtures purge every
# two-wave deferred seed; only the long reads, which mem_flt_chained_seeds
# rescores, reach its second batch.
# (--meth: test/regression/staged_ext_byte_identity.sh compares the staged
# extension with --keep-contained-ext on converted reads; a two-wave --meth CI A/B
# is a follow-up, since those fixtures give the two-wave path no contained seed.)
#
# Fixtures are generated here, not committed (repo convention).
#
# Inputs (env vars):
#   BWA_MEM3                    — path to the bwa-mem3 binary under test
#   SKIP_CONTAINED_PHIX_FA      — phix reference FASTA
#   SKIP_CONTAINED_WORK_DIR     — private scratch directory for this script

set -euo pipefail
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
awk -v NAME="$contig" -v SEED=11 -v NREADS=400 -v LEN=150 -v BLK=30 \
    -f "$HERE/../fixtures/make_split_reads.awk" "$W/phix.fa" > "$W/split.fq" \
    || fail "generate split-read fixture" # 400 SE reads, middle 30 bp substituted

# The mode a run's skip takes: staged (the default; BWA3_EXT_STAGED, BWA3_EXT_WAVES,
# BWA3_EXT_WIDE_MINLEN and BWA3_P3_FORCE_FALLBACK unset, whatever the caller's environment
# holds) or two-wave (BWA3_EXT_STAGED=0, the other three unset).
mode_env() { # mode_env <staged|twowave> -> env arguments, space-separated (no value may contain whitespace)
    if [[ $1 == staged ]]; then
        echo -u BWA3_EXT_STAGED -u BWA3_EXT_WAVES -u BWA3_EXT_WIDE_MINLEN -u BWA3_P3_FORCE_FALLBACK
    else
        echo -u BWA3_EXT_WAVES -u BWA3_EXT_WIDE_MINLEN -u BWA3_P3_FORCE_FALLBACK BWA3_EXT_STAGED=0
    fi
}
run() { # run <mode> <tag> <threads> <input: dup|uniq|long|split> [extra flags...]
    local mode=$1 tag=$2 t=$3 in=$4
    shift 4
    local -a reads menv
    if [[ $in == long || $in == split ]]; then
        reads=("$W/$in.fq")
    else
        reads=("$W/${in}_1.fq" "$W/${in}_2.fq")
    fi
    read -ra menv <<< "$(mode_env "$mode")"
    env "${menv[@]}" BWA3_CHAIN_STATS=1 "$BWA_MEM3" mem -t "$t" "$@" "$W/phix.fa" "${reads[@]}" \
        2> "$W/$tag.err" | grep -v '^@PG' > "$W/$tag.sam" \
        || fail "$tag: mem run failed"
    [[ -s "$W/$tag.sam" ]] || fail "$tag: empty output"
}
# counter <err-file> <name>  -> the value of <name> on the [chain-stats] line
counter() {
    local v
    v=$(sed -n 's/.*[[:space:]]'"$2"'=\([0-9][0-9]*\).*/\1/p' "$1" | tail -n 1)
    [[ -n $v ]] || fail "$1: no $2 counter on the [chain-stats] line"
    echo "$v"
}
# skip_counters <mode> <tag>  -> assert the mode's skip ran on <tag>; sets d, pu, ex
# (globals, not a subshell, so the caller can accumulate the totals). ex is the
# second-batch count: staged_late, or contained_extended under two-wave.
skip_counters() {
    if [[ $1 == staged ]]; then
        d=$(counter "$W/$2.err" staged_deferred)
        pu=$(counter "$W/$2.err" staged_purged)
        ex=$(counter "$W/$2.err" staged_late)
        [[ $(counter "$W/$2.err" contained_deferred) -eq 0 ]] \
            || fail "$2: the two-wave deferral ran under the staged extension"
    else
        d=$(counter "$W/$2.err" contained_deferred)
        pu=$(counter "$W/$2.err" contained_purged)
        ex=$(counter "$W/$2.err" contained_extended)
        [[ $(counter "$W/$2.err" staged_deferred) -eq 0 ]] \
            || fail "$2: the staged extension ran under BWA3_EXT_STAGED=0"
    fi
    [[ $d -gt 0 ]] || fail "$2: no seed held back -- fixture does not exercise the $1 skip"
    [[ $((pu + ex)) -eq "$d" ]] || fail "$2: held back $d != skipped $pu + second batch $ex ($1)"
}

for t in 1 4; do
    for p in dup uniq long split; do
        # The reference path holds nothing back in either mode.
        run staged "keep_${p}_t${t}" "$t" "$p" --keep-contained-ext
        for c in staged_deferred contained_deferred; do
            kd=$(counter "$W/keep_${p}_t${t}.err" "$c")
            [[ $kd -eq 0 ]] || fail "keep_${p}_t${t}: --keep-contained-ext reported $c=$kd (skip not off)"
        done
    done
done
for mode in staged twowave; do
    total_purged=0
    total_extended=0
    for t in 1 4; do
        for p in dup uniq long split; do
            run "$mode" "def_${mode}_${p}_t${t}" "$t" "$p"                      # default: skip ON
            run "$mode" "dep_${mode}_${p}_t${t}" "$t" "$p" --skip-contained-ext # deprecated no-op
            run "$mode" "keep_${mode}_${p}_t${t}" "$t" "$p" --keep-contained-ext

            cmp "$W/def_${mode}_${p}_t${t}.sam" "$W/keep_${p}_t${t}.sam" \
                || fail "default(skip) != --keep-contained-ext ($mode, $p, -t $t)"
            cmp "$W/keep_${mode}_${p}_t${t}.sam" "$W/keep_${p}_t${t}.sam" \
                || fail "--keep-contained-ext depends on the skip mode ($mode, $p, -t $t)"
            cmp "$W/def_${mode}_${p}_t${t}.sam" "$W/dep_${mode}_${p}_t${t}.sam" \
                || fail "--skip-contained-ext (deprecated) != default ($mode, $p, -t $t)"
            skip_counters "$mode" "dep_${mode}_${p}_t${t}"
            skip_counters "$mode" "def_${mode}_${p}_t${t}"
            total_purged=$((total_purged + pu))
            total_extended=$((total_extended + ex))
            ok "byte-identity default == --keep-contained-ext == --skip-contained-ext ($mode, $p, -t $t); held back=$d skipped=$pu second batch=$ex"
        done
    done
    [[ $total_purged -gt 0 ]] || fail "no held-back seed was ever skipped ($mode) -- the skip saved nothing"
    [[ $total_extended -gt 0 ]] || fail "no held-back seed was ever extended ($mode) -- the second batch was never run"
    ok "$mode skip exercised: skipped=$total_purged second batch=$total_extended"
done

# The deprecated flag must announce itself (so users learn to migrate).
grep -q 'skip-contained-ext is deprecated' "$W/dep_staged_dup_t1.err" \
    || fail "--skip-contained-ext did not print a deprecation notice"
ok "--skip-contained-ext prints a deprecation notice"

# Record-count sanity: every input pair produced >=2 alignment records.
# grep -vc returns 1 for a header-only SAM and >1 on a real read error; capture
# the status so header-only trips the count guard with a diagnostic while a
# genuine grep error still fails loud.
rc=0
n=$(grep -vc '^@' "$W/def_staged_dup_t1.sam") || rc=$?
[[ "$rc" -gt 1 ]] && fail "def_staged_dup_t1.sam: grep read error (status $rc)"
[[ "$n" -ge 9600 ]] || fail "record count $n < 9600"
ok "record count sanity ($n records)"
