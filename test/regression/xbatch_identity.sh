#!/usr/bin/env bash
# test/regression/xbatch_identity.sh
#
# Regression: mate-rescue pooling (XBATCH_SAM_DEFAULT in src/macro.h) and
# extension pooling (XBATCH_EXT_DEFAULT) do not change output.
#
# A paired-end SAM work item of BWA3_XBATCH_SAM blocks of BATCH_SIZE reads runs
# its mate rescue in rounds that merge blocks while a round has fewer than
# BWA3_RESCUE_ROUND_JOBS jobs (0: all of them; 1: one block per round). Which
# pairs share an item or a round must not change any record: this compares
# BWA3_XBATCH_SAM=1 (one block per item) against several pooled settings,
# unsorted, on paired-end reads (inferred insert size, -I with SAM emitted in
# the align pass, --dedup-reads on, every cohort sliced, both round extremes),
# at more than one thread count.
#
# An align work item of BWA3_XBATCH_EXT blocks seeds and chains each block on
# its own and then extends all of the item's chains together. Which reads share
# an item must not change any record: this compares BWA3_XBATCH_EXT=1 against 2,
# 4 and 8 on the same paired-end configurations and on single-end reads. The
# extension of a multi-block item runs in rounds that close once they hold
# BWA3_EXT_ROUND_SEEDS seeds (0: one round per item; 1: one block per round);
# both extremes are compared too.
#
# Not vacuous: BWA3_RESCUE_ROUND_STATS=1 reports the number of rescue rounds,
# and with every block merged (BWA3_RESCUE_ROUND_JOBS=0) a run at 8 blocks per
# item must run fewer rounds than one at 1; BWA3_XBATCH_STATS=1 makes every
# multi-block align item report itself and its rounds on stderr: a run at 8
# blocks must report at least one and a run at 1 none, every such item must run
# one round at BWA3_EXT_ROUND_SEEDS=0 and as many rounds as blocks at 1. Bad
# values of the knobs must be rejected.
#
# Inputs (env vars):
#   BWA_MEM3          — path to the bwa-mem3 binary under test
#   XBATCH_SYN_FA     — the 1 Mb synthetic reference (test/fixtures/synthetic_1mb.fa)
#   XBATCH_WORK_DIR   — private scratch directory for this script

set -euo pipefail
for v in BWA_MEM3 XBATCH_SYN_FA XBATCH_WORK_DIR; do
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

W="$XBATCH_WORK_DIR"
mkdir -p "$W" || fail "create work directory"

# Reference: the synthetic sequence cut into four 250 kb contigs.
# shellcheck disable=SC2016 # $0 is awk's record, not a shell expansion
awk '/^>/ { next } { seq = seq $0 }
     END {
         for (i = 0; i < 4; i++) {
             printf ">s%d\n", i + 1
             s = substr(seq, i * 250000 + 1, 250000)
             for (j = 1; j <= length(s); j += 60) print substr(s, j, 60)
         }
     }' "$XBATCH_SYN_FA" > "$W/ref.fa" || fail "build reference"
"$BWA_MEM3" index "$W/ref.fa" > /dev/null 2>&1 || fail "index"

# Reads: 400 bp windows with ~1% substitutions and ~0.1% 1 bp indels become
# pairs (mate 1 = the first 150 bp, mate 2 = the reverse complement of the last
# 150 bp); 150 bp windows are single-end reads. 3000 windows of each: at -t 1
# or 2 a pass at 8 blocks per item is cut into items of 2 blocks or more
# (kt_item_layout), even with arm64's 1024-read blocks.
: > "$W/w400.fq"
: > "$W/se.fq"
seed=17
for c in s1 s2 s3 s4; do
    awk -v NAME="$c" -v SEED=$seed -v NREADS=750 -v LMIN=400 -v LMAX=400 \
        -f "$HERE/../fixtures/make_long_reads.awk" "$W/ref.fa" >> "$W/w400.fq" \
        || fail "generate pair windows ($c)"
    awk -v NAME="$c" -v SEED=$((seed + 1)) -v NREADS=750 -v LMIN=150 -v LMAX=150 \
        -f "$HERE/../fixtures/make_long_reads.awk" "$W/ref.fa" >> "$W/se.fq" \
        || fail "generate single-end reads ($c)"
    seed=$((seed + 2))
done
# Every eighth window is written twice in a row, so --dedup-reads has
# duplicate pairs to memoize.
# shellcheck disable=SC2016 # $0 is awk's record, not a shell expansion
awk -v out1="$W/pe_1.fq" -v out2="$W/pe_2.fq" '
    function revcomp(s,    j, c, r) {
        r = ""
        for (j = length(s); j >= 1; j--) {
            c = substr(s, j, 1)
            r = r ((c == "A") ? "T" : (c == "C") ? "G" : (c == "G") ? "C" : (c == "T") ? "A" : c)
        }
        return r
    }
    NR % 4 == 1 { name = substr($1, 2) }
    NR % 4 == 2 {
        q = sprintf("%150s", ""); gsub(/ /, "I", q)
        n = (int(NR / 4) % 8 == 0) ? 2 : 1
        for (k = 0; k < n; k++) {
            printf "@%s_%d/1\n%s\n+\n%s\n", name, k, substr($0, 1, 150), q > out1
            printf "@%s_%d/2\n%s\n+\n%s\n", name, k, revcomp(substr($0, length($0) - 149)), q > out2
        }
    }' "$W/w400.fq" || fail "split pairs"
for f in pe_1.fq pe_2.fq se.fq; do
    [[ -s "$W/$f" ]] || fail "empty fixture $f"
done

# run <tag> <blocks> <threads> [env assignments] [extra mem flags...]
run() {
    local tag=$1 sam=$2 t=$3
    shift 3
    local -a envs=()
    while [[ $# -gt 0 && $1 == *=* ]]; do
        envs+=("$1")
        shift
    done
    env BWA3_XBATCH_SAM="$sam" BWA3_RESCUE_ROUND_STATS=1 ${envs[@]+"${envs[@]}"} \
        "$BWA_MEM3" mem -t "$t" "$@" "$W/ref.fa" "$W/pe_1.fq" "$W/pe_2.fq" \
        > "$W/$tag.sam" 2> "$W/$tag.err" || {
        cat "$W/$tag.err" >&2
        fail "$tag: mem exited non-zero"
    }
    grep -v '^@PG' "$W/$tag.sam" > "$W/$tag.body"
    [[ $(grep -vc '^@' "$W/$tag.body") -gt 0 ]] || fail "$tag: no alignment records"
}

# Rescue rounds a run reported.
rounds() { sed -n 's/^\[rescue-rounds\] rounds=\([0-9]*\) .*/\1/p' "$W/$1.err" | head -1; }

# The lazy-score2 fallback (BWA3_RESCUE_LAZY_INLINE=0) keeps per-round state: run it with
# multi-block rounds too. x86 takes the avx2 kswv tier, whose cost gate bands pass-0 parents
# (AVX-512BW's bands none, so score2 would never go pending there); aarch64 has one tier.
lazy_tier=""
[[ $(uname -m) == x86_64 ]] && lazy_tier="BWAMEM3_FORCE_TIER=avx2"
n=0
while read -r name t extra; do
    # shellcheck disable=SC2086 # extra is a deliberately word-split list
    run "$name.x1" 1 "$t" $extra
    for xm in 2 4 8; do
        # shellcheck disable=SC2086
        run "$name.x$xm" "$xm" "$t" $extra
        cmp -s "$W/$name.x1.body" "$W/$name.x$xm.body" || {
            diff "$W/$name.x1.body" "$W/$name.x$xm.body" | head -20 >&2
            fail "$name: BWA3_XBATCH_SAM=$xm differs from 1"
        }
    done
    ok "$name: pooled rescue byte-identical to one block per item ($(grep -vc '^@' "$W/$name.x1.body") records)"
    n=$((n + 1))
done << EOF
pe-t1 1
pe-t2 2
pe-fixedI-t2 2 -I 250,20
pe-dedup-t2 2 --dedup-reads on
pe-slices-t2 2 BWA_MEM3_COHORT_SLICES=4 BWA_MEM3_COHORT_SLICE_ALL=1
pe-rounds0-t2 2 BWA3_RESCUE_ROUND_JOBS=0
pe-rounds1-t2 2 BWA3_RESCUE_ROUND_JOBS=1
pe-lazyfb-t2 2 $lazy_tier BWA3_RESCUE_LAZY_INLINE=0 BWA3_RESCUE_ROUND_JOBS=0 BWA3_RESCUE_PRUNE_STATS=1
EOF
[[ $n -eq 8 ]] || fail "ran $n of 8 configurations"
# Pass-0 banding, which leaves score2 pending, needs an avx2 or avx512bw floor on x86 (as in
# rescue_lazy_identity.sh): below it the identity above still holds but nothing goes pending.
floor=$("$BWA_MEM3" version 2>&1 | sed -n 's/^SIMD floor: \([a-z0-9]*\).*/\1/p' | head -n 1)
case $floor in
    sse41 | sse42 | avx | scalar)
        echo "SKIP: pe-lazyfb-t2 non-vacuity: floor=$floor bands no pass-0 rescue parent, so no score2 goes pending"
        ;;
    *)
        lazy=$(sed -n 's/^\[RESCUE_PRUNE\] .* lazy_pending=\([0-9]*\) .*/\1/p' "$W/pe-lazyfb-t2.x8.err" | tail -n 1)
        [[ ${lazy:-0} -gt 0 ]] || fail "pe-lazyfb-t2: no score2 went pending at 8 blocks per item (lazy_pending=${lazy:-none}, floor=${floor:-unknown})"
        ok "pe-lazyfb-t2: the lazy-score2 fallback ran with pooled rounds (lazy_pending=$lazy)"
        ;;
esac

# With every block merged, 8 blocks per item must run fewer rescue rounds than
# 1 block per item: the pooled path ran.
r1=$(rounds pe-rounds0-t2.x1)
r8=$(rounds pe-rounds0-t2.x8)
[[ -n $r1 && -n $r8 ]] || fail "no rescue-round counts reported"
[[ $r8 -lt $r1 ]] || fail "BWA3_XBATCH_SAM=8 ran $r8 rescue rounds, not fewer than the $r1 at 1"
ok "rescue rounds merged blocks ($r1 rounds at 1 block per item, $r8 at 8)"

# Extension pooling. run_ext <tag> <blocks> <threads> <input: pe|se> [env assignments] [extra mem flags...]
run_ext() {
    local tag=$1 ext=$2 t=$3 in=$4
    shift 4
    local -a envs=()
    while [[ $# -gt 0 && $1 == *=* ]]; do
        envs+=("$1")
        shift
    done
    local -a reads=("$W/pe_1.fq" "$W/pe_2.fq")
    [[ $in == se ]] && reads=("$W/se.fq")
    env BWA3_XBATCH_EXT="$ext" BWA3_XBATCH_STATS=1 ${envs[@]+"${envs[@]}"} \
        "$BWA_MEM3" mem -t "$t" "$@" "$W/ref.fa" "${reads[@]}" \
        > "$W/$tag.sam" 2> "$W/$tag.err" || {
        cat "$W/$tag.err" >&2
        fail "$tag: mem exited non-zero"
    }
    grep -v '^@PG' "$W/$tag.sam" > "$W/$tag.body"
    [[ $(grep -vc '^@' "$W/$tag.body") -gt 0 ]] || fail "$tag: no alignment records"
}

# Multi-block align items a run reported.
pooled_items() { grep -c '^\[xbatch\] align item' "$W/$1.err" || true; }

n=0
while read -r name t in extra; do
    # shellcheck disable=SC2086 # extra is a deliberately word-split list
    run_ext "$name.e1" 1 "$t" "$in" $extra
    [[ $(pooled_items "$name.e1") -eq 0 ]] || fail "$name: BWA3_XBATCH_EXT=1 reported a multi-block align item"
    for xe in 2 4 8; do
        # shellcheck disable=SC2086
        run_ext "$name.e$xe" "$xe" "$t" "$in" $extra
        cmp -s "$W/$name.e1.body" "$W/$name.e$xe.body" || {
            diff "$W/$name.e1.body" "$W/$name.e$xe.body" | head -20 >&2
            fail "$name: BWA3_XBATCH_EXT=$xe differs from 1"
        }
    done
    p=$(pooled_items "$name.e8")
    [[ $p -gt 0 ]] || fail "$name: BWA3_XBATCH_EXT=8 ran no multi-block align item"
    ok "$name: pooled extension byte-identical to one block per item ($(grep -vc '^@' "$W/$name.e1.body") records, $p multi-block items at 8)"
    n=$((n + 1))
done << 'EOF'
ext-pe-t1 1 pe
ext-pe-t2 2 pe
ext-pe-fixedI-t2 2 pe -I 250,20
ext-pe-dedup-t2 2 pe --dedup-reads on
ext-pe-slices-t2 2 pe BWA_MEM3_COHORT_SLICES=4 BWA_MEM3_COHORT_SLICE_ALL=1
ext-pe-rounds0-t2 2 pe BWA3_EXT_ROUND_SEEDS=0
ext-pe-rounds1-t2 2 pe BWA3_EXT_ROUND_SEEDS=1
ext-se-t2 2 se
EOF
[[ $n -eq 8 ]] || fail "ran $n of 8 extension configurations"

# Rounds of the multi-block items: one per item with every block merged, one per
# block at a 1-seed threshold.
# shellcheck disable=SC2016 # $N are awk fields, not shell expansions
one=$(awk '/^\[xbatch\] align item/ && $10 != 1 { bad++ } END { print bad + 0 }' "$W/ext-pe-rounds0-t2.e8.err")
[[ $one -eq 0 ]] || fail "BWA3_EXT_ROUND_SEEDS=0: $one multi-block items ran more than one round"
# shellcheck disable=SC2016
per=$(awk '/^\[xbatch\] align item/ && $10 != $8 { bad++ } END { print bad + 0 }' "$W/ext-pe-rounds1-t2.e8.err")
[[ $per -eq 0 ]] || fail "BWA3_EXT_ROUND_SEEDS=1: $per multi-block items did not run one round per block"
ok "extension rounds: one per item at BWA3_EXT_ROUND_SEEDS=0, one per block at 1"

# Out-of-range and malformed BWA3_XBATCH_SAM / BWA3_XBATCH_EXT values are
# rejected, not clamped; so are a sign and leading whitespace.
for bad in 0 9 x 2x " 3" "+3"; do
    for knob in BWA3_XBATCH_SAM BWA3_XBATCH_EXT; do
        if env "$knob=$bad" "$BWA_MEM3" mem "$W/ref.fa" "$W/pe_1.fq" "$W/pe_2.fq" > /dev/null 2> "$W/bad.err"; then
            fail "$knob=$bad was accepted"
        fi
        grep -q "$knob must be an integer" "$W/bad.err" || fail "$knob=$bad: no error message"
    done
done
for bad in -1 x 2x " 5" "+5" 99999999999999999999; do
    if env "BWA3_EXT_ROUND_SEEDS=$bad" "$BWA_MEM3" mem "$W/ref.fa" "$W/pe_1.fq" "$W/pe_2.fq" > /dev/null 2> "$W/bad.err"; then
        fail "BWA3_EXT_ROUND_SEEDS=$bad was accepted"
    fi
    grep -q "BWA3_EXT_ROUND_SEEDS must be a non-negative integer" "$W/bad.err" || fail "BWA3_EXT_ROUND_SEEDS=$bad: no error message"
done
# A malformed BWA3_RESCUE_ROUND_JOBS is reported and the default used, as for the
# other rescue knobs (rescue_env_int).
for bad in -1 x; do
    env "BWA3_RESCUE_ROUND_JOBS=$bad" "$BWA_MEM3" mem "$W/ref.fa" "$W/pe_1.fq" "$W/pe_2.fq" > /dev/null 2> "$W/bad.err" \
        || fail "BWA3_RESCUE_ROUND_JOBS=$bad failed the run"
    grep -q "BWA3_RESCUE_ROUND_JOBS=\"$bad\" is not a non-negative integer; using 256" "$W/bad.err" \
        || fail "BWA3_RESCUE_ROUND_JOBS=$bad: no warning"
done
ok "bad BWA3_XBATCH_SAM / BWA3_XBATCH_EXT / BWA3_EXT_ROUND_SEEDS values are rejected; bad BWA3_RESCUE_ROUND_JOBS values are reported"
