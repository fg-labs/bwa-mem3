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
# unsorted, on paired-end reads (inferred insert size, --dedup-reads on, every
# cohort sliced, both round extremes), at more than one thread count. Under -I
# with whole-read memoization and verification inactive, SAM is emitted in the
# align pass, whose items BWA3_XBATCH_EXT sizes; -I is compared in the extension
# section too, with separate routing controls below for active memoization.
#
# An align work item of BWA3_XBATCH_EXT blocks seeds and chains each block on
# its own and then extends all of the item's chains together. Which reads share
# an item must not change any record: this compares BWA3_XBATCH_EXT=1 against 2,
# 4 and 8 on the same paired-end configurations and on single-end reads (under the
# fixed item layout, BWA3_SE_GUIDED=0, and under a guided one). The
# extension of a multi-block item runs in rounds that close once they hold
# BWA3_EXT_ROUND_SEEDS seeds (0: one round per item; 1: one block per round);
# both extremes are compared too.
#
# Not vacuous: BWA3_RESCUE_ROUND_STATS=1 reports the number of rescue rounds,
# and with every block merged (BWA3_RESCUE_ROUND_JOBS=0) a run at 8 blocks per
# item must run fewer rounds than one at 1, and fewer than one at 8 blocks per
# item with one block per round (BWA3_RESCUE_ROUND_JOBS=1), so rounds merged blocks; BWA3_XBATCH_STATS=1 makes every
# multi-block align item report itself and its rounds on stderr: a run at 8
# blocks must report at least one and a run at 1 none, every such item must run
# one round at BWA3_EXT_ROUND_SEEDS=0 and as many rounds as blocks at 1. Bad
# values of the knobs must be rejected, except that a single-end run, which has no
# paired-end SAM pass, never reads BWA3_XBATCH_SAM.
#
# Inputs (env vars):
#   BWA_MEM3          — path to the bwa-mem3 binary under test
#   XBATCH_SYN_FA     — the 1 Mb synthetic reference (test/fixtures/synthetic_1mb.fa)
#   XBATCH_WORK_DIR   — scratch directory; each run works in a private
#                       mktemp directory under it, removed on exit

set -euo pipefail
# The knobs this script sets per run; an exported value must not leak into the
# runs that leave them at their defaults.
unset BWA3_XBATCH_SAM BWA3_XBATCH_EXT BWA3_EXT_ROUND_SEEDS BWA3_RESCUE_ROUND_JOBS \
    BWA3_SE_GUIDED BWA3_SE_GUIDED_MIN BWA3_SE_GUIDED_DIV BWA3_XBATCH_STATS BWA3_RESCUE_ROUND_STATS \
    BWAMEM3_DEDUP_READS BWAMEM3_DEDUP_READS_VERIFY BWA_MEM3_COHORT_SLICES BWA_MEM3_COHORT_SLICE_ALL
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

mkdir -p "$XBATCH_WORK_DIR" || fail "create work directory"
W="$(mktemp -d "$XBATCH_WORK_DIR/run.XXXXXX")" || fail "create private run directory"
trap 'rm -rf "$W"' EXIT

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

# Ordinary paired input is known before output opens or alignment starts. A typo
# must fail there; -p may contain only singletons, so it is classified later.
if env BWA3_XBATCH_SAM=x "$BWA_MEM3" mem "$W/ref.fa" "$W/pe_1.fq" "$W/pe_2.fq" > "$W/early.sam" 2> "$W/early.err"; then
    fail "BWA3_XBATCH_SAM=x was accepted on paired input"
fi
grep -q 'BWA3_XBATCH_SAM must be an integer' "$W/early.err" || fail "paired input: no invalid-SAM-item diagnostic"
[[ ! -s "$W/early.sam" ]] || fail "paired input: SAM header written before invalid-SAM-item rejection"
if grep -q 'Calling kt_for' "$W/early.err"; then
    fail "paired input: alignment started before invalid-SAM-item rejection"
fi
ok "invalid paired-end SAM item size is rejected before output and alignment"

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
# BWAMEM3_FORCE_TIER only lowers the tier, so on an x86 host whose own tier is below avx2 the
# configuration is skipped rather than forced (mem would refuse to start).
host_tier=$(env -u BWAMEM3_FORCE_TIER "$BWA_MEM3" version 2>&1 | sed -n 's/^SIMD runtime: \([a-z0-9]*\).*/\1/p' | head -n 1)
lazy_tier=""
lazy_cfg="pe-lazyfb-t2"
want=7
if [[ $(uname -m) == x86_64 ]]; then
    case $host_tier in
        avx2 | avx512bw) lazy_tier="BWAMEM3_FORCE_TIER=avx2" ;;
        *)
            echo "SKIP: pe-lazyfb-t2: this host's SIMD tier (${host_tier:-unknown}) is below avx2, which the configuration forces"
            lazy_cfg=""
            want=6
            ;;
    esac
fi
n=0
while read -r name t extra; do
    [[ -n $name ]] || continue # the skipped lazy-score2 configuration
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
pe-dedup-t2 2 --dedup-reads on
pe-slices-t2 2 BWA_MEM3_COHORT_SLICES=4 BWA_MEM3_COHORT_SLICE_ALL=1
pe-rounds0-t2 2 BWA3_RESCUE_ROUND_JOBS=0
pe-rounds1-t2 2 BWA3_RESCUE_ROUND_JOBS=1
${lazy_cfg:+$lazy_cfg 2 $lazy_tier BWA3_RESCUE_LAZY_INLINE=0 BWA3_RESCUE_ROUND_JOBS=0 BWA3_RESCUE_PRUNE_STATS=1}
EOF
[[ $n -eq $want ]] || fail "ran $n of $want configurations"
# Pass-0 banding, which leaves score2 pending, needs an avx2 or avx512bw floor on x86 (as in
# rescue_lazy_identity.sh): below it the identity above still holds but nothing goes pending.
floor=$("$BWA_MEM3" version 2>&1 | sed -n 's/^SIMD floor: \([a-z0-9]*\).*/\1/p' | head -n 1)
if [[ -z $lazy_cfg ]]; then
    : # skipped above
elif [[ $floor == sse41 || $floor == sse42 || $floor == avx || $floor == scalar ]]; then
    echo "SKIP: pe-lazyfb-t2 non-vacuity: floor=$floor bands no pass-0 rescue parent, so no score2 goes pending"
else
    lazy=$(sed -n 's/^\[RESCUE_PRUNE\] .* lazy_pending=\([0-9]*\) .*/\1/p' "$W/pe-lazyfb-t2.x8.err" | tail -n 1)
    [[ ${lazy:-0} -gt 0 ]] || fail "pe-lazyfb-t2: no score2 went pending at 8 blocks per item (lazy_pending=${lazy:-none}, floor=${floor:-unknown})"
    ok "pe-lazyfb-t2: the lazy-score2 fallback ran with pooled rounds (lazy_pending=$lazy)"
fi

# With every block merged, 8 blocks per item must run fewer rescue rounds than
# 1 block per item: the pooled path ran.
r1=$(rounds pe-rounds0-t2.x1)
r8=$(rounds pe-rounds0-t2.x8)
[[ -n $r1 && -n $r8 ]] || fail "no rescue-round counts reported"
[[ $r8 -lt $r1 ]] || fail "BWA3_XBATCH_SAM=8 ran $r8 rescue rounds, not fewer than the $r1 at 1"
# Same item size, one block per round: larger items alone do not explain the drop.
r8one=$(rounds pe-rounds1-t2.x8)
[[ -n $r8one ]] || fail "no rescue-round count reported at one block per round"
[[ $r8 -lt $r8one ]] || fail "BWA3_XBATCH_SAM=8 merged no blocks: $r8 rescue rounds, not fewer than the $r8one at one block per round"
ok "rescue rounds merged blocks ($r1 rounds at 1 block per item, $r8 at 8, $r8one at 8 with one block per round)"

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
ext-se-t2 2 se BWA3_SE_GUIDED=0
ext-se-guided-t2 2 se BWA3_SE_GUIDED_DIV=1
EOF
[[ $n -eq 9 ]] || fail "ran $n of 9 extension configurations"

# The single-end pass's guided item layout (BWA3_SE_GUIDED) moves only item boundaries: the
# fixed layout, the default and an extreme one (items shrinking to 2 reads from the start) must
# give the same records, at more than one thread count.
for t in 1 3; do
    run_ext "seg-t$t.off" 4 "$t" se BWA3_SE_GUIDED=0
    k=0
    for v in "BWA3_SE_GUIDED=1" "BWA3_SE_GUIDED_DIV=64 BWA3_SE_GUIDED_MIN=2"; do
        k=$((k + 1))
        # shellcheck disable=SC2086 # v is a deliberately word-split list of assignments
        run_ext "seg-t$t.v$k" 4 "$t" se $v
        cmp -s "$W/seg-t$t.off.body" "$W/seg-t$t.v$k.body" || {
            diff "$W/seg-t$t.off.body" "$W/seg-t$t.v$k.body" | head -20 >&2
            fail "single-end guided layout ($v, -t $t) differs from the fixed layout"
        }
    done
done
ok "single-end guided item layout byte-identical to the fixed layout (-t 1 and 3; default and a 2-read floor)"

# Rounds of the multi-block items: one per item with every block merged, one per
# block at a 1-seed threshold.
# shellcheck disable=SC2016 # $N are awk fields, not shell expansions
one=$(awk '/^\[xbatch\] align item/ && $10 != 1 { bad++ } END { print bad + 0 }' "$W/ext-pe-rounds0-t2.e8.err")
[[ $one -eq 0 ]] || fail "BWA3_EXT_ROUND_SEEDS=0: $one multi-block items ran more than one round"
# shellcheck disable=SC2016
per=$(awk '/^\[xbatch\] align item/ && $10 != $8 { bad++ } END { print bad + 0 }' "$W/ext-pe-rounds1-t2.e8.err")
[[ $per -eq 0 ]] || fail "BWA3_EXT_ROUND_SEEDS=1: $per multi-block items did not run one round per block"
ok "extension rounds: one per item at BWA3_EXT_ROUND_SEEDS=0, one per block at 1"

# --meth: pooled by default on x86 (aarch64 keeps one block there), so force the block
# counts, with the fixed single-end layout (the guided one keeps this small pass's items
# within a block). Mate 1 and the single-end reads are C->T converted, mate 2 G->A, aligned
# to a --meth index of a copy of the reference, with the default MAPQ and conversion-blind.
cp "$W/ref.fa" "$W/meth.fa" || fail "copy the --meth reference"
"$BWA_MEM3" index --meth "$W/meth.fa" > /dev/null 2>&1 || fail "index --meth"
awk 'NR % 4 == 2 { gsub(/C/, "T") } { print }' "$W/pe_1.fq" > "$W/m_1.fq" || fail "convert mate 1"
awk 'NR % 4 == 2 { gsub(/G/, "A") } { print }' "$W/pe_2.fq" > "$W/m_2.fq" || fail "convert mate 2"
awk 'NR % 4 == 2 { gsub(/C/, "T") } { print }' "$W/se.fq" > "$W/m_se.fq" || fail "convert single-end reads"
for mq in "" "--meth-mapq conversion-blind"; do
    for in in pe se; do
        reads=("$W/m_1.fq" "$W/m_2.fq")
        [[ $in == se ]] && reads=("$W/m_se.fq")
        for x in 1 8; do
            # shellcheck disable=SC2086 # mq is a deliberately word-split option list
            env BWA3_XBATCH_EXT=$x BWA3_XBATCH_SAM=$x BWA3_XBATCH_STATS=1 BWA3_SE_GUIDED=0 \
                "$BWA_MEM3" mem --meth $mq -t 2 "$W/meth.fa" "${reads[@]}" > "$W/meth.$in.x$x.sam" 2> "$W/meth.$in.x$x.err" || {
                cat "$W/meth.$in.x$x.err" >&2
                fail "--meth $mq $in: mem exited non-zero at $x blocks per item"
            }
            grep -v '^@PG' "$W/meth.$in.x$x.sam" > "$W/meth.$in.x$x.body"
        done
        [[ $(grep -vc '^@' "$W/meth.$in.x1.body") -gt 0 ]] || fail "--meth $mq $in: no alignment records"
        [[ $(pooled_items "meth.$in.x8") -gt 0 ]] || fail "--meth $mq $in: 8 blocks per item ran no multi-block align item"
        cmp -s "$W/meth.$in.x1.body" "$W/meth.$in.x8.body" || {
            diff "$W/meth.$in.x1.body" "$W/meth.$in.x8.body" | head -20 >&2
            fail "--meth $mq $in: 8 blocks per item differ from 1"
        }
    done
done
ok "--meth (default MAPQ and conversion-blind, paired and single-end): pooled byte-identical to one block per item"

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
# BWA3_XBATCH_SAM sizes only the paired-end SAM pass, so a single-end run never
# reads it: a malformed value there must neither stop the run nor change a record.
"$BWA_MEM3" mem "$W/ref.fa" "$W/se.fq" 2> "$W/nosam.err" | grep -v '^@PG' > "$W/nosam.ref" \
    || fail "single-end: mem exited non-zero"
env BWA3_XBATCH_SAM=x "$BWA_MEM3" mem "$W/ref.fa" "$W/se.fq" 2> "$W/nosam.err" > "$W/nosam.sam" || {
    cat "$W/nosam.err" >&2
    fail "single-end: BWA3_XBATCH_SAM=x stopped a run with no paired-end SAM pass"
}
[[ $(grep -vc '^@' "$W/nosam.ref") -gt 0 ]] || fail "single-end: no alignment records"
grep -v '^@PG' "$W/nosam.sam" | cmp -s - "$W/nosam.ref" || fail "single-end: BWA3_XBATCH_SAM=x changed the records"
ok "a malformed BWA3_XBATCH_SAM is not read by a single-end run"
# -I fuses paired SAM only when the whole-read memo and its verification do
# not run. Sliced cohorts bypass that memo even when its mode is on. -p may
# classify every read as a singleton. All these actual fused routes ignore it.
for route in fixed smart-se fixed-sliced; do
    envs=()
    args=(-t 1 --cohort-slices 0 --dedup-reads off -I "400,40" "$W/ref.fa" "$W/pe_1.fq" "$W/pe_2.fq")
    [[ $route == smart-se ]] && args=(-t 1 -p "$W/ref.fa" "$W/se.fq")
    if [[ $route == fixed-sliced ]]; then
        envs=(BWA_MEM3_COHORT_SLICE_ALL=1)
        args=(-t 1 -v 4 -K 2000000 --cohort-slices 4 --cohort-ramp-ratio 2 --dedup-reads on -I "400,40" "$W/ref.fa" "$W/pe_1.fq" "$W/pe_2.fq")
    fi
    env ${envs[@]+"${envs[@]}"} "$BWA_MEM3" mem "${args[@]}" > "$W/$route.ref.sam" 2> "$W/$route.ref.err" || fail "$route baseline"
    env BWA3_XBATCH_SAM=x ${envs[@]+"${envs[@]}"} "$BWA_MEM3" mem "${args[@]}" > "$W/$route.sam" 2> "$W/$route.err" || fail "$route: unused BWA3_XBATCH_SAM rejected"
    grep -v '^@PG' "$W/$route.ref.sam" > "$W/$route.ref.body"
    grep -v '^@PG' "$W/$route.sam" > "$W/$route.body"
    [[ $(grep -vc '^@' "$W/$route.body") -gt 0 ]] || fail "$route: no alignment records"
    cmp -s "$W/$route.ref.body" "$W/$route.body" || fail "$route: unused BWA3_XBATCH_SAM changed records"
    if [[ $route == fixed-sliced ]]; then
        grep -q 'cohort_reserve:' "$W/$route.err" || fail "$route: no sliced cohort reached the align entry"
    fi
done
ok "actually fused -I and singleton-only -p runs ignore a malformed BWA3_XBATCH_SAM"
# On/auto memoization and the verification instrument can each force a separate
# SAM pass under -I. Rejection here is data-dependent, not a startup guarantee.
for mode in on auto verify; do
    envs=()
    memo=$mode
    if [[ $mode == verify ]]; then
        memo=off
        envs=(BWAMEM3_DEDUP_READS_VERIFY=1)
    fi
    if env BWA3_XBATCH_SAM=x ${envs[@]+"${envs[@]}"} "$BWA_MEM3" mem -t 1 --cohort-slices 0 --dedup-reads "$memo" -I "400,40" \
        "$W/ref.fa" "$W/pe_1.fq" "$W/pe_2.fq" > "$W/fixed-$mode.sam" 2> "$W/fixed-$mode.err"; then
        fail "fixed-$mode: a separate paired-end SAM pass accepted BWA3_XBATCH_SAM=x"
    fi
    grep -q '3. Calling kt_for - worker_sam' "$W/fixed-$mode.err" || fail "fixed-$mode: no separate SAM pass ran"
    grep -q 'BWA3_XBATCH_SAM must be an integer' "$W/fixed-$mode.err" || fail "fixed-$mode: no invalid-SAM-item diagnostic"
done
ok "-I with active read memoization or verification rejects a malformed BWA3_XBATCH_SAM in its separate pass"
# A malformed BWA3_RESCUE_ROUND_JOBS is reported and the default used, as for the
# other rescue knobs (rescue_env_int).
for bad in -1 x; do
    env "BWA3_RESCUE_ROUND_JOBS=$bad" "$BWA_MEM3" mem "$W/ref.fa" "$W/pe_1.fq" "$W/pe_2.fq" > /dev/null 2> "$W/bad.err" \
        || fail "BWA3_RESCUE_ROUND_JOBS=$bad failed the run"
    grep -q "BWA3_RESCUE_ROUND_JOBS=\"$bad\" is not a non-negative integer; using 256" "$W/bad.err" \
        || fail "BWA3_RESCUE_ROUND_JOBS=$bad: no warning"
done
ok "bad BWA3_XBATCH_SAM / BWA3_XBATCH_EXT / BWA3_EXT_ROUND_SEEDS values are rejected; bad BWA3_RESCUE_ROUND_JOBS values are reported"

# A malformed or out-of-range BWA3_SE_GUIDED* value is reported and the default used
# (rescue_env_int), never read as 0 (which would turn the layout off) or narrowed to an int
# (a DIV above 2147483647 used to wrap and abort the run).
for kv in "BWA3_SE_GUIDED=x 1" "BWA3_SE_GUIDED_MIN=-5 [0-9]*" "BWA3_SE_GUIDED_DIV=4294967296 4"; do
    read -r kval dflt <<< "$kv"
    knob=${kval%%=*} bad=${kval#*=}
    env "$kval" "$BWA_MEM3" mem "$W/ref.fa" "$W/se.fq" > "$W/bad.sam" 2> "$W/bad.err" \
        || fail "$knob=$bad failed the run"
    grep -q "$knob=\"$bad\" is not a non-negative integer; using $dflt\." "$W/bad.err" \
        || fail "$knob=$bad: no warning"
    grep -v '^@PG' "$W/bad.sam" | cmp -s - "$W/seg-t1.off.body" || fail "$knob=$bad: SAM differs from the fixed layout"
done
ok "bad BWA3_SE_GUIDED / _MIN / _DIV values are reported and the default used"
