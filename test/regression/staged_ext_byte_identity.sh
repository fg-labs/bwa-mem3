#!/usr/bin/env bash
# test/regression/staged_ext_byte_identity.sh
#
# Regression: the staged extension (default on) extends seeds in waves and skips
# the ones the post-extension containment purge (Pass 3) would discard. Its output
# must be byte-identical to the reference path, which extends every seed and then
# purges (`--keep-contained-ext`), and to the two-wave contained-seed deferral it
# replaces (BWA3_EXT_STAGED=0), whatever the wave cap (BWA3_EXT_WAVES: 0 judges no
# wave and extends everything; larger caps skip more).
#
# Every comparison runs at -t 1 and -t 4, in the default mode and under
# --compat=bwa-mem2, on a dup-rich and a low-dup PE fixture and on 2-3 kb SE reads
# with scattered errors. The fixtures must really exercise the skip: with
# BWA3_CHAIN_STATS=1 the default runs must report staged_purged > 0 in total, and
# the reference runs must purge nothing.
#
# Fixtures are generated here, not committed (repo convention).
#
# Inputs (env vars):
#   BWA_MEM3                    — path to the bwa-mem3 binary under test
#   STAGED_EXT_PHIX_FA          — phix reference FASTA
#   STAGED_EXT_WORK_DIR         — private scratch directory for this script

set -euo pipefail
for v in BWA_MEM3 STAGED_EXT_PHIX_FA STAGED_EXT_WORK_DIR; do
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

W="$STAGED_EXT_WORK_DIR"
mkdir -p "$W" || fail "create work directory"
cp "$STAGED_EXT_PHIX_FA" "$W/phix.fa" || fail "copy reference"
"$BWA_MEM3" index "$W/phix.fa" > /dev/null 2>&1 || fail "index"

"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/dup" 600 8 \
    || fail "generate duplicate fixture" # dup-rich (4800 pairs)
"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/uniq" 4800 1 \
    || fail "generate unique fixture" # low-dup  (4800 pairs)
contig=$(awk '/^>/{print substr($1, 2); exit}' "$W/phix.fa")
awk -v NAME="$contig" -v SEED=7 -v NREADS=20 -v LMIN=2000 -v LMAX=3000 \
    -f "$HERE/../fixtures/make_long_reads.awk" "$W/phix.fa" > "$W/long.fq" \
    || fail "generate long-read fixture" # 20 SE reads, 2-3 kb

run() { # run <tag> <threads> <input: dup|uniq|long> <env assignment or -> [extra flags...]
    local tag=$1 t=$2 in=$3 envs=$4
    shift 4
    local -a reads
    if [[ $in == long ]]; then
        reads=("$W/long.fq")
    else
        reads=("$W/${in}_1.fq" "$W/${in}_2.fq")
    fi
    local -a e=(BWA3_CHAIN_STATS=1)
    [[ $envs == - ]] || e+=("$envs")
    env "${e[@]}" "$BWA_MEM3" mem -t "$t" "$@" "$W/phix.fa" "${reads[@]}" \
        2> "$W/$tag.err" | grep -v '^@PG' > "$W/$tag.sam" \
        || fail "$tag: mem run failed"
    [[ -s "$W/$tag.sam" ]] || fail "$tag: empty output"
}
# staged <err-file> <name>  -> the value of staged_<name> on the [chain-stats] line
staged() {
    local v
    v=$(sed -n 's/.*staged_'"$2"'=\([0-9]*\).*/\1/p' "$1" | tail -n 1)
    [[ -n $v ]] || fail "$1: no staged_$2 counter on the [chain-stats] line"
    echo "$v"
}

total=0
for t in 1 4; do
    for p in dup uniq long; do
        for mode in default compat; do
            flags=()
            [[ $mode == compat ]] && flags=(--compat=bwa-mem2)
            tag="${p}_t${t}_${mode}"
            run "ref_$tag" "$t" "$p" - "${flags[@]}" --keep-contained-ext
            run "def_$tag" "$t" "$p" - "${flags[@]}"
            run "two_$tag" "$t" "$p" BWA3_EXT_STAGED=0 "${flags[@]}"
            cmp "$W/def_$tag.sam" "$W/ref_$tag.sam" || fail "staged != --keep-contained-ext ($tag)"
            cmp "$W/two_$tag.sam" "$W/ref_$tag.sam" || fail "two-wave != --keep-contained-ext ($tag)"
            for wv in 0 1 2 6; do
                run "w${wv}_$tag" "$t" "$p" "BWA3_EXT_WAVES=$wv" "${flags[@]}"
                cmp "$W/w${wv}_$tag.sam" "$W/ref_$tag.sam" \
                    || fail "staged (BWA3_EXT_WAVES=$wv) != --keep-contained-ext ($tag)"
            done
            sp=$(staged "$W/def_$tag.err" purged)
            rp=$(staged "$W/ref_$tag.err" purged)
            [[ $rp -eq 0 ]] || fail "ref_$tag: --keep-contained-ext ran the staged extension (purged=$rp)"
            total=$((total + sp))
            ok "byte-identity staged == two-wave == --keep-contained-ext at every wave cap ($tag); staged_purged=$sp"
        done
    done
done
[[ $total -gt 0 ]] || fail "the staged extension never purged a seed -- the fixtures do not exercise it"
ok "staged extension exercised: staged_purged=$total"
