#!/usr/bin/env bash
# test/regression/compat_contained_skip_identity.sh
#
# Regression: `--compat` keeps the contained-seed extension skip, and under
# both targets the skip is byte-identical to the reference extension path
# (`--keep-contained-ext`).
#
# The compat policy is proof-based: a target keeps every optimization that is
# byte-identical by construction or proven inside a code-enforced envelope, and
# drops only output shaping. The default staged extension is byte-identical by
# construction (a held-back seed is skipped only when the post-extension purge
# discards it), and the two-wave deferral it replaced (BWA3_EXT_STAGED=0) is
# proven (see mem_skip_contained_ext_sound in src/bwamem.cpp), so `--compat` no
# longer forces the reference path. Every check below runs once per skip: staged
# (the default) and two-wave. This pins three things:
#
#   1. Under `--compat=bwa-mem2` and `--compat=bwa-mem`, the default (skip on)
#      SAM is byte-identical to `--keep-contained-ext`, at -t 1 and -t 3, on
#      the default scoring and on scorings that move every term of the
#      containment test (-A 2 -B 8 -O 8 -E 2, -L 0, -d 3, -w 20) and on -W 200,
#      which drops every chain of a 150 bp read and so drives the chain-filter
#      resurrection that only the bwa-mem2 target reproduces (#310). The reads
#      also include slices of the first bases of contig 0, whose suffix-array
#      walk reaches the sentinel row (the offset the bwa-mem2 target drops,
#      #469), so both known port divergences run with the skip in force.
#   2. The fixture really exercises both halves of each skip: with
#      BWA3_CHAIN_STATS=1 every compat skip run must hold seeds back
#      (staged_deferred, or contained_deferred under two-wave; except
#      --compat=bwa-mem -W 200 on the PE input, where no chain survives) and
#      account for each (skipped + second batch == held back), and over each
#      skip's run set both the seeds skipped (staged_purged /
#      contained_purged) and the seeds extended in the second batch
#      (staged_late / contained_extended) must be > 0; every
#      --keep-contained-ext run must hold back nothing. A fixture that never
#      defers, or never extends, a seed would make (1) vacuous for that half.
#   3. The proof envelope (a >= 0) cannot be left from the CLI: main_mem
#      refuses -A outside 1..127, so the old -A -1 (outside) and -A 0 (inside)
#      legs are now parse refusals. The predicate itself is unit-tested in
#      test/unit/test_skip_contained_envelope.cpp.
#
# Fixture (deterministic, no PRNG): a two-contig reference -- the committed
# phix.fa as contig 0, and a contig assembled from phix slices in which short
# units (24, 40, 60 bp) are planted twice at tandem distances 0, 30 and 300 bp,
# once exactly and once with a single substitution. A read spanning a planted
# unit has one long unique seed and, from re-seeding, a shorter seed for the
# unit on the same diagonal (contained -> deferred) whose other copies fall
# inside the chaining band on a shifted diagonal (the interference guard, at
# and around its .95 length boundary) or far enough away to chain separately.
# SE reads are 150 and 250 bp windows, plus 2-3 kb reads from each contig with
# ~1% substitutions and ~0.2% 1 bp indels (test/fixtures/make_long_reads.awk,
# deterministic across awk implementations). Long reads are rescored by
# mem_flt_chained_seeds, so container/contained visit order can invert and the
# guard sends the seed to the second batch. PE reads
# pair a window with the reverse complement of a downstream window.
#
# Inputs (env vars):
#   BWA_MEM3                  — path to the bwa-mem3 binary under test
#   COMPAT_CONTAINED_PHIX_FA  — phix reference FASTA
#   COMPAT_CONTAINED_WORK_DIR — private scratch directory for this script

set -euo pipefail
# shellcheck source=test/framework/dna.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/dna.sh"
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 COMPAT_CONTAINED_PHIX_FA COMPAT_CONTAINED_WORK_DIR; do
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

W="$COMPAT_CONTAINED_WORK_DIR"
mkdir -p "$W" || fail "create work directory"

# --- Reference: phix + a planted tandem-repeat contig (deterministic). -------
SEQ=$(awk '/^>/{next}{printf "%s",$0}' "$COMPAT_CONTAINED_PHIX_FA" | tr 'acgt' 'ACGT')
[[ ${#SEQ} -ge 5000 ]] || fail "phix reference shorter than expected (${#SEQ} bp)"

# substitute position 1 of a unit with a different base (deterministic swap)
mutate1() {
    local u=$1 b sub
    b=${u:1:1}
    case $b in
        A) sub=C ;;
        C) sub=G ;;
        G) sub=T ;;
        *) sub=A ;;
    esac
    printf '%s%s%s' "${u:0:1}" "$sub" "${u:2}"
}

REP=""
i=0
for U in 24 40 60; do
    for D in 0 30 300; do
        unit=${SEQ:$((1000 + i * 97)):U}
        spacer=${SEQ:3000:D}
        filler=${SEQ:$((4000 + i * 53)):160}
        REP+="${unit}${spacer}${unit}${filler}"
        REP+="${unit}${spacer}$(mutate1 "$unit")${filler}"
        i=$((i + 1))
    done
done
{
    cat "$COMPAT_CONTAINED_PHIX_FA"
    echo ">rep"
    printf '%s\n' "$REP" | fold -w 60
} > "$W/ref.fa"
"$BWA_MEM3" index "$W/ref.fa" > /dev/null 2>&1 || fail "index"

# --- Reads (deterministic slices). --------------------------------------------
QUAL150=$(printf 'I%.0s' $(seq 150))
QUAL250=$(printf 'I%.0s' $(seq 250))

se="$W/se.fq"
: > "$se"
n=0
# 150 bp windows over the repeat contig (stride 23) and phix (stride 37).
for ((off = 0; off + 150 <= ${#REP}; off += 23)); do
    n=$((n + 1))
    printf '@rep150_%04d\n%s\n+\n%s\n' "$n" "${REP:$off:150}" "$QUAL150" >> "$se"
done
for ((off = 0; off + 150 <= ${#SEQ}; off += 37)); do
    n=$((n + 1))
    printf '@phix150_%04d\n%s\n+\n%s\n' "$n" "${SEQ:$off:150}" "$QUAL150" >> "$se"
done
# 250 bp windows over the repeat contig (stride 31); rescoring range.
for ((off = 0; off + 250 <= ${#REP}; off += 31)); do
    n=$((n + 1))
    printf '@rep250_%04d\n%s\n+\n%s\n' "$n" "${REP:$off:250}" "$QUAL250" >> "$se"
done
# 150 bp windows with a 3 bp deletion (gapped extension), reverse strand.
for ((off = 5; off + 153 <= ${#REP}; off += 41)); do
    n=$((n + 1))
    r=${REP:$off:153}
    r="${r:0:70}${r:73}"
    printf '@repdel_%04d\n%s\n+\n%s\n' "$n" "$(dna_revcomp "$r")" "$QUAL150" >> "$se"
done
# Openers of contig 0 (SA sentinel walk) at three offsets and lengths.
for off in 0 1 2; do
    for L in 50 100 150; do
        n=$((n + 1))
        printf '@open_%d_%d\n%s\n+\n%s\n' "$off" "$L" "${SEQ:$off:$L}" "$(printf 'I%.0s' $(seq "$L"))" >> "$se"
    done
done

# 2-3 kb reads with scattered errors, 10 per contig (second-batch extensions).
contig0=$(awk '/^>/{print substr($1, 2); exit}' "$COMPAT_CONTAINED_PHIX_FA")
for c in "$contig0" rep; do
    awk -v NAME="$c" -v SEED=7 -v NREADS=10 -v LMIN=2000 -v LMAX=3000 \
        -f "$HERE/../fixtures/make_long_reads.awk" "$W/ref.fa" >> "$se" || fail "long-read generator"
done

r1="$W/pe_1.fq"
r2="$W/pe_2.fq"
: > "$r1"
: > "$r2"
m=0
for ((off = 0; off + 300 <= ${#REP}; off += 29)); do
    m=$((m + 1))
    printf '@pe_%04d/1\n%s\n+\n%s\n' "$m" "${REP:$off:150}" "$QUAL150" >> "$r1"
    printf '@pe_%04d/2\n%s\n+\n%s\n' "$m" "$(dna_revcomp "${REP:$((off + 150)):150}")" "$QUAL150" >> "$r2"
done
for ((off = 0; off + 300 <= ${#SEQ}; off += 61)); do
    m=$((m + 1))
    printf '@pephix_%04d/1\n%s\n+\n%s\n' "$m" "${SEQ:$off:150}" "$QUAL150" >> "$r1"
    printf '@pephix_%04d/2\n%s\n+\n%s\n' "$m" "$(dna_revcomp "${SEQ:$((off + 150)):150}")" "$QUAL150" >> "$r2"
done
[[ $n -ge 200 && $m -ge 100 ]] || fail "fixture too small (se=$n pe=$m)"

# --- Runs. --------------------------------------------------------------------
# The env arguments for a skip: staged (the default; BWA3_EXT_STAGED, BWA3_EXT_WAVES,
# BWA3_EXT_WIDE_MINLEN and BWA3_P3_FORCE_FALLBACK unset, whatever the caller's environment
# holds) or two-wave (BWA3_EXT_STAGED=0, the other three unset).
mode_env() { # mode_env <staged|twowave> -> env arguments, space-separated (no value may contain whitespace)
    if [[ $1 == staged ]]; then
        echo -u BWA3_EXT_STAGED -u BWA3_EXT_WAVES -u BWA3_EXT_WIDE_MINLEN -u BWA3_P3_FORCE_FALLBACK
    else
        echo -u BWA3_EXT_WAVES -u BWA3_EXT_WIDE_MINLEN -u BWA3_P3_FORCE_FALLBACK BWA3_EXT_STAGED=0
    fi
}
# run <mode> <tag> <input: se|pe> <threads> [flags...]  -> $W/<tag>.sam (no @PG), $W/<tag>.err
run() {
    local mode=$1 tag=$2 in=$3 t=$4
    shift 4
    local -a reads menv
    if [[ $in == se ]]; then reads=("$se"); else reads=("$r1" "$r2"); fi
    read -ra menv <<< "$(mode_env "$mode")"
    env "${menv[@]}" BWA3_CHAIN_STATS=1 "$BWA_MEM3" mem -t "$t" "$@" "$W/ref.fa" "${reads[@]}" \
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

params=("" "-A 2 -B 8 -O 8 -E 2" "-L 0" "-d 3" "-w 20" "-W 200")
for target in bwa-mem2 bwa-mem; do
    for p in "${params[@]}"; do
        # shellcheck disable=SC2206  # word-split the parameter set on purpose
        flags=($p)
        ptag=${p//[^A-Za-z0-9]/}
        for in in se pe; do
            for t in 1 3; do
                tag="${target}_${ptag:-def}_${in}_t${t}"
                # The reference path, which holds nothing back in either mode.
                run staged "keep_$tag" "$in" "$t" --compat="$target" ${flags[@]+"${flags[@]}"} --keep-contained-ext
                for c in staged_deferred contained_deferred; do
                    kd=$(counter "$W/keep_$tag.err" "$c")
                    [[ $kd -eq 0 ]] || fail "$tag: --keep-contained-ext reported $c=$kd (skip not off)"
                done
            done
        done
    done
done
for mode in staged twowave; do
    if [[ $mode == staged ]]; then
        cd_=staged_deferred cp_=staged_purged ce_=staged_late other=contained_deferred
    else
        cd_=contained_deferred cp_=contained_purged ce_=contained_extended other=staged_deferred
    fi
    total_purged=0
    total_extended=0
    for target in bwa-mem2 bwa-mem; do
        for p in "${params[@]}"; do
            # shellcheck disable=SC2206  # word-split the parameter set on purpose
            flags=($p)
            ptag=${p//[^A-Za-z0-9]/}
            for in in se pe; do
                for t in 1 3; do
                    tag="${target}_${ptag:-def}_${in}_t${t}"
                    run "$mode" "skip_${mode}_$tag" "$in" "$t" --compat="$target" ${flags[@]+"${flags[@]}"}
                    cmp -s "$W/skip_${mode}_$tag.sam" "$W/keep_$tag.sam" \
                        || fail "--compat=$target ${p:-defaults} ($in, -t $t, $mode): skip != --keep-contained-ext"
                    grep -q "two-wave contained-seed deferral's byte-identity proof" "$W/skip_${mode}_$tag.err" \
                        && fail "$tag ($mode): the scoring is reported outside the two-wave proof's envelope"
                    d=$(counter "$W/skip_${mode}_$tag.err" "$cd_")
                    pu=$(counter "$W/skip_${mode}_$tag.err" "$cp_")
                    ex=$(counter "$W/skip_${mode}_$tag.err" "$ce_")
                    od=$(counter "$W/skip_${mode}_$tag.err" "$other")
                    [[ $od -eq 0 ]] || fail "$tag ($mode): the other skip ran too ($other=$od)"
                    # -W 200 drops every chain of the 150 bp PE reads; only the bwa-mem2
                    # target resurrects one, so the bwa-mem target has nothing to defer
                    # there (the SE input's longer reads keep chains and still defer).
                    if [[ $p != "-W 200" || $target == bwa-mem2 || $in == se ]]; then
                        [[ $d -gt 0 ]] || fail "$tag ($mode): no seed held back -- fixture does not exercise the skip"
                    fi
                    [[ $((pu + ex)) -eq "$d" ]] || fail "$tag ($mode): $cd_=$d != $cp_=$pu + $ce_=$ex"
                    total_purged=$((total_purged + pu))
                    total_extended=$((total_extended + ex))
                    ok "--compat=$target ${p:-defaults} ($in, -t $t, $mode): byte-identical; held back=$d skipped=$pu second batch=$ex"
                done
            done
        done
    done
    [[ $total_purged -gt 0 ]] || fail "no held-back seed was ever skipped ($mode) -- the skip saved nothing"
    [[ $total_extended -gt 0 ]] || fail "no held-back seed was ever extended ($mode) -- the second batch was never run"
    ok "$mode skip exercised under --compat: skipped=$total_purged second batch=$total_extended"
done

# --- Proof envelope: unreachable from the CLI. --------------------------------
# The envelope (mem_skip_contained_ext_sound: a >= 0) used to be exercised here
# with -A -1 (outside) and -A 0 (inside). main_mem now refuses -A outside
# 1..127, so every scoring the CLI accepts is inside the envelope: the -A 2
# legs above already show the skip deferring seeds and matching the reference
# path at a non-default match score. The predicate's boundary is pinned by
# test/unit/test_skip_contained_envelope.cpp, and the refusals by
# arg_range_validation.sh. Check here only that the old legs are refused before
# any alignment runs.
envelope=(-B 4 -O 6 -E 1 -d 100 -L 5 -U 17)
for badA in -1 0; do
    rc=0
    "$BWA_MEM3" mem --compat=bwa-mem2 -A "$badA" "${envelope[@]}" -t 1 "$W/ref.fa" "$se" \
        > "$W/env_$badA.sam" 2> "$W/env_$badA.err" || rc=$?
    [[ $rc -eq 1 ]] || fail "-A $badA: expected exit 1 (refused at parse), got $rc"
    grep -q 'ERROR: -A match score must be an integer in 1..127' "$W/env_$badA.err" \
        || fail "-A $badA: expected the -A range refusal, got: $(cat "$W/env_$badA.err")"
done
ok "scorings outside the proof envelope are refused at parse (-A -1, -A 0)"

# --- Record-count sanity. -----------------------------------------------------
rc=0
cnt=$(grep -vc '^@' "$W/skip_staged_bwa-mem2_def_se_t1.sam") || rc=$?
[[ $rc -gt 1 ]] && fail "grep read error (status $rc)"
[[ $cnt -ge $n ]] || fail "record count $cnt < $n reads"
ok "record count sanity ($cnt records for $n SE reads)"
