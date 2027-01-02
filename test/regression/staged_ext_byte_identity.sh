#!/usr/bin/env bash
# test/regression/staged_ext_byte_identity.sh
#
# Regression: the staged extension (default on) holds back the seeds that lie on
# the diagonal of an earlier seed of their chain. The post-extension containment
# purge (Pass 3) discards most of them unextended; once it is about to keep one,
# the read's remaining held-back seeds are extended in a second batch (Pass 3 may
# still discard some of those). Its output must be byte-identical to the reference
# path, which extends every seed and then purges (`--keep-contained-ext`), to the
# two-wave contained-seed deferral it replaces (BWA3_EXT_STAGED=0), and to itself
# with nothing held back (BWA3_EXT_WAVES=0). Reads longer than 151 bp hold back
# every seed but their chain's first; BWA3_EXT_WIDE_MINLEN=0 applies that wider
# deferral to every read, and it must match the reference too (also with the
# fallback pause forced, and under --meth). The paused reads can be finished in
# several second batches (BWA3_EXT_WAVES=n, default 3 on aarch64 and 1 elsewhere:
# each wave but the last extends only the seed a read paused on, and only a read
# longer than BWA3_EXT_WIDE_MINLEN takes more than one). 1, 2 and 3 waves must
# match the reference with the wider deferral on every read (BWA3_EXT_WIDE_MINLEN=0),
# where 3 waves must extend fewer seeds late than 1 in total, and with the default
# length on a multi-wave fixture: 40 840 bp reads, each with three 80 bp blocks
# substituted (test/fixtures/make_split_reads.awk, NBLK=3), whose reads pause again
# after each partial wave, so 1, 2 and 3 waves must run increasing numbers of second
# batches and extend decreasing numbers of seeds late, and the default run must
# resolve its held-back seeds exactly as an explicit BWA3_EXT_WAVES=<the build's
# default>. On the 150 bp split reads 1 and 3 waves must extend the same seeds late
# at the default length (they finish in one wave) and fewer at length 0. Under
# --meth, the same layout with 100 bp blocks (converted) must match the reference
# in 1 and 3 waves, with 3 running more second batches and extending fewer seeds
# late. mem.md and performance.md must quote the defaults the runs pin.
#
# The staged extension's fallback pause -- a read whose Pass 3 keeps an alnreg
# with no bounds drops to the original scan, which can read later slots, so the
# deferred seeds ahead are extended first -- is unreachable on real input (a
# kept alnreg always has bounds). BWA3_P3_FORCE_FALLBACK=1 forces it: Pass 3
# treats the first seed it keeps in each read as such an alnreg. That alnreg keeps
# its bounds, so the fallback scan never reads past it into held-back slots: the
# leg checks the pause and resume (byte identity after the resume, the counters),
# not that the pause is needed, which only a truly unbounded kept alnreg would
# show. Under it the staged and the two-wave paths must still match the
# reference; the staged runs must report p3_fallback_reads > 0, staged_full_reads
# > 0 in total, contained_deferred == 0 and staged_deferred == staged_purged +
# staged_late; the two-wave runs must hold nothing back and defer seeds in total.
#
# Every comparison runs at -t 1 and -t 4, in the default mode and under
# --compat=bwa-mem2, on a dup-rich and a low-dup PE fixture, on 2-3 kb SE reads
# with scattered errors and on SE reads whose middle block is substituted. The
# fixtures must really exercise both outcomes: with BWA3_CHAIN_STATS=1 the default
# runs must report staged_purged > 0 (seeds never extended) and staged_late > 0
# (held-back seeds of paused reads, extended in the second batch) in total, the
# reference and BWA3_EXT_WAVES=0 runs must hold back nothing, no staged run may
# take the two-wave deferral (contained_deferred == 0), and the two-wave runs must
# defer seeds (contained_deferred > 0 in total) and hold none back; every staged
# run, the wider-deferral ones included, must account for its held-back seeds
# (deferred == purged + late). A chain that reaches 16 distinct seed diagonals
# answers the held-back test from a hash set: 12 1.8 kb reads with a 1 bp deletion
# every 60 bp match the reference by default (the wider deferral) and, with only the
# same-diagonal rule (BWA3_EXT_WIDE_MINLEN above their length), must reach it
# (staged_hash_chains > 0), match the reference, and hold back exactly the seeds the
# two-wave path defers there (staged_deferred == contained_deferred > 0: on these
# reads every repeated diagonal is a re-seeded copy inside a longer seed on it), so
# a hash set that answers wrong either way fails. A malformed BWA3_EXT_WAVES (x, -1)
# must be reported with the build's default and keep it (on the multi-wave fixture,
# the same SAM and every staged_* counter, second batches and seeds extended late
# included, as an explicit BWA3_EXT_WAVES=<the build's default>), and so must a malformed
# BWA3_EXT_WIDE_MINLEN (reported with 151; the same held-back count as the default
# on 97 bp pairs and on 2-3 kb reads, where 0 and a length above the reads' each
# change it, and with three waves the same late count on 151 bp split reads, where 0
# changes it; there the default must also equal one wave, which a default of 150
# fails). Every run scrubs the caller's BWA3_EXT_STAGED, BWA3_EXT_WAVES,
# BWA3_EXT_WIDE_MINLEN and BWA3_P3_FORCE_FALLBACK before its own settings.
#
# Under --meth the second batch re-derives the extension query and the seed's
# extension score from the converted read, so staged == --keep-contained-ext also
# runs on a --meth index of phix, with the dup-rich PE fixture, the long reads and
# the split reads converted as directional bisulfite reads (read 1 and SE C->T, read
# 2 G->A), at -t 1 and -t 4. Every SE --meth run must hold seeds back (the PE pairs,
# whose only gap is one deletion, give none), the staged runs must run the second
# batch in total, every staged run must account for its held-back seeds, and the
# wider deferral (BWA3_EXT_WIDE_MINLEN=0) must hold back more seeds than the default
# in total (on the pairs, which the default holds none of). The two-wave path is not
# compared under --meth: these converted fixtures give it no strictly contained seed
# (contained_deferred = 0), so that comparison would only set the reference against
# itself.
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
awk -v NAME="$contig" -v SEED=11 -v NREADS=400 -v LEN=150 -v BLK=30 \
    -f "$HERE/../fixtures/make_split_reads.awk" "$W/phix.fa" > "$W/split.fq" \
    || fail "generate split-read fixture" # 400 SE reads, middle 30 bp substituted
awk -v NAME="$contig" -v SEED=13 -v NREADS=40 -v LEN=840 -v BLK=80 -v NBLK=3 \
    -f "$HERE/../fixtures/make_split_reads.awk" "$W/phix.fa" > "$W/waves.fq" \
    || fail "generate multi-wave fixture" # 40 SE 840 bp reads, three 80 bp blocks substituted
awk -v NAME="$contig" -v SEED=11 -v NREADS=400 -v LEN=151 -v BLK=30 \
    -f "$HERE/../fixtures/make_split_reads.awk" "$W/phix.fa" > "$W/split151.fq" \
    || fail "generate 151 bp split-read fixture" # 400 SE reads at the default length

# The staged-extension knobs every run clears from the caller's environment before its own settings.
scrub=(-u BWA3_EXT_STAGED -u BWA3_EXT_WAVES -u BWA3_EXT_WIDE_MINLEN -u BWA3_P3_FORCE_FALLBACK)
run() { # run <tag> <threads> <input: dup|uniq|long|split|split151|waves|drift> <space-separated env assignments or -> [extra flags...]
    local tag=$1 t=$2 in=$3 envs=$4
    shift 4
    local -a reads
    if [[ $in == long || $in == split || $in == split151 || $in == waves || $in == drift ]]; then
        reads=("$W/$in.fq")
    else
        reads=("$W/${in}_1.fq" "$W/${in}_2.fq")
    fi
    local -a e=(BWA3_CHAIN_STATS=1)
    if [[ $envs != - ]]; then
        local -a more
        read -ra more <<< "$envs"
        e+=("${more[@]}")
    fi
    env "${scrub[@]}" "${e[@]}" "$BWA_MEM3" mem -t "$t" "$@" "$W/phix.fa" "${reads[@]}" \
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
# The build's default wave count (EXT_WAVES_DEFAULT): 3 on aarch64, 1 elsewhere.
case $(uname -m) in
    aarch64 | arm64) wdefault=3 ;;
    *) wdefault=1 ;;
esac
# mem.md (the --keep-contained-ext section) and performance.md quote the defaults that the
# runs below pin (151 for BWA3_EXT_WIDE_MINLEN, the wave count above), so a changed default
# fails here until they are updated too.
memdoc=$(tr -s '[:space:]' ' ' < "$HERE/../../docs/src/cli/mem.md") # ignore line wrapping
# shellcheck disable=SC2016 # the backquotes are Markdown code spans in the text searched for
grep -qF 'On a read longer than 151 bp (`BWA3_EXT_WIDE_MINLEN`) it holds back every seed' <<< "$memdoc" \
    || fail "mem.md does not quote the BWA3_EXT_WIDE_MINLEN default (151 bp)"
# shellcheck disable=SC2016 # as above
grep -qF 'On aarch64 a read longer than 151 bp takes up to three second batches (`BWA3_EXT_WAVES`)' <<< "$memdoc" \
    || fail "mem.md does not quote the aarch64 BWA3_EXT_WAVES default (three batches)"
perfdoc="$HERE/../../docs/src/whats-different/performance.md"
grep -qF 'BWA3_EXT_WIDE_MINLEN="…" is not a non-negative integer; using 151.`' "$perfdoc" \
    || fail "performance.md does not quote the BWA3_EXT_WIDE_MINLEN default (151)"
# shellcheck disable=SC2016 # the backquotes are Markdown code spans in the text searched for
grep -qF 'using 3.` on aarch64, `using 1.` on x86' "$perfdoc" \
    || fail "performance.md does not quote the BWA3_EXT_WAVES defaults (3 on aarch64, 1 on x86)"
# A malformed BWA3_EXT_WAVES is reported with the build's default and keeps it. On the
# multi-wave fixture 0 holds nothing back and 1, 2 and 3 waves run different numbers of
# second batches and extend different numbers of seeds late (pinned below), so a
# malformed value must match an explicit BWA3_EXT_WAVES=<the build's default> on every
# staged counter and byte for byte, not merely hold some seeds back.
run "wexp" 1 waves "BWA3_EXT_WAVES=$wdefault"
for bad in x -1; do
    run "wbad$bad" 1 waves "BWA3_EXT_WAVES=$bad"
    grep -q "BWA3_EXT_WAVES=\"$bad\" is not a non-negative integer; using $wdefault\." "$W/wbad$bad.err" \
        || fail "a malformed BWA3_EXT_WAVES ($bad) was not reported with the build's default ($wdefault)"
    cmp "$W/wbad$bad.sam" "$W/wexp.sam" \
        || fail "a malformed BWA3_EXT_WAVES ($bad) != BWA3_EXT_WAVES=$wdefault (waves)"
    wbc=$(counter "$W/wbad$bad.err" contained_deferred)
    [[ $wbc -eq 0 ]] || fail "wbad$bad: the two-wave deferral ran on a staged run (contained_deferred=$wbc)"
    wbd=$(counter "$W/wbad$bad.err" staged_deferred)
    [[ $wbd -gt 0 ]] || fail "a malformed BWA3_EXT_WAVES ($bad) held no seed back, as 0 does (staged_deferred=$wbd)"
    for c in deferred purged late batches full_reads hash_chains; do
        bv=$(counter "$W/wbad$bad.err" "staged_$c")
        ev=$(counter "$W/wexp.err" "staged_$c")
        [[ $bv -eq $ev ]] \
            || fail "a malformed BWA3_EXT_WAVES ($bad) did not keep the default: staged_$c=$bv, BWA3_EXT_WAVES=$wdefault gives $ev"
    done
    ok "malformed BWA3_EXT_WAVES=$bad reported, default kept (staged_deferred=$wbd, staged_late=$(counter "$W/wexp.err" staged_late), staged_batches=$(counter "$W/wexp.err" staged_batches))"
done
# A malformed BWA3_EXT_WIDE_MINLEN is reported and keeps the default length (151): on the
# 97 bp dup-rich pairs it must not read as 0 (every read held back wider), and on the 2-3 kb
# long reads it must not turn the wider deferral off.
run "mldef_dup" 1 dup -
run "mlzero_dup" 1 dup BWA3_EXT_WIDE_MINLEN=0
run "mldef_long" 1 long -
run "mloff_long" 1 long BWA3_EXT_WIDE_MINLEN=1000000
mds=$(counter "$W/mldef_dup.err" staged_deferred)
mdl=$(counter "$W/mldef_long.err" staged_deferred)
mzd=$(counter "$W/mlzero_dup.err" staged_deferred)
mol=$(counter "$W/mloff_long.err" staged_deferred)
[[ $mzd -gt $mds ]] \
    || fail "BWA3_EXT_WIDE_MINLEN=0 held back no more seeds ($mzd) than the default ($mds) on the dup-rich pairs"
[[ $mol -lt $mdl ]] \
    || fail "BWA3_EXT_WIDE_MINLEN=1000000 held back no fewer seeds ($mol) than the default ($mdl) on the long reads"
for bad in x -1; do
    for rs in dup long; do
        run "mlbad${bad}_$rs" 1 "$rs" "BWA3_EXT_WIDE_MINLEN=$bad"
        grep -q "BWA3_EXT_WIDE_MINLEN=\"$bad\" is not a non-negative integer; using 151\." "$W/mlbad${bad}_$rs.err" \
            || fail "a malformed BWA3_EXT_WIDE_MINLEN ($bad) was not reported with the documented default (151)"
        mbd=$(counter "$W/mlbad${bad}_$rs.err" staged_deferred)
        mdd=$(counter "$W/mldef_$rs.err" staged_deferred)
        [[ $mbd -eq $mdd ]] \
            || fail "a malformed BWA3_EXT_WIDE_MINLEN ($bad) did not keep the default on the $rs reads (staged_deferred=$mbd, default $mdd)"
    done
    ok "malformed BWA3_EXT_WIDE_MINLEN=$bad reported, default kept"
done
# The same length keeps a read of at most that many bases to one second batch. On 151 bp
# split reads (the default length) with three waves allowed, the default keeps them to
# one, as an explicit single wave does, and 0 does not (fewer seeds extended late), so a
# default of 150 or less fails here; a malformed value, which must keep the default,
# must extend as many seeds late as the default does.
run "mldef_s151" 1 split151 BWA3_EXT_WAVES=3
run "mlone_s151" 1 split151 BWA3_EXT_WAVES=1
run "mlzero_s151" 1 split151 "BWA3_EXT_WAVES=3 BWA3_EXT_WIDE_MINLEN=0"
msl=$(counter "$W/mldef_s151.err" staged_late)
m1l=$(counter "$W/mlone_s151.err" staged_late)
mzl=$(counter "$W/mlzero_s151.err" staged_late)
[[ $msl -eq $m1l ]] \
    || fail "151 bp reads took a later wave at the default BWA3_EXT_WIDE_MINLEN (staged_late $msl, one wave $m1l)"
[[ $mzl -lt $msl ]] \
    || fail "BWA3_EXT_WIDE_MINLEN=0 did not let the 151 bp reads take a later wave (staged_late $mzl, default $msl)"
for bad in x -1; do
    run "mlbad${bad}_s151" 1 split151 "BWA3_EXT_WAVES=3 BWA3_EXT_WIDE_MINLEN=$bad"
    grep -q "BWA3_EXT_WIDE_MINLEN=\"$bad\" is not a non-negative integer; using 151\." "$W/mlbad${bad}_s151.err" \
        || fail "a malformed BWA3_EXT_WIDE_MINLEN ($bad) was not reported with the documented default (151)"
    mbl=$(counter "$W/mlbad${bad}_s151.err" staged_late)
    [[ $mbl -eq $msl ]] \
        || fail "a malformed BWA3_EXT_WIDE_MINLEN ($bad) did not keep the 151 bp reads to one wave (staged_late=$mbl, default $msl)"
done
ok "151 bp reads finish in one second batch at the default and with a malformed BWA3_EXT_WIDE_MINLEN (staged_late=$msl, 0 gives $mzl)"
# Drifting deletions: a 1 bp deletion every 60 bp moves each exact piece of a read
# to the next diagonal, so its chain reaches 16 distinct diagonals and the
# held-back test moves from the scan to the hash set (staged_hash_chains). These
# reads are longer than 151 bp, so by default every seed but a chain's first is
# held back and the diagonal test never runs; the sd_ runs turn the wider
# deferral off (BWA3_EXT_WIDE_MINLEN above the read length) to reach the hash set.
awk -v NAME="$contig" '/^>/ { cur = substr($1, 2); next }
    cur == NAME { seq = seq toupper($0) }
    END {
        for (k = 0; k < 12; k++) {
            s = substr(seq, 1 + k * 280, 1830); o = ""
            for (i = 1; i <= length(s); i++) if (i % 61 != 0) o = o substr(s, i, 1)
            q = ""; for (i = 1; i <= length(o); i++) q = q "I"
            printf "@drift_%d\n%s\n+\n%s\n", k, o, q
        }
    }' "$W/phix.fa" > "$W/drift.fq" || fail "generate drifting-deletion fixture"
hash=0
drdef=0
for t in 1 4; do
    run "ref_drift_t$t" "$t" drift - --keep-contained-ext
    run "def_drift_t$t" "$t" drift -
    run "sd_drift_t$t" "$t" drift BWA3_EXT_WIDE_MINLEN=1000000
    run "two_drift_t$t" "$t" drift BWA3_EXT_STAGED=0
    cmp "$W/def_drift_t$t.sam" "$W/ref_drift_t$t.sam" || fail "staged != --keep-contained-ext (drift, -t $t)"
    cmp "$W/sd_drift_t$t.sam" "$W/ref_drift_t$t.sam" \
        || fail "staged, same-diagonal rule only != --keep-contained-ext (drift, -t $t)"
    cmp "$W/two_drift_t$t.sam" "$W/ref_drift_t$t.sam" || fail "two-wave != --keep-contained-ext (drift, -t $t)"
    hc=$(counter "$W/sd_drift_t$t.err" staged_hash_chains)
    hash=$((hash + hc))
    rd=$(counter "$W/ref_drift_t$t.err" staged_deferred)
    [[ $rd -eq 0 ]] || fail "ref_drift_t$t: --keep-contained-ext held seeds back (staged_deferred=$rd)"
    td=$(counter "$W/two_drift_t$t.err" staged_deferred)
    [[ $td -eq 0 ]] || fail "two_drift_t$t: the staged extension held seeds back under BWA3_EXT_STAGED=0 (staged_deferred=$td)"
    tc=$(counter "$W/two_drift_t$t.err" contained_deferred)
    for r in def sd; do
        dd=$(counter "$W/${r}_drift_t$t.err" staged_deferred)
        dp=$(counter "$W/${r}_drift_t$t.err" staged_purged)
        dl=$(counter "$W/${r}_drift_t$t.err" staged_late)
        dc=$(counter "$W/${r}_drift_t$t.err" contained_deferred)
        [[ $dc -eq 0 ]] || fail "${r}_drift_t$t: the two-wave deferral ran on a staged run (contained_deferred=$dc)"
        [[ $dd -eq $((dp + dl)) ]] || fail "${r}_drift_t$t: held back $dd != purged $dp + second batch $dl"
    done
    # Every repeated diagonal on these reads is a re-seeded copy inside a longer seed on it, so the
    # hash set must hold back exactly the seeds the two-wave path defers: a set that misses a seen
    # diagonal holds back too few, one that reports an unseen one too many.
    dd=$(counter "$W/sd_drift_t$t.err" staged_deferred)
    [[ $dd -eq $tc ]] || fail "sd_drift_t$t: the hash set held back $dd seeds, the two-wave path deferred $tc"
    drdef=$((drdef + dd))
done
[[ $hash -gt 0 ]] || fail "no chain reached the staged extension's hash set -- the drift fixture does not exercise it"
[[ $drdef -gt 0 ]] || fail "the drift fixture held no seed back -- the hash set's answers are not exercised"
ok "byte-identity staged (default and same-diagonal rule only) == two-wave == --keep-contained-ext (drifting deletions); staged_hash_chains=$hash staged_deferred=$drdef"
# staged <err-file> <name>  -> the value of staged_<name> on the [chain-stats] line
staged() { counter "$1" "staged_$2"; }

# fallback <err-file>  -> the value of p3_fallback_reads on the [chain-stats] line
fallback() { counter "$1" p3_fallback_reads; }

total=0
late=0
twodef=0
ffull=0
fftwodef=0
wdef=0
wv1l=0
wv3l=0
for t in 1 4; do
    for p in dup uniq long split; do
        for mode in default compat; do
            flags=()
            [[ $mode == compat ]] && flags=(--compat=bwa-mem2)
            tag="${p}_t${t}_${mode}"
            run "ref_$tag" "$t" "$p" - ${flags[@]+"${flags[@]}"} --keep-contained-ext
            run "def_$tag" "$t" "$p" - ${flags[@]+"${flags[@]}"}
            run "two_$tag" "$t" "$p" BWA3_EXT_STAGED=0 ${flags[@]+"${flags[@]}"}
            cmp "$W/def_$tag.sam" "$W/ref_$tag.sam" || fail "staged != --keep-contained-ext ($tag)"
            cmp "$W/two_$tag.sam" "$W/ref_$tag.sam" || fail "two-wave != --keep-contained-ext ($tag)"
            run "w0_$tag" "$t" "$p" BWA3_EXT_WAVES=0 ${flags[@]+"${flags[@]}"}
            cmp "$W/w0_$tag.sam" "$W/ref_$tag.sam" \
                || fail "staged (BWA3_EXT_WAVES=0) != --keep-contained-ext ($tag)"
            run "wide_$tag" "$t" "$p" BWA3_EXT_WIDE_MINLEN=0 ${flags[@]+"${flags[@]}"}
            cmp "$W/wide_$tag.sam" "$W/ref_$tag.sam" \
                || fail "staged with every read's wider deferral (BWA3_EXT_WIDE_MINLEN=0) != --keep-contained-ext ($tag)"
            wd=$(staged "$W/wide_$tag.err" deferred)
            dd=$(staged "$W/def_$tag.err" deferred)
            [[ $wd -ge $dd ]] || fail "wide_$tag: the wider deferral held back fewer seeds ($wd) than the default ($dd)"
            wdef=$((wdef + wd - dd))
            run "ffwide_$tag" "$t" "$p" "BWA3_P3_FORCE_FALLBACK=1 BWA3_EXT_WIDE_MINLEN=0" ${flags[@]+"${flags[@]}"}
            cmp "$W/ffwide_$tag.sam" "$W/ref_$tag.sam" \
                || fail "wider deferral with Pass 3 forced into its fallback scan != --keep-contained-ext ($tag)"
            # Paused reads finished in 1, 2 and 3 second batches (BWA3_EXT_WAVES=n): each
            # wave but the last extends only the seed a read paused on, so a later wave can
            # purge deferred seeds the earlier ones did not.
            for nw in 1 2 3; do
                run "wv${nw}_$tag" "$t" "$p" "BWA3_EXT_WAVES=$nw BWA3_EXT_WIDE_MINLEN=0" ${flags[@]+"${flags[@]}"}
                cmp "$W/wv${nw}_$tag.sam" "$W/ref_$tag.sam" \
                    || fail "staged in $nw second batches (BWA3_EXT_WAVES=$nw, wider deferral) != --keep-contained-ext ($tag)"
            done
            wv1l=$((wv1l + $(staged "$W/wv1_$tag.err" late)))
            wv3l=$((wv3l + $(staged "$W/wv3_$tag.err" late)))
            run "ffwv_$tag" "$t" "$p" "BWA3_P3_FORCE_FALLBACK=1 BWA3_EXT_WAVES=3 BWA3_EXT_WIDE_MINLEN=0" ${flags[@]+"${flags[@]}"}
            cmp "$W/ffwv_$tag.sam" "$W/ref_$tag.sam" \
                || fail "staged in 3 second batches with Pass 3 forced into its fallback scan != --keep-contained-ext ($tag)"
            wvs=()
            if [[ $p == split ]]; then
                # These 150 bp reads are no longer than the default BWA3_EXT_WIDE_MINLEN, so
                # they finish in one wave whatever BWA3_EXT_WAVES is; only a shorter length
                # (0, the wv legs) lets them take the later waves.
                for nw in 1 3; do
                    run "wvd${nw}_$tag" "$t" "$p" "BWA3_EXT_WAVES=$nw" ${flags[@]+"${flags[@]}"}
                    cmp "$W/wvd${nw}_$tag.sam" "$W/ref_$tag.sam" \
                        || fail "staged in $nw second batches (BWA3_EXT_WAVES=$nw) != --keep-contained-ext ($tag)"
                done
                wvs=(wvd1 wvd3)
                l1=$(staged "$W/wvd1_$tag.err" late)
                l3=$(staged "$W/wvd3_$tag.err" late)
                lw=$(staged "$W/wv3_$tag.err" late)
                [[ $l3 -eq $l1 ]] \
                    || fail "wvd3_$tag: 150 bp reads took a later wave at the default BWA3_EXT_WIDE_MINLEN (staged_late $l3, one wave $l1)"
                [[ $lw -lt $l3 ]] \
                    || fail "wv3_$tag: BWA3_EXT_WIDE_MINLEN=0 did not let the 150 bp reads take a later wave (staged_late $lw, default length $l3)"
            fi
            for o in wv1 wv2 wv3 ffwv ${wvs[@]+"${wvs[@]}"}; do
                od=$(staged "$W/${o}_$tag.err" deferred)
                op=$(staged "$W/${o}_$tag.err" purged)
                ol=$(staged "$W/${o}_$tag.err" late)
                [[ $od -eq $((op + ol)) ]] || fail "${o}_$tag: held back $od != purged $op + second batch $ol"
                oc=$(counter "$W/${o}_$tag.err" contained_deferred)
                [[ $oc -eq 0 ]] || fail "${o}_$tag: the two-wave deferral ran on a staged run (contained_deferred=$oc)"
            done
            [[ $(fallback "$W/ffwv_$tag.err") -gt 0 ]] \
                || fail "ffwv_$tag: BWA3_P3_FORCE_FALLBACK=1 sent no read to the fallback scan"
            run "ff_$tag" "$t" "$p" BWA3_P3_FORCE_FALLBACK=1 ${flags[@]+"${flags[@]}"}
            cmp "$W/ff_$tag.sam" "$W/ref_$tag.sam" \
                || fail "staged with Pass 3 forced into its fallback scan != --keep-contained-ext ($tag)"
            run "fftwo_$tag" "$t" "$p" "BWA3_P3_FORCE_FALLBACK=1 BWA3_EXT_STAGED=0" ${flags[@]+"${flags[@]}"}
            cmp "$W/fftwo_$tag.sam" "$W/ref_$tag.sam" \
                || fail "two-wave with Pass 3 forced into its fallback scan != --keep-contained-ext ($tag)"
            [[ $(fallback "$W/fftwo_$tag.err") -gt 0 ]] \
                || fail "fftwo_$tag: BWA3_P3_FORCE_FALLBACK=1 sent no read to the fallback scan"
            ffr=$(fallback "$W/ff_$tag.err")
            [[ $ffr -gt 0 ]] || fail "ff_$tag: BWA3_P3_FORCE_FALLBACK=1 sent no read to the fallback scan"
            fff=$(staged "$W/ff_$tag.err" full_reads)
            ffd=$(staged "$W/ff_$tag.err" deferred)
            ffp=$(staged "$W/ff_$tag.err" purged)
            ffl=$(staged "$W/ff_$tag.err" late)
            [[ $ffd -eq $((ffp + ffl)) ]] || fail "ff_$tag: held back $ffd != purged $ffp + second batch $ffl"
            ffc=$(counter "$W/ff_$tag.err" contained_deferred)
            [[ $ffc -eq 0 ]] || fail "ff_$tag: the two-wave deferral ran on a staged run (contained_deferred=$ffc)"
            ftd=$(staged "$W/fftwo_$tag.err" deferred)
            [[ $ftd -eq 0 ]] || fail "fftwo_$tag: the staged extension held seeds back under BWA3_EXT_STAGED=0 (deferred=$ftd)"
            ftc=$(counter "$W/fftwo_$tag.err" contained_deferred)
            fftwodef=$((fftwodef + ftc))
            ffull=$((ffull + fff))
            dfull=$(staged "$W/def_$tag.err" full_reads)
            [[ $dfull -eq 0 ]] || fail "def_$tag: a read entered the fallback pause without the knob (staged_full_reads=$dfull)"
            sp=$(staged "$W/def_$tag.err" purged)
            sl=$(staged "$W/def_$tag.err" late)
            sd=$(staged "$W/def_$tag.err" deferred)
            [[ $sd -eq $((sp + sl)) ]] || fail "def_$tag: held back $sd != purged $sp + second batch $sl"
            for o in ref w0 two; do
                od=$(staged "$W/${o}_$tag.err" deferred)
                [[ $od -eq 0 ]] || fail "${o}_$tag: the staged extension held seeds back (deferred=$od)"
            done
            for o in def w0 wide ffwide; do
                oc=$(counter "$W/${o}_$tag.err" contained_deferred)
                [[ $oc -eq 0 ]] || fail "${o}_$tag: the two-wave deferral ran on a staged run (contained_deferred=$oc)"
            done
            for o in wide ffwide; do
                od=$(staged "$W/${o}_$tag.err" deferred)
                op=$(staged "$W/${o}_$tag.err" purged)
                ol=$(staged "$W/${o}_$tag.err" late)
                [[ $od -eq $((op + ol)) ]] || fail "${o}_$tag: held back $od != purged $op + second batch $ol"
            done
            [[ $(fallback "$W/ffwide_$tag.err") -gt 0 ]] \
                || fail "ffwide_$tag: BWA3_P3_FORCE_FALLBACK=1 sent no read to the fallback scan"
            tc=$(counter "$W/two_$tag.err" contained_deferred)
            twodef=$((twodef + tc))
            total=$((total + sp))
            late=$((late + sl))
            ok "byte-identity staged == two-wave == --keep-contained-ext ($tag); staged_purged=$sp staged_late=$sl"
        done
    done
done
[[ $total -gt 0 ]] || fail "the staged extension never purged a seed -- the fixtures do not exercise it"
[[ $late -gt 0 ]] || fail "the staged extension never ran its second batch -- the fixtures do not exercise it"
[[ $twodef -gt 0 ]] || fail "BWA3_EXT_STAGED=0 never deferred a seed -- the two-wave legs do not exercise it"
[[ $fftwodef -gt 0 ]] || fail "BWA3_EXT_STAGED=0 never deferred a seed under BWA3_P3_FORCE_FALLBACK=1"
[[ $wdef -gt 0 ]] || fail "BWA3_EXT_WIDE_MINLEN=0 never held back more seeds than the default -- the wider deferral is not exercised"
[[ $wv3l -lt $wv1l ]] || fail "BWA3_EXT_WAVES=3 extended no fewer seeds late ($wv3l) than one second batch ($wv1l) -- the later waves are not exercised"
[[ $ffull -gt 0 ]] || fail "BWA3_P3_FORCE_FALLBACK=1 never paused a read for the fallback scan -- the fallback pause is not exercised"
ok "staged extension exercised: staged_purged=$total staged_late=$late staged_full_reads(forced)=$ffull"

# --- Several second batches at the default length. ----------------------------------
# The waves fixture's 840 bp reads each carry three 80 bp substituted blocks, so a chain
# holds four exact pieces whose extensions cannot cross a block. They are longer than
# BWA3_EXT_WIDE_MINLEN, so every piece's seed but the chain's first is held back and Pass
# 3 keeps one piece after another: a read finished in partial waves pauses again after
# each, so 2 and 3 waves must run more second batches than 1 and 2, and each partial
# wave lets Pass 3 purge seeds inside the piece just extended that a single second batch
# extends, so 3 waves must extend fewer seeds late than 2, and 2 fewer than 1. The default
# run must resolve its held-back seeds exactly as BWA3_EXT_WAVES=<the build's default>.
mwl=(0 0 0 0)
mwb=(0 0 0 0)
for t in 1 4; do
    for mode in default compat; do
        flags=()
        [[ $mode == compat ]] && flags=(--compat=bwa-mem2)
        tag="waves_t${t}_${mode}"
        run "ref_$tag" "$t" waves - ${flags[@]+"${flags[@]}"} --keep-contained-ext
        run "def_$tag" "$t" waves - ${flags[@]+"${flags[@]}"}
        cmp "$W/def_$tag.sam" "$W/ref_$tag.sam" || fail "staged != --keep-contained-ext ($tag)"
        for nw in 1 2 3; do
            run "wvd${nw}_$tag" "$t" waves "BWA3_EXT_WAVES=$nw" ${flags[@]+"${flags[@]}"}
            cmp "$W/wvd${nw}_$tag.sam" "$W/ref_$tag.sam" \
                || fail "staged in $nw second batches (BWA3_EXT_WAVES=$nw) != --keep-contained-ext ($tag)"
        done
        for o in def wvd1 wvd2 wvd3; do
            od=$(staged "$W/${o}_$tag.err" deferred)
            op=$(staged "$W/${o}_$tag.err" purged)
            ol=$(staged "$W/${o}_$tag.err" late)
            [[ $od -eq $((op + ol)) ]] || fail "${o}_$tag: held back $od != purged $op + second batch $ol"
            oc=$(counter "$W/${o}_$tag.err" contained_deferred)
            [[ $oc -eq 0 ]] || fail "${o}_$tag: the two-wave deferral ran on a staged run (contained_deferred=$oc)"
        done
        for c in deferred purged late batches; do
            dv=$(staged "$W/def_$tag.err" "$c")
            ev=$(staged "$W/wvd${wdefault}_$tag.err" "$c")
            [[ $dv -eq $ev ]] \
                || fail "def_$tag: staged_$c=$dv, but BWA3_EXT_WAVES=$wdefault (this build's default) gives $ev"
        done
        for nw in 1 2 3; do
            mwl[nw]=$((mwl[nw] + $(staged "$W/wvd${nw}_$tag.err" late)))
            mwb[nw]=$((mwb[nw] + $(staged "$W/wvd${nw}_$tag.err" batches)))
        done
        ok "byte-identity staged in 1, 2 and 3 second batches == --keep-contained-ext ($tag)"
    done
done
[[ ${mwb[1]} -lt ${mwb[2]} && ${mwb[2]} -lt ${mwb[3]} ]] \
    || fail "second batches run by 1, 2 and 3 waves: ${mwb[1]}, ${mwb[2]}, ${mwb[3]} -- no read paused again after a partial wave"
[[ ${mwl[3]} -lt ${mwl[2]} && ${mwl[2]} -lt ${mwl[1]} ]] \
    || fail "seeds extended late by 1, 2 and 3 waves: ${mwl[1]}, ${mwl[2]}, ${mwl[3]} -- the partial waves purged nothing more"
ok "several second batches exercised: staged_batches ${mwb[1]}/${mwb[2]}/${mwb[3]}, staged_late ${mwl[1]}/${mwl[2]}/${mwl[3]} for 1/2/3 waves"

# --- --meth: the second batch on converted reads. ---------------------------------
cp "$W/phix.fa" "$W/mphix.fa" || fail "copy reference for --meth"
"$BWA_MEM3" index --meth "$W/mphix.fa" > /dev/null 2>&1 || fail "index --meth"
conv() { # conv <in.fq> <out.fq> <from> <to>: convert the sequence lines only
    awk -v f="$3" -v t="$4" 'NR % 4 == 2 { gsub(f, t) } { print }' "$1" > "$2" || fail "convert $1"
}
conv "$W/dup_1.fq" "$W/mdup_1.fq" C T
conv "$W/dup_2.fq" "$W/mdup_2.fq" G A
conv "$W/split.fq" "$W/msplit.fq" C T
conv "$W/long.fq" "$W/mlong.fq" C T
# The waves layout with 100 bp blocks: converted, three 80 bp blocks let the extensions
# cross often enough that no read pauses twice.
awk -v NAME="$contig" -v SEED=13 -v NREADS=40 -v LEN=900 -v BLK=100 -v NBLK=3 \
    -f "$HERE/../fixtures/make_split_reads.awk" "$W/phix.fa" > "$W/waves100.fq" \
    || fail "generate the --meth multi-wave fixture"
conv "$W/waves100.fq" "$W/mwaves.fq" C T
mrun() { # mrun <tag> <threads> <input: dup|long|split|waves> <space-separated env assignments or -> [extra flags...]
    local tag=$1 t=$2 in=$3 envs=$4
    shift 4
    local -a reads e=(BWA3_CHAIN_STATS=1)
    if [[ $in == dup ]]; then reads=("$W/mdup_1.fq" "$W/mdup_2.fq"); else reads=("$W/m$in.fq"); fi
    if [[ $envs != - ]]; then
        local -a more
        read -ra more <<< "$envs"
        e+=("${more[@]}")
    fi
    env "${scrub[@]}" "${e[@]}" "$BWA_MEM3" mem --meth -t "$t" "$@" "$W/mphix.fa" "${reads[@]}" \
        2> "$W/$tag.err" | grep -v '^@PG' > "$W/$tag.sam" \
        || fail "$tag: mem --meth run failed"
    [[ "$(grep -cv '^@' "$W/$tag.sam" || true)" -gt 0 ]] || fail "$tag: no alignment records"
}
mtotal=0
mlate=0
mwdef=0
for t in 1 4; do
    for p in dup long split; do
        tag="meth_${p}_t${t}"
        mrun "ref_$tag" "$t" "$p" - --keep-contained-ext
        mrun "def_$tag" "$t" "$p" -
        mrun "wide_$tag" "$t" "$p" BWA3_EXT_WIDE_MINLEN=0
        cmp "$W/wide_$tag.sam" "$W/ref_$tag.sam" || fail "staged with the wider deferral != --keep-contained-ext ($tag)"
        cmp "$W/def_$tag.sam" "$W/ref_$tag.sam" || fail "staged != --keep-contained-ext ($tag)"
        od=$(staged "$W/ref_$tag.err" deferred)
        [[ $od -eq 0 ]] || fail "ref_$tag: the staged extension held seeds back (deferred=$od)"
        sd=$(staged "$W/def_$tag.err" deferred)
        sp=$(staged "$W/def_$tag.err" purged)
        sl=$(staged "$W/def_$tag.err" late)
        [[ $p == dup || $sd -gt 0 ]] || fail "def_$tag: no seed held back under --meth"
        for o in def wide; do
            od=$(staged "$W/${o}_$tag.err" deferred)
            op=$(staged "$W/${o}_$tag.err" purged)
            ol=$(staged "$W/${o}_$tag.err" late)
            [[ $od -eq $((op + ol)) ]] || fail "${o}_$tag: held back $od != purged $op + second batch $ol"
            mc=$(counter "$W/${o}_$tag.err" contained_deferred)
            [[ $mc -eq 0 ]] || fail "${o}_$tag: the two-wave deferral ran on a staged run (contained_deferred=$mc)"
        done
        wd=$(staged "$W/wide_$tag.err" deferred)
        [[ $wd -ge $sd ]] || fail "wide_$tag: the wider deferral held back fewer seeds ($wd) than the default ($sd)"
        mwdef=$((mwdef + wd - sd))
        mtotal=$((mtotal + sp))
        mlate=$((mlate + sl))
        ok "byte-identity staged == --keep-contained-ext ($tag); staged_purged=$sp staged_late=$sl"
    done
done
[[ $mtotal -gt 0 ]] || fail "the staged extension never purged a seed under --meth"
[[ $mlate -gt 0 ]] || fail "the staged extension never ran its second batch under --meth"
[[ $mwdef -gt 0 ]] || fail "BWA3_EXT_WIDE_MINLEN=0 never held back more seeds than the default under --meth"
ok "staged extension exercised under --meth: staged_purged=$mtotal staged_late=$mlate"
# Several second batches under --meth, on the converted waves reads: 3 waves must run
# more second batches than 1 (a read paused again after a partial wave) and extend fewer
# seeds late.
mml=(0 0 0 0)
mmb=(0 0 0 0)
for t in 1 4; do
    tag="meth_waves_t$t"
    mrun "ref_$tag" "$t" waves - --keep-contained-ext
    for nw in 1 3; do
        mrun "wvd${nw}_$tag" "$t" waves "BWA3_EXT_WAVES=$nw"
        cmp "$W/wvd${nw}_$tag.sam" "$W/ref_$tag.sam" \
            || fail "staged in $nw second batches (BWA3_EXT_WAVES=$nw) != --keep-contained-ext ($tag)"
        od=$(staged "$W/wvd${nw}_$tag.err" deferred)
        op=$(staged "$W/wvd${nw}_$tag.err" purged)
        ol=$(staged "$W/wvd${nw}_$tag.err" late)
        [[ $od -eq $((op + ol)) ]] || fail "wvd${nw}_$tag: held back $od != purged $op + second batch $ol"
        mml[nw]=$((mml[nw] + ol))
        mmb[nw]=$((mmb[nw] + $(staged "$W/wvd${nw}_$tag.err" batches)))
    done
    ok "byte-identity staged in 1 and 3 second batches == --keep-contained-ext ($tag)"
done
[[ ${mmb[1]} -lt ${mmb[3]} ]] \
    || fail "under --meth 3 waves ran no more second batches (${mmb[3]}) than 1 (${mmb[1]}) -- no read paused again"
[[ ${mml[3]} -lt ${mml[1]} ]] \
    || fail "under --meth 3 waves extended no fewer seeds late (${mml[3]}) than 1 (${mml[1]})"
ok "several second batches exercised under --meth: staged_batches ${mmb[1]}/${mmb[3]}, staged_late ${mml[1]}/${mml[3]} for 1/3 waves"
