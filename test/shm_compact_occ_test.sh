#!/usr/bin/env bash
# End-to-end regression for the compact checkpoint layout in shared memory
# (`shm --compact-occ`), on the phix index. A staged index is attached in
# whichever layout it holds; --compact-occ and BWA3_COMPACT_OCC choose the
# layout of a disk load only.
#   A. a segment staged with --compact-occ is listed as `compact`, a
#      `mem --compact-occ` run attaches it quietly, and its SAM is
#      byte-identical to a disk-loaded default run (also under
#      --compat=bwa-mem2);
#   B. a run that requested no layout attaches it too, with an [M::] note;
#      BWA3_COMPACT_OCC=1 attaches it quietly, and BWA3_COMPACT_OCC=0 (the
#      default layout, requested) attaches it with a [W::] line, as do
#      `mem --low-memory` and BWA3_LOW_MEMORY=1 (without reading a .tsa16: these
#      low-memory runs, here and in D, use a private copy of the index with none);
#   C. staging the default layout over it fails (one layout per index);
#   D. the converse: a default segment is attached quietly by a default run,
#      and with a [W::] line by `mem --compact-occ`, BWA3_COMPACT_OCC=1,
#      `mem --low-memory` and BWA3_LOW_MEMORY=1;
#      `shm --compact-occ` over it fails;
#   E. `shm` does not read BWA3_COMPACT_OCC: with it set, `shm` stages the
#      default layout, and `shm -u` is not refused; restaging that index with
#      the same -u is a no-op, and with a denser -u (SA rate) fails;
#   F. `shm --compact-occ` with -u (any value), -l or -d is refused;
#   G. a seed-only `shm --meth --compact-occ` stage, attached by
#      `mem --meth`, gives the disk-loaded run's SAM;
#   H. `shm --low-memory` (after `tsa16`) is listed as `compact tsa16`, and
#      is attached by `mem --low-memory` quietly, by a run that requested no
#      layout with an [M::] note, and by `mem --compact-occ` and
#      BWA3_LOW_MEMORY=0 with a [W::] line, all with the disk-loaded default
#      run's SAM; `shm` does not read BWA3_LOW_MEMORY, and `shm --low-memory`
#      over a compact segment, without <idxbase>.tsa16, or with -u, -l or -d
#      fails, staging nothing; and `index --low-memory` of another index with
#      the staged one's file name is refused before it writes any index file;
#   I. `shm -t 2` warns that the threads are unused only when nothing takes
#      them: with BWA3_BWTSEED_JUMP=0 (or 00), and not with --compact-occ (the
#      compact conversion takes them), nor without the variable or with an
#      invalid value (the seed jump table build takes them; the value is
#      reported once).
# Every attached run, in each layout, uses the seed jump table staged in the
# segment (its `* seed jump table (depth N) attached from shm` line).
# (`shm --huge-pages` with either compact layout: shm_stage_test, cases 13b, h14,
# h15 and h16; its seed jump table fallback and stage state: shm_seed_jump_test.)
# @PG is excluded from the comparisons (its CL: records argv).

set -euo pipefail
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
cd "$SCRIPT_DIR/.."

BIN=${BIN:-./bwa-mem3}
PREFIX=test/fixtures/phix.fa
READS=test/fixtures/reads.fa

if [[ ! -x "$BIN" ]]; then
    echo "FAIL: $BIN not built. Run 'make -j4' first." >&2
    exit 2
fi

# `shm -d` drops every index staged on the host. Refuse (SKIP) unless the
# registry is empty or holds only this test's own indices.
# shellcheck source=test/framework/shm_registry_guard.sh
source "$SCRIPT_DIR/framework/shm_registry_guard.sh"
# shellcheck source=test/framework/shm_test_helpers.sh
source "$SCRIPT_DIR/framework/shm_test_helpers.sh"
shm_registry_guard "$BIN" shm_compact_occ_test phix.fa ref.fa.meth lm.fa

need_index=0
for ext in .amb .ann .bwt.2bit.64 .pac; do
    if [[ ! -s "${PREFIX}${ext}" ]]; then
        need_index=1
        break
    fi
done
if [[ "$need_index" -eq 1 ]]; then
    echo "[setup] Building phix index..."
    # --force: a partial fixture index (some files missing) is rebuilt in full;
    # without it `index` refuses to replace the files that remain.
    "$BIN" index --force "$PREFIX" > /dev/null || {
        echo "FAIL: index failed for '$PREFIX'" >&2
        exit 1
    }
fi

WORK=$(mktemp -d -t shm_compact.XXXXXX)
trap 'shm_test_exit_cleanup "$?"' EXIT
unset BWA3_COMPACT_OCC
unset BWA3_BWTSEED_JUMP # every stage here holds the seed jump table at its default depth
shm_test_destroy "setup"

fail() {
    echo "FAIL: $1" >&2
    shift
    for f in "$@"; do
        echo "----- $f (last 20 lines) -----" >&2
        tail -20 "$f" >&2
    done
    exit 1
}
body() { grep -v '^@PG' "$1"; }
# run <tag> <mem args...>: SAM to $WORK/<tag>.sam, stderr to $WORK/<tag>.err
run() {
    local tag=$1
    shift
    "$BIN" mem "$@" "$PREFIX" "$READS" > "$WORK/$tag.sam" 2> "$WORK/$tag.err" \
        || fail "$tag: mem exited non-zero" "$WORK/$tag.err"
}
# run_priv <tag> <mem args...>: run, on PRIV (below), a copy of the index with no
# <idxbase>.tsa16 under the staged name phix.fa, so a low-memory request that read
# the sidecar would fail whatever the fixture directory holds
run_priv() {
    local tag=$1
    shift
    "$BIN" mem "$@" "$PRIV" "$READS" > "$WORK/$tag.sam" 2> "$WORK/$tag.err" \
        || fail "$tag: mem exited non-zero" "$WORK/$tag.err"
}
# run_env <tag> <BWA3_COMPACT_OCC value> <mem args...>
run_env() {
    local tag=$1 val=$2
    shift 2
    BWA3_COMPACT_OCC=$val "$BIN" mem "$@" "$PREFIX" "$READS" > "$WORK/$tag.sam" 2> "$WORK/$tag.err" \
        || fail "$tag: mem exited non-zero" "$WORK/$tag.err"
}
same() {
    local tag
    for tag in "$1" "$2"; do
        awk 'NF && !/^@/ { found = 1 } END { exit !found }' "$WORK/$tag.sam" \
            || fail "$tag: SAM has no alignment records" "$WORK/$tag.err"
    done
    cmp -s <(body "$WORK/$1.sam") <(body "$WORK/$2.sam") \
        || fail "$1 vs $2: SAM records differ" "$WORK/$1.err" "$WORK/$2.err"
}
attached() { grep -q "attached from shm" "$WORK/$1.err"; }
# staged_jump <tag>: the run used the seed jump table staged in the segment
staged_jump() {
    grep -q "seed jump table (depth [0-9]*) attached from shm" "$WORK/$1.err" \
        || fail "$1: did not use the staged seed jump table" "$WORK/$1.err"
}
# attached_as <tag> <compact|default>: attached, in that layout, with its staged seed jump table
attached_as() {
    attached "$1" || fail "$1: did not attach the staged segment" "$WORK/$1.err"
    staged_jump "$1"
    if [[ $2 == compact ]]; then
        grep -q "attached from shm.*(compact checkpoint layout)" "$WORK/$1.err" \
            || fail "$1: did not attach in the compact layout" "$WORK/$1.err"
    else
        grep -q "attached from shm.*(compact checkpoint layout)" "$WORK/$1.err" \
            && fail "$1: attached in the compact layout" "$WORK/$1.err"
    fi
    return 0
}
warned() { grep -q '^\[W::load_index\] the .* checkpoint layout was requested' "$WORK/$1.err"; }
noted() { grep -qE '^\[M::load_index\] the index staged in shared memory holds the (compact|low-memory)' "$WORK/$1.err"; }
quiet() {
    warned "$1" && fail "$1: unexpected layout warning" "$WORK/$1.err"
    noted "$1" && fail "$1: unexpected layout note" "$WORK/$1.err"
    return 0
}
list_registry() {
    "$BIN" shm -l > "$WORK/list.out" 2> "$WORK/list.err" \
        || fail "shm -l failed" "$WORK/list.err" "$WORK/list.out"
}
require_layout() {
    list_registry
    awk -F'\t' -v n="$1" -v layout="$2" '
        $1 == n {
            count++
            if ($2 ~ /^[0-9]+$/ && $2 > 0 &&
                ((layout == "default" && NF == 2) ||
                 (layout == "compact" && NF == 3 && $3 == "compact") ||
                 (layout == "lowmem" && NF == 4 && $3 == "compact" && $4 == "tsa16"))) valid++
        }
        END { exit !(count == 1 && valid == 1) }
    ' "$WORK/list.out" || fail "shm -l: expected exactly one $2 row for $1" "$WORK/list.out"
}
require_empty_registry() {
    list_registry
    [[ ! -s "$WORK/list.out" ]] || fail "shm -l: expected empty registry" "$WORK/list.out"
}

PRIV=$WORK/priv/phix.fa
mkdir -p "$WORK/priv"
for ext in "" .amb .ann .bwt.2bit.64 .pac; do
    cp "${PREFIX}${ext}" "${PRIV}${ext}" || fail "setup: copying ${PREFIX}${ext} to $WORK/priv failed"
done

echo "[base] disk-loaded default runs"
run disk
run disk_compat --compat=bwa-mem2
attached disk && fail "disk: attached with nothing staged" "$WORK/disk.err"

echo "[A] shm --compact-occ, then mem --compact-occ attaches it"
"$BIN" shm --compact-occ -t 2 "$PREFIX" > /dev/null 2> "$WORK/stageA.err" \
    || fail "A: shm --compact-occ exited non-zero" "$WORK/stageA.err"
require_layout phix.fa compact
run A --compact-occ
run A_compat --compact-occ --compat=bwa-mem2
for t in A A_compat; do
    attached_as "$t" compact
    quiet "$t"
done
same A disk
same A_compat disk_compat

echo "[B] a compact segment is attached whatever the run requested"
run B
attached_as B compact
noted B || fail "B: no note naming the attached compact layout" "$WORK/B.err"
warned B && fail "B: warned with no layout requested" "$WORK/B.err"
same B disk
run_env B_env1 1
attached_as B_env1 compact
quiet B_env1
same B_env1 disk
run_env B_env0 0
attached_as B_env0 compact
warned B_env0 || fail "B: BWA3_COMPACT_OCC=0 run did not warn" "$WORK/B_env0.err"
same B_env0 disk
# The reverse mismatch: a low-memory request attaches the compact segment with a
# [W::] line, and never reads <idxbase>.tsa16 (the private copy has none).
run_priv B_low --low-memory
BWA3_LOW_MEMORY=1 run_priv B_lowenv
for t in B_low B_lowenv; do
    attached_as "$t" compact
    warned "$t" || fail "$t: no warning that the requested low-memory layout is not used" "$WORK/$t.err"
    same "$t" disk
done

echo "[C] staging the default layout over a compact segment fails"
if "$BIN" shm "$PREFIX" > /dev/null 2> "$WORK/stageC.err"; then
    fail "C: shm (default) over a compact segment succeeded" "$WORK/stageC.err"
fi
grep -q "already in shm with the compact" "$WORK/stageC.err" \
    || fail "C: no layout-mismatch error" "$WORK/stageC.err"
"$BIN" shm --compact-occ "$PREFIX" > /dev/null 2> "$WORK/stageC2.err" \
    || fail "C: restaging the same compact layout failed" "$WORK/stageC2.err"

echo "[D] a default segment is attached whatever the run requested"
shm_test_destroy "D"
"$BIN" shm "$PREFIX" > /dev/null 2> "$WORK/stageD.err" \
    || fail "D: shm exited non-zero" "$WORK/stageD.err"
require_layout phix.fa default
run D_def
attached_as D_def default
quiet D_def
same D_def disk
run D --compact-occ
run D_compat --compact-occ --compat=bwa-mem2
run_env D_env1 1
run_priv D_low --low-memory
BWA3_LOW_MEMORY=1 run_priv D_lowenv
for t in D D_compat D_env1 D_low D_lowenv; do
    attached_as "$t" default
    warned "$t" || fail "$t: no warning that the requested compact layout is not used" "$WORK/$t.err"
    case $t in
        D_low*) advice='with --low-memory in place of any --compact-occ and without -u ' ;;
        *) advice='with --compact-occ in place of any --low-memory and without -u ' ;;
    esac
    grep -qF -- "$advice" "$WORK/$t.err" \
        || fail "$t: restage advice does not say to drop -u" "$WORK/$t.err"
    grep -qF -- 'keeping --meth and --huge-pages if' "$WORK/$t.err" \
        || fail "$t: restage advice does not say to keep --huge-pages" "$WORK/$t.err"
done
same D disk
same D_compat disk_compat
same D_env1 disk
same D_low disk
same D_lowenv disk
if "$BIN" shm --compact-occ "$PREFIX" > /dev/null 2> "$WORK/stageD2.err"; then
    fail "D: shm --compact-occ over a default segment succeeded" "$WORK/stageD2.err"
fi
grep -q "already in shm with the default" "$WORK/stageD2.err" \
    || fail "D: no layout-mismatch error" "$WORK/stageD2.err"

echo "[E] shm does not read BWA3_COMPACT_OCC"
shm_test_destroy "E: before env-enabled stage"
BWA3_COMPACT_OCC=1 "$BIN" shm "$PREFIX" > /dev/null 2> "$WORK/stageE.err" \
    || fail "E: BWA3_COMPACT_OCC=1 shm exited non-zero" "$WORK/stageE.err"
require_layout phix.fa default
shm_test_destroy "E: before env-enabled densify"
BWA3_COMPACT_OCC=1 "$BIN" shm -u 2 "$PREFIX" > /dev/null 2> "$WORK/stageE2.err" \
    || fail "E: BWA3_COMPACT_OCC=1 shm -u exited non-zero" "$WORK/stageE2.err"
require_layout phix.fa default
"$BIN" shm -u 2 "$PREFIX" > /dev/null 2> "$WORK/stageE3.err" \
    || fail "E: restaging with the same -u failed" "$WORK/stageE3.err"
if "$BIN" shm -u 1 "$PREFIX" > /dev/null 2> "$WORK/stageE4.err"; then
    fail "E: restaging with another -u succeeded" "$WORK/stageE4.err"
fi
grep -q "already in shm with SA sample-rate shift 2;" "$WORK/stageE4.err" \
    || fail "E: no SA-rate mismatch error" "$WORK/stageE4.err"
shm_test_destroy "E: after env-enabled densify"

echo "[F] shm --compact-occ with -u, -l or -d is refused"
for u in 2 6; do
    if "$BIN" shm --compact-occ -u "$u" "$PREFIX" > /dev/null 2> "$WORK/stageF$u.err"; then
        fail "F: shm --compact-occ -u $u succeeded" "$WORK/stageF$u.err"
    fi
    grep -q -- "--compact-occ cannot be combined with -u" "$WORK/stageF$u.err" \
        || fail "F: no refusal message for -u $u" "$WORK/stageF$u.err"
    require_empty_registry
done
for flag in -l -d; do
    if "$BIN" shm --compact-occ "$flag" > /dev/null 2> "$WORK/stageF$flag.err"; then
        fail "F: shm --compact-occ $flag succeeded" "$WORK/stageF$flag.err"
    fi
    grep -q -- "--compact-occ cannot be combined with -l or -d" "$WORK/stageF$flag.err" \
        || fail "F: no refusal message for $flag" "$WORK/stageF$flag.err"
done

echo "[G] shm --meth --compact-occ (seed-only), attached by mem --meth"
cp test/fixtures/phix.fa "$WORK/ref.fa"
"$BIN" index --meth "$WORK/ref.fa" > /dev/null || fail "G: index --meth failed for '$WORK/ref.fa'"
"$BIN" mem --meth "$WORK/ref.fa" "$READS" > "$WORK/G_disk.sam" 2> "$WORK/G_disk.err" \
    || fail "G: disk mem --meth exited non-zero" "$WORK/G_disk.err"
"$BIN" shm --meth --compact-occ "$WORK/ref.fa" > /dev/null 2> "$WORK/stageG.err" \
    || fail "G: shm --meth --compact-occ exited non-zero" "$WORK/stageG.err"
require_layout ref.fa.meth compact
"$BIN" mem --meth --compact-occ "$WORK/ref.fa" "$READS" > "$WORK/G.sam" 2> "$WORK/G.err" \
    || fail "G: mem --meth --compact-occ exited non-zero" "$WORK/G.err"
attached_as G compact
quiet G
same G G_disk
shm_test_destroy "G: final cleanup"

echo "[H] shm --low-memory, attached in its layout whatever the run requested"
LM=$WORK/lm.fa
cp test/fixtures/phix.fa "$LM"
"$BIN" index "$LM" > /dev/null 2>&1 || fail "H: index failed"
# run_lm <tag> <mem args...> on the low-memory test index
run_lm() {
    local tag=$1
    shift
    "$BIN" mem "$@" "$LM" "$READS" > "$WORK/$tag.sam" 2> "$WORK/$tag.err" \
        || fail "$tag: mem exited non-zero" "$WORK/$tag.err"
}
attached_lowmem() {
    grep -q "attached from shm.*(compact checkpoint layout, text-sampled SA)" "$WORK/$1.err" \
        || fail "$1: did not attach the low-memory segment" "$WORK/$1.err"
}
if "$BIN" shm --low-memory "$LM" > /dev/null 2> "$WORK/stageH0.err"; then
    fail "H: shm --low-memory without <idxbase>.tsa16 succeeded" "$WORK/stageH0.err"
fi
grep -q "bwa-mem3 tsa16" "$WORK/stageH0.err" || fail "H: the error does not name tsa16" "$WORK/stageH0.err"
require_empty_registry
# shm --low-memory with -u (any value), -l or -d is refused before anything is staged
low_refused() { # low_refused <shm args...>
    if "$BIN" shm --low-memory "$@" > /dev/null 2> "$WORK/stageHr.err"; then
        fail "H: shm --low-memory $* succeeded" "$WORK/stageHr.err"
    fi
    grep -q -- "--low-memory cannot be combined with" "$WORK/stageHr.err" \
        || fail "H: shm --low-memory $*: no refusal message" "$WORK/stageHr.err"
    require_empty_registry
}
low_refused -u 2 "$LM"
low_refused -u 6 "$LM"
low_refused -l
low_refused -d
"$BIN" tsa16 "$LM" > /dev/null 2> "$WORK/tsa16.err" || fail "H: tsa16 failed" "$WORK/tsa16.err"
BWA3_LOW_MEMORY=1 "$BIN" shm "$LM" > /dev/null 2> "$WORK/stageH1.err" \
    || fail "H: BWA3_LOW_MEMORY=1 shm exited non-zero" "$WORK/stageH1.err"
require_layout lm.fa default
shm_test_destroy "H: after the env stage"
"$BIN" shm --compact-occ "$LM" > /dev/null 2>&1 || fail "H: shm --compact-occ failed"
if "$BIN" shm --low-memory "$LM" > /dev/null 2> "$WORK/stageH2.err"; then
    fail "H: shm --low-memory over a compact segment succeeded" "$WORK/stageH2.err"
fi
grep -q "already in shm with the compact" "$WORK/stageH2.err" \
    || fail "H: no layout-mismatch error" "$WORK/stageH2.err"
shm_test_destroy "H: after the compact stage"
"$BIN" shm --low-memory -t 2 "$LM" > /dev/null 2> "$WORK/stageH.err" \
    || fail "H: shm --low-memory exited non-zero" "$WORK/stageH.err"
require_layout lm.fa lowmem
run_lm H --low-memory
run_lm H_compat --low-memory --compat=bwa-mem2
for t in H H_compat; do
    attached_lowmem "$t"
    quiet "$t"
    staged_jump "$t" # the segment's seed jump table, staged from the low-memory checkpoints
done
same H disk
same H_compat disk_compat
run_lm H_none
attached_lowmem H_none
grep -q '^\[M::load_index\] the index staged in shared memory holds the low-memory' "$WORK/H_none.err" \
    || fail "H: no note naming the attached low-memory layout" "$WORK/H_none.err"
warned H_none && fail "H: warned with no layout requested" "$WORK/H_none.err"
same H_none disk
run_lm H_cocc --compact-occ
BWA3_LOW_MEMORY=0 "$BIN" mem "$LM" "$READS" > "$WORK/H_env0.sam" 2> "$WORK/H_env0.err" \
    || fail "H_env0: mem exited non-zero" "$WORK/H_env0.err"
for t in H_cocc H_env0; do
    attached_lowmem "$t"
    warned "$t" || fail "$t: no warning that the requested layout is not used" "$WORK/$t.err"
    same "$t" disk
done
# Staged indexes are known by file name: `index --low-memory` (which ends with tsa16,
# refused for a staged index) of another directory's lm.fa is refused up front,
# before it writes any index file, naming the match.
mkdir -p "$WORK/other"
cp test/fixtures/phix.fa "$WORK/other/lm.fa"
if "$BIN" index --low-memory "$WORK/other/lm.fa" > /dev/null 2> "$WORK/H_idx.err"; then
    fail "H: index --low-memory with lm.fa staged succeeded" "$WORK/H_idx.err"
fi
grep -q "an index named 'lm.fa' is staged in shared memory" "$WORK/H_idx.err" \
    || fail "H: index --low-memory: no staged-name refusal" "$WORK/H_idx.err"
for e in .amb .ann .bwt.2bit.64 .pac; do
    [ ! -e "$WORK/other/lm.fa$e" ] || fail "H: index --low-memory wrote lm.fa$e before refusing" "$WORK/H_idx.err"
done
shm_test_destroy "H: final cleanup"

echo "[I] shm -t warns that the threads are unused only when nothing takes them"
# stage_i <tag> <BWA3_BWTSEED_JUMP value, or - for unset> <shm args...>
stage_i() {
    local tag=$1 jump=$2
    shift 2
    if [[ $jump == - ]]; then
        env -u BWA3_BWTSEED_JUMP "$BIN" shm -t 2 "$@" "$PREFIX" > /dev/null 2> "$WORK/stage$tag.err" \
            || fail "$tag: shm -t 2 $* exited non-zero" "$WORK/stage$tag.err"
    else
        BWA3_BWTSEED_JUMP=$jump "$BIN" shm -t 2 "$@" "$PREFIX" > /dev/null 2> "$WORK/stage$tag.err" \
            || fail "$tag: shm -t 2 $* exited non-zero" "$WORK/stage$tag.err"
    fi
}
for i in I:- I1:1 I0c:0; do
    tag=${i%%:*}
    if [[ $tag == I0c ]]; then stage_i "$tag" "${i#*:}" --compact-occ; else stage_i "$tag" "${i#*:}"; fi
    grep -q -- '--threads is used by' "$WORK/stage$tag.err" \
        && fail "$tag: -t warned as unused although a build takes it" "$WORK/stage$tag.err"
    shm_test_destroy "$tag"
done
[[ $(grep -c 'BWA3_BWTSEED_JUMP="1" is not 0 or an integer' "$WORK/stageI1.err") == 1 ]] \
    || fail "I1: the invalid value is not reported exactly once" "$WORK/stageI1.err"
for i in I0:0 I00:00; do
    tag=${i%%:*}
    stage_i "$tag" "${i#*:}"
    grep -q -- '--threads is used by -u, --compact-occ, --low-memory and the seed jump table build' \
        "$WORK/stage$tag.err" \
        || fail "$tag: no warning that -t is unused with BWA3_BWTSEED_JUMP=${i#*:}" "$WORK/stage$tag.err"
    shm_test_destroy "$tag"
done

echo "PASS: shm_compact_occ_test"
