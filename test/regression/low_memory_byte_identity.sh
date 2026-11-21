#!/usr/bin/env bash
# test/regression/low_memory_byte_identity.sh
#
# Regression: `mem --low-memory` (and BWA3_LOW_MEMORY=1) loads the index from disk
# in the compact layout with paired counts and reads its suffix-array values from
# <idxbase>.tsa16 (the text-sampled SA) instead of the index file's row samples.
# The alignment records must be byte-identical to the default layout's. This pins
# that contract end to end on a disk load (the shm-attached load is covered by
# shm_compact_occ_test.sh leg I), on paired-end, single-end and long reads, at
# -t 1 and -t 4, under --compat=bwa-mem2 (whose resolver reports 0 for a walk that
# reaches the sentinel row, which the text-sampled walk decides from the header's
# per-stride least sampled value), after `re-sa` changes the row-sample rate, and
# under --meth. It also covers the CLI surface around the file:
#   - `index --low-memory` writes <idxbase>.tsa16; `index --meth --low-memory`
#     writes <idxbase>.tsa16 and <idxbase>.meth.tsa16, and with --meth-only only
#     the latter;
#   - `tsa16 --verify` checks every row (0 differ), `tsa16 --no-write` writes
#     nothing and says so, a malformed -t is refused, and no argument is a usage
#     error;
#   - `index --force` over an index removes its old <idxbase>.tsa16 once the new
#     index is written, and a sidecar of another reference copied back in (same
#     contig sizes and base counts, contigs in another order) is refused by
#     `mem --low-memory` as stale; so is the sidecar of an exact copy of the
#     index whose .pac has one byte changed (only the .pac hash can tell);
#   - BWA3_LOW_MEMORY=0 keeps the default layout, a malformed value is reported
#     and ignored, and BWA3_LOW_MEMORY=1 takes precedence over --compact-occ.
# (`shm --low-memory`'s refusals live in shm_compact_occ_test.sh, whose registry
# guard keeps a regression from dropping the host's staged indices.)
# So the comparisons cannot be vacuous, every low-memory run must report the
# text-sampled SA on stderr and no default run may.
#
# Inputs (env vars):
#   BWA_MEM3                 — path to the bwa-mem3 binary under test
#   LOW_MEMORY_SYN_FA        — the 1 Mb synthetic reference (test/fixtures/synthetic_1mb.fa)
#   LOW_MEMORY_PHIX_FA       — phix reference FASTA (test/fixtures/phix.fa)
#   LOW_MEMORY_WORK_DIR      — scratch directory; each run builds its fixtures in a
#                              fresh subdirectory of it (removed on exit)

set -euo pipefail
for v in BWA_MEM3 LOW_MEMORY_SYN_FA LOW_MEMORY_PHIX_FA LOW_MEMORY_WORK_DIR; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done

HERE="$(cd "$(dirname "$0")" && pwd)"
# shellcheck source=test/framework/dna.sh
source "$HERE/../framework/dna.sh"
# shellcheck source=test/framework/layout_fixtures.sh
source "$HERE/../framework/layout_fixtures.sh"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}
ok() { echo "PASS: $*"; }

mkdir -p "$LOW_MEMORY_WORK_DIR" || fail "create work directory"
W=$(mktemp -d "$LOW_MEMORY_WORK_DIR/run.XXXXXX") || fail "create run directory"
trap 'rm -rf "$W"' EXIT

# Reference and reads: test/framework/layout_fixtures.sh (as compact_occ_byte_identity.sh).
make_ref() { layout_make_ref "$1" "$LOW_MEMORY_SYN_FA" "$LOW_MEMORY_PHIX_FA" "${@:2}" || fail "build reference $1"; }
make_ref "$W/ref.fa" 1 2 3 4 5
"$BWA_MEM3" index --low-memory "$W/ref.fa" > "$W/index.log" 2>&1 || {
    cat "$W/index.log" >&2
    fail "index --low-memory"
}
[[ -s "$W/ref.fa.tsa16" ]] || fail "index --low-memory did not write ref.fa.tsa16"
ok "index --low-memory writes <idxbase>.tsa16"
layout_make_reads "$W" "$W/ref.fa" "$HERE/../fixtures/make_long_reads.awk" || fail "generate reads"

# run <tag> <layout: default|flag|env|env0|envbad|envcmp> <threads> <input> <idxbase> [extra mem flags...]
run() {
    local tag=$1 layout=$2 t=$3 in=$4 idx=$5
    shift 5
    local -a reads
    case $in in
        pe) reads=("$W/pe_1.fq" "$W/pe_2.fq") ;;
        se) reads=("$W/se.fq") ;;
        long) reads=("$W/long.fq") ;;
        edge) reads=("$W/edge.fq") ;;
    esac
    local -a flags=()
    local -a envs=(env -u BWA3_LOW_MEMORY -u BWA3_COMPACT_OCC)
    case $layout in
        flag) flags=(--low-memory) ;;
        env) envs=(env -u BWA3_COMPACT_OCC BWA3_LOW_MEMORY=1) ;;
        env0) envs=(env -u BWA3_COMPACT_OCC BWA3_LOW_MEMORY=0) ;;
        envbad) envs=(env -u BWA3_COMPACT_OCC BWA3_LOW_MEMORY=yes) ;;
        envcmp)
            envs=(env -u BWA3_COMPACT_OCC BWA3_LOW_MEMORY=1)
            flags=(--compact-occ)
            ;;
    esac
    "${envs[@]}" "$BWA_MEM3" mem -t "$t" ${flags[@]+"${flags[@]}"} "$@" "$idx" "${reads[@]}" \
        > "$W/$tag.sam" 2> "$W/$tag.err" || {
        cat "$W/$tag.err" >&2
        fail "$tag: mem exited non-zero"
    }
    case $layout in
        flag | env | envcmp)
            grep -qF "text-sampled suffix array:" "$W/$tag.err" \
                || fail "$tag: low-memory run did not load the text-sampled SA"
            ;;
        *)
            if grep -qF "text-sampled suffix array:" "$W/$tag.err"; then
                fail "$tag: default run loaded the text-sampled SA"
            fi
            ;;
    esac
    grep -v '^@PG' "$W/$tag.sam" > "$W/$tag.body"
    [[ $(grep -vc '^@' "$W/$tag.body") -gt 0 ]] || fail "$tag: no alignment records"
}

same() { # same <tag-a> <tag-b>
    cmp -s "$W/$1.body" "$W/$2.body" && return 0
    echo "FAIL: $2 differs from $1" >&2
    { diff "$W/$1.body" "$W/$2.body" | head -20 >&2; } || true
    exit 1
}

n=0
while read -r name t in extra; do
    # shellcheck disable=SC2086 # extra is a deliberately word-split flag list
    run "$name.def" default "$t" "$in" "$W/ref.fa" $extra
    for layout in flag env; do
        # shellcheck disable=SC2086
        run "$name.$layout" "$layout" "$t" "$in" "$W/ref.fa" $extra
        same "$name.def" "$name.$layout"
    done
    ok "$name: --low-memory and BWA3_LOW_MEMORY=1 byte-identical to the default layout ($(grep -vc '^@' "$W/$name.def.body") records)"
    n=$((n + 1))
done << 'EOF'
pe-t1 1 pe
pe-t4 4 pe
se-t4 4 se
long-t1 1 long
pe-compat-t4 4 pe --compat=bwa-mem2
edge-t1 1 edge
edge-compat-t1 1 edge --compat=bwa-mem2
EOF
[[ $n -eq 7 ]] || fail "ran $n of 7 configurations"

# The edge reads must really reach the sentinel walk (else the compat leg is vacuous).
pos() { grep -v '^@' "$1" | cut -f1,3,4 | sort; }
moved=$(($(comm -23 <(pos "$W/edge-t1.def.body") <(pos "$W/edge-compat-t1.def.body") | wc -l)))
[[ $moved -gt 0 ]] \
    || fail "edge reads never reached the sentinel walk (--compat=bwa-mem2 places every edge read as the default does)"
ok "edge reads reach the sentinel walk ($moved placed differently under --compat=bwa-mem2)"

run pe-env0 env0 4 pe "$W/ref.fa"
same pe-t4.def pe-env0
ok "BWA3_LOW_MEMORY=0 keeps the default layout"
run pe-envbad envbad 4 pe "$W/ref.fa"
same pe-t4.def pe-envbad
grep -qF '[W::low_memory_env] ignoring BWA3_LOW_MEMORY="yes" (not 0 or 1)' "$W/pe-envbad.err" \
    || fail "BWA3_LOW_MEMORY=yes was not reported"
ok "BWA3_LOW_MEMORY=yes is reported and keeps the default layout"
run pe-envcmp envcmp 4 pe "$W/ref.fa"
same pe-t4.def pe-envcmp
ok "BWA3_LOW_MEMORY=1 takes precedence over --compact-occ"
grep -q -- '--low-memory' "$W/pe-t4.flag.sam" || fail "@PG CL does not record --low-memory"
ok "@PG CL records --low-memory"

# tsa16: --verify checks every row; --no-write writes nothing; bad arguments are refused.
"$BWA_MEM3" tsa16 --verify -t 2 "$W/ref.fa" > /dev/null 2> "$W/tsa16-verify.err" || {
    cat "$W/tsa16-verify.err" >&2
    fail "tsa16 --verify"
}
grep -qE 'verify: 0 of [0-9]+ rows differ' "$W/tsa16-verify.err" || fail "tsa16 --verify did not report 0 rows differing"
mkdir -p "$W/nw"
for e in "" .amb .ann .bwt.2bit.64 .pac; do cp "$W/ref.fa$e" "$W/nw/ref.fa$e"; done
"$BWA_MEM3" tsa16 --no-write "$W/nw/ref.fa" > /dev/null 2> "$W/tsa16-nw.err" || fail "tsa16 --no-write"
[[ ! -e "$W/nw/ref.fa.tsa16" ]] || fail "tsa16 --no-write wrote the file"
grep -qF -- "--no-write without --verify" "$W/tsa16-nw.err" || fail "tsa16 --no-write alone did not say it discards"
if "$BWA_MEM3" tsa16 -t 0 "$W/nw/ref.fa" > /dev/null 2> "$W/tsa16-t0.err"; then fail "tsa16 -t 0 succeeded"; fi
grep -qF -- "-t expects a positive integer" "$W/tsa16-t0.err" || fail "tsa16 -t 0: no message"
if "$BWA_MEM3" tsa16 > /dev/null 2>&1; then fail "tsa16 without an index succeeded"; fi
ok "tsa16 --verify (0 rows differ), --no-write, and argument errors"

# re-sa keeps the file valid: a new row-sample rate over the same text, and the
# --compat=bwa-mem2 sentinel rule follows the new rate (the header's per-stride value).
# A row sample every 4 rows (-u 2) places some edge read differently from the build's
# every 8 (-u 3) under --compat=bwa-mem2 on this fixture (checked below), so a resolver
# that kept the build's stride would not match.
mkdir -p "$W/rs"
for e in "" .amb .ann .bwt.2bit.64 .pac .tsa16; do cp "$W/ref.fa$e" "$W/rs/ref.fa$e"; done
"$BWA_MEM3" re-sa -u 2 "$W/rs/ref.fa" > "$W/resa.log" 2>&1 || {
    cat "$W/resa.log" >&2
    fail "re-sa -u 2"
}
for rd in edge pe; do
    run "rs-$rd.def" default 1 "$rd" "$W/rs/ref.fa" --compat=bwa-mem2
    run "rs-$rd.flag" flag 1 "$rd" "$W/rs/ref.fa" --compat=bwa-mem2
    same "rs-$rd.def" "rs-$rd.flag"
done
if cmp -s "$W/rs-edge.def.body" "$W/edge-compat-t1.def.body"; then
    fail "re-sa -u 2 left every --compat=bwa-mem2 edge record as at -u 3 (the stride leg would be vacuous)"
fi
ok "after re-sa -u 2, --low-memory --compat=bwa-mem2 byte-identical to the default layout (which the new stride changes)"

# A rebuild with --force removes the old sidecar; one copied back in is refused as stale
# (the contigs in another order: same sizes and base counts, another text).
mkdir -p "$W/rb"
for e in "" .amb .ann .bwt.2bit.64 .pac .tsa16; do cp "$W/ref.fa$e" "$W/rb/ref.fa$e"; done
make_ref "$W/rb/ref.fa" 1 3 2 4 5
"$BWA_MEM3" index --force "$W/rb/ref.fa" > "$W/rb-index.log" 2>&1 || {
    cat "$W/rb-index.log" >&2
    fail "index --force (rebuild)"
}
[[ ! -e "$W/rb/ref.fa.tsa16" ]] || fail "index --force kept the old ref.fa.tsa16"
cp "$W/ref.fa.tsa16" "$W/rb/ref.fa.tsa16"
if "$BWA_MEM3" mem --low-memory "$W/rb/ref.fa" "$W/se.fq" > /dev/null 2> "$W/rb-mem.err"; then
    fail "mem --low-memory accepted the old reference's sidecar"
fi
# (this fixture's reordered index has another sentinel row, so the header check refuses it)
grep -qE "it is stale|it was built for another index" "$W/rb-mem.err" || {
    cat "$W/rb-mem.err" >&2
    fail "the old sidecar was not reported as stale"
}
grep -qF "bwa-mem3 tsa16 $W/rb/ref.fa" "$W/rb-mem.err" || fail "the stale-sidecar error does not name tsa16"
ok "index --force removes <idxbase>.tsa16; another reference's sidecar is refused as stale"
# An exact copy of the index with one byte of its .pac changed: the checkpoints, the
# header and the fingerprint all still match, so only the .pac hash refuses it.
mkdir -p "$W/px"
for e in "" .amb .ann .bwt.2bit.64 .pac .tsa16; do cp "$W/ref.fa$e" "$W/px/ref.fa$e"; done
b0=$(od -An -tu1 -j 1000 -N 1 "$W/px/ref.fa.pac" | tr -d ' ')
printf '%b' "$(printf '\\%03o' $(((b0 + 1) % 256)))" \
    | dd of="$W/px/ref.fa.pac" bs=1 seek=1000 conv=notrunc 2> /dev/null || fail "change a .pac byte"
cmp -s "$W/ref.fa.pac" "$W/px/ref.fa.pac" && fail "the .pac byte did not change"
if "$BWA_MEM3" mem --low-memory "$W/px/ref.fa" "$W/se.fq" > /dev/null 2> "$W/px-mem.err"; then
    fail "mem --low-memory accepted a sidecar of another reference text"
fi
grep -qF "it was built from another reference text" "$W/px-mem.err" || {
    cat "$W/px-mem.err" >&2
    fail "a changed .pac was not refused by the .pac hash"
}
ok "a sidecar whose index text changed (one .pac byte) is refused by the .pac hash"

# --meth: index --meth --low-memory writes both sidecars (a small genome's seed index
# holds no base 2^32 times), and --meth --low-memory matches --meth.
"$BWA_MEM3" index --meth --low-memory --force "$W/ref.fa" > "$W/index-meth.log" 2>&1 || {
    cat "$W/index-meth.log" >&2
    fail "index --meth --low-memory"
}
[[ -s "$W/ref.fa.tsa16" && -s "$W/ref.fa.meth.tsa16" ]] || fail "index --meth --low-memory did not write both sidecars"
for mode in se pe; do
    run "meth-$mode.def" default 4 "$mode" "$W/ref.fa" --meth
    run "meth-$mode.flag" flag 4 "$mode" "$W/ref.fa" --meth
    same "meth-$mode.def" "meth-$mode.flag"
done
ok "--meth --low-memory byte-identical to --meth ($(grep -vc '^@' "$W/meth-pe.def.body") pe records)"
mkdir -p "$W/mo"
cp "$W/ref.fa" "$W/mo/ref.fa"
"$BWA_MEM3" index --meth --meth-only --low-memory "$W/mo/ref.fa" > "$W/index-mo.log" 2>&1 || {
    cat "$W/index-mo.log" >&2
    fail "index --meth --meth-only --low-memory"
}
[[ -s "$W/mo/ref.fa.meth.tsa16" && ! -e "$W/mo/ref.fa.tsa16" ]] \
    || fail "index --meth-only --low-memory: expected only ref.fa.meth.tsa16"
ok "index --meth-only --low-memory writes only <idxbase>.meth.tsa16"
