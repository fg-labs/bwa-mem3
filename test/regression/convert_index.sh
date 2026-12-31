#!/usr/bin/env bash
# `convert-index` writes, from a real `bwa index`, the .bwt.2bit.64 that
# `bwa-mem3 index` builds from the FASTA: byte-identical at every sample rate,
# thread count and bwa sample interval tried here. Damaged or mismatched input
# is refused and leaves no output, no temporary file and any old output intact.
#
# The references put the length of the doubled text, which is what is indexed, on
# both sides of bwa's 128-base and bwa-mem3's 64-row block boundaries, and add
# runs of N, repeats and one-base text. None is long enough for a suffix-array
# value of 2^32 or more; test/unit/test_fm_index_sampled.cpp has those.
#
# Environment: BWA_MEM3 (the binary under test) and BWA (a bwa 0.7.x binary) are
# required. python3 is required to damage index files. CONVERT_INDEX_FSIZE=0 skips
# (SKIP:) the failed-write leg, whose file-size limit would also truncate a coverage
# build's counters. No staged inputs.
set -euo pipefail

fail() {
    echo "FAIL: $*" >&2
    exit 1
}
[[ -n ${BWA_MEM3:-} ]] || fail "BWA_MEM3 must be set"
[[ -n ${BWA:-} ]] || fail "BWA must be set"
bin=$(command -v "$BWA_MEM3") || fail "BWA_MEM3=$BWA_MEM3 is not executable"
bwa=$(command -v "$BWA") || fail "BWA=$BWA is not executable"
command -v python3 > /dev/null || fail "python3 is required"
[[ $bin == /* ]] || bin="$PWD/$bin"
[[ $bwa == /* ]] || bwa="$PWD/$bwa"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"

awk 'BEGIN {
    srand(11); split("A C G T", b, " ")
    unit = rnd(512)
    # total lengths; out() adds a second contig of 8 bases
    for (n = 31; n <= 33; n++) out("len" n, rnd(n - 8))
    for (n = 63; n <= 65; n++) out("len" n, rnd(n - 8))
    for (n = 127; n <= 129; n++) out("len" n, rnd(n - 8))
    out("len9", "G"); out("poly", rep("A", 5000))
    out("repeat", rep(unit, 40) rnd(777) rep(unit, 21))
    out("n_runs", rnd(4000) rep("N", 30000) rnd(900) rep("N", 77) rnd(5000))
    # large enough that every worker takes several batches of walks
    # (built from short pieces: appending one base at a time is quadratic)
    big = "G"; for (i = 0; i < 1500; i++) big = big rnd(1000)
    out("large", big)
}
function rnd(n, s, i) { s = ""; for (i = 0; i < n; i++) s = s b[int(rand() * 4) + 1]; return s }
function rep(u, n, s) { s = ""; while (n > 0) { if (n % 2) s = s u; u = u u; n = int(n / 2) } return s }
function out(name, s) { printf(">c1\n%s\n>c2 second\nACGTTGCA\n", s) > (name ".fa"); close(name ".fa") }'

run() { # run a command, showing its log if it fails
    "$@" > cmd.log 2>&1 || {
        cat cmd.log >&2
        fail "$* failed"
    }
}
convert() { "$bin" convert-index "$@"; }

n=0
check() { # $1 = reference name, $2 = -u, $3 = -t
    convert -u "$2" -t "$3" --force "$1/ref" > cmd.log 2>&1 || {
        cat cmd.log >&2
        fail "$1 -u $2 -t $3: convert-index failed"
    }
    cmp "$1/ref.bwt.2bit.64" "$1/direct.u$2.bwt.2bit.64" || fail "$1 -u $2 -t $3: differs from bwa-mem3 index"
    n=$((n + 1))
}
for ref in len9 len31 len32 len33 len63 len64 len65 len127 len128 len129 poly repeat n_runs large; do
    mkdir "$ref"
    run "$bwa" index -p "$ref/ref" "$ref.fa"
    rates="0 1 2 3 4 5 6"
    [[ $ref == large ]] && rates="0 3 6"
    for u in $rates; do
        run "$bin" index -t 2 -u "$u" -p "$ref/direct.u$u" "$ref.fa"
        # Byte-identity is promised over one packed reference: both must pack it alike.
        cmp "$ref/ref.pac" "$ref/direct.u$u.pac" || fail "$ref: bwa and bwa-mem3 packed it differently"
        check "$ref" "$u" 1
        check "$ref" "$u" 4
    done
done
# bwa can store its suffix array at other intervals (bwa bwt2sa -i).
cp repeat/ref.sa repeat.sa
for interval in 1 8 128; do
    run "$bwa" bwt2sa -i "$interval" repeat/ref.bwt repeat/ref.sa
    for u in 0 3 6; do check repeat "$u" 4; done
done
mv repeat.sa repeat/ref.sa
# The sentinel row (`primary`, the first field of the .bwt) on the first and the last
# row of a 64-row block, which the writer reads base by base.
python3 - << 'PY'
import random
rng = random.Random(5)
rc = str.maketrans("ACGT", "TGCA")
for want in (0, 63):
    while True:
        s = "".join(rng.choice("ACGT") for _ in range(300))
        text = s + s[::-1].translate(rc)
        primary = 1 + sum(text[i:] < text for i in range(1, len(text)))
        if primary % 64 == want and primary < 400:
            break
    open(f"edge{want}.fa", "w").write(f">c1\n{s}\n")
PY
for at in 0 63; do
    mkdir "edge$at"
    run "$bwa" index -p "edge$at/ref" "edge$at.fa"
    primary=$(od -An -tu4 -N4 "edge$at/ref.bwt" | tr -d ' ')
    [[ $((primary % 64)) -eq $at ]] || fail "edge$at: the sentinel is on row $primary"
    run "$bin" index -u 3 -p "edge$at/direct.u3" "edge$at.fa"
    check "edge$at" 3 1
    check "edge$at" 3 4
done
[[ $n -eq 201 ]] || fail "compared $n conversions, expected 201"
echo "ok: $n conversions byte-identical to bwa-mem3 index"

# The commands below also look for the index in shared memory (`bwa-mem3 shm`), by its
# basename alone, so an index staged as `ref` could stand in for the one here. Give
# the ones they read a name unique to this run.
base="convert_index.$$"
for e in amb ann pac bwt sa; do mv "large/ref.$e" "large/$base.$e"; done
for e in amb ann pac bwt.2bit.64; do mv "large/direct.u3.$e" "large/$base.direct.$e"; done
rm large/ref.bwt.2bit.64

# Before converting, each command that reads the index names convert-index, and
# mem does not also advise a rebuild. shm stops before it creates a segment. None
# names it when half of the bwa index is missing, or for a .bwt.2bit.64 that is
# damaged or cannot be opened (a link to itself, which stops root too).
mkdir nobwt nosa damaged looped
cp "large/$base".{amb,ann,pac,sa} nobwt/
cp "large/$base".{amb,ann,pac,bwt} nosa/
cp "large/$base".{amb,ann,pac,bwt,sa} damaged/
echo damaged > "damaged/$base.bwt.2bit.64"
cp "large/$base".{amb,ann,pac,bwt,sa} looped/
ln -s "$base.bwt.2bit.64" "looped/$base.bwt.2bit.64"
for cmd in mem pestat shm re-sa tsa16; do
    for dir in large nobwt nosa damaged looped; do
        prefix=$dir/$base
        args=("$cmd")
        [[ $cmd == re-sa ]] && args+=(-u 2)
        args+=("$prefix")
        [[ $cmd == mem || $cmd == pestat ]] && args+=(large.fa large.fa)
        rc=0
        "$bin" "${args[@]}" > hint.log 2>&1 || rc=$?
        # mem aborts on a damaged header (134); a missing file is exit 1 everywhere.
        [[ $rc -eq 1 || ($dir == damaged && $rc -ne 0) ]] || fail "$cmd on $prefix: exit $rc"
        hints=$(grep -cF "bwa-mem3 convert-index '$prefix'" hint.log || true)
        want=0
        [[ $dir == large ]] && want=1
        [[ $hints -eq $want ]] || fail "$cmd on $prefix: convert-index named $hints times, expected $want"
        if [[ $cmd == tsa16 ]] && ! grep -qF "$prefix is not a usable index: " hint.log; then
            fail "tsa16 on $prefix: not reported as an unusable index"
        fi
        [[ $dir == damaged ]] && continue
        grep -qF '.bwt.2bit.64' hint.log || fail "$cmd on $prefix: the index file is not named"
        [[ $cmd == mem ]] || continue
        rebuild=$(grep -cF 'The index may be incomplete' hint.log || true)
        if [[ $dir == looped ]]; then
            [[ $rebuild -eq 0 ]] || fail "mem on $prefix: advised a rebuild"
            grep -qi 'symbolic link' hint.log || fail "mem on $prefix: the reason is not given"
            continue
        fi
        [[ $rebuild -eq $((1 - want)) ]] || fail "mem on $prefix: advised a rebuild $rebuild times"
    done
done
echo "ok: commands name convert-index only for a whole bwa index"

# The converted index aligns, beside the untouched bwa files.
awk 'NR == 2 { for (i = 0; i < 40; i++) printf(">r%d\n%s\n", i, substr($0, 1000 + i * 35000, 100)) }' large.fa > reads.fa
convert -t 2 --force "large/$base" > /dev/null 2>&1 || fail "large: convert-index failed"
"$bin" mem "large/$base" reads.fa 2> /dev/null | grep -v '^@' > converted.sam || fail "mem on the converted index failed"
"$bin" mem "large/$base.direct" reads.fa 2> /dev/null | grep -v '^@' > direct.sam || fail "mem on the built index failed"
cmp converted.sam direct.sam || fail "alignments differ between the converted and the built index"
awk -F '\t' '$2 == 0 && $4 == 1000 + substr($1, 2) * 35000 { ok++ } END { exit ok != 40 }' converted.sam \
    || fail "the reads did not all map to where they were cut from"
echo "ok: alignments match"

# --- Refusals. Each works on a fresh copy, `bad/ref`, of one bwa index.
fresh() { # $1 = reference name
    rm -rf bad
    mkdir bad
    for e in amb ann bwt pac sa; do cp "$1/ref.$e" "bad/ref.$e"; done
}
n_refused=0
refused() { # $1 = case, $2 = expected message; an old output must survive
    local rc=0
    printf 'old\n' > bad/ref.bwt.2bit.64
    (cd bad && printf '%s\n' *) > before.ls
    convert -t 2 --force bad/ref > bad.log 2>&1 || rc=$?
    [[ $rc -eq 1 ]] || fail "$1: exited $rc, expected 1"
    grep -qF -- "$2" bad.log || {
        cat bad.log >&2
        fail "$1: wrong message"
    }
    [[ $(cat bad/ref.bwt.2bit.64) == old ]] || fail "$1: the old output changed"
    (cd bad && printf '%s\n' *) | cmp - before.ls || fail "$1: files left behind"
    n_refused=$((n_refused + 1))
}
flip() { # $1 = file, $2 = byte offset (negative: from the end), $3 = XOR mask
    python3 - "$@" << 'PY'
import sys
path, offset, mask = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
data = bytearray(open(path, "rb").read())
data[offset] ^= mask
open(path, "wb").write(data)
PY
}
shorten() { # $1 = file, $2 = bytes to cut
    python3 -c 'import os, sys; os.truncate(sys.argv[1], os.path.getsize(sys.argv[1]) - int(sys.argv[2]))' "$@"
}

fresh repeat
shorten bad/ref.bwt 4
refused "truncated .bwt" "is not a complete \`bwa index\` BWT"
fresh repeat
shorten bad/ref.sa 8
refused "truncated .sa" "is not a complete \`bwa index\` suffix array"
fresh repeat
: > bad/ref.sa
refused "empty .sa" "is truncated (0 bytes)"
fresh repeat
rm bad/ref.sa
refused "missing .sa" "cannot open 'bad/ref.sa'"
fresh repeat
flip bad/ref.sa 40 1
refused "bad .sa interval" "sample interval (33)"
fresh repeat
cp n_runs/ref.sa bad/ref.sa
refused ".sa of another reference" "are not from the same index"
# One stored count: in the first, a middle and the last 128-base block that holds
# bases (a partial one, of 34), in a low byte and in one that sends a lookup far out
# of range; and in the counts that close the file.
last=$(((2 * $(awk 'NR == 1 { print $1 }' repeat/ref.ann)) / 128))
for block in 0 7 "$last"; do
    for byte in 0 4 7; do
        fresh repeat
        flip bad/ref.bwt $((40 + block * 64 + byte)) 64
        refused "wrong count in block $block, byte $byte" "stored base counts do not match its bases"
    done
done
fresh repeat
flip bad/ref.bwt -8 1
refused "wrong closing count" "stored base counts do not match its bases"
# One base: the counts after it no longer match.
fresh repeat
flip bad/ref.bwt $((40 + 7 * 64 + 32)) 1
refused "wrong .bwt base" "stored base counts do not match its bases"
# Two bases swapped inside a block keep every stored count, so only the walk can tell.
fresh repeat
python3 - << 'PY'
import struct
path = "bad/ref.bwt"
data = bytearray(open(path, "rb").read())
for block in range(3, 200):
    at = 40 + block * 64 + 32
    word, = struct.unpack_from("<I", data, at)
    a, b = word >> 30, word >> 28 & 3
    if a != b:
        struct.pack_into("<I", data, at, word & 0x0FFFFFFF | b << 30 | a << 28)
        break
else:
    raise SystemExit("no block starts with two different bases")
open(path, "wb").write(data)
PY
refused "swapped .bwt bases" "do not describe the same reference"
# One suffix-array sample: the first, the last, and one far out of range.
fresh repeat
flip bad/ref.sa 56 1
refused "wrong first sample" "do not describe the same reference"
fresh repeat
flip bad/ref.sa -8 1
refused "wrong last sample" "do not describe the same reference"
fresh repeat
flip bad/ref.sa 63 128
refused "negative sample" "do not describe the same reference"
# One base of the packed reference, of the same length and base counts elsewhere.
fresh repeat
flip bad/ref.pac 1000 1
refused "wrong .pac base" "do not describe the same reference"
fresh repeat
for e in amb ann pac; do cp "len64/ref.$e" "bad/ref.$e"; done
refused ".pac/.ann of another reference" "describes a reference of"
fresh repeat
shorten bad/ref.pac 1
refused "truncated .pac" ".pac bytes required"
[[ $n_refused -eq 24 ]] || fail "ran $n_refused refusal cases, expected 24"
echo "ok: $n_refused damaged or mismatched inputs refused"

# --- The output file and the arguments.
fresh repeat
printf 'old\n' > bad/ref.bwt.2bit.64
if convert bad/ref > bad.log 2>&1; then fail "replaced an existing index without --force"; fi
grep -qF 'use --force' bad.log || fail "no --force hint"
[[ $(cat bad/ref.bwt.2bit.64) == old ]] || fail "a refused run changed the old index"
rm bad/ref.bwt.2bit.64
ln -s ref.pac bad/ref.bwt.2bit.64
if convert --force bad/ref > bad.log 2>&1; then fail "replaced a symlink"; fi
grep -qF 'is not a regular file' bad.log || fail "symlinked output: wrong message"
cmp bad/ref.pac repeat/ref.pac || fail "a symlinked output changed the .pac"
rm bad/ref.bwt.2bit.64
# An input that is a symlink to the output would name the new index afterwards.
# (`fresh` sets e.)
for ext in amb ann bwt pac sa; do
    fresh repeat
    mv "bad/ref.$ext" bad/ref.bwt.2bit.64
    ln -s ref.bwt.2bit.64 "bad/ref.$ext"
    if convert -t 2 --force bad/ref > bad.log 2>&1; then fail "replaced the file that .$ext links to"; fi
    grep -qF 'is a symbolic link to the output' bad.log || fail ".$ext linked to the output: wrong message"
    cmp bad/ref.bwt.2bit.64 "repeat/ref.$ext" || fail "the file that .$ext links to changed"
    [[ $(cd bad && echo *) == "ref.amb ref.ann ref.bwt ref.bwt.2bit.64 ref.pac ref.sa" ]] || fail ".$ext linked to the output: files left behind"
done
# A hard link is only another name for the old file, which keeps its data.
fresh repeat
ln bad/ref.pac bad/ref.bwt.2bit.64
run "$bin" convert-index -t 2 --force bad/ref
cmp bad/ref.pac repeat/ref.pac || fail "replacing a hard link of the .pac changed the .pac"
cmp bad/ref.bwt.2bit.64 repeat/direct.u3.bwt.2bit.64 || fail "hard-linked output: differs from bwa-mem3 index"
# Inputs linked from another directory, as the documentation suggests.
mkdir linked
for e in amb ann bwt pac sa; do ln -s "../repeat/ref.$e" "linked/ref.$e"; done
for force in "" --force; do
    run "$bin" convert-index -t 2 ${force:+"$force"} linked/ref
    cmp linked/ref.bwt.2bit.64 repeat/direct.u3.bwt.2bit.64 || fail "linked inputs: differs from bwa-mem3 index"
done
# A write that fails, and a directory that cannot be written to.
fresh repeat
printf 'old\n' > bad/ref.bwt.2bit.64
kept() { # $1 = case
    [[ $(cat bad/ref.bwt.2bit.64) == old ]] || fail "$1: the old output changed"
    [[ $(cd bad && echo *) == "ref.amb ref.ann ref.bwt ref.bwt.2bit.64 ref.pac ref.sa" ]] || fail "$1: files left behind"
}
if [[ ${CONVERT_INDEX_FSIZE:-1} == 0 ]]; then
    echo "SKIP: the failed-write leg (CONVERT_INDEX_FSIZE=0)"
else
    if (
        trap '' XFSZ
        ulimit -f 4
        exec "$bin" convert-index -t 2 --force bad/ref
    ) > bad.log 2>&1; then fail "converted past a 4 KiB file-size limit"; fi
    grep -qF 'File too large' bad.log || fail "failed write: wrong message"
    kept "failed write"
fi
if [[ $(id -u) -eq 0 ]]; then
    echo "SKIP: the read-only directory leg (root can write anywhere)"
else
    chmod 0555 bad
    rc=0
    convert -t 2 --force bad/ref > bad.log 2>&1 || rc=$?
    chmod 0755 bad
    [[ $rc -eq 1 ]] || fail "read-only directory: exited $rc, expected 1"
    grep -qF "cannot write to 'bad/'" bad.log || fail "read-only directory: wrong message"
    kept "read-only directory"
fi
fresh repeat

file_mode() { stat -c '%a' "$1" 2> /dev/null || stat -f '%Lp' "$1"; }
# A new index takes the mode of the .bwt; 0640 is neither mkstemp's nor the usual umask's.
for mode in 600 640; do
    rm -f bad/ref.bwt.2bit.64
    chmod "$mode" bad/ref.bwt
    run "$bin" convert-index bad/ref
    [[ $(file_mode bad/ref.bwt.2bit.64) == "$mode" ]] || fail "the index of a $mode .bwt has another mode"
done
# ... plus owner read and write.
rm -f bad/ref.bwt.2bit.64
chmod 0440 bad/ref.bwt
run "$bin" convert-index bad/ref
[[ $(file_mode bad/ref.bwt.2bit.64) == 640 ]] || fail "the index of a read-only .bwt is not writable by its owner"
# A replaced one keeps its own.
chmod 0600 bad/ref.bwt.2bit.64
run "$bin" convert-index --force bad/ref
[[ $(file_mode bad/ref.bwt.2bit.64) == 600 ]] || fail "--force widened a private index"
cmp bad/ref.bwt.2bit.64 repeat/direct.u3.bwt.2bit.64 || fail "default -u/-t: differs from bwa-mem3 index"
for e in amb ann bwt pac sa; do cmp "bad/ref.$e" "repeat/ref.$e" || fail "convert-index changed .$e"; done

for args in "-u 7 bad/ref" "-u -1 bad/ref" "-u 2x bad/ref" "-t 0 bad/ref" "-t abc bad/ref" "" "bad/ref extra" "missing/ref"; do
    read -r -a argv <<< "$args"
    rc=0
    convert --force ${argv[@]+"${argv[@]}"} > /dev/null 2>&1 || rc=$?
    [[ $rc -eq 1 ]] || fail "arguments '$args': exited $rc, expected 1"
done
cmp bad/ref.bwt.2bit.64 repeat/direct.u3.bwt.2bit.64 || fail "a refused command changed the index"
convert --help > help.log 2>&1 || fail "--help failed"
grep -qF 'Usage: bwa-mem3 convert-index' help.log || fail "--help printed no usage"
echo "PASS: convert_index"
