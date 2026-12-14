#!/usr/bin/env bash
# test/regression/mem_output_is_input.sh
#
# `mem -o` (and `-f`) must refuse an output that is the same file as one the run
# reads (#875). Opening the output truncated it, with exit 0: a read input was
# emptied before its first record was read, and a file of the index was
# destroyed for every later run. Same file means same device and inode, so a
# symlink or a hard link to an input counts too. Each refusal must exit non-zero
# with the error and leave the file as it was, byte for byte: R1, R2, `-f`, a
# symlink either way, a hard link, `--bam` (also through htslib's file://,
# preload: and ##idx## forms), each index file, the optional sidecars (.alt,
# .hdr, .dict, .tsa16) and both prefixes of a `--meth` index.
#
# Accepted, and checked first: an output that does not exist yet, an existing
# unrelated file (replaced), /dev/null, stdout (no -o, and `--bam -o -`) and a
# `--meth` output; the SAM records written through -o match the stdout run's.
#
# Env: BWA_MEM3 (the binary under test), FIXTURES (default test/fixtures; uses
# phix.fa and reads.fa). The indexes are built in a private scratch directory.

set -euo pipefail

BWA_MEM3="${BWA_MEM3:-$(dirname "$0")/../../bwa-mem3}"
FIXTURES="${FIXTURES:-$(dirname "$0")/../fixtures}"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}
[[ -x $BWA_MEM3 ]] || fail "BWA_MEM3 ('$BWA_MEM3') is not an executable binary"
case "$BWA_MEM3" in
    /*) BIN=$BWA_MEM3 ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
FIXTURES=$(cd "$FIXTURES" && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"

cp "$FIXTURES/phix.fa" ref.fa
cp "$FIXTURES/reads.fa" r1.fa
cp "$FIXTURES/reads.fa" r2.fa
mkdir meth
cp ref.fa meth/ref.fa
"$BIN" index ref.fa > /dev/null 2> index.err || {
    cat index.err >&2
    fail "index ref.fa"
}
"$BIN" index --meth meth/ref.fa > /dev/null 2> index.err || {
    cat index.err >&2
    fail "index --meth meth/ref.fa"
}

# accept <desc> <mem-args...>: must exit 0; stdout goes to stdout.sam
accept() {
    local desc=$1 rc=0
    shift
    "$BIN" mem -t 1 "$@" > stdout.sam 2> mem.err || rc=$?
    if [[ $rc -ne 0 ]]; then
        cat mem.err >&2
        fail "$desc: exit $rc"
    fi
}
# same_records <sam> <desc>: <sam> minus @PG (it carries the command line) is the stdout run's
same_records() {
    grep -v '^@PG' "$1" | cmp -s - expected.sam || fail "$2: output differs from the stdout run"
}

accept "stdout" ref.fa r1.fa
grep -v '^@PG' stdout.sam > expected.sam
[[ $(grep -vc '^@' expected.sam) -eq 10 ]] || fail "stdout: expected 10 records"
accept "-o to a new file" -o new.sam ref.fa r1.fa
[[ ! -s stdout.sam ]] || fail "-o to a new file also wrote to stdout"
same_records new.sam "-o to a new file"
printf 'unrelated\n' > existing.sam
accept "-o to an existing unrelated file" -o existing.sam ref.fa r1.fa
same_records existing.sam "-o to an existing unrelated file"
accept "-o /dev/null" -o /dev/null ref.fa r1.fa
[[ ! -s stdout.sam ]] || fail "-o /dev/null wrote to stdout"
# htslib reads -o - as stdout, even beside a file named - (here a hard link to R1).
ln r1.fa ./-
accept "--bam -o -" --bam -o - ref.fa r1.fa
rm ./-
[[ $(head -c 2 stdout.sam | od -An -tx1 | tr -d ' \n') == 1f8b ]] || fail "--bam -o - wrote no BGZF to stdout"
accept "--meth to stdout" --meth meth/ref.fa r1.fa
grep -v '^@PG' stdout.sam > expected.sam
accept "--meth -o to a new file" --meth -o meth.sam meth/ref.fa r1.fa
same_records meth.sam "--meth -o to a new file"
accept "paired -o to a new file" -o pe.sam ref.fa r1.fa r2.fa
[[ $(grep -vc '^@' pe.sam) -eq 20 ]] || fail "paired -o to a new file: expected 20 records"
cmp -s r1.fa "$FIXTURES/reads.fa" || fail "an accepted run changed R1"
cmp -s r2.fa "$FIXTURES/reads.fa" || fail "an accepted run changed R2"
echo "PASS: -o accepts a new file, an unrelated existing file, /dev/null, stdout and --meth"

# reject <desc> <file> <mem-args...>: must exit non-zero with the refusal and
# leave <file> unchanged
reject() {
    local desc=$1 file=$2 rc=0
    shift 2
    cp "$file" saved
    "$BIN" mem -t 1 "$@" > /dev/null 2> mem.err || rc=$?
    [[ $rc -ne 0 ]] || fail "$desc: accepted (exit 0)"
    grep -qF 'refusing to overwrite' mem.err || {
        cat mem.err >&2
        fail "$desc: no refusal message"
    }
    cmp -s "$file" saved || fail "$desc: $file changed"
}

reject "-o R1 (single-end)" r1.fa -o r1.fa ref.fa r1.fa
reject "-o R1 (paired)" r1.fa -o r1.fa ref.fa r1.fa r2.fa
reject "-o R2" r2.fa -o r2.fa ref.fa r1.fa r2.fa
reject "-f R1" r1.fa -f r1.fa ref.fa r1.fa
ln -s r1.fa link.fa
reject "-o a symlink to R1" r1.fa -o link.fa ref.fa r1.fa
reject "-o R1, read through a symlink" r1.fa -o r1.fa ref.fa link.fa
ln r2.fa hard.fa
reject "-o a hard link to R2" r2.fa -o hard.fa ref.fa r1.fa r2.fa
reject "--bam -o R1" r1.fa --bam -o r1.fa ref.fa r1.fa
reject "--bam -o R1 as a file:// URL" r1.fa --bam -o "file://$WORK/r1.fa" ref.fa r1.fa
reject "--bam -o R1 with an ##idx## suffix" r1.fa --bam -o 'r1.fa##idx##r1.bai' ref.fa r1.fa
reject "--bam -o R1 as preload:" r1.fa --bam -o preload:r1.fa ref.fa r1.fa
echo "PASS: -o refuses R1, R2, a symlink and a hard link to one, also under -f and --bam"

for suffix in ann amb pac bwt.2bit.64; do
    reject "-o ref.fa.$suffix" "ref.fa.$suffix" -o "ref.fa.$suffix" ref.fa r1.fa
done
# The optional files mem reads at the prefix: the ALT sidecar, the header
# sidecar (.hdr, or <baseprefix>.dict without one) and the --low-memory .tsa16.
# The refusal comes before the index loads, so a placeholder will do.
for f in ref.fa.alt ref.fa.hdr ref.dict ref.fa.tsa16; do
    printf 'placeholder\n' > "$f"
    reject "-o $f" "$f" -o "$f" ref.fa r1.fa
    rm "$f"
done
reject "--meth -o the seed index's .bwt.2bit.64" meth/ref.fa.meth.bwt.2bit.64 \
    --meth -o meth/ref.fa.meth.bwt.2bit.64 meth/ref.fa r1.fa
reject "--meth -o the original reference's .pac" meth/ref.fa.pac \
    --meth -o meth/ref.fa.pac meth/ref.fa r1.fa
echo "PASS: -o refuses each index file and sidecar, and both prefixes of a --meth index"
