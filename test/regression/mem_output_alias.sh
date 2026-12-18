#!/usr/bin/env bash
# test/regression/mem_output_alias.sh
#
# Regression (#875): `mem -o` refuses an output path that is one of the files
# named on its command line (the reference FASTA or a read file), before
# anything is truncated and before the index load.
#
# The -o file is truncated when it is opened, so `-o $R1` typed in place of
# `-o $OUT` used to replace the reads with a SAM header and exit 0. The read
# files are now compared with an existing -o path by device and inode before
# the index load.
#
#   1. -o naming R1 (single-end) exits 1 with the alias error; R1 is unchanged.
#   2. -o naming R2 (paired-end) exits 1; R2 is unchanged.
#   3. -o naming a symlink to R1, or a hard link to it, exits 1; R1 is unchanged.
#   4. --bam with -o naming R1 exits 1; R1 is unchanged.
#   5. Under -p, -o naming the second positional (which -p ignores) exits 1.
#   6. -o naming the reference FASTA exits 1; the FASTA is unchanged.
#   7. The refusal comes before the index load: with a missing index, and with
#      --meth on an index that has no methylation index, the alias error is
#      reported, not the index error.
#   8. Controls: -o naming a new path, or an existing file that is not an
#      input, writes the SAM records (replacing the old content) and exits 0;
#      -o /dev/null with /dev/null as the reads still runs (a character device
#      is not truncated, so it is not refused); reads from stdin ("-") are not
#      compared.
#   9. `-o -` names stdout in every output format, so a regular file named `-`
#      that is also the reads (`./-`) is not refused: --bam writes BAM to
#      stdout, --meth reaches its missing-index error, and SAM output writes
#      the records to stdout (#1010), each leaving `./-` unchanged. `-o ./-`
#      names that file, so SAM output refuses it.
#
# Inputs:
#   BWA_MEM3 — path to bwa-mem3 binary
#   FIXTURES — directory containing phix.fa and reads.fa (default: test/fixtures)
set -euo pipefail

# Expected failures are captured explicitly below; diagnose unguarded setup errors.
status=0
trap 'status=$?; echo "FAIL: unexpected setup/check error at line $LINENO (exit $status)" >&2; exit "$status"' ERR

if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
FIXTURES="${FIXTURES:-$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../fixtures" && pwd)}"

src_ref="$FIXTURES/phix.fa"
src_reads="$FIXTURES/reads.fa"
[[ -x "$BWA_MEM3" ]] || {
    echo "FAIL: binary not executable: $BWA_MEM3" >&2
    exit 1
}
# Case 9 runs the binary from another directory, so make a relative path absolute.
[[ "$BWA_MEM3" == /* ]] || BWA_MEM3="$PWD/$BWA_MEM3"
[[ -s "$src_ref" && -s "$src_reads" ]] || {
    echo "FAIL: phix.fa or reads.fa missing under $FIXTURES" >&2
    exit 1
}

work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
# mktemp -d returns a relative path under a relative TMPDIR; case 9 uses $ref
# after a cd, so resolve it.
work="$(CDPATH='' cd -- "$work" && pwd)"

cp "$src_ref" "$work/ref.fa"
"$BWA_MEM3" index "$work/ref.fa" > "$work/index.log" 2>&1 || {
    echo "FAIL: index build failed" >&2
    cat "$work/index.log" >&2
    exit 1
}
ref="$work/ref.fa"
orig="$work/orig.fa"
cp "$src_reads" "$orig"

fails=0

# expect_refused NAME INPUT-TO-CHECK MEM-ARGS...
# Runs mem, expects exit 1 with the alias error, and INPUT-TO-CHECK byte-equal
# to the original reads.
expect_refused() {
    local name="$1" victim="$2"
    shift 2
    local rc=0
    "$BWA_MEM3" mem "$@" > "$work/stdout" 2> "$work/stderr" || rc=$?
    if [[ $rc -ne 1 ]]; then
        echo "FAIL: $name: expected exit 1, got $rc" >&2
        fails=$((fails + 1))
    elif ! grep -q "is the same file as the" "$work/stderr"; then
        echo "FAIL: $name: missing alias error; stderr:" >&2
        cat "$work/stderr" >&2
        fails=$((fails + 1))
    elif ! cmp -s "$orig" "$victim"; then
        echo "FAIL: $name: input was modified" >&2
        fails=$((fails + 1))
    else
        echo "PASS: $name"
    fi
}

# expect_written NAME OUT MEM-ARGS...
# Runs mem, expects exit 0 and at least one alignment record in OUT.
expect_written() {
    local name="$1" out="$2"
    shift 2
    local rc=0
    "$BWA_MEM3" mem "$@" > "$work/stdout" 2> "$work/stderr" || rc=$?
    if [[ $rc -ne 0 ]]; then
        echo "FAIL: $name: expected exit 0, got $rc; stderr:" >&2
        cat "$work/stderr" >&2
        fails=$((fails + 1))
    elif ! awk -F '\t' '!/^@/ && NF >= 11 { found = 1 } END { exit !found }' "$out"; then
        echo "FAIL: $name: no alignment records in $out" >&2
        fails=$((fails + 1))
    elif grep -q '^stale$' "$out"; then
        echo "FAIL: $name: old content of $out was not replaced" >&2
        fails=$((fails + 1))
    elif ! cmp -s "$orig" "$work/r1.fa"; then
        echo "FAIL: $name: input was modified" >&2
        fails=$((fails + 1))
    else
        echo "PASS: $name"
    fi
}

reset_inputs() {
    rm -f "$work/r1.fa" "$work/r2.fa" "$work/link.fa" "$work/hard.fa"
    cp "$orig" "$work/r1.fa"
    cp "$orig" "$work/r2.fa"
}

# 1. Single-end, -o is R1.
reset_inputs
expect_refused "SE: -o is R1" "$work/r1.fa" -o "$work/r1.fa" "$ref" "$work/r1.fa"

# 2. Paired-end, -o is R2.
reset_inputs
expect_refused "PE: -o is R2" "$work/r2.fa" -o "$work/r2.fa" "$ref" "$work/r1.fa" "$work/r2.fa"

# 3. A symlink and a hard link to R1.
reset_inputs
ln -s "$work/r1.fa" "$work/link.fa"
expect_refused "SE: -o is a symlink to R1" "$work/r1.fa" -o "$work/link.fa" "$ref" "$work/r1.fa"
reset_inputs
ln "$work/r1.fa" "$work/hard.fa"
expect_refused "SE: -o is a hard link to R1" "$work/r1.fa" -o "$work/hard.fa" "$ref" "$work/r1.fa"

# 4. BAM output path.
reset_inputs
expect_refused "SE --bam: -o is R1" "$work/r1.fa" --bam -o "$work/r1.fa" "$ref" "$work/r1.fa"

# 5. -p ignores the second positional, but it is still a file the user named.
reset_inputs
expect_refused "-p: -o is the ignored second positional" "$work/r2.fa" -p -o "$work/r2.fa" "$ref" "$work/r1.fa" "$work/r2.fa"

# 6. The reference FASTA (the index prefix argument).
reset_inputs
cp "$ref" "$work/ref.orig"
rc=0
"$BWA_MEM3" mem -o "$ref" "$ref" "$work/r1.fa" > "$work/stdout" 2> "$work/stderr" || rc=$?
if [[ $rc -eq 1 ]] && grep -q "is the same file as the reference" "$work/stderr" && cmp -s "$work/ref.orig" "$ref"; then
    echo "PASS: -o is the reference FASTA"
else
    echo "FAIL: -o is the reference FASTA: exit $rc, or FASTA modified; stderr:" >&2
    cat "$work/stderr" >&2
    fails=$((fails + 1))
fi

# 7. Before the index load: a missing index, and --meth without a meth index.
reset_inputs
expect_refused "missing index: alias reported first" "$work/r1.fa" -o "$work/r1.fa" "$work/no-such-index.fa" "$work/r1.fa"
reset_inputs
expect_refused "--meth, no meth index: alias reported first" "$work/r1.fa" --meth -o "$work/r1.fa" "$ref" "$work/r1.fa"

# 8. Controls: a new path, and an existing file that is not an input.
reset_inputs
rm -f "$work/new.sam"
expect_written "control: -o is a new path" "$work/new.sam" -o "$work/new.sam" "$ref" "$work/r1.fa"
echo "stale" > "$work/old.sam"
expect_written "control: -o is an existing non-input file" "$work/old.sam" -o "$work/old.sam" "$ref" "$work/r1.fa"

rc=0
"$BWA_MEM3" mem -o /dev/null "$ref" /dev/null > "$work/stdout" 2> "$work/stderr" || rc=$?
if [[ $rc -eq 0 ]]; then
    echo "PASS: control: -o /dev/null with /dev/null reads"
else
    echo "FAIL: control: -o /dev/null with /dev/null reads: exit $rc; stderr:" >&2
    cat "$work/stderr" >&2
    fails=$((fails + 1))
fi

# Reads from stdin are not a file the -o path can alias.
reset_inputs
echo "stale" > "$work/old.sam"
expect_written "control: reads from stdin" "$work/old.sam" -o "$work/old.sam" "$ref" - < "$work/r1.fa"

# 9. `-o -` with a regular file named `-` that is also the reads.
dash="$work/dash"
mkdir -p "$dash"
cp "$orig" "$dash/-"
rc=0
(cd "$dash" && "$BWA_MEM3" mem --bam -o - "$ref" ./-) > "$work/stdout.bam" 2> "$work/stderr" || rc=$?
if [[ $rc -eq 0 ]] && cmp -s "$orig" "$dash/-" \
    && [[ "$(head -c 2 "$work/stdout.bam" | od -An -tx1 | tr -d ' \n')" == "1f8b" ]]; then
    echo "PASS: --bam -o - writes BAM to stdout, ./- unchanged"
else
    echo "FAIL: --bam -o - with reads ./-: exit $rc, ./- modified, or no BGZF on stdout; stderr:" >&2
    cat "$work/stderr" >&2
    fails=$((fails + 1))
fi
rc=0
(cd "$dash" && "$BWA_MEM3" mem --meth -o - "$ref" ./-) > "$work/stdout" 2> "$work/stderr" || rc=$?
# The index has no methylation index, so getting past the alias check shows
# as the --meth index error.
if [[ $rc -eq 1 ]] && grep -q "ERROR: --meth seed index .* not found" "$work/stderr" \
    && ! grep -q "is the same file as the" "$work/stderr" && cmp -s "$orig" "$dash/-"; then
    echo "PASS: --meth -o - is stdout, not checked against ./-"
else
    echo "FAIL: --meth -o - with reads ./-: exit $rc, no --meth index error, alias error reported, or ./- modified; stderr:" >&2
    cat "$work/stderr" >&2
    fails=$((fails + 1))
fi
rc=0
(cd "$dash" && "$BWA_MEM3" mem "$ref" ./-) > "$work/stdout_plain" 2> "$work/stderr" || rc=$?
if [[ $rc -ne 0 ]]; then
    echo "FAIL: SAM run without -o on reads ./- exited $rc; stderr:" >&2
    cat "$work/stderr" >&2
    fails=$((fails + 1))
fi
rc=0
(cd "$dash" && "$BWA_MEM3" mem -o - "$ref" ./-) > "$work/stdout" 2> "$work/stderr" || rc=$?
# Same records as the run without -o (@PG records the argv, so it is left out).
if [[ $rc -eq 0 ]] && grep -q '^[^@]' "$work/stdout" \
    && cmp -s <(grep -v '^@PG' "$work/stdout_plain") <(grep -v '^@PG' "$work/stdout") \
    && ! grep -q "is the same file as the" "$work/stderr" && cmp -s "$orig" "$dash/-"; then
    echo "PASS: SAM -o - writes the records to stdout, ./- unchanged"
else
    echo "FAIL: SAM -o - with reads ./-: exit $rc, records missing or not those of the run without -o, alias error reported, or ./- modified; stderr:" >&2
    cat "$work/stderr" >&2
    fails=$((fails + 1))
fi
rc=0
(cd "$dash" && "$BWA_MEM3" mem -o ./- "$ref" ./-) > "$work/stdout" 2> "$work/stderr" || rc=$?
if [[ $rc -eq 1 ]] && grep -q "is the same file as the input" "$work/stderr" && cmp -s "$orig" "$dash/-"; then
    echo "PASS: SAM -o ./- names the reads file, refused"
else
    echo "FAIL: SAM -o ./- with reads ./-: exit $rc, or ./- modified; stderr:" >&2
    cat "$work/stderr" >&2
    fails=$((fails + 1))
fi

if [[ $fails -ne 0 ]]; then
    echo "FAIL: $fails check(s) failed" >&2
    exit 1
fi
echo "PASS: mem_output_alias.sh"
