#!/usr/bin/env bash
# test/meth_rg_header_test.sh
#
# Asserts that a `-R '@RG\t...'` read group supplied on the command line is
# declared as an @RG header line and stamped as RG:Z on every record, by every
# record writer (SAM text, --bam, --meth in both containers) and for every
# input layout (single-end, two-file paired, -p interleaved), and that a run
# without -R stamps none.
#
# Bug: `mem --meth` stamped every record with the RG:Z tag derived from the
# user's -R argument, but the meth BAM writer (meth_bam_writer_open) never
# received the assembled hdr_line, so no @RG header line was written. The
# result was a malformed BAM whose records reference a read group ID that the
# header never declares — strict validators (Picard, noodles) reject it.
#
# The assertion is the SAM invariant "every RG:Z tag value must be declared
# by an @RG ID: in the header":
#   * the @RG header line is present and carries ID:<rg>,
#   * every alignment record carries RG:Z:<rg>, and
#   * the RG:Z value matches the declared @RG ID.
# Each case also checks the record count, that paired input came out paired
# (FLAG 0x1), that the -p input's one unpaired read came out single-end (the
# single-end pass of -p), that --bam wrote BGZF, and that
# --compat=bwa-mem2 took effect (no @HD). The reads are cut from phix.fa here.
#
# --meth writes SAM text like the default path; --bam (with or without
# --meth) writes BAM, and reading it back needs samtools. When samtools is
# absent (minimal dev boxes) the --bam cases and the --meth @HD check are
# skipped with a SKIP: line rather than failing; CI always has samtools, so
# they stay enforced there. The last line is "PASS: meth_rg_header_test"
# either way (the completion marker test/run_unit_tests.sh reads).
#
# Usage: test/meth_rg_header_test.sh <bwa-mem3-binary> <fixtures-dir>

set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "usage: $0 <bwa-mem3-binary> <fixtures-dir>" >&2
    exit 2
fi

bin="$1"
fixtures="$2"
ref="$fixtures/phix.fa"
reads="$fixtures/reads.fa"

[[ -x "$bin" ]] || {
    echo "FAIL: bwa-mem3 binary not executable at $bin" >&2
    exit 1
}
[[ -s "$ref" ]] || {
    echo "FAIL: phix.fa missing at $ref" >&2
    exit 1
}
[[ -s "$reads" ]] || {
    echo "FAIL: reads.fa missing at $reads" >&2
    exit 1
}

# A read group whose ID is distinct from every other token so a stray match
# can't accidentally satisfy the assertions.
RG_ID="rg_meth_test"
RG=$'@RG\tID:'"$RG_ID"$'\tSM:sample1\tPL:ILLUMINA'

# shellcheck source=test/framework/dna.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/framework" && pwd)/dna.sh"

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

# assert_rg_consistent <label> <header-text-file> <records-text-file>
# Verifies the SAM invariant: an @RG ID:<RG_ID> line exists, every record
# carries RG:Z:<RG_ID>, and there is at least one record to check.
assert_rg_consistent() {
    local label="$1" hdr="$2" recs="$3"

    # ID:<RG_ID> is always followed by a tab here (SM: trails it in $RG).
    if ! grep -q $'^@RG\t' "$hdr" || ! grep -q $'\tID:'"$RG_ID"$'\t' "$hdr"; then
        echo "FAIL [$label]: no '@RG ... ID:$RG_ID' header line" >&2
        echo "---- header (@RG lines, tabs as <TAB>) ----" >&2
        grep '^@RG' "$hdr" | sed $'s/\t/<TAB>/g' >&2 || echo "(none)" >&2
        echo "-------------------------------------------" >&2
        exit 1
    fi

    local n_recs n_tagged
    n_recs="$(wc -l < "$recs" | tr -d ' ')"
    [[ "$n_recs" -ge 1 ]] || {
        echo "FAIL [$label]: no alignment records emitted" >&2
        exit 1
    }

    # RG:Z:<RG_ID> may be the last tag on a record (no trailing tab) — match
    # a tab-or-end boundary so a record ending in RG:Z still counts.
    n_tagged="$(grep -cE $'\tRG:Z:'"$RG_ID"$'(\t|$)' "$recs" || true)"
    if [[ "$n_tagged" -ne "$n_recs" ]]; then
        echo "FAIL [$label]: $n_tagged/$n_recs records carry RG:Z:$RG_ID" >&2
        exit 1
    fi

    echo "OK:   [$label] @RG ID:$RG_ID declared and all $n_recs records tagged"
}

if [[ ! -s "$ref.bwt.2bit.64" || ! -s "$ref.amb" ||
    ! -s "$ref.ann" || ! -s "$ref.pac" ]]; then
    "$bin" index "$ref" > /dev/null 2>&1 || {
        echo "FAIL: bwa-mem3 index on phix.fa failed" >&2
        exit 1
    }
fi

# --- reads ------------------------------------------------------------------
# 40 FR pairs cut from phix.fa: read 1 is the 100 bases at 1 + 120 * i, read 2
# the reverse complement of the 100 bases ending 299 bases later (a 300 bp
# fragment). Written as two files, and interleaved for -p with one unpaired
# read (s0, the 100 bases at 5001) after the 20th pair, which -p aligns in its
# single-end pass.
awk '!/^>/ { g = g $0 }
    END {
        print "s0", substr(g, 5001, 100)
        for (i = 0; i < 40; ++i)
            print "p" i, substr(g, 1 + 120 * i, 100), substr(g, 1 + 120 * i + 200, 100)
    }' "$ref" > "$tmp/slices.txt"
qual="$(printf '%100s' '' | tr ' ' 'I')"
: > "$tmp/r1.fq"
: > "$tmp/r2.fq"
: > "$tmp/il.fq"
while read -r name fwd1 fwd2; do
    if [[ -z "$fwd2" ]]; then
        printf '@%s\n%s\n+\n%s\n' "$name" "$fwd1" "$qual" > "$tmp/s0.fq"
        continue
    fi
    rc2="$(dna_revcomp "$fwd2")"
    printf '@%s/1\n%s\n+\n%s\n' "$name" "$fwd1" "$qual" >> "$tmp/r1.fq"
    printf '@%s/2\n%s\n+\n%s\n' "$name" "$rc2" "$qual" >> "$tmp/r2.fq"
    printf '@%s/1\n%s\n+\n%s\n@%s/2\n%s\n+\n%s\n' "$name" "$fwd1" "$qual" "$name" "$rc2" "$qual" >> "$tmp/il.fq"
    if [[ "$name" == p19 ]]; then cat "$tmp/s0.fq" >> "$tmp/il.fq"; fi
done < "$tmp/slices.txt"
[[ -s "$tmp/s0.fq" && "$(grep -c '^@s0$' "$tmp/il.fq")" -eq 1 ]] || {
    echo "FAIL: the unpaired read s0 is missing from the -p input" >&2
    exit 1
}

# fq_keys <0|1|2|suffix> <fastq>: one "<name>\t<mate>" line per read, the
# name without its /1 or /2. The mate is the number given, or with "suffix" the
# read's own /1 or /2 (0 without one), as mem reports it in FLAG.
fq_keys() {
    awk -v mate="$1" 'NR % 4 == 1 {
        n = substr($1, 2)
        m = mate
        if (mate == "suffix") m = n ~ /\/1$/ ? 1 : (n ~ /\/2$/ ? 2 : 0)
        sub(/\/[12]$/, "", n)
        print n "\t" m
    }' "$2"
}

# rg_case <label> <bam|sam> <rg|none> <records> <se|pe|p> <compat: 0|1> <mem args...>
# Runs mem into $tmp/case.out and checks it: the output format, the record
# count, the pairing the layout implies, that the primary records are the input
# reads (each once), --compat=bwa-mem2's missing @HD, and
# then RG: with "rg" the header declares $RG_ID and every record carries
# RG:Z:$RG_ID; with "none" no record carries an RG tag.
rg_case() {
    local label="$1" fmt="$2" expect="$3" want_n="$4" layout="$5" compat="$6"
    shift 6
    "$bin" mem -o "$tmp/case.out" "$@" 2> "$tmp/case.err" || {
        echo "FAIL [$label]: bwa-mem3 mem exited non-zero" >&2
        cat "$tmp/case.err" >&2
        exit 1
    }
    if [[ "$fmt" == bam ]]; then
        # BGZF starts with the gzip magic; SAM text would start with '@'.
        if [[ "$(od -An -tx1 -N2 "$tmp/case.out" | tr -d ' \n')" != 1f8b ]]; then
            echo "FAIL [$label]: the output is not BGZF" >&2
            exit 1
        fi
        samtools view -h "$tmp/case.out" > "$tmp/case.sam" 2> /dev/null || {
            echo "FAIL [$label]: samtools could not read the BAM" >&2
            exit 1
        }
    else
        cp "$tmp/case.out" "$tmp/case.sam"
    fi
    grep '^@' "$tmp/case.sam" > "$tmp/case.hdr" || true
    grep -v '^@' "$tmp/case.sam" > "$tmp/case.recs" || true
    local n_recs
    n_recs="$(wc -l < "$tmp/case.recs" | tr -d ' ')"
    if [[ "$n_recs" -ne "$want_n" ]]; then
        echo "FAIL [$label]: $n_recs records, expected $want_n" >&2
        exit 1
    fi
    # Records that break the layout's pairing: under pe every record is paired;
    # under -p every record is paired except s0's one, which is not.
    local n_bad
    n_bad="$(awk -F '\t' -v layout="$layout" '
        { paired = int($2) % 2 == 1 }
        layout == "pe" && !paired { bad++ }
        layout == "p" && $1 != "s0" && !paired { bad++ }
        layout == "p" && $1 == "s0" { if (paired) bad++; else s0++ }
        END { if (layout == "p" && s0 != 1) bad++; print bad + 0 }' "$tmp/case.recs")"
    if [[ "$n_bad" -ne 0 ]]; then
        echo "FAIL [$label]: $n_bad records do not match the $layout layout's pairing" >&2
        exit 1
    fi
    # Each input read is one primary record: the primary records' (QNAME,
    # mate number) multiset must equal the generated FASTQs', so a lost or
    # duplicated pair cannot pass on the count, pairing flags and RG tags.
    case "$layout" in
        se) fq_keys 0 "$tmp/r1.fq" ;;
        pe) fq_keys 1 "$tmp/r1.fq" && fq_keys 2 "$tmp/r2.fq" ;;
        p) fq_keys suffix "$tmp/il.fq" ;;
    esac | sort > "$tmp/case.want"
    awk -F '\t' 'int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 {
        m = int($2 / 64) % 2 ? 1 : (int($2 / 128) % 2 ? 2 : 0)
        print $1 "\t" m
    }' "$tmp/case.recs" | sort > "$tmp/case.got"
    if ! cmp -s "$tmp/case.want" "$tmp/case.got"; then
        echo "FAIL [$label]: the primary records are not the input reads, each once (want vs got):" >&2
        diff "$tmp/case.want" "$tmp/case.got" | head -n 10 >&2 || true
        exit 1
    fi
    if [[ "$compat" == 1 ]] && grep -q '^@HD' "$tmp/case.hdr"; then
        echo "FAIL [$label]: --compat=bwa-mem2 wrote an @HD line" >&2
        exit 1
    fi
    if [[ "$expect" == rg ]]; then
        assert_rg_consistent "$label" "$tmp/case.hdr" "$tmp/case.recs"
    else
        local n_tagged
        n_tagged="$(grep -c $'\tRG:' "$tmp/case.recs" || true)"
        if [[ "$n_tagged" -ne 0 ]]; then
            echo "FAIL [$label]: $n_tagged/$n_recs records carry an RG tag without -R" >&2
            exit 1
        fi
        echo "OK:   [$label] no -R, none of $n_recs records tagged"
    fi
}

# rg_layouts <bam|sam> <compat: 0|1> <label-prefix> <mem args...>: the three
# input layouts with -R, and paired input without it. One thread count: on
# 81 reads every pass is one work item, so more threads reach no other path.
rg_layouts() {
    local fmt="$1" compat="$2" prefix="$3"
    shift 3
    rg_case "$prefix SE" "$fmt" rg 40 se "$compat" "$@" -R "$RG" "$ref" "$tmp/r1.fq"
    rg_case "$prefix PE" "$fmt" rg 80 pe "$compat" "$@" -R "$RG" "$ref" "$tmp/r1.fq" "$tmp/r2.fq"
    rg_case "$prefix -p" "$fmt" rg 81 p "$compat" "$@" -R "$RG" -p "$ref" "$tmp/il.fq"
    rg_case "$prefix PE no -R" "$fmt" none 80 pe "$compat" "$@" "$ref" "$tmp/r1.fq" "$tmp/r2.fq"
}

# --- SAM text ---------------------------------------------------------------
rg_layouts sam 0 "SAM"
rg_layouts sam 1 "SAM --compat=bwa-mem2" --compat=bwa-mem2

# --meth requires the D3 seed index built with `index --meth`. Check the full
# artifact set (the four seed FMI files), not just one,
# so a partial index left by an interrupted run is rebuilt rather than skipped —
# matching the plain index above. The seed has no `.0123` (never read in
# --meth; extension uses the original reference, which itself pac-fetches).
if [[ ! -s "$ref.meth.bwt.2bit.64" ||
    ! -s "$ref.meth.amb" || ! -s "$ref.meth.ann" ||
    ! -s "$ref.meth.pac" ]]; then
    "$bin" index --meth --force "$ref" > /dev/null 2>&1 \
        || {
            echo "FAIL: bwa-mem3 index --meth on phix.fa failed" >&2
            exit 1
        }
fi

# --meth writes SAM text unless --bam is given, through its own writer.
rg_layouts sam 0 "--meth" --meth

# --- --bam and --meth --bam: BAM output (needs samtools to read it back) ----
if ! command -v samtools > /dev/null 2>&1; then
    echo "SKIP: samtools not found; --bam, --meth --bam and the --meth @HD check not run"
    echo "PASS: meth_rg_header_test"
    exit 0
fi

rg_layouts bam 0 "--bam" --bam

rg_layouts bam 0 "--meth --bam" --meth --bam

# --- --meth @HD de-dup: a user -H @HD must suppress the default @HD ---------
# meth_bam_writer_open emits a default @HD (BWAMEM3_DEFAULT_HD_LINE,
# "@HD VN:1.5 SO:unsorted GO:query") UNLESS the
# user's -H already supplies an @HD (the hdr_text_has_type() guard). Without
# that guard htslib would write two @HD lines (it does not de-dup @HD). Pass a
# DISTINCT @HD (SO:coordinate) alongside -R and assert the output carries
# exactly one @HD line and it is the user's — proving the default was
# suppressed and the user's line survived. This pins the guard that the -R
# assertions above never exercise (an @RG line carries no @HD).
USER_HD=$'@HD\tVN:1.6\tSO:coordinate'
"$bin" mem --meth -R "$RG" -H "$USER_HD" "$ref" "$reads" \
    > "$tmp/meth_hd.bam" 2> "$tmp/meth_hd.err" || {
    echo "FAIL: bwa-mem3 mem --meth -H @HD exited non-zero" >&2
    cat "$tmp/meth_hd.err" >&2
    exit 1
}
samtools view -H "$tmp/meth_hd.bam" > "$tmp/meth_hd.hdr" 2> /dev/null \
    || {
        echo "FAIL: samtools could not read --meth -H @HD BAM header" >&2
        exit 1
    }

n_hd="$(grep -c $'^@HD\t' "$tmp/meth_hd.hdr" || true)"
if [[ "$n_hd" -ne 1 ]]; then
    echo "FAIL [--meth @HD dedup]: expected exactly 1 @HD line, got $n_hd" >&2
    echo "---- header @HD lines (tabs as <TAB>) ----" >&2
    grep '^@HD' "$tmp/meth_hd.hdr" | sed $'s/\t/<TAB>/g' >&2 || echo "(none)" >&2
    echo "------------------------------------------" >&2
    exit 1
fi
if ! grep -qE $'^@HD\t.*\tSO:coordinate(\t|$)' "$tmp/meth_hd.hdr"; then
    echo "FAIL [--meth @HD dedup]: the surviving @HD is not the user's (SO:coordinate)" >&2
    grep '^@HD' "$tmp/meth_hd.hdr" | sed $'s/\t/<TAB>/g' >&2
    exit 1
fi
echo "OK:   [--meth @HD dedup] exactly one @HD line, user's SO:coordinate preserved"

echo "PASS: meth_rg_header_test"
