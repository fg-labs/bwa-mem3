#!/usr/bin/env bash
# test/regression/mem_io_cli.sh
#
# End-to-end checks of `bwa-mem3 mem` input and output that no other test
# makes, on the synthetic reference (test/fixtures/mem_synth.fa; the header of
# test/tools/mem_synth_ref.c lists its contigs and planted repeats), with every
# expected value worked out from the reference by hand. What the suite already
# covers is left out: the common records (mem_cli_basics.sh), the readers and
# codecs (test/unit/test_mem_io_reader.cpp, fr_fastq_diff_test.c,
# fast_reader_selftest.c, input_fail_fast.sh), the record and header writers
# (test/unit/test_mem_io_*.cpp), BAM output (bam_*.sh) and threading
# (thread_determinism.sh, stream_output_order.sh).
#
# The reads are slices of the synthetic reference, so each field follows from
# the slice and the default scoring (-A 1 -B 4 -O 6 -E 1 -L 5). A unique exact
# 100 bp hit has MAPQ 60, NM 0, MD 100, AS 100 and XS 0.
#
# Checks under each SIMD tier this host can run (mem_cli_tiers), whose SAM must
# also be byte-identical across tiers (@PG aside):
#   bases   ctg1:1401-1500 in lower case: SEQ upper case. ctg1:1601-1700 with
#           read base 50 an R: SEQ shows N there, NM 1, MD 49<ref>50, AS 98 (N
#           scores -1). The reverse complement of ctg1:2601-2700 with read base
#           30 an N: FLAG 16, SEQ the reference with N at base 71, NM 1,
#           MD 70<ref>29, AS 98. Records come out in input order.
#   split   a read made of ctg1:101-160 and ctg3:2601-2640: primary 60M40S on
#           ctg1:101, supplementary FLAG 2048 on ctg3:2601 as 60H40M with
#           SEQ/QUAL of the 40 aligned bases only, SA:Z naming the other hit
#           with S clips; MAPQ 60 on both. -Y keeps S clips and the whole
#           SEQ/QUAL on the supplementary; -M flags it 256 instead, so each
#           split read gives exactly its primary and one 256 record.
#   -5      a read made of ctg3:2601-2640 then ctg1:4101-4160: by default the
#           longer ctg1 hit is primary; with -5 the ctg3 hit (the read's 5'
#           end). -5 also implies -q: a read made of block R's ctg1:2101-2140
#           (three copies, MAPQ 0) then ctg1:4101-4160 gets the repeat hit as
#           its primary under -5, and its supplementary on ctg1:4101 (40H60M)
#           keeps MAPQ 60 instead of being capped at the primary's 0.
#   XA HN   a read inside block R (ctg1:2101-2200): the primary hit plus the XA
#           entries are exactly the three copies (ctg1 +2101, ctg2 +1101,
#           ctg4 -201), each 100M NM 0, and HN:i:2; -u writes those entries
#           with the score (100) and MAPQ (0) appended as XB:Z and drops XA:Z
#           (the -u help text, docs/src/cli/mem.md and
#           docs/src/user-guide/output.md).
#
# Checks of option and input wiring, run once (the tier does not matter):
#   reader  --legacy-reader, and gzip arriving on a pipe (/dev/stdin), give the
#           default run's SAM; so does --legacy-reader on a read with the
#           bytes 0x00 0x01 at bases 51-52, which both readers keep whole
#           (100M, SEQ A and C there, NM 2, AS 90). A gzip file cut short
#           after a whole member makes mem exit nonzero with --legacy-reader,
#           which reads the cut as end of file, so the failure comes from
#           main_mem closing the input. A lone '>' as the last byte, after
#           FASTQ or FASTA records, and a lone '@' after FASTA records, add no
#           record, under both readers alike; a lone '@' after FASTQ records is
#           a record cut before its '+' line, which both readers reject.
#   -C      appends the comment verbatim after the tags, leaving out a tag
#           the aligner also writes (NM:i:5 after the aligner's NM, XR under
#           -V), in SAM text, --bam and --meth and under both --compat targets.
#   -R -H   the @-lines of an -H file and the -R line reach the header, and
#           the file's non-header line appears nowhere in the output. An -R
#           line with an empty ID: exits 1 with "empty ID" on stderr and
#           writes nothing, by default and under --compat=bwa-mem and
#           --compat=bwa-mem2 (bwa 0.7.19 and bwa-mem2 v2.2.1 accept it and
#           tag no record). An -H
#           path that cannot be opened exits 1 naming the path and the cause
#           and writes nothing: a missing file, an empty path (given a
#           reference with no index, so the error comes before the load), a
#           directory, and a missing file under --compat=bwa-mem
#           --compat-allow-divergent.
#   --bam   --bam=6 with -C and -R, decoded with samtools, equals the SAM text.
#           --bam -o into a missing directory exits 1 naming the path and
#           writes nothing to stdout, and -v 4 -t 20 --bam=6 reports the
#           default deflate pool, 5 threads.
#   -V      against a copy of the reference whose ctg1 header carries the
#           description "first contig<TAB>desc": XR:Z:first contig desc.
#   empty   a read with no bases is unmapped (FLAG 4, no position) with SEQ
#           and QUAL "*"; SAM has no empty SEQ. As pairs (-p): an empty read 2
#           beside a forward and a reverse-strand read 1, an empty read 1
#           beside a mapped read 2, and both ends empty. The empty ends get SEQ
#           and QUAL "*", FLAG and the mate fields are those of any unmapped
#           end (placed at a mapped mate on its strand, else no position), the
#           same under --compat=bwa-mem and --compat=bwa-mem2, and --bam
#           decodes to the same SAM text (single-end and pairs).
#   OUT_BUFFER  BWA_MEM3_OUT_BUFFER=0 (the C library's buffer), =4096 and
#           =268435456 (the accepted range's ends) give the default run's SAM with
#           no warning, as does -o; a value that is not 0 or a byte count in
#           4096..268435456 is reported on stderr and the default kept.
#   -o -    writes the default run's SAM to stdout, as under --bam, and creates
#           no file named - in the working directory; -o ./- writes that SAM to
#           a file named - and nothing to stdout; under --compat=bwa-mem, -o -
#           writes that mode's stdout SAM. That -o - is not refused when the
#           reads are a file named - (#930) is checked by mem_output_alias.sh.
#   -p      interleaved pairs with a single-end read between them: the single
#           read stays in its input position as a single-end record; without
#           it, -p on one interleaved file equals the two-file run byte for
#           byte. With -K 300 the batch reaches its size at the single read, an
#           odd count; it is not cut between qq/1 and qq/2, with either reader,
#           and under --meth qq/2 keeps the read-2 conversion (XR:Z:GA). With
#           -K 50, below one read's length, every batch is one template (a pair
#           or the single read), so qq is still a pair: the same SAM as -K 300
#           (both under --tie-break name, as the default ids move with the
#           cut), with either reader, and still a pair under --meth. On input
#           with no pair (pp, qq, then inR with its three equal-score
#           placements), -K 50 gives the one-batch SAM with either reader at
#           the default tie-break: a single read's id is its index in the
#           whole input, not in its batch.
#
# Inputs (env vars):
#   BWA_MEM3       path to the bwa-mem3 binary under test
#   MEM_CLI_TIERS  (optional) tiers to run instead of every runnable one
#   MEM_CLI_KEEP   (optional) 1 keeps the work directory
#   MEM_IO_CLI_REQUIRE_TOOLS (optional) 1 makes a missing samtools a failed
#                  check instead of a SKIP
# No staged inputs: the reference is committed, the reads are sliced from it.
# Optional tool: samtools (the --bam decode checks), reported as SKIP when
# missing.

# Many arguments are awk programs or awk conditions (mem_cli_count), so `$1`,
# `$NF` and the like in single quotes are awk's fields, never the shell's.
# shellcheck disable=SC2016
set -euo pipefail

# shellcheck source=test/framework/mem_cli.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/mem_cli.sh"

mem_cli_init mem_io_cli
mem_cli_setup_synth
ref="$MEM_CLI_SYNTH"
work="$MEM_CLI_WORK"

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# qual_string <len> <salt>
#   A quality string of <len> printable characters ('#'..'J'), varied so that
#   an offset, trimming or reversal error moves a visible character.
qual_string() {
    awk -v n="$1" -v s="$2" 'BEGIN {
        for (i = 0; i < n; i++) printf "%c", 35 + (i * 7 + s) % 40
        printf "\n"
    }'
}

# reverse_string <s>
reverse_string() {
    printf '%s\n' "$1" | rev
}

# check_fields <label> <sam> <qname> <FLAG RNAME POS MAPQ CIGAR> <SEQ> <QUAL>
#              <tags>
#   The one primary record of <qname>: columns 2-6, SEQ, QUAL and the optional
#   fields (TAB-joined) as expected.
check_fields() {
    local rec
    rec="$(mem_cli_primary "$2" "$3")"
    mem_cli_expect "$1: $3 FLAG RNAME POS MAPQ CIGAR" "$4" \
        "$(printf '%s\n' "$rec" | awk -F '\t' '{ print $2, $3, $4, $5, $6 }')"
    mem_cli_expect "$1: $3 SEQ" "$5" "$(mem_cli_col "$rec" 10)"
    mem_cli_expect "$1: $3 QUAL" "$6" "$(mem_cli_col "$rec" 11)"
    mem_cli_expect "$1: $3 tags" "$7" \
        "$(mem_cli_tags "$rec")"
}

# record_of <sam> <qname> <flag>: the record of <qname> with exactly <flag>.
record_of() {
    awk -F '\t' -v q="$2" -v f="$3" '!/^@/ && $1 == q && $2 == f' "$1"
}

# unpaired_names <sam>: the names of the records without 0x1, in output order,
# each followed by a space.
unpaired_names() {
    mem_cli_records "$1" | awk -F '\t' '$2 % 2 == 0 { printf "%s ", $1 }'
}

# overhang_clean <ref-bases> <read-bases>
#   Prints "yes" when extending an alignment base by base into <ref-bases>
#   with <read-bases> never reaches a positive running score (+1 match, -4
#   mismatch): the local extension then stops exactly at the junction, which
#   is what the hand-derived CIGARs of the split reads assume.
overhang_clean() {
    awk -v r="$1" -v q="$2" 'BEGIN {
        s = 0; ok = "yes"
        for (i = 1; i <= length(q) && i <= length(r); i++) {
            s += (substr(r, i, 1) == substr(q, i, 1)) ? 1 : -4
            if (s >= 0) ok = "no"
        }
        print ok
    }'
}

# need_samtools <label>
#   Succeeds when samtools is on PATH. Otherwise records <label> as a SKIP, or
#   as a failed check under MEM_IO_CLI_REQUIRE_TOOLS=1, and fails.
need_samtools() {
    if command -v samtools > /dev/null 2>&1; then
        return 0
    elif [[ ${MEM_IO_CLI_REQUIRE_TOOLS:-0} == 1 ]]; then
        mem_cli_expect "$1" "samtools installed" \
            "samtools not found (MEM_IO_CLI_REQUIRE_TOOLS=1)"
    else
        mem_cli_skip "$1" "samtools not installed"
    fi
    return 1
}

# bam_same_as_sam <label> <sam> <bam>
#   <bam> decoded by samtools (header included) equals the SAM text <sam>,
#   @PG aside. A BAM samtools cannot decode fails the check.
bam_same_as_sam() {
    if ! samtools view -h "$3" > "$3.sam" 2> "$3.decode.err"; then
        echo "note: samtools could not decode $3:" >&2
        sed -n 1,5p "$3.decode.err" >&2
        : > "$3.sam" # mem_cli_same_file fails on an empty file
    fi
    mem_cli_same_file "$1" "$2" "$3.sam"
}

# expect_fail_line <label> <status> <stderr-line> <tier> <out> [mem args...]
#   Three checks on `mem <args>` (run as mem_cli_mem_status runs it): it exits
#   with exactly <status>, one stderr line is exactly <stderr-line>, and it
#   writes nothing to stdout.
expect_fail_line() {
    local label="$1" status="$2" line="$3" out="$5" got=no
    shift 3
    mem_cli_mem_status "$@"
    mem_cli_expect "$label: exits $status" "$status" "$MEM_CLI_STATUS"
    grep -qxF -- "$line" "$out.err" && got=yes
    mem_cli_expect "$label: names the path and the cause" yes "$got"
    mem_cli_expect "$label: writes nothing to stdout" 0 "$(wc -c < "$out" | tr -d ' ')"
}

tab="$(printf '\t')"

# ---------------------------------------------------------------------------
# Reads
# ---------------------------------------------------------------------------

s_exact="$(mem_cli_seq "$ref" ctg1 1001 100)"
s_lower_ref="$(mem_cli_seq "$ref" ctg1 1401 100)"
s_lower="$(printf '%s\n' "$s_lower_ref" | tr 'ACGT' 'acgt')"
s_iupac_ref="$(mem_cli_seq "$ref" ctg1 1601 100)"
s_iupac="$(mem_cli_subst "$s_iupac_ref" 50 R)"
s_iupac_sam="$(mem_cli_subst "$s_iupac_ref" 50 N)"
iupac_ref_base="${s_iupac_ref:49:1}"
s_revn_ref="$(mem_cli_seq "$ref" ctg1 2601 100)"
s_revn="$(mem_cli_subst "$(dna_revcomp "$s_revn_ref")" 30 N)"
s_revn_sam="$(mem_cli_subst "$s_revn_ref" 71 N)"
revn_ref_base="${s_revn_ref:70:1}"

q_exact="$(qual_string 100 1)"
q_lower="$(qual_string 100 3)"
q_iupac="$(qual_string 100 4)"
q_revn="$(qual_string 100 15)"
c_exact="BC:Z:ACGT${tab}RX:Z:AAC"
c_dup="NM:i:5${tab}XY:Z:keep${tab}AS:i:7"

{
    mem_cli_fq "exact/1 $c_exact" "$s_exact" "$q_exact"
    mem_cli_fq lower/2 "$s_lower" "$q_lower"
    mem_cli_fq iupac "$s_iupac" "$q_iupac"
    mem_cli_fq revn "$s_revn" "$q_revn"
} > "$work/fmt.fq"

# A gzip file cut short right after a whole member, in the 10-byte header of a
# second one, so what does decode is whole records and only the cut itself can
# fail the run.
gzip -c "$work/fmt.fq" > "$work/cut.fq.gz"
dd if="$work/cut.fq.gz" bs=10 count=1 2> /dev/null > "$work/cut.hdr"
cat "$work/cut.hdr" >> "$work/cut.fq.gz"

# Split reads. Part A ctg1:101-160, part B ctg3:2601-2640, part A5
# ctg1:4101-4160.
s_a="$(mem_cli_seq "$ref" ctg1 101 60)"
s_b="$(mem_cli_seq "$ref" ctg3 2601 40)"
s_a5="$(mem_cli_seq "$ref" ctg1 4101 60)"
# Part R5: block R's ctg1:2101-2140, for the -5 MAPQ check.
s_r5="$(mem_cli_seq "$ref" ctg1 2101 40)"
q_split="$(qual_string 100 11)"
# The hand-derived CIGARs assume each part's alignment ends exactly at the
# junction; check that against the reference bases beyond each part.
# Each entry: label|reference bases beyond the part|read bases beyond it, both
# read outwards from the junction.
for pre in \
    "chim: ctg1 hit into B|$(mem_cli_seq "$ref" ctg1 161 40)|$s_b" \
    "chim: ctg3 hit into A|$(reverse_string "$(mem_cli_seq "$ref" ctg3 2541 60)")|$(reverse_string "$s_a")" \
    "chim5: ctg3 hit into A5|$(mem_cli_seq "$ref" ctg3 2641 60)|$s_a5" \
    "chim5: ctg1 hit into B|$(reverse_string "$(mem_cli_seq "$ref" ctg1 4061 40)")|$(reverse_string "$s_b")" \
    "chimR: ctg1 hit into R|$(reverse_string "$(mem_cli_seq "$ref" ctg1 4061 40)")|$(reverse_string "$s_r5")"; do
    label="${pre%%|*}"
    rest="${pre#*|}"
    if [[ $(overhang_clean "${rest%%|*}" "${rest#*|}") != yes ]]; then
        echo "FAIL: mem_io_cli: split-read precondition '$label' does not hold for this reference" >&2
        exit 1
    fi
done
{
    mem_cli_fq chim "$s_a$s_b" "$q_split"
    mem_cli_fq chim5 "$s_b$s_a5" "$q_split"
} > "$work/split.fq"
# Kept out of split.fq: its repeat hit would add records to the -M check.
mem_cli_fq chimR "$s_r5$s_a5" "$q_split" > "$work/split_rep.fq"

# A read inside block R (three copies), for the XA/HN checks.
mem_cli_fq inR "$(mem_cli_seq "$ref" ctg1 2101 100)" "$(qual_string 100 12)" > "$work/xa.fq"

# hits <sam> <qname>: the primary hit and its XA entries as
# "contig,strand+POS,CIGAR,NM", sorted, space-separated.
hits() {
    local rec strand=+
    rec="$(mem_cli_primary "$1" "$2")"
    if (($(mem_cli_col "$rec" 2) / 16 % 2 == 1)); then strand=-; fi
    {
        printf '%s,%s%s,%s,%s;' "$(mem_cli_col "$rec" 3)" "$strand" \
            "$(mem_cli_col "$rec" 4)" "$(mem_cli_col "$rec" 6)" "$(mem_cli_tag "$rec" NM)"
        mem_cli_tag "$rec" XA
    } | tr ';' '\n' | awk 'NF' | LC_ALL=C sort | tr '\n' ' '
}

# -V: a copy of the reference with a description in the ctg1 header.
vref="$work/vref/$(mem_cli_ref_name vref)"
mkdir -p "$work/vref"
awk -v t="$tab" '/^>ctg1$/ { print ">ctg1 first contig" t "desc"; next } { print }' "$ref" > "$vref"
mem_cli_index "$vref"

# --meth: a copy of the reference with a --meth index.
mref="$work/mref/$(mem_cli_ref_name mref)"
mkdir -p "$work/mref"
cp "$ref" "$mref"
mem_cli_index "$mref" --meth

# -H file: two header lines with a non-header line between them.
printf '@CO\tfrom file 1\nnot a header line\n@CO\tfrom file 2\n' > "$work/hdr.txt"

# Pairs. pp: FR, read 1 forward at ctg1:1001, read 2 the reverse complement of
# ctg1:1201-1300. qq: read 1 the reverse complement of ctg2:3201-3300, read 2
# forward at ctg2:3001. A single-end read between them.
{
    mem_cli_fq pp/1 "$s_exact" "$q_exact"
    mem_cli_fq pp/2 "$(dna_revcomp "$(mem_cli_seq "$ref" ctg1 1201 100)")" "$(qual_string 100 2)"
    mem_cli_fq single "$(mem_cli_seq "$ref" ctg1 4001 100)" "$q_lower"
    mem_cli_fq qq/1 "$(dna_revcomp "$(mem_cli_seq "$ref" ctg2 3201 100)")" "$q_iupac"
    mem_cli_fq qq/2 "$(mem_cli_seq "$ref" ctg2 3001 100)" "$(qual_string 100 5)"
} > "$work/pairs.fq"
awk 'NR < 9 || NR > 12' "$work/pairs.fq" > "$work/pairs_nosingle.fq"
awk 'int((NR - 1) / 4) % 2 == 0' "$work/pairs_nosingle.fq" > "$work/pairs_r1.fq"
awk 'int((NR - 1) / 4) % 2 == 1' "$work/pairs_nosingle.fq" > "$work/pairs_r2.fq"

# out <name>: the SAM path of run <name> under the current tier.
out() {
    printf '%s/%s.%s.sam' "$work" "$1" "$tier"
}

# ---------------------------------------------------------------------------
# Alignment checks, under each tier
# ---------------------------------------------------------------------------

# Every SAM named here is compared across tiers at the end.
sams="default split y_opt m_opt p5 xa u_opt"

first_tier=""
for tier in $(mem_cli_tiers); do

    # --- Read bases in SEQ, NM, MD and AS --------------------------------------
    sam="$(out default)"
    mem_cli_mem "$tier" "$sam" "$ref" "$work/fmt.fq"
    t100="NM:i:0${tab}MD:Z:100${tab}AS:i:100${tab}XS:i:0${tab}HN:i:0"
    check_fields "$tier" "$sam" lower "0 ctg1 1401 60 100M" "$s_lower_ref" "$q_lower" "$t100"
    check_fields "$tier" "$sam" iupac "0 ctg1 1601 60 100M" "$s_iupac_sam" "$q_iupac" \
        "NM:i:1${tab}MD:Z:49${iupac_ref_base}50${tab}AS:i:98${tab}XS:i:0${tab}HN:i:0"
    check_fields "$tier" "$sam" revn "16 ctg1 2601 60 100M" "$s_revn_sam" "$(reverse_string "$q_revn")" \
        "NM:i:1${tab}MD:Z:70${revn_ref_base}29${tab}AS:i:98${tab}XS:i:0${tab}HN:i:0"
    mem_cli_expect "$tier: one record per read, in input order" "exact lower iupac revn " \
        "$(mem_cli_records "$sam" | awk -F '\t' '{ printf "%s ", $1 }')"

    # --- Split reads: SA, hard and soft clips, -Y, -M, -5 ----------------------
    sp="$(out split)"
    mem_cli_mem "$tier" "$sp" "$ref" "$work/split.fq"
    mem_cli_expect "$tier: chim primary" \
        "chim 0 ctg1 101 60 60M40S $s_a$s_b $q_split SA:Z:ctg3,2601,+,60S40M,60,0;" \
        "$(record_of "$sp" chim 0 | awk -F '\t' '{ print $1, $2, $3, $4, $5, $6, $10, $11, $16 }')"
    mem_cli_expect "$tier: chim supplementary (hard-clipped SEQ/QUAL)" \
        "chim 2048 ctg3 2601 60 60H40M $s_b ${q_split:60} NM:i:0 MD:Z:40 AS:i:40 SA:Z:ctg1,101,+,60M40S,60,0;" \
        "$(record_of "$sp" chim 2048 | awk -F '\t' '{ print $1, $2, $3, $4, $5, $6, $10, $11, $12, $13, $14, $16 }')"
    mem_cli_expect "$tier: chim5 primary is the longer hit" \
        "chim5 0 ctg1 4101 60 40S60M|chim5 2048 ctg3 2601 60 40M60H $s_b ${q_split:0:40}" \
        "$(record_of "$sp" chim5 0 | awk -F '\t' '{ printf "%s %s %s %s %s %s|", $1, $2, $3, $4, $5, $6 }')$(record_of "$sp" chim5 2048 | awk -F '\t' '{ print $1, $2, $3, $4, $5, $6, $10, $11 }')"

    mem_cli_mem "$tier" "$(out y_opt)" -Y "$ref" "$work/split.fq"
    mem_cli_expect "$tier: -Y supplementary keeps S clips and the whole read" \
        "chim 2048 ctg3 2601 60S40M $s_a$s_b $q_split" \
        "$(record_of "$(out y_opt)" chim 2048 | awk -F '\t' '{ print $1, $2, $3, $4, $6, $10, $11 }')"

    mem_cli_mem "$tier" "$(out m_opt)" -M "$ref" "$work/split.fq"
    # Implied by the four-record check below, but kept: on a FLAG change it
    # names the 256 records alone, a clearer failure than the whole list.
    mem_cli_expect "$tier: -M flags the shorter hits 256, not 2048" "chim 256 ctg3 2601|chim5 256 ctg3 2601|" \
        "$(mem_cli_records "$(out m_opt)" | awk -F '\t' '$2 >= 256 { printf "%s %s %s %s|", $1, $2, $3, $4 }')"
    # Every record of the run: each read's primary as without -M, then its
    # 256 record; nothing else (a second primary or a duplicate would show).
    mem_cli_expect "$tier: -M gives four records, one primary per split read" \
        "chim 0 ctg1 101 60 60M40S|chim 256 ctg3 2601 60 60H40M|chim5 0 ctg1 4101 60 40S60M|chim5 256 ctg3 2601 60 40M60H|" \
        "$(mem_cli_records "$(out m_opt)" | awk -F '\t' '{ printf "%s %s %s %s %s %s|", $1, $2, $3, $4, $5, $6 }')"

    mem_cli_mem "$tier" "$(out p5)" -5 "$ref" "$work/split.fq"
    mem_cli_expect "$tier: -5 makes the 5' hit primary" \
        "chim5 0 ctg3 2601 60 40M60S|chim5 2048 ctg1 4101 60 40H60M $s_a5 ${q_split:40}" \
        "$(record_of "$(out p5)" chim5 0 | awk -F '\t' '{ printf "%s %s %s %s %s %s|", $1, $2, $3, $4, $5, $6 }')$(record_of "$(out p5)" chim5 2048 | awk -F '\t' '{ print $1, $2, $3, $4, $5, $6, $10, $11 }')"
    # Which copy of R the primary names is a tie, so only its MAPQ is checked.
    mem_cli_mem "$tier" "$(out p5_rep)" -5 "$ref" "$work/split_rep.fq"
    mem_cli_expect "$tier: -5 implies -q: the supplementary keeps MAPQ 60 over the repeat primary's 0" \
        "chimR 0 0|chimR 2048 ctg1 4101 60 40H60M" \
        "$(record_of "$(out p5_rep)" chimR 0 | awk -F '\t' '{ printf "%s %s %s|", $1, $2, $5 }')$(record_of "$(out p5_rep)" chimR 2048 | awk -F '\t' '{ print $1, $2, $3, $4, $5, $6 }')"

    # --- XA, HN, -u ------------------------------------------------------------
    mem_cli_mem "$tier" "$(out xa)" "$ref" "$work/xa.fq"
    # R is at ctg1:2001 and ctg2:1001 (+) and reverse-complemented at ctg4:101;
    # the read's R offsets 100-199 sit at ctg4:201-300 on the reverse strand.
    mem_cli_expect "$tier: inR primary + XA hits" \
        "ctg1,+2101,100M,0 ctg2,+1101,100M,0 ctg4,-201,100M,0 " "$(hits "$(out xa)" inR)"
    mem_cli_expect "$tier: HN counts the inR read's two other hits" 2 \
        "$(mem_cli_tag "$(mem_cli_primary "$(out xa)" inR)" HN)"
    mem_cli_mem "$tier" "$(out u_opt)" -u "$ref" "$work/xa.fq"
    u_rec="$(mem_cli_primary "$(out u_opt)" inR)"
    # All the entries in one XB:Z field and none left in XA (see the header).
    # Every XB field is listed, type included, so a second XB or one of
    # another type also fails.
    mem_cli_expect "$tier: -u XB is the XA entries plus score 100 and MAPQ 0" \
        "XB:Z:$(mem_cli_tag "$(mem_cli_primary "$(out xa)" inR)" XA | sed 's/;/,100,0;/g')" \
        "$(printf '%s\n' "$u_rec" | awk -F '\t' '{ for (i = 12; i <= NF; i++) if (substr($i, 1, 3) == "XB:") print $i }')"
    # A literal tag test, so an empty XA:Z: tag also fails.
    u_has_xa=no
    [[ $u_rec != *$'\t'XA:Z:* ]] || u_has_xa=yes
    mem_cli_expect "$tier: -u writes no XA tag" no "$u_has_xa"

    if [[ -z $first_tier ]]; then
        first_tier="$tier"
    else
        for s in $sams; do
            mem_cli_same_file "$s SAM identical, $first_tier vs $tier" \
                "$work/$s.$first_tier.sam" "$(out "$s")"
        done
    fi
done

if [[ $(mem_cli_tiers | wc -l) -lt 2 ]]; then
    mem_cli_skip "SAM identical across tiers" "only one tier ($first_tier) runs on this host"
fi

# ---------------------------------------------------------------------------
# Option and input wiring, once (under the first tier)
# ---------------------------------------------------------------------------

tier="$first_tier"
sam="$(out default)"

# --- Readers -------------------------------------------------------------------
mem_cli_mem "$tier" "$(out legacy)" --legacy-reader "$ref" "$work/fmt.fq"
mem_cli_same_file "--legacy-reader gives the default reader's SAM" "$sam" "$(out legacy)"
# A read with the bytes 0x00 0x01 at bases 51-52: both readers keep all 100 bases.
# A byte below 4 is taken as an already-encoded base (nst_nt4_decode), so 0x00
# is A and 0x01 is C, in the alignment and in SEQ. ctg1 has G and T at
# 1051-1052, so both are mismatches: NM 2, AS 98 - 2*4 = 90, and the 48 matches
# after them keep the extension to the end (no clip).
printf '@nul\n%s\000\001%s\n+\n%s\n' "${s_exact:0:50}" "${s_exact:52}" "$q_exact" > "$work/nul.fq"
mem_cli_mem "$tier" "$(out nul)" "$ref" "$work/nul.fq"
mem_cli_mem "$tier" "$(out nul_legacy)" --legacy-reader "$ref" "$work/nul.fq"
mem_cli_expect "ctg1 1051-1052 is GT (the NUL-byte read's two mismatches)" GT "${s_exact:50:2}"
check_fields "a NUL byte does not cut the read (default reader)" "$(out nul)" nul \
    "0 ctg1 1001 60 100M" "${s_exact:0:50}AC${s_exact:52}" "$q_exact" \
    "NM:i:2${tab}MD:Z:50G0T48${tab}AS:i:90${tab}XS:i:0${tab}HN:i:0"
mem_cli_same_file "--legacy-reader gives the default reader's SAM on a read with a NUL byte" \
    "$(out nul)" "$(out nul_legacy)"
gzip -c "$work/fmt.fq" | mem_cli_mem "$tier" "$(out stdin)" "$ref" /dev/stdin
mem_cli_same_file "gzip from a pipe (/dev/stdin)" "$sam" "$(out stdin)"
mem_cli_expect_fail "a gzip file cut short makes mem exit nonzero (--legacy-reader)" '\[gzclose\]' \
    "$tier" "$work/bad.sam" --legacy-reader "$ref" "$work/cut.fq.gz"

# A lone '@' or '>' as the last byte of the input, after a FASTQ or a FASTA
# record, starts no record: --legacy-reader (kseq) stops there, and the default
# reader must too, not write a record with an empty QNAME. The one exception is
# a lone '@' after FASTQ records, an '@' record cut before its '+' line, which
# both readers reject.
awk 'NR % 4 == 1 { print ">" substr($0, 2) } NR % 4 == 2' "$work/fmt.fq" > "$work/fmt.fa"
mem_cli_mem "$tier" "$(out fa)" "$ref" "$work/fmt.fa"
for fmt in fq fa; do
    base="$sam"
    [[ $fmt == fq ]] || base="$(out fa)"
    for hdr in at gt; do
        byte='@'
        [[ $hdr == at ]] || byte='>'
        run="lone_${fmt}_$hdr"
        {
            cat "$work/fmt.$fmt"
            printf '%s' "$byte"
        } > "$work/$run.$fmt"
        if [[ $run == lone_fq_at ]]; then
            mem_cli_expect_fail "fq then a lone '@' at EOF: a cut record, rejected" \
                'malformed FASTQ record' "$tier" "$work/bad.sam" "$ref" "$work/$run.$fmt"
            mem_cli_expect_fail "fq then a lone '@' at EOF: a cut record, rejected (--legacy-reader)" \
                'malformed FASTQ record' "$tier" "$work/bad.sam" --legacy-reader "$ref" "$work/$run.$fmt"
            continue
        fi
        mem_cli_mem "$tier" "$(out "$run")" "$ref" "$work/$run.$fmt"
        mem_cli_mem "$tier" "$(out "$run.legacy")" --legacy-reader "$ref" "$work/$run.$fmt"
        mem_cli_same_file "$fmt then a lone '$byte' at EOF: --legacy-reader gives the default reader's SAM" \
            "$(out "$run.legacy")" "$(out "$run")"
        mem_cli_same_file "$fmt then a lone '$byte' at EOF: the SAM of the input without it" \
            "$base" "$(out "$run")"
    done
done

# --- -C, -R, -H ----------------------------------------------------------------
mem_cli_mem "$tier" "$(out c_opt)" -C "$ref" "$work/fmt.fq"
mem_cli_expect "-C appends the comment after the tags" "${t100}${tab}${c_exact}" \
    "$(mem_cli_tags "$(mem_cli_primary "$(out c_opt)" exact)")"
mem_cli_fq "exact $c_dup" "$s_exact" "$q_exact" > "$work/c_dup.fq"
mem_cli_mem "$tier" "$(out c_dup)" -C "$ref" "$work/c_dup.fq"
mem_cli_expect "-C leaves out a comment tag the aligner also writes" "${t100}${tab}XY:Z:keep" \
    "$(mem_cli_tags "$(mem_cli_primary "$(out c_dup)" exact)")"
for target in bwa-mem bwa-mem2; do
    mem_cli_mem "$tier" "$(out "c_dup_$target")" -C --compat="$target" "$ref" "$work/c_dup.fq"
    mem_cli_expect "-C --compat=$target leaves out a comment tag the aligner also writes" \
        "NM:i:0${tab}MD:Z:100${tab}AS:i:100${tab}XS:i:0${tab}XY:Z:keep" \
        "$(mem_cli_tags "$(mem_cli_primary "$(out "c_dup_$target")" exact)")"
done
mem_cli_fq "exact XR:Z:mine${tab}XY:Z:keep" "$s_exact" "$q_exact" > "$work/c_xr.fq"
mem_cli_mem "$tier" "$(out c_xr)" -C -V "$vref" "$work/c_xr.fq"
mem_cli_expect "-C -V leaves out a comment XR" "${t100}${tab}XY:Z:keep${tab}XR:Z:first contig desc" \
    "$(mem_cli_tags "$(mem_cli_primary "$(out c_xr)" exact)")"
# --meth turns -C on and writes XR, XG and XM before the comment.
mem_cli_fq "exact NM:i:5${tab}XM:Z:mine${tab}XY:Z:keep" "$s_exact" "$q_exact" > "$work/c_meth.fq"
mem_cli_mem "$tier" "$(out c_meth)" --meth "$mref" "$work/c_meth.fq"
mem_cli_fq exact "$s_exact" "$q_exact" > "$work/no_comment.fq"
mem_cli_mem "$tier" "$(out no_comment_meth)" --meth "$mref" "$work/no_comment.fq"
meth_tags="$(mem_cli_tags "$(mem_cli_primary "$(out no_comment_meth)" exact)")"
mem_cli_expect "--meth writes NM and XM on a read without a comment" "NM XM " \
    "$(tr "$tab" '\n' <<< "$meth_tags" | awk -F: '$1 == "NM" || $1 == "XM" { printf "%s ", $1 }')"
mem_cli_expect "--meth leaves out a comment tag the aligner also writes" \
    "${meth_tags}${tab}XY:Z:keep" "$(mem_cli_tags "$(mem_cli_primary "$(out c_meth)" exact)")"
mem_cli_mem "$tier" "$(out rh)" -R '@RG\tID:grp1\tSM:s1' -H "$work/hdr.txt" "$ref" "$work/fmt.fq"
mem_cli_expect "the -H file's @-lines and the -R line reach the header" \
    "@CO from file 1|@CO from file 2|@RG ID:grp1 SM:s1|" \
    "$(awk -F '\t' '$1 == "@CO" || $1 == "@RG" { $1 = $1; printf "%s|", $0 }' "$(out rh)")"
# grep -c exits 1 on no match (count 0) and 2 on a read error, which must
# not pass as a zero count.
rh_line_count="$(grep -c 'not a header line' "$(out rh)")" || {
    if [[ $? != 1 ]]; then rh_line_count=grep-error; fi
}
mem_cli_expect "the -H file's non-header line is nowhere in the output" 0 \
    "$rh_line_count"
# An empty ID: is refused like a missing one, before any record is written,
# and --compat does not lift the refusal (both targets accept the line).
for rg_mode in default bwa-mem bwa-mem2; do
    rg_args=()
    [[ "$rg_mode" == default ]] || rg_args=("--compat=$rg_mode")
    rg_out="$work/rg_empty_$rg_mode.sam"
    mem_cli_expect_fail "-R with an empty ID: says why on stderr ($rg_mode)" \
        "^\\[E::bwa_set_rg\\] empty ID at the read group line -- give -R a non-empty ID, e\\.g\\. '@RG\\\\tID:sample1'\$" \
        "$tier" "$rg_out" "${rg_args[@]+"${rg_args[@]}"}" -R '@RG\tID:\tSM:x' "$ref" "$work/fmt.fq"
    mem_cli_expect "-R with an empty ID: exits 1 ($rg_mode)" 1 "$MEM_CLI_STATUS"
    mem_cli_expect "-R with an empty ID: writes nothing ($rg_mode)" 0 "$(wc -c < "$rg_out" | tr -d ' ')"
done
expect_fail_line "-H with a file that cannot be opened" 1 \
    "[E::main_mem] -H $work/no/such/hdr.txt: cannot open: No such file or directory" \
    "$tier" "$work/h_open.out" -H "$work/no/such/hdr.txt" "$ref" "$work/fmt.fq"
# A reference prefix with no index: the -H error, not the index loader's, is
# the only way the exact line can appear, so the check fails before the load.
expect_fail_line "-H with an empty path, before the index load" 1 \
    "[E::main_mem] -H : cannot open: No such file or directory" \
    "$tier" "$work/h_empty.out" -H '' "$work/no/such/ref" "$work/fmt.fq"
# fopen succeeds on a directory; only the first read fails.
mkdir -p "$work/hdr_dir"
expect_fail_line "-H with a directory" 1 \
    "[E::main_mem] -H $work/hdr_dir: cannot open: Is a directory" \
    "$tier" "$work/h_dir.out" -H "$work/hdr_dir" "$ref" "$work/fmt.fq"
# --compat is set before -H is parsed, and --compat-allow-divergent does not
# relax the error.
expect_fail_line "-H that cannot be opened under --compat=bwa-mem --compat-allow-divergent" 1 \
    "[E::main_mem] -H $work/no/such/hdr.txt: cannot open: No such file or directory" \
    "$tier" "$work/h_compat.out" --compat=bwa-mem --compat-allow-divergent \
    -H "$work/no/such/hdr.txt" "$ref" "$work/fmt.fq"

# --- --bam -----------------------------------------------------------------------
if need_samtools "--bam=6 decodes to the SAM text"; then
    mem_cli_mem "$tier" "$(out rhc)" -C -R '@RG\tID:grp1\tSM:s1' "$ref" "$work/fmt.fq"
    mem_cli_mem "$tier" "$work/out.bam" --bam=6 -C -R '@RG\tID:grp1\tSM:s1' "$ref" "$work/fmt.fq"
    bam_same_as_sam "--bam=6 decodes to the SAM text" "$(out rhc)" "$work/out.bam"
    mem_cli_mem "$tier" "$work/c_dup.bam" --bam -C "$ref" "$work/c_dup.fq"
    bam_same_as_sam "--bam -C leaves out a comment tag the aligner also writes" "$(out c_dup)" "$work/c_dup.bam"
fi

# A --bam output that cannot be opened is a failed run naming the path, and -v 4
# reports the default deflate pool (levels 4-9: max(4, -t / 4)). Neither needs
# samtools: no BAM is read back.
expect_fail_line "--bam to an unopenable -o path" 1 \
    "ERROR: failed to open BAM writer at '$work/no/such/dir/x.bam': No such file or directory" \
    "$tier" "$work/bam_open.out" --bam -o "$work/no/such/dir/x.bam" "$ref" "$work/fmt.fq"
mem_cli_mem "$tier" "$work/bam_pool.bam" -v 4 -t 20 --bam=6 "$ref" "$work/fmt.fq"
mem_cli_expect "-v 4 reports the default --bam=6 pool at -t 20" \
    "[0000] bam_threads: 5 (--bam=6, -t 20, default)" \
    "$(grep -F '[0000] bam_threads:' "$work/bam_pool.bam.err" || echo none)"

# --- -V --------------------------------------------------------------------------
mem_cli_mem "$tier" "$(out v_opt)" -V "$vref" "$work/fmt.fq"
mem_cli_expect "-V XR from the ctg1 description, TAB as space" "first contig desc" \
    "$(mem_cli_tag "$(mem_cli_primary "$(out v_opt)" exact)" XR)"

# --- Empty reads -----------------------------------------------------------------
# fields <sam>: each record's QNAME..TLEN, then SEQ and QUAL as "*" or their
# length, one record per "|".
fields() {
    mem_cli_records "$1" | awk -F '\t' '{
        for (i = 1; i <= 9; i++) printf "%s ", $i
        printf "%s %s|", ($10 == "*" ? "*" : length($10)), ($11 == "*" ? "*" : length($11))
    }'
}
mem_cli_fq empty "" > "$work/empty.fq"
mem_cli_mem "$tier" "$(out empty)" "$ref" "$work/empty.fq"
mem_cli_expect "an empty read is unmapped, no position, SEQ and QUAL *" \
    "empty 4 * 0 0 * * 0 0 * *|" "$(fields "$(out empty)")"
# Pairs. An unmapped end is placed at a mapped mate (RNAME, POS, RNEXT =) and
# takes the mate's strand: FLAG 0x10 on it, 0x20 on the mate.
#   ee  read 1 the exact hit at ctg1:1001 (73 = 1+8+64), read 2 empty
#       (133 = 1+4+128).
#   rr  read 1 the reverse complement of the same slice (121 = 1+8+16+32+64),
#       read 2 empty and reverse (181 = 1+4+16+32+128): an empty end on the
#       reverse strand, so mem_aln2sam must test for no bases before its
#       reverse-strand SEQ branch.
#   fe  read 1 empty (69 = 1+4+64), read 2 the exact hit (137 = 1+8+128).
#   ff  neither end has bases (77 and 141, no position).
# Only SEQ and QUAL of the empty ends are "*"; FLAG and the mate fields are
# those of any unmapped end. Both --compat targets write the same.
{
    mem_cli_fq ee/1 "$s_exact" "$q_exact"
    mem_cli_fq ee/2 ""
    mem_cli_fq rr/1 "$(dna_revcomp "$s_exact")" "$q_exact"
    mem_cli_fq rr/2 ""
    mem_cli_fq fe/1 ""
    mem_cli_fq fe/2 "$s_exact" "$q_exact"
    mem_cli_fq ff/1 ""
    mem_cli_fq ff/2 ""
} > "$work/empty_pairs.fq"
empty_pairs_fields="ee 73 ctg1 1001 60 100M = 1001 0 100 100|ee 133 ctg1 1001 0 * = 1001 0 * *|"
empty_pairs_fields+="rr 121 ctg1 1001 60 100M = 1001 0 100 100|rr 181 ctg1 1001 0 * = 1001 0 * *|"
empty_pairs_fields+="fe 69 ctg1 1001 0 * = 1001 0 * *|fe 137 ctg1 1001 60 100M = 1001 0 100 100|"
empty_pairs_fields+="ff 77 * 0 0 * * 0 0 * *|ff 141 * 0 0 * * 0 0 * *|"
mem_cli_mem "$tier" "$(out empty_pairs)" -p -I 300,30 "$ref" "$work/empty_pairs.fq"
mem_cli_expect "pairs with empty ends: mate fields kept, SEQ and QUAL * on the empty ends" \
    "$empty_pairs_fields" "$(fields "$(out empty_pairs)")"
for compat in bwa-mem bwa-mem2; do
    mem_cli_mem "$tier" "$(out "empty_pairs_$compat")" --compat="$compat" -p -I 300,30 \
        "$ref" "$work/empty_pairs.fq"
    mem_cli_expect "pairs with empty ends under --compat=$compat: SEQ and QUAL * on the empty ends" \
        "$empty_pairs_fields" "$(fields "$(out "empty_pairs_$compat")")"
done
if need_samtools "empty reads in --bam"; then
    mem_cli_mem "$tier" "$work/empty.bam" --bam "$ref" "$work/empty.fq"
    bam_same_as_sam "an empty read: --bam decodes to the SAM text" "$(out empty)" "$work/empty.bam"
    mem_cli_mem "$tier" "$work/empty_pairs.bam" --bam -p -I 300,30 "$ref" "$work/empty_pairs.fq"
    bam_same_as_sam "pairs with empty ends: --bam decodes to the SAM text" \
        "$(out empty_pairs)" "$work/empty_pairs.bam"
fi

# --- BWA_MEM3_OUT_BUFFER -------------------------------------------------------------
# The SAM output buffer size changes only how the bytes are cut into writes.
BWA_MEM3_OUT_BUFFER=0 mem_cli_mem "$tier" "$(out obuf0)" "$ref" "$work/fmt.fq"
mem_cli_same_file "BWA_MEM3_OUT_BUFFER=0 (C library buffer) gives the default SAM" "$sam" "$(out obuf0)"
# The 4096-byte leg needs output several times the buffer, so records are cut
# across buffer flushes: the four reads, 32 times over.
for _ in $(seq 32); do cat "$work/fmt.fq"; done > "$work/fmt32.fq"
mem_cli_mem "$tier" "$(out obuf_big)" "$ref" "$work/fmt32.fq"
BWA_MEM3_OUT_BUFFER=4096 mem_cli_mem "$tier" "$(out obuf4k)" "$ref" "$work/fmt32.fq"
obuf_big_bytes=$(wc -c < "$(out obuf_big)" | tr -d ' ')
mem_cli_expect "the BWA_MEM3_OUT_BUFFER=4096 leg's output spans several buffers" yes \
    "$([ "$obuf_big_bytes" -gt 16384 ] && echo yes || echo "no ($obuf_big_bytes bytes)")"
mem_cli_same_file "BWA_MEM3_OUT_BUFFER=4096 gives the default SAM" "$(out obuf_big)" "$(out obuf4k)"
BWA_MEM3_OUT_BUFFER=268435456 mem_cli_mem "$tier" "$(out obuf_max)" "$ref" "$work/fmt.fq"
mem_cli_same_file "BWA_MEM3_OUT_BUFFER=268435456 gives the default SAM" "$sam" "$(out obuf_max)"
# A valid size is used, not reported: a range check that rejected an end of the
# range would fall back to the default with the same bytes, so only the absence
# of the warning shows it.
for leg in obuf0:0 obuf4k:4096 obuf_max:268435456; do
    obuf_warn=no
    grep -q "WARNING: BWA_MEM3_OUT_BUFFER" "$(out "${leg%%:*}").err" && obuf_warn=yes
    mem_cli_expect "BWA_MEM3_OUT_BUFFER=${leg#*:} is accepted without a warning" no "$obuf_warn"
done
mem_cli_mem "$tier" "$work/obuf.log" -o "$work/obuf_o.sam" "$ref" "$work/fmt.fq"
mem_cli_same_file "-o with the default buffer gives the stdout SAM" "$sam" "$work/obuf_o.sam"
(cd "$work" && mem_cli_mem "$tier" "$(out o_dash)" -o - "$ref" "$work/fmt.fq")
mem_cli_same_file "-o - writes the SAM to stdout" "$sam" "$(out o_dash)"
o_dash_file=no
[[ -e $work/- ]] && o_dash_file=yes
mem_cli_expect "-o - creates no file named -" no "$o_dash_file"
mkdir "$work/dot_dash"
(cd "$work/dot_dash" && mem_cli_mem "$tier" "$(out o_dot_dash)" -o ./- "$ref" "$work/fmt.fq")
mem_cli_same_file "-o ./- writes the SAM to a file named -" "$sam" "$work/dot_dash/-"
o_dot_dash_stdout=empty
[[ -s $(out o_dot_dash) ]] && o_dot_dash_stdout=nonempty
mem_cli_expect "-o ./- writes nothing to stdout" empty "$o_dot_dash_stdout"
mem_cli_mem "$tier" "$(out compat_mem)" --compat=bwa-mem "$ref" "$work/fmt.fq"
mkdir "$work/dash_compat"
(cd "$work/dash_compat" && mem_cli_mem "$tier" "$(out compat_o_dash)" --compat=bwa-mem -o - "$ref" "$work/fmt.fq")
mem_cli_same_file "--compat=bwa-mem -o - writes that mode's SAM to stdout" "$(out compat_mem)" "$(out compat_o_dash)"
o_dash_file=no
[[ -e $work/dash_compat/- ]] && o_dash_file=yes
mem_cli_expect "--compat=bwa-mem -o - creates no file named -" no "$o_dash_file"
for v in abc 4095 -1 268435457; do
    BWA_MEM3_OUT_BUFFER="$v" mem_cli_mem "$tier" "$(out obuf_bad)" "$ref" "$work/fmt.fq"
    mem_cli_same_file "BWA_MEM3_OUT_BUFFER=$v keeps the default: same SAM" "$sam" "$(out obuf_bad)"
    obuf_warn=no
    grep -q "WARNING: BWA_MEM3_OUT_BUFFER='$v' is not 0 or a byte count" "$(out obuf_bad).err" && obuf_warn=yes
    mem_cli_expect "BWA_MEM3_OUT_BUFFER=$v is reported on stderr" yes "$obuf_warn"
done

# --- -p ----------------------------------------------------------------------------
pr="$(out pairs)"
mem_cli_mem "$tier" "$pr" -p -I 300,30 "$ref" "$work/pairs.fq"
mem_cli_expect "-p keeps the single read in place, single-end" "pp pp single qq qq |0 * 0 0" \
    "$(mem_cli_records "$pr" | awk -F '\t' '{ printf "%s ", $1 }')|$(record_of "$pr" single 0 | awk -F '\t' '{ print $2, $7, $8, $9 }')"
mem_cli_mem "$tier" "$(out pairs_nosingle)" -p -I 300,30 "$ref" "$work/pairs_nosingle.fq"
mem_cli_mem "$tier" "$(out pairs_2file)" -I 300,30 "$ref" "$work/pairs_r1.fq" "$work/pairs_r2.fq"
mem_cli_same_file "-p interleaved equals two files" "$(out pairs_2file)" "$(out pairs_nosingle)"
# -K 300: 300 bases at the single read (3 reads), so the even-count cut fell between qq/1 and qq/2.
# The four runs compared below (-K 300 and -K 50, each with both readers) use --tie-break name:
# the default tie-break ids move with the cut on input that mixes pairs and single reads, so
# only the name-seeded ids make their SAMs equal by construction, not just because these reads
# each have one best placement.
mem_cli_mem "$tier" "$(out pairs_k)" -p -K 300 --tie-break name -I 300,30 "$ref" "$work/pairs.fq"
mem_cli_expect "-p -K 300 splits no pair at the batch cut: only the single read lacks 0x1" "single " \
    "$(unpaired_names "$(out pairs_k)")"
mem_cli_mem "$tier" "$(out pairs_k_legacy)" --legacy-reader -p -K 300 --tie-break name -I 300,30 "$ref" "$work/pairs.fq"
mem_cli_same_file "--legacy-reader -p -K 300 gives the default reader's SAM" \
    "$(out pairs_k)" "$(out pairs_k_legacy)"
# --meth tags read 1 and read 2 by adjacency within a batch, so a split mate took read 1's.
mem_cli_mem "$tier" "$(out pairs_meth)" --meth -p -K 300 -I 300,30 "$mref" "$work/pairs.fq"
mem_cli_expect "--meth -p -K 300: only the single read lacks 0x1" "single " \
    "$(unpaired_names "$(out pairs_meth)")"
mem_cli_expect "--meth -p -K 300: qq/2 is converted as read 2" GA \
    "$(mem_cli_tag "$(mem_cli_primary "$(out pairs_meth)" qq 2)" XR)"
# -K 50, below the read length: a batch is full at its first read. The cut then falls after
# that read's mate, or before the next read when it has none (the single read), never
# between qq/1 and qq/2. -I fixes the insert size and --tie-break name the tie-break ids, the
# two things a cut can change, so the records are those of -K 300.
mem_cli_mem "$tier" "$(out pairs_k50)" -p -K 50 --tie-break name -I 300,30 "$ref" "$work/pairs.fq"
mem_cli_expect "-p -K 50 splits no pair: only the single read lacks 0x1" "single " \
    "$(unpaired_names "$(out pairs_k50)")"
mem_cli_same_file "-p -K 50 gives the -K 300 SAM" "$(out pairs_k)" "$(out pairs_k50)"
mem_cli_mem "$tier" "$(out pairs_k50_legacy)" --legacy-reader -p -K 50 --tie-break name -I 300,30 "$ref" "$work/pairs.fq"
mem_cli_same_file "--legacy-reader -p -K 50 gives the default reader's SAM" \
    "$(out pairs_k50)" "$(out pairs_k50_legacy)"
mem_cli_mem "$tier" "$(out pairs_meth_k50)" --meth -p -K 50 -I 300,30 "$mref" "$work/pairs.fq"
mem_cli_expect "--meth -p -K 50: only the single read lacks 0x1" "single " \
    "$(unpaired_names "$(out pairs_meth_k50)")"
mem_cli_expect "--meth -p -K 50: qq/2 is converted as read 2" GA \
    "$(mem_cli_tag "$(mem_cli_primary "$(out pairs_meth_k50)" qq 2)" XR)"
# -p on input with no pair: the read-1 file (pp and qq, once each), then inR, the read with
# three equal-score placements (block R). At -K 50 the reader looks at the next record after
# every read and ends the batch before it; at the default size the file is one batch. The
# records are the same: with no pair there is no insert-size estimate, and a single read's
# default tie-break id is its index in the whole input (2 for inR), wherever the batches are
# cut. inR is what checks the id: at -K 50 it is the first read of its batch, so an id counted
# within the batch would be 0 and would seed another choice among its placements. Default
# tie-break on purpose (no --tie-break name).
cat "$work/pairs_r1.fq" "$work/xa.fq" > "$work/lone.fq"
mem_cli_mem "$tier" "$(out lone)" -p "$ref" "$work/lone.fq"
mem_cli_expect "-p with no pair: every read is single-end" "pp qq inR " "$(unpaired_names "$(out lone)")"
mem_cli_mem "$tier" "$(out lone_k50)" -p -K 50 "$ref" "$work/lone.fq"
mem_cli_same_file "-p -K 50 with no pair gives the one-batch SAM" "$(out lone)" "$(out lone_k50)"
mem_cli_mem "$tier" "$(out lone_k50_legacy)" --legacy-reader -p -K 50 "$ref" "$work/lone.fq"
mem_cli_same_file "--legacy-reader -p -K 50 with no pair gives the one-batch SAM" \
    "$(out lone)" "$(out lone_k50_legacy)"

if mem_cli_verdict; then
    echo "PASS: $MEM_CLI_VERDICT"
else
    echo "FAIL: $MEM_CLI_VERDICT"
    exit 1
fi
