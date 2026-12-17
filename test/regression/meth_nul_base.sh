#!/usr/bin/env bash
# test/regression/meth_nul_base.sh
#
# Regression: under --meth, a control byte (0, TAB, ...) in a read's sequence
# line must not corrupt the record. The FASTQ reader keeps the line's full
# parsed length, but --meth saved the original bases with strdup(), which stops
# at the first 0: extension, mate rescue and the SEQ writer then read l_seq
# bytes of a shorter copy -- a heap over-read that also wrote the bytes past it
# into SEQ (a 100 bp read came out as 20 real bases plus 80 N) and aligned
# against them. The same bytes went into the read's YS:Z/YC:Z carrier comment,
# which is read as a tab-separated C string, so a 0 byte silently dropped XR:Z
# and every -C tag, and a TAB split the carrier and could forge a tag. --meth
# now writes each control byte as N before copying anything.
#
# The fixture is built programmatically: a constructed bisulfite reference and
# nine PE pairs aligned with -C, every read carrying a BC:Z FASTQ comment.
#   p1: R1 (forward, OT) has a 0 byte at base 20, where the reference has A.
#       It keeps its methylated CpGs as C, so its original bases differ from
#       the converted ones and SEQ restoration is tested, not just length.
#   p2: R2 (maps to the reverse strand, OB) has a 0 byte at base 31 and a TAB
#       at base 61.
#   p3: R1 (forward, OT) has a TAB at base 86 followed by the tag-shaped bytes
#       ZZ:Z:ACGT, so a TAB left in the carrier would split off a well-formed
#       ZZ:Z tag and emit it (the writer silently drops a split-off token that
#       is not tag-shaped, so p2's TAB alone cannot show a missed TAB).
#   p4: R1 (forward, OT) has a '-' at base 41, written as N.
#   p5: R1 (forward, OT) has the IUPAC letters y and R and the bytes n and '.'
#       at bases 11, 31, 51 and 71. The forward SEQ writer once copied the
#       original bases as text, so its 4-bit packing kept y and R as Y and R;
#       the reverse writer and plain mem write N, as it now does. It also has
#       lowercase a/g/t bases, which must come out uppercase.
#   p6: R2 (reverse, OB) has the IUPAC letters k and M at bases 21 and 61,
#       written as N by the reverse writer, so both strands agree, and
#       lowercase a/c/t bases.
#   p7: neither read is from the reference, so both are unmapped. R1 has w,
#       S, '=' and '2' and R2 has B and v; an unmapped record goes through the
#       forward writer (FLAG 0x10 clear), so it wrote the letters and '=' as
#       they were and packed '2' as G.
#   p8: R1 maps forward and R2 (random, with H and d) is unmapped, so R2 is
#       placed at R1 with FLAG 0x10 clear and goes through the forward writer.
#   p9: R2 maps reverse and R1 (random, with K and h) is unmapped, so R1 is
#       placed at R2, takes its FLAG 0x10 and goes through the reverse writer.
# For each affected read: it is mapped, on its expected strand (p7-p9: it is
# unmapped, placed at its mate for p8/p9, with FLAG 0x10 clear or, for p9,
# set); SEQ equals the input uppercased, with control bytes (and p3's non-base
# bytes, p4's '-' and the p5-p9 non-ACGT bytes) read as N;
# the alignment scores that base as N too (p1's NM and MD record a mismatch
# against the reference A, where a raw 0 byte would be scored as base A and
# match); the record carries XR:Z (CT for R1, GA for R2) and BC:Z:ACGT; the
# internal YS:Z/YC:Z carriers do not leak; no forged ZZ:Z tag appears; and
# every aux field is a well-formed tag. The same reads written with --bam give
# the same records as the SAM output (a container-parity smoke check: both
# serialize the one record the writer builds).
#
# A single-end 140 bp read c2 is split across two loci (bases 1-70 and 71-140)
# and has y at base 31 and R at base 101. --meth implies -M, so the
# non-primary part is written with FLAG 0x100 (not 0x800) yet keeps its
# hard-clipped SEQ, through the same strand branches; every record of c2 that writes SEQ must have N at the
# IUPAC letters.
#
# Inputs:
#   BWA_MEM3 — path to the bwa-mem3 binary under test
set -euo pipefail
# shellcheck source=test/framework/dna.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/dna.sh"
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
command -v samtools > /dev/null 2>&1 || {
    echo "SKIP: samtools not on PATH (needed to filter records by FLAG)"
    exit 0
}

case "$BWA_MEM3" in
    /*) BIN="$BWA_MEM3" ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
[ -x "$BIN" ] || {
    echo "FAIL: BWA_MEM3 ($BIN) is not executable" >&2
    exit 1
}

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}

# Deterministic 1500 bp reference (same PRNG seed 4242 as the sibling meth tests).
REF=TCATTGGCTATCCTAACCCGACCCTAGGAGCGGTTGGCGTGTATGCCGTGAATTTTCTCATTTCCGCTAGACATAATCGTTCTGCCTATATCTGGACAACATCCCGGCGACTTAGGCGACCCACAGAATCGTCCCTTCTAACGTAGTTCGCATAGTTCCCGTCCGTAGCCGGACTATTCGAACACCCAGTATTCGATTAACTCGGGCTTGACGTATTAGAGGCGTTAGTGTGCCAGGTAAGATACGCCAACGGAATTAACCTCTGTGACACTCCGCGGAGCCTTCGGACATATAAGTGATCGGGTCTACGTTTGTTAGACTTGAGACGTCTGTTAAGAGTTGGGTCTAATAAATCGCCTACACGTGGAGTCTAACGGGGAAGCGTCGAATCCTGATACATCATATAATGGAGCGTGTTATGAAAAAAGAGCATTCCATTGTACGAGCCGTGCCAGAAACGGCTTGACTACGTGAGCGTAGTGTTAGATAAACAGGAAACACTGACGCGGTTAGAAGGCGGATTGCCGGTAGGTTTTGGAAACATAAATACACACGGTATCATGTTGGGTCACGATTCCTATCACCGCACAGGGCCAACCATAGAAGAACTGAAAGAACTAATCTGGCGGCGGGCTCGGTGCTTATATTTTCCACCCAACATCGTGCACATTAGGCTCACCGCGCCCTACGGGCGAAGGGTGCGTACGGTGTTTATAAGGCGTGACGGCCCCAAGTAGAGGGTAATTCTGTGAAAGAATCTCAGGACGGTGGCATGAATTCAATTCCTTTTAAACCTATCGTTCCGACCTTATGCAATCCTTCAATGAAGATCGTCAACGACCATCGTTCTTCTGCTTTAAGTGTGAGTTCTCTCTTACAAGCTAATACACCCCAGCGTTCTCCGTACTCTTCACTGCCCAAGCGAGGCTAACCTTTTGAAATGTCACAGTCGAAGCATATCTCCCGTACATCTTTTTCGGAGATCGCAGCTCGCGGAGCTATAAGCGACTTAAGCCCTTGTGTCGGTGATCCCAAGGGTCTGACTCCTGTACCAGGGTTACTGTTTCGCTTTACGGAGTAGCCTGTGAGGTGAACTGAAAGGAGCATATTTGAGATCTAAGATAGGGTCCTCCTCTGCGTCTACGTTCTCTCCGTTACGTACGGCTTCGCACCGGAGTGCATCTTGGCCCCGAAACGCACTGTGTGTGCTGATACAGCGTCCCTGGCCGGCCATGGGTTCAGAACTCCCGGGAACGCTTTTCAACTTAGAGGAACCCCGTCATGGAAGTAGATCGCGTCGAATGAGGGAGTTAGTCCTCGTTCCAGCTGGTAATTGTTTTACCGCTTGGGACCACTATAGGCCGCGGGTAGAAGTTGCTGGGTGTTGATTCCAACCCTCGAACCACGATACGACCTGCCATTTATGGCACAGTAAGGTTCAAACAGCATAATGAATACAGTTATAGTAACTTCCTCACGTACGATTAGGACGCAGCCTTG

printf '>chrA\n%s\n' "$REF" > ref.fa
"$BIN" index --meth ref.fa > /dev/null 2>&1 || fail "index --meth nonzero exit"

# FR pairs from the reference (p7 aside), each R1 = ref[a:a+100] and
# R2 = revcomp(ref[b:b+100]), bisulfite-converted (R1 C->T except CpG, R2 G->A)
# so they map under --meth. Written with python so the control bytes land in
# the files; expected.tsv holds each affected read's SEQ in read order with
# those bytes as N, plus the strand it must map to (16 = reverse, u = unmapped).
python3 - "$REF" << 'PY' || fail "fixture generation failed"
import sys
ref = sys.argv[1]
comp = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
def rc(s):
    return ''.join(comp[b] for b in reversed(s))
def convert_ot(s):
    # C->T, except a C followed by G (a methylated CpG) stays C.
    return ''.join('T' if b == 'C' and (i + 1 == len(s) or s[i + 1] != 'G') else b
                   for i, b in enumerate(s))
def put(s, i, byte):
    return s[:i] + byte + s[i + 1:]
q = 'I' * 100
assert ref[219] == 'A'
p1_r1 = put(convert_ot(ref[200:300]), 19, '\x00')
p1_r2 = rc(ref[450:550]).replace('G', 'A')
p2_r1 = ref[700:800].replace('C', 'T')
p2_r2 = put(put(rc(ref[950:1050]).replace('G', 'A'), 30, '\x00'), 60, '\t')
forged = '\tZZ:Z:ACGT'
p3_r1 = convert_ot(ref[1150:1250])
p3_r1 = p3_r1[:85] + forged + p3_r1[85 + len(forged):]
p3_r2 = rc(ref[1380:1480]).replace('G', 'A')
p4_r1 = put(convert_ot(ref[20:120]), 40, '-')
p4_r2 = rc(ref[300:400]).replace('G', 'A')
def lower_some(s, avoid, start, n):
    # Lowercase n bases from start on, skipping the base ingest converts (a
    # lowercase one might not be converted and would only perturb seeding).
    out = list(s)
    i = start
    while n:
        if out[i] in 'ACGT' and out[i] != avoid:
            out[i] = out[i].lower()
            n -= 1
        i += 1
    return ''.join(out)
p5_r1 = put(put(put(put(convert_ot(ref[560:660]), 10, 'y'), 30, 'R'), 50, 'n'), 70, '.')
p5_r1 = lower_some(p5_r1, 'C', 80, 6)
p5_r2 = rc(ref[800:900]).replace('G', 'A')
p6_r1 = ref[1000:1100].replace('C', 'T')
p6_r2 = put(put(rc(ref[1250:1350]).replace('G', 'A'), 20, 'k'), 60, 'M')
p6_r2 = lower_some(p6_r2, 'G', 80, 6)
# p7: fixed-seed random reads, which do not map (check_read asserts it).
import random
rng = random.Random(7)
p7_r1 = put(put(''.join(rng.choice('ACGT') for _ in range(100)), 15, 'w'), 45, 'S')
p7_r1 = put(put(p7_r1, 85, '='), 95, '2')
p7_r2 = put(put(''.join(rng.choice('ACGT') for _ in range(100)), 25, 'B'), 75, 'v')
p8_r1 = convert_ot(ref[100:200])
p8_r2 = put(put(''.join(rng.choice('ACGT') for _ in range(100)), 35, 'H'), 65, 'd')
p9_r1 = put(put(''.join(rng.choice('ACGT') for _ in range(100)), 15, 'K'), 55, 'h')
p9_r2 = rc(ref[1100:1200]).replace('G', 'A')
# c2: single-end, two 70 bp halves from distant loci (a split read).
c2 = put(put(convert_ot(ref[100:170] + ref[1000:1070]), 30, 'y'), 100, 'R')
assert len(p3_r1) == 100
assert 'C' in p1_r1  # restoration must be observable
with open('r1.fq', 'wb') as f1, open('r2.fq', 'wb') as f2:
    for name, r1, r2 in (('p1', p1_r1, p1_r2), ('p2', p2_r1, p2_r2), ('p3', p3_r1, p3_r2),
                         ('p4', p4_r1, p4_r2), ('p5', p5_r1, p5_r2), ('p6', p6_r1, p6_r2),
                         ('p7', p7_r1, p7_r2), ('p8', p8_r1, p8_r2), ('p9', p9_r1, p9_r2)):
        f1.write(('@%s/1\tBC:Z:ACGT\n%s\n+\n%s\n' % (name, r1, q)).encode('latin-1'))
        f2.write(('@%s/2\tBC:Z:ACGT\n%s\n+\n%s\n' % (name, r2, q)).encode('latin-1'))
with open('se.fq', 'w') as f:
    f.write('@c2\n%s\n+\n%s\n' % (c2, 'I' * len(c2)))
def as_n(s):
    return ''.join(b.upper() if b.upper() in 'ACGTN' else 'N' for b in s)
with open('c2.expected', 'w') as f:
    f.write(as_n(c2) + '\n')
with open('expected.tsv', 'w') as f:
    f.write('p1\t64\t0\tCT\t%s\n' % as_n(p1_r1))
    f.write('p2\t128\t16\tGA\t%s\n' % as_n(p2_r2))
    f.write('p3\t64\t0\tCT\t%s\n' % as_n(p3_r1))
    f.write('p4\t64\t0\tCT\t%s\n' % as_n(p4_r1))
    f.write('p5\t64\t0\tCT\t%s\n' % as_n(p5_r1))
    f.write('p6\t128\t16\tGA\t%s\n' % as_n(p6_r2))
    f.write('p7\t64\tu\tCT\t%s\n' % as_n(p7_r1))
    f.write('p7\t128\tu\tGA\t%s\n' % as_n(p7_r2))
    f.write('p8\t128\tm\tGA\t%s\n' % as_n(p8_r2))
    f.write('p9\t64\tr\tCT\t%s\n' % as_n(p9_r1))
# p1 R1 aligns ungapped to ref[200:300], so its literal MD lists the reference
# base at every column the read differs from: the C->T conversions and the
# control byte (read as N) at base 20.
md, run = '', 0
for r, b in zip(ref[200:300], as_n(p1_r1)):
    if r == b:
        run += 1
    else:
        md += '%d%s' % (run, r)
        run = 0
with open('p1_md.txt', 'w') as f:
    f.write('%s%d\n' % (md, run))
PY

"$BIN" mem --meth -C ref.fa r1.fq r2.fq > out.sam 2> mem.log || {
    cat mem.log >&2
    fail "mem --meth nonzero exit"
}
samtools view -F 0x900 out.sam > primary.sam || fail "samtools view failed on the output"

# check_read NAME READ_FLAG STRAND XR EXPECTED_SEQ: the primary record of that
# read, which must be mapped with FLAG & 0x10 equal to STRAND (0 or 16), or
# unmapped: STRAND u is unplaced (RNAME *) with FLAG 0x10 clear, m is placed at
# its mate with FLAG 0x10 clear and r placed at its mate with FLAG 0x10 set.
check_read() {
    local name=$1 read_flag=$2 strand=$3 xr=$4 want=$5
    local line="" qname flag rest
    while IFS=$'\t' read -r qname flag rest; do
        if [ "$qname" = "$name" ] && ((flag & read_flag)); then
            [ -z "$line" ] || fail "$name: more than one primary record for read flag $read_flag"
            line="$qname"$'\t'"$flag"$'\t'"$rest"
        fi
    done < primary.sam
    [ -n "$line" ] || fail "$name: no primary record for read flag $read_flag"

    local seq
    flag=$(printf '%s\n' "$line" | cut -f2)
    if [ "$strand" = u ] || [ "$strand" = m ] || [ "$strand" = r ]; then
        local rname want_rev=0 want_rname='*'
        rname=$(printf '%s\n' "$line" | cut -f3)
        [ "$strand" = u ] || want_rname=chrA
        [ "$strand" != r ] || want_rev=16
        (((flag & 4) != 0)) || fail "$name: read flag $read_flag is mapped (FLAG $flag), want unmapped"
        (((flag & 16) == want_rev)) || fail "$name: read flag $read_flag is unmapped with FLAG & 0x10 = $((flag & 16)), want $want_rev (FLAG $flag)"
        [ "$rname" = "$want_rname" ] || fail "$name: read flag $read_flag is unmapped with RNAME $rname, want $want_rname"
    else
        (((flag & 4) == 0)) || fail "$name: read flag $read_flag is unmapped (FLAG $flag)"
        (((flag & 16) == strand)) || fail "$name: read flag $read_flag mapped to the wrong strand (FLAG $flag, want FLAG & 0x10 = $strand)"
    fi
    seq=$(printf '%s\n' "$line" | cut -f10)
    # SEQ is stored reverse-complemented for a reverse-strand hit; compare in
    # read order.
    if ((flag & 16)); then
        seq=$(dna_revcomp "$seq")
    fi
    [ "$seq" = "$want" ] || fail "$name: SEQ differs from the input (control bytes as N): got $seq, want $want"

    local tags field
    tags=$'\t'$(printf '%s\n' "$line" | cut -f12-)$'\t'
    [[ $tags == *$'\t'"XR:Z:$xr"$'\t'* ]] || fail "$name: missing XR:Z:$xr; tags:$tags"
    [[ $tags == *$'\tBC:Z:ACGT\t'* ]] || fail "$name: lost the -C tag BC:Z:ACGT; tags:$tags"
    [[ $tags != *$'\tYS:Z:'* && $tags != *$'\tYC:Z:'* ]] || fail "$name: internal YS:Z/YC:Z carrier leaked; tags:$tags"
    [[ $tags != *$'\tZZ:'* ]] || fail "$name: a TAB in the carrier forged a ZZ tag; tags:$tags"
    while IFS= read -r field; do
        [[ $field =~ ^[A-Za-z][A-Za-z0-9]:[AifZHB]: ]] || fail "$name: malformed aux field '$field'"
    done < <(printf '%s\n' "$line" | cut -f12- | tr '\t' '\n')
}

while IFS=$'\t' read -r name read_flag strand xr want; do
    check_read "$name" "$read_flag" "$strand" "$xr" "$want"
done < expected.tsv

# p1 R1 is otherwise an exact match of the converted read, so the N at base 20
# is its only edit. MD is literal, so it also lists R1's C->T conversions; it
# must equal the MD computed from the reference and the read.
want_md=$(cat p1_md.txt)
while IFS=$'\t' read -r qname flag rest; do
    if [ "$qname" != p1 ] || ! ((flag & 64)); then continue; fi
    tags=$'\t'$(printf '%s\n' "$rest" | cut -f10-)$'\t'
    [[ $tags == *$'\tNM:i:1\t'* ]] \
        || fail "p1: the control byte was not scored as N (want NM:i:1); tags:$tags"
    [[ $tags == *$'\tMD:Z:'"$want_md"$'\t'* ]] \
        || fail "p1: MD is not the literal difference string (want MD:Z:$want_md); tags:$tags"
done < primary.sam

# c2: every record that writes SEQ (the primary and the FLAG 0x100 split part)
# has a substring of the input in read order, uppercased with the IUPAC letters
# as N; the FLAG 0x100 one must be among them.
"$BIN" mem --meth ref.fa se.fq > se.sam 2> se.log || {
    cat se.log >&2
    fail "mem --meth (single-end) nonzero exit"
}
c2_want=$(cat c2.expected)
c2_sec_seq=0
while IFS=$'\t' read -r qname flag _ _ _ _ _ _ _ seq _; do
    [ "$qname" = c2 ] || continue
    [ "$seq" != '*' ] || continue
    if ((flag & 16)); then
        seq=$(dna_revcomp "$seq")
    fi
    [[ $c2_want == *"$seq"* ]] || fail "c2: FLAG $flag SEQ is not the input with IUPAC letters as N: got $seq, want a substring of $c2_want"
    if ((flag & 256)); then c2_sec_seq=1; fi
done < <(samtools view se.sam)
((c2_sec_seq)) || fail "c2: no FLAG 0x100 record with SEQ (want the split part under --meth's -M); records: $(samtools view se.sam | cut -f1-6 | tr '\n' ' ')"

# --bam builds the same records through the same writer; only the container
# differs, so this is a container-parity smoke check.
"$BIN" mem --meth --bam -C ref.fa r1.fq r2.fq > out.bam 2> mem-bam.log || {
    cat mem-bam.log >&2
    fail "mem --meth --bam nonzero exit"
}
magic=$(head -c 2 out.bam | od -An -tx1 | tr -d ' \n')
[ "$magic" = 1f8b ] || fail "mem --meth --bam did not emit BGZF (magic 0x$magic, expected 0x1f8b)"
samtools view out.sam > sam.records || fail "samtools view failed on the SAM output"
samtools view out.bam > bam.records || fail "samtools view failed on the BAM output"
[ -s bam.records ] || fail "--bam output has no records"
if ! cmp -s sam.records bam.records; then
    diff sam.records bam.records | head -20 >&2 || true
    fail "--bam records differ from the SAM records"
fi
echo "PASS: meth_nul_base"
