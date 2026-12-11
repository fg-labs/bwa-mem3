#!/usr/bin/env bash
# test/regression/meth_rescue_batched_identical.sh
#
# Regression (issue 173 / Task 5): --meth mate rescue routed through the BATCHED
# kswv kernel (OT/OB driver-partition) must produce a BAM byte-identical to the
# legacy SCALAR ksw_align2 rescue path. Both legs are the SAME binary; only the
# BWAMEM3_METH_BATCHED_RESCUE escape hatch differs:
#
#   BWAMEM3_METH_BATCHED_RESCUE=0  -> legacy scalar meth rescue (reference)
#   BWAMEM3_METH_BATCHED_RESCUE=1  -> batched per-hypothesis meth rescue (candidate)
#
# The fixture is built programmatically (no committed test data): a constructed
# bisulfite reference, a bank of plain concordant FR pairs to seed the insert-size
# distribution (single-pair batches leave every pes[r].failed, which suppresses
# rescue entirely), plus one PE fixture pair where the anchor maps cleanly and the
# mate is rendered unseedable by spaced non-bisulfite errors so it is brought in
# by SW mate rescue. The decisive assertion is a full `samtools view` diff: the
# two rescue paths must agree byte-for-byte.
#
# A third leg runs genomic scoring at an insertion gap open of 0 (-O 6,0) on
# extra rescue pairs whose unseedable mates also carry 1 to 4 bp insertions.
# Before ksw_align2 was made exact there (#883) the scalar path under-scored
# insertions crossing a stripe boundary and the two paths disagreed on this
# fixture; the leg also requires some rescued mate to carry an insertion, so it
# cannot pass vacuously.
#
# SCOPE NOTE: this whole-aligner test is a no-regression / byte-identity guard for
# the routing — it proves the batched OT/OB-partition path emits the same BAM as
# the scalar path. It is NOT the kernel-correctness oracle: the rescue candidate's
# kswv score is re-derived downstream (mem_sort_dedup_patch + the asymmetric
# mem_reg2aln re-scoring), so the SIMD vs scalar score difference does not surface
# in the final BAM. The authoritative byte-identity gate for the mat-aware
# OT/OB rescue kernel is a separate, standalone SW-kernel byte-identity check
# that compares the batched kswv kernel against scalar ksw_align2 with the same
# asymmetric matrix, field-by-field.
#
# Inputs:
#   BWA_MEM3 — path to the bwa-mem3 binary under test
set -euo pipefail
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
command -v samtools > /dev/null 2>&1 || {
    echo "SKIP: samtools not on PATH (--meth emits BAM)"
    exit 0
}

# Resolve BWA_MEM3 to an absolute path before we cd into the temp workdir.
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

python3 - "$REF" > fixture.env << 'PY'
import sys, random
ref = sys.argv[1]
L = len(ref)
def rc(s):
    c = {'A':'T','T':'A','C':'G','G':'C','N':'N'}
    return ''.join(c[b] for b in reversed(s))
def err(b):                          # mismatch under both CT and GA collapse
    return {'A':'T','G':'T','T':'A','C':'A'}[b]

def kmers(s):
    return {s[i:i+19] for i in range(len(s) - 18)}

# Check every collapsed hypothesis, in both reference orientations, rather than
# assuming that spaced errors also exclude accidental seeds at other loci.
ref_seeds = set()
for s in (ref, rc(ref)):
    for old, new in (('C', 'T'), ('G', 'A')):
        ref_seeds.update(kmers(s.replace(old, new)))

def unseedable(s):
    return all(not (kmers(s.replace(old, new)) & ref_seeds)
               for old, new in (('C', 'T'), ('G', 'A')))

q = 'I'*60
INS = 250                            # fixed insert so pes estimates tightly
r1, r2 = [], []

# Bank of plain (unconverted) concordant FR pairs at distinct loci. These exist
# only to populate the insert-size distribution: bwa refuses mate rescue until
# enough unique pairs let it estimate pes (a single pair leaves all pes failed).
rnd = random.Random(7)
for k in range(80):
    p  = rnd.randint(40, L - 360)
    a  = ref[p:p+60]
    mp = p + INS - 60
    mf = ref[mp:mp+60]
    r1.append('@c%d\n%s\n+\n%s\n' % (k, a, q))
    r2.append('@c%d\n%s\n+\n%s\n' % (k, rc(mf), q))

# The rescue pair. Anchor (R1) is a clean forward OT read that maps strongly.
a_pos = 101
a = list(ref[a_pos-1:a_pos-1+60])
for i, b in enumerate(a):
    if b == 'C': a[i] = 'T'          # OT C->T conversions on the anchor

# Mate (R2) sits at the proper-pair distance but is made UNSEEDABLE by spaced
# non-bisulfite errors (bisulfite conversions alone never break seeding — they are
# collapsed by the meth index). It therefore only places via SW mate rescue, which
# is exactly the path this test routes through the batched OT/OB kernel.
m_pos = a_pos + INS - 60
m = list(ref[m_pos-1:m_pos-1+60])
for i, b in enumerate(m):
    if b == 'C': m[i] = 'T'          # dense OT conversions (free only under the OT/OB matrix)
for pos in range(7, len(m), 16):
    m[pos] = err(m[pos])             # seed-breaking real mismatches
if not unseedable(rc(''.join(m))):
    sys.exit('FAIL: resc mate has a collapsed 19-base seed')
r1.append('@resc\n%s\n+\n%s\n' % (''.join(a), q))
r2.append('@resc\n%s\n+\n%s\n' % (rc(''.join(m)), q))

# Rescue pairs for the -O 6,0 leg: OT anchors and mates broken by spaced
# real substitutions in read coordinates, after adding 1 to 4 bp insertions at
# about 4% of reference positions, so no insertion can leave a seed-length run.
irnd = random.Random(883)
for k in range(150):
    # Reject accidental seeds at other loci, including on the other strand.
    for attempt in range(100):
        ap = irnd.randint(40, L - 420)
        aa = [('T' if b == 'C' else b) for b in ref[ap:ap+100]]
        mp = ap + INS - 60
        mm = []
        for b in ref[mp:mp+100]:
            mm.append('T' if b == 'C' else b)
            if irnd.random() < 0.04: mm.extend(irnd.choice('ACGT') for _ in range(irnd.randint(1, 4)))
        mm = mm[:100]
        for pos in range(7, len(mm), 16):
            mm[pos] = err(mm[pos])
        if unseedable(rc(''.join(mm))):
            break
    else:
        sys.exit('FAIL: could not generate an unseedable insertion mate')
    r1.append('@ins%d\n%s\n+\n%s\n' % (k, ''.join(aa), 'I'*100))
    r2.append('@ins%d\n%s\n+\n%s\n' % (k, rc(''.join(mm)), 'I'*len(mm)))

with open('r1.fq','w') as f: f.write(''.join(r1))
with open('r2.fq','w') as f: f.write(''.join(r2))
print('OK')
PY
[ -s fixture.env ] || fail "fixture generation failed (python3 required)"

run_leg() { # $1 = env value (0|1), $2 = --meth-scoring mode, $3 = leg name, $4.. = extra mem args -> writes $2.$3.sam
    local env=$1 scoring=$2 leg=$3
    shift 3
    BWAMEM3_METH_BATCHED_RESCUE="$env" "$BIN" mem --meth --meth-scoring "$scoring" "$@" -t 1 ref.fa r1.fq r2.fq 2> /dev/null \
        | samtools view - > "$scoring.$leg.sam" || fail "$scoring leg env=$env $* nonzero exit"
    [ -s "$scoring.$leg.sam" ] || fail "$scoring leg env=$env $* produced empty SAM"
}

# genomic (the default) frees one cell per strand; collapsed frees two (the mirror
# cell too), so each matrix shape gets its own scalar-vs-batched comparison.
for scoring in genomic collapsed; do
    run_leg 0 "$scoring" scalar
    run_leg 1 "$scoring" batched
    if ! diff -u "$scoring.scalar.sam" "$scoring.batched.sam" > "$scoring.diff.txt"; then
        echo "FAIL: --meth-scoring $scoring: batched meth rescue (env=1) differs from scalar meth rescue (env=0):" >&2
        cat "$scoring.diff.txt" >&2
        exit 1
    fi
done

# With rescue disabled, none of the deliberately unseedable R2s may map.
run_leg 0 genomic no_rescue_o0 -O 6,0 -S
n_seeded=$(awk -F '\t' '($1 ~ /^ins/ || $1 == "resc") && int($2 / 128) % 2 && int($2 / 4) % 2 == 0 { n++ } END { print n + 0 }' genomic.no_rescue_o0.sam)
[ "$n_seeded" -eq 0 ] || fail "-O 6,0: $n_seeded intended rescue mates mapped with rescue disabled"

# Insertion gap open 0: the scalar rescue must match the batched one here too.
run_leg 0 genomic scalar_o0 -O 6,0
run_leg 1 genomic batched_o0 -O 6,0
if ! diff -u genomic.scalar_o0.sam genomic.batched_o0.sam > o0.diff.txt; then
    echo "FAIL: -O 6,0: batched meth rescue (env=1) differs from scalar meth rescue (env=0):" >&2
    cat o0.diff.txt >&2
    exit 1
fi
# Non-vacuity: count mapped primary R2s only. The -S control proves these
# insertion-bearing alignments required rescue, not ordinary seed-and-extend.
n_ins=$(awk -F '\t' '$1 ~ /^ins/ && int($2 / 128) % 2 && int($2 / 4) % 2 == 0 && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 && $6 ~ /I/ { n++ } END { print n + 0 }' genomic.scalar_o0.sam)
[ "$n_ins" -gt 0 ] || fail "-O 6,0: no primary rescued R2 aligned with an insertion (the leg tested nothing)"

echo "PASS: meth_rescue_batched_identical (batched OT/OB-partition rescue == scalar rescue, byte-identical BAM, genomic and collapsed, and genomic at -O 6,0 with $n_ins insertion-bearing rescued R2s)"
