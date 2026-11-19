#!/usr/bin/env bash
# Regression: reads held two bits a base (BWA3_READS_2BIT) give byte-identical
# output in every mode, N-rich reads included.
#
# The reader stores a read whose every base is uppercase A/C/G/T two bits a
# base and keeps every other read (an N, lowercase, IUPAC, '-') as the ASCII it
# read; the process step unpacks the packed reads before anything reads their
# bases. The oracle is exact and needs no golden file: the same input aligned
# with BWA3_READS_2BIT=0 (nothing packed) and with BWA3_READS_2BIT=1 (packing)
# must give byte-identical output (the whole stream, header included: argv is
# the same, so @PG is too).
#
# The fixture mixes the read kinds within every batch: per record, two N
# bases, a run of N, a lowercase stretch, an IUPAC R plus an N, a '-', an
# all-N read, and plain reads (which pack). Each pair repeats twice, so the
# --dedup-reads pre-pass, which runs on the packed form in the read step, finds
# duplicate pairs. Legs: SAM paired-end and single-end at -t 1 and -t 4,
# --bam=0 and --bam=1, smart pairing (-p), --dedup-reads on, every cohort read
# in slices (--cohort-slices 3 with BWA_MEM3_COHORT_SLICE_ALL=1, small -K),
# --meth paired-end and single-end (the C->T / G->A projection runs on the
# packed form), and, at a small -K so packed reads reach a second and later
# batch, single-end (also sliced), --dedup-reads on, --bam=1 and --meth.
# Guarded against a vacuous pass: at -v 4 the reader must report packed reads
# and unpacked reads in the same batch, each small -K leg more than one packed
# batch, and more than 300 mapped records must carry an N in SEQ. The default
# (unset) must not pack, on any architecture, with the same output.
# --legacy-reader never packs and neither reads nor reports the variable.
#
# Env:
#   BWA_MEM3        -- the bwa-mem3 binary
#   R2B_PHIX_FA     -- the committed test/fixtures/phix.fa
#   R2B_WORK_DIR    -- scratch directory (created)
set -euo pipefail
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 R2B_PHIX_FA R2B_WORK_DIR; do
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
W="$R2B_WORK_DIR"
mkdir -p "$W/meth" || fail "create work directory"
cp "$R2B_PHIX_FA" "$W/phix.fa" || fail "copy reference"
cp "$R2B_PHIX_FA" "$W/meth/phix.fa" || fail "copy reference"
"$BWA_MEM3" index "$W/phix.fa" > /dev/null 2>&1 || fail "index"
"$BWA_MEM3" index --meth "$W/meth/phix.fa" > /dev/null 2>&1 || fail "index --meth"

# 500 distinct concordant 97 bp pairs, each twice under distinct names.
"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/base" 500 2 \
    || fail "generate fixture"

# Per record r (both mates, at mate-specific positions), by r % 8: 0 two N
# bases; 1 a run of 12 N; 2 a lowercase stretch; 3 an IUPAC R and an N; 4 a
# '-'; 5 every base N; 6 and 7 unchanged (packed). Positions depend on the
# window, not on the repeat, so repeats stay duplicates.
mark() { # <in.fq> <out.fq> <mate>
    awk -v mate="$3" 'NR % 4 == 2 {
        r = (NR - 2) / 4
        w = int(r / 2)
        k = (w + mate) % 8
        n = length($0)
        p = 5 + (w * 7 + mate * 13) % (n - 20)
        s = $0
        if (k == 0) s = substr(s, 1, p - 1) "N" substr(s, p + 1, 9) "N" substr(s, p + 11)
        else if (k == 1) s = substr(s, 1, p - 1) "NNNNNNNNNNNN" substr(s, p + 12)
        else if (k == 2) s = substr(s, 1, p - 1) tolower(substr(s, p, 15)) substr(s, p + 15)
        else if (k == 3) s = substr(s, 1, p - 1) "R" substr(s, p + 1, 4) "N" substr(s, p + 6)
        else if (k == 4) s = substr(s, 1, p - 1) "-" substr(s, p + 1)
        else if (k == 5) { s = ""; for (i = 0; i < n; i++) s = s "N" }
        print s
        next
    } { print }' "$1" > "$2"
}
mark "$W/base_1.fq" "$W/r_1.fq" 1 || fail "generate R1"
mark "$W/base_2.fq" "$W/r_2.fq" 2 || fail "generate R2"
# Interleaved copy for smart pairing. Each mate's records are flattened to one
# row a record by a command of its own, whose status is checked (a process
# substitution's status is not), and the interleaved copy must hold every
# record of both.
paste -d '\t' - - - - < "$W/r_1.fq" > "$W/r_1.rows" || fail "flatten R1"
paste -d '\t' - - - - < "$W/r_2.fq" > "$W/r_2.rows" || fail "flatten R2"
paste -d '\n' "$W/r_1.rows" "$W/r_2.rows" | tr '\t' '\n' > "$W/r_il.fq" || fail "interleave"
[ "$(wc -l < "$W/r_il.fq")" -eq $(($(wc -l < "$W/r_1.fq") + $(wc -l < "$W/r_2.fq"))) ] \
    || fail "the interleaved copy does not hold every record of both mates"
grep -q 'N' "$W/r_1.fq" || fail "the fixture has no N"

# leg <tag> <ref> <reads...> -- <env and flags...>: align with packing off and
# on, and compare the output byte for byte.
n_legs=0
leg() {
    local tag=$1 ref=$2
    shift 2
    local reads=() rest=()
    while [ $# -gt 0 ] && [ "$1" != -- ]; do
        reads+=("$1")
        shift
    done
    shift
    local envs=() flags=()
    for a in "$@"; do
        case "$a" in
            -*) flags+=("$a") ;;
            *=*) envs+=("$a") ;;
            *) flags+=("$a") ;;
        esac
    done
    for pk in off on; do
        local e=(${envs[@]+"${envs[@]}"})
        if [ "$pk" = off ]; then e+=(BWA3_READS_2BIT=0); else e+=(BWA3_READS_2BIT=1); fi
        env -u BWA3_READS_2BIT ${e[@]+"${e[@]}"} "$BWA_MEM3" mem -v 4 ${flags[@]+"${flags[@]}"} \
            "$ref" "${reads[@]}" > "$W/$tag.$pk.out" 2> "$W/$tag.$pk.err" \
            || fail "$tag ($pk): $(tail -1 "$W/$tag.$pk.err")"
    done
    [ -s "$W/$tag.on.out" ] || fail "$tag: no output"
    cmp -s "$W/$tag.off.out" "$W/$tag.on.out" \
        || fail "$tag: output differs with reads held two bits a base"
    grep -q 'reads_2bit:' "$W/$tag.off.out" "$W/$tag.off.err" \
        && fail "$tag: BWA3_READS_2BIT=0 still packed reads"
    # Non-vacuity: the packing run packed some reads and kept others as ASCII
    # in the same batch (one diagnostic with 0 < packed < total).
    awk '/reads_2bit: / && $3 > 0 && $3 < $5 { m = 1 } END { exit !m }' "$W/$tag.on.err" \
        || fail "$tag: no batch mixed packed and unpacked reads"
    n_legs=$((n_legs + 1))
}

for t in 1 4; do
    leg "pe.t$t" "$W/phix.fa" "$W/r_1.fq" "$W/r_2.fq" -- -t "$t"
    leg "se.t$t" "$W/phix.fa" "$W/r_1.fq" -- -t "$t"
done
leg pe.bam0 "$W/phix.fa" "$W/r_1.fq" "$W/r_2.fq" -- -t 4 --bam=0
leg pe.bam1 "$W/phix.fa" "$W/r_1.fq" "$W/r_2.fq" -- -t 4 --bam=1
leg se.bam1 "$W/phix.fa" "$W/r_1.fq" -- -t 4 --bam=1
leg smart "$W/phix.fa" "$W/r_il.fq" -- -t 4 -p
leg dedup "$W/phix.fa" "$W/r_1.fq" "$W/r_2.fq" -- -t 4 --dedup-reads on
leg sliced "$W/phix.fa" "$W/r_1.fq" "$W/r_2.fq" -- -t 4 -K 20000 --cohort-slices 3 BWA_MEM3_COHORT_SLICE_ALL=1
# Packed reads in a second and later batch: a small -K cuts the fixture into
# many batches, each carrying its own arena of packed bases to the process
# step, which unpacks them into its scratch. Single-end (each slice then a
# batch of its own), --dedup-reads on (its pre-pass runs on every batch's
# packed form), --bam=1 and --meth.
leg se.multi "$W/phix.fa" "$W/r_1.fq" -- -t 4 -K 20000
leg se.sliced "$W/phix.fa" "$W/r_1.fq" -- -t 4 -K 20000 --cohort-slices 3 BWA_MEM3_COHORT_SLICE_ALL=1
leg dedup.multi "$W/phix.fa" "$W/r_1.fq" "$W/r_2.fq" -- -t 4 -K 20000 --dedup-reads on
leg pe.bam1.multi "$W/phix.fa" "$W/r_1.fq" "$W/r_2.fq" -- -t 4 -K 20000 --bam=1
leg meth.pe.multi "$W/meth/phix.fa" "$W/r_1.fq" "$W/r_2.fq" -- -t 4 -K 20000 --meth
for tag in se.multi se.sliced dedup.multi pe.bam1.multi meth.pe.multi; do
    # Only batches that packed a read count: one that packed none prints
    # "reads_2bit: 0 of N".
    nb=$(awk '/reads_2bit: / && $3 > 0 { c++ } END { print c + 0 }' "$W/$tag.on.err")
    [ "$nb" -gt 1 ] || fail "$tag: the reader packed $nb batches, expected several"
done
leg meth.pe "$W/meth/phix.fa" "$W/r_1.fq" "$W/r_2.fq" -- -t 4 --meth
leg meth.se "$W/meth/phix.fa" "$W/r_1.fq" -- -t 4 --meth

# The default is off on every architecture.
def_packs=0
packs() { grep -q 'reads_2bit: [1-9]' "$1"; }
env -u BWA3_READS_2BIT "$BWA_MEM3" mem -v 4 -t 1 "$W/phix.fa" "$W/r_1.fq" > "$W/def.out" 2> "$W/def.err" \
    || fail "default: $(tail -1 "$W/def.err")"
if packs "$W/def.err"; then got=1; else got=0; fi
[ "$got" = "$def_packs" ] || fail "default packing is $got, expected $def_packs"
cmp -s "$W/se.t1.on.out" "$W/def.out" || fail "the default changed the output"

# The knob is strict: a value other than 0 or 1 is reported and the default
# kept, output unchanged.
BWA3_READS_2BIT=yes "$BWA_MEM3" mem -v 4 -t 1 "$W/phix.fa" "$W/r_1.fq" > "$W/bad.out" 2> "$W/bad.err" \
    || fail "BWA3_READS_2BIT=yes: $(tail -1 "$W/bad.err")"
grep -qF 'ignoring BWA3_READS_2BIT=yes (expected 0 or 1)' "$W/bad.err" \
    || fail "BWA3_READS_2BIT=yes was not reported"
if packs "$W/bad.err"; then got=1; else got=0; fi
[ "$got" = "$def_packs" ] || fail "BWA3_READS_2BIT=yes did not keep the default ($def_packs)"
cmp -s "$W/se.t1.on.out" "$W/bad.out" || fail "BWA3_READS_2BIT=yes changed the output"
# --legacy-reader never packs, so it does not read the variable: no report.
BWA3_READS_2BIT=yes "$BWA_MEM3" mem -v 4 -t 1 --legacy-reader "$W/phix.fa" "$W/r_1.fq" > "$W/legacy.out" 2> "$W/legacy.err" \
    || fail "--legacy-reader: $(tail -1 "$W/legacy.err")"
grep -q 'BWA3_READS_2BIT' "$W/legacy.err" && fail "--legacy-reader reported BWA3_READS_2BIT, which it does not use"
grep -q 'reads_2bit:' "$W/legacy.err" && fail "--legacy-reader packed reads"

# The sliced leg really sliced.
grep -q '(cohort slice)$' "$W/sliced.on.err" || fail "the sliced leg read no partial slice"
# Single-end slices are batches of their own and never carry that tag; the
# read_chunk lines name each slice instead.
[[ $(grep -c 'read_chunk: .*, slice: ' "$W/se.sliced.on.err" || true) -gt 1 ]] \
    || fail "se.sliced: single-end input was not sliced"

# Non-vacuity: N-bearing reads were aligned and printed.
mapped_n=$(awk -F'\t' '!/^@/ && int($2 / 4) % 2 == 0 && $10 ~ /N/' "$W/pe.t1.on.out" | wc -l | tr -d " ")
[ "$mapped_n" -gt 300 ] || fail "only $mapped_n mapped records carry an N base"
ok "reads held two bits a base: $n_legs legs byte-identical to BWA3_READS_2BIT=0 (SAM/BAM, PE/SE/-p, -t 1/4, --dedup-reads on, sliced cohorts, --meth PE/SE, packed reads across batches; $mapped_n mapped records with an N)"
