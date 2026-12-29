#!/usr/bin/env bash
# test/regression/meth_seed_index.sh
#
# Regression: D3 `index --meth` builds a dual index — the ORIGINAL-alphabet
# index at the bare prefix plus a converted SEED FM-index at `<ref>.meth.*`
# with f/r-doubled contigs (rchrX = G->A, fchrX = C->T) — and a strand-projected
# read seeds to the correct f/r seed contig at the correct position. That locks
# in the seed->original remap arithmetic used by `mem --meth`:
#
#   orig_tid   = seed_rid / 2     (contig order r0,f0,r1,f1,...)
#   hypothesis = seed_rid & 1     (odd = f = OT [C->T];  even = r = OB [G->A])
#   orig_pos   = seed local pos   (f/r contigs are forward projections)
#
# The seed index is itself a normal bwa index, so we validate by aligning a
# projected read against it with plain `mem` and asserting the f/r contig + pos.
#
# Also: a stray '>', '@' or '+' where the seed FASTA's 100-base wrap starts a
# line is written as N, so the seed index equals that of an N there (#1035). A
# stray '\r' inside a sequence line is dropped from both indexes (#1005). And a
# FASTA header with a blank after its '>' is named by its first word in both
# indexes (#1036).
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

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"

# Two contigs with mixed C/T/G content so projection is non-trivial.
CHRA=ACGTACGTCCGGTTAACCGGATCGATCGCATGCATGCCGTACGTACGTACGTAACCGGTT
CHRB=TTGGCCAATTGGCCAAGCGCGCGATATATCGCGCGCGTTAACCGGATCGATGCATGCATG
printf '>chrA\n%s\n>chrB\n%s\n' "$CHRA" "$CHRB" > ref.fa

fail() {
    echo "FAIL: $*" >&2
    exit 1
}

# --- A2: dual index emitted ------------------------------------------------
"$BWA_MEM3" index --meth --keep-meth-fasta ref.fa > /dev/null 2>&1 || fail "index --meth nonzero exit"
for f in ref.fa.pac ref.fa.bwt.2bit.64 ref.fa.meth.pac ref.fa.meth.bwt.2bit.64 ref.fa.meth.ann; do
    [ -s "$f" ] || fail "missing/empty index file: $f"
done

# Seed index has the f/r-doubled contigs in r0,f0,r1,f1 order.
# The bwa .ann format is two lines per contig after a one-line header:
#   "<gi> <name> <anno>"  then  "<offset> <len> <n_ambs>"
# so contig NAMES land on even line numbers (NR 2,4,6,...) in field $2 — hence
# the (NR%2)==0 filter (NOT one record per line).
ann_names=$(mawk 'NR>1 && (NR%2)==0 {print $2}' ref.fa.meth.ann | tr '\n' ' ')
[ "$ann_names" = "rchrA fchrA rchrB fchrB " ] \
    || fail "seed .meth.ann contig order: got '$ann_names' (want 'rchrA fchrA rchrB fchrB ')"

# --- A2: original index is byte-identical to a plain index ------------------
cp ref.fa refp.fa
"$BWA_MEM3" index refp.fa > /dev/null 2>&1 || fail "plain index nonzero exit"
for ext in pac ann amb bwt.2bit.64; do
    cmp -s "ref.fa.$ext" "refp.fa.$ext" || fail "original --meth index differs from plain index (.$ext)"
done

# --- remap validation: projected read -> correct f/r contig + pos ----------
# The `.meth` seed index has no `.0123` (never read by `mem --meth`), so plain
# `mem` cannot be pointed straight at the seed prefix. Probe the seed FM content
# via a plain index of the converted seed FASTA `ref.fa.meth.fa` (byte-identical
# doubled f/r text), which `index --meth` left on disk. Plain `mem` pac-fetches
# its bases from `.pac`, so no `.0123` is needed. Same contigs/positions as the
# seed `ref.fa.meth.*`.
"$BWA_MEM3" index ref.fa.meth.fa > /dev/null 2>&1 || fail "probe index of ref.fa.meth.fa nonzero exit"
# helper: align one read (seq) against the seed FM content, assert RNAME/POS.
check() { # $1=label  $2=seq  $3=want_rname  $4=want_pos
    printf '@r\n%s\n+\n%s\n' "$2" "$(printf 'I%.0s' $(seq 1 ${#2}))" > q.fq
    line=$("$BWA_MEM3" mem ref.fa.meth.fa q.fq 2> /dev/null | mawk '$1!~/^@/{print; exit}')
    rn=$(echo "$line" | cut -f3)
    pos=$(echo "$line" | cut -f4)
    [ "$rn" = "$3" ] && [ "$pos" = "$4" ] \
        || fail "$1: mapped $rn:$pos, want $3:$4"
}

ct() { echo "$1" | tr C T; } # OT projection (R1)
ga() { echo "$1" | tr G A; } # OB projection (R2)

A40=${CHRA:0:40}
B40=${CHRB:0:40}
check "chrA OT (C->T)->fchrA" "$(ct "$A40")" fchrA 1 # rid 1 (odd) -> chrA OT
check "chrA OB (G->A)->rchrA" "$(ga "$A40")" rchrA 1 # rid 0 (even) -> chrA OB
check "chrB OT (C->T)->fchrB" "$(ct "$B40")" fchrB 1 # rid 3 (odd) -> chrB OT
check "chrB OB (G->A)->rchrB" "$(ga "$B40")" rchrB 1 # rid 2 (even) -> chrB OB

# --- A1: actionable error when the .meth seed index is absent ---------------
# refp.fa has only a plain index (no .meth.*); mem --meth must fail with guidance.
printf '@r\nACGT\n+\nIIII\n' > rr.fq
if "$BWA_MEM3" mem --meth refp.fa rr.fq > /dev/null 2> err.txt; then
    fail "mem --meth on a non-meth index should exit nonzero"
fi
grep -q 'index --meth' err.txt || fail "missing-.meth error not actionable: $(cat err.txt)"

# --- a stray record marker at a seed line start is a hole like N -----------
# The ordinary index reads a '>', '@' or '+' inside a sequence line as a hole,
# like N. index --meth wraps its seed FASTA at 100 bases and reads it back with
# kseq, which takes these as record markers at the start of a line, so one at an
# offset that is a multiple of 100 must be written there as N. m1 has '>' at
# 1000, '@' at 2000, '+' at 3000 and a '+++' run at 4000, then 70,000 N that
# overfill the seed writer's 64 KiB buffer; m2 has '+' at 200, the start of its
# partial last seed line. Every marker is inside the source's one sequence line.
# The seed index must equal that of the same reference with N at those five
# offsets, from a plain, a CRLF and a gzipped source, and mem --meth must load it
# and place reads on both contigs. The run's other two '+' are in both: inside a
# seed line they stay '+', a hole that .amb records by its byte, so N there would
# give another .meth.amb. Comparing two references through one binary cannot
# catch a writer that turns every marker into N, so the seed FASTA is also
# checked against seed_oracle, built here without the binary.
#
# seed_oracle: the seed FASTA index --meth must write for FASTA $1. For each
# record, r<name> (G->A) then f<name> (C->T), wrapped at 100; a line-leading
# '>', '@' or '+' is written as N, every '\r' is dropped, and every other byte is
# kept.
seed_oracle() {
    mawk '
    function emit(p, from, to, t, i, line) {
        printf ">%s%s\n", p, name
        t = seq
        gsub(from, to, t)
        for (i = 1; i <= length(t); i += 100) {
            line = substr(t, i, 100)
            if (line ~ /^[>@+]/) line = "N" substr(line, 2)
            print line
        }
    }
    function flush() {
        if (name != "") {
            emit("r", "G", "A")
            emit("f", "C", "T")
        }
    }
    { gsub(/\r/, "") }
    /^>/ { flush(); name = substr($1, 2); seq = ""; next }
    { seq = seq $0 }
    END { flush() }' "$1"
}
rand_acgt() { # $1=seed $2=length: deterministic, non-repetitive bases
    mawk -v x="$1" -v n="$2" 'BEGIN {
        for (i = 0; i < n; i++) {
            x = (x * 16807) % 2147483647
            printf "%s", substr("ACGT", int(x / 65536) % 4 + 1, 1)
        }
        print ""
    }'
}
meth_index() { # $1=reference
    "$BWA_MEM3" index --meth --keep-meth-fasta "$1" > index.out 2> index.err || {
        cat index.err >&2
        fail "index --meth $1 exited nonzero"
    }
}
M1=$(rand_acgt 11 5000)
M2=$(rand_acgt 13 250)
NS=$(printf '%70000s' '' | tr ' ' N)
write_marker_ref() { # $1-$5: the bytes at m1 1000, 2000, 3000, 4000 and m2 200
    printf '>m1\n%s%s%s%s%s%s%s%s++%s%s\n>m2\n%s%s%s\n' \
        "${M1:0:1000}" "$1" "${M1:1001:999}" "$2" "${M1:2001:999}" "$3" "${M1:3001:999}" "$4" \
        "${M1:4003}" "$NS" "${M2:0:200}" "$5" "${M2:201}"
}
write_marker_ref '>' '@' '+' '+' '+' > marker.fa
write_marker_ref N N N N N > marker-n.fa
# The guard: every marker sits at an offset that is a multiple of 100.
[ "$(mawk 'NR == 2 { print substr($0, 1001, 1) substr($0, 2001, 1) substr($0, 3001, 1) " " substr($0, 4001, 3) }
           NR == 4 { print length($0) ":" substr($0, 201, 1) }' marker.fa | tr '\n' ' ')" = '>@+ +++ 250:+ ' ] \
    || fail "marker.fa does not put its markers at seed line starts"
mawk '{ printf "%s\r\n", $0 }' marker.fa > marker-crlf.fa
gzip -c marker.fa > marker-gz.fa.gz
printf '@r1\n%s\n+\n%s\n@r2\n%s\n+\n%s\n' "${M1:2500:100}" "$(printf 'I%.0s' {1..100})" \
    "${M2:20:100}" "$(printf 'I%.0s' {1..100})" > marker.fq
for ref in marker-n.fa marker.fa marker-crlf.fa marker-gz.fa.gz; do
    meth_index "$ref"
    "$BWA_MEM3" mem --meth -t 1 "$ref" marker.fq 2> mem.err > "$ref.sam" || {
        cat mem.err >&2
        fail "mem --meth against $ref"
    }
    grep -v '^@PG' "$ref.sam" > "$ref.nopg.sam" || fail "mem --meth against $ref wrote no records"
done
seed_oracle marker.fa > marker.oracle.fa
seed_oracle marker-n.fa > marker-n.oracle.fa
cmp marker-n.fa.meth.fa marker-n.oracle.fa || fail "the seed FASTA of marker-n.fa differs from the oracle's"
for ref in marker.fa marker-crlf.fa marker-gz.fa.gz; do
    cmp "$ref.meth.fa" marker.oracle.fa || fail "the seed FASTA of $ref differs from the oracle's"
done
# The '+' at m1 4001 and 4002 is inside a seed line, so rm1 (offset 0) and fm1
# (offset 75000) keep it and .meth.amb records two '+' holes there.
for hole in '4001 2 +' '79001 2 +'; do
    grep -qx "$hole" marker.fa.meth.amb || fail "marker.fa.meth.amb lacks '$hole': a '+' inside a seed line was not kept"
done
# FLAG below 256: the primary record of each read.
placed=$(mawk '$1 !~ /^@/ && $2 < 256 { printf "%s:%s:%s ", $1, $3, $4 }' marker-n.fa.nopg.sam)
[ "$placed" = 'r1:m1:2501 r2:m2:21 ' ] \
    || fail "mem --meth placed '$placed', want r1 at m1:2501 and r2 at m2:21"
for ref in marker.fa marker-crlf.fa marker-gz.fa.gz; do
    for suffix in amb ann pac bwt.2bit.64; do
        cmp "$ref.meth.$suffix" "marker-n.fa.meth.$suffix" \
            || fail "a stray record marker changed .meth.$suffix ($ref)"
    done
    cmp "$ref.nopg.sam" marker-n.fa.nopg.sam || fail "a stray record marker changed mem --meth output ($ref)"
done
echo "PASS: a stray '>', '@' or '+' at a seed line start is a hole like N in the --meth seed index"

# --- a stray '\r' inside a sequence line is dropped ------------------------
# Whitespace inside a sequence line is not a base, so both indexes drop it
# (#1005). kseq drops a '\r' only where it ends a line, so a seed writer that kept
# one inside a line would lose it where the wrap ends a seed line and keep it
# elsewhere. c has '\r' at 99 and 199, where its first two seed lines would end,
# and at 250, inside its third. Both indexes and the seed FASTA must equal those
# of the same 297 bases written without them.
C1=$(rand_acgt 17 300)
printf '>c\n%s\r%s\r%s\r%s\n' "${C1:0:99}" "${C1:100:99}" "${C1:200:50}" "${C1:251}" > cr.fa
printf '>c\n%s%s%s%s\n' "${C1:0:99}" "${C1:100:99}" "${C1:200:50}" "${C1:251}" > cr-none.fa
meth_index cr.fa
meth_index cr-none.fa
lens=$(mawk 'NR > 1 && NR % 2 == 1 { printf "%s ", $2 }' cr.fa.meth.ann)
[ "$lens" = '297 297 ' ] || fail "a CR inside a sequence line was not dropped from the seed contigs: got '$lens', want '297 297 '"
seed_oracle cr.fa > cr.oracle.fa
cmp cr.fa.meth.fa cr.oracle.fa || fail "the seed FASTA of cr.fa differs from the oracle's"
for suffix in amb ann pac bwt.2bit.64 meth.amb meth.ann meth.pac meth.bwt.2bit.64 meth.fa; do
    cmp "cr.fa.$suffix" "cr-none.fa.$suffix" || fail "a CR inside a sequence line changed .$suffix"
done
echo "PASS: a stray CR inside a sequence line is dropped from both --meth indexes"

# --- a FASTA header with a blank right after its '>' ---------------------------
# kseq ends a name at the first blank, so `> chrA x` parses as an empty name and the comment
# `chrA x`. index stored that empty name, which only read back as chrA because the .ann reader
# skips blanks, while the seed contigs were plain `r` and `f`: index --meth exited 0 and every
# mem --meth refused the index ("inconsistent contig name"). A header of blanks only wrote a .ann
# line no reader could parse. Now the comment's first word is the name in both indexes, and a
# blanks-only header is a bare '>', whose empty name loads as "(null)".
SEQA=TAAAAGTCAGGAGTGCCAACGGCGGCGAAAGCGGGCATACGGACGCGAACCGTGTCGATTAGCAACTTTCTCGTAGGATTCTGGCTATCATATCTGCGGAATTGGGGGGCCTGCTGTTTT
SEQB=AGTTTAATAATAGGTAGCGTTACACTATAGATTGGTTGACCCTAGGTGCATCGACGCGCCCACAGCTTCGAAATCAAAAGGTTATCGATAAACTCGGACCGCGGAACCGTCGAGCCTATC
SEQC=AATGATGGCACTTTGAGACAAAAGTATGTAGATGAGAAGTGTGTGTATTAGTTGTAGGAGTAGTCTGAGAGATTCTGTCAGACCCAGCAGGAGAGGGTGTTCAGAGGGTTCGATCTGACC
SEQD=GCTTGCACTTTTGGTCCGTCGTGTTGAAGCACTTCGTCTGTCATGACCTGCACGGCGTCGAATACAGTGAGGAAAACCTGGCCAGGTACCGAATCAACATTCATGTAACTCGGTACTATG
four_fa() { # $1..$4 = the four headers
    printf '%s\n%s\n%s\n%s\n%s\n%s\n%s\n%s\n' "$1" "$SEQA" "$2" "$SEQB" "$3" "$SEQC" "$4" "$SEQD"
}
# Two blank-led headers (one with a comment, two blanks after its name; one without), a tab-led
# one and a blanks-only one; named.fa is the same FASTA with the blanks after each '>' removed.
four_fa '> chrA  first  contig' "$(printf '>\tchrB')" '> chrC' '>   ' > blank.fa
four_fa '>chrA  first  contig' '>chrB' '>chrC' '>' > named.fa
mawk '{ printf "%s\r\n", $0 }' blank.fa > crlf.fa
gzip -c blank.fa > gz.fa.gz
cp blank.fa plainidx.fa
for r in AAAA:"$SEQA" BBBB:"$SEQB" CCCC:"$SEQC" DDDD:"$SEQD"; do
    s=${r#*:}
    printf '@%s\n%s\n+\n%s\n' "${r%%:*}" "${s:40:60}" "$(printf 'I%.0s' $(seq 1 60))"
done > blank.fq
for ref in named.fa blank.fa crlf.fa gz.fa.gz; do
    "$BWA_MEM3" index --meth "$ref" > "index-$ref.log" 2>&1 || fail "index --meth on $ref: $(cat "index-$ref.log")"
done
"$BWA_MEM3" index plainidx.fa > index-plainidx.log 2>&1 || fail "index on plainidx.fa: $(cat index-plainidx.log)"
# The name is the first word and the annotation the rest less the one blank that ends the word,
# as kseq gives `>chrA  first  contig`; a header without a comment is written `(null)`, and the
# bare '>' an empty name.
ann=$(mawk 'NR>1 && (NR%2)==0' blank.fa.ann | tr '\n' '|')
[ "$ann" = "0 chrA  first  contig|0 chrB (null)|0 chrC (null)|0  (null)|" ] \
    || fail "blank.fa.ann names the contigs '$ann' (want '0 chrA  first  contig|0 chrB (null)|0 chrC (null)|0  (null)|')"
# Every file of both indexes equals the one built with the blanks removed, with CRLF line ends
# and gzip as well; plain `index` writes the same original index as `index --meth`.
n=0
for f in named.fa.*; do
    n=$((n + 1))
    for ref in blank.fa crlf.fa gz.fa.gz; do
        cmp -s "$f" "$ref${f#named.fa}" || fail "$ref${f#named.fa} differs from $f"
    done
done
[ "$n" -ge 8 ] || fail "only $n index files to compare: $(echo named.fa.*)"
for ext in pac ann amb bwt.2bit.64; do
    cmp -s "named.fa.$ext" "plainidx.fa.$ext" || fail "plain index of blank.fa differs from index --meth (.$ext)"
done
ann_names=$(mawk 'NR>1 && (NR%2)==0 {print $2}' blank.fa.meth.ann | tr '\n' ' ')
[ "$ann_names" = "rchrA fchrA rchrB fchrB rchrC fchrC r f " ] \
    || fail "blank.fa: seed contigs are '$ann_names' (want 'rchrA fchrA rchrB fchrB rchrC fchrC r f ')"
for ref in blank.fa crlf.fa gz.fa.gz; do
    for mode in plain meth; do
        # ${a[@]+"${a[@]}"}: under set -u, bash 3.2 treats an empty array as unbound.
        flag=()
        [ "$mode" = meth ] && flag=(--meth)
        "$BWA_MEM3" mem ${flag[@]+"${flag[@]}"} "$ref" blank.fq > "out-$ref.$mode.sam" 2> "out-$ref.$mode.err" \
            || fail "mem ${flag[*]-} on $ref: $(cat "out-$ref.$mode.err")"
        got=$(mawk -F'\t' '$1 !~ /^@/ && $2 < 256 {printf "%s:%s ", $1, $3}' "out-$ref.$mode.sam")
        [ "$got" = "AAAA:chrA BBBB:chrB CCCC:chrC DDDD:(null) " ] \
            || fail "mem ${flag[*]-} on $ref mapped '$got' (want 'AAAA:chrA BBBB:chrB CCCC:chrC DDDD:(null) ')"
    done
done
# The loaded annotation keeps the blank kseq keeps for `>chrA  first  contig`.
"$BWA_MEM3" mem -V blank.fa blank.fq > out-V.sam 2> out-V.err || fail "mem -V on blank.fa: $(cat out-V.err)"
xr=$(mawk -F'\t' '$1 == "AAAA" { for (i = 12; i <= NF; ++i) if ($i ~ /^XR:Z:/) print $i }' out-V.sam)
[ "$xr" = "XR:Z: first  contig" ] || fail "mem -V on blank.fa gives AAAA '$xr' (want 'XR:Z: first  contig')"
echo "PASS: a FASTA header with a blank after its '>' is named by its first word in both indexes"

echo "PASS: meth_seed_index (dual index + f/r layout + seed->original remap + missing-index error)"
