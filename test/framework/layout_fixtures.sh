#!/usr/bin/env bash
# test/framework/layout_fixtures.sh
#
# Source-only fixture builders shared by the checkpoint-layout byte-identity
# scripts (compact_occ_byte_identity.sh, low_memory_byte_identity.sh): a
# seven-contig reference (the synthetic sequence cut into five 200 kb contigs, a
# 3 kb segment repeated three times, phiX) and reads drawn from it. Fixtures are
# generated, not committed (repo convention). Needs dna.sh sourced first; each
# function returns non-zero on a failed step, which the caller reports.
#
#     source "$HERE/../framework/dna.sh"
#     source "$HERE/../framework/layout_fixtures.sh"
#     layout_make_ref "$W/ref.fa" "$SYN_FA" "$PHIX_FA" 1 2 3 4 5 || fail "build reference"
#     layout_make_reads "$W" "$W/ref.fa" "$HERE/../fixtures/make_long_reads.awk" || fail "generate reads"

# layout_make_ref <out.fa> <synthetic_1mb.fa> <phix.fa> <order...>
#   Contigs s1..s5 (200 kb pieces 1..5 of the synthetic sequence) in the given
#   order, then `rep` and `phix`. Another order gives a reference of the same size
#   and base counts with another text.
layout_make_ref() {
    (($# >= 4)) || return 1
    local out=$1 syn=$2 phix=$3
    shift 3
    # shellcheck disable=SC2016 # $0 is awk's record, not a shell expansion
    awk -v ORDER="$*" '/^>/ { next } { seq = seq $0 }
         END {
             n = split(ORDER, o, " ")
             for (k = 1; k <= n; k++) {
                 i = o[k] - 1
                 printf ">s%d\n", i + 1
                 s = substr(seq, i * 200000 + 1, 200000)
                 for (j = 1; j <= length(s); j += 60) print substr(s, j, 60)
             }
             r = substr(seq, 400001, 3000)
             r = r r r
             print ">rep"
             for (j = 1; j <= length(r); j += 60) print substr(r, j, 60)
         }' "$syn" > "$out" || return 1
    sed 's/^>.*/>phix/' "$phix" >> "$out" || return 1
}

# layout_make_reads <dir> <ref.fa> <make_long_reads.awk>
#   Into <dir>: pe_1.fq / pe_2.fq (pairs from 400 bp windows), se.fq (150 bp),
#   long.fq (2-3 kb), all with ~1% substitutions and ~0.1% 1 bp indels from each
#   contig, and edge.fq: 24 exact 100 bp reads from the first bases of contig 0 on
#   both strands, whose SA rows resolve by LF walks that reach the sentinel row.
layout_make_reads() {
    local d=$1 ref=$2 awkf=$3 seed=11 c r rc k q100
    # Each file is emptied first: the loops below append. A truncation that fails
    # (a noclobber caller, an unwritable stale file) must fail the fixture rather
    # than leave the reads of an earlier run in front of this run's.
    : > "$d/w400.fq" || return 1
    : > "$d/se.fq" || return 1
    : > "$d/long.fq" || return 1
    for c in s1 s2 s3 s4 s5 rep phix; do
        awk -v NAME="$c" -v SEED=$seed -v NREADS=300 -v LMIN=400 -v LMAX=400 -f "$awkf" "$ref" >> "$d/w400.fq" \
            || return 1
        awk -v NAME="$c" -v SEED=$((seed + 1)) -v NREADS=300 -v LMIN=150 -v LMAX=150 -f "$awkf" "$ref" \
            >> "$d/se.fq" || return 1
        awk -v NAME="$c" -v SEED=$((seed + 2)) -v NREADS=4 -v LMIN=2000 -v LMAX=3000 -f "$awkf" "$ref" \
            >> "$d/long.fq" || return 1
        seed=$((seed + 3))
    done
    # shellcheck disable=SC2016 # $0 is awk's record, not a shell expansion
    awk -v out1="$d/pe_1.fq" -v out2="$d/pe_2.fq" '
        function revcomp(s,    j, c, r) {
            r = ""
            for (j = length(s); j >= 1; j--) {
                c = substr(s, j, 1)
                r = r ((c == "A") ? "T" : (c == "C") ? "G" : (c == "G") ? "C" : (c == "T") ? "A" : c)
            }
            return r
        }
        NR % 4 == 1 { name = substr($1, 2) }
        NR % 4 == 2 {
            q = sprintf("%150s", ""); gsub(/ /, "I", q)
            printf "@%s/1\n%s\n+\n%s\n", name, substr($0, 1, 150), q > out1
            printf "@%s/2\n%s\n+\n%s\n", name, revcomp(substr($0, length($0) - 149)), q > out2
        }' "$d/w400.fq" || return 1
    # shellcheck disable=SC2016 # $0 is awk's record, not a shell expansion
    awk '/^>/ { n++; next } n == 1 { seq = seq $0 }
         END { for (k = 0; k < 24; k++) print substr(seq, k + 1, 100) }' "$ref" > "$d/edge.seq" || return 1
    # A failed or short quality string would write records whose quality is not
    # the read's length: fail the fixture instead.
    q100=$(printf '%100s' '' | tr ' ' 'I') || return 1
    [[ ${#q100} -eq 100 && $q100 != *[!I]* ]] || return 1
    k=0
    : > "$d/edge.fq" || return 1
    while read -r r; do
        # a failed or short reverse complement must fail the fixture, not write an empty read
        rc=$(dna_revcomp "$r") || return 1
        [[ ${#r} -eq 100 && ${#rc} -eq 100 ]] || return 1
        printf '@edge_f_%02d\n%s\n+\n%s\n@edge_r_%02d\n%s\n+\n%s\n' \
            "$k" "$r" "$q100" "$k" "$rc" "$q100" >> "$d/edge.fq" || return 1
        k=$((k + 1))
    done < "$d/edge.seq"
    [[ $k -eq 24 ]] || return 1
    for c in pe_1.fq pe_2.fq se.fq long.fq edge.fq; do
        [[ -s "$d/$c" ]] || return 1
    done
}
