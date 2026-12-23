#!/usr/bin/env bash
# test/framework/tie_fixture.sh
#
# Source-only generator of a small paired-end fixture full of equal-score ties,
# for regression scripts that check a run's read numbering: equal-score
# placements are broken by a hash of the global read index, so on this fixture a
# read numbered differently is usually placed differently. Used by
# item_hooks.sh and dist_subset_identity.sh. Keeps to bash 3.2 (macOS /bin/bash)
# and POSIX awk.
#
#     source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/tie_fixture.sh"
#     tie_fixture_generate .   # writes ./ref.fa, ./r1.fq, ./r2.fq

# tie_fixture_generate <dir>
#   Writes into <dir>:
#   - ref.fa: a 60 kb random reference (one contig, chrT) whose bases 1000-1999
#     are copied exactly to 18 other places, 2500 bp apart;
#   - r1.fq, r2.fq: 8000 2x100 pairs named p<k> (k from 0), inserts 250-350,
#     about a third of the reads with one substitution. Half of the fragments
#     lie wholly inside a copy of the block, so both mates have 19 equal-score
#     placements.
#   The output depends only on the fixed seeds, so every caller gets the same
#   bytes.
tie_fixture_generate() {
    local dir=$1
    awk 'BEGIN {
        srand(5); split("A C G T", b, " ")
        for (i = 0; i < 60000; i++) s[i] = b[int(rand() * 4) + 1]
        for (k = 0; k < 18; k++)
            for (i = 0; i < 1000; i++) s[4000 + k * 2500 + i] = s[1000 + i]
        print ">chrT"
        for (i = 0; i < 60000; i++) {
            printf "%s", s[i]
            if (i % 60 == 59) printf "\n"
        }
        printf "\n"
    }' > "$dir/ref.fa" || return 1
    awk -v r1="$dir/r1.fq" -v r2="$dir/r2.fq" 'function rc(s,    i, o, c) {
        o = ""
        for (i = length(s); i > 0; i--) {
            c = substr(s, i, 1)
            o = o (c == "A" ? "T" : c == "C" ? "G" : c == "G" ? "C" : "A")
        }
        return o
    }
    function mut(s,    p) { # one substitution in about a third of the reads
        if (rand() >= 0.33) return s
        p = int(rand() * length(s)) + 1
        return substr(s, 1, p - 1) (substr(s, p, 1) == "A" ? "C" : "A") substr(s, p + 1)
    }
    !/^>/ { ref = ref $0 }
    END {
        srand(11); q = ""
        for (i = 0; i < 100; i++) q = q "I"
        for (k = 0; k < 8000; k++) {
            ins = 250 + int(rand() * 101)
            if (rand() < 0.5)
                pos = 4000 + int(rand() * 18) * 2500 + int(rand() * (1000 - ins)) + 1
            else
                pos = int(rand() * (length(ref) - ins)) + 1
            a = mut(substr(ref, pos, 100))
            b = mut(rc(substr(ref, pos + ins - 100, 100)))
            printf "@p%d/1\n%s\n+\n%s\n", k, a, q > r1
            printf "@p%d/2\n%s\n+\n%s\n", k, b, q > r2
        }
    }' "$dir/ref.fa"
}
