#!/usr/bin/env bash
# test/regression/verbose_debug_whole_lines.sh
#
# At -v 4 each worker thread prints debug lines to stderr, among them the
# "* Global bandwidth:", "* Global ref:" and "* Global query:" dump that
# bwa_gen_cigar4 writes before a global alignment. That dump used to go out one
# base at a time with fputc, and stdio locks stderr only per call, so at -t 8
# other threads' messages landed in the middle of a ref or query line. Every
# debug message must start on its own line, as it does at -t 1.
#
# One random 60 kb contig and 2,000 reads of 99 bp, each a 100 bp window with
# three substitutions and one base deleted from its middle, are generated here.
# The deletion sends most reads through the global alignment, so the run prints
# thousands of dumps (an equal-length window whose diagonal is certified is
# emitted ungapped and prints none). Under each SIMD tier this
# host can run (mem_cli_tiers), the check fails when any "* " debug message
# ("* Global ...", "* Final alignment", "* Band width", "* score=", ...) starts
# anywhere but at the start of a line, and requires that the dump was printed
# at all (at least 100 "* Global query:" lines).
#
# Inputs (env vars):
#   BWA_MEM3       path to the bwa-mem3 binary under test
#   MEM_CLI_TIERS  (optional) tiers to run instead of every runnable one

set -euo pipefail

# shellcheck source=test/framework/mem_cli.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/mem_cli.sh"
mem_cli_init verbose_debug_whole_lines

# A name unique to the run (mem_cli_ref_name): `mem` attaches a staged shm
# index by basename alone.
ref="$MEM_CLI_WORK/$(mem_cli_ref_name rand60k)"
reads="$MEM_CLI_WORK/reads.fq"
awk 'BEGIN {
    srand(655); split("A C G T", b, " ")
    printf ">chr1\n"
    for (i = 0; i < 60000; i++) {
        printf "%s", b[int(rand() * 4) + 1]
        if (i % 60 == 59) printf "\n"
    }
    printf "\n"
}' > "$ref"
awk 'BEGIN { srand(1655); split("A C G T", b, " ") }
    /^>/ { next }
    { ref = ref $0 }
    END {
        for (r = 0; r < 2000; r++) {
            p = int(rand() * (length(ref) - 100)) + 1
            s = substr(ref, p, 100)
            for (k = 0; k < 3; k++) {
                x = int(rand() * 100) + 1
                s = substr(s, 1, x - 1) b[int(rand() * 4) + 1] substr(s, x + 1)
            }
            # delete one base from the middle (positions 40-60): an indel there makes the read
            # 99 bp against a 100 bp region, so its CIGAR runs the banded DP, which prints the dump
            x = int(rand() * 21) + 40
            s = substr(s, 1, x - 1) substr(s, x + 1)
            q = ""
            for (k = 0; k < 99; k++) q = q "I"
            printf "@r%d\n%s\n+\n%s\n", r, s, q
        }
    }' "$ref" > "$reads"
mem_cli_index "$ref"

for tier in $(mem_cli_tiers); do
    out="$MEM_CLI_WORK/$tier.sam"
    mem_cli_mem "$tier" "$out" -v 4 -t 8 "$ref" "$reads"
    dumps=$(grep -c '^\* Global query: ' "$out.err" || true)
    mem_cli_expect "$tier: at least 100 '* Global query:' dumps at -v 4 -t 8 (got $dumps)" yes \
        "$( ((dumps >= 100)) && echo yes || echo no)"
    # Any "* " message that does not start its line: the debug messages are
    # "* <word>...", and the dump's ref and query lines hold only bases.
    grep -E '.\* [A-Za-z]' "$out.err" > "$out.midline" || true
    midline=$(wc -l < "$out.midline" | tr -d ' ')
    if ((midline > 0)); then
        echo "--- $tier: first 5 lines with a debug message mid-line ---" >&2
        head -n 5 "$out.midline" >&2
    fi
    mem_cli_expect "$tier: no stderr line holds a debug message that starts mid-line" 0 "$midline"
done

if mem_cli_verdict; then
    echo "PASS: $MEM_CLI_VERDICT"
else
    echo "FAIL: $MEM_CLI_VERDICT"
    exit 1
fi
