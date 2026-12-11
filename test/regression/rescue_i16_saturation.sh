#!/usr/bin/env bash
# test/regression/rescue_i16_saturation.sh
#
# Regression: mate rescue gives a job whose 16-bit score can pass INT16_MAX
# ksw_align2's result, whatever the length of its window. The 16-bit batched
# rescue kernels (kswv) add with wraparound where ksw_align2 saturates, so on
# such a job (a mate of len2 bases with len2 times the largest match score
# above 32767) the kernel's diagonal term wrapped negative, the cell fell back
# to its gap-state score and climbed again, and the kernel could report another
# best score or end row; the rescued mate got another end, start, CIGAR and XS.
# mem_matesw_batch_pre kept these jobs off the kernels only on windows whose
# rows plus the mate's length pass 32768; a shorter window went to the kernels.
# It now runs ksw_align2 on every such job.
#
# Fixture (generated, seeded): one 60 kb contig. Read 1 is an exact 150 bp
# forward copy; read 2 is the reverse complement of the fragment ending about
# 5 kb downstream, with a substitution every 12th base (at a per-class phase),
# so it has no 19-mer seed and places only by rescue. Aligned at -A 10 -B 4
# (11 matches and a mismatch score 106 per 12 bases):
#   s0..s5: 4000-base read 2, phases 0-5 (an alignment would score ~35,300:
#           ksw_align2 stops at 32767 part-way along the mate, and the wrapped
#           kernel stopped elsewhere on most phases)
#   f:      3200-base read 2 (at most 32,000: the kernels, as before)
# 4 pairs per class.
#
# Asserts:
#   - -I 5000,300,6000,4000 (windows of about 6 kb: the kernels take the f
#     jobs, and before the fix took the s jobs too) gives the same output, byte
#     for byte, as the reference: -I 5000,300,40000,1 (windows of about 40 kb
#     rows, past 32767) with BWA3_RESCUE_LONG_STAGE_MB=0, which runs every
#     window past 32767 rows on ksw_align2, so every job of the reference runs
#     there; at -t 1, and at -t 4 the same as -t 1;
#   - every read 2 has a mapped reverse-strand primary on c1 starting within
#     its true fragment; each s read 2 has AS 32767, and each f read 2 is
#     3200M at its true position with AS below 32767.
# Not vacuous: aligned single-end, no read 2 maps, so every placement comes
# from mate rescue; with BWA3_RESCUE_PRUNE_STATS=1 (which must not change the
# output, and whose [RESCUE_PRUNE] line must report jobs16), the short-window
# run sends exactly the f jobs (4) to the 16-bit kernels and the reference
# sends none. Before the fix the short windows gave different output on most
# s read 2s.
#
# Any early exit fails: the script prints a FAIL: line and exits nonzero unless
# it reached its last check. On a host below the avx2 floor, where mem does not
# run, it prints SKIP: and exits 0 (test/framework/mem_cli.sh: mem_cli_init).
#
# Inputs:
#   BWA_MEM3 — path to the bwa-mem3 binary under test
set -euo pipefail

# shellcheck source=test/framework/mem_cli.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/mem_cli.sh"
mem_cli_init rescue_i16_saturation
BIN="$BWA_MEM3"

failed=0
completed=0
# Bash 3.2 runs this trap with $? = 0 after a set -u abort, so the exit status
# alone cannot tell an early exit from a pass; `completed` is set after the last
# check only. It replaces mem_cli_init's trap, so it removes the work directory
# itself (mem_cli_cleanup).
on_exit() {
    local rc=$?
    mem_cli_cleanup
    if [[ $completed != 1 ]]; then
        [[ $failed == 1 ]] || echo "FAIL: rescue_i16_saturation.sh stopped before its last check (status $rc)" >&2
        [[ $rc -ne 0 ]] || rc=1
    fi
    exit "$rc"
}
trap on_exit EXIT
cd "$MEM_CLI_WORK"
fail() {
    failed=1
    echo "FAIL: $*" >&2
    exit 1
}
# A name unique to the run, so mem cannot attach an index another run staged in
# shared memory under the same basename (mem_cli_ref_name).
REF="$(mem_cli_ref_name ref)"

# The fixture (see the header). Read names carry the class, the pair, the
# expected 1-based POS of read 2 and of read 1: <class>_<k>_<pos2>_<pos1>.
awk -v ref="$REF" -v r1=r1.fq -v r2=r2.fq 'BEGIN {
    srand(16384)
    split("A C G T", B, " ")
    comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"
    sub_["A"] = "C"; sub_["C"] = "G"; sub_["G"] = "T"; sub_["T"] = "A"
    L = 60000
    seq = ""
    for (i = 0; i < L; i++) seq = seq B[int(rand() * 4) + 1]
    print ">c1" > ref
    for (i = 1; i <= L; i += 60) print substr(seq, i, 60) > ref
    n = split("s0:4000:0 s1:4000:1 s2:4000:2 s3:4000:3 s4:4000:4 s5:4000:5 f:3200:6", C, " ")
    q1 = ""
    for (i = 0; i < 150; i++) q1 = q1 "I"
    for (c = 1; c <= n; c++) {
        split(C[c], kv, ":")
        cls = kv[1]
        l2 = kv[2] + 0
        ph = kv[3] + 0
        q2 = ""
        for (i = 0; i < l2; i++) q2 = q2 "I"
        for (k = 0; k < 4; k++) {
            p1 = 1000 + int(rand() * 14000)                # 0-based start of read 1
            p2 = p1 + 5000 + int(rand() * 400) - 200 - l2  # 0-based start of read 2 (forward)
            frag = substr(seq, p2 + 1, l2)
            mut = ""
            for (i = 1; i <= l2; i++) {
                b = substr(frag, i, 1)
                mut = mut (i % 12 == ph ? sub_[b] : b)
            }
            rc = ""
            for (i = l2; i >= 1; i--) rc = rc comp[substr(mut, i, 1)]
            name = cls "_" k "_" (p2 + 1) "_" (p1 + 1)
            printf "@%s/1\n%s\n+\n%s\n", name, substr(seq, p1 + 1, 150), q1 > r1
            printf "@%s/2\n%s\n+\n%s\n", name, rc, q2 > r2
        }
    }
}' < /dev/null || fail "could not write the fixture"

mem_cli_index "$REF"
"$BIN" mem -t 1 -A 10 -B 4 "$REF" r2.fq > se.sam 2> se.err || fail "single-end run failed"
awk -F '\t' '
    /^@/ { next }
    { n++ }
    int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 && int($2 / 4) % 2 == 0 { m++ }
    END { exit (m > 0 || n != 28) }' se.sam \
    || fail "a read 2 maps single-end, or the record count is wrong, so the fixture does not force mate rescue"

# run_mem <out> <threads> <-I value> [VAR=value...]: aligns at -A 10 -B 4 into
# <out>.sam (@PG removed), stderr in <out>.err.
run_mem() {
    local out=$1 t=$2 ins=$3
    shift 3
    env "$@" "$BIN" mem -t "$t" -A 10 -B 4 -I "$ins" "$REF" r1.fq r2.fq > "$out.raw" 2> "$out.err" || {
        tail -5 "$out.err" >&2
        fail "$out: bwa-mem3 mem failed"
    }
    grep -v '^@PG' "$out.raw" > "$out.sam" || fail "$out: no output"
}

SHORT="5000,300,6000,4000"
LONG="5000,300,40000,1"
run_mem short_t1 1 "$SHORT"
run_mem long_t1 1 "$LONG" BWA3_RESCUE_LONG_STAGE_MB=0
run_mem short_t4 4 "$SHORT"
cmp -s short_t1.sam long_t1.sam || {
    diff short_t1.sam long_t1.sam | head -6 >&2 || true
    fail "short rescue windows give different output from the reference, whose every job ran ksw_align2"
}
cmp -s short_t1.sam short_t4.sam || fail "-t 4 output differs from -t 1"

bad=$(awk -F '\t' '
    /^@/ { next }
    int($2 / 128) % 2 == 1 && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 {
        split($1, f, "_")
        cls = substr(f[1], 1, 1)
        n[cls]++
        as = -1
        for (i = 12; i <= NF; i++) if (substr($i, 1, 5) == "AS:i:") as = substr($i, 6) + 0
        if (int($2 / 4) % 2 == 1 || int($2 / 16) % 2 == 0 || $3 != "c1" || $4 < f[3] || $4 >= f[3] + 4000)
            print $1, $2, $3, $4, $6
        else if (cls == "s" && as != 32767) print $1, "AS " as
        else if (cls == "f" && ($4 != f[3] || $6 != "3200M" || as < 0 || as >= 32767)) print $1, $4, $6, "AS " as
    }
    END { if (n["s"] != 24 || n["f"] != 4) print "read-2 primaries: s=" n["s"] + 0 ", f=" n["f"] + 0 }' short_t1.sam)
[ -z "$bad" ] || {
    printf '%s\n' "$bad" | head -10 >&2
    fail "mate rescue missed, misplaced or misscored read 2 (above)"
}

# Not vacuous: the short windows send the f jobs, and only those, to the 16-bit
# kernels, and the reference sends none. Every build prints the stats line, so a
# missing field fails.
jobs16() {
    sed -n 's/^\[RESCUE_PRUNE\] .*jobs16=\([0-9]*\).*/\1/p' "$1"
}
run_mem stats 1 "$SHORT" BWA3_RESCUE_PRUNE_STATS=1
cmp -s short_t1.sam stats.sam || fail "BWA3_RESCUE_PRUNE_STATS=1 changed the output"
run_mem long_stats 1 "$LONG" BWA3_RESCUE_LONG_STAGE_MB=0 BWA3_RESCUE_PRUNE_STATS=1
cmp -s long_t1.sam long_stats.sam || fail "BWA3_RESCUE_PRUNE_STATS=1 changed the reference's output"
j16=$(jobs16 stats.err)
[ -n "$j16" ] || fail "stats.err has no [RESCUE_PRUNE] line with jobs16="
[ "$j16" -eq 4 ] || fail "16-bit kernel jobs on short windows: $j16; expected 4 (the f mates, whose score cannot pass 32767)"
j16=$(jobs16 long_stats.err)
[ -n "$j16" ] || fail "long_stats.err has no [RESCUE_PRUNE] line with jobs16="
[ "$j16" -eq 0 ] || fail "16-bit kernel jobs in the reference: $j16; expected 0 (every job on ksw_align2)"

completed=1
echo "PASS: mate rescue scores 16-bit jobs that can saturate with ksw_align2 on short windows (4 of 28 jobs on the 16-bit kernels; short windows == all-ksw_align2 reference; -t 1 == -t 4)"
