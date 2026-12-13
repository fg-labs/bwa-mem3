#!/usr/bin/env bash
# test/regression/rescue_gap_costs.sh
#
# Regression (fg-labs/bwa-mem3#895): mate rescue keeps a job whose gap costs do
# not fit the selected kernel width off the batched rescue kernels (kswv) on a
# window of any length, and gives it ksw_align2's result over the full window.
# The 8-bit kernels hold each open-plus-extend constant in a byte, so a sum
# above 255 truncates (-O 6 -E 250 gives 0, a free gap open); the 16-bit
# kernels subtract gap costs with wraparound, so a gap state below -32768
# (-O 6 -E 20000: open plus twice extend is 40,006) wraps positive and invents
# a score. mem_matesw_batch_pre checked these bounds only on windows whose rows
# plus the mate's length pass 32768; a shorter window went to the kernels at
# any cost. It now checks them first (kswv_gap_costs_fit), at the width
# matesw_use_u8 selects for the job, and sends a job that fails to ksw_align2
# over the full window, with no --rescue-kmer narrowing.
#
# Fixture (generated, seeded): one 60 kb contig. Read 1 is an exact 150 bp
# forward copy; read 2 is the reverse complement of the fragment ending about
# 5 kb downstream, with a substitution every 12th base (so it has no 19-mer
# seed and places only by rescue), and every other pair's read 2 also lacks 2
# bases from its middle (a 2-base deletion). Two classes of 12 pairs:
#   b: 150-base read 2, an 8-bit job at -A 1 (150 + 4 <= 254, matesw_use_u8)
#   w: 300-base read 2, a 16-bit job at -A 1
# -I 5000,300,6000,4000 gives windows of about 2 kb rows (short windows).
#
# Asserts, byte for byte (@PG excluded), at -t 1:
#   - 16-bit costs, -O 6 -E 20000 (both gaps wrap) and -O 6,6 -E 1,20000 (only
#     the insertion gap wraps): the short windows, with and without
#     --rescue-kmer=6, give the output of a reference that runs every job on
#     ksw_align2: -I 5000,300,40000,1 (windows of about 40 kb rows, past 32767)
#     with BWA3_RESCUE_LONG_STAGE_MB=0 and no --rescue-kmer. (ksw_align2 keeps
#     its 16-bit gap constants in unsigned saturating lanes, so its result here
#     does not depend on the window's extra rows.) Every read 2 must be a mapped
#     reverse-strand primary on c1 within its true fragment.
#   - 8-bit costs, -O 6 -E 250 (both gaps) and -O 6,6 -E 1,250 (insertion only),
#     under --meth, with and without --rescue-kmer=6: the batched rescue gives
#     the output of the scalar one (BWAMEM3_METH_BATCHED_RESCUE=0), on the same
#     windows. These need the same-window reference: ksw_align2's own byte
#     lanes truncate the same constant, so its result at these costs depends on
#     the window and a longer reference window would differ on its own.
# Not vacuous: aligned single-end, with and without --meth, no read 2 maps, so
# every placement comes from mate rescue, and every --meth leg must still map
# every read 2. With BWA3_RESCUE_PRUNE_STATS=1 (whose [RESCUE_PRUNE] line
# must report jobs16, the 16-bit jobs on the kernels): at the default costs the
# short windows send the 12 w jobs to the 16-bit kernels; at the 16-bit costs
# the short windows and the reference send none; under --meth at the 8-bit
# costs the batched leg still sends the 12 w jobs (their costs fit 16 bits), so
# only the 8-bit jobs leave the kernels. Before the fix every comparison failed
# on NEON: the short windows lost the w rescues at the 16-bit costs, and the
# batched --meth rescue moved the b mates at the 8-bit costs. The x86 16-bit
# kernels wrap the same way; the x86 8-bit cell can agree with ksw_align2 at a
# truncated constant, so there the 8-bit legs may pass before the fix too.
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
mem_cli_init rescue_gap_costs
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
        [[ $failed == 1 ]] || echo "FAIL: rescue_gap_costs.sh stopped before its last check (status $rc)" >&2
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
    srand(895)
    split("A C G T", B, " ")
    comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"
    sub_["A"] = "C"; sub_["C"] = "G"; sub_["G"] = "T"; sub_["T"] = "A"
    L = 60000
    seq = ""
    for (i = 0; i < L; i++) seq = seq B[int(rand() * 4) + 1]
    print ">c1" > ref
    for (i = 1; i <= L; i += 60) print substr(seq, i, 60) > ref
    n = split("b:150 w:300", C, " ")
    q1 = ""
    for (i = 0; i < 150; i++) q1 = q1 "I"
    for (c = 1; c <= n; c++) {
        split(C[c], kv, ":")
        cls = kv[1]
        l2 = kv[2] + 0
        q2 = ""
        for (i = 0; i < l2; i++) q2 = q2 "I"
        for (k = 0; k < 12; k++) {
            p1 = 1000 + int(rand() * 14000)                # 0-based start of read 1
            p2 = p1 + 5000 + int(rand() * 400) - 200 - l2  # 0-based start of read 2 (forward)
            frag = substr(seq, p2 + 1, l2 + 2)
            mut = ""
            for (i = 1; i <= l2 + 2; i++) {
                if (k % 2 == 1 && (i == int(l2 / 2) || i == int(l2 / 2) + 1)) continue
                b = substr(frag, i, 1)
                mut = mut (i % 12 == k ? sub_[b] : b)
            }
            mut = substr(mut, 1, l2)
            rc = ""
            for (i = l2; i >= 1; i--) rc = rc comp[substr(mut, i, 1)]
            name = cls "_" k "_" (p2 + 1) "_" (p1 + 1)
            printf "@%s/1\n%s\n+\n%s\n", name, substr(seq, p1 + 1, 150), q1 > r1
            printf "@%s/2\n%s\n+\n%s\n", name, rc, q2 > r2
        }
    }
}' < /dev/null || fail "could not write the fixture"

# --meth builds the plain index too.
mem_cli_index "$REF" --meth
# Read 2 must not map single-end, with or without --meth (whose seeds are found
# in collapsed space), so every read 2 placement below comes from mate rescue.
for mode in plain meth; do
    meth=()
    [[ $mode == meth ]] && meth=(--meth)
    "$BIN" mem -t 1 ${meth[@]+"${meth[@]}"} "$REF" r2.fq > "se_$mode.sam" 2> "se_$mode.err" \
        || fail "single-end run failed ($mode)"
    awk -F '\t' '
        /^@/ { next }
        { n++ }
        int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 && int($2 / 4) % 2 == 0 { m++ }
        END { exit (m > 0 || n != 24) }' "se_$mode.sam" \
        || fail "a read 2 maps single-end ($mode), or the record count is wrong, so the fixture does not force mate rescue"
done

# run_mem <out> <-I value> [VAR=value...] -- [mem options...]: aligns at -t 1
# with BWA3_RESCUE_PRUNE_STATS=1 into <out>.sam (@PG removed), stderr in
# <out>.err.
run_mem() {
    local out=$1 ins=$2
    shift 2
    local envs=()
    while [[ $1 != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    env BWA3_RESCUE_PRUNE_STATS=1 ${envs[@]+"${envs[@]}"} "$BIN" mem -t 1 -I "$ins" "$@" "$REF" r1.fq r2.fq \
        > "$out.raw" 2> "$out.err" || {
        tail -5 "$out.err" >&2
        fail "$out: bwa-mem3 mem failed"
    }
    grep -v '^@PG' "$out.raw" > "$out.sam" || fail "$out: no output"
}
# expect_jobs16 <out> <n> <why>: the run sent n 16-bit jobs to the kernels.
# Every build prints the stats line, so a missing field fails.
expect_jobs16() {
    local j
    j=$(sed -n 's/^\[RESCUE_PRUNE\] .*jobs16=\([0-9]*\).*/\1/p' "$1.err")
    [ -n "$j" ] || fail "$1.err has no [RESCUE_PRUNE] line with jobs16="
    [ "$j" -eq "$2" ] || fail "$1: 16-bit kernel jobs $j; expected $2 ($3)"
}
same() {
    cmp -s "$1.sam" "$2.sam" || {
        diff "$1.sam" "$2.sam" | head -6 >&2 || true
        fail "$1 differs from $2 ($3)"
    }
}
# placed <out>: every read 2 is a mapped reverse-strand primary on c1 starting
# within its true fragment.
placed() {
    local bad
    bad=$(awk -F '\t' '
        /^@/ { next }
        int($2 / 128) % 2 == 1 && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 {
            split($1, f, "_")
            n++
            if (int($2 / 4) % 2 == 1 || int($2 / 16) % 2 == 0 || $3 != "c1" || $4 < f[3] || $4 >= f[3] + 300)
                print $1, $2, $3, $4, $6
        }
        END { if (n != 24) print "read-2 primaries: " n + 0 }' "$1.sam")
    [ -z "$bad" ] || {
        printf '%s\n' "$bad" | head -10 >&2
        fail "$1: mate rescue missed or misplaced read 2 (above)"
    }
}

SHORT="5000,300,6000,4000"
LONG="5000,300,40000,1"

# Not vacuous: at the default costs the short windows send the w jobs to the
# 16-bit kernels.
run_mem default "$SHORT" --
expect_jobs16 default 12 "the w mates at the default costs"
placed default

# 16-bit costs: short windows (with and without --rescue-kmer) == all-scalar
# long-window reference.
for gaps in "-O 6 -E 20000" "-O 6,6 -E 1,20000"; do
    tag=$(printf '%s' "$gaps" | tr -c 'A-Za-z0-9' '_')
    # shellcheck disable=SC2086 # $gaps is a list of options
    run_mem "ref$tag" "$LONG" BWA3_RESCUE_LONG_STAGE_MB=0 -- $gaps
    expect_jobs16 "ref$tag" 0 "every reference job on ksw_align2"
    placed "ref$tag"
    # shellcheck disable=SC2086
    run_mem "short$tag" "$SHORT" -- $gaps
    expect_jobs16 "short$tag" 0 "no 16-bit job whose gap state can wrap"
    same "short$tag" "ref$tag" "short windows at $gaps, against the all-ksw_align2 reference"
    # shellcheck disable=SC2086
    run_mem "kmer$tag" "$SHORT" -- $gaps --rescue-kmer=6
    expect_jobs16 "kmer$tag" 0 "no 16-bit job whose gap state can wrap, under --rescue-kmer"
    same "kmer$tag" "ref$tag" "short windows at $gaps --rescue-kmer=6, against the all-ksw_align2 reference"
done

# rescued <out>: every read 2 has a mapped primary. The --meth legs need no
# more: at their truncated 8-bit constants ksw_align2's own result places the
# 150-base mates with free gaps, so `placed` does not apply.
rescued() {
    awk -F '\t' '
        /^@/ { next }
        int($2 / 128) % 2 == 1 && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 {
            n++
            if (int($2 / 4) % 2 == 0) m++
        }
        END { exit (n != 24 || m != 24) }' "$1.sam" \
        || fail "$1: not every read 2 has a mapped primary, so the comparison could pass on lost rescues"
}

# 8-bit costs under --meth: batched rescue == scalar rescue on the same windows.
for gaps in "-O 6 -E 250" "-O 6,6 -E 1,250"; do
    tag=$(printf '%s' "$gaps" | tr -c 'A-Za-z0-9' '_')
    for kmer in "" "--rescue-kmer=6"; do
        k=${kmer:+_kmer}
        # shellcheck disable=SC2086 # $gaps and $kmer are lists of options
        run_mem "meth_scalar$tag$k" "$SHORT" BWAMEM3_METH_BATCHED_RESCUE=0 -- --meth $gaps $kmer
        expect_jobs16 "meth_scalar$tag$k" 0 "the scalar --meth rescue"
        rescued "meth_scalar$tag$k"
        # shellcheck disable=SC2086
        run_mem "meth_batched$tag$k" "$SHORT" -- --meth $gaps $kmer
        expect_jobs16 "meth_batched$tag$k" 12 "the w mates, whose costs fit 16 bits"
        rescued "meth_batched$tag$k"
        same "meth_batched$tag$k" "meth_scalar$tag$k" "batched --meth rescue at $gaps $kmer, against the scalar one"
    done
done

completed=1
echo "PASS: mate rescue keeps jobs whose gap costs do not fit the selected width on ksw_align2 on short windows (16-bit: -O 6 -E 20000, -O 6,6 -E 1,20000; 8-bit under --meth: -O 6 -E 250, -O 6,6 -E 1,250; each with and without --rescue-kmer)"
