#!/usr/bin/env bash
# test/regression/rescue_gar_capacity.sh
#
# Regression: mate rescue keeps four orientation slots per anchor (gar, the
# per-thread seqPairArrayAux read as int32_t) for every anchor of a paired-end
# SAM work item, including anchors that queue no rescue job. The pair arrays
# used to grow only for queued jobs, so an item whose anchors were all skipped
# wrote past them: at BWA3_XBATCH_SAM=8, an item of 8 blocks whose pairs have
# max_matesw (50) anchors on each end needs 8 x BATCH_SIZE / 2 x 100 x 4 slots,
# more than the arrays' initial (BATCH_SIZE x AVG_SEEDS_PER_READ + MAX_LINE_LEN)
# SeqPairs hold on x86 (512-read blocks) and on arm64 (1024-read blocks).
#
# The fixture is a reference holding 64 identical copies of a 1 kb unit, and
# 8192 read pairs drawn from that unit: every read has 64 equally good hits, so
# each end has the full 50 anchors. No pair is uniquely placed, so the insert-size
# estimate fails in every orientation, no pair is proper, and every anchor skips
# all four rescue orientations (no job).
# The run at BWA3_XBATCH_SAM=8 must exit 0 and match the run at 1 (one block
# per item) byte for byte. A plain build can survive the overrun, so this is
# fully meaningful only under ASAN, where the old code aborts with a
# heap-buffer-overflow in mem_matesw_batch_pre; CI runs it on the ASAN build as
# well as on the canonical row. Not vacuous: every primary record must report at
# least 50 hits (HN), so each end reaches the anchor cap, and
# BWA3_RESCUE_ROUND_STATS=1 must report no rescue job at either setting and
# fewer rounds at 8 than at 1, so the 8-block items ran as rounds of job-less
# anchors spanning several blocks. Verbose [rescue-gar-grow] diagnostics must
# report need above old capacity at 8, proving a gar reservation caused a grow.
#
# Inputs:
#   BWA_MEM3 — the bwa-mem3 binary under test
set -euo pipefail

# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error, so the failure would carry no FAIL: line.
if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
unset BWA3_XBATCH_SAM BWA3_RESCUE_ROUND_JOBS BWA3_RESCUE_ROUND_STATS

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
fail() {
    echo "FAIL: $*" >&2
    exit 1
}

# Reference: 20 kb random flank, 64 x (the 1 kb unit + a 300 bp random spacer),
# 20 kb random flank. Reads: 8192 pairs of 100 bp ends from a 300 bp fragment
# of the unit, the second end reverse-complemented. Fixed seed; the two runs
# compared read the same files, so the awk's random generator does not matter.
awk -v ref="$WORK/rep.fa" -v r1="$WORK/r1.fq" -v r2="$WORK/r2.fq" 'BEGIN {
    srand(11)
    split("A C G T", B, " ")
    unit = ""
    for (i = 0; i < 1000; i++) unit = unit B[int(rand() * 4) + 1]
    seq = ""
    for (i = 0; i < 20000; i++) seq = seq B[int(rand() * 4) + 1]
    for (c = 0; c < 64; c++) {
        seq = seq unit
        for (i = 0; i < 300; i++) seq = seq B[int(rand() * 4) + 1]
    }
    for (i = 0; i < 20000; i++) seq = seq B[int(rand() * 4) + 1]
    print ">rep" > ref
    for (i = 1; i <= length(seq); i += 60) print substr(seq, i, 60) > ref
    comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"
    q = ""
    for (i = 0; i < 100; i++) q = q "I"
    for (k = 0; k < 8192; k++) {
        s = int(rand() * 701)
        frag = substr(unit, s + 1, 300)
        rc = ""
        for (i = 300; i > 200; i--) rc = rc comp[substr(frag, i, 1)]
        printf "@p%d/1\n%s\n+\n%s\n", k, substr(frag, 1, 100), q > r1
        printf "@p%d/2\n%s\n+\n%s\n", k, rc, q > r2
    }
}' < /dev/null \
    || fail "could not write the fixture"

"$BWA_MEM3" index "$WORK/rep.fa" > "$WORK/index.log" 2>&1 || {
    tail -5 "$WORK/index.log" >&2
    fail "bwa-mem3 index failed"
}

for x in 1 8; do
    rc=0
    BWA3_XBATCH_SAM=$x BWA3_RESCUE_ROUND_STATS=1 "$BWA_MEM3" mem -v 4 -t 1 "$WORK/rep.fa" "$WORK/r1.fq" "$WORK/r2.fq" \
        > "$WORK/x$x.raw" 2> "$WORK/x$x.err" || rc=$?
    if [ "$rc" -ne 0 ]; then
        grep -m 5 -E 'AddressSanitizer|#[0-3] ' "$WORK/x$x.err" >&2 || tail -5 "$WORK/x$x.err" >&2
        fail "bwa-mem3 mem exited $rc at BWA3_XBATCH_SAM=$x"
    fi
    grep -v '^@PG' "$WORK/x$x.raw" > "$WORK/x$x.sam" || fail "no output at BWA3_XBATCH_SAM=$x"
done

if ! cmp -s "$WORK/x1.sam" "$WORK/x8.sam"; then
    diff "$WORK/x1.sam" "$WORK/x8.sam" | head -20 >&2 || true
    fail "BWA3_XBATCH_SAM=8 differs from 1 on the all-anchors-skipped fixture"
fi

# Every primary record (flag without 0x100 / 0x800) must carry HN >= 50.
awk -F '\t' '
    /^@/ { next }
    {
        n++
        if (int($2 / 256) % 2 == 1 || int($2 / 2048) % 2 == 1) next
        p++
        hn = -1
        for (i = 12; i <= NF; i++) if (substr($i, 1, 5) == "HN:i:") hn = substr($i, 6) + 0
        if (hn < 50) bad++
    }
    END { if (n == 0 || p != 16384 || bad > 0) exit 1 }
' "$WORK/x1.sam" || fail "the fixture did not give every one of the 16384 reads a primary record with at least 50 hits (HN), so the anchor cap was not reached"

# rounds <x>: the rescue-round count of the run at BWA3_XBATCH_SAM=x; fails unless the
# run reported its rounds and queued no rescue job.
rounds() {
    awk '/^\[rescue-rounds\]/ {
        for (i = 2; i <= NF; i++) { j = index($i, "="); f[substr($i, 1, j - 1)] = substr($i, j + 1) }
        seen = 1
    }
    END {
        if (!seen || f["jobs"] != 0 || f["rounds"] + 0 <= 0) exit 1
        print f["rounds"] + 0
    }' "$WORK/x$1.err"
}
r1=$(rounds 1) || fail "BWA3_XBATCH_SAM=1 reported no [rescue-rounds] record, or queued rescue jobs, so the fixture does not give job-less anchors"
r8=$(rounds 8) || fail "BWA3_XBATCH_SAM=8 reported no [rescue-rounds] record, or queued rescue jobs, so the fixture does not give job-less anchors"
[ "$r8" -lt "$r1" ] || fail "BWA3_XBATCH_SAM=8 ran $r8 rescue rounds, not fewer than the $r1 at 1, so no round spanned several blocks"
# The shared grow helper also serves extension staging. Require the diagnostic
# from the gar reservation itself, with a need above its old capacity.
awk '/^\[rescue-gar-grow\]/ {
    for (k in f) delete f[k]
    for (i = 2; i <= NF; i++) { j = index($i, "="); f[substr($i, 1, j - 1)] = substr($i, j + 1) }
    seen++
    if (!("need" in f) || !("capacity" in f) || f["need"] + 0 <= f["capacity"] + 0) bad = 1
}
END { if (!seen || bad) exit 1 }' "$WORK/x8.err" \
    || fail "BWA3_XBATCH_SAM=8: missing or invalid gar-growth evidence (need must exceed old capacity)"

echo "PASS: mate-rescue orientation slots hold every anchor of an 8-block item (BWA3_XBATCH_SAM=8 == 1, 50 anchors per end, no rescue jobs)"
