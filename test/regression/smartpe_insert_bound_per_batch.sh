#!/usr/bin/env bash
# test/regression/smartpe_insert_bound_per_batch.sh
#
# Records how the estimated insert-size bound reaches later batches, per
# layout, without -I.
#
# The mate-concordant chain cap (--extend-mate-concordant auto, which --fast
# turns on) takes its window from the proper-pair insert high bound that pairing
# estimates from each batch (est_insert_high), and uses it from the next batch
# on; before the first estimate, and whenever none is carried, it uses the
# 1000 bp fallback. Two-file input carries the estimate from batch to batch.
# Interleaved input (-p) currently does not: the process step pairs each -p
# batch on a per-batch copy of the options, which it discards, so without -I
# every -p batch is capped with the fallback window, and the same reads can
# align differently interleaved than as two files from the second batch on
# (docs/src/cli/mem.md, --extend-mate-concordant, says so). A change to that is
# an output change for `-p --fast`, and this test shows it.
#
# The fixture is fixed_insert_slice_identity.sh's (fixed_insert_fixture.sh): a
# 600 bp block repeated 26 times, 800 bp apart, so a mate's other copies sit
# between the estimated high bound (~340) and the fallback (1000), read as
# exactly two full 4 Mbp batches. Asserted:
#   - non-vacuity: fixed windows of 400 and 1000 give different records;
#   - two-file --fast carries the estimate: its first batch equals the fixed
#     1000 bp window's and its second batch does not;
#   - -p --fast does not: every batch equals the fixed 1000 bp window's;
#   - so -p --fast and two-file --fast agree on the first batch and differ on
#     the second.
#
# Inputs:
#   BWA_MEM3 — path to the bwa-mem3 binary under test
set -euo pipefail

if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
command -v python3 > /dev/null 2>&1 || {
    echo "FAIL: python3 not on PATH (it generates the fixture)" >&2
    exit 1
}
case "$BWA_MEM3" in
    /*) BIN="$BWA_MEM3" ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
[[ -x "$BIN" ]] || {
    echo "FAIL: BWA_MEM3 ($BIN) is not executable" >&2
    exit 1
}

# Sourced before the cd below: the path is relative to this script.
# shellcheck source=test/framework/fixed_insert_fixture.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/fixed_insert_fixture.sh"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}

# The shared fixture (fixed_insert_fixture.sh): 40,000 2x100 pairs (8 Mbp)
# with 260-340 bp inserts over a 60 kb reference whose 600 bp block is copied
# 26 times, 800 bp apart.
fixed_insert_make_fixture || fail "fixture generation failed"

"$BIN" index ref.fa > /dev/null 2>&1 || fail "index ref.fa"

# -K 4000000 makes two 4 Mbp batches of 20,000 pairs each (p0..p19999, then
# p20000..p39999). Unsliced, so each batch is read in one piece.
COMMON=(-t 4 -K 4000000 --cohort-slices 0)
FIRST_BATCH_PAIRS=20000

# Run `bwa-mem3 mem` with the given args; records to $1.b1 (first batch) and
# $1.b2 (second batch), each sorted, stderr to $1.log.
run() {
    local out="$1"
    shift
    "$BIN" mem "$@" > "$out.sam" 2> "$out.log" || {
        cat "$out.log" >&2
        fail "mem $* exited nonzero"
    }
    { grep -v '^@' "$out.sam" || [[ $? -eq 1 ]]; } > "$out.rec" \
        || fail "$out: extracting records from $out.sam failed"
    awk -F'\t' -v n="$FIRST_BATCH_PAIRS" -v o="$out" \
        '{ id = substr($1, 2) + 0; f = (id < n) ? o ".b1" : o ".b2"; print > f }' "$out.rec" \
        || fail "$out: splitting records by batch failed"
    [[ -s "$out.b1" && -s "$out.b2" ]] || fail "$out produced no records in one of its batches"
    LC_ALL=C sort -o "$out.b1" "$out.b1"
    LC_ALL=C sort -o "$out.b2" "$out.b2"
    # Exactly two full batches of 40,000 reads; the end-of-input read that
    # returns nothing logs its own read_chunk line, which this does not count.
    [[ $(grep -c 'read_chunk: 4000000, work_chunk_size: 4000000, nseq: 40000' "$out.log" || true) -eq 2 ]] \
        || fail "$out: expected exactly two full 4 Mbp batches of 40000 reads"
}
differ() { ! cmp -s "$1" "$2"; }
ndiff() { diff "$1" "$2" | grep -c '^<' || true; }

CAP=(--fast --max-extend-chains 20)

# --- non-vacuity: the window size changes this fixture's output --------------
run pe_win400 "${COMMON[@]}" "${CAP[@]}" --extend-mate-concordant=400 ref.fa r1.fq r2.fq
run pe_win1000 "${COMMON[@]}" "${CAP[@]}" --extend-mate-concordant=1000 ref.fa r1.fq r2.fq
differ pe_win400.b2 pe_win1000.b2 \
    || fail "fixed mate windows of 400 and 1000 gave the same second batch; the fixture cannot tell the estimate from the fallback"
echo "PASS: the mate-concordant window size changes this fixture's output"

# --- two-file input carries the estimate to the next batch ---------------------
run pe_fast "${COMMON[@]}" --fast ref.fa r1.fq r2.fq
cmp -s pe_fast.b1 pe_win1000.b1 \
    || fail "two-file --fast: the first batch is not capped with the 1000 bp fallback ($(ndiff pe_fast.b1 pe_win1000.b1) records differ)"
differ pe_fast.b2 pe_win1000.b2 \
    || fail "two-file --fast: the second batch is still capped with the fallback; the estimate did not carry"
echo "PASS: two-file --fast caps its second batch with the estimated bound"

# --- -p does not (without -I) ---------------------------------------------------
run p_fast "${COMMON[@]}" --fast -p ref.fa il.fq
run p_win1000 "${COMMON[@]}" "${CAP[@]}" --extend-mate-concordant=1000 -p ref.fa il.fq
cmp -s p_fast.b1 p_win1000.b1 \
    || fail "-p --fast: the first batch is not capped with the 1000 bp fallback ($(ndiff p_fast.b1 p_win1000.b1) records differ)"
cmp -s p_fast.b2 p_win1000.b2 \
    || fail "-p --fast: the second batch is no longer capped with the fallback ($(ndiff p_fast.b2 p_win1000.b2) records differ); the estimate now carries across -p batches, an output change"
echo "PASS: -p --fast caps every batch with the 1000 bp fallback"

# --- so the layouts agree on batch 1 and differ after it ------------------------
cmp -s p_fast.b1 pe_fast.b1 \
    || fail "-p --fast and two-file --fast differ on the first batch ($(ndiff p_fast.b1 pe_fast.b1) records)"
differ p_fast.b2 pe_fast.b2 \
    || fail "-p --fast and two-file --fast agree on the second batch"
echo "PASS: -p --fast and two-file --fast agree on the first batch and differ from the second on"
