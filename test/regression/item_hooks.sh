#!/usr/bin/env bash
# test/regression/item_hooks.sh
#
# The per-item pipeline hooks (ktp_item_hooks_t in src/fastmap.h) are the seam a
# run over part of an input uses to number its reads as the whole input would,
# and to learn where each item's output ends. This checks their contract through
# the two test-only hooks a TESTING_BUILD=1 binary installs from the
# environment (testing_item_hooks in src/fastmap.cpp):
#
#   1. Read numbering. Equal-score placements are broken by a hash of the
#      global read index (aux->n_processed), so a run over the reads from
#      batch c on must start numbering at the number of reads before batch c to
#      write what the full run wrote for them. With
#      BWAMEM3_TESTING_READ_ID_BASE set to that count, the tail run's records
#      must equal the full run's records for the same reads byte for byte,
#      paired and single-end, and also with every batch read in slices (the
#      base numbers the first batch only; later batches follow on from it, so
#      each tail spans several batches).
#   2. Non-vacuity of (1): the same tail run without the base must differ, so
#      the fixture really has index-sensitive ties. The reference holds one
#      1 kb block copied 18 times, and half the fragments fall inside a copy.
#   3. Call contract, from BWAMEM3_TESTING_ITEM_LOG (one "B" line per
#      item_begin call, one "W" line per item_written call), paired and
#      single-end, whole and sliced batches. A paired batch read in slices is
#      one batch over several items (partial slices, then the item that
#      completes it); a sliced single-end batch spans several whole items, one
#      per slice, so single-end input has no partial slices:
#      - one item_begin and one item_written per pipeline item, partial slices
#        and the read-less item that flushes a sliced paired batch at end of
#        input included, and item_begin sees each item's read count and its
#        reads (the first read's name is the next read in input order; none on
#        the read-less item);
#      - when single-end input ends on a slice boundary inside a batch, no
#        read-less item is made, and every slice still gets both calls;
#      - item_begin runs in the process step: the n_processed it is handed
#        already counts every earlier batch (from the read step it would lag);
#      - item_written reports 0 for a partial slice and the whole batch on the
#        item that completes it (for single-end, each slice reports its own
#        reads), and the counts sum to the input's reads;
#      - the output byte count logged by item_written (after an fflush) is the
#        offset of the first record of the next unwritten read in the output.
#        Those legs run with BWAMEM3_TESTING_HOLD_LAST_ITEM=1 and
#        BWAMEM3_TESTING_WRITE_DELAY_MS, which keep the next item's process step
#        ready to stream its records and make the hook wait before it measures,
#        so a hook called after the next item may write would log that item's
#        bytes too. A partial slice's offset is the previous batch's end;
#      - with the hooks installed the records equal the unhooked run's.
#   4. Each malformed or unusable hook setting (a non-integer, negative or
#      too large READ_ID_BASE or WRITE_DELAY_MS, a READ_ID_BASE with -p, an
#      ITEM_LOG that cannot be
#      opened or that is the output file, or output that is BAM, stdout or a
#      pipe) stops mem at startup with an ERROR naming it, and an ITEM_LOG
#      whose writes fail (/dev/full, Linux only) fails the run with an ERROR.
#
# Any early exit fails: the script prints a FAIL: line and exits nonzero unless
# it reached its last check, so an abort that bash 3.2 would report as status 0
# (an unbound variable under set -u inside the EXIT trap) cannot pass.
#
# Inputs:
#   BWA_MEM3_TESTING — path to a binary built with `make TESTING_BUILD=1`

set -Eeuo pipefail
# A command that fails outside a `|| fail` guard (fixture generation, say)
# still ends the script with a FAIL: line.
failed=0
completed=0
err_rc=0
# The status is saved first: the assignment to `failed` would reset $? to 0.
trap 'err_rc=$?; failed=1; echo "FAIL: line $LINENO: $BASH_COMMAND exited $err_rc"' ERR
export LC_ALL=C

[[ -n "${BWA_MEM3_TESTING:-}" ]] || {
    echo "FAIL: BWA_MEM3_TESTING must be set (a TESTING_BUILD=1 binary)"
    exit 1
}
# The script works in a temporary directory, so a relative path (make
# test-injection passes ./bwa-mem3) must be resolved before the cd.
[[ -x "$BWA_MEM3_TESTING" ]] || {
    echo "FAIL: BWA_MEM3_TESTING=$BWA_MEM3_TESTING is not an executable"
    exit 1
}
BWA_MEM3_TESTING="$(cd "$(dirname "$BWA_MEM3_TESTING")" && pwd)/$(basename "$BWA_MEM3_TESTING")"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUT_DIR="$(mktemp -d -t bwamem3-item-hooks-XXXXXX)"
# Bash 3.2 runs this trap with $? = 0 after a set -u abort, so the exit status
# alone cannot tell an early exit from a pass; `completed` is set after the last
# check only.
on_exit() {
    local rc=$?
    rm -rf "$OUT_DIR"
    if [[ $completed != 1 ]]; then
        [[ $failed == 1 ]] || echo "FAIL: item_hooks.sh stopped before its last check (status $rc)"
        [[ $rc -ne 0 ]] || rc=1
    fi
    exit "$rc"
}
trap on_exit EXIT
cd "$OUT_DIR"

fail() { # <message> [stderr file of the failing command]
    failed=1
    echo "FAIL: $1"
    if [[ -n ${2:-} && -s $2 ]]; then
        echo "--- stderr ($2, last 40 lines) ---"
        tail -n 40 "$2"
    fi
    exit 1
}

# ref.fa (a 60 kb reference with a 1 kb block copied 18 times) and r1.fq/r2.fq
# (8000 2x100 pairs named p<k>, half of them inside a copy of the block).
# shellcheck source=test/framework/tie_fixture.sh
source "$HERE/../framework/tie_fixture.sh"
tie_fixture_generate . || fail "fixture generation"
"$BWA_MEM3_TESTING" index ref.fa 2> index.err || fail "index" index.err

# 2000 reads (1000 pairs, or 2000 single-end reads) per batch: 8 paired
# batches, 4 single-end. RUN_K overrides it for one run. The local `envs`
# array is expanded as ${envs[@]+...}: an empty "${envs[@]}" is an unbound
# variable under set -u in bash < 4.4.
K=200000
unset RUN_K
run() { # <tag> <env...> -- <mem args...>; output in <tag>.out, stderr in <tag>.err
    local tag=$1
    shift
    local envs=()
    while [[ $1 != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    # Defaults first, so an exported test hook cannot leak in; each run's own
    # settings come after and win.
    env BWAMEM3_TESTING_READ_ID_BASE= BWAMEM3_TESTING_ITEM_LOG= BWAMEM3_TESTING_WRITE_DELAY_MS=0 \
        BWAMEM3_TESTING_HOLD_LAST_ITEM=0 BWA_MEM3_STREAM_OUTPUT=1 BWA_MEM3_STREAM_STATS=1 BWA_MEM3_COHORT_SLICE_ALL=0 ${envs[@]+"${envs[@]}"} \
        "$BWA_MEM3_TESTING" mem -t 3 -K "${RUN_K:-$K}" -o "$tag.out" ref.fa "$@" 2> "$tag.err" \
        || fail "mem ($tag)" "$tag.err"
    [[ -s "$tag.out" ]] || fail "empty output ($tag)"
}
# The records (no header) of <sam> for read pairs (or reads) p<first> on.
records_from() { # <sam> <first>
    awk -F'\t' -v f="$2" '!/^@/ && substr($1, 2) + 0 >= f' "$1"
}
# The read count of each pipeline item, in order, from the read step's stderr:
# every read that returned reads, and a read that returned none right after a
# partial slice (the item that only flushes a sliced paired batch; single-end
# slices are never partial, so single-end input has no such item).
item_reads() { # <stderr>
    awk '/read_chunk:/ {
        match($0, /nseq: [0-9]+/)
        n = substr($0, RSTART + 6, RLENGTH - 6) + 0
        if (n > 0 || slice) print n
        slice = ($0 ~ /\(cohort slice\)$/)
    }' "$1"
}

# --- (1) and (2): read numbering ----------------------------------------------
for end in pe se; do
    # The tail starts at batch <skip> (0-based) and must span at least two
    # batches, so that a batch after the rebased one is aligned too.
    if [[ $end == pe ]]; then
        in=(r1.fq r2.fq)
        per=2
        skip=3
    else
        in=(r1.fq)
        per=1
        skip=1
    fi
    run "$end.full" -- --cohort-slices 0 "${in[@]}"
    item_reads "$end.full.err" > "$end.full.items"
    nb=$(wc -l < "$end.full.items")
    [[ $nb -ge $((skip + 2)) ]] || fail "$end.full: $nb batches, expected at least $((skip + 2))" "$end.full.err"
    before=$(awk -v k="$skip" 'NR <= k { s += $1 } END { print s + 0 }' "$end.full.items")
    first=$((before / per))
    for f in "${in[@]}"; do
        awk -v n=$((first * 4)) 'NR > n' "$f" > "tail.$f"
    done
    tail_in=("${in[@]/#/tail.}")
    records_from "$end.full.out" "$first" > "$end.full.tail.rec"
    [[ -s "$end.full.tail.rec" ]] || fail "$end.full: no records from read $first on"

    run "$end.tail.base" BWAMEM3_TESTING_READ_ID_BASE="$before" -- --cohort-slices 0 "${tail_in[@]}"
    records_from "$end.tail.base.out" 0 > "$end.tail.base.rec"
    if ! cmp -s "$end.full.tail.rec" "$end.tail.base.rec"; then
        diff "$end.full.tail.rec" "$end.tail.base.rec" | head -10 || true
        fail "$end: the tail run numbered from $before differs from the full run's records for the same reads"
    fi

    run "$end.tail.base.sliced" BWAMEM3_TESTING_READ_ID_BASE="$before" BWA_MEM3_COHORT_SLICE_ALL=1 -- \
        --cohort-slices 3 "${tail_in[@]}"
    # Slicing is seen in the read step's slice: field. Only a paired batch has
    # partial slices; a single-end slice is a batch of its own.
    grep -q ', slice: [0-9]' "$end.tail.base.sliced.err" || fail "$end.tail.base.sliced: no batch was sliced"
    if [[ $end == pe ]]; then
        grep -q '(cohort slice)$' "$end.tail.base.sliced.err" \
            || fail "$end.tail.base.sliced: no partial slice" "$end.tail.base.sliced.err"
    fi
    records_from "$end.tail.base.sliced.out" 0 > "$end.tail.base.sliced.rec"
    cmp -s "$end.full.tail.rec" "$end.tail.base.sliced.rec" \
        || fail "$end: the sliced tail run numbered from $before differs from the full run's records"

    run "$end.tail.nobase" -- --cohort-slices 0 "${tail_in[@]}"
    records_from "$end.tail.nobase.out" 0 > "$end.tail.nobase.rec"
    if cmp -s "$end.full.tail.rec" "$end.tail.nobase.rec"; then
        fail "$end: the tail run numbered from 0 equals the full run; the fixture has no index-sensitive ties"
    fi
    echo "PASS: $end: a tail run numbered from the reads before it reproduces the full run (whole and sliced batches), and numbering from 0 does not"
done

# --- (3): call contract -------------------------------------------------------
# Byte offset in <sam> of the first record of each read pair (or read), then
# "end <file size>".
read_offsets() { # <sam>
    awk '{
        if (!/^@/) {
            i = substr($1, 2) + 0
            if (!(i in seen)) { seen[i] = 1; print i, off }
        }
        off += length($0) + 1
    } END { print "end", off }' "$1"
}
check_log() { # <tag> <reads per pair index: 2 paired, 1 single-end> <total reads> <unhooked sam>
    local tag=$1 per=$2 total=$3 ref=$4
    # The hooks must not change the records (headers differ: @PG).
    cmp -s <(grep -v '^@' "$ref") <(grep -v '^@' "$tag.out") \
        || fail "$tag: the records differ from the unhooked run's ($ref)"
    read_offsets "$tag.out" > "$tag.offsets"
    item_reads "$tag.err" > "$tag.items"
    [[ $(awk '$1 == "end" { print $2 }' "$tag.offsets") -eq $(wc -c < "$tag.out") ]] \
        || fail "$tag: offset table does not cover the output"
    awk -v per="$per" -v total="$total" -v tag="$tag" '
        FNR == 1 { file++ }
        file == 1 { if ($1 == "end") end_off = $2; else off[$1] = $2; next }
        file == 2 { items[++ni] = $1; next }
        $1 == "B" { bn[++nbg] = $2; bp[nbg] = $3; bs[nbg] = $4; next }
        $1 == "W" { wn[++nw] = $2; wb[nw] = $3; next }
        { print "FAIL: " tag ": bad log line: " $0; bad = 1; exit }
        END {
            if (bad) exit 1
            if (nbg != ni || nw != ni) {
                printf "FAIL: %s: %d items, but %d item_begin and %d item_written calls\n", tag, ni, nbg, nw
                exit 1
            }
            cum = 0; partial = 0; batch = 0
            for (i = 1; i <= ni; i++) {
                if (bn[i] != items[i]) {
                    printf "FAIL: %s: item %d carries %d reads, item_begin saw %d\n", tag, i, items[i], bn[i]
                    exit 1
                }
                if (bp[i] != cum) {
                    printf "FAIL: %s: item %d: item_begin saw n_processed %d, expected %d (the reads of earlier batches)\n", tag, i, bp[i], cum
                    exit 1
                }
                # The first read item_begin was handed: p<k> for the next
                # unread pair (or read), and "-" on the read-less item.
                first = (bn[i] > 0) ? "p" ((cum + batch) / per) : "-"
                if (bs[i] != first) {
                    printf "FAIL: %s: item %d: item_begin saw first read %s, expected %s\n", tag, i, bs[i], first
                    exit 1
                }
                batch += bn[i]
                if (wn[i] == 0) {
                    # A partial slice writes nothing, and the next item may not
                    # write before the hook returns: the offset is the end of
                    # the previous batch (the header at the start).
                    want = off[cum / per]
                    if (want == "" || wb[i] != want) {
                        printf "FAIL: %s: partial item %d: %d bytes written after %d reads, expected %s (the start of read %d)\n", tag, i, wb[i], cum, want, cum
                        exit 1
                    }
                    partial++
                    continue
                }
                if (wn[i] != batch) {
                    printf "FAIL: %s: item %d: item_written reported %d reads, the batch holds %d\n", tag, i, wn[i], batch
                    exit 1
                }
                cum += wn[i]; batch = 0
                want = (cum == total) ? end_off : off[cum / per]
                if (want == "" || wb[i] != want) {
                    printf "FAIL: %s: item %d: %d bytes written after %d reads, expected %s (the start of read %d)\n", tag, i, wb[i], cum, want, cum
                    exit 1
                }
            }
            if (cum != total || batch != 0) {
                printf "FAIL: %s: item_written reported %d reads in total, the input holds %d\n", tag, cum, total
                exit 1
            }
            print partial
        }' "$tag.offsets" "$tag.items" "$tag.log" > "$tag.partial" || {
        cat "$tag.partial"
        fail "$tag: item log does not match the hook contract" "$tag.err"
    }
}

for end in pe se; do
    if [[ $end == pe ]]; then
        in=(r1.fq r2.fq)
        per=2
        total=16000
    else
        in=(r1.fq)
        per=1
        total=8000
    fi
    for slice in 0 1; do
        tag="$end.log.slice$slice"
        run "$tag" BWAMEM3_TESTING_ITEM_LOG="$tag.log" BWAMEM3_TESTING_HOLD_LAST_ITEM=1 \
            BWAMEM3_TESTING_WRITE_DELAY_MS=20 BWA_MEM3_COHORT_SLICE_ALL="$slice" -- --cohort-slices 3 "${in[@]}"
        check_log "$tag" "$per" "$total" "$end.full.out"
        partial=$(cat "$tag.partial")
        if [[ $slice -eq 1 ]]; then
            grep -q ', slice: [0-9]' "$tag.err" || fail "$tag: no batch was sliced; the sliced leg is vacuous" "$tag.err"
            # A paired batch read in slices spans several items; a single-end
            # slice is an item of its own, so the single-end leg has more
            # items than the whole-batch leg, each reporting its own reads.
            if [[ $end == pe ]]; then
                [[ $partial -gt 0 ]] || fail "$tag: no partial slices; the sliced leg is vacuous"
            else
                [[ $partial -eq 0 ]] || fail "$tag: $partial partial single-end slices; each should be a batch of its own"
                [[ $(wc -l < "$tag.items") -gt $(wc -l < "$end.log.slice0.items") ]] \
                    || fail "$tag: no more items than the whole-batch run; the sliced leg is vacuous" "$tag.err"
            fi
        fi
        # Streaming must have engaged, or no later item competed for aux->fp.
        awk '/stream_output:/ && $3 > 0 { n++ } END { exit !n }' "$tag.err" \
            || fail "$tag: no batch wrote early; the offset check is vacuous" "$tag.err"
    done
    echo "PASS: $end: one item_begin and one item_written per item (sliced and whole batches), n_processed counts earlier batches at item_begin, and each logged offset is the next read's first record"
done
# An item that carries no reads: at this -K the paired input ends exactly where
# the last batch's second slice ends, so the read after it returns nothing and a
# read-less item flushes the batch. Both hooks must still be called for it,
# item_written reporting the whole batch. Paired records depend on the batch
# size (the insert-size estimate is made per batch), so the unhooked records to
# compare with come from a whole-batch run at the same -K.
RUN_K=607200 run pe.full.flush -- --cohort-slices 0 r1.fq r2.fq
tag=pe.log.flush
RUN_K=607200 run "$tag" BWAMEM3_TESTING_ITEM_LOG="$tag.log" BWAMEM3_TESTING_HOLD_LAST_ITEM=1 \
    BWAMEM3_TESTING_WRITE_DELAY_MS=20 BWA_MEM3_COHORT_SLICE_ALL=1 -- --cohort-slices 3 r1.fq r2.fq
check_log "$tag" 2 16000 pe.full.flush.out
grep -qx 0 "$tag.items" || fail "$tag: no read-less item; pick a -K that ends the input on a slice boundary" "$tag.err"
echo "PASS: pe: the read-less item that flushes a sliced batch gets both calls and reports the batch"
# Single-end input that ends on a slice boundary inside a batch: at this -K the
# last read with reads is a whole slice (it delivers its slice target) but not
# the end of its batch (the bases read since the last batch boundary are still
# below read_chunk), so EOF shows only on the next, empty read. A paired batch
# would need a read-less item there to flush its earlier slices; a single-end
# slice is already a whole item, so that read makes no item, and check_log's
# one-call-per-item count fails if the hooks are called for one anyway. Every
# single-end slice prints as complete, so the batch boundaries are found from
# the delivered sizes: a batch ends once its slices reach read_chunk bases.
tag=se.log.flush
RUN_K=303600 run "$tag" BWAMEM3_TESTING_ITEM_LOG="$tag.log" BWAMEM3_TESTING_HOLD_LAST_ITEM=1 \
    BWAMEM3_TESTING_WRITE_DELAY_MS=20 BWA_MEM3_COHORT_SLICE_ALL=1 -- --cohort-slices 3 r1.fq
check_log "$tag" 1 8000 se.full.out
awk '/read_chunk:/ {
    if ($0 ~ /nseq: 0$/) {
        ok = (last_sz >= last_target && last_target > 0 && batch > 0 && batch < chunk)
        exit
    }
    match($0, /read_chunk: [0-9]+/); chunk = substr($0, RSTART + 12, RLENGTH - 12) + 0
    last_target = 0
    if (match($0, /slice: [0-9]+/)) last_target = substr($0, RSTART + 7, RLENGTH - 7) + 0
    match($0, /work_chunk_size: [0-9]+/); last_sz = substr($0, RSTART + 17, RLENGTH - 17) + 0
    batch += last_sz
    if (batch >= chunk) batch = 0
} END { exit !ok }' "$tag.err" \
    || fail "$tag: the input does not end on a slice boundary inside a batch; pick another -K" "$tag.err"
echo "PASS: se: input that ends on a slice boundary makes no read-less item, and every slice gets both calls"

# --- (4): malformed or unusable settings --------------------------------------
# <tag> <expected stderr text> <env...> -- <mem args...>: mem must exit nonzero
# with an ERROR: line containing the text.
run_rejected() {
    local tag=$1 want=$2
    shift 2
    local envs=()
    while [[ $1 != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    local rc=0
    env BWAMEM3_TESTING_READ_ID_BASE= BWAMEM3_TESTING_ITEM_LOG= BWAMEM3_TESTING_WRITE_DELAY_MS=0 \
        ${envs[@]+"${envs[@]}"} "$BWA_MEM3_TESTING" mem -t 2 ref.fa "$@" r1.fq > "$tag.out" 2> "$tag.err" || rc=$?
    [[ $rc -ne 0 ]] || fail "$tag: mem accepted the setting" "$tag.err"
    grep -qF "ERROR: $want" "$tag.err" || fail "$tag: no 'ERROR: $want' on stderr" "$tag.err"
}
# The base is bounded to INT64_MAX / 2, so adding the reads cannot overflow.
for v in abc -1 1x 4611686018427387904 9223372036854775807; do
    run_rejected "bad.base.$v" "BWAMEM3_TESTING_READ_ID_BASE=$v is not an integer in 0..4611686018427387903" \
        BWAMEM3_TESTING_READ_ID_BASE="$v" -- -o bad.sam
done
# Under -p the read ids count templates, which a read count cannot set.
run_rejected bad.base.p "BWAMEM3_TESTING_READ_ID_BASE cannot be combined with -p" \
    BWAMEM3_TESTING_READ_ID_BASE=1000 -- -p -o bad.sam
# The write step's own reader and the item log share one parse.
for v in 20ms abc -1 60001; do
    run_rejected "bad.delay.$v" "BWAMEM3_TESTING_WRITE_DELAY_MS=$v is not an integer in 0..60000" \
        BWAMEM3_TESTING_WRITE_DELAY_MS="$v" -- -o bad.sam
    run_rejected "bad.delay.log.$v" "BWAMEM3_TESTING_WRITE_DELAY_MS=$v is not an integer in 0..60000" \
        BWAMEM3_TESTING_WRITE_DELAY_MS="$v" BWAMEM3_TESTING_ITEM_LOG=bad.log -- -o bad.sam
done
run_rejected bad.log.open "BWAMEM3_TESTING_ITEM_LOG: cannot open no-such-dir/x.log: No such file or directory" \
    BWAMEM3_TESTING_ITEM_LOG=no-such-dir/x.log -- -o bad.sam
run_rejected bad.log.bam "BWAMEM3_TESTING_ITEM_LOG needs SAM text output" \
    BWAMEM3_TESTING_ITEM_LOG=bad.log -- --bam=0 -o bad.bam
# A log that names the output file, by the same path and by another one, is
# refused before it truncates anything.
run_rejected bad.log.alias "BWAMEM3_TESTING_ITEM_LOG=bad.sam is the output file" \
    BWAMEM3_TESTING_ITEM_LOG=bad.sam -- -o bad.sam
run_rejected bad.log.alias2 "BWAMEM3_TESTING_ITEM_LOG=./bad.sam is the output file" \
    BWAMEM3_TESTING_ITEM_LOG=./bad.sam -- -o bad.sam
# A log whose writes fail (ENOSPC on /dev/full) fails the run though the SAM
# output is fine. /dev/full is Linux only.
unwritable="an ITEM_LOG that cannot be written, "
if [[ -c /dev/full ]]; then
    run_rejected bad.log.full "BWAMEM3_TESTING_ITEM_LOG: writing the item log failed" \
        BWAMEM3_TESTING_ITEM_LOG=/dev/full -- -o bad.sam
else
    unwritable=""
    echo "SKIP: no /dev/full; the item-log write-failure leg runs on Linux"
fi
# Output to stdout, here a pipe. The other settings are cleared as in
# run_rejected, so an inherited malformed one cannot stop mem first.
rc=0
env BWAMEM3_TESTING_READ_ID_BASE= BWAMEM3_TESTING_WRITE_DELAY_MS=0 BWAMEM3_TESTING_ITEM_LOG=bad.log \
    "$BWA_MEM3_TESTING" mem -t 2 ref.fa r1.fq 2> bad.log.pipe.err | cat > /dev/null \
    || rc=$?
[[ $rc -ne 0 ]] || fail "bad.log.pipe: mem accepted an item log with output to a pipe" bad.log.pipe.err
grep -qF "ERROR: BWAMEM3_TESTING_ITEM_LOG needs the output in a seekable file (-o <file>)" bad.log.pipe.err \
    || fail "bad.log.pipe: no seekable-output ERROR on stderr" bad.log.pipe.err
echo "PASS: a malformed READ_ID_BASE or WRITE_DELAY_MS, a READ_ID_BASE with -p, an unopenable ITEM_LOG, an ITEM_LOG that is the output file, ${unwritable}and an ITEM_LOG with BAM or piped output each stop mem with an ERROR"
completed=1
echo "PASS: item_hooks"
