#!/usr/bin/env bash
# End-to-end byte-identical regression: bwa-mem3 mem with a staged shm
# segment vs. a disk-load run on the same phix index. Pass criterion is
# (a) staged run shows the attach log line, (b) disk run does not,
# (c) `diff` between the two SAM outputs produces no output, (c2) with the
# index staged, the first-slice read-ahead is held until the attach by default
# (its -v 4 line says so) and BWA_MEM3_PREREAD_HOLD=0|1 overrides that, each
# run exiting 0 with the disk run's records, (c3) another index with the
# staged one's file name (phix.fa in another directory, with 100 bases
# inserted) is not given the staged segment: its run warns and gives its own
# disk run's records, and `shm` of it fails, and (d) after `shm -d` the run
# loads from disk and its -v 4 line no longer cites shm.

set -euo pipefail
cd "$(dirname "$0")/.."

BIN=${BIN:-./bwa-mem3}
PREFIX=test/fixtures/phix.fa
READS=test/fixtures/reads.fa

if [[ ! -x "$BIN" ]]; then
    echo "FAIL: $BIN not built. Run 'make -j4' first." >&2
    exit 2
fi

# `shm -d` drops every index staged on the host. Refuse (SKIP) unless the
# registry is empty or holds only this test's own phix.fa.
# shellcheck source=test/framework/shm_registry_guard.sh
source test/framework/shm_registry_guard.sh
shm_registry_guard "$BIN" shm_round_trip_test phix.fa

# Clean up any stale registry from a prior run (and on exit).
"$BIN" shm -d > /dev/null 2>&1 || true
trap '"$BIN" shm -d >/dev/null 2>&1 || true' EXIT

# Build the phix index if any of the index files are missing. No `.0123`: it is
# not built by default (mem pac-fetches from `.pac`) and never staged in shm.
need_index=0
for ext in .amb .ann .bwt.2bit.64 .pac; do
    if [[ ! -s "${PREFIX}${ext}" ]]; then
        need_index=1
        break
    fi
done
if [[ "$need_index" -eq 1 ]]; then
    echo "[setup] Building phix index..."
    # --force: a partial fixture index (some files missing) is rebuilt in full;
    # without it `index` refuses to replace the files that remain.
    "$BIN" index --force "$PREFIX" > /dev/null 2>&1
fi

if [[ ! -f "$READS" ]]; then
    echo "FAIL: reads fixture missing: $READS" >&2
    exit 2
fi

DISK_SAM=$(mktemp -t shm_disk.XXXXXX).sam
SHM_SAM=$(mktemp -t shm_attached.XXXXXX).sam
DISK_ERR=$(mktemp -t shm_disk.XXXXXX).err
SHM_ERR=$(mktemp -t shm_attached.XXXXXX).err
trap 'rm -f "$DISK_SAM" "$SHM_SAM" "$DISK_ERR" "$SHM_ERR"; "$BIN" shm -d >/dev/null 2>&1 || true' EXIT

echo "[run] disk baseline"
"$BIN" mem "$PREFIX" "$READS" > "$DISK_SAM" 2> "$DISK_ERR"

# (c3)'s other phix.fa, indexed in its own directory, and its disk run.
OTHER_DIR=$(mktemp -d -t shm_other.XXXXXX)
trap 'rm -rf "$OTHER_DIR"; rm -f "$DISK_SAM" "$SHM_SAM" "$DISK_ERR" "$SHM_ERR"; "$BIN" shm -d >/dev/null 2>&1 || true' EXIT
OTHER=$OTHER_DIR/phix.fa
awk 'NR == 1 { print; next } { s = s $0 }
    END {
        for (i = 0; i < 25; i++) ins = ins "GATC"
        s = substr(s, 1, 2700) ins substr(s, 2701)
        for (i = 1; i <= length(s); i += 60) print substr(s, i, 60)
    }' "$PREFIX" > "$OTHER"
"$BIN" index "$OTHER" > /dev/null 2>&1
"$BIN" mem "$OTHER" "$READS" 2> /dev/null | grep -v '^@PG' > "$OTHER_DIR/disk.sam"

echo "[run] stage and re-align"
"$BIN" shm "$PREFIX"
"$BIN" mem "$PREFIX" "$READS" > "$SHM_SAM" 2> "$SHM_ERR"

# (a) Attach log line present in shm run.
if ! grep -q "attached from shm" "$SHM_ERR"; then
    echo "FAIL: shm run did not show 'attached from shm' in stderr" >&2
    echo "----- shm stderr (last 40 lines) -----" >&2
    tail -40 "$SHM_ERR" >&2
    exit 1
fi

# (b) Attach log line absent in disk run.
if grep -q "attached from shm" "$DISK_ERR"; then
    echo "FAIL: disk run unexpectedly showed 'attached from shm' in stderr" >&2
    echo "----- disk stderr (last 40 lines) -----" >&2
    tail -40 "$DISK_ERR" >&2
    exit 1
fi

# (c) Byte-identical SAM.
if ! diff -q "$DISK_SAM" "$SHM_SAM" > /dev/null; then
    echo "FAIL: SAM differs between disk and shm runs" >&2
    diff -u "$DISK_SAM" "$SHM_SAM" | head -40 >&2
    exit 1
fi

# (c2) With the index staged, the first-slice read-ahead waits for the attach
# by default on every host (its -v 4 line names the reason), and
# BWA_MEM3_PREREAD_HOLD=0|1 still overrides that default. Each leg must exit 0,
# attach the segment, and give the disk run's records (@PG aside: its CL
# records -v 4), so reading during an attach stays byte-checked too.
LEG_SAM=$(mktemp -t shm_leg_sam.XXXXXX)
LEG_ERR=$(mktemp -t shm_leg_err.XXXXXX)
grep -v '^@PG' "$DISK_SAM" > "$DISK_SAM.nopg"
trap 'rm -rf "$OTHER_DIR"; rm -f "$DISK_SAM" "$DISK_SAM.nopg" "$SHM_SAM" "$DISK_ERR" "$SHM_ERR" "$LEG_SAM" "$LEG_ERR"; "$BIN" shm -d >/dev/null 2>&1 || true' EXIT
# preread_leg <label> <hold: "" for unset> -- run mem -v 4 into LEG_SAM and
# LEG_ERR; fail on a non-zero exit or records that differ from the disk run's.
# Sets PR_GOT to its first-slice line.
preread_leg() {
    local label=$1 hold=$2 rc=0
    local envs=(-u BWA_MEM3_PREREAD_HOLD)
    [[ -z $hold ]] || envs=("BWA_MEM3_PREREAD_HOLD=$hold")
    env "${envs[@]}" "$BIN" mem -v 4 "$PREFIX" "$READS" > "$LEG_SAM" 2> "$LEG_ERR" || rc=$?
    if [[ $rc -ne 0 ]]; then
        echo "FAIL: $label: mem exited $rc" >&2
        tail -40 "$LEG_ERR" >&2
        exit 1
    fi
    if ! grep -v '^@PG' "$LEG_SAM" | cmp -s - "$DISK_SAM.nopg"; then
        echo "FAIL: $label: records differ from the disk run's" >&2
        exit 1
    fi
    PR_GOT=$(grep -F '[0000] first slice read ' "$LEG_ERR" || true)
}
for leg in "|[0000] first slice read after the index load (held: index staged in shared memory)" \
    "0|[0000] first slice read during the index load" \
    "1|[0000] first slice read after the index load"; do
    hold=${leg%%|*} want=${leg#*|}
    preread_leg "staged index, BWA_MEM3_PREREAD_HOLD='$hold'" "$hold"
    if ! grep -q "attached from shm" "$LEG_ERR"; then
        echo "FAIL: staged index, BWA_MEM3_PREREAD_HOLD='$hold': the run did not attach the segment" >&2
        exit 1
    fi
    if [[ "$PR_GOT" != "$want" ]]; then
        echo "FAIL: staged index, BWA_MEM3_PREREAD_HOLD='$hold': expected '$want', got '$PR_GOT'" >&2
        exit 1
    fi
done

# (c3) Another index with the staged one's file name: its run is not given the
# staged segment (it says so and loads from disk), and staging it fails.
"$BIN" mem "$OTHER" "$READS" 2> "$OTHER_DIR/run.err" | grep -v '^@PG' > "$OTHER_DIR/run.sam"
if grep -q "attached from shm" "$OTHER_DIR/run.err" \
    || ! grep -q "staged in shared memory from other index files" "$OTHER_DIR/run.err"; then
    echo "FAIL: another phix.fa was given the staged segment, or no warning said it was not" >&2
    tail -40 "$OTHER_DIR/run.err" >&2
    exit 1
fi
if ! grep -q '^@SQ.*LN:5486' "$OTHER_DIR/run.sam" || ! cmp -s "$OTHER_DIR/disk.sam" "$OTHER_DIR/run.sam"; then
    echo "FAIL: another phix.fa's records differ from its disk run's" >&2
    diff -u "$OTHER_DIR/disk.sam" "$OTHER_DIR/run.sam" | head -40 >&2
    exit 1
fi
if "$BIN" shm "$OTHER" 2> "$OTHER_DIR/stage.err"; then
    echo "FAIL: shm of another phix.fa succeeded with phix.fa staged" >&2
    exit 1
fi
grep -q "staged from other index files" "$OTHER_DIR/stage.err" || {
    echo "FAIL: shm of another phix.fa did not say why it failed" >&2
    cat "$OTHER_DIR/stage.err" >&2
    exit 1
}

# (d) After dropping the segment, mem reverts to the disk path, and the
# read-ahead's -v 4 line is there, names its mode and no longer cites a
# staged index (whether it holds is then the host's default).
"$BIN" shm -d
preread_leg "after shm -d" ""
if grep -q "attached from shm" "$LEG_ERR"; then
    echo "FAIL: mem still shows 'attached from shm' after drop" >&2
    exit 1
fi
case $PR_GOT in
    '[0000] first slice read during the index load' | '[0000] first slice read after the index load') ;;
    *)
        echo "FAIL: after shm -d: expected the read-ahead's line without a shared-memory reason, got '$PR_GOT'" >&2
        exit 1
        ;;
esac

echo "OK"
