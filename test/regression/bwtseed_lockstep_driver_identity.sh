#!/usr/bin/env bash
# test/regression/bwtseed_lockstep_driver_identity.sh
#
# Regression: the third-pass bwtseed lockstep driver (the default) and the scalar
# driver (BWA3_BWTSEED_LOCKSTEP=0) produce identical alignment records, with the
# lockstep walks' right-to-left start at the host's setting (its default depends
# on the CPU) and pinned to the other one (BWA3_BWTSEED_BWD_START), so both
# instantiations are checked end to end on every runner.
#
# The lockstep driver is on by default at every thread count, so no other
# regression run exercises the scalar driver end to end. This pins both drivers
# against each other on real reads, oversubscribed (-t = 2x the runner's CPUs,
# the regime that used to select the scalar driver). The function-level parity
# harness (test/bwtseed_lockstep_parity_test.cpp) pins the per-read SMEM output;
# this is the whole-run check.
#
# Guarded against a vacuous pass: each run's startup line must report the driver
# it was asked for ("lockstep: on (default)" / "lockstep: off
# (BWA3_BWTSEED_LOCKSTEP)", "right-to-left start: on|off (BWA3_BWTSEED_BWD_START)",
# "n/a (scalar driver)"), so a pin that stopped being honored fails here rather
# than comparing the default against itself.
#
# Inputs:
#   BWA_MEM3       — path to bwa-mem3 binary
#   CHR22_FA       — path to chr22.fa (pre-indexed with bwa-mem3 by caller)
#   CHR22_SIM_DIR  — directory containing holodeck reads.r[12].fastq.gz
set -euo pipefail

# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 CHR22_FA CHR22_SIM_DIR; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done

ncpu=$(getconf _NPROCESSORS_ONLN 2> /dev/null || echo 2)
threads=$((ncpu * 2))

cd "$CHR22_SIM_DIR"
# Every leg unsets the knobs it does not pin, so a stray value in the job's
# environment cannot change what a leg checks: BWA3_BWTSEED_JUMP=0 would leave
# the right-to-left start inert (it reads the seed jump table).
env -u BWA3_BWTSEED_LOCKSTEP -u BWA3_BWTSEED_BWD_START -u BWA3_BWTSEED_JUMP \
    "$BWA_MEM3" mem -t "$threads" "$CHR22_FA" \
    reads.r1.fastq.gz reads.r2.fastq.gz 2> lockstep_on.err \
    | grep -v '^@PG' > lockstep_on.sam
env -u BWA3_BWTSEED_BWD_START -u BWA3_BWTSEED_JUMP BWA3_BWTSEED_LOCKSTEP=0 \
    "$BWA_MEM3" mem -t "$threads" "$CHR22_FA" \
    reads.r1.fastq.gz reads.r2.fastq.gz 2> lockstep_off.err \
    | grep -v '^@PG' > lockstep_off.sam

if ! grep -q 'third-pass bwtseed lockstep: on (default)' lockstep_on.err; then
    echo "FAIL: default run did not report the lockstep driver on by default"
    grep 'third-pass bwtseed lockstep' lockstep_on.err || true
    exit 1
fi
if ! grep -q 'third-pass bwtseed lockstep: off (BWA3_BWTSEED_LOCKSTEP).*right-to-left start: n/a (scalar driver)' lockstep_off.err; then
    echo "FAIL: BWA3_BWTSEED_LOCKSTEP=0 run did not report the scalar driver"
    grep 'third-pass bwtseed lockstep' lockstep_off.err || true
    exit 1
fi
# The default run takes the host's setting of the start; one more run pins the
# other setting, so both instantiations run on every runner. A closing
# parenthesis right after the source means the start was not reported inactive
# (no seed jump table), so the "on" leg really took it.
if grep -q 'right-to-left start: on (host default)' lockstep_on.err; then
    default=on other=0 want=off
elif grep -q 'right-to-left start: off (host default)' lockstep_on.err; then
    default=off other=1 want=on
else
    echo "FAIL: default run did not report an active right-to-left start setting"
    grep 'third-pass bwtseed lockstep' lockstep_on.err || true
    exit 1
fi
env -u BWA3_BWTSEED_LOCKSTEP -u BWA3_BWTSEED_JUMP BWA3_BWTSEED_BWD_START=$other \
    "$BWA_MEM3" mem -t "$threads" "$CHR22_FA" \
    reads.r1.fastq.gz reads.r2.fastq.gz 2> lockstep_pin.err \
    | grep -v '^@PG' > lockstep_pin.sam
if ! grep -q "third-pass bwtseed lockstep: on (default).*right-to-left start: $want (BWA3_BWTSEED_BWD_START)" lockstep_pin.err; then
    echo "FAIL: BWA3_BWTSEED_BWD_START=$other run did not report the lockstep driver with the right-to-left start $want"
    grep 'third-pass bwtseed lockstep' lockstep_pin.err || true
    exit 1
fi
# Header-only output on both sides would compare equal and pass having checked
# nothing, so require alignment records from each run before comparing them.
for sam in lockstep_on.sam lockstep_off.sam lockstep_pin.sam; do
    if [ "$(grep -cv '^@' "$sam" || true)" -eq 0 ]; then
        echo "FAIL: $sam has no alignment records -- nothing was compared"
        exit 1
    fi
done
for sam in lockstep_on.sam lockstep_pin.sam; do
    if ! cmp -s "$sam" lockstep_off.sam; then
        echo "FAIL: $sam (lockstep driver) and the scalar driver differ at -t $threads"
        diff "$sam" lockstep_off.sam | head -20
        exit 1
    fi
done
echo "PASS: bwtseed lockstep driver identity, right-to-left start $default (default) and $want (pinned), at -t $threads ($(grep -cv '^@' lockstep_on.sam || true) records)"
