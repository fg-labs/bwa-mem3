#!/usr/bin/env bash
# test/regression/bam_roundtrip.sh
#
# Regression: bwa-mem3 mem --bam=6 produces a BAM that decodes cleanly
# and has the same record count as the SAM path; --bam=0 gives the same records
# via -o and stdout; and FASTA reads (no qualities) give the same records as
# SAM text and as --bam=0.
#
# Was: the "--bam=6 roundtrip smoke (phiX)" step inline in ci.yml.
#
# Inputs:
#   BWA_MEM3       — path to bwa-mem3 binary
#   CHR22_FA       — path to chr22.fa (pre-indexed with bwa-mem3 by caller)
#   CHR22_SIM_DIR  — directory containing holodeck reads.r[12].fastq.gz
#                    and the bwamem3.sam written by chr22_parity.sh
set -euo pipefail
# A command that fails outside an explicit check (a bwa-mem3 run, samtools, a
# pipeline in a command substitution) must still print a FAIL: line, with the
# last bwa-mem3 run's stderr, rather than end the script silently. Inherited
# (set -E) by command substitutions.
set -E
err_log="$(mktemp)"
trap 'rm -f "$err_log"' EXIT
# shellcheck disable=SC2154 # rc is assigned by `rc=$?`, the trap body's first statement
trap 'rc=$?; echo "FAIL: bam_roundtrip.sh: command at line $LINENO failed (exit $rc)" >&2; if [ -s "$err_log" ]; then tail -n 20 "$err_log" >&2; fi; exit "$rc"' ERR

# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 CHR22_FA CHR22_SIM_DIR; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done

cd "$CHR22_SIM_DIR"
# bwamem3.sam is produced by chr22_parity.sh and is required for the
# record-count comparison below. Without this guard the `|| true` on the
# grep would mask a missing-file error and report a misleading "0 vs N"
# mismatch.
[ -f bwamem3.sam ] || {
    echo "FAIL: expected $CHR22_SIM_DIR/bwamem3.sam; run chr22_parity.sh first" >&2
    exit 1
}
"$BWA_MEM3" mem --bam=6 "$CHR22_FA" \
    reads.r1.fastq.gz reads.r2.fastq.gz > bwamem3.bam
samtools quickcheck bwamem3.bam
# grep -c exits 1 on zero matches, which would abort the script under
# `set -euo pipefail` before we can report a real "0 vs 0" result —
# match the `|| true` pattern used elsewhere (thread_determinism.sh).
sam_records=$(grep -cv '^@' bwamem3.sam || true)
bam_records=$(samtools view -c bwamem3.bam)
if [ "$sam_records" != "$bam_records" ]; then
    echo "FAIL: SAM ($sam_records) vs --bam=6 BAM ($bam_records) record count mismatch"
    exit 1
fi

"$BWA_MEM3" mem --bam=0 -o bam0.bam "$CHR22_FA" \
    reads.r1.fastq.gz reads.r2.fastq.gz 2> "$err_log"
# -o and stdout must give the same records (the @PG command lines differ).
"$BWA_MEM3" mem --bam=0 "$CHR22_FA" \
    reads.r1.fastq.gz reads.r2.fastq.gz > bam0_stdout.bam 2> "$err_log"
# Both must decode, with every record: hashing two empty decodes would pass.
samtools quickcheck bam0.bam bam0_stdout.bam
bam0_records=$(samtools view -c bam0.bam)
if [ "$bam0_records" != "$sam_records" ]; then
    echo "FAIL: SAM ($sam_records) vs --bam=0 BAM ($bam0_records) record count mismatch"
    exit 1
fi
bam0_md5=$(samtools view bam0.bam | md5sum)
bam0_stdout_md5=$(samtools view bam0_stdout.bam | md5sum)
if [ "$bam0_md5" != "$bam0_stdout_md5" ]; then
    echo "FAIL: --bam=0 records differ between -o and stdout"
    exit 1
fi
bam0_bytes=$(wc -c < bam0.bam | tr -d ' ')
rm -f bam0.bam bam0_stdout.bam

# FASTA reads: the BAM writer fills QUAL with 0xff for every base, which
# decodes as "*" like the SAM text's QUAL. 2000 pairs of the FASTQ as FASTA
# (awk reads to the end: stopping early would SIGPIPE gzip under pipefail).
for r in 1 2; do
    gzip -dc "reads.r$r.fastq.gz" \
        | awk 'NR > 8000 { next } NR % 4 == 1 { print ">" substr($0, 2) } NR % 4 == 2 { print }' > "fa.r$r.fa"
done
"$BWA_MEM3" mem "$CHR22_FA" fa.r1.fa fa.r2.fa > fa.sam 2> "$err_log"
"$BWA_MEM3" mem --bam=0 "$CHR22_FA" fa.r1.fa fa.r2.fa > fa.bam 2> "$err_log"
samtools quickcheck fa.bam
fa_records=$(grep -cv '^@' fa.sam || true)
if [ "$fa_records" -lt 4000 ]; then
    echo "FAIL: FASTA SAM has $fa_records records, expected at least 4000"
    exit 1
fi
# QUAL is "*" in every record: the reads carried no qualities.
fa_qual=$(grep -v '^@' fa.sam | awk -F '\t' '$11 != "*"' | wc -l | tr -d ' ')
if [ "$fa_qual" != 0 ]; then
    echo "FAIL: $fa_qual FASTA SAM records have a QUAL"
    exit 1
fi
# Assigned first, not compared inside the `if`: a failing decoder in a
# pipeline there would not stop the script, and equal hashes would hide it.
fa_sam_md5=$(grep -v '^@' fa.sam | md5sum)
fa_bam_md5=$(samtools view fa.bam | md5sum)
if [ "$fa_sam_md5" != "$fa_bam_md5" ]; then
    echo "FAIL: FASTA records differ between SAM and --bam=0"
    exit 1
fi
rm -f fa.r1.fa fa.r2.fa fa.sam fa.bam

echo "PASS: --bam=6 roundtrip ($bam_records records); --bam=0 records identical" \
    "via -o and stdout ($bam0_bytes bytes); FASTA SAM and --bam=0 identical ($fa_records records)"
