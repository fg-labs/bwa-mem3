#!/usr/bin/env bash
# test/regression/thread_determinism.sh
#
# Regression: bwa-mem3 output does not depend on -t.
#
#  1. -t 1 and -t 4 at the default batch size produce identical (sorted) output.
#     Was: the "Thread-determinism smoke (phiX, -t 1 vs -t 4)" step inline in
#     ci.yml.
#  2. At a FIXED -K, -t 1, -t 3 and -t 4 produce byte-identical UNSORTED output,
#     over several batches. -K pins the batches, but kt_for cuts the end of each
#     pass into smaller work items whose boundaries depend on -t, so which reads
#     share an item -- and a SIMD lane group in the batched extension and
#     mate-rescue kernels -- changes with -t. Identity here rests on every pair's
#     result being independent of what it is grouped with. Run on a copy of the
#     reads in which every fourth pair appears twice in a row, with
#     --dedup-reads on, so the duplicate-pair memo (whose representative and
#     duplicates can land in different items) is exercised too; on and off must
#     also agree.
#  3. Output streaming, the read-ahead bound and parallel BGZF decode leave the
#     output unchanged (see each block below).
#
# Inputs:
#   BWA_MEM3       — path to bwa-mem3 binary
#   CHR22_FA       — path to chr22.fa (pre-indexed with bwa-mem3 by caller)
#   CHR22_SIM_DIR  — directory containing holodeck reads.r[12].fastq.gz
#   python3        — optional: without it only the parallel BGZF group is skipped
set -euo pipefail

# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 CHR22_FA CHR22_SIM_DIR; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done
# The pipeline settings whose defaults the checks below assume (the read-ahead
# depth, the BGZF decode workers, streaming, and the batch and cohort-slice
# shapes the -K legs count on) are cleared; each leg that needs one sets it.
# shellcheck source=test/framework/pipeline_env.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/pipeline_env.sh"
clear_pipeline_env
cd "$CHR22_SIM_DIR"
"$BWA_MEM3" mem -t 1 "$CHR22_FA" \
    reads.r1.fastq.gz reads.r2.fastq.gz 2> /dev/null \
    | grep -v '^@PG' | sort > t1.sam
"$BWA_MEM3" mem -t 4 "$CHR22_FA" \
    reads.r1.fastq.gz reads.r2.fastq.gz 2> /dev/null \
    | grep -v '^@PG' | sort > t4.sam
if ! diff t1.sam t4.sam > /dev/null 2>&1; then
    echo "FAIL: -t 1 and -t 4 outputs differ after sort"
    diff t1.sam t4.sam | head -20
    exit 1
fi
echo "PASS: thread-determinism ($(grep -cv '^@' t1.sam || true) records)"

# (2) Fixed -K. The first 20000 pairs, every fourth one written twice in a row
# (25000 pairs, 5000 duplicated, ~7.5 Mbp); -K 1000000 cuts that into ~8
# batches of ~6700 reads, each a few full work items plus a -t dependent tail.
# `|| true` on the gzip side: head closes the pipe early (SIGPIPE).
fail() {
    echo "FAIL: $*"
    exit 1
}
dup_every4() { # <in.fastq.gz> <out.fq>
    { gzip -dc "$1" || true; } | head -n 80000 | paste - - - - \
        | awk '{ print } NR % 4 == 0 { print }' | tr '\t' '\n' > "$2"
}
dup_every4 reads.r1.fastq.gz fk.r1.fq
dup_every4 reads.r2.fastq.gz fk.r2.fq
[[ $(wc -l < fk.r1.fq) -eq 100000 && $(wc -l < fk.r2.fq) -eq 100000 ]] \
    || fail "fixed -K fixture is not 25000 pairs"
K=1000000
fk() { # <tag> <threads> <dedup mode>
    "$BWA_MEM3" mem -K "$K" -t "$2" --dedup-reads "$3" "$CHR22_FA" fk.r1.fq fk.r2.fq \
        2> "fk.$1.err" | grep -v '^@PG' > "fk.$1.sam" || fail "mem ($1)"
    [[ -s "fk.$1.sam" ]] || fail "empty output ($1)"
}
fk off.t1 1 off
# BWAMEM3_DEDUP_READS_STATS only counts (stderr, at exit), so the -t 4 run below
# also yields the duplicate-pair count instead of a run of its own.
for t in 1 3 4; do
    BWAMEM3_DEDUP_READS_STATS=1 fk "on.t$t" "$t" on
    if ! cmp -s fk.off.t1.sam "fk.on.t$t.sam"; then
        diff fk.off.t1.sam "fk.on.t$t.sam" | head -20 || true
        fail "fixed -K $K: --dedup-reads on -t $t differs from off -t 1 (unsorted)"
    fi
done
nb=$(grep -c 'Calling mem_process_seqs' fk.on.t4.err || true)
[[ "$nb" -ge 4 ]] || fail "fixed -K run had $nb batches; expected several"
stats=$(grep 'dedup-reads-stats' fk.on.t4.err || true)
dup=$(awk -F'dup=' '{split($2, a, " "); print a[1]}' <<< "$stats")
[[ "${dup:-0}" -gt 0 ]] || fail "fixed -K fixture exercised no duplicate pairs"
echo "PASS: fixed -K $K, $nb batches: -t 1 == -t 3 == -t 4 unsorted, --dedup-reads on == off ($dup duplicate pairs, $(grep -cv '^@' fk.off.t1.sam || true) records)"

# (3) Output streaming. The process step writes each finished work item's SAM
# records (and, at --bam=0, the last batch's BAM records) while the worker_sam
# pass is still running, and the write step writes the rest
# (stream_emit_prefix in src/fastmap.cpp). On must equal off
# (BWA_MEM3_STREAM_OUTPUT=0) byte for byte, unsorted, over the same several
# batches: paired and single-end, at -t 2, 3 and 4, to a file and through a
# consumer slower than the aligner (about 10k lines/s), so the output stays
# backed up and a batch's early writes keep having to wait for the previous
# batch's write step -- dropping that wait interleaves two batches' records,
# which this catches. Also with every cohort sliced (BWA_MEM3_COHORT_SLICE_ALL),
# which emits through mem_pair_and_emit_cohort instead of mem_process_seqs.
# BWA_MEM3_STREAM_STATS=1 must report every batch armed to stream, even when
# none of its reads were written early. Early writes depend on scheduling:
# the workers may finish before the caller runs, or before the previous write
# step finishes. Deterministic engagement (every batch actually writes early)
# is required separately by stream_output_order.sh with its last-item hold.
# At -t 1, which keeps its single pipeline thread, none may write early.
#
# Two inputs, each with its own off run. The file runs read all of fk (8 paired,
# 4 single-end batches at -K), to exercise several batches. The
# slow pipe runs at the consumer's pace, not the aligner's -- about 5 s per
# paired pass over fk -- so it, -t 1 and --bam read sk, the first 10000 pairs of
# fk: the same -K and so the same batches, 3 paired and 2 single-end, and every
# backed-up batch after the first still has to wait for the one before it.
head -n 40000 fk.r1.fq > sk.r1.fq
head -n 40000 fk.r2.fq > sk.r2.fq
slow_reader() {
    perl -e 'while (<STDIN>) { print; select(undef, undef, undef, 0.005) unless $. % 50 }'
}
so() { # <tag> <sink: file|stall> <env...> -- <mem args...>
    local tag=$1 sink=$2
    shift 2
    local envs=()
    while [[ $1 != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    if [[ $sink == stall ]]; then
        env BWA_MEM3_STREAM_STATS=1 "${envs[@]}" "$BWA_MEM3" mem -K "$K" "$@" 2> "so.$tag.err" \
            | slow_reader | grep -v '^@PG' > "so.$tag.sam" || fail "mem ($tag)"
    else
        env BWA_MEM3_STREAM_STATS=1 "${envs[@]}" "$BWA_MEM3" mem -K "$K" -o "so.$tag.out" "$@" 2> "so.$tag.err" \
            || fail "mem ($tag)"
        grep -v '^@PG' "so.$tag.out" > "so.$tag.sam" || fail "empty output ($tag)"
    fi
    [[ -s "so.$tag.sam" ]] || fail "empty output ($tag)"
}
early() { awk '/stream_output:/ { s += $3 } END { print s + 0 }' "so.$1.err"; }
sam_armed() { # Every completed cohort has exactly one stats line, with its read count.
    mawk '/read_chunk:/ {
             n = $0; sub(/.*nseq: /, "", n); acc += n + 0
             if ($0 !~ /cohort slice/) { if (acc > 0) expected[++nb] = acc; acc = 0 }
         }
         /stream_output:/ {
             actual[++ns] = $5
             if ($3 < 0 || $3 > $5) bad = 1
         }
         END {
             if (nb < 2 || ns != nb || bad) exit 1
             for (i = 1; i <= nb; i++) if (expected[i] != actual[i]) exit 1
         }' "so.$1.err" || fail "streaming $1: batches armed to stream do not match input cohorts"
}
set_in() { # <input: fk|sk> <end: pe|se>; sets in=(the fastqs)
    in=("$1.r1.fq")
    [[ $2 == se ]] || in+=("$1.r2.fq")
}
for end in pe se; do
    for fx in fk sk; do
        set_in "$fx" "$end"
        so "$end.$fx.off" file BWA_MEM3_STREAM_OUTPUT=0 -- -t 4 "$CHR22_FA" "${in[@]}"
        [[ $(grep -c 'stream_output:' "so.$end.$fx.off.err" || true) -eq 0 ]] \
            || fail "streaming $end: BWA_MEM3_STREAM_OUTPUT=0 still streamed"
    done
    set_in sk "$end"
    so "$end.t1" file BWA_MEM3_STREAM_OUTPUT=1 -- -t 1 "$CHR22_FA" "${in[@]}"
    cmp -s "so.$end.sk.off.sam" "so.$end.t1.sam" || fail "streaming $end: -t 1 differs from off"
    [[ $(early "$end.t1") -eq 0 ]] || fail "streaming $end: -t 1 wrote early; it has one pipeline thread"
    for t in 2 3 4; do
        for sink in file stall; do
            if [[ $sink == file ]]; then fx=fk; else fx=sk; fi
            set_in "$fx" "$end"
            tag="$end.t$t.$sink"
            so "$tag" "$sink" BWA_MEM3_STREAM_OUTPUT=1 -- -t "$t" "$CHR22_FA" "${in[@]}"
            if ! cmp -s "so.$end.$fx.off.sam" "so.$tag.sam"; then
                diff "so.$end.$fx.off.sam" "so.$tag.sam" | head -20 || true
                fail "streaming $tag differs from off"
            fi
            sam_armed "$tag"
        done
    done
done
# Single-end input with every cohort sliced: each slice is aligned and written
# as a batch of its own (its own read arena, through mem_process_seqs and the
# write step, which streams), so the output must equal the unsliced run's, and
# each slice read must have its own stream_output line with its read count
# (sam_armed sums slices into cohorts, which fits paired-end slices only).
se_slices_streamed() { # <tag>
    awk '/read_chunk:/ {
             n = $0; sub(/.*nseq: /, "", n); n += 0
             if (n > 0) expected[++nb] = n
         }
         /stream_output:/ {
             actual[++ns] = $5
             if ($3 < 0 || $3 > $5) bad = 1
         }
         END {
             if (nb < 2 || ns != nb || bad) exit 1
             for (i = 1; i <= nb; i++) if (expected[i] != actual[i]) exit 1
         }' "so.$1.err" || fail "streaming $1: not one stream_output line per single-end slice, with its read count"
}
for sink in file stall; do
    if [[ $sink == file ]]; then fx=fk; else fx=sk; fi
    tag="se.slice.$sink"
    so "$tag" "$sink" BWA_MEM3_COHORT_SLICE_ALL=1 -- -t 3 "$CHR22_FA" "$fx.r1.fq"
    grep -q 'slicing every' "so.$tag.err" || fail "streaming $tag: the cohorts were not sliced"
    [[ $(grep -c 'read_chunk: .*, slice: ' "so.$tag.err" || true) -gt 1 ]] \
        || fail "streaming $tag: fewer than two single-end slices were read"
    cmp -s "so.se.$fx.off.sam" "so.$tag.sam" || fail "streaming $tag (every single-end slice a batch) differs from off"
    se_slices_streamed "$tag"
done
for sink in file stall; do
    if [[ $sink == file ]]; then fx=fk; else fx=sk; fi
    tag="pe.slice.$sink"
    so "$tag" "$sink" BWA_MEM3_COHORT_SLICE_ALL=1 -- -t 3 "$CHR22_FA" "$fx.r1.fq" "$fx.r2.fq"
    grep -q 'slicing every' "so.$tag.err" || fail "streaming $tag: the cohorts were not sliced"
    cmp -s "so.pe.$fx.off.sam" "so.$tag.sam" || fail "streaming $tag (every cohort sliced) differs from off"
    sam_armed "$tag"
done
# Read-ahead bound (BWA_MEM3_READ_AHEAD): the read step runs one batch ahead of
# the process step for paired-end input and two for single-end; the variable
# sets either. Only when a read starts differs, so the output must be the
# same: each end with the setting that is not its default, over all of fk (8
# and 4 batches), at -t 3 and 4 (three pipeline threads, the only depth the
# bound changes), and paired with every cohort sliced. A value other than 1 or
# 2 is reported, naming the default it keeps. Output equality holds at any
# depth, so each run is at -v 4, which reports the depth in effect: the
# default (sk, unset), the override and the kept default must each be it.
ra_depth() { sed -n 's/^\[0000\] read_ahead: //p' "so.$1.err"; }
for end in pe se; do
    set_in fk "$end"
    other=2 dflt=1
    [[ $end == se ]] && other=1 dflt=2
    set_in sk "$end"
    so "$end.ra.def" file -- -v 4 -t 3 "$CHR22_FA" "${in[@]}"
    [[ $(ra_depth "$end.ra.def") == "$dflt" ]] \
        || fail "read-ahead $end: the default depth is '$(ra_depth "$end.ra.def")', expected $dflt"
    set_in fk "$end"
    for t in 3 4; do
        so "$end.ra.t$t" file BWA_MEM3_READ_AHEAD="$other" -- -v 4 -t "$t" "$CHR22_FA" "${in[@]}"
        cmp -s "so.$end.t$t.file.sam" "so.$end.ra.t$t.sam" \
            || fail "read-ahead $end -t $t: BWA_MEM3_READ_AHEAD=$other differs from the default"
        [[ $(grep -c 'BWA_MEM3_READ_AHEAD' "so.$end.ra.t$t.err" || true) -eq 0 ]] \
            || fail "read-ahead $end -t $t: BWA_MEM3_READ_AHEAD=$other was reported as invalid"
        [[ $(ra_depth "$end.ra.t$t") == "$other" ]] \
            || fail "read-ahead $end -t $t: BWA_MEM3_READ_AHEAD=$other ran at depth '$(ra_depth "$end.ra.t$t")'"
    done
done
so pe.ra.slice file BWA_MEM3_READ_AHEAD=2 BWA_MEM3_COHORT_SLICE_ALL=1 -- -v 4 -t 3 "$CHR22_FA" fk.r1.fq fk.r2.fq
cmp -s so.pe.slice.file.sam so.pe.ra.slice.sam \
    || fail "read-ahead (every cohort sliced): BWA_MEM3_READ_AHEAD=2 differs from the default"
grep -q 'slicing every' so.pe.ra.slice.err || fail "read-ahead (every cohort sliced): the cohorts were not sliced"
[[ $(ra_depth pe.ra.slice) == 2 ]] \
    || fail "read-ahead (every cohort sliced): BWA_MEM3_READ_AHEAD=2 ran at depth '$(ra_depth pe.ra.slice)'"
for v in 0 3 two; do
    so "pe.ra.bad" file BWA_MEM3_READ_AHEAD="$v" -- -v 4 -t 3 "$CHR22_FA" sk.r1.fq sk.r2.fq
    grep -q "WARNING: BWA_MEM3_READ_AHEAD='$v' is not 1 or 2; ignoring it and using 1" so.pe.ra.bad.err \
        || fail "read-ahead: BWA_MEM3_READ_AHEAD=$v was not reported on stderr (paired)"
    [[ $(ra_depth pe.ra.bad) == 1 ]] || fail "read-ahead: BWA_MEM3_READ_AHEAD=$v did not keep depth 1 (paired)"
done
so "se.ra.bad" file BWA_MEM3_READ_AHEAD=0 -- -v 4 -t 3 "$CHR22_FA" sk.r1.fq
grep -q "WARNING: BWA_MEM3_READ_AHEAD='0' is not 1 or 2; ignoring it and using 2" so.se.ra.bad.err \
    || fail "read-ahead: BWA_MEM3_READ_AHEAD=0 was not reported on stderr (single-end)"
[[ $(ra_depth se.ra.bad) == 2 ]] || fail "read-ahead: BWA_MEM3_READ_AHEAD=0 did not keep depth 2 (single-end)"
echo "PASS: BWA_MEM3_READ_AHEAD: the other setting == the default (paired, single-end, sliced cohorts); invalid values reported"
# Parallel BGZF decode (BWA_MEM3_BGZF_THREADS): the fast reader inflates BGZF
# blocks on worker threads and hands them out in file order. The output must
# equal the plain-text run's: all of fk written as BGZF in 20000-byte blocks
# (python3 writes it; the CI images have no bgzip), paired and single-end at
# -t 3 with 0 (the serial reader), 1 and 4 workers a file, and paired at -t 17,
# whose default gives each file a worker. Each leg runs at -v 4, which reports
# the workers each reader started, so a reader that stayed serial cannot pass
# for the parallel one. A value that is not digits only, from 0 to 64, is
# reported, naming the default it keeps: 0 at -t 3, and one a file at -t 17,
# where it starts those workers and the output is still the plain-text run's.
if command -v python3 > /dev/null 2>&1; then
    to_bgzf() { # <in> <out>
        python3 - "$1" "$2" << 'PY'
import struct, sys, zlib
src = open(sys.argv[1], "rb").read()
out = open(sys.argv[2], "wb")
def block(data):
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    cdata = c.compress(data) + c.flush()
    out.write(b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
              + struct.pack("<H", 18 + len(cdata) + 8 - 1) + cdata
              + struct.pack("<II", zlib.crc32(data) & 0xffffffff, len(data)))
for i in range(0, len(src), 20000):
    block(src[i:i + 20000])
block(b"")
PY
    }
    to_bgzf fk.r1.fq bk.r1.fq.gz
    to_bgzf fk.r2.fq bk.r2.fq.gz
    [[ $(gzip -dc bk.r1.fq.gz | cmp - fk.r1.fq && echo same) == same ]] || fail "BGZF fixture does not decode to fk"
    # The -v 4 report: "<n>" (one input) or "<n> and <n>" (two).
    bgzf_workers() { sed -n 's/^\[0000\] bgzf_threads: \(.*\) decode workers started$/\1/p' "so.$1.err"; }
    for end in pe se; do
        in=(bk.r1.fq.gz)
        [[ $end == se ]] || in+=(bk.r2.fq.gz)
        for n in 0 1 4; do
            so "$end.bgzf.n$n" file BWA_MEM3_BGZF_THREADS="$n" -- -v 4 -t 3 "$CHR22_FA" "${in[@]}"
            cmp -s "so.$end.t3.file.sam" "so.$end.bgzf.n$n.sam" \
                || fail "parallel BGZF $end: BWA_MEM3_BGZF_THREADS=$n differs from the plain-text run"
            want=$n
            [[ $end == se ]] || want="$n and $n"
            got=$(bgzf_workers "$end.bgzf.n$n")
            [[ $got == "$want" ]] \
                || fail "parallel BGZF $end: BWA_MEM3_BGZF_THREADS=$n started '$got' decode workers, expected '$want'"
        done
    done
    so pe.bgzf.t17 file -- -v 4 -t 17 "$CHR22_FA" bk.r1.fq.gz bk.r2.fq.gz
    cmp -s so.pe.t3.file.sam so.pe.bgzf.t17.sam || fail "parallel BGZF: -t 17 (default workers) differs from the plain-text run"
    got=$(bgzf_workers pe.bgzf.t17)
    [[ $got == "1 and 1" ]] || fail "parallel BGZF: -t 17 started '$got' decode workers, expected one a file"
    # An invalid value keeps the default for the -t given: 0 at -t 3, the same
    # as a value read as 0, and one worker a file at -t 17, which tells the
    # two apart. The warning names it, the workers started match it, and the
    # output is still the plain-text run's.
    bad_value() { # <-t> <default a file> <value>
        local t=$1 dflt=$2 v=$3
        so "pe.bgzf.bad" file BWA_MEM3_BGZF_THREADS="$v" -- -v 4 -t "$t" "$CHR22_FA" bk.r1.fq.gz bk.r2.fq.gz
        grep -q "WARNING: BWA_MEM3_BGZF_THREADS='$v' is not a number from 0 to 64; ignoring it and using $dflt" so.pe.bgzf.bad.err \
            || fail "parallel BGZF: BWA_MEM3_BGZF_THREADS=$v at -t $t was not reported with the default it keeps ($dflt)"
        got=$(bgzf_workers pe.bgzf.bad)
        [[ $got == "$dflt and $dflt" ]] \
            || fail "parallel BGZF: invalid value '$v' at -t $t started '$got' workers, expected $dflt and $dflt"
        cmp -s so.pe.t3.file.sam so.pe.bgzf.bad.sam \
            || fail "parallel BGZF: invalid value '$v' at -t $t differs from the plain-text run"
    }
    for v in -1 65 x +4 " 4" 4x; do bad_value 3 0 "$v"; done
    for v in 65 x; do bad_value 17 1 "$v"; done
    echo "PASS: parallel BGZF decode: 0, 1 and 4 workers and the -t 17 default == plain text (paired, single-end); invalid values reported, keeping the default (0 at -t 3, one a file at -t 17)"
else
    echo "SKIP: parallel BGZF decode checks (python3 is not on PATH)"
fi
# --bam=0 streams the LAST batch only (the one whose read hit end of input);
# earlier batches, every batch at --bam>=1 and every batch at -t 1 are
# written by the write step alone. The hard gate is the BAM file: streaming on
# must equal off byte for byte (same -o name, so @PG CL matches).
# BWA_MEM3_STREAM_STATS prints one line
# per batch armed to stream, so at --bam=0 there must be exactly one, for the
# last batch (its read count must be the last batch's). Whether that batch
# actually writes early is timing dependent (the previous batch's write must
# finish first), so it is reported, not required; a few attempts give it the
# chance, and every attempt is compared byte for byte.
bam_run() { # <lvl> <out> <K> <input prefix> <threads> [env...]
    local lvl=$1 out=$2 k=$3 fx=$4 t=$5
    shift 5
    env BWA_MEM3_STREAM_STATS=1 "$@" "$BWA_MEM3" mem -K "$k" -t "$t" --bam="$lvl" -o so.bam.cur \
        "$CHR22_FA" "$fx.r1.fq" "$fx.r2.fq" 2> "$out.err" || fail "mem (--bam=$lvl $out)"
    [[ -s so.bam.cur ]] || fail "empty output (--bam=$lvl $out)"
    mv so.bam.cur "$out"
}
stat_lines() { grep -c 'stream_output:' "$1.err" || true; }
# batches that read any reads (the untagged read_chunk lines, empty ones aside)
full_batches() { grep 'read_chunk:' "$1.err" | grep -v 'cohort slice' | grep -vc 'nseq: 0$' || true; }
# reads in the first batch (cohort), counted as last_batch_n counts the last
first_batch_n() {
    awk '/read_chunk:/ { n = $0; sub(/.*nseq: /, "", n); acc += n + 0
                         if ($0 !~ /cohort slice/) { if (acc > 0) { print acc; exit } acc = 0 } }' "$1.err"
}
# reads in the last batch (cohort): read_chunk lines tagged "(cohort slice)"
# accumulate into the cohort that the next untagged line completes
last_batch_n() {
    awk '/read_chunk:/ { n = $0; sub(/.*nseq: /, "", n); acc += n + 0
                         if ($0 !~ /cohort slice/) { if (acc > 0) last = acc; acc = 0 } }
         END { print last + 0 }' "$1.err"
}
bam0_leg() { # <tag> <K> <input prefix> [env...]: --bam=0 on == off, one stats line, for the last batch
    local tag=$1 k=$2 fx=$3
    shift 3
    bam_run 0 "so.$tag.off" "$k" "$fx" 4 BWA_MEM3_STREAM_OUTPUT=0 "$@"
    [[ $(stat_lines "so.$tag.off") -eq 0 ]] || fail "$tag: streamed with BWA_MEM3_STREAM_OUTPUT=0"
    local attempt line early=0
    for attempt in 1 2 3 4 5; do
        bam_run 0 "so.$tag.on" "$k" "$fx" 4 "$@"
        cmp -s "so.$tag.off" "so.$tag.on" || fail "$tag: --bam=0 streaming on differs from off (attempt $attempt)"
        [[ $(stat_lines "so.$tag.on") -eq 1 ]] \
            || fail "$tag: $(stat_lines "so.$tag.on") batches armed to stream at --bam=0, expected only the last"
        line=$(grep 'stream_output:' "so.$tag.on.err")
        [[ $(awk '{ print $5 }' <<< "$line") == "$(last_batch_n "so.$tag.on")" ]] \
            || fail "$tag: the batch armed to stream is not the last one ($line)"
        early=$(awk '{ print $3 }' <<< "$line")
        [[ $early -gt 0 ]] && break
    done
    echo "  $tag: last batch wrote $early reads early (attempt $attempt; informational)"
}
# Exact end of input: every batch is exactly full (fixed-length reads, -K a
# whole number of pairs that divides the input), so the last batch's read is
# not short and end of input only shows on the next, empty read. That batch is
# documented as not streamed; output must still match.
rl=$(awk 'NR % 4 == 2 { print length($0) }' sk.r1.fq sk.r2.fq | sort -u)
[[ $(wc -l <<< "$rl") -eq 1 ]] || fail "exact-boundary leg needs fixed-length reads (lengths: $(tr '\n' ' ' <<< "$rl"))"
npairs=$(($(wc -l < sk.r1.fq) / 4))
((npairs % 4 == 0)) || fail "exact-boundary leg needs a pair count divisible by 4 ($npairs)"
KX=$((npairs * 2 * rl / 4))
bam_run 0 so.bamx.off "$KX" sk 4 BWA_MEM3_STREAM_OUTPUT=0
bam_run 0 so.bamx.on "$KX" sk 4
[[ $(full_batches so.bamx.on) -eq 4 ]] \
    || fail "exact-boundary leg: expected 4 full batches at -K $KX"
cmp -s so.bamx.off so.bamx.on || fail "exact-boundary: --bam=0 streaming on differs from off"
[[ $(stat_lines so.bamx.on) -eq 0 ]] \
    || fail "exact-boundary: a batch was armed to stream; an exactly full last batch is documented as not streamed"
echo "  exact end of input (-K $KX, 4 full batches): not streamed, BAM identical"
bam0_leg bam0 "$K" sk
# Every cohort sliced: the last cohort is paired and emitted through
# mem_pair_and_emit_cohort rather than mem_process_seqs.
bam0_leg bam0.slice "$K" fk BWA_MEM3_COHORT_SLICE_ALL=1
grep -q 'slicing every' so.bam0.slice.on.err || fail "bam0.slice: the cohorts were not sliced"
# --bam=0 at -t 1 never streams: like SAM text at -t 1, it keeps its single
# pipeline thread, so even sk's last batch, which is short (end of input shows
# on that batch's own read), is not armed. Its own gate, separate from the SAM
# one above. The leg rests on that short last batch (an exactly full one is
# never armed at any -t, see the exact-boundary leg), so it is measured from
# the run: several batches, the last with fewer reads than the first.
bam_run 0 so.bam0t1.off "$K" sk 1 BWA_MEM3_STREAM_OUTPUT=0
bam_run 0 so.bam0t1.on "$K" sk 1
nb=$(full_batches so.bam0t1.on)
[[ $nb -ge 2 ]] || fail "--bam=0 -t 1: expected several batches at -K $K, got $nb"
first=$(first_batch_n so.bam0t1.on)
last=$(last_batch_n so.bam0t1.on)
[[ $last -gt 0 && $last -lt ${first:-0} ]] \
    || fail "--bam=0 -t 1: the last batch must be short for this leg to mean anything (first $first reads, last $last)"
cmp -s so.bam0t1.off so.bam0t1.on || fail "--bam=0 -t 1 streaming on differs from off"
[[ $(stat_lines so.bam0t1.on) -eq 0 ]] \
    || fail "--bam=0 -t 1: $(stat_lines so.bam0t1.on) batches armed to stream; -t 1 has one pipeline thread"
# Two header-only BAMs would also compare equal: the records must be the -t 1
# SAM run's (so.pe.t1.sam, same input, -K and -t), decoded.
if command -v samtools > /dev/null 2>&1; then
    grep -v '^@' so.pe.t1.sam > so.pe.t1.records || fail "--bam=0 -t 1: so.pe.t1.sam has no records"
    samtools view so.bam0t1.on > so.bam0t1.records || fail "--bam=0 -t 1: samtools view failed"
    cmp -s so.pe.t1.records so.bam0t1.records \
        || fail "--bam=0 -t 1: the BAM's records differ from the -t 1 SAM's"
    bam0t1_records="records match the SAM run's"
else
    bam0t1_records="SKIP: record comparison, samtools not installed"
fi
echo "  --bam=0 -t 1 ($nb batches, last $last of first $first reads): not streamed, BAM identical; $bam0t1_records"
# --bam=6 (compressed) never streams: the level gates it.
bam_run 6 so.bam6.off "$K" sk 4 BWA_MEM3_STREAM_OUTPUT=0
bam_run 6 so.bam6.on "$K" sk 4
cmp -s so.bam6.off so.bam6.on || fail "--bam=6 streaming on differs from off"
[[ $(stat_lines so.bam6.on) -eq 0 ]] || fail "--bam=6 was armed to stream (level 0 only)"
echo "PASS: output streaming on == off (paired and single-end, -t 1..4, file and slow pipe, sliced cohorts, --bam=0 last batch only and none at -t 1; $(early pe.t4.stall) paired reads written early at -t 4)"
