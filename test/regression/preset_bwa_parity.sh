#!/usr/bin/env bash
# test/regression/preset_bwa_parity.sh
#
# Regression: `bwa-mem3 mem --compat=bwa-mem` reproduces a real bwa 0.7.19 run
# record for record under the options that set a non-zero `min_chain_weight`
# -- `-x pacbio`, `-x pbref`, `-x ont2d` and `-W 20` -- on long reads, and at
# `-W 20` also on paired short reads (fg-labs/bwa-mem3#375). `pbref` is an
# alias of `pacbio` in bwa 0.7.19 and in bwa-mem3 (both set the same options),
# so its arm only guards that the alias keeps parsing and stays one.
#
# Every other bwa comparison runs at the default `min_chain_weight = 0`, where
# `mem_chain_flt` never drops a chain, so none of them can reach the path
# fg-labs/bwa-mem3#310 was about: when the weight filter drops every chain of a
# read, bwa leaves the read unmapped and bwa-mem2 aligns it from the chain it
# just rejected. That divergence shipped because nothing compared these options
# against bwa. This script does, on the shape they are meant for.
#
# `min_chain_weight` has two readers in bwa: the weight filter in
# `mem_chain_flt`, and `mem_flt_chained_seeds`, which derives its seed-SW HSP
# threshold from it (bwamem.c:626) but returns early when that threshold's
# length exceeds 5% of the read. On long reads both run, so a change in bwa's
# long-read output between `-W 0` and `-W 20` does not show which one caused
# it. The reach guards below therefore prove the weight filter on reads short
# enough that `mem_flt_chained_seeds` returns early at every setting compared
# (the 35 bp reads, the 47 bp probes and the 2x150 pairs).
#
# Fixture, generated here from CHR22_FA and deterministic on every platform
# (the generator is a Park-Miller LCG in integer-exact awk arithmetic, not awk's
# rand(), whose sequence differs between awk implementations):
#   - an 8 Mb slice of chr22 (19,000,000-27,000,000, 0-based; no N run of 100 bp
#     or more, and it includes the LCR22 segmental duplications), indexed
#     separately by bwa and by bwa-mem3;
#   - 200 HiFi-length single-end reads, 10-20 kb, about half reverse-
#     complemented, with substitutions (0.4%/base) and 1-3 bp insertions and
#     deletions (0.2%/base each); every tenth joins two distant 5-10 kb pieces,
#     so supplementary records (and SA:Z) are compared too. HiFi only:
#     bwa-mem3 is not an ONT aligner, and a very long ONT read can exhaust the
#     extension buffers at any `-K` (#238);
#   - 40 exact 35 bp reads. Under `-x pacbio`/`pbref` (`-W 40`) no chain of a
#     35 bp read can reach the weight threshold, so each takes the
#     all-chains-dropped path of #310: bwa leaves it unmapped, a bwa-mem2-style
#     resurrection maps it. Without these the long reads alone would not reach
#     that path (500 real HiFi reads at `-x pacbio` never did);
#   - 40 47 bp probes: 19 exact bases, a mismatch, 13 exact, a mismatch, 13
#     exact. At the true locus the only seed is the 19-mer (the 13 bp runs are
#     below `-k 19`, `-k 17` and `-k 14`), so that chain weighs 19: it clears
#     `-W 0`, where its end-to-end alignment scores above the default `-T 30`
#     (37 at the default scoring, 43 at `-x ont2d`'s), and `-W 20` (and
#     `-x ont2d`'s 20) drops it. A probe whose 47 bases also match a paralog (the slice has
#     segmental duplications) can keep a heavier chain there, so the guard
#     below asks for half of them, not all.
# plus, for `-W 20` only, ~2.7k 150 bp holodeck pairs from the same slice, so
# the option is also compared on paired-end short reads.
#
# Both aligners run with `-K 1000000 -t 4`: the fixed batch size makes the
# per-batch work (and the paired-end insert-size estimate) independent of the
# thread count, and long reads need it -- without it a block of long reads can
# trip the extension buffers' int32 offset guard (#238).
#
# The comparison is the `--compat=bwa-mem` contract
# (docs/src/whats-different/equivalence.md): the whole SAM stream, header and
# records in output order, with only `@PG` removed from both sides (its `CL:`
# records each aligner's command line). No tag is excluded.
#
# Reach guards, so a pass cannot be vacuous. Each reads only bwa's output (the
# compared arms then require bwa-mem3 to match it), and each `-W 0` control is
# a bwa-only run that must itself emit one primary record per read:
#   - every compared arm emits exactly one primary record per read;
#   - in every compared long-read arm bwa maps at least 90% of the long reads
#     and splits at least 10 of the 20 chimeras into a supplementary record;
#   - #310 path: bwa leaves every 35 bp read unmapped under `-x pacbio` and
#     `-x pbref`, and maps them all at `-x pacbio -W 0`;
#   - weight filter at 20: at least half of the probes are mapped by bwa at the
#     `-W 0` control and left unmapped in the arm, for `-W 20` (control: the
#     default) and for `-x ont2d` (control: `-x ont2d -W 0`). At 47 bp
#     `mem_flt_chained_seeds` returns early at both settings, so only
#     `mem_chain_flt` can account for those reads;
#   - bwa's `-W 20` output on the pairs differs from its `-W 0` output. At
#     150 bp `mem_flt_chained_seeds` returns early at both settings too, so the
#     difference is the weight filter's.
# bwa's `-W 20` output on the long reads must also differ from its `-W 0`
# output, which shows that `-W 20` changed it -- through the weight filter, the
# HSP threshold or both; the probes, not this check, prove the filter.
#
# Inputs (env vars):
#   BWA_MEM3                 - path to the bwa-mem3 binary under test
#   CHR22_FA                 - hg38 chr22 FASTA (the CI chr22 fixture's)
#   PRESET_PARITY_WORK_DIR   - directory for fixture-private intermediates
#   PIXI_MANIFEST            - path to test/holodeck/pixi.toml, which pins
#                              bwa 0.7.19 (bioconda) next to holodeck
set -euo pipefail

# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 CHR22_FA PRESET_PARITY_WORK_DIR PIXI_MANIFEST; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done
if [[ ! -s $CHR22_FA ]]; then
    echo "FAIL: CHR22_FA ($CHR22_FA) is missing or empty" >&2
    exit 1
fi

work=$PRESET_PARITY_WORK_DIR
# Start from empty index directories: `bwa-mem3 index` refuses to overwrite an
# index left by an earlier run. Old SAMs go too, so no guard can read a stale one.
rm -rf "$work/bwa" "$work/mem3"
rm -f "$work"/*.sam "$work"/*.sam.cmp
mkdir -p "$work/bwa" "$work/mem3"

# --- The upstream: bwa 0.7.19 exactly, from the pinned pixi env. The version
# --- is checked so a different bwa (apt's 0.7.17 is on PATH in CI) can never be
# --- compared silently; 0.7.19 is the version --compat=bwa-mem targets.
bwa_bin=$(pixi run --frozen --manifest-path "$PIXI_MANIFEST" -- sh -c 'command -v bwa' || true)
if [[ -z $bwa_bin || ! -x $bwa_bin ]]; then
    echo "FAIL: no bwa in the pixi env at $PIXI_MANIFEST" >&2
    exit 1
fi
# bwa with no arguments prints its usage and exits 1.
bwa_version=$({ "$bwa_bin" 2>&1 || true; } | sed -n 's/^Version: //p' | head -1)
case $bwa_version in
    0.7.19 | 0.7.19-*) ;;
    *)
        echo "FAIL: $bwa_bin is bwa '$bwa_version', expected 0.7.19 (the --compat=bwa-mem target)" >&2
        exit 1
        ;;
esac
echo "upstream: $bwa_bin (bwa $bwa_version)"

# --- Reference slice: chr22 [19,000,000, 27,000,000), 0-based. ---
# Cut by `samtools faidx` (1-based, inclusive region) from the first sequence
# of CHR22_FA, with its index written into the work directory so CHR22_FA's
# own directory need not be writable.
slice_mb_start=19
slice_mb_len=8
slice_len=$((slice_mb_len * 1000000))
slice_name=chr22_19M_27M
seq_file="$work/slice.seq"
src_contig=$(sed -n '1s/^>\([^[:space:]]*\).*/\1/p' "$CHR22_FA")
src_region="$src_contig:$((slice_mb_start * 1000000 + 1))-$(((slice_mb_start + slice_mb_len) * 1000000))"
rm -f "$work/src.fa.fai"
if ! pixi run --frozen --manifest-path "$PIXI_MANIFEST" -- \
    samtools faidx --fai-idx "$work/src.fa.fai" "$CHR22_FA" "$src_region" > "$work/slice.faidx.fa" 2> "$work/slice.faidx.log"; then
    echo "FAIL: samtools faidx could not cut $src_region from $CHR22_FA (see $work/slice.faidx.log)" >&2
    exit 1
fi
grep -v '^>' "$work/slice.faidx.fa" | tr -d '\n' | tr 'acgtn' 'ACGTN' > "$seq_file"
rm -f "$work/slice.faidx.fa"
got_len=$(wc -c < "$seq_file" | tr -d ' ')
if [[ $got_len -ne $slice_len ]]; then
    echo "FAIL: chr22 slice is $got_len bp, expected $slice_len (is CHR22_FA hg38 chr22?)" >&2
    exit 1
fi
for side in bwa mem3; do
    {
        printf '>%s\n' "$slice_name"
        cat "$seq_file"
        printf '\n'
    } > "$work/$side/slice.fa"
done
if ! "$bwa_bin" index "$work/bwa/slice.fa" > "$work/bwa/index.log" 2>&1; then
    echo "FAIL: bwa index failed (see $work/bwa/index.log)" >&2
    exit 1
fi
if ! "$BWA_MEM3" index "$work/mem3/slice.fa" > "$work/mem3/index.log" 2>&1; then
    echo "FAIL: bwa-mem3 index failed (see $work/mem3/index.log)" >&2
    exit 1
fi

# --- Long reads: 200 HiFi-length reads, then 40 exact 35 bp reads, then 40
# --- 47 bp probes (see the header).
# The generator writes name, strand and forward-strand sequence, and the
# FASTQ writer below reverse-complements the "-" reads. Neither builds a long
# string by repeated concatenation (quadratic in some awks): a read is printed
# as the runs between its errors, and complemented one printed base at a time.
n_long=200
n_short=40
n_probe=40
awk -v n_long="$n_long" -v n_short="$n_short" -v n_probe="$n_probe" '
    function rnd() { seed = (seed * 16807) % 2147483647; return seed / 2147483647 }
    function rint(n) { return int(rnd() * n) }
    function rbases(n,    s, k) { s = ""; for (k = 0; k < n; k++) s = s substr("ACGT", rint(4) + 1, 1); return s }
    # other <b>: a random base other than b.
    function other(b,    c) { do { c = substr("ACGT", rint(4) + 1, 1) } while (c == b); return c }
    # draw <len>: a random N-free stretch of the slice; sets pos.
    function draw(len,    t) {
        do { pos = 1 + rint(L - len + 1); t = substr(ref, pos, len) } while (index(t, "N") > 0)
        return t
    }
    # emit <t>: print t with HiFi-like errors, as the runs between them.
    function emit(t,    len, run, i, u) {
        len = length(t)
        run = 1
        for (i = 1; i <= len; i++) {
            u = rnd()
            if (u >= 0.008) continue
            printf "%s", substr(t, run, i - run)
            if (u < 0.004) {           # substitution
                printf "%s", other(substr(t, i, 1))
                run = i + 1
            } else if (u < 0.006) {    # insertion of 1-3 bases before base i
                printf "%s", rbases(1 + rint(3))
                run = i
            } else {                   # deletion of 1-3 bases
                run = i + 1 + rint(3)
                i = run - 1
            }
        }
        if (run <= len) printf "%s", substr(t, run)
        printf "\n"
    }
    BEGIN { seed = 375 }
    {
        ref = $0
        L = length(ref)
        for (r = 0; r < n_long; r++) {
            # Every tenth read is a chimera of two distant 5-10 kb pieces, so
            # the supplementary-alignment path is compared too.
            if (r % 10 == 9) {
                t = draw(5000 + rint(5001))
                p1 = pos
                t = t draw(5000 + rint(5001))
                name = sprintf("long%03d_%d_%d_chimera", r, p1, pos)
            } else {
                t = draw(10000 + rint(10001))
                name = sprintf("long%03d_%d", r, pos)
            }
            printf "%s\t%s\t", name, (rint(2) ? "-" : "+")
            emit(t)
        }
        for (r = 0; r < n_short; r++) {
            t = draw(35)
            printf "short%02d_%d\t%s\t%s\n", r, pos, (rint(2) ? "-" : "+"), t
        }
        # 19 exact, mismatch, 13 exact, mismatch, 13 exact: one 19-mer seed.
        for (r = 0; r < n_probe; r++) {
            t = draw(47)
            t = substr(t, 1, 19) other(substr(t, 20, 1)) substr(t, 21, 13) other(substr(t, 34, 1)) substr(t, 35, 13)
            printf "probe%02d_%d\t%s\t%s\n", r, pos, (rint(2) ? "-" : "+"), t
        }
    }
' "$seq_file" > "$work/reads.tsv"
awk -F'\t' '
    BEGIN { comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A" }
    {
        printf "@%s\n", $1
        if ($2 == "-") {
            for (i = length($3); i >= 1; i--) printf "%s", comp[substr($3, i, 1)]
            printf "\n"
        } else
            printf "%s\n", $3
        q = $3
        gsub(/./, "I", q)
        printf "+\n%s\n", q
    }
' "$work/reads.tsv" > "$work/long.fq"
# Every compared single-end arm aligns long.fq. The bwa-only preset controls
# align ctl.fq, its 35 bp reads and probes alone: bwa aligns single-end reads
# independently of each other, so a read gets the same records in either file.
awk 'NR % 4 == 1 { keep = (index($0, "@short") == 1 || index($0, "@probe") == 1) } keep' \
    "$work/long.fq" > "$work/ctl.fq"
n_reads=$(($(wc -l < "$work/long.fq") / 4))
n_ctl=$(($(wc -l < "$work/ctl.fq") / 4))
if [[ $n_reads -ne $((n_long + n_short + n_probe)) || $n_ctl -ne $((n_short + n_probe)) ]]; then
    echo "FAIL: generated $n_reads reads ($n_ctl short), expected $((n_long + n_short + n_probe)) ($((n_short + n_probe)) short)" >&2
    exit 1
fi
echo "fixture: $n_long reads of 10-20 kb (every tenth a chimera) + $n_short exact 35 bp reads + $n_probe 47 bp probes from $slice_name"

# --- Paired short reads for the -W arm (holodeck, from the same slice). ---
samtools_ref="$work/mem3/slice.fa"
pe1="$work/pe.r1.fastq.gz"
pe2="$work/pe.r2.fastq.gz"
rm -f "$pe1" "$pe2"
if ! pixi run --frozen --manifest-path "$PIXI_MANIFEST" -- samtools faidx "$samtools_ref" > "$work/holodeck.log" 2>&1 \
    || ! pixi run --frozen --manifest-path "$PIXI_MANIFEST" -- \
        holodeck simulate \
        -r "$samtools_ref" \
        -o "$work/pe" \
        --coverage 0.1 \
        --read-length 150 \
        --seed 375 \
        --simple-names \
        --min-error-rate 0.001 --max-error-rate 0.01 >> "$work/holodeck.log" 2>&1; then
    echo "FAIL: samtools faidx or holodeck simulate failed (see $work/holodeck.log)" >&2
    exit 1
fi
if [[ ! -s $pe1 || ! -s $pe2 ]]; then
    echo "FAIL: holodeck produced no paired reads (see $work/holodeck.log)" >&2
    exit 1
fi
n_pairs=$(($(gzip -dc "$pe1" | wc -l) / 4))
echo "fixture: $n_pairs holodeck 2x150 pairs from $slice_name"

# primary_count <sam>: records with neither 0x100 nor 0x800 set. The bits are
# tested by arithmetic: `and()` is a gawk builtin, absent from BSD awk.
primary_count() {
    awk -F'\t' '!/^@/ && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0' "$1" | wc -l | tr -d ' '
}

# mapped_primary <sam> <name-prefix>: primary records of reads whose name starts
# with the prefix and that are mapped (0x4 clear).
mapped_primary() {
    awk -F'\t' -v p="$2" '!/^@/ && index($1, p) == 1 && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 && int($2 / 4) % 2 == 0' "$1" \
        | wc -l | tr -d ' '
}

# need_sam <sam>...: each file a guard reads must exist and be non-empty, so a
# label typo or a lost run is a FAIL rather than a silently passing comparison.
need_sam() {
    local f
    for f in "$@"; do
        if [[ ! -s $f ]]; then
            echo "FAIL: internal -- $f is missing or empty" >&2
            exit 1
        fi
    done
}

# run_bwa <label> <expected-primaries> <reads...> -- <options...>: align with
# bwa into $work/<label>.bwa.sam, require one primary record per read, and
# write the @PG-stripped copy <label>.bwa.sam.cmp. A nonzero exit is a FAIL
# here rather than an empty SAM that the counts below would misread.
run_bwa() {
    local label=$1 expect=$2
    shift 2
    local reads=()
    while [[ $1 != -- ]]; do
        reads+=("$1")
        shift
    done
    shift
    local b="$work/$label.bwa.sam" got
    if ! "$bwa_bin" mem -K 1000000 -t 4 "$@" "$work/bwa/slice.fa" "${reads[@]}" > "$b" 2> "$work/$label.bwa.log"; then
        echo "FAIL: $label -- bwa mem exited nonzero (see $work/$label.bwa.log)" >&2
        exit 1
    fi
    got=$(primary_count "$b")
    if [[ $got -ne $expect ]]; then
        echo "FAIL: $label -- $b has $got primary records, expected $expect (one per read)" >&2
        exit 1
    fi
    grep -v '^@PG' "$b" > "$b.cmp"
}

# run_pair <label> <expected-primaries> <reads...> -- <options...>: run_bwa,
# then bwa-mem3 under --compat=bwa-mem with the same options and the same
# checks, and compare the two @PG-stripped SAM streams.
fail=0
run_pair() {
    local label=$1 expect=$2
    shift 2
    run_bwa "$label" "$expect" "$@"
    local reads=()
    while [[ $1 != -- ]]; do
        reads+=("$1")
        shift
    done
    shift
    local b="$work/$label.bwa.sam" m="$work/$label.mem3.sam" got
    if ! "$BWA_MEM3" mem --compat=bwa-mem -K 1000000 -t 4 "$@" "$work/mem3/slice.fa" "${reads[@]}" > "$m" 2> "$work/$label.mem3.log"; then
        echo "FAIL: $label -- bwa-mem3 mem exited nonzero (see $work/$label.mem3.log)" >&2
        exit 1
    fi
    got=$(primary_count "$m")
    if [[ $got -ne $expect ]]; then
        echo "FAIL: $label -- $m has $got primary records, expected $expect (one per read)" >&2
        exit 1
    fi
    grep -v '^@PG' "$m" > "$m.cmp"
    local nrec
    nrec=$(grep -cv '^@' "$b.cmp" || true)
    if cmp -s "$b.cmp" "$m.cmp"; then
        echo "  $label: identical ($nrec records)"
    else
        local nd
        nd=$(diff "$b.cmp" "$m.cmp" | grep -c '^[<>]' || true)
        # `|| true`: diff exits 1 on a difference and head can close the pipe
        # early, and under pipefail either would end the script before the
        # remaining arms are compared.
        {
            echo "FAIL: $label -- --compat=bwa-mem differs from bwa $bwa_version ($nd differing lines of $nrec records); first 20 diff lines:"
            diff "$b.cmp" "$m.cmp" | cut -c1-300 | head -20 || true
        } >&2
        fail=1
    fi
}

# require_long_mapped <label>: bwa must place at least 90% of the long reads,
# and split at least half of the 20 chimeras (distinct chimera names with a
# supplementary record).
require_long_mapped() {
    local sam="$work/$1.bwa.sam" got split
    need_sam "$sam"
    got=$(mapped_primary "$sam" long)
    if [[ $((got * 10)) -lt $((n_long * 9)) ]]; then
        echo "FAIL: $1 -- bwa mapped $got/$n_long long reads (expected at least 90%)" >&2
        exit 1
    fi
    split=$(awk -F'\t' '!/^@/ && int($2 / 2048) % 2 == 1 && $1 ~ /_chimera$/ && !seen[$1]++' "$sam" | wc -l | tr -d ' ')
    if [[ $split -lt $((n_long / 20)) ]]; then
        echo "FAIL: $1 -- bwa split $split of the $((n_long / 10)) chimeras into a supplementary record (expected at least $((n_long / 20)))" >&2
        exit 1
    fi
}

# require_filter_drops <arm> <control>: at least half of the probes must be
# mapped (primary) in bwa's <control> run and unmapped in its <arm> run. At
# 47 bp `mem_flt_chained_seeds` returns early under both, so a read that the
# control maps and the arm does not lost its alignment in `mem_chain_flt`.
require_filter_drops() {
    local arm="$work/$1.bwa.sam" ctl="$work/$2.bwa.sam" n
    need_sam "$arm" "$ctl"
    n=$(awk -F'\t' '
        FNR == 1 { f++ }
        /^@/ || index($1, "probe") != 1 || int($2 / 256) % 2 == 1 || int($2 / 2048) % 2 == 1 { next }
        f == 1 && int($2 / 4) % 2 == 0 { mapped[$1] = 1 }
        f == 2 && int($2 / 4) % 2 == 1 && ($1 in mapped) { n++ }
        END { print n + 0 }
    ' "$ctl" "$arm")
    if [[ $((n * 2)) -lt $n_probe ]]; then
        echo "FAIL: weight-filter reach guard -- only $n/$n_probe probes are mapped by bwa at $2 and unmapped at $1 (expected at least half)" >&2
        exit 1
    fi
    echo "  $1: the weight filter unmapped $n/$n_probe probes that $2 maps"
}

# require_differs <arm> <control> <what>: bwa's @PG-stripped <arm> output must
# differ from its <control> output.
require_differs() {
    need_sam "$work/$1.bwa.sam.cmp" "$work/$2.bwa.sam.cmp"
    if cmp -s "$work/$1.bwa.sam.cmp" "$work/$2.bwa.sam.cmp"; then
        echo "FAIL: reach guard -- bwa's $1 output equals its $2 output, so $3" >&2
        exit 1
    fi
}

echo "comparing bwa-mem3 mem --compat=bwa-mem with bwa $bwa_version (-K 1000000 -t 4):"
for preset in pacbio pbref ont2d; do
    run_pair "x-$preset" "$n_reads" "$work/long.fq" -- -x "$preset"
    require_long_mapped "x-$preset"
done
run_pair W20-long "$n_reads" "$work/long.fq" -- -W 20
require_long_mapped W20-long
run_pair W20-pe $((2 * n_pairs)) "$pe1" "$pe2" -- -W 20

# --- The -W 0 controls: bwa only, each required to emit one primary record
# --- per read. The default is -W 0, but it is passed so the label is the truth.
echo "bwa-only -W 0 controls for the reach guards:"
run_bwa x-pacbio-W0 "$n_ctl" "$work/ctl.fq" -- -x pacbio -W 0
run_bwa x-ont2d-W0 "$n_ctl" "$work/ctl.fq" -- -x ont2d -W 0
run_bwa W0-long "$n_reads" "$work/long.fq" -- -W 0
run_bwa W0-pe $((2 * n_pairs)) "$pe1" "$pe2" -- -W 0

# --- #310 reach guard: under -W 40 (pacbio, pbref) bwa drops every chain of
# --- every 35 bp read, so all of them are unmapped; at -W 0 they all map.
need_sam "$work/x-pacbio-W0.bwa.sam"
w0=$(mapped_primary "$work/x-pacbio-W0.bwa.sam" short)
if [[ $w0 -ne $n_short ]]; then
    echo "FAIL: #310 reach guard -- bwa mapped $w0/$n_short 35 bp reads at -x pacbio -W 0 (expected all)" >&2
    exit 1
fi
for preset in pacbio pbref; do
    got=$(mapped_primary "$work/x-$preset.bwa.sam" short)
    if [[ $got -ne 0 ]]; then
        echo "FAIL: #310 reach guard -- bwa mapped $got/$n_short 35 bp reads at -x $preset (expected 0)" >&2
        exit 1
    fi
done
echo "  x-pacbio, x-pbref: all $n_short 35 bp reads unmapped (mapped at -x pacbio -W 0)"

# --- Weight filter at 20: the probes, single-end (-W 20 and -x ont2d), and
# --- the pairs, where at 150 bp `mem_flt_chained_seeds` also returns early at
# --- both -W 0 and -W 20, so any difference is the weight filter's.
require_filter_drops W20-long W0-long
require_filter_drops x-ont2d x-ont2d-W0
require_differs W20-pe W0-pe "the weight filter dropped no chain of the pairs"
echo "  W20-pe: bwa's output differs from -W 0"
# Not a proof of the filter (the HSP threshold also moves on long reads): it
# only shows the long-read -W 20 arm did not compare default-path output.
require_differs W20-long W0-long "-W 20 changed nothing in the long-read arm"
echo "  W20-long: bwa's output differs from -W 0"

if [[ $fail -ne 0 ]]; then
    echo "FAIL: --compat=bwa-mem differs from bwa $bwa_version in at least one arm (above)" >&2
    exit 1
fi
echo "PASS: --compat=bwa-mem == bwa $bwa_version at -x pacbio, -x pbref (an alias of pacbio), -x ont2d and -W 20 ($n_long 10-20 kb reads + $n_short 35 bp reads + $n_probe 47 bp probes; -W 20 also on $n_pairs 2x150 pairs), @PG excluded; all $n_short 35 bp reads took the all-chains-dropped path (#310) under -x pacbio and -x pbref, the weight filter at 20 unmapped probes under -W 20 and -x ont2d, and changed bwa's -W 20 output on the pairs"
