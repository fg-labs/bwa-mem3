#!/usr/bin/env bash
# Bismark XR/XG/XM tags against holodeck's golden BAM ("bismark-tags").
#
# Runs holodeck 0.3.0 (pinned in test/meth/holodeck/pixi.toml, the first
# release with methylation chemistry) to annotate the reference's CpGs at a 70%
# target methylation fraction, simulates paired-end EM-seq reads with a
# Bismark-tagged golden BAM, runs `bwa-mem3 mem --meth` on the simulated FASTQ,
# and stream-diffs the (qname, flag, XR, XG, XM) tuples on primary alignments.
# Expected divergence on a clean simulator + bwa-mem3 run is 0 records.
#
# This is not test/meth/test.sh's retired Layer 3 (bwameth byte equivalence);
# CI runs it through test/regression/meth_bismark_tags.sh.
#
# Requires pixi (holodeck and samtools both come from that environment through
# `pixi run --locked`, so the committed pixi.lock decides every version) and an
# awk. Skips if pixi is not on PATH.
#
# Env (both optional):
#   BWA_MEM3       the binary under test (default: bwa-mem3 at the repo root)
#   PIXI_MANIFEST  the pixi manifest holding holodeck and samtools
#                  (default: test/meth/holodeck/pixi.toml)
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
BWAMEM3="${BWA_MEM3:-$HERE/../../bwa-mem3}"
PIXI_MANIFEST="${PIXI_MANIFEST:-$HERE/holodeck/pixi.toml}"

if ! command -v pixi > /dev/null 2>&1; then
    echo "SKIP: bismark-tags: pixi not on PATH (needed for the pinned holodeck environment)"
    exit 0
fi
if [[ ! -x "$BWAMEM3" ]]; then
    echo "FAIL: bismark-tags: bwa-mem3 not built at $BWAMEM3 (run 'make' or 'make arm64' first)." >&2
    exit 2
fi
# Absolute, because the script cd's into test/meth below.
case "$BWAMEM3" in /*) ;; *) BWAMEM3="$PWD/$BWAMEM3" ;; esac
case "$PIXI_MANIFEST" in /*) ;; *) PIXI_MANIFEST="$PWD/$PIXI_MANIFEST" ;; esac

# Runs a command (holodeck or samtools) inside the pinned pixi environment.
# --locked: fail if pixi.lock is out of date with the manifest (e.g. pixi.toml
# was edited without re-running `pixi lock`), and never re-solve or rewrite the
# lock. (--frozen would instead install whatever the lock holds and ignore the
# manifest, so such an edit would be silently dropped.)
in_env() {
    pixi run --locked --manifest-path "$PIXI_MANIFEST" -- "$@"
}

# ref.fa is gitignored and is copied in from the bwa-meth checkout; see the
# "Copy bwa-meth fixtures into test/meth/" step in ci.yml. Without this check a
# missing ref.fa surfaced as a bare `exit 2` with no output, because the
# indexing step below sends both streams to /dev/null.
if [[ ! -f "$HERE/ref.fa" || ! -s "$HERE/ref.fa" ]]; then
    echo "FAIL: bismark-tags: fixture $HERE/ref.fa is missing, empty, or not a regular file." >&2
    echo "       It is gitignored. Copy it from a bwa-meth checkout:" >&2
    echo "         cp <bwa-meth>/example/ref.fa $HERE/" >&2
    exit 2
fi

cd "$HERE"

# Refresh the bwa-mem3 c2t index for the existing test fixture.
complete_index=1
for suffix in amb ann pac bwt.2bit.64 meth.amb meth.ann meth.pac meth.bwt.2bit.64; do
    [[ -s ref.fa.$suffix ]] || complete_index=0
done
if [[ $complete_index == 0 ]]; then
    "$BWAMEM3" index --meth --force ref.fa > index-meth.log 2>&1 || {
        cat index-meth.log >&2
        echo "FAIL: bismark-tags: methylation index repair failed" >&2
        exit 1
    }
fi

# Index the original ref.fa with samtools faidx (holodeck needs .fai).
[[ -f ref.fa.fai ]] || in_env samtools faidx ref.fa

# Everything this test generates goes into a private per-run directory. Fixed
# names under /tmp can be pre-created as symlinks by another local user, in
# which case the redirections below would follow them and clobber an unrelated
# file; they also stop two runs of this script from coexisting.
SCRATCH="$(mktemp -d)"
trap 'rm -rf "$SCRATCH"' EXIT
PREFIX="$SCRATCH/holodeck-bismark-tags"
METH_VCF="$SCRATCH/holodeck-meth.vcf.gz"

# Methylation state per CpG. Setting all three context rates equal turns off
# the island/shore/open-sea contrast, so every CpG gets the same 70% target
# fraction. holodeck's other defaults still apply: like-methylated CpGs come in
# spatially correlated runs (1000 bp correlation length) and 1% of methylated
# CpGs are hemimethylated, so sites are not independent 70% draws.
in_env holodeck methylate \
    -r ref.fa \
    -o "$METH_VCF" \
    --methylation-rate-island 0.7 \
    --methylation-rate-shore 0.7 \
    --methylation-rate-open-sea 0.7 \
    --seed 42 \
    > "$SCRATCH/holodeck-methylate.log" 2>&1 || {
    cat "$SCRATCH/holodeck-methylate.log" >&2
    echo "FAIL: bismark-tags: holodeck methylate failed" >&2
    exit 1
}

# --methylation-failure-rate 0: no whole-molecule conversion failures, so the
# reads carry only the per-cytosine 99% conversion this test was written for.
in_env holodeck simulate \
    -r ref.fa \
    -v "$METH_VCF" \
    -o "$PREFIX" \
    --methylation-mode em-seq \
    --methylation-conversion-rate 0.99 \
    --methylation-failure-rate 0 \
    --golden-bam \
    --simple-names \
    --seed 42 \
    -c 30 -l 150 -t 2 \
    > "$SCRATCH/holodeck-simulate.log" 2>&1 || {
    cat "$SCRATCH/holodeck-simulate.log" >&2
    echo "FAIL: bismark-tags: holodeck simulate failed" >&2
    exit 1
}

GOLDEN_BAM="${PREFIX}.golden.bam"
R1="${PREFIX}.r1.fastq.gz"
R2="${PREFIX}.r2.fastq.gz"

if [[ ! -s "$GOLDEN_BAM" || ! -s "$R1" || ! -s "$R2" ]]; then
    echo "FAIL: bismark-tags: holodeck did not produce expected outputs"
    # shellcheck disable=SC2012  # human-readable failure dump, not parsed
    ls -la "${PREFIX}".* 2>&1 | head -10
    exit 1
fi

# Run bwa-mem3 on the simulated FASTQs.
MINE_BAM="$SCRATCH/bismark-tags-mine.bam"
# --bam: samtools would autodetect --meth's default SAM text just fine, but this
# test compares against a BAM golden through `samtools sort -O bam`, so keep both
# sides in the same container.
"$BWAMEM3" mem --meth --bam -t 2 ref.fa "$R1" "$R2" 2> /dev/null > "$MINE_BAM"

# Sort both by qname so per-qname comparison is straightforward.
in_env samtools sort -n -@ 2 -O bam -o "${PREFIX}.golden.qsort.bam" "$GOLDEN_BAM"
in_env samtools sort -n -@ 2 -O bam -o "${PREFIX}.mine.qsort.bam" "$MINE_BAM"

# Extract (qname, flag, pos, cigar, XR, XG, XM) per primary record
# (flag & 0x904 == 0: mapped, not secondary, not supplementary). The pos+cigar
# pair lets us tell which records have identical alignments — bwa-mem3 may
# extend the alignment past where holodeck soft-clipped (or vice versa), and
# in those cases the XM strings will legitimately differ at the ends. We
# require XR/XG to match always, and XM to match exactly only on records
# with matching (pos, cigar).
extract_tags() {
    in_env samtools view "$1" \
        | awk -F '\t' '
            # Bitwise AND in POSIX awk (no built-in and(), no hex literals).
            # 0x904 == 2308 (unmapped|secondary|supplementary).
            # 0x40  == 64   (first segment / R1).
            function bit_any(a, mask,    rest, m, abit, mbit) {
                rest = a
                m = mask
                while (m > 0) {
                    abit = rest % 2
                    mbit = m % 2
                    if (abit == 1 && mbit == 1) return 1
                    rest = int(rest / 2)
                    m    = int(m / 2)
                }
                return 0
            }
            {
                if (bit_any($2, 2308)) next
                xr = ""; xg = ""; xm = ""
                for (i = 12; i <= NF; i++) {
                    if (substr($i, 1, 5) == "XR:Z:") xr = substr($i, 6)
                    if (substr($i, 1, 5) == "XG:Z:") xg = substr($i, 6)
                    if (substr($i, 1, 5) == "XM:Z:") xm = substr($i, 6)
                }
                is_r1 = bit_any($2, 64)
                printf "%s\t%d\t%s\t%s\t%s\t%s\t%s\n",
                       $1, is_r1, $4, $6, xr, xg, xm
            }
        ' \
        | sort -k1,1 -k2,2n
}

extract_tags "${PREFIX}.golden.qsort.bam" > "${PREFIX}.golden.tags"
extract_tags "${PREFIX}.mine.qsort.bam" > "${PREFIX}.mine.tags"

# Join on (qname, is_r1) and assert XR/XG always match, XM matches when
# (pos, cigar) match. Every golden line is a mapped primary record, so the
# golden count is the number of records a full comparison covers; golden keys
# with no bwa-mem3 primary (left unmapped, or only secondary/supplementary) and
# bwa-mem3 primaries with no golden key are both counted, so a loss on either
# side of the join is visible rather than silently dropped.
awk_check=$(awk -F '\t' '
    BEGIN {
        # Read golden into associative arrays keyed by qname\tis_r1.
        while ((getline line < "'"${PREFIX}.golden.tags"'") > 0) {
            split(line, f, "\t")
            key = f[1] "\t" f[2]
            if (!(key in g_pos)) n_golden++
            g_pos[key]   = f[3]
            g_cigar[key] = f[4]
            g_xr[key]    = f[5]
            g_xg[key]    = f[6]
            g_xm[key]    = f[7]
        }
        close("'"${PREFIX}.golden.tags"'")
    }
    {
        key = $1 "\t" $2
        if (!(key in g_pos)) { uniq_mine++; next }
        # A second bwa-mem3 primary for one key would count twice and could
        # paper over a missing one; count it as mine-only instead.
        if (key in seen) { uniq_mine++; next }
        seen[key] = 1
        n_total++
        if ($5 != g_xr[key]) { fail_xr++; if (fail_xr <= 3) print "XR diff " key " mine=" $5 " gold=" g_xr[key] }
        if ($6 != g_xg[key]) { fail_xg++; if (fail_xg <= 3) print "XG diff " key " mine=" $6 " gold=" g_xg[key] }
        if ($3 == g_pos[key] && $4 == g_cigar[key]) {
            n_aln_match++
            if ($7 == g_xm[key]) {
                n_xm_match++
            } else {
                if (fail_xm <= 3) {
                    print "XM diff (same aln) " key " pos=" $3 " cigar=" $4
                    print "  mine: " $7
                    print "  gold: " g_xm[key]
                }
                fail_xm++
            }
        } else {
            n_aln_diverge++
        }
        # Same length always.
        if (length($7) != length(g_xm[key])) fail_xmlen++
    }
    END {
        printf "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n",
               n_total+0, n_aln_match+0, n_xm_match+0,
               fail_xr+0, fail_xg+0, fail_xm+0, fail_xmlen+0, n_aln_diverge+0,
               n_golden+0, uniq_mine+0
    }
' "${PREFIX}.mine.tags" 2>&1) || {
    echo "$awk_check" >&2
    echo "FAIL: bismark-tags: the golden/bwa-mem3 join failed"
    exit 1
}

# Last line of awk_check is the tab-separated summary; everything before is diags.
SUMMARY=$(echo "$awk_check" | tail -1)
DIAGS=$(echo "$awk_check" | sed '$d')
read -r N_TOTAL N_ALN_MATCH N_XM_MATCH FAIL_XR FAIL_XG FAIL_XM FAIL_XMLEN N_ALN_DIVERGE N_GOLDEN N_MINE_ONLY <<< "$(echo "$SUMMARY" | tr '\t' ' ')"
N_GOLDEN_ONLY=$((N_GOLDEN - N_TOTAL))

echo "bismark-tags summary:"
echo "  golden primary records:       $N_GOLDEN"
echo "  records compared:             $N_TOTAL"
echo "  golden-only records:          $N_GOLDEN_ONLY"
echo "  bwa-mem3-only records:        $N_MINE_ONLY"
echo "  alignment match (pos+cigar):  $N_ALN_MATCH"
echo "  alignment diverged:           $N_ALN_DIVERGE"
echo "  XM match given matching aln:  $N_XM_MATCH / $N_ALN_MATCH"
echo "  XR mismatches:                $FAIL_XR"
echo "  XG mismatches:                $FAIL_XG"
echo "  XM mismatches (aln match):    $FAIL_XM"
echo "  XM length mismatches:         $FAIL_XMLEN"

# Coverage floors. Every mismatch counter reads 0 when little or nothing was
# compared (bwa-mem3 left most reads unmapped, or the golden BAM's read names
# no longer match the FASTQ's), so the tag checks below only mean something if
# most of the golden records were compared, and XM is checked only where the
# alignment matched. On holodeck 0.3.0 with seed 42 a correct bwa-mem3 compares
# 180000 of 180000 golden records and matches pos+CIGAR on 179648 (99.80%),
# with no bwa-mem3-only records (measured on macOS arm64, NEON, clang 21). Both
# floors are 99%, and bwa-mem3-only records may be at most 1% of the golden
# count, which leaves room for small, legitimate alignment changes while
# failing any broad loss. Integer arithmetic: bash has no floats.
MIN_PCT=99
if [[ "$N_GOLDEN" -eq 0 ]]; then
    echo "FAIL: bismark-tags: the golden BAM has no mapped primary records"
    exit 1
fi
if ((N_TOTAL * 100 < N_GOLDEN * MIN_PCT)); then
    echo "FAIL: bismark-tags: compared $N_TOTAL of $N_GOLDEN golden records ($N_GOLDEN_ONLY with no bwa-mem3 primary), below the ${MIN_PCT}% floor"
    exit 1
fi
if ((N_ALN_MATCH * 100 < N_TOTAL * MIN_PCT)); then
    echo "FAIL: bismark-tags: pos+CIGAR matched on $N_ALN_MATCH of $N_TOTAL compared records, below the ${MIN_PCT}% floor"
    exit 1
fi
if ((N_MINE_ONLY * 100 > N_GOLDEN * (100 - MIN_PCT))); then
    echo "FAIL: bismark-tags: $N_MINE_ONLY bwa-mem3 primaries have no golden record, above $((100 - MIN_PCT))% of $N_GOLDEN"
    exit 1
fi

if [[ "$FAIL_XR" -ne 0 || "$FAIL_XG" -ne 0 || "$FAIL_XMLEN" -ne 0 ]]; then
    echo "FAIL: bismark-tags: XR/XG/XM-length mismatches"
    echo "$DIAGS" | head -20
    exit 1
fi

if [[ "$FAIL_XM" -ne 0 ]]; then
    echo "FAIL: bismark-tags: XM diverges from holodeck golden on records with matching alignment"
    echo "$DIAGS" | head -20
    exit 1
fi

echo "PASS: bismark-tags: XR/XG/XM match holodeck's golden BAM (records=$N_TOTAL/$N_GOLDEN, aln-match=$N_ALN_MATCH, XM-match=$N_XM_MATCH)"
