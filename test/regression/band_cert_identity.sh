#!/usr/bin/env bash
# test/regression/band_cert_identity.sh
#
# Regression: the certified adaptive extension band (on by default) must be
# byte-identical to the full-width extension ladder, and `--no-band-cert` must
# select that full-width ladder as an escape hatch / A-B handle.
#
# The default seed-extension path scores each pair at a narrow probe band first
# and finalizes only the pairs it can PROVE are already optimal there (a per-pair
# certificate plus a clip-decision guard); every other pair falls through to the
# exact full-width ceiling ladder. The claim is that this changes no emitted
# field. `--no-band-cert` disables the probe entirely and runs the full-width
# ladder for every pair, so:
#
#   md5(default)  ==  md5(--no-band-cert)
#
# on the same inputs -- byte-for-byte, @PG excluded (its CL: records the argv,
# which differs between the two runs). If the certificate ever certifies a pair
# whose wider-band result would differ (a wrong `d_max`, a flipped clip decision,
# a polluted retry-ladder `prev`), the two streams diverge and this fails.
#
# This is the flag-isolation + contract smoke test. band_cert's effect on the
# emitted record is subtle -- the final CIGAR/POS is recomputed by mem_reg2aln,
# which re-aligns with its own band, so on simple phix reads a narrow-vs-full-width
# extension difference is largely masked. The load-bearing byte-identity gate for
# band_cert on real reads is therefore (a) the whole-genome md5 reported in the PR
# and (b) chr22_parity.sh, which runs the DEFAULT path (band_cert on) against the
# bwa golden on ~50k real chr22 PE reads on every CI row -- a band_cert regression
# that moved a real read would fail it. This script pins the toggle, the flag
# wiring, and the parameter-envelope gate that those real-read gates do not isolate.
# The whole-aligner ~3% throughput win is a separate benchmark, not asserted here.
#
# Fixture (deterministic, no PRNG): PE reads sliced directly from the committed
# phix.fa -- the same construction compat_byte_identical.sh uses, so the FASTQ is
# byte-identical across awk implementations. read1 is a forward window; read2 is
# the reverse complement of a downstream window, so every pair aligns
# concordantly and drives both the extend and the clip-to-query-end finalize
# branches the certificate has to keep invariant.
#
# Inputs (env vars):
#   BWA_MEM3          — path to the bwa-mem3 binary under test
#   BAND_CERT_PHIX_FA — path to test/fixtures/phix.fa (the reference source)
#   BAND_CERT_WORK_DIR — directory for fixture-private intermediates
#   BAND_CERT_ROUTING_REQUIRED — optional; when non-empty, a small-bucket floor leg whose
#                      routing this fixture cannot reach at the host's lane count (x86: 32 or 64
#                      8-bit lanes) FAILs instead of reporting SKIP:. Set where the fixture reaches
#                      every leg (16 lanes: NEON).

set -euo pipefail
# The knobs this script sets per run; an exported value must not leak into the runs
# that leave them at their defaults (the default-floor leg checks the default of 4).
unset BWA3_PROBE_RUNG_MIN_GROUPS BWA3_PROBE_RUNG_LANE_BAND BWA3_BSW16_PROBE_MAXLEN \
    BWA3_PROBE_RUNG_STATS BWA3_BAND_CERT_TRACE
# One block of reads per align item on every host: the small-bucket routing legs expect
# bucket sizes from this fixture that a host's wider pooling default would change.
export BWA3_XBATCH_EXT=1
# shellcheck source=test/framework/dna.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/dna.sh"
# Any command that fails unexpectedly (index/aligner/diff/conversion) exits via
# set -e; surface it as a FAIL: record with the failing line and status rather
# than dying silently.
# shellcheck disable=SC2154  # rc is assigned by `rc=$?` at the start of the trap body
trap 'rc=$?; echo "FAIL: unexpected command failure at line $LINENO (exit $rc)" >&2; exit "$rc"' ERR

# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 BAND_CERT_PHIX_FA BAND_CERT_WORK_DIR; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done

mkdir -p "$BAND_CERT_WORK_DIR"

ref="$BAND_CERT_WORK_DIR/phix.fa"
cp "$BAND_CERT_PHIX_FA" "$ref"

# --- Build the PE FASTQs by slicing phix (deterministic, no PRNG). ---
seq="$(grep -v '^>' "$ref" | tr -d '\n' | tr 'acgt' 'ACGT')"
r1="$BAND_CERT_WORK_DIR/r1.fq"
r2="$BAND_CERT_WORK_DIR/r2.fq"
: > "$r1"
: > "$r2"
L=120 # read length
G=300 # inner gap between the two windows (fragment ~ G+L)
n_pairs=0
for off in 200 900 1600 2300 3000 3700; do
    s1="${seq:$off:$L}"
    s2fwd="${seq:$((off + G)):$L}"
    s2="$(dna_revcomp "$s2fwd")"
    [ "${#s1}" -eq "$L" ] && [ "${#s2}" -eq "$L" ] || continue
    q="$(printf 'I%.0s' $(seq 1 "$L"))"
    printf '@pair%d/1\n%s\n+\n%s\n' "$n_pairs" "$s1" "$q" >> "$r1"
    printf '@pair%d/2\n%s\n+\n%s\n' "$n_pairs" "$s2" "$q" >> "$r2"
    n_pairs=$((n_pairs + 1))
done

if [ "$n_pairs" -lt 3 ]; then
    echo "FAIL: fixture built only $n_pairs pairs (phix slicing regression?)" >&2
    exit 1
fi

# --- Deletion-bearing pairs so the certificate is genuinely EXERCISED. ---
# The exact-match pairs above never need a band wider than the probe (w0=20), so
# their optimal alignment is trivially certifiable and a broken certificate that
# certified everything would still match. These pairs carry a DEL-bp deletion
# (DEL > w0): read1 = ref[off..off+L1] + ref[off+L1+DEL .. off+L1+DEL+L2], so its
# optimal alignment is L1 M / DEL D / L2 M and REQUIRES a band >= DEL to find. At
# the narrow probe the deletion is unreachable, so a correct certificate declines
# the pair (falls through to the exact full-width ladder); a certificate that
# wrongly certified it narrow would emit the band-truncated (clipped) alignment
# instead -- a different CIGAR/POS -- and the default-vs-full-width diff below
# would then FAIL. So these pairs are what makes this regression able to fail.
DEL=24 # > w0 (ADAPTIVE_BAND_START = 20)
L1=55
L2=55
n_del=0
for off in 500 1500 2500 3500; do
    d1="${seq:$off:$L1}${seq:$((off + L1 + DEL)):$L2}"
    d2fwd="${seq:$((off + 700)):120}"
    d2="$(dna_revcomp "$d2fwd")"
    [ "${#d1}" -eq "$((L1 + L2))" ] && [ "${#d2}" -eq 120 ] || continue
    q1="$(printf 'I%.0s' $(seq 1 "$((L1 + L2))"))"
    q2="$(printf 'I%.0s' $(seq 1 120))"
    printf '@del%d/1\n%s\n+\n%s\n' "$n_del" "$d1" "$q1" >> "$r1"
    printf '@del%d/2\n%s\n+\n%s\n' "$n_del" "$d2" "$q2" >> "$r2"
    n_del=$((n_del + 1))
done
if [ "$n_del" -lt 2 ]; then
    echo "FAIL: built only $n_del deletion pairs (phix too short?) — test would be vacuous" >&2
    exit 1
fi

# --- Mismatch-bearing pairs so the certified probe rung itself runs. ---
# Neither kind of pair above reaches the rung: the exact pairs need no extension
# and the DEL=24 pairs need a band wider than its widest ceiling, so the rung sees
# no eligible pair. These pairs carry k = 1..6 substitutions spaced SUB_STEP bp
# apart from each end of each read (k cycles independently per read), so both
# extensions run through a few mismatches and get a proven-narrow band; one read1
# in five also carries a 2 bp deletion and another one in five a 1 bp insertion.
# Positions are arithmetic and built with bash string operations only (no PRNG,
# no awk, no per-base subprocess). read2 is sliced from the reverse complement
# of the whole reference, computed once.
#
# The capped-parameter cases below use BWA3_PROBE_RUNG_STATS to assert that these
# pairs execute the rung and that each bucket's partial lane group is carried to
# the next ceiling, stopping at cap 20. Output parity alone cannot detect a
# bypassed rung or changed bucket routing: mem_reg2aln re-aligns and can mask
# extension differences on these short reads.
rcseq="$(printf '%s' "$seq" | rev | tr 'ACGT' 'TGCA')"
N="${#seq}"
SUB_STEP=7
flip_at() { # <pos>: substitute the base at <pos> of $mm (A->C->G->T->A)
    local c="${mm:$1:1}"
    case "$c" in
        A) c=C ;;
        C) c=G ;;
        G) c=T ;;
        *) c=A ;;
    esac
    mm="${mm:0:$1}${c}${mm:$1+1}"
}
mutate_ends() { # <k>: k substitutions SUB_STEP bp apart from each end of $mm
    local i
    for ((i = 0; i < $1; i++)); do
        flip_at $((i * SUB_STEP + 1))
        flip_at $((${#mm} - 2 - i * SUB_STEP))
    done
}
N_MM=512
span=$((N - G - 2 * L - 8))
q="$(printf 'I%.0s' $(seq 1 "$L"))"
n_mm=0
for ((j = 0; j < N_MM; j++)); do
    off=$(((j * 37) % span))
    case $((j % 5)) in
        0) mm="${seq:off:20}${seq:off+22:L-20}" ;;  # 2 bp deletion after base 20
        2) mm="${seq:off:95}A${seq:off+95:L-96}" ;; # 1 bp insertion after base 95
        *) mm="${seq:off:L}" ;;
    esac
    mutate_ends $((j % 6 + 1))
    m1="$mm"
    p2=$((off + G))
    mm="${rcseq:N-p2-L:L}"
    mutate_ends $(((j / 6) % 6 + 1))
    m2="$mm"
    [ "${#m1}" -eq "$L" ] && [ "${#m2}" -eq "$L" ] || continue
    printf '@mm%d/1\n%s\n+\n%s\n' "$n_mm" "$m1" "$q" >> "$r1"
    printf '@mm%d/2\n%s\n+\n%s\n' "$n_mm" "$m2" "$q" >> "$r2"
    n_mm=$((n_mm + 1))
done
if [ "$n_mm" -ne "$N_MM" ]; then
    echo "FAIL: built only $n_mm of $N_MM mismatch-bearing pairs (phix slicing regression?)" >&2
    exit 1
fi

# --- Long pairs: extensions longer than 128 bases. ---
# The pairs above are at most 120 bp, so no extension is longer than 128 bases and
# the certified probe rung never sees a probe band set past FP_TIGHT_MAX (128).
# These N_LONG pairs have a 271-299 bp read1 with two or three substituted bases,
# so the ungapped fast path declines their extensions longer than 128 bases.
#
# In two read1s of five the substitutions split off a 110-129 bp exact end: a
# seed at the left end (i % 5 == 3) or the right end (i % 5 == 4). That seed is
# the read's longest, so it is extended and kept, and its 142-189 bp extension
# through the other end's three substitutions reaches the rung with a probe band:
# a right extension for the left-end seeds, a left extension for the right-end
# ones. Three, not two: the fast path also certifies an ungapped HIT with one
# mismatch past its threshold (UngappedX2; two mismatches at default scoring),
# which would commit these extensions before the rung. The shorter seeds between
# the substitutions lie on its diagonal and inside its alignment, so the staged
# extension holds them back and Pass 3 purges them without their being extended.
# Long probe-band extensions must come from a seed that is kept: a held-back seed
# Pass 3 purges before its read pauses is never extended.
#
# The other three read1s of five carry a 6 bp deletion and two substitutions
# near the ends. Their long extension gets probe band 0 (no band within -w is
# proven), so it skips the rung and only the ladder scores it. The seeds on the
# two sides of the deletion lie on different diagonals and are both extended and
# kept, but only one region reaches the SAM: these pairs supply most of the
# finalized regions absent from the SAM that the check further down counts.
# Both runs set BWA3_EXT_WIDE_MINLEN above every read length: these 271-299 bp
# read1s are longer than its default (151), and the wider hold-back would hold
# back the seed past the deletion, which Pass 3 then purges unextended (25 absent
# regions instead of 217). The A/B under test is band_cert on vs off; which
# seeds the staged extension holds back is pinned by staged_ext_byte_identity.sh.
# The committed trace check below observes the stored band at the real selector
# and compares each finalized score/truesc/qb/rb/qe/re/w with the full-width ladder
# before mem_reg2aln can mask a difference. All of these long extensions land in the
# 16-bit tier; long extensions in the 8-bit tier are covered by end-to-end runs.
N_LONG=320
n_long=0
for ((i = 0; i < N_LONG; i++)); do
    LL=$((271 + (i * 7) % 29))
    off=$(((i * 41) % (${#seq} - LL - 520)))
    w="${seq:$off:$((LL + 6))}"
    if [ $((i % 5)) -lt 3 ]; then
        w="${w:0:140}${w:146}"
    else
        w="${w:0:$LL}"
    fi
    mm="$w"
    s=$((110 + i % 20))
    case $((i % 5)) in
        0 | 1 | 2)
            flip_at $((20 + i % 60))
            flip_at $((LL - 30 - i % 50))
            ;;
        3)
            flip_at "$s"
            flip_at $((s + (LL - s) / 2))
            flip_at $((s + (LL - s) / 2 + 1))
            ;;
        *)
            flip_at $((LL - 1 - s))
            flip_at $((LL - 1 - s - (LL - s) / 2))
            flip_at $((LL - 2 - s - (LL - s) / 2))
            ;;
    esac
    w="$mm"
    m2fwd="${seq:$((off + 350)):150}"
    m2="$(printf '%s' "$m2fwd" | rev | tr 'ACGT' 'TGCA')"
    [ "${#w}" -eq "$LL" ] && [ "${#m2}" -eq 150 ] || continue
    q1="$(printf 'I%.0s' $(seq 1 "$LL"))"
    q2="$(printf 'I%.0s' $(seq 1 150))"
    printf '@long%d/1\n%s\n+\n%s\n' "$n_long" "$w" "$q1" >> "$r1"
    printf '@long%d/2\n%s\n+\n%s\n' "$n_long" "$m2" "$q2" >> "$r2"
    n_long=$((n_long + 1))
done
if [ "$n_long" -ne "$N_LONG" ]; then
    echo "FAIL: built only $n_long of $N_LONG long pairs (phix slicing regression?)" >&2
    exit 1
fi

# --- Ungapped-optimal pairs: a band numerator <= 0. ---
# Each read carries three adjacent substitutions, e = 0..2 bases from each end, so
# every extension's ungapped record comes before its last e + 3 bases. Three, not
# two, so the one-past-threshold HIT certificate (UngappedX2) declines them.
# At default scoring that makes the band numerator e + 3 - o_min <= 0: tight_band
# keeps its 0 sentinel and the probe band is the FP_PROBE_BAND_NUM0 marker, which
# the rung runs at its clip slack. No pair above reaches the rung with the marker
# (a mismatch-bearing pair's second substitution is SUB_STEP bp in).
# Like the long pairs, these must reach the real selector with their stored
# marker band, certify, and match the full-width ladder's finalized
# score/truesc/qb/rb/qe/re/w in the committed trace check below.
N_NUM0=64
n_num0=0
for ((j = 0; j < N_NUM0; j++)); do
    off=$(((j * 53 + 11) % span))
    e=$((j % 3))
    mm="${seq:off:L}"
    flip_at "$e"
    flip_at $((e + 1))
    flip_at $((e + 2))
    flip_at $((L - 1 - e))
    flip_at $((L - 2 - e))
    flip_at $((L - 3 - e))
    m1="$mm"
    p2=$((off + G))
    mm="${rcseq:N-p2-L:L}"
    flip_at "$e"
    flip_at $((e + 1))
    flip_at $((e + 2))
    flip_at $((L - 1 - e))
    flip_at $((L - 2 - e))
    flip_at $((L - 3 - e))
    m2="$mm"
    [ "${#m1}" -eq "$L" ] && [ "${#m2}" -eq "$L" ] || continue
    printf '@num0_%d/1\n%s\n+\n%s\n' "$n_num0" "$m1" "$q" >> "$r1"
    printf '@num0_%d/2\n%s\n+\n%s\n' "$n_num0" "$m2" "$q" >> "$r2"
    n_num0=$((n_num0 + 1))
done
if [ "$n_num0" -ne "$N_NUM0" ]; then
    echo "FAIL: built only $n_num0 of $N_NUM0 ungapped-optimal pairs (phix slicing regression?)" >&2
    exit 1
fi
echo "fixture: $n_pairs exact PE pairs + $n_del deletion-bearing pairs (DEL=$DEL > w0) + $n_mm mismatch-bearing pairs + $n_long long pairs + $n_num0 ungapped-optimal pairs sliced from phix"

# --- Index the reference. ---
"$BWA_MEM3" index "$ref" > "$BAND_CERT_WORK_DIR/index.log" 2>&1

# --- The load-bearing A/B: default (band_cert on) vs --no-band-cert. ---
# @PG excluded from both sides: its CL: records the actual argv, which differs
# between the two invocations. Everything else must match byte-for-byte.
def_sam="$BAND_CERT_WORK_DIR/default.sam"
raw_sam="$BAND_CERT_WORK_DIR/no_band_cert.sam"
def_trace="$BAND_CERT_WORK_DIR/default.trace"
raw_trace="$BAND_CERT_WORK_DIR/no_band_cert.trace"
# BWA3_PROBE_RUNG_MIN_GROUPS=0 runs every non-empty rung bucket: at the default, this small
# fixture's buckets fall below the lane-group floor and go to the ladder, which would leave the
# certificate unexercised. The default floor is checked for parity further down.
BWA3_PROBE_RUNG_MIN_GROUPS=0 BWA3_EXT_WIDE_MINLEN=1000000 BWA3_BAND_CERT_TRACE=1 "$BWA_MEM3" mem "$ref" "$r1" "$r2" > "$def_sam" 2> "$def_trace"
BWA3_EXT_WIDE_MINLEN=1000000 BWA3_BAND_CERT_TRACE=1 "$BWA_MEM3" mem --no-band-cert "$ref" "$r1" "$r2" > "$raw_sam" 2> "$raw_trace"

# Observe the stored band at the real selector, then compare the real finalized
# scores, region coordinates and band (score, truesc, qb, rb, qe, re, w) before
# mem_reg2aln can hide differences by rebuilding the alignment. Rows are keyed by
# (read id, region, direction). The default run must finalize each key exactly once
# (a certified "rung" row, or a "ladder" row for a pair the rung declined), every
# key the default run's selector saw must be among them, the full-width run must
# finalize each key exactly once, the two key sets must be equal, and each key's
# tuple must match, including regions that never reach the SAM.
# Measured on an Apple M2 Max (arm64, NEON tier, Apple clang 21.0.0): each side
# selects and certifies 64 long (one per end-seed long pair on that side) and
# 128 marker extensions. These floors leave
# modest headroom, but reject losing most of the probe work. They are extension
# counts, not fixture pair totals: deletion-bearing long pairs deliberately skip
# the rung.
awk -F '\t' '
    BEGIN { min_long = 60; min_marker = 120 }
    $1 != "[band-cert-trace]" { next }
    NF != 16 {
        print "FAIL: band-cert trace row has " NF " fields, expected 16: " $0 > "/dev/stderr"
        bad = 1
        next
    }
    { key = $3 ":" $4 ":" $5; tuple = $10 ":" $11 ":" $12 ":" $13 ":" $14 ":" $15 ":" $16 }
    FNR == NR {
        if ($2 == "ladder") {
            if (key in wide) {
                print "FAIL: full-width ladder finalized " key " twice" > "/dev/stderr"
                bad = 1
            }
            wide[key] = tuple
        }
        next
    }
    ($2 == "rung" || $2 == "ladder") {
        final_rows++
        if (key in done) {
            print "FAIL: default run finalized " key " twice (" $2 ")" > "/dev/stderr"
            bad = 1
        }
        done[key] = 1
        if (!(key in wide)) {
            print "FAIL: default run finalized " key " (" $2 ": " tuple "), which the full-width ladder never finalized" > "/dev/stderr"
            bad = 1
        } else if (wide[key] != tuple) {
            print "FAIL: finalized score/truesc/qb/rb/qe/re/w differs from full-width ladder for " key " (" $2 ": " tuple ", ladder: " wide[key] ")" > "/dev/stderr"
            bad = 1
        }
    }
    $2 == "select" { selected[key] = 1 }
    $2 == "select" && $9 == 1 {
        if ($6 ~ /^long/ && $7 > 128 && $8 != 0) long_selected[$5]++
        if ($6 ~ /^num0_/ && $8 == -1) marker_selected[$5]++
    }
    $2 == "rung" && $9 == 1 {
        if ($6 ~ /^long/ && $7 > 128 && $8 != 0) long_checked[$5]++
        if ($6 ~ /^num0_/ && $8 == -1) marker_checked[$5]++
    }
    END {
        n_wide = 0
        for (k in wide) {
            n_wide++
            if (!(k in done)) {
                print "FAIL: full-width ladder finalized " k ", which the default run never finalized" > "/dev/stderr"
                bad = 1
            }
        }
        n_sel = 0
        for (k in selected) {
            n_sel++
            if (!(k in done)) {
                print "FAIL: default run selected " k " for the probe, but never finalized it" > "/dev/stderr"
                bad = 1
            }
        }
        printf "finalization tuples compared: %d default rows, %d full-width keys, %d selected keys\n", final_rows, n_wide, n_sel
        for (side = 0; side <= 1; side++) {
            printf "probe counts: is_left=%d long_selected=%d marker_selected=%d long_certified=%d marker_certified=%d\n", side, long_selected[side], marker_selected[side], long_checked[side], marker_checked[side]
            if (long_selected[side] < min_long || marker_selected[side] < min_marker ||
                long_checked[side] < min_long || marker_checked[side] < min_marker) {
                printf "FAIL: probe trace selected or certified fewer than %d long or %d marker-band extensions (is_left=%d)\n", min_long, min_marker, side > "/dev/stderr"
                bad = 1
            }
        }
        if (bad) exit 1
        print "PASS: stored long/marker bands reach the probe selector; each extension finalized once, with the full-width ladder score/truesc/qb/rb/qe/re/w"
    }
' "$raw_trace" "$def_trace"

# Non-vacuity: both runs must actually emit alignment records.
if ! grep -q '^[^@]' "$def_sam" || ! grep -q '^[^@]' "$raw_sam"; then
    echo "FAIL: one of the runs emitted no alignment records (fixture too weak?)" >&2
    exit 1
fi

# The tuple comparison above covers regions the SAM never shows (secondaries
# dropped by -a off, regions merged or filtered after extension). This counts them
# per read (name plus mate: the trace's read id is 2 * pair + mate, the SAM's FLAG
# carries 0x40 / 0x80): distinct finalized (read id, region) keys minus the read's
# mapped SAM records. It is a count-based lower bound, not a region-to-record match:
# the trace's coordinates are pre-mem_reg2aln and in the forward/reverse
# concatenated space, so they do not map to a SAM POS directly, and a record from a
# mate-rescued region has no trace row at all (it only lowers the count). Each
# mapped record comes from a distinct region, so the difference never exceeds the
# true number of absent traced regions. Measured at 217 on an Apple M2 Max (arm64,
# NEON tier; extension results, and so this count, are byte-identical across
# tiers); the floor of 160 leaves headroom but rejects a per-name count (17 here: one mate's records absorb
# the other mate's surplus) and a fixture whose regions all reach the SAM. Regions
# of held-back seeds the staged extension never extends are never finalized, so
# they do not count; the deletion-bearing long pairs supply 192 of the 217.
absent_regions="$(awk -F '\t' '
    FNR == NR {
        if ($1 == "[band-cert-trace]" && $2 == "ladder") {
            k = $3 ":" $4
            if (!(k in seen)) { seen[k] = 1; regions[$6 "/" ($3 % 2 + 1)]++ }
        }
        next
    }
    !/^@/ && $3 != "*" { mapped[$1 "/" (int($2 / 64) % 2 ? 1 : 2)]++ }
    END {
        n = 0
        for (r in regions) if (regions[r] > mapped[r]) n += regions[r] - mapped[r]
        print n + 0
    }
' "$raw_trace" "$def_sam")"
min_absent=160
if [ "$absent_regions" -lt "$min_absent" ]; then
    echo "FAIL: only $absent_regions finalized regions are absent from the SAM (floor $min_absent) — the coordinate trace check covers little beyond the SAM diff" >&2
    exit 1
fi
echo "  ok: coordinate tuples compared include $absent_regions finalized regions absent from the SAM"

def_stripped="$BAND_CERT_WORK_DIR/default.stripped.sam"
raw_stripped="$BAND_CERT_WORK_DIR/no_band_cert.stripped.sam"
grep -v '^@PG' "$def_sam" > "$def_stripped"
grep -v '^@PG' "$raw_sam" > "$raw_stripped"
if ! diff -q "$def_stripped" "$raw_stripped" > /dev/null; then
    echo "FAIL: --no-band-cert SAM differs from the default (certified band is NOT byte-identical):" >&2
    diff "$def_stripped" "$raw_stripped" | head -20 >&2
    exit 1
fi
echo "PASS: SAM-text default (certified band) is byte-identical to --no-band-cert (@PG excluded)"

# Long 16-bit pairs skip the narrow rung (BWA3_BSW16_PROBE_MAXLEN, default 160, which the long
# pairs' 142-189 bp extensions straddle). Every pair on the rung (0) and no pair on it (1) must
# give the same SAM as --no-band-cert too. The [probe-rung-skip16] records (BWA3_PROBE_RUNG_STATS=1),
# printed after each 16-bit ladder's narrow-rung call, show the setting routed the pairs: at 0 none
# of a ladder's pairs skipped the rung and the call was handed all of them (ran = of > 0), at 1 all
# of them skipped and the call was handed none (ran = 0), so the cutoff is checked where the rung
# scores, not only where it partitions. Every record carries all five fields, and ladders on both the left and the
# right extension had pairs (either side alone would not show the other was routed). Neither
# cutoff tells the shorter side from the longer one (at 1 every pair skips under either rule), and
# this fixture does not place an extension's lengths at a cutoff, so the rule itself (min(len1,
# len2) >= cutoff, at 159/180 vs 160/180) is pinned by test/unit/test_bsw16_probe_skip.cpp.
for maxlen in 0 1; do
    BWA3_BSW16_PROBE_MAXLEN=$maxlen BWA3_PROBE_RUNG_STATS=1 "$BWA_MEM3" mem "$ref" "$r1" "$r2" \
        2> "$BAND_CERT_WORK_DIR/maxlen.err" | grep -v '^@PG' > "$BAND_CERT_WORK_DIR/maxlen.sam"
    if ! diff -q "$BAND_CERT_WORK_DIR/maxlen.sam" "$raw_stripped" > /dev/null; then
        echo "FAIL: BWA3_BSW16_PROBE_MAXLEN=$maxlen SAM differs from --no-band-cert:" >&2
        diff "$BAND_CERT_WORK_DIR/maxlen.sam" "$raw_stripped" | head -20 >&2
        exit 1
    fi
    if ! awk -v m="$maxlen" '
        /^\[probe-rung-skip16\]/ {
            for (k in f) delete f[k]
            for (i = 2; i <= NF; i++) { j = index($i, "="); f[substr($i, 1, j - 1)] = substr($i, j + 1) }
            if (!("side" in f) || !("maxlen" in f) || !("skipped" in f) || !("of" in f) || !("ran" in f)) { bad = 1; next }
            if (f["side"] != "left" && f["side"] != "right") { bad = 1; next }
            if (f["maxlen"] + 0 != m + 0 || f["of"] + 0 <= 0) bad = 1
            if (f["skipped"] + 0 != (m == 0 ? 0 : f["of"] + 0)) bad = 1
            if (f["ran"] + 0 != (m == 0 ? f["of"] + 0 : 0)) bad = 1
            pairs[f["side"]] += f["of"]
        }
        END { if (bad || pairs["left"] + 0 == 0 || pairs["right"] + 0 == 0) exit 1 }
    ' "$BAND_CERT_WORK_DIR/maxlen.err"; then
        echo "FAIL: [probe-rung-skip16] records missing or wrong at BWA3_BSW16_PROBE_MAXLEN=$maxlen" >&2
        grep '^\[probe-rung-skip16\]' "$BAND_CERT_WORK_DIR/maxlen.err" | head -10 >&2 || true
        exit 1
    fi
    echo "  ok: BWA3_BSW16_PROBE_MAXLEN=$maxlen == --no-band-cert (routing observed)"
done

# Non-vacuity floor: the default output must actually contain a wide-band (> w0)
# deletion alignment, i.e. the fixture really does drive the extension past the
# narrow probe (where the certificate must decline). If no CIGAR carries a deletion
# larger than the probe width, the deletion pairs did not align as intended and the
# A/B above degenerates to the exact-match pairs only.
widest_del="$(awk '!/^@/ {
    cig = $6
    while (match(cig, /[0-9]+D/)) {
        n = substr(cig, RSTART, RLENGTH - 1) + 0
        if (n > max) max = n
        cig = substr(cig, RSTART + RLENGTH)
    }
} END { print max + 0 }' "$def_sam")"
if [ "$widest_del" -le 20 ]; then
    echo "FAIL: default output has no deletion wider than w0=20 (widest=$widest_del) — the" >&2
    echo "      certificate is never exercised on a decline case, so this test is vacuous" >&2
    exit 1
fi
echo "  ok: default output exercises the certificate (widest deletion = ${widest_del} > w0=20)"

# --- Cross-tier byte-identity of the certified (default) path on the widened route. ---
# The deletion-bearing pairs drive w_need into the widened band range the certified
# probe now routes through the 8-bit kernel (bsw_run_tier(BSW_TIER_8) at bucket
# ceilings above the startup width): with DEL=24 the optimal band is ~24, comfortably
# inside the widened cap, so these pairs are certified at a wide ceiling rather than
# declined. That kernel must emit byte-identical SAM whichever SIMD tier the dispatcher
# selects, so run the default path under each usable tier and assert one output.
#
# Scope is simd_sweep_tiers' (test/framework/simd_tiers.sh), shared with
# all_tiers_parity.sh: only tiers with a batched kswv kernel are sweepable --
# avx2/avx512bw on x86, neon on arm64. sse41/sse42/avx have no batched
# kernel and forcing them aborts on PE input, so they are excluded. FORCE_TIER is
# downgrade-only, so only tiers at or below the host are swept. A host with a single
# sweepable tier (arm64, or x86 without AVX-512BW) has nothing to compare and reports
# SKIP rather than a vacuous PASS; the real avx2-vs-avx512bw evidence is earned on an
# AVX-512BW x86 runner.
# shellcheck source=test/framework/simd_tiers.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/simd_tiers.sh"
host_tier=""
if simd_sweep_tiers "$BWA_MEM3" 2> /dev/null; then
    host_tier="$SIMD_HOST_TIER"
else
    echo "SKIP: could not detect host SIMD tier (parsed '$SIMD_HOST_TIER') — cross-tier band_cert sweep skipped"
fi
if [ -n "$host_tier" ]; then
    # simd_sweep_tiers is family-aware: neon hosts sweep {neon} only, x86 hosts
    # the batched tiers (avx2, avx512bw) at or below the host.
    sweep_tiers=""
    for t in ${SIMD_TIERS[@]+"${SIMD_TIERS[@]}"}; do
        sweep_tiers="$sweep_tiers $t"
    done
    n_sweep=0
    for t in $sweep_tiers; do n_sweep=$((n_sweep + 1)); done
    if [ "$n_sweep" -lt 2 ]; then
        echo "SKIP: only one sweepable tier ($sweep_tiers ) on this host — cross-tier band_cert parity needs an AVX-512BW x86 host"
    else
        ref_tsam=""
        ref_tier=""
        for t in $sweep_tiers; do
            tsam="$BAND_CERT_WORK_DIR/default.$t.sam"
            terr="$BAND_CERT_WORK_DIR/default.$t.simd"
            # Enable the SIMD diagnostic and capture stderr so the dispatcher's
            # own report of which tier it ran can be asserted. FORCE_TIER is
            # downgrade-only and silently ignores a request it cannot honor
            # (unknown/cross-family/up-tier); the sweep set is built to stay at or
            # below the host, so a mismatch here means a dispatch regression --
            # and without this check every pass would fall back to the host tier
            # and diff would report byte-identity with no real cross-tier coverage.
            # The effective tier is printed after FORCE_TIER is applied (see the
            # BWAMEM3_DEBUG_SIMD block in src/simd_dispatch.cpp), so it reflects
            # the tier actually used, not the host's native tier.
            BWAMEM3_DEBUG_SIMD=1 BWAMEM3_FORCE_TIER="$t" "$BWA_MEM3" mem "$ref" "$r1" "$r2" 2> "$terr" \
                | grep -v '^@PG' > "$tsam"
            eff_tier="$(simd_parse_tier "$terr")"
            if [ "$eff_tier" != "$t" ]; then
                echo "FAIL: forced tier '$t' but dispatcher ran '${eff_tier:-<none>}' — cross-tier band_cert coverage would be vacuous" >&2
                exit 1
            fi
            if [ -z "$ref_tsam" ]; then
                ref_tsam="$tsam"
                ref_tier="$t"
            elif ! diff -q "$ref_tsam" "$tsam" > /dev/null; then
                echo "FAIL: certified-path SAM differs between tiers '$ref_tier' and '$t' on the widened route:" >&2
                diff "$ref_tsam" "$tsam" | head -20 >&2
                exit 1
            fi
        done
        echo "PASS: certified (default) path byte-identical across tiers [$sweep_tiers ] on the widened deletion route"
    fi
fi

# --- Non-default parameter sweep: default vs --no-band-cert must match under
# scoring/gap/zdrop knobs too. The certificate bounds the optimal score but not the
# extension kernel's early-termination heuristics (zdrop / m==0 / band-edge shrink),
# so band_cert is applied only inside a parameter envelope and falls back to the
# exact full-width ladder outside it. Either way default == --no-band-cert: inside
# the envelope by the certificate, outside it because both run the full-width ladder.
ab_identical() { # <label> <mem args...>
    local label="$1"
    shift
    "$BWA_MEM3" mem "$@" "$ref" "$r1" "$r2" 2> "$BAND_CERT_WORK_DIR/ab_def.err" | grep -v '^@PG' > "$BAND_CERT_WORK_DIR/ab_def.sam"
    "$BWA_MEM3" mem --no-band-cert "$@" "$ref" "$r1" "$r2" 2> /dev/null | grep -v '^@PG' > "$BAND_CERT_WORK_DIR/ab_raw.sam"
    if ! diff -q "$BAND_CERT_WORK_DIR/ab_def.sam" "$BAND_CERT_WORK_DIR/ab_raw.sam" > /dev/null; then
        echo "FAIL: default != --no-band-cert under '$label' ($*)" >&2
        diff "$BAND_CERT_WORK_DIR/ab_def.sam" "$BAND_CERT_WORK_DIR/ab_raw.sam" | head -20 >&2
        exit 1
    fi
    echo "  ok: default == --no-band-cert under '$label'"
}
ab_identical "small zdrop (-d 24)" -d 24
ab_identical "large clip penalty (-L 8)" -L 8
ab_identical "custom gaps (-O 2 -E 1)" -O 2 -E 1
ab_identical "custom scoring (-A 2 -B 6)" -A 2 -B 6
ab_identical "combined (-d 15 -L 10)" -d 15 -L 10
# The probe rung's widest admissible width falls from 30 to 20 when the 24
# ceiling fails its envelope check but the startup check at 20 passes, and its
# 24 bucket then runs at 20. At default scoring: -d 70 fails the zdrop margin
# at 24 (70 <= 6 + 49 + 24) and clears it at 20 (70 > 6 + 41 + 20); -w 30 fails
# the band condition at 24 (15 + 7 <= 24 + 1) and clears it at 20 (22 > 21).
# The cases fail if band_cert was switched off at startup (the envelope note on
# stderr), which would make them compare --no-band-cert with itself. With
# band_cert on, the mismatch-bearing pairs run the rung at cap 20 (8 and 16
# buckets at their ceilings, the 24 bucket at 20, carry stopping there) and the
# pairs needing more go to the ladder, and the output must match --no-band-cert.
# Routing records also reject calls above the cap and non-top buckets at the
# cap; output parity alone cannot detect this unnecessary work.
ab_identical_certified() { # <label> <mem args...>: ab_identical, band_cert kept on
    # BWA3_PROBE_RUNG_MIN_GROUPS=0 runs every non-empty bucket, so the carry checked below is the
    # plain partial-group carry. At the default, buckets too small to fill min-groups lane groups
    # go up whole and a small top bucket goes to the ladder, which these few pairs would hit.
    BWA3_PROBE_RUNG_MIN_GROUPS=0 BWA3_PROBE_RUNG_STATS=1 ab_identical "$@"
    if grep -q 'outside the certified-band safety envelope' "$BAND_CERT_WORK_DIR/ab_def.err"; then
        echo "FAIL: band_cert fell back to the full-width ladder under '$1', so the A/B compared --no-band-cert with itself" >&2
        exit 1
    fi
    # Each record describes a bucket that held pairs, before dedup or meth partitioning: a
    # bucket call, or (count=0) one whose pairs, fewer than a lane group, all carried up.
    # Recompute the carry from the raw count and incoming remainder, and require each
    # record's incoming to be the previous record's outgoing; checking only total eligible
    # pairs would not detect a deleted carry or an over-cap call. At a floor of 0 no bucket
    # is too small to run, so every record must show ladder=0.
    if ! awk '
        /^\[probe-rung\]/ {
            for (k in f) delete f[k]
            for (i = 2; i <= NF; i++) { split($i, kv, "="); f[kv[1]] = kv[2] + 0 }
            if (!("ladder" in f) || f["ladder"] != 0) { bad = 1; next }
            if (f["incoming"] != prev_out) bad = 1
            prev_out = f["outgoing"]
            n += f["count"] > 0
            total = f["raw"] + f["incoming"]
            if (f["lanes"] <= 0) { bad = 1; next }
            expected = f["top"] ? 0 : total % f["lanes"]
            if ( f["cap"] != 20 || f["width"] > f["cap"] ||
                f["outgoing"] != expected || f["count"] != total - expected || f["count"] < 0)
                bad = 1
            if (!f["top"] && f["width"] >= f["cap"]) bad = 1
            if (f["incoming"] > 0) carried++
            if (f["top"] && f["width"] == 20 && f["count"] > 0) at_cap++
        }
        END { if (n == 0 || carried == 0 || at_cap == 0 || bad || prev_out != 0) exit 1 }
    ' "$BAND_CERT_WORK_DIR/ab_def.err"; then
        echo "FAIL: probe-rung execution, widths or bucket carry was not observed correctly under '$1'" >&2
        exit 1
    fi
}
ab_identical_certified "rung cap 20 (-d 70)" -d 70
ab_identical_certified "rung cap 20 (-w 30)" -w 30
# Small-bucket routing. A bucket with fewer than min_n = floor * lanes pairs (the floor is
# BWA3_PROBE_RUNG_MIN_GROUPS, default 4) carries ALL of them up a ceiling, and a top bucket still
# below min_n is not run: its pairs go to the ladder with the ineligible ones. Output parity holds
# by construction (a pair the rung does not run is scored by the ladder), so it cannot show the
# routing; the [probe-rung] records can. Recompute each call's carry under the floor: a non-top
# record keeps tot - carry with carry = tot below min_n and tot % lanes otherwise; a top record
# keeps everything; every record that ran (ladder=0) holds at least min_n pairs. A top bucket
# still below min_n is not run and prints ladder=1: it must be the top record, keep all its
# pairs (count = raw + incoming, no carry out) and hold more than 0 but fewer than min_n. A
# bucket whose pairs all carry up prints count=0 (ladder=0) with outgoing = raw + incoming, and
# must not be the top one. Every record's incoming must equal the previous record's outgoing (one
# thread, so a call's records are consecutive, and a call's last one carries nothing out), so a
# carry dropped between two buckets fails even when a later bucket still runs. A carry
# of a whole bucket shows up on the record after it, as incoming >= lanes, which the
# partial-group carry (always below lanes) cannot produce: at a floor of 2 or more it must show
# one wherever a non-top bucket holds at least lanes but fewer than min_n pairs, and a run
# (ladder=0) must show wherever a bucket reaches min_n. Which of these the fixture's buckets
# allow depends on the lane count (16 on NEON, 32 or 64 on x86 at the 8-bit width): where they
# allow neither, the per-record checks still apply and the leg reports SKIP: for the rest
# (FAIL instead with BAND_CERT_ROUTING_REQUIRED set). A run with no [probe-rung] record at all
# fails on every tier: every bucket that holds pairs prints one, and the cap legs above show
# this fixture and -d 70 reach the rung, so an empty log is lost reporting, not a fixture limit.
ab_rung_floor() { # <label> <floor, or "" for the default> <mem args...>
    local label="$1" floor="$2"
    shift 2
    if [ -n "$floor" ]; then
        BWA3_PROBE_RUNG_MIN_GROUPS="$floor" BWA3_PROBE_RUNG_STATS=1 ab_identical "$label" "$@"
    else
        BWA3_PROBE_RUNG_STATS=1 ab_identical "$label" "$@"
    fi
    local rc=0
    awk -v g="${floor:-4}" '
        /^\[probe-rung\]/ {
            recs++
            for (k in f) delete f[k]
            for (i = 2; i <= NF; i++) { split($i, kv, "="); f[kv[1]] = kv[2] + 0 }
            if (!("ladder" in f)) { bad = 1; next }
            if (f["incoming"] != prev_out) bad = 1
            prev_out = f["outgoing"]
            tot = f["raw"] + f["incoming"]
            min_n = g * f["lanes"]
            if (f["lanes"] <= 0) { bad = 1; next }
            if (f["lanes"] > maxl) maxl = f["lanes"]
            if (f["incoming"] >= f["lanes"]) whole++
            if (tot >= min_n) can_run = 1
            if (!f["top"] && tot >= f["lanes"] && tot < min_n) can_whole = 1
            if (f["ladder"] == 1) {
                if (!f["top"] || f["outgoing"] != 0 || f["count"] != tot ||
                    f["count"] >= min_n || f["count"] <= 0)
                    bad = 1
                next
            }
            if (f["ladder"] != 0) { bad = 1; next }
            if (f["count"] == 0) {
                if (f["top"] || tot <= 0 || f["outgoing"] != tot ||
                    (tot < min_n ? tot : tot % f["lanes"]) != tot)
                    bad = 1
                next
            }
            n++
            carry = f["top"] ? 0 : (tot < min_n ? tot : tot % f["lanes"])
            if (f["outgoing"] != carry || f["count"] != tot - carry || f["count"] < min_n || f["count"] <= 0)
                bad = 1
        }
        END {
            if (recs == 0) exit 4
            if (bad || prev_out != 0 || (n == 0 && can_run) || (g >= 2 && whole == 0 && can_whole)) exit 1
            if (n == 0 || (g >= 2 && whole == 0)) {
                print maxl " " (n == 0 ? "no bucket reaches the floor, so none runs" : "no bucket below the floor holds a whole lane group")
                exit 3
            }
        }
    ' "$BAND_CERT_WORK_DIR/ab_def.err" > "$BAND_CERT_WORK_DIR/floor_why.txt" || rc=$?
    if [ "$rc" -eq 3 ]; then
        local lanes why
        read -r lanes why < "$BAND_CERT_WORK_DIR/floor_why.txt"
        local msg="probe-rung routing at a floor of ${floor:-the default} lane groups under '$label' at $lanes lanes (tier ${BWAMEM3_FORCE_TIER:-default}): $why with this fixture; the per-record checks passed"
        if [[ -n ${BAND_CERT_ROUTING_REQUIRED:-} ]]; then
            echo "FAIL: BAND_CERT_ROUTING_REQUIRED is set: $msg" >&2
            exit 1
        fi
        echo "SKIP: $msg"
    elif [ "$rc" -eq 4 ]; then
        echo "FAIL: no [probe-rung] record at a floor of ${floor:-the default} lane groups under '$label': the rung's buckets were not reported, although the cap legs above reach the rung with this fixture" >&2
        exit 1
    elif [ "$rc" -ne 0 ]; then
        echo "FAIL: probe-rung small-bucket routing at a floor of ${floor:-the default} lane groups was not observed correctly under '$label'" >&2
        grep '^\[probe-rung\]' "$BAND_CERT_WORK_DIR/ab_def.err" | head -10 >&2 || true
        exit 1
    fi
}
ab_rung_floor "rung min one lane group (-d 70)" 1 -d 70
ab_rung_floor "rung min three lane groups (-d 70)" 3 -d 70
ab_rung_floor "rung at the default floor (-d 70)" "" -d 70
# A floor no bucket reaches carries every bucket up whole to the top one, which is then too
# small to run: every pair goes to the ladder, so no record may show a run (ladder=0), no bucket
# call may reach the kernels (each call that runs prints a [probe-rung-lanes] record, whatever its
# [probe-rung] record says), and the top bucket's hand-off must print (ladder=1). The cap legs
# above show this fixture and these options do run the rung at a floor of 0. The largest floor
# (INT_MAX) times the lane count must not wrap to a small or negative pair count either.
for floor in 100000 2147483647; do
    BWA3_PROBE_RUNG_MIN_GROUPS=$floor BWA3_PROBE_RUNG_STATS=1 ab_identical "rung floor $floor above every bucket (-d 70)" -d 70
    if grep -q '^\[probe-rung\].* count=[1-9][0-9]* ladder=0$' "$BAND_CERT_WORK_DIR/ab_def.err"; then
        echo "FAIL: a probe-rung bucket ran although no bucket reaches a floor of $floor lane groups" >&2
        exit 1
    fi
    if grep -q '^\[probe-rung-lanes\]' "$BAND_CERT_WORK_DIR/ab_def.err"; then
        echo "FAIL: a probe-rung bucket call reached the kernels although no bucket reaches a floor of $floor lane groups" >&2
        grep '^\[probe-rung-lanes\]' "$BAND_CERT_WORK_DIR/ab_def.err" | head -5 >&2 || true
        exit 1
    fi
    if ! grep -q '^\[probe-rung\].* ladder=1$' "$BAND_CERT_WORK_DIR/ab_def.err"; then
        echo "FAIL: no probe-rung record shows the top bucket handed to the ladder at a floor of $floor lane groups" >&2
        exit 1
    fi
done
# A malformed value of a probe-rung knob is reported and takes its documented default (1 lane band,
# a floor of 4 lane groups, a 160-base 16-bit cutoff); the run goes on. Output parity cannot show
# the fallback, since every setting of these knobs gives the same SAM, so it is checked by value:
# with BWA3_PROBE_RUNG_STATS=1 the malformed run's routing records ([probe-rung],
# [probe-rung-lanes], [probe-rung-skip16]) must equal those of a run with the fallback set
# explicitly, and (non-vacuity) differ from a run at another value (0, which a misparse would
# most likely give). The records are compared without the knob values they echo (maxlen=,
# lane_band=), so only routing the setting caused can tell the runs apart, and the 16-bit
# cutoff's fallback run must skip some pairs (skipped= above 0), so the cutoff it compares
# acted. The lane-band legs run at a floor of 0 lane groups, as ab_lane_band does, so this
# small fixture's buckets run and their records carry the lane-band routing. The reported
# warning is checked separately.
rung_records() { # <out>: the probe-rung routing records of the last ab_identical run, sorted
    # (no record at all fails here: every run below reaches the rung and prints some)
    grep '^\[probe-rung' "$BAND_CERT_WORK_DIR/ab_def.err" \
        | sed -e 's/ maxlen=[^ ]*//' -e 's/ lane_band=[^ ]*//' | LC_ALL=C sort > "$1"
}
rm -f "$BAND_CERT_WORK_DIR"/knob.*
for kv in BWA3_PROBE_RUNG_LANE_BAND=2 BWA3_PROBE_RUNG_LANE_BAND=-1 BWA3_PROBE_RUNG_LANE_BAND=x \
    BWA3_PROBE_RUNG_MIN_GROUPS=-1 BWA3_PROBE_RUNG_MIN_GROUPS=x \
    BWA3_BSW16_PROBE_MAXLEN=-1 BWA3_BSW16_PROBE_MAXLEN=x; do
    knob="${kv%%=*}"
    case "$knob" in
        BWA3_PROBE_RUNG_LANE_BAND) fallback=1 floor=0 ;;
        BWA3_PROBE_RUNG_MIN_GROUPS) fallback=4 floor= ;;
        BWA3_BSW16_PROBE_MAXLEN) fallback=160 floor= ;;
        *)
            echo "FAIL: no documented fallback for $knob" >&2
            exit 1
            ;;
    esac
    for run in fallback other malformed; do
        case "$run" in
            fallback) setting="$knob=$fallback" ;;
            other) setting="$knob=0" ;;
            malformed) setting="$kv" ;;
        esac
        # The fallback and other-value records are the same for every malformed value of a knob.
        if [ "$run" != malformed ] && [ -s "$BAND_CERT_WORK_DIR/knob.$knob.$run" ]; then
            continue
        fi
        (
            export "${setting?}" BWA3_PROBE_RUNG_STATS=1
            if [ -n "$floor" ]; then export BWA3_PROBE_RUNG_MIN_GROUPS="$floor"; fi
            ab_identical "$run $setting"
        )
        rung_records "$BAND_CERT_WORK_DIR/knob.$knob.$run"
    done
    if ! grep -q "^ERROR: $knob=\"${kv#*=}\" is not .*; using $fallback\.$" "$BAND_CERT_WORK_DIR/ab_def.err"; then
        echo "FAIL: $kv was not reported with its fallback $fallback" >&2
        cat "$BAND_CERT_WORK_DIR/ab_def.err" >&2
        exit 1
    fi
    if [ ! -s "$BAND_CERT_WORK_DIR/knob.$knob.fallback" ] \
        || [ ! -s "$BAND_CERT_WORK_DIR/knob.$knob.other" ] \
        || cmp -s "$BAND_CERT_WORK_DIR/knob.$knob.fallback" "$BAND_CERT_WORK_DIR/knob.$knob.other"; then
        echo "FAIL: the routing records at $knob=$fallback or at $knob=0 are empty, or the two match, so they cannot show which value $kv applied" >&2
        exit 1
    fi
    if [ "$knob" = BWA3_BSW16_PROBE_MAXLEN ] \
        && ! awk '/^\[probe-rung-skip16\]/ { for (i = 1; i <= NF; i++) if ($i ~ /^skipped=/) { sub(/^skipped=/, "", $i); n += $i } }
            END { exit !(n > 0) }' "$BAND_CERT_WORK_DIR/knob.$knob.fallback"; then
        echo "FAIL: no pair skipped the 16-bit rung at $knob=$fallback, so the cutoff comparison cannot show which value $kv applied" >&2
        exit 1
    fi
    if ! cmp -s "$BAND_CERT_WORK_DIR/knob.$knob.malformed" "$BAND_CERT_WORK_DIR/knob.$knob.fallback"; then
        echo "FAIL: $kv did not apply its fallback $fallback: its routing records differ from those at $knob=$fallback" >&2
        diff "$BAND_CERT_WORK_DIR/knob.$knob.malformed" "$BAND_CERT_WORK_DIR/knob.$knob.fallback" | head -10 >&2 || true
        exit 1
    fi
    echo "  ok: $kv applied its fallback $fallback"
done
# Band needs. BWA3_PROBE_RUNG_LANE_BAND=1 runs each lane group of a bucket call at the widest
# band need among its pairs (never above the bucket's width) and certifies each pair at its own
# need; 0 runs the whole call at the bucket's width. The default is 1, and both settings are
# forced here and each must match --no-band-cert, at the default parameters and at cap 20. The
# [probe-rung-lanes] records show the setting reached the calls that ran, that some pair needed
# less than its bucket's width (the hist entries are need:pairs), and, from the kernels (narrow:
# lane groups and lanes they set up below the call's width), that with it on some group or lane
# did run narrower, and with it off none did.
ab_lane_band() { # <label> <0|1> <mem args...>
    local label="$1" lb="$2"
    shift 2
    BWA3_PROBE_RUNG_LANE_BAND="$lb" BWA3_PROBE_RUNG_MIN_GROUPS=0 BWA3_PROBE_RUNG_STATS=1 ab_identical "$label" "$@"
    if ! awk -v lb="$lb" '
        /^\[probe-rung-lanes\]/ {
            for (k in f) delete f[k]
            for (i = 2; i <= NF; i++) { j = index($i, "="); f[substr($i, 1, j - 1)] = substr($i, j + 1) }
            if (f["lane_band"] + 0 != lb + 0 || f["count"] + 0 <= 0 || f["failed"] + 0 > f["count"] + 0) bad = 1
            n++
            m = split(f["hist"], h, ",")
            tot = 0
            for (i = 1; i <= m; i++) {
                split(h[i], kv, ":")
                tot += kv[2]
                if (kv[1] + 0 > f["width"] + 0) bad = 1
                if (kv[1] + 0 < f["width"] + 0) narrow++
            }
            if (tot != f["count"] + 0) bad = 1
            if (!("narrow" in f)) bad = 1
            ran_narrow += f["narrow"]
        }
        END { if (n == 0 || bad || narrow == 0 || (lb + 0 == 1) != (ran_narrow > 0)) exit 1 }
    ' "$BAND_CERT_WORK_DIR/ab_def.err"; then
        echo "FAIL: [probe-rung-lanes] records missing or inconsistent under '$label'" >&2
        grep '^\[probe-rung-lanes\]' "$BAND_CERT_WORK_DIR/ab_def.err" | head -10 >&2 || true
        exit 1
    fi
}
ab_lane_band "per-lane bands on" 1
ab_lane_band "per-lane bands off" 0
ab_lane_band "per-lane bands on, rung cap 20 (-d 70)" 1 -d 70
# A negative clipping penalty (-L -20) makes the clip slack, and with it a pair's band need,
# negative: the rung still runs, per-lane bands turn off (lane_band=0, a negative slack), and
# the [probe-rung-lanes] records report such a need as 0. Each record's histogram must sum to
# its pairs, hold no need below 0 or past the width, sum to its need_sum, and (non-vacuity)
# show some pair at need 0.
BWA3_PROBE_RUNG_LANE_BAND=1 BWA3_PROBE_RUNG_MIN_GROUPS=0 BWA3_PROBE_RUNG_STATS=1 \
    ab_identical "negative clipping penalty (-L -20)" -L -20
if ! awk '
    /^\[probe-rung-lanes\]/ {
        for (k in f) delete f[k]
        for (i = 2; i <= NF; i++) { j = index($i, "="); f[substr($i, 1, j - 1)] = substr($i, j + 1) }
        if (f["lane_band"] + 0 != 0 || f["count"] + 0 <= 0) bad = 1
        n++
        m = split(f["hist"], h, ",")
        tot = 0
        sum = 0
        for (i = 1; i <= m; i++) {
            split(h[i], kv, ":")
            if (kv[1] !~ /^[0-9]+$/ || kv[1] + 0 > f["width"] + 0) bad = 1
            tot += kv[2]
            sum += kv[1] * kv[2]
            if (kv[1] + 0 == 0) zero += kv[2]
        }
        if (tot != f["count"] + 0 || sum != f["need_sum"] + 0) bad = 1
    }
    END { if (n == 0 || bad || zero == 0) exit 1 }
' "$BAND_CERT_WORK_DIR/ab_def.err"; then
    echo "FAIL: [probe-rung-lanes] records missing or inconsistent under a negative clipping penalty (-L -20)" >&2
    grep '^\[probe-rung-lanes\]' "$BAND_CERT_WORK_DIR/ab_def.err" | head -10 >&2 || true
    exit 1
fi
echo "PASS: default == --no-band-cert across non-default -d/-w/-L/-O/-E/-A/-B"

# --- BAM path: same assertion, if samtools is available. ---
if command -v samtools > /dev/null 2>&1; then
    def_bam="$BAND_CERT_WORK_DIR/default.bam"
    raw_bam="$BAND_CERT_WORK_DIR/no_band_cert.bam"
    "$BWA_MEM3" mem --bam "$ref" "$r1" "$r2" > "$def_bam" 2> /dev/null
    "$BWA_MEM3" mem --bam --no-band-cert "$ref" "$r1" "$r2" > "$raw_bam" 2> /dev/null
    def_rec="$BAND_CERT_WORK_DIR/default.bam.rec"
    raw_rec="$BAND_CERT_WORK_DIR/no_band_cert.bam.rec"
    samtools view --no-PG "$def_bam" > "$def_rec"
    samtools view --no-PG "$raw_bam" > "$raw_rec"
    if ! diff -q "$def_rec" "$raw_rec" > /dev/null; then
        echo "FAIL: --no-band-cert BAM records differ from the default:" >&2
        diff "$def_rec" "$raw_rec" | head -20 >&2
        exit 1
    fi
    echo "PASS: BAM records default (certified band) byte-identical to --no-band-cert"
else
    echo "SKIP: samtools not on PATH — BAM-path assertion skipped"
fi

# --- The flag must actually be recognized (not a fallback no-op). ---
# `mem` with no operands prints usage and exits nonzero, so capture to a file
# rather than pipe: under `set -o pipefail` the nonzero exit would mask grep.
usage_txt="$BAND_CERT_WORK_DIR/usage.txt"
"$BWA_MEM3" mem > "$usage_txt" 2>&1 || true
if ! grep -q -- '--no-band-cert' "$usage_txt"; then
    echo "FAIL: --no-band-cert is not listed in the usage text (help/flag drift)" >&2
    exit 1
fi
# --no-band-cert composes with --fast (band_cert is off under --fast anyway):
# this must not become a hard error.
if ! "$BWA_MEM3" mem --fast --no-band-cert "$ref" "$r1" "$r2" > /dev/null 2> "$BAND_CERT_WORK_DIR/compose.log"; then
    echo "FAIL: 'mem --fast --no-band-cert' exited nonzero, expected success:" >&2
    cat "$BAND_CERT_WORK_DIR/compose.log" >&2
    exit 1
fi
echo "PASS: --no-band-cert is advertised in usage and composes with --fast"

# --- Source guard: the certificate is ON by default, and the aggressive presets
# turn it OFF. This is not observable on phix's short reads (--adaptive-band is a
# no-op there), so pin the wiring structurally, the same way compat_byte_identical.sh
# guards its proper-pair derivation.
BWAMEM_SRC="$(dirname "$0")/../../src/bwamem.cpp"
# The ungapped fast path (ungapped_analyze and its walks) lives in its own header.
UNGAPPED_SRC="$(dirname "$0")/../../src/ungapped_ext.h"
FASTMAP_SRC="$(dirname "$0")/../../src/fastmap.cpp"
[[ -f "$BWAMEM_SRC" ]] || {
    echo "FAIL: cannot find src/bwamem.cpp at $BWAMEM_SRC" >&2
    exit 1
}
[[ -f "$FASTMAP_SRC" ]] || {
    echo "FAIL: cannot find src/fastmap.cpp at $FASTMAP_SRC" >&2
    exit 1
}

if ! grep -qE 'o(pt)?->band_cert *= *1' "$BWAMEM_SRC"; then
    echo "FAIL: bwamem.cpp no longer initializes band_cert = 1 (default-on regression)" >&2
    exit 1
fi
# --adaptive-band handler and the --fast preset block must both clear band_cert.
adaptive_off=$(grep -c 'OPT_ADAPTIVE_BAND.*band_cert *= *0' "$FASTMAP_SRC" || true)
if [[ "$adaptive_off" -lt 1 ]]; then
    echo "FAIL: --adaptive-band handler no longer sets band_cert = 0" >&2
    exit 1
fi
# Scope this to the --fast preset block specifically (anchored on its opt-out
# comment), so it cannot pass on the strength of the --adaptive-band or
# --no-band-cert assignments alone if --fast stops clearing band_cert.
if ! grep -qE 'band_cert *= *0;.*--fast opts out' "$FASTMAP_SRC"; then
    echo "FAIL: --fast preset no longer sets band_cert = 0 (aggressive-band opt-out lost)" >&2
    exit 1
fi
# --no-band-cert must route to band_cert = 0.
if ! grep -qE 'OPT_NO_BAND_CERT.*band_cert *= *0|band_cert *= *0;.*opt out of the certified' "$FASTMAP_SRC"; then
    echo "FAIL: OPT_NO_BAND_CERT no longer clears band_cert" >&2
    exit 1
fi
# The parameter-envelope gate must exist and be consulted, or non-default -d/-L/-A/-B
# would silently run the certified band outside its proven-safe regime.
if ! grep -q 'int mem_band_cert_params_safe(' "$BWAMEM_SRC"; then
    echo "FAIL: bwamem.cpp lost mem_band_cert_params_safe (certified-band safety envelope)" >&2
    exit 1
fi
if ! grep -q 'mem_band_cert_params_safe(opt)' "$FASTMAP_SRC"; then
    echo "FAIL: fastmap.cpp no longer gates band_cert on mem_band_cert_params_safe" >&2
    exit 1
fi
# The public extension entry point must re-apply that same envelope. main_mem()
# clears band_cert outside the safe regime for the CLI, but a library caller that
# mutates scoring/gap fields after mem_opt_init() and calls
# mem_chain2aln_across_reads_V2() directly would bypass that guard and select
# certified narrowing outside the envelope — changing alignment records. The
# entry point therefore sanitizes a local opt (band_cert && params_safe) so every
# band decision below falls back to the exact full-width ladder when unsafe. This
# is not observable on phix's short CLI reads (the CLI never reaches the entry
# point with an unsafe band_cert=1), so pin it structurally, like the gates above.
if ! grep -qE 'mem_band_cert_params_safe\(opt_in\)' "$BWAMEM_SRC"; then
    echo "FAIL: mem_chain2aln_across_reads_V2 no longer re-applies the band_cert safety" >&2
    echo "      envelope at the entry point (library-caller certified-narrowing regression)" >&2
    exit 1
fi
echo "PASS: band_cert defaults on; --fast/--adaptive-band/--no-band-cert clear it; envelope gate wired at the CLI and the public entry point (source guard)"

# --- Source guard: the tight_band (tb) bound must be derived from a REALIZABLE
# ungapped extension score. tb short-circuits the retry ladder (a band >= tb is
# certified complete), which is sound only if the offset-0 in-band run actually
# ACHIEVES the score S fed into the bound. ungapped_walk_score (or its bitmask
# form ungapped_walk_score_mis, the same floored walk over the mismatch mask,
# cross-checked against the per-base walk under BWA_MEM3_DEBUG_UNGAPPED_XCHECK)
# is the floored
# score under ksw_extend local-truncation semantics (once the running score hits
# 0 it stays 0) -- the value the rung-1 banded DP reaches on the diagonal, i.e. a
# valid lower bound on the in-band optimum. A NO-FLOOR score (one that lets a
# negative prefix recover via later matches) can EXCEED the floor-killed value
# the DP actually reaches; feeding that larger S shrinks tb below soundness and
# lets the ladder skip the wider rung a gapped alignment in (default_w, wider]
# genuinely needs -- a CIGAR/coordinate divergence from the full-width ladder.
# The trigger is an adversarial double-deletion geometry (a diag-0 floor-death
# whose out-of-band gapped optimum sits just past default_w); on single reads it
# is masked by mem_reg2aln recomputing the final CIGAR at its own band, so it
# cannot be pinned as a SAM byte-fixture. Guard the realizable-score choice
# structurally instead, the same way the wiring guards above do. The derivation
# lives in ungapped_analyze (src/ungapped_ext.h).
[[ -f "$UNGAPPED_SRC" ]] || {
    echo "FAIL: $UNGAPPED_SRC not found (the tight_band source guards read it)" >&2
    exit 1
}
if ! grep -qE 'max_sc_proof = ungapped_walk_score(_mis)?\(' "$UNGAPPED_SRC"; then
    echo "FAIL: tight_band no longer derives max_sc_proof from the realizable" >&2
    echo "      floored ungapped_walk_score -- the band proof requires an" >&2
    echo "      in-band-achievable score; a no-floor bound makes tb unsound" >&2
    exit 1
fi
if grep -qE 'ungapped_max_sc_from_bitmap' "$BWAMEM_SRC" "$UNGAPPED_SRC"; then
    echo "FAIL: the NO-FLOOR ungapped_max_sc_from_bitmap bound was reintroduced --" >&2
    echo "      it over-estimates the realizable extension optimum and makes the" >&2
    echo "      tight_band bound unsound (breaks byte-identity vs the full-width ladder)" >&2
    exit 1
fi
echo "PASS: tight_band bound uses the realizable floored ungapped score (source guard)"

echo "PASS: band_cert byte-identity regression"
