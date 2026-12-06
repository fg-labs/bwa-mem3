#!/usr/bin/env bash
# test/regression/rescue_prune_meth_identity.sh
#
# Exact mate-rescue pruning under --meth (src/rescue_prune.h, rescue_prune_runs in
# src/bwamem_pair.cpp) must leave the alignment output byte-identical to the
# full-window rescue, on input classes rescue_prune_identity.sh's fixture does not
# hold. On x86 --meth pruning admits converted copies only by default, and nothing
# on AMD Zen 5 at the AVX-512BW tier (BWA3_RESCUE_PRUNE_METH_X86); this
# script exports it as 2 (converted copies and the relation) for every leg, and
# turning it on there moves more than the filter: an EM-seq run on converted copies
# keeps only its pass-1 banding (rescue_band_meth_on), a TAPS run filters under the relation and
# bands its pruned parents at pass 0 (band_parents), each OT / OB group's jobs are
# length-sorted (meth_sort), and the hit gate is the unbanded one where parents are
# not banded (rescue_prune_max_hits). Each picks between exact paths; this checks
# them end to end. Every leg is the SAME binary against a reference at the same
# options with every rescue shortcut off (REF_ENV, as in rescue_prune_identity.sh).
#
# The fixture is generated (no committed test data): three contigs and an ALT
# contig (<idxbase>.alt), with an exact 700 bp repeat present three times, a run of
# N and a single N in the reference, and an A/T-rich stretch of homopolymer runs.
# Fragments come from both strands (OT and OB), converted as directional EM-seq
# reads (C to T off CpG, CpG C kept at 80 %) for the EM-seq set and as TAPS reads
# (only methylated CpG C to T) for the TAPS set, with the same fragments and
# mismatches in both. Concordant pairs with inserts of 200-700 bp seed the
# insert-size distribution; the rescue pairs' mates are made unseedable by spaced
# mismatches, so they place only through mate rescue:
#   near-threshold mates (narrowed windows), mates unrelated to the reference
#   (proven failures), mates with an N, anchors and mates in the exact repeat
#   (identical windows rescued under both OT and OB, so the repeat reuse runs),
#   mates of 251 to 1024 bp (the 16-bit kernels), reads from the A/T-rich
#   homopolymer stretch (T-rich after conversion), overlapping mates (inserts of
#   160-280 bp), anchors within one insert of either end of every contig, on both
#   strands (the last contig's reverse half included), anchors near the
#   reference's N, and reads from the ALT contig.
#
# Legs, each against its reference:
#   EM-seq (--meth): the defaults at -t 4; BWA3_RESCUE_PRUNE_METH_X86=0, unset and 1;
#     BWA3_RESCUE_BAND_METH=0, =1, =3 and =2 (with every bandable hull banded);
#     BWA3_RESCUE_PRUNE_REL=2; BWA3_RESCUE_PRUNE_PROBE=0 and =1 (the latter also with
#     the hit gate open); BWA3_RESCUE_REPEAT=0;
#     BWA3_RESCUE_PRUNE_MAX_HITS=100000; -A 2; -k 25; and the defaults at
#     -t 1 and -t 16 under each of two -K chunk sizes (against a reference at that
#     -K: the chunk size changes the insert-size estimate).
#   TAPS (--meth=taps): the defaults; every bandable hull banded;
#     BWA3_RESCUE_PRUNE_METH_X86=0, unset and 1; BWA3_RESCUE_BAND_METH=0 and =2;
#     BWA3_RESCUE_REPEAT=0; BWA3_RESCUE_PRUNE_MAX_HITS=100000; -A 2.
#   With RESCUE_TIERS (a list of x86 tiers, e.g. "avx2 avx512bw"): the EM-seq and
#     TAPS defaults, TAPS with every bandable hull banded and EM-seq at -k 25 under
#     BWAMEM3_FORCE_TIER for each listed tier the host has (a tier above the host
#     is reported SKIP:).
#   At the AVX-512BW tier: the TAPS leg with every bandable hull banded and the
#     EM-seq BAND_METH=2 leg at BWA3_RESCUE_BAND_512=0, 82 and 100000000.
#
# Stats checks (BWA3_RESCUE_PRUNE_STATS=1), where the build has the SIMD filter
# (aarch64, and x86 with an avx2 or avx512bw floor) so the identities are not
# vacuous: every pruning leg filtered jobs; over the EM-seq legs, proven
# failures (b1), narrowed windows (b2), 16-bit jobs narrowed or proven to fail,
# and jobs answered from a repeat (reused); the EM-seq legs that prune on converted
# copies band nothing at BAND_METH=1 (aarch64's default), pass 1 alone at
# BAND_METH=3 (x86's default) and parents at BAND_METH=2;
# the TAPS legs narrow windows and, with every bandable hull banded, band parents;
# BAND_METH=0 bands nothing; REPEAT=0 reuses nothing; PROBE=0 turns no job away
# and PROBE=1 does (probe_full; never under the relation); on x86,
# BWA3_RESCUE_PRUNE_METH_X86=0 filters nothing and bands pass 1, at 1 EM-seq
# filters while TAPS does not, and unset (the host default, 1 or 0) EM-seq does
# one or the other while TAPS does not (aarch64 ignores it and prunes); and at BWA3_RESCUE_BAND_512=100000000 64-lane groups ran
# (groups512), none at 0.
#
# Inputs:
#   BWA_MEM3     — path to the bwa-mem3 binary under test
#   RESCUE_TIERS — optional: x86 tiers to force in addition (see above)
#   RESCUE_PRUNE_PYTHON_REQUIRED — optional; when non-empty, a missing python3 is a FAIL
#                  instead of a SKIP. CI sets it, so the step cannot go green unchecked.
set -euo pipefail
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
if ! command -v python3 > /dev/null 2>&1; then
    if [[ -n ${RESCUE_PRUNE_PYTHON_REQUIRED:-} ]]; then
        echo "FAIL: RESCUE_PRUNE_PYTHON_REQUIRED is set but python3 is not on PATH" >&2
        exit 1
    fi
    echo "SKIP: python3 not on PATH (it generates the fixture)"
    exit 0
fi

case "$BWA_MEM3" in
    /*) BIN="$BWA_MEM3" ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
[ -x "$BIN" ] || {
    echo "FAIL: BWA_MEM3 ($BIN) is not executable" >&2
    exit 1
}

# shellcheck source=test/framework/simd_tiers.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/simd_tiers.sh"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}

python3 - << 'PY' || fail "fixture generation failed"
import random
rnd = random.Random(20261118)

def rseq(n, w='ACGT'):
    return ''.join(rnd.choice(w) for _ in range(n))
def rc(s):
    c = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}
    return ''.join(c[b] for b in reversed(s))
def mism(b):
    return {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A', 'N': 'A'}[b]

# chr1: an exact 700 bp repeat at REP_A copied unchanged to two more places, a run
# of eight N and a single N (stored as N in the FASTA; the index records them as
# ambiguous).
REP_A, REP_LEN = 5000, 700
chr1 = list(rseq(40000))
for at in (15000, 25000):
    chr1[at:at + REP_LEN] = chr1[REP_A:REP_A + REP_LEN]
for i in range(30000, 30008):
    chr1[i] = 'N'
chr1[33000] = 'N'
chr1 = ''.join(chr1)
# chr2: random but for an A/T-rich stretch of homopolymer runs at 4000-7000.
LC_A, LC_LEN = 4000, 3000
lc = []
while sum(len(x) for x in lc) < LC_LEN:
    lc.append(rnd.choice('TTTTAAACG') * rnd.randint(1, 12))
chr2 = rseq(LC_A) + ''.join(lc)[:LC_LEN] + rseq(20000 - LC_A - LC_LEN)
# chr3, the last contig.
chr3 = rseq(9000)
# chr1_alt: an ALT haplotype of chr1:18000-21000, a substitution every 60 bases.
ALT_A, ALT_LEN = 18000, 3000
alt = list(chr1[ALT_A:ALT_A + ALT_LEN])
for i in range(30, ALT_LEN, 60):
    alt[i] = mism(alt[i])
alt = ''.join(alt)
contigs = [('chr1', chr1), ('chr2', chr2), ('chr3', chr3), ('chr1_alt', alt)]
with open('ref.fa', 'w') as f:
    for name, s in contigs:
        f.write('>%s\n' % name)
        for i in range(0, len(s), 80):
            f.write(s[i:i + 80] + '\n')
# <idxbase>.alt is a SAM file; bwa-mem3 reads only its first column.
with open('ref.fa.alt', 'w') as f:
    f.write('chr1_alt\t0\tchr1\t%d\t255\t%dM\t*\t0\t0\t*\t*\n' % (ALT_A + 1, ALT_LEN))
seqs = dict(contigs)

# Conversions draw from their own generator, so the EM-seq and TAPS sets get the same fragments,
# mismatches and N from rnd whatever each conversion draws.
crnd = random.Random(7)
def conv_em(f):
    # Directional EM-seq on the fragment's own strand: C to T, but a CpG C stays C at 80 %.
    o = list(f)
    for i, b in enumerate(f):
        if b == 'C':
            cpg = i + 1 < len(f) and f[i + 1] == 'G'
            if not (cpg and crnd.random() < 0.8) and crnd.random() < 0.99:
                o[i] = 'T'
    return ''.join(o)
def conv_taps(f):
    # TAPS: only a methylated CpG C (80 %) reads as T.
    o = list(f)
    for i, b in enumerate(f):
        if b == 'C' and i + 1 < len(f) and f[i + 1] == 'G' and crnd.random() < 0.8:
            o[i] = 'T'
    return ''.join(o)
def spaced_pos(n, lo=10, hi=13):
    # A substitution every lo-hi bases: no exact 19-mer survives, in four letters or three.
    out, i = [], rnd.randint(2, 8)
    while i < n:
        out.append(i)
        i += rnd.randint(lo, hi)
    return out

em1, em2, tp1, tp2 = [], [], [], []
def fq(name, s):
    return '@%s\n%s\n+\n%s\n' % (name, s, 'I' * len(s))
def pair(name, ctg, p, ins, l2=150, strand=None, kind='near', n_in_mate=False):
    """A fragment of ctg at [p, p + ins) from strand OT (top) or OB (bottom); read 1 is its
    first 150 bases and read 2 the reverse complement of its last l2, after conversion. kind:
    'conc' (both reads clean), 'near' (read 2 made unseedable by spaced substitutions),
    'unrel' (read 2 random); n_in_mate puts an N in read 2."""
    s = seqs[ctg]
    p = max(0, min(p, len(s) - ins))
    top = s[p:p + ins]
    if strand is None:
        strand = rnd.choice(('OT', 'OB'))
    frag = top if strand == 'OT' else rc(top)
    subs = spaced_pos(l2) if kind == 'near' else []
    unrel = rseq(l2) if kind == 'unrel' else None
    npos = rnd.randint(0, l2 - 1) if n_in_mate else -1
    for conv, o1, o2 in ((conv_em, em1, em2), (conv_taps, tp1, tp2)):
        f = conv(frag)
        r1, r2 = f[:150], list(unrel if unrel else rc(f)[:l2])
        for i in subs:
            r2[i] = mism(r2[i])
        if npos >= 0:
            r2[npos] = 'N'
        o1.append(fq(name, r1))
        o2.append(fq(name, ''.join(r2)))

records = []
def add(*a, **k):
    records.append((a, k))

# Concordant pairs, both strands, on chr1-chr3 (the insert-size distribution).
for k in range(320):
    ctg = rnd.choice(('chr1', 'chr1', 'chr2', 'chr3'))
    ins = rnd.randint(200, 700)
    add('c%d' % k, ctg, rnd.randint(0, len(seqs[ctg]) - ins), ins, kind='conc')
# Near-threshold, unrelated and N mates anywhere on chr1-chr3.
for k in range(120):
    ctg = rnd.choice(('chr1', 'chr2', 'chr3'))
    ins = rnd.randint(250, 650)
    add('n%d' % k, ctg, rnd.randint(0, len(seqs[ctg]) - ins), ins)
for k in range(60):
    ctg = rnd.choice(('chr1', 'chr2', 'chr3'))
    ins = rnd.randint(250, 650)
    add('u%d' % k, ctg, rnd.randint(0, len(seqs[ctg]) - ins), ins, kind='unrel')
for k in range(30):
    ctg = rnd.choice(('chr1', 'chr2', 'chr3'))
    ins = rnd.randint(250, 650)
    add('x%d' % k, ctg, rnd.randint(0, len(seqs[ctg]) - ins), ins, n_in_mate=True)
# The exact repeat, fragments inside it from both strands: the same mate rescued against three
# identical windows under each hypothesis.
for k in range(40):
    ins = rnd.randint(250, 500)
    add('e%d' % k, 'chr1', REP_A + rnd.randint(0, REP_LEN - ins), ins, strand=('OT', 'OB')[k % 2])
# Long mates: 251 to 1024 bp, past what an 8-bit kswv lane holds.
for k, l2 in enumerate([251, 260, 300, 400, 600, 800, 1024] * 6):
    ins = l2 + rnd.randint(60, 250)
    ctg = rnd.choice(('chr1', 'chr2'))
    add('l%d' % k, ctg, rnd.randint(0, len(seqs[ctg]) - ins), ins, l2=l2, strand=('OT', 'OB')[k % 2])
# The A/T-rich homopolymer stretch (T-rich once converted).
for k in range(40):
    ins = rnd.randint(250, 600)
    add('h%d' % k, 'chr2', LC_A + rnd.randint(0, LC_LEN - ins), ins)
# Overlapping mates.
for k in range(30):
    ins = rnd.randint(160, 280)
    ctg = rnd.choice(('chr1', 'chr2', 'chr3'))
    add('o%d' % k, ctg, rnd.randint(0, len(seqs[ctg]) - ins), ins)
# Anchors within one insert of either end of every contig, on both strands (on the last contig's
# reverse half too), and near the reference's N.
k = 0
for ctg in ('chr1', 'chr2', 'chr3', 'chr1_alt'):
    L = len(seqs[ctg])
    for strand in ('OT', 'OB'):
        for _ in range(4):
            ins = rnd.randint(250, 650)
            add('t%d' % k, ctg, rnd.randint(0, 60), ins, strand=strand)
            k += 1
            add('t%d' % k, ctg, L - ins - rnd.randint(0, 60), ins, strand=strand)
            k += 1
for k in range(20):
    ins = rnd.randint(250, 600)
    add('z%d' % k, 'chr1', rnd.choice((30004, 33000)) - rnd.randint(50, ins - 50), ins)
# Reads from the ALT contig.
for k in range(30):
    ins = rnd.randint(250, 600)
    add('a%d' % k, 'chr1_alt', rnd.randint(0, ALT_LEN - ins), ins)

# Mixed order, so every -K chunk has concordant pairs to estimate the insert size from.
rnd.shuffle(records)
for a, k in records:
    pair(*a, **k)
for name, recs in (('em1.fq', em1), ('em2.fq', em2), ('tp1.fq', tp1), ('tp2.fq', tp2)):
    with open(name, 'w') as f:
        f.write(''.join(recs))
PY

"$BIN" index ref.fa > /dev/null 2>&1 || fail "index nonzero exit"
"$BIN" index --meth --force ref.fa > /dev/null 2>&1 || fail "index --meth nonzero exit"

floor="$("$BIN" version 2>&1 | sed -n 's/^SIMD floor: \([a-z0-9]*\).*/\1/p' | head -1 || true)"
[ -n "$floor" ] || fail "could not read the SIMD floor from \`$BIN version\` (no 'SIMD floor: <tier>' line)"
case "$floor" in
    sse41 | sse42 | avx | scalar) has_simd=0 ;;
    *) has_simd=1 ;;
esac
host_tier=""
if simd_detect_tier "$BIN" 2> simd_tier.err; then host_tier="$SIMD_HOST_TIER"; fi

# The reference: every rescue shortcut and alternative kernel form off (rescue_prune_identity.sh's
# REF_ENV).
REF_ENV=(BWA3_RESCUE_PRUNE=0 BWA3_RESCUE_BAND=0 BWA3_RESCUE_DEDUP_SKIP=0 BWA3_RESCUE_SKIP_REUSE=0
    BWA3_RESCUE_POST_RB_INDEX=0 BWA3_RESCUE_REPEAT=0 BWA3_RESCUE_FSCAN=0 BWA3_RESCUE_USQADD=0 BWA3_RESCUE_ROWPAIR=0
    BWA3_RESCUE_LAZYQE=0 BWA3_RESCUE_SCORE2_BITS=0 BWA3_RESCUE_PADCOLS=0
    BWA3_RESCUE_QE_REVSCAN=0 BWA3_RESCUE_REG_INDEX=0 BWA3_RESCUE_LAZY=0 BWA3_RESCUE_KSWV_NARROW=0
    BWA3_RESCUE_ADDC=0 BWA3_RESCUE_ADDC512=0)

# x86 --meth pruning (BWA3_RESCUE_PRUNE_METH_X86, which aarch64 ignores) admits converted copies
# only by default, and nothing on AMD Zen 5 at the AVX-512BW tier. Every leg below runs with it at
# 2 (converted copies and the relation), so the --meth legs prune on x86 as they do on aarch64; the
# legs that set it to 0 check the unpruned x86 path, those at 1 that only the converted-copy runs
# prune, and those that set it to the empty string (unset: the host default) that it acts as 0 or
# as 1 does.
export BWA3_RESCUE_PRUNE_METH_X86=2

# run <stem> <read set: em or tp> <threads> <mem options...> -- <env...>
run() {
    local stem="$1" rs="$2" t="$3" opts=() envs=()
    shift 3
    while (($#)) && [ "$1" != -- ]; do
        opts+=("$1")
        shift
    done
    [ "${1:-}" = -- ] && shift
    envs=("$@")
    env BWA3_RESCUE_PRUNE_STATS=1 ${envs[@]+"${envs[@]}"} "$BIN" mem ${opts[@]+"${opts[@]}"} -t "$t" ref.fa \
        "${rs}1.fq" "${rs}2.fq" 2> "$stem.err" | grep -v '^@PG' > "$stem.sam" || fail "leg $stem nonzero exit"
    [ "$(grep -cv '^@' "$stem.sam" || true)" -gt 0 ] || fail "leg $stem produced no alignment records"
    if grep -q 'ignoring BWAMEM3_FORCE_TIER' "$stem.err"; then
        fail "the dispatcher ignored BWAMEM3_FORCE_TIER in $stem: $(grep 'ignoring BWAMEM3_FORCE_TIER' "$stem.err" | head -1)"
    fi
}
same() { # <reference stem> <leg stem>
    if ! cmp -s "$1.sam" "$2.sam"; then
        echo "FAIL: rescue leg $2 differs from its reference $1:" >&2
        diff "$1.sam" "$2.sam" | head -20 >&2 || true
        exit 1
    fi
}
# One field of a leg's [RESCUE_PRUNE] (p) or [RESCUE_BAND] (b) line, 0 when absent.
pf() { { grep '^\[RESCUE_PRUNE\]' "$1.err" || true; } | tr ' ' '\n' | sed -n "s/^$2=//p" | awk '{ v = $1 } END { print v + 0 }'; }
bf() { { grep '^\[RESCUE_BAND\]' "$1.err" || true; } | tr ' ' '\n' | sed -n "s/^$2=//p" | awk '{ v = $1 } END { print v + 0 }'; }
note=""
# Checks run only where pruning can run (has_simd); a build without the SIMD filter takes the
# reference's path everywhere and its identities hold trivially.
want() { # <condition description> <test...>
    local what="$1"
    shift
    [ "$has_simd" = 1 ] || return 0
    "$@" || fail "$what"
}
gt0() { [ "$1" -gt 0 ]; }
eq0() { [ "$1" -eq 0 ]; }
# The filter's own decisions on a leg: proven failures plus narrowed windows. A leg's jobs also
# count the jobs the sampled hit count (probe_full) and the hit gate keep in full, so jobs > 0 shows
# only that a leg reached the filter's entry; b1 + b2 > 0 shows the filter decided.
dec() { echo $(($(pf "$1" b1) + $(pf "$1" b2))); }
# The x86 --meth pruning mode a leg resolved (meth_x86= on its stats line; -1 on aarch64).
mode_is() { # <leg stem> <expected mode> <what>
    [ "$x86" = 1 ] || return 0
    local got
    got=$({ grep '^\[RESCUE_PRUNE\]' "$1.err" || true; } | tr ' ' '\n' | sed -n 's/^meth_x86=//p')
    want "$3 resolved BWA3_RESCUE_PRUNE_METH_X86 to '${got:-none}', not $2" [ "${got:-}" = "$2" ]
}
# On this fixture the sampled hit count and the hit gate keep every converted-copy job of a default
# EM-seq leg in full (b1 = b2 = 0), so an EM-seq leg shows its decisions on a companion run with
# both out of the way, which only choose between exact paths.
# decided <reference stem> <leg stem> <read set> <threads> <mem options...> [-- <env...>]: run the
# leg again with DEC_ENV as <leg stem>.dec, which must match the reference and decide jobs.
DEC_ENV=(BWA3_RESCUE_PRUNE_MAX_HITS=100000 BWA3_RESCUE_PRUNE_PROBE=0)
decided() {
    local ref="$1" stem="$2" args=() envs=()
    shift 2
    while (($#)) && [ "$1" != -- ]; do
        args+=("$1")
        shift
    done
    [ "${1:-}" = -- ] && shift
    envs=("$@")
    run "$stem.dec" "${args[@]}" -- ${envs[@]+"${envs[@]}"} "${DEC_ENV[@]}"
    same "$ref" "$stem.dec"
    want "$stem with the hit gate and the sampled hit count open: the filter decided no job (b1 + b2 = 0): $(grep RESCUE_PRUNE "$stem.dec.err" || true)" gt0 "$(dec "$stem.dec")"
}
x86=1
[ "$floor" = neon ] && x86=0

# --- EM-seq (--meth) ------------------------------------------------------------
run em.full em 4 --meth -- "${REF_ENV[@]}"
run em em 4 --meth
same em.full em
want "EM-seq default leg filtered no job: $(grep RESCUE_PRUNE em.err || true)" gt0 "$(pf em jobs)"
decided em.full em em 4 --meth
mode_is em 2 "EM-seq default leg (the script's 2)"
# On top of converted-copy pruning pass 1 is banded by default on x86 only (BWA3_RESCUE_BAND_METH:
# 1 on aarch64, 3 on x86), and no parent is.
if [ "$floor" = neon ]; then
    want "EM-seq default leg banded pass 1 on top of converted-copy pruning on aarch64" eq0 "$(bf em pass1_banded)"
else
    want "EM-seq default leg banded no pass-1 job on top of converted-copy pruning on x86" gt0 "$(bf em pass1_banded)"
fi
want "EM-seq default leg banded parents on top of converted-copy pruning" eq0 "$(bf em banded_parents)"
em_b1=$(pf em b1) em_b2=$(pf em b2) em_16=$(($(pf em b1_16) + $(pf em b2_16))) em_reused=$(pf em reused)

# x86 --meth pruning off: set to 0 (mx0); and empty (mxd), which reads as unset and takes the host
# default: 1 (EM-seq filters, as em.mx1 below) or 0 (as mx0).
for sfx in mx0 mxd; do
    val=0
    what="BWA3_RESCUE_PRUNE_METH_X86=0"
    if [ "$sfx" = mxd ]; then
        val=""
        what="BWA3_RESCUE_PRUNE_METH_X86 unset"
    fi
    run "em.$sfx" em 4 --meth -- BWA3_RESCUE_PRUNE_METH_X86="$val"
    same em.full "em.$sfx"
    if [ "$x86" = 1 ] && [ "$sfx" = mxd ] && [ "$(pf em.mxd jobs)" -gt 0 ]; then
        note="$note; EM-seq with $what acts as 1"
        mode_is em.mxd 1 "EM-seq with $what, which filtered,"
        decided em.full em.mxd em 4 --meth -- BWA3_RESCUE_PRUNE_METH_X86=
    elif [ "$x86" = 1 ]; then
        [ "$sfx" = mxd ] && note="$note; EM-seq with $what acts as 0"
        mode_is "em.$sfx" 0 "EM-seq with $what, which filtered nothing,"
        want "EM-seq with $what filtered jobs on x86" eq0 "$(pf "em.$sfx" jobs)"
        want "EM-seq with $what banded no pass-1 job on x86" gt0 "$(bf "em.$sfx" pass1_banded)"
    else
        want "EM-seq with $what filtered no job on aarch64, which ignores it" gt0 "$(pf "em.$sfx" jobs)"
        decided em.full "em.$sfx" em 4 --meth -- BWA3_RESCUE_PRUNE_METH_X86="$val"
    fi
done

# At 1 the knob admits converted-copy runs only: EM-seq prunes, TAPS (the relation) does not.
run em.mx1 em 4 --meth -- BWA3_RESCUE_PRUNE_METH_X86=1
same em.full em.mx1
want "EM-seq with BWA3_RESCUE_PRUNE_METH_X86=1 filtered no job" gt0 "$(pf em.mx1 jobs)"
decided em.full em.mx1 em 4 --meth -- BWA3_RESCUE_PRUNE_METH_X86=1
mode_is em.mx1 1 "EM-seq with BWA3_RESCUE_PRUNE_METH_X86=1"

run em.bm0 em 4 --meth -- BWA3_RESCUE_BAND_METH=0
same em.full em.bm0
want "EM-seq BAND_METH=0 filtered no job" gt0 "$(pf em.bm0 jobs)"
decided em.full em.bm0 em 4 --meth -- BWA3_RESCUE_BAND_METH=0
want "EM-seq BAND_METH=0 banded" eq0 "$(($(bf em.bm0 banded_parents) + $(bf em.bm0 pass1_banded)))"

run em.bm1 em 4 --meth -- BWA3_RESCUE_BAND_METH=1
same em.full em.bm1
want "EM-seq BAND_METH=1 filtered no job" gt0 "$(pf em.bm1 jobs)"
decided em.full em.bm1 em 4 --meth -- BWA3_RESCUE_BAND_METH=1
want "EM-seq BAND_METH=1 banded on top of converted-copy pruning" eq0 "$(($(bf em.bm1 banded_parents) + $(bf em.bm1 pass1_banded)))"

run em.bm3 em 4 --meth -- BWA3_RESCUE_BAND_METH=3 BWA3_RESCUE_BAND_COST=100000000
same em.full em.bm3
want "EM-seq BAND_METH=3 filtered no job" gt0 "$(pf em.bm3 jobs)"
decided em.full em.bm3 em 4 --meth -- BWA3_RESCUE_BAND_METH=3 BWA3_RESCUE_BAND_COST=100000000
want "EM-seq BAND_METH=3 banded no pass-1 job" gt0 "$(bf em.bm3 pass1_banded)"
want "EM-seq BAND_METH=3 banded parents on top of converted-copy pruning" eq0 "$(bf em.bm3 banded_parents)"

run em.bm2 em 4 --meth -- BWA3_RESCUE_BAND_METH=2 BWA3_RESCUE_BAND_COST=100000000
same em.full em.bm2
want "EM-seq BAND_METH=2 banded no parent" gt0 "$(bf em.bm2 banded_parents)"
want "EM-seq BAND_METH=2 decided no job" gt0 "$(dec em.bm2)"

run em.rel2 em 4 --meth -- BWA3_RESCUE_PRUNE_REL=2
same em.full em.rel2
want "EM-seq PRUNE_REL=2 narrowed no window" gt0 "$(pf em.rel2 b2)"

# The sampled hit count in front of the filter (converted copies): off, and with a threshold
# of 1 % of the hit gate, which keeps nearly every sampled window in full.
run em.pr0 em 4 --meth -- BWA3_RESCUE_PRUNE_PROBE=0
same em.full em.pr0
want "EM-seq PROBE=0 filtered no job" gt0 "$(pf em.pr0 jobs)"
want "EM-seq PROBE=0 turned jobs away" eq0 "$(pf em.pr0 probe_full)"
decided em.full em.pr0 em 4 --meth -- BWA3_RESCUE_PRUNE_PROBE=0
run em.pr1 em 4 --meth -- BWA3_RESCUE_PRUNE_PROBE=1
same em.full em.pr1
run em.mh.pr1 em 4 --meth -- BWA3_RESCUE_PRUNE_MAX_HITS=100000 BWA3_RESCUE_PRUNE_PROBE=1
same em.full em.mh.pr1
want "EM-seq PROBE=1 turned no job away" gt0 "$(pf em.pr1 probe_full)"
want "EM-seq MAX_HITS=100000 PROBE=1 turned no job away" gt0 "$(pf em.mh.pr1 probe_full)"
want "EM-seq MAX_HITS=100000 PROBE=1 decided no job" gt0 "$(dec em.mh.pr1)"

run em.rep0 em 4 --meth -- BWA3_RESCUE_REPEAT=0
same em.full em.rep0
want "EM-seq REPEAT=0 filtered no job" gt0 "$(pf em.rep0 jobs)"
want "EM-seq REPEAT=0 answered jobs from a repeat" eq0 "$(pf em.rep0 reused)"
decided em.full em.rep0 em 4 --meth -- BWA3_RESCUE_REPEAT=0

# x86 scores a group with no narrowed window unsorted; 0 sorts every group, as aarch64 (which
# ignores it) does. Order only, so there is no counter to check; the output must match.
run em.ss0 em 4 --meth -- BWA3_RESCUE_METH_SORT_SKIP=0
same em.full em.ss0
run em.mh.ss0 em 4 --meth -- BWA3_RESCUE_METH_SORT_SKIP=0 BWA3_RESCUE_PRUNE_MAX_HITS=100000
same em.full em.mh.ss0

run em.mh em 4 --meth -- BWA3_RESCUE_PRUNE_MAX_HITS=100000
same em.full em.mh
want "EM-seq MAX_HITS=100000 filtered no job" gt0 "$(pf em.mh jobs)"
want "EM-seq MAX_HITS=100000 decided no job" gt0 "$(dec em.mh)"
# On this small fixture the converted copies' hit gate sends every default-leg job to the full
# window (b1 = b2 = 0), so the filter's decisions, 16-bit ones included, show past the gate.
em_b1=$((em_b1 + $(pf em.mh b1))) em_b2=$((em_b2 + $(pf em.mh b2)))
em_16=$((em_16 + $(pf em.mh b1_16) + $(pf em.mh b2_16)))

run em_ab.full em 4 --meth -A 2 -- "${REF_ENV[@]}"
run em_ab em 4 --meth -A 2
same em_ab.full em_ab
want "EM-seq -A 2 filtered no job" gt0 "$(pf em_ab jobs)"
decided em_ab.full em_ab em 4 --meth -A 2
em_b1=$((em_b1 + $(pf em_ab b1))) em_b2=$((em_b2 + $(pf em_ab b2)))
em_16=$((em_16 + $(pf em_ab b1_16) + $(pf em_ab b2_16)))

# -k 25: the AVX-512BW seed-length gate applies only without --meth, so this prunes at every tier.
run em_k25.full em 4 --meth -k 25 -- "${REF_ENV[@]}"
run em_k25 em 4 --meth -k 25
same em_k25.full em_k25
want "EM-seq -k 25 filtered no job (kswv tier '$host_tier')" gt0 "$(pf em_k25 jobs)"
decided em_k25.full em_k25 em 4 --meth -k 25

# Threads and chunk size: the defaults at -t 1 and -t 16 against a reference at the same -K.
for K in 60000 100000000; do
    run "em_K$K.full" em 4 --meth -K "$K" -- "${REF_ENV[@]}"
    for t in 1 16; do
        run "em_K$K.t$t" em "$t" --meth -K "$K"
        same "em_K$K.full" "em_K$K.t$t"
        want "EM-seq -K $K -t $t filtered no job" gt0 "$(pf "em_K$K.t$t" jobs)"
        decided "em_K$K.full" "em_K$K.t$t" em "$t" --meth -K "$K"
    done
done

want "no proven-failure (B1) rescue job over the EM-seq legs" gt0 "$em_b1"
want "no narrowed (B2) rescue window over the EM-seq legs" gt0 "$em_b2"
want "no 16-bit EM-seq rescue job proven to fail or narrowed (the long mates and -A 2 stopped reaching the filter, or the hit gate stopped them at MAX_HITS=100000)" gt0 "$em_16"
note="$note; EM-seq: jobs=$(pf em jobs) b1=$em_b1 b2=$em_b2 16-bit=$em_16 reused=$em_reused"

# --- TAPS (--meth=taps): the filter under the exact relation ---------------------
run tp.full tp 4 --meth=taps -- "${REF_ENV[@]}"
run tp tp 4 --meth=taps
same tp.full tp
want "TAPS default leg filtered no job" gt0 "$(pf tp jobs)"
want "TAPS default leg decided no job" gt0 "$(dec tp)"
want "TAPS default leg narrowed no window" gt0 "$(pf tp b2)"
want "TAPS default leg banded no pass-1 job" gt0 "$(bf tp pass1_banded)"
tp_reused=$(pf tp reused)

run tp.band tp 4 --meth=taps -- BWA3_RESCUE_BAND_COST=100000000
same tp.full tp.band
want "TAPS with every bandable hull banded banded no parent" gt0 "$(bf tp.band banded_parents)"
want "TAPS with every bandable hull banded decided no job" gt0 "$(dec tp.band)"

# x86 --meth pruning off for TAPS: set to 0 (mx0), and empty (mxd), which reads as unset and takes
# the host default, 1 or 0: neither prunes the relation.
for sfx in mx0 mxd; do
    val=0
    what="BWA3_RESCUE_PRUNE_METH_X86=0"
    if [ "$sfx" = mxd ]; then
        val=""
        what="BWA3_RESCUE_PRUNE_METH_X86 unset"
    fi
    run "tp.$sfx" tp 4 --meth=taps -- BWA3_RESCUE_PRUNE_METH_X86="$val"
    same tp.full "tp.$sfx"
    if [ "$x86" = 1 ]; then
        want "TAPS with $what filtered jobs on x86" eq0 "$(pf "tp.$sfx" jobs)"
        want "TAPS with $what banded no pass-1 job on x86" gt0 "$(bf "tp.$sfx" pass1_banded)"
    else
        want "TAPS with $what filtered no job on aarch64, which ignores it" gt0 "$(pf "tp.$sfx" jobs)"
        want "TAPS with $what decided no job on aarch64, which ignores it" gt0 "$(dec "tp.$sfx")"
    fi
done

run tp.mx1 tp 4 --meth=taps -- BWA3_RESCUE_PRUNE_METH_X86=1
same tp.full tp.mx1
if [ "$x86" = 1 ]; then
    want "TAPS with BWA3_RESCUE_PRUNE_METH_X86=1 filtered jobs on x86 (1 leaves the relation out)" eq0 "$(pf tp.mx1 jobs)"
    want "TAPS with BWA3_RESCUE_PRUNE_METH_X86=1 banded no pass-1 job on x86" gt0 "$(bf tp.mx1 pass1_banded)"
else
    want "TAPS with BWA3_RESCUE_PRUNE_METH_X86=1 filtered no job on aarch64, which ignores it" gt0 "$(pf tp.mx1 jobs)"
    want "TAPS with BWA3_RESCUE_PRUNE_METH_X86=1 decided no job on aarch64, which ignores it" gt0 "$(dec tp.mx1)"
fi

run tp.bm0 tp 4 --meth=taps -- BWA3_RESCUE_BAND_METH=0
same tp.full tp.bm0
want "TAPS BAND_METH=0 filtered no job" gt0 "$(pf tp.bm0 jobs)"
want "TAPS BAND_METH=0 decided no job" gt0 "$(dec tp.bm0)"
want "TAPS BAND_METH=0 banded" eq0 "$(($(bf tp.bm0 banded_parents) + $(bf tp.bm0 pass1_banded)))"

run tp.bm2 tp 4 --meth=taps -- BWA3_RESCUE_BAND_METH=2 BWA3_RESCUE_BAND_COST=100000000
same tp.full tp.bm2
want "TAPS BAND_METH=2 banded no parent" gt0 "$(bf tp.bm2 banded_parents)"
want "TAPS BAND_METH=2 decided no job" gt0 "$(dec tp.bm2)"

run tp.rep0 tp 4 --meth=taps -- BWA3_RESCUE_REPEAT=0
same tp.full tp.rep0
want "TAPS REPEAT=0 answered jobs from a repeat" eq0 "$(pf tp.rep0 reused)"
want "TAPS REPEAT=0 decided no job" gt0 "$(dec tp.rep0)"

run tp.pr1 tp 4 --meth=taps -- BWA3_RESCUE_PRUNE_PROBE=1
same tp.full tp.pr1
want "TAPS PROBE=1 turned jobs away (the relation is never sampled)" eq0 "$(pf tp.pr1 probe_full)"
want "TAPS PROBE=1 decided no job" gt0 "$(dec tp.pr1)"

run tp.mh tp 4 --meth=taps -- BWA3_RESCUE_PRUNE_MAX_HITS=100000
same tp.full tp.mh
want "TAPS MAX_HITS=100000 filtered no job" gt0 "$(pf tp.mh jobs)"
want "TAPS MAX_HITS=100000 decided no job" gt0 "$(dec tp.mh)"

run tp_ab.full tp 4 --meth=taps -A 2 -- "${REF_ENV[@]}"
run tp_ab tp 4 --meth=taps -A 2
same tp_ab.full tp_ab
want "TAPS -A 2 filtered no job" gt0 "$(pf tp_ab jobs)"
want "TAPS -A 2 decided no job" gt0 "$(dec tp_ab)"

want "no rescue job was answered from an identical earlier job's result (the repeat copies under OT and OB)" \
    gt0 "$((em_reused + tp_reused))"
note="$note; TAPS: jobs=$(pf tp jobs) b2=$(pf tp b2) banded_parents=$(bf tp.band banded_parents) reused=$tp_reused"

# --- Forced x86 tiers --------------------------------------------------------------
if [ -n "${RESCUE_TIERS:-}" ]; then
    [ -n "$host_tier" ] || fail "could not detect the host SIMD tier: $(cat simd_tier.err)"
    host_rank="$(simd_tier_rank "$host_tier")"
    case "$host_tier" in neon | scalar) fail "RESCUE_TIERS is set but the host tier '$host_tier' is not an x86 tier" ;; esac
    ran=""
    for tier in $RESCUE_TIERS; do
        case "$tier" in avx2 | avx512bw) ;; *) fail "RESCUE_TIERS names an unknown x86 tier '$tier'" ;; esac
        if [ "$(simd_tier_rank "$tier")" -gt "$host_rank" ]; then
            echo "SKIP: tier $tier is above this host's ($host_tier); not forced"
            continue
        fi
        run "em.$tier" em 4 --meth -- BWAMEM3_FORCE_TIER="$tier"
        same em.full "em.$tier"
        run "em_k25.$tier" em 4 --meth -k 25 -- BWAMEM3_FORCE_TIER="$tier"
        same em_k25.full "em_k25.$tier"
        run "tp.$tier" tp 4 --meth=taps -- BWAMEM3_FORCE_TIER="$tier"
        same tp.full "tp.$tier"
        run "tp.band.$tier" tp 4 --meth=taps -- BWAMEM3_FORCE_TIER="$tier" BWA3_RESCUE_BAND_COST=100000000
        same tp.full "tp.band.$tier"
        want "EM-seq under BWAMEM3_FORCE_TIER=$tier filtered no job" gt0 "$(pf "em.$tier" jobs)"
        want "EM-seq -k 25 under BWAMEM3_FORCE_TIER=$tier filtered no job" gt0 "$(pf "em_k25.$tier" jobs)"
        want "TAPS under BWAMEM3_FORCE_TIER=$tier filtered no job" gt0 "$(pf "tp.$tier" jobs)"
        want "TAPS under BWAMEM3_FORCE_TIER=$tier decided no job" gt0 "$(dec "tp.$tier")"
        want "TAPS fully banded under BWAMEM3_FORCE_TIER=$tier decided no job" gt0 "$(dec "tp.band.$tier")"
        decided em.full "em.$tier" em 4 --meth -- BWAMEM3_FORCE_TIER="$tier"
        decided em_k25.full "em_k25.$tier" em 4 --meth -k 25 -- BWAMEM3_FORCE_TIER="$tier"
        want "TAPS under BWAMEM3_FORCE_TIER=$tier banded no parent" gt0 "$(bf "tp.band.$tier" banded_parents)"
        if [ "$tier" = "$host_tier" ]; then ran="$ran $tier(host tier)"; else ran="$ran $tier"; fi
    done
    [ -n "$ran" ] || fail "RESCUE_TIERS='$RESCUE_TIERS' left no tier to force on this host ($host_tier)"
    note="$note; forced tiers:$ran"
fi

# --- The 64-lane AVX-512BW band kernel (rb_band512_pct) -----------------------------
if [ "$host_tier" = avx512bw ] && [ "$has_simd" = 1 ]; then
    g_on=0 g_off=0
    for v in 0 82 100000000; do
        run "tp.b512_$v" tp 4 --meth=taps -- BWA3_RESCUE_BAND_COST=100000000 BWA3_RESCUE_BAND_512="$v"
        same tp.full "tp.b512_$v"
        run "em.b512_$v" em 4 --meth -- BWA3_RESCUE_BAND_METH=2 BWA3_RESCUE_BAND_COST=100000000 BWA3_RESCUE_BAND_512="$v"
        same em.full "em.b512_$v"
        g=$(($(bf "tp.b512_$v" groups512) + $(bf "em.b512_$v" groups512)))
        case "$v" in
            0) g_off=$g ;;
            100000000) g_on=$g ;;
        esac
    done
    [ "$g_off" -eq 0 ] || fail "BWA3_RESCUE_BAND_512=0 still ran $g_off 64-lane band groups"
    [ "$g_on" -gt 0 ] || fail "BWA3_RESCUE_BAND_512=100000000 ran no 64-lane band group"
    note="$note; 64-lane band groups at BWA3_RESCUE_BAND_512=100000000: $g_on"
fi

# --- The AVX-512BW u8 additive --meth code (BWA3_RESCUE_ADDC512) ----------------------
# Its default is per CPU (on for AMD Zen 4 and Zen 5, off elsewhere), so the reference (ADDC512=0) and the default
# legs leave one setting unexercised end to end on any one host: run both, against the reference.
if [ "$host_tier" = avx512bw ]; then
    for v in 0 1; do
        run "em.addc512_$v" em 4 --meth -- BWA3_RESCUE_ADDC512="$v"
        same em.full "em.addc512_$v"
        run "tp.addc512_$v" tp 4 --meth=taps -- BWA3_RESCUE_ADDC512="$v"
        same tp.full "tp.addc512_$v"
    done
    note="$note; BWA3_RESCUE_ADDC512 0 and 1"
fi

if [ "$has_simd" = 0 ]; then
    echo "PASS: rescue_prune_meth_identity (every --meth leg == its reference$note)"
    echo "SKIP: pruning does not run in this build (SIMD floor $floor, below the SIMD filter's avx2); its non-vacuity checks were skipped"
    exit 0
fi
echo "PASS: rescue_prune_meth_identity (every --meth leg == its reference, SIMD floor $floor, kswv tier ${host_tier:-?}$note)"
