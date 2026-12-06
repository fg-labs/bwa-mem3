#!/usr/bin/env bash
# test/regression/rescue_lazy_identity.sh
#
# Lazy rescue score2 (BWA3_RESCUE_LAZY, default on) must leave the output
# byte-identical to computing score2 eagerly (BWA3_RESCUE_LAZY=0), and must be
# off under --meth, under the --alt-project developer trace and at an insertion
# gap open of 0, the three cases mem_pe_lazy_on excludes:
#
#   default PE         -> lazy on where pass-0 banding runs; the stats must show
#                         rescued regions inserted with score2 pending, or the
#                         identity would be vacuous
#   --alt-project      -> lazy on, in keep-alt and in primary mode (the lift
#                         runs before rescue and reads no csub); the stats must
#                         show score2 pending. The primary leg also compares the
#                         demoted-end count on stderr
#   --alt-project primary -U 0 on a demoting fixture
#                      -> the demoted-end count must not count a redone pair
#                         twice. This leg has its own fixture (below): an end
#                         whose only full hit is on an ALT contig with no usable
#                         .alt line is demoted (unmapped, OA:Z), and its weak
#                         primary-assembly hit (below -T) anchors the rescue of
#                         an unseedable mate that is left pending; -U 0 writes
#                         the pair unpaired, so the end stays demoted. With
#                         inline reads off such pairs are redone, and the count
#                         of every lazy leg must equal the eager one, which must
#                         be positive
#   --alt-project with BWAMEM3_ALT_PROJECT_TRACE
#                      -> lazy off: no pending score2, output identical to
#                         BWA3_RESCUE_LAZY=0 (the trace prints raw csub values
#                         and would trace a redone pair twice)
#   -u on an ALT index -> lazy on, without --alt-project: every XB entry prints
#                         its hit's MAPQ, which for a non-ALT hit listed under an
#                         ALT record reads its csub, so a pending score2 there
#                         must be computed. The leg has its own fixture (below):
#                         such hits are rescued, left pending, and never emitted
#                         themselves (-P, and -T above their score), so only XB
#                         reads them
#   --meth             -> lazy off: no pending score2, output identical to
#                         BWA3_RESCUE_LAZY=0. Also with every bandable --meth
#                         rescue parent banded (BWA3_RESCUE_BAND_METH=2
#                         BWA3_RESCUE_BAND_COST=100000000), where banded parents
#                         would otherwise leave score2 pending: the lazy resolver
#                         recomputes score2 with the run's scoring, not the
#                         conversion matrix the parent was banded under, and
#                         aborts on the mismatch
#   -O 6,0 -E 1,6      -> lazy off: no pending score2, output identical to
#                         BWA3_RESCUE_LAZY=0, with rescue parents pruned (an
#                         insertion extend of 6 keeps pruning on; the check
#                         counts only where some were, as lazy score2 would
#                         plan those). The pending score2 is computed by
#                         ksw_align2, which is not exact at an insertion gap
#                         open of 0 (rb_lazy_s2_ok). The leg has its own pairs
#                         (below), whose unseedable mates also carry short
#                         insertions, so lazy score2 there would abort
#                         ("ksw_align2 disagrees with the banded result")
#
# The lazy legs compute a pending score2 where the emit reads it (inline reads):
# no pair may be redone. The legs that leave score2 pending (default PE, the
# three --alt-project primary-assembly legs, -u) also run with inline reads off
# (BWA3_RESCUE_LAZY_INLINE=0, the fallback: a pair whose emit read one is
# snapshotted and redone at the end of its chunk), with BWA3_RESCUE_LAZY_SCALAR=0
# (every flush of pending score2 jobs through the batched kernel) and at a value
# above any flush size (every flush one job at a time through the scalar
# kernel); both must equal the eager output. Wherever lazy score2 runs, each of
# those legs must leave score2 pending and compute some, and each redo leg must
# redo some pair, or its identity would be vacuous.
#
# Each comparison runs at -t 1 and -t 4, @PG excluded. The fixture is generated
# (no committed test data): a 60 kb reference with a block present three times
# and a 2 kb ALT haplotype of one of its regions (<idxbase>.alt), concordant FR
# pairs to seed the insert-size distribution, and rescue pairs whose mate is
# made unseedable by spaced mismatches, some drawn from the ALT haplotype; the
# --meth legs use the same pairs as directional bisulfite reads, and the -O 6,0
# leg its own pairs on the same reference, with insertions in the rescued mates.
#
# Pass-0 banding, which is what leaves score2 pending, runs where the build has
# the SIMD band kernel (aarch64, and x86 with an avx2 or avx512bw floor) and the
# x86 cost gate admits it. The AVX-512BW kswv tier's default gate bands nothing,
# so lazy score2 never runs there; on such a host every leg runs at the avx2 tier
# (BWAMEM3_FORCE_TIER=avx2), where it does. Below an avx2 floor the non-vacuity
# checks are reported SKIP:. The --meth "lazy off" check can only fail where a
# --meth rescue parent is banded, which x86 never does: the methband leg must
# report banded parents for it to count, and it is reported SKIP: where it bands
# none. The identities run everywhere.
#
# Inputs:
#   BWA_MEM3 — path to the bwa-mem3 binary under test
#   RESCUE_LAZY_REQUIRED — optional; when non-empty, every SKIP: this host should
#     not need is a FAIL instead: a missing python3, no lazy score2 at all (a
#     floor below avx2), and, on an aarch64 (neon) build, a methband leg that
#     banded no --meth parent. CI sets it, so the step cannot go green unchecked.
set -euo pipefail
if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
# skip <message>: SKIP: on stdout, or FAIL under RESCUE_LAZY_REQUIRED.
skip() {
    if [[ -n ${RESCUE_LAZY_REQUIRED:-} ]]; then
        echo "FAIL: RESCUE_LAZY_REQUIRED is set: $*" >&2
        exit 1
    fi
    echo "SKIP: $*"
}
if ! command -v python3 > /dev/null 2>&1; then
    skip "python3 not on PATH (it generates the fixture)"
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
rnd = random.Random(20261117)
L = 60000
ref = ''.join(rnd.choice('ACGT') for _ in range(L))
def mism(b):
    return {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[b]
# A block present three times, each copy diverged at its own phase, so an anchor
# inside it rescues the same mate once per copy.
DUP, DUP_LEN = 10000, 600
for at, phase in ((30000, 50), (45000, 25)):
    dup = list(ref[DUP:DUP+DUP_LEN])
    for i in range(phase, DUP_LEN, 100):
        dup[i] = mism(dup[i])
    ref = ref[:at] + ''.join(dup) + ref[at+DUP_LEN:]
# An ALT haplotype of chrA:20001-22000 with a substitution every 120 bases.
ALT_AT, ALT_LEN = 20000, 2000
alt = list(ref[ALT_AT:ALT_AT+ALT_LEN])
for i in range(60, ALT_LEN, 120):
    alt[i] = mism(alt[i])
alt = ''.join(alt)
with open('ref.fa', 'w') as f:
    for name, s in (('chrA', ref), ('chrA_alt1', alt)):
        f.write('>%s\n' % name)
        for i in range(0, len(s), 80):
            f.write(s[i:i+80] + '\n')
with open('ref.fa.alt', 'w') as f:
    f.write('chrA_alt1\t0\tchrA\t%d\t60\t%dM\t*\t0\t0\t*\t*\n' % (ALT_AT + 1, ALT_LEN))

def rc(s):
    c = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}
    return ''.join(c[b] for b in reversed(s))
def unseedable(m):
    m = list(m)
    i = rnd.randint(3, 10)
    while i < len(m):
        m[i] = mism(m[i])
        i += rnd.randint(14, 17)
    return ''.join(m)

RL, INS = 150, 400
r1, r2 = [], []
def pair(name, anchor, mate):
    r1.append('@%s\n%s\n+\n%s\n' % (name, anchor, 'I' * len(anchor)))
    r2.append('@%s\n%s\n+\n%s\n' % (name, rc(mate), 'I' * len(mate)))
for k in range(400):
    p = rnd.randint(0, L - INS - 1)
    pair('c%d' % k, ref[p:p+RL], ref[p+INS-RL:p+INS])
for k in range(300):
    p = rnd.randint(0, L - INS - 1)
    pair('r%d' % k, ref[p:p+RL], unseedable(ref[p+INS-RL:p+INS]))
for k in range(60):
    p = DUP + rnd.randint(0, DUP_LEN - INS)
    pair('d%d' % k, ref[p:p+RL], unseedable(ref[p+INS-RL:p+INS]))
for k in range(200):
    p = rnd.randint(0, ALT_LEN - INS - 1)
    pair('a%d' % k, alt[p:p+RL], unseedable(alt[p+INS-RL:p+INS]))
with open('r1.fq', 'w') as f: f.write(''.join(r1))
with open('r2.fq', 'w') as f: f.write(''.join(r2))
def conv(recs, f, t):
    out = []
    for r in recs:
        name, seq, plus, qual = r.split('\n')[:4]
        out.append('%s\n%s\n%s\n%s\n' % (name, seq.replace(f, t), plus, qual))
    return ''.join(out)
with open('m1.fq', 'w') as f: f.write(conv(r1, 'C', 'T'))
with open('m2.fq', 'w') as f: f.write(conv(r2, 'G', 'A'))

# The -O 6,0 leg's fixture, on ref.fa with its own generator (the other legs'
# reads are unchanged): concordant pairs, and rescue pairs whose unseedable mate
# also carries 1 to 4 extra bases at about 3% of positions. ksw_align2 misses
# some of those insertions at an insertion gap open of 0, so lazy score2 there
# would abort ("ksw_align2 disagrees with the banded result") or change csub.
irnd = random.Random(20261206)
def with_insertions(m):
    out = []
    for b in m:
        out.append(b)
        if irnd.random() < 0.03:
            out.extend(irnd.choice('ACGT') for _ in range(irnd.randint(1, 4)))
    return ''.join(out)
r1, r2 = [], []
for k in range(400):
    p = irnd.randint(0, L - INS - 1)
    pair('c%d' % k, ref[p:p+RL], ref[p+INS-RL:p+INS])
for k in range(600):
    p = irnd.randint(0, L - INS - 1)
    pair('i%d' % k, ref[p:p+RL], with_insertions(unseedable(ref[p+INS-RL:p+INS])))
with open('i1.fq', 'w') as f: f.write(''.join(r1))
with open('i2.fq', 'w') as f: f.write(''.join(r2))

# The -u leg's fixture. Each x pair's mate R differs from its true locus by 6
# spaced mismatches (unseedable: only rescue finds it, score 71), and the rescue
# window also holds D, a 7-mismatch copy of R (unseedable, score 70), so the
# rescued region's score2 is 70, not -1. An ALT contig holds Y, R with 3
# mismatches (seedable, score 86), so the non-ALT hit (71 >= 0.8 * 86) is listed
# in XB under the emitted ALT record, with a MAPQ read from its csub.
rnd = random.Random(20261118)
XL, XRL, XINS = 80000, 101, 350
xref = [rnd.choice('ACGT') for _ in range(XL)]
xs, chunks = [], []
for k in range(120):
    p = 1000 + k * 600
    q = p + XINS - XRL
    R = xref[q:q+XRL]
    for i in range(8, XRL, 16):
        R[i] = mism(R[i])
    D = R[:]
    for i in range(0, XRL, 16):
        D[i] = mism(D[i])
    xref[q+160:q+160+XRL] = D
    Y = R[:]
    for i in (25, 50, 75):
        Y[i] = mism(Y[i])
    fl = ''.join(rnd.choice('ACGT') for _ in range(400))
    chunks.append(fl[:200] + ''.join(Y) + fl[200:])
    xs.append((p, ''.join(R)))
xref = ''.join(xref)
xalt = ''.join(chunks)
with open('xb.fa', 'w') as f:
    for name, s in (('chrA', xref), ('chrA_alt1', xalt)):
        f.write('>%s\n' % name)
        for i in range(0, len(s), 80):
            f.write(s[i:i+80] + '\n')
with open('xb.fa.alt', 'w') as f:
    f.write('chrA_alt1\t0\tchrA\t20001\t60\t%dM\t*\t0\t0\t*\t*\n' % len(xalt))
r1, r2 = [], []
for k in range(500):
    ins = int(rnd.gauss(XINS, 35))
    p = rnd.randint(0, XL - ins - 1)
    pair('c%d' % k, xref[p:p+XRL], xref[p+ins-XRL:p+ins])
for k, (p, R) in enumerate(xs):
    pair('x%d' % k, xref[p:p+XRL], R)
with open('x1.fq', 'w') as f: f.write(''.join(r1))
with open('x2.fq', 'w') as f: f.write(''.join(r2))

# The demoting fixture. chrA_alt1 is an ALT haplotype with a usable .alt line,
# so --alt-project has something to lift; chrA_alt2 is novel sequence whose .alt
# line is unmapped, so its hits are never lifted. Each m pair's first end is a
# chrA_alt2 segment (its only full hit, dropped under primary) whose first 24
# bases are also planted on chrA (a weak hit below -T, which anchors rescue),
# and its mate is an unseedable copy of chrA 400 bp on, found only by rescue.
rnd = random.Random(20261202)
DL, AL = 60000, 6000
dref = [rnd.choice('ACGT') for _ in range(DL)]
alt2 = ''.join(rnd.choice('ACGT') for _ in range(AL))
dem = []
for k in range(60):
    a = rnd.randint(0, AL - RL - 1)
    seg = alt2[a:a+RL]
    at = 2000 + k * 900
    dref[at:at+24] = list(seg[:24])
    dem.append((seg, at))
dref = ''.join(dref)
alt1 = list(dref[56000:58000])
for i in range(60, 2000, 120):
    alt1[i] = mism(alt1[i])
alt1 = ''.join(alt1)
with open('dm.fa', 'w') as f:
    for name, s in (('chrA', dref), ('chrA_alt1', alt1), ('chrA_alt2', alt2)):
        f.write('>%s\n' % name)
        for i in range(0, len(s), 80):
            f.write(s[i:i+80] + '\n')
with open('dm.fa.alt', 'w') as f:
    f.write('chrA_alt1\t0\tchrA\t56001\t60\t2000M\t*\t0\t0\t*\t*\n')
    f.write('chrA_alt2\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n')
r1, r2 = [], []
for k in range(400):
    p = rnd.randint(0, DL - INS - 1)
    pair('c%d' % k, dref[p:p+RL], dref[p+INS-RL:p+INS])
for k, (seg, at) in enumerate(dem):
    pair('m%d' % k, seg, unseedable(dref[at+INS-RL:at+INS]))
with open('d1.fq', 'w') as f: f.write(''.join(r1))
with open('d2.fq', 'w') as f: f.write(''.join(r2))
PY

cp ref.fa mref.fa
"$BIN" index ref.fa > /dev/null 2>&1 || fail "index nonzero exit"
"$BIN" index xb.fa > /dev/null 2>&1 || fail "index xb.fa nonzero exit"
"$BIN" index dm.fa > /dev/null 2>&1 || fail "index dm.fa nonzero exit"
"$BIN" index --meth mref.fa > /dev/null 2>&1 || fail "index --meth nonzero exit"

# run_leg <stem> <threads> <idx> <fq1> <fq2> <env assignment or -> [mem options...]
run_leg() {
    local stem="$1" t="$2" idx="$3" f1="$4" f2="$5" envs="$6"
    shift 6
    local -a e=(BWA3_RESCUE_PRUNE_STATS=1 ${LEG_ENV[@]+"${LEG_ENV[@]}"})
    [ "$envs" = - ] || e+=("$envs")
    env "${e[@]}" "$BIN" mem "$@" -t "$t" "$idx" "$f1" "$f2" 2> "$stem.err" \
        | grep -v '^@PG' > "$stem.sam" || fail "leg $stem nonzero exit"
    [ "$(grep -cv '^@' "$stem.sam" || true)" -gt 0 ] || fail "leg $stem produced no alignment records"
}
# pending <err-file> -> lazy_pending from the [RESCUE_PRUNE] line
pending() {
    local v
    v="$(sed -n 's/^\[RESCUE_PRUNE\] .* lazy_pending=\([0-9]*\) .*/\1/p' "$1" | tail -n 1)"
    [ -n "$v" ] || fail "$1: no lazy_pending counter on the [RESCUE_PRUNE] line"
    echo "$v"
}

# redone <err-file> -> lazy_pairs (pairs redone) from the [RESCUE_PRUNE] line
redone() {
    local v
    v="$(sed -n 's/^\[RESCUE_PRUNE\] .*[[:space:]]lazy_pairs=\([0-9][0-9]*\).*/\1/p' "$1" | tail -n 1)"
    [ -n "$v" ] || fail "$1: no lazy_pairs counter on the [RESCUE_PRUNE] line"
    echo "$v"
}

# computed <err-file> -> lazy_score2 (pending values computed) from the [RESCUE_PRUNE] line
computed() {
    local v
    v="$(sed -n 's/^\[RESCUE_PRUNE\] .*[[:space:]]lazy_score2=\([0-9][0-9]*\).*/\1/p' "$1" | tail -n 1)"
    [ -n "$v" ] || fail "$1: no lazy_score2 counter on the [RESCUE_PRUNE] line"
    echo "$v"
}

# banded <err-file> -> banded_parents from the [RESCUE_BAND] line
banded() {
    local v
    v="$(sed -n 's/^\[RESCUE_BAND\] .*banded_parents=\([0-9][0-9]*\).*/\1/p' "$1" | tail -n 1)"
    [ -n "$v" ] || fail "$1: no banded_parents counter on the [RESCUE_BAND] line"
    echo "$v"
}

# pruned <err-file> -> b2 (rescue windows narrowed to a hull) from the [RESCUE_PRUNE] line
pruned() {
    local v
    v="$(sed -n 's/^\[RESCUE_PRUNE\] .*[[:space:]]b2=\([0-9][0-9]*\).*/\1/p' "$1" | tail -n 1)"
    [ -n "$v" ] || fail "$1: no b2 counter on the [RESCUE_PRUNE] line"
    echo "$v"
}

# demoted <err-file> -> the --alt-project primary demoted-end count
demoted() {
    local v
    v="$(sed -n 's/.*alt-project primary: \([0-9][0-9]*\) read end.*/\1/p' "$1" | tail -n 1)"
    [ -n "$v" ] || fail "$1: no --alt-project primary demoted-end count"
    echo "$v"
}

floor="$("$BIN" version 2>&1 | sed -n 's/^SIMD floor: \([a-z0-9]*\).*/\1/p' | head -1 || true)"
[ -n "$floor" ] || fail "could not read the SIMD floor from \`$BIN version\`"
host_tier=""
if simd_detect_tier "$BIN" 2> simd_tier.err; then host_tier="$SIMD_HOST_TIER"; fi
if [ "$host_tier" = avx512bw ]; then
    # The AVX-512BW kswv tier's default cost gate bands no pass-0 parent, so lazy
    # score2 never runs there: run every leg at the avx2 tier instead.
    export BWAMEM3_FORCE_TIER=avx2
    echo "NOTE: kswv tier avx512bw bands no pass-0 parent, so every leg runs at BWAMEM3_FORCE_TIER=avx2"
fi
expect_lazy=1
case "$floor" in sse41 | sse42 | avx | scalar) expect_lazy=0 ;; esac

total=0
total_inline=0
total_batched=0
total_scalar=0
for t in 1 4; do
    for mode in plain alt altpri altdem alttrace altxb meth methband ins0; do
        LEG_ENV=()
        case "$mode" in
            plain) idx=ref.fa f1=r1.fq f2=r2.fq opts=() ;;
            alt) idx=ref.fa f1=r1.fq f2=r2.fq opts=(--alt-project keep-alt) ;;
            altpri) idx=ref.fa f1=r1.fq f2=r2.fq opts=(--alt-project primary) ;;
            altdem) idx=dm.fa f1=d1.fq f2=d2.fq opts=(--alt-project primary -U 0) ;;
            alttrace)
                idx=ref.fa f1=r1.fq f2=r2.fq opts=(--alt-project keep-alt)
                LEG_ENV=(BWAMEM3_ALT_PROJECT_TRACE=r1)
                ;;
            altxb) idx=xb.fa f1=x1.fq f2=x2.fq opts=(-u -P -T 80) ;;
            meth) idx=mref.fa f1=m1.fq f2=m2.fq opts=(--meth) ;;
            methband)
                idx=mref.fa f1=m1.fq f2=m2.fq opts=(--meth)
                LEG_ENV=(BWA3_RESCUE_BAND_METH=2 BWA3_RESCUE_BAND_COST=100000000)
                ;;
            ins0) idx=ref.fa f1=i1.fq f2=i2.fq opts=(-O "6,0" -E "1,6") ;;
        esac
        tag="$mode.t$t"
        run_leg "lazy.$tag" "$t" "$idx" "$f1" "$f2" - "${opts[@]+"${opts[@]}"}"
        run_leg "eager.$tag" "$t" "$idx" "$f1" "$f2" BWA3_RESCUE_LAZY=0 "${opts[@]+"${opts[@]}"}"
        if ! cmp -s "eager.$tag.sam" "lazy.$tag.sam"; then
            echo "FAIL: lazy score2 differs from eager score2 ($tag):" >&2
            diff "eager.$tag.sam" "lazy.$tag.sam" | head -20 >&2 || true
            exit 1
        fi
        pl="$(pending "lazy.$tag.err")"
        pe="$(pending "eager.$tag.err")"
        [ "$pe" -eq 0 ] || fail "BWA3_RESCUE_LAZY=0 left score2 pending ($tag: lazy_pending=$pe)"
        case "$mode" in
            plain)
                [ "$expect_lazy" -eq 0 ] || [ "$pl" -gt 0 ] \
                    || fail "no score2 left pending in the default PE leg ($tag): the identity is vacuous"
                total=$((total + pl))
                ;;
            alt | altpri | altdem)
                grep -q "alt-project: 1 ALT contigs" "lazy.$tag.err" \
                    || fail "--alt-project did not load the lift table ($tag)"
                [ "$expect_lazy" -eq 0 ] || [ "$pl" -gt 0 ] \
                    || fail "no score2 left pending under --alt-project ($tag): the identity is vacuous"
                total=$((total + pl))
                if [ "$mode" != alt ]; then
                    de="$(demoted "eager.$tag.err")"
                    dl="$(demoted "lazy.$tag.err")"
                    [ "$dl" = "$de" ] \
                        || fail "--alt-project primary demoted-end count differs ($tag): lazy $dl, eager $de"
                    [ "$mode" = altpri ] || [ "$de" -gt 0 ] \
                        || fail "the demoting fixture demoted no read end ($tag): the count check is vacuous"
                fi
                ;;
            alttrace)
                grep -q '^\[alt-project-trace\]' "lazy.$tag.err" || fail "the ALT trace printed nothing ($tag)"
                [ "$pl" -eq 0 ] || fail "lazy score2 ran under the --alt-project trace ($tag: lazy_pending=$pl)"
                ;;
            altxb)
                # Non-vacuity: the rescued non-ALT hits reach XB with the MAPQ
                # their score2 gives (71 vs 70: a single digit, not 60).
                n_xb="$(grep -c 'XB:Z:chrA,-[0-9]*,101M,6,71,[0-9];' "lazy.$tag.sam" || true)"
                [ "$n_xb" -gt 0 ] || fail "no rescued non-ALT hit in XB with a score2-derived MAPQ ($tag)"
                [ "$expect_lazy" -eq 0 ] || [ "$pl" -gt 0 ] \
                    || fail "no score2 left pending in the -u leg ($tag): the identity is vacuous"
                ;;
            meth) [ "$pl" -eq 0 ] || fail "lazy score2 ran under --meth ($tag: lazy_pending=$pl)" ;;
            methband)
                # Only a banded --meth parent could be left pending, so the check
                # counts only where this leg banded one (aarch64; x86 never bands
                # --meth).
                [ "$pl" -eq 0 ] || fail "lazy score2 ran under --meth ($tag: lazy_pending=$pl)"
                bp="$(banded "lazy.$tag.err")"
                if [ "$bp" -gt 0 ]; then
                    echo "PASS: no score2 pending with $bp --meth rescue parents banded ($tag)"
                elif [ "$floor" = neon ]; then
                    skip "--meth lazy-off check ($tag): no --meth rescue parent was banded"
                else
                    echo "SKIP: --meth lazy-off check ($tag): floor=$floor bands no --meth rescue parent, so lazy_pending=0 holds regardless"
                fi
                ;;
            ins0)
                # Lazy score2 would plan the pruned (B2) 8-bit parents lazily, so
                # the check counts only where this leg pruned some.
                [ "$pl" -eq 0 ] || fail "lazy score2 ran at insertion gap open 0 ($tag: lazy_pending=$pl)"
                np="$(pruned "lazy.$tag.err")"
                if [ "$expect_lazy" -eq 0 ]; then
                    skip "-O 6,0 -E 1,6 lazy-off check ($tag): floor=$floor bands no rescue parent"
                elif [ "$np" -gt 0 ]; then
                    echo "PASS: no score2 pending at -O 6,0 -E 1,6 with $np rescue parents pruned ($tag)"
                else
                    fail "no rescue parent was pruned at -O 6,0 -E 1,6 ($tag): the lazy-off check is vacuous"
                fi
                ;;
        esac
        pr="$(redone "lazy.$tag.err")"
        [ "$pr" -eq 0 ] || fail "inline score2 reads redid $pr pairs ($tag)"
        echo "PASS: lazy == eager score2 ($tag); lazy_pending=$pl"
        case "$mode" in
            plain | alt | altpri | altdem | altxb)
                ci="$(computed "lazy.$tag.err")"
                [ "$expect_lazy" -eq 0 ] || [ "$ci" -gt 0 ] \
                    || fail "inline reads computed no pending score2 ($tag): the identity is vacuous"
                total_inline=$((total_inline + ci))
                LEG_ENV+=(BWA3_RESCUE_LAZY_INLINE=0)
                for v in 0 1000000000; do
                    run_leg "lazy$v.$tag" "$t" "$idx" "$f1" "$f2" "BWA3_RESCUE_LAZY_SCALAR=$v" "${opts[@]+"${opts[@]}"}"
                    if ! cmp -s "eager.$tag.sam" "lazy$v.$tag.sam"; then
                        echo "FAIL: lazy score2 at BWA3_RESCUE_LAZY_SCALAR=$v differs from eager score2 ($tag):" >&2
                        diff "eager.$tag.sam" "lazy$v.$tag.sam" | head -20 >&2 || true
                        exit 1
                    fi
                    if [ "$expect_lazy" -eq 1 ]; then
                        [ "$(computed "lazy$v.$tag.err")" -gt 0 ] && [ "$(redone "lazy$v.$tag.err")" -gt 0 ] \
                            || fail "BWA3_RESCUE_LAZY_SCALAR=$v computed no score2 or redid no pair ($tag): the identity is vacuous"
                    fi
                    case "$mode" in
                        altpri | altdem)
                            # A redone pair's first emit is discarded: its demoted
                            # ends must not be counted twice.
                            dv="$(demoted "lazy$v.$tag.err")"
                            [ "$dv" = "$de" ] \
                                || fail "--alt-project primary demoted-end count differs at BWA3_RESCUE_LAZY_SCALAR=$v ($tag): lazy $dv, eager $de"
                            ;;
                    esac
                done
                total_batched=$((total_batched + $(computed "lazy0.$tag.err")))
                total_scalar=$((total_scalar + $(computed "lazy1000000000.$tag.err")))
                echo "PASS: redone lazy score2 through the batched and through the scalar kernel == eager ($tag)"
                ;;
        esac
    done
done
if [ "$expect_lazy" -eq 1 ]; then
    [ "$total" -gt 0 ] || fail "no rescued region was left with score2 pending in the default and --alt-project legs -- the identity is vacuous"
    echo "PASS: default and --alt-project legs left $total rescued score2 values pending"
    [ "$total_inline" -gt 0 ] && [ "$total_batched" -gt 0 ] && [ "$total_scalar" -gt 0 ] \
        || fail "a lazy leg computed no pending score2 (inline $total_inline, batched $total_batched, scalar $total_scalar) -- its identity is vacuous"
    echo "PASS: pending score2 values computed: $total_inline inline, $total_batched through the batched kernel, $total_scalar through the scalar kernel"
else
    skip "pending-score2 non-vacuity (floor=$floor: no pass-0 banding below avx2)"
fi
