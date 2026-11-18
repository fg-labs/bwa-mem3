#!/usr/bin/env bash
# test/regression/meth_s1_text_identity.sh
#
# --meth seeding compares a unique match with the seed text read through the
# ORIGINAL reference's pac (FMI_search::set_meth_s1_text), since the seed
# index's own pac is not loaded. The seed text there is the original contig
# under a per-copy conversion (G->A for the "r" copy, C->T for the "f" copy),
# except inside the seed index's ambiguous runs, whose random bases only the
# seed pac holds: a compare that reaches one goes back to stepping the FM walk.
#
# Checks, on a generated three-contig reference with N runs inside a contig, at
# a contig's end and at the next contig's start, plus a repeated block:
#   - the compare is on by default (the -v 4 line) and off under
#     BWA3_METH_S1_TEXT=0;
#   - records are byte-identical with it on and off, single- and paired-end, at
#     -t 1 and -t 4, and on reads that run into the N runs;
#   - a malformed BWA3_METH_S1_TEXT is reported and the default kept;
#   - an original index whose ambiguous runs differ from the seed index's (a
#     stale rebuild, same names and lengths) turns the compare off with a
#     warning at default verbosity, and records equal the stepped walk's.
#
# Env: BWA_MEM3 (binary under test). Needs python3.
set -euo pipefail
if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
command -v python3 > /dev/null 2>&1 || {
    echo "SKIP: python3 not on PATH (fixture generation)"
    exit 0
}
case "$BWA_MEM3" in
    /*) BIN="$BWA_MEM3" ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
[[ -x "$BIN" ]] || {
    echo "FAIL: BWA_MEM3 ($BIN) is not executable" >&2
    exit 1
}

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}

python3 - << 'PY'
import random
rnd = random.Random(20261118)
def rand_seq(n):
    return ''.join(rnd.choice('ACGT') for _ in range(n))
rep = rand_seq(400)                       # a block present twice (multi-hit seeds)
c1 = rand_seq(6000) + 'N' * 50 + rand_seq(3000) + rep + rand_seq(2000) + 'NNNNN'
c2 = 'N' * 30 + rand_seq(4000) + 'n' * 7 + 'acgt' * 10 + rand_seq(3000) + rep + rand_seq(1500)
c3 = rand_seq(5000) + 'RYK' + rand_seq(5000)
ctgs = [('chrA', c1), ('chrB', c2), ('chrC', c3)]
with open('ref.fa', 'w') as f:
    for name, s in ctgs:
        f.write('>%s\n' % name)
        for i in range(0, len(s), 70):
            f.write(s[i:i + 70] + '\n')

comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
def rc(s):
    return ''.join(comp[b] for b in reversed(s))
def fill(s):                              # a read base over an N run: any base
    return ''.join(b if b in 'ACGT' else rnd.choice('ACGT') for b in s.upper())
def convert(s, frm, to):                  # most, not all, sites converted
    return ''.join(to if b == frm and rnd.random() < 0.9 else b for b in s)
def mutate(s):                            # an occasional real mismatch
    s = list(s)
    for i in range(len(s)):
        if rnd.random() < 0.01:
            s[i] = rnd.choice('ACGT')
    return ''.join(s)

L, INS = 100, 300
r1, r2, se = [], [], []
q = 'I' * L
holes = []
for ci, (name, s) in enumerate(ctgs):
    for i, b in enumerate(s):
        if b.upper() not in 'ACGT':
            holes.append((ci, i))
for k in range(1500):
    ci = rnd.randrange(3)
    s = ctgs[ci][1]
    if k % 4 == 0 and holes:              # start next to an N run
        hc, hp = holes[rnd.randrange(len(holes))]
        ci, s = hc, ctgs[hc][1]
        p = max(0, min(len(s) - INS, hp - rnd.randrange(INS)))
    else:
        p = rnd.randrange(len(s) - INS)
    frag = fill(s[p:p + INS])
    if rnd.random() < 0.5:                # OT: R1 C->T forward, R2 its mate
        a, b = frag[:L], rc(frag[-L:])
    else:                                 # OB: the bottom strand
        bot = rc(frag)
        a, b = bot[:L], rc(bot[-L:])
    a = mutate(convert(a, 'C', 'T'))
    b = mutate(convert(b, 'G', 'A'))
    r1.append('@p%d\n%s\n+\n%s\n' % (k, a, q))
    r2.append('@p%d\n%s\n+\n%s\n' % (k, b, q))
    se.append('@s%d\n%s\n+\n%s\n' % (k, a, q))
open('r1.fq', 'w').write(''.join(r1))
open('r2.fq', 'w').write(''.join(r2))
open('se.fq', 'w').write(''.join(se))
PY
[[ -s r1.fq && -s se.fq ]] || fail "fixture generation failed"
"$BIN" index --meth ref.fa > index.log 2>&1 || {
    cat index.log >&2
    fail "index --meth exited nonzero"
}

# records() <out> <env value or ""> <mem args...>: SAM records (no @ lines).
records() {
    local out=$1 val=$2
    shift 2
    local rc=0
    if [[ -n "$val" ]]; then
        BWA3_METH_S1_TEXT="$val" "$BIN" mem --meth "$@" > "$out.sam" 2> "$out.err" || rc=$?
    else
        env -u BWA3_METH_S1_TEXT "$BIN" mem --meth "$@" > "$out.sam" 2> "$out.err" || rc=$?
    fi
    [[ $rc -eq 0 ]] || {
        cat "$out.err" >&2
        fail "mem --meth $* (BWA3_METH_S1_TEXT=${val:-unset}) exited $rc"
    }
    grep -v '^@' "$out.sam" > "$out.rec" || true
    [[ -s "$out.rec" ]] || fail "mem --meth $* wrote no records"
}

# The compare is on by default, and off under BWA3_METH_S1_TEXT=0.
records on_v4 "" -v 4 -t 1 ref.fa se.fq
grep -q 'seed text compare: on (original pac)' on_v4.err \
    || fail "-v 4 does not report the --meth seed text compare as on"
records off_v4 0 -v 4 -t 1 ref.fa se.fq
if grep -q 'seed text compare' off_v4.err; then
    fail "BWA3_METH_S1_TEXT=0 still reports the seed text compare"
fi
echo "ok: on by default, off under BWA3_METH_S1_TEXT=0"

for t in 1 4; do
    records se_on "" -t "$t" ref.fa se.fq
    records se_off 0 -t "$t" ref.fa se.fq
    cmp -s se_on.rec se_off.rec || fail "single-end records differ on vs off at -t $t"
    records pe_on 1 -t "$t" ref.fa r1.fq r2.fq
    records pe_off 0 -t "$t" ref.fa r1.fq r2.fq
    cmp -s pe_on.rec pe_off.rec || fail "paired-end records differ on vs off at -t $t"
    echo "ok: records identical on vs off at -t $t ($(wc -l < pe_on.rec | tr -d ' ') PE, $(wc -l < se_on.rec | tr -d ' ') SE)"
done

# A malformed value is reported and the default (on) kept.
records bad yes -v 4 -t 1 ref.fa se.fq
grep -q 'ignoring BWA3_METH_S1_TEXT=yes (expected 0 or 1)' bad.err \
    || fail "a malformed BWA3_METH_S1_TEXT is not reported"
grep -q 'seed text compare: on (original pac)' bad.err \
    || fail "a malformed BWA3_METH_S1_TEXT does not keep the default"
cmp -s bad.rec on_v4.rec || fail "records under a malformed BWA3_METH_S1_TEXT differ from the default"
echo "ok: a malformed value is reported and the default kept"
# A stale original next to the seed index: the original rebuilt with plain
# `index` from the same contigs with two N runs added (same names and
# lengths). Its ambiguous runs no longer line up with the seed index's, so the
# compare is refused, with the reason at default verbosity, and records equal
# the stepped walk's.
mkdir stale
python3 - << 'PY'
seqs, name = {}, None
order = []
for line in open('ref.fa'):
    line = line.strip()
    if line.startswith('>'):
        name = line[1:]
        order.append(name)
        seqs[name] = []
    else:
        seqs[name].append(line)
with open('stale/ref.fa', 'w') as f:
    for n in order:
        s = ''.join(seqs[n])
        if n == 'chrA':
            s = s[:2000] + 'N' * 50 + s[2050:]
        if n == 'chrC':
            s = s[:1000] + 'N' * 50 + s[1050:]
        f.write('>%s\n' % n)
        for i in range(0, len(s), 70):
            f.write(s[i:i + 70] + '\n')
PY
"$BIN" index stale/ref.fa > stale/index.log 2>&1 || {
    cat stale/index.log >&2
    fail "index of the stale original exited nonzero"
}
cp ref.fa.meth.* stale/
records stale_on "" -t 1 stale/ref.fa se.fq
grep -q "seed text compare off: the original reference's ambiguous runs differ from the seed index's" stale_on.err \
    || fail "a stale original's ambiguous runs do not turn the compare off with a warning"
records stale_off 0 -t 1 stale/ref.fa se.fq
cmp -s stale_on.rec stale_off.rec || fail "records differ on vs off with a stale original"
echo "ok: a stale original turns the compare off with a warning; records identical"
echo "PASS: meth_s1_text_identity"
