#!/usr/bin/env bash
# test/regression/contig_edge_placement.sh
#
# Reads at a contig's start or end must be placed where they came from, with a
# record that agrees with itself. bwa-mem2 2.x places 150 bp reads cut 1 to 15
# bases into the first contig of a small reference at POS 1 as `150M`, AS 150
# and an NM near 110: its compressed suffix-array lookup drops the offset of an
# LF walk that reaches the sentinel row (fg-labs/bwa-mem3#469, which
# compat_sa_sentinel.sh pins on phix). bwa-mem3 reports the offset by default
# and under --compat=bwa-mem, and reproduces the drop under --compat=bwa-mem2.
#
# Fixture (generated, seeded): a reference of three contigs (80 kb, 5 kb,
# 40 kb), and reads:
#   x_*  exact 150 bp copies from offsets 0..15 of every contig and from its
#        last bases, both strands (expected POS in the name, NM 0)
#   h_*  1..130 junk bases followed by the contig's first bases (hang off the
#        start), both strands
#   e_*  the contig's last bases followed by 1..130 junk bases (hang off the end)
#   j_*  150 junk bases; p_* 60 contig bases then 90 junk
# and pairs whose read 1 is one of the near-start or hanging reads and whose
# read 2 lies downstream (u_*: read 2 made unseedable), pairs (v_*) whose read 2
# is an unseedable copy of the contig start (after h junk bases) and whose read 1
# lies downstream on the reverse strand, so read 2 can only place through mate
# rescue at the contig start, after 400 concordant pairs that seed the
# insert-size distribution.
#
# Asserts, SE and PE, at -t 1 and -t 4, by default and under --compat=bwa-mem:
#   * no mapped record starts before POS 1 or ends past its contig;
#   * every x_* read has a mapped primary record (read 1, or SE) at its offset on
#     its contig with NM 0: an unmapped or missing one fails too;
#   * every h_*/e_* read with at most 120 junk bases (30 or more contig bases)
#     has a mapped primary record (read 1, or SE) on its contig at POS 1 (h_) or
#     at its first contig base (e_); the 130-junk-base reads may stay unmapped;
#   * mate rescue places the unseedable read 2 of every v_* pair: each must be
#     mapped, on its contig, within 16 bases of its start;
#   * no primary record's NM exceeds a quarter of its aligned bases.
# Under --compat=bwa-mem2 the SE run must still respect the contig bounds, and
# must show the documented drop -- an x_* read near the first contig's start at
# POS 1 with a nonzero NM -- which is what proves the fixture reaches the
# sentinel walk (non-vacuity for the default-mode checks).
#
# Inputs:
#   BWA_MEM3 — path to the bwa-mem3 binary under test
#   CONTIG_EDGE_PYTHON_REQUIRED — optional; when non-empty, a missing python3 is
#     a FAIL instead of a SKIP. CI sets it, so the step cannot go green unchecked.
set -euo pipefail
if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
if ! command -v python3 > /dev/null 2>&1; then
    if [[ -n ${CONTIG_EDGE_PYTHON_REQUIRED:-} ]]; then
        echo "FAIL: CONTIG_EDGE_PYTHON_REQUIRED is set but python3 is not on PATH" >&2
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

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}

python3 - << 'PY' || fail "fixture generation failed"
import random
rnd = random.Random(2)
lens = (80000, 5000, 40000)
ctgs = [('c%d' % (i + 1), ''.join(rnd.choice('ACGT') for _ in range(L))) for i, L in enumerate(lens)]
with open('ref.fa', 'w') as f:
    for n, s in ctgs:
        f.write('>%s\n' % n)
        for i in range(0, len(s), 60):
            f.write(s[i:i+60] + '\n')
def rc(s):
    return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
def junk(n):
    return ''.join(rnd.choice('ACGT') for _ in range(n))
def mism(b):
    return {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[b]
def unseedable(m):
    m = list(m)
    i = rnd.randint(3, 10)
    while i < len(m):
        m[i] = mism(m[i])
        i += rnd.randint(14, 17)
    return ''.join(m)
RL = 150
se = []
for n, s in ctgs:
    L = len(s)
    for off in list(range(16)) + [L - RL - 3, L - RL - 1, L - RL]:
        se.append(('x_%s_%d_f' % (n, off + 1), s[off:off+RL]))
        se.append(('x_%s_%d_r' % (n, off + 1), rc(s[off:off+RL])))
    for h in (1, 5, 11, 20, 40, 75, 100, 120, 130):
        se.append(('h_%s_%d_f' % (n, h), junk(h) + s[:RL-h]))
        se.append(('h_%s_%d_r' % (n, h), rc(junk(h) + s[:RL-h])))
        se.append(('e_%s_%d_f' % (n, h), s[L-(RL-h):] + junk(h)))
        se.append(('e_%s_%d_r' % (n, h), rc(s[L-(RL-h):] + junk(h))))
for k in range(100):
    se.append(('j_%d' % k, junk(RL)))
    p = rnd.randint(0, lens[0] - RL)
    se.append(('p_%d' % k, ctgs[0][1][p:p+60] + junk(90)))
with open('se.fq', 'w') as f:
    for n, s in se:
        f.write('@%s\n%s\n+\n%s\n' % (n, s, 'I' * len(s)))

INS = 400
r1, r2 = [], []
def pair(name, a, b):
    r1.append('@%s\n%s\n+\n%s\n' % (name, a, 'I' * len(a)))
    r2.append('@%s\n%s\n+\n%s\n' % (name, rc(b), 'I' * len(b)))
c1 = ctgs[0][1]
for k in range(400):
    p = rnd.randint(0, lens[0] - INS - 1)
    pair('c%d' % k, c1[p:p+RL], c1[p+INS-RL:p+INS])
for n, s in ctgs:
    for off in range(16):
        pair('x_%s_%d_f' % (n, off + 1), s[off:off+RL], s[off+INS-RL:off+INS])
        pair('u_%s_%d' % (n, off + 1), s[off:off+RL], unseedable(s[off+INS-RL:off+INS]))
    for h in (1, 5, 11, 20, 40, 75, 100):
        pair('h_%s_%d' % (n, h), junk(h) + s[:RL-h], s[INS-RL-h:INS-h])
        # read 2 at the start, made unseedable: it places only through mate rescue.
        # pair() reverse-complements read 2, so passing it reverse-complemented
        # leaves it on the forward strand at the contig start; read 1 is the
        # reverse strand downstream, which makes the pair FR (mates swapped).
        pair('v_%s_%d' % (n, h), rc(s[INS-RL:INS]), rc(unseedable(junk(h) + s[:RL-h])))
with open('pe1.fq', 'w') as f: f.write(''.join(r1))
with open('pe2.fq', 'w') as f: f.write(''.join(r2))
PY

cat > check.py << 'PY'
import re, sys
# check.py <ref.fa> <sam> <mode: strict|bounds> <read-1 or SE fastq>
#   -> prints PROBLEM lines and a summary
fa, sam, mode, fq = sys.argv[1:5]
lens, name = {}, None
for l in open(fa):
    if l.startswith('>'):
        name = l[1:].split()[0]
        lens[name] = 0
    else:
        lens[name] += len(l.strip())
# Every x_* read of the input must come back as a mapped primary read-1 (or SE)
# record at its offset: an unmapped or missing one is as wrong as a misplaced one.
# The same for the h_*/e_* reads with at most 120 junk bases (read 1, or SE),
# and, in a PE run, for the read 2 of every v_* pair (placed by mate rescue).
want_x, want_he, want_v = set(), set(), set()
with open(fq) as f:
    for i, l in enumerate(f):
        if i % 4:
            continue
        q = l[1:].split()[0]
        if q.startswith('x_'):
            want_x.add(q)
        elif q[:2] in ('h_', 'e_') and int(q.split('_')[2]) <= 120:
            want_he.add(q)
        elif q.startswith('v_'):
            want_v.add(q)
seen_x, seen_he, seen_v = set(), set(), set()
probs = drop = n = v_mapped = 0
for l in open(sam):
    if l[0] == '@':
        continue
    f = l.rstrip('\n').split('\t')
    flag = int(f[1])
    q = f[0]
    first = not flag & 0x80                        # read 1, or SE
    if q.startswith('x_') and first and not flag & 0x900:
        seen_x.add(q)
        if flag & 4 and mode == 'strict':
            probs += 1
            print('PROBLEM unmapped exact read:', q)
    if flag & 4:
        continue
    n += 1
    if q.startswith('v_') and not first and not flag & 0x900:
        seen_v.add(q)
        v_mapped += 1                              # read 2 placed by mate rescue
        # at its contig's start; a few bases past it where an unseedable
        # mismatch near the start is clipped
        if mode == 'strict' and (f[2] != q.split('_')[1] or int(f[3]) > 16):
            probs += 1
            print('PROBLEM rescued near-start mate misplaced:', q, f[2], f[3], f[5])
    rn, pos, cig = f[2], int(f[3]), f[5]
    ops = re.findall(r'(\d+)([MIDNSHP=X])', cig)
    span = sum(int(x) for x, o in ops if o in 'MDN=X')
    alen = sum(int(x) for x, o in ops if o in 'MI=X')
    tags = dict((t[:2], t[5:]) for t in f[11:])
    nm = int(tags.get('NM', '0'))
    primary = not flag & 0x900
    if pos < 1 or pos + span - 1 > lens[rn]:
        probs += 1
        print('PROBLEM out of contig bounds:', '\t'.join(f[:9]))
    if q in want_he and primary and first:         # h_: POS 1; e_: the first contig base
        seen_he.add(q)
        c, h = q.split('_')[1], int(q.split('_')[2])
        want_pos = 1 if q[0] == 'h' else lens[c] - (150 - h) + 1
        if mode == 'strict' and (rn != c or pos != want_pos):
            probs += 1
            print('PROBLEM misplaced hanging read:', q, rn, pos, cig, 'expected', c, want_pos)
    if q.startswith('x_') and primary and first:   # read 1 (or SE) carries the offset
        _, c, p, _s = q.split('_')
        if rn != c or pos != int(p) or nm != 0:
            if rn == 'c1' and c == 'c1' and 2 <= int(p) <= 16 and pos == 1 and nm > 0:
                drop += 1
            if mode == 'strict':
                probs += 1
                print('PROBLEM misplaced exact read:', q, rn, pos, cig, 'NM', nm)
    if mode == 'strict' and primary and alen and nm * 4 > alen:
        probs += 1
        print('PROBLEM NM > aligned/4:', q, rn, pos, cig, 'NM', nm)
if mode == 'strict':
    for q in sorted(want_x - seen_x):
        probs += 1
        print('PROBLEM exact read with no primary record:', q)
    for q in sorted(want_he - seen_he):
        probs += 1
        print('PROBLEM hanging read with no mapped primary record:', q)
    for q in sorted(want_v - seen_v):
        probs += 1
        print('PROBLEM unseedable near-start mate not placed by rescue:', q)
print('SUMMARY records=%d problems=%d pos1_drops=%d x_checked=%d v_mapped=%d'
      % (n, probs, drop, len(seen_x & want_x), v_mapped))
PY

"$BIN" index ref.fa > /dev/null 2>&1 || fail "index nonzero exit"

# run <stem> <threads> <check mode> <read-1 or SE fastq> <mem options and read files...>
run() {
    local stem="$1" t="$2" mode="$3" fq="$4"
    shift 4
    "$BIN" mem -t "$t" "$@" > "$stem.sam" 2> "$stem.err" || fail "$stem: mem nonzero exit"
    [ "$(grep -cv '^@' "$stem.sam" || true)" -gt 0 ] || fail "$stem: no alignment records"
    python3 check.py ref.fa "$stem.sam" "$mode" "$fq" > "$stem.chk" || fail "$stem: check failed to run"
    if ! grep -q 'problems=0 ' "$stem.chk"; then
        grep -m 10 PROBLEM "$stem.chk" >&2 || true
        fail "$stem: $(tail -n 1 "$stem.chk")"
    fi
}

for t in 1 4; do
    for compat in default bwa-mem; do
        opts=()
        [ "$compat" = default ] || opts=(--compat="$compat")
        run "se.$compat.t$t" "$t" strict se.fq ${opts[@]+"${opts[@]}"} ref.fa se.fq
        run "pe.$compat.t$t" "$t" strict pe1.fq ${opts[@]+"${opts[@]}"} ref.fa pe1.fq pe2.fq
        # Exact reads were checked, and mate rescue placed the unseedable near-start
        # read 2s (each one, in bounds, by the check above; here only that the
        # fixture has some).
        for stem in "se.$compat.t$t" "pe.$compat.t$t"; do
            xc="$(sed -n 's/.* x_checked=\([0-9]*\).*/\1/p' "$stem.chk")"
            [ "${xc:-0}" -gt 0 ] || fail "$stem: no exact read was checked"
        done
        vm="$(sed -n 's/.* v_mapped=\([0-9]*\).*/\1/p' "pe.$compat.t$t.chk")"
        [ "${vm:-0}" -gt 0 ] \
            || fail "pe.$compat.t$t: no unseedable near-start read 2 was placed -- mate rescue at the contig start is not exercised"
        echo "PASS: contig-edge reads placed in bounds, exact reads at their offset ($compat, -t $t; $xc PE exact reads, $vm rescued near-start mates)"
    done
done

run se.mem2 1 bounds se.fq --compat=bwa-mem2 ref.fa se.fq
drops="$(sed -n 's/.*pos1_drops=\([0-9]*\).*/\1/p' se.mem2.chk)"
[ "${drops:-0}" -gt 0 ] \
    || fail "--compat=bwa-mem2 placed no near-start read at POS 1 -- the fixture does not reach the sentinel walk"
echo "PASS: --compat=bwa-mem2 keeps contig bounds and reproduces the dropped sentinel offset ($drops reads at POS 1)"
