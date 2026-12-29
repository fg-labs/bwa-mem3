#!/usr/bin/env bash
# test/framework/fixed_insert_fixture.sh
#
# Source-only fixture builder shared by the scripts that test the estimated
# insert-size bound across batches (fixed_insert_slice_identity.sh,
# smartpe_insert_bound_per_batch.sh): a 60 kb reference whose 600 bp block is
# copied 26 times, 800 bp apart, each copy with up to three substitutions, so a
# mate's other copies sit between the estimated high bound (~340) and the
# 1000 bp fallback window; and 40,000 2x100 pairs (8 Mbp) with 260-340 bp
# inserts drawn from it. Generated, not committed (repo convention). Needs
# python3; returns non-zero on a failed step, which the caller reports.
#
#     source "$HERE/../framework/fixed_insert_fixture.sh"
#     fixed_insert_make_fixture || fail "fixture generation failed"

# fixed_insert_make_fixture
#   Writes ref.fa, r1.fq and r2.fq (pairs p0..p39999, /1 and /2), and il.fq,
#   the same pairs interleaved for -p, into the current directory.
fixed_insert_make_fixture() {
    python3 - << 'PY'
import random
rnd = random.Random(11)
L, BLOCK = 60000, 600
ref = [rnd.choice('ACGT') for _ in range(L)]
blk = ref[1000:1000 + BLOCK]
sub = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}
for k in range(26):
    at = 2000 + k * 800
    b = list(blk)
    for _ in range(rnd.randint(0, 3)):
        j = rnd.randrange(BLOCK)
        b[j] = sub[b[j]]
    ref[at:at + BLOCK] = b
ref = ''.join(ref)
with open('ref.fa', 'w') as f:
    f.write('>ref\n' + '\n'.join(ref[i:i + 60] for i in range(0, L, 60)) + '\n')
comp = str.maketrans('ACGT', 'TGCA')
with open('r1.fq', 'w') as a, open('r2.fq', 'w') as b, open('il.fq', 'w') as il:
    for n in range(40000):
        ins = rnd.randint(260, 340)
        s = rnd.randint(0, L - ins)
        frag = ref[s:s + ins]
        r1, r2 = frag[:100], frag[-100:].translate(comp)[::-1]
        e1 = f'@p{n}/1\n{r1}\n+\n{"I" * 100}\n'
        e2 = f'@p{n}/2\n{r2}\n+\n{"I" * 100}\n'
        a.write(e1)
        b.write(e2)
        il.write(e1 + e2)
PY
}
