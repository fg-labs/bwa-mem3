#!/usr/bin/env bash
# test/regression/pestat_insert_size_file.sh
#
# `bwa-mem3 pestat` estimates the paired-end insert-size distribution once, from
# a read-name-hash sample of the whole input, and `mem --insert-size-file` uses
# it for every batch (#888). Without the file, mem estimates the distribution per
# batch, so on an input whose insert sizes change along the file the pairing
# depends on -K and on input order; with it, the distribution does not.
#
# The fixture is generated: a random 300 kb reference (no repeats, so no
# equal-score ties) and 12,000 2x100 pairs, the first half with inserts near
# 300 bp and the second half near 500 bp, plus a 400 bp probe pair every 25
# pairs. A batch inside either half calls the probes improper; one batch over
# both halves calls them proper. So:
#   1. pestat writes the versioned four-orientation file (mode standard), with FR
#      estimated, and its estimate over all pairs (-s 1) is the one mem's
#      estimator reports for a single batch of all pairs (the [PE] lines, and
#      the mean and std to 17 digits at mem -v 5), also for reads holding a NUL
#      byte and for a sample aligned in two slices;
#   2. its sample and output do not depend on input order (-n and -s) or -t
#      (-n), also with repeated read names (ordered by name, R1 and R2), it reads
#      a mate from stdin (-n), --seed is taken modulo 2^32, and -o FILE (also
#      /dev/null, /dev/stdout to a file or a pipe, a symlink and a chain of
#      relative ones) holds what stdout gets, with the mode a plain create or
#      the replaced file would have, replacing a regular file (a symlink's
#      target) by rename;
#   3. -s keeps the pairs the `samtools view -s` hash keeps, and -n the pairs
#      with the N lowest hashes, checked by counts: in each selection fixture
#      the pairs a reimplementation of the rule selects are FR and the rest RF,
#      so the FR and RF candidate counts on the [PE] line must be exactly the
#      selected count and 0 (at seed 0, the known FR/RF split). At seed 0 the
#      reimplementation keeps exactly the names samtools itself keeps, as many
#      as pestat sampled, when samtools is on PATH;
#   4. mem --insert-size-file gives the same records at every -K, -t and input
#      order on this tie-free reference (also with --tie-break name across -K
#      and input order, and with --fast across -K), while default mem does not (so the check can fail); a repeated
#      file warns and the last is used, and single-end input warns that the file
#      is not used; with a file from all pairs
#      it gives the output of default mem run as one batch, on a library with
#      two orientations estimated too (where dropping the second changes it);
#   5. a file with only FR gives the records -I gives with the same values, also
#      under --compat=bwa-mem2, which refuses a file with FF, RF or RR estimated,
#      with FR std 0, or with an FR mean and std -I refuses, unless
#      --compat-allow-divergent;
#   6. a library of one fragment length gives std 0: pestat writes it, prints no
#      -I value (which -I would refuse), and mem pairs with it as with any
#      positive std (on a reference with a repeat, where pairing places reads);
#      a library without FR pairs leaves FR unestimated, and no -I value;
#   7. pestat --meth on a bisulfite fixture records the chemistry and scoring
#      mode, matches mem --meth's single-batch estimate (also given the seed
#      index's <idxbase>.meth), and mem --meth --insert-size-file is
#      -K-invariant where default mem --meth is not, gives -I's records for an
#      FR-only file, and warns when its chemistry or --meth-scoring is not the
#      file's;
#   8. a bad file (one without a mode line too), a mode that does not match
#      --meth, or -I with the file fails before the index is loaded, and pestat
#      refuses bad options, inputs (a failing input command, a compression
#      format it does not read, SAM, BAM and CRAM, a malformed one from a `<cmd`, whose producer
#      it stops) and -o paths (a symlink loop and a closed descriptor too, and a
#      mate (also on stdin, or one that leads to -o only when the reader opens
#      it), the reference or an index file (.tsa16 too, and a missing one under
#      BWA3_LOW_MEMORY=1); those before it loads the index), leaving no -o file
#      and an existing one as it was, and a write past the file-size limit is an
#      error; mem refuses a -o that is any --insert-size-file it read; an index
#      staged with `bwa-mem3 shm` needs no disk
#      files (when the registry holds no other index), and on Linux a -o naming
#      its segment, or a staged --meth seed index's, is refused; --help and -h print the
#      usage and exit 0.
#
# Inputs:
#   BWA_MEM3 — path to the bwa-mem3 binary under test
#   PESTAT_REQUIRE_SAMTOOLS (optional) — 1 makes a missing samtools a failure
#     instead of a SKIP of the samtools cross-check
set -euo pipefail

if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
# python3 generates the fixture; without it the step would go green untested.
command -v python3 > /dev/null 2>&1 || {
    echo "FAIL: python3 not on PATH (it generates the fixture)" >&2
    exit 1
}
case "$BWA_MEM3" in
    /*) BIN="$BWA_MEM3" ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
[[ -x "$BIN" ]] || {
    echo "FAIL: BWA_MEM3 ($BIN) is not executable" >&2
    exit 1
}

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
WORK="$(mktemp -d)"
# u+w first: a failure can leave the read-only -o directory below read-only.
# shm_staged: the staged-index check below drops its stage even if it fails.
shm_staged=0
trap 'chmod -R u+w "$WORK" 2> /dev/null; rm -rf "$WORK"; [[ $shm_staged == 0 ]] || "$BIN" shm -d > /dev/null 2>&1 || true' EXIT
cd "$WORK"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}

# The hash `samtools view -s` subsamples by, for the selection fixtures and the
# expected counts below.
cat > hash.py << 'PY'
M = 0xffffffff


def x31(s):
    h = ord(s[0]) if s else 0
    for ch in s[1:]:
        h = (h * 31 + ord(ch)) & M
    return h


def wang(k):
    k = (k + (M ^ ((k << 15) & M))) & M
    k ^= k >> 10
    k = (k + (k << 3)) & M
    k ^= k >> 6
    k = (k + (M ^ ((k << 11) & M))) & M
    k ^= k >> 16
    return k


def name_hash(name, seed):
    return wang(x31(name) ^ (seed & M))


def keeps(name, seed, frac):
    return (name_hash(name, seed) & 0xffffff) / 0x1000000 < frac
PY

python3 - << 'PY' || fail "fixture generation failed"
import random
from hash import name_hash, keeps

rnd = random.Random(888)
L = 300000
ref = ''.join(rnd.choice('ACGT') for _ in range(L))
with open('ref.fa', 'w') as f:
    f.write('>ref\n' + '\n'.join(ref[i:i + 60] for i in range(0, L, 60)) + '\n')
comp = str.maketrans('ACGT', 'TGCA')


def rc(s):
    return s.translate(comp)[::-1]


def pair(ins, conv=False):
    """An FR pair: R1 the fragment's 5' end, R2 the reverse complement of its 3'
    end. conv: bisulfite-convert the fragment first (directional, every C
    unmethylated), so R2 shows G->A in its own orientation."""
    s = rnd.randint(0, L - ins)
    frag = ref[s:s + ins]
    if conv:
        frag = frag.replace('C', 'T')
    return frag[:100], rc(frag[-100:])


def rf_pair(ins):
    """An RF pair: the leftmost mate reverse, the rightmost forward."""
    s = rnd.randint(0, L - ins)
    frag = ref[s:s + ins]
    return rc(frag[:100]), frag[-100:]


def write(prefix, pairs):
    with open(prefix + '_r1.fq', 'w') as a, open(prefix + '_r2.fq', 'w') as b:
        for name, r1, r2 in pairs:
            a.write(f'@{name}/1\n{r1}\n+\n{"I" * 100}\n')
            b.write(f'@{name}/2\n{r2}\n+\n{"I" * 100}\n')


# Mixed: 300 bp inserts, then 500 bp, with a 400 bp probe every 25 pairs.
pairs = []
for n in range(12000):
    ins = 400 if n % 25 == 24 else int(round(rnd.gauss(300 if n < 6000 else 500, 10)))
    pairs.append((f'p{n}',) + pair(ins))
write('mixed', pairs)
shuf = list(pairs)
random.Random(7).shuffle(shuf)
write('shuf', shuf)
# -s 1e-9 keeps a pair only if its 24-bit hash is 0; none is, so nothing is sampled.
assert not any(keeps(f'p{n}', 0, 1e-9) for n in range(12000))

# Selection fixtures: the pairs the rule selects (seed 7) are FR, the rest RF.
names = [f's{n}' for n in range(3000)]
sel_s = {nm for nm in names if keeps(nm, 7, 0.25)}
write('sel_s', [(nm,) + (pair(300) if nm in sel_s else rf_pair(300)) for nm in names])
lowest = set(sorted(names, key=lambda nm: (name_hash(nm, 7), nm))[:400])
write('sel_n', [(nm,) + (pair(300) if nm in lowest else rf_pair(300)) for nm in names])
seed0 = {nm for nm in names if keeps(nm, 0, 0.25)}
with open('sel_s.expected', 'w') as f:
    f.write(f'0, {len(sel_s)}, 0, 0\n')
# At seed 0 the sample holds the seed-0 pairs: FR where seed 7 selected them.
with open('sel_s_seed0.expected', 'w') as f:
    f.write(f'0, {len(seed0 & sel_s)}, {len(seed0 - sel_s)}, 0\n')

# One fragment length: every insert exactly 300 bp.
write('fixed', [(f'f{n}',) + pair(300) for n in range(2000)])

# Bisulfite (directional, fully unmethylated) pairs near 350 bp.
write('meth', [(f'm{n}',) + pair(int(round(rnd.gauss(350, 15))), conv=True) for n in range(3000)])

# The fixtures below draw from generators of their own, so adding one leaves the
# others as they were.
# Bisulfite pairs in the mixed layout (300 bp, then 500 bp, 400 bp probes).
rnd = random.Random(889)
write('methmix', [(f'x{n}',) + pair(400 if n % 25 == 24 else int(round(rnd.gauss(300 if n < 6000 else 500, 10))),
                                    conv=True) for n in range(12000)])

# R1 holds a NUL byte at base 6: a reader that stops at it sees a 5-base read.
rnd = random.Random(890)
nul = []
for n in range(600):
    r1, r2 = pair(int(round(rnd.gauss(300, 10))))
    nul.append((f'z{n}', r1[:5] + '\0' + r1[6:], r2))
write('nul', nul)

# 60,000 pairs are 12 Mbases: two of pestat's 10 Mbase slices at -t 1, one at -t 4
# (the test reads the slice count pestat reports).
rnd = random.Random(891)
write('big', [(f'b{n}',) + pair(int(round(rnd.gauss(300, 10)))) for n in range(60000)])

# A 50 kb reference whose 500 bp block at 10,000 is copied to 30,000, and pairs of
# one fragment length (300 bp): 400 anywhere outside the copies, and 50 whose R1
# lies in the first copy and R2 beyond it, so only pairing places R1.
rnd = random.Random(892)
RL = 50000
block = ''.join(rnd.choice('ACGT') for _ in range(500))
rref = list(''.join(rnd.choice('ACGT') for _ in range(RL)))
rref[10000:10500] = block
rref[30000:30500] = block
rref = ''.join(rref)
with open('rep.fa', 'w') as f:
    f.write('>rep\n' + '\n'.join(rref[i:i + 60] for i in range(0, RL, 60)) + '\n')
def rep_pair(s):
    frag = rref[s:s + 300]
    return frag[:100], rc(frag[-100:])
rep = []
while len(rep) < 400:
    s = rnd.randint(0, RL - 300)
    if s + 300 <= 9900 or 10600 <= s <= 29600 or s >= 30600:
        rep.append((f'u{len(rep)}',) + rep_pair(s))
rep += [(f'r{n}',) + rep_pair(10000 + rnd.randint(300, 400)) for n in range(50)]
write('rep', rep)

# RF pairs only, so FR is not estimated.
rnd = random.Random(893)
write('rfonly', [(f'v{n}',) + rf_pair(int(round(rnd.gauss(300, 10)))) for n in range(2000)])

# Repeated read names: every name twice, as two pairs; in every fifth name both
# pairs share R1 and differ only in R2 (an insert 20 bp longer). The pairs tie on
# the hash, so the sample is ordered by name, then R1, then R2. dup.n is an -n
# that ends the sample between two such pairs, A (the one sampled) and B. Both
# inputs end with them, after every other pair, in the orders B A and A B: when
# they arrive the -n sample holds every pair below them, so a selection that did
# not tell them apart would keep whichever came first.
rnd = random.Random(894)


def fr_at(s, ins):
    frag = ref[s:s + ins]
    return frag[:100], rc(frag[-100:])


dup = []
for n in range(1000):
    ins = int(round(rnd.gauss(300, 10)))
    s = rnd.randint(0, L - ins - 20)
    dup.append((f'd{n}',) + fr_at(s, ins))
    if n % 5 == 0:
        dup.append((f'd{n}',) + fr_at(s, ins + 20))
    else:
        ins2 = int(round(rnd.gauss(300, 10)))
        dup.append((f'd{n}',) + fr_at(rnd.randint(0, L - ins2), ins2))
order = sorted(dup, key=lambda p: (name_hash(p[0], 0), p[0], p[1], p[2]))
cut = next(i + 1 for i in range(300, len(order) - 1)
           if order[i][0] == order[i + 1][0] and order[i][1] == order[i + 1][1])
twin_a, twin_b = order[cut - 1], order[cut]
rest = [p for p in dup if p is not twin_a and p is not twin_b]
write('dup', rest + [twin_b, twin_a])
write('dupswap', rest[::-1] + [twin_a, twin_b])
with open('dup.n', 'w') as f:
    f.write(f'{cut}\n')
PY

"$BIN" index ref.fa > /dev/null 2>&1 || fail "index ref.fa"
"$BIN" index rep.fa > /dev/null 2>&1 || fail "index rep.fa"

# Run pestat; the file to $1.tsv, stderr to $1.log.
pestat() {
    local out="$1"
    shift
    "$BIN" pestat "$@" > "$out.tsv" 2> "$out.log" || {
        cat "$out.log" >&2
        fail "pestat $* exited nonzero"
    }
}
# One field of a row of an insert-size file: $1 file, $2 orientation, $3 column.
field() { awk -F'\t' -v o="$2" -v c="$3" '$1 == o { print $c }' "$1"; }
sampled() { sed -n 's/.*pairs_sampled=\([0-9]*\).*/\1/p' "$1"; }
# The (FF, FR, RF, RR) candidate counts on the estimator's [PE] line of log $1.
candidates() { sed -n 's/.*# candidate unique pairs for (FF, FR, RF, RR): (\(.*\))$/\1/p' "$1"; }
# Whether $1 lies in [$2, $3].
between() { awk -v x="$1" -v lo="$2" -v hi="$3" 'BEGIN { exit !(x >= lo && x <= hi) }'; }
# Run `bwa-mem3 mem`; the SAM to $1.sam, sorted records to $1.rec, stderr to $1.log.
run() {
    local out="$1"
    shift
    "$BIN" mem "$@" > "$out.sam" 2> "$out.log" || {
        cat "$out.log" >&2
        fail "mem $* exited nonzero"
    }
    { grep -v '^@' "$out.sam" || [[ $? -eq 1 ]]; } | LC_ALL=C sort > "$out.rec" \
        || fail "$out: extracting records from $out.sam failed"
    [[ -s "$out.rec" ]] || fail "$out produced no records"
}
ndiff() { diff "$1" "$2" | grep -c '^<' || true; }
no_pg() { grep -v '^@PG' "$1"; }
# The estimator's [PE] lines of log $1 into $1.pe, without mem -v 5's 17-digit
# lines; an empty match is left to the caller's check, not to set -e.
pe_lines() { { grep '\[PE\]' "$1" || [[ $? -eq 1 ]]; } | { grep -v '17 digits' || [[ $? -eq 1 ]]; } > "$1.pe"; }
# Estimate $1 (a pestat log) and mem's single batch (mem's log $2) must agree.
same_estimate() {
    pe_lines "$1"
    pe_lines "$2"
    [[ -s "$1.pe" ]] || fail "$3: pestat printed no [PE] lines"
    [[ -s "$2.pe" ]] || fail "$3: mem printed no [PE] lines"
    cmp -s "$1.pe" "$2.pe" || {
        diff "$1.pe" "$2.pe" >&2 || true
        fail "$3: pestat -s 1 and a single mem batch estimated different distributions"
    }
}
# Every orientation file $1 estimates must have, in mem -v 5's log $2, its mean
# and std to 17 digits: the file's doubles are the ones mem computed, bit for bit.
same_doubles() {
    local o n=0
    for o in FF FR RF RR; do
        [[ $(field "$1" "$o" 6) == 0 ]] || continue
        n=$((n + 1))
        grep -qF "[0000][PE] $o mean and std.dev, 17 digits: ($(field "$1" "$o" 4), $(field "$1" "$o" 5))" "$2" || {
            grep '17 digits' "$2" >&2 || true
            fail "$3: $1's $o mean and std ($(field "$1" "$o" 4), $(field "$1" "$o" 5)) are not mem's to 17 digits"
        }
    done
    [[ $n -gt 0 ]] || fail "$3: $1 estimates no orientation"
}

# --- 1. the file ---------------------------------------------------------------
pestat mixed -n 2000 ref.fa mixed_r1.fq mixed_r2.fq
[[ $(head -n 1 mixed.tsv) == "# bwa-mem3 pestat format 1" ]] || fail "pestat: wrong format line: $(head -n 1 mixed.tsv)"
grep -qx "$(printf 'mode\tstandard')" mixed.tsv || fail "pestat: no 'mode standard' line"
[[ $(grep -c -v '^#' mixed.tsv) -eq 6 ]] || fail "pestat: expected a mode line, a header and four rows"
grep -qx "$(printf 'orientation\tlow\thigh\tavg\tstd\tfailed')" mixed.tsv || fail "pestat: no column header"
for o in FF FR RF RR; do
    [[ $(awk -F'\t' -v o="$o" '$1 == o' mixed.tsv | wc -l) -eq 1 ]] || fail "pestat: no single $o row"
done
[[ $(field mixed.tsv FR 6) == 0 ]] || fail "pestat: FR was not estimated"
[[ $(sampled mixed.tsv) == 2000 ]] || fail "pestat -n 2000 sampled $(sampled mixed.tsv) pairs"
between "$(field mixed.tsv FR 4)" 360 440 || fail "pestat: FR mean $(field mixed.tsv FR 4) is not near the 300/500 mixture's 400"
grep -q 'equivalent FR-only option: -I ' mixed.log || fail "pestat: no -I equivalent on stderr"
grep -q '^\* Ref file: ref.fa$' mixed.log || fail "pestat printed no index-load line; the checks that it fails before the index loads would be vacuous"
# pestat loads the index as mem does, seed jump table included. The -v 3
# lockstep line says "inactive: no seed jump table" when the lockstep's
# right-to-left start would use the table and it was not built; pin both on so
# that line can appear on any host.
BWA3_BWTSEED_LOCKSTEP=1 BWA3_BWTSEED_BWD_START=1 "$BIN" pestat -n 2000 ref.fa mixed_r1.fq mixed_r2.fq > /dev/null 2> lockstep.log \
    || fail "pestat with the bwtseed lockstep pinned on exited nonzero"
if grep -q 'third-pass bwtseed lockstep: on' lockstep.log; then
    grep -q 'right-to-left start: on' lockstep.log || fail "pestat: BWA3_BWTSEED_BWD_START=1 did not turn the right-to-left start on: $(grep 'third-pass' lockstep.log)"
    grep -q 'no seed jump table' lockstep.log && fail "pestat loaded the index without the seed jump table mem builds"
else
    echo "SKIP: this build has no third-pass bwtseed lockstep; the seed jump table check was not run"
fi
echo "PASS: pestat writes the four-orientation file (FR mean $(field mixed.tsv FR 4), std $(field mixed.tsv FR 5), $(sampled mixed.tsv) pairs)"

# pestat runs mem's estimator: over all pairs (-s 1) it reports what mem reports
# for one batch holding every pair. The [PE] lines carry the candidate counts,
# percentiles, mean and std and the bounds.
pestat all -s 1 ref.fa mixed_r1.fq mixed_r2.fq
"$BIN" mem -v 5 -t 2 -K 100000000 ref.fa mixed_r1.fq mixed_r2.fq > /dev/null 2> one_batch.log || fail "mem -K 100000000 exited nonzero"
[[ $(grep -c 'Inferring insert size' one_batch.log) -eq 1 ]] || fail "mem -K 100000000 did not estimate once"
same_estimate all.log one_batch.log "every pair"
same_doubles all.tsv one_batch.log "every pair"
echo "PASS: pestat -s 1 gives the estimate mem reports for a single batch of every pair (mean and std to 17 digits)"
# pestat aligns through mem's slice path with the read memo off (it has no
# --dedup-reads), so it must not print the note mem prints on that path when the
# memo is armed, here by the environment; mem, sliced, prints it.
BWAMEM3_DEDUP_READS=on BWA_MEM3_COHORT_SLICE_ALL=1 "$BIN" mem --cohort-slices 3 -t 2 -K 200000 ref.fa mixed_r1.fq mixed_r2.fq > /dev/null 2> dedup_mem.log \
    || fail "mem --cohort-slices 3 with BWAMEM3_DEDUP_READS=on exited nonzero"
grep -q '^\[dedup-reads\] cohort/multi-slice align path' dedup_mem.log || fail "mem printed no [dedup-reads] note on the slice path; the check that pestat does not would be vacuous"
BWAMEM3_DEDUP_READS=on "$BIN" pestat -n 2000 ref.fa mixed_r1.fq mixed_r2.fq > /dev/null 2> dedup.log || fail "pestat with BWAMEM3_DEDUP_READS=on exited nonzero"
grep -q 'dedup-reads' dedup.log && fail "pestat printed a --dedup-reads note: $(grep 'dedup-reads' dedup.log)"
# A read's length is l_seq, not where a NUL byte falls: pestat aligns the bases
# mem aligns. (Stopping at the NUL leaves 5-base R1s, which do not align.)
"$BIN" pestat -s 1 ref.fa nul_r1.fq nul_r2.fq > nul.tsv 2> nul.log || {
    cat nul.log >&2
    fail "pestat on reads holding a NUL byte exited nonzero"
}
"$BIN" mem -v 5 -t 2 -K 100000000 ref.fa nul_r1.fq nul_r2.fq > /dev/null 2> nul_batch.log || fail "mem on reads holding a NUL byte exited nonzero"
same_estimate nul.log nul_batch.log "reads holding a NUL byte"
same_doubles nul.tsv nul_batch.log "reads holding a NUL byte"
[[ $(field nul.tsv FR 6) == 0 ]] || fail "reads holding a NUL byte: FR was not estimated"
echo "PASS: pestat aligns a read holding a NUL byte as mem does ($(candidates nul.log) candidates)"

# A sample larger than one slice (-t 1: two slices; -t 4: one) gives the same
# file, and the estimate of a single mem batch.
pestat big_t1 -s 1 -t 1 ref.fa big_r1.fq big_r2.fq
pestat big_t4 -s 1 -t 4 ref.fa big_r1.fq big_r2.fq
grep -q 'aligning 60000 sampled pairs in 2 slices' big_t1.log || fail "pestat -t 1 did not align the 60,000-pair sample in two slices: $(grep 'slice' big_t1.log)"
grep -q 'aligning 60000 sampled pairs in 1 slice' big_t4.log || fail "pestat -t 4 did not align the 60,000-pair sample in one slice: $(grep 'slice' big_t4.log)"
cmp -s big_t1.tsv big_t4.tsv || fail "pestat: aligning the sample in two slices (-t 1) or one (-t 4) changed the file"
"$BIN" mem -v 5 -t 4 -K 1000000000 ref.fa big_r1.fq big_r2.fq > /dev/null 2> big_batch.log || fail "mem -K 1000000000 on the 60,000-pair fixture exited nonzero"
[[ $(grep -c 'Inferring insert size' big_batch.log) -eq 1 ]] || fail "mem -K 1000000000 did not estimate once"
same_estimate big_t1.log big_batch.log "a two-slice sample"
same_doubles big_t1.tsv big_batch.log "a two-slice sample"
echo "PASS: a sample aligned in two slices gives the file of one slice and the estimate of a single mem batch"

# --- 2. order-, thread- and stdin-invariant sample; -o ---------------------------
pestat shuf -n 2000 ref.fa shuf_r1.fq shuf_r2.fq
cmp -s mixed.tsv shuf.tsv || fail "pestat -n: shuffled input changed the file"
pestat mixed_t4 -n 2000 -t 4 ref.fa mixed_r1.fq mixed_r2.fq
cmp -s mixed.tsv mixed_t4.tsv || fail "pestat -n: -t 4 changed the file"
"$BIN" pestat -n 2000 ref.fa - mixed_r2.fq < mixed_r1.fq > stdin.tsv 2> stdin.log || {
    cat stdin.log >&2
    fail "pestat with a mate from stdin exited nonzero"
}
cmp -s mixed.tsv stdin.tsv || fail "pestat -n: reading a mate from stdin changed the file"
pestat mixed_s -s 0.3 --seed 5 ref.fa mixed_r1.fq mixed_r2.fq
pestat shuf_s -s 0.3 --seed 5 ref.fa shuf_r1.fq shuf_r2.fq
cmp -s mixed_s.tsv shuf_s.tsv || fail "pestat -s: shuffled input changed the file"
cmp -s mixed.tsv mixed_s.tsv && fail "pestat -n 2000 and -s 0.3 gave the same file; the sample is not what -n/-s set"
# The provenance line records the fraction used, exactly.
grep -q '; sample s=0\.29999999999999999 seed=5; ' mixed_s.tsv || fail "pestat -s 0.3: the provenance line does not record the fraction with 17 digits: $(sed -n 2p mixed_s.tsv)"
# --seed is taken modulo 2^32: -1 is 4294967295 and -2 is 4294967294 (a clamp or
# an unsigned parse would give -2 the sample of -1, or refuse it), down to -2^31.
rows() { grep -v '^#' "$1"; }
pestat seed_neg -s 0.3 --seed -1 ref.fa mixed_r1.fq mixed_r2.fq
pestat seed_max -s 0.3 --seed 4294967295 ref.fa mixed_r1.fq mixed_r2.fq
pestat seed_neg2 -s 0.3 --seed -2 ref.fa mixed_r1.fq mixed_r2.fq
pestat seed_max2 -s 0.3 --seed 4294967294 ref.fa mixed_r1.fq mixed_r2.fq
pestat seed_min -s 0.3 --seed -2147483648 ref.fa mixed_r1.fq mixed_r2.fq
pestat seed_min_u -s 0.3 --seed 2147483648 ref.fa mixed_r1.fq mixed_r2.fq
cmp -s <(rows seed_neg.tsv) <(rows seed_max.tsv) || fail "pestat --seed -1 and --seed 4294967295 sampled differently"
cmp -s <(rows seed_neg2.tsv) <(rows seed_max2.tsv) || fail "pestat --seed -2 and --seed 4294967294 sampled differently"
cmp -s <(rows seed_min.tsv) <(rows seed_min_u.tsv) || fail "pestat --seed -2147483648 and --seed 2147483648 sampled differently"
cmp -s <(rows seed_neg.tsv) <(rows seed_neg2.tsv) && fail "pestat --seed -1 and --seed -2 sampled the same pairs; the modulo check is vacuous"
grep -q 'seed=4294967294; ' seed_neg2.tsv || fail "pestat --seed -2: the provenance line does not record seed 4294967294"
echo "PASS: pestat's sample does not depend on input order (-n and -s), -t or stdin (-n); --seed is modulo 2^32"
# Repeated read names tie on the hash; the sample is then ordered by name, R1 and
# R2, so it is the same however the input is ordered, also where -n ends it
# between two pairs that differ only in R2.
dup_n="$(cat dup.n)"
pestat dup -n "$dup_n" ref.fa dup_r1.fq dup_r2.fq
pestat dupswap -n "$dup_n" ref.fa dupswap_r1.fq dupswap_r2.fq
[[ $(sampled dup.tsv) == "$dup_n" ]] || fail "pestat -n $dup_n on repeated names sampled $(sampled dup.tsv) pairs"
cmp -s dup.tsv dupswap.tsv || fail "pestat -n $dup_n: reordering input with repeated read names changed the file"
pestat dup_s -s 0.5 ref.fa dup_r1.fq dup_r2.fq
pestat dupswap_s -s 0.5 ref.fa dupswap_r1.fq dupswap_r2.fq
cmp -s dup_s.tsv dupswap_s.tsv || fail "pestat -s 0.5: reordering input with repeated read names changed the file"
echo "PASS: with repeated read names the sample does not depend on input order (-n $dup_n ends it between two pairs that differ only in R2)"
# -o writes what stdout gets: to a new file, over an existing one, through a
# symlink (which stays a symlink) and to /dev/null; - is stdout.
"$BIN" pestat -n 2000 -o out_new.tsv ref.fa mixed_r1.fq mixed_r2.fq 2> /dev/null || fail "pestat -o out_new.tsv exited nonzero"
cmp -s mixed.tsv out_new.tsv || fail "pestat -o wrote a different file than stdout"
echo stale > out_old.tsv
"$BIN" pestat -n 2000 -o out_old.tsv ref.fa mixed_r1.fq mixed_r2.fq 2> /dev/null || fail "pestat -o over an existing file exited nonzero"
cmp -s mixed.tsv out_old.tsv || fail "pestat -o did not replace an existing file"
ln -s out_target.tsv out_link.tsv
"$BIN" pestat -n 2000 -o out_link.tsv ref.fa mixed_r1.fq mixed_r2.fq 2> /dev/null || fail "pestat -o through a symlink exited nonzero"
[[ -L out_link.tsv ]] || fail "pestat -o replaced a symlink with a file"
cmp -s mixed.tsv out_target.tsv || fail "pestat -o did not write through the symlink"
"$BIN" pestat -n 2000 -o /dev/null ref.fa mixed_r1.fq mixed_r2.fq 2> /dev/null || fail "pestat -o /dev/null exited nonzero"
"$BIN" pestat -n 2000 -o - ref.fa mixed_r1.fq mixed_r2.fq > out_dash.tsv 2> /dev/null || fail "pestat -o - exited nonzero"
cmp -s mixed.tsv out_dash.tsv || fail "pestat -o - did not write to stdout"
"$BIN" pestat -n 2000 -o /dev/stdout ref.fa mixed_r1.fq mixed_r2.fq > out_stdout.tsv 2> /dev/null || fail "pestat -o /dev/stdout exited nonzero"
cmp -s mixed.tsv out_stdout.tsv || fail "pestat -o /dev/stdout did not write to stdout"
# /dev/stdout that is a pipe.
"$BIN" pestat -n 2000 -o /dev/stdout ref.fa mixed_r1.fq mixed_r2.fq 2> /dev/null | cat > out_stdout_pipe.tsv
[[ ${PIPESTATUS[0]} -eq 0 ]] || fail "pestat -o /dev/stdout to a pipe exited nonzero"
cmp -s mixed.tsv out_stdout_pipe.tsv || fail "pestat -o /dev/stdout to a pipe did not write the file"
# A symlink to an existing file: the target is replaced (a new inode, by rename
# beside it), and the link stays.
inode() { python3 -c 'import os, sys; print(os.stat(sys.argv[1]).st_ino)' "$1"; }
mkdir out_sub
echo stale > out_sub/target.tsv
ln -s out_sub/target.tsv out_link_old.tsv
ino_before="$(inode out_sub/target.tsv)"
"$BIN" pestat -n 2000 -o out_link_old.tsv ref.fa mixed_r1.fq mixed_r2.fq 2> /dev/null || fail "pestat -o through a symlink to an existing file exited nonzero"
[[ -L out_link_old.tsv ]] || fail "pestat -o replaced a symlink to an existing file with a file"
cmp -s mixed.tsv out_sub/target.tsv || fail "pestat -o did not replace a symlink's existing target"
[[ $(inode out_sub/target.tsv) != "$ino_before" ]] || fail "pestat -o wrote a symlink's existing target in place, not by rename"
compgen -G 'out_sub/.pestat.*' > /dev/null && fail "pestat left a temporary file beside the symlink's target"
# A link in another directory whose target is relative resolves against the
# link's directory, not the current one, also along a chain of links.
echo stale > out_sub/rel_target.tsv
ln -s rel_target.tsv out_sub/rel_hop.tsv
ln -s rel_hop.tsv out_sub/rel_link.tsv
"$BIN" pestat -n 2000 -o out_sub/rel_link.tsv ref.fa mixed_r1.fq mixed_r2.fq 2> /dev/null || fail "pestat -o through a chain of relative symlinks in a subdirectory exited nonzero"
[[ -L out_sub/rel_link.tsv && -L out_sub/rel_hop.tsv ]] || fail "pestat -o replaced a link of a relative chain with a file"
cmp -s mixed.tsv out_sub/rel_target.tsv || fail "pestat -o did not replace the target of a chain of relative symlinks"
[[ ! -e rel_target.tsv ]] || fail "pestat -o resolved a relative symlink target against the current directory"
compgen -G 'out_sub/.pestat.*' > /dev/null && fail "pestat left a temporary file beside a relative chain's target"
# Replacing by rename: another hard link to FILE keeps the old contents.
echo stale > out_hard.tsv
ln out_hard.tsv out_hard2.tsv
"$BIN" pestat -n 2000 -o out_hard.tsv ref.fa mixed_r1.fq mixed_r2.fq 2> /dev/null || fail "pestat -o over a hard-linked file exited nonzero"
cmp -s mixed.tsv out_hard.tsv || fail "pestat -o did not replace a hard-linked file"
[[ $(cat out_hard2.tsv) == stale ]] || fail "pestat -o changed FILE's other hard link; FILE is documented as replaced by rename"
compgen -G '.pestat.*' > /dev/null && fail "pestat left a temporary file: $(compgen -G '.pestat.*')"
# The file's mode is what a plain create gives (0666 less the umask), and a
# replaced file keeps its own.
file_mode() { python3 -c 'import os, sys; print("%o" % (os.stat(sys.argv[1]).st_mode & 0o7777))' "$1"; }
(
    umask 022
    "$BIN" pestat -n 2000 -o out_mode_new.tsv ref.fa mixed_r1.fq mixed_r2.fq 2> /dev/null
) || fail "pestat -o out_mode_new.tsv exited nonzero"
[[ $(file_mode out_mode_new.tsv) == 644 ]] || fail "pestat -o created a file with mode $(file_mode out_mode_new.tsv) under umask 022, not 644"
echo stale > out_mode_old.tsv
chmod 640 out_mode_old.tsv
"$BIN" pestat -n 2000 -o out_mode_old.tsv ref.fa mixed_r1.fq mixed_r2.fq 2> /dev/null || fail "pestat -o over a mode-640 file exited nonzero"
[[ $(file_mode out_mode_old.tsv) == 640 ]] || fail "pestat -o changed a replaced file's mode from 640 to $(file_mode out_mode_old.tsv)"
cmp -s mixed.tsv out_mode_old.tsv || fail "pestat -o did not replace the mode-640 file"
# A FILE name near NAME_MAX (255 bytes here, 254 with .tsv) still gets a
# temporary file: its name is not FILE's plus a suffix.
long_out="$(printf 'l%.0s' {1..250}).tsv"
"$BIN" pestat -n 2000 -o "$long_out" ref.fa mixed_r1.fq mixed_r2.fq 2> err.log || {
    cat err.log >&2
    fail "pestat -o a 254-byte file name exited nonzero"
}
cmp -s mixed.tsv "$long_out" || fail "pestat -o a 254-byte file name wrote a different file than stdout"
rm -f "$long_out"
echo "PASS: pestat -o writes a new or existing file (mode kept, by rename), through a symlink or a chain of relative ones (the target replaced), to /dev/null, /dev/stdout (a file or a pipe) and (-o -) to stdout"

# --- 3. the selection rules -----------------------------------------------------
# Only the selected pairs are FR; the RF count shows any unselected pair.
pestat sel_s -s 0.25 --seed 7 ref.fa sel_s_r1.fq sel_s_r2.fq
[[ $(candidates sel_s.log) == "$(cat sel_s.expected)" ]] \
    || fail "pestat -s 0.25 --seed 7: candidates (FF, FR, RF, RR) = ($(candidates sel_s.log)); the samtools rule selects ($(cat sel_s.expected))"
pestat sel_n -n 400 --seed 7 ref.fa sel_n_r1.fq sel_n_r2.fq
[[ $(candidates sel_n.log) == "0, 400, 0, 0" ]] \
    || fail "pestat -n 400 --seed 7: candidates (FF, FR, RF, RR) = ($(candidates sel_n.log)); the 400 lowest hashes are (0, 400, 0, 0)"
# The other seed selects other pairs, some of them RF, and exactly which is known.
pestat sel_s_seed0 -s 0.25 --seed 0 ref.fa sel_s_r1.fq sel_s_r2.fq
[[ $(candidates sel_s_seed0.log) == "$(cat sel_s_seed0.expected)" ]] \
    || fail "pestat -s 0.25 --seed 0: candidates (FF, FR, RF, RR) = ($(candidates sel_s_seed0.log)); expected ($(cat sel_s_seed0.expected))"
[[ $(cat sel_s_seed0.expected) == "$(cat sel_s.expected)" ]] && fail "seed 0 and seed 7 select the same pairs; the selection check is vacuous"
echo "PASS: -s keeps exactly the pairs the samtools view -s hash keeps ($(candidates sel_s.log)) and -n the lowest hashes ($(candidates sel_n.log))"
# The reimplementation is samtools' rule: compare with samtools when it is here.
# This compares names between samtools and the reimplementation only; pestat's
# own selection is checked by aggregate counts (its sample size here, and the
# FR/RF candidate counts above), since it does not list the names it keeps.
# Only at seed 0: samtools replaces a nonzero seed with the C library's rand()
# after srand(seed), which differs between platforms, so pestat uses the seed as
# given and matches samtools at seed 0 only.
if command -v samtools > /dev/null 2>&1; then
    {
        printf '@HD\tVN:1.6\tSO:unsorted\n'
        awk 'NR % 4 == 1 { n = substr($1, 2); sub(/\/[12]$/, "", n); printf "%s\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n", n }' sel_s_r1.fq
    } > names.sam
    samtools view -s 0.25 names.sam | cut -f 1 | sort > samtools.names
    python3 -c "
from hash import keeps
names = [l.split('\t')[0] for l in open('names.sam') if not l.startswith('@')]
print('\n'.join(sorted(n for n in names if keeps(n, 0, 0.25))))" > rule.names
    cmp -s samtools.names rule.names || fail "the hash rule does not keep the names samtools view -s 0.25 keeps"
    sampled_seed0="$(sampled sel_s_seed0.tsv)"
    [[ $(wc -l < samtools.names) -eq $sampled_seed0 ]] || fail "samtools kept a different number of names than pestat sampled"
    echo "PASS: samtools view -s 0.25 keeps exactly the names the rule keeps ($(wc -l < samtools.names | tr -d ' ')), as many as pestat sampled"
elif [[ ${PESTAT_REQUIRE_SAMTOOLS:-0} == 1 ]]; then
    fail "samtools not on PATH and PESTAT_REQUIRE_SAMTOOLS=1"
else
    echo "SKIP: samtools not on PATH; the rule was checked only against its reimplementation"
fi

# --- 4. mem --insert-size-file: same records at any -K and input order ---------
run def_small -t 2 -K 200000 ref.fa mixed_r1.fq mixed_r2.fq
run def_big -t 2 -K 100000000 ref.fa mixed_r1.fq mixed_r2.fq
run def_shuf -t 2 -K 200000 ref.fa shuf_r1.fq shuf_r2.fq
grep -q '^\* Ref file: ref.fa$' def_small.log || fail "mem printed no index-load line; the checks that it fails before the index loads would be vacuous"
cmp -s def_small.rec def_big.rec && fail "default mem gave the same records at -K 200000 and -K 100000000; the fixture cannot show a per-batch estimate"
cmp -s def_small.rec def_shuf.rec && fail "default mem gave the same records for shuffled input; the fixture cannot show order dependence"
echo "PASS: default mem depends on -K ($(ndiff def_small.rec def_big.rec) records) and input order ($(ndiff def_small.rec def_shuf.rec) records)"
run file_small -t 2 -K 200000 --insert-size-file mixed.tsv ref.fa mixed_r1.fq mixed_r2.fq
run file_big -t 2 -K 100000000 --insert-size-file mixed.tsv ref.fa mixed_r1.fq mixed_r2.fq
run file_shuf -t 2 -K 200000 --insert-size-file shuf.tsv ref.fa shuf_r1.fq shuf_r2.fq
run file_t1 -t 1 --insert-size-file mixed.tsv ref.fa mixed_r1.fq mixed_r2.fq
cmp -s file_small.rec file_big.rec || fail "--insert-size-file: -K changed $(ndiff file_small.rec file_big.rec) records"
cmp -s file_small.rec file_shuf.rec || fail "--insert-size-file: input order changed $(ndiff file_small.rec file_shuf.rec) records"
cmp -s file_small.rec file_t1.rec || fail "--insert-size-file: -t 1 at the default -K changed $(ndiff file_small.rec file_t1.rec) records"
grep -q 'Inferring insert size' file_small.log && fail "--insert-size-file: mem still inferred the insert size per batch"
grep -q "insert-size distribution from mixed.tsv: FF" file_small.log || fail "--insert-size-file: mem did not report the distribution it read"
# --tie-break name is what makes equal-score ties independent of input order;
# with the file, that run is order-independent too.
run name_small -t 2 -K 200000 --tie-break name --insert-size-file mixed.tsv ref.fa mixed_r1.fq mixed_r2.fq
run name_shuf -t 2 -K 100000000 --tie-break name --insert-size-file mixed.tsv ref.fa shuf_r1.fq shuf_r2.fq
cmp -s name_small.rec name_shuf.rec || fail "--insert-size-file --tie-break name: -K and input order changed $(ndiff name_small.rec name_shuf.rec) records"
# --fast changes how reads align, not that the distribution is fixed.
run fast_def_small --fast -t 2 -K 200000 ref.fa mixed_r1.fq mixed_r2.fq
run fast_def_big --fast -t 2 -K 100000000 ref.fa mixed_r1.fq mixed_r2.fq
cmp -s fast_def_small.rec fast_def_big.rec && fail "default mem --fast gave the same records at -K 200000 and -K 100000000; the --fast check is vacuous"
run fast_small --fast -t 2 -K 200000 --insert-size-file mixed.tsv ref.fa mixed_r1.fq mixed_r2.fq
run fast_big --fast -t 2 -K 100000000 --insert-size-file mixed.tsv ref.fa mixed_r1.fq mixed_r2.fq
cmp -s fast_small.rec fast_big.rec || fail "--fast --insert-size-file: -K changed $(ndiff fast_small.rec fast_big.rec) records"
echo "PASS: on a tie-free reference mem --insert-size-file gives the same records at every -K, -t and input order (also with --tie-break name across -K and input order, and with --fast across -K)"
# Given twice, the last file is used, with a warning naming both; once, no warning.
# narrow.tsv's FR bounds (290-310) call the 400 bp probes improper, so using it
# changes the records.
awk -F'\t' -v OFS='\t' '$1 == "FR" { $2 = 290; $3 = 310 } { print }' mixed.tsv > narrow.tsv
run narrow -t 2 -K 100000000 --insert-size-file narrow.tsv ref.fa mixed_r1.fq mixed_r2.fq
cmp -s narrow.rec file_big.rec && fail "narrow.tsv gave mixed.tsv's records; the repeated-file check is vacuous"
run twice -t 2 -K 100000000 --insert-size-file narrow.tsv --insert-size-file mixed.tsv ref.fa mixed_r1.fq mixed_r2.fq
grep -q '^\[W::main_mem\] --insert-size-file given more than once; using the last, mixed.tsv, not narrow.tsv$' twice.log \
    || fail "mem with --insert-size-file twice: no warning naming both files"
cmp -s twice.rec file_big.rec || fail "mem with --insert-size-file twice did not use the last file"
grep -q 'given more than once' file_big.log && fail "mem with one --insert-size-file warned that it was given more than once"
# Single-end input has no pairs: the file is checked but not used, and mem says so.
run se_file -t 2 --insert-size-file mixed.tsv ref.fa mixed_r1.fq
grep -q '^\[W::main_mem\] --insert-size-file mixed.tsv is not used: the input is single-end' se_file.log \
    || fail "mem --insert-size-file on single-end input: no warning that the file is not used"
grep -q 'is not used: the input is single-end' file_big.log && fail "mem --insert-size-file on paired input warned that the input is single-end"
echo "PASS: a repeated --insert-size-file warns and uses the last; single-end input warns that the file is not used"
# The strongest check of the whole path: a file from every pair holds the
# estimate default mem makes for one batch of every pair, so mem with the file
# writes that run's output (@PG aside).
run all_file -t 2 -K 100000000 --insert-size-file all.tsv ref.fa mixed_r1.fq mixed_r2.fq
cmp -s <(no_pg all_file.sam) <(no_pg def_big.sam) || fail "mem with pestat -s 1's file and default mem as one batch gave different output ($(ndiff all_file.rec def_big.rec) records)"
# The same on a library with two orientations: sel_s holds FR and RF pairs, both
# estimated, and mem must use both rows. Marking RF failed changes the output,
# so the RF row is what makes the two runs agree.
pestat two -s 1 ref.fa sel_s_r1.fq sel_s_r2.fq
[[ $(field two.tsv FR 6) == 0 && $(field two.tsv RF 6) == 0 ]] || fail "pestat on the FR+RF fixture did not estimate both: $(grep -E '^(FR|RF)' two.tsv | tr '\n' ' ')"
run two_def -t 2 -K 100000000 ref.fa sel_s_r1.fq sel_s_r2.fq
run two_file -t 2 -K 100000000 --insert-size-file two.tsv ref.fa sel_s_r1.fq sel_s_r2.fq
cmp -s <(no_pg two_file.sam) <(no_pg two_def.sam) || fail "FR+RF library: mem with pestat -s 1's file and default mem as one batch gave different output ($(ndiff two_file.rec two_def.rec) records)"
awk -F'\t' -v OFS='\t' '$1 == "RF" { $6 = 1 } { print }' two.tsv > two_fr_only.tsv
run two_fr -t 2 -K 100000000 --insert-size-file two_fr_only.tsv ref.fa sel_s_r1.fq sel_s_r2.fq
cmp -s two_file.rec two_fr.rec && fail "FR+RF library: marking RF failed left the records unchanged; the RF row is not shown to be used"
echo "PASS: mem with a file from every pair gives default mem's single-batch output, with FR alone and with FR and RF estimated ($(ndiff two_file.rec two_fr.rec) records need the RF row)"

# --- 5. an FR-only file gives -I's records ---------------------------------------
awk -F'\t' -v OFS='\t' '$1 == "FF" || $1 == "RF" || $1 == "RR" { $6 = 1 } { print }' mixed.tsv > fr_only.tsv
iopt="$(sed -n 's/.*equivalent FR-only option: -I \([^ ]*\)$/\1/p' mixed.log)"
[[ -n $iopt ]] || fail "no -I value in pestat's stderr"
run fr_file -t 2 -K 200000 --insert-size-file fr_only.tsv ref.fa mixed_r1.fq mixed_r2.fq
run fr_I -t 2 -K 200000 -I "$iopt" ref.fa mixed_r1.fq mixed_r2.fq
cmp -s <(grep -v '^@PG' fr_file.sam) <(grep -v '^@PG' fr_I.sam) \
    || fail "an FR-only --insert-size-file and -I $iopt gave different output"
echo "PASS: an FR-only file gives the output of -I $iopt (@PG aside)"
# --compat=bwa-mem2 reproduces bwa-mem2, whose -I sets FR alone. A file with only
# FR estimated is that -I, so it is allowed and gives -I's output; the
# distribution is still fixed for every batch.
for o in FF RF RR; do
    [[ $(field mixed.tsv "$o" 6) == 1 ]] || fail "mixed.tsv has $o estimated; the --compat check needs an FR-only file"
done
run compat_small --compat=bwa-mem2 -t 2 -K 200000 --insert-size-file mixed.tsv ref.fa mixed_r1.fq mixed_r2.fq
run compat_big --compat=bwa-mem2 -t 2 -K 100000000 --insert-size-file mixed.tsv ref.fa mixed_r1.fq mixed_r2.fq
run compat_I --compat=bwa-mem2 -t 2 -K 200000 -I "$iopt" ref.fa mixed_r1.fq mixed_r2.fq
cmp -s compat_small.rec compat_big.rec || fail "--compat=bwa-mem2 --insert-size-file: -K changed $(ndiff compat_small.rec compat_big.rec) records"
grep -q 'Inferring insert size' compat_small.log && fail "--compat=bwa-mem2 --insert-size-file: mem still inferred the insert size per batch"
cmp -s <(no_pg compat_small.sam) <(no_pg compat_I.sam) || fail "--compat=bwa-mem2: an FR-only --insert-size-file and -I $iopt gave different output"
# FF, RF or RR estimated is a distribution bwa-mem2 cannot be given: refused
# before the index loads, unless --compat-allow-divergent.
rc=0
"$BIN" mem --compat=bwa-mem2 -t 2 --insert-size-file two.tsv ref.fa sel_s_r1.fq sel_s_r2.fq > compat_two.sam 2> compat_two.log || rc=$?
[[ $rc -eq 1 ]] || fail "--compat=bwa-mem2 with RF estimated in the file: mem exited $rc, not 1"
# (This library's FR std is 0 as well, so that row is named too.)
grep -q 'mutually exclusive: --insert-size-file (FF/RF/RR estimated)[ .]' compat_two.log || {
    cat compat_two.log >&2
    fail "--compat=bwa-mem2 with RF estimated in the file: no refusal naming --insert-size-file"
}
[[ ! -s compat_two.sam ]] || fail "--compat=bwa-mem2 with RF estimated in the file: mem wrote output"
grep -q '^\* Ref file' compat_two.log && fail "--compat=bwa-mem2 with RF estimated in the file: mem loaded the index before failing"
run compat_two_allow --compat=bwa-mem2 --compat-allow-divergent -t 2 --insert-size-file two.tsv ref.fa sel_s_r1.fq sel_s_r2.fq
grep -q 'compat-allow-divergent: proceeding with --insert-size-file (FF/RF/RR estimated)' compat_two_allow.log \
    || fail "--compat-allow-divergent with RF estimated in the file: no warning naming --insert-size-file"
# With RF marked failed (and FR given a positive std, as -I needs) it is taken.
awk -F'\t' -v OFS='\t' '$1 == "FR" { $5 = 1 } { print }' two_fr_only.tsv > two_fr_std1.tsv
run compat_two_fr --compat=bwa-mem2 -t 2 --insert-size-file two_fr_std1.tsv ref.fa sel_s_r1.fq sel_s_r2.fq
echo "PASS: --compat=bwa-mem2 takes an FR-only file (-I's output, -K-invariant) and refuses one with RF estimated unless --compat-allow-divergent"

# --- 6. one fragment length: std 0 ----------------------------------------------
pestat fixed -s 1 ref.fa fixed_r1.fq fixed_r2.fq
[[ $(field fixed.tsv FR 6) == 0 && $(field fixed.tsv FR 5) == 0 ]] \
    || fail "pestat on one fragment length: FR row '$(grep '^FR' fixed.tsv)', expected std 0"
grep -q 'equivalent FR-only option' fixed.log && fail "pestat printed an -I value with std 0, which -I refuses"
grep -q 'FR std is 0' fixed.log || fail "pestat did not say why it printed no -I value"
# Pairing with std 0 counts every in-bounds insert at the mean, as a positive std
# does for an insert at the mean (here every insert is), so the file gives the
# records of the same file with std 1. On the repeat fixture that pairing is
# what places R1 of the r* pairs (alone it maps equally to both copies, MAPQ 0),
# so a std of 0 that broke the pair score (the targets' division by it) would
# show there.
pestat repf -s 1 rep.fa rep_r1.fq rep_r2.fq
[[ $(field repf.tsv FR 6) == 0 && $(field repf.tsv FR 5) == 0 ]] \
    || fail "pestat on the repeat fixture: FR row '$(grep '^FR' repf.tsv)', expected std 0"
awk -F'\t' -v OFS='\t' '$1 == "FR" { $5 = 1 } { print }' repf.tsv > repf_std1.tsv
run repf_file -t 2 --insert-size-file repf.tsv rep.fa rep_r1.fq rep_r2.fq
run repf_std1 -t 2 --insert-size-file repf_std1.tsv rep.fa rep_r1.fq rep_r2.fq
cmp -s <(no_pg repf_file.sam) <(no_pg repf_std1.sam) || fail "mem --insert-size-file: FR std 0 gave $(ndiff repf_file.rec repf_std1.rec) records other than std 1"
# R1 of every r* pair: placed by pairing (MAPQ above 0, proper) with the file,
# and MAPQ 0 aligned alone.
r1_mapq() { awk -F'\t' -v want="$2" '!/^@/ && $2 < 256 && $1 ~ /^r/ && int($2 / 64) % 2 == 1 { n++; if (want == "paired" ? ($5 > 0 && int($2 / 2) % 2 == 1) : $5 == 0) ok++ } END { print ok + 0 "/" n + 0 }' "$1"; }
[[ $(r1_mapq repf_file.sam paired) == 50/50 ]] || fail "mem --insert-size-file with std 0: $(r1_mapq repf_file.sam paired) r* R1s placed by pairing (proper, MAPQ above 0), not 50/50"
run rep_se -t 2 rep.fa rep_r1.fq
[[ $(awk -F'\t' '!/^@/ && $2 < 256 && $1 ~ /^r/ { n++; if ($5 == 0) z++ } END { print z + 0 "/" n + 0 }' rep_se.sam) == 50/50 ]] \
    || fail "the r* R1s aligned alone do not all have MAPQ 0; the std 0 pairing check is vacuous"
echo "PASS: one fragment length gives std 0; pestat writes it, prints no -I value, and mem pairs with it as with std 1 (pairing places all 50 repeat R1s)"
# A library without FR pairs: FR is not estimated, so pestat prints no -I value.
pestat rfonly -s 1 ref.fa rfonly_r1.fq rfonly_r2.fq
[[ $(field rfonly.tsv FR 6) == 1 && $(field rfonly.tsv RF 6) == 0 ]] \
    || fail "pestat on RF pairs only: FR row '$(grep '^FR' rfonly.tsv)', RF row '$(grep '^RF' rfonly.tsv)'; expected RF estimated and FR not"
grep -q 'equivalent FR-only option' rfonly.log && fail "pestat printed an -I value with FR not estimated"
grep -q 'FR was not estimated, so no -I equivalent' rfonly.log || fail "pestat did not say why it printed no -I value for an RF-only library"
echo "PASS: an RF-only library gives a file with RF estimated and FR not, and no -I value"
# --compat: the targets divide by std, so a file with FR std 0 is refused there
# (std 1 is taken), unless --compat-allow-divergent.
rc=0
"$BIN" mem --compat=bwa-mem2 -t 2 --insert-size-file repf.tsv rep.fa rep_r1.fq rep_r2.fq > compat_std0.sam 2> compat_std0.log || rc=$?
[[ $rc -eq 1 ]] || fail "--compat=bwa-mem2 with FR std 0 in the file: mem exited $rc, not 1"
grep -q 'mutually exclusive: --insert-size-file (FR std 0)\.' compat_std0.log || {
    cat compat_std0.log >&2
    fail "--compat=bwa-mem2 with FR std 0 in the file: no refusal naming --insert-size-file (FR std 0)"
}
[[ ! -s compat_std0.sam ]] || fail "--compat=bwa-mem2 with FR std 0 in the file: mem wrote output"
grep -q '^\* Ref file' compat_std0.log && fail "--compat=bwa-mem2 with FR std 0 in the file: mem loaded the index before failing"
run compat_std1 --compat=bwa-mem2 -t 2 --insert-size-file repf_std1.tsv rep.fa rep_r1.fq rep_r2.fq
run compat_std0_allow --compat=bwa-mem2 --compat-allow-divergent -t 2 --insert-size-file repf.tsv rep.fa rep_r1.fq rep_r2.fq
grep -q 'compat-allow-divergent: proceeding with --insert-size-file (FR std 0)' compat_std0_allow.log \
    || fail "--compat-allow-divergent with FR std 0 in the file: no warning naming --insert-size-file (FR std 0)"
# Nor an FR mean and std whose computed bounds (mean +/- 4 std) leave the int
# range, which -I refuses too: no -I gives that file's distribution.
awk -F'\t' -v OFS='\t' '$1 == "FR" { $2 = 1; $3 = 1000; $4 = 3000000000; $5 = 50 } { print }' repf.tsv > repf_bigmean.tsv
rc=0
"$BIN" mem --compat=bwa-mem2 -t 2 -I 3000000000,50,1000,1 rep.fa rep_r1.fq rep_r2.fq > /dev/null 2> compat_bigmean_I.log || rc=$?
if [[ $rc -ne 1 ]] || ! grep -q 'ERROR: -I mean/std imply an insert-size bound outside' compat_bigmean_I.log; then
    fail "-I 3000000000,50,1000,1 was not refused for its computed bounds; the --compat check below is vacuous"
fi
rc=0
"$BIN" mem --compat=bwa-mem2 -t 2 --insert-size-file repf_bigmean.tsv rep.fa rep_r1.fq rep_r2.fq > compat_bigmean.sam 2> compat_bigmean.log || rc=$?
[[ $rc -eq 1 ]] || fail "--compat=bwa-mem2 with an FR mean/std -I refuses: mem exited $rc, not 1"
grep -q 'mutually exclusive: --insert-size-file (FR mean/std -I refuses)\.' compat_bigmean.log || {
    cat compat_bigmean.log >&2
    fail "--compat=bwa-mem2 with an FR mean/std -I refuses: no refusal naming it"
}
[[ ! -s compat_bigmean.sam ]] || fail "--compat=bwa-mem2 with an FR mean/std -I refuses: mem wrote output"
grep -q '^\* Ref file' compat_bigmean.log && fail "--compat=bwa-mem2 with an FR mean/std -I refuses: mem loaded the index before failing"
run compat_bigmean_allow --compat=bwa-mem2 --compat-allow-divergent -t 2 --insert-size-file repf_bigmean.tsv rep.fa rep_r1.fq rep_r2.fq
grep -q 'compat-allow-divergent: proceeding with --insert-size-file (FR mean/std -I refuses)' compat_bigmean_allow.log \
    || fail "--compat-allow-divergent with an FR mean/std -I refuses: no warning naming it"
echo "PASS: --compat=bwa-mem2 refuses a file with FR std 0 (and takes std 1), or with an FR mean and std -I refuses, unless --compat-allow-divergent"

# --- 7. --meth --------------------------------------------------------------------
"$BIN" index --meth --force ref.fa > /dev/null 2>&1 || fail "index --meth --force ref.fa"
pestat meth_all -s 1 --meth ref.fa meth_r1.fq meth_r2.fq
grep -qx "$(printf 'mode\tmeth=emseq,scoring=genomic')" meth_all.tsv || fail "pestat --meth: no 'mode meth=emseq,scoring=genomic' line: $(grep '^mode' meth_all.tsv)"
# An <idxbase> ending in .meth names the seed index, as in mem: the same file.
pestat meth_seedname -s 1 --meth ref.fa.meth meth_r1.fq meth_r2.fq
cmp -s meth_all.tsv meth_seedname.tsv || fail "pestat --meth ref.fa.meth and --meth ref.fa gave different files"
[[ $(field meth_all.tsv FR 6) == 0 ]] || fail "pestat --meth: FR was not estimated"
between "$(field meth_all.tsv FR 4)" 340 360 || fail "pestat --meth: FR mean $(field meth_all.tsv FR 4) is not near 350"
"$BIN" mem -v 5 --meth -t 2 -K 100000000 ref.fa meth_r1.fq meth_r2.fq > /dev/null 2> meth_one_batch.log || fail "mem --meth -K 100000000 exited nonzero"
same_estimate meth_all.log meth_one_batch.log "--meth"
same_doubles meth_all.tsv meth_one_batch.log "--meth"
# Without --meth the converted reads mostly fail to align: a different estimate.
# It may find too few pairs and exit 1, but it must get as far as counting them;
# any other failure (a crash) fails the check.
rc=0
"$BIN" pestat -s 1 ref.fa meth_r1.fq meth_r2.fq > meth_plain.tsv 2> meth_plain.log || rc=$?
[[ $rc -eq 0 ]] || { [[ $rc -eq 1 ]] && grep -q '^ERROR: no orientation had enough uniquely mapped pairs' meth_plain.log; } || {
    cat meth_plain.log >&2
    fail "pestat without --meth on the bisulfite fixture exited $rc, and not for too few pairs"
}
[[ -n $(candidates meth_plain.log) ]] || {
    cat meth_plain.log >&2
    fail "pestat without --meth on the bisulfite fixture printed no candidate counts"
}
[[ -n $(candidates meth_all.log) ]] || fail "pestat --meth printed no candidate counts"
[[ $(candidates meth_plain.log) != "$(candidates meth_all.log)" ]] || fail "pestat with and without --meth counted the same candidates; the --meth leg is vacuous"
# 5base is TAPS chemistry, and TAPS scores neutral by default.
pestat meth_taps -s 1 --meth=taps ref.fa meth_r1.fq meth_r2.fq
pestat meth_5base -s 1 --meth=5base ref.fa meth_r1.fq meth_r2.fq
grep -qx "$(printf 'mode\tmeth=taps,scoring=neutral')" meth_taps.tsv || fail "pestat --meth=taps: mode line is '$(grep '^mode' meth_taps.tsv)'"
grep -qx "$(printf 'mode\tmeth=taps,scoring=neutral')" meth_5base.tsv || fail "pestat --meth=5base: mode line is '$(grep '^mode' meth_5base.tsv)'"
# -K invariance, on the bisulfite fixture in the mixed layout, where default
# mem --meth does depend on -K (so the check can fail).
pestat methmix -n 2000 --meth ref.fa methmix_r1.fq methmix_r2.fq
run methmix_def_small --meth -t 2 -K 200000 ref.fa methmix_r1.fq methmix_r2.fq
run methmix_def_big --meth -t 2 -K 100000000 ref.fa methmix_r1.fq methmix_r2.fq
cmp -s methmix_def_small.rec methmix_def_big.rec && fail "default mem --meth gave the same records at -K 200000 and -K 100000000; the fixture cannot show a per-batch estimate"
run meth_small --meth -t 2 -K 200000 --insert-size-file methmix.tsv ref.fa methmix_r1.fq methmix_r2.fq
run meth_big --meth -t 2 -K 100000000 --insert-size-file methmix.tsv ref.fa methmix_r1.fq methmix_r2.fq
cmp -s meth_small.rec meth_big.rec || fail "mem --meth --insert-size-file: -K changed $(ndiff meth_small.rec meth_big.rec) records"
grep -q 'Inferring insert size' meth_small.log && fail "mem --meth --insert-size-file: mem still inferred the insert size per batch"
grep -q 'estimated with mode' meth_small.log && fail "mem --meth with a file from pestat --meth warned about its mode: $(grep 'estimated with mode' meth_small.log)"
awk -F'\t' -v OFS='\t' '$1 == "FF" || $1 == "RF" || $1 == "RR" { $6 = 1 } { print }' meth_all.tsv > meth_fr_only.tsv
meth_iopt="$(sed -n 's/.*equivalent FR-only option: -I \([^ ]*\)$/\1/p' meth_all.log)"
[[ -n $meth_iopt ]] || fail "no -I value in pestat --meth's stderr"
run meth_fr_file --meth -t 2 --insert-size-file meth_fr_only.tsv ref.fa meth_r1.fq meth_r2.fq
run meth_fr_I --meth -t 2 -I "$meth_iopt" ref.fa meth_r1.fq meth_r2.fq
cmp -s <(grep -v '^@PG' meth_fr_file.sam) <(grep -v '^@PG' meth_fr_I.sam) \
    || fail "mem --meth: an FR-only --insert-size-file and -I $meth_iopt gave different output"
echo "PASS: pestat --meth matches mem --meth's single-batch estimate (mean and std to 17 digits); mem --meth --insert-size-file is -K-invariant (default mem --meth: $(ndiff methmix_def_small.rec methmix_def_big.rec) records differ) and gives -I's records"

# --- 8. errors -------------------------------------------------------------------
# mem with a bad file: exit 1, an ERROR: line, no SAM and no index load.
mem_rejects() {
    local label="$1" want="$2"
    shift 2
    local rc=0
    "$BIN" mem "$@" ref.fa mixed_r1.fq mixed_r2.fq > err.sam 2> err.log || rc=$?
    [[ $rc -eq 1 ]] || fail "$label: mem exited $rc, not 1"
    grep -q "^ERROR: .*$want" err.log || {
        cat err.log >&2
        fail "$label: no ERROR: line matching '$want'"
    }
    [[ ! -s err.sam ]] || fail "$label: mem wrote output"
    grep -q '^\* Ref file' err.log && fail "$label: mem loaded the index before failing"
    return 0
}
printf 'not an insert-size file\n' > bad_magic.tsv
sed '1s/format 1/format 2/' mixed.tsv > bad_version.tsv
grep -v '^RR' mixed.tsv > no_rr.tsv
{
    cat mixed.tsv
    grep '^FR' mixed.tsv
} > dup_fr.tsv
awk -F'\t' -v OFS='\t' '$1 == "FR" { $2 = $3 + 1 } { print }' mixed.tsv > low_gt_high.tsv
awk -F'\t' -v OFS='\t' '$1 == "FR" { $5 = "-1" } { print }' mixed.tsv > neg_std.tsv
awk -F'\t' -v OFS='\t' '$1 == "FR" { $4 = "nan" } { print }' mixed.tsv > nan_avg.tsv
awk -F'\t' -v OFS='\t' '$1 ~ /^(FF|FR|RF|RR)$/ { $6 = 1 } { print }' mixed.tsv > all_failed.tsv
sed '/^orientation/d' mixed.tsv > no_header.tsv
sed 's/^mode\tstandard$/mode\tbogus/' mixed.tsv > bad_mode.tsv
grep -v '^mode' meth_all.tsv > meth_no_mode.tsv
sed 's/^# bwa-mem3 pestat format 1$/# bwa-mem3 pestat format 01/' mixed.tsv > loose_version.tsv
mem_rejects "malformed file" "format line" --insert-size-file bad_magic.tsv
mem_rejects "wrong version" "version 2 is not supported" --insert-size-file bad_version.tsv
mem_rejects "missing row" "no row for orientation RR" --insert-size-file no_rr.tsv
mem_rejects "duplicate row" "FR appears more than once" --insert-size-file dup_fr.tsv
mem_rejects "low above high" "1 <= low <= high" --insert-size-file low_gt_high.tsv
mem_rejects "negative std" "std must not be negative" --insert-size-file neg_std.tsv
mem_rejects "non-finite mean" "finite numbers" --insert-size-file nan_avg.tsv
mem_rejects "all failed" "every orientation is marked failed" --insert-size-file all_failed.tsv
mem_rejects "no header" "column header" --insert-size-file no_header.tsv
mem_rejects "unknown mode" "unknown mode 'bogus'" --insert-size-file bad_mode.tsv
mem_rejects "no mode line, under --meth" "no mode line" --meth --insert-size-file meth_no_mode.tsv
mem_rejects "a loose format line" "expected the format line" --insert-size-file loose_version.tsv
mem_rejects "nonexistent file" "cannot open insert-size file" --insert-size-file no_such.tsv
mem_rejects "-I and the file" "-I and --insert-size-file" -I 300,10 --insert-size-file mixed.tsv
mem_rejects "the file and -I" "-I and --insert-size-file" --insert-size-file mixed.tsv -I 300,10
mem_rejects "standard file under --meth" "estimated with mode standard" --meth --insert-size-file mixed.tsv
mem_rejects "--meth file without --meth" "estimated with mode meth=emseq" --insert-size-file meth_all.tsv
echo "PASS: mem refuses bad insert-size files, a mode that does not match --meth, and -I with the file, before loading the index"
# Under --meth the file is used, with a warning, when the run's chemistry or its
# scoring mode is not the one pestat aligned with.
mode_warning() {
    local label="$1" want="$2"
    shift 2
    "$BIN" mem "$@" -t 2 --insert-size-file meth_all.tsv ref.fa meth_r1.fq meth_r2.fq > /dev/null 2> warn.log \
        || fail "$label: mem exited nonzero"
    grep -q "^\[W::main_mem\] --insert-size-file meth_all.tsv was estimated with mode meth=emseq,scoring=genomic; this run is $want\$" warn.log || {
        grep 'estimated with mode' warn.log >&2 || true
        fail "$label: no warning that this run is $want"
    }
}
mode_warning "another chemistry" "meth=taps,scoring=neutral" --meth=taps
mode_warning "5base" "meth=taps,scoring=neutral" --meth=5base
mode_warning "another chemistry, the file's scoring" "meth=taps,scoring=genomic" --meth=taps --meth-scoring genomic
mode_warning "--meth-scoring collapsed" "meth=emseq,scoring=collapsed" --meth --meth-scoring collapsed
"$BIN" mem --meth --meth-scoring genomic -t 2 --insert-size-file meth_all.tsv ref.fa meth_r1.fq meth_r2.fq > /dev/null 2> warn.log \
    || fail "mem --meth --meth-scoring genomic with a meth=emseq,scoring=genomic file exited nonzero"
grep -q 'estimated with mode' warn.log && fail "mem --meth --meth-scoring genomic warned about a file estimated with that mode"
echo "PASS: a file from another --meth chemistry or --meth-scoring is used with a warning naming both"

# pestat errors: exit 1, the expected message, and with -o neither a new file nor
# a change to an existing one (nor a temporary file left behind).
pestat_rejects() {
    local label="$1" want="$2"
    shift 2
    local rc=0 pre
    for pre in none existing; do
        rm -f out.tsv
        [[ $pre == existing ]] && echo "a good file" > out.tsv
        rc=0
        "$BIN" pestat -o out.tsv "$@" > /dev/null 2> err.log || rc=$?
        [[ $rc -eq 1 ]] || fail "pestat $label: exited $rc, not 1"
        grep -q -- "$want" err.log || {
            cat err.log >&2
            fail "pestat $label: no line matching '$want'"
        }
        if [[ $pre == none ]]; then
            [[ ! -e out.tsv ]] || fail "pestat $label: left out.tsv behind"
        else
            [[ $(cat out.tsv) == "a good file" ]] || fail "pestat $label: changed an existing out.tsv"
        fi
        compgen -G '.pestat.*' > /dev/null && fail "pestat $label: left a temporary file behind"
    done
    return 0
}
head -n 400 mixed_r2.fq > short_r2.fq
head -n 400 mixed_r1.fq > short_r1.fq
sed '1s/^@p0/@q0/' mixed_r2.fq > renamed_r2.fq
printf '@p0/1\nACGTACGT\n+\nII\n' > malformed_r1.fq
mkdir in_dir
# A bzip2 header: a compression format the reader does not take.
printf 'BZh91AY&SY' > bz_r1.fq
cp bz_r1.fq bz_r2.fq
pestat_rejects "-n and -s" "^ERROR: -n and -s are mutually exclusive" -n 10 -s 0.5 ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "-s 0" "^ERROR: -s must be a fraction in (0, 1]" -s 0 ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "-s 1.5" "^ERROR: -s must be a fraction in (0, 1]" -s 1.5 ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "-s 0.5x" "^ERROR: -s must be a fraction in (0, 1]" -s 0.5x ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "-n 0" "^ERROR: -n must be" -n 0 ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "-t 0" "^ERROR: -t must be" -t 0 ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "--seed 2^32" "^ERROR: --seed must be an integer from -2147483648 to 4294967295" --seed 4294967296 ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "--seed -2^31-1" "^ERROR: --seed must be an integer from -2147483648 to 4294967295" --seed -2147483649 ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "two arguments" "^ERROR: expected <idxbase> <in1.fq> <in2.fq>, but got 2 arguments" ref.fa mixed_r1.fq
pestat_rejects "four arguments" "^ERROR: expected <idxbase> <in1.fq> <in2.fq>, but got 4 arguments" ref.fa mixed_r1.fq mixed_r2.fq extra
pestat_rejects "--seed x" "^ERROR: --seed must be" --seed x ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "--meth=bogus" "^ERROR: --meth accepts" --meth=bogus ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "unknown option" "Run \`bwa-mem3 pestat --help\`" --no-such-option ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "missing index" "^ERROR: cannot read index file" no_such_ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "missing --meth index" "^ERROR: --meth seed index 'no_such_ref.fa.meth.\*' not found" --meth no_such_ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "missing input" "^ERROR: cannot read 'no_such_r1.fq': No such file or directory" ref.fa no_such_r1.fq mixed_r2.fq
pestat_rejects "directory input" "^ERROR: cannot read 'in_dir': Is a directory" ref.fa in_dir mixed_r2.fq
# Uneven files fail with mem's error, whichever file ends first.
pestat_rejects "fewer R2 mates" "^\[bseq_read_fast\] the 2nd file has fewer sequences: it holds 100 (paired files must hold the same number of reads)" ref.fa mixed_r1.fq short_r2.fq
pestat_rejects "fewer R1 mates" "^\[bseq_read_fast\] the 1st file has fewer sequences: it holds 100 (paired files must hold the same number of reads)" ref.fa short_r1.fq mixed_r2.fq
pestat_rejects "mate names differ" "^ERROR: .*different read names" ref.fa mixed_r1.fq renamed_r2.fq
pestat_rejects "malformed FASTQ" "malformed FASTQ record" ref.fa malformed_r1.fq mixed_r2.fq
# A small .gz with a wrong length trailer fails to decode in the first buffer.
{
    gzip -c short_r1.fq > whole.fq.gz
    head -c $(($(wc -c < whole.fq.gz) - 1)) whole.fq.gz
    printf '\377'
} > isize.fq.gz
if gzip -t isize.fq.gz 2> /dev/null; then fail "the wrong-ISIZE fixture tests clean"; fi
pestat_rejects "wrong gzip length in R1" "read/decode error in the 1st input (record 0)" ref.fa isize.fq.gz short_r2.fq
pestat_rejects "wrong gzip length in R2" "read/decode error in the 2nd input (record 0)" ref.fa short_r2.fq isize.fq.gz
pestat_rejects "failing input command" "^ERROR: input command \`<false' exited with status" ref.fa '<false' '<false'
pestat_rejects "failing R2 input command" "^ERROR: input command \`<cat mixed_r2.fq; exit 3' exited with status" ref.fa mixed_r1.fq '<cat mixed_r2.fq; exit 3'
pestat_rejects "unsupported R1 compression" "^ERROR: 'bz_r1.fq': unsupported compression format" ref.fa bz_r1.fq mixed_r2.fq
pestat_rejects "unsupported R2 compression" "^ERROR: 'bz_r2.fq': unsupported compression format" ref.fa mixed_r1.fq bz_r2.fq
# SAM, BAM and CRAM (#1045). The BAM is mem's own and the CRAM the start of one.
"$BIN" mem ref.fa short_r1.fq short_r2.fq > aln.sam 2> /dev/null || fail "make the SAM input"
"$BIN" mem --bam=1 ref.fa short_r1.fq short_r2.fq > aln.bam 2> /dev/null || fail "make the BAM input"
{
    printf 'CRAM\003\000'
    head -c 2000 /dev/zero
} > aln.cram
for f in sam:SAM bam:BAM cram:CRAM; do
    want="^ERROR: input 'aln.${f%:*}' is ${f#*:}, not FASTQ or FASTA"
    pestat_rejects "${f#*:} as R1" "$want" ref.fa "aln.${f%:*}" mixed_r2.fq
    pestat_rejects "${f#*:} as R2" "$want" ref.fa mixed_r1.fq "aln.${f%:*}"
done
rc=0
"$BIN" pestat ref.fa mixed_r1.fq - < aln.bam > stdin.tsv 2> err.log || rc=$? # pestat_rejects runs twice; stdin reads once
[[ $rc -eq 1 && ! -s stdin.tsv ]] || fail "pestat BAM on stdin: exited $rc, not 1, or wrote an estimate"
grep -q "^ERROR: input '-' is BAM, not FASTQ or FASTA" err.log || fail "pestat BAM on stdin: no error naming the input"
pestat_rejects "nothing sampled" "^ERROR: no read pairs were sampled; raise -s" -s 1e-9 ref.fa mixed_r1.fq mixed_r2.fq
pestat_rejects "too few pairs" "^ERROR: no orientation had enough uniquely mapped pairs" -n 5 ref.fa mixed_r1.fq mixed_r2.fq
# A malformed record from a `<cmd` producer that then closes its output and
# keeps running: pestat reports it and stops the producer as it does on every
# other exit (closing the input), rather than exiting with it still running.
rm -f reap.pid
rc=0
"$BIN" pestat -n 10 ref.fa '<echo $$ > reap.pid; cat malformed_r1.fq; exec > /dev/null; exec sleep 60' \
    mixed_r2.fq > /dev/null 2> reap.log || rc=$?
[[ $rc -eq 1 ]] || fail "pestat on a malformed <cmd input: exited $rc, not 1"
grep -q 'malformed FASTQ record' reap.log || {
    cat reap.log >&2
    fail "pestat on a malformed <cmd input: no malformed-record error"
}
[[ -s reap.pid ]] || fail "pestat on a malformed <cmd input: the producer did not start"
if kill -0 "$(cat reap.pid)" 2> /dev/null; then
    kill "$(cat reap.pid)" 2> /dev/null || true
    fail "pestat on a malformed <cmd input: exited leaving the producer running"
fi
echo "PASS: pestat refuses bad options and inputs, leaving no -o file and an existing one unchanged (and no <cmd producer running)"
# --help and -h print the usage and exit 0, reading no input.
for h in --help -h; do
    "$BIN" pestat "$h" > help.out 2> help.log || fail "pestat $h exited nonzero"
    grep -q '^Usage: bwa-mem3 pestat \[options\] <idxbase> <in1.fq> <in2.fq>$' help.log || fail "pestat $h printed no usage line"
done
echo "PASS: pestat --help and -h print the usage and exit 0"

# A -o path that cannot be written is refused before the index loads, as the
# final open would see it: not after the whole estimate.
out_rejects() {
    local label="$1" want="$2" path="$3" rc=0
    "$BIN" pestat -n 2000 -o "$path" ref.fa mixed_r1.fq mixed_r2.fq > /dev/null 2> err.log || rc=$?
    [[ $rc -eq 1 ]] || fail "pestat -o $label: exited $rc, not 1"
    grep -q -- "$want" err.log || {
        cat err.log >&2
        fail "pestat -o $label: no line matching '$want'"
    }
    grep -q '^\* Ref file' err.log && fail "pestat -o $label: loaded the index before failing"
    compgen -G '.pestat.*' > /dev/null && fail "pestat -o $label: left a temporary file behind"
    return 0
}
ln -s in_dir out_dir_link
ln -s no_such_dir/target.tsv out_dangling_far
ln -s out_loop_b out_loop_a
ln -s out_loop_a out_loop_b
out_rejects "an empty name" "^ERROR: cannot write '': the file name is empty" ""
out_rejects "a directory" "^ERROR: cannot write 'in_dir': is a directory" in_dir
out_rejects "a symlink to a directory" "^ERROR: cannot write 'out_dir_link': is a directory" out_dir_link
out_rejects "a file in a missing directory" "^ERROR: cannot write 'no_such_dir/out.tsv': No such file or directory" no_such_dir/out.tsv
out_rejects "a symlink into a missing directory" "^ERROR: cannot write 'out_dangling_far': No such file or directory" out_dangling_far
[[ -L out_dangling_far && ! -e no_such_dir ]] || fail "pestat -o a symlink into a missing directory: changed the link or made the directory"
out_rejects "a symlink loop" "^ERROR: cannot write 'out_loop_a': Too many levels of symbolic links" out_loop_a
# (ENOENT on Linux, EBADF on macOS)
out_rejects "a closed descriptor" "^ERROR: cannot write '/dev/fd/87': " /dev/fd/87
[[ -L out_loop_a && -L out_loop_b ]] || fail "pestat -o a symlink loop: changed a link"
# A file or directory without write permission, which root may write anyway.
if [[ $(id -u) -ne 0 ]]; then
    echo "a good file" > out_readonly.tsv
    chmod 444 out_readonly.tsv
    out_rejects "a read-only file" "^ERROR: cannot write 'out_readonly.tsv': Permission denied" out_readonly.tsv
    [[ $(cat out_readonly.tsv) == "a good file" && $(file_mode out_readonly.tsv) == 444 ]] || fail "pestat -o replaced a read-only file"
    mkdir out_readonly_dir
    chmod 555 out_readonly_dir
    out_rejects "a new file in a read-only directory" "^ERROR: cannot write 'out_readonly_dir/out.tsv': Permission denied" out_readonly_dir/out.tsv
    # An existing, writable FILE there cannot be replaced by rename, and is not
    # written in place (a failed write would truncate it): refused, also through
    # a symlink.
    chmod 755 out_readonly_dir
    echo "a good file" > out_readonly_dir/old.tsv
    ln -s out_readonly_dir/old.tsv out_ro_link.tsv
    chmod 555 out_readonly_dir
    out_rejects "an existing file in a read-only directory" "^ERROR: cannot write 'out_readonly_dir/old.tsv': its directory 'out_readonly_dir' does not allow the temporary file" out_readonly_dir/old.tsv
    out_rejects "a symlink to a file in a read-only directory" "^ERROR: cannot write 'out_ro_link.tsv': its directory 'out_readonly_dir' does not allow the temporary file" out_ro_link.tsv
    [[ $(cat out_readonly_dir/old.tsv) == "a good file" ]] || fail "pestat -o changed an existing file in a read-only directory"
    chmod 755 out_readonly_dir
else
    echo "SKIP: running as root; the read-only -o cases were not checked"
fi
# A run that fails later, with -o a symlink: the link and its target stay.
echo "a good file" > out_keep_target.tsv
ln -s out_keep_target.tsv out_keep_link.tsv
rc=0
"$BIN" pestat -n 5 -o out_keep_link.tsv ref.fa mixed_r1.fq mixed_r2.fq > /dev/null 2> err.log || rc=$?
[[ $rc -eq 1 ]] || fail "pestat -n 5 -o a symlink: exited $rc, not 1"
grep -q '^ERROR: no orientation had enough uniquely mapped pairs' err.log || fail "pestat -n 5 -o a symlink: failed for another reason: $(grep ERROR err.log)"
[[ -L out_keep_link.tsv && $(cat out_keep_target.tsv) == "a good file" ]] || fail "pestat -n 5 -o a symlink: a failed run changed the link or its target"
# A write that fails (a full device) is an error, not a silent short file.
if [[ -c /dev/full ]]; then
    rc=0
    "$BIN" pestat -n 2000 -o /dev/full ref.fa mixed_r1.fq mixed_r2.fq > /dev/null 2> err.log || rc=$?
    [[ $rc -eq 1 ]] || fail "pestat -o /dev/full: exited $rc, not 1"
    grep -q "^ERROR: failed to write the insert-size file '/dev/full'" err.log || {
        cat err.log >&2
        fail "pestat -o /dev/full: no write error"
    }
else
    echo "SKIP: no /dev/full; the failed-write check was not run"
fi
# A write past the file-size limit is a write error, not a SIGXFSZ death, and
# the temporary file is removed. stderr goes to a pipe, which the limit does
# not apply to. Under the limit a coverage build cannot write its counters at
# exit either; GCOV_PREFIX sends that write to a throwaway directory, so the
# run's own counts are lost but the shared .gcda files are never written under
# the limit (it has no effect on other builds).
mkdir out_xfsz
rc=0
(
    ulimit -f 0
    export GCOV_PREFIX="$WORK/gcov_xfsz"
    exec "$BIN" pestat -n 2000 -o out_xfsz/out.tsv ref.fa mixed_r1.fq mixed_r2.fq 2>&1 > /dev/null
) | cat > xfsz.log || rc=$?
[[ $rc -eq 1 ]] || fail "pestat -o past the file-size limit: exited $rc, not 1"
grep -q "^ERROR: failed to write the insert-size file 'out_xfsz/out.tsv': File too large" xfsz.log || {
    cat xfsz.log >&2
    fail "pestat -o past the file-size limit: no write error"
}
[[ -z $(ls -A out_xfsz) ]] || fail "pestat -o past the file-size limit: left $(ls -A out_xfsz)"
# An -o FILE that is a file the run reads (a mate, the reference FASTA or an
# index file) is refused before the index loads, directly or through a symlink
# or a hard link, and left as it was.
alias_rejects() {
    local label="$1" want="$2" path="$3" rc=0
    shift 3
    cp "$path" alias.saved
    "$BIN" pestat -n 2000 -o "$path" "$@" > /dev/null 2> err.log || rc=$?
    [[ $rc -eq 1 ]] || fail "pestat -o $label: exited $rc, not 1"
    grep -q -- "^ERROR: the output file '$path' (-o) is the same file as the $want; refusing" err.log || {
        cat err.log >&2
        fail "pestat -o $label: no error naming the $want"
    }
    grep -q '^\* Ref file' err.log && fail "pestat -o $label: loaded the index before failing"
    cmp -s "$path" alias.saved || fail "pestat -o $label: changed it"
    compgen -G '.pestat.*' > /dev/null && fail "pestat -o $label: left a temporary file behind"
    return 0
}
cp mixed_r1.fq alias_r1.fq
cp mixed_r2.fq alias_r2.fq
ln alias_r2.fq alias_r2_hard.fq
ln -s alias_r1.fq alias_r1_link.fq
alias_rejects "R1" "input 'alias_r1.fq'" alias_r1.fq ref.fa alias_r1.fq mixed_r2.fq
alias_rejects "a hard link to R2" "input 'alias_r2.fq'" alias_r2_hard.fq ref.fa mixed_r1.fq alias_r2.fq
alias_rejects "a symlink to R1" "input 'alias_r1.fq'" alias_r1_link.fq ref.fa alias_r1.fq mixed_r2.fq
alias_rejects "the reference" "reference 'ref.fa'" ref.fa ref.fa mixed_r1.fq mixed_r2.fq
alias_rejects "an index file" "index file 'ref.fa.pac'" ref.fa.pac ref.fa mixed_r1.fq mixed_r2.fq
alias_rejects "a --meth seed index file" "index file 'ref.fa.meth.ann'" ref.fa.meth.ann --meth ref.fa meth_r1.fq meth_r2.fq
# .tsa16, which BWA3_LOW_MEMORY=1 makes the loader read, is an index file too.
echo "a low-memory sidecar" > ref.fa.tsa16
echo "a low-memory sidecar" > ref.fa.meth.tsa16
alias_rejects "the .tsa16 sidecar" "index file 'ref.fa.tsa16'" ref.fa.tsa16 ref.fa mixed_r1.fq mixed_r2.fq
alias_rejects "the --meth .tsa16 sidecar" "index file 'ref.fa.meth.tsa16'" ref.fa.meth.tsa16 --meth ref.fa meth_r1.fq meth_r2.fq
rm -f ref.fa.tsa16 ref.fa.meth.tsa16
# BWA3_LOW_MEMORY=1 makes the loader read .tsa16: a missing one is an error
# before the input is read, as the other index files are.
rc=0
BWA3_LOW_MEMORY=1 "$BIN" pestat -n 2000 ref.fa mixed_r1.fq mixed_r2.fq > /dev/null 2> err.log || rc=$?
[[ $rc -eq 1 ]] || fail "BWA3_LOW_MEMORY=1 pestat without a .tsa16: exited $rc, not 1"
grep -q "^ERROR: cannot read index file 'ref.fa.tsa16'" err.log || {
    cat err.log >&2
    fail "BWA3_LOW_MEMORY=1 pestat without a .tsa16: no error naming it"
}
grep -q '^\[M::main_pestat\] read ' err.log && fail "BWA3_LOW_MEMORY=1 pestat without a .tsa16: read the input before failing"
# A mate read from stdin ("-") that is the -o file redirected in.
cp alias_r2.fq alias.saved
rc=0
# shellcheck disable=SC2094 # reading and naming the same file is the case under test (refused, unchanged)
"$BIN" pestat -n 2000 -o alias_r2.fq ref.fa alias_r1.fq - < alias_r2.fq > /dev/null 2> err.log || rc=$?
[[ $rc -eq 1 ]] || fail "pestat -o R2 with R2 on stdin: exited $rc, not 1"
grep -q -- "^ERROR: the output file 'alias_r2.fq' (-o) is the same file as the input '-'; refusing" err.log || {
    cat err.log >&2
    fail "pestat -o R2 with R2 on stdin: no error naming the input '-'"
}
cmp -s alias_r2.fq alias.saved || fail "pestat -o R2 with R2 on stdin: changed it"
# A mate path changed after that check, before the reader opens it, is caught
# by the file the reader opened. R1 is a <cmd that points R2's symlink at the
# -o file before it writes, and the reader opens R2 only after R1's first
# bytes, so the change always lands between the check and the open.
cp mixed_r2.fq alias_r2_then.fq
cp mixed_r2.fq alias_r2_out.fq
ln -s alias_r2_then.fq alias_r2_swap.fq
cp alias_r2_out.fq alias.saved
rc=0
"$BIN" pestat -n 2000 -o alias_r2_out.fq ref.fa "<ln -sfn alias_r2_out.fq alias_r2_swap.fq && cat mixed_r1.fq" alias_r2_swap.fq > /dev/null 2> err.log || rc=$?
[[ $(readlink alias_r2_swap.fq) == alias_r2_out.fq ]] || fail "pestat -o a mate retargeted to it: the <cmd did not retarget the link"
[[ $rc -eq 1 ]] || fail "pestat -o a mate retargeted to it before the open: exited $rc, not 1"
grep -q "^ERROR: the output file 'alias_r2_out.fq' (-o) is the same file as the input 'alias_r2_swap.fq' that was read; refusing" err.log || {
    cat err.log >&2
    fail "pestat -o a mate retargeted to it before the open: no error naming the mate"
}
cmp -s alias_r2_out.fq alias.saved || fail "pestat -o a mate retargeted to it before the open: changed it"
compgen -G '.pestat.*' > /dev/null && fail "pestat -o a mate retargeted to it before the open: left a temporary file behind"
[[ -L alias_r1_link.fq ]] || fail "pestat -o a symlink to R1: replaced the link"
# mem likewise refuses an -o that is its --insert-size-file (read before the
# output is opened), also through a hard link.
cp mixed.tsv alias_isf.tsv
ln alias_isf.tsv alias_isf_hard.tsv
for o in alias_isf.tsv alias_isf_hard.tsv; do
    rc=0
    "$BIN" mem -o "$o" --insert-size-file alias_isf.tsv ref.fa mixed_r1.fq mixed_r2.fq > /dev/null 2> err.log || rc=$?
    [[ $rc -eq 1 ]] || fail "mem -o $o --insert-size-file alias_isf.tsv: exited $rc, not 1"
    grep -q "^ERROR: the output file '$o' (-o/-f) is the same file as the --insert-size-file 'alias_isf.tsv'" err.log || {
        cat err.log >&2
        fail "mem -o $o --insert-size-file alias_isf.tsv: no error naming the --insert-size-file"
    }
    cmp -s alias_isf.tsv mixed.tsv || fail "mem -o $o --insert-size-file alias_isf.tsv: changed the file"
done
# Also a file a later --insert-size-file overrides: it was read and is kept.
rc=0
"$BIN" mem -o alias_isf.tsv --insert-size-file alias_isf.tsv --insert-size-file mixed.tsv ref.fa mixed_r1.fq mixed_r2.fq > /dev/null 2> err.log || rc=$?
[[ $rc -eq 1 ]] || fail "mem -o an overridden --insert-size-file: exited $rc, not 1"
grep -q "^ERROR: the output file 'alias_isf.tsv' (-o/-f) is the same file as the --insert-size-file 'alias_isf.tsv'" err.log || {
    cat err.log >&2
    fail "mem -o an overridden --insert-size-file: no error naming it"
}
cmp -s alias_isf.tsv mixed.tsv || fail "mem -o an overridden --insert-size-file: changed the file"
echo "PASS: pestat refuses a -o path it could not write before loading the index, and a failed run leaves a symlinked FILE as it was"
echo "PASS: pestat refuses a -o that is a mate (also on stdin, or retargeted to it before the open), the reference or an index file (.tsa16 too, and a missing one under BWA3_LOW_MEMORY=1 before the input is read), and mem a -o that is any --insert-size-file it read; a write past the file-size limit is an error"

# An index staged with `bwa-mem3 shm` needs no index file on disk, as in mem.
# `shm -d` drops every staged index, so this runs only when the registry holds
# no other.
# shellcheck source=test/framework/shm_registry_guard.sh
source "$SCRIPT_DIR/../framework/shm_registry_guard.sh"
if shm_registry_holds_only "$BIN" pestat_staged.fa; then
    mkdir staged
    for e in bwt.2bit.64 ann amb pac; do cp "ref.fa.$e" "staged/pestat_staged.fa.$e"; done
    shm_staged=1
    "$BIN" shm staged/pestat_staged.fa > shm.log 2>&1 || {
        cat shm.log >&2
        fail "bwa-mem3 shm staged/pestat_staged.fa exited nonzero"
    }
    rm staged/pestat_staged.fa.*
    pestat staged -n 2000 staged/pestat_staged.fa mixed_r1.fq mixed_r2.fq
    grep -q 'attached from shm' staged.log || fail "pestat on a staged index did not attach it"
    cmp -s mixed.tsv staged.tsv || fail "pestat on a staged index wrote another file than from the disk index"
    # -o naming the segment the index is staged in (a file under /dev/shm on
    # Linux; macOS gives a segment no path) is refused before the index loads.
    seg=/dev/shm/bwaidx-pestat_staged.fa
    seg_note="; no segment file, so -o naming it was not checked"
    if [[ -f $seg ]]; then
        cksum "$seg" > seg.before
        rc=0
        "$BIN" pestat -n 2000 -o "$seg" staged/pestat_staged.fa mixed_r1.fq mixed_r2.fq > /dev/null 2> seg.log || rc=$?
        [[ $rc -eq 1 ]] || fail "pestat -o the staged segment: exited $rc, not 1"
        grep -q "^ERROR: the output file '$seg' (-o) is the shared-memory segment the index 'staged/pestat_staged.fa' is staged in" seg.log || {
            cat seg.log >&2
            fail "pestat -o the staged segment: no error naming it"
        }
        cksum "$seg" | cmp -s - seg.before || fail "pestat -o the staged segment: changed it"
        seg_note="; -o naming its segment is refused"
    fi
    # The same for a staged --meth seed index, <idxbase>.meth: pestat --meth
    # reads its disk files, so the segment is refused whether or not it attaches.
    for f in ref.fa.meth.*; do cp "$f" "staged/pestat_staged.fa.meth.${f#ref.fa.meth.}"; done
    for e in ann amb pac; do cp "ref.fa.$e" "staged/pestat_staged.fa.$e"; done
    "$BIN" shm staged/pestat_staged.fa.meth > shm_meth.log 2>&1 || {
        cat shm_meth.log >&2
        fail "bwa-mem3 shm staged/pestat_staged.fa.meth exited nonzero"
    }
    seg=/dev/shm/bwaidx-pestat_staged.fa.meth
    if [[ -f $seg ]]; then
        cksum "$seg" > seg.before
        rc=0
        "$BIN" pestat -n 2000 --meth -o "$seg" staged/pestat_staged.fa meth_r1.fq meth_r2.fq > /dev/null 2> seg.log || rc=$?
        [[ $rc -eq 1 ]] || fail "pestat --meth -o the staged seed segment: exited $rc, not 1"
        grep -q "^ERROR: the output file '$seg' (-o) is the shared-memory segment the index 'staged/pestat_staged.fa.meth' is staged in" seg.log || {
            cat seg.log >&2
            fail "pestat --meth -o the staged seed segment: no error naming it"
        }
        cksum "$seg" | cmp -s - seg.before || fail "pestat --meth -o the staged seed segment: changed it"
        seg_note+=", also under --meth"
    fi
    "$BIN" shm -d > /dev/null 2>&1 || fail "bwa-mem3 shm -d exited nonzero"
    shm_staged=0
    echo "PASS: pestat uses an index staged with bwa-mem3 shm without its disk files$seg_note"
else
    echo "SKIP: the shared-memory registry holds another index; the staged-index check was not run"
fi
